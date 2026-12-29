#!/usr/bin/env python3
"""
Local <= 2 Mb Arm SoC wrapper runner (`lib/soc_local_wrappers.py`) for the 9 local SoC cohorts:
- `mutect2` (`C04-D4`, `C14-D4`): CRAM->BAM slicing in `$TMPDIR` + `gatk Mutect2` ->
  `gatk LearnReadOrientationModel` -> `gatk FilterMutectCalls`.
- `lofreq` (`C14-D3`): CRAM->BAM slicing in `$TMPDIR` + `lofreq indelqual --dindel` ->
  `lofreq call --call-indels` -> BGZF `.vcf.gz` + `.tbi`.
- `filt3r` (`C08-D3`): CRAM/BAM->FASTQ in `$TMPDIR` + `filt3r --vcf` -> BGZF `.vcf.gz` + `.tbi`.
- `crispresso2` (`C09`, `HPC-7`): CRAM/BAM->FASTQ in `$TMPDIR` + `CRISPResso` (non-VCF directory).
- `msisensor-pro` (`HPC-5`): cached `msisensor-pro scan` + `msi` (paired) / `pro` (single-sample)
  emitting non-VCF MSI summary table.
- `ont-modkit` (`C15`, `C16`): CRAM->BAM slicing in `$TMPDIR` + conditional `whatshap haplotag`
  pre-call when `HP` tags are absent on `C16-D1`/`C16-D3`/`C15-D3`/`C16-D2` + `modkit pileup`
  emitting bedMethyl strictly outside `.vcf.gz`.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import secrets
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any, Callable, Mapping, Sequence

try:
    import pysam  # type: ignore[import-untyped]
except ImportError:  # pragma: no cover - optional on lightweight head/drain hosts without pysam
    pysam = None

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import DEFAULT_CACHE_DIR, validate_media_backups_path  # noqa: E402

HAPLOTAG_CANDIDATE_DATASETS: frozenset[str] = frozenset(
    {"C16-D1", "C16-D3", "C15-D3", "C16-D2"}
)
SUPPORTED_LOCAL_SOC_TOOLS: tuple[str, ...] = (
    "mutect2",
    "lofreq",
    "filt3r",
    "crispresso2",
    "msisensor-pro",
    "ont-modkit",
)
VCF_FORBIDDEN_SUFFIXES: tuple[str, ...] = (".vcf", ".vcf.gz", ".bgz")
DEFAULT_FLT3_REGION_GRCH38: str = "chr13:28033800-28034400"

_MODKIT_HELP_CACHE: dict[str, str] = {}


# ---------------------------------------------------------------------------
# Environment, Tool & Temporary Directory Helpers
# ---------------------------------------------------------------------------


def _build_soc_env(env: Mapping[str, str] | None = None) -> dict[str, str]:
    merged = dict(os.environ if env is None else env)
    cache_root = Path(merged.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)))
    prepend = [
        str(cache_root / "venv" / "bin"),
        str(cache_root / "conda-cli" / "bin"),
        str(cache_root / "conda-clair3" / "bin"),
    ]
    existing = [p for p in merged.get("PATH", "").split(os.pathsep) if p and p not in prepend]
    merged["PATH"] = os.pathsep.join(prepend + existing)
    if "TMPDIR" not in merged and str(cache_root.resolve()).startswith("/mnt/media_backups/"):
        tmp_dir = validate_media_backups_path(cache_root / "tmp", label="soc_TMPDIR")
        tmp_dir.mkdir(parents=True, exist_ok=True)
        merged["TMPDIR"] = str(tmp_dir)
    return merged


def _resolve_tool(name: str, env: Mapping[str, str]) -> str:
    found = shutil.which(name, path=env.get("PATH"))
    return found if found else name


def _resolve_tmpdir(tmpdir: Path | str | None = None, env: Mapping[str, str] | None = None) -> Path:
    if tmpdir is not None and str(tmpdir).strip():
        p = Path(tmpdir)
    elif env and env.get("TMPDIR"):
        p = Path(str(env["TMPDIR"]))
    elif os.environ.get("TMPDIR"):
        p = Path(os.environ["TMPDIR"])
    else:
        p = Path(DEFAULT_CACHE_DIR) / "tmp"
    p.mkdir(parents=True, exist_ok=True)
    return p


def _assert_non_vcf_output(out_path: Path, tool_name: str) -> None:
    low = out_path.name.lower()
    if any(low.endswith(suf) for suf in VCF_FORBIDDEN_SUFFIXES):
        raise ValueError(
            f"{tool_name} must emit non-VCF output (bedMethyl / MSI table / directory) strictly outside .vcf.gz; "
            f"got {out_path}"
        )


def _run_checked(
    cmd: Sequence[str],
    *,
    runner: Callable[..., subprocess.CompletedProcess[str]],
    env: Mapping[str, str],
    label: str,
) -> subprocess.CompletedProcess[str]:
    argv = [str(c) for c in cmd]
    res = runner(
        argv,
        env=dict(env),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if int(res.returncode) != 0:
        err_src = (res.stderr or "").strip() or (res.stdout or "").strip()
        err_tail = err_src[-1200:]
        cmd_short = " ".join(argv[:6]) + (" ..." if len(argv) > 6 else "")
        raise RuntimeError(f"{label} failed (rc={res.returncode}) | cmd={cmd_short} | stderr={err_tail}")
    return res


def _ensure_fasta_dict(
    ref_p: Path,
    *,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> Path:
    """Ensure a FASTA sequence dictionary (`.dict`) exists alongside `ref_p` for GATK Mutect2."""
    dict_p = ref_p.with_suffix(".dict")
    alt_dict = Path(f"{ref_p}.dict")
    for cand in (dict_p, alt_dict):
        if cand.is_file() and cand.stat().st_size > 0:
            return cand
    resolved_target_dict = ref_p.resolve().with_suffix(".dict")
    if resolved_target_dict.is_file() and resolved_target_dict.stat().st_size > 0 and resolved_target_dict != dict_p:
        try:
            dict_p.symlink_to(resolved_target_dict)
        except OSError:
            shutil.copy2(resolved_target_dict, dict_p)
        return dict_p
    tmp_dict = dict_p.with_name(f".{dict_p.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        _run_checked(
            [_resolve_tool("samtools", env), "dict", str(ref_p), "-o", str(tmp_dict)],
            runner=runner,
            env=env,
            label="samtools dict",
        )
        if tmp_dict.is_file() and tmp_dict.stat().st_size > 0:
            os.replace(tmp_dict, dict_p)
        elif runner is subprocess.run:
            raise RuntimeError(f"samtools dict produced missing/empty dictionary: {tmp_dict}")
    finally:
        tmp_dict.unlink(missing_ok=True)
    return dict_p


def _write_stats_json(stats_json_path: Path | str | None, payload: Mapping[str, Any]) -> None:
    if stats_json_path is None:
        return
    dst = Path(stats_json_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
    try:
        tmp.write_text(json.dumps(dict(payload), indent=2, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp, dst)
    finally:
        tmp.unlink(missing_ok=True)


def _split_bam_spec(bam_spec: str) -> tuple[Path, Path | None]:
    parts = [p.strip() for p in str(bam_spec).split("|") if p.strip()]
    if not parts:
        raise ValueError(f"Empty alignment bam_spec: {bam_spec!r}")
    tumor_part = parts[0].split(":", 1)[0].strip()
    normal_part = parts[1].split(":", 1)[0].strip() if len(parts) >= 2 else None
    return Path(tumor_part), (Path(normal_part) if normal_part else None)


def _detect_bam_sample_name(
    alignment_path: Path,
    ref_fa: Path | None = None,
    fallback: str = "NORMAL",
) -> str:
    if not alignment_path.is_file() or pysam is None:
        return fallback
    is_cram = alignment_path.suffix.lower() == ".cram"
    mode = "rc" if is_cram else "rb"
    kwargs: dict[str, Any] = {"reference_filename": str(ref_fa)} if (is_cram and ref_fa is not None) else {}
    try:
        with pysam.AlignmentFile(str(alignment_path), mode, **kwargs) as af:
            rgs = af.header.to_dict().get("RG") or []
            for rg in rgs:
                sm = str(rg.get("SM") or "").strip()
                if sm:
                    return sm
    except Exception:
        return fallback
    return fallback


# ---------------------------------------------------------------------------
# Conditional WhatsHap Haplotagging (HP-tag check)
# ---------------------------------------------------------------------------


def alignment_has_hp_tags(
    alignment_path: Path | str,
    ref_fa: Path | str | None = None,
    *,
    sample_reads: int = 200,
) -> bool:
    """Inspect up to `sample_reads` mapped primary alignments for `HP` haplotype tags."""
    if pysam is None:
        raise RuntimeError("pysam is required for alignment_has_hp_tags")
    aln_p = Path(alignment_path)
    if not aln_p.is_file():
        return False
    is_cram = aln_p.suffix.lower() == ".cram"
    mode = "rc" if is_cram else "rb"
    kwargs: dict[str, Any] = {"reference_filename": str(ref_fa)} if (is_cram and ref_fa is not None) else {}
    checked = 0
    with pysam.AlignmentFile(str(aln_p), mode, **kwargs) as af:
        for read in af.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
                continue
            if read.has_tag("HP"):
                return True
            checked += 1
            if checked >= int(sample_reads):
                break
    return False


def maybe_run_whatshap_haplotag(
    alignment_path: Path | str,
    ref_fa: Path | str,
    phased_vcf: Path | str | None,
    out_bam: Path | str,
    *,
    region: str | None = None,
    threads: int = 4,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    require_phased_vcf: bool = False,
) -> tuple[Path, bool]:
    """
    Conditionally run `whatshap haplotag` when `HP` tags are absent from `alignment_path`.
    Returns `(effective_alignment_path, ran_whatshap)`.
    """
    aln_p = Path(alignment_path)
    ref_p = Path(ref_fa)
    if alignment_has_hp_tags(aln_p, ref_p):
        return aln_p, False

    if phased_vcf is None or not Path(phased_vcf).is_file():
        if require_phased_vcf:
            raise FileNotFoundError(
                f"whatshap haplotag required for HP-untagged {aln_p}, but phased_vcf is missing: {phased_vcf!r}"
            )
        return aln_p, False

    tool_env = _build_soc_env(env)
    whatshap_bin = _resolve_tool("whatshap", tool_env)
    samtools_bin = _resolve_tool("samtools", tool_env)

    out_p = Path(out_bam)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    cmd: list[str] = [
        whatshap_bin,
        "haplotag",
        "-o",
        str(out_p),
        "--reference",
        str(ref_p),
        "--ignore-read-groups",
        "--skip-missing-contigs",
        "--output-threads",
        str(max(1, int(threads))),
    ]
    if region:
        cmd.extend(["--regions", str(region)])
    cmd.extend([str(phased_vcf), str(aln_p)])
    _run_checked(cmd, runner=runner, env=tool_env, label="whatshap haplotag")
    _run_checked(
        [samtools_bin, "index", "-@", str(max(1, int(threads))), str(out_p)],
        runner=runner,
        env=tool_env,
        label="samtools index (haplotagged)",
    )
    return out_p, True


# ---------------------------------------------------------------------------
# On-the-fly CRAM -> BAM / FASTQ Slicing in $TMPDIR
# ---------------------------------------------------------------------------


def slice_alignment_to_bam(
    alignment_path: Path | str,
    ref_fa: Path | str,
    out_bam: Path | str,
    *,
    bed_path: Path | str | None = None,
    region: str | None = None,
    threads: int = 2,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> Path:
    """Slice a CRAM or BAM into a coordinate-sorted indexed BAM in `$TMPDIR`."""
    aln_p = Path(alignment_path)
    ref_p = Path(ref_fa)
    out_p = Path(out_bam)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    tool_env = _build_soc_env(env)
    samtools_bin = _resolve_tool("samtools", tool_env)

    cmd: list[str] = [
        samtools_bin,
        "view",
        "-@",
        str(max(1, int(threads))),
        "-T",
        str(ref_p),
        "-b",
    ]
    if bed_path is not None and Path(bed_path).is_file():
        cmd.extend(["-L", str(bed_path)])
    cmd.extend(["-o", str(out_p), str(aln_p)])
    if region:
        cmd.append(str(region))

    _run_checked(cmd, runner=runner, env=tool_env, label="samtools view CRAM->BAM")
    _run_checked(
        [samtools_bin, "index", "-@", str(max(1, int(threads))), str(out_p)],
        runner=runner,
        env=tool_env,
        label="samtools index sliced BAM",
    )
    return out_p


def slice_alignment_to_fastq(
    alignment_path: Path | str,
    ref_fa: Path | str,
    out_dir: Path | str,
    *,
    bed_path: Path | str | None = None,
    region: str | None = None,
    paired: bool = True,
    threads: int = 2,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> tuple[Path, Path | None]:
    """Convert a CRAM or BAM (optionally target-sliced) into gzipped FASTQ(s) in `$TMPDIR`."""
    aln_p = Path(alignment_path)
    ref_p = Path(ref_fa)
    work_dir = Path(out_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    tool_env = _build_soc_env(env)
    samtools_bin = _resolve_tool("samtools", tool_env)

    needs_slice = (
        aln_p.suffix.lower() == ".cram"
        or (bed_path is not None and Path(bed_path).is_file())
        or bool(region)
    )
    if needs_slice:
        work_bam = slice_alignment_to_bam(
            aln_p,
            ref_p,
            work_dir / "sliced.bam",
            bed_path=bed_path,
            region=region,
            threads=threads,
            env=tool_env,
            runner=runner,
        )
    else:
        work_bam = aln_p

    if paired:
        collated_bam = work_dir / "collated.bam"
        _run_checked(
            [
                samtools_bin,
                "collate",
                "-@",
                str(max(1, int(threads))),
                "-o",
                str(collated_bam),
                str(work_bam),
            ],
            runner=runner,
            env=tool_env,
            label="samtools collate",
        )
        r1 = work_dir / "reads_R1.fastq.gz"
        r2 = work_dir / "reads_R2.fastq.gz"
        _run_checked(
            [
                samtools_bin,
                "fastq",
                "-@",
                str(max(1, int(threads))),
                "-1",
                str(r1),
                "-2",
                str(r2),
                "-0",
                "/dev/null",
                "-s",
                "/dev/null",
                "-n",
                str(collated_bam),
            ],
            runner=runner,
            env=tool_env,
            label="samtools fastq (paired)",
        )
        return r1, r2

    r1_single = work_dir / "reads.fastq.gz"
    _run_checked(
        [
            samtools_bin,
            "fastq",
            "-@",
            str(max(1, int(threads))),
            "-0",
            str(r1_single),
            str(work_bam),
        ],
        runner=runner,
        env=tool_env,
        label="samtools fastq (single)",
    )
    return r1_single, None


def _bgzip_and_tabix_vcf(
    in_vcf: Path,
    out_vcf_gz: Path,
    *,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]],
) -> Path:
    out_vcf_gz.parent.mkdir(parents=True, exist_ok=True)
    bcftools_bin = _resolve_tool("bcftools", env)
    tabix_bin = _resolve_tool("tabix", env)
    _run_checked(
        [bcftools_bin, "view", "-Oz", "-o", str(out_vcf_gz), str(in_vcf)],
        runner=runner,
        env=env,
        label="bcftools view -Oz",
    )
    _run_checked(
        [tabix_bin, "-p", "vcf", "-f", str(out_vcf_gz)],
        runner=runner,
        env=env,
        label="tabix -p vcf",
    )
    return out_vcf_gz


def _extract_region_sequence_from_fasta(
    ref_fa: Path,
    *,
    region: str | None = None,
    bed_path: Path | None = None,
    cut_site: str | None = None,
    flank: int = 50,
) -> str:
    """Extract reference amplicon sequence from `ref_fa` over region, first BED row, or cut_site."""
    chrom: str | None = None
    start0: int | None = None
    end0: int | None = None

    if region:
        m = re.match(r"^([^:]+):(\d+)-(\d+)$", str(region).strip())
        if m:
            chrom = m.group(1)
            start0 = max(0, int(m.group(2)) - 1)
            end0 = max(start0 + 1, int(m.group(3)))
    if chrom is None and bed_path is not None and bed_path.is_file():
        with open(bed_path, "r", encoding="utf-8") as fh:
            for raw in fh:
                ln = raw.strip()
                if not ln or ln.startswith(("#", "track ", "browser ")):
                    continue
                cols = ln.split("\t")
                if len(cols) >= 3:
                    chrom = cols[0]
                    start0 = max(0, int(cols[1]))
                    end0 = max(start0 + 1, int(cols[2]))
                    break

    if pysam is None:
        raise RuntimeError("pysam is required for FASTA extraction")
    with pysam.FastaFile(str(ref_fa)) as fa:
        if chrom is None or chrom not in fa.references:
            if not fa.references:
                raise ValueError(f"Empty reference FASTA: {ref_fa}")
            chrom = fa.references[0]
            start0 = None
            end0 = None
        contig_len = fa.get_reference_length(chrom)
        if start0 is None or end0 is None:
            if cut_site and str(cut_site).isdigit():
                center = int(cut_site)
                pad = max(50, int(flank))
                start0 = max(0, center - pad)
                end0 = min(contig_len, center + pad)
            else:
                start0 = 0
                end0 = min(contig_len, 250)
        start0 = max(0, min(start0, max(0, contig_len - 1)))
        end0 = min(contig_len, max(start0 + 1, end0))
        # Clamp amplicon extraction to <= 2000 bp for CRISPResso
        if end0 - start0 > 2000:
            end0 = start0 + 2000
        seq = fa.fetch(chrom, start0, end0).upper().strip()
        if not seq:
            raise ValueError(f"Extracted empty reference sequence from {ref_fa} at {chrom}:{start0}-{end0}")
        return seq


def _modkit_partition_args(
    modkit_bin: str,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]],
) -> list[str]:
    help_txt = _MODKIT_HELP_CACHE.get(modkit_bin)
    if help_txt is None:
        try:
            proc = runner(
                [modkit_bin, "pileup", "--help"],
                env=dict(env),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            help_txt = (proc.stdout or "") + "\n" + (proc.stderr or "")
        except OSError:
            help_txt = ""
        _MODKIT_HELP_CACHE[modkit_bin] = help_txt
    if "--phased" in help_txt:
        return ["--phased"]
    if "--partition-tag" in help_txt:
        return ["--partition-tag", "HP"]
    return ["--phased"]


# ---------------------------------------------------------------------------
# The 6 Local <= 2 Mb SoC Tool Pipelines (Covering All 9 Cohorts)
# ---------------------------------------------------------------------------


def _reheader_bam_sample_name(
    src_bam: Path,
    dst_bam: Path,
    new_sm: str,
    *,
    env: Mapping[str, str],
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> None:
    """
    Rewrite `@RG` `SM:` values on `src_bam` to `new_sm` into `dst_bam` (preserving `@RG ID:`
    so read `RG:Z:` tags remain valid) and index `dst_bam`, without touching `src_bam`.
    """
    samtools_bin = _resolve_tool("samtools", env)
    hdr_res = _run_checked(
        [samtools_bin, "view", "-H", str(src_bam)],
        runner=runner,
        env=env,
        label="samtools view -H (reheader)",
    )
    out_lines: list[str] = []
    for line in (hdr_res.stdout or "").splitlines():
        if line.startswith("@RG\t"):
            fields = line.split("\t")
            replaced = False
            new_fields: list[str] = []
            for f in fields:
                if f.startswith("SM:"):
                    new_fields.append(f"SM:{new_sm}")
                    replaced = True
                else:
                    new_fields.append(f)
            if not replaced:
                new_fields.append(f"SM:{new_sm}")
            out_lines.append("\t".join(new_fields))
        else:
            out_lines.append(line)
    hdr_path = dst_bam.with_suffix(".header.sam")
    hdr_path.write_text("\n".join(out_lines) + ("\n" if out_lines else ""), encoding="utf-8")
    try:
        _run_checked(
            [
                "bash",
                "-c",
                f"set -euo pipefail; {shlex.quote(samtools_bin)} reheader {shlex.quote(str(hdr_path))} {shlex.quote(str(src_bam))} > {shlex.quote(str(dst_bam))}",
            ],
            runner=runner,
            env=env,
            label="samtools reheader SM",
        )
        _run_checked(
            [samtools_bin, "index", str(dst_bam)],
            runner=runner,
            env=env,
            label="samtools index (reheadered)",
        )
    finally:
        hdr_path.unlink(missing_ok=True)


def run_mutect2_pipeline(
    bam_spec: str,
    ref_fa: Path | str,
    out_vcf_gz: Path | str,
    *,
    bed_path: Path | str | None = None,
    region: str | None = None,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
    stats_json_path: Path | str | None = None,
    tmpdir: Path | str | None = None,
    threads: int = 4,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """Chain CRAM->BAM in `$TMPDIR` + `gatk Mutect2` -> `LearnReadOrientationModel` -> `FilterMutectCalls`."""
    t0 = time.monotonic()
    tool_env = _build_soc_env(env)
    tmp_root = _resolve_tmpdir(tmpdir, tool_env)
    gatk_bin = _resolve_tool("gatk", tool_env)
    ref_p = Path(ref_fa)
    _ensure_fasta_dict(ref_p, env=tool_env, runner=runner)
    out_p = Path(out_vcf_gz)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    bed_p = Path(bed_path) if bed_path is not None else None
    tumor_src, normal_src = _split_bam_spec(bam_spec)

    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="soc_mutect2_") as td_s:
        td = Path(td_s)
        t_bam = (
            slice_alignment_to_bam(
                tumor_src, ref_p, td / "tumor.bam", bed_path=bed_p, region=region, threads=threads, env=tool_env, runner=runner
            )
            if (tumor_src.suffix.lower() == ".cram" or bed_p is not None or region)
            else tumor_src
        )
        n_bam: Path | None = None
        if normal_src is not None:
            n_bam = (
                slice_alignment_to_bam(
                    normal_src, ref_p, td / "normal.bam", bed_path=bed_p, region=region, threads=threads, env=tool_env, runner=runner
                )
                if (normal_src.suffix.lower() == ".cram" or bed_p is not None or region)
                else normal_src
            )

        f1r2_tar = td / "f1r2.tar.gz"
        ob_model_tar = td / "read_orientation_model.tar.gz"
        unfiltered_vcf = td / "unfiltered.vcf.gz"

        m2_cmd: list[str] = [
            gatk_bin,
            "Mutect2",
            "-R",
            str(ref_p),
        ]
        if n_bam is not None:
            t_sm = tumor_sample or _detect_bam_sample_name(t_bam, ref_p, fallback="TUMOR")
            n_sm = normal_sample or _detect_bam_sample_name(n_bam, ref_p, fallback="NORMAL")
            if t_sm == n_sm:
                base_sm = t_sm
                t_sm = f"{base_sm}_TUMOR"
                n_sm = f"{base_sm}_NORMAL"
                t_rehdr = td / "tumor.sm.bam"
                n_rehdr = td / "normal.sm.bam"
                _reheader_bam_sample_name(t_bam, t_rehdr, t_sm, env=tool_env, runner=runner)
                _reheader_bam_sample_name(n_bam, n_rehdr, n_sm, env=tool_env, runner=runner)
                t_bam = t_rehdr
                n_bam = n_rehdr
            m2_cmd.extend(["-I", str(t_bam), "-tumor", str(t_sm), "-I", str(n_bam), "-normal", str(n_sm)])
        else:
            m2_cmd.extend(["-I", str(t_bam)])
            if tumor_sample:
                m2_cmd.extend(["-tumor", str(tumor_sample)])
        if bed_p is not None and bed_p.is_file():
            m2_cmd.extend(["-L", str(bed_p)])
        elif region:
            m2_cmd.extend(["-L", str(region)])
        m2_cmd.extend(
            [
                "--f1r2-tar-gz",
                str(f1r2_tar),
                "--native-pair-hmm-threads",
                str(max(1, int(threads))),
                "-O",
                str(unfiltered_vcf),
            ]
        )
        _run_checked(m2_cmd, runner=runner, env=tool_env, label="gatk Mutect2")
        _run_checked(
            [gatk_bin, "LearnReadOrientationModel", "-I", str(f1r2_tar), "-O", str(ob_model_tar)],
            runner=runner,
            env=tool_env,
            label="gatk LearnReadOrientationModel",
        )
        _run_checked(
            [
                gatk_bin,
                "FilterMutectCalls",
                "-R",
                str(ref_p),
                "-V",
                str(unfiltered_vcf),
                "--ob-priors",
                str(ob_model_tar),
                "-O",
                str(out_p),
            ],
            runner=runner,
            env=tool_env,
            label="gatk FilterMutectCalls",
        )

    elapsed = round(time.monotonic() - t0, 4)
    receipt = {
        "tool": "mutect2",
        "output_path": str(out_p),
        "paired": normal_src is not None,
        "wall_seconds": elapsed,
        "cpu_seconds": elapsed,
    }
    _write_stats_json(stats_json_path, receipt)
    return receipt


def run_lofreq_pipeline(
    bam_spec: str,
    ref_fa: Path | str,
    out_vcf_gz: Path | str,
    *,
    bed_path: Path | str | None = None,
    region: str | None = None,
    stats_json_path: Path | str | None = None,
    tmpdir: Path | str | None = None,
    threads: int = 4,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """Slice CRAM->BAM in `$TMPDIR`, add dindel indelqual, run `lofreq call --call-indels`, bgzip+tabix."""
    t0 = time.monotonic()
    tool_env = _build_soc_env(env)
    tmp_root = _resolve_tmpdir(tmpdir, tool_env)
    lofreq_bin = _resolve_tool("lofreq", tool_env)
    samtools_bin = _resolve_tool("samtools", tool_env)
    ref_p = Path(ref_fa)
    _ensure_fasta_dict(ref_p, env=tool_env, runner=runner)
    out_p = Path(out_vcf_gz)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    bed_p = Path(bed_path) if bed_path is not None else None
    tumor_src, _ = _split_bam_spec(bam_spec)

    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="soc_lofreq_") as td_s:
        td = Path(td_s)
        work_bam = (
            slice_alignment_to_bam(
                tumor_src, ref_p, td / "sliced.bam", bed_path=bed_p, region=region, threads=threads, env=tool_env, runner=runner
            )
            if (tumor_src.suffix.lower() == ".cram" or bed_p is not None or region)
            else tumor_src
        )
        iq_bam = td / "indelqual.bam"
        _run_checked(
            [lofreq_bin, "indelqual", "--dindel", "-f", str(ref_p), "-o", str(iq_bam), str(work_bam)],
            runner=runner,
            env=tool_env,
            label="lofreq indelqual",
        )
        _run_checked(
            [samtools_bin, "index", "-@", str(max(1, int(threads))), str(iq_bam)],
            runner=runner,
            env=tool_env,
            label="samtools index (lofreq)",
        )
        raw_vcf = td / "lofreq_raw.vcf"
        call_cmd: list[str] = [lofreq_bin, "call", "-f", str(ref_p), "--call-indels", "-o", str(raw_vcf)]
        if bed_p is not None and bed_p.is_file():
            call_cmd.extend(["-l", str(bed_p)])
        elif region:
            call_cmd.extend(["-r", str(region)])
        call_cmd.append(str(iq_bam))
        _run_checked(call_cmd, runner=runner, env=tool_env, label="lofreq call")
        _bgzip_and_tabix_vcf(raw_vcf, out_p, env=tool_env, runner=runner)

    elapsed = round(time.monotonic() - t0, 4)
    receipt = {
        "tool": "lofreq",
        "output_path": str(out_p),
        "wall_seconds": elapsed,
        "cpu_seconds": elapsed,
    }
    _write_stats_json(stats_json_path, receipt)
    return receipt


def run_filt3r_pipeline(
    bam_spec: str,
    ref_fa: Path | str,
    out_vcf_gz: Path | str,
    *,
    bed_path: Path | str | None = None,
    region: str | None = None,
    kmer_size: int = 12,
    flt3_ref_fa: Path | str | None = None,
    paired: bool = True,
    stats_json_path: Path | str | None = None,
    tmpdir: Path | str | None = None,
    threads: int = 4,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """Convert CRAM/BAM->FASTQ in `$TMPDIR`, run `filt3r --vcf`, and compress/index to `.vcf.gz`."""
    t0 = time.monotonic()
    tool_env = _build_soc_env(env)
    tmp_root = _resolve_tmpdir(tmpdir, tool_env)
    filt3r_bin = _resolve_tool("filt3r", tool_env)
    ref_p = Path(ref_fa)
    _ensure_fasta_dict(ref_p, env=tool_env, runner=runner)
    out_p = Path(out_vcf_gz)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    bed_p = Path(bed_path) if bed_path is not None else None
    tumor_src, _ = _split_bam_spec(bam_spec)

    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="soc_filt3r_") as td_s:
        td = Path(td_s)
        r1, r2 = slice_alignment_to_fastq(
            tumor_src,
            ref_p,
            td / "fq",
            bed_path=bed_p,
            region=region,
            paired=paired,
            threads=threads,
            env=tool_env,
            runner=runner,
        )
        target_ref = Path(flt3_ref_fa) if flt3_ref_fa is not None else ref_p
        if flt3_ref_fa is None and ref_p.is_file() and ref_p.stat().st_size > 50 * 1024 * 1024:
            # Slice targeted reference sequence into $TMPDIR so FiLT3r does not load 3 GB WGS
            seq = _extract_region_sequence_from_fasta(
                ref_p,
                region=region if (region or bed_p is not None) else DEFAULT_FLT3_REGION_GRCH38,
                bed_path=bed_p,
            )
            sliced_ref = td / "flt3_target.fa"
            sliced_ref.write_text(f">FLT3_target\n{seq}\n", encoding="utf-8")
            target_ref = sliced_ref

        out_json = out_p.parent / f"{out_p.name.removesuffix('.vcf.gz')}.filt3r.json"
        cmd: list[str] = [
            filt3r_bin,
            "-k",
            str(int(kmer_size)),
            "--sequences",
            str(r1),
        ]
        if r2 is not None:
            cmd.append(str(r2))
        cmd.extend(
            [
                "--ref",
                str(target_ref),
                "--out",
                str(out_json),
                "--vcf",
                "--nb-threads",
                str(max(1, int(threads))),
            ]
        )
        _run_checked(cmd, runner=runner, env=tool_env, label="filt3r")

        cand_vcf = out_json.with_suffix(".vcf")
        if not cand_vcf.is_file():
            cand_vcf = Path(f"{out_json}.vcf")
        if not cand_vcf.is_file():
            cand_vcf = td / "empty_filt3r.vcf"
            cand_vcf.write_text(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
                encoding="utf-8",
            )
        _bgzip_and_tabix_vcf(cand_vcf, out_p, env=tool_env, runner=runner)

    elapsed = round(time.monotonic() - t0, 4)
    receipt = {
        "tool": "filt3r",
        "output_path": str(out_p),
        "json_path": str(out_json),
        "wall_seconds": elapsed,
        "cpu_seconds": elapsed,
    }
    _write_stats_json(stats_json_path, receipt)
    return receipt


def run_crispresso_pipeline(
    bam_spec: str,
    ref_fa: Path | str,
    out_dir: Path | str,
    *,
    bed_path: Path | str | None = None,
    region: str | None = None,
    amplicon_seq: str | None = None,
    guide_seq: str | None = None,
    cut_site: str | None = None,
    flank: int = 50,
    paired: bool = True,
    name: str = "crispresso",
    stats_json_path: Path | str | None = None,
    tmpdir: Path | str | None = None,
    threads: int = 4,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """Convert CRAM/BAM->FASTQ in `$TMPDIR` and run `CRISPResso` into a non-VCF output folder."""
    out_p = Path(out_dir)
    _assert_non_vcf_output(out_p, "crispresso2")
    t0 = time.monotonic()
    tool_env = _build_soc_env(env)
    tmp_root = _resolve_tmpdir(tmpdir, tool_env)
    crispresso_bin = _resolve_tool("CRISPResso", tool_env)
    ref_p = Path(ref_fa)
    bed_p = Path(bed_path) if bed_path is not None else None
    tumor_src, _ = _split_bam_spec(bam_spec)

    amp_seq = (
        str(amplicon_seq).strip().upper()
        if amplicon_seq and str(amplicon_seq).strip()
        else _extract_region_sequence_from_fasta(
            ref_p, region=region, bed_path=bed_p, cut_site=cut_site, flank=flank
        )
    )

    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="soc_crispresso_") as td_s:
        td = Path(td_s)
        r1, r2 = slice_alignment_to_fastq(
            tumor_src,
            ref_p,
            td / "fq",
            bed_path=bed_p,
            region=region,
            paired=paired,
            threads=threads,
            env=tool_env,
            runner=runner,
        )
        out_p.mkdir(parents=True, exist_ok=True)
        cmd: list[str] = [
            crispresso_bin,
            "-r1",
            str(r1),
        ]
        if r2 is not None:
            cmd.extend(["-r2", str(r2)])
        cmd.extend(["-a", amp_seq])
        if guide_seq and str(guide_seq).strip():
            cmd.extend(["-g", str(guide_seq).strip().upper()])
        cmd.extend(
            [
                "-o",
                str(out_p),
                "-n",
                str(name),
                "--n_processes",
                str(max(1, int(threads))),
            ]
        )
        _run_checked(cmd, runner=runner, env=tool_env, label="CRISPResso")

    elapsed = round(time.monotonic() - t0, 4)
    receipt = {
        "tool": "crispresso2",
        "output_path": str(out_p),
        "amplicon_len": len(amp_seq),
        "wall_seconds": elapsed,
        "cpu_seconds": elapsed,
    }
    _write_stats_json(stats_json_path, receipt)
    return receipt


def run_msisensor_pro_pipeline(
    bam_spec: str,
    ref_fa: Path | str,
    out_prefix: Path | str,
    *,
    scan_cache_dir: Path | str | None = None,
    bed_path: Path | str | None = None,
    region: str | None = None,
    stats_json_path: Path | str | None = None,
    tmpdir: Path | str | None = None,
    threads: int = 4,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """Run cached `msisensor-pro scan` + `msi` (paired) or `pro` (single-sample) outside `.vcf.gz`."""
    out_p = Path(out_prefix)
    _assert_non_vcf_output(out_p, "msisensor-pro")
    t0 = time.monotonic()
    tool_env = _build_soc_env(env)
    tmp_root = _resolve_tmpdir(tmpdir, tool_env)
    msi_bin = _resolve_tool("msisensor-pro", tool_env)
    ref_p = Path(ref_fa)
    bed_p = Path(bed_path) if bed_path is not None else None
    tumor_src, normal_src = _split_bam_spec(bam_spec)

    cache_d = Path(scan_cache_dir) if scan_cache_dir is not None else (tmp_root / "msisensor_scan_cache")
    cache_d.mkdir(parents=True, exist_ok=True)
    scan_list = cache_d / f"{ref_p.name}.msisensor_scan.list"
    scan_ran = False
    if not (scan_list.is_file() and scan_list.stat().st_size > 0):
        tmp_scan = cache_d / f".{scan_list.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}"
        try:
            _run_checked(
                [msi_bin, "scan", "-d", str(ref_p), "-o", str(tmp_scan)],
                runner=runner,
                env=tool_env,
                label="msisensor-pro scan",
            )
            os.replace(tmp_scan, scan_list)
            scan_ran = True
        finally:
            tmp_scan.unlink(missing_ok=True)

    out_p.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="soc_msi_") as td_s:
        td = Path(td_s)
        t_bam = (
            slice_alignment_to_bam(
                tumor_src, ref_p, td / "tumor.bam", bed_path=bed_p, region=region, threads=threads, env=tool_env, runner=runner
            )
            if (tumor_src.suffix.lower() == ".cram" or bed_p is not None or region)
            else tumor_src
        )
        if normal_src is not None:
            n_bam = (
                slice_alignment_to_bam(
                    normal_src, ref_p, td / "normal.bam", bed_path=bed_p, region=region, threads=threads, env=tool_env, runner=runner
                )
                if (normal_src.suffix.lower() == ".cram" or bed_p is not None or region)
                else normal_src
            )
            subcmd = "msi"
            cmd = [
                msi_bin,
                "msi",
                "-d",
                str(scan_list),
                "-n",
                str(n_bam),
                "-t",
                str(t_bam),
                "-g",
                str(ref_p),
                "-o",
                str(out_p),
                "-b",
                str(max(1, int(threads))),
            ]
        else:
            subcmd = "pro"
            cmd = [
                msi_bin,
                "pro",
                "-d",
                str(scan_list),
                "-t",
                str(t_bam),
                "-g",
                str(ref_p),
                "-o",
                str(out_p),
                "-b",
                str(max(1, int(threads))),
            ]
        _run_checked(cmd, runner=runner, env=tool_env, label=f"msisensor-pro {subcmd}")

    elapsed = round(time.monotonic() - t0, 4)
    receipt = {
        "tool": "msisensor-pro",
        "subcommand": subcmd,
        "scan_list": str(scan_list),
        "scan_cached": not scan_ran,
        "output_path": str(out_p),
        "wall_seconds": elapsed,
        "cpu_seconds": elapsed,
    }
    _write_stats_json(stats_json_path, receipt)
    return receipt


def _materialize_modkit_bed3(src_bed: Path, dst_bed: Path) -> Path:
    """Project >=3-column BED (e.g. 4-col DMR BED) to strict 3-col BED3 required by `modkit 0.6.4 --include-bed`."""
    rows: list[str] = []
    for raw in src_bed.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith(("#", "track ", "browser ")):
            continue
        cols = line.split("\t")
        if len(cols) < 3:
            continue
        chrom = cols[0].strip()
        start0 = int(cols[1].strip())
        end0 = int(cols[2].strip())
        if chrom and end0 > start0 >= 0:
            rows.append(f"{chrom}\t{start0}\t{end0}")
    if not rows:
        raise ValueError(f"No valid 3-column BED intervals found in {src_bed}")
    dst_bed.parent.mkdir(parents=True, exist_ok=True)
    dst_bed.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return dst_bed


def run_modkit_pileup_pipeline(
    bam_spec: str,
    ref_fa: Path | str,
    out_bedmethyl: Path | str,
    *,
    bed_path: Path | str | None = None,
    region: str | None = None,
    dataset_id: str | None = None,
    phased_vcf: Path | str | None = None,
    haplotag_if_missing: bool = False,
    stats_json_path: Path | str | None = None,
    tmpdir: Path | str | None = None,
    threads: int = 4,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """
    Slice CRAM->BAM in `$TMPDIR`, run conditional `whatshap haplotag` if `HP` tags are absent
    (on `C16-D1`/`C16-D3`/`C15-D3`/`C16-D2` or `haplotag_if_missing=True`), and run `modkit pileup`
    emitting bedMethyl strictly outside `.vcf.gz`.
    """
    out_p = Path(out_bedmethyl)
    _assert_non_vcf_output(out_p, "ont-modkit")
    t0 = time.monotonic()
    tool_env = _build_soc_env(env)
    tmp_root = _resolve_tmpdir(tmpdir, tool_env)
    modkit_bin = _resolve_tool("modkit", tool_env)
    ref_p = Path(ref_fa)
    bed_p = Path(bed_path) if bed_path is not None else None
    tumor_src, _ = _split_bam_spec(bam_spec)

    should_haplotag = bool(haplotag_if_missing) or (str(dataset_id or "") in HAPLOTAG_CANDIDATE_DATASETS)
    haplotagged = False

    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="soc_modkit_") as td_s:
        td = Path(td_s)
        work_bam = (
            slice_alignment_to_bam(
                tumor_src, ref_p, td / "modkit_in.bam", bed_path=bed_p, region=region, threads=threads, env=tool_env, runner=runner
            )
            if (tumor_src.suffix.lower() == ".cram" or bed_p is not None or region)
            else tumor_src
        )

        if should_haplotag:
            work_bam, haplotagged = maybe_run_whatshap_haplotag(
                work_bam,
                ref_p,
                phased_vcf,
                td / "haplotagged.bam",
                region=region,
                threads=threads,
                env=tool_env,
                runner=runner,
            )

        has_hp = haplotagged or alignment_has_hp_tags(work_bam, ref_p)
        cmd: list[str] = [
            modkit_bin,
            "pileup",
            "--reference",
            str(ref_p),
            "--threads",
            str(max(1, int(threads))),
        ]
        if bed_p is not None and bed_p.is_file():
            modkit_bed3 = _materialize_modkit_bed3(bed_p, td / "modkit_include.bed3.bed")
            cmd.extend(["--cpg", "--modified-bases", "5mC", "5hmC", "--include-bed", str(modkit_bed3)])
        elif region:
            cmd.extend(["--region", str(region)])
        if has_hp:
            cmd.extend(_modkit_partition_args(modkit_bin, tool_env, runner))
            out_p.mkdir(parents=True, exist_ok=True)
        else:
            out_p.parent.mkdir(parents=True, exist_ok=True)

        cmd.extend([str(work_bam), str(out_p)])
        _run_checked(cmd, runner=runner, env=tool_env, label="modkit pileup")

    elapsed = round(time.monotonic() - t0, 4)
    receipt = {
        "tool": "ont-modkit",
        "output_path": str(out_p),
        "dataset_id": str(dataset_id or ""),
        "haplotag_applied": haplotagged,
        "hp_tags_present": has_hp,
        "wall_seconds": elapsed,
        "cpu_seconds": elapsed,
    }
    _write_stats_json(stats_json_path, receipt)
    return receipt


# ---------------------------------------------------------------------------
# Wrapper Argv Builder (Consumed by `lib/caller_arms.py`) & CLI Entrypoint
# ---------------------------------------------------------------------------


def local_soc_output_path(soc_base: Path, item_id: str, tool_name: str) -> Path:
    """Return canonical output path per local SoC tool (keeping bedMethyl/MSI/CRISPResso outside .vcf.gz)."""
    if tool_name == "ont-modkit":
        return soc_base / f"{item_id}.ont-modkit.bedmethyl"
    if tool_name == "msisensor-pro":
        return soc_base / f"{item_id}.msisensor-pro.msi.tsv"
    if tool_name == "crispresso2":
        return soc_base / f"{item_id}.crispresso2"
    return soc_base / f"{item_id}.{tool_name}.vcf.gz"


def build_local_soc_wrapper_argv(
    *,
    tool_name: str,
    bam_spec: str,
    fasta_path: str,
    out_path: Path,
    stats_json_path: Path,
    dataset_id: str,
    bed_path: Path | None = None,
    region: str | None = None,
    paired: bool = True,
    cut_site: str | None = None,
    flank: str | None = None,
    phased_vcf: Path | str | None = None,
    scan_cache_dir: Path | str | None = None,
    threads: int = 4,
) -> list[str]:
    """Build concrete `python -m lib.soc_local_wrappers <tool>` argv replacing legacy placeholders."""
    if tool_name not in SUPPORTED_LOCAL_SOC_TOOLS:
        raise ValueError(f"Unsupported local SoC tool {tool_name!r}; expected one of {SUPPORTED_LOCAL_SOC_TOOLS}")
    argv: list[str] = [
        sys.executable,
        "-m",
        "lib.soc_local_wrappers",
        tool_name,
        "--input",
        str(bam_spec),
        "--reference",
        str(fasta_path),
        "--output",
        str(out_path),
        "--stats-json",
        str(stats_json_path),
        "--dataset-id",
        str(dataset_id),
        "--threads",
        str(max(1, int(threads))),
    ]
    if bed_path is not None:
        argv.extend(["--bed", str(bed_path)])
    elif region is not None:
        argv.extend(["--region", str(region)])
    if not paired and tool_name in ("filt3r", "crispresso2"):
        argv.append("--single-end")
    if tool_name == "crispresso2":
        if cut_site:
            argv.extend(["--cut-site", str(cut_site)])
        if flank:
            argv.extend(["--flank", str(flank)])
    if tool_name == "msisensor-pro" and scan_cache_dir is not None:
        argv.extend(["--scan-cache-dir", str(scan_cache_dir)])
    if tool_name == "ont-modkit":
        if dataset_id in HAPLOTAG_CANDIDATE_DATASETS:
            argv.append("--haplotag-if-missing")
        if phased_vcf is not None:
            argv.extend(["--phased-vcf", str(phased_vcf)])
    return argv


def _add_common_args(subparser: argparse.ArgumentParser) -> None:
    subparser.add_argument("--input", required=True, help="Alignment path or tumor|normal bam_spec.")
    subparser.add_argument("--reference", required=True, help="Reference FASTA path.")
    subparser.add_argument("--output", required=True, help="Output VCF/bedMethyl/MSI/folder path.")
    subparser.add_argument("--stats-json", default=None, help="Optional telemetry stats JSON path.")
    subparser.add_argument("--dataset-id", default="", help="Study dataset_id (e.g. C16-D1).")
    subparser.add_argument("--bed", default=None, help="Optional target BED path.")
    subparser.add_argument("--region", default=None, help="Optional target single region (<chr>:<start>-<end>).")
    subparser.add_argument("--tmpdir", default=None, help="Scratch directory (defaults to $TMPDIR).")
    subparser.add_argument("--threads", type=int, default=4, help="Worker thread count.")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Local <= 2 Mb Arm SoC wrapper runner for VarDictRust clinical-v2-study."
    )
    sub = parser.add_subparsers(dest="tool", required=True)

    p_m2 = sub.add_parser("mutect2", help="gatk Mutect2 -> LearnReadOrientationModel -> FilterMutectCalls.")
    _add_common_args(p_m2)
    p_m2.add_argument("--tumor-sample", default=None)
    p_m2.add_argument("--normal-sample", default=None)

    p_lf = sub.add_parser("lofreq", help="lofreq indelqual --dindel -> lofreq call --call-indels.")
    _add_common_args(p_lf)

    p_f3 = sub.add_parser("filt3r", help="CRAM->FASTQ + FiLT3r --vcf.")
    _add_common_args(p_f3)
    p_f3.add_argument("--kmer-size", type=int, default=12)
    p_f3.add_argument("--flt3-ref", default=None)
    p_f3.add_argument("--single-end", action="store_true")

    p_cr = sub.add_parser("crispresso2", help="CRAM->FASTQ + CRISPResso.")
    _add_common_args(p_cr)
    p_cr.add_argument("--amplicon-seq", default=None)
    p_cr.add_argument("--guide-seq", default=None)
    p_cr.add_argument("--cut-site", default=None)
    p_cr.add_argument("--flank", type=int, default=50)
    p_cr.add_argument("--name", default="crispresso")
    p_cr.add_argument("--single-end", action="store_true")

    p_msi = sub.add_parser("msisensor-pro", help="Cached msisensor-pro scan + msi/pro.")
    _add_common_args(p_msi)
    p_msi.add_argument("--scan-cache-dir", default=None)

    p_mk = sub.add_parser("ont-modkit", help="Conditional whatshap haplotag + modkit pileup (bedMethyl).")
    _add_common_args(p_mk)
    p_mk.add_argument("--phased-vcf", default=None)
    p_mk.add_argument("--haplotag-if-missing", action="store_true")

    p_wh = sub.add_parser("whatshap-haplotag", help="Conditional whatshap haplotag pre-call step.")
    _add_common_args(p_wh)
    p_wh.add_argument("--phased-vcf", required=True)
    p_wh.add_argument("--require-phased-vcf", action="store_true")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.tool == "mutect2":
        rec = run_mutect2_pipeline(
            args.input,
            args.reference,
            args.output,
            bed_path=args.bed,
            region=args.region,
            tumor_sample=args.tumor_sample,
            normal_sample=args.normal_sample,
            stats_json_path=args.stats_json,
            tmpdir=args.tmpdir,
            threads=args.threads,
        )
    elif args.tool == "lofreq":
        rec = run_lofreq_pipeline(
            args.input,
            args.reference,
            args.output,
            bed_path=args.bed,
            region=args.region,
            stats_json_path=args.stats_json,
            tmpdir=args.tmpdir,
            threads=args.threads,
        )
    elif args.tool == "filt3r":
        rec = run_filt3r_pipeline(
            args.input,
            args.reference,
            args.output,
            bed_path=args.bed,
            region=args.region,
            kmer_size=args.kmer_size,
            flt3_ref_fa=args.flt3_ref,
            paired=not bool(args.single_end),
            stats_json_path=args.stats_json,
            tmpdir=args.tmpdir,
            threads=args.threads,
        )
    elif args.tool == "crispresso2":
        rec = run_crispresso_pipeline(
            args.input,
            args.reference,
            args.output,
            bed_path=args.bed,
            region=args.region,
            amplicon_seq=args.amplicon_seq,
            guide_seq=args.guide_seq,
            cut_site=args.cut_site,
            flank=args.flank,
            paired=not bool(args.single_end),
            name=args.name,
            stats_json_path=args.stats_json,
            tmpdir=args.tmpdir,
            threads=args.threads,
        )
    elif args.tool == "msisensor-pro":
        rec = run_msisensor_pro_pipeline(
            args.input,
            args.reference,
            args.output,
            scan_cache_dir=args.scan_cache_dir,
            bed_path=args.bed,
            region=args.region,
            stats_json_path=args.stats_json,
            tmpdir=args.tmpdir,
            threads=args.threads,
        )
    elif args.tool == "ont-modkit":
        rec = run_modkit_pileup_pipeline(
            args.input,
            args.reference,
            args.output,
            bed_path=args.bed,
            region=args.region,
            dataset_id=args.dataset_id,
            phased_vcf=args.phased_vcf,
            haplotag_if_missing=bool(args.haplotag_if_missing),
            stats_json_path=args.stats_json,
            tmpdir=args.tmpdir,
            threads=args.threads,
        )
    elif args.tool == "whatshap-haplotag":
        eff_p, ran = maybe_run_whatshap_haplotag(
            args.input,
            args.reference,
            args.phased_vcf,
            args.output,
            region=args.region,
            threads=args.threads,
            require_phased_vcf=bool(args.require_phased_vcf),
        )
        rec = {"tool": "whatshap-haplotag", "output_path": str(eff_p), "haplotag_applied": ran}
        _write_stats_json(args.stats_json, rec)
    else:
        return 2

    print(json.dumps(rec, sort_keys=True))
    return 0


__all__ = [
    "DEFAULT_FLT3_REGION_GRCH38",
    "HAPLOTAG_CANDIDATE_DATASETS",
    "SUPPORTED_LOCAL_SOC_TOOLS",
    "alignment_has_hp_tags",
    "build_local_soc_wrapper_argv",
    "build_parser",
    "local_soc_output_path",
    "main",
    "maybe_run_whatshap_haplotag",
    "run_crispresso_pipeline",
    "run_filt3r_pipeline",
    "run_lofreq_pipeline",
    "run_modkit_pileup_pipeline",
    "run_msisensor_pro_pipeline",
    "run_mutect2_pipeline",
    "slice_alignment_to_bam",
    "slice_alignment_to_fastq",
]


if __name__ == "__main__":
    raise SystemExit(main())
