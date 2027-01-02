"""
G1-G4 Golden & Fixture Harvester for VarDictRust clinical-v2-study:
- G1 (`extract_closed_locus_bam`): Native 2-pass QNAME / mate / SA:Z / UMI (MI/UG)
  closure producing a coordinate-sorted indexed mini-BAM (`.bam` + `.bai`).
- G2 (`verify_slice_equivalence`): `SliceEquivalenceGate` verifying harvested mini-BAM
  output matches full source BAM/CRAM via `harness/compare_vcf.py` (eps=1e-6).
- G3 (`verify_switch50_tile_seam`): `Switch 50` seam equivalence check asserting
  `--tile-size 100000` == `--tile-size 10000000` (0 seam drops).
- G4 (`verify_switch49_bcftools_norm`): `Switch 49` `bcftools norm -c w -f <ref>`
  0-warning check + symbolic SV header/tag invariants.
- `harvest_pod_goldens_and_fixtures(...) -> HarvestManifest`:
  Runs G1-G4 across all pod cases, writes SHA-256-pinned `harvest_manifest.json`,
  and marks `HARVESTED` in `CheckpointLedger` ONLY when 100% of gates pass (fail-closed).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import secrets
import subprocess
from typing import Any, Mapping, Sequence

import pysam

from lib._conveyor import (
    DEFAULT_CACHE_DIR,
    VALID_PODS,
    load_harness_module,
    resolve_cache_paths,
    validate_media_backups_path,
)
from lib.cohort_stager import record_pod_harvested
from lib.confusion_eval import _build_tool_env, _find_tool, compare_arm_vcfs_parity
from lib.engine_introspector import READONLY_FALLBACK_BIN
from lib.fragmentomics_engine import extract_consensus_mol_id, resolve_bam_contig
from lib.resource_governor import CheckpointLedger

_CONFUSION_RATCHET = load_harness_module("confusion_ratchet")

_CIGAR_TOKEN_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_REF_CONSUMING_OPS = frozenset({"M", "D", "N", "=", "X"})
_BCFTOOLS_LINES_RE = re.compile(
    r"^Lines\s+total/split/joined/realigned/mismatch_removed/dup_removed/skipped:\s*(\d+)/(\d+)/(\d+)/(\d+)/(\d+)/(\d+)/(\d+)\s*$"
)
_CASE_ID_RE = re.compile(r"^[A-Za-z0-9._-]+$")


@dataclass(frozen=True)
class HarvestCase:
    """Specification for harvesting and gating one locus golden/fixture in a pod."""

    case_id: str
    source_bam: Path
    ref_fa: Path
    chrom: str
    start0: int
    end0: int
    sample_name: str
    region: str | None = None
    bed_path: Path | None = None
    extra_args: tuple[str, ...] = ("--compat=off",)
    pad_bp: int = 500
    check_slice_equivalence: bool = True
    check_switch50: bool = False
    check_switch49: bool = True
    extra_vcf_to_norm: Path | None = None
    max_closure_hops: int = 2
    threads: int = 2


@dataclass(frozen=True)
class SliceEquivalenceResult:
    """Result of G2 SliceEquivalenceGate comparing full BAM vs 2-pass closed slice BAM."""

    passed: bool
    full_variant_count: int
    slice_variant_count: int
    diffs: list[str]
    full_vcf: Path
    slice_vcf: Path

    def to_dict(self) -> dict[str, Any]:
        return {
            "passed": self.passed,
            "full_variant_count": self.full_variant_count,
            "slice_variant_count": self.slice_variant_count,
            "diffs": list(self.diffs),
            "full_vcf": str(self.full_vcf),
            "slice_vcf": str(self.slice_vcf),
        }


@dataclass(frozen=True)
class Switch50SeamResult:
    """Result of G3 Switch 50 seam equivalence (`--tile-size 100000` == `--tile-size 10000000`)."""

    passed: bool
    tiled_variant_count: int
    untiled_variant_count: int
    region_span_bp: int
    diffs: list[str]
    tiled_vcf: Path
    untiled_vcf: Path

    def to_dict(self) -> dict[str, Any]:
        return {
            "passed": self.passed,
            "tiled_variant_count": self.tiled_variant_count,
            "untiled_variant_count": self.untiled_variant_count,
            "region_span_bp": self.region_span_bp,
            "diffs": list(self.diffs),
            "tiled_vcf": str(self.tiled_vcf),
            "untiled_vcf": str(self.untiled_vcf),
        }


@dataclass(frozen=True)
class Switch49NormResult:
    """Result of G4 Switch 49 `bcftools norm` 0-warning interoperability gate."""

    passed: bool
    returncode: int
    warning_count: int
    warnings: list[str]
    stderr: str
    lines_summary: dict[str, int]
    norm_vcf: Path

    def to_dict(self) -> dict[str, Any]:
        return {
            "passed": self.passed,
            "returncode": self.returncode,
            "warning_count": self.warning_count,
            "warnings": list(self.warnings),
            "stderr": self.stderr,
            "lines_summary": dict(self.lines_summary),
            "norm_vcf": str(self.norm_vcf),
        }


@dataclass
class HarvestManifest:
    """Durable SHA-256-pinned harvest manifest returned by `harvest_pod_goldens_and_fixtures`."""

    pod_id: str
    manifest_path: Path
    harvest_dir: Path
    artifacts: list[dict[str, Any]]
    slice_equivalence_results: dict[str, dict[str, Any]]
    switch50_results: dict[str, dict[str, Any]]
    switch49_results: dict[str, dict[str, Any]]
    closure_stats: dict[str, dict[str, Any]]
    all_gates_passed: bool
    marked_harvested: bool
    created_utc: str
    errors: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["manifest_path"] = str(self.manifest_path)
        d["harvest_dir"] = str(self.harvest_dir)
        return d


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _resolve_vardictrust_bin(explicit: Path | str | None = None) -> Path:
    if explicit is not None:
        p = Path(explicit)
    elif os.environ.get("VARDICTRUST_BIN"):
        p = Path(os.environ["VARDICTRUST_BIN"])
    elif os.environ.get("VARDICT_BIN"):
        p = Path(os.environ["VARDICT_BIN"])
    else:
        p = READONLY_FALLBACK_BIN
    if not (p.is_file() and os.access(p, os.X_OK)):
        raise FileNotFoundError(f"Executable vardictrust binary not found: {p}")
    return p


def _record_identity(read: pysam.AlignedSegment) -> tuple[Any, ...]:
    return (
        read.query_name,
        read.flag,
        read.reference_id,
        read.reference_start,
        read.cigarstring,
        read.next_reference_id,
        read.next_reference_start,
    )


def parse_sa_tag(sa_val: str) -> list[tuple[str, int, int]]:
    """
    Parse SAM `SA:Z` supplementary alignment tag (`rname,pos,strand,CIGAR,mapQ,NM;...`)
    into 0-based half-open `(rname, start0, end0)` intervals.
    """
    out: list[tuple[str, int, int]] = []
    for entry in sa_val.split(";"):
        entry = entry.strip()
        if not entry:
            continue
        parts = entry.split(",")
        if len(parts) < 4:
            continue
        rname = parts[0]
        try:
            pos0 = max(0, int(parts[1]) - 1)
        except ValueError:
            continue
        cigar = parts[3]
        ref_len = sum(
            int(n) for n, op in _CIGAR_TOKEN_RE.findall(cigar) if op in _REF_CONSUMING_OPS
        )
        out.append((rname, pos0, pos0 + max(1, ref_len)))
    return out


def _load_fasta_references(ref_fa: Path) -> frozenset[str]:
    """Return contig names present in `ref_fa` (via `.fai` index or `pysam.FastaFile`)."""
    fai_path = Path(f"{ref_fa}.fai")
    if fai_path.is_file() and fai_path.stat().st_size > 0:
        contigs: list[str] = []
        with open(fai_path, "r", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                stripped = ln.strip()
                if stripped:
                    contigs.append(stripped.split("\t", 1)[0])
        if contigs:
            return frozenset(contigs)
    with pysam.FastaFile(str(ref_fa)) as fasta_fh:
        return frozenset(fasta_fh.references)


def extract_closed_locus_bam(
    source_path: Path | str,
    out_bam: Path | str,
    chrom: str,
    start0: int,
    end0: int,
    *,
    ref_fa: Path | str | None = None,
    pad_bp: int = 500,
    max_hops: int = 2,
) -> dict[str, Any]:
    """
    G1: Native 2-pass QNAME / mate / `SA:Z` / UMI (`MI`/`UG`) closure extractor.

    Pass 1 fetches reads overlapping `[max(0, start0 - pad_bp), end0 + pad_bp)` on `chrom`
    and records all touched QNAMEs, consensus molecule IDs (`MI`/`UG`), paired mate
    coordinates, and `SA:Z` supplementary alignment coordinates.
    Pass 2 (up to `max_hops` fixed-point iterations) fetches every merged mate, `SA:Z`,
    and UMI neighborhood window and closes all matching QNAMEs and UMI families into a
    coordinate-sorted indexed BAM (`.bam` + `.bai`).
    """
    src_p = Path(source_path)
    out_p = Path(out_bam)
    if not src_p.is_file():
        raise FileNotFoundError(f"Source alignment file not found: {src_p}")
    if start0 < 0 or end0 <= start0:
        raise ValueError(f"Invalid 0-based interval [{start0}, {end0})")
    out_p.parent.mkdir(parents=True, exist_ok=True)

    is_cram = src_p.suffix.lower() == ".cram"
    open_mode = "rc" if is_cram else "rb"
    open_kwargs: dict[str, Any] = {}
    ref_contigs: frozenset[str] | None = None
    if is_cram:
        if ref_fa is None:
            raise ValueError(f"ref_fa is required to slice CRAM file: {src_p}")
        ref_fa_p = Path(ref_fa)
        if not ref_fa_p.is_file():
            raise FileNotFoundError(f"Reference FASTA not found for CRAM slicing: {ref_fa_p}")
        ref_contigs = _load_fasta_references(ref_fa_p)
        open_kwargs["reference_filename"] = str(ref_fa_p)

    with pysam.AlignmentFile(str(src_p), open_mode, **open_kwargs) as af:
        bam_chrom = resolve_bam_contig(af, chrom)
        if bam_chrom is None:
            raise ValueError(f"Contig {chrom!r} not found in alignment header of {src_p}")
        if is_cram and ref_contigs is not None and bam_chrom not in ref_contigs:
            raise ValueError(
                f"Seed contig {bam_chrom!r} (requested {chrom!r}) for CRAM {src_p} "
                f"is absent from reference FASTA {ref_fa}"
            )

        contig_lens = {
            name: af.get_reference_length(name) for name in af.references
        }
        seed_lo = max(0, int(start0) - int(pad_bp))
        seed_hi = min(contig_lens[bam_chrom], int(end0) + int(pad_bp))

        closed_records: dict[tuple[Any, ...], pysam.AlignedSegment] = {}
        seed_keys: set[tuple[Any, ...]] = set()
        seed_qnames: set[str] = set()
        closed_qnames: set[str] = set()
        closed_umis: set[str] = set()

        pending_windows: dict[str, list[tuple[int, int]]] = {}
        sa_targets_seen: set[tuple[str, int, int]] = set()
        skipped_missing_ref_windows = 0
        skipped_missing_ref_contigs_set: set[str] = set()
        skipped_unreadable_mate_windows = 0

        def _register_read_targets(read: pysam.AlignedSegment) -> None:
            nonlocal skipped_missing_ref_windows
            if read.query_name:
                closed_qnames.add(read.query_name)
            mol_id = extract_consensus_mol_id(read)
            if mol_id is not None:
                closed_umis.add(mol_id)

            # Mate window
            if (
                read.is_paired
                and not read.mate_is_unmapped
                and read.next_reference_id is not None
                and read.next_reference_id >= 0
                and read.next_reference_start is not None
                and read.next_reference_start >= 0
            ):
                mate_chrom = af.get_reference_name(read.next_reference_id)
                if mate_chrom in contig_lens:
                    if is_cram and ref_contigs is not None and mate_chrom not in ref_contigs:
                        skipped_missing_ref_windows += 1
                        skipped_missing_ref_contigs_set.add(mate_chrom)
                    else:
                        m_lo = max(0, int(read.next_reference_start) - int(pad_bp))
                        m_hi = min(contig_lens[mate_chrom], int(read.next_reference_start) + max(int(pad_bp), 500))
                        pending_windows.setdefault(mate_chrom, []).append((m_lo, m_hi))

            # SA:Z supplementary alignment windows
            if read.has_tag("SA"):
                for sa_rname, sa_lo, sa_hi in parse_sa_tag(str(read.get_tag("SA"))):
                    sa_targets_seen.add((sa_rname, sa_lo, sa_hi))
                    resolved_sa = resolve_bam_contig(af, sa_rname)
                    if resolved_sa is not None and resolved_sa in contig_lens:
                        if is_cram and ref_contigs is not None and resolved_sa not in ref_contigs:
                            skipped_missing_ref_windows += 1
                            skipped_missing_ref_contigs_set.add(resolved_sa)
                        else:
                            w_lo = max(0, sa_lo - max(int(pad_bp), 250))
                            w_hi = min(contig_lens[resolved_sa], sa_hi + max(int(pad_bp), 250))
                            pending_windows.setdefault(resolved_sa, []).append((w_lo, w_hi))

        # Pass 1: seed window discovery
        min_seed_r = seed_lo
        max_seed_r = seed_hi
        for read in af.fetch(bam_chrom, seed_lo, seed_hi):
            rk = _record_identity(read)
            if rk not in closed_records:
                closed_records[rk] = read
                seed_keys.add(rk)
                if read.query_name:
                    seed_qnames.add(read.query_name)
                if read.reference_start is not None:
                    min_seed_r = min(min_seed_r, read.reference_start)
                if read.reference_end is not None:
                    max_seed_r = max(max_seed_r, read.reference_end)
                _register_read_targets(read)

        # If any UMI families were touched, ensure Pass 2 sweeps the UMI molecule span
        if closed_umis:
            umi_pad = max(int(pad_bp) * 4, 2500)
            u_lo = max(0, min_seed_r - umi_pad)
            u_hi = min(contig_lens[bam_chrom], max_seed_r + umi_pad)
            pending_windows.setdefault(bam_chrom, []).append((u_lo, u_hi))

        # Pass 2: bounded fixed-point closure across mate, SA:Z, and UMI windows
        fetched_windows: dict[str, list[tuple[int, int]]] = {bam_chrom: [(seed_lo, seed_hi)]}
        for _hop in range(max(1, int(max_hops))):
            if not pending_windows:
                break
            batch = pending_windows
            pending_windows = {}
            added_any = False

            for w_chrom, raw_ivs in sorted(batch.items()):
                merged = _CONFUSION_RATCHET.merge_intervals(raw_ivs)
                if is_cram and ref_contigs is not None and w_chrom not in ref_contigs:
                    valid_spans = sum(1 for w_lo, w_hi in merged if w_hi > w_lo)
                    if valid_spans > 0:
                        skipped_missing_ref_windows += valid_spans
                        skipped_missing_ref_contigs_set.add(w_chrom)
                    continue
                for w_lo, w_hi in merged:
                    if w_hi <= w_lo:
                        continue
                    matched_reads: list[tuple[tuple[Any, ...], pysam.AlignedSegment]] = []
                    try:
                        for read in af.fetch(w_chrom, w_lo, w_hi):
                            qname = read.query_name or ""
                            mol_id = extract_consensus_mol_id(read)
                            if qname not in closed_qnames and (mol_id is None or mol_id not in closed_umis):
                                continue
                            rec_id = _record_identity(read)
                            if rec_id not in closed_records:
                                matched_reads.append((rec_id, read))
                    except OSError:
                        if is_cram and w_chrom != bam_chrom:
                            skipped_unreadable_mate_windows += 1
                            continue
                        raise
                    for rec_id, read in matched_reads:
                        if rec_id not in closed_records:
                            closed_records[rec_id] = read
                            added_any = True
                            _register_read_targets(read)
                    fetched_windows.setdefault(w_chrom, []).append((w_lo, w_hi))

            if not added_any:
                break

        # Compute closure diagnostics
        sa_rescued = 0
        mate_rescued = 0
        umi_rescued = 0
        for rk, read in closed_records.items():
            if rk in seed_keys:
                continue
            qname = read.query_name or ""
            if read.is_supplementary or read.has_tag("SA"):
                sa_rescued += 1
            elif qname in seed_qnames:
                mate_rescued += 1
            else:
                umi_rescued += 1

        # Preserve exact source BAM/CRAM read order among ties at identical
        # (reference_id, reference_start) so order-sensitive Welford/f64 boundary
        # statistics (e.g., Switch 44 continuous QSTD at exact 1.25 midpoint)
        # remain 100% invariant between full source alignment and closed slice.
        # Python's Timsort is guaranteed stable, and `closed_records` is populated
        # in source fetch order (Pass 1 seed window first, then Pass 2 hops).
        ordered_reads = sorted(
            closed_records.values(),
            key=lambda r: (
                r.reference_id if r.reference_id >= 0 else 1_000_000_000,
                r.reference_start if r.reference_start is not None else -1,
            ),
        )
        with pysam.AlignmentFile(str(out_p), "wb", header=af.header) as dst:
            for read in ordered_reads:
                dst.write(read)

    pysam.index(str(out_p))
    return {
        "source_bam": str(src_p),
        "out_bam": str(out_p),
        "out_bai": f"{out_p}.bai",
        "chrom": bam_chrom,
        "start0": int(start0),
        "end0": int(end0),
        "pad_bp": int(pad_bp),
        "seed_reads": len(seed_keys),
        "closed_reads": len(closed_records),
        "mate_rescued_reads": mate_rescued,
        "sa_rescued_reads": sa_rescued,
        "umi_rescued_reads": umi_rescued,
        "qname_count": len(closed_qnames),
        "umi_family_count": len(closed_umis),
        "sa_target_count": len(sa_targets_seen),
        "skipped_missing_ref_windows": skipped_missing_ref_windows,
        "skipped_missing_ref_contigs": sorted(skipped_missing_ref_contigs_set),
        "skipped_unreadable_mate_windows": skipped_unreadable_mate_windows,
    }


def _run_vardictrust_vcf(
    *,
    bin_path: Path,
    bam_path: Path,
    ref_fa: Path,
    sample_name: str,
    out_vcf: Path,
    region: str | None = None,
    bed_path: Path | None = None,
    extra_args: Sequence[str] = ("--compat=off",),
    threads: int = 2,
) -> Path:
    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    argv: list[str] = [
        str(bin_path),
        "-G",
        str(ref_fa),
        "-b",
        str(bam_path),
        "-N",
        sample_name,
        "-th",
        str(threads),
        *[str(tok) for tok in extra_args],
        "--output",
        str(out_vcf),
    ]
    if region is not None:
        argv.extend(["-R", region])
    elif bed_path is not None:
        argv.append(str(bed_path))
    else:
        raise ValueError("Either region or bed_path must be specified for VarDictRust execution")

    res = subprocess.run(argv, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(
            f"vardictrust failed (rc={res.returncode}) on {bam_path}: {res.stderr.strip()}"
        )
    return out_vcf


def verify_slice_equivalence(
    source_bam: Path | str,
    slice_bam: Path | str,
    ref_fa: Path | str,
    sample_name: str,
    out_dir: Path | str,
    *,
    region: str | None = None,
    bed_path: Path | str | None = None,
    extra_args: Sequence[str] = ("--compat=off",),
    vardictrust_bin: Path | str | None = None,
    threads: int = 2,
    eps: float = 1e-6,
) -> SliceEquivalenceResult:
    """
    G2 (`SliceEquivalenceGate`): Prove that running VarDictRust on the 2-pass closed
    slice mini-BAM matches the full source BAM/CRAM via `harness/compare_vcf.py`.
    """
    bin_p = _resolve_vardictrust_bin(vardictrust_bin)
    out_p = Path(out_dir)
    out_p.mkdir(parents=True, exist_ok=True)
    bed_p = Path(bed_path) if bed_path is not None else None

    full_vcf = _run_vardictrust_vcf(
        bin_path=bin_p,
        bam_path=Path(source_bam),
        ref_fa=Path(ref_fa),
        sample_name=sample_name,
        out_vcf=out_p / "slice_gate_full.vcf",
        region=region,
        bed_path=bed_p,
        extra_args=extra_args,
        threads=threads,
    )
    slice_vcf = _run_vardictrust_vcf(
        bin_path=bin_p,
        bam_path=Path(slice_bam),
        ref_fa=Path(ref_fa),
        sample_name=sample_name,
        out_vcf=out_p / "slice_gate_mini.vcf",
        region=region,
        bed_path=bed_p,
        extra_args=extra_args,
        threads=threads,
    )

    cmp_res = compare_arm_vcfs_parity(full_vcf, slice_vcf, eps=eps)
    return SliceEquivalenceResult(
        passed=bool(cmp_res["match"]),
        full_variant_count=int(cmp_res["ref_count"]),
        slice_variant_count=int(cmp_res["cand_count"]),
        diffs=list(cmp_res["errors"]),
        full_vcf=full_vcf,
        slice_vcf=slice_vcf,
    )


def _strip_tile_size_args(args: Sequence[str]) -> list[str]:
    cleaned: list[str] = []
    skip_next = False
    for tok in args:
        s = str(tok)
        if skip_next:
            skip_next = False
            continue
        if s == "--tile-size":
            skip_next = True
            continue
        if s.startswith("--tile-size="):
            continue
        cleaned.append(s)
    return cleaned


def _region_span_bp(region: str | None, bed_path: Path | None) -> int:
    if region is not None:
        m = re.match(r"^[^:]+:(\d+)-(\d+)(?::.*)?$", region.strip())
        if m:
            return max(0, int(m.group(2)) - int(m.group(1)) + 1)
    if bed_path is not None and bed_path.is_file():
        return int(_CONFUSION_RATCHET.interval_union_bases(_CONFUSION_RATCHET.parse_bed_intervals(bed_path)))
    return 0


def verify_switch50_tile_seam(
    bam_path: Path | str,
    ref_fa: Path | str,
    sample_name: str,
    out_dir: Path | str,
    *,
    region: str | None = None,
    bed_path: Path | str | None = None,
    extra_args: Sequence[str] = ("--compat=off",),
    vardictrust_bin: Path | str | None = None,
    threads: int = 2,
    eps: float = 1e-6,
) -> Switch50SeamResult:
    """
    G3 (`Switch 50` seam gate): Assert `--tile-size 100000` (100 kbp tiled) produces
    exact equivalent calls to `--tile-size 10000000` (untiled reference) with 0 seam drops.
    """
    bin_p = _resolve_vardictrust_bin(vardictrust_bin)
    out_p = Path(out_dir)
    out_p.mkdir(parents=True, exist_ok=True)
    bed_p = Path(bed_path) if bed_path is not None else None
    base_args = _strip_tile_size_args(extra_args)

    tiled_vcf = _run_vardictrust_vcf(
        bin_path=bin_p,
        bam_path=Path(bam_path),
        ref_fa=Path(ref_fa),
        sample_name=sample_name,
        out_vcf=out_p / "switch50_tile_100k.vcf",
        region=region,
        bed_path=bed_p,
        extra_args=[*base_args, "--tile-size", "100000"],
        threads=threads,
    )
    untiled_vcf = _run_vardictrust_vcf(
        bin_path=bin_p,
        bam_path=Path(bam_path),
        ref_fa=Path(ref_fa),
        sample_name=sample_name,
        out_vcf=out_p / "switch50_tile_10m.vcf",
        region=region,
        bed_path=bed_p,
        extra_args=[*base_args, "--tile-size", "10000000"],
        threads=threads,
    )

    cmp_res = compare_arm_vcfs_parity(untiled_vcf, tiled_vcf, eps=eps)
    return Switch50SeamResult(
        passed=bool(cmp_res["match"]),
        tiled_variant_count=int(cmp_res["cand_count"]),
        untiled_variant_count=int(cmp_res["ref_count"]),
        region_span_bp=_region_span_bp(region, bed_p),
        diffs=list(cmp_res["errors"]),
        tiled_vcf=tiled_vcf,
        untiled_vcf=untiled_vcf,
    )


def verify_switch49_bcftools_norm(
    vcf_path: Path | str,
    ref_fa: Path | str,
    *,
    out_norm_vcf: Path | str | None = None,
    env: Mapping[str, str] | None = None,
) -> Switch49NormResult:
    """
    G4 (`Switch 49` interoperability gate): Run `bcftools norm -c w -f <ref_fa>` and
    require exit code 0, ZERO warning/error lines, 0 ref mismatches, and valid Switch 49
    symbolic SV header/tag invariants when symbolic `<...>` records are present.
    """
    vcf_p = Path(vcf_path)
    fa_p = Path(ref_fa)
    if not vcf_p.is_file():
        raise FileNotFoundError(f"VCF file not found: {vcf_p}")
    if not fa_p.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {fa_p}")

    tool_env = _build_tool_env(env)
    bcftools = _find_tool("bcftools", tool_env)

    norm_p = Path(out_norm_vcf) if out_norm_vcf is not None else vcf_p.with_suffix(".norm.vcf")
    norm_p.parent.mkdir(parents=True, exist_ok=True)

    res = subprocess.run(
        [bcftools, "norm", "-c", "w", "-f", str(fa_p), "-O", "v", "-o", str(norm_p), str(vcf_p)],
        env=tool_env,
        capture_output=True,
        text=True,
        check=False,
    )

    warnings: list[str] = []
    lines_summary: dict[str, int] = {}
    for raw_ln in res.stderr.splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        m = _BCFTOOLS_LINES_RE.match(ln)
        if m:
            keys = ("total", "split", "joined", "realigned", "mismatch_removed", "dup_removed", "skipped")
            lines_summary = {k: int(m.group(i + 1)) for i, k in enumerate(keys)}
            continue
        warnings.append(ln)

    if lines_summary.get("mismatch_removed", 0) > 0:
        warnings.append(f"bcftools norm reported mismatch_removed={lines_summary['mismatch_removed']}")
    if lines_summary.get("skipped", 0) > 0:
        warnings.append(f"bcftools norm reported skipped={lines_summary['skipped']}")

    # Verify Switch 49 symbolic SV header/INFO invariants if any symbolic alleles exist
    if str(vcf_p).endswith((".gz", ".bgz")):
        with gzip.open(vcf_p, "rt", encoding="utf-8", errors="replace") as vfh:
            vcf_text = vfh.read()
    else:
        vcf_text = vcf_p.read_text(encoding="utf-8", errors="replace")
    has_symbolic = False
    for ln in vcf_text.splitlines():
        if not ln or ln.startswith("#"):
            continue
        cols = ln.split("\t")
        if len(cols) >= 8 and any(a.startswith("<") and a.endswith(">") for a in cols[4].split(",")):
            has_symbolic = True
            if "InDelLikely" in cols[7]:
                warnings.append(f"Switch 49 violation: symbolic SV at {cols[0]}:{cols[1]} stamped with InDelLikely")
    if has_symbolic:
        if "##INFO=<ID=SVLEN,Number=A,Type=Integer" not in vcf_text:
            warnings.append("Switch 49 violation: missing ##INFO=<ID=SVLEN,Number=A,Type=Integer> header")
        if "##ALT=<ID=INS," not in vcf_text:
            warnings.append("Switch 49 violation: missing ##ALT=<ID=INS,...> header")

    passed = res.returncode == 0 and len(warnings) == 0
    return Switch49NormResult(
        passed=passed,
        returncode=res.returncode,
        warning_count=len(warnings),
        warnings=warnings,
        stderr=res.stderr,
        lines_summary=lines_summary,
        norm_vcf=norm_p,
    )


def harvest_pod_goldens_and_fixtures(
    pod_id: str,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    *,
    cases: Sequence[HarvestCase],
    out_dir: Path | str | None = None,
    ledger: CheckpointLedger | None = None,
    vardictrust_bin: Path | str | None = None,
    strict: bool = True,
) -> HarvestManifest:
    """
    Execute the complete G1-G4 golden & fixture harvest pipeline for `pod_id`:
      - G1: 2-pass QNAME/mate/SA:Z/UMI closure into indexed mini-BAMs
      - G2: SliceEquivalenceGate (mini-BAM == full source BAM)
      - G3: Switch 50 seam equivalence (`100 kbp == --tile-size 10000000`)
      - G4: Switch 49 `bcftools norm` 0-warning verification
      - SHA-256 manifest emission (`harvest_manifest.json`)
      - Fail-closed `CheckpointLedger` `HARVESTED` recording (ONLY when all gates pass).
    """
    if pod_id not in VALID_PODS:
        raise ValueError(f"Invalid pod_id {pod_id!r}; expected one of {sorted(VALID_PODS)}")
    if not cases:
        raise ValueError("cases must be non-empty")

    study_root, _ = resolve_cache_paths(cache_dir)
    harvest_dir = validate_media_backups_path(
        Path(out_dir) if out_dir is not None else (study_root / "harvest" / pod_id),
        label="harvest_dir",
    )
    harvest_dir.mkdir(parents=True, exist_ok=True)
    bin_p = _resolve_vardictrust_bin(vardictrust_bin)

    artifacts: list[dict[str, Any]] = []
    slice_results: dict[str, dict[str, Any]] = {}
    sw50_results: dict[str, dict[str, Any]] = {}
    sw49_results: dict[str, dict[str, Any]] = {}
    closure_stats_map: dict[str, dict[str, Any]] = {}
    errors: list[str] = []

    def _record_artifact(kind: str, case_id: str, path: Path) -> None:
        if path.is_file():
            artifacts.append(
                {
                    "kind": kind,
                    "case_id": case_id,
                    "path": str(path),
                    "sha256": _sha256_file(path),
                    "size_bytes": path.stat().st_size,
                }
            )

    for case in cases:
        if not _CASE_ID_RE.fullmatch(case.case_id):
            raise ValueError(f"Invalid HarvestCase.case_id: {case.case_id!r}")
        case_dir = harvest_dir / case.case_id
        case_dir.mkdir(parents=True, exist_ok=True)
        mini_bam = case_dir / f"{case.case_id}.closed.bam"
        mini_bai = Path(f"{mini_bam}.bai")
        receipt_p = case_dir / "case_harvest_receipt.json"
        bin_st = bin_p.stat()
        expected_key = {
            "bin_path": str(bin_p),
            "bin_size": bin_st.st_size,
            "bin_mtime": round(bin_st.st_mtime, 3),
            "chrom": case.chrom,
            "start0": int(case.start0),
            "end0": int(case.end0),
            "extra_args": [str(a) for a in case.extra_args],
            "pad_bp": int(case.pad_bp),
            "check_slice_equivalence": bool(case.check_slice_equivalence),
            "check_switch50": bool(case.check_switch50),
            "check_switch49": bool(case.check_switch49),
        }
        if receipt_p.is_file() and mini_bam.is_file() and mini_bai.is_file():
            try:
                prev_rec = json.loads(receipt_p.read_text(encoding="utf-8"))
                prev_closure = prev_rec.get("closure_stats") or {}
                prev_artifacts = list(prev_rec.get("artifacts") or [])
                if (
                    isinstance(prev_rec, Mapping)
                    and prev_rec.get("passed") is True
                    and prev_rec.get("key") == expected_key
                    and int(prev_closure.get("seed_reads") or 0) > 0
                    and all(Path(str(a.get("path") or "")).is_file() for a in prev_artifacts)
                ):
                    print(f"[harvest] RESUME-SKIP passed case={case.case_id}", flush=True)
                    closure_stats_map[case.case_id] = dict(prev_closure)
                    if isinstance(prev_rec.get("slice_result"), Mapping):
                        slice_results[case.case_id] = dict(prev_rec["slice_result"])
                    if isinstance(prev_rec.get("sw50_result"), Mapping):
                        sw50_results[case.case_id] = dict(prev_rec["sw50_result"])
                    if isinstance(prev_rec.get("sw49_result"), Mapping):
                        sw49_results[case.case_id] = dict(prev_rec["sw49_result"])
                    artifacts.extend(prev_artifacts)
                    continue
            except (OSError, ValueError, TypeError):
                pass

        err_count_before = len(errors)
        art_idx_before = len(artifacts)

        # G1: 2-pass QNAME / mate / SA:Z / UMI closure
        c_stats = extract_closed_locus_bam(
            source_path=case.source_bam,
            out_bam=mini_bam,
            chrom=case.chrom,
            start0=case.start0,
            end0=case.end0,
            ref_fa=case.ref_fa,
            pad_bp=case.pad_bp,
            max_hops=case.max_closure_hops,
        )
        closure_stats_map[case.case_id] = c_stats
        _record_artifact("closed_minibam", case.case_id, mini_bam)
        _record_artifact("closed_minibam_bai", case.case_id, Path(f"{mini_bam}.bai"))

        golden_vcf: Path | None = None

        # G2: SliceEquivalenceGate
        if case.check_slice_equivalence:
            eq_res = verify_slice_equivalence(
                source_bam=case.source_bam,
                slice_bam=mini_bam,
                ref_fa=case.ref_fa,
                sample_name=case.sample_name,
                out_dir=case_dir,
                region=case.region,
                bed_path=case.bed_path,
                extra_args=case.extra_args,
                vardictrust_bin=bin_p,
                threads=case.threads,
            )
            slice_results[case.case_id] = eq_res.to_dict()
            golden_vcf = eq_res.slice_vcf
            _record_artifact("slice_golden_vcf", case.case_id, eq_res.slice_vcf)
            if not eq_res.passed:
                errors.append(
                    f"{case.case_id}: SliceEquivalenceGate FAILED ({'; '.join(eq_res.diffs[:5])})"
                )
        else:
            golden_vcf = _run_vardictrust_vcf(
                bin_path=bin_p,
                bam_path=mini_bam,
                ref_fa=case.ref_fa,
                sample_name=case.sample_name,
                out_vcf=case_dir / f"{case.case_id}.golden.vcf",
                region=case.region,
                bed_path=case.bed_path,
                extra_args=case.extra_args,
                threads=case.threads,
            )
            _record_artifact("slice_golden_vcf", case.case_id, golden_vcf)

        # G3: Switch 50 100 kbp == --tile-size 10000000 seam check
        if case.check_switch50:
            sw50 = verify_switch50_tile_seam(
                bam_path=case.source_bam,
                ref_fa=case.ref_fa,
                sample_name=case.sample_name,
                out_dir=case_dir,
                region=case.region,
                bed_path=case.bed_path,
                extra_args=case.extra_args,
                vardictrust_bin=bin_p,
                threads=case.threads,
            )
            sw50_results[case.case_id] = sw50.to_dict()
            _record_artifact("switch50_tiled_100k_vcf", case.case_id, sw50.tiled_vcf)
            _record_artifact("switch50_untiled_10m_vcf", case.case_id, sw50.untiled_vcf)
            if not sw50.passed:
                errors.append(
                    f"{case.case_id}: Switch 50 seam check FAILED ({'; '.join(sw50.diffs[:5])})"
                )

        # G4: Switch 49 bcftools norm 0-warning check
        if case.check_switch49:
            target_vcf = case.extra_vcf_to_norm if case.extra_vcf_to_norm is not None else golden_vcf
            assert target_vcf is not None
            sw49 = verify_switch49_bcftools_norm(
                target_vcf,
                case.ref_fa,
                out_norm_vcf=case_dir / f"{case.case_id}.norm.vcf",
            )
            sw49_results[case.case_id] = sw49.to_dict()
            if sw49.norm_vcf.is_file():
                _record_artifact("switch49_norm_vcf", case.case_id, sw49.norm_vcf)
            if not sw49.passed:
                errors.append(
                    f"{case.case_id}: Switch 49 bcftools norm FAILED (rc={sw49.returncode}, "
                    f"warnings={sw49.warning_count}: {'; '.join(sw49.warnings[:3])})"
                )

        if len(errors) == err_count_before:
            receipt_payload = {
                "case_id": case.case_id,
                "passed": True,
                "key": expected_key,
                "closure_stats": c_stats,
                "slice_result": slice_results.get(case.case_id),
                "sw50_result": sw50_results.get(case.case_id),
                "sw49_result": sw49_results.get(case.case_id),
                "artifacts": artifacts[art_idx_before:],
            }
            tmp_rec = receipt_p.with_name(f".{receipt_p.name}.tmp.{os.getpid()}.{secrets.token_hex(4)}")
            try:
                tmp_rec.write_text(json.dumps(receipt_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
                os.replace(tmp_rec, receipt_p)
            finally:
                tmp_rec.unlink(missing_ok=True)

    all_passed = len(errors) == 0
    marked = False
    if all_passed and ledger is not None:
        record_pod_harvested(ledger, pod_id)
        marked = True

    manifest_path = harvest_dir / "harvest_manifest.json"
    manifest = HarvestManifest(
        pod_id=pod_id,
        manifest_path=manifest_path,
        harvest_dir=harvest_dir,
        artifacts=artifacts,
        slice_equivalence_results=slice_results,
        switch50_results=sw50_results,
        switch49_results=sw49_results,
        closure_stats=closure_stats_map,
        all_gates_passed=all_passed,
        marked_harvested=marked,
        created_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        errors=errors,
    )
    tmp_manifest = manifest_path.with_suffix(".json.tmp")
    tmp_manifest.write_text(json.dumps(manifest.to_dict(), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp_manifest, manifest_path)

    if strict and not all_passed:
        raise RuntimeError(f"Pod {pod_id} harvest failed fail-closed gate(s): {'; '.join(errors)}")

    return manifest


__all__ = [
    "HarvestCase",
    "HarvestManifest",
    "SliceEquivalenceResult",
    "Switch49NormResult",
    "Switch50SeamResult",
    "extract_closed_locus_bam",
    "harvest_pod_goldens_and_fixtures",
    "parse_sa_tag",
    "verify_slice_equivalence",
    "verify_switch49_bcftools_norm",
    "verify_switch50_tile_seam",
]
