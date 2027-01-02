"""
Publication-grade IGV-like locus pileup renderer & offline HTML report builder:
- render_locus_pileup(..., out_png, out_svg):
  * Exact 2400x1800 300-DPI PNG + vector SVG, both strictly < 50 MiB.
  * Forces zero-spill MPLCONFIGDIR under /mnt/media_backups/.../tmp and Agg backend.
  * Multi-track layout: coverage + allele base composition, reference ribbon,
    packed ALT/REF strand-colored alignments with mismatches, indels, and soft/hard clips,
    plus Tier D1 fragmentomics header metadata.
- build_igv_html_report(..., max_exemplars=25):
  * Deterministic severity-ordered cap at max_exemplars (default 25).
  * Fully HTML-escaped offline HTML5 report with class filter controls and PNG/SVG view.
"""

from __future__ import annotations

from dataclasses import dataclass
import html
import os
from pathlib import Path
from typing import Any, Mapping, Sequence

from PIL import Image
import pysam

from lib._conveyor import DEFAULT_CACHE_DIR, resolve_cache_paths, validate_media_backups_path
from lib.fragmentomics_engine import (
    TierD1Geometry,
    classify_read_allele,
    compute_locus_fragmentomics_from_open,
    resolve_bam_contig,
)

PILEUP_WIDTH_PX = 2400
PILEUP_HEIGHT_PX = 1800
PILEUP_DPI = 300
MAX_OUTPUT_BYTES = 50 * 1024 * 1024
DEFAULT_MAX_EXEMPLARS = 25

_BASE_COLORS: dict[str, str] = {
    "A": "#2ca02c",
    "C": "#1f77b4",
    "G": "#ff7f0e",
    "T": "#d62728",
    "N": "#7f7f7f",
}
_CLASS_PRIORITY: dict[str, int] = {
    "REG": 0,
    "FN": 1,
    "IMP": 2,
    "FP": 3,
    "TP": 4,
    "RAW_ALT": 5,
}


@dataclass(frozen=True)
class PileupRenderResult:
    """Verified rendering receipt for `render_locus_pileup`."""

    png_path: Path
    svg_path: Path
    width_px: int
    height_px: int
    dpi: int
    png_bytes: int
    svg_bytes: int
    reads_plotted: int
    total_reads_fetched: int
    tier_d1: TierD1Geometry
    mplconfigdir: Path


@dataclass(frozen=True)
class IgvReportResult:
    """Summary receipt for `build_igv_html_report`."""

    html_path: Path
    included_count: int
    total_candidates: int
    truncated_count: int
    max_exemplars: int
    html_bytes: int


def _configure_sandbox_mpl(cache_dir: Path | str = DEFAULT_CACHE_DIR) -> Path:
    """Enforce zero-spill MPLCONFIGDIR strictly inside <study_root>/tmp before matplotlib import."""
    study_root, _ = resolve_cache_paths(cache_dir)
    mpl_dir = validate_media_backups_path(study_root / "tmp" / "mplconfig", label="MPLCONFIGDIR")
    mpl_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(mpl_dir)

    import matplotlib

    matplotlib.use("Agg", force=True)
    return mpl_dir


def _resolve_fasta_contig(fasta: pysam.FastaFile, chrom: str) -> str | None:
    refs = fasta.references
    if chrom in refs:
        return chrom
    if chrom.startswith("chr"):
        alt = chrom[3:]
        if alt in refs:
            return alt
        if chrom == "chrM" and "MT" in refs:
            return "MT"
    else:
        alt = f"chr{chrom}"
        if alt in refs:
            return alt
        if chrom == "MT" and "chrM" in refs:
            return "chrM"
    return None


def _pack_reads_into_lanes(
    reads: Sequence[tuple[pysam.AlignedSegment, str]],
    gap_bp: int = 2,
) -> list[tuple[int, pysam.AlignedSegment, str]]:
    """Greedily pack reads into non-overlapping horizontal display lanes (ALT reads first)."""
    placed: list[tuple[int, pysam.AlignedSegment, str]] = []
    lane_ends: list[int] = []

    for read, label in reads:
        r_start = int(read.reference_start)
        r_end = int(read.reference_end)
        chosen_lane = -1
        for idx, end_pos in enumerate(lane_ends):
            if r_start >= end_pos + gap_bp:
                chosen_lane = idx
                lane_ends[idx] = r_end
                break
        if chosen_lane == -1:
            chosen_lane = len(lane_ends)
            lane_ends.append(r_end)
        placed.append((chosen_lane, read, label))
    return placed


def render_locus_pileup(
    bam_path: Path | str,
    ref_fa: Path | str,
    chrom: str,
    pos1: int,
    ref: str,
    alt: str,
    out_png: Path | str,
    out_svg: Path | str,
    *,
    window_bp: int = 75,
    max_reads: int = 120,
    title: str | None = None,
    annotations: Mapping[str, Any] | None = None,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    single_primer: bool = False,
) -> PileupRenderResult:
    """
    Render an IGV-style multi-panel pileup figure at exact 2400x1800 (300 DPI) PNG
    and vector SVG (< 50 MiB each), keeping MPLCONFIGDIR strictly under `$CACHE/tmp`.
    """
    bam_p = Path(bam_path)
    fa_p = Path(ref_fa)
    png_p = Path(out_png)
    svg_p = Path(out_svg)
    if not bam_p.is_file():
        raise FileNotFoundError(f"Alignment file not found: {bam_p}")
    if not fa_p.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {fa_p}")
    if pos1 < 1:
        raise ValueError(f"pos1 must be >= 1, got {pos1!r}")

    mpl_dir = _configure_sandbox_mpl(cache_dir)
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    png_p.parent.mkdir(parents=True, exist_ok=True)
    svg_p.parent.mkdir(parents=True, exist_ok=True)

    pos0 = pos1 - 1
    win_start0 = max(0, pos0 - int(window_bp))
    win_end0 = pos0 + max(1, len(ref)) + int(window_bp)
    span_len = max(1, win_end0 - win_start0)

    # Fetch reference sequence
    with pysam.FastaFile(str(fa_p)) as fa:
        fa_chrom = _resolve_fasta_contig(fa, chrom)
        if fa_chrom is not None:
            ctg_len = fa.get_reference_length(fa_chrom)
            win_end0 = min(win_end0, ctg_len)
            span_len = max(1, win_end0 - win_start0)
            ref_seq = fa.fetch(fa_chrom, win_start0, win_end0).upper()
        else:
            ref_seq = "N" * span_len

    is_cram = bam_p.suffix.lower() == ".cram"
    open_mode = "rc" if is_cram else "rb"
    open_kwargs: dict[str, Any] = {"reference_filename": str(fa_p)} if is_cram else {}

    alt_reads: list[pysam.AlignedSegment] = []
    ref_reads: list[pysam.AlignedSegment] = []
    other_reads: list[pysam.AlignedSegment] = []
    cov_total = [0] * span_len
    cov_base: dict[str, list[int]] = {b: [0] * span_len for b in ("A", "C", "G", "T", "N")}
    alt_fwd = alt_rev = ref_fwd = ref_rev = 0

    with pysam.AlignmentFile(str(bam_p), open_mode, **open_kwargs) as af:
        tier_d1 = compute_locus_fragmentomics_from_open(
            af, chrom, pos1, ref, alt, single_primer=single_primer
        )
        bam_chrom = resolve_bam_contig(af, chrom)
        if bam_chrom is not None:
            for read in af.fetch(bam_chrom, win_start0, win_end0):
                if (
                    read.is_unmapped
                    or read.is_secondary
                    or read.is_supplementary
                    or read.is_qcfail
                    or read.is_duplicate
                    or read.query_sequence is None
                    or not read.cigartuples
                ):
                    continue
                lbl, _ = classify_read_allele(read, pos0, ref, alt)
                if lbl == "ALT":
                    alt_reads.append(read)
                    if read.is_reverse:
                        alt_rev += 1
                    else:
                        alt_fwd += 1
                elif lbl == "REF":
                    ref_reads.append(read)
                    if read.is_reverse:
                        ref_rev += 1
                    else:
                        ref_fwd += 1
                else:
                    other_reads.append(read)

                # Accumulate coverage & mismatch base counts across window
                seq = read.query_sequence.upper()
                rpos = read.reference_start
                qpos = 0
                for op, length in read.cigartuples:
                    if op in (0, 7, 8):
                        ov_lo = max(rpos, win_start0)
                        ov_hi = min(rpos + length, win_end0)
                        if ov_hi > ov_lo:
                            for rp in range(ov_lo, ov_hi):
                                idx = rp - win_start0
                                cov_total[idx] += 1
                                b = seq[qpos + (rp - rpos)]
                                cov_base[b if b in cov_base else "N"][idx] += 1
                        rpos += length
                        qpos += length
                    elif op in (1, 4):
                        qpos += length
                    elif op in (2, 3):
                        rpos += length

    total_fetched = len(alt_reads) + len(ref_reads) + len(other_reads)

    # Prioritize ALT reads at top, then balanced REF/other reads capped at max_reads
    alt_reads.sort(key=lambda r: (r.reference_start, r.is_reverse, r.query_name or ""))
    ref_reads.sort(key=lambda r: (r.reference_start, r.is_reverse, r.query_name or ""))
    other_reads.sort(key=lambda r: (r.reference_start, r.is_reverse, r.query_name or ""))

    max_alt_keep = min(len(alt_reads), max(1, max_reads // 2))
    selected_alt = alt_reads[:max_alt_keep]
    remaining = max(0, max_reads - len(selected_alt))
    if len(ref_reads) > remaining and remaining > 0:
        # Deterministic even stride sampling for compact, legible SVG/PNG
        step = len(ref_reads) / float(remaining)
        selected_ref = [ref_reads[int(i * step)] for i in range(remaining)]
    else:
        selected_ref = ref_reads[:remaining]
    rem_other = max(0, max_reads - len(selected_alt) - len(selected_ref))
    selected_other = other_reads[:rem_other]

    # Pack ALT group first, then REF/other below a visual separator lane
    alt_placed = _pack_reads_into_lanes([(r, "ALT") for r in selected_alt])
    alt_lanes = (max((lane for lane, _, _ in alt_placed), default=-1) + 1) if alt_placed else 0
    bg_placed_raw = _pack_reads_into_lanes(
        [(r, "REF") for r in selected_ref] + [(r, "OTHER") for r in selected_other]
    )
    lane_offset = alt_lanes + (1 if alt_lanes > 0 and bg_placed_raw else 0)
    all_placed = alt_placed + [(lane + lane_offset, r, lbl) for lane, r, lbl in bg_placed_raw]
    total_lanes = max((lane for lane, _, _ in all_placed), default=0) + 1

    fig = plt.figure(
        figsize=(PILEUP_WIDTH_PX / PILEUP_DPI, PILEUP_HEIGHT_PX / PILEUP_DPI),
        dpi=PILEUP_DPI,
        facecolor="white",
    )
    try:
        gs = fig.add_gridspec(
            3,
            1,
            height_ratios=[1.15, 0.28, 3.8],
            hspace=0.06,
            left=0.08,
            right=0.97,
            top=0.87,
            bottom=0.09,
        )
        ax_cov = fig.add_subplot(gs[0])
        ax_ref = fig.add_subplot(gs[1], sharex=ax_cov)
        ax_reads = fig.add_subplot(gs[2], sharex=ax_cov)

        xs = [win_start0 + 1 + i for i in range(span_len)]
        target_lo = pos1 - 0.5
        target_hi = pos1 + max(1, len(ref)) - 0.5

        # Panel 1: Coverage + variant base composition
        ax_cov.fill_between(xs, cov_total, step="mid", color="#d9d9d9", alpha=0.85, linewidth=0.5)
        ax_cov.step(xs, cov_total, where="mid", color="#525252", linewidth=0.8)
        for i, x1 in enumerate(xs):
            tot = cov_total[i]
            if tot <= 0:
                continue
            ref_b = ref_seq[i] if i < len(ref_seq) else "N"
            non_ref = tot - cov_base.get(ref_b, [0] * span_len)[i]
            if non_ref / float(tot) >= 0.01 or (pos1 <= x1 < pos1 + max(1, len(ref))):
                bottom = 0
                for b in ("A", "C", "G", "T"):
                    if b == ref_b:
                        continue
                    cnt = cov_base[b][i]
                    if cnt > 0:
                        ax_cov.bar(
                            x1,
                            cnt,
                            bottom=bottom,
                            width=0.9,
                            color=_BASE_COLORS[b],
                            edgecolor="none",
                            linewidth=0,
                        )
                        bottom += cnt
        ax_cov.axvspan(target_lo, target_hi, color="#fee08b", alpha=0.35, zorder=0)
        ax_cov.set_ylabel("Depth", fontsize=8, fontweight="bold")
        ax_cov.tick_params(labelbottom=False, labelsize=7)
        ax_cov.spines["top"].set_visible(False)
        ax_cov.spines["right"].set_visible(False)
        ax_cov.set_ylim(0, max(max(cov_total, default=1) * 1.12, 2))

        # Panel 2: Reference ribbon
        for i, x1 in enumerate(xs):
            b = ref_seq[i] if i < len(ref_seq) else "N"
            ax_ref.add_patch(
                Rectangle(
                    (x1 - 0.5, 0.0),
                    1.0,
                    1.0,
                    facecolor=_BASE_COLORS.get(b, "#bdbdbd"),
                    edgecolor="none",
                    alpha=0.85,
                )
            )
            if span_len <= 170:
                ax_ref.text(
                    x1,
                    0.5,
                    b,
                    ha="center",
                    va="center",
                    fontsize=4.2 if span_len > 110 else 5.4,
                    color="white",
                    fontweight="bold",
                    family="monospace",
                )
        ax_ref.axvspan(target_lo, target_hi, facecolor="none", edgecolor="#111111", linewidth=1.1)
        ax_ref.set_ylim(0, 1)
        ax_ref.set_yticks([])
        ax_ref.set_ylabel("Ref", fontsize=8, fontweight="bold", rotation=0, labelpad=14, va="center")
        ax_ref.tick_params(labelbottom=False)
        for sp in ("top", "right", "bottom"):
            ax_ref.spines[sp].set_visible(False)

        # Panel 3: Packed alignment pileup
        ax_reads.axvspan(target_lo, target_hi, color="#fff7bc", alpha=0.45, zorder=0)
        if alt_lanes > 0 and bg_placed_raw:
            ax_reads.axhline(alt_lanes - 0.05, color="#b2182b", linestyle="--", linewidth=0.7, alpha=0.7)

        bar_h = 0.72
        for lane, read, lbl in all_placed:
            y_bot = lane + (1.0 - bar_h) / 2.0
            r_start1 = max(win_start0 + 1, int(read.reference_start) + 1)
            r_end1 = min(win_end0, int(read.reference_end))
            if r_end1 < r_start1:
                continue
            base_color = "#f4a582" if read.is_reverse else "#92c5de"
            edge_color = "#b2182b" if lbl == "ALT" else "#636363"
            edge_lw = 0.6 if lbl == "ALT" else 0.25

            ax_reads.add_patch(
                Rectangle(
                    (r_start1 - 0.5, y_bot),
                    max(0.8, r_end1 - r_start1 + 1.0),
                    bar_h,
                    facecolor=base_color,
                    edgecolor=edge_color,
                    linewidth=edge_lw,
                    zorder=2,
                )
            )

            # Draw mismatches, deletions, insertions, and soft/hard clips
            seq = read.query_sequence.upper()
            rpos = read.reference_start
            qpos = 0
            for c_idx, (op, length) in enumerate(read.cigartuples):
                if op in (0, 7, 8):
                    ov_lo = max(rpos, win_start0)
                    ov_hi = min(rpos + length, win_end0)
                    for rp in range(ov_lo, ov_hi):
                        rb = ref_seq[rp - win_start0] if (rp - win_start0) < len(ref_seq) else "N"
                        qb = seq[qpos + (rp - rpos)]
                        if qb != rb:
                            ax_reads.add_patch(
                                Rectangle(
                                    (rp + 0.5, y_bot),
                                    1.0,
                                    bar_h,
                                    facecolor=_BASE_COLORS.get(qb, "#7f7f7f"),
                                    edgecolor="none",
                                    zorder=3,
                                )
                            )
                    rpos += length
                    qpos += length
                elif op == 1:  # Insertion marker
                    if win_start0 <= rpos <= win_end0:
                        ax_reads.plot(
                            [rpos + 0.5, rpos + 0.5],
                            [y_bot, y_bot + bar_h],
                            color="#7b3294",
                            linewidth=1.2,
                            zorder=4,
                        )
                    qpos += length
                elif op == 2:  # Deletion bridge
                    d_lo = max(rpos, win_start0)
                    d_hi = min(rpos + length, win_end0)
                    if d_hi > d_lo:
                        ax_reads.add_patch(
                            Rectangle(
                                (d_lo + 0.5, y_bot + 0.2 * bar_h),
                                d_hi - d_lo,
                                0.6 * bar_h,
                                facecolor="white",
                                edgecolor="#111111",
                                linewidth=0.4,
                                zorder=3,
                            )
                        )
                    rpos += length
                elif op == 3:
                    rpos += length
                elif op == 4:  # Soft-clip cap
                    cap_x = (rpos + 0.5) if c_idx == 0 else (rpos + 0.5)
                    if win_start0 <= rpos <= win_end0:
                        ax_reads.plot(
                            [cap_x, cap_x],
                            [y_bot, y_bot + bar_h],
                            color="#e6ab02",
                            linewidth=1.1,
                            zorder=4,
                        )
                    qpos += length
                elif op == 5:  # Hard-clip marker
                    if win_start0 <= rpos <= win_end0:
                        ax_reads.plot(
                            [rpos + 0.5, rpos + 0.5],
                            [y_bot, y_bot + bar_h],
                            color="#1b9e77",
                            linewidth=1.1,
                            zorder=4,
                        )

        ax_reads.set_xlim(win_start0 + 0.5, win_end0 + 0.5)
        ax_reads.set_ylim(total_lanes + 0.4, -0.4)
        ax_reads.set_xlabel(f"Genomic Coordinate ({chrom}, 1-based)", fontsize=8.5, fontweight="bold")
        ax_reads.set_ylabel(f"Reads (n={len(all_placed)}/{total_fetched})", fontsize=8, fontweight="bold")
        ax_reads.tick_params(labelsize=7.5)
        ax_reads.spines["top"].set_visible(False)
        ax_reads.spines["right"].set_visible(False)

        # Header title & Tier D1 metadata subtitle
        main_title = title or f"Locus Pileup: {chrom}:{pos1} {ref}>{alt}"
        fmed_a = f"{tier_d1.fmed_alt:.1f} bp" if tier_d1.fmed_alt is not None else "NA"
        fmed_r = f"{tier_d1.fmed_ref:.1f} bp" if tier_d1.fmed_ref is not None else "NA"
        meta_parts = [
            f"ALT={len(alt_reads)} ({alt_fwd}+/{alt_rev}-)",
            f"REF={len(ref_reads)} ({ref_fwd}+/{ref_rev}-)",
            f"UFEC={tier_d1.ufec}",
            f"Fmed_ALT={fmed_a}",
            f"Fmed_REF={fmed_r}",
        ]
        if annotations:
            for k, v in annotations.items():
                meta_parts.append(f"{k}={v}")

        fig.suptitle(main_title, fontsize=10.5, fontweight="bold", y=0.965)
        fig.text(
            0.5,
            0.915,
            "  |  ".join(meta_parts),
            ha="center",
            va="center",
            fontsize=7.5,
            color="#333333",
        )
        fig.text(
            0.08,
            0.02,
            "Strand: Forward (#92c5de) / Reverse (#f4a582)  |  ALT border: crimson  |  Bases: A=green C=blue G=orange T=red  |  INS=purple  S-clip=gold  H-clip=teal",
            ha="left",
            va="center",
            fontsize=6.6,
            color="#555555",
        )

        # Save exact 2400x1800 PNG (NO bbox_inches="tight") and vector SVG
        fig.savefig(str(png_p), format="png", dpi=PILEUP_DPI)
        fig.savefig(str(svg_p), format="svg")
    finally:
        plt.close(fig)

    png_bytes = png_p.stat().st_size
    svg_bytes = svg_p.stat().st_size
    if png_bytes >= MAX_OUTPUT_BYTES:
        raise RuntimeError(f"Rendered PNG exceeds 50 MiB cap: {png_bytes} bytes ({png_p})")
    if svg_bytes >= MAX_OUTPUT_BYTES:
        raise RuntimeError(f"Rendered SVG exceeds 50 MiB cap: {svg_bytes} bytes ({svg_p})")

    with Image.open(png_p) as im:
        w_px, h_px = im.size
    if (w_px, h_px) != (PILEUP_WIDTH_PX, PILEUP_HEIGHT_PX):
        raise RuntimeError(
            f"Rendered PNG dimensions {w_px}x{h_px} != required {PILEUP_WIDTH_PX}x{PILEUP_HEIGHT_PX}"
        )

    return PileupRenderResult(
        png_path=png_p,
        svg_path=svg_p,
        width_px=w_px,
        height_px=h_px,
        dpi=PILEUP_DPI,
        png_bytes=png_bytes,
        svg_bytes=svg_bytes,
        reads_plotted=len(all_placed),
        total_reads_fetched=total_fetched,
        tier_d1=tier_d1,
        mplconfigdir=mpl_dir,
    )


def _relative_href(target: Path | str | None, base_dir: Path) -> str:
    if not target:
        return ""
    p = Path(target)
    try:
        return os.path.relpath(p.resolve(), base_dir.resolve())
    except ValueError:
        return str(p)


def build_igv_html_report(
    exemplars: Sequence[Mapping[str, Any]],
    out_html: Path | str,
    *,
    title: str = "VarDictRust Clinical-v2-Study IGV Forensics Report",
    max_exemplars: int = DEFAULT_MAX_EXEMPLARS,
) -> IgvReportResult:
    """
    Build a self-contained offline HTML5 IGV forensics report capped strictly at
    `max_exemplars` (default 25), prioritizing REG -> FN -> IMP -> FP deterministically
    and HTML-escaping every dynamic field.
    """
    cap = int(max_exemplars)
    if cap < 1:
        raise ValueError(f"max_exemplars must be >= 1, got {max_exemplars!r}")

    html_p = Path(out_html)
    html_p.parent.mkdir(parents=True, exist_ok=True)

    indexed = list(enumerate(exemplars))
    indexed.sort(
        key=lambda pair: (
            _CLASS_PRIORITY.get(str(pair[1].get("locus_class") or "").upper(), 99),
            pair[0],
        )
    )
    selected = [item for _, item in indexed[:cap]]

    class_counts: dict[str, int] = {}
    for item in selected:
        cls = str(item.get("locus_class") or "OTHER").upper()
        class_counts[cls] = class_counts.get(cls, 0) + 1

    cards_html: list[str] = []
    for item in selected:
        case_id = html.escape(str(item.get("case_id") or "locus"), quote=True)
        dataset_id = html.escape(str(item.get("dataset_id") or ""), quote=True)
        locus_cls = html.escape(str(item.get("locus_class") or "OTHER").upper(), quote=True)
        chrom = html.escape(str(item.get("chrom") or ""), quote=True)
        pos1 = html.escape(str(item.get("pos1", item.get("pos", ""))), quote=True)
        ref_a = html.escape(str(item.get("ref") or ""), quote=True)
        alt_a = html.escape(str(item.get("alt") or ""), quote=True)
        ufec = html.escape(str(item.get("ufec", "NA")), quote=True)
        fmed_alt = html.escape(str(item.get("fmed_alt", "NA")), quote=True)
        fmed_ref = html.escape(str(item.get("fmed_ref", "NA")), quote=True)
        notes = html.escape(str(item.get("notes") or ""), quote=True)

        png_href = html.escape(_relative_href(item.get("png_path"), html_p.parent), quote=True)
        svg_href = html.escape(_relative_href(item.get("svg_path"), html_p.parent), quote=True)
        img_tag = (
            f'<img src="{png_href}" alt="Pileup {case_id}" loading="lazy" />'
            if png_href
            else '<div class="missing">No PNG rendered</div>'
        )
        svg_link = (
            f'<a href="{svg_href}" target="_blank" rel="noopener">Open Vector SVG</a>'
            if svg_href
            else ""
        )

        cards_html.append(
            f"""
<article class="exemplar-card" data-class="{locus_cls}">
  <header class="card-head">
    <span class="badge badge-{locus_cls.lower()}">{locus_cls}</span>
    <strong>{case_id}</strong>
    <span class="meta">{dataset_id} &middot; {chrom}:{pos1} {ref_a}&gt;{alt_a}</span>
    <span class="links">{svg_link}</span>
  </header>
  <div class="metrics">
    <span>UFEC: <b>{ufec}</b></span>
    <span>Fmed_ALT: <b>{fmed_alt}</b></span>
    <span>Fmed_REF: <b>{fmed_ref}</b></span>
    <span class="notes">{notes}</span>
  </div>
  <div class="figure">{img_tag}</div>
</article>
""".strip()
        )

    summary_pills = " ".join(
        f'<span class="pill">{html.escape(k)}: <b>{v}</b></span>'
        for k, v in sorted(class_counts.items())
    )
    esc_title = html.escape(title, quote=True)
    truncated = max(0, len(exemplars) - len(selected))

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>{esc_title}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; margin: 20px; background: #f8f9fa; color: #212529; }}
  header.top {{ border-bottom: 2px solid #dee2e6; padding-bottom: 12px; margin-bottom: 16px; }}
  .pill {{ display: inline-block; padding: 3px 10px; margin-right: 6px; border-radius: 12px; background: #e9ecef; font-size: 13px; }}
  .controls button {{ margin-right: 6px; padding: 5px 12px; border: 1px solid #ced4da; background: #fff; border-radius: 4px; cursor: pointer; }}
  .exemplar-card {{ background: #fff; border: 1px solid #dee2e6; border-radius: 6px; padding: 14px; margin-bottom: 18px; }}
  .card-head {{ display: flex; flex-wrap: wrap; align-items: center; gap: 10px; margin-bottom: 8px; }}
  .badge {{ padding: 2px 8px; border-radius: 4px; font-weight: 700; font-size: 12px; color: #fff; }}
  .badge-reg {{ background: #c92a2a; }}
  .badge-fn {{ background: #d9480f; }}
  .badge-imp {{ background: #2b8a3e; }}
  .badge-fp {{ background: #5f3dc4; }}
  .badge-tp, .badge-raw_alt, .badge-other {{ background: #495057; }}
  .metrics {{ font-size: 13px; color: #495057; display: flex; flex-wrap: wrap; gap: 16px; margin-bottom: 10px; }}
  .figure img {{ max-width: 100%; height: auto; border: 1px solid #e9ecef; }}
</style>
</head>
<body>
<header class="top">
  <h1>{esc_title}</h1>
  <p>Showing <b>{len(selected)}</b> of <b>{len(exemplars)}</b> candidate exemplar(s) (cap: {cap}; truncated: {truncated}).</p>
  <div>{summary_pills}</div>
  <div class="controls" style="margin-top:10px;">
    <button type="button" onclick="filterClass('ALL')">All</button>
    <button type="button" onclick="filterClass('REG')">REG</button>
    <button type="button" onclick="filterClass('FN')">FN</button>
    <button type="button" onclick="filterClass('IMP')">IMP</button>
    <button type="button" onclick="filterClass('FP')">FP</button>
  </div>
</header>
<main>
{chr(10).join(cards_html)}
</main>
<script>
function filterClass(cls) {{
  document.querySelectorAll('.exemplar-card').forEach(function(el) {{
    el.style.display = (cls === 'ALL' || el.getAttribute('data-class') === cls) ? '' : 'none';
  }});
}}
</script>
</body>
</html>
"""
    html_p.write_text(doc, encoding="utf-8")
    html_bytes = html_p.stat().st_size
    if html_bytes >= MAX_OUTPUT_BYTES:
        raise RuntimeError(f"HTML report exceeds 50 MiB cap: {html_bytes} bytes ({html_p})")

    return IgvReportResult(
        html_path=html_p,
        included_count=len(selected),
        total_candidates=len(exemplars),
        truncated_count=truncated,
        max_exemplars=cap,
        html_bytes=html_bytes,
    )


__all__ = [
    "DEFAULT_MAX_EXEMPLARS",
    "MAX_OUTPUT_BYTES",
    "PILEUP_DPI",
    "PILEUP_HEIGHT_PX",
    "PILEUP_WIDTH_PX",
    "IgvReportResult",
    "PileupRenderResult",
    "build_igv_html_report",
    "render_locus_pileup",
]
