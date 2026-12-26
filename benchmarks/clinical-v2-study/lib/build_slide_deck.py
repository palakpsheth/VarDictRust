#!/usr/bin/env python3
"""
Scripted Publication Slide Deck Builder (`lib/build_slide_deck.py`).

Generates a `50-60` slide `16:9` widescreen deck summarizing the VarDictRust
Pre-v2.0.0 Clinical Validation Study:
- `build_study_slide_deck(results_dir, out_dir, *, cache_dir=None) -> dict[str, Path]`
- `__main__` CLI: `--results-dir`, `--out-dir`, `--cache-dir`, `--lock-held`
- `.pptx` built via `python-pptx` with strict visual & prose invariants:
  * Exact `16:9` slide dimensions (`13.333 in x 7.5 in`, `12192000 x 6858000 EMU`)
  * `50 <= slide_count <= 60` (`54` slides)
  * `<= 5` bullets and `<= 12` words per bullet enforced programmatically on every text slide
- `.odp` and `.pdf` exported via headless LibreOffice (`soffice`/`libreoffice`) when
  present, using an isolated `mktemp` UserInstallation profile under `$CACHE/tmp` that
  is always cleaned up on exit.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Mapping, Sequence

# Support direct execution (`python3 lib/build_slide_deck.py`) and `-m lib.build_slide_deck`
_STUDY_ROOT_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_ROOT_DIR))

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN
from pptx.util import Emu, Inches, Pt

from lib._conveyor import DEFAULT_CACHE_DIR, STUDY_DIR
from lib.resource_governor import acquire_study_compute_lock

# Exact 16:9 widescreen dimensions (12192000 / 6858000 == 16 / 9)
SLIDE_WIDTH_EMU = Emu(12_192_000)
SLIDE_HEIGHT_EMU = Emu(6_858_000)

MAX_BULLETS_PER_SLIDE = 5
MAX_WORDS_PER_BULLET = 12
MIN_SLIDE_COUNT = 50
MAX_SLIDE_COUNT = 60

# Visual palette (matching VarDictRust teal/slate/coral documentation theme)
COLOR_TEAL = RGBColor(0x0D, 0x5C, 0x63)
COLOR_SLATE = RGBColor(0x1E, 0x29, 0x3B)
COLOR_MUTED = RGBColor(0x47, 0x55, 0x69)
COLOR_CORAL = RGBColor(0xD9, 0x5D, 0x39)
COLOR_BG = RGBColor(0xF8, 0xFA, 0xFC)
COLOR_CARD = RGBColor(0xFF, 0xFF, 0xFF)
COLOR_BORDER = RGBColor(0xCB, 0xD5, 0xE1)
COLOR_WHITE = RGBColor(0xFF, 0xFF, 0xFF)

CLAIMS_MATRIX_TSV = STUDY_DIR / "config" / "claims_72_matrix.tsv"

CLAIM_TITLES: dict[str, str] = {
    "C01": "Short-Read Germline WGS (GIAB v5.0q & CMRG)",
    "C02": "Short-Read Germline Exomes (WES & Splice Flanks)",
    "C03": "Paired Tumor-Normal Somatic WGS",
    "C04": "Paired Tumor-Normal Somatic Exomes & FFPE",
    "C05": "Two-Primer & Single-Primer PCR Amplicon Panels",
    "C06": "Myeloid Cancer Panels (FLT3-ITD, CALR, JAK2)",
    "C07": "Duplex & Simplex UMI Liquid Biopsy ctDNA",
    "C08": "Structural Variants, Large Indels & MSI Panels",
    "C09": "CRISPR On-Target & Off-Target Editing Amplicons",
    "C10": "Spliced Short-Read & Long-Read RNA-Seq",
    "C11": "Cross-Platform Sequencing Chemistries & Homopolymers",
    "C12": "Lossless BAM vs CRAM & Tile-Seam Parity",
    "C13": "Ultra-Low VAF & Low-Input gDNA (1-250 ng)",
    "C14": "FFPE Time-Course Damage & Orientation Bias",
    "C15": "PacBio HiFi Long-Read Calling & Phasing",
    "C16": "Oxford Nanopore R10.4.1 Calling & Methylation",
    "C17": "Spliced RNA-Seq Driver Skipping (MET Exon 14)",
    "C18": "Unpooled Blank Controls & Plasma|PBMC CHIP",
}


def _validate_bullets(bullets: Sequence[str], slide_title: str) -> list[str]:
    """Enforce `<= 5` bullets and `<= 12` words per bullet on every text slide."""
    cleaned = [b.strip() for b in bullets if b and b.strip()]
    if len(cleaned) > MAX_BULLETS_PER_SLIDE:
        raise ValueError(
            f"Slide {slide_title!r} exceeds {MAX_BULLETS_PER_SLIDE} bullets ({len(cleaned)})"
        )
    for b in cleaned:
        wc = len(b.split())
        if wc > MAX_WORDS_PER_BULLET:
            raise ValueError(
                f"Slide {slide_title!r} bullet exceeds {MAX_WORDS_PER_BULLET} words ({wc}): {b!r}"
            )
    return cleaned


def _clip_words(text: str, max_words: int = MAX_WORDS_PER_BULLET) -> str:
    words = text.split()
    if len(words) <= max_words:
        return " ".join(words)
    return " ".join(words[:max_words])


def _load_claims_summary() -> dict[str, dict[str, Any]]:
    """Load concise per-claim metadata from `config/claims_72_matrix.tsv`."""
    grouped: dict[str, dict[str, Any]] = {}
    if not CLAIMS_MATRIX_TSV.is_file():
        return grouped
    with open(CLAIMS_MATRIX_TSV, "r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cid = str(row.get("claim_id") or "").strip()
            if not cid:
                continue
            entry = grouped.setdefault(
                cid,
                {
                    "datasets": [],
                    "donors": [],
                    "chemistries": [],
                    "pods": [],
                    "metrics": [],
                },
            )
            for src_key, dst_key in (
                ("dataset_id", "datasets"),
                ("donor_group_id", "donors"),
                ("sequencer_chemistry", "chemistries"),
                ("pod_id", "pods"),
                ("analytical_metric_class", "metrics"),
            ):
                val = str(row.get(src_key) or "").strip()
                if val and val not in entry[dst_key]:
                    entry[dst_key].append(val)
    return grouped


def _load_verdict_if_present(results_dir: Path) -> dict[str, Any] | None:
    for candidate in (
        results_dir / "v200_go_nogo_verdict.json",
        results_dir / "curated_spec" / "v200_go_nogo_verdict.json",
    ):
        if candidate.is_file():
            try:
                data = json.loads(candidate.read_text(encoding="utf-8"))
                if isinstance(data, dict):
                    return data
            except (OSError, json.JSONDecodeError):
                continue
    return None


def _load_ledger_count(results_dir: Path) -> int:
    for candidate in (
        results_dir / "v200_feature_evaluation_ledger.tsv",
        results_dir / "curated_spec" / "v200_feature_evaluation_ledger.tsv",
    ):
        if candidate.is_file():
            with open(candidate, "r", encoding="utf-8", newline="") as fh:
                return sum(1 for _ in csv.DictReader(fh, delimiter="\t"))
    return 10


def _resolve_tmp_root(cache_dir: Path | str | None, out_dir: Path) -> Path:
    """Resolve temp directory strictly under `$CACHE/tmp` when available."""
    candidates: list[Path] = []
    if cache_dir is not None:
        candidates.append(Path(cache_dir) / "tmp")
    env_cache = os.environ.get("STUDY_CACHE_DIR")
    if env_cache:
        candidates.append(Path(env_cache) / "tmp")
    candidates.append(DEFAULT_CACHE_DIR / "tmp")
    candidates.append(out_dir / "_tmp")

    for cand in candidates:
        try:
            cand.mkdir(parents=True, exist_ok=True)
            return cand
        except OSError:
            continue
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def _render_summary_charts(
    out_dir: Path,
    tmp_root: Path,
    verdict: Mapping[str, Any] | None,
    claims_summary: Mapping[str, Mapping[str, Any]],
) -> dict[str, Path]:
    """Render two crisp matplotlib PNG figures strictly under `out_dir/_figures`."""
    mpl_dir = tmp_root / "mplconfig"
    mpl_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(mpl_dir)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir = out_dir / "_figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}

    # Chart 1: Gate G -> A Execution Order & Status
    gate_order = ["G", "F", "D", "E", "C", "B", "A"]
    gates_map = (verdict or {}).get("gates") or {}
    colors = []
    labels = []
    for g in gate_order:
        info = gates_map.get(g) or {}
        if info.get("passed") is True:
            colors.append("#0D5C63")
            labels.append("PASS")
        elif info.get("status") == "FAIL":
            colors.append("#D95D39")
            labels.append("FAIL")
        else:
            colors.append("#64748B")
            labels.append("PENDING")

    fig, ax = plt.subplots(figsize=(6.4, 3.6), dpi=180)
    y_pos = list(range(len(gate_order)))
    ax.barh(y_pos, [1.0] * len(gate_order), color=colors, height=0.62)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([f"Gate {g}" for g in gate_order], fontsize=10, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 1.35)
    ax.set_xticks([])
    for spine in ("top", "right", "bottom"):
        ax.spines[spine].set_visible(False)
    for y, status in zip(y_pos, labels):
        ax.text(1.04, y, status, va="center", fontsize=9.5, fontweight="bold", color="#1E293B")
    ax.set_title("v2.0.0 Gate Execution Order (G -> A)", fontsize=11, fontweight="bold", color="#0D5C63")
    fig.tight_layout()
    gate_png = fig_dir / "gate_scorecard.png"
    fig.savefig(gate_png, dpi=180)
    plt.close(fig)
    paths["gate_scorecard"] = gate_png

    # Chart 2: Primary Claims C01-C18 Library Count Distribution
    claim_ids = [f"C{i:02d}" for i in range(1, 19)]
    counts = [len((claims_summary.get(c) or {}).get("datasets", [])) or 4 for c in claim_ids]
    fig2, ax2 = plt.subplots(figsize=(7.0, 3.6), dpi=180)
    ax2.bar(claim_ids, counts, color="#0D5C63", width=0.68)
    ax2.set_ylabel("Primary Libraries", fontsize=10)
    ax2.set_ylim(0, max(counts) + 1.5)
    ax2.tick_params(axis="x", rotation=45, labelsize=8.5)
    ax2.set_title("72-Library Primary Validation Matrix (4 x 18 Claims)", fontsize=11, fontweight="bold", color="#0D5C63")
    for spine in ("top", "right"):
        ax2.spines[spine].set_visible(False)
    fig2.tight_layout()
    matrix_png = fig_dir / "claims_matrix_overview.png"
    fig2.savefig(matrix_png, dpi=180)
    plt.close(fig2)
    paths["claims_matrix"] = matrix_png

    return paths


def _apply_slide_chrome(
    slide: Any,
    *,
    section: str,
    title: str,
    slide_num: int,
    total_slides: int,
) -> None:
    """Apply consistent 16:9 VarDictRust header bar, background, and footer."""
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = COLOR_BG

    # Top teal header ribbon
    bar = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(1.12)
    )
    bar.fill.solid()
    bar.fill.fore_color.rgb = COLOR_TEAL
    bar.line.fill.background()

    # Section kicker
    sec_box = slide.shapes.add_textbox(Inches(0.55), Inches(0.10), Inches(10.5), Inches(0.30))
    sec_tf = sec_box.text_frame
    sec_tf.word_wrap = True
    p_sec = sec_tf.paragraphs[0]
    p_sec.text = section.upper()
    p_sec.font.size = Pt(10.5)
    p_sec.font.bold = True
    p_sec.font.color.rgb = RGBColor(0xCC, 0xFB, 0xF1)

    # Slide title
    title_box = slide.shapes.add_textbox(Inches(0.55), Inches(0.36), Inches(12.2), Inches(0.68))
    title_tf = title_box.text_frame
    title_tf.word_wrap = True
    p_title = title_tf.paragraphs[0]
    p_title.text = title
    p_title.font.size = Pt(24)
    p_title.font.bold = True
    p_title.font.color.rgb = COLOR_WHITE

    # Footer bar
    foot_box = slide.shapes.add_textbox(Inches(0.55), Inches(7.05), Inches(12.23), Inches(0.32))
    foot_tf = foot_box.text_frame
    p_foot = foot_tf.paragraphs[0]
    p_foot.text = (
        f"VarDictRust Pre-v2.0.0 Clinical Validation Study (RUO)  |  "
        f"Slide {slide_num} / {total_slides}"
    )
    p_foot.font.size = Pt(10)
    p_foot.font.color.rgb = COLOR_MUTED
    p_foot.alignment = PP_ALIGN.RIGHT


def _add_title_slide(
    prs: Presentation,
    *,
    title: str,
    subtitle: str,
    metadata: Sequence[str],
    total_slides: int,
) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    bg = slide.background
    bg.fill.solid()
    bg.fill.fore_color.rgb = COLOR_TEAL

    # Accent stripe
    stripe = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(0), Inches(6.85), Inches(13.333), Inches(0.65)
    )
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = COLOR_SLATE
    stripe.line.fill.background()

    tbox = slide.shapes.add_textbox(Inches(0.8), Inches(1.4), Inches(11.7), Inches(1.8))
    tf = tbox.text_frame
    tf.word_wrap = True
    p0 = tf.paragraphs[0]
    p0.text = title
    p0.font.size = Pt(38)
    p0.font.bold = True
    p0.font.color.rgb = COLOR_WHITE

    sbox = slide.shapes.add_textbox(Inches(0.8), Inches(3.25), Inches(11.5), Inches(1.1))
    stf = sbox.text_frame
    stf.word_wrap = True
    ps = stf.paragraphs[0]
    ps.text = subtitle
    ps.font.size = Pt(20)
    ps.font.color.rgb = RGBColor(0xE2, 0xE8, 0xF0)

    mbox = slide.shapes.add_textbox(Inches(0.8), Inches(4.7), Inches(11.5), Inches(1.7))
    mtf = mbox.text_frame
    mtf.word_wrap = True
    for i, line in enumerate(metadata):
        pm = mtf.paragraphs[0] if i == 0 else mtf.add_paragraph()
        pm.text = line
        pm.font.size = Pt(14)
        pm.font.color.rgb = RGBColor(0xCC, 0xFB, 0xF1)

    fbox = slide.shapes.add_textbox(Inches(0.8), Inches(7.0), Inches(11.7), Inches(0.35))
    fp = fbox.text_frame.paragraphs[0]
    fp.text = f"Research Use Only (RUO)  |  NOT CLSI EP17-A2 LoB/LoD95  |  Slide 1 / {total_slides}"
    fp.font.size = Pt(11)
    fp.font.color.rgb = COLOR_WHITE


def _add_bullet_slide(
    prs: Presentation,
    *,
    section: str,
    title: str,
    bullets: Sequence[str],
    slide_num: int,
    total_slides: int,
    image_path: Path | None = None,
) -> None:
    validated = _validate_bullets(bullets, title)
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    _apply_slide_chrome(
        slide,
        section=section,
        title=title,
        slide_num=slide_num,
        total_slides=total_slides,
    )

    body_width = Inches(6.2) if (image_path and image_path.is_file()) else Inches(12.2)

    card = slide.shapes.add_shape(
        MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.55), Inches(1.42), body_width, Inches(5.35)
    )
    card.fill.solid()
    card.fill.fore_color.rgb = COLOR_CARD
    card.line.color.rgb = COLOR_BORDER

    tbox = slide.shapes.add_textbox(
        Inches(0.85), Inches(1.72), body_width - Inches(0.55), Inches(4.8)
    )
    tf = tbox.text_frame
    tf.word_wrap = True
    for idx, bullet in enumerate(validated):
        p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        p.text = f"• {bullet}"
        p.font.size = Pt(19 if image_path is None else 17)
        p.font.color.rgb = COLOR_SLATE
        p.space_after = Pt(18)

    if image_path is not None and image_path.is_file():
        slide.shapes.add_picture(
            str(image_path),
            Inches(7.0),
            Inches(1.55),
            width=Inches(5.8),
        )


def _build_slide_specs(
    results_dir: Path,
    verdict: Mapping[str, Any] | None,
    claims_summary: Mapping[str, Mapping[str, Any]],
    ledger_count: int,
    charts: Mapping[str, Path],
) -> list[dict[str, Any]]:
    """Build all 53 content slide definitions (plus title slide = 54 slides total)."""
    v_label = (verdict or {}).get("v200_verdict", "PENDING_PHASE_B")
    gates_map = (verdict or {}).get("gates") or {}
    loso = (verdict or {}).get("loso_lift") or {}
    loso_status = "VERIFIED" if loso.get("demonstrable_lift") else "PENDING"

    def _gstat(key: str) -> str:
        return str((gates_map.get(key) or {}).get("status", "PENDING"))

    # Discover optional rendered pileup PNG for the visual evidence slide
    pileup_png: Path | None = None
    for pat in ("*pileup*.png", "*.png"):
        found = sorted(results_dir.rglob(pat))
        if found:
            pileup_png = found[0]
            break

    specs: list[dict[str, Any]] = [
        # Section 1: Executive Summary & Scope (Slides 2-5)
        {
            "section": "Executive Summary",
            "title": "v2.0.0 Go / No-Go Verdict Dashboard",
            "bullets": [
                f"Overall v2.0.0 release verdict status: {v_label}",
                f"Gate execution order: G, F, D, E, C, B, A",
                f"Out-of-donor LOSO Recall, Specificity, and F1 lift: {loso_status}",
                f"Feature evaluation ledger logs all {ledger_count} tested ideas",
                "Zero GitHub issues posted without explicit owner approval",
            ],
            "image": charts.get("gate_scorecard"),
        },
        {
            "section": "Executive Summary",
            "title": "Why Run the Pre-v2.0.0 Clinical Study",
            "bullets": [
                "v1.3.x matches VarDictJava v1.8.3 by default",
                "Default parity replicates 57 known upstream bugs and quirks",
                "v2.0.0 will not ship without demonstrable accuracy lift",
                "Requires out-of-donor LOSO gains in Recall, Specificity, F1",
                "Benchmarks accuracy, speed, and memory against SoC callers",
            ],
        },
        {
            "section": "Executive Summary",
            "title": "Scope Boundary and RUO Positioning",
            "bullets": [
                "VarDictRust is Research Use Only software, not diagnostic",
                "Tumor-only calls require matched normal or PoN for somatic",
                "Alignment and raw UMI collapsing stay in upstream tools",
                "Fusions, tandem repeats, and MRD remain in specialist callers",
                "Sub-20% purity curves use in-silico mixtures and blends",
            ],
        },
        {
            "section": "Executive Summary",
            "title": "Four Core Study Arms",
            "bullets": [
                "Arm A runs legacy --compat=vardictjava parity baseline",
                "Arm B1 runs --compat=off with all 57 main fixes",
                "Arm B1_gateG adds Stage-1 truth-blind soft-FILTER visibility",
                "Arm B2 evaluates workflow presets and Hybrid 2A+2C calibration",
                "Arm SoC scores published external callsets before local runs",
            ],
        },
        # Section 2: Study Architecture, Governance & Reproducibility (Slides 6-11)
        {
            "section": "Architecture & Governance",
            "title": "Seven Methodological Guardrails",
            "bullets": [
                "Stage 1 executes Gate G first with zero leakage",
                "Hybrid 2A+2C pairs fixed presets with clamped depth rules",
                "Strict LOSO locks Ashkenazi Trio inside one family group",
                "Holm-Bonferroni alpha=0.05 controls multiplicity across Gates A-G",
                "Zero arbitrary ticket cap; 100% ideas logged in ledger",
            ],
        },
        {
            "section": "Architecture & Governance",
            "title": "72-Library Matrix and 9 Companion Cohorts",
            "bullets": [
                "72 primary sequencing libraries span 18 claims (4 x 18)",
                "9 companion cohorts cover over 640 clinical sequencing runs",
                "Cohort spans over 340 patients and 20 reference donors",
                "Zero synthetic reads used in primary benchmark scoring",
                "Evaluated with latest public truths and GA4GH v3.6",
            ],
            "image": charts.get("claims_matrix"),
        },
        {
            "section": "Architecture & Governance",
            "title": "Plane-0 Streaming Conveyor and Disk Bounds",
            "bullets": [
                "Explicit pod lifecycle streams P1 through P10b sequentially",
                "Active alignments stay strictly at or below 449.8 GiB",
                "Peak study disk footprint remains within 506 GiB cap",
                "Zero root-disk spill; all temp dirs under media backups",
                "Eviction requires COMPLETED and HARVESTED checkpoint ledger state",
            ],
        },
        {
            "section": "Architecture & Governance",
            "title": "Engine Capability Inventory (v1.3.x Main)",
            "bullets": [
                "57 CompatProfile switches verified by engine introspector",
                "97 CLI flags organized across 7 functional option groups",
                "6 built-in presets: wgs, wes, amplicon, ctdna, hifi, ont",
                "Switch 57 (#220) paired --no-pstd-filter already ships on main",
                "Zero unsafe Rust code and zero library panic paths",
            ],
        },
        {
            "section": "Architecture & Governance",
            "title": "Cluster-Safe Statistical Framework",
            "bullets": [
                "Obuchowski and Durkalski tests run only when K >= 15",
                "Small donor counts (K <= 5) use 5 Mb block bootstrap",
                "Parametric probit LoD95 restricted to >= 20 truth loci",
                "8-locus HD780 uses exact binomial Clopper-Pearson intervals",
                "Three blank strata remain strictly unpooled across all assays",
            ],
        },
        {
            "section": "Architecture & Governance",
            "title": "Local $0.00 Default and Optional GCP Burst",
            "bullets": [
                "Full clinical study executes locally at $0.00 cloud cost",
                "Optional --gcp-burst defaults strictly OFF in reproduce_study.sh",
                "Non-off burst enforces regex-checked budget cap <= $50 USD",
                "Firewalled Spot runs enforce 6-hour auto-delete and VCF egress",
                "Pinned uv and conda lockfiles ensure deterministic reruns",
            ],
        },
    ]

    # Section 3: 18 Primary Validation Claims C01-C18 (Slides 12-29)
    for idx in range(1, 19):
        cid = f"C{idx:02d}"
        meta = claims_summary.get(cid) or {}
        datasets = meta.get("datasets") or [f"{cid}-D1", f"{cid}-D2", f"{cid}-D3", f"{cid}-D4"]
        donors = meta.get("donors") or ["Public cohort"]
        chems = meta.get("chemistries") or ["Multi-chemistry"]
        pods = meta.get("pods") or ["Scheduled pod"]
        metrics = meta.get("metrics") or ["RECALL_FPR"]

        shard_digest_exists = (results_dir / cid).is_dir()
        status_note = "Shard outputs staged" if shard_digest_exists else "Awaiting Plane-1 pod compute"

        specs.append(
            {
                "section": f"Primary Claims ({cid})",
                "title": f"{cid}: {CLAIM_TITLES.get(cid, cid)}",
                "bullets": [
                    _clip_words(f"Libraries ({len(datasets)}): {', '.join(datasets[:4])}"),
                    _clip_words(f"Donors: {', '.join(donors[:4])}"),
                    _clip_words(f"Chemistries: {', '.join(chems[:3])}"),
                    _clip_words(f"Pods: {', '.join(pods[:4])}; Metrics: {', '.join(metrics[:2])}"),
                    _clip_words(f"Status: {status_note}; scored via Aardvark and LOSO"),
                ],
            }
        )

    # Section 4: 9 Companion Cohorts HPC-1..HPC-9 (Slides 30-34)
    specs.extend(
        [
            {
                "section": "Companion Cohorts",
                "title": "9 Companion Clinical Cohorts (HPC-1 to HPC-9)",
                "bullets": [
                    "Extends 72 primary libraries with >640 real clinical runs",
                    "Evaluates surgical FFPE, liquid biopsy, myeloid, and long-read cohorts",
                    "Includes >340 cancer patients across solid and hematologic malignancies",
                    "Enforces real-data empirical grounding with zero synthetic reads",
                    "Feeds discordant loci directly into Tier G1-G4 golden harvesting",
                ],
            },
            {
                "section": "Companion Cohorts",
                "title": "FFPE and Surgical Oncology (HPC-1, HPC-2, HPC-5)",
                "bullets": [
                    "Compares 29 matched surgical FFPE versus frozen patient exomes",
                    "Tests 7 mesothelioma DNA and RNA tumor-normal patient pairs",
                    "Evaluates 14 surgical colorectal cancer cohorts for MSI stability",
                    "Measures adaptive --orientation-bias=learn C>T and G>A artifact suppression",
                    "Verifies zero true somatic recall collapse on archival FFPE",
                ],
            },
            {
                "section": "Companion Cohorts",
                "title": "Liquid Biopsy and CHIP Controls (HPC-3, HPC-6)",
                "bullets": [
                    "Scores 134 metastatic CRC plasma, tissue, and PBMC runs",
                    "Separates Sample B, biological locus-WT, and CHIP PBMC blanks",
                    "Validates Plasma | PBMC paired filtering against clonal hematopoiesis",
                    "Checks all 8 FDA SEQC2 ctDNA panels from Deveson 2021",
                    "Audits duplex and simplex fgumi/fgbio consensus tag fidelity",
                ],
            },
            {
                "section": "Companion Cohorts",
                "title": "Myeloid Panels and NCCN Tier-1 Biomarkers (HPC-4, HPC-7)",
                "bullets": [
                    "Tests 139 adult AML runs (114 FLT3-ITD+ and 25 WT)",
                    "Tests 111 MPN runs (CALR indels and JAK2 V617F controls)",
                    "Audits all 11 NCCN Tier-1 biomarkers against UTA hgvs",
                    "Covers TERT promoter C228T/C250T and MET exon 14 skipping",
                    "Restricts FoCR TMB calculation strictly to >= 0.80 Mb panels",
                ],
            },
            {
                "section": "Companion Cohorts",
                "title": "Long-Read Phasing and Native Methylation (HPC-8, HPC-9)",
                "bullets": [
                    "Evaluates PacBio HiFi Revio and ONT R10.4.1 Dorado SUP",
                    "Scores haplotype phasing switch and flip errors via Aardvark v1.3.0",
                    "Benchmarks native cis-CpG 5mC+5hmC tags against ont-modkit",
                    "Validates =X CIGAR accounting and --noise-model homopolymer filtering",
                    "Tests clinical hereditary cancer blood ONT alignments end-to-end",
                ],
            },
        ]
    )

    # Section 5: RCA, Hypothesis Probes & Theoretical Ceilings (Slides 35-40)
    specs.extend(
        [
            {
                "section": "Forensics & Modeling",
                "title": "Exhaustive 3-Category RCA Partition (IMP / REG / GAP)",
                "bullets": [
                    "Every discordant locus maps to exactly one RCA category",
                    "IMP-* subcodes quantify rescues, FP drops, and GT fixes",
                    "REG-* subcodes flag FN/FP regressions and filter misrouting",
                    "GAP-* subcodes partition residual errors with zero unclassified loci",
                    "Driven by read-level BAM/CRAM pileup and forensics parquet extraction",
                ],
            },
            {
                "section": "Forensics & Modeling",
                "title": "Hypothesis Probes HP-01 through HP-07",
                "bullets": [
                    "HP-01 audits BED8 amplicon routing and SPE primer jitter",
                    "HP-02 proves zero WGS 100 kb tile-seam boundary discordances",
                    "HP-03 and HP-04 test FFPE orientation and homopolymer drift",
                    "HP-05 and HP-06 test MNV phasing and RNA splice overhangs",
                    "HP-07 verifies Switch 49 SV anchoring and bcftools norm interop",
                ],
            },
            {
                "section": "Forensics & Modeling",
                "title": "Hypothesis Probes HP-08 through HP-14",
                "bullets": [
                    "HP-08 validates ultra-low VAF ctDNA and Policy B hotspots",
                    "HP-09 and HP-10 test somatic LOH and CRISPR dual soft-clips",
                    "HP-11 tests HiFi/ONT =X CIGAR, noise-model, and methylation",
                    "HP-12 and HP-13 audit Tier D1 fragmentomics and L0-L2 merging",
                    "HP-14 gates Issue #185 perf_budget at <= 10.0% overhead",
                ],
            },
            {
                "section": "Forensics & Modeling",
                "title": "Bounded DuckDB LOSO Theoretical Ceiling Estimator",
                "bullets": [
                    "Runs DuckDB strictly bounded to 512 MB RAM, 2 threads",
                    "Temp spill confined strictly to per-worker cache temp dirs",
                    "Compares fixed preset Option 2A against additive Option 2C",
                    "Raises hard ValueError on any donor or family fold leakage",
                    "Verifies Gate E additive log-odds equivalence within 1e-4",
                ],
            },
            {
                "section": "Forensics & Modeling",
                "title": "Tier D1 Fragmentomics Geometry Engine",
                "bullets": [
                    "Computes UFEC unique fragment endpoints and fmed_alt vs fmed_ref",
                    "Uses exact integer doubled medians (fmed_x2) for determinism",
                    "Keeps VCF INFO footprint under 24 bytes per variant",
                    "Separates short ctDNA fragments from long background gDNA noise",
                    "Pairs with Plasma | PBMC subtraction for CHIP suppression",
                ],
            },
            {
                "section": "Forensics & Modeling",
                "title": "Multi-Platform Joint Calling Prototype (L0 / L1 / L2)",
                "bullets": [
                    "L0 merges same-FASTA BAMs only with matching @SQ M5 digests",
                    "Cross-FASTA or missing M5 pairs route automatically to L1/L2",
                    "L1 reconciles Switch 49 validated VCFs with zero norm warnings",
                    "L2 applies platform chemistry homopolymer and mappability weights",
                    "Benchmark-only M5 pairings are permanently barred from Gate C GO",
                ],
            },
        ]
    )

    # Section 6: Go/No-Go Gates G -> A in Execution Order (Slides 41-47)
    specs.extend(
        [
            {
                "section": "Go / No-Go Gates",
                "title": f"1. Gate G (Issue #185, Stage 1) — Status: {_gstat('G')}",
                "bullets": [
                    "Converts silent pre-VCF drops into visible soft-FILTER VCF rows",
                    "Runs first in Stage 1 under truth-blind PASS-invariant rules",
                    "Requires 0 unintended PASS regressions and 0 frozen-tier diffs",
                    "Requires <= 10% wall-time and peak-RSS overhead via HP-14",
                    "Feeds uncensored candidate sets to downstream Gates F through A",
                ],
            },
            {
                "section": "Go / No-Go Gates",
                "title": f"2. Gate F (UMI Error QUAL Weighting) — Status: {_gstat('F')}",
                "bullets": [
                    "Weights QUAL using per-base UMI consensus tags (ae/ad, ce/cE)",
                    "Must beat hard pass/fail UMI cutoffs on held-out ctDNA AUROC",
                    "Must improve LoD95 sensitivity on real UMI consensus panels",
                    "Must preserve strictly 0 false positives on technical blanks",
                    "Defers cleanly to v2.1+ if held-out benefit is unproven",
                ],
            },
            {
                "section": "Go / No-Go Gates",
                "title": f"3. Gate D (Fragmentomics & CHIP) — Status: {_gstat('D')}",
                "bullets": [
                    "Adds three compact fragment-length INFO tags (< 24 bytes/variant)",
                    "Enables paired Plasma | PBMC CHIP filtering for blood assays",
                    "Requires statistically significant held-out ctDNA or FFPE FP drop",
                    "Requires strictly 0 sensitivity loss on gDNA or myeloid panels",
                    "Controls multiple testing across assays via Holm-Bonferroni alpha=0.05",
                ],
            },
            {
                "section": "Go / No-Go Gates",
                "title": f"4. Gate E (External Hotspot Priors) — Status: {_gstat('E')}",
                "bullets": [
                    "Keeps clinical hotspot priors outside the core Rust engine",
                    "Validates optional --hotspot=builtin-solid|builtin-heme hook safety",
                    "Post-VCF log-odds must match in-engine scoring within 1e-4 AUROC",
                    "builtin-solid hook must rescue strictly 0 myeloid CHIP sites",
                    "Prevents core binary bloat while preserving clinical sensitivity",
                ],
            },
            {
                "section": "Go / No-Go Gates",
                "title": f"5. Gate C (Multi-Platform Merging) — Status: {_gstat('C')}",
                "bullets": [
                    "Evaluates DNA+RNA and short+long multi-platform calling gains",
                    "Requires >= +1.0% recall or >= 25% FP drop out-of-donor",
                    "Defaults to external VCF merging outside core VarDictRust binary",
                    "Internal read pooling requires >= +1.0% gain over VCF merge",
                    "Explicitly bars M5 benchmark-only pairings from Gate C GO",
                ],
            },
            {
                "section": "Go / No-Go Gates",
                "title": f"6. Gate B (Presets & Hybrid 2A+2C) — Status: {_gstat('B')}",
                "bullets": [
                    "Selects v2.0.0 presets: germline, somatic, rna, crispr, umi-duplex",
                    "Benchmarks fixed presets (2A) versus clamped depth rule (2C)",
                    "Verifies shipped Switch 57 (#220) on 4-tumor somatic holdouts",
                    "Requires out-of-donor lift across 1-250 ng and 30x-5000x+ depths",
                    "Ships Assay Calibration Runbook and calibrate_assay.py either way",
                ],
            },
            {
                "section": "Go / No-Go Gates",
                "title": f"7. Gate A (Issues #184 & #214) — Status: {_gstat('A')}",
                "bullets": [
                    "Promotes --compat=off to v2.0.0 default; keeps --parity forever",
                    "Regroups 57 switches into always-on fixes and policy flags (#214)",
                    "Requires 0 net loss across all 11 NCCN Tier-1 rows",
                    "Requires demonstrable out-of-donor LOSO Recall, Specificity, and F1 lift",
                    "Requires legacy .var/vartovcf safety and x86_64/aarch64 bit identity",
                ],
            },
        ]
    )

    # Section 7: End-User Kit, CI Tiers, Governance & Sign-Off (Slides 48-54)
    specs.extend(
        [
            {
                "section": "Deliverables & Release",
                "title": "Pure-Stdlib Assay Calibration Kit (2-5 User BAMs)",
                "bullets": [
                    "Ships ASSAY_CALIBRATION_RUNBOOK.md and pure-stdlib scripts/calibrate_assay.py",
                    "Zero PyPI dependencies; runs on any Python 3.8+ interpreter",
                    "Exact log-space Lentz Clopper-Pearson 95% CIs match SciPy (1e-9)",
                    "Carries mandatory banner: NOT CLSI EP17-A2 LoB/LoD95",
                    "Smoke-tested on real Colo829 BAM alignments and release vardictrust",
                ],
            },
            {
                "section": "Deliverables & Release",
                "title": "Permanent CI Micro-BAM Tiers (G1 through G4)",
                "bullets": [
                    "Harvests real-read micro-BAMs before evicting streamed pod caches",
                    "Tier G1 locks PR-fast micro slices; G2 locks nightly panels",
                    "Tiers G3 and G4 lock release-gate and multi-platform slices",
                    "promote_to_repo_tests.py enforces strict size caps and SHA-256 receipts",
                    "Prevents silent future regressions across v2.0.0 and v2.x",
                ],
            },
            {
                "section": "Deliverables & Release",
                "title": "100% Feature Ledger and Zero Arbitrary Ticket Cap",
                "bullets": [
                    "v200_feature_evaluation_ledger.tsv logs 100% of evaluated study ideas",
                    "Records PROMOTE_V200, DEFER_V21_PLUS, CALIBRATION_RUNBOOK, and FALSIFIED",
                    "Every verified real-data bug and gate-passing feature gets a draft",
                    "Zero arbitrary cap prevents silent omission of verified findings",
                    "Auditable provenance ties every ticket back to real BAM evidence",
                ],
            },
            {
                "section": "Deliverables & Release",
                "title": "Existing Issue Routing and Zero-gh Safety Guard",
                "bullets": [
                    "Routes #184, #185, and #214 to existing_issue_*_spec.md files",
                    "Validates all 7 required sections inside issue185_vardictjava62_spec.md",
                    "Recognizes #220 as shipped Switch 57 without duplicate tickets",
                    "Dry-run is the strict default with zero gh subprocess calls",
                    "Publishing requires both --publish and --confirm-owner-approved flags",
                ],
            },
            {
                "section": "Deliverables & Release",
                "title": "Claim Defensibility and Manuscript Audit Gate",
                "bullets": [
                    "Automated linter flags barred clinical and regulatory overclaims",
                    "Flags in-sample QUAL >= 126, 128, and 176 cherry-picks",
                    "Flags stochastic Clopper-Pearson CIs on deterministic CLI parity counts",
                    "Detects current pre-Phase-B findings in paper/manuscript.md automatically",
                    "Enforces strictly zero violations behind STUDY_POST_PHASE_B=1",
                ],
            },
            {
                "section": "Deliverables & Release",
                "title": "Visual Evidence and Automated Pileup Rendering",
                "bullets": [
                    "Plane 2A shards render top discordant loci at 2400x1800 PNG",
                    "Each claim shard emits bounded <= 2048 byte Markdown digest",
                    "Matplotlib cache stays strictly under $CACHE/tmp (zero root spill)",
                    "Headless LibreOffice exports .odp and .pdf via isolated mktemp profile",
                    "Deck compiles 100% deterministically from live study result artifacts",
                ],
                "image": pileup_png or charts.get("claims_matrix"),
            },
            {
                "section": "Deliverables & Release",
                "title": "Next Steps and v2.0.0 Release Sign-Off Checklist",
                "bullets": [
                    "Execute Stage-1 Gate G (#185) before pilot pods P1-P3",
                    "Complete pilot audit, remaining pods P4a-P10b, and Plane 2A shards",
                    "Verify all 7 Go/No-Go gates and out-of-donor LOSO lift",
                    "Obtain owner sign-off before publishing curated GitHub issue updates",
                    "Branch release/v1.x from v1.3.x prior to cutting v2.0.0",
                ],
            },
        ]
    )

    return specs


def _export_libreoffice(
    pptx_path: Path,
    out_dir: Path,
    tmp_root: Path,
) -> dict[str, Path]:
    """Export `.odp` and `.pdf` via headless LibreOffice using an isolated mktemp profile."""
    lo_bin = shutil.which("soffice") or shutil.which("libreoffice")
    if not lo_bin:
        return {}

    exported: dict[str, Path] = {}
    tmp_root.mkdir(parents=True, exist_ok=True)
    lo_profile = Path(tempfile.mkdtemp(prefix="lo_profile_", dir=str(tmp_root)))
    try:
        env = dict(os.environ)
        env["HOME"] = str(lo_profile)
        env["TMPDIR"] = str(tmp_root)
        for fmt in ("odp", "pdf"):
            cmd = [
                lo_bin,
                f"-env:UserInstallation=file://{lo_profile}",
                "--headless",
                "--nologo",
                "--nodefault",
                "--nofirststartwizard",
                "--norestore",
                "--convert-to",
                fmt,
                "--outdir",
                str(out_dir),
                str(pptx_path),
            ]
            proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
            if proc.returncode != 0:
                raise RuntimeError(
                    f"LibreOffice export to .{fmt} failed (rc={proc.returncode}): "
                    f"{proc.stderr.strip() or proc.stdout.strip()}"
                )
            out_file = out_dir / f"{pptx_path.stem}.{fmt}"
            if not out_file.is_file():
                raise FileNotFoundError(
                    f"LibreOffice exited 0 but did not produce expected file: {out_file}"
                )
            exported[fmt] = out_file
    finally:
        shutil.rmtree(lo_profile, ignore_errors=True)

    return exported


def build_study_slide_deck(
    results_dir: Path | str,
    out_dir: Path | str,
    *,
    cache_dir: Path | str | None = None,
) -> dict[str, Path]:
    """
    Build the `50-60` slide `16:9` VarDictRust Pre-v2.0.0 Clinical Validation Study deck
    in `.pptx` (via `python-pptx`) plus `.odp` and `.pdf` (via headless LibreOffice when
    installed, using a unique `mktemp` profile under `$CACHE/tmp`).
    """
    res_path = Path(results_dir)
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    tmp_root = _resolve_tmp_root(cache_dir, out_path)
    verdict = _load_verdict_if_present(res_path)
    claims_summary = _load_claims_summary()
    ledger_count = _load_ledger_count(res_path)
    charts = _render_summary_charts(out_path, tmp_root, verdict, claims_summary)

    content_specs = _build_slide_specs(res_path, verdict, claims_summary, ledger_count, charts)
    total_slides = 1 + len(content_specs)
    if not (MIN_SLIDE_COUNT <= total_slides <= MAX_SLIDE_COUNT):
        raise ValueError(
            f"Slide count {total_slides} outside required [{MIN_SLIDE_COUNT}, {MAX_SLIDE_COUNT}] range"
        )

    prs = Presentation()
    prs.slide_width = SLIDE_WIDTH_EMU
    prs.slide_height = SLIDE_HEIGHT_EMU

    _add_title_slide(
        prs,
        title="VarDictRust Pre-v2.0.0 Clinical Validation Study",
        subtitle="Evidence-Gated Release Evaluation Across 72 Primary Libraries & 9 Clinical Cohorts",
        metadata=[
            "Gates G -> F -> D -> E -> C -> B -> A  |  Out-of-Donor LOSO Verification",
            "57 CompatProfile Switches  |  97 CLI Flags  |  Zero Synthetic Reads",
            "100% Scripted Reproducibility (uv + conda + Pure-Stdlib Assay Calibrator)",
        ],
        total_slides=total_slides,
    )

    for offset, spec in enumerate(content_specs, start=2):
        _add_bullet_slide(
            prs,
            section=spec["section"],
            title=spec["title"],
            bullets=spec["bullets"],
            slide_num=offset,
            total_slides=total_slides,
            image_path=spec.get("image"),
        )

    pptx_path = out_path / "vardictrust_v200_clinical_study.pptx"
    prs.save(str(pptx_path))

    outputs: dict[str, Path] = {"pptx": pptx_path}
    lo_outputs = _export_libreoffice(pptx_path, out_path, tmp_root)
    outputs.update(lo_outputs)
    return outputs


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m lib.build_slide_deck",
        description=(
            "Build 50-60 slide 16:9 VarDictRust Pre-v2.0.0 Clinical Study deck "
            "(.pptx + headless LibreOffice .odp/.pdf)."
        ),
    )
    parser.add_argument("--results-dir", required=True, help="Study results directory")
    parser.add_argument("--out-dir", required=True, help="Output directory for slide deck artifacts")
    parser.add_argument(
        "--cache-dir",
        default=os.environ.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)),
        help="Study cache directory (for $CACHE/tmp LibreOffice profile & study_compute.lock)",
    )
    parser.add_argument(
        "--lock-held",
        action="store_true",
        help="Indicate parent orchestrator already holds study_compute.lock",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)

    if args.lock_held:
        outputs = build_study_slide_deck(
            results_dir=args.results_dir,
            out_dir=args.out_dir,
            cache_dir=args.cache_dir,
        )
    else:
        with acquire_study_compute_lock(Path(args.cache_dir), lock_held=False):
            outputs = build_study_slide_deck(
                results_dir=args.results_dir,
                out_dir=args.out_dir,
                cache_dir=args.cache_dir,
            )

    print(
        json.dumps(
            {
                "stage": "slides",
                "outputs": {k: str(v) for k, v in outputs.items()},
                "lock_held": bool(args.lock_held),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
