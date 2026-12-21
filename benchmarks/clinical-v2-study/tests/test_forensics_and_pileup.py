#!/usr/bin/env python3
"""
Red-Green TDD suite for lib/forensics_extractor.py & lib/render_pileup.py (Task A4):
1. extract_unit_forensics_and_minibam(...):
   - Indexed BAM and CRAM fetch (O(N_loci), never full-BAM scan).
   - Retains 100% truth FNs + 100% IMP/REG/FP unconditionally.
   - <= 60 Mb target BED retains all ALT_raw >= 1 candidates (even VD=1, AF<0.01).
   - > 60 Mb WGS BED enforces Parquet cap (VD >= 2 or AF >= 0.01) on background raw loci
     while retaining 100% of truth FNs, IMP, REG, and FP.
   - Writes ZSTD-compressed Forensics Parquet + coordinate-sorted indexed mini-BAM (.bam + .bai).
2. render_locus_pileup(..., out_png, out_svg):
   - Exact 2400x1800 300-DPI PNG + vector SVG, both < 50 MiB.
   - Enforces MPLCONFIGDIR strictly under /mnt/media_backups/.../tmp (zero spill).
3. build_igv_html_report(..., max_exemplars=25):
   - Hard cap at max_exemplars=25, HTML-escaped metadata, self-contained offline HTML.
"""

from __future__ import annotations

import os
import pathlib
import shutil
import subprocess
import uuid

from PIL import Image
import pyarrow.parquet as pq
import pysam
import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
READONLY_BIN = pathlib.Path(
    os.environ.get("VARDICTRUST_BIN", "/mnt/media_backups/VarDictRust/target/release/vardictrust")
)
VJ_BAMS_DIR = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
)
VJ_FASTAS_DIR = REPO_ROOT / "VarDictJava" / "testdata" / "fastas"

BAM_172T_S8 = VJ_BAMS_DIR / "172T_S8.final.chr1_sliced_SOOBE.bam"
FA_HS38DH = VJ_FASTAS_DIR / "hs38DH.fa"
BAM_HARDCLIP_SV = VJ_BAMS_DIR / "HardClipInSV.S2.clipped.bam"
FA_HG19 = VJ_FASTAS_DIR / "hg19.fa"
BAM_STRONGLOH_T = VJ_BAMS_DIR / "TumorA.StrongLOH.chr21.bam"
FA_HG1K = VJ_FASTAS_DIR / "hg1k.fa"

# Targets under test (Red phase fails before modules exist)
from lib.forensics_extractor import (  # noqa: E402
    ForensicsExtractResult,
    WGS_TERRITORY_THRESHOLD_BP,
    extract_unit_forensics_and_minibam,
)
from lib.render_pileup import (  # noqa: E402
    IgvReportResult,
    PileupRenderResult,
    build_igv_html_report,
    render_locus_pileup,
)


def _tool_env() -> dict[str, str]:
    env = dict(os.environ)
    prepend = [str(STUDY_CACHE_DIR / "conda-cli" / "bin")]
    existing = [p for p in env.get("PATH", "").split(os.pathsep) if p and p not in prepend]
    env["PATH"] = os.pathsep.join(prepend + existing)
    env["TMPDIR"] = str(STUDY_CACHE_DIR / "tmp")
    return env


def _write_minimal_vcf(
    path: pathlib.Path,
    contig: str,
    contig_len: int,
    records: list[tuple[str, int, str, str, str, str, int, int, float]],
) -> pathlib.Path:
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID={contig},length={contig_len}>",
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">',
        '##INFO=<ID=VD,Number=1,Type=Integer,Description="Variant Depth">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">',
        '##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant Type">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total Depth">',
        '##FORMAT=<ID=VD,Number=1,Type=Integer,Description="Variant Depth">',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
    ]
    for chrom, pos, ref, alt, flt, vtype, dp, vd, af in records:
        info = f"TYPE={vtype};DP={dp};VD={vd};AF={af:.6f}"
        sample = f"0/1:{dp}:{vd}:{af:.6f}"
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t60\t{flt}\t{info}\tGT:DP:VD:AF\t{sample}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def media_tmp_dir(tmp_path: pathlib.Path) -> pathlib.Path:
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        d = resolved / "work"
        d.mkdir(parents=True, exist_ok=True)
        return d
    fallback = STUDY_CACHE_DIR / "tmp" / f"pytest_a4_fp_{uuid.uuid4().hex[:10]}"
    fallback.mkdir(parents=True, exist_ok=True)
    return fallback


def test_forensics_extractor_100pct_fn_imp_reg_fp_and_panel_alt_raw_ge_1(
    media_tmp_dir: pathlib.Path,
) -> None:
    """
    On real TumorA.StrongLOH.chr21.bam + hg1k.fa over a <= 60 Mb panel BED:
    - 100% of truth FNs (including a 0-read truth FN) are retained.
    - 100% of IMP, REG, and FP loci are retained.
    - Background raw candidate with ALT_raw>=1 (VD=1, AF=0.002) IS retained under <= 60 Mb.
    - Forensics Parquet (ZSTD) includes Tier D1 fragmentomics + read-level forensics.
    - Coordinate-sorted indexed mini-BAM (.bam + .bai) contains reads strictly for fetched windows.
    """
    assert BAM_STRONGLOH_T.is_file() and FA_HG1K.is_file()
    panel_bed = media_tmp_dir / "panel_chr21.bed"
    panel_bed.write_text("21\t11004000\t11040000\tpanel_region\n", encoding="utf-8")

    # Real variant loci in TumorA.StrongLOH.chr21.bam:
    # 21:11004987 T>C (TP in both), 21:11023618 T>C (IMP: Arm B PASS, Arm A filtered),
    # 21:11027188 G>C (REG: Arm A PASS, Arm B filtered), 21:11033264 T>TA (FP in Arm B),
    # 21:11005010 A>G (Truth FN missed by both arms, 0 ALT reads),
    # 21:11026644 C>CATAAG (non-PASS raw background with VD=1, AF=0.002 -> retained <=60 Mb).
    truth_vcf = _write_minimal_vcf(
        media_tmp_dir / "truth.vcf",
        "21",
        48129895,
        [
            ("21", 11004987, "T", "C", "PASS", "SNV", 3, 3, 1.0),
            ("21", 11023618, "T", "C", "PASS", "SNV", 2, 2, 1.0),
            ("21", 11027188, "G", "C", "PASS", "SNV", 2, 2, 1.0),
            ("21", 11005010, "A", "G", "PASS", "SNV", 3, 0, 0.0),
        ],
    )
    arm_a_vcf = _write_minimal_vcf(
        media_tmp_dir / "arm_a.vcf",
        "21",
        48129895,
        [
            ("21", 11004987, "T", "C", "PASS", "SNV", 3, 3, 1.0),
            ("21", 11023618, "T", "C", "v2", "SNV", 2, 2, 1.0),
            ("21", 11027188, "G", "C", "PASS", "SNV", 2, 2, 1.0),
        ],
    )
    arm_b_vcf = _write_minimal_vcf(
        media_tmp_dir / "arm_b.vcf",
        "21",
        48129895,
        [
            ("21", 11004987, "T", "C", "PASS", "SNV", 3, 3, 1.0),
            ("21", 11023618, "T", "C", "PASS", "SNV", 2, 2, 1.0),
            ("21", 11027188, "G", "C", "q22.5", "SNV", 2, 2, 1.0),
            ("21", 11033264, "T", "TA", "PASS", "Insertion", 3, 3, 1.0),
            ("21", 11026644, "C", "CATAAG", "v2;f0.01", "Insertion", 500, 1, 0.002),
        ],
    )

    out_dir = media_tmp_dir / "forensics_panel"
    res = extract_unit_forensics_and_minibam(
        alignment_path=BAM_STRONGLOH_T,
        ref_fa=FA_HG1K,
        eval_bed=panel_bed,
        out_dir=out_dir,
        dataset_id="C03-D1",
        item_id="StrongLOH_T",
        arm_id="Arm_B2",
        arm_a_vcf=arm_a_vcf,
        arm_b_vcf=arm_b_vcf,
        truth_vcf=truth_vcf,
        flank_bp=150,
    )
    assert isinstance(res, ForensicsExtractResult)
    assert res.wgs_cap_applied is False
    assert res.dropped_by_wgs_cap == 0
    assert res.eval_bed_bases <= WGS_TERRITORY_THRESHOLD_BP
    assert res.parquet_path.is_file()
    assert res.minibam_path.is_file()
    assert res.minibam_bai_path.is_file()

    table = pq.read_table(res.parquet_path)
    rows_by_pos = {int(r["pos"]): r for r in table.to_pylist()}

    # 100% truth FNs retained (both missed 11005010 and regressed 11027188)
    assert 11005010 in rows_by_pos and rows_by_pos[11005010]["is_fn"] is True
    assert 11027188 in rows_by_pos and rows_by_pos[11027188]["is_fn"] is True
    assert rows_by_pos[11027188]["is_reg"] is True
    # 100% IMP & FP retained
    assert 11023618 in rows_by_pos and rows_by_pos[11023618]["is_imp"] is True
    assert 11033264 in rows_by_pos and rows_by_pos[11033264]["is_fp"] is True
    # <= 60 Mb panel retains background ALT_raw>=1 (VD=1, AF=0.002)
    assert 11026644 in rows_by_pos
    assert rows_by_pos[11004987]["ufec"] >= 1
    assert rows_by_pos[11004987]["raw_alt_count"] >= 2

    # Mini-BAM is valid indexed BAM containing strictly fetched windows (< total BAM reads)
    with pysam.AlignmentFile(BAM_STRONGLOH_T, "rb") as full_af:
        full_count = sum(1 for _ in full_af.fetch(until_eof=True))
    with pysam.AlignmentFile(res.minibam_path, "rb") as mini_af:
        mini_count = sum(1 for _ in mini_af.fetch(until_eof=True))
        fetched_at_tp = sum(1 for _ in mini_af.fetch("21", 11004986, 11004987))
    assert 0 < mini_count < full_count
    assert fetched_at_tp >= 2


def test_forensics_extractor_wgs_parquet_cap_and_indexed_cram_fetch(
    media_tmp_dir: pathlib.Path,
) -> None:
    """
    Convert real 172T_S8.final.chr1_sliced_SOOBE.bam to a real indexed CRAM (.cram + .crai)
    against hs38DH.fa and verify:
    - Indexed CRAM fetch works cleanly.
    - Under WGS territory (> 60 Mb), background raw loci require VD >= 2 or AF >= 0.01:
      * (VD=1, AF=0.002) is DROPPED (dropped_by_wgs_cap >= 1).
      * (VD=2, AF=0.004) is RETAINED.
      * (VD=1, AF=0.020) is RETAINED.
      * Truth FN (VD=0, AF=0.0) is ALWAYS RETAINED.
    """
    env = _tool_env()
    samtools = shutil.which("samtools", path=env["PATH"])
    assert samtools is not None
    # Reheader a temp copy of real 172T_S8 reads to match the sliced test FASTA hs38DH.fa.fai
    # (dropping stale full-chromosome @SQ M5 tags) so samtools writes a valid MD5-verified CRAM.
    fai_lens = {
        ln.split("\t")[0]: int(ln.split("\t")[1])
        for ln in pathlib.Path(f"{FA_HS38DH}.fai").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    }
    reheaded_bam = media_tmp_dir / "172T_S8_reheaded.bam"
    with pysam.AlignmentFile(BAM_172T_S8, "rb") as src:
        hdr = src.header.to_dict()
        new_sq = []
        for sq in hdr.get("SQ", []):
            sn = sq["SN"]
            entry = {"SN": sn, "LN": fai_lens.get(sn, sq["LN"])}
            new_sq.append(entry)
        hdr["SQ"] = new_sq
        with pysam.AlignmentFile(reheaded_bam, "wb", header=hdr) as dst:
            for rec in src.fetch(until_eof=True):
                dst.write(rec)

    cram_path = media_tmp_dir / "172T_S8.cram"
    subprocess.run(
        [samtools, "view", "-C", "-T", str(FA_HS38DH), "-o", str(cram_path), str(reheaded_bam)],
        env=env,
        check=True,
    )
    subprocess.run([samtools, "index", str(cram_path)], env=env, check=True)
    assert pathlib.Path(f"{cram_path}.crai").is_file()

    # > 60 Mb BED territory triggers WGS Parquet cap
    wgs_bed = media_tmp_dir / "wgs_chr1.bed"
    wgs_bed.write_text("1\t1000000\t80000000\twgs_arm\n", encoding="utf-8")

    truth_vcf = _write_minimal_vcf(
        media_tmp_dir / "wgs_truth.vcf",
        "1",
        248956422,
        [
            ("1", 11182181, "A", "G", "PASS", "SNV", 363, 6, 0.0165),
            ("1", 11182150, "C", "T", "PASS", "SNV", 350, 0, 0.0),  # 0-read Truth FN
        ],
    )
    arm_a_vcf = _write_minimal_vcf(
        media_tmp_dir / "wgs_arm_a.vcf",
        "1",
        248956422,
        [
            ("1", 11182181, "A", "G", "PASS", "SNV", 363, 6, 0.0165),
        ],
    )
    arm_b_vcf = _write_minimal_vcf(
        media_tmp_dir / "wgs_arm_b.vcf",
        "1",
        248956422,
        [
            ("1", 11182181, "A", "G", "PASS", "SNV", 363, 6, 0.0165),
            ("1", 11182160, "A", "C", "v2;f0.01", "SNV", 500, 1, 0.002),  # DROP: VD=1 & AF=0.002
            ("1", 11182165, "G", "A", "f0.01", "SNV", 500, 2, 0.004),  # KEEP: VD>=2
            ("1", 11182170, "T", "C", "v2", "SNV", 50, 1, 0.020),  # KEEP: AF>=0.01
        ],
    )

    res = extract_unit_forensics_and_minibam(
        alignment_path=cram_path,
        ref_fa=FA_HS38DH,
        eval_bed=wgs_bed,
        out_dir=media_tmp_dir / "forensics_wgs",
        dataset_id="C01-D1",
        item_id="172T_S8_cram",
        arm_id="Arm_B2",
        arm_a_vcf=arm_a_vcf,
        arm_b_vcf=arm_b_vcf,
        truth_vcf=truth_vcf,
        flank_bp=120,
    )
    assert res.wgs_cap_applied is True
    assert res.dropped_by_wgs_cap == 1
    assert res.reads_extracted > 0

    rows_by_pos = {int(r["pos"]): r for r in pq.read_table(res.parquet_path).to_pylist()}
    assert 11182150 in rows_by_pos and rows_by_pos[11182150]["is_fn"] is True
    assert 11182160 not in rows_by_pos
    assert 11182165 in rows_by_pos
    assert 11182170 in rows_by_pos
    assert 11182181 in rows_by_pos and rows_by_pos[11182181]["ufec"] == 3


def test_render_locus_pileup_2400x1800_300dpi_png_svg_and_mplconfigdir(
    media_tmp_dir: pathlib.Path,
) -> None:
    out_png = media_tmp_dir / "pileup_172T_S8.png"
    out_svg = media_tmp_dir / "pileup_172T_S8.svg"

    res = render_locus_pileup(
        bam_path=BAM_172T_S8,
        ref_fa=FA_HS38DH,
        chrom="1",
        pos1=11182181,
        ref="A",
        alt="G",
        out_png=out_png,
        out_svg=out_svg,
        window_bp=60,
        title="172T_S8 1:11182181 A>G (Real SPE MI Consensus)",
        annotations={"Arm_B2": "PASS", "AF": "0.0165", "VD": 6},
        cache_dir=STUDY_CACHE_DIR,
        single_primer=True,
    )
    assert isinstance(res, PileupRenderResult)
    assert out_png.is_file() and out_svg.is_file()

    # Exact 2400x1800 300-DPI PNG contract
    with Image.open(out_png) as img:
        assert img.size == (2400, 1800)
        dpi = img.info.get("dpi")
        if dpi is not None:
            assert round(dpi[0]) == 300 and round(dpi[1]) == 300

    assert res.width_px == 2400
    assert res.height_px == 1800
    assert res.dpi == 300
    assert 10_000 < out_png.stat().st_size < 50 * 1024 * 1024
    assert 5_000 < out_svg.stat().st_size < 50 * 1024 * 1024
    svg_head = out_svg.read_text(encoding="utf-8")[:2048]
    assert "<svg" in svg_head

    # Zero-spill MPLCONFIGDIR under $CACHE/tmp
    expected_prefix = str((STUDY_CACHE_DIR / "tmp").resolve())
    assert str(res.mplconfigdir.resolve()).startswith(expected_prefix)
    assert str(os.environ.get("MPLCONFIGDIR", "")).startswith(expected_prefix)
    assert res.tier_d1.ufec == 3

    # Also verify hard-clipped reads render cleanly on HardClipInSV.S2.clipped.bam
    out_png2 = media_tmp_dir / "pileup_hardclip.png"
    out_svg2 = media_tmp_dir / "pileup_hardclip.svg"
    res2 = render_locus_pileup(
        bam_path=BAM_HARDCLIP_SV,
        ref_fa=FA_HG19,
        chrom="chr7",
        pos1=1856273,
        ref="C",
        alt="T",
        out_png=out_png2,
        out_svg=out_svg2,
        cache_dir=STUDY_CACHE_DIR,
    )
    assert res2.reads_plotted > 10
    with Image.open(out_png2) as img2:
        assert img2.size == (2400, 1800)


def test_build_igv_html_report_max_exemplars_25_and_xss_escaping(
    media_tmp_dir: pathlib.Path,
) -> None:
    png_ref = media_tmp_dir / "ex.png"
    svg_ref = media_tmp_dir / "ex.svg"
    render_locus_pileup(
        bam_path=BAM_172T_S8,
        ref_fa=FA_HS38DH,
        chrom="1",
        pos1=11182181,
        ref="A",
        alt="G",
        out_png=png_ref,
        out_svg=svg_ref,
        cache_dir=STUDY_CACHE_DIR,
    )

    exemplars = []
    classes = ("REG", "FN", "IMP", "FP")
    for idx in range(32):
        exemplars.append(
            {
                "case_id": f"ex_{idx:02d}",
                "dataset_id": "C06-D1",
                "locus_class": classes[idx % 4],
                "chrom": "1",
                "pos1": 11182181 + idx,
                "ref": "A",
                "alt": "G",
                "png_path": png_ref,
                "svg_path": svg_ref,
                "ufec": 3,
                "fmed_alt": 137.0,
                "fmed_ref": 141.0,
                "notes": "<script>alert('xss')</script>" if idx == 0 else f"locus-{idx}",
            }
        )

    out_html = media_tmp_dir / "igv_report.html"
    rep = build_igv_html_report(exemplars, out_html, max_exemplars=25)
    assert isinstance(rep, IgvReportResult)
    assert rep.total_candidates == 32
    assert rep.included_count == 25
    assert rep.truncated_count == 7
    assert rep.max_exemplars == 25
    assert out_html.is_file()
    assert out_html.stat().st_size < 50 * 1024 * 1024

    html_txt = out_html.read_text(encoding="utf-8")
    assert html_txt.count('class="exemplar-card"') == 25
    assert "<script>alert('xss')</script>" not in html_txt
    assert "&lt;script&gt;alert(&#x27;xss&#x27;)&lt;/script&gt;" in html_txt


def test_forensics_extractor_wgs_scopes_arm_a_contigs_and_priority_caps_loci_and_windows(
    media_tmp_dir: pathlib.Path,
) -> None:
    """
    Verify on WGS (>60 Mb):
    1. Arm_A IMP/REG comparisons are scoped strictly to contigs present in Arm_A (zero fake chr2 IMPs
       when 3-contig Arm_A omits chr2).
    2. `wgs_max_pileup_loci` and `wgs_max_minibam_windows` keep REG/IMP/FP/FN priority loci ahead of TP.
    """
    assert BAM_STRONGLOH_T.is_file() and FA_HG1K.is_file()
    wgs_bed = media_tmp_dir / "wgs_multi.bed"
    wgs_bed.write_text("21\t10900000\t48000000\twgs_chr21\n2\t1\t40000000\twgs_chr2\n", encoding="utf-8")

    # Arm_A only called contig "21", whereas truth + Arm_B include real loci on "21" plus uncalled contig "2"
    truth_vcf = _write_minimal_vcf(
        media_tmp_dir / "truth_multi.vcf",
        "21",
        48129895,
        [
            ("21", 11004987, "T", "C", "PASS", "SNV", 20, 10, 0.50),  # REG
            ("21", 11023618, "T", "C", "PASS", "SNV", 20, 10, 0.50),  # IMP
            ("21", 11027188, "G", "C", "PASS", "SNV", 20, 10, 0.50),  # TP
            ("21", 11005010, "A", "G", "PASS", "SNV", 20, 0, 0.0),    # FN
            ("2", 10000, "A", "G", "PASS", "SNV", 20, 10, 0.50),       # Truth TP on uncalled contig "2"
        ],
    )
    arm_a_vcf = _write_minimal_vcf(
        media_tmp_dir / "arm_a_chr21_only.vcf",
        "21",
        48129895,
        [
            ("21", 11004987, "T", "C", "PASS", "SNV", 20, 10, 0.50),
            ("21", 11023618, "T", "C", "v2", "SNV", 20, 10, 0.50),
            ("21", 11027188, "G", "C", "PASS", "SNV", 20, 10, 0.50),
        ],
    )
    arm_b_vcf = _write_minimal_vcf(
        media_tmp_dir / "arm_b_multi.vcf",
        "21",
        48129895,
        [
            ("21", 11004987, "T", "C", "v2", "SNV", 20, 10, 0.50),    # REG
            ("21", 11023618, "T", "C", "PASS", "SNV", 20, 10, 0.50),  # IMP
            ("21", 11027188, "G", "C", "PASS", "SNV", 20, 10, 0.50),  # TP
            ("21", 11033264, "T", "TA", "PASS", "Insertion", 20, 10, 0.50),  # FP
            ("2", 10000, "A", "G", "PASS", "SNV", 20, 10, 0.50),       # TP on "2" - MUST NOT be misclassified as IMP!
        ],
    )

    res = extract_unit_forensics_and_minibam(
        alignment_path=BAM_STRONGLOH_T,
        ref_fa=FA_HG1K,
        eval_bed=wgs_bed,
        out_dir=media_tmp_dir / "forensics_wgs_cap",
        dataset_id="C01-D2",
        item_id="StrongLOH_wgs",
        arm_id="Arm_B1",
        arm_a_vcf=arm_a_vcf,
        arm_b_vcf=arm_b_vcf,
        truth_vcf=truth_vcf,
        flank_bp=50,
        wgs_max_pileup_loci=4,
        wgs_max_minibam_windows=2,
    )
    assert res.wgs_cap_applied is True
    assert res.dropped_by_wgs_cap >= 2
    assert res.loci_total == 4
    by_key = {(r["chrom"], int(r["pos"])): r for r in res.records}
    # Tier-0 REG, Tier-1 IMP/FP, Tier-2 FN beat Tier-3 TP (including fake-IMP-avoided contig "2" TP)
    assert ("2", 10000) not in by_key
    assert by_key[("21", 11004987)]["is_reg"] is True
    assert by_key[("21", 11023618)]["is_imp"] is True
    assert by_key[("21", 11033264)]["is_fp"] is True
    assert by_key[("21", 11005010)]["is_fn"] is True


def test_forensics_bed_index_exact_boundaries_and_log_scaling() -> None:
    import time

    from lib.forensics_extractor import _build_bed_index, _in_bed_index, _in_bed_intervals

    # Unsorted overlapping & adjacent 0-based half-open BED intervals
    raw_ivs = {
        "chr21": [(100, 200), (150, 250), (10, 20), (20, 30)],
        "22": [(500, 600)],
        "chrM": [],
    }
    bed_idx = _build_bed_index(raw_ivs)

    # Exact 1-based VCF pos1 boundary match against naive linear scan (st < pos1 <= en)
    for chrom in ("chr21", "21", "22", "chr22", "chrM", "chrX"):
        for pos1 in (0, 9, 10, 11, 19, 20, 21, 30, 31, 100, 101, 200, 250, 251, 500, 501, 600, 601):
            alt_c = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
            ivs = raw_ivs.get(chrom) if chrom in raw_ivs else raw_ivs.get(alt_c)
            expected = bool(ivs) and any(st < pos1 <= en for st, en in ivs)
            assert _in_bed_index(chrom, pos1, bed_idx) is expected
            assert _in_bed_intervals(chrom, pos1, raw_ivs) is expected

    # WGS GIAB-scale speed gate: 50,000 intervals x 50,000 queries must stay O(N log M) (< 1.0s)
    wgs_ivs = {"chr1": [(i * 200, i * 200 + 100) for i in range(50_000)]}
    wgs_idx = _build_bed_index(wgs_ivs)
    t0 = time.monotonic()
    hits = sum(1 for i in range(50_000) if _in_bed_index("chr1", i * 200 + 50, wgs_idx))
    misses = sum(1 for i in range(50_000) if _in_bed_index("chr1", i * 200 + 150, wgs_idx))
    elapsed = time.monotonic() - t0
    assert hits == 50_000
    assert misses == 0
    assert elapsed < 1.0, f"BED index lookup regressed to linear scan ({elapsed:.2f}s for 100k queries)"


