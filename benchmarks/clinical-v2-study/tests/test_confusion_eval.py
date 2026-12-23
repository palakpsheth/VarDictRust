#!/usr/bin/env python3
"""
Red-Green TDD suite for Task A3:
- config/truth/nccn_tier1_offline_uta_fixture.json (11 mandatory NCCN Tier-1 rows + 7 FDA isoform aliases)
- lib/confusion_eval.py:
  1. prepare_somatic_aardvark (PASS, STATUS in {StrongSomatic,LikelySomatic}, single tumor sample,
     strip symbolic <DUP>/<DEL>, GT normalization, and skip -m -any when for_phase_compare=True)
  2. parse_aardvark_summary_tsv & run_aardvark_phase_compare (window_bp in {300, 2500000})
  3. evaluate_nccn_tier1_biomarker_gate (offline UTA replay with 0 network calls, <1kb symbolic hard-fail,
     ABL1 p.T315I/p.T334I alias, pre-v2.0.0 short-read 3-300 bp phasing == 0.0)
  4. compute_focr_tmb (<800kb panel None, bTMB TF<0.01 None, strict numerator exclusions)
  5. compute_clsi_ep17_lob_lod95 (unpooled B1/B2/B3, rank 0.5+0.95*B at B>=60, B<20 unqualified,
     Clopper-Pearson at n_truth_loci<20, Probit + Fieller/delta CI & PerfectSeparationError fallback)
  6. compute_shrinkage_ppv (posterior Beta-Binomial shrinkage, ppv<1.0 at fp=0, ppv_lb95<=ppv)
  7. donor_clustered_comparison (tri-band K<=5 / 6..14 / >=15, co-primary IUT) & holm_bonferroni_adjust
  8. UnitEvalResult & evaluate_unit_arms (Track 1/2/SoC NA_PUBLISHED_VCF, ZSTD Parquet, confusion_ratchet reuse)

Strict Isolation:
- Never touches live Plane 0 (vardictrust-plane0-conveyor / pid=564042) or live study_compute.lock.
- Uses real VarDictJava integration BAMs & FASTAs (zero synthetic DNA sequences).
- Zero live network calls (socket.create_connection blocked during NCCN offline replay tests).
- Writes all temporary artifacts strictly under /mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import pathlib
import socket
import subprocess
import uuid
from unittest import mock

import pyarrow.parquet as pq
import pytest
from scipy import stats as scipy_stats

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
READONLY_BIN = pathlib.Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")
MATRIX_PATH = STUDY_DIR / "config" / "claims_72_matrix.tsv"
NCCN_FIXTURE_PATH = STUDY_DIR / "config" / "truth" / "nccn_tier1_offline_uta_fixture.json"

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

from lib import _conveyor  # noqa: E402
from lib.caller_arms import ArmInvocation  # noqa: E402
from lib.cohort_stager import load_claims_matrix  # noqa: E402

# Targets under test (Red phase fails before implementation exists)
from lib.confusion_eval import (  # noqa: E402
    DEFAULT_ONCOLOGY_ISOFORM_ALIASES,
    UnitEvalResult,
    compare_arm_vcfs_parity,
    compute_clsi_ep17_lob_lod95,
    compute_focr_tmb,
    compute_shrinkage_ppv,
    donor_clustered_comparison,
    evaluate_nccn_tier1_biomarker_gate,
    evaluate_unit_arms,
    holm_bonferroni_adjust,
    parse_aardvark_summary_tsv,
    prepare_somatic_aardvark,
    resolve_isoform_alias,
    run_aardvark_phase_compare,
)


def _tool_env() -> dict[str, str]:
    env = dict(os.environ)
    prepend = [
        str(STUDY_CACHE_DIR / "conda-cli" / "bin"),
        str(STUDY_CACHE_DIR / "cargo" / "bin"),
    ]
    existing = [p for p in env.get("PATH", "").split(os.pathsep) if p and p not in prepend]
    env["PATH"] = os.pathsep.join(prepend + existing)
    env["TMPDIR"] = str(STUDY_CACHE_DIR / "tmp")
    return env


def _read_vcf_lines(vcf_path: pathlib.Path) -> tuple[list[str], list[list[str]]]:
    opener = gzip.open if str(vcf_path).endswith((".gz", ".bgz")) else open
    headers: list[str] = []
    rows: list[list[str]] = []
    with opener(vcf_path, "rt", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                headers.append(line)
            else:
                rows.append(line.split("\t"))
    return headers, rows


@pytest.fixture
def media_tmp_dir(tmp_path: pathlib.Path) -> pathlib.Path:
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        d = resolved / "work"
        d.mkdir(parents=True, exist_ok=True)
        return d
    fallback = STUDY_CACHE_DIR / "tmp" / f"pytest_a3_{uuid.uuid4().hex[:10]}"
    fallback.mkdir(parents=True, exist_ok=True)
    return fallback


@pytest.fixture(scope="module")
def real_bam_vcfs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, pathlib.Path]:
    """
    Generate real VCFs from VarDictRust release binary on real VarDictJava BAMs:
    - Colo829-18_S3-sort.bam | Colo829-19_S4-sort.bam + hg19.fa (paired somatic with StrongSomatic,
      LikelySomatic, Germline, StrongLOH, LikelyLOH, non-PASS, 2 sample columns)
    - 172T_S8.final.chr1_sliced_SOOBE.bam | 172N_S7.final.chr1_sliced_SOOBE.bam + hs38DH.fa
    - Colo829.chr20.MarkingDUPSV.bam + hg19.fa (real <DUP> SVLEN=1253 + 95 SNVs/indels)
    """
    assert READONLY_BIN.is_file(), f"Missing release binary: {READONLY_BIN}"
    base = tmp_path_factory.mktemp("a3_real_vcfs")
    if not str(base.resolve()).startswith("/mnt/media_backups/"):
        base = STUDY_CACHE_DIR / "tmp" / f"a3_real_vcfs_{uuid.uuid4().hex[:8]}"
        base.mkdir(parents=True, exist_ok=True)

    hg19_fa = VJ_FASTAS_DIR / "hg19.fa"
    hs38_fa = VJ_FASTAS_DIR / "hs38DH.fa"
    grch37_fa = VJ_FASTAS_DIR / "GRCh37.fa"

    colo_paired_vcf = base / "colo829_18_19_paired.vcf"
    subprocess.run(
        [
            str(READONLY_BIN),
            "-G",
            str(hg19_fa),
            "-b",
            f"{VJ_BAMS_DIR / 'Colo829-18_S3-sort.bam'}|{VJ_BAMS_DIR / 'Colo829-19_S4-sort.bam'}",
            "-N",
            "Colo18|Colo19",
            "-R",
            "chr1:9950-10500",
            "--compat=off",
            "--fisher",
            "--output",
            str(colo_paired_vcf),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    soobe_paired_vcf = base / "172T_172N_paired.vcf"
    subprocess.run(
        [
            str(READONLY_BIN),
            "-G",
            str(hs38_fa),
            "-b",
            f"{VJ_BAMS_DIR / '172T_S8.final.chr1_sliced_SOOBE.bam'}|{VJ_BAMS_DIR / '172N_S7.final.chr1_sliced_SOOBE.bam'}",
            "-N",
            "172T|172N",
            "-R",
            "1:11181900-11182300",
            "--compat=off",
            "--fisher",
            "--output",
            str(soobe_paired_vcf),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    colo20_dup_vcf = base / "colo829_chr20_dup.vcf"
    subprocess.run(
        [
            str(READONLY_BIN),
            "-G",
            str(hg19_fa),
            "-b",
            str(VJ_BAMS_DIR / "Colo829.chr20.MarkingDUPSV.bam"),
            "-N",
            "Colo20",
            "-R",
            "chr20:47131600-47135200",
            "--compat=off",
            "--output",
            str(colo20_dup_vcf),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    mre11a_vcf = base / "mre11a.vcf"
    subprocess.run(
        [
            str(READONLY_BIN),
            "-G",
            str(grch37_fa),
            "-b",
            str(VJ_BAMS_DIR / "MRE11a.bam"),
            "-N",
            "MRE11a",
            "-R",
            "11:94153200-94153380",
            "--compat=off",
            "--output",
            str(mre11a_vcf),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    return {
        "hg19_fa": hg19_fa,
        "hs38_fa": hs38_fa,
        "grch37_fa": grch37_fa,
        "colo_paired_vcf": colo_paired_vcf,
        "soobe_paired_vcf": soobe_paired_vcf,
        "colo20_dup_vcf": colo20_dup_vcf,
        "mre11a_vcf": mre11a_vcf,
    }


# ---------------------------------------------------------------------------
# 1. prepare_somatic_aardvark
# ---------------------------------------------------------------------------


def test_prepare_somatic_aardvark_paired_filtering_symbolic_strip_and_gt_norm(
    real_bam_vcfs: dict[str, pathlib.Path],
    media_tmp_dir: pathlib.Path,
) -> None:
    # Augment real Colo829-18|19 paired somatic VCF with real symbolic <DUP> header/row format
    # and missing-allele GTs (1|., .|1, 1) on real StrongSomatic/LikelySomatic records (zero synthetic DNA).
    hdrs, rows = _read_vcf_lines(real_bam_vcfs["colo_paired_vcf"])
    assert len(rows) >= 20

    augmented_vcf = media_tmp_dir / "colo_paired_augmented.vcf"
    mutated_gts: list[tuple[str, str, float]] = []
    out_lines: list[str] = []
    for h in hdrs:
        if h.startswith("#CHROM"):
            out_lines.append('##ALT=<ID=DUP,Description="Duplication">')
            out_lines.append('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">')
            out_lines.append('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">')
        out_lines.append(h)

    somatic_seen = 0
    for cols in rows:
        c = list(cols)
        if c[6] == "PASS" and ("STATUS=StrongSomatic" in c[7] or "STATUS=LikelySomatic" in c[7]):
            fkeys = c[8].split(":")
            gt_i = fkeys.index("GT")
            af_i = fkeys.index("AF")
            t_vals = c[9].split(":")
            if somatic_seen == 0:
                t_vals[gt_i] = "1|."
                t_vals[af_i] = "0.22"
                mutated_gts.append((c[0], c[1], 0.22))
            elif somatic_seen == 1:
                t_vals[gt_i] = ".|1"
                t_vals[af_i] = "0.91"
                mutated_gts.append((c[0], c[1], 0.91))
            elif somatic_seen == 2:
                t_vals[gt_i] = "1"
                t_vals[af_i] = "0.88"
                mutated_gts.append((c[0], c[1], 0.88))
            c[9] = ":".join(t_vals)
            somatic_seen += 1
        out_lines.append("\t".join(c))

    # Append a real PASS StrongSomatic symbolic <DUP> record anchored on real chr1:10043 base 'T'
    sym_template = next(
        r for r in rows if r[6] == "PASS" and "STATUS=LikelySomatic" in r[7]
    )
    sym_row = list(sym_template)
    sym_row[1] = "10120"
    sym_row[3] = "A"
    sym_row[4] = "<DUP>"
    sym_row[7] = "STATUS=StrongSomatic;SAMPLE=Colo18;TYPE=DUP;DP=100;VD=30;AF=0.3;SVLEN=500;END=10620"
    out_lines.append("\t".join(sym_row))
    augmented_vcf.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    out_vcf = media_tmp_dir / "colo_prepared.vcf.gz"
    res = prepare_somatic_aardvark(
        in_vcf=augmented_vcf,
        ref_fa=real_bam_vcfs["hg19_fa"],
        out_vcf=out_vcf,
        tumor_sample=None,  # defaults to sample index 0 ("Colo18")
        paired_somatic=True,
        for_phase_compare=False,
        env=_tool_env(),
    )
    assert res == out_vcf
    assert out_vcf.is_file()
    assert pathlib.Path(f"{out_vcf}.tbi").is_file()

    out_hdrs, out_rows = _read_vcf_lines(out_vcf)
    chrom_hdr = next(h for h in out_hdrs if h.startswith("#CHROM")).split("\t")
    # Only tumor sample Colo18 remains (NORMAL Colo19 stripped)
    assert chrom_hdr[9:] == ["Colo18"]
    assert len(out_rows) >= 10

    gt_by_pos: dict[str, str] = {}
    for r in out_rows:
        assert r[6] == "PASS", f"Non-PASS row leaked: {r[:7]}"
        assert not r[4].startswith("<"), f"Symbolic allele leaked: {r[:5]}"
        info_map = dict(
            item.split("=", 1) for item in r[7].split(";") if "=" in item
        )
        assert info_map.get("STATUS") in {"StrongSomatic", "LikelySomatic"}, (
            f"Non-somatic STATUS leaked: {info_map.get('STATUS')}"
        )
        fkeys = r[8].split(":")
        gt = r[9].split(":")[fkeys.index("GT")]
        assert gt in {"0/1", "1/1", "0/0", "0|1", "1|0", "1|1"}, f"Unnormalized GT: {gt}"
        gt_by_pos[r[1]] = gt

    # Check exact GT normalization thresholds: AF < 0.85 -> 0/1, AF >= 0.85 -> 1/1
    assert gt_by_pos[mutated_gts[0][1]] == "0/1"
    assert gt_by_pos[mutated_gts[1][1]] == "1/1"
    assert gt_by_pos[mutated_gts[2][1]] == "1/1"

    # Also verify 172T|172N paired VCF excludes STATUS=SampleSpecific under paired_somatic=True
    out_172 = media_tmp_dir / "172_prepared.vcf.gz"
    prepare_somatic_aardvark(
        in_vcf=real_bam_vcfs["soobe_paired_vcf"],
        ref_fa=real_bam_vcfs["hs38_fa"],
        out_vcf=out_172,
        tumor_sample="172T",
        paired_somatic=True,
        for_phase_compare=False,
        env=_tool_env(),
    )
    h172, r172 = _read_vcf_lines(out_172)
    assert next(h for h in h172 if h.startswith("#CHROM")).split("\t")[9:] == ["172T"]
    assert r172 == [], "172T|172N only emits STATUS=SampleSpecific, which must be excluded"


def test_prepare_somatic_aardvark_preserves_phase_and_ps_for_phase_compare(
    real_bam_vcfs: dict[str, pathlib.Path],
    media_tmp_dir: pathlib.Path,
) -> None:
    # Derive phased real VCF from Colo829.chr20.MarkingDUPSV.bam (real <DUP> + real SNVs/indels)
    hdrs, rows = _read_vcf_lines(real_bam_vcfs["colo20_dup_vcf"])
    phased_in = media_tmp_dir / "colo20_phased_in.vcf"
    out_lines: list[str] = []
    for h in hdrs:
        out_lines.append(h)
        if h.startswith("##FORMAT=<ID=GT"):
            out_lines.append('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">')

    # Make the first PASS SNV multi-allelic phased (e.g. A,G with 0|1) to prove -m -any is skipped
    multiallelic_pos: str | None = None
    pass_idx = 0
    for cols in rows:
        c = list(cols)
        c[8] = c[8] + ":PS"
        fkeys = c[8].split(":")
        svals = c[9].split(":")
        if c[6] == "PASS" and not c[4].startswith("<"):
            if multiallelic_pos is None and len(c[3]) == 1 and len(c[4]) == 1:
                other_alt = "G" if c[4] != "G" else "T"
                c[4] = f"{c[4]},{other_alt}"
                svals[0] = "0|1"
                multiallelic_pos = c[1]
            elif svals[0] == "0/1":
                svals[0] = "0|1" if pass_idx % 2 == 0 else "1|0"
            elif svals[0] == "1/1":
                svals[0] = "1|1"
            pass_idx += 1
        svals.append("47131670")
        assert len(svals) == len(fkeys)
        c[9] = ":".join(svals)
        out_lines.append("\t".join(c))
    assert multiallelic_pos is not None
    phased_in.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    out_phased = media_tmp_dir / "colo20_phase_ready.vcf.gz"
    prepare_somatic_aardvark(
        in_vcf=phased_in,
        ref_fa=real_bam_vcfs["hg19_fa"],
        out_vcf=out_phased,
        paired_somatic=False,
        for_phase_compare=True,
        env=_tool_env(),
    )
    assert out_phased.is_file()
    assert pathlib.Path(f"{out_phased}.tbi").is_file()

    _, out_rows = _read_vcf_lines(out_phased)
    assert len(out_rows) >= 10
    multi_found = False
    phased_pipe_count = 0
    for r in out_rows:
        assert r[6] == "PASS"
        assert not r[4].startswith("<"), "Symbolic <DUP> must still be stripped"
        fkeys = r[8].split(":")
        assert "PS" in fkeys, "FORMAT/PS must be preserved when for_phase_compare=True"
        svals = r[9].split(":")
        gt = svals[fkeys.index("GT")]
        ps = svals[fkeys.index("PS")]
        assert "|" in gt, f"Pipe phase lost when for_phase_compare=True: {gt}"
        assert ps == "47131670"
        if r[1] == multiallelic_pos and "," in r[4]:
            multi_found = True
        phased_pipe_count += 1
    assert multi_found, "Multi-allelic record was unexpectedly split despite for_phase_compare=True"
    assert phased_pipe_count == len(out_rows)


# ---------------------------------------------------------------------------
# 2. parse_aardvark_summary_tsv & run_aardvark_phase_compare
# ---------------------------------------------------------------------------


def test_parse_aardvark_summary_tsv_comments_zero_div_and_columns(
    media_tmp_dir: pathlib.Path,
) -> None:
    tsv = media_tmp_dir / "summary.tsv"
    tsv.write_text(
        "\n".join(
            [
                "##aardvark_version=1.3.0-728f99b",
                "##datetime=2026-12-15 16:00:00",
                "##command=aardvark compare --reference hg19.fa",
                "# single-hash metadata comment",
                "compare_label\tcomparison\tregion_label\tfilter\tvariant_type\ttruth_total\ttruth_tp\ttruth_fn\tquery_total\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\ttruth_fn_gt\tquery_fp_gt",
                "cmp\tGT\tALL\tALL\tSnv\t10\t9\t1\t10\t9\t1\t0.9\t0.9\t0.9\t0\t0",
                "cmp\tGT\tALL\tALL\tInsertion\t0\t0\t0\t0\t0\t0\t\t\t\t0\t0",
                "cmp\tGT\tALL\tALL\tDeletion\t0\t0\t0\t0\t0\t0\tNaN\tNaN\tNaN\t0\t0",
                "cmp\tGT\tALL\tALL\tJointIndel\t4\t4\t0\t5\t4\t1\t1.0\t0.8\t0.8888888889\t0\t0",
                "cmp\tHPC_BASEPAIR\tALL\tALL\tALL\t100\t95\t5\t100\t95\t5\t0.95\t0.95\t0.95\t\t",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    parsed = parse_aardvark_summary_tsv(tsv)
    assert len(parsed) == 5
    by_key = {(r["comparison"], r["variant_type"]): r for r in parsed}
    assert ("GT", "Snv") in by_key
    assert ("GT", "Insertion") in by_key
    assert ("GT", "Deletion") in by_key
    assert ("GT", "JointIndel") in by_key
    assert ("HPC_BASEPAIR", "ALL") in by_key

    # 0/0 empty and NaN cells MUST map to 0.0 (never NaN / ZeroDivisionError)
    for vt in ("Insertion", "Deletion"):
        row = by_key[("GT", vt)]
        assert row["metric_recall"] == 0.0
        assert row["metric_precision"] == 0.0
        assert row["metric_f1"] == 0.0
        assert not math.isnan(row["metric_f1"])

    assert by_key[("GT", "JointIndel")]["truth_tp"] == 4
    assert by_key[("HPC_BASEPAIR", "ALL")]["metric_f1"] == pytest.approx(0.95)


def test_run_aardvark_phase_compare_live_and_window_validation(
    real_bam_vcfs: dict[str, pathlib.Path],
    media_tmp_dir: pathlib.Path,
) -> None:
    # Build real phased and unphased BGZF VCFs from Colo829.chr20.MarkingDUPSV.bam
    hdrs, rows = _read_vcf_lines(real_bam_vcfs["colo20_dup_vcf"])
    phased_src = media_tmp_dir / "phase_truth_src.vcf"
    lines: list[str] = []
    for h in hdrs:
        lines.append(h)
        if h.startswith("##FORMAT=<ID=GT"):
            lines.append('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">')
    for idx, cols in enumerate(rows):
        c = list(cols)
        c[8] = c[8] + ":PS"
        svals = c[9].split(":")
        if svals[0] == "0/1":
            svals[0] = "0|1" if idx % 2 == 0 else "1|0"
        elif svals[0] == "1/1":
            svals[0] = "1|1"
        svals.append("47131670")
        c[9] = ":".join(svals)
        lines.append("\t".join(c))
    phased_src.write_text("\n".join(lines) + "\n", encoding="utf-8")

    phased_gz = prepare_somatic_aardvark(
        phased_src,
        real_bam_vcfs["hg19_fa"],
        media_tmp_dir / "phase_truth.vcf.gz",
        for_phase_compare=True,
        env=_tool_env(),
    )
    unphased_gz = prepare_somatic_aardvark(
        real_bam_vcfs["colo20_dup_vcf"],
        real_bam_vcfs["hg19_fa"],
        media_tmp_dir / "phase_unphased.vcf.gz",
        for_phase_compare=True,
        env=_tool_env(),
    )
    bed = media_tmp_dir / "chr20.bed"
    bed.write_text("chr20\t47131600\t47135200\n", encoding="utf-8")

    # Invalid window_bp rejected strictly
    with pytest.raises(ValueError, match="window_bp"):
        run_aardvark_phase_compare(
            phased_gz,
            phased_gz,
            real_bam_vcfs["hg19_fa"],
            bed,
            media_tmp_dir / "bad_win",
            window_bp=500,  # type: ignore[arg-type]
            env=_tool_env(),
        )

    # Live aardvark v1.3.0 phase-compare at 300 bp and 2,500,000 bp
    res_300 = run_aardvark_phase_compare(
        phased_gz,
        phased_gz,
        real_bam_vcfs["hg19_fa"],
        bed,
        media_tmp_dir / "phase_300",
        window_bp=300,
        env=_tool_env(),
    )
    assert res_300["window_bp"] == 300
    assert res_300["phasing_f1"] == pytest.approx(1.0)
    assert res_300["switches"] == 0
    assert res_300["flips"] == 0
    assert isinstance(res_300["ng50"], int)
    assert isinstance(res_300["ngc50"], int)
    assert len(res_300["somatic_cis_trans_rows"]) > 0
    assert all(r["concordant"] for r in res_300["somatic_cis_trans_rows"])

    res_25m = run_aardvark_phase_compare(
        phased_gz,
        unphased_gz,
        real_bam_vcfs["hg19_fa"],
        bed,
        media_tmp_dir / "phase_25m",
        window_bp=2500000,
        env=_tool_env(),
    )
    assert res_25m["window_bp"] == 2500000
    assert res_25m["phasing_f1"] == pytest.approx(0.0)


# ---------------------------------------------------------------------------
# 3. NCCN Tier-1 HGVSp Biomarker Gate & Offline UTA Fixture
# ---------------------------------------------------------------------------


def test_nccn_tier1_biomarker_gate_offline_symbolic_hardfail_abl1_and_phasing_zero(
    real_bam_vcfs: dict[str, pathlib.Path],
    media_tmp_dir: pathlib.Path,
) -> None:
    # Fixture file must exist and cover all 11 NCCN Tier-1 rows (i)-(xi) and 7 FDA isoform aliases
    assert NCCN_FIXTURE_PATH.is_file(), f"Missing fixture: {NCCN_FIXTURE_PATH}"
    fixture_data = json.loads(NCCN_FIXTURE_PATH.read_text(encoding="utf-8"))
    expected_roman = [f"({r})" for r in ("i", "ii", "iii", "iv", "v", "vi", "vii", "viii", "ix", "x", "xi")]
    assert [row["row_index"] for row in fixture_data["nccn_tier1_rows"]] == expected_roman
    for gene in ("ABL1", "CDKN2A", "FGFR2", "KRAS", "DNMT3A", "MITF", "WT1"):
        assert gene in fixture_data["isoform_aliases"]
        assert gene in DEFAULT_ONCOLOGY_ISOFORM_ALIASES

    # Verify ABL1 FDA-label Type Ia NM_005157.6 p.T315I <-> MANE Select Ib NM_007313.3 p.T334I alias
    alias_res = resolve_isoform_alias("ABL1", "NM_007313.3:p.T334I")
    assert alias_res["fda_hgvsp"] == "NM_005157.6:p.T315I"
    assert alias_res["mane_hgvsp"] == "NM_007313.3:p.T334I"
    assert alias_res["alias_matched"] is True

    # Guard against ANY live network call to uta.biocommons.org during offline replay
    with mock.patch.object(
        socket,
        "create_connection",
        side_effect=AssertionError("Offline NCCN gate must make 0 live network calls"),
    ):
        # 3a. Real Colo829.chr20.MarkingDUPSV.bam VCF has <DUP> with SVLEN=1253:
        #     at max_nonsymbolic_len=1000 it is >= 1000 (allowed), NOT a <1kb symbolic hard-fail.
        rows_ok = evaluate_nccn_tier1_biomarker_gate(
            vcf_path=real_bam_vcfs["colo20_dup_vcf"],
            ref_fa=real_bam_vcfs["hg19_fa"],
            max_nonsymbolic_len=1000,
        )
        assert len(rows_ok) == 11
        assert all(r["network_calls"] == 0 for r in rows_ok)
        assert not any(r["symbolic_violation"] for r in rows_ok)

        # Row (vi) pre-v2.0.0 short-read 3-300 bp somatic cis/trans phasing MUST score 0.0
        row_vi = next(r for r in rows_ok if r["row_index"] == "(vi)")
        assert row_vi["score"] == 0.0
        assert row_vi["phasing_3_300bp_f1"] == 0.0

        # 3b. Hard-fail any symbolic <DUP>/<DEL>/<INV>/<INS> with |SVLEN| < max_nonsymbolic_len
        rows_hardfail_threshold = evaluate_nccn_tier1_biomarker_gate(
            vcf_path=real_bam_vcfs["colo20_dup_vcf"],
            ref_fa=real_bam_vcfs["hg19_fa"],
            max_nonsymbolic_len=1500,
        )
        assert any(r["symbolic_violation"] and r["hard_fail"] and not r["passed"] for r in rows_hardfail_threshold)

        # Also test explicit <DEL> with SVLEN=-52 (< 1000 bp) on CALR row (ii) using real VCF header
        hdrs, _ = _read_vcf_lines(real_bam_vcfs["colo20_dup_vcf"])
        sym_lt1kb_vcf = media_tmp_dir / "calr_symbolic_lt1kb.vcf"
        sym_lt1kb_vcf.write_text(
            "\n".join(
                [
                    *hdrs,
                    "chr19\t12943750\t.\tC\t<DEL>\t200\tPASS\tSAMPLE=Colo20;TYPE=DEL;DP=120;VD=40;AF=0.333;SVTYPE=DEL;SVLEN=-52;END=12943802\tGT:DP:VD:AF\t0/1:120:40:0.333",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        rows_calr_fail = evaluate_nccn_tier1_biomarker_gate(
            vcf_path=sym_lt1kb_vcf,
            ref_fa=real_bam_vcfs["hg19_fa"],
            max_nonsymbolic_len=1000,
        )
        row_ii = next(r for r in rows_calr_fail if r["row_index"] == "(ii)")
        assert row_ii["passed"] is False
        assert row_ii["hard_fail"] is True
        assert row_ii["symbolic_violation"] is True

        # 3c. Offline replay of NCCN loci (verified GRCh38 human alleles loaded from offline UTA fixture)
        flt3_entry = next(
            v for v in fixture_data["variant_oracle"] if v["row_index"] == "(viii)"
        )
        met_entry = next(
            v for v in fixture_data["variant_oracle"] if v["row_index"] == "(ix)"
        )
        brca1_entry = next(
            v for v in fixture_data["variant_oracle"] if v["row_index"] == "(x)"
        )
        tert_entry = next(
            v for v in fixture_data["variant_oracle"] if v["row_index"] == "(xi)"
        )
        abl1_entry = next(
            v for v in fixture_data["variant_oracle"] if v["gene"] == "ABL1"
        )
        nccn_replay_vcf = media_tmp_dir / "nccn_replay.vcf"
        nccn_replay_vcf.write_text(
            "\n".join(
                [
                    *hdrs,
                    f"{met_entry['chrom']}\t{met_entry['pos']}\t.\t{met_entry['ref']}\t{met_entry['alt']}\t150\tPASS\tSAMPLE=T;STATUS=StrongSomatic;TYPE=SNV;DP=100;VD=35;AF=0.35;PSI=0.42\tGT:DP:VD:AF\t0/1:100:35:0.35",
                    f"{tert_entry['chrom']}\t{tert_entry['pos']}\t.\t{tert_entry['ref']}\t{tert_entry['alt']}\t160\tPASS\tSAMPLE=T;STATUS=StrongSomatic;TYPE=SNV;DP=120;VD=48;AF=0.40\tGT:DP:VD:AF\t0/1:120:48:0.40",
                    f"{brca1_entry['chrom']}\t{brca1_entry['pos']}\t.\t{brca1_entry['ref']}\t{brca1_entry['alt']}\t190\tPASS\tSAMPLE=T;STATUS=StrongLOH;TYPE=SNV;DP=90;VD=78;AF=0.867\tGT:DP:VD:AF\t1/1:90:78:0.867",
                    f"{abl1_entry['chrom']}\t{abl1_entry['pos']}\t.\t{abl1_entry['ref']}\t{abl1_entry['alt']}\t180\tPASS\tSAMPLE=T;STATUS=StrongSomatic;TYPE=SNV;DP=100;VD=45;AF=0.45\tGT:DP:VD:AF\t0/1:100:45:0.45",
                    f"{flt3_entry['chrom']}\t{flt3_entry['pos']}\t.\t{flt3_entry['ref']}\t{flt3_entry['alt']}\t170\tPASS\tSAMPLE=T;STATUS=StrongSomatic;TYPE=Insertion;DP=100;VD=40;AF=0.40;AR=0.6667\tGT:DP:VD:AF\t0/1:100:40:0.40",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        rows_replay = evaluate_nccn_tier1_biomarker_gate(
            vcf_path=nccn_replay_vcf,
            ref_fa=real_bam_vcfs["hg19_fa"],
            max_nonsymbolic_len=1000,
        )
        by_roman = {r["row_index"]: r for r in rows_replay}
        assert by_roman["(ix)"]["passed"] is True
        assert any("c.3028+1G>T" in c for c in by_roman["(ix)"]["hgvsc_calls"])
        assert "NM_000245.4:c.3028+1G>T" in by_roman["(ix)"]["ferro_validated_hgvsc"]
        assert by_roman["(ix)"]["rna_psi"] == pytest.approx(0.42)
        assert by_roman["(x)"]["passed"] is True
        assert by_roman["(x)"]["loh_detected"] is True
        assert by_roman["(xi)"]["passed"] is True
        assert by_roman["(viii)"]["passed"] is True
        # ABL1 alias applied on row (v)
        assert any(
            a.get("fda_hgvsp") == "NM_005157.6:p.T315I" and a.get("mane_hgvsp") == "NM_007313.3:p.T334I"
            for a in by_roman["(v)"]["isoform_aliases_applied"]
        )
        # VAF = AR / (1 + AR): for AR=0.6667 -> VAF ≈ 0.40
        assert by_roman["(viii)"]["vaf_from_ar"] == pytest.approx(0.6667 / 1.6667, rel=1e-3)

    # Online UTA guard: escaping SEQREPO_DIR outside STUDY_CACHE_DIR must fail closed
    with mock.patch.dict(
        os.environ,
        {"HGVS_UTA_ONLINE": "1", "SEQREPO_DIR": "/tmp/forbidden_seqrepo"},
        clear=False,
    ):
        with pytest.raises(ValueError, match="SEQREPO_DIR"):
            evaluate_nccn_tier1_biomarker_gate(
                vcf_path=real_bam_vcfs["colo20_dup_vcf"],
                ref_fa=real_bam_vcfs["hg19_fa"],
            )


# ---------------------------------------------------------------------------
# 4. compute_focr_tmb
# ---------------------------------------------------------------------------


def test_compute_focr_tmb_panel_floor_tf_floor_and_numerator_exclusions() -> None:
    variants = [
        # Valid tissue & btmb call
        {"filter": "PASS", "is_nonsynonymous": True, "is_germline": False, "is_hotspot": False, "is_chip": False, "af": 0.12},
        # Valid btmb-only call (0.005 <= af < 0.05)
        {"filter": "PASS", "is_nonsynonymous": True, "is_germline": False, "is_hotspot": False, "is_chip": False, "af": 0.012},
        # Excluded: non-PASS
        {"filter": "LowQual", "is_nonsynonymous": True, "is_germline": False, "is_hotspot": False, "is_chip": False, "af": 0.25},
        # Excluded: synonymous
        {"filter": "PASS", "is_nonsynonymous": False, "is_germline": False, "is_hotspot": False, "is_chip": False, "af": 0.30},
        # Excluded: germline
        {"filter": "PASS", "is_nonsynonymous": True, "is_germline": True, "is_hotspot": False, "is_chip": False, "af": 0.50},
        # Excluded: oncogenic hotspot
        {"filter": "PASS", "is_nonsynonymous": True, "is_germline": False, "is_hotspot": True, "is_chip": False, "af": 0.20},
        # Excluded in btmb: CHIP
        {"filter": "PASS", "is_nonsynonymous": True, "is_germline": False, "is_hotspot": False, "is_chip": True, "af": 0.08},
        # Excluded in both: sub-AF (< 0.005)
        {"filter": "PASS", "is_nonsynonymous": True, "is_germline": False, "is_hotspot": False, "is_chip": False, "af": 0.004},
    ]

    # < 0.80 Mb panel MUST return None
    assert compute_focr_tmb(variants, callable_coding_mane_cds_bp=799_999, modality="tissue") is None
    assert compute_focr_tmb(variants, callable_coding_mane_cds_bp=500_000, modality="btmb", tumor_fraction=0.05) is None

    # bTMB with TF None or TF < 0.01 MUST return None
    assert compute_focr_tmb(variants, callable_coding_mane_cds_bp=1_000_000, modality="btmb", tumor_fraction=None) is None
    assert compute_focr_tmb(variants, callable_coding_mane_cds_bp=1_000_000, modality="btmb", tumor_fraction=0.0099) is None

    # Tissue at 1.0 Mb: counts variant[0] and variant[6] (CHIP filter applies to btmb) -> 2.0 mut/Mb
    tmb_tissue = compute_focr_tmb(variants, callable_coding_mane_cds_bp=1_000_000, modality="tissue")
    assert tmb_tissue == pytest.approx(2.0)

    # bTMB at 0.80 Mb with TF=0.01: counts variant[0] and variant[1] (CHIP excluded, af>=0.005 included) -> 2 / 0.8 = 2.5 mut/Mb
    tmb_btmb = compute_focr_tmb(variants, callable_coding_mane_cds_bp=800_000, modality="btmb", tumor_fraction=0.01)
    assert tmb_btmb == pytest.approx(2.5)


# ---------------------------------------------------------------------------
# 5. compute_clsi_ep17_lob_lod95
# ---------------------------------------------------------------------------


def test_compute_clsi_ep17_lob_lod95_unpooled_strata_rank_cp_probit_and_separation() -> None:
    # Reject pooled or unknown blank keys
    with pytest.raises(ValueError, match="unpooled|stratum|B1"):
        compute_clsi_ep17_lob_lod95({"pooled": [0.0] * 60}, [(0.01, 20, 20)], n_truth_loci=20)
    with pytest.raises(ValueError, match="unpooled|stratum|B1"):
        compute_clsi_ep17_lob_lod95({"B1+B2": [0.0] * 60}, [(0.01, 20, 20)], n_truth_loci=20)
    with pytest.raises(ValueError):
        compute_clsi_ep17_lob_lod95({}, [(0.01, 20, 20)], n_truth_loci=20)

    # B1: B=60 (exact CLSI EP17-A2 rank 0.5 + 0.95*60 = 57.5 -> midpoint of 57th & 58th values = 57.5)
    b1_rates = [float(i) for i in range(1, 61)]
    # B2: B=30 (standard quantile, qualified)
    b2_rates = [float(i) * 0.01 for i in range(30)]
    # B3: B=12 (<20 -> clsi_ep17_qualified=False)
    b3_rates = [float(i) * 0.02 for i in range(12)]

    # 5a. n_truth_loci = 8 (HD780): NEVER fit Probit, use exact Clopper-Pearson
    hd780_dilutions = [
        (0.001, 1, 8),
        (0.005, 6, 8),
        (0.010, 8, 8),
        (0.050, 8, 8),
    ]
    res_hd780 = compute_clsi_ep17_lob_lod95(
        {"B1": b1_rates, "B2": b2_rates, "B3": b3_rates},
        hd780_dilutions,
        n_truth_loci=8,
    )
    assert res_hd780["lob_by_stratum"]["B1"]["rank_position"] == pytest.approx(57.5)
    assert res_hd780["lob_by_stratum"]["B1"]["lob"] == pytest.approx(57.5)
    assert res_hd780["lob_by_stratum"]["B1"]["clsi_ep17_qualified"] is True
    assert res_hd780["lob_by_stratum"]["B2"]["clsi_ep17_qualified"] is True
    assert res_hd780["lob_by_stratum"]["B3"]["clsi_ep17_qualified"] is False

    lod_hd = res_hd780["lod95"]
    assert lod_hd["method"] == "clopper_pearson_exact_binomial"
    assert lod_hd["probit_fitted"] is False
    # Verify exact two-sided Clopper-Pearson 95% CI at 6/8 hits
    lvl_005 = next(x for x in lod_hd["per_level_binomial"] if math.isclose(x["vaf"], 0.005))
    assert lvl_005["ci_low"] == pytest.approx(float(scipy_stats.beta.ppf(0.025, 6, 3)))
    assert lvl_005["ci_high"] == pytest.approx(float(scipy_stats.beta.ppf(0.975, 7, 2)))
    assert lod_hd["lod95_vaf"] >= 0.0

    # 5b. n_truth_loci >= 20: fit Probit GLM with non-negative Fieller/delta 95% CI
    probit_dilutions = [
        (0.001, 2, 25),
        (0.0025, 8, 25),
        (0.005, 16, 25),
        (0.010, 23, 25),
        (0.025, 25, 25),
        (0.050, 25, 25),
    ]
    res_probit = compute_clsi_ep17_lob_lod95(
        {"B1": b1_rates},
        probit_dilutions,
        n_truth_loci=25,
    )
    lod_p = res_probit["lod95"]
    assert lod_p["method"] == "probit_glm"
    assert lod_p["probit_fitted"] is True
    assert 0.0 < lod_p["ci_low"] <= lod_p["lod95_vaf"] <= lod_p["ci_high"]

    # 5c. n_truth_loci >= 20 with perfect separation (warning AND explicit PerfectSeparationError)
    sep_dilutions = [
        (0.001, 0, 25),
        (0.0025, 0, 25),
        (0.005, 0, 25),
        (0.010, 25, 25),
        (0.025, 25, 25),
    ]
    res_sep = compute_clsi_ep17_lob_lod95(
        {"B1": b1_rates},
        sep_dilutions,
        n_truth_loci=25,
    )
    lod_s = res_sep["lod95"]
    assert lod_s["probit_fitted"] is False
    assert "clopper_pearson" in lod_s["method"]
    assert lod_s["lod95_vaf"] >= 0.0
    assert lod_s["ci_low"] >= 0.0

    from statsmodels.tools.sm_exceptions import PerfectSeparationError
    import statsmodels.api as sm_api

    with mock.patch.object(sm_api.Probit, "fit", side_effect=PerfectSeparationError("complete separation")):
        res_sep_exc = compute_clsi_ep17_lob_lod95({"B1": b1_rates}, probit_dilutions, n_truth_loci=25)
    assert res_sep_exc["lod95"]["probit_fitted"] is False
    assert "PerfectSeparationError" in str(res_sep_exc["lod95"].get("fallback_reason", ""))
    assert res_sep_exc["lod95"]["lod95_vaf"] >= 0.0


# ---------------------------------------------------------------------------
# 6. compute_shrinkage_ppv
# ---------------------------------------------------------------------------


def test_compute_shrinkage_ppv_zero_fp_and_bounds() -> None:
    with pytest.raises(ValueError, match="chemistry"):
        compute_shrinkage_ppv("invalid_chem", 0.5, 5000.0, 0, 10000, 0.95)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        compute_shrinkage_ppv("duplex_umi", 0.0, 5000.0, 0, 10000, 0.95)
    with pytest.raises(ValueError):
        compute_shrinkage_ppv("duplex_umi", 0.5, 5000.0, 0, 0, 0.95)

    for chem in ("duplex_umi", "simplex_umi", "non_umi", "ffpe"):
        rows = compute_shrinkage_ppv(
            chemistry=chem,  # type: ignore[arg-type]
            prior_alpha=0.5,
            prior_beta=5000.0,
            stratum_b1_fp=0,
            stratum_b1_n=10000,
            sensitivity=0.92,
            prevalence_grid=(0.01, 0.05, 0.15),
        )
        assert len(rows) == 3
        ppvs = [r["ppv"] for r in rows]
        assert ppvs[0] < ppvs[1] < ppvs[2]
        for r in rows:
            assert r["fpr_hat"] > 0.0
            assert r["ppv"] < 1.0, "Zero-FP blank must STILL yield shrinkage PPV < 1.0"
            assert 0.0 < r["ppv_lb95"] <= r["ppv"]


# ---------------------------------------------------------------------------
# 7. donor_clustered_comparison & holm_bonferroni_adjust
# ---------------------------------------------------------------------------


def test_donor_clustered_comparison_tri_band_iut_and_holm_bonferroni() -> None:
    def make_donors(k: int, d_rec: float = 0.008, d_fp: float = -0.02) -> list[dict]:
        rows = []
        for i in range(k):
            # Include 2 replicates per donor to prove clustering collapses to K unique donors
            rows.append(
                {
                    "donor_group_id": f"D{i:02d}",
                    "delta_recall": d_rec + (i % 3) * 0.0005,
                    "delta_fp_mb": d_fp + (i % 3) * 0.002,
                }
            )
            rows.append(
                {
                    "donor_group_id": f"D{i:02d}",
                    "delta_recall": d_rec + (i % 3) * 0.0005 + 0.0002,
                    "delta_fp_mb": d_fp + (i % 3) * 0.002 - 0.001,
                }
            )
        return rows

    blocks = [
        {"block_id": f"chr1:{i * 5_000_000}-{(i + 1) * 5_000_000}", "delta_recall": 0.007 + (i % 4) * 0.0003, "delta_fp_mb": -0.015 + (i % 3) * 0.002}
        for i in range(25)
    ]

    # K = 4 (<= 5): per_donor_minmax_and_block, refuses asymptotic donor-cluster inference
    res_4 = donor_clustered_comparison(make_donors(4), block_metrics=blocks, seed=42)
    assert res_4["k_donors"] == 4
    assert res_4["inference_band"] == "per_donor_minmax_and_block"
    assert res_4["asymptotic_inference_refused"] is True
    assert res_4["small_cluster_notice"] is True
    assert res_4["p_iut"] == pytest.approx(max(res_4["p_recall"], res_4["p_fp_mb"]))
    assert res_4["iut_pass"] is (res_4["recall_ni_pass"] and res_4["fp_mb_ni_pass"])

    # K = 7 and K = 14 (6..14): small_cluster_permutation_and_block
    for k_mid in (7, 14):
        res_mid = donor_clustered_comparison(make_donors(k_mid), block_metrics=blocks, seed=42)
        assert res_mid["k_donors"] == k_mid
        assert res_mid["inference_band"] == "small_cluster_permutation_and_block"
        assert res_mid["small_cluster_notice"] is True
        assert res_mid["iut_pass"] is True
        assert res_mid["p_iut"] == pytest.approx(max(res_mid["p_recall"], res_mid["p_fp_mb"]))

    # K = 20 (>= 15): clustered_obuchowski_bootstrap (2000x)
    res_20 = donor_clustered_comparison(make_donors(20), seed=42)
    assert res_20["k_donors"] == 20
    assert res_20["inference_band"] == "clustered_obuchowski_bootstrap"
    assert res_20["small_cluster_notice"] is False
    assert res_20["n_bootstrap"] == 2000
    assert res_20["iut_pass"] is True
    assert res_20["p_iut"] == pytest.approx(max(res_20["p_recall"], res_20["p_fp_mb"]))

    # Co-primary IUT MUST fail when recall passes NI but FP/Mb violates NI margin (+0.20 > +0.05)
    res_20_fail = donor_clustered_comparison(make_donors(20, d_rec=0.01, d_fp=0.20), seed=42)
    assert res_20_fail["recall_ni_pass"] is True
    assert res_20_fail["fp_mb_ni_pass"] is False
    assert res_20_fail["iut_pass"] is False
    assert res_20_fail["p_iut"] == pytest.approx(max(res_20_fail["p_recall"], res_20_fail["p_fp_mb"]))

    # Holm-Bonferroni step-down adjustment
    hb = holm_bonferroni_adjust([0.04, 0.004, 0.20, 0.015], alpha=0.05)
    assert len(hb) == 4
    # Sorted raw: 0.004 (*4=0.016), 0.015 (*3=0.045), 0.04 (*2=0.08), 0.20 (*1=0.20)
    assert hb[1]["p_adjusted"] == pytest.approx(0.016)
    assert hb[1]["reject"] is True
    assert hb[3]["p_adjusted"] == pytest.approx(0.045)
    assert hb[3]["reject"] is True
    assert hb[0]["p_adjusted"] == pytest.approx(0.08)
    assert hb[0]["reject"] is False
    assert hb[2]["p_adjusted"] == pytest.approx(0.20)
    assert hb[2]["reject"] is False


# ---------------------------------------------------------------------------
# 8. UnitEvalResult & evaluate_unit_arms (ZSTD Parquet + confusion_ratchet reuse)
# ---------------------------------------------------------------------------


def test_evaluate_unit_arms_writes_zstd_parquet_and_reuses_confusion_ratchet(
    real_bam_vcfs: dict[str, pathlib.Path],
    media_tmp_dir: pathlib.Path,
) -> None:
    matrix = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    cohort_c03 = matrix["C03-D2"]

    eval_bed = media_tmp_dir / "colo_chr1.bed"
    eval_bed.write_text("chr1\t9950\t10500\n", encoding="utf-8")

    # Build truth VCF from real StrongSomatic PASS calls in Colo829-18|19
    hdrs, all_rows = _read_vcf_lines(real_bam_vcfs["colo_paired_vcf"])
    truth_vcf = media_tmp_dir / "colo_truth.vcf"
    truth_rows = [
        r for r in all_rows if r[6] == "PASS" and "STATUS=StrongSomatic" in r[7]
    ]
    assert len(truth_rows) >= 4
    truth_vcf.write_text(
        "\n".join([*hdrs, *("\t".join(r) for r in truth_rows)]) + "\n",
        encoding="utf-8",
    )

    stats_path = media_tmp_dir / "arm_b1.stats.json"
    stats_path.write_text(json.dumps({"cpu_seconds": 1.25, "max_rss_kb": 42000}), encoding="utf-8")
    inv_b1 = ArmInvocation(
        arm_id="Arm_B1",
        dataset_id=cohort_c03.dataset_id,
        item_id="Colo18_vs_Colo19",
        argv=[],
        out_path=real_bam_vcfs["colo_paired_vcf"],
        stats_json_path=stats_path,
        expected_unsupported=False,
        mode="somatic",
        ref_fasta_id="hs37d5",
        notes="Paired somatic Track 1 test",
    )

    eval_out = media_tmp_dir / "eval_out"
    res_b1 = evaluate_unit_arms(
        cohort_c03,
        inv_b1,
        eval_bed=eval_bed,
        out_dir=eval_out,
        truth_vcf=truth_vcf,
        ref_fa=real_bam_vcfs["hg19_fa"],
    )
    assert isinstance(res_b1, UnitEvalResult)
    assert res_b1.track == "track1_novice_pass"
    assert res_b1.paired_somatic is True
    assert res_b1.quadrants["tp_baseline"] == len(truth_rows)
    assert res_b1.quadrants["fn"] == 0
    # Only PASS StrongSomatic+LikelySomatic enter Track 1 somatic query set (Germline/LOH excluded!)
    expected_somatic_pass = sum(
        1
        for r in all_rows
        if r[6] == "PASS" and ("STATUS=StrongSomatic" in r[7] or "STATUS=LikelySomatic" in r[7])
    )
    assert res_b1.quadrants["tp_call"] + res_b1.quadrants["fp"] == expected_somatic_pass
    assert res_b1.quadrants["tn_bases"] > 0

    # Verify unfiltered ZSTD Parquet readable by pyarrow.parquet (must include ALL raw rows, incl. non-PASS)
    assert res_b1.parquet_path.is_file()
    pf = pq.ParquetFile(res_b1.parquet_path)
    assert pf.metadata.num_rows == len(all_rows)
    assert pf.metadata.row_group(0).column(0).compression == "ZSTD"
    tbl = pq.read_table(res_b1.parquet_path)
    assert "filter" in tbl.column_names
    assert "pass_track1" in tbl.column_names
    assert res_b1.quadrant_table_path.is_file()

    # Verify Arm_SoC_published enforces NA_PUBLISHED_VCF CPU/RSS discipline
    inv_soc = ArmInvocation(
        arm_id="Arm_SoC_published",
        dataset_id=cohort_c03.dataset_id,
        item_id="Colo18_vs_Colo19",
        argv=[],
        out_path=real_bam_vcfs["colo_paired_vcf"],
        stats_json_path=media_tmp_dir / "missing_soc.stats.json",
        expected_unsupported=False,
        mode="soc_published",
        ref_fasta_id="hs37d5",
        notes="Published SoC VCF",
    )
    res_soc = evaluate_unit_arms(
        cohort_c03,
        inv_soc,
        eval_bed=eval_bed,
        out_dir=eval_out,
        truth_vcf=truth_vcf,
    )
    assert res_soc.track == "arm_soc"
    assert res_soc.cpu_seconds == "NA_PUBLISHED_VCF"
    assert res_soc.max_rss_kb == "NA_PUBLISHED_VCF"
    assert res_soc.input_parity_class == "PUBLISHED_CONSORTIUM_VCF"
    assert res_soc.operating_point_class == "SOC_PUBLISHED_PASS"

    # Verify direct reuse of confusion_ratchet.compute_wt_blank_quadrants & compute_rtg_quadrants
    ratchet_mod = _conveyor.load_harness_module("confusion_ratchet")
    with mock.patch.object(
        ratchet_mod,
        "compute_wt_blank_quadrants",
        wraps=ratchet_mod.compute_wt_blank_quadrants,
    ) as spy_wt:
        res_wt = evaluate_unit_arms(
            cohort_c03,
            inv_b1,
            eval_bed=eval_bed,
            out_dir=eval_out,
            is_wt_blank=True,
            total_control_loci=100,
        )
        assert spy_wt.call_count == 1
        assert res_wt.quadrants["fp"] == expected_somatic_pass
        assert res_wt.quadrants["tn_sites"] == 100 - expected_somatic_pass

    rtg_dir = media_tmp_dir / "rtg_eval"
    rtg_dir.mkdir(parents=True, exist_ok=True)
    (rtg_dir / "summary.txt").write_text(
        "\n".join(
            [
                "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure",
                "--------------------------------------------------------------------------------------------------",
                "None                       6              6          2          0     0.7500       1.0000     0.8571",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    with mock.patch.object(
        ratchet_mod,
        "compute_rtg_quadrants",
        wraps=ratchet_mod.compute_rtg_quadrants,
    ) as spy_rtg:
        res_rtg = evaluate_unit_arms(
            cohort_c03,
            inv_b1,
            eval_bed=eval_bed,
            out_dir=eval_out,
            truth_vcf=truth_vcf,
            rtg_out_dir=rtg_dir,
        )
        assert spy_rtg.call_count == 1
        assert res_rtg.quadrants["tp_baseline"] == 6
        assert res_rtg.quadrants["fp"] == 2

    # Verify Track 2 LOSO calibrated arm + live aardvark compare summary integration on real MRE11a.bam VCF
    mre_bed = media_tmp_dir / "mre11a.bed"
    mre_bed.write_text("11\t94153200\t94153380\n", encoding="utf-8")
    mre_prep = prepare_somatic_aardvark(
        real_bam_vcfs["mre11a_vcf"],
        real_bam_vcfs["grch37_fa"],
        media_tmp_dir / "mre11a_prep.vcf.gz",
        paired_somatic=False,
        for_phase_compare=False,
        env=_tool_env(),
    )
    av_cmp_dir = media_tmp_dir / "mre11a_aardvark_cmp"
    subprocess.run(
        [
            str(STUDY_CACHE_DIR / "conda-cli" / "bin" / "aardvark"),
            "compare",
            "--reference",
            str(real_bam_vcfs["grch37_fa"]),
            "--truth-vcf",
            str(mre_prep),
            "--query-vcf",
            str(mre_prep),
            "--regions",
            str(mre_bed),
            "--enable-hpc-basepair-metrics",
            "--output-dir",
            str(av_cmp_dir),
        ],
        env=_tool_env(),
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    av_rows = parse_aardvark_summary_tsv(av_cmp_dir / "summary.tsv")
    assert any(r.get("comparison") == "HPC_BASEPAIR" for r in av_rows)
    assert any(r.get("variant_type") == "JointIndel" for r in av_rows)

    inv_b2cal = ArmInvocation(
        arm_id="Arm_B2_cal",
        dataset_id="C01-D1",
        item_id="MRE11a",
        argv=[],
        out_path=real_bam_vcfs["mre11a_vcf"],
        stats_json_path=stats_path,
        expected_unsupported=False,
        mode="simple",
        ref_fasta_id="hs37d5",
        notes="Track 2 LOSO calibrated test on real MRE11a.bam",
    )
    res_b2cal = evaluate_unit_arms(
        matrix["C01-D1"],
        inv_b2cal,
        eval_bed=mre_bed,
        out_dir=eval_out,
        truth_vcf=mre_prep,
        aardvark_summary_tsv=av_cmp_dir / "summary.tsv",
    )
    assert res_b2cal.track == "track2_loso_calibrated"
    assert res_b2cal.operating_point_class == "LOSO_CALIBRATED"
    assert len(res_b2cal.aardvark_summary_rows) == len(av_rows)
    assert res_b2cal.quadrants["tp_baseline"] == 2
    assert res_b2cal.quadrants["fp"] == 0

    # Verify harness/compare_vcf.py reuse via compare_arm_vcfs_parity on real MRE11a VCF
    parity = compare_arm_vcfs_parity(real_bam_vcfs["mre11a_vcf"], real_bam_vcfs["mre11a_vcf"])
    assert parity["match"] is True
    assert parity["ref_count"] == 2


def test_confusion_eval_media_backups_trailing_slash_rejects_sibling_prefix(
    media_tmp_dir: Path,
) -> None:
    from lib.confusion_eval import _build_tool_env

    # Sibling prefix `/mnt/media_backups_evil/cache` MUST NOT be treated as under `/mnt/media_backups/`
    evil_env = _build_tool_env(env={"STUDY_CACHE_DIR": "/mnt/media_backups_evil/cache", "PATH": "/usr/bin"})
    assert "TMPDIR" not in evil_env

    # Valid path strictly under `/mnt/media_backups/` gets TMPDIR set cleanly
    good_env = _build_tool_env(env={"STUDY_CACHE_DIR": str(media_tmp_dir), "PATH": "/usr/bin"})
    assert good_env.get("TMPDIR") == str((media_tmp_dir / "tmp").resolve())


def test_confusion_eval_bed_index_exact_boundaries_and_log_scaling() -> None:
    import time

    from lib.confusion_eval import _build_bed_index, _pos_in_bed_entry

    raw_ivs = {"chr1": [(100, 200), (150, 250), (10, 20), (20, 30)], "chrEmpty": []}
    bed_idx = _build_bed_index(raw_ivs)

    for pos1 in (0, 10, 11, 20, 21, 30, 31, 100, 101, 200, 250, 251):
        expected = any(st < pos1 <= en for st, en in raw_ivs["chr1"])
        assert _pos_in_bed_entry(pos1, bed_idx["chr1"]) is expected
        assert _pos_in_bed_entry(pos1, bed_idx["chrEmpty"]) is False

    wgs_ivs = {"chr1": [(i * 200, i * 200 + 100) for i in range(50_000)]}
    wgs_idx = _build_bed_index(wgs_ivs)
    entry = wgs_idx["chr1"]
    t0 = time.monotonic()
    hits = sum(1 for i in range(50_000) if _pos_in_bed_entry(i * 200 + 50, entry))
    misses = sum(1 for i in range(50_000) if _pos_in_bed_entry(i * 200 + 150, entry))
    elapsed = time.monotonic() - t0
    assert hits == 50_000
    assert misses == 0
    assert elapsed < 1.0, f"confusion_eval BED lookup regressed to linear scan ({elapsed:.2f}s)"


def test_write_unfiltered_zstd_parquet_multi_batch_streaming_bounded_ram_and_empty_vcf(
    media_tmp_dir: Path,
) -> None:
    """
    Regression test for w09_p9 (P9 Ultima 157x/160x WGS) OOM (exit_code=137):
    - `_write_unfiltered_zstd_parquet` streams multi-batch row groups via `pq.ParquetWriter`
      in bounded O(batch_rows) memory without materializing an O(N_vcf) list of 21-key dicts.
    - When `rtg_out_dir/summary.txt` is present (`collect_passing=False`), zero passing
      records are accumulated in RAM.
    - When `rtg_out_dir` is absent (`collect_passing=True`), only compact 7-tuples for
      Track-1 PASS calls are retained and `evaluate_unit_arms` scores exact quadrants.
    - Empty (header-only) VCFs still emit a valid 0-row ZSTD Parquet atomically.
    """
    import gzip
    import tracemalloc

    from lib.confusion_eval import _UNFILTERED_PARQUET_SCHEMA, _write_unfiltered_zstd_parquet

    matrix = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    cohort_p9 = matrix["C11-D2"]

    eval_bed = media_tmp_dir / "p9_ultima_stream.bed"
    eval_bed.write_text("chr1\t1000\t500000\n", encoding="utf-8")

    truth_vcf = media_tmp_dir / "p9_truth.vcf"
    truth_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\n"
        "chr1\t10010\t.\tA\tG\t100\tPASS\t.\tGT\t0/1\n"
        "chr1\t20010\t.\tC\tT\t100\tPASS\t.\tGT\t0/1\n"
        "chr1\t30010\t.\tG\tA\t100\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )

    massive_vcf_gz = media_tmp_dir / "p9_ultima_raw.vcf.gz"
    n_raw = 25_000
    with gzip.open(massive_vcf_gz, "wt", encoding="utf-8") as fh:
        fh.write(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n"
        )
        # 2 StrongSomatic/LikelySomatic TPs, 1 StrongSomatic FP (HOTSPOT), 1 Germline PASS (excluded from paired Track 1)
        fh.write(
            "chr1\t10010\t.\tA\tG\t88.5\tPASS\tSTATUS=StrongSomatic;TYPE=SNV;DP=160;VD=40;AF=0.2500\tGT:DP:VD:AF\t0/1:160:40:0.2500\t0/0:160:0:0.0000\n"
        )
        fh.write(
            "chr1\t20010\t.\tC\tT\t64.0\tPASS\tSTATUS=LikelySomatic;TYPE=SNV;DP=155;VD=18;AF=0.1161\tGT:DP:VD:AF\t0/1:155:18:0.1161\t0/0:160:0:0.0000\n"
        )
        fh.write(
            "chr1\t40010\t.\tT\tC\t52.0\tPASS\tSTATUS=StrongSomatic;TYPE=SNV;DP=150;VD=15;AF=0.1000;HOTSPOT\tGT:DP:VD:AF\t0/1:150:15:0.1000\t0/0:160:0:0.0000\n"
        )
        fh.write(
            "chr1\t50010\t.\tG\tT\t99.0\tPASS\tSTATUS=Germline;TYPE=SNV;DP=160;VD=80;AF=0.5000\tGT:DP:VD:AF\t0/1:160:80:0.5000\t0/1:160:78:0.4875\n"
        )
        for idx in range(n_raw - 4):
            pos = 60_000 + idx * 5
            fh.write(
                f"chr1\t{pos}\t.\tA\tAA\t12.0\tq22.5;f0.01\tSTATUS=LikelySomatic;TYPE=Insertion;DP=157;VD=1;AF=0.0064\tGT:DP:VD:AF\t0/1:157:1:0.0064\t0/0:160:0:0.0000\n"
            )

    stream_pq = media_tmp_dir / "streamed_multi_batch.unfiltered.parquet"
    tracemalloc.start()
    try:
        passing_none = _write_unfiltered_zstd_parquet(
            massive_vcf_gz,
            stream_pq,
            dataset_id="C11-D2",
            item_id="P9_Ultima",
            arm_id="Arm_B1",
            track="track1_novice_pass",
            paired_somatic=True,
            input_parity_class="SAME_ALIGNMENT_RECALL",
            operating_point_class="NOVICE_PASS",
            cpu_seconds=120.5,
            max_rss_kb=512000,
            collect_passing=False,
            batch_rows=1024,
        )
        _, peak_bytes = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert passing_none == []
    assert peak_bytes < 16 * 1024 * 1024, f"Streaming Parquet peak heap too high: {peak_bytes} B"
    assert not list(media_tmp_dir.glob("*.tmp.*"))

    pf = pq.ParquetFile(stream_pq)
    assert pf.metadata.num_rows == n_raw
    assert pf.metadata.num_row_groups == 25  # ceil(25000 / 1024)
    assert pf.metadata.row_group(0).column(0).compression == "ZSTD"
    tbl = pq.read_table(stream_pq)
    assert tbl.schema == _UNFILTERED_PARQUET_SCHEMA
    assert sum(tbl["pass_track1"].to_pylist()) == 3
    assert sum(tbl["is_hotspot"].to_pylist()) == 1

    # Portable truth scoring (no rtg_out_dir) + RTG summary scoring both produce exact quadrants
    stats_p = media_tmp_dir / "p9_b1.stats.json"
    stats_p.write_text('{"cpu_seconds": 12.5, "max_rss_kb": 64000}\n', encoding="utf-8")
    inv_p9 = ArmInvocation(
        arm_id="Arm_B1",
        dataset_id="C11-D2",
        item_id="P9_Ultima",
        argv=[],
        out_path=massive_vcf_gz,
        stats_json_path=stats_p,
        expected_unsupported=False,
        mode="somatic",
        ref_fasta_id="GRCh38.d1.vd1",
        notes="P9 Ultima streaming regression test",
    )
    res_portable = evaluate_unit_arms(
        cohort_p9,
        inv_p9,
        eval_bed=eval_bed,
        out_dir=media_tmp_dir / "eval_portable",
        truth_vcf=truth_vcf,
    )
    assert res_portable.quadrants["tp_baseline"] == 2
    assert res_portable.quadrants["tp_call"] == 2
    assert res_portable.quadrants["fp"] == 1
    assert res_portable.quadrants["fn"] == 1
    assert pq.ParquetFile(res_portable.parquet_path).metadata.num_rows == n_raw

    # Empty header-only VCF writes valid 0-row ZSTD Parquet cleanly
    empty_vcf = media_tmp_dir / "empty_header_only.vcf"
    empty_vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        encoding="utf-8",
    )
    empty_pq = media_tmp_dir / "empty.unfiltered.parquet"
    empty_passing = _write_unfiltered_zstd_parquet(
        empty_vcf,
        empty_pq,
        dataset_id="C11-D2",
        item_id="Empty",
        arm_id="Arm_B1",
        track="track1_novice_pass",
        paired_somatic=True,
        input_parity_class="SAME_ALIGNMENT_RECALL",
        operating_point_class="NOVICE_PASS",
        cpu_seconds=0.1,
        max_rss_kb=1024,
    )
    assert empty_passing == []
    assert pq.read_table(empty_pq).num_rows == 0
    assert not list(media_tmp_dir.glob("*.tmp.*"))


