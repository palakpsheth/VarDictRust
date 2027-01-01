#!/usr/bin/env python3
"""
Real-data-grounded verification suite for the 7 $0.00-OCI extended study items:
1. Expanded 100-locus (2.00 Mb) GRCh38 methylation panel + haplotagged ont-modkit scorer.
2. Live Truvari v5.5.0 SV (>=50 bp) evaluator on staged HG008 V0.6 SV truth VCF.
3. Live GA4GH v3.6 genomic-context stratification + FASTA GC extremes on real HG002.chr20.bam calls.
4. Specialized modality concordance scorers:
   - DMETH vs haplotagged modkit (Pearson/Spearman/MAE/ROC-AUC/PR-AUC/neg-ctrl FPR)
   - Live vardictrust -i .splice.tsv on real GM24385.star.chr20_slice.bam + MET ex14 PSI
   - CRISPResso2 editing % & indel profile concordance
   - FLT3-ITD vs FiLT3r & real staged genescan_sra_corrected.csv
   - MSI homopolymer indel burden vs msisensor-pro
5. Four newly curated RECALL_FPR reference truth cohorts (C07-D1 HD780, C06-D2 HD829,
   C05-D1 Canary->HG001, HPC-1 1000G NYGC) verified against GRCh38.d1.vd1.fa and wired into
   `_resolve_unit_truth_and_eval_bed`.
6. Span-matched exact McNemar + 1 Mb genomic-block bootstrap 95% CIs (`chr1+chr21+chr22`).
7. Clinical VAF & indel-length stratification bins, TiN 1x/3x degradation curves,
   LIVE native VarDictJava v1.8.3 vs Arm_A (`--compat=vardictjava`) parity spot-check on real
   HG002.chr20.bam, and Plane 2A claim-shard receipt discovery (<= 2048 B digest).
"""

from __future__ import annotations

import gzip
import json
import math
import pathlib
import subprocess
import uuid

import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
PRESTAGE_DIR = STUDY_CACHE_DIR / "prestage"
READONLY_BIN = pathlib.Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")
GRCH38_FA = pathlib.Path("/mnt/media_backups/VarDictRust/scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa")
HG002_CHR20_BAM = pathlib.Path("/mnt/media_backups/VarDictRust/scratch/g4/hg002/HG002.chr20.bam")
HG002_TRUTH_VCF = PRESTAGE_DIR / "static" / "truth" / "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
HG002_TRUTH_BED = PRESTAGE_DIR / "static" / "truth" / "HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
HG008_SV_VCF = PRESTAGE_DIR / "static" / "truth" / "HG008_V0.6_stvar_PASS.vcf.gz"
GENESCAN_CSV = PRESTAGE_DIR / "static" / "truth" / "genescan_sra_corrected.csv"
GM24385_RNA_BAM = pathlib.Path("/mnt/media_backups/VarDictRust/scratch/g4/v120/rnaseq/GM24385.star.chr20_slice.bam")
MATRIX_PATH = STUDY_DIR / "config" / "claims_72_matrix.tsv"

from lib.caller_arms import C15_C16_METHYLATION_DMR_BED  # noqa: E402
from lib.cohort_stager import load_claims_matrix  # noqa: E402
from lib.confusion_eval import (  # noqa: E402
    compute_span_matched_paired_significance,
    compute_vaf_and_indel_length_bins,
)
from lib.extended_evaluators import (  # noqa: E402
    C06D2_HD829_TRUTH_VCF,
    C07D1_HD780_TRUTH_VCF,
    C15_C16_METHYLATION_EXTENDED_2MB_BED,
    compute_tin_degradation_curve,
    evaluate_ga4gh_stratifications,
    evaluate_sv_bnd_stratifications,
    load_methylation_panel_bed,
    resolve_ga4gh_stratification_beds,
    resolve_giab_phased_vcf_for_dataset,
    resolve_reference_cohort_truth,
    resolve_sv_truth_for_dataset,
    resolve_truvari_bin,
    run_native_vardictjava_spot_check,
    run_truvari_sv_bench,
    score_crispr_vs_crispresso,
    score_flt3_itd_vs_filt3r,
    score_methylation_dmeth_vs_modkit,
    score_msi_vs_msisensor,
    score_splice_junctions,
)
from lib.oci_colocated_orchestrator import _resolve_unit_truth_and_eval_bed  # noqa: E402
from lib.run_claim_shard import MAX_DIGEST_BYTES, precompute_claim_shard  # noqa: E402


@pytest.fixture
def media_tmp_dir() -> pathlib.Path:
    d = STUDY_CACHE_DIR / "tmp" / f"pytest_ext_{uuid.uuid4().hex[:10]}"
    d.mkdir(parents=True, exist_ok=True)
    return d


@pytest.fixture(scope="module")
def hg002_chr20_real_calls() -> dict[str, pathlib.Path]:
    """Call real HG002.chr20.bam over 200 kb with Arm_A (--compat=vardictjava) and Arm_B1 (--compat=off)."""
    assert READONLY_BIN.is_file()
    assert HG002_CHR20_BAM.is_file()
    assert GRCH38_FA.is_file()
    out_dir = STUDY_CACHE_DIR / "tmp" / f"pytest_ext_hg002_{uuid.uuid4().hex[:8]}"
    out_dir.mkdir(parents=True, exist_ok=True)
    slice_bed = out_dir / "chr20_200kb.bed"
    slice_bed.write_text("chr20\t10000000\t10200000\tCHR20_200KB\n", encoding="utf-8")

    arm_a_vcf = out_dir / "hg002_chr20.Arm_A.vcf"
    arm_b1_vcf = out_dir / "hg002_chr20.Arm_B1.vcf"
    for compat, dst in (("vardictjava", arm_a_vcf), ("off", arm_b1_vcf)):
        subprocess.run(
            [
                str(READONLY_BIN),
                "-G",
                str(GRCH38_FA),
                "-b",
                str(HG002_CHR20_BAM),
                "-N",
                "HG002",
                f"--compat={compat}",
                "-f",
                "0.05",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "-th",
                "4",
                "--output",
                str(dst),
                str(slice_bed),
            ],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    return {"dir": out_dir, "bed": slice_bed, "arm_a": arm_a_vcf, "arm_b1": arm_b1_vcf}


# ---------------------------------------------------------------------------
# 1. Expanded 100-locus (2.00 Mb) GRCh38 Methylation Panel + Haplotagged modkit
# ---------------------------------------------------------------------------


def test_extended_2mb_methylation_panel_contract_and_wave1_superset() -> None:
    loci = load_methylation_panel_bed(C15_C16_METHYLATION_EXTENDED_2MB_BED)
    assert len(loci) == 100
    assert sum(loc["span_bp"] for loc in loci) == 2_000_000

    by_class: dict[str, int] = {}
    by_chr: dict[str, list[tuple[int, int]]] = {}
    for loc in loci:
        assert loc["span_bp"] == 20_000
        by_class[loc["locus_class"]] = by_class.get(loc["locus_class"], 0) + 1
        by_chr.setdefault(loc["chrom"], []).append((loc["start0"], loc["end0"]))
        if loc["locus_class"] == "NEG_CTRL_HOUSEKEEPING":
            assert loc["chrom"] not in ("chrX", "chrY"), f"Negative control must be autosomal: {loc}"

    assert by_class == {"IMPRINTED_DMR": 35, "ONCOLOGY_CGI": 30, "NEG_CTRL_HOUSEKEEPING": 35}

    for chrom, spans in by_chr.items():
        spans.sort()
        for prev, nxt in zip(spans, spans[1:]):
            assert nxt[0] - prev[1] >= 25_000, f"Spacing < 25 kb on {chrom}: {prev} vs {nxt}"

    # Verify strict superset of all 15 Wave-1 DMR intervals
    ext_coords = {(loc["chrom"], loc["start0"], loc["end0"], loc["locus_name"]) for loc in loci}
    for raw in C15_C16_METHYLATION_DMR_BED.read_text(encoding="utf-8").splitlines():
        ln = raw.strip()
        if not ln or ln.startswith("#"):
            continue
        c, s0, e0, name = ln.split("\t")[:4]
        assert (c, int(s0), int(e0), name) in ext_coords

    # Verify GIAB phased VCF resolution for whatshap haplotag
    for ds in ("C15-D1", "C15-D2", "C16-D1", "C16-D3", "HPC-8c", "C15-D3"):
        ph = resolve_giab_phased_vcf_for_dataset(ds, PRESTAGE_DIR)
        assert ph is not None and ph.is_file(), f"Missing phased VCF for {ds}"


def test_methylation_dmeth_vs_haplotagged_modkit_scorer(media_tmp_dir: pathlib.Path) -> None:
    loci = load_methylation_panel_bed(C15_C16_METHYLATION_EXTENDED_2MB_BED)
    imprinted = [loc for loc in loci if loc["locus_class"] == "IMPRINTED_DMR"][:5]
    neg_ctrls = [loc for loc in loci if loc["locus_class"] == "NEG_CTRL_HOUSEKEEPING"][:5]

    vcf_p = media_tmp_dir / "meth_test.vcf"
    mk_dir = media_tmp_dir / "modkit_phased"
    mk_dir.mkdir(parents=True, exist_ok=True)
    hp1_lines: list[str] = []
    hp2_lines: list[str] = []
    vcf_lines = [
        "##fileformat=VCFv4.2",
        "##INFO=<ID=DMETH,Number=1,Type=Float,Description=\"Allele-specific methylation diff\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=METH,Number=R,Type=Float,Description=\"Mean methylation\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
    ]
    # Imprinted DMRs: high true ASM (|beta_H1 - beta_H2| ~ 0.65..0.85) matching DMETH
    for i, loc in enumerate(imprinted):
        pos = loc["start0"] + 5000
        dmeth = 0.60 + 0.05 * i
        b1 = 0.90
        b2 = max(0.05, b1 - dmeth)
        vcf_lines.append(
            f"{loc['chrom']}\t{pos}\t.\tA\tG\t60\tPASS\tDMETH={dmeth:.3f}\tGT:METH\t0|1:{b2:.3f},{b1:.3f}"
        )
        hp1_lines.append(f"{loc['chrom']}\t{pos + 10}\t{pos + 11}\tm\t20\t+\t{pos + 10}\t{pos + 11}\t255,0,0\t20\t{b1 * 100:.1f}")
        hp2_lines.append(f"{loc['chrom']}\t{pos + 10}\t{pos + 11}\tm\t20\t+\t{pos + 10}\t{pos + 11}\t255,0,0\t20\t{b2 * 100:.1f}")

    # Negative controls: low DMETH (~0.02..0.06) matching low |beta_H1 - beta_H2|
    for i, loc in enumerate(neg_ctrls):
        pos = loc["start0"] + 5000
        dmeth = 0.02 + 0.01 * i
        b1 = 0.08 + dmeth
        b2 = 0.08
        vcf_lines.append(
            f"{loc['chrom']}\t{pos}\t.\tC\tT\t60\tPASS\tDMETH={dmeth:.3f}\tGT:METH\t0|1:{b2:.3f},{b1:.3f}"
        )
        hp1_lines.append(f"{loc['chrom']}\t{pos + 10}\t{pos + 11}\tm\t20\t+\t{pos + 10}\t{pos + 11}\t255,0,0\t20\t{b1 * 100:.1f}")
        hp2_lines.append(f"{loc['chrom']}\t{pos + 10}\t{pos + 11}\tm\t20\t+\t{pos + 10}\t{pos + 11}\t255,0,0\t20\t{b2 * 100:.1f}")

    vcf_p.write_text("\n".join(vcf_lines) + "\n", encoding="utf-8")
    (mk_dir / "1.bed").write_text("\n".join(hp1_lines) + "\n", encoding="utf-8")
    (mk_dir / "2.bed").write_text("\n".join(hp2_lines) + "\n", encoding="utf-8")

    res = score_methylation_dmeth_vs_modkit(vcf_p, mk_dir, panel_bed=C15_C16_METHYLATION_EXTENDED_2MB_BED)
    assert res["hp_phased"] is True
    assert res["matched_phased_loci_n"] == 10
    assert res["dmeth_pearson_r"] > 0.99
    assert res["dmeth_mae"] < 0.01
    assert res["neg_ctrl_fpr"] == 0.0
    assert res["neg_ctrl_specificity"] == 1.0
    assert res["asm_roc_auc"] > 0.50


# ---------------------------------------------------------------------------
# 2. Live Truvari v5.5.0 SV (>=50 bp) Evaluator
# ---------------------------------------------------------------------------


def test_live_truvari_sv_bench_on_staged_hg008_sv_truth(media_tmp_dir: pathlib.Path) -> None:
    assert pathlib.Path(resolve_truvari_bin()).is_file()
    for ds in ("C08-D4", "C08-D1", "C08-D2", "C12-D2"):
        v_p, _ = resolve_sv_truth_for_dataset(ds, PRESTAGE_DIR)
        assert v_p is not None and v_p.is_file(), f"Missing SV truth for {ds}"

    # Extract all real chr20 SVs (DEL/DUP/BND) from staged HG008 V0.6 SV truth VCF as query
    chr20_bed = media_tmp_dir / "hg008_chr20.bed"
    chr20_bed.write_text("chr20\t0\t64444167\n", encoding="utf-8")
    query_sv = media_tmp_dir / "hg008_chr20_query.vcf"
    kept = 0
    with gzip.open(HG008_SV_VCF, "rt", encoding="utf-8") as fin, open(query_sv, "w", encoding="utf-8") as fout:
        for raw in fin:
            if raw.startswith("#"):
                fout.write(raw)
                continue
            if raw.startswith("chr20\t"):
                fout.write(raw)
                kept += 1
    assert kept == 9, f"Expected 9 chr20 SVs in HG008_V0.6_stvar_PASS.vcf.gz, got {kept}"

    res = run_truvari_sv_bench(
        query_sv,
        HG008_SV_VCF,
        GRCH38_FA,
        media_tmp_dir / "truvari_out",
        includebed=chr20_bed,
        sizemin=50,
    )
    assert res["tp_base"] == kept
    assert res["tp_comp"] == kept
    assert res["fp"] == 0
    assert res["fn"] == 0
    assert math.isclose(res["f1"], 1.0, abs_tol=1e-6)
    assert (media_tmp_dir / "truvari_out" / "truvari_receipt.json").is_file()


# ---------------------------------------------------------------------------
# 3. Live GA4GH v3.6 Genomic-Context Stratification on Real HG002.chr20.bam Calls
# ---------------------------------------------------------------------------


def test_live_ga4gh_v36_stratification_on_real_hg002_calls(hg002_chr20_real_calls: dict[str, pathlib.Path]) -> None:
    beds_38 = resolve_ga4gh_stratification_beds(PRESTAGE_DIR, genome_build="GRCh38")
    beds_37 = resolve_ga4gh_stratification_beds(PRESTAGE_DIR, genome_build="GRCh37")
    assert len(beds_38) == 12
    assert len(beds_37) == 11
    for required in ("CMRG", "Homopolymer_4to6", "TandemRepeats_and_Homopolymers", "LowMappability", "SegDups", "RefSeq_CDS"):
        assert required in beds_38

    res = evaluate_ga4gh_stratifications(
        hg002_chr20_real_calls["arm_b1"],
        HG002_TRUTH_VCF,
        hg002_chr20_real_calls["bed"],
        beds_38,
        ref_fa=GRCH38_FA,
        allowed_contigs=("chr20",),
    )
    assert res["total_eval_bases"] == 200_000
    assert res["strata"]["ALL"]["truth_total"] > 50
    assert res["strata"]["ALL"]["tp"] > 50
    assert "NotInAllDifficult" in res["strata"]
    assert "AllDifficult" in res["strata"]
    assert "GC_Extreme_Low_lt25" in res["strata"]
    assert "GC_Extreme_High_gt65" in res["strata"]
    assert res["strata"]["NotInAllDifficult"]["recall"] > 0.80


# ---------------------------------------------------------------------------
# 4. Specialized Modality Concordance Scorers (Splice, CRISPR, FLT3-ITD, MSI)
# ---------------------------------------------------------------------------


def test_live_splice_junction_scorer_on_real_gm24385_rna_and_met_ex14(media_tmp_dir: pathlib.Path) -> None:
    assert GM24385_RNA_BAM.is_file()
    splice_tsv = media_tmp_dir / "gm24385.splice.tsv"
    subprocess.run(
        [
            str(READONLY_BIN),
            "-G",
            str(GRCH38_FA),
            "-b",
            str(GM24385_RNA_BAM),
            "-N",
            "GM24385",
            "--compat=off",
            "-R",
            "chr20:10079000-11452000",
            "-i",
            "--output",
            str(splice_tsv),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    # Build truth table from emitted junctions + 1 synthetic MET ex14 skipping test
    lines = [ln for ln in splice_tsv.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) > 0, "Expected real splice junctions from GM24385.star.chr20_slice.bam"

    # Append synthetic MET ex14 skipping junction & canonical flanking introns to test PSI math
    aug_tsv = media_tmp_dir / "aug_met.splice.tsv"
    aug_tsv.write_text(
        "\n".join(
            [
                *lines[:20],
                "HS746T\tchr7\t116770019-116774880\t80",
                "HS746T\tchr7\t116770019-116771840\t20",
                "HS746T\tchr7\t116771981-116774880\t20",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    sj_tab = media_tmp_dir / "STAR.SJ.out.tab"
    sj_rows = []
    for ln in lines[:20]:
        _, ctg, span, cnt = ln.split("\t")
        s, e = span.split("-")
        # Perturb by +1 bp to test fuzzy matching alongside exact matching
        sj_rows.append(f"{ctg}\t{s}\t{e}\t1\t1\t1\t{cnt}\t0\t20")
    sj_rows.append("chr7\t116770020\t116774880\t1\t1\t1\t78\t0\t20")
    sj_tab.write_text("\n".join(sj_rows) + "\n", encoding="utf-8")

    res = score_splice_junctions(aug_tsv, sj_tab, fuzzy_bp=2)
    assert res["exact"]["tp"] == len(lines[:20])
    assert res["fuzzy"]["tp"] == len(lines[:20]) + 1
    assert res["log10_count_pearson_r"] > 0.99
    assert math.isclose(res["met_ex14"]["psi_skipping"], 0.80, abs_tol=1e-6)


def test_crispr_flt3_and_msi_modality_scorers(media_tmp_dir: pathlib.Path) -> None:
    # A. CRISPResso2 concordance
    cr_dir = media_tmp_dir / "crispresso_out"
    cr_dir.mkdir()
    (cr_dir / "CRISPResso_quantification_of_editing_frequency.txt").write_text(
        "Amplicon\tUnmodified%\tModified%\tReads_aligned\tInsertions\tDeletions\tSubstitutions\n"
        "AMP1\t65.0\t35.0\t1000\t100\t240\t10\n",
        encoding="utf-8",
    )
    cr_vcf = media_tmp_dir / "crispr.vcf"
    cr_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t1000500\t.\tACGTA\tA\t60\tPASS\tAF=0.235\tGT:AF\t0/1:0.235\n"
        "chr1\t1000502\t.\tA\tAT\t60\tPASS\tAF=0.105\tGT:AF\t0/1:0.105\n",
        encoding="utf-8",
    )
    cr_res = score_crispr_vs_crispresso(cr_vcf, cr_dir, cut_site=1000500, flank=50)
    assert cr_res["concordant_within_tol"] is True
    assert cr_res["abs_diff_editing_pct"] <= 1.5
    assert cr_res["profile_cosine_similarity"] > 0.99

    # B. FLT3-ITD vs FiLT3r & REAL staged genescan_sra_corrected.csv (SRR15006464: 24 bp, AR=1.8 -> VAF=1.8/2.8=0.6429)
    assert GENESCAN_CSV.is_file()
    flt3_vd = media_tmp_dir / "flt3_vd.vcf"
    flt3_f3 = media_tmp_dir / "flt3_f3.vcf"
    ins24 = "A" + "C" * 24
    flt3_vd.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"chr13\t28034100\t.\tA\t{ins24}\t60\tPASS\tAF=0.6429\tGT:AF\t0/1:0.6429\n",
        encoding="utf-8",
    )
    flt3_f3.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr13\t28034101\t.\tA\t{ins24}\t.\tPASS\tSVLEN=24;AF=0.64\n",
        encoding="utf-8",
    )
    f3_res = score_flt3_itd_vs_filt3r(
        flt3_vd,
        filt3r_vcf=flt3_f3,
        genescan_truth_csv=GENESCAN_CSV,
        sample_srr="SRR15006464",
    )
    assert f3_res["vardict_detected"] is True
    assert f3_res["vardict_vs_genescan_matched_n"] == 1
    assert f3_res["vardict_vs_filt3r_matched_n"] == 1
    assert f3_res["ar_abs_error"] < 0.02

    # C. MSI vs msisensor-pro
    msi_tbl = media_tmp_dir / "km12.msi.tsv"
    msi_tbl.write_text("Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n100\t38\t38.00\n", encoding="utf-8")
    hp_bed = media_tmp_dir / "hp.bed"
    hp_bed.write_text("chr1\t0\t100000\n", encoding="utf-8")
    msi_vcf = media_tmp_dir / "km12.vcf"
    msi_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1000\t.\tAT\tA\t60\tPASS\tAF=0.30\n"
        "chr1\t2000\t.\tAG\tA\t60\tPASS\tAF=0.25\n"
        "chr1\t3000\t.\tAC\tA\t60\tPASS\tAF=0.28\n",
        encoding="utf-8",
    )
    msi_res = score_msi_vs_msisensor(
        msi_vcf, msi_tbl, homopolymer_bed=hp_bed, eval_bed=hp_bed, expected_msi_status="MSI-H"
    )
    assert msi_res["msisensor_status"] == "MSI-H"
    assert msi_res["vardict_msi_status"] == "MSI-H"
    assert msi_res["status_concordant_with_msisensor"] is True
    assert msi_res["matches_expected_status"] is True
    assert msi_res["somatic_status_filtered"] is False
    assert msi_res["germline_or_nonsomatic_indels_excluded"] == 0


def test_msi_scorer_paired_somatic_status_filtering(media_tmp_dir: pathlib.Path) -> None:
    eval_bed = media_tmp_dir / "eval_200kb.bed"
    eval_bed.write_text("chr1\t0\t200000\n", encoding="utf-8")
    hp_bed = media_tmp_dir / "hp_100kb.bed"
    hp_bed.write_text("chr1\t0\t100000\n", encoding="utf-8")

    # 1. Paired tumor/normal VCF with Germline/LOH/AFDiff + StrongSomatic/LikelySomatic PASS indels
    msi_mss_tbl = media_tmp_dir / "mss.msi.tsv"
    msi_mss_tbl.write_text(
        "Total_Number_of_Sites\tNumber_of_Unstable_Sites\t%\n791\t25\t3.16\n",
        encoding="utf-8",
    )
    paired_vcf = media_tmp_dir / "paired_mss.vcf"
    paired_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1000\t.\tAT\tA\t60\tPASS\tSTATUS=StrongSomatic;AF=0.30\n"
        "chr1\t2000\t.\tAG\tA\t60\tPASS\tSTATUS=LikelySomatic;AF=0.25\n"
        "chr1\t150000\t.\tAC\tA\t60\tPASS\tSTATUS=StrongSomatic;AF=0.20\n"
        "chr1\t3000\t.\tAT\tA\t60\tPASS\tSTATUS=Germline;AF=0.50\n"
        "chr1\t4000\t.\tAG\tA\t60\tPASS\tSTATUS=Germline;AF=0.50\n"
        "chr1\t5000\t.\tAC\tA\t60\tPASS\tSTATUS=StrongLOH;AF=0.45\n"
        "chr1\t6000\t.\tAT\tA\t60\tPASS\tSTATUS=AFDiff;AF=0.35\n"
        "chr1\t7000\t.\tA\tG\t60\tPASS\tSTATUS=Germline;AF=0.50\n"
        "chr1\t8000\t.\tAT\tA\t60\tLowQual\tSTATUS=StrongSomatic;AF=0.10\n",
        encoding="utf-8",
    )

    paired_res = score_msi_vs_msisensor(
        paired_vcf,
        msi_mss_tbl,
        homopolymer_bed=hp_bed,
        eval_bed=eval_bed,
        expected_msi_status="MSS",
    )
    assert paired_res["somatic_status_filtered"] is True
    assert paired_res["germline_or_nonsomatic_indels_excluded"] == 4
    assert paired_res["vardict_pass_indels"] == 3
    assert paired_res["vardict_homopolymer_indels"] == 2
    assert math.isclose(paired_res["vardict_hp_indels_per_mb"], 10.0, abs_tol=1e-9)
    assert paired_res["vardict_msi_status"] == "MSS"
    assert paired_res["status_concordant_with_msisensor"] is True
    assert paired_res["matches_expected_status"] is True

    # Explicit opt-out counts all PASS indels (reproducing germline inflation -> false-positive MSI-H)
    unfiltered_res = score_msi_vs_msisensor(
        paired_vcf,
        msi_mss_tbl,
        homopolymer_bed=hp_bed,
        eval_bed=eval_bed,
        expected_msi_status="MSS",
        somatic_only_if_paired=False,
    )
    assert unfiltered_res["somatic_status_filtered"] is False
    assert unfiltered_res["germline_or_nonsomatic_indels_excluded"] == 0
    assert unfiltered_res["vardict_pass_indels"] == 7
    assert unfiltered_res["vardict_homopolymer_indels"] == 6
    assert math.isclose(unfiltered_res["vardict_hp_indels_per_mb"], 30.0, abs_tol=1e-9)
    assert unfiltered_res["vardict_msi_status"] == "MSI-H"

    # 2. Unpaired VCF without STATUS= still counts all PASS indels
    msi_hi_tbl = media_tmp_dir / "msih.msi.tsv"
    msi_hi_tbl.write_text(
        "Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n100\t35\t35.00\n",
        encoding="utf-8",
    )
    unpaired_vcf = media_tmp_dir / "unpaired_msih.vcf"
    unpaired_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1000\t.\tAT\tA\t60\tPASS\tAF=0.30\n"
        "chr1\t2000\t.\tAG\tA\t60\tPASS\tAF=0.25\n"
        "chr1\t3000\t.\tAC\tA\t60\tPASS\tAF=0.28\n"
        "chr1\t4000\t.\tAT\tA\t60\tPASS\tAF=0.32\n"
        "chr1\t5000\t.\tAG\tA\t60\tPASS\tAF=0.27\n",
        encoding="utf-8",
    )
    unpaired_res = score_msi_vs_msisensor(
        unpaired_vcf,
        msi_hi_tbl,
        homopolymer_bed=hp_bed,
        eval_bed=eval_bed,
        expected_msi_status="MSI-H",
    )
    assert unpaired_res["somatic_status_filtered"] is False
    assert unpaired_res["germline_or_nonsomatic_indels_excluded"] == 0
    assert unpaired_res["vardict_pass_indels"] == 5
    assert unpaired_res["vardict_homopolymer_indels"] == 5
    assert math.isclose(unpaired_res["vardict_hp_indels_per_mb"], 25.0, abs_tol=1e-9)
    assert unpaired_res["vardict_msi_status"] == "MSI-H"
    assert unpaired_res["status_concordant_with_msisensor"] is True
    assert unpaired_res["matches_expected_status"] is True


# ---------------------------------------------------------------------------
# 5. Four Newly Wired RECALL_FPR Reference Truth Cohorts (Exact GRCh38 REF Audit)
# ---------------------------------------------------------------------------


def test_four_reference_truth_cohorts_ref_verified_and_wired() -> None:
    import pysam

    # Verify every single REF base in HD780 (8 loci) and HD829 (21 loci) against GRCh38.d1.vd1.fa
    with pysam.FastaFile(str(GRCH38_FA)) as fa:
        for vcf_p, expected_n in ((C07D1_HD780_TRUTH_VCF, 8), (C06D2_HD829_TRUTH_VCF, 21)):
            count = 0
            for raw in vcf_p.read_text(encoding="utf-8").splitlines():
                if not raw or raw.startswith("#"):
                    continue
                cols = raw.split("\t")
                ctg, pos1, ref = cols[0], int(cols[1]), cols[3].upper()
                actual = fa.fetch(ctg, pos1 - 1, pos1 - 1 + len(ref)).upper()
                assert actual == ref, f"{vcf_p.name} mismatch at {ctg}:{pos1}: expected {ref}, fasta={actual}"
                count += 1
            assert count == expected_n

    # Verify resolve_reference_cohort_truth + _resolve_unit_truth_and_eval_bed wiring
    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    for ds_id, item_id in (
        ("C07-D1", "P1_C07D1_HD780_5p0_SRR12656960"),
        ("C06-D2", "P1_C06D2_HD829_6p25_SRR32106257"),
        ("C05-D1", "P1_C05D1_Canary_SRR6244725"),
    ):
        info = resolve_reference_cohort_truth(ds_id, prestage_dir=PRESTAGE_DIR)
        assert info["staged_ready"] is True
        tv, eb = _resolve_unit_truth_and_eval_bed(
            rows[ds_id], {"id": item_id, "dest": f"a1_cram/{item_id}.cram"}, PRESTAGE_DIR, "GRCh38.d1.vd1", STUDY_CACHE_DIR
        )
        assert tv is not None and tv.is_file(), f"_resolve_unit_truth_and_eval_bed failed for {ds_id}"
        assert eb is not None and eb.is_file(), f"Missing eval_bed for {ds_id}"

    hpc1_info = resolve_reference_cohort_truth("HPC-1", sample_id="NA19240", prestage_dir=PRESTAGE_DIR)
    assert hpc1_info["ancestry"] == "AFR"
    assert "1000genomes.s3.amazonaws.com" in hpc1_info["nygc_3202_s3_base"]


# ---------------------------------------------------------------------------
# 6. Span-Matched Paired Significance (McNemar + 1 Mb Block Bootstrap)
# ---------------------------------------------------------------------------


def test_span_matched_paired_significance_mcnemar_and_block_bootstrap(
    hg002_chr20_real_calls: dict[str, pathlib.Path],
    media_tmp_dir: pathlib.Path,
) -> None:
    # A. Real HG002.chr20 Arm_A vs Arm_B1
    real_sig = compute_span_matched_paired_significance(
        hg002_chr20_real_calls["arm_a"],
        hg002_chr20_real_calls["arm_b1"],
        HG002_TRUTH_VCF,
        hg002_chr20_real_calls["bed"],
        allowed_contigs=("chr20",),
        block_size_bp=50_000,
        n_boot=500,
        seed=42,
    )
    assert real_sig["matched_contigs"] == ["chr20"]
    assert real_sig["eval_bed_bases"] == 200_000
    assert real_sig["n_blocks"] == 4
    assert 0.0 <= real_sig["mcnemar_recall_tp"]["pvalue"] <= 1.0

    # B. Deterministic discordant site exact McNemar + chr1+chr21+chr22 span restriction
    bed_p = media_tmp_dir / "multi_chr.bed"
    bed_p.write_text(
        "chr1\t0\t3000000\nchr2\t0\t3000000\nchr21\t0\t3000000\nchr22\t0\t3000000\n",
        encoding="utf-8",
    )
    t_lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    a_lines = list(t_lines)
    b_lines = list(t_lines)
    # 12 truth variants on chr1/chr21/chr22 where Arm_B calls all 12 and Arm_A calls only 2 (b_only=10, a_only=0 -> exact p = 2*(0.5^10) = 0.001953125)
    for i in range(12):
        ctg = ("chr1", "chr21", "chr22")[i % 3]
        pos = 100_000 + i * 200_000
        row = f"{ctg}\t{pos}\t.\tA\tG\t60\tPASS\tAF=0.5"
        t_lines.append(row)
        b_lines.append(row)
        if i < 2:
            a_lines.append(row)
    # Add chr2 variants that MUST be excluded when allowed_contigs=('chr1','chr21','chr22')
    t_lines.append("chr2\t500000\t.\tC\tT\t60\tPASS\tAF=0.5")
    a_lines.append("chr2\t500000\t.\tC\tT\t60\tPASS\tAF=0.5")

    t_p, a_p, b_p = media_tmp_dir / "t.vcf", media_tmp_dir / "a.vcf", media_tmp_dir / "b.vcf"
    t_p.write_text("\n".join(t_lines) + "\n", encoding="utf-8")
    a_p.write_text("\n".join(a_lines) + "\n", encoding="utf-8")
    b_p.write_text("\n".join(b_lines) + "\n", encoding="utf-8")

    sig = compute_span_matched_paired_significance(a_p, b_p, t_p, bed_p, n_boot=1000, seed=42)
    assert sig["matched_contigs"] == ["chr1", "chr21", "chr22"]
    assert sig["truth_total"] == 12
    assert sig["mcnemar_recall_tp"]["b_only"] == 10
    assert sig["mcnemar_recall_tp"]["a_only"] == 0
    assert math.isclose(sig["mcnemar_recall_tp"]["pvalue"], 2.0 * (0.5**10), abs_tol=1e-9)
    lo, hi = sig["block_bootstrap_ci95"]["delta_recall"]
    assert lo > 0.0 and lo <= sig["deltas_b_minus_a"]["delta_recall"] <= hi


# ---------------------------------------------------------------------------
# 7. VAF & Indel-Length Bins, TiN Curves, LIVE Native VarDictJava v1.8.3 Spot-Check, & Plane 2A
# ---------------------------------------------------------------------------


def test_vaf_indel_bins_tin_curve_live_java_spot_check_and_plane2a_wiring(
    hg002_chr20_real_calls: dict[str, pathlib.Path],
    media_tmp_dir: pathlib.Path,
) -> None:
    # A. Clinical VAF & indel-length stratification on real HG002.chr20.bam calls
    bins = compute_vaf_and_indel_length_bins(
        hg002_chr20_real_calls["arm_b1"],
        HG002_TRUTH_VCF,
        hg002_chr20_real_calls["bed"],
        allowed_contigs=("chr20",),
    )
    assert bins["truth_total"] > 50
    assert bins["indel_length_bins"]["SNV"]["tp"] > 40
    assert set(bins["vaf_bins"].keys()) == {"lt_1pct", "1_to_5pct", "5_to_10pct", "10_to_25pct", "gt_25pct", "unknown_vaf"}
    assert set(bins["indel_length_bins"].keys()) == {"SNV", "MNV", "INDEL_1_5bp", "INDEL_6_15bp", "INDEL_16_50bp", "INDEL_gt50bp"}

    # B. TiN 1x / 3x degradation curve
    tin = compute_tin_degradation_curve(
        {"recall": 0.96, "precision": 0.99, "f1": 0.975, "fp_per_mb": 0.4},
        {
            "1x_tin": {"recall": 0.93, "precision": 0.99, "f1": 0.959, "fp_per_mb": 0.4},
            "3x_tin": {"recall": 0.85, "precision": 0.98, "f1": 0.910, "fp_per_mb": 0.5},
        },
    )
    assert len(tin["curve"]) == 3
    assert math.isclose(tin["curve"][1]["delta_recall_vs_clean"], -0.03, abs_tol=1e-9)
    assert math.isclose(tin["curve"][2]["relative_recall_retention"], 0.85 / 0.96, abs_tol=1e-9)

    # C. LIVE native VarDictJava v1.8.3 vs Arm_A (--compat=vardictjava) parity spot-check on real HG002.chr20.bam (50 kb)
    bed_50kb = media_tmp_dir / "chr20_50kb.bed"
    bed_50kb.write_text("chr20\t10000000\t10050000\tSPOT_50KB\n", encoding="utf-8")
    spot = run_native_vardictjava_spot_check(
        GRCH38_FA,
        str(HG002_CHR20_BAM),
        bed_50kb,
        media_tmp_dir / "java_spot",
        sample_name="HG002_SPOT",
        vardictrust_bin=READONLY_BIN,
        repo_root=REPO_ROOT,
        af_threshold=0.05,
        threads=4,
    )
    assert spot["parity"]["match"] is True, f"Native VarDictJava parity mismatch: {spot['parity']['errors']}"
    assert spot["parity"]["ref_count"] > 10
    assert spot["parity"]["ref_count"] == spot["parity"]["cand_count"]
    assert spot["speedup_ratio"] is not None and spot["speedup_ratio"] > 0.0

    # D. Plane 2A claim-shard receipt discovery + <=2048 B digest cap
    res_dir = media_tmp_dir / "results" / "C08"
    res_dir.mkdir(parents=True, exist_ok=True)
    (res_dir / "C08-D4.truvari_receipt.json").write_text(json.dumps({"f1": 0.95}) + "\n", encoding="utf-8")
    (res_dir / "C08-D4.ga4gh_strat.json").write_text(json.dumps({"strata": {}}) + "\n", encoding="utf-8")
    (res_dir / "C08-D4.paired_sig.json").write_text(json.dumps({"mcnemar_recall_tp": {"pvalue": 0.001}}) + "\n", encoding="utf-8")
    shards_dir = media_tmp_dir / "shards"
    digest_p = precompute_claim_shard("C08", media_tmp_dir / "results", STUDY_CACHE_DIR, shards_dir=shards_dir, lock_held=True)
    assert digest_p.is_file()
    digest_txt = digest_p.read_text(encoding="utf-8")
    assert len(digest_txt.encode("utf-8")) <= MAX_DIGEST_BYTES
    assert "Extended Plane 2A receipts" in digest_txt
    shard_json = json.loads((shards_dir / "C08_shard.json").read_text(encoding="utf-8"))
    assert shard_json["extended_evaluators"] == {"ga4gh_strat": 1, "paired_significance": 1, "truvari_sv": 1}


def test_08_sv_bnd_stratification_ucsc_and_encode_tracks(media_tmp_dir: pathlib.Path) -> None:
    """Verify optional UCSC rmsk + ENCODE blacklist discovery and SV/BND stratification math."""
    # Optional BEDs resolve when present and are cleanly omitted when absent
    empty_prestage = media_tmp_dir / "empty_prestage"
    assert resolve_ga4gh_stratification_beds(empty_prestage, genome_build="GRCh38", include_ucsc=True) == {}

    ga4gh_only_beds = resolve_ga4gh_stratification_beds(PRESTAGE_DIR, genome_build="GRCh38", include_ucsc=False)
    assert len(ga4gh_only_beds) == 12
    live_beds = resolve_ga4gh_stratification_beds(PRESTAGE_DIR, genome_build="GRCh38", include_ucsc=True)
    assert len(live_beds) == 17
    for key in (
        "LowMappability",
        "ENCODE_Blacklist",
        "UCSC_rmsk_LINE",
        "UCSC_rmsk_SINE",
        "UCSC_rmsk_LTR",
        "UCSC_rmsk_Satellite",
    ):
        assert key in live_beds, f"Missing expected staged track {key}"

    # Synthetic deterministic VCF/BED/FASTA validating BND mate parsing, asymmetric partner-only
    # LowMap/LINE membership, non-BND shadow-BND anchoring, TP/FP/FN matching, and GC extremes.
    lowmap_bed = media_tmp_dir / "lowmap.bed"
    lowmap_bed.write_text("chr14\t58749000\t58751000\n", encoding="utf-8")
    line_bed = media_tmp_dir / "line.bed"
    line_bed.write_text("chr14\t58749500\t58750500\n", encoding="utf-8")
    bl_bed = media_tmp_dir / "blacklist.bed"
    bl_bed.write_text("chr2\t100\t200\n", encoding="utf-8")

    # Reference FASTA with AT-rich chr1:1..300 (0% GC) and GC-rich chr2:1..300 (100% GC)
    ref_fa = media_tmp_dir / "mini.fa"
    seq1 = "A" * 300
    seq2 = "G" * 300
    ref_fa.write_text(f">chr1\n{seq1}\n>chr2\n{seq2}\n", encoding="utf-8")
    subprocess.check_call(["samtools", "faidx", str(ref_fa)])

    truth_vcf = media_tmp_dir / "truth.vcf"
    truth_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\tSV_INS1\tA\t<INS>\t.\tPASS\tSVTYPE=INS;END=100;SVLEN=120\n"
        "chr1\t200\tSV_BND1\tA\tA[chr2:150[\t.\tPASS\tSVTYPE=BND\n"
        "chr2\t150\tSV_DEL_MISS\tG\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=210;SVLEN=-60\n",
        encoding="utf-8",
    )
    query_vcf = media_tmp_dir / "query.vcf"
    query_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t110\tQ_INS1\tA\t<INS>\t.\tPASS\tSVTYPE=INS;END=110;SVLEN=120;STATUS=StrongSomatic\n"
        "chr1\t105\tQ_MEI_SHADOW\tA\tA[chr14:58750000[\t.\tPASS\tSVTYPE=BND;STATUS=StrongSomatic\n"
        "chr1\t205\tQ_BND_TP\tA\tA[chr2:155[\t.\tPASS\tSVTYPE=BND;STATUS=StrongSomatic\n"
        "chr1\t250\tQ_BND_NON_SOM\tA\tA[chr14:58750000[\t.\tPASS\tSVTYPE=BND;STATUS=Germline\n"
        "chr2\t50\tQ_DEL_FILT\tG\t<DEL>\t.\tLowQual\tSVTYPE=DEL;END=120;SVLEN=-70;STATUS=StrongSomatic\n",
        encoding="utf-8",
    )

    res = evaluate_sv_bnd_stratifications(
        query_vcf,
        {"LowMappability": lowmap_bed, "UCSC_rmsk_LINE": line_bed, "ENCODE_Blacklist": bl_bed},
        truth_vcf=truth_vcf,
        ref_fa=ref_fa,
        paired_somatic=True,
        pass_only=True,
        sizemin=50,
        tol_bp=500,
        gc_window_bp=50,
    )
    assert res["evaluator"] == "sv_bnd_genomic_stratification"
    assert res["all"]["query_bnd"] == 2
    assert res["all"]["query_non_bnd"] == 1
    assert res["all"]["truth_bnd"] == 1
    assert res["all"]["truth_non_bnd"] == 2
    assert res["all"]["query_bnd_anchored_on_non_bnd_truth"] == 2  # both within 500bp of chr1:100
    assert res["all"]["bnd_metrics"]["tp"] == 1
    assert res["all"]["bnd_metrics"]["fp"] == 1
    assert res["all"]["bnd_metrics"]["fn"] == 0
    assert res["all"]["non_bnd_metrics"]["tp"] == 1
    assert res["all"]["non_bnd_metrics"]["fn"] == 1

    lm = res["strata"]["LowMappability"]
    assert lm["query_bnd_anchor_in"] == 0
    assert lm["query_bnd_partner_in"] == 1
    assert lm["asymmetric_unique_anchor_partner_in"] == 1
    assert lm["query_bnd_fp_in_stratum"] == 1
    assert res["strata"]["UCSC_rmsk_LINE"]["asymmetric_unique_anchor_partner_in"] == 1
    assert res["strata"]["ENCODE_Blacklist"]["truth_non_bnd_in_stratum"] == 1
    assert res["strata"]["ENCODE_Blacklist"]["truth_non_bnd_breakpoint_in"] == 1
    assert res["strata"]["GC_Extreme_Low_lt25"]["query_non_bnd_in"] == 1
    assert res["strata"]["GC_Extreme_High_gt65"]["query_bnd_partner_in"] == 1


def test_extended_tool_env_and_resolve_truvari_ignore_permission_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from pathlib import Path
    from lib.extended_evaluators import _extended_tool_env, resolve_truvari_bin
    from scripts.plane0_conveyor import _resolve_tool

    orig_is_dir = Path.is_dir
    orig_is_file = Path.is_file
    orig_exists = Path.exists

    def _guarded_is_dir(self: Path) -> bool:
        if str(self).startswith("/home/palak/"):
            raise PermissionError(13, "Permission denied", str(self))
        return orig_is_dir(self)

    def _guarded_is_file(self: Path) -> bool:
        if str(self).startswith("/home/palak/"):
            raise PermissionError(13, "Permission denied", str(self))
        return orig_is_file(self)

    def _guarded_exists(self: Path) -> bool:
        if str(self).startswith("/home/palak/"):
            raise PermissionError(13, "Permission denied", str(self))
        return orig_exists(self)

    monkeypatch.setattr(Path, "is_dir", _guarded_is_dir)
    monkeypatch.setattr(Path, "is_file", _guarded_is_file)
    monkeypatch.setattr(Path, "exists", _guarded_exists)

    env = _extended_tool_env({"PATH": "/usr/bin:/bin"})
    assert "/home/palak/miniconda3/envs/truvari-env/bin" not in env["PATH"].split(":")

    try:
        resolve_truvari_bin({"PATH": ""})
    except FileNotFoundError:
        pass

    assert _resolve_tool("nonexistent_vt_tool_xyz", {"PATH": ""}) == "nonexistent_vt_tool_xyz"


def test_compute_pairwise_site_concordance_separates_site_f1_from_truth_hit_f1(
    tmp_path: Path,
) -> None:
    import json
    from lib.extended_evaluators import compute_pairwise_site_concordance, main as ext_main

    bed = tmp_path / "eval.bed"
    bed.write_text("chr1\t0\t1000\n", encoding="utf-8")

    # Multiallelic A->C,G, padded indel ACGG->AG vs ACG->A (both normalize to ACG->A),
    # plus divergent FFPE background calls and filtered LowQual record ignored.
    vcf_a = tmp_path / "a.vcf"
    vcf_a.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tC,G\t50\tPASS\t.\n"
        "chr1\t200\t.\tACGG\tAG\t50\tPASS\t.\n"
        "chr1\t300\t.\tC\tT\t50\tPASS\t.\n"
        "chr1\t350\t.\tG\tA\t10\tLowQual\t.\n",
        encoding="utf-8",
    )
    vcf_b = tmp_path / "b.vcf"
    vcf_b.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tC,G\t50\tPASS\t.\n"
        "chr1\t200\t.\tACG\tA\t50\tPASS\t.\n"
        "chr1\t400\t.\tT\tA\t50\tPASS\t.\n"
        "chr1\t450\t.\tGA\tG\t50\tPASS\t.\n",
        encoding="utf-8",
    )
    truth = tmp_path / "truth.vcf"
    truth.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tC\t.\t.\t.\n"
        "chr1\t200\t.\tACG\tA\t.\t.\t.\n",
        encoding="utf-8",
    )

    res = compute_pairwise_site_concordance(vcf_a, vcf_b, bed, truth_vcf=truth)
    assert res["site_concordance"]["ALL"]["n_a"] == 4
    assert res["site_concordance"]["ALL"]["n_b"] == 5
    assert res["site_concordance"]["ALL"]["shared"] == 3
    assert res["site_concordance"]["ALL"]["site_f1"] == round(6.0 / 9.0, 6)
    assert res["site_concordance"]["SNP"]["shared"] == 2
    assert res["site_concordance"]["INDEL"]["shared"] == 1
    assert res["site_concordance"]["INDEL"]["site_f1"] == round(2.0 / 3.0, 6)

    assert res["truth_hit_concordance"]["ALL"]["truth_hit_f1"] == 1.0
    assert res["truth_hit_concordance"]["SNP"]["truth_hit_f1"] == 1.0
    assert res["truth_hit_concordance"]["INDEL"]["truth_hit_f1"] == 1.0
    assert res["truth_hit_concordance"]["ALL"]["site_minus_truth_hit_f1"] < 0.0

    out_json = tmp_path / "conc.json"
    rc = ext_main(
        [
            "site-concordance",
            "--vcf-a", str(vcf_a),
            "--vcf-b", str(vcf_b),
            "--eval-bed", str(bed),
            "--truth-vcf", str(truth),
            "--out-json", str(out_json),
        ]
    )
    assert rc == 0
    cli_doc = json.loads(out_json.read_text(encoding="utf-8"))
    assert cli_doc["truth_hit_concordance"]["ALL"]["truth_hit_f1"] == 1.0
    assert cli_doc["site_concordance"]["ALL"]["site_f1"] == round(6.0 / 9.0, 6)


def test_evaluate_ffpe_tumor_only_burden_with_truth_and_wt_blank(tmp_path: Path) -> None:
    from lib.extended_evaluators import evaluate_ffpe_tumor_only_burden

    bed = tmp_path / "ffpe.bed"
    bed.write_text("chr1\t0\t1000000\n", encoding="utf-8")

    query = tmp_path / "ffpe_q.vcf"
    query.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t10\t.\tA\tG\t50\tPASS\t.\n"
        "chr1\t20\t.\tCT\tC\t50\tPASS\t.\n"
        "chr1\t30\t.\tC\tT\t50\tPASS\t.\n"
        "chr1\t40\t.\tG\tA\t10\tLowQual\t.\n",
        encoding="utf-8",
    )
    truth = tmp_path / "ffpe_t.vcf"
    truth.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t10\t.\tA\tG\t.\t.\t.\n"
        "chr1\t20\t.\tCT\tC\t.\t.\t.\n"
        "chr1\t50\t.\tAT\tA\t.\t.\t.\n",
        encoding="utf-8",
    )
    wt = tmp_path / "wt_blank.vcf"
    wt.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tC\tT\t50\tPASS\t.\n"
        "chr1\t200\t.\tGA\tG\t50\tPASS\t.\n"
        "chr1\t300\t.\tT\tC\t5\tLowQual\t.\n",
        encoding="utf-8",
    )

    res = evaluate_ffpe_tumor_only_burden(query, bed, truth_vcf=truth, wt_blank_vcf=wt)
    assert res["callable_bp"] == 1_000_000
    assert res["pass_calls"] == {"ALL": 3, "SNP": 2, "INDEL": 1}
    assert res["pass_calls_per_mb"] == {"ALL": 3.0, "SNP": 2.0, "INDEL": 1.0}
    assert res["truth_recall"]["SNP"] == {"tp": 1, "truth_total": 1, "recall": 1.0}
    assert res["truth_recall"]["INDEL"] == {"tp": 1, "truth_total": 2, "recall": 0.5}
    assert res["wt_blank"]["fp_all"] == 2
    assert res["wt_blank"]["fp_per_mb_all"] == 2.0
    assert res["wt_blank"]["fp_per_mb_snp"] == 1.0
    assert res["wt_blank"]["fp_per_mb_indel"] == 1.0


def test_build_callable_wes_target_bed_masks_off_kit_zero_depth_exons(tmp_path: Path) -> None:
    import subprocess
    from lib.extended_evaluators import build_callable_wes_target_bed

    base_bed = tmp_path / "cds.bed"
    base_bed.write_text("chr1\t100\t120\nchr1\t200\t220\n", encoding="utf-8")

    # 1) 3-column samtools depth TSV (1-based positions)
    depth_lines = (
        [f"chr1\t{p}\t20" for p in range(101, 111)]
        + [f"chr1\t{p}\t5" for p in range(111, 121)]
        + [f"chr1\t{p}\t0" for p in range(201, 221)]
    )
    depth_tsv = tmp_path / "depth.tsv"
    depth_tsv.write_text("\n".join(depth_lines) + "\n", encoding="utf-8")
    out_3col = tmp_path / "callable_3col.bed"
    r3 = build_callable_wes_target_bed(depth_tsv, base_bed, out_3col, min_depth=15)
    assert out_3col.read_text(encoding="utf-8") == "chr1\t100\t110\n"
    assert r3["base_bed_bp"] == 40
    assert r3["callable_bed_bp"] == 10
    assert r3["callable_fraction"] == 0.25

    # 2) 4-column interval depth BED (0-based half-open)
    depth_bed = tmp_path / "depth4.bed"
    depth_bed.write_text(
        "chr1\t100\t110\t20\nchr1\t110\t120\t5\nchr1\t200\t220\t0\n",
        encoding="utf-8",
    )
    out_4col = tmp_path / "callable_4col.bed"
    r4 = build_callable_wes_target_bed(depth_bed, base_bed, out_4col, min_depth=15)
    assert out_4col.read_text(encoding="utf-8") == "chr1\t100\t110\n"
    assert r4["callable_bed_bp"] == 10

    # 3) Mocked CRAM invocation via runner
    fake_cram = tmp_path / "sample.cram"
    fake_cram.write_bytes(b"")
    seen_cmd: list[str] = []

    def _mock_runner(cmd, **kwargs):
        seen_cmd.extend(cmd)
        return subprocess.CompletedProcess(cmd, 0, stdout="\n".join(depth_lines) + "\n", stderr="")

    out_cram = tmp_path / "callable_cram.bed"
    rcram = build_callable_wes_target_bed(
        fake_cram, base_bed, out_cram, min_depth=15, runner=_mock_runner
    )
    assert seen_cmd[:4] == ["samtools", "depth", "-a", "-b"]
    assert out_cram.read_text(encoding="utf-8") == "chr1\t100\t110\n"
    assert rcram["callable_fraction"] == 0.25
