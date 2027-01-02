"""
Comprehensive regression tests for Items 2a, 2b, 3, and 4:
1. Item 2a (`lib/caller_arms.py` & `lib/oci_colocated_orchestrator.py`):
   - WGS `Arm_B1_gateG` is scoped to the 3-contig stratum (`chr1,chr21,chr22` / `1,21,22`),
     matching `SubArm_*` ablations & 3-contig `Arm_A`, across ALL WGS cohorts (including the
     5 selective 22-autosome `Arm_A` datasets `C03-D1..D4`, `C08-D4`), while `Arm_B1` (non-ONT)
     and `Arm_B2` remain full 24-contig.
2. Item 2b (`lib/caller_arms.py` & `lib/oci_colocated_orchestrator.py`):
   - Generalizes `--noise-model=0.005`-only WGS `Arm_B2_cal` -> `chr1,chr21,chr22` (`1,21,22`)
     to ALL WGS cohorts (`C11-D2` Ultima, `C11-D3` on `w08_p8c`, `C15-*` HiFi, `C16-*` ONT,
     `HPC-8*`, `HPC-9*`), while STRICTLY keeping full 24 contigs whenever `--hotspot=*`
     (`builtin-solid`/`builtin-heme`), `--orientation-bias=*`, or `--vcf-all-alleles` is present
     (or when `Arm_B2_cal == Arm_B2`, e.g. `C03-D1`, `C03-D3` COLO829 `BRAF V600E` on `chr7`,
     `C08-D2`, `C12-D4`, `HPC-6a`).
3. Evaluation BED Scoping & Existing 24-Contig Preservation:
   - 3-contig `Arm_B1_gateG` and `--noise-model=0.005`-only `Arm_B2_cal` are evaluated strictly
     against the 3-contig stratum (`chr1,chr21,chr22`), never scoring a 3-contig callset against
     full-genome truth (even across resume).
   - Existing completed 24-contig merged VCFs (24 shards on disk, pre-merged `shard_count >= 22`,
     or pre-merged VCF whose `.tbi` index has >3 / non-stratum contigs such as `chr7` even when
     only partial stale shard files remain) are preserved untouched without clobbering or
     mis-scoring against a 3-contig BED.
4. Item 4 (`lib/confusion_eval.py` & `lib/oci_colocated_orchestrator.py` `aardvark` Low-RAM Guard):
   - Skips `aardvark compare` and `aardvark phase-compare` strictly when
     `vcf_path.stat().st_size > 4 * 1024**3` (or `VARDICTRUST_AARDVARK_MAX_VCF_BYTES_LOW_RAM`)
     AND host `MemTotal <= 36 * 1024**3`, logging `[eval] SKIP-AARDVARK-MEM-GUARD ...`, keeping
     RTG `GT/ALL/ALL` primary evaluation 100% intact, and emitting `aardvark_summary_rows: []` +
     `aardvark_skipped_reason`. Never skips `<= 4 GiB` VCFs or `> 36 GiB` (64 GB+) VMs.
"""

from __future__ import annotations

import dataclasses
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
from unittest import mock
import uuid

import pyarrow.parquet as pq
import pytest

from lib._conveyor import DEFAULT_CACHE_DIR, DEFAULT_MANIFEST, REPO_ROOT
from lib.caller_arms import (
    GRCH38_PRIMARY_CONTIGS,
    GRCH38_STRATUM_3_CONTIGS,
    HS37D5_PRIMARY_CONTIGS,
    HS37D5_STRATUM_3_CONTIGS,
    WGS_LIBRARY_PREPS,
    ArmInvocation,
    build_arm_invocations,
)
from lib.cohort_stager import DEFAULT_CLAIMS_MATRIX, load_claims_matrix, resolve_cohort_items
import lib.confusion_eval as confusion_eval
from lib.confusion_eval import (
    AARDVARK_MAX_VCF_BYTES_ENV_VAR,
    DEFAULT_AARDVARK_MAX_VCF_BYTES_LOW_RAM,
    LOW_RAM_HOST_MEM_TOTAL_MAX_BYTES,
    evaluate_unit_arms,
    read_host_mem_total_bytes,
    run_aardvark_phase_compare,
    should_skip_aardvark_low_ram,
)
from lib.engine_introspector import READONLY_FALLBACK_BIN
from lib.oci_colocated_orchestrator import (
    _evaluate_and_extract_unit,
    _is_long_read_nm005_only_arm_b2_cal,
    _is_wgs_nm005_only_arm_b2_cal,
    _optimize_cohort_arm_invocations,
    build_colocated_pod_execution_plan,
    run_pod_compute_and_harvest_live,
)
from lib.resource_governor import CheckpointLedger

SAMTOOLS_BIN = Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "samtools"
BGZIP_BIN = Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "bgzip"
TABIX_BIN = Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "tabix"
COLO829_S3_BAM = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
    / "Colo829-18_S3-sort.bam"
)
HG19_TEST_FA = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"
S3_TEST_BED = REPO_ROOT / "harness" / "slices" / "s3.bed"
GOLDEN_SIMPLE_VCF = REPO_ROOT / "golden" / "vardict.simple.vcf"


@pytest.fixture
def scoped_tmp_dir():
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_arm_scope_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def _write_manifest_slice(dst_path: Path, item_ids: set[str]) -> dict:
    full_manifest = json.loads(Path(DEFAULT_MANIFEST).read_text(encoding="utf-8"))
    selected = [dict(it) for it in full_manifest["items"] if str(it.get("id")) in item_ids]
    found_ids = {str(it["id"]) for it in selected}
    missing = sorted(item_ids - found_ids)
    assert not missing, f"Missing expected manifest item IDs: {missing}"
    sliced = {
        "schema_version": full_manifest["schema_version"],
        "description": full_manifest["description"],
        "min_free_gb": full_manifest["min_free_gb"],
        "min_avail_mem_gb": full_manifest["min_avail_mem_gb"],
        "blackout_window_local": dict(full_manifest["blackout_window_local"]),
        "prebake_pods": list(full_manifest["prebake_pods"]),
        "references": json.loads(json.dumps(full_manifest["references"])),
        "items": selected,
    }
    dst_path.write_text(json.dumps(sliced, indent=2) + "\n", encoding="utf-8")
    return sliced


def _write_cram31_slice(dst_cram: Path, *, ref_fa: Path = HG19_TEST_FA) -> None:
    dict_txt = subprocess.check_output([str(SAMTOOLS_BIN), "dict", str(ref_fa)], text=True)
    sq_lens: dict[str, int] = {}
    hdr_lines: list[str] = []
    for line in dict_txt.splitlines():
        if line.startswith("@HD"):
            hdr_lines.append("@HD\tVN:1.6\tSO:coordinate")
        elif line.startswith("@SQ"):
            hdr_lines.append(line)
            fields = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            if fields.get("SN") and "LN" in fields:
                sq_lens[fields["SN"]] = int(fields["LN"])
    hdr_lines.append("@RG\tID:COLO829_S3\tSM:COLO829_S3\tPL:ILLUMINA")
    raw_reads = subprocess.check_output([str(SAMTOOLS_BIN), "view", str(COLO829_S3_BAM)], text=True).splitlines()
    kept: list[str] = []
    for rline in raw_reads:
        cols = rline.split("\t")
        rname = cols[2]
        if rname not in sq_lens:
            continue
        pos = int(cols[3])
        if pos <= 0 or pos + len(cols[9]) > sq_lens[rname]:
            continue
        cols[6], cols[7], cols[8] = "*", "0", "0"
        kept.append("\t".join(cols))
    dst_cram.parent.mkdir(parents=True, exist_ok=True)
    sam_tmp = dst_cram.with_suffix(".reheader.sam")
    sam_tmp.write_text("\n".join(hdr_lines + kept) + "\n", encoding="utf-8")
    try:
        subprocess.check_call(
            [
                str(SAMTOOLS_BIN),
                "sort",
                "-O",
                "cram,version=3.1",
                "--reference",
                str(ref_fa),
                "--write-index",
                "-o",
                str(dst_cram),
                str(sam_tmp),
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
    finally:
        sam_tmp.unlink(missing_ok=True)


def _write_bgzf_vcf_with_tbi(
    dst_vcf_gz: Path,
    records: list[tuple[str, int, str, str, str, str]],
    *,
    paired: bool = False,
) -> Path:
    dst_vcf_gz.parent.mkdir(parents=True, exist_ok=True)
    plain = dst_vcf_gz.with_name(f".{dst_vcf_gz.name}.plain.vcf")
    contigs = [
        "##contig=<ID=chr1,length=248956422>\n",
        "##contig=<ID=chr2,length=242193529>\n",
        "##contig=<ID=chr7,length=159345973>\n",
        "##contig=<ID=chr21,length=46709983>\n",
        "##contig=<ID=chr22,length=50818468>\n",
    ]
    sample_hdr = "TUMOR\tNORMAL" if paired else "SAMPLE"
    lines = [
        "##fileformat=VCFv4.2\n",
        *contigs,
        '##INFO=<ID=STATUS,Number=1,Type=String,Description="Status">\n',
        '##INFO=<ID=TYPE,Number=1,Type=String,Description="Type">\n',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">\n',
        '##INFO=<ID=VD,Number=1,Type=Integer,Description="Variant Depth">\n',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase Set">\n',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_hdr}\n",
    ]
    for chrom, pos1, ref, alt, flt, status in sorted(records, key=lambda r: (r[0], r[1])):
        info = f"STATUS={status};TYPE=SNV;DP=120;VD=30;AF=0.2500"
        sample_cols = "0|1:100\t0/0:." if paired else "0|1:100"
        lines.append(f"{chrom}\t{pos1}\t.\t{ref}\t{alt}\t85.0\t{flt}\t{info}\tGT:PS\t{sample_cols}\n")
    plain.write_text("".join(lines), encoding="utf-8")
    try:
        with open(dst_vcf_gz, "wb") as out_fh:
            subprocess.check_call([str(BGZIP_BIN), "-c", str(plain)], stdout=out_fh)
        subprocess.check_call([str(TABIX_BIN), "-p", "vcf", "-f", str(dst_vcf_gz)])
    finally:
        plain.unlink(missing_ok=True)
    return dst_vcf_gz


def test_item2a_and_2b_caller_arms_and_orchestrator_wgs_scoping_across_all_wgs_cohorts(
    scoped_tmp_dir: Path,
) -> None:
    """
    Exhaustively verify across ALL WGS cohorts in `claims_72_matrix.tsv`:
    - Item 2a: `build_arm_invocations` scopes `Arm_B1_gateG` to `('chr1', 'chr21', 'chr22')`
      (`('1', '21', '22')` on `hs37d5`) on every WGS cohort (including the 5 selective
      22-autosome `Arm_A` cohorts `C08-D4`, `C03-D1`, `C03-D2`, `C03-D3`, `C03-D4`), while
      keeping `Arm_B1` and `Arm_B2` full 24-contig in `caller_arms.py`.
    - Item 2b: `build_arm_invocations` and `build_colocated_pod_execution_plan` scope
      `Arm_B2_cal` to `('chr1', 'chr21', 'chr22')` on EVERY WGS cohort where `Arm_B2_cal`
      differs from `Arm_B2` ONLY by `--noise-model=0.005` (`C11-D2` Ultima, `C11-D3` on
      `P8c`, `C15-*` HiFi, `C16-*` ONT, `HPC-8*`, `HPC-9*`), while STRICTLY keeping full 24
      contigs whenever `--hotspot=*` (`C03-D1..D4` incl. `C03-D3` COLO829 `BRAF V600E` on `chr7`),
      `--orientation-bias=*` (`C12-D4`), `--vcf-all-alleles`, or `Arm_B2_cal == Arm_B2`
      (`C01-*`, `C08-D1/D2/D4`, `C11-D1/D4`, `C12-D1..D3`, `HPC-1/3/6a/6b`).
    """
    full_manifest = json.loads(Path(DEFAULT_MANIFEST).read_text(encoding="utf-8"))
    refs = full_manifest["references"]
    cohorts = load_claims_matrix(DEFAULT_CLAIMS_MATRIX)
    wgs_cohorts = [c for c in cohorts if c.library_prep in WGS_LIBRARY_PREPS]
    assert len(wgs_cohorts) >= 25

    expected_nm005_only_wgs = {
        "C11-D2",
        "C11-D3",
        "C15-D1",
        "C15-D2",
        "C15-D3",
        "C15-D4",
        "C16-D1",
        "C16-D2",
        "C16-D3",
        "C16-D4",
        "HPC-8a",
        "HPC-8b",
        "HPC-8c",
        "HPC-9a",
        "HPC-9b",
        "HPC-9c",
    }
    seen_nm005_only: set[str] = set()
    seen_full24_cal: set[str] = set()

    for cohort in wgs_cohorts:
        items = resolve_cohort_items(cohort, full_manifest)
        invs = build_arm_invocations(
            cohort,
            items,
            READONLY_FALLBACK_BIN,
            scoped_tmp_dir,
            refs,
            gate_g_bin=READONLY_FALLBACK_BIN,
            gate_g_mask="0x3F",
            include_subarms=True,
        )
        assert invs, f"Expected invocations for WGS cohort {cohort.dataset_id}"
        by_unit: dict[str, dict[str, ArmInvocation]] = {}
        for inv in invs:
            by_unit.setdefault(inv.item_id, {})[inv.arm_id] = inv

        for unit_id, amap in by_unit.items():
            assert [s.contig for s in amap["Arm_B1"].contig_shards] == list(GRCH38_PRIMARY_CONTIGS)
            assert [s.contig for s in amap["Arm_B2"].contig_shards] == list(GRCH38_PRIMARY_CONTIGS)
            assert [s.contig for s in amap["Arm_B1_gateG"].contig_shards] == list(GRCH38_STRATUM_3_CONTIGS), (
                f"{cohort.dataset_id} ({unit_id}): Arm_B1_gateG must be 3-contig stratum"
            )
            assert [s.contig for s in amap["SubArm_fisher"].contig_shards] == list(GRCH38_STRATUM_3_CONTIGS)

            cal_inv = amap["Arm_B2_cal"]
            if cohort.dataset_id in expected_nm005_only_wgs:
                seen_nm005_only.add(cohort.dataset_id)
                assert [s.contig for s in cal_inv.contig_shards] == list(GRCH38_STRATUM_3_CONTIGS)
                assert "--noise-model=0.005" in cal_inv.argv
                assert not any(
                    tok.startswith(("--hotspot=", "--orientation-bias=")) or tok == "--vcf-all-alleles"
                    for tok in cal_inv.argv
                )
            else:
                seen_full24_cal.add(cohort.dataset_id)
                assert [s.contig for s in cal_inv.contig_shards] == list(GRCH38_PRIMARY_CONTIGS)

    assert seen_nm005_only == expected_nm005_only_wgs
    for must_keep_24 in ("C03-D1", "C03-D3", "C08-D2", "C12-D4", "HPC-6a"):
        assert must_keep_24 in seen_full24_cal

    # Verify hs37d5 3-contig naming ('1', '21', '22') on Arm_B1_gateG and nm005-only Arm_B2_cal
    cohort_by_ds = {c.dataset_id: c for c in wgs_cohorts}
    hs37_items = [
        {
            "id": "C11D2_HS37_T",
            "dataset_id": "C11-D2",
            "ref_fasta_id": "hs37d5",
            "dest": "pods/P9/hs37_t.cram",
        },
        {
            "id": "C11D2_HS37_N_D",
            "dataset_id": "C11-D2",
            "ref_fasta_id": "hs37d5",
            "dest": "pods/P9/hs37_n.cram",
        },
    ]
    hs37_invs = build_arm_invocations(
        cohort_by_ds["C11-D2"],
        hs37_items,
        READONLY_FALLBACK_BIN,
        scoped_tmp_dir,
        refs,
        gate_g_bin=READONLY_FALLBACK_BIN,
        gate_g_mask="all",
        include_subarms=False,
    )
    hs37_map = {i.arm_id: i for i in hs37_invs}
    assert [s.contig for s in hs37_map["Arm_B1"].contig_shards] == list(HS37D5_PRIMARY_CONTIGS)
    assert [s.contig for s in hs37_map["Arm_B2"].contig_shards] == list(HS37D5_PRIMARY_CONTIGS)
    assert [s.contig for s in hs37_map["Arm_B1_gateG"].contig_shards] == list(HS37D5_STRATUM_3_CONTIGS)
    assert [s.contig for s in hs37_map["Arm_B2_cal"].contig_shards] == list(HS37D5_STRATUM_3_CONTIGS)

    # Verify _is_wgs_nm005_only_arm_b2_cal rejects any hotspot / orientation-bias / vcf-all-alleles combination
    b2_24 = hs37_map["Arm_B2"]
    cal_24_nm005 = dataclasses.replace(
        b2_24,
        arm_id="Arm_B2_cal",
        argv=[*b2_24.argv, "--noise-model=0.005"],
        contig_shards=tuple(
            dataclasses.replace(sh, arm_id="Arm_B2_cal", argv=[*sh.argv, "--noise-model=0.005"])
            for sh in b2_24.contig_shards
        ),
    )
    assert _is_wgs_nm005_only_arm_b2_cal(cal_24_nm005, b2_24) is True
    assert _is_wgs_nm005_only_arm_b2_cal(cal_24_nm005, None) is True
    assert _is_long_read_nm005_only_arm_b2_cal(cal_24_nm005, b2_24) is False  # --preset wgs != ont|hifi

    for disqualifying_flag in (
        "--hotspot=builtin-solid",
        "--hotspot=builtin-heme",
        "--orientation-bias=learn",
        "--orientation-bias=learn:0.02",
        "--vcf-all-alleles",
        "--all-alleles",
        "--noise-model=annotate",
    ):
        cal_disq = dataclasses.replace(
            cal_24_nm005,
            argv=[*cal_24_nm005.argv, disqualifying_flag],
            contig_shards=tuple(
                dataclasses.replace(sh, argv=[*sh.argv, disqualifying_flag])
                for sh in cal_24_nm005.contig_shards
            ),
        )
        assert _is_wgs_nm005_only_arm_b2_cal(cal_disq, b2_24) is False
        assert _is_wgs_nm005_only_arm_b2_cal(cal_disq, None) is False


def test_item2b_and_req3_stratum3_eval_bed_and_existing_24contig_merged_preservation(
    scoped_tmp_dir: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Verify Requirement 3 across P8c (`C11-D3`), P9 (`C11-D2`), and P6a (`C03-D3` COLO829):
    1. On `P8c` (`C11-D3`) and `P9` (`C11-D2`), both `Arm_B1_gateG` and `Arm_B2_cal` (including
       standalone `arms_filter=('Arm_B2_cal',)` without `Arm_B2`) record
       `arm_shard_contigs == ('chr1', 'chr21', 'chr22')` and filter `eval_bed` in `rtg vcfeval`,
       `aardvark compare`, `evaluate_unit_arms`, and `extract_unit_forensics_and_minibam` strictly
       to `chr1,chr21,chr22` (0 false FNs from `chr7` truth variants!), and preserve 3-contig
       evaluation across resume.
    2. On `P6a` (`C03-D3` COLO829), `Arm_B1_gateG` is 3-contig (`chr1,chr21,chr22`) while
       `Arm_B2_cal` (`--hotspot=builtin-solid`) keeps full 24 contigs covering `chr7` (`BRAF V600E`).
    3. If a merged `Arm_B1_gateG.vcf.gz` or `Arm_B2_cal.vcf.gz` ALREADY exists on disk with >3
       contigs in `.tbi` (e.g. a `chr7` variant) or `shard_count >= 22` — even when only 3 stale
       shard files remain on disk — resume skips re-calling/re-merging (never clobbering the
       24-contig VCF!) and evaluates against full-genome `eval_bed` (`chr7` TP scored!).
    """
    gate_info = {"locked": True, "gate_g_mask": "all", "provenance": "live_issue185"}

    # 1. P6a COLO829 (C03-D3): Arm_B1_gateG -> 3 contigs; Arm_B2_cal (--hotspot=builtin-solid) -> 24 contigs (incl. chr7)
    p6a_mf = scoped_tmp_dir / "p6a_colo829.json"
    _write_manifest_slice(
        p6a_mf,
        {"P6_C03D3_COLO829T_ERR2752450", "P6_C03D3_COLO829R_ERR2752449"},
    )
    plan_p6a = build_colocated_pod_execution_plan(
        "P6a",
        manifest_path=p6a_mf,
        cache_dir=scoped_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info=gate_info,
        include_unseen_soc=False,
        arms_filter=("Arm_A", "Arm_B1", "Arm_B1_gateG", "Arm_B2", "Arm_B2_cal"),
    )
    p6a_arms = {i.arm_id: i for i in plan_p6a.arm_invocations}
    assert len(p6a_arms["Arm_A"].contig_shards) == 22  # selective full-autosome Arm_A
    assert len(p6a_arms["Arm_B1"].contig_shards) == 24
    assert [s.contig for s in p6a_arms["Arm_B1_gateG"].contig_shards] == ["chr1", "chr21", "chr22"]
    assert len(p6a_arms["Arm_B2"].contig_shards) == 24
    assert len(p6a_arms["Arm_B2_cal"].contig_shards) == 24
    assert "chr7" in {s.contig for s in p6a_arms["Arm_B2_cal"].contig_shards}

    # 2. P8c C11-D3 live 3-contig execution + evaluation BED confinement (chr7 truth excluded from 3-contig eval!)
    giab_ref = scoped_tmp_dir / "prestage" / "static" / "ref" / "GRCh38_GIABv3.fasta"
    giab_ref.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, giab_ref)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{giab_ref}.fai"))
    Path(f"{giab_ref}.sdf").mkdir(parents=True, exist_ok=True)

    p8c_mf = scoped_tmp_dir / "p8c_c11d3.json"
    p8c_obj = _write_manifest_slice(
        p8c_mf,
        {"P8_C11D3_HG008_AVITI_T_111x", "P8_C11D3_HG008_AVITI_N_D_77x"},
    )
    for it in p8c_obj["items"]:
        _write_cram31_slice(scoped_tmp_dir / "prestage" / str(it["dest"]), ref_fa=giab_ref)

    truth_dir = scoped_tmp_dir / "prestage" / "static" / "truth"
    truth_dir.mkdir(parents=True, exist_ok=True)
    truth_bed = truth_dir / "HG008_v0.4_smvar_all.bed"
    truth_bed.write_text(
        "chr1\t10000\t50000\nchr7\t140753000\t140754000\nchr21\t10000\t20000\nchr22\t10000\t20000\n",
        encoding="utf-8",
    )
    truth_vcf = truth_dir / "HG008_v0.4_smvar.vcf.gz"
    _write_bgzf_vcf_with_tbi(
        truth_vcf,
        [
            ("chr1", 20000, "A", "G", "PASS", "StrongSomatic"),
            ("chr7", 140753336, "A", "T", "PASS", "StrongSomatic"),
        ],
        paired=False,
    )

    # Standalone --arms Arm_B2_cal (without Arm_B2) ALSO scopes to 3 contigs
    plan_p8c_standalone_cal = build_colocated_pod_execution_plan(
        "P8c",
        manifest_path=p8c_mf,
        cache_dir=scoped_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info=gate_info,
        include_unseen_soc=False,
        arms_filter=("Arm_B2_cal",),
    )
    assert [s.contig for s in plan_p8c_standalone_cal.arm_invocations[0].contig_shards] == [
        "chr1",
        "chr21",
        "chr22",
    ]
    assert plan_p8c_standalone_cal.evaluation_units[0].arm_shard_contigs["Arm_B2_cal"] == (
        "chr1",
        "chr21",
        "chr22",
    )

    plan_p8c = build_colocated_pod_execution_plan(
        "P8c",
        manifest_path=p8c_mf,
        cache_dir=scoped_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info=gate_info,
        include_unseen_soc=False,
        arms_filter=("Arm_B1_gateG", "Arm_B2_cal"),
    )
    ev_p8c = plan_p8c.evaluation_units[0]
    assert ev_p8c.arm_shard_contigs["Arm_B1_gateG"] == ("chr1", "chr21", "chr22")
    assert ev_p8c.arm_shard_contigs["Arm_B2_cal"] == ("chr1", "chr21", "chr22")

    def fake_3ctg_runner(inv: ArmInvocation) -> int:
        recs = [("chr1", 20000, "A", "G", "PASS", "StrongSomatic")] if inv.contig == "chr1" else []
        _write_bgzf_vcf_with_tbi(inv.out_path, recs, paired=True)
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text(
            '{"cpu_seconds": 1.0, "wall_seconds": 0.5, "exceptions_caught": 0}\n',
            encoding="utf-8",
        )
        return 0

    seen_eval_beds: dict[str, list[set[str]]] = {}

    def spy_no_external_eval(cmd, **kw):
        c_list = [str(x) for x in cmd]
        if "vcfeval" in c_list:
            eb = Path(c_list[c_list.index("-e") + 1])
            od = Path(c_list[c_list.index("-o") + 1])
            ctgs = {ln.split("\t")[0] for ln in eb.read_text(encoding="utf-8").splitlines() if ln.strip()}
            seen_eval_beds.setdefault(od.name, []).append(ctgs)
            return subprocess.CompletedProcess(c_list, 1, "", "skip external rtg to test portable quadrant scoring")
        if "aardvark" in Path(c_list[0]).name and "compare" in c_list:
            eb = Path(c_list[c_list.index("--regions") + 1])
            lbl = c_list[c_list.index("--compare-label") + 1]
            ctgs = {ln.split("\t")[0] for ln in eb.read_text(encoding="utf-8").splitlines() if ln.strip()}
            seen_eval_beds.setdefault(lbl, []).append(ctgs)
            return subprocess.CompletedProcess(c_list, 1, "", "skip external aardvark to test portable quadrant scoring")
        return subprocess.run(c_list, **kw)

    p8c_ledger = CheckpointLedger(scoped_tmp_dir / "runs" / "v1.3.x-baseline" / "p8c_ledger.jsonl")
    res_p8c = run_pod_compute_and_harvest_live(
        plan_p8c,
        ledger=p8c_ledger,
        dry_run=False,
        arm_runner=fake_3ctg_runner,
        eval_subprocess_runner=spy_no_external_eval,
        compute_only=True,
    )
    assert res_p8c["executed_arms"] == 6  # 3 Arm_B1_gateG + 3 Arm_B2_cal shards
    for beds_for_arm in seen_eval_beds.values():
        for bed_ctgs in beds_for_arm:
            assert "chr7" not in bed_ctgs
            assert bed_ctgs == {"chr1", "chr21", "chr22"}

    # Portable truth scoring on both 3-contig arms MUST record TP=1, FN=0 (chr7 truth excluded!)
    c11_res_dir = plan_p8c.results_dir / "C11"
    for arm_name in ("Arm_B1_gateG", "Arm_B2_cal"):
        q_json = next(c11_res_dir.glob(f"*.{arm_name}.quadrants.json"))
        q_payload = json.loads(q_json.read_text(encoding="utf-8"))
        assert q_payload["quadrants"]["tp_baseline"] == 1
        assert q_payload["quadrants"]["fn"] == 0, f"{arm_name} falsely scored chr7 truth against 3-contig callset!"
        f_pq = next(c11_res_dir.glob(f"*.{arm_name}.forensics.parquet"))
        f_chroms = set(pq.read_table(f_pq).column("chrom").to_pylist())
        assert "chr7" not in f_chroms

    # Re-building plan after 3-contig completion MUST remain 3-contig (not misdetected as 24-contig!)
    plan_p8c_after3 = build_colocated_pod_execution_plan(
        "P8c",
        manifest_path=p8c_mf,
        cache_dir=scoped_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info=gate_info,
        include_unseen_soc=False,
        arms_filter=("Arm_B1_gateG", "Arm_B2_cal"),
    )
    for arm_name in ("Arm_B1_gateG", "Arm_B2_cal"):
        inv_after = next(i for i in plan_p8c_after3.arm_invocations if i.arm_id == arm_name)
        assert [s.contig for s in inv_after.contig_shards] == ["chr1", "chr21", "chr22"]
        assert plan_p8c_after3.evaluation_units[0].arm_shard_contigs[arm_name] == ("chr1", "chr21", "chr22")

    # 3. Preserve already-completed >3-contig / 24-contig merged VCFs on disk (even with 3 stale shard files!)
    #    Overwrite merged Arm_B1_gateG.vcf.gz with a 2-contig (chr1 + chr7!) merged callset & stats without
    #    shard_count=24 (testing .tbi out-of-stratum contig detection!) AND overwrite Arm_B2_cal with shard_count=24.
    gg_merged_inv = next(i for i in plan_p8c_after3.arm_invocations if i.arm_id == "Arm_B1_gateG")
    cal_merged_inv = next(i for i in plan_p8c_after3.arm_invocations if i.arm_id == "Arm_B2_cal")
    _write_bgzf_vcf_with_tbi(
        gg_merged_inv.out_path,
        [
            ("chr1", 20000, "A", "G", "PASS", "StrongSomatic"),
            ("chr7", 140753336, "A", "T", "PASS", "StrongSomatic"),
        ],
        paired=True,
    )
    gg_merged_inv.stats_json_path.write_text(
        '{"cpu_seconds": 40.0, "wall_seconds": 10.0, "exceptions_caught": 0}\n',
        encoding="utf-8",
    )
    _write_bgzf_vcf_with_tbi(
        cal_merged_inv.out_path,
        [
            ("chr1", 20000, "A", "G", "PASS", "StrongSomatic"),
            ("chr7", 140753336, "A", "T", "PASS", "StrongSomatic"),
        ],
        paired=True,
    )
    cal_merged_inv.stats_json_path.write_text(
        json.dumps({"shard_count": 24, "contigs": list(GRCH38_PRIMARY_CONTIGS), "cpu_seconds": 55.0}) + "\n",
        encoding="utf-8",
    )
    # Remove stale 3-contig eval outputs so evaluation re-scores the preserved 24-contig merged VCFs
    shutil.rmtree(c11_res_dir, ignore_errors=True)
    gg_bytes_before = gg_merged_inv.out_path.read_bytes()
    cal_bytes_before = cal_merged_inv.out_path.read_bytes()

    plan_p8c_preserved24 = build_colocated_pod_execution_plan(
        "P8c",
        manifest_path=p8c_mf,
        cache_dir=scoped_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info=gate_info,
        include_unseen_soc=False,
        arms_filter=("Arm_B1_gateG", "Arm_B2_cal"),
    )
    for arm_name in ("Arm_B1_gateG", "Arm_B2_cal"):
        inv_24 = next(i for i in plan_p8c_preserved24.arm_invocations if i.arm_id == arm_name)
        assert len(inv_24.contig_shards) == 24
        assert len(plan_p8c_preserved24.evaluation_units[0].arm_shard_contigs[arm_name]) == 24

    # Run via default subprocess runner (arm_runner=None): MUST RESUME-SKIP pre-merged complete (0 shards spawned,
    # merged VCF bytes untouched!) and evaluate against FULL-GENOME truth (TP=2 including chr7!)
    capsys.readouterr()
    ledger_pres24 = CheckpointLedger(scoped_tmp_dir / "runs" / "v1.3.x-baseline" / "p8c_pres24_ledger.jsonl")
    res_pres24 = run_pod_compute_and_harvest_live(
        plan_p8c_preserved24,
        ledger=ledger_pres24,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=spy_no_external_eval,
        compute_only=True,
    )
    out_pres24 = capsys.readouterr().out
    assert "RESUME-SKIP pre-merged complete arm=Arm_B1_gateG" in out_pres24
    assert "RESUME-SKIP pre-merged complete arm=Arm_B2_cal" in out_pres24
    assert res_pres24["executed_arms"] == 0
    assert gg_merged_inv.out_path.read_bytes() == gg_bytes_before
    assert cal_merged_inv.out_path.read_bytes() == cal_bytes_before

    for arm_name in ("Arm_B1_gateG", "Arm_B2_cal"):
        q_json24 = next(c11_res_dir.glob(f"*.{arm_name}.quadrants.json"))
        q_payload24 = json.loads(q_json24.read_text(encoding="utf-8"))
        assert q_payload24["quadrants"]["tp_baseline"] == 2
        assert q_payload24["quadrants"]["fn"] == 0


def test_item4_aardvark_low_ram_guard_boundaries_rtg_preservation_and_resume(
    scoped_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Verify Item 4 (`aardvark` low-RAM guard in `lib/confusion_eval.py` & `lib/oci_colocated_orchestrator.py`):
    1. `read_host_mem_total_bytes` parses `/proc/meminfo` accurately in bytes.
    2. `should_skip_aardvark_low_ram` boundary matrix:
       - Default threshold `4 GiB` (`4 * 1024**3`): sparse `4 GiB` exact file -> NOT skipped;
         sparse `4 GiB + 1` file -> skipped on `32 GiB` (`w09_p9`) and `36 GiB` exact hosts,
         NOT skipped on `36 GiB + 1`, `64 GiB`, or `104 GiB` hosts!
       - `VARDICTRUST_AARDVARK_MAX_VCF_BYTES_LOW_RAM` env override works via both `env` dict and `os.environ`.
    3. End-to-end `_evaluate_and_extract_unit` & `run_aardvark_phase_compare`:
       - On `32 GiB` host (`w09_p9`), huge `Arm_B1` (`> threshold`) logs `[eval] SKIP-AARDVARK-MEM-GUARD`,
         spawns ZERO `aardvark compare` and ZERO `aardvark phase-compare` subprocesses, runs `rtg vcfeval`
         100% intact (`GT/ALL/ALL` primary quadrants preserved in `UnitEvalResult`, `*.quadrants.json`,
         and `*.summary.tsv`), and records `aardvark_summary_rows == []` + `aardvark_skipped_reason`,
         while smaller `Arm_B2` (`<= threshold`) on the same host runs `aardvark compare` normally!
       - On `64 GiB` host, BOTH `Arm_B1` and `Arm_B2` run `aardvark compare` normally!
       - Subsequent evaluation rerun on `32 GiB` host hits `[eval] RESUME-SKIP complete` cleanly
         (even when `enable_phase_compare=True`).
    """
    monkeypatch.delenv(AARDVARK_MAX_VCF_BYTES_ENV_VAR, raising=False)

    # 1. /proc/meminfo MemTotal parser
    fake_meminfo = scoped_tmp_dir / "meminfo_w09_p9"
    fake_meminfo.write_text(
        "MemTotal:       33554432 kB\nMemFree:         2048000 kB\nMemAvailable:   28000000 kB\n",
        encoding="ascii",
    )
    assert read_host_mem_total_bytes(fake_meminfo) == 32 * 1024**3
    assert read_host_mem_total_bytes(scoped_tmp_dir / "nonexistent_meminfo") is None

    # 2. Exact 4 GiB vs 4 GiB + 1 sparse-file & 36 GiB vs 36 GiB + 1 MemTotal boundary matrix
    exact_4gib_vcf = scoped_tmp_dir / "exact_4gib.vcf.gz"
    over_4gib_vcf = scoped_tmp_dir / "over_4gib.vcf.gz"
    with open(exact_4gib_vcf, "wb") as fh:
        fh.truncate(DEFAULT_AARDVARK_MAX_VCF_BYTES_LOW_RAM)
    with open(over_4gib_vcf, "wb") as fh:
        fh.truncate(DEFAULT_AARDVARK_MAX_VCF_BYTES_LOW_RAM + 1)

    assert exact_4gib_vcf.stat().st_size == 4 * 1024**3
    assert over_4gib_vcf.stat().st_size == 4 * 1024**3 + 1

    # <= 4 GiB is NEVER skipped, even on 32 GiB host
    assert should_skip_aardvark_low_ram(exact_4gib_vcf, mem_total_bytes_fn=lambda: 32 * 1024**3) == (False, None)
    # > 4 GiB on 32 GiB (w09_p9) and exact 36 GiB IS skipped
    skip_32, reason_32 = should_skip_aardvark_low_ram(over_4gib_vcf, mem_total_bytes_fn=lambda: 32 * 1024**3)
    assert skip_32 is True and reason_32 is not None and "vcf_bytes=" in reason_32
    skip_36, _ = should_skip_aardvark_low_ram(
        over_4gib_vcf, mem_total_bytes_fn=lambda: LOW_RAM_HOST_MEM_TOTAL_MAX_BYTES
    )
    assert skip_36 is True
    # > 4 GiB on 36 GiB + 1, 64 GiB, and 104 GiB is NEVER skipped
    for high_ram in (LOW_RAM_HOST_MEM_TOTAL_MAX_BYTES + 1, 64 * 1024**3, 104 * 1024**3):
        assert should_skip_aardvark_low_ram(over_4gib_vcf, mem_total_bytes_fn=lambda r=high_ram: r) == (False, None)
    exact_4gib_vcf.unlink(missing_ok=True)
    over_4gib_vcf.unlink(missing_ok=True)

    # 3. Standalone run_aardvark_phase_compare low-RAM guard (zero subprocesses spawned!)
    ref_dst = scoped_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    Path(f"{ref_dst}.sdf").mkdir(parents=True, exist_ok=True)

    eval_bed = scoped_tmp_dir / "p9_guard_eval.bed"
    eval_bed.write_text("chr1\t10000\t50000\n", encoding="utf-8")
    truth_vcf = _write_bgzf_vcf_with_tbi(
        scoped_tmp_dir / "truth.vcf.gz",
        [
            ("chr1", 15000, "A", "G", "PASS", "StrongSomatic"),
            ("chr1", 25000, "C", "T", "PASS", "StrongSomatic"),
        ],
        paired=False,
    )
    big_arm_b1_vcf = _write_bgzf_vcf_with_tbi(
        scoped_tmp_dir / "Arm_B1_big.vcf.gz",
        [
            ("chr1", 15000, "A", "G", "PASS", "StrongSomatic"),
            ("chr1", 25000, "C", "T", "PASS", "StrongSomatic"),
            *[("chr1", 30000 + i * 10, "A", "C", "q22.5", "LikelySomatic") for i in range(60)],
        ],
        paired=True,
    )
    small_arm_b2_vcf = _write_bgzf_vcf_with_tbi(
        scoped_tmp_dir / "Arm_B2_small.vcf.gz",
        [
            ("chr1", 15000, "A", "G", "PASS", "StrongSomatic"),
            ("chr1", 25000, "C", "T", "PASS", "StrongSomatic"),
        ],
        paired=True,
    )
    assert big_arm_b1_vcf.stat().st_size > small_arm_b2_vcf.stat().st_size
    threshold_between = (big_arm_b1_vcf.stat().st_size + small_arm_b2_vcf.stat().st_size) // 2
    assert small_arm_b2_vcf.stat().st_size <= threshold_between < big_arm_b1_vcf.stat().st_size

    capsys.readouterr()
    with mock.patch.object(confusion_eval.subprocess, "run") as spy_phase_run:
        ph_res = run_aardvark_phase_compare(
            truth_vcf=truth_vcf,
            query_vcf=big_arm_b1_vcf,
            ref_fa=ref_dst,
            regions_bed=eval_bed,
            out_dir=scoped_tmp_dir / "phase_skip_out",
            window_bp=300,
            env={AARDVARK_MAX_VCF_BYTES_ENV_VAR: str(threshold_between)},
            mem_total_bytes_fn=lambda: 32 * 1024**3,
        )
        assert spy_phase_run.call_count == 0
    ph_out = capsys.readouterr().out
    assert "[eval] SKIP-AARDVARK-MEM-GUARD phase-compare" in ph_out
    assert ph_res["aardvark_summary_rows"] == []
    assert ph_res["aardvark_skipped_reason"] is not None

    # 4. End-to-end _evaluate_and_extract_unit on P9 (C11-D2 Ultima) on 32 GiB host vs 64 GiB host
    p9_mf = scoped_tmp_dir / "p9_c11d2_guard.json"
    p9_obj = _write_manifest_slice(
        p9_mf,
        {"P9_C11D2_HG008_Ultima_T_157x", "P9_C11D2_HG008_Ultima_N_D_160x"},
    )
    for it in p9_obj["items"]:
        _write_cram31_slice(scoped_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    plan_p9 = build_colocated_pod_execution_plan(
        "P9",
        manifest_path=p9_mf,
        cache_dir=scoped_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B2"),
    )
    b1_inv = next(i for i in plan_p9.arm_invocations if i.arm_id == "Arm_B1")
    b2_inv = next(i for i in plan_p9.arm_invocations if i.arm_id == "Arm_B2")
    b1_inv.out_path.parent.mkdir(parents=True, exist_ok=True)
    b1_inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(big_arm_b1_vcf, b1_inv.out_path)
    shutil.copy2(Path(f"{big_arm_b1_vcf}.tbi"), Path(f"{b1_inv.out_path}.tbi"))
    b1_inv.stats_json_path.write_text('{"cpu_seconds": 10.0, "max_rss_kb": 128000}\n', encoding="utf-8")

    shutil.copy2(small_arm_b2_vcf, b2_inv.out_path)
    shutil.copy2(Path(f"{small_arm_b2_vcf}.tbi"), Path(f"{b2_inv.out_path}.tbi"))
    b2_inv.stats_json_path.write_text('{"cpu_seconds": 8.0, "max_rss_kb": 64000}\n', encoding="utf-8")

    ev_unit = dataclasses.replace(
        plan_p9.evaluation_units[0],
        truth_vcf=truth_vcf,
        eval_bed=eval_bed,
        enable_phase_compare=True,
    )

    rtg_calls: list[str] = []
    aardvark_compare_calls: list[str] = []
    aardvark_phase_calls: list[str] = []

    def fake_eval_runner(cmd, **kw):
        c_list = [str(x) for x in cmd]
        if "vcfeval" in c_list:
            od = Path(c_list[c_list.index("-o") + 1])
            rtg_calls.append(od.name)
            od.mkdir(parents=True, exist_ok=True)
            (od / "summary.txt").write_text(
                "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
                "---------------------------------------------------------------------------------------------------\n"
                "None                       2              2          0          0     1.0000       1.0000     1.0000\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        if "aardvark" in Path(c_list[0]).name and "compare" in c_list:
            lbl = c_list[c_list.index("--compare-label") + 1]
            aardvark_compare_calls.append(lbl)
            od = Path(c_list[c_list.index("--output-dir") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "summary.tsv").write_text(
                "##aardvark_version 1.3.0\n"
                "comparison\tregion_label\tvariant_type\ttruth_total\ttruth_tp\ttruth_fn\t"
                "query_total\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\n"
                "GT\tALL\tALL\t2\t2\t0\t2\t2\t0\t1.0000\t1.0000\t1.0000\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        if "aardvark" in Path(c_list[0]).name and "phase-compare" in c_list:
            od = Path(c_list[c_list.index("--output-dir") + 1])
            aardvark_phase_calls.append(od.name)
            od.mkdir(parents=True, exist_ok=True)
            (od / "phase_summary.tsv").write_text(
                "##aardvark_version 1.3.0\nregion_label\tmetric_f1\nALL\t1.0000\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        return subprocess.run(c_list, **kw)

    guard_env = {
        **os.environ,
        "STUDY_CACHE_DIR": str(scoped_tmp_dir),
        "PATH": f"{Path(DEFAULT_CACHE_DIR) / 'conda-cli' / 'bin'}:{os.environ.get('PATH', '')}",
        AARDVARK_MAX_VCF_BYTES_ENV_VAR: str(threshold_between),
    }

    # 4a. On 32 GiB host (w09_p9): Arm_B1 (> threshold) skips aardvark compare & phase-compare;
    #     Arm_B2 (<= threshold) runs BOTH rtg and aardvark!
    capsys.readouterr()
    res_32g = _evaluate_and_extract_unit(
        ev_unit,
        results_dir=plan_p9.results_dir,
        study_root=scoped_tmp_dir,
        env=guard_env,
        eval_runner=fake_eval_runner,
        mem_total_bytes_fn=lambda: 32 * 1024**3,
    )
    out_32g = capsys.readouterr().out
    assert res_32g["evaluated_arms"] == 2
    assert "[eval] SKIP-AARDVARK-MEM-GUARD arm=Arm_B1" in out_32g
    assert "[eval] SKIP-AARDVARK-MEM-GUARD arm=Arm_B2" not in out_32g
    assert len(rtg_calls) == 2  # RTG ran for BOTH Arm_B1 and Arm_B2!
    assert aardvark_compare_calls == ["C11-D2.Arm_B2"]  # ZERO aardvark compare on Arm_B1!
    assert len(aardvark_phase_calls) == 1 and aardvark_phase_calls[0].endswith(".Arm_B2")

    c11_dir = plan_p9.results_dir / "C11"
    b1_quads = json.loads(next(c11_dir.glob("*.Arm_B1.quadrants.json")).read_text(encoding="utf-8"))
    b2_quads = json.loads(next(c11_dir.glob("*.Arm_B2.quadrants.json")).read_text(encoding="utf-8"))
    assert b1_quads["quadrants"]["tp_baseline"] == 2
    assert b1_quads["quadrants"]["fp"] == 0
    assert b1_quads["quadrants"]["fn"] == 0
    assert b1_quads["f1"] == pytest.approx(1.0)
    assert b1_quads["aardvark_summary_rows"] == []
    assert b1_quads["aardvark_skipped_reason"] is not None
    assert "vcf_bytes=" in b1_quads["aardvark_skipped_reason"]
    b1_sum_rows = confusion_eval.parse_aardvark_summary_tsv(next(c11_dir.glob("*.Arm_B1.summary.tsv")))
    assert len(b1_sum_rows) == 1
    assert b1_sum_rows[0]["comparison"] == "GT" and b1_sum_rows[0]["truth_tp"] == 2

    assert len(b2_quads["aardvark_summary_rows"]) == 1
    assert b2_quads["aardvark_skipped_reason"] is None

    # Resume check under subprocess.run on 32 GiB host: Arm_B1 (without phase_summary.tsv!) STILL hits RESUME-SKIP
    capsys.readouterr()
    _evaluate_and_extract_unit(
        ev_unit,
        results_dir=plan_p9.results_dir,
        study_root=scoped_tmp_dir,
        env=guard_env,
        eval_runner=subprocess.run,
        mem_total_bytes_fn=lambda: 32 * 1024**3,
    )
    resume_out = capsys.readouterr().out
    assert "[eval] RESUME-SKIP complete arm=Arm_B1" in resume_out
    assert "[eval] RESUME-SKIP complete arm=Arm_B2" in resume_out

    # 4b. On 64 GiB host (> 36 GiB): Arm_B1 (> threshold) is NOT skipped — aardvark compare runs normally!
    aardvark_compare_calls.clear()
    results_64g = scoped_tmp_dir / "results_64g"
    capsys.readouterr()
    _evaluate_and_extract_unit(
        ev_unit,
        results_dir=results_64g,
        study_root=scoped_tmp_dir,
        env=guard_env,
        eval_runner=fake_eval_runner,
        mem_total_bytes_fn=lambda: 64 * 1024**3,
    )
    out_64g = capsys.readouterr().out
    assert "[eval] SKIP-AARDVARK-MEM-GUARD" not in out_64g
    assert sorted(aardvark_compare_calls) == ["C11-D2.Arm_B1", "C11-D2.Arm_B2"]
    b1_quads_64g = json.loads(
        next((results_64g / "C11").glob("*.Arm_B1.quadrants.json")).read_text(encoding="utf-8")
    )
    assert len(b1_quads_64g["aardvark_summary_rows"]) == 1
    assert b1_quads_64g["aardvark_skipped_reason"] is None

    # 5. Direct evaluate_unit_arms call also enforces should_skip_aardvark_low_ram when aardvark_summary_tsv passed
    fake_av_tsv = scoped_tmp_dir / "should_be_ignored_on_low_ram.tsv"
    fake_av_tsv.write_text(
        "##aardvark_version 1.3.0\n"
        "comparison\tregion_label\tvariant_type\ttruth_total\ttruth_tp\ttruth_fn\t"
        "query_total\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\n"
        "GT\tALL\tALL\t2\t0\t2\t99\t0\t99\t0.0000\t0.0000\t0.0000\n",
        encoding="utf-8",
    )
    direct_res = evaluate_unit_arms(
        ev_unit.cohort,
        b1_inv,
        eval_bed=eval_bed,
        out_dir=scoped_tmp_dir / "direct_eval_low_ram",
        truth_vcf=truth_vcf,
        aardvark_summary_tsv=fake_av_tsv,
        mem_total_bytes_fn=lambda: 32 * 1024**3,
        env={AARDVARK_MAX_VCF_BYTES_ENV_VAR: str(threshold_between)},
    )
    assert direct_res.aardvark_summary_rows == []
    assert direct_res.aardvark_skipped_reason is not None
    assert direct_res.quadrants["tp_baseline"] == 2
    assert direct_res.quadrants["fp"] == 0
