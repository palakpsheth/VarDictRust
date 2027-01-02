#!/usr/bin/env python3
"""
Red-Green TDD suite for lib/golden_fixture_harvester.py & lib/promote_to_repo_tests.py (Task A4):
1. G1 Native 2-pass QNAME / mate / SA:Z / UMI (MI/UG) closure on real BAMs:
   - TumorA.StrongLOH.chr21.bam SA:Z supplementary alignment closure (>600 bp away).
   - 172T_S8.final.chr1_sliced_SOOBE.bam MI consensus molecule closure.
2. G2 SliceEquivalenceGate: harvested mini-BAM matches full BAM via harness/compare_vcf.py.
3. G3 Switch 50 seam check: 100 kbp == --tile-size 10000000 on TumorA.StrongLOH.chr21.bam
   21:10996820-11185556 (188.7 kbp > 100 kbp).
4. G4 Switch 49 bcftools norm 0-warning check (plus negative fail-closed REF-mismatch test).
5. HarvestManifest SHA-256 verification + fail-closed CheckpointLedger HARVESTED marking
   integrating cleanly with lib/cohort_stager.is_pod_completed_and_harvested.
6. promote_golden_case(...) tested strictly in an isolated scratch git repo copy under
   $CACHE/tmp: appends golden/PROVENANCE, runs live confusion_ratchet.py --check-portable
   and --verify-git-monotonic origin/main, rejects/rolls back monotonic tampering, and
   NEVER touches live golden/.
"""

from __future__ import annotations

import hashlib
import json
import os
import pathlib
import shutil
import subprocess
import uuid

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
BAM_MRE11A = VJ_BAMS_DIR / "MRE11a.bam"
FA_GRCH37 = VJ_FASTAS_DIR / "GRCh37.fa"
BED_S7 = REPO_ROOT / "harness" / "slices" / "s7.bed"
BAM_STRONGLOH_T = VJ_BAMS_DIR / "TumorA.StrongLOH.chr21.bam"
FA_HG1K = VJ_FASTAS_DIR / "hg1k.fa"

from lib.cohort_stager import is_pod_completed_and_harvested, record_pod_completed  # noqa: E402
from lib.resource_governor import CheckpointLedger  # noqa: E402

# Targets under test (Red phase fails before modules exist)
from lib.golden_fixture_harvester import (  # noqa: E402
    HarvestCase,
    HarvestManifest,
    SliceEquivalenceResult,
    Switch49NormResult,
    Switch50SeamResult,
    extract_closed_locus_bam,
    harvest_pod_goldens_and_fixtures,
    verify_slice_equivalence,
    verify_switch49_bcftools_norm,
    verify_switch50_tile_seam,
)
from lib.promote_to_repo_tests import (  # noqa: E402
    PromotionReceipt,
    promote_golden_case,
)


def _sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@pytest.fixture
def media_tmp_dir(tmp_path: pathlib.Path) -> pathlib.Path:
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        d = resolved / "work"
        d.mkdir(parents=True, exist_ok=True)
        return d
    fallback = STUDY_CACHE_DIR / "tmp" / f"pytest_a4_gh_{uuid.uuid4().hex[:10]}"
    fallback.mkdir(parents=True, exist_ok=True)
    return fallback


def _create_scratch_repo_copy(scratch_root: pathlib.Path) -> pathlib.Path:
    """Create a self-contained scratch git repo copy for promote_golden_case testing."""
    scratch_root.mkdir(parents=True, exist_ok=True)
    (scratch_root / "golden").mkdir(parents=True, exist_ok=True)
    (scratch_root / "harness" / "ratchets").mkdir(parents=True, exist_ok=True)
    (scratch_root / "fixtures").mkdir(parents=True, exist_ok=True)

    shutil.copy2(REPO_ROOT / "golden" / "PROVENANCE", scratch_root / "golden" / "PROVENANCE")
    shutil.copy2(REPO_ROOT / "harness" / "confusion_ratchet.py", scratch_root / "harness" / "confusion_ratchet.py")
    shutil.copy2(
        REPO_ROOT / "harness" / "ratchets" / "portable_confusion_ratchet.json",
        scratch_root / "harness" / "ratchets" / "portable_confusion_ratchet.json",
    )
    shutil.copy2(
        REPO_ROOT / "harness" / "ratchets" / "rwd_clinical_confusion_ratchet.json",
        scratch_root / "harness" / "ratchets" / "rwd_clinical_confusion_ratchet.json",
    )
    # Symlink read-only testdata assets so --check-portable runs live (<5s) without duplicating BAMs
    os.symlink(REPO_ROOT / "VarDictJava", scratch_root / "VarDictJava")
    os.symlink(REPO_ROOT / "fixtures" / "v120", scratch_root / "fixtures" / "v120")

    subprocess.run(["git", "-C", str(scratch_root), "init", "-q"], check=True)
    subprocess.run(["git", "-C", str(scratch_root), "config", "user.name", "Study Test"], check=True)
    subprocess.run(["git", "-C", str(scratch_root), "config", "user.email", "study@test.local"], check=True)
    subprocess.run(
        [
            "git",
            "-C",
            str(scratch_root),
            "add",
            "golden/PROVENANCE",
            "harness/confusion_ratchet.py",
            "harness/ratchets/portable_confusion_ratchet.json",
            "harness/ratchets/rwd_clinical_confusion_ratchet.json",
        ],
        check=True,
    )
    subprocess.run(["git", "-C", str(scratch_root), "commit", "-q", "-m", "seed scratch repo"], check=True)
    head_sha = subprocess.check_output(
        ["git", "-C", str(scratch_root), "rev-parse", "HEAD"], text=True
    ).strip()
    subprocess.run(
        ["git", "-C", str(scratch_root), "update-ref", "refs/remotes/origin/main", head_sha],
        check=True,
    )
    return scratch_root


def test_g1_2pass_qname_mate_sa_and_umi_closure_on_real_bams(
    media_tmp_dir: pathlib.Path,
) -> None:
    """
    1. On TumorA.StrongLOH.chr21.bam around 21:11036730-11036840 (narrow pad_bp=50):
       Real read ST-E00106:445:H7JN5CCXY:1:1101:4706:12912 has SA:Z:21,11036119,+,47M101S,48,0;
       over 600 bp upstream. Pass 2 MUST rescue that supplementary record into the closed BAM.
    2. On 172T_S8.final.chr1_sliced_SOOBE.bam around 1:11182180-11182185 (pad_bp=10):
       Pass 2 MUST close all touched MI consensus families completely.
    """
    out_sa_bam = media_tmp_dir / "strongloh_sa_closed.bam"
    sa_stats = extract_closed_locus_bam(
        source_path=BAM_STRONGLOH_T,
        out_bam=out_sa_bam,
        chrom="21",
        start0=11036730,
        end0=11036840,
        pad_bp=50,
    )
    assert out_sa_bam.is_file()
    assert pathlib.Path(f"{out_sa_bam}.bai").is_file()
    assert sa_stats["sa_rescued_reads"] >= 1

    with pysam.AlignmentFile(out_sa_bam, "rb") as af:
        q4706 = [r for r in af.fetch(until_eof=True) if r.query_name == "ST-E00106:445:H7JN5CCXY:1:1101:4706:12912"]
    assert any(r.is_supplementary and r.reference_start == 11036118 for r in q4706)
    assert any((not r.is_supplementary) and r.reference_start == 11036736 for r in q4706)

    # MI UMI closure on real 172T_S8
    out_umi_bam = media_tmp_dir / "172T_S8_umi_closed.bam"
    umi_stats = extract_closed_locus_bam(
        source_path=BAM_172T_S8,
        out_bam=out_umi_bam,
        chrom="1",
        start0=11182180,
        end0=11182185,
        pad_bp=10,
    )
    assert out_umi_bam.is_file()
    assert umi_stats["umi_family_count"] > 0

    with pysam.AlignmentFile(out_umi_bam, "rb") as closed_af:
        closed_recs = list(closed_af.fetch(until_eof=True))
    closed_mis = {str(r.get_tag("MI")) for r in closed_recs if r.has_tag("MI")}
    with pysam.AlignmentFile(BAM_172T_S8, "rb") as full_af:
        expected_mi_reads = sum(
            1 for r in full_af.fetch(until_eof=True) if r.has_tag("MI") and str(r.get_tag("MI")) in closed_mis
        )
    assert len(closed_recs) == expected_mi_reads


def test_harvest_pod_g1_g4_all_gates_pass_and_marks_ledger_harvested(
    media_tmp_dir: pathlib.Path,
) -> None:
    """
    End-to-end G1-G4 harvest across real BAMs:
    - TumorA.StrongLOH.chr21.bam + hg1k.fa 21:10996820-11185556 (Switch 50 100k == 10m + Switch 49)
    - HardClipInSV.S2.clipped.bam + hg19.fa chr7:1855769-1856455 (G1 + G2 + G4)
    - MRE11a.bam + GRCh37.fa + harness/slices/s7.bed amplicon (G1 + G2 + G4)
    Verifies SHA-256 manifest integrity and marks P1 HARVESTED in CheckpointLedger.
    """
    ledger = CheckpointLedger(media_tmp_dir / "ledger.jsonl")
    record_pod_completed(ledger, "P1")
    assert is_pod_completed_and_harvested(ledger, "P1") is False

    cases = [
        HarvestCase(
            case_id="strongloh_chr21_sw50",
            source_bam=BAM_STRONGLOH_T,
            ref_fa=FA_HG1K,
            chrom="21",
            start0=10996819,
            end0=11185556,
            sample_name="StrongLOH_T",
            region="21:10996820-11185556",
            extra_args=("--compat=off", "-f", "0.01"),
            check_switch50=True,
            check_switch49=True,
        ),
        HarvestCase(
            case_id="hardclip_insv_chr7",
            source_bam=BAM_HARDCLIP_SV,
            ref_fa=FA_HG19,
            chrom="chr7",
            start0=1855768,
            end0=1856455,
            sample_name="HardClipSV",
            region="chr7:1855769-1856455",
            extra_args=("--compat=off", "-f", "0.001"),
            check_switch50=False,
            check_switch49=True,
        ),
        HarvestCase(
            case_id="mre11a_amplicon_s7",
            source_bam=BAM_MRE11A,
            ref_fa=FA_GRCH37,
            chrom="11",
            start0=94153227,
            end0=94153388,
            sample_name="MRE11a",
            bed_path=BED_S7,
            extra_args=("--compat=off", "-a", "10:0.95", "-z", "-c", "1", "-S", "2", "-E", "3", "-g", "4", "-f", "0.001"),
            check_switch50=False,
            check_switch49=True,
        ),
    ]

    manifest = harvest_pod_goldens_and_fixtures(
        pod_id="P1",
        cache_dir=STUDY_CACHE_DIR,
        cases=cases,
        out_dir=media_tmp_dir / "harvest_p1",
        ledger=ledger,
        vardictrust_bin=READONLY_BIN,
    )
    assert isinstance(manifest, HarvestManifest)
    assert manifest.pod_id == "P1"
    assert manifest.all_gates_passed is True
    assert manifest.marked_harvested is True
    assert manifest.manifest_path.is_file()

    # Switch 50 seam equivalence (100 kbp == --tile-size 10000000) verified on 188.7 kbp real BAM
    sw50 = manifest.switch50_results["strongloh_chr21_sw50"]
    assert sw50["passed"] is True
    assert sw50["tiled_variant_count"] == sw50["untiled_variant_count"] == 221

    # Switch 49 bcftools norm 0 warnings across all 3 harvested cases
    for cid in ("strongloh_chr21_sw50", "hardclip_insv_chr7", "mre11a_amplicon_s7"):
        assert manifest.slice_equivalence_results[cid]["passed"] is True
        assert manifest.switch49_results[cid]["passed"] is True
        assert manifest.switch49_results[cid]["warning_count"] == 0

    # Every artifact in harvest_manifest.json has valid 64-hex SHA-256 matching bytes on disk
    disk_manifest = json.loads(manifest.manifest_path.read_text(encoding="utf-8"))
    assert len(disk_manifest["artifacts"]) >= 6
    for art in disk_manifest["artifacts"]:
        ap = pathlib.Path(art["path"])
        assert ap.is_file()
        assert len(art["sha256"]) == 64
        assert _sha256(ap) == art["sha256"]

    # CheckpointLedger now unlocks COMPLETED && HARVESTED for P1
    assert is_pod_completed_and_harvested(ledger, "P1") is True

    # Second call with identical cases & binary hits case_harvest_receipt.json resume-skip
    for cid in ("strongloh_chr21_sw50", "hardclip_insv_chr7", "mre11a_amplicon_s7"):
        assert (media_tmp_dir / "harvest_p1" / cid / "case_harvest_receipt.json").is_file()
    import lib.golden_fixture_harvester as gh

    orig_extract = gh.extract_closed_locus_bam
    gh.extract_closed_locus_bam = lambda *a, **kw: (_ for _ in ()).throw(AssertionError("should resume-skip"))  # type: ignore[assignment]
    try:
        resumed = harvest_pod_goldens_and_fixtures(
            pod_id="P1",
            cache_dir=STUDY_CACHE_DIR,
            cases=cases,
            out_dir=media_tmp_dir / "harvest_p1",
            ledger=ledger,
            vardictrust_bin=READONLY_BIN,
        )
        assert resumed.all_gates_passed is True
        assert resumed.switch50_results["strongloh_chr21_sw50"]["passed"] is True
    finally:
        gh.extract_closed_locus_bam = orig_extract  # type: ignore[assignment]


def test_switch49_and_harvest_fail_closed_never_marks_harvested(
    media_tmp_dir: pathlib.Path,
) -> None:
    """
    A VCF with a REF base mismatch triggers a bcftools norm warning -> Switch 49 FAILS,
    and harvest_pod_goldens_and_fixtures MUST NOT mark HARVESTED in CheckpointLedger.
    """
    bad_vcf = media_tmp_dir / "bad_ref_mismatch.vcf"
    bad_vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##contig=<ID=1,length=248956422>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                # True reference base at hs38DH 1:11182181 is A; declaring T forces REF_MISMATCH warning
                "1\t11182181\t.\tT\tG\t60\tPASS\t.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    sw49 = verify_switch49_bcftools_norm(bad_vcf, FA_HS38DH, out_norm_vcf=media_tmp_dir / "bad.norm.vcf")
    assert isinstance(sw49, Switch49NormResult)
    assert sw49.passed is False
    assert sw49.warning_count >= 1

    # Fail-closed harvest when SliceEquivalenceGate detects a deliberate mismatch
    ledger = CheckpointLedger(media_tmp_dir / "ledger_fail.jsonl")
    record_pod_completed(ledger, "P2")
    with pytest.raises(RuntimeError):
        harvest_pod_goldens_and_fixtures(
            pod_id="P2",
            cache_dir=STUDY_CACHE_DIR,
            cases=[
                HarvestCase(
                    case_id="bad_nonexistent_region",
                    source_bam=BAM_172T_S8,
                    ref_fa=FA_HS38DH,
                    chrom="1",
                    start0=11182180,
                    end0=11182185,
                    sample_name="bad",
                    region="1:11182015-11182232",
                    extra_args=("--compat=off",),
                    # Pre-supplied bad VCF fails Switch 49 fail-closed
                    extra_vcf_to_norm=bad_vcf,
                    check_switch49=True,
                )
            ],
            out_dir=media_tmp_dir / "harvest_p2_fail",
            ledger=ledger,
            vardictrust_bin=READONLY_BIN,
            strict=True,
        )
    assert is_pod_completed_and_harvested(ledger, "P2") is False


def test_promote_golden_case_in_scratch_repo_and_never_edits_live_golden(
    media_tmp_dir: pathlib.Path,
) -> None:
    """
    Test promote_golden_case(...) strictly inside a scratch git repo copy under $CACHE/tmp:
    - Appends structured provenance + 64-hex SHA-256s to scratch_repo/golden/PROVENANCE.
    - Runs live harness/confusion_ratchet.py --check-portable AND --verify-git-monotonic origin/main.
    - Fails closed and rolls back if a ratchet quadrant is illegally loosened.
    - Live worktree golden/PROVENANCE SHA-256 is 100% unchanged.
    """
    live_prov = REPO_ROOT / "golden" / "PROVENANCE"
    live_prov_sha_before = _sha256(live_prov)

    scratch_repo = _create_scratch_repo_copy(media_tmp_dir / "scratch_repo")

    # Harvest a real closed fixture from 172T_S8 to promote
    harvested_bam = media_tmp_dir / "172T_S8_promoted.bam"
    extract_closed_locus_bam(
        source_path=BAM_172T_S8,
        out_bam=harvested_bam,
        chrom="1",
        start0=11182050,
        end0=11182200,
        pad_bp=50,
    )
    harvested_bai = pathlib.Path(f"{harvested_bam}.bai")

    orig_scratch_prov = (scratch_repo / "golden" / "PROVENANCE").read_text(encoding="utf-8")

    receipt = promote_golden_case(
        case_id="clinical_v2_172t_s8_spe_mi",
        repo_root=scratch_repo,
        fixture_files=[harvested_bam, harvested_bai],
        source_dataset="VarDictJava/172T_S8.final.chr1_sliced_SOOBE.bam",
        region="1:11182050-11182200",
        rationale="Real SPE MI consensus locus regression fixture (1:11182181 A>G)",
        command_line="vardictrust -G hs38DH.fa -b 172T_S8_promoted.bam -N 172T_S8 -R 1:11182050-11182200 --compat=off",
        base_ref="origin/main",
        vardictrust_bin=READONLY_BIN,
    )
    assert isinstance(receipt, PromotionReceipt)
    assert receipt.passed is True
    assert receipt.check_portable_passed is True
    assert receipt.verify_git_monotonic_passed is True
    assert "PASS confusion_ratchet --check-portable" in receipt.check_portable_stdout
    assert "PASS confusion_ratchet --verify-git-monotonic origin/main" in receipt.verify_git_monotonic_stdout

    updated_prov = (scratch_repo / "golden" / "PROVENANCE").read_text(encoding="utf-8")
    assert updated_prov.startswith(orig_scratch_prov)
    assert "clinical_v2_172t_s8_spe_mi" in updated_prov
    assert _sha256(harvested_bam) in updated_prov
    assert _sha256(harvested_bai) in updated_prov

    # Negative fail-closed test: illegally loosen a portable ratchet floor -> must fail & roll back
    ratchet_file = scratch_repo / "harness" / "ratchets" / "portable_confusion_ratchet.json"
    tampered = json.loads(ratchet_file.read_text(encoding="utf-8"))
    # Pick an active monotonic cell and loosen tp_baseline downward
    active_cid = next(
        cid for cid, cell in tampered["cells"].items() if cell.get("lock_policy") == "monotonic" and cell["quadrants"].get("tp_baseline", 0) > 0
    )
    tampered["cells"][active_cid]["quadrants"]["tp_baseline"] -= 1
    ratchet_file.write_text(json.dumps(tampered, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    prov_before_bad = (scratch_repo / "golden" / "PROVENANCE").read_text(encoding="utf-8")
    with pytest.raises(RuntimeError, match="verify-git-monotonic"):
        promote_golden_case(
            case_id="clinical_v2_should_rollback",
            repo_root=scratch_repo,
            fixture_files=[harvested_bam],
            source_dataset="VarDictJava/172T_S8",
            region="1:11182050-11182200",
            rationale="Tampered ratchet must fail closed and roll back",
            command_line="vardictrust --compat=off",
            base_ref="origin/main",
            vardictrust_bin=READONLY_BIN,
            rollback_on_failure=True,
        )
    # Rolled back cleanly
    assert (scratch_repo / "golden" / "PROVENANCE").read_text(encoding="utf-8") == prov_before_bad
    assert not (scratch_repo / "fixtures" / "clinical_v2" / "clinical_v2_should_rollback").exists()

    # Live repo golden/PROVENANCE MUST be 100% untouched
    assert _sha256(live_prov) == live_prov_sha_before


def test_g1_preserves_source_tie_order_at_identical_start(
    media_tmp_dir: pathlib.Path,
) -> None:
    """
    Regression test for C15-D3 (HG008 Revio HiFi chr1:30923 G>T QSTD 1.3 vs 1.2):
    when multiple reads share identical (reference_id, reference_start),
    `extract_closed_locus_bam` MUST preserve the source BAM/CRAM's exact tie order
    instead of lexicographically re-sorting by (query_name, flag), which otherwise
    perturbs Welford f64 rounding across exact 0.5-midpoint boundaries.
    """
    out_bam = media_tmp_dir / "172T_S8_tie_order.bam"
    extract_closed_locus_bam(
        source_path=BAM_172T_S8,
        out_bam=out_bam,
        chrom="1",
        start0=11182050,
        end0=11182200,
        pad_bp=50,
    )
    with pysam.AlignmentFile(BAM_172T_S8, "rb") as src_af:
        src_order = [
            (r.reference_id, r.reference_start, r.query_name, r.flag)
            for r in src_af.fetch("1", 11182000, 11182250)
        ]
    with pysam.AlignmentFile(out_bam, "rb") as dst_af:
        dst_order = [
            (r.reference_id, r.reference_start, r.query_name, r.flag)
            for r in dst_af.fetch("1", 11182000, 11182250)
        ]
    # Confirm real BAM contains tied-start reads whose source order is NOT sorted by qname
    by_pos: dict[tuple[int, int], list[str]] = {}
    for rid, rpos, qn, _fl in src_order:
        by_pos.setdefault((rid, rpos), []).append(qn or "")
    assert any(len(qns) > 1 and qns != sorted(qns) for qns in by_pos.values()), (
        "Expected real tied-start reads with non-lexicographic source order"
    )
    assert dst_order == src_order


def _build_offref_alt_and_decoy_cram_fixture(
    work_dir: pathlib.Path,
) -> tuple[pathlib.Path, pathlib.Path, pathlib.Path]:
    """
    Build a coordinate-sorted indexed CRAM (`src.cram` + `.crai`) encoded against a full
    reference (`chr12`, `chr2`, `chr12_GL877875v1_alt`, `HLA-A*01:01:01:01`, `chrUn_decoy1`)
    paired with a subset calling reference (`subset_ref.fa` resembling `GRCh38_GIABv3.fasta`)
    where:
      - `chr12` and `chr2` match identically,
      - `chr12_GL877875v1_alt` and `HLA-A*01:01:01:01` are ABSENT from `subset_ref.fa`, and
      - `chrUn_decoy1` is present in `subset_ref.fa` with a mismatched sequence/MD5 so
        htslib `cram_decode_slice` raises `OSError: truncated file` when decoded.
    """
    work_dir.mkdir(parents=True, exist_ok=True)
    seq_chr12 = "ACGTACGTAC" * 200
    seq_chr2 = "TTAACCGGTT" * 200
    seq_alt = "GCTAGCTAGC" * 200
    seq_hla = "CGTACGTACG" * 200
    seq_decoy_cram = "CCGGTTAACC" * 200
    seq_decoy_mismatch = "AAAAAAAAAA" * 200

    full_fa = work_dir / "full_1000g_ref.fa"
    subset_fa = work_dir / "subset_giab_ref.fa"
    full_fa.write_text(
        f">chr12\n{seq_chr12}\n"
        f">chr2\n{seq_chr2}\n"
        f">chr12_GL877875v1_alt\n{seq_alt}\n"
        f">HLA-A*01:01:01:01\n{seq_hla}\n"
        f">chrUn_decoy1\n{seq_decoy_cram}\n",
        encoding="utf-8",
    )
    subset_fa.write_text(
        f">chr12\n{seq_chr12}\n"
        f">chr2\n{seq_chr2}\n"
        f">chrUn_decoy1\n{seq_decoy_mismatch}\n",
        encoding="utf-8",
    )
    pysam.faidx(str(full_fa))
    pysam.faidx(str(subset_fa))

    hdr = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr12", "LN": 2000},
            {"SN": "chr2", "LN": 2000},
            {"SN": "chr12_GL877875v1_alt", "LN": 2000},
            {"SN": "HLA-A*01:01:01:01", "LN": 2000},
            {"SN": "chrUn_decoy1", "LN": 2000},
        ],
    }

    # Variant at chr12:551 (0-based 550): A -> G
    assert seq_chr12[550] == "A"
    var_seq = seq_chr12[500:550] + "G" + seq_chr12[551:600]
    wt_seq = seq_chr12[500:600]

    # (rid, pos0, qname, flag, seq, next_rid, next_pos0, sa_tag)
    raw_rows: list[tuple[int, int, str, int, str, int, int, str | None]] = []
    # 6 seed reads on chr12 with in-reference paired mates on chr2
    for idx in range(6):
        qn = f"pair_inref_{idx}"
        raw_rows.append((0, 500, qn, 99, var_seq if idx < 4 else wt_seq, 1, 800 + idx, None))
        raw_rows.append((1, 800 + idx, qn, 147, seq_chr2[800 + idx : 900 + idx], 0, 500, None))

    # 1 seed read on chr12 with an in-reference SA:Z supplementary read on chr2
    raw_rows.append((0, 502, "split_inref_chr2", 0, var_seq, -1, -1, "chr2,1201,+,100M,60,0;"))
    raw_rows.append((1, 1200, "split_inref_chr2", 2048, seq_chr2[1200:1300], -1, -1, "chr12,503,+,100M,60,0;"))

    # Seed read on chr12 whose paired mate points to chr12_GL877875v1_alt and SA:Z points
    # to both chr12_GL877875v1_alt and HLA-A*01:01:01:01 (both absent from subset_fa)
    raw_rows.append(
        (
            0,
            504,
            "pair_offref_alt_hla",
            99,
            var_seq,
            2,
            400,
            "chr12_GL877875v1_alt,401,+,100M,60,0;HLA-A*01:01:01:01,301,+,100M,60,0;",
        )
    )
    raw_rows.append((2, 400, "pair_offref_alt_hla", 147, seq_alt[400:500], 0, 504, None))
    raw_rows.append((3, 300, "pair_offref_alt_hla", 2048, seq_hla[300:400], -1, -1, None))

    # Seed read on chr12 whose paired mate sits on chrUn_decoy1 (present in subset_fa with MD5 mismatch)
    raw_rows.append((0, 506, "pair_unreadable_decoy", 99, wt_seq, 4, 600, None))
    raw_rows.append((4, 600, "pair_unreadable_decoy", 147, seq_decoy_cram[600:700], 0, 506, None))

    raw_rows.sort(key=lambda item: (item[0], item[1]))
    tmp_bam = work_dir / "na12878_alt_decoy.src.bam"
    with pysam.AlignmentFile(str(tmp_bam), "wb", header=hdr) as bam_out:
        for rid, pos0, qn, flg, seq, nrid, npos0, sa_val in raw_rows:
            seg = pysam.AlignedSegment(bam_out.header)
            seg.query_name = qn
            seg.flag = flg
            seg.reference_id = rid
            seg.reference_start = pos0
            seg.mapping_quality = 60
            seg.cigar = ((0, len(seq)),)
            seg.query_sequence = seq
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            seg.next_reference_id = nrid
            seg.next_reference_start = npos0
            if sa_val is not None:
                seg.set_tag("SA", sa_val, value_type="Z")
            bam_out.write(seg)

    from lib.confusion_eval import _build_tool_env, _find_tool

    tool_env = _build_tool_env()
    samtools = _find_tool("samtools", tool_env)
    cram_path = work_dir / "na12878_alt_decoy.cram"
    subprocess.run(
        [
            samtools,
            "view",
            "-T",
            str(full_fa),
            "-O",
            "cram,version=3.0,multi_seq_per_slice=0,embed_ref=0,no_ref=0",
            "--write-index",
            "-o",
            str(cram_path),
            str(tmp_bam),
        ],
        env=tool_env,
        check=True,
    )
    return cram_path, full_fa, subset_fa


def test_cram_skips_missing_ref_alt_windows_and_unreadable_offseed_decoys(
    media_tmp_dir: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Regression test for w01b_p3 (`P3_C12D2_NA12878_1000G_cram`):
    (a) CRAM with paired mate / `SA:Z` targets on contigs missing from `ref_fa`
        (`chr12_GL877875v1_alt`, `HLA-A*01:01:01:01`) skips those windows cleanly,
        preserves all seed reads + in-reference `chr2` mates/`SA:Z` reads, reports
        `skipped_missing_ref_windows > 0` and sorted `skipped_missing_ref_contigs`,
        handles `OSError` on off-seed MD5-mismatched decoy mate slices via
        `skipped_unreadable_mate_windows`, and passes G2 `SliceEquivalenceGate`.
    (b) Missing seed contig (`chrom='chr12_GL877875v1_alt'`) raises a clear `ValueError`,
        and `OSError` on the seed contig itself (`chrom='chrUn_decoy1'`) is NEVER swallowed.
    """
    monkeypatch.setenv("REF_PATH", ":")
    monkeypatch.setenv("REF_CACHE", "")

    cram_path, _full_fa, subset_fa = _build_offref_alt_and_decoy_cram_fixture(
        media_tmp_dir / "cram_alt_fixture"
    )

    # Also test unindexed FASTA fallback (no pre-existing .fai) alongside indexed subset_fa
    unindexed_fa = media_tmp_dir / "cram_alt_fixture" / "unindexed_subset.fa"
    shutil.copy2(subset_fa, unindexed_fa)
    assert not pathlib.Path(f"{unindexed_fa}.fai").exists()

    closed_bam = media_tmp_dir / "cram_alt_fixture" / "chr12_closed.bam"
    cstats = extract_closed_locus_bam(
        source_path=cram_path,
        out_bam=closed_bam,
        chrom="chr12",
        start0=490,
        end0=610,
        ref_fa=unindexed_fa,
        pad_bp=50,
    )
    assert closed_bam.is_file()
    assert pathlib.Path(f"{closed_bam}.bai").is_file()

    # 9 seed reads on chr12 + 6 rescued chr2 mates + 1 rescued chr2 SA supplementary = 16 closed reads
    assert cstats["seed_reads"] == 9
    assert cstats["mate_rescued_reads"] == 6
    assert cstats["sa_rescued_reads"] == 1
    assert cstats["closed_reads"] == 16
    assert cstats["skipped_missing_ref_windows"] == 3
    assert cstats["skipped_missing_ref_contigs"] == [
        "HLA-A*01:01:01:01",
        "chr12_GL877875v1_alt",
    ]
    assert cstats["skipped_unreadable_mate_windows"] == 1

    with pysam.AlignmentFile(str(closed_bam), "rb") as closed_af:
        harvested = list(closed_af.fetch(until_eof=True))
    harvested_qnames_by_ctg = {(r.reference_name, r.query_name, r.is_supplementary) for r in harvested}
    assert ("chr12", "pair_offref_alt_hla", False) in harvested_qnames_by_ctg
    assert ("chr12", "pair_unreadable_decoy", False) in harvested_qnames_by_ctg
    assert ("chr2", "split_inref_chr2", True) in harvested_qnames_by_ctg
    for idx in range(6):
        assert ("chr12", f"pair_inref_{idx}", False) in harvested_qnames_by_ctg
        assert ("chr2", f"pair_inref_{idx}", False) in harvested_qnames_by_ctg
    assert all(r.reference_name in {"chr12", "chr2"} for r in harvested)

    # G2 SliceEquivalenceGate remains 100% intact and passes against full CRAM
    eq_res = verify_slice_equivalence(
        source_bam=cram_path,
        slice_bam=closed_bam,
        ref_fa=subset_fa,
        sample_name="NA12878_CRAM",
        out_dir=media_tmp_dir / "cram_alt_fixture" / "g2_eq",
        region="chr12:450-650",
        extra_args=("--compat=off",),
        vardictrust_bin=READONLY_BIN,
    )
    assert isinstance(eq_res, SliceEquivalenceResult)
    assert eq_res.passed is True
    assert eq_res.full_variant_count == eq_res.slice_variant_count == 1
    assert eq_res.diffs == []

    # (b1) Missing seed contig in ref_fa MUST raise a clear ValueError
    with pytest.raises(ValueError, match="chr12_GL877875v1_alt.*absent from reference FASTA"):
        extract_closed_locus_bam(
            source_path=cram_path,
            out_bam=media_tmp_dir / "cram_alt_fixture" / "should_fail_missing_seed.bam",
            chrom="chr12_GL877875v1_alt",
            start0=350,
            end0=550,
            ref_fa=subset_fa,
            pad_bp=50,
        )

    # (b2) OSError on the seed contig itself (chrUn_decoy1 has MD5 mismatch in subset_fa) MUST NOT be swallowed
    with pytest.raises(OSError):
        extract_closed_locus_bam(
            source_path=cram_path,
            out_bam=media_tmp_dir / "cram_alt_fixture" / "should_fail_seed_oserror.bam",
            chrom="chrUn_decoy1",
            start0=550,
            end0=750,
            ref_fa=subset_fa,
            pad_bp=50,
        )


