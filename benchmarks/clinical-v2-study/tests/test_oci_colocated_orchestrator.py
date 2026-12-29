# Real-data provenance: config/plane0_pods_manifest.json (4 reference FASTAs, 350 P0 Tier-0 static truths,
# P0 INPLACE_SYMLINK scratch/g4 truths/BEDs, P3_C08D4_HG002_2x250_bam, P2_C14D4_PRJEB44073_ERR5644726,
# P4_C01D3_HG004_Illumina_2x250, P6_C03D3_COLO829T_ERR2752450, P6_C03D3_COLO829R_ERR2752449,
# P6_C08D2_COLO829_75pct_ERR4093259, P7_C03D4_Hs578_Tumor_Illumina, P7_C03D4_Hs578_Normal_Illumina)
# and config/claims_72_matrix.tsv (72 primary + 14 companion study cohorts).
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import subprocess
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR, DEFAULT_MANIFEST, REPO_ROOT, extract_sq_m5_map
import lib.cohort_stager as cohort_stager
from lib.cohort_stager import (
    VALID_DRIVE_ARCHIVE_MODES,
    evict_pod,
    is_pod_completed_and_harvested,
    materialize_pod,
    record_pod_completed,
    record_pod_harvested,
    validate_sq_m5_preflight,
)
from lib.golden_fixture_harvester import HarvestManifest
from lib.oci_colocated_orchestrator import (
    PILOT_PODS,
    RETENTION_AFFINITY_CHAINS,
    UNSEEN_SOC_CALLERS,
    UNSEEN_SOC_PODS,
    UNSEEN_SOC_TARGETS,
    EvaluationUnitSpec,
    _derive_default_harvest_cases,
    assert_pilot_gate_g_locked,
    build_colocated_pod_execution_plan,
    build_global_plane2a_plan,
    evaluate_unseen_soc_chr22_canary,
    handoff_completed_worker_to_drain,
    main as orch_main,
    plan_oci_pod_waves,
    plan_p0_and_scratch_g4_bootstrap,
    run_pod_compute_and_harvest_live,
    select_oci_shape_and_ad,
)
from lib.oci_control_plane import OciCliRunner, OciSpendLedger, PHOENIX_ADS
from lib.resource_governor import CheckpointLedger
from lib.run_claim_shard import precompute_claim_shard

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

ALL_STUDY_COMPUTE_PODS: tuple[str, ...] = (
    "P1",
    "P2",
    "P3",
    "P4a",
    "P4b",
    "P5a",
    "P5b",
    "P6a",
    "P6b",
    "P7",
    "P8a",
    "P8b",
    "P8c",
    "P9",
    "P10a",
    "P10b",
)


@pytest.fixture
def oci_tmp_dir():
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_oci_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def _write_verbatim_manifest_slice(dst_path: Path, item_ids: set[str]) -> dict:
    """Extract a verbatim real-data item slice from config/plane0_pods_manifest.json."""
    full_manifest = json.loads(Path(DEFAULT_MANIFEST).read_text(encoding="utf-8"))
    selected = [dict(it) for it in full_manifest["items"] if str(it.get("id")) in item_ids]
    found_ids = {str(it["id"]) for it in selected}
    missing = sorted(item_ids - found_ids)
    assert not missing, f"Missing expected real manifest item IDs: {missing}"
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


def _write_real_colo829_cram31_slice(
    dst_cram: Path,
    *,
    ref_fa: Path = HG19_TEST_FA,
    source_bam: Path = COLO829_S3_BAM,
) -> tuple[Path, Path, dict[str, str]]:
    """
    Real-data provenance: encode a valid CRAM 3.1 + .crai slice with true `@SQ M5` digests
    from git-tracked `VarDictJava` `Colo829-18_S3-sort.bam` reheadered to match `hg19.fa.fai`.
    """
    assert SAMTOOLS_BIN.is_file(), f"Missing samtools: {SAMTOOLS_BIN}"
    assert source_bam.is_file(), f"Missing VarDictJava BAM: {source_bam}"
    assert ref_fa.is_file(), f"Missing VarDictJava FASTA: {ref_fa}"
    fai_p = Path(f"{ref_fa}.fai")
    assert fai_p.is_file(), f"Missing FASTA index: {fai_p}"

    dict_txt = subprocess.check_output([str(SAMTOOLS_BIN), "dict", str(ref_fa)], text=True)
    sq_lens: dict[str, int] = {}
    sq_m5: dict[str, str] = {}
    hdr_lines: list[str] = []
    for line in dict_txt.splitlines():
        if line.startswith("@HD"):
            hdr_lines.append("@HD\tVN:1.6\tSO:coordinate")
        elif line.startswith("@SQ"):
            hdr_lines.append(line)
            fields = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            sn = fields.get("SN", "")
            if sn and "LN" in fields:
                sq_lens[sn] = int(fields["LN"])
            if sn and "M5" in fields:
                sq_m5[sn] = fields["M5"].lower()
    assert "chr1" in sq_lens and "chr1" in sq_m5

    orig_hdr = subprocess.check_output([str(SAMTOOLS_BIN), "view", "-H", str(source_bam)], text=True)
    for line in orig_hdr.splitlines():
        if line.startswith("@RG"):
            hdr_lines.append(line)
    if not any(ln.startswith("@RG") for ln in hdr_lines):
        hdr_lines.append("@RG\tID:COLO829_S3\tSM:COLO829_S3\tPL:ILLUMINA")

    raw_reads = subprocess.check_output([str(SAMTOOLS_BIN), "view", str(source_bam)], text=True).splitlines()
    kept: list[str] = []
    for rline in raw_reads:
        cols = rline.split("\t")
        rname = cols[2]
        if rname not in sq_lens:
            continue
        pos = int(cols[3])
        if pos <= 0 or pos + len(cols[9]) > sq_lens[rname]:
            continue
        rnext, pnext = cols[6], int(cols[7])
        if rnext not in ("=", "*") and rnext not in sq_lens:
            cols[6] = "*"
            cols[7] = "0"
            cols[8] = "0"
            rline = "\t".join(cols)
        elif rnext in ("=", rname) and pnext > sq_lens[rname]:
            cols[6] = "*"
            cols[7] = "0"
            cols[8] = "0"
            rline = "\t".join(cols)
        kept.append(rline)
    assert len(kept) >= 50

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
            ]
        )
    finally:
        sam_tmp.unlink(missing_ok=True)

    crai_p = Path(f"{dst_cram}.crai")
    assert dst_cram.is_file() and dst_cram.stat().st_size > 0
    assert crai_p.is_file() and crai_p.stat().st_size > 0
    extracted = extract_sq_m5_map(dst_cram)
    validate_sq_m5_preflight(dst_cram, {"chr1": sq_m5["chr1"]})
    assert extracted["chr1"] == sq_m5["chr1"]
    return dst_cram, crai_p, {"chr1": sq_m5["chr1"]}


def _write_real_golden_vcf_gz(
    dst_vcf_gz: Path,
    *,
    max_records: int = 12,
    chrom_override: str | None = None,
    fai_path: Path = Path(f"{HG19_TEST_FA}.fai"),
) -> Path:
    """Real-data provenance: slice git-tracked `golden/vardict.simple.vcf` into BGZF .vcf.gz + .tbi."""
    assert GOLDEN_SIMPLE_VCF.is_file()
    dst_vcf_gz.parent.mkdir(parents=True, exist_ok=True)
    plain = dst_vcf_gz.with_suffix("")
    if not plain.name.endswith(".vcf"):
        plain = dst_vcf_gz.with_suffix(".vcf")
    contig_headers: list[str] = []
    if fai_path.is_file():
        for raw_f in fai_path.read_text(encoding="utf-8").splitlines():
            cols_f = raw_f.split("\t")
            if len(cols_f) >= 2 and cols_f[0] and cols_f[1].isdigit():
                contig_headers.append(f"##contig=<ID={cols_f[0]},length={cols_f[1]}>\n")
    lines: list[str] = []
    rec_n = 0
    has_contig_hdr = False
    with open(GOLDEN_SIMPLE_VCF, "r", encoding="utf-8") as fh:
        for raw in fh:
            if raw.startswith("##contig="):
                has_contig_hdr = True
                lines.append(raw)
                continue
            if raw.startswith("#CHROM"):
                if not has_contig_hdr and contig_headers:
                    lines.extend(contig_headers)
                lines.append(raw)
                continue
            if raw.startswith("#"):
                lines.append(raw)
                continue
            if rec_n >= max_records:
                break
            if chrom_override:
                cols = raw.split("\t")
                cols[0] = chrom_override
                lines.append("\t".join(cols))
            else:
                lines.append(raw)
            rec_n += 1
    plain.write_text("".join(lines), encoding="utf-8")
    with open(dst_vcf_gz, "wb") as out_fh:
        subprocess.check_call([str(BGZIP_BIN), "-c", str(plain)], stdout=out_fh)
    subprocess.check_call([str(TABIX_BIN), "-p", "vcf", "-f", str(dst_vcf_gz)])
    plain.unlink(missing_ok=True)
    return dst_vcf_gz


def test_p0_and_scratch_g4_bootstrap_remaps_refs_and_enumerates_all_real_manifest_assets(oci_tmp_dir):
    # Real-data provenance: config/plane0_pods_manifest.json (full production manifest)
    plan = plan_p0_and_scratch_g4_bootstrap(DEFAULT_MANIFEST, oci_tmp_dir)

    assert set(plan.reference_fasta_ids) == {
        "GRCh38.d1.vd1",
        "GRCh38_GIABv3",
        "GRCh38.d1.vd1_plus_IS_decoys",
        "hs37d5",
    }
    assert len(plan.reference_fasta_ids) == 4
    expected_prestage_prefix = str(oci_tmp_dir / "prestage")
    for ref_id, cfg in plan.remapped_references.items():
        assert str(cfg["fasta_path"]).startswith(expected_prestage_prefix), ref_id
        assert str(cfg["bwa_prefix"]).startswith(expected_prestage_prefix), ref_id
        assert "/scratch/g4/" not in str(cfg["bwa_prefix"]), ref_id
        if cfg.get("hisat2_prefix"):
            assert str(cfg["hisat2_prefix"]).startswith(expected_prestage_prefix), ref_id
        idx_plan = plan.reference_index_plan[ref_id]
        assert str(idx_plan["rtg_sdf_dir"]).startswith(expected_prestage_prefix)

    # Exact 350 Tier-0 static truths (~24.7 GiB) + P0 INPLACE_SYMLINK truths/BEDs + HG002 S3 + Gate G fixtures
    assert len(plan.p0_tier0_static_items) == 350
    assert plan.p0_static_total_bytes > 20 * (1024**3)
    assert len(plan.p0_inplace_symlink_items) >= 24
    hg002_ids = {str(it["id"]) for it in plan.hg002_s3_items}
    assert "P3_C08D4_HG002_2x250_bam" in hg002_ids
    bam_entry = next(it for it in plan.hg002_s3_items if it["id"] == "P3_C08D4_HG002_2x250_bam")
    assert any("giab.s3.amazonaws.com" in u for u in bam_entry["urls"])
    assert len(plan.gate_g_fixtures) >= 1


def test_select_oci_shape_and_ad_prefers_phx_ad1_preemptible_and_never_preserves_boot_vol():
    cands = select_oci_shape_and_ad()
    assert len(cands) >= 12
    first = cands[0]
    assert first.shape == "VM.Standard.E5.Flex"
    assert first.availability_domain == "JkfB:PHX-AD-1"
    assert first.preemptible is True
    assert all(c.preemption_preserve_boot_volume is False for c in cands)

    # Blacklist E5 in AD-1..3 Preemptible -> next candidate must fall back to E3.Flex in PHX-AD-1 Preemptible
    blacklist = {("VM.Standard.E5.Flex", ad, True) for ad in PHOENIX_ADS}
    fallback = select_oci_shape_and_ad(ooc_blacklist=blacklist)
    assert fallback[0].shape == "VM.Standard.E3.Flex"
    assert fallback[0].availability_domain == "JkfB:PHX-AD-1"
    assert fallback[0].preemptible is True
    assert all(c.preemption_preserve_boot_volume is False for c in fallback)


def test_affinity_chains_real_gate_g_preterm_vcn_sync_and_chr22_soc_canary(oci_tmp_dir):
    # Review Focus #3 + Real-data provenance: config/plane0_pods_manifest.json & config/claims_72_matrix.tsv
    spend_ledger_path = oci_tmp_dir / "logs" / "oci_spend_ledger.jsonl"
    spend_ledger = OciSpendLedger(spend_ledger_path)

    # 1. Retention affinity wave planner (strictly side-effect-free, local P1 Plane 1 + Gate G)
    phase1_plan = plan_oci_pod_waves(
        DEFAULT_MANIFEST,
        oci_tmp_dir,
        spend_ledger,
        remote_preindex_map={},
        local_p1_plane1=True,
    )
    assert not spend_ledger_path.exists()
    assert tuple(w.pods for w in phase1_plan.waves) == RETENTION_AFFINITY_CHAINS
    assert phase1_plan.local_p1_plane1 is True
    assert phase1_plan.gcp_burst == "off"
    assert phase1_plan.waves[0].placement_candidates[0].availability_domain == "JkfB:PHX-AD-1"

    # 2. Real perf_budget_result.json Gate G lock
    ckpt = CheckpointLedger(oci_tmp_dir / "checkpoint_ledger.jsonl")
    with pytest.raises(RuntimeError, match="perf_budget_result.json"):
        assert_pilot_gate_g_locked(oci_tmp_dir, ckpt)

    perf_dir = oci_tmp_dir / "perf_budget_issue185"
    perf_dir.mkdir(parents=True, exist_ok=True)
    perf_json = perf_dir / "perf_budget_result.json"

    for p in PILOT_PODS:
        record_pod_completed(ckpt, p)
        record_pod_harvested(ckpt, p)

    # Reject perf_budget_passed=False
    perf_json.write_text(
        json.dumps({"perf_budget_passed": False, "provenance": "live_vardictrust_binary"}),
        encoding="utf-8",
    )
    with pytest.raises(RuntimeError, match="perf_budget_passed"):
        assert_pilot_gate_g_locked(oci_tmp_dir, ckpt)

    # Reject schema_smoke_default provenance
    perf_json.write_text(
        json.dumps({"perf_budget_passed": True, "provenance": "schema_smoke_default"}),
        encoding="utf-8",
    )
    with pytest.raises(RuntimeError, match="schema_smoke_default"):
        assert_pilot_gate_g_locked(oci_tmp_dir, ckpt)

    # Reject if P3 is not COMPLETED && HARVESTED
    ckpt_incomplete = CheckpointLedger(oci_tmp_dir / "checkpoint_incomplete.jsonl")
    for p in ("P1", "P2"):
        record_pod_completed(ckpt_incomplete, p)
        record_pod_harvested(ckpt_incomplete, p)
    live_gate_bin = str(oci_tmp_dir / "cargo-target" / "release" / "vardictrust_gate_g")
    perf_json.write_text(
        json.dumps(
            {
                "perf_budget_passed": True,
                "provenance": "live_vardictrust_binary",
                "gate_g_bin": live_gate_bin,
                "gate_g_mask": "switch_185_audit",
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(RuntimeError, match="P3"):
        assert_pilot_gate_g_locked(oci_tmp_dir, ckpt_incomplete)

    # Unlock when live perf_budget_passed=True AND P1..P3 COMPLETED && HARVESTED
    gate_g_info = assert_pilot_gate_g_locked(oci_tmp_dir, ckpt)
    assert gate_g_info["gate_g_bin"] == live_gate_bin
    assert gate_g_info["gate_g_mask"] == "switch_185_audit"
    assert any(e.get("key") == "gate_g:issue185:locked" for e in ckpt.load_entries())

    # 3. Co-located pod execution plans: Unseen SoC ONLY on P6a/P6b/P7 (COLO829/Hs578T), NEVER germline P4a
    sliced_mf = oci_tmp_dir / "sliced_manifest.json"
    _write_verbatim_manifest_slice(
        sliced_mf,
        {
            "P4_C01D3_HG004_Illumina_2x250",
            "P6_C03D3_COLO829T_ERR2752450",
            "P6_C03D3_COLO829R_ERR2752449",
            "P6_C08D2_COLO829_75pct_ERR4093259",
            "P7_C03D4_Hs578_Tumor_Illumina",
            "P7_C03D4_Hs578_Normal_Illumina",
        },
    )
    assert UNSEEN_SOC_PODS == ("P6a", "P6b", "P7")
    assert UNSEEN_SOC_TARGETS == ("COLO829", "Hs578T")
    assert UNSEEN_SOC_CALLERS == ("DeepSomatic:v1.11.0", "ClairS:v0.4.1")

    p4a_plan = build_colocated_pod_execution_plan(
        "P4a",
        manifest_path=sliced_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info=gate_g_info,
        available_presets=("wgs", "somatic"),
        include_unseen_soc=True,
    )
    assert p4a_plan.unseen_soc_enabled is False
    assert len(p4a_plan.unseen_soc_invocations) == 0
    assert "plane2a_claim_shards" not in p4a_plan.stages
    assert p4a_plan.goldens_out_dir == oci_tmp_dir / "goldens" / "P4a"
    assert any(inv.arm_id == "Arm_B1_gateG" and "--pre-vcf-gate-mask=switch_185_audit" in inv.argv for inv in p4a_plan.arm_invocations)

    for soc_pod in ("P6a", "P6b", "P7"):
        soc_plan = build_colocated_pod_execution_plan(
            soc_pod,
            manifest_path=sliced_mf,
            cache_dir=oci_tmp_dir,
            engine_tag="v1.3.x-baseline",
            gate_g_info=gate_g_info,
            include_unseen_soc=True,
        )
        assert soc_plan.unseen_soc_enabled is True, soc_pod
        assert "plane2a_claim_shards" not in soc_plan.stages
        assert soc_plan.goldens_out_dir == oci_tmp_dir / "goldens" / soc_pod
        if soc_pod == "P6b":
            # C08-D2 is filtered out of unseen SoC before tumor/normal split
            assert len(soc_plan.unseen_soc_invocations) == 0
        else:
            assert len(soc_plan.unseen_soc_invocations) >= 2, soc_pod
            callers_seen = {inv.notes.split()[0] for inv in soc_plan.unseen_soc_invocations}
            assert {"DeepSomatic:v1.11.0", "ClairS:v0.4.1"}.issubset(callers_seen)

    # 4. chr22 unseen-SoC cost canary: auto-selects stratum_320mb_oci (gcp_burst="off") if full-WGS > $215
    spend_ledger.record(
        phase="phase1",
        resource_id="ocid1.instance.pilot",
        shape_or_sku="VM.Standard.E5.Flex",
        status="OK",
        elapsed_sec=3600,
        estimated_usd=130.0,
        conservative_usd=130.0,
    )
    canary_cheap = evaluate_unseen_soc_chr22_canary(
        chr22_elapsed_sec=300.0,
        vm_hourly_usd=0.299,
        pair_count=6,
        spend_ledger=spend_ledger,
    )
    assert canary_cheap.selected_mode == "full_autosome_oci"
    assert canary_cheap.gcp_burst == "off"

    canary_expensive = evaluate_unseen_soc_chr22_canary(
        chr22_elapsed_sec=2400.0,
        vm_hourly_usd=0.598,
        pair_count=6,
        spend_ledger=spend_ledger,
    )
    assert canary_expensive.selected_mode == "stratum_320mb_oci"
    assert canary_expensive.gcp_burst == "off"
    assert canary_expensive.projected_full_autosome_total_usd > 215.0

    # 5. Pre-termination private-VCN sync (AD-2 -> AD-1) & PHX-AD-1 20->0 VPU downgrade
    events: list[str] = []

    class FakeHandoffRunner(OciCliRunner):
        def run_json(self, args, **kw):
            cmd = list(args)
            if cmd[:3] == ["compute", "instance", "terminate"]:
                assert "--preserve-boot-volume" in cmd and "false" in cmd
                assert "--force" in cmd
                assert "--wait-for-state" not in cmd
                events.append("terminate")
                return {"data": []}
            if cmd[:3] == ["compute", "instance", "get"]:
                return {"data": {"id": cmd[cmd.index("--instance-id") + 1], "lifecycle-state": "TERMINATED"}}
            if cmd[:3] == ["compute", "volume-attachment", "list"]:
                events.append("poll_attachments")
                return {"data": []}
            if cmd[:3] == ["compute", "volume-attachment", "detach"]:
                assert "--force" in cmd
                assert "--wait-for-state" not in cmd
                return {"data": []}
            if cmd[:3] == ["compute", "volume-attachment", "get"]:
                return {"data": {"id": cmd[cmd.index("--volume-attachment-id") + 1], "lifecycle-state": "DETACHED"}}
            if cmd[:3] == ["bv", "volume", "delete"]:
                assert "--force" in cmd
                events.append("delete_volume")
                return {"data": {}}
            if cmd[:3] == ["bv", "volume", "update"]:
                vpu_idx = cmd.index("--vpus-per-gb") + 1
                events.append(f"scale_vpu_{cmd[vpu_idx]}")
                return {"data": {"vpus-per-gb": int(cmd[vpu_idx])}}
            return {"data": {}}

    runner = FakeHandoffRunner(dry_run=True)

    # Reject public IP on cross-AD sync before any sync or OCI call
    with pytest.raises(ValueError, match="10\\.42\\."):
        handoff_completed_worker_to_drain(
            runner,
            instance_ocid="ocid1.instance.ad2",
            volume_ocid="ocid1.volume.ad2",
            worker_ad="JkfB:PHX-AD-2",
            worker_private_ip="129.146.10.25",
            drain_ad="JkfB:PHX-AD-1",
            drain_private_ip="10.42.1.10",
            sync_fn=lambda src, dst: events.append(f"sync:{src}->{dst}"),
        )
    assert events == []

    # Cross-AD (PHX-AD-2 -> PHX-AD-1): sync FIRST over 10.42.1.x, THEN terminate, THEN delete source AD-2 volume
    res_ad2 = handoff_completed_worker_to_drain(
        runner,
        instance_ocid="ocid1.instance.ad2",
        volume_ocid="ocid1.volume.ad2",
        worker_ad="JkfB:PHX-AD-2",
        worker_private_ip="10.42.1.22",
        drain_ad="JkfB:PHX-AD-1",
        drain_private_ip="10.42.1.10",
        sync_fn=lambda src, dst: events.append(f"sync:{src}->{dst}"),
    )
    assert events[0] == "sync:10.42.1.22->10.42.1.10"
    assert events.index("sync:10.42.1.22->10.42.1.10") < events.index("terminate")
    assert events.index("terminate") < events.index("delete_volume")
    assert res_ad2["source_volume_deleted"] is True

    # Same-AD (PHX-AD-1 -> PHX-AD-1): terminate --wait-for-state TERMINATED, poll attachments, scale 20 -> 0 VPU
    events.clear()
    res_ad1 = handoff_completed_worker_to_drain(
        runner,
        instance_ocid="ocid1.instance.ad1",
        volume_ocid="ocid1.volume.ad1",
        worker_ad="JkfB:PHX-AD-1",
        worker_private_ip="10.42.1.15",
        drain_ad="JkfB:PHX-AD-1",
    )
    assert events.index("terminate") < events.index("scale_vpu_0")
    assert "delete_volume" not in events
    assert res_ad1["source_volume_deleted"] is False
    assert res_ad1["downgraded_vpu"] == 0


def test_concrete_pod_worker_and_global_plane2a_after_all_pods_completed(oci_tmp_dir, monkeypatch):
    # Real-data provenance: config/plane0_pods_manifest.json (P4_C01D3_HG004_Illumina_2x250),
    # VarDictJava Colo829-18_S3-sort.bam reheadered to hg19.fa.fai (CRAM 3.1 @SQ M5), golden/vardict.simple.vcf
    import lib.oci_colocated_orchestrator as orch

    sliced_mf = oci_tmp_dir / "p4a_manifest.json"
    mf_obj = _write_verbatim_manifest_slice(sliced_mf, {"P4_C01D3_HG004_Illumina_2x250"})
    # Point GRCh38.d1.vd1 in this sliced test manifest at git-tracked hg19.fa matching the real CRAM 3.1 slice
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    cram_p = oci_tmp_dir / "prestage" / "pods" / "P4" / "C01-D3_HG004_Illumina_2x250.cram"
    _write_real_colo829_cram31_slice(cram_p, ref_fa=ref_dst)

    plan = build_colocated_pod_execution_plan(
        "P4a",
        manifest_path=sliced_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        arms_filter=("Arm_B1", "Arm_B2"),
    )
    ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "checkpoint_ledger.jsonl")

    # Dry-run does not record COMPLETED/HARVESTED
    dry_receipt = run_pod_compute_and_harvest_live(plan, ledger=ledger, dry_run=True)
    assert dry_receipt["dry_run"] is True
    assert not is_pod_completed_and_harvested(ledger, "P4a")

    # Live worker invokes arms + harvests to $CACHE_DIR/goldens/P4a and records COMPLETED && HARVESTED
    harvest_calls: list[Path] = []

    def fake_harvest(pod_id, cache_dir, *, cases, out_dir=None, ledger=None, vardictrust_bin=None, strict=True):
        out_p = Path(out_dir)
        out_p.mkdir(parents=True, exist_ok=True)
        harvest_calls.append(out_p)
        if ledger is not None:
            record_pod_harvested(ledger, pod_id)
        mf_p = out_p / "harvest_manifest.json"
        mf_p.write_text("{}\n", encoding="utf-8")
        return HarvestManifest(
            pod_id=pod_id,
            manifest_path=mf_p,
            harvest_dir=out_p,
            artifacts=[],
            slice_equivalence_results={},
            switch50_results={},
            switch49_results={},
            closure_stats={c.case_id: {"seed_reads": 50, "closed_reads": 50} for c in cases},
            all_gates_passed=True,
            marked_harvested=True,
            created_utc="2026-12-17T00:00:00Z",
        )

    def fake_arm_runner(inv) -> int:
        n_recs = 4 if inv.contig in ("chr1", None) else 0
        _write_real_golden_vcf_gz(inv.out_path, max_records=n_recs, chrom_override="chr1")
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text(
            json.dumps({"cpu_seconds": 1.25, "wall_seconds": 1.0, "max_rss_kb": 4096, "exceptions_caught": 0}) + "\n",
            encoding="utf-8",
        )
        return 0

    monkeypatch.setattr(orch, "harvest_pod_goldens_and_fixtures", fake_harvest)
    live_receipt = run_pod_compute_and_harvest_live(
        plan,
        ledger=ledger,
        dry_run=False,
        arm_runner=fake_arm_runner,
    )
    assert live_receipt["plane2a_executed"] is False
    assert harvest_calls == [oci_tmp_dir / "goldens" / "P4a"]
    assert is_pod_completed_and_harvested(ledger, "P4a")

    # Global Plane 2A refuses launch until ALL P1..P10b are COMPLETED
    with pytest.raises(RuntimeError, match="P1"):
        build_global_plane2a_plan(cache_dir=oci_tmp_dir, engine_tag="v1.3.x-baseline", ledger=ledger)

    for pod in ALL_STUDY_COMPUTE_PODS:
        record_pod_completed(ledger, pod)

    g2a = build_global_plane2a_plan(cache_dir=oci_tmp_dir, engine_tag="v1.3.x-baseline", ledger=ledger)
    assert g2a.shards_dir == oci_tmp_dir / "runs" / "v1.3.x-baseline" / "shards"
    assert len(g2a.claim_ids) == 18
    assert g2a.claim_ids[0] == "C01" and g2a.claim_ids[-1] == "C18"

    # Verify run_claim_shard.precompute_claim_shard honors explicit shards_dir=$RUN_ROOT/shards
    results_dir = oci_tmp_dir / "runs" / "v1.3.x-baseline" / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    digest_p = precompute_claim_shard(
        "C01",
        results_dir=results_dir,
        cache_dir=oci_tmp_dir,
        shards_dir=g2a.shards_dir,
        max_pileups=0,
    )
    assert digest_p == g2a.shards_dir / "C01_digest.md"
    assert digest_p.is_file()


def test_cohort_stager_restore_only_pulls_on_materialize_and_skips_reupload_on_evict(oci_tmp_dir, monkeypatch):
    # Real-data provenance: config/plane0_pods_manifest.json (P2_C14D4_PRJEB44073_ERR5644726 Tier-1 SRA_STREAM_BWA_CRAM)
    assert "restore-only" in VALID_DRIVE_ARCHIVE_MODES

    sliced_mf = oci_tmp_dir / "p2_manifest.json"
    _write_verbatim_manifest_slice(sliced_mf, {"P2_C14D4_PRJEB44073_ERR5644726"})
    rclone_dir = oci_tmp_dir / "xdg_config" / "rclone"
    rclone_dir.mkdir(parents=True, exist_ok=True)
    rclone_conf = rclone_dir / "rclone.conf"
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    restore_calls: list[dict] = []
    archive_calls: list[dict] = []

    def fake_restore(**kwargs):
        restore_calls.append(dict(kwargs))
        cram_p = oci_tmp_dir / "prestage" / "a1_cram" / "C14-D4_PRJEB44073_ERR5644726.cram"
        _write_real_colo829_cram31_slice(cram_p)
        return {
            "pod_id": kwargs.get("pod_id"),
            "restored": [{"id": "P2_C14D4_PRJEB44073_ERR5644726", "tier": 1, "verified": True}],
            "already_present": [],
            "skipped_tier0": [],
            "missing_on_remote": [],
            "failed": [],
            "ok": True,
        }

    def fake_archive(**kwargs):
        archive_calls.append(dict(kwargs))
        raise AssertionError("archive_pod_items_to_drive must NEVER be called in restore-only mode!")

    monkeypatch.setattr(cohort_stager, "restore_pod_items_from_drive", fake_restore)
    monkeypatch.setattr(cohort_stager, "archive_pod_items_to_drive", fake_archive)

    pod_mf = materialize_pod(
        "P2",
        oci_tmp_dir,
        manifest_path=sliced_mf,
        drive_archive="restore-only",
        rclone_config=rclone_conf,
        ignore_blackout=True,
        min_free_gb=25,
    )
    assert len(restore_calls) == 1
    assert restore_calls[0]["ignore_blackout"] is True
    assert pod_mf.staged_paths[0].is_file()

    ckpt = CheckpointLedger(oci_tmp_dir / "ckpt.jsonl")
    record_pod_completed(ckpt, "P2")
    record_pod_harvested(ckpt, "P2")
    evicted = evict_pod(
        "P2",
        oci_tmp_dir,
        ckpt,
        manifest_path=sliced_mf,
        drive_archive="restore-only",
        rclone_config=rclone_conf,
        ignore_blackout=True,
    )
    assert len(archive_calls) == 0
    assert pod_mf.staged_paths[0] in evicted
    assert not pod_mf.staged_paths[0].exists()


def test_unseen_soc_threads_capped_by_available_memory(oci_tmp_dir, monkeypatch):
    # Real-data provenance: config/plane0_pods_manifest.json P6a COLO829 tumor+normal pair
    import lib.oci_colocated_orchestrator as orch

    sliced_mf = oci_tmp_dir / "p6a_soc_manifest.json"
    _write_verbatim_manifest_slice(
        sliced_mf,
        {"P6_C03D3_COLO829T_ERR2752450", "P6_C03D3_COLO829R_ERR2752449"},
    )
    monkeypatch.setattr(orch, "read_mem_available_bytes", lambda: 24 * (1024**3))
    monkeypatch.setattr(orch.os, "cpu_count", lambda: 26)
    plan = build_colocated_pod_execution_plan(
        "P6a",
        manifest_path=sliced_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=True,
        arms_filter=("Arm_SoC",),
    )
    assert plan.unseen_soc_invocations
    ds_inv = next(i for i in plan.unseen_soc_invocations if i.arm_id == "Arm_SoC_deepsomatic")
    cs_inv = next(i for i in plan.unseen_soc_invocations if i.arm_id == "Arm_SoC_clairs")
    assert "--num_shards=12" in ds_inv.argv
    assert cs_inv.argv[cs_inv.argv.index("--threads") + 1] == "12"

    # On 32 OCPU (64 vCPU) / 128 GB Spot worker: uncapped up to 64 (min(64, max(2, 120 // 2)) == 60)
    monkeypatch.setattr(orch, "read_mem_available_bytes", lambda: 120 * (1024**3))
    monkeypatch.setattr(orch.os, "cpu_count", lambda: 64)
    plan_32c = build_colocated_pod_execution_plan(
        "P6a",
        manifest_path=sliced_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=True,
        arms_filter=("Arm_SoC",),
    )
    ds_32 = next(i for i in plan_32c.unseen_soc_invocations if i.arm_id == "Arm_SoC_deepsomatic")
    cs_32 = next(i for i in plan_32c.unseen_soc_invocations if i.arm_id == "Arm_SoC_clairs")
    assert "--num_shards=60" in ds_32.argv
    assert cs_32.argv[cs_32.argv.index("--threads") + 1] == "60"


def test_eval_subprocesses_is_wgs_contigs_soc_wrappers_6_pairs_and_bed_g2(oci_tmp_dir, monkeypatch):
    # Real-data provenance: config/plane0_pods_manifest.json (full live manifest for exact 6 unseen SoC pairs),
    # VarDictJava Colo829-18_S3-sort.bam reheadered to hg19.fa.fai (CRAM 3.1 @SQ M5), harness/slices/s3.bed,
    # golden/vardict.simple.vcf.
    import lib.oci_colocated_orchestrator as orch

    # 1. Local Stage-1 Gate G lock (require_pilot_pods=False) + gate_g_bin_rel resolution + compute-pod autoload
    perf_dir = oci_tmp_dir / "perf_budget_issue185"
    perf_dir.mkdir(parents=True, exist_ok=True)
    (perf_dir / "perf_budget_result.json").write_text(
        json.dumps(
            {
                "perf_budget_passed": True,
                "provenance": "live_issue185_local_stage1",
                "gate_g_bin": "/home/remote-host/stale/vardictrust-gate-g",
                "gate_g_bin_rel": "cargo-target/release/vardictrust-gate-g",
                "gate_g_mask": "all",
            }
        ),
        encoding="utf-8",
    )
    empty_ckpt = CheckpointLedger(oci_tmp_dir / "empty_ckpt.jsonl")
    # Default require_pilot_pods=True STILL fails without P1..P3
    with pytest.raises(RuntimeError, match="P1"):
        assert_pilot_gate_g_locked(oci_tmp_dir, empty_ckpt)
    # require_pilot_pods=False passes local Stage-1 Gate G lock
    stage1_lock = assert_pilot_gate_g_locked(oci_tmp_dir, empty_ckpt, require_pilot_pods=False)
    assert stage1_lock["locked"] is True
    assert stage1_lock["gate_g_bin_rel"] == "cargo-target/release/vardictrust-gate-g"

    logs_dir = oci_tmp_dir / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)
    (logs_dir / "gate_g_locked.json").write_text(json.dumps(stage1_lock) + "\n", encoding="utf-8")
    (logs_dir / "engine_capabilities.json").write_text(
        json.dumps({"workflow_preset_tokens": ["wgs", "wes", "germline", "somatic"]}) + "\n",
        encoding="utf-8",
    )

    sliced_p4a = oci_tmp_dir / "p4a_eval_manifest.json"
    _write_verbatim_manifest_slice(sliced_p4a, {"P4_C01D3_HG004_Illumina_2x250"})
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    cram_p4a = oci_tmp_dir / "prestage" / "pods" / "P4" / "C01-D3_HG004_Illumina_2x250.cram"
    _write_real_colo829_cram31_slice(cram_p4a, ref_fa=ref_dst)
    # Stage real truth VCF + truth HC BED for HG004 so rtg vcfeval + aardvark run end-to-end
    truth_dir = oci_tmp_dir / "prestage" / "static" / "truth"
    truth_vcf = _write_real_golden_vcf_gz(
        truth_dir / "HG004_GRCh38_1_22_v4.2.1_benchmark.vcf.gz", max_records=6, chrom_override="chr1"
    )
    truth_bed = truth_dir / "HG004_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
    shutil.copy2(S3_TEST_BED, truth_bed)
    sdf_dir = Path(f"{ref_dst}.sdf")
    sdf_dir.mkdir(parents=True, exist_ok=True)

    # compute-pod dry-run auto-loads gate_g_locked.json & engine_capabilities.json and resolves gate_g_bin_rel
    rc = orch_main(
        [
            "compute-pod",
            "--pod",
            "P4a",
            "--manifest",
            str(sliced_p4a),
            "--cache-dir",
            str(oci_tmp_dir),
            "--engine-tag",
            "v1.3.x-baseline",
            "--dry-run",
        ]
    )
    assert rc == 0

    plan_p4a = build_colocated_pod_execution_plan(
        "P4a",
        manifest_path=sliced_p4a,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        arms_filter=("Arm_A", "Arm_B1", "Arm_B1_gateG"),
    )
    assert plan_p4a.gate_g_bin == oci_tmp_dir / "cargo-target" / "release" / "vardictrust-gate-g"
    assert plan_p4a.available_presets == ("wgs", "wes", "germline", "somatic")
    assert len(plan_p4a.evaluation_units) == 1
    ev_unit = plan_p4a.evaluation_units[0]
    assert isinstance(ev_unit, EvaluationUnitSpec)
    assert ev_unit.truth_vcf == truth_vcf
    assert ev_unit.eval_bed == truth_bed
    assert {"Arm_A", "Arm_B1", "Arm_B1_gateG"}.issubset(set(ev_unit.arm_vcfs.keys()))

    # 2. Live execution: merge per-contig WGS VCF shards + summed stats.json + serialized rtg vcfeval
    #    & aardvark compare/phase-compare + evaluate_unit_arms + extract_unit_forensics_and_minibam BEFORE COMPLETED!
    eval_cmds: list[list[str]] = []
    phase_order: list[str] = []

    orig_record_completed = orch.record_pod_completed

    def tracked_record_completed(led, pod_id):
        phase_order.append("record_pod_completed")
        return orig_record_completed(led, pod_id)

    monkeypatch.setattr(orch, "record_pod_completed", tracked_record_completed)

    def fake_arm_runner(inv) -> int:
        n_recs = 3 if inv.contig in ("chr1", None) else 0
        _write_real_golden_vcf_gz(inv.out_path, max_records=n_recs, chrom_override="chr1")
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text(
            json.dumps({"cpu_seconds": 0.5, "wall_seconds": 0.25, "max_rss_kb": 8192, "exceptions_caught": 0}) + "\n",
            encoding="utf-8",
        )
        return 0

    def fake_eval_runner(cmd, **kw):
        c_list = [str(x) for x in cmd]
        eval_cmds.append(c_list)
        if "vcfeval" in c_list:
            phase_order.append("rtg_vcfeval")
            od = Path(c_list[c_list.index("-o") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "summary.txt").write_text(
                "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
                "---------------------------------------------------------------------------------------------------\n"
                "None                       4              4          1          2     0.8000       0.6667     0.7273\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        if "aardvark" in Path(c_list[0]).name and "compare" in c_list:
            phase_order.append("aardvark_compare")
            od = Path(c_list[c_list.index("--output-dir") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "summary.tsv").write_text(
                "##aardvark_version 1.3.0\n"
                "comparison\tregion_label\tvariant_type\ttruth_total\ttruth_tp\ttruth_fn\t"
                "query_total\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\n"
                "GT\tALL\tALL\t6\t4\t2\t5\t4\t1\t0.6667\t0.8000\t0.7273\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        if "aardvark" in Path(c_list[0]).name and "phase-compare" in c_list:
            phase_order.append("aardvark_phase_compare")
            od = Path(c_list[c_list.index("--output-dir") + 1])
            od.mkdir(parents=True, exist_ok=True)
            (od / "phase_summary.tsv").write_text(
                "##aardvark_version 1.3.0\n"
                "region_label\ttruth_total\ttruth_tp\ttruth_fn\tquery_total\tquery_tp\tquery_fp\t"
                "switches\tflips\tswitchflips\tmetric_recall\tmetric_precision\tmetric_f1\n"
                "ALL\t4\t4\t0\t4\t4\t0\t0\t0\t0\t1.0\t1.0\t1.0\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        return subprocess.run(c_list, **kw)

    eval_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "eval_ledger.jsonl")
    live_res = run_pod_compute_and_harvest_live(
        plan_p4a,
        ledger=eval_ledger,
        dry_run=False,
        arm_runner=fake_arm_runner,
        eval_subprocess_runner=fake_eval_runner,
        compute_only=True,
    )
    assert live_res["completed_recorded"] is True
    # Merged WGS VCF + summed stats.json exist (Arm_B1 has 24 shards * 0.5 cpu_sec = 12.0!)
    b1_merged = ev_unit.arm_vcfs["Arm_B1"]
    b1_stats = ev_unit.arm_stats_jsons["Arm_B1"]
    assert b1_merged.is_file() and Path(f"{b1_merged}.tbi").is_file()
    b1_stats_data = json.loads(b1_stats.read_text(encoding="utf-8"))
    assert b1_stats_data["shard_count"] == 24
    assert b1_stats_data["cpu_seconds"] == pytest.approx(12.0)

    # rtg vcfeval + aardvark compare ran strictly BEFORE record_pod_completed
    assert "rtg_vcfeval" in phase_order and "aardvark_compare" in phase_order
    assert "record_pod_completed" in phase_order
    rec_idx = phase_order.index("record_pod_completed")
    assert all(idx < rec_idx for idx, ev in enumerate(phase_order) if ev in ("rtg_vcfeval", "aardvark_compare"))

    claim_dir = plan_p4a.results_dir / "C01"
    summary_tsvs = sorted(claim_dir.glob("*.summary.tsv"))
    forensics_pqs = sorted(claim_dir.glob("*.forensics.parquet"))
    assert len(summary_tsvs) >= 3, f"Expected >=3 *.summary.tsv in {claim_dir}, got {summary_tsvs}"
    assert len(forensics_pqs) >= 1, f"Expected >=1 *.forensics.parquet in {claim_dir}, got {forensics_pqs}"

    # Verify aardvark phase-compare runs on phased long-read cohort (C15-D1 -> enable_phase_compare=True)
    p3_hifi_slice = oci_tmp_dir / "p3_hifi.json"
    _write_verbatim_manifest_slice(p3_hifi_slice, {"P3_C15D1_HG002_Revio_HiFi_48x"})
    giab_ref = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38_GIABv3.fasta"
    giab_ref.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, giab_ref)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{giab_ref}.fai"))
    Path(f"{giab_ref}.sdf").mkdir(parents=True, exist_ok=True)
    hifi_cram = oci_tmp_dir / "prestage" / "pods" / "P3" / "C15-D1_HG002_Revio_HiFi_48x.cram"
    _write_real_colo829_cram31_slice(hifi_cram, ref_fa=giab_ref)
    _write_real_golden_vcf_gz(
        truth_dir / "HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz", max_records=6, chrom_override="chr1"
    )
    shutil.copy2(S3_TEST_BED, truth_dir / "HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed")
    plan_hifi = build_colocated_pod_execution_plan(
        "P3", manifest_path=p3_hifi_slice, cache_dir=oci_tmp_dir, engine_tag="v1.3.x-baseline", arms_filter=("Arm_B2",)
    )
    assert plan_hifi.evaluation_units[0].enable_phase_compare is True
    hifi_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "hifi_ledger.jsonl")
    run_pod_compute_and_harvest_live(
        plan_hifi,
        ledger=hifi_ledger,
        dry_run=False,
        arm_runner=fake_arm_runner,
        eval_subprocess_runner=fake_eval_runner,
        compute_only=True,
    )
    assert "aardvark_phase_compare" in phase_order
    assert list((plan_hifi.results_dir / "C15").glob("*.phase_summary.tsv"))

    # 3. Live plane0_pods_manifest.json unseen SoC across P6a, P6b, P7 yields EXACTLY 6 pairs
    #    (COLO829 + Hs578T x ILMN/HiFi/ONT), 0 TiN / HPC-6, 0 C08-D2, space-separated --regions,
    #    distinct per-item ClairS --output_dir, Docker --user uid:gid, + 2-phase auto-canary driver!
    all_soc_invs = []
    for pod_id in ("P6a", "P6b", "P7"):
        p_plan = build_colocated_pod_execution_plan(
            pod_id,
            manifest_path=DEFAULT_MANIFEST,
            cache_dir=oci_tmp_dir,
            engine_tag="v1.3.x-baseline",
            include_unseen_soc=True,
            arms_filter=("Arm_SoC",),
            unseen_soc_mode="stratum_320mb_oci",
        )
        all_soc_invs.extend(p_plan.unseen_soc_invocations)

    ds_invs = [i for i in all_soc_invs if i.arm_id == "Arm_SoC_deepsomatic"]
    cs_invs = [i for i in all_soc_invs if i.arm_id == "Arm_SoC_clairs"]
    assert len(ds_invs) == 6, f"Expected EXACTLY 6 DeepSomatic unseen SoC pairs, got {[i.item_id for i in ds_invs]}"
    assert len(cs_invs) == 6, f"Expected EXACTLY 6 ClairS unseen SoC pairs, got {[i.item_id for i in cs_invs]}"
    expected_uid_gid = f"{os.getuid()}:{os.getgid()}"
    cs_out_dirs: set[str] = set()
    for inv in ds_invs:
        assert "TIN" not in inv.item_id.upper() and inv.dataset_id != "HPC-6" and inv.dataset_id != "C08-D2"
        assert "--user" in inv.argv and inv.argv[inv.argv.index("--user") + 1] == expected_uid_gid
        assert "--regions" in inv.argv
        reg_val = inv.argv[inv.argv.index("--regions") + 1]
        assert "," not in reg_val and reg_val == "chr1 chr21 chr22"
    for inv in cs_invs:
        assert "TIN" not in inv.item_id.upper() and inv.dataset_id != "HPC-6" and inv.dataset_id != "C08-D2"
        assert "--user" in inv.argv and inv.argv[inv.argv.index("--user") + 1] == expected_uid_gid
        od = inv.argv[inv.argv.index("--output_dir") + 1]
        cs_out_dirs.add(od)
    assert len(cs_out_dirs) == 6, f"ClairS --output_dir must be isolated per item_id, got {cs_out_dirs}"

    # Verify 2-phase auto-canary driver + ClairS output.vcf.gz rename -> cs_out
    p6a_slice = oci_tmp_dir / "p6a_canary.json"
    _write_verbatim_manifest_slice(p6a_slice, {"P6_C03D3_COLO829T_ERR2752450", "P6_C03D3_COLO829R_ERR2752449"})
    t_cram = oci_tmp_dir / "prestage" / "pods" / "P6" / "C03-D3_COLO829T_ERR2752450.cram"
    n_cram = oci_tmp_dir / "prestage" / "pods" / "P6" / "C03-D3_COLO829R_ERR2752449.cram"
    _write_real_colo829_cram31_slice(t_cram, ref_fa=ref_dst)
    _write_real_colo829_cram31_slice(n_cram, ref_fa=ref_dst)
    plan_canary = build_colocated_pod_execution_plan(
        "P6a",
        manifest_path=p6a_slice,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=True,
        arms_filter=("Arm_SoC",),
        unseen_soc_mode="auto-canary",
    )
    canary_ran: list[tuple[str, list[str]]] = []

    def fake_soc_runner(inv) -> int:
        canary_ran.append((inv.arm_id, list(inv.argv)))
        if inv.arm_id == "Arm_SoC_clairs":
            od = Path(inv.argv[inv.argv.index("--output_dir") + 1])
            od.mkdir(parents=True, exist_ok=True)
            _write_real_golden_vcf_gz(od / "output.vcf.gz", max_records=3, chrom_override="chr1")
        else:
            _write_real_golden_vcf_gz(inv.out_path, max_records=3, chrom_override="chr1")
        return 0

    spend_l = OciSpendLedger(oci_tmp_dir / "logs" / "canary_spend.jsonl")
    canary_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "canary_ledger.jsonl")
    canary_res = run_pod_compute_and_harvest_live(
        plan_canary,
        ledger=canary_ledger,
        dry_run=False,
        arm_runner=fake_soc_runner,
        eval_subprocess_runner=fake_eval_runner,
        spend_ledger=spend_l,
        vm_hourly_usd=0.611,
        compute_only=True,
    )
    assert canary_res["unseen_soc_canary"]["selected_mode"] == "full_autosome_oci"
    # Phase 1 ran chr22 canary, Phase 2 ran full_autosome_oci and renamed ClairS output.vcf.gz -> cs_out
    assert any("--regions" in argv and argv[argv.index("--regions") + 1] == "chr22" for _, argv in canary_ran)
    assert any("chr22" in argv and "--ctg_name" in argv for _, argv in canary_ran)
    cs_expected = (
        plan_canary.soc_dir
        / "C03-D3"
        / "P6_C03D3_COLO829T_ERR2752450_vs_P6_C03D3_COLO829R_ERR2752449.Arm_SoC_clairs.vcf.gz"
    )
    assert cs_expected.is_file() and Path(f"{cs_expected}.tbi").is_file()

    # 4. _derive_default_harvest_cases derives from bed_path / non-empty idxstats, and G2 fails on seed_reads == 0
    cases_idx = _derive_default_harvest_cases(plan_p4a)
    assert len(cases_idx) == 1
    # Colo829-18_S3-sort.bam reads start around chr1:9996 (NOT hardcoded 1,000,000..1,150,000!)
    assert cases_idx[0].chrom == "chr1"
    assert cases_idx[0].start0 < 100_000

    # With explicit bed_path (s3.bed: chr1 755917..756517) on non-WGS WES item, derives window directly from bed_path
    p2_bed_mf = oci_tmp_dir / "p2_with_bed.json"
    mf_bed_data = _write_verbatim_manifest_slice(p2_bed_mf, {"P2_C14D4_PRJEB44073_ERR5644726"})
    mf_bed_data["items"][0]["bed_path"] = str(S3_TEST_BED)
    p2_bed_mf.write_text(json.dumps(mf_bed_data, indent=2) + "\n", encoding="utf-8")
    p2_cram = oci_tmp_dir / "prestage" / "a1_cram" / "C14-D4_PRJEB44073_ERR5644726.cram"
    _write_real_colo829_cram31_slice(p2_cram, ref_fa=ref_dst)
    plan_bed = build_colocated_pod_execution_plan(
        "P2", manifest_path=p2_bed_mf, cache_dir=oci_tmp_dir, engine_tag="v1.3.x-baseline", arms_filter=("Arm_B1",)
    )
    cases_bed = _derive_default_harvest_cases(plan_bed)
    assert cases_bed[0].start0 == 755917 and cases_bed[0].end0 == 756517

    # Fail G2 harvest if seed_reads == 0 (never records HARVESTED!)
    zero_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "zero_seed_ledger.jsonl")

    def fake_zero_seed_harvest(pod_id, cache_dir, *, cases, out_dir=None, ledger=None, vardictrust_bin=None, strict=True):
        out_p = Path(out_dir)
        out_p.mkdir(parents=True, exist_ok=True)
        mf_p = out_p / "harvest_manifest.json"
        mf_p.write_text("{}\n", encoding="utf-8")
        return HarvestManifest(
            pod_id=pod_id,
            manifest_path=mf_p,
            harvest_dir=out_p,
            artifacts=[],
            slice_equivalence_results={},
            switch50_results={},
            switch49_results={},
            closure_stats={c.case_id: {"seed_reads": 0, "closed_reads": 0} for c in cases},
            all_gates_passed=True,
            marked_harvested=False,
            created_utc="2026-12-17T00:00:00Z",
        )

    monkeypatch.setattr(orch, "harvest_pod_goldens_and_fixtures", fake_zero_seed_harvest)
    with pytest.raises(RuntimeError, match="seed_reads"):
        run_pod_compute_and_harvest_live(plan_bed, ledger=zero_ledger, harvest_only=True)
    assert not is_pod_completed_and_harvested(zero_ledger, "P2")


def test_plane1_arm_resume_skips_completed_shards_and_dmr_bed_intersection(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Verify Plane-1 shard/arm resume skips valid outputs, re-runs corrupt/missing ones, and intersects DMR eval BED."""
    import lib.oci_colocated_orchestrator as orch
    from lib.caller_arms import C15_C16_METHYLATION_DMR_BED
    from lib.oci_colocated_orchestrator import _intersect_bed_files, _is_arm_invocation_complete

    # 1. Test _intersect_bed_files against C15_C16_METHYLATION_DMR_BED (chr20:58835000-58855000)
    auto_bed = oci_tmp_dir / "auto_eval.bed"
    auto_bed.write_text(
        "chr1\t0\t100000\nchr20\t58840000\t58860000\nchr20\t58885000\t58895000\n",
        encoding="utf-8",
    )
    dst_bed = oci_tmp_dir / "dmr_intersected.bed"
    res_bed = _intersect_bed_files(auto_bed, C15_C16_METHYLATION_DMR_BED, dst_bed)
    assert res_bed == dst_bed
    assert dst_bed.read_text(encoding="utf-8").splitlines() == [
        "chr20\t58840000\t58855000",
        "chr20\t58885000\t58895000",
    ]

    # 2. Prepare P4b / C16-D3 manifest slice with real CRAM on disk (no chr1/chr24 re-run of completed shards)
    p4b_slice = oci_tmp_dir / "p4b_resume.json"
    _write_verbatim_manifest_slice(p4b_slice, {"P4b_C16D3_HG005_ONT_R1041_SUP_PAW88001"})
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    cram_dst = oci_tmp_dir / "prestage" / "pods" / "P4b" / "C16-D3_HG005_ONT_R1041_SUP_PAW88001.cram"
    _write_real_colo829_cram31_slice(cram_dst, ref_fa=ref_dst)

    plan = build_colocated_pod_execution_plan(
        "P4b",
        manifest_path=p4b_slice,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_A",),
    )
    arm_a = [inv for inv in plan.arm_invocations if inv.arm_id == "Arm_A"][0]
    assert len(arm_a.contig_shards) == 3

    # Pre-seed shards 0 and 1 validly; leave shard 2 corrupt (truncated non-BGZF VCF, missing .tbi)
    sh0, sh1, sh2 = arm_a.contig_shards
    _write_real_golden_vcf_gz(sh0.out_path, max_records=3, chrom_override="chr1")
    sh0.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
    sh0.stats_json_path.write_text('{"cpu_seconds": 1.0, "exceptions_caught": 0}\n', encoding="utf-8")
    assert _is_arm_invocation_complete(sh0) is True

    _write_real_golden_vcf_gz(sh1.out_path, max_records=3, chrom_override="chr1")
    sh1.stats_json_path.write_text('{"cpu_seconds": 1.5, "exceptions_caught": 0}\n', encoding="utf-8")
    assert _is_arm_invocation_complete(sh1) is True

    sh2.out_path.parent.mkdir(parents=True, exist_ok=True)
    sh2.out_path.write_bytes(b"corrupt")
    sh2.stats_json_path.write_text('{"cpu_seconds": 0.1}\n', encoding="utf-8")
    assert _is_arm_invocation_complete(sh2) is False

    # Missing stats JSON also causes False
    sh1_bad_stats = sh1.stats_json_path.read_text(encoding="utf-8")
    sh1.stats_json_path.write_text("{", encoding="utf-8")
    assert _is_arm_invocation_complete(sh1) is False
    sh1.stats_json_path.write_text(sh1_bad_stats, encoding="utf-8")

    ran_cmds: list[list[str]] = []
    orig_run = subprocess.run

    def fake_subproc_run(cmd, **kw):
        c_list = [str(x) for x in cmd]
        ran_cmds.append(c_list)
        if "--stats-json" in c_list:
            out_p = Path(c_list[c_list.index("--output") + 1])
            st_p = Path(c_list[c_list.index("--stats-json") + 1])
            _write_real_golden_vcf_gz(out_p, max_records=3, chrom_override="chr1")
            st_p.write_text('{"cpu_seconds": 2.0, "exceptions_caught": 0}\n', encoding="utf-8")
            return subprocess.CompletedProcess(c_list, 0, "", "")
        return orig_run(c_list, **kw)

    monkeypatch.setattr(orch.subprocess, "run", fake_subproc_run)
    resume_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "resume_ledger.jsonl")
    run_pod_compute_and_harvest_live(
        plan,
        ledger=resume_ledger,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_run,
        compute_only=True,
    )

    # Default arm runner skipped sh0 & sh1 and ran ONLY sh2!
    ran_outputs = [c[c.index("--output") + 1] for c in ran_cmds if "--stats-json" in c]
    assert ran_outputs == [str(sh2.out_path)]
    assert _is_arm_invocation_complete(arm_a) is True
    assert json.loads(arm_a.stats_json_path.read_text(encoding="utf-8"))["cpu_seconds"] == pytest.approx(4.5)

    # Second run when all shards AND merged output exist skips BOTH shard calls and bcftools concat!
    ran_cmds.clear()
    merge_calls: list[Path] = []
    orig_merge = orch._merge_wgs_shard_vcfs

    def spy_merge(*a, **kw):
        merge_calls.append(a[1])
        return orig_merge(*a, **kw)

    monkeypatch.setattr(orch, "_merge_wgs_shard_vcfs", spy_merge)
    run_pod_compute_and_harvest_live(
        plan,
        ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "resume_ledger2.jsonl"),
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_run,
        compute_only=True,
    )
    assert [c for c in ran_cmds if "--stats-json" in c] == []
    assert merge_calls == []

    # Third run: pod-level COMPLETED resume skips Plane 1 & eval completely when arm_runner & eval_subprocess_runner are None
    ran_cmds.clear()
    pod_skip_res = run_pod_compute_and_harvest_live(
        plan,
        ledger=resume_ledger,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=None,
        compute_only=True,
    )
    assert pod_skip_res["completed_recorded"] is True
    assert pod_skip_res["executed_arms"] == 0
    assert ran_cmds == []


def test_stratum3_eval_bed_filter_longread_harvest_presets_and_preemption_cap(
    oci_tmp_dir: Path,
) -> None:
    """Verify _filter_bed_to_contigs, long-read harvest presets/pad/cap, and MAX_PREEMPTION_RECOVERIES == 12."""
    from lib.oci_colocated_orchestrator import _filter_bed_to_contigs
    from lib.oci_phase1_runner import MAX_PREEMPTION_RECOVERIES

    assert MAX_PREEMPTION_RECOVERIES == 12

    # 1. _filter_bed_to_contigs scopes 22-autosome BED strictly to stratum3 (chr1, chr21, chr22)
    full_bed = oci_tmp_dir / "full22.bed"
    full_bed.write_text(
        "\n".join(f"chr{i}\t0\t10000" for i in range(1, 23)) + "\n",
        encoding="utf-8",
    )
    stratum_bed = _filter_bed_to_contigs(
        full_bed,
        ("chr1", "chr21", "chr22"),
        oci_tmp_dir / "stratum3.bed",
    )
    assert stratum_bed == oci_tmp_dir / "stratum3.bed"
    assert stratum_bed.read_text(encoding="utf-8").splitlines() == [
        "chr1\t0\t10000",
        "chr21\t0\t10000",
        "chr22\t0\t10000",
    ]
    # Note: stratum3 Arm_A in P4b has arm_shard_contigs == ('chr1', 'chr21', 'chr22')
    p4b_mf = oci_tmp_dir / "p4b_stratum.json"
    _write_verbatim_manifest_slice(p4b_mf, {"P4b_C16D3_HG005_ONT_R1041_SUP_PAW88001"})
    plan_p4b = build_colocated_pod_execution_plan(
        "P4b",
        manifest_path=p4b_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
    )
    assert plan_p4b.evaluation_units[0].arm_shard_contigs["Arm_A"] == ("chr1", "chr21", "chr22")
    assert len(plan_p4b.evaluation_units[0].arm_shard_contigs["Arm_B2"]) == 24

    # 2. _derive_default_harvest_cases routes C16 (--preset ont) & C15 (--preset hifi) with pad_bp=25000
    lr_cases = _derive_default_harvest_cases(plan_p4b)
    assert len(lr_cases) == 1
    assert lr_cases[0].extra_args == ("--preset", "ont")
    assert lr_cases[0].pad_bp == 25_000

    p3_mf = oci_tmp_dir / "p3_hifi_harvest.json"
    _write_verbatim_manifest_slice(p3_mf, {"P3_C15D1_HG002_Revio_HiFi_48x"})
    plan_p3_lr = build_colocated_pod_execution_plan(
        "P3",
        manifest_path=p3_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
    )
    p3_cases = _derive_default_harvest_cases(plan_p3_lr)
    assert len(p3_cases) == 1
    assert p3_cases[0].extra_args == ("--preset", "hifi")
    assert p3_cases[0].pad_bp == 25_000

    # 3. _derive_default_harvest_cases caps default harvest to <=2 representative alignments per (dataset_id, has_bed)
    full_mf = json.loads(Path(DEFAULT_MANIFEST).read_text(encoding="utf-8"))
    c06d4_4items = [
        dict(it)
        for it in full_mf["items"]
        if it.get("pod_id") == "P1"
        and str(it.get("dataset_id") or "") == "C06-D4"
        and str(it.get("dest") or "").endswith(".cram")
        and not str(it.get("dest") or "").startswith("a1_cram/C06-D4_MPN_SRR154615")
    ][:4]
    assert len(c06d4_4items) == 4
    p1_cap_mf = oci_tmp_dir / "p1_cap.json"
    p1_cap_mf.write_text(
        json.dumps(
            {
                "schema_version": full_mf["schema_version"],
                "description": full_mf["description"],
                "min_free_gb": full_mf["min_free_gb"],
                "min_avail_mem_gb": full_mf["min_avail_mem_gb"],
                "blackout_window_local": dict(full_mf["blackout_window_local"]),
                "prebake_pods": list(full_mf["prebake_pods"]),
                "references": json.loads(json.dumps(full_mf["references"])),
                "items": c06d4_4items,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    plan_cap = build_colocated_pod_execution_plan(
        "P1",
        manifest_path=p1_cap_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
    )
    capped_cases = _derive_default_harvest_cases(plan_cap)
    assert len(capped_cases) == 2


def test_plane1_arm_ordering_defers_22autosome_arm_a_and_handles_bounded_shard_timeout(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify:
    1. `_order_plane1_arm_invocations` schedules modern candidate arms ahead of selective
       22-autosome legacy `Arm_A` so pathological parity hangs cannot starve `Arm_B1`/`Arm_B2`.
    2. Single-contig shard `TimeoutExpired` records an explicit `timed_out: true` receipt,
       skips re-running the timed-out shard on resume, merges surviving shards with honest
       `timed_out_shards` metadata, and fails closed if ALL shards time out.
    """
    import lib.oci_colocated_orchestrator as orch
    from lib.oci_colocated_orchestrator import _is_arm_invocation_complete, _is_arm_invocation_timed_out, _order_plane1_arm_invocations

    # 1. Verify C03-D1 GIABv3 22-autosome Arm_A is deferred behind Arm_B1/Arm_B2
    p8a_slice = oci_tmp_dir / "p8a_order.json"
    _write_verbatim_manifest_slice(
        p8a_slice,
        {"P8_C03D1_HG008_BCM_ILMN_T_195x", "P8_C03D1_HG008_BCM_ILMN_N_D_169x"},
    )
    plan_order = build_colocated_pod_execution_plan(
        "P8a",
        manifest_path=p8a_slice,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_A", "Arm_B1", "Arm_B2"),
    )
    ordered_ids = [inv.arm_id for inv in _order_plane1_arm_invocations(plan_order.arm_invocations)]
    assert ordered_ids.index("Arm_B1") < ordered_ids.index("Arm_A")
    assert ordered_ids.index("Arm_B2") < ordered_ids.index("Arm_A")

    # 2. Verify bounded shard timeout on 3-shard Arm_A: shard 1 times out, shards 0 & 2 succeed & merge
    p4b_slice = oci_tmp_dir / "p4b_timeout.json"
    _write_verbatim_manifest_slice(p4b_slice, {"P4b_C16D3_HG005_ONT_R1041_SUP_PAW88001"})
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    cram_dst = oci_tmp_dir / "prestage" / "pods" / "P4b" / "C16-D3_HG005_ONT_R1041_SUP_PAW88001.cram"
    _write_real_colo829_cram31_slice(cram_dst, ref_fa=ref_dst)

    plan_to = build_colocated_pod_execution_plan(
        "P4b",
        manifest_path=p4b_slice,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_A",),
    )
    arm_a = [inv for inv in plan_to.arm_invocations if inv.arm_id == "Arm_A"][0]
    sh0, sh1, sh2 = arm_a.contig_shards

    seen_calls: list[str] = []
    orig_run = subprocess.run

    def fake_timeout_run(cmd, **kw):
        c_list = [str(x) for x in cmd]
        if "--stats-json" in c_list:
            out_s = c_list[c_list.index("--output") + 1]
            seen_calls.append(out_s)
            assert kw.get("timeout") is not None and float(kw["timeout"]) > 0
            if out_s == str(sh1.out_path):
                raise subprocess.TimeoutExpired(c_list, timeout=float(kw["timeout"]))
            out_p = Path(out_s)
            st_p = Path(c_list[c_list.index("--stats-json") + 1])
            _write_real_golden_vcf_gz(out_p, max_records=2, chrom_override="chr1")
            st_p.write_text('{"cpu_seconds": 1.0, "exceptions_caught": 0}\n', encoding="utf-8")
            return subprocess.CompletedProcess(c_list, 0, "", "")
        return orig_run(c_list, **kw)

    monkeypatch.setattr(orch.subprocess, "run", fake_timeout_run)
    ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "timeout_ledger.jsonl")
    run_pod_compute_and_harvest_live(
        plan_to,
        ledger=ledger,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_run,
        compute_only=True,
    )

    assert _is_arm_invocation_complete(sh0) is True
    assert _is_arm_invocation_complete(sh1) is False
    assert _is_arm_invocation_timed_out(sh1) is True
    assert _is_arm_invocation_complete(sh2) is True
    merged_stats = json.loads(arm_a.stats_json_path.read_text(encoding="utf-8"))
    assert merged_stats["timed_out_shards"] == [sh1.contig]
    assert arm_a.out_path.is_file() and Path(f"{arm_a.out_path}.tbi").is_file()

    # Re-running must skip sh1 (already recorded timed_out) without re-invoking subprocess!
    seen_calls.clear()
    ledger2 = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "timeout_ledger2.jsonl")
    run_pod_compute_and_harvest_live(
        plan_to,
        ledger=ledger2,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_run,
        compute_only=True,
    )
    assert seen_calls == []


def test_fix1_p1_non_wgs_eliminates_24_contig_shard_explosion_and_empty_contig_scans(
    oci_tmp_dir: Path,
) -> None:
    """
    Verify Fix 1:
    1. Pod P1 non-WGS cohorts (targeted panels, amplicons, UMI capture, CRISPR, RNA, WES)
       produce ZERO multi-contig shard explosions (`contig_shards == ()` on every arm),
       routing curated panel BEDs/regions (`C08-D3` chr13 FLT3, `C07-D1` HD780 BED,
       `C06-D2` HD829 BED, `C06-D4` MOESM10 BED, `C13-D1`/`C18-D1` chr17 TP53) and
       `.crai`/`.bai` covered-contig targets with zero empty-contig scans.
    2. WGS pods (`P3`, `P4a`, `P8c`, `P9`) preserve 24-contig WGS sharding on `Arm_B1`/`Arm_B2`.
    """
    from lib.caller_arms import GRCH38_PRIMARY_CONTIGS

    # 1. Full P1 plan against DEFAULT_MANIFEST: zero multi-shard invocations across all 36 P1 datasets
    p1_plan = build_colocated_pod_execution_plan(
        "P1",
        manifest_path=DEFAULT_MANIFEST,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info={"locked": True, "gate_g_mask": "all", "provenance": "live_issue185"},
        include_unseen_soc=False,
    )
    exec_p1 = [inv for inv in p1_plan.arm_invocations if inv.argv and inv.mode != "soc_published"]
    p1_shards = sum(len(inv.contig_shards) if inv.contig_shards else 1 for inv in exec_p1)
    assert all(len(inv.contig_shards) == 0 for inv in exec_p1)
    assert p1_shards == len(exec_p1) < 11_500  # Down from 86,458 shard runs (-87%)

    by_ds: dict[str, list] = {}
    for inv in exec_p1:
        by_ds.setdefault(inv.dataset_id, []).append(inv)

    # C08-D3 (FLT3-ITD): strictly 1 unsharded chr13 FLT3 region per arm, zero chr1..chr12/chr14..chrY scans
    for inv in by_ds["C08-D3"]:
        if inv.mode == "soc_local":
            continue
        assert "-R" in inv.argv
        reg = inv.argv[inv.argv.index("-R") + 1]
        assert reg.startswith("chr13:28018")

    # C07-D1 (HD780), C06-D2 (HD829), and all 111 C06-D4 items use curated panel BEDs
    for inv in by_ds["C07-D1"]:
        if inv.mode != "soc_local":
            assert inv.argv[-1].endswith("c07d1_horizon_hd780_cfdna_grch38.bed")
    for inv in by_ds["C06-D2"]:
        if inv.mode != "soc_local":
            assert inv.argv[-1].endswith("c06d2_horizon_hd829_myeloid_grch38.bed")
    for inv in by_ds["C06-D4"]:
        if inv.mode != "soc_local":
            assert inv.argv[-1].endswith("c06d4_prjna754686_moesm10_grch38.bed")
    for ds_tp53 in ("C13-D1", "C18-D1"):
        for inv in by_ds[ds_tp53]:
            if inv.mode != "soc_local":
                assert "-R" in inv.argv and inv.argv[inv.argv.index("-R") + 1] == "chr17:7668400-7687600"

    # 2. Staged non-WGS CRAM (C18-D3 + C05-D1) with reads ONLY on chr1 excludes empty chr2..chrY
    p1_staged_mf = oci_tmp_dir / "p1_staged_slice.json"
    _write_verbatim_manifest_slice(
        p1_staged_mf,
        {"P1_C18D3_CRC_SRR13974100", "P1_C05D1_Canary_SRR6244735"},
    )
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    for rel_dest in (
        "a1_cram/C18-D3_CRC_SRR13974100.cram",
        "a1_cram/C05-D1_Canary_SRR6244735.cram",
    ):
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / rel_dest, ref_fa=ref_dst)

    staged_p1_plan = build_colocated_pod_execution_plan(
        "P1",
        manifest_path=p1_staged_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
    )
    for inv in staged_p1_plan.arm_invocations:
        if not inv.argv or inv.mode in ("soc_published", "soc_local"):
            continue
        assert len(inv.contig_shards) == 0
        if "-R" in inv.argv:
            assert inv.argv[inv.argv.index("-R") + 1].startswith("chr1:")
        else:
            bed_used = Path(inv.argv[-1])
            assert bed_used.is_file()
            bed_ctgs = {
                ln.split("\t")[0]
                for ln in bed_used.read_text(encoding="utf-8").splitlines()
                if ln.strip() and not ln.startswith("#")
            }
            assert bed_ctgs == {"chr1", "chr10"}
            empty_22 = ({f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}) - {"chr1", "chr10"}
            assert bed_ctgs.isdisjoint(empty_22)

    # 3. WGS pods (e.g. P4a) preserve 24-contig WGS sharding on Arm_B1 & Arm_B2 (100% resume-compatible)
    p4a_mf = oci_tmp_dir / "p4a_wgs_preserve.json"
    _write_verbatim_manifest_slice(p4a_mf, {"P4_C01D3_HG004_Illumina_2x250"})
    p4a_plan = build_colocated_pod_execution_plan(
        "P4a",
        manifest_path=p4a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B2"),
    )
    for inv in p4a_plan.arm_invocations:
        assert [sh.contig for sh in inv.contig_shards] == list(GRCH38_PRIMARY_CONTIGS)


def test_fix2_deduplicates_identical_arm_b2_cal_and_executes_distinct_arm_b2_cal(
    oci_tmp_dir: Path,
) -> None:
    """
    Verify Fix 2:
    1. When `Arm_B2_cal` has normalized CLI flags identical to `Arm_B2` (e.g. `P8c` `C08-D1` Axelios1),
       `Arm_B2_cal` runs 0 shards in `run_pod_compute_and_harvest_live` and materializes its merged
       `.vcf.gz`, `.vcf.gz.tbi`, and `.stats.json` (`arm_id="Arm_B2_cal"`, `deduped_from_arm="Arm_B2"`)
       directly from `Arm_B2`, evaluating seamlessly in Plane 1.
    2. When `Arm_B2_cal` carries ANY extra calibration flag (`--noise-model`, `--hotspot`,
       `--orientation-bias`, etc., e.g. `P9` `C11-D2` Ultima), `Arm_B2_cal` executes all 24 shards normally.
    """
    from lib.oci_colocated_orchestrator import _is_arm_invocation_complete

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    full_mf = json.loads(Path(DEFAULT_MANIFEST).read_text(encoding="utf-8"))
    p8c_ids = {
        str(it["id"])
        for it in full_mf["items"]
        if it.get("pod_id") == "P8c"
        and it.get("dataset_id") == "C08-D1"
        and str(it.get("dest", "")).endswith((".cram", ".bam"))
    }
    assert len(p8c_ids) == 2

    # Case 1: Identical Arm_B2_cal == Arm_B2 on P8c C08-D1 (paired Axelios1 WGS)
    p8c_mf = oci_tmp_dir / "p8c_c08d1.json"
    p8c_obj = _write_verbatim_manifest_slice(p8c_mf, p8c_ids)
    for it in p8c_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    plan_p8c = build_colocated_pod_execution_plan(
        "P8c",
        manifest_path=p8c_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2", "Arm_B2_cal"),
    )
    b2_inv = next(i for i in plan_p8c.arm_invocations if i.arm_id == "Arm_B2")
    cal_inv = next(i for i in plan_p8c.arm_invocations if i.arm_id == "Arm_B2_cal")
    assert len(b2_inv.contig_shards) == 24
    assert len(cal_inv.contig_shards) == 0
    assert cal_inv.argv == []
    assert "[deduped_from_arm=Arm_B2]" in cal_inv.notes
    assert len(plan_p8c.evaluation_units[0].arm_shard_contigs["Arm_B2_cal"]) == 24

    executed_arm_ids: list[str] = []

    def fake_runner(inv) -> int:
        executed_arm_ids.append(inv.arm_id)
        _write_real_golden_vcf_gz(inv.out_path, max_records=3 if inv.contig == "chr1" else 0, chrom_override="chr1")
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text(
            json.dumps({"cpu_seconds": 1.0, "wall_seconds": 0.5, "peak_rss_kb": 4096, "exceptions_caught": 0}) + "\n",
            encoding="utf-8",
        )
        return 0

    ledger_p8c = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "p8c_dedup_ledger.jsonl")
    res_p8c = run_pod_compute_and_harvest_live(
        plan_p8c,
        ledger=ledger_p8c,
        dry_run=False,
        arm_runner=fake_runner,
        compute_only=True,
    )
    assert res_p8c["executed_arms"] == 24
    assert set(executed_arm_ids) == {"Arm_B2"}  # ZERO Arm_B2_cal shards executed!
    assert _is_arm_invocation_complete(cal_inv) is True
    assert cal_inv.out_path.read_bytes() == b2_inv.out_path.read_bytes()
    assert Path(f"{cal_inv.out_path}.tbi").is_file()
    cal_stats = json.loads(cal_inv.stats_json_path.read_text(encoding="utf-8"))
    assert cal_stats["arm_id"] == "Arm_B2_cal"
    assert cal_stats["deduped_from_arm"] == "Arm_B2"
    assert cal_stats["cpu_seconds"] == pytest.approx(24.0)
    assert any(p.endswith(".Arm_B2_cal.summary.tsv") for p in res_p8c["evaluation_receipts"][0]["summary_tsvs"])

    # Standalone --arms Arm_B2_cal (without Arm_B2 in plan) runs all 24 shards normally
    plan_cal_only = build_colocated_pod_execution_plan(
        "P8c",
        manifest_path=p8c_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2_cal",),
    )
    assert len(plan_cal_only.arm_invocations[0].contig_shards) == 24

    # Case 2a: Distinct nm005-only Arm_B2_cal != Arm_B2 on P9 C11-D2 (Ultima --noise-model=0.005 -> Item 2b 3-contig stratum)
    p9_ids = {
        str(it["id"])
        for it in full_mf["items"]
        if it.get("pod_id") == "P9"
        and it.get("dataset_id") == "C11-D2"
        and str(it.get("dest", "")).endswith((".cram", ".bam"))
    }
    assert len(p9_ids) == 2
    p9_mf = oci_tmp_dir / "p9_c11d2.json"
    _write_verbatim_manifest_slice(p9_mf, p9_ids)
    plan_p9 = build_colocated_pod_execution_plan(
        "P9",
        manifest_path=p9_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2", "Arm_B2_cal"),
    )
    cal_p9 = next(i for i in plan_p9.arm_invocations if i.arm_id == "Arm_B2_cal")
    assert [sh.contig for sh in cal_p9.contig_shards] == ["chr1", "chr21", "chr22"]
    assert "--noise-model=0.005" in cal_p9.argv
    assert "[deduped_from_arm=Arm_B2]" not in cal_p9.notes

    # Case 2b: Distinct hotspot Arm_B2_cal != Arm_B2 on P8a C03-D1 (--hotspot=builtin-solid -> full 24 contigs)
    p8a_mf = oci_tmp_dir / "p8a_c03d1_hotspot.json"
    _write_verbatim_manifest_slice(
        p8a_mf,
        {"P8_C03D1_HG008_BCM_ILMN_T_195x", "P8_C03D1_HG008_BCM_ILMN_N_D_169x"},
    )
    plan_p8a = build_colocated_pod_execution_plan(
        "P8a",
        manifest_path=p8a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2", "Arm_B2_cal"),
    )
    cal_p8a = next(i for i in plan_p8a.arm_invocations if i.arm_id == "Arm_B2_cal")
    assert len(cal_p8a.contig_shards) == 24
    assert "--hotspot=builtin-solid" in cal_p8a.argv
    assert "[deduped_from_arm=Arm_B2]" not in cal_p8a.notes


def test_fix3_wgs_arm_b1_gateg_scoped_to_3contig_stratum_with_resume_and_forensics_parity(
    oci_tmp_dir: Path,
) -> None:
    """
    Verify Fix 3:
    1. On WGS cohorts where `Arm_B1` runs 24 contigs, `Arm_B1_gateG` is scoped to the 3
       span-matched contigs `('chr1', 'chr21', 'chr22')` unless all 24 `Arm_B1_gateG` shards
       are already complete on disk.
    2. Both Plane-1 evaluation (`rtg`/`aardvark`/`evaluate_unit_arms`) AND
       `extract_unit_forensics_and_minibam` filter `eval_bed` to `('chr1', 'chr21', 'chr22')`
       for 3-contig `Arm_B1_gateG`, preventing false FNs on `chr2..chr20`.
    """
    import pyarrow.parquet as pq

    p4a_mf = oci_tmp_dir / "p4a_gateg.json"
    _write_verbatim_manifest_slice(p4a_mf, {"P4_C01D3_HG004_Illumina_2x250"})
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    cram_p4a = oci_tmp_dir / "prestage" / "pods" / "P4" / "C01-D3_HG004_Illumina_2x250.cram"
    _write_real_colo829_cram31_slice(cram_p4a, ref_fa=ref_dst)

    # Seed truth VCF + multi-contig truth HC BED containing BOTH chr1 and chr2 intervals;
    # include a truth variant on chr2 so an unfiltered 22-autosome forensics BED would emit a false chr2 FN!
    truth_dir = oci_tmp_dir / "prestage" / "static" / "truth"
    truth_dir.mkdir(parents=True, exist_ok=True)
    truth_bed = truth_dir / "HG004_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
    s3_txt = S3_TEST_BED.read_text(encoding="utf-8").rstrip("\n")
    truth_bed.write_text(f"{s3_txt}\nchr2\t10000\t20000\n", encoding="utf-8")

    # Build truth VCF with 2 records on chr1 + 1 record on chr2:15000
    plain_truth = truth_dir / "tmp_truth_chr1_chr2.vcf"
    hdr_lines: list[str] = []
    chr1_recs: list[str] = []
    for raw in GOLDEN_SIMPLE_VCF.read_text(encoding="utf-8").splitlines(keepends=True):
        if raw.startswith("#CHROM"):
            for raw_f in Path(f"{ref_dst}.fai").read_text(encoding="utf-8").splitlines():
                cf = raw_f.split("\t")
                if len(cf) >= 2 and cf[1].isdigit():
                    hdr_lines.append(f"##contig=<ID={cf[0]},length={cf[1]}>\n")
            hdr_lines.append(raw)
        elif raw.startswith("#"):
            hdr_lines.append(raw)
        elif len(chr1_recs) < 2:
            cols = raw.split("\t")
            cols[0] = "chr1"
            chr1_recs.append("\t".join(cols))
    chr2_cols = chr1_recs[0].split("\t")
    chr2_cols[0] = "chr2"
    chr2_cols[1] = "15000"
    plain_truth.write_text("".join([*hdr_lines, *chr1_recs, "\t".join(chr2_cols)]), encoding="utf-8")
    truth_vcf = truth_dir / "HG004_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    with open(truth_vcf, "wb") as out_fh:
        subprocess.check_call([str(BGZIP_BIN), "-c", str(plain_truth)], stdout=out_fh)
    subprocess.check_call([str(TABIX_BIN), "-p", "vcf", "-f", str(truth_vcf)])
    plain_truth.unlink(missing_ok=True)

    gate_info = {"locked": True, "gate_g_mask": "all", "provenance": "live_issue185"}
    plan_scoped = build_colocated_pod_execution_plan(
        "P4a",
        manifest_path=p4a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info=gate_info,
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B1_gateG"),
    )
    b1_inv = next(i for i in plan_scoped.arm_invocations if i.arm_id == "Arm_B1")
    gg_inv = next(i for i in plan_scoped.arm_invocations if i.arm_id == "Arm_B1_gateG")
    assert len(b1_inv.contig_shards) == 24
    assert [sh.contig for sh in gg_inv.contig_shards] == ["chr1", "chr21", "chr22"]
    assert plan_scoped.evaluation_units[0].arm_shard_contigs["Arm_B1_gateG"] == ("chr1", "chr21", "chr22")

    def fake_runner(inv) -> int:
        if inv.contig == "chr1":
            _write_real_golden_vcf_gz(inv.out_path, max_records=2, chrom_override="chr1")
        elif inv.contig == "chr2":
            _write_real_golden_vcf_gz(inv.out_path, max_records=1, chrom_override="chr2")
        else:
            _write_real_golden_vcf_gz(inv.out_path, max_records=0, chrom_override="chr1")
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text(
            json.dumps({"cpu_seconds": 0.5, "wall_seconds": 0.25, "peak_rss_kb": 4096, "exceptions_caught": 0}) + "\n",
            encoding="utf-8",
        )
        return 0

    eval_bed_by_arm: dict[str, Path] = {}

    def fake_eval_runner(cmd, **kw):
        c_list = [str(x) for x in cmd]
        if "vcfeval" in c_list:
            od = Path(c_list[c_list.index("-o") + 1])
            eb = Path(c_list[c_list.index("-e") + 1])
            eval_bed_by_arm[f"rtg:{od.name}"] = eb
            od.mkdir(parents=True, exist_ok=True)
            (od / "summary.txt").write_text(
                "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
                "---------------------------------------------------------------------------------------------------\n"
                "None                       2              2          0          0     1.0000       1.0000     1.0000\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        if "aardvark" in Path(c_list[0]).name and "compare" in c_list:
            od = Path(c_list[c_list.index("--output-dir") + 1])
            eb = Path(c_list[c_list.index("--regions") + 1])
            eval_bed_by_arm[f"aardvark:{od.name}"] = eb
            od.mkdir(parents=True, exist_ok=True)
            (od / "summary.tsv").write_text(
                "##aardvark_version 1.3.0\n"
                "comparison\tregion_label\tvariant_type\ttruth_total\ttruth_tp\ttruth_fn\t"
                "query_total\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\n"
                "GT\tALL\tALL\t2\t2\t0\t2\t2\t0\t1.0000\t1.0000\t1.0000\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        return subprocess.run(c_list, **kw)

    Path(f"{ref_dst}.sdf").mkdir(parents=True, exist_ok=True)
    ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "gateg_3ctg_ledger.jsonl")
    res = run_pod_compute_and_harvest_live(
        plan_scoped,
        ledger=ledger,
        dry_run=False,
        arm_runner=fake_runner,
        eval_subprocess_runner=fake_eval_runner,
        compute_only=True,
    )
    assert res["executed_arms"] == 24 + 3  # 24 Arm_B1 + 3 Arm_B1_gateG shards

    gg_eval_beds = [p for k, p in eval_bed_by_arm.items() if k.endswith(".Arm_B1_gateG")]
    assert len(gg_eval_beds) == 2
    for eb in gg_eval_beds:
        eb_ctgs = {
            ln.split("\t")[0]
            for ln in eb.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.startswith("#")
        }
        assert eb_ctgs == {"chr1"} and "chr2" not in eb_ctgs

    gg_pq = next((plan_scoped.results_dir / "C01").glob("*.Arm_B1_gateG.forensics.parquet"))
    gg_tbl = pq.read_table(gg_pq)
    gg_chroms = set(gg_tbl.column("chrom").to_pylist())
    assert "chr2" not in gg_chroms, f"3-contig Arm_B1_gateG forensics leaked chr2 loci: {gg_chroms}"

    # Finally, if all 24 Arm_B1_gateG shards ARE already complete on disk, preserve all 24 shards
    from lib.caller_arms import GRCH38_PRIMARY_CONTIGS

    calls_c01 = plan_scoped.calls_dir / "C01-D3"
    stats_c01 = plan_scoped.stats_dir / "C01-D3"
    for ctg in GRCH38_PRIMARY_CONTIGS:
        sh_vcf = calls_c01 / f"{gg_inv.item_id}.Arm_B1_gateG.shard_{ctg}.vcf.gz"
        sh_st = stats_c01 / f"{gg_inv.item_id}.Arm_B1_gateG.shard_{ctg}.stats.json"
        if not sh_vcf.is_file():
            _write_real_golden_vcf_gz(sh_vcf, max_records=0, chrom_override="chr1")
        sh_st.write_text('{"cpu_seconds": 0.25, "exceptions_caught": 0}\n', encoding="utf-8")

    plan_precompleted = build_colocated_pod_execution_plan(
        "P4a",
        manifest_path=p4a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info=gate_info,
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B1_gateG"),
    )
    gg_pre = next(i for i in plan_precompleted.arm_invocations if i.arm_id == "Arm_B1_gateG")
    assert len(gg_pre.contig_shards) == 24


def test_wgs_72000s_shard_timeout_preserves_non_wgs_and_arm_a_timeouts(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify preseted ONT/HiFi long-read WGS modern per-shard timeout ceiling is 36000s (10h),
    un-preseted ONT/HiFi Arm_B1/Arm_B1_gateG caps at 10800s (3h), ALL short-read (non-ONT/non-HiFi)
    WGS modern shards cap at 14400s (4h) to fail-fast on hotspots like C03-D1 chr2, legacy Arm_A
    stays 14400s, non-WGS / panel shards stay 36000s, and unsharded non-WGS invocations stay None.
    """
    from lib.caller_arms import ArmInvocation
    from lib.oci_colocated_orchestrator import (
        _ARM_A_SHARD_TIMEOUT_SEC,
        _LONG_READ_WGS_SHARD_TIMEOUT_SEC,
        _NON_WGS_SHARD_TIMEOUT_SEC,
        _SHORT_READ_WGS_SHARD_TIMEOUT_SEC,
        _UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC,
        _WGS_SHARD_TIMEOUT_SEC,
        _is_long_read_or_non_illumina_wgs_invocation,
        _resolve_shard_timeout_sec,
    )

    for env_k in (
        "VARDICTRUST_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_SHORT_READ_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_LONG_READ_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_NON_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_ARM_A_SHARD_TIMEOUT_SEC",
    ):
        monkeypatch.delenv(env_k, raising=False)

    assert _LONG_READ_WGS_SHARD_TIMEOUT_SEC == 36000.0
    assert _WGS_SHARD_TIMEOUT_SEC == 36000.0
    assert _UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC == 10800.0
    assert _SHORT_READ_WGS_SHARD_TIMEOUT_SEC == 14400.0
    assert _NON_WGS_SHARD_TIMEOUT_SEC == 36000.0
    assert _ARM_A_SHARD_TIMEOUT_SEC == 14400.0

    # 1a. Real P8a C03-D1 195x/169x Illumina somatic WGS anchor caps at 14400s (4h)
    p8a_mf = oci_tmp_dir / "p8a_timeout_ceil.json"
    _write_verbatim_manifest_slice(
        p8a_mf,
        {"P8_C03D1_HG008_BCM_ILMN_T_195x", "P8_C03D1_HG008_BCM_ILMN_N_D_169x"},
    )
    plan_p8a = build_colocated_pod_execution_plan(
        "P8a",
        manifest_path=p8a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info={"locked": True, "gate_g_mask": "all", "provenance": "live_issue185"},
        available_presets=("germline", "somatic", "wgs", "wes", "amplicon", "ctdna"),
        include_unseen_soc=False,
    )
    by_arm = {inv.arm_id: inv for inv in plan_p8a.arm_invocations}
    for modern_arm in ("Arm_B1", "Arm_B1_gateG", "Arm_B2", "Arm_B2_cal", "SubArm_fisher"):
        shards = by_arm[modern_arm].contig_shards
        assert len(shards) >= 3
        for sh in shards:
            assert _resolve_shard_timeout_sec(sh) == 14400.0
    for sh_a in by_arm["Arm_A"].contig_shards:
        assert _resolve_shard_timeout_sec(sh_a) == 14400.0

    # 1b. --preset hifi|ont & long-read sub-arms keep 36000s (10h), un-preseted Arm_B1 on ONT/HiFi caps at 10800s (3h),
    #     and non-ONT/non-HiFi short-read WGS (Ultima/Axelios/Onso) caps at 14400s (4h)
    p4b_mf = oci_tmp_dir / "p4b_timeout_ceil.json"
    _write_verbatim_manifest_slice(p4b_mf, {"P4b_C16D3_HG005_ONT_R1041_SUP_PAW88001"})
    plan_p4b = build_colocated_pod_execution_plan(
        "P4b",
        manifest_path=p4b_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info={"locked": True, "gate_g_mask": "all", "provenance": "live_issue185"},
        include_unseen_soc=False,
        arms_filter=("Arm_A", "Arm_B1", "Arm_B2", "SubArm_fisher"),
    )
    by_arm_ont = {inv.arm_id: inv for inv in plan_p4b.arm_invocations}
    assert [sh.contig for sh in by_arm_ont["Arm_B1"].contig_shards] == ["chr1", "chr21", "chr22"]
    for sh_b1 in by_arm_ont["Arm_B1"].contig_shards:
        assert _is_long_read_or_non_illumina_wgs_invocation(sh_b1) is False
        assert _resolve_shard_timeout_sec(sh_b1) == 10800.0
    for modern_arm in ("Arm_B2", "SubArm_fisher"):
        for sh in by_arm_ont[modern_arm].contig_shards:
            assert _is_long_read_or_non_illumina_wgs_invocation(sh) is True
            assert _resolve_shard_timeout_sec(sh) == 36000.0
    for sh_a in by_arm_ont["Arm_A"].contig_shards:
        assert _resolve_shard_timeout_sec(sh_a) == 14400.0

    for ds_id, item_id, expected_sec in (
        ("C15-D3", "P10_C15D3_HG008_Revio_HiFi_T_106x", 36000.0),
        ("C11-D2", "P9_C11D2_HG008_Ultima_T_157x", 14400.0),
        ("C08-D1", "P8_C08D1_HG008_Axelios1_T_119X", 14400.0),
    ):
        lr_shard = ArmInvocation(
            arm_id="Arm_B2",
            dataset_id=ds_id,
            item_id=item_id,
            argv=["vardictrust", "-G", "ref.fa", "-b", f"{item_id}.cram", "-N", "SM", "--compat=off", "-R", "chr1:1-100000", "--output", "o.vcf.gz", "--stats-json", "s.json", "--tbi"],
            out_path=oci_tmp_dir / f"{item_id}.vcf.gz",
            stats_json_path=oci_tmp_dir / f"{item_id}.stats.json",
            expected_unsupported=False,
            mode="somatic",
            ref_fasta_id="GRCh38_GIABv3",
            notes="WGS shard",
            contig="chr1",
        )
        assert _resolve_shard_timeout_sec(lr_shard) == expected_sec

    # 2. Unsharded P1 non-WGS / panel invocations remain None; sharded non-WGS / panel shards remain 36000s
    p1_mf = oci_tmp_dir / "p1_non_wgs_timeout.json"
    _write_verbatim_manifest_slice(p1_mf, {"P1_C05D1_Canary_SRR6244735"})
    plan_p1 = build_colocated_pod_execution_plan(
        "P1",
        manifest_path=p1_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B2"),
    )
    for inv_p1 in plan_p1.arm_invocations:
        assert inv_p1.contig is None
        assert _resolve_shard_timeout_sec(inv_p1) is None

    for non_wgs_ds in ("C02-D1", "C04-D2", "C05-D1", "C07-D1", "C08-D3", "HPC-5"):
        panel_shard = ArmInvocation(
            arm_id="Arm_B1",
            dataset_id=non_wgs_ds,
            item_id=f"{non_wgs_ds}_item",
            argv=["vardictrust", "-G", "ref.fa", "-b", "in.cram", "-N", "SM", "--compat=off", "-R", "chr1:1-100000", "--output", "o.vcf.gz", "--stats-json", "s.json", "--tbi"],
            out_path=oci_tmp_dir / f"{non_wgs_ds}.vcf.gz",
            stats_json_path=oci_tmp_dir / f"{non_wgs_ds}.stats.json",
            expected_unsupported=False,
            mode="simple",
            ref_fasta_id="GRCh38.d1.vd1",
            notes="Non-WGS shard",
            contig="chr1",
        )
        assert _resolve_shard_timeout_sec(panel_shard) == 36000.0


def test_resume_retries_timed_out_shard_when_recorded_timeout_lt_effective_and_skips_when_ge(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Verify RESUME-SKIP previously TIMED_OUT skips ONLY when recorded timeout_sec >= current
    effective timeout_sec, and automatically retries + re-merges when recorded timeout_sec <
    current effective timeout_sec (even if the pod ledger previously recorded COMPLETED).
    """
    import gzip
    import lib.oci_colocated_orchestrator as orch
    from lib.oci_colocated_orchestrator import _is_arm_invocation_complete, _is_arm_invocation_timed_out

    for env_k in ("VARDICTRUST_SHARD_TIMEOUT_SEC", "VARDICTRUST_WGS_SHARD_TIMEOUT_SEC"):
        monkeypatch.delenv(env_k, raising=False)

    p4b_slice = oci_tmp_dir / "p4b_retry_timeout.json"
    _write_verbatim_manifest_slice(p4b_slice, {"P4b_C16D3_HG005_ONT_R1041_SUP_PAW88001"})
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    cram_dst = oci_tmp_dir / "prestage" / "pods" / "P4b" / "C16-D3_HG005_ONT_R1041_SUP_PAW88001.cram"
    _write_real_colo829_cram31_slice(cram_dst, ref_fa=ref_dst)

    # Use 3-contig ONT WGS SubArm_fisher (chr1, chr21, chr22) so ONT WGS 36000s timeout applies
    plan = build_colocated_pod_execution_plan(
        "P4b",
        manifest_path=p4b_slice,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("SubArm_fisher",),
    )
    fisher_inv = plan.arm_invocations[0]
    sh_chr1, sh_chr21, sh_chr22 = fisher_inv.contig_shards

    seen_timeouts: list[tuple[str, float | None]] = []
    should_timeout_chr21 = True
    orig_run = subprocess.run

    def fake_run(cmd, **kw):
        c_list = [str(x) for x in cmd]
        if "--stats-json" in c_list:
            out_s = c_list[c_list.index("--output") + 1]
            to_val = kw.get("timeout")
            seen_timeouts.append((out_s, float(to_val) if to_val is not None else None))
            if out_s == str(sh_chr21.out_path) and should_timeout_chr21:
                assert to_val is not None
                raise subprocess.TimeoutExpired(c_list, timeout=float(to_val))
            out_p = Path(out_s)
            st_p = Path(c_list[c_list.index("--stats-json") + 1])
            ctg_for_vcf = "chr21" if out_s == str(sh_chr21.out_path) else "chr1"
            max_recs = 1 if out_s in (str(sh_chr1.out_path), str(sh_chr21.out_path)) else 0
            _write_real_golden_vcf_gz(out_p, max_records=max_recs, chrom_override=ctg_for_vcf)
            st_p.write_text('{"cpu_seconds": 2.0, "wall_seconds": 1.0, "exceptions_caught": 0}\n', encoding="utf-8")
            return subprocess.CompletedProcess(c_list, 0, "", "")
        return orig_run(c_list, **kw)

    monkeypatch.setattr(orch.subprocess, "run", fake_run)
    shared_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "retry_timeout_ledger.jsonl")

    # Phase 1: Simulate lower 18000s ceiling where sh_chr21 times out at 18000.0s
    monkeypatch.setenv("VARDICTRUST_SHARD_TIMEOUT_SEC", "18000")
    run_pod_compute_and_harvest_live(
        plan,
        ledger=shared_ledger,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=None,
        compute_only=True,
    )
    assert [t for _, t in seen_timeouts] == [18000.0, 18000.0, 18000.0]
    assert _is_arm_invocation_timed_out(sh_chr21) is True  # 18000.0 >= 18000.0
    rec_18k = json.loads(sh_chr21.stats_json_path.read_text(encoding="utf-8"))
    assert rec_18k["timed_out"] is True and rec_18k["timeout_sec"] == 18000.0
    merged_stats_1 = json.loads(fisher_inv.stats_json_path.read_text(encoding="utf-8"))
    assert merged_stats_1["timed_out_shards"] == ["chr21"]

    # Phase 2: While effective timeout is <= recorded (e.g. 18000s or 15000s), RESUME-SKIP skips sh_chr21
    seen_timeouts.clear()
    capsys.readouterr()
    fresh_ledger_same_cap = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "same_cap_ledger.jsonl")
    monkeypatch.setenv("VARDICTRUST_SHARD_TIMEOUT_SEC", "15000")
    assert _is_arm_invocation_timed_out(sh_chr21) is True  # 18000.0 >= 15000.0
    monkeypatch.setenv("VARDICTRUST_SHARD_TIMEOUT_SEC", "18000")
    run_pod_compute_and_harvest_live(
        plan,
        ledger=fresh_ledger_same_cap,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=None,
        compute_only=True,
    )
    assert seen_timeouts == []
    out_phase2 = capsys.readouterr().out
    assert "RESUME-SKIP previously TIMED_OUT" in out_phase2

    # Phase 3: Raise ceiling to default ONT 36000s (recorded 18000.0 < effective 36000.0).
    # Even against `shared_ledger` (which already recorded COMPLETED!), sh_chr21 MUST automatically retry,
    # while complete shards sh_chr1 & sh_chr22 remain skipped, and merged VCF + stats are rebuilt cleanly!
    monkeypatch.delenv("VARDICTRUST_SHARD_TIMEOUT_SEC", raising=False)
    assert _is_arm_invocation_timed_out(sh_chr21) is False  # 18000.0 < 36000.0
    should_timeout_chr21 = False
    seen_timeouts.clear()
    capsys.readouterr()

    run_pod_compute_and_harvest_live(
        plan,
        ledger=shared_ledger,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=None,
        compute_only=True,
    )
    assert seen_timeouts == [(str(sh_chr21.out_path), 36000.0)]
    out_phase3 = capsys.readouterr().out
    assert "RETRY previously TIMED_OUT" in out_phase3
    assert _is_arm_invocation_complete(sh_chr21) is True
    assert _is_arm_invocation_timed_out(sh_chr21) is False

    merged_stats_3 = json.loads(fisher_inv.stats_json_path.read_text(encoding="utf-8"))
    assert "timed_out_shards" not in merged_stats_3
    assert merged_stats_3["cpu_seconds"] == pytest.approx(6.0)
    with gzip.open(fisher_inv.out_path, "rt", encoding="utf-8") as gz_fh:
        merged_chroms = {
            ln.split("\t", 1)[0]
            for ln in gz_fh
            if ln and not ln.startswith("#")
        }
    assert merged_chroms == {"chr1", "chr21"}

    # Phase 4: Now that all 3 shards are complete (0 retryable timeouts), pod-level COMPLETED skips cleanly
    seen_timeouts.clear()
    run_pod_compute_and_harvest_live(
        plan,
        ledger=shared_ledger,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=None,
        compute_only=True,
    )
    assert seen_timeouts == []


def test_prepare_truth_vcf_for_eval_normalizes_seqc2_and_colo829_preserves_giab(
    oci_tmp_dir: Path,
) -> None:
    """
    Verify `_prepare_truth_vcf_for_eval`:
    1. Normalizes 8-column sites-only SEQC2 v1.2.1 truth VCFs (`FILTER=PASS;HighConf`,
       `PASS;MedConf`, no FORMAT/SAMPLE) into a BGZF+tabix single-sample `TRUTH` VCF
       with `FORMAT=GT` (`0/1`) and `FILTER=PASS` (keeping non-PASS filters intact) so
       `rtg vcfeval` / `aardvark compare` do not report `0 total baseline variants`.
    2. Normalizes 11-column 2-sample GT-less COLO829 truth VCFs (`FORMAT=AD:DP:AF`) into
       single-sample `TRUTH` `GT=0/1` BGZF+tabix.
    3. Passes standard single-sample GIAB benchmark VCFs (`FORMAT=GT:...`, `FILTER=PASS`)
       through untouched without rewriting.
    """
    import gzip

    from lib.oci_colocated_orchestrator import (
        _prepare_truth_vcf_for_eval,
        _truth_vcf_needs_eval_normalization,
    )

    prep = oci_tmp_dir / "eval_prep"
    env = dict(os.environ)
    env["PATH"] = f"{BGZIP_BIN.parent}:{env.get('PATH', '')}"

    # 1. SEQC2 v1.2.1 sites-only 8-col VCF with composite PASS;HighConf / PASS;MedConf + LowConf
    seqc2_plain = oci_tmp_dir / "SEQC2_test.vcf"
    seqc2_plain.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        '##FILTER=<ID=HighConf,Description="High confidence">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t877772\t.\tG\tC\t.\tPASS;HighConf\tSOMATIC\n"
        "chr1\t900100\t.\tT\tTA\t.\tPASS;MedConf\tSOMATIC\n"
        "chr1\t900200\t.\tA\tG\t.\tLowConf\tSOMATIC\n",
        encoding="utf-8",
    )
    seqc2_gz = oci_tmp_dir / "SEQC2_test.vcf.gz"
    with open(seqc2_gz, "wb") as out_fh:
        subprocess.check_call([str(BGZIP_BIN), "-c", str(seqc2_plain)], stdout=out_fh)
    subprocess.check_call([str(TABIX_BIN), "-p", "vcf", "-f", str(seqc2_gz)])

    assert _truth_vcf_needs_eval_normalization(seqc2_gz) is True
    norm_seqc2 = _prepare_truth_vcf_for_eval(seqc2_gz, prep, env=env, runner=subprocess.run)
    assert norm_seqc2 != seqc2_gz
    assert norm_seqc2.is_file() and Path(f"{norm_seqc2}.tbi").is_file()
    with gzip.open(norm_seqc2, "rt", encoding="utf-8") as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip()]
    assert any(ln.startswith("##FORMAT=<ID=GT,") for ln in lines)
    assert "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH" in lines
    data_rows = [ln.split("\t") for ln in lines if not ln.startswith("#")]
    assert len(data_rows) == 3
    assert [r[6] for r in data_rows] == ["PASS", "PASS", "LowConf"]
    assert all(len(r) == 10 and r[8] == "GT" and r[9] == "0/1" for r in data_rows)

    # 2. COLO829 11-col 2-sample GT-less plain VCF (FORMAT=AD:DP:AF)
    colo_plain = oci_tmp_dir / "COLO829_test.vcf"
    colo_plain.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCOLO-829BL\tCOLO-829T\n"
        "chr1\t183198\t.\tC\tT\t.\tPASS\tTYPE=SNV\tAD:DP:AF\t241,0:241:0\t120,40:160:0.25\n",
        encoding="utf-8",
    )
    assert _truth_vcf_needs_eval_normalization(colo_plain) is True
    norm_colo = _prepare_truth_vcf_for_eval(colo_plain, prep, env=env, runner=subprocess.run)
    assert norm_colo.is_file() and Path(f"{norm_colo}.tbi").is_file()
    with gzip.open(norm_colo, "rt", encoding="utf-8") as fh:
        colo_rows = [ln.rstrip("\r\n").split("\t") for ln in fh if ln.strip() and not ln.startswith("#")]
    assert len(colo_rows) == 1
    assert colo_rows[0][6] == "PASS" and colo_rows[0][8] == "GT" and colo_rows[0][9] == "0/1"

    # 3. Standard single-sample GIAB VCF with GT and FILTER=PASS passes through untouched
    giab_plain = oci_tmp_dir / "GIAB_test.vcf"
    giab_plain.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        "chr1\t602113\t.\tT\tTGCCCA\t50\tPASS\t.\tGT\t1/1\n",
        encoding="utf-8",
    )
    giab_gz = oci_tmp_dir / "GIAB_test.vcf.gz"
    with open(giab_gz, "wb") as out_fh:
        subprocess.check_call([str(BGZIP_BIN), "-c", str(giab_plain)], stdout=out_fh)
    subprocess.check_call([str(TABIX_BIN), "-p", "vcf", "-f", str(giab_gz)])
    assert _truth_vcf_needs_eval_normalization(giab_gz) is False
    passthru = _prepare_truth_vcf_for_eval(giab_gz, prep, env=env, runner=subprocess.run)
    assert passthru == giab_gz


def test_p7_ont_unpreseted_arm_b1_stratum3_scoping_24shard_preserve_and_10800s_timeout_cap(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify Task 1 (P7 ONT Arm_B1 unblock):
    1. Un-preseted `Arm_B1` (where `--preset ont` is NOT in `argv`) on ONT/nanopore WGS cohorts
       (`P7` `HPC-9b_Hs578_Tumor_ONT` + `HPC-9c_ClinONT`, `P6a` `C16-D4`, `P4b` `C16-D3`) is
       scoped to the 3-contig stratum (`chr1,chr21,chr22`, or `1,21,22` on GRCh37) UNLESS all
       24 shards already exist on disk (preserving completed `P4b`/`P5a`/`P10b`).
    2. `Arm_B2` (`--preset ont`) keeps all 24 contigs and 36000s (10h) timeout; HiFi
       `Arm_B1` (`P7` `HPC-8a`) keeps 24 contigs while capping per-shard timeout at 10800s (3h);
       non-ONT/non-HiFi short-read WGS (`Ultima` `C11-D2`, `Axelios` `C08-D1`, `PacBio Onso` `C11-D1`)
       caps at 14400s (4h).
    """
    from lib.caller_arms import GRCH38_PRIMARY_CONTIGS, ArmInvocation
    from lib.oci_colocated_orchestrator import (
        _is_long_read_or_non_illumina_wgs_invocation,
        _resolve_shard_timeout_sec,
        _scope_invocation_to_stratum3,
    )

    for env_k in (
        "VARDICTRUST_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_LONG_READ_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC",
    ):
        monkeypatch.delenv(env_k, raising=False)

    p7_mf = oci_tmp_dir / "p7_ont_hifi_ilmn.json"
    _write_verbatim_manifest_slice(
        p7_mf,
        {
            "P7_HPC9b_Hs578_Tumor_ONT",
            "P7_HPC9b_Hs578_Normal_ONT",
            "P7_HPC9c_ClinONT_barcode01_cram",
            "P7_HPC8a_Hs578_Tumor_HiFi",
            "P7_HPC8a_Hs578_Normal_HiFi",
            "P7_C03D4_Hs578_Tumor_Illumina",
            "P7_C03D4_Hs578_Normal_Illumina",
        },
    )
    plan_p7 = build_colocated_pod_execution_plan(
        "P7",
        manifest_path=p7_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B2"),
    )
    invs_by_ds_arm = {(inv.dataset_id, inv.arm_id): inv for inv in plan_p7.arm_invocations}
    ev_by_ds = {ev.dataset_id: ev for ev in plan_p7.evaluation_units}

    # (a) HPC-9b & HPC-9c ONT un-preseted Arm_B1 -> 3-contig stratum + 10800s timeout; Arm_B2 (--preset ont) -> 24 contigs + 36000s
    for ont_ds in ("HPC-9b", "HPC-9c"):
        ont_b1 = invs_by_ds_arm[(ont_ds, "Arm_B1")]
        ont_b2 = invs_by_ds_arm[(ont_ds, "Arm_B2")]
        assert "--preset" not in ont_b1.argv
        assert [sh.contig for sh in ont_b1.contig_shards] == ["chr1", "chr21", "chr22"]
        assert "[stratum3=chr1,chr21,chr22]" in ont_b1.notes
        assert ev_by_ds[ont_ds].arm_shard_contigs["Arm_B1"] == ("chr1", "chr21", "chr22")
        for sh in ont_b1.contig_shards:
            assert _is_long_read_or_non_illumina_wgs_invocation(sh) is False
            assert _resolve_shard_timeout_sec(sh) == 10800.0

        assert "--preset" in ont_b2.argv and ont_b2.argv[ont_b2.argv.index("--preset") + 1] == "ont"
        assert [sh.contig for sh in ont_b2.contig_shards] == list(GRCH38_PRIMARY_CONTIGS)
        for sh in ont_b2.contig_shards:
            assert _is_long_read_or_non_illumina_wgs_invocation(sh) is True
            assert _resolve_shard_timeout_sec(sh) == 36000.0

    # (b) HPC-8a HiFi un-preseted Arm_B1 keeps 24 contigs, capped at 10800s; Arm_B2 (--preset hifi) keeps 36000s
    hifi_b1 = invs_by_ds_arm[("HPC-8a", "Arm_B1")]
    hifi_b2 = invs_by_ds_arm[("HPC-8a", "Arm_B2")]
    assert len(hifi_b1.contig_shards) == 24
    for sh in hifi_b1.contig_shards:
        assert _is_long_read_or_non_illumina_wgs_invocation(sh) is False
        assert _resolve_shard_timeout_sec(sh) == 10800.0
    for sh in hifi_b2.contig_shards:
        assert _is_long_read_or_non_illumina_wgs_invocation(sh) is True
        assert _resolve_shard_timeout_sec(sh) == 36000.0

    # (c) C03-D4 Illumina WGS Arm_B1 keeps 24 contigs and 14400s short-read timeout
    ilmn_b1 = invs_by_ds_arm[("C03-D4", "Arm_B1")]
    assert len(ilmn_b1.contig_shards) == 24
    assert all(_resolve_shard_timeout_sec(sh) == 14400.0 for sh in ilmn_b1.contig_shards)

    # (d) Non-Illumina short-read WGS (Ultima C11-D2, Axelios C08-D1, PacBio Onso C11-D1) ALSO cap at 14400s (4h)!
    for non_ilmn_ds, non_ilmn_item in (
        ("C11-D2", "P9_C11D2_HG008_Ultima_T_157x"),
        ("C08-D1", "P8_C08D1_HG008_Axelios1_T_119X"),
        ("C11-D1", "P8_C11D1_HG008_Onso_T_136x"),
    ):
        non_ilmn_b1 = ArmInvocation(
            arm_id="Arm_B1",
            dataset_id=non_ilmn_ds,
            item_id=non_ilmn_item,
            argv=[
                "vardictrust",
                "-G",
                "ref.fa",
                "-b",
                f"{non_ilmn_item}.cram",
                "-N",
                "SM",
                "--compat=off",
                "-R",
                "chr1:1-100000",
                "--output",
                "o.vcf.gz",
                "--stats-json",
                "s.json",
                "--tbi",
            ],
            out_path=oci_tmp_dir / f"{non_ilmn_item}.Arm_B1.vcf.gz",
            stats_json_path=oci_tmp_dir / f"{non_ilmn_item}.Arm_B1.stats.json",
            expected_unsupported=False,
            mode="somatic",
            ref_fasta_id="GRCh38.d1.vd1",
            notes="Un-preseted Arm_B1 on non-Illumina short-read WGS",
            contig="chr1",
        )
        assert _is_long_read_or_non_illumina_wgs_invocation(non_ilmn_b1) is False
        assert _resolve_shard_timeout_sec(non_ilmn_b1) == 14400.0

    # Preseted Arm_B1 (--preset ont / --preset hifi) keeps 36000s (10h)
    preseted_b1 = ArmInvocation(
        arm_id="Arm_B1",
        dataset_id="HPC-9b",
        item_id="P7_HPC9b_Hs578_Tumor_ONT",
        argv=[
            "vardictrust",
            "-G",
            "ref.fa",
            "-b",
            "ont.cram",
            "-N",
            "SM",
            "--preset",
            "ont",
            "-R",
            "chr4:1-100000",
            "--output",
            "o.vcf.gz",
            "--stats-json",
            "s.json",
            "--tbi",
        ],
        out_path=oci_tmp_dir / "preseted_b1.vcf.gz",
        stats_json_path=oci_tmp_dir / "preseted_b1.stats.json",
        expected_unsupported=False,
        mode="somatic",
        ref_fasta_id="GRCh38.d1.vd1",
        notes="Preseted ONT Arm_B1",
        contig="chr4",
    )
    assert _is_long_read_or_non_illumina_wgs_invocation(preseted_b1) is True
    assert _resolve_shard_timeout_sec(preseted_b1) == 36000.0

    # GRCh37 / hs37d5 stratum3 scoping uses ('1', '21', '22')
    b37_shards = tuple(
        ArmInvocation(
            arm_id="Arm_B1",
            dataset_id="CUSTOM_ONT_B37",
            item_id="ont_b37",
            argv=["vardictrust", "--compat=off", "--output", f"{c}.vcf.gz", "--stats-json", f"{c}.json"],
            out_path=oci_tmp_dir / f"{c}.vcf.gz",
            stats_json_path=oci_tmp_dir / f"{c}.json",
            expected_unsupported=False,
            mode="simple",
            ref_fasta_id="hs37d5",
            notes="b37",
            contig=c,
        )
        for c in (*(str(i) for i in range(1, 23)), "X", "Y")
    )
    b37_parent = ArmInvocation(
        arm_id="Arm_B1",
        dataset_id="CUSTOM_ONT_B37",
        item_id="ont_b37",
        argv=["vardictrust", "--compat=off", "--output", "all.vcf.gz", "--stats-json", "all.json"],
        out_path=oci_tmp_dir / "all.vcf.gz",
        stats_json_path=oci_tmp_dir / "all.json",
        expected_unsupported=False,
        mode="simple",
        ref_fasta_id="hs37d5",
        notes="b37",
        contig_shards=b37_shards,
    )
    scoped_b37 = _scope_invocation_to_stratum3(b37_parent)
    assert [sh.contig for sh in scoped_b37.contig_shards] == ["1", "21", "22"]

    # (e) Partial 3-shard progress (chr1..chr3 done, chr4 stuck at 0B like w05_p7) STILL scopes to 3-contig stratum;
    #     full 24-shard completion on disk (like completed P4b/P5a/P10b) preserves all 24 shards!
    hpc9b_item_id = invs_by_ds_arm[("HPC-9b", "Arm_B1")].item_id
    calls_9b = plan_p7.calls_dir / "HPC-9b"
    stats_9b = plan_p7.stats_dir / "HPC-9b"
    for done_ctg in ("chr1", "chr2", "chr3"):
        _write_real_golden_vcf_gz(
            calls_9b / f"{hpc9b_item_id}.Arm_B1.shard_{done_ctg}.vcf.gz",
            max_records=0,
            chrom_override="chr1",
        )
        st_p = stats_9b / f"{hpc9b_item_id}.Arm_B1.shard_{done_ctg}.stats.json"
        st_p.parent.mkdir(parents=True, exist_ok=True)
        st_p.write_text('{"cpu_seconds": 1.0, "exceptions_caught": 0}\n', encoding="utf-8")
    # Simulate 0-byte stuck chr4
    (calls_9b / f"{hpc9b_item_id}.Arm_B1.shard_chr4.vcf.gz").write_bytes(b"")

    plan_partial_w05 = build_colocated_pod_execution_plan(
        "P7",
        manifest_path=p7_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1",),
    )
    b1_partial = next(i for i in plan_partial_w05.arm_invocations if i.dataset_id == "HPC-9b")
    assert [sh.contig for sh in b1_partial.contig_shards] == ["chr1", "chr21", "chr22"]

    # Now complete all 24 shards on disk -> must preserve all 24 shards (completed P4b/P5a/P10b compatibility)
    for ctg in GRCH38_PRIMARY_CONTIGS:
        sh_v = calls_9b / f"{hpc9b_item_id}.Arm_B1.shard_{ctg}.vcf.gz"
        sh_s = stats_9b / f"{hpc9b_item_id}.Arm_B1.shard_{ctg}.stats.json"
        if not sh_v.is_file() or sh_v.stat().st_size == 0:
            _write_real_golden_vcf_gz(sh_v, max_records=0, chrom_override="chr1")
        sh_s.write_text('{"cpu_seconds": 1.0, "exceptions_caught": 0}\n', encoding="utf-8")

    plan_done24 = build_colocated_pod_execution_plan(
        "P7",
        manifest_path=p7_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1",),
    )
    b1_done24 = next(i for i in plan_done24.arm_invocations if i.dataset_id == "HPC-9b")
    assert [sh.contig for sh in b1_done24.contig_shards] == list(GRCH38_PRIMARY_CONTIGS)


def test_p6a_compute_pod_partial_cohort_resilience_runs_hifi_and_ont_and_recovers_later(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify Task 2 (`compute-pod --pod P6a` partial-cohort resilience):
    1. When `P6_C03D3_COLO829T_ERR2752450` fails `fasterq-dump` in `run_conveyor_worker` (`failed=1`)
       while 5/6 items (`COLO829R` normal + `C15-D4` HiFi T/N + `C16-D4` ONT T/N) are staged on disk,
       `run_pod_compute_and_harvest_live` does NOT crash: it skips ONLY unready `C03-D3` across
       Plane 1 arms, unseen SoC `chr22` canary + phase 2, Plane 1 evaluation, and G1-G4 harvest,
       executes `C15-D4` & `C16-D4` end-to-end, records `PARTIAL_MATERIALIZATION` + `COMPLETED` +
       `HARVESTED`, and hits `RESUME-SKIP` while `C03-D3` remains missing.
    2. If `P6_C03D3_COLO829T_ERR2752450` is later materialized on disk, re-running automatically
       detects the newly staged item and completes `C03-D3` incrementally.
    """
    import lib.oci_colocated_orchestrator as orch

    p6a_mf = oci_tmp_dir / "p6a_partial_compute.json"
    p6a_obj = _write_verbatim_manifest_slice(
        p6a_mf,
        {
            "P6_C03D3_COLO829T_ERR2752450",
            "P6_C03D3_COLO829R_ERR2752449",
            "P6_C15D4_COLO829_Revio_HiFi_T",
            "P6_C15D4_COLO829_Revio_HiFi_N",
            "P6_C16D4_COLO829_ONT_SUP_T_PAU59949",
            "P6_C16D4_COLO829_ONT_SUP_N_PAU59807",
        },
    )
    prestage = oci_tmp_dir / "prestage"
    ref_dst = prestage / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    Path(f"{ref_dst}.sdf").mkdir(parents=True, exist_ok=True)

    # Pre-stage 5/6 real CRAM slices, leaving P6_C03D3_COLO829T_ERR2752450 missing on disk
    for it in p6a_obj["items"]:
        if it["id"] == "P6_C03D3_COLO829T_ERR2752450":
            continue
        _write_real_colo829_cram31_slice(prestage / str(it["dest"]), ref_fa=ref_dst)

    monkeypatch.setattr(
        cohort_stager,
        "run_conveyor_worker",
        lambda **_kw: {"state": "COMPLETED_WITH_FAILURES", "completed": 0, "skipped": 5, "failed": 1},
    )

    harvested_case_ids: list[list[str]] = []

    def fake_harvest(pod_id, cache_dir, *, cases, out_dir=None, ledger=None, vardictrust_bin=None, strict=True):
        for c in cases:
            assert c.source_bam.is_file(), f"Harvest received missing alignment {c.source_bam}"
        harvested_case_ids.append([c.case_id for c in cases])
        out_p = Path(out_dir)
        out_p.mkdir(parents=True, exist_ok=True)
        mf_p = out_p / "harvest_manifest.json"
        mf_p.write_text("{}\n", encoding="utf-8")
        return HarvestManifest(
            pod_id=pod_id,
            manifest_path=mf_p,
            harvest_dir=out_p,
            artifacts=[],
            slice_equivalence_results={},
            switch50_results={},
            switch49_results={},
            closure_stats={c.case_id: {"seed_reads": 42, "closed_reads": 42} for c in cases},
            all_gates_passed=True,
            marked_harvested=True,
            created_utc="2026-12-22T00:00:00Z",
        )

    monkeypatch.setattr(orch, "harvest_pod_goldens_and_fixtures", fake_harvest)

    executed_units: list[tuple[str, str, str]] = []

    def fake_runner(inv) -> int:
        executed_units.append((inv.dataset_id, inv.arm_id, inv.item_id))
        if inv.arm_id == "Arm_SoC_clairs":
            od = Path(inv.argv[inv.argv.index("--output_dir") + 1])
            od.mkdir(parents=True, exist_ok=True)
            _write_real_golden_vcf_gz(od / "output.vcf.gz", max_records=2, chrom_override="chr1")
        else:
            _write_real_golden_vcf_gz(
                inv.out_path,
                max_records=2 if inv.contig in ("chr1", None) else 0,
                chrom_override="chr1",
            )
            inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
            inv.stats_json_path.write_text(
                '{"cpu_seconds": 0.5, "wall_seconds": 0.25, "exceptions_caught": 0}\n',
                encoding="utf-8",
            )
        return 0

    plan_p6a = build_colocated_pod_execution_plan(
        "P6a",
        manifest_path=p6a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=True,
        arms_filter=("Arm_B1", "Arm_SoC"),
        unseen_soc_mode="auto-canary",
    )
    # C16-D4 ONT Arm_B1 in P6a is ALSO scoped to 3-contig stratum!
    c16_b1 = next(i for i in plan_p6a.arm_invocations if i.dataset_id == "C16-D4" and i.arm_id == "Arm_B1")
    assert [sh.contig for sh in c16_b1.contig_shards] == ["chr1", "chr21", "chr22"]

    ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "p6a_partial_ledger.jsonl")
    res = run_pod_compute_and_harvest_live(
        plan_p6a,
        ledger=ledger,
        dry_run=False,
        arm_runner=fake_runner,
        spend_ledger=OciSpendLedger(oci_tmp_dir / "logs" / "p6a_spend.jsonl"),
    )

    assert res["partial_materialization"] is True
    assert res["missing_item_ids"] == ["P6_C03D3_COLO829T_ERR2752450"]
    assert sorted(res["ready_cohorts"]) == ["C15-D4", "C16-D4"]
    assert res["missing_cohorts"] == ["C03-D3"]
    assert res["completed_recorded"] is True
    assert res["harvested_recorded"] is True

    # Zero C03-D3 invocations ran (neither Plane 1 nor unseen SoC canary/phase2), while C15-D4 & C16-D4 ran!
    ran_datasets = {ds for ds, _arm, _it in executed_units}
    assert ran_datasets == {"C15-D4", "C16-D4"}
    assert {r["dataset_id"] for r in res["evaluation_receipts"]} == {"C15-D4", "C16-D4"}
    assert len(harvested_case_ids) == 1
    assert "P6_C03D3_COLO829T_ERR2752450" not in harvested_case_ids[0]
    assert any(e.get("phase") == "PARTIAL_MATERIALIZATION" for e in ledger.load_entries())

    # If P6_C03D3_COLO829T_ERR2752450 is later staged on disk, _plan_has_newly_materialized_items triggers recovery!
    summary_p = orch._resolve_plane1_summary_path(plan_p6a)
    assert orch._plan_has_newly_materialized_items(plan_p6a, summary_p, prestage) is False
    colo_t_item = next(it for it in p6a_obj["items"] if it["id"] == "P6_C03D3_COLO829T_ERR2752450")
    _write_real_colo829_cram31_slice(prestage / str(colo_t_item["dest"]), ref_fa=ref_dst)
    assert orch._plan_has_newly_materialized_items(plan_p6a, summary_p, prestage) is True


def test_oom_killed_shard_and_arm_resilience_partial_all_and_resume_skip(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify OOM-kill (`rc in (-9, 137)`) resilience for stress arms like `UC-12_2C_tile_untiled_10m`:
    1. `_default_arm_runner` catches `rc=-9` and `rc=137`, removes partial `.vcf.gz`/`.tmp.*` files,
       writes atomic `oom_killed: true` telemetry into `stats.json`, returns `_SHARD_OOM_EXIT_CODE`,
       and resume-skips on re-entry (`_is_arm_invocation_complete == False`, `_is_arm_invocation_oom_killed == True`).
    2. In `run_pod_compute_and_harvest_live`:
       - Partial-shard OOM (`chr1` OOMs `-9`, `chr21`/`chr22` succeed) merges surviving shards,
         records `oom_killed_shards: ["chr1"]` in merged stats and `summary_payload`, and evaluates cleanly.
       - All-shard OOM (`chr1`/`chr21`/`chr22` all OOM `137`) skips `bcftools concat` cleanly,
         records `oom_killed: true` in merged stats, skips missing VCF during evaluation, and still
         completes & harvests the pod without aborting.
       - Non-sharded OOM (`rc=-9`) records `oom_killed_shards` and does not crash the pod.
    """
    import lib.oci_colocated_orchestrator as orch

    prestage = oci_tmp_dir / "prestage"
    ref_dst = prestage / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    Path(f"{ref_dst}.sdf").mkdir(parents=True, exist_ok=True)

    cram_p = prestage / "pods" / "P3" / "P3_C12D2_NA12878_1000G_cram.cram"
    _write_real_colo829_cram31_slice(cram_p, ref_fa=ref_dst)
    run_root = oci_tmp_dir / "runs" / "v1.3.x-baseline"
    calls_dir = run_root / "calls" / "C12-D2"
    stats_dir = run_root / "stats" / "C12-D2"
    calls_dir.mkdir(parents=True, exist_ok=True)
    stats_dir.mkdir(parents=True, exist_ok=True)

    def _mk_shard(arm_id: str, ctg: str) -> orch.ArmInvocation:
        return orch.ArmInvocation(
            arm_id=arm_id,
            dataset_id="C12-D2",
            item_id="P3_C12D2_NA12878_1000G_cram",
            argv=["vardictrust", "--output", str(calls_dir / f"item.{arm_id}.shard_{ctg}.vcf.gz"), "--tbi"],
            out_path=calls_dir / f"item.{arm_id}.shard_{ctg}.vcf.gz",
            stats_json_path=stats_dir / f"item.{arm_id}.shard_{ctg}.stats.json",
            expected_unsupported=False,
            mode="simple",
            ref_fasta_id="GRCh38.d1.vd1",
            notes=arm_id,
            contig=ctg,
        )

    def _mk_sharded_parent(arm_id: str) -> orch.ArmInvocation:
        shards = tuple(_mk_shard(arm_id, c) for c in ("chr1", "chr21", "chr22"))
        return orch.ArmInvocation(
            arm_id=arm_id,
            dataset_id="C12-D2",
            item_id="P3_C12D2_NA12878_1000G_cram",
            argv=["vardictrust", "--output", str(calls_dir / f"item.{arm_id}.vcf.gz"), "--tbi"],
            out_path=calls_dir / f"item.{arm_id}.vcf.gz",
            stats_json_path=stats_dir / f"item.{arm_id}.stats.json",
            expected_unsupported=False,
            mode="simple",
            ref_fasta_id="GRCh38.d1.vd1",
            notes=arm_id,
            contig_shards=shards,
        )

    partial_arm = _mk_sharded_parent("UC-12_2C_tile_untiled_10m")
    all_oom_arm = _mk_sharded_parent("UC-12_2D_all_oom_stress")
    non_sharded_oom_arm = orch.ArmInvocation(
        arm_id="UC-12_2E_nonsharded_oom",
        dataset_id="C12-D2",
        item_id="P3_C12D2_NA12878_1000G_cram",
        argv=["vardictrust", "--output", str(calls_dir / "item.UC-12_2E_nonsharded_oom.vcf.gz"), "--tbi"],
        out_path=calls_dir / "item.UC-12_2E_nonsharded_oom.vcf.gz",
        stats_json_path=stats_dir / "item.UC-12_2E_nonsharded_oom.stats.json",
        expected_unsupported=False,
        mode="simple",
        ref_fasta_id="GRCh38.d1.vd1",
        notes="nonsharded",
    )

    # Pre-create stale truncated .tmp.<pid> artifact on partial_arm chr1 to confirm cleanup
    stale_tmp = calls_dir / f"{partial_arm.contig_shards[0].out_path.name}.tmp.49713"
    stale_tmp.write_bytes(b"")

    cohorts = [c for c in orch.load_claims_matrix(orch.DEFAULT_CLAIMS_MATRIX) if c.dataset_id == "C12-D2"]
    assert cohorts
    ev_unit = EvaluationUnitSpec(
        claim_id="C12",
        dataset_id="C12-D2",
        item_id="P3_C12D2_NA12878_1000G_cram",
        cohort=cohorts[0],
        alignment_path=cram_p,
        normal_alignment_path=None,
        ref_fasta_id="GRCh38.d1.vd1",
        ref_fasta_path=ref_dst,
        rtg_sdf_dir=Path(f"{ref_dst}.sdf"),
        truth_vcf=None,
        eval_bed=None,
        paired_somatic=False,
        is_wgs=True,
        enable_phase_compare=False,
        is_wt_blank=False,
        single_primer=False,
        arm_vcfs={
            partial_arm.arm_id: partial_arm.out_path,
            all_oom_arm.arm_id: all_oom_arm.out_path,
            non_sharded_oom_arm.arm_id: non_sharded_oom_arm.out_path,
        },
        arm_stats_jsons={
            partial_arm.arm_id: partial_arm.stats_json_path,
            all_oom_arm.arm_id: all_oom_arm.stats_json_path,
            non_sharded_oom_arm.arm_id: non_sharded_oom_arm.stats_json_path,
        },
        arm_modes={
            partial_arm.arm_id: "simple",
            all_oom_arm.arm_id: "simple",
            non_sharded_oom_arm.arm_id: "simple",
        },
        arm_notes={
            partial_arm.arm_id: "partial_oom",
            all_oom_arm.arm_id: "all_oom",
            non_sharded_oom_arm.arm_id: "nonsharded_oom",
        },
        arm_shard_contigs={
            partial_arm.arm_id: ("chr1", "chr21", "chr22"),
            all_oom_arm.arm_id: ("chr1", "chr21", "chr22"),
        },
    )

    plan = orch.ColocatedPodExecutionPlan(
        pod_id="P3",
        engine_tag="v1.3.x-baseline",
        cache_dir=oci_tmp_dir,
        manifest_path=oci_tmp_dir / "missing_manifest.json",
        run_root=run_root,
        calls_dir=run_root / "calls",
        stats_dir=run_root / "stats",
        results_dir=run_root / "results",
        soc_dir=run_root / "soc",
        goldens_out_dir=oci_tmp_dir / "goldens" / "P3",
        vardictrust_bin=oci_tmp_dir / "bin" / "vardictrust",
        gate_g_bin=None,
        gate_g_mask=None,
        available_presets=("wgs",),
        arm_a_wgs_stratum="320mb",
        remapped_references={"GRCh38.d1.vd1": {"fasta_path": str(ref_dst)}},
        pod_items=({"id": "P3_C12D2_NA12878_1000G_cram", "dest": "pods/P3/P3_C12D2_NA12878_1000G_cram.cram"},),
        arm_invocations=(partial_arm, all_oom_arm, non_sharded_oom_arm),
        evaluation_units=(ev_unit,),
        unseen_soc_enabled=False,
        unseen_soc_mode="auto-canary",
        unseen_soc_invocations=(),
        stages=("plane1_compute", "plane1_eval", "golden_harvest"),
        baseline_results_dir=None,
        drive_archive=False,
        rclone_remote="vardictrust_gdrive",
        arms_filter=None,
        required_retained_item_ids=(),
    )

    subproc_calls: list[list[str]] = []
    real_subproc_run = subprocess.run

    def fake_subproc_run(cmd, *args, **kwargs):
        cmd_list = [str(c) for c in cmd]
        if cmd_list and cmd_list[0] == "vardictrust":
            subproc_calls.append(cmd_list)
            out_arg = Path(cmd_list[cmd_list.index("--output") + 1])
            if "UC-12_2C_tile_untiled_10m.shard_chr1" in out_arg.name:
                return subprocess.CompletedProcess(cmd_list, -9, stdout="", stderr="Killed\n")
            if "UC-12_2D_all_oom_stress" in out_arg.name:
                return subprocess.CompletedProcess(cmd_list, 137, stdout="", stderr="Killed\n")
            if "UC-12_2E_nonsharded_oom" in out_arg.name:
                return subprocess.CompletedProcess(cmd_list, -9, stdout="", stderr="Killed\n")
            _write_real_golden_vcf_gz(out_arg, max_records=2, chrom_override="chr1")
            st_p = stats_dir / (out_arg.name.replace(".vcf.gz", ".stats.json"))
            st_p.write_text('{"cpu_seconds": 1.2, "wall_seconds": 0.4, "exceptions_caught": 0}\n', encoding="utf-8")
            return subprocess.CompletedProcess(cmd_list, 0, stdout="", stderr="")
        return real_subproc_run(cmd, *args, **kwargs)

    monkeypatch.setattr(orch.subprocess, "run", fake_subproc_run)
    monkeypatch.setattr(
        orch,
        "harvest_pod_goldens_and_fixtures",
        lambda pod_id, cache_dir, *, cases, out_dir=None, ledger=None, vardictrust_bin=None, strict=True: (
            Path(out_dir).mkdir(parents=True, exist_ok=True),
            (Path(out_dir) / "harvest_manifest.json").write_text("{}\n", encoding="utf-8"),
            HarvestManifest(
                pod_id=pod_id,
                manifest_path=Path(out_dir) / "harvest_manifest.json",
                harvest_dir=Path(out_dir),
                artifacts=[],
                slice_equivalence_results={},
                switch50_results={},
                switch49_results={},
                closure_stats={c.case_id: {"seed_reads": 10, "closed_reads": 10} for c in cases},
                all_gates_passed=True,
                marked_harvested=True,
                created_utc="2026-12-22T00:00:00Z",
            ),
        )[-1],
    )

    ledger = CheckpointLedger(run_root / "oom_resilience_ledger.jsonl")
    res = run_pod_compute_and_harvest_live(plan, ledger=ledger, dry_run=False)

    assert res["completed_recorded"] is True
    assert res["harvested_recorded"] is True
    assert not stale_tmp.exists(), "Stale .vcf.gz.tmp.<pid> must be unlinked after OOM kill"

    # 1. Partial-shard OOM: chr1 recorded as OOM_KILLED; chr21+chr22 merged into parent VCF + stats.json
    chr1_sh = partial_arm.contig_shards[0]
    assert orch._is_arm_invocation_oom_killed(chr1_sh) is True
    assert orch._is_arm_invocation_complete(chr1_sh) is False
    assert partial_arm.out_path.is_file()
    partial_merged_stats = json.loads(partial_arm.stats_json_path.read_text(encoding="utf-8"))
    assert partial_merged_stats["oom_killed_shards"] == ["chr1"]
    assert partial_merged_stats.get("oom_killed") is not True

    # 2. All-shard OOM: parent VCF absent, merged stats marks oom_killed=True + all 3 contigs
    assert not all_oom_arm.out_path.exists()
    assert orch._is_arm_invocation_oom_killed(all_oom_arm) is True
    all_oom_stats = json.loads(all_oom_arm.stats_json_path.read_text(encoding="utf-8"))
    assert all_oom_stats["oom_killed"] is True
    assert all_oom_stats["oom_killed_shards"] == ["chr1", "chr21", "chr22"]

    # 3. Non-sharded OOM: recorded cleanly, no VCF left behind
    assert not non_sharded_oom_arm.out_path.exists()
    assert orch._is_arm_invocation_oom_killed(non_sharded_oom_arm) is True

    # 4. Evaluation ran on the 1 surviving merged arm VCF and skipped the 2 absent all-OOM arms
    assert len(res["evaluation_receipts"]) == 1
    assert res["evaluation_receipts"][0]["evaluated_arms"] == 1
    assert len(res["oom_killed_shards"]) == 5
    summary_data = json.loads(orch._resolve_plane1_summary_path(plan).read_text(encoding="utf-8"))
    assert len(summary_data["oom_killed_shards"]) == 5

    # 5. Re-running on a fresh ledger resume-skips EVERY complete AND previously OOM-killed shard (0 subprocess calls!)
    subproc_calls.clear()
    ledger2 = CheckpointLedger(run_root / "oom_resilience_ledger2.jsonl")
    res2 = run_pod_compute_and_harvest_live(plan, ledger=ledger2, dry_run=False)
    assert res2["completed_recorded"] is True
    assert subproc_calls == [], f"Expected 0 vardictrust re-invocations on resume-skip, got {subproc_calls}"


def test_unpreseted_long_read_arm_b1_gateg_shard_timeout_cap(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify un-preseted ONT/HiFi `Arm_B1_gateG` shards receive the 10800.0s (3h) cap,
    while preseted `--preset ont`/`--preset hifi` `Arm_B1_gateG` keeps 36000.0s (10h)
    and all short-read WGS (`Illumina`, `Ultima`, `Axelios`, `Onso`) `Arm_B1_gateG`
    caps at 14400.0s (4h).
    """
    from lib.caller_arms import ArmInvocation
    from lib.oci_colocated_orchestrator import (
        _is_long_read_or_non_illumina_wgs_invocation,
        _is_unpreseted_long_read_arm_b1_invocation,
        _resolve_shard_timeout_sec,
    )

    for env_k in (
        "VARDICTRUST_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_SHORT_READ_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_LONG_READ_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_NON_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_ARM_A_SHARD_TIMEOUT_SEC",
    ):
        monkeypatch.delenv(env_k, raising=False)

    # 1. Real P7 manifest slice covering ONT (HPC-9b, HPC-9c), HiFi (HPC-8a), and Illumina (C03-D4)
    p7_mf = oci_tmp_dir / "p7_gateg_timeout.json"
    _write_verbatim_manifest_slice(
        p7_mf,
        {
            "P7_HPC9b_Hs578_Tumor_ONT",
            "P7_HPC9b_Hs578_Normal_ONT",
            "P7_HPC9c_ClinONT_barcode01_cram",
            "P7_HPC8a_Hs578_Tumor_HiFi",
            "P7_HPC8a_Hs578_Normal_HiFi",
            "P7_C03D4_Hs578_Tumor_Illumina",
            "P7_C03D4_Hs578_Normal_Illumina",
        },
    )
    plan_p7 = build_colocated_pod_execution_plan(
        "P7",
        manifest_path=p7_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info={"locked": True, "gate_g_mask": "all", "provenance": "live_issue185"},
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B1_gateG"),
    )
    invs_by_ds_arm = {(inv.dataset_id, inv.arm_id): inv for inv in plan_p7.arm_invocations}

    # Un-preseted ONT (HPC-9b, HPC-9c) and HiFi (HPC-8a) Arm_B1_gateG -> 10800.0s (3h)
    for lr_ds in ("HPC-9b", "HPC-9c", "HPC-8a"):
        gg_inv = invs_by_ds_arm[(lr_ds, "Arm_B1_gateG")]
        assert "--preset" not in gg_inv.argv
        assert len(gg_inv.contig_shards) >= 3
        for sh in gg_inv.contig_shards:
            assert _is_unpreseted_long_read_arm_b1_invocation(sh) is True
            assert _is_long_read_or_non_illumina_wgs_invocation(sh) is False
            assert _resolve_shard_timeout_sec(sh) == 10800.0

    # Illumina short-read WGS (C03-D4) Arm_B1_gateG -> 14400.0s (4h)
    ilmn_gg = invs_by_ds_arm[("C03-D4", "Arm_B1_gateG")]
    assert len(ilmn_gg.contig_shards) >= 3
    for sh in ilmn_gg.contig_shards:
        assert _is_unpreseted_long_read_arm_b1_invocation(sh) is False
        assert _is_long_read_or_non_illumina_wgs_invocation(sh) is False
        assert _resolve_shard_timeout_sec(sh) == 14400.0

    # 2. Preseted --preset ont / --preset hifi Arm_B1_gateG -> 36000.0s (10h)
    for ds_id, item_id, preset_tok in (
        ("HPC-9b", "P7_HPC9b_Hs578_Tumor_ONT", "ont"),
        ("HPC-8a", "P7_HPC8a_Hs578_Tumor_HiFi", "hifi"),
    ):
        preseted_gg = ArmInvocation(
            arm_id="Arm_B1_gateG",
            dataset_id=ds_id,
            item_id=item_id,
            argv=[
                "vardictrust-gate-g",
                "-G",
                "ref.fa",
                "-b",
                f"{item_id}.cram",
                "-N",
                "SM",
                "--compat=off",
                "--pre-vcf-gate-mask=all",
                "--preset",
                preset_tok,
                "-R",
                "chr1:1-100000",
                "--output",
                "o.vcf.gz",
                "--stats-json",
                "s.json",
                "--tbi",
            ],
            out_path=oci_tmp_dir / f"{item_id}.Arm_B1_gateG.{preset_tok}.vcf.gz",
            stats_json_path=oci_tmp_dir / f"{item_id}.Arm_B1_gateG.{preset_tok}.stats.json",
            expected_unsupported=False,
            mode="somatic",
            ref_fasta_id="GRCh38.d1.vd1",
            notes=f"Preseted {preset_tok} Arm_B1_gateG",
            contig="chr1",
        )
        assert _is_unpreseted_long_read_arm_b1_invocation(preseted_gg) is False
        assert _is_long_read_or_non_illumina_wgs_invocation(preseted_gg) is True
        assert _resolve_shard_timeout_sec(preseted_gg) == 36000.0

    # 3. Non-Illumina short-read WGS (Ultima, Axelios, Onso) Arm_B1_gateG -> 14400.0s (4h)
    for non_ilmn_ds, non_ilmn_item in (
        ("C11-D2", "P9_C11D2_HG008_Ultima_T_157x"),
        ("C08-D1", "P8_C08D1_HG008_Axelios1_T_119X"),
        ("C11-D1", "P8_C11D1_HG008_Onso_T_136x"),
    ):
        non_ilmn_gg = ArmInvocation(
            arm_id="Arm_B1_gateG",
            dataset_id=non_ilmn_ds,
            item_id=non_ilmn_item,
            argv=[
                "vardictrust-gate-g",
                "-G",
                "ref.fa",
                "-b",
                f"{non_ilmn_item}.cram",
                "-N",
                "SM",
                "--compat=off",
                "--pre-vcf-gate-mask=all",
                "-R",
                "chr1:1-100000",
                "--output",
                "o.vcf.gz",
                "--stats-json",
                "s.json",
                "--tbi",
            ],
            out_path=oci_tmp_dir / f"{non_ilmn_item}.Arm_B1_gateG.vcf.gz",
            stats_json_path=oci_tmp_dir / f"{non_ilmn_item}.Arm_B1_gateG.stats.json",
            expected_unsupported=False,
            mode="somatic",
            ref_fasta_id="GRCh38.d1.vd1",
            notes="Un-preseted Arm_B1_gateG on non-Illumina short-read WGS",
            contig="chr1",
        )
        assert _is_unpreseted_long_read_arm_b1_invocation(non_ilmn_gg) is False
        assert _is_long_read_or_non_illumina_wgs_invocation(non_ilmn_gg) is False
        assert _resolve_shard_timeout_sec(non_ilmn_gg) == 14400.0


def test_item1_short_read_4h_cap_vs_preseted_ont_hifi_10h_and_unpreseted_3h_across_p8a_p8c_p9_p10b(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Item 1 regression:
    - Preseted `--preset ont` (`P10b` `C16-D2` ONT_UL, where `w11_p10b` `chr1` legitimately took 9.55h)
      and `--preset hifi` (`P10a` `C15-D3` Revio HiFi) single-contig WGS shards keep 10h (`36000.0s`).
    - Un-preseted ONT/HiFi `Arm_B1` and `Arm_B1_gateG` keep 3h (`10800.0s`).
    - ALL short-read single-contig WGS shards (`non-ONT`/`non-HiFi` across `P8a` Illumina 195x + NovaSeqX,
      `P8c` Roche Axelios + Element AVITI, `P9` Ultima UG100) cap at 4h (`14400.0s`).
    """
    from lib.oci_colocated_orchestrator import _resolve_shard_timeout_sec

    for env_k in (
        "VARDICTRUST_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_SHORT_READ_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_LONG_READ_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_UNPRESETED_LONG_READ_ARM_B1_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_NON_WGS_SHARD_TIMEOUT_SEC",
        "VARDICTRUST_ARM_A_SHARD_TIMEOUT_SEC",
    ):
        monkeypatch.delenv(env_k, raising=False)

    gate_info = {"locked": True, "gate_g_mask": "all", "provenance": "live_issue185"}

    # 1. P10b ONT_UL (C16-D2) and P10a HiFi (C15-D3)
    for pod_id, item_ids in (
        ("P10b", {"P10_C16D2_HG008_T_ONT_UL_54x", "P10_C16D2_HG008_NP_ONT_41x"}),
        ("P10a", {"P10_C15D3_HG008_Revio_HiFi_T_106x", "P10_C15D3_HG008_Revio_HiFi_N_D_68x"}),
    ):
        mf_p = oci_tmp_dir / f"{pod_id}_item1.json"
        _write_verbatim_manifest_slice(mf_p, item_ids)
        plan_lr = build_colocated_pod_execution_plan(
            pod_id,
            manifest_path=mf_p,
            cache_dir=oci_tmp_dir,
            engine_tag="v1.3.x-baseline",
            gate_g_info=gate_info,
            include_unseen_soc=False,
        )
        by_arm_lr = {inv.arm_id: inv for inv in plan_lr.arm_invocations}
        for unpreseted_arm in ("Arm_B1", "Arm_B1_gateG"):
            assert by_arm_lr[unpreseted_arm].contig_shards
            for sh in by_arm_lr[unpreseted_arm].contig_shards:
                assert _resolve_shard_timeout_sec(sh) == 10800.0
        for preseted_arm in ("Arm_B2", "Arm_B2_cal", "UC-14_2A_ffpe_lr_nm005"):
            assert by_arm_lr[preseted_arm].contig_shards
            for sh in by_arm_lr[preseted_arm].contig_shards:
                assert _resolve_shard_timeout_sec(sh) == 36000.0

    # 2. Short-read WGS pods: P8a (C03-D1 Illumina 195x + C12-D1 NovaSeqX), P8c (C08-D1 Axelios + C11-D3 AVITI), P9 (C11-D2 Ultima)
    for pod_id, item_ids in (
        (
            "P8a",
            {
                "P8_C03D1_HG008_BCM_ILMN_T_195x",
                "P8_C03D1_HG008_BCM_ILMN_N_D_169x",
                "P8_C12D1_HG008_ND_3FLOWCELL_NovaSeqX",
            },
        ),
        (
            "P8c",
            {
                "P8_C08D1_HG008_Axelios1_T_119X",
                "P8_C08D1_HG008_Axelios1_N_D_44X",
                "P8_C11D3_HG008_AVITI_T_111x",
                "P8_C11D3_HG008_AVITI_N_D_77x",
            },
        ),
        (
            "P9",
            {
                "P9_C11D2_HG008_Ultima_T_157x",
                "P9_C11D2_HG008_Ultima_N_D_160x",
            },
        ),
    ):
        mf_sr = oci_tmp_dir / f"{pod_id}_item1_sr.json"
        _write_verbatim_manifest_slice(mf_sr, item_ids)
        plan_sr = build_colocated_pod_execution_plan(
            pod_id,
            manifest_path=mf_sr,
            cache_dir=oci_tmp_dir,
            engine_tag="v1.3.x-baseline",
            gate_g_info=gate_info,
            include_unseen_soc=False,
        )
        sharded_checked = 0
        for inv in plan_sr.arm_invocations:
            for sh in inv.contig_shards:
                sharded_checked += 1
                assert _resolve_shard_timeout_sec(sh) == 14400.0, (pod_id, inv.dataset_id, inv.arm_id, sh.contig)
        assert sharded_checked >= 24


def test_item2_generalized_full_and_shard_dedup_p1_p8c_p9_index_preservation_and_parent_ordering(
    oci_tmp_dir: Path,
) -> None:
    """
    Item 2 regression:
    1. P1 full-arm dedup:
       - `Arm_B1 == Arm_B2` & `Arm_B1 == UC-9_2A_crispr_flank50` on `C09-D1` (and `Arm_B2 == UC-9_2A_crispr_flank50`
         when `crispr` preset is active; distinct `UC-9_2C_crispr_flank100` NOT deduped).
       - `Arm_B2_cal == UC-7_2C_ctdna_hs_solid` on `C07-D1` (distinct `UC-7_2A_ctdna_vd4_q25` NOT deduped).
       - `Arm_B2 == UC-10_2A_splice_default` on `C10-D1` when `rna` preset is active (`Arm_B1` when `None`;
         distinct `UC-10_2C_splice_q20` NOT deduped).
       - Non-VarDictRust `Arm_SoC_*` arms are NEVER deduped; `--tbi` vs `--csi` (`C12-D2` `SubArm_csi` vs `Arm_B1`)
         is strictly preserved and NOT falsely deduped.
    2. P9 / P8c shard-level dedup:
       - `UC-11_2A_chem_nm005` (`chr1`, `chr21`, `chr22`) reuses `Arm_B2_cal` shards without re-running,
         merges ONLY the 3 stratum contigs, records `deduped_from_arm == "Arm_B2_cal"` in shard & merged stats,
         keeps `evaluation_units.arm_shard_contigs["UC-11_2A_chem_nm005"] == ("chr1", "chr21", "chr22")`, and
         propagates parent shard timeouts cleanly without `FileNotFoundError`.
    3. Parent arm is always ordered strictly before any deduped arm (even when input order is reversed).
    """
    import gzip
    from lib.oci_colocated_orchestrator import (
        _extract_deduped_from_arm,
        _is_arm_invocation_complete,
        _is_arm_invocation_timed_out,
        _order_plane1_arm_invocations,
    )

    # 1a. P1 full-arm dedup with available_presets=None (v1.3.0 6-preset table)
    p1_mf = oci_tmp_dir / "p1_item2.json"
    _write_verbatim_manifest_slice(
        p1_mf,
        {
            "P1_C09D1_CRISPECTOR_SRR11670829",
            "P1_C07D1_HD780_0p5_SRR12656947",
            "P1_C10D1_HG002_mRNA",
        },
    )
    plan_p1_v130 = build_colocated_pod_execution_plan(
        "P1",
        manifest_path=p1_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        available_presets=(),
        include_unseen_soc=False,
    )
    p1_v130_map = {(inv.dataset_id, inv.arm_id): inv for inv in plan_p1_v130.arm_invocations}
    # C09-D1: Arm_B2, Arm_B2_cal, and UC-9_2A_crispr_flank50 all dedup from Arm_B1; UC-9_2C_crispr_flank100 & Arm_SoC_crispresso2 do NOT
    assert p1_v130_map[("C09-D1", "Arm_B1")].argv
    assert p1_v130_map[("C09-D1", "Arm_B2")].argv == []
    assert _extract_deduped_from_arm(p1_v130_map[("C09-D1", "Arm_B2")].notes) == "Arm_B1"
    assert p1_v130_map[("C09-D1", "UC-9_2A_crispr_flank50")].argv == []
    assert _extract_deduped_from_arm(p1_v130_map[("C09-D1", "UC-9_2A_crispr_flank50")].notes) == "Arm_B1"
    assert p1_v130_map[("C09-D1", "UC-9_2C_crispr_flank100")].argv
    assert _extract_deduped_from_arm(p1_v130_map[("C09-D1", "Arm_SoC_crispresso2")].notes) is None
    assert p1_v130_map[("C09-D1", "Arm_SoC_crispresso2")].argv

    # 1b. P1 full-arm dedup with workflow presets (ctdna, crispr, rna)
    plan_p1_presets = build_colocated_pod_execution_plan(
        "P1",
        manifest_path=p1_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        available_presets=("wgs", "wes", "amplicon", "ctdna", "crispr", "rna"),
        include_unseen_soc=False,
    )
    p1_pr_map = {(inv.dataset_id, inv.arm_id): inv for inv in plan_p1_presets.arm_invocations}
    # C07-D1: UC-7_2C_ctdna_hs_solid dedups from Arm_B2_cal; UC-7_2A_ctdna_vd4_q25 runs
    assert p1_pr_map[("C07-D1", "Arm_B2_cal")].argv
    assert p1_pr_map[("C07-D1", "UC-7_2C_ctdna_hs_solid")].argv == []
    assert _extract_deduped_from_arm(p1_pr_map[("C07-D1", "UC-7_2C_ctdna_hs_solid")].notes) == "Arm_B2_cal"
    assert p1_pr_map[("C07-D1", "UC-7_2A_ctdna_vd4_q25")].argv
    # C10-D1: UC-10_2A_splice_default (.splice.tsv) dedups from Arm_B2; UC-10_2C_splice_q20 runs
    assert p1_pr_map[("C10-D1", "Arm_B2")].argv
    assert p1_pr_map[("C10-D1", "UC-10_2A_splice_default")].argv == []
    assert _extract_deduped_from_arm(p1_pr_map[("C10-D1", "UC-10_2A_splice_default")].notes) == "Arm_B2"
    assert p1_pr_map[("C10-D1", "UC-10_2C_splice_q20")].argv
    # C09-D1 with crispr preset: Arm_B1 (--compat=off) != Arm_B2 (--preset crispr), and UC-9_2A_crispr_flank50 dedups from Arm_B2
    assert p1_pr_map[("C09-D1", "Arm_B1")].argv
    assert p1_pr_map[("C09-D1", "Arm_B2")].argv
    assert _extract_deduped_from_arm(p1_pr_map[("C09-D1", "UC-9_2A_crispr_flank50")].notes) == "Arm_B2"

    # 1c. --tbi vs --csi preservation on P3 C12-D2: SubArm_csi (--csi) must NOT dedup from Arm_B1 (--tbi)
    p3_c12_mf = oci_tmp_dir / "p3_c12d2_csi.json"
    _write_verbatim_manifest_slice(p3_c12_mf, {"P3_C12D2_NA12878_1000G_cram"})
    plan_p3_c12 = build_colocated_pod_execution_plan(
        "P3",
        manifest_path=p3_c12_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "SubArm_csi"),
    )
    csi_inv = next(i for i in plan_p3_c12.arm_invocations if i.arm_id == "SubArm_csi")
    assert len(csi_inv.contig_shards) == 3
    assert all(sh.argv and "--csi" in sh.argv and _extract_deduped_from_arm(sh.notes) is None for sh in csi_inv.contig_shards)

    # 2a. Fresh P8c (C11-D3): Item 2b scopes nm005-only Arm_B2_cal to 3 contigs, so UC-11_2A_chem_nm005 full-arm dedups from Arm_B2_cal
    p8c_mf = oci_tmp_dir / "p8c_c11d3_shard_dedup.json"
    _write_verbatim_manifest_slice(
        p8c_mf,
        {"P8_C11D3_HG008_AVITI_T_111x", "P8_C11D3_HG008_AVITI_N_D_77x"},
    )
    plan_p8c_c11 = build_colocated_pod_execution_plan(
        "P8c",
        manifest_path=p8c_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2_cal", "UC-11_2A_chem_nm005", "UC-11_2C_chem_nm_annot"),
    )
    p8c_cal = next(i for i in plan_p8c_c11.arm_invocations if i.arm_id == "Arm_B2_cal")
    p8c_uc11_2a = next(i for i in plan_p8c_c11.arm_invocations if i.arm_id == "UC-11_2A_chem_nm005")
    p8c_uc11_2c = next(i for i in plan_p8c_c11.arm_invocations if i.arm_id == "UC-11_2C_chem_nm_annot")
    assert [sh.contig for sh in p8c_cal.contig_shards] == ["chr1", "chr21", "chr22"]
    assert p8c_uc11_2a.argv == [] and p8c_uc11_2a.contig_shards == ()
    assert _extract_deduped_from_arm(p8c_uc11_2a.notes) == "Arm_B2_cal"
    assert all(sh.argv and _extract_deduped_from_arm(sh.notes) is None for sh in p8c_uc11_2c.contig_shards)
    assert plan_p8c_c11.evaluation_units[0].arm_shard_contigs["UC-11_2A_chem_nm005"] == ("chr1", "chr21", "chr22")

    # 2b. 24-shard -> 3-shard shard-level dedup on P9 (C11-D2 Ultima) when parent Arm_B2_cal carries --orientation-bias=learn
    #     (keeping all 24 contigs) + child 3-contig UC arm shares per-contig CLI flags, with REVERSED plan.arm_invocations order + chr22 timeout propagation check
    import dataclasses as _dc
    from lib.oci_colocated_orchestrator import _optimize_cohort_arm_invocations

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))
    p9_mf = oci_tmp_dir / "p9_c11d2_live_shard_dedup.json"
    p9_obj = _write_verbatim_manifest_slice(
        p9_mf,
        {"P9_C11D2_HG008_Ultima_T_157x", "P9_C11D2_HG008_Ultima_N_D_160x"},
    )
    for it in p9_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    base_p9 = build_colocated_pod_execution_plan(
        "P9",
        manifest_path=p9_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2", "UC-11_2A_chem_nm005"),
    )
    b2_24 = next(i for i in base_p9.arm_invocations if i.arm_id == "Arm_B2")
    uc3_base = next(i for i in base_p9.arm_invocations if i.arm_id == "UC-11_2A_chem_nm005")

    def _inject_flags(argv_in: list[str], old_arm: str, new_arm: str, extra: tuple[str, ...]) -> list[str]:
        replaced = [tok.replace(f".{old_arm}.", f".{new_arm}.") for tok in argv_in]
        out_idx = replaced.index("--output")
        return [*replaced[:out_idx], *extra, *replaced[out_idx:]]

    cal24_ob = _dc.replace(
        b2_24,
        arm_id="Arm_B2_cal",
        argv=_inject_flags(b2_24.argv, "Arm_B2", "Arm_B2_cal", ("--noise-model=0.005", "--orientation-bias=learn")),
        out_path=Path(str(b2_24.out_path).replace(".Arm_B2.", ".Arm_B2_cal.")),
        stats_json_path=Path(str(b2_24.stats_json_path).replace(".Arm_B2.", ".Arm_B2_cal.")),
        contig_shards=tuple(
            _dc.replace(
                sh,
                arm_id="Arm_B2_cal",
                argv=_inject_flags(sh.argv, "Arm_B2", "Arm_B2_cal", ("--noise-model=0.005", "--orientation-bias=learn")),
                out_path=Path(str(sh.out_path).replace(".Arm_B2.", ".Arm_B2_cal.")),
                stats_json_path=Path(str(sh.stats_json_path).replace(".Arm_B2.", ".Arm_B2_cal.")),
            )
            for sh in b2_24.contig_shards
        ),
    )
    uc3_ob = _dc.replace(
        uc3_base,
        argv=_inject_flags(uc3_base.argv, "UC-11_2A_chem_nm005", "UC-11_2A_chem_nm005", ("--orientation-bias=learn",)),
        contig_shards=tuple(
            _dc.replace(
                sh,
                argv=_inject_flags(sh.argv, "UC-11_2A_chem_nm005", "UC-11_2A_chem_nm005", ("--orientation-bias=learn",)),
            )
            for sh in uc3_base.contig_shards
        ),
    )
    opt_p9_invs, _ = _optimize_cohort_arm_invocations(
        base_p9.evaluation_units[0].cohort,
        (cal24_ob, uc3_ob),
    )
    uc3_opt = next(i for i in opt_p9_invs if i.arm_id == "UC-11_2A_chem_nm005")
    assert [sh.contig for sh in uc3_opt.contig_shards] == ["chr1", "chr21", "chr22"]
    assert all(sh.argv == [] and _extract_deduped_from_arm(sh.notes) == "Arm_B2_cal" for sh in uc3_opt.contig_shards)
    ev_p9 = base_p9.evaluation_units[0]
    plan_p9 = _dc.replace(
        base_p9,
        arm_invocations=tuple(opt_p9_invs),
        evaluation_units=(
            _dc.replace(
                ev_p9,
                arm_vcfs={"Arm_B2_cal": cal24_ob.out_path, "UC-11_2A_chem_nm005": uc3_opt.out_path},
                arm_stats_jsons={
                    "Arm_B2_cal": cal24_ob.stats_json_path,
                    "UC-11_2A_chem_nm005": uc3_opt.stats_json_path,
                },
                arm_shard_contigs={
                    "Arm_B2_cal": tuple(sh.contig for sh in cal24_ob.contig_shards if sh.contig),
                    "UC-11_2A_chem_nm005": ("chr1", "chr21", "chr22"),
                },
            ),
        ),
    )
    # Reverse input order to verify _order_plane1_arm_invocations ALWAYS schedules parent Arm_B2_cal before UC-11_2A_chem_nm005
    reversed_invs = tuple(reversed(plan_p9.arm_invocations))
    ordered_p9 = _order_plane1_arm_invocations(reversed_invs)
    assert [i.arm_id for i in ordered_p9] == ["Arm_B2_cal", "UC-11_2A_chem_nm005"]

    plan_p9_rev = _dc.replace(plan_p9, arm_invocations=reversed_invs)
    ran_shards: list[tuple[str, str | None]] = []

    def fake_p9_runner(inv) -> int:
        ran_shards.append((inv.arm_id, inv.contig))
        if inv.contig == "chr22":
            inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
            inv.stats_json_path.write_text(
                json.dumps(
                    {
                        "arm_id": inv.arm_id,
                        "dataset_id": inv.dataset_id,
                        "item_id": inv.item_id,
                        "contig": "chr22",
                        "timed_out": True,
                        "timeout_sec": 14400.0,
                        "wall_seconds": 14400.0,
                        "exceptions_caught": 1,
                    }
                )
                + "\n",
                encoding="utf-8",
            )
            return 124
        n_recs = 2 if inv.contig in ("chr1", "chr2") else (1 if inv.contig == "chr21" else 0)
        ctg_override = inv.contig if inv.contig in ("chr1", "chr2", "chr21") else "chr1"
        _write_real_golden_vcf_gz(inv.out_path, max_records=n_recs, chrom_override=ctg_override)
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text(
            json.dumps({"cpu_seconds": 1.5, "wall_seconds": 0.5, "peak_rss_kb": 4096, "exceptions_caught": 0}) + "\n",
            encoding="utf-8",
        )
        return 0

    p9_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "p9_shard_dedup.jsonl")
    res_p9 = run_pod_compute_and_harvest_live(
        plan_p9_rev,
        ledger=p9_ledger,
        dry_run=False,
        arm_runner=fake_p9_runner,
        compute_only=True,
    )
    assert res_p9["executed_arms"] == 24
    assert {arm for arm, _ctg in ran_shards} == {"Arm_B2_cal"}  # ZERO UC-11_2A_chem_nm005 subprocess executions!

    uc11_inv = next(i for i in plan_p9.arm_invocations if i.arm_id == "UC-11_2A_chem_nm005")
    assert _is_arm_invocation_complete(uc11_inv) is True
    assert _is_arm_invocation_timed_out(uc11_inv.contig_shards[2]) is True  # chr22 timeout propagated cleanly!
    uc11_merged_stats = json.loads(uc11_inv.stats_json_path.read_text(encoding="utf-8"))
    assert uc11_merged_stats["deduped_from_arm"] == "Arm_B2_cal"
    assert uc11_merged_stats["timed_out_shards"] == ["chr22"]
    assert uc11_merged_stats["shard_count"] == 3
    # Merged UC-11_2A VCF contains ONLY surviving stratum contigs (chr1, chr21) and NEVER chr2 from Arm_B2_cal!
    with gzip.open(uc11_inv.out_path, "rt", encoding="utf-8") as gz_fh:
        uc11_chroms = {ln.split("\t", 1)[0] for ln in gz_fh if ln and not ln.startswith("#")}
    assert uc11_chroms == {"chr1", "chr21"} and "chr2" not in uc11_chroms


def test_item5_long_read_nm005_only_arm_b2_cal_stratum3_eval_parity_and_completed_preservation(
    oci_tmp_dir: Path,
) -> None:
    """
    Item 5 regression:
    1. Long-read WGS (`--preset ont` on `P10b` `C16-D2` and `--preset hifi` on `P10a` `C15-D3`) where
       `Arm_B2_cal` differs from `Arm_B2` ONLY by `--noise-model=0.005` scopes `Arm_B2_cal` to the
       3-contig stratum `('chr1', 'chr21', 'chr22')` matching `Arm_A` and `UC-14_2A_ffpe_lr_nm005`,
       records `evaluation_units.arm_shard_contigs["Arm_B2_cal"] == ('chr1', 'chr21', 'chr22')`, and
       filters `eval_bed` in Plane-1 eval & forensics so unscored `chr2..chr20` produce 0 false FNs.
    2. Short-read `Arm_B2_cal` (`P8a` `C03-D1` `--hotspot=builtin-solid`, `P9` `C11-D2` `--preset wgs --noise-model=0.005`)
       and long-read `Arm_B2_cal` carrying extra hotspot/orientation-bias flags remain full-WGS (24 contigs).
    3. Already-completed 24-contig `Arm_B2_cal` outputs on disk are preserved untouched.
    """
    import pyarrow.parquet as pq
    from lib.caller_arms import GRCH38_PRIMARY_CONTIGS
    from lib.oci_colocated_orchestrator import _is_long_read_nm005_only_arm_b2_cal

    # 1. P10b (ONT) and P10a (HiFi) plan assertions
    p10b_mf = oci_tmp_dir / "p10b_item5.json"
    p10b_obj = _write_verbatim_manifest_slice(
        p10b_mf,
        {"P10_C16D2_HG008_T_ONT_UL_54x", "P10_C16D2_HG008_NP_ONT_41x"},
    )
    plan_p10b = build_colocated_pod_execution_plan(
        "P10b",
        manifest_path=p10b_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_A", "Arm_B2", "Arm_B2_cal", "UC-14_2A_ffpe_lr_nm005"),
    )
    p10b_arms = {i.arm_id: i for i in plan_p10b.arm_invocations}
    assert len(p10b_arms["Arm_B2"].contig_shards) == 24
    assert [sh.contig for sh in p10b_arms["Arm_B2_cal"].contig_shards] == ["chr1", "chr21", "chr22"]
    assert [sh.contig for sh in p10b_arms["Arm_A"].contig_shards] == ["chr1", "chr21", "chr22"]
    assert [sh.contig for sh in p10b_arms["UC-14_2A_ffpe_lr_nm005"].contig_shards] == ["chr1", "chr21", "chr22"]
    ev_p10b = plan_p10b.evaluation_units[0]
    assert ev_p10b.arm_shard_contigs["Arm_B2_cal"] == ("chr1", "chr21", "chr22")

    p10a_mf = oci_tmp_dir / "p10a_item5.json"
    _write_verbatim_manifest_slice(
        p10a_mf,
        {"P10_C15D3_HG008_Revio_HiFi_T_106x", "P10_C15D3_HG008_Revio_HiFi_N_D_68x"},
    )
    plan_p10a = build_colocated_pod_execution_plan(
        "P10a",
        manifest_path=p10a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2", "Arm_B2_cal"),
    )
    p10a_arms = {i.arm_id: i for i in plan_p10a.arm_invocations}
    assert len(p10a_arms["Arm_B2"].contig_shards) == 24
    assert [sh.contig for sh in p10a_arms["Arm_B2_cal"].contig_shards] == ["chr1", "chr21", "chr22"]
    assert plan_p10a.evaluation_units[0].arm_shard_contigs["Arm_B2_cal"] == ("chr1", "chr21", "chr22")

    # Hypothetical long-read Arm_B2_cal with extra --orientation-bias=learn or --hotspot= does NOT match nm005-only
    import dataclasses as _dc

    cal_with_ob = _dc.replace(
        p10a_arms["Arm_B2"],
        arm_id="Arm_B2_cal",
        argv=[*p10a_arms["Arm_B2"].argv, "--noise-model=0.005", "--orientation-bias=learn"],
        contig_shards=tuple(
            _dc.replace(sh, arm_id="Arm_B2_cal", argv=[*sh.argv, "--noise-model=0.005", "--orientation-bias=learn"])
            for sh in p10a_arms["Arm_B2"].contig_shards
        ),
    )
    assert _is_long_read_nm005_only_arm_b2_cal(cal_with_ob, p10a_arms["Arm_B2"]) is False

    # 2. Short-read P8a (C03-D1 hotspot) and P9 (C11-D2 Ultima nm005) stay full-WGS (24 contigs)
    p8a_mf = oci_tmp_dir / "p8a_item5_sr.json"
    _write_verbatim_manifest_slice(
        p8a_mf,
        {"P8_C03D1_HG008_BCM_ILMN_T_195x", "P8_C03D1_HG008_BCM_ILMN_N_D_169x"},
    )
    plan_p8a = build_colocated_pod_execution_plan(
        "P8a",
        manifest_path=p8a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2", "Arm_B2_cal"),
    )
    p8a_cal = next(i for i in plan_p8a.arm_invocations if i.arm_id == "Arm_B2_cal")
    assert len(p8a_cal.contig_shards) == 24
    assert len(plan_p8a.evaluation_units[0].arm_shard_contigs["Arm_B2_cal"]) == 24

    # 3. Live 3-contig evaluation BED parity on P10b (zero false chr2 FNs in rtg/aardvark/forensics)
    giab_ref = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38_GIABv3.fasta"
    giab_ref.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, giab_ref)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{giab_ref}.fai"))
    Path(f"{giab_ref}.sdf").mkdir(parents=True, exist_ok=True)
    for it in p10b_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=giab_ref)

    truth_dir = oci_tmp_dir / "prestage" / "static" / "truth"
    truth_dir.mkdir(parents=True, exist_ok=True)
    truth_bed = truth_dir / "HG008_v0.4_smvar_all.bed"
    s3_txt = S3_TEST_BED.read_text(encoding="utf-8").rstrip("\n")
    truth_bed.write_text(f"{s3_txt}\nchr2\t10000\t20000\n", encoding="utf-8")

    plain_truth = truth_dir / "tmp_hg008_chr1_chr2.vcf"
    hdr_lines: list[str] = []
    chr1_recs: list[str] = []
    for raw in GOLDEN_SIMPLE_VCF.read_text(encoding="utf-8").splitlines(keepends=True):
        if raw.startswith("#CHROM"):
            for raw_f in Path(f"{giab_ref}.fai").read_text(encoding="utf-8").splitlines():
                cf = raw_f.split("\t")
                if len(cf) >= 2 and cf[1].isdigit():
                    hdr_lines.append(f"##contig=<ID={cf[0]},length={cf[1]}>\n")
            hdr_lines.append(raw)
        elif raw.startswith("#"):
            hdr_lines.append(raw)
        elif len(chr1_recs) < 2:
            cols = raw.split("\t")
            cols[0] = "chr1"
            chr1_recs.append("\t".join(cols))
    chr2_cols = chr1_recs[0].split("\t")
    chr2_cols[0] = "chr2"
    chr2_cols[1] = "15000"
    plain_truth.write_text("".join([*hdr_lines, *chr1_recs, "\t".join(chr2_cols)]), encoding="utf-8")
    truth_vcf = truth_dir / "HG008_v0.4_smvar.vcf.gz"
    with open(truth_vcf, "wb") as out_fh:
        subprocess.check_call([str(BGZIP_BIN), "-c", str(plain_truth)], stdout=out_fh)
    subprocess.check_call([str(TABIX_BIN), "-p", "vcf", "-f", str(truth_vcf)])
    plain_truth.unlink(missing_ok=True)

    plan_p10b_eval = build_colocated_pod_execution_plan(
        "P10b",
        manifest_path=p10b_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2_cal",),
    )
    assert [sh.contig for sh in plan_p10b_eval.arm_invocations[0].contig_shards] == ["chr1", "chr21", "chr22"]
    assert plan_p10b_eval.evaluation_units[0].arm_shard_contigs["Arm_B2_cal"] == ("chr1", "chr21", "chr22")

    eval_beds_seen: list[Path] = []

    def fake_lr_runner(inv) -> int:
        _write_real_golden_vcf_gz(inv.out_path, max_records=2 if inv.contig == "chr1" else 0, chrom_override="chr1")
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text(
            json.dumps({"cpu_seconds": 1.0, "wall_seconds": 0.5, "exceptions_caught": 0}) + "\n",
            encoding="utf-8",
        )
        return 0

    def fake_lr_eval(cmd, **kw):
        c_list = [str(x) for x in cmd]
        if "vcfeval" in c_list:
            od = Path(c_list[c_list.index("-o") + 1])
            eval_beds_seen.append(Path(c_list[c_list.index("-e") + 1]))
            od.mkdir(parents=True, exist_ok=True)
            (od / "summary.txt").write_text(
                "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
                "---------------------------------------------------------------------------------------------------\n"
                "None                       2              2          0          0     1.0000       1.0000     1.0000\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        if "aardvark" in Path(c_list[0]).name and "compare" in c_list:
            od = Path(c_list[c_list.index("--output-dir") + 1])
            eval_beds_seen.append(Path(c_list[c_list.index("--regions") + 1]))
            od.mkdir(parents=True, exist_ok=True)
            (od / "summary.tsv").write_text(
                "##aardvark_version 1.3.0\n"
                "comparison\tregion_label\tvariant_type\ttruth_total\ttruth_tp\ttruth_fn\t"
                "query_total\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\n"
                "GT\tALL\tALL\t2\t2\t0\t2\t2\t0\t1.0000\t1.0000\t1.0000\n",
                encoding="utf-8",
            )
            return subprocess.CompletedProcess(c_list, 0, "", "")
        return subprocess.run(c_list, **kw)

    p10b_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "p10b_item5_ledger.jsonl")
    res_p10b = run_pod_compute_and_harvest_live(
        plan_p10b_eval,
        ledger=p10b_ledger,
        dry_run=False,
        arm_runner=fake_lr_runner,
        eval_subprocess_runner=fake_lr_eval,
        compute_only=True,
    )
    assert res_p10b["executed_arms"] == 3
    assert len(eval_beds_seen) == 2
    for eb in eval_beds_seen:
        eb_ctgs = {
            ln.split("\t")[0]
            for ln in eb.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.startswith("#")
        }
        assert eb_ctgs == {"chr1"} and "chr2" not in eb_ctgs
    cal_pq = next((plan_p10b_eval.results_dir / "C16").glob("*.Arm_B2_cal.forensics.parquet"))
    cal_chroms = set(pq.read_table(cal_pq).column("chrom").to_pylist())
    assert "chr2" not in cal_chroms

    # Re-building plan after 3-shard completion STILL keeps 3-contig stratum (shard_count == 3)
    plan_p10b_resumed3 = build_colocated_pod_execution_plan(
        "P10b",
        manifest_path=p10b_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2", "Arm_B2_cal"),
    )
    assert plan_p10b_resumed3.evaluation_units[0].arm_shard_contigs["Arm_B2_cal"] == ("chr1", "chr21", "chr22")

    # 4. Already-completed 24-shard Arm_B2_cal outputs on disk are preserved as 24 contigs
    cal_item_id = plan_p10b_eval.arm_invocations[0].item_id
    calls_c16 = plan_p10b_eval.calls_dir / "C16-D2"
    stats_c16 = plan_p10b_eval.stats_dir / "C16-D2"
    for ctg in GRCH38_PRIMARY_CONTIGS:
        sh_v = calls_c16 / f"{cal_item_id}.Arm_B2_cal.shard_{ctg}.vcf.gz"
        sh_s = stats_c16 / f"{cal_item_id}.Arm_B2_cal.shard_{ctg}.stats.json"
        if not sh_v.is_file():
            _write_real_golden_vcf_gz(sh_v, max_records=0, chrom_override="chr1")
        sh_s.write_text('{"cpu_seconds": 0.5, "exceptions_caught": 0}\n', encoding="utf-8")

    plan_p10b_done24 = build_colocated_pod_execution_plan(
        "P10b",
        manifest_path=p10b_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2", "Arm_B2_cal"),
    )
    cal_done24 = next(i for i in plan_p10b_done24.arm_invocations if i.arm_id == "Arm_B2_cal")
    assert len(cal_done24.contig_shards) == 24
    assert len(plan_p10b_done24.evaluation_units[0].arm_shard_contigs["Arm_B2_cal"]) == 24


def test_premerged_only_parent_preserves_shard_child_argv_and_fail_closed_empty_shard_guard(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Regression test for pre-merged-only parent + shard-level dedup child:
    1. When `Arm_B2_cal` on `P9` (`C11-D2`) is already pre-merged complete on disk (`.vcf.gz` +
       `.tbi` + `.stats.json`, with zero `.shard_*.vcf.gz` files on disk), `_optimize_cohort_arm_invocations`
       does NOT strip `UC-11_2A_chem_nm005` shard `argv`s; `Arm_B2_cal` hits `RESUME-SKIP pre-merged complete`
       under the default subprocess runner while `UC-11_2A_chem_nm005` executes its 3 shards cleanly
       without `subprocess.run([])` (`IndexError`).
    2. If a corrupted shard with `argv == []` and an unresolved dedup source reaches the execution loop,
       `run_pod_compute_and_harvest_live` raises a clear `RuntimeError` instead of `IndexError`.
    3. `_is_long_read_nm005_only_arm_b2_cal` standalone fallback also rejects space-separated
       `--hotspot` / `--orientation-bias` / `--noise-model` tokens.
    """
    import dataclasses as _dc
    import lib.oci_colocated_orchestrator as orch
    from lib.oci_colocated_orchestrator import (
        _extract_deduped_from_arm,
        _is_arm_invocation_complete,
        _is_long_read_nm005_only_arm_b2_cal,
        _is_premerged_only_sharded_arm_on_disk,
    )

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    p9_mf = oci_tmp_dir / "p9_premerged_only.json"
    p9_obj = _write_verbatim_manifest_slice(
        p9_mf,
        {"P9_C11D2_HG008_Ultima_T_157x", "P9_C11D2_HG008_Ultima_N_D_160x"},
    )
    for it in p9_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    # Probe initial plan paths to pre-seed ONLY the merged Arm_B2_cal output (zero shard files!)
    probe_plan = build_colocated_pod_execution_plan(
        "P9",
        manifest_path=p9_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2_cal",),
    )
    cal_probe = probe_plan.arm_invocations[0]
    _write_real_golden_vcf_gz(cal_probe.out_path, max_records=3, chrom_override="chr1")
    cal_probe.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
    cal_probe.stats_json_path.write_text(
        json.dumps({"cpu_seconds": 12.0, "wall_seconds": 4.0, "exceptions_caught": 0}) + "\n",
        encoding="utf-8",
    )
    assert not any(sh.out_path.exists() for sh in cal_probe.contig_shards)
    assert _is_premerged_only_sharded_arm_on_disk(cal_probe) is True

    # Build joint plan (Arm_B2_cal + UC-11_2A_chem_nm005): UC-11_2A shards MUST keep non-empty argv!
    joint_plan = build_colocated_pod_execution_plan(
        "P9",
        manifest_path=p9_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2_cal", "UC-11_2A_chem_nm005"),
    )
    uc11_inv = next(i for i in joint_plan.arm_invocations if i.arm_id == "UC-11_2A_chem_nm005")
    assert [sh.contig for sh in uc11_inv.contig_shards] == ["chr1", "chr21", "chr22"]
    assert all(bool(sh.argv) and _extract_deduped_from_arm(sh.notes) is None for sh in uc11_inv.contig_shards)

    # Execute via default subprocess runner (`arm_runner=None`) so Arm_B2_cal hits RESUME-SKIP pre-merged complete
    ran_subprocs: list[list[str]] = []
    orig_run = subprocess.run

    def fake_subproc_run(cmd, **kw):
        c_list = [str(x) for x in cmd]
        assert len(c_list) > 0, "subprocess.run must never be invoked with empty argv=[]"
        if "--stats-json" in c_list:
            ran_subprocs.append(c_list)
            out_p = Path(c_list[c_list.index("--output") + 1])
            st_p = Path(c_list[c_list.index("--stats-json") + 1])
            _write_real_golden_vcf_gz(out_p, max_records=2 if "shard_chr1" in out_p.name else 0, chrom_override="chr1")
            st_p.parent.mkdir(parents=True, exist_ok=True)
            st_p.write_text('{"cpu_seconds": 1.0, "wall_seconds": 0.5, "exceptions_caught": 0}\n', encoding="utf-8")
            return subprocess.CompletedProcess(c_list, 0, "", "")
        return orig_run(c_list, **kw)

    monkeypatch.setattr(orch.subprocess, "run", fake_subproc_run)
    capsys.readouterr()
    ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "premerged_only_ledger.jsonl")
    res = run_pod_compute_and_harvest_live(
        joint_plan,
        ledger=ledger,
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_run,
        compute_only=True,
    )
    out_txt = capsys.readouterr().out
    assert "RESUME-SKIP pre-merged complete arm=Arm_B2_cal" in out_txt
    assert res["executed_arms"] == 3
    assert len(ran_subprocs) == 3
    assert all("UC-11_2A_chem_nm005.shard_" in c[c.index("--output") + 1] for c in ran_subprocs)
    assert _is_arm_invocation_complete(uc11_inv) is True

    # Fail-closed guard: corrupted shard with argv=[] and unresolved dedup parent raises RuntimeError (never IndexError)
    bad_shard = _dc.replace(
        uc11_inv.contig_shards[0],
        argv=[],
        notes="corrupt [deduped_from_arm=NonExistentParent]",
    )
    bad_parent = _dc.replace(uc11_inv, contig_shards=(bad_shard,))
    bad_plan = _dc.replace(joint_plan, arm_invocations=(bad_parent,))
    bad_ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "bad_empty_shard_ledger.jsonl")
    with pytest.raises(RuntimeError, match="empty argv"):
        run_pod_compute_and_harvest_live(
            bad_plan,
            ledger=bad_ledger,
            dry_run=False,
            arm_runner=None,
            compute_only=True,
        )

    # Space-separated --hotspot / --orientation-bias rejected in standalone _is_long_read_nm005_only_arm_b2_cal fallback
    p10a_mf = oci_tmp_dir / "p10a_space_flag.json"
    _write_verbatim_manifest_slice(
        p10a_mf,
        {"P10_C15D3_HG008_Revio_HiFi_T_106x", "P10_C15D3_HG008_Revio_HiFi_N_D_68x"},
    )
    plan_p10a_cal = build_colocated_pod_execution_plan(
        "P10a",
        manifest_path=p10a_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B2",),
    )
    b2_10a = plan_p10a_cal.arm_invocations[0]
    cal_space_hs = _dc.replace(
        b2_10a,
        arm_id="Arm_B2_cal",
        argv=[*b2_10a.argv, "--noise-model=0.005", "--hotspot", "builtin-solid"],
    )
    assert _is_long_read_nm005_only_arm_b2_cal(cal_space_hs, None) is False


def test_evaluate_and_extract_unit_reruns_incomplete_arm_when_only_summary_tsv_exists(
    oci_tmp_dir: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Regression test for w09_p9 (P9 Ultima) mid-evaluation OOM recovery:
    - If a prior interrupted/OOM'd evaluation run left `*.summary.tsv` on disk WITHOUT
      matching `*.unfiltered.parquet` and `*.quadrants.json`, `_evaluate_and_extract_unit`
      (under `eval_runner=subprocess.run`) MUST NOT falsely `RESUME-SKIP` that arm; it
      must re-run `evaluate_unit_arms` so all 3 artifacts exist and are non-empty.
    - Once all 3 artifacts exist with `mtime >= arm_vcf.stat().st_mtime`, a subsequent run
      cleanly hits `[eval] RESUME-SKIP complete`.
    """
    from lib.oci_colocated_orchestrator import _evaluate_and_extract_unit

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    p9_mf = oci_tmp_dir / "p9_eval_resume_safety.json"
    p9_obj = _write_verbatim_manifest_slice(
        p9_mf,
        {"P9_C11D2_HG008_Ultima_T_157x", "P9_C11D2_HG008_Ultima_N_D_160x"},
    )
    for it in p9_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    plan = build_colocated_pod_execution_plan(
        "P9",
        manifest_path=p9_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1",),
    )
    b1_inv = plan.arm_invocations[0]
    _write_real_golden_vcf_gz(b1_inv.out_path, max_records=3, chrom_override="chr1")
    b1_inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
    b1_inv.stats_json_path.write_text('{"cpu_seconds": 5.0, "max_rss_kb": 32000}\n', encoding="utf-8")

    ev_unit = plan.evaluation_units[0]
    claim_dir = plan.results_dir / ev_unit.claim_id
    claim_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{ev_unit.dataset_id}.{ev_unit.item_id}.Arm_B1"
    summary_tsv = claim_dir / f"{stem}.summary.tsv"
    unfiltered_pq = claim_dir / f"{stem}.unfiltered.parquet"
    quadrants_json = claim_dir / f"{stem}.quadrants.json"

    # Simulate stale pre-OOM `summary.tsv` written before `evaluate_unit_arms` died
    summary_tsv.write_text("##aardvark_version 1.3.0\nstale_partial\n", encoding="utf-8")
    assert not unfiltered_pq.exists()
    assert not quadrants_json.exists()

    capsys.readouterr()
    # Run with PATH="" so external rtg/aardvark are skipped while eval_runner IS subprocess.run
    rec1 = _evaluate_and_extract_unit(
        ev_unit,
        results_dir=plan.results_dir,
        study_root=oci_tmp_dir,
        env={"PATH": "", "STUDY_CACHE_DIR": str(oci_tmp_dir)},
        eval_runner=subprocess.run,
    )
    out1 = capsys.readouterr().out
    assert "[eval] RESUME-SKIP complete arm=Arm_B1" not in out1
    assert rec1["evaluated_arms"] == 1
    assert summary_tsv.is_file() and "stale_partial" not in summary_tsv.read_text(encoding="utf-8")
    assert unfiltered_pq.is_file() and unfiltered_pq.stat().st_size > 0
    assert quadrants_json.is_file() and quadrants_json.stat().st_size > 0

    # Now with all 3 complete artifacts on disk, re-running hits RESUME-SKIP complete
    rec2 = _evaluate_and_extract_unit(
        ev_unit,
        results_dir=plan.results_dir,
        study_root=oci_tmp_dir,
        env={"PATH": "", "STUDY_CACHE_DIR": str(oci_tmp_dir)},
        eval_runner=subprocess.run,
    )
    out2 = capsys.readouterr().out
    assert "[eval] RESUME-SKIP complete arm=Arm_B1" in out2
    assert rec2["evaluated_arms"] == 1


def test_p2_c07d4_and_non_wgs_bed_ref_harmonization_plan_and_post_materialize_runtime(
    oci_tmp_dir: Path,
) -> None:
    """
    Regression test for `w01_pilot` (`P2`) `C07-D4` (`Arm_A`) + `C04/C14` `_cached_filter_target_bed_to_contigs`:
    1. `_cached_filter_target_bed_to_contigs` must NOT short-circuit and return an unfiltered BED
       containing GRCh38 `*_alt` contigs when `covered_ctgs` contains all 24 `GRCH38_PRIMARY_CONTIGS`.
    2. `build_colocated_pod_execution_plan("P2", ...)` on `C07-D4` (`P2_C07D4_LBP_LL_T_1ng` /
       `P2_C07D4_LBP_LL_N_10ng`) harmonizes BOTH the calling BED (passed to `Arm_A`..`UC-*`) AND
       `EvaluationUnitSpec.eval_bed` (plus `_ensure_autosome_eval_bed`) against `GRCh38.d1.vd1.fa.fai`.
    3. Post-materialization runtime safety in `_harmonize_invocation_bed_argv` / `_default_arm_runner`:
       when a plan was constructed BEFORE a CRAM was staged on disk (so only `.fai` was known at plan
       time) and the newly-staged CRAM has a stricter `@SQ` subset than `.fai`, `run_pod_compute_and_harvest_live`
       harmonizes the trailing BED against `@SQ` before invoking live `vardictrust` (exiting 0).
    """
    import pysam
    from lib.caller_arms import GRCH38_PRIMARY_CONTIGS
    from lib.oci_colocated_orchestrator import (
        _cached_filter_target_bed_to_contigs,
        _ensure_autosome_eval_bed,
        _harmonize_invocation_bed_argv,
    )

    # 1. _cached_filter_target_bed_to_contigs filters *_alt contigs even when all 24 primary contigs covered
    alt_exome_bed = oci_tmp_dir / "prestage" / "static" / "truth" / "seqc2_hg38.exome_regions.bed"
    alt_exome_bed.parent.mkdir(parents=True, exist_ok=True)
    alt_exome_bed.write_text(
        "chr1\t755917\t756117\n"
        "chr7\t1000\t1200\n"
        "chr1_KI270766v1_alt\t1658\t1778\n"
        "chr7_KI270803v1_alt\t364474\t364832\n"
        "chr15_KI270850v1_alt\t1000\t1200\n"
        "chr17_KI270909v1_alt\t1000\t1200\n"
        "chr19_KI270938v1_alt\t1000\t1200\n"
        "chr22_KI270879v1_alt\t270300\t270497\n",
        encoding="utf-8",
    )
    filtered_24 = _cached_filter_target_bed_to_contigs(
        alt_exome_bed, list(GRCH38_PRIMARY_CONTIGS), oci_tmp_dir
    )
    assert filtered_24 != alt_exome_bed and filtered_24.is_file()
    assert filtered_24.read_text(encoding="utf-8").splitlines() == [
        "chr1\t755917\t756117",
        "chr7\t1000\t1200",
    ]

    # 2. Plan-time harmonization on P2 C07-D4 BEFORE CRAMs are staged on disk (only .fai exists)
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    p2_mf = oci_tmp_dir / "p2_c07d4_refname.json"
    p2_obj = _write_verbatim_manifest_slice(
        p2_mf,
        {"P2_C07D4_LBP_LL_T_1ng", "P2_C07D4_LBP_LL_N_10ng"},
    )

    plan = build_colocated_pod_execution_plan(
        "P2",
        manifest_path=p2_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_A",),
    )
    assert len(plan.arm_invocations) == 1
    arm_a = plan.arm_invocations[0]
    assert arm_a.item_id == "P2_C07D4_LBP_LL_T_1ng_vs_P2_C07D4_LBP_LL_N_10ng"
    plan_bed = Path(arm_a.argv[-1])
    assert plan_bed != alt_exome_bed and plan_bed.is_file()
    # hg19.fa.fai has chr1 & chr7 (and zero *_alt contigs)
    assert plan_bed.read_text(encoding="utf-8").splitlines() == [
        "chr1\t755917\t756117",
        "chr7\t1000\t1200",
    ]
    assert len(plan.evaluation_units) == 1
    ev_bed = plan.evaluation_units[0].eval_bed
    assert ev_bed is not None and ev_bed.is_file()
    assert ev_bed.read_text(encoding="utf-8").splitlines() == [
        "chr1\t755917\t756117",
        "chr7\t1000\t1200",
    ]
    # _ensure_autosome_eval_bed also harmonizes raw BEDs containing *_alt contigs
    ensured_eval = _ensure_autosome_eval_bed(alt_exome_bed, ref_dst, "GRCh38.d1.vd1", oci_tmp_dir)
    assert ensured_eval != alt_exome_bed
    assert ensured_eval.read_text(encoding="utf-8").splitlines() == [
        "chr1\t755917\t756117",
        "chr7\t1000\t1200",
    ]

    # 3. Post-materialization runtime safety: now stage CRAMs whose @SQ header has ONLY chr1 (no chr7!)
    colo_bam = (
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
    for it in p2_obj["items"]:
        cram_p = oci_tmp_dir / "prestage" / str(it["dest"])
        cram_p.parent.mkdir(parents=True, exist_ok=True)
        with pysam.AlignmentFile(str(colo_bam), "rb") as src_bam:
            hdr = src_bam.header.to_dict()
            hdr["SQ"] = [sq for sq in hdr.get("SQ", []) if sq.get("SN") == "chr1"]
            with pysam.AlignmentFile(
                str(cram_p), "wc", header=hdr, reference_filename=str(ref_dst)
            ) as dst_cram:
                for read in src_bam.fetch("chr1", 755900, 756200):
                    read.reference_id = 0
                    if read.next_reference_id not in (-1, 0):
                        read.next_reference_id = -1
                        read.next_reference_start = -1
                    dst_cram.write(read)
        pysam.index(str(cram_p))

    eff_argv = _harmonize_invocation_bed_argv(arm_a, study_root=oci_tmp_dir)
    runtime_bed = Path(eff_argv[-1])
    assert runtime_bed != plan_bed and runtime_bed.is_file()
    assert runtime_bed.read_text(encoding="utf-8").splitlines() == ["chr1\t755917\t756117"]

    # Execute live through run_pod_compute_and_harvest_live (default _default_arm_runner)
    ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "c07d4_refname_ledger.jsonl")
    res = run_pod_compute_and_harvest_live(
        plan,
        ledger=ledger,
        dry_run=False,
        arm_runner=None,
        compute_only=True,
    )
    assert res["executed_arms"] == 1
    assert arm_a.out_path.is_file() and Path(f"{arm_a.out_path}.tbi").is_file()
    assert json.loads(arm_a.stats_json_path.read_text(encoding="utf-8"))["exceptions_caught"] == 0


def test_resolve_plane1_parallel_budget_shapes_proc_meminfo_and_env_overrides(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify `_resolve_plane1_parallel_budget`:
    - `16c/128G (32 vCPU)` -> `(5, 6)` (both exact `128.0` GiB and Linux `MemTotal` ~`125.8` GiB)
    - `8c/64G (16 vCPU)` -> `(2, 8)` (both exact `64.0` GiB and Linux `MemTotal` ~`62.5` GiB)
    - `4c/32G (8 vCPU)` -> `(1, 0)`
    - `/proc/meminfo` parsing + `0.0` fallback -> `(1, 0)`
    - `VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS` env overrides & bounds clamping `[1, max(1, cpu_count)]`.
    """
    import lib.oci_colocated_orchestrator as orch
    from lib.oci_colocated_orchestrator import (
        _read_proc_memtotal_gib,
        _resolve_plane1_parallel_budget,
    )

    # 1. Standard OCI Flex worker shapes
    assert _resolve_plane1_parallel_budget(cpu_count=32, total_ram_gib=128.0, env={}) == (5, 6)
    assert _resolve_plane1_parallel_budget(cpu_count=32, total_ram_gib=125.8, env={}) == (5, 6)
    assert _resolve_plane1_parallel_budget(cpu_count=16, total_ram_gib=64.0, env={}) == (2, 8)
    assert _resolve_plane1_parallel_budget(cpu_count=16, total_ram_gib=62.5, env={}) == (2, 8)
    assert _resolve_plane1_parallel_budget(cpu_count=8, total_ram_gib=32.0, env={}) == (1, 0)

    # 2. Cap at 5 shards + independent RAM/CPU caps
    assert _resolve_plane1_parallel_budget(cpu_count=64, total_ram_gib=256.0, env={}) == (5, 12)
    assert _resolve_plane1_parallel_budget(cpu_count=32, total_ram_gib=60.0, env={}) == (2, 16)
    assert _resolve_plane1_parallel_budget(cpu_count=18, total_ram_gib=128.0, env={}) == (3, 6)

    # 3. /proc/meminfo MemTotal parser + unreadable fallback (0.0 -> (1, 0))
    fake_meminfo = oci_tmp_dir / "proc_meminfo"
    fake_meminfo.write_text(
        "MemTotal:       134217728 kB\nMemFree:         67108864 kB\n",
        encoding="utf-8",
    )
    assert _read_proc_memtotal_gib(fake_meminfo) == pytest.approx(128.0)
    assert _read_proc_memtotal_gib(oci_tmp_dir / "nonexistent_meminfo") == 0.0

    monkeypatch.setattr(orch, "_read_proc_memtotal_gib", lambda: 0.0)
    assert _resolve_plane1_parallel_budget(cpu_count=32, total_ram_gib=None, env={}) == (1, 0)

    monkeypatch.setattr(orch, "_read_proc_memtotal_gib", lambda: 128.0)
    assert _resolve_plane1_parallel_budget(cpu_count=32, total_ram_gib=None, env={}) == (5, 6)

    # 4. Env overrides VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS
    assert _resolve_plane1_parallel_budget(
        cpu_count=32,
        total_ram_gib=128.0,
        env={"VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS": "1"},
    ) == (1, 0)
    assert _resolve_plane1_parallel_budget(
        cpu_count=32,
        total_ram_gib=128.0,
        env={"VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS": "4"},
    ) == (4, 8)
    assert _resolve_plane1_parallel_budget(
        cpu_count=16,
        total_ram_gib=64.0,
        env={"VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS": "99"},
    ) == (16, 1)
    assert _resolve_plane1_parallel_budget(
        cpu_count=16,
        total_ram_gib=64.0,
        env={"VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS": "0"},
    ) == (1, 0)
    assert _resolve_plane1_parallel_budget(
        cpu_count=16,
        total_ram_gib=64.0,
        env={"VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS": "-3"},
    ) == (1, 0)


def test_plane1_concurrent_overlap_single_arm_shards_and_multi_arm_chr1_stragglers(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Real concurrent overlap proof (`threading.Barrier` + active-worker high-water mark):
    1. When `arm_runner` is supplied and `plane1_max_parallel_shards is None`, execution stays
       strictly serial (`peak_active == 1`).
    2. Multi-shard single arm (`P7` `HPC-9c` `Arm_B1` `chr1`, `chr21`, `chr22`) with
       `plane1_max_parallel_shards=3` overlaps all 3 shards simultaneously at a 3-party
       `threading.Barrier(3)` (`peak_active == 3 >= 2`), logs `PLANE1_PARALLEL_SHARDS`, and
       merges all 3 shards cleanly.
    3. Multi-arm `chr1` stragglers (`P7` `HPC-9b` `Arm_B1`/`Arm_B1_gateG`/`Arm_B2` + `HPC-9c` `Arm_B1`)
       with pre-completed `chr21`/`chr22` shards on disk under `arm_runner=None` and
       `plane1_max_parallel_shards=4`: resume-skipped shards consume ZERO pool slots while all 4
       distinct arms' `chr1` stragglers synchronize simultaneously at `threading.Barrier(4)`!
    """
    import threading
    import lib.oci_colocated_orchestrator as orch

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    # 1 & 2. Single-arm 3-shard plan on P7 HPC-9c ONT
    p7_single_mf = oci_tmp_dir / "p7_single_arm_overlap.json"
    p7_single_obj = _write_verbatim_manifest_slice(
        p7_single_mf,
        {"P7_HPC9c_ClinONT_barcode01_cram"},
    )
    for it in p7_single_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    plan_single = build_colocated_pod_execution_plan(
        "P7",
        manifest_path=p7_single_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1",),
    )
    assert [sh.contig for sh in plan_single.arm_invocations[0].contig_shards] == ["chr1", "chr21", "chr22"]

    # (a) Default with mock arm_runner and plane1_max_parallel_shards=None -> serial (peak_active == 1)
    lock_s = threading.Lock()
    active_s = 0
    peak_s = 0

    def serial_mock_runner(inv) -> int:
        nonlocal active_s, peak_s
        with lock_s:
            active_s += 1
            peak_s = max(peak_s, active_s)
        try:
            _write_real_golden_vcf_gz(
                inv.out_path,
                max_records=2 if inv.contig == "chr1" else 0,
                chrom_override="chr1",
            )
            inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
            inv.stats_json_path.write_text(
                '{"cpu_seconds": 1.0, "wall_seconds": 0.5, "exceptions_caught": 0}\n',
                encoding="utf-8",
            )
            return 0
        finally:
            with lock_s:
                active_s -= 1

    capsys.readouterr()
    run_pod_compute_and_harvest_live(
        plan_single,
        ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "serial_default_ledger.jsonl"),
        dry_run=False,
        arm_runner=serial_mock_runner,
        compute_only=True,
    )
    assert peak_s == 1
    assert "PLANE1_PARALLEL_SHARDS" not in capsys.readouterr().out

    # Clean calls/stats for parallel single-arm barrier proof
    shutil.rmtree(plan_single.calls_dir, ignore_errors=True)
    shutil.rmtree(plan_single.stats_dir, ignore_errors=True)

    # (b) Explicit plane1_max_parallel_shards=3 -> all 3 shards synchronize at Barrier(3)
    monkeypatch.setattr(orch.os, "cpu_count", lambda: 24)
    barrier_3 = threading.Barrier(3, timeout=10.0)
    lock_p = threading.Lock()
    active_p = 0
    peak_p = 0

    def parallel_single_arm_runner(inv) -> int:
        nonlocal active_p, peak_p
        with lock_p:
            active_p += 1
            peak_p = max(peak_p, active_p)
        try:
            barrier_3.wait()
            _write_real_golden_vcf_gz(
                inv.out_path,
                max_records=2 if inv.contig == "chr1" else 0,
                chrom_override="chr1",
            )
            inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
            inv.stats_json_path.write_text(
                '{"cpu_seconds": 1.25, "wall_seconds": 0.5, "exceptions_caught": 0}\n',
                encoding="utf-8",
            )
            return 0
        finally:
            with lock_p:
                active_p -= 1

    capsys.readouterr()
    res_par3 = run_pod_compute_and_harvest_live(
        plan_single,
        ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "par3_single_ledger.jsonl"),
        dry_run=False,
        arm_runner=parallel_single_arm_runner,
        compute_only=True,
        plane1_max_parallel_shards=3,
    )
    out_par3 = capsys.readouterr().out
    assert "[compute-pod] PLANE1_PARALLEL_SHARDS pod=P7 max_parallel=3 per_shard_threads=8" in out_par3
    assert peak_p == 3
    assert res_par3["executed_arms"] == 3
    merged_single_stats = json.loads(plan_single.arm_invocations[0].stats_json_path.read_text(encoding="utf-8"))
    assert merged_single_stats["cpu_seconds"] == pytest.approx(3.75)

    # 3. Multi-arm chr1 stragglers across HPC-9b + HPC-9c with pre-completed non-chr1 shards (0 pool slots consumed!)
    shutil.rmtree(plan_single.calls_dir, ignore_errors=True)
    shutil.rmtree(plan_single.stats_dir, ignore_errors=True)

    p7_multi_mf = oci_tmp_dir / "p7_multi_arm_chr1_overlap.json"
    p7_multi_obj = _write_verbatim_manifest_slice(
        p7_multi_mf,
        {
            "P7_HPC9b_Hs578_Tumor_ONT",
            "P7_HPC9b_Hs578_Normal_ONT",
            "P7_HPC9c_ClinONT_barcode01_cram",
        },
    )
    for it in p7_multi_obj["items"]:
        cram_dst = oci_tmp_dir / "prestage" / str(it["dest"])
        if not cram_dst.is_file():
            _write_real_colo829_cram31_slice(cram_dst, ref_fa=ref_dst)

    plan_multi = build_colocated_pod_execution_plan(
        "P7",
        manifest_path=p7_multi_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        gate_g_info={"locked": True, "gate_g_mask": "all", "provenance": "live_issue185"},
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B1_gateG"),
    )
    # 4 distinct sharded arms: HPC-9b (Arm_B1, Arm_B1_gateG) + HPC-9c (Arm_B1, Arm_B1_gateG)
    assert len(plan_multi.arm_invocations) == 4
    # Pre-complete chr21 and chr22 on disk so ONLY the 4 chr1 stragglers across the 4 arms are uncompleted
    for inv in plan_multi.arm_invocations:
        for sh in inv.contig_shards:
            if sh.contig != "chr1":
                _write_real_golden_vcf_gz(sh.out_path, max_records=0, chrom_override="chr1")
                sh.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
                sh.stats_json_path.write_text(
                    '{"cpu_seconds": 0.25, "wall_seconds": 0.1, "exceptions_caught": 0}\n',
                    encoding="utf-8",
                )

    chr1_barrier_4 = threading.Barrier(4, timeout=15.0)
    chr1_lock = threading.Lock()
    active_chr1 = 0
    peak_chr1 = 0
    chr1_arms_overlapped: list[tuple[str, str]] = []
    orig_subproc_run = subprocess.run

    def fake_multi_chr1_subproc(cmd, *args, **kwargs):
        nonlocal active_chr1, peak_chr1
        c_list = [str(x) for x in cmd]
        if "--stats-json" in c_list:
            out_p = Path(c_list[c_list.index("--output") + 1])
            st_p = Path(c_list[c_list.index("--stats-json") + 1])
            assert ".shard_chr1." in out_p.name, f"Resume-skipped shard leaked into subprocess pool: {out_p}"
            with chr1_lock:
                active_chr1 += 1
                peak_chr1 = max(peak_chr1, active_chr1)
                chr1_arms_overlapped.append((out_p.parent.name, out_p.name))
            try:
                chr1_barrier_4.wait()
                _write_real_golden_vcf_gz(out_p, max_records=2, chrom_override="chr1")
                st_p.parent.mkdir(parents=True, exist_ok=True)
                st_p.write_text(
                    '{"cpu_seconds": 2.0, "wall_seconds": 1.0, "exceptions_caught": 0}\n',
                    encoding="utf-8",
                )
                return subprocess.CompletedProcess(c_list, 0, stdout="", stderr="")
            finally:
                with chr1_lock:
                    active_chr1 -= 1
        return orig_subproc_run(c_list, *args, **kwargs)

    monkeypatch.setattr(orch.subprocess, "run", fake_multi_chr1_subproc)
    res_multi = run_pod_compute_and_harvest_live(
        plan_multi,
        ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "par4_multi_chr1_ledger.jsonl"),
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_subproc_run,
        compute_only=True,
        plane1_max_parallel_shards=4,
    )
    assert peak_chr1 == 4
    assert len(chr1_arms_overlapped) == 4
    assert res_multi["executed_arms"] == 12  # 8 resume-skipped + 4 concurrent chr1 stragglers
    assert all(orch._is_arm_invocation_complete(inv) for inv in plan_multi.arm_invocations)


def test_plane1_concurrent_dedup_dag_ordering_never_races(
    oci_tmp_dir: Path,
) -> None:
    """
    Verify dedup parent->child ordering (`Arm_B2` -> `Arm_B2_cal` and `_extract_deduped_from_arm`,
    both full-arm and shard-level) never races under `plane1_max_parallel_shards > 1`:
    1. Planned `[deduped_from_arm=Arm_B2]` (`P8c` `C08-D1`) AND raw un-collapsed `Arm_B2` -> `Arm_B2_cal`
       wait for all parent shards + merge to settle before materializing `Arm_B2_cal`, executing
       ZERO `Arm_B2_cal` shards while other independent arms run concurrently.
    2. Shard-level `[deduped_from_arm=Arm_B2_cal]` (even when `plan.arm_invocations` is reversed)
       waits for each parent shard to settle under `plane1_max_parallel_shards=4` without racing.
    """
    import dataclasses as _dc
    import threading
    import time as _time
    from lib.oci_colocated_orchestrator import (
        _extract_deduped_from_arm,
        _is_arm_invocation_complete,
        _optimize_cohort_arm_invocations,
    )

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    # 1. Full-arm dedup (Arm_B1 + Arm_B2 + Arm_B2_cal on P8c C08-D1, scoped to 3 contigs for fast concurrency test)
    p8c_mf = oci_tmp_dir / "p8c_concurrent_dedup.json"
    p8c_obj = _write_verbatim_manifest_slice(
        p8c_mf,
        {"P8_C08D1_HG008_Axelios1_T_119X", "P8_C08D1_HG008_Axelios1_N_D_44X"},
    )
    for it in p8c_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    base_p8c = build_colocated_pod_execution_plan(
        "P8c",
        manifest_path=p8c_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1", "Arm_B2", "Arm_B2_cal"),
    )
    b1_full = next(i for i in base_p8c.arm_invocations if i.arm_id == "Arm_B1")
    b2_full = next(i for i in base_p8c.arm_invocations if i.arm_id == "Arm_B2")
    cal_dedup = next(i for i in base_p8c.arm_invocations if i.arm_id == "Arm_B2_cal")
    assert _extract_deduped_from_arm(cal_dedup.notes) == "Arm_B2"

    b1_3 = _dc.replace(b1_full, contig_shards=b1_full.contig_shards[:3])
    b2_3 = _dc.replace(b2_full, contig_shards=b2_full.contig_shards[:3])
    # Also construct a raw un-collapsed Arm_B2_cal (non-empty argv, NO [deduped_from_arm=...] marker!)
    raw_cal_3 = _dc.replace(
        b2_3,
        arm_id="Arm_B2_cal",
        argv=[tok.replace(".Arm_B2.", ".Arm_B2_cal.") for tok in b2_3.argv],
        out_path=Path(str(b2_3.out_path).replace(".Arm_B2.", ".Arm_B2_cal.")),
        stats_json_path=Path(str(b2_3.stats_json_path).replace(".Arm_B2.", ".Arm_B2_cal.")),
        notes="Raw un-collapsed Arm_B2_cal",
        contig_shards=tuple(
            _dc.replace(
                sh,
                arm_id="Arm_B2_cal",
                argv=[tok.replace(".Arm_B2.", ".Arm_B2_cal.") for tok in sh.argv],
                out_path=Path(str(sh.out_path).replace(".Arm_B2.", ".Arm_B2_cal.")),
                stats_json_path=Path(str(sh.stats_json_path).replace(".Arm_B2.", ".Arm_B2_cal.")),
                notes="Raw un-collapsed Arm_B2_cal shard",
            )
            for sh in b2_3.contig_shards
        ),
    )
    # Also include a full-arm [deduped_from_arm=Arm_B1] child placed BEFORE its parent in plan.arm_invocations
    uc_from_b1 = _dc.replace(
        b1_3,
        arm_id="UC-8_2A_sv_L1000_I50",
        argv=[],
        contig_shards=(),
        out_path=Path(str(b1_3.out_path).replace(".Arm_B1.", ".UC-8_2A_sv_L1000_I50.")),
        stats_json_path=Path(str(b1_3.stats_json_path).replace(".Arm_B1.", ".UC-8_2A_sv_L1000_I50.")),
        notes="dedup child [deduped_from_arm=Arm_B1]",
    )

    for variant_label, cal_variant in (("marked_dedup", cal_dedup), ("raw_uncollapsed", raw_cal_3)):
        shutil.rmtree(base_p8c.calls_dir, ignore_errors=True)
        shutil.rmtree(base_p8c.stats_dir, ignore_errors=True)
        # Deliberately put children BEFORE parents in plan.arm_invocations!
        plan_dag = _dc.replace(
            base_p8c,
            arm_invocations=(uc_from_b1, cal_variant, b1_3, b2_3),
            evaluation_units=(),
        )
        ran_arms: list[tuple[str, str | None]] = []
        ran_lock = threading.Lock()
        overlap_barrier = threading.Barrier(4, timeout=10.0)
        barrier_broken_ok = False

        def dag_runner(inv) -> int:
            nonlocal barrier_broken_ok
            with ran_lock:
                ran_arms.append((inv.arm_id, inv.contig))
            # First 4 shards across Arm_B1 and Arm_B2 overlap concurrently while Arm_B2 is still unfinished
            if not barrier_broken_ok:
                try:
                    if overlap_barrier.wait() == 0:
                        barrier_broken_ok = True
                except threading.BrokenBarrierError:
                    pass
            _time.sleep(0.03)
            _write_real_golden_vcf_gz(
                inv.out_path,
                max_records=2 if inv.contig == "chr1" else 0,
                chrom_override="chr1",
            )
            inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
            inv.stats_json_path.write_text(
                '{"cpu_seconds": 1.0, "wall_seconds": 0.2, "exceptions_caught": 0}\n',
                encoding="utf-8",
            )
            return 0

        res_dag = run_pod_compute_and_harvest_live(
            plan_dag,
            ledger=CheckpointLedger(
                oci_tmp_dir / "runs" / "v1.3.x-baseline" / f"dag_{variant_label}_ledger.jsonl"
            ),
            dry_run=False,
            arm_runner=dag_runner,
            compute_only=True,
            plane1_max_parallel_shards=4,
        )
        assert res_dag["executed_arms"] == 6, variant_label
        assert {a for a, _c in ran_arms} == {"Arm_B1", "Arm_B2"}, (variant_label, ran_arms)
        assert _is_arm_invocation_complete(cal_variant), variant_label
        assert _is_arm_invocation_complete(uc_from_b1), variant_label
        assert json.loads(cal_variant.stats_json_path.read_text(encoding="utf-8"))["deduped_from_arm"] == "Arm_B2"
        assert json.loads(uc_from_b1.stats_json_path.read_text(encoding="utf-8"))["deduped_from_arm"] == "Arm_B1"

    # 2. Shard-level dedup (4-shard parent Arm_B2_cal -> 3-shard child UC-11_2A_chem_nm005, reversed order)
    shutil.rmtree(base_p8c.calls_dir, ignore_errors=True)
    shutil.rmtree(base_p8c.stats_dir, ignore_errors=True)

    def _with_flags(inv_in, arm_name: str, extra: tuple[str, ...]):
        rep = [tok.replace(".Arm_B2.", f".{arm_name}.") for tok in inv_in.argv]
        oidx = rep.index("--output")
        return _dc.replace(
            inv_in,
            arm_id=arm_name,
            argv=[*rep[:oidx], *extra, *rep[oidx:]],
            out_path=Path(str(inv_in.out_path).replace(".Arm_B2.", f".{arm_name}.")),
            stats_json_path=Path(str(inv_in.stats_json_path).replace(".Arm_B2.", f".{arm_name}.")),
        )

    parent_4 = _dc.replace(
        _with_flags(b2_full, "Arm_B2_cal", ("--noise-model=0.005", "--orientation-bias=learn")),
        contig_shards=tuple(
            _with_flags(sh, "Arm_B2_cal", ("--noise-model=0.005", "--orientation-bias=learn"))
            for sh in (b2_full.contig_shards[0], b2_full.contig_shards[1], b2_full.contig_shards[20], b2_full.contig_shards[21])
        ),
    )
    child_3_raw = _dc.replace(
        _with_flags(b2_full, "UC-11_2A_chem_nm005", ("--noise-model=0.005", "--orientation-bias=learn")),
        contig_shards=tuple(
            _with_flags(sh, "UC-11_2A_chem_nm005", ("--noise-model=0.005", "--orientation-bias=learn"))
            for sh in (b2_full.contig_shards[0], b2_full.contig_shards[20], b2_full.contig_shards[21])
        ),
    )
    opt_sh_invs, _ = _optimize_cohort_arm_invocations(
        base_p8c.evaluation_units[0].cohort,
        (parent_4, child_3_raw),
    )
    child_3_opt = next(i for i in opt_sh_invs if i.arm_id == "UC-11_2A_chem_nm005")
    assert all(sh.argv == [] and _extract_deduped_from_arm(sh.notes) == "Arm_B2_cal" for sh in child_3_opt.contig_shards)

    shard_ran: list[tuple[str, str | None]] = []
    shard_bar = threading.Barrier(4, timeout=10.0)

    def shard_dedup_runner(inv) -> int:
        with ran_lock:
            shard_ran.append((inv.arm_id, inv.contig))
        shard_bar.wait()
        _write_real_golden_vcf_gz(
            inv.out_path,
            max_records=1 if inv.contig in ("chr1", "chr2") else 0,
            chrom_override="chr2" if inv.contig == "chr2" else "chr1",
        )
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text(
            '{"cpu_seconds": 1.5, "wall_seconds": 0.25, "exceptions_caught": 0}\n',
            encoding="utf-8",
        )
        return 0

    plan_sh_dedup = _dc.replace(
        base_p8c,
        arm_invocations=tuple(reversed(opt_sh_invs)),
        evaluation_units=(),
    )
    res_sh = run_pod_compute_and_harvest_live(
        plan_sh_dedup,
        ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "shard_dedup_par_ledger.jsonl"),
        dry_run=False,
        arm_runner=shard_dedup_runner,
        compute_only=True,
        plane1_max_parallel_shards=4,
    )
    assert res_sh["executed_arms"] == 4
    assert {a for a, _c in shard_ran} == {"Arm_B2_cal"}
    assert _is_arm_invocation_complete(child_3_opt)
    child_stats = json.loads(child_3_opt.stats_json_path.read_text(encoding="utf-8"))
    assert child_stats["deduped_from_arm"] == "Arm_B2_cal"
    assert child_stats["shard_count"] == 3


def test_plane1_rayon_num_threads_injection_and_preservation(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify `RAYON_NUM_THREADS` handling in `_default_arm_runner`:
    - Injected as `str(per_shard_threads)` when `max_parallel > 1`, `inv.mode` is not SoC,
      and `-th` / `--threads` / `--threads=...` are all absent (without mutating `inv.argv`).
    - Preserved untouched when `-th`, `--threads`, or `--threads=...` is present, when
      `inv.mode` is `soc_local` / `soc_unseen_oci`, or when `max_parallel == 1`.
    """
    import dataclasses as _dc
    import threading
    import lib.oci_colocated_orchestrator as orch

    monkeypatch.delenv("VARDICTRUST_PLANE1_MAX_PARALLEL_SHARDS", raising=False)
    monkeypatch.delenv("RAYON_NUM_THREADS", raising=False)
    monkeypatch.setattr(orch.os, "cpu_count", lambda: 32)
    monkeypatch.setattr(orch, "_read_proc_memtotal_gib", lambda: 128.0)

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    p1_mf = oci_tmp_dir / "p1_rayon_threads.json"
    p1_obj = _write_verbatim_manifest_slice(p1_mf, {"P1_C05D1_Canary_SRR6244735"})
    for it in p1_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    base_plan = build_colocated_pod_execution_plan(
        "P1",
        manifest_path=p1_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1",),
    )
    b1_template = base_plan.arm_invocations[0]
    orig_argv_snapshot = list(b1_template.argv)

    def _clone_inv(arm_id: str, extra_flags: tuple[str, ...], *, mode: str = "simple"):
        rep = [tok.replace(".Arm_B1.", f".{arm_id}.") for tok in orig_argv_snapshot]
        oidx = rep.index("--output")
        return _dc.replace(
            b1_template,
            arm_id=arm_id,
            mode=mode,
            argv=[*rep[:oidx], *extra_flags, *rep[oidx:]],
            out_path=Path(str(b1_template.out_path).replace(".Arm_B1.", f".{arm_id}.")),
            stats_json_path=Path(str(b1_template.stats_json_path).replace(".Arm_B1.", f".{arm_id}.")),
        )

    inv_default = _clone_inv("UC-1_default_no_th", ())
    inv_dash_th = _clone_inv("UC-2_explicit_th", ("-th", "4"))
    inv_long_threads = _clone_inv("UC-3_explicit_threads", ("--threads", "4"))
    inv_eq_threads = _clone_inv("UC-4_explicit_threads_eq", ("--threads=4",))
    inv_soc_local = _clone_inv("Arm_SoC_local_mock", (), mode="soc_local")

    plan_threads = _dc.replace(
        base_plan,
        arm_invocations=(inv_default, inv_dash_th, inv_long_threads, inv_eq_threads, inv_soc_local),
        evaluation_units=(),
    )

    recorded_rayon: dict[str, str | None] = {}
    rec_lock = threading.Lock()
    orig_subproc_run = subprocess.run

    def spy_subproc_run(cmd, *args, **kwargs):
        c_list = [str(x) for x in cmd]
        if "--stats-json" in c_list:
            out_p = Path(c_list[c_list.index("--output") + 1])
            st_p = Path(c_list[c_list.index("--stats-json") + 1])
            env_passed = kwargs.get("env") or {}
            for cand_inv in plan_threads.arm_invocations:
                if out_p == cand_inv.out_path:
                    with rec_lock:
                        recorded_rayon[cand_inv.arm_id] = env_passed.get("RAYON_NUM_THREADS")
                    break
            _write_real_golden_vcf_gz(out_p, max_records=1, chrom_override="chr1")
            st_p.parent.mkdir(parents=True, exist_ok=True)
            st_p.write_text('{"cpu_seconds": 0.5, "exceptions_caught": 0}\n', encoding="utf-8")
            return subprocess.CompletedProcess(c_list, 0, stdout="", stderr="")
        return orig_subproc_run(c_list, *args, **kwargs)

    monkeypatch.setattr(orch.subprocess, "run", spy_subproc_run)

    # 1. Hardware-resolved 32 vCPU / 128 GiB -> max_parallel=5, per_shard_threads=6
    run_pod_compute_and_harvest_live(
        plan_threads,
        ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "rayon_par5_ledger.jsonl"),
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_subproc_run,
        compute_only=True,
    )
    assert recorded_rayon["UC-1_default_no_th"] == "6"
    assert recorded_rayon["UC-2_explicit_th"] is None
    assert recorded_rayon["UC-3_explicit_threads"] is None
    assert recorded_rayon["UC-4_explicit_threads_eq"] is None
    assert recorded_rayon["Arm_SoC_local_mock"] is None
    # inv.argv must not be mutated
    assert "-th" not in inv_default.argv and "--threads" not in inv_default.argv

    # 2. Serial mode (plane1_max_parallel_shards=1 -> per_shard_threads=0) preserves pre-existing env untouched
    shutil.rmtree(plan_threads.calls_dir, ignore_errors=True)
    shutil.rmtree(plan_threads.stats_dir, ignore_errors=True)
    recorded_rayon.clear()
    monkeypatch.setenv("RAYON_NUM_THREADS", "11")

    run_pod_compute_and_harvest_live(
        _dc.replace(plan_threads, arm_invocations=(inv_default, inv_dash_th)),
        ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "rayon_serial_ledger.jsonl"),
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_subproc_run,
        compute_only=True,
        plane1_max_parallel_shards=1,
    )
    assert recorded_rayon["UC-1_default_no_th"] == "11"
    assert recorded_rayon["UC-2_explicit_th"] == "11"


def test_plane1_concurrent_fail_fast_cancellation_drain_and_oom_timeout_receipts(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify concurrent error handling & receipt fidelity:
    1. Fail-fast under `plane1_max_parallel_shards=3` across 9 shards cancels queued unstarted
       futures, drains in-flight sibling futures cleanly before raising (`active_in_flight == 0`
       inside `except RuntimeError:`), and raises the exact `RuntimeError` including stderr tail.
    2. Concurrent OOM (`-9`, `137`) + `TimeoutExpired` (`124`) + surviving shards preserve exact
       deterministic `timed_out_shards` and `oom_killed_shards` receipts (and all-shards-timeout
       still raises `RuntimeError`).
    """
    import dataclasses as _dc
    import threading
    import time as _time
    import lib.oci_colocated_orchestrator as orch

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    p3_mf = oci_tmp_dir / "p3_concurrent_fail_oom.json"
    p3_obj = _write_verbatim_manifest_slice(p3_mf, {"P3_C12D2_NA12878_1000G_cram"})
    for it in p3_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)
    base_p3 = build_colocated_pod_execution_plan(
        "P3",
        manifest_path=p3_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        include_unseen_soc=False,
        arms_filter=("Arm_B1",),
    )
    b1_24 = base_p3.arm_invocations[0]
    orig_subproc_run = subprocess.run

    # 1. Fail-fast test: 9 shards under max_parallel=3; shard_chr2 fails with rc=2 while chr1 & chr3 are in-flight
    b1_9 = _dc.replace(b1_24, contig_shards=b1_24.contig_shards[:9])
    plan_fail = _dc.replace(base_p3, arm_invocations=(b1_9,), evaluation_units=())

    first_wave_bar = threading.Barrier(3, timeout=10.0)
    ff_lock = threading.Lock()
    active_in_flight = 0
    started_contigs: list[str] = []

    def fail_fast_subproc(cmd, *args, **kwargs):
        nonlocal active_in_flight
        c_list = [str(x) for x in cmd]
        if "--stats-json" in c_list:
            out_p = Path(c_list[c_list.index("--output") + 1])
            st_p = Path(c_list[c_list.index("--stats-json") + 1])
            ctg = out_p.name.split(".shard_", 1)[1].split(".vcf.gz", 1)[0]
            with ff_lock:
                active_in_flight += 1
                started_contigs.append(ctg)
            try:
                if ctg in ("chr1", "chr2", "chr3"):
                    first_wave_bar.wait()
                if ctg == "chr2":
                    return subprocess.CompletedProcess(
                        c_list,
                        2,
                        stdout="",
                        stderr="simulated fatal CRAM decode failure on chr2\n",
                    )
                _time.sleep(0.12)
                _write_real_golden_vcf_gz(out_p, max_records=1, chrom_override="chr1")
                st_p.parent.mkdir(parents=True, exist_ok=True)
                st_p.write_text('{"cpu_seconds": 0.5, "exceptions_caught": 0}\n', encoding="utf-8")
                return subprocess.CompletedProcess(c_list, 0, stdout="", stderr="")
            finally:
                with ff_lock:
                    active_in_flight -= 1
        return orig_subproc_run(c_list, *args, **kwargs)

    monkeypatch.setattr(orch.subprocess, "run", fail_fast_subproc)
    with pytest.raises(
        RuntimeError,
        match=r"Arm_B1.*shard=chr2.*failed with exit code 2.*simulated fatal CRAM decode failure on chr2",
    ):
        run_pod_compute_and_harvest_live(
            plan_fail,
            ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "fail_fast_ledger.jsonl"),
            dry_run=False,
            arm_runner=None,
            eval_subprocess_runner=orig_subproc_run,
            compute_only=True,
            plane1_max_parallel_shards=3,
        )
    # In-flight sibling futures MUST already be drained (active_in_flight == 0) and queued tail cancelled!
    assert active_in_flight == 0
    assert len(started_contigs) < 9, f"Expected queued futures to be cancelled, but started {started_contigs}"

    # 2. Concurrent OOM + TimeoutExpired receipt preservation + All-shards-timeout fail-closed check
    shutil.rmtree(base_p3.calls_dir, ignore_errors=True)
    shutil.rmtree(base_p3.stats_dir, ignore_errors=True)

    def _mk_3shard_arm(arm_name: str):
        shards_3 = tuple(
            _dc.replace(
                sh,
                arm_id=arm_name,
                argv=[tok.replace(".Arm_B1.", f".{arm_name}.") for tok in sh.argv],
                out_path=Path(str(sh.out_path).replace(".Arm_B1.", f".{arm_name}.")),
                stats_json_path=Path(str(sh.stats_json_path).replace(".Arm_B1.", f".{arm_name}.")),
            )
            for sh in (b1_24.contig_shards[0], b1_24.contig_shards[20], b1_24.contig_shards[21])
        )
        return _dc.replace(
            b1_24,
            arm_id=arm_name,
            argv=[tok.replace(".Arm_B1.", f".{arm_name}.") for tok in b1_24.argv],
            out_path=Path(str(b1_24.out_path).replace(".Arm_B1.", f".{arm_name}.")),
            stats_json_path=Path(str(b1_24.stats_json_path).replace(".Arm_B1.", f".{arm_name}.")),
            contig_shards=shards_3,
        )

    arm_mixed = _mk_3shard_arm("UC-12_mixed_to_oom")
    arm_all_oom = _mk_3shard_arm("UC-12_all_oom_par")
    plan_receipts = _dc.replace(
        base_p3,
        arm_invocations=(arm_mixed, arm_all_oom),
        evaluation_units=(),
    )

    def mixed_oom_timeout_subproc(cmd, *args, **kwargs):
        c_list = [str(x) for x in cmd]
        if "--stats-json" in c_list:
            out_p = Path(c_list[c_list.index("--output") + 1])
            st_p = Path(c_list[c_list.index("--stats-json") + 1])
            if "UC-12_mixed_to_oom.shard_chr1." in out_p.name:
                # Delay slightly so chr21/chr22 finish BEFORE chr1 to verify deterministic receipt ordering!
                _time.sleep(0.05)
                raise subprocess.TimeoutExpired(c_list, timeout=float(kwargs.get("timeout") or 14400.0))
            if "UC-12_mixed_to_oom.shard_chr21." in out_p.name:
                return subprocess.CompletedProcess(c_list, -9, stdout="", stderr="Killed\n")
            if "UC-12_all_oom_par." in out_p.name:
                return subprocess.CompletedProcess(c_list, 137, stdout="", stderr="Killed\n")
            _write_real_golden_vcf_gz(out_p, max_records=2, chrom_override="chr1")
            st_p.parent.mkdir(parents=True, exist_ok=True)
            st_p.write_text('{"cpu_seconds": 1.0, "wall_seconds": 0.25, "exceptions_caught": 0}\n', encoding="utf-8")
            return subprocess.CompletedProcess(c_list, 0, stdout="", stderr="")
        return orig_subproc_run(c_list, *args, **kwargs)

    monkeypatch.setattr(orch.subprocess, "run", mixed_oom_timeout_subproc)
    res_rec = run_pod_compute_and_harvest_live(
        plan_receipts,
        ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "mixed_rec_ledger.jsonl"),
        dry_run=False,
        arm_runner=None,
        eval_subprocess_runner=orig_subproc_run,
        compute_only=True,
        plane1_max_parallel_shards=4,
    )
    assert res_rec["completed_recorded"] is True
    assert arm_mixed.out_path.is_file()
    mixed_stats = json.loads(arm_mixed.stats_json_path.read_text(encoding="utf-8"))
    assert mixed_stats["timed_out_shards"] == ["chr1"]
    assert mixed_stats["oom_killed_shards"] == ["chr21"]

    all_oom_stats = json.loads(arm_all_oom.stats_json_path.read_text(encoding="utf-8"))
    assert all_oom_stats["oom_killed"] is True
    assert all_oom_stats["oom_killed_shards"] == ["chr1", "chr21", "chr22"]

    assert json.loads(arm_mixed.contig_shards[1].stats_json_path.read_text(encoding="utf-8"))["exit_code"] == -9
    summary_rec = json.loads(orch._resolve_plane1_summary_path(plan_receipts).read_text(encoding="utf-8"))
    assert [(r["arm_id"], r["contig"]) for r in summary_rec["timed_out_shards"]] == [
        ("UC-12_mixed_to_oom", "chr1"),
    ]
    assert [(r["arm_id"], r["contig"], r["exit_code"]) for r in summary_rec["oom_killed_shards"]] == [
        ("UC-12_mixed_to_oom", "chr21", 137),
        ("UC-12_all_oom_par", "chr1", 137),
        ("UC-12_all_oom_par", "chr21", 137),
        ("UC-12_all_oom_par", "chr22", 137),
    ]

    # All-shards-timeout under concurrency still fails closed with RuntimeError
    arm_all_to = _mk_3shard_arm("UC-12_all_timeout_par")
    plan_all_to = _dc.replace(base_p3, arm_invocations=(arm_all_to,), evaluation_units=())

    def all_timeout_subproc(cmd, *args, **kwargs):
        c_list = [str(x) for x in cmd]
        if "--stats-json" in c_list:
            raise subprocess.TimeoutExpired(c_list, timeout=float(kwargs.get("timeout") or 14400.0))
        return orig_subproc_run(c_list, *args, **kwargs)

    monkeypatch.setattr(orch.subprocess, "run", all_timeout_subproc)
    with pytest.raises(RuntimeError, match=r"UC-12_all_timeout_par.*timed out on ALL 3 shards"):
        run_pod_compute_and_harvest_live(
            plan_all_to,
            ledger=CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "all_to_ledger.jsonl"),
            dry_run=False,
            arm_runner=None,
            eval_subprocess_runner=orig_subproc_run,
            compute_only=True,
            plane1_max_parallel_shards=3,
        )


def test_compute_pod_datasets_filter_and_force_rerun_isolates_selected_dataset(
    oci_tmp_dir: Path,
) -> None:
    """Scoped `--datasets` + `--force-rerun` cleans only selected dataset and never overwrites full-pod summary or ledger."""
    from lib.oci_colocated_orchestrator import _resolve_plane1_summary_path

    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    p3_mf = oci_tmp_dir / "p3_scoped_rerun.json"
    p3_obj = _write_verbatim_manifest_slice(p3_mf, {"P3_C12D2_NA12878_1000G_cram"})
    for it in p3_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    plan_full = build_colocated_pod_execution_plan(
        "P3",
        manifest_path=p3_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        vardictrust_bin=Path("/bin/true"),
        include_unseen_soc=False,
    )
    assert len(plan_full.arm_invocations) >= 1
    target_ds = plan_full.arm_invocations[0].dataset_id
    other_invs = [inv for inv in plan_full.arm_invocations if inv.dataset_id != target_ds]

    # Mark P3 completed and plant sentinel summary + untouched sibling file
    ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "scoped_ledger.jsonl")
    ledger.record({"key": "pod:P3:completed", "pod_id": "P3", "phase": "COMPLETED", "status": "COMPLETED"})
    full_summary = plan_full.results_dir / "pod_P3_plane1_summary.json"
    full_summary.parent.mkdir(parents=True, exist_ok=True)
    full_summary.write_text('{"sentinel": "keep"}\n', encoding="utf-8")

    # Plant stale target output that force-rerun MUST unlink
    stale_inv = next(inv for inv in plan_full.arm_invocations if inv.dataset_id == target_ds)
    stale_inv.out_path.parent.mkdir(parents=True, exist_ok=True)
    stale_inv.out_path.write_text("stale\n", encoding="utf-8")
    stale_inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
    stale_inv.stats_json_path.write_text("{}\n", encoding="utf-8")

    sibling_sentinel = None
    if other_invs:
        sib = other_invs[0]
        sib.out_path.parent.mkdir(parents=True, exist_ok=True)
        sib.out_path.write_text("sibling_keep\n", encoding="utf-8")
        sibling_sentinel = sib.out_path

    plan_scoped = build_colocated_pod_execution_plan(
        "P3",
        manifest_path=p3_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        vardictrust_bin=Path("/bin/true"),
        include_unseen_soc=False,
        datasets_filter=target_ds,
        force_rerun=True,
    )
    assert plan_scoped.datasets_filter == (target_ds,)
    assert plan_scoped.force_rerun is True
    assert all(inv.dataset_id == target_ds for inv in plan_scoped.arm_invocations)
    assert _resolve_plane1_summary_path(plan_scoped) != full_summary

    ran_invs: list[str] = []

    def _fake_runner(inv):
        ran_invs.append(inv.dataset_id)
        inv.out_path.parent.mkdir(parents=True, exist_ok=True)
        _write_real_golden_vcf_gz(inv.out_path, max_records=1, chrom_override="chr1")
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text('{"exceptions_caught": 0}\n', encoding="utf-8")
        return 0

    run_pod_compute_and_harvest_live(
        plan_scoped,
        ledger=ledger,
        dry_run=False,
        arm_runner=_fake_runner,
        compute_only=True,
    )
    assert ran_invs and all(ds == target_ds for ds in ran_invs)
    assert full_summary.read_text(encoding="utf-8") == '{"sentinel": "keep"}\n'
    if sibling_sentinel is not None:
        assert sibling_sentinel.read_text(encoding="utf-8") == "sibling_keep\n"


def test_run_pod_compute_ignores_permission_error_on_extra_bin_dirs(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    ref_dst = oci_tmp_dir / "prestage" / "static" / "ref" / "GRCh38.d1.vd1.fa"
    ref_dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HG19_TEST_FA, ref_dst)
    shutil.copy2(Path(f"{HG19_TEST_FA}.fai"), Path(f"{ref_dst}.fai"))

    p3_mf = oci_tmp_dir / "p3_perm_err.json"
    p3_obj = _write_verbatim_manifest_slice(p3_mf, {"P3_C12D2_NA12878_1000G_cram"})
    for it in p3_obj["items"]:
        _write_real_colo829_cram31_slice(oci_tmp_dir / "prestage" / str(it["dest"]), ref_fa=ref_dst)

    ledger = CheckpointLedger(oci_tmp_dir / "runs" / "v1.3.x-baseline" / "perm_err_ledger.jsonl")
    plan = build_colocated_pod_execution_plan(
        "P3",
        manifest_path=p3_mf,
        cache_dir=oci_tmp_dir,
        engine_tag="v1.3.x-baseline",
        vardictrust_bin=Path("/bin/true"),
        include_unseen_soc=False,
    )
    orig_is_dir = Path.is_dir

    def _guarded_is_dir(self: Path) -> bool:
        if str(self) == "/home/palak/miniconda3/envs/g4-tools/bin":
            raise PermissionError(13, "Permission denied", str(self))
        return orig_is_dir(self)

    monkeypatch.setattr(Path, "is_dir", _guarded_is_dir)

    def _fake_runner(inv) -> int:
        inv.out_path.parent.mkdir(parents=True, exist_ok=True)
        _write_real_golden_vcf_gz(inv.out_path, max_records=1, chrom_override="chr1")
        inv.stats_json_path.parent.mkdir(parents=True, exist_ok=True)
        inv.stats_json_path.write_text('{"exceptions_caught": 0}\n', encoding="utf-8")
        return 0

    res = run_pod_compute_and_harvest_live(
        plan,
        ledger=ledger,
        dry_run=False,
        arm_runner=_fake_runner,
        compute_only=True,
    )
    assert res["pod_id"] == "P3"






