# Real-data provenance: config/plane0_pods_manifest.json (4 reference FASTAs, 350 P0 Tier-0 static truths,
# P0 INPLACE_SYMLINK scratch/g4 truths/BEDs, P3_C08D4_HG002_2x250_bam, P2_C14D4_PRJEB44073_ERR5644726,
# P4_C01D3_HG004_Illumina_2x250, P6_C03D3_COLO829T_ERR2752450, P6_C03D3_COLO829R_ERR2752449,
# P6_C08D2_COLO829_75pct_ERR4093259, P7_C03D4_Hs578_Tumor_Illumina, P7_C03D4_Hs578_Normal_Illumina)
# and config/claims_72_matrix.tsv (72 primary + 14 companion study cohorts).
from __future__ import annotations

import json
from pathlib import Path
import shutil
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR, DEFAULT_MANIFEST
import lib.cohort_stager as cohort_stager
from lib.cohort_stager import (
    VALID_DRIVE_ARCHIVE_MODES,
    evict_pod,
    is_pod_completed_and_harvested,
    materialize_pod,
    record_pod_completed,
    record_pod_harvested,
)
from lib.golden_fixture_harvester import HarvestManifest
from lib.oci_colocated_orchestrator import (
    PILOT_PODS,
    RETENTION_AFFINITY_CHAINS,
    UNSEEN_SOC_CALLERS,
    UNSEEN_SOC_PODS,
    UNSEEN_SOC_TARGETS,
    assert_pilot_gate_g_locked,
    build_colocated_pod_execution_plan,
    build_global_plane2a_plan,
    evaluate_unseen_soc_chr22_canary,
    handoff_completed_worker_to_drain,
    plan_oci_pod_waves,
    plan_p0_and_scratch_g4_bootstrap,
    run_pod_compute_and_harvest_live,
    select_oci_shape_and_ad,
)
from lib.oci_control_plane import OciCliRunner, OciSpendLedger, PHOENIX_ADS
from lib.resource_governor import CheckpointLedger
from lib.run_claim_shard import precompute_claim_shard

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
        assert len(soc_plan.unseen_soc_invocations) >= 2, soc_pod
        assert "plane2a_claim_shards" not in soc_plan.stages
        assert soc_plan.goldens_out_dir == oci_tmp_dir / "goldens" / soc_pod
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
    # Real-data provenance: config/plane0_pods_manifest.json (P4_C01D3_HG004_Illumina_2x250)
    import lib.oci_colocated_orchestrator as orch

    sliced_mf = oci_tmp_dir / "p4a_manifest.json"
    _write_verbatim_manifest_slice(sliced_mf, {"P4_C01D3_HG004_Illumina_2x250"})
    cram_p = oci_tmp_dir / "prestage" / "pods" / "P4" / "C01-D3_HG004_Illumina_2x250.cram"
    cram_p.parent.mkdir(parents=True, exist_ok=True)
    cram_p.write_bytes(b"CRAM")
    Path(f"{cram_p}.crai").write_bytes(b"CRAI")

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
            closure_stats={},
            all_gates_passed=True,
            marked_harvested=True,
            created_utc="2026-12-17T00:00:00Z",
        )

    def fake_arm_runner(inv) -> int:
        inv.out_path.parent.mkdir(parents=True, exist_ok=True)
        inv.out_path.write_bytes(b"VCF")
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
        cram_p.parent.mkdir(parents=True, exist_ok=True)
        cram_p.write_bytes(b"CRAM_RESTORED")
        Path(f"{cram_p}.crai").write_bytes(b"CRAI_RESTORED")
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
    assert "--num_shards=6" in ds_inv.argv
    assert cs_inv.argv[cs_inv.argv.index("--threads") + 1] == "6"

