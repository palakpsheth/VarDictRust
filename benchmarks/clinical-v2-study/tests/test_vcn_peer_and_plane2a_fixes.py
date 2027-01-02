#!/usr/bin/env python3
"""
Tests for second-pass inflight study fixes:
  1. Intra-VCN read-only forced-command streamer (`scripts/vcn_prestage_ro_cat.py`).
  2. Multi-tier retained-item restorer (`lib/vcn_prestage_peer.py`).
  3. `w18_arma_c08d4` Tier-0 Drive-drain deadlock prevention + `drain_a1` volume probe
     + rendered script flags in `lib/oci_phase1_runner.py`.
  4. Cross-pod retained-item recovery in `lib/oci_colocated_orchestrator.py`.
  5. Global Plane 2A `_ARM_ID_RE` (`SubArm_*`, `UC-*`, hyphenated `Arm_SoC_*`) and
     `study_root/prestage/static/ref/` FASTA resolution in `lib/run_claim_shard.py`.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
from typing import Any
import uuid

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from lib._conveyor import DEFAULT_CACHE_DIR
from lib.cohort_stager import record_pod_completed, record_pod_harvested
from lib.drive_archive import RollingUploadLedger
from lib.oci_always_free_drain import CoordinatedUploadLedger
from lib.oci_colocated_orchestrator import (
    ALL_COMPUTE_PODS,
    _resolve_plane1_summary_path,
    build_colocated_pod_execution_plan,
    evaluate_unseen_soc_chr22_canary,
    run_pod_compute_and_harvest_live,
)
from lib.oci_control_plane import (
    OciCliRunner,
    OciInfraManifest,
    OciSpendLedger,
    PHOENIX_ADS,
    compute_block_volume_cost_usd,
    compute_vm_hourly_usd,
)
from lib.oci_phase1_runner import (
    PHASE1_WORKER_BOOT_GB,
    UNSEEN_SOC_CANARY_CUTOFF_USD,
    WAVE1_CORE_WORKER_SPECS,
    WAVE1_WORKER_SPECS,
    _is_selective_arm_a_satisfied_locally,
    _is_worker_dependency_satisfied,
    _probe_retained_items_ready_on_drive,
    _render_chain_worker_script,
    launch_preemptible_phase1_worker,
    load_phase1_state,
    save_phase1_state,
    supervise_phase1_once,
    union_merge_upload_ledgers,
)
from lib.resource_governor import CheckpointLedger
from lib.run_claim_shard import (
    _infer_dataset_and_arm,
    _resolve_locus_bam_and_ref,
    precompute_claim_shard,
)
from lib.soc_local_wrappers import _materialize_modkit_bed3, run_modkit_pileup_pipeline
from lib.vcn_prestage_peer import (
    build_vcn_ro_authorized_keys_entry,
    restore_retained_items_multi_tier,
)

STUDY_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"
RO_CAT_SCRIPT = STUDY_DIR / "scripts" / "vcn_prestage_ro_cat.py"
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
STRONGLOH_T_BAM = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
    / "TumorA.StrongLOH.chr21.bam"
)
FA_HG1K = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg1k.fa"
HG19_FASTA = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"
GOLDEN_SIMPLE_VCF = REPO_ROOT / "golden" / "vardict.simple.vcf"
SAMTOOLS_BIN = str(Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "samtools")
BGZIP_BIN = str(Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "bgzip")
TABIX_BIN = str(Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "tabix")


@pytest.fixture
def media_tmp() -> Path:
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_vcn_p2a_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def test_vcn_prestage_ro_cat_security_and_oci_volumes_streaming(media_tmp: Path) -> None:
    prestage_a = media_tmp / "cache" / "prestage"
    vol_prestage = media_tmp / "oci_volumes" / "w06_p8a" / "prestage"
    (prestage_a / "static" / "truth").mkdir(parents=True, exist_ok=True)
    (vol_prestage / "a1_cram").mkdir(parents=True, exist_ok=True)

    truth_bytes = b"chr1\t100\t200\tdemo_target\n"
    (prestage_a / "static" / "truth" / "demo.bed").write_bytes(truth_bytes)
    cram_bytes = b"CRAM_FAKE_BINARY_PAYLOAD_" + bytes(range(64))
    (vol_prestage / "a1_cram" / "C03-D1_demo.cram").write_bytes(cram_bytes)
    (prestage_a / "a1_cram").mkdir(parents=True, exist_ok=True)
    (prestage_a / "a1_cram" / "partial.cram.part").write_bytes(b"incomplete")
    secret_p = media_tmp / "secret.conf"
    secret_p.write_text("SECRET_TOKEN=do_not_leak\n", encoding="utf-8")
    (prestage_a / "static" / "truth" / "leak.txt").symlink_to(secret_p)

    env = dict(os.environ)
    env["STUDY_VCN_PRESTAGE_ROOTS"] = f"{prestage_a}{os.pathsep}{vol_prestage}"

    # 1. Valid read from primary prestage & attached oci_volumes prestage
    res_truth = subprocess.run(
        [sys.executable, str(RO_CAT_SCRIPT)],
        env={**env, "SSH_ORIGINAL_COMMAND": "static/truth/demo.bed"},
        capture_output=True,
        check=False,
    )
    assert res_truth.returncode == 0
    assert res_truth.stdout == truth_bytes

    res_vol = subprocess.run(
        [sys.executable, str(RO_CAT_SCRIPT)],
        env={**env, "SSH_ORIGINAL_COMMAND": "a1_cram/C03-D1_demo.cram"},
        capture_output=True,
        check=False,
    )
    assert res_vol.returncode == 0
    assert res_vol.stdout == cram_bytes

    # 2. Reject traversal, absolute paths, .part files, symlinks, missing files
    bad_cmds = [
        "../secret.conf",
        "static/truth/../../secret.conf",
        "/etc/passwd",
        "a1_cram/partial.cram.part",
        "static/truth/leak.txt",
        "a1_cram/does_not_exist.cram",
        "static/truth/demo.bed; rm -rf /",
    ]
    for cmd in bad_cmds:
        r = subprocess.run(
            [sys.executable, str(RO_CAT_SCRIPT)],
            env={**env, "SSH_ORIGINAL_COMMAND": cmd},
            capture_output=True,
            check=False,
        )
        assert r.returncode != 0, f"Expected non-zero rc for bad command {cmd!r}"
        assert b"SECRET_TOKEN" not in r.stdout

    # Verify authorized_keys builder locks IP range & forced command
    auth_entry = build_vcn_ro_authorized_keys_entry("ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAITest vardictrust-vcn-ro")
    assert auth_entry.startswith('from="10.42.0.0/16",no-port-forwarding,')
    assert "vcn_prestage_ro_cat.py" in auth_entry


def test_restore_retained_items_multi_tier_vcn_drive_quickcheck_and_tier0_conveyor(media_tmp: Path) -> None:
    cache_dir = media_tmp / "cache"
    prestage = cache_dir / "prestage"
    prestage.mkdir(parents=True, exist_ok=True)
    rclone_dir = cache_dir / "xdg_config" / "rclone"
    rclone_dir.mkdir(parents=True, exist_ok=True)

    vcn_key = rclone_dir / "vcn_ro_ed25519"
    vcn_key.write_text("dummy-ro-key\n", encoding="utf-8")
    vcn_key.chmod(0o400)
    peers_json = rclone_dir / "vcn_peers.json"
    peers_json.write_text(
        json.dumps({"head_private_ip": "10.42.1.60", "peer_private_ips": ["10.42.1.60", "10.42.1.79"]}),
        encoding="utf-8",
    )
    rclone_conf = rclone_dir / "rclone.conf"
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    # Local scoped manifest with 3 retained items exercising Tier A/B/C + samtools quickcheck
    mf_path = cache_dir / "config" / "manifest_oci.json"
    mf_path.parent.mkdir(parents=True, exist_ok=True)
    mf = {
        "schema_version": 2,
        "references": {},
        "items": [
            {
                "id": "ITEM_VCN",
                "pod_id": "P8a",
                "transform_recipe": "PER_CONTIG_HTTPS_CRAM",
                "dest": "a1_cram/item_vcn.bam",
                "urls": [],
            },
            {
                "id": "ITEM_DRIVE_FALLBACK",
                "pod_id": "P6a",
                "transform_recipe": "PER_CONTIG_HTTPS_CRAM",
                "dest": "a1_cram/item_drive.bam",
                "urls": [],
            },
            {
                "id": "ITEM_TIER0_CONVEYOR",
                "pod_id": "P3",
                "transform_recipe": "STATIC_DOWNLOAD",
                "dest": "a1_cram/item_t0.bed",
                "urls": ["https://example.invalid/item_t0.bed"],
            },
        ],
    }
    mf_path.write_text(json.dumps(mf, indent=2), encoding="utf-8")

    valid_bam_bytes = COLO829_S3_BAM.read_bytes()
    valid_bai_bytes = b"BAI\x01demoindex"
    real_samtools = str(Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "samtools")
    calls: list[list[str]] = []

    def _fake_runner(cmd: list[str], **kwargs: Any) -> subprocess.CompletedProcess[Any]:
        cmd_s = [str(c) for c in cmd]
        calls.append(cmd_s)
        prog = Path(cmd_s[0]).name
        if prog == "ssh":
            peer = cmd_s[-2]
            rel = cmd_s[-1]
            out_fh = kwargs["stdout"]
            if rel == "a1_cram/item_vcn.bam":
                out_fh.write(valid_bam_bytes)
                return subprocess.CompletedProcess(cmd_s, 0, b"", b"")
            if rel == "a1_cram/item_vcn.bam.bai":
                out_fh.write(valid_bai_bytes)
                return subprocess.CompletedProcess(cmd_s, 0, b"", b"")
            if rel == "a1_cram/item_drive.bam":
                # Simulate corrupt partial stream from peer on Tier A -> quickcheck must reject!
                if peer == "ubuntu@10.42.1.60":
                    out_fh.write(b"NOT_A_VALID_BAM_HEADER")
                    return subprocess.CompletedProcess(cmd_s, 0, b"", b"")
                return subprocess.CompletedProcess(cmd_s, 2, b"", b"not found")
            if rel == "a1_cram/item_drive.bam.bai":
                return subprocess.CompletedProcess(cmd_s, 2, b"", b"not found")
            return subprocess.CompletedProcess(cmd_s, 2, b"", b"not found")

        if prog == "samtools":
            # Delegate to real samtools quickcheck!
            return subprocess.run([real_samtools, *cmd_s[1:]], capture_output=True, text=True, check=False)

        if prog == "rclone":
            # Tier B supplies valid real BAM + BAI after Tier A corruption/miss
            remote_src = cmd_s[-2]
            dst_part = Path(cmd_s[-1])
            if remote_src.endswith("item_drive.bam"):
                dst_part.write_bytes(valid_bam_bytes)
                return subprocess.CompletedProcess(cmd_s, 0, "", "")
            if remote_src.endswith("item_drive.bam.bai"):
                dst_part.write_bytes(valid_bai_bytes)
                return subprocess.CompletedProcess(cmd_s, 0, "", "")
            return subprocess.CompletedProcess(cmd_s, 1, "", "object not found")

        if len(cmd_s) >= 3 and "plane0_conveyor.py" in cmd_s[1]:
            (prestage / "a1_cram" / "item_t0.bed").write_text("chr1\t1\t10\n", encoding="utf-8")
            return subprocess.CompletedProcess(cmd_s, 0, "OK", "")

        return subprocess.CompletedProcess(cmd_s, 1, "", "unexpected cmd")

    rep = restore_retained_items_multi_tier(
        ["ITEM_VCN", "ITEM_DRIVE_FALLBACK", "ITEM_TIER0_CONVEYOR"],
        manifest_path=mf_path,
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        vcn_ro_key_path=vcn_key,
        vcn_peers_json_path=peers_json,
        runner=_fake_runner,
    )
    assert rep["ok"] is True
    assert "a1_cram/item_vcn.bam" in rep["restored_vcn"]
    assert "a1_cram/item_vcn.bam.bai" in rep["restored_vcn"]
    assert "a1_cram/item_drive.bam" in rep["restored_drive"]
    assert "a1_cram/item_drive.bam.bai" in rep["restored_drive"]
    assert "a1_cram/item_t0.bed" in rep["materialized_conveyor"]
    assert rep["still_missing"] == []
    assert (prestage / "a1_cram" / "item_drive.bam").read_bytes() == valid_bam_bytes


def test_w18_tier0_drive_probe_and_drain_a1_fallback_and_worker_script(
    media_tmp: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    mf_raw = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    by_id = {str(it.get("id") or ""): it for it in (mf_raw.get("items") or []) if it.get("id")}
    conf_p = media_tmp / "rclone.conf"
    conf_p.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    key_p = media_tmp / "oci_vm_ed25519"
    key_p.write_text("dummy\n", encoding="utf-8")

    # 1. Tier-0 items on w18_arma_c08d4 pass immediately without calling rclone lsjson
    lsjson_calls: list[str] = []

    def _never_lsjson(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        lsjson_calls.append(" ".join(cmd))
        return subprocess.CompletedProcess(cmd, 1, "", "should not probe Drive for Tier-0")

    state_t0: dict[str, Any] = {}
    assert (
        _probe_retained_items_ready_on_drive(
            ("P3_C08D4_HG002_2x250_bam", "P3_C08D4_HG002_2x250_bai"),
            manifest_items_by_id=by_id,
            rclone_conf=conf_p,
            remote="vardictrust_gdrive",
            remote_prefix="clinical-v2-study",
            state=state_t0,
            now_epoch=100.0,
            subprocess_runner=_never_lsjson,
        )
        is True
    )
    assert lsjson_calls == []
    assert "P3_C08D4_HG002_2x250_bam" in state_t0["drive_verified_item_ids"]

    # 2. Tier-2 item blocked on Drive falls back to drain_a1 mounted volume check (when subprocess_runner is subprocess.run)
    import lib.oci_phase1_runner as p1r

    with monkeypatch.context() as mp:
        mp.setattr(p1r, "probe_items_on_head_volumes", lambda _hip, _kp, rels: True)
        mp.setattr(
            p1r.subprocess,
            "run",
            lambda cmd, **_kw: subprocess.CompletedProcess(cmd, 1, "", "429"),
        )
        state_t2: dict[str, Any] = {}
        assert (
            _probe_retained_items_ready_on_drive(
                ("P8_C03D1_HG008_BCM_ILMN_T_195x",),
                manifest_items_by_id=by_id,
                rclone_conf=conf_p,
                remote="vardictrust_gdrive",
                remote_prefix="clinical-v2-study",
                state=state_t2,
                now_epoch=200.0,
                head_public_ip="144.24.2.245",
                ssh_key_path=key_p,
                subprocess_runner=p1r.subprocess.run,
            )
            is True
        )
        # drain_a1-only readiness must NOT poison permanent drive_verified_item_ids
        assert "P8_C03D1_HG008_BCM_ILMN_T_195x" not in state_t2.get("drive_verified_item_ids", [])

    # 3. Rendered scripts use multi-tier restorer & fast fail rclone retries
    spec_map = {s.worker_id: s for s in WAVE1_WORKER_SPECS}
    for wid in ("w07_p8b", "w12_soc_colo829_ilmn", "w18_arma_c08d4"):
        sh = _render_chain_worker_script(spec_map[wid], "vardictrust_gdrive", "clinical-v2-study")
        assert "restore_retained_items_multi_tier" in sh
        syn = subprocess.run(["bash", "-n"], input=sh, text=True, capture_output=True, check=False)
        assert syn.returncode == 0, f"bash -n failed for {wid}: {syn.stderr}"
    sh_p8a = _render_chain_worker_script(spec_map["w06_p8a"], "vardictrust_gdrive", "clinical-v2-study")
    assert '"--retries", "1", "--low-level-retries", "2"' in sh_p8a


def test_p2_plan_populates_cross_pod_retained_items_and_run_recovers(
    media_tmp: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cache_dir = media_tmp / "cache"
    prestage = cache_dir / "prestage"
    (cache_dir / "cargo-target" / "release").mkdir(parents=True, exist_ok=True)
    fake_bin = cache_dir / "cargo-target" / "release" / "vardictrust"
    fake_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    fake_bin.chmod(0o755)
    (cache_dir / "logs").mkdir(parents=True, exist_ok=True)

    mf_raw = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    scoped_mf_path = media_tmp / "manifest_cross_pod.json"
    scoped_mf_path.write_text(
        json.dumps(
            {
                "schema_version": 2,
                "references": mf_raw.get("references") or {},
                "items": [
                    {
                        "id": "P1_C14D4_RET_NORMAL",
                        "pod_id": "P1",
                        "retain_until_pod": "P2",
                        "dataset_id": "C14-D4",
                        "transform_recipe": "PER_CONTIG_HTTPS_CRAM",
                        "dest": "a1_cram/C14D4_N.cram",
                        "ref_fasta_id": "GRCh38.d1.vd1",
                        "urls": [],
                    },
                    {
                        "id": "P2_C14D4_TUMOR",
                        "pod_id": "P2",
                        "retain_until_pod": "P2",
                        "dataset_id": "C14-D4",
                        "transform_recipe": "PER_CONTIG_HTTPS_CRAM",
                        "dest": "a1_cram/C14D4_T.cram",
                        "ref_fasta_id": "GRCh38.d1.vd1",
                        "urls": [],
                    },
                ],
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    plan = build_colocated_pod_execution_plan(
        "P2",
        manifest_path=scoped_mf_path,
        cache_dir=cache_dir,
        vardictrust_bin=fake_bin,
        available_presets=("illumina", "hifi", "ont"),
        include_unseen_soc=False,
    )
    assert "P1_C14D4_RET_NORMAL" in plan.required_retained_item_ids

    # Stage all P2 pod items as non-empty placeholders so materialize_pod skips, leaving ONLY retained P1 item missing
    for it in plan.pod_items:
        dest = str(it.get("dest") or "").lstrip("/")
        if dest:
            p = prestage / dest
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b"placeholder")
            if dest.endswith(".cram"):
                Path(f"{p}.crai").write_bytes(b"crai")
            elif dest.endswith(".bam"):
                Path(f"{p}.bai").write_bytes(b"bai")

    import lib.oci_colocated_orchestrator as orch

    restored_calls: list[list[str]] = []

    def _fake_restore(item_ids: Any, **_kw: Any) -> dict[str, Any]:
        restored_calls.append(list(item_ids))
        return {"ok": True, "still_missing": []}

    monkeypatch.setattr(orch, "restore_retained_items_multi_tier", _fake_restore)
    monkeypatch.setattr(orch, "introspect_engine", lambda *a, **kw: type("Caps", (), {"to_json": lambda s: "{}"})())

    # Stop right after retained check before calling all of P2 arms by triggering a SentinelError inside arm execution
    class _StopAfterRestore(RuntimeError):
        pass

    small_plan = orch.ColocatedPodExecutionPlan(
        **{
            **plan.__dict__,
            "evaluation_units": (),
            "arm_invocations": plan.arm_invocations[:1],
        }
    )

    monkeypatch.setattr(
        orch.subprocess,
        "run",
        lambda *_a, **_kw: (_ for _ in ()).throw(_StopAfterRestore("stop")),
    )
    with pytest.raises(_StopAfterRestore):
        run_pod_compute_and_harvest_live(
            small_plan,
            ledger=CheckpointLedger(cache_dir / "runs" / plan.engine_tag / "checkpoint_ledger.jsonl"),
            lock_held=True,
        )

    assert len(restored_calls) == 1
    assert restored_calls[0] == ["P1_C14D4_RET_NORMAL"]


def test_run_claim_shard_subarm_uc_regex_and_static_ref_pileup(media_tmp: Path) -> None:
    # 1. Verify _ARM_ID_RE captures SubArm_*, UC-*, and hyphenated Arm_SoC_* cleanly
    assert _infer_dataset_and_arm("C15", Path("/tmp/results/C15/C15-D1.item1.SubArm_methylation.summary.tsv")) == (
        "C15-D1",
        "SubArm_methylation",
    )
    assert _infer_dataset_and_arm("C03", Path("/tmp/results/C03/C03-D1.item1.UC-11_2C_somatic_pon.summary.tsv")) == (
        "C03-D1",
        "UC-11_2C_somatic_pon",
    )
    assert _infer_dataset_and_arm("C16", Path("/tmp/results/C16/C16-D2.item1.Arm_SoC_ont-modkit.summary.tsv")) == (
        "C16-D2",
        "Arm_SoC_ont-modkit",
    )

    # 2. Verify _resolve_locus_bam_and_ref & precompute_claim_shard find FASTA under study_root/prestage/static/ref/
    cache_dir = media_tmp / "cache"
    ref_dir = cache_dir / "prestage" / "static" / "ref"
    ref_dir.mkdir(parents=True, exist_ok=True)
    results_dir = cache_dir / "runs" / "test" / "results"
    c03_dir = results_dir / "C03"
    c03_dir.mkdir(parents=True, exist_ok=True)

    ref_fa = ref_dir / "hs37d5.fa"
    shutil.copy2(FA_HG1K, ref_fa)
    shutil.copy2(Path(f"{FA_HG1K}.fai"), Path(f"{ref_fa}.fai"))

    bam_p = c03_dir / "C03-D1.item1.UC-11_2C_somatic_pon.forensics.minibam.bam"
    shutil.copy2(STRONGLOH_T_BAM, bam_p)
    bai_src = Path(f"{STRONGLOH_T_BAM}.bai")
    if bai_src.is_file():
        shutil.copy2(bai_src, Path(f"{bam_p}.bai"))
    else:
        samtools = str(Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "samtools")
        subprocess.check_call([samtools, "index", str(bam_p)])

    pq_p = c03_dir / "C03-D1.item1.UC-11_2C_somatic_pon.forensics.parquet"
    tbl = pa.table(
        {
            "dataset_id": ["C03-D1"],
            "item_id": ["item1"],
            "arm_id": ["UC-11_2C_somatic_pon"],
            "chrom": ["21"],
            "pos": [11004987],
            "ref": ["T"],
            "alt": ["C"],
            "locus_class": ["REG"],
            "vd": [3],
            "dp": [10],
            "af": [0.3],
            "is_reg": [True],
            "is_fn": [False],
            "is_imp": [False],
            "is_fp": [False],
        }
    )
    pq.write_table(tbl, pq_p)

    # Also write a summary TSV to confirm DuckDB aggregation keeps UC-11_2C_somatic_pon intact
    (c03_dir / "C03-D1.item1.UC-11_2C_somatic_pon.summary.tsv").write_text(
        "comparison\tvariant_type\tregion\ttruth_tp\ttruth_fn\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\n"
        "GT\tALL\tALL\t10\t1\t10\t2\t0.9091\t0.8333\t0.8696\n",
        encoding="utf-8",
    )

    got_bam, got_ref = _resolve_locus_bam_and_ref(
        {"dataset_id": "C03-D1", "item_id": "item1", "chrom": "21", "filename": str(pq_p)},
        c03_dir,
        study_root=cache_dir,
    )
    assert got_bam == bam_p
    assert got_ref == ref_fa

    digest_path = precompute_claim_shard("C03", results_dir, cache_dir, lock_held=True)
    digest_txt = digest_path.read_text(encoding="utf-8")
    assert "UC-11_2C_somatic_pon" in digest_txt
    assert "C03-D1.item1." not in digest_txt
    receipt = json.loads((cache_dir / "shards" / "C03_shard.json").read_text(encoding="utf-8"))
    assert len(receipt["rendered_pileups"]) == 1
    assert Path(receipt["rendered_pileups"][0]["png_path"]).stat().st_size > 0
    assert Path(receipt["rendered_pileups"][0]["svg_path"]).stat().st_size > 0


def _write_real_bgzf_vcf(dst_vcf_gz: Path, *, with_tbi: bool = True) -> Path:
    """Slice real golden/vardict.simple.vcf into a valid BGZF .vcf.gz (with optional .tbi)."""
    dst_vcf_gz.parent.mkdir(parents=True, exist_ok=True)
    plain = dst_vcf_gz.with_suffix(".tmp.vcf")
    lines: list[str] = []
    recs = 0
    for ln in GOLDEN_SIMPLE_VCF.read_text(encoding="utf-8").splitlines(keepends=True):
        if ln.startswith("#"):
            lines.append(ln)
            continue
        if recs >= 3:
            break
        cols = ln.split("\t")
        cols[0] = "chr1"
        lines.append("\t".join(cols))
        recs += 1
    plain.write_text("".join(lines), encoding="utf-8")
    with open(dst_vcf_gz, "wb") as out_fh:
        subprocess.check_call([BGZIP_BIN, "-c", str(plain)], stdout=out_fh)
    plain.unlink(missing_ok=True)
    if with_tbi:
        subprocess.check_call([TABIX_BIN, "-p", "vcf", "-f", str(dst_vcf_gz)])
    return dst_vcf_gz


def test_scoped_arms_summary_isolation_and_unseen_soc_preemption_resume(
    media_tmp: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cache_dir = media_tmp / "cache"
    prestage = cache_dir / "prestage"
    (cache_dir / "cargo-target" / "release").mkdir(parents=True, exist_ok=True)
    fake_bin = cache_dir / "cargo-target" / "release" / "vardictrust"
    fake_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    fake_bin.chmod(0o755)
    (cache_dir / "logs").mkdir(parents=True, exist_ok=True)

    # Real HG19 reference + SDF + real reheadered COLO829 CRAM pair matching P6a
    ref_dir = prestage / "static" / "ref"
    ref_dir.mkdir(parents=True, exist_ok=True)
    ref_fa = ref_dir / "GRCh38.d1.vd1.fa"
    shutil.copy2(HG19_FASTA, ref_fa)
    shutil.copy2(Path(f"{HG19_FASTA}.fai"), Path(f"{ref_fa}.fai"))
    (prestage / "static" / "ref" / "GRCh38.d1.vd1.fa.sdf").mkdir(parents=True, exist_ok=True)

    mf_full = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    colo_pair_ids = {"P6_C03D3_COLO829T_ERR2752450", "P6_C03D3_COLO829R_ERR2752449"}
    colo_items = [dict(it) for it in mf_full["items"] if str(it.get("id")) in colo_pair_ids]
    assert len(colo_items) == 2
    for it in colo_items:
        cram_p = prestage / str(it["dest"])
        cram_p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(COLO829_S3_BAM, cram_p)
        Path(f"{cram_p}.crai").write_bytes(b"placeholder_crai")
    scoped_mf_p = media_tmp / "manifest_p6a_colo.json"
    scoped_mf_p.write_text(
        json.dumps({"schema_version": 2, "references": mf_full["references"], "items": colo_items}, indent=2),
        encoding="utf-8",
    )

    plan_soc = build_colocated_pod_execution_plan(
        "P6a",
        manifest_path=scoped_mf_p,
        cache_dir=cache_dir,
        engine_tag="v1.3.x-baseline",
        vardictrust_bin=fake_bin,
        include_unseen_soc=True,
        arms_filter=("Arm_SoC",),
        unseen_soc_mode="auto-canary",
    )
    plan_arm_a = build_colocated_pod_execution_plan(
        "P6a",
        manifest_path=scoped_mf_p,
        cache_dir=cache_dir,
        engine_tag="v1.3.x-baseline",
        vardictrust_bin=fake_bin,
        include_unseen_soc=True,
        arms_filter=("Arm_A",),
    )
    assert plan_soc.arms_filter == ("Arm_SoC",)
    assert plan_arm_a.arms_filter == ("Arm_A",)

    full_pod_summary = plan_soc.results_dir / "pod_P6a_plane1_summary.json"
    full_pod_summary.parent.mkdir(parents=True, exist_ok=True)
    sentinel_payload = {"sentinel": "core_w04_p6_summary_must_stay_intact"}
    full_pod_summary.write_text(json.dumps(sentinel_payload), encoding="utf-8")

    scoped_soc_summary = _resolve_plane1_summary_path(plan_soc)
    scoped_arma_summary = _resolve_plane1_summary_path(plan_arm_a)
    assert scoped_soc_summary != full_pod_summary
    assert scoped_arma_summary != full_pod_summary
    assert scoped_soc_summary != scoped_arma_summary

    import lib.oci_colocated_orchestrator as orch

    orig_run = subprocess.run
    ran_soc_invocations: list[tuple[str, bool]] = []
    clairs_fail_once = {"armed": True}
    saw_clean_clairs_workdir: list[bool] = []

    def _fake_subproc_run(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        c_list = [str(x) for x in cmd]
        if c_list and c_list[0] == "docker":
            is_canary = "_canary_chr22" in " ".join(c_list)
            if "run_deepsomatic" in c_list:
                ran_soc_invocations.append(("DeepSomatic", is_canary))
                out_tok = next(tok for tok in c_list if tok.startswith("--output_vcf="))
                out_vcf = Path(out_tok.split("=", 1)[1])
                # Intentionally omit .tbi and .stats.json so _ensure_unseen_soc_index_and_stats must supply both!
                _write_real_bgzf_vcf(out_vcf, with_tbi=False)
                return subprocess.CompletedProcess(c_list, 0, "", "")
            if "/opt/bin/run_clairs" in c_list:
                ran_soc_invocations.append(("ClairS", is_canary))
                od = Path(c_list[c_list.index("--output_dir") + 1])
                saw_clean_clairs_workdir.append(not (od / "stale_preempted.part").exists())
                od.mkdir(parents=True, exist_ok=True)
                if not is_canary and clairs_fail_once["armed"]:
                    clairs_fail_once["armed"] = False
                    (od / "stale_preempted.part").write_text("partial", encoding="utf-8")
                    return subprocess.CompletedProcess(c_list, 143, "", "simulated preemption mid-ClairS")
                _write_real_bgzf_vcf(od / "output.vcf.gz", with_tbi=True)
                return subprocess.CompletedProcess(c_list, 0, "", "")
        return orig_run(c_list, **kw)

    monkeypatch.setattr(orch.subprocess, "run", _fake_subproc_run)
    monkeypatch.setattr(orch, "introspect_engine", lambda *a, **kw: type("Caps", (), {"to_json": lambda s: "{}"})())
    monkeypatch.setattr(
        orch,
        "_evaluate_and_extract_unit",
        lambda ev, **_kw: {"dataset_id": ev.dataset_id, "item_id": ev.item_id, "evaluated_arms": 2},
    )

    soc_ledger = CheckpointLedger(cache_dir / "runs" / "v1.3.x-baseline" / "soc_w12_ledger.jsonl")
    # Attempt 1: canary passes, phase2 DeepSomatic passes, phase2 ClairS is preempted (rc=143) leaving stale file
    with pytest.raises(RuntimeError, match="Arm_SoC_clairs.*exit code 143"):
        run_pod_compute_and_harvest_live(
            plan_soc,
            ledger=soc_ledger,
            compute_only=True,
            lock_held=True,
            spend_ledger=OciSpendLedger(cache_dir / "logs" / "soc_spend.jsonl"),
        )

    assert len(ran_soc_invocations) == 4  # canary DS + canary CS + phase2 DS + failed phase2 CS
    ds_out = plan_soc.soc_dir / "C03-D3" / "P6_C03D3_COLO829T_ERR2752450_vs_P6_C03D3_COLO829R_ERR2752449.Arm_SoC_deepsomatic.vcf.gz"
    ds_stats = plan_soc.stats_dir / "C03-D3" / "P6_C03D3_COLO829T_ERR2752450_vs_P6_C03D3_COLO829R_ERR2752449.Arm_SoC_deepsomatic.stats.json"
    assert ds_out.is_file() and Path(f"{ds_out}.tbi").is_file()
    assert ds_stats.is_file() and json.loads(ds_stats.read_text())["arm_id"] == "Arm_SoC_deepsomatic"
    assert not soc_ledger.is_done("pod:P6a:completed")

    # Attempt 2 (post-preemption resume): skips chr22 canary AND phase2 DeepSomatic; wipes stale clairs_work; runs ONLY ClairS!
    ran_soc_invocations.clear()
    saw_clean_clairs_workdir.clear()
    res = run_pod_compute_and_harvest_live(
        plan_soc,
        ledger=soc_ledger,
        compute_only=True,
        lock_held=True,
        spend_ledger=OciSpendLedger(cache_dir / "logs" / "soc_spend.jsonl"),
    )
    assert ran_soc_invocations == [("ClairS", False)], f"Expected ONLY phase2 ClairS retry, got {ran_soc_invocations}"
    assert saw_clean_clairs_workdir == [True], "Stale clairs_work must be wiped before retrying ClairS"
    cs_out = plan_soc.soc_dir / "C03-D3" / "P6_C03D3_COLO829T_ERR2752450_vs_P6_C03D3_COLO829R_ERR2752449.Arm_SoC_clairs.vcf.gz"
    cs_stats = plan_soc.stats_dir / "C03-D3" / "P6_C03D3_COLO829T_ERR2752450_vs_P6_C03D3_COLO829R_ERR2752449.Arm_SoC_clairs.stats.json"
    cs_work = plan_soc.soc_dir / "C03-D3" / "P6_C03D3_COLO829T_ERR2752450_vs_P6_C03D3_COLO829R_ERR2752449.clairs_work"
    assert cs_out.is_file() and Path(f"{cs_out}.tbi").is_file()
    assert cs_stats.is_file() and json.loads(cs_stats.read_text())["arm_id"] == "Arm_SoC_clairs"
    assert not cs_work.exists(), "clairs_work must be removed after ClairS finalization"
    assert scoped_soc_summary.is_file()
    assert json.loads(full_pod_summary.read_text(encoding="utf-8")) == sentinel_payload
    assert res["completed_recorded"] is True
    assert soc_ledger.is_done("pod:P6a:completed")


def test_selective_arm_a_auto_completed_from_core_w07_vcn_unblock_and_ledger_guard(
    media_tmp: Path,
) -> None:
    # 1. Early VCN unblock on w07..w11 once w06_p8a enters plane1_P8a (having finished staging C03-D1)
    w07_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w07_p8b")
    assert _is_worker_dependency_satisfied(w07_spec, {"w06_p8a": {"state": "RUNNING"}}) is False
    assert (
        _is_worker_dependency_satisfied(
            w07_spec,
            {
                "w06_p8a": {
                    "state": "RUNNING",
                    "private_ip": "10.42.1.79",
                    "remote_status": {"state": "RUNNING", "detail": "plane0_P8a"},
                }
            },
        )
        is False
    )
    assert (
        _is_worker_dependency_satisfied(
            w07_spec,
            {
                "w06_p8a": {
                    "state": "RUNNING",
                    "private_ip": "10.42.1.79",
                    "remote_status": {"state": "RUNNING", "detail": "plane1_P8a"},
                }
            },
        )
        is True
    )

    # 2. _is_selective_arm_a_satisfied_locally + supervise_phase1_once auto-completes satisfied w18/w20 at $0.00
    cache_root = media_tmp / "sup_cache"
    (cache_root / "logs").mkdir(parents=True, exist_ok=True)
    rclone_conf = cache_root / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text('[vardictrust_gdrive]\ntype = drive\ntoken = {"expiry":"2099-01-01T00:00:00Z"}\n', encoding="utf-8")

    engine_tag = "v1.3.x-baseline"
    run_root = cache_root / "runs" / engine_tag

    def _seed_arm_a(ds_id: str, stem: str, shards: int) -> None:
        _write_real_bgzf_vcf(run_root / "calls" / ds_id / f"{stem}.Arm_A.vcf.gz", with_tbi=True)
        st_p = run_root / "stats" / ds_id / f"{stem}.Arm_A.stats.json"
        st_p.parent.mkdir(parents=True, exist_ok=True)
        st_p.write_text(json.dumps({"shard_count": shards, "cpu_seconds": 100.0}), encoding="utf-8")
        res_p = run_root / "results" / ds_id.split("-")[0] / f"{ds_id}.{stem}.Arm_A.summary.tsv"
        res_p.parent.mkdir(parents=True, exist_ok=True)
        res_p.write_text("comparison\tmetric_f1\nGT\t0.95\n", encoding="utf-8")

    _seed_arm_a("C08-D4", "P3_C08D4_HG002_2x250_bam", 22)
    _seed_arm_a("C03-D2", "P5_C03D2_HCC1395_WGS_IL_T_1_vs_P5_C03D2_HCC1395_WGS_IL_N_1", 22)
    _seed_arm_a("C03-D1", "P8_C03D1_HG008_BCM_ILMN_T_195x_vs_P8_C03D1_HG008_BCM_ILMN_N_D_169x", 3)

    w18_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w18_arma_c08d4")
    w19_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w19_arma_c03d1")
    w20_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w20_arma_c03d2")
    assert _is_selective_arm_a_satisfied_locally(w18_spec, cache_root, engine_tag) is True
    assert _is_selective_arm_a_satisfied_locally(w20_spec, cache_root, engine_tag) is True
    assert _is_selective_arm_a_satisfied_locally(w19_spec, cache_root, engine_tag) is False

    # 3. Also verify partial scoped worker (w12_soc_colo829_ilmn) does NOT merge P6a COMPLETED into master ledger
    ssh_priv = media_tmp / "oci_vm_ed25519"
    ssh_priv.write_text("dummy\n", encoding="utf-8")
    ssh_priv.chmod(0o600)
    ssh_pub = media_tmp / "oci_vm_ed25519.pub"
    ssh_pub.write_text("ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAITest test@host\n", encoding="utf-8")
    infra = OciInfraManifest(
        tenancy_name="paul62285",
        tenancy_ocid="ocid1.tenancy.oc1..t",
        user_ocid="ocid1.user.oc1..u",
        region="us-phoenix-1",
        availability_domains=PHOENIX_ADS,
        compartment_ocid="ocid1.compartment.oc1..c",
        vcn_ocid="ocid1.vcn.oc1..v",
        public_subnet_ocid="ocid1.subnet.oc1..s",
        budget_ocid="ocid1.budget.oc1..b",
        ssh_public_key_path=ssh_pub,
        ssh_private_key_path=ssh_priv,
        vcn_cidr="10.42.0.0/16",
        x86_64_image_ocid="ocid1.image.oc1.phx.x86",
        aarch64_image_ocid="ocid1.image.oc1.phx.arm",
    )

    workers_init: dict[str, Any] = {"p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED", "pods": ["P0"]}}
    for sp in WAVE1_WORKER_SPECS:
        if not sp.restore_only:
            workers_init[sp.worker_id] = {"worker_id": sp.worker_id, "state": "HANDED_OFF", "pods": list(sp.pods)}
    recent_launch_epoch = time.time() - 60.0
    workers_init["w12_soc_colo829_ilmn"] = {
        "worker_id": "w12_soc_colo829_ilmn",
        "state": "RUNNING",
        "pods": ["P6a"],
        "instance_ocid": "ocid1.instance.oc1.phx.w12",
        "volume_ocid": "ocid1.volume.oc1.phx.v12",
        "attachment_ocid": "ocid1.att.oc1.phx.a12",
        "availability_domain": "JkfB:PHX-AD-2",
        "public_ip": "144.24.9.12",
        "private_ip": "10.42.1.12",
        "hourly_usd": 0.5,
        "launched_epoch": recent_launch_epoch,
        "volume_gbs": 350,
    }
    workers_init["w13_soc_colo829_hifi"] = {
        "worker_id": "w13_soc_colo829_hifi",
        "state": "RUNNING",
        "pods": ["P6a"],
        "instance_ocid": "ocid1.instance.oc1.phx.w13",
        "volume_ocid": "ocid1.volume.oc1.phx.v13",
        "public_ip": "144.24.9.13",
        "private_ip": "10.42.1.13",
        "hourly_usd": 0.5,
        "launched_epoch": recent_launch_epoch,
        "volume_gbs": 350,
    }
    save_phase1_state(
        cache_root / "logs" / "oci_phase1_state.json",
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "head": {"instance_ocid": "ocid1.instance.oc1.phx.head", "availability_domain": "JkfB:PHX-AD-1", "shape": "VM.Standard.A1.Flex"},
            "workers": workers_init,
        },
    )

    w12_terminated = {"done": False}

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        j = " ".join(cmd)
        if "compute instance launch" in j:
            raise AssertionError(f"Must not launch any new VM at max_parallel_spot_workers=1: {j}")
        if "compute instance list" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": []}), "")
        if "compute instance terminate" in j and "w12" in j:
            w12_terminated["done"] = True
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")
        if "compute instance get" in j and "w12" in j:
            st_lc = "TERMINATED" if w12_terminated["done"] else "RUNNING"
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": st_lc}}), "")
        if "compute instance get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "RUNNING"}}), "")
        if "volume-attachment get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "DETACHED"}}), "")
        if "bv volume get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}), "")
        return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")

    def _fake_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        j = " ".join(str(c) for c in cmd)
        if "phase1_worker_status.json" in j:
            if "144.24.9.12" in j:
                return subprocess.CompletedProcess(cmd, 0, json.dumps({"state": "COMPLETED", "drive_archived": True}), "")
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"state": "RUNNING"}), "")
        if "checkpoint_ledger.jsonl" in j and "144.24.9.12" in j:
            return subprocess.CompletedProcess(
                cmd, 0, json.dumps({"pod_id": "P6a", "phase": "COMPLETED", "status": "DONE"}) + "\n", ""
            )
        if "lsjson" in j:
            return subprocess.CompletedProcess(cmd, 1, "", "object not found")
        return subprocess.CompletedProcess(cmd, 0, "OK\n", "")

    rep = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=_fake_oci, dry_run=False),
        spend_ledger=OciSpendLedger(cache_root / "logs" / "spend.jsonl"),
        cache_dir=cache_root,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=1,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep["ok"] is True
    assert "completed_selective_arm_a_from_core:w18_arma_c08d4" in rep["actions"]
    assert "completed_selective_arm_a_from_core:w20_arma_c03d2" in rep["actions"]
    st_after = load_phase1_state(cache_root / "logs" / "oci_phase1_state.json")
    assert st_after["workers"]["w18_arma_c08d4"]["state"] == "COMPLETED"
    assert st_after["workers"]["w18_arma_c08d4"]["hourly_usd"] == 0.0
    assert st_after["workers"]["w20_arma_c03d2"]["state"] == "COMPLETED"
    assert "w19_arma_c03d1" not in st_after["workers"]
    assert (cache_root / "logs" / "worker_ledgers" / "w12_soc_colo829_ilmn.checkpoint_ledger.jsonl").is_file()
    master_ledger_p = run_root / "checkpoint_ledger.jsonl"
    assert not master_ledger_p.exists() or "P6a" not in master_ledger_p.read_text(encoding="utf-8")


def _make_phase1_test_infra(tmp_dir: Path) -> OciInfraManifest:
    ssh_priv = tmp_dir / "oci_vm_ed25519"
    ssh_priv.write_text("dummy\n", encoding="utf-8")
    ssh_priv.chmod(0o600)
    ssh_pub = tmp_dir / "oci_vm_ed25519.pub"
    ssh_pub.write_text("ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAITest test@host\n", encoding="utf-8")
    return OciInfraManifest(
        tenancy_name="paul62285",
        tenancy_ocid="ocid1.tenancy.oc1..t",
        user_ocid="ocid1.user.oc1..u",
        region="us-phoenix-1",
        availability_domains=PHOENIX_ADS,
        compartment_ocid="ocid1.compartment.oc1..c",
        vcn_ocid="ocid1.vcn.oc1..v",
        public_subnet_ocid="ocid1.subnet.oc1..s",
        budget_ocid="ocid1.budget.oc1..b",
        ssh_public_key_path=ssh_pub,
        ssh_private_key_path=ssh_priv,
        vcn_cidr="10.42.0.0/16",
        x86_64_image_ocid="ocid1.image.oc1.phx.x86",
        aarch64_image_ocid="ocid1.image.oc1.phx.arm",
    )


def test_global_plane2a_waits_for_unseen_soc_wave1_workers(
    media_tmp: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import lib.oci_phase1_runner as p1r

    cache_root = media_tmp / "p2a_gate_cache"
    (cache_root / "logs").mkdir(parents=True, exist_ok=True)
    infra = _make_phase1_test_infra(media_tmp)
    engine_tag = "v1.3.x-baseline"

    master_ledger = CheckpointLedger(cache_root / "runs" / engine_tag / "checkpoint_ledger.jsonl")
    for pod in ALL_COMPUTE_PODS:
        record_pod_completed(master_ledger, pod)
        record_pod_harvested(master_ledger, pod)

    workers_state: dict[str, Any] = {
        "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED", "pods": ["P0"]},
        **{
            sp.worker_id: {
                "worker_id": sp.worker_id,
                "state": "COMPLETED" if sp.selective_arm_a_dataset else "HANDED_OFF",
                "pods": list(sp.pods),
            }
            for sp in WAVE1_WORKER_SPECS
        },
    }
    workers_state["w12_soc_colo829_ilmn"] = {
        "worker_id": "w12_soc_colo829_ilmn",
        "state": "RUNNING",
        "pods": ["P6a"],
        "instance_ocid": "ocid1.instance.oc1.phx.w12",
        "public_ip": "144.24.9.12",
        "private_ip": "10.42.1.12",
    }
    state_p = cache_root / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.head",
                "availability_domain": "JkfB:PHX-AD-1",
                "shape": "VM.Standard.A1.Flex",
            },
            "workers": workers_state,
        },
    )

    p2a_calls: list[Any] = []
    handoff_calls: list[Any] = []
    monkeypatch.setattr(p1r, "run_global_plane2a_live", lambda plan, **_kw: p2a_calls.append(plan) or {"ok": True})
    monkeypatch.setattr(p1r, "resolve_object_storage_config", lambda _c: ("vt-bucket", "vt-ns"))
    monkeypatch.setattr(p1r, "run_priority0_fast_handoff", lambda **kw: handoff_calls.append(kw) or {"ok": True})

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance list" in joined:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": []}), "")
        if "compute instance get" in joined:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "RUNNING"}}), "")
        return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")

    def _fake_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        if "phase1_worker_status.json" in " ".join(str(c) for c in cmd):
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"state": "RUNNING"}), "")
        return subprocess.CompletedProcess(cmd, 0, "OK\n", "")

    rep1 = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=_fake_oci, dry_run=False),
        spend_ledger=OciSpendLedger(cache_root / "logs" / "spend.jsonl"),
        cache_dir=cache_root,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=1,
        subprocess_runner=_fake_subproc,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep1["ok"] is True
    assert rep1["global_plane2a_done"] is False
    assert p2a_calls == [] and handoff_calls == [], "Global Plane 2A must wait while w12 SoC is still RUNNING"

    st_upd = load_phase1_state(state_p)
    st_upd["workers"]["w12_soc_colo829_ilmn"] = {"worker_id": "w12_soc_colo829_ilmn", "state": "COMPLETED", "pods": ["P6a"]}
    save_phase1_state(state_p, st_upd)

    rep2 = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=_fake_oci, dry_run=False),
        spend_ledger=OciSpendLedger(cache_root / "logs" / "spend.jsonl"),
        cache_dir=cache_root,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=1,
        subprocess_runner=_fake_subproc,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep2["global_plane2a_done"] is True
    assert "global_plane2a_and_priority0_completed" in rep2["actions"]
    assert len(p2a_calls) == 1 and len(handoff_calls) == 1


def test_sigterm_bootstrap_presave_and_unattached_orphan_reaper(media_tmp: Path) -> None:
    cache_root = media_tmp / "sigterm_orphan_cache"
    (cache_root / "logs").mkdir(parents=True, exist_ok=True)
    rclone_conf = cache_root / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text('[vardictrust_gdrive]\ntype = drive\ntoken = {"expiry":"2099-01-01T00:00:00Z"}\n', encoding="utf-8")
    infra = _make_phase1_test_infra(media_tmp)

    # Scenario A + B: Reaper terminates 0-attachment untracked orphan, spares attached VM,
    # and cleans stale BOOTSTRAPPING reused-volume worker back to PREEMPTED_AWAITING_CAPACITY (0 VPU)
    workers_init: dict[str, Any] = {
        "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED", "pods": ["P0"]},
        **{
            sp.worker_id: {"worker_id": sp.worker_id, "state": "HANDED_OFF", "pods": list(sp.pods)}
            for sp in WAVE1_WORKER_SPECS
            if not sp.restore_only
        },
        "w02_p4b": {
            "worker_id": "w02_p4b",
            "state": "BOOTSTRAPPING",
            "pods": ["P4b"],
            "instance_ocid": "ocid1.instance.oc1.phx.staleboot",
            "volume_ocid": "ocid1.volume.oc1.phx.w02vol",
            "attachment_ocid": "ocid1.att.oc1.phx.w02att",
            "availability_domain": "JkfB:PHX-AD-1",
            "preemption_recoveries": 1,
            "reused_existing_volume": True,
        },
    }
    state_p = cache_root / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.head",
                "availability_domain": "JkfB:PHX-AD-1",
                "shape": "VM.Standard.A1.Flex",
            },
            "workers": workers_init,
        },
    )

    terminated_ids: list[str] = []
    vpu_updates: list[tuple[str, int]] = []

    def _fake_oci_reap(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        j = " ".join(cmd)
        if "compute instance launch" in j:
            raise AssertionError(f"Must not launch new VMs while awaiting Drive drain: {j}")
        if "compute instance list" in j:
            return subprocess.CompletedProcess(
                cmd,
                0,
                json.dumps(
                    {
                        "data": [
                            {
                                "id": "ocid1.instance.oc1.phx.head",
                                "display-name": "vardictrust-drain_a1-head",
                                "lifecycle-state": "RUNNING",
                                "shape": "VM.Standard.A1.Flex",
                                "preemptible-instance-config": None,
                            },
                            {
                                "id": "ocid1.instance.oc1.phx.orphan0",
                                "display-name": "vardictrust-p1-w03_p5",
                                "lifecycle-state": "RUNNING",
                                "shape": "VM.Standard.E3.Flex",
                                "freeform-tags": {"vardictrust_role": "phase1_worker"},
                                "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
                            },
                            {
                                "id": "ocid1.instance.oc1.phx.orphan_att",
                                "display-name": "vardictrust-p1-w04_p6",
                                "lifecycle-state": "RUNNING",
                                "shape": "VM.Standard.E3.Flex",
                                "freeform-tags": {"vardictrust_role": "phase1_worker"},
                                "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
                            },
                        ]
                    }
                ),
                "",
            )
        if "compute volume-attachment list" in j:
            iid = cmd[cmd.index("--instance-id") + 1]
            if iid == "ocid1.instance.oc1.phx.orphan_att":
                return subprocess.CompletedProcess(
                    cmd,
                    0,
                    json.dumps({"data": [{"id": "att_imp", "lifecycle-state": "ATTACHED"}]}),
                    "",
                )
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": []}), "")
        if "compute instance terminate" in j:
            terminated_ids.append(cmd[cmd.index("--instance-id") + 1])
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")
        if "compute instance get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "TERMINATED"}}), "")
        if "volume-attachment get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "DETACHED"}}), "")
        if "bv volume update" in j:
            vpu_updates.append((cmd[cmd.index("--volume-id") + 1], int(cmd[cmd.index("--vpus-per-gb") + 1])))
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")
        return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")

    rep_reap = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=_fake_oci_reap, dry_run=False),
        spend_ledger=OciSpendLedger(cache_root / "logs" / "spend_reap.jsonl"),
        cache_dir=cache_root,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=1,
        drive_item_probe_fn=lambda _ids: False,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep_reap["ok"] is True
    assert "reaped_untracked_orphan_vm:ocid1.instance.oc1.phx.orphan0" in rep_reap["actions"]
    assert "ocid1.instance.oc1.phx.orphan0" in terminated_ids
    assert "ocid1.instance.oc1.phx.orphan_att" not in terminated_ids
    assert "ocid1.instance.oc1.phx.staleboot" in terminated_ids
    assert "cleaned_interrupted_bootstrap_to_awaiting:w02_p4b" in rep_reap["actions"]
    assert ("ocid1.volume.oc1.phx.w02vol", 0) in vpu_updates
    st_after = load_phase1_state(state_p)
    assert st_after["workers"]["w02_p4b"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert st_after["workers"]["w02_p4b"]["instance_ocid"] == ""
    assert st_after["workers"]["w02_p4b"]["attachment_ocid"] == ""
    assert st_after["workers"]["w02_p4b"]["preemption_recoveries"] == 1

    # Scenario C: SIGTERM during launch_preemptible_phase1_worker SSH wait runs finally rollback & restores handler
    prev_handler = signal.getsignal(signal.SIGTERM)
    boot_snaps: list[dict[str, Any]] = []
    sig_terminated: list[str] = []
    sig_detached: list[str] = []
    sig_vpus: list[int] = []

    def _fake_oci_sig(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        j = " ".join(cmd)
        if "list-vnics" in j:
            return subprocess.CompletedProcess(
                cmd, 0, json.dumps({"data": [{"public-ip": "129.146.9.55", "private-ip": "10.42.1.55"}]}), ""
            )
        if "compute instance list" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": []}), "")
        if "compute instance launch" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"id": "ocid1.instance.oc1.phx.sigvm"}}), "")
        if "bv volume update" in j:
            sig_vpus.append(int(cmd[cmd.index("--vpus-per-gb") + 1]))
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")
        if "bv volume get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}), "")
        if "volume-attachment attach" in j:
            return subprocess.CompletedProcess(
                cmd,
                0,
                json.dumps({"data": {"id": "ocid1.att.oc1.phx.sigatt", "device": "/dev/oracleoci/oraclevdb"}}),
                "",
            )
        if "volume-attachment detach" in j:
            sig_detached.append(cmd[cmd.index("--volume-attachment-id") + 1])
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")
        if "volume-attachment get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "DETACHED"}}), "")
        if "compute instance terminate" in j:
            sig_terminated.append(cmd[cmd.index("--instance-id") + 1])
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")
        if "compute instance get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "TERMINATED"}}), "")
        return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")

    def _fake_ssh_sigterm(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        os.kill(os.getpid(), signal.SIGTERM)
        return subprocess.CompletedProcess(cmd, 0, "done\n", "")

    w03_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w03_p5")
    with pytest.raises(KeyboardInterrupt, match="SIGTERM"):
        launch_preemptible_phase1_worker(
            w03_spec,
            infra=infra,
            oci_runner=OciCliRunner(subprocess_runner=_fake_oci_sig, dry_run=False),
            spend_ledger=OciSpendLedger(cache_root / "logs" / "spend_sig.jsonl"),
            cache_dir=cache_root,
            manifest_path=MANIFEST_PATH,
            rclone_config=rclone_conf,
            existing_volume_ocid="ocid1.volume.oc1.phx.reused_sig",
            existing_volume_ad="JkfB:PHX-AD-1",
            subprocess_runner=_fake_ssh_sigterm,
            on_bootstrapping_fn=lambda rec: boot_snaps.append(dict(rec)),
            sleep_fn=lambda _s: None,
            monotonic_fn=lambda: 100.0,
        )

    assert len(boot_snaps) == 2
    assert boot_snaps[0]["state"] == "BOOTSTRAPPING"
    assert boot_snaps[0]["instance_ocid"] == "ocid1.instance.oc1.phx.sigvm"
    assert boot_snaps[0]["attachment_ocid"] == ""
    assert boot_snaps[1]["attachment_ocid"] == "ocid1.att.oc1.phx.sigatt"
    assert sig_detached == ["ocid1.att.oc1.phx.sigatt"]
    assert sig_terminated == ["ocid1.instance.oc1.phx.sigvm"]
    assert sig_vpus == [20, 0]
    assert signal.getsignal(signal.SIGTERM) is prev_handler


def test_w00_bulk_drain_override_upload_ledger_sync_and_master_checkpoint_push(media_tmp: Path) -> None:
    w00_spec = WAVE1_CORE_WORKER_SPECS[0]
    assert w00_spec.worker_id == "w00_p1_ablator"
    assert w00_spec.skip_bulk_cram_drain is False

    w00_sh = _render_chain_worker_script(w00_spec, "vardictrust_gdrive", "clinical-v2-study")
    assert ".rclone_p1ret_" in w00_sh
    assert "0o600" in w00_sh
    syn = subprocess.run(["bash", "-n"], input=w00_sh, text=True, capture_output=True, check=False)
    assert syn.returncode == 0, f"bash -n failed for w00_p1_ablator: {syn.stderr}"

    cache_root = media_tmp / "cache"
    run_root = cache_root / "runs" / "v1.3.x-baseline"
    run_root.mkdir(parents=True, exist_ok=True)
    master_ckpt_p = run_root / "checkpoint_ledger.jsonl"
    master_ckpt_p.write_text(
        json.dumps({"pod_id": "P4b", "phase": "COMPLETED", "status": "done"}, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    rclone_conf = cache_root / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text('[vardictrust_gdrive]\ntype = drive\ntoken = {"expiry":"2099-01-01T00:00:00Z"}\n', encoding="utf-8")

    infra = _make_phase1_test_infra(media_tmp)
    save_phase1_state(
        cache_root / "logs" / "oci_phase1_state.json",
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.heada1",
                "availability_domain": "JkfB:PHX-AD-1",
                "shape": "VM.Standard.A1.Flex",
                "public_ip": "144.24.2.245",
                "private_ip": "10.42.1.60",
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED", "pods": ["P0"]},
                "w00_p1_ablator": {
                    "worker_id": "w00_p1_ablator",
                    "state": "RUNNING",
                    "pods": ["P1"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w00vm",
                    "volume_ocid": "ocid1.volume.oc1.phx.w00vol",
                    "attachment_ocid": "ocid1.att.oc1.phx.w00att",
                    "availability_domain": "JkfB:PHX-AD-1",
                    "public_ip": "129.146.211.20",
                    "private_ip": "10.42.1.20",
                    "hourly_usd": 0.150951,
                    "launched_epoch": 100.0,
                    "volume_gbs": 1000,
                },
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "state": "RUNNING",
                    "pods": ["P2", "P3", "P4a"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w01vm",
                    "volume_ocid": "ocid1.volume.oc1.phx.w01vol",
                    "attachment_ocid": "ocid1.att.oc1.phx.w01att",
                    "availability_domain": "JkfB:PHX-AD-1",
                    "public_ip": "161.153.96.109",
                    "private_ip": "10.42.1.21",
                    "hourly_usd": 0.150951,
                    "launched_epoch": 100.0,
                    "volume_gbs": 1250,
                },
            },
        },
    )

    now_ts = time.time()
    w00_upload_rows = "".join(
        json.dumps(r, sort_keys=True) + "\n"
        for r in (
            {
                "timestamp": now_ts - 120.0,
                "item_id": "RUN:v1.3.x-baseline",
                "remote_path": "vardictrust_gdrive:clinical-v2-study/runs/v1.3.x-baseline",
                "bytes_uploaded": 7_500_000_000,
                "tier": 1,
            },
            {
                "timestamp": now_ts - 60.0,
                "item_id": "P1_C10D1_HG002_MASseq_bam",
                "remote_path": "vardictrust_gdrive:clinical-v2-study/prestage/a1_cram/C10-D1_HG002_MASseq.bam",
                "bytes_uploaded": 500_000_000,
                "tier": 1,
            },
        )
    )
    oci_calls: list[str] = []
    w00_terminated = {"done": False}
    w00_detached = {"done": False}
    w00_attached_head = {"done": False}
    copyto_pushes: list[tuple[list[str], str]] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        j = " ".join(cmd)
        oci_calls.append(j)
        if "compute instance launch" in j:
            raise AssertionError(f"Unexpected launch: {j}")
        if "bv volume delete" in j:
            raise AssertionError(f"Must NOT delete w00 volume when bulk tail CRAMs need A1 drain: {j}")
        if "compute instance list" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": []}), "")
        if "compute instance terminate" in j and "w00vm" in j:
            w00_terminated["done"] = True
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")
        if "compute instance get" in j and "w00vm" in j:
            lc = "TERMINATED" if w00_terminated["done"] else "RUNNING"
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": lc}}), "")
        if "compute instance get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "RUNNING"}}), "")
        if "volume-attachment list" in j:
            atts = [] if w00_detached["done"] else [{"id": "ocid1.att.oc1.phx.w00att", "lifecycle-state": "ATTACHED"}]
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": atts}), "")
        if "volume-attachment detach" in j:
            w00_detached["done"] = True
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")
        if "volume-attachment get" in j:
            if w00_attached_head["done"] and "headatt" in j:
                return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "ATTACHED"}}), "")
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "DETACHED"}}), "")
        if "volume-attachment attach" in j:
            w00_attached_head["done"] = True
            return subprocess.CompletedProcess(
                cmd, 0, json.dumps({"data": {"id": "ocid1.att.oc1.phx.headatt", "lifecycle-state": "ATTACHED"}}), ""
            )
        if "bv volume get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "AVAILABLE", "vpus-per-gb": 0}}), "")
        if "bv volume update" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"id": "ocid1.volume.oc1.phx.w00vol", "vpus-per-gb": 0}}), "")
        return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")

    def _fake_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        j = " ".join(str(c) for c in cmd)
        if "phase1_worker_status.json" in j:
            if "129.146.211.20" in j:
                return subprocess.CompletedProcess(cmd, 0, json.dumps({"state": "COMPLETED", "drive_archived": True}), "")
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"state": "RUNNING"}), "")
        if "checkpoint_ledger.jsonl" in j and "129.146.211.20" in j:
            return subprocess.CompletedProcess(
                cmd, 0, json.dumps({"pod_id": "P1", "phase": "COMPLETED", "status": "done"}, sort_keys=True) + "\n", ""
            )
        if "drive_upload_ledger.jsonl" in j and "129.146.211.20" in j:
            return subprocess.CompletedProcess(cmd, 0, w00_upload_rows, "")
        if len(cmd) >= 2 and cmd[1] == "copyto":
            copyto_pushes.append(([str(c) for c in cmd], Path(str(cmd[-2])).read_text(encoding="utf-8")))
            return subprocess.CompletedProcess(cmd, 0, "", "")
        return subprocess.CompletedProcess(cmd, 0, "OK\n", "")

    rep = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=_fake_oci, dry_run=False),
        spend_ledger=OciSpendLedger(cache_root / "logs" / "spend.jsonl"),
        cache_dir=cache_root,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=1,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep["ok"] is True
    assert "handed_off_same_ad_0vpu:w00_p1_ablator" in rep["actions"]
    assert not any("bv volume delete" in call for call in oci_calls)

    home_ledger_p = cache_root / "drive_upload_ledger.jsonl"
    oci_ledger_p = cache_root / "logs" / "oci_upload_ledger.jsonl"
    assert RollingUploadLedger(home_ledger_p).uploaded_bytes_in_window() == 8_000_000_000
    assert CoordinatedUploadLedger(oci_ledger_p).local_uploaded_bytes() == 8_000_000_000

    parsed_rows = [json.loads(ln) for ln in w00_upload_rows.splitlines() if ln.strip()]
    for row in parsed_rows:
        row["worker_id"] = "w00_p1_ablator"
    assert union_merge_upload_ledgers(home_ledger_p, parsed_rows) == 0
    assert union_merge_upload_ledgers(oci_ledger_p, parsed_rows) == 0

    assert len(copyto_pushes) == 1
    push_cmd, pushed_txt = copyto_pushes[0]
    assert push_cmd[-1] == "vardictrust_gdrive:clinical-v2-study/runs/v1.3.x-baseline/checkpoint_ledger.jsonl"
    assert '"pod_id": "P4b"' in pushed_txt
    assert '"pod_id": "P1"' in pushed_txt


def test_modkit_include_bed_adds_cpg_and_unseen_soc_worker_syncs_spend_ledger(media_tmp: Path) -> None:
    # 1. `modkit pileup` normalizes 4-col BED -> strict BED3 and emits `--cpg --modified-bases 5mC 5hmC --include-bed`
    recorded_modkit_argvs: list[list[str]] = []
    observed_include_bed_contents: list[str] = []

    def _fake_modkit_runner(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        c_list = [str(c) for c in cmd]
        recorded_modkit_argvs.append(c_list)
        if "samtools" in Path(c_list[0]).name and "view" in c_list and "-o" in c_list:
            Path(c_list[c_list.index("-o") + 1]).write_bytes(COLO829_S3_BAM.read_bytes())
        elif "modkit" in Path(c_list[0]).name and "pileup" in c_list and "--help" in c_list:
            return subprocess.CompletedProcess(c_list, 0, "--cpg\n--include-bed\n", "")
        elif "modkit" in Path(c_list[0]).name and "pileup" in c_list:
            if "--include-bed" in c_list:
                inc_txt = Path(c_list[c_list.index("--include-bed") + 1]).read_text(encoding="utf-8")
                for ln in inc_txt.splitlines():
                    if ln.strip():
                        assert len(ln.split("\t")) == 3, f"modkit requires BED3, got {ln!r}"
                observed_include_bed_contents.append(inc_txt)
            Path(c_list[-1]).parent.mkdir(parents=True, exist_ok=True)
            Path(c_list[-1]).write_text("chr1\t756000\t756001\tm\t1\t+\n", encoding="utf-8")
        return subprocess.CompletedProcess(c_list, 0, "", "")

    dmr_bed = media_tmp / "dmr.bed"
    dmr_bed.write_text("# comment\nchr1\t755917\t756517\tTEST_DMR_4COL\n", encoding="utf-8")
    run_modkit_pileup_pipeline(
        str(COLO829_S3_BAM),
        HG19_FASTA,
        media_tmp / "soc" / "with_bed.bedmethyl",
        bed_path=dmr_bed,
        tmpdir=media_tmp / "tmp",
        runner=_fake_modkit_runner,
    )
    bed_cmds = [c for c in recorded_modkit_argvs if "modkit" in Path(c[0]).name and "pileup" in c and "--help" not in c]
    assert len(bed_cmds) == 1
    assert "--cpg" in bed_cmds[0] and "--include-bed" in bed_cmds[0]
    cpg_idx = bed_cmds[0].index("--cpg")
    assert bed_cmds[0][cpg_idx : cpg_idx + 5] == [
        "--cpg",
        "--modified-bases",
        "5mC",
        "5hmC",
        "--include-bed",
    ]
    assert Path(bed_cmds[0][cpg_idx + 5]).name == "modkit_include.bed3.bed"
    assert observed_include_bed_contents == ["chr1\t755917\t756517\n"]

    repo_dmr_bed = STUDY_DIR / "config" / "truth" / "c15_c16_methylation_dmr_grch38.bed"
    out_repo_bed3 = _materialize_modkit_bed3(repo_dmr_bed, media_tmp / "repo_dmr.bed3.bed")
    repo_bed3_lines = out_repo_bed3.read_text(encoding="utf-8").splitlines()
    assert len(repo_bed3_lines) == 15
    assert all(len(ln.split("\t")) == 3 for ln in repo_bed3_lines)

    recorded_modkit_argvs.clear()
    run_modkit_pileup_pipeline(
        str(COLO829_S3_BAM),
        HG19_FASTA,
        media_tmp / "soc" / "no_bed.bedmethyl",
        bed_path=None,
        tmpdir=media_tmp / "tmp",
        runner=_fake_modkit_runner,
    )
    nobed_cmds = [c for c in recorded_modkit_argvs if "modkit" in Path(c[0]).name and "pileup" in c and "--help" not in c]
    assert len(nobed_cmds) == 1
    assert "--cpg" not in nobed_cmds[0]
    assert "--modified-bases" not in nobed_cmds[0]
    assert "--include-bed" not in nobed_cmds[0]

    # 2. _render_chain_worker_script for w12 unseen SoC passes canary cutoff + total hourly USD & validates with bash -n
    w12_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w12_soc_colo829_ilmn")
    w12_sh = _render_chain_worker_script(
        w12_spec,
        "vardictrust_gdrive",
        "clinical-v2-study",
        worker_total_hourly_usd=0.234567,
    )
    assert f"--unseen-soc-canary-cutoff-usd {UNSEEN_SOC_CANARY_CUTOFF_USD:.2f}" in w12_sh
    assert "--vm-hourly-usd 0.234567" in w12_sh
    syn_w12 = subprocess.run(["bash", "-n"], input=w12_sh, text=True, capture_output=True, check=False)
    assert syn_w12.returncode == 0, f"bash -n failed for w12_soc_colo829_ilmn: {syn_w12.stderr}"

    # 3. evaluate_unseen_soc_chr22_canary respects canary_cutoff_usd=165.0 while default stays 215.0
    spend_canary = OciSpendLedger(media_tmp / "canary_cutoff_spend.jsonl")
    spend_canary.record(
        phase="phase1",
        resource_id="ocid1.instance.prior",
        shape_or_sku="VM.Standard.E3.Flex",
        status="OK",
        elapsed_sec=3600,
        estimated_usd=130.0,
        conservative_usd=130.0,
    )
    default_dec = evaluate_unseen_soc_chr22_canary(
        chr22_elapsed_sec=1200.0,
        vm_hourly_usd=0.35,
        pair_count=6,
        spend_ledger=spend_canary,
    )
    assert default_dec.spawn_cutoff_usd == 215.0
    assert default_dec.selected_mode == "full_autosome_oci"
    assert default_dec.approved_full_autosome is True

    capped_dec = evaluate_unseen_soc_chr22_canary(
        chr22_elapsed_sec=1200.0,
        vm_hourly_usd=0.35,
        pair_count=6,
        spend_ledger=spend_canary,
        canary_cutoff_usd=165.0,
    )
    assert capped_dec.spawn_cutoff_usd == 165.0
    assert 165.0 < capped_dec.projected_full_autosome_total_usd <= 215.0
    assert capped_dec.selected_mode == "stratum_320mb_oci"
    assert capped_dec.approved_full_autosome is False

    # 4. launch_preemptible_phase1_worker syncs logs/oci_spend_ledger.jsonl onto the worker VM
    cache_root = media_tmp / "launch_w12_cache"
    (cache_root / "logs").mkdir(parents=True, exist_ok=True)
    rclone_conf = cache_root / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text('[vardictrust_gdrive]\ntype = drive\ntoken = {"expiry":"2099-01-01T00:00:00Z"}\n', encoding="utf-8")
    infra = _make_phase1_test_infra(media_tmp)

    spend_ledger_p = cache_root / "logs" / "oci_spend_ledger.jsonl"
    spend_launch = OciSpendLedger(spend_ledger_p)
    spend_launch.record(
        phase="prior-wave",
        resource_id="ocid1.instance.prior.wave",
        shape_or_sku="VM.Standard.E3.Flex",
        status="TERMINATED",
        elapsed_sec=7200,
        estimated_usd=55.0,
        conservative_usd=55.0,
    )
    expected_ledger_txt = spend_ledger_p.read_text(encoding="utf-8")

    ssh_invocations: list[tuple[str, str]] = []

    def _fake_oci_launch(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        j = " ".join(cmd)
        if "list-vnics" in j:
            return subprocess.CompletedProcess(
                cmd, 0, json.dumps({"data": [{"public-ip": "129.146.9.120", "private-ip": "10.42.1.120"}]}), ""
            )
        if "compute instance list" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": []}), "")
        if "compute instance launch" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"id": "ocid1.instance.oc1.phx.w12launch"}}), "")
        if "compute instance get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "RUNNING"}}), "")
        if "bv volume create" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"id": "ocid1.volume.oc1.phx.w12vol"}}), "")
        if "bv volume get" in j:
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}), "")
        if "volume-attachment attach" in j:
            return subprocess.CompletedProcess(
                cmd,
                0,
                json.dumps({"data": {"id": "ocid1.att.oc1.phx.w12att", "device": "/dev/oracleoci/oraclevdb"}}),
                "",
            )
        return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": {}}), "")

    def _fake_ssh_launch(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        c_list = [str(c) for c in cmd]
        remote_cmd = c_list[-1] if c_list else ""
        stdin_txt = str(kw.get("input") or "")
        ssh_invocations.append((remote_cmd, stdin_txt))
        return subprocess.CompletedProcess(cmd, 0, "ok\n", "")

    _t = [100.0]

    def _adv_monotonic() -> float:
        _t[0] += 5.0
        return _t[0]

    w12_launched = launch_preemptible_phase1_worker(
        w12_spec,
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=_fake_oci_launch, dry_run=False),
        spend_ledger=spend_launch,
        cache_dir=cache_root,
        manifest_path=MANIFEST_PATH,
        rclone_config=rclone_conf,
        subprocess_runner=_fake_ssh_launch,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=_adv_monotonic,
    )
    ledger_uploads = [
        (cmd_s, in_s) for cmd_s, in_s in ssh_invocations if "oci_spend_ledger.jsonl" in cmd_s
    ]
    assert len(ledger_uploads) == 1
    assert ledger_uploads[0][1] == expected_ledger_txt

    service_uploads = [
        cmd_s for cmd_s, _ in ssh_invocations if "run_phase1_worker.sh" in cmd_s
    ]
    assert len(service_uploads) == 1
    expected_vm_hr = compute_vm_hourly_usd(
        w12_launched["shape"],
        w12_launched["ocpus"],
        w12_launched["memory_gbs"],
        preemptible=True,
        boot_volume_gb=PHASE1_WORKER_BOOT_GB,
    )
    expected_tot_hr = round(
        expected_vm_hr + compute_block_volume_cost_usd(w12_spec.volume_gbs, 20, 1.0),
        6,
    )
    assert f"--unseen-soc-canary-cutoff-usd {UNSEEN_SOC_CANARY_CUTOFF_USD:.2f}" in service_uploads[0]
    assert f"--vm-hourly-usd {expected_tot_hr:.6f}" in service_uploads[0]


