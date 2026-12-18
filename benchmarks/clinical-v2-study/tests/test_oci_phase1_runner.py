#!/usr/bin/env python3
"""
Unit & contract tests for Preemptible-Only OCI Phase-1 Runner (`lib/oci_phase1_runner.py`),
`HP-14 -> assert_pilot_gate_g_locked` provenance round-trip, and multi-VM OAuth fan-out.

Real-data provenance:
- benchmarks/clinical-v2-study/config/plane0_pods_manifest.json (schema_version=2)
- /mnt/media_backups/VarDictRust/golden/vardict.simple.vcf (real VarDictJava/VarDictRust golden)
"""

from __future__ import annotations

import ast
import json
from pathlib import Path
import shutil
import subprocess
import uuid
from typing import Any

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR
from lib.cohort_stager import record_pod_completed, record_pod_harvested
from lib.hypothesis_probes import _evaluate_hp14_perf_budget
from lib.modal_plane0_burst import REF_PROVENANCE
from lib.oci_colocated_orchestrator import (
    PILOT_PODS,
    RETENTION_AFFINITY_CHAINS,
    assert_pilot_gate_g_locked,
    select_oci_shape_and_ad,
)
from lib.oci_control_plane import OciCliRunner, OciInfraManifest, OciSpendLedger, PHOENIX_ADS
from lib.oci_phase1_runner import (
    MAX_CONCURRENT_PHASE1_WORKERS,
    PHASE1_INTER_CANDIDATE_SLEEP_SEC,
    WAVE0_P0_SPEC,
    WAVE1_WORKER_SPECS,
    _build_bind_mount_volume_script,
    _render_chain_worker_script,
    _render_p0_bootstrap_worker_script,
    _summarize_oci_service_error,
    assert_only_head_is_on_demand,
    build_oci_remapped_manifest,
    build_preemptible_worker_candidates,
    launch_preemptible_phase1_worker,
    save_phase1_state,
    start_or_resume_live_phase1,
    supervise_phase1_once,
)
from lib.oci_vm_bootstrap import _cli_main as bootstrap_cli_main
from lib.resource_governor import CheckpointLedger

STUDY_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"
PHASE1_RUNNER_PATH = STUDY_DIR / "lib" / "oci_phase1_runner.py"


@pytest.fixture
def phase1_tmp_dir() -> Path:
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_oci_p1_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def _make_infra(tmp_dir: Path) -> OciInfraManifest:
    ssh_identity_path = tmp_dir / "oci_vm_ed25519"
    ssh_identity_path.write_text("dummy-test-placeholder\n", encoding="utf-8")
    ssh_identity_path.chmod(0o600)
    pub_p = tmp_dir / "oci_vm_ed25519.pub"
    pub_p.write_text("ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAITestPlaceholder test@host\n", encoding="utf-8")
    return OciInfraManifest(
        tenancy_name="paul62285",
        tenancy_ocid="ocid1.tenancy.oc1..testtenancy",
        user_ocid="ocid1.user.oc1..testuser",
        region="us-phoenix-1",
        availability_domains=PHOENIX_ADS,
        compartment_ocid="ocid1.compartment.oc1..testcompartment",
        vcn_ocid="ocid1.vcn.oc1..testvcn",
        public_subnet_ocid="ocid1.subnet.oc1..testsubnet",
        budget_ocid="ocid1.budget.oc1..testbudget",
        ssh_public_key_path=pub_p,
        ssh_private_key_path=ssh_identity_path,
        vcn_cidr="10.42.0.0/16",
        x86_64_image_ocid="ocid1.image.oc1.phx.testx86image",
        aarch64_image_ocid="ocid1.image.oc1.phx.testarmimage",
    )


def _ok_proc(stdout: str = "OK\n", rc: int = 0) -> subprocess.CompletedProcess[str]:
    return subprocess.CompletedProcess(args=["stub"], returncode=rc, stdout=stdout, stderr="")


# ---------------------------------------------------------------------------
# 1. Zero `import oci` AST guard & strict preemptible_only enforcement
# ---------------------------------------------------------------------------


def test_phase1_runner_has_zero_oci_sdk_imports() -> None:
    tree = ast.parse(PHASE1_RUNNER_PATH.read_text(encoding="utf-8"), filename=str(PHASE1_RUNNER_PATH))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] != "oci", f"Forbidden import oci at line {node.lineno}"
        elif isinstance(node, ast.ImportFrom) and node.module:
            assert node.module.split(".")[0] != "oci", f"Forbidden from oci import at line {node.lineno}"


def test_preemptible_only_hard_guards_reject_on_demand(phase1_tmp_dir: Path) -> None:
    with pytest.raises(ValueError, match="preemptible_only=True"):
        build_preemptible_worker_candidates("JkfB:PHX-AD-2", preemptible_only=False)

    infra = _make_infra(phase1_tmp_dir)
    runner = OciCliRunner(dry_run=True)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend.jsonl")
    with pytest.raises(RuntimeError, match="preemptible_only=True"):
        launch_preemptible_phase1_worker(
            WAVE0_P0_SPEC,
            infra=infra,
            oci_runner=runner,
            spend_ledger=ledger,
            cache_dir=phase1_tmp_dir,
            manifest_path=MANIFEST_PATH,
            preemptible_only=False,
        )

    with pytest.raises(RuntimeError, match="preemptible_only=True"):
        start_or_resume_live_phase1(
            infra=infra,
            cache_dir=phase1_tmp_dir,
            manifest_path=MANIFEST_PATH,
            oci_runner=runner,
            spend_ledger=ledger,
            preemptible_only=False,
        )


def test_preemptible_candidates_respect_head_vm_ad1_cap_and_4_rung_ladder() -> None:
    assert MAX_CONCURRENT_PHASE1_WORKERS == 11
    assert len(WAVE1_WORKER_SPECS) == 11
    assert len(RETENTION_AFFINITY_CHAINS) == 11
    assert all(c.preemptible is True for c in select_oci_shape_and_ad())

    # 1 OCPU Head VM active in PHX-AD-1 caps E5.Flex there at 12 OCPUs (1 + 12 == 13)
    active = {("JkfB:PHX-AD-1", "VM.Standard.E5.Flex"): 1}
    cands = build_preemptible_worker_candidates(
        "JkfB:PHX-AD-2",
        active_ocpus_by_ad_shape=active,
        preemptible_only=True,
    )
    # 4 rungs x 3 shapes x 3 ADs = 36 strictly Preemptible candidates
    assert len(cands) == 36
    assert all(c[4] is True for c in cands), "Every candidate must enforce preemptible=True"
    # Rung 1: full-AD Spot
    assert cands[0] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-2", 13, 104, True)
    assert cands[1] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-3", 13, 104, True)
    assert cands[2] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-1", 12, 96, True)
    assert cands[3][0] == "VM.Standard3.Flex"
    assert cands[6][0] == "VM.Standard.E3.Flex"
    # Rung 2 (7 OCPU/56 GB), Rung 3 (4 OCPU/32 GB), Rung 4 (2 OCPU/16 GB)
    assert cands[9] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-2", 7, 56, True)
    assert cands[18] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-2", 4, 32, True)
    assert cands[27] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-2", 2, 16, True)


def test_assert_only_head_is_on_demand_allows_head_and_spots_rejects_compute_od() -> None:
    def fake_ok(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        return _ok_proc(
            json.dumps(
                {
                    "data": [
                        {
                            "id": "ocid1.instance.oc1.phx.head",
                            "display-name": "vardictrust-drain_x86-head",
                            "lifecycle-state": "RUNNING",
                            "shape": "VM.Standard.E5.Flex",
                            "shape-config": {"ocpus": 1.0},
                            "freeform-tags": {"vardictrust_role": "drain_head"},
                            "preemptible-instance-config": None,
                        },
                        {
                            "id": "ocid1.instance.oc1.phx.spot1",
                            "display-name": "vardictrust-p1-w01",
                            "lifecycle-state": "RUNNING",
                            "shape": "VM.Standard.E5.Flex",
                            "shape-config": {"ocpus": 4.0},
                            "freeform-tags": {"vardictrust_role": "phase1_worker"},
                            "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
                        },
                    ]
                }
            )
        )

    audit = assert_only_head_is_on_demand(
        OciCliRunner(subprocess_runner=fake_ok, dry_run=False), "ocid1.compartment.oc1..c"
    )
    assert audit["ok"] is True
    assert audit["head_on_demand"] == 1
    assert audit["preemptible_workers"] == 1

    def fake_violation(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        return _ok_proc(
            json.dumps(
                {
                    "data": [
                        {
                            "id": "ocid1.instance.oc1.phx.badod",
                            "display-name": "vardictrust-p1-rogue-od",
                            "lifecycle-state": "RUNNING",
                            "shape": "VM.Standard.E5.Flex",
                            "shape-config": {"ocpus": 8.0},
                            "freeform-tags": {"vardictrust_role": "phase1_worker"},
                            "preemptible-instance-config": None,
                        }
                    ]
                }
            )
        )

    with pytest.raises(RuntimeError, match="Non-Head On-Demand"):
        assert_only_head_is_on_demand(
            OciCliRunner(subprocess_runner=fake_violation, dry_run=False), "ocid1.compartment.oc1..c"
        )


def test_limit_exceeded_fast_steps_across_spot_rungs_and_preserves_verbatim_message(phase1_tmp_dir: Path) -> None:
    err_exc = RuntimeError(
        'OCI CLI failed (rc=1): ServiceError: {"client_version": "Oracle-PythonSDK/2.195.0", '
        '"code": "LimitExceeded", "logging_tips": "Please run --debug", '
        '"message": "The following service limits were exceeded: standard-trial-core-count = 8", "status": 400}'
    )
    summary = _summarize_oci_service_error(err_exc)
    assert "code=LimitExceeded" in summary
    assert "standard-trial-core-count = 8" in summary

    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    attempted_ocpus: list[int] = []

    def fake_rung_step(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "161.153.9.10", "private-ip": "10.42.1.44"}]}))
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            assert "--preemptible-instance-config" in cmd, "Must stay Preemptible-only across all rungs"
            sc = json.loads(cmd[cmd.index("--shape-config") + 1])
            oc = int(sc["ocpus"])
            attempted_ocpus.append(oc)
            if oc > 4:
                return subprocess.CompletedProcess(
                    args=cmd,
                    returncode=1,
                    stdout="",
                    stderr='ServiceError: {"status": 400, "code": "LimitExceeded", "message": "Requested OCPU exceeds trial cap"}',
                )
            return _ok_proc(json.dumps({"data": {"id": "ocid1.instance.oc1.phx.spot4ocpu"}}))
        if "bv volume create" in joined:
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.vol4ocpu"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps({"data": {"id": "ocid1.volumeattachment.oc1.phx.att4", "device": "/dev/oracleoci/oraclevdb"}})
            )
        return _ok_proc(json.dumps({"data": {}}))

    def fake_ssh(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        if cmd and cmd[0] == "ssh":
            rcmd = cmd[-1]
            if "vardictrust_bootstrap_ok" in rcmd:
                return _ok_proc("done\n")
            if "BIND_MOUNT_OK" in rcmd:
                return _ok_proc("BIND_MOUNT_OK\n")
            if "WORKER_SERVICE_ACTIVE" in rcmd:
                return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    rec = launch_preemptible_phase1_worker(
        WAVE0_P0_SPEC,
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_rung_step, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        rclone_config=rclone_conf,
        preemptible_only=True,
        subprocess_runner=fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True, "remote_mode": "0400"},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    # Fast-stepped directly across descending OCPU tiers 13 -> 10 -> 7 -> 4 (4 probes instead of 19!)
    assert attempted_ocpus == [13, 10, 7, 4]
    assert rec["preemptible"] is True
    assert rec["ocpus"] == 4
    assert rec["memory_gbs"] == 32
    assert rec["discovered_spot_ocpus"] == 4
    assert rec["discovered_spot_mem_gbs"] == 32


# ---------------------------------------------------------------------------
# 2. VM-first, Volume-second placement & zero On-Demand fallback
# ---------------------------------------------------------------------------


def test_vm_first_volume_second_placement_across_phoenix_ads(phase1_tmp_dir: Path) -> None:
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    calls: list[list[str]] = []
    sleeps: list[float] = []
    ssh_cmds: list[str] = []

    def fake_oci_runner(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        calls.append(list(cmd))
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "161.153.9.9", "private-ip": "10.42.1.42"}]}))
        if "compute instance list" in joined:
            return _ok_proc(
                json.dumps(
                    {
                        "data": [
                            {
                                "id": "ocid1.instance.oc1.phx.head1",
                                "lifecycle-state": "RUNNING",
                                "availability-domain": "JkfB:PHX-AD-1",
                                "shape": "VM.Standard.E5.Flex",
                                "shape-config": {"ocpus": 1.0},
                                "freeform-tags": {"vardictrust_role": "drain_head"},
                                "preemptible-instance-config": None,
                            }
                        ]
                    }
                )
            )
        if "compute instance launch" in joined:
            assert "--preemptible-instance-config" in cmd, f"Missing preemptible flag: {cmd}"
            assert "--no-retry" in cmd, f"Missing --no-retry: {cmd}"
            ad_idx = cmd.index("--availability-domain") + 1
            if cmd[ad_idx] == "JkfB:PHX-AD-2":
                return subprocess.CompletedProcess(
                    args=cmd,
                    returncode=1,
                    stdout="",
                    stderr='ServiceError: {"status": 500, "code": "InternalError", "message": "Out of host capacity."}',
                )
            return _ok_proc(json.dumps({"data": {"id": "ocid1.instance.oc1.phx.p0spot1"}}))
        if "bv volume create" in joined:
            ad_idx = cmd.index("--availability-domain") + 1
            assert cmd[ad_idx] == "JkfB:PHX-AD-3", f"Volume must be created in chosen_ad PHX-AD-3, got {cmd[ad_idx]}"
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.p0vol1"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps({"data": {"id": "ocid1.volumeattachment.oc1.phx.att1", "device": "/dev/oracleoci/oraclevdb"}})
            )
        return _ok_proc(json.dumps({"data": {}}))

    def fake_ssh(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        if cmd and cmd[0] == "ssh":
            remote_cmd = cmd[-1]
            ssh_cmds.append(remote_cmd)
            if "cloud-init status" in remote_cmd or "vardictrust_bootstrap_ok" in remote_cmd:
                return _ok_proc("done\n")
            if "BIND_MOUNT_OK" in remote_cmd:
                assert "mkfs.ext4" in remote_cmd
                return _ok_proc("BIND_MOUNT_OK\n")
            if "WORKER_SERVICE_ACTIVE" in remote_cmd:
                return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=fake_oci_runner, dry_run=False)
    rec = launch_preemptible_phase1_worker(
        WAVE0_P0_SPEC,
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        rclone_config=rclone_conf,
        preemptible_only=True,
        subprocess_runner=fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True, "remote_mode": "0400"},
        sleep_fn=lambda s: sleeps.append(float(s)),
        monotonic_fn=lambda: 100.0,
    )

    assert rec["preemptible"] is True
    assert rec["availability_domain"] == "JkfB:PHX-AD-3"
    assert rec["shape"] == "VM.Standard.E5.Flex"
    assert rec["ocpus"] == 13
    assert rec["reused_existing_volume"] is False
    assert PHASE1_INTER_CANDIDATE_SLEEP_SEC in sleeps

    # Verify ordering: second launch (AD-3) completed BEFORE bv volume create
    launch_indices = [i for i, c in enumerate(calls) if "launch" in c]
    vol_indices = [i for i, c in enumerate(calls) if "volume" in c and "create" in c]
    assert len(launch_indices) == 2
    assert len(vol_indices) == 1
    assert vol_indices[0] > launch_indices[-1]


def test_all_preemptible_exhausted_never_falls_back_to_on_demand(phase1_tmp_dir: Path) -> None:
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend.jsonl", max_budget_usd=240.0)
    launch_calls: list[list[str]] = []
    vol_calls: list[list[str]] = []

    def fake_all_500(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            assert "--preemptible-instance-config" in cmd, "Must NEVER attempt On-Demand launch"
            launch_calls.append(list(cmd))
            return subprocess.CompletedProcess(
                args=cmd,
                returncode=1,
                stdout="",
                stderr='ServiceError: {"status": 500, "code": "InternalError", "message": "Out of host capacity."}',
            )
        if "bv volume create" in joined:
            vol_calls.append(list(cmd))
        return _ok_proc(json.dumps({"data": {}}))

    runner = OciCliRunner(subprocess_runner=fake_all_500, dry_run=False)
    with pytest.raises(RuntimeError, match=r"All Preemptible candidates failed.*0 volumes created"):
        launch_preemptible_phase1_worker(
            WAVE0_P0_SPEC,
            infra=infra,
            oci_runner=runner,
            spend_ledger=ledger,
            cache_dir=phase1_tmp_dir,
            manifest_path=MANIFEST_PATH,
            preemptible_only=True,
            sleep_fn=lambda _s: None,
        )
    assert len(launch_calls) == 27  # 3 RAM-safe rungs (>=32 GB) x 3 shapes x 3 ADs (16 GB rung excluded)
    assert vol_calls == [], "Zero Block Volumes may be created when all Preemptible probes fail"


# ---------------------------------------------------------------------------
# 3. Preemption eviction recovery (re-attach existing volume, format_ext4=False)
# ---------------------------------------------------------------------------


def test_supervise_phase1_once_recovers_preempted_worker_without_reformatting(phase1_tmp_dir: Path) -> None:
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.head1",
                "availability_domain": "JkfB:PHX-AD-1",
                "public_ip": "161.153.3.8",
                "private_ip": "10.42.1.18",
            },
            "workers": {
                "p0_bootstrap": {
                    "worker_id": "p0_bootstrap",
                    "wave": 0,
                    "pods": ["P0"],
                    "instance_ocid": "ocid1.instance.oc1.phx.evicted1",
                    "volume_ocid": "ocid1.volume.oc1.phx.survivingvol1",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.oldatt1",
                    "availability_domain": "JkfB:PHX-AD-2",
                    "shape": "VM.Standard.E5.Flex",
                    "public_ip": "161.153.8.8",
                    "private_ip": "10.42.1.30",
                    "state": "RUNNING",
                    "preemptible": True,
                    "preemption_recoveries": 0,
                }
            },
        },
    )

    vpu_updates: list[int] = []
    vol_creates: list[list[str]] = []
    bind_scripts: list[str] = []

    def fake_oci(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "TERMINATED"}}))
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume update" in joined:
            vpu_updates.append(int(cmd[cmd.index("--vpus-per-gb") + 1]))
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.survivingvol1"}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        if "bv volume create" in joined:
            vol_creates.append(list(cmd))
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.unexpected"}}))
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "161.153.8.9", "private-ip": "10.42.1.31"}]}))
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            assert "--preemptible-instance-config" in cmd
            assert cmd[cmd.index("--availability-domain") + 1] == "JkfB:PHX-AD-2"
            return _ok_proc(json.dumps({"data": {"id": "ocid1.instance.oc1.phx.recovered2"}}))
        if "volume-attachment attach" in joined:
            assert cmd[cmd.index("--volume-id") + 1] == "ocid1.volume.oc1.phx.survivingvol1"
            return _ok_proc(
                json.dumps({"data": {"id": "ocid1.volumeattachment.oc1.phx.newatt2", "device": "/dev/oracleoci/oraclevdb"}})
            )
        return _ok_proc(json.dumps({"data": {}}))

    def fake_ssh(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        if cmd and cmd[0] == "ssh":
            remote_cmd = cmd[-1]
            if "BIND_MOUNT_OK" in remote_cmd:
                bind_scripts.append(remote_cmd)
                return _ok_proc("BIND_MOUNT_OK\n")
            if "vardictrust_bootstrap_ok" in remote_cmd:
                return _ok_proc("done\n")
            if "WORKER_SERVICE_ACTIVE" in remote_cmd:
                return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    rep = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        preemptible_only=True,
        subprocess_runner=fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True, "remote_mode": "0400"},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )

    assert rep["ok"] is True
    assert "preempted_recovery:p0_bootstrap" in rep["actions"]
    assert any(a.startswith("recovered_preemptible_worker:p0_bootstrap:ocid1.instance.oc1.phx.recovered2") for a in rep["actions"])
    assert vpu_updates == [0, 20], f"Expected 20->0 downgrade then 0->20 upgrade, got {vpu_updates}"
    assert vol_creates == [], "Recovery must reuse surviving volume without creating a new one"
    assert len(bind_scripts) == 1
    assert "mkfs.ext4" not in bind_scripts[0], "Recovery bind-mount MUST NOT reformat surviving Block Volume!"

    reloaded = json.loads(state_p.read_text(encoding="utf-8"))
    w = reloaded["workers"]["p0_bootstrap"]
    assert w["instance_ocid"] == "ocid1.instance.oc1.phx.recovered2"
    assert w["volume_ocid"] == "ocid1.volume.oc1.phx.survivingvol1"
    assert w["reused_existing_volume"] is True
    assert w["preemption_recoveries"] == 1


# ---------------------------------------------------------------------------
# 4. Real-data remapped manifest & worker scripts
# ---------------------------------------------------------------------------


def test_build_oci_remapped_manifest_real_manifest_and_scripts(phase1_tmp_dir: Path) -> None:
    # Stage one non-retained P1 CRAM+CRAI AND one P1->P2 retained CRAM+CRAI locally
    raw_mf = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    p1_non_retained = [
        it
        for it in raw_mf["items"]
        if it.get("pod_id") == "P1"
        and str(it.get("retain_until_pod") or "P1") == "P1"
        and str(it.get("dest", "")).endswith(".cram")
    ]
    p1_retained_for_p2 = [
        it
        for it in raw_mf["items"]
        if it.get("pod_id") == "P1" and str(it.get("retain_until_pod") or "P1") == "P2"
    ]
    assert p1_non_retained and p1_retained_for_p2
    staged_item = p1_non_retained[0]
    retained_item = p1_retained_for_p2[0]
    for it in (staged_item, retained_item):
        staged_p = phase1_tmp_dir / "prestage" / str(it["dest"])
        staged_p.parent.mkdir(parents=True, exist_ok=True)
        staged_p.write_bytes(b"CRAM_PLACEHOLDER")
        if staged_p.name.endswith(".cram"):
            Path(f"{staged_p}.crai").write_bytes(b"CRAI_PLACEHOLDER")

    remapped = build_oci_remapped_manifest(
        MANIFEST_PATH,
        pending_p1_only=True,
        local_cache_dir_for_p1=phase1_tmp_dir,
    )
    assert remapped["min_free_gb"] == 25.0
    assert "blackout_window_local" not in remapped
    for ref_cfg in remapped["references"].values():
        assert "scratch/g4" not in str(ref_cfg.get("bwa_prefix") or "")
        assert "scratch/g4" not in str(ref_cfg.get("fasta_path") or "")

    items_by_id = {it["id"]: it for it in remapped["items"]}
    assert staged_item["id"] not in items_by_id, "Already-staged non-retained P1 CRAM+CRAI must be skipped"
    assert retained_item["id"] in items_by_id, "P1->P2 retained item MUST be preserved for w01_pilot P2/P3!"
    assert items_by_id["P0_HG002_CMRG_bed"]["transform_recipe"] == "STATIC_DOWNLOAD"
    assert items_by_id["P0_HG002_CMRG_bed"]["urls"] == []
    assert "source_path" not in items_by_id["P0_HG002_CMRG_bed"]
    assert items_by_id["P3_C08D4_HG002_2x250_bam"]["transform_recipe"] == "STATIC_DOWNLOAD"
    assert any("giab.s3.amazonaws.com" in u for u in items_by_id["P3_C08D4_HG002_2x250_bam"]["urls"])

    # Verify rendered bash scripts syntax & flags
    p0_sh = _render_p0_bootstrap_worker_script("vardictrust_gdrive", "clinical-v2-study")
    assert "--min-free-gb 20" in p0_sh
    assert "_resolve_downloaded_d1vd1_fasta" in p0_sh
    assert "$REF_DIR/.ext_d1_fa" in p0_sh
    assert "shutil.move" in p0_sh
    assert REF_PROVENANCE["GRCh38_GIABv3"]["fasta_gz_urls"][0] in p0_sh
    assert "GIAB_DL_OK=1" in p0_sh
    assert "RTG_TALKBACK=false" in p0_sh
    for wspec in WAVE1_WORKER_SPECS:
        w_sh = _render_chain_worker_script(wspec, "vardictrust_gdrive", "clinical-v2-study")
        assert "--min-free-gb 20" in w_sh
        assert "RTG_TALKBACK=false" in w_sh
        syn = subprocess.run(["bash", "-n"], input=w_sh, text=True, capture_output=True, check=False)
        assert syn.returncode == 0, f"bash -n failed for {wspec.worker_id}: {syn.stderr}"

    syn_p0 = subprocess.run(["bash", "-n"], input=p0_sh, text=True, capture_output=True, check=False)
    assert syn_p0.returncode == 0, f"bash -n failed for p0_bootstrap: {syn_p0.stderr}"

    bind_fmt = _build_bind_mount_volume_script("p0_bootstrap", "/dev/oracleoci/oraclevdb", format_ext4=True)
    bind_nofmt = _build_bind_mount_volume_script("p0_bootstrap", "/dev/oracleoci/oraclevdb", format_ext4=False)
    assert "mkfs.ext4" in bind_fmt
    assert "mkfs.ext4" not in bind_nofmt


# ---------------------------------------------------------------------------
# 5. HP-14 provenance -> assert_pilot_gate_g_locked & multi-VM OAuth push
# ---------------------------------------------------------------------------


def test_hp14_perf_budget_receipt_passes_assert_pilot_gate_g_locked(phase1_tmp_dir: Path) -> None:
    fake_bin = phase1_tmp_dir / "vardictrust_test_bin"
    fake_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    fake_bin.chmod(0o755)

    res = _evaluate_hp14_perf_budget(
        entry={"id": "HP-14", "title": "Issue #185 perf budget", "default_params": {"tolerance_pct": 10.0}},
        probe_data={
            "workloads": [
                {
                    "name": "issue185_colo829_s3_live",
                    "baseline_wall_s": 1.000,
                    "baseline_rss_kb": 40000,
                    "candidate_wall_s": 1.012,
                    "candidate_rss_kb": 40200,
                    "baseline_exit": 0,
                    "candidate_exit": 0,
                    "result": "PASS",
                    "provenance": "live_vardictrust_binary",
                }
            ]
        },
        cache_dir=phase1_tmp_dir,
        out_dir=phase1_tmp_dir / "gate_g_out",
        bin_path=fake_bin,
        repo_root=REPO_ROOT,
        tolerance_pct=10.0,
    )
    assert res.status == "PASS"

    receipt = json.loads((phase1_tmp_dir / "perf_budget_issue185" / "perf_budget_result.json").read_text(encoding="utf-8"))
    assert receipt["perf_budget_passed"] is True
    assert receipt["provenance"] == "live_vardictrust_binary"
    assert receipt["gate_g_bin"] == str(fake_bin)

    ledger = CheckpointLedger(phase1_tmp_dir / "runs" / "v1.3.x-baseline" / "checkpoint_ledger.jsonl")
    for p in PILOT_PODS:
        record_pod_completed(ledger, p)
        record_pod_harvested(ledger, p)
    lock_doc = assert_pilot_gate_g_locked(phase1_tmp_dir, ledger)
    assert lock_doc["locked"] is True


def test_oci_vm_bootstrap_cli_fans_out_oauth_to_active_phase1_workers(
    phase1_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    ssh_identity_path = phase1_tmp_dir / "oci_vm_ed25519"
    ssh_identity_path.write_text("dummy\n", encoding="utf-8")
    conf_p = phase1_tmp_dir / "rclone.conf"
    conf_p.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "RUNNING", "public_ip": "161.153.10.1"},
                "w1_pilot": {"worker_id": "w1_pilot", "state": "BOOTSTRAPPING", "public_ip": "161.153.10.2"},
                "done_w": {"worker_id": "done_w", "state": "COMPLETED", "public_ip": "161.153.10.3"},
                "dup_head": {"worker_id": "dup_head", "state": "RUNNING", "public_ip": "161.153.3.8"},
            }
        },
    )

    pushed: list[tuple[str, bool]] = []

    def fake_push(vm_ip: str, _ssh_identity: Any, _rclone_conf: Any, **kwargs: Any) -> dict[str, Any]:
        pushed.append((str(vm_ip), bool(kwargs.get("refresh_first"))))
        return {"ok": True, "vm_ip": str(vm_ip), "remote_mode": "0400"}

    monkeypatch.setattr("lib.oci_vm_bootstrap.push_rclone_conf_and_ledgers_to_vm_tmpfs", fake_push)
    rc = bootstrap_cli_main(
        [
            "--vm-ip",
            "161.153.3.8",
            "--ssh-key",
            str(ssh_identity_path),
            "--rclone-conf",
            str(conf_p),
            "--cache-dir",
            str(phase1_tmp_dir),
            "--phase1-state-file",
            str(state_p),
        ]
    )
    assert rc == 0
    assert pushed == [
        ("161.153.3.8", True),
        ("161.153.10.1", False),
        ("161.153.10.2", False),
    ]
    out = json.loads(capsys.readouterr().out)
    assert len(out["worker_pushes"]) == 2
    assert all(w["ok"] is True for w in out["worker_pushes"])


def test_supervise_phase1_once_terminates_and_parks_0vpu_on_remote_worker_failed(phase1_tmp_dir: Path) -> None:
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend.jsonl", max_budget_usd=240.0)
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "workers": {
                "p0_bootstrap": {
                    "worker_id": "p0_bootstrap",
                    "wave": 0,
                    "pods": ["P0"],
                    "instance_ocid": "ocid1.instance.oc1.phx.failedspot1",
                    "volume_ocid": "ocid1.volume.oc1.phx.failedvol1",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.failedatt1",
                    "availability_domain": "JkfB:PHX-AD-2",
                    "shape": "VM.Standard3.Flex",
                    "public_ip": "129.146.23.41",
                    "private_ip": "10.42.1.154",
                    "state": "RUNNING",
                    "preemptible": True,
                }
            },
        },
    )

    terminated: list[str] = []
    vpus: list[int] = []

    def fake_oci(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance get" in joined:
            lc = "TERMINATED" if terminated else "RUNNING"
            return _ok_proc(json.dumps({"data": {"lifecycle-state": lc}}))
        if "compute instance terminate" in joined:
            assert "--preserve-boot-volume" in cmd and "false" in cmd
            terminated.append(cmd[cmd.index("--instance-id") + 1])
            return _ok_proc(json.dumps({"data": {}}))
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume update" in joined:
            vpus.append(int(cmd[cmd.index("--vpus-per-gb") + 1]))
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.failedvol1"}}))
        return _ok_proc(json.dumps({"data": {}}))

    def fake_ssh(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        return _ok_proc(json.dumps({"worker_id": "p0_bootstrap", "state": "FAILED", "detail": "exit_code=1"}))

    rep = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        subprocess_runner=fake_ssh,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep["ok"] is True
    assert "failed_and_terminated_0vpu:p0_bootstrap:exit_code=1" in rep["actions"]
    assert terminated == ["ocid1.instance.oc1.phx.failedspot1"]
    assert vpus == [0]
    reloaded = json.loads(state_p.read_text(encoding="utf-8"))
    assert reloaded["workers"]["p0_bootstrap"]["state"] == "FAILED"
    assert reloaded["workers"]["p0_bootstrap"]["last_error"] == "exit_code=1"


def test_soc_ram_floors_payg_cap_ttl_and_auto_head_teardown(phase1_tmp_dir: Path) -> None:
    from lib.oci_phase1_runner import DISCOVERED_SPOT_CAP_TTL_SEC, _active_discovered_spot_cap

    # (a) Unseen SoC workers (w04_soc_p6, w05_soc_p7) enforce min_ram_gbs=56 & preferred_ram_gbs=128
    soc_specs = {s.worker_id: s for s in WAVE1_WORKER_SPECS if s.unseen_soc}
    assert set(soc_specs) == {"w04_soc_p6", "w05_soc_p7"}
    for spec in soc_specs.values():
        assert spec.min_ram_gbs == 56
        assert spec.preferred_ram_gbs == 128
        cands = build_preemptible_worker_candidates(
            spec.preferred_ad,
            min_ram_gbs=spec.preferred_ram_gbs,
            hard_min_ram_gbs=spec.min_ram_gbs,
        )
        assert cands and all(mem >= 56 for _sh, _ad, _oc, mem, _pr in cands)
        assert cands[0][2] >= 10 and cands[0][3] == 128

    # (b) discovered_spot_cap expires cleanly after 30m TTL so PAYG upgrade auto-unlocks full Rung 1
    fresh = _active_discovered_spot_cap(
        {"max_ocpus": 7, "max_mem_gbs": 56, "discovered_at_epoch": 1000.0},
        now_epoch=1000.0 + DISCOVERED_SPOT_CAP_TTL_SEC - 10.0,
    )
    assert fresh == {"max_ocpus": 7, "max_mem_gbs": 56}
    expired = _active_discovered_spot_cap(
        {"max_ocpus": 7, "max_mem_gbs": 56, "discovered_at_epoch": 1000.0},
        now_epoch=1000.0 + DISCOVERED_SPOT_CAP_TTL_SEC + 1.0,
    )
    assert expired == {}
    legacy_no_ts = _active_discovered_spot_cap({"max_ocpus": 7, "max_mem_gbs": 56}, now_epoch=2000.0)
    assert legacy_no_ts == {}

    # (c) Auto-terminates On-Demand Head VM once global_plane2a_done + all Wave-1 HANDED_OFF + 0 staging vols
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_head_td.jsonl", max_budget_usd=240.0)
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    all_done_workers = {
        "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED"},
        **{s.worker_id: {"worker_id": s.worker_id, "state": "HANDED_OFF"} for s in WAVE1_WORKER_SPECS},
    }
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "global_plane2a_done": True,
            "head": {"instance_ocid": "ocid1.instance.oc1.phx.headod1", "state": "RUNNING"},
            "workers": all_done_workers,
        },
    )
    terminated_heads: list[str] = []

    def fake_oci(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance terminate" in joined:
            terminated_heads.append(cmd[cmd.index("--instance-id") + 1])
            return _ok_proc(json.dumps({"data": {}}))
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "TERMINATED"}}))
        return _ok_proc(json.dumps({"data": {}}))

    rep = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep["ok"] is True
    assert "auto_terminated_on_demand_head_zero_burn" in rep["actions"]
    assert terminated_heads == ["ocid1.instance.oc1.phx.headod1"]
    reloaded = json.loads(state_p.read_text(encoding="utf-8"))
    assert reloaded["head"]["state"] == "TERMINATED"

