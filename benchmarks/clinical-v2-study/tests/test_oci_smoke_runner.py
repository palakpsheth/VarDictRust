#!/usr/bin/env python3
"""
Unit & mocked end-to-end tests for `lib/oci_smoke_runner.py` (`smoke-live` pre-burst gate):
1. Zero top-level `import oci` SDK dependency (AST check).
2. Stage S0 idempotent intra-VCN TCP 22 security-list rule addition preserving existing rules
   without null JSON fields.
3. Real git-tracked `VarDictJava` `172T_S8` + `hs38DH.fa` CRAM 3.1 + `.crai` + `@SQ M5` helper
   verified via live `samtools` and `validate_sq_m5_preflight`.
4. Full mocked Stage S0 -> S1 -> S2 happy path (`E5.Flex` fallback, `PAUSED_OAUTH_WAIT` fault
   injection + resume, Instance-Principal `vt-clinical-v2-free` Object Storage put/head/delete,
   `2 OCPU / 16 GB` Preemptible `preserveBootVolume=false` canary, `50 GB @ 20->0 VPU` handoff,
   Instance-Principal self-termination, `_oci_smoke/` Drive verification + cleanup, `--keep-head`,
   and `OciSpendLedger` recording).
5. Fail-closed `finally:` cleanup on mid-Stage-S2 failure (reaps worker + detaches/deletes 50 GB
   volume while keeping verified S1 Head VM) AND mid-Stage-S1 failure (reaps unverified Head VM
   even when `keep_head=True`).

# Real-data provenance:
# - VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/172T_S8.final.chr1_sliced_SOOBE.bam
# - VarDictJava/testdata/fastas/hs38DH.fa
# - golden/vardict.simple.vcf
# - benchmarks/clinical-v2-study/config/plane0_pods_manifest.json
"""

from __future__ import annotations

import ast
import json
import os
from pathlib import Path
import shutil
import subprocess
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR, REPO_ROOT, STUDY_DIR
from lib.cohort_stager import validate_sq_m5_preflight
from lib.oci_control_plane import OciCliRunner, OciInfraManifest, OciSpendLedger
from lib.oci_smoke_runner import (
    DEFAULT_SMOKE_OBJECT_STORAGE_BUCKET,
    DEFAULT_SMOKE_OBJECT_STORAGE_NAMESPACE,
    SMOKE_MAX_BUDGET_USD,
    _render_fail_closed_binary_checks,
    ensure_intra_vcn_ssh_ingress,
    prepare_real_172t_smoke_inputs,
    resolve_object_storage_config,
    run_oci_live_smoke_suite,
)

SAMTOOLS_BIN = Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "samtools"


@pytest.fixture
def oci_tmp_dir() -> Path:
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_oci_smoke_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def _make_infra_manifest(tmp_dir: Path, *, default_sl: str = "ocid1.securitylist.oc1.phx.smokesl01") -> OciInfraManifest:
    ssh_priv = tmp_dir / "oci_vm_ed25519"
    ssh_pub = tmp_dir / "oci_vm_ed25519.pub"
    ssh_priv.write_text("DUMMY_SSH_KEY_PATH_PLACEHOLDER\n", encoding="utf-8")
    ssh_pub.write_text("ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAIDUMMYPLACEHOLDER smoke@test\n", encoding="utf-8")
    os.chmod(ssh_priv, 0o600)
    os.chmod(ssh_pub, 0o644)
    return OciInfraManifest(
        tenancy_name="smoketenancy",
        tenancy_ocid="ocid1.tenancy.oc1..smoketenancy01",
        user_ocid="ocid1.user.oc1..smokeuser01",
        region="us-phoenix-1",
        availability_domains=("JkfB:PHX-AD-1", "JkfB:PHX-AD-2", "JkfB:PHX-AD-3"),
        compartment_ocid="ocid1.compartment.oc1..smokecomp01",
        vcn_ocid="ocid1.vcn.oc1.phx.smokevcn01",
        public_subnet_ocid="ocid1.subnet.oc1.phx.smokesubnet01",
        budget_ocid="ocid1.budget.oc1.phx.smokebudget01",
        ssh_private_key_path=ssh_priv,
        ssh_public_key_path=ssh_pub,
        vcn_cidr="10.42.0.0/16",
        public_subnet_cidr="10.42.1.0/24",
        default_security_list_ocid=default_sl,
    )


def _write_dummy_rclone_conf(tmp_dir: Path) -> Path:
    conf_dir = tmp_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    conf_p = conf_dir / "rclone.conf"
    conf_p.write_text("[vardictrust_gdrive]\ntype = drive\nscope = drive\n", encoding="utf-8")
    os.chmod(conf_p, 0o600)
    return conf_p


def test_zero_top_level_oci_sdk_import_smoke_runner() -> None:
    src_path = STUDY_DIR / "lib" / "oci_smoke_runner.py"
    assert src_path.is_file()
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name != "oci" and not alias.name.startswith("oci."), f"Forbidden import {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            assert mod != "oci" and not mod.startswith("oci."), f"Forbidden from {mod} import"


def test_resolve_object_storage_config_reads_bootstrap_state_and_defaults(oci_tmp_dir: Path) -> None:
    bkt, ns = resolve_object_storage_config(oci_tmp_dir)
    assert bkt == DEFAULT_SMOKE_OBJECT_STORAGE_BUCKET
    assert ns == DEFAULT_SMOKE_OBJECT_STORAGE_NAMESPACE

    state_p = oci_tmp_dir / "xdg_config" / "oci" / "bootstrap_state.json"
    state_p.parent.mkdir(parents=True, exist_ok=True)
    state_p.write_text(
        json.dumps({"object_storage_bucket": "custom-free-bkt", "object_storage_namespace": "customns"}),
        encoding="utf-8",
    )
    assert resolve_object_storage_config(oci_tmp_dir) == ("custom-free-bkt", "customns")
    assert resolve_object_storage_config(oci_tmp_dir, bucket="override-bkt", namespace="overridens") == (
        "override-bkt",
        "overridens",
    )


def test_stage_s0_intra_vcn_ssh_ingress_adds_rule_once_and_preserves_existing(oci_tmp_dir: Path) -> None:
    infra = _make_infra_manifest(oci_tmp_dir)
    initial_rules = [
        {
            "description": "Home SSH",
            "icmp-options": None,
            "is-stateless": False,
            "protocol": "6",
            "source": "203.0.113.10/32",
            "source-type": "CIDR_BLOCK",
            "tcp-options": {
                "destination-port-range": {"max": 22, "min": 22},
                "source-port-range": None,
            },
            "udp-options": None,
        },
        {
            "description": "Path MTU ICMP",
            "icmp-options": {"code": 4, "type": 3},
            "is-stateless": False,
            "protocol": "1",
            "source": "0.0.0.0/0",
            "source-type": "CIDR_BLOCK",
            "tcp-options": None,
            "udp-options": None,
        },
    ]

    class _SecListRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=False)
            self.rules: list[dict] = list(initial_rules)
            self.update_payloads: list[list[dict]] = []

        def run_json(self, args, **kw):
            if args[:3] == ["network", "security-list", "get"]:
                return {"data": {"id": infra.default_security_list_ocid, "ingress-security-rules": list(self.rules)}}
            if args[:3] == ["network", "security-list", "update"]:
                assert "--force" in args
                idx = args.index("--ingress-security-rules")
                payload = json.loads(args[idx + 1])
                self.update_payloads.append(payload)
                self.rules = payload
                return {"data": {"id": infra.default_security_list_ocid, "ingress-security-rules": payload}}
            raise AssertionError(f"Unexpected OCI call: {args}")

    runner = _SecListRunner()
    r1 = ensure_intra_vcn_ssh_ingress(runner, infra, dry_run=False)
    assert r1.ok is True
    assert r1.rule_already_present is False
    assert r1.rule_added is True
    assert r1.total_ingress_rules == 3
    assert len(runner.update_payloads) == 1

    # Existing rules preserved cleanly with zero None/null keys
    updated = runner.update_payloads[0]
    assert updated[0]["source"] == "203.0.113.10/32"
    assert updated[0]["tcpOptions"] == {"destinationPortRange": {"min": 22, "max": 22}}
    assert "icmpOptions" not in updated[0] and "udpOptions" not in updated[0]
    assert updated[1]["protocol"] == "1"
    assert updated[1]["icmpOptions"] == {"type": 3, "code": 4}
    assert updated[2]["source"] == "10.42.0.0/16"
    assert updated[2]["protocol"] == "6"
    assert updated[2]["tcpOptions"] == {"destinationPortRange": {"min": 22, "max": 22}}

    # Second call is idempotent (zero update calls)
    r2 = ensure_intra_vcn_ssh_ingress(runner, infra, dry_run=False)
    assert r2.ok is True
    assert r2.rule_already_present is True
    assert r2.rule_added is False
    assert r2.total_ingress_rules == 3
    assert len(runner.update_payloads) == 1


def test_prepare_real_172t_smoke_inputs_and_cram_sq_m5(oci_tmp_dir: Path) -> None:
    assert SAMTOOLS_BIN.is_file(), f"Missing real samtools: {SAMTOOLS_BIN}"
    out_dir = oci_tmp_dir / "real_172t"
    info = prepare_real_172t_smoke_inputs(out_dir, samtools_bin=SAMTOOLS_BIN, repo_root=REPO_ROOT)
    assert info["read_count"] >= 100
    assert len(info["m5_contig_1"]) == 32
    assert Path(info["ref_fa"]).is_file()
    assert Path(info["fai_path"]).is_file()
    assert Path(info["dict_path"]).is_file()
    assert Path(info["sam_path"]).is_file()

    cram_p = out_dir / "172T_S8.final.cram"
    crai_p = out_dir / "172T_S8.final.cram.crai"
    subprocess.check_call(
        [
            str(SAMTOOLS_BIN),
            "sort",
            "-O",
            "cram,version=3.1",
            "--reference",
            str(info["ref_fa"]),
            "--write-index",
            "-o",
            f"{cram_p}##idx##{crai_p}",
            str(info["sam_path"]),
        ]
    )
    assert cram_p.is_file() and cram_p.stat().st_size > 0
    assert crai_p.is_file() and crai_p.stat().st_size > 0
    env = dict(os.environ)
    env["PATH"] = f"{SAMTOOLS_BIN.parent}:{env.get('PATH', '')}"
    env["REF_PATH"] = str(out_dir)
    validate_sq_m5_preflight(cram_p, {"1": info["m5_contig_1"]}, env=env)


class _FakeSmokeOciRunner(OciCliRunner):
    """Stateful fake OCI CLI runner simulating VCN, capacity report, VMs, VNICs, BV, and attachments."""

    def __init__(self, *, sl_ocid: str) -> None:
        super().__init__(dry_run=False)
        self.sl_ocid = sl_ocid
        self.calls: list[list[str]] = []
        self.ingress_rules: list[dict] = [
            {
                "is-stateless": False,
                "protocol": "6",
                "source": "203.0.113.10/32",
                "source-type": "CIDR_BLOCK",
                "tcp-options": {"destination-port-range": {"min": 22, "max": 22}},
            }
        ]
        self.instances: dict[str, dict] = {}
        self.volumes: dict[str, dict] = {}
        self.attachments: dict[str, dict] = {}
        self.boot_volumes: dict[str, dict] = {}
        self.boot_attachments: dict[str, dict] = {}
        self.launch_args_by_id: dict[str, list[str]] = {}

    def mark_worker_self_terminated(self, worker_ocid: str) -> None:
        if worker_ocid in self.instances:
            self.instances[worker_ocid]["lifecycle-state"] = "TERMINATED"
        for att in self.attachments.values():
            if att["instance-id"] == worker_ocid:
                att["lifecycle-state"] = "DETACHED"
        for bv_id, bv in self.boot_volumes.items():
            if bv.get("_owner_instance") == worker_ocid:
                bv["lifecycle-state"] = "TERMINATED"
        for ba in self.boot_attachments.values():
            if ba["instance-id"] == worker_ocid:
                ba["lifecycle-state"] = "DETACHED"

    def run_json(self, args, **kw):
        cmd = [str(a) for a in args]
        self.calls.append(cmd)

        if cmd[:3] == ["network", "security-list", "get"]:
            return {"data": {"id": self.sl_ocid, "ingress-security-rules": list(self.ingress_rules)}}
        if cmd[:3] == ["network", "security-list", "update"]:
            idx = cmd.index("--ingress-security-rules")
            self.ingress_rules = json.loads(cmd[idx + 1])
            return {"data": {"id": self.sl_ocid, "ingress-security-rules": self.ingress_rules}}

        if cmd[:3] == ["compute", "compute-capacity-report", "create"]:
            return {
                "data": {
                    "shape-availabilities": [
                        {
                            "instance-shape": "VM.Standard.A1.Flex",
                            "instance-shape-config": {"ocpus": 2.0, "memory-in-gbs": 12.0},
                            "availability-status": "OUT_OF_HOST_CAPACITY",
                        },
                        {
                            "instance-shape": "VM.Standard.A1.Flex",
                            "instance-shape-config": {"ocpus": 1.0, "memory-in-gbs": 6.0},
                            "availability-status": "OUT_OF_HOST_CAPACITY",
                        },
                        {
                            "instance-shape": "VM.Standard.E5.Flex",
                            "instance-shape-config": {"ocpus": 1.0, "memory-in-gbs": 4.0},
                            "availability-status": "AVAILABLE",
                        },
                    ]
                }
            }

        if cmd[:3] == ["compute", "instance", "list"]:
            return {"data": list(self.instances.values())}

        if cmd[:3] == ["compute", "instance", "launch"]:
            tags = json.loads(cmd[cmd.index("--freeform-tags") + 1])
            role = tags.get("vardictrust_role", "")
            inst_id = (
                "ocid1.instance.oc1.phx.smokehead01"
                if role == "drain_head"
                else "ocid1.instance.oc1.phx.smokeworker01"
            )
            ad = cmd[cmd.index("--availability-domain") + 1]
            shape = cmd[cmd.index("--shape") + 1]
            scfg = json.loads(cmd[cmd.index("--shape-config") + 1])
            self.instances[inst_id] = {
                "id": inst_id,
                "availability-domain": ad,
                "shape": shape,
                "shape-config": {"ocpus": scfg["ocpus"], "memory-in-gbs": scfg["memoryInGBs"]},
                "lifecycle-state": "RUNNING",
                "freeform-tags": tags,
            }
            self.launch_args_by_id[inst_id] = cmd
            bv_id = f"ocid1.bootvolume.oc1.phx.{role}"
            self.boot_volumes[bv_id] = {
                "id": bv_id,
                "lifecycle-state": "AVAILABLE",
                "_owner_instance": inst_id,
            }
            self.boot_attachments[f"att-{bv_id}"] = {
                "id": f"att-{bv_id}",
                "boot-volume-id": bv_id,
                "instance-id": inst_id,
                "lifecycle-state": "ATTACHED",
            }
            return {"data": self.instances[inst_id]}

        if cmd[:3] == ["compute", "instance", "list-vnics"]:
            inst_id = cmd[cmd.index("--instance-id") + 1]
            if inst_id.endswith("smokehead01"):
                return {"data": [{"is-primary": True, "public-ip": "198.51.100.10", "private-ip": "10.42.1.10"}]}
            return {"data": [{"is-primary": True, "public-ip": "198.51.100.20", "private-ip": "10.42.1.20"}]}

        if cmd[:3] == ["compute", "instance", "get"]:
            inst_id = cmd[cmd.index("--instance-id") + 1]
            return {"data": self.instances[inst_id]}

        if cmd[:3] == ["compute", "instance", "terminate"]:
            inst_id = cmd[cmd.index("--instance-id") + 1]
            assert "--preserve-boot-volume" in cmd and cmd[cmd.index("--preserve-boot-volume") + 1] == "false"
            assert "--force" in cmd
            assert "--wait-for-state" not in cmd
            self.mark_worker_self_terminated(inst_id)
            return {"data": []}

        if cmd[:3] == ["bv", "volume", "create"]:
            vol_id = "ocid1.volume.oc1.phx.smokevol01"
            tags = json.loads(cmd[cmd.index("--freeform-tags") + 1])
            self.volumes[vol_id] = {
                "id": vol_id,
                "lifecycle-state": "AVAILABLE",
                "vpus-per-gb": int(cmd[cmd.index("--vpus-per-gb") + 1]),
                "size-in-gbs": int(cmd[cmd.index("--size-in-gbs") + 1]),
                "freeform-tags": tags,
            }
            return {"data": self.volumes[vol_id]}

        if cmd[:3] == ["bv", "volume", "update"]:
            vol_id = cmd[cmd.index("--volume-id") + 1]
            self.volumes[vol_id]["vpus-per-gb"] = int(cmd[cmd.index("--vpus-per-gb") + 1])
            return {"data": self.volumes[vol_id]}

        if cmd[:3] == ["bv", "volume", "get"]:
            vol_id = cmd[cmd.index("--volume-id") + 1]
            return {"data": self.volumes[vol_id]}

        if cmd[:3] == ["bv", "volume", "delete"]:
            vol_id = cmd[cmd.index("--volume-id") + 1]
            assert "--force" in cmd
            self.volumes[vol_id]["lifecycle-state"] = "TERMINATED"
            return {"data": {}}

        if cmd[:3] == ["bv", "volume", "list"]:
            return {"data": list(self.volumes.values())}

        if cmd[:3] == ["compute", "volume-attachment", "attach-paravirtualized-volume"]:
            inst_id = cmd[cmd.index("--instance-id") + 1]
            vol_id = cmd[cmd.index("--volume-id") + 1]
            att_id = f"ocid1.volumeattachment.oc1.phx.att{len(self.attachments) + 1}"
            self.attachments[att_id] = {
                "id": att_id,
                "instance-id": inst_id,
                "volume-id": vol_id,
                "device": "/dev/oracleoci/oraclevdb",
                "lifecycle-state": "ATTACHED",
            }
            return {"data": self.attachments[att_id]}

        if cmd[:3] == ["compute", "volume-attachment", "get"]:
            att_id = cmd[cmd.index("--volume-attachment-id") + 1]
            return {"data": self.attachments[att_id]}

        if cmd[:3] == ["compute", "volume-attachment", "detach"]:
            att_id = cmd[cmd.index("--volume-attachment-id") + 1]
            assert "--force" in cmd
            assert "--wait-for-state" not in cmd
            self.attachments[att_id]["lifecycle-state"] = "DETACHED"
            return {"data": []}

        if cmd[:3] == ["bv", "boot-volume", "list"]:
            return {"data": list(self.boot_volumes.values())}

        if cmd[:3] == ["compute", "boot-volume-attachment", "list"]:
            return {"data": list(self.boot_attachments.values())}

        if cmd[:3] == ["limits", "value", "list"]:
            return {"data": [{"name": "preemptible-standard-e5-core-count", "value": 13}]}

        raise AssertionError(f"Unexpected OCI CLI call: {cmd}")


def test_run_oci_live_smoke_suite_full_s0_s1_s2_success_keeps_head(oci_tmp_dir: Path) -> None:
    infra = _make_infra_manifest(oci_tmp_dir)
    rclone_conf = _write_dummy_rclone_conf(oci_tmp_dir)
    runner = _FakeSmokeOciRunner(sl_ocid=infra.default_security_list_ocid)
    spend_ledger = OciSpendLedger(oci_tmp_dir / "logs" / "oci_spend_ledger.jsonl", max_budget_usd=5.0)

    ssh_scripts: list[tuple[str, str]] = []
    oauth_pushes: list[str] = []

    def _fake_push(vm_ip, ssh_key, local_conf, **kw):
        oauth_pushes.append(str(vm_ip))
        return {"ok": True, "vm_ip": vm_ip, "remote_mode": "0400"}

    def _fake_ssh(cmd, **kw):
        host = next((tok for tok in cmd if tok.startswith("ubuntu@")), "")
        script = cmd[-1]
        ssh_scripts.append((host, script))
        if "oci os bucket get" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"live_bytes": 1024, "bundle_bytes": 256, "ok": true}\n', stderr=""
            )
        if "vardictrust-oci-self-terminate.sh" in script:
            runner.mark_worker_self_terminated("ocid1.instance.oc1.phx.smokeworker01")
            return subprocess.CompletedProcess(cmd, 255, stdout="", stderr="Connection closed by remote host")
        if "verify_bundle_remote_md5_and_sq_m5" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"verified": true, "files": 2, "sq_m5": 1}\n', stderr=""
            )
        return subprocess.CompletedProcess(cmd, 0, stdout="OK\n", stderr="")

    t_vals = iter([100.0 + i * 5.0 for i in range(200)])
    report = run_oci_live_smoke_suite(
        infra=infra,
        cache_dir=oci_tmp_dir,
        oci_runner=runner,
        spend_ledger=spend_ledger,
        rclone_config=rclone_conf,
        keep_head=True,
        skip_stage_s2=False,
        dry_run=False,
        max_budget_usd=1.00,
        repo_root=REPO_ROOT,
        samtools_bin=SAMTOOLS_BIN,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=_fake_push,
        sleep_fn=lambda _: None,
        monotonic_fn=lambda: next(t_vals),
    )

    assert report.ok is True
    assert report.dry_run is False
    assert report.keep_head is True
    assert report.head_kept_ocid == "ocid1.instance.oc1.phx.smokehead01"
    assert report.projected_smoke_usd <= SMOKE_MAX_BUDGET_USD
    assert report.leaked_worker_vms == 0
    assert report.leaked_smoke_volumes == 0

    # S0 assertions
    assert report.stage_s0.rule_added is True
    assert report.stage_s0.ok is True

    # S1 assertions
    assert report.stage_s1.role == "drain_x86"
    assert report.stage_s1.shape == "VM.Standard.E5.Flex"
    assert report.stage_s1.ocpus == 1
    assert report.stage_s1.memory_gbs == 4
    assert report.stage_s1.hourly_usd == pytest.approx(0.038)
    assert report.stage_s1.tmpfs_verified is True
    assert report.stage_s1.oauth_fault_injection_paused_verified is True
    assert report.stage_s1.oauth_fault_injection_resumed_verified is True
    assert report.stage_s1.object_storage_bucket == "vt-clinical-v2-free"
    assert report.stage_s1.object_storage_namespace == "axwlaaa2nx28"
    assert report.stage_s1.object_storage_live_bytes == 1024
    assert report.stage_s1.object_storage_put_delete_verified is True
    assert len(oauth_pushes) == 2

    # S2 assertions
    assert report.stage_s2.skipped is False
    assert report.stage_s2.preemptible is True
    assert report.stage_s2.cram_sq_m5_verified is True
    assert report.stage_s2.private_vcn_ssh_to_head_verified is True
    assert report.stage_s2.self_terminated_verified is True
    assert report.stage_s2.orphan_worker_boot_volumes == 0
    assert report.stage_s2.vpu_downgraded_to_zero is True
    assert report.stage_s2.head_reattach_verified is True
    assert report.stage_s2.drive_upload_md5_sq_m5_verified is True
    assert any(
        "--drive-upload-cutoff 0" in script and "172T_S8.final.cram" in script
        for _host, script in ssh_scripts
    )
    assert report.stage_s2.drive_smoke_cleaned is True
    assert report.stage_s2.smoke_volume_deleted is True

    # Verify preemptible worker launch enforced preserveBootVolume=false and 20->0 VPU downgrade happened
    worker_launch = runner.launch_args_by_id["ocid1.instance.oc1.phx.smokeworker01"]
    assert "--preemptible-instance-config" in worker_launch
    p_cfg = json.loads(worker_launch[worker_launch.index("--preemptible-instance-config") + 1])
    assert p_cfg == {"preemptionAction": {"type": "TERMINATE", "preserveBootVolume": False}}
    assert ["bv", "volume", "update", "--volume-id", "ocid1.volume.oc1.phx.smokevol01", "--vpus-per-gb", "0", "--force"] in runner.calls
    assert ["bv", "volume", "delete", "--volume-id", "ocid1.volume.oc1.phx.smokevol01", "--force"] in runner.calls
    assert runner.instances["ocid1.instance.oc1.phx.smokehead01"]["lifecycle-state"] == "RUNNING"

    # Spend ledger entry recorded
    entries = spend_ledger.load_entries()
    assert len(entries) == 1
    assert entries[0]["phase"] == "smoke-live"
    assert entries[0]["status"] == "OK"
    assert entries[0]["estimated_usd"] <= SMOKE_MAX_BUDGET_USD


def test_run_oci_live_smoke_suite_fail_closed_cleanup_on_s2_and_s1_errors(oci_tmp_dir: Path) -> None:
    # Case A: Stage S1 passes, Stage S2 fails mid-run while worker + 50 GB volume are active.
    # `finally:` MUST detach & delete 50 GB volume, terminate worker (--preserve-boot-volume false --force),
    # and keep the already-verified S1 Head VM running (keep_head=True).
    infra = _make_infra_manifest(oci_tmp_dir)
    rclone_conf = _write_dummy_rclone_conf(oci_tmp_dir)
    runner_a = _FakeSmokeOciRunner(sl_ocid=infra.default_security_list_ocid)
    spend_ledger_a = OciSpendLedger(oci_tmp_dir / "logs" / "oci_spend_a.jsonl", max_budget_usd=5.0)

    def _fake_ssh_fail_s2(cmd, **kw):
        script = cmd[-1]
        if "oci os bucket get" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"live_bytes": 0, "bundle_bytes": 256, "ok": true}\n', stderr=""
            )
        if "samtools sort -O cram" in script:
            return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="simulated worker cram error")
        return subprocess.CompletedProcess(cmd, 0, stdout="OK\n", stderr="")

    with pytest.raises(RuntimeError, match="simulated worker cram error"):
        run_oci_live_smoke_suite(
            infra=infra,
            cache_dir=oci_tmp_dir,
            oci_runner=runner_a,
            spend_ledger=spend_ledger_a,
            rclone_config=rclone_conf,
            keep_head=True,
            skip_stage_s2=False,
            dry_run=False,
            max_budget_usd=1.00,
            repo_root=REPO_ROOT,
            samtools_bin=SAMTOOLS_BIN,
            subprocess_runner=_fake_ssh_fail_s2,
            push_oauth_fn=lambda ip, *a, **kw: {"ok": True, "vm_ip": ip},
            sleep_fn=lambda _: None,
        )

    assert runner_a.instances["ocid1.instance.oc1.phx.smokeworker01"]["lifecycle-state"] == "TERMINATED"
    assert runner_a.volumes["ocid1.volume.oc1.phx.smokevol01"]["lifecycle-state"] == "TERMINATED"
    assert all(att["lifecycle-state"] == "DETACHED" for att in runner_a.attachments.values())
    assert runner_a.instances["ocid1.instance.oc1.phx.smokehead01"]["lifecycle-state"] == "RUNNING"

    # Case B: Stage S1 fails mid-verification AFTER launching Head VM.
    # `finally:` MUST terminate the unverified broken Head VM even when keep_head=True!
    runner_b = _FakeSmokeOciRunner(sl_ocid=infra.default_security_list_ocid)
    spend_ledger_b = OciSpendLedger(oci_tmp_dir / "logs" / "oci_spend_b.jsonl", max_budget_usd=5.0)

    def _fake_ssh_fail_s1(cmd, **kw):
        script = cmd[-1]
        if "HEAD_OK" in script:
            return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="simulated missing head binary")
        return subprocess.CompletedProcess(cmd, 0, stdout="OK\n", stderr="")

    with pytest.raises(RuntimeError, match="simulated missing head binary"):
        run_oci_live_smoke_suite(
            infra=infra,
            cache_dir=oci_tmp_dir,
            oci_runner=runner_b,
            spend_ledger=spend_ledger_b,
            rclone_config=rclone_conf,
            keep_head=True,
            skip_stage_s2=False,
            dry_run=False,
            max_budget_usd=1.00,
            repo_root=REPO_ROOT,
            samtools_bin=SAMTOOLS_BIN,
            subprocess_runner=_fake_ssh_fail_s1,
            push_oauth_fn=lambda ip, *a, **kw: {"ok": True, "vm_ip": ip},
            sleep_fn=lambda _: None,
        )

    assert runner_b.instances["ocid1.instance.oc1.phx.smokehead01"]["lifecycle-state"] == "TERMINATED"
    assert any(
        c[:3] == ["compute", "instance", "terminate"] and "ocid1.instance.oc1.phx.smokehead01" in c
        for c in runner_b.calls
    )


def test_render_fail_closed_binary_checks_aborts_under_set_e() -> None:
    checks = _render_fail_closed_binary_checks(("bash", "__nonexistent_vardictrust_bin__", "true"))
    script = f"set -euo pipefail\n{checks}\necho 'HEAD_OK'\n"
    res = subprocess.run(
        ["/bin/bash", "-c", script],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=15,
        check=False,
    )
    assert res.returncode == 1
    assert "MISSING_BIN:__nonexistent_vardictrust_bin__" in res.stderr
    assert "HEAD_OK" not in res.stdout


def test_run_oci_live_smoke_suite_s2_preemptible_500_falls_back_across_preemptible_shapes_only(oci_tmp_dir: Path) -> None:
    from lib.oci_smoke_runner import SMOKE_CANARY_FALLBACK_CANDIDATES

    assert all(is_preempt is True for _shape, is_preempt in SMOKE_CANARY_FALLBACK_CANDIDATES)

    infra = _make_infra_manifest(oci_tmp_dir)
    rclone_conf = _write_dummy_rclone_conf(oci_tmp_dir)
    spend_ledger = OciSpendLedger(oci_tmp_dir / "logs" / "oci_spend_fallback.jsonl", max_budget_usd=5.0)

    class _PreemptibleOocRunner(_FakeSmokeOciRunner):
        def __init__(self, *, sl_ocid: str) -> None:
            super().__init__(sl_ocid=sl_ocid)
            self.launch_no_retry_flags: list[bool] = []
            self._injected_429 = False

        def run_json(self, args, **kw):
            cmd = [str(a) for a in args]
            if cmd[:3] == ["compute", "instance", "launch"]:
                self.launch_no_retry_flags.append(bool(kw.get("no_retry")))
                if "vardictrust-oci-smoke-s2-canary" in cmd:
                    assert "--preemptible-instance-config" in cmd, "Stage-S2 worker MUST stay Preemptible-only"
                    if "VM.Standard.E5.Flex" in cmd:
                        self.calls.append(cmd)
                        raise RuntimeError(
                            'OCI CLI failed (rc=1) for compute instance launch --availability-domain: '
                            'ServiceError: {"code": "InternalError", "message": "Out of host capacity.", "status": 500}'
                        )
                    if not self._injected_429 and "VM.Standard3.Flex" in cmd:
                        self._injected_429 = True
                        self.calls.append(cmd)
                        raise RuntimeError(
                            'OCI CLI failed (rc=1) for compute instance launch --availability-domain: '
                            'ServiceError: {"code": "TooManyRequests", "message": "Too many requests for the tenant", "status": 429}'
                        )
            return super().run_json(args, **kw)

    runner = _PreemptibleOocRunner(sl_ocid=infra.default_security_list_ocid)
    sleeps: list[float] = []

    def _fake_ssh(cmd, **kw):
        script = cmd[-1]
        if "oci os bucket get" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"live_bytes": 512, "bundle_bytes": 128, "ok": true}\n', stderr=""
            )
        if "vardictrust-oci-self-terminate.sh" in script:
            runner.mark_worker_self_terminated("ocid1.instance.oc1.phx.smokeworker01")
            return subprocess.CompletedProcess(cmd, 255, stdout="", stderr="Connection closed by remote host")
        if "verify_bundle_remote_md5_and_sq_m5" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"verified": true, "files": 2, "sq_m5": 1}\n', stderr=""
            )
        return subprocess.CompletedProcess(cmd, 0, stdout="OK\n", stderr="")

    report = run_oci_live_smoke_suite(
        infra=infra,
        cache_dir=oci_tmp_dir,
        oci_runner=runner,
        spend_ledger=spend_ledger,
        rclone_config=rclone_conf,
        keep_head=True,
        skip_stage_s2=False,
        dry_run=False,
        max_budget_usd=1.00,
        repo_root=REPO_ROOT,
        samtools_bin=SAMTOOLS_BIN,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda ip, *a, **kw: {"ok": True, "vm_ip": ip, "remote_mode": "0400"},
        sleep_fn=lambda sec: sleeps.append(float(sec)),
    )

    assert report.ok is True
    assert report.stage_s2.ok is True
    assert report.stage_s2.shape == "VM.Standard3.Flex"
    assert report.stage_s2.preemptible is True
    assert report.leaked_worker_vms == 0
    assert report.leaked_smoke_volumes == 0
    assert runner.launch_no_retry_flags and all(runner.launch_no_retry_flags)
    assert 65.0 in sleeps and 35.0 in sleeps
    assert any("Stage S2 canary fallback from VM.Standard.E5.Flex (preemptible=True)" in w for w in report.warnings)
    worker_launch = runner.launch_args_by_id["ocid1.instance.oc1.phx.smokeworker01"]
    assert "--preemptible-instance-config" in worker_launch


def test_run_oci_live_smoke_suite_waits_for_volume_available_and_retries_attach_404(oci_tmp_dir: Path) -> None:
    infra = _make_infra_manifest(oci_tmp_dir)
    rclone_conf = _write_dummy_rclone_conf(oci_tmp_dir)
    spend_ledger = OciSpendLedger(oci_tmp_dir / "logs" / "oci_spend_attachretry.jsonl", max_budget_usd=5.0)

    class _AttachLagRunner(_FakeSmokeOciRunner):
        def __init__(self, *, sl_ocid: str) -> None:
            super().__init__(sl_ocid=sl_ocid)
            self._vol_get_calls = 0
            self._injected_head_attach_404 = False

        def run_json(self, args, **kw):
            cmd = [str(a) for a in args]
            if cmd[:3] == ["bv", "volume", "get"]:
                self.calls.append(cmd)
                self._vol_get_calls += 1
                vol_id = cmd[cmd.index("--volume-id") + 1]
                if self._vol_get_calls == 1:
                    return {"data": {**self.volumes[vol_id], "lifecycle-state": "PROVISIONING"}}
                return {"data": {**self.volumes[vol_id], "lifecycle-state": "AVAILABLE"}}
            if (
                cmd[:3] == ["compute", "volume-attachment", "attach-paravirtualized-volume"]
                and "ocid1.instance.oc1.phx.smokehead01" in cmd
                and not self._injected_head_attach_404
            ):
                self._injected_head_attach_404 = True
                self.calls.append(cmd)
                raise RuntimeError(
                    'OCI CLI failed (rc=1) for compute volume-attachment attach-paravirtualized-volume: '
                    'ServiceError: {"code": "NotAuthorizedOrNotFound", '
                    '"message": "Available volume matching id ocid1.volume.oc1.phx.smokevol01 not found"}'
                )
            return super().run_json(args, **kw)

    runner = _AttachLagRunner(sl_ocid=infra.default_security_list_ocid)

    def _fake_ssh(cmd, **kw):
        script = cmd[-1]
        if "oci os bucket get" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"live_bytes": 512, "bundle_bytes": 128, "ok": true}\n', stderr=""
            )
        if "vardictrust-oci-self-terminate.sh" in script:
            runner.mark_worker_self_terminated("ocid1.instance.oc1.phx.smokeworker01")
            return subprocess.CompletedProcess(cmd, 255, stdout="", stderr="Connection closed by remote host")
        if "verify_bundle_remote_md5_and_sq_m5" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"verified": true, "files": 2, "sq_m5": 1}\n', stderr=""
            )
        return subprocess.CompletedProcess(cmd, 0, stdout="OK\n", stderr="")

    report = run_oci_live_smoke_suite(
        infra=infra,
        cache_dir=oci_tmp_dir,
        oci_runner=runner,
        spend_ledger=spend_ledger,
        rclone_config=rclone_conf,
        keep_head=True,
        skip_stage_s2=False,
        dry_run=False,
        max_budget_usd=1.00,
        repo_root=REPO_ROOT,
        samtools_bin=SAMTOOLS_BIN,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda ip, *a, **kw: {"ok": True, "vm_ip": ip, "remote_mode": "0400"},
        sleep_fn=lambda _: None,
    )

    assert report.ok is True
    assert report.stage_s2.ok is True
    assert report.stage_s2.preemptible is True
    assert runner._vol_get_calls >= 2
    assert runner._injected_head_attach_404 is True


def test_smoke_runner_syncs_repo_harness_entries_to_head_and_worker(oci_tmp_dir: Path) -> None:
    import base64
    import io
    import tarfile
    from lib.oci_smoke_runner import _REPO_HARNESS_SYNC_ENTRIES, _tar_gz_b64_entries

    expected_harness = (
        "harness/confusion_ratchet.py",
        "harness/compare_vcf.py",
        "harness/perf_budget.py",
        "harness/courtesy.sh",
        "harness/sysscope.sh",
    )
    assert _REPO_HARNESS_SYNC_ENTRIES == expected_harness

    b64_blob = _tar_gz_b64_entries(REPO_ROOT, _REPO_HARNESS_SYNC_ENTRIES)
    with tarfile.open(fileobj=io.BytesIO(base64.b64decode(b64_blob)), mode="r:gz") as tf:
        names = set(tf.getnames())
    assert set(expected_harness).issubset(names)

    infra = _make_infra_manifest(oci_tmp_dir)
    rclone_conf = _write_dummy_rclone_conf(oci_tmp_dir)
    runner = _FakeSmokeOciRunner(sl_ocid=infra.default_security_list_ocid)
    spend_ledger = OciSpendLedger(oci_tmp_dir / "logs" / "oci_spend_harness.jsonl", max_budget_usd=5.0)
    streamed_dests: list[tuple[str, set[str]]] = []

    def _fake_ssh(cmd, **kw):
        script = cmd[-1]
        inp = kw.get("input")
        if inp and "tar -xzf -" in script:
            try:
                with tarfile.open(fileobj=io.BytesIO(base64.b64decode(inp)), mode="r:gz") as tf:
                    streamed_dests.append((script, set(tf.getnames())))
            except Exception:
                pass
        if "oci os bucket get" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"live_bytes": 512, "bundle_bytes": 128, "ok": true}\n', stderr=""
            )
        if "vardictrust-oci-self-terminate.sh" in script:
            runner.mark_worker_self_terminated("ocid1.instance.oc1.phx.smokeworker01")
            return subprocess.CompletedProcess(cmd, 255, stdout="", stderr="Connection closed by remote host")
        if "verify_bundle_remote_md5_and_sq_m5" in script:
            return subprocess.CompletedProcess(
                cmd, 0, stdout='{"verified": true, "files": 2, "sq_m5": 1}\n', stderr=""
            )
        return subprocess.CompletedProcess(cmd, 0, stdout="OK\n", stderr="")

    rep = run_oci_live_smoke_suite(
        infra=infra,
        cache_dir=oci_tmp_dir,
        oci_runner=runner,
        spend_ledger=spend_ledger,
        rclone_config=rclone_conf,
        keep_head=True,
        skip_stage_s2=False,
        dry_run=False,
        max_budget_usd=1.00,
        repo_root=REPO_ROOT,
        samtools_bin=SAMTOOLS_BIN,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda ip, *a, **kw: {"ok": True, "vm_ip": ip},
        sleep_fn=lambda _: None,
    )
    assert rep.ok is True
    harness_streams = [
        (sc, names)
        for sc, names in streamed_dests
        if set(expected_harness).issubset(names)
        and "/mnt/media_backups/vardictrust-clinical-v2-study-cache/repo" in sc
    ]
    assert len(harness_streams) >= 2, f"Expected harness sync to BOTH Head and Worker, got {len(harness_streams)}"




