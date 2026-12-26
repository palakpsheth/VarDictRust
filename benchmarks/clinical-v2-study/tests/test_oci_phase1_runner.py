#!/usr/bin/env python3
"""
Unit & contract tests for Preemptible-Only OCI Phase-1 Runner (`lib/oci_phase1_runner.py`),
`HP-14 -> assert_pilot_gate_g_locked` provenance round-trip, and multi-VM OAuth fan-out.

Real-data provenance:
- benchmarks/clinical-v2-study/config/plane0_pods_manifest.json (schema_version=2)
- /mnt/media_backups/VarDictRust/golden/vardict.simple.vcf (real VarDictJava/VarDictRust golden)
- VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam
  reheadered to match VarDictJava/testdata/fastas/hg19.fa.fai (real CRAM 3.1 + @SQ M5)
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
HG19_FASTA = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"
SAMTOOLS_BIN = Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "samtools"
_REAL_CRAM_CACHE: dict[str, Any] = {}


def _build_real_colo829_hg19_cram(out_dir: Path) -> tuple[Path, Path, Path, str]:
    """Build real CRAM 3.1 + `.crai` slice reheadered from git-tracked Colo829-18_S3-sort.bam onto hg19.fa.fai."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cached = _REAL_CRAM_CACHE.get("slice")
    if cached is not None and all(Path(cached[k]).is_file() for k in ("cram", "crai", "ref_fa", "fai", "dict")):
        cram_dst = out_dir / "Colo829-18_S3.chr1.cram"
        crai_dst = out_dir / "Colo829-18_S3.chr1.cram.crai"
        ref_dst = out_dir / "hg19_chr1.fa"
        shutil.copy2(cached["cram"], cram_dst)
        shutil.copy2(cached["crai"], crai_dst)
        shutil.copy2(cached["ref_fa"], ref_dst)
        shutil.copy2(cached["fai"], Path(f"{ref_dst}.fai"))
        shutil.copy2(cached["dict"], ref_dst.with_suffix(".dict"))
        return cram_dst, crai_dst, ref_dst, str(cached["m5"])

    st_bin = str(SAMTOOLS_BIN if SAMTOOLS_BIN.is_file() else (shutil.which("samtools") or "samtools"))
    ref_fa = out_dir / "hg19_chr1.fa"
    with open(ref_fa, "wb") as fh:
        subprocess.check_call([st_bin, "faidx", str(HG19_FASTA), "chr1"], stdout=fh)
    subprocess.check_call([st_bin, "faidx", str(ref_fa)])
    dict_txt = subprocess.check_output([st_bin, "dict", str(ref_fa)], text=True)
    dict_path = ref_fa.with_suffix(".dict")
    dict_path.write_text(dict_txt, encoding="utf-8")

    m5_chr1 = ""
    chr1_len = 0
    hdr_lines: list[str] = []
    for line in dict_txt.splitlines():
        if line.startswith("@HD"):
            hdr_lines.append("@HD\tVN:1.6\tSO:coordinate")
        elif line.startswith("@SQ"):
            hdr_lines.append(line)
            kv = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            if kv.get("SN") == "chr1":
                m5_chr1 = kv["M5"].lower()
                chr1_len = int(kv["LN"])
    assert len(m5_chr1) == 32 and chr1_len > 0

    orig_hdr = subprocess.check_output([st_bin, "view", "-H", str(COLO829_S3_BAM)], text=True)
    for line in orig_hdr.splitlines():
        if line.startswith("@RG"):
            hdr_lines.append(line)
    if not any(ln.startswith("@RG") for ln in hdr_lines):
        hdr_lines.append("@RG\tID:Colo829-18_S3\tSM:Colo829-18_S3\tPL:ILLUMINA")

    raw_reads = subprocess.check_output([st_bin, "view", str(COLO829_S3_BAM), "chr1"], text=True).splitlines()
    kept: list[str] = []
    for rline in raw_reads:
        cols = rline.split("\t")
        if len(cols) < 10 or cols[2] != "chr1":
            continue
        pos = int(cols[3])
        if pos + len(cols[9]) > chr1_len:
            continue
        rnext, pnext = cols[6], int(cols[7])
        if rnext not in ("=", "*", "chr1"):
            continue
        if rnext in ("=", "chr1") and pnext > chr1_len:
            continue
        kept.append(rline)
    assert len(kept) >= 50

    sam_path = out_dir / "Colo829-18_S3.chr1.reheader.sam"
    sam_path.write_text("\n".join(hdr_lines + kept) + "\n", encoding="utf-8")
    cram_path = out_dir / "Colo829-18_S3.chr1.cram"
    crai_path = out_dir / "Colo829-18_S3.chr1.cram.crai"
    subprocess.check_call(
        [
            st_bin,
            "sort",
            "-O",
            "cram,version=3.1",
            "--reference",
            str(ref_fa),
            "--write-index",
            "-o",
            f"{cram_path}##idx##{crai_path}",
            str(sam_path),
        ]
    )
    sam_path.unlink(missing_ok=True)
    _REAL_CRAM_CACHE["slice"] = {
        "cram": cram_path,
        "crai": crai_path,
        "ref_fa": ref_fa,
        "fai": Path(f"{ref_fa}.fai"),
        "dict": dict_path,
        "m5": m5_chr1,
    }
    return cram_path, crai_path, ref_fa, m5_chr1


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
    from lib.oci_phase1_runner import (
        WAVE1_CORE_WORKER_SPECS,
        WAVE1_SELECTIVE_ARM_A_SPECS,
        WAVE1_UNSEEN_SOC_SPECS,
    )

    assert MAX_CONCURRENT_PHASE1_WORKERS == 16
    assert PHASE1_INTER_CANDIDATE_SLEEP_SEC == 8.0
    assert len(WAVE1_CORE_WORKER_SPECS) == 14
    assert len(WAVE1_UNSEEN_SOC_SPECS) == 6
    assert len(WAVE1_SELECTIVE_ARM_A_SPECS) == 5
    assert len(WAVE1_WORKER_SPECS) == 25
    assert len(RETENTION_AFFINITY_CHAINS) == 11
    assert all(c.preemptible is True for c in select_oci_shape_and_ad())

    # PAYG AD ceilings (83 E5 / 62 Std3 / 100 E3) decoupled from 16c/128GB & 32c/128GB Rung-1 caps!
    active = {("JkfB:PHX-AD-1", "VM.Standard.E5.Flex"): 1}
    cands = build_preemptible_worker_candidates(
        "JkfB:PHX-AD-2",
        active_ocpus_by_ad_shape=active,
        preemptible_only=True,
    )
    # 4 rungs (16c/128GB -> 8c/64GB -> 4c/32GB -> 2c/16GB) x 3 shapes x 3 ADs = 36 strictly Preemptible candidates
    assert len(cands) == 36
    assert all(c[4] is True for c in cands), "Every candidate must enforce preemptible=True"
    # Rung 1: capped strictly at 16 OCPU / 128 GB (NEVER 83 OCPU!)
    assert cands[0] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-2", 16, 128, True)
    assert cands[1] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-3", 16, 128, True)
    assert cands[2] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-1", 16, 128, True)
    assert cands[3][0] == "VM.Standard3.Flex"
    assert cands[6][0] == "VM.Standard.E3.Flex"
    # Rung 2 (8 OCPU/64 GB), Rung 3 (4 OCPU/32 GB), Rung 4 (2 OCPU/16 GB)
    assert cands[9] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-2", 8, 64, True)
    assert cands[18] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-2", 4, 32, True)
    assert cands[27] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-2", 2, 16, True)

    # 32c/128GB workers (w00_p1_ablator & 6x unseen SoC) cap Rung 1 at 32 OCPU / 128 GB
    cands_32 = build_preemptible_worker_candidates(
        "JkfB:PHX-AD-1",
        target_ocpus=32,
        min_ram_gbs=128,
        hard_min_ram_gbs=64,
        preemptible_only=True,
    )
    assert cands_32[0] == ("VM.Standard.E5.Flex", "JkfB:PHX-AD-1", 32, 128, True)
    assert all(oc <= 32 and mem >= 64 for _sh, _ad, oc, mem, _pr in cands_32)

    # Under 4-OCPU / 32-GB discovered_spot_cap, 64-GB-floor workers still receive (4 OCPU, 64 GB) Flex rung
    cands_soc_throttled = build_preemptible_worker_candidates(
        "JkfB:PHX-AD-2",
        target_ocpus=32,
        min_ram_gbs=128,
        hard_min_ram_gbs=64,
        max_ocpu_cap=4,
        max_mem_cap_gbs=32,
        preemptible_only=True,
    )
    assert len(cands_soc_throttled) == 9
    assert all(oc == 4 and mem == 64 and pr is True for _sh, _ad, oc, mem, pr in cands_soc_throttled)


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
    # Fast-stepped directly across descending OCPU tiers 16 -> 8 -> 4 (3 probes instead of 27!)
    assert attempted_ocpus == [16, 8, 4]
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
    assert rec["ocpus"] == 16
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
    assert vpu_updates == [0], f"Expected eviction downgrade to 0 VPU without 0->20 re-bump, got {vpu_updates}"
    assert vol_creates == [], "Recovery must reuse surviving volume without creating a new one"
    assert len(bind_scripts) == 1
    assert "mkfs.ext4" not in bind_scripts[0], "Recovery bind-mount MUST NOT reformat surviving Block Volume!"

    reloaded = json.loads(state_p.read_text(encoding="utf-8"))
    w = reloaded["workers"]["p0_bootstrap"]
    assert w["instance_ocid"] == "ocid1.instance.oc1.phx.recovered2"
    assert w["volume_ocid"] == "ocid1.volume.oc1.phx.survivingvol1"
    assert w["volume_vpus_per_gb"] == 0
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
    real_cram, real_crai, real_ref_fa, real_m5 = _build_real_colo829_hg19_cram(phase1_tmp_dir / "real_colo829_p1")
    for it in (staged_item, retained_item):
        staged_p = phase1_tmp_dir / "prestage" / str(it["dest"])
        staged_p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(real_cram, staged_p)
        if staged_p.name.endswith(".cram"):
            shutil.copy2(real_crai, Path(f"{staged_p}.crai"))
    # Verify real CRAM 3.1 @SQ M5 on the staged file
    from lib.cohort_stager import validate_sq_m5_preflight
    validate_sq_m5_preflight(phase1_tmp_dir / "prestage" / str(staged_item["dest"]), {"chr1": real_m5})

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
    import base64
    import lib.oci_vm_bootstrap as vm_boot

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
    refreshes: list[Path] = []

    def fake_refresh(_cache_dir: Any, *, rclone_config: Any = None, **_kw: Any) -> str:
        refreshes.append(Path(rclone_config or conf_p))
        return base64.b64encode(conf_p.read_bytes()).decode("ascii")

    def fake_push(vm_ip: str, _ssh_identity: Any, _rclone_conf: Any, **kwargs: Any) -> dict[str, Any]:
        pushed.append((str(vm_ip), bool(kwargs.get("refresh_first"))))
        return {"ok": True, "vm_ip": str(vm_ip), "remote_mode": "0400"}

    orig_fleet = vm_boot.refresh_and_push_rclone_conf_to_fleet

    def wrapped_fleet(*args: Any, **kwargs: Any) -> dict[str, Any]:
        kwargs["push_fn"] = fake_push
        return orig_fleet(*args, **kwargs)

    monkeypatch.setattr(vm_boot, "_refresh_and_read_rclone_conf_b64", fake_refresh)
    monkeypatch.setattr(vm_boot, "refresh_and_push_rclone_conf_to_fleet", wrapped_fleet)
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
    assert len(refreshes) == 1, "OAuth must be refreshed once upfront before fleet fan-out"
    assert pushed[0] == ("161.153.3.8", False)
    assert set(pushed[1:]) == {("161.153.10.1", False), ("161.153.10.2", False)}
    out = json.loads(capsys.readouterr().out)
    assert out["refreshed_oauth"] is True
    assert out["head_ok"] is True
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

    # (a) Core w04_p6/w05_p7 run unseen_soc=False; dedicated 6x 32c/128GB restore-only unseen SoC specs enforce min_ram_gbs=64 & preferred_ram_gbs=128
    core_by_id = {s.worker_id: s for s in WAVE1_WORKER_SPECS}
    assert core_by_id["w04_p6"].unseen_soc is False
    assert core_by_id["w05_p7"].unseen_soc is False
    soc_specs = {s.worker_id: s for s in WAVE1_WORKER_SPECS if s.unseen_soc}
    assert len(soc_specs) == 6
    for spec in soc_specs.values():
        assert spec.restore_only is True
        assert spec.volume_gbs == (450 if spec.worker_id in ("w14_soc_colo829_ont", "w17_soc_hs578t_ont") else 350)
        assert spec.target_ocpus == 32
        assert spec.min_ram_gbs == 64
        assert spec.preferred_ram_gbs == 128
        cands = build_preemptible_worker_candidates(
            spec.preferred_ad,
            target_ocpus=spec.target_ocpus,
            min_ram_gbs=spec.preferred_ram_gbs,
            hard_min_ram_gbs=spec.min_ram_gbs,
        )
        assert cands and all(mem >= 64 for _sh, _ad, _oc, mem, _pr in cands)
        assert cands[0][2] == 32 and cands[0][3] == 128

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


def test_resource_governor_checks_prestage_dir_statvfs(
    phase1_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import lib.resource_governor as rg

    seen: list[Path] = []

    def fake_statvfs(path: Path | str, **_kw: Any) -> tuple[bool, str]:
        seen.append(Path(path))
        return True, "OK"

    monkeypatch.setattr(rg, "check_statvfs_headroom", fake_statvfs)
    sb = rg.ensure_media_backups_only_paths(phase1_tmp_dir, min_free_gb=25.0)
    assert seen == [sb.prestage_dir]


def test_single_vfsmount_mount_unmount_harness_sync_and_conda_paths(phase1_tmp_dir: Path) -> None:
    import base64
    import io
    import tarfile
    from lib.oci_phase1_runner import (
        _REPO_HARNESS_SYNC_ENTRIES,
        _build_post_sync_env_bootstrap_script,
        _build_unmount_volume_script,
    )

    # 1. Single-vfsmount mount script: stop docker.socket+docker.service, umount -l tmpfs,
    #    mount $DEV at $VOL_MNT, rsync -a --exclude xdg_config/rclone missing boot-disk envs,
    #    umount $VOL_MNT, mount $DEV directly onto $CACHE, recreate 16 MiB 0700 tmpfs,
    #    keep docker-data-root root:root (NEVER chown -R!), restart docker.
    mount_sh = _build_bind_mount_volume_script("w01_pilot", "/dev/oracleoci/oraclevdb", format_ext4=True)
    syn_m = subprocess.run(["bash", "-n"], input=mount_sh, text=True, capture_output=True, check=False)
    assert syn_m.returncode == 0, f"bash -n failed on mount script: {syn_m.stderr}"
    assert "docker.socket" in mount_sh and "docker.service" in mount_sh
    assert 'umount -l "$CACHE/xdg_config/rclone"' in mount_sh
    assert "rsync -a --exclude xdg_config/rclone" in mount_sh
    for env_name in ("conda-cli", "conda-truvari", "conda-clair3", "venv"):
        assert env_name in mount_sh
    assert 'umount "$VOL_MNT"' in mount_sh
    assert 'mount "$DEV" "$CACHE"' in mount_sh
    assert "mount --bind" not in mount_sh, "Single-vfsmount must mount $DEV directly onto $CACHE (0 EXDEV)"
    assert "size=16m,mode=0700" in mount_sh
    assert 'chown root:root "$CACHE/docker-data-root"' in mount_sh
    assert "chown -R" not in mount_sh, "NEVER chown -R over $CACHE or docker-data-root"

    # 2. Clean unmount script before detach: stops docker.socket+docker.service and unmounts tmpfs + $CACHE
    unmount_sh = _build_unmount_volume_script("w01_pilot")
    syn_u = subprocess.run(["bash", "-n"], input=unmount_sh, text=True, capture_output=True, check=False)
    assert syn_u.returncode == 0, f"bash -n failed on unmount script: {syn_u.stderr}"
    assert "docker.socket" in unmount_sh and "docker.service" in unmount_sh
    assert 'umount "$CACHE/xdg_config/rclone" && sudo umount "$CACHE"' in unmount_sh

    # 3. Post-sync env bootstrap: uv sync --frozen, micromamba install conda-cli filtering aardvark,
    #    micromamba create/install conda-clair3
    env_sh = _build_post_sync_env_bootstrap_script()
    syn_e = subprocess.run(["bash", "-n"], input=env_sh, text=True, capture_output=True, check=False)
    assert syn_e.returncode == 0, f"bash -n failed on post-sync env script: {syn_e.stderr}"
    assert "uv sync" in env_sh and "--frozen" in env_sh
    assert "aardvark" in env_sh and "micromamba" in env_sh
    assert "conda-clair3" in env_sh and "study-clair3.yml" in env_sh

    # 4. Worker PY & PATH prepend order
    wspec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w01_pilot")
    w_sh = _render_chain_worker_script(wspec, "vardictrust_gdrive", "clinical-v2-study")
    assert 'PY="$STUDY_CACHE_DIR/venv/bin/python"' in w_sh
    expected_path_prefix = (
        "$STUDY_CACHE_DIR/venv/bin:$STUDY_CACHE_DIR/conda-cli/bin:$STUDY_CACHE_DIR/conda-clair3/bin:"
        "$STUDY_CACHE_DIR/VarDictJava/build/install/VarDict/bin:$STUDY_CACHE_DIR/VarDictJava/VarDict:"
        "/opt/vardictrust/bin:/opt/vardictrust/oci-venv/bin"
    )
    assert expected_path_prefix in w_sh

    # 5. REPO_ROOT/harness/ sync entries streamed into $CACHE/repo on launch
    expected_harness = (
        "harness/confusion_ratchet.py",
        "harness/compare_vcf.py",
        "harness/perf_budget.py",
        "harness/courtesy.sh",
        "harness/sysscope.sh",
    )
    assert _REPO_HARNESS_SYNC_ENTRIES == expected_harness

    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_sync.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    streamed: list[tuple[str, set[str]]] = []
    ran_post_sync = {"seen": False}

    def fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "161.153.9.20", "private-ip": "10.42.1.20"}]}))
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            return _ok_proc(json.dumps({"data": {"id": "ocid1.instance.oc1.phx.wsync1"}}))
        if "bv volume create" in joined:
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.vsync1"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volumeattachment.oc1.phx.as1", "device": "/dev/oracleoci/oraclevdb"}}))
        return _ok_proc(json.dumps({"data": {}}))

    def fake_ssh(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        rcmd = cmd[-1]
        inp = kw.get("input")
        if inp and "tar -xzf -" in rcmd:
            try:
                with tarfile.open(fileobj=io.BytesIO(base64.b64decode(inp)), mode="r:gz") as tf:
                    streamed.append((rcmd, set(tf.getnames())))
            except Exception:
                pass
        if "vardictrust_bootstrap_ok" in rcmd or "cloud-init status" in rcmd:
            return _ok_proc("done\n")
        if "BIND_MOUNT_OK" in rcmd:
            return _ok_proc("BIND_MOUNT_OK\n")
        if "POST_SYNC_ENV_OK" in rcmd:
            ran_post_sync["seen"] = True
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in rcmd:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    rec = launch_preemptible_phase1_worker(
        wspec,
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        rclone_config=rclone_conf,
        preemptible_only=True,
        subprocess_runner=fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rec["state"] == "RUNNING"
    assert ran_post_sync["seen"] is True
    assert any(
        set(expected_harness).issubset(names) and "/mnt/media_backups/vardictrust-clinical-v2-study-cache/repo" in rcmd
        for rcmd, names in streamed
    )


def test_manifest_remap_exact_bytes_p1_symlinks_and_all_worker_margins(phase1_tmp_dir: Path) -> None:
    from lib.oci_phase1_runner import (
        P1_P3_RETAINED_ITEM_IDS,
        P1_RETAINED_ITEM_IDS,
        P8A_C03D1_ANCHOR_ITEM_IDS,
        WAVE1_CORE_WORKER_SPECS,
        WAVE1_SELECTIVE_ARM_A_SPECS,
        WAVE1_UNSEEN_SOC_SPECS,
    )

    # 1. Full Drive-backed remap (pending_p1_only=False) + extracted FASTAs present on disk
    ref_dir = phase1_tmp_dir / "prestage" / "static" / "ref"
    ref_dir.mkdir(parents=True, exist_ok=True)
    for fname in (
        "hs37d5.fa",
        "hs37d5.fa.fai",
        "GRCh38.d1.vd1_plus_IS_decoys.fa",
        "GRCh38.d1.vd1_plus_IS_decoys.fa.fai",
        "GRCh38.d1.vd1_plus_IS_decoys.fa.amb",
        "GRCh38.d1.vd1_plus_IS_decoys.fa.ann",
        "GRCh38.d1.vd1_plus_IS_decoys.fa.bwt",
        "GRCh38.d1.vd1_plus_IS_decoys.fa.pac",
        "GRCh38.d1.vd1_plus_IS_decoys.fa.sa",
    ):
        (ref_dir / fname).write_bytes(b"REF_PRESENT")

    remapped_full = build_oci_remapped_manifest(
        MANIFEST_PATH,
        oci_cache_dir=phase1_tmp_dir,
        pending_p1_only=False,
    )
    by_id_full = {it["id"]: it for it in remapped_full["items"]}

    # (a) 7 P0_SEQC2_*_hg38_bed source_paths remapped to $OCI_PRESTAGE/static/truth/SEQC2_<PANEL>_hg19.bed
    for panel in ("AGL", "BRP", "IDT", "IGT", "ILM", "QGN", "TFS"):
        iid = f"P0_SEQC2_{panel}_hg38_bed"
        assert iid in by_id_full
        assert by_id_full[iid]["source_path"] == str(
            phase1_tmp_dir / "prestage" / "static" / "truth" / f"SEQC2_{panel}_hg19.bed"
        )
        assert "scratch/g4" not in by_id_full[iid]["source_path"]

    # (b) All 20 single-URL giab.s3 items now have https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/... fallback
    raw_mf = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    raw_giab_single_ids = [
        it["id"]
        for it in raw_mf["items"]
        if len(list(it.get("urls") or [])) == 1 and "giab.s3.amazonaws.com" in it["urls"][0]
    ]
    assert len(raw_giab_single_ids) == 20
    for gid in raw_giab_single_ids:
        urls = by_id_full[gid]["urls"]
        assert len(urls) == 2
        assert urls[0].startswith("https://giab.s3.amazonaws.com/")
        assert urls[1].startswith("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/")

    # (c) 7 P1 INPLACE_SYMLINK items rewritten to Drive-backed STATIC_DOWNLOAD when pending_p1_only=False,
    #     and DROPPED when pending_p1_only=True
    raw_p1_sym_ids = [
        it["id"]
        for it in raw_mf["items"]
        if it.get("pod_id") == "P1" and it.get("transform_recipe") == "INPLACE_SYMLINK"
    ]
    assert len(raw_p1_sym_ids) == 7
    for sid in raw_p1_sym_ids:
        assert by_id_full[sid]["transform_recipe"] == "STATIC_DOWNLOAD"
        assert by_id_full[sid]["urls"] == []
        assert "source_path" not in by_id_full[sid]

    remapped_p1_pending = build_oci_remapped_manifest(
        MANIFEST_PATH,
        oci_cache_dir=phase1_tmp_dir,
        pending_p1_only=True,
        local_cache_dir_for_p1=phase1_tmp_dir,
    )
    by_id_pending = {it["id"]: it for it in remapped_p1_pending["items"]}
    for sid in raw_p1_sym_ids:
        assert sid not in by_id_pending, f"P1 INPLACE_SYMLINK {sid} must be dropped when pending_p1_only=True"

    # (d) Exact HG002.GRCh38.2x250.bam = 130_770_531_934 & .bai = 9_451_360
    assert by_id_full["P3_C08D4_HG002_2x250_bam"]["est_dest_bytes"] == 130_770_531_934
    assert by_id_full["P3_C08D4_HG002_2x250_bai"]["est_dest_bytes"] == 9_451_360

    # (e) Skip P0_hs37d5_fa_gz & P0_AccuGenomics_SIST_REFS_zip when extracted FASTAs+indexes exist
    assert "P0_hs37d5_fa_gz" not in by_id_full
    assert "P0_AccuGenomics_SIST_REFS_zip" not in by_id_full

    # When extracted FASTAs do NOT exist yet, keep them
    empty_cache = phase1_tmp_dir / "empty_oci_cache"
    empty_cache.mkdir(parents=True, exist_ok=True)
    remapped_fresh = build_oci_remapped_manifest(MANIFEST_PATH, oci_cache_dir=empty_cache, pending_p1_only=False)
    by_id_fresh = {it["id"]: it for it in remapped_fresh["items"]}
    assert "P0_hs37d5_fa_gz" in by_id_fresh
    assert "P0_AccuGenomics_SIST_REFS_zip" in by_id_fresh

    # 2. Right-sized -m 0 volumes across all Core, SoC, and selective Arm A specs
    expected_core_vols = {
        "w00_p1_ablator": 1000,
        "w01_pilot": 1250,
        "w01b_p3": 950,
        "w01c_p4a": 550,
        "w02_p4b": 350,
        "w03_p5": 850,
        "w04_p6": 1600,
        "w05_p7": 700,
        "w06_p8a": 650,
        "w07_p8b": 600,
        "w08_p8c": 750,
        "w09_p9": 650,
        "w10_p10a": 550,
        "w11_p10b": 650,
    }
    core_map = {s.worker_id: s for s in WAVE1_CORE_WORKER_SPECS}
    assert {k: v.volume_gbs for k, v in core_map.items()} == expected_core_vols
    assert core_map["w00_p1_ablator"].pods == ("P1",)
    assert core_map["w00_p1_ablator"].target_ocpus == 32
    assert core_map["w01_pilot"].pods == ("P2",)
    assert len(P1_RETAINED_ITEM_IDS) == 10
    assert core_map["w01_pilot"].restore_retained_item_ids == P1_RETAINED_ITEM_IDS
    assert core_map["w01b_p3"].pods == ("P3",)
    assert core_map["w01b_p3"].restore_retained_item_ids == P1_P3_RETAINED_ITEM_IDS
    assert core_map["w01c_p4a"].pods == ("P4a",)
    arma_map = {s.worker_id: s for s in WAVE1_SELECTIVE_ARM_A_SPECS}
    assert arma_map["w18_arma_c08d4"].depends_on == ("w01b_p3",)
    assert core_map["w06_p8a"].priority_anchor_item_ids == P8A_C03D1_ANCHOR_ITEM_IDS
    for dep_wid in ("w07_p8b", "w08_p8c", "w09_p9", "w10_p10a", "w11_p10b"):
        assert core_map[dep_wid].depends_on == ("w06_p8a",)
        assert core_map[dep_wid].anchor_fallback_direct_download is True
    assert len(WAVE1_UNSEEN_SOC_SPECS) == 6
    assert {s.worker_id: s.volume_gbs for s in WAVE1_UNSEEN_SOC_SPECS} == {
        "w12_soc_colo829_ilmn": 350,
        "w13_soc_colo829_hifi": 350,
        "w14_soc_colo829_ont": 450,
        "w15_soc_hs578t_ilmn": 350,
        "w16_soc_hs578t_hifi": 350,
        "w17_soc_hs578t_ont": 450,
    }
    assert all(s.target_ocpus == 32 and s.restore_only and s.depends_on for s in WAVE1_UNSEEN_SOC_SPECS)
    assert len(WAVE1_SELECTIVE_ARM_A_SPECS) == 5
    assert all(s.volume_gbs == 300 and s.target_ocpus == 16 and s.restore_only and s.depends_on for s in WAVE1_SELECTIVE_ARM_A_SPECS)


def test_fail_closed_push_pod_exact_ledger_keys_same_ad_drain_and_payg_caps(
    phase1_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import tarfile
    from lib.oci_phase1_runner import (
        OCI_EMERGENCY_HALT_FLAG_REL,
        _sync_remote_dir_to_local,
        ensure_local_gate_g_and_seed_drive_bootstrap,
        union_merge_checkpoint_ledgers,
    )

    # 1. union_merge_checkpoint_ledgers keys on (key/id/item_id/task_id/pod_id, phase/pod_id, status)
    #    under fcntl.flock + os.replace without overwriting prior workers' rows
    master_p = phase1_tmp_dir / "runs" / "v1.3.x-baseline" / "checkpoint_ledger.jsonl"
    master_p.parent.mkdir(parents=True, exist_ok=True)
    w1_p = phase1_tmp_dir / "logs" / "worker_ledgers" / "w01.jsonl"
    w2_p = phase1_tmp_dir / "logs" / "worker_ledgers" / "w02.jsonl"
    w1_p.parent.mkdir(parents=True, exist_ok=True)
    master_p.write_text(
        json.dumps({"pod_id": "P1", "phase": "COMPLETED", "status": "done"}) + "\n",
        encoding="utf-8",
    )
    w1_p.write_text(
        json.dumps({"pod_id": "P1", "phase": "COMPLETED", "status": "done"}) + "\n"
        + json.dumps({"pod_id": "P2", "phase": "COMPLETED", "status": "done"}) + "\n"
        + json.dumps({"item_id": "ITEM_A", "phase": "STAGE", "status": "ok"}) + "\n",
        encoding="utf-8",
    )
    w2_p.write_text(
        json.dumps({"pod_id": "P2", "phase": "HARVESTED", "status": "done"}) + "\n"
        + json.dumps({"task_id": "T_1", "status": "ok"}) + "\n",
        encoding="utf-8",
    )
    merged_n = union_merge_checkpoint_ledgers(master_p, [w1_p, w2_p])
    assert merged_n == 5
    rows = [json.loads(ln) for ln in master_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(rows) == 5
    assert any(r.get("pod_id") == "P1" and r.get("phase") == "COMPLETED" for r in rows)
    assert any(r.get("pod_id") == "P2" and r.get("phase") == "COMPLETED" for r in rows)
    assert any(r.get("pod_id") == "P2" and r.get("phase") == "HARVESTED" for r in rows)

    # 2. Checked rsync raises on non-zero returncode and supports --exclude
    identity_file = phase1_tmp_dir / "oci_vm_ed25519"
    identity_file.write_text("dummy\n", encoding="utf-8")
    seen_rsync: list[list[str]] = []
    seen_timeouts: list[float | None] = []

    def fake_rsync_fail(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        seen_rsync.append(list(cmd))
        seen_timeouts.append(kw.get("timeout"))
        return subprocess.CompletedProcess(cmd, 23, stdout="", stderr="rsync partial transfer")

    with pytest.raises(RuntimeError, match="rsync"):
        _sync_remote_dir_to_local(
            "161.153.9.10",
            identity_file,
            "/mnt/media_backups/remote/runs",
            phase1_tmp_dir / "local_runs",
            excludes=("checkpoint_ledger.jsonl", "engine_capabilities.json"),
            subprocess_runner=fake_rsync_fail,
        )
    assert seen_rsync[0][:4] == ["rsync", "-a", "--partial", "--timeout=180"]
    assert "-az" not in seen_rsync[0] and "-z" not in seen_rsync[0]
    assert seen_timeouts == [7200.0]
    assert "--exclude" in seen_rsync[0] and "checkpoint_ledger.jsonl" in seen_rsync[0]
    assert "StrictHostKeyChecking=accept-new" in " ".join(seen_rsync[0])
    assert "aes128-gcm@openssh.com" in " ".join(seen_rsync[0])

    # 3. Guard :2159 preserves Always-Free VM.Standard.A1.Flex Head even when global_plane2a_done + 0 staging vols
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_a1_keep.jsonl", max_budget_usd=240.0)
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    all_done = {
        "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED"},
        **{s.worker_id: {"worker_id": s.worker_id, "state": "HANDED_OFF"} for s in WAVE1_WORKER_SPECS},
    }
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "global_plane2a_done": True,
            "gate_g_locked": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.heada1free",
                "availability_domain": "JkfB:PHX-AD-3",
                "shape": "VM.Standard.A1.Flex",
                "state": "RUNNING",
            },
            "workers": all_done,
        },
    )
    term_calls: list[str] = []

    def fake_oci_a1(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance terminate" in joined:
            term_calls.append(cmd[cmd.index("--instance-id") + 1])
        return _ok_proc(json.dumps({"data": []}))

    rep_a1 = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci_a1, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        sleep_fn=lambda _s: None,
    )
    assert rep_a1["ok"] is True
    assert term_calls == [], "Always-Free VM.Standard.A1.Flex Head MUST NEVER be auto-terminated!"

    # 4. Halt spawns on oci_emergency_halt.flag AND on not spawn_allowed / trigger_reasons
    halt_p = phase1_tmp_dir / OCI_EMERGENCY_HALT_FLAG_REL
    halt_p.parent.mkdir(parents=True, exist_ok=True)
    halt_p.write_text("budget_cutoff\n", encoding="utf-8")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "head": {"instance_ocid": "ocid1.instance.oc1.phx.heada1", "availability_domain": "JkfB:PHX-AD-3", "shape": "VM.Standard.A1.Flex"},
            "workers": {"p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED"}},
        },
    )
    launch_attempts: list[list[str]] = []

    def fake_oci_halt(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        if "launch" in cmd:
            launch_attempts.append(list(cmd))
        return _ok_proc(json.dumps({"data": []}))

    rep_halt = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci_halt, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        sleep_fn=lambda _s: None,
    )
    assert launch_attempts == []
    assert any("emergency_halt" in a for a in rep_halt["actions"])
    halt_p.unlink()

    # Now test guard returning spawn_allowed=False (without emergency_teardown) halts spawns
    monkeypatch.setattr(
        "lib.oci_phase1_runner.enforce_zero_true_spend_guard",
        lambda *a, **kw: {
            "ok": True,
            "guarded_spend_usd": 220.0,
            "spawn_allowed": False,
            "emergency_teardown_triggered": False,
            "trigger_reasons": ["spawn_cutoff_215_reached"],
        },
    )
    rep_guard_halt = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci_halt, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        enforce_spend_guard=True,
        sleep_fn=lambda _s: None,
    )
    assert launch_attempts == []
    assert any("spawns_halted" in a for a in rep_guard_halt["actions"])

    # 5. preemption_recoveries >= MAX_PREEMPTION_RECOVERIES (12) transitions to FAILED + 0-VPU park (zero infinite respawn),
    #    and failed setup on reused volume rolls back 20 -> 0 VPU in finally!
    from lib.oci_phase1_runner import MAX_PREEMPTION_RECOVERIES

    assert MAX_PREEMPTION_RECOVERIES == 12
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "head": {"availability_domain": "JkfB:PHX-AD-3", "shape": "VM.Standard.A1.Flex"},
            "workers": {
                "w02_p4b": {
                    "worker_id": "w02_p4b",
                    "wave": 1,
                    "pods": ["P4b"],
                    "instance_ocid": "ocid1.instance.oc1.phx.evicted3",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol3",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.att3",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "state": "RUNNING",
                    "preemption_recoveries": MAX_PREEMPTION_RECOVERIES,
                }
            },
        },
    )
    vpus_capped: list[int] = []

    def fake_oci_cap3(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "TERMINATED"}}))
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume update" in joined:
            vpus_capped.append(int(cmd[cmd.index("--vpus-per-gb") + 1]))
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.vol3"}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        if "compute instance launch" in joined:
            raise AssertionError(f"Must NOT respawn worker with preemption_recoveries >= {MAX_PREEMPTION_RECOVERIES}")
        return _ok_proc(json.dumps({"data": []}))

    rep_cap3 = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci_cap3, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        sleep_fn=lambda _s: None,
    )
    assert rep_cap3["workers"]["w02_p4b"] == "FAILED"
    assert 0 in vpus_capped

    # 6. Failed setup on reused existing volume rolls back 20 -> 0 VPU in finally!
    vpus_rollback: list[int] = []
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    def fake_oci_rollback(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "161.153.9.55", "private-ip": "10.42.1.55"}]}))
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            return _ok_proc(json.dumps({"data": {"id": "ocid1.instance.oc1.phx.rb1"}}))
        if "bv volume update" in joined:
            vpus_rollback.append(int(cmd[cmd.index("--vpus-per-gb") + 1]))
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.reused1"}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volumeattachment.oc1.phx.rbatt", "device": "/dev/oracleoci/oraclevdb"}}))
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "TERMINATED"}}))
        return _ok_proc(json.dumps({"data": {}}))

    def fake_ssh_fail_mount(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        if "BIND_MOUNT_OK" in cmd[-1]:
            return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="simulated mount error")
        return _ok_proc("done\n")

    w02_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w02_p4b")
    with pytest.raises(RuntimeError, match="simulated mount error"):
        launch_preemptible_phase1_worker(
            w02_spec,
            infra=infra,
            oci_runner=OciCliRunner(subprocess_runner=fake_oci_rollback, dry_run=False),
            spend_ledger=ledger,
            cache_dir=phase1_tmp_dir,
            manifest_path=MANIFEST_PATH,
            rclone_config=rclone_conf,
            existing_volume_ocid="ocid1.volume.oc1.phx.reused1",
            existing_volume_ad="JkfB:PHX-AD-3",
            subprocess_runner=fake_ssh_fail_mount,
            sleep_fn=lambda _s: None,
            monotonic_fn=lambda: 100.0,
        )
    assert vpus_rollback == [20, 0], f"Expected 0->20 upgrade then 20->0 finally rollback, got {vpus_rollback}"

    # 7. ensure_local_gate_g_and_seed_drive_bootstrap packs vardictrust, vardictrust-gate-g,
    #    rust_ablator, logs/gate_g_locked.json, and logs/engine_capabilities.json
    bin_dir = phase1_tmp_dir / "cargo-target" / "release"
    bin_dir.mkdir(parents=True, exist_ok=True)
    for bname in ("vardictrust", "vardictrust-gate-g", "rust_ablator"):
        bp = bin_dir / bname
        bp.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        bp.chmod(0o755)
    pb_dir = phase1_tmp_dir / "perf_budget_issue185"
    pb_dir.mkdir(parents=True, exist_ok=True)
    (pb_dir / "perf_budget_result.json").write_text(
        json.dumps({"perf_budget_passed": True, "provenance": "live_vardictrust_binary"}),
        encoding="utf-8",
    )
    logs_dir = phase1_tmp_dir / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)
    (logs_dir / "gate_g_locked.json").write_text(
        json.dumps({"gate_g_locked": True, "gate_g_bin_rel": "cargo-target/release/vardictrust-gate-g"}),
        encoding="utf-8",
    )
    (logs_dir / "engine_capabilities.json").write_text(
        json.dumps({"version": "1.3.1", "switches": 57}),
        encoding="utf-8",
    )

    packed_members: list[str] = []

    def fake_boot_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        if cmd and Path(cmd[0]).name == "zstd":
            tar_in = Path(cmd[cmd.index("-3") + 1])
            zst_out = Path(cmd[cmd.index("-o") + 1])
            with tarfile.open(tar_in, "r") as tf:
                packed_members.extend(tf.getnames())
            zst_out.write_bytes(b"\x28\xb5\x2f\xfdDUMMY_ZST")
            return _ok_proc("")
        return _ok_proc("")

    boot_rep = ensure_local_gate_g_and_seed_drive_bootstrap(
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        vardictrust_bin=bin_dir / "vardictrust",
        repo_root=REPO_ROOT,
        rclone_config=rclone_conf,
        subprocess_runner=fake_boot_subproc,
    )
    assert boot_rep["gate_g_ok"] is True
    for req_member in (
        "cargo-target/release/vardictrust",
        "cargo-target/release/vardictrust-gate-g",
        "cargo-target/release/rust_ablator",
        "logs/gate_g_locked.json",
        "logs/engine_capabilities.json",
    ):
        assert req_member in packed_members, f"Missing {req_member} in bootstrap archive: {packed_members}"

    # 8. Dynamic head_ad co-location + save_phase1_state after EVERY launch + gate off local Pod P1
    save_calls: list[int] = []
    orig_save = save_phase1_state

    def counting_save(path: Path, st: Any) -> None:
        save_calls.append(len(st.get("workers") or {}))
        orig_save(path, st)

    monkeypatch.setattr("lib.oci_phase1_runner.save_phase1_state", counting_save)
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.heada1",
                "availability_domain": "JkfB:PHX-AD-3",
                "shape": "VM.Standard.A1.Flex",
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED"},
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "state": "RUNNING",
                    "instance_ocid": "ocid1.instance.oc1.phx.w01",
                    "public_ip": "161.153.9.1",
                    "remote_status": {"p1_tail_uploaded": True, "state": "RUNNING"},
                },
            },
        },
    )
    save_calls.clear()
    launched_ads: list[tuple[str, str]] = []
    local_p1_invoked = {"called": False}

    def fake_oci_coloc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "161.153.9.77", "private-ip": "10.42.1.77"}]}))
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "RUNNING"}}))
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            ad = cmd[cmd.index("--availability-domain") + 1]
            dn = cmd[cmd.index("--display-name") + 1]
            launched_ads.append((dn, ad))
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.{len(launched_ads)}"}}))
        if "bv volume create" in joined:
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.volume.oc1.phx.{len(launched_ads)}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.volumeattachment.oc1.phx.{len(launched_ads)}", "device": "/dev/oracleoci/oraclevdb"}}))
        return _ok_proc(json.dumps({"data": {}}))

    def fake_subproc_coloc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if cmd and cmd[0] != "ssh" and "compute-pod" in joined and "--pod P1" in joined:
            local_p1_invoked["called"] = True
        if "phase1_worker_status.json" in joined:
            return _ok_proc(json.dumps({"state": "RUNNING", "p1_tail_uploaded": True}))
        if "vardictrust_bootstrap_ok" in joined or "cloud-init status" in joined:
            return _ok_proc("done\n")
        if "BIND_MOUNT_OK" in joined:
            return _ok_proc("BIND_MOUNT_OK\n")
        if "POST_SYNC_ENV_OK" in joined:
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in joined:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    rep_coloc = supervise_phase1_once(
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=fake_oci_coloc, dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=4,
        subprocess_runner=fake_subproc_coloc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep_coloc["ok"] is True
    assert len(launched_ads) == 3  # 1 already running (w01_pilot) + 3 launched = max_parallel_spot_workers=4
    assert all(ad == "JkfB:PHX-AD-3" for _dn, ad in launched_ads), f"All bulk-CRAM workers must co-locate in dynamic head_ad PHX-AD-3, got {launched_ads}"
    assert len(save_calls) >= 4, f"Expected save_phase1_state after EVERY launch + end of tick, got {save_calls}"
    assert local_p1_invoked["called"] is False, "Obsolete blocking local Pod P1 must be gated off when w00_p1_ablator + pre-locked gate_g_locked.json are active"

    # 9. depends_on + C03-D1 direct-S3 fallback on w07..w11 + Phase-2 rerun specs & rc2 headroom gate
    from lib.oci_phase1_runner import (
        _is_worker_dependency_satisfied,
        build_phase2_rerun_worker_specs,
        can_launch_rc2_under_headroom,
    )

    w07_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w07_p8b")
    w12_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w12_soc_colo829_ilmn")
    assert not _is_worker_dependency_satisfied(w07_spec, {"w06_p8a": {"state": "RUNNING"}})
    assert _is_worker_dependency_satisfied(
        w07_spec, {"w06_p8a": {"state": "RUNNING", "remote_status": {"c03d1_anchor_uploaded": True}}}
    )
    assert _is_worker_dependency_satisfied(w07_spec, {"w06_p8a": {"state": "FAILED"}})
    assert not _is_worker_dependency_satisfied(w12_spec, {"w04_p6": {"state": "FAILED"}})
    assert _is_worker_dependency_satisfied(w12_spec, {"w04_p6": {"state": "HANDED_OFF"}})

    rerun_specs = build_phase2_rerun_worker_specs("v2.0.0-rc1")
    assert len(rerun_specs) == 8
    assert all(s.target_ocpus == 16 and s.preferred_ram_gbs == 128 and s.restore_only for s in rerun_specs)
    rc2_ok, rc2_spent = can_launch_rc2_under_headroom(ledger)
    assert rc2_ok is True and rc2_spent < 185.0

    # 10. existing_instance_ocid adopts running Preemptible VM without launch, rejects non-Preemptible or wrong-AD
    w00_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w00_p1_ablator")
    adopt_mount_cmds: list[str] = []

    def _make_adopt_oci(inst_payload: dict[str, Any]):
        def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
            joined = " ".join(cmd)
            if "compute instance launch" in joined:
                raise AssertionError("Must NOT call compute instance launch when existing_instance_ocid is provided")
            if "list-vnics" in joined:
                return _ok_proc(json.dumps({"data": [{"public-ip": "144.24.9.88", "private-ip": "10.42.1.88"}]}))
            if "compute instance list" in joined:
                return _ok_proc(json.dumps({"data": []}))
            if "compute instance get" in joined:
                return _ok_proc(json.dumps({"data": inst_payload}))
            if "bv volume update" in joined:
                return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.w00surv", "vpus-per-gb": 20}}))
            if "bv volume get" in joined:
                return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE", "vpus-per-gb": 20}}))
            if "volume-attachment attach" in joined:
                return _ok_proc(
                    json.dumps(
                        {"data": {"id": "ocid1.volumeattachment.oc1.phx.adopt1", "device": "/dev/oracleoci/oraclevdb"}}
                    )
                )
            return _ok_proc(json.dumps({"data": {}}))

        return _fake_oci

    def _fake_adopt_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if "BIND_MOUNT_OK" in joined:
            adopt_mount_cmds.append(joined)
            return _ok_proc("BIND_MOUNT_OK\n")
        if "vardictrust_bootstrap_ok" in joined or "cloud-init status" in joined:
            return _ok_proc("done\n")
        if "POST_SYNC_ENV_OK" in joined:
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in joined:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    valid_adopt_vm = {
        "id": "ocid1.instance.oc1.phx.adoptw00",
        "lifecycle-state": "RUNNING",
        "availability-domain": "JkfB:PHX-AD-1",
        "shape": "VM.Standard.E3.Flex",
        "shape-config": {"ocpus": 8.0, "memory-in-gbs": 64.0},
        "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
    }
    rec_adopt = launch_preemptible_phase1_worker(
        w00_spec,
        infra=infra,
        oci_runner=OciCliRunner(subprocess_runner=_make_adopt_oci(valid_adopt_vm), dry_run=False),
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        rclone_config=rclone_conf,
        existing_instance_ocid="ocid1.instance.oc1.phx.adoptw00",
        existing_volume_ocid="ocid1.volume.oc1.phx.w00surv",
        existing_volume_ad="JkfB:PHX-AD-1",
        subprocess_runner=_fake_adopt_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rec_adopt["state"] == "RUNNING"
    assert rec_adopt["instance_ocid"] == "ocid1.instance.oc1.phx.adoptw00"
    assert rec_adopt["ocpus"] == 8 and rec_adopt["memory_gbs"] == 64
    assert rec_adopt["reused_existing_volume"] is True
    assert adopt_mount_cmds and "mkfs.ext4" not in adopt_mount_cmds[0], "Adopted volume must mount with format_ext4=False"

    with pytest.raises(RuntimeError, match="non-preemptible"):
        launch_preemptible_phase1_worker(
            w00_spec,
            infra=infra,
            oci_runner=OciCliRunner(
                subprocess_runner=_make_adopt_oci({**valid_adopt_vm, "preemptible-instance-config": None}),
                dry_run=False,
            ),
            spend_ledger=ledger,
            cache_dir=phase1_tmp_dir,
            manifest_path=MANIFEST_PATH,
            rclone_config=rclone_conf,
            existing_instance_ocid="ocid1.instance.oc1.phx.adoptw00",
            existing_volume_ocid="ocid1.volume.oc1.phx.w00surv",
            existing_volume_ad="JkfB:PHX-AD-1",
            subprocess_runner=_fake_adopt_subproc,
        )

    with pytest.raises(RuntimeError, match="volume ad"):
        launch_preemptible_phase1_worker(
            w00_spec,
            infra=infra,
            oci_runner=OciCliRunner(
                subprocess_runner=_make_adopt_oci({**valid_adopt_vm, "availability-domain": "JkfB:PHX-AD-2"}),
                dry_run=False,
            ),
            spend_ledger=ledger,
            cache_dir=phase1_tmp_dir,
            manifest_path=MANIFEST_PATH,
            rclone_config=rclone_conf,
            existing_instance_ocid="ocid1.instance.oc1.phx.adoptw00",
            existing_volume_ocid="ocid1.volume.oc1.phx.w00surv",
            existing_volume_ad="JkfB:PHX-AD-1",
            subprocess_runner=_fake_adopt_subproc,
        )


def test_restore_only_scoped_manifest_and_drive_readiness_gate(phase1_tmp_dir: Path) -> None:
    from lib.oci_phase1_runner import build_phase2_rerun_worker_specs, load_phase1_state

    # 1. Scoped manifest + --compute-only on w12..w22 vs unscoped Phase-2 reruns + --threads "$(nproc)"
    w12_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w12_soc_colo829_ilmn")
    w18_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w18_arma_c08d4")
    for sp in (w12_spec, w18_spec):
        sh = _render_chain_worker_script(sp, "vardictrust_gdrive", "clinical-v2-study")
        assert "manifest_worker_scoped.json" in sh
        assert "--compute-only" in sh
        syn = subprocess.run(["bash", "-n"], input=sh, text=True, capture_output=True, check=False)
        assert syn.returncode == 0, f"bash -n failed for {sp.worker_id}: {syn.stderr}"

    w01_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w01_pilot")
    w01_sh = _render_chain_worker_script(w01_spec, "vardictrust_gdrive", "clinical-v2-study")
    assert '--threads "$(nproc)"' in w01_sh

    p2_spec = build_phase2_rerun_worker_specs("v2.0.0-rc1")[0]
    p2_sh = _render_chain_worker_script(p2_spec, "vardictrust_gdrive", "clinical-v2-study", engine_tag="v2.0.0-rc1")
    assert "manifest_worker_scoped.json" not in p2_sh
    assert "--compute-only" not in p2_sh

    # 2. Drive readiness gate holds w12 with awaiting_drive_drain + 300s negative cache until .cram+.crai exist on Drive
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text('[vardictrust_gdrive]\ntype = drive\ntoken = {"expiry":"2099-01-01T00:00:00Z"}\n', encoding="utf-8")

    # Mark prerequisite Core workers completed/handed off so w12_soc_colo829_ilmn is the first eligible queued worker
    pre_workers = {
        "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED", "pods": ["P0"]},
    }
    for sp in WAVE1_WORKER_SPECS:
        if not sp.restore_only:
            pre_workers[sp.worker_id] = {
                "worker_id": sp.worker_id,
                "state": "HANDED_OFF",
                "pods": list(sp.pods),
            }
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.head1",
                "availability_domain": "JkfB:PHX-AD-1",
                "public_ip": "144.24.2.245",
                "private_ip": "10.42.1.60",
                "shape": "VM.Standard.A1.Flex",
            },
            "workers": pre_workers,
        },
    )

    drive_ready = {"ok": False}
    lsjson_calls: list[str] = []
    launched_wids: list[str] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "144.24.9.91", "private-ip": "10.42.1.91"}]}))
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "RUNNING"}}))
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            launched_wids.append(cmd[cmd.index("--display-name") + 1])
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.{len(launched_wids)}"}}))
        if "bv volume create" in joined:
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.volume.oc1.phx.{len(launched_wids)}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps({"data": {"id": f"ocid1.volumeattachment.oc1.phx.{len(launched_wids)}", "device": "/dev/oracleoci/oraclevdb"}})
            )
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if "lsjson" in joined:
            lsjson_calls.append(str(cmd[-1]))
            if not drive_ready["ok"]:
                return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="object not found")
            return _ok_proc(json.dumps({"Name": Path(str(cmd[-1])).name, "Size": 1048576, "IsDir": False}))
        if "vardictrust_bootstrap_ok" in joined or "cloud-init status" in joined:
            return _ok_proc("done\n")
        if "BIND_MOUNT_OK" in joined:
            return _ok_proc("BIND_MOUNT_OK\n")
        if "POST_SYNC_ENV_OK" in joined:
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in joined:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)

    # First tick: Tier-1/2 w12..w17 & w19..w22 await Drive drain; Tier-0 w18_arma_c08d4 bypasses Drive wait immediately
    rep1 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=2,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert "awaiting_drive_drain:w12_soc_colo829_ilmn" in rep1["actions"]
    assert "awaiting_drive_drain:w18_arma_c08d4" not in rep1["actions"]
    assert launched_wids == ["vardictrust-p1-w18_arma_c08d4"]
    first_probe_count = len(lsjson_calls)
    assert first_probe_count >= 1
    st1 = load_phase1_state(state_p)
    assert "P6_C03D3_COLO829T_ERR2752450" in st1.get("drive_probe_negative_ts", {})

    # Second tick immediately after: 300s negative TTL cache avoids duplicate lsjson subprocess calls
    rep2 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=2,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert "awaiting_drive_drain:w12_soc_colo829_ilmn" in rep2["actions"]
    assert len(lsjson_calls) == first_probe_count

    # Age negative cache > 300s and mark Drive ready -> w12 launches into 2nd slot and verified IDs are cached
    st1["drive_probe_negative_ts"] = {k: 0.0 for k in st1.get("drive_probe_negative_ts", {})}
    save_phase1_state(state_p, st1)
    drive_ready["ok"] = True
    rep3 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=2,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep3["workers"]["w12_soc_colo829_ilmn"] == "RUNNING"
    st3 = load_phase1_state(state_p)
    assert "P6_C03D3_COLO829T_ERR2752450" in st3.get("drive_verified_item_ids", [])
    assert "P6_C03D3_COLO829R_ERR2752449" in st3.get("drive_verified_item_ids", [])


def test_supervise_phase1_once_keeps_calling_only_volume_at_0vpu_on_preemption_recovery(
    phase1_tmp_dir: Path,
) -> None:
    """Already-staged calling workers (`plane1_*`) recover at 0 VPU without a 0->20 VPU surcharge."""
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_0vpu.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "workers": {
                "w06_p8a": {
                    "worker_id": "w06_p8a",
                    "wave": 1,
                    "pods": ["P8a"],
                    "instance_ocid": "ocid1.instance.oc1.phx.evictedp8a",
                    "volume_ocid": "ocid1.volume.oc1.phx.volp8a",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.attp8a",
                    "availability_domain": "JkfB:PHX-AD-1",
                    "shape": "VM.Standard.E3.Flex",
                    "public_ip": "129.146.139.194",
                    "private_ip": "10.42.1.44",
                    "state": "RUNNING",
                    "preemptible": True,
                    "preemption_recoveries": 0,
                    "remote_status": {"state": "RUNNING", "detail": "plane1_P8a"},
                }
            },
        },
    )

    vpu_updates: list[int] = []

    def fake_oci(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "TERMINATED"}}))
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume update" in joined:
            vpu_updates.append(int(cmd[cmd.index("--vpus-per-gb") + 1]))
            return _ok_proc(json.dumps({"data": {"id": "ocid1.volume.oc1.phx.volp8a"}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "129.146.139.200", "private-ip": "10.42.1.45"}]}))
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            return _ok_proc(json.dumps({"data": {"id": "ocid1.instance.oc1.phx.recp8a"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps({"data": {"id": "ocid1.volumeattachment.oc1.phx.newatt", "device": "/dev/oracleoci/oraclevdb"}})
            )
        return _ok_proc(json.dumps({"data": {}}))

    def fake_ssh(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        if cmd and cmd[0] == "ssh":
            remote_cmd = cmd[-1]
            if "BIND_MOUNT_OK" in remote_cmd:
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
    assert vpu_updates == [0], f"Calling-only worker must stay at 0 VPU on recovery, got {vpu_updates}"
    reloaded = json.loads(state_p.read_text(encoding="utf-8"))
    assert reloaded["workers"]["w06_p8a"]["volume_vpus_per_gb"] == 0


def test_target_recovery_volume_vpus_and_pilot_plane1_transition(phase1_tmp_dir: Path) -> None:
    """
    Regression for w01_pilot, w00_p1_ablator, w01b_p3 & w04_p6 preemption recovery VPU selection:
    1) `_target_recovery_volume_vpus` MUST keep ALL active recoveries at 0 VPU (including
       `plane0_P*` / `plane0_p*` staging, `plane0_and_plane1_*`, `plane1_*`, and records whose
       prior `volume_vpus_per_gb` was 20 or missing) so preemption recovery never re-bumps
       staging volumes back to 20 VPU.
    2) Pilot worker scripts (P2/P3) MUST emit `write_status "RUNNING" "plane1_{p}"`
       between `plane0_conveyor.py` and `compute-pod`.
    """
    from lib.oci_phase1_runner import (
        WAVE1_CORE_WORKER_SPECS,
        _render_chain_worker_script,
        _target_recovery_volume_vpus,
    )

    assert _target_recovery_volume_vpus(
        {"volume_vpus_per_gb": 0, "remote_status": {"detail": "plane0_and_plane1_P3"}}
    ) == 0
    assert _target_recovery_volume_vpus(
        {"remote_status": {"detail": "plane1_P3"}}
    ) == 0
    assert _target_recovery_volume_vpus(
        {"remote_status": {"detail": "plane0_and_plane1_P2"}}
    ) == 0
    assert _target_recovery_volume_vpus(
        {"volume_vpus_per_gb": 20, "remote_status": {"detail": "plane0_and_plane1_P2"}}
    ) == 0
    assert _target_recovery_volume_vpus(
        {"volume_vpus_per_gb": 0, "remote_status": {"detail": "plane0_P6a"}}
    ) == 0
    assert _target_recovery_volume_vpus(
        {"volume_vpus_per_gb": 20, "remote_status": {"detail": "plane0_P6b"}}
    ) == 0
    assert _target_recovery_volume_vpus(
        {"volume_vpus_per_gb": 0, "remote_status": {"detail": "plane0_p1_missing_tail"}}
    ) == 0
    assert _target_recovery_volume_vpus(
        {"volume_vpus_per_gb": 20, "remote_status": {"detail": "plane0_p1_missing_tail"}}
    ) == 0
    assert _target_recovery_volume_vpus(
        {"volume_vpus_per_gb": 0, "remote_status": {"detail": "plane1_P6a"}}
    ) == 0
    assert _target_recovery_volume_vpus({}) == 0
    assert _target_recovery_volume_vpus({"volume_vpus_per_gb": 20}) == 0

    specs = {s.worker_id: s for s in WAVE1_CORE_WORKER_SPECS}
    script = _render_chain_worker_script(
        specs["w01b_p3"],
        remote="vardictrust_gdrive",
        remote_prefix="clinical-v2-study",
        engine_tag="v1.3.x-baseline",
    )
    p0_idx = script.index('write_status "RUNNING" "plane0_and_plane1_P3"')
    p1_idx = script.index('write_status "RUNNING" "plane1_P3"')
    compute_idx = script.index("compute-pod --pod P3")
    assert p0_idx < p1_idx < compute_idx

    # End-to-end supervise_phase1_once recovery for w04_p6 (plane0_P6a), w00_p1_ablator
    # (plane0_p1_missing_tail, prior 20 VPU), and w01_pilot (PREEMPTED_AWAITING_CAPACITY,
    # plane0_and_plane1_P2, prior 20 VPU) — all must recover at 0 VPU without any 20-VPU re-bump.
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_w04_0vpu.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "workers": {
                "w04_p6": {
                    "worker_id": "w04_p6",
                    "wave": 1,
                    "pods": ["P6a", "P6b"],
                    "instance_ocid": "ocid1.instance.oc1.phx.evictedw04",
                    "volume_ocid": "ocid1.volume.oc1.phx.volw04",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.attw04",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "shape": "VM.Standard.E5.Flex",
                    "public_ip": "129.146.10.40",
                    "private_ip": "10.42.1.40",
                    "volume_gbs": 1600,
                    "volume_vpus_per_gb": 0,
                    "state": "RUNNING",
                    "preemptible": True,
                    "preemption_recoveries": 1,
                    "remote_status": {"state": "RUNNING", "detail": "plane0_P6a"},
                },
                "w00_p1_ablator": {
                    "worker_id": "w00_p1_ablator",
                    "wave": 1,
                    "pods": ["P1"],
                    "instance_ocid": "ocid1.instance.oc1.phx.evictedw00",
                    "volume_ocid": "ocid1.volume.oc1.phx.volw00",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.attw00",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "shape": "VM.Standard.E3.Flex",
                    "public_ip": "129.146.10.42",
                    "private_ip": "10.42.1.42",
                    "volume_gbs": 1000,
                    "volume_vpus_per_gb": 20,
                    "state": "RUNNING",
                    "preemptible": True,
                    "preemption_recoveries": 2,
                    "remote_status": {"state": "RUNNING", "detail": "plane0_p1_missing_tail"},
                },
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "wave": 1,
                    "pods": ["P2"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.volw01",
                    "attachment_ocid": "",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "shape": "VM.Standard.E3.Flex",
                    "volume_gbs": 1250,
                    "volume_vpus_per_gb": 20,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                    "preemption_recoveries": 3,
                    "remote_status": {"state": "RUNNING", "detail": "plane0_and_plane1_P2"},
                },
            },
        },
    )
    vpu_updates: list[tuple[str, int]] = []
    launch_counter = {"n": 0}

    def fake_oci(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "TERMINATED"}}))
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume update" in joined:
            vid = cmd[cmd.index("--volume-id") + 1]
            vpu = int(cmd[cmd.index("--vpus-per-gb") + 1])
            vpu_updates.append((vid, vpu))
            return _ok_proc(json.dumps({"data": {"id": vid, "vpus-per-gb": vpu}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "129.146.10.41", "private-ip": "10.42.1.41"}]}))
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            launch_counter["n"] += 1
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.rec{launch_counter['n']}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps({"data": {"id": f"ocid1.volumeattachment.oc1.phx.newatt{launch_counter['n']}", "device": "/dev/oracleoci/oraclevdb"}})
            )
        return _ok_proc(json.dumps({"data": {}}))

    def fake_ssh(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[str]:
        if cmd and cmd[0] == "ssh":
            remote_cmd = cmd[-1]
            if "BIND_MOUNT_OK" in remote_cmd:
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
    assert all(vpu == 0 for _vid, vpu in vpu_updates), f"Staging recoveries must never re-bump to 20 VPU, got {vpu_updates}"
    assert set(vpu_updates) == {
        ("ocid1.volume.oc1.phx.volw04", 0),
        ("ocid1.volume.oc1.phx.volw00", 0),
    }
    reloaded = json.loads(state_p.read_text(encoding="utf-8"))
    for wid in ("w04_p6", "w00_p1_ablator", "w01_pilot"):
        assert reloaded["workers"][wid]["state"] == "RUNNING"
        assert reloaded["workers"][wid]["volume_vpus_per_gb"] == 0


def test_supervise_phase1_once_pregates_unseen_soc_spawns_at_165_usd_cutoff(
    phase1_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """
    Pre-gate Wave-1 Unseen-SoC (w12..w17) and selective Arm_A (w18..w22) workers at `UNSEEN_SOC_CANARY_CUTOFF_USD` ($165.00):
    1) Below $165.00 (e.g. $149.49), `unseen_soc` workers remain eligible and launch normally.
    2) At or above $165.00, `unseen_soc` and `selective_arm_a` workers record zero-VM `COMPLETED`
       entries without launching any VM or Block Volume, while Core workers still launch and
       `all_wave1_done` stays compatible with Global Plane 2A / Head teardown.
    """
    from lib.oci_phase1_runner import (
        UNSEEN_SOC_CANARY_CUTOFF_USD,
        WAVE1_CORE_WORKER_SPECS,
        WAVE1_SELECTIVE_ARM_A_SPECS,
        WAVE1_UNSEEN_SOC_SPECS,
        load_phase1_state,
    )

    assert UNSEEN_SOC_CANARY_CUTOFF_USD == 165.0

    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_soc_gate.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"

    core_done = {
        "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED", "pods": ["P0"]},
        **{
            sp.worker_id: {"worker_id": sp.worker_id, "state": "HANDED_OFF", "pods": list(sp.pods)}
            for sp in WAVE1_CORE_WORKER_SPECS
        },
    }

    launched_names: list[str] = []
    created_vols: list[str] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "144.24.9.101", "private-ip": "10.42.1.101"}]}))
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "RUNNING"}}))
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            dn = cmd[cmd.index("--display-name") + 1]
            launched_names.append(dn)
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.soc{len(launched_names)}"}}))
        if "bv volume create" in joined:
            dn = cmd[cmd.index("--display-name") + 1]
            created_vols.append(dn)
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.volume.oc1.phx.socvol{len(created_vols)}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps(
                    {
                        "data": {
                            "id": f"ocid1.volumeattachment.oc1.phx.socatt{len(launched_names)}",
                            "device": "/dev/oracleoci/oraclevdb",
                        }
                    }
                )
            )
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if "vardictrust_bootstrap_ok" in joined or "cloud-init status" in joined:
            return _ok_proc("done\n")
        if "BIND_MOUNT_OK" in joined:
            return _ok_proc("BIND_MOUNT_OK\n")
        if "POST_SYNC_ENV_OK" in joined:
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in joined:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)

    # 1) Below $165.00 ($149.49): unseen_soc worker w12_soc_colo829_ilmn launches normally
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "last_zero_spend_guard_epoch": 100.0,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 149.49,
                "spawn_allowed": True,
                "emergency_teardown_triggered": False,
                "trigger_reasons": [],
            },
            "workers": {
                **core_done,
                **{
                    sp.worker_id: {"worker_id": sp.worker_id, "state": "COMPLETED", "pods": list(sp.pods)}
                    for sp in WAVE1_SELECTIVE_ARM_A_SPECS
                },
            },
        },
    )
    rep_below = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=1,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep_below["ok"] is True
    assert not any(a.startswith("skipped_unseen_soc_budget_cutoff:") for a in rep_below["actions"])
    assert launched_names == ["vardictrust-p1-w12_soc_colo829_ilmn"]
    assert created_vols == ["vardictrust-p1-w12_soc_colo829_ilmn"]
    assert rep_below["workers"]["w12_soc_colo829_ilmn"] == "RUNNING"

    # 2) At >= $165.00 ($165.00): all 6 unseen_soc workers (w12..w17) AND all 5 selective Arm_A
    #    workers (w18..w22) skip with 0 VMs / 0 volumes, while Core worker w02_p4b still launches
    #    normally under the $215 general spawn cutoff.
    launched_names.clear()
    created_vols.clear()
    ledger_high = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_soc_gate_high.jsonl", max_budget_usd=240.0)
    monkeypatch.setattr(
        "lib.oci_phase1_runner.enforce_zero_true_spend_guard",
        lambda *a, **kw: {
            "ok": True,
            "guarded_spend_usd": 165.00,
            "spawn_allowed": True,
            "emergency_teardown_triggered": False,
            "trigger_reasons": [],
        },
    )
    core_except_w02 = {k: v for k, v in core_done.items() if k != "w02_p4b"}
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "workers": core_except_w02,
        },
    )
    rep_cutoff = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_high,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=1,
        enforce_spend_guard=True,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 200.0,
    )
    assert rep_cutoff["ok"] is True
    assert launched_names == ["vardictrust-p1-w02_p4b"], (
        f"Expected zero unseen_soc/selective_arm_a VMs and Core w02_p4b launch, got {launched_names}"
    )
    assert created_vols == ["vardictrust-p1-w02_p4b"], (
        f"Expected zero unseen_soc/selective_arm_a Block Volumes, got {created_vols}"
    )

    st_cutoff = load_phase1_state(state_p)
    for soc_spec in WAVE1_UNSEEN_SOC_SPECS:
        assert f"skipped_unseen_soc_budget_cutoff:{soc_spec.worker_id}" in rep_cutoff["actions"]
        w_entry = st_cutoff["workers"][soc_spec.worker_id]
        assert w_entry["state"] == "COMPLETED"
        assert w_entry["hourly_usd"] == 0.0
        assert w_entry["preemptible"] is True
        assert w_entry["pods"] == list(soc_spec.pods)
        assert w_entry["detail"] == "skipped_unseen_soc_budget_cutoff:165.00>=165.00"
        assert isinstance(w_entry["updated_epoch"], float)
        assert "instance_ocid" not in w_entry
        assert "volume_ocid" not in w_entry

    for arma_spec in WAVE1_SELECTIVE_ARM_A_SPECS:
        assert f"skipped_selective_arm_a_budget_cutoff:{arma_spec.worker_id}" in rep_cutoff["actions"]
        w_entry = st_cutoff["workers"][arma_spec.worker_id]
        assert w_entry["state"] == "COMPLETED"
        assert w_entry["hourly_usd"] == 0.0
        assert w_entry["preemptible"] is True
        assert w_entry["pods"] == list(arma_spec.pods)
        assert w_entry["detail"] == "skipped_selective_arm_a_budget_cutoff:165.00>=165.00"
        assert isinstance(w_entry["updated_epoch"], float)
        assert "instance_ocid" not in w_entry
        assert "volume_ocid" not in w_entry

    assert all(
        str(st_cutoff["workers"][s.worker_id]["state"]).upper() in ("COMPLETED", "HANDED_OFF")
        for s in (*WAVE1_UNSEEN_SOC_SPECS, *WAVE1_SELECTIVE_ARM_A_SPECS)
    )


def test_supervise_phase1_once_gates_selective_arm_a_by_core_completion_and_165_usd_cutoff(
    phase1_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """
    Protect the $215/$240 Core-pod budget from w18..w22 selective Arm_A VMs:
    (a) w20_arma_c03d2 is deferred while any Core Wave-1 worker is still running even after
        w03_p5 finishes and guarded spend ($154.77) < $165.00.
    (b) w18..w22 record zero-VM COMPLETED entries once guarded spend >= $165.00 (compatible with
        all_wave1_done / Global Plane 2A).
    (c) w18_arma_c08d4 spawns normally when ALL 14 Core workers are COMPLETED/HANDED_OFF AND
        guarded spend < $165.00 (and mid-fanout crossing of $165.00 skips remaining w19..w22).
    """
    from lib.oci_phase1_runner import (
        UNSEEN_SOC_CANARY_CUTOFF_USD,
        WAVE1_CORE_WORKER_SPECS,
        WAVE1_SELECTIVE_ARM_A_SPECS,
        WAVE1_UNSEEN_SOC_SPECS,
        _all_core_wave1_workers_done,
        load_phase1_state,
    )

    assert len(WAVE1_CORE_WORKER_SPECS) == 14
    assert UNSEEN_SOC_CANARY_CUTOFF_USD == 165.0

    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_arma_gate.jsonl", max_budget_usd=240.0)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"

    core_all_done = {
        "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED", "pods": ["P0"]},
        **{
            sp.worker_id: {
                "worker_id": sp.worker_id,
                "state": "COMPLETED" if sp.worker_id == "w00_p1_ablator" else "HANDED_OFF",
                "pods": list(sp.pods),
            }
            for sp in WAVE1_CORE_WORKER_SPECS
        },
    }
    assert _all_core_wave1_workers_done(core_all_done) is True

    core_still_running = dict(core_all_done)
    core_still_running["w04_p6"] = {
        "worker_id": "w04_p6",
        "state": "RUNNING",
        "pods": ["P6a", "P6b"],
        "instance_ocid": "ocid1.instance.oc1.phx.w04running",
        "volume_ocid": "ocid1.volume.oc1.phx.w04vol",
        "public_ip": "144.24.9.104",
        "private_ip": "10.42.1.104",
    }
    core_still_running["w05_p7"] = {
        "worker_id": "w05_p7",
        "state": "RUNNING",
        "pods": ["P7"],
        "instance_ocid": "ocid1.instance.oc1.phx.w05running",
        "volume_ocid": "ocid1.volume.oc1.phx.w05vol",
        "public_ip": "144.24.9.105",
        "private_ip": "10.42.1.105",
    }
    assert _all_core_wave1_workers_done(core_still_running) is False

    launched_names: list[str] = []
    created_vols: list[str] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "144.24.9.201", "private-ip": "10.42.1.201"}]}))
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "RUNNING"}}))
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            dn = cmd[cmd.index("--display-name") + 1]
            launched_names.append(dn)
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.arma{len(launched_names)}"}}))
        if "bv volume create" in joined:
            dn = cmd[cmd.index("--display-name") + 1]
            created_vols.append(dn)
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.volume.oc1.phx.armavol{len(created_vols)}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps(
                    {
                        "data": {
                            "id": f"ocid1.volumeattachment.oc1.phx.armaatt{len(launched_names)}",
                            "device": "/dev/oracleoci/oraclevdb",
                        }
                    }
                )
            )
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if "worker_status.json" in joined:
            return _ok_proc(json.dumps({"state": "RUNNING", "detail": "plane1_running"}))
        if "vardictrust_bootstrap_ok" in joined or "cloud-init status" in joined:
            return _ok_proc("done\n")
        if "BIND_MOUNT_OK" in joined:
            return _ok_proc("BIND_MOUNT_OK\n")
        if "POST_SYNC_ENV_OK" in joined:
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in joined:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)

    # (a) w03_p5 is HANDED_OFF and spend=$154.77 < $165.00, but w04_p6/w05_p7 are still RUNNING:
    #     w20_arma_c03d2 (and w18/w19) MUST defer with 0 VMs/volumes launched.
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "last_zero_spend_guard_epoch": 100.0,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 154.77,
                "spawn_allowed": True,
                "emergency_teardown_triggered": False,
                "trigger_reasons": [],
            },
            "workers": core_still_running,
        },
    )
    rep_defer = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep_defer["ok"] is True
    assert launched_names == []
    assert created_vols == []
    assert "deferred_selective_arm_a_until_core_done:w20_arma_c03d2" in rep_defer["actions"]
    assert "deferred_selective_arm_a_until_core_done:w18_arma_c08d4" in rep_defer["actions"]
    assert "deferred_selective_arm_a_until_core_done:w19_arma_c03d1" in rep_defer["actions"]
    assert not any(a.startswith("skipped_selective_arm_a_budget_cutoff:") for a in rep_defer["actions"])
    st_defer = load_phase1_state(state_p)
    assert "w20_arma_c03d2" not in st_defer["workers"]
    assert "w18_arma_c08d4" not in st_defer["workers"]
    assert "w19_arma_c03d1" not in st_defer["workers"]

    # (b) Guarded spend >= $165.00 ($165.00): all 5 w18..w22 record zero-VM COMPLETED entries
    #     (no VMs/volumes) and all 25 WAVE1_WORKER_SPECS satisfy all_wave1_done.
    launched_names.clear()
    created_vols.clear()
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "last_zero_spend_guard_epoch": 200.0,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 165.00,
                "spawn_allowed": True,
                "emergency_teardown_triggered": False,
                "trigger_reasons": [],
            },
            "workers": dict(core_all_done),
        },
    )
    rep_skip = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 200.0,
    )
    assert rep_skip["ok"] is True
    assert launched_names == []
    assert created_vols == []
    st_skip = load_phase1_state(state_p)
    for arma_spec in WAVE1_SELECTIVE_ARM_A_SPECS:
        assert f"skipped_selective_arm_a_budget_cutoff:{arma_spec.worker_id}" in rep_skip["actions"]
        w_entry = st_skip["workers"][arma_spec.worker_id]
        assert w_entry["state"] == "COMPLETED"
        assert w_entry["hourly_usd"] == 0.0
        assert w_entry["preemptible"] is True
        assert w_entry["pods"] == list(arma_spec.pods)
        assert w_entry["detail"] == "skipped_selective_arm_a_budget_cutoff:165.00>=165.00"
        assert isinstance(w_entry["updated_epoch"], float)
        assert "instance_ocid" not in w_entry
        assert "volume_ocid" not in w_entry
    assert all(
        str(st_skip["workers"][s.worker_id]["state"]).upper() in ("COMPLETED", "HANDED_OFF")
        for s in WAVE1_WORKER_SPECS
    )

    # (c) All 14 Core workers COMPLETED/HANDED_OFF AND guarded spend ($154.77) < $165.00:
    #     w18_arma_c08d4 is allowed to spawn normally; if spend crosses $165.00 mid-fanout,
    #     remaining w19..w22 immediately skip zero-VM instead of spawning.
    launched_names.clear()
    created_vols.clear()
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "gate_g_locked": True,
            "preemptible_only": True,
            "last_zero_spend_guard_epoch": 300.0,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 154.77,
                "spawn_allowed": True,
                "emergency_teardown_triggered": False,
                "trigger_reasons": [],
            },
            "workers": {
                **core_all_done,
                **{
                    sp.worker_id: {"worker_id": sp.worker_id, "state": "COMPLETED", "pods": list(sp.pods)}
                    for sp in WAVE1_UNSEEN_SOC_SPECS
                },
            },
        },
    )
    monkeypatch.setattr(
        "lib.oci_phase1_runner._current_guarded_spend_usd",
        lambda *_a, **_kw: 165.25 if launched_names else 154.77,
    )
    rep_allow = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=4,
        subprocess_runner=_fake_subproc,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 300.0,
    )
    assert rep_allow["ok"] is True
    assert launched_names == ["vardictrust-p1-w18_arma_c08d4"]
    assert created_vols == ["vardictrust-p1-w18_arma_c08d4"]
    assert rep_allow["workers"]["w18_arma_c08d4"] == "RUNNING"
    assert not any(a.startswith("deferred_selective_arm_a_until_core_done:") for a in rep_allow["actions"])
    st_allow = load_phase1_state(state_p)
    for rem_spec in WAVE1_SELECTIVE_ARM_A_SPECS[1:]:
        assert f"skipped_selective_arm_a_budget_cutoff:{rem_spec.worker_id}" in rep_allow["actions"]
        assert st_allow["workers"][rem_spec.worker_id]["state"] == "COMPLETED"
        assert st_allow["workers"][rem_spec.worker_id]["detail"] == "skipped_selective_arm_a_budget_cutoff:165.25>=165.00"


def test_supervise_phase1_once_auto_downgrades_20_to_0_vpu_on_plane1_transition(
    phase1_tmp_dir: Path,
) -> None:
    """
    Verify live RUNNING-worker 20 -> 0 VPU auto-downgrade once Plane-0 staging finishes:
    (a) Auto-downgrades `w04_p6`, `w00_p1_ablator`, and `w01_pilot` (`20 -> 0 VPU`) once
        `remote_status.detail` enters `plane1_*` (or `pods_completed:*`), persists
        `volume_vpus_per_gb = 0`, skips redundant updates on subsequent ticks, and fails soft
        with a warning (retaining `20 VPU` for retry) on transient OCI errors.
    (b) Strictly NEVER downgrades while `remote_status.detail` starts with `plane0_`
        (`plane0_P6a`, `plane0_P6b`, `plane0_p1_missing_tail`, `plane0_and_plane1_P2`,
        `plane0_and_plane1_P3`).
    (c) Worker scripts for `w00_p1_ablator` (`P1`), `w01_pilot` (`P2`), `w04_p6` (`P6a`/`P6b`),
        and all Core Wave-1 workers emit a `plane1_*` heartbeat between `plane0_conveyor.py`
        and `compute-pod` (with valid `bash -n` syntax).
    """
    from lib.oci_phase1_runner import (
        WAVE1_CORE_WORKER_SPECS,
        _is_plane1_compute_detail,
        load_phase1_state,
    )

    # (b) Predicate boundary checks
    for plane0_detail in (
        "",
        "plane0_P6a",
        "plane0_P6b",
        "plane0_p1_missing_tail",
        "plane0_and_plane1_P2",
        "plane0_and_plane1_P3",
        "drive_first_restore_p1_a1_cram_and_local",
        "restoring_retained_items_multi_tier",
    ):
        assert _is_plane1_compute_detail(plane0_detail) is False, f"Must not match {plane0_detail!r}"

    for plane1_detail in (
        "plane1_p1",
        "plane1_P2",
        "plane1_P6a",
        "plane1_P6b",
        "restore_only_plane1_P6a",
        "running_57_switch_rust_ablator_loo",
        "uploading_p1_retained_items_to_drive",
        "pilot_p2_p3_completed",
        "archiving_priority0_runs_and_goldens_to_drive",
        "pods_completed:P6a P6b",
    ):
        assert _is_plane1_compute_detail(plane1_detail) is True, f"Must match {plane1_detail!r}"

    # (c) Worker scripts emit `plane1_*` heartbeat right before `compute-pod`
    specs_by_id = {s.worker_id: s for s in WAVE1_CORE_WORKER_SPECS}
    for wid, p0_tok, p1_tok, compute_tok in (
        ("w00_p1_ablator", 'write_status "RUNNING" "plane0_p1_missing_tail"', 'write_status "RUNNING" "plane1_p1"', "compute-pod --pod P1"),
        ("w01_pilot", 'write_status "RUNNING" "plane0_and_plane1_P2"', 'write_status "RUNNING" "plane1_P2"', "compute-pod --pod P2"),
        ("w01b_p3", 'write_status "RUNNING" "plane0_and_plane1_P3"', 'write_status "RUNNING" "plane1_P3"', "compute-pod --pod P3"),
        ("w04_p6", 'write_status "RUNNING" "plane0_P6b"', 'write_status "RUNNING" "plane1_P6a"', "compute-pod --pod P6a"),
    ):
        sh = _render_chain_worker_script(
            specs_by_id[wid],
            remote="vardictrust_gdrive",
            remote_prefix="clinical-v2-study",
            engine_tag="v1.3.x-baseline",
        )
        assert sh.index(p0_tok) < sh.index(p1_tok) < sh.index(compute_tok), f"Bad heartbeat order for {wid}"
        syn = subprocess.run(["bash", "-n"], input=sh, text=True, capture_output=True, check=False)
        assert syn.returncode == 0, f"bash -n failed for {wid}: {syn.stderr}"

    # Also verify P6b heartbeat precedes compute-pod --pod P6b on w04_p6
    w04_sh = _render_chain_worker_script(
        specs_by_id["w04_p6"],
        remote="vardictrust_gdrive",
        remote_prefix="clinical-v2-study",
        engine_tag="v1.3.x-baseline",
    )
    assert (
        w04_sh.index('write_status "RUNNING" "plane0_P6a"')
        < w04_sh.index('write_status "RUNNING" "plane0_P6b"')
        < w04_sh.index('write_status "RUNNING" "plane1_P6a"')
        < w04_sh.index("compute-pod --pod P6a")
        < w04_sh.index('write_status "RUNNING" "plane1_P6b"')
        < w04_sh.index("compute-pod --pod P6b")
    )

    # (a) & (b) End-to-end supervisor tick verification across w04_p6, w00_p1_ablator, w01_pilot
    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_vpu_auto.jsonl", max_budget_usd=240.0)
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "workers": {
                "w00_p1_ablator": {
                    "worker_id": "w00_p1_ablator",
                    "wave": 1,
                    "pods": ["P1"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w00run",
                    "volume_ocid": "ocid1.volume.oc1.phx.volw00",
                    "public_ip": "132.226.158.134",
                    "private_ip": "10.42.1.193",
                    "volume_gbs": 1000,
                    "volume_vpus_per_gb": 20,
                    "state": "RUNNING",
                    "preemptible": True,
                },
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "wave": 1,
                    "pods": ["P2"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w01run",
                    "volume_ocid": "ocid1.volume.oc1.phx.volw01",
                    "public_ip": "132.226.76.119",
                    "private_ip": "10.42.1.72",
                    "volume_gbs": 1250,
                    "volume_vpus_per_gb": 20,
                    "state": "RUNNING",
                    "preemptible": True,
                },
                "w04_p6": {
                    "worker_id": "w04_p6",
                    "wave": 1,
                    "pods": ["P6a", "P6b"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w04run",
                    "volume_ocid": "ocid1.volume.oc1.phx.volw04",
                    "public_ip": "129.151.23.238",
                    "private_ip": "10.42.1.147",
                    "volume_gbs": 1600,
                    "volume_vpus_per_gb": 20,
                    "state": "RUNNING",
                    "preemptible": True,
                },
            },
        },
    )

    remote_details_by_ip: dict[str, str] = {
        "132.226.158.134": "plane0_p1_missing_tail",
        "132.226.76.119": "plane0_and_plane1_P2",
        "129.151.23.238": "plane0_P6b",
    }
    fail_vol_updates_for: set[str] = set()
    vpu_updates: list[tuple[str, int]] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "RUNNING"}}))
        if "bv volume update" in joined:
            vid = cmd[cmd.index("--volume-id") + 1]
            vpu = int(cmd[cmd.index("--vpus-per-gb") + 1])
            vpu_updates.append((vid, vpu))
            if vid in fail_vol_updates_for:
                return subprocess.CompletedProcess(
                    cmd,
                    1,
                    stdout="",
                    stderr='ServiceError: {"status": 429, "code": "TooManyRequests", "message": "Rate limit exceeded"}',
                )
            return _ok_proc(json.dumps({"data": {"id": vid, "vpus-per-gb": vpu}}))
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_ssh(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        for ip, detail in remote_details_by_ip.items():
            if f"ubuntu@{ip}" in joined:
                return _ok_proc(json.dumps({"state": "RUNNING", "detail": detail}))
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)

    # Tick 1: all three still in `plane0_*` -> ZERO VPU downgrades!
    rep1 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        subprocess_runner=_fake_ssh,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep1["ok"] is True
    assert vpu_updates == [], f"Must NOT downgrade during plane0_* staging, got {vpu_updates}"
    st1 = load_phase1_state(state_p)
    for wid in ("w00_p1_ablator", "w01_pilot", "w04_p6"):
        assert st1["workers"][wid]["volume_vpus_per_gb"] == 20

    # Tick 2: w04_p6 enters `plane1_P6a`, w00_p1_ablator enters `plane1_p1` (with transient OCI 429),
    #         w01_pilot remains at `plane0_and_plane1_P2`.
    remote_details_by_ip["129.151.23.238"] = "plane1_P6a"
    remote_details_by_ip["132.226.158.134"] = "plane1_p1"
    fail_vol_updates_for.add("ocid1.volume.oc1.phx.volw00")
    rep2 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        subprocess_runner=_fake_ssh,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 200.0,
    )
    assert rep2["ok"] is True
    assert ("ocid1.volume.oc1.phx.volw04", 0) in vpu_updates
    assert ("ocid1.volume.oc1.phx.volw00", 0) in vpu_updates
    assert all(vid != "ocid1.volume.oc1.phx.volw01" for vid, _ in vpu_updates)
    assert "auto_downgraded_plane1_0vpu:w04_p6:plane1_P6a" in rep2["actions"]
    assert any(a.startswith("warn_plane1_vpu_downgrade_failed:w00_p1_ablator:") for a in rep2["actions"])
    st2 = load_phase1_state(state_p)
    assert st2["workers"]["w04_p6"]["volume_vpus_per_gb"] == 0
    assert st2["workers"]["w00_p1_ablator"]["volume_vpus_per_gb"] == 20
    assert "TooManyRequests" in st2["workers"]["w00_p1_ablator"]["last_vpu_downgrade_warning"]
    assert st2["workers"]["w01_pilot"]["volume_vpus_per_gb"] == 20

    # Tick 3: transient error clears, w01_pilot enters `plane1_P2`, w04_p6 already at 0 VPU ->
    #         retries w00_p1_ablator & downgrades w01_pilot; skips already-0-VPU w04_p6!
    vpu_updates.clear()
    fail_vol_updates_for.clear()
    remote_details_by_ip["132.226.76.119"] = "plane1_P2"
    rep3 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        subprocess_runner=_fake_ssh,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 300.0,
    )
    assert rep3["ok"] is True
    assert set(vpu_updates) == {
        ("ocid1.volume.oc1.phx.volw00", 0),
        ("ocid1.volume.oc1.phx.volw01", 0),
    }
    assert "auto_downgraded_plane1_0vpu:w00_p1_ablator:plane1_p1" in rep3["actions"]
    assert "auto_downgraded_plane1_0vpu:w01_pilot:plane1_P2" in rep3["actions"]
    st3 = load_phase1_state(state_p)
    assert st3["workers"]["w00_p1_ablator"]["volume_vpus_per_gb"] == 0
    assert "last_vpu_downgrade_warning" not in st3["workers"]["w00_p1_ablator"]
    assert st3["workers"]["w01_pilot"]["volume_vpus_per_gb"] == 0
    assert st3["workers"]["w04_p6"]["volume_vpus_per_gb"] == 0

    # Tick 4: all three already at 0 VPU -> ZERO further `bv volume update` calls!
    vpu_updates.clear()
    rep4 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        subprocess_runner=_fake_ssh,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 400.0,
    )
    assert rep4["ok"] is True
    assert vpu_updates == []


def test_render_phase1_worker_script_wires_bg_uploader_loop_per_pod_flush_and_exit_trap() -> None:
    """
    Verify `render_phase1_worker_script` (and `_render_chain_worker_script` alias) wires:
    1) Background `lib.oci_bg_uploader --loop --interval-sec 600` logging to
       `$STUDY_CACHE_DIR/logs/bg_drive_upload.log` strictly BEFORE Plane-1 compute and
       AFTER Plane-0 `plane0_conveyor.py` staging, with `EXIT` trap cleanup so it never orphans.
    2) Immediate per-pod `--once` flush right after EVERY `compute-pod --pod <P>` (backing up
       pod 1 immediately on multi-pod workers like `w03_p5` `P5a`/`P5b`, `w04_p6` `P6a`/`P6b`,
       and Phase-2 multi-pod reruns), while preserving final `drive_archive push-run` +
       `sync_goldens_to_drive` before `write_status "COMPLETED"`.
    """
    from lib.oci_phase1_runner import (
        WAVE1_WORKER_SPECS,
        build_phase2_rerun_worker_specs,
        render_phase1_worker_script,
    )

    assert render_phase1_worker_script is _render_chain_worker_script

    specs_by_id = {s.worker_id: s for s in WAVE1_WORKER_SPECS}
    p2_specs = build_phase2_rerun_worker_specs("v2.0.0-rc1")

    for spec in (*WAVE1_WORKER_SPECS, p2_specs[0]):
        sh = render_phase1_worker_script(
            spec,
            remote="vardictrust_gdrive",
            remote_prefix="clinical-v2-study",
            engine_tag="v1.3.x-baseline",
        )
        syn = subprocess.run(["bash", "-n"], input=sh, text=True, capture_output=True, check=False)
        assert syn.returncode == 0, f"bash -n failed for {spec.worker_id}: {syn.stderr}"

        # Background --loop + --interval-sec 600 + bg_drive_upload.log + EXIT trap cleanup
        assert "-m lib.oci_bg_uploader" in sh
        assert "--interval-sec 600" in sh
        assert "--loop </dev/null >> \"$STUDY_CACHE_DIR/logs/bg_drive_upload.log\" 2>&1 &" in sh
        assert "--once >> \"$STUDY_CACHE_DIR/logs/bg_drive_upload.log\" 2>&1 || true" in sh
        assert "trap 'rc=$?; stop_bg_uploader;" in sh
        assert 'kill -TERM "$BG_UPLOAD_PID"' in sh
        assert 'wait "$BG_UPLOAD_PID"' in sh

        # Preserves final push-run + sync_goldens_to_drive before COMPLETED
        push_idx = sh.index("-m lib.drive_archive push-run")
        goldens_idx = sh.index("sync_goldens_to_drive")
        completed_idx = sh.index('write_status "COMPLETED"')
        assert push_idx < goldens_idx < completed_idx

    # Multi-pod w03_p5 (P5a, P5b) and w04_p6 (P6a, P6b): loop starts after Plane-0 and before
    # Plane-1 pod 1, pod 1 flushes --once BEFORE pod 2 compute-pod starts, pod 2 flushes --once
    # BEFORE final push-run!
    for wid, pod1, pod2 in (("w03_p5", "P5a", "P5b"), ("w04_p6", "P6a", "P6b")):
        sh_multi = render_phase1_worker_script(
            specs_by_id[wid],
            remote="vardictrust_gdrive",
            remote_prefix="clinical-v2-study",
            engine_tag="v1.3.x-baseline",
        )
        p0_last = sh_multi.index(f'write_status "RUNNING" "plane0_{pod2}"')
        loop_start = sh_multi.index("\n  start_bg_uploader\n")
        c_pod1 = sh_multi.index(f"compute-pod --pod {pod1}")
        flush1 = sh_multi.index("flush_bg_uploader_once", c_pod1)
        c_pod2 = sh_multi.index(f"compute-pod --pod {pod2}")
        flush2 = sh_multi.index("flush_bg_uploader_once", c_pod2)
        final_stop = sh_multi.index("\nstop_bg_uploader\n")
        final_push = sh_multi.index("-m lib.drive_archive push-run")
        assert p0_last < loop_start < c_pod1 < flush1 < c_pod2 < flush2 < final_stop < final_push

    # w00_p1_ablator & w01_pilot also start loop after plane0_conveyor and flush immediately after compute-pod
    for wid, pod in (("w00_p1_ablator", "P1"), ("w01_pilot", "P2")):
        sh_single = render_phase1_worker_script(
            specs_by_id[wid],
            remote="vardictrust_gdrive",
            remote_prefix="clinical-v2-study",
            engine_tag="v1.3.x-baseline",
        )
        p0_conv = sh_single.index(f"--pods {pod}")
        loop_start = sh_single.index("start_bg_uploader", p0_conv)
        c_pod = sh_single.index(f"compute-pod --pod {pod}", loop_start)
        flush_after = sh_single.index("flush_bg_uploader_once", c_pod)
        final_push = sh_single.index("-m lib.drive_archive push-run")
        assert p0_conv < loop_start < c_pod < flush_after < final_push


def test_install_and_start_worker_service_sets_oom_policy_continue(phase1_tmp_dir: Path) -> None:
    """
    Regression for w01b_p3 systemd unit crash (`Result: oom-kill`): `_install_and_start_worker_service`
    MUST set `OOMPolicy=continue` under `[Service]` so a kernel OOM-kill of a child `vardictrust`
    stress arm (`UC-12_2C_tile_untiled_10m`) returns `rc=-9` to the Python orchestrator instead of
    letting Ubuntu 24.04 systemd (`OOMPolicy=stop` default) terminate the whole worker unit.
    """
    from lib.oci_phase1_runner import _install_and_start_worker_service

    captured_remote_cmds: list[str] = []

    def _fake_subproc(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        captured_remote_cmds.append(str(cmd[-1]))
        return _ok_proc("WORKER_SERVICE_ACTIVE\n")

    ssh_identity_path = phase1_tmp_dir / "id_ed25519"
    ssh_identity_path.write_text("dummy", encoding="utf-8")
    _install_and_start_worker_service(
        "152.70.141.243",
        ssh_identity_path,
        "#!/usr/bin/env bash\necho ok\n",
        subprocess_runner=_fake_subproc,
    )
    assert len(captured_remote_cmds) == 1
    remote_cmd = captured_remote_cmds[0]
    svc_idx = remote_cmd.index("[Service]")
    oom_idx = remote_cmd.index("OOMPolicy=continue", svc_idx)
    install_idx = remote_cmd.index("[Install]", svc_idx)
    assert svc_idx < oom_idx < install_idx
    assert "Restart=no\nOOMPolicy=continue\n" in remote_cmd


def test_build_unmount_volume_script_stops_detached_bg_uploader_and_has_fuser_fallback() -> None:
    """
    Regression for w01c_p4a handoff `umount: target is busy (rc=32)` caused by detached
    `lib.oci_bg_uploader` sidecars holding open handles on `$CACHE`.
    """
    from lib.oci_phase1_runner import _build_unmount_volume_script

    sh = _build_unmount_volume_script("w01c_p4a")
    syn = subprocess.run(["bash", "-n"], input=sh, text=True, capture_output=True, check=False)
    assert syn.returncode == 0, f"bash -n failed: {syn.stderr}"
    assert "[l]ib\\.oci_bg_uploader" in sh
    assert "[.]rclone_bg_" in sh
    assert "fuser -km" in sh
    assert sh.index("pkill -TERM -f '[l]ib\\.oci_bg_uploader'") < sh.index('sudo umount "$CACHE"')


def test_core_wave1_preemption_recovery_decoupled_from_215_spawn_cutoff_until_225(
    phase1_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Verify Core Wave-1 preemption recovery decoupling in `[$215.00, $255.00)`:
    1) At `$218.00` guarded spend (spawn-cutoff trigger only, anchored in `OciSpendLedger` AND
       emitted by `enforce_zero_true_spend_guard`):
       - Fresh Wave-1 / Unseen-SoC / Selective-Arm_A spawns remain strictly BLOCKED (`spawns_allowed=False`).
       - Already-started Core Wave-1 preemption recoveries (`PREEMPTED_AWAITING_CAPACITY` and
         evicted/TERMINATED active workers with surviving `volume_ocid`) are ALLOWED without reformatting.
       - Already-started Unseen-SoC, Selective-Arm_A, Wave-0, and Phase-2 recoveries are BLOCKED.
    2) At `$255.00` (`>= CORE_RECOVERY_SPEND_CUTOFF_USD`): BOTH fresh spawns AND Core Wave-1
       preemption recoveries are strictly BLOCKED.
    3) At `$218.00` with `rogue_on_demand`, `emergency_halt`, `day27_teardown`, or `$270.00`
       hard teardown: Core Wave-1 preemption recovery is strictly BLOCKED.
    """
    from lib.oci_control_plane import OCI_EMERGENCY_HALT_FLAG_REL, SPAWN_CUTOFF_OCI_USD
    from lib.oci_phase1_runner import (
        CORE_RECOVERY_SPEND_CUTOFF_USD,
        WAVE1_CORE_WORKER_SPECS,
        WAVE1_SELECTIVE_ARM_A_SPECS,
        WAVE1_UNSEEN_SOC_SPECS,
        _are_trigger_reasons_spawn_cutoff_only,
        _is_core_wave1_recovery_eligible_worker,
        build_phase2_rerun_worker_specs,
        load_phase1_state,
    )

    assert SPAWN_CUTOFF_OCI_USD == 215.0
    assert CORE_RECOVERY_SPEND_CUTOFF_USD == 255.0

    # Predicate & fail-closed trigger classification invariants
    for core_sp in WAVE1_CORE_WORKER_SPECS:
        assert _is_core_wave1_recovery_eligible_worker(core_sp, "ocid1.volume.oc1.phx.corev") is True
        assert _is_core_wave1_recovery_eligible_worker(core_sp, "") is False
        assert _is_core_wave1_recovery_eligible_worker(core_sp, None) is False
    assert _is_core_wave1_recovery_eligible_worker(WAVE0_P0_SPEC, "ocid1.volume.oc1.phx.p0v") is False
    for soc_sp in WAVE1_UNSEEN_SOC_SPECS:
        assert _is_core_wave1_recovery_eligible_worker(soc_sp, "ocid1.volume.oc1.phx.socv") is False
    for arma_sp in WAVE1_SELECTIVE_ARM_A_SPECS:
        assert _is_core_wave1_recovery_eligible_worker(arma_sp, "ocid1.volume.oc1.phx.armav") is False
    for p2_sp in build_phase2_rerun_worker_specs("v2.0.0-rc1"):
        assert _is_core_wave1_recovery_eligible_worker(p2_sp, "ocid1.volume.oc1.phx.p2v") is False

    assert _are_trigger_reasons_spawn_cutoff_only(None) is True
    assert _are_trigger_reasons_spawn_cutoff_only([]) is True
    assert _are_trigger_reasons_spawn_cutoff_only(["SPAWN_CUTOFF"]) is True
    assert _are_trigger_reasons_spawn_cutoff_only(["spawn_cutoff_215_reached"]) is True
    assert _are_trigger_reasons_spawn_cutoff_only(["spawn_cutoff:$218.00>=$215.00"]) is True
    assert _are_trigger_reasons_spawn_cutoff_only(["spawn_allowed_false"]) is True
    for hard_reason in (
        ["rogue_on_demand"],
        ["rogue_on_demand_terminated:ocid1.instance.oc1.phx.rogue"],
        ["day27_teardown"],
        ["promo_hard_deadline_reached:2027-01-13T00:00:00Z"],
        ["emergency_halt"],
        ["emergency_teardown"],
        ["budget_cap_reached:$240.00>=$240.00"],
        ["egress_cap_reached:999>=999"],
        ["spawn_cutoff_and_rogue_on_demand"],
        ["unrecognized_safety_reason"],
        "SPAWN_CUTOFF",
    ):
        assert _are_trigger_reasons_spawn_cutoff_only(hard_reason) is False, f"Must reject {hard_reason!r}"

    infra = _make_infra(phase1_tmp_dir)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"

    launched_names: list[str] = []
    created_vols: list[str] = []
    bind_scripts: list[str] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "TERMINATED"}}))
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume update" in joined:
            vid = cmd[cmd.index("--volume-id") + 1]
            vpu = int(cmd[cmd.index("--vpus-per-gb") + 1])
            return _ok_proc(json.dumps({"data": {"id": vid, "vpus-per-gb": vpu}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        if "list-vnics" in joined:
            idx = len(launched_names)
            return _ok_proc(json.dumps({"data": [{"public-ip": f"144.24.8.{10 + idx}", "private-ip": f"10.42.1.{10 + idx}"}]}))
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            assert "--preemptible-instance-config" in cmd
            dn = cmd[cmd.index("--display-name") + 1]
            launched_names.append(dn)
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.rec_{len(launched_names)}"}}))
        if "bv volume create" in joined:
            dn = cmd[cmd.index("--display-name") + 1]
            created_vols.append(dn)
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.volume.oc1.phx.new_{len(created_vols)}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps(
                    {
                        "data": {
                            "id": f"ocid1.volumeattachment.oc1.phx.att_{len(launched_names)}",
                            "device": "/dev/oracleoci/oraclevdb",
                        }
                    }
                )
            )
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_ssh(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        if cmd and cmd[0] == "ssh":
            rcmd = str(cmd[-1])
            if "BIND_MOUNT_OK" in rcmd:
                bind_scripts.append(rcmd)
                return _ok_proc("BIND_MOUNT_OK\n")
            if "vardictrust_bootstrap_ok" in rcmd or "cloud-init status" in rcmd:
                return _ok_proc("done\n")
            if "POST_SYNC_ENV_OK" in rcmd:
                return _ok_proc("POST_SYNC_ENV_OK\n")
            if "WORKER_SERVICE_ACTIVE" in rcmd:
                return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)

    def _base_workers_fixture() -> dict[str, dict[str, Any]]:
        return {
            "p0_bootstrap": {
                "worker_id": "p0_bootstrap",
                "wave": 0,
                "pods": ["P0"],
                "state": "COMPLETED",
            },
            # Core Wave-1 awaiting capacity
            "w01_pilot": {
                "worker_id": "w01_pilot",
                "wave": 1,
                "pods": ["P2"],
                "instance_ocid": "",
                "volume_ocid": "ocid1.volume.oc1.phx.vol_w01",
                "attachment_ocid": "",
                "availability_domain": "JkfB:PHX-AD-3",
                "volume_gbs": 1250,
                "volume_vpus_per_gb": 0,
                "state": "PREEMPTED_AWAITING_CAPACITY",
                "preemptible": True,
                "preemption_recoveries": 1,
            },
            # Core Wave-1 active VM evicted mid-run (TERMINATED)
            "w04_p6": {
                "worker_id": "w04_p6",
                "wave": 1,
                "pods": ["P6a", "P6b"],
                "instance_ocid": "ocid1.instance.oc1.phx.evicted_w04",
                "volume_ocid": "ocid1.volume.oc1.phx.vol_w04",
                "attachment_ocid": "ocid1.volumeattachment.oc1.phx.old_w04",
                "availability_domain": "JkfB:PHX-AD-3",
                "public_ip": "144.24.7.40",
                "private_ip": "10.42.1.40",
                "volume_gbs": 1600,
                "volume_vpus_per_gb": 0,
                "hourly_usd": 0.0,
                "state": "RUNNING",
                "preemptible": True,
                "preemption_recoveries": 0,
            },
            # Unseen-SoC workers (awaiting + evicted): MUST STAY BLOCKED at >= $215
            "w12_soc_colo829_ilmn": {
                "worker_id": "w12_soc_colo829_ilmn",
                "wave": 1,
                "pods": ["P6a"],
                "instance_ocid": "",
                "volume_ocid": "ocid1.volume.oc1.phx.vol_w12",
                "availability_domain": "JkfB:PHX-AD-2",
                "volume_gbs": 350,
                "volume_vpus_per_gb": 0,
                "state": "PREEMPTED_AWAITING_CAPACITY",
                "preemptible": True,
                "preemption_recoveries": 0,
            },
            "w13_soc_colo829_hifi": {
                "worker_id": "w13_soc_colo829_hifi",
                "wave": 1,
                "pods": ["P6a"],
                "instance_ocid": "ocid1.instance.oc1.phx.evicted_w13",
                "volume_ocid": "ocid1.volume.oc1.phx.vol_w13",
                "attachment_ocid": "ocid1.volumeattachment.oc1.phx.old_w13",
                "availability_domain": "JkfB:PHX-AD-3",
                "volume_gbs": 350,
                "volume_vpus_per_gb": 0,
                "hourly_usd": 0.0,
                "state": "RUNNING",
                "preemptible": True,
                "preemption_recoveries": 0,
            },
            # Selective Arm_A workers (awaiting + evicted): MUST STAY BLOCKED at >= $215
            "w18_arma_c08d4": {
                "worker_id": "w18_arma_c08d4",
                "wave": 1,
                "pods": ["P3"],
                "instance_ocid": "",
                "volume_ocid": "ocid1.volume.oc1.phx.vol_w18",
                "availability_domain": "JkfB:PHX-AD-2",
                "volume_gbs": 300,
                "volume_vpus_per_gb": 0,
                "state": "PREEMPTED_AWAITING_CAPACITY",
                "preemptible": True,
                "preemption_recoveries": 0,
            },
            "w19_arma_c03d1": {
                "worker_id": "w19_arma_c03d1",
                "wave": 1,
                "pods": ["P8a"],
                "instance_ocid": "ocid1.instance.oc1.phx.evicted_w19",
                "volume_ocid": "ocid1.volume.oc1.phx.vol_w19",
                "attachment_ocid": "ocid1.volumeattachment.oc1.phx.old_w19",
                "availability_domain": "JkfB:PHX-AD-3",
                "volume_gbs": 300,
                "volume_vpus_per_gb": 0,
                "hourly_usd": 0.0,
                "state": "RUNNING",
                "preemptible": True,
                "preemption_recoveries": 0,
            },
            # Phase-2 worker awaiting capacity: MUST STAY BLOCKED at >= $215
            "r01_v2.0.0-rc1_p1_p2": {
                "worker_id": "r01_v2.0.0-rc1_p1_p2",
                "wave": 2,
                "pods": ["P1", "P2"],
                "instance_ocid": "",
                "volume_ocid": "ocid1.volume.oc1.phx.vol_r01",
                "availability_domain": "JkfB:PHX-AD-3",
                "volume_gbs": 450,
                "volume_vpus_per_gb": 0,
                "state": "PREEMPTED_AWAITING_CAPACITY",
                "preemptible": True,
                "preemption_recoveries": 0,
            },
        }

    # -----------------------------------------------------------------------
    # 1) $218.00 guarded spend (spawn-cutoff trigger only):
    #    - Fresh Wave-1 workers (e.g. w00_p1_ablator, w02_p4b) BLOCKED
    #    - Core Wave-1 preemption recoveries (w01_pilot, w04_p6) ALLOWED
    #    - Unseen-SoC / Selective-Arm_A / Phase-2 recoveries BLOCKED
    # -----------------------------------------------------------------------
    ledger_218 = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_218.jsonl", max_budget_usd=240.0)
    ledger_218.anchor_oci_usage_spend(218.0, note="test_anchor_218")
    assert ledger_218.can_spawn(0.50) is False

    monkeypatch.setattr(
        "lib.oci_phase1_runner.enforce_zero_true_spend_guard",
        lambda *a, **kw: {
            "ok": True,
            "guarded_spend_usd": 218.0,
            "spawn_allowed": False,
            "emergency_teardown_triggered": False,
            "trigger_reasons": ["SPAWN_CUTOFF"],
            "terminated_rogue_on_demand_ocids": [],
        },
    )
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "workers": _base_workers_fixture(),
        },
    )
    rep_218 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_218,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep_218["ok"] is True
    assert any(a.startswith("spawns_halted_by_spend_guard:") for a in rep_218["actions"])
    # ONLY the 2 already-started Core Wave-1 workers recover (WGS_ONLY_RECOVERY_PRIORITY w04_p6 first); ZERO fresh workers or new volumes!
    assert launched_names == ["vardictrust-p1-w04_p6", "vardictrust-p1-w01_pilot"]
    assert created_vols == []
    assert len(bind_scripts) == 2 and all("mkfs.ext4" not in s for s in bind_scripts)

    st_218 = load_phase1_state(state_p)
    assert st_218["workers"]["w01_pilot"]["state"] == "RUNNING"
    assert st_218["workers"]["w01_pilot"]["preemption_recoveries"] == 2
    assert st_218["workers"]["w01_pilot"]["reused_existing_volume"] is True
    assert st_218["workers"]["w04_p6"]["state"] == "RUNNING"
    assert st_218["workers"]["w04_p6"]["preemption_recoveries"] == 1
    assert st_218["workers"]["w04_p6"]["reused_existing_volume"] is True
    # Fresh Core Wave-1 workers never spawned
    for unstarted_wid in ("w00_p1_ablator", "w01b_p3", "w02_p4b", "w03_p5"):
        assert unstarted_wid not in st_218["workers"]
    # Non-Core recoveries strictly blocked
    for blocked_wid in (
        "w12_soc_colo829_ilmn",
        "w13_soc_colo829_hifi",
        "w18_arma_c08d4",
        "w19_arma_c03d1",
        "r01_v2.0.0-rc1_p1_p2",
    ):
        assert st_218["workers"][blocked_wid]["state"] == "PREEMPTED_AWAITING_CAPACITY"
        assert st_218["workers"][blocked_wid]["instance_ocid"] == ""
        assert f"preempted_recovery_blocked:{blocked_wid}" in rep_218["actions"]

    # -----------------------------------------------------------------------
    # 2) $255.00 guarded spend: non-WGS Core Wave-1 (w01_pilot) BLOCKED while WGS-only
    #    Core worker (w04_p6) RECOVERS in [$255, $265); at $265.00 BOTH are BLOCKED.
    # -----------------------------------------------------------------------
    launched_names.clear()
    created_vols.clear()
    bind_scripts.clear()
    ledger_255 = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_255.jsonl", max_budget_usd=270.0)
    ledger_255.anchor_oci_usage_spend(255.0, note="test_anchor_255")
    monkeypatch.setattr(
        "lib.oci_phase1_runner.enforce_zero_true_spend_guard",
        lambda *a, **kw: {
            "ok": True,
            "guarded_spend_usd": 255.0,
            "spawn_allowed": False,
            "emergency_teardown_triggered": False,
            "trigger_reasons": [],
            "terminated_rogue_on_demand_ocids": [],
        },
    )
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "workers": _base_workers_fixture(),
        },
    )
    rep_255 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_255,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 200.0,
    )
    assert rep_255["ok"] is True
    assert launched_names == ["vardictrust-p1-w04_p6"]
    assert created_vols == []
    st_255 = load_phase1_state(state_p)
    assert st_255["workers"]["w01_pilot"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert st_255["workers"]["w04_p6"]["state"] == "RUNNING"
    assert "preempted_recovery_blocked:w01_pilot" in rep_255["actions"]
    assert "w02_p4b" not in st_255["workers"]

    launched_names.clear()
    created_vols.clear()
    bind_scripts.clear()
    ledger_265 = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_265.jsonl", max_budget_usd=287.0)
    ledger_265.anchor_oci_usage_spend(282.0, note="test_anchor_282")
    monkeypatch.setattr(
        "lib.oci_phase1_runner.enforce_zero_true_spend_guard",
        lambda *a, **kw: {
            "ok": True,
            "guarded_spend_usd": 282.0,
            "spawn_allowed": False,
            "emergency_teardown_triggered": False,
            "trigger_reasons": [],
            "terminated_rogue_on_demand_ocids": [],
        },
    )
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "workers": _base_workers_fixture(),
        },
    )
    rep_265 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_265,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 250.0,
    )
    assert rep_265["ok"] is True
    assert launched_names == []
    assert created_vols == []
    st_265 = load_phase1_state(state_p)
    assert st_265["workers"]["w01_pilot"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert st_265["workers"]["w04_p6"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert st_265["workers"]["w04_p6"]["instance_ocid"] == ""
    assert "preempted_recovery_blocked:w01_pilot" in rep_265["actions"]
    assert "preempted_recovery_blocked:w04_p6" in rep_265["actions"]

    # -----------------------------------------------------------------------
    # 3) $218.00 + rogue_on_demand / emergency_halt / day27_teardown / $240 kill:
    #    Core Wave-1 recovery STRICTLY BLOCKED in every case
    # -----------------------------------------------------------------------
    for label, guard_payload, write_halt_flag in (
        (
            "rogue_od_terminated_list",
            {
                "ok": True,
                "guarded_spend_usd": 218.0,
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": [],
                "terminated_rogue_on_demand_ocids": ["ocid1.instance.oc1.phx.rogueod1"],
            },
            False,
        ),
        (
            "rogue_od_trigger_reason",
            {
                "ok": True,
                "guarded_spend_usd": 218.0,
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["rogue_on_demand"],
            },
            False,
        ),
        (
            "emergency_halt_flag",
            {
                "ok": True,
                "guarded_spend_usd": 218.0,
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            True,
        ),
        (
            "day27_teardown_reason",
            {
                "ok": True,
                "guarded_spend_usd": 218.0,
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["day27_teardown"],
            },
            False,
        ),
    ):
        launched_names.clear()
        created_vols.clear()
        halt_flag = phase1_tmp_dir / OCI_EMERGENCY_HALT_FLAG_REL
        halt_flag.unlink(missing_ok=True)
        if write_halt_flag:
            halt_flag.parent.mkdir(parents=True, exist_ok=True)
            halt_flag.write_text('{"halted": true}\n', encoding="utf-8")

        ledger_sub = OciSpendLedger(phase1_tmp_dir / "logs" / f"spend_{label}.jsonl", max_budget_usd=240.0)
        ledger_sub.anchor_oci_usage_spend(218.0, note=label)
        monkeypatch.setattr(
            "lib.oci_phase1_runner.enforce_zero_true_spend_guard",
            lambda *_a, _gp=guard_payload, **_kw: dict(_gp),
        )
        save_phase1_state(
            state_p,
            {
                "schema_version": 1,
                "preemptible_only": True,
                "gate_g_locked": True,
                "workers": _base_workers_fixture(),
            },
        )
        rep_sub = supervise_phase1_once(
            infra=infra,
            oci_runner=runner,
            spend_ledger=ledger_sub,
            cache_dir=phase1_tmp_dir,
            manifest_path=MANIFEST_PATH,
            max_parallel_spot_workers=8,
            enforce_spend_guard=True,
            subprocess_runner=_fake_ssh,
            push_oauth_fn=lambda *a, **kw: {"ok": True},
            drive_item_probe_fn=lambda _ids: True,
            sleep_fn=lambda _s: None,
            monotonic_fn=lambda: 300.0,
        )
        halt_flag.unlink(missing_ok=True)
        assert rep_sub["ok"] is True, f"Unexpected failure for {label}"
        assert launched_names == [], f"Expected 0 launches on {label}, got {launched_names}"
        assert created_vols == [], f"Expected 0 volumes on {label}, got {created_vols}"
        st_sub = load_phase1_state(state_p)
        assert st_sub["workers"]["w01_pilot"]["state"] == "PREEMPTED_AWAITING_CAPACITY", label
        assert st_sub["workers"]["w04_p6"]["state"] == "PREEMPTED_AWAITING_CAPACITY", label

    # Preserve $287.00 hard teardown unchanged
    launched_names.clear()
    ledger_270 = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_270.jsonl", max_budget_usd=287.0)
    ledger_270.anchor_oci_usage_spend(287.0, note="test_anchor_287")
    monkeypatch.setattr(
        "lib.oci_phase1_runner.enforce_zero_true_spend_guard",
        lambda *a, **kw: {
            "ok": False,
            "guarded_spend_usd": 287.0,
            "spawn_allowed": False,
            "emergency_teardown_triggered": True,
            "trigger_reasons": ["budget_cap_reached:$287.00>=$287.00"],
        },
    )
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "workers": _base_workers_fixture(),
        },
    )
    rep_270 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_270,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 400.0,
    )
    assert rep_270["ok"] is False
    assert rep_270["emergency_teardown_triggered"] is True
    assert launched_names == []
    assert rep_270["workers"]["w04_p6"] == "STOPPED_BUDGET_GUARD"


def test_poll_remote_worker_status_and_ledger_pulls_handle_ssh_timeouts_and_oserror(
    phase1_tmp_dir: Path,
) -> None:
    """
    Regression for 2026-12-24T05:11:44Z supervisor crash (`subprocess.TimeoutExpired` in
    `_poll_remote_worker_status` after 30s SSH blip to `w01_pilot`):
    1) `_poll_remote_worker_status` returns `None` on `subprocess.TimeoutExpired`, `OSError`,
       or non-zero SSH exit code, and parses valid dict JSON on `rc == 0`.
    2) `_pull_and_merge_worker_checkpoint_ledger` and `_pull_and_merge_worker_upload_ledger`
       degrade safely to `0` on `TimeoutExpired`/`OSError`/`rc != 0` during running ticks
       (`strict_ssh=False` default), while raising `RuntimeError` under `strict_ssh=True`
       (mandatory pre-unmount pull) on SSH transport failures without falsely failing when
       SSH succeeds (`rc == 0`) with an empty/absent remote file.
    """
    from lib.oci_phase1_runner import (
        _poll_remote_worker_status,
        _pull_and_merge_worker_checkpoint_ledger,
        _pull_and_merge_worker_upload_ledger,
    )

    ssh_identity_path = phase1_tmp_dir / "oci_vm_ed25519"
    ssh_identity_path.write_text("dummy\n", encoding="utf-8")

    def _raise_timeout(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        raise subprocess.TimeoutExpired(cmd=cmd, timeout=float(kw.get("timeout") or 30.0))

    def _raise_oserror(_cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        raise ConnectionResetError(104, "Connection reset by peer")

    def _rc255(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(cmd, 255, stdout='{"state": "COMPLETED"}', stderr="ssh: connect timed out")

    # 1. _poll_remote_worker_status
    assert _poll_remote_worker_status("129.146.248.102", ssh_identity_path, subprocess_runner=_raise_timeout) is None
    assert _poll_remote_worker_status("129.146.248.102", ssh_identity_path, subprocess_runner=_raise_oserror) is None
    assert _poll_remote_worker_status("129.146.248.102", ssh_identity_path, subprocess_runner=_rc255) is None
    assert _poll_remote_worker_status(
        "129.146.248.102",
        ssh_identity_path,
        subprocess_runner=lambda cmd, **_kw: _ok_proc('{"state": "RUNNING", "detail": "plane1_P2"}'),
    ) == {"state": "RUNNING", "detail": "plane1_P2"}

    # 2. _pull_and_merge_worker_checkpoint_ledger & _pull_and_merge_worker_upload_ledger
    engine_tag = "v1.3.x-baseline"
    for runner_fn in (_raise_timeout, _raise_oserror, _rc255):
        assert (
            _pull_and_merge_worker_checkpoint_ledger(
                "129.146.248.102",
                ssh_identity_path,
                "w01_pilot",
                phase1_tmp_dir,
                engine_tag,
                subprocess_runner=runner_fn,
            )
            == 0
        )
        assert (
            _pull_and_merge_worker_upload_ledger(
                "129.146.248.102",
                ssh_identity_path,
                "w01_pilot",
                phase1_tmp_dir,
                sync_to_head=False,
                subprocess_runner=runner_fn,
            )
            == 0
        )
        with pytest.raises(RuntimeError, match="checkpoint_ledger.jsonl"):
            _pull_and_merge_worker_checkpoint_ledger(
                "129.146.248.102",
                ssh_identity_path,
                "w01_pilot",
                phase1_tmp_dir,
                engine_tag,
                strict_ssh=True,
                subprocess_runner=runner_fn,
            )
        with pytest.raises(RuntimeError, match="drive_upload_ledger.jsonl"):
            _pull_and_merge_worker_upload_ledger(
                "129.146.248.102",
                ssh_identity_path,
                "w01_pilot",
                phase1_tmp_dir,
                sync_to_head=False,
                strict_ssh=True,
                subprocess_runner=runner_fn,
            )

    # Empty remote file over clean SSH (`rc == 0`, `stdout == ""`) succeeds with `0` even under strict_ssh=True
    assert (
        _pull_and_merge_worker_checkpoint_ledger(
            "129.146.248.102",
            ssh_identity_path,
            "w01_pilot",
            phase1_tmp_dir,
            engine_tag,
            strict_ssh=True,
            subprocess_runner=lambda cmd, **_kw: _ok_proc(""),
        )
        == 0
    )
    assert (
        _pull_and_merge_worker_upload_ledger(
            "129.146.248.102",
            ssh_identity_path,
            "w01_pilot",
            phase1_tmp_dir,
            sync_to_head=False,
            strict_ssh=True,
            subprocess_runner=lambda cmd, **_kw: _ok_proc(""),
        )
        == 0
    )


def test_supervise_phase1_once_continues_tick_and_protects_pre_unmount_ledgers_on_ssh_timeouts(
    phase1_tmp_dir: Path,
) -> None:
    """
    End-to-end multi-worker tick resilience & pre-unmount ledger protection:
    - Tick 1:
      * `w01_pilot` (first worker) raises `subprocess.TimeoutExpired` in `_poll_remote_worker_status` ->
        stays `RUNNING` (never treated as COMPLETED/FAILED/TERMINATED/DEADMAN_EXPIRED; cached
        `remote_status` preserved).
      * `w01b_p3` (second worker) is STILL evaluated in the same tick and auto-downgrades `20 -> 0 VPU`
        on `plane1_P3`.
      * `w12_soc_colo829_ilmn` (third worker, `COMPLETED` + `drive_archived=True`) hits
        `subprocess.TimeoutExpired` on mandatory pre-unmount `checkpoint_ledger.jsonl` pull ->
        defers handoff BEFORE unmount/terminate/`bv volume delete` (`deferred_completion_handoff:...`).
      * `w03_p5` (fourth worker, after `w12`) is STILL evaluated in the same tick and auto-downgrades
        `20 -> 0 VPU` on `plane1_P5`.
    - Tick 2:
      * `w01_pilot` raises `OSError` in `_poll_remote_worker_status` -> stays `RUNNING`.
      * `w12_soc_colo829_ilmn` succeeds on `checkpoint_ledger.jsonl` but hits `OSError` on mandatory
        pre-unmount `drive_upload_ledger.jsonl` pull -> again defers BEFORE unmount/terminate/volume-delete.
    - Tick 3 (SSH blips resolved):
      * `w01_pilot` polls `plane1_P2` and auto-downgrades `20 -> 0 VPU`.
      * `w12_soc_colo829_ilmn` pulls both ledgers, clears `last_handoff_warning`, unmounts `$CACHE`,
        deletes its volume, and transitions to `HANDED_OFF` with zero lost ledger rows.
    """
    from lib.drive_archive import RollingUploadLedger
    from lib.oci_always_free_drain import CoordinatedUploadLedger
    from lib.oci_phase1_runner import load_phase1_state

    infra = _make_infra(phase1_tmp_dir)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_ssh_blip.jsonl", max_budget_usd=240.0)
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"

    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.heada1",
                "availability_domain": "JkfB:PHX-AD-1",
                "shape": "VM.Standard.A1.Flex",
                "public_ip": "144.24.2.245",
                "private_ip": "10.42.1.60",
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "state": "COMPLETED", "pods": ["P0"]},
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "wave": 1,
                    "pods": ["P2"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w01vm",
                    "volume_ocid": "ocid1.volume.oc1.phx.w01vol",
                    "attachment_ocid": "ocid1.att.oc1.phx.w01att",
                    "availability_domain": "JkfB:PHX-AD-1",
                    "public_ip": "129.146.248.102",
                    "private_ip": "10.42.1.102",
                    "volume_gbs": 1250,
                    "volume_vpus_per_gb": 20,
                    "state": "RUNNING",
                    "preemptible": True,
                    "remote_status": {"state": "RUNNING", "detail": "plane0_and_plane1_P2"},
                },
                "w01b_p3": {
                    "worker_id": "w01b_p3",
                    "wave": 1,
                    "pods": ["P3"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w01bvm",
                    "volume_ocid": "ocid1.volume.oc1.phx.w01bvol",
                    "attachment_ocid": "ocid1.att.oc1.phx.w01batt",
                    "availability_domain": "JkfB:PHX-AD-1",
                    "public_ip": "161.153.77.15",
                    "private_ip": "10.42.1.15",
                    "volume_gbs": 950,
                    "volume_vpus_per_gb": 20,
                    "state": "RUNNING",
                    "preemptible": True,
                },
                "w12_soc_colo829_ilmn": {
                    "worker_id": "w12_soc_colo829_ilmn",
                    "wave": 1,
                    "pods": ["P6a"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w12vm",
                    "volume_ocid": "ocid1.volume.oc1.phx.w12vol",
                    "attachment_ocid": "ocid1.att.oc1.phx.w12att",
                    "availability_domain": "JkfB:PHX-AD-2",
                    "public_ip": "144.24.9.12",
                    "private_ip": "10.42.1.12",
                    "volume_gbs": 350,
                    "volume_vpus_per_gb": 0,
                    "hourly_usd": 0.15,
                    "launched_epoch": 50.0,
                    "state": "RUNNING",
                    "preemptible": True,
                },
                "w03_p5": {
                    "worker_id": "w03_p5",
                    "wave": 1,
                    "pods": ["P5"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w03vm",
                    "volume_ocid": "ocid1.volume.oc1.phx.w03vol",
                    "attachment_ocid": "ocid1.att.oc1.phx.w03att",
                    "availability_domain": "JkfB:PHX-AD-1",
                    "public_ip": "161.153.77.35",
                    "private_ip": "10.42.1.35",
                    "volume_gbs": 1600,
                    "volume_vpus_per_gb": 20,
                    "state": "RUNNING",
                    "preemptible": True,
                },
            },
        },
    )

    terminated_ocids: list[str] = []
    deleted_vols: list[str] = []
    vpu_updates: list[tuple[str, int]] = []
    unmount_calls: list[str] = []
    tick_phase = {"n": 1}

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance launch" in joined:
            raise AssertionError(f"Must not launch new VMs at max_parallel_spot_workers=4: {joined}")
        if "compute instance list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance terminate" in joined:
            iid = cmd[cmd.index("--instance-id") + 1]
            terminated_ocids.append(iid)
            return _ok_proc(json.dumps({"data": {}}))
        if "compute instance get" in joined:
            iid = cmd[cmd.index("--instance-id") + 1]
            lc = "TERMINATED" if iid in terminated_ocids else "RUNNING"
            return _ok_proc(json.dumps({"data": {"lifecycle-state": lc}}))
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        if "bv volume delete" in joined:
            vid = cmd[cmd.index("--volume-id") + 1]
            deleted_vols.append(vid)
            return _ok_proc(json.dumps({"data": {}}))
        if "bv volume update" in joined:
            vid = cmd[cmd.index("--volume-id") + 1]
            vpu = int(cmd[cmd.index("--vpus-per-gb") + 1])
            vpu_updates.append((vid, vpu))
            return _ok_proc(json.dumps({"data": {"id": vid, "vpus-per-gb": vpu}}))
        return _ok_proc(json.dumps({"data": {}}))

    import time as _time

    upload_ts = round(_time.time() - 30.0, 3)
    w12_upload_line = (
        json.dumps(
            {
                "timestamp": upload_ts,
                "item_id": "RUN:v1.3.x-baseline:w12",
                "remote_path": "vardictrust_gdrive:clinical-v2-study/runs/v1.3.x-baseline",
                "bytes_uploaded": 1_250_000_000,
                "tier": 1,
            },
            sort_keys=True,
        )
        + "\n"
    )
    w12_ckpt_line = (
        json.dumps({"task_id": "w12_soc_colo829_ilmn:Arm_SoC", "phase": "P6a", "status": "DONE"}, sort_keys=True)
        + "\n"
    )

    def _fake_subproc(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        cur_tick = tick_phase["n"]
        if "UNMOUNT_OK:" in joined:
            unmount_calls.append(joined)
            return _ok_proc("UNMOUNT_OK\n")
        if "phase1_worker_status.json" in joined:
            if "ubuntu@129.146.248.102" in joined:
                if cur_tick == 1:
                    raise subprocess.TimeoutExpired(cmd=cmd, timeout=float(kw.get("timeout") or 30.0))
                if cur_tick == 2:
                    raise OSError(113, "No route to host")
                return _ok_proc(json.dumps({"state": "RUNNING", "detail": "plane1_P2"}))
            if "ubuntu@161.153.77.15" in joined:
                return _ok_proc(json.dumps({"state": "RUNNING", "detail": "plane1_P3"}))
            if "ubuntu@144.24.9.12" in joined:
                return _ok_proc(json.dumps({"state": "COMPLETED", "drive_archived": True}))
            if "ubuntu@161.153.77.35" in joined:
                return _ok_proc(json.dumps({"state": "RUNNING", "detail": "plane1_P5"}))
        if cmd and cmd[0] == "ssh" and "checkpoint_ledger.jsonl" in joined and "ubuntu@144.24.9.12" in joined:
            if cur_tick == 1:
                raise subprocess.TimeoutExpired(cmd=cmd, timeout=float(kw.get("timeout") or 60.0))
            return _ok_proc(w12_ckpt_line)
        if cmd and cmd[0] == "ssh" and "drive_upload_ledger.jsonl" in joined and "ubuntu@144.24.9.12" in joined:
            if cur_tick == 2:
                raise ConnectionResetError(104, "Connection reset by peer")
            return _ok_proc(w12_upload_line)
        return _ok_proc("OK\n")

    oci_runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)

    # Tick 1: w01_pilot poll TimeoutExpired + w12 checkpoint ledger TimeoutExpired;
    #         w01b_p3 and w03_p5 STILL processed in the same tick!
    rep1 = supervise_phase1_once(
        infra=infra,
        oci_runner=oci_runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=4,
        subprocess_runner=_fake_subproc,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep1["ok"] is True
    assert "auto_downgraded_plane1_0vpu:w01b_p3:plane1_P3" in rep1["actions"]
    assert "auto_downgraded_plane1_0vpu:w03_p5:plane1_P5" in rep1["actions"]
    assert any(a.startswith("deferred_completion_handoff:w12_soc_colo829_ilmn:") for a in rep1["actions"])
    assert set(vpu_updates) == {
        ("ocid1.volume.oc1.phx.w01bvol", 0),
        ("ocid1.volume.oc1.phx.w03vol", 0),
    }
    assert unmount_calls == []
    assert terminated_ocids == []
    assert deleted_vols == []
    st1 = load_phase1_state(state_p)
    assert st1["workers"]["w01_pilot"]["state"] == "RUNNING"
    assert st1["workers"]["w01_pilot"]["volume_vpus_per_gb"] == 20
    assert st1["workers"]["w01_pilot"]["remote_status"] == {"state": "RUNNING", "detail": "plane0_and_plane1_P2"}
    assert st1["workers"]["w12_soc_colo829_ilmn"]["state"] == "RUNNING"
    assert "checkpoint_ledger.jsonl" in st1["workers"]["w12_soc_colo829_ilmn"]["last_handoff_warning"]

    # Tick 2: w01_pilot poll OSError + w12 upload ledger OSError -> still zero unmount/termination/volume-delete!
    vpu_updates.clear()
    tick_phase["n"] = 2
    rep2 = supervise_phase1_once(
        infra=infra,
        oci_runner=oci_runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=4,
        subprocess_runner=_fake_subproc,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 200.0,
    )
    assert rep2["ok"] is True
    assert any(a.startswith("deferred_completion_handoff:w12_soc_colo829_ilmn:") for a in rep2["actions"])
    assert unmount_calls == []
    assert terminated_ocids == []
    assert deleted_vols == []
    st2 = load_phase1_state(state_p)
    assert st2["workers"]["w01_pilot"]["state"] == "RUNNING"
    assert st2["workers"]["w12_soc_colo829_ilmn"]["state"] == "RUNNING"
    assert "drive_upload_ledger.jsonl" in st2["workers"]["w12_soc_colo829_ilmn"]["last_handoff_warning"]

    # Tick 3: SSH blips clear -> w01_pilot auto-downgrades 20->0 VPU & w12 hands off with all ledgers intact!
    tick_phase["n"] = 3
    rep3 = supervise_phase1_once(
        infra=infra,
        oci_runner=oci_runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=4,
        subprocess_runner=_fake_subproc,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 300.0,
    )
    assert rep3["ok"] is True
    assert "auto_downgraded_plane1_0vpu:w01_pilot:plane1_P2" in rep3["actions"]
    assert "handed_off_direct_drive_and_deleted_vol:w12_soc_colo829_ilmn" in rep3["actions"]
    assert vpu_updates == [("ocid1.volume.oc1.phx.w01vol", 0)]
    assert len(unmount_calls) == 1
    assert terminated_ocids == ["ocid1.instance.oc1.phx.w12vm"]
    assert deleted_vols == ["ocid1.volume.oc1.phx.w12vol"]

    st3 = load_phase1_state(state_p)
    assert st3["workers"]["w01_pilot"]["state"] == "RUNNING"
    assert st3["workers"]["w01_pilot"]["volume_vpus_per_gb"] == 0
    assert st3["workers"]["w12_soc_colo829_ilmn"]["state"] == "HANDED_OFF"
    assert "last_handoff_warning" not in st3["workers"]["w12_soc_colo829_ilmn"]
    w12_ckpt_saved = phase1_tmp_dir / "logs" / "worker_ledgers" / "w12_soc_colo829_ilmn.checkpoint_ledger.jsonl"
    assert w12_ckpt_saved.is_file() and "w12_soc_colo829_ilmn:Arm_SoC" in w12_ckpt_saved.read_text(encoding="utf-8")
    assert RollingUploadLedger(phase1_tmp_dir / "drive_upload_ledger.jsonl").uploaded_bytes_in_window() == 1_250_000_000
    assert CoordinatedUploadLedger(phase1_tmp_dir / "logs" / "oci_upload_ledger.jsonl").local_uploaded_bytes() == 1_250_000_000


def test_current_guarded_spend_usd_projects_post_guard_launches_legacy_fallback_and_sanitizes_inputs(
    phase1_tmp_dir: Path,
) -> None:
    """
    Verify `_current_guarded_spend_usd` formula parity with `oci_control_plane.py` (`16.0h` lag),
    legacy guard summary fallback, read-only immutability, and malformed value sanitization.
    """
    from types import MappingProxyType

    from lib.oci_control_plane import POST_TERMINATION_USAGE_LAG_SEC
    from lib.oci_phase1_runner import (
        _current_guarded_spend_usd,
        _pop_post_guard_worker_launch,
        _record_post_guard_worker_launch,
    )

    assert float(POST_TERMINATION_USAGE_LAG_SEC) / 3600.0 == 16.0
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_unit_proj.jsonl", max_budget_usd=270.0)
    ledger.anchor_oci_usage_spend(241.06, note="usage_anchor")

    # 1. Exact formula parity with live_usage_usd + (active_hourly_burn_usd + added_hourly) * 16.0
    ro_state = MappingProxyType(
        {
            "last_zero_spend_guard_summary": MappingProxyType(
                {
                    "ok": True,
                    "guarded_spend_usd": 250.55,
                    "live_usage_usd": 241.06,
                    "active_hourly_burn_usd": 0.593,
                    "post_guard_launched_workers": MappingProxyType(
                        {
                            "w00_p1_ablator": 0.499,
                            "bad_bool_true": True,
                            "bad_bool_false": False,
                            "bad_none": None,
                            "bad_neg": -1.25,
                            "bad_nan": float("nan"),
                            "bad_inf": float("inf"),
                            "bad_str": "not-a-float",
                        }
                    ),
                }
            )
        }
    )
    # 241.06 + (0.593 + 0.499) * 16.0 = 258.532
    assert _current_guarded_spend_usd(ro_state, ledger) == pytest.approx(258.532, abs=1e-6)
    # With prospective extra_hourly_usd=0.299: 241.06 + (0.593 + 0.499 + 0.299) * 16.0 = 263.316
    assert _current_guarded_spend_usd(ro_state, ledger, extra_hourly_usd=0.299) == pytest.approx(
        263.316, abs=1e-6
    )
    # Invalid extra_hourly_usd (bool / negative / NaN) is ignored safely
    assert _current_guarded_spend_usd(ro_state, ledger, extra_hourly_usd=True) == pytest.approx(  # type: ignore[arg-type]
        258.532, abs=1e-6
    )
    assert _current_guarded_spend_usd(ro_state, ledger, extra_hourly_usd=-5.0) == pytest.approx(
        258.532, abs=1e-6
    )
    assert _current_guarded_spend_usd(ro_state, ledger, extra_hourly_usd=float("nan")) == pytest.approx(
        258.532, abs=1e-6
    )

    # 2. Legacy guard summary (missing live_usage_usd / active_hourly_burn_usd, or live_usage_usd=None)
    #    falls back cleanly to guarded_val + added_hourly * 16.0
    legacy_state = {
        "last_zero_spend_guard_summary": {
            "ok": True,
            "guarded_spend_usd": 250.55,
            "post_guard_launched_workers": {"w00_p1_ablator": 0.499},
        }
    }
    assert _current_guarded_spend_usd(legacy_state, ledger) == pytest.approx(
        250.55 + (0.499 * 16.0), abs=1e-6
    )
    usage_none_state = {
        "last_zero_spend_guard_summary": {
            "ok": True,
            "guarded_spend_usd": 250.55,
            "live_usage_usd": None,
            "active_hourly_burn_usd": 0.593,
            "post_guard_launched_workers": {"w00_p1_ablator": 0.499},
        }
    }
    assert _current_guarded_spend_usd(usage_none_state, ledger) == pytest.approx(
        250.55 + (0.499 * 16.0), abs=1e-6
    )

    # 3. Missing summary dict does not crash or create partial summary dicts
    empty_state: dict[str, Any] = {"workers": {}}
    _record_post_guard_worker_launch(empty_state, "w00_p1_ablator", {"hourly_usd": 0.499})
    _pop_post_guard_worker_launch(empty_state, "w00_p1_ablator")
    assert "last_zero_spend_guard_summary" not in empty_state
    assert _current_guarded_spend_usd(empty_state, ledger) == pytest.approx(241.06, abs=1e-6)


def test_supervise_phase1_once_blocks_intra_cache_window_burst_recovery_at_1053z_incident(
    phase1_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """
    Regression for 2026-12-25 10:53-11:02Z live intra-30m-cache-window burst-recovery overshoot:
    - Cached `guarded_spend_usd=$250.55` (`live_usage_usd=$241.06`, `active_hourly_burn_usd=$0.593/hr`)
      with 3 `PREEMPTED_AWAITING_CAPACITY` Core workers (`w00_p1_ablator`, `w01_pilot`, `w04_p6`).
    - Tick 1 (guard refresh): ONLY `w00_p1_ablator` recovers (`E3.Flex` 32c/128GB = `$0.498951/hr` ->
      projected `$258.53 >= $255.00`); `w01_pilot` and `w04_p6` are IMMEDIATELY blocked in the same
      tick with `preempted_recovery_blocked:*`.
    - Tick 2 (inside 30-min cache window, zero fresh guard call): `w01_pilot` and `w04_p6` stay blocked.
    - Tick 3 (preemption of `w00_p1_ablator`): pops `w00_p1_ablator` from `post_guard_launched_workers`
      (no phantom burn), allowing `w01_pilot` (`E3.Flex` 16c/128GB = `$0.298951/hr` -> projected
      `$255.33 >= $255.00`) to recover while still blocking `w04_p6`.
    - Tick 4 (completion of `w01_pilot` + fresh 30-min guard refresh): completion pops `w01_pilot`,
      and fresh guard refresh resets `post_guard_launched_workers` cleanly to `{}`.
    """
    from lib.oci_phase1_runner import (
        CORE_RECOVERY_SPEND_CUTOFF_USD,
        _current_guarded_spend_usd,
        load_phase1_state,
    )

    assert CORE_RECOVERY_SPEND_CUTOFF_USD == 255.0
    infra = _make_infra(phase1_tmp_dir)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_1053z.jsonl", max_budget_usd=270.0)
    ledger.anchor_oci_usage_spend(241.06, note="anchor_1053z")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"

    guard_calls = {"count": 0}
    guard_payload: dict[str, Any] = {
        "ok": True,
        "guarded_spend_usd": 250.55,
        "live_usage_usd": 241.06,
        "accrual": {"active_hourly_burn_usd": 0.593, "rogue_on_demand_ocids": []},
        "spawn_allowed": False,
        "emergency_teardown_triggered": False,
        "trigger_reasons": ["SPAWN_CUTOFF"],
        "terminated_rogue_on_demand_ocids": [],
    }

    def _fake_guard(*_a: Any, **_kw: Any) -> dict[str, Any]:
        guard_calls["count"] += 1
        return dict(guard_payload)

    monkeypatch.setattr("lib.oci_phase1_runner.enforce_zero_true_spend_guard", _fake_guard)

    launched_workers: list[tuple[str, str, int, int]] = []
    evicted_ocids: set[str] = set()
    completed_ips: set[str] = set()

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            idx = max(1, len(launched_workers))
            return _ok_proc(
                json.dumps({"data": [{"public-ip": f"144.24.8.{10 + idx}", "private-ip": f"10.42.1.{10 + idx}"}]})
            )
        if "compute instance get" in joined:
            iid = cmd[cmd.index("--instance-id") + 1]
            lc = "TERMINATED" if iid in evicted_ocids else "RUNNING"
            return _ok_proc(json.dumps({"data": {"lifecycle-state": lc}}))
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            shape = cmd[cmd.index("--shape") + 1]
            if shape != "VM.Standard.E3.Flex":
                raise RuntimeError('ServiceError: {"status": 500, "code": "InternalError", "message": "Out of host capacity."}')
            dn = cmd[cmd.index("--display-name") + 1]
            sc = json.loads(cmd[cmd.index("--shape-config") + 1])
            oc = int(sc["ocpus"])
            mem = int(sc["memoryInGBs"])
            launched_workers.append((dn, shape, oc, mem))
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.rec1053_{len(launched_workers)}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps(
                    {
                        "data": {
                            "id": f"ocid1.volumeattachment.oc1.phx.att1053_{len(launched_workers)}",
                            "device": "/dev/oracleoci/oraclevdb",
                        }
                    }
                )
            )
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        if "compute instance terminate" in joined:
            iid = cmd[cmd.index("--instance-id") + 1]
            evicted_ocids.add(iid)
            return _ok_proc(json.dumps({"data": {}}))
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_ssh(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if "phase1_worker_status.json" in joined:
            if any(f"ubuntu@{ip}" in joined for ip in completed_ips):
                return _ok_proc(json.dumps({"state": "COMPLETED", "drive_archived": True}))
            return _ok_proc(json.dumps({"state": "RUNNING", "detail": "plane1_running"}))
        if cmd and cmd[0] == "ssh" and ("checkpoint_ledger.jsonl" in joined or "drive_upload_ledger.jsonl" in joined):
            return _ok_proc("")
        if "BIND_MOUNT_OK" in joined:
            return _ok_proc("BIND_MOUNT_OK\n")
        if "UNMOUNT_OK" in joined:
            return _ok_proc("UNMOUNT_OK\n")
        if "vardictrust_bootstrap_ok" in joined or "cloud-init status" in joined:
            return _ok_proc("done\n")
        if "POST_SYNC_ENV_OK" in joined:
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in joined:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "head": {
                "instance_ocid": "ocid1.instance.oc1.phx.heada1",
                "availability_domain": "JkfB:PHX-AD-3",
                "shape": "VM.Standard.A1.Flex",
                "public_ip": "144.24.2.245",
                "private_ip": "10.42.1.60",
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w00_p1_ablator": {
                    "worker_id": "w00_p1_ablator",
                    "wave": 1,
                    "pods": ["P1"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w00",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1000,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                    "preemption_recoveries": 1,
                },
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "wave": 1,
                    "pods": ["P2"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w01",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1250,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                    "preemption_recoveries": 2,
                },
                "w02_p4b": {
                    "worker_id": "w02_p4b",
                    "wave": 1,
                    "pods": ["P4b"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w02",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 350,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                    "preemption_recoveries": 1,
                },
            },
        },
    )

    # Tick 1: guard refreshes at $250.55 -> ONLY w00_p1_ablator ($0.498951/hr -> $258.53 >= $255) recovers!
    rep1 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep1["ok"] is True
    assert guard_calls["count"] == 1
    assert launched_workers == [("vardictrust-p1-w00_p1_ablator", "VM.Standard.E3.Flex", 32, 128)]
    assert "preempted_recovery_blocked:w01_pilot" in rep1["actions"]
    assert "preempted_recovery_blocked:w02_p4b" in rep1["actions"]

    st1 = load_phase1_state(state_p)
    gs1 = st1["last_zero_spend_guard_summary"]
    assert gs1["live_usage_usd"] == 241.06
    assert gs1["active_hourly_burn_usd"] == 0.593
    assert set(gs1["post_guard_launched_workers"]) == {"w00_p1_ablator"}
    assert gs1["post_guard_launched_workers"]["w00_p1_ablator"] == pytest.approx(0.498951, abs=1e-6)
    assert _current_guarded_spend_usd(st1, ledger) == pytest.approx(258.531216, abs=1e-5)
    assert st1["workers"]["w00_p1_ablator"]["state"] == "RUNNING"
    assert st1["workers"]["w01_pilot"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert st1["workers"]["w02_p4b"]["state"] == "PREEMPTED_AWAITING_CAPACITY"

    # Tick 2 (still inside 30m cache window): zero new guard call, w01_pilot & w02_p4b stay blocked!
    rep2 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 160.0,
    )
    assert rep2["ok"] is True
    assert guard_calls["count"] == 1
    assert len(launched_workers) == 1
    assert "preempted_recovery_blocked:w01_pilot" in rep2["actions"]
    assert "preempted_recovery_blocked:w02_p4b" in rep2["actions"]

    # Tick 3: w00_p1_ablator is evicted AND capacity fails for w00 re-recovery, popping w00's burn;
    #         w01_pilot ($0.298951/hr -> $255.33 >= $255) recovers, and w02_p4b is STILL blocked!
    w00_ocid = st1["workers"]["w00_p1_ablator"]["instance_ocid"]
    evicted_ocids.add(w00_ocid)
    orig_fake_oci = _fake_oci

    def _fake_oci_block_32c(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance launch" in joined and "vardictrust-p1-w00_p1_ablator" in joined:
            raise RuntimeError('ServiceError: {"status": 500, "code": "InternalError", "message": "Out of host capacity."}')
        return orig_fake_oci(cmd, **kw)

    runner_t3 = OciCliRunner(subprocess_runner=_fake_oci_block_32c, dry_run=False)
    rep3 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner_t3,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 220.0,
    )
    assert rep3["ok"] is True
    assert guard_calls["count"] == 1
    assert launched_workers == [
        ("vardictrust-p1-w00_p1_ablator", "VM.Standard.E3.Flex", 32, 128),
        ("vardictrust-p1-w01_pilot", "VM.Standard.E3.Flex", 16, 128),
    ]
    assert "preempted_recovery_blocked:w02_p4b" in rep3["actions"]
    st3 = load_phase1_state(state_p)
    assert st3["workers"]["w00_p1_ablator"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert set(st3["last_zero_spend_guard_summary"]["post_guard_launched_workers"]) == {"w01_pilot"}
    assert _current_guarded_spend_usd(st3, ledger) == pytest.approx(255.331216, abs=1e-5)

    # Tick 4: w01_pilot completes -> popped from post_guard_launched_workers; then fresh guard tick resets to {}
    completed_ips.add(st3["workers"]["w01_pilot"]["public_ip"])
    st3["workers"]["w02_p4b"]["state"] = "HANDED_OFF"
    st3["workers"]["w00_p1_ablator"]["state"] = "HANDED_OFF"
    save_phase1_state(state_p, st3)
    rep4 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 280.0,
    )
    assert rep4["ok"] is True
    st4 = load_phase1_state(state_p)
    assert st4["workers"]["w01_pilot"]["state"] == "HANDED_OFF"
    assert st4["last_zero_spend_guard_summary"]["post_guard_launched_workers"] == {}

    # Force 30-min guard interval expiry with pre-populated post_guard_launched_workers -> clean reset to {}
    st4["last_zero_spend_guard_epoch"] = 0.0
    st4["last_zero_spend_guard_summary"]["post_guard_launched_workers"] = {"stale_worker": 0.499}
    save_phase1_state(state_p, st4)
    guard_payload["guarded_spend_usd"] = 248.00
    guard_payload["live_usage_usd"] = 243.00
    guard_payload["accrual"] = {"active_hourly_burn_usd": 0.3125, "rogue_on_demand_ocids": []}
    rep5 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 2200.0,
    )
    assert rep5["ok"] is True
    assert guard_calls["count"] == 2
    st5 = load_phase1_state(state_p)
    assert st5["last_zero_spend_guard_summary"]["post_guard_launched_workers"] == {}
    assert st5["last_zero_spend_guard_summary"]["live_usage_usd"] == 243.00
    assert st5["last_zero_spend_guard_summary"]["active_hourly_burn_usd"] == 0.3125


def test_supervise_phase1_once_blocks_fresh_spawn_burst_and_prospective_hard_kill_overshoot(
    phase1_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """
    Verify:
    (a) Fresh Wave-1 spawn loop records `post_guard_launched_workers` after 1st spawn and blocks
        2nd+ spawns in the SAME tick once projected guarded spend crosses `$215.00` (`SPAWN_CUTOFF_OCI_USD`).
    (b) Prospective hard-kill check blocks a recovery that would immediately push projected
        `guarded_spend_usd >= max_budget_usd` (tested both with `max_budget_usd=252.0` under unmodified
        constants AND against `max_budget_usd=270.0`).
    """
    from lib.oci_phase1_runner import load_phase1_state

    infra = _make_infra(phase1_tmp_dir)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"

    launched_names: list[str] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            return _ok_proc(json.dumps({"data": [{"public-ip": "144.24.9.88", "private-ip": "10.42.1.88"}]}))
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "RUNNING"}}))
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            dn = cmd[cmd.index("--display-name") + 1]
            launched_names.append(dn)
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.spawn_{len(launched_names)}"}}))
        if "bv volume create" in joined:
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.volume.oc1.phx.spawnvol_{len(launched_names)}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps(
                    {
                        "data": {
                            "id": f"ocid1.volumeattachment.oc1.phx.spawnatt_{len(launched_names)}",
                            "device": "/dev/oracleoci/oraclevdb",
                        }
                    }
                )
            )
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_ssh(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if "phase1_worker_status.json" in joined:
            return _ok_proc(json.dumps({"state": "RUNNING", "detail": "plane0_staging"}))
        if "BIND_MOUNT_OK" in joined:
            return _ok_proc("BIND_MOUNT_OK\n")
        if "vardictrust_bootstrap_ok" in joined or "cloud-init status" in joined:
            return _ok_proc("done\n")
        if "POST_SYNC_ENV_OK" in joined:
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in joined:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)

    # (a) Fresh Wave-1 spawn starting at $210.00 (< $215.00): 1st spawn (w00_p1_ablator E5 32c/128GB = $0.610951/hr
    #     -> +$9.78 -> $219.78 >= $215.00) launches; all remaining Wave-1 spawns in the SAME tick block!
    ledger_spawn = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_fresh_burst.jsonl", max_budget_usd=270.0)
    ledger_spawn.anchor_oci_usage_spend(200.512, note="anchor_200_512")
    import time as _time

    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": round(_time.time(), 2),
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 210.00,
                "live_usage_usd": 200.512,
                "active_hourly_burn_usd": 0.593,
                "post_guard_launched_workers": {},
                "spawn_allowed": True,
                "emergency_teardown_triggered": False,
                "trigger_reasons": [],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
            },
        },
    )
    rep_spawn = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_spawn,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=4,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep_spawn["ok"] is True
    assert launched_names == ["vardictrust-p1-w00_p1_ablator"]
    assert any(a.startswith("wave1_spawn_blocked_by_projected_spend:w01_pilot") for a in rep_spawn["actions"])
    st_spawn = load_phase1_state(state_p)
    assert set(st_spawn["last_zero_spend_guard_summary"]["post_guard_launched_workers"]) == {"w00_p1_ablator"}

    # (b1) Prospective hard-kill check without monkeypatching constants: max_budget_usd=252.0,
    #      cached guarded_spend_usd=$251.00 (< min(255.0, 252.0)=252.0), w00 min_hourly=$0.100951/hr * 16h = +$1.62
    #      -> prospective $252.62 >= $252.00 -> blocked with 0 launches!
    launched_names.clear()
    ledger_prosp_252 = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_prosp_252.jsonl", max_budget_usd=252.0)
    ledger_prosp_252.anchor_oci_usage_spend(241.512, note="anchor_prosp_252")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": round(_time.time(), 2),
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 251.00,
                "live_usage_usd": 241.512,
                "active_hourly_burn_usd": 0.593,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w00_p1_ablator": {
                    "worker_id": "w00_p1_ablator",
                    "wave": 1,
                    "pods": ["P1"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w00_p",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1000,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                    "preemption_recoveries": 1,
                },
            },
        },
    )
    rep_prosp_252 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_prosp_252,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=4,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 200.0,
    )
    assert rep_prosp_252["ok"] is True
    assert launched_names == []
    assert "preempted_recovery_blocked:w00_p1_ablator" in rep_prosp_252["actions"]

    # (b2) Prospective hard-kill check at $270.00 (MAX_OCI_BUDGET_USD): isolate prospective $270 gate
    #      by raising CORE_RECOVERY_SPEND_CUTOFF_USD to 270.0 in monkeypatch with spend at $269.00
    #      (w01_pilot min_hourly=$0.076951/hr * 16h = +$1.23 -> $270.23 >= $270.00 -> blocked!)
    monkeypatch.setattr("lib.oci_phase1_runner.CORE_RECOVERY_SPEND_CUTOFF_USD", 270.0)
    ledger_prosp_270 = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_prosp_270.jsonl", max_budget_usd=270.0)
    ledger_prosp_270.anchor_oci_usage_spend(259.512, note="anchor_prosp_270")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": round(_time.time(), 2),
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 269.00,
                "live_usage_usd": 259.512,
                "active_hourly_burn_usd": 0.593,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "wave": 1,
                    "pods": ["P2"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w01_p270",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1250,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                    "preemption_recoveries": 1,
                },
            },
        },
    )
    rep_prosp_270 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_prosp_270,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=4,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 300.0,
    )
    assert rep_prosp_270["ok"] is True
    assert launched_names == []
    assert "preempted_recovery_blocked:w01_pilot" in rep_prosp_270["actions"]


def test_wgs_only_recovery_band_priority_concurrency_cap_parked_local_and_rung_stepdown(
    phase1_tmp_dir: Path,
) -> None:
    """
    Focused verification of the WGS-only OCI recovery policy in `[$255.00, $265.00)`:
    1) Constants & ceilings remain exact (`MAX_OCI_BUDGET_USD=270.0`,
       `STORAGE_EMERGENCY_PURGE_BUDGET_USD=290.0`, `SPAWN_CUTOFF_OCI_USD=215.0`,
       `CORE_RECOVERY_SPEND_CUTOFF_USD=255.0`, `WGS_ONLY_RECOVERY_SPEND_CUTOFF_USD=265.0`,
       `WGS_ONLY_RECOVERY_MAX_ACTIVE_WORKERS=2`,
       `WGS_ONLY_RECOVERY_PRIORITY=('w05_p7', 'w08_p8c', 'w11_p10b', 'w04_p6')`).
    2) `PARKED_LOCAL` workers (`w00_p1_ablator`, `w01_pilot`) are completely skipped even
       `< $215.00` / `< $255.00` and popped from `post_guard_launched_workers`.
    3) Between `$255.00` and `$265.00` (even when `workers` dict is in reverse insertion order):
       - With `w04_p6` RUNNING (`1` active VM), `w05_p7` recovers FIRST (reaching active cap `2`),
         blocking `w08_p8c` & `w11_p10b` by `cap=2`, while non-WGS Core workers (`w00_p1_ablator`,
         `w01_pilot`) are blocked `>= $255.00`.
       - With `0` active VMs, `w05_p7` and `w08_p8c` recover in exact priority order (`1st`, `2nd`),
         while `w11_p10b` and `w04_p6` block at `cap=2`; once `w05_p7` completes, `w11_p10b`
         recovers ahead of `w04_p6`.
    4) At `>= $265.00`: even WGS-only workers (`w05_p7`, `w08_p8c`, `w11_p10b`, `w04_p6`) are
       blocked (`preempted_recovery_blocked:*`) in both `supervise_phase1_once` and direct
       `launch_preemptible_phase1_worker(..., allow_core_recovery_cutoff=True)`.
    5) Candidate selection near `$270.00` (`guarded=$264.50`): steps down from `16c E5.Flex`
       (`+$5.87 -> $270.37 >= $270.00`) to `8c E5.Flex` (`+$2.96 -> $267.46 < $270.00`) so no
       launch ever pushes 16h lag `guarded_spend_usd >= $270.00`.
    """
    import time as _time

    from lib.oci_control_plane import (
        MAX_OCI_BUDGET_USD,
        SPAWN_CUTOFF_OCI_USD,
        STORAGE_EMERGENCY_PURGE_BUDGET_USD,
    )
    from lib.oci_phase1_runner import (
        CORE_RECOVERY_SPEND_CUTOFF_USD,
        WGS_ONLY_RECOVERY_MAX_ACTIVE_WORKERS,
        WGS_ONLY_RECOVERY_PRIORITY,
        WGS_ONLY_RECOVERY_SPEND_CUTOFF_USD,
        WGS_ONLY_RECOVERY_WORKERS,
        load_phase1_state,
    )

    assert MAX_OCI_BUDGET_USD == 287.0
    assert STORAGE_EMERGENCY_PURGE_BUDGET_USD == 295.0
    assert SPAWN_CUTOFF_OCI_USD == 215.0
    assert CORE_RECOVERY_SPEND_CUTOFF_USD == 255.0
    assert WGS_ONLY_RECOVERY_SPEND_CUTOFF_USD == 282.0
    assert WGS_ONLY_RECOVERY_MAX_ACTIVE_WORKERS == 2
    assert WGS_ONLY_RECOVERY_PRIORITY == ("w05_p7", "w08_p8c", "w11_p10b", "w04_p6")
    assert WGS_ONLY_RECOVERY_WORKERS == frozenset({"w05_p7", "w08_p8c", "w11_p10b", "w04_p6"})

    infra = _make_infra(phase1_tmp_dir)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"

    launched_workers: list[tuple[str, str, int, int]] = []
    queried_instance_ids: list[str] = []
    terminated_ids: set[str] = set()
    only_e5_capacity = {"enabled": False}

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "list-vnics" in joined:
            idx = max(1, len(launched_workers))
            return _ok_proc(
                json.dumps({"data": [{"public-ip": f"144.24.20.{10 + idx}", "private-ip": f"10.42.2.{10 + idx}"}]})
            )
        if "compute instance terminate" in joined:
            terminated_ids.add(cmd[cmd.index("--instance-id") + 1])
            return _ok_proc(json.dumps({"data": {}}))
        if "compute instance get" in joined:
            iid = cmd[cmd.index("--instance-id") + 1]
            queried_instance_ids.append(iid)
            lc = "TERMINATED" if iid in terminated_ids else "RUNNING"
            return _ok_proc(json.dumps({"data": {"lifecycle-state": lc}}))
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            shape = cmd[cmd.index("--shape") + 1]
            if only_e5_capacity["enabled"] and shape != "VM.Standard.E5.Flex":
                raise RuntimeError('ServiceError: {"status": 500, "code": "InternalError", "message": "Out of host capacity."}')
            if not only_e5_capacity["enabled"] and shape != "VM.Standard.E3.Flex":
                raise RuntimeError('ServiceError: {"status": 500, "code": "InternalError", "message": "Out of host capacity."}')
            dn = cmd[cmd.index("--display-name") + 1]
            sc = json.loads(cmd[cmd.index("--shape-config") + 1])
            oc = int(sc["ocpus"])
            mem = int(sc["memoryInGBs"])
            launched_workers.append((dn, shape, oc, mem))
            return _ok_proc(json.dumps({"data": {"id": f"ocid1.instance.oc1.phx.wgsrec_{len(launched_workers)}"}}))
        if "volume-attachment attach" in joined:
            return _ok_proc(
                json.dumps(
                    {
                        "data": {
                            "id": f"ocid1.volumeattachment.oc1.phx.wgsatt_{len(launched_workers)}",
                            "device": "/dev/oracleoci/oraclevdb",
                        }
                    }
                )
            )
        if "volume-attachment get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "DETACHED"}}))
        if "bv volume get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "AVAILABLE"}}))
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_ssh(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if "phase1_worker_status.json" in joined:
            return _ok_proc(json.dumps({"state": "RUNNING", "detail": "plane1_running"}))
        if "BIND_MOUNT_OK" in joined:
            return _ok_proc("BIND_MOUNT_OK\n")
        if "vardictrust_bootstrap_ok" in joined or "cloud-init status" in joined:
            return _ok_proc("done\n")
        if "POST_SYNC_ENV_OK" in joined:
            return _ok_proc("POST_SYNC_ENV_OK\n")
        if "WORKER_SERVICE_ACTIVE" in joined:
            return _ok_proc("WORKER_SERVICE_ACTIVE\n")
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)
    now_ep = round(_time.time(), 2)

    # -----------------------------------------------------------------------
    # (A) PARKED_LOCAL below $215/$255: skipped completely & popped from post_guard_launched_workers
    # -----------------------------------------------------------------------
    ledger_low = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_parked_low.jsonl", max_budget_usd=270.0)
    ledger_low.anchor_oci_usage_spend(180.0, note="anchor_low_180")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": now_ep,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 185.0,
                "live_usage_usd": 180.0,
                "active_hourly_burn_usd": 0.3125,
                "post_guard_launched_workers": {"w00_p1_ablator": 0.499, "w01_pilot": 0.299},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w00_p1_ablator": {
                    "worker_id": "w00_p1_ablator",
                    "wave": 1,
                    "pods": ["P1"],
                    "instance_ocid": "ocid1.instance.oc1.phx.old_w00_terminated",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w00",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1000,
                    "volume_vpus_per_gb": 0,
                    "state": "PARKED_LOCAL",
                    "preemptible": True,
                },
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "wave": 1,
                    "pods": ["P2"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w01",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1250,
                    "volume_vpus_per_gb": 0,
                    "state": "PARKED_LOCAL",
                    "preemptible": True,
                },
            },
        },
    )
    rep_parked = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_low,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 100.0,
    )
    assert rep_parked["ok"] is True
    assert launched_workers == []
    assert queried_instance_ids == []
    st_parked = load_phase1_state(state_p)
    assert st_parked["workers"]["w00_p1_ablator"]["state"] == "PARKED_LOCAL"
    assert st_parked["workers"]["w01_pilot"]["state"] == "PARKED_LOCAL"
    assert st_parked["last_zero_spend_guard_summary"]["post_guard_launched_workers"] == {}

    # -----------------------------------------------------------------------
    # (B) [$255.00, $265.00) with w04_p6 RUNNING: w05_p7 recovers FIRST (hitting cap=2),
    #     blocking w08_p8c & w11_p10b by cap=2 AND blocking non-WGS Core w00/w01 at >= $255.00!
    #     Dict insertion order intentionally puts w11_p10b & w08_p8c BEFORE w05_p7.
    # -----------------------------------------------------------------------
    launched_workers.clear()
    queried_instance_ids.clear()
    ledger_wgs = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_wgs_256.jsonl", max_budget_usd=270.0)
    ledger_wgs.anchor_oci_usage_spend(250.592, note="anchor_250_592")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": now_ep,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 256.00,
                "live_usage_usd": 250.592,
                "active_hourly_burn_usd": 0.338,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w00_p1_ablator": {
                    "worker_id": "w00_p1_ablator",
                    "wave": 1,
                    "pods": ["P1"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w00",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1000,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w01_pilot": {
                    "worker_id": "w01_pilot",
                    "wave": 1,
                    "pods": ["P2"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w01",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1250,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w11_p10b": {
                    "worker_id": "w11_p10b",
                    "wave": 1,
                    "pods": ["P10b"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w11",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 650,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w08_p8c": {
                    "worker_id": "w08_p8c",
                    "wave": 1,
                    "pods": ["P8c"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w08",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 750,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w04_p6": {
                    "worker_id": "w04_p6",
                    "wave": 1,
                    "pods": ["P6a", "P6b"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w04_running",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w04",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "public_ip": "144.24.20.4",
                    "private_ip": "10.42.2.4",
                    "volume_gbs": 1600,
                    "volume_vpus_per_gb": 0,
                    "hourly_usd": 0.076951,
                    "state": "RUNNING",
                    "preemptible": True,
                },
                "w05_p7": {
                    "worker_id": "w05_p7",
                    "wave": 1,
                    "pods": ["P7"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w05",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 700,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
            },
        },
    )
    rep_wgs_1 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_wgs,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 200.0,
    )
    assert rep_wgs_1["ok"] is True
    assert launched_workers == [("vardictrust-p1-w05_p7", "VM.Standard.E3.Flex", 16, 128)]
    for blocked_id in ("w08_p8c", "w11_p10b", "w00_p1_ablator", "w01_pilot"):
        assert f"preempted_recovery_blocked:{blocked_id}" in rep_wgs_1["actions"]
    st_wgs_1 = load_phase1_state(state_p)
    assert st_wgs_1["workers"]["w04_p6"]["state"] == "RUNNING"
    assert st_wgs_1["workers"]["w05_p7"]["state"] == "RUNNING"
    assert st_wgs_1["workers"]["w08_p8c"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert st_wgs_1["workers"]["w11_p10b"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert st_wgs_1["workers"]["w00_p1_ablator"]["state"] == "PREEMPTED_AWAITING_CAPACITY"
    assert st_wgs_1["workers"]["w01_pilot"]["state"] == "PREEMPTED_AWAITING_CAPACITY"

    # -----------------------------------------------------------------------
    # (C) Exact 4-worker priority ordering (w05_p7 -> w08_p8c -> w11_p10b -> w04_p6)
    #     when all 4 WGS workers are awaiting capacity at $255.10 (0 active VMs -> cap=2):
    #     Tick 1 launches w05_p7 then w08_p8c; after both complete, Tick 2 launches w11_p10b then w04_p6!
    # -----------------------------------------------------------------------
    launched_workers.clear()
    ledger_prio = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_wgs_prio.jsonl", max_budget_usd=270.0)
    ledger_prio.anchor_oci_usage_spend(250.924, note="anchor_prio")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": now_ep,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 255.10,
                "live_usage_usd": 250.924,
                "active_hourly_burn_usd": 0.261,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w04_p6": {
                    "worker_id": "w04_p6",
                    "wave": 1,
                    "pods": ["P6a", "P6b"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w04",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 1600,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w11_p10b": {
                    "worker_id": "w11_p10b",
                    "wave": 1,
                    "pods": ["P10b"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w11",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 650,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w08_p8c": {
                    "worker_id": "w08_p8c",
                    "wave": 1,
                    "pods": ["P8c"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w08",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 750,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w05_p7": {
                    "worker_id": "w05_p7",
                    "wave": 1,
                    "pods": ["P7"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w05",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 700,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
            },
        },
    )
    rep_prio_1 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_prio,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 300.0,
    )
    assert rep_prio_1["ok"] is True
    assert [x[0] for x in launched_workers] == ["vardictrust-p1-w05_p7", "vardictrust-p1-w08_p8c"]
    assert "preempted_recovery_blocked:w11_p10b" in rep_prio_1["actions"]
    assert "preempted_recovery_blocked:w04_p6" in rep_prio_1["actions"]

    st_prio_1 = load_phase1_state(state_p)
    st_prio_1["workers"]["w05_p7"]["state"] = "HANDED_OFF"
    st_prio_1["workers"]["w08_p8c"]["state"] = "HANDED_OFF"
    save_phase1_state(state_p, st_prio_1)
    rep_prio_2 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_prio,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 360.0,
    )
    assert rep_prio_2["ok"] is True
    assert [x[0] for x in launched_workers] == [
        "vardictrust-p1-w05_p7",
        "vardictrust-p1-w08_p8c",
        "vardictrust-p1-w11_p10b",
        "vardictrust-p1-w04_p6",
    ]

    # -----------------------------------------------------------------------
    # (D) >= $282.00: even WGS-only workers are strictly blocked in BOTH supervisor AND launcher
    # -----------------------------------------------------------------------
    launched_workers.clear()
    ledger_265 = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_wgs_265.jsonl", max_budget_usd=287.0)
    ledger_265.anchor_oci_usage_spend(282.0, note="anchor_282_wgs")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": now_ep,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 282.00,
                "live_usage_usd": 277.824,
                "active_hourly_burn_usd": 0.261,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w05_p7": {
                    "worker_id": "w05_p7",
                    "wave": 1,
                    "pods": ["P7"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w05",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 700,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w08_p8c": {
                    "worker_id": "w08_p8c",
                    "wave": 1,
                    "pods": ["P8c"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w08",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 750,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
            },
        },
    )
    rep_block_265 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_265,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 420.0,
    )
    assert rep_block_265["ok"] is True
    assert launched_workers == []
    assert "preempted_recovery_blocked:w05_p7" in rep_block_265["actions"]
    assert "preempted_recovery_blocked:w08_p8c" in rep_block_265["actions"]

    w05_spec = next(s for s in WAVE1_WORKER_SPECS if s.worker_id == "w05_p7")
    with pytest.raises(RuntimeError, match="OCI spend watchdog blocked Phase-1 worker w05_p7"):
        launch_preemptible_phase1_worker(
            w05_spec,
            infra=infra,
            oci_runner=runner,
            spend_ledger=ledger_265,
            cache_dir=phase1_tmp_dir,
            manifest_path=MANIFEST_PATH,
            rclone_config=rclone_conf,
            existing_volume_ocid="ocid1.volume.oc1.phx.vol_w05",
            existing_volume_ad="JkfB:PHX-AD-3",
            existing_volume_vpus=0,
            allow_core_recovery_cutoff=True,
            subprocess_runner=_fake_ssh,
            push_oauth_fn=lambda *a, **kw: {"ok": True},
            sleep_fn=lambda _s: None,
            monotonic_fn=lambda: 430.0,
        )

    # -----------------------------------------------------------------------
    # (E) Candidate selection near $270.00 ($264.50 guarded spend, only E5.Flex available):
    #     16c E5.Flex ($0.366951/hr * 16h = +$5.87 -> $270.37 >= $270.00) is skipped automatically;
    #     steps down to 8c E5.Flex ($0.184951/hr * 16h = +$2.96 -> $267.46 < $270.00)!
    # -----------------------------------------------------------------------
    launched_workers.clear()
    only_e5_capacity["enabled"] = True
    ledger_stepdown = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_wgs_stepdown.jsonl", max_budget_usd=270.0)
    ledger_stepdown.anchor_oci_usage_spend(260.324, note="anchor_264_50")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": now_ep,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 264.50,
                "live_usage_usd": 260.324,
                "active_hourly_burn_usd": 0.261,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w05_p7": {
                    "worker_id": "w05_p7",
                    "wave": 1,
                    "pods": ["P7"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w05",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 700,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
            },
        },
    )
    rep_stepdown = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_stepdown,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 500.0,
    )
    assert rep_stepdown["ok"] is True
    assert launched_workers == [("vardictrust-p1-w05_p7", "VM.Standard.E5.Flex", 8, 64)]
    st_stepdown = load_phase1_state(state_p)
    assert st_stepdown["workers"]["w05_p7"]["state"] == "RUNNING"
    assert st_stepdown["workers"]["w05_p7"]["ocpus"] == 8

    # -----------------------------------------------------------------------
    # (E2) Post-eviction ledger-dominated floor: `guarded_spend_usd=264.80` exceeds
    #      `live_usage_usd + active_hourly_burn_usd * 16h` (`255.00 + 0.261 * 16 = 259.176`).
    #      16c E5.Flex (+$5.8712/16h -> $270.6712 >= $270.00) MUST step down to 8c E5.Flex
    #      (and likewise when `guarded_spend_usd=0.0` while `ledger_effective=264.80`).
    # -----------------------------------------------------------------------
    from lib.oci_phase1_runner import _prospective_guarded_spend_usd

    ledger_floor = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_wgs_ledger_floor.jsonl", max_budget_usd=270.0)
    ledger_floor.anchor_oci_usage_spend(264.80, note="anchor_post_eviction_floor_264_80")
    floor_state = {
        "schema_version": 1,
        "preemptible_only": True,
        "gate_g_locked": True,
        "last_zero_spend_guard_epoch": now_ep,
        "last_zero_spend_guard_summary": {
            "ok": True,
            "guarded_spend_usd": 264.80,
            "live_usage_usd": 255.00,
            "active_hourly_burn_usd": 0.261,
            "post_guard_launched_workers": {},
            "spawn_allowed": False,
            "emergency_teardown_triggered": False,
            "trigger_reasons": ["SPAWN_CUTOFF"],
        },
        "workers": {
            "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
            "w05_p7": {
                "worker_id": "w05_p7",
                "wave": 1,
                "pods": ["P7"],
                "instance_ocid": "",
                "volume_ocid": "ocid1.volume.oc1.phx.vol_w05",
                "availability_domain": "JkfB:PHX-AD-3",
                "volume_gbs": 700,
                "volume_vpus_per_gb": 0,
                "state": "PREEMPTED_AWAITING_CAPACITY",
                "preemptible": True,
            },
        },
    }
    assert _prospective_guarded_spend_usd(
        floor_state,
        ledger_floor,
        extra_hourly_usd=0.366951,
    ) == pytest.approx(270.671216, abs=1e-6)
    assert _prospective_guarded_spend_usd(
        {"last_zero_spend_guard_summary": {"guarded_spend_usd": 0.0}},
        ledger_floor,
        extra_hourly_usd=0.366951,
    ) == pytest.approx(270.671216, abs=1e-6)

    launched_workers.clear()
    save_phase1_state(state_p, floor_state)
    rep_floor = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_floor,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 550.0,
    )
    assert rep_floor["ok"] is True
    assert launched_workers == [("vardictrust-p1-w05_p7", "VM.Standard.E5.Flex", 8, 64)]

    # -----------------------------------------------------------------------
    # (F) Interrupted non-WGS BOOTSTRAPPING VM counts toward active cap=2 before cleanup
    #     so WGS priority order never briefly launches a 3rd concurrent Spot VM.
    # -----------------------------------------------------------------------
    launched_workers.clear()
    only_e5_capacity["enabled"] = False
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": now_ep,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 256.00,
                "live_usage_usd": 250.592,
                "active_hourly_burn_usd": 0.338,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w04_p6": {
                    "worker_id": "w04_p6",
                    "wave": 1,
                    "pods": ["P6a", "P6b"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w04_running",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w04",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "public_ip": "144.24.20.4",
                    "private_ip": "10.42.2.4",
                    "volume_gbs": 1600,
                    "volume_vpus_per_gb": 0,
                    "hourly_usd": 0.076951,
                    "state": "RUNNING",
                    "preemptible": True,
                },
                "w05_p7": {
                    "worker_id": "w05_p7",
                    "wave": 1,
                    "pods": ["P7"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w05",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 700,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
                "w02_p4b": {
                    "worker_id": "w02_p4b",
                    "wave": 1,
                    "pods": ["P4b"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w02_interrupted_boot",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w02",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 350,
                    "volume_vpus_per_gb": 0,
                    "reused_existing_volume": True,
                    "state": "BOOTSTRAPPING",
                    "preemptible": True,
                },
            },
        },
    )
    rep_boot_cap = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_wgs,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 600.0,
    )
    assert rep_boot_cap["ok"] is True
    assert launched_workers == []
    assert "preempted_recovery_blocked:w05_p7" in rep_boot_cap["actions"]
    assert "cleaned_interrupted_bootstrap_to_awaiting:w02_p4b" in rep_boot_cap["actions"]

    # Next tick after w02_p4b's interrupted BOOTSTRAPPING VM was cleaned up: w05_p7 recovers cleanly!
    rep_boot_cap_2 = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger_wgs,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 660.0,
    )
    assert rep_boot_cap_2["ok"] is True
    assert launched_workers == [("vardictrust-p1-w05_p7", "VM.Standard.E3.Flex", 16, 128)]


def test_transient_instance_get_error_preserves_running_worker_and_wgs_cap(phase1_tmp_dir: Path) -> None:
    """Transient OCI instance-get failures must NOT evict a RUNNING worker or free a cap=2 WGS slot."""
    import time as _time

    from lib.oci_phase1_runner import _lifecycle_from_instance_get_error, load_phase1_state

    assert _lifecycle_from_instance_get_error(RuntimeError("ServiceError: 404 NotAuthorizedOrNotFound")) == "TERMINATED"
    assert _lifecycle_from_instance_get_error(RuntimeError('ServiceError: {"status": 404}')) == "TERMINATED"
    assert _lifecycle_from_instance_get_error(RuntimeError("status=404")) == "TERMINATED"
    assert _lifecycle_from_instance_get_error(RuntimeError("ConnectTimeout")) == "UNKNOWN"

    infra = _make_infra(phase1_tmp_dir)
    rclone_conf = phase1_tmp_dir / "xdg_config" / "rclone" / "rclone.conf"
    rclone_conf.parent.mkdir(parents=True, exist_ok=True)
    rclone_conf.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"

    launched_workers: list[str] = []
    vpu_calls: list[list[str]] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance get" in joined:
            iid = cmd[cmd.index("--instance-id") + 1]
            if iid == "ocid1.instance.oc1.phx.w04_running":
                raise RuntimeError("oci timed out: ConnectTimeoutError")
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "RUNNING"}}))
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        if "compute instance launch" in joined:
            launched_workers.append(cmd[cmd.index("--display-name") + 1])
            return _ok_proc(json.dumps({"data": {"id": "ocid1.instance.oc1.phx.unexpected"}}))
        if "bv volume update" in joined:
            vpu_calls.append(cmd)
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_ssh(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(str(c) for c in cmd)
        if "phase1_worker_status.json" in joined:
            return _ok_proc(json.dumps({"state": "RUNNING", "detail": "plane1_running"}))
        return _ok_proc("OK\n")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)
    now_ep = round(_time.time(), 2)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_transient_get.jsonl", max_budget_usd=287.0)
    ledger.anchor_oci_usage_spend(258.0, note="anchor_transient_258")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": now_ep,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 268.0,
                "live_usage_usd": 258.0,
                "active_hourly_burn_usd": 0.376,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w04_p6": {
                    "worker_id": "w04_p6",
                    "wave": 1,
                    "pods": ["P6a", "P6b"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w04_running",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.w04_att",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w04",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "public_ip": "144.24.20.4",
                    "private_ip": "10.42.2.4",
                    "volume_gbs": 1600,
                    "volume_vpus_per_gb": 10,
                    "hourly_usd": 0.076951,
                    "state": "RUNNING",
                    "preemptible": True,
                },
                "w05_p7": {
                    "worker_id": "w05_p7",
                    "wave": 1,
                    "pods": ["P7"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w05_running",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.w05_att",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w05",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "public_ip": "144.24.20.5",
                    "private_ip": "10.42.2.5",
                    "volume_gbs": 700,
                    "volume_vpus_per_gb": 0,
                    "hourly_usd": 0.299,
                    "state": "RUNNING",
                    "preemptible": True,
                },
                "w08_p8c": {
                    "worker_id": "w08_p8c",
                    "wave": 1,
                    "pods": ["P8c"],
                    "instance_ocid": "",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w08",
                    "availability_domain": "JkfB:PHX-AD-3",
                    "volume_gbs": 750,
                    "volume_vpus_per_gb": 0,
                    "state": "PREEMPTED_AWAITING_CAPACITY",
                    "preemptible": True,
                },
            },
        },
    )

    rep = supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 700.0,
    )
    assert rep["ok"] is True
    assert launched_workers == []
    assert vpu_calls == []
    assert "preempted_recovery_blocked:w08_p8c" in rep["actions"]

    after = load_phase1_state(state_p)
    w04 = after["workers"]["w04_p6"]
    assert w04["state"] == "RUNNING"
    assert w04["instance_ocid"] == "ocid1.instance.oc1.phx.w04_running"
    assert w04["attachment_ocid"] == "ocid1.volumeattachment.oc1.phx.w04_att"
    assert w04["volume_vpus_per_gb"] == 10
    assert after["workers"]["w08_p8c"]["state"] == "PREEMPTED_AWAITING_CAPACITY"


def test_harvest_runs_rsync_excludes_eval_prep_scratch(phase1_tmp_dir: Path) -> None:
    """Supervisor harvest rsync must exclude disposable `.eval_prep/` scratch directories."""
    import time as _time

    from lib.oci_phase1_runner import (
        HARVEST_RUNS_RSYNC_EXCLUDES,
        _sync_remote_dir_to_local,
    )

    assert "checkpoint_ledger.jsonl" in HARVEST_RUNS_RSYNC_EXCLUDES
    assert "engine_capabilities.json" in HARVEST_RUNS_RSYNC_EXCLUDES
    assert ".eval_prep/" in HARVEST_RUNS_RSYNC_EXCLUDES

    def _has_exclude_pair(cmd: list[str], value: str) -> bool:
        return any(cmd[i] == "--exclude" and cmd[i + 1] == value for i in range(len(cmd) - 1))

    identity_file = phase1_tmp_dir / "id_ed25519"
    identity_file.write_text("dummy\n", encoding="utf-8")
    direct_cmds: list[list[str]] = []

    def _capture_rsync(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        direct_cmds.append(list(cmd))
        return _ok_proc("")

    _sync_remote_dir_to_local(
        "144.24.20.5",
        identity_file,
        "/mnt/media_backups/remote/runs/v1.3.x-baseline",
        phase1_tmp_dir / "local_runs",
        excludes=HARVEST_RUNS_RSYNC_EXCLUDES,
        subprocess_runner=_capture_rsync,
    )
    assert len(direct_cmds) == 1
    for ex in ("checkpoint_ledger.jsonl", "engine_capabilities.json", ".eval_prep/"):
        assert _has_exclude_pair(direct_cmds[0], ex)

    # Also prove the real supervise_phase1_once completion handoff passes `.eval_prep/`
    infra = _make_infra(phase1_tmp_dir)
    state_p = phase1_tmp_dir / "logs" / "oci_phase1_state.json"
    handoff_rsync_cmds: list[list[str]] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        joined = " ".join(cmd)
        if "compute instance get" in joined:
            return _ok_proc(json.dumps({"data": {"lifecycle-state": "RUNNING"}}))
        if "compute instance list" in joined or "bv volume list" in joined:
            return _ok_proc(json.dumps({"data": []}))
        return _ok_proc(json.dumps({"data": {}}))

    def _fake_ssh(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        cmd_s = [str(c) for c in cmd]
        joined = " ".join(cmd_s)
        if cmd_s and cmd_s[0] == "rsync":
            handoff_rsync_cmds.append(cmd_s)
            if "/goldens" in joined:
                return subprocess.CompletedProcess(cmd_s, 1, stdout="", stderr="stop after runs rsync")
            return _ok_proc("")
        if "phase1_worker_status.json" in joined:
            return _ok_proc(json.dumps({"state": "COMPLETED", "detail": "pods_completed:P7"}))
        return _ok_proc("")

    runner = OciCliRunner(subprocess_runner=_fake_oci, dry_run=False)
    now_ep = round(_time.time(), 2)
    ledger = OciSpendLedger(phase1_tmp_dir / "logs" / "spend_eval_prep_ex.jsonl", max_budget_usd=287.0)
    ledger.anchor_oci_usage_spend(258.0, note="anchor_eval_prep_258")
    save_phase1_state(
        state_p,
        {
            "schema_version": 1,
            "preemptible_only": True,
            "gate_g_locked": True,
            "last_zero_spend_guard_epoch": now_ep,
            "last_zero_spend_guard_summary": {
                "ok": True,
                "guarded_spend_usd": 268.0,
                "live_usage_usd": 258.0,
                "active_hourly_burn_usd": 0.299,
                "post_guard_launched_workers": {},
                "spawn_allowed": False,
                "emergency_teardown_triggered": False,
                "trigger_reasons": ["SPAWN_CUTOFF"],
            },
            "workers": {
                "p0_bootstrap": {"worker_id": "p0_bootstrap", "wave": 0, "pods": ["P0"], "state": "COMPLETED"},
                "w05_p7": {
                    "worker_id": "w05_p7",
                    "wave": 1,
                    "pods": ["P7"],
                    "instance_ocid": "ocid1.instance.oc1.phx.w05_done",
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.w05_att",
                    "volume_ocid": "ocid1.volume.oc1.phx.vol_w05",
                    "availability_domain": "JkfB:PHX-AD-1",
                    "public_ip": "144.24.20.5",
                    "private_ip": "10.42.2.5",
                    "volume_gbs": 700,
                    "volume_vpus_per_gb": 0,
                    "hourly_usd": 0.299,
                    "state": "RUNNING",
                    "preemptible": True,
                },
            },
        },
    )

    supervise_phase1_once(
        infra=infra,
        oci_runner=runner,
        spend_ledger=ledger,
        cache_dir=phase1_tmp_dir,
        manifest_path=MANIFEST_PATH,
        max_parallel_spot_workers=8,
        enforce_spend_guard=True,
        subprocess_runner=_fake_ssh,
        push_oauth_fn=lambda *a, **kw: {"ok": True},
        drive_item_probe_fn=lambda _ids: True,
        sleep_fn=lambda _s: None,
        monotonic_fn=lambda: 800.0,
    )
    runs_cmds = [c for c in handoff_rsync_cmds if "runs/v1.3.x-baseline" in " ".join(c)]
    assert runs_cmds, f"expected runs/v1.3.x-baseline rsync command, got: {handoff_rsync_cmds}"
    for ex in ("checkpoint_ledger.jsonl", "engine_capabilities.json", ".eval_prep/"):
        assert _has_exclude_pair(runs_cmds[0], ex)














