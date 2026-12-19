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
import subprocess
import sys
import uuid

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from lib._conveyor import DEFAULT_CACHE_DIR
from lib.oci_colocated_orchestrator import (
    build_colocated_pod_execution_plan,
    run_pod_compute_and_harvest_live,
)
from lib.oci_phase1_runner import (
    WAVE1_WORKER_SPECS,
    _probe_retained_items_ready_on_drive,
    _render_chain_worker_script,
)
from lib.resource_governor import CheckpointLedger
from lib.run_claim_shard import (
    _infer_dataset_and_arm,
    _resolve_locus_bam_and_ref,
    precompute_claim_shard,
)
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
