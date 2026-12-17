# Real-data provenance:
# - /mnt/media_backups/VarDictRust-clinical-v2-study/golden/vardict.simple.vcf
#   (SHA-256 0cbf8cab766540cca629911b605cc1ae3f5a9dc5377f3034c716f022c642a278)
# - /mnt/media_backups/VarDictRust-clinical-v2-study/benchmarks/clinical-v2-study/config/plane0_pods_manifest.json
#   (verbatim rows P2_HPC5_ILM1_SampleA_SRR13289963 [Tier-1], P2_HPC1_AFR_NA19240_NA19240.final.cram [Tier-0],
#    and P3_C12D3_HG002_AVITI_LngInsert_34x [Tier-2])
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR, DEFAULT_MANIFEST, REPO_ROOT
from lib.drive_archive import RollingUploadLedger, classify_item_prep_tier
from lib.oci_always_free_drain import (
    COMBINED_DAILY_CEILING_BYTES,
    GOOGLE_DRIVE_DAILY_CLIFF_BYTES,
    LOCAL_HOST_RESERVE_BYTES,
    MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES,
    MAX_PEER_LEDGER_STALENESS_SEC,
    MIN_A1_ROOT_FREE_BYTES,
    OCI_MAX_DAILY_UPLOAD_BYTES,
    RCLONE_MAX_DURATION_FLAG,
    CoordinatedUploadLedger,
    purge_interrupted_preemptible_partials,
    run_priority0_fast_handoff,
    run_priority_drive_drain_cycle,
    verify_aarch64_vs_x86_64_vcf_determinism,
    verify_bundle_remote_md5_and_sq_m5,
)
from lib.oci_control_plane import OciCliRunner


GOLDEN_SIMPLE_VCF = REPO_ROOT / "golden" / "vardict.simple.vcf"
EXPECTED_GOLDEN_VCF_SHA256 = "0cbf8cab766540cca629911b605cc1ae3f5a9dc5377f3034c716f022c642a278"


@pytest.fixture
def oci_tmp_dir():
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_oci_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def _load_real_manifest_slice(item_ids: set[str]) -> dict:
    full = json.loads(Path(DEFAULT_MANIFEST).read_text(encoding="utf-8"))
    items = [it for it in full["items"] if it.get("id") in item_ids]
    assert {it["id"] for it in items} == item_ids
    return {
        "schema_version": full["schema_version"],
        "references": full["references"],
        "items": items,
    }


def _md5_bytes(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


def _write_mock_rclone_conf(cache_dir: Path, *, age_sec: float = 0.0, now_epoch: float | None = None) -> Path:
    conf_dir = cache_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    conf = conf_dir / "rclone.conf"
    tmp_conf = conf_dir / f".rclone.conf.{uuid.uuid4().hex[:6]}.tmp"
    tmp_conf.write_text("[vardictrust_gdrive]\ntype = drive\nscope = drive\n", encoding="utf-8")
    os.chmod(tmp_conf, 0o400)
    os.replace(tmp_conf, conf)
    if age_sec > 0.0:
        base_now = time.time() if now_epoch is None else float(now_epoch)
        ts = base_now - age_sec
        os.utime(conf, (ts, ts))
    return conf


class _FakeStatVfs:
    def __init__(self, free_bytes: int) -> None:
        self.f_frsize = 4096
        self.f_bavail = free_bytes // 4096


def test_coordinated_ledger_staleness_unified_md5_delete_gate_and_real_golden_vcf(
    oci_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
):
    # Review Focus #4: real golden/vardict.simple.vcf determinism + drift via harness/compare_vcf.py,
    # fail-closed peer ledger freshness (>2h), 620+50<=670 GiB/24h cap, preemptible partial purge,
    # and unified MD5 + dedupe + @SQ M5 pre-delete gate on real plane0_pods_manifest.json rows.
    assert GOLDEN_SIMPLE_VCF.is_file()
    actual_sha = hashlib.sha256(GOLDEN_SIMPLE_VCF.read_bytes()).hexdigest()
    assert actual_sha == EXPECTED_GOLDEN_VCF_SHA256

    raw_lines = GOLDEN_SIMPLE_VCF.read_text(encoding="utf-8").splitlines()
    hdr_lines = [ln for ln in raw_lines if ln.startswith("#")]
    data_lines = [ln for ln in raw_lines if not ln.startswith("#")]
    rec_69302 = next(ln for ln in data_lines if ln.startswith("1\t69302\t.\tC\tT\t") and "AF=0.0049;" in ln)
    rec_69428 = next(ln for ln in data_lines if ln.startswith("1\t69428\t.\tT\tG\t") and "AF=0.3136;" in ln)

    x86_vcf = oci_tmp_dir / "x86_simple.vcf"
    arm_vcf = oci_tmp_dir / "aarch64_simple.vcf"
    arm_drift_vcf = oci_tmp_dir / "aarch64_drift.vcf"

    x86_hdr = [hdr_lines[0], "##fileDate=20261217", *hdr_lines[1:]]
    arm_hdr = [hdr_lines[0], "##fileDate=20261218", *hdr_lines[1:]]
    x86_vcf.write_text("\n".join([*x86_hdr, rec_69302, rec_69428]) + "\n", encoding="utf-8")
    arm_vcf.write_text("\n".join([*arm_hdr, rec_69302, rec_69428]) + "\n", encoding="utf-8")

    match_rep = verify_aarch64_vs_x86_64_vcf_determinism({"G1_simple": x86_vcf}, {"G1_simple": arm_vcf})
    assert match_rep.matched is True
    assert match_rep.total_variants == 2
    assert match_rep.eps == 0.0
    assert match_rep.mismatches == {}

    mutated_69428 = rec_69428.replace("AF=0.3136;", "AF=0.3137;", 1)
    assert mutated_69428 != rec_69428
    arm_drift_vcf.write_text("\n".join([*arm_hdr, rec_69302, mutated_69428]) + "\n", encoding="utf-8")
    drift_rep = verify_aarch64_vs_x86_64_vcf_determinism({"G1_simple": x86_vcf}, {"G1_simple": arm_drift_vcf})
    assert drift_rep.matched is False
    assert "G1_simple" in drift_rep.mismatches
    assert any("1:69428 T>G" in msg and "AF" in msg for msg in drift_rep.mismatches["G1_simple"])

    # CoordinatedUploadLedger: 620 + 50 <= 670 GiB < 750 GiB cliff, fail-closed on missing/stale > 2h peer
    assert OCI_MAX_DAILY_UPLOAD_BYTES == 620 * (1024**3)
    assert LOCAL_HOST_RESERVE_BYTES == 50 * (1024**3)
    assert COMBINED_DAILY_CEILING_BYTES == 670 * (1024**3)
    assert COMBINED_DAILY_CEILING_BYTES < GOOGLE_DRIVE_DAILY_CLIFF_BYTES
    assert MAX_PEER_LEDGER_STALENESS_SEC == 7200.0

    now_ts = time.time()
    oci_ledger_p = oci_tmp_dir / "logs" / "oci_upload_ledger.jsonl"
    host_peer_p = oci_tmp_dir / "logs" / "peer_ledgers" / "host_upload_ledger.jsonl"
    missing_coord = CoordinatedUploadLedger(oci_ledger_p, peer_ledger_paths=(host_peer_p,))
    with pytest.raises(RuntimeError, match="missing"):
        missing_coord.oci_remaining_bytes(now_epoch=now_ts)

    host_ledger = RollingUploadLedger(host_peer_p, max_daily_bytes=COMBINED_DAILY_CEILING_BYTES)
    host_ledger.record_upload("P1_LOCAL_ANCHOR", "vardictrust_gdrive:clinical-v2-study/p1", 50 * (1024**3), now_epoch=now_ts - 60)
    os.utime(host_peer_p, (now_ts - 60, now_ts - 60))

    coord = CoordinatedUploadLedger(oci_ledger_p, peer_ledger_paths=(host_peer_p,))
    assert coord.oci_remaining_bytes(now_epoch=now_ts) == 620 * (1024**3)

    # Peer exceeds 50 GiB reserve -> OCI cap shrinks so combined stays <= 670 GiB
    host_ledger.record_upload("P1_EXTRA", "vardictrust_gdrive:clinical-v2-study/p1b", 40 * (1024**3), now_epoch=now_ts - 30)
    os.utime(host_peer_p, (now_ts - 30, now_ts - 30))
    assert coord.oci_remaining_bytes(now_epoch=now_ts) == 580 * (1024**3)

    # Stale peer ledger (> 2h = 7200s) MUST fail closed
    os.utime(host_peer_p, (now_ts - 7500, now_ts - 7500))
    with pytest.raises(RuntimeError, match="stale"):
        coord.oci_remaining_bytes(now_epoch=now_ts)

    # Refresh peer mtime and test preemptible partial purge on real P2 item layout
    os.utime(host_peer_p, (now_ts - 10, now_ts - 10))
    manifest_slice = _load_real_manifest_slice(
        {"P2_HPC5_ILM1_SampleA_SRR13289963", "P2_HPC1_AFR_NA19240_NA19240.final.cram"}
    )
    t1_item = next(it for it in manifest_slice["items"] if it["id"] == "P2_HPC5_ILM1_SampleA_SRR13289963")
    t0_item = next(it for it in manifest_slice["items"] if it["id"] == "P2_HPC1_AFR_NA19240_NA19240.final.cram")
    assert classify_item_prep_tier(t1_item) == 1
    assert classify_item_prep_tier(t0_item) == 0

    prestage_dir = oci_tmp_dir / "prestage"
    cram_path = prestage_dir / t1_item["dest"]
    crai_path = Path(f"{cram_path}.crai")
    cram_path.parent.mkdir(parents=True, exist_ok=True)
    cram_bytes = b"CRAM_VERBATIM_PAYLOAD_P2_HPC5"
    crai_bytes = b"CRAI_INDEX_PAYLOAD_P2_HPC5"
    cram_path.write_bytes(cram_bytes)
    crai_path.write_bytes(crai_bytes)

    part_cram = cram_path.with_name(f".{cram_path.name}.part.cram")
    aria2_f = Path(f"{cram_path}.aria2")
    item_tmp = prestage_dir / "tmp" / "item_P2_HPC5_ILM1_SampleA_SRR13289963"
    item_tmp.mkdir(parents=True, exist_ok=True)
    (item_tmp / "chunk.bin").write_bytes(b"partial")
    part_cram.write_bytes(b"partial")
    aria2_f.write_bytes(b"aria2")

    purged = purge_interrupted_preemptible_partials(oci_tmp_dir)
    assert not part_cram.exists()
    assert not aria2_f.exists()
    assert not item_tmp.exists()
    assert cram_path.is_file() and crai_path.is_file()
    assert len(purged) >= 3

    # Unified bundle verify: missing MD5 on .crai MUST fail; @SQ M5 failure MUST fail; dedupe + valid MD5 + @SQ M5 MUST pass
    rclone_conf = _write_mock_rclone_conf(oci_tmp_dir, age_sec=120.0, now_epoch=now_ts)
    expected_sq = manifest_slice["references"]["GRCh38.d1.vd1"]["expected_sq_md5_subset"]

    def _runner_missing_crai_md5(cmd, **kw):
        target = cmd[-1]
        if cmd[1] == "lsjson":
            if target.endswith(".crai"):
                payload = [{"Path": crai_path.name, "Size": len(crai_bytes), "ID": "id-crai", "Hashes": {}}]
            else:
                payload = [{"Path": cram_path.name, "Size": len(cram_bytes), "ID": "id-cram", "Hashes": {"md5": _md5_bytes(cram_bytes)}}]
            return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps(payload), stderr="")
        return subprocess.CompletedProcess(cmd, 0, stdout="[]", stderr="")

    monkeypatch.setattr("lib.oci_always_free_drain.validate_sq_m5_preflight", lambda p, sq, env=None: None)
    res_no_md5 = verify_bundle_remote_md5_and_sq_m5(
        t1_item,
        [cram_path, crai_path],
        rclone_config=rclone_conf,
        prestage_dir=prestage_dir,
        expected_sq_md5=expected_sq,
        runner=_runner_missing_crai_md5,
    )
    assert res_no_md5["verified"] is False
    assert any("md5" in e.lower() for e in res_no_md5["errors"])

    # Now test @SQ M5 failure refuses verification even when MD5 is valid
    dedupe_calls: list[list[str]] = []
    ls_counts = {"cram": 0}

    def _runner_dedupe_then_ok(cmd, **kw):
        if cmd[1] == "dedupe":
            dedupe_calls.append(list(cmd))
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        target = cmd[-1]
        if target.endswith(".crai"):
            payload = [{"Path": crai_path.name, "Size": len(crai_bytes), "ID": "id-crai", "Hashes": {"md5": _md5_bytes(crai_bytes)}}]
        else:
            ls_counts["cram"] += 1
            if ls_counts["cram"] == 1:
                payload = [
                    {"Path": cram_path.name, "Size": len(cram_bytes), "ID": "id-dup-1", "Hashes": {"md5": _md5_bytes(cram_bytes)}},
                    {"Path": cram_path.name, "Size": len(cram_bytes), "ID": "id-dup-2", "Hashes": {"md5": _md5_bytes(cram_bytes)}},
                ]
            else:
                payload = [{"Path": cram_path.name, "Size": len(cram_bytes), "ID": "id-dup-2", "Hashes": {"md5": _md5_bytes(cram_bytes)}}]
        return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps(payload), stderr="")

    def _fail_sq(p, sq, env=None):
        raise ValueError("@SQ M5 mismatch on chr1")

    monkeypatch.setattr("lib.oci_always_free_drain.validate_sq_m5_preflight", _fail_sq)
    res_bad_sq = verify_bundle_remote_md5_and_sq_m5(
        t1_item,
        [cram_path, crai_path],
        rclone_config=rclone_conf,
        prestage_dir=prestage_dir,
        expected_sq_md5=expected_sq,
        runner=_runner_dedupe_then_ok,
    )
    assert res_bad_sq["verified"] is False
    assert len(dedupe_calls) == 1
    assert any("@sq m5" in e.lower() for e in res_bad_sq["errors"])

    # With @SQ M5 passing and valid MD5 + dedupe, volume delete is allowed
    monkeypatch.setattr("lib.oci_always_free_drain.validate_sq_m5_preflight", lambda p, sq, env=None: None)
    ls_counts["cram"] = 0
    res_ok = verify_bundle_remote_md5_and_sq_m5(
        t1_item,
        [cram_path, crai_path],
        rclone_config=rclone_conf,
        prestage_dir=prestage_dir,
        expected_sq_md5=expected_sq,
        runner=_runner_dedupe_then_ok,
    )
    assert res_ok["verified"] is True
    assert res_ok["dedupe_invoked"] is True


def test_priority0_fast_handoff_tar_zst_and_9gb_decimal_cap(oci_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch):
    assert MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES == 9_000_000_000
    rclone_conf = _write_mock_rclone_conf(oci_tmp_dir, age_sec=60.0)

    run_dir = oci_tmp_dir / "runs" / "v1.3.x-baseline"
    (run_dir / "results").mkdir(parents=True, exist_ok=True)
    (run_dir / "shards").mkdir(parents=True, exist_ok=True)
    (oci_tmp_dir / "goldens" / "G1").mkdir(parents=True, exist_ok=True)
    (run_dir / "results" / "summary.tsv").write_text("arm\ttp\tfp\nArm_B1\t10\t0\n", encoding="utf-8")
    (run_dir / "shards" / "C01.json").write_text('{"claim":"C01","status":"OK"}\n', encoding="utf-8")
    shutil.copy2(GOLDEN_SIMPLE_VCF, oci_tmp_dir / "goldens" / "G1" / "vardict.simple.vcf")

    monkeypatch.setattr(
        "lib.oci_always_free_drain.sync_run_artifacts_to_drive",
        lambda *a, **kw: {"ok": True, "uploaded_bytes": 128},
    )
    monkeypatch.setattr(
        "lib.oci_always_free_drain.sync_goldens_to_drive",
        lambda *a, **kw: {"ok": True, "uploaded_bytes": 256},
    )

    oci_calls: list[list[str]] = []

    class _FakeOciRunner(OciCliRunner):
        def __init__(self, approx_size: int) -> None:
            super().__init__(dry_run=True)
            self._approx_size = approx_size

        def run_json(self, args, **kw):
            oci_calls.append(list(args))
            if args[:3] == ["os", "bucket", "get"]:
                assert "--fields" in args and "approximateSize" in args
                return {"data": {"approximate-size": self._approx_size}}
            if args[:3] == ["os", "object", "put"]:
                assert "--force" in args
                return {"data": {"opc-content-md5": "ok"}}
            return {"data": {}}

    rep = run_priority0_fast_handoff(
        engine_tag="v1.3.x-baseline",
        cache_dir=oci_tmp_dir,
        oci_runner=_FakeOciRunner(approx_size=1_000_000_000),
        object_storage_bucket="vardictrust-p0-mirror",
        object_storage_namespace="axtestns",
        rclone_config=rclone_conf,
    )
    assert rep.ok is True
    assert rep.object_storage_uploaded is True
    assert rep.bundle_path.endswith(".tar.zst")
    assert Path(rep.bundle_path).read_bytes()[:4] == b"\x28\xb5\x2f\xfd"
    assert rep.projected_total_object_storage_bytes <= MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES
    assert any(c[:3] == ["os", "object", "put"] and "--force" in c for c in oci_calls)

    # Exceeding 9.0 GB decimal (9_000_000_000 bytes) MUST raise RuntimeError BEFORE os object put
    oci_calls.clear()
    with pytest.raises(RuntimeError, match="9_000_000_000|9.0 GB"):
        run_priority0_fast_handoff(
            engine_tag="v1.3.x-baseline",
            cache_dir=oci_tmp_dir,
            oci_runner=_FakeOciRunner(approx_size=8_999_999_900),
            object_storage_bucket="vardictrust-p0-mirror",
            object_storage_namespace="axtestns",
            rclone_config=rclone_conf,
        )
    assert not any(c[:3] == ["os", "object", "put"] for c in oci_calls)


def test_drain_cycle_enforces_token_age_disk_free_priority_order_and_safe_delete(
    oci_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
):
    now_ts = time.time()
    manifest_slice = _load_real_manifest_slice(
        {"P2_HPC5_ILM1_SampleA_SRR13289963", "P3_C12D3_HG002_AVITI_LngInsert_34x"}
    )
    mf_path = oci_tmp_dir / "manifest_slice.json"
    mf_path.write_text(json.dumps(manifest_slice), encoding="utf-8")

    prestage_dir = oci_tmp_dir / "prestage"
    local_files: dict[str, tuple[Path, Path]] = {}
    for it in manifest_slice["items"]:
        p = prestage_dir / it["dest"]
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(f"CRAM:{it['id']}".encode("utf-8"))
        crai = Path(f"{p}.crai")
        crai.write_bytes(f"CRAI:{it['id']}".encode("utf-8"))
        local_files[it["id"]] = (p, crai)

    oci_ledger_p = oci_tmp_dir / "logs" / "oci_upload_ledger.jsonl"
    peer_p = oci_tmp_dir / "logs" / "peer_ledgers" / "host_upload_ledger.jsonl"
    RollingUploadLedger(peer_p).record_upload("H1", "remote:h1", 50 * (1024**3), now_epoch=now_ts - 60)
    os.utime(peer_p, (now_ts - 60, now_ts - 60))
    coord = CoordinatedUploadLedger(oci_ledger_p, peer_ledger_paths=(peer_p,))

    class _RecRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=True)
            self.calls: list[list[str]] = []

        def run_json(self, args, **kw):
            self.calls.append(list(args))
            return {"data": {}}

    oci_runner = _RecRunner()

    # 1) Root disk < 40 GiB MUST fail closed
    fresh_conf = _write_mock_rclone_conf(oci_tmp_dir, age_sec=60.0, now_epoch=now_ts)
    with pytest.raises(RuntimeError, match="40"):
        run_priority_drive_drain_cycle(
            pod_volume_map={"P2": "ocid1.vol.p2"},
            manifest_path=mf_path,
            cache_dir=oci_tmp_dir,
            coordinated_ledger=coord,
            oci_runner=oci_runner,
            rclone_config=fresh_conf,
            now_epoch=now_ts,
            statvfs_fn=lambda _: _FakeStatVfs(MIN_A1_ROOT_FREE_BYTES - (1024**3)),
        )

    # 2) Token age >= 45m (2700s) MUST fail closed
    stale_conf = _write_mock_rclone_conf(oci_tmp_dir, age_sec=2800.0, now_epoch=now_ts)
    with pytest.raises(RuntimeError, match="Stale rclone OAuth"):
        run_priority_drive_drain_cycle(
            pod_volume_map={"P2": "ocid1.vol.p2"},
            manifest_path=mf_path,
            cache_dir=oci_tmp_dir,
            coordinated_ledger=coord,
            oci_runner=oci_runner,
            rclone_config=stale_conf,
            now_epoch=now_ts,
            statvfs_fn=lambda _: _FakeStatVfs(80 * (1024**3)),
        )

    # 3) Priority-1 (P2) + refseq drain BEFORE Priority-2 (P3); P3 unverified -> NEVER deleted; P2 verified -> deleted with --force
    fresh_conf = _write_mock_rclone_conf(oci_tmp_dir, age_sec=120.0, now_epoch=now_ts)
    call_order: list[str] = []
    seen_max_daily: list[int] = []
    seen_envs: list[dict] = []

    def _fake_archive(**kw):
        call_order.append(f"pod:{kw['pod_id']}")
        seen_max_daily.append(int(kw["max_daily_upload_bytes"]))
        seen_envs.append(dict(kw.get("env") or {}))
        return {"pod_id": kw["pod_id"], "archived": [{"id": it["id"]} for it in (kw.get("items") or [])], "failed": [], "deferred_daily_cap": [], "ok": True}

    def _fake_refseq(**kw):
        call_order.append("refseq")
        seen_max_daily.append(int(kw["max_daily_upload_bytes"]))
        seen_envs.append(dict(kw.get("env") or {}))
        return {"direction": "push", "ok": True, "uploaded_bytes": 0}

    monkeypatch.setattr("lib.oci_always_free_drain.archive_pod_items_to_drive", _fake_archive)
    monkeypatch.setattr("lib.oci_always_free_drain.sync_csra_refseq_cache_with_drive", _fake_refseq)
    monkeypatch.setattr("lib.oci_always_free_drain.validate_sq_m5_preflight", lambda p, sq, env=None: None)

    def _fake_rclone_verify(cmd, **kw):
        target = cmd[-1]
        # P2 has valid MD5; P3 is missing remote MD5 -> MUST refuse P3 volume deletion!
        for iid, (cram_p, crai_p) in local_files.items():
            if target.endswith(cram_p.name):
                hashes = {"md5": _md5_bytes(cram_p.read_bytes())} if iid.startswith("P2_") else {}
                return subprocess.CompletedProcess(
                    cmd, 0, stdout=json.dumps([{"Path": cram_p.name, "Size": cram_p.stat().st_size, "ID": f"id-{iid}", "Hashes": hashes}]), stderr=""
                )
            if target.endswith(crai_p.name):
                hashes = {"md5": _md5_bytes(crai_p.read_bytes())} if iid.startswith("P2_") else {}
                return subprocess.CompletedProcess(
                    cmd, 0, stdout=json.dumps([{"Path": crai_p.name, "Size": crai_p.stat().st_size, "ID": f"id-{iid}-i", "Hashes": hashes}]), stderr=""
                )
        return subprocess.CompletedProcess(cmd, 0, stdout="[]", stderr="")

    rep = run_priority_drive_drain_cycle(
        pod_volume_map={"P3": "ocid1.vol.p3", "P2": "ocid1.vol.p2"},
        manifest_path=mf_path,
        cache_dir=oci_tmp_dir,
        coordinated_ledger=coord,
        oci_runner=oci_runner,
        rclone_config=fresh_conf,
        now_epoch=now_ts,
        statvfs_fn=lambda _: _FakeStatVfs(80 * (1024**3)),
        subprocess_runner=_fake_rclone_verify,
    )

    assert call_order == ["pod:P2", "refseq", "pod:P3"]
    assert all(cap == 620 * (1024**3) for cap in seen_max_daily)
    assert all(e.get("RCLONE_MAX_DURATION") == RCLONE_MAX_DURATION_FLAG and e.get("RCLONE_CUTOFF_MODE") == "soft" for e in seen_envs)
    assert rep.verified_pods == ("P2",)
    assert "P3" in rep.unverified_pods
    assert rep.deleted_volume_ocids == ("ocid1.vol.p2",)
    assert ["bv", "volume", "delete", "--volume-id", "ocid1.vol.p2", "--force"] in oci_runner.calls
    assert not any("ocid1.vol.p3" in c for c in oci_runner.calls)

    # 4) Shared affinity-chain volume MUST NOT be deleted if ANY mapped pod is unverified; protected volumes skipped
    oci_runner.calls.clear()
    shared_rep = run_priority_drive_drain_cycle(
        pod_volume_map={"P2": "ocid1.vol.shared_chain", "P3": "ocid1.vol.shared_chain"},
        manifest_path=mf_path,
        cache_dir=oci_tmp_dir,
        coordinated_ledger=coord,
        oci_runner=oci_runner,
        rclone_config=fresh_conf,
        now_epoch=now_ts,
        statvfs_fn=lambda _: _FakeStatVfs(80 * (1024**3)),
        subprocess_runner=_fake_rclone_verify,
    )
    assert shared_rep.deleted_volume_ocids == ()
    assert not any("ocid1.vol.shared_chain" in c for c in oci_runner.calls)

    oci_runner.calls.clear()
    prot_rep = run_priority_drive_drain_cycle(
        pod_volume_map={"P2": "ocid1.vol.p2_protected"},
        manifest_path=mf_path,
        cache_dir=oci_tmp_dir,
        coordinated_ledger=coord,
        oci_runner=oci_runner,
        rclone_config=fresh_conf,
        protected_volume_ocids=("ocid1.vol.p2_protected",),
        now_epoch=now_ts,
        statvfs_fn=lambda _: _FakeStatVfs(80 * (1024**3)),
        subprocess_runner=_fake_rclone_verify,
    )
    assert prot_rep.verified_pods == ("P2",)
    assert prot_rep.deleted_volume_ocids == ()
    assert prot_rep.skipped_protected_volumes == ("ocid1.vol.p2_protected",)
    assert not oci_runner.calls


def test_cross_arch_determinism_handles_vcf_gz_and_missing_keys(oci_tmp_dir: Path):
    import gzip

    raw_lines = GOLDEN_SIMPLE_VCF.read_text(encoding="utf-8").splitlines()
    hdr_lines = [ln for ln in raw_lines if ln.startswith("#")]
    data_lines = [ln for ln in raw_lines if not ln.startswith("#")][:5]
    x86_gz = oci_tmp_dir / "x86.vcf.gz"
    arm_gz = oci_tmp_dir / "arm.vcf.gz"
    with gzip.open(x86_gz, "wt", encoding="utf-8") as fh:
        fh.write("\n".join([hdr_lines[0], "##fileDate=20261217", *hdr_lines[1:], *data_lines]) + "\n")
    with gzip.open(arm_gz, "wt", encoding="utf-8") as fh:
        fh.write("\n".join([hdr_lines[0], "##fileDate=20261219", *hdr_lines[1:], *data_lines]) + "\n")

    ok = verify_aarch64_vs_x86_64_vcf_determinism({"G2_gz": x86_gz}, {"G2_gz": arm_gz})
    assert ok.matched is True
    assert ok.total_variants == 5

    empty = verify_aarch64_vs_x86_64_vcf_determinism({}, {})
    assert empty.matched is False

    mismatch_keys = verify_aarch64_vs_x86_64_vcf_determinism({"G2_gz": x86_gz}, {})
    assert mismatch_keys.matched is False
    assert "G2_gz" in mismatch_keys.mismatches


def test_token_expiry_gate_resilient_drain_daemon_and_head_shape_fallback(
    oci_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
):
    from datetime import datetime, timedelta, timezone
    from lib.oci_always_free_drain import (
        MIN_OAUTH_EXPIRY_REMAINING_SEC,
        OAuthTokenStaleError,
        _check_rclone_token_age,
        run_resilient_drain_daemon,
        select_drain_head_shape_and_ad,
    )

    now_ts = time.time()
    # 1. Fresh mtime (0s) with short JSON token expiry (10m < 25m) MUST fail closed with OAuthTokenStaleError
    exp_short = (datetime.fromtimestamp(now_ts, tz=timezone.utc) + timedelta(minutes=10)).isoformat()
    exp_fresh = (datetime.fromtimestamp(now_ts, tz=timezone.utc) + timedelta(minutes=58)).isoformat()
    conf_dir = oci_tmp_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    conf_p = conf_dir / "rclone.conf"

    def _write_expiry_conf(exp_iso: str) -> None:
        tok_json = json.dumps({"access_token": "dummy", "expiry": exp_iso}, separators=(",", ":"))
        tmp_p = conf_dir / f".rclone.conf.{uuid.uuid4().hex[:6]}.tmp"
        tmp_p.write_text(
            f"[vardictrust_gdrive]\ntype = drive\nscope = drive\ntoken = {tok_json}\n",
            encoding="utf-8",
        )
        os.chmod(tmp_p, 0o400)
        os.replace(tmp_p, conf_p)

    _write_expiry_conf(exp_short)
    assert MIN_OAUTH_EXPIRY_REMAINING_SEC == 1500.0
    with pytest.raises(OAuthTokenStaleError, match="expiry"):
        _check_rclone_token_age(conf_p, now_epoch=now_ts)

    _write_expiry_conf(exp_fresh)
    assert _check_rclone_token_age(conf_p, now_epoch=now_ts) < 5.0

    # 2. Resilient drain daemon: Cycle 1 PAUSED_OAUTH_WAIT (short expiry) -> home refreshes ->
    #    Cycle 2 PAUSED_DAILY_QUOTA -> Cycle 3 verified COMPLETED (zero premature volume delete)
    manifest_slice = _load_real_manifest_slice({"P2_HPC5_ILM1_SampleA_SRR13289963"})
    t1_item = manifest_slice["items"][0]
    mf_path = oci_tmp_dir / "manifest_daemon.json"
    mf_path.write_text(json.dumps(manifest_slice), encoding="utf-8")

    prestage_dir = oci_tmp_dir / "prestage"
    cram_path = prestage_dir / t1_item["dest"]
    crai_path = Path(f"{cram_path}.crai")
    cram_path.parent.mkdir(parents=True, exist_ok=True)
    cram_bytes = b"CRAM_DAEMON_REAL_P2"
    crai_bytes = b"CRAI_DAEMON_REAL_P2"
    cram_path.write_bytes(cram_bytes)
    crai_path.write_bytes(crai_bytes)

    _write_expiry_conf(exp_short)
    coord = CoordinatedUploadLedger(oci_tmp_dir / "logs" / "oci_upload_ledger.jsonl")

    class _FakeOciRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=False)
            self.calls: list[list[str]] = []

        def run_json(self, args, **kwargs):
            self.calls.append(list(args))
            if args[:3] == ["compute", "compute-capacity-report", "create"]:
                return {
                    "data": {
                        "shape-availabilities": [
                            {"instance-shape": "VM.Standard.A1.Flex", "instance-shape-config": {"ocpus": 2.0, "memory-in-gbs": 12.0}, "availability-status": "OUT_OF_HOST_CAPACITY"},
                            {"instance-shape": "VM.Standard.A1.Flex", "instance-shape-config": {"ocpus": 1.0, "memory-in-gbs": 6.0}, "availability-status": "OUT_OF_HOST_CAPACITY"},
                            {"instance-shape": "VM.Standard.E5.Flex", "instance-shape-config": {"ocpus": 1.0, "memory-in-gbs": 4.0}, "availability-status": "AVAILABLE"},
                        ]
                    }
                }
            return {"data": {"deleted": True}}

    oci_runner = _FakeOciRunner()
    sleeps: list[float] = []
    archive_call_count = {"n": 0}

    def fake_sleep(sec: float) -> None:
        sleeps.append(sec)
        # Simulate home 40m timer refreshing tmpfs rclone.conf while daemon is parked in PAUSED_OAUTH_WAIT
        if len(sleeps) == 1:
            os.chmod(conf_p, 0o600)
            _write_expiry_conf(exp_fresh)

    def fake_archive(*, pod_id, items, pre_file_transfer_hook=None, **kw):
        archive_call_count["n"] += 1
        if pre_file_transfer_hook is not None:
            pre_file_transfer_hook(cram_path, "remote:p2", len(cram_bytes))
        if archive_call_count["n"] == 1:
            return {
                "ok": True,
                "archived": [],
                "deferred_daily_cap": [{"id": t1_item["id"], "reason": "drive_api_user_rate_limit_exceeded"}],
                "quota_cooldown_triggered": True,
                "failed": [],
            }
        return {
            "ok": True,
            "archived": [{"id": t1_item["id"], "bytes": len(cram_bytes) + len(crai_bytes)}],
            "deferred_daily_cap": [],
            "quota_cooldown_triggered": False,
            "failed": [],
        }

    monkeypatch.setattr("lib.oci_always_free_drain.archive_pod_items_to_drive", fake_archive)
    monkeypatch.setattr(
        "lib.oci_always_free_drain.sync_csra_refseq_cache_with_drive",
        lambda **kw: {"ok": True, "direction": "push"},
    )
    monkeypatch.setattr("lib.oci_always_free_drain.validate_sq_m5_preflight", lambda *a, **kw: None)

    def fake_lsjson(cmd, **kw):
        target = cmd[-1]
        data = crai_bytes if target.endswith(".crai") else cram_bytes
        return subprocess.CompletedProcess(
            cmd,
            0,
            stdout=json.dumps([{"ID": "id-daemon-1", "Size": len(data), "Hashes": {"md5": _md5_bytes(data)}}]),
            stderr="",
        )

    daemon_rep = run_resilient_drain_daemon(
        pod_volume_map={"P2": "ocid1.vol.p2_daemon_test"},
        manifest_path=mf_path,
        cache_dir=oci_tmp_dir,
        coordinated_ledger=coord,
        oci_runner=oci_runner,
        rclone_config=conf_p,
        oauth_poll_sec=60.0,
        quota_cooldown_sec=1800.0,
        max_cycles=5,
        sleep_fn=fake_sleep,
        now_fn=lambda: now_ts,
        statvfs_fn=lambda _: _FakeStatVfs(80 * (1024**3)),
        subprocess_runner=fake_lsjson,
    )
    assert daemon_rep.ok is True
    assert daemon_rep.state == "COMPLETED"
    assert daemon_rep.cycles_run == 3
    assert daemon_rep.oauth_waits == 1
    assert daemon_rep.quota_cooldowns == 1
    assert sleeps == [60.0, 1800.0]
    assert daemon_rep.verified_pods == ("P2",)
    assert daemon_rep.deleted_volume_ocids == ("ocid1.vol.p2_daemon_test",)
    assert Path(daemon_rep.status_path).is_file()
    status_doc = json.loads(Path(daemon_rep.status_path).read_text(encoding="utf-8"))
    assert status_doc["state"] == "COMPLETED"

    # 3. select_drain_head_shape_and_ad falls back from OUT_OF_HOST_CAPACITY A1.Flex to 1 OCPU/4 GB E5.Flex
    pick = select_drain_head_shape_and_ad(
        oci_runner,
        tenancy_ocid="ocid1.tenancy.oc1..dummy0000",
        availability_domains=("JkfB:PHX-AD-1", "JkfB:PHX-AD-2", "JkfB:PHX-AD-3"),
        allow_e5_fallback=True,
    )
    assert pick["shape"] == "VM.Standard.E5.Flex"
    assert pick["role"] == "drain_x86"
    assert pick["ocpus"] == 1
    assert pick["memory_gbs"] == 4
    assert pick["hourly_usd"] == pytest.approx(0.038)
    assert pick["fallback_used"] is True
    assert pick["always_free"] is False
    assert pick["runtime_max_sec"] == 7 * 86400

    with pytest.raises(RuntimeError, match="No available drain head capacity"):
        select_drain_head_shape_and_ad(
            oci_runner,
            tenancy_ocid="ocid1.tenancy.oc1..dummy0000",
            availability_domains=("JkfB:PHX-AD-1",),
            allow_e5_fallback=False,
        )

