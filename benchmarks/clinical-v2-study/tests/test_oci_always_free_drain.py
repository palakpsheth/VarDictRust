# Real-data provenance:
# - /mnt/media_backups/VarDictRust-clinical-v2-study/golden/vardict.simple.vcf
#   (SHA-256 0cbf8cab766540cca629911b605cc1ae3f5a9dc5377f3034c716f022c642a278)
# - /mnt/media_backups/VarDictRust-clinical-v2-study/VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam
#   reheadered to match /mnt/media_backups/VarDictRust-clinical-v2-study/VarDictJava/testdata/fastas/hg19.fa.fai (CRAM 3.1 + @SQ M5)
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
_REAL_COLO829_CACHE: dict[str, Any] = {}


def _build_real_colo829_hg19_cram(out_dir: Path) -> tuple[Path, Path, Path, str]:
    """
    Build a real CRAM 3.1 + `.crai` slice reheadered from git-tracked `Colo829-18_S3-sort.bam`
    onto `hg19.fa` (`hg19.fa.fai` `chr1`), preserving real sequencing reads and real `@SQ M5`.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    cached = _REAL_COLO829_CACHE.get("slice")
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

    assert COLO829_S3_BAM.is_file(), f"Missing git-tracked Colo829 BAM: {COLO829_S3_BAM}"
    assert HG19_FASTA.is_file(), f"Missing git-tracked hg19 FASTA: {HG19_FASTA}"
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
    assert len(kept) >= 50, f"Expected >= 50 real Colo829 chr1 reads, got {len(kept)}"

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
    cache_dir = Path(DEFAULT_CACHE_DIR) / "tmp" / f"_pytest_colo829_cram_cache_{os.getpid()}"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cached_cram = cache_dir / cram_path.name
    cached_crai = cache_dir / crai_path.name
    cached_ref = cache_dir / ref_fa.name
    shutil.copy2(cram_path, cached_cram)
    shutil.copy2(crai_path, cached_crai)
    shutil.copy2(ref_fa, cached_ref)
    shutil.copy2(Path(f"{ref_fa}.fai"), Path(f"{cached_ref}.fai"))
    shutil.copy2(dict_path, cached_ref.with_suffix(".dict"))
    _REAL_COLO829_CACHE["slice"] = {
        "cram": cached_cram,
        "crai": cached_crai,
        "ref_fa": cached_ref,
        "fai": Path(f"{cached_ref}.fai"),
        "dict": cached_ref.with_suffix(".dict"),
        "m5": m5_chr1,
    }
    return cram_path, crai_path, ref_fa, m5_chr1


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
    real_cram, real_crai, real_ref_fa, real_m5 = _build_real_colo829_hg19_cram(oci_tmp_dir / "real_colo829_t1")
    shutil.copy2(real_cram, cram_path)
    shutil.copy2(real_crai, crai_path)
    cram_bytes = cram_path.read_bytes()
    crai_bytes = crai_path.read_bytes()

    part_cram = cram_path.with_name(f".{cram_path.name}.part.cram")
    aria2_f = Path(f"{cram_path}.aria2")
    item_tmp = prestage_dir / "tmp" / "item_P2_HPC5_ILM1_SampleA_SRR13289963"
    item_tmp.mkdir(parents=True, exist_ok=True)
    (item_tmp / "chunk.bin").write_bytes(cram_bytes[:64])
    part_cram.write_bytes(cram_bytes[:64])
    aria2_f.write_bytes(b"aria2")

    purged = purge_interrupted_preemptible_partials(oci_tmp_dir)
    assert not part_cram.exists()
    assert not aria2_f.exists()
    assert not item_tmp.exists()
    assert cram_path.is_file() and crai_path.is_file()
    assert len(purged) >= 3

    # Unified bundle verify: missing MD5 on .crai MUST fail; @SQ M5 failure MUST fail; dedupe + valid MD5 + REAL @SQ M5 MUST pass
    rclone_conf = _write_mock_rclone_conf(oci_tmp_dir, age_sec=120.0, now_epoch=now_ts)
    expected_sq = {"chr1": real_m5}

    def _runner_missing_crai_md5(cmd, **kw):
        target = cmd[-1]
        if cmd[1] == "lsjson":
            if target.endswith(".crai"):
                payload = [{"Path": crai_path.name, "Size": len(crai_bytes), "ID": "id-crai", "Hashes": {}}]
            else:
                payload = [{"Path": cram_path.name, "Size": len(cram_bytes), "ID": "id-cram", "Hashes": {"md5": _md5_bytes(cram_bytes)}}]
            return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps(payload), stderr="")
        return subprocess.CompletedProcess(cmd, 0, stdout="[]", stderr="")

    res_no_md5 = verify_bundle_remote_md5_and_sq_m5(
        t1_item,
        [cram_path, crai_path],
        rclone_config=rclone_conf,
        ref_fasta=real_ref_fa,
        prestage_dir=prestage_dir,
        expected_sq_md5=expected_sq,
        runner=_runner_missing_crai_md5,
    )
    assert res_no_md5["verified"] is False
    assert any("md5" in e.lower() for e in res_no_md5["errors"])

    # Now test REAL @SQ M5 failure (mismatched M5 against real CRAM 3.1 header) refuses verification even when MD5 is valid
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

    res_bad_sq = verify_bundle_remote_md5_and_sq_m5(
        t1_item,
        [cram_path, crai_path],
        rclone_config=rclone_conf,
        ref_fasta=real_ref_fa,
        prestage_dir=prestage_dir,
        expected_sq_md5={"chr1": "0" * 32},
        runner=_runner_dedupe_then_ok,
    )
    assert res_bad_sq["verified"] is False
    assert len(dedupe_calls) == 1
    assert any("@sq m5" in e.lower() for e in res_bad_sq["errors"])

    # With REAL @SQ M5 passing and valid MD5 + dedupe, volume delete is allowed
    ls_counts["cram"] = 0
    res_ok = verify_bundle_remote_md5_and_sq_m5(
        t1_item,
        [cram_path, crai_path],
        rclone_config=rclone_conf,
        ref_fasta=real_ref_fa,
        prestage_dir=prestage_dir,
        expected_sq_md5=expected_sq,
        runner=_runner_dedupe_then_ok,
    )
    assert res_ok["verified"] is True
    assert res_ok["dedupe_invoked"] is True
    assert res_ok["sq_m5_checked"] == [str(cram_path)]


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
    real_cram, real_crai, real_ref_fa, real_m5 = _build_real_colo829_hg19_cram(oci_tmp_dir / "real_colo829_cycle")
    for ref_cfg in manifest_slice["references"].values():
        ref_cfg["fasta_path"] = str(real_ref_fa)
        ref_cfg["expected_sq_md5_subset"] = {"chr1": real_m5}
    mf_path = oci_tmp_dir / "manifest_slice.json"
    mf_path.write_text(json.dumps(manifest_slice), encoding="utf-8")

    prestage_dir = oci_tmp_dir / "prestage"
    local_files: dict[str, tuple[Path, Path]] = {}
    for it in manifest_slice["items"]:
        p = prestage_dir / it["dest"]
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(real_cram, p)
        crai = Path(f"{p}.crai")
        shutil.copy2(real_crai, crai)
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
    seen_rclone_flags: list[tuple[str, ...]] = []

    def _fake_archive(**kw):
        call_order.append(f"pod:{kw['pod_id']}")
        seen_max_daily.append(int(kw["max_daily_upload_bytes"]))
        seen_envs.append(dict(kw.get("env") or {}))
        seen_rclone_flags.append(tuple(kw.get("rclone_flags") or ()))
        return {"pod_id": kw["pod_id"], "archived": [{"id": it["id"]} for it in (kw.get("items") or [])], "failed": [], "deferred_daily_cap": [], "ok": True}

    def _fake_refseq(**kw):
        call_order.append("refseq")
        seen_max_daily.append(int(kw["max_daily_upload_bytes"]))
        seen_envs.append(dict(kw.get("env") or {}))
        seen_rclone_flags.append(tuple(kw.get("rclone_flags") or ()))
        return {"direction": "push", "ok": True, "uploaded_bytes": 0}

    monkeypatch.setattr("lib.oci_always_free_drain.archive_pod_items_to_drive", _fake_archive)
    monkeypatch.setattr("lib.oci_always_free_drain.sync_csra_refseq_cache_with_drive", _fake_refseq)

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
    assert all(
        e.get("RCLONE_MAX_DURATION") == RCLONE_MAX_DURATION_FLAG
        and e.get("RCLONE_CUTOFF_MODE") == "soft"
        and e.get("RCLONE_BWLIMIT") == "15M"
        and e.get("RCLONE_DRIVE_CHUNK_SIZE") == "64M"
        and e.get("RCLONE_DRIVE_UPLOAD_CUTOFF") == "64M"
        and e.get("RCLONE_TPSLIMIT") == "2.0"
        and e.get("RCLONE_TPSLIMIT_BURST") == "2"
        and e.get("RCLONE_TRANSFERS") == "1"
        for e in seen_envs
    )
    assert all(
        "--bwlimit" in fl
        and "15M" in fl
        and "--drive-chunk-size" in fl
        and "64M" in fl
        and "--drive-upload-cutoff" in fl
        and "--tpslimit" in fl
        and "2.0" in fl
        and "--tpslimit-burst" in fl
        and "--transfers" in fl
        and "off" not in fl
        and "128M" not in fl
        for fl in seen_rclone_flags
    )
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
    real_cram_d, real_crai_d, real_ref_d, real_m5_d = _build_real_colo829_hg19_cram(oci_tmp_dir / "real_colo829_daemon")
    for ref_cfg in manifest_slice["references"].values():
        ref_cfg["fasta_path"] = str(real_ref_d)
        ref_cfg["expected_sq_md5_subset"] = {"chr1": real_m5_d}
    mf_path = oci_tmp_dir / "manifest_daemon.json"
    mf_path.write_text(json.dumps(manifest_slice), encoding="utf-8")

    prestage_dir = oci_tmp_dir / "prestage"
    cram_path = prestage_dir / t1_item["dest"]
    crai_path = Path(f"{cram_path}.crai")
    cram_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(real_cram_d, cram_path)
    shutil.copy2(real_crai_d, crai_path)
    cram_bytes = cram_path.read_bytes()
    crai_bytes = crai_path.read_bytes()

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


def test_same_ad_0vpu_mount_comma_tags_large_file_50m_128m_detach_and_cross_ad_fallback(
    oci_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from datetime import datetime, timedelta, timezone
    from lib.oci_always_free_drain import (
        LARGE_UPLOAD_DRIVE_CHUNK_SIZE,
        LARGE_UPLOAD_MIN_OAUTH_EXPIRY_SEC,
        LARGE_UPLOAD_THRESHOLD_BYTES,
        OAuthTokenStaleError,
        discover_attached_staging_volumes,
        normalize_pod_volume_map,
        split_pod_tag,
        transfer_cross_ad_volume_via_receiver,
    )

    assert LARGE_UPLOAD_THRESHOLD_BYTES == 40 * (1024**3)
    assert LARGE_UPLOAD_MIN_OAUTH_EXPIRY_SEC == 50.0 * 60.0
    assert LARGE_UPLOAD_DRIVE_CHUNK_SIZE == "128M"
    assert split_pod_tag("P5a, P5b") == ("P5a", "P5b")
    assert normalize_pod_volume_map({"P5a,P5b": "ocid1.vol.p5"}) == {
        "P5a": "ocid1.vol.p5",
        "P5b": "ocid1.vol.p5",
    }

    # 1. Discover attached 0-VPU staging volumes & split comma-joined vardictrust_pod tags
    class _DiscoverRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=False)
            self.calls: list[list[str]] = []

        def run_json(self, args, **kw):
            cmd = [str(a) for a in args]
            self.calls.append(cmd)
            if cmd[:3] == ["compute", "volume-attachment", "list"]:
                return {
                    "data": [
                        {
                            "id": "ocid1.volumeattachment.oc1.phx.attp23",
                            "volume-id": "ocid1.volume.oc1.phx.volp23",
                            "instance-id": "ocid1.instance.oc1.phx.a1head",
                            "device": "/dev/oracleoci/oraclevdb",
                            "lifecycle-state": "ATTACHED",
                        }
                    ]
                }
            if cmd[:3] == ["bv", "volume", "list"]:
                return {
                    "data": [
                        {
                            "id": "ocid1.volume.oc1.phx.volp23",
                            "availability-domain": "JkfB:PHX-AD-1",
                            "lifecycle-state": "AVAILABLE",
                            "vpus-per-gb": 0,
                            "size-in-gbs": 1250,
                            "freeform-tags": {
                                "vardictrust_role": "staging",
                                "vardictrust_worker": "w01_pilot",
                                "vardictrust_pod": "P2,P3",
                            },
                        }
                    ]
                }
            if cmd[:3] == ["compute", "volume-attachment", "detach"]:
                return {"data": {}}
            if cmd[:3] == ["compute", "volume-attachment", "get"]:
                return {"data": {"lifecycle-state": "DETACHED"}}
            if cmd[:3] == ["bv", "volume", "get"]:
                return {"data": {"lifecycle-state": "AVAILABLE"}}
            if cmd[:3] == ["bv", "volume", "delete"]:
                return {"data": {}}
            return {"data": {}}

    disc_runner = _DiscoverRunner()
    p_map, v_meta = discover_attached_staging_volumes(
        disc_runner,
        compartment_ocid="ocid1.compartment.oc1..comp",
        instance_ocid="ocid1.instance.oc1.phx.a1head",
    )
    assert p_map == {"P2": "ocid1.volume.oc1.phx.volp23", "P3": "ocid1.volume.oc1.phx.volp23"}
    assert v_meta["ocid1.volume.oc1.phx.volp23"]["worker_id"] == "w01_pilot"
    assert v_meta["ocid1.volume.oc1.phx.volp23"]["attachment_ocid"] == "ocid1.volumeattachment.oc1.phx.attp23"

    # 2. >= 40 GiB upload requires >= 50m OAuth expiry TTL (40m fails, 55m succeeds)
    now_ts = time.time()
    conf_dir = oci_tmp_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    conf_p = conf_dir / "rclone.conf"

    def _set_exp(mins: int) -> None:
        exp_iso = (datetime.fromtimestamp(now_ts, tz=timezone.utc) + timedelta(minutes=mins)).isoformat()
        tok = json.dumps({"access_token": "tok", "expiry": exp_iso}, separators=(",", ":"))
        tmp = conf_dir / f".rclone.{uuid.uuid4().hex[:6]}.tmp"
        tmp.write_text(f"[vardictrust_gdrive]\ntype = drive\nscope = drive\ntoken = {tok}\n", encoding="utf-8")
        os.chmod(tmp, 0o400)
        os.replace(tmp, conf_p)

    # 3. Cross-AD 10-VPU -> 0-VPU receiver fallback
    ssh_calls: list[str] = []

    class _CrossAdRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=False)
            self.calls: list[list[str]] = []

        def run_json(self, args, **kw):
            cmd = [str(a) for a in args]
            self.calls.append(cmd)
            if cmd[:3] == ["bv", "volume", "create"]:
                assert cmd[cmd.index("--vpus-per-gb") + 1] == "10"
                assert cmd[cmd.index("--availability-domain") + 1] == "JkfB:PHX-AD-1"
                return {"data": {"id": "ocid1.volume.oc1.phx.recvvol01"}}
            if cmd[:3] == ["compute", "volume-attachment", "attach-paravirtualized-volume"]:
                return {"data": {"id": "ocid1.volumeattachment.oc1.phx.recvatt01", "device": "/dev/oracleoci/oraclevdc"}}
            if cmd[:3] == ["bv", "volume", "update"]:
                return {"data": {"id": cmd[cmd.index("--volume-id") + 1], "vpus-per-gb": int(cmd[cmd.index("--vpus-per-gb") + 1])}}
            if cmd[:3] == ["bv", "volume", "get"]:
                return {"data": {"lifecycle-state": "AVAILABLE"}}
            if cmd[:3] == ["compute", "instance", "get"]:
                return {"data": {"lifecycle-state": "TERMINATED"}}
            if cmd[:3] == ["compute", "volume-attachment", "get"]:
                return {"data": {"lifecycle-state": "DETACHED"}}
            return {"data": {}}

    def _fake_ssh_cross(cmd, **kw):
        ssh_calls.append(" ".join(str(x) for x in cmd))
        return subprocess.CompletedProcess(cmd, 0, stdout="OK\n", stderr="")

    ssh_key = oci_tmp_dir / "oci_vm_ed25519"
    ssh_key.write_text("dummy\n", encoding="utf-8")
    os.chmod(ssh_key, 0o600)
    cross_runner = _CrossAdRunner()
    cross_rec = transfer_cross_ad_volume_via_receiver(
        cross_runner,
        compartment_ocid="ocid1.compartment.oc1..comp",
        worker_id="w03_p5",
        pods=("P5a", "P5b"),
        worker_instance_ocid="ocid1.instance.oc1.phx.w03",
        worker_volume_ocid="ocid1.volume.oc1.phx.w03vol",
        worker_attachment_ocid="ocid1.volumeattachment.oc1.phx.w03att",
        worker_volume_gbs=850,
        worker_ad="JkfB:PHX-AD-2",
        worker_private_ip="10.42.1.55",
        head_instance_ocid="ocid1.instance.oc1.phx.a1head",
        head_ad="JkfB:PHX-AD-1",
        head_public_ip="198.51.100.10",
        ssh_key_path=ssh_key,
        subprocess_runner=_fake_ssh_cross,
        sleep_fn=lambda _: None,
    )
    assert cross_rec["ok"] is True
    assert cross_rec["receiver_volume_ocid"] == "ocid1.volume.oc1.phx.recvvol01"
    assert cross_rec["receiver_vpu"] == 0
    assert cross_rec["source_volume_deleted"] is True
    assert ["bv", "volume", "update", "--volume-id", "ocid1.volume.oc1.phx.recvvol01", "--vpus-per-gb", "0", "--force"] in cross_runner.calls
    assert ["bv", "volume", "delete", "--volume-id", "ocid1.volume.oc1.phx.w03vol", "--force"] in cross_runner.calls
    assert any("10.42.1.55" in c and "rsync" in c for c in ssh_calls)
    assert all("bash -lc" not in c for c in ssh_calls)
    assert any("bash -c" in c for c in ssh_calls)

    # 4. Mount attached 0-VPU volume at /mnt/media_backups/oci_volumes/<wid>, verify 50m large-file gate,
    #    unmount -> explicit detach -> bv volume delete --force ordering!
    _set_exp(40)
    vol_mount_dir = oci_tmp_dir / "oci_volumes" / "w01_pilot"
    manifest_slice = _load_real_manifest_slice({"P2_HPC5_ILM1_SampleA_SRR13289963"})
    t1_item = manifest_slice["items"][0]
    mf_path = oci_tmp_dir / "manifest_vol_mount.json"
    mf_path.write_text(json.dumps(manifest_slice), encoding="utf-8")

    prestage_vol = vol_mount_dir / "prestage"
    cram_p = prestage_vol / t1_item["dest"]
    crai_p = Path(f"{cram_p}.crai")
    cram_p.parent.mkdir(parents=True, exist_ok=True)
    # Build real Colo829 CRAM 3.1 + .crai reheadered to hg19.fa.fai
    real_cram, real_crai, real_ref_fa, real_m5 = _build_real_colo829_hg19_cram(oci_tmp_dir / "real_colo829_slice")
    shutil.copy2(real_cram, cram_p)
    shutil.copy2(real_crai, crai_p)

    coord = CoordinatedUploadLedger(oci_tmp_dir / "logs" / "oci_upload_ledger_mount.jsonl")
    events: list[str] = []

    def _fake_mount(dev_hint: str, mount_pt: Path, **kw) -> Path:
        events.append(f"mount:{mount_pt.name}")
        return mount_pt

    def _fake_unmount(mount_pt: Path, **kw) -> None:
        events.append(f"unmount:{mount_pt.name}")

    def _fake_archive_trigger_large(**kw):
        hook = kw.get("pre_file_transfer_hook")
        if hook is not None:
            hook(cram_p, "remote:p2_large.cram", LARGE_UPLOAD_THRESHOLD_BYTES)
        return {"ok": True, "archived": [{"id": t1_item["id"]}], "failed": [], "deferred_daily_cap": []}

    monkeypatch.setattr("lib.oci_always_free_drain.archive_pod_items_to_drive", _fake_archive_trigger_large)
    monkeypatch.setattr("lib.oci_always_free_drain.sync_csra_refseq_cache_with_drive", lambda **kw: {"ok": True})

    # 40m remaining < 50m floor for >= 40 GiB upload MUST raise OAuthTokenStaleError!
    with pytest.raises(OAuthTokenStaleError, match="expiry"):
        run_priority_drive_drain_cycle(
            pod_volume_map={"P2": "ocid1.volume.oc1.phx.volp23"},
            manifest_path=mf_path,
            cache_dir=oci_tmp_dir,
            coordinated_ledger=coord,
            oci_runner=disc_runner,
            rclone_config=conf_p,
            volume_mount_root=oci_tmp_dir / "oci_volumes",
            volume_attachments={
                "ocid1.volume.oc1.phx.volp23": {
                    "attachment_ocid": "ocid1.volumeattachment.oc1.phx.attp23",
                    "device": "/dev/oracleoci/oraclevdb",
                    "worker_id": "w01_pilot",
                }
            },
            mount_volume_fn=_fake_mount,
            unmount_volume_fn=_fake_unmount,
            now_epoch=now_ts,
            statvfs_fn=lambda _: _FakeStatVfs(80 * (1024**3)),
        )

    # Refresh to 55m remaining -> passes >= 50m large-file gate, verifies REAL CRAM 3.1 @SQ M5 + MD5,
    # then executes strict unmount -> explicit detach -> bv volume delete --force!
    _set_exp(55)
    events.clear()
    disc_runner.calls.clear()
    manifest_slice["references"]["GRCh38.d1.vd1"]["fasta_path"] = str(real_ref_fa)
    manifest_slice["references"]["GRCh38.d1.vd1"]["expected_sq_md5_subset"] = {"chr1": real_m5}
    mf_path.write_text(json.dumps(manifest_slice), encoding="utf-8")

    def _fake_lsjson_real(cmd, **kw):
        target = cmd[-1]
        src = crai_p if target.endswith(".crai") else cram_p
        raw = src.read_bytes()
        return subprocess.CompletedProcess(
            cmd,
            0,
            stdout=json.dumps([{"ID": f"id-{src.name}", "Size": len(raw), "Hashes": {"md5": _md5_bytes(raw)}}]),
            stderr="",
        )

    rep_ok = run_priority_drive_drain_cycle(
        pod_volume_map={"P2": "ocid1.volume.oc1.phx.volp23"},
        manifest_path=mf_path,
        cache_dir=oci_tmp_dir,
        coordinated_ledger=coord,
        oci_runner=disc_runner,
        rclone_config=conf_p,
        volume_mount_root=oci_tmp_dir / "oci_volumes",
        volume_attachments={
            "ocid1.volume.oc1.phx.volp23": {
                "attachment_ocid": "ocid1.volumeattachment.oc1.phx.attp23",
                "device": "/dev/oracleoci/oraclevdb",
                "worker_id": "w01_pilot",
            }
        },
        mount_volume_fn=_fake_mount,
        unmount_volume_fn=_fake_unmount,
        now_epoch=now_ts,
        statvfs_fn=lambda _: _FakeStatVfs(80 * (1024**3)),
        subprocess_runner=_fake_lsjson_real,
    )
    assert rep_ok.ok is True
    assert rep_ok.deleted_volume_ocids == ("ocid1.volume.oc1.phx.volp23",)
    assert events == ["mount:w01_pilot", "unmount:w01_pilot"]
    detach_idx = next(i for i, c in enumerate(disc_runner.calls) if c[:3] == ["compute", "volume-attachment", "detach"])
    del_idx = next(i for i, c in enumerate(disc_runner.calls) if c[:3] == ["bv", "volume", "delete"])
    assert detach_idx < del_idx, "Explicit detach MUST precede bv volume delete --force"


def test_mount_and_unmount_staging_volume_use_non_login_bash(oci_tmp_dir: Path) -> None:
    """Regression guard: non-login `bash -c` avoids Ubuntu `~/.bash_logout` `clear_console` rc=1 under systemd."""
    from lib.oci_always_free_drain import mount_attached_staging_volume, unmount_staging_volume

    recorded: list[list[str]] = []

    def _ok_runner(cmd, **kw):
        recorded.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    mnt_pt = oci_tmp_dir / "oci_volumes" / "w02_p4b"
    out_mnt = mount_attached_staging_volume(
        "/dev/oracleoci/oraclevdb",
        mnt_pt,
        volume_label="vt_w02_p4b",
        subprocess_runner=_ok_runner,
    )
    assert out_mnt == mnt_pt.resolve()

    unmount_staging_volume(mnt_pt, subprocess_runner=_ok_runner)

    assert len(recorded) == 2
    mount_cmd, unmount_cmd = recorded
    assert mount_cmd[:2] == ["bash", "-c"]
    assert "-lc" not in mount_cmd
    assert 'if mountpoint -q "$MNT"; then exit 0; fi' in mount_cmd[2]
    assert 'sudo mount "$DEV" "$MNT"' in mount_cmd[2]

    assert unmount_cmd[:2] == ["bash", "-c"]
    assert "-lc" not in unmount_cmd
    assert 'if mountpoint -q "$MNT"; then sudo umount "$MNT"; fi' in unmount_cmd[2]

    # Non-zero return codes still propagate as RuntimeError
    def _fail_runner(cmd, **kw):
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="simulated mount error")

    with pytest.raises(RuntimeError, match="Failed mounting attached staging volume.*rc=1"):
        mount_attached_staging_volume("/dev/oracleoci/oraclevdb", mnt_pt, subprocess_runner=_fail_runner)
    with pytest.raises(RuntimeError, match="Failed unmounting staging volume.*rc=1"):
        unmount_staging_volume(mnt_pt, subprocess_runner=_fail_runner)


def test_drain_cycle_resolves_head_rclone_not_mounted_worker_volume_binary(
    oci_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Regression guard: aarch64 head VM must use its own study_root rclone, never a mounted x86_64 worker volume's rclone."""
    now_ts = time.time()
    head_rclone = oci_tmp_dir / "conda-cli" / "bin" / "rclone"
    head_rclone.parent.mkdir(parents=True, exist_ok=True)
    head_rclone.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    os.chmod(head_rclone, 0o755)

    vol_mount_dir = oci_tmp_dir / "oci_volumes" / "w02_p4b"
    foreign_rclone = vol_mount_dir / "conda-cli" / "bin" / "rclone"
    foreign_rclone.parent.mkdir(parents=True, exist_ok=True)
    foreign_rclone.write_bytes(b"\x7fELF\x02\x01\x01\x00foreign-x86-64")
    os.chmod(foreign_rclone, 0o755)

    manifest_slice = _load_real_manifest_slice({"P2_HPC5_ILM1_SampleA_SRR13289963"})
    t1_item = manifest_slice["items"][0]
    real_cram, real_crai, real_ref_fa, real_m5 = _build_real_colo829_hg19_cram(oci_tmp_dir / "real_colo829_arch")
    for ref_cfg in manifest_slice["references"].values():
        ref_cfg["fasta_path"] = str(real_ref_fa)
        ref_cfg["expected_sq_md5_subset"] = {"chr1": real_m5}
    mf_path = oci_tmp_dir / "manifest_arch.json"
    mf_path.write_text(json.dumps(manifest_slice), encoding="utf-8")

    cram_p = vol_mount_dir / "prestage" / t1_item["dest"]
    crai_p = Path(f"{cram_p}.crai")
    cram_p.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(real_cram, cram_p)
    shutil.copy2(real_crai, crai_p)

    conf_p = _write_mock_rclone_conf(oci_tmp_dir, age_sec=30.0, now_epoch=now_ts)
    coord = CoordinatedUploadLedger(oci_tmp_dir / "logs" / "oci_upload_ledger_arch.jsonl")

    seen_archive_rclone_bins: list[str | None] = []
    seen_verify_cmds: list[list[str]] = []

    def _fake_archive(**kw):
        seen_archive_rclone_bins.append(kw.get("rclone_bin"))
        assert Path(kw["cache_dir"]) == vol_mount_dir.resolve()
        return {"ok": True, "archived": [{"id": t1_item["id"]}], "failed": [], "deferred_daily_cap": []}

    def _fake_lsjson(cmd, **kw):
        seen_verify_cmds.append(list(cmd))
        target = cmd[-1]
        src = crai_p if target.endswith(".crai") else cram_p
        raw = src.read_bytes()
        return subprocess.CompletedProcess(
            cmd,
            0,
            stdout=json.dumps([{"ID": f"id-{src.name}", "Size": len(raw), "Hashes": {"md5": _md5_bytes(raw)}}]),
            stderr="",
        )

    class _NoopOciRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=True)

        def run_json(self, args, **kw):
            return {"data": {}}

    monkeypatch.setattr("lib.oci_always_free_drain.archive_pod_items_to_drive", _fake_archive)
    monkeypatch.setattr("lib.oci_always_free_drain.sync_csra_refseq_cache_with_drive", lambda **kw: {"ok": True})

    rep = run_priority_drive_drain_cycle(
        pod_volume_map={"P2": "ocid1.volume.oc1.phx.volp4b"},
        manifest_path=mf_path,
        cache_dir=oci_tmp_dir,
        coordinated_ledger=coord,
        oci_runner=_NoopOciRunner(),
        rclone_config=conf_p,
        protected_volume_ocids=("ocid1.volume.oc1.phx.volp4b",),
        volume_mount_root=oci_tmp_dir / "oci_volumes",
        volume_attachments={
            "ocid1.volume.oc1.phx.volp4b": {
                "attachment_ocid": "ocid1.volumeattachment.oc1.phx.attp4b",
                "device": "/dev/oracleoci/oraclevdb",
                "worker_id": "w02_p4b",
            }
        },
        mount_volume_fn=lambda dev, mp, **kw: mp,
        unmount_volume_fn=lambda mp, **kw: None,
        now_epoch=now_ts,
        statvfs_fn=lambda _: _FakeStatVfs(80 * (1024**3)),
        subprocess_runner=_fake_lsjson,
    )
    assert rep.ok is True
    assert seen_archive_rclone_bins == [str(head_rclone)]
    assert seen_verify_cmds and all(cmd[0] == str(head_rclone) for cmd in seen_verify_cmds)
    assert all(str(foreign_rclone) not in (b or "") for b in seen_archive_rclone_bins)


def test_drain_gentle_rate_limit_flags_duration_headroom_and_no_128m_or_bwlimit_off(
    oci_tmp_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Regression guard: drain_a1 must stay at --bwlimit 15M, 64M chunks, tpslimit 2.0, transfers 1, and >=180m duration."""
    import lib.drive_archive as da
    from lib.modal_plane0_burst import cloud_unthrottled_qos_probe
    from lib.oci_always_free_drain import (
        RCLONE_CUTOFF_MODE_FLAG,
        RCLONE_DRAIN_BWLIMIT_FLAG,
        RCLONE_DRAIN_TPSLIMIT_BURST_FLAG,
        RCLONE_DRAIN_TPSLIMIT_FLAG,
        RCLONE_DRAIN_TRANSFERS_FLAG,
        RCLONE_DRIVE_CHUNK_SIZE_FLAG,
        _build_bounded_drain_env,
        build_drain_rclone_args,
    )

    assert RCLONE_DRAIN_BWLIMIT_FLAG == "15M"
    assert RCLONE_DRIVE_CHUNK_SIZE_FLAG == "64M"
    assert RCLONE_DRAIN_TPSLIMIT_FLAG == "2.0"
    assert RCLONE_DRAIN_TPSLIMIT_BURST_FLAG == 2
    assert RCLONE_DRAIN_TRANSFERS_FLAG == 1
    assert RCLONE_CUTOFF_MODE_FLAG == "soft"
    assert RCLONE_MAX_DURATION_FLAG == "180m"

    # Duration headroom: at 15 MB/s, a 68.2 GB CRAM takes ~76m and a 105 GiB CRAM takes ~125m;
    # RCLONE_MAX_DURATION_FLAG (180m = 10800s) must comfortably exceed both so neither is cut off.
    assert RCLONE_MAX_DURATION_FLAG.endswith("m")
    max_dur_sec = int(RCLONE_MAX_DURATION_FLAG[:-1]) * 60
    est_68gb_sec = 68_200_000_000 / 15_000_000
    est_105gib_sec = (105 * (1024**3)) / 15_000_000
    assert max_dur_sec > est_68gb_sec * 1.5
    assert max_dur_sec > est_105gib_sec * 1.2

    flags = build_drain_rclone_args()
    assert flags == [
        "--max-duration",
        "180m",
        "--cutoff-mode=soft",
        "--bwlimit",
        "15M",
        "--drive-chunk-size",
        "64M",
        "--drive-upload-cutoff",
        "64M",
        "--tpslimit",
        "2.0",
        "--tpslimit-burst",
        "2",
        "--transfers",
        "1",
    ]
    assert "off" not in flags
    assert "128M" not in flags

    with pytest.raises(ValueError, match="bwlimit"):
        build_drain_rclone_args(bwlimit="off")

    drain_env = _build_bounded_drain_env({})
    assert drain_env["RCLONE_BWLIMIT"] == "15M"
    assert drain_env["RCLONE_DRIVE_CHUNK_SIZE"] == "64M"
    assert drain_env["RCLONE_DRIVE_UPLOAD_CUTOFF"] == "64M"
    assert drain_env["RCLONE_TPSLIMIT"] == "2.0"
    assert drain_env["RCLONE_TPSLIMIT_BURST"] == "2"
    assert drain_env["RCLONE_TRANSFERS"] == "1"
    assert drain_env["RCLONE_MAX_DURATION"] == "180m"
    assert drain_env["RCLONE_CUTOFF_MODE"] == "soft"

    # End-to-end check: under VARDICTRUST_CLOUD_BURST=1 with a large (>= threshold) file,
    # archive_pod_items_to_drive with drain rclone_flags MUST preserve 64M chunks, 15M bwlimit,
    # tpslimit 2.0, tpslimit-burst 2, transfers 1, and per-invocation 0600 tmpfs rclone.conf.
    monkeypatch.setenv("VARDICTRUST_CLOUD_BURST", "1")
    monkeypatch.setattr(da, "LARGE_UPLOAD_THRESHOLD_BYTES", 1024)

    manifest_slice = _load_real_manifest_slice({"P2_HPC5_ILM1_SampleA_SRR13289963"})
    t1_item = manifest_slice["items"][0]
    mf_path = oci_tmp_dir / "manifest_gentle.json"
    mf_path.write_text(json.dumps(manifest_slice), encoding="utf-8")

    prestage_dir = oci_tmp_dir / "prestage"
    cram_p = prestage_dir / t1_item["dest"]
    crai_p = Path(f"{cram_p}.crai")
    cram_p.parent.mkdir(parents=True, exist_ok=True)
    cram_p.write_bytes(b"C" * 4096)
    crai_p.write_bytes(b"I" * 256)

    conf_p = _write_mock_rclone_conf(oci_tmp_dir, age_sec=10.0)
    captured: list[dict[str, object]] = []

    def _capture_rclone(args, **kw):
        inv_conf = Path(kw["rclone_config"])
        captured.append(
            {
                "args": list(args),
                "env": dict(kw.get("env") or {}),
                "inv_conf": inv_conf,
                "inv_conf_mode": inv_conf.stat().st_mode & 0o777,
            }
        )
        return da.RcloneRunResult(
            returncode=0,
            ok=True,
            stdout="",
            stderr="",
            cmd=tuple(args),
            rc_socket_path=oci_tmp_dir / "xdg_runtime" / "fake.sock",
            initial_budget=da.solve_study_network_qos(cloud_unthrottled_qos_probe()),
            final_budget=da.solve_study_network_qos(cloud_unthrottled_qos_probe()),
            bwlimit_updates=(),
            bytes_transferred=4096,
        )

    monkeypatch.setattr(da, "_list_remote_files_recursive", lambda *_a, **_kw: (True, {}))
    monkeypatch.setattr(da, "_remote_file_info", lambda *_a, **_kw: None)
    monkeypatch.setattr(da, "run_rclone_with_live_qos", _capture_rclone)

    arch_rep = da.archive_pod_items_to_drive(
        pod_id="P2",
        items=[t1_item],
        cache_dir=oci_tmp_dir,
        manifest_path=mf_path,
        rclone_config=conf_p,
        verify_remote=False,
        qos_probe_fn=cloud_unthrottled_qos_probe,
        ignore_blackout=True,
        env=drain_env,
        rclone_flags=flags,
    )
    assert arch_rep["ok"] is True
    assert len(captured) == 2

    cram_call = next(c for c in captured if str(cram_p) in c["args"])
    cram_args = cram_call["args"]
    cram_env = cram_call["env"]
    assert cram_args[0] == "copyto"
    assert "--bwlimit" in cram_args and cram_args[cram_args.index("--bwlimit") + 1] == "15M"
    assert "--drive-chunk-size" in cram_args and cram_args[cram_args.index("--drive-chunk-size") + 1] == "64M"
    assert "--drive-upload-cutoff" in cram_args and cram_args[cram_args.index("--drive-upload-cutoff") + 1] == "64M"
    assert "--tpslimit" in cram_args and cram_args[cram_args.index("--tpslimit") + 1] == "2.0"
    assert "--tpslimit-burst" in cram_args and cram_args[cram_args.index("--tpslimit-burst") + 1] == "2"
    assert "--transfers" in cram_args and cram_args[cram_args.index("--transfers") + 1] == "1"
    assert "--max-duration" in cram_args and cram_args[cram_args.index("--max-duration") + 1] == "180m"
    assert "--cutoff-mode=soft" in cram_args
    assert "128M" not in cram_args
    assert "off" not in cram_args
    assert cram_env["RCLONE_DRIVE_CHUNK_SIZE"] == "64M"
    assert cram_env["RCLONE_DRIVE_UPLOAD_CUTOFF"] == "64M"
    assert cram_env["RCLONE_BWLIMIT"] == "15M"
    assert cram_call["inv_conf"] != conf_p
    assert cram_call["inv_conf_mode"] == 0o600
    assert not cram_call["inv_conf"].exists(), "Per-invocation 0600 tmpfs copy must be unlinked in finally"


def test_drain_daemon_preserves_last_error_across_running_clears_on_completed_and_logs_redacted_events(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Regression guard for Cycle-1 RcloneOAuthHoldError abort visibility:
    - `last_error_reason`, `last_error_state`, `last_error_timestamp` persist across subsequent
      `state="RUNNING"` status writes in `oci_drain_status.json` and clear only on `COMPLETED`.
    - Every OAuth/RcloneOAuthHoldError, peer-ledger pause, daily-quota pause, and transient error
      appends one redacted JSONL line to `<cache_dir>/logs/oci_drain_events.jsonl` (0600) AND emits
      one redacted single-line stderr message for systemd journald capture.
    """
    from lib.drive_archive import RcloneOAuthHoldError
    from lib.oci_always_free_drain import DrainCycleReport, run_resilient_drain_daemon

    conf_p = _write_mock_rclone_conf(oci_tmp_dir, age_sec=10.0)
    mf_path = oci_tmp_dir / "manifest_events.json"
    mf_path.write_text(json.dumps({"schema_version": 2, "references": {}, "items": []}), encoding="utf-8")
    coord = CoordinatedUploadLedger(oci_tmp_dir / "logs" / "oci_upload_ledger_events.jsonl")
    status_path = oci_tmp_dir / "prestage" / "oci_drain_status.json"
    events_path = oci_tmp_dir / "logs" / "oci_drain_events.jsonl"

    clock = {"t": 1700000000.0}

    def _tick_now() -> float:
        clock["t"] += 10.0
        return clock["t"]

    running_snapshots: dict[int, dict[str, object]] = {}
    cycle_calls = {"n": 0}
    dummy_access = "ya29." + "a" * 16
    dummy_refresh = "1//0" + "b" * 16
    dummy_client_secret = "cs_" + "c" * 14
    dummy_bearer = "bt_" + "d" * 16
    dummy_transient = "tr_" + "e" * 14
    raw_secrets = (
        dummy_access,
        dummy_refresh,
        dummy_client_secret,
        dummy_bearer,
        dummy_transient,
    )

    def _fake_cycle(**kw) -> DrainCycleReport:
        cycle_calls["n"] += 1
        n = cycle_calls["n"]
        running_snapshots[n] = json.loads(status_path.read_text(encoding="utf-8"))
        if n == 1:
            raise RcloneOAuthHoldError(
                "rclone copyto aborted at 14.5m on C01-D2_HG005_AVITI_78x.cram\n"
                f'stderr: {{"access_token": "{dummy_access}", "refresh_token": "{dummy_refresh}"}} '
                f"client_secret={dummy_client_secret} Authorization: Bearer {dummy_bearer}"
            )
        if n == 2:
            raise RuntimeError(
                "Fail-closed: declared active peer upload ledger is stale (7500.0s > 7200.0s): "
                "/mnt/media_backups/peer.jsonl"
            )
        if n == 3:
            return DrainCycleReport(
                purged_partials=(),
                refseq_result={"ok": True},
                pod_results={
                    "P4b": {
                        "tier1": {
                            "ok": True,
                            "quota_cooldown_triggered": True,
                            "deferred_daily_cap": [
                                {"id": "C01-D2_HG005_AVITI_78x.cram", "reason": "drive_api_user_rate_limit_exceeded"}
                            ],
                        }
                    }
                },
                verified_pods=(),
                unverified_pods={"P4b": ["P4b/tier1: deferred by 24h upload cap"]},
                deleted_volume_ocids=(),
                skipped_protected_volumes=(),
                remaining_oci_daily_bytes=0,
                root_free_bytes=80 * (1024**3),
                token_age_sec=15.0,
                rclone_transfer_flags=(),
                dry_run=False,
                ok=False,
            )
        if n == 4:
            raise OSError(f"temporary socket reset access_token={dummy_transient}")
        return DrainCycleReport(
            purged_partials=(),
            refseq_result={"ok": True},
            pod_results={"P4b": {"tier1": {"ok": True}}},
            verified_pods=("P4b",),
            unverified_pods={},
            deleted_volume_ocids=("ocid1.vol.p4b",),
            skipped_protected_volumes=(),
            remaining_oci_daily_bytes=500 * (1024**3),
            root_free_bytes=80 * (1024**3),
            token_age_sec=15.0,
            rclone_transfer_flags=(),
            dry_run=False,
            ok=True,
        )

    monkeypatch.setattr("lib.oci_always_free_drain.run_priority_drive_drain_cycle", _fake_cycle)

    rep = run_resilient_drain_daemon(
        pod_volume_map={"P4b": "ocid1.vol.p4b"},
        manifest_path=mf_path,
        cache_dir=oci_tmp_dir,
        coordinated_ledger=coord,
        oci_runner=OciCliRunner(dry_run=True),
        rclone_config=conf_p,
        oauth_poll_sec=60.0,
        quota_cooldown_sec=1800.0,
        transient_backoff_sec=60.0,
        max_cycles=10,
        sleep_fn=lambda _: None,
        now_fn=_tick_now,
    )

    assert rep.ok is True
    assert rep.state == "COMPLETED"
    assert rep.cycles_run == 5
    assert rep.oauth_waits == 2
    assert rep.quota_cooldowns == 1
    assert rep.transient_retries == 1
    assert rep.events_log_path == str(events_path)
    assert rep.last_error_reason is None
    assert rep.last_error_state is None
    assert rep.last_error_timestamp is None

    # Cycle 1 RUNNING had no prior error
    assert running_snapshots[1]["state"] == "RUNNING"
    assert "last_error_reason" not in running_snapshots[1]

    # Cycle 2 RUNNING MUST preserve Cycle 1's redacted RcloneOAuthHoldError abort string
    snap2 = running_snapshots[2]
    assert snap2["state"] == "RUNNING"
    assert snap2["cycle"] == 2
    assert snap2["oauth_waits"] == 1
    assert snap2["last_error_state"] == "PAUSED_OAUTH_WAIT"
    assert isinstance(snap2["last_error_timestamp"], float)
    assert "C01-D2_HG005_AVITI_78x.cram" in str(snap2["last_error_reason"])
    assert "<REDACTED>" in str(snap2["last_error_reason"])
    for sec in raw_secrets:
        assert sec not in str(snap2["last_error_reason"])

    # Cycle 3 RUNNING preserves Cycle 2's peer-ledger pause
    snap3 = running_snapshots[3]
    assert snap3["state"] == "RUNNING"
    assert snap3["last_error_state"] == "PAUSED_OAUTH_WAIT"
    assert "peer upload ledger is stale" in str(snap3["last_error_reason"])
    assert snap3["last_error_timestamp"] > snap2["last_error_timestamp"]

    # Cycle 4 RUNNING preserves Cycle 3's daily-quota pause
    snap4 = running_snapshots[4]
    assert snap4["state"] == "RUNNING"
    assert snap4["last_error_state"] == "PAUSED_DAILY_QUOTA"
    assert "remaining_oci_daily_bytes=0" in str(snap4["last_error_reason"])
    assert "drive_api_user_rate_limit_exceeded" in str(snap4["last_error_reason"])
    assert snap4["last_error_timestamp"] > snap3["last_error_timestamp"]

    # Cycle 5 RUNNING preserves Cycle 4's redacted transient error
    snap5 = running_snapshots[5]
    assert snap5["state"] == "RUNNING"
    assert snap5["last_error_state"] == "TRANSIENT_BACKOFF"
    assert "temporary socket reset" in str(snap5["last_error_reason"])
    assert "<REDACTED>" in str(snap5["last_error_reason"])
    assert dummy_transient not in str(snap5["last_error_reason"])
    assert snap5["last_error_timestamp"] > snap4["last_error_timestamp"]

    # Final COMPLETED status clears last_error_*
    final_status = json.loads(status_path.read_text(encoding="utf-8"))
    assert final_status["state"] == "COMPLETED"
    assert "last_error_reason" not in final_status
    assert "last_error_state" not in final_status
    assert "last_error_timestamp" not in final_status

    # Verify <cache_dir>/logs/oci_drain_events.jsonl records all 4 redacted events (mode 0600)
    assert events_path.is_file()
    assert (events_path.stat().st_mode & 0o777) == 0o600
    raw_events_text = events_path.read_text(encoding="utf-8")
    for sec in raw_secrets:
        assert sec not in raw_events_text
    event_rows = [json.loads(ln) for ln in raw_events_text.splitlines() if ln.strip()]
    assert len(event_rows) == 4
    assert [r["event"] for r in event_rows] == [
        "oauth_pause",
        "peer_ledger_pause",
        "daily_quota_pause",
        "transient_error",
    ]
    assert [r["state"] for r in event_rows] == [
        "PAUSED_OAUTH_WAIT",
        "PAUSED_OAUTH_WAIT",
        "PAUSED_DAILY_QUOTA",
        "TRANSIENT_BACKOFF",
    ]
    assert event_rows[0]["error_type"] == "RcloneOAuthHoldError"
    assert "C01-D2_HG005_AVITI_78x.cram" in event_rows[0]["reason"]
    assert "<REDACTED>" in event_rows[0]["reason"]
    assert event_rows[0]["timestamp"] == snap2["last_error_timestamp"]
    assert event_rows[1]["error_type"] == "RuntimeError"
    assert event_rows[2]["remaining_oci_daily_bytes"] == 0
    assert event_rows[3]["error_type"] == "OSError"
    assert "<REDACTED>" in event_rows[3]["reason"]

    # Verify stderr emitted exactly 1 redacted single-line diagnostic per pause/error (for systemd journald)
    captured_err = capsys.readouterr().err
    for sec in raw_secrets:
        assert sec not in captured_err
    err_lines = [ln for ln in captured_err.splitlines() if ln.strip()]
    assert len(err_lines) == 4
    assert all(ln.startswith("[oci-drain] ") for ln in err_lines)
    assert "event=oauth_pause" in err_lines[0] and "C01-D2_HG005_AVITI_78x.cram" in err_lines[0]
    assert "event=peer_ledger_pause" in err_lines[1]
    assert "event=daily_quota_pause" in err_lines[2]
    assert "event=transient_error" in err_lines[3] and "<REDACTED>" in err_lines[3]


def test_drain_daemon_fatal_errors_unverified_backoff_and_restart_preserve_last_error(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Verify fatal errors (max_transient_errors and unexpected exceptions), unverified backoff, and restart seeding."""
    from lib.oci_always_free_drain import DrainCycleReport, run_resilient_drain_daemon

    conf_p = _write_mock_rclone_conf(oci_tmp_dir, age_sec=10.0)
    mf_path = oci_tmp_dir / "manifest_fatal.json"
    mf_path.write_text(json.dumps({"schema_version": 2, "references": {}, "items": []}), encoding="utf-8")
    coord = CoordinatedUploadLedger(oci_tmp_dir / "logs" / "oci_upload_ledger_fatal.jsonl")
    status_path = oci_tmp_dir / "prestage" / "oci_drain_status.json"
    events_path = oci_tmp_dir / "logs" / "oci_drain_events.jsonl"

    clock = {"t": 1700001000.0}

    def _tick_now() -> float:
        clock["t"] += 5.0
        return clock["t"]

    dummy_unverified = "uv_" + "f" * 14
    dummy_fatal = "ft_" + "g" * 14
    dummy_valerr = "ve_" + "h" * 14

    # 1. Partial unverified pod without quota cliff -> transient_error, then 2 consecutive RuntimeErrors -> FAILED
    step = {"n": 0}

    def _cycle_unverified_then_fatal(**kw) -> DrainCycleReport:
        step["n"] += 1
        if step["n"] == 1:
            return DrainCycleReport(
                purged_partials=(),
                refseq_result={"ok": True},
                pod_results={"P2": {"tier1": {"ok": False, "failed": ["md5 mismatch"]}}},
                verified_pods=(),
                unverified_pods={"P2": [f"P2_item: remote MD5 mismatch client_secret={dummy_unverified}"]},
                deleted_volume_ocids=(),
                skipped_protected_volumes=(),
                remaining_oci_daily_bytes=500 * (1024**3),
                root_free_bytes=80 * (1024**3),
                token_age_sec=10.0,
                rclone_transfer_flags=(),
                dry_run=False,
                ok=False,
            )
        raise RuntimeError(f"boom #{step['n']} refresh_token={dummy_fatal}")

    monkeypatch.setattr("lib.oci_always_free_drain.run_priority_drive_drain_cycle", _cycle_unverified_then_fatal)

    rep_fail = run_resilient_drain_daemon(
        pod_volume_map={"P2": "ocid1.vol.p2"},
        manifest_path=mf_path,
        cache_dir=oci_tmp_dir,
        coordinated_ledger=coord,
        oci_runner=OciCliRunner(dry_run=True),
        rclone_config=conf_p,
        max_transient_errors=2,
        max_cycles=10,
        sleep_fn=lambda _: None,
        now_fn=_tick_now,
    )
    assert rep_fail.ok is False
    assert rep_fail.state == "FAILED"
    assert rep_fail.last_error_state == "FAILED"
    assert rep_fail.last_error_reason is not None
    assert "boom #3" in rep_fail.last_error_reason
    assert dummy_fatal not in rep_fail.last_error_reason

    fail_status = json.loads(status_path.read_text(encoding="utf-8"))
    assert fail_status["state"] == "FAILED"
    assert fail_status["last_error_state"] == "FAILED"
    assert fail_status["last_error_reason"] == rep_fail.last_error_reason
    assert fail_status["last_error_timestamp"] == rep_fail.last_error_timestamp

    ev_rows = [json.loads(ln) for ln in events_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert [r["event"] for r in ev_rows] == ["transient_error", "transient_error", "fatal_error"]
    assert dummy_unverified not in events_path.read_text(encoding="utf-8")
    assert dummy_fatal not in events_path.read_text(encoding="utf-8")
    err_out = capsys.readouterr().err
    assert dummy_unverified not in err_out and dummy_fatal not in err_out
    assert len([ln for ln in err_out.splitlines() if ln.strip()]) == 3

    # 2. Restart daemon on same cache_dir -> Cycle 1 RUNNING preserves prior FAILED last_error_* until COMPLETED;
    #    unexpected ValueError logs fatal_error + status and re-raises.
    restarted_running: list[dict[str, object]] = []

    def _cycle_unexpected_fatal(**kw) -> DrainCycleReport:
        restarted_running.append(json.loads(status_path.read_text(encoding="utf-8")))
        raise ValueError(f'corrupt payload {{"client_secret": "{dummy_valerr}"}}')

    monkeypatch.setattr("lib.oci_always_free_drain.run_priority_drive_drain_cycle", _cycle_unexpected_fatal)

    with pytest.raises(ValueError, match="corrupt payload"):
        run_resilient_drain_daemon(
            pod_volume_map={"P2": "ocid1.vol.p2"},
            manifest_path=mf_path,
            cache_dir=oci_tmp_dir,
            coordinated_ledger=coord,
            oci_runner=OciCliRunner(dry_run=True),
            rclone_config=conf_p,
            max_cycles=2,
            sleep_fn=lambda _: None,
            now_fn=_tick_now,
        )

    assert len(restarted_running) == 1
    assert restarted_running[0]["state"] == "RUNNING"
    assert restarted_running[0]["last_error_state"] == "FAILED"
    assert restarted_running[0]["last_error_reason"] == rep_fail.last_error_reason

    post_valerr_status = json.loads(status_path.read_text(encoding="utf-8"))
    assert post_valerr_status["state"] == "FAILED"
    assert post_valerr_status["last_error_state"] == "FAILED"
    assert "corrupt payload" in post_valerr_status["last_error_reason"]
    assert dummy_valerr not in post_valerr_status["last_error_reason"]

    ev_rows_all = [json.loads(ln) for ln in events_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(ev_rows_all) == 4
    assert ev_rows_all[-1]["event"] == "fatal_error"
    assert ev_rows_all[-1]["error_type"] == "ValueError"
    assert dummy_valerr not in ev_rows_all[-1]["reason"]
    valerr_stderr = capsys.readouterr().err
    assert "event=fatal_error" in valerr_stderr
    assert "error_type=ValueError" in valerr_stderr
    assert dummy_valerr not in valerr_stderr




