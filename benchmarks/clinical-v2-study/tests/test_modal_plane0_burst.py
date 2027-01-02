#!/usr/bin/env python3
"""
Red-Green TDD suite for lib/modal_plane0_burst.py.

Real-data provenance:
- Loads verbatim manifest entries from benchmarks/clinical-v2-study/config/plane0_pods_manifest.json:
  P1_C06D1_QGN1_SampleC_SRR13224712 (SRA_FGUMI_SIMPLEX_CRAM),
  P1_C13D4_ILM2_SampleDf_ST23_SRR13385616 (SRA_FGUMI_DUPLEX_CRAM),
  P1_C18D2_AGL1_SampleB_ST03_SRR18185258 (SRA_TECH_FGUMI_SIMPLEX_CRAM),
  P1_C04D3_ROC1_SampleB_ST18_SRR13386657 (SRA_SAMDUMP_RX_CRAM),
  P1_C13D4_TSO500_SRR19345719 (SRA_STREAM_BWA_CRAM),
  P1_C02D1_DRR792289 (SRA_STREAM_BWA_CRAM, GRCh38_GIABv3),
  P1_C10D4_Kinnex_Hs578T_SRR40571718 (SRA_MINIMAP2_SPLICE_CRAM, paired=False),
  P1_C10D3_HS746T_RNA_SRR8615322 (SRA_HISAT2_CRAM),
  P1_C02D4_HG003_Oslo_GRCh38_cram (BAM_REHEADER_COLLATE_BWA_CRAM, GRCh38_GIABv3),
  P1_C14D1_FFX_IL_N6h (PER_CONTIG_HTTPS_CRAM - excluded),
  P2_HPC5_ILM1_SampleA_SRR13289963 (SRA_STREAM_BWA_CRAM),
  P6_C03D3_COLO829R_ERR2752449 / P6_C08D2_COLO829_75pct_ERR4093259 / P6_C03D3_COLO829T_ERR2752450.
- Verifies pinned SHA-256 digests directly against harness/assets.tsv:2-4.
- Uses real rclone v1.76.0 against local alias remote and real VarDictJava 172T_S8 CRAM 3.1
  reheadered onto git-tracked VarDictJava/testdata/fastas/hs38DH.fa contig 1.
- Runs cleanly under $STUDY_CACHE_DIR/venv/bin/pytest WITHOUT `modal` installed.
"""

from __future__ import annotations

import base64
import hashlib
import json
import os
import pathlib
import shutil
import stat
import subprocess
import tarfile
import uuid

import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"
ASSETS_TSV_PATH = REPO_ROOT / "harness" / "assets.tsv"
RCLONE_BIN = STUDY_CACHE_DIR / "conda-cli" / "bin" / "rclone"
SAMTOOLS_BIN = STUDY_CACHE_DIR / "conda-cli" / "bin" / "samtools"
VARDICTJAVA_172T_BAM = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
    / "172T_S8.final.chr1_sliced_SOOBE.bam"
)
VARDICTJAVA_HS38DH_FA = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hs38DH.fa"

from lib._conveyor import (  # noqa: E402
    StudySandboxEnv,
    solve_study_network_qos,
)
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    RollingUploadLedger,
)
from lib.modal_plane0_burst import (  # noqa: E402
    LOCAL_DRIVE_SYNC_RESERVE_BYTES,
    MAX_MODAL_BUDGET_USD,
    MAX_MODAL_EGRESS_BYTES,
    MODAL_CPU_ELIGIBLE_RECIPES,
    MODAL_PROFILES,
    MODAL_REFS_MOUNT,
    MODAL_VOL_NAME,
    REF_PROVENANCE,
    SPAWN_CUTOFF_BUDGET_USD,
    ModalSpendLedger,
    _resolve_downloaded_d1vd1_fasta,
    _run_spawn_batches,
    _stage_active_fastas_to_local_ssd,
    _validate_modal_refs_mount,
    build_parser,
    cloud_unthrottled_qos_probe,
    compute_metered_run_cost_usd,
    compute_profile_ceiling_hourly_usd,
    group_p2_batches,
    plan_budget_bounded_waves,
    prepare_container_rclone_config,
    profile_for_item,
    pull_p1_under_compute_lock,
    read_cgroup_usage,
    redact_secret_text,
    rewrite_references_for_modal_volume,
    secure_zero_and_unlink,
    select_modal_burst_candidates,
    upload_cram_bundle_to_drive_verified,
)


@pytest.fixture()
def modal_env() -> dict[str, pathlib.Path]:
    base = STUDY_CACHE_DIR / "tmp" / "pytest_auto" / f"modal_{os.getpid()}_{uuid.uuid4().hex[:8]}"
    cache_dir = base / "cache"
    prestage_dir = cache_dir / "prestage"
    remote_backing = base / "remote_drive"
    rclone_conf = cache_dir / "xdg_config" / "rclone" / "rclone.conf"
    for d in (prestage_dir / "a1_cram", prestage_dir / "logs", remote_backing, rclone_conf.parent):
        d.mkdir(parents=True, exist_ok=True)
    os.chmod(rclone_conf.parent, 0o700)
    rclone_conf.write_text(
        f"[{DEFAULT_RCLONE_REMOTE}]\ntype = alias\nremote = {remote_backing}\n",
        encoding="utf-8",
    )
    os.chmod(rclone_conf, 0o600)
    try:
        yield {
            "root": base,
            "cache_dir": cache_dir,
            "prestage_dir": prestage_dir,
            "remote_backing": remote_backing,
            "rclone_conf": rclone_conf,
        }
    finally:
        shutil.rmtree(base, ignore_errors=True)


def _prepare_real_172t_cram(out_dir: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path, pathlib.Path, str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    ref_fa = out_dir / "hs38DH_chr1.fa"
    with open(ref_fa, "wb") as fh:
        subprocess.check_call([str(SAMTOOLS_BIN), "faidx", str(VARDICTJAVA_HS38DH_FA), "1"], stdout=fh)
    subprocess.check_call([str(SAMTOOLS_BIN), "faidx", str(ref_fa)])
    dict_txt = subprocess.check_output([str(SAMTOOLS_BIN), "dict", str(ref_fa)], text=True)
    m5 = ""
    clen = 0
    hdr: list[str] = []
    for ln in dict_txt.splitlines():
        if ln.startswith("@HD"):
            hdr.append("@HD\tVN:1.6\tSO:coordinate")
        elif ln.startswith("@SQ"):
            hdr.append(ln)
            kv = dict(tok.split(":", 1) for tok in ln.split("\t")[1:] if ":" in tok)
            if kv.get("SN") == "1":
                m5 = kv["M5"].lower()
                clen = int(kv["LN"])
    hdr.append("@RG\tID:172T_S8\tSM:172T_S8\tPL:ILLUMINA")
    reads = [
        ln
        for ln in subprocess.check_output([str(SAMTOOLS_BIN), "view", str(VARDICTJAVA_172T_BAM)], text=True).splitlines()
        if ln.split("\t")[2] == "1"
        and int(ln.split("\t")[3]) + len(ln.split("\t")[9]) <= clen
        and ln.split("\t")[6] in ("=", "*", "1")
        and int(ln.split("\t")[7]) <= clen
    ]
    sam_tmp = out_dir / "in.sam"
    sam_tmp.write_text("\n".join(hdr + reads) + "\n", encoding="utf-8")
    cram_p = out_dir / "172T_S8.cram"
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
            str(cram_p),
            str(sam_tmp),
        ]
    )
    sam_tmp.unlink()
    return cram_p, pathlib.Path(f"{cram_p}.crai"), ref_fa, m5


def test_pricing_profiles_and_reference_provenance_match_assets_tsv() -> None:
    assert MAX_MODAL_BUDGET_USD == pytest.approx(28.50)
    assert SPAWN_CUTOFF_BUDGET_USD == pytest.approx(26.50)
    assert MAX_MODAL_EGRESS_BYTES == 850 * (1024**3)
    assert MODAL_VOL_NAME == "vardictrust-plane0-refs"
    assert MODAL_REFS_MOUNT == "/mnt/media_backups/modal_refs"

    # Hard-capped elastic (request, limit) tuples — never scalar uncapped!
    umi = MODAL_PROFILES["umi_heavy"]
    assert (umi.cpu_request, umi.cpu_limit) == (2.0, 16.0)
    assert (umi.mem_request_mib, umi.mem_limit_mib) == (6144, 24576)
    assert umi.timeout_sec == 14400
    assert umi.threads == 16

    bwa = MODAL_PROFILES["bwa_standard"]
    assert (bwa.cpu_request, bwa.cpu_limit) == (2.0, 12.0)
    assert (bwa.mem_request_mib, bwa.mem_limit_mib) == (4096, 16384)
    assert bwa.scaledown_window == 15
    assert bwa.timeout_sec == 14400
    assert bwa.threads == 12

    wgs = MODAL_PROFILES["wgs_heavy"]
    assert (wgs.cpu_request, wgs.cpu_limit) == (2.0, 16.0)
    assert (wgs.mem_request_mib, wgs.mem_limit_mib) == (8192, 24576)
    assert wgs.timeout_sec == 18000
    assert wgs.threads == 16

    # Elastic billing math: 1h on umi_heavy with 1.0 core actual & 4 GiB peak -> billed at (2.0 core, 6 GiB)
    metered, ceiling = compute_metered_run_cost_usd(
        3600.0,
        umi,
        cpu_usage_usec=3600 * 1_000_000,
        memory_peak_bytes=4 * (1024**3),
    )
    assert metered == pytest.approx(2.0 * 0.04716 + 6.0 * 0.007992, rel=1e-5)
    assert ceiling == pytest.approx(compute_profile_ceiling_hourly_usd(umi), rel=1e-5)
    assert metered < ceiling * 0.20

    # Verify REF_PROVENANCE SHA-256 digests match harness/assets.tsv verbatim
    assets_by_name: dict[str, tuple[str, str]] = {}
    for ln in ASSETS_TSV_PATH.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        cols = ln.split("\t")
        if len(cols) >= 5:
            assets_by_name[cols[1]] = (cols[2], cols[4])

    d1 = REF_PROVENANCE["GRCh38.d1.vd1"]
    assert d1["fasta_archive_url"] == assets_by_name["GRCh38.d1.vd1.fa"][0]
    assert d1["fasta_archive_sha256"] == assets_by_name["GRCh38.d1.vd1.fa"][1]
    assert d1["bwa_archive_url"] == assets_by_name["GRCh38.d1.vd1_BWA.tar.gz"][0]
    assert d1["bwa_archive_sha256"] == assets_by_name["GRCh38.d1.vd1_BWA.tar.gz"][1]

    giab = REF_PROVENANCE["GRCh38_GIABv3"]
    assert assets_by_name["GRCh38_GIABv3.fasta.gz"][0] in giab["fasta_gz_urls"]
    assert giab["fasta_gz_sha256"] == assets_by_name["GRCh38_GIABv3.fasta.gz"][1]


def test_rewrite_references_and_cloud_qos_and_secret_scrubbing(
    modal_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    rewritten = rewrite_references_for_modal_volume(manifest["references"])

    # GRCh38.d1.vd1 bwa_prefix originally pointed outside prestage/ to scratch/g4/ref/d1vd1/...
    assert rewritten["GRCh38.d1.vd1"]["fasta_path"] == "/mnt/media_backups/modal_refs/GRCh38.d1.vd1/GRCh38.d1.vd1.fa"
    assert rewritten["GRCh38.d1.vd1"]["bwa_prefix"] == "/mnt/media_backups/modal_refs/GRCh38.d1.vd1/GRCh38.d1.vd1.fa"
    assert rewritten["GRCh38.d1.vd1"]["hisat2_prefix"] == "/mnt/media_backups/modal_refs/hisat2/grch38_snp_tran/genome_snp_tran"
    assert rewritten["GRCh38_GIABv3"]["fasta_path"] == "/mnt/media_backups/modal_refs/GRCh38_GIABv3/GRCh38_GIABv3.fasta"
    assert rewritten["GRCh38_GIABv3"]["bwa_prefix"] == "/mnt/media_backups/modal_refs/GRCh38_GIABv3/GRCh38_GIABv3.fasta"
    assert rewritten["GRCh38.d1.vd1"]["expected_sq_md5_subset"]["chr1"] == "6aef897c3d6ff0c78aff06ac189178dd"

    # Cloud QoS yields 500 MB/s + off bwlimit ONLY when VARDICTRUST_CLOUD_BURST=1
    snap = cloud_unthrottled_qos_probe()
    assert snap.minimal_mode_active is True
    assert snap.in_maintenance_blackout is False
    monkeypatch.delenv("VARDICTRUST_CLOUD_BURST", raising=False)
    assert solve_study_network_qos(snap).download_mb_s == 50
    monkeypatch.setenv("VARDICTRUST_CLOUD_BURST", "1")
    cloud_budget = solve_study_network_qos(snap)
    assert cloud_budget.download_mb_s == 500
    assert cloud_budget.rclone_bwlimit == "off"
    assert cloud_budget.max_connections == 8

    # Secret materialization (0600), zero-overwrite & redaction
    fake_conf = '[vardictrust_gdrive]\ntype = drive\nclient_secret = SUPER_SECRET_XYZ\ntoken = {"access_token":"TOK_A","refresh_token":"REF_B"}\n'
    b64_payload = base64.b64encode(fake_conf.encode("utf-8")).decode("ascii")
    conf_p = prepare_container_rclone_config(modal_env["cache_dir"], b64_payload)
    assert stat.S_IMODE(conf_p.stat().st_mode) == 0o600
    assert conf_p.read_text(encoding="utf-8") == fake_conf

    redacted = redact_secret_text(
        'rclone error: client_secret=SUPER_SECRET_XYZ "access_token":"TOK_A" "refresh_token":"REF_B"',
        secret_values=("SUPER_SECRET_XYZ", "TOK_A", "REF_B"),
    )
    assert "SUPER_SECRET_XYZ" not in redacted
    assert "TOK_A" not in redacted
    assert "REF_B" not in redacted

    secure_zero_and_unlink(conf_p)
    assert not conf_p.exists()


def test_select_candidates_filters_recipes_excludes_live_status_and_orders_correctly(
    modal_env: dict[str, pathlib.Path],
) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    by_id = {it["id"]: it for it in manifest["items"]}
    prestage_dir = modal_env["prestage_dir"]
    cache_dir = modal_env["cache_dir"]

    # Build realistic slice spanning P1 (UMI, ROC1, BWA, Kinnex paired=False, HISAT2, Reheader, excluded PER_CONTIG/DIRECT), P2, P6
    subset_ids = [
        "P1_C04D3_ROC1_SampleB_ST16_SRR13386722",  # current_item on host!
        "P1_C13D4_TSO500_SRR19345719",             # small P1 BWA (in local forward buffer when not disjoint)
        "P1_C18D2_AGL1_SampleB_ST03_SRR18185258",  # P1 fgumi tech
        "P1_C06D1_QGN1_SampleC_SRR13224712",       # P1 fgumi simplex
        "P1_C13D4_ILM2_SampleDf_ST23_SRR13385616", # P1 fgumi duplex (45 GiB tmp)
        "P1_C04D3_ROC1_SampleB_ST18_SRR13386657",  # P1 samdump RX -> bwa_standard!
        "P1_C10D4_Kinnex_Hs578T_SRR40571718",      # P1 Kinnex paired=False
        "P1_C10D3_HS746T_RNA_SRR8615322",          # P1 HISAT2
        "P1_C02D4_HG003_Oslo_GRCh38_cram",         # P1 Reheader
        "P1_C14D1_FFX_IL_N6h",                     # PER_CONTIG_HTTPS_CRAM -> MUST EXCLUDE
        "P1_C14D1_FFX_IL_N2h",                     # DIRECT_CRAM -> MUST EXCLUDE
        "P2_HPC5_ILM1_SampleA_SRR13289963",        # P2 BWA
        "P2_HPC5_ILM1_SampleB_ST23_SRR13289957",   # P2 BWA
        "P6_C03D3_COLO829R_ERR2752449",            # P6a COLO829 WGS (26.2 GiB)
        "P6_C08D2_COLO829_75pct_ERR4093259",       # P6b COLO829 WGS (66.5 GiB)
    ]
    sub_manifest = {"references": manifest["references"], "items": [by_id[i] for i in subset_ids]}
    sub_mp = modal_env["root"] / "sub_manifest.json"
    sub_mp.write_text(json.dumps(sub_manifest), encoding="utf-8")

    # Simulate live plane0_status.json on P1_C04D3_ROC1_SampleB_ST16_SRR13386722
    (prestage_dir / "plane0_status.json").write_text(
        json.dumps({"state": "RUNNING", "current_item": "P1_C04D3_ROC1_SampleB_ST16_SRR13386722"}),
        encoding="utf-8",
    )

    # Simulate P1_C18D2_AGL1_SampleB_ST03_SRR18185258 already archived remotely on Drive
    agl_dest = by_id["P1_C18D2_AGL1_SampleB_ST03_SRR18185258"]["dest"]
    remote_map = {
        agl_dest: {"Size": 1000},
        f"{agl_dest}.crai": {"Size": 100},
    }

    ledger = RollingUploadLedger(cache_dir / "drive_upload_ledger.jsonl")
    cands = select_modal_burst_candidates(
        manifest_path=sub_mp,
        cache_dir=cache_dir,
        pods=("P1", "P2", "P6a", "P6b"),
        remote_preindex_map=remote_map,
        upload_ledger=ledger,
        local_daemon_disjoint=True,
    )
    cand_ids = [c["id"] for c in cands]

    # Excluded: current_item, remote-archived AGL1, PER_CONTIG, DIRECT_CRAM
    assert "P1_C04D3_ROC1_SampleB_ST16_SRR13386722" not in cand_ids
    assert "P1_C18D2_AGL1_SampleB_ST03_SRR18185258" not in cand_ids
    assert "P1_C14D1_FFX_IL_N6h" not in cand_ids
    assert "P1_C14D1_FFX_IL_N2h" not in cand_ids

    # ROC1 SRA_SAMDUMP_RX_CRAM routes to bwa_standard (not umi_heavy)
    assert profile_for_item(by_id["P1_C04D3_ROC1_SampleB_ST18_SRR13386657"]) == "bwa_standard"
    assert profile_for_item(by_id["P1_C13D4_ILM2_SampleDf_ST23_SRR13385616"]) == "umi_heavy"
    assert profile_for_item(by_id["P6_C08D2_COLO829_75pct_ERR4093259"]) == "wgs_heavy"

    # Ordering: P1 umi_heavy largest-first, then P1 bwa_standard largest-first, then P2, then P6 smallest-first
    assert cand_ids[0] == "P1_C13D4_ILM2_SampleDf_ST23_SRR13385616"
    assert cand_ids[1] == "P1_C06D1_QGN1_SampleC_SRR13224712"
    assert cand_ids[-2] == "P6_C03D3_COLO829R_ERR2752449"
    assert cand_ids[-1] == "P6_C08D2_COLO829_75pct_ERR4093259"

    # With local_daemon_disjoint=False and 6h buffer, smallest P1 items are also held back
    cands_buf = select_modal_burst_candidates(
        manifest_path=sub_mp,
        cache_dir=cache_dir,
        pods=("P1",),
        remote_preindex_map=remote_map,
        upload_ledger=ledger,
        local_daemon_disjoint=False,
        local_forward_buffer_sec=21600.0,
    )
    buf_ids = {c["id"] for c in cands_buf}
    assert "P1_C13D4_TSO500_SRR19345719" not in buf_ids


def test_p2_batching_budget_trimming_and_spend_ledger_cutoff(
    modal_env: dict[str, pathlib.Path],
) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    p2_sra = [it for it in manifest["items"] if it["pod_id"] == "P2" and it["transform_recipe"] == "SRA_STREAM_BWA_CRAM"]
    assert len(p2_sra) == 86

    batches = group_p2_batches(p2_sra, max_items_per_batch=5, small_item_threshold_bytes=int(3.5 * (1024**3)))
    assert len(batches) <= 30
    assert sum(len(b) for b in batches) == 86
    for b in batches:
        assert 1 <= len(b) <= 5

    # Budget planner trims Wave 3/4 cleanly when calibrated $/GiB rises
    p1_sra = [
        it
        for it in manifest["items"]
        if it["pod_id"] == "P1" and it["transform_recipe"] in MODAL_CPU_ELIGIBLE_RECIPES
    ][:10]
    wave_plan = plan_budget_bounded_waves(
        p1_sra + p2_sra,
        max_budget_usd=10.00,
        spent_usd=4.00,
        observed_usd_per_gib_by_profile={"umi_heavy": 0.45, "bwa_standard": 0.12, "wgs_heavy": 0.10},
    )
    assert wave_plan.projected_total_usd <= 10.00
    assert len(wave_plan.deferred_items) > 0

    # ModalSpendLedger enforces flock + conservative budget cutoff
    spend_p = modal_env["prestage_dir"] / "logs" / "modal_spend_ledger.jsonl"
    spend_ledger = ModalSpendLedger(spend_p, max_budget_usd=MAX_MODAL_BUDGET_USD, spawn_cutoff_usd=SPAWN_CUTOFF_BUDGET_USD)
    spend_ledger.record(
        phase="canary",
        profile="umi_heavy",
        item_ids=["P1_C06D1_QGN1_SampleC_SRR13224712"],
        status="OK",
        elapsed_sec=1200.0,
        metered_usd=0.25,
        conservative_usd=0.33,
        bytes_uploaded=1_960_000_000,
    )
    assert spend_ledger.cumulative_conservative_usd() == pytest.approx(0.33)
    assert spend_ledger.can_spawn(next_est_usd=1.0, active_in_flight_max_usd=5.0) is True
    assert spend_ledger.can_spawn(next_est_usd=1.0, active_in_flight_max_usd=28.0) is False


def test_real_cram_upload_crai_before_cram_and_single_id_md5_verification(
    modal_env: dict[str, pathlib.Path],
) -> None:
    """Real rclone v1.76.0 upload of git-tracked 172T_S8 CRAM 3.1 + .crai verifies MD5 and single object."""
    cram_p, crai_p, _, _ = _prepare_real_172t_cram(modal_env["root"] / "cram_up")
    sandbox = StudySandboxEnv(modal_env["cache_dir"])
    res = upload_cram_bundle_to_drive_verified(
        local_cram=cram_p,
        dest_rel="a1_cram/172T_S8_modal_test.cram",
        rclone_bin=str(RCLONE_BIN),
        rclone_config=modal_env["rclone_conf"],
        env=sandbox.env,
    )
    assert res["verified"] is True
    assert res["bytes_uploaded"] == cram_p.stat().st_size + crai_p.stat().st_size
    expected_md5 = hashlib.md5(cram_p.read_bytes()).hexdigest()
    assert res["cram_md5"] == expected_md5

    remote_cram = modal_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "a1_cram" / "172T_S8_modal_test.cram"
    remote_crai = pathlib.Path(f"{remote_cram}.crai")
    assert remote_cram.is_file() and remote_crai.is_file()

    # Cgroup parser on synthetic cgroup dir reads cpu.stat & memory.peak accurately
    cg_dir = modal_env["root"] / "cg"
    cg_dir.mkdir()
    (cg_dir / "cpu.stat").write_text("usage_usec 12345678\nuser_usec 10000000\n", encoding="utf-8")
    (cg_dir / "memory.peak").write_text("8589934592\n", encoding="utf-8")
    cpu_us, mem_pk = read_cgroup_usage(cg_dir)
    assert cpu_us == 12345678
    assert mem_pk == 8589934592


def test_validate_modal_refs_mount_accepts_modal_volume_symlink_only_in_cloud_burst(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Modal mounts /mnt/media_backups/modal_refs -> /__modal/volumes/vo-...; allow ONLY that symlink in cloud burst."""
    real_resolve = pathlib.Path.resolve
    real_is_dir = pathlib.Path.is_dir

    def _fake_resolve(self: pathlib.Path, strict: bool = False) -> pathlib.Path:
        s = str(self)
        if s == MODAL_REFS_MOUNT:
            return pathlib.Path("/__modal/volumes/vo-test123")
        if s == "/mnt/media_backups/other_link":
            return pathlib.Path("/__modal/volumes/vo-other")
        if s == "/mnt/media_backups/evil_link":
            return pathlib.Path("/etc")
        return real_resolve(self, strict=strict)

    def _fake_is_dir(self: pathlib.Path) -> bool:
        if str(self) in (MODAL_REFS_MOUNT, "/mnt/media_backups/other_link", "/mnt/media_backups/evil_link"):
            return True
        return real_is_dir(self)

    monkeypatch.setattr(pathlib.Path, "resolve", _fake_resolve)
    monkeypatch.setattr(pathlib.Path, "is_dir", _fake_is_dir)

    # Without VARDICTRUST_CLOUD_BURST=1, external symlink MUST be rejected
    monkeypatch.delenv("VARDICTRUST_CLOUD_BURST", raising=False)
    with pytest.raises(ValueError, match="strictly under /mnt/media_backups/"):
        _validate_modal_refs_mount(MODAL_REFS_MOUNT)

    # With VARDICTRUST_CLOUD_BURST=1, exact MODAL_REFS_MOUNT -> /__modal/volumes/... is accepted
    monkeypatch.setenv("VARDICTRUST_CLOUD_BURST", "1")
    assert _validate_modal_refs_mount(MODAL_REFS_MOUNT) == pathlib.Path(MODAL_REFS_MOUNT)

    # Non-MODAL_REFS_MOUNT paths and non-/__modal/volumes/ targets remain rejected even in cloud burst
    with pytest.raises(ValueError):
        _validate_modal_refs_mount("/mnt/media_backups/other_link")
    with pytest.raises(ValueError):
        _validate_modal_refs_mount("/mnt/media_backups/evil_link")
    with pytest.raises(ValueError):
        _validate_modal_refs_mount("/tmp/modal_refs")

    # --no-compute-lock requires explicit disjoint item_ids and --no-local-daemon-disjoint parses cleanly
    with pytest.raises(ValueError, match="explicit disjoint item_ids"):
        pull_p1_under_compute_lock(item_ids=None, require_compute_lock=False)
    args_no = build_parser().parse_args(["run-waves", "--no-local-daemon-disjoint"])
    assert args_no.local_daemon_disjoint is False
    args_pull = build_parser().parse_args(["pull-p1", "--item-ids", "P1_A", "--no-compute-lock"])
    assert args_pull.require_compute_lock is False


def test_resolve_downloaded_d1vd1_fasta_handles_plain_fasta_and_targz(
    modal_env: dict[str, pathlib.Path],
) -> None:
    """Verify GRCh38.d1.vd1.fa payload resolver handles plain FASTA, gzipped tarballs, and rejects garbage."""
    assert VARDICTJAVA_HS38DH_FA.is_file(), f"Missing real reference fixture: {VARDICTJAVA_HS38DH_FA}"
    with open(VARDICTJAVA_HS38DH_FA, "rb") as fh:
        real_fa_slice = fh.read(4096)
    assert real_fa_slice.startswith(b">")

    # 1. Plain uncompressed FASTA (NCBI FTP live behavior)
    dl_plain = modal_env["root"] / "d1.fa.download"
    dl_plain.write_bytes(real_fa_slice)
    ext_plain = modal_env["root"] / "ext_plain"
    out_plain = _resolve_downloaded_d1vd1_fasta(dl_plain, ext_plain, min_bytes=100)
    assert out_plain.is_file()
    assert out_plain.read_bytes() == real_fa_slice
    assert not dl_plain.exists()

    # 2. Gzipped tarball containing *.fa (legacy mirror behavior)
    src_fa = modal_env["root"] / "GRCh38.d1.vd1.fa"
    src_fa.write_bytes(real_fa_slice)
    dl_tgz = modal_env["root"] / "d1.fa.tar.gz"
    with tarfile.open(dl_tgz, "w:gz") as tf:
        tf.add(src_fa, arcname="GRCh38.d1.vd1.fa")
    ext_tgz = modal_env["root"] / "ext_tgz"
    out_tgz = _resolve_downloaded_d1vd1_fasta(dl_tgz, ext_tgz, min_bytes=100)
    assert out_tgz.is_file()
    assert out_tgz.read_bytes() == real_fa_slice
    assert not dl_tgz.exists()

    # 3. Unrecognized binary header raises RuntimeError
    dl_bad = modal_env["root"] / "d1.bad"
    dl_bad.write_bytes(b"\x00\x01\x02\x03notfasta")
    with pytest.raises(RuntimeError, match="Unrecognized GRCh38.d1.vd1.fa payload header"):
        _resolve_downloaded_d1vd1_fasta(dl_bad, modal_env["root"] / "ext_bad", min_bytes=100)

    # 4. GIABv3 NCBI HTTPS mirrors come before legacy S3 URL
    giab_urls = REF_PROVENANCE["GRCh38_GIABv3"]["fasta_gz_urls"]
    assert giab_urls[0].startswith("https://ftp-trace.ncbi.nlm.nih.gov/")
    assert giab_urls[1].startswith("https://ftp.ncbi.nlm.nih.gov/")


def test_billing_anchor_nonclearing_inflight_wait_and_local_ssd_fasta_staging(
    modal_env: dict[str, pathlib.Path],
) -> None:
    """Verify live billing anchor, non-clearing in-flight spawn throttling, and local SSD fasta staging."""
    # 1. Billing anchor reconciles uncalibrated canary ceiling down to live workspace spend and tracks new deltas
    spend_p = modal_env["prestage_dir"] / "logs" / "anchor_spend.jsonl"
    ledger = ModalSpendLedger(spend_p, max_budget_usd=10.0, spawn_cutoff_usd=8.5)
    ledger.record(
        phase="canary",
        profile="umi_heavy",
        item_ids=["P1_CANARY"],
        status="OK",
        elapsed_sec=3600.0,
        metered_usd=2.50,
        conservative_usd=2.50,
        bytes_uploaded=1024**3,
    )
    assert ledger.effective_spent_usd() == pytest.approx(2.50)
    # Pre-fix canary record (metered == conservative) is ignored by calibrated_usd_per_gib
    assert ledger.calibrated_usd_per_gib()["umi_heavy"] == pytest.approx(1.15)

    # Anchoring to live $1.85 lowers effective spend and never moves backward on lagged lower report
    assert ledger.anchor_workspace_spend(1.85) == pytest.approx(1.85)
    ledger.record(
        phase="wave1",
        profile="umi_heavy",
        item_ids=["P1_W1"],
        status="OK",
        elapsed_sec=1800.0,
        metered_usd=0.80,
        conservative_usd=1.20,
        bytes_uploaded=1024**3,
    )
    assert ledger.effective_spent_usd() == pytest.approx(2.65)
    assert ledger.anchor_workspace_spend(2.10) == pytest.approx(2.65)

    # 2. _run_spawn_batches waits for active container instead of clearing queue when in-flight headroom is tight
    spawned_ids: list[str] = []

    class _FakeCall:
        def __init__(self, iid: str) -> None:
            self.iid = iid
            self.polls = 0

        def get(self, timeout: float = 0.5) -> dict:
            self.polls += 1
            if self.polls == 1:
                raise TimeoutError()
            return {
                "ok": True,
                "items": [{"id": self.iid, "remote_cram": f"r:{self.iid}", "bytes_uploaded": 1000}],
                "bytes_uploaded": 1000,
                "metered_usd": 1.0,
                "ceiling_usd": 1.5,
            }

        def cancel(self) -> None:
            pass

    class _FakeWorker:
        def spawn(self, items, *_args):
            iid = items[0]["id"]
            spawned_ids.append(iid)
            return _FakeCall(iid)

    tight_ledger = ModalSpendLedger(modal_env["prestage_dir"] / "logs" / "tight_spend.jsonl", max_budget_usd=6.0, spawn_cutoff_usd=5.5)
    tight_ledger.anchor_workspace_spend(1.0)
    up_ledger = RollingUploadLedger(modal_env["cache_dir"] / "tight_up.jsonl")
    batches = [
        ("bwa_standard", [{"id": f"P1_ITEM_{i}", "pod_id": "P1", "transform_recipe": "SRA_STREAM_BWA_CRAM", "est_dest_bytes": 10 * (1024**3)}])
        for i in range(3)
    ]
    # Each item est_usd = 10 * 0.25 = $2.50 -> 1.25x in-flight = $3.125.
    # At t=0 spent=$1.0: item0 spawns ($1.0 + $2.50 <= $6.0), item1 waits ($1.0 + $3.125 + $2.50 = $6.625 > $6.0).
    # After item0 settles at actual $1.0 (spent=$2.0), item1 spawns ($2.0 + $2.50 <= $6.0), then item2 spawns ($3.0 + $2.50 <= $6.0)!
    rep = _run_spawn_batches(
        phase="wave2",
        batches=batches,
        manifest_references={},
        workers={"bwa_standard": _FakeWorker()},
        spend_ledger=tight_ledger,
        upload_ledger=up_ledger,
        usd_per_gib_by_profile={"bwa_standard": 0.25},
    )
    assert rep["completed_items"] == 3
    assert rep["budget_halted"] is False
    assert spawned_ids == ["P1_ITEM_0", "P1_ITEM_1", "P1_ITEM_2"]

    # 3. _stage_active_fastas_to_local_ssd copies real FASTA + .fai + .dict and keeps bwa_prefix on modal_refs
    vol_dir = modal_env["root"] / "fake_vol" / "GRCh38.d1.vd1"
    vol_dir.mkdir(parents=True)
    src_fa = vol_dir / "GRCh38.d1.vd1.fa"
    with open(VARDICTJAVA_HS38DH_FA, "rb") as fh:
        src_fa.write_bytes(fh.read(2048))
    pathlib.Path(f"{src_fa}.fai").write_text("chr1\t2000\t6\t60\t61\n", encoding="utf-8")
    src_fa.with_suffix(".dict").write_text("@HD\tVN:1.6\n", encoding="utf-8")
    refs = {
        "GRCh38.d1.vd1": {
            "fasta_path": str(src_fa),
            "bwa_prefix": str(src_fa),
            "hisat2_prefix": str(modal_env["root"] / "fake_vol" / "hisat2" / "genome"),
        }
    }
    local_dir = modal_env["root"] / "local_ssd_refs"
    staged = _stage_active_fastas_to_local_ssd([{"id": "X", "ref_fasta_id": "GRCh38.d1.vd1"}], refs, local_dir)
    dst_fa = pathlib.Path(staged["GRCh38.d1.vd1"]["fasta_path"])
    assert dst_fa.parent == local_dir / "GRCh38.d1.vd1"
    assert dst_fa.is_file() and pathlib.Path(f"{dst_fa}.fai").is_file() and dst_fa.with_suffix(".dict").is_file()
    assert staged["GRCh38.d1.vd1"]["bwa_prefix"] == str(src_fa)
