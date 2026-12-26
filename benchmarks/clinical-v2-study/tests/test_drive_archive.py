#!/usr/bin/env python3
"""
Red-Green TDD suite for Task R2:
- requires_any_prep(item) & classify_item_prep_tier(item) exact 374 / 972 / 48 live manifest counts
- collect_item_bundle_paths sidecar completeness & .part*/.tmp*/.aria2 rejection
- Real rclone v1.76.0 round-trips against a local alias remote in tmp_path
- Post-action sidecar round-trips (append_is_decoys, gunzip_faidx, hisat2_build, normalize_colo829_sv_truth)
  verified immediately by _verify_post_action_outputs on restore
- Live mid-transfer Unix-domain RC socket (0700) core/bwlimit throttling + hysteresis ramp-up
- Drive quota tiering (Tier-1 priority protection at 1.8 TiB free vs Tier-1+Tier-2 at 5 TiB / unlimited)
- 700 GiB / 24h rolling upload ledger enforcement
- @SQ M5-verified CRAM 3.1 restore on real VarDictJava 172T_S8 alignment + hs38DH reference
- VDB refseq cache sync, versioned run artifact push/pull, readonly mount safety, & CLI smoke
"""

from __future__ import annotations

import gzip
import json
import os
import pathlib
import shutil
import stat
import subprocess
import sys
import uuid

import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
RCLONE_BIN = STUDY_CACHE_DIR / "conda-cli" / "bin" / "rclone"
SAMTOOLS_BIN = STUDY_CACHE_DIR / "conda-cli" / "bin" / "samtools"
MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"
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
VARDICTJAVA_HS37D5_FA = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hs37d5.fa"

from lib._conveyor import (  # noqa: E402
    APPEND_DECOYS_SIDECARS,
    MediaQoSSnapshot,
    _verify_post_action_outputs,
    extract_sq_m5_map,
    validate_cram_or_bam,
)
from lib.drive_archive import (  # noqa: E402
    DEFAULT_DRIVE_FOLDER_ID,
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    MAX_DAILY_UPLOAD_BYTES,
    TIER2_MIN_DRIVE_FREE_BYTES,
    DriveQuotaInfo,
    RollingUploadLedger,
    archive_pod_items_to_drive,
    bootstrap_rclone_remote,
    classify_item_prep_tier,
    collect_item_bundle_paths,
    mount_drive_readonly,
    probe_drive_quota,
    pull_baseline_results_from_drive,
    requires_any_prep,
    restore_pod_items_from_drive,
    run_rclone_with_live_qos,
    sync_csra_refseq_cache_with_drive,
    sync_goldens_to_drive,
    sync_run_artifacts_to_drive,
    unmount_drive,
)


def _make_snapshot(**overrides: object) -> MediaQoSSnapshot:
    base: dict[str, object] = {
        "state_fresh": True,
        "state_age_sec": 1.0,
        "minimal_mode_active": False,
        "is_video_streaming": False,
        "audio_only_abs_excluded": False,
        "remote_video_count": 0,
        "local_video_count": 0,
        "livetv_count": 0,
        "high_bitrate_4k_count": 0,
        "video_transcode_count": 0,
        "teamviewer_active": False,
        "load_1min": 1.2,
        "load_shed_applied": False,
        "domain_backup_saturated": False,
        "domain_backup_util_pct": 0.0,
        "domain_backup_total_mb_s": 0.0,
        "backup_or_maintenance_lock_active": False,
        "in_maintenance_blackout": False,
    }
    base.update(overrides)
    return MediaQoSSnapshot(**base)  # type: ignore[arg-type]


@pytest.fixture
def drive_env(tmp_path: pathlib.Path) -> dict[str, pathlib.Path]:
    """Create isolated study cache dir + local-alias rclone.conf (chmod 0600) under /mnt/media_backups."""
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        root = resolved / "r2"
    else:
        root = STUDY_CACHE_DIR / "tmp" / f"pytest_r2_{uuid.uuid4().hex[:8]}"
    cache_dir = root / "cache"
    prestage_dir = cache_dir / "prestage"
    remote_backing = root / "remote_drive"
    rclone_conf = cache_dir / "xdg_config" / "rclone" / "rclone.conf"
    for d in (cache_dir, prestage_dir, remote_backing, rclone_conf.parent):
        d.mkdir(parents=True, exist_ok=True)
    os.chmod(rclone_conf.parent, 0o700)
    rclone_conf.write_text(
        f"[{DEFAULT_RCLONE_REMOTE}]\n"
        "type = alias\n"
        f"remote = {remote_backing}\n",
        encoding="utf-8",
    )
    os.chmod(rclone_conf, 0o600)
    return {
        "root": root,
        "cache_dir": cache_dir,
        "prestage_dir": prestage_dir,
        "remote_backing": remote_backing,
        "rclone_conf": rclone_conf,
    }


def _prepare_real_172t_cram(
    out_dir: pathlib.Path,
) -> tuple[pathlib.Path, pathlib.Path, pathlib.Path, str]:
    """
    Build a real CRAM 3.1 + .crai from git-tracked VarDictJava 172T_S8 real sequencing
    reads reheadered onto contig 1 of git-tracked VarDictJava/testdata/fastas/hs38DH.fa.
    Returns (cram_path, crai_path, ref_fa, m5_contig_1).
    """
    assert VARDICTJAVA_172T_BAM.is_file(), f"Missing real 172T_S8 BAM: {VARDICTJAVA_172T_BAM}"
    assert VARDICTJAVA_HS38DH_FA.is_file(), f"Missing real hs38DH FASTA: {VARDICTJAVA_HS38DH_FA}"
    assert SAMTOOLS_BIN.is_file(), f"Missing samtools: {SAMTOOLS_BIN}"

    out_dir.mkdir(parents=True, exist_ok=True)
    ref_fa = out_dir / "hs38DH_chr1.fa"
    with open(ref_fa, "wb") as fh:
        subprocess.check_call(
            [str(SAMTOOLS_BIN), "faidx", str(VARDICTJAVA_HS38DH_FA), "1"],
            stdout=fh,
        )
    subprocess.check_call([str(SAMTOOLS_BIN), "faidx", str(ref_fa)])
    dict_txt = subprocess.check_output([str(SAMTOOLS_BIN), "dict", str(ref_fa)], text=True)

    m5_contig_1 = ""
    contig_len = 0
    hdr_lines: list[str] = []
    for line in dict_txt.splitlines():
        if line.startswith("@HD"):
            hdr_lines.append("@HD\tVN:1.6\tSO:coordinate")
        elif line.startswith("@SQ"):
            hdr_lines.append(line)
            fields = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            if fields.get("SN") == "1":
                m5_contig_1 = fields["M5"].lower()
                contig_len = int(fields["LN"])
    assert m5_contig_1 and contig_len > 0

    orig_hdr = subprocess.check_output([str(SAMTOOLS_BIN), "view", "-H", str(VARDICTJAVA_172T_BAM)], text=True)
    for line in orig_hdr.splitlines():
        if line.startswith("@RG"):
            hdr_lines.append(line)
    if not any(ln.startswith("@RG") for ln in hdr_lines):
        hdr_lines.append("@RG\tID:172T_S8\tSM:172T_S8\tPL:ILLUMINA")

    raw_reads = subprocess.check_output([str(SAMTOOLS_BIN), "view", str(VARDICTJAVA_172T_BAM)], text=True).splitlines()
    kept: list[str] = []
    for rline in raw_reads:
        cols = rline.split("\t")
        if cols[2] != "1":
            continue
        pos = int(cols[3])
        if pos + len(cols[9]) > contig_len:
            continue
        rnext, pnext = cols[6], int(cols[7])
        if rnext not in ("=", "*") and rnext != "1":
            continue
        if rnext in ("=", "1") and pnext > contig_len:
            continue
        kept.append(rline)
    assert len(kept) >= 100, f"Expected real 172T_S8 reads on contig 1, got {len(kept)}"

    sam_tmp = out_dir / "172T_S8.reheader.sam"
    sam_tmp.write_text("\n".join(hdr_lines + kept) + "\n", encoding="utf-8")
    cram_path = out_dir / "172T_S8.final.cram"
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
            str(cram_path),
            str(sam_tmp),
        ]
    )
    sam_tmp.unlink()
    crai_path = pathlib.Path(f"{cram_path}.crai")
    assert cram_path.is_file() and crai_path.is_file()
    return cram_path, crai_path, ref_fa, m5_contig_1


def test_constants_match_plan_contract() -> None:
    assert DEFAULT_DRIVE_FOLDER_ID == "1EH_OmbI22Ldl-M5ZgKnI-gaGBFOyYUR1"
    assert DEFAULT_RCLONE_REMOTE == "vardictrust_gdrive"
    assert DEFAULT_REMOTE_PREFIX == "clinical-v2-study"
    assert MAX_DAILY_UPLOAD_BYTES == 700 * (1024**3)
    assert TIER2_MIN_DRIVE_FREE_BYTES == 3200 * (1024**3)
    assert RCLONE_BIN.is_file(), f"Expected real rclone v1.76.0 at {RCLONE_BIN}"


def test_classify_item_prep_tier_matches_exact_live_manifest_counts() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    items = manifest["items"]
    assert len(items) == 1394

    counts = {0: 0, 1: 0, 2: 0}
    prep_count = 0
    for it in items:
        tier = classify_item_prep_tier(it)
        assert tier in (0, 1, 2)
        counts[tier] += 1
        assert requires_any_prep(it) is (tier > 0)
        if requires_any_prep(it):
            prep_count += 1

    assert counts[0] == 374, f"Expected 374 Tier-0 items, got {counts[0]}"
    assert counts[1] == 972, f"Expected 972 Tier-1 items, got {counts[1]}"
    assert counts[2] == 48, f"Expected 48 Tier-2 items, got {counts[2]}"
    assert prep_count == 1020

    # Edge-case classification rules
    assert classify_item_prep_tier({"transform_recipe": "INPLACE_G4"}) == 0
    assert classify_item_prep_tier({"transform_recipe": "STATIC_DOWNLOAD"}) == 0
    assert classify_item_prep_tier({"transform_recipe": "STATIC_DOWNLOAD", "post_action": "liftover_bed"}) == 1
    assert (
        classify_item_prep_tier(
            {
                "transform_recipe": "DIRECT_CRAM",
                "urls": ["https://example.org/sample.cram"],
                "dest": "pods/P2/sample.cram",
                "crai_url": "https://example.org/sample.cram.crai",
            }
        )
        == 0
    )
    assert (
        classify_item_prep_tier(
            {
                "transform_recipe": "DIRECT_CRAM",
                "urls": ["https://example.org/sample.cram"],
                "dest": "pods/P2/sample.cram",
                # Missing remote index -> local samtools index prep required -> Tier 1
            }
        )
        == 1
    )
    assert (
        classify_item_prep_tier(
            {
                "transform_recipe": "DIRECT_CRAM",
                "urls": ["https://example.org/sample.cram"],
                "dest": "pods/P2/sample.cram",
                "bai_url": "https://example.org/sample.cram.crai",
                "strip_tags": "tp,t0",
            }
        )
        == 1
    )
    assert (
        classify_item_prep_tier(
            {
                "transform_recipe": "PER_CONTIG_HTTPS_CRAM",
                "dest": "pods/P5/sample.cram",
                "contigs": ["chr1", "chr2"],
            }
        )
        == 1
    )
    assert (
        classify_item_prep_tier(
            {
                "transform_recipe": "PER_CONTIG_HTTPS_CRAM",
                "dest": "pods/P5/sample.cram",
            }
        )
        == 2
    )


def test_collect_item_bundle_paths_rejects_part_tmp_and_aria2(drive_env: dict[str, pathlib.Path]) -> None:
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]

    for bad_name in (
        "a1_cram/sample.part.cram",
        "a1_cram/sample.cram.part",
        "a1_cram/.sample.cram.part.cram",
        "a1_cram/sample.cram.tmp.999",
        "a1_cram/sample.cram.aria2",
    ):
        bad_path = prestage_dir / bad_name
        bad_path.parent.mkdir(parents=True, exist_ok=True)
        bad_path.write_bytes(b"incomplete")
        item = {"id": "BAD_ITEM", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": bad_name}
        with pytest.raises(ValueError, match="(?i)partial|temp|aria2"):
            collect_item_bundle_paths(bad_path, item, {}, cache_dir, prestage_dir)

    # Valid dest with an active sibling .aria2 control file MUST also be rejected
    in_flight = prestage_dir / "a1_cram" / "inflight.cram"
    in_flight.write_bytes(b"partial-payload")
    pathlib.Path(f"{in_flight}.aria2").write_bytes(b"aria2-ctrl")
    with pytest.raises(ValueError, match="(?i)partial|aria2|in-flight"):
        collect_item_bundle_paths(
            in_flight,
            {"id": "INFLIGHT", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": "a1_cram/inflight.cram"},
            {},
            cache_dir,
            prestage_dir,
        )


def test_post_action_sidecar_bundles_roundtrip_and_pass_verify_on_restore(
    drive_env: dict[str, pathlib.Path],
) -> None:
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    hs_prefix = prestage_dir / "static" / "ref" / "hisat2" / "grch38_snp_tran" / "genome_snp_tran"
    references = {
        "GRCh38.d1.vd1": {
            "fasta_path": str(prestage_dir / "static" / "ref" / "GRCh38.d1.vd1.fa"),
            "hisat2_prefix": str(hs_prefix),
        },
        "GRCh38.d1.vd1_plus_IS_decoys": {
            "fasta_path": str(prestage_dir / "static" / "ref" / "GRCh38.d1.vd1_plus_IS_decoys.fa"),
        },
        "hs37d5": {
            "fasta_path": str(prestage_dir / "static" / "ref" / "hs37d5.fa"),
        },
    }

    # Real-data provenance: slice real human sequence from git-tracked VarDictJava/testdata/fastas/hs37d5.fa
    assert VARDICTJAVA_HS37D5_FA.is_file(), f"Missing real hs37d5 FASTA: {VARDICTJAVA_HS37D5_FA}"
    real_hs37_contig_bytes = subprocess.check_output(
        [str(SAMTOOLS_BIN), "faidx", str(VARDICTJAVA_HS37D5_FA), "1:1-1000"]
    )
    real_hs37_contig_clean = b">1\n" + b"".join(real_hs37_contig_bytes.splitlines(keepends=True)[1:])

    # 1. append_is_decoys: FASTA + all 6 APPEND_DECOYS_SIDECARS (.fai, .amb, .ann, .bwt, .pac, .sa)
    decoy_dest = prestage_dir / "static" / "ref" / "GRCh38.d1.vd1_plus_IS_decoys.fa"
    decoy_dest.parent.mkdir(parents=True, exist_ok=True)
    decoy_dest.write_bytes(real_hs37_contig_clean)
    subprocess.check_call([str(SAMTOOLS_BIN), "faidx", str(decoy_dest)])
    for ext in APPEND_DECOYS_SIDECARS:
        if ext != ".fai":
            pathlib.Path(f"{decoy_dest}{ext}").write_bytes(f"sidecar-{ext}".encode("ascii"))
    decoy_item = {
        "id": "P0_GRCh38_d1vd1_plus_IS_decoys_fa",
        "pod_id": "P0",
        "transform_recipe": "STATIC_DOWNLOAD",
        "post_action": "append_is_decoys",
        "dest": "static/ref/GRCh38.d1.vd1_plus_IS_decoys.fa",
        "ref_fasta_id": "GRCh38.d1.vd1_plus_IS_decoys",
    }

    # 2. gunzip_faidx: uncompressed .fa + .fai + .dict + .fa.dict (and also test .fa.gz variant)
    hs37_dest = prestage_dir / "static" / "ref" / "hs37d5.fa"
    hs37_dest.write_bytes(real_hs37_contig_clean)
    subprocess.check_call([str(SAMTOOLS_BIN), "faidx", str(hs37_dest)])
    real_dict_txt = subprocess.check_output([str(SAMTOOLS_BIN), "dict", str(hs37_dest)], text=True)
    hs37_dest.with_suffix(".dict").write_text(real_dict_txt, encoding="utf-8")
    pathlib.Path(f"{hs37_dest}.dict").write_text(real_dict_txt, encoding="utf-8")
    gunzip_item = {
        "id": "P0_hs37d5_fa_uncompressed",
        "pod_id": "P0",
        "transform_recipe": "STATIC_DOWNLOAD",
        "post_action": "gunzip_faidx",
        "dest": "static/ref/hs37d5.fa",
        "ref_fasta_id": "hs37d5",
    }

    # 2b. gunzip_faidx (.fa.gz dest variant): .fa.gz + uncompressed .fa + .fai + .dict
    gz_dest = prestage_dir / "static" / "ref" / "hs37d5_gz.fa.gz"
    with gzip.open(gz_dest, "wb") as gfh:
        gfh.write(real_hs37_contig_clean)
    gz_uncomp = prestage_dir / "static" / "ref" / "hs37d5_gz.fa"
    gz_uncomp.write_bytes(real_hs37_contig_clean)
    subprocess.check_call([str(SAMTOOLS_BIN), "faidx", str(gz_uncomp)])
    gz_uncomp.with_suffix(".dict").write_text(real_dict_txt, encoding="utf-8")
    gunzip_gz_item = {
        "id": "P0_hs37d5_fa_gz_variant",
        "pod_id": "P0",
        "transform_recipe": "STATIC_DOWNLOAD",
        "post_action": "gunzip_faidx",
        "dest": "static/ref/hs37d5_gz.fa.gz",
        "ref_fasta_id": "hs37d5",
    }

    # 3. hisat2_build: archive + .1.ht2 .. .8.ht2
    hs_dest = prestage_dir / "static" / "ref" / "hisat2" / "grch38_snptran.tar.gz"
    hs_dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(hs_dest, "wb") as gfh:
        gfh.write(b"hisat2-tar-placeholder")
    hs_prefix.parent.mkdir(parents=True, exist_ok=True)
    for idx in range(1, 9):
        pathlib.Path(f"{hs_prefix}.{idx}.ht2").write_bytes(f"ht2-shard-{idx}".encode("ascii"))
    hisat_item = {
        "id": "P0_hisat2_grch38_snptran",
        "pod_id": "P0",
        "transform_recipe": "STATIC_DOWNLOAD",
        "post_action": "hisat2_build",
        "dest": "static/ref/hisat2/grch38_snptran.tar.gz",
        "ref_fasta_id": "GRCh38.d1.vd1",
    }

    # 4. normalize_colo829_sv_truth: .vcf.gz + .tbi
    sv_dest = prestage_dir / "static" / "truth" / "truthset_somaticSVs_COLO829.grch38.normalized.vcf.gz"
    sv_dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(sv_dest, "wb") as gfh:
        gfh.write(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    pathlib.Path(f"{sv_dest}.tbi").write_bytes(b"\x1f\x8btbi-index-bytes")
    sv_item = {
        "id": "P0_COLO829_UMCU_SV_grch38_norm",
        "pod_id": "P0",
        "transform_recipe": "STATIC_DOWNLOAD",
        "post_action": "normalize_colo829_sv_truth",
        "dest": "static/truth/truthset_somaticSVs_COLO829.grch38.normalized.vcf.gz",
        "ref_fasta_id": "GRCh38.d1.vd1",
    }

    # Verify collect_item_bundle_paths counts before push
    assert len(collect_item_bundle_paths(decoy_dest, decoy_item, references, cache_dir, prestage_dir)) == 7
    assert len(collect_item_bundle_paths(hs37_dest, gunzip_item, references, cache_dir, prestage_dir)) == 4
    assert len(collect_item_bundle_paths(gz_dest, gunzip_gz_item, references, cache_dir, prestage_dir)) == 4
    assert len(collect_item_bundle_paths(hs_dest, hisat_item, references, cache_dir, prestage_dir)) == 9
    assert len(collect_item_bundle_paths(sv_dest, sv_item, references, cache_dir, prestage_dir)) == 2

    manifest_path = drive_env["root"] / "test_manifest_post_actions.json"
    manifest_path.write_text(
        json.dumps(
            {"references": references, "items": [decoy_item, gunzip_item, gunzip_gz_item, hisat_item, sv_item]}
        ),
        encoding="utf-8",
    )

    push_rep = archive_pod_items_to_drive(
        pod_id="P0",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert push_rep["ok"] is True, f"push failed: {push_rep}"
    assert len(push_rep["archived"]) == 5

    # Wipe local prestage completely to prove zero-rebuild restore from Drive
    shutil.rmtree(prestage_dir)
    prestage_dir.mkdir(parents=True, exist_ok=True)
    assert not decoy_dest.exists()
    assert not hs37_dest.exists()
    assert not gz_uncomp.exists()
    assert not pathlib.Path(f"{hs_prefix}.8.ht2").exists()

    pull_rep = restore_pod_items_from_drive(
        pod_id="P0",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert pull_rep["ok"] is True, f"restore failed: {pull_rep}"
    assert len(pull_rep["restored"]) == 5

    for item, dest in (
        (decoy_item, decoy_dest),
        (gunzip_item, hs37_dest),
        (gunzip_gz_item, gz_dest),
        (hisat_item, hs_dest),
        (sv_item, sv_dest),
    ):
        ok, msg = _verify_post_action_outputs(
            dest,
            item,
            references=references,
            study_cache_root=cache_dir,
            prestage_dir=prestage_dir,
        )
        assert ok is True, f"_verify_post_action_outputs failed on {item['id']}: {msg}"

    assert hs37_dest.with_suffix(".dict").is_file()
    assert pathlib.Path(f"{hs37_dest}.dict").is_file()
    assert pathlib.Path(f"{sv_dest}.tbi").is_file()


def test_run_rclone_with_live_qos_updates_bwlimit_over_unix_socket_mid_transfer(
    drive_env: dict[str, pathlib.Path],
) -> None:
    cache_dir = drive_env["cache_dir"]
    rclone_conf = drive_env["rclone_conf"]

    # 4 MiB payload: starts at tier2_multi_remote (768k:5M), immediately spikes to
    # tier3_livetv_or_4k (256k:2M) mid-transfer, then relaxes back to normal_idle (16M:30M)
    # after short test hysteresis so the real rclone copyto proves BOTH live RC tightening
    # AND hysteresis-gated ramp-up in ~1 second.
    src_file = drive_env["prestage_dir"] / "payload_4m.bin"
    src_file.write_bytes(os.urandom(4 * 1024 * 1024))
    remote_dst = f"{DEFAULT_RCLONE_REMOTE}:{DEFAULT_REMOTE_PREFIX}/qos_probe/payload_4m.bin"

    probe_calls = {"n": 0}

    def dynamic_probe() -> MediaQoSSnapshot:
        probe_calls["n"] += 1
        n = probe_calls["n"]
        if n == 1:
            return _make_snapshot(is_video_streaming=True, remote_video_count=2)  # tier2: 768k:5M
        if n == 2:
            return _make_snapshot(is_video_streaming=True, livetv_count=1)  # tier3: 256k:2M
        return _make_snapshot()  # normal_idle: 16M:30M

    def on_bw_change(budget: object, rc_resp: dict[str, object]) -> None:
        assert isinstance(rc_resp, dict)

    res = run_rclone_with_live_qos(
        ["copyto", str(src_file), remote_dst],
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=dynamic_probe,
        qos_poll_sec=0.1,
        hysteresis_sec=0.4,
        ignore_blackout=True,
        on_bwlimit_change=on_bw_change,
    )
    assert res.ok is True, f"rclone failed: rc={res.returncode} stderr={res.stderr}"
    assert res.initial_budget.tier == "tier2_multi_remote"

    # Command must be wrapped in nice -n 19 ionice -c 3 and use unix:// RC socket with --rc-no-auth
    cmd_str = " ".join(res.cmd)
    assert "nice" in cmd_str and "-n 19" in cmd_str
    assert "ionice" in cmd_str and "-c 3" in cmd_str
    assert "--rc-no-auth" in res.cmd
    assert any(tok.startswith("unix://") and tok.endswith(".sock") for tok in res.cmd)
    assert not any("token" in tok.lower() for tok in res.cmd)

    # Socket parent dir must be 0700 and socket file MUST be unlinked in finally
    parent_mode = stat.S_IMODE(os.stat(res.rc_socket_path.parent).st_mode)
    assert parent_mode == 0o700
    assert not res.rc_socket_path.exists(), f"RC socket leaked: {res.rc_socket_path}"

    # Must have observed BOTH live mid-transfer tightening to tier3_livetv_or_4k (256k:2M)
    # and hysteresis-gated ramp-up back to normal_idle (16M:30M)
    tiers_applied = [u["tier"] for u in res.bwlimit_updates]
    assert "tier3_livetv_or_4k" in tiers_applied, f"Expected live tier3 throttle, got {res.bwlimit_updates}"
    assert "normal_idle" in tiers_applied, f"Expected hysteresis ramp-up to normal_idle, got {res.bwlimit_updates}"
    t3_upd = next(u for u in res.bwlimit_updates if u["tier"] == "tier3_livetv_or_4k")
    idle_upd = next(u for u in res.bwlimit_updates if u["tier"] == "normal_idle")
    assert t3_upd["bwlimit"] == "256k:2M"
    assert t3_upd["rc_response"]["bytesPerSecondTx"] == 256 * 1024
    assert t3_upd["rc_response"]["bytesPerSecondRx"] == 2 * 1024 * 1024
    assert idle_upd["bwlimit"] == "16M:30M"
    assert idle_upd["timestamp"] - t3_upd["timestamp"] >= 0.35

    # Transferred file must match byte-for-byte on local-alias remote
    dst_backing = drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "qos_probe" / "payload_4m.bin"
    assert dst_backing.read_bytes() == src_file.read_bytes()


def test_tier1_priority_when_drive_free_1_8_tib_vs_tier1_plus_tier2_at_5_tib(
    drive_env: dict[str, pathlib.Path],
) -> None:
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    # Stage 1 Tier-0 item, 1 Tier-1 item, and 1 Tier-2 item
    t0_path = prestage_dir / "static" / "kb" / "raw.bed"
    t0_path.parent.mkdir(parents=True, exist_ok=True)
    t0_path.write_text("chr1\t10\t20\n", encoding="ascii")

    t1_path = prestage_dir / "a1_cram" / "tier1_sra.cram"
    t1_path.parent.mkdir(parents=True, exist_ok=True)
    t1_path.write_bytes(b"CRAM-T1-PAYLOAD")
    pathlib.Path(f"{t1_path}.crai").write_bytes(b"CRAI-T1")

    t2_path = prestage_dir / "pods" / "P5" / "tier2_wgs.cram"
    t2_path.parent.mkdir(parents=True, exist_ok=True)
    t2_path.write_bytes(b"CRAM-T2-PAYLOAD")
    pathlib.Path(f"{t2_path}.crai").write_bytes(b"CRAI-T2")

    items = [
        {
            "id": "ITEM_T0",
            "pod_id": "P5a",
            "transform_recipe": "STATIC_DOWNLOAD",
            "dest": "static/kb/raw.bed",
        },
        {
            "id": "ITEM_T2",
            "pod_id": "P5a",
            "transform_recipe": "PER_CONTIG_HTTPS_CRAM",
            "dest": "pods/P5/tier2_wgs.cram",
        },
        {
            "id": "ITEM_T1",
            "pod_id": "P5a",
            "transform_recipe": "SRA_STREAM_BWA_CRAM",
            "dest": "a1_cram/tier1_sra.cram",
        },
    ]
    manifest_path = drive_env["root"] / "manifest_tiers.json"
    manifest_path.write_text(json.dumps({"references": {}, "items": items}), encoding="utf-8")

    # Case A: 1.8 TiB free (< 3200 GiB) -> Tier-1 archives, Tier-2 defers with quota warning, Tier-0 skipped
    low_quota = DriveQuotaInfo(
        remote=DEFAULT_RCLONE_REMOTE,
        total_bytes=2 * (1024**4),
        used_bytes=int(0.2 * (1024**4)),
        free_bytes=int(1.8 * (1024**4)),
        trashed_bytes=0,
        other_bytes=0,
        tier2_eligible=False,
        raw={"free": int(1.8 * (1024**4))},
    )
    rep_low = archive_pod_items_to_drive(
        pod_id="P5a",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        quota_probe_fn=lambda: low_quota,
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rep_low["ok"] is True
    assert rep_low["skipped_tier0"] == ["ITEM_T0"]
    assert [x["id"] for x in rep_low["archived"]] == ["ITEM_T1"]
    assert [x["id"] for x in rep_low["deferred_tier2_quota"]] == ["ITEM_T2"]
    assert rep_low["warnings"], "Expected structured quota warning when Tier-2 deferred"
    assert not (drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "pods" / "P5" / "tier2_wgs.cram").exists()
    assert not (drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "static" / "kb" / "raw.bed").exists()

    # Case B: 5.0 TiB free (>= 3200 GiB) -> Tier-1 already archived + Tier-2 now uploads!
    high_quota = DriveQuotaInfo(
        remote=DEFAULT_RCLONE_REMOTE,
        total_bytes=6 * (1024**4),
        used_bytes=1 * (1024**4),
        free_bytes=5 * (1024**4),
        trashed_bytes=0,
        other_bytes=0,
        tier2_eligible=True,
        raw={"free": 5 * (1024**4)},
    )
    rep_high = archive_pod_items_to_drive(
        pod_id="P5a",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        quota_probe_fn=lambda: high_quota,
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rep_high["ok"] is True
    assert [x["id"] for x in rep_high["already_archived"]] == ["ITEM_T1"]
    assert [x["id"] for x in rep_high["archived"]] == ["ITEM_T2"]
    assert rep_high["deferred_tier2_quota"] == []
    assert (drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "pods" / "P5" / "tier2_wgs.cram").is_file()

    # Real probe_drive_quota against local alias remote returns real disk quota
    live_local_q = probe_drive_quota(
        remote=DEFAULT_RCLONE_REMOTE,
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
    )
    assert live_local_q.total_bytes is not None and live_local_q.total_bytes > 0
    assert live_local_q.free_bytes is not None and live_local_q.free_bytes > 0


def test_rolling_700gib_24h_upload_ledger_enforces_cap_and_expires_old_entries(
    drive_env: dict[str, pathlib.Path],
) -> None:
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]
    ledger_path = cache_dir / "drive_upload_ledger.jsonl"

    now = 1_800_000_000.0
    ledger = RollingUploadLedger(ledger_path, max_daily_bytes=MAX_DAILY_UPLOAD_BYTES)

    # Record 500 GiB older than 24h (must expire!) + (700 GiB - 1024 B) within last 24h
    ledger.record_upload("OLD_ITEM", "remote/old", 500 * (1024**3), tier=1, now_epoch=now - (25 * 3600))
    ledger.record_upload("RECENT_ITEM", "remote/recent", MAX_DAILY_UPLOAD_BYTES - 1024, tier=1, now_epoch=now - 3600)

    assert ledger.uploaded_bytes_in_window(now_epoch=now) == MAX_DAILY_UPLOAD_BYTES - 1024
    assert ledger.remaining_bytes(now_epoch=now) == 1024
    assert ledger.can_upload(512, now_epoch=now) is True
    assert ledger.can_upload(2048, now_epoch=now) is False

    # Stage 2 items: small (500 B -> fits) and large (4096 B -> deferred by 700 GiB/24h cap)
    small_p = prestage_dir / "a1_cram" / "small.cram"
    small_p.parent.mkdir(parents=True, exist_ok=True)
    small_p.write_bytes(b"A" * 400)
    pathlib.Path(f"{small_p}.crai").write_bytes(b"B" * 100)

    big_p = prestage_dir / "a1_cram" / "big.cram"
    big_p.write_bytes(b"C" * 3000)
    pathlib.Path(f"{big_p}.crai").write_bytes(b"D" * 1096)

    manifest_path = drive_env["root"] / "manifest_cap.json"
    manifest_path.write_text(
        json.dumps(
            {
                "references": {},
                "items": [
                    {"id": "SMALL_T1", "pod_id": "P1", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": "a1_cram/small.cram"},
                    {"id": "BIG_T1", "pod_id": "P1", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": "a1_cram/big.cram"},
                ],
            }
        ),
        encoding="utf-8",
    )

    rep = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        upload_ledger_path=ledger_path,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert rep["ok"] is True
    assert [x["id"] for x in rep["archived"]] == ["SMALL_T1"]
    assert [x["id"] for x in rep["deferred_daily_cap"]] == ["BIG_T1"]
    assert not (drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "a1_cram" / "big.cram").exists()
    assert ledger.remaining_bytes(now_epoch=now) == 524


def test_real_172t_s8_cram_sq_m5_verified_restore_and_fail_closed_mismatch(
    drive_env: dict[str, pathlib.Path],
) -> None:
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    src_cram, src_crai, ref_fa, m5_contig_1 = _prepare_real_172t_cram(drive_env["root"] / "cram_build")
    dest_cram = prestage_dir / "a1_cram" / "172T_S8.final.cram"
    dest_cram.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src_cram, dest_cram)
    shutil.copy2(src_crai, pathlib.Path(f"{dest_cram}.crai"))

    references = {
        "hs38DH_chr1": {
            "fasta_path": str(ref_fa),
            "expected_sq_md5_subset": {"1": m5_contig_1},
        }
    }
    item = {
        "id": "P1_172T_S8_REAL_CRAM",
        "pod_id": "P1",
        "transform_recipe": "SRA_STREAM_BWA_CRAM",
        "dest": "a1_cram/172T_S8.final.cram",
        "ref_fasta_id": "hs38DH_chr1",
    }
    manifest_path = drive_env["root"] / "manifest_172t.json"
    manifest_path.write_text(json.dumps({"references": references, "items": [item]}), encoding="utf-8")

    # 1. Push real 172T_S8 CRAM + .crai
    push_rep = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert push_rep["ok"] is True
    assert len(push_rep["archived"]) == 1

    # 2. Remove local CRAM + .crai and restore with matching @SQ M5 -> PASS
    dest_cram.unlink()
    pathlib.Path(f"{dest_cram}.crai").unlink()
    pull_ok = restore_pod_items_from_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert pull_ok["ok"] is True, f"CRAM restore failed: {pull_ok}"
    assert [x["id"] for x in pull_ok["restored"]] == ["P1_172T_S8_REAL_CRAM"]
    v_ok, v_msg = validate_cram_or_bam(
        dest_cram,
        expected_sq_md5={"1": m5_contig_1},
        min_mapped_reads=100,
    )
    assert v_ok is True, v_msg
    assert extract_sq_m5_map(dest_cram)["1"] == m5_contig_1

    # 3. Fail-closed test: wrong expected @SQ M5 MUST fail before atomic promotion!
    dest_cram.unlink()
    pathlib.Path(f"{dest_cram}.crai").unlink()
    bad_manifest_path = drive_env["root"] / "manifest_172t_bad_m5.json"
    bad_manifest_path.write_text(
        json.dumps(
            {
                "references": {
                    "hs38DH_chr1": {
                        "fasta_path": str(ref_fa),
                        "expected_sq_md5_subset": {"1": "0" * 32},
                    }
                },
                "items": [item],
            }
        ),
        encoding="utf-8",
    )
    pull_bad = restore_pod_items_from_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=bad_manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert pull_bad["ok"] is False
    assert len(pull_bad["failed"]) == 1
    assert "M5 mismatch" in pull_bad["failed"][0]["reason"]
    assert not dest_cram.exists(), "Corrupt/mismatched CRAM must NEVER be promoted into prestage_dir"
    assert not pathlib.Path(f"{dest_cram}.crai").exists()

    # 4. Fail-closed corrupted remote CRAM must leave an existing valid local CRAM untouched on overwrite=True
    shutil.copy2(src_cram, dest_cram)
    shutil.copy2(src_crai, pathlib.Path(f"{dest_cram}.crai"))
    orig_bytes = dest_cram.read_bytes()
    remote_cram_file = drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "a1_cram" / "172T_S8.final.cram"
    remote_cram_file.write_bytes(b"CORRUPTED-NOT-A-CRAM-HEADER")
    pull_corrupt = restore_pod_items_from_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        overwrite=True,
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert pull_corrupt["ok"] is False
    assert len(pull_corrupt["failed"]) == 1
    assert dest_cram.read_bytes() == orig_bytes, "Existing local CRAM must stay untouched when remote fails validation"

    # 5. Archive failure on unconfigured remote increments tier1_failed_count for fail-closed evict_pod
    bad_push = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        remote="nonexistent_remote_xyz",
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert bad_push["ok"] is False
    assert bad_push["tier1_failed_count"] == 1


def test_refseq_cache_and_run_artifacts_roundtrip_and_mount_safety(
    drive_env: dict[str, pathlib.Path],
) -> None:
    cache_dir = drive_env["cache_dir"]
    rclone_conf = drive_env["rclone_conf"]

    # 1. VDB cSRA refseq push -> wipe -> pull (excluding .part files)
    refseq_dir = cache_dir / "ncbi" / "public" / "refseq"
    refseq_dir.mkdir(parents=True, exist_ok=True)
    (refseq_dir / "NC_000001.11").write_bytes(b"VDB-REFSEQ-CHR1")
    (refseq_dir / "NC_000002.12").write_bytes(b"VDB-REFSEQ-CHR2")
    (refseq_dir / "NC_000003.12.part").write_bytes(b"MUST-NOT-SYNC")

    rs_push = sync_csra_refseq_cache_with_drive(
        direction="push",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rs_push["ok"] is True
    assert not (drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "ncbi" / "public" / "refseq" / "NC_000003.12.part").exists()

    shutil.rmtree(refseq_dir)
    rs_pull = sync_csra_refseq_cache_with_drive(
        direction="pull",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rs_pull["ok"] is True
    assert (refseq_dir / "NC_000001.11").read_bytes() == b"VDB-REFSEQ-CHR1"
    assert (refseq_dir / "NC_000002.12").read_bytes() == b"VDB-REFSEQ-CHR2"
    assert not (refseq_dir / "NC_000003.12.part").exists()

    # 2. Versioned run artifacts push & baseline pull
    run_dir = cache_dir / "runs" / "v1.0.0-baseline"
    (run_dir / "results").mkdir(parents=True, exist_ok=True)
    (run_dir / "stats").mkdir(parents=True, exist_ok=True)
    (run_dir / "results" / "arm_a_summary.json").write_text('{"arm": "Arm_A", "tp": 42}\n', encoding="utf-8")
    (run_dir / "stats" / "runtime.tsv").write_text("arm\tsec\nArm_A\t12.3\n", encoding="utf-8")
    (run_dir / "checkpoint_ledger.jsonl").write_text('{"key": "pod:P1:completed"}\n', encoding="utf-8")
    (run_dir / "scratch.tmp").write_text("exclude-me", encoding="utf-8")

    run_push = sync_run_artifacts_to_drive(
        engine_tag="v1.0.0-baseline",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert run_push["ok"] is True

    pulled_dir = cache_dir / "runs" / "v1.0.0-baseline-restored"
    run_pull = pull_baseline_results_from_drive(
        engine_tag="v1.0.0-baseline",
        dest_dir=pulled_dir,
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert run_pull["ok"] is True
    assert json.loads((pulled_dir / "results" / "arm_a_summary.json").read_text(encoding="utf-8"))["tp"] == 42
    assert (pulled_dir / "checkpoint_ledger.jsonl").is_file()
    assert not (pulled_dir / "scratch.tmp").exists()

    # Path traversal in engine_tag must fail fast
    with pytest.raises(ValueError, match="engine_tag"):
        sync_run_artifacts_to_drive(engine_tag="../escape", cache_dir=cache_dir, rclone_config=rclone_conf)

    # 3. Readonly mount dry-run & FUSE safety guards
    mnt_rep = mount_drive_readonly(
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
        dry_run=True,
    )
    assert mnt_rep["ok"] is True
    assert "--read-only" in mnt_rep["cmd"]
    assert "nice" in " ".join(mnt_rep["cmd"]) and "ionice" in " ".join(mnt_rep["cmd"])
    assert any(tok.startswith("unix://") for tok in mnt_rep["cmd"])

    # Never allow mounting directly onto study_cache_root (would shadow TMPDIR/locks/ledgers!)
    with pytest.raises(ValueError, match="(?i)mount_point|TMPDIR|lock"):
        mount_drive_readonly(
            mount_point=cache_dir,
            cache_dir=cache_dir,
            rclone_config=rclone_conf,
            dry_run=True,
        )

    umnt_rep = unmount_drive(
        mount_point=cache_dir / "drive_ro_mount",
        cache_dir=cache_dir,
        dry_run=True,
    )
    assert umnt_rep["ok"] is True


def test_bootstrap_config_0600_and_standalone_cli_status_without_pythonpath(
    drive_env: dict[str, pathlib.Path],
) -> None:
    cache_dir = drive_env["cache_dir"]
    new_conf = cache_dir / "xdg_config" / "rclone" / "bootstrapped.conf"

    boot = bootstrap_rclone_remote(
        cache_dir=cache_dir,
        rclone_config=new_conf,
        dry_run=True,
    )
    assert boot["ok"] is True
    assert boot["folder_id"] == DEFAULT_DRIVE_FOLDER_ID
    assert boot["remote"] == DEFAULT_RCLONE_REMOTE
    assert "scope=drive" in " ".join(boot["cmd"])
    assert f"root_folder_id={DEFAULT_DRIVE_FOLDER_ID}" in " ".join(boot["cmd"])

    # CLI status runs standalone without PYTHONPATH and leaks zero secrets
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)
    res = subprocess.run(
        [
            sys.executable,
            str(STUDY_DIR / "lib" / "drive_archive.py"),
            "status",
            "--cache-dir",
            str(cache_dir),
            "--rclone-config",
            str(drive_env["rclone_conf"]),
            "--manifest",
            str(MANIFEST_PATH),
            "--ignore-blackout",
        ],
        cwd=str(REPO_ROOT),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"stderr={res.stderr}\nstdout={res.stdout}"
    payload = json.loads(res.stdout)
    assert payload["remote"] == DEFAULT_RCLONE_REMOTE
    assert payload["folder_id"] == DEFAULT_DRIVE_FOLDER_ID
    assert payload["remote_configured"] is True
    assert payload["manifest_prep_counts"] == {
        "total": 1394,
        "tier0": 374,
        "tier1": 972,
        "tier2": 48,
        "requires_any_prep": 1020,
    }
    assert "token" not in res.stdout.lower()


def test_unlimited_drive_ordering_partial_skip_and_all_10_cli_subcommands(
    drive_env: dict[str, pathlib.Path],
) -> None:
    from lib.drive_archive import build_parser

    # Verify all 10 required CLI subcommands exist in parser
    parser = build_parser()
    for subcmd_argv in (
        ["status"],
        ["bootstrap-remote", "--dry-run"],
        ["push-pod", "--pod", "P0", "--dry-run"],
        ["pull-pod", "--pod", "P0", "--dry-run"],
        ["push-refseq", "--dry-run"],
        ["pull-refseq", "--dry-run"],
        ["push-run", "--engine-tag", "v1.0.0", "--dry-run"],
        ["pull-run", "--engine-tag", "v1.0.0", "--dry-run"],
        ["mount", "--dry-run"],
        ["unmount", "--dry-run"],
    ):
        ns = parser.parse_args(subcmd_argv)
        assert ns.command == subcmd_argv[0]

    # Unlimited Workspace Drive (free_bytes=None): Tier-1 uploads strictly before Tier-2; .part.cram skipped
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    p_t2 = prestage_dir / "pods" / "P6" / "wgs_t2.cram"
    p_t2.parent.mkdir(parents=True, exist_ok=True)
    p_t2.write_bytes(b"T2")
    pathlib.Path(f"{p_t2}.crai").write_bytes(b"T2I")

    p_t1 = prestage_dir / "a1_cram" / "sra_t1.cram"
    p_t1.parent.mkdir(parents=True, exist_ok=True)
    p_t1.write_bytes(b"T1")
    pathlib.Path(f"{p_t1}.crai").write_bytes(b"T1I")

    p_part = prestage_dir / "a1_cram" / "half.part.cram"
    p_part.write_bytes(b"PARTIAL")

    manifest_path = drive_env["root"] / "manifest_unlim.json"
    manifest_path.write_text(
        json.dumps(
            {
                "references": {},
                "items": [
                    {"id": "W_T2", "pod_id": "P6a", "transform_recipe": "PER_CONTIG_HTTPS_CRAM", "dest": "pods/P6/wgs_t2.cram"},
                    {"id": "W_PART", "pod_id": "P6a", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": "a1_cram/half.part.cram"},
                    {"id": "W_T1", "pod_id": "P6a", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": "a1_cram/sra_t1.cram"},
                ],
            }
        ),
        encoding="utf-8",
    )

    unlim_q = DriveQuotaInfo(
        remote=DEFAULT_RCLONE_REMOTE,
        total_bytes=None,
        used_bytes=1234,
        free_bytes=None,
        trashed_bytes=0,
        other_bytes=0,
        tier2_eligible=True,
        raw={"used": 1234},
    )
    rep = archive_pod_items_to_drive(
        pod_id="P6a",
        cache_dir=cache_dir,
        manifest_path=manifest_path,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        quota_probe_fn=lambda: unlim_q,
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rep["ok"] is True
    assert [x["id"] for x in rep["archived"]] == ["W_T1", "W_T2"]
    assert [x["id"] for x in rep["skipped_partial"]] == ["W_PART"]
    assert not (drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "a1_cram" / "half.part.cram").exists()


# ---------------------------------------------------------------------------
# Task R5 Regression Tests (CRIT-1, IMP-3, IMP-4, IMP-5, MIN-8)
# ---------------------------------------------------------------------------


def test_crit1_unconditional_wait_for_media_qos_clear_without_custom_callbacks(
    drive_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """CRIT-1: All 6 Drive ops invoke wait_for_media_qos_clear unconditionally when dry_run=False."""
    import lib.drive_archive as da

    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    # Stage 1 Tier-1 item, refseq, run, and goldens
    bed_p = prestage_dir / "static" / "kb" / "lifted.bed"
    bed_p.parent.mkdir(parents=True, exist_ok=True)
    bed_p.write_text("chr1\t10\t20\n", encoding="ascii")
    manifest_p = drive_env["root"] / "manifest_crit1.json"
    manifest_p.write_text(
        json.dumps(
            {
                "references": {},
                "items": [
                    {
                        "id": "CRIT1_BED",
                        "pod_id": "P1",
                        "transform_recipe": "STATIC_DOWNLOAD",
                        "post_action": "liftover_bed",
                        "dest": "static/kb/lifted.bed",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    refseq_dir = cache_dir / "ncbi" / "public" / "refseq"
    refseq_dir.mkdir(parents=True, exist_ok=True)
    (refseq_dir / "NC_000001.11").write_bytes(b"REFSEQ")

    run_dir = cache_dir / "runs" / "v2-crit1"
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "summary.tsv").write_text("ok\n", encoding="ascii")

    goldens_dir = cache_dir / "goldens" / "G1"
    goldens_dir.mkdir(parents=True, exist_ok=True)
    (goldens_dir / "g1.bam").write_bytes(b"GOLD")

    wait_calls: list[dict[str, object]] = []
    sleeps: list[float] = []
    probe_state = {"paused_next": True}

    def fake_probe(*, ignore_blackout: bool = False) -> MediaQoSSnapshot:
        if probe_state["paused_next"]:
            probe_state["paused_next"] = False
            return _make_snapshot(domain_backup_saturated=True)
        return _make_snapshot()

    orig_wait = da.wait_for_media_qos_clear

    def spy_wait(*, probe_fn=None, sleep_fn=None, ignore_blackout: bool = False, **kwargs):
        wait_calls.append({"probe_fn": probe_fn, "sleep_fn": sleep_fn, "ignore_blackout": ignore_blackout})
        probe_state["paused_next"] = True
        return orig_wait(
            probe_fn=probe_fn or (lambda: fake_probe(ignore_blackout=ignore_blackout)),
            sleep_fn=sleep_fn or sleeps.append,
            ignore_blackout=ignore_blackout,
            **kwargs,
        )

    monkeypatch.setattr(da, "wait_for_media_qos_clear", spy_wait)
    monkeypatch.setattr(da, "probe_media_qos_snapshot", lambda ignore_blackout=False: _make_snapshot())

    # dry_run=True must NOT call wait_for_media_qos_clear
    assert archive_pod_items_to_drive(
        pod_id="P1", cache_dir=cache_dir, manifest_path=manifest_p, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN), dry_run=True
    )["ok"]
    assert sync_csra_refseq_cache_with_drive(
        direction="push", cache_dir=cache_dir, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN), dry_run=True
    )["ok"]
    assert sync_run_artifacts_to_drive(
        engine_tag="v2-crit1", cache_dir=cache_dir, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN), dry_run=True
    )["ok"]
    assert pull_baseline_results_from_drive(
        engine_tag="v2-crit1", cache_dir=cache_dir, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN), dry_run=True
    )["ok"]
    assert sync_goldens_to_drive(
        cache_dir=cache_dir, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN), dry_run=True
    )["ok"]
    assert wait_calls == []

    # Production defaults (qos_probe_fn=None, qos_sleep_fn=None, dry_run=False) MUST call wait_for_media_qos_clear on ALL 6 ops!
    assert archive_pod_items_to_drive(
        pod_id="P1", cache_dir=cache_dir, manifest_path=manifest_p, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN)
    )["ok"]
    bed_p.unlink()
    assert restore_pod_items_from_drive(
        pod_id="P1", cache_dir=cache_dir, manifest_path=manifest_p, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN)
    )["ok"]
    assert sync_csra_refseq_cache_with_drive(
        direction="push", cache_dir=cache_dir, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN)
    )["ok"]
    assert sync_csra_refseq_cache_with_drive(
        direction="pull", cache_dir=cache_dir, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN)
    )["ok"]
    assert sync_run_artifacts_to_drive(
        engine_tag="v2-crit1", cache_dir=cache_dir, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN)
    )["ok"]
    assert pull_baseline_results_from_drive(
        engine_tag="v2-crit1",
        dest_dir=cache_dir / "runs" / "v2-crit1-pulled",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
    )["ok"]
    assert sync_goldens_to_drive(
        cache_dir=cache_dir, rclone_config=rclone_conf, rclone_bin=str(RCLONE_BIN)
    )["ok"]

    assert len(wait_calls) == 7, f"Expected 7 unconditional wait_for_media_qos_clear calls, got {len(wait_calls)}"
    assert len(sleeps) == 7, f"Expected 7 QoS pause sleeps across all Drive ops, got {len(sleeps)}"
    assert all(c["probe_fn"] is None and c["sleep_fn"] is None for c in wait_calls)


def test_imp3_archive_fails_when_required_crai_or_colo829_tbi_missing(
    drive_env: dict[str, pathlib.Path],
) -> None:
    """IMP-3: archive_pod_items_to_drive fails closed if .crai or normalize_colo829_sv_truth .tbi is missing/empty."""
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    cram_no_crai = prestage_dir / "a1_cram" / "orphan.cram"
    cram_no_crai.parent.mkdir(parents=True, exist_ok=True)
    cram_no_crai.write_bytes(b"CRAM-WITHOUT-INDEX")

    cram_empty_crai = prestage_dir / "a1_cram" / "zero_idx.cram"
    cram_empty_crai.write_bytes(b"CRAM-ZERO-INDEX")
    pathlib.Path(f"{cram_empty_crai}.crai").write_bytes(b"")

    sv_no_tbi = prestage_dir / "static" / "truth" / "colo829.normalized.vcf.gz"
    sv_no_tbi.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(sv_no_tbi, "wb") as gfh:
        gfh.write(b"##fileformat=VCFv4.2\n")

    manifest_p = drive_env["root"] / "manifest_imp3.json"
    manifest_p.write_text(
        json.dumps(
            {
                "references": {},
                "items": [
                    {"id": "ORPHAN_CRAM", "pod_id": "P1", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": "a1_cram/orphan.cram"},
                    {"id": "EMPTY_CRAI", "pod_id": "P1", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": "a1_cram/zero_idx.cram"},
                    {
                        "id": "SV_NO_TBI",
                        "pod_id": "P1",
                        "transform_recipe": "STATIC_DOWNLOAD",
                        "post_action": "normalize_colo829_sv_truth",
                        "dest": "static/truth/colo829.normalized.vcf.gz",
                    },
                ],
            }
        ),
        encoding="utf-8",
    )

    rep = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rep["ok"] is False
    assert rep["archived"] == []
    assert rep["tier1_failed_count"] == 3
    failed_ids = {f["id"] for f in rep["failed"]}
    assert failed_ids == {"ORPHAN_CRAM", "EMPTY_CRAI", "SV_NO_TBI"}
    assert not (drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "a1_cram" / "orphan.cram").exists()
    assert not (drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "static" / "truth" / "colo829.normalized.vcf.gz").exists()


def test_imp4_custom_cache_dir_remaps_live_manifest_hisat2_prefix_and_catches_escape(
    drive_env: dict[str, pathlib.Path],
) -> None:
    """IMP-4: Custom --cache-dir remaps DEFAULT_CACHE_DIR/prestage -> prestage_dir & catches out-of-prestage ValueError."""
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    live_manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    live_refs = live_manifest["references"]
    # Confirm live manifest still contains the absolute DEFAULT_CACHE_DIR/prestage hisat2_prefix
    assert live_refs["GRCh38.d1.vd1"]["hisat2_prefix"].startswith(
        "/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/"
    )

    hs_dest = prestage_dir / "static" / "ref" / "hisat2" / "grch38_snptran.tar.gz"
    hs_dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(hs_dest, "wb") as gfh:
        gfh.write(b"hisat2-tar")
    hs_prefix_custom = prestage_dir / "static" / "ref" / "hisat2" / "grch38_snp_tran" / "genome_snp_tran"
    hs_prefix_custom.parent.mkdir(parents=True, exist_ok=True)
    for idx in range(1, 9):
        pathlib.Path(f"{hs_prefix_custom}.{idx}.ht2").write_bytes(f"shard-{idx}".encode("ascii"))

    hisat_item = {
        "id": "P0_HISAT2_LIVE_REFS",
        "pod_id": "P0",
        "transform_recipe": "STATIC_DOWNLOAD",
        "post_action": "hisat2_build",
        "dest": "static/ref/hisat2/grch38_snptran.tar.gz",
        "ref_fasta_id": "GRCh38.d1.vd1",
    }
    manifest_p = drive_env["root"] / "manifest_imp4.json"
    manifest_p.write_text(json.dumps({"references": live_refs, "items": [hisat_item]}), encoding="utf-8")

    # Archive + wipe + restore under custom cache_dir using LIVE manifest references
    push_rep = archive_pod_items_to_drive(
        pod_id="P0",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert push_rep["ok"] is True, push_rep
    assert len(push_rep["archived"]) == 1
    assert len(push_rep["archived"][0]["files"]) == 9

    shutil.rmtree(prestage_dir)
    prestage_dir.mkdir(parents=True, exist_ok=True)
    pull_rep = restore_pod_items_from_drive(
        pod_id="P0",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert pull_rep["ok"] is True, pull_rep
    assert len(pull_rep["restored"]) == 1
    assert pathlib.Path(f"{hs_prefix_custom}.8.ht2").is_file()

    # Escaping hisat2_prefix outside BOTH DEFAULT_CACHE_DIR/prestage and custom prestage_dir is caught cleanly into failed
    escaped_dir = drive_env["root"] / "outside_prestage_hs"
    escaped_dir.mkdir(parents=True, exist_ok=True)
    escaped_prefix = escaped_dir / "genome_snp_tran"
    for idx in range(1, 9):
        pathlib.Path(f"{escaped_prefix}.{idx}.ht2").write_bytes(f"esc-{idx}".encode("ascii"))
    esc_item = dict(hisat_item, id="P0_HISAT2_ESCAPED", hisat2_prefix=str(escaped_prefix))
    esc_manifest = drive_env["root"] / "manifest_imp4_esc.json"
    esc_manifest.write_text(json.dumps({"references": {}, "items": [esc_item]}), encoding="utf-8")

    esc_push = archive_pod_items_to_drive(
        pod_id="P0",
        cache_dir=cache_dir,
        manifest_path=esc_manifest,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert esc_push["ok"] is False
    assert len(esc_push["failed"]) == 1 and "escapes prestage_dir" in esc_push["failed"][0]["reason"]

    shutil.rmtree(prestage_dir)
    prestage_dir.mkdir(parents=True, exist_ok=True)
    esc_pull = restore_pod_items_from_drive(
        pod_id="P0",
        cache_dir=cache_dir,
        manifest_path=esc_manifest,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert esc_pull["ok"] is False
    assert len(esc_pull["failed"]) == 1 and "escapes prestage_dir" in esc_pull["failed"][0]["reason"]


def test_imp5_delta_upload_ledger_and_partial_mid_bundle_failure_accounting(
    drive_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """IMP-5: Unchanged push-refseq/push-run/goldens burn 0 ledger bytes; mid-bundle failure records uploaded bytes."""
    import lib.drive_archive as da

    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]
    ledger_p = cache_dir / "drive_upload_ledger.jsonl"
    now = 1_800_000_000.0
    ledger = RollingUploadLedger(ledger_p, max_daily_bytes=10_000)

    # 1. Refseq, run, and goldens initial push
    refseq_dir = cache_dir / "ncbi" / "public" / "refseq"
    refseq_dir.mkdir(parents=True, exist_ok=True)
    (refseq_dir / "NC_000001.11").write_bytes(b"A" * 100)

    run_dir = cache_dir / "runs" / "v2-imp5"
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "res.tsv").write_bytes(b"B" * 200)

    goldens_dir = cache_dir / "goldens" / "G1"
    goldens_dir.mkdir(parents=True, exist_ok=True)
    (goldens_dir / "g1.bam").write_bytes(b"C" * 300)

    r1 = sync_csra_refseq_cache_with_drive(
        direction="push",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        max_daily_upload_bytes=10_000,
        upload_ledger_path=ledger_p,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert r1["ok"] and r1["uploaded_bytes"] == 100
    r2 = sync_run_artifacts_to_drive(
        engine_tag="v2-imp5",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        max_daily_upload_bytes=10_000,
        upload_ledger_path=ledger_p,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert r2["ok"] and r2["uploaded_bytes"] == 200
    r3 = sync_goldens_to_drive(
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        max_daily_upload_bytes=10_000,
        upload_ledger_path=ledger_p,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert r3["ok"] and r3["uploaded_bytes"] == 300
    assert ledger.uploaded_bytes_in_window(now_epoch=now) == 600

    # Re-run all 3 unchanged EVEN WITH max_daily_upload_bytes=600 (0 remaining!) -> 0 delta bytes burned!
    r1_again = sync_csra_refseq_cache_with_drive(
        direction="push",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        max_daily_upload_bytes=600,
        upload_ledger_path=ledger_p,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert r1_again["ok"] and r1_again["delta_bytes"] == 0 and r1_again["uploaded_bytes"] == 0
    r2_again = sync_run_artifacts_to_drive(
        engine_tag="v2-imp5",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        max_daily_upload_bytes=600,
        upload_ledger_path=ledger_p,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert r2_again["ok"] and r2_again["delta_bytes"] == 0 and r2_again["uploaded_bytes"] == 0
    r3_again = sync_goldens_to_drive(
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        max_daily_upload_bytes=600,
        upload_ledger_path=ledger_p,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert r3_again["ok"] and r3_again["delta_bytes"] == 0 and r3_again["uploaded_bytes"] == 0
    assert ledger.uploaded_bytes_in_window(now_epoch=now) == 600

    # Adding one 25-byte file burns ONLY 25 bytes (not 125!)
    (refseq_dir / "NC_000002.12").write_bytes(b"D" * 25)
    r1_delta = sync_csra_refseq_cache_with_drive(
        direction="push",
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        max_daily_upload_bytes=10_000,
        upload_ledger_path=ledger_p,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert r1_delta["ok"] and r1_delta["delta_bytes"] == 25 and r1_delta["uploaded_bytes"] == 25
    assert ledger.uploaded_bytes_in_window(now_epoch=now) == 625

    # 2. Mid-bundle failure in archive_pod_items_to_drive MUST record uploaded_bytes_item > 0 before continue
    cram_p = prestage_dir / "a1_cram" / "midfail.cram"
    cram_p.parent.mkdir(parents=True, exist_ok=True)
    cram_p.write_bytes(b"X" * 1000)
    pathlib.Path(f"{cram_p}.crai").write_bytes(b"Y" * 200)
    manifest_mf = drive_env["root"] / "manifest_midfail.json"
    manifest_mf.write_text(
        json.dumps(
            {
                "references": {},
                "items": [
                    {"id": "MIDFAIL_CRAM", "pod_id": "P1", "transform_recipe": "SRA_STREAM_BWA_CRAM", "dest": "a1_cram/midfail.cram"}
                ],
            }
        ),
        encoding="utf-8",
    )

    orig_run = da.run_rclone_with_live_qos
    call_n = {"n": 0}

    def fail_on_second_file(rclone_args, **kwargs):
        call_n["n"] += 1
        if call_n["n"] == 1:
            return orig_run(rclone_args, **kwargs)
        b = da.solve_study_network_qos(_make_snapshot())
        return da.RcloneRunResult(
            returncode=1,
            ok=False,
            stdout="",
            stderr="simulated mid-bundle failure on .crai",
            cmd=("rclone",),
            rc_socket_path=cache_dir / "xdg_runtime" / "fake.sock",
            initial_budget=b,
            final_budget=b,
            bwlimit_updates=(),
            bytes_transferred=0,
        )

    monkeypatch.setattr(da, "run_rclone_with_live_qos", fail_on_second_file)
    mf_rep = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_mf,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        max_daily_upload_bytes=10_000,
        upload_ledger_path=ledger_p,
        qos_probe_fn=lambda: _make_snapshot(),
        now_fn=lambda: now,
        ignore_blackout=True,
    )
    assert mf_rep["ok"] is False
    assert len(mf_rep["failed"]) == 1
    assert mf_rep["failed"][0]["uploaded_bytes"] == 1000
    assert ledger.uploaded_bytes_in_window(now_epoch=now) == 625 + 1000


def test_min8_dry_run_no_mutation_unmount_unlinks_socket_and_cli_help(
    drive_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """MIN-8: dry_run creates zero dirs; unmount_drive unlinks mount RC socket; CLI flags aligned."""
    from lib.drive_archive import build_parser

    fresh_cache = drive_env["root"] / "untouched_dry_cache"
    assert not fresh_cache.exists()

    boot = bootstrap_rclone_remote(cache_dir=fresh_cache, dry_run=True)
    assert boot["ok"] is True
    assert not fresh_cache.exists(), "bootstrap_rclone_remote(dry_run=True) must not mkdir/chmod"

    mnt = mount_drive_readonly(
        cache_dir=fresh_cache,
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
        dry_run=True,
    )
    assert mnt["ok"] is True
    assert not fresh_cache.exists(), "mount_drive_readonly(dry_run=True) must not materialize sandbox/runtime dirs"

    # Simulate live unmount unlinking the deterministic mount RC socket
    sock_p = pathlib.Path(mnt["rc_socket_path"])
    sock_p.parent.mkdir(parents=True, exist_ok=True)
    sock_p.write_bytes(b"")
    assert sock_p.exists()

    monkeypatch.setattr(
        subprocess,
        "run",
        lambda cmd, **kwargs: subprocess.CompletedProcess(cmd, 0, "", ""),
    )
    umnt = unmount_drive(mount_point=fresh_cache / "drive_ro_mount", cache_dir=fresh_cache, dry_run=False)
    assert umnt["ok"] is True
    assert umnt["rc_socket_unlinked"] is True
    assert not sock_p.exists(), "unmount_drive must unlink mount RC socket"

    # CLI help / argument alignment
    parser = build_parser()
    ns_um = parser.parse_args(["unmount", "--mount-point", str(fresh_cache / "drive_ro_mount"), "--rc-socket", str(sock_p), "--dry-run"])
    assert ns_um.rc_socket == str(sock_p)
    with pytest.raises(SystemExit):
        parser.parse_args(["unmount", "--remote", "foo"])
    with pytest.raises(SystemExit):
        parser.parse_args(["status", "--dry-run"])


def test_bootstrap_remote_custom_oauth_client_json_and_chrome_shim(
    drive_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Custom GCP OAuth JSON writes 0600 rclone.conf with zero argv secret leak and cleans up Chrome xdg-open shim."""
    from lib.drive_archive import build_parser

    fresh_cache = drive_env["root"] / "oauth_client_cache"
    client_json = drive_env["root"] / "fake_oauth_client.json"
    fake_secret = "FAKE_SYNTHETIC_OAUTH_TEST_VALUE_0000"
    client_json.write_text(
        json.dumps(
            {
                "installed": {
                    "client_id": "1234567890-synthetic.apps.googleusercontent.com",
                    "client_secret": fake_secret,
                    "project_id": "synthetic-drive-proj",
                }
            }
        ),
        encoding="utf-8",
    )
    fake_chrome = drive_env["root"] / "fake-google-chrome"
    fake_chrome.write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8")
    os.chmod(fake_chrome, 0o700)

    # Dry-run creates zero files and never leaks client_secret
    dry = bootstrap_rclone_remote(
        cache_dir=fresh_cache,
        oauth_client_json=client_json,
        browser=str(fake_chrome),
        dry_run=True,
    )
    assert dry["ok"] is True
    assert not fresh_cache.exists()
    assert dry["oauth_client_project_id"] == "synthetic-drive-proj"
    assert dry["browser_bin"] == str(fake_chrome)
    assert "reconnect" in dry["cmd"]
    assert "--auto-confirm" in dry["cmd"]
    assert fake_secret not in json.dumps(dry)

    captured: dict[str, object] = {}

    def fake_run(cmd, **kwargs):
        captured["cmd"] = list(cmd)
        run_env = kwargs.get("env") or {}
        path_head = pathlib.Path(str(run_env.get("PATH", "")).split(os.pathsep)[0])
        captured["shim_dir"] = path_head
        shim_file = path_head / "xdg-open"
        captured["shim_exists_during_run"] = shim_file.is_file()
        captured["shim_mode"] = shim_file.stat().st_mode & 0o777 if shim_file.is_file() else 0
        captured["shim_text"] = shim_file.read_text(encoding="utf-8") if shim_file.is_file() else ""
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(subprocess, "run", fake_run)

    live = bootstrap_rclone_remote(
        cache_dir=fresh_cache,
        oauth_client_json=client_json,
        browser=str(fake_chrome),
        dry_run=False,
    )
    assert live["ok"] is True
    assert live["remote_configured"] is True
    assert fake_secret not in json.dumps(live)
    assert all(fake_secret not in tok for tok in captured["cmd"])
    assert captured["shim_exists_during_run"] is True
    assert captured["shim_mode"] == 0o700
    assert str(fake_chrome) in str(captured["shim_text"])
    assert not pathlib.Path(captured["shim_dir"]).exists(), "temporary xdg-open shim must be cleaned up"

    conf_path = pathlib.Path(live["rclone_config"])
    assert (conf_path.stat().st_mode & 0o777) == 0o600
    conf_text = conf_path.read_text(encoding="utf-8")
    assert "client_id = 1234567890-synthetic.apps.googleusercontent.com" in conf_text
    assert f"client_secret = {fake_secret}" in conf_text

    # CLI flags parsed cleanly
    ns = build_parser().parse_args(
        ["bootstrap-remote", "--oauth-client-json", str(client_json), "--browser", str(fake_chrome), "--dry-run"]
    )
    assert ns.oauth_client_json == str(client_json)
    assert ns.browser == str(fake_chrome)


def test_remote_file_info_retries_timeout_without_crashing_archive(
    drive_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """_remote_file_info retries TimeoutExpired and returns None cleanly; archive continues remaining items."""
    import lib.drive_archive as da

    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    sleeps: list[float] = []
    calls = {"n": 0}

    def flaky_run(cmd, **kwargs):
        calls["n"] += 1
        if calls["n"] <= 2:
            raise subprocess.TimeoutExpired(cmd=cmd, timeout=90.0)
        return subprocess.CompletedProcess(cmd, 0, json.dumps({"Path": "a.cram", "Size": 42}), "")

    monkeypatch.setattr(subprocess, "run", flaky_run)
    info = da._remote_file_info(
        "vardictrust_gdrive:clinical-v2-study/prestage/a.cram",
        rclone_bin=str(RCLONE_BIN),
        rclone_config=rclone_conf,
        env=os.environ,
        retries=3,
        retry_backoff_sec=1.5,
        sleep_fn=sleeps.append,
    )
    assert info is not None and info["Size"] == 42
    assert sleeps == [1.5, 3.0]

    # Exhausted timeouts return None rather than raising TimeoutExpired
    sleeps.clear()

    def always_timeout(cmd, **kwargs):
        raise subprocess.TimeoutExpired(cmd=cmd, timeout=90.0)

    monkeypatch.setattr(subprocess, "run", always_timeout)
    assert (
        da._remote_file_info(
            "vardictrust_gdrive:clinical-v2-study/prestage/stuck.cram",
            rclone_bin=str(RCLONE_BIN),
            rclone_config=rclone_conf,
            env=os.environ,
            retries=3,
            retry_backoff_sec=1.0,
            sleep_fn=sleeps.append,
        )
        is None
    )
    assert sleeps == [1.0, 2.0]
    monkeypatch.undo()

    # End-to-end: 1 item's post-upload stat times out (returns None), item 2 still archives cleanly
    b1 = prestage_dir / "static" / "kb" / "timeout_item1.bed"
    b2 = prestage_dir / "static" / "kb" / "healthy_item2.bed"
    b1.parent.mkdir(parents=True, exist_ok=True)
    b1.write_text("chr1\t1\t10\n", encoding="ascii")
    b2.write_text("chr1\t20\t30\n", encoding="ascii")

    manifest_p = drive_env["root"] / "manifest_timeout_cont.json"
    manifest_p.write_text(
        json.dumps(
            {
                "references": {},
                "items": [
                    {"id": "ITEM_TIMEOUT", "pod_id": "P1", "transform_recipe": "STATIC_DOWNLOAD", "post_action": "liftover_bed", "dest": "static/kb/timeout_item1.bed"},
                    {"id": "ITEM_HEALTHY", "pod_id": "P1", "transform_recipe": "STATIC_DOWNLOAD", "post_action": "liftover_bed", "dest": "static/kb/healthy_item2.bed"},
                ],
            }
        ),
        encoding="utf-8",
    )

    orig_remote_info = da._remote_file_info

    def selective_timeout(remote_target: str, **kwargs):
        if remote_target.endswith("timeout_item1.bed"):
            return None
        return orig_remote_info(remote_target, **kwargs)

    monkeypatch.setattr(da, "_remote_file_info", selective_timeout)
    rep = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert [f["id"] for f in rep["failed"]] == ["ITEM_TIMEOUT"]
    assert [a["id"] for a in rep["archived"]] == ["ITEM_HEALTHY"]


def test_archive_preindex_skips_already_uploaded_with_zero_per_file_stats(
    drive_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """archive_pod_items_to_drive uses 1 upfront lsjson -R pre-index and 0 _remote_file_info calls on already-archived items."""
    import lib.drive_archive as da

    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]

    items = []
    for i in range(4):
        p = prestage_dir / "static" / "kb" / f"preidx_{i}.bed"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(f"chr1\t{i*10}\t{i*10+5}\n", encoding="ascii")
        items.append(
            {
                "id": f"PREIDX_{i}",
                "pod_id": "P1",
                "transform_recipe": "STATIC_DOWNLOAD",
                "post_action": "liftover_bed",
                "dest": f"static/kb/preidx_{i}.bed",
            }
        )
    manifest_p = drive_env["root"] / "manifest_preidx.json"
    manifest_p.write_text(json.dumps({"references": {}, "items": items}), encoding="utf-8")

    # Pass 1: upload all 4 items
    rep1 = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rep1["ok"] is True
    assert len(rep1["archived"]) == 4

    # Pass 2: must invoke _list_remote_files_recursive once and _remote_file_info ZERO times
    list_calls = 0
    stat_calls = 0
    orig_list = da._list_remote_files_recursive
    orig_stat = da._remote_file_info

    def spy_list(*args, **kwargs):
        nonlocal list_calls
        list_calls += 1
        return orig_list(*args, **kwargs)

    def spy_stat(*args, **kwargs):
        nonlocal stat_calls
        stat_calls += 1
        return orig_stat(*args, **kwargs)

    monkeypatch.setattr(da, "_list_remote_files_recursive", spy_list)
    monkeypatch.setattr(da, "_remote_file_info", spy_stat)

    rep2 = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rep2["ok"] is True
    assert len(rep2["already_archived"]) == 4
    assert len(rep2["archived"]) == 0
    assert list_calls == 1
    assert stat_calls == 0


def test_rolling_upload_ledger_flock_and_atomic_try_reserve_or_check(
    drive_env: dict[str, pathlib.Path],
) -> None:
    """RollingUploadLedger acquires companion flock lockfile and enforces atomic reserve checks."""
    cache_dir = drive_env["cache_dir"]
    ledger_p = cache_dir / "drive_upload_ledger.jsonl"
    ledger = RollingUploadLedger(ledger_p, max_daily_bytes=100 * (1024**3))
    now = 1_800_000_000.0

    assert ledger.try_reserve_or_check(40 * (1024**3), reserve_bytes=50 * (1024**3), now_epoch=now) is True
    assert ledger.try_reserve_or_check(60 * (1024**3), reserve_bytes=50 * (1024**3), now_epoch=now) is False

    ledger.record_upload(
        "P1_C06D1_QGN1_SampleC_SRR13224712",
        "vardictrust_gdrive:clinical-v2-study/prestage/a1_cram/C06-D1_QGN1_SampleC_SRR13224712.cram",
        40 * (1024**3),
        tier=1,
        now_epoch=now,
    )
    lock_p = ledger_p.with_suffix(ledger_p.suffix + ".lock")
    assert lock_p.exists()
    assert ledger.try_reserve_or_check(10 * (1024**3), reserve_bytes=50 * (1024**3), now_epoch=now) is True
    assert ledger.try_reserve_or_check(11 * (1024**3), reserve_bytes=50 * (1024**3), now_epoch=now) is False


def test_archive_preindex_miss_reprobes_remote_file_info_and_avoids_duplicate_upload(
    drive_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    When a concurrent Modal worker uploads an artifact after preindex_map was snapshotted,
    archive_pod_items_to_drive re-checks _remote_file_info on preindex_map misses and skips upload.
    Real-data provenance: uses git-tracked VarDictJava 172T_S8 CRAM 3.1 + hs38DH contig 1.
    """
    import lib.drive_archive as da

    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    rclone_conf = drive_env["rclone_conf"]
    cram_src, crai_src, ref_fa, m5 = _prepare_real_172t_cram(drive_env["root"] / "midpass_172t")
    dest_cram = prestage_dir / "a1_cram" / "C06-D1_QGN1_SampleC_SRR13224712.cram"
    dest_cram.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(cram_src, dest_cram)
    shutil.copy2(crai_src, pathlib.Path(f"{dest_cram}.crai"))

    # Simulate Modal already having uploaded both files remotely, while preindex_map returns empty (stale snapshot)
    remote_a1 = drive_env["remote_backing"] / DEFAULT_REMOTE_PREFIX / "prestage" / "a1_cram"
    remote_a1.mkdir(parents=True, exist_ok=True)
    shutil.copy2(dest_cram, remote_a1 / dest_cram.name)
    shutil.copy2(pathlib.Path(f"{dest_cram}.crai"), remote_a1 / f"{dest_cram.name}.crai")

    manifest_p = drive_env["root"] / "manifest_midpass.json"
    manifest_p.write_text(
        json.dumps(
            {
                "references": {
                    "GRCh38.d1.vd1": {
                        "fasta_path": str(ref_fa),
                        "expected_sq_md5_subset": {"1": m5},
                    }
                },
                "items": [
                    {
                        "id": "P1_C06D1_QGN1_SampleC_SRR13224712",
                        "pod_id": "P1",
                        "transform_recipe": "SRA_FGUMI_SIMPLEX_CRAM",
                        "dest": "a1_cram/C06-D1_QGN1_SampleC_SRR13224712.cram",
                        "ref_fasta_id": "GRCh38.d1.vd1",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    monkeypatch.setattr(da, "_list_remote_files_recursive", lambda *a, **k: (True, {}))
    stat_calls = 0
    orig_stat = da._remote_file_info

    def spy_stat(*a, **k):
        nonlocal stat_calls
        stat_calls += 1
        return orig_stat(*a, **k)

    monkeypatch.setattr(da, "_remote_file_info", spy_stat)

    rep = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rep["ok"] is True
    assert len(rep["archived"]) == 0
    assert len(rep["already_archived"]) == 1
    assert stat_calls == 2  # .cram + .crai re-checked on stale preindex_map miss


def test_drive_chunk_size_error_classification_pre_file_hook_and_transient_retry(
    drive_env: dict[str, pathlib.Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import lib.drive_archive as da

    # 1. Error classification ordering: daily_quota & oauth_stale strictly before transient
    assert da.classify_rclone_drive_error("", 0) == "ok"
    assert da.classify_rclone_drive_error("googleapi: Error 403: User rate limit exceeded., userRateLimitExceeded", 1) == "daily_quota"
    assert da.classify_rclone_drive_error("Error 403: storageQuotaExceeded (750 GB daily limit)", 1) == "daily_quota"
    assert da.classify_rclone_drive_error("oauth2: cannot fetch token: 400 Bad Request invalid_grant", 1) == "oauth_stale"
    assert da.classify_rclone_drive_error("automated queries ... support.google.com/websearch/answer/86640", 1) == "oauth_stale"
    assert da.classify_rclone_drive_error("googleapi: Error 503: Backend Error, backendError", 1) == "transient"
    assert da.classify_rclone_drive_error("429 rateLimitExceeded", 1) == "transient"
    assert da.classify_rclone_drive_error("permission denied", 1) == "fatal"

    # 2. _is_drive_remote_in_conf enables 64M chunking strictly on `type = drive` remotes
    alias_conf = drive_env["rclone_conf"]
    assert da._is_drive_remote_in_conf(alias_conf, ["copyto", "/tmp/a", f"{DEFAULT_RCLONE_REMOTE}:x/y"]) is False
    drive_conf = drive_env["cache_dir"] / "xdg_config" / "rclone" / "drive_type.conf"
    drive_conf.write_text(f"[{DEFAULT_RCLONE_REMOTE}]\ntype = drive\nscope = drive\n", encoding="utf-8")
    os.chmod(drive_conf, 0o600)
    assert da._is_drive_remote_in_conf(drive_conf, ["copyto", "/tmp/a", f"{DEFAULT_RCLONE_REMOTE}:x/y"]) is True

    # 3. Real 172T_S8 CRAM archive: transient 503 -> backoff + dedupe -> success, and 403 userRateLimitExceeded -> quota cooldown
    cache_dir = drive_env["cache_dir"]
    prestage_dir = drive_env["prestage_dir"]
    cram_p, crai_p, ref_fa, m5 = _prepare_real_172t_cram(drive_env["root"] / "resilience_cram")
    dest_cram = prestage_dir / "a1_cram" / "C06-D1_QGN1_SampleC_SRR13224712.cram"
    dest_cram.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(cram_p, dest_cram)
    shutil.copy2(crai_p, pathlib.Path(f"{dest_cram}.crai"))

    manifest_p = drive_env["root"] / "manifest_resilience.json"
    manifest_p.write_text(
        json.dumps(
            {
                "references": {
                    "GRCh38.d1.vd1": {"fasta_path": str(ref_fa), "expected_sq_md5_subset": {"1": m5}}
                },
                "items": [
                    {
                        "id": "P1_C06D1_QGN1_SampleC_SRR13224712",
                        "pod_id": "P1",
                        "transform_recipe": "SRA_FGUMI_SIMPLEX_CRAM",
                        "dest": "a1_cram/C06-D1_QGN1_SampleC_SRR13224712.cram",
                        "ref_fasta_id": "GRCh38.d1.vd1",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    monkeypatch.setattr(da, "_list_remote_files_recursive", lambda *a, **k: (True, {}))
    monkeypatch.setattr(da, "_remote_file_info", lambda *a, **k: None)

    hook_calls: list[str] = []
    sleeps: list[float] = []
    dedupe_calls: list[list[str]] = []
    copy_attempts = {"n": 0}
    real_subproc_run = subprocess.run

    def spy_subproc(cmd, *a, **kw):
        if isinstance(cmd, list) and "dedupe" in cmd:
            dedupe_calls.append(cmd)
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        return real_subproc_run(cmd, *a, **kw)

    monkeypatch.setattr(da.subprocess, "run", spy_subproc)

    def flaky_rclone(args, **kw):
        copy_attempts["n"] += 1
        if copy_attempts["n"] == 1:
            return da.RcloneRunResult(
                returncode=1,
                ok=False,
                stdout="",
                stderr="googleapi: Error 503: Backend Error, backendError",
                cmd=tuple(args),
                rc_socket_path=cache_dir / "xdg_runtime" / "fake.sock",
                initial_budget=da.solve_study_network_qos(_make_snapshot()),
                final_budget=da.solve_study_network_qos(_make_snapshot()),
                bwlimit_updates=(),
                bytes_transferred=128,
            )
        return da.RcloneRunResult(
            returncode=0,
            ok=True,
            stdout="",
            stderr="",
            cmd=tuple(args),
            rc_socket_path=cache_dir / "xdg_runtime" / "fake.sock",
            initial_budget=da.solve_study_network_qos(_make_snapshot()),
            final_budget=da.solve_study_network_qos(_make_snapshot()),
            bwlimit_updates=(),
            bytes_transferred=1024,
        )

    monkeypatch.setattr(da, "run_rclone_with_live_qos", flaky_rclone)
    rep_ok = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=alias_conf,
        rclone_bin=str(RCLONE_BIN),
        verify_remote=False,
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
        pre_file_transfer_hook=lambda lf, _rt, _sz: hook_calls.append(lf.name),
        per_file_max_attempts=3,
        per_file_retry_backoff_sec=5.0,
        retry_sleep_fn=sleeps.append,
    )
    assert rep_ok["ok"] is True
    assert rep_ok["quota_cooldown_triggered"] is False
    assert sleeps == [5.0]
    assert len(dedupe_calls) == 1
    assert "--dedupe-mode" in dedupe_calls[0]
    assert len(hook_calls) == 3  # attempt 1 + retry attempt 2 on file 1 + attempt 1 on file 2

    # 4. Daily quota 403 userRateLimitExceeded triggers quota_cooldown_triggered & defers without failing
    def quota_rclone(args, **kw):
        return da.RcloneRunResult(
            returncode=1,
            ok=False,
            stdout="",
            stderr="googleapi: Error 403: User rate limit exceeded., userRateLimitExceeded",
            cmd=tuple(args),
            rc_socket_path=cache_dir / "xdg_runtime" / "fake.sock",
            initial_budget=da.solve_study_network_qos(_make_snapshot()),
            final_budget=da.solve_study_network_qos(_make_snapshot()),
            bwlimit_updates=(),
            bytes_transferred=256,
        )

    monkeypatch.setattr(da, "run_rclone_with_live_qos", quota_rclone)
    rep_q = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        rclone_config=alias_conf,
        rclone_bin=str(RCLONE_BIN),
        verify_remote=False,
        qos_probe_fn=lambda: _make_snapshot(),
        ignore_blackout=True,
    )
    assert rep_q["quota_cooldown_triggered"] is True
    assert rep_q["ok"] is True
    assert len(rep_q["deferred_daily_cap"]) == 1
    assert rep_q["deferred_daily_cap"][0]["reason"] == "drive_api_user_rate_limit_exceeded"

    # 5. OAuth stale stderr raises RcloneOAuthHoldError cleanly
    def oauth_rclone(args, **kw):
        return da.RcloneRunResult(
            returncode=1,
            ok=False,
            stdout="",
            stderr="oauth2: cannot fetch token: automated queries support.google.com/websearch/answer/86640",
            cmd=tuple(args),
            rc_socket_path=cache_dir / "xdg_runtime" / "fake.sock",
            initial_budget=da.solve_study_network_qos(_make_snapshot()),
            final_budget=da.solve_study_network_qos(_make_snapshot()),
            bwlimit_updates=(),
            bytes_transferred=0,
        )

    monkeypatch.setattr(da, "run_rclone_with_live_qos", oauth_rclone)
    with pytest.raises(da.RcloneOAuthHoldError):
        archive_pod_items_to_drive(
            pod_id="P1",
            cache_dir=cache_dir,
            manifest_path=manifest_p,
            rclone_config=alias_conf,
            rclone_bin=str(RCLONE_BIN),
            verify_remote=False,
            qos_probe_fn=lambda: _make_snapshot(),
            ignore_blackout=True,
        )


def test_push_pod_cli_exits_rc2_on_any_deferral_or_cooldown_and_128m_large_upload_tmpfs_copy(
    drive_env: dict[str, pathlib.Path], monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    import lib.drive_archive as da

    cache_dir = drive_env["cache_dir"] / "cache_push_rc2"
    cache_dir.mkdir(parents=True, exist_ok=True)

    # 1. Fail-closed push-pod exit code 2 whenever deferred_daily_cap, deferred_tier2_quota,
    #    or quota_cooldown_triggered is truthy (even if ok=True).
    for case_name, overrides, expected_rc in [
        ("deferred_daily_cap", {"ok": True, "deferred_daily_cap": [{"id": "X"}]}, 2),
        ("deferred_tier2_quota", {"ok": True, "deferred_tier2_quota": [{"id": "Y"}]}, 2),
        ("quota_cooldown_triggered", {"ok": True, "quota_cooldown_triggered": True}, 2),
        ("all_clean", {"ok": True, "deferred_daily_cap": [], "deferred_tier2_quota": [], "quota_cooldown_triggered": False}, 0),
        ("hard_failure", {"ok": False, "deferred_daily_cap": [], "deferred_tier2_quota": [], "quota_cooldown_triggered": False}, 1),
    ]:
        payload = {
            "pod_id": "P2",
            "ok": True,
            "deferred_daily_cap": [],
            "deferred_tier2_quota": [],
            "quota_cooldown_triggered": False,
            **overrides,
        }
        monkeypatch.setattr(da, "archive_pod_items_to_drive", lambda **_kw: payload)
        rc = da.main(["push-pod", "--pod", "P2", "--cache-dir", str(cache_dir)])
        assert rc == expected_rc, f"Case {case_name}: expected rc={expected_rc}, got {rc}"
        capsys.readouterr()

    # 2. >= 40 GiB upload uses --drive-chunk-size 128M + per-invocation 0600 tmpfs copy (unlinked after upload)
    assert da.LARGE_UPLOAD_THRESHOLD_BYTES == 40 * (1024**3)
    assert da.LARGE_UPLOAD_DRIVE_CHUNK_SIZE == "128M"
    assert hasattr(da, "_per_invocation_tmpfs_rclone_conf")

    conf_dir = cache_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    ro_conf = conf_dir / "rclone.conf"
    ro_conf.write_text("[vardictrust_gdrive]\ntype = drive\nscope = drive\n", encoding="utf-8")
    os.chmod(ro_conf, 0o400)

    with da._per_invocation_tmpfs_rclone_conf(ro_conf) as inv_conf:
        assert inv_conf != ro_conf
        assert inv_conf.parent == ro_conf.parent
        assert inv_conf.is_file()
        assert (inv_conf.stat().st_mode & 0o777) == 0o600
        assert inv_conf.read_text(encoding="utf-8") == ro_conf.read_text(encoding="utf-8")
        inv_copy_path = inv_conf
    assert not inv_copy_path.exists(), "Per-invocation 0600 tmpfs copy must be unlinked in finally"


def test_run_rclone_with_live_qos_respects_pinned_drain_bwlimit_and_no_128m_bump(
    drive_env: dict[str, pathlib.Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """
    Regression guard:
    1. When --bwlimit 15M (or RCLONE_BWLIMIT=15M) + gentle flags are pinned under
       VARDICTRUST_CLOUD_BURST=1, run_rclone_with_live_qos MUST pass those exact flags
       and MUST NOT overwrite bwlimit to 'off' mid-transfer even when QoS transitions.
    2. archive_pod_items_to_drive MUST preserve caller-pinned 64M chunks on >=40 GiB files
       (while non-drain callers without pinned chunk flags still bump to 128M).
    """
    import lib.drive_archive as da
    from lib.modal_plane0_burst import cloud_unthrottled_qos_probe
    from lib.oci_always_free_drain import _build_bounded_drain_env, build_drain_rclone_args

    cache_dir = drive_env["cache_dir"]
    rclone_conf = drive_env["rclone_conf"]
    monkeypatch.setenv("VARDICTRUST_CLOUD_BURST", "1")

    src_file = drive_env["prestage_dir"] / "drain_pinned_3m.bin"
    src_file.write_bytes(os.urandom(3 * 1024 * 1024))
    remote_dst = f"{DEFAULT_RCLONE_REMOTE}:{DEFAULT_REMOTE_PREFIX}/drain_pinned/drain_pinned_3m.bin"

    # Probe transitions from tier2 (768k:5M) -> cloud_unthrottled (off under VARDICTRUST_CLOUD_BURST=1)
    probe_n = {"n": 0}

    def transitioning_probe() -> MediaQoSSnapshot:
        probe_n["n"] += 1
        if probe_n["n"] == 1:
            return _make_snapshot(is_video_streaming=True, remote_video_count=2)
        return cloud_unthrottled_qos_probe()

    bw_changes: list[tuple[object, dict[str, object]]] = []
    drain_flags = build_drain_rclone_args()
    drain_env = _build_bounded_drain_env(os.environ)

    res = run_rclone_with_live_qos(
        ["copyto", *drain_flags, str(src_file), remote_dst],
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=transitioning_probe,
        qos_poll_sec=0.05,
        hysteresis_sec=0.05,
        ignore_blackout=True,
        on_bwlimit_change=lambda b, r: bw_changes.append((b, r)),
        env=drain_env,
    )
    assert res.ok is True, f"rclone failed: rc={res.returncode} stderr={res.stderr}"
    assert res.cmd[res.cmd.index("--bwlimit") + 1] == "15M"
    assert res.cmd[res.cmd.index("--drive-chunk-size") + 1] == "64M"
    assert res.cmd[res.cmd.index("--drive-upload-cutoff") + 1] == "64M"
    assert res.cmd[res.cmd.index("--tpslimit") + 1] == "2.0"
    assert res.cmd[res.cmd.index("--tpslimit-burst") + 1] == "2"
    assert res.cmd[res.cmd.index("--transfers") + 1] == "1"
    assert res.cmd[res.cmd.index("--max-duration") + 1] == "180m"
    assert "--cutoff-mode=soft" in res.cmd
    assert "off" not in res.cmd
    assert "128M" not in res.cmd
    assert res.bwlimit_updates == (), f"Pinned --bwlimit 15M must never be overwritten by QoS watcher: {res.bwlimit_updates}"
    assert bw_changes == []

    # Env-only pinning (no CLI flags) must also override cloud_burst 'off'/4.0/4 defaults
    remote_dst_env = f"{DEFAULT_RCLONE_REMOTE}:{DEFAULT_REMOTE_PREFIX}/drain_pinned/drain_pinned_env_3m.bin"
    probe_n["n"] = 0
    res_env = run_rclone_with_live_qos(
        ["copyto", str(src_file), remote_dst_env],
        cache_dir=cache_dir,
        rclone_config=rclone_conf,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=transitioning_probe,
        qos_poll_sec=0.05,
        hysteresis_sec=0.05,
        ignore_blackout=True,
        env=drain_env,
    )
    assert res_env.ok is True
    assert res_env.cmd[res_env.cmd.index("--bwlimit") + 1] == "15M"
    assert res_env.cmd[res_env.cmd.index("--tpslimit") + 1] == "2.0"
    assert res_env.cmd[res_env.cmd.index("--tpslimit-burst") + 1] == "2"
    assert res_env.cmd[res_env.cmd.index("--transfers") + 1] == "1"
    assert "off" not in res_env.cmd
    assert res_env.bwlimit_updates == ()

    # Non-drain caller without pinned chunk flags STILL bumps >= threshold files to 128M,
    # whereas drain caller with rclone_flags keeps 64M.
    monkeypatch.setattr(da, "LARGE_UPLOAD_THRESHOLD_BYTES", 1024)
    large_cram = drive_env["prestage_dir"] / "a1_cram" / "large_test.cram"
    large_cram.parent.mkdir(parents=True, exist_ok=True)
    large_cram.write_bytes(b"X" * 4096)
    pathlib.Path(f"{large_cram}.crai").write_bytes(b"Y" * 128)
    mf = {
        "schema_version": "1",
        "references": {},
        "items": [
            {
                "id": "LARGE_TEST_ITEM",
                "pod_id": "P1",
                "transform_recipe": "SRA_STREAM_BWA_CRAM",
                "dest": "a1_cram/large_test.cram",
            }
        ],
    }
    mf_p = cache_dir / "manifest_large_chunk.json"
    mf_p.write_text(json.dumps(mf), encoding="utf-8")

    seen_calls: list[tuple[list[str], dict[str, str]]] = []

    def _rec_rclone(args, **kw):
        seen_calls.append((list(args), dict(kw.get("env") or {})))
        return da.RcloneRunResult(
            returncode=0,
            ok=True,
            stdout="",
            stderr="",
            cmd=tuple(args),
            rc_socket_path=cache_dir / "xdg_runtime" / "fake.sock",
            initial_budget=da.solve_study_network_qos(cloud_unthrottled_qos_probe()),
            final_budget=da.solve_study_network_qos(cloud_unthrottled_qos_probe()),
            bwlimit_updates=(),
            bytes_transferred=4096,
        )

    monkeypatch.setattr(da, "_list_remote_files_recursive", lambda *_a, **_kw: (True, {}))
    monkeypatch.setattr(da, "_remote_file_info", lambda *_a, **_kw: None)
    monkeypatch.setattr(da, "run_rclone_with_live_qos", _rec_rclone)

    # 1) Non-drain: bumps to 128M
    rep_non_drain = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=mf_p,
        rclone_config=rclone_conf,
        verify_remote=False,
        qos_probe_fn=cloud_unthrottled_qos_probe,
        ignore_blackout=True,
    )
    assert rep_non_drain["ok"] is True
    nd_args, nd_env = next(pair for pair in seen_calls if str(large_cram) in pair[0])
    assert nd_args[nd_args.index("--drive-chunk-size") + 1] == "128M"
    assert nd_args[nd_args.index("--drive-upload-cutoff") + 1] == "128M"
    assert nd_env["RCLONE_DRIVE_CHUNK_SIZE"] == "128M"

    # 2) Drain with gentle flags: stays at 64M + 15M bwlimit
    seen_calls.clear()
    rep_drain = archive_pod_items_to_drive(
        pod_id="P1",
        cache_dir=cache_dir,
        manifest_path=mf_p,
        rclone_config=rclone_conf,
        verify_remote=False,
        qos_probe_fn=cloud_unthrottled_qos_probe,
        ignore_blackout=True,
        env=drain_env,
        rclone_flags=drain_flags,
    )
    assert rep_drain["ok"] is True
    d_args, d_env = next(pair for pair in seen_calls if str(large_cram) in pair[0])
    assert d_args[d_args.index("--drive-chunk-size") + 1] == "64M"
    assert d_args[d_args.index("--drive-upload-cutoff") + 1] == "64M"
    assert d_args[d_args.index("--bwlimit") + 1] == "15M"
    assert "128M" not in d_args
    assert d_env["RCLONE_DRIVE_CHUNK_SIZE"] == "64M"
    assert d_env["RCLONE_DRIVE_UPLOAD_CUTOFF"] == "64M"







