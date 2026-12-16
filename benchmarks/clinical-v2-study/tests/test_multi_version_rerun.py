#!/usr/bin/env python3
"""
Red-Green TDD suite for Task R3:
1. Drive-first `materialize_pod` (restoring prepped pod items + missing P0 prepped refs
   from Drive before `run_conveyor_worker` -> 0 re-prep CPU on real 172T_S8 CRAM 3.1 +
   real `rclone v1.76.0` local-alias remote).
2. Push-before-unlink `evict_pod`:
   - Fail-closed `RuntimeError` with ZERO unlinks when `drive_archive="on"` and any
     Tier-1 remote verification fails (or remote is unconfigured / daily cap hit).
   - Successful Tier-1 push + verify before unlink when `rclone about` defers Tier-2
     on `< 3.2 TiB` free space.
3. Multi-version `caller_arms.py`:
   - `engine_tag` isolation under `$STUDY_CACHE_DIR/runs/<engine_tag>/{calls,stats,results,checkpoint_ledger.jsonl}`.
   - `arms_filter` candidate filtering (`Arm_B1,Arm_B2,Arm_B2_cal` skips `Arm_A` / `Arm_SoC`).
   - Future preset auto-routing (`rna`, `crispr`, `umi-duplex`, `germline`, `somatic`) when
     present in `available_presets` while preserving BED8 / `-i` / non-amplicon guards.
   - `seed_baseline_summaries` reusing frozen `Arm_A` / `Arm_SoC` summaries into candidate
     `runs/<engine_tag>/results/` without touching candidate arms, feeding `precompute_claim_shard`.
4. `reproduce_study.sh` multi-version CLI flags & lock-free `--stage drive-sync`:
   - Strict allowlist / regex validation & anti-injection (`rc=2`) on `--engine-tag`,
     `--arms`, `--baseline-results-dir`, `--drive-archive`, `--rclone-remote`, `--vardictrust-bin`.
   - Candidate dry-run with `--bootstrap --engine-tag v2.0.0-rc1 --arms ... --baseline-results-dir ... --vardictrust-bin ...`.
   - LIVE lock-free `--stage drive-sync` executing cleanly while `study_compute.lock` is
     exclusively held (simulating live `Plane 0`), backing up finalized non-`.part` prepped
     items + VDB `refseq` + `goldens/` + `runs/<engine_tag>/` while excluding `.part*`/`.tmp*`.
"""

from __future__ import annotations

import fcntl
import gzip
import json
import os
import pathlib
import subprocess
import uuid
from typing import Any
from unittest import mock

import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
RCLONE_BIN = STUDY_CACHE_DIR / "conda-cli" / "bin" / "rclone"
SAMTOOLS_BIN = STUDY_CACHE_DIR / "conda-cli" / "bin" / "samtools"
READONLY_BIN = pathlib.Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")
MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"
MATRIX_PATH = STUDY_DIR / "config" / "claims_72_matrix.tsv"
REPRODUCE_SH = STUDY_DIR / "reproduce_study.sh"
S7_BED = REPO_ROOT / "harness" / "slices" / "s7.bed"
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
    MediaQoSSnapshot,
    _verify_post_action_outputs,
    extract_sq_m5_map,
    validate_cram_or_bam,
)
from lib.caller_arms import (  # noqa: E402
    build_arm_invocations,
    build_l0_multibam_invocation,
    resolve_run_layout,
    seed_baseline_summaries,
)
from lib.cohort_stager import (  # noqa: E402
    evict_pod,
    load_claims_matrix,
    materialize_pod,
    record_pod_completed,
    record_pod_harvested,
    resolve_cohort_items,
)
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    DriveQuotaInfo,
    archive_pod_items_to_drive,
)
from lib.resource_governor import CheckpointLedger  # noqa: E402
from lib.run_claim_shard import precompute_claim_shard  # noqa: E402


def _idle_snapshot() -> MediaQoSSnapshot:
    return MediaQoSSnapshot(
        state_fresh=True,
        state_age_sec=1.0,
        minimal_mode_active=False,
        is_video_streaming=False,
        audio_only_abs_excluded=False,
        remote_video_count=0,
        local_video_count=0,
        livetv_count=0,
        high_bitrate_4k_count=0,
        video_transcode_count=0,
        teamviewer_active=False,
        load_1min=1.0,
        load_shed_applied=False,
        domain_backup_saturated=False,
        domain_backup_util_pct=0.0,
        domain_backup_total_mb_s=0.0,
        backup_or_maintenance_lock_active=False,
        in_maintenance_blackout=False,
    )


@pytest.fixture
def rerun_drive_env(tmp_path: pathlib.Path) -> dict[str, pathlib.Path]:
    """Isolated study cache + local-alias rclone remote (chmod 0600) under /mnt/media_backups."""
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        root = resolved / "r3"
    else:
        root = STUDY_CACHE_DIR / "tmp" / f"pytest_r3_{uuid.uuid4().hex[:8]}"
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


def _prepare_real_172t_cram_and_ref(
    prestage_dir: pathlib.Path,
) -> tuple[pathlib.Path, pathlib.Path, pathlib.Path, dict[str, str]]:
    """
    Build real CRAM 3.1 + .crai from VarDictJava 172T_S8.bam reheadered onto contig 1 of
    VarDictJava/testdata/fastas/hs38DH.fa, plus gunzip_faidx P0 reference (.fa.gz + .fa + .fai).
    """
    assert SAMTOOLS_BIN.is_file(), f"Missing samtools: {SAMTOOLS_BIN}"
    assert VARDICTJAVA_172T_BAM.is_file(), f"Missing VarDictJava BAM: {VARDICTJAVA_172T_BAM}"
    assert VARDICTJAVA_HS38DH_FA.is_file(), f"Missing VarDictJava FASTA: {VARDICTJAVA_HS38DH_FA}"

    # P0 gunzip_faidx reference under prestage/static/refs/
    ref_dir = prestage_dir / "static" / "refs"
    ref_dir.mkdir(parents=True, exist_ok=True)
    ref_fa = ref_dir / "hs38DH_mini.fa"
    ref_fa_gz = ref_dir / "hs38DH_mini.fa.gz"
    with open(ref_fa, "wb") as fh:
        subprocess.check_call([str(SAMTOOLS_BIN), "faidx", str(VARDICTJAVA_HS38DH_FA), "1"], stdout=fh)
    with gzip.open(ref_fa_gz, "wb") as gz:
        gz.write(ref_fa.read_bytes())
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
    assert len(kept) >= 100

    # P3 real CRAM 3.1 + .crai under prestage/pods/P3/
    p3_dir = prestage_dir / "pods" / "P3"
    p3_dir.mkdir(parents=True, exist_ok=True)
    sam_tmp = p3_dir / "172T_S8.reheader.sam"
    sam_tmp.write_text("\n".join(hdr_lines + kept) + "\n", encoding="utf-8")
    cram_path = p3_dir / "172T_S8.cram"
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
    assert cram_path.is_file() and cram_path.stat().st_size > 0
    assert crai_path.is_file() and crai_path.stat().st_size > 0

    sq_m5 = extract_sq_m5_map(cram_path)
    assert sq_m5.get("1") == m5_contig_1
    return ref_fa_gz, cram_path, crai_path, {"1": m5_contig_1}


def _run_reproduce(
    args: list[str],
    *,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        ["bash", str(REPRODUCE_SH), *args],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def _write_summary_tsv(path: pathlib.Path, *, arm_tp: int = 950, arm_fp: int = 10) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    total = 1000
    fn = total - arm_tp
    q_total = arm_tp + arm_fp
    rec = arm_tp / total
    prec = arm_tp / q_total
    f1 = 2 * rec * prec / (rec + prec)
    path.write_text(
        "##aardvark_version 1.3.0\n"
        "comparison\tregion_label\tvariant_type\ttruth_total\ttruth_tp\ttruth_fn\t"
        "query_total\tquery_tp\tquery_fp\tmetric_recall\tmetric_precision\tmetric_f1\n"
        f"GT\tALL\tALL\t{total}\t{arm_tp}\t{fn}\t{q_total}\t{arm_tp}\t{arm_fp}\t"
        f"{rec:.4f}\t{prec:.4f}\t{f1:.4f}\n",
        encoding="utf-8",
    )


# ---------------------------------------------------------------------------
# 1. Drive-first materialize_pod (restores P0 prepped refs + pod CRAM, 0 re-prep)
# ---------------------------------------------------------------------------


def test_materialize_pod_drive_first_restores_p0_ref_and_p3_cram_zero_conveyor(
    rerun_drive_env: dict[str, pathlib.Path],
) -> None:
    assert RCLONE_BIN.is_file(), f"Missing rclone: {RCLONE_BIN}"
    cache_dir = rerun_drive_env["cache_dir"]
    prestage_dir = rerun_drive_env["prestage_dir"]

    ref_fa_gz, cram_path, crai_path, sq_m5 = _prepare_real_172t_cram_and_ref(prestage_dir)
    ref_fa = prestage_dir / "static" / "refs" / "hs38DH_mini.fa"
    ref_fai = pathlib.Path(f"{ref_fa}.fai")

    manifest_obj = {
        "schema_version": 2,
        "prebake_pods": ["P0", "P1"],
        "references": {
            "hs38DH_mini": {
                "fasta_path": str(ref_fa),
                "expected_sq_md5_subset": sq_m5,
            }
        },
        "items": [
            {
                "id": "P0_HS38DH_GUNZIP_FAIDX",
                "dataset_id": "STATIC",
                "pod_id": "P0",
                "retain_until_pod": "PERMANENT",
                "transform_recipe": "STATIC_DOWNLOAD",
                "post_action": "gunzip_faidx",
                "dest": "static/refs/hs38DH_mini.fa.gz",
                "est_dest_bytes": ref_fa_gz.stat().st_size,
                "est_tmp_bytes": 0,
            },
            {
                "id": "P3_172T_TIER1_CRAM",
                "dataset_id": "C08-D2",
                "pod_id": "P3",
                "retain_until_pod": "P3",
                "ref_fasta_id": "hs38DH_mini",
                "transform_recipe": "SRA_STREAM_BWA_CRAM",
                "dest": "pods/P3/172T_S8.cram",
                "est_dest_bytes": cram_path.stat().st_size,
                "est_tmp_bytes": 0,
            },
        ],
    }
    manifest_p = cache_dir / "tmp" / "r3_drive_manifest.json"
    manifest_p.parent.mkdir(parents=True, exist_ok=True)
    manifest_p.write_text(json.dumps(manifest_obj), encoding="utf-8")

    # Archive both P0 prepped ref + P3 prepped CRAM to local-alias Drive remote
    push_rep = archive_pod_items_to_drive(
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        remote=DEFAULT_RCLONE_REMOTE,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=_idle_snapshot,
        ignore_blackout=True,
    )
    assert push_rep["ok"] is True
    assert len(push_rep["archived"]) == 2

    # Wipe BOTH local P0 prepped ref (+ .fa + .fai) and P3 CRAM (+ .crai)
    for p in (ref_fa_gz, ref_fa, ref_fai, cram_path, crai_path):
        p.unlink()
        assert not p.exists()

    # materialize_pod("P3", ..., drive_archive="on") MUST restore BOTH P0 ref AND P3 CRAM
    # from Drive WITHOUT invoking run_conveyor_worker (0 re-prep CPU!)
    with mock.patch("lib.cohort_stager.run_conveyor_worker") as mock_worker:
        pm = materialize_pod(
            "P3",
            cache_dir,
            manifest_path=manifest_p,
            dry_run=False,
            drive_archive="on",
            rclone_remote=DEFAULT_RCLONE_REMOTE,
            rclone_bin=str(RCLONE_BIN),
            qos_probe_fn=_idle_snapshot,
        )
        assert pm.pod_id == "P3"
        assert pm.dry_run is False
        mock_worker.assert_not_called()

    # Verify restored P0 post_action outputs AND restored P3 CRAM @SQ M5
    pa_ok, pa_msg = _verify_post_action_outputs(
        ref_fa_gz,
        manifest_obj["items"][0],
        references=manifest_obj["references"],
        study_cache_root=cache_dir,
        prestage_dir=prestage_dir,
    )
    assert pa_ok, f"Restored P0 gunzip_faidx invalid: {pa_msg}"
    ok_cram, msg_cram = validate_cram_or_bam(cram_path, expected_sq_md5=sq_m5, min_mapped_reads=1)
    assert ok_cram, f"Restored P3 CRAM invalid: {msg_cram}"

    # Invalid drive_archive mode rejected fail-closed
    with pytest.raises(ValueError, match="drive_archive"):
        materialize_pod("P3", cache_dir, manifest_path=manifest_p, dry_run=True, drive_archive="bogus")  # type: ignore[arg-type]

    # Missing remote config: drive_archive="on" fails closed, "auto" skips Drive & delegates to conveyor
    unconf_cache = rerun_drive_env["root"] / "unconfigured_cache"
    unconf_cache.mkdir(parents=True, exist_ok=True)
    with pytest.raises(RuntimeError, match="rclone"):
        materialize_pod("P3", unconf_cache, manifest_path=manifest_p, dry_run=False, drive_archive="on")

    with mock.patch("lib.cohort_stager.run_conveyor_worker") as mock_worker_auto:
        mock_worker_auto.return_value = {"state": "COMPLETED", "completed": 1, "skipped": 0, "failed": 0}
        materialize_pod("P3", unconf_cache, manifest_path=manifest_p, dry_run=False, drive_archive="auto")
        mock_worker_auto.assert_called_once()


# ---------------------------------------------------------------------------
# 2. Push-before-unlink evict_pod (fail-closed Tier-1 verify + Tier-2 quota)
# ---------------------------------------------------------------------------


def test_evict_pod_drive_archive_fail_closed_zero_unlinks_and_push_before_unlink(
    rerun_drive_env: dict[str, pathlib.Path],
) -> None:
    assert RCLONE_BIN.is_file(), f"Missing rclone: {RCLONE_BIN}"
    cache_dir = rerun_drive_env["cache_dir"]
    prestage_dir = rerun_drive_env["prestage_dir"]
    remote_backing = rerun_drive_env["remote_backing"]

    _, cram_path, crai_path, sq_m5 = _prepare_real_172t_cram_and_ref(prestage_dir)
    # Create a Tier-2 PER_CONTIG_HTTPS_CRAM sibling in P3
    t2_cram = prestage_dir / "pods" / "P3" / "wgs_tier2.cram"
    t2_crai = pathlib.Path(f"{t2_cram}.crai")
    t2_cram.write_bytes(cram_path.read_bytes())
    t2_crai.write_bytes(crai_path.read_bytes())

    manifest_obj = {
        "schema_version": 2,
        "prebake_pods": ["P0", "P1"],
        "references": {"hs38DH_mini": {"expected_sq_md5_subset": sq_m5}},
        "items": [
            {
                "id": "P3_TIER1_SRA_CRAM",
                "dataset_id": "C08-D2",
                "pod_id": "P3",
                "retain_until_pod": "P3",
                "ref_fasta_id": "hs38DH_mini",
                "transform_recipe": "SRA_STREAM_BWA_CRAM",
                "dest": "pods/P3/172T_S8.cram",
                "est_dest_bytes": cram_path.stat().st_size,
                "est_tmp_bytes": 0,
            },
            {
                "id": "P3_TIER2_WGS_CRAM",
                "dataset_id": "C01-D1",
                "pod_id": "P3",
                "retain_until_pod": "P3",
                "ref_fasta_id": "hs38DH_mini",
                "transform_recipe": "PER_CONTIG_HTTPS_CRAM",
                "dest": "pods/P3/wgs_tier2.cram",
                "est_dest_bytes": t2_cram.stat().st_size,
                "est_tmp_bytes": 0,
            },
        ],
    }
    manifest_p = cache_dir / "tmp" / "r3_evict_manifest.json"
    manifest_p.parent.mkdir(parents=True, exist_ok=True)
    manifest_p.write_text(json.dumps(manifest_obj), encoding="utf-8")

    ledger = CheckpointLedger(cache_dir / "tmp" / "r3_evict_ledger.jsonl")
    record_pod_completed(ledger, "P3")
    record_pod_harvested(ledger, "P3")

    # (a) Fail-closed when drive_archive="on" and Tier-1 remote verification fails -> ZERO unlinks!
    with mock.patch("lib.cohort_stager.archive_pod_items_to_drive") as mock_arch:
        mock_arch.return_value = {
            "ok": False,
            "archived": [],
            "already_archived": [],
            "skipped_partial": [],
            "deferred_tier2_quota": [],
            "deferred_daily_cap": [],
            "failed": [{"id": "P3_TIER1_SRA_CRAM", "tier": 1, "reason": "remote size mismatch"}],
            "tier1_failed_count": 1,
        }
        with pytest.raises(RuntimeError, match="Tier-1"):
            evict_pod(
                "P3",
                cache_dir,
                ledger,
                manifest_path=manifest_p,
                drive_archive="on",
                rclone_remote=DEFAULT_RCLONE_REMOTE,
            )
    # ZERO local files may be unlinked after fail-closed refusal
    assert cram_path.is_file() and crai_path.is_file()
    assert t2_cram.is_file() and t2_crai.is_file()

    # (b) Real push-before-unlink with < 3.2 TiB free Drive quota:
    #     Tier-1 archives & verifies on remote; Tier-2 defers cleanly without blocking eviction.
    limited_quota = DriveQuotaInfo(
        remote=DEFAULT_RCLONE_REMOTE,
        total_bytes=2000 * (1024**3),
        used_bytes=200 * (1024**3),
        free_bytes=1800 * (1024**3),
        trashed_bytes=0,
        other_bytes=0,
        tier2_eligible=False,
        raw={"free": 1800 * (1024**3)},
    )
    evicted = evict_pod(
        "P3",
        cache_dir,
        ledger,
        manifest_path=manifest_p,
        drive_archive="on",
        rclone_remote=DEFAULT_RCLONE_REMOTE,
        rclone_bin=str(RCLONE_BIN),
        quota_probe_fn=lambda: limited_quota,
        qos_probe_fn=_idle_snapshot,
    )
    assert cram_path in evicted and crai_path in evicted
    assert t2_cram in evicted and t2_crai in evicted
    assert not cram_path.exists() and not t2_cram.exists()

    # Confirm Tier-1 CRAM + .crai are durably present in remote Drive backing store,
    # while Tier-2 was deferred due to 1.8 TiB < 3.2 TiB quota!
    rem_t1_cram = remote_backing / DEFAULT_REMOTE_PREFIX / "prestage" / "pods" / "P3" / "172T_S8.cram"
    rem_t1_crai = remote_backing / DEFAULT_REMOTE_PREFIX / "prestage" / "pods" / "P3" / "172T_S8.cram.crai"
    rem_t2_cram = remote_backing / DEFAULT_REMOTE_PREFIX / "prestage" / "pods" / "P3" / "wgs_tier2.cram"
    assert rem_t1_cram.is_file() and rem_t1_cram.stat().st_size > 0
    assert rem_t1_crai.is_file() and rem_t1_crai.stat().st_size > 0
    assert not rem_t2_cram.exists()


# ---------------------------------------------------------------------------
# 3. caller_arms.py: engine_tag, arms_filter, available_presets, seed_baseline_summaries
# ---------------------------------------------------------------------------


def test_caller_arms_multi_version_isolation_filter_presets_and_baseline_seeding(
    rerun_drive_env: dict[str, pathlib.Path],
) -> None:
    cache_dir = rerun_drive_env["cache_dir"]
    live_manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    rows = {r.dataset_id: r for r in load_claims_matrix(MATRIX_PATH)}
    refs = live_manifest["references"]

    # (a) Isolated run layout under runs/<engine_tag>/
    layout = resolve_run_layout(cache_dir, engine_tag="v2.0.0-rc1")
    assert layout["run_root"] == cache_dir / "runs" / "v2.0.0-rc1"
    assert layout["calls_dir"] == cache_dir / "runs" / "v2.0.0-rc1" / "calls"
    assert layout["stats_dir"] == cache_dir / "runs" / "v2.0.0-rc1" / "stats"
    assert layout["results_dir"] == cache_dir / "runs" / "v2.0.0-rc1" / "results"
    assert layout["ledger_path"] == cache_dir / "runs" / "v2.0.0-rc1" / "checkpoint_ledger.jsonl"

    for bad_tag in ("../escape", "v2/rc1", "v2;id", ""):
        if bad_tag == "":
            assert resolve_run_layout(cache_dir, engine_tag=None)["run_root"] == cache_dir
        else:
            with pytest.raises(ValueError, match="engine_tag"):
                resolve_run_layout(cache_dir, engine_tag=bad_tag)

    # (b) arms_filter isolates candidate arms & output paths under runs/v2.0.0-rc1/
    c01_items = resolve_cohort_items(rows["C01-D1"], live_manifest)[:1]
    filtered_invs = build_arm_invocations(
        rows["C01-D1"],
        c01_items,
        READONLY_BIN,
        cache_dir,
        refs,
        engine_tag="v2.0.0-rc1",
        arms_filter=["Arm_B1", "Arm_B2", "Arm_B2_cal"],
    )
    assert [inv.arm_id for inv in filtered_invs] == ["Arm_B1", "Arm_B2", "Arm_B2_cal"]
    for inv in filtered_invs:
        assert str(inv.out_path).startswith(str(cache_dir / "runs" / "v2.0.0-rc1" / "calls" / "C01-D1"))
        assert str(inv.stats_json_path).startswith(str(cache_dir / "runs" / "v2.0.0-rc1" / "stats" / "C01-D1"))

    # CSV string & Arm_SoC group filter support
    soc_invs = build_arm_invocations(
        rows["C01-D1"],
        c01_items,
        READONLY_BIN,
        cache_dir,
        refs,
        engine_tag="v2.0.0-rc1",
        arms_filter="Arm_A,Arm_SoC",
    )
    assert [inv.arm_id for inv in soc_invs] == ["Arm_A", "Arm_SoC_published"]

    # L0 multi-BAM also honors engine_tag
    c03_giab = [
        it for it in resolve_cohort_items(rows["C03-D1"], live_manifest)
        if it.get("ref_fasta_id") == "GRCh38_GIABv3" and "_T_" in it["id"]
    ]
    c11_onso = [
        it for it in resolve_cohort_items(rows["C11-D1"], live_manifest)
        if "_T_" in it["id"]
    ]
    l0_inv = build_l0_multibam_invocation(
        [c03_giab[0], c11_onso[0]],
        READONLY_BIN,
        cache_dir,
        refs,
        region="chr20:1-64444167",
        engine_tag="v2.0.0-rc1",
    )
    assert str(l0_inv.out_path).startswith(str(cache_dir / "runs" / "v2.0.0-rc1" / "calls"))

    # (c) Future preset auto-routing when present in available_presets
    future_presets = [
        "wgs",
        "wes",
        "amplicon",
        "ctdna",
        "hifi",
        "ont",
        "rna",
        "crispr",
        "umi-duplex",
        "germline",
        "somatic",
    ]
    expected_preset_by_ds = {
        "C09-D1": "crispr",
        "HPC-7": "crispr",
        "C10-D1": "rna",
        "C17-D1": "rna",
        "C13-D1": "umi-duplex",
        "C01-D1": "germline",
        "C02-D1": "germline",
        "C03-D1": "somatic",
        "C04-D1": "somatic",
    }
    for ds_id, exp_preset in expected_preset_by_ds.items():
        aln_items = [
            it for it in resolve_cohort_items(rows[ds_id], live_manifest)
            if str(it.get("dest", "")).endswith((".bam", ".cram"))
        ][:2]
        invs = build_arm_invocations(
            rows[ds_id],
            aln_items,
            READONLY_BIN,
            cache_dir,
            refs,
            engine_tag="v2.0.0-rc1",
            arms_filter=["Arm_B2"],
            available_presets=future_presets,
            include_subarms=False,
        )
        assert len(invs) >= 1
        for inv in invs:
            assert "--preset" in inv.argv, f"{ds_id} missing --preset in {inv.argv}"
            actual = inv.argv[inv.argv.index("--preset") + 1]
            assert actual == exp_preset, f"{ds_id}: expected --preset {exp_preset}, got {actual}"
            if ds_id == "C10-D1":
                assert "-i" in inv.argv
                assert "--tbi" not in inv.argv and "--csi" not in inv.argv

    # Non-BED8 C06-D4 MOESM10 STILL never gets --preset amplicon / -a / -sp even with future_presets
    prjna_one = [
        it for it in resolve_cohort_items(rows["C06-D4"], live_manifest)
        if str(it.get("dest", "")).startswith("a1_cram/C06-D4_MPN_SRR154615")
    ][:1]
    c06_invs = build_arm_invocations(
        rows["C06-D4"],
        prjna_one,
        READONLY_BIN,
        cache_dir,
        refs,
        arms_filter=["Arm_B2"],
        available_presets=future_presets,
        include_subarms=False,
    )
    assert len(c06_invs) == 1
    assert "--preset" not in c06_invs[0].argv
    assert "-a" not in c06_invs[0].argv and "-sp" not in c06_invs[0].argv

    # (d) seed_baseline_summaries reuses Arm_A & Arm_SoC only, leaving candidate Arm_B1/B2 fresh
    base_res = cache_dir / "runs" / "v1.3.0-baseline" / "results"
    cand_res = cache_dir / "runs" / "v2.0.0-rc1" / "results"
    _write_summary_tsv(base_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_A.summary.tsv", arm_tp=940, arm_fp=20)
    _write_summary_tsv(base_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_SoC_published.summary.tsv", arm_tp=975, arm_fp=8)
    _write_summary_tsv(base_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_B1.summary.tsv", arm_tp=960, arm_fp=12)
    _write_summary_tsv(base_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_B2.summary.tsv", arm_tp=965, arm_fp=10)

    # Fresh candidate Arm_B1 result already exists -> must NOT be overwritten
    _write_summary_tsv(cand_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_B1.summary.tsv", arm_tp=990, arm_fp=3)

    seed_rep = seed_baseline_summaries(base_res, cand_res)
    assert seed_rep["seeded_count"] == 2
    assert (cand_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_A.summary.tsv").is_file()
    assert (cand_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_SoC_published.summary.tsv").is_file()
    assert not (cand_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_B2.summary.tsv").exists()
    assert "990" in (cand_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_B1.summary.tsv").read_text(encoding="utf-8")

    # Downstream precompute_claim_shard reads BOTH seeded Arm_A/Arm_SoC AND fresh candidate Arm_B1
    digest = precompute_claim_shard("C01", cand_res, cache_dir)
    assert digest.is_file()
    receipt = json.loads((cache_dir / "shards" / "C01_shard.json").read_text(encoding="utf-8"))
    assert receipt["aardvark_tsvs_read"] == 3


# ---------------------------------------------------------------------------
# 4. reproduce_study.sh: multi-version flags, strict regex guards, & lock-free drive-sync
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_args",
    [
        ["--engine-tag", "../evil", "--stage", "pilot-pods", "--dry-run"],
        ["--engine-tag", "v2;id", "--stage", "pilot-pods", "--dry-run"],
        ["--engine-tag", "$(id)", "--stage", "pilot-pods", "--dry-run"],
        ["--arms", "Arm_B1;id", "--stage", "pilot-pods", "--dry-run"],
        ["--arms", "Arm_B1,", "--stage", "pilot-pods", "--dry-run"],
        ["--arms", "not_an_arm", "--stage", "pilot-pods", "--dry-run"],
        ["--baseline-results-dir", "/tmp/outside_media", "--stage", "pilot-pods", "--dry-run"],
        ["--baseline-results-dir", "/mnt/media_backups/a/../b", "--stage", "pilot-pods", "--dry-run"],
        ["--drive-archive=bogus", "--stage", "drive-sync", "--dry-run"],
        ["--drive-archive", "on;id", "--stage", "drive-sync", "--dry-run"],
        ["--rclone-remote", "bad:remote", "--stage", "drive-sync", "--dry-run"],
        ["--rclone-remote", "rem;id", "--stage", "drive-sync", "--dry-run"],
        ["--vardictrust-bin", "relative/vardictrust", "--stage", "pilot-pods", "--dry-run"],
        ["--vardictrust-bin", "/mnt/media_backups/a/../b", "--stage", "pilot-pods", "--dry-run"],
        ["--vardictrust-bin", "/usr/bin/vt;id", "--stage", "pilot-pods", "--dry-run"],
    ],
)
def test_reproduce_study_sh_rejects_invalid_r3_flags_and_injections(
    rerun_drive_env: dict[str, pathlib.Path],
    bad_args: list[str],
) -> None:
    cache_dir = rerun_drive_env["cache_dir"]
    res = _run_reproduce([*bad_args, "--cache-dir", str(cache_dir)])
    assert res.returncode == 2, f"Expected rc=2 for {bad_args}, got rc={res.returncode} stderr={res.stderr}"


def test_reproduce_study_sh_candidate_rerun_dry_run_and_lock_free_drive_sync(
    rerun_drive_env: dict[str, pathlib.Path],
) -> None:
    assert RCLONE_BIN.is_file(), f"Missing rclone: {RCLONE_BIN}"
    cache_dir = rerun_drive_env["cache_dir"]
    prestage_dir = rerun_drive_env["prestage_dir"]
    remote_backing = rerun_drive_env["remote_backing"]

    baseline_dir = cache_dir / "runs" / "v1.3.0-baseline" / "results"
    baseline_dir.mkdir(parents=True, exist_ok=True)
    cand_bin = rerun_drive_env["root"] / "vardictrust-v2.0.0-rc1"
    cand_bin.write_text("#!/usr/bin/env bash\necho 'vardictrust 2.0.0-rc1'\n", encoding="utf-8")
    cand_bin.chmod(0o755)

    # (a) Candidate rerun dry-run: isolated runs/v2.0.0-rc1/, --allow-detached-bin, arms, drive flags
    dry = _run_reproduce(
        [
            "--bootstrap",
            "--stage",
            "compute-pod",
            "--pod",
            "P1",
            "--engine-tag",
            "v2.0.0-rc1",
            "--arms",
            "Arm_B1,Arm_B2,Arm_B2_cal",
            "--baseline-results-dir",
            str(baseline_dir),
            "--vardictrust-bin",
            str(cand_bin),
            "--drive-archive=auto",
            "--rclone-remote",
            DEFAULT_RCLONE_REMOTE,
            "--cache-dir",
            str(cache_dir),
            "--dry-run",
        ]
    )
    assert dry.returncode == 0, f"stderr={dry.stderr}\nstdout={dry.stdout}"
    assert "--allow-detached-bin" in dry.stdout
    assert "runs/v2.0.0-rc1/results" in dry.stdout
    assert "Arm_B1,Arm_B2,Arm_B2_cal" in dry.stdout
    assert str(cand_bin) in dry.stdout
    assert not (cache_dir / "study_compute.lock").exists()

    # Evict-pod dry-run uses isolated runs/v2.0.0-rc1/checkpoint_ledger.jsonl & drive_archive
    evict_dry = _run_reproduce(
        [
            "--stage",
            "evict-pod",
            "--pod",
            "P3",
            "--engine-tag",
            "v2.0.0-rc1",
            "--drive-archive=on",
            "--rclone-remote",
            DEFAULT_RCLONE_REMOTE,
            "--cache-dir",
            str(cache_dir),
            "--dry-run",
        ]
    )
    assert evict_dry.returncode == 0, f"stderr={evict_dry.stderr}\nstdout={evict_dry.stdout}"
    assert "runs/v2.0.0-rc1/checkpoint_ledger.jsonl" in evict_dry.stdout
    assert "vardictrust_gdrive" in evict_dry.stdout

    # (b) LIVE lock-free --stage drive-sync running ALONGSIDE held study_compute.lock!
    # Populate finalized VDB refseq, G1-G4 goldens, versioned run summary, AND in-flight .part files
    refseq_dir = cache_dir / "ncbi" / "public" / "refseq"
    refseq_dir.mkdir(parents=True, exist_ok=True)
    (refseq_dir / "NC_000001.11").write_bytes(b"REFSEQ_FINAL_OK")
    (refseq_dir / "NC_000002.12.part").write_bytes(b"INFLIGHT_PART_SKIP")

    goldens_dir = cache_dir / "goldens" / "G1"
    goldens_dir.mkdir(parents=True, exist_ok=True)
    (goldens_dir / "mini.bam").write_bytes(b"GOLDEN_G1_BAM")
    (goldens_dir / "inflight.part.bam").write_bytes(b"GOLDEN_PART_SKIP")

    cand_run_res = cache_dir / "runs" / "v2.0.0-rc1" / "results"
    _write_summary_tsv(cand_run_res / "C01" / "C01-D1" / "C01-D1.item1.Arm_B1.summary.tsv", arm_tp=988, arm_fp=4)
    (cand_run_res / "scratch.tmp").write_text("TEMP_SKIP\n", encoding="utf-8")

    # Also drop a .part.cram in prestage to prove it is never uploaded
    p1_dir = prestage_dir / "pods" / "P1"
    p1_dir.mkdir(parents=True, exist_ok=True)
    (p1_dir / ".inflight.cram.part.cram").write_bytes(b"DO_NOT_UPLOAD")

    lock_file = cache_dir / "study_compute.lock"
    with open(lock_file, "a+", encoding="utf-8") as lfh:
        fcntl.flock(lfh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            sync_live = _run_reproduce(
                [
                    "--stage",
                    "drive-sync",
                    "--pod",
                    "P9",  # empty locally -> fast no-op push-pod; exercises refseq + goldens + run
                    "--engine-tag",
                    "v2.0.0-rc1",
                    "--drive-archive=on",
                    "--rclone-remote",
                    DEFAULT_RCLONE_REMOTE,
                    "--cache-dir",
                    str(cache_dir),
                ],
                extra_env={"PATH": f"{RCLONE_BIN.parent}:{os.environ.get('PATH', '')}"},
            )
            assert sync_live.returncode == 0, (
                f"--stage drive-sync MUST be lock-free while study_compute.lock is held!\n"
                f"rc={sync_live.returncode}\nstderr={sync_live.stderr}\nstdout={sync_live.stdout}"
            )
        finally:
            fcntl.flock(lfh.fileno(), fcntl.LOCK_UN)

    # Finalized files backed up; ZERO .part* / .tmp* files backed up
    rem_root = remote_backing / DEFAULT_REMOTE_PREFIX
    assert (rem_root / "ncbi" / "public" / "refseq" / "NC_000001.11").read_bytes() == b"REFSEQ_FINAL_OK"
    assert not (rem_root / "ncbi" / "public" / "refseq" / "NC_000002.12.part").exists()
    assert (rem_root / "goldens" / "G1" / "mini.bam").read_bytes() == b"GOLDEN_G1_BAM"
    assert not (rem_root / "goldens" / "G1" / "inflight.part.bam").exists()
    assert (
        rem_root / "runs" / "v2.0.0-rc1" / "results" / "C01" / "C01-D1" / "C01-D1.item1.Arm_B1.summary.tsv"
    ).is_file()
    assert not (rem_root / "runs" / "v2.0.0-rc1" / "results" / "scratch.tmp").exists()

    # --drive-archive=off skips gracefully
    sync_off = _run_reproduce(
        [
            "--stage",
            "drive-sync",
            "--drive-archive=off",
            "--cache-dir",
            str(cache_dir),
        ]
    )
    assert sync_off.returncode == 0
    assert "skip" in sync_off.stdout.lower()

    # MIN-10: --stage drive-sync honors explicit --results-dir (with and without --engine-tag)
    custom_res = rerun_drive_env["root"] / "custom_explicit_results"
    custom_res.mkdir(parents=True, exist_ok=True)
    (custom_res / "custom_summary.tsv").write_text("arm\ttp\nArm_B1\t99\n", encoding="utf-8")

    dry_explicit_tag = _run_reproduce(
        [
            "--stage",
            "drive-sync",
            "--engine-tag",
            "v2.0.0-rc1",
            "--results-dir",
            str(custom_res),
            "--cache-dir",
            str(cache_dir),
            "--dry-run",
        ]
    )
    assert dry_explicit_tag.returncode == 0
    assert "--source-dir" in dry_explicit_tag.stdout and str(custom_res) in dry_explicit_tag.stdout

    dry_default_res = _run_reproduce(
        [
            "--stage",
            "drive-sync",
            "--results-dir",
            str(custom_res),
            "--cache-dir",
            str(cache_dir),
            "--dry-run",
        ]
    )
    assert dry_default_res.returncode == 0
    assert "default-results" in dry_default_res.stdout and str(custom_res) in dry_default_res.stdout


# ---------------------------------------------------------------------------
# 5. Task R5 Regression Tests (IMP-6, MIN-10)
# ---------------------------------------------------------------------------


def test_imp6_materialize_p0_missing_single_lock_reload_error_and_evict_auto_warning(
    rerun_drive_env: dict[str, pathlib.Path],
    caplog: pytest.LogCaptureFixture,
) -> None:
    """IMP-6: p0_ok gating, pods=['P0', pod_id], single lock across Drive+conveyor, RELOAD_REQUESTED error, auto warn."""
    assert RCLONE_BIN.is_file(), f"Missing rclone: {RCLONE_BIN}"
    cache_dir = rerun_drive_env["cache_dir"]
    prestage_dir = rerun_drive_env["prestage_dir"]

    ref_fa_gz, cram_path, crai_path, sq_m5 = _prepare_real_172t_cram_and_ref(prestage_dir)
    ref_fa = prestage_dir / "static" / "refs" / "hs38DH_mini.fa"
    ref_fai = pathlib.Path(f"{ref_fa}.fai")

    manifest_obj = {
        "schema_version": 2,
        "prebake_pods": ["P0", "P1"],
        "references": {"hs38DH_mini": {"fasta_path": str(ref_fa), "expected_sq_md5_subset": sq_m5}},
        "items": [
            {
                "id": "P0_HS38DH_GUNZIP_FAIDX",
                "dataset_id": "STATIC",
                "pod_id": "P0",
                "retain_until_pod": "PERMANENT",
                "transform_recipe": "STATIC_DOWNLOAD",
                "post_action": "gunzip_faidx",
                "dest": "static/refs/hs38DH_mini.fa.gz",
                "est_dest_bytes": ref_fa_gz.stat().st_size,
                "est_tmp_bytes": 0,
            },
            {
                "id": "P3_172T_TIER1_CRAM",
                "dataset_id": "C08-D2",
                "pod_id": "P3",
                "retain_until_pod": "P3",
                "ref_fasta_id": "hs38DH_mini",
                "transform_recipe": "SRA_STREAM_BWA_CRAM",
                "dest": "pods/P3/172T_S8.cram",
                "est_dest_bytes": cram_path.stat().st_size,
                "est_tmp_bytes": 0,
            },
        ],
    }
    manifest_p = cache_dir / "tmp" / "imp6_manifest.json"
    manifest_p.parent.mkdir(parents=True, exist_ok=True)
    manifest_p.write_text(json.dumps(manifest_obj), encoding="utf-8")

    # Archive ONLY P3 to Drive (P0 prepped ref intentionally MISSING on Drive!)
    push_p3 = archive_pod_items_to_drive(
        pod_id="P3",
        cache_dir=cache_dir,
        manifest_path=manifest_p,
        remote=DEFAULT_RCLONE_REMOTE,
        rclone_bin=str(RCLONE_BIN),
        qos_probe_fn=_idle_snapshot,
        ignore_blackout=True,
    )
    assert push_p3["ok"] is True

    # Wipe BOTH local P0 and P3
    for p in (ref_fa_gz, ref_fa, ref_fai, cram_path, crai_path):
        p.unlink()

    # (a) materialize_pod MUST detect p0_ok=False, hold study_compute.lock continuously,
    #     and invoke run_conveyor_worker(pods=["P0", "P3"], lock_held=True)!
    observed_calls: list[dict[str, Any]] = []
    lock_file = cache_dir / "study_compute.lock"

    def fake_worker(**kwargs: Any) -> dict[str, Any]:
        # Prove study_compute.lock is ALREADY exclusively held by materialize_pod!
        lock_contested = False
        with open(lock_file, "a+", encoding="utf-8") as fh:
            try:
                fcntl.flock(fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                lock_contested = True
            else:
                fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
        observed_calls.append({"kwargs": kwargs, "lock_contested": lock_contested})
        return {"state": "COMPLETED", "completed": 1, "skipped": 0, "failed": 0}

    with mock.patch("lib.cohort_stager.run_conveyor_worker", side_effect=fake_worker):
        materialize_pod(
            "P3",
            cache_dir,
            manifest_path=manifest_p,
            dry_run=False,
            lock_held=False,
            drive_archive="on",
            rclone_remote=DEFAULT_RCLONE_REMOTE,
            rclone_bin=str(RCLONE_BIN),
            qos_probe_fn=_idle_snapshot,
        )

    assert len(observed_calls) == 1
    assert observed_calls[0]["kwargs"]["pods"] == ["P0", "P3"]
    assert observed_calls[0]["kwargs"]["lock_held"] is True
    assert observed_calls[0]["lock_contested"] is True, "study_compute.lock must stay held across Drive + conveyor"

    # (b) RELOAD_REQUESTED from run_conveyor_worker MUST raise RuntimeError
    with mock.patch(
        "lib.cohort_stager.run_conveyor_worker",
        return_value={"state": "RELOAD_REQUESTED", "reload_requested": True, "failed": 0},
    ):
        with pytest.raises(RuntimeError, match="RELOAD_REQUESTED"):
            materialize_pod(
                "P3",
                cache_dir,
                manifest_path=manifest_p,
                dry_run=False,
                drive_archive="off",
            )

    # (c) evict_pod in drive_archive="auto" logs warning on archive exception and proceeds cleanly
    assert cram_path.is_file()  # Restored by Drive in step (a)!
    ledger = CheckpointLedger(cache_dir / "tmp" / "imp6_evict_ledger.jsonl")
    record_pod_completed(ledger, "P3")
    record_pod_harvested(ledger, "P3")
    with caplog.at_level("WARNING", logger="lib.cohort_stager"), mock.patch(
        "lib.cohort_stager.archive_pod_items_to_drive",
        side_effect=RuntimeError("simulated Drive outage"),
    ):
        evicted = evict_pod(
            "P3",
            cache_dir,
            ledger,
            manifest_path=manifest_p,
            drive_archive="auto",
            rclone_remote=DEFAULT_RCLONE_REMOTE,
        )
    assert cram_path in evicted and not cram_path.exists()
    assert any("simulated Drive outage" in rec.message for rec in caplog.records)


def test_min10_seed_baseline_summaries_underscore_leading_delimiter(
    rerun_drive_env: dict[str, pathlib.Path],
) -> None:
    """MIN-10: seed_baseline_summaries matches both dot- and underscore-prefixed Arm_A/Arm_SoC filenames."""
    cache_dir = rerun_drive_env["cache_dir"]
    base_res = cache_dir / "runs" / "baseline_u" / "results"
    cand_res = cache_dir / "runs" / "cand_u" / "results"
    _write_summary_tsv(base_res / "C01" / "C01-D1_Arm_A_summary.tsv", arm_tp=900, arm_fp=5)
    _write_summary_tsv(base_res / "C01" / "C01-D1_Arm_SoC_published.tsv", arm_tp=910, arm_fp=4)
    _write_summary_tsv(base_res / "C01" / "notArm_A_summary.tsv", arm_tp=800, arm_fp=50)
    _write_summary_tsv(base_res / "C01" / "C01-D1_Arm_B1_summary.tsv", arm_tp=950, arm_fp=2)

    rep = seed_baseline_summaries(base_res, cand_res)
    assert rep["seeded_count"] == 2
    assert (cand_res / "C01" / "C01-D1_Arm_A_summary.tsv").is_file()
    assert (cand_res / "C01" / "C01-D1_Arm_SoC_published.tsv").is_file()
    assert not (cand_res / "C01" / "notArm_A_summary.tsv").exists()
    assert not (cand_res / "C01" / "C01-D1_Arm_B1_summary.tsv").exists()

