#!/usr/bin/env python3
"""
Unit tests for Continuous Low-Rate OCI Background Priority-0 Google Drive Uploader
(`lib/oci_bg_uploader.py`).

Covers:
1. AST zero-`import oci` SDK guard.
2. Strict Priority-0 candidate filtering:
   - Excludes `.shard_`, `.tmp`, `.part`, `.inprogress`, dot-prefixed temp files,
     `.eval_prep/`, `.cram`/`.crai`, raw `.bam`/`.bai`, fresh (`< 30s`) files,
     `prestage/**`, and unharvested / gate-failed `goldens/<pod>/**`.
   - Includes verified `goldens/<pod>/**` (`all_gates_passed == True`, including
     `*.closed.bam` + `.bai`), `runs/<tag>/results/**` (including
     `*.forensics.minibam.bam` + `.bai`), `runs/<tag>/stats/**/*.stats.json`
     (merged only), and final merged `runs/<tag>/calls/*/*.vcf.gz` & `.vcf.gz.tbi`.
3. Persistent `<cache_dir>/logs/bg_drive_uploaded.jsonl` `(rel_path, bytes, mtime_int)`
   skip logic across cycles and re-upload on size/mtime update.
4. Per-invocation `0600` private temp `$RCLONE_CONFIG` copy (safe against 8m atomic
   OAuth refresh), `<cache_dir>/conda-cli/bin/rclone` resolution preference, and exact
   `nice -n 19 ionice -c 3 rclone copyto` rate-limit flags.
5. Hard anti-bot & quota circuit breaker across all 6 gate tokens
   (per-VM boot-disk `/tmp/vardictrust_bg_drive_gate_halt.flag` default with explicit
   `halt_flag_path` / `--halt-flag` override, `BG_UPLOAD_PAUSED_GATE` log, zero retries,
   immediate exit 0, and never clearing an existing halt flag on the same VM).
6. Clean `SIGTERM` handling terminating child `rclone` process group without orphans
   or leaked temp config files and exiting 0.
"""

from __future__ import annotations

import ast
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR
from lib.oci_bg_uploader import (
    ANTI_BOT_AND_QUOTA_GATE_TOKENS,
    BG_UPLOADED_LEDGER_REL,
    DEFAULT_HALT_FLAG_PATH,
    BgDriveUploader,
    _cli_main,
    build_arg_parser,
    discover_eligible_priority0_files,
    load_uploaded_ledger,
    resolve_halt_flag_path,
    resolve_rclone_binary,
)

STUDY_DIR = Path(__file__).resolve().parent.parent
BG_UPLOADER_PATH = STUDY_DIR / "lib" / "oci_bg_uploader.py"


@pytest.fixture
def bg_tmp_cache() -> Path:
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_bg_up_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def _write_aged(path: Path, content: bytes | str, *, mtime: float) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(content, bytes):
        path.write_bytes(content)
    else:
        path.write_text(content, encoding="utf-8")
    os.utime(path, (mtime, mtime))
    return path


def test_bg_uploader_has_zero_oci_sdk_imports() -> None:
    tree = ast.parse(BG_UPLOADER_PATH.read_text(encoding="utf-8"), filename=str(BG_UPLOADER_PATH))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] != "oci", f"Forbidden import oci at line {node.lineno}"
        elif isinstance(node, ast.ImportFrom) and node.module:
            assert node.module.split(".")[0] != "oci", f"Forbidden from oci import at line {node.lineno}"


def test_filtering_rules_strictly_include_priority0_and_exclude_unsafe_or_fresh(
    bg_tmp_cache: Path,
) -> None:
    now = 1_750_000_000.0
    mature_mtime = now - 60.0
    exact_30s_mtime = now - 30.0
    fresh_mtime = now - 12.0
    tag = "v1.3.x-baseline"

    # --- SHOULD INCLUDE ---
    inc_paths = [
        # (a) Verified goldens/<pod>/** (all_gates_passed == True)
        _write_aged(
            bg_tmp_cache / "goldens" / "P5a" / "harvest_manifest.json",
            json.dumps({"pod_id": "P5a", "all_gates_passed": True}),
            mtime=mature_mtime,
        ),
        _write_aged(
            bg_tmp_cache / "goldens" / "P5a" / "case1" / "case1.closed.bam",
            b"BAM\x01mini",
            mtime=mature_mtime,
        ),
        _write_aged(
            bg_tmp_cache / "goldens" / "P5a" / "case1" / "case1.closed.bam.bai",
            b"BAI\x01mini",
            mtime=mature_mtime,
        ),
        _write_aged(
            bg_tmp_cache / "goldens" / "P5a" / "case1" / "case1.norm.vcf",
            "##fileformat=VCFv4.2\n",
            mtime=exact_30s_mtime,
        ),
        # (b) runs/<tag>/results/**
        _write_aged(
            bg_tmp_cache / "runs" / tag / "results" / "pod_P5a_plane1_summary.json",
            '{"ok": true}\n',
            mtime=mature_mtime,
        ),
        _write_aged(
            bg_tmp_cache / "runs" / tag / "results" / "C03" / "C03-D2.item1.Arm_B1.summary.tsv",
            "tp\tfp\tfn\n10\t0\t1\n",
            mtime=mature_mtime,
        ),
        _write_aged(
            bg_tmp_cache / "runs" / tag / "results" / "C03" / "C03-D2.item1.Arm_B1.forensics.parquet",
            b"PAR1payloadPAR1",
            mtime=mature_mtime,
        ),
        _write_aged(
            bg_tmp_cache / "runs" / tag / "results" / "C03" / "C03-D2.item1.Arm_B1.forensics.minibam.bam",
            b"BAM\x01forensics",
            mtime=mature_mtime,
        ),
        _write_aged(
            bg_tmp_cache / "runs" / tag / "results" / "C03" / "C03-D2.item1.Arm_B1.forensics.minibam.bam.bai",
            b"BAI\x01forensics",
            mtime=mature_mtime,
        ),
        # (c) Final merged runs/<tag>/stats/**/*.stats.json
        _write_aged(
            bg_tmp_cache / "runs" / tag / "stats" / "C03-D2" / "item1.Arm_B1.stats.json",
            '{"variants_called": 42}\n',
            mtime=mature_mtime,
        ),
        # (d) Final merged runs/<tag>/calls/*/*.vcf.gz and .vcf.gz.tbi
        _write_aged(
            bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / "item1.Arm_B1.vcf.gz",
            b"\x1f\x8bmerged-vcf",
            mtime=mature_mtime,
        ),
        _write_aged(
            bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / "item1.Arm_B1.vcf.gz.tbi",
            b"\x1f\x8bmerged-tbi",
            mtime=exact_30s_mtime,
        ),
    ]

    # --- MUST EXCLUDE ---
    # Unharvested pod (no harvest_manifest.json) & failed-gate pod (all_gates_passed == False)
    _write_aged(
        bg_tmp_cache / "goldens" / "P5b" / "case2" / "case2.norm.vcf",
        "##fileformat=VCFv4.2\n",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "goldens" / "P6a" / "harvest_manifest.json",
        json.dumps({"pod_id": "P6a", "all_gates_passed": False}),
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "goldens" / "P6a" / "case3" / "case3.norm.vcf",
        "##fileformat=VCFv4.2\n",
        mtime=mature_mtime,
    )
    # Stray .cram / raw .bam in goldens, results, and prestage
    _write_aged(
        bg_tmp_cache / "prestage" / "a1_cram" / "P5_C03D2_HCC1395_T.cram",
        b"CRAM-huge",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "prestage" / "a1_local" / "C04-D1_HCC1395.bam",
        b"BAM-huge",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "goldens" / "P5a" / "case1" / "stray_source.cram",
        b"CRAM-stray",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / "C03" / "raw_unclosed.bam",
        b"BAM-raw",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / "C03" / "raw_unclosed.bam.bai",
        b"BAI-raw",
        mtime=mature_mtime,
    )
    # .eval_prep, .tmp, .part, .inprogress, dot-prefixed temp files
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / "C03" / ".eval_prep" / "truth.eval_norm.vcf.gz",
        b"prep",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / ".eval_prep" / "stratum.bed",
        "chr1\t0\t100\n",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / "C03" / "C03-D2.summary.tsv.tmp",
        "partial",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / "C03" / "C03-D2.summary.tsv.part",
        "partial",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / "C03" / "C03-D2.summary.tsv.inprogress",
        "partial",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / "C03" / ".C03-D2.summary.tsv",
        "dot-temp",
        mtime=mature_mtime,
    )
    # .shard_ and .tmp in stats and calls, plus non-VCF / nested calls workdirs
    _write_aged(
        bg_tmp_cache / "runs" / tag / "stats" / "C03-D2" / "item1.Arm_B1.shard_chr1.stats.json",
        '{"shard": "chr1"}\n',
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "stats" / "C03-D2" / "item1.Arm_B1.stats.json.tmp.999",
        '{"tmp": true}\n',
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / "item1.Arm_B1.shard_chr1.vcf.gz",
        b"shard-vcf",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / "item1.Arm_B1.shard_chr1.vcf.gz.tbi",
        b"shard-tbi",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / ".item1.Arm_B1.vcf.gz.tmp.123.vcf.gz",
        b"dot-tmp-vcf",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / "item1.Arm_B1.tmp.vcf.gz",
        b"tmp-vcf",
        mtime=mature_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / "clairs_work" / "output.vcf.gz",
        b"nested-workdir-vcf",
        mtime=mature_mtime,
    )
    # Fresh (< 30s) files in every category
    _write_aged(
        bg_tmp_cache / "runs" / tag / "results" / "C03" / "fresh_summary.tsv",
        "fresh\n",
        mtime=fresh_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "stats" / "C03-D2" / "fresh.Arm_B1.stats.json",
        '{"fresh": true}\n',
        mtime=fresh_mtime,
    )
    _write_aged(
        bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / "fresh.Arm_B1.vcf.gz",
        b"fresh-vcf",
        mtime=fresh_mtime,
    )

    discovered = discover_eligible_priority0_files(bg_tmp_cache, tag, now=now)
    got_rels = [c.rel_path for c in discovered]
    expected_rels = [p.relative_to(bg_tmp_cache).as_posix() for p in inc_paths]
    assert set(got_rels) == set(expected_rels)
    # Verify priority ordering: goldens -> results -> stats -> calls
    categories = [r.split("/", 2)[0] if r.startswith("goldens/") else r.split("/", 3)[2] for r in got_rels]
    assert categories == sorted(
        categories,
        key=lambda k: {"goldens": 0, "results": 1, "stats": 2, "calls": 3}[k],
    )


def test_ledger_dedup_private_0600_rclone_conf_and_conda_rclone_resolution(
    bg_tmp_cache: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    now_box = {"t": 1_750_000_500.0}
    tag = "v1.3.x-baseline"

    # Prefer <cache_dir>/conda-cli/bin/rclone over PATH
    conda_rclone = bg_tmp_cache / "conda-cli" / "bin" / "rclone"
    conda_rclone.parent.mkdir(parents=True, exist_ok=True)
    conda_rclone.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    conda_rclone.chmod(0o755)
    assert resolve_rclone_binary(bg_tmp_cache) == str(conda_rclone)

    conf_path = bg_tmp_cache / "xdg_config" / "rclone" / "rclone.conf"
    conf_path.parent.mkdir(parents=True, exist_ok=True)
    conf_path.write_text("[vardictrust_gdrive]\ntype = drive\nscope = drive.file\n", encoding="utf-8")
    conf_path.chmod(0o400)
    monkeypatch.setenv("RCLONE_CONFIG", str(conf_path))

    f_stats = _write_aged(
        bg_tmp_cache / "runs" / tag / "stats" / "C03-D2" / "item1.Arm_B1.stats.json",
        '{"variants_called": 12}\n',
        mtime=now_box["t"] - 45.0,
    )
    f_vcf = _write_aged(
        bg_tmp_cache / "runs" / tag / "calls" / "C03-D2" / "item1.Arm_B1.vcf.gz",
        b"\x1f\x8bmerged-body",
        mtime=now_box["t"] - 45.0,
    )

    recorded_cmds: list[list[str]] = []
    seen_priv_confs: list[Path] = []
    seen_conf_texts: list[str] = []

    def _fake_runner(cmd: list[str], env: dict[str, str], priv_conf: Path) -> tuple[int, str, str]:
        recorded_cmds.append(list(cmd))
        seen_priv_confs.append(priv_conf)
        assert priv_conf != conf_path
        assert priv_conf.is_file()
        assert (priv_conf.stat().st_mode & 0o777) == 0o600
        assert cmd[cmd.index("--config") + 1] == str(priv_conf)
        assert env["RCLONE_CONFIG"] == str(priv_conf)
        seen_conf_texts.append(priv_conf.read_text(encoding="utf-8"))
        # Simulate concurrent 8-minute atomic OAuth refresh replacing $RCLONE_CONFIG mid-cycle
        refreshed = conf_path.with_name(".rclone.conf.refresh.tmp")
        refreshed.write_text("[vardictrust_gdrive]\ntype = drive\nscope = refreshed_cycle\n", encoding="utf-8")
        refreshed.chmod(0o400)
        os.replace(refreshed, conf_path)
        return (0, "", "")

    uploader = BgDriveUploader(
        cache_dir=bg_tmp_cache,
        engine_tag=tag,
        remote="vardictrust_gdrive",
        prefix="clinical-v2-study",
        halt_flag_path=tmp_path / "bg_drive_gate_halt.flag",
        now_fn=lambda: now_box["t"],
        rclone_runner=_fake_runner,
    )

    # Cycle 1: uploads both files, verifies exact nice/ionice/rclone flags, and unlinks temp configs
    rep1 = uploader.run_cycle()
    assert rep1.uploaded_count == 2
    assert rep1.skipped_ledger_count == 0
    assert rep1.halted_by_gate is False
    assert len(recorded_cmds) == 2
    assert seen_conf_texts[0].endswith("scope = drive.file\n")
    assert seen_conf_texts[1].endswith("scope = refreshed_cycle\n")
    for p_conf in seen_priv_confs:
        assert not p_conf.exists(), f"Leaked private temp rclone config: {p_conf}"

    expected_prefix = [
        "nice",
        "-n",
        "19",
        "ionice",
        "-c",
        "3",
        str(conda_rclone),
        "copyto",
    ]
    assert recorded_cmds[0][:8] == expected_prefix
    for flag_pair in (
        ("--tpslimit", "1"),
        ("--tpslimit-burst", "1"),
        ("--transfers", "1"),
        ("--checkers", "2"),
        ("--bwlimit", "10M"),
        ("--drive-chunk-size", "16M"),
        ("--timeout", "2m"),
        ("--contimeout", "30s"),
        ("--retries", "2"),
    ):
        idx = recorded_cmds[0].index(flag_pair[0])
        assert recorded_cmds[0][idx + 1] == flag_pair[1]
    assert "--drive-stop-on-upload-limit" in recorded_cmds[0]
    assert recorded_cmds[0][-1] == (
        f"vardictrust_gdrive:clinical-v2-study/runs/{tag}/stats/C03-D2/item1.Arm_B1.stats.json"
    )

    ledger_map = load_uploaded_ledger(bg_tmp_cache / BG_UPLOADED_LEDGER_REL)
    assert len(ledger_map) == 2
    assert ledger_map[f"runs/{tag}/calls/C03-D2/item1.Arm_B1.vcf.gz"] == (
        f_vcf.stat().st_size,
        int(f_vcf.stat().st_mtime),
    )

    # Cycle 2: zero changes -> zero rclone invocations!
    recorded_cmds.clear()
    rep2 = uploader.run_cycle()
    assert rep2.discovered_count == 2
    assert rep2.skipped_ledger_count == 2
    assert rep2.uploaded_count == 0
    assert recorded_cmds == []

    # Cycle 3: update stats file with new content & aged mtime -> re-uploads ONLY the changed file
    now_box["t"] += 120.0
    _write_aged(f_stats, '{"variants_called": 99, "updated": true}\n', mtime=now_box["t"] - 40.0)
    rep3 = uploader.run_cycle()
    assert rep3.uploaded_count == 1
    assert rep3.skipped_ledger_count == 1
    assert len(recorded_cmds) == 1
    assert recorded_cmds[0][-2] == str(f_stats)


def test_default_halt_flag_scoped_to_boot_disk_tmp_and_override_respected(
    bg_tmp_cache: Path,
    tmp_path: Path,
) -> None:
    tag = "v1.3.x-baseline"
    now = 1_750_000_900.0

    # 1. Default halt flag resolves on boot-disk /tmp, NOT under persistent <cache_dir>/logs
    assert DEFAULT_HALT_FLAG_PATH == Path("/tmp/vardictrust_bg_drive_gate_halt.flag")
    assert DEFAULT_HALT_FLAG_PATH.parent == Path("/tmp")
    assert resolve_halt_flag_path() == DEFAULT_HALT_FLAG_PATH
    assert resolve_halt_flag_path(None) == DEFAULT_HALT_FLAG_PATH
    assert resolve_halt_flag_path("") == DEFAULT_HALT_FLAG_PATH
    assert resolve_halt_flag_path("   ") == DEFAULT_HALT_FLAG_PATH

    default_uploader = BgDriveUploader(cache_dir=bg_tmp_cache, engine_tag=tag)
    assert default_uploader.halt_flag_path == DEFAULT_HALT_FLAG_PATH
    assert default_uploader.halt_flag_path.parent == Path("/tmp")
    assert default_uploader.halt_flag_path != bg_tmp_cache / "logs" / "bg_drive_gate_halt.flag"
    assert not default_uploader.halt_flag_path.is_relative_to(bg_tmp_cache)

    default_ns = build_arg_parser().parse_args(
        ["--cache-dir", str(bg_tmp_cache), "--engine-tag", tag, "--once"]
    )
    assert default_ns.halt_flag is None

    # 2. Explicit halt_flag_path and --halt-flag overrides are respected (both Path and str)
    custom_flag = tmp_path / "custom_vm" / "gate_halt.flag"
    assert resolve_halt_flag_path(custom_flag) == custom_flag
    assert resolve_halt_flag_path(str(custom_flag)) == custom_flag

    override_uploader = BgDriveUploader(
        cache_dir=bg_tmp_cache,
        engine_tag=tag,
        halt_flag_path=str(custom_flag),
    )
    assert override_uploader.halt_flag_path == custom_flag

    override_ns = build_arg_parser().parse_args(
        [
            "--cache-dir",
            str(bg_tmp_cache),
            "--engine-tag",
            tag,
            "--halt-flag",
            str(custom_flag),
            "--once",
        ]
    )
    assert override_ns.halt_flag == str(custom_flag)

    # 3. Preemption recovery scenario: stale persistent-volume $CACHE/logs/bg_drive_gate_halt.flag
    #    must NOT halt a fresh VM whose per-VM boot-disk flag does not exist.
    stale_persistent_flag = bg_tmp_cache / "logs" / "bg_drive_gate_halt.flag"
    stale_persistent_flag.parent.mkdir(parents=True, exist_ok=True)
    stale_persistent_flag.write_text('{"status": "BG_UPLOAD_PAUSED_GATE", "stale": true}\n', encoding="utf-8")

    conda_rclone = bg_tmp_cache / "conda-cli" / "bin" / "rclone"
    conda_rclone.parent.mkdir(parents=True, exist_ok=True)
    conda_rclone.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    conda_rclone.chmod(0o755)

    conf_path = bg_tmp_cache / "xdg_config" / "rclone" / "rclone.conf"
    conf_path.parent.mkdir(parents=True, exist_ok=True)
    conf_path.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    _write_aged(
        bg_tmp_cache / "runs" / tag / "stats" / "C03-D2" / "recovered.stats.json",
        '{"recovered": true}\n',
        mtime=now - 60.0,
    )

    uploads: list[str] = []

    def _ok_runner(cmd: list[str], _env: dict[str, str], _priv_conf: Path) -> tuple[int, str, str]:
        uploads.append(cmd[-1])
        return (0, "", "")

    fresh_vm_flag = tmp_path / "fresh_vm_bg_drive_gate_halt.flag"
    recovered_uploader = BgDriveUploader(
        cache_dir=bg_tmp_cache,
        engine_tag=tag,
        rclone_config=conf_path,
        halt_flag_path=fresh_vm_flag,
        now_fn=lambda: now,
        rclone_runner=_ok_runner,
    )
    rep_recovered = recovered_uploader.run_cycle()
    assert rep_recovered.halted_by_gate is False
    assert rep_recovered.uploaded_count == 1
    assert len(uploads) == 1
    assert not fresh_vm_flag.exists()

    # 4. Same-VM halt persistence: once the VM's halt flag exists, uploader exits 0
    #    immediately without uploading and NEVER clears or bypasses the flag.
    fresh_vm_flag.write_text('{"status": "BG_UPLOAD_PAUSED_GATE"}\n', encoding="utf-8")
    _write_aged(
        bg_tmp_cache / "runs" / tag / "stats" / "C03-D2" / "blocked_same_vm.stats.json",
        '{"blocked": true}\n',
        mtime=now - 60.0,
    )
    uploads.clear()
    rep_halted = recovered_uploader.run_cycle()
    assert rep_halted.halted_by_gate is True
    assert rep_halted.uploaded_count == 0
    assert uploads == []
    assert recovered_uploader.run(loop=False) == 0
    assert uploads == []
    assert fresh_vm_flag.is_file(), "Existing per-VM halt flag must never be cleared"


@pytest.mark.parametrize("gate_token", ANTI_BOT_AND_QUOTA_GATE_TOKENS)
def test_anti_bot_and_quota_circuit_breaker_halts_immediately_and_exits_zero(
    bg_tmp_cache: Path,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    gate_token: str,
) -> None:
    case_cache = bg_tmp_cache / gate_token.replace("/", "_").replace(" ", "_")
    halt_flag = tmp_path / f"bg_gate_halt_{gate_token.replace('/', '_').replace(' ', '_')}.flag"
    rclone_invoked_marker = tmp_path / f"rclone_invoked_{gate_token.replace('/', '_').replace(' ', '_')}.marker"
    now = 1_750_001_000.0
    tag = "v1.3.x-baseline"

    conda_rclone = case_cache / "conda-cli" / "bin" / "rclone"
    conda_rclone.parent.mkdir(parents=True, exist_ok=True)
    conda_rclone.write_text(
        f"#!/bin/sh\ntouch {str(rclone_invoked_marker)!r}\nexit 99\n",
        encoding="utf-8",
    )
    conda_rclone.chmod(0o755)

    conf_path = case_cache / "xdg_config" / "rclone" / "rclone.conf"
    conf_path.parent.mkdir(parents=True, exist_ok=True)
    conf_path.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    _write_aged(
        case_cache / "runs" / tag / "stats" / "C03-D2" / "a_first.stats.json",
        '{"a": 1}\n',
        mtime=now - 60.0,
    )
    _write_aged(
        case_cache / "runs" / tag / "stats" / "C03-D2" / "b_second.stats.json",
        '{"b": 2}\n',
        mtime=now - 60.0,
    )

    attempts: list[str] = []

    def _gate_runner(cmd: list[str], _env: dict[str, str], _priv_conf: Path) -> tuple[int, str, str]:
        attempts.append(cmd[-1])
        # Emit mixed-case error containing the gate token to verify case-insensitive detection
        return (1, "", f"ERROR : Google Drive gate triggered ({gate_token.upper()}) — aborting")

    uploader = BgDriveUploader(
        cache_dir=case_cache,
        engine_tag=tag,
        rclone_config=conf_path,
        halt_flag_path=halt_flag,
        now_fn=lambda: now,
        rclone_runner=_gate_runner,
    )
    rc = uploader.run(loop=True, interval_sec=1.0, max_cycles=5)
    assert rc == 0
    assert len(attempts) == 1, "Circuit breaker must stop immediately without trying second file or retrying loop"

    assert halt_flag.is_file()
    assert not (case_cache / "logs" / "bg_drive_gate_halt.flag").exists()
    flag_obj = json.loads(halt_flag.read_text(encoding="utf-8"))
    assert flag_obj["status"] == "BG_UPLOAD_PAUSED_GATE"
    assert flag_obj["matched_token"] == gate_token
    assert load_uploaded_ledger(case_cache / BG_UPLOADED_LEDGER_REL) == {}

    # Subsequent in-process cycle and CLI --once invocation see existing halt flag
    # and exit 0 immediately without invoking rclone or clearing the flag.
    attempts.clear()
    capsys.readouterr()
    rep_after = uploader.run_cycle()
    assert rep_after.halted_by_gate is True
    assert attempts == []

    rc_after = _cli_main(
        [
            "--cache-dir",
            str(case_cache),
            "--engine-tag",
            tag,
            "--rclone-config",
            str(conf_path),
            "--halt-flag",
            str(halt_flag),
            "--once",
        ]
    )
    assert rc_after == 0
    assert "BG_UPLOAD_PAUSED_GATE" in capsys.readouterr().out
    assert not rclone_invoked_marker.exists()
    assert halt_flag.is_file()


def test_sigterm_terminates_inflight_child_rclone_cleanly_and_exits_zero(
    bg_tmp_cache: Path,
    tmp_path: Path,
) -> None:
    now = time.time()
    tag = "v1.3.x-baseline"

    conf_path = bg_tmp_cache / "xdg_config" / "rclone" / "rclone.conf"
    conf_path.parent.mkdir(parents=True, exist_ok=True)
    conf_path.write_text("[vardictrust_gdrive]\ntype = drive\n", encoding="utf-8")

    _write_aged(
        bg_tmp_cache / "runs" / tag / "stats" / "C03-D2" / "slow.Arm_B1.stats.json",
        '{"slow": true}\n',
        mtime=now - 120.0,
    )

    child_pid_file = bg_tmp_cache / "logs" / "mock_rclone.pid"
    child_pid_file.parent.mkdir(parents=True, exist_ok=True)
    conda_rclone = bg_tmp_cache / "conda-cli" / "bin" / "rclone"
    conda_rclone.parent.mkdir(parents=True, exist_ok=True)
    conda_rclone.write_text(
        f"#!/usr/bin/env bash\necho $$ > {str(child_pid_file)!r}\nexec sleep 60\n",
        encoding="utf-8",
    )
    conda_rclone.chmod(0o755)

    env = dict(os.environ)
    env["PYTHONPATH"] = str(STUDY_DIR)
    env["RCLONE_CONFIG"] = str(conf_path)
    proc = subprocess.Popen(
        [
            sys.executable,
            "-m",
            "lib.oci_bg_uploader",
            "--cache-dir",
            str(bg_tmp_cache),
            "--engine-tag",
            tag,
            "--halt-flag",
            str(tmp_path / "bg_drive_gate_halt.flag"),
            "--interval-sec",
            "600",
            "--loop",
        ],
        cwd=str(STUDY_DIR),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        deadline = time.monotonic() + 10.0
        while not child_pid_file.is_file() and time.monotonic() < deadline:
            assert proc.poll() is None, f"Uploader exited prematurely: {proc.communicate()}"
            time.sleep(0.05)
        assert child_pid_file.is_file(), "Mock rclone never started"
        rclone_pid = int(child_pid_file.read_text(encoding="utf-8").strip())

        proc.send_signal(signal.SIGTERM)
        out, err = proc.communicate(timeout=10.0)
        assert proc.returncode == 0, f"Expected clean exit 0 on SIGTERM, got rc={proc.returncode}: {out}\n{err}"

        # Verify child rclone process is gone and zero private temp rclone configs leaked
        time.sleep(0.1)
        with pytest.raises(ProcessLookupError):
            os.kill(rclone_pid, 0)
        leaked_confs = list((bg_tmp_cache / "xdg_config" / "rclone").glob(".rclone_bg_*.conf"))
        assert leaked_confs == []
        assert load_uploaded_ledger(bg_tmp_cache / BG_UPLOADED_LEDGER_REL) == {}
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait(timeout=5.0)


def test_lock_free_signal_stop_reentrancy_and_repeated_kill_timer_cancellation(
    bg_tmp_cache: Path,
    tmp_path: Path,
) -> None:
    uploader = BgDriveUploader(
        cache_dir=bg_tmp_cache,
        engine_tag="v1.3.x-baseline",
        halt_flag_path=tmp_path / "bg_drive_gate_halt.flag",
    )
    assert not hasattr(uploader, "_proc_lock"), "Signal path must not use a non-reentrant threading.Lock"

    child = subprocess.Popen(
        ["bash", "-c", "trap '' TERM; sleep 60"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=True,
    )
    try:
        time.sleep(0.05)
        uploader._active_proc = child
        uploader.request_stop("SIGTERM")
        first_timer = uploader._kill_timer
        assert first_timer is not None

        # Repeated signal cancels prior escalation timer before replacing it
        uploader.request_stop("SIGINT")
        second_timer = uploader._kill_timer
        assert first_timer.finished.is_set(), "Previous _kill_timer must be cancelled on repeated signal"
        assert second_timer is not None and second_timer is not first_timer
        second_timer.cancel()
    finally:
        uploader._cancel_kill_timer()
        uploader._active_proc = None
        if child.poll() is None:
            try:
                os.killpg(child.pid, signal.SIGKILL)
            except OSError:
                child.kill()
            child.wait(timeout=5.0)

