#!/usr/bin/env python3
"""
Red-Green TDD suite for Task A1:
- lib/_conveyor.py (reuse bridge to scripts/plane0_conveyor.py + harness/*)
- lib/engine_introspector.py (57-switch / 97-flag static + live introspector)
- lib/resource_governor.py (zero-spill sandbox, flock guard, ComputeSlot, CheckpointLedger)

Strict Isolation:
- Never touches live Plane 0 (vardictrust-plane0-conveyor / pid=564042).
- Writes all temporary test artifacts strictly under /mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp.
"""

from __future__ import annotations

import datetime
import json
import os
import pathlib
import subprocess
import sys
import uuid
from unittest import mock

import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
READONLY_BIN = pathlib.Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")

# Import targets under test (Red phase fails cleanly here before lib/ exists).
from lib import _conveyor  # noqa: E402
from lib.engine_introspector import (  # noqa: E402
    EngineCapabilities,
    SwitchSpec,
    introspect_main_head,
    parse_compat_profiles,
)
from lib.resource_governor import (  # noqa: E402
    CheckpointLedger,
    ComputeSlot,
    acquire_study_compute_lock,
    ensure_media_backups_only_paths,
)


@pytest.fixture
def media_tmp_cache(tmp_path: pathlib.Path) -> pathlib.Path:
    """Return an isolated temp cache strictly under /mnt/media_backups."""
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        cache = resolved / "study_cache"
        cache.mkdir(parents=True, exist_ok=True)
        return cache
    fallback = STUDY_CACHE_DIR / "tmp" / f"pytest_a1_{uuid.uuid4().hex[:10]}"
    fallback.mkdir(parents=True, exist_ok=True)
    return fallback


# ---------------------------------------------------------------------------
# Reuse bridge sanity
# ---------------------------------------------------------------------------


def test_conveyor_reuse_bridge_exports_and_harness_loader() -> None:
    expected_exports = (
        "StudySandboxEnv",
        "SingleInstanceLock",
        "AlreadyRunningError",
        "validate_media_backups_path",
        "resolve_cache_paths",
        "read_mem_available_bytes",
        "check_statvfs_headroom",
        "compute_projected_blackout_sleep",
        "ProcessGroupSupervisor",
        "extract_sq_m5_map",
        "validate_cram_or_bam",
        "pod_sort_key",
        "run_conveyor_worker",
        "verify_manifest_and_cache",
        "DEFAULT_MANIFEST",
        "DEFAULT_CACHE_DIR",
        "VALID_PODS",
    )
    for name in expected_exports:
        assert hasattr(_conveyor, name), f"lib._conveyor missing re-export: {name}"

    mod_a = _conveyor.get_conveyor_module()
    mod_b = _conveyor.get_conveyor_module()
    assert mod_a is mod_b, "plane0_conveyor.py should be loaded once and cached"

    ratchet_mod = _conveyor.load_harness_module("confusion_ratchet")
    assert hasattr(ratchet_mod, "main")
    compare_vcf_mod = _conveyor.load_harness_module("compare_vcf")
    assert compare_vcf_mod is not None


# ---------------------------------------------------------------------------
# (a) Engine Introspector: 57 switches, 97 CLI entries, models, live --help, aardvark
# ---------------------------------------------------------------------------


def test_a_introspect_main_head_switches_cli_models_help_and_aardvark() -> None:
    caps = introspect_main_head(REPO_ROOT, bin_path=READONLY_BIN)
    assert isinstance(caps, EngineCapabilities)

    # >= 57 switches in canonical order with exact struct-update inheritance resolution
    assert caps.switch_count >= 57
    assert len(caps.switches) == caps.switch_count
    assert all(isinstance(sw, SwitchSpec) for sw in caps.switches)
    assert [sw.index for sw in caps.switches] == list(range(caps.switch_count))
    assert caps.switches[0].name == "sanitize_sample_info"
    assert caps.switches[56].name == "paired_pstd_respects_vcf_filter"

    # Frozen historical tiers stay pinned exactly (0 / 32 / 53); v1.3 >= 57; off == switch_count
    assert caps.compat_target_counts["vardictjava"] == 0
    assert caps.compat_target_counts["v1.1"] == 32
    assert caps.compat_target_counts["v1.2"] == 53
    assert 57 <= caps.compat_target_counts["v1.3"] <= caps.switch_count
    assert caps.compat_target_counts["off"] == caps.switch_count
    for target, expected_n in caps.compat_target_counts.items():
        actual_n = sum(1 for sw in caps.switches if sw.targets[target])
        assert actual_n == expected_n, f"target={target}: expected {expected_n}, got {actual_n}"

    # Verify v1.1 enables 0..31 and disables 32..; v1.2 enables 0..52 and disables 53..
    assert all(sw.targets["v1.1"] for sw in caps.switches[:32])
    assert not any(sw.targets["v1.1"] for sw in caps.switches[32:])
    assert all(sw.targets["v1.2"] for sw in caps.switches[:53])
    assert not any(sw.targets["v1.2"] for sw in caps.switches[53:])
    assert all(sw.targets["v1.3"] for sw in caps.switches[:57])
    assert all(sw.targets["off"] for sw in caps.switches)

    # WorkflowPreset baseline variants present & Config::pileup_sort
    assert {"Wgs", "Wes", "Amplicon", "Ctdna", "Hifi", "Ont"} <= set(caps.workflow_presets)
    assert caps.config_has_pileup_sort is True

    # >= 97 CLI entries (>= 96 options + 1 positional bed)
    assert caps.cli_entry_count >= 97
    assert caps.cli_option_count >= 96
    assert caps.cli_positional_count == 1
    assert len(caps.cli_entries) == caps.cli_entry_count
    assert caps.cli_option_count + caps.cli_positional_count == caps.cli_entry_count

    # OrientationBiasMode 4 variants incl. Off + DIRICHLET_ALPHA_BIO
    assert caps.orientation_bias_modes == ["Off", "Fixed", "AnnotateOnly", "Learned"]
    assert len(caps.orientation_bias_modes) == 4
    assert "Off" in caps.orientation_bias_modes
    assert caps.dirichlet_alpha_bio == pytest.approx(20.0)

    # HotspotSource + HotspotConfig.min_vd_override
    assert caps.hotspot_sources == ["Builtin", "BuiltinSolid", "BuiltinHeme", "File"]
    assert "min_vd_override" in caps.hotspot_config_fields

    # NoiseModelConfig fields
    assert "max_errp" in caps.noise_model_config_fields
    assert "annotate_only" in caps.noise_model_config_fields

    # Live --help cross-check
    expected_help_flags = (
        "--pileup-sort",
        "--hotspot",
        "--orientation-bias",
        "--noise-model",
        "--methylation",
        "--preset",
        "--stats-json",
        "--tbi",
        "--csi",
    )
    assert caps.live_help_ok is True
    for flag in expected_help_flags:
        assert caps.live_help_flags.get(flag) is True, f"live --help missing {flag}"

    # Docs operational coverage diff across C01..C18
    claims = [f"C{i:02d}" for i in range(1, 19)]
    assert set(caps.docs_operational_diff["claims"].keys()) == set(claims)
    for doc_name in ("README.md", "docs/usage.md", "docs/cli-reference.md"):
        assert doc_name in caps.docs_operational_diff["docs_checked"]

    # Git ancestry on live worktree: v1.3.0 is an immutable ancestor of this study branch,
    # whereas origin/main is a mutable remote-tracking ref that can advance after branch-off
    # (deterministic True/False ancestry checks run in test_git_ancestry_isolated_repo).
    live_head = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True,
    ).stdout.strip()
    live_origin_main_is_ancestor = (
        subprocess.run(
            ["git", "-C", str(REPO_ROOT), "merge-base", "--is-ancestor", "origin/main", "HEAD"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        ).returncode
        == 0
    )
    assert caps.git_head == live_head
    assert caps.is_ancestor_origin_main is live_origin_main_is_ancestor
    assert caps.is_ancestor_v1_3_0 is True

    # Aardvark 1.3.x check
    assert caps.aardvark_is_1_3_x is True
    assert caps.aardvark_version.startswith("1.3.")

    # Serialization round-trip
    as_dict = caps.to_dict()
    as_json = caps.to_json()
    parsed = json.loads(as_json)
    assert parsed["switch_count"] == caps.switch_count >= 57
    assert parsed["cli_entry_count"] == caps.cli_entry_count >= 97
    assert parsed == as_dict


# ---------------------------------------------------------------------------
# (b) Zero-spill /mnt/media_backups sandbox enforcement
# ---------------------------------------------------------------------------


def test_b_ensure_media_backups_only_paths_rejects_tmp_and_sets_vars(
    media_tmp_cache: pathlib.Path,
) -> None:
    with pytest.raises(ValueError, match="/mnt/media_backups/"):
        ensure_media_backups_only_paths("/tmp/x")

    sandbox = ensure_media_backups_only_paths(media_tmp_cache, min_free_gb=1.0)
    required_media_vars = (
        "MPLCONFIGDIR",
        "XDG_RUNTIME_DIR",
        "UV_CACHE_DIR",
        "UV_PYTHON_INSTALL_DIR",
        "UV_TOOL_DIR",
        "UV_PROJECT_ENVIRONMENT",
        "VIRTUAL_ENV",
        "CARGO_TARGET_DIR",
        "XDG_DATA_HOME",
        "FONTCONFIG_CACHE",
        "SEQREPO_DIR",
    )
    for var in required_media_vars:
        val = sandbox.env.get(var)
        assert val is not None, f"Missing sandbox env var: {var}"
        assert str(pathlib.Path(val).resolve()).startswith(
            "/mnt/media_backups/"
        ), f"{var}={val!r} escaped /mnt/media_backups/"
    assert sandbox.env.get("RTG_MEM") == "2G"

    # Unreachable disk headroom floor must raise RuntimeError
    with pytest.raises(RuntimeError, match="LOW_DISK_FREE"):
        ensure_media_backups_only_paths(media_tmp_cache, min_free_gb=1e9)


# ---------------------------------------------------------------------------
# (c) ComputeSlot command construction, dynamic scaling, JVM opts, timeout
# ---------------------------------------------------------------------------


def test_c_compute_slot_build_command_scaling_jvm_and_timeout(
    media_tmp_cache: pathlib.Path,
) -> None:
    gib = 1024**3

    # Dynamic tiering at 8 GiB (baseline) vs 24 GiB (minimal_sprint)
    expected_tiers = {
        "short_read": (("6G", 6, ["-th", "6"], None), ("12G", 10, ["-th", "10"], None)),
        "deep_or_long_read": (("6G", 4, ["-th", "4"], None), ("12G", 8, ["-th", "8"], None)),
        "aardvark": (
            ("6800M", 2, ["--threads", "2"], None),
            ("12G", 4, ["--threads", "4"], None),
        ),
        "plane2a_shard": (("1200M", 2, [], "512MB"), ("2G", 4, [], "1GB")),
    }
    for workload, (base_exp, sprint_exp) in expected_tiers.items():
        slot_base = ComputeSlot(
            media_tmp_cache,
            workload=workload,  # type: ignore[arg-type]
            est_min=20,
            mem_available_bytes=8 * gib,
            worker_id="w0",
            repo_root=REPO_ROOT,
        )
        assert slot_base.tier == "baseline"
        assert slot_base.memory_max == base_exp[0]
        assert slot_base.threads == base_exp[1]
        assert slot_base.thread_args == base_exp[2]
        assert slot_base.duckdb_memory_limit == base_exp[3]

        slot_sprint = ComputeSlot(
            media_tmp_cache,
            workload=workload,  # type: ignore[arg-type]
            est_min=20,
            mem_available_bytes=24 * gib,
            worker_id="w1",
            repo_root=REPO_ROOT,
        )
        assert slot_sprint.tier == "minimal_sprint"
        assert slot_sprint.memory_max == sprint_exp[0]
        assert slot_sprint.threads == sprint_exp[1]
        assert slot_sprint.thread_args == sprint_exp[2]
        assert slot_sprint.duckdb_memory_limit == sprint_exp[3]

    # build_command layout and invariant checks
    slot = ComputeSlot(
        media_tmp_cache,
        workload="short_read",
        est_min=25,
        mem_available_bytes=8 * gib,
        legacy_arm_a=False,
        worker_id="worker_alpha",
        repo_root=REPO_ROOT,
    )
    assert slot.timeout_sec is None
    cmd = slot.build_command(["vardictrust", "--version"], include_jvm_opts=False)

    courtesy_idx = next(i for i, tok in enumerate(cmd) if tok.endswith("courtesy.sh"))
    sysscope_idx = next(i for i, tok in enumerate(cmd) if tok.endswith("sysscope.sh"))
    assert cmd[0] == "env"
    prefix = cmd[:courtesy_idx]
    assert "MIN_AVAIL_GB=6" in prefix
    assert "MIN_FREE_GB=250" in prefix
    assert f"COURTESY_DIR={media_tmp_cache.resolve()}" in prefix
    assert "EST_MIN=25" in prefix
    assert "SYSSCOPE_MEM_MAX=6G" in prefix
    assert "SYSSCOPE_SWAP_MAX=1G" in prefix

    # CRITICAL: NO duplicate "--" after sysscope.sh
    assert cmd[sysscope_idx + 1] == "env"
    assert "--" not in cmd[sysscope_idx : sysscope_idx + 3]

    # Per-worker MPLCONFIGDIR & XDG_RUNTIME_DIR under tmp/workers/{worker_id}
    inner_env = [tok for tok in cmd[sysscope_idx + 2 :] if "=" in tok]
    inner_env_map = dict(tok.split("=", 1) for tok in inner_env)
    expected_worker_dir = str(media_tmp_cache.resolve() / "tmp" / "workers" / "worker_alpha")
    assert inner_env_map["MPLCONFIGDIR"].startswith(expected_worker_dir)
    assert inner_env_map["XDG_RUNTIME_DIR"].startswith(expected_worker_dir)

    # JAVA_TOOL_OPTIONS omitted unless include_jvm_opts=True (and always omitted on plane2a_shard)
    assert "JAVA_TOOL_OPTIONS" not in inner_env_map

    cmd_jvm = slot.build_command(["java", "-version"], include_jvm_opts=True)
    assert any(tok.startswith("JAVA_TOOL_OPTIONS=") for tok in cmd_jvm[sysscope_idx + 2 :])

    shard_slot = ComputeSlot(
        media_tmp_cache,
        workload="plane2a_shard",
        est_min=10,
        mem_available_bytes=8 * gib,
        worker_id="shard_0",
        repo_root=REPO_ROOT,
    )
    cmd_shard_default = shard_slot.build_command(["python", "-c", "pass"])
    cmd_shard_jvm_flag = shard_slot.build_command(["python", "-c", "pass"], include_jvm_opts=True)
    assert not any(tok.startswith("JAVA_TOOL_OPTIONS=") for tok in cmd_shard_default)
    assert not any(tok.startswith("JAVA_TOOL_OPTIONS=") for tok in cmd_shard_jvm_flag)

    # timeout_sec == 5400 strictly when legacy_arm_a=True
    legacy_slot = ComputeSlot(
        media_tmp_cache,
        workload="short_read",
        est_min=15,
        mem_available_bytes=8 * gib,
        legacy_arm_a=True,
        worker_id="arm_a",
        repo_root=REPO_ROOT,
    )
    assert legacy_slot.timeout_sec == 5400

    # run() checks projected blackout (capped at 3h) and retries rc in (3, 4, 5)
    sleeps: list[float] = []
    seen_timeouts: list[int | None] = []
    rc_seq = iter([5, 0])

    def fake_runner(argv, **kwargs):
        seen_timeouts.append(kwargs.get("timeout"))
        return subprocess.CompletedProcess(argv, next(rc_seq), "", "")

    # 03:40 overlaps [03:35, 05:20) -> ~100 min = 6000s sleep before launch
    now_in_blackout = datetime.datetime(2026, 12, 15, 3, 40, 0)
    res = legacy_slot.run(
        ["echo", "hi"],
        now_fn=lambda: now_in_blackout,
        sleep_fn=sleeps.append,
        runner=fake_runner,
        retry_sleep_sec=12.0,
    )
    assert res.returncode == 0
    assert seen_timeouts == [5400, 5400]
    assert len(sleeps) >= 2
    assert sleeps[0] == 6000  # 03:40 -> 05:20 = 100 min
    assert sleeps[1] == 12.0  # retry after rc=5


# ---------------------------------------------------------------------------
# (d) acquire_study_compute_lock concurrency & lock_held re-entrancy
# ---------------------------------------------------------------------------


def test_d_acquire_study_compute_lock_flock_and_no_systemctl(
    media_tmp_cache: pathlib.Path,
) -> None:
    with mock.patch("subprocess.run") as mock_subproc:
        with acquire_study_compute_lock(media_tmp_cache, stop_plane0=False) as lock:
            assert lock is not None
            # Concurrent acquisition must raise AlreadyRunningError without touching systemctl
            with pytest.raises(_conveyor.AlreadyRunningError):
                with acquire_study_compute_lock(media_tmp_cache, stop_plane0=False):
                    pass

            # Re-entrant child invocation with lock_held=True succeeds
            with acquire_study_compute_lock(
                media_tmp_cache, stop_plane0=False, lock_held=True
            ) as nested:
                assert nested is None

        mock_subproc.assert_not_called()

    # After context exits, lock can be acquired again cleanly
    with acquire_study_compute_lock(media_tmp_cache, stop_plane0=False) as lock2:
        assert lock2 is not None


# ---------------------------------------------------------------------------
# (e) CheckpointLedger multi-process concurrent appends + corrupted trailing line
# ---------------------------------------------------------------------------


def test_e_checkpoint_ledger_multiprocess_append_and_corrupted_tail(
    media_tmp_cache: pathlib.Path,
) -> None:
    ledger_path = media_tmp_cache / "tmp" / "test_ledger.jsonl"
    progress_md = media_tmp_cache / "tmp" / "sdd_progress.md"

    worker_code = (
        "import pathlib, sys\n"
        "from lib.resource_governor import CheckpointLedger\n"
        "ledger = CheckpointLedger(pathlib.Path(sys.argv[1]))\n"
        "wid = int(sys.argv[2])\n"
        "n = int(sys.argv[3])\n"
        "for i in range(n):\n"
        "    ledger.record({'key': f'w{wid}_item{i}', 'worker': wid, 'seq': i, 'status': 'done', 'pad': 'x' * 256})\n"
    )
    env = dict(os.environ)
    env["PYTHONPATH"] = f"{STUDY_DIR}{os.pathsep}{REPO_ROOT}"

    n_workers = 4
    n_per_worker = 25
    procs = [
        subprocess.Popen(
            [sys.executable, "-c", worker_code, str(ledger_path), str(w), str(n_per_worker)],
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        for w in range(n_workers)
    ]
    for p in procs:
        out, err = p.communicate(timeout=30)
        assert p.returncode == 0, f"worker failed: {err}\n{out}"

    raw_lines = ledger_path.read_text(encoding="utf-8").splitlines()
    assert len(raw_lines) == n_workers * n_per_worker
    # Every raw line must parse cleanly as valid JSON
    parsed_raw = [json.loads(line) for line in raw_lines]
    assert len(parsed_raw) == n_workers * n_per_worker

    ledger = CheckpointLedger(ledger_path)
    entries = ledger.load_entries()
    assert len(entries) == n_workers * n_per_worker
    assert ledger.is_done("w0_item0") is True
    assert ledger.is_done("w3_item24") is True
    assert ledger.is_done("missing_key") is False

    # Append a corrupted truncated trailing line and ensure load_entries skips it cleanly
    with open(ledger_path, "ab") as fh:
        fh.write(b'{"key":"truncated_entry","status":"do')
        fh.flush()

    entries_after_corruption = ledger.load_entries()
    assert len(entries_after_corruption) == n_workers * n_per_worker
    assert ledger.is_done("truncated_entry") is False
    assert ledger.is_done("w2_item12") is True

    # Test append_sdd_progress
    ledger.append_sdd_progress(progress_md, "- Task A1 progress entry")
    assert "- Task A1 progress entry" in progress_md.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# Targeted edge-case coverage: struct-update inheritance, blackout cap, stop_plane0, CLI
# ---------------------------------------------------------------------------


def test_struct_update_inheritance_overrides_resolved_before_fields() -> None:
    snippet = """
    pub const COMPAT_SWITCH_COUNT: usize = 3;
    pub const COMPAT_VARDICTJAVA_1_8_3: CompatProfile = CompatProfile {
        target: CompatTarget::VardictJava183,
        sw_a: false,
        sw_b: false,
        sw_c: false,
    };
    pub const COMPAT_V1_1: CompatProfile = CompatProfile {
        target: CompatTarget::V1_1,
        sw_a: true,
        ..COMPAT_VARDICTJAVA_1_8_3
    };
    pub const COMPAT_V1_2: CompatProfile = CompatProfile {
        target: CompatTarget::V1_2,
        sw_c: false,
        ..COMPAT_OFF
    };
    pub const COMPAT_V1_3: CompatProfile = CompatProfile {
        target: CompatTarget::V1_3,
        ..COMPAT_OFF
    };
    pub const COMPAT_OFF: CompatProfile = CompatProfile {
        target: CompatTarget::Off,
        sw_a: true,
        sw_b: true,
        sw_c: true,
    };
    impl CompatProfile {
        pub fn all_switches() -> [CompatSwitchSpec; COMPAT_SWITCH_COUNT] {
            [
                CompatSwitchSpec { index: 0, name: "sw_a", get: |p| p.sw_a, set: |p, v| p.sw_a = v },
                CompatSwitchSpec { index: 1, name: "sw_b", get: |p| p.sw_b, set: |p, v| p.sw_b = v },
                CompatSwitchSpec { index: 2, name: "sw_c", get: |p| p.sw_c, set: |p, v| p.sw_c = v },
            ]
        }
    }
    """
    switches, counts = parse_compat_profiles(snippet)
    assert len(switches) == 3
    assert counts == {"vardictjava": 0, "v1.1": 1, "v1.2": 2, "v1.3": 3, "off": 3}
    assert switches[0].targets["v1.1"] is True
    assert switches[1].targets["v1.1"] is False
    assert switches[2].targets["v1.2"] is False
    assert switches[2].targets["v1.3"] is True


def test_compute_slot_blackout_3h_cap_and_rc345_retries(
    media_tmp_cache: pathlib.Path,
) -> None:
    slot = ComputeSlot(
        media_tmp_cache,
        workload="deep_or_long_read",
        est_min=200,  # 01:00 + 200m overlaps 03:35..05:20 (raw wait 15600s > 10800s cap)
        mem_available_bytes=8 * (1024**3),
        legacy_arm_a=False,
        worker_id="cap_test",
        repo_root=REPO_ROOT,
    )
    sleeps: list[float] = []
    rc_iter = iter([3, 4, 5, 0])

    def fake_runner(argv, **kwargs):
        assert kwargs.get("timeout") is None
        return subprocess.CompletedProcess(argv, next(rc_iter), "", "")

    now_before = datetime.datetime(2026, 12, 15, 1, 0, 0)
    res = slot.run(
        ["true"],
        now_fn=lambda: now_before,
        sleep_fn=sleeps.append,
        runner=fake_runner,
        retry_sleep_sec=5.0,
    )
    assert res.returncode == 0
    assert sleeps[0] == 10800  # capped to 3h
    assert 5.0 in sleeps


def test_acquire_study_compute_lock_stop_plane0_calls_conveyor_stop_first(
    media_tmp_cache: pathlib.Path,
) -> None:
    calls: list[list[str]] = []

    def fake_run(argv, **kwargs):
        calls.append(list(argv))
        return subprocess.CompletedProcess(argv, 0, "", "")

    with mock.patch("subprocess.run", side_effect=fake_run):
        with acquire_study_compute_lock(media_tmp_cache, stop_plane0=True) as lock:
            assert lock is not None
            assert len(calls) == 1
            assert calls[0][1].endswith("plane0_conveyor.py")
            assert calls[0][2] == "stop"


def test_engine_introspector_cli_runs_without_pythonpath(
    media_tmp_cache: pathlib.Path,
) -> None:
    out_json = media_tmp_cache / "tmp" / "cli_caps_check.json"
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)
    res = subprocess.run(
        [
            sys.executable,
            "-W",
            "error",
            "-m",
            "lib.engine_introspector",
            "--out",
            str(out_json),
            "--repo-root",
            str(REPO_ROOT),
            "--bin",
            str(READONLY_BIN),
        ],
        cwd=str(REPO_ROOT),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"stderr={res.stderr}\nstdout={res.stdout}"
    data = json.loads(out_json.read_text(encoding="utf-8"))
    assert data["switch_count"] >= 57
    assert data["cli_entry_count"] >= 97
    assert data["live_help_ok"] is True

    # Direct script execution without PYTHONPATH must also work via sys.path guard
    direct_res = subprocess.run(
        [
            sys.executable,
            str(STUDY_DIR / "lib" / "engine_introspector.py"),
            "--help",
        ],
        cwd=str(REPO_ROOT),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    assert direct_res.returncode == 0, f"direct stderr={direct_res.stderr}\nstdout={direct_res.stdout}"


def test_conftest_zero_spill_redirects_tmp_path_under_media_backups(tmp_path: pathlib.Path) -> None:
    import tempfile

    if STUDY_CACHE_DIR.is_dir():
        resolved = tmp_path.resolve()
        assert str(resolved).startswith("/mnt/media_backups/"), (
            f"tmp_path leaked outside /mnt/media_backups/: {resolved}"
        )
        assert str(pathlib.Path(tempfile.gettempdir()).resolve()).startswith("/mnt/media_backups/")


# ---------------------------------------------------------------------------
# Task R1: ComputeSlot QoS throttling, minimal_mode_active promotion, & bridge exports
# ---------------------------------------------------------------------------


def test_conveyor_reexports_media_qos_symbols() -> None:
    for sym in (
        "QoSTier",
        "MediaQoSSnapshot",
        "StudyNetworkQoSBudget",
        "probe_media_qos_snapshot",
        "solve_study_network_qos",
        "QoSHysteresisController",
        "wait_for_media_qos_clear",
    ):
        assert hasattr(_conveyor, sym), f"lib._conveyor missing QoS re-export: {sym}"


def test_compute_slot_qos_throttled_and_minimal_mode_active_promotion(
    media_tmp_cache: pathlib.Path,
) -> None:
    gib = 1024**3
    snap_cls = _conveyor.MediaQoSSnapshot

    def _snap(**overrides: object):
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
            "load_1min": 2.0,
            "load_shed_applied": False,
            "domain_backup_saturated": False,
            "domain_backup_util_pct": 0.0,
            "domain_backup_total_mb_s": 0.0,
            "backup_or_maintenance_lock_active": False,
            "in_maintenance_blackout": False,
        }
        base.update(overrides)
        return snap_cls(**base)

    # 1. Compute contention (transcode / Live TV / load_shed / DOMAIN_BACKUP saturated / backup lock / load>=18)
    #    forces tier == "qos_throttled" across ALL 4 workloads even when 24 GiB RAM + minimal_mode_active!
    throttled_expected = {
        "short_read": ("4G", 2, ["-th", "2"], None),
        "deep_or_long_read": ("4G", 2, ["-th", "2"], None),
        "aardvark": ("4G", 1, ["--threads", "1"], None),
        "plane2a_shard": ("800M", 1, [], "256MB"),
    }
    for workload, exp in throttled_expected.items():
        slot_th = ComputeSlot(
            media_tmp_cache,
            workload=workload,  # type: ignore[arg-type]
            est_min=15,
            mem_available_bytes=24 * gib,
            worker_id="qos_th",
            repo_root=REPO_ROOT,
            qos_snapshot=_snap(minimal_mode_active=True, video_transcode_count=1),
        )
        assert slot_th.tier == "qos_throttled"
        assert slot_th.memory_max == exp[0]
        assert slot_th.threads == exp[1]
        assert slot_th.thread_args == exp[2]
        assert slot_th.duckdb_memory_limit == exp[3]

    for trigger_kwargs in (
        {"domain_backup_saturated": True},
        {"backup_or_maintenance_lock_active": True},
        {"load_shed_applied": True},
        {"livetv_count": 1, "is_video_streaming": True},
        {"high_bitrate_4k_count": 1, "is_video_streaming": True},
        {"load_1min": 19.5},
    ):
        slot_trig = ComputeSlot(
            media_tmp_cache,
            workload="short_read",
            mem_available_bytes=24 * gib,
            worker_id="qos_trig",
            repo_root=REPO_ROOT,
            qos_snapshot=_snap(**trigger_kwargs),
        )
        assert slot_trig.tier == "qos_throttled", f"Expected qos_throttled for {trigger_kwargs}"

    # 2. minimal_mode_active promotion at 16 GiB (>= 14 GiB floor, < 22 GiB default threshold),
    #    while safely staying "baseline" at 8 GiB to avoid 12G memcg OOM.
    slot_16g_normal = ComputeSlot(
        media_tmp_cache,
        workload="short_read",
        mem_available_bytes=16 * gib,
        worker_id="w16n",
        repo_root=REPO_ROOT,
        qos_snapshot=_snap(minimal_mode_active=False),
    )
    assert slot_16g_normal.tier == "baseline"

    slot_16g_minimal = ComputeSlot(
        media_tmp_cache,
        workload="short_read",
        mem_available_bytes=16 * gib,
        worker_id="w16m",
        repo_root=REPO_ROOT,
        qos_snapshot=_snap(minimal_mode_active=True),
    )
    assert slot_16g_minimal.tier == "minimal_sprint"
    assert slot_16g_minimal.threads == 10
    assert slot_16g_minimal.memory_max == "12G"

    slot_8g_minimal = ComputeSlot(
        media_tmp_cache,
        workload="short_read",
        mem_available_bytes=8 * gib,
        worker_id="w8m",
        repo_root=REPO_ROOT,
        qos_snapshot=_snap(minimal_mode_active=True),
    )
    assert slot_8g_minimal.tier == "baseline"

    # 3. TeamViewer + Audiobookshelf audio-only MUST NOT force ComputeSlot into qos_throttled
    slot_tv_abs = ComputeSlot(
        media_tmp_cache,
        workload="short_read",
        mem_available_bytes=8 * gib,
        worker_id="wtv",
        repo_root=REPO_ROOT,
        qos_snapshot=_snap(teamviewer_active=True, audio_only_abs_excluded=True),
    )
    assert slot_tv_abs.tier == "baseline"

    # 4. ComputeSlot.run() yields while backup lock / DOMAIN_BACKUP saturation active
    run_snaps = iter([_snap(backup_or_maintenance_lock_active=True), _snap()])
    run_sleeps: list[float] = []
    res = slot_tv_abs.run(
        ["echo", "ok"],
        now_fn=lambda: datetime.datetime(2026, 12, 15, 14, 0, 0),
        sleep_fn=run_sleeps.append,
        runner=lambda argv, **kw: subprocess.CompletedProcess(argv, 0, "ok\n", ""),
        qos_probe_fn=lambda: next(run_snaps),
        qos_poll_sec=3.0,
    )
    assert res.returncode == 0
    assert run_sleeps == [3.0]


# ---------------------------------------------------------------------------
# Task R3: Forward-compatible dynamic COMPAT_* discovery & --allow-detached-bin
# ---------------------------------------------------------------------------


def test_forward_compat_dynamic_compat_v2_0_and_detached_bin_introspection(
    media_tmp_cache: pathlib.Path,
) -> None:
    # 1. Dynamic COMPAT_* discovery across 58 switches with frozen 0 / 32 / 53 / 57 pins + COMPAT_V2_0
    sw_names = [f"sw_{i:02d}" for i in range(58)]
    fields_false = "\n".join(f"        {n}: false," for n in sw_names)
    fields_true = "\n".join(f"        {n}: true," for n in sw_names)
    v11_overrides = "\n".join(f"        {n}: true," for n in sw_names[:32])
    v12_overrides = "\n".join(f"        {n}: false," for n in sw_names[53:])
    v13_overrides = f"        {sw_names[57]}: false,"
    all_sw_entries = "\n".join(
        f'                CompatSwitchSpec {{ index: {i}, name: "{n}", get: |p| p.{n}, set: |p, v| p.{n} = v }},'
        for i, n in enumerate(sw_names)
    )
    snippet_58 = f"""
    pub const COMPAT_SWITCH_COUNT: usize = 58;
    pub const COMPAT_VARDICTJAVA_1_8_3: CompatProfile = CompatProfile {{
        target: CompatTarget::VardictJava183,
{fields_false}
    }};
    pub const COMPAT_V1_1: CompatProfile = CompatProfile {{
        target: CompatTarget::V1_1,
{v11_overrides}
        ..COMPAT_VARDICTJAVA_1_8_3
    }};
    pub const COMPAT_V1_2: CompatProfile = CompatProfile {{
        target: CompatTarget::V1_2,
{v12_overrides}
        ..COMPAT_OFF
    }};
    pub const COMPAT_V1_3: CompatProfile = CompatProfile {{
        target: CompatTarget::V1_3,
{v13_overrides}
        ..COMPAT_OFF
    }};
    pub const COMPAT_V2_0: CompatProfile = CompatProfile {{
        target: CompatTarget::V2_0,
        ..COMPAT_OFF
    }};
    pub const COMPAT_OFF: CompatProfile = CompatProfile {{
        target: CompatTarget::Off,
{fields_true}
    }};
    impl CompatProfile {{
        pub fn all_switches() -> [CompatSwitchSpec; COMPAT_SWITCH_COUNT] {{
            [
{all_sw_entries}
            ]
        }}
    }}
    """
    switches, counts = parse_compat_profiles(snippet_58)
    assert len(switches) == 58
    assert counts == {
        "vardictjava": 0,
        "v1.1": 32,
        "v1.2": 53,
        "v1.3": 57,
        "v2.0": 58,
        "off": 58,
    }
    assert switches[57].targets["v1.3"] is False
    assert switches[57].targets["v2.0"] is True
    assert switches[57].targets["off"] is True

    # 2. Detached candidate binary v2.0.0-rc1 with --preset rna|crispr|umi-duplex
    mock_bin = media_tmp_cache / "tmp" / "vardictrust-v2.0.0-rc1"
    mock_bin.parent.mkdir(parents=True, exist_ok=True)
    mock_bin.write_text(
        "#!/usr/bin/env bash\n"
        'if [[ "${1:-}" == "--version" ]]; then\n'
        '  echo "vardictrust 2.0.0-rc1"\n'
        "  exit 0\n"
        "fi\n"
        "cat <<'EOF'\n"
        "Usage: vardictrust [OPTIONS] [BED]\n\n"
        "Arguments:\n"
        "  [BED]  Positional BED file\n\n"
        "Options:\n"
        "      --preset <PRESET>  Clinical workflow preset ('wgs', 'wes', 'amplicon', 'ctdna', 'hifi', 'ont', 'rna', 'crispr', or 'umi-duplex')\n"
        "      --pileup-sort\n"
        "      --hotspot[=<SPEC>]\n"
        "      --orientation-bias[=<SPEC>]\n"
        "      --noise-model[=<SPEC>]\n"
        "      --methylation\n"
        "      --stats-json <FILE>\n"
        "      --tbi\n"
        "      --csi\n"
        "EOF\n",
        encoding="utf-8",
    )
    mock_bin.chmod(0o755)

    # Without allow_detached_bin, version mismatch against REPO_ROOT fails closed
    with pytest.raises(ValueError, match="allow-detached-bin"):
        introspect_main_head(REPO_ROOT, bin_path=mock_bin, allow_detached_bin=False)

    # With allow_detached_bin=True against REPO_ROOT: merges live --help presets & flags detached_binary=True
    caps_det = introspect_main_head(REPO_ROOT, bin_path=mock_bin, allow_detached_bin=True)
    assert caps_det.detached_binary is True
    assert caps_det.binary_version == "vardictrust 2.0.0-rc1"
    assert caps_det.live_help_ok is True
    assert {"rna", "crispr", "umi-duplex"} <= set(caps_det.workflow_preset_tokens)

    # Source-less repo_root + allow_detached_bin=True also succeeds cleanly via CLI --allow-detached-bin
    empty_repo = media_tmp_cache / "tmp" / "empty_repo_for_detached"
    empty_repo.mkdir(parents=True, exist_ok=True)
    out_json = media_tmp_cache / "tmp" / "detached_caps.json"
    res = subprocess.run(
        [
            sys.executable,
            "-m",
            "lib.engine_introspector",
            "--repo-root",
            str(empty_repo),
            "--bin",
            str(mock_bin),
            "--allow-detached-bin",
            "--out",
            str(out_json),
        ],
        cwd=str(STUDY_DIR),
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"stderr={res.stderr}\nstdout={res.stdout}"
    det_data = json.loads(out_json.read_text(encoding="utf-8"))
    assert det_data["detached_binary"] is True
    assert det_data["binary_version"] == "vardictrust 2.0.0-rc1"
    assert {"rna", "crispr", "umi-duplex"} <= set(det_data["workflow_preset_tokens"])


def test_git_ancestry_isolated_repo(media_tmp_cache: pathlib.Path) -> None:
    """
    Deterministically verify introspect_main_head() git ancestry detection
    (git_head, is_ancestor_origin_main, is_ancestor_v1_3_0) against an isolated
    temp git repo across all True/False topologies without depending on ambient
    origin/main movement in the live worktree.
    """
    repo = media_tmp_cache / "tmp" / "git_ancestry_isolated_repo"
    repo.mkdir(parents=True, exist_ok=True)
    for rel_name in ("Cargo.toml", "crates", "README.md", "docs"):
        os.symlink(REPO_ROOT / rel_name, repo / rel_name)

    def _git(*args: str) -> str:
        res = subprocess.run(
            ["git", "-C", str(repo), *args],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=True,
        )
        return res.stdout.strip()

    def _commit(label: str) -> str:
        marker = repo / "marker.txt"
        marker.write_text(f"{label}\n", encoding="utf-8")
        _git("add", "marker.txt")
        _git("commit", "-q", "-m", label)
        return _git("rev-parse", "HEAD")

    _git("init", "-q")
    _git("config", "user.name", "Study Test")
    _git("config", "user.email", "study@test.local")
    _git("config", "commit.gpgsign", "false")
    _git("config", "tag.gpgsign", "false")

    # c0 (pre-v1.3.0) -> c1 (annotated tag v1.3.0) -> c2 (branch point / initial origin/main) -> c3 (feature HEAD)
    c0 = _commit("c0 pre-v1.3.0")
    c1 = _commit("c1 v1.3.0 release")
    _git("tag", "-a", "v1.3.0", "-m", "VarDictRust v1.3.0", c1)
    c2 = _commit("c2 origin/main branch point")
    _git("update-ref", "refs/remotes/origin/main", c2)
    c3 = _commit("c3 feature head")

    # 1. Feature HEAD descended from both origin/main and v1.3.0
    caps_ahead = introspect_main_head(repo, bin_path=READONLY_BIN)
    assert caps_ahead.git_head == c3
    assert caps_ahead.is_ancestor_origin_main is True
    assert caps_ahead.is_ancestor_v1_3_0 is True

    # 2. HEAD exactly at origin/main (and descended from v1.3.0)
    _git("checkout", "-q", c2)
    caps_at_main = introspect_main_head(repo, bin_path=READONLY_BIN)
    assert caps_at_main.git_head == c2
    assert caps_at_main.is_ancestor_origin_main is True
    assert caps_at_main.is_ancestor_v1_3_0 is True

    # 3. origin/main advances to c4 after branch-off while feature HEAD stays at c3
    c4 = _commit("c4 origin/main advanced")
    _git("update-ref", "refs/remotes/origin/main", c4)
    _git("checkout", "-q", c3)
    caps_behind_main = introspect_main_head(repo, bin_path=READONLY_BIN)
    assert caps_behind_main.git_head == c3
    assert caps_behind_main.is_ancestor_origin_main is False
    assert caps_behind_main.is_ancestor_v1_3_0 is True

    # 4. HEAD prior to v1.3.0 tag and origin/main
    _git("checkout", "-q", c0)
    caps_pre_tag = introspect_main_head(repo, bin_path=READONLY_BIN)
    assert caps_pre_tag.git_head == c0
    assert caps_pre_tag.is_ancestor_origin_main is False
    assert caps_pre_tag.is_ancestor_v1_3_0 is False

    # 5. Missing origin/main remote-tracking ref returns False without failing
    _git("update-ref", "-d", "refs/remotes/origin/main")
    _git("checkout", "-q", c3)
    caps_no_origin = introspect_main_head(repo, bin_path=READONLY_BIN)
    assert caps_no_origin.git_head == c3
    assert caps_no_origin.is_ancestor_origin_main is False
    assert caps_no_origin.is_ancestor_v1_3_0 is True



