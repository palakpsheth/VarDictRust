#!/usr/bin/env python3
"""
Red-Green TDD suite for Task R1:
- Pure-stdlib Media-Stack QoS Engine (scripts/plane0_conveyor.py -> lib/_conveyor.py -> lib/media_qos_bridge.py)
- 18-field MediaQoSSnapshot, 90s stale fail-open, Blanket ABS exclusion
- Read-only /dev/shm/locks/ detection via stat inode + /proc/locks + PID liveness (zero lock writes)
- All 7 StudyNetworkQoSBudget tiers
- 45s QoSHysteresisController
- wait_for_media_qos_clear
- lib/confusion_eval.py HGVS_UTA_ONLINE=1 QoS pacing
"""

from __future__ import annotations

import dataclasses
import datetime
import fcntl
import json
import os
import pathlib
import subprocess
import sys
import time
import uuid

import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
VARDICTJAVA_HS37D5 = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hs37d5.fa"

from lib.confusion_eval import evaluate_nccn_tier1_biomarker_gate  # noqa: E402
from lib.media_qos_bridge import (  # noqa: E402
    BACKUP_ENGINE_LOCK_NAME,
    NIGHTLY_MAINT_LOCK_NAME,
    MediaQoSSnapshot,
    QoSHysteresisController,
    StudyNetworkQoSBudget,
    probe_media_qos_snapshot,
    solve_study_network_qos,
    wait_for_media_qos_clear,
)


@pytest.fixture
def media_tmp_dir(tmp_path: pathlib.Path) -> pathlib.Path:
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        d = resolved / "qos_tdd"
        d.mkdir(parents=True, exist_ok=True)
        return d
    fallback = STUDY_CACHE_DIR / "tmp" / f"pytest_r1_{uuid.uuid4().hex[:10]}"
    fallback.mkdir(parents=True, exist_ok=True)
    return fallback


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
        "load_1min": 1.5,
        "load_shed_applied": False,
        "domain_backup_saturated": False,
        "domain_backup_util_pct": 0.0,
        "domain_backup_total_mb_s": 0.0,
        "backup_or_maintenance_lock_active": False,
        "in_maintenance_blackout": False,
    }
    base.update(overrides)
    return MediaQoSSnapshot(**base)  # type: ignore[arg-type]


def test_media_qos_snapshot_has_exact_18_frozen_fields() -> None:
    fields = dataclasses.fields(MediaQoSSnapshot)
    assert len(fields) == 18
    snap = _make_snapshot()
    with pytest.raises(dataclasses.FrozenInstanceError):
        snap.teamviewer_active = True  # type: ignore[misc]


def test_blanket_abs_exclusion_never_throttles_study(media_tmp_dir: pathlib.Path) -> None:
    now = 1_800_000_000.0
    state_file = media_tmp_dir / "media_streaming_state.json"
    state_file.write_text(
        json.dumps(
            {
                "is_streaming": True,  # Even if producer erroneously flagged streaming, ABS-only must be excluded
                "active_stream_count": 1,
                "video_stream_count": 0,
                "audio_stream_count": 1,
                "video_transcode_count": 0,
                "remote_video_count": 0,
                "local_video_count": 0,
                "active_services": ["Audiobookshelf"],
                "streams": [
                    {
                        "service": "Audiobookshelf",
                        "title": "Everything Happens So Much",
                        "state": "playing",
                        "bandwidth_kbps": 128,
                        "is_local": False,
                        "is_video": False,
                        "is_video_transcode": False,
                    },
                    {
                        "service": "Audiobookshelf",
                        "title": "Leviathan Wakes",
                        "state": "paused",
                        "bandwidth_kbps": 128,
                        "is_local": False,
                        "is_video": False,
                        "is_video_transcode": False,
                    },
                ],
                "storage_bus_metrics": {
                    "DOMAIN_BACKUP": {
                        "total_mb_s": 0.0,
                        "peak_util_pct": 0.0,
                        "saturated": False,
                    }
                },
                "load_1min": 2.4,
                "load_shed_applied": False,
                "teamviewer_active": False,
                "teamviewer_throttle_applied": False,
                "updated_at": now - 4.0,
            }
        ),
        encoding="utf-8",
    )

    snap = probe_media_qos_snapshot(
        state_paths=(state_file,),
        minimal_mode_paths=(media_tmp_dir / "no_minimal.flag",),
        lock_dir=media_tmp_dir / "empty_locks",
        now_epoch=now,
        now_dt=datetime.datetime(2026, 12, 15, 14, 0, 0),
    )
    assert snap.state_fresh is True
    assert snap.is_video_streaming is False
    assert snap.audio_only_abs_excluded is True
    assert snap.remote_video_count == 0
    assert snap.local_video_count == 0
    budget = solve_study_network_qos(snap)
    assert budget.tier == "normal_idle"
    assert budget.download_mb_s == 25
    assert budget.rclone_bwlimit == "16M:30M"

    # Under minimal mode + ABS audio only -> still minimal_sprint!
    min_flag = media_tmp_dir / "media_stack_minimal_mode.flag"
    min_flag.write_text(json.dumps({"active": True, "entered_at": now - 60}), encoding="utf-8")
    snap_min = probe_media_qos_snapshot(
        state_paths=(state_file,),
        minimal_mode_paths=(min_flag,),
        lock_dir=media_tmp_dir / "empty_locks",
        now_epoch=now,
        now_dt=datetime.datetime(2026, 12, 15, 14, 0, 0),
    )
    assert snap_min.minimal_mode_active is True
    assert snap_min.audio_only_abs_excluded is True
    assert solve_study_network_qos(snap_min).tier == "minimal_sprint"


def test_stale_missing_and_corrupt_state_fail_open(media_tmp_dir: pathlib.Path) -> None:
    now = 1_800_000_000.0
    day_dt = datetime.datetime(2026, 12, 15, 14, 0, 0)

    # 1. Missing state file -> fail open to normal_idle
    snap_missing = probe_media_qos_snapshot(
        state_paths=(media_tmp_dir / "missing1.json", media_tmp_dir / "missing2.json"),
        minimal_mode_paths=(media_tmp_dir / "no_min.flag",),
        lock_dir=media_tmp_dir / "no_locks",
        now_epoch=now,
        now_dt=day_dt,
        loadavg_fn=lambda: 1.0,
    )
    assert snap_missing.state_fresh is False
    assert snap_missing.state_age_sec is None
    assert snap_missing.is_video_streaming is False
    assert solve_study_network_qos(snap_missing).tier == "normal_idle"

    # 2. Stale (>90s) LiveTV state -> fail open (stale heartbeat ignored)
    stale_file = media_tmp_dir / "stale.json"
    stale_file.write_text(
        json.dumps(
            {
                "is_streaming": True,
                "streams": [
                    {"service": "Plex", "state": "playing", "is_video": True, "is_livetv": True, "is_local": False}
                ],
                "teamviewer_active": True,
                "load_shed_applied": True,
                "storage_bus_metrics": {"DOMAIN_BACKUP": {"saturated": True, "peak_util_pct": 99.0, "total_mb_s": 400.0}},
                "updated_at": now - 95.0,
            }
        ),
        encoding="utf-8",
    )
    snap_stale = probe_media_qos_snapshot(
        state_paths=(stale_file,),
        minimal_mode_paths=(media_tmp_dir / "no_min.flag",),
        lock_dir=media_tmp_dir / "no_locks",
        now_epoch=now,
        now_dt=day_dt,
        loadavg_fn=lambda: 1.0,
    )
    assert snap_stale.state_fresh is False
    assert snap_stale.state_age_sec == pytest.approx(95.0)
    assert snap_stale.livetv_count == 0
    assert snap_stale.teamviewer_active is False
    assert snap_stale.domain_backup_saturated is False
    assert solve_study_network_qos(snap_stale).tier == "normal_idle"

    # 3. Primary corrupt JSON falls back to secondary fresh file
    corrupt_file = media_tmp_dir / "corrupt.json"
    corrupt_file.write_text("{truncated", encoding="utf-8")
    fallback_file = media_tmp_dir / "fallback.json"
    fallback_file.write_text(
        json.dumps({"is_streaming": False, "teamviewer_active": True, "updated_at": now - 5.0}),
        encoding="utf-8",
    )
    snap_fb = probe_media_qos_snapshot(
        state_paths=(corrupt_file, fallback_file),
        minimal_mode_paths=(media_tmp_dir / "no_min.flag",),
        lock_dir=media_tmp_dir / "no_locks",
        now_epoch=now,
        now_dt=day_dt,
        loadavg_fn=lambda: 1.0,
    )
    assert snap_fb.state_fresh is True
    assert snap_fb.teamviewer_active is True
    assert solve_study_network_qos(snap_fb).tier == "interactive_tv_or_lan"


def test_readonly_proc_locks_detection_never_writes_lock_dir(media_tmp_dir: pathlib.Path) -> None:
    now = 1_800_000_000.0
    day_dt = datetime.datetime(2026, 12, 15, 14, 0, 0)
    lock_dir = media_tmp_dir / "ro_locks"
    lock_dir.mkdir(parents=True, exist_ok=True)

    # 1. Read-only directory (0555) with no lock files -> zero writes, returns False
    os.chmod(lock_dir, 0o555)
    try:
        snap_empty = probe_media_qos_snapshot(
            state_paths=(media_tmp_dir / "absent.json",),
            minimal_mode_paths=(media_tmp_dir / "absent_min.flag",),
            lock_dir=lock_dir,
            now_epoch=now,
            now_dt=day_dt,
            loadavg_fn=lambda: 1.0,
        )
        assert snap_empty.backup_or_maintenance_lock_active is False
        assert list(lock_dir.iterdir()) == []
    finally:
        os.chmod(lock_dir, 0o755)

    # 2. Real kernel fcntl.flock on media_stack_backup_engine.lock detected via real /proc/locks
    backup_lock = lock_dir / BACKUP_ENGINE_LOCK_NAME
    fd = os.open(str(backup_lock), os.O_CREAT | os.O_RDWR, 0o644)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        snap_held = probe_media_qos_snapshot(
            state_paths=(media_tmp_dir / "absent.json",),
            minimal_mode_paths=(media_tmp_dir / "absent_min.flag",),
            lock_dir=lock_dir,
            now_epoch=now,
            now_dt=day_dt,
            loadavg_fn=lambda: 1.0,
        )
        assert snap_held.backup_or_maintenance_lock_active is True
        budget_held = solve_study_network_qos(snap_held)
        assert budget_held.tier == "paused_bus_or_backup"
        assert budget_held.defer_heavy_io is True
    finally:
        fcntl.flock(fd, fcntl.LOCK_UN)
        os.close(fd)

    # 3. After unlock, leftover empty lock file is NOT treated as active
    snap_released = probe_media_qos_snapshot(
        state_paths=(media_tmp_dir / "absent.json",),
        minimal_mode_paths=(media_tmp_dir / "absent_min.flag",),
        lock_dir=lock_dir,
        now_epoch=now,
        now_dt=day_dt,
        loadavg_fn=lambda: 1.0,
    )
    assert snap_released.backup_or_maintenance_lock_active is False

    # 4. Synthetic /proc/locks with matching inode checks PID liveness (dead PID -> False, live PID -> True)
    maint_lock = lock_dir / NIGHTLY_MAINT_LOCK_NAME
    maint_lock.write_text("999999\n", encoding="ascii")
    st = os.stat(maint_lock)
    dev_ino = f"{os.major(st.st_dev):02x}:{os.minor(st.st_dev):02x}:{st.st_ino}"
    fake_proc_locks = media_tmp_dir / "fake_proc_locks"
    fake_proc_locks.write_text(
        f"1: FLOCK  ADVISORY  WRITE 999999 {dev_ino} 0 EOF\n",
        encoding="ascii",
    )
    snap_dead = probe_media_qos_snapshot(
        state_paths=(media_tmp_dir / "absent.json",),
        minimal_mode_paths=(media_tmp_dir / "absent_min.flag",),
        lock_dir=lock_dir,
        proc_locks_path=fake_proc_locks,
        pid_alive_fn=lambda _pid: False,
        now_epoch=now,
        now_dt=day_dt,
        loadavg_fn=lambda: 1.0,
    )
    assert snap_dead.backup_or_maintenance_lock_active is False

    snap_alive = probe_media_qos_snapshot(
        state_paths=(media_tmp_dir / "absent.json",),
        minimal_mode_paths=(media_tmp_dir / "absent_min.flag",),
        lock_dir=lock_dir,
        proc_locks_path=fake_proc_locks,
        pid_alive_fn=lambda pid: pid == 999999,
        now_epoch=now,
        now_dt=day_dt,
        loadavg_fn=lambda: 1.0,
    )
    assert snap_alive.backup_or_maintenance_lock_active is True


@pytest.mark.parametrize(
    ("overrides", "expected"),
    [
        (
            {"minimal_mode_active": True},
            ("minimal_sprint", 50, 32768, "32M:64M", 6, 3, 6, 6.0, 4, False),
        ),
        (
            {},
            ("normal_idle", 25, 16384, "16M:30M", 4, 2, 4, 4.0, 4, False),
        ),
        (
            {"teamviewer_active": True},
            ("interactive_tv_or_lan", 10, 4096, "4M:10M", 2, 1, 2, 3.0, 2, False),
        ),
        (
            {"is_video_streaming": True, "local_video_count": 1},
            ("interactive_tv_or_lan", 10, 4096, "4M:10M", 2, 1, 2, 3.0, 2, False),
        ),
        (
            {"is_video_streaming": True, "remote_video_count": 1},
            ("tier1_single_remote", 10, 1536, "1536k:10M", 2, 1, 2, 3.0, 2, False),
        ),
        (
            {"is_video_streaming": True, "remote_video_count": 2},
            ("tier2_multi_remote", 5, 768, "768k:5M", 1, 1, 2, 2.0, 2, False),
        ),
        (
            {"is_video_streaming": True, "livetv_count": 1},
            ("tier3_livetv_or_4k", 2, 256, "256k:2M", 1, 1, 2, 2.0, 1, False),
        ),
        (
            {"is_video_streaming": True, "remote_video_count": 1, "high_bitrate_4k_count": 1},
            ("tier3_livetv_or_4k", 2, 256, "256k:2M", 1, 1, 2, 2.0, 1, False),
        ),
        (
            {"is_video_streaming": True, "remote_video_count": 3},
            ("tier3_livetv_or_4k", 2, 256, "256k:2M", 1, 1, 2, 2.0, 1, False),
        ),
        (
            {"domain_backup_saturated": True, "domain_backup_util_pct": 97.5, "domain_backup_total_mb_s": 390.0},
            ("paused_bus_or_backup", 1, 128, "128k:512k", 1, 1, 1, 1.0, 1, True),
        ),
        (
            {"backup_or_maintenance_lock_active": True, "minimal_mode_active": True},
            ("paused_bus_or_backup", 1, 128, "128k:512k", 1, 1, 1, 1.0, 1, True),
        ),
        (
            {"in_maintenance_blackout": True, "minimal_mode_active": True},
            ("paused_bus_or_backup", 1, 128, "128k:512k", 1, 1, 1, 1.0, 1, True),
        ),
        (
            {"load_shed_applied": True},
            ("paused_bus_or_backup", 1, 128, "128k:512k", 1, 1, 1, 1.0, 1, True),
        ),
    ],
)
def test_all_7_study_network_qos_budget_tiers(
    overrides: dict[str, object],
    expected: tuple[str, int, int, str, int, int, int, float, int, bool],
) -> None:
    snap = _make_snapshot(**overrides)
    b = solve_study_network_qos(snap)
    assert isinstance(b, StudyNetworkQoSBudget)
    actual = (
        b.tier,
        b.download_mb_s,
        b.upload_kib_s,
        b.rclone_bwlimit,
        b.max_connections,
        b.rclone_transfers,
        b.rclone_checkers,
        b.rclone_tpslimit,
        b.samtools_threads,
        b.defer_heavy_io,
    )
    assert actual == expected
    assert isinstance(b.reason, str) and len(b.reason) > 0


def test_qos_hysteresis_controller_immediate_tighten_and_45s_ramp_cooldown() -> None:
    clock = [100.0]
    ctrl = QoSHysteresisController(cooldown_sec=45.0, monotonic_fn=lambda: clock[0])

    idle_b = solve_study_network_qos(_make_snapshot())
    t3_b = solve_study_network_qos(_make_snapshot(is_video_streaming=True, livetv_count=1))
    t1_b = solve_study_network_qos(_make_snapshot(is_video_streaming=True, remote_video_count=1))

    # Start idle
    assert ctrl.update(idle_b).tier == "normal_idle"

    # Sudden Live TV spike -> immediate tighten with zero delay
    clock[0] = 105.0
    assert ctrl.update(t3_b).tier == "tier3_livetv_or_4k"

    # Stream ends at t=110 -> hold tier3 throughout < 45s cooldown
    clock[0] = 110.0
    assert ctrl.update(idle_b).tier == "tier3_livetv_or_4k"

    clock[0] = 140.0
    assert ctrl.update(idle_b).tier == "tier3_livetv_or_4k"

    clock[0] = 154.9
    assert ctrl.update(idle_b).tier == "tier3_livetv_or_4k"

    # At t=155.0 (45.0s elapsed) -> ramps back up to normal_idle
    clock[0] = 155.0
    assert ctrl.update(idle_b).tier == "normal_idle"

    # Spike to tier3, start relaxing, then re-spike resets cooldown timer
    clock[0] = 200.0
    assert ctrl.update(t3_b).tier == "tier3_livetv_or_4k"
    clock[0] = 210.0
    assert ctrl.update(idle_b).tier == "tier3_livetv_or_4k"
    clock[0] = 230.0
    assert ctrl.update(t1_b).tier == "tier3_livetv_or_4k"  # worsened vs pending idle -> resets timer to 230
    clock[0] = 260.0
    assert ctrl.update(idle_b).tier == "tier3_livetv_or_4k"  # only 30s since 230
    clock[0] = 275.0
    assert ctrl.update(idle_b).tier == "normal_idle"  # 45s since 230 -> ramps up


def test_wait_for_media_qos_clear_yields_then_resumes() -> None:
    snaps = iter(
        [
            _make_snapshot(domain_backup_saturated=True),
            _make_snapshot(backup_or_maintenance_lock_active=True),
            _make_snapshot(),
        ]
    )
    sleeps: list[float] = []
    pauses: list[str] = []

    budget = wait_for_media_qos_clear(
        poll_sec=7.5,
        probe_fn=lambda: next(snaps),
        sleep_fn=sleeps.append,
        on_pause=lambda b, _s: pauses.append(b.tier),
    )
    assert budget.tier == "normal_idle"
    assert sleeps == [7.5, 7.5]
    assert pauses == ["paused_bus_or_backup", "paused_bus_or_backup"]


def test_confusion_eval_hgvs_uta_online_paces_during_tier3_and_defer_io(
    media_tmp_dir: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Real VCF with a non-fixture locus so HGVS_UTA_ONLINE=1 exercises online UTA pacing
    vcf_path = media_tmp_dir / "novel_locus.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n"
        "chr12\t25245351\t.\tC\tG\t50\tPASS\tTYPE=SNV\tGT:AF\t0/1:0.25\n",
        encoding="utf-8",
    )
    seqrepo_dir = media_tmp_dir / "seqrepo"
    seqrepo_dir.mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("STUDY_CACHE_DIR", str(media_tmp_dir))
    monkeypatch.setenv("SEQREPO_DIR", str(seqrepo_dir))
    monkeypatch.setenv("HGVS_UTA_ONLINE", "1")

    snaps = iter(
        [
            _make_snapshot(is_video_streaming=True, livetv_count=1),  # tier3_livetv_or_4k -> must wait!
            _make_snapshot(),  # normal_idle -> proceed!
        ]
    )
    sleeps: list[float] = []

    def fake_probe() -> MediaQoSSnapshot:
        return next(snaps, _make_snapshot())

    rows = evaluate_nccn_tier1_biomarker_gate(
        vcf_path=vcf_path,
        ref_fa=VARDICTJAVA_HS37D5,
        qos_probe_fn=fake_probe,
        qos_sleep_fn=sleeps.append,
    )
    assert len(rows) == 11
    assert len(sleeps) >= 1, "HGVS_UTA_ONLINE=1 must pace online UTA calls during tier3_livetv_or_4k"
    assert any(r["network_calls"] >= 1 for r in rows)

    # Default offline mode must perform ZERO QoS sleeps and ZERO network calls
    monkeypatch.delenv("HGVS_UTA_ONLINE", raising=False)
    offline_sleeps: list[float] = []
    rows_off = evaluate_nccn_tier1_biomarker_gate(
        vcf_path=vcf_path,
        ref_fa=VARDICTJAVA_HS37D5,
        qos_probe_fn=lambda: _make_snapshot(domain_backup_saturated=True),
        qos_sleep_fn=offline_sleeps.append,
    )
    assert offline_sleeps == []
    assert all(r["network_calls"] == 0 for r in rows_off)


def test_media_qos_bridge_cli_status_runs_without_pythonpath() -> None:
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)
    res = subprocess.run(
        [sys.executable, str(STUDY_DIR / "lib" / "media_qos_bridge.py"), "--status"],
        cwd=str(REPO_ROOT),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    assert res.returncode == 0, f"stderr={res.stderr}\nstdout={res.stdout}"
    payload = json.loads(res.stdout)
    assert "snapshot" in payload and "budget" in payload
    assert len(payload["snapshot"]) == 18
    assert payload["budget"]["tier"] in (
        "minimal_sprint",
        "normal_idle",
        "interactive_tv_or_lan",
        "tier1_single_remote",
        "tier2_multi_remote",
        "tier3_livetv_or_4k",
        "paused_bus_or_backup",
    )


def test_crit2_minimal_mode_active_strictly_honors_active_false_and_exited_at(
    media_tmp_dir: pathlib.Path,
) -> None:
    """CRIT-2: exited minimal-mode state JSON with entered_at must NEVER stay stuck in minimal_sprint."""
    now = 1_800_000_000.0
    day_dt = datetime.datetime(2026, 12, 15, 14, 0, 0)

    def _probe(paths: tuple[pathlib.Path, ...]) -> MediaQoSSnapshot:
        return probe_media_qos_snapshot(
            state_paths=(media_tmp_dir / "absent_state.json",),
            minimal_mode_paths=paths,
            lock_dir=media_tmp_dir / "absent_locks",
            now_epoch=now,
            now_dt=day_dt,
            loadavg_fn=lambda: 1.0,
        )

    # 1. Explicit active=False with entered_at MUST return False (not minimal_sprint)
    f_inactive_entered = media_tmp_dir / "min_inactive_entered.json"
    f_inactive_entered.write_text(
        json.dumps({"active": False, "entered_at": now - 600, "exited_at": now - 60}),
        encoding="utf-8",
    )
    snap1 = _probe((f_inactive_entered,))
    assert snap1.minimal_mode_active is False
    assert solve_study_network_qos(snap1).tier == "normal_idle"

    # 2. Explicit active=False with entered_at and NO exited_at MUST still return False
    f_inactive_no_exit = media_tmp_dir / "min_inactive_no_exit.json"
    f_inactive_no_exit.write_text(
        json.dumps({"active": False, "entered_at": now - 600}),
        encoding="utf-8",
    )
    assert _probe((f_inactive_no_exit,)).minimal_mode_active is False

    # 3. No active key, BOTH entered_at and exited_at present -> exited -> False
    f_exited_only = media_tmp_dir / "min_exited_only.json"
    f_exited_only.write_text(
        json.dumps({"entered_at": now - 600, "exited_at": now - 60}),
        encoding="utf-8",
    )
    assert _probe((f_exited_only,)).minimal_mode_active is False

    # 4. Legacy format: BOTH active and exited_at absent, entered_at present -> infer True
    f_legacy_entered = media_tmp_dir / "min_legacy_entered.json"
    f_legacy_entered.write_text(json.dumps({"entered_at": now - 60}), encoding="utf-8")
    snap4 = _probe((f_legacy_entered,))
    assert snap4.minimal_mode_active is True
    assert solve_study_network_qos(snap4).tier == "minimal_sprint"

    # 5. Chained paths: first file active=False continues to second file active=True -> True
    f_active_true = media_tmp_dir / "min_active_true.json"
    f_active_true.write_text(json.dumps({"active": True}), encoding="utf-8")
    assert _probe((f_inactive_entered, f_active_true)).minimal_mode_active is True

