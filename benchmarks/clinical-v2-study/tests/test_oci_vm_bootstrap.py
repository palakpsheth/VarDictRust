# Real-data provenance: /mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/oci/infra_manifest.json
# and pinned clinical-v2-study tool manifests (env/study-cli-tools.yml, env/study-clair3.yml, pyproject.toml, uv.lock).
from __future__ import annotations

import ast
import base64
import os
from pathlib import Path
import shutil
import subprocess
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR, STUDY_DIR, validate_media_backups_path
from lib.oci_vm_bootstrap import (
    DEFAULT_OAUTH_REFRESH_INTERVAL_SEC,
    MAX_CLOUD_INIT_BASE64_BYTES,
    MAX_DRAIN_X86_DEADMAN_SEC,
    MAX_OAUTH_REFRESH_INTERVAL_SEC,
    MAX_WORKER_DEADMAN_SEC,
    OCI_INSTANCE_METADATA_MAX_BYTES,
    PINNED_OCI_CONTAINER_IMAGES,
    REMOTE_TMPFS_RCLONE_CONF,
    REMOTE_TMPFS_RCLONE_DIR,
    assert_cloud_init_has_no_secrets,
    push_rclone_conf_and_ledgers_to_vm_tmpfs,
    render_home_oauth_refresh_systemd_units,
    render_worker_cloud_init,
)


@pytest.fixture
def oci_tmp_dir():
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_oci_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def test_zero_top_level_oci_sdk_import_bootstrap():
    src = (STUDY_DIR / "lib" / "oci_vm_bootstrap.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name != "oci" and not alias.name.startswith("oci."), f"Forbidden oci SDK import: {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            assert mod != "oci" and not mod.startswith("oci."), f"Forbidden oci SDK import: {mod}"


def test_cloud_init_tmpfs_under_media_backups_instance_principal_and_40m_oauth(oci_tmp_dir, monkeypatch):
    # Review Focus #2: RAM tmpfs under /mnt/media_backups/, Instance-Principal dead-man, full Plane 1 & A1 toolchains, 40m OAuth
    assert validate_media_backups_path(REMOTE_TMPFS_RCLONE_DIR, label="remote_tmpfs_dir") == Path(REMOTE_TMPFS_RCLONE_DIR)
    assert validate_media_backups_path(REMOTE_TMPFS_RCLONE_CONF, label="remote_tmpfs_conf") == Path(REMOTE_TMPFS_RCLONE_CONF)
    assert DEFAULT_OAUTH_REFRESH_INTERVAL_SEC == 2400.0
    assert MAX_OAUTH_REFRESH_INTERVAL_SEC == 2700.0
    assert MAX_WORKER_DEADMAN_SEC == 259200
    assert PINNED_OCI_CONTAINER_IMAGES == {
        "deepsomatic": "google/deepsomatic:1.11.0",
        "clairs": "hkubal/clairs:v0.4.1",
    }

    # compute_x86 cloud-init
    x86_ci = render_worker_cloud_init("compute_x86", runtime_max_sec=86400)
    assert x86_ci.startswith("#cloud-config")
    assert_cloud_init_has_no_secrets(x86_ci)
    assert REMOTE_TMPFS_RCLONE_DIR in x86_ci
    assert "/etc/fstab" in x86_ci
    assert "tmpfs" in x86_ci and "size=16m" in x86_ci and "mode=0700" in x86_ci
    assert "VARDICTRUST_CLOUD_BURST=1" in x86_ci
    assert "SKIP_BLACKOUT=1" in x86_ci
    assert "STUDY_OCI_PATH_OVERRIDE=1" in x86_ci
    assert "data-root" in x86_ci and "/mnt/media_backups/" in x86_ci
    assert "env/study-cli-tools.yml" in x86_ci
    assert "env/study-clair3.yml" in x86_ci
    assert "pyproject.toml" in x86_ci
    assert "uv.lock" in x86_ci
    assert "aardvark-v1.3.0-x86_64-unknown-linux-gnu.tar.gz" in x86_ci
    assert "/conda-cli/bin/aardvark" in x86_ci
    assert "VarDictJava" in x86_ci
    assert "google/deepsomatic:1.11.0" in x86_ci
    assert "hkubal/clairs:v0.4.1" in x86_ci
    assert "vardictrust-deadman.service" in x86_ci
    assert "RuntimeMaxSec=86400" in x86_ci
    assert "oci compute instance terminate --auth instance_principal --preserve-boot-volume false --force" in x86_ci
    assert "fgumi=0.9.0" in x86_ci
    assert "fgumi=3.1.2" not in x86_ci
    assert "/usr/local/sbin/vardictrust-cloud-init-bootstrap.sh" in x86_ci
    assert "/var/lib/cloud/instance/vardictrust_bootstrap_ok" in x86_ci
    try:
        import yaml  # type: ignore[import-untyped]
    except ImportError:
        yaml = None
    if yaml is not None:
        parsed_x86 = yaml.safe_load(x86_ci)
        assert isinstance(parsed_x86, dict) and "mounts" in parsed_x86 and "write_files" in parsed_x86 and "runcmd" in parsed_x86
        assert "bzip2" in parsed_x86["packages"] and "unzip" in parsed_x86["packages"]

    # Opt-out of unseen SoC containers & 72h dead-man max cap
    x86_72h = render_worker_cloud_init("compute_x86", runtime_max_sec=259200)
    assert "RuntimeMaxSec=259200" in x86_72h
    x86_no_soc = render_worker_cloud_init("compute_x86", runtime_max_sec=43200, include_unseen_soc_containers=False)
    assert "google/deepsomatic:1.11.0" not in x86_no_soc
    assert "hkubal/clairs:v0.4.1" not in x86_no_soc
    assert "RuntimeMaxSec=43200" in x86_no_soc

    # Dead-man guardrails & path validation
    with pytest.raises(ValueError):
        render_worker_cloud_init("compute_x86", runtime_max_sec=259201)
    with pytest.raises(ValueError):
        render_worker_cloud_init("compute_x86", runtime_max_sec=0)
    with pytest.raises(ValueError):
        render_worker_cloud_init("compute_x86", runtime_max_sec=3600, block_mount_point="/run/user/1000")

    # drain_a1 cloud-init (Always-Free ARM64)
    a1_ci = render_worker_cloud_init("drain_a1", runtime_max_sec=0)
    assert a1_ci.startswith("#cloud-config")
    assert_cloud_init_has_no_secrets(a1_ci)
    assert REMOTE_TMPFS_RCLONE_DIR in a1_ci
    assert "/etc/fstab" in a1_ci and "tmpfs" in a1_ci and "size=16m" in a1_ci
    assert "rclone=1.76.0" in a1_ci
    assert "samtools=1.24" in a1_ci
    assert "aarch64" in a1_ci and "vardictrust" in a1_ci
    assert "aardvark" not in a1_ci
    assert "deepsomatic" not in a1_ci
    assert "clairs" not in a1_ci
    assert "RuntimeMaxSec" not in a1_ci
    assert "vardictrust-deadman.service" not in a1_ci
    assert "/usr/local/sbin/vardictrust-cloud-init-bootstrap.sh" in a1_ci
    assert "/var/lib/cloud/instance/vardictrust_bootstrap_ok" in a1_ci
    if yaml is not None:
        parsed_a1 = yaml.safe_load(a1_ci)
        assert isinstance(parsed_a1, dict) and "mounts" in parsed_a1 and "runcmd" in parsed_a1
        assert "bzip2" in parsed_a1["packages"] and "unzip" in parsed_a1["packages"]

    # Home-host 40m systemd --user units
    ssh_key = oci_tmp_dir / "oci_vm_ed25519"
    ssh_key.write_text("DUMMY_KEY_FILE_FOR_PATH_TEST\n", encoding="utf-8")
    os.chmod(ssh_key, 0o600)
    units = render_home_oauth_refresh_systemd_units(
        vm_ip="10.42.1.15",
        ssh_key_path=ssh_key,
        cache_dir=oci_tmp_dir,
        interval_min=40,
    )
    service_txt = next(v for k, v in units.items() if k.endswith(".service"))
    timer_txt = next(v for k, v in units.items() if k.endswith(".timer"))
    assert_cloud_init_has_no_secrets(service_txt)
    assert_cloud_init_has_no_secrets(timer_txt)
    assert "OnUnitActiveSec=40m" in timer_txt
    assert "WantedBy=timers.target" in timer_txt
    assert "BatchMode=yes" in service_txt
    assert "ConnectTimeout=15" in service_txt
    assert "10.42.1.15" in service_txt
    assert "WantedBy=default.target" in service_txt

    with pytest.raises(ValueError):
        render_home_oauth_refresh_systemd_units(vm_ip="10.42.1.15", ssh_key_path=ssh_key, cache_dir=oci_tmp_dir, interval_min=46)
    with pytest.raises(ValueError):
        render_home_oauth_refresh_systemd_units(vm_ip="10.42.1.15", ssh_key_path=ssh_key, cache_dir=oci_tmp_dir, interval_min=0)

    # Atomic 0400 SSH stdin push + peer ledger sync
    conf_dir = oci_tmp_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    local_conf = conf_dir / "rclone.conf"
    dummy_secret = "-".join(["DUMMY", "AAAA", "0000"])
    dummy_access = ".".join(["dummy", "aaaa", "0000"])
    dummy_refresh = "/".join(["1", "", "0aaaa0000"])
    dummy_folder = "0000_dummy_folder_placeholder"
    fake_conf_text = (
        "[vardictrust_gdrive]\n"
        "type = drive\n"
        f"client_secret = {dummy_secret}\n"
        f'token = {{"access_token":"{dummy_access}","refresh_token":"{dummy_refresh}"}}\n'
        f"root_folder_id = {dummy_folder}\n"
    )
    local_conf.write_text(fake_conf_text, encoding="utf-8")
    os.chmod(local_conf, 0o600)

    peer_ledger = oci_tmp_dir / "drive_upload_ledger.jsonl"
    peer_ledger.write_text('{"bytes_uploaded": 1024, "item_id": "P2_HPC5_ILM1_SampleA_SRR13289963", "timestamp": 1797500000.0}\n', encoding="utf-8")

    refresh_calls: list[tuple[str, str]] = []

    def fake_refresh(cache_dir_arg, rclone_config=None):
        refresh_calls.append((str(cache_dir_arg), str(rclone_config)))
        return base64.b64encode(fake_conf_text.encode("utf-8")).decode("ascii")

    monkeypatch.setattr("lib.oci_vm_bootstrap._refresh_and_read_rclone_conf_b64", fake_refresh)

    ssh_invocations: list[tuple[list[str], str]] = []

    def fake_ssh_runner(cmd, **kw):
        ssh_invocations.append((list(cmd), str(kw.get("input") or "")))
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    receipt = push_rclone_conf_and_ledgers_to_vm_tmpfs(
        "10.42.1.15",
        ssh_key,
        local_conf,
        peer_ledger_paths=[peer_ledger],
        cache_dir=oci_tmp_dir,
        runner=fake_ssh_runner,
    )
    assert len(refresh_calls) == 1
    assert len(ssh_invocations) == 2
    conf_cmd, conf_stdin = ssh_invocations[0]
    ledger_cmd, ledger_stdin = ssh_invocations[1]
    assert dummy_secret not in " ".join(conf_cmd)
    assert dummy_access not in " ".join(conf_cmd)
    assert dummy_access in conf_stdin
    assert "chmod 0400" in conf_cmd[-1]
    assert "mv -f" in conf_cmd[-1]
    assert "mountpoint -q" in conf_cmd[-1]
    assert REMOTE_TMPFS_RCLONE_DIR in conf_cmd[-1]
    assert "logs/peer_ledgers" in ledger_cmd[-1]
    assert "P2_HPC5_ILM1_SampleA_SRR13289963" in ledger_stdin
    receipt_json = str(receipt)
    assert dummy_secret not in receipt_json
    assert dummy_access not in receipt_json
    assert receipt["ok"] is True
    assert receipt["remote_mode"] == "0400"
    assert len(receipt["synced_peer_ledgers"]) == 1


@pytest.mark.parametrize(
    "bad_token",
    [
        "access_token",
        "refresh_token",
        "client_secret",
        "root_folder_id",
        "vardictrust_gdrive",
    ],
)
def test_assert_cloud_init_has_no_secrets_rejects_plaintext_and_base64(bad_token):
    plain = f"#cloud-config\nwrite_files:\n  - content: {bad_token}=abc123\n"
    with pytest.raises(ValueError):
        assert_cloud_init_has_no_secrets(plain)

    b64_payload = base64.b64encode(f"[section]\n{bad_token} = leaked_value_12345\n".encode("utf-8")).decode("ascii")
    encoded_ci = f"#cloud-config\nwrite_files:\n  - encoding: b64\n    content: {b64_payload}\n"
    with pytest.raises(ValueError):
        assert_cloud_init_has_no_secrets(encoded_ci)

    b64_exact = base64.b64encode(bad_token.encode("utf-8")).decode("ascii")
    assigned_ci = f"#cloud-config\nruncmd:\n  - [ bash, -lc, 'TOKEN={b64_exact}' ]\n"
    with pytest.raises(ValueError):
        assert_cloud_init_has_no_secrets(assigned_ci)


def test_push_rclone_conf_redacts_secrets_on_ssh_error(oci_tmp_dir, monkeypatch):
    ssh_key = oci_tmp_dir / "oci_vm_ed25519"
    ssh_key.write_text("DUMMY_KEY\n", encoding="utf-8")
    conf_dir = oci_tmp_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    local_conf = conf_dir / "rclone.conf"
    dummy_secret = "-".join(["DUMMY", "BBBB", "9999"])
    dummy_access = ".".join(["dummy", "bbbb", "8888"])
    secret_conf = (
        "[vardictrust_gdrive]\n"
        f"client_secret = {dummy_secret}\n"
        f'token = {{"access_token":"{dummy_access}"}}\n'
    )
    local_conf.write_text(secret_conf, encoding="utf-8")

    monkeypatch.setattr(
        "lib.oci_vm_bootstrap._refresh_and_read_rclone_conf_b64",
        lambda *_a, **_kw: base64.b64encode(secret_conf.encode("utf-8")).decode("ascii"),
    )

    def failing_ssh(cmd, **kw):
        return subprocess.CompletedProcess(
            cmd,
            255,
            stdout="",
            stderr=f"ssh failure echoing {dummy_secret} and {dummy_access}",
        )

    with pytest.raises(RuntimeError) as exc_info:
        push_rclone_conf_and_ledgers_to_vm_tmpfs(
            "10.42.1.15",
            ssh_key,
            local_conf,
            cache_dir=oci_tmp_dir,
            runner=failing_ssh,
        )
    assert dummy_secret not in str(exc_info.value)
    assert dummy_access not in str(exc_info.value)
    assert "<REDACTED>" in str(exc_info.value)


def test_proactive_oauth_expiry_reset_and_drain_x86_cloud_init(oci_tmp_dir, monkeypatch):
    from datetime import datetime, timedelta, timezone
    import json
    import time
    from lib.modal_plane0_burst import (
        _force_expire_rclone_token_if_needed,
        _refresh_and_read_rclone_conf_b64,
        parse_rclone_token_expiry_epoch,
    )
    from lib.oci_vm_bootstrap import MAX_DRAIN_X86_DEADMAN_SEC, render_drain_daemon_systemd_unit

    # 1. drain_x86 cloud-init (1 OCPU / 4 GB E5.Flex trial fallback head) + Restart=always systemd unit
    assert MAX_DRAIN_X86_DEADMAN_SEC == 7 * 86400
    x86_drain_ci = render_worker_cloud_init("drain_x86", runtime_max_sec=MAX_DRAIN_X86_DEADMAN_SEC)
    assert x86_drain_ci.startswith("#cloud-config")
    assert_cloud_init_has_no_secrets(x86_drain_ci)
    assert "uname -m" in x86_drain_ci and "x86_64" in x86_drain_ci
    assert "linux-64" in x86_drain_ci
    assert "vardictrust-deadman.service" in x86_drain_ci
    assert f"RuntimeMaxSec={MAX_DRAIN_X86_DEADMAN_SEC}" in x86_drain_ci
    assert "vardictrust-oci-drain.service" in x86_drain_ci
    assert "Restart=always" in x86_drain_ci
    assert "drain-loop" in x86_drain_ci and "--continuous" in x86_drain_ci
    assert "/usr/local/sbin/vardictrust-cloud-init-bootstrap.sh" in x86_drain_ci
    assert "/var/lib/cloud/instance/vardictrust_bootstrap_ok" in x86_drain_ci
    try:
        import yaml  # type: ignore[import-untyped]
    except ImportError:
        yaml = None
    if yaml is not None:
        parsed_drain_x86 = yaml.safe_load(x86_drain_ci)
        assert "bzip2" in parsed_drain_x86["packages"] and "unzip" in parsed_drain_x86["packages"]

    drain_unit = render_drain_daemon_systemd_unit(oci_tmp_dir)
    assert_cloud_init_has_no_secrets(drain_unit)
    assert "Restart=always" in drain_unit and "RestartSec=30" in drain_unit

    with pytest.raises(ValueError):
        render_worker_cloud_init("drain_x86", runtime_max_sec=0)
    with pytest.raises(ValueError):
        render_worker_cloud_init("drain_x86", runtime_max_sec=MAX_DRAIN_X86_DEADMAN_SEC + 1)

    # 2. Proactive < 50m OAuth expiry reset forces rclone about refresh & restores original bytes on failure
    now_ts = time.time()
    conf_dir = oci_tmp_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    conf_p = conf_dir / "rclone.conf"
    short_exp = (datetime.fromtimestamp(now_ts, tz=timezone.utc) + timedelta(minutes=12)).isoformat()
    fresh_exp = (datetime.fromtimestamp(now_ts, tz=timezone.utc) + timedelta(minutes=59)).isoformat()
    orig_tok = json.dumps({"access_token": "tok_old_0001", "expiry": short_exp}, separators=(",", ":"))
    orig_text = f"[vardictrust_gdrive]\ntype = drive\ntoken = {orig_tok}\n"
    conf_p.write_text(orig_text, encoding="utf-8")
    os.chmod(conf_p, 0o600)

    parsed_short = parse_rclone_token_expiry_epoch(orig_text)
    assert parsed_short is not None and abs(parsed_short - (now_ts + 720.0)) < 2.0

    # Fresh 59m token should NOT be rewritten (even under default 55m proactive refresh threshold)
    fresh_text = f"[vardictrust_gdrive]\ntype = drive\ntoken = {json.dumps({'access_token': 'tok_new_0002', 'expiry': fresh_exp})}\n"
    conf_p.write_text(fresh_text, encoding="utf-8")
    assert _force_expire_rclone_token_if_needed(conf_p, min_remaining_ttl_sec=3000.0, now_epoch=now_ts) is None
    assert _force_expire_rclone_token_if_needed(conf_p, now_epoch=now_ts) is None

    # 52m token (typical remaining TTL when an 8m refresh timer fires) MUST be proactively
    # force-expired under the default 55m (3300s) threshold so drain_a1 never drops < 50m (3000s).
    mid_exp = (datetime.fromtimestamp(now_ts, tz=timezone.utc) + timedelta(minutes=52)).isoformat()
    mid_text = f"[vardictrust_gdrive]\ntype = drive\ntoken = {json.dumps({'access_token': 'tok_mid_0003', 'expiry': mid_exp})}\n"
    conf_p.write_text(mid_text, encoding="utf-8")
    mid_backup = _force_expire_rclone_token_if_needed(conf_p, now_epoch=now_ts)
    assert mid_backup == mid_text.encode("utf-8")
    assert "1970-01-01T00:00:00Z" in conf_p.read_text(encoding="utf-8")

    # Short 12m token MUST be forced to 1970-01-01T00:00:00Z before rclone about, and rolled back on failure
    conf_p.write_text(orig_text, encoding="utf-8")
    seen_during_about: list[str] = []

    def fail_about(cmd, **kw):
        seen_during_about.append(conf_p.read_text(encoding="utf-8"))
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="network unreachable")

    monkeypatch.setattr("lib.modal_plane0_burst.subprocess.run", fail_about)
    with pytest.raises(RuntimeError, match="pre-refresh failed"):
        _refresh_and_read_rclone_conf_b64(oci_tmp_dir, rclone_config=conf_p)
    assert len(seen_during_about) == 1
    assert "1970-01-01T00:00:00Z" in seen_during_about[0]
    assert conf_p.read_text(encoding="utf-8") == orig_text  # rolled back cleanly


def test_push_rclone_conf_shell_command_executes_and_overwrites_0400_atomically(oci_tmp_dir, monkeypatch):
    import stat

    ssh_key = oci_tmp_dir / "oci_vm_ed25519"
    ssh_key.write_text("DUMMY_KEY\n", encoding="utf-8")
    os.chmod(ssh_key, 0o600)

    local_conf_dir = oci_tmp_dir / "local_rclone"
    local_conf_dir.mkdir(parents=True, exist_ok=True)
    local_conf = local_conf_dir / "rclone.conf"
    payload_v1 = "[vardictrust_gdrive]\ntype = drive\nscope = drive\n# v1\n"
    payload_v2 = "[vardictrust_gdrive]\ntype = drive\nscope = drive\n# v2-refreshed\n"
    local_conf.write_text(payload_v1, encoding="utf-8")
    os.chmod(local_conf, 0o600)

    peer_ledger = oci_tmp_dir / "drive_upload_ledger.jsonl"
    peer_ledger.write_text('{"bytes_uploaded": 2048, "item_id": "SMOKE_ITEM", "timestamp": 1797500000.0}\n', encoding="utf-8")

    remote_tmpfs_dir = oci_tmp_dir / "sim_tmpfs" / "xdg_config" / "rclone"
    remote_tmpfs_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(remote_tmpfs_dir, 0o700)
    remote_tmpfs_conf = remote_tmpfs_dir / "rclone.conf"
    remote_peer_dir = oci_tmp_dir / "sim_tmpfs" / "logs" / "peer_ledgers"

    # Pre-seed a stale 0-byte 0400 temp file (like the umask-0377 leftover) with old mtime
    stale_tmp = remote_tmpfs_dir / ".rclone.conf.stale0"
    stale_tmp.write_text("", encoding="utf-8")
    os.chmod(stale_tmp, 0o400)
    old_ts = stale_tmp.stat().st_mtime - 600.0
    os.utime(stale_tmp, (old_ts, old_ts))

    def _local_bash_runner(cmd, **kw):
        remote_script = str(cmd[-1])
        # Replace only `mountpoint -q` with `test -d` so unprivileged local bash runs the exact generated pipeline
        assert "umask 0177" in remote_script or "umask 0077" in remote_script
        assert "umask 0377" not in remote_script
        local_script = remote_script.replace("mountpoint -q", "test -d")
        return subprocess.run(
            ["/bin/bash", "-c", local_script],
            input=kw.get("input"),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=30,
            check=False,
        )

    # First push: initial 0400 write + stale temp sweep + 0600 peer ledger
    r1 = push_rclone_conf_and_ledgers_to_vm_tmpfs(
        "10.42.1.15",
        ssh_key,
        local_conf,
        peer_ledger_paths=[peer_ledger],
        remote_tmpfs_path=str(remote_tmpfs_conf),
        remote_peer_ledger_dir=str(remote_peer_dir),
        refresh_first=False,
        cache_dir=oci_tmp_dir,
        runner=_local_bash_runner,
    )
    assert r1["ok"] is True
    assert remote_tmpfs_conf.is_file()
    assert stat.S_IMODE(remote_tmpfs_conf.stat().st_mode) == 0o400
    assert remote_tmpfs_conf.read_text(encoding="utf-8") == payload_v1
    assert not stale_tmp.exists()
    assert list(remote_tmpfs_dir.glob(".rclone.conf.*")) == []

    dst_peer = remote_peer_dir / peer_ledger.name
    assert dst_peer.is_file()
    assert stat.S_IMODE(dst_peer.stat().st_mode) == 0o600
    assert "SMOKE_ITEM" in dst_peer.read_text(encoding="utf-8")

    # Second push: overwrite existing read-only 0400 rclone.conf atomically
    local_conf.write_text(payload_v2, encoding="utf-8")
    r2 = push_rclone_conf_and_ledgers_to_vm_tmpfs(
        "10.42.1.15",
        ssh_key,
        local_conf,
        peer_ledger_paths=[peer_ledger],
        remote_tmpfs_path=str(remote_tmpfs_conf),
        remote_peer_ledger_dir=str(remote_peer_dir),
        refresh_first=False,
        cache_dir=oci_tmp_dir,
        runner=_local_bash_runner,
    )
    assert r2["ok"] is True
    assert stat.S_IMODE(remote_tmpfs_conf.stat().st_mode) == 0o400
    assert remote_tmpfs_conf.read_text(encoding="utf-8") == payload_v2
    assert list(remote_tmpfs_dir.glob(".rclone.conf.*")) == []


def test_bootcmd_deadman_opt_oci_venv_deadline_clamp_rest_fallback_and_fleet_oauth_push(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Real-data provenance: live PAYG promo hard deadline 2027-01-13T00:00:00Z (OCS-10528018)
    # and live Phase-1 worker state lifecycle (BOOTSTRAPPING / RUNNING / WAITING_GATE_G).
    import json
    import threading
    from lib.drive_archive import _parse_iso_epoch
    from lib.oci_vm_bootstrap import refresh_and_push_rclone_conf_to_fleet

    # 1. compute_x86 cloud-init: bootcmd BEFORE packages, /opt/vardictrust/oci-venv + $CACHE/oci-venv symlink,
    #    vardictrust-deadman.service preserved, volume 20->0 VPU + post-2027-01-13 compartmentId sweep BEFORE
    #    5x retry self-terminate + IMDSv2+openssl REST fallback, and usermod -aG docker ubuntu.
    ci = render_worker_cloud_init("compute_x86", runtime_max_sec=86400)
    assert_cloud_init_has_no_secrets(ci)
    assert "vardictrust-deadman.service" in ci
    assert "bootcmd:" in ci
    assert ci.index("bootcmd:") < ci.index("packages:")
    assert "/opt/vardictrust/oci-venv" in ci
    assert "ln -sfn /opt/vardictrust/oci-venv /mnt/media_backups/vardictrust-clinical-v2-study-cache/oci-venv" in ci
    assert "usermod -aG docker ubuntu" in ci
    assert "2027-01-13T00:00:00Z" in ci
    assert "openssl" in ci
    assert "169.254.169.254/opc/v2/identity" in ci
    assert "--vpus-per-gb 0" in ci
    assert "compartmentId" in ci
    # Volume downgrade + post-2027-01-13 sweep MUST appear before self-terminate of $INSTANCE_OCID in self-terminate script
    vpu_idx = ci.index("--vpus-per-gb 0")
    term_self_idx = ci.rindex('--instance-id "$INSTANCE_OCID"')
    assert vpu_idx < term_self_idx
    assert "for attempt in 1 2 3 4 5" in ci

    # 2. Render-time RuntimeMaxSec clamping to hard_deadline_utc (2027-01-13T00:00:00Z)
    near_dl_now = (_parse_iso_epoch("2027-01-13T00:00:00Z") or 0.0) - 7200.0  # 2h before Day-27 deadline
    clamped_ci = render_worker_cloud_init(
        "drain_x86",
        runtime_max_sec=7 * 86400,
        hard_deadline_utc="2027-01-13T00:00:00Z",
        now_epoch=near_dl_now,
    )
    assert_cloud_init_has_no_secrets(clamped_ci)
    assert "RuntimeMaxSec=7200" in clamped_ci
    assert clamped_ci.index("bootcmd:") < clamped_ci.index("packages:")

    try:
        import yaml  # type: ignore[import-untyped]
    except ImportError:
        yaml = None
    if yaml is not None:
        parsed = yaml.safe_load(ci)
        assert isinstance(parsed, dict) and "bootcmd" in parsed and "packages" in parsed
        bootcmd_sh = parsed["bootcmd"][0][2]
        assert "systemctl start --no-block vardictrust-deadman.service" in bootcmd_sh
        assert "systemctl enable --now vardictrust-deadman.service" not in bootcmd_sh
        assert subprocess.run(["/bin/bash", "-n"], input=bootcmd_sh, text=True, capture_output=True).returncode == 0
        parsed_clamped = yaml.safe_load(clamped_ci)
        assert isinstance(parsed_clamped, dict) and "bootcmd" in parsed_clamped
        clamped_bootcmd_sh = parsed_clamped["bootcmd"][0][2]
        assert "systemctl start --no-block vardictrust-deadman.service" in clamped_bootcmd_sh
        assert "systemctl enable --now vardictrust-deadman.service" not in clamped_bootcmd_sh
        wf_by_path = {entry["path"]: entry["content"] for entry in parsed["write_files"]}
        deadman_sh = wf_by_path["/usr/local/bin/vardictrust-oci-self-terminate.sh"]
        bootstrap_sh = wf_by_path["/usr/local/sbin/vardictrust-cloud-init-bootstrap.sh"]
        assert subprocess.run(["/bin/bash", "-n"], input=deadman_sh, text=True, capture_output=True).returncode == 0
        assert subprocess.run(["/bin/bash", "-n"], input=bootstrap_sh, text=True, capture_output=True).returncode == 0
        py_rest = deadman_sh.split("<<'PY_REST_FALLBACK'\n", 1)[1].split("\nPY_REST_FALLBACK", 1)[0]
        ast.parse(py_rest)

    # 3. refresh_and_push_rclone_conf_to_fleet: isolated Head push (try/except) + BOOTSTRAPPING/RUNNING/WAITING_GATE_G
    #    parallelized via ThreadPoolExecutor(max_workers=8)
    ssh_key = oci_tmp_dir / "oci_vm_ed25519"
    ssh_key.write_text("DUMMY_KEY\n", encoding="utf-8")
    os.chmod(ssh_key, 0o600)

    conf_dir = oci_tmp_dir / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    local_conf = conf_dir / "rclone.conf"
    sample_conf = "[vardictrust_gdrive]\ntype = drive\nscope = drive\n"
    local_conf.write_text(sample_conf, encoding="utf-8")
    os.chmod(local_conf, 0o600)

    refresh_count = 0

    def _fake_refresh(cache_dir_arg, rclone_config=None):
        nonlocal refresh_count
        refresh_count += 1
        return base64.b64encode(sample_conf.encode("utf-8")).decode("ascii")

    monkeypatch.setattr("lib.oci_vm_bootstrap._refresh_and_read_rclone_conf_b64", _fake_refresh)

    state_file = oci_tmp_dir / "logs" / "oci_phase1_state.json"
    state_file.parent.mkdir(parents=True, exist_ok=True)
    state_file.write_text(
        json.dumps(
            {
                "workers": {
                    "w01": {"worker_id": "w01", "state": "BOOTSTRAPPING", "public_ip": "10.42.1.21"},
                    "w02": {"worker_id": "w02", "state": "RUNNING", "public_ip": "10.42.1.22"},
                    "w03": {"worker_id": "w03", "state": "WAITING_GATE_G", "public_ip": "10.42.1.23"},
                    "w04": {"worker_id": "w04", "state": "COMPLETED", "public_ip": "10.42.1.24"},
                }
            }
        ),
        encoding="utf-8",
    )

    pushed_ips: list[str] = []
    thread_ids: set[int] = set()
    lock = threading.Lock()
    barrier = threading.Barrier(3, timeout=5.0)

    def _fake_push(vm_ip, *a, **kw):
        if vm_ip == "10.42.1.10":
            raise RuntimeError("Head drain_x86 unreachable during A1.Flex migration")
        try:
            barrier.wait()
        except threading.BrokenBarrierError:
            pass
        with lock:
            pushed_ips.append(str(vm_ip))
            thread_ids.add(threading.get_ident())
        assert kw.get("refresh_first") is False
        return {"ok": True, "vm_ip": vm_ip, "remote_mode": "0400"}

    fleet_rep = refresh_and_push_rclone_conf_to_fleet(
        "10.42.1.10",
        ssh_key,
        local_conf,
        phase1_state_file=state_file,
        cache_dir=oci_tmp_dir,
        max_workers=8,
        push_fn=_fake_push,
    )
    assert refresh_count == 1
    assert fleet_rep["head_ok"] is False
    assert fleet_rep["ok"] is True
    assert set(pushed_ips) == {"10.42.1.21", "10.42.1.22", "10.42.1.23"}
    assert "10.42.1.24" not in pushed_ips  # COMPLETED skipped
    assert len(thread_ids) >= 2  # concurrent ThreadPoolExecutor execution
    assert [w["vm_ip"] for w in fleet_rep["worker_pushes"]] == ["10.42.1.21", "10.42.1.22", "10.42.1.23"]


def test_all_cloud_init_roles_fit_oci_32kb_metadata_cap():
    from unittest.mock import patch

    cases = [
        ("compute_x86", MAX_WORKER_DEADMAN_SEC, True),
        ("compute_x86", MAX_WORKER_DEADMAN_SEC, False),
        ("drain_x86", MAX_DRAIN_X86_DEADMAN_SEC, True),
        ("drain_a1", 0, True),
    ]
    for role, runtime_max_sec, include_unseen in cases:
        ci = render_worker_cloud_init(
            role,
            runtime_max_sec=runtime_max_sec,
            include_unseen_soc_containers=include_unseen,
        )
        assert_cloud_init_has_no_secrets(ci)
        b64 = len(base64.b64encode(ci.encode("utf-8")))
        assert b64 <= MAX_CLOUD_INIT_BASE64_BYTES, (
            f"{role} (include_unseen={include_unseen}) b64={b64} > {MAX_CLOUD_INIT_BASE64_BYTES}"
        )
        assert b64 + 512 <= OCI_INSTANCE_METADATA_MAX_BYTES, (
            f"{role} (include_unseen={include_unseen}) b64+512={b64 + 512} > {OCI_INSTANCE_METADATA_MAX_BYTES}"
        )
        if role in ("compute_x86", "drain_x86"):
            assert ci.count("PY_REST_FALLBACK") == 2
        else:
            assert ci.count("PY_REST_FALLBACK") == 0

    with patch("lib.oci_vm_bootstrap.MAX_CLOUD_INIT_BASE64_BYTES", 1024):
        with pytest.raises(ValueError, match="MAX_CLOUD_INIT_BASE64_BYTES"):
            render_worker_cloud_init("drain_a1", runtime_max_sec=0)


def test_drain_daemon_unit_start_limit_in_unit_and_cli_without_pysam():
    import subprocess
    import sys
    from pathlib import Path
    from lib.oci_vm_bootstrap import OPT_OCI_VENV_DIR, render_drain_daemon_systemd_unit

    unit_text = render_drain_daemon_systemd_unit()
    assert_cloud_init_has_no_secrets(unit_text)
    unit_sec, _, svc_sec = unit_text.partition("[Service]")
    assert "StartLimitIntervalSec=0" in unit_sec
    assert "StartLimitIntervalSec=0" not in svc_sec
    assert f"Environment=PATH={OPT_OCI_VENV_DIR}/bin:" in svc_sec

    study_dir = Path(__file__).resolve().parent.parent
    proc = subprocess.run(
        [sys.executable, "-c", "import sys; sys.modules['pysam'] = None; import lib.oci_burst_cli; print('IMPORT_OK')"],
        cwd=str(study_dir),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"stderr={proc.stderr}"
    assert "IMPORT_OK" in proc.stdout





