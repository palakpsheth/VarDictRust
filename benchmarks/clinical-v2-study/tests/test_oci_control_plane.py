# Real-data provenance: /mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/oci/infra_manifest.json
# and official Oracle SKU rates (B97384/B97385, B92306/B92307, B109529/B109530, B93297/B93298, B91961/B91962).
from __future__ import annotations

import ast
import json
import os
from pathlib import Path
import shutil
import subprocess
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR, STUDY_DIR
from lib.oci_control_plane import (
    DEFAULT_OCI_MANIFEST_PATH,
    DEFAULT_PHOENIX_AARCH64_IMAGE_OCID,
    DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
    MAX_OCI_BUDGET_USD,
    MAX_OCI_MONTHLY_EGRESS_BYTES,
    PHOENIX_ADS,
    SPAWN_CUTOFF_OCI_USD,
    OciCliRunner,
    OciSpendLedger,
    compute_block_volume_cost_usd,
    compute_vm_hourly_usd,
    load_oci_infra_manifest,
    reap_orphan_paid_resources,
    scale_block_volume_vpu,
)


@pytest.fixture
def oci_tmp_dir():
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_oci_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def test_zero_top_level_oci_sdk_import():
    src = (STUDY_DIR / "lib" / "oci_control_plane.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name != "oci" and not alias.name.startswith("oci."), f"Forbidden oci SDK import: {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            assert mod != "oci" and not mod.startswith("oci."), f"Forbidden oci SDK import: {mod}"


def test_shape_and_block_pricing_matches_verified_phoenix_rates():
    assert compute_vm_hourly_usd("VM.Standard.E5.Flex", 13, 104, preemptible=False, bill_boot_volume=False) == pytest.approx(0.598, abs=1e-4)
    assert compute_vm_hourly_usd("VM.Standard.E5.Flex", 13, 104, preemptible=True, bill_boot_volume=False) == pytest.approx(0.299, abs=1e-4)
    assert compute_vm_hourly_usd("VM.Standard.E5.Flex", 13, 104, preemptible=True, bill_boot_volume=True, boot_volume_gb=50.0) == pytest.approx(0.299 + (50.0 * 0.0425 / 720.0), abs=1e-5)
    assert compute_vm_hourly_usd("VM.Standard.E3.Flex", 16, 96, preemptible=True, bill_boot_volume=False) == pytest.approx(0.272, abs=1e-4)
    assert compute_vm_hourly_usd("VM.Standard3.Flex", 10, 100, preemptible=False, bill_boot_volume=False) == pytest.approx(0.550, abs=1e-4)
    assert compute_vm_hourly_usd("VM.Standard.A2.Flex", 10, 64, preemptible=True, bill_boot_volume=False) == pytest.approx(0.134, abs=1e-4)
    assert compute_vm_hourly_usd("VM.Standard.A1.Flex", 2, 12, preemptible=False, bill_boot_volume=False) == 0.0
    assert compute_vm_hourly_usd(
        "VM.Standard.A1.Flex",
        4,
        24,
        preemptible=False,
        bill_boot_volume=False,
        always_free_a1_ocpus=2.0,
        always_free_a1_ram_gbs=12.0,
    ) == pytest.approx(0.038, abs=1e-4)
    assert compute_vm_hourly_usd("VM.Standard.E2.1.Micro", 1, 1, preemptible=False, bill_boot_volume=False) == 0.0
    assert compute_block_volume_cost_usd(2.5 * 1024, 20, 2.5 * 24) == pytest.approx(12.69, abs=0.01)
    assert compute_block_volume_cost_usd(3.6 * 1024, 0, 5.5 * 24) == pytest.approx(17.24, abs=0.02)
    with pytest.raises(ValueError):
        compute_vm_hourly_usd("VM.Standard.NonExistent", 4, 16)


def test_live_schema_monotonic_anchor_usage_api_and_safe_orphan_reaper(oci_tmp_dir):
    # Review Focus #1: exact live infra_manifest.json schema, persisted Usage API anchor, UTC midnight query, safe reaper
    mf = oci_tmp_dir / "infra_manifest.json"
    mf.write_text(
        json.dumps(
            {
                "tenancy_name": "example-tenancy",
                "tenancy_ocid": "ocid1.tenancy.oc1..exampletenancy0000",
                "user_ocid": "ocid1.user.oc1..exampleuser0000",
                "region": "us-phoenix-1",
                "availability_domains": ["JkfB:PHX-AD-1", "JkfB:PHX-AD-2", "JkfB:PHX-AD-3"],
                "budget": {"budget_ocid": "ocid1.budget.oc1.phx.examplebudget0000"},
                "compartment_ocid": "ocid1.compartment.oc1..examplecompartment0000",
                "vcn_ocid": "ocid1.vcn.oc1.phx.examplevcn0000",
                "public_subnet_ocid": "ocid1.subnet.oc1.phx.examplesubnet0000",
                "ssh_private_key_path": str(oci_tmp_dir / "oci_vm_ed25519"),
                "ssh_public_key_path": str(oci_tmp_dir / "oci_vm_ed25519.pub"),
            }
        ),
        encoding="utf-8",
    )
    os.chmod(mf, 0o644)
    with pytest.raises(PermissionError):
        load_oci_infra_manifest(mf)
    os.chmod(mf, 0o600)
    loaded = load_oci_infra_manifest(mf)
    assert loaded.public_subnet_ocid.startswith("ocid1.subnet.oc1.phx.")
    assert loaded.budget_ocid.startswith("ocid1.budget.oc1.phx.")
    assert loaded.x86_64_image_ocid == DEFAULT_PHOENIX_X86_64_IMAGE_OCID
    assert loaded.aarch64_image_ocid == DEFAULT_PHOENIX_AARCH64_IMAGE_OCID

    if DEFAULT_OCI_MANIFEST_PATH.is_file():
        live_loaded = load_oci_infra_manifest(DEFAULT_OCI_MANIFEST_PATH, enforce_mode_0600=False)
        assert live_loaded.region == "us-phoenix-1"
        assert tuple(live_loaded.availability_domains) == PHOENIX_ADS
        assert live_loaded.public_subnet_ocid.startswith("ocid1.subnet.oc1.phx.")
        assert live_loaded.budget_ocid.startswith("ocid1.budget.oc1.phx.")

    ledger_path = oci_tmp_dir / "oci_spend_ledger.jsonl"
    ledger = OciSpendLedger(ledger_path)
    ledger.record(
        phase="phase1",
        resource_id="vm1",
        shape_or_sku="VM.Standard.E5.Flex",
        status="OK",
        elapsed_sec=3600,
        estimated_usd=180.0,
        conservative_usd=180.0,
    )
    assert ledger.anchor_oci_usage_spend(120.0) == pytest.approx(180.0)
    assert ledger.anchor_oci_usage_spend(216.0) == pytest.approx(216.0)
    # Persisted anchor survives reload
    reloaded = OciSpendLedger(ledger_path)
    assert reloaded.effective_spent_usd() == pytest.approx(216.0)
    assert reloaded.can_spawn(1.0) is False
    assert reloaded.can_spawn(0.0, next_egress_bytes=MAX_OCI_MONTHLY_EGRESS_BYTES + 1) is False

    calls: list[list[str]] = []

    class FakeRunner(OciCliRunner):
        def run_json(self, args, **kw):
            calls.append(list(args))
            if args[:3] == ["usage-api", "usage-summary", "request-summarized-usages"]:
                assert "--tenant-id" in args and "DAILY" in args and "COST" in args
                assert any(a.endswith("T00:00:00Z") for a in args)
                return {"data": {"items": [{"computed-amount": 42.5}, {"computed-amount": None}]}}
            if args[:3] == ["compute", "instance", "list"]:
                assert "--all" in args
                return {
                    "data": [
                        {"id": "ocid1.instance.a1", "shape": "VM.Standard.A1.Flex", "lifecycle-state": "RUNNING", "freeform-tags": {}},
                        {"id": "ocid1.instance.stopped", "shape": "VM.Standard.E5.Flex", "lifecycle-state": "STOPPED", "freeform-tags": {}},
                    ]
                }
            if args[:3] == ["bv", "volume", "list"]:
                assert "--all" in args
                return {
                    "data": [
                        {
                            "id": "ocid1.vol.staging",
                            "vpus-per-gb": 20,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": "2026-12-17T00:00:00Z",
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                    ]
                }
            if args[:3] in (
                ["compute", "volume-attachment", "list"],
                ["bv", "boot-volume", "list"],
                ["bv", "backup", "list"],
                ["bv", "boot-volume-backup", "list"],
                ["network", "public-ip", "list"],
            ):
                assert "--all" in args
                return {"data": []}
            return {"data": {}}

    fr = FakeRunner(dry_run=True)
    assert fr.query_live_usage_usd(loaded.tenancy_ocid, "2026-12-01", "2026-12-18") == pytest.approx(42.5)
    rep = reap_orphan_paid_resources(
        fr,
        compartment_ocid=loaded.compartment_ocid,
        protected_ocids=("ocid1.instance.a1",),
        now_epoch=1797500000.0,
    )
    assert rep.terminated_vm_ocids == ("ocid1.instance.stopped",)
    assert rep.downgraded_volume_ocids == ("ocid1.vol.staging",)
    assert rep.deleted_volume_ocids == ()  # NEVER auto-delete unverified staging volumes!
    assert any("--preserve-boot-volume" in c and "false" in c and "--force" in c for c in calls)
    with pytest.raises(ValueError):
        scale_block_volume_vpu(fr, "ocid1.vol.x", 15)


def test_oci_cli_runner_empty_stdout_sku_filter_and_secret_redaction(oci_tmp_dir):
    seen_cmds: list[list[str]] = []

    def fake_empty_stdout(cmd, **kw):
        seen_cmds.append(list(cmd))
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    cfg = oci_tmp_dir / "oci_config"
    cfg.write_text("[DEFAULT]\nregion=us-phoenix-1\n", encoding="utf-8")
    runner = OciCliRunner(config_file=cfg, subprocess_runner=fake_empty_stdout)
    res = runner.run_json(["bv", "volume", "list", "--compartment-id", "ocid1.compartment.oc1..abc", "--all"])
    assert res == {"data": []}
    assert seen_cmds[0][0].endswith("/oci-venv/bin/oci")
    assert "--config-file" in seen_cmds[0] and str(cfg) in seen_cmds[0]

    # Dry-run never invokes subprocess
    dry_called = False

    def should_not_run(*a, **kw):
        nonlocal dry_called
        dry_called = True
        raise AssertionError("subprocess should not be called in dry_run mode")

    dry_runner = OciCliRunner(config_file=cfg, dry_run=True, subprocess_runner=should_not_run)
    dry_res = dry_runner.run_json(["compute", "instance", "list", "--all"])
    assert dry_called is False
    assert dry_res["dry_run"] is True
    assert dry_runner.query_live_usage_usd("ocid1.tenancy.oc1..abc", "2026-12-01", "2026-12-02") is None

    # SKU-filtered usage query formats UTC midnight and filters SKUs cleanly
    sku_cmds: list[list[str]] = []

    def fake_usage(cmd, **kw):
        sku_cmds.append(list(cmd))
        payload = {
            "data": {
                "items": [
                    {"sku-part-number": "B93297", "computed-amount": 0.0},
                    {"sku-part-number": "B93298", "computed-amount": 1.25},
                    {"sku-part-number": "B97384", "computed-amount": 99.0},
                ]
            }
        }
        return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps(payload), stderr="")

    usage_runner = OciCliRunner(config_file=cfg, subprocess_runner=fake_usage)
    a1_cost = usage_runner.query_live_usage_usd(
        "ocid1.tenancy.oc1..abc",
        "2026-12-01T14:30:00Z",
        "2026-12-03",
        sku_part_numbers=("B93297", "B93298"),
    )
    assert a1_cost == pytest.approx(1.25)
    assert "2026-12-01T00:00:00Z" in sku_cmds[0]
    assert "2026-12-03T00:00:00Z" in sku_cmds[0]
    assert "--filter" in sku_cmds[0]

    with pytest.raises(ValueError):
        usage_runner.query_live_usage_usd("ocid1.tenancy.oc1..abc", "2026-12-05", "2026-12-01")

    # Non-zero exit redacts secrets
    dummy_tok = ".".join(["ya29", "aaaa0000aaaa"])

    def fake_fail(cmd, **kw):
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr=f'error: "access_token": "{dummy_tok}"')

    fail_runner = OciCliRunner(config_file=cfg, subprocess_runner=fake_fail)
    with pytest.raises(RuntimeError) as exc_info:
        fail_runner.run_json(["compute", "instance", "list", "--all"])
    assert dummy_tok not in str(exc_info.value)
    assert "<REDACTED>" in str(exc_info.value)


def test_spend_ledger_post_anchor_delta_egress_and_hard_caps(oci_tmp_dir):
    ledger_path = oci_tmp_dir / "spend.jsonl"
    with pytest.raises(ValueError):
        OciSpendLedger(ledger_path, max_budget_usd=MAX_OCI_BUDGET_USD + 1.0)
    with pytest.raises(ValueError):
        OciSpendLedger(ledger_path, max_monthly_egress_bytes=MAX_OCI_MONTHLY_EGRESS_BYTES + 1)

    ledger = OciSpendLedger(ledger_path)
    ledger.record(
        phase="phase1",
        resource_id="vm-e5-1",
        shape_or_sku="VM.Standard.E5.Flex",
        status="OK",
        elapsed_sec=7200,
        estimated_usd=40.0,
        conservative_usd=50.0,
    )
    assert ledger.anchor_oci_usage_spend(60.0) == pytest.approx(60.0)
    # Post-anchor spend accumulates on top of persisted anchor
    ledger.record(
        phase="phase1",
        resource_id="vm-e5-2",
        shape_or_sku="VM.Standard.E5.Flex",
        status="OK",
        elapsed_sec=3600,
        estimated_usd=10.0,
        conservative_usd=15.0,
    )
    reloaded = OciSpendLedger(ledger_path)
    assert reloaded.effective_spent_usd() == pytest.approx(75.0)
    # Laggy usage API report must not move effective spend backward
    assert reloaded.anchor_oci_usage_spend(62.0) == pytest.approx(75.0)
    assert reloaded.can_spawn(20.0, active_in_flight_max_usd=170.0) is True
    assert reloaded.can_spawn(26.0, active_in_flight_max_usd=187.0) is False  # 75 + 187 + 26 = 288 > 287

    # Egress tracking persists across reload and enforces 8.5 TiB cap
    tot_egress = reloaded.record_outbound_egress(4 * (1024**4), resource_id="a1-drain-1", note="P1+P2")
    assert tot_egress == 4 * (1024**4)
    reloaded2 = OciSpendLedger(ledger_path)
    assert reloaded2.cumulative_egress_bytes() == 4 * (1024**4)
    assert reloaded2.can_spawn(1.0, next_egress_bytes=4 * (1024**4)) is True
    assert reloaded2.can_spawn(1.0, next_egress_bytes=5 * (1024**4)) is False  # 9 TiB > 8.5 TiB


def test_reap_orphan_paid_resources_full_inventory_enumeration():
    calls: list[list[str]] = []

    class FullInventoryRunner(OciCliRunner):
        def run_json(self, args, **kw):
            calls.append(list(args))
            if args[:3] == ["compute", "instance", "list"]:
                return {
                    "data": [
                        {
                            "id": "ocid1.instance.a1",
                            "shape": "VM.Standard.A1.Flex",
                            "lifecycle-state": "RUNNING",
                            "time-created": "2026-12-01T00:00:00Z",
                            "freeform-tags": {},
                        },
                        {
                            "id": "ocid1.instance.expired",
                            "shape": "VM.Standard.E3.Flex",
                            "lifecycle-state": "RUNNING",
                            "time-created": "2026-12-15T00:00:00Z",
                            "freeform-tags": {"vardictrust_max_runtime_sec": "3600"},
                        },
                    ]
                }
            if args[:3] == ["compute", "volume-attachment", "list"]:
                return {"data": [{"volume-id": "ocid1.vol.attached", "lifecycle-state": "ATTACHED"}]}
            if args[:3] == ["bv", "volume", "list"]:
                return {
                    "data": [
                        {
                            "id": "ocid1.vol.attached",
                            "vpus-per-gb": 20,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": "2026-12-16T00:00:00Z",
                            "freeform-tags": {"vardictrust_role": "scratch"},
                        },
                        {
                            "id": "ocid1.vol.staging",
                            "vpus-per-gb": 20,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": "2026-12-16T00:00:00Z",
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                        {
                            "id": "ocid1.vol.orphan_scratch",
                            "vpus-per-gb": 20,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": "2026-12-16T00:00:00Z",
                            "freeform-tags": {"vardictrust_role": "scratch"},
                        },
                    ]
                }
            if args[:3] == ["bv", "boot-volume", "list"]:
                ad = args[args.index("--availability-domain") + 1]
                if ad == "JkfB:PHX-AD-1":
                    return {
                        "data": [
                            {
                                "id": "ocid1.bootvolume.a1boot",
                                "lifecycle-state": "AVAILABLE",
                                "time-created": "2026-12-16T00:00:00Z",
                                "freeform-tags": {},
                            },
                            {
                                "id": "ocid1.bootvolume.orphan",
                                "lifecycle-state": "AVAILABLE",
                                "time-created": "2026-12-16T00:00:00Z",
                                "freeform-tags": {},
                            },
                        ]
                    }
                return {"data": []}
            if args[:3] == ["compute", "boot-volume-attachment", "list"]:
                return {"data": [{"boot-volume-id": "ocid1.bootvolume.a1boot", "lifecycle-state": "ATTACHED"}]}
            if args[:3] == ["bv", "backup", "list"]:
                return {
                    "data": [
                        {"id": f"ocid1.volumebackup.{i}", "lifecycle-state": "AVAILABLE", "time-created": f"2026-12-1{i}T00:00:00Z"}
                        for i in range(1, 7)
                    ]
                }
            if args[:3] == ["bv", "boot-volume-backup", "list"]:
                return {"data": []}
            if args[:3] == ["network", "public-ip", "list"]:
                return {
                    "data": [
                        {
                            "id": "ocid1.publicip.unattached",
                            "lifetime": "RESERVED",
                            "lifecycle-state": "AVAILABLE",
                            "assigned-entity-id": None,
                            "time-created": "2026-12-16T00:00:00Z",
                        },
                        {
                            "id": "ocid1.publicip.attached",
                            "lifetime": "RESERVED",
                            "lifecycle-state": "ASSIGNED",
                            "assigned-entity-id": "ocid1.privateip.1",
                            "time-created": "2026-12-16T00:00:00Z",
                        },
                    ]
                }
            return {"data": {}}

    runner = FullInventoryRunner(dry_run=True)
    rep = reap_orphan_paid_resources(
        runner,
        compartment_ocid="ocid1.compartment.oc1..test",
        availability_domains=PHOENIX_ADS,
        now_epoch=1797500000.0,
    )
    assert rep.terminated_vm_ocids == ("ocid1.instance.expired",)
    assert rep.downgraded_volume_ocids == ("ocid1.vol.staging",)
    assert rep.deleted_volume_ocids == ("ocid1.vol.orphan_scratch",)
    assert rep.deleted_boot_volume_ocids == ("ocid1.bootvolume.orphan",)
    assert rep.deleted_backup_ocids == ("ocid1.volumebackup.1",)  # 6 -> keep 5 Always Free, reap oldest 1
    assert rep.deleted_public_ip_ocids == ("ocid1.publicip.unattached",)
    assert any(c[:3] == ["bv", "boot-volume", "list"] and "JkfB:PHX-AD-3" in c for c in calls)
    assert any(c[:3] == ["bv", "volume", "delete"] and "--force" in c for c in calls)
    assert any(c[:3] == ["bv", "boot-volume", "delete"] and "--force" in c for c in calls)
    assert any(c[:3] == ["bv", "backup", "delete"] and "--force" in c for c in calls)
    assert any(c[:3] == ["network", "public-ip", "delete"] and "--force" in c for c in calls)


def test_oci_cli_runner_preserves_head_and_tail_of_long_service_error(oci_tmp_dir: Path) -> None:
    long_stderr = (
        'ServiceError: {\n'
        '    "code": "InternalError",\n'
        '    "message": "Out of host capacity.",\n'
        '    "opc-request-id": "req-123456",\n'
        + ("    \"padding\": \"" + ("x" * 600) + "\",\n")
        + '    "status": 500,\n'
        '    "target_service": "compute",\n'
        '    "troubleshooting_tips": "See docs"\n'
        '}'
    )
    assert len(long_stderr) > 750

    def _fail_runner(cmd, **kw):
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr=long_stderr)

    runner = OciCliRunner(
        config_file=oci_tmp_dir / "config",
        dry_run=False,
        subprocess_runner=_fail_runner,
    )
    with pytest.raises(RuntimeError) as exc_info:
        runner.run_json(["compute", "instance", "launch"])
    msg = str(exc_info.value)
    assert "InternalError" in msg
    assert "Out of host capacity." in msg
    assert '"status": 500' in msg

    cmd_default = runner.build_command(["compute", "instance", "launch"])
    cmd_no_retry = runner.build_command(["compute", "instance", "launch"], no_retry=True)
    assert "--no-retry" not in cmd_default
    assert cmd_no_retry[1] == "--no-retry"
    assert cmd_no_retry[-3:] == ["compute", "instance", "launch"]


def test_enforce_zero_true_spend_guard_triggers_teardown_on_budget_deadline_and_rogue_od(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from lib.drive_archive import _parse_iso_epoch
    from lib.oci_control_plane import (
        OCI_ZERO_SPEND_HARD_DEADLINE_UTC,
        OciInfraManifest,
        enforce_zero_true_spend_guard,
    )

    monkeypatch.setattr("lib.oci_lifecycle_guard.time.sleep", lambda _s: None)
    monkeypatch.setattr(
        "lib.oci_lifecycle_guard.subprocess.run",
        lambda *a, **kw: subprocess.CompletedProcess(a[0], 0, "", ""),
    )

    ssh_priv = oci_tmp_dir / "id_ed25519"
    ssh_pub = oci_tmp_dir / "id_ed25519.pub"
    ssh_priv.write_text("dummy", encoding="utf-8")
    ssh_pub.write_text("dummy", encoding="utf-8")
    infra = OciInfraManifest(
        tenancy_name="paul62285",
        tenancy_ocid="ocid1.tenancy.oc1..testtenancy",
        user_ocid="ocid1.user.oc1..testuser",
        region="us-phoenix-1",
        availability_domains=PHOENIX_ADS,
        compartment_ocid="ocid1.compartment.oc1..testcomp",
        vcn_ocid="ocid1.vcn.oc1..testvcn",
        public_subnet_ocid="ocid1.subnet.oc1..testsub",
        budget_ocid="ocid1.budget.oc1..testbud",
        ssh_private_key_path=ssh_priv,
        ssh_public_key_path=ssh_pub,
        raw={"promo_start_utc": "2026-12-17T00:00:00Z", "promo_hard_deadline_utc": OCI_ZERO_SPEND_HARD_DEADLINE_UTC},
    )

    def _make_runner(terminated_ids: list[str], instances: list[dict], usage_usd: float = 0.0) -> OciCliRunner:
        class _FakeRunner(OciCliRunner):
            def query_live_usage_usd(self, *args, **kwargs):
                return usage_usd

            def run_json(self, args, **kw):
                if args[:3] == ["compute", "instance", "list"]:
                    return {"data": instances}
                if args[:3] == ["compute", "instance", "terminate"]:
                    terminated_ids.append(args[args.index("--instance-id") + 1])
                    return {"data": {}}
                return {"data": []}

        return _FakeRunner(dry_run=False)

    # (a) Active unbilled burn / ledger >= $240 triggers emergency teardown even when Usage API lags at $0.00
    ledger_budget = OciSpendLedger(oci_tmp_dir / "spend_budget.jsonl", max_budget_usd=240.0)
    ledger_budget.record(
        phase="phase1",
        resource_id="ocid1.instance.oc1..spot1",
        shape_or_sku="VM.Standard.E5.Flex",
        status="RUNNING",
        elapsed_sec=3600.0,
        estimated_usd=241.0,
        conservative_usd=241.0,
    )
    term_budget: list[str] = []
    spot_and_head = [
        {
            "id": "ocid1.instance.oc1..head1",
            "shape": "VM.Standard.E5.Flex",
            "lifecycle-state": "RUNNING",
            "time-created": "2026-12-18T00:00:00Z",
            "shape-config": {"ocpus": 1, "memory-in-gbs": 4},
            "freeform-tags": {"vardictrust_role": "drain_head", "vardictrust_max_runtime_sec": "604800"},
        },
        {
            "id": "ocid1.instance.oc1..spot1",
            "shape": "VM.Standard3.Flex",
            "lifecycle-state": "RUNNING",
            "time-created": "2026-12-18T01:00:00Z",
            "shape-config": {"ocpus": 7, "memory-in-gbs": 56},
            "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
            "freeform-tags": {"vardictrust_role": "phase1_worker"},
        },
    ]
    rep_budget = enforce_zero_true_spend_guard(
        _make_runner(term_budget, spot_and_head, usage_usd=0.0),
        infra=infra,
        spend_ledger=ledger_budget,
        now_epoch=_parse_iso_epoch("2026-12-19T00:00:00Z"),
    )
    assert rep_budget["emergency_teardown_triggered"] is True
    assert rep_budget["ok"] is False
    assert any("budget_cap_reached" in r for r in rep_budget["trigger_reasons"])
    assert set(term_budget) == {"ocid1.instance.oc1..head1", "ocid1.instance.oc1..spot1"}

    # (b) Day-27 hard deadline (2027-01-13T00:00:00Z, 72h before Promo expiry) triggers immediate teardown
    ledger_dl = OciSpendLedger(oci_tmp_dir / "spend_dl.jsonl", max_budget_usd=240.0)
    term_dl: list[str] = []
    rep_dl = enforce_zero_true_spend_guard(
        _make_runner(term_dl, spot_and_head, usage_usd=15.0),
        infra=infra,
        spend_ledger=ledger_dl,
        now_epoch=_parse_iso_epoch("2027-01-13T00:05:00Z"),
    )
    assert rep_dl["emergency_teardown_triggered"] is True
    assert any("promo_hard_deadline_reached" in r for r in rep_dl["trigger_reasons"])
    assert set(term_dl) == {"ocid1.instance.oc1..head1", "ocid1.instance.oc1..spot1"}

    # (c) Rogue non-Head On-Demand VM is terminated immediately even when well under budget
    ledger_rogue = OciSpendLedger(oci_tmp_dir / "spend_rogue.jsonl", max_budget_usd=240.0)
    term_rogue: list[str] = []
    rogue_vms = [
        spot_and_head[0],
        {
            "id": "ocid1.instance.oc1..rogueod",
            "shape": "VM.Standard.E5.Flex",
            "lifecycle-state": "RUNNING",
            "time-created": "2026-12-18T02:00:00Z",
            "shape-config": {"ocpus": 10, "memory-in-gbs": 96},
            "preemptible-instance-config": None,
            "freeform-tags": {"vardictrust_role": "phase1_worker"},
        },
    ]
    rep_rogue = enforce_zero_true_spend_guard(
        _make_runner(term_rogue, rogue_vms, usage_usd=1.0),
        infra=infra,
        spend_ledger=ledger_rogue,
        now_epoch=_parse_iso_epoch("2026-12-18T03:00:00Z"),
    )
    assert rep_rogue["emergency_teardown_triggered"] is False
    assert rep_rogue["terminated_rogue_on_demand_ocids"] == ["ocid1.instance.oc1..rogueod"]
    assert "ocid1.instance.oc1..rogueod" in term_rogue


def test_payg_teardown_lock_reconciled_lag_floor_full_footprint_and_a1_guard(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Real-data provenance: live PAYG infra_manifest.json (paul62285 / us-phoenix-1 / OCS-10528018)
    # and official Oracle PAYG SKU pricing (B97384/B97385, B94176/B94177, B92306/B92307, B93297/B93298, B91961/B91962).
    import fcntl
    from lib.drive_archive import _parse_iso_epoch
    from lib.oci_control_plane import (
        OCI_BUDGET_ALERT_USD,
        OCI_EMERGENCY_HALT_FLAG_REL,
        OCI_SHAPE_PRICING,
        OCI_ZERO_SPEND_HARD_DEADLINE_UTC,
        POST_TERMINATION_USAGE_LAG_SEC,
        OciInfraManifest,
        enforce_zero_true_spend_guard,
        estimate_live_compartment_unbilled_accrual_usd,
    )

    monkeypatch.setattr("lib.oci_lifecycle_guard.time.sleep", lambda _s: None)
    monkeypatch.setattr(
        "lib.oci_lifecycle_guard.subprocess.run",
        lambda *a, **kw: subprocess.CompletedProcess(a[0], 0, "", ""),
    )

    # 1. PAYG constants & per-AD quotas (live infra_manifest.json + OCI_SHAPE_PRICING)
    assert OCI_BUDGET_ALERT_USD == pytest.approx(200.0)
    assert POST_TERMINATION_USAGE_LAG_SEC == 16 * 3600
    assert OCI_EMERGENCY_HALT_FLAG_REL == "logs/oci_emergency_halt.flag"
    assert OCI_SHAPE_PRICING["VM.Standard.E5.Flex"].max_ocpus_per_ad == 83
    assert OCI_SHAPE_PRICING["VM.Standard.E5.Flex"].max_mem_gbs_per_ad == 1250
    assert OCI_SHAPE_PRICING["VM.Standard3.Flex"].max_ocpus_per_ad == 62
    assert OCI_SHAPE_PRICING["VM.Standard3.Flex"].max_mem_gbs_per_ad == 1666
    assert OCI_SHAPE_PRICING["VM.Standard.E3.Flex"].max_ocpus_per_ad == 100
    assert OCI_SHAPE_PRICING["VM.Standard.E3.Flex"].max_mem_gbs_per_ad == 1666
    assert OCI_SHAPE_PRICING["VM.Standard.A1.Flex"].max_ocpus_per_ad == 250
    assert OCI_SHAPE_PRICING["VM.Standard.A1.Flex"].max_mem_gbs_per_ad == 1666
    assert OCI_SHAPE_PRICING["VM.Standard.A2.Flex"].max_ocpus_per_ad == 178

    if DEFAULT_OCI_MANIFEST_PATH.is_file():
        live_mf = load_oci_infra_manifest(DEFAULT_OCI_MANIFEST_PATH, enforce_mode_0600=True)
        assert live_mf.budget_amount_usd == pytest.approx(200.0)
        comp_lim = live_mf.raw["compute_limits"]
        assert comp_lim["standard-e5-core-count"]["JkfB:PHX-AD-1"] == 83
        assert comp_lim["standard3-core-count"]["JkfB:PHX-AD-1"] == 62
        assert comp_lim["standard-e3-core-ad-count"]["JkfB:PHX-AD-1"] == 100
        assert comp_lim["standard-a1-core-count"]["JkfB:PHX-AD-1"] == 250
        assert comp_lim["standard-a2-core-count"]["JkfB:PHX-AD-1"] == 178
        assert live_mf.raw["block_storage_limits"]["total-storage-gb"]["JkfB:PHX-AD-1"] == 61440
        assert live_mf.raw.get("promo_window_budget_ocid", "").startswith("ocid1.budget.oc1.phx.")

    # 2. OciSpendLedger.reconcile_terminated_resource: max(upfront, actual) (ZERO 2x double-count) + 16h monotonic lag
    ledger_p = oci_tmp_dir / "logs" / "oci_spend_ledger.jsonl"
    ledger = OciSpendLedger(ledger_p)
    t_base = _parse_iso_epoch("2026-12-18T10:00:00Z")
    assert t_base is not None

    # Case A: upfront=8.0, actual=5.5 -> reconciled via max(8.0, 5.5) = 8.0 (NOT 8.0 + 5.5 = 13.5!)
    ledger.record(
        phase="phase1",
        resource_id="ocid1.instance.oc1.phx.worker_a",
        shape_or_sku="VM.Standard.E5.Flex",
        status="LAUNCHED",
        elapsed_sec=0.0,
        estimated_usd=6.0,
        conservative_usd=8.0,
        now_epoch=t_base,
    )
    eff_a = ledger.reconcile_terminated_resource(
        "ocid1.instance.oc1.phx.worker_a",
        actual_accrued_usd=5.5,
        terminated_epoch=t_base + 3600.0,
        usage_anchor_at_term_usd=0.0,
    )
    assert eff_a == pytest.approx(8.0)
    assert ledger.effective_spent_usd(now_epoch=t_base + 7200.0) == pytest.approx(8.0)

    # Case B: upfront=8.0, actual=11.25 -> reconciled via max(8.0, 11.25) = 11.25 (NOT 8.0 + 11.25 = 19.25!)
    ledger.record(
        phase="phase1",
        resource_id="ocid1.instance.oc1.phx.worker_b",
        shape_or_sku="VM.Standard.E5.Flex",
        status="LAUNCHED",
        elapsed_sec=0.0,
        estimated_usd=7.0,
        conservative_usd=8.0,
        now_epoch=t_base + 4000.0,
    )
    # Lagged Usage API reports $50.00 AFTER worker_b's upfront $8.00 was booked (swallowing upfront into base!)
    ledger.anchor_oci_usage_spend(50.0, now_epoch=t_base + 5000.0)
    eff_b = ledger.reconcile_terminated_resource(
        "ocid1.instance.oc1.phx.worker_b",
        actual_accrued_usd=11.25,
        terminated_epoch=t_base + 7200.0,
        usage_anchor_at_term_usd=50.0,
    )
    # Must equal 50.0 + 11.25 = 61.25 (neither 50 + 3.25 = 53.25 lag drop, nor 50 + 8 + 11.25 = 69.25 double-count!)
    assert eff_b == pytest.approx(61.25)
    # Idempotent re-reconcile
    assert ledger.reconcile_terminated_resource(
        "ocid1.instance.oc1.phx.worker_b",
        actual_accrued_usd=11.25,
        terminated_epoch=t_base + 7200.0,
        usage_anchor_at_term_usd=50.0,
    ) == pytest.approx(61.25)
    # Monotonic across 1h, 15h, Usage-API catch-up, and >16h
    assert ledger.effective_spent_usd(now_epoch=t_base + 7200.0 + 3600.0) == pytest.approx(61.25)
    assert ledger.effective_spent_usd(now_epoch=t_base + 7200.0 + 15 * 3600.0) == pytest.approx(61.25)
    # Usage API catches up to 61.25 inside 16h window -> must stay 61.25 (zero double-count!)
    assert ledger.anchor_oci_usage_spend(61.25, now_epoch=t_base + 7200.0 + 10 * 3600.0) == pytest.approx(61.25)
    assert ledger.effective_spent_usd(now_epoch=t_base + 7200.0 + 20 * 3600.0) == pytest.approx(61.25)

    # 3. 0-VPU pricing fix + ONE tenancy-wide 2/12 A1.Flex pool + dual tenancy_ocid & compartment_ocid scan
    ten_id = "ocid1.tenancy.oc1..roottenancy"
    comp_id = "ocid1.compartment.oc1..studycomp"
    now_ep = _parse_iso_epoch("2026-12-18T12:00:00Z")
    assert now_ep is not None

    class _DualScanRunner(OciCliRunner):
        def run_json(self, args, **kw):
            cid = args[args.index("--compartment-id") + 1] if "--compartment-id" in args else ""
            if args[:3] == ["compute", "instance", "list"]:
                if cid == comp_id:
                    # First 2c/12g A1.Flex in study compartment (consumes tenancy-wide 2/12 free pool)
                    return {
                        "data": [
                            {
                                "id": "ocid1.instance.a1_head",
                                "shape": "VM.Standard.A1.Flex",
                                "lifecycle-state": "RUNNING",
                                "time-created": "2026-12-18T10:00:00Z",
                                "shape-config": {"ocpus": 2, "memory-in-gbs": 12},
                                "freeform-tags": {"vardictrust_role": "always_free_sentinel"},
                            }
                        ]
                    }
                if cid == ten_id:
                    # Second 2c/12g A1.Flex in root tenancy MUST be billed as paid (exceeds single 2/12 free pool!)
                    return {
                        "data": [
                            {
                                "id": "ocid1.instance.a1_stray_root",
                                "shape": "VM.Standard.A1.Flex",
                                "lifecycle-state": "RUNNING",
                                "time-created": "2026-12-18T11:00:00Z",
                                "shape-config": {"ocpus": 2, "memory-in-gbs": 12},
                                "freeform-tags": {},
                            }
                        ]
                    }
            if args[:3] == ["bv", "volume", "list"]:
                if cid == comp_id:
                    # 200 GB free pool covered by 200 GB boot vol below, so this 1000 GB @ 0-VPU volume MUST price at 0-VPU ($0.0255/GB-mo), NOT 10-VPU ($0.0425/GB-mo)!
                    return {
                        "data": [
                            {
                                "id": "ocid1.vol.0vpu",
                                "size-in-gbs": 1000,
                                "vpus-per-gb": 0,
                                "lifecycle-state": "AVAILABLE",
                                "time-created": "2026-12-18T11:00:00Z",
                            }
                        ]
                    }
                return {"data": []}
            if args[:3] == ["bv", "boot-volume", "list"]:
                ad = args[args.index("--availability-domain") + 1]
                if cid == comp_id and ad == "JkfB:PHX-AD-1":
                    return {
                        "data": [
                            {
                                "id": "ocid1.boot.a1",
                                "size-in-gbs": 200,
                                "vpus-per-gb": 10,
                                "lifecycle-state": "AVAILABLE",
                                "time-created": "2026-12-18T10:00:00Z",
                            }
                        ]
                    }
                return {"data": []}
            if args[:3] == ["bv", "backup", "list"] and cid == ten_id:
                return {
                    "data": [
                        {"id": f"ocid1.bak.{i}", "lifecycle-state": "AVAILABLE", "time-created": "2026-12-18T10:00:00Z"}
                        for i in range(6)
                    ]
                }
            if args[:3] == ["network", "public-ip", "list"] and cid == ten_id:
                return {
                    "data": [
                        {"id": "ocid1.pubip.root_unattached", "lifetime": "RESERVED", "lifecycle-state": "AVAILABLE", "assigned-entity-id": None, "time-created": "2026-12-18T11:00:00Z"}
                    ]
                }
            if args[:3] == ["network", "nat-gateway", "list"] and cid == ten_id:
                return {"data": [{"id": "ocid1.natgw.root1", "lifecycle-state": "AVAILABLE", "time-created": "2026-12-18T11:00:00Z"}]}
            if args[:3] == ["os", "ns", "get"]:
                return {"data": "axwlaaa2nx28"}
            if args[:3] == ["os", "bucket", "list"] and cid == comp_id:
                return {"data": [{"name": "vt-clinical-v2-free", "approximate-size": 9_500_000_000}]}
            return {"data": []}

    accrual = estimate_live_compartment_unbilled_accrual_usd(
        _DualScanRunner(dry_run=False),
        compartment_ocid=comp_id,
        tenancy_ocid=ten_id,
        availability_domains=PHOENIX_ADS,
        now_epoch=now_ep,
    )
    assert accrual["active_paid_vms"] == 1  # second 2/12 A1 in root tenancy exceeds single 2/12 free pool!
    assert accrual["backup_count"] == 6
    assert accrual["unattached_reserved_ips"] == 1
    assert accrual["nat_gw_or_lb"] == 1
    assert accrual["object_storage_bytes"] == 9_500_000_000
    assert accrual["has_paid_footprint"] is True
    # Verify 0-VPU volume priced at 0-VPU ($0.035417/hr for 1000 GB), NOT 10-VPU ($0.059028/hr):
    expected_0vpu_hr = compute_block_volume_cost_usd(1000.0, 0, 1.0)
    expected_2nd_a1_hr = compute_vm_hourly_usd(
        "VM.Standard.A1.Flex", 2, 12, preemptible=False, bill_boot_volume=False, always_free_a1_ocpus=0.0, always_free_a1_ram_gbs=0.0
    )
    assert expected_0vpu_hr == pytest.approx(0.035417, abs=1e-5)
    assert accrual["active_hourly_burn_usd"] >= expected_0vpu_hr + expected_2nd_a1_hr + 0.01 + 0.045

    # 4. Non-VM paid footprint (>9.0 GB Object Storage / root stray) triggers teardown + atomic oci_emergency_halt.flag
    ssh_priv = oci_tmp_dir / "id_ed25519"
    ssh_pub = oci_tmp_dir / "id_ed25519.pub"
    ssh_priv.write_text("dummy", encoding="utf-8")
    ssh_pub.write_text("dummy", encoding="utf-8")
    infra = OciInfraManifest(
        tenancy_name="paul62285",
        tenancy_ocid=ten_id,
        user_ocid="ocid1.user.oc1..testuser",
        region="us-phoenix-1",
        availability_domains=PHOENIX_ADS,
        compartment_ocid=comp_id,
        vcn_ocid="ocid1.vcn.oc1..testvcn",
        public_subnet_ocid="ocid1.subnet.oc1..testsub",
        budget_ocid="ocid1.budget.oc1..testbud",
        ssh_private_key_path=ssh_priv,
        ssh_public_key_path=ssh_pub,
        raw={"promo_start_utc": "2026-12-17T00:00:00Z", "promo_hard_deadline_utc": OCI_ZERO_SPEND_HARD_DEADLINE_UTC},
    )

    deleted_root_ips: list[str] = []

    class _NonVmPaidFootprintRunner(OciCliRunner):
        def query_live_usage_usd(self, *a, **kw):
            return 0.0

        def run_json(self, args, **kw):
            cid = args[args.index("--compartment-id") + 1] if "--compartment-id" in args else ""
            if args[:3] == ["network", "public-ip", "list"] and cid == ten_id:
                return {
                    "data": [
                        {"id": "ocid1.pubip.root_stray", "lifetime": "RESERVED", "lifecycle-state": "AVAILABLE", "assigned-entity-id": None, "time-created": "2026-12-17T00:00:00Z"}
                    ]
                }
            if args[:3] == ["network", "public-ip", "delete"]:
                deleted_root_ips.append(args[args.index("--public-ip-id") + 1])
                return {"data": {}}
            return {"data": []}

    dl_ledger = OciSpendLedger(oci_tmp_dir / "logs" / "dl_nonvm_spend.jsonl", max_budget_usd=240.0)
    rep_nonvm = enforce_zero_true_spend_guard(
        _NonVmPaidFootprintRunner(dry_run=False),
        infra=infra,
        spend_ledger=dl_ledger,
        now_epoch=_parse_iso_epoch("2027-01-13T00:01:00Z"),
    )
    assert rep_nonvm["emergency_teardown_triggered"] is True
    assert "ocid1.pubip.root_stray" in deleted_root_ips
    halt_flag = oci_tmp_dir / OCI_EMERGENCY_HALT_FLAG_REL
    assert halt_flag.is_file()

    # 5. Auto-load active instance+volume OCIDs from logs/oci_phase1_state.json as protected_ocids under logs/oci_reap.lock
    reap_tmp = oci_tmp_dir / "reap_guard_cache"
    (reap_tmp / "logs").mkdir(parents=True, exist_ok=True)
    (reap_tmp / "logs" / "oci_phase1_state.json").write_text(
        json.dumps(
            {
                "head": {"instance_ocid": "ocid1.instance.head_active", "shape": "VM.Standard.A1.Flex"},
                "workers": {
                    "w01_pilot": {
                        "state": "PREEMPTED_AWAITING_CAPACITY",
                        "instance_ocid": "",
                        "volume_ocid": "ocid1.vol.recovering_20vpu",
                    },
                    "w02_done": {
                        "state": "COMPLETED",
                        "instance_ocid": "ocid1.instance.done_old",
                        "volume_ocid": "ocid1.vol.done_scratch",
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    downgraded_during_guard: list[str] = []
    deleted_during_guard: list[str] = []
    reap_lock_observed_held: list[bool] = []

    class _StateProtectedReapRunner(OciCliRunner):
        def query_live_usage_usd(self, *a, **kw):
            return 1.0

        def run_json(self, args, **kw):
            cid = args[args.index("--compartment-id") + 1] if "--compartment-id" in args else ""
            if args[:3] == ["bv", "volume", "list"] and cid == comp_id:
                # Verify logs/oci_reap.lock is held with LOCK_EX while reap_orphan_paid_resources executes!
                reap_lock_p = reap_tmp / "logs" / "oci_reap.lock"
                if reap_lock_p.is_file():
                    probe_fd = os.open(str(reap_lock_p), os.O_RDWR)
                    try:
                        try:
                            fcntl.flock(probe_fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                            fcntl.flock(probe_fd, fcntl.LOCK_UN)
                            reap_lock_observed_held.append(False)
                        except BlockingIOError:
                            reap_lock_observed_held.append(True)
                    finally:
                        os.close(probe_fd)
                return {
                    "data": [
                        {
                            "id": "ocid1.vol.recovering_20vpu",
                            "vpus-per-gb": 20,
                            "size-in-gbs": 500,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": "2026-12-17T00:00:00Z",
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                        {
                            "id": "ocid1.vol.done_scratch",
                            "vpus-per-gb": 20,
                            "size-in-gbs": 100,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": "2026-12-17T00:00:00Z",
                            "freeform-tags": {"vardictrust_role": "scratch"},
                        },
                    ]
                }
            if args[:3] == ["bv", "volume", "update"]:
                downgraded_during_guard.append(args[args.index("--volume-id") + 1])
                return {"data": {}}
            if args[:3] == ["bv", "volume", "delete"]:
                deleted_during_guard.append(args[args.index("--volume-id") + 1])
                return {"data": {}}
            return {"data": []}

    reap_ledger = OciSpendLedger(reap_tmp / "logs" / "oci_spend_ledger.jsonl", max_budget_usd=240.0)
    rep_guard = enforce_zero_true_spend_guard(
        _StateProtectedReapRunner(dry_run=False),
        infra=infra,
        spend_ledger=reap_ledger,
        now_epoch=_parse_iso_epoch("2026-12-18T12:00:00Z"),
    )
    assert rep_guard["ok"] is True
    assert "ocid1.vol.recovering_20vpu" not in downgraded_during_guard
    assert "ocid1.vol.recovering_20vpu" in rep_guard["reap_report"]["skipped_protected_ocids"]
    assert "ocid1.vol.done_scratch" in deleted_during_guard
    assert (reap_tmp / "logs" / "oci_reap.lock").is_file()
    assert reap_lock_observed_held and all(reap_lock_observed_held)


def test_scale_block_volume_vpu_handles_provisioning_conflict_and_600s_default():
    import inspect
    from lib.oci_smoke_runner import _wait_for_volume_available

    assert inspect.signature(_wait_for_volume_available).parameters["timeout_sec"].default == 600.0

    # Case A: volume transitions PROVISIONING -> AVAILABLE already at target vpus-per-gb (no second update)
    calls_a: list[list[str]] = []
    polls_a = 0
    tick_a = [0.0]

    class FakeRunnerAlreadyAtTarget:
        dry_run = False

        def run_json(self, args):
            nonlocal polls_a
            calls_a.append(list(args))
            if args[:3] == ["bv", "volume", "update"]:
                raise RuntimeError(
                    'ServiceError: {"code": "Conflict", "message": "Volume ocid1.vol.a cannot be updated in state PROVISIONING. Volume must be in state AVAILABLE"}'
                )
            if args[:3] == ["bv", "volume", "get"]:
                polls_a += 1
                if polls_a == 1:
                    return {"data": {"id": "ocid1.vol.a", "lifecycle-state": "PROVISIONING", "vpus-per-gb": 20}}
                return {"data": {"id": "ocid1.vol.a", "lifecycle-state": "AVAILABLE", "vpus-per-gb": 0}}
            return {"data": {}}

    res_a = scale_block_volume_vpu(
        FakeRunnerAlreadyAtTarget(),
        "ocid1.vol.a",
        0,
        poll_sec=5.0,
        sleep_fn=lambda s: tick_a.__setitem__(0, tick_a[0] + s),
        monotonic_fn=lambda: tick_a[0],
    )
    assert res_a["data"]["vpus-per-gb"] == 0
    assert [c[:3] for c in calls_a] == [
        ["bv", "volume", "update"],
        ["bv", "volume", "get"],
        ["bv", "volume", "get"],
    ]

    # Case B: volume transitions PROVISIONING -> AVAILABLE at a different VPU -> retries update once
    calls_b: list[list[str]] = []
    update_attempts_b = 0
    polls_b = 0
    tick_b = [0.0]

    class FakeRunnerRetryUpdate:
        dry_run = False

        def run_json(self, args):
            nonlocal update_attempts_b, polls_b
            calls_b.append(list(args))
            if args[:3] == ["bv", "volume", "update"]:
                update_attempts_b += 1
                if update_attempts_b == 1:
                    raise RuntimeError(
                        'ServiceError: {"code": "Conflict", "message": "Volume ocid1.vol.b cannot be updated in state PROVISIONING. Volume must be in state AVAILABLE"}'
                    )
                return {"data": {"id": "ocid1.vol.b", "lifecycle-state": "PROVISIONING", "vpus-per-gb": 20}}
            if args[:3] == ["bv", "volume", "get"]:
                polls_b += 1
                if polls_b == 1:
                    return {"data": {"id": "ocid1.vol.b", "lifecycle-state": "PROVISIONING", "vpus-per-gb": 0}}
                return {"data": {"id": "ocid1.vol.b", "lifecycle-state": "AVAILABLE", "vpus-per-gb": 0}}
            return {"data": {}}

    res_b = scale_block_volume_vpu(
        FakeRunnerRetryUpdate(),
        "ocid1.vol.b",
        20,
        poll_sec=5.0,
        sleep_fn=lambda s: tick_b.__setitem__(0, tick_b[0] + s),
        monotonic_fn=lambda: tick_b[0],
    )
    assert res_b["data"]["vpus-per-gb"] == 20
    assert [c[:3] for c in calls_b] == [
        ["bv", "volume", "update"],
        ["bv", "volume", "get"],
        ["bv", "volume", "get"],
        ["bv", "volume", "update"],
    ]


def test_oci_control_plane_pure_stdlib_imports_only() -> None:
    import sys as _sys

    src = (STUDY_DIR / "lib" / "oci_control_plane.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    allowed = set(_sys.stdlib_module_names) | {"lib"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                assert top in allowed, f"Non-stdlib import in oci_control_plane.py: {alias.name}"
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            top = node.module.split(".")[0]
            assert top in allowed, f"Non-stdlib from-import in oci_control_plane.py: {node.module}"


def test_parallel_batch_equivalence_fail_closed_and_mock_runner_sequential_default(
    oci_tmp_dir: Path,
) -> None:
    import copy
    import threading
    import time

    from lib.drive_archive import _parse_iso_epoch
    from lib.oci_control_plane import (
        MAX_OCI_LIST_BATCH_WORKERS,
        _run_json_batch,
        _should_parallelize_runner,
        estimate_live_compartment_unbilled_accrual_usd,
    )

    # (c) Only an unmodified live OciCliRunner(dry_run=False, subprocess_runner=subprocess.run) defaults to parallel
    cfg = oci_tmp_dir / "oci_config"
    cfg.write_text("[DEFAULT]\nregion=us-phoenix-1\n", encoding="utf-8")
    live_runner = OciCliRunner(config_file=cfg, dry_run=False)
    assert _should_parallelize_runner(live_runner, None) is True
    assert _should_parallelize_runner(live_runner, False) is False

    dry_runner = OciCliRunner(config_file=cfg, dry_run=True)
    assert _should_parallelize_runner(dry_runner, None) is False
    assert _should_parallelize_runner(dry_runner, True) is True

    custom_subproc_runner = OciCliRunner(
        config_file=cfg,
        dry_run=False,
        subprocess_runner=lambda *a, **kw: subprocess.CompletedProcess(a[0], 0, "", ""),
    )
    assert _should_parallelize_runner(custom_subproc_runner, None) is False

    monkey_runner = OciCliRunner(config_file=cfg, dry_run=False)
    monkey_runner.run_json = lambda args, **kw: {"data": []}  # type: ignore[method-assign]
    assert _should_parallelize_runner(monkey_runner, None) is False

    class _SubclassMockRunner(OciCliRunner):
        def run_json(self, args, **kw):
            return {"data": []}

    assert _should_parallelize_runner(_SubclassMockRunner(config_file=cfg, dry_run=False), None) is False

    class _DuckRunner:
        dry_run = False
        _subprocess_runner = staticmethod(subprocess.run)

        def run_json(self, args, **kw):
            return {"data": []}

    assert _should_parallelize_runner(_DuckRunner(), None) is False

    # Build rich multi-compartment, multi-AD inventory exercising 2/12 A1 pool, 0-VPU & 200GB pool,
    # protected OCIDs, root-tenancy strays, backups > 5, public IPs, NAT/LB, and Object Storage.
    comp_id = "ocid1.compartment.oc1..studycomp_par"
    ten_id = "ocid1.tenancy.oc1..roottenancy_par"
    now_ep = _parse_iso_epoch("2026-12-20T12:00:00Z")
    assert now_ep is not None

    MUTATING_PREFIXES = (
        ("compute", "instance", "terminate"),
        ("bv", "volume", "update"),
        ("bv", "volume", "delete"),
        ("bv", "boot-volume", "delete"),
        ("bv", "backup", "delete"),
        ("bv", "boot-volume-backup", "delete"),
        ("network", "public-ip", "delete"),
    )

    class _InstrumentedInventoryRunner(OciCliRunner):
        def __init__(self, *, jitter_parallel: bool = False) -> None:
            super().__init__(config_file=cfg, dry_run=False)
            self.jitter_parallel = jitter_parallel
            self._lock = threading.Lock()
            self.active_count = 0
            self.peak_active = 0
            self.read_tids: set[int] = set()
            self.mutate_tids: set[int] = set()
            self.read_calls: list[list[str]] = []
            self.mutate_calls: list[list[str]] = []
            self.mutate_after_reads_only = True
            self._saw_mutation = False

        def run_json(self, args, **kw):
            arg_list = [str(a) for a in args]
            is_mutation = tuple(arg_list[:3]) in MUTATING_PREFIXES
            tid = threading.get_ident()
            with self._lock:
                self.active_count += 1
                if self.active_count > self.peak_active:
                    self.peak_active = self.active_count
                if is_mutation:
                    self._saw_mutation = True
                    self.mutate_tids.add(tid)
                    self.mutate_calls.append(arg_list)
                else:
                    if self._saw_mutation:
                        self.mutate_after_reads_only = False
                    self.read_tids.add(tid)
                    self.read_calls.append(arg_list)

            try:
                if self.jitter_parallel and not is_mutation:
                    # Make study compartment slower than root tenancy & AD-1 slower than AD-3
                    # so worker threads complete out-of-order relative to spec submission.
                    delay = 0.018 if comp_id in arg_list else 0.004
                    if "JkfB:PHX-AD-1" in arg_list:
                        delay += 0.012
                    elif "JkfB:PHX-AD-2" in arg_list:
                        delay += 0.006
                    time.sleep(delay)

                cid = arg_list[arg_list.index("--compartment-id") + 1] if "--compartment-id" in arg_list else ""
                p3 = arg_list[:3]
                if p3 == ["compute", "instance", "list"]:
                    if cid == comp_id:
                        return {
                            "data": [
                                {
                                    "id": "ocid1.instance.a1_sentinel",
                                    "shape": "VM.Standard.A1.Flex",
                                    "lifecycle-state": "RUNNING",
                                    "time-created": "2026-12-20T06:00:00Z",
                                    "shape-config": {"ocpus": 2, "memory-in-gbs": 12},
                                    "freeform-tags": {"vardictrust_role": "always_free_sentinel"},
                                },
                                {
                                    "id": "ocid1.instance.worker_protected",
                                    "shape": "VM.Standard.E5.Flex",
                                    "lifecycle-state": "RUNNING",
                                    "time-created": "2026-12-19T00:00:00Z",
                                    "shape-config": {"ocpus": 8, "memory-in-gbs": 64},
                                    "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
                                    "freeform-tags": {"vardictrust_role": "phase1_worker", "vardictrust_max_runtime_sec": "3600"},
                                },
                                {
                                    "id": "ocid1.instance.stopped_orphan",
                                    "shape": "VM.Standard.E5.Flex",
                                    "lifecycle-state": "STOPPED",
                                    "time-created": "2026-12-20T08:00:00Z",
                                    "shape-config": {"ocpus": 4, "memory-in-gbs": 32},
                                    "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
                                    "freeform-tags": {"vardictrust_role": "phase1_worker"},
                                },
                                {
                                    "id": "ocid1.instance.rogue_od_expired",
                                    "shape": "VM.Standard.E3.Flex",
                                    "lifecycle-state": "RUNNING",
                                    "time-created": "2026-12-20T09:00:00Z",
                                    "shape-config": {"ocpus": 6, "memory-in-gbs": 48},
                                    "preemptible-instance-config": None,
                                    "freeform-tags": {"vardictrust_role": "phase1_worker", "vardictrust_max_runtime_sec": "3600"},
                                },
                            ]
                        }
                    return {
                        "data": [
                            {
                                "id": "ocid1.instance.root_a1_excess",
                                "shape": "VM.Standard.A1.Flex",
                                "lifecycle-state": "STOPPED",
                                "time-created": "2026-12-20T10:00:00Z",
                                "shape-config": {"ocpus": 2, "memory-in-gbs": 12},
                                "freeform-tags": {},
                            }
                        ]
                    }
                if p3 == ["compute", "volume-attachment", "list"]:
                    if cid == comp_id:
                        return {"data": [{"volume-id": "ocid1.vol.attached_active", "lifecycle-state": "ATTACHED"}]}
                    return {"data": []}
                if p3 == ["bv", "volume", "list"]:
                    if cid == comp_id:
                        return {
                            "data": [
                                {
                                    "id": "ocid1.vol.attached_active",
                                    "size-in-gbs": 500,
                                    "vpus-per-gb": 20,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T08:00:00Z",
                                    "freeform-tags": {"vardictrust_role": "scratch"},
                                },
                                {
                                    "id": "ocid1.vol.staging_20vpu",
                                    "size-in-gbs": 1000,
                                    "vpus-per-gb": 20,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T08:00:00Z",
                                    "freeform-tags": {"vardictrust_role": "staging"},
                                },
                                {
                                    "id": "ocid1.vol.staging_0vpu",
                                    "size-in-gbs": 1200,
                                    "vpus-per-gb": 0,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T08:00:00Z",
                                    "freeform-tags": {"vardictrust_role": "staging"},
                                },
                                {
                                    "id": "ocid1.vol.protected_recovering",
                                    "size-in-gbs": 400,
                                    "vpus-per-gb": 20,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T07:00:00Z",
                                    "freeform-tags": {"vardictrust_role": "scratch"},
                                },
                                {
                                    "id": "ocid1.vol.orphan_comp",
                                    "size-in-gbs": 250,
                                    "vpus-per-gb": 10,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T07:00:00Z",
                                    "freeform-tags": {"vardictrust_role": "scratch"},
                                },
                            ]
                        }
                    return {
                        "data": [
                            {
                                "id": "ocid1.vol.orphan_root",
                                "size-in-gbs": 150,
                                "vpus-per-gb": 0,
                                "lifecycle-state": "AVAILABLE",
                                "time-created": "2026-12-20T09:00:00Z",
                                "freeform-tags": {},
                            }
                        ]
                    }
                if p3 == ["bv", "boot-volume", "list"]:
                    ad = arg_list[arg_list.index("--availability-domain") + 1]
                    if cid == comp_id and ad == "JkfB:PHX-AD-1":
                        return {
                            "data": [
                                {
                                    "id": "ocid1.boot.attached_ad1",
                                    "size-in-gbs": 100,
                                    "vpus-per-gb": 10,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T06:00:00Z",
                                    "freeform-tags": {},
                                },
                                {
                                    "id": "ocid1.boot.orphan_ad1",
                                    "size-in-gbs": 50,
                                    "vpus-per-gb": 10,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T07:00:00Z",
                                    "freeform-tags": {},
                                },
                            ]
                        }
                    if cid == comp_id and ad == "JkfB:PHX-AD-3":
                        return {
                            "data": [
                                {
                                    "id": "ocid1.boot.orphan_ad3",
                                    "size-in-gbs": 60,
                                    "vpus-per-gb": 20,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T08:00:00Z",
                                    "freeform-tags": {},
                                }
                            ]
                        }
                    if cid == ten_id and ad == "JkfB:PHX-AD-2":
                        return {
                            "data": [
                                {
                                    "id": "ocid1.boot.orphan_root_ad2",
                                    "size-in-gbs": 50,
                                    "vpus-per-gb": 10,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T09:00:00Z",
                                    "freeform-tags": {},
                                }
                            ]
                        }
                    return {"data": []}
                if p3 == ["compute", "boot-volume-attachment", "list"]:
                    ad = arg_list[arg_list.index("--availability-domain") + 1]
                    if cid == comp_id and ad == "JkfB:PHX-AD-1":
                        return {"data": [{"boot-volume-id": "ocid1.boot.attached_ad1", "lifecycle-state": "ATTACHED"}]}
                    return {"data": []}
                if p3 == ["bv", "backup", "list"]:
                    if cid == comp_id:
                        return {
                            "data": [
                                {
                                    "id": f"ocid1.bak.vol_{i}",
                                    "size-in-gbs": 50 + (i * 10),
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": f"2026-12-1{i}T00:00:00Z",
                                }
                                for i in range(1, 6)
                            ]
                        }
                    return {
                        "data": [
                            {
                                "id": "ocid1.bak.root_vol_6",
                                "size-in-gbs": 120,
                                "lifecycle-state": "AVAILABLE",
                                "time-created": "2026-12-16T00:00:00Z",
                            }
                        ]
                    }
                if p3 == ["bv", "boot-volume-backup", "list"]:
                    if cid == comp_id:
                        return {
                            "data": [
                                {
                                    "id": "ocid1.bak.boot_prot",
                                    "size-in-gbs": 50,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-10T00:00:00Z",
                                },
                                {
                                    "id": "ocid1.bak.boot_old",
                                    "size-in-gbs": 80,
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-12T12:00:00Z",
                                },
                            ]
                        }
                    return {"data": []}
                if p3 == ["network", "public-ip", "list"]:
                    if cid == comp_id:
                        return {
                            "data": [
                                {
                                    "id": "ocid1.pubip.attached",
                                    "lifetime": "RESERVED",
                                    "lifecycle-state": "ASSIGNED",
                                    "assigned-entity-id": "ocid1.privateip.1",
                                    "time-created": "2026-12-20T05:00:00Z",
                                },
                                {
                                    "id": "ocid1.pubip.orphan_comp",
                                    "lifetime": "RESERVED",
                                    "lifecycle-state": "AVAILABLE",
                                    "assigned-entity-id": None,
                                    "time-created": "2026-12-20T07:00:00Z",
                                },
                            ]
                        }
                    return {
                        "data": [
                            {
                                "id": "ocid1.pubip.orphan_root",
                                "lifetime": "RESERVED",
                                "lifecycle-state": "AVAILABLE",
                                "assigned-entity-id": None,
                                "time-created": "2026-12-20T08:00:00Z",
                            }
                        ]
                    }
                if p3 == ["network", "nat-gateway", "list"]:
                    if cid == ten_id:
                        return {
                            "data": [
                                {
                                    "id": "ocid1.natgw.root_stray",
                                    "lifecycle-state": "AVAILABLE",
                                    "time-created": "2026-12-20T10:00:00Z",
                                }
                            ]
                        }
                    return {"data": []}
                if p3 == ["lb", "load-balancer", "list"]:
                    if cid == comp_id:
                        return {
                            "data": [
                                {
                                    "id": "ocid1.lb.comp1",
                                    "lifecycle-state": "ACTIVE",
                                    "time-created": "2026-12-20T09:00:00Z",
                                }
                            ]
                        }
                    return {"data": []}
                if p3 == ["os", "ns", "get"]:
                    return {"data": "axwlaaa2nx28"}
                if p3 == ["os", "bucket", "list"]:
                    if cid == comp_id:
                        return {
                            "data": [
                                {"name": "vt-bkt-inline", "approximate-size": 4_000_000_000},
                                {"name": "vt-bkt-fetch-1"},
                            ]
                        }
                    return {"data": [{"name": "vt-bkt-root-fetch"}]}
                if p3 == ["os", "bucket", "get"]:
                    bname = arg_list[arg_list.index("--bucket-name") + 1]
                    sz = 5_200_000_000 if bname == "vt-bkt-fetch-1" else 600_000_000
                    return {"data": {"name": bname, "approximate-size": sz}}
                return copy.deepcopy({"data": {}})
            finally:
                with self._lock:
                    self.active_count -= 1

    main_tid = threading.get_ident()

    # Verify subclass mock defaults to sequential (parallel=None -> peak_active == 1, main thread only)
    seq_default_runner = _InstrumentedInventoryRunner(jitter_parallel=False)
    accrual_seq = estimate_live_compartment_unbilled_accrual_usd(
        seq_default_runner,
        compartment_ocid=comp_id,
        tenancy_ocid=ten_id,
        availability_domains=PHOENIX_ADS,
        now_epoch=now_ep,
        parallel=None,
    )
    assert seq_default_runner.peak_active == 1
    assert seq_default_runner.read_tids == {main_tid}

    # (a.1) Accrual parallel=True (even with max_workers=16 requested -> clamped to <= 6) matches sequential 100%
    par_accrual_runner = _InstrumentedInventoryRunner(jitter_parallel=True)
    accrual_par = estimate_live_compartment_unbilled_accrual_usd(
        par_accrual_runner,
        compartment_ocid=comp_id,
        tenancy_ocid=ten_id,
        availability_domains=PHOENIX_ADS,
        now_epoch=now_ep,
        parallel=True,
        max_workers=16,
    )
    assert accrual_par == accrual_seq
    assert len(par_accrual_runner.read_tids) > 1
    assert 1 < par_accrual_runner.peak_active <= MAX_OCI_LIST_BATCH_WORKERS == 6
    assert par_accrual_runner.mutate_calls == []

    # (a.2) Reap parallel=True matches sequential 100% in OciReapReport AND mutating call sequence,
    # with zero mutating calls executed on worker threads!
    protected_ids = (
        "ocid1.instance.worker_protected",
        "ocid1.vol.protected_recovering",
        "ocid1.bak.boot_prot",
    )
    seq_reap_runner = _InstrumentedInventoryRunner(jitter_parallel=False)
    reap_seq = reap_orphan_paid_resources(
        seq_reap_runner,
        compartment_ocid=comp_id,
        tenancy_ocid=ten_id,
        availability_domains=PHOENIX_ADS,
        protected_ocids=protected_ids,
        now_epoch=now_ep,
        parallel=None,
    )
    assert seq_reap_runner.peak_active == 1
    assert seq_reap_runner.read_tids == {main_tid}
    assert seq_reap_runner.mutate_tids == {main_tid}

    par_reap_runner = _InstrumentedInventoryRunner(jitter_parallel=True)
    reap_par = reap_orphan_paid_resources(
        par_reap_runner,
        compartment_ocid=comp_id,
        tenancy_ocid=ten_id,
        availability_domains=PHOENIX_ADS,
        protected_ocids=protected_ids,
        now_epoch=now_ep,
        parallel=True,
        max_workers=12,
    )
    assert reap_par == reap_seq
    assert par_reap_runner.mutate_calls == seq_reap_runner.mutate_calls
    assert len(par_reap_runner.read_tids) > 1
    assert 1 < par_reap_runner.peak_active <= MAX_OCI_LIST_BATCH_WORKERS == 6
    assert par_reap_runner.mutate_tids == {main_tid}
    assert par_reap_runner.mutate_after_reads_only is True
    assert reap_par.terminated_vm_ocids == (
        "ocid1.instance.stopped_orphan",
        "ocid1.instance.rogue_od_expired",
        "ocid1.instance.root_a1_excess",
    )
    assert reap_par.downgraded_volume_ocids == ("ocid1.vol.staging_20vpu",)
    assert reap_par.deleted_volume_ocids == ("ocid1.vol.orphan_comp", "ocid1.vol.orphan_root")
    assert reap_par.deleted_boot_volume_ocids == (
        "ocid1.boot.orphan_ad1",
        "ocid1.boot.orphan_ad3",
        "ocid1.boot.orphan_root_ad2",
    )
    assert reap_par.deleted_backup_ocids == (
        "ocid1.bak.vol_1",
        "ocid1.bak.vol_2",
        "ocid1.bak.boot_old",
    )
    assert reap_par.deleted_public_ip_ocids == (
        "ocid1.pubip.orphan_comp",
        "ocid1.pubip.orphan_root",
    )

    # (b.1) Fail-closed exception propagation from ANY core worker thread (compute / bv / public-ip / attachments)
    for fail_prefix in (
        ["compute", "instance", "list"],
        ["bv", "boot-volume", "list"],
        ["bv", "volume", "list"],
        ["bv", "backup", "list"],
        ["network", "public-ip", "list"],
    ):
        class _FailAccrualRunner(_InstrumentedInventoryRunner):
            def run_json(self, args, **kw):
                if list(args[:3]) == fail_prefix:
                    raise RuntimeError(f"simulated_oci_failure:{' '.join(fail_prefix)}")
                return super().run_json(args, **kw)

        with pytest.raises(RuntimeError, match=f"simulated_oci_failure:{' '.join(fail_prefix)}"):
            estimate_live_compartment_unbilled_accrual_usd(
                _FailAccrualRunner(jitter_parallel=True),
                compartment_ocid=comp_id,
                tenancy_ocid=ten_id,
                availability_domains=PHOENIX_ADS,
                now_epoch=now_ep,
                parallel=True,
            )

    # (b.2) Legacy secondary probes (nat-gateway, load-balancer, os ns/bucket list/bucket get) tolerate
    # transient RuntimeError without aborting VM/volume/backup/public-IP accrual in sequential & parallel!
    for secondary_fail_prefixes in (
        (["network", "nat-gateway", "list"], ["lb", "load-balancer", "list"], ["os", "ns", "get"]),
        (["os", "bucket", "list"],),
        (["os", "bucket", "get"],),
    ):
        class _SecondaryErrRunner(_InstrumentedInventoryRunner):
            def run_json(self, args, **kw):
                if list(args[:3]) in secondary_fail_prefixes:
                    raise RuntimeError(f"transient_secondary_err:{' '.join(args[:3])}")
                return super().run_json(args, **kw)

        sec_res_seq = estimate_live_compartment_unbilled_accrual_usd(
            _SecondaryErrRunner(jitter_parallel=False),
            compartment_ocid=comp_id,
            tenancy_ocid=ten_id,
            availability_domains=PHOENIX_ADS,
            now_epoch=now_ep,
            parallel=False,
        )
        sec_res_par = estimate_live_compartment_unbilled_accrual_usd(
            _SecondaryErrRunner(jitter_parallel=True),
            compartment_ocid=comp_id,
            tenancy_ocid=ten_id,
            availability_domains=PHOENIX_ADS,
            now_epoch=now_ep,
            parallel=True,
        )
        assert sec_res_par == sec_res_seq
        assert sec_res_par["active_paid_vms"] == accrual_seq["active_paid_vms"] > 0
        assert sec_res_par["total_storage_gb"] == accrual_seq["total_storage_gb"] > 200.0
        assert sec_res_par["backup_count"] == accrual_seq["backup_count"] == 8
        assert sec_res_par["unattached_reserved_ips"] == accrual_seq["unattached_reserved_ips"] == 2
        assert sec_res_par["has_paid_footprint"] is True

    for fail_reap_prefix in (
        ["bv", "boot-volume", "list"],
        ["compute", "boot-volume-attachment", "list"],
        ["network", "public-ip", "list"],
    ):
        class _FailReapRunner(_InstrumentedInventoryRunner):
            def run_json(self, args, **kw):
                if list(args[:3]) == fail_reap_prefix:
                    raise RuntimeError(f"simulated_reap_failure:{' '.join(fail_reap_prefix)}")
                return super().run_json(args, **kw)

        fr_inst = _FailReapRunner(jitter_parallel=True)
        with pytest.raises(RuntimeError, match=f"simulated_reap_failure:{' '.join(fail_reap_prefix)}"):
            reap_orphan_paid_resources(
                fr_inst,
                compartment_ocid=comp_id,
                tenancy_ocid=ten_id,
                availability_domains=PHOENIX_ADS,
                protected_ocids=protected_ids,
                now_epoch=now_ep,
                parallel=True,
            )
        assert fr_inst.mutate_calls == []

    # Fast-fail cancellation: when spec_0 is still running slowly and spec_1 fails fast,
    # queued spec_2..spec_11 MUST be cancelled immediately without starting!
    started_specs: list[int] = []
    started_lock = threading.Lock()

    class _FastFailCancelRunner(OciCliRunner):
        def run_json(self, args, **kw):
            idx = int(args[-1])
            with started_lock:
                started_specs.append(idx)
            if idx == 0:
                time.sleep(0.35)
                return {"data": [{"idx": 0}]}
            if idx == 1:
                time.sleep(0.02)
                raise RuntimeError("boom_fast_spec_1")
            time.sleep(0.05)
            return {"data": [{"idx": idx}]}

    cancel_specs = [(i, ["compute", "instance", "list", str(i)]) for i in range(12)]
    with pytest.raises(RuntimeError, match="boom_fast_spec_1"):
        _run_json_batch(
            _FastFailCancelRunner(config_file=cfg, dry_run=False),
            cancel_specs,
            max_workers=2,
            parallel=True,
        )
    assert started_specs == [0, 1], f"Expected queued specs 2..11 to be cancelled without starting, got {started_specs}"

    # Invalid _run_json_batch arguments fail closed cleanly
    with pytest.raises(ValueError, match="max_workers"):
        _run_json_batch(seq_default_runner, [(("k",), ["os", "ns", "get"])], max_workers=0)
    with pytest.raises(ValueError, match="Duplicate key"):
        _run_json_batch(
            seq_default_runner,
            [(("dup",), ["os", "ns", "get"]), (("dup",), ["os", "ns", "get"])],
            parallel=True,
        )


def test_two_stage_budget_guard_preserves_undrained_volumes_at_270_and_purges_at_290_deadline_or_egress(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from lib.drive_archive import _parse_iso_epoch
    from lib.oci_control_plane import (
        MAX_OCI_BUDGET_USD,
        MAX_OCI_MONTHLY_EGRESS_BYTES,
        OCI_EMERGENCY_HALT_FLAG_REL,
        OCI_ZERO_SPEND_HARD_DEADLINE_UTC,
        SPAWN_CUTOFF_OCI_USD,
        STORAGE_EMERGENCY_PURGE_BUDGET_USD,
        OciInfraManifest,
        enforce_zero_true_spend_guard,
    )

    assert MAX_OCI_BUDGET_USD == pytest.approx(287.0)
    assert SPAWN_CUTOFF_OCI_USD == pytest.approx(215.0)
    assert STORAGE_EMERGENCY_PURGE_BUDGET_USD == pytest.approx(295.0)

    monkeypatch.setattr("lib.oci_lifecycle_guard.time.sleep", lambda _s: None)
    monkeypatch.setattr(
        "lib.oci_lifecycle_guard.subprocess.run",
        lambda *a, **kw: subprocess.CompletedProcess(a[0], 0, "", ""),
    )

    comp_id = "ocid1.compartment.oc1..studycomp_2stage"
    ten_id = "ocid1.tenancy.oc1..roottenancy_2stage"
    ssh_priv = oci_tmp_dir / "id_ed25519"
    ssh_pub = oci_tmp_dir / "id_ed25519.pub"
    ssh_priv.write_text("dummy", encoding="utf-8")
    ssh_pub.write_text("dummy", encoding="utf-8")
    infra = OciInfraManifest(
        tenancy_name="paul62285",
        tenancy_ocid=ten_id,
        user_ocid="ocid1.user.oc1..testuser",
        region="us-phoenix-1",
        availability_domains=PHOENIX_ADS,
        compartment_ocid=comp_id,
        vcn_ocid="ocid1.vcn.oc1..testvcn",
        public_subnet_ocid="ocid1.subnet.oc1..testsub",
        budget_ocid="ocid1.budget.oc1..testbud",
        ssh_private_key_path=ssh_priv,
        ssh_public_key_path=ssh_pub,
        raw={
            "promo_start_utc": "2026-12-17T00:00:00Z",
            "promo_hard_deadline_utc": OCI_ZERO_SPEND_HARD_DEADLINE_UTC,
        },
    )

    def _run_scenario(
        case_name: str,
        *,
        usage_usd: float,
        now_iso: str,
        egress_bytes: int = 0,
    ) -> tuple[dict, Path, dict[str, list]]:
        case_dir = oci_tmp_dir / case_name
        (case_dir / "logs").mkdir(parents=True, exist_ok=True)
        ledger = OciSpendLedger(case_dir / "logs" / "oci_spend_ledger.jsonl", max_budget_usd=MAX_OCI_BUDGET_USD)
        if egress_bytes > 0:
            ledger.record_outbound_egress(egress_bytes, resource_id="drain_a1", note="test_egress")

        obs: dict[str, list] = {
            "terminated_vms": [],
            "detached_atts": [],
            "deleted_vols": [],
            "vpu_updates": [],
        }

        now_ep = _parse_iso_epoch(now_iso)
        assert now_ep is not None
        import datetime as _dt

        recent_created_iso = (
            _dt.datetime.fromtimestamp(now_ep - 3600.0, tz=_dt.timezone.utc)
            .strftime("%Y-%m-%dT%H:%M:%SZ")
        )

        class _ScenarioRunner(OciCliRunner):
            def query_live_usage_usd(self, *a, **kw):
                return usage_usd

            def run_json(self, args, **kw):
                cid = args[args.index("--compartment-id") + 1] if "--compartment-id" in args else ""
                if args[:3] == ["compute", "instance", "list"]:
                    if cid != comp_id:
                        return {"data": []}
                    return {
                        "data": [
                            {
                                "id": "ocid1.instance.drain_a1",
                                "shape": "VM.Standard.A1.Flex",
                                "availability-domain": "JkfB:PHX-AD-1",
                                "lifecycle-state": "RUNNING",
                                "time-created": "2026-12-17T00:00:00Z",
                                "shape-config": {"ocpus": 2, "memory-in-gbs": 12},
                                "freeform-tags": {"vardictrust_role": "always_free_sentinel"},
                            },
                            {
                                "id": "ocid1.instance.e5_worker",
                                "shape": "VM.Standard.E5.Flex",
                                "availability-domain": "JkfB:PHX-AD-1",
                                "lifecycle-state": "RUNNING",
                                "time-created": recent_created_iso,
                                "shape-config": {"ocpus": 16, "memory-in-gbs": 128},
                                "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
                                "freeform-tags": {"vardictrust_role": "phase1_worker"},
                            },
                            {
                                "id": "ocid1.instance.s3_worker",
                                "shape": "VM.Standard3.Flex",
                                "availability-domain": "JkfB:PHX-AD-2",
                                "lifecycle-state": "RUNNING",
                                "time-created": recent_created_iso,
                                "shape-config": {"ocpus": 8, "memory-in-gbs": 64},
                                "preemptible-instance-config": {"preemption-action": {"type": "TERMINATE"}},
                                "freeform-tags": {"vardictrust_role": "phase1_worker"},
                            },
                        ]
                        if not obs["terminated_vms"]
                        else [
                            {
                                "id": "ocid1.instance.drain_a1",
                                "shape": "VM.Standard.A1.Flex",
                                "availability-domain": "JkfB:PHX-AD-1",
                                "lifecycle-state": "RUNNING",
                                "time-created": "2026-12-17T00:00:00Z",
                                "shape-config": {"ocpus": 2, "memory-in-gbs": 12},
                                "freeform-tags": {"vardictrust_role": "always_free_sentinel"},
                            }
                        ]
                    }
                if args[:3] == ["compute", "instance", "terminate"]:
                    obs["terminated_vms"].append(args[args.index("--instance-id") + 1])
                    return {"data": {}}
                if args[:3] == ["compute", "volume-attachment", "list"]:
                    if cid != comp_id:
                        return {"data": []}
                    rows = []
                    if "ocid1.volatt.a1_drain" not in obs["detached_atts"]:
                        rows.append(
                            {
                                "id": "ocid1.volatt.a1_drain",
                                "instance-id": "ocid1.instance.drain_a1",
                                "volume-id": "ocid1.vol.a1_attached_20vpu",
                                "lifecycle-state": "ATTACHED",
                            }
                        )
                    if "ocid1.volatt.e5_worker" not in obs["detached_atts"]:
                        rows.append(
                            {
                                "id": "ocid1.volatt.e5_worker",
                                "instance-id": "ocid1.instance.e5_worker",
                                "volume-id": "ocid1.vol.w03_p5_20vpu",
                                "lifecycle-state": "ATTACHED",
                            }
                        )
                    return {"data": rows}
                if args[:3] == ["compute", "volume-attachment", "detach"]:
                    obs["detached_atts"].append(args[args.index("--volume-attachment-id") + 1])
                    return {"data": {}}
                if args[:3] == ["bv", "volume", "list"]:
                    if cid != comp_id:
                        return {"data": []}
                    vols = [
                        {
                            "id": "ocid1.vol.a1_attached_20vpu",
                            "size-in-gbs": 1200,
                            "vpus-per-gb": 20,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": recent_created_iso,
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                        {
                            "id": "ocid1.vol.w03_p5_20vpu",
                            "size-in-gbs": 1500,
                            "vpus-per-gb": 20,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": recent_created_iso,
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                        {
                            "id": "ocid1.vol.w06_p8a_0vpu",
                            "size-in-gbs": 2000,
                            "vpus-per-gb": 0,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": recent_created_iso,
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                        {
                            "id": "ocid1.vol.w00_p1_none_vpu",
                            "size-in-gbs": 1000,
                            "vpus-per-gb": None,
                            "lifecycle-state": "AVAILABLE",
                            "time-created": recent_created_iso,
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                    ]
                    return {"data": [v for v in vols if v["id"] not in obs["deleted_vols"]]}
                if args[:3] == ["bv", "volume", "update"]:
                    vid = args[args.index("--volume-id") + 1]
                    vpu = args[args.index("--vpus-per-gb") + 1]
                    assert "--force" in args
                    obs["vpu_updates"].append((vid, vpu))
                    return {"data": {}}
                if args[:3] == ["bv", "volume", "delete"]:
                    obs["deleted_vols"].append(args[args.index("--volume-id") + 1])
                    return {"data": {}}
                return {"data": []}

        rep = enforce_zero_true_spend_guard(
            _ScenarioRunner(dry_run=False),
            infra=infra,
            spend_ledger=ledger,
            cache_dir=case_dir,
            now_epoch=_parse_iso_epoch(now_iso),
        )
        return rep, case_dir, obs

    all_vol_ids = {
        "ocid1.vol.a1_attached_20vpu",
        "ocid1.vol.w03_p5_20vpu",
        "ocid1.vol.w06_p8a_0vpu",
        "ocid1.vol.w00_p1_none_vpu",
    }

    # Stage 1: $287.00 <= guarded_spend_usd < $295.00 on Day 8 (before Day-27)
    rep_s1, dir_s1, obs_s1 = _run_scenario(
        "stage1_compute_kill_preserve_vols",
        usage_usd=276.0,  # + 16h lag burn (~$14.67) puts guarded_spend_usd in [$287, $295)
        now_iso="2026-12-25T17:00:00Z",
    )
    assert 287.0 <= rep_s1["guarded_spend_usd"] < 295.0
    assert rep_s1["emergency_teardown_triggered"] is True
    assert rep_s1["ok"] is False
    assert rep_s1["force_delete_undrained"] is False
    assert rep_s1["storage_emergency_purge_budget_usd"] == pytest.approx(295.0)
    assert any(r.startswith("budget_cap_reached:") for r in rep_s1["trigger_reasons"])
    assert (dir_s1 / OCI_EMERGENCY_HALT_FLAG_REL).is_file()
    # Paid compute VMs terminated; Always-Free drain_a1 preserved with its attached undrained volume untouched!
    assert set(obs_s1["terminated_vms"]) == {"ocid1.instance.e5_worker", "ocid1.instance.s3_worker"}
    assert rep_s1["teardown_report"]["kept_a1_vm_ocids"] == ("ocid1.instance.drain_a1",)
    assert "ocid1.volatt.a1_drain" not in obs_s1["detached_atts"]
    assert "ocid1.volatt.e5_worker" in obs_s1["detached_atts"]
    # ZERO undrained block volumes deleted; >0 VPU undrained volumes downgraded to 0 VPU exactly once!
    assert obs_s1["deleted_vols"] == []
    assert rep_s1["teardown_report"]["deleted_volume_ocids"] == ()
    assert set(rep_s1["teardown_report"]["refused_undrained_volume_ocids"]) == all_vol_ids
    assert obs_s1["vpu_updates"] == [
        ("ocid1.vol.a1_attached_20vpu", "0"),
        ("ocid1.vol.w03_p5_20vpu", "0"),
    ]

    # Stage 2a: guarded_spend_usd >= $295.00 -> force_delete_undrained=True purges all volumes ($0.00 card spend)
    rep_s2a, dir_s2a, obs_s2a = _run_scenario(
        "stage2a_295_storage_purge",
        usage_usd=293.0,  # + 16h lag burn puts guarded_spend_usd >= $295.00
        now_iso="2026-12-25T17:00:00Z",
    )
    assert rep_s2a["guarded_spend_usd"] >= 295.0
    assert rep_s2a["emergency_teardown_triggered"] is True
    assert rep_s2a["force_delete_undrained"] is True
    assert rep_s2a["storage_emergency_purge_budget_usd"] == pytest.approx(295.0)
    assert (dir_s2a / OCI_EMERGENCY_HALT_FLAG_REL).is_file()
    assert set(obs_s2a["terminated_vms"]) == {"ocid1.instance.e5_worker", "ocid1.instance.s3_worker"}
    assert set(obs_s2a["detached_atts"]) == {"ocid1.volatt.a1_drain", "ocid1.volatt.e5_worker"}
    assert set(obs_s2a["deleted_vols"]) == all_vol_ids
    assert set(rep_s2a["teardown_report"]["deleted_volume_ocids"]) == all_vol_ids
    assert rep_s2a["teardown_report"]["refused_undrained_volume_ocids"] == ()

    # Stage 2b: Day-27 promo_hard_deadline_reached -> force_delete_undrained=True even below $287
    rep_s2b, _dir_s2b, obs_s2b = _run_scenario(
        "stage2b_day27_deadline_purge",
        usage_usd=150.0,
        now_iso="2027-01-13T00:01:00Z",
    )
    assert rep_s2b["guarded_spend_usd"] < 287.0
    assert rep_s2b["emergency_teardown_triggered"] is True
    assert any(r.startswith("promo_hard_deadline_reached:") for r in rep_s2b["trigger_reasons"])
    assert rep_s2b["force_delete_undrained"] is True
    assert set(obs_s2b["deleted_vols"]) == all_vol_ids

    # Stage 2c: egress_cap_reached -> force_delete_undrained=True even below $287 and before Day-27
    rep_s2c, _dir_s2c, obs_s2c = _run_scenario(
        "stage2c_egress_cap_purge",
        usage_usd=150.0,
        now_iso="2026-12-25T17:00:00Z",
        egress_bytes=MAX_OCI_MONTHLY_EGRESS_BYTES,
    )
    assert rep_s2c["guarded_spend_usd"] < 287.0
    assert rep_s2c["emergency_teardown_triggered"] is True
    assert any(r.startswith("egress_cap_reached:") for r in rep_s2c["trigger_reasons"])
    assert rep_s2c["force_delete_undrained"] is True
    assert set(obs_s2c["deleted_vols"]) == all_vol_ids


def test_parked_local_is_inactive_for_protected_ocids_and_orphan_reaper_preserves_staging_volumes(
    oci_tmp_dir: Path,
) -> None:
    """
    `PARKED_LOCAL` workers are treated as inactive in `_INACTIVE_PHASE1_WORKER_STATES` (so stale
    instance/attachment OCIDs are not marked active in `load_active_phase1_protected_ocids`), while
    their unattached `vardictrust_role=staging` block volumes are strictly preserved by orphan reaper
    (downgraded to 0 VPU if >0 VPU, NEVER deleted).
    """
    from lib.oci_control_plane import (
        OCI_PHASE1_STATE_REL,
        _INACTIVE_PHASE1_WORKER_STATES,
        load_active_phase1_protected_ocids,
        reap_orphan_paid_resources,
    )

    assert "PARKED_LOCAL" in _INACTIVE_PHASE1_WORKER_STATES
    state_file = oci_tmp_dir / OCI_PHASE1_STATE_REL
    state_file.parent.mkdir(parents=True, exist_ok=True)
    state_file.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "head": {
                    "instance_ocid": "ocid1.instance.oc1.phx.head_active",
                    "state": "RUNNING",
                },
                "workers": {
                    "w00_p1_ablator": {
                        "worker_id": "w00_p1_ablator",
                        "state": "PARKED_LOCAL",
                        "instance_ocid": "ocid1.instance.oc1.phx.parked_w00_vm",
                        "volume_ocid": "ocid1.volume.oc1.phx.parked_w00_vol",
                        "attachment_ocid": "ocid1.volumeattachment.oc1.phx.parked_w00_att",
                    },
                    "w04_p6": {
                        "worker_id": "w04_p6",
                        "state": "RUNNING",
                        "instance_ocid": "ocid1.instance.oc1.phx.active_w04_vm",
                        "volume_ocid": "ocid1.volume.oc1.phx.active_w04_vol",
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    protected = load_active_phase1_protected_ocids(oci_tmp_dir)
    assert "ocid1.instance.oc1.phx.head_active" in protected
    assert "ocid1.instance.oc1.phx.active_w04_vm" in protected
    assert "ocid1.volume.oc1.phx.active_w04_vol" in protected
    assert "ocid1.instance.oc1.phx.parked_w00_vm" not in protected
    assert "ocid1.volume.oc1.phx.parked_w00_vol" not in protected
    assert "ocid1.volumeattachment.oc1.phx.parked_w00_att" not in protected

    deleted_vols: list[str] = []
    downgraded_vols: list[tuple[str, int]] = []

    def _fake_oci(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        def _ok(payload: Any) -> subprocess.CompletedProcess[str]:
            return subprocess.CompletedProcess(cmd, 0, stdout=json.dumps(payload), stderr="")

        joined = " ".join(cmd)
        if "bv volume list" in joined:
            return _ok(
                {
                    "data": [
                        {
                            "id": "ocid1.volume.oc1.phx.parked_w00_vol",
                            "lifecycle-state": "AVAILABLE",
                            "vpus-per-gb": 20,
                            "time-created": "2026-12-20T00:00:00Z",
                            "freeform-tags": {"vardictrust_role": "staging", "vardictrust_worker": "w00_p1_ablator"},
                        }
                    ]
                }
            )
        if "bv volume update" in joined:
            vid = cmd[cmd.index("--volume-id") + 1]
            vpu = int(cmd[cmd.index("--vpus-per-gb") + 1])
            downgraded_vols.append((vid, vpu))
            return _ok({"data": {"id": vid, "vpus-per-gb": vpu}})
        if "bv volume delete" in joined:
            deleted_vols.append(cmd[cmd.index("--volume-id") + 1])
            return _ok({"data": {}})
        return _ok({"data": []})

    rep = reap_orphan_paid_resources(
        OciCliRunner(subprocess_runner=_fake_oci, dry_run=False),
        compartment_ocid="ocid1.compartment.oc1..comp1",
        cache_dir=oci_tmp_dir,
    )
    assert deleted_vols == []
    assert rep.deleted_volume_ocids == ()
    assert downgraded_vols == [("ocid1.volume.oc1.phx.parked_w00_vol", 0)]








