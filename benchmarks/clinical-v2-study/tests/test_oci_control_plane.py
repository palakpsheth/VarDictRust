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
    assert reloaded.can_spawn(20.0, active_in_flight_max_usd=140.0) is True
    assert reloaded.can_spawn(26.0, active_in_flight_max_usd=140.0) is False  # 75 + 140 + 26 = 241 > 240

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


def test_enforce_zero_true_spend_guard_triggers_teardown_on_budget_deadline_and_rogue_od(oci_tmp_dir: Path) -> None:
    from lib.drive_archive import _parse_iso_epoch
    from lib.oci_control_plane import (
        OCI_ZERO_SPEND_HARD_DEADLINE_UTC,
        OciInfraManifest,
        enforce_zero_true_spend_guard,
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



