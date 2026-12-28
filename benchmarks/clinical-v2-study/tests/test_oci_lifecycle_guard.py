# Real-data provenance:
# - Real x86_64 ELF VarDictRust release binary at /mnt/media_backups/VarDictRust/target/release/vardictrust
# - Official Oracle Always Free SKUs B93297 (A1 OCPU), B93298 (A1 RAM), Phoenix ADs JkfB:PHX-AD-1..3
from __future__ import annotations

import hashlib
from pathlib import Path
import shutil
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR
from lib.oci_always_free_drain import MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES
from lib.oci_control_plane import OciCliRunner, OciSpendLedger, PHOENIX_ADS
from lib.oci_lifecycle_guard import (
    A1_PERMANENT_BOOT_GB,
    ALWAYS_FREE_BLOCK_POOL_GB,
    ALWAYS_FREE_MAX_BACKUPS,
    ALWAYS_FREE_MAX_VPUS,
    DAY_27_TEARDOWN_DEADLINE,
    DEFAULT_CONSERVATIVE_A1_FREE_OCPUS,
    DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB,
    DEFAULT_RERUN_ARMS,
    PHASE2_TARGET_MAX_USD,
    build_incremental_rerun_plan,
    collect_live_tenancy_inventory,
    detect_live_a1_always_free_cap,
    probe_always_free_compliance,
    render_anti_reclamation_systemd_units,
    run_day27_paid_teardown,
)


REAL_X86_VARDICTRUST_BIN = Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")


@pytest.fixture
def oci_tmp_dir():
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_oci_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def test_day27_full_inventory_daily_p95_timer_and_restore_only_rerun(oci_tmp_dir: Path):
    # Review Focus #5: conservative 2/12 default unless Usage API confirms $0.00 on B93297/B93298,
    # full boot+block+backup+Reserved-IP+Object-Storage audit, daily >=90m anti-reclamation timer,
    # Day-27 full teardown refusing undrained volumes, and restore-only Phase-2 rerun plan.
    assert DAY_27_TEARDOWN_DEADLINE == 27
    assert ALWAYS_FREE_BLOCK_POOL_GB == 200
    assert ALWAYS_FREE_MAX_VPUS == 10
    assert ALWAYS_FREE_MAX_BACKUPS == 5
    assert A1_PERMANENT_BOOT_GB == 150
    assert DEFAULT_CONSERVATIVE_A1_FREE_OCPUS == 2
    assert DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB == 12

    # 1) Live usage-api B93297/B93298 cap probe (requires >=48h uptime AND non-zero tenancy Usage rows)
    class _UsageRunner(OciCliRunner):
        def __init__(self, amount: float | None, *, tenancy_amount: float | None = 1.25) -> None:
            super().__init__(dry_run=True)
            self.amount = amount
            self.tenancy_amount = tenancy_amount
            self.seen_skus: list[tuple[str, ...]] = []

        def query_live_usage_usd(self, tenancy_ocid, start_date_utc, end_date_utc, *, sku_part_numbers=None):
            skus = tuple(sku_part_numbers or ())
            self.seen_skus.append(skus)
            if not skus:
                return self.tenancy_amount
            return self.amount

    free_runner = _UsageRunner(0.0, tenancy_amount=1.25)
    assert detect_live_a1_always_free_cap(
        free_runner,
        "ocid1.tenancy.oc1..test",
        probed_ocpus=4,
        probed_ram_gib=24,
        start_date_utc="2026-12-17",
        end_date_utc="2026-12-19",
        a1_uptime_hours=48.0,
    ) == (4, 24)
    assert ("B93297", "B93298") in free_runner.seen_skus

    # Lagged $0.00 tenancy Usage API OR < 48h uptime MUST reject 4/24 and stay at conservative (2, 12)
    lagged_tenancy_runner = _UsageRunner(0.0, tenancy_amount=0.0)
    assert detect_live_a1_always_free_cap(
        lagged_tenancy_runner,
        "ocid1.tenancy.oc1..test",
        probed_ocpus=4,
        probed_ram_gib=24,
        start_date_utc="2026-12-17",
        end_date_utc="2026-12-19",
        a1_uptime_hours=72.0,
    ) == (2, 12)
    assert detect_live_a1_always_free_cap(
        _UsageRunner(0.0, tenancy_amount=1.25),
        "ocid1.tenancy.oc1..test",
        probed_ocpus=4,
        probed_ram_gib=24,
        start_date_utc="2026-12-17",
        end_date_utc="2026-12-19",
        a1_uptime_hours=47.5,
    ) == (2, 12)

    billed_runner = _UsageRunner(0.48, tenancy_amount=1.25)
    assert detect_live_a1_always_free_cap(
        billed_runner,
        "ocid1.tenancy.oc1..test",
        probed_ocpus=4,
        probed_ram_gib=24,
        start_date_utc="2026-12-17",
        end_date_utc="2026-12-19",
        a1_uptime_hours=48.0,
    ) == (2, 12)

    # Probe window < 24h stays conservative (2, 12) even if usage returns 0.0 and uptime >= 48h
    assert detect_live_a1_always_free_cap(
        free_runner,
        "ocid1.tenancy.oc1..test",
        probed_ocpus=4,
        probed_ram_gib=24,
        start_date_utc="2026-12-17",
        end_date_utc="2026-12-17",
        a1_uptime_hours=48.0,
    ) == (2, 12)

    # 2) Always-Free compliance auditor
    compliant_inv = {
        "a1_ocpus": 2,
        "a1_ram_gib": 12,
        "e2_micro_count": 0,
        "paid_vm_count": 0,
        "volumes_gb": 0,
        "boot_volumes_gb": 150,
        "max_volume_vpus": 10,
        "backup_count": 2,
        "unattached_reserved_ips": 0,
        "object_storage_bytes": 4_500_000_000,
    }
    ok_rep = probe_always_free_compliance(compliant_inv)
    assert ok_rep.compliant is True
    assert ok_rep.requires_a1_resize is False
    assert ok_rep.violations == ()

    # 4/24 A1.Flex flagged for resize under conservative 2/12 default, but compliant if 4/24 verified
    a1_4_24 = dict(compliant_inv, a1_ocpus=4, a1_ram_gib=24)
    rep_4_24_conservative = probe_always_free_compliance(a1_4_24)
    assert rep_4_24_conservative.compliant is False
    assert rep_4_24_conservative.requires_a1_resize is True

    rep_4_24_confirmed = probe_always_free_compliance(
        a1_4_24, detected_a1_free_ocpu_cap=4, detected_a1_free_ram_gib_cap=24
    )
    assert rep_4_24_confirmed.compliant is True
    assert rep_4_24_confirmed.requires_a1_resize is False

    # Violations: >200 GB volumes+boot_volumes, >10 VPU, >5 backups, >0 unattached Reserved IPs, >9.0 GB decimal Object Storage, >0 E2.1.Micro
    bad_inv = {
        "a1_ocpus": 2,
        "a1_ram_gib": 12,
        "e2_micro_count": 1,
        "paid_vm_count": 1,
        "volumes_gb": 100,
        "boot_volumes_gb": 150,
        "max_volume_vpus": 20,
        "backup_count": 6,
        "unattached_reserved_ips": 1,
        "object_storage_bytes": MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES + 1,
    }
    bad_rep = probe_always_free_compliance(bad_inv)
    assert bad_rep.compliant is False
    joined = " | ".join(bad_rep.violations).lower()
    assert "200" in joined
    assert "vpu" in joined
    assert "backup" in joined
    assert "reserved" in joined
    assert "object storage" in joined
    assert "e2.1.micro" in joined
    assert "paid vm" in joined

    # 3) Anti-reclamation systemd units: daily 04:00:00 >= 90 min/day (6.25% > 5% 7d p95) at >= 25% CPU & RAM
    units = render_anti_reclamation_systemd_units(daily_duration_min=90, target_cpu_pct=25, target_ram_pct=25)
    assert "vardictrust-anti-reclamation.timer" in units
    assert "vardictrust-anti-reclamation.service" in units
    assert "OnCalendar=*-*-* 04:00:00" in units["vardictrust-anti-reclamation.timer"]
    assert "TARGET_CPU_PCT=25" in units["vardictrust-anti-reclamation.service"]
    assert "TARGET_RAM_PCT=25" in units["vardictrust-anti-reclamation.service"]
    assert "DAILY_DURATION_MIN=90" in units["vardictrust-anti-reclamation.service"]

    with pytest.raises(ValueError, match="60"):
        render_anti_reclamation_systemd_units(daily_duration_min=45)
    with pytest.raises(ValueError, match="25"):
        render_anti_reclamation_systemd_units(daily_duration_min=90, target_cpu_pct=10)

    # 4) Day-27 full teardown enumerates VMs (incl STOPPED), block vols, per-AD boot vols, backups, Reserved IPs; refuses undrained staging vol
    teardown_calls: list[list[str]] = []

    class _TeardownRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=True)

        def run_json(self, args, **kw):
            teardown_calls.append(list(args))
            if args[:3] == ["compute", "instance", "list"]:
                return {
                    "data": [
                        {
                            "id": "ocid1.instance.a1",
                            "shape": "VM.Standard.A1.Flex",
                            "availability-domain": "JkfB:PHX-AD-1",
                            "lifecycle-state": "RUNNING",
                            "shape-config": {"ocpus": 4.0, "memory-in-gbs": 24.0},
                        },
                        {
                            "id": "ocid1.instance.e5_stopped",
                            "shape": "VM.Standard.E5.Flex",
                            "availability-domain": "JkfB:PHX-AD-2",
                            "lifecycle-state": "STOPPED",
                            "shape-config": {"ocpus": 13.0, "memory-in-gbs": 104.0},
                        },
                    ]
                }
            if args[:3] == ["bv", "volume", "list"]:
                return {
                    "data": [
                        {
                            "id": "ocid1.vol.drained",
                            "lifecycle-state": "AVAILABLE",
                            "size-in-gbs": 2000,
                            "vpus-per-gb": 0,
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                        {
                            "id": "ocid1.vol.undrained",
                            "lifecycle-state": "AVAILABLE",
                            "size-in-gbs": 1500,
                            "vpus-per-gb": 0,
                            "freeform-tags": {"vardictrust_role": "staging"},
                        },
                    ]
                }
            if args[:3] == ["compute", "boot-volume-attachment", "list"]:
                ad = args[args.index("--availability-domain") + 1]
                if ad == "JkfB:PHX-AD-1":
                    return {"data": [{"instance-id": "ocid1.instance.a1", "boot-volume-id": "ocid1.boot.a1", "lifecycle-state": "ATTACHED"}]}
                return {"data": []}
            if args[:3] == ["bv", "boot-volume", "list"]:
                ad = args[args.index("--availability-domain") + 1]
                if ad == "JkfB:PHX-AD-1":
                    return {"data": [{"id": "ocid1.boot.a1", "size-in-gbs": 150, "vpus-per-gb": 10, "lifecycle-state": "AVAILABLE"}]}
                if ad == "JkfB:PHX-AD-2":
                    return {"data": [{"id": "ocid1.boot.orphan_ad2", "size-in-gbs": 50, "vpus-per-gb": 10, "lifecycle-state": "AVAILABLE"}]}
                return {"data": []}
            if args[:3] == ["bv", "backup", "list"]:
                return {
                    "data": [
                        {"id": f"ocid1.volbak.{i}", "lifecycle-state": "AVAILABLE", "time-created": f"2026-12-0{i}T00:00:00Z"}
                        for i in range(1, 7)
                    ]
                }
            if args[:3] == ["bv", "boot-volume-backup", "list"]:
                return {"data": []}
            if args[:3] == ["network", "public-ip", "list"]:
                return {
                    "data": [
                        {"id": "ocid1.publicip.unattached", "lifetime": "RESERVED", "lifecycle-state": "AVAILABLE", "assigned-entity-id": None},
                        {"id": "ocid1.publicip.ephemeral", "lifetime": "EPHEMERAL", "lifecycle-state": "ASSIGNED", "assigned-entity-id": "ocid1.vnic.a1"},
                    ]
                }
            return {"data": {}}

    td_rep = run_day27_paid_teardown(
        _TeardownRunner(),
        compartment_ocid="ocid1.compartment.oc1..study",
        availability_domains=PHOENIX_ADS,
        mode="always-free-sentinel",
        verified_drained_volume_ocids=("ocid1.vol.drained",),
        detected_a1_free_ocpu_cap=2,
        detected_a1_free_ram_gib_cap=12,
    )
    assert td_rep.mode == "always-free-sentinel"
    assert td_rep.kept_a1_vm_ocids == ("ocid1.instance.a1",)
    assert td_rep.resized_a1_vm_ocids == ("ocid1.instance.a1",)
    assert td_rep.terminated_vm_ocids == ("ocid1.instance.e5_stopped",)
    assert td_rep.deleted_volume_ocids == ("ocid1.vol.drained",)
    assert td_rep.refused_undrained_volume_ocids == ("ocid1.vol.undrained",)
    assert td_rep.deleted_boot_volume_ocids == ("ocid1.boot.orphan_ad2",)
    assert td_rep.deleted_backup_ocids == ("ocid1.volbak.1",)  # 6 backups -> delete oldest 1 to stay <= 5
    assert td_rep.deleted_public_ip_ocids == ("ocid1.publicip.unattached",)
    assert td_rep.ok is False  # undrained volume refused!
    # Every destructive call MUST pass --force, and all 3 ADs must have bv boot-volume list called
    bv_boot_list_ads = [c[c.index("--availability-domain") + 1] for c in teardown_calls if c[:3] == ["bv", "boot-volume", "list"]]
    assert tuple(dict.fromkeys(bv_boot_list_ads)) == PHOENIX_ADS
    for call in teardown_calls:
        if any(op in call[:4] for op in ("terminate", "delete")):
            assert "--force" in call
    assert not any("ocid1.vol.undrained" in c and "delete" in c for c in teardown_calls)
    assert not any("ocid1.boot.a1" in c and "delete" in c for c in teardown_calls)

    # 5) Incremental Phase-2 v2.0.0-rc1 rerun planner: default path, real x86_64 ELF SHA-256 + introspect, restore-only, <= $40.00
    ledger = OciSpendLedger(oci_tmp_dir / "oci_spend_ledger.jsonl")
    plan_default_path = build_incremental_rerun_plan(
        "v2.0.0-rc1",
        cache_dir=oci_tmp_dir,
        spend_ledger=ledger,
        introspect=False,
    )
    assert plan_default_path.candidate_bin_path == str(oci_tmp_dir / "cargo-target" / "release" / "vardictrust")
    assert plan_default_path.drive_archive == "restore-only"
    assert plan_default_path.skip_plane0_prep is True
    assert plan_default_path.seed_baseline_arms == ("Arm_A", "Arm_SoC")
    assert plan_default_path.arms == DEFAULT_RERUN_ARMS
    assert "Arm_B1_gateG" in plan_default_path.arms
    assert plan_default_path.projected_usd <= PHASE2_TARGET_MAX_USD
    assert plan_default_path.within_budget is True
    assert "--allow-detached-bin" in plan_default_path.introspect_command

    if REAL_X86_VARDICTRUST_BIN.is_file():
        plan_real_bin = build_incremental_rerun_plan(
            "v2.0.0-rc1",
            candidate_bin_path=REAL_X86_VARDICTRUST_BIN,
            cache_dir=oci_tmp_dir,
            spend_ledger=ledger,
            introspect=True,
        )
        expected_bin_sha = hashlib.sha256(REAL_X86_VARDICTRUST_BIN.read_bytes()).hexdigest()
        assert plan_real_bin.binary_exists is True
        assert plan_real_bin.binary_sha256 == expected_bin_sha
        assert plan_real_bin.binary_elf_arch == "x86_64"
        assert len(plan_real_bin.available_presets) >= 6
        assert "wgs" in plan_real_bin.available_presets
        assert plan_real_bin.drive_archive == "restore-only"
        assert plan_real_bin.projected_usd <= 40.00

        # x86_64 binary on a1_always_free (aarch64) MUST fail arch check
        with pytest.raises(ValueError, match="Architecture mismatch"):
            build_incremental_rerun_plan(
                "v2.0.0-rc1",
                candidate_bin_path=REAL_X86_VARDICTRUST_BIN,
                execution_backend="a1_always_free",
                cache_dir=oci_tmp_dir,
                introspect=False,
            )


def test_day27_zero_footprint_mode_terminates_all_vms_and_backups(oci_tmp_dir: Path):
    calls: list[list[str]] = []

    class _ZeroFootprintRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=True)

        def run_json(self, args, **kw):
            calls.append(list(args))
            if args[:3] == ["compute", "instance", "list"]:
                return {
                    "data": [
                        {"id": "ocid1.instance.a1", "shape": "VM.Standard.A1.Flex", "availability-domain": "JkfB:PHX-AD-1", "lifecycle-state": "RUNNING", "shape-config": {"ocpus": 2, "memory-in-gbs": 12}},
                    ]
                }
            if args[:3] == ["bv", "backup", "list"]:
                return {"data": [{"id": "ocid1.volbak.only", "lifecycle-state": "AVAILABLE", "time-created": "2026-12-10T00:00:00Z"}]}
            if args[:3] in (["bv", "volume", "list"], ["compute", "boot-volume-attachment", "list"], ["bv", "boot-volume", "list"], ["bv", "boot-volume-backup", "list"], ["network", "public-ip", "list"]):
                return {"data": []}
            return {"data": {}}

    rep = run_day27_paid_teardown(
        _ZeroFootprintRunner(),
        compartment_ocid="ocid1.compartment.oc1..study",
        mode="zero-footprint",
    )
    assert rep.ok is True
    assert rep.kept_a1_vm_ocids == ()
    assert rep.terminated_vm_ocids == ("ocid1.instance.a1",)
    assert rep.deleted_backup_ocids == ("ocid1.volbak.only",)
    assert any(c[:3] == ["compute", "instance", "terminate"] and "--preserve-boot-volume" in c and "false" in c and "--force" in c for c in calls)


def test_live_inventory_audit_dry_run_teardown_and_rerun_budget_guards(oci_tmp_dir: Path):
    # Test raw OCI list inventory -> probe_always_free_compliance + dry-run teardown + budget gate
    class _InvRunner(OciCliRunner):
        def __init__(self) -> None:
            super().__init__(dry_run=True)
            self.calls: list[list[str]] = []

        def run_json(self, args, **kw):
            self.calls.append(list(args))
            if args[:3] == ["compute", "instance", "list"]:
                return {
                    "data": [
                        {"id": "ocid1.instance.a1", "shape": "VM.Standard.A1.Flex", "lifecycle-state": "RUNNING", "shape-config": {"ocpus": 2, "memory-in-gbs": 12}},
                        {"id": "ocid1.instance.old", "shape": "VM.Standard.E5.Flex", "lifecycle-state": "TERMINATED", "shape-config": {"ocpus": 13, "memory-in-gbs": 104}},
                    ]
                }
            if args[:3] == ["bv", "volume", "list"]:
                return {"data": []}
            if args[:3] == ["compute", "boot-volume-attachment", "list"]:
                ad = args[args.index("--availability-domain") + 1]
                if ad == "JkfB:PHX-AD-1":
                    return {"data": [{"instance-id": "ocid1.instance.a1", "boot-volume-id": "ocid1.boot.a1", "lifecycle-state": "ATTACHED"}]}
                return {"data": []}
            if args[:3] == ["bv", "boot-volume", "list"]:
                ad = args[args.index("--availability-domain") + 1]
                if ad == "JkfB:PHX-AD-1":
                    return {"data": [{"id": "ocid1.boot.a1", "size-in-gbs": 150, "vpus-per-gb": 20, "lifecycle-state": "AVAILABLE"}]}
                return {"data": []}
            if args[:3] in (["bv", "backup", "list"], ["bv", "boot-volume-backup", "list"], ["network", "public-ip", "list"]):
                return {"data": []}
            if args[:3] == ["os", "bucket", "get"]:
                return {"data": {"approximate-size": 1_234_567}}
            return {"data": {}}

    inv_runner = _InvRunner()
    inv = collect_live_tenancy_inventory(
        inv_runner,
        compartment_ocid="ocid1.compartment.oc1..study",
        object_storage_namespace="axns",
        object_storage_bucket="vardictrust-p0",
    )
    comp_rep = probe_always_free_compliance(inv)
    assert comp_rep.compliant is False  # 20 VPU on A1 boot volume exceeds 10 VPU Always-Free!
    assert comp_rep.paid_vm_count == 0  # TERMINATED E5 ignored
    assert comp_rep.boot_volumes_gb == 150.0
    assert comp_rep.max_volume_vpus == 20
    assert comp_rep.object_storage_bytes == 1_234_567

    # dry_run=True teardown issues ZERO destructive calls
    inv_runner.calls.clear()
    dry_td = run_day27_paid_teardown(
        inv_runner,
        compartment_ocid="ocid1.compartment.oc1..study",
        dry_run=True,
    )
    assert dry_td.dry_run is True
    assert not any(op in c[:4] for c in inv_runner.calls for op in ("delete", "terminate", "update"))

    # Live teardown downgrades kept A1 boot volume from 20 -> 10 VPU without deleting it
    inv_runner.calls.clear()
    live_td = run_day27_paid_teardown(
        inv_runner,
        compartment_ocid="ocid1.compartment.oc1..study",
        dry_run=False,
    )
    assert live_td.ok is True
    assert live_td.deleted_boot_volume_ocids == ()
    assert any(c[:3] == ["bv", "boot-volume", "update"] and "10" in c and "--force" in c for c in inv_runner.calls)

    # detect_live_a1_always_free_cap falls back to conservative (2, 12) when usage-api returns None (dry_run)
    assert detect_live_a1_always_free_cap(
        OciCliRunner(dry_run=True),
        "ocid1.tenancy.oc1..test",
        start_date_utc="2026-12-17",
        end_date_utc="2026-12-19",
    ) == (2, 12)

    # Incremental rerun planner budget & tag guards
    with pytest.raises(ValueError, match="differ"):
        build_incremental_rerun_plan("v1.3.x-baseline", baseline_tag="v1.3.x-baseline", cache_dir=oci_tmp_dir, introspect=False)

    high_spend_ledger = OciSpendLedger(oci_tmp_dir / "high_spend.jsonl")
    high_spend_ledger.anchor_oci_usage_spend(216.0)
    blocked_plan = build_incremental_rerun_plan(
        "v2.0.0-rc1",
        cache_dir=oci_tmp_dir,
        spend_ledger=high_spend_ledger,
        introspect=False,
    )
    assert blocked_plan.within_budget is True
    assert blocked_plan.budget_ok is False

    local_plan = build_incremental_rerun_plan(
        "v2.1.0",
        execution_backend="local_host",
        cache_dir=oci_tmp_dir,
        spend_ledger=high_spend_ledger,
        introspect=False,
    )
    assert local_plan.projected_usd == 0.0
    assert local_plan.budget_ok is True
    assert local_plan.drive_archive == "restore-only"


def test_teardown_halt_flag_supervisor_lock_detach_409_recovery_dual_comp_and_8x16c_rerun(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Real-data provenance: live PAYG infra_manifest.json (paul62285 / us-phoenix-1) and E5.Flex 16c/128GB SKU rates.
    import fcntl
    import json
    import os
    from lib.oci_control_plane import compute_block_volume_cost_usd, compute_vm_hourly_usd

    sleep_calls: list[float] = []
    monkeypatch.setattr("lib.oci_lifecycle_guard.time.sleep", lambda s: sleep_calls.append(float(s)))

    comp_id = "ocid1.compartment.oc1..studycomp"
    ten_id = "ocid1.tenancy.oc1..roottenancy"
    (oci_tmp_dir / "xdg_config" / "oci").mkdir(parents=True, exist_ok=True)
    (oci_tmp_dir / "xdg_config" / "oci" / "infra_manifest.json").write_text(
        json.dumps({"tenancy_ocid": ten_id, "compartment_ocid": comp_id}),
        encoding="utf-8",
    )

    events: list[str] = []
    supervisor_stopped = False

    def _stop_sup() -> None:
        nonlocal supervisor_stopped
        supervisor_stopped = True
        events.append("stop_supervisor")

    vol1_attempts = 0
    vol1_deleted = False
    vm_terminated = False
    detached_atts: list[str] = []
    deleted_ips: list[str] = []
    cleaned_buckets: list[str] = []
    lock_held_during_terminate: list[bool] = []

    class _HardenedTeardownRunner(OciCliRunner):
        def run_json(self, args, **kw):
            nonlocal vol1_attempts, vol1_deleted, vm_terminated
            cid = args[args.index("--compartment-id") + 1] if "--compartment-id" in args else ""
            if args[:3] == ["compute", "instance", "list"]:
                if cid == comp_id and not vm_terminated:
                    return {
                        "data": [
                            {
                                "id": "ocid1.instance.spot_paid",
                                "shape": "VM.Standard.E5.Flex",
                                "availability-domain": "JkfB:PHX-AD-1",
                                "lifecycle-state": "RUNNING",
                                "shape-config": {"ocpus": 16, "memory-in-gbs": 128},
                            }
                        ]
                    }
                return {"data": []}
            if args[:3] == ["compute", "instance", "terminate"]:
                assert "--wait-for-state" in args and "SUCCEEDED" in args
                assert "--preserve-boot-volume" in args and "false" in args and "--force" in args
                sup_lock = oci_tmp_dir / "logs" / "oci_phase1_supervisor.lock"
                assert sup_lock.is_file()
                pfd = os.open(str(sup_lock), os.O_RDWR)
                try:
                    try:
                        fcntl.flock(pfd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                        fcntl.flock(pfd, fcntl.LOCK_UN)
                        lock_held_during_terminate.append(False)
                    except BlockingIOError:
                        lock_held_during_terminate.append(True)
                finally:
                    os.close(pfd)
                vm_terminated = True
                events.append("terminate_vm")
                return {"data": {}}
            if args[:3] == ["compute", "volume-attachment", "list"]:
                if cid == comp_id and not detached_atts:
                    return {
                        "data": [
                            {
                                "id": "ocid1.volumeattachment.att1",
                                "instance-id": "ocid1.instance.spot_paid",
                                "volume-id": "ocid1.vol.flaky409",
                                "lifecycle-state": "ATTACHED",
                            }
                        ]
                    }
                return {"data": []}
            if args[:3] == ["compute", "volume-attachment", "detach"]:
                assert "--wait-for-state" in args and "SUCCEEDED" in args
                att_id = args[args.index("--volume-attachment-id") + 1]
                detached_atts.append(att_id)
                events.append(f"detach:{att_id}")
                return {"data": {}}
            if args[:3] == ["bv", "volume", "list"]:
                if cid == comp_id and not vol1_deleted:
                    return {
                        "data": [
                            {
                                "id": "ocid1.vol.flaky409",
                                "lifecycle-state": "AVAILABLE",
                                "size-in-gbs": 650,
                                "vpus-per-gb": 20,
                            }
                        ]
                    }
                return {"data": []}
            if args[:3] == ["bv", "volume", "delete"]:
                vid = args[args.index("--volume-id") + 1]
                events.append(f"delete_vol_attempt:{vid}")
                if vid == "ocid1.vol.flaky409":
                    vol1_attempts += 1
                    if vol1_attempts == 1:
                        raise RuntimeError("OCI CLI failed (rc=1): status=409 Conflict volume still detaching")
                    vol1_deleted = True
                return {"data": {}}
            if args[:3] == ["network", "public-ip", "list"] and cid == ten_id and not deleted_ips:
                return {
                    "data": [
                        {
                            "id": "ocid1.pubip.root_tenancy_stray",
                            "lifetime": "RESERVED",
                            "lifecycle-state": "AVAILABLE",
                            "assigned-entity-id": None,
                        }
                    ]
                }
            if args[:3] == ["network", "public-ip", "delete"]:
                ip_id = args[args.index("--public-ip-id") + 1]
                deleted_ips.append(ip_id)
                events.append(f"delete_ip:{ip_id}")
                return {"data": {}}
            if args[:3] == ["os", "ns", "get"]:
                return {"data": "axwlaaa2nx28"}
            if args[:3] == ["os", "bucket", "list"] and cid == comp_id and not cleaned_buckets:
                return {"data": [{"name": "vt-over-cap-bucket", "approximate-size": 9_500_000_000}]}
            if args[:3] in (["os", "object", "bulk-delete"], ["os", "bucket", "delete"]):
                bname = args[args.index("--bucket-name") + 1]
                cleaned_buckets.append(bname)
                events.append(f"clean_bucket:{bname}")
                return {"data": {}}
            return {"data": []}

    rep = run_day27_paid_teardown(
        _HardenedTeardownRunner(dry_run=False),
        compartment_ocid=comp_id,
        availability_domains=PHOENIX_ADS,
        mode="always-free-sentinel",
        force_delete_undrained=True,
        dry_run=False,
        cache_dir=oci_tmp_dir,
        stop_supervisor_fn=_stop_sup,
        scan_tenancy_root=True,
    )
    assert supervisor_stopped is True
    assert (oci_tmp_dir / "logs" / "oci_emergency_halt.flag").is_file()
    assert lock_held_during_terminate == [True]
    # Ordering: stop_supervisor -> terminate_vm -> detach -> delete_vol_attempt (409) -> root IP & bucket NOT aborted -> 30s rescan -> retry delete_vol succeeds!
    assert events.index("stop_supervisor") < events.index("terminate_vm")
    assert events.index("terminate_vm") < events.index("detach:ocid1.volumeattachment.att1")
    assert events.index("detach:ocid1.volumeattachment.att1") < events.index("delete_vol_attempt:ocid1.vol.flaky409")
    assert "ocid1.pubip.root_tenancy_stray" in deleted_ips
    assert "vt-over-cap-bucket" in cleaned_buckets
    assert any(abs(s - 30.0) < 1e-6 for s in sleep_calls)
    assert vol1_attempts == 2
    assert vol1_deleted is True
    assert "ocid1.vol.flaky409" in rep.deleted_volume_ocids
    assert rep.ok is True

    # Verify build_incremental_rerun_plan prices 8x 16c/128GB Preemptible Spot workers (<= $40.00/RC)
    plan_8x16 = build_incremental_rerun_plan("v2.0.0-rc1", cache_dir=oci_tmp_dir, introspect=False)
    vm_16c_128g_hr = compute_vm_hourly_usd(
        "VM.Standard.E5.Flex", 16, 128, preemptible=True, boot_volume_gb=50.0, bill_boot_volume=True
    )
    expected_8x16 = round((8 * 7.0 * vm_16c_128g_hr) + compute_block_volume_cost_usd(8 * 500.0, 20, 7.0), 2)
    assert plan_8x16.projected_usd == pytest.approx(expected_8x16, abs=0.05)
    assert plan_8x16.projected_usd <= 40.00


def test_teardown_stage1_downgrades_undrained_volumes_to_0vpu_handles_malformed_vpu_and_dry_run(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr("lib.oci_lifecycle_guard.time.sleep", lambda _s: None)

    comp_id = "ocid1.compartment.oc1..stage1_guard"
    vpu_updates: list[tuple[str, str]] = []
    detached_atts: list[str] = []
    deleted_vols: list[str] = []
    terminated_vms: list[str] = []

    class _Stage1GuardRunner(OciCliRunner):
        def run_json(self, args, **kw):
            if args[:3] == ["compute", "instance", "list"]:
                if terminated_vms:
                    return {
                        "data": [
                            {
                                "id": "ocid1.instance.drain_a1",
                                "shape": "VM.Standard.A1.Flex",
                                "lifecycle-state": "RUNNING",
                                "shape-config": {"ocpus": 2, "memory-in-gbs": 12},
                            }
                        ]
                    }
                return {
                    "data": [
                        {
                            "id": "ocid1.instance.drain_a1",
                            "shape": "VM.Standard.A1.Flex",
                            "lifecycle-state": "RUNNING",
                            "shape-config": {"ocpus": 2, "memory-in-gbs": 12},
                        },
                        {
                            "id": "ocid1.instance.paid_e5",
                            "shape": "VM.Standard.E5.Flex",
                            "lifecycle-state": "RUNNING",
                            "shape-config": {"ocpus": 16, "memory-in-gbs": 128},
                        },
                    ]
                }
            if args[:3] == ["compute", "instance", "terminate"]:
                terminated_vms.append(args[args.index("--instance-id") + 1])
                return {"data": {}}
            if args[:3] == ["compute", "volume-attachment", "list"]:
                return {
                    "data": [
                        {
                            "id": "ocid1.volatt.on_a1",
                            "instance-id": "ocid1.instance.drain_a1",
                            "volume-id": "ocid1.vol.undrained_20vpu",
                            "lifecycle-state": "ATTACHED",
                        },
                        {
                            "id": "ocid1.volatt.on_paid",
                            "instance-id": "ocid1.instance.paid_e5",
                            "volume-id": "ocid1.vol.undrained_fail_vpu",
                            "lifecycle-state": "ATTACHED",
                        },
                    ]
                }
            if args[:3] == ["compute", "volume-attachment", "detach"]:
                detached_atts.append(args[args.index("--volume-attachment-id") + 1])
                return {"data": {}}
            if args[:3] == ["bv", "volume", "list"]:
                return {
                    "data": [
                        {"id": "ocid1.vol.undrained_20vpu", "lifecycle-state": "AVAILABLE", "vpus-per-gb": 20},
                        {"id": "ocid1.vol.undrained_str10", "lifecycle-state": "AVAILABLE", "vpus-per-gb": "10"},
                        {"id": "ocid1.vol.undrained_fail_vpu", "lifecycle-state": "AVAILABLE", "vpus-per-gb": 20},
                        {"id": "ocid1.vol.undrained_0vpu", "lifecycle-state": "AVAILABLE", "vpus-per-gb": 0},
                        {"id": "ocid1.vol.undrained_none", "lifecycle-state": "AVAILABLE", "vpus-per-gb": None},
                        {"id": "ocid1.vol.undrained_bad", "lifecycle-state": "AVAILABLE", "vpus-per-gb": "malformed"},
                        {"id": "ocid1.vol.undrained_bool", "lifecycle-state": "AVAILABLE", "vpus-per-gb": True},
                        {"id": "ocid1.vol.undrained_nan", "lifecycle-state": "AVAILABLE", "vpus-per-gb": float("nan")},
                        {"id": "ocid1.vol.undrained_inf", "lifecycle-state": "AVAILABLE", "vpus-per-gb": float("inf")},
                        {"id": "ocid1.vol.drained_ok", "lifecycle-state": "AVAILABLE", "vpus-per-gb": 20},
                    ]
                }
            if args[:3] == ["bv", "volume", "update"]:
                vid = args[args.index("--volume-id") + 1]
                vpu = args[args.index("--vpus-per-gb") + 1]
                vpu_updates.append((vid, vpu))
                if vid == "ocid1.vol.undrained_fail_vpu":
                    raise RuntimeError("transient 409 volume update conflict")
                return {"data": {}}
            if args[:3] == ["bv", "volume", "delete"]:
                deleted_vols.append(args[args.index("--volume-id") + 1])
                return {"data": {}}
            return {"data": []}

    runner = _Stage1GuardRunner(dry_run=False)

    # 1) dry_run=True emits zero mutating calls
    dry_rep = run_day27_paid_teardown(
        runner,
        compartment_ocid=comp_id,
        mode="always-free-sentinel",
        verified_drained_volume_ocids=("ocid1.vol.drained_ok",),
        force_delete_undrained=False,
        dry_run=True,
        cache_dir=oci_tmp_dir,
        scan_tenancy_root=False,
    )
    assert dry_rep.dry_run is True
    assert vpu_updates == []
    assert detached_atts == []
    assert terminated_vms == []

    # 2) Live Stage-1 teardown (force_delete_undrained=False):
    live_rep = run_day27_paid_teardown(
        runner,
        compartment_ocid=comp_id,
        mode="always-free-sentinel",
        verified_drained_volume_ocids=("ocid1.vol.drained_ok",),
        force_delete_undrained=False,
        dry_run=False,
        cache_dir=oci_tmp_dir,
        stop_supervisor_fn=lambda: None,
        scan_tenancy_root=False,
        rescan_delay_sec=0.0,
    )
    assert live_rep.kept_a1_vm_ocids == ("ocid1.instance.drain_a1",)
    assert live_rep.terminated_vm_ocids == ("ocid1.instance.paid_e5",)
    assert "ocid1.volatt.on_a1" not in detached_atts
    assert "ocid1.volatt.on_paid" in detached_atts
    assert live_rep.deleted_volume_ocids == ("ocid1.vol.drained_ok",)
    assert "ocid1.vol.undrained_20vpu" in live_rep.refused_undrained_volume_ocids
    # Only real >0 VPU undrained volumes are updated to 0 VPU, and only once (not repeated on rescan!)
    assert vpu_updates == [
        ("ocid1.vol.undrained_20vpu", "0"),
        ("ocid1.vol.undrained_str10", "0"),
        ("ocid1.vol.undrained_fail_vpu", "0"),
    ]
    assert any("volume_vpu_update_error(ocid1.vol.undrained_fail_vpu)" in w for w in live_rep.warnings)


