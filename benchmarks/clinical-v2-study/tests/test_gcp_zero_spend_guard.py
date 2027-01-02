import sys
from datetime import datetime, timezone
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts" / "gcp"))
import gcp_zero_spend_guard as g


def _spot_vm(name="w1", zone="us-west1-b", max_dur="43200s", prov="SPOT", status="RUNNING"):
    sched = {"provisioningModel": prov}
    if max_dur is not None:
        sched["maxRunDuration"] = {"seconds": max_dur.rstrip("s")}
    return {
        "name": name,
        "zone": f"https://www.googleapis.com/compute/v1/projects/{g.PROJECT_ID}/zones/{zone}",
        "machineType": "https://www.googleapis.com/compute/v1/projects/x/zones/y/machineTypes/c2d-standard-32",
        "status": status,
        "scheduling": sched,
        "creationTimestamp": "2026-12-28T15:00:00+00:00",
    }


def _disk(name="d1", zone="us-west1-b", attached=False):
    return {
        "name": name,
        "zone": f"https://www.googleapis.com/compute/v1/projects/{g.PROJECT_ID}/zones/{zone}",
        "type": "https://www.googleapis.com/compute/v1/projects/x/zones/y/diskTypes/pd-standard",
        "sizeGb": "200",
        "users": ["projects/x/instances/w1"] if attached else [],
    }


NOW = datetime(2026, 12, 28, 16, 0, 0, tzinfo=timezone.utc).timestamp()


def test_healthy_zero_spend():
    status, _ = g.evaluate_and_enforce(
        now_epoch=NOW,
        instances=[],
        disks=[],
        billing_enabled=True,
        bq_info={"bq_table_ready": False, "bq_gross_usd": 0.0, "bq_credits_usd": 0.0},
        pubsub_cost_usd=0.0,
        ledger={"last_tick_epoch": NOW - 300, "local_ledger_usd": 0.0, "seen_vms": {}},
        dry_run=True,
    )
    assert status["spawn_allowed"] is True
    assert status["guarded_spend_usd"] == 0.0
    assert status["terminated_vms"] == []
    assert status["deleted_disks"] == []
    assert status["billing_unlinked"] is False


def test_spawn_freeze_at_250():
    status, _ = g.evaluate_and_enforce(
        now_epoch=NOW,
        instances=[_spot_vm()],
        disks=[],
        billing_enabled=True,
        bq_info={"bq_table_ready": True, "bq_gross_usd": 250.0, "bq_credits_usd": -250.0},
        pubsub_cost_usd=0.0,
        ledger={"last_tick_epoch": NOW, "local_ledger_usd": 0.0, "seen_vms": {"us-west1-b/w1": True}},
        dry_run=True,
    )
    assert status["spawn_allowed"] is False
    assert status["terminated_vms"] == []
    assert status["billing_unlinked"] is False


def test_stage1_vm_kill_at_265(tmp_path):
    halt = tmp_path / "halt.flag"
    with patch.object(g, "HALT_FLAG_PATH", halt), patch.object(g, "delete_vm", return_value=True) as dvm:
        status, _ = g.evaluate_and_enforce(
            now_epoch=NOW,
            instances=[_spot_vm()],
            disks=[_disk(attached=False)],
            billing_enabled=True,
            bq_info={"bq_table_ready": True, "bq_gross_usd": 265.0, "bq_credits_usd": -265.0},
            pubsub_cost_usd=0.0,
            ledger={"last_tick_epoch": NOW, "local_ledger_usd": 0.0, "seen_vms": {"us-west1-b/w1": True}},
            dry_run=False,
        )
    assert dvm.call_count == 1
    assert halt.exists()
    assert status["terminated_vms"] == ["us-west1-b/w1"]
    assert status["deleted_disks"] == []
    assert status["billing_unlinked"] is False


def test_stage2_disk_purge_at_275(tmp_path):
    halt = tmp_path / "halt.flag"
    with (
        patch.object(g, "HALT_FLAG_PATH", halt),
        patch.object(g, "delete_vm", return_value=True),
        patch.object(g, "delete_disk", return_value=True) as dd,
    ):
        status, _ = g.evaluate_and_enforce(
            now_epoch=NOW,
            instances=[],
            disks=[_disk("free-d", attached=False), _disk("busy-d", attached=True)],
            billing_enabled=True,
            bq_info={"bq_table_ready": True, "bq_gross_usd": 0.0, "bq_credits_usd": 0.0},
            pubsub_cost_usd=275.0,
            ledger={"last_tick_epoch": NOW, "local_ledger_usd": 0.0, "seen_vms": {}},
            dry_run=False,
        )
    assert dd.call_count == 1
    assert status["deleted_disks"] == ["us-west1-b/free-d"]
    assert status["billing_unlinked"] is False


def test_stage3_billing_unlink_at_280(tmp_path):
    halt = tmp_path / "halt.flag"
    with (
        patch.object(g, "HALT_FLAG_PATH", halt),
        patch.object(g, "delete_vm", return_value=True),
        patch.object(g, "delete_disk", return_value=True),
        patch.object(g, "unlink_billing", return_value=True) as ub,
    ):
        status, _ = g.evaluate_and_enforce(
            now_epoch=NOW,
            instances=[_spot_vm()],
            disks=[_disk("free-d", attached=False)],
            billing_enabled=True,
            bq_info={"bq_table_ready": True, "bq_gross_usd": 100.0, "bq_credits_usd": -100.0},
            pubsub_cost_usd=120.0,
            ledger={"last_tick_epoch": NOW, "local_ledger_usd": 280.0, "seen_vms": {"us-west1-b/w1": True}},
            dry_run=False,
        )
    assert ub.call_count == 1
    assert status["billing_unlinked"] is True
    assert status["billing_enabled"] is False
    assert status["terminated_vms"] == ["us-west1-b/w1"]
    assert status["deleted_disks"] == ["us-west1-b/free-d"]


def test_credit_expiry_hard_stop_triggers_stage3(tmp_path):
    halt = tmp_path / "halt.flag"
    after_stop = datetime(2027, 3, 27, 0, 5, 0, tzinfo=timezone.utc).timestamp()
    with (
        patch.object(g, "HALT_FLAG_PATH", halt),
        patch.object(g, "delete_vm", return_value=True),
        patch.object(g, "delete_disk", return_value=True),
        patch.object(g, "unlink_billing", return_value=True) as ub,
    ):
        status, _ = g.evaluate_and_enforce(
            now_epoch=after_stop,
            instances=[_spot_vm()],
            disks=[],
            billing_enabled=True,
            bq_info={"bq_table_ready": True, "bq_gross_usd": 1.0, "bq_credits_usd": -1.0},
            pubsub_cost_usd=0.0,
            ledger={"last_tick_epoch": after_stop, "local_ledger_usd": 1.0, "seen_vms": {"us-west1-b/w1": True}},
            dry_run=False,
        )
    assert ub.call_count == 1
    assert "credit_expiry_hard_stop_2027_03_27" in status["trigger_reasons"]
    assert status["billing_unlinked"] is True


def test_rogue_non_spot_and_missing_ttl_killed_at_zero_spend():
    status, _ = g.evaluate_and_enforce(
        now_epoch=NOW,
        instances=[
            _spot_vm("bad-std", prov="STANDARD", max_dur="3600s"),
            _spot_vm("bad-nottl", prov="SPOT", max_dur=None),
            _spot_vm("good-spot", prov="SPOT", max_dur="43200s"),
        ],
        disks=[],
        billing_enabled=True,
        bq_info={"bq_table_ready": False, "bq_gross_usd": 0.0, "bq_credits_usd": 0.0},
        pubsub_cost_usd=0.0,
        ledger={"last_tick_epoch": NOW, "local_ledger_usd": 0.0, "seen_vms": {"us-west1-b/bad-std": True, "us-west1-b/bad-nottl": True, "us-west1-b/good-spot": True}},
        dry_run=True,
    )
    assert sorted(status["terminated_rogue_vms"]) == ["us-west1-b/bad-nottl", "us-west1-b/bad-std"]
    assert status["terminated_vms"] == []


def test_guarded_spend_uses_max_of_three_sources():
    s1, _ = g.evaluate_and_enforce(
        now_epoch=NOW, instances=[], disks=[], billing_enabled=True,
        bq_info={"bq_table_ready": True, "bq_gross_usd": 42.5, "bq_credits_usd": -42.5},
        pubsub_cost_usd=10.0,
        ledger={"last_tick_epoch": NOW, "local_ledger_usd": 20.0, "seen_vms": {}},
        dry_run=True,
    )
    assert s1["guarded_spend_usd"] == 42.5
    s2, _ = g.evaluate_and_enforce(
        now_epoch=NOW, instances=[], disks=[], billing_enabled=True,
        bq_info={"bq_table_ready": True, "bq_gross_usd": 10.0, "bq_credits_usd": -10.0},
        pubsub_cost_usd=88.0,
        ledger={"last_tick_epoch": NOW, "local_ledger_usd": 20.0, "seen_vms": {}},
        dry_run=True,
    )
    assert s2["guarded_spend_usd"] == 88.0
    s3, _ = g.evaluate_and_enforce(
        now_epoch=NOW, instances=[], disks=[], billing_enabled=True,
        bq_info={"bq_table_ready": True, "bq_gross_usd": 10.0, "bq_credits_usd": -10.0},
        pubsub_cost_usd=20.0,
        ledger={"last_tick_epoch": NOW, "local_ledger_usd": 123.4, "seen_vms": {}},
        dry_run=True,
    )
    assert s3["guarded_spend_usd"] == 123.4
