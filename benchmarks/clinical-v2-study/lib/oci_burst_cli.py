#!/usr/bin/env python3
"""
Pure-lib OCI credit maximization & clinical-v2-study burst CLI.

Located strictly under `benchmarks/clinical-v2-study/lib/` (NEVER under `scripts/`)
to preserve `harness/tests/test_stdlib_purity.py`.

Exposes:
  - `build_parser() -> argparse.ArgumentParser`
  - `main(argv: Sequence[str] | None = None) -> int`

Supports 12 subcommands:
  status, plan, bootstrap-a1, bootstrap-p0, run-phase1, run-global-plane2a,
  drain-loop, cross-arch-verify, run-rerun, audit-always-free, teardown-paid,
  smoke-live.

Emits structured JSON receipts to stdout with secret redaction, enforces
`--confirm-oci-budget-usd <= 240.00` (rc=2 on violation), and defaults to
`--mode always-free-sentinel` and `gcp_burst="off"`.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, is_dataclass, replace
from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import time
from typing import Any, Mapping, Sequence

from lib._conveyor import DEFAULT_CACHE_DIR, validate_media_backups_path
from lib.caller_arms import resolve_run_layout, validate_engine_tag
from lib.drive_archive import DEFAULT_RCLONE_REMOTE, resolve_rclone_config_path
from lib.modal_plane0_burst import redact_secret_text
from lib.resource_governor import CheckpointLedger

STUDY_DIR = Path(__file__).resolve().parent.parent
DEFAULT_MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"
DEFAULT_OCI_BUDGET_CAP_USD = 240.00
DEFAULT_BASELINE_TAG = "v1.3.x-baseline"
DEFAULT_TEARDOWN_MODE = "always-free-sentinel"

VALID_DRIVE_ARCHIVE_MODES: tuple[str, ...] = ("auto", "on", "off", "restore-only")
VALID_TEARDOWN_MODES: tuple[str, ...] = ("always-free-sentinel", "zero-footprint")
ALL_SUBCOMMANDS: tuple[str, ...] = (
    "status",
    "plan",
    "bootstrap-a1",
    "bootstrap-p0",
    "run-phase1",
    "run-global-plane2a",
    "drain-loop",
    "cross-arch-verify",
    "run-rerun",
    "audit-always-free",
    "teardown-paid",
    "smoke-live",
)

_BUDGET_RE = re.compile(r"^[0-9]+(?:\.[0-9]{1,2})?$")
_ARM_TOKEN_RE = re.compile(
    r"^(Arm_A|Arm_B1|Arm_B1_gateG|Arm_B2|Arm_B2_cal|Arm_SoC|Arm_SoC_[A-Za-z0-9_-]+"
    r"|SubArms|SubArm_[A-Za-z0-9_-]+|UC|UC-([1-9]|1[0-4])_[A-Za-z0-9_-]+)$"
)
_RCLONE_REMOTE_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$")
_SAFE_ABS_PATH_RE = re.compile(r"^/[A-Za-z0-9._/+:@=-]+$")
_RC2_OR_LATER_TAG_RE = re.compile(r"(?:^|[._-])rc([2-9]|[1-9][0-9]+)(?:$|[._-])", re.IGNORECASE)
_DEFAULT_RC2_HEADROOM_GATE_USD = 185.0
_EXTRA_SECRET_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"ya29\.[A-Za-z0-9._-]+"),
    re.compile(r"1//[A-Za-z0-9._-]+"),
    re.compile(r"GOCSPX-[A-Za-z0-9._-]+"),
    re.compile(r"-----BEGIN [A-Z0-9 ]*PRIVATE KEY-----[\s\S]*?-----END [A-Z0-9 ]*PRIVATE KEY-----"),
    re.compile(r"(?i)(access_token|refresh_token|client_secret|bearer)\s*[:=]\s*[\"']?[^\s\"',}]+[\"']?"),
)
_SENSITIVE_KEY_TOKENS: tuple[str, ...] = (
    "access_token",
    "refresh_token",
    "client_secret",
    "oauth_token",
    "api_key",
    "private_key_pem",
    "rclone_conf_b64",
    "secret",
    "password",
)


def _redact_string(text: str) -> str:
    redacted = redact_secret_text(text)
    for pat in _EXTRA_SECRET_PATTERNS:
        redacted = pat.sub("<REDACTED>", redacted)
    return redacted


def _to_jsonable(obj: Any) -> Any:
    if is_dataclass(obj) and not isinstance(obj, type):
        return _to_jsonable(asdict(obj))
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, Mapping):
        out: dict[str, Any] = {}
        for k, v in obj.items():
            key_s = str(k)
            key_low = key_s.lower()
            if any(tok in key_low for tok in _SENSITIVE_KEY_TOKENS) and not key_low.endswith("_path"):
                out[key_s] = "<REDACTED>"
            else:
                out[key_s] = _to_jsonable(v)
        return out
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(item) for item in obj]
    if isinstance(obj, (set, frozenset)):
        return sorted(_to_jsonable(item) for item in obj)
    if isinstance(obj, bytes):
        return _redact_string(obj.decode("utf-8", errors="replace"))
    if isinstance(obj, str):
        return _redact_string(obj)
    return obj


def redact_payload(payload: Mapping[str, Any]) -> dict[str, Any]:
    """Return a JSON-serializable, secret-redacted copy of *payload*."""
    result = _to_jsonable(dict(payload))
    assert isinstance(result, dict)
    return result


def _emit_json(payload: Mapping[str, Any]) -> None:
    clean = redact_payload(payload)
    serialized = json.dumps(clean, indent=2, sort_keys=True, default=str)
    print(_redact_string(serialized))


def _emit_error(message: str) -> None:
    print(f"ERROR: {_redact_string(message)}", file=sys.stderr)


def parse_and_validate_budget_usd(raw: str, *, max_budget_usd: float = DEFAULT_OCI_BUDGET_CAP_USD) -> float:
    """Validate `--confirm-oci-budget-usd` against strict regex and (0, max_budget_usd]."""
    val = str(raw).strip()
    if not _BUDGET_RE.match(val):
        raise ValueError(
            f"Invalid --confirm-oci-budget-usd '{raw}'; must match ^[0-9]+(\\.[0-9]{{1,2}})?$ and be <= {max_budget_usd:.2f}"
        )
    whole_s, _, frac_s = val.partition(".")
    if len(whole_s) > 6:
        raise ValueError(f"Invalid --confirm-oci-budget-usd '{raw}'; exceeds {max_budget_usd:.2f} USD ceiling")
    frac_padded = (frac_s + "00")[:2]
    cents = int(whole_s) * 100 + int(frac_padded)
    max_cents = int(round(max_budget_usd * 100))
    if cents <= 0 or cents > max_cents:
        raise ValueError(
            f"Invalid --confirm-oci-budget-usd '{raw}'; budget must be > 0 and <= {max_budget_usd:.2f} USD"
        )
    return cents / 100.0


def parse_arms_csv(raw: str | None) -> tuple[str, ...] | None:
    """Validate comma-separated arm tokens against the study allowlist."""
    if raw is None or not str(raw).strip():
        return None
    text = str(raw).strip()
    if text.startswith(",") or text.endswith(",") or ",," in text:
        raise ValueError(f"Invalid --arms list '{raw}'")
    tokens = [tok.strip() for tok in text.split(",")]
    if not tokens:
        raise ValueError("Empty --arms list")
    for tok in tokens:
        if not _ARM_TOKEN_RE.match(tok):
            raise ValueError(f"Invalid arm token '{tok}' in --arms '{raw}'")
    return tuple(tokens)


def validate_rclone_remote_name(raw: str) -> str:
    if not _RCLONE_REMOTE_RE.match(raw):
        raise ValueError(f"Invalid --rclone-remote '{raw}'; expected ^[A-Za-z0-9][A-Za-z0-9_-]{{0,63}}$")
    return raw


def validate_vardictrust_bin_path(raw: str | None) -> Path | None:
    if raw is None or not str(raw).strip():
        return None
    val = str(raw).strip()
    if not _SAFE_ABS_PATH_RE.match(val) or "/../" in f"/{val}/" or val.endswith("/.."):
        raise ValueError(f"Invalid --vardictrust-bin '{raw}'; expected safe absolute path without '..'")
    return Path(val)


def _add_common_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--manifest",
        default=str(DEFAULT_MANIFEST_PATH),
        help="Path to plane0_pods_manifest.json",
    )
    parser.add_argument(
        "--cache-dir",
        default=str(DEFAULT_CACHE_DIR),
        help="Study cache directory strictly under /mnt/media_backups/",
    )
    parser.add_argument(
        "--vardictrust-bin",
        default=None,
        help="Explicit absolute path to candidate vardictrust binary",
    )
    parser.add_argument(
        "--engine-tag",
        default=None,
        help="Versioned engine tag (e.g. v1.3.x-baseline, v2.0.0-rc1)",
    )
    parser.add_argument(
        "--arms",
        default=None,
        help="Comma-separated arm allowlist (e.g. Arm_B1,Arm_B1_gateG,Arm_B2,Arm_B2_cal)",
    )
    parser.add_argument(
        "--baseline-tag",
        default=DEFAULT_BASELINE_TAG,
        help="Frozen baseline run tag for Arm_A/Arm_SoC seeding (default: v1.3.x-baseline)",
    )
    parser.add_argument(
        "--baseline-results-dir",
        default=None,
        help="Frozen baseline results directory under /mnt/media_backups/",
    )
    parser.add_argument(
        "--drive-archive",
        choices=VALID_DRIVE_ARCHIVE_MODES,
        default="auto",
        help="Google Drive archive policy (auto|on|off|restore-only)",
    )
    parser.add_argument(
        "--rclone-remote",
        default=DEFAULT_RCLONE_REMOTE,
        help=f"rclone remote name (default: {DEFAULT_RCLONE_REMOTE})",
    )
    parser.add_argument(
        "--confirm-oci-budget-usd",
        default=None,
        help="Explicit OCI budget ceiling <= 240.00 USD (required for paid burst runs)",
    )
    parser.add_argument(
        "--mode",
        choices=VALID_TEARDOWN_MODES,
        default=DEFAULT_TEARDOWN_MODE,
        help="Post-trial / teardown operating mode (default: always-free-sentinel)",
    )
    parser.add_argument(
        "--max-parallel-spot-workers",
        type=int,
        default=16,
        help="Maximum concurrent Preemptible/Spot compute workers (default: 16; 1..32)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        default=False,
        help="Plan and emit JSON receipt without provisioning or mutating OCI resources",
    )


def build_parser() -> argparse.ArgumentParser:
    """Build the OCI burst CLI argument parser covering all 12 subcommands."""
    common = argparse.ArgumentParser(add_help=False)
    _add_common_args(common)

    parser = argparse.ArgumentParser(
        prog="python -m lib.oci_burst_cli",
        description="OCI credit maximization and clinical-v2-study burst orchestrator CLI",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    descriptions: dict[str, str] = {
        "status": "Read-only OCI tenancy, spend ledger, and active resource status.",
        "plan": "Side-effect-free Phase-1 retention-affinity wave and P0 bootstrap plan.",
        "bootstrap-a1": "Render zero-secret Always-Free A1.Flex cloud-init and home 40m OAuth timer.",
        "bootstrap-p0": "Plan/bootstrap Day 0-1 P0 references, 350 truths, and scratch/g4 fixtures.",
        "run-phase1": "Run/plan Phase-1 retention-affinity chains under <= $240.00 trial budget.",
        "run-global-plane2a": "Run/plan single global post-Plane-1 Plane 2A 18-claim shard pass.",
        "drain-loop": "Run coordinated Always-Free A1.Flex Drive drain cycle (<= 620 GiB/24h).",
        "cross-arch-verify": "Verify bitwise x86_64 vs aarch64 VCF determinism via harness/compare_vcf.py.",
        "run-rerun": "Run/plan Phase-2 / v2.x incremental rerun in drive_archive=restore-only mode.",
        "audit-always-free": "Read-only Always-Free compliance audit (2/12 vs 4/24 cap, <= 200 GB, <= 9 GB OS).",
        "teardown-paid": "Day-27 mandatory paid-resource teardown gate (always-free-sentinel | zero-footprint).",
        "smoke-live": "Run/plan 2-stage <$0.06 pre-burst live OCI infrastructure smoke gate (VCN, Head OAuth/OS, Preemptible canary + BV handoff).",
    }

    for subcmd in ALL_SUBCOMMANDS:
        sp = subparsers.add_parser(
            subcmd,
            parents=[common],
            help=descriptions[subcmd],
            description=descriptions[subcmd],
        )
        if subcmd == "cross-arch-verify":
            sp.add_argument("--x86-vcf-dir", default=None, help="Directory of x86_64 VCFs to compare")
            sp.add_argument("--aarch64-vcf-dir", default=None, help="Directory of aarch64 VCFs to compare")
        elif subcmd == "teardown-paid":
            sp.add_argument(
                "--force-delete-undrained",
                action="store_true",
                default=False,
                help="Allow deleting staging volumes without verified Drive drain receipt (default: False)",
            )
        elif subcmd == "bootstrap-a1":
            sp.add_argument(
                "--head-role",
                choices=("drain_a1", "drain_x86", "auto"),
                default="drain_a1",
                help="Drain head VM role: Always-Free drain_a1 (default), trial fallback drain_x86, or auto capacity probe",
            )
            sp.add_argument(
                "--allow-e5-fallback",
                action=argparse.BooleanOptionalAction,
                default=True,
                help="When --head-role=auto and A1.Flex is OUT_OF_HOST_CAPACITY, allow 1 OCPU/4 GB E5.Flex fallback",
            )
        elif subcmd == "drain-loop":
            sp.add_argument(
                "--auth",
                choices=("auto", "api_key", "instance_principal"),
                default="auto",
                help="OCI CLI authentication mode (auto|api_key|instance_principal; default: auto)",
            )
            sp.add_argument(
                "--object-storage-bucket",
                default="",
                help="Optional OCI Always-Free Object Storage bucket for Priority-0 .tar.zst mirror",
            )
            sp.add_argument(
                "--object-storage-namespace",
                default="",
                help="Optional OCI Object Storage namespace",
            )
            sp.add_argument(
                "--continuous",
                action="store_true",
                default=False,
                help="Run continuous resilient drain daemon (PAUSED_OAUTH_WAIT / PAUSED_DAILY_QUOTA / backoff)",
            )
            sp.add_argument(
                "--max-cycles",
                type=int,
                default=0,
                help="Max cycles for --continuous mode (0 = run until all staging volumes are drained)",
            )
            sp.add_argument(
                "--oauth-poll-sec",
                type=float,
                default=60.0,
                help="Poll interval in seconds while paused in PAUSED_OAUTH_WAIT (default: 60)",
            )
            sp.add_argument(
                "--quota-cooldown-sec",
                type=float,
                default=1800.0,
                help="Cooldown sleep in seconds while paused in PAUSED_DAILY_QUOTA (default: 1800)",
            )
        elif subcmd == "run-rerun":
            sp.add_argument(
                "--execute",
                action="store_true",
                default=False,
                help="Optional alias confirming live Phase-2 rerun launch (live launch is default when --dry-run is unset)",
            )
            sp.add_argument(
                "--rc2-headroom-gate-usd",
                type=float,
                default=_DEFAULT_RC2_HEADROOM_GATE_USD,
                help="Maximum cumulative effective OCI spend (USD) allowed before launching an rc2+ rerun (default: 185.00)",
            )
        elif subcmd == "audit-always-free":
            sp.add_argument(
                "--a1-uptime-hours",
                type=float,
                default=None,
                help="Optional measured A1.Flex uptime in hours (default: derived from instance time-created, else 0.0)",
            )
        elif subcmd == "smoke-live":
            sp.add_argument(
                "--keep-head",
                action=argparse.BooleanOptionalAction,
                default=True,
                help="Keep the On-Demand Head drain VM running after Stage S1/S2 pass (default: True)",
            )
            sp.add_argument(
                "--skip-stage-s2",
                action="store_true",
                default=False,
                help="Run Stage S0 + S1 only and skip the Stage S2 2-OCPU Preemptible worker canary",
            )
            sp.add_argument(
                "--object-storage-bucket",
                default="",
                help="Always-Free Object Storage bucket (auto-resolved from bootstrap_state.json or vt-clinical-v2-free)",
            )
            sp.add_argument(
                "--object-storage-namespace",
                default="",
                help="OCI Object Storage namespace (auto-resolved from bootstrap_state.json or axwlaaa2nx28)",
            )
    return parser


def _default_infra_manifest_path(cache_dir: Path) -> Path:
    return cache_dir / "xdg_config" / "oci" / "infra_manifest.json"


def _load_optional_infra_manifest(cache_dir: Path) -> tuple[Any | None, Path, list[str]]:
    from lib.oci_control_plane import load_oci_infra_manifest

    warnings: list[str] = []
    mf_path = _default_infra_manifest_path(cache_dir)
    if not mf_path.is_file():
        return None, mf_path, warnings
    manifest = load_oci_infra_manifest(mf_path, cache_dir=cache_dir, enforce_mode_0600=True)
    return manifest, mf_path, warnings


def _build_oci_runner(cache_dir: Path, *, dry_run: bool, auth: str | None = None) -> Any:
    from lib.oci_control_plane import DEFAULT_OCI_CLI_BIN, OciCliRunner

    oci_bin: Path | None = None
    for cand in (
        cache_dir / "oci-venv" / "bin" / "oci",
        Path("/opt/vardictrust/oci-venv/bin/oci"),
        DEFAULT_OCI_CLI_BIN,
    ):
        if cand.is_file():
            oci_bin = cand
            break

    eff_auth = str(auth).strip() if auth else None
    if eff_auth == "instance_principal":
        return OciCliRunner(
            oci_bin=oci_bin,
            config_file=None,
            dry_run=dry_run,
            auth="instance_principal",
        )
    local_cfg = cache_dir / "xdg_config" / "oci" / "config"
    return OciCliRunner(
        oci_bin=oci_bin,
        config_file=local_cfg if local_cfg.is_file() else None,
        dry_run=dry_run,
        auth=None if eff_auth in (None, "", "api_key") else eff_auth,
    )


def _is_rc2_or_later_tag(engine_tag: str) -> bool:
    return bool(_RC2_OR_LATER_TAG_RE.search(str(engine_tag or "").strip()))


def _compute_a1_uptime_hours(
    raw_inventory: Mapping[str, Any],
    *,
    now_epoch: float | None = None,
) -> float:
    from lib.drive_archive import _parse_iso_epoch

    terminated = {"TERMINATED", "TERMINATING"}
    now = datetime.now(timezone.utc).timestamp() if now_epoch is None else float(now_epoch)
    uptimes: list[float] = []
    for inst in raw_inventory.get("instances") or []:
        if not isinstance(inst, Mapping):
            continue
        if str(inst.get("lifecycle-state") or "").upper() in terminated:
            continue
        if str(inst.get("shape") or "") != "VM.Standard.A1.Flex":
            continue
        created_ep = _parse_iso_epoch(inst.get("time-created"))
        if created_ep is None:
            return 0.0
        uptimes.append(max(0.0, (now - created_ep) / 3600.0))
    return round(min(uptimes), 3) if uptimes else 0.0


def _summarize_inventory(raw_inventory: Mapping[str, Any]) -> dict[str, Any]:
    from lib.oci_lifecycle_guard import _extract_inventory_metrics

    metrics = _extract_inventory_metrics(raw_inventory)
    terminated = {"TERMINATED", "TERMINATING"}
    active_instances = [
        inst
        for inst in (raw_inventory.get("instances") or [])
        if isinstance(inst, Mapping) and str(inst.get("lifecycle-state") or "").upper() not in terminated
    ]
    active_volumes = [
        vol
        for vol in (raw_inventory.get("volumes") or [])
        if isinstance(vol, Mapping) and str(vol.get("lifecycle-state") or "").upper() not in terminated
    ]
    active_boot_volumes = [
        bv
        for bv in (raw_inventory.get("boot_volumes") or [])
        if isinstance(bv, Mapping) and str(bv.get("lifecycle-state") or "").upper() not in terminated
    ]
    return {
        **metrics,
        "instance_count": len(active_instances),
        "volume_count": len(active_volumes),
        "boot_volume_count": len(active_boot_volumes),
        "total_block_gb": metrics["volumes_gb"] + metrics["boot_volumes_gb"],
    }


def _handle_status(args: argparse.Namespace, cache_dir: Path, budget_usd: float) -> int:
    from lib.oci_control_plane import (
        MAX_OCI_MONTHLY_EGRESS_BYTES,
        PHOENIX_ADS,
        SPAWN_CUTOFF_OCI_USD,
        OciSpendLedger,
    )
    from lib.oci_lifecycle_guard import collect_live_tenancy_inventory

    ledger_path = cache_dir / "logs" / "oci_spend_ledger.jsonl"
    spend_ledger = OciSpendLedger(ledger_path, max_budget_usd=budget_usd)
    infra, infra_path, warnings = _load_optional_infra_manifest(cache_dir)

    inv_summary: dict[str, Any] = {
        "instance_count": 0,
        "volume_count": 0,
        "boot_volume_count": 0,
        "paid_vm_count": 0,
        "a1_ocpus": 0.0,
        "a1_ram_gib": 0.0,
        "backup_count": 0,
        "unattached_reserved_ips": 0,
        "object_storage_bytes": 0,
    }
    live_usage_usd: float | None = None

    if infra is not None and not args.dry_run:
        runner = _build_oci_runner(cache_dir, dry_run=False)
        ads = tuple(getattr(infra, "availability_domains", ())) or PHOENIX_ADS
        try:
            raw_inv = collect_live_tenancy_inventory(
                runner,
                compartment_ocid=infra.compartment_ocid,
                availability_domains=ads,
            )
            inv_summary = _summarize_inventory(raw_inv)
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"collect_live_tenancy_inventory: {_redact_string(str(exc))}")

        now_utc = datetime.now(timezone.utc)
        start_utc = (now_utc - timedelta(days=30)).strftime("%Y-%m-%d")
        end_utc = (now_utc + timedelta(days=1)).strftime("%Y-%m-%d")
        try:
            live_usage_usd = runner.query_live_usage_usd(infra.tenancy_ocid, start_utc, end_utc)
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"usage-api: {_redact_string(str(exc))}")

    effective_spent = spend_ledger.effective_spent_usd()
    if live_usage_usd is not None and live_usage_usd > effective_spent:
        effective_spent = live_usage_usd

    _emit_json(
        {
            "command": "status",
            "ok": True,
            "dry_run": bool(args.dry_run),
            "cache_dir": cache_dir,
            "infra_manifest_path": infra_path,
            "infra_manifest_present": infra is not None,
            "tenancy_name": getattr(infra, "tenancy_name", None),
            "region": getattr(infra, "region", "us-phoenix-1"),
            "gcp_burst": "off",
            "max_budget_usd": budget_usd,
            "spawn_cutoff_usd": SPAWN_CUTOFF_OCI_USD,
            "effective_spent_usd": effective_spent,
            "live_usage_usd": live_usage_usd,
            "remaining_budget_usd": max(0.0, budget_usd - effective_spent),
            "cumulative_egress_bytes": spend_ledger.cumulative_egress_bytes(),
            "max_monthly_egress_bytes": MAX_OCI_MONTHLY_EGRESS_BYTES,
            "instance_count": inv_summary["instance_count"],
            "volume_count": inv_summary["volume_count"],
            "boot_volume_count": inv_summary["boot_volume_count"],
            "paid_vm_count": inv_summary["paid_vm_count"],
            "a1_ocpus": inv_summary["a1_ocpus"],
            "a1_ram_gib": inv_summary["a1_ram_gib"],
            "backup_count": inv_summary["backup_count"],
            "unattached_reserved_ips": inv_summary["unattached_reserved_ips"],
            "object_storage_bytes": inv_summary["object_storage_bytes"],
            "warnings": warnings,
        }
    )
    return 0


def _handle_plan(args: argparse.Namespace, cache_dir: Path, manifest_path: Path, budget_usd: float) -> int:
    from lib.oci_colocated_orchestrator import (
        plan_oci_pod_waves,
        plan_p0_and_scratch_g4_bootstrap,
        select_oci_shape_and_ad,
    )
    from lib.oci_control_plane import SPAWN_CUTOFF_OCI_USD, OciSpendLedger

    spend_ledger = OciSpendLedger(cache_dir / "logs" / "oci_spend_ledger.jsonl", max_budget_usd=budget_usd)
    p0_plan = plan_p0_and_scratch_g4_bootstrap(manifest_path, cache_dir)
    phase1_plan = plan_oci_pod_waves(manifest_path, cache_dir, spend_ledger)
    candidates = select_oci_shape_and_ad()

    _emit_json(
        {
            "command": "plan",
            "ok": True,
            "dry_run": bool(args.dry_run),
            "manifest_path": manifest_path,
            "cache_dir": cache_dir,
            "max_budget_usd": budget_usd,
            "spawn_cutoff_usd": SPAWN_CUTOFF_OCI_USD,
            "gcp_burst": "off",
            "drive_archive": args.drive_archive,
            "rclone_remote": args.rclone_remote,
            "p0_bootstrap": p0_plan,
            "phase1_plan": phase1_plan,
            "placement_candidates": candidates,
        }
    )
    return 0


def _handle_bootstrap_a1(args: argparse.Namespace, cache_dir: Path) -> int:
    from lib.oci_always_free_drain import select_drain_head_shape_and_ad
    from lib.oci_control_plane import (
        DEFAULT_PHOENIX_AARCH64_IMAGE_OCID,
        DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
        PHOENIX_ADS,
    )
    from lib.oci_lifecycle_guard import (
        A1_PERMANENT_BOOT_GB,
        ALWAYS_FREE_MAX_VPUS,
        DEFAULT_CONSERVATIVE_A1_FREE_OCPUS,
        DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB,
        render_anti_reclamation_systemd_units,
    )
    from lib.oci_vm_bootstrap import (
        MAX_DRAIN_X86_DEADMAN_SEC,
        REMOTE_TMPFS_RCLONE_DIR,
        assert_cloud_init_has_no_secrets,
        render_home_oauth_refresh_systemd_units,
        render_worker_cloud_init,
    )

    infra, infra_path, warnings = _load_optional_infra_manifest(cache_dir)
    if not args.dry_run and infra is None:
        _emit_error(f"Missing required OCI infra manifest for live bootstrap-a1: {infra_path}")
        return 2

    requested_role = str(getattr(args, "head_role", "drain_a1") or "drain_a1")
    allow_e5_fallback = bool(getattr(args, "allow_e5_fallback", True))
    aarch64_img = getattr(infra, "aarch64_image_ocid", DEFAULT_PHOENIX_AARCH64_IMAGE_OCID)
    x86_img = getattr(infra, "x86_64_image_ocid", DEFAULT_PHOENIX_X86_64_IMAGE_OCID)

    selected_ad = PHOENIX_ADS[0]
    selected_role = "drain_a1"
    selected_shape = "VM.Standard.A1.Flex"
    selected_ocpus = DEFAULT_CONSERVATIVE_A1_FREE_OCPUS
    selected_ram_gbs = DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB
    selected_runtime_max = 0
    selected_image = aarch64_img
    selected_hourly_usd = 0.0
    fallback_used = False

    if requested_role == "drain_x86":
        selected_role = "drain_x86"
        selected_shape = "VM.Standard.E5.Flex"
        selected_ocpus = 1
        selected_ram_gbs = 4
        selected_runtime_max = MAX_DRAIN_X86_DEADMAN_SEC
        selected_image = x86_img
        selected_hourly_usd = 0.038
        fallback_used = True
    elif requested_role == "auto" and not args.dry_run and infra is not None:
        runner = _build_oci_runner(cache_dir, dry_run=False)
        ads = tuple(getattr(infra, "availability_domains", ())) or PHOENIX_ADS
        pick = select_drain_head_shape_and_ad(
            runner,
            infra.tenancy_ocid,
            availability_domains=ads,
            allow_e5_fallback=allow_e5_fallback,
            x86_image_ocid=x86_img,
            aarch64_image_ocid=aarch64_img,
        )
        selected_ad = str(pick["availability_domain"])
        selected_role = str(pick["role"])
        selected_shape = str(pick["shape"])
        selected_ocpus = int(pick["ocpus"])
        selected_ram_gbs = int(pick["memory_gbs"])
        selected_runtime_max = int(pick["runtime_max_sec"])
        selected_image = str(pick["image_ocid"])
        selected_hourly_usd = float(pick["hourly_usd"])
        fallback_used = bool(pick["fallback_used"])

    cloud_init = render_worker_cloud_init(selected_role, runtime_max_sec=selected_runtime_max)  # type: ignore[arg-type]
    assert_cloud_init_has_no_secrets(cloud_init)
    anti_reclaim_units = render_anti_reclamation_systemd_units() if selected_role == "drain_a1" else {}
    ssh_key = (
        Path(infra.ssh_private_key_path)
        if infra is not None
        else cache_dir / "xdg_config" / "oci" / "oci_vm_ed25519"
    )
    oauth_units = render_home_oauth_refresh_systemd_units(
        vm_ip="10.42.1.10",
        ssh_key_path=ssh_key,
        cache_dir=cache_dir,
    )

    _emit_json(
        {
            "command": "bootstrap-a1",
            "ok": True,
            "dry_run": bool(args.dry_run),
            "availability_domain": selected_ad,
            "head_role": selected_role,
            "fallback_used": fallback_used,
            "shape": selected_shape,
            "ocpus": selected_ocpus,
            "memory_gbs": selected_ram_gbs,
            "hourly_usd": selected_hourly_usd,
            "runtime_max_sec": selected_runtime_max,
            "boot_volume_gb": A1_PERMANENT_BOOT_GB,
            "boot_volume_vpus": ALWAYS_FREE_MAX_VPUS,
            "image_ocid": selected_image,
            "remote_tmpfs_rclone_dir": REMOTE_TMPFS_RCLONE_DIR,
            "cloud_init_sha256": hashlib.sha256(cloud_init.encode("utf-8")).hexdigest(),
            "cloud_init_bytes": len(cloud_init.encode("utf-8")),
            "oauth_systemd_units": sorted(oauth_units.keys()),
            "anti_reclamation_systemd_units": sorted(anti_reclaim_units.keys()),
            "gcp_burst": "off",
            "warnings": warnings,
        }
    )
    return 0


def _handle_bootstrap_p0(
    args: argparse.Namespace,
    cache_dir: Path,
    manifest_path: Path,
    budget_usd: float,
    vardictrust_bin: Path | None,
) -> int:
    from lib.oci_colocated_orchestrator import plan_p0_and_scratch_g4_bootstrap
    from lib.oci_control_plane import OciSpendLedger

    p0_plan = plan_p0_and_scratch_g4_bootstrap(manifest_path, cache_dir)
    live_receipt: dict[str, Any] | None = None
    if not args.dry_run:
        if args.confirm_oci_budget_usd is None:
            _emit_error("bootstrap-p0 requires explicit --confirm-oci-budget-usd <= 240.00")
            return 2
        infra, infra_path, _ = _load_optional_infra_manifest(cache_dir)
        if infra is None:
            _emit_error(f"Missing required OCI infra manifest for live bootstrap-p0: {infra_path}")
            return 2
        from lib.oci_phase1_runner import start_or_resume_live_phase1

        spend_ledger = OciSpendLedger(cache_dir / "logs" / "oci_spend_ledger.jsonl", max_budget_usd=budget_usd)
        live_receipt = start_or_resume_live_phase1(
            infra=infra,
            cache_dir=cache_dir,
            manifest_path=manifest_path,
            oci_runner=_build_oci_runner(cache_dir, dry_run=False),
            spend_ledger=spend_ledger,
            vardictrust_bin=vardictrust_bin or "/mnt/media_backups/VarDictRust/target/release/vardictrust",
            remote=args.rclone_remote,
            engine_tag=args.engine_tag or DEFAULT_BASELINE_TAG,
            max_budget_usd=budget_usd,
            max_parallel_spot_workers=int(getattr(args, "max_parallel_spot_workers", 11)),
            preemptible_only=True,
        )

    payload: dict[str, Any] = {
        "command": "bootstrap-p0",
        "ok": True,
        "dry_run": bool(args.dry_run),
        "manifest_path": manifest_path,
        "cache_dir": cache_dir,
        "gcp_burst": "off",
        "preemptible_only": True,
        "p0_bootstrap": p0_plan,
    }
    if live_receipt is not None:
        payload["live_phase1"] = live_receipt
    _emit_json(payload)
    return 0


def _handle_run_phase1(
    args: argparse.Namespace,
    cache_dir: Path,
    manifest_path: Path,
    budget_usd: float,
    arms: tuple[str, ...] | None,
    vardictrust_bin: Path | None,
) -> int:
    from lib.oci_colocated_orchestrator import (
        plan_oci_pod_waves,
        plan_p0_and_scratch_g4_bootstrap,
        select_oci_shape_and_ad,
    )
    from lib.oci_control_plane import SPAWN_CUTOFF_OCI_USD, OciSpendLedger
    from lib.oci_vm_bootstrap import assert_cloud_init_has_no_secrets, render_worker_cloud_init

    if not args.dry_run and args.confirm_oci_budget_usd is None:
        _emit_error("run-phase1 requires explicit --confirm-oci-budget-usd <= 240.00")
        return 2

    spend_ledger = OciSpendLedger(cache_dir / "logs" / "oci_spend_ledger.jsonl", max_budget_usd=budget_usd)
    p0_plan = plan_p0_and_scratch_g4_bootstrap(manifest_path, cache_dir)
    phase1_plan = plan_oci_pod_waves(manifest_path, cache_dir, spend_ledger)
    candidates = select_oci_shape_and_ad()
    cloud_init = render_worker_cloud_init("compute_x86", runtime_max_sec=86400)
    assert_cloud_init_has_no_secrets(cloud_init)

    live_receipt: dict[str, Any] | None = None
    if not args.dry_run:
        infra, infra_path, _ = _load_optional_infra_manifest(cache_dir)
        if infra is None:
            _emit_error(f"Missing required OCI infra manifest for live run-phase1: {infra_path}")
            return 2
        from lib.oci_phase1_runner import start_or_resume_live_phase1

        live_receipt = start_or_resume_live_phase1(
            infra=infra,
            cache_dir=cache_dir,
            manifest_path=manifest_path,
            oci_runner=_build_oci_runner(cache_dir, dry_run=False),
            spend_ledger=spend_ledger,
            vardictrust_bin=vardictrust_bin or "/mnt/media_backups/VarDictRust/target/release/vardictrust",
            remote=args.rclone_remote,
            engine_tag=args.engine_tag or DEFAULT_BASELINE_TAG,
            max_budget_usd=budget_usd,
            max_parallel_spot_workers=int(getattr(args, "max_parallel_spot_workers", 11)),
            preemptible_only=True,
        )

    payload: dict[str, Any] = {
        "command": "run-phase1",
        "ok": True,
        "dry_run": bool(args.dry_run),
        "manifest_path": manifest_path,
        "cache_dir": cache_dir,
        "engine_tag": args.engine_tag or DEFAULT_BASELINE_TAG,
        "arms": list(arms) if arms else None,
        "drive_archive": args.drive_archive,
        "rclone_remote": args.rclone_remote,
        "max_budget_usd": budget_usd,
        "spawn_cutoff_usd": SPAWN_CUTOFF_OCI_USD,
        "effective_spent_usd": spend_ledger.effective_spent_usd(),
        "can_spawn": spend_ledger.can_spawn(0.0),
        "gcp_burst": "off",
        "preemptible_only": True,
        "p0_bootstrap": p0_plan,
        "phase1_plan": phase1_plan,
        "placement_candidates": candidates,
        "compute_cloud_init_sha256": hashlib.sha256(cloud_init.encode("utf-8")).hexdigest(),
    }
    if live_receipt is not None:
        payload["live_phase1"] = live_receipt
    _emit_json(payload)
    return 0


def _handle_run_global_plane2a(args: argparse.Namespace, cache_dir: Path) -> int:
    from lib.oci_colocated_orchestrator import build_global_plane2a_plan, run_global_plane2a_live

    engine_tag = args.engine_tag or DEFAULT_BASELINE_TAG
    layout = resolve_run_layout(cache_dir, engine_tag=engine_tag)
    ledger = CheckpointLedger(layout["ledger_path"])
    plan = build_global_plane2a_plan(cache_dir=cache_dir, engine_tag=engine_tag, ledger=ledger)
    result = run_global_plane2a_live(plan, lock_held=False, dry_run=bool(args.dry_run))

    _emit_json(
        {
            "command": "run-global-plane2a",
            "ok": True,
            "dry_run": bool(args.dry_run),
            "cache_dir": cache_dir,
            "engine_tag": engine_tag,
            "gcp_burst": "off",
            "plan": plan,
            "result": result,
            "rendered_digests": result.get("digests_written", []),
        }
    )
    return 0


def _handle_drain_loop(args: argparse.Namespace, cache_dir: Path, manifest_path: Path) -> int:
    from lib.oci_always_free_drain import (
        COMBINED_DAILY_CEILING_BYTES,
        OCI_MAX_DAILY_UPLOAD_BYTES,
        CoordinatedUploadLedger,
        discover_attached_staging_volumes,
        discover_imds_instance_metadata,
        purge_interrupted_preemptible_partials,
        run_priority0_fast_handoff,
        run_priority_drive_drain_cycle,
        run_resilient_drain_daemon,
        split_pod_tag,
    )
    from lib.oci_control_plane import PHOENIX_ADS
    from lib.oci_lifecycle_guard import collect_live_tenancy_inventory

    staging_root = cache_dir / "prestage"
    purged = purge_interrupted_preemptible_partials(staging_root) if staging_root.is_dir() else []

    ledger_path = cache_dir / "logs" / "oci_upload_ledger.jsonl"
    peer_dir = cache_dir / "logs" / "peer_ledgers"
    peer_ledgers = sorted(peer_dir.glob("*.jsonl")) if peer_dir.is_dir() else []
    coord_ledger = CoordinatedUploadLedger(
        ledger_path,
        peer_ledger_paths=peer_ledgers,
        oci_daily_cap_bytes=OCI_MAX_DAILY_UPLOAD_BYTES,
        combined_cap_bytes=COMBINED_DAILY_CEILING_BYTES,
    )

    requested_auth = str(getattr(args, "auth", "auto") or "auto").strip()
    infra, _, warnings = _load_optional_infra_manifest(cache_dir)
    use_instance_principal = requested_auth == "instance_principal" or (
        requested_auth == "auto"
        and infra is None
        and not args.dry_run
        and os.environ.get("VARDICTRUST_CLOUD_BURST") == "1"
    )
    effective_auth = "instance_principal" if use_instance_principal else "api_key"
    runner_dry_run = bool(args.dry_run) or (infra is None and not use_instance_principal)
    runner = _build_oci_runner(
        cache_dir,
        dry_run=runner_dry_run,
        auth=("instance_principal" if use_instance_principal else None),
    )

    compartment_ocid: str | None = infra.compartment_ocid if infra is not None else None
    head_instance_ocid: str | None = None
    imds_ad: str | None = None

    if use_instance_principal and not args.dry_run:
        try:
            imds_meta = discover_imds_instance_metadata()
            if imds_meta.get("compartment_ocid"):
                compartment_ocid = imds_meta["compartment_ocid"]
            if imds_meta.get("instance_ocid"):
                head_instance_ocid = imds_meta["instance_ocid"]
            if imds_meta.get("availability_domain"):
                imds_ad = imds_meta["availability_domain"]
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"discover_imds_instance_metadata: {_redact_string(str(exc))}")
        if not compartment_ocid:
            _emit_error(
                "drain-loop --auth instance_principal failed to discover compartment_ocid via IMDSv2 "
                "and no infra_manifest.json is present"
            )
            return 1

    discovered_vol_meta: dict[str, dict[str, Any]] = {}
    can_discover_live = (not args.dry_run) and (compartment_ocid is not None) and (not runner_dry_run)

    def _discover_pod_volumes() -> dict[str, str]:
        discovered: dict[str, str] = {}
        if not can_discover_live or not compartment_ocid:
            return discovered
        if head_instance_ocid:
            try:
                disc_map, disc_meta = discover_attached_staging_volumes(
                    runner,
                    compartment_ocid=compartment_ocid,
                    instance_ocid=head_instance_ocid,
                    availability_domain=imds_ad,
                )
                discovered_vol_meta.clear()
                discovered_vol_meta.update(disc_meta)
                return disc_map
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"discover_attached_staging_volumes: {_redact_string(str(exc))}")
                return discovered
        ads = tuple(getattr(infra, "availability_domains", ())) or PHOENIX_ADS
        try:
            raw_inv = collect_live_tenancy_inventory(
                runner,
                compartment_ocid=compartment_ocid,
                availability_domains=ads,
            )
            for vol in raw_inv.get("volumes", []):
                if str(vol.get("lifecycle-state") or "").upper() in {"TERMINATED", "TERMINATING"}:
                    continue
                tags = vol.get("freeform-tags") or {}
                if tags.get("vardictrust_role") == "staging" and tags.get("vardictrust_pod"):
                    for pod_id in split_pod_tag(str(tags["vardictrust_pod"])):
                        discovered[pod_id] = str(vol["id"])
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"collect_live_tenancy_inventory: {_redact_string(str(exc))}")
        return discovered

    pod_volume_map = _discover_pod_volumes()
    rclone_conf = resolve_rclone_config_path(cache_dir)
    priority0_report: Any = None
    bucket = str(getattr(args, "object_storage_bucket", "") or "").strip()
    namespace = str(getattr(args, "object_storage_namespace", "") or "").strip()
    if bucket and namespace:
        priority0_report = run_priority0_fast_handoff(
            engine_tag=args.engine_tag or DEFAULT_BASELINE_TAG,
            cache_dir=cache_dir,
            oci_runner=runner,
            object_storage_bucket=bucket,
            object_storage_namespace=namespace,
            rclone_config=rclone_conf,
            remote=args.rclone_remote,
            coordinated_ledger=coord_ledger,
            dry_run=bool(args.dry_run),
        )

    continuous = bool(getattr(args, "continuous", False))
    drain_report: Any = None
    daemon_report: Any = None
    overall_ok = True if priority0_report is None else bool(priority0_report.ok)
    if continuous:
        daemon_report = run_resilient_drain_daemon(
            pod_volume_map=pod_volume_map,
            pod_volume_map_fn=_discover_pod_volumes if can_discover_live else None,
            manifest_path=manifest_path,
            cache_dir=cache_dir,
            coordinated_ledger=coord_ledger,
            oci_runner=runner,
            rclone_config=rclone_conf,
            remote=args.rclone_remote,
            oauth_poll_sec=float(getattr(args, "oauth_poll_sec", 60.0)),
            quota_cooldown_sec=float(getattr(args, "quota_cooldown_sec", 1800.0)),
            max_cycles=max(0, int(getattr(args, "max_cycles", 0))),
            volume_attachments=discovered_vol_meta,
            compartment_ocid=compartment_ocid,
            head_instance_ocid=head_instance_ocid,
            dry_run=bool(args.dry_run),
        )
        drain_report = daemon_report.last_cycle_report
        overall_ok = overall_ok and bool(daemon_report.ok)
    elif pod_volume_map:
        drain_report = run_priority_drive_drain_cycle(
            pod_volume_map=pod_volume_map,
            manifest_path=manifest_path,
            cache_dir=cache_dir,
            coordinated_ledger=coord_ledger,
            oci_runner=runner,
            rclone_config=rclone_conf,
            remote=args.rclone_remote,
            volume_attachments=discovered_vol_meta,
            compartment_ocid=compartment_ocid,
            head_instance_ocid=head_instance_ocid,
            dry_run=bool(args.dry_run),
        )
        overall_ok = overall_ok and bool(drain_report.ok)

    drained_vols = (
        list(daemon_report.deleted_volume_ocids)
        if daemon_report is not None
        else ([] if drain_report is None else list(drain_report.deleted_volume_ocids))
    )
    _emit_json(
        {
            "command": "drain-loop",
            "ok": overall_ok,
            "auth": effective_auth,
            "compartment_ocid": compartment_ocid,
            "head_instance_ocid": head_instance_ocid,
            "continuous": continuous,
            "dry_run": bool(args.dry_run),
            "cache_dir": cache_dir,
            "manifest_path": manifest_path,
            "drive_archive": args.drive_archive,
            "rclone_remote": args.rclone_remote,
            "purged_partials": [str(p) for p in purged],
            "pod_volume_map": pod_volume_map,
            "volume_attachments": discovered_vol_meta,
            "drained_volumes": drained_vols,
            "priority0_report": priority0_report,
            "drain_report": drain_report,
            "daemon_report": daemon_report,
            "oci_remaining_daily_bytes": coord_ledger.oci_remaining_bytes(),
            "gcp_burst": "off",
            "warnings": warnings,
        }
    )
    return 0 if overall_ok else 1


def _handle_cross_arch_verify(args: argparse.Namespace, cache_dir: Path) -> int:
    from lib.oci_always_free_drain import verify_aarch64_vs_x86_64_vcf_determinism

    engine_tag = args.engine_tag or DEFAULT_BASELINE_TAG
    layout = resolve_run_layout(cache_dir, engine_tag=engine_tag)
    x86_dir = Path(args.x86_vcf_dir) if getattr(args, "x86_vcf_dir", None) else layout["run_root"] / "cross_arch" / "x86_64"
    arm_dir = (
        Path(args.aarch64_vcf_dir)
        if getattr(args, "aarch64_vcf_dir", None)
        else layout["run_root"] / "cross_arch" / "aarch64"
    )
    validate_media_backups_path(x86_dir)
    validate_media_backups_path(arm_dir)

    x86_vcfs: dict[str, Path] = {}
    arm_vcfs: dict[str, Path] = {}
    if x86_dir.is_dir():
        for p in sorted(x86_dir.glob("*.vcf*")):
            if not p.name.endswith((".tbi", ".csi")):
                x86_vcfs[p.name] = p
    if arm_dir.is_dir():
        for p in sorted(arm_dir.glob("*.vcf*")):
            if not p.name.endswith((".tbi", ".csi")):
                arm_vcfs[p.name] = p

    report: Any = None
    ok = True
    if x86_vcfs and arm_vcfs:
        report = verify_aarch64_vs_x86_64_vcf_determinism(x86_vcfs, arm_vcfs)
        ok = bool(getattr(report, "all_matched", getattr(report, "ok", True)))
    elif not args.dry_run:
        ok = False

    _emit_json(
        {
            "command": "cross-arch-verify",
            "ok": ok,
            "dry_run": bool(args.dry_run),
            "engine_tag": engine_tag,
            "x86_vcf_dir": x86_dir,
            "aarch64_vcf_dir": arm_dir,
            "x86_vcf_count": len(x86_vcfs),
            "aarch64_vcf_count": len(arm_vcfs),
            "eps": 0.0,
            "report": report,
            "gcp_burst": "off",
        }
    )
    return 0 if ok else 1


def launch_live_phase2_rerun(
    *,
    engine_tag: str,
    baseline_tag: str,
    candidate_bin: Path,
    arms: tuple[str, ...],
    rerun_plan: Any,
    worker_specs: Sequence[Any],
    infra: Any,
    oci_runner: Any,
    spend_ledger: Any,
    cache_dir: Path,
    manifest_path: Path,
    remote: str = DEFAULT_RCLONE_REMOTE,
    baseline_results_dir: Path | None = None,
    max_parallel_spot_workers: int = 8,
    rc2_headroom_gate: Mapping[str, Any] | None = None,
    sleep_fn: Any = None,
) -> dict[str, Any]:
    """Launch 8x 16c/128GB Preemptible Spot restore-only Phase-2 rerun workers."""
    from lib.caller_arms import seed_baseline_summaries
    from lib.oci_control_plane import OCI_EMERGENCY_HALT_FLAG_REL
    from lib.oci_phase1_runner import (
        PHASE1_INTER_CANDIDATE_SLEEP_SEC,
        assert_only_head_is_on_demand,
        ensure_local_gate_g_and_seed_drive_bootstrap,
        launch_preemptible_phase1_worker,
        load_phase1_state,
        save_phase1_state,
    )

    eff_sleep = sleep_fn if sleep_fn is not None else time.sleep
    halt_flag = cache_dir / OCI_EMERGENCY_HALT_FLAG_REL
    if halt_flag.is_file():
        return {
            "ok": False,
            "blocked_reason": "emergency_halt_flag_active",
            "launched_count": 0,
            "planned_worker_count": len(worker_specs),
            "preemptible_only": True,
            "drive_archive": "restore-only",
            "skip_plane0_prep": True,
        }

    on_demand_audit = assert_only_head_is_on_demand(oci_runner, infra.compartment_ocid)

    layout = resolve_run_layout(cache_dir, engine_tag=engine_tag)
    baseline_src = (
        baseline_results_dir
        if baseline_results_dir is not None
        else (cache_dir / "runs" / baseline_tag / "results")
    )
    baseline_seed_report: dict[str, Any] | None = None
    if baseline_src.is_dir():
        baseline_seed_report = seed_baseline_summaries(
            baseline_src,
            layout["results_dir"],
            arm_prefixes=getattr(rerun_plan, "seed_baseline_arms", ("Arm_A", "Arm_SoC")),
        )

    local_boot = ensure_local_gate_g_and_seed_drive_bootstrap(
        cache_dir,
        manifest_path,
        vardictrust_bin=candidate_bin,
        repo_root=STUDY_DIR.parent.parent,
        remote=remote,
    )

    safe_tag = re.sub(r"[^A-Za-z0-9_.-]+", "_", engine_tag).strip("_") or "rerun"
    state_path = cache_dir / "logs" / f"oci_phase2_rerun_{safe_tag}_state.json"
    state = load_phase1_state(state_path)
    state["phase"] = "phase2_rerun"
    state["engine_tag"] = engine_tag
    state["baseline_tag"] = baseline_tag
    state["drive_archive"] = "restore-only"
    state["skip_plane0_prep"] = True
    state["arms"] = list(arms)
    state["seed_baseline_arms"] = list(getattr(rerun_plan, "seed_baseline_arms", ("Arm_A", "Arm_SoC")))
    state["candidate_bin"] = str(candidate_bin)
    state["binary_sha256"] = getattr(rerun_plan, "binary_sha256", "")
    state["preemptible_only"] = True
    state["rc2_headroom_gate"] = dict(rc2_headroom_gate or {})
    state["local_bootstrap"] = local_boot
    state["baseline_seed_report"] = baseline_seed_report
    workers: dict[str, dict[str, Any]] = state.setdefault("workers", {})

    max_workers = max(1, min(len(worker_specs), int(max_parallel_spot_workers)))
    launched_workers: list[dict[str, Any]] = []
    reused_workers: list[str] = []
    pending_worker_ids: list[str] = []
    deferred_workers: dict[str, str] = {}

    def _active_count() -> int:
        return sum(
            1
            for rec in workers.values()
            if isinstance(rec, Mapping) and str(rec.get("state") or "").upper() in ("RUNNING", "WAITING_GATE_G")
        )

    for spec in worker_specs:
        existing = workers.get(spec.worker_id)
        if isinstance(existing, Mapping) and str(existing.get("state") or "").upper() in (
            "RUNNING",
            "COMPLETED",
            "HANDED_OFF",
        ):
            reused_workers.append(spec.worker_id)
            continue
        if _active_count() >= max_workers:
            pending_worker_ids.append(spec.worker_id)
            continue
        if halt_flag.is_file():
            deferred_workers[spec.worker_id] = "emergency_halt_flag_active"
            break
        if launched_workers:
            eff_sleep(PHASE1_INTER_CANDIDATE_SLEEP_SEC)
        try:
            w_rec = launch_preemptible_phase1_worker(
                spec,
                infra=infra,
                oci_runner=oci_runner,
                spend_ledger=spend_ledger,
                cache_dir=cache_dir,
                manifest_path=manifest_path,
                remote=remote,
                engine_tag=engine_tag,
                prefer_same_ad=False,
                preemptible_only=True,
                repo_root=STUDY_DIR.parent.parent,
                sleep_fn=eff_sleep,
            )
            workers[spec.worker_id] = w_rec
            launched_workers.append(w_rec)
            save_phase1_state(state_path, state)
        except RuntimeError as exc:
            deferred_workers[spec.worker_id] = _redact_string(str(exc))[:240]
            save_phase1_state(state_path, state)

    save_phase1_state(state_path, state)
    return {
        "ok": len(deferred_workers) == 0 and (len(launched_workers) > 0 or len(reused_workers) > 0),
        "state_path": str(state_path),
        "preemptible_only": True,
        "drive_archive": "restore-only",
        "skip_plane0_prep": True,
        "arms": list(arms),
        "seed_baseline_arms": list(getattr(rerun_plan, "seed_baseline_arms", ("Arm_A", "Arm_SoC"))),
        "planned_worker_count": len(worker_specs),
        "launched_count": len(launched_workers),
        "reused_count": len(reused_workers),
        "pending_worker_ids": pending_worker_ids,
        "deferred_workers": deferred_workers,
        "workers": workers,
        "only_head_on_demand_audit": on_demand_audit,
        "local_bootstrap": local_boot,
        "baseline_seed_report": baseline_seed_report,
    }


def _handle_run_rerun(
    args: argparse.Namespace,
    cache_dir: Path,
    manifest_path: Path,
    budget_usd: float,
    arms: tuple[str, ...] | None,
    vardictrust_bin: Path | None,
) -> int:
    from lib.oci_control_plane import OCI_EMERGENCY_HALT_FLAG_REL, PHOENIX_ADS, OciSpendLedger
    from lib.oci_lifecycle_guard import (
        DEFAULT_RERUN_ARMS,
        PHASE2_TARGET_MAX_USD,
        build_incremental_rerun_plan,
    )
    from lib.oci_phase1_runner import (
        RC2_HEADROOM_GATE_USD,
        build_phase2_rerun_worker_specs,
        can_launch_rc2_under_headroom,
        load_phase1_state,
    )

    if not args.engine_tag:
        _emit_error("run-rerun requires explicit --engine-tag <tag>")
        return 2
    if bool(getattr(args, "execute", False)) and bool(args.dry_run):
        _emit_error("run-rerun cannot combine --execute with --dry-run")
        return 2
    if not args.dry_run and args.confirm_oci_budget_usd is None:
        _emit_error("run-rerun requires explicit --confirm-oci-budget-usd <= 240.00")
        return 2

    rc2_gate_usd = float(getattr(args, "rc2_headroom_gate_usd", RC2_HEADROOM_GATE_USD))
    if rc2_gate_usd <= 0.0 or rc2_gate_usd > DEFAULT_OCI_BUDGET_CAP_USD:
        _emit_error(
            f"Invalid --rc2-headroom-gate-usd {rc2_gate_usd}; must be in (0, {DEFAULT_OCI_BUDGET_CAP_USD:.2f}]"
        )
        return 2

    spend_ledger = OciSpendLedger(cache_dir / "logs" / "oci_spend_ledger.jsonl", max_budget_usd=budget_usd)
    effective_arms = arms if arms is not None else DEFAULT_RERUN_ARMS
    candidate_bin = vardictrust_bin or (cache_dir / "cargo-target" / "release" / "vardictrust")
    max_rerun_usd = min(budget_usd, PHASE2_TARGET_MAX_USD) if args.confirm_oci_budget_usd is None else budget_usd

    rerun_plan = build_incremental_rerun_plan(
        args.engine_tag,
        candidate_bin_path=candidate_bin,
        baseline_tag=args.baseline_tag,
        arms=effective_arms,
        spend_ledger=spend_ledger,
        max_rerun_usd=max_rerun_usd,
        cache_dir=cache_dir,
        repo_root=STUDY_DIR.parent.parent,
    )

    p1_state = load_phase1_state(cache_dir / "logs" / "oci_phase1_state.json")
    head_obj = p1_state.get("head") if isinstance(p1_state.get("head"), Mapping) else {}
    preferred_ad = str(head_obj.get("availability_domain") or "").strip() or PHOENIX_ADS[-1]
    arms_csv = ",".join(effective_arms)
    worker_specs = tuple(
        replace(spec, arms_filter=arms_csv)
        for spec in build_phase2_rerun_worker_specs(args.engine_tag, preferred_ad=preferred_ad)
    )

    is_rc2_tag = _is_rc2_or_later_tag(args.engine_tag)
    rc2_under_cap, eff_spent_usd = can_launch_rc2_under_headroom(
        spend_ledger,
        headroom_gate_usd=rc2_gate_usd,
    )
    rc2_gate_info = {
        "applies": is_rc2_tag,
        "allowed": (rc2_under_cap if is_rc2_tag else True),
        "effective_spent_usd": eff_spent_usd,
        "headroom_gate_usd": rc2_gate_usd,
    }

    blocked_reason: str | None = None
    live_rerun: dict[str, Any] | None = None
    overall_ok = True

    if is_rc2_tag and not rc2_under_cap:
        overall_ok = False
        blocked_reason = "rc2_headroom_gate_exceeded"
    elif not args.dry_run:
        infra, infra_path, _ = _load_optional_infra_manifest(cache_dir)
        if infra is None:
            _emit_error(f"Missing required OCI infra manifest for live run-rerun: {infra_path}")
            return 2
        if not rerun_plan.binary_exists:
            _emit_error(f"Candidate vardictrust binary does not exist for live run-rerun: {candidate_bin}")
            return 2
        if not rerun_plan.budget_ok:
            overall_ok = False
            blocked_reason = "rerun_budget_blocked"
        elif (cache_dir / OCI_EMERGENCY_HALT_FLAG_REL).is_file():
            overall_ok = False
            blocked_reason = "emergency_halt_flag_active"
        else:
            live_rerun = launch_live_phase2_rerun(
                engine_tag=args.engine_tag,
                baseline_tag=args.baseline_tag,
                candidate_bin=candidate_bin,
                arms=effective_arms,
                rerun_plan=rerun_plan,
                worker_specs=worker_specs,
                infra=infra,
                oci_runner=_build_oci_runner(cache_dir, dry_run=False),
                spend_ledger=spend_ledger,
                cache_dir=cache_dir,
                manifest_path=manifest_path,
                remote=args.rclone_remote,
                baseline_results_dir=(Path(args.baseline_results_dir) if args.baseline_results_dir else None),
                max_parallel_spot_workers=int(getattr(args, "max_parallel_spot_workers", len(worker_specs))),
                rc2_headroom_gate=rc2_gate_info,
            )
            overall_ok = bool(live_rerun.get("ok"))
            if not overall_ok and live_rerun.get("blocked_reason"):
                blocked_reason = str(live_rerun["blocked_reason"])

    payload: dict[str, Any] = {
        "command": "run-rerun",
        "ok": overall_ok,
        "dry_run": bool(args.dry_run),
        "execute": bool(getattr(args, "execute", False)) or (not bool(args.dry_run)),
        "manifest_path": manifest_path,
        "cache_dir": cache_dir,
        "engine_tag": args.engine_tag,
        "baseline_tag": args.baseline_tag,
        "baseline_results_dir": args.baseline_results_dir,
        "vardictrust_bin": candidate_bin,
        "arms": list(effective_arms),
        "seed_baseline_arms": list(getattr(rerun_plan, "seed_baseline_arms", ("Arm_A", "Arm_SoC"))),
        "requested_drive_archive": args.drive_archive,
        "drive_archive": getattr(rerun_plan, "drive_archive", "restore-only"),
        "skip_plane0_prep": bool(getattr(rerun_plan, "skip_plane0_prep", True)),
        "rclone_remote": args.rclone_remote,
        "max_budget_usd": budget_usd,
        "rc2_headroom_gate": rc2_gate_info,
        "worker_specs": worker_specs,
        "live_rerun": live_rerun,
        "gcp_burst": "off",
        "preemptible_only": True,
        "rerun_plan": rerun_plan,
    }
    if blocked_reason is not None:
        payload["blocked_reason"] = blocked_reason
    _emit_json(payload)
    return 0 if overall_ok else 1


def _handle_audit_always_free(args: argparse.Namespace, cache_dir: Path) -> int:
    from lib.oci_control_plane import PHOENIX_ADS
    from lib.oci_lifecycle_guard import (
        DEFAULT_CONSERVATIVE_A1_FREE_OCPUS,
        DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB,
        collect_live_tenancy_inventory,
        detect_live_a1_always_free_cap,
        probe_always_free_compliance,
    )

    explicit_uptime = getattr(args, "a1_uptime_hours", None)
    if explicit_uptime is not None and float(explicit_uptime) < 0.0:
        _emit_error(f"Invalid --a1-uptime-hours {explicit_uptime}; must be >= 0.0")
        return 2

    infra, infra_path, warnings = _load_optional_infra_manifest(cache_dir)
    raw_inventory: dict[str, Any] = {
        "instances": [],
        "volumes": [],
        "boot_volumes": [],
        "backups": [],
        "boot_volume_backups": [],
        "public_ips": [],
        "object_storage_bytes": 0,
    }
    cap_ocpus = DEFAULT_CONSERVATIVE_A1_FREE_OCPUS
    cap_ram_gib = DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB
    inventory_ok = True
    a1_uptime_hours = float(explicit_uptime) if explicit_uptime is not None else 0.0

    if infra is not None and not args.dry_run:
        runner = _build_oci_runner(cache_dir, dry_run=False)
        ads = tuple(getattr(infra, "availability_domains", ())) or PHOENIX_ADS
        try:
            raw_inventory = collect_live_tenancy_inventory(
                runner,
                compartment_ocid=infra.compartment_ocid,
                availability_domains=ads,
            )
        except Exception as exc:  # noqa: BLE001
            inventory_ok = False
            warnings.append(f"collect_live_tenancy_inventory: {_redact_string(str(exc))}")

        inv_summary = _summarize_inventory(raw_inventory)
        if explicit_uptime is None:
            a1_uptime_hours = _compute_a1_uptime_hours(raw_inventory)
        # Only probe 4/24 entitlement via Usage API when an A1.Flex > 2/12 is actually running;
        # otherwise stay strictly on the conservative 2 OCPU / 12 GB default.
        if (
            inv_summary["a1_ocpus"] > DEFAULT_CONSERVATIVE_A1_FREE_OCPUS
            or inv_summary["a1_ram_gib"] > DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB
        ):
            now_utc = datetime.now(timezone.utc)
            start_utc = (now_utc - timedelta(days=2)).strftime("%Y-%m-%d")
            end_utc = (now_utc + timedelta(days=1)).strftime("%Y-%m-%d")
            try:
                cap_ocpus, cap_ram_gib = detect_live_a1_always_free_cap(
                    runner,
                    infra.tenancy_ocid,
                    start_date_utc=start_utc,
                    end_date_utc=end_utc,
                    a1_uptime_hours=a1_uptime_hours,
                )
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"detect_live_a1_always_free_cap: {_redact_string(str(exc))}")
    else:
        inv_summary = _summarize_inventory(raw_inventory)

    compliance = probe_always_free_compliance(
        raw_inventory,
        detected_a1_free_ocpu_cap=cap_ocpus,
        detected_a1_free_ram_gib_cap=cap_ram_gib,
    )
    overall_ok = bool(compliance.compliant) and inventory_ok

    _emit_json(
        {
            "command": "audit-always-free",
            "ok": overall_ok,
            "dry_run": bool(args.dry_run),
            "cache_dir": cache_dir,
            "infra_manifest_path": infra_path,
            "infra_manifest_present": infra is not None,
            "a1_uptime_hours": a1_uptime_hours,
            "detected_a1_free_cap": {"ocpus": cap_ocpus, "ram_gib": cap_ram_gib},
            "inventory": inv_summary,
            "compliance": compliance,
            "gcp_burst": "off",
            "warnings": warnings,
        }
    )
    return 0 if overall_ok else 1


def _handle_teardown_paid(args: argparse.Namespace, cache_dir: Path) -> int:
    from lib.oci_control_plane import PHOENIX_ADS
    from lib.oci_lifecycle_guard import (
        DEFAULT_CONSERVATIVE_A1_FREE_OCPUS,
        DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB,
        render_anti_reclamation_systemd_units,
        run_day27_paid_teardown,
    )

    infra, infra_path, warnings = _load_optional_infra_manifest(cache_dir)
    if not args.dry_run and infra is None:
        _emit_error(f"Missing required OCI infra manifest for live teardown-paid: {infra_path}")
        return 2

    compartment_ocid = (
        infra.compartment_ocid
        if infra is not None
        else "ocid1.compartment.oc1..dryrunplaceholder"
    )
    tenancy_ocid = infra.tenancy_ocid if infra is not None else None
    ads = tuple(getattr(infra, "availability_domains", ())) or PHOENIX_ADS
    runner = _build_oci_runner(cache_dir, dry_run=bool(args.dry_run))
    report = run_day27_paid_teardown(
        runner,
        compartment_ocid=compartment_ocid,
        tenancy_ocid=tenancy_ocid,
        availability_domains=ads,
        mode=args.mode,
        detected_a1_free_ocpu_cap=DEFAULT_CONSERVATIVE_A1_FREE_OCPUS,
        detected_a1_free_ram_gib_cap=DEFAULT_CONSERVATIVE_A1_FREE_RAM_GIB,
        force_delete_undrained=bool(getattr(args, "force_delete_undrained", False)),
        dry_run=bool(args.dry_run),
        cache_dir=cache_dir,
        scan_tenancy_root=True,
    )

    anti_reclaim_units = (
        sorted(render_anti_reclamation_systemd_units().keys())
        if args.mode == "always-free-sentinel"
        else []
    )
    overall_ok = bool(report.ok)
    _emit_json(
        {
            "command": "teardown-paid",
            "ok": overall_ok,
            "dry_run": bool(args.dry_run),
            "mode": args.mode,
            "cache_dir": cache_dir,
            "infra_manifest_present": infra is not None,
            "scan_tenancy_root": True,
            "anti_reclamation_systemd_units": anti_reclaim_units,
            "teardown_report": report,
            "gcp_burst": "off",
            "warnings": warnings,
        }
    )
    return 0 if overall_ok else 1


def _handle_smoke_live(args: argparse.Namespace, cache_dir: Path, budget_usd: float) -> int:
    from lib.oci_smoke_runner import resolve_object_storage_config, run_oci_live_smoke_suite

    if not args.dry_run and args.confirm_oci_budget_usd is None:
        _emit_error("smoke-live requires explicit --confirm-oci-budget-usd <= 240.00")
        return 2

    infra, infra_path, warnings = _load_optional_infra_manifest(cache_dir)
    if not args.dry_run and infra is None:
        _emit_error(f"Missing required OCI infra manifest for live smoke-live: {infra_path}")
        return 2

    bucket, namespace = resolve_object_storage_config(
        cache_dir,
        bucket=str(getattr(args, "object_storage_bucket", "") or ""),
        namespace=str(getattr(args, "object_storage_namespace", "") or ""),
    )
    runner = _build_oci_runner(cache_dir, dry_run=bool(args.dry_run))
    keep_head = bool(getattr(args, "keep_head", True))
    skip_stage_s2 = bool(getattr(args, "skip_stage_s2", False))

    report = run_oci_live_smoke_suite(
        infra=infra,
        cache_dir=cache_dir,
        oci_runner=runner,
        remote=args.rclone_remote,
        object_storage_bucket=bucket,
        object_storage_namespace=namespace,
        keep_head=keep_head,
        skip_stage_s2=skip_stage_s2,
        dry_run=bool(args.dry_run),
        max_budget_usd=budget_usd,
    )
    _emit_json(
        {
            "command": "smoke-live",
            "ok": bool(report.ok),
            "dry_run": bool(args.dry_run),
            "cache_dir": cache_dir,
            "infra_manifest_present": infra is not None,
            "keep_head": keep_head,
            "skip_stage_s2": skip_stage_s2,
            "object_storage_bucket": bucket,
            "object_storage_namespace": namespace,
            "max_budget_usd": budget_usd,
            "gcp_burst": "off",
            "report": report,
            "warnings": warnings,
        }
    )
    return 0 if report.ok else 1


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint returning POSIX exit code (0=success, 2=usage/validation error)."""
    parser = build_parser()
    try:
        args = parser.parse_args(list(argv) if argv is not None else None)
    except SystemExit as exc:
        code = exc.code
        return int(code) if isinstance(code, int) else (0 if code is None else 2)

    try:
        cache_dir = Path(args.cache_dir)
        validate_media_backups_path(cache_dir)
        manifest_path = Path(args.manifest)
        if args.baseline_results_dir is not None:
            validate_media_backups_path(Path(args.baseline_results_dir))
        if args.engine_tag is not None:
            validate_engine_tag(args.engine_tag)
        if args.baseline_tag is not None:
            validate_engine_tag(args.baseline_tag)
        arms = parse_arms_csv(args.arms)
        validate_rclone_remote_name(args.rclone_remote)
        vardictrust_bin = validate_vardictrust_bin_path(args.vardictrust_bin)
        if args.confirm_oci_budget_usd is not None:
            budget_usd = parse_and_validate_budget_usd(args.confirm_oci_budget_usd)
        else:
            budget_usd = DEFAULT_OCI_BUDGET_CAP_USD
        if not (1 <= int(args.max_parallel_spot_workers) <= 32):
            raise ValueError(
                f"Invalid --max-parallel-spot-workers {args.max_parallel_spot_workers}; expected 1..32"
            )
    except (ValueError, PermissionError) as exc:
        _emit_error(str(exc))
        return 2

    cmd = args.command
    if cmd in {"plan", "bootstrap-p0", "run-phase1", "drain-loop", "run-rerun"} and not manifest_path.is_file():
        _emit_error(f"Manifest file does not exist: {manifest_path}")
        return 2

    try:
        if cmd == "status":
            return _handle_status(args, cache_dir, budget_usd)
        if cmd == "plan":
            return _handle_plan(args, cache_dir, manifest_path, budget_usd)
        if cmd == "bootstrap-a1":
            return _handle_bootstrap_a1(args, cache_dir)
        if cmd == "bootstrap-p0":
            return _handle_bootstrap_p0(args, cache_dir, manifest_path, budget_usd, vardictrust_bin)
        if cmd == "run-phase1":
            return _handle_run_phase1(args, cache_dir, manifest_path, budget_usd, arms, vardictrust_bin)
        if cmd == "run-global-plane2a":
            return _handle_run_global_plane2a(args, cache_dir)
        if cmd == "drain-loop":
            return _handle_drain_loop(args, cache_dir, manifest_path)
        if cmd == "cross-arch-verify":
            return _handle_cross_arch_verify(args, cache_dir)
        if cmd == "run-rerun":
            return _handle_run_rerun(args, cache_dir, manifest_path, budget_usd, arms, vardictrust_bin)
        if cmd == "audit-always-free":
            return _handle_audit_always_free(args, cache_dir)
        if cmd == "teardown-paid":
            return _handle_teardown_paid(args, cache_dir)
        if cmd == "smoke-live":
            return _handle_smoke_live(args, cache_dir, budget_usd)
        _emit_error(f"Unknown subcommand: {cmd}")
        return 2
    except (ValueError, PermissionError) as exc:
        _emit_error(str(exc))
        return 2
    except Exception as exc:  # noqa: BLE001
        _emit_error(f"{cmd} failed: {exc}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
