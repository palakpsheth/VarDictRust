#!/usr/bin/env python3
"""
OCI Control Plane, Live Infra Manifest Loader, Persistent Dual Spend/Egress Watchdog,
Hardened Subprocess OCI CLI Runner, and Safe Orphan Paid-Resource Reaper for the
VarDictRust clinical-v2-study.

Design invariants:
- Zero `import oci` SDK dependency: invokes `$STUDY_CACHE_DIR/oci-venv/bin/oci` via subprocess.
- Live `infra_manifest.json` schema (`public_subnet_ocid`, nested `budget.budget_ocid`,
  `ssh_private_key_path`/`ssh_public_key_path`, Phoenix Ubuntu 24.04 image OCID defaults)
  enforced under `chmod 0600`.
- Strict `$215/$303/$308` card-charge guardrails (max `$10.00` user-approved out-of-pocket above
  `$300` promo credit): `$215.00` spawn cutoff, `$303.00` hard Stage-1 compute budget
  cap, `8.5 TiB` monthly outbound egress ceiling (`< 10 TiB` Always Free), and monotonic
  persisted `ANCHOR` rows surviving process restarts.
- Safe orphan reaping: terminates `STOPPED` and expired paid VMs with
  `--preserve-boot-volume false --force`, enumerates per-AD boot volumes, block volumes,
  backups (`> 5`), and unattached Reserved Public IPs, and NEVER deletes unverified
  `vardictrust_role=staging` block volumes (downgrades `20 -> 0 VPU` only).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import dataclasses
import datetime
import fcntl
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
import time
from typing import Any, Callable, Collection, Mapping, Sequence, TypeVar

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import DEFAULT_CACHE_DIR, validate_media_backups_path  # noqa: E402
from lib.drive_archive import _parse_iso_epoch  # noqa: E402
from lib.modal_plane0_burst import redact_secret_text  # noqa: E402

# Paths (strictly under /mnt/media_backups/)
DEFAULT_OCI_CLI_BIN: Path = Path(DEFAULT_CACHE_DIR) / "oci-venv" / "bin" / "oci"
DEFAULT_OCI_CONFIG_FILE: Path = Path(DEFAULT_CACHE_DIR) / "xdg_config" / "oci" / "config"
DEFAULT_OCI_MANIFEST_PATH: Path = Path(DEFAULT_CACHE_DIR) / "xdg_config" / "oci" / "infra_manifest.json"
DEFAULT_OCI_SPEND_LEDGER_REL: str = "logs/oci_spend_ledger.jsonl"

# Hard trial budget & Always-Free egress ceilings ($0.00 card-charge guarantee)
MAX_OCI_BUDGET_USD: float = 303.00
STORAGE_EMERGENCY_PURGE_BUDGET_USD: float = 308.0
SPAWN_CUTOFF_OCI_USD: float = 215.00
OCI_BUDGET_ALERT_USD: float = 200.00
OCI_TRIAL_CREDIT_USD: float = 300.00
OCI_PROMO_START_UTC: str = "2026-12-17T00:00:00Z"
OCI_PROMO_EXPIRY_UTC: str = "2027-01-16T00:00:00Z"
OCI_ZERO_SPEND_HARD_DEADLINE_UTC: str = "2027-01-13T00:00:00Z"
POST_TERMINATION_USAGE_LAG_SEC: int = 16 * 3600
OCI_EMERGENCY_HALT_FLAG_REL: str = "logs/oci_emergency_halt.flag"
OCI_REAP_LOCK_REL: str = "logs/oci_reap.lock"
OCI_PHASE1_STATE_REL: str = "logs/oci_phase1_state.json"
MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES_GUARD: int = 9_000_000_000
MAX_OCI_MONTHLY_EGRESS_TIB: float = 8.5
MAX_OCI_MONTHLY_EGRESS_BYTES: int = int(MAX_OCI_MONTHLY_EGRESS_TIB * (1024**4))

# Verified us-phoenix-1 topology & pinned Canonical Ubuntu 24.04 image OCIDs
PHOENIX_ADS: tuple[str, ...] = ("JkfB:PHX-AD-1", "JkfB:PHX-AD-2", "JkfB:PHX-AD-3")
DEFAULT_PHOENIX_X86_64_IMAGE_OCID: str = (
    "ocid1.image.oc1.phx.aaaaaaaac4fywhiqjeemrjzi5sjyv6uuvcblywa5w3jefaym7bum52ugfzxq"
)
DEFAULT_PHOENIX_AARCH64_IMAGE_OCID: str = (
    "ocid1.image.oc1.phx.aaaaaaaazaq7x2lteh65i4y7mrffrx5j6njzukbzrqkpijhcngv7xaqsu3oq"
)

# Verified Oracle Block Volume SKU pricing (B91961 / B91962; conservative 720h/mo bound)
BLOCK_VOL_BASE_USD_PER_GB_MO: float = 0.0255
BLOCK_VOL_VPU_USD_PER_GB_MO: float = 0.0017
BLOCK_VOL_HOURS_PER_MONTH: float = 720.0
ALLOWED_BLOCK_VOLUME_VPUS: tuple[int, ...] = (0, 10, 20)

ALWAYS_FREE_COMPUTE_SHAPES: frozenset[str] = frozenset(
    {
        "VM.Standard.A1.Flex",
        "VM.Standard.E2.1.Micro",
    }
)
PROTECTED_DATA_VOLUME_ROLES: frozenset[str] = frozenset(
    {
        "staging",
        "drain",
        "p0_refs",
        "persistent",
    }
)
DEFAULT_PAID_VM_MAX_RUNTIME_SEC: float = 86400.0
DEFAULT_OCI_LIST_BATCH_MAX_WORKERS: int = 6
MAX_OCI_LIST_BATCH_WORKERS: int = 6

_DATE_PREFIX_RE = re.compile(r"^(\d{4}-\d{2}-\d{2})(?:$|T)")
_K = TypeVar("_K")


@dataclasses.dataclass(frozen=True)
class OciShapePricing:
    """Verified OCI us-phoenix-1 compute shape SKU rates and AD quotas."""

    shape: str
    arch: str
    ocpu_usd_hr: float
    mem_gb_usd_hr: float
    preemptible_multiplier: float
    supports_preemptible: bool
    ocpu_sku: str
    mem_sku: str
    max_ocpus_per_ad: int
    max_mem_gbs_per_ad: int
    is_always_free_eligible: bool = False


OCI_SHAPE_PRICING: dict[str, OciShapePricing] = {
    "VM.Standard.E5.Flex": OciShapePricing(
        shape="VM.Standard.E5.Flex",
        arch="x86_64",
        ocpu_usd_hr=0.030,
        mem_gb_usd_hr=0.002,
        preemptible_multiplier=0.5,
        supports_preemptible=True,
        ocpu_sku="B97384",
        mem_sku="B97385",
        max_ocpus_per_ad=83,
        max_mem_gbs_per_ad=1250,
    ),
    "VM.Standard.E3.Flex": OciShapePricing(
        shape="VM.Standard.E3.Flex",
        arch="x86_64",
        ocpu_usd_hr=0.025,
        mem_gb_usd_hr=0.0015,
        preemptible_multiplier=0.5,
        supports_preemptible=True,
        ocpu_sku="B92306",
        mem_sku="B92307",
        max_ocpus_per_ad=100,
        max_mem_gbs_per_ad=1666,
    ),
    "VM.Standard3.Flex": OciShapePricing(
        shape="VM.Standard3.Flex",
        arch="x86_64",
        ocpu_usd_hr=0.040,
        mem_gb_usd_hr=0.0015,
        preemptible_multiplier=0.5,
        supports_preemptible=True,
        ocpu_sku="B94176",
        mem_sku="B94177",
        max_ocpus_per_ad=62,
        max_mem_gbs_per_ad=1666,
    ),
    "VM.Standard.A2.Flex": OciShapePricing(
        shape="VM.Standard.A2.Flex",
        arch="aarch64",
        ocpu_usd_hr=0.014,
        mem_gb_usd_hr=0.002,
        preemptible_multiplier=0.5,
        supports_preemptible=True,
        ocpu_sku="B109529",
        mem_sku="B109530",
        max_ocpus_per_ad=178,
        max_mem_gbs_per_ad=1250,
    ),
    "VM.Standard.A1.Flex": OciShapePricing(
        shape="VM.Standard.A1.Flex",
        arch="aarch64",
        ocpu_usd_hr=0.010,
        mem_gb_usd_hr=0.0015,
        preemptible_multiplier=0.5,
        supports_preemptible=True,
        ocpu_sku="B93297",
        mem_sku="B93298",
        max_ocpus_per_ad=250,
        max_mem_gbs_per_ad=1666,
        is_always_free_eligible=True,
    ),
    "VM.Standard.E2.1.Micro": OciShapePricing(
        shape="VM.Standard.E2.1.Micro",
        arch="x86_64",
        ocpu_usd_hr=0.0,
        mem_gb_usd_hr=0.0,
        preemptible_multiplier=1.0,
        supports_preemptible=False,
        ocpu_sku="B91372",
        mem_sku="B91372",
        max_ocpus_per_ad=1,
        max_mem_gbs_per_ad=1,
        is_always_free_eligible=True,
    ),
}


@dataclasses.dataclass(frozen=True)
class OciInfraManifest:
    """Parsed live OCI infrastructure scaffold manifest (`infra_manifest.json`)."""

    tenancy_name: str
    tenancy_ocid: str
    user_ocid: str
    region: str
    availability_domains: tuple[str, ...]
    compartment_ocid: str
    vcn_ocid: str
    public_subnet_ocid: str
    budget_ocid: str
    ssh_private_key_path: Path
    ssh_public_key_path: Path
    x86_64_image_ocid: str = DEFAULT_PHOENIX_X86_64_IMAGE_OCID
    aarch64_image_ocid: str = DEFAULT_PHOENIX_AARCH64_IMAGE_OCID
    compartment_name: str = ""
    vcn_cidr: str = "10.42.0.0/16"
    public_subnet_cidr: str = "10.42.1.0/24"
    budget_amount_usd: float = OCI_BUDGET_ALERT_USD
    default_route_table_ocid: str = ""
    default_security_list_ocid: str = ""
    internet_gateway_ocid: str = ""
    manifest_path: Path | None = None
    raw: Mapping[str, Any] = dataclasses.field(default_factory=dict)


@dataclasses.dataclass(frozen=True)
class OciReapReport:
    """Structured audit receipt from `reap_orphan_paid_resources`."""

    terminated_vm_ocids: tuple[str, ...]
    downgraded_volume_ocids: tuple[str, ...]
    deleted_volume_ocids: tuple[str, ...]
    deleted_boot_volume_ocids: tuple[str, ...]
    deleted_backup_ocids: tuple[str, ...]
    deleted_public_ip_ocids: tuple[str, ...]
    skipped_protected_ocids: tuple[str, ...]
    warnings: tuple[str, ...] = ()


def _require_ocid(value: Any, field_name: str) -> str:
    text = str(value or "").strip()
    if not text.startswith("ocid1."):
        raise ValueError(f"Expected valid OCI OCID for {field_name}, got {text!r}")
    return text


def load_oci_infra_manifest(
    manifest_path: Path | str | None = None,
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    enforce_mode_0600: bool = True,
) -> OciInfraManifest:
    """
    Load and validate live `infra_manifest.json` (nested `budget.budget_ocid`,
    `public_subnet_ocid`, `ssh_private_key_path`, `ssh_public_key_path`, and pinned
    Phoenix Ubuntu 24.04 image OCID defaults) under strict `chmod 0600` checking.
    """
    if manifest_path is None:
        base_cache = validate_media_backups_path(cache_dir, label="oci_cache_dir")
        resolved = base_cache / "xdg_config" / "oci" / "infra_manifest.json"
    else:
        resolved = validate_media_backups_path(manifest_path, label="oci_infra_manifest")

    if not resolved.is_file():
        raise FileNotFoundError(f"OCI infra manifest not found: {resolved}")

    if enforce_mode_0600:
        mode = stat.S_IMODE(resolved.stat().st_mode)
        if mode & 0o077 != 0:
            raise PermissionError(
                f"OCI infra manifest must have mode 0600 (no group/other permissions), "
                f"got {oct(mode)}: {resolved}"
            )

    raw = json.loads(resolved.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ValueError(f"OCI infra manifest must be a JSON object: {resolved}")

    budget_obj = raw.get("budget")
    if isinstance(budget_obj, Mapping):
        raw_budget_ocid = budget_obj.get("budget_ocid")
        raw_budget_amt = budget_obj.get("amount_usd", OCI_BUDGET_ALERT_USD)
    else:
        raw_budget_ocid = raw.get("budget_ocid")
        raw_budget_amt = raw.get("budget_amount_usd", OCI_BUDGET_ALERT_USD)

    raw_ads = raw.get("availability_domains")
    if not isinstance(raw_ads, list) or not raw_ads:
        raise ValueError("OCI infra manifest requires non-empty availability_domains list")
    ads = tuple(str(a).strip() for a in raw_ads if str(a).strip())
    if not ads:
        raise ValueError("OCI infra manifest availability_domains contains no valid AD names")

    region = str(raw.get("region") or "").strip()
    if not region:
        raise ValueError("OCI infra manifest missing region")

    ssh_priv_raw = str(raw.get("ssh_private_key_path") or "").strip()
    ssh_pub_raw = str(raw.get("ssh_public_key_path") or "").strip()
    if not ssh_priv_raw or not ssh_pub_raw:
        raise ValueError("OCI infra manifest requires ssh_private_key_path and ssh_public_key_path")
    ssh_priv = validate_media_backups_path(ssh_priv_raw, label="ssh_private_key_path")
    ssh_pub = validate_media_backups_path(ssh_pub_raw, label="ssh_public_key_path")

    x86_img = str(raw.get("x86_64_image_ocid") or "").strip() or DEFAULT_PHOENIX_X86_64_IMAGE_OCID
    arm_img = str(raw.get("aarch64_image_ocid") or "").strip() or DEFAULT_PHOENIX_AARCH64_IMAGE_OCID

    return OciInfraManifest(
        tenancy_name=str(raw.get("tenancy_name") or "").strip(),
        tenancy_ocid=_require_ocid(raw.get("tenancy_ocid"), "tenancy_ocid"),
        user_ocid=_require_ocid(raw.get("user_ocid"), "user_ocid"),
        region=region,
        availability_domains=ads,
        compartment_ocid=_require_ocid(raw.get("compartment_ocid"), "compartment_ocid"),
        vcn_ocid=_require_ocid(raw.get("vcn_ocid"), "vcn_ocid"),
        public_subnet_ocid=_require_ocid(raw.get("public_subnet_ocid"), "public_subnet_ocid"),
        budget_ocid=_require_ocid(raw_budget_ocid, "budget.budget_ocid"),
        ssh_private_key_path=ssh_priv,
        ssh_public_key_path=ssh_pub,
        x86_64_image_ocid=_require_ocid(x86_img, "x86_64_image_ocid"),
        aarch64_image_ocid=_require_ocid(arm_img, "aarch64_image_ocid"),
        compartment_name=str(raw.get("compartment_name") or "").strip(),
        vcn_cidr=str(raw.get("vcn_cidr") or "10.42.0.0/16").strip(),
        public_subnet_cidr=str(raw.get("public_subnet_cidr") or "10.42.1.0/24").strip(),
        budget_amount_usd=float(raw_budget_amt),
        default_route_table_ocid=str(raw.get("default_route_table_ocid") or "").strip(),
        default_security_list_ocid=str(raw.get("default_security_list_ocid") or "").strip(),
        internet_gateway_ocid=str(raw.get("internet_gateway_ocid") or "").strip(),
        manifest_path=resolved,
        raw=dict(raw),
    )


def compute_block_volume_cost_usd(
    size_gbs: float,
    vpus_per_gb: int,
    duration_hours: float,
) -> float:
    """
    Compute OCI Block Volume cost using verified Oracle SKU rates
    (`$0.0255/GB-mo` base + `$0.0017/VPU/GB-mo`) over a conservative `720h/mo` bound.
    """
    sz = float(size_gbs)
    dur = float(duration_hours)
    if isinstance(vpus_per_gb, bool) or not isinstance(vpus_per_gb, int):
        raise ValueError(f"vpus_per_gb must be an int, got {vpus_per_gb!r}")
    if sz < 0.0:
        raise ValueError(f"size_gbs must be >= 0, got {sz}")
    if vpus_per_gb < 0 or vpus_per_gb > 120:
        raise ValueError(f"vpus_per_gb must be in [0, 120], got {vpus_per_gb}")
    if dur < 0.0:
        raise ValueError(f"duration_hours must be >= 0, got {dur}")
    rate_per_gb_mo = BLOCK_VOL_BASE_USD_PER_GB_MO + (float(vpus_per_gb) * BLOCK_VOL_VPU_USD_PER_GB_MO)
    return round(sz * rate_per_gb_mo * (dur / BLOCK_VOL_HOURS_PER_MONTH), 6)


def compute_vm_hourly_usd(
    shape: str,
    ocpus: float,
    memory_gbs: float,
    *,
    preemptible: bool = True,
    boot_volume_gb: float = 50.0,
    bill_boot_volume: bool = True,
    always_free_a1_ocpus: float = 2.0,
    always_free_a1_ram_gbs: float = 12.0,
) -> float:
    """
    Compute verified OCI us-phoenix-1 VM hourly cost (including optional 10-VPU boot volume
    once the regional 200 GB Always-Free block pool is exceeded).
    """
    spec = OCI_SHAPE_PRICING.get(shape)
    if spec is None:
        raise ValueError(f"Unknown OCI compute shape: {shape!r}; supported: {sorted(OCI_SHAPE_PRICING)}")
    oc = float(ocpus)
    mem = float(memory_gbs)
    boot_gb = float(boot_volume_gb)
    if oc < 0.0 or mem < 0.0 or boot_gb < 0.0:
        raise ValueError(f"ocpus/memory_gbs/boot_volume_gb must be >= 0, got ({oc}, {mem}, {boot_gb})")

    if shape == "VM.Standard.A1.Flex":
        billable_oc = max(0.0, oc - max(0.0, float(always_free_a1_ocpus)))
        billable_mem = max(0.0, mem - max(0.0, float(always_free_a1_ram_gbs)))
    else:
        billable_oc = oc
        billable_mem = mem

    mult = spec.preemptible_multiplier if (preemptible and spec.supports_preemptible) else 1.0
    vm_hr = ((billable_oc * spec.ocpu_usd_hr) + (billable_mem * spec.mem_gb_usd_hr)) * mult

    if bill_boot_volume and boot_gb > 0.0:
        vm_hr += compute_block_volume_cost_usd(boot_gb, 10, 1.0)

    return round(vm_hr, 6)


class OciSpendLedger:
    """
    Flock+fsync append-only JSONL ledger tracking OCI trial spend, persisted Usage-API
    anchors (`ANCHOR` rows surviving process restarts), and monthly outbound egress
    strictly beneath `$215` spawn cutoff, `$303` hard cap, and `8.5 TiB` egress guard.
    """

    def __init__(
        self,
        ledger_path: Path | str,
        *,
        max_budget_usd: float = MAX_OCI_BUDGET_USD,
        spawn_cutoff_usd: float = SPAWN_CUTOFF_OCI_USD,
        max_monthly_egress_bytes: int = MAX_OCI_MONTHLY_EGRESS_BYTES,
    ) -> None:
        self.ledger_path = validate_media_backups_path(ledger_path, label="oci_spend_ledger_path")
        self.lock_path = self.ledger_path.with_suffix(self.ledger_path.suffix + ".lock")
        max_b = float(max_budget_usd)
        cutoff = float(spawn_cutoff_usd)
        max_eg = int(max_monthly_egress_bytes)
        if max_b <= 0.0 or max_b > MAX_OCI_BUDGET_USD:
            raise ValueError(
                f"max_budget_usd must be in (0, {MAX_OCI_BUDGET_USD}], got {max_b}"
            )
        if cutoff <= 0.0 or cutoff > MAX_OCI_BUDGET_USD:
            raise ValueError(
                f"spawn_cutoff_usd must be in (0, {MAX_OCI_BUDGET_USD}], got {cutoff}"
            )
        if max_eg < 0 or max_eg > MAX_OCI_MONTHLY_EGRESS_BYTES:
            raise ValueError(
                f"max_monthly_egress_bytes must be in [0, {MAX_OCI_MONTHLY_EGRESS_BYTES}], got {max_eg}"
            )
        self.max_budget_usd = max_b
        self.spawn_cutoff_usd = min(cutoff, max_b)
        self.max_monthly_egress_bytes = max_eg

    @contextlib.contextmanager
    def _flock(self, *, shared: bool = False):
        self.lock_path.parent.mkdir(parents=True, exist_ok=True)
        fd = os.open(str(self.lock_path), os.O_CREAT | os.O_RDWR, 0o600)
        try:
            fcntl.flock(fd, fcntl.LOCK_SH if shared else fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)

    def _load_unlocked(self) -> list[dict[str, Any]]:
        if not self.ledger_path.is_file():
            return []
        rows: list[dict[str, Any]] = []
        with open(self.ledger_path, "r", encoding="utf-8") as fh:
            for ln in fh:
                s = ln.strip()
                if not s:
                    continue
                try:
                    rec = json.loads(s)
                except ValueError:
                    continue
                if isinstance(rec, dict):
                    rows.append(rec)
        return rows

    def _append_unlocked(self, rec: Mapping[str, Any]) -> None:
        self.ledger_path.parent.mkdir(parents=True, exist_ok=True)
        with open(self.ledger_path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(dict(rec), sort_keys=True) + "\n")
            fh.flush()
            os.fsync(fh.fileno())

    @staticmethod
    def _summarize_rows(
        rows: Sequence[Mapping[str, Any]],
        *,
        now_epoch: float | None = None,
    ) -> tuple[float, float, float, int]:
        """
        Return `(effective_spent_usd, cum_estimated_usd, cum_conservative_usd, cum_egress_bytes)`.

        Reconciles per-`resource_id` upfront `conservative_usd` via `max(upfront, actual)` so
        post-termination reconciliation never 2x double-counts upfront reservations, while
        maintaining a monotonic 16-hour (`POST_TERMINATION_USAGE_LAG_SEC`) post-termination
        Usage-API lag floor across `usage_anchor_at_term_usd + active_window_reconciled + active_unreconciled`.
        """
        cum_estimated = 0.0
        cum_conservative = 0.0
        cum_egress = 0
        last_anchor_usd: float | None = None
        last_anchor_conservative_base = 0.0
        persisted_floor_usd = 0.0

        booked_est_by_rid: dict[str, float] = {}
        booked_cons_by_rid: dict[str, float] = {}
        reconciled_rids: dict[str, tuple[float, float, float]] = {}
        unreconciled_spend_rows: list[tuple[str, float, float]] = []

        for row in rows:
            rtype = str(row.get("row_type") or "SPEND").upper()
            if rtype == "ANCHOR":
                try:
                    anch_val = float(row.get("anchored_usd", 0.0))
                except (TypeError, ValueError):
                    continue
                if anch_val >= 0.0:
                    prev_eff = (
                        max(
                            cum_conservative,
                            persisted_floor_usd,
                            last_anchor_usd + max(0.0, cum_conservative - last_anchor_conservative_base),
                        )
                        if last_anchor_usd is not None
                        else max(cum_conservative, persisted_floor_usd)
                    )
                    last_anchor_usd = max(anch_val, prev_eff)
                    last_anchor_conservative_base = cum_conservative
                    persisted_floor_usd = max(persisted_floor_usd, last_anchor_usd)
            elif rtype == "EGRESS":
                try:
                    eg = int(row.get("egress_bytes", 0))
                except (TypeError, ValueError):
                    eg = 0
                if eg > 0:
                    cum_egress += eg
            elif rtype == "RECONCILE":
                rid = str(row.get("resource_id") or "").strip()
                try:
                    actual = max(0.0, float(row.get("actual_accrued_usd", 0.0)))
                except (TypeError, ValueError):
                    actual = 0.0
                try:
                    raw_term = row.get("terminated_epoch")
                    t_term = float(raw_term if raw_term is not None else row.get("timestamp", 0.0))
                except (TypeError, ValueError):
                    t_term = 0.0
                try:
                    anch_at_term = max(0.0, float(row.get("usage_anchor_at_term_usd", 0.0)))
                except (TypeError, ValueError):
                    anch_at_term = 0.0
                try:
                    row_floor = max(0.0, float(row.get("effective_floor_usd", 0.0)))
                except (TypeError, ValueError):
                    row_floor = 0.0

                if rid:
                    prev_est = booked_est_by_rid.get(rid, 0.0)
                    new_est = max(prev_est, actual)
                    booked_est_by_rid[rid] = new_est
                    cum_estimated += new_est - prev_est

                    prev_cons = booked_cons_by_rid.get(rid, 0.0)
                    new_cons = max(prev_cons, actual)
                    booked_cons_by_rid[rid] = new_cons
                    cum_conservative += new_cons - prev_cons

                    prev_rec = reconciled_rids.get(rid)
                    if prev_rec is not None:
                        reconciled_rids[rid] = (
                            new_cons,
                            max(prev_rec[1], t_term),
                            max(prev_rec[2], anch_at_term),
                        )
                    else:
                        reconciled_rids[rid] = (new_cons, t_term, anch_at_term)
                else:
                    cum_estimated += actual
                    cum_conservative += actual

                persisted_floor_usd = max(persisted_floor_usd, row_floor)
                try:
                    eg = int(row.get("egress_bytes", 0))
                except (TypeError, ValueError):
                    eg = 0
                if eg > 0:
                    cum_egress += eg
            else:
                try:
                    est = float(row.get("estimated_usd", 0.0))
                    cons = float(row.get("conservative_usd", est))
                except (TypeError, ValueError):
                    est, cons = 0.0, 0.0
                est = max(0.0, est)
                cons = max(0.0, cons)
                rid = str(row.get("resource_id") or "").strip()
                try:
                    row_ts = float(row.get("timestamp") or 0.0)
                except (TypeError, ValueError):
                    row_ts = 0.0
                if rid:
                    booked_est_by_rid[rid] = booked_est_by_rid.get(rid, 0.0) + est
                    booked_cons_by_rid[rid] = booked_cons_by_rid.get(rid, 0.0) + cons
                    if cons > 0.0:
                        unreconciled_spend_rows.append((rid, row_ts, cons))
                if est > 0.0:
                    cum_estimated += est
                if cons > 0.0:
                    cum_conservative += cons
                try:
                    eg = int(row.get("egress_bytes", 0))
                except (TypeError, ValueError):
                    eg = 0
                if eg > 0:
                    cum_egress += eg

        if last_anchor_usd is not None:
            delta_after_anchor = max(0.0, cum_conservative - last_anchor_conservative_base)
            effective = max(cum_conservative, persisted_floor_usd, last_anchor_usd + delta_after_anchor)
        else:
            effective = max(cum_conservative, persisted_floor_usd)

        if reconciled_rids:
            eval_now = time.time() if now_epoch is None else float(now_epoch)
            lag_sec = float(POST_TERMINATION_USAGE_LAG_SEC)
            active_lag_recs = [
                (rid, r_cons, r_term, r_anch)
                for rid, (r_cons, r_term, r_anch) in reconciled_rids.items()
                if 0.0 <= (eval_now - r_term) < lag_sec
            ]
            for _k_rid, _k_cons, k_term, k_anch in active_lag_recs:
                window_reconciled_sum = sum(
                    r_cons
                    for _j_rid, r_cons, j_term, _j_anch in active_lag_recs
                    if j_term >= k_term
                )
                active_unreconciled_after_k = sum(
                    s_cons
                    for s_rid, s_ts, s_cons in unreconciled_spend_rows
                    if s_rid not in reconciled_rids and s_ts >= k_term
                )
                effective = max(effective, k_anch + window_reconciled_sum + active_unreconciled_after_k)

        return (
            round(effective, 6),
            round(cum_estimated, 6),
            round(cum_conservative, 6),
            cum_egress,
        )

    def load_entries(self) -> list[dict[str, Any]]:
        with self._flock(shared=True):
            return self._load_unlocked()

    def record(
        self,
        *,
        phase: str,
        resource_id: str,
        shape_or_sku: str,
        status: str,
        elapsed_sec: float,
        estimated_usd: float,
        conservative_usd: float,
        egress_bytes: int = 0,
        boot_volume_gb: float = 0.0,
        note: str = "",
        now_epoch: float | None = None,
    ) -> dict[str, Any]:
        ts = time.time() if now_epoch is None else float(now_epoch)
        est = max(0.0, float(estimated_usd))
        cons = max(est, float(conservative_usd))
        rec = {
            "row_type": "SPEND",
            "timestamp": ts,
            "iso_utc": datetime.datetime.fromtimestamp(ts, tz=datetime.timezone.utc).isoformat(),
            "phase": str(phase),
            "resource_id": str(resource_id),
            "shape_or_sku": str(shape_or_sku),
            "status": str(status),
            "elapsed_sec": round(max(0.0, float(elapsed_sec)), 2),
            "estimated_usd": round(est, 6),
            "conservative_usd": round(cons, 6),
            "egress_bytes": max(0, int(egress_bytes)),
            "boot_volume_gb": round(max(0.0, float(boot_volume_gb)), 2),
            "note": str(note)[:300],
        }
        with self._flock(shared=False):
            self._append_unlocked(rec)
        return rec

    def reconcile_terminated_resource(
        self,
        resource_id: str,
        *,
        actual_accrued_usd: float,
        terminated_epoch: float | None = None,
        usage_anchor_at_term_usd: float = 0.0,
        note: str = "",
    ) -> float:
        """
        Reconcile a terminated resource's upfront `conservative_usd` reservation against its
        measured `actual_accrued_usd` via `max(upfront, actual)` (zero 2x double-counting), and
        anchor a 16-hour post-termination Usage-API lag floor on `usage_anchor_at_term_usd`.
        """
        rid = str(resource_id or "").strip()
        if not rid:
            raise ValueError("resource_id must be a non-empty string")
        actual = float(actual_accrued_usd)
        anch_term = float(usage_anchor_at_term_usd)
        if actual < 0.0:
            raise ValueError(f"actual_accrued_usd must be >= 0, got {actual}")
        if anch_term < 0.0:
            raise ValueError(f"usage_anchor_at_term_usd must be >= 0, got {anch_term}")
        ts = time.time() if terminated_epoch is None else float(terminated_epoch)
        iso_utc = datetime.datetime.fromtimestamp(ts, tz=datetime.timezone.utc).isoformat()
        with self._flock(shared=False):
            rows = self._load_unlocked()
            provisional = {
                "row_type": "RECONCILE",
                "timestamp": ts,
                "iso_utc": iso_utc,
                "resource_id": rid,
                "actual_accrued_usd": round(actual, 6),
                "terminated_epoch": ts,
                "usage_anchor_at_term_usd": round(anch_term, 6),
                "effective_floor_usd": 0.0,
                "note": str(note)[:300],
            }
            eff_now, _, _, _ = self._summarize_rows([*rows, provisional], now_epoch=ts)
            provisional["effective_floor_usd"] = eff_now
            self._append_unlocked(provisional)
            return eff_now

    def anchor_oci_usage_spend(
        self,
        live_usage_usd: float | None,
        *,
        note: str = "",
        now_epoch: float | None = None,
    ) -> float:
        """
        Persist an atomic `ANCHOR` row pinning effective spend to `max(live_usage_usd, current_effective_usd)`
        so billing lag never moves spend backward and anchors survive restarts.
        """
        if live_usage_usd is not None and float(live_usage_usd) < 0.0:
            raise ValueError(f"live_usage_usd must be >= 0 or None, got {live_usage_usd}")
        ts = time.time() if now_epoch is None else float(now_epoch)
        with self._flock(shared=False):
            rows = self._load_unlocked()
            cur_eff, cum_est, cum_cons, _ = self._summarize_rows(rows, now_epoch=ts)
            if live_usage_usd is None:
                return cur_eff
            observed = float(live_usage_usd)
            new_anchor = round(max(observed, cur_eff), 6)
            anchor_rec = {
                "row_type": "ANCHOR",
                "timestamp": ts,
                "iso_utc": datetime.datetime.fromtimestamp(ts, tz=datetime.timezone.utc).isoformat(),
                "observed_usage_usd": round(observed, 6),
                "anchored_usd": new_anchor,
                "estimated_base_usd": cum_est,
                "conservative_base_usd": cum_cons,
                "note": str(note)[:300],
            }
            self._append_unlocked(anchor_rec)
            return new_anchor

    def record_outbound_egress(
        self,
        bytes_out: int,
        *,
        resource_id: str,
        note: str = "",
        now_epoch: float | None = None,
    ) -> int:
        b_out = int(bytes_out)
        if b_out < 0:
            raise ValueError(f"bytes_out must be >= 0, got {b_out}")
        ts = time.time() if now_epoch is None else float(now_epoch)
        rec = {
            "row_type": "EGRESS",
            "timestamp": ts,
            "iso_utc": datetime.datetime.fromtimestamp(ts, tz=datetime.timezone.utc).isoformat(),
            "resource_id": str(resource_id),
            "egress_bytes": b_out,
            "note": str(note)[:300],
        }
        with self._flock(shared=False):
            self._append_unlocked(rec)
            rows = self._load_unlocked()
            _, _, _, cum_egress = self._summarize_rows(rows, now_epoch=ts)
            return cum_egress

    def effective_spent_usd(self, now_epoch: float | None = None) -> float:
        with self._flock(shared=True):
            eff, _, _, _ = self._summarize_rows(self._load_unlocked(), now_epoch=now_epoch)
            return eff

    def cumulative_estimated_usd(self) -> float:
        with self._flock(shared=True):
            _, est, _, _ = self._summarize_rows(self._load_unlocked())
            return est

    def cumulative_conservative_usd(self) -> float:
        with self._flock(shared=True):
            _, _, cons, _ = self._summarize_rows(self._load_unlocked())
            return cons

    def cumulative_egress_bytes(self) -> int:
        with self._flock(shared=True):
            _, _, _, eg = self._summarize_rows(self._load_unlocked())
            return eg

    def remaining_spawn_budget_usd(self, now_epoch: float | None = None) -> float:
        return round(max(0.0, self.max_budget_usd - self.effective_spent_usd(now_epoch=now_epoch)), 6)

    def remaining_egress_bytes(self) -> int:
        return max(0, self.max_monthly_egress_bytes - self.cumulative_egress_bytes())

    def can_spawn(
        self,
        next_est_usd: float,
        active_in_flight_max_usd: float = 0.0,
        next_egress_bytes: int = 0,
        *,
        now_epoch: float | None = None,
    ) -> bool:
        with self._flock(shared=True):
            spent, _, _, egress = self._summarize_rows(self._load_unlocked(), now_epoch=now_epoch)
        if (egress + max(0, int(next_egress_bytes))) > self.max_monthly_egress_bytes:
            return False
        if spent >= self.spawn_cutoff_usd:
            return False
        projected = spent + max(0.0, float(active_in_flight_max_usd)) + max(0.0, float(next_est_usd))
        return projected <= self.max_budget_usd

    def summary(self, *, now_epoch: float | None = None) -> dict[str, Any]:
        with self._flock(shared=True):
            eff, est, cons, eg = self._summarize_rows(self._load_unlocked(), now_epoch=now_epoch)
        return {
            "ledger_path": str(self.ledger_path),
            "effective_spent_usd": eff,
            "cumulative_estimated_usd": est,
            "cumulative_conservative_usd": cons,
            "max_budget_usd": self.max_budget_usd,
            "spawn_cutoff_usd": self.spawn_cutoff_usd,
            "cumulative_egress_bytes": eg,
            "max_monthly_egress_bytes": self.max_monthly_egress_bytes,
            "can_spawn_zero_est": (eff < self.spawn_cutoff_usd and eg <= self.max_monthly_egress_bytes),
        }


def _normalize_utc_midnight_iso(date_text: str) -> tuple[datetime.date, str]:
    raw = str(date_text or "").strip()
    m = _DATE_PREFIX_RE.match(raw)
    if not m:
        raise ValueError(f"Expected ISO-8601 date YYYY-MM-DD[T...], got {date_text!r}")
    day = datetime.date.fromisoformat(m.group(1))
    return day, f"{day.isoformat()}T00:00:00Z"


class OciCliRunner:
    """
    Hardened subprocess wrapper around `$STUDY_CACHE_DIR/oci-venv/bin/oci` (zero `import oci`).
    Normalizes empty 0-row stdout (`""`) to `{"data": []}` and formats `usage-api` queries
    strictly at UTC midnight (`T00:00:00Z`) with `--tenant-id`, `--granularity DAILY`, and
    `--query-type COST`.
    """

    def __init__(
        self,
        oci_bin: Path | str | None = None,
        *,
        config_file: Path | str | None = None,
        profile: str = "DEFAULT",
        dry_run: bool = False,
        auth: str | None = None,
        subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    ) -> None:
        self.oci_bin = Path(oci_bin) if oci_bin is not None else DEFAULT_OCI_CLI_BIN
        if config_file is not None:
            self.config_file: Path | None = validate_media_backups_path(config_file, label="oci_config_file")
        elif auth is None:
            self.config_file = DEFAULT_OCI_CONFIG_FILE
        else:
            self.config_file = None
        self.profile = str(profile or "DEFAULT")
        self.dry_run = bool(dry_run)
        self.auth = str(auth).strip() if auth else None
        self._subprocess_runner = subprocess_runner

    def build_command(self, args: Sequence[str], *, no_retry: bool = False) -> list[str]:
        arg_list = [str(a) for a in args]
        cmd: list[str] = [str(self.oci_bin)]
        if no_retry and "--no-retry" not in arg_list:
            cmd.append("--no-retry")
        has_auth = "--auth" in arg_list
        has_cfg = "--config-file" in arg_list
        has_prof = "--profile" in arg_list
        if self.auth and not has_auth:
            cmd.extend(["--auth", self.auth])
        elif self.config_file is not None and not has_auth and not has_cfg:
            cmd.extend(["--config-file", str(self.config_file)])
            if self.profile and not has_prof:
                cmd.extend(["--profile", self.profile])
        cmd.extend(arg_list)
        return cmd

    def run_json(
        self,
        args: Sequence[str],
        *,
        timeout_sec: float = 120.0,
        no_retry: bool = False,
    ) -> dict[str, Any]:
        cmd = self.build_command(args, no_retry=no_retry)
        if self.dry_run:
            return {"dry_run": True, "cmd": cmd, "data": []}
        try:
            res = self._subprocess_runner(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=float(timeout_sec),
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise RuntimeError(
                f"OCI CLI invocation error for {' '.join(str(a) for a in args[:4])}: {redact_secret_text(str(exc))}"
            ) from exc

        if res.returncode != 0:
            raw_err = (res.stderr or "").strip()
            if len(raw_err) > 750:
                raw_err = f"{raw_err[:420]} ... {raw_err[-320:]}"
            err_snip = redact_secret_text(raw_err)
            raise RuntimeError(
                f"OCI CLI failed (rc={res.returncode}) for {' '.join(str(a) for a in args[:4])}: {err_snip}"
            )

        out_text = (res.stdout or "").strip()
        if not out_text:
            return {"data": []}
        try:
            parsed = json.loads(out_text)
        except ValueError as exc:
            raise RuntimeError(
                f"OCI CLI returned non-JSON stdout for {' '.join(str(a) for a in args[:4])}: "
                f"{redact_secret_text(out_text[:200])}"
            ) from exc

        if isinstance(parsed, dict):
            return parsed
        return {"data": parsed}

    def query_live_usage_usd(
        self,
        tenancy_ocid: str,
        start_date_utc: str,
        end_date_utc: str,
        *,
        sku_part_numbers: Sequence[str] | None = None,
        timeout_sec: float = 120.0,
    ) -> float | None:
        """
        Query live OCI Usage API costs between UTC-midnight bounds (`T00:00:00Z`) using
        `--tenant-id`, `--granularity DAILY`, and `--query-type COST`.
        """
        tenancy = _require_ocid(tenancy_ocid, "tenancy_ocid")
        start_day, start_iso = _normalize_utc_midnight_iso(start_date_utc)
        end_day, end_iso = _normalize_utc_midnight_iso(end_date_utc)
        if end_day < start_day:
            raise ValueError(f"end_date_utc ({end_day}) must be >= start_date_utc ({start_day})")

        args: list[str] = [
            "usage-api",
            "usage-summary",
            "request-summarized-usages",
            "--tenant-id",
            tenancy,
            "--time-usage-started",
            start_iso,
            "--time-usage-ended",
            end_iso,
            "--granularity",
            "DAILY",
            "--query-type",
            "COST",
        ]
        sku_set: set[str] | None = None
        if sku_part_numbers:
            cleaned_skus = [str(s).strip() for s in sku_part_numbers if str(s).strip()]
            if cleaned_skus:
                sku_set = set(cleaned_skus)
                filter_doc = {
                    "operator": "OR",
                    "dimensions": [{"key": "skuPartNumber", "value": s} for s in cleaned_skus],
                }
                args.extend(
                    [
                        "--group-by",
                        json.dumps(["skuPartNumber"]),
                        "--filter",
                        json.dumps(filter_doc),
                    ]
                )

        resp = self.run_json(args, timeout_sec=timeout_sec)
        if resp.get("dry_run") is True:
            return None

        data = resp.get("data")
        if isinstance(data, Mapping):
            raw_items = data.get("items")
            items = raw_items if isinstance(raw_items, list) else []
        elif isinstance(data, list):
            items = data
        else:
            return None

        total = 0.0
        for row in items:
            if not isinstance(row, Mapping):
                continue
            if sku_set is not None:
                row_sku = row.get("sku-part-number") or row.get("skuPartNumber")
                if row_sku is not None and str(row_sku).strip() not in sku_set:
                    continue
            amt = row.get("computed-amount")
            if amt is None:
                amt = row.get("computedAmount")
            if amt is not None:
                try:
                    total += float(amt)
                except (TypeError, ValueError):
                    continue
        return round(total, 6)


def scale_block_volume_vpu(
    runner: OciCliRunner,
    volume_ocid: str,
    vpus_per_gb: int,
    *,
    wait_if_provisioning_sec: float = 600.0,
    poll_sec: float = 5.0,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    """Scale an OCI Block Volume's elastic performance tier (`0`, `10`, or `20` VPU/GB)."""
    vol_id = _require_ocid(volume_ocid, "volume_ocid")
    if isinstance(vpus_per_gb, bool) or not isinstance(vpus_per_gb, int) or vpus_per_gb not in ALLOWED_BLOCK_VOLUME_VPUS:
        raise ValueError(
            f"Unsupported OCI block volume vpus_per_gb={vpus_per_gb!r}; allowed: {ALLOWED_BLOCK_VOLUME_VPUS}"
        )
    update_args = [
        "bv",
        "volume",
        "update",
        "--volume-id",
        vol_id,
        "--vpus-per-gb",
        str(vpus_per_gb),
        "--force",
    ]
    try:
        return runner.run_json(update_args)
    except RuntimeError as exc:
        err_u = str(exc).upper()
        if getattr(runner, "dry_run", False) or not ("PROVISIONING" in err_u and "CONFLICT" in err_u):
            raise
        deadline = monotonic_fn() + float(wait_if_provisioning_sec)
        while monotonic_fn() <= deadline:
            get_resp = runner.run_json(["bv", "volume", "get", "--volume-id", vol_id])
            data = get_resp.get("data") if isinstance(get_resp, Mapping) else None
            if not isinstance(data, Mapping):
                data = {}
            lc = str(data.get("lifecycle-state") or "").strip().upper()
            if lc in ("", "AVAILABLE"):
                raw_vpu = data.get("vpus-per-gb")
                if raw_vpu is not None and not isinstance(raw_vpu, bool):
                    try:
                        if int(raw_vpu) == vpus_per_gb:
                            return get_resp
                    except (TypeError, ValueError):
                        pass
                return runner.run_json(update_args)
            sleep_fn(float(poll_sec))
        raise RuntimeError(
            f"Block volume {vol_id} remained in PROVISIONING beyond {wait_if_provisioning_sec}s "
            f"during VPU update to {vpus_per_gb}"
        ) from exc


def _as_list(resp: Mapping[str, Any] | None) -> list[dict[str, Any]]:
    if not isinstance(resp, Mapping):
        return []
    data = resp.get("data")
    if not isinstance(data, list):
        return []
    return [row for row in data if isinstance(row, dict)]


def _should_parallelize_runner(runner: Any, parallel: bool | None = None) -> bool:
    """
    Return True iff read-only OCI CLI list queries should run concurrently:
    - Explicit `parallel=True` or `parallel=False` takes precedence.
    - When `parallel is None`, parallelize ONLY against an unmodified live `OciCliRunner`
      (`isinstance(runner, OciCliRunner)`, unmodified `run_json`, `not runner.dry_run`,
      and `runner._subprocess_runner is subprocess.run`). Mock, fake, subclass, and
      dry-run runners default to sequential execution.
    """
    if parallel is not None:
        return bool(parallel)
    return (
        isinstance(runner, OciCliRunner)
        and type(runner).run_json is OciCliRunner.run_json
        and "run_json" not in getattr(runner, "__dict__", {})
        and not runner.dry_run
        and runner._subprocess_runner is subprocess.run
    )


def _run_json_batch(
    runner: OciCliRunner,
    specs: Sequence[tuple[_K, Sequence[str]]],
    max_workers: int = DEFAULT_OCI_LIST_BATCH_MAX_WORKERS,
    parallel: bool | None = None,
    *,
    tolerate_runtime_error_keys: Collection[_K] = (),
) -> dict[_K, dict[str, Any]]:
    """
    Execute independent read-only `runner.run_json(args)` calls and return results
    mapped in exact deterministic `specs` order.

    Uses `concurrent.futures.ThreadPoolExecutor` bounded to `1 <= workers <= 6` ONLY when
    `_should_parallelize_runner(runner, parallel)` is True and `len(specs) > 1`.
    Propagates any worker exception fail-closed, except `RuntimeError` on keys explicitly
    listed in `tolerate_runtime_error_keys` (which return `{}` matching legacy secondary probes).
    """
    if isinstance(max_workers, bool) or not isinstance(max_workers, int) or max_workers < 1:
        raise ValueError(f"max_workers must be an int >= 1, got {max_workers!r}")
    spec_list = [(key, [str(a) for a in args]) for key, args in specs]
    if not spec_list:
        return {}

    seen_keys: set[_K] = set()
    for key, _ in spec_list:
        if key in seen_keys:
            raise ValueError(f"Duplicate key in _run_json_batch: {key!r}")
        seen_keys.add(key)

    tolerated_keys: set[_K] = set(tolerate_runtime_error_keys) if tolerate_runtime_error_keys else set()

    def _call_one(key: _K, cmd_args: list[str]) -> dict[str, Any]:
        if key in tolerated_keys:
            try:
                return runner.run_json(cmd_args)
            except RuntimeError:
                return {}
        return runner.run_json(cmd_args)

    eff_workers = min(max_workers, MAX_OCI_LIST_BATCH_WORKERS, len(spec_list))
    use_parallel = _should_parallelize_runner(runner, parallel) and eff_workers > 1
    if not use_parallel:
        out_seq: dict[_K, dict[str, Any]] = {}
        for key, cmd_args in spec_list:
            out_seq[key] = _call_one(key, cmd_args)
        return out_seq

    futures_by_key: list[tuple[_K, concurrent.futures.Future[dict[str, Any]]]] = []
    aborted = False

    def _invoke(key: _K, cmd_args: list[str]) -> dict[str, Any]:
        nonlocal aborted
        if aborted:
            return {"data": []}
        try:
            return _call_one(key, cmd_args)
        except BaseException:
            aborted = True
            raise

    ex = concurrent.futures.ThreadPoolExecutor(max_workers=eff_workers)
    cancel_pending = True
    try:
        for key, cmd_args in spec_list:
            futures_by_key.append((key, ex.submit(_invoke, key, cmd_args)))
        done, _not_done = concurrent.futures.wait(
            [fut for _, fut in futures_by_key],
            return_when=concurrent.futures.FIRST_EXCEPTION,
        )
        if any(not fut.cancelled() and fut.exception() is not None for fut in done):
            ex.shutdown(wait=True, cancel_futures=True)
            for _, fut in futures_by_key:
                if not fut.cancelled():
                    fut.result()
        out_par: dict[_K, dict[str, Any]] = {}
        for key, fut in futures_by_key:
            out_par[key] = fut.result()
        cancel_pending = False
        return out_par
    finally:
        ex.shutdown(wait=True, cancel_futures=cancel_pending)


def _infer_cache_dir_from_ledger_path(ledger_path: Path) -> Path:
    parent = ledger_path.parent
    if parent.name == "logs":
        return parent.parent
    return parent


def write_atomic_emergency_halt_flag(
    cache_dir: Path | str,
    *,
    reasons: Sequence[str],
    guarded_spend_usd: float | None = None,
    now_epoch: float | None = None,
) -> Path:
    """
    Atomically write `<cache_dir>/logs/oci_emergency_halt.flag` (`0600` + `fsync` + `os.replace`)
    so Phase-1 supervisor and worker launchers immediately halt new spawns/recoveries.
    """
    cache_root = validate_media_backups_path(cache_dir, label="oci_halt_flag_cache_dir")
    flag_path = cache_root / OCI_EMERGENCY_HALT_FLAG_REL
    flag_path.parent.mkdir(parents=True, exist_ok=True)
    ts = time.time() if now_epoch is None else float(now_epoch)
    payload = {
        "halted": True,
        "timestamp": ts,
        "iso_utc": datetime.datetime.fromtimestamp(ts, tz=datetime.timezone.utc).isoformat(),
        "reasons": [str(r) for r in reasons],
        "guarded_spend_usd": round(float(guarded_spend_usd), 6) if guarded_spend_usd is not None else None,
    }
    tmp_path = flag_path.parent / f".{flag_path.name}.{os.getpid()}.{int(ts * 1000)}.tmp"
    fd = os.open(str(tmp_path), os.O_CREAT | os.O_WRONLY | os.O_TRUNC, 0o600)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(payload, indent=2, sort_keys=True) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, flag_path)
    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass
    return flag_path


_INACTIVE_PHASE1_WORKER_STATES: frozenset[str] = frozenset(
    {
        "COMPLETED",
        "FAILED",
        "HANDED_OFF",
        "STOPPED_BUDGET_GUARD",
        "DEADMAN_EXPIRED",
        "TERMINATED",
        "PARKED_LOCAL",
    }
)


def load_active_phase1_protected_ocids(cache_dir: Path | str | None) -> tuple[str, ...]:
    """
    Read `<cache_dir>/logs/oci_phase1_state.json` via stdlib `json.loads` (zero circular imports)
    and return active/recovering Head + Worker instance, volume, boot-volume, and attachment OCIDs.
    """
    if cache_dir is None:
        return ()
    try:
        cache_root = validate_media_backups_path(cache_dir, label="oci_phase1_state_cache_dir")
    except ValueError:
        return ()
    state_path = cache_root / OCI_PHASE1_STATE_REL
    if not state_path.is_file():
        return ()
    try:
        raw_obj = json.loads(state_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return ()
    if not isinstance(raw_obj, Mapping):
        return ()

    seen: list[str] = []

    def _add_ocid(val: Any) -> None:
        s = str(val or "").strip()
        if s.startswith("ocid1.") and s not in seen:
            seen.append(s)

    head = raw_obj.get("head")
    if isinstance(head, Mapping):
        head_state = str(head.get("state") or "").strip().upper()
        if head_state not in ("TERMINATED", "COMPLETED"):
            for k in ("instance_ocid", "volume_ocid", "boot_volume_ocid", "attachment_ocid"):
                _add_ocid(head.get(k))

    raw_workers = raw_obj.get("workers")
    worker_records: Sequence[Any] = ()
    if isinstance(raw_workers, Mapping):
        worker_records = tuple(raw_workers.values())
    elif isinstance(raw_workers, list):
        worker_records = raw_workers

    for rec in worker_records:
        if not isinstance(rec, Mapping):
            continue
        st = str(rec.get("state") or "").strip().upper()
        if st in _INACTIVE_PHASE1_WORKER_STATES:
            continue
        for k in ("instance_ocid", "volume_ocid", "boot_volume_ocid", "attachment_ocid"):
            _add_ocid(rec.get(k))

    return tuple(seen)


@contextlib.contextmanager
def _reap_lock_context(cache_dir: Path | str | None):
    if cache_dir is None:
        yield
        return
    cache_root = validate_media_backups_path(cache_dir, label="oci_reap_cache_dir")
    lock_path = cache_root / OCI_REAP_LOCK_REL
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(str(lock_path), os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fd, fcntl.LOCK_UN)
    finally:
        os.close(fd)


def _ordered_compartments(compartment_ocid: str, tenancy_ocid: str | None) -> list[str]:
    comp_id = _require_ocid(compartment_ocid, "compartment_ocid")
    out = [comp_id]
    if tenancy_ocid is not None and str(tenancy_ocid).strip():
        ten_id = _require_ocid(tenancy_ocid, "tenancy_ocid")
        if ten_id not in out:
            out.append(ten_id)
    return out


def reap_orphan_paid_resources(
    runner: OciCliRunner,
    *,
    compartment_ocid: str,
    tenancy_ocid: str | None = None,
    availability_domains: Sequence[str] = PHOENIX_ADS,
    protected_ocids: Sequence[str] = (),
    cache_dir: Path | str | None = None,
    max_unattached_age_sec: float = 1800.0,
    max_free_backups: int = 5,
    now_epoch: float | None = None,
    parallel: bool | None = None,
    max_workers: int = DEFAULT_OCI_LIST_BATCH_MAX_WORKERS,
) -> OciReapReport:
    """
    Enumerate and safely reap orphaned paid OCI resources across `compartment_ocid` (and optional
    `tenancy_ocid`), serialized under `<cache_dir>/logs/oci_reap.lock`:
    - Auto-merges active instance+volume OCIDs from `logs/oci_phase1_state.json` when `cache_dir` is set.
    - VMs (including `STOPPED`, which remain billed in OCI, expired runaway paid VMs, and any excess
      `A1.Flex` exceeding the single tenancy-wide `2/12` free pool) terminated with
      `--preserve-boot-volume false --force`.
    - Block volumes: NEVER deletes `vardictrust_role=staging` (or `drain`/`p0_refs`/`persistent`)
      volumes — downgrades unattached staging volumes `20 -> 0 VPU` ONLY!
    - Per-AD unattached boot volumes (`bv boot-volume list --availability-domain <ad> --all`).
    - Excess block/boot volume backups above Always-Free `max_free_backups` (`5`).
    - Unattached Reserved Public IPs (`--scope REGION --lifetime RESERVED --all`).
    """
    compartments = _ordered_compartments(compartment_ocid, tenancy_ocid)
    primary_comp = compartments[0]
    ad_list = [str(ad) for ad in availability_domains]
    now = time.time() if now_epoch is None else float(now_epoch)
    min_age = max(0.0, float(max_unattached_age_sec))
    protected = {str(x).strip() for x in protected_ocids if str(x).strip()}
    if cache_dir is not None:
        protected.update(load_active_phase1_protected_ocids(cache_dir))

    with _reap_lock_context(cache_dir):
        # Phase A: Batch all independent read-only inventory list calls before any mutations.
        read_specs: list[tuple[tuple[str, ...], list[str]]] = []
        for cid in compartments:
            read_specs.append(
                (("instance", cid), ["compute", "instance", "list", "--compartment-id", cid, "--all"])
            )
        for cid in compartments:
            read_specs.append(
                (
                    ("volume_attachment", cid),
                    ["compute", "volume-attachment", "list", "--compartment-id", cid, "--all"],
                )
            )
            read_specs.append((("volume", cid), ["bv", "volume", "list", "--compartment-id", cid, "--all"]))
        for cid in compartments:
            for idx_ad, ad_str in enumerate(ad_list):
                read_specs.append(
                    (
                        ("boot_volume", cid, str(idx_ad)),
                        [
                            "bv",
                            "boot-volume",
                            "list",
                            "--compartment-id",
                            cid,
                            "--availability-domain",
                            ad_str,
                            "--all",
                        ],
                    )
                )
        for cid in compartments:
            read_specs.append((("backup", cid), ["bv", "backup", "list", "--compartment-id", cid, "--all"]))
            read_specs.append(
                (
                    ("boot_backup", cid),
                    ["bv", "boot-volume-backup", "list", "--compartment-id", cid, "--all"],
                )
            )
        for cid in compartments:
            read_specs.append(
                (
                    ("public_ip", cid),
                    [
                        "network",
                        "public-ip",
                        "list",
                        "--compartment-id",
                        cid,
                        "--scope",
                        "REGION",
                        "--lifetime",
                        "RESERVED",
                        "--all",
                    ],
                )
            )

        batch_res = _run_json_batch(
            runner,
            read_specs,
            max_workers=max_workers,
            parallel=parallel,
        )

        bv_att_specs: list[tuple[tuple[str, ...], list[str]]] = []
        for cid in compartments:
            for idx_ad, ad_str in enumerate(ad_list):
                if _as_list(batch_res.get(("boot_volume", cid, str(idx_ad)))):
                    bv_att_specs.append(
                        (
                            ("boot_volume_attachment", cid, str(idx_ad)),
                            [
                                "compute",
                                "boot-volume-attachment",
                                "list",
                                "--compartment-id",
                                cid,
                                "--availability-domain",
                                ad_str,
                                "--all",
                            ],
                        )
                    )
        if bv_att_specs:
            batch_res.update(
                _run_json_batch(
                    runner,
                    bv_att_specs,
                    max_workers=max_workers,
                    parallel=parallel,
                )
            )

        # Phase B: Deterministic evaluation + strictly sequential mutations.
        terminated_vms: list[str] = []
        downgraded_vols: list[str] = []
        deleted_vols: list[str] = []
        deleted_boot_vols: list[str] = []
        deleted_backups: list[str] = []
        deleted_public_ips: list[str] = []
        skipped_protected: list[str] = []
        warnings: list[str] = []

        # 1. Compute instances across compartments (deduplicated; single tenancy-wide 2/12 A1 free pool)
        seen_inst_ids: set[str] = set()
        instances_with_comp: list[tuple[str, dict[str, Any]]] = []
        for cid in compartments:
            for inst in _as_list(batch_res.get(("instance", cid))):
                iid = str(inst.get("id") or "").strip()
                if iid and iid not in seen_inst_ids:
                    seen_inst_ids.add(iid)
                    instances_with_comp.append((cid, inst))

        # Sort so study-compartment sentinel/head A1.Flex claims the single 2/12 free pool first
        def _inst_sort_key(pair: tuple[str, dict[str, Any]]) -> tuple[int, int]:
            cid, inst = pair
            tags = inst.get("freeform-tags") if isinstance(inst.get("freeform-tags"), Mapping) else {}
            role = str(tags.get("vardictrust_role") or "").strip().lower()
            is_primary = 0 if cid == primary_comp else 1
            is_sentinel = 0 if role in ("always_free_sentinel", "drain_head") else 1
            return (is_primary, is_sentinel)

        instances_with_comp.sort(key=_inst_sort_key)
        free_a1_ocpus_rem = 2.0
        free_a1_ram_rem = 12.0

        for _cid, inst in instances_with_comp:
            inst_id = str(inst.get("id") or "").strip()
            state = str(inst.get("lifecycle-state") or "").strip().upper()
            shape = str(inst.get("shape") or "").strip()
            tags = inst.get("freeform-tags") if isinstance(inst.get("freeform-tags"), Mapping) else {}
            if not inst_id or state in ("TERMINATED", "TERMINATING"):
                continue

            role = str(tags.get("vardictrust_role") or "").strip().lower()
            is_within_always_free_pool = False
            if shape == "VM.Standard.A1.Flex":
                cfg = inst.get("shape-config") if isinstance(inst.get("shape-config"), Mapping) else {}
                try:
                    ocpus = max(0.0, float(cfg.get("ocpus") or 2.0))
                except (TypeError, ValueError):
                    ocpus = 2.0
                try:
                    mem_gbs = max(0.0, float(cfg.get("memory-in-gbs") or 12.0))
                except (TypeError, ValueError):
                    mem_gbs = 12.0
                free_oc = min(ocpus, free_a1_ocpus_rem)
                free_mem = min(mem_gbs, free_a1_ram_rem)
                free_a1_ocpus_rem = max(0.0, free_a1_ocpus_rem - free_oc)
                free_a1_ram_rem = max(0.0, free_a1_ram_rem - free_mem)
                if (ocpus - free_oc) <= 1e-6 and (mem_gbs - free_mem) <= 1e-6:
                    is_within_always_free_pool = True
            elif shape == "VM.Standard.E2.1.Micro":
                is_within_always_free_pool = True

            if inst_id in protected:
                skipped_protected.append(inst_id)
                continue

            if is_within_always_free_pool or (role == "always_free_sentinel" and shape == "VM.Standard.A1.Flex" and is_within_always_free_pool):
                if state == "STOPPED":
                    warnings.append(f"Always-Free instance {inst_id} ({shape}) is STOPPED; not auto-terminated")
                continue

            should_terminate = False
            if state in ("STOPPED", "STOPPING"):
                should_terminate = True
            elif state in ("RUNNING", "PROVISIONING", "STARTING"):
                created_ep = _parse_iso_epoch(inst.get("time-created"))
                max_rt = DEFAULT_PAID_VM_MAX_RUNTIME_SEC
                if tags.get("vardictrust_max_runtime_sec") is not None:
                    try:
                        max_rt = max(60.0, float(tags["vardictrust_max_runtime_sec"]))
                    except (TypeError, ValueError):
                        max_rt = DEFAULT_PAID_VM_MAX_RUNTIME_SEC
                if created_ep is not None and (now - created_ep) > max_rt:
                    should_terminate = True

            if should_terminate:
                runner.run_json(
                    [
                        "compute",
                        "instance",
                        "terminate",
                        "--instance-id",
                        inst_id,
                        "--preserve-boot-volume",
                        "false",
                        "--force",
                    ]
                )
                terminated_vms.append(inst_id)

        # 2. Volume attachments + Block volumes (NEVER delete staging volumes; downgrade 20->0 VPU only)
        attached_vol_ids: set[str] = set()
        seen_vol_ids: set[str] = set()
        volumes: list[dict[str, Any]] = []
        for cid in compartments:
            for att in _as_list(batch_res.get(("volume_attachment", cid))):
                if str(att.get("lifecycle-state") or "").strip().upper() not in ("DETACHED", "DETACHING"):
                    avid = str(att.get("volume-id") or "").strip()
                    if avid:
                        attached_vol_ids.add(avid)
            for vol in _as_list(batch_res.get(("volume", cid))):
                vid = str(vol.get("id") or "").strip()
                if vid and vid not in seen_vol_ids:
                    seen_vol_ids.add(vid)
                    volumes.append(vol)

        for vol in volumes:
            vol_id = str(vol.get("id") or "").strip()
            state = str(vol.get("lifecycle-state") or "").strip().upper()
            if not vol_id or state in ("TERMINATED", "TERMINATING"):
                continue
            if vol_id in protected:
                skipped_protected.append(vol_id)
                continue
            if vol_id in attached_vol_ids:
                continue

            created_ep = _parse_iso_epoch(vol.get("time-created"))
            age_sec = (now - created_ep) if created_ep is not None else 0.0
            if created_ep is not None and age_sec < min_age:
                continue

            tags = vol.get("freeform-tags") if isinstance(vol.get("freeform-tags"), Mapping) else {}
            role = str(tags.get("vardictrust_role") or "").strip().lower()
            raw_vpu = vol.get("vpus-per-gb")
            try:
                vpus = int(raw_vpu if raw_vpu is not None else 0)
            except (TypeError, ValueError):
                vpus = 0

            if role in PROTECTED_DATA_VOLUME_ROLES:
                if vpus > 0:
                    scale_block_volume_vpu(runner, vol_id, 0)
                    downgraded_vols.append(vol_id)
                continue

            if created_ep is not None and age_sec >= min_age:
                runner.run_json(["bv", "volume", "delete", "--volume-id", vol_id, "--force"])
                deleted_vols.append(vol_id)

        # 3. Per-AD Boot volumes (skip attached, protected, or Always-Free sentinel boot volumes)
        seen_bv_ids: set[str] = set()
        for cid in compartments:
            for idx_ad, _ad_str in enumerate(ad_list):
                boot_vols = _as_list(batch_res.get(("boot_volume", cid, str(idx_ad))))
                if not boot_vols:
                    continue
                bv_atts = _as_list(batch_res.get(("boot_volume_attachment", cid, str(idx_ad))))
                attached_bv_ids = {
                    str(att.get("boot-volume-id") or "").strip()
                    for att in bv_atts
                    if str(att.get("lifecycle-state") or "").strip().upper() not in ("DETACHED", "DETACHING")
                    and str(att.get("boot-volume-id") or "").strip()
                }
                for bv in boot_vols:
                    bv_id = str(bv.get("id") or "").strip()
                    if not bv_id or bv_id in seen_bv_ids:
                        continue
                    seen_bv_ids.add(bv_id)
                    state = str(bv.get("lifecycle-state") or "").strip().upper()
                    if state in ("TERMINATED", "TERMINATING"):
                        continue
                    if bv_id in protected:
                        skipped_protected.append(bv_id)
                        continue
                    if bv_id in attached_bv_ids:
                        continue
                    tags = bv.get("freeform-tags") if isinstance(bv.get("freeform-tags"), Mapping) else {}
                    role = str(tags.get("vardictrust_role") or "").strip().lower()
                    if role in PROTECTED_DATA_VOLUME_ROLES or role == "always_free_sentinel":
                        continue
                    created_ep = _parse_iso_epoch(bv.get("time-created"))
                    if created_ep is not None and (now - created_ep) >= min_age:
                        runner.run_json(["bv", "boot-volume", "delete", "--boot-volume-id", bv_id, "--force"])
                        deleted_boot_vols.append(bv_id)

        # 4. Block & Boot volume backups across compartments (preserve <= max_free_backups tenancy-wide)
        seen_backup_ids: set[str] = set()
        active_backups: list[tuple[float, str, str]] = []
        protected_backup_count = 0
        for cid in compartments:
            vol_backups = _as_list(batch_res.get(("backup", cid)))
            boot_backups = _as_list(batch_res.get(("boot_backup", cid)))
            for kind, rows in (("volume", vol_backups), ("boot", boot_backups)):
                for b in rows:
                    b_id = str(b.get("id") or "").strip()
                    state = str(b.get("lifecycle-state") or "").strip().upper()
                    if not b_id or b_id in seen_backup_ids or state in ("TERMINATED", "TERMINATING"):
                        continue
                    seen_backup_ids.add(b_id)
                    if b_id in protected:
                        skipped_protected.append(b_id)
                        protected_backup_count += 1
                        continue
                    created_ep = _parse_iso_epoch(b.get("time-created")) or 0.0
                    active_backups.append((created_ep, b_id, kind))

        total_backups = protected_backup_count + len(active_backups)
        excess = total_backups - max(0, int(max_free_backups))
        if excess > 0:
            active_backups.sort(key=lambda t: (t[0], t[1]))
            for _, b_id, kind in active_backups[:excess]:
                if kind == "volume":
                    runner.run_json(["bv", "backup", "delete", "--volume-backup-id", b_id, "--force"])
                else:
                    runner.run_json(
                        ["bv", "boot-volume-backup", "delete", "--boot-volume-backup-id", b_id, "--force"]
                    )
                deleted_backups.append(b_id)

        # 5. Unattached Reserved Public IPs ($0.01/hr when unattached)
        seen_ip_ids: set[str] = set()
        for cid in compartments:
            pub_ips = _as_list(batch_res.get(("public_ip", cid)))
            for ip in pub_ips:
                ip_id = str(ip.get("id") or "").strip()
                state = str(ip.get("lifecycle-state") or "").strip().upper()
                lifetime = str(ip.get("lifetime") or "RESERVED").strip().upper()
                if not ip_id or ip_id in seen_ip_ids or state in ("TERMINATED", "TERMINATING") or lifetime != "RESERVED":
                    continue
                seen_ip_ids.add(ip_id)
                if ip_id in protected:
                    skipped_protected.append(ip_id)
                    continue
                assigned = ip.get("assigned-entity-id") or ip.get("private-ip-id")
                if assigned:
                    continue
                created_ep = _parse_iso_epoch(ip.get("time-created"))
                if created_ep is None or (now - created_ep) >= min_age:
                    runner.run_json(["network", "public-ip", "delete", "--public-ip-id", ip_id, "--force"])
                    deleted_public_ips.append(ip_id)

        return OciReapReport(
            terminated_vm_ocids=tuple(terminated_vms),
            downgraded_volume_ocids=tuple(downgraded_vols),
            deleted_volume_ocids=tuple(deleted_vols),
            deleted_boot_volume_ocids=tuple(deleted_boot_vols),
            deleted_backup_ocids=tuple(deleted_backups),
            deleted_public_ip_ocids=tuple(deleted_public_ips),
            skipped_protected_ocids=tuple(dict.fromkeys(skipped_protected)),
            warnings=tuple(warnings),
        )


def estimate_live_compartment_unbilled_accrual_usd(
    runner: OciCliRunner,
    *,
    compartment_ocid: str,
    tenancy_ocid: str | None = None,
    availability_domains: Sequence[str] = PHOENIX_ADS,
    now_epoch: float | None = None,
    always_free_a1_ocpus: float = 2.0,
    always_free_a1_ram_gbs: float = 12.0,
    object_storage_namespace: str | None = None,
    parallel: bool | None = None,
    max_workers: int = DEFAULT_OCI_LIST_BATCH_MAX_WORKERS,
) -> dict[str, Any]:
    """
    Compute real-time active hourly burn, accrued USD, and full paid-footprint audit across BOTH
    `compartment_ocid` and `tenancy_ocid` (deduplicated by resource ID):
    - Enforces ONE tenancy-wide `2/12` (`always_free_a1_ocpus`/`always_free_a1_ram_gbs`) `A1.Flex`
      Always-Free pool across all live `A1.Flex` instances.
    - Fixes `0-VPU` Lower Cost block volume pricing (`vpus_per_gb if vpus_per_gb is not None else 10`).
    - Audits VMs, block volumes, per-AD boot volumes (`> 200 GB` total or `vpus > 10`), backups (`> 5`),
      unattached Reserved Public IPs (`$0.01/hr`), NAT Gateways / Load Balancers, Object Storage
      (`> 9,000,000,000` bytes decimal), and any stray resources in root `tenancy_ocid`.
    """
    compartments = _ordered_compartments(compartment_ocid, tenancy_ocid)
    primary_comp = compartments[0]
    ad_list = [str(ad) for ad in availability_domains]
    now = time.time() if now_epoch is None else float(now_epoch)
    ns = str(object_storage_namespace or "").strip()

    # Batch all independent read-only inventory list calls across compartments & ADs.
    read_specs: list[tuple[tuple[str, ...], list[str]]] = []
    for cid in compartments:
        read_specs.append(
            (("instance", cid), ["compute", "instance", "list", "--compartment-id", cid, "--all"])
        )
    for cid in compartments:
        for idx_ad, ad_str in enumerate(ad_list):
            read_specs.append(
                (
                    ("boot_volume", cid, str(idx_ad)),
                    [
                        "bv",
                        "boot-volume",
                        "list",
                        "--compartment-id",
                        cid,
                        "--availability-domain",
                        ad_str,
                        "--all",
                    ],
                )
            )
        read_specs.append((("volume", cid), ["bv", "volume", "list", "--compartment-id", cid, "--all"]))
    for cid in compartments:
        read_specs.append((("backup", cid), ["bv", "backup", "list", "--compartment-id", cid, "--all"]))
        read_specs.append(
            (
                ("boot_backup", cid),
                ["bv", "boot-volume-backup", "list", "--compartment-id", cid, "--all"],
            )
        )
    for cid in compartments:
        read_specs.append(
            (
                ("public_ip", cid),
                [
                    "network",
                    "public-ip",
                    "list",
                    "--compartment-id",
                    cid,
                    "--scope",
                    "REGION",
                    "--lifetime",
                    "RESERVED",
                    "--all",
                ],
            )
        )
    secondary_keys: set[tuple[str, ...]] = set()
    for cid in compartments:
        nat_key = ("nat_gateway", cid)
        lb_key = ("load_balancer", cid)
        secondary_keys.add(nat_key)
        secondary_keys.add(lb_key)
        read_specs.append(
            (nat_key, ["network", "nat-gateway", "list", "--compartment-id", cid, "--all"])
        )
        read_specs.append(
            (lb_key, ["lb", "load-balancer", "list", "--compartment-id", cid, "--all"])
        )
    if not ns and not runner.dry_run:
        os_ns_key = ("os_ns",)
        secondary_keys.add(os_ns_key)
        read_specs.append((os_ns_key, ["os", "ns", "get"]))
    elif ns:
        for cid in compartments:
            bkt_key = ("os_bucket_list", cid)
            secondary_keys.add(bkt_key)
            read_specs.append(
                (
                    bkt_key,
                    ["os", "bucket", "list", "--compartment-id", cid, "--namespace-name", ns, "--all"],
                )
            )

    batch_res = _run_json_batch(
        runner,
        read_specs,
        max_workers=max_workers,
        parallel=parallel,
        tolerate_runtime_error_keys=secondary_keys,
    )

    if ("os_ns",) in batch_res:
        ns_resp = batch_res[("os_ns",)]
        ns_data = ns_resp.get("data") if isinstance(ns_resp, Mapping) else None
        if isinstance(ns_data, str):
            ns = ns_data.strip()
        if ns:
            bkt_list_specs: list[tuple[tuple[str, ...], list[str]]] = [
                (
                    ("os_bucket_list", cid),
                    ["os", "bucket", "list", "--compartment-id", cid, "--namespace-name", ns, "--all"],
                )
                for cid in compartments
            ]
            batch_res.update(
                _run_json_batch(
                    runner,
                    bkt_list_specs,
                    max_workers=max_workers,
                    parallel=parallel,
                    tolerate_runtime_error_keys={k for k, _ in bkt_list_specs},
                )
            )

    active_paid_vms = 0
    rogue_on_demand_ocids: list[str] = []
    root_tenancy_stray_ocids: list[str] = []
    active_hourly_burn_usd = 0.0
    live_active_accrued_usd = 0.0
    total_a1_ocpus = 0.0
    total_a1_ram_gbs = 0.0

    # 1. Compute instances across compartment_ocid + tenancy_ocid
    seen_inst_ids: set[str] = set()
    instances_with_comp: list[tuple[str, dict[str, Any]]] = []
    for cid in compartments:
        for inst in _as_list(batch_res.get(("instance", cid))):
            inst_id = str(inst.get("id") or "").strip()
            state = str(inst.get("lifecycle-state") or "").strip().upper()
            if not inst_id or inst_id in seen_inst_ids or state in ("TERMINATED", "TERMINATING"):
                continue
            seen_inst_ids.add(inst_id)
            instances_with_comp.append((cid, inst))
            if cid != primary_comp:
                root_tenancy_stray_ocids.append(inst_id)

    def _accrual_inst_order(pair: tuple[str, dict[str, Any]]) -> tuple[int, int]:
        cid, inst = pair
        tags = inst.get("freeform-tags") if isinstance(inst.get("freeform-tags"), Mapping) else {}
        role = str(tags.get("vardictrust_role") or "").strip().lower()
        return (
            0 if cid == primary_comp else 1,
            0 if role in ("always_free_sentinel", "drain_head") else 1,
        )

    instances_with_comp.sort(key=_accrual_inst_order)
    free_a1_ocpus_rem = max(0.0, float(always_free_a1_ocpus))
    free_a1_ram_rem = max(0.0, float(always_free_a1_ram_gbs))

    for cid, inst in instances_with_comp:
        inst_id = str(inst.get("id") or "").strip()
        shape = str(inst.get("shape") or "").strip()
        cfg = inst.get("shape-config") if isinstance(inst.get("shape-config"), Mapping) else {}
        try:
            ocpus = max(0.0, float(cfg.get("ocpus") or 1.0))
        except (TypeError, ValueError):
            ocpus = 1.0
        try:
            mem_gbs = max(0.0, float(cfg.get("memory-in-gbs") or (ocpus * 8.0)))
        except (TypeError, ValueError):
            mem_gbs = ocpus * 8.0
        preemptible = inst.get("preemptible-instance-config") is not None
        tags = inst.get("freeform-tags") if isinstance(inst.get("freeform-tags"), Mapping) else {}
        role = str(tags.get("vardictrust_role") or "").strip().lower()

        if shape == "VM.Standard.A1.Flex":
            total_a1_ocpus += ocpus
            total_a1_ram_gbs += mem_gbs
            free_oc = min(ocpus, free_a1_ocpus_rem)
            free_mem = min(mem_gbs, free_a1_ram_rem)
            free_a1_ocpus_rem = max(0.0, free_a1_ocpus_rem - free_oc)
            free_a1_ram_rem = max(0.0, free_a1_ram_rem - free_mem)
            vm_hr = compute_vm_hourly_usd(
                shape,
                ocpus,
                mem_gbs,
                preemptible=preemptible,
                bill_boot_volume=False,
                always_free_a1_ocpus=free_oc,
                always_free_a1_ram_gbs=free_mem,
            )
        elif shape in OCI_SHAPE_PRICING:
            vm_hr = compute_vm_hourly_usd(
                shape,
                ocpus,
                mem_gbs,
                preemptible=preemptible,
                bill_boot_volume=False,
            )
        else:
            mult = 0.5 if preemptible else 1.0
            vm_hr = round(((ocpus * 0.040) + (mem_gbs * 0.002)) * mult, 6)

        if vm_hr > 0.0:
            active_paid_vms += 1
            active_hourly_burn_usd += vm_hr
            created_ep = _parse_iso_epoch(inst.get("time-created"))
            elapsed_hrs = max(0.0, (now - created_ep) / 3600.0) if created_ep is not None else 0.0
            live_active_accrued_usd += vm_hr * elapsed_hrs
            is_authorized_head = (
                cid == primary_comp
                and (
                    (role == "drain_head" and ocpus <= 2.0)
                    or (role == "always_free_sentinel" and shape == "VM.Standard.A1.Flex" and ocpus <= 4.0 and mem_gbs <= 24.0)
                )
            )
            if not preemptible and shape != "VM.Standard.E2.1.Micro" and not is_authorized_head:
                rogue_on_demand_ocids.append(inst_id)

    # 2. Boot volumes + Block volumes across compartments against the single 200 GB @ <=10 VPU Always-Free pool
    seen_vol_ids: set[str] = set()
    boot_vols_list: list[dict[str, Any]] = []
    block_vols_list: list[dict[str, Any]] = []
    for cid in compartments:
        for idx_ad, _ad_str in enumerate(ad_list):
            for bvol in _as_list(batch_res.get(("boot_volume", cid, str(idx_ad)))):
                bvid = str(bvol.get("id") or "").strip()
                st = str(bvol.get("lifecycle-state") or "").strip().upper()
                if st in ("TERMINATED", "TERMINATING"):
                    continue
                if bvid and bvid in seen_vol_ids:
                    continue
                if bvid:
                    seen_vol_ids.add(bvid)
                    if cid != primary_comp:
                        root_tenancy_stray_ocids.append(bvid)
                boot_vols_list.append(bvol)
        for vol in _as_list(batch_res.get(("volume", cid))):
            vid = str(vol.get("id") or "").strip()
            st = str(vol.get("lifecycle-state") or "").strip().upper()
            if st in ("TERMINATED", "TERMINATING"):
                continue
            if vid and vid in seen_vol_ids:
                continue
            if vid:
                seen_vol_ids.add(vid)
                if cid != primary_comp:
                    root_tenancy_stray_ocids.append(vid)
            block_vols_list.append(vol)

    all_vols = [*boot_vols_list, *block_vols_list]
    total_storage_gb = 0.0
    max_volume_vpus = 0
    free_pool_remaining_gb = 200.0
    for vol in all_vols:
        try:
            sz_gb = max(0.0, float(vol.get("size-in-gbs") or 0.0))
        except (TypeError, ValueError):
            sz_gb = 0.0
        raw_vpus = vol.get("vpus-per-gb")
        vpus_val = raw_vpus if raw_vpus is not None else 10
        try:
            vpus = max(0, min(120, int(vpus_val)))
        except (TypeError, ValueError):
            vpus = 10
        max_volume_vpus = max(max_volume_vpus, vpus)
        total_storage_gb += sz_gb
        if sz_gb <= 0.0:
            continue
        created_ep = _parse_iso_epoch(vol.get("time-created"))
        elapsed_hrs = max(0.0, (now - created_ep) / 3600.0) if created_ep is not None else 0.0

        free_covered_gb = min(sz_gb, free_pool_remaining_gb)
        free_pool_remaining_gb = max(0.0, free_pool_remaining_gb - free_covered_gb)
        billable_base_gb = max(0.0, sz_gb - free_covered_gb)

        vol_hr = 0.0
        if billable_base_gb > 0.0:
            vol_hr += compute_block_volume_cost_usd(billable_base_gb, vpus, 1.0)
        if free_covered_gb > 0.0 and vpus > 10:
            vol_hr += round(
                free_covered_gb * float(vpus - 10) * BLOCK_VOL_VPU_USD_PER_GB_MO / BLOCK_VOL_HOURS_PER_MONTH,
                6,
            )
        active_hourly_burn_usd += vol_hr
        live_active_accrued_usd += vol_hr * elapsed_hrs

    # 3. Block & Boot volume backups (> 5 Always-Free limit)
    seen_bak_ids: set[str] = set()
    all_baks: list[dict[str, Any]] = []
    for cid in compartments:
        for bak in (
            *_as_list(batch_res.get(("backup", cid))),
            *_as_list(batch_res.get(("boot_backup", cid))),
        ):
            bid = str(bak.get("id") or "").strip()
            st = str(bak.get("lifecycle-state") or "").strip().upper()
            if st in ("TERMINATED", "TERMINATING"):
                continue
            if bid and bid in seen_bak_ids:
                continue
            if bid:
                seen_bak_ids.add(bid)
                if cid != primary_comp:
                    root_tenancy_stray_ocids.append(bid)
            all_baks.append(bak)
    backup_count = len(all_baks)
    if backup_count > 5:
        for bak in all_baks[5:]:
            try:
                bak_gb = max(1.0, float(bak.get("size-in-gbs") or 50.0))
            except (TypeError, ValueError):
                bak_gb = 50.0
            bak_hr = compute_block_volume_cost_usd(bak_gb, 0, 1.0)
            created_ep = _parse_iso_epoch(bak.get("time-created"))
            elapsed_hrs = max(0.0, (now - created_ep) / 3600.0) if created_ep is not None else 0.0
            active_hourly_burn_usd += bak_hr
            live_active_accrued_usd += bak_hr * elapsed_hrs

    # 4. Unattached Reserved Public IPs ($0.01/hr)
    seen_ip_ids: set[str] = set()
    unattached_reserved_ips = 0
    for cid in compartments:
        for ip in _as_list(batch_res.get(("public_ip", cid))):
            ip_id = str(ip.get("id") or "").strip()
            st = str(ip.get("lifecycle-state") or "").strip().upper()
            lifetime = str(ip.get("lifetime") or "RESERVED").strip().upper()
            if st in ("TERMINATED", "TERMINATING") or lifetime != "RESERVED":
                continue
            if ip_id and ip_id in seen_ip_ids:
                continue
            if ip_id:
                seen_ip_ids.add(ip_id)
            if ip.get("assigned-entity-id") or ip.get("private-ip-id"):
                continue
            unattached_reserved_ips += 1
            if cid != primary_comp and ip_id:
                root_tenancy_stray_ocids.append(ip_id)
            created_ep = _parse_iso_epoch(ip.get("time-created"))
            elapsed_hrs = max(0.0, (now - created_ep) / 3600.0) if created_ep is not None else 0.0
            active_hourly_burn_usd += 0.01
            live_active_accrued_usd += 0.01 * elapsed_hrs

    # 5. NAT Gateways ($0.045/hr) & Load Balancers ($0.0113/hr)
    seen_net_ids: set[str] = set()
    nat_gw_or_lb = 0
    for cid in compartments:
        for ngw in _as_list(batch_res.get(("nat_gateway", cid))):
            nid = str(ngw.get("id") or "").strip()
            st = str(ngw.get("lifecycle-state") or "").strip().upper()
            if st in ("TERMINATED", "TERMINATING") or (nid and nid in seen_net_ids):
                continue
            if nid:
                seen_net_ids.add(nid)
                if cid != primary_comp:
                    root_tenancy_stray_ocids.append(nid)
            nat_gw_or_lb += 1
            created_ep = _parse_iso_epoch(ngw.get("time-created"))
            elapsed_hrs = max(0.0, (now - created_ep) / 3600.0) if created_ep is not None else 0.0
            active_hourly_burn_usd += 0.045
            live_active_accrued_usd += 0.045 * elapsed_hrs

        for lb in _as_list(batch_res.get(("load_balancer", cid))):
            lbid = str(lb.get("id") or "").strip()
            st = str(lb.get("lifecycle-state") or "").strip().upper()
            if st in ("TERMINATED", "TERMINATING", "FAILED") or (lbid and lbid in seen_net_ids):
                continue
            if lbid:
                seen_net_ids.add(lbid)
                if cid != primary_comp:
                    root_tenancy_stray_ocids.append(lbid)
            nat_gw_or_lb += 1
            created_ep = _parse_iso_epoch(lb.get("time-created"))
            elapsed_hrs = max(0.0, (now - created_ep) / 3600.0) if created_ep is not None else 0.0
            active_hourly_burn_usd += 0.0113
            live_active_accrued_usd += 0.0113 * elapsed_hrs

    # 6. Object Storage (> 9.0 GB decimal = 9,000,000,000 bytes)
    object_storage_bytes = 0
    if ns:
        seen_buckets: set[str] = set()
        ordered_buckets: list[tuple[str, str, dict[str, Any]]] = []
        bucket_get_specs: list[tuple[str, list[str]]] = []
        for cid in compartments:
            for b in _as_list(batch_res.get(("os_bucket_list", cid))):
                bname = str(b.get("name") or "").strip()
                if not bname or bname in seen_buckets:
                    continue
                seen_buckets.add(bname)
                ordered_buckets.append((cid, bname, b))
                if b.get("approximate-size") is None and b.get("approximateSize") is None:
                    bucket_get_specs.append(
                        (
                            bname,
                            [
                                "os",
                                "bucket",
                                "get",
                                "--namespace-name",
                                ns,
                                "--bucket-name",
                                bname,
                                "--fields",
                                "approximateSize",
                            ],
                        )
                    )
        bucket_get_res = (
            _run_json_batch(
                runner,
                bucket_get_specs,
                max_workers=max_workers,
                parallel=parallel,
                tolerate_runtime_error_keys={k for k, _ in bucket_get_specs},
            )
            if bucket_get_specs
            else {}
        )
        for cid, bname, b in ordered_buckets:
            raw_sz = b.get("approximate-size")
            if raw_sz is None:
                raw_sz = b.get("approximateSize")
            if raw_sz is None:
                b_get = bucket_get_res.get(bname)
                b_data = b_get.get("data") if isinstance(b_get, Mapping) else {}
                if isinstance(b_data, Mapping):
                    raw_sz = b_data.get("approximate-size")
                    if raw_sz is None:
                        raw_sz = b_data.get("approximateSize")
            try:
                bsz = max(0, int(raw_sz or 0))
            except (TypeError, ValueError):
                bsz = 0
            object_storage_bytes += bsz
            if cid != primary_comp and bsz > 0:
                root_tenancy_stray_ocids.append(f"bucket:{bname}")

    if object_storage_bytes > MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES_GUARD:
        excess_os_gb = (object_storage_bytes - MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES_GUARD) / 1_000_000_000.0
        active_hourly_burn_usd += round(excess_os_gb * 0.0255 / BLOCK_VOL_HOURS_PER_MONTH, 6)

    paid_footprint_reasons: list[str] = []
    if active_paid_vms > 0:
        paid_footprint_reasons.append(f"active_paid_vms={active_paid_vms}")
    if total_storage_gb > 200.0:
        paid_footprint_reasons.append(f"total_storage_gb={total_storage_gb:.2f}>200.0")
    if max_volume_vpus > 10:
        paid_footprint_reasons.append(f"max_volume_vpus={max_volume_vpus}>10")
    if backup_count > 5:
        paid_footprint_reasons.append(f"backup_count={backup_count}>5")
    if unattached_reserved_ips > 0:
        paid_footprint_reasons.append(f"unattached_reserved_ips={unattached_reserved_ips}")
    if nat_gw_or_lb > 0:
        paid_footprint_reasons.append(f"nat_gw_or_lb={nat_gw_or_lb}")
    if object_storage_bytes > MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES_GUARD:
        paid_footprint_reasons.append(
            f"object_storage_bytes={object_storage_bytes}>{MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES_GUARD}"
        )
    if root_tenancy_stray_ocids:
        paid_footprint_reasons.append(f"root_tenancy_stray_count={len(root_tenancy_stray_ocids)}")

    return {
        "active_paid_vms": active_paid_vms,
        "rogue_on_demand_ocids": rogue_on_demand_ocids,
        "active_hourly_burn_usd": round(active_hourly_burn_usd, 6),
        "live_active_accrued_usd": round(live_active_accrued_usd, 6),
        "total_storage_gb": round(total_storage_gb, 2),
        "max_volume_vpus": max_volume_vpus,
        "backup_count": backup_count,
        "unattached_reserved_ips": unattached_reserved_ips,
        "nat_gw_or_lb": nat_gw_or_lb,
        "object_storage_bytes": object_storage_bytes,
        "total_a1_ocpus": round(total_a1_ocpus, 2),
        "total_a1_ram_gbs": round(total_a1_ram_gbs, 2),
        "root_tenancy_stray_ocids": list(dict.fromkeys(root_tenancy_stray_ocids)),
        "has_paid_footprint": bool(paid_footprint_reasons),
        "paid_footprint_reasons": paid_footprint_reasons,
    }


def enforce_zero_true_spend_guard(
    runner: OciCliRunner,
    *,
    infra: OciInfraManifest,
    spend_ledger: OciSpendLedger,
    cache_dir: Path | str | None = None,
    now_epoch: float | None = None,
    query_usage_api: bool = True,
    promo_start_utc: str | None = None,
    hard_deadline_utc: str | None = None,
    parallel: bool | None = None,
) -> dict[str, Any]:
    """
    Active PAYG `$0.00` true out-of-pocket spend circuit breaker:
    1. Anchors live `oci usage-api` cost (when reachable) into `OciSpendLedger`.
    2. Measures real-time active compartment + root-tenancy VM, Block/Boot Volume, Backup,
       Reserved-IP, NAT GW/LB, and Object-Storage burn & accrual with a 16-hour Usage-API lag buffer.
    3. Immediately terminates any rogue non-Head paid On-Demand VM (`--force`).
    4. Writes atomic `logs/oci_emergency_halt.flag` whenever `trigger_reasons` is non-empty and
       triggers immediate paid-resource teardown (`run_day27_paid_teardown`) on ANY paid footprint:
       - Stage 1 (`guarded_spend_usd >= spend_ledger.max_budget_usd` [$303.00] below
         `STORAGE_EMERGENCY_PURGE_BUDGET_USD` [$308.00], before hard deadline & under egress cap):
         terminates all paid compute VMs while preserving undrained study block volumes
         (`force_delete_undrained=False`, auto-downgraded to `0 VPU`) for Always-Free drain.
       - Stage 2 (`guarded_spend_usd >= max(spend_ledger.max_budget_usd, STORAGE_EMERGENCY_PURGE_BUDGET_USD)`
         [$308.00], outbound egress >= `spend_ledger.max_monthly_egress_bytes` [8.5 TiB < 10 TiB free],
         OR `now_epoch` >= `hard_deadline_utc` [Day 27 = `2027-01-13T00:00:00Z`, 72h before Promo expiry]):
         executes full purge (`force_delete_undrained=True`) guaranteeing `$0.00` card spend.
    5. Otherwise auto-loads active `oci_phase1_state.json` OCIDs as `protected_ocids` into
       `reap_orphan_paid_resources` serialized under `logs/oci_reap.lock`.
    """
    now_ts = time.time() if now_epoch is None else float(now_epoch)
    eff_cache_dir = (
        validate_media_backups_path(cache_dir, label="oci_guard_cache_dir")
        if cache_dir is not None
        else _infer_cache_dir_from_ledger_path(spend_ledger.ledger_path)
    )
    eff_start = str(promo_start_utc or infra.raw.get("promo_start_utc") or OCI_PROMO_START_UTC).strip()
    if hard_deadline_utc is not None:
        eff_deadline: str | None = str(hard_deadline_utc).strip() or None
    else:
        raw_dl = infra.raw.get("promo_hard_deadline_utc") or OCI_ZERO_SPEND_HARD_DEADLINE_UTC
        eff_deadline = str(raw_dl).strip() if raw_dl else None

    warnings: list[str] = []
    live_usage_usd: float | None = None
    if query_usage_api and not runner.dry_run:
        start_day = eff_start[:10]
        tomorrow_day = (
            datetime.datetime.fromtimestamp(now_ts, tz=datetime.timezone.utc).date()
            + datetime.timedelta(days=1)
        ).isoformat()
        end_day = tomorrow_day if tomorrow_day >= start_day else start_day
        try:
            live_usage_usd = runner.query_live_usage_usd(infra.tenancy_ocid, start_day, end_day)
            if live_usage_usd is not None:
                spend_ledger.anchor_oci_usage_spend(
                    live_usage_usd,
                    note="zero_spend_guard",
                    now_epoch=now_ts,
                )
        except RuntimeError as exc:
            warnings.append(f"usage_api_warning:{redact_secret_text(str(exc))[:200]}")

    accrual = estimate_live_compartment_unbilled_accrual_usd(
        runner,
        compartment_ocid=infra.compartment_ocid,
        tenancy_ocid=infra.tenancy_ocid,
        availability_domains=infra.availability_domains,
        now_epoch=now_ts,
        parallel=parallel,
    )

    # Terminate any rogue non-Head paid On-Demand VM immediately
    terminated_rogue_on_demand: list[str] = []
    for rogue_id in accrual["rogue_on_demand_ocids"]:
        runner.run_json(
            [
                "compute",
                "instance",
                "terminate",
                "--instance-id",
                rogue_id,
                "--preserve-boot-volume",
                "false",
                "--force",
            ]
        )
        terminated_rogue_on_demand.append(rogue_id)

    ledger_effective = spend_ledger.effective_spent_usd(now_epoch=now_ts)
    lag_hours = float(POST_TERMINATION_USAGE_LAG_SEC) / 3600.0
    lag_buffered_usage = (float(live_usage_usd) if live_usage_usd is not None else 0.0) + (
        float(accrual["active_hourly_burn_usd"]) * lag_hours
    )
    guarded_spend_usd = round(
        max(ledger_effective, lag_buffered_usage, float(accrual["live_active_accrued_usd"])),
        6,
    )

    trigger_reasons: list[str] = []
    if guarded_spend_usd >= spend_ledger.max_budget_usd:
        trigger_reasons.append(
            f"budget_cap_reached:${guarded_spend_usd:.2f}>=${spend_ledger.max_budget_usd:.2f}"
        )
    if spend_ledger.cumulative_egress_bytes() >= spend_ledger.max_monthly_egress_bytes:
        trigger_reasons.append(
            f"egress_cap_reached:{spend_ledger.cumulative_egress_bytes()}>={spend_ledger.max_monthly_egress_bytes}"
        )
    if eff_deadline:
        dl_ep = _parse_iso_epoch(eff_deadline)
        if dl_ep is not None and now_ts >= dl_ep:
            trigger_reasons.append(f"promo_hard_deadline_reached:{eff_deadline}")

    if trigger_reasons and not runner.dry_run:
        write_atomic_emergency_halt_flag(
            eff_cache_dir,
            reasons=trigger_reasons,
            guarded_spend_usd=guarded_spend_usd,
            now_epoch=now_ts,
        )

    has_paid_footprint = bool(accrual.get("has_paid_footprint"))
    if trigger_reasons and has_paid_footprint:
        from lib.oci_lifecycle_guard import run_day27_paid_teardown  # lazy to avoid circular import

        storage_emergency_purge_budget_usd = max(
            float(spend_ledger.max_budget_usd), STORAGE_EMERGENCY_PURGE_BUDGET_USD
        )
        force_delete_undrained_now = (
            any(r.startswith("promo_hard_deadline_reached:") for r in trigger_reasons)
            or any(r.startswith("egress_cap_reached:") for r in trigger_reasons)
            or guarded_spend_usd >= storage_emergency_purge_budget_usd
        )
        td = run_day27_paid_teardown(
            runner,
            compartment_ocid=infra.compartment_ocid,
            tenancy_ocid=infra.tenancy_ocid,
            availability_domains=infra.availability_domains,
            mode="always-free-sentinel",
            force_delete_undrained=force_delete_undrained_now,
            dry_run=runner.dry_run,
            cache_dir=eff_cache_dir,
            scan_tenancy_root=True,
        )
        return {
            "ok": False,
            "emergency_teardown_triggered": True,
            "force_delete_undrained": force_delete_undrained_now,
            "storage_emergency_purge_budget_usd": storage_emergency_purge_budget_usd,
            "trigger_reasons": trigger_reasons,
            "guarded_spend_usd": guarded_spend_usd,
            "ledger_effective_usd": ledger_effective,
            "live_usage_usd": live_usage_usd,
            "accrual": accrual,
            "terminated_rogue_on_demand_ocids": terminated_rogue_on_demand,
            "teardown_report": dataclasses.asdict(td),
            "spawn_allowed": False,
            "hard_deadline_utc": eff_deadline,
            "warnings": warnings,
        }

    protected_ocids = load_active_phase1_protected_ocids(eff_cache_dir)
    reap = reap_orphan_paid_resources(
        runner,
        compartment_ocid=infra.compartment_ocid,
        tenancy_ocid=infra.tenancy_ocid,
        availability_domains=infra.availability_domains,
        protected_ocids=protected_ocids,
        cache_dir=eff_cache_dir,
        now_epoch=now_ts,
        parallel=parallel,
    )
    spawn_allowed = (not trigger_reasons) and (guarded_spend_usd < spend_ledger.spawn_cutoff_usd)
    return {
        "ok": True,
        "emergency_teardown_triggered": False,
        "trigger_reasons": trigger_reasons,
        "guarded_spend_usd": guarded_spend_usd,
        "ledger_effective_usd": ledger_effective,
        "live_usage_usd": live_usage_usd,
        "accrual": accrual,
        "terminated_rogue_on_demand_ocids": terminated_rogue_on_demand,
        "reap_report": dataclasses.asdict(reap),
        "spawn_allowed": spawn_allowed,
        "hard_deadline_utc": eff_deadline,
        "warnings": warnings,
    }


def _cli_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="OCI Control Plane & $0.00 true-spend watchdog CLI.")
    sub = parser.add_subparsers(dest="subcmd", required=True)
    p_guard = sub.add_parser("guard-once", help="Run one PAYG zero-true-spend watchdog check.")
    p_guard.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    p_guard.add_argument("--max-budget-usd", type=float, default=MAX_OCI_BUDGET_USD)
    p_guard.add_argument("--skip-usage-api", action="store_true")
    ns = parser.parse_args(list(argv) if argv is not None else None)

    if ns.subcmd == "guard-once":
        cache_root = validate_media_backups_path(ns.cache_dir, label="oci_cache_dir")
        infra = load_oci_infra_manifest(cache_dir=cache_root, enforce_mode_0600=True)
        cfg = cache_root / "xdg_config" / "oci" / "config"
        runner = OciCliRunner(config_file=cfg if cfg.is_file() else None, dry_run=False)
        ledger = OciSpendLedger(
            cache_root / DEFAULT_OCI_SPEND_LEDGER_REL,
            max_budget_usd=float(ns.max_budget_usd),
        )
        rep = enforce_zero_true_spend_guard(
            runner,
            infra=infra,
            spend_ledger=ledger,
            cache_dir=cache_root,
            query_usage_api=not bool(ns.skip_usage_api),
        )
        if rep.get("emergency_teardown_triggered"):
            subprocess.run(
                ["systemctl", "--user", "stop", "vardictrust-oci-phase1-supervisor.service"],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                check=False,
            )
        print(json.dumps(rep, indent=2, sort_keys=True), flush=True)
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(_cli_main())


__all__ = [
    "ALLOWED_BLOCK_VOLUME_VPUS",
    "ALWAYS_FREE_COMPUTE_SHAPES",
    "BLOCK_VOL_BASE_USD_PER_GB_MO",
    "BLOCK_VOL_HOURS_PER_MONTH",
    "BLOCK_VOL_VPU_USD_PER_GB_MO",
    "DEFAULT_OCI_CLI_BIN",
    "DEFAULT_OCI_CONFIG_FILE",
    "DEFAULT_OCI_LIST_BATCH_MAX_WORKERS",
    "DEFAULT_OCI_MANIFEST_PATH",
    "DEFAULT_OCI_SPEND_LEDGER_REL",
    "DEFAULT_PAID_VM_MAX_RUNTIME_SEC",
    "DEFAULT_PHOENIX_AARCH64_IMAGE_OCID",
    "DEFAULT_PHOENIX_X86_64_IMAGE_OCID",
    "MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES_GUARD",
    "MAX_OCI_BUDGET_USD",
    "MAX_OCI_LIST_BATCH_WORKERS",
    "MAX_OCI_MONTHLY_EGRESS_BYTES",
    "MAX_OCI_MONTHLY_EGRESS_TIB",
    "OCI_BUDGET_ALERT_USD",
    "OCI_EMERGENCY_HALT_FLAG_REL",
    "OCI_PHASE1_STATE_REL",
    "OCI_PROMO_EXPIRY_UTC",
    "OCI_PROMO_START_UTC",
    "OCI_REAP_LOCK_REL",
    "OCI_SHAPE_PRICING",
    "OCI_TRIAL_CREDIT_USD",
    "OCI_ZERO_SPEND_HARD_DEADLINE_UTC",
    "PHOENIX_ADS",
    "POST_TERMINATION_USAGE_LAG_SEC",
    "PROTECTED_DATA_VOLUME_ROLES",
    "SPAWN_CUTOFF_OCI_USD",
    "STORAGE_EMERGENCY_PURGE_BUDGET_USD",
    "OciCliRunner",
    "OciInfraManifest",
    "OciReapReport",
    "OciShapePricing",
    "OciSpendLedger",
    "compute_block_volume_cost_usd",
    "compute_vm_hourly_usd",
    "enforce_zero_true_spend_guard",
    "estimate_live_compartment_unbilled_accrual_usd",
    "load_active_phase1_protected_ocids",
    "load_oci_infra_manifest",
    "reap_orphan_paid_resources",
    "scale_block_volume_vpu",
    "write_atomic_emergency_halt_flag",
]
