#!/usr/bin/env python3
"""
Always-Free A1.Flex ($0.00/hr) Coordinated Google Drive Drain, 9.0 GB Decimal
Object Storage (.tar.zst) Priority-0 Handoff, Unified MD5 + dedupe + @SQ M5
Pre-Delete Verifier, and aarch64 vs x86_64 Cross-Arch VCF Determinism Checker
for the VarDictRust clinical-v2-study.

Design invariants:
- Zero top-level `import oci`: invokes OCI CLI via `lib.oci_control_plane.OciCliRunner`.
- Cross-host Google Drive upload coordination (`620 + 50 <= 670 GiB/24h < 750 GiB` cliff)
  fails closed if any declared active peer upload ledger is missing or stale (`> 2h`).
- Gentle, bounded transfer sessions (`--bwlimit 15M --drive-chunk-size 64M --drive-upload-cutoff 64M
  --tpslimit 2.0 --tpslimit-burst 2 --transfers 1 --max-duration 180m --cutoff-mode=soft` +
  matching `RCLONE_*` env vars) preventing cloud-IP automated-traffic triggers while allowing
  68–105 GB CRAMs (~76–117m at 15 MB/s) to finish uninterrupted alongside `< 45m` OAuth token
  freshness and `>= 40 GiB` free root disk space checks on Always-Free `A1.Flex`.
- Always-Free Object Storage Priority-0 mirror enforces live `approximateSize` check
  strictly `<= 9_000_000_000` bytes (`9.0 GB` decimal `< 10.0 GB` free), bundles small
  TSVs/JSONs/shards/G1-G2 into `.tar.zst`, and passes `--force` on `oci os object put`.
- `0-VPU` staging block volume deletion (`oci bv volume delete --force`) is permitted
  ONLY after 100% of Tier-1/2 bundle files pass remote size + MD5 + single-ID `dedupe`
  and `.cram` artifacts pass `validate_sq_m5_preflight`.
- Cross-arch `aarch64` vs `x86_64` determinism delegates directly to `harness/compare_vcf.py`
  at `eps=0.0`.
"""

from __future__ import annotations

from dataclasses import dataclass
import gzip
import hashlib
import ipaddress
import json
import os
from pathlib import Path, PurePosixPath
import re
import secrets
import shlex
import shutil
import subprocess
import sys
import tarfile
import time
from typing import Any, Callable, Mapping, Sequence
import urllib.request

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    DEFAULT_CACHE_DIR,
    DEFAULT_MANIFEST,
    load_harness_module,
    resolve_cache_paths,
    validate_media_backups_path,
)
from lib.cohort_stager import validate_sq_m5_preflight  # noqa: E402
from lib.drive_archive import (  # noqa: E402
    DAILY_UPLOAD_WINDOW_SEC,
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    LARGE_UPLOAD_DRIVE_CHUNK_SIZE,
    LARGE_UPLOAD_THRESHOLD_BYTES,
    RcloneOAuthHoldError,
    RollingUploadLedger,
    _build_rclone_env,
    _enumerate_item_bundle_candidates,
    _per_invocation_tmpfs_rclone_conf,
    _relative_posix_under,
    _remap_references_for_staging,
    _remote_prestage_root,
    _remote_target_for_prestage_file,
    _resolve_dest_lexical,
    _resolve_rclone_bin,
    _validate_engine_tag,
    archive_pod_items_to_drive,
    classify_item_prep_tier,
    collect_item_bundle_paths,
    resolve_rclone_config_path,
    sync_csra_refseq_cache_with_drive,
    sync_goldens_to_drive,
    sync_run_artifacts_to_drive,
)
from lib.modal_plane0_burst import (  # noqa: E402
    cloud_unthrottled_qos_probe,
    parse_rclone_token_expiry_epoch,
    redact_secret_text,
)
from lib.oci_control_plane import (  # noqa: E402
    DEFAULT_PHOENIX_AARCH64_IMAGE_OCID,
    DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
    PHOENIX_ADS,
    OciCliRunner,
    scale_block_volume_vpu,
)

# Cross-host Google Drive 24h upload coordination (620 + 50 <= 670 GiB < 750 GiB cliff)
OCI_MAX_DAILY_UPLOAD_BYTES: int = 620 * (1024**3)
LOCAL_HOST_RESERVE_BYTES: int = 50 * (1024**3)
COMBINED_DAILY_CEILING_BYTES: int = 670 * (1024**3)
GOOGLE_DRIVE_DAILY_CLIFF_BYTES: int = 750 * (1024**3)

# Always-Free Object Storage hard cap: 9.0 GB DECIMAL (< 10.0 GB Oracle Always Free tier)
MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES: int = 9_000_000_000

# Peer ledger staleness, OAuth token age/expiry, gentle rclone rate limits & bounded duration, and head-node root headroom
MAX_PEER_LEDGER_STALENESS_SEC: float = 7200.0  # 2h fail-closed ceiling
RCLONE_MAX_DURATION_FLAG: str = "180m"  # 3h soft ceiling so 68-105 GB CRAMs at 15M (~76-117m) finish uninterrupted
RCLONE_CUTOFF_MODE_FLAG: str = "soft"
RCLONE_DRIVE_CHUNK_SIZE_FLAG: str = "64M"
RCLONE_DRAIN_BWLIMIT_FLAG: str = "15M"
RCLONE_DRAIN_TPSLIMIT_FLAG: str = "2.0"
RCLONE_DRAIN_TPSLIMIT_BURST_FLAG: int = 2
RCLONE_DRAIN_TRANSFERS_FLAG: int = 1
MAX_OAUTH_TOKEN_AGE_SEC: float = 45.0 * 60.0  # 45m (< 60m Google OAuth access token expiry)
MIN_OAUTH_EXPIRY_REMAINING_SEC: float = 25.0 * 60.0  # 25m min parsed JSON token expiry TTL before starting upload
LARGE_UPLOAD_MIN_OAUTH_EXPIRY_SEC: float = 50.0 * 60.0  # 50m min TTL for >= 40 GiB uploads (kept fresh by 8m home timer)
MIN_A1_ROOT_FREE_BYTES: int = 40 * (1024**3)  # >= 40 GiB free on /
DEFAULT_DRAIN_X86_DEADMAN_SEC: int = 7 * 86400  # 7d hard safety cap ($6.38 max on 1 OCPU/4 GB E5.Flex)
DEFAULT_VOLUME_MOUNT_ROOT: Path = Path("/mnt/media_backups/oci_volumes")
_OCI_VCN_NETWORK = ipaddress.ip_network("10.42.0.0/16")
_SAFE_WID_RE = re.compile(r"^[A-Za-z0-9._-]+$")
_TERMINATED_VOL_STATES: frozenset[str] = frozenset({"TERMINATED", "TERMINATING"})

_ZSTD_MAGIC: bytes = b"\x28\xb5\x2f\xfd"


class OAuthTokenStaleError(RcloneOAuthHoldError):
    """Raised when tmpfs rclone.conf mtime is stale (>= 45m) or parsed JSON token expiry has < 25m left."""


@dataclass(frozen=True)
class Priority0HandoffReport:
    """Structured receipt from Priority-0 Drive sync + <= 9.0 GB decimal .tar.zst Object Storage mirror."""

    engine_tag: str
    drive_runs_result: dict[str, Any]
    drive_shards_result: dict[str, Any] | None
    drive_goldens_result: dict[str, Any]
    object_storage_bucket: str
    object_storage_namespace: str
    object_storage_live_bytes: int
    bundle_path: str
    bundle_bytes: int
    projected_total_object_storage_bytes: int
    object_storage_object_name: str
    object_storage_uploaded: bool
    dry_run: bool
    ok: bool
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True)
class DrainCycleReport:
    """Structured receipt from a single A1.Flex Priority-1 -> Priority-2 Drive drain cycle."""

    purged_partials: tuple[str, ...]
    refseq_result: dict[str, Any] | None
    pod_results: dict[str, dict[str, Any]]
    verified_pods: tuple[str, ...]
    unverified_pods: dict[str, list[str]]
    deleted_volume_ocids: tuple[str, ...]
    skipped_protected_volumes: tuple[str, ...]
    remaining_oci_daily_bytes: int
    root_free_bytes: int
    token_age_sec: float
    rclone_transfer_flags: tuple[str, ...]
    dry_run: bool
    ok: bool
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True)
class CrossArchDeterminismReport:
    """Structured receipt comparing x86_64 vs aarch64 VCF outputs via harness/compare_vcf.py."""

    matched: bool
    checked_keys: tuple[str, ...]
    total_variants: int
    per_file: dict[str, dict[str, Any]]
    mismatches: dict[str, list[str]]
    eps: float = 0.0

    @property
    def all_matched(self) -> bool:
        return self.matched

    @property
    def ok(self) -> bool:
        return self.matched


def split_pod_tag(raw_tag: str) -> tuple[str, ...]:
    """Split comma-joined OCI `vardictrust_pod` tags (e.g. `'P5a,P5b'`) into normalized pod IDs."""
    out: list[str] = []
    for tok in str(raw_tag or "").split(","):
        cleaned = tok.strip()
        if cleaned and cleaned not in out:
            out.append(cleaned)
    return tuple(out)


def normalize_pod_volume_map(pod_volume_map: Mapping[str, str]) -> dict[str, str]:
    """Expand any comma-joined `vardictrust_pod` keys into individual `pod_id -> volume_ocid` mappings."""
    expanded: dict[str, str] = {}
    for raw_key, vol_ocid in pod_volume_map.items():
        vol_s = str(vol_ocid or "").strip()
        if not vol_s:
            continue
        for pod_id in split_pod_tag(raw_key):
            expanded[pod_id] = vol_s
    return expanded


def discover_imds_instance_metadata(
    *,
    timeout_sec: float = 5.0,
    urlopen_fn: Callable[..., Any] | None = None,
) -> dict[str, str]:
    """Query OCI IMDSv2 (`169.254.169.254/opc/v2/instance/`) for instance, compartment, and AD OCIDs."""
    opener = urlopen_fn or urllib.request.urlopen
    req = urllib.request.Request(
        "http://169.254.169.254/opc/v2/instance/",
        headers={"Authorization": "Bearer Oracle"},
    )
    with opener(req, timeout=float(timeout_sec)) as resp:
        raw = resp.read()
    text = raw.decode("utf-8", errors="replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
    data = json.loads(text)
    if not isinstance(data, Mapping):
        raise RuntimeError(f"Unexpected IMDSv2 instance payload: {type(data)!r}")
    return {
        "instance_ocid": str(data.get("id") or "").strip(),
        "compartment_ocid": str(data.get("compartmentId") or "").strip(),
        "availability_domain": str(data.get("availabilityDomain") or "").strip(),
        "region": str(data.get("region") or "").strip(),
    }


def _sanitize_volume_worker_id(raw_wid: str, volume_ocid: str) -> str:
    cand = str(raw_wid or "").strip()
    if cand and _SAFE_WID_RE.fullmatch(cand) and cand not in (".", ".."):
        return cand
    tail = re.sub(r"[^A-Za-z0-9._-]+", "_", str(volume_ocid).rsplit(".", 1)[-1])[-16:]
    return f"vol_{tail or 'staging'}"


def discover_attached_staging_volumes(
    oci_runner: OciCliRunner,
    *,
    compartment_ocid: str,
    instance_ocid: str,
    availability_domain: str | None = None,
) -> tuple[dict[str, str], dict[str, dict[str, Any]]]:
    """
    Discover `0-VPU` staging Block Volumes currently `ATTACHED` to the Head VM (`instance_ocid`),
    splitting comma-joined `vardictrust_pod` freeform tags into individual pod mappings.
    """
    att_resp = oci_runner.run_json(
        [
            "compute",
            "volume-attachment",
            "list",
            "--compartment-id",
            compartment_ocid,
            "--instance-id",
            instance_ocid,
            "--all",
        ]
    )
    raw_atts = att_resp.get("data") if isinstance(att_resp, Mapping) else []
    att_by_vol: dict[str, dict[str, Any]] = {}
    for att in (raw_atts or []):
        if not isinstance(att, Mapping):
            continue
        if str(att.get("lifecycle-state") or "").upper() != "ATTACHED":
            continue
        vid = str(att.get("volume-id") or "").strip()
        if vid:
            att_by_vol[vid] = dict(att)

    vol_resp = oci_runner.run_json(
        ["bv", "volume", "list", "--compartment-id", compartment_ocid, "--all"]
    )
    raw_vols = vol_resp.get("data") if isinstance(vol_resp, Mapping) else []
    pod_volume_map: dict[str, str] = {}
    volume_meta: dict[str, dict[str, Any]] = {}
    for vol in (raw_vols or []):
        if not isinstance(vol, Mapping):
            continue
        vid = str(vol.get("id") or "").strip()
        if not vid or vid not in att_by_vol:
            continue
        if str(vol.get("lifecycle-state") or "").upper() in _TERMINATED_VOL_STATES:
            continue
        if availability_domain and str(vol.get("availability-domain") or "").strip() != availability_domain:
            continue
        tags = vol.get("freeform-tags") if isinstance(vol.get("freeform-tags"), Mapping) else {}
        if str(tags.get("vardictrust_role") or "").strip().lower() != "staging":
            continue
        pods = split_pod_tag(str(tags.get("vardictrust_pod") or ""))
        if not pods:
            continue
        att = att_by_vol[vid]
        raw_vpus = vol.get("vpus-per-gb")
        vpus = int(raw_vpus) if raw_vpus is not None else 10
        wid = _sanitize_volume_worker_id(str(tags.get("vardictrust_worker") or ""), vid)
        for pid in pods:
            pod_volume_map[pid] = vid
        volume_meta[vid] = {
            "volume_ocid": vid,
            "attachment_ocid": str(att.get("id") or "").strip(),
            "device": str(att.get("device") or "").strip(),
            "worker_id": wid,
            "pods": list(pods),
            "vpus_per_gb": vpus,
            "size_in_gbs": int(vol.get("size-in-gbs") or 0),
            "availability_domain": str(vol.get("availability-domain") or "").strip(),
        }
    return pod_volume_map, volume_meta


def mount_attached_staging_volume(
    device_hint: str,
    mount_point: Path | str,
    *,
    volume_label: str | None = None,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> Path:
    """Idempotently mount an attached `0-VPU` staging Block Volume at `/mnt/media_backups/oci_volumes/<wid>`."""
    mnt = validate_media_backups_path(mount_point, label="staging_volume_mount_point")
    q_mnt = shlex.quote(str(mnt))
    q_dev = shlex.quote(str(device_hint or "").strip())
    q_lbl = shlex.quote(str(volume_label or "").strip())
    script = (
        "set -euo pipefail\n"
        f"MNT={q_mnt}\n"
        f"DEV_HINT={q_dev}\n"
        f"VOL_LBL={q_lbl}\n"
        'sudo mkdir -p "$MNT"\n'
        'if mountpoint -q "$MNT"; then exit 0; fi\n'
        'DEV=""\n'
        'for _i in $(seq 1 15); do\n'
        '  if [ -n "$DEV_HINT" ] && [ -b "$DEV_HINT" ]; then DEV="$DEV_HINT"; fi\n'
        '  if [ -z "$DEV" ] && [ -n "$VOL_LBL" ] && [ -b "/dev/disk/by-label/$VOL_LBL" ]; then DEV="/dev/disk/by-label/$VOL_LBL"; fi\n'
        '  if [ -n "$DEV" ] && [ -b "$DEV" ]; then break; fi\n'
        '  sudo udevadm settle 2>/dev/null || true\n'
        '  sleep 1\n'
        'done\n'
        'test -n "$DEV" && test -b "$DEV"\n'
        'sudo mount "$DEV" "$MNT"\n'
    )
    res = subprocess_runner(
        ["bash", "-c", script],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=120.0,
        check=False,
    )
    if res.returncode != 0:
        err = redact_secret_text((res.stderr or "").strip()[-400:])
        raise RuntimeError(f"Failed mounting attached staging volume {device_hint} at {mnt} (rc={res.returncode}): {err}")
    return mnt


def unmount_staging_volume(
    mount_point: Path | str,
    *,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> None:
    """Flush and cleanly unmount `/mnt/media_backups/oci_volumes/<wid>` before OCI detach/delete."""
    mnt = validate_media_backups_path(mount_point, label="staging_volume_mount_point")
    q_mnt = shlex.quote(str(mnt))
    script = (
        "set -euo pipefail\n"
        f"MNT={q_mnt}\n"
        "sync\n"
        'if mountpoint -q "$MNT"; then sudo umount "$MNT"; fi\n'
    )
    res = subprocess_runner(
        ["bash", "-c", script],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=120.0,
        check=False,
    )
    if res.returncode != 0:
        err = redact_secret_text((res.stderr or "").strip()[-400:])
        raise RuntimeError(f"Failed unmounting staging volume at {mnt} (rc={res.returncode}): {err}")


def _is_not_found_oci_error(exc: Exception) -> bool:
    low = str(exc).lower()
    return "404" in low or "notauthorizedornotfound" in low or "not found" in low


def _detach_volume_attachments_for_volume(
    oci_runner: OciCliRunner,
    volume_ocid: str,
    *,
    attachment_ocids: Sequence[str] = (),
    compartment_ocid: str | None = None,
    timeout_sec: float = 300.0,
    poll_sec: float = 5.0,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> list[str]:
    """Explicitly detach all active attachments for `volume_ocid` and wait for DETACHED + AVAILABLE."""
    to_detach: list[str] = [str(a).strip() for a in attachment_ocids if str(a).strip()]
    if not to_detach and compartment_ocid:
        resp = oci_runner.run_json(
            [
                "compute",
                "volume-attachment",
                "list",
                "--compartment-id",
                compartment_ocid,
                "--volume-id",
                volume_ocid,
                "--all",
            ]
        )
        rows = resp.get("data") if isinstance(resp, Mapping) else []
        for row in (rows or []):
            if not isinstance(row, Mapping):
                continue
            st = str(row.get("lifecycle-state") or "").upper()
            aid = str(row.get("id") or "").strip()
            if aid and st not in ("DETACHED", "DETACHING"):
                to_detach.append(aid)

    detached: list[str] = []
    for att_id in to_detach:
        oci_runner.run_json(
            [
                "compute",
                "volume-attachment",
                "detach",
                "--volume-attachment-id",
                att_id,
                "--force",
            ],
            timeout_sec=120.0,
        )
        deadline = monotonic_fn() + float(timeout_sec)
        while monotonic_fn() <= deadline:
            try:
                g = oci_runner.run_json(
                    ["compute", "volume-attachment", "get", "--volume-attachment-id", att_id]
                )
            except RuntimeError as exc:
                if _is_not_found_oci_error(exc):
                    break
                raise
            st = str((g.get("data") if isinstance(g, Mapping) else {}).get("lifecycle-state") or "").upper()
            if st in ("", "DETACHED"):
                break
            sleep_fn(float(poll_sec))
        detached.append(att_id)

    if detached:
        deadline = monotonic_fn() + float(timeout_sec)
        while monotonic_fn() <= deadline:
            g = oci_runner.run_json(["bv", "volume", "get", "--volume-id", volume_ocid])
            st = str((g.get("data") if isinstance(g, Mapping) else {}).get("lifecycle-state") or "").upper()
            if st in ("", "AVAILABLE"):
                break
            sleep_fn(float(poll_sec))
    return detached


def transfer_cross_ad_volume_via_receiver(
    oci_runner: OciCliRunner,
    *,
    compartment_ocid: str,
    worker_id: str,
    pods: Sequence[str],
    worker_instance_ocid: str,
    worker_volume_ocid: str,
    worker_attachment_ocid: str,
    worker_volume_gbs: int,
    worker_ad: str,
    worker_private_ip: str,
    head_instance_ocid: str,
    head_ad: str,
    head_public_ip: str,
    ssh_key_path: Path | str,
    worker_public_ip: str = "",
    ssh_user: str = "ubuntu",
    volume_mount_root: Path | str = DEFAULT_VOLUME_MOUNT_ROOT,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    """
    Cross-AD (`worker_ad != head_ad`) fallback when `head_ad` hit OOC:
    1. Provision a `10-VPU` receiver volume in `head_ad` tagged with `vardictrust_role=staging`
       and comma-joined `vardictrust_pod`, attach to `head_instance_ocid`, format `-m 0`, and
       mount at `/mnt/media_backups/oci_volumes/<worker_id>_recv`.
    2. Run checked private-VCN (`10.42.*`) `rsync` from `worker_private_ip` onto the receiver volume
       (never overflowing Head VM's `150 GB` boot disk!).
    3. Scale receiver volume `10 -> 0 VPU` for Head's coordinated `<= 620 GiB/24h` Drive drain.
    4. Cleanly unmount/terminate cross-AD source worker, detach source volume, and delete source
       volume (`bv volume delete --force`). Cleans up partial receiver in `finally:` on any error.
    """
    if ipaddress.ip_address(str(worker_private_ip).strip()) not in _OCI_VCN_NETWORK:
        raise ValueError(f"Cross-AD rsync requires private VCN IP in {_OCI_VCN_NETWORK}, got {worker_private_ip!r}")
    key_p = validate_media_backups_path(ssh_key_path, label="ssh_key_path")
    wid = _sanitize_volume_worker_id(worker_id, worker_volume_ocid)
    recv_wid = f"{wid}_recv"
    recv_mnt = validate_media_backups_path(Path(volume_mount_root) / recv_wid, label="receiver_mount_point")
    recv_lbl = f"vt_{recv_wid}"[:16]

    tags_json = json.dumps(
        {
            "vardictrust_role": "staging",
            "vardictrust_worker": recv_wid,
            "vardictrust_pod": ",".join(str(p).strip() for p in pods if str(p).strip()),
            "vardictrust_cross_ad_source": worker_ad,
        },
        separators=(",", ":"),
    )
    recv_vol_ocid = ""
    recv_att_ocid = ""
    transfer_ok = False
    ssh_base = [
        "ssh",
        "-i",
        str(key_p),
        "-o",
        "BatchMode=yes",
        "-o",
        "IdentitiesOnly=yes",
        "-o",
        "StrictHostKeyChecking=accept-new",
        "-o",
        "ConnectTimeout=15",
    ]
    try:
        vol_resp = oci_runner.run_json(
            [
                "bv",
                "volume",
                "create",
                "--compartment-id",
                compartment_ocid,
                "--availability-domain",
                head_ad,
                "--display-name",
                f"vardictrust-recv-{wid}",
                "--size-in-gbs",
                str(int(worker_volume_gbs)),
                "--vpus-per-gb",
                "10",
                "--freeform-tags",
                tags_json,
                "--wait-for-state",
                "AVAILABLE",
            ],
            timeout_sec=300.0,
        )
        recv_vol_ocid = str((vol_resp.get("data") if isinstance(vol_resp, Mapping) else {}).get("id") or "").strip()
        if not recv_vol_ocid.startswith("ocid1."):
            raise RuntimeError(f"Receiver volume create did not return valid OCID: {vol_resp}")

        att_resp = oci_runner.run_json(
            [
                "compute",
                "volume-attachment",
                "attach-paravirtualized-volume",
                "--instance-id",
                head_instance_ocid,
                "--volume-id",
                recv_vol_ocid,
                "--is-read-only",
                "false",
                "--wait-for-state",
                "ATTACHED",
            ],
            timeout_sec=300.0,
        )
        att_data = att_resp.get("data") if isinstance(att_resp, Mapping) else {}
        recv_att_ocid = str(att_data.get("id") or "").strip()
        recv_dev = str(att_data.get("device") or "").strip()

        q_mnt = shlex.quote(str(recv_mnt))
        q_dev = shlex.quote(recv_dev)
        q_lbl = shlex.quote(recv_lbl)
        q_src_ip = shlex.quote(str(worker_private_ip).strip())
        sync_script = (
            "set -euo pipefail\n"
            f"MNT={q_mnt}\n"
            f"DEV_HINT={q_dev}\n"
            'DEV=""\n'
            'for _i in $(seq 1 15); do\n'
            '  if [ -n "$DEV_HINT" ] && [ -b "$DEV_HINT" ]; then DEV="$DEV_HINT"; break; fi\n'
            '  sudo udevadm settle 2>/dev/null || true\n'
            '  sleep 1\n'
            'done\n'
            'test -n "$DEV" && test -b "$DEV"\n'
            f'sudo mkfs.ext4 -F -m 0 -L {q_lbl} "$DEV"\n'
            'sudo mkdir -p "$MNT"\n'
            'sudo mount "$DEV" "$MNT"\n'
            'sudo chown ubuntu:ubuntu "$MNT"\n'
            'mkdir -p "$MNT/prestage"\n'
            f'rsync -a --info=stats1 -e "ssh -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o ConnectTimeout=20" '
            f'ubuntu@{q_src_ip}:/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/ "$MNT/prestage/"\n'
            'sync\n'
        )
        res = subprocess_runner(
            [*ssh_base, f"{ssh_user}@{head_public_ip}", f"bash -c {shlex.quote(sync_script)}"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=14400.0,
            check=False,
        )
        if res.returncode != 0:
            err = redact_secret_text((res.stderr or "").strip()[-400:])
            raise RuntimeError(f"Cross-AD private-VCN rsync from {worker_private_ip} failed (rc={res.returncode}): {err}")

        # Downgrade receiver 10 -> 0 VPU while awaiting coordinated A1.Flex Drive drain
        scale_block_volume_vpu(oci_runner, recv_vol_ocid, 0)
        transfer_ok = True

        # Cleanly unmount & terminate cross-AD source worker, then detach & delete source volume
        if worker_public_ip:
            unmount_src = (
                "set -euo pipefail\n"
                'CACHE="/mnt/media_backups/vardictrust-clinical-v2-study-cache"\n'
                "sudo systemctl stop docker.socket docker.service 2>/dev/null || true\n"
                "sync\n"
                'sudo umount "$CACHE/xdg_config/rclone" 2>/dev/null || true\n'
                'sudo umount "$CACHE" 2>/dev/null || true\n'
            )
            subprocess_runner(
                [*ssh_base, f"{ssh_user}@{worker_public_ip}", f"bash -c {shlex.quote(unmount_src)}"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=120.0,
                check=False,
            )

        if worker_instance_ocid:
            oci_runner.run_json(
                [
                    "compute",
                    "instance",
                    "terminate",
                    "--instance-id",
                    worker_instance_ocid,
                    "--preserve-boot-volume",
                    "false",
                    "--force",
                ],
                timeout_sec=120.0,
            )
            deadline = monotonic_fn() + 300.0
            while monotonic_fn() <= deadline:
                try:
                    ig = oci_runner.run_json(["compute", "instance", "get", "--instance-id", worker_instance_ocid])
                except RuntimeError as exc:
                    if _is_not_found_oci_error(exc):
                        break
                    raise
                st = str((ig.get("data") if isinstance(ig, Mapping) else {}).get("lifecycle-state") or "").upper()
                if st in ("", "TERMINATED"):
                    break
                sleep_fn(5.0)

        if worker_attachment_ocid:
            _detach_volume_attachments_for_volume(
                oci_runner,
                worker_volume_ocid,
                attachment_ocids=(worker_attachment_ocid,),
                compartment_ocid=compartment_ocid,
                sleep_fn=sleep_fn,
                monotonic_fn=monotonic_fn,
            )
        if worker_volume_ocid:
            oci_runner.run_json(["bv", "volume", "delete", "--volume-id", worker_volume_ocid, "--force"])

        return {
            "ok": True,
            "mode": "cross_ad_10vpu_to_0vpu_receiver",
            "worker_id": wid,
            "worker_ad": worker_ad,
            "head_ad": head_ad,
            "receiver_volume_ocid": recv_vol_ocid,
            "receiver_attachment_ocid": recv_att_ocid,
            "receiver_mount_point": str(recv_mnt),
            "receiver_vpu": 0,
            "source_volume_deleted": bool(worker_volume_ocid),
        }
    finally:
        if not transfer_ok:
            if recv_mnt:
                try:
                    subprocess_runner(
                        [
                            *ssh_base,
                            f"{ssh_user}@{head_public_ip}",
                            f"bash -c {shlex.quote(f'sync; sudo umount {shlex.quote(str(recv_mnt))} 2>/dev/null || true')}",
                        ],
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        text=True,
                        timeout=60.0,
                        check=False,
                    )
                except Exception:  # noqa: BLE001
                    pass
            if recv_att_ocid:
                try:
                    _detach_volume_attachments_for_volume(
                        oci_runner,
                        recv_vol_ocid,
                        attachment_ocids=(recv_att_ocid,),
                        compartment_ocid=compartment_ocid,
                        sleep_fn=sleep_fn,
                        monotonic_fn=monotonic_fn,
                    )
                except Exception:  # noqa: BLE001
                    pass
            if recv_vol_ocid:
                try:
                    oci_runner.run_json(["bv", "volume", "delete", "--volume-id", recv_vol_ocid, "--force"])
                except Exception:  # noqa: BLE001
                    pass


def build_drain_rclone_args(
    *,
    max_duration: str = RCLONE_MAX_DURATION_FLAG,
    cutoff_mode: str = RCLONE_CUTOFF_MODE_FLAG,
    bwlimit: str = RCLONE_DRAIN_BWLIMIT_FLAG,
    drive_chunk_size: str = RCLONE_DRIVE_CHUNK_SIZE_FLAG,
    tpslimit: str | float = RCLONE_DRAIN_TPSLIMIT_FLAG,
    tpslimit_burst: int = RCLONE_DRAIN_TPSLIMIT_BURST_FLAG,
    transfers: int = RCLONE_DRAIN_TRANSFERS_FLAG,
) -> list[str]:
    """Return gentle, bounded-duration rclone CLI flags for cloud-IP Google Drive drain uploads."""
    dur = str(max_duration or "").strip()
    mode = str(cutoff_mode or "").strip()
    bw = str(bwlimit or "").strip()
    chunk = str(drive_chunk_size or "").strip()
    tps = str(tpslimit or "").strip()
    burst = int(tpslimit_burst)
    xfers = int(transfers)
    if not dur:
        raise ValueError("max_duration must be non-empty")
    if mode not in ("soft", "hard", "cautious"):
        raise ValueError(f"Unsupported rclone cutoff_mode: {cutoff_mode!r}")
    if not bw or bw.lower() == "off":
        raise ValueError(f"drain bwlimit must be a finite rate (never 'off'), got {bwlimit!r}")
    if not chunk:
        raise ValueError("drive_chunk_size must be non-empty")
    if float(tps) <= 0.0:
        raise ValueError(f"tpslimit must be > 0, got {tpslimit!r}")
    if burst < 1:
        raise ValueError(f"tpslimit_burst must be >= 1, got {tpslimit_burst!r}")
    if xfers < 1:
        raise ValueError(f"transfers must be >= 1, got {transfers!r}")
    return [
        "--max-duration",
        dur,
        f"--cutoff-mode={mode}",
        "--bwlimit",
        bw,
        "--drive-chunk-size",
        chunk,
        "--drive-upload-cutoff",
        chunk,
        "--tpslimit",
        tps,
        "--tpslimit-burst",
        str(burst),
        "--transfers",
        str(xfers),
    ]


def _build_bounded_drain_env(
    base_env: Mapping[str, str] | None = None,
    *,
    max_duration: str = RCLONE_MAX_DURATION_FLAG,
    cutoff_mode: str = RCLONE_CUTOFF_MODE_FLAG,
    bwlimit: str = RCLONE_DRAIN_BWLIMIT_FLAG,
    drive_chunk_size: str = RCLONE_DRIVE_CHUNK_SIZE_FLAG,
    tpslimit: str | float = RCLONE_DRAIN_TPSLIMIT_FLAG,
    tpslimit_burst: int = RCLONE_DRAIN_TPSLIMIT_BURST_FLAG,
    transfers: int = RCLONE_DRAIN_TRANSFERS_FLAG,
) -> dict[str, str]:
    env_out = dict(os.environ if base_env is None else base_env)
    env_out["RCLONE_MAX_DURATION"] = str(max_duration)
    env_out["RCLONE_CUTOFF_MODE"] = str(cutoff_mode)
    env_out["RCLONE_BWLIMIT"] = str(bwlimit)
    env_out["RCLONE_DRIVE_CHUNK_SIZE"] = str(drive_chunk_size)
    env_out["RCLONE_DRIVE_UPLOAD_CUTOFF"] = str(drive_chunk_size)
    env_out["RCLONE_TPSLIMIT"] = str(tpslimit)
    env_out["RCLONE_TPSLIMIT_BURST"] = str(int(tpslimit_burst))
    env_out["RCLONE_TRANSFERS"] = str(int(transfers))
    return env_out


def _md5_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def _check_rclone_token_age(
    conf_path: Path,
    *,
    max_token_age_sec: float = MAX_OAUTH_TOKEN_AGE_SEC,
    min_expiry_remaining_sec: float = MIN_OAUTH_EXPIRY_REMAINING_SEC,
    remote: str = DEFAULT_RCLONE_REMOTE,
    now_epoch: float | None = None,
) -> float:
    if not conf_path.is_file():
        raise FileNotFoundError(f"Missing rclone.conf on tmpfs: {conf_path}")
    now = time.time() if now_epoch is None else float(now_epoch)
    age = max(0.0, now - float(conf_path.stat().st_mtime))
    if age >= float(max_token_age_sec):
        raise OAuthTokenStaleError(
            f"Stale rclone OAuth config ({age:.1f}s >= {float(max_token_age_sec):.1f}s limit): "
            f"{conf_path}; refresh via 40m systemd timer before starting transfer"
        )
    try:
        conf_text = conf_path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise OAuthTokenStaleError(f"Unable to read rclone OAuth config {conf_path}: {exc}") from exc
    exp_epoch = parse_rclone_token_expiry_epoch(conf_text, remote=remote)
    if exp_epoch is not None:
        remaining = exp_epoch - now
        if remaining < float(min_expiry_remaining_sec):
            raise OAuthTokenStaleError(
                f"Stale rclone OAuth token expiry ({remaining:.1f}s remaining < "
                f"{float(min_expiry_remaining_sec):.1f}s minimum TTL) in {conf_path}; "
                "awaiting proactive home-IP refresh before starting transfer"
            )
    return age


class CoordinatedUploadLedger:
    """
    Cross-host 24h Google Drive upload budget coordinator (`620 + 50 <= 670 GiB/24h`).

    Reads the local OCI upload ledger plus every declared active peer ledger (home host,
    Modal burst) synced alongside the 40m OAuth push. Fails closed with `RuntimeError` if
    any declared active peer ledger is missing or stale (`mtime` older than 2h / 7200s).
    """

    def __init__(
        self,
        local_ledger_path: Path | str,
        peer_ledger_paths: Sequence[Path | str] = (),
        *,
        oci_daily_cap_bytes: int = OCI_MAX_DAILY_UPLOAD_BYTES,
        combined_cap_bytes: int = COMBINED_DAILY_CEILING_BYTES,
        max_peer_staleness_sec: float = MAX_PEER_LEDGER_STALENESS_SEC,
        window_sec: float = DAILY_UPLOAD_WINDOW_SEC,
    ) -> None:
        self.local_ledger_path = validate_media_backups_path(local_ledger_path, label="oci_upload_ledger_path")
        self.peer_ledger_paths: tuple[Path, ...] = tuple(
            validate_media_backups_path(p, label="peer_upload_ledger_path") for p in peer_ledger_paths
        )
        self.oci_daily_cap_bytes = int(oci_daily_cap_bytes)
        self.combined_cap_bytes = int(combined_cap_bytes)
        self.max_peer_staleness_sec = float(max_peer_staleness_sec)
        self.window_sec = max(1.0, float(window_sec))

        if self.oci_daily_cap_bytes < 0 or self.combined_cap_bytes < 0:
            raise ValueError("Upload caps must be >= 0")
        if self.combined_cap_bytes >= GOOGLE_DRIVE_DAILY_CLIFF_BYTES:
            raise ValueError(
                f"combined_cap_bytes ({self.combined_cap_bytes}) must stay strictly below "
                f"Google Drive 750 GiB cliff ({GOOGLE_DRIVE_DAILY_CLIFF_BYTES})"
            )
        if self.oci_daily_cap_bytes > self.combined_cap_bytes:
            raise ValueError(
                f"oci_daily_cap_bytes ({self.oci_daily_cap_bytes}) cannot exceed "
                f"combined_cap_bytes ({self.combined_cap_bytes})"
            )
        if self.max_peer_staleness_sec <= 0.0:
            raise ValueError("max_peer_staleness_sec must be > 0")

        self._local_ledger = RollingUploadLedger(
            self.local_ledger_path,
            max_daily_bytes=self.oci_daily_cap_bytes,
            window_sec=self.window_sec,
        )

    def assert_peer_ledgers_fresh(self, now_epoch: float | None = None) -> None:
        """Fail closed if any declared active peer upload ledger is missing or stale (> 2h)."""
        now = time.time() if now_epoch is None else float(now_epoch)
        for peer_path in self.peer_ledger_paths:
            if not peer_path.is_file():
                raise RuntimeError(
                    f"Fail-closed: declared active peer upload ledger is missing: {peer_path}"
                )
            mtime = float(peer_path.stat().st_mtime)
            age_sec = now - mtime
            if age_sec > self.max_peer_staleness_sec:
                raise RuntimeError(
                    f"Fail-closed: declared active peer upload ledger is stale "
                    f"({age_sec:.1f}s > {self.max_peer_staleness_sec:.1f}s): {peer_path}"
                )

    def local_uploaded_bytes(self, now_epoch: float | None = None) -> int:
        return self._local_ledger.uploaded_bytes_in_window(now_epoch=now_epoch)

    def peer_uploaded_bytes(self, now_epoch: float | None = None) -> int:
        self.assert_peer_ledgers_fresh(now_epoch=now_epoch)
        total = 0
        for peer_path in self.peer_ledger_paths:
            peer_ledger = RollingUploadLedger(
                peer_path,
                max_daily_bytes=self.combined_cap_bytes,
                window_sec=self.window_sec,
            )
            total += peer_ledger.uploaded_bytes_in_window(now_epoch=now_epoch)
        return total

    def combined_uploaded_bytes(self, now_epoch: float | None = None) -> int:
        return self.local_uploaded_bytes(now_epoch=now_epoch) + self.peer_uploaded_bytes(now_epoch=now_epoch)

    def oci_remaining_bytes(self, now_epoch: float | None = None) -> int:
        """
        Return remaining bytes OCI may upload in the current 24h rolling window while
        respecting BOTH the 620 GiB OCI cap AND the 670 GiB combined cross-host ceiling.
        """
        self.assert_peer_ledgers_fresh(now_epoch=now_epoch)
        local_used = self.local_uploaded_bytes(now_epoch=now_epoch)
        peer_used = self.peer_uploaded_bytes(now_epoch=now_epoch)
        oci_rem = max(0, self.oci_daily_cap_bytes - local_used)
        combined_rem = max(0, self.combined_cap_bytes - (local_used + peer_used))
        return min(oci_rem, combined_rem)

    def can_upload(self, needed_bytes: int, now_epoch: float | None = None) -> bool:
        rem = self.oci_remaining_bytes(now_epoch=now_epoch)
        need = max(0, int(needed_bytes))
        return need <= rem

    def record_upload(
        self,
        item_id: str,
        remote_path: str,
        bytes_uploaded: int,
        *,
        tier: int = 1,
        now_epoch: float | None = None,
    ) -> dict[str, Any]:
        return self._local_ledger.record_upload(
            item_id,
            remote_path,
            bytes_uploaded,
            tier=tier,
            now_epoch=now_epoch,
        )

    def summary(self, now_epoch: float | None = None) -> dict[str, Any]:
        self.assert_peer_ledgers_fresh(now_epoch=now_epoch)
        local_used = self.local_uploaded_bytes(now_epoch=now_epoch)
        peer_used = self.peer_uploaded_bytes(now_epoch=now_epoch)
        rem = self.oci_remaining_bytes(now_epoch=now_epoch)
        return {
            "local_ledger_path": str(self.local_ledger_path),
            "peer_ledger_paths": [str(p) for p in self.peer_ledger_paths],
            "local_uploaded_bytes": local_used,
            "peer_uploaded_bytes": peer_used,
            "combined_uploaded_bytes": local_used + peer_used,
            "oci_daily_cap_bytes": self.oci_daily_cap_bytes,
            "combined_cap_bytes": self.combined_cap_bytes,
            "oci_remaining_bytes": rem,
        }


def _is_preemptible_partial_filename(name: str) -> bool:
    low = name.lower()
    if not low:
        return False
    if low.endswith(".aria2"):
        return True
    stripped = low.lstrip(".")
    parts = stripped.split(".")
    if len(parts) < 2:
        return stripped in ("part", "aria2")
    for tok in parts[1:]:
        if tok == "aria2" or tok == "part" or tok.startswith(("part_", "part-")):
            return True
        if tok.startswith("part") and (len(tok) == 4 or not tok[4].isalpha()):
            return True
    return False


def purge_interrupted_preemptible_partials(staging_root: Path | str) -> list[Path]:
    """
    Sweep stale interrupted Preemptible partials (`*.part*`, `*.aria2`, and `tmp/item_*`
    scratch directories) strictly under `/mnt/media_backups/` before resuming Drive drain.
    Never follows symlinks and never touches completed `.cram`/`.crai`/result artifacts.
    """
    root = validate_media_backups_path(staging_root, label="staging_root")
    if not root.exists():
        return []

    removed: list[Path] = []
    removed_set: set[Path] = set()

    # 1. Remove tmp/item_* directories/files directly under root/tmp and root/prestage/tmp
    for tmp_dir in (root / "tmp", root / "prestage" / "tmp"):
        if not tmp_dir.is_dir() or tmp_dir.is_symlink():
            continue
        for child in sorted(tmp_dir.iterdir()):
            if not child.name.startswith("item_") or child.is_symlink():
                continue
            validate_media_backups_path(child, label="preemptible_item_tmp")
            if child.is_dir():
                shutil.rmtree(child)
            else:
                child.unlink()
            removed.append(child)
            removed_set.add(child)

    # 2. Remove stale *.part* and *.aria2 regular files anywhere under staging_root
    for dirpath, dirnames, filenames in os.walk(root, followlinks=False):
        # Do not descend into symlinked directories
        dirnames[:] = [d for d in dirnames if not (Path(dirpath) / d).is_symlink()]
        cur_dir = Path(dirpath)
        for fname in sorted(filenames):
            if not _is_preemptible_partial_filename(fname):
                continue
            fpath = cur_dir / fname
            if fpath.is_symlink() or not fpath.is_file() or fpath in removed_set:
                continue
            validate_media_backups_path(fpath, label="preemptible_partial_file")
            fpath.unlink()
            removed.append(fpath)
            removed_set.add(fpath)

    return sorted(removed)


def _resolve_zstd_bin(zstd_bin: str | None = None) -> str:
    if zstd_bin:
        return str(zstd_bin)
    candidates = [
        shutil.which("zstd"),
        str(DEFAULT_CACHE_DIR / "conda-cli" / "bin" / "zstd"),
        "/home/palak/miniconda3/bin/zstd",
        "/usr/bin/zstd",
    ]
    for cand in candidates:
        if not cand:
            continue
        try:
            if Path(cand).is_file() and os.access(cand, os.X_OK):
                return str(cand)
        except OSError:
            continue
    raise FileNotFoundError("zstd executable not found; required to build Priority-0 .tar.zst Object Storage bundle")


def _collect_priority0_mirror_files(study_root: Path, engine_tag: str) -> list[tuple[Path, str]]:
    """
    Collect Priority-0 TSVs, JSONs, ledgers, shards, and G1-G2 golden fixtures under study_root
    for single-archive `.tar.zst` Always-Free Object Storage mirroring (never per-file spam).
    """
    collected: list[tuple[Path, str]] = []
    seen: set[Path] = set()

    def _add_file(path: Path) -> None:
        if path in seen or path.is_symlink() or not path.is_file():
            return
        if _is_preemptible_partial_filename(path.name) or path.name.endswith((".lock", ".duckdb.wal", ".tmp")):
            return
        seen.add(path)
        rel = path.relative_to(study_root).as_posix()
        collected.append((path, rel))

    run_dir = study_root / "runs" / engine_tag
    if run_dir.is_dir():
        for p in sorted(run_dir.rglob("*")):
            if p.is_symlink() or not p.is_file():
                continue
            rel_parts = p.relative_to(run_dir).parts
            if rel_parts and rel_parts[0] == "calls":
                continue
            _add_file(p)

    # Include G1-G2 goldens (skip heavy G3/G4 alignment dirs and raw BAM/CRAM payloads)
    goldens_dir = study_root / "goldens"
    if goldens_dir.is_dir():
        for p in sorted(goldens_dir.rglob("*")):
            if p.is_symlink() or not p.is_file():
                continue
            rel_parts = p.relative_to(goldens_dir).parts
            if any(part.upper().startswith(("G3", "G4")) for part in rel_parts):
                continue
            if p.suffix.lower() in (".bam", ".cram", ".fastq", ".fq"):
                continue
            _add_file(p)

    # Include study ledgers
    for ledger_name in ("checkpoint_ledger.jsonl", "drive_upload_ledger.jsonl"):
        lp = study_root / ledger_name
        if lp.is_file():
            _add_file(lp)
    logs_dir = study_root / "logs"
    if logs_dir.is_dir():
        for p in sorted(logs_dir.glob("*.jsonl")):
            _add_file(p)

    return collected


def _build_tar_zst_bundle(
    files: Sequence[tuple[Path, str]],
    output_tar_zst: Path,
    *,
    zstd_bin: str | None = None,
) -> Path:
    out_path = validate_media_backups_path(output_tar_zst, label="priority0_tar_zst")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    zstd_exe = _resolve_zstd_bin(zstd_bin)
    tmp_tar = out_path.with_name(f".{out_path.name}.{os.getpid()}.{secrets.token_hex(4)}.tar")
    tmp_zst = out_path.with_name(f".{out_path.name}.{os.getpid()}.{secrets.token_hex(4)}.zst")
    try:
        with tarfile.open(tmp_tar, "w") as tf:
            for src_path, arcname in files:
                tf.add(src_path, arcname=arcname, recursive=False)
        res = subprocess.run(
            [zstd_exe, "-q", "-f", "-3", str(tmp_tar), "-o", str(tmp_zst)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            raise RuntimeError(f"zstd compression failed (rc={res.returncode}): {res.stderr.strip()[-300:]}")
        with open(tmp_zst, "rb") as fh:
            if fh.read(4) != _ZSTD_MAGIC:
                raise RuntimeError(f"Invalid zstd magic header on {tmp_zst}")
        os.replace(tmp_zst, out_path)
        return out_path
    finally:
        tmp_tar.unlink(missing_ok=True)
        tmp_zst.unlink(missing_ok=True)


def run_priority0_fast_handoff(
    *,
    engine_tag: str,
    cache_dir: Path | str,
    oci_runner: OciCliRunner,
    object_storage_bucket: str,
    object_storage_namespace: str,
    rclone_config: Path | str,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    coordinated_ledger: CoordinatedUploadLedger | None = None,
    max_object_storage_bytes: int = MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES,
    zstd_bin: str | None = None,
    rclone_bin: str | None = None,
    now_epoch: float | None = None,
    dry_run: bool = False,
) -> Priority0HandoffReport:
    """
    Execute Priority-0 fast handoff (<30m):
    1. Sync `runs/<engine_tag>/` (incl. `$RUN_ROOT/shards/`) and `goldens/` to Google Drive.
    2. Query live OCI Object Storage bucket `approximateSize` via `oci os bucket get --fields approximateSize`.
    3. Bundle Priority-0 TSVs/JSONs/shards/ledgers/G1-G2 into a single `.tar.zst` archive.
    4. Fail closed if `live_bytes + bundle_bytes > 9_000_000_000` (9.0 GB decimal Always-Free cap).
    5. Upload `.tar.zst` via `oci os object put --force`.
    """
    tag = _validate_engine_tag(engine_tag)
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    cap_bytes = int(max_object_storage_bytes)
    if cap_bytes <= 0 or cap_bytes > MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES:
        raise ValueError(
            f"max_object_storage_bytes ({cap_bytes}) must be in (0, {MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES}]"
        )
    if not str(object_storage_bucket or "").strip() or not str(object_storage_namespace or "").strip():
        raise ValueError("object_storage_bucket and object_storage_namespace must be non-empty")

    if not dry_run:
        _check_rclone_token_age(conf_path, remote=remote, now_epoch=now_epoch)

    max_daily_bytes = (
        coordinated_ledger.oci_remaining_bytes(now_epoch=now_epoch)
        if coordinated_ledger is not None
        else OCI_MAX_DAILY_UPLOAD_BYTES
    )
    rclone_flags = tuple(build_drain_rclone_args())
    drain_env = _build_bounded_drain_env()
    warnings: list[str] = []

    run_dir = study_root / "runs" / tag
    if run_dir.is_dir():
        drive_runs_res = sync_run_artifacts_to_drive(
            tag,
            cache_dir=study_root,
            remote=remote,
            remote_prefix=remote_prefix,
            rclone_config=conf_path,
            rclone_bin=rclone_bin,
            max_daily_upload_bytes=max_daily_bytes,
            qos_probe_fn=cloud_unthrottled_qos_probe,
            ignore_blackout=True,
            dry_run=dry_run,
            env=drain_env,
            rclone_flags=rclone_flags,
        )
    else:
        warnings.append(f"Run directory absent for {tag}: {run_dir}")
        drive_runs_res = {"engine_tag": tag, "local_dir": str(run_dir), "ok": True, "skipped_missing": True}

    shards_dir = run_dir / "shards"
    drive_shards_res: dict[str, Any] | None = (
        {
            "shards_dir": str(shards_dir),
            "included_in_run_sync": True,
            "files_count": sum(1 for p in shards_dir.rglob("*") if p.is_file() and not p.is_symlink()),
        }
        if shards_dir.is_dir()
        else None
    )

    drive_goldens_res = sync_goldens_to_drive(
        cache_dir=study_root,
        remote=remote,
        remote_prefix=remote_prefix,
        rclone_config=conf_path,
        rclone_bin=rclone_bin,
        max_daily_upload_bytes=max_daily_bytes,
        qos_probe_fn=cloud_unthrottled_qos_probe,
        ignore_blackout=True,
        dry_run=dry_run,
        env=drain_env,
        rclone_flags=rclone_flags,
    )

    # Query live Always-Free Object Storage bucket approximateSize BEFORE bundling/upload
    bucket_resp = oci_runner.run_json(
        [
            "os",
            "bucket",
            "get",
            "--namespace-name",
            object_storage_namespace,
            "--bucket-name",
            object_storage_bucket,
            "--fields",
            "approximateSize",
        ]
    )
    bucket_data = bucket_resp.get("data") if isinstance(bucket_resp, Mapping) else {}
    if not isinstance(bucket_data, Mapping):
        bucket_data = {}
    raw_approx = bucket_data.get("approximate-size")
    if raw_approx is None:
        raw_approx = bucket_data.get("approximateSize")
    live_bytes = max(0, int(raw_approx or 0))

    mirror_files = _collect_priority0_mirror_files(study_root, tag)
    bundle_path = study_root / "tmp" / f"priority0_{tag}.tar.zst"
    _build_tar_zst_bundle(mirror_files, bundle_path, zstd_bin=zstd_bin)
    bundle_bytes = int(bundle_path.stat().st_size)
    projected_total = live_bytes + bundle_bytes

    if projected_total > cap_bytes:
        raise RuntimeError(
            f"Refusing Always-Free Object Storage upload: live {live_bytes} B + bundle {bundle_bytes} B = "
            f"{projected_total} B exceeds {cap_bytes} B (9.0 GB decimal cap; 9_000_000_000 bytes)"
        )

    object_name = f"priority0/{tag}/priority0_{tag}.tar.zst"
    uploaded = False
    if not dry_run:
        oci_runner.run_json(
            [
                "os",
                "object",
                "put",
                "--namespace-name",
                object_storage_namespace,
                "--bucket-name",
                object_storage_bucket,
                "--name",
                object_name,
                "--file",
                str(bundle_path),
                "--force",
            ]
        )
        uploaded = True

    overall_ok = bool(drive_runs_res.get("ok", False)) and bool(drive_goldens_res.get("ok", False))
    return Priority0HandoffReport(
        engine_tag=tag,
        drive_runs_result=drive_runs_res,
        drive_shards_result=drive_shards_res,
        drive_goldens_result=drive_goldens_res,
        object_storage_bucket=object_storage_bucket,
        object_storage_namespace=object_storage_namespace,
        object_storage_live_bytes=live_bytes,
        bundle_path=str(bundle_path),
        bundle_bytes=bundle_bytes,
        projected_total_object_storage_bytes=projected_total,
        object_storage_object_name=object_name,
        object_storage_uploaded=uploaded,
        dry_run=dry_run,
        ok=overall_ok,
        warnings=tuple(warnings),
    )


def _extract_dict_sq_md5(ref_fasta: Path | None) -> dict[str, str]:
    if ref_fasta is None:
        return {}
    candidates = [ref_fasta.with_suffix(".dict"), Path(f"{ref_fasta}.dict")]
    for dict_p in candidates:
        if not dict_p.is_file():
            continue
        out: dict[str, str] = {}
        try:
            for ln in dict_p.read_text(encoding="utf-8", errors="replace").splitlines():
                if not ln.startswith("@SQ\t"):
                    continue
                kv = dict(tok.split(":", 1) for tok in ln.split("\t")[1:] if ":" in tok)
                sn = kv.get("SN")
                m5 = kv.get("M5")
                if sn and m5:
                    out[sn] = m5.lower()
        except OSError:
            continue
        if out:
            return out
    return {}


def _resolve_bundle_remote_target(
    local_path: Path,
    item: Mapping[str, Any],
    *,
    remote: str,
    remote_prefix: str,
    prestage_dir: Path | str | None = None,
) -> str:
    if prestage_dir is not None:
        return _remote_target_for_prestage_file(local_path, Path(prestage_dir), remote, remote_prefix)
    dest_raw = str(item.get("dest") or "").strip()
    if not dest_raw:
        raise ValueError(f"Cannot resolve remote target without prestage_dir or item.dest for {local_path}")
    cleaned = dest_raw[len("prestage/") :] if dest_raw.startswith("prestage/") else dest_raw
    dest_posix = PurePosixPath(cleaned)
    if dest_posix.is_absolute() or ".." in dest_posix.parts:
        raise ValueError(f"Unsafe item.dest: {dest_raw!r}")
    if local_path.name == dest_posix.name:
        rel = dest_posix.as_posix()
    else:
        rel = (dest_posix.parent / local_path.name).as_posix()
    return f"{_remote_prestage_root(remote, remote_prefix)}/{rel.lstrip('/')}"


def verify_bundle_remote_md5_and_sq_m5(
    item: Mapping[str, Any],
    bundle_paths: Sequence[Path],
    *,
    rclone_config: Path | str,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    ref_fasta: Path | None = None,
    prestage_dir: Path | str | None = None,
    expected_sq_md5: Mapping[str, str] | None = None,
    rclone_bin: str | None = None,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """
    Unified pre-delete verification gate across ALL files returned by `collect_item_bundle_paths`:
    1. `rclone lsjson --hash --files-only` verifying exact byte size and non-empty matching MD5
       on EVERY file in `bundle_paths` (including `.crai`, `.bai`, `.tbi`, `.fai`, `.ht2` sidecars).
    2. Single-ID uniqueness enforcement (auto-invoking `rclone dedupe --dedupe-mode newest
       --non-interactive` if duplicate Drive objects exist, failing closed if duplicates remain).
    3. `validate_sq_m5_preflight` on `.cram` (and `.bam`) artifacts in `bundle_paths`.
    """
    item_id = str(item.get("id") or item.get("dest") or "")
    conf_path = validate_media_backups_path(rclone_config, label="rclone_config")
    run_env = _build_bounded_drain_env(env)
    run_env["RCLONE_CONFIG"] = str(conf_path)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    errors: list[str] = []
    verified_files: list[dict[str, Any]] = []
    sq_m5_checked: list[str] = []
    dedupe_invoked = False

    if not bundle_paths:
        return {
            "item_id": item_id,
            "verified": False,
            "files_verified": [],
            "sq_m5_checked": [],
            "dedupe_invoked": False,
            "errors": [f"{item_id}: empty bundle_paths"],
        }

    for raw_path in bundle_paths:
        local_p = validate_media_backups_path(raw_path, label="bundle_file")
        if local_p.is_symlink() or not local_p.is_file() or local_p.stat().st_size <= 0:
            errors.append(f"{item_id}: missing or empty local bundle file: {local_p}")
            continue

        local_sz = int(local_p.stat().st_size)
        local_md5 = _md5_file(local_p)
        try:
            remote_target = _resolve_bundle_remote_target(
                local_p,
                item,
                remote=remote,
                remote_prefix=remote_prefix,
                prestage_dir=prestage_dir,
            )
        except ValueError as exc:
            errors.append(f"{item_id}: {exc}")
            continue

        ls_cmd = [rc_bin, "lsjson", "--config", str(conf_path), "--hash", "--files-only", remote_target]
        ls_res = runner(ls_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=run_env, check=False)
        if ls_res.returncode != 0:
            err = redact_secret_text((ls_res.stderr or "").strip()[-300:])
            errors.append(f"{item_id}: rclone lsjson failed for {local_p.name} (rc={ls_res.returncode}): {err}")
            continue

        try:
            parsed = json.loads(ls_res.stdout or "[]")
        except ValueError as exc:
            errors.append(f"{item_id}: invalid JSON from rclone lsjson for {local_p.name}: {exc}")
            continue
        if not isinstance(parsed, list):
            errors.append(f"{item_id}: non-list JSON from rclone lsjson for {local_p.name}")
            continue

        file_deduped = False
        if len(parsed) > 1:
            remote_parent = remote_target.rsplit("/", 1)[0]
            dedupe_invoked = True
            file_deduped = True
            runner(
                [
                    rc_bin,
                    "dedupe",
                    "--config",
                    str(conf_path),
                    "--dedupe-mode",
                    "newest",
                    "--non-interactive",
                    remote_parent,
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                env=run_env,
                check=False,
            )
            ls_res = runner(ls_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=run_env, check=False)
            if ls_res.returncode != 0:
                err = redact_secret_text((ls_res.stderr or "").strip()[-300:])
                errors.append(f"{item_id}: post-dedupe rclone lsjson failed for {local_p.name}: {err}")
                continue
            try:
                parsed = json.loads(ls_res.stdout or "[]")
            except ValueError as exc:
                errors.append(f"{item_id}: invalid post-dedupe JSON for {local_p.name}: {exc}")
                continue

        if not isinstance(parsed, list) or len(parsed) != 1 or not isinstance(parsed[0], Mapping):
            errors.append(
                f"{item_id}: expected exactly 1 unique remote object at {remote_target}, got {len(parsed) if isinstance(parsed, list) else 'invalid'}"
            )
            continue

        entry = parsed[0]
        rem_sz = int(entry.get("Size", -1))
        if rem_sz != local_sz:
            errors.append(f"{item_id}: remote size mismatch for {local_p.name}: remote={rem_sz} != local={local_sz}")
            continue

        hashes = entry.get("Hashes") if isinstance(entry.get("Hashes"), Mapping) else {}
        rem_md5 = str((hashes or {}).get("md5") or (hashes or {}).get("MD5") or "").strip().lower()
        if not rem_md5:
            errors.append(f"{item_id}: missing remote MD5 hash for {local_p.name} at {remote_target}")
            continue
        if rem_md5 != local_md5:
            errors.append(
                f"{item_id}: remote MD5 mismatch for {local_p.name}: remote={rem_md5} != local={local_md5}"
            )
            continue

        verified_files.append(
            {
                "path": str(local_p),
                "remote_target": remote_target,
                "size": local_sz,
                "md5": local_md5,
                "remote_id": str(entry.get("ID") or ""),
                "deduped": file_deduped,
            }
        )

    # @SQ M5 preflight check on every .cram (and .bam) artifact in bundle_paths
    sq_map: Mapping[str, str] | None = expected_sq_md5 or item.get("expected_sq_md5_subset")
    if not sq_map and ref_fasta is not None:
        sq_map = _extract_dict_sq_md5(Path(ref_fasta))

    for raw_path in bundle_paths:
        local_p = Path(raw_path)
        if local_p.suffix.lower() not in (".cram", ".bam"):
            continue
        if not sq_map:
            errors.append(f"{item_id}: missing expected_sq_md5 for @SQ M5 preflight on {local_p.name}")
            continue
        sq_env = dict(run_env)
        if ref_fasta is not None:
            sq_env["REF_PATH"] = str(Path(ref_fasta).parent)
        try:
            validate_sq_m5_preflight(local_p, sq_map, env=sq_env)
            sq_m5_checked.append(str(local_p))
        except Exception as exc:  # noqa: BLE001
            errors.append(f"{item_id}: @SQ M5 preflight failed on {local_p.name}: {exc}")

    return {
        "item_id": item_id,
        "verified": len(errors) == 0,
        "files_verified": verified_files,
        "sq_m5_checked": sq_m5_checked,
        "dedupe_invoked": dedupe_invoked,
        "errors": errors,
    }


def _sync_cycle_ledger_into_coordinated(
    cycle_ledger_path: Path,
    coordinated_ledger: CoordinatedUploadLedger,
) -> int:
    if not cycle_ledger_path.is_file():
        return 0
    merged_bytes = 0
    for rec in RollingUploadLedger(cycle_ledger_path).load_entries():
        b = int(rec.get("bytes_uploaded") or 0)
        if b <= 0:
            continue
        coordinated_ledger.record_upload(
            str(rec.get("item_id") or "CYCLE"),
            str(rec.get("remote_path") or ""),
            b,
            tier=int(rec.get("tier") or 1),
            now_epoch=float(rec.get("timestamp") or time.time()),
        )
        merged_bytes += b
    return merged_bytes


def run_priority_drive_drain_cycle(
    *,
    pod_volume_map: Mapping[str, str],
    manifest_path: Path | str,
    cache_dir: Path | str,
    coordinated_ledger: CoordinatedUploadLedger,
    oci_runner: OciCliRunner,
    rclone_config: Path | str,
    protected_volume_ocids: Sequence[str] = (),
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_bin: str | None = None,
    root_mount_path: Path | str = "/",
    min_root_free_bytes: int = MIN_A1_ROOT_FREE_BYTES,
    max_token_age_sec: float = MAX_OAUTH_TOKEN_AGE_SEC,
    min_expiry_remaining_sec: float = MIN_OAUTH_EXPIRY_REMAINING_SEC,
    per_file_max_attempts: int = 3,
    per_file_retry_backoff_sec: float = 15.0,
    retry_sleep_fn: Callable[[float], None] = time.sleep,
    now_epoch: float | None = None,
    statvfs_fn: Callable[[Path | str], Any] = os.statvfs,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    volume_mount_root: Path | str = DEFAULT_VOLUME_MOUNT_ROOT,
    volume_attachments: Mapping[str, Mapping[str, Any]] | None = None,
    compartment_ocid: str | None = None,
    head_instance_ocid: str | None = None,
    mount_volume_fn: Callable[..., Path] | None = None,
    unmount_volume_fn: Callable[..., None] | None = None,
    dry_run: bool = False,
) -> DrainCycleReport:
    """
    Execute a gentle, bounded-duration (`--bwlimit 15M --drive-chunk-size 64M --drive-upload-cutoff 64M
    --tpslimit 2.0 --tpslimit-burst 2 --transfers 1 --max-duration 180m --cutoff-mode=soft`) A1.Flex Drive drain cycle:
    1. Enforce `>= 40 GiB` free on `/`, `< 45m` OAuth token age (`>= 50m` TTL + `64M` chunks +
       per-invocation `0600` tmpfs copy for `>= 40 GiB` files), and fail-closed peer ledger freshness.
    2. Split comma-joined `vardictrust_pod` tags and mount attached `0-VPU` staging volumes at
       `/mnt/media_backups/oci_volumes/<wid>` when `volume_attachments` are supplied.
    3. Purge stale Preemptible partials (`*.part*`, `*.aria2`, `tmp/item_*`).
    4. Drain Priority-1 (Tier-1) pod items + VDB cSRA `refseq` strictly BEFORE Priority-2 (Tier-2),
       passing `max_daily_upload_bytes=coordinated_ledger.oci_remaining_bytes()` into `drive_archive.py`.
    5. Run unified `collect_item_bundle_paths` + `verify_bundle_remote_md5_and_sq_m5` (+ single-ID
       `dedupe`) across EVERY Tier-1/2 item of each pod; unmount -> explicit detach -> issue
       `oci bv volume delete --force` ONLY when ALL pods mapped to a `0-VPU` volume are 100% verified
       and the volume is not protected.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    now = time.time() if now_epoch is None else float(now_epoch)
    norm_pod_volume_map = normalize_pod_volume_map(pod_volume_map)

    # 1. Root filesystem headroom check (>= 40 GiB free on /)
    st = statvfs_fn(root_mount_path)
    root_free_bytes = int(st.f_bavail) * int(st.f_frsize)
    if root_free_bytes < int(min_root_free_bytes):
        raise RuntimeError(
            f"A1.Flex root filesystem free space {root_free_bytes / (1024**3):.2f} GiB "
            f"< required {int(min_root_free_bytes) / (1024**3):.2f} GiB ({root_mount_path})"
        )

    # 2. OAuth token age check (< 45m; fail-closed on live drain, warn-only on dry_run)
    warnings: list[str] = []
    if dry_run:
        if conf_path.is_file():
            token_age_sec = max(0.0, now - float(conf_path.stat().st_mtime))
            if token_age_sec >= float(max_token_age_sec):
                warnings.append(
                    f"Dry-run warning: rclone OAuth config age {token_age_sec:.1f}s >= {float(max_token_age_sec):.1f}s"
                )
        else:
            token_age_sec = -1.0
            warnings.append(f"Dry-run warning: rclone.conf not yet materialized at {conf_path}")
    else:
        token_age_sec = _check_rclone_token_age(
            conf_path,
            max_token_age_sec=max_token_age_sec,
            min_expiry_remaining_sec=min_expiry_remaining_sec,
            remote=remote,
            now_epoch=now,
        )

    # 3. Fail-closed coordinated peer ledger check
    coordinated_ledger.oci_remaining_bytes(now_epoch=now)

    # 3b. Mount attached 0-VPU staging volumes at /mnt/media_backups/oci_volumes/<wid> when supplied
    eff_vol_meta: dict[str, dict[str, Any]] = {
        str(k): dict(v) for k, v in (volume_attachments or {}).items()
    }
    if not eff_vol_meta and compartment_ocid and head_instance_ocid and not dry_run:
        try:
            disc_map, disc_meta = discover_attached_staging_volumes(
                oci_runner,
                compartment_ocid=compartment_ocid,
                instance_ocid=head_instance_ocid,
            )
            eff_vol_meta = disc_meta
            if not norm_pod_volume_map:
                norm_pod_volume_map = disc_map
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"discover_attached_staging_volumes failed: {redact_secret_text(str(exc))}")

    mount_fn = mount_volume_fn or (
        lambda dev, mp, **kw: mount_attached_staging_volume(dev, mp, subprocess_runner=subprocess_runner, **kw)
    )
    unmount_fn = unmount_volume_fn or (
        lambda mp, **kw: unmount_staging_volume(mp, subprocess_runner=subprocess_runner, **kw)
    )
    mounted_vol_dirs: dict[str, Path] = {}
    if eff_vol_meta and not dry_run:
        mnt_root = validate_media_backups_path(volume_mount_root, label="volume_mount_root")
        for vol_ocid in sorted(set(norm_pod_volume_map.values())):
            meta = eff_vol_meta.get(vol_ocid)
            if not meta:
                continue
            wid = _sanitize_volume_worker_id(str(meta.get("worker_id") or ""), vol_ocid)
            mp = validate_media_backups_path(mnt_root / wid, label="staging_volume_mount_point")
            dev_hint = str(meta.get("device") or "").strip()
            lbl = f"vt_{wid}"[:16]
            mounted_vol_dirs[vol_ocid] = Path(mount_fn(dev_hint, mp, volume_label=lbl))

    # 4. Purge interrupted Preemptible partials before resuming drain
    purged_paths: list[Path] = []
    if not dry_run:
        purged_paths.extend(purge_interrupted_preemptible_partials(study_root))
        for mnt_dir in mounted_vol_dirs.values():
            if mnt_dir.is_dir():
                purged_paths.extend(purge_interrupted_preemptible_partials(mnt_dir))

    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    raw_references = dict(manifest.get("references") or {})
    all_items = [dict(it) for it in (manifest.get("items") or [])]

    pod_tier1: dict[str, list[dict[str, Any]]] = {}
    pod_tier2: dict[str, list[dict[str, Any]]] = {}
    for pod_id in norm_pod_volume_map:
        pod_items = [it for it in all_items if str(it.get("pod_id") or "") == pod_id]
        pod_tier1[pod_id] = [it for it in pod_items if classify_item_prep_tier(it) == 1]
        pod_tier2[pod_id] = [it for it in pod_items if classify_item_prep_tier(it) == 2]

    def _pod_cache_and_prestage(pod_id: str) -> tuple[Path, Path]:
        vol_ocid = norm_pod_volume_map.get(pod_id, "")
        mnt_dir = mounted_vol_dirs.get(vol_ocid)
        if mnt_dir is not None:
            return mnt_dir, mnt_dir / "prestage"
        return study_root, prestage_dir

    rclone_flags = tuple(build_drain_rclone_args())
    drain_env = _build_bounded_drain_env()
    # Always resolve rclone/samtools from the head VM's study_root (e.g., aarch64 drain_a1),
    # never from a mounted x86_64 worker staging volume's conda-cli/bin/ (Exec format error).
    head_rclone_env = _build_rclone_env(study_root, conf_path, base_env=drain_env, materialize=False)
    eff_rclone_bin = rclone_bin or _resolve_rclone_bin(None, head_rclone_env)
    pod_results: dict[str, dict[str, Any]] = {}

    def _pre_file_oauth_gate(_local_file: Path, _remote_target: str, sz: int) -> None:
        if dry_run:
            return
        eff_min_expiry = (
            max(float(min_expiry_remaining_sec), LARGE_UPLOAD_MIN_OAUTH_EXPIRY_SEC)
            if int(sz) >= LARGE_UPLOAD_THRESHOLD_BYTES
            else float(min_expiry_remaining_sec)
        )
        _check_rclone_token_age(
            conf_path,
            max_token_age_sec=max_token_age_sec,
            min_expiry_remaining_sec=eff_min_expiry,
            remote=remote,
            now_epoch=now_epoch,
        )

    def _run_pod_tier_archive(pod_id: str, items_subset: list[dict[str, Any]]) -> dict[str, Any]:
        rem_bytes = coordinated_ledger.oci_remaining_bytes(now_epoch=now)
        pod_cache, _ = _pod_cache_and_prestage(pod_id)
        cycle_ledger = study_root / "tmp" / f"oci_drain_cycle_{pod_id}_{os.getpid()}_{secrets.token_hex(4)}.jsonl"
        try:
            res = archive_pod_items_to_drive(
                pod_id=pod_id,
                items=items_subset,
                cache_dir=pod_cache,
                manifest_path=Path(manifest_path),
                remote=remote,
                remote_prefix=remote_prefix,
                rclone_config=conf_path,
                rclone_bin=eff_rclone_bin,
                verify_remote=True,
                max_daily_upload_bytes=rem_bytes,
                upload_ledger_path=cycle_ledger,
                qos_probe_fn=cloud_unthrottled_qos_probe,
                ignore_blackout=True,
                dry_run=dry_run,
                env=drain_env,
                rclone_flags=rclone_flags,
                pre_file_transfer_hook=_pre_file_oauth_gate,
                per_file_max_attempts=per_file_max_attempts,
                per_file_retry_backoff_sec=per_file_retry_backoff_sec,
                retry_sleep_fn=retry_sleep_fn,
            )
            _sync_cycle_ledger_into_coordinated(cycle_ledger, coordinated_ledger)
            return res
        finally:
            cycle_ledger.unlink(missing_ok=True)
            cycle_ledger.with_suffix(cycle_ledger.suffix + ".lock").unlink(missing_ok=True)

    # Pass 1: Priority-1 (Tier-1) pod items strictly BEFORE Priority-2
    for pod_id in norm_pod_volume_map:
        t1_items = pod_tier1.get(pod_id) or []
        if not t1_items:
            continue
        pod_results.setdefault(pod_id, {})["tier1"] = _run_pod_tier_archive(pod_id, t1_items)

    # Push VDB cSRA refseq cache right after Tier-1 and BEFORE Tier-2
    refseq_cycle_ledger = study_root / "tmp" / f"oci_drain_refseq_{os.getpid()}_{secrets.token_hex(4)}.jsonl"
    try:
        refseq_result = sync_csra_refseq_cache_with_drive(
            direction="push",
            cache_dir=study_root,
            remote=remote,
            remote_prefix=remote_prefix,
            rclone_config=conf_path,
            rclone_bin=eff_rclone_bin,
            max_daily_upload_bytes=coordinated_ledger.oci_remaining_bytes(now_epoch=now),
            upload_ledger_path=refseq_cycle_ledger,
            qos_probe_fn=cloud_unthrottled_qos_probe,
            ignore_blackout=True,
            dry_run=dry_run,
            env=drain_env,
            rclone_flags=rclone_flags,
        )
        _sync_cycle_ledger_into_coordinated(refseq_cycle_ledger, coordinated_ledger)
    finally:
        refseq_cycle_ledger.unlink(missing_ok=True)
        refseq_cycle_ledger.with_suffix(refseq_cycle_ledger.suffix + ".lock").unlink(missing_ok=True)

    # Pass 2: Priority-2 (Tier-2) pod items
    for pod_id in norm_pod_volume_map:
        t2_items = pod_tier2.get(pod_id) or []
        if not t2_items:
            continue
        pod_results.setdefault(pod_id, {})["tier2"] = _run_pod_tier_archive(pod_id, t2_items)

    # Pass 3: Unified remote MD5 + single-ID dedupe + @SQ M5 verification per pod before volume delete
    verified_pods: list[str] = []
    unverified_pods: dict[str, list[str]] = {}

    for pod_id in norm_pod_volume_map:
        pod_errs: list[str] = []
        tier12_items = (pod_tier1.get(pod_id) or []) + (pod_tier2.get(pod_id) or [])
        if not tier12_items:
            pod_errs.append(f"{pod_id}: no Tier-1/2 items found in manifest; refusing blind volume delete")

        # Check archive results for failures or daily-cap deferrals
        for tier_label, arch_res in (pod_results.get(pod_id) or {}).items():
            if not arch_res.get("ok", False):
                pod_errs.append(f"{pod_id}/{tier_label}: archive failed: {arch_res.get('failed')}")
            if arch_res.get("deferred_daily_cap"):
                pod_errs.append(f"{pod_id}/{tier_label}: deferred by 24h upload cap")
            if arch_res.get("deferred_tier2_quota"):
                pod_errs.append(f"{pod_id}/{tier_label}: deferred by Drive free-space quota")

        if not dry_run:
            pod_cache, pod_prestage = _pod_cache_and_prestage(pod_id)
            pod_references = _remap_references_for_staging(
                raw_references,
                DEFAULT_CACHE_DIR / "prestage",
                pod_prestage,
            )
            for item in tier12_items:
                iid = str(item.get("id") or item.get("dest") or "")
                dest_raw = str(item.get("dest") or "")
                try:
                    dest_path = _resolve_dest_lexical(dest_raw, pod_prestage)
                    bundle_paths = collect_item_bundle_paths(dest_path, item, pod_references, pod_cache, pod_prestage)
                    req_paths, _ = _enumerate_item_bundle_candidates(
                        dest_path, item, pod_references, pod_cache, pod_prestage
                    )
                except ValueError as exc:
                    pod_errs.append(f"{iid}: bundle collection failed: {exc}")
                    continue

                missing_req = [
                    p.name for p in req_paths if p.is_symlink() or not p.is_file() or p.stat().st_size <= 0
                ]
                if missing_req:
                    pod_errs.append(f"{iid}: missing required local bundle file(s): {', '.join(missing_req)}")
                    continue

                ref_entry = pod_references.get(str(item.get("ref_fasta_id") or ""), {})
                ref_fasta = Path(ref_entry["fasta_path"]) if isinstance(ref_entry, Mapping) and ref_entry.get("fasta_path") else None
                exp_sq = item.get("expected_sq_md5_subset") or (
                    ref_entry.get("expected_sq_md5_subset") if isinstance(ref_entry, Mapping) else None
                )
                vres = verify_bundle_remote_md5_and_sq_m5(
                    item,
                    bundle_paths,
                    rclone_config=conf_path,
                    remote=remote,
                    remote_prefix=remote_prefix,
                    ref_fasta=ref_fasta,
                    prestage_dir=pod_prestage,
                    expected_sq_md5=exp_sq,
                    rclone_bin=eff_rclone_bin,
                    env=head_rclone_env,
                    runner=subprocess_runner,
                )
                if not vres.get("verified", False):
                    pod_errs.extend(vres.get("errors") or [f"{iid}: verification failed"])

        if pod_errs:
            unverified_pods[pod_id] = pod_errs
        else:
            verified_pods.append(pod_id)

    # Pass 4: Group volume deletion by volume_ocid so shared chain volumes delete ONLY if ALL mapped pods verified.
    # Enforce strict unmount -> explicit detach -> bv volume delete --force ordering!
    protected_set = {str(v) for v in protected_volume_ocids if str(v).strip()}
    vol_to_pods: dict[str, list[str]] = {}
    for pod_id, vol_ocid in norm_pod_volume_map.items():
        vol_to_pods.setdefault(str(vol_ocid), []).append(pod_id)

    deleted_volumes: list[str] = []
    skipped_protected: list[str] = []
    verified_pod_set = set(verified_pods)

    for vol_ocid, mapped_pods in vol_to_pods.items():
        if not all(p in verified_pod_set for p in mapped_pods):
            warnings.append(
                f"Preserving volume {vol_ocid}: unverified pod(s) {[p for p in mapped_pods if p not in verified_pod_set]}"
            )
            continue
        if vol_ocid in protected_set:
            skipped_protected.append(vol_ocid)
            continue
        if not dry_run:
            mnt_dir = mounted_vol_dirs.get(vol_ocid)
            if mnt_dir is not None:
                unmount_fn(mnt_dir)
            meta = eff_vol_meta.get(vol_ocid) or {}
            att_id = str(meta.get("attachment_ocid") or "").strip()
            if att_id or compartment_ocid:
                _detach_volume_attachments_for_volume(
                    oci_runner,
                    vol_ocid,
                    attachment_ocids=(att_id,) if att_id else (),
                    compartment_ocid=compartment_ocid,
                    sleep_fn=retry_sleep_fn,
                )
            oci_runner.run_json(["bv", "volume", "delete", "--volume-id", vol_ocid, "--force"])
            deleted_volumes.append(vol_ocid)

    rem_after = coordinated_ledger.oci_remaining_bytes(now_epoch=now)
    return DrainCycleReport(
        purged_partials=tuple(str(p) for p in purged_paths),
        refseq_result=refseq_result,
        pod_results=pod_results,
        verified_pods=tuple(verified_pods),
        unverified_pods=unverified_pods,
        deleted_volume_ocids=tuple(deleted_volumes),
        skipped_protected_volumes=tuple(skipped_protected),
        remaining_oci_daily_bytes=rem_after,
        root_free_bytes=root_free_bytes,
        token_age_sec=round(token_age_sec, 3),
        rclone_transfer_flags=rclone_flags,
        dry_run=dry_run,
        ok=(len(unverified_pods) == 0 and bool(refseq_result.get("ok", True))),
        warnings=tuple(warnings),
    )


@dataclass(frozen=True)
class DrainDaemonReport:
    """Structured receipt from the continuous resilient OCI head-node Drive drain daemon."""

    state: str
    cycles_run: int
    oauth_waits: int
    quota_cooldowns: int
    transient_retries: int
    verified_pods: tuple[str, ...]
    remaining_unverified_pods: dict[str, list[str]]
    deleted_volume_ocids: tuple[str, ...]
    status_path: str
    last_cycle_report: DrainCycleReport | None
    dry_run: bool
    ok: bool
    warnings: tuple[str, ...] = ()
    events_log_path: str = ""
    last_error_reason: str | None = None
    last_error_state: str | None = None
    last_error_timestamp: float | None = None


def _redact_drain_text(text: str) -> str:
    """Redact OAuth tokens, client secrets, and Bearer credentials before status/event/stderr logging."""
    out = redact_secret_text(str(text))
    return re.sub(r"(?i)(Bearer\s+)[A-Za-z0-9._~+/=-]{8,}", r"\1<REDACTED>", out)


def _redact_json_value(val: Any) -> Any:
    if isinstance(val, str):
        return _redact_drain_text(val)
    if isinstance(val, Mapping):
        return {str(k): _redact_json_value(v) for k, v in val.items()}
    if isinstance(val, (list, tuple)):
        return [_redact_json_value(v) for v in val]
    return val


def _write_drain_status_atomic(status_path: Path, payload: Mapping[str, Any]) -> None:
    status_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = status_path.with_name(f".{status_path.name}.{os.getpid()}.{secrets.token_hex(4)}.tmp")
    redacted_payload = _redact_json_value(dict(payload))
    raw = _redact_drain_text(json.dumps(redacted_payload, indent=2, sort_keys=True, default=str)) + "\n"
    fd = os.open(str(tmp), os.O_CREAT | os.O_TRUNC | os.O_WRONLY, 0o600)
    try:
        fh = os.fdopen(fd, "wb")
    except Exception:
        os.close(fd)
        raise
    with fh:
        fh.write(raw.encode("utf-8"))
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, status_path)


def _append_drain_event_jsonl(events_log_path: Path, event_payload: Mapping[str, Any]) -> str:
    """Append one redacted single-line JSONL event record (0600, fsynced) to `oci_drain_events.jsonl`."""
    events_log_path.parent.mkdir(parents=True, exist_ok=True)
    redacted_payload = _redact_json_value(dict(event_payload))
    line = _redact_drain_text(
        json.dumps(redacted_payload, sort_keys=True, separators=(",", ":"), default=str)
    )
    line = line.replace("\r", " ").replace("\n", " ")
    fd = os.open(str(events_log_path), os.O_CREAT | os.O_APPEND | os.O_WRONLY, 0o600)
    try:
        fh = os.fdopen(fd, "ab")
    except Exception:
        os.close(fd)
        raise
    with fh:
        fh.write((line + "\n").encode("utf-8"))
        fh.flush()
        os.fsync(fh.fileno())
    return line


def _emit_drain_stderr_line(
    *,
    state: str,
    event: str,
    cycle: int,
    reason: str,
    timestamp: float,
    extra: Mapping[str, Any] | None = None,
) -> str:
    """Emit one redacted single-line diagnostic to stderr so systemd journald captures every pause/error."""
    clean_reason = " ".join(_redact_drain_text(reason).splitlines()).strip()
    parts = [
        "[oci-drain]",
        f"state={state}",
        f"event={event}",
        f"cycle={cycle}",
        f"ts={timestamp:.3f}",
    ]
    if extra:
        for k in sorted(extra):
            v = extra[k]
            if v is not None:
                parts.append(f"{k}={_redact_drain_text(str(v))}")
    parts.append(f"reason={clean_reason}")
    line = _redact_drain_text(" ".join(parts)).replace("\r", " ").replace("\n", " ")
    print(line, file=sys.stderr, flush=True)
    return line


def _is_peer_ledger_pause_error(exc: Exception) -> bool:
    msg = str(exc).lower()
    return "peer upload ledger is missing" in msg or "peer upload ledger is stale" in msg


def _report_hit_daily_quota(report: DrainCycleReport) -> bool:
    if report.remaining_oci_daily_bytes <= 0:
        return True
    for tiers in (report.pod_results or {}).values():
        if not isinstance(tiers, Mapping):
            continue
        for res in tiers.values():
            if not isinstance(res, Mapping):
                continue
            if res.get("quota_cooldown_triggered"):
                return True
            if res.get("deferred_daily_cap"):
                return True
    return False


def _summarize_daily_quota_reason(report: DrainCycleReport) -> str:
    details: list[str] = []
    for pod_id, tiers in sorted((report.pod_results or {}).items()):
        if not isinstance(tiers, Mapping):
            continue
        for tier_label, res in sorted(tiers.items()):
            if not isinstance(res, Mapping):
                continue
            if res.get("quota_cooldown_triggered"):
                details.append(f"{pod_id}/{tier_label}:quota_cooldown_triggered")
            for item_rec in (res.get("deferred_daily_cap") or []):
                if isinstance(item_rec, Mapping):
                    iid = str(item_rec.get("id") or "")
                    rsn = str(item_rec.get("reason") or "deferred_daily_cap")
                    details.append(f"{pod_id}/{tier_label}:{iid}({rsn})" if iid else f"{pod_id}/{tier_label}:{rsn}")
                else:
                    details.append(f"{pod_id}/{tier_label}:{item_rec}")
    suffix = f"; details={', '.join(details)}" if details else ""
    return f"remaining_oci_daily_bytes={report.remaining_oci_daily_bytes}{suffix}"


def run_resilient_drain_daemon(
    *,
    pod_volume_map: Mapping[str, str],
    manifest_path: Path | str,
    cache_dir: Path | str,
    coordinated_ledger: CoordinatedUploadLedger,
    oci_runner: OciCliRunner,
    rclone_config: Path | str,
    pod_volume_map_fn: Callable[[], Mapping[str, str]] | None = None,
    protected_volume_ocids: Sequence[str] = (),
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_bin: str | None = None,
    root_mount_path: Path | str = "/",
    min_root_free_bytes: int = MIN_A1_ROOT_FREE_BYTES,
    max_token_age_sec: float = MAX_OAUTH_TOKEN_AGE_SEC,
    min_expiry_remaining_sec: float = MIN_OAUTH_EXPIRY_REMAINING_SEC,
    oauth_poll_sec: float = 60.0,
    quota_cooldown_sec: float = 1800.0,
    transient_backoff_sec: float = 60.0,
    max_transient_errors: int = 10,
    max_cycles: int = 0,
    sleep_fn: Callable[[float], None] = time.sleep,
    now_fn: Callable[[], float] | None = None,
    statvfs_fn: Callable[[Path | str], Any] = os.statvfs,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    volume_mount_root: Path | str = DEFAULT_VOLUME_MOUNT_ROOT,
    volume_attachments: Mapping[str, Mapping[str, Any]] | None = None,
    compartment_ocid: str | None = None,
    head_instance_ocid: str | None = None,
    mount_volume_fn: Callable[..., Path] | None = None,
    unmount_volume_fn: Callable[..., None] | None = None,
    dry_run: bool = False,
) -> DrainDaemonReport:
    """
    Continuous fault-tolerant head-node Drive drain daemon.

    Never crashes permanently or deletes unverified staging volumes when Google Drive hits
    rate limits, the home PC temporarily goes offline, or OAuth tokens near expiry:
    - `PAUSED_OAUTH_WAIT`: parks quietly on missing/stale `rclone.conf` (`< 25m` expiry TTL
      or `>= 45m` mtime), `RcloneOAuthHoldError`, or stale/missing peer ledger (`> 2h`),
      polling every `oauth_poll_sec` until fresh home push arrives.
    - `PAUSED_DAILY_QUOTA`: sleeps `quota_cooldown_sec` (default 30m) whenever the rolling
      24h ledger hits `0 B` or Google returns `403 userRateLimitExceeded`.
    - `TRANSIENT_BACKOFF`: exponential backoff (`60s -> 300s`) on unexpected transient errors.
    - Persists `last_error_reason`, `last_error_state`, and `last_error_timestamp` across
      subsequent `RUNNING` status writes (cleared only on `COMPLETED`), appends redacted
      JSONL events to `<cache_dir>/logs/oci_drain_events.jsonl`, and emits one redacted
      stderr line per pause/error for systemd journald capture.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    status_path = validate_media_backups_path(
        prestage_dir / "oci_drain_status.json",
        label="oci_drain_status_path",
    )
    events_log_path = validate_media_backups_path(
        study_root / "logs" / "oci_drain_events.jsonl",
        label="oci_drain_events_log_path",
    )
    get_now = now_fn or time.time

    cycles_run = 0
    oauth_waits = 0
    quota_cooldowns = 0
    transient_retries = 0
    transient_streak = 0
    verified_all: set[str] = set()
    deleted_all: list[str] = []
    remaining_unverified: dict[str, list[str]] = {}
    warnings: list[str] = []
    last_report: DrainCycleReport | None = None
    state = "RUNNING"

    last_error_reason: str | None = None
    last_error_state: str | None = None
    last_error_timestamp: float | None = None
    if status_path.is_file() and not status_path.is_symlink():
        try:
            prev_status = json.loads(status_path.read_text(encoding="utf-8"))
            if isinstance(prev_status, Mapping) and str(prev_status.get("state") or "") != "COMPLETED":
                prev_reason = prev_status.get("last_error_reason")
                prev_state = prev_status.get("last_error_state")
                prev_ts = prev_status.get("last_error_timestamp")
                if (
                    prev_reason is None
                    and prev_status.get("reason") is not None
                    and str(prev_status.get("state") or "") != "RUNNING"
                ):
                    prev_reason = prev_status.get("reason")
                    prev_state = prev_status.get("state")
                    prev_ts = prev_status.get("timestamp")
                if prev_reason is not None:
                    last_error_reason = _redact_drain_text(str(prev_reason))
                    last_error_state = str(prev_state) if prev_state is not None else None
                    last_error_timestamp = float(prev_ts) if prev_ts is not None else None
        except (OSError, ValueError, TypeError):
            pass

    def _write_status(payload: Mapping[str, Any]) -> None:
        nonlocal last_error_reason, last_error_state, last_error_timestamp
        out = dict(payload)
        if out.get("state") == "COMPLETED":
            last_error_reason = None
            last_error_state = None
            last_error_timestamp = None
            out.pop("last_error_reason", None)
            out.pop("last_error_state", None)
            out.pop("last_error_timestamp", None)
        elif last_error_reason is not None:
            out["last_error_reason"] = last_error_reason
            if last_error_state is not None:
                out["last_error_state"] = last_error_state
            if last_error_timestamp is not None:
                out["last_error_timestamp"] = last_error_timestamp
        _write_drain_status_atomic(status_path, out)

    def _record_pause_or_error(
        *,
        event_state: str,
        event_kind: str,
        reason: str,
        pending_pods: Sequence[str],
        error_type: str | None = None,
        status_extra: Mapping[str, Any] | None = None,
        event_extra: Mapping[str, Any] | None = None,
        stderr_extra: Mapping[str, Any] | None = None,
    ) -> tuple[str, float]:
        nonlocal last_error_reason, last_error_state, last_error_timestamp
        event_ts = float(get_now())
        clean_msg = _redact_drain_text(reason)
        last_error_reason = clean_msg
        last_error_state = event_state
        last_error_timestamp = event_ts

        event_payload: dict[str, Any] = {
            "timestamp": event_ts,
            "cycle": cycles_run,
            "state": event_state,
            "event": event_kind,
            "reason": clean_msg,
            "pending_pods": list(pending_pods),
            "oauth_waits": oauth_waits,
            "quota_cooldowns": quota_cooldowns,
            "transient_retries": transient_retries,
        }
        if error_type:
            event_payload["error_type"] = error_type
        if event_extra:
            event_payload.update(event_extra)
        _append_drain_event_jsonl(events_log_path, event_payload)

        err_meta: dict[str, Any] = {}
        if error_type:
            err_meta["error_type"] = error_type
        if stderr_extra:
            err_meta.update(stderr_extra)
        _emit_drain_stderr_line(
            state=event_state,
            event=event_kind,
            cycle=cycles_run,
            reason=clean_msg,
            timestamp=event_ts,
            extra=err_meta,
        )

        status_payload: dict[str, Any] = {
            "state": event_state,
            "cycle": cycles_run,
            "timestamp": event_ts,
            "reason": clean_msg,
        }
        if status_extra:
            status_payload.update(status_extra)
        _write_status(status_payload)
        return clean_msg, event_ts

    while True:
        if max_cycles > 0 and cycles_run >= max_cycles:
            state = "STOPPED_MAX_CYCLES"
            break

        cur_map = normalize_pod_volume_map(
            dict(pod_volume_map_fn()) if pod_volume_map_fn is not None else dict(pod_volume_map)
        )
        pending_map = {pid: vol for pid, vol in cur_map.items() if pid not in verified_all}
        if not pending_map:
            state = "COMPLETED"
            remaining_unverified = {}
            break

        cycles_run += 1
        cur_now = float(get_now())
        pending_sorted = sorted(pending_map.keys())
        _write_status(
            {
                "state": "RUNNING",
                "cycle": cycles_run,
                "timestamp": cur_now,
                "pending_pods": pending_sorted,
                "verified_pods": sorted(verified_all),
                "oauth_waits": oauth_waits,
                "quota_cooldowns": quota_cooldowns,
                "transient_retries": transient_retries,
            },
        )

        try:
            rep = run_priority_drive_drain_cycle(
                pod_volume_map=pending_map,
                manifest_path=manifest_path,
                cache_dir=study_root,
                coordinated_ledger=coordinated_ledger,
                oci_runner=oci_runner,
                rclone_config=rclone_config,
                protected_volume_ocids=protected_volume_ocids,
                remote=remote,
                remote_prefix=remote_prefix,
                rclone_bin=rclone_bin,
                root_mount_path=root_mount_path,
                min_root_free_bytes=min_root_free_bytes,
                max_token_age_sec=max_token_age_sec,
                min_expiry_remaining_sec=min_expiry_remaining_sec,
                retry_sleep_fn=sleep_fn,
                now_epoch=cur_now if now_fn is not None else None,
                statvfs_fn=statvfs_fn,
                subprocess_runner=subprocess_runner,
                volume_mount_root=volume_mount_root,
                volume_attachments=volume_attachments,
                compartment_ocid=compartment_ocid,
                head_instance_ocid=head_instance_ocid,
                mount_volume_fn=mount_volume_fn,
                unmount_volume_fn=unmount_volume_fn,
                dry_run=dry_run,
            )
        except (FileNotFoundError, OAuthTokenStaleError, RcloneOAuthHoldError) as exc:
            oauth_waits += 1
            state = "PAUSED_OAUTH_WAIT"
            msg, _ = _record_pause_or_error(
                event_state=state,
                event_kind="oauth_pause",
                reason=str(exc),
                pending_pods=pending_sorted,
                error_type=type(exc).__name__,
                status_extra={
                    "oauth_waits": oauth_waits,
                    "pending_pods": pending_sorted,
                },
                stderr_extra={"oauth_waits": oauth_waits},
            )
            warnings.append(f"cycle {cycles_run} PAUSED_OAUTH_WAIT: {msg}")
            if max_cycles > 0 and cycles_run >= max_cycles:
                break
            sleep_fn(max(0.0, float(oauth_poll_sec)))
            continue
        except (RuntimeError, OSError, subprocess.SubprocessError) as exc:
            if isinstance(exc, RuntimeError) and _is_peer_ledger_pause_error(exc):
                oauth_waits += 1
                state = "PAUSED_OAUTH_WAIT"
                msg, _ = _record_pause_or_error(
                    event_state=state,
                    event_kind="peer_ledger_pause",
                    reason=str(exc),
                    pending_pods=pending_sorted,
                    error_type=type(exc).__name__,
                    status_extra={
                        "oauth_waits": oauth_waits,
                        "pending_pods": pending_sorted,
                    },
                    stderr_extra={"oauth_waits": oauth_waits},
                )
                warnings.append(f"cycle {cycles_run} PAUSED_OAUTH_WAIT (peer ledger): {msg}")
                if max_cycles > 0 and cycles_run >= max_cycles:
                    break
                sleep_fn(max(0.0, float(oauth_poll_sec)))
                continue
            transient_streak += 1
            transient_retries += 1
            is_fatal = transient_streak >= max(1, int(max_transient_errors))
            state = "FAILED" if is_fatal else "TRANSIENT_BACKOFF"
            msg, _ = _record_pause_or_error(
                event_state=state,
                event_kind=("fatal_error" if is_fatal else "transient_error"),
                reason=str(exc),
                pending_pods=pending_sorted,
                error_type=type(exc).__name__,
                status_extra={
                    "transient_streak": transient_streak,
                    "pending_pods": pending_sorted,
                },
                event_extra={"transient_streak": transient_streak},
                stderr_extra={"transient_streak": transient_streak},
            )
            warnings.append(f"cycle {cycles_run} {state} ({transient_streak}): {msg}")
            if is_fatal:
                break
            if max_cycles > 0 and cycles_run >= max_cycles:
                break
            sleep_fn(min(300.0, max(0.0, float(transient_backoff_sec)) * (2 ** (transient_streak - 1))))
            continue
        except Exception as exc:  # noqa: BLE001
            state = "FAILED"
            msg, _ = _record_pause_or_error(
                event_state=state,
                event_kind="fatal_error",
                reason=str(exc),
                pending_pods=pending_sorted,
                error_type=type(exc).__name__,
                status_extra={
                    "ok": False,
                    "cycles_run": cycles_run,
                    "oauth_waits": oauth_waits,
                    "quota_cooldowns": quota_cooldowns,
                    "transient_retries": transient_retries,
                    "verified_pods": sorted(verified_all),
                    "remaining_unverified_pods": sorted(remaining_unverified.keys()),
                    "deleted_volume_ocids": deleted_all,
                    "pending_pods": pending_sorted,
                },
            )
            warnings.append(f"cycle {cycles_run} FAILED (fatal): {msg}")
            raise

        transient_streak = 0
        last_report = rep
        verified_all.update(rep.verified_pods)
        for v_id in rep.deleted_volume_ocids:
            if v_id not in deleted_all:
                deleted_all.append(v_id)
        remaining_unverified = dict(rep.unverified_pods)

        if rep.ok and not remaining_unverified:
            state = "COMPLETED"
            break

        if _report_hit_daily_quota(rep):
            quota_cooldowns += 1
            state = "PAUSED_DAILY_QUOTA"
            quota_reason = _summarize_daily_quota_reason(rep)
            msg, _ = _record_pause_or_error(
                event_state=state,
                event_kind="daily_quota_pause",
                reason=quota_reason,
                pending_pods=pending_sorted,
                status_extra={
                    "remaining_oci_daily_bytes": rep.remaining_oci_daily_bytes,
                    "quota_cooldowns": quota_cooldowns,
                    "unverified_pods": sorted(remaining_unverified.keys()),
                },
                event_extra={
                    "remaining_oci_daily_bytes": rep.remaining_oci_daily_bytes,
                    "unverified_pods": sorted(remaining_unverified.keys()),
                },
                stderr_extra={
                    "quota_cooldowns": quota_cooldowns,
                    "remaining_oci_daily_bytes": rep.remaining_oci_daily_bytes,
                },
            )
            warnings.append(f"cycle {cycles_run} PAUSED_DAILY_QUOTA: {msg}")
            if max_cycles > 0 and cycles_run >= max_cycles:
                break
            sleep_fn(max(0.0, float(quota_cooldown_sec)))
            continue

        # Partial unverified pods without quota cliff -> back off before retry cycle
        transient_retries += 1
        state = "TRANSIENT_BACKOFF"
        unverified_parts: list[str] = []
        for pid, errs in sorted(remaining_unverified.items()):
            unverified_parts.append(f"{pid}: {'; '.join(str(e) for e in errs)}")
        if rep.refseq_result is not None and not bool(rep.refseq_result.get("ok", True)):
            unverified_parts.append(f"refseq: {rep.refseq_result}")
        backoff_reason = "; ".join(unverified_parts) or "partial unverified pods without quota cliff"
        msg, _ = _record_pause_or_error(
            event_state=state,
            event_kind="transient_error",
            reason=backoff_reason,
            pending_pods=pending_sorted,
            status_extra={
                "transient_retries": transient_retries,
                "unverified_pods": sorted(remaining_unverified.keys()),
            },
            event_extra={"unverified_pods": sorted(remaining_unverified.keys())},
            stderr_extra={"transient_retries": transient_retries},
        )
        warnings.append(f"cycle {cycles_run} TRANSIENT_BACKOFF (unverified): {msg}")
        if max_cycles > 0 and cycles_run >= max_cycles:
            break
        sleep_fn(min(300.0, max(0.0, float(transient_backoff_sec))))

    overall_ok = state == "COMPLETED" or (dry_run and state == "STOPPED_MAX_CYCLES" and not remaining_unverified)
    _write_status(
        {
            "state": state,
            "ok": overall_ok,
            "cycles_run": cycles_run,
            "oauth_waits": oauth_waits,
            "quota_cooldowns": quota_cooldowns,
            "transient_retries": transient_retries,
            "verified_pods": sorted(verified_all),
            "remaining_unverified_pods": sorted(remaining_unverified.keys()),
            "deleted_volume_ocids": deleted_all,
            "timestamp": float(get_now()),
        },
    )
    return DrainDaemonReport(
        state=state,
        cycles_run=cycles_run,
        oauth_waits=oauth_waits,
        quota_cooldowns=quota_cooldowns,
        transient_retries=transient_retries,
        verified_pods=tuple(sorted(verified_all)),
        remaining_unverified_pods=remaining_unverified,
        deleted_volume_ocids=tuple(deleted_all),
        status_path=str(status_path),
        last_cycle_report=last_report,
        dry_run=dry_run,
        ok=overall_ok,
        warnings=tuple(warnings),
        events_log_path=str(events_log_path),
        last_error_reason=last_error_reason,
        last_error_state=last_error_state,
        last_error_timestamp=last_error_timestamp,
    )


def select_drain_head_shape_and_ad(
    oci_runner: OciCliRunner,
    tenancy_ocid: str,
    availability_domains: Sequence[str] = PHOENIX_ADS,
    *,
    allow_e5_fallback: bool = True,
    x86_image_ocid: str = DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
    aarch64_image_ocid: str = DEFAULT_PHOENIX_AARCH64_IMAGE_OCID,
) -> dict[str, Any]:
    """
    Probe live OCI capacity across Phoenix ADs for the Always-Free A1.Flex drain head first
    (2 OCPU / 12 GB, then 1 OCPU / 6 GB, $0.00/hr). Only if all ADs report A1.Flex unavailable
    and `allow_e5_fallback=True`, select On-Demand 1 OCPU / 4 GB VM.Standard.E5.Flex
    ($0.038/hr deducted from the $300 Free Trial credits -> $0.00 card charge).
    """
    probe_specs = [
        {"instanceShape": "VM.Standard.A1.Flex", "instanceShapeConfig": {"ocpus": 2.0, "memoryInGBs": 12.0}},
        {"instanceShape": "VM.Standard.A1.Flex", "instanceShapeConfig": {"ocpus": 1.0, "memoryInGBs": 6.0}},
        {"instanceShape": "VM.Standard.E5.Flex", "instanceShapeConfig": {"ocpus": 1.0, "memoryInGBs": 4.0}},
    ]
    payload = json.dumps(probe_specs, separators=(",", ":"))
    a1_2c: dict[str, Any] | None = None
    a1_1c: dict[str, Any] | None = None
    e5_1c: dict[str, Any] | None = None
    observed: list[dict[str, Any]] = []

    for ad in availability_domains:
        resp = oci_runner.run_json(
            [
                "compute",
                "compute-capacity-report",
                "create",
                "--compartment-id",
                tenancy_ocid,
                "--availability-domain",
                ad,
                "--shape-availabilities",
                payload,
            ]
        )
        data = resp.get("data") if isinstance(resp, Mapping) else {}
        avails = data.get("shape-availabilities") if isinstance(data, Mapping) else []
        if not isinstance(avails, list):
            avails = []
        for entry in avails:
            if not isinstance(entry, Mapping):
                continue
            shape = str(entry.get("instance-shape") or "")
            status = str(entry.get("availability-status") or "").upper()
            cfg = entry.get("instance-shape-config") or {}
            ocpus = float(cfg.get("ocpus") or 0.0)
            mem = float(cfg.get("memory-in-gbs") or 0.0)
            observed.append({"ad": ad, "shape": shape, "ocpus": ocpus, "memory_gbs": mem, "status": status})
            if status != "AVAILABLE":
                continue
            if shape == "VM.Standard.A1.Flex" and ocpus >= 2.0 and a1_2c is None:
                a1_2c = {
                    "availability_domain": ad,
                    "shape": "VM.Standard.A1.Flex",
                    "role": "drain_a1",
                    "ocpus": 2,
                    "memory_gbs": 12,
                    "hourly_usd": 0.0,
                    "always_free": True,
                    "runtime_max_sec": 0,
                    "image_ocid": aarch64_image_ocid,
                }
            elif shape == "VM.Standard.A1.Flex" and ocpus >= 1.0 and a1_1c is None:
                a1_1c = {
                    "availability_domain": ad,
                    "shape": "VM.Standard.A1.Flex",
                    "role": "drain_a1",
                    "ocpus": 1,
                    "memory_gbs": 6,
                    "hourly_usd": 0.0,
                    "always_free": True,
                    "runtime_max_sec": 0,
                    "image_ocid": aarch64_image_ocid,
                }
            elif shape == "VM.Standard.E5.Flex" and ocpus >= 1.0 and e5_1c is None:
                e5_1c = {
                    "availability_domain": ad,
                    "shape": "VM.Standard.E5.Flex",
                    "role": "drain_x86",
                    "ocpus": 1,
                    "memory_gbs": 4,
                    "hourly_usd": 0.038,
                    "always_free": False,
                    "runtime_max_sec": DEFAULT_DRAIN_X86_DEADMAN_SEC,
                    "image_ocid": x86_image_ocid,
                }

    chosen = a1_2c or a1_1c or (e5_1c if allow_e5_fallback else None)
    if chosen is None:
        raise RuntimeError(
            "No available drain head capacity found across Phoenix ADs "
            f"(allow_e5_fallback={allow_e5_fallback}): {observed}"
        )
    return {
        **chosen,
        "fallback_used": chosen["role"] != "drain_a1",
        "observed_capacity": observed,
    }


def _load_vcf_via_compare_vcf(path: Path, compare_vcf_mod: Any) -> tuple[list[str], list[list[str]]]:
    """Load plain `.vcf` via `harness/compare_vcf.load_vcf`, or `.vcf.gz`/`.bgz` with identical rules."""
    if not path.is_file():
        raise FileNotFoundError(f"VCF not found: {path}")
    with open(path, "rb") as fh:
        is_gz = fh.read(2) == b"\x1f\x8b"
    if not is_gz:
        try:
            return compare_vcf_mod.load_vcf(str(path))
        except SystemExit as exc:
            raise ValueError(f"harness/compare_vcf rejected malformed VCF {path} (exit={exc.code})") from exc

    hdr: list[str] = []
    out: list[list[str]] = []
    in_header = True
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for n, raw in enumerate(fh, 1):
            ln = raw.rstrip("\r\n")
            if not ln.strip():
                continue
            if ln.startswith("#"):
                if not in_header:
                    raise ValueError(f"stray header line after data rows {path}:{n}: {ln[:80]!r}")
                hdr.append(ln)
            else:
                in_header = False
                cols = ln.split("\t")
                if len(cols) < 8 or len(cols) == 9:
                    raise ValueError(f"malformed VCF row {path}:{n} ({len(cols)} cols): {ln.strip()[:80]!r}")
                out.append(cols)
    return hdr, out


def verify_aarch64_vs_x86_64_vcf_determinism(
    x86_vcfs: Mapping[str, Path | str],
    aarch64_vcfs: Mapping[str, Path | str],
    *,
    eps: float = 0.0,
) -> CrossArchDeterminismReport:
    """
    Verify bitwise-exact (`eps=0.0`) cross-architecture VCF determinism between `x86_64`
    and `aarch64` VarDictRust outputs by delegating directly to `harness/compare_vcf.py`
    (`compare_headers`, `group`, `compare_pair`).
    """
    compare_vcf = load_harness_module("compare_vcf")
    all_keys = tuple(sorted(set(x86_vcfs.keys()) | set(aarch64_vcfs.keys())))
    per_file: dict[str, dict[str, Any]] = {}
    mismatches: dict[str, list[str]] = {}
    total_variants = 0

    if not all_keys:
        return CrossArchDeterminismReport(
            matched=False,
            checked_keys=(),
            total_variants=0,
            per_file={},
            mismatches={"__global__": ["No VCF pairs supplied for cross-arch determinism check"]},
            eps=float(eps),
        )

    tol = float(eps)
    for key in all_keys:
        errs: list[str] = []
        if key not in x86_vcfs:
            errs.append(f"Missing x86_64 VCF for key {key!r}")
            mismatches[key] = errs
            per_file[key] = {"matched": False, "variants": 0, "errors": errs}
            continue
        if key not in aarch64_vcfs:
            errs.append(f"Missing aarch64 VCF for key {key!r}")
            mismatches[key] = errs
            per_file[key] = {"matched": False, "variants": 0, "errors": errs}
            continue

        x86_p = Path(x86_vcfs[key])
        arm_p = Path(aarch64_vcfs[key])
        try:
            xh, xr = _load_vcf_via_compare_vcf(x86_p, compare_vcf)
            ah, ar = _load_vcf_via_compare_vcf(arm_p, compare_vcf)
        except (OSError, ValueError) as exc:
            errs.append(str(exc))
            mismatches[key] = errs
            per_file[key] = {"matched": False, "x86_path": str(x86_p), "aarch64_path": str(arm_p), "variants": 0, "errors": errs}
            continue

        compare_vcf.compare_headers(xh, ah, errs)
        gx = compare_vcf.group(xr)
        ga = compare_vcf.group(ar)

        if set(gx) != set(ga):
            only_x = sorted(map(str, set(gx) - set(ga)))[:10]
            only_a = sorted(map(str, set(ga) - set(gx)))[:10]
            errs.append(f"variant sets differ: x86-only={only_x} aarch64-only={only_a}")
        else:
            bad_counts = sorted(k for k in gx if len(gx[k]) != len(ga[k]))
            if bad_counts:
                errs.append(
                    f"record counts differ for {len(bad_counts)} key(s): "
                    f"{[(str(k), len(gx[k]), len(ga[k])) for k in bad_counts[:10]]}"
                )
            else:
                for k in sorted(gx):
                    for row_x, row_a in zip(gx[k], ga[k]):
                        compare_vcf.compare_pair(k, row_x, row_a, tol, errs)
                        if len(errs) >= 20:
                            break
                    if len(errs) >= 20:
                        break

        total_variants += len(xr)
        matched_file = len(errs) == 0
        per_file[key] = {
            "matched": matched_file,
            "x86_path": str(x86_p),
            "aarch64_path": str(arm_p),
            "x86_variants": len(xr),
            "aarch64_variants": len(ar),
            "errors": errs,
        }
        if not matched_file:
            mismatches[key] = errs

    return CrossArchDeterminismReport(
        matched=(len(mismatches) == 0),
        checked_keys=all_keys,
        total_variants=total_variants,
        per_file=per_file,
        mismatches=mismatches,
        eps=tol,
    )


__all__ = [
    "COMBINED_DAILY_CEILING_BYTES",
    "DEFAULT_DRAIN_X86_DEADMAN_SEC",
    "DEFAULT_VOLUME_MOUNT_ROOT",
    "GOOGLE_DRIVE_DAILY_CLIFF_BYTES",
    "LARGE_UPLOAD_DRIVE_CHUNK_SIZE",
    "LARGE_UPLOAD_MIN_OAUTH_EXPIRY_SEC",
    "LARGE_UPLOAD_THRESHOLD_BYTES",
    "LOCAL_HOST_RESERVE_BYTES",
    "MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES",
    "MAX_OAUTH_TOKEN_AGE_SEC",
    "MAX_PEER_LEDGER_STALENESS_SEC",
    "MIN_A1_ROOT_FREE_BYTES",
    "MIN_OAUTH_EXPIRY_REMAINING_SEC",
    "OCI_MAX_DAILY_UPLOAD_BYTES",
    "RCLONE_CUTOFF_MODE_FLAG",
    "RCLONE_DRAIN_BWLIMIT_FLAG",
    "RCLONE_DRAIN_TPSLIMIT_BURST_FLAG",
    "RCLONE_DRAIN_TPSLIMIT_FLAG",
    "RCLONE_DRAIN_TRANSFERS_FLAG",
    "RCLONE_DRIVE_CHUNK_SIZE_FLAG",
    "RCLONE_MAX_DURATION_FLAG",
    "CoordinatedUploadLedger",
    "CrossArchDeterminismReport",
    "DrainCycleReport",
    "DrainDaemonReport",
    "OAuthTokenStaleError",
    "Priority0HandoffReport",
    "build_drain_rclone_args",
    "discover_attached_staging_volumes",
    "discover_imds_instance_metadata",
    "mount_attached_staging_volume",
    "normalize_pod_volume_map",
    "purge_interrupted_preemptible_partials",
    "run_priority0_fast_handoff",
    "run_priority_drive_drain_cycle",
    "run_resilient_drain_daemon",
    "scale_block_volume_vpu",
    "select_drain_head_shape_and_ad",
    "split_pod_tag",
    "transfer_cross_ad_volume_via_receiver",
    "unmount_staging_volume",
    "verify_aarch64_vs_x86_64_vcf_determinism",
    "verify_bundle_remote_md5_and_sq_m5",
]
