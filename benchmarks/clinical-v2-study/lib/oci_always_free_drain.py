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
- Bounded transfer sessions (`--max-duration 40m --cutoff-mode=soft` + `RCLONE_MAX_DURATION`
  / `RCLONE_CUTOFF_MODE`) paired with `< 45m` OAuth token freshness and `>= 40 GiB` free
  root disk space checks on Always-Free `A1.Flex`.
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
import json
import os
from pathlib import Path, PurePosixPath
import secrets
import shutil
import subprocess
import sys
import tarfile
import time
from typing import Any, Callable, Mapping, Sequence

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
    RcloneOAuthHoldError,
    RollingUploadLedger,
    _build_rclone_env,
    _enumerate_item_bundle_candidates,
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

# Peer ledger staleness, OAuth token age/expiry, rclone bounded duration, and head-node root headroom
MAX_PEER_LEDGER_STALENESS_SEC: float = 7200.0  # 2h fail-closed ceiling
RCLONE_MAX_DURATION_FLAG: str = "40m"
RCLONE_CUTOFF_MODE_FLAG: str = "soft"
RCLONE_DRIVE_CHUNK_SIZE_FLAG: str = "64M"
MAX_OAUTH_TOKEN_AGE_SEC: float = 45.0 * 60.0  # 45m (< 60m Google OAuth access token expiry)
MIN_OAUTH_EXPIRY_REMAINING_SEC: float = 25.0 * 60.0  # 25m min parsed JSON token expiry TTL before starting upload
MIN_A1_ROOT_FREE_BYTES: int = 40 * (1024**3)  # >= 40 GiB free on /
DEFAULT_DRAIN_X86_DEADMAN_SEC: int = 7 * 86400  # 7d hard safety cap ($6.38 max on 1 OCPU/4 GB E5.Flex)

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


def build_drain_rclone_args(
    *,
    max_duration: str = RCLONE_MAX_DURATION_FLAG,
    cutoff_mode: str = RCLONE_CUTOFF_MODE_FLAG,
) -> list[str]:
    """Return bounded-duration rclone CLI flags preventing 60m in-memory OAuth token expiry."""
    dur = str(max_duration or "").strip()
    mode = str(cutoff_mode or "").strip()
    if not dur:
        raise ValueError("max_duration must be non-empty")
    if mode not in ("soft", "hard", "cautious"):
        raise ValueError(f"Unsupported rclone cutoff_mode: {cutoff_mode!r}")
    return ["--max-duration", dur, f"--cutoff-mode={mode}"]


def _build_bounded_drain_env(
    base_env: Mapping[str, str] | None = None,
    *,
    max_duration: str = RCLONE_MAX_DURATION_FLAG,
    cutoff_mode: str = RCLONE_CUTOFF_MODE_FLAG,
    drive_chunk_size: str = RCLONE_DRIVE_CHUNK_SIZE_FLAG,
) -> dict[str, str]:
    env_out = dict(os.environ if base_env is None else base_env)
    env_out["RCLONE_MAX_DURATION"] = str(max_duration)
    env_out["RCLONE_CUTOFF_MODE"] = str(cutoff_mode)
    env_out["RCLONE_DRIVE_CHUNK_SIZE"] = str(drive_chunk_size)
    env_out["RCLONE_DRIVE_UPLOAD_CUTOFF"] = str(drive_chunk_size)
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
        if cand and Path(cand).is_file() and os.access(cand, os.X_OK):
            return str(cand)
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
    dry_run: bool = False,
) -> DrainCycleReport:
    """
    Execute a bounded-duration (`--max-duration 40m --cutoff-mode=soft`) A1.Flex Drive drain cycle:
    1. Enforce `>= 40 GiB` free on `/`, `< 45m` OAuth token age, and fail-closed peer ledger freshness.
    2. Purge stale Preemptible partials (`*.part*`, `*.aria2`, `tmp/item_*`).
    3. Drain Priority-1 (Tier-1) pod items + VDB cSRA `refseq` strictly BEFORE Priority-2 (Tier-2),
       passing `max_daily_upload_bytes=coordinated_ledger.oci_remaining_bytes()` into `drive_archive.py`.
    4. Run unified `collect_item_bundle_paths` + `verify_bundle_remote_md5_and_sq_m5` across EVERY
       Tier-1/2 item of each pod; issue `oci bv volume delete --force` ONLY when ALL pods mapped to
       a `0-VPU` volume are 100% verified and the volume is not protected.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    now = time.time() if now_epoch is None else float(now_epoch)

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

    # 4. Purge interrupted Preemptible partials before resuming drain
    purged_paths = purge_interrupted_preemptible_partials(study_root) if not dry_run else []

    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    references = _remap_references_for_staging(
        dict(manifest.get("references") or {}),
        DEFAULT_CACHE_DIR / "prestage",
        prestage_dir,
    )
    all_items = [dict(it) for it in (manifest.get("items") or [])]

    pod_tier1: dict[str, list[dict[str, Any]]] = {}
    pod_tier2: dict[str, list[dict[str, Any]]] = {}
    for pod_id in pod_volume_map:
        pod_items = [it for it in all_items if str(it.get("pod_id") or "") == pod_id]
        pod_tier1[pod_id] = [it for it in pod_items if classify_item_prep_tier(it) == 1]
        pod_tier2[pod_id] = [it for it in pod_items if classify_item_prep_tier(it) == 2]

    rclone_flags = tuple(build_drain_rclone_args())
    drain_env = _build_bounded_drain_env()
    pod_results: dict[str, dict[str, Any]] = {}

    def _pre_file_oauth_gate(_local_file: Path, _remote_target: str, _sz: int) -> None:
        if dry_run:
            return
        _check_rclone_token_age(
            conf_path,
            max_token_age_sec=max_token_age_sec,
            min_expiry_remaining_sec=min_expiry_remaining_sec,
            remote=remote,
            now_epoch=now_epoch,
        )

    def _run_pod_tier_archive(pod_id: str, items_subset: list[dict[str, Any]]) -> dict[str, Any]:
        rem_bytes = coordinated_ledger.oci_remaining_bytes(now_epoch=now)
        cycle_ledger = study_root / "tmp" / f"oci_drain_cycle_{pod_id}_{os.getpid()}_{secrets.token_hex(4)}.jsonl"
        try:
            res = archive_pod_items_to_drive(
                pod_id=pod_id,
                items=items_subset,
                cache_dir=study_root,
                manifest_path=Path(manifest_path),
                remote=remote,
                remote_prefix=remote_prefix,
                rclone_config=conf_path,
                rclone_bin=rclone_bin,
                verify_remote=True,
                max_daily_upload_bytes=rem_bytes,
                upload_ledger_path=cycle_ledger,
                qos_probe_fn=cloud_unthrottled_qos_probe,
                ignore_blackout=True,
                dry_run=dry_run,
                env=drain_env,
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
    for pod_id in pod_volume_map:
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
            rclone_bin=rclone_bin,
            max_daily_upload_bytes=coordinated_ledger.oci_remaining_bytes(now_epoch=now),
            upload_ledger_path=refseq_cycle_ledger,
            qos_probe_fn=cloud_unthrottled_qos_probe,
            ignore_blackout=True,
            dry_run=dry_run,
            env=drain_env,
        )
        _sync_cycle_ledger_into_coordinated(refseq_cycle_ledger, coordinated_ledger)
    finally:
        refseq_cycle_ledger.unlink(missing_ok=True)
        refseq_cycle_ledger.with_suffix(refseq_cycle_ledger.suffix + ".lock").unlink(missing_ok=True)

    # Pass 2: Priority-2 (Tier-2) pod items
    for pod_id in pod_volume_map:
        t2_items = pod_tier2.get(pod_id) or []
        if not t2_items:
            continue
        pod_results.setdefault(pod_id, {})["tier2"] = _run_pod_tier_archive(pod_id, t2_items)

    # Pass 3: Unified remote MD5 + single-ID dedupe + @SQ M5 verification per pod before volume delete
    verified_pods: list[str] = []
    unverified_pods: dict[str, list[str]] = {}

    for pod_id in pod_volume_map:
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
            for item in tier12_items:
                iid = str(item.get("id") or item.get("dest") or "")
                dest_raw = str(item.get("dest") or "")
                try:
                    dest_path = _resolve_dest_lexical(dest_raw, prestage_dir)
                    bundle_paths = collect_item_bundle_paths(dest_path, item, references, study_root, prestage_dir)
                    req_paths, _ = _enumerate_item_bundle_candidates(
                        dest_path, item, references, study_root, prestage_dir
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

                ref_entry = references.get(str(item.get("ref_fasta_id") or ""), {})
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
                    prestage_dir=prestage_dir,
                    expected_sq_md5=exp_sq,
                    rclone_bin=rclone_bin,
                    env=drain_env,
                    runner=subprocess_runner,
                )
                if not vres.get("verified", False):
                    pod_errs.extend(vres.get("errors") or [f"{iid}: verification failed"])

        if pod_errs:
            unverified_pods[pod_id] = pod_errs
        else:
            verified_pods.append(pod_id)

    # Pass 4: Group volume deletion by volume_ocid so shared chain volumes delete ONLY if ALL mapped pods verified
    protected_set = {str(v) for v in protected_volume_ocids if str(v).strip()}
    vol_to_pods: dict[str, list[str]] = {}
    for pod_id, vol_ocid in pod_volume_map.items():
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


def _write_drain_status_atomic(status_path: Path, payload: Mapping[str, Any]) -> None:
    status_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = status_path.with_name(f".{status_path.name}.{os.getpid()}.{secrets.token_hex(4)}.tmp")
    raw = redact_secret_text(json.dumps(dict(payload), indent=2, sort_keys=True, default=str)) + "\n"
    fd = os.open(str(tmp), os.O_CREAT | os.O_TRUNC | os.O_WRONLY, 0o600)
    try:
        os.write(fd, raw.encode("utf-8"))
        os.fsync(fd)
    finally:
        os.close(fd)
    os.replace(tmp, status_path)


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
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    status_path = validate_media_backups_path(
        prestage_dir / "oci_drain_status.json",
        label="oci_drain_status_path",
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

    while True:
        if max_cycles > 0 and cycles_run >= max_cycles:
            state = "STOPPED_MAX_CYCLES"
            break

        cur_map = dict(pod_volume_map_fn()) if pod_volume_map_fn is not None else dict(pod_volume_map)
        pending_map = {pid: vol for pid, vol in cur_map.items() if pid not in verified_all}
        if not pending_map:
            state = "COMPLETED"
            remaining_unverified = {}
            break

        cycles_run += 1
        cur_now = float(get_now())
        _write_drain_status_atomic(
            status_path,
            {
                "state": "RUNNING",
                "cycle": cycles_run,
                "timestamp": cur_now,
                "pending_pods": sorted(pending_map.keys()),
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
                dry_run=dry_run,
            )
        except (FileNotFoundError, OAuthTokenStaleError, RcloneOAuthHoldError) as exc:
            oauth_waits += 1
            state = "PAUSED_OAUTH_WAIT"
            msg = redact_secret_text(str(exc))
            warnings.append(f"cycle {cycles_run} PAUSED_OAUTH_WAIT: {msg}")
            _write_drain_status_atomic(
                status_path,
                {
                    "state": state,
                    "cycle": cycles_run,
                    "timestamp": float(get_now()),
                    "reason": msg,
                    "oauth_waits": oauth_waits,
                    "pending_pods": sorted(pending_map.keys()),
                },
            )
            if max_cycles > 0 and cycles_run >= max_cycles:
                break
            sleep_fn(max(0.0, float(oauth_poll_sec)))
            continue
        except RuntimeError as exc:
            if _is_peer_ledger_pause_error(exc):
                oauth_waits += 1
                state = "PAUSED_OAUTH_WAIT"
                msg = redact_secret_text(str(exc))
                warnings.append(f"cycle {cycles_run} PAUSED_OAUTH_WAIT (peer ledger): {msg}")
                _write_drain_status_atomic(
                    status_path,
                    {
                        "state": state,
                        "cycle": cycles_run,
                        "timestamp": float(get_now()),
                        "reason": msg,
                        "oauth_waits": oauth_waits,
                        "pending_pods": sorted(pending_map.keys()),
                    },
                )
                if max_cycles > 0 and cycles_run >= max_cycles:
                    break
                sleep_fn(max(0.0, float(oauth_poll_sec)))
                continue
            transient_streak += 1
            transient_retries += 1
            state = "TRANSIENT_BACKOFF"
            msg = redact_secret_text(str(exc))
            warnings.append(f"cycle {cycles_run} TRANSIENT_BACKOFF ({transient_streak}): {msg}")
            _write_drain_status_atomic(
                status_path,
                {
                    "state": state,
                    "cycle": cycles_run,
                    "timestamp": float(get_now()),
                    "reason": msg,
                    "transient_streak": transient_streak,
                },
            )
            if transient_streak >= max(1, int(max_transient_errors)):
                state = "FAILED"
                break
            if max_cycles > 0 and cycles_run >= max_cycles:
                break
            sleep_fn(min(300.0, max(0.0, float(transient_backoff_sec)) * (2 ** (transient_streak - 1))))
            continue
        except (OSError, subprocess.SubprocessError) as exc:
            transient_streak += 1
            transient_retries += 1
            state = "TRANSIENT_BACKOFF"
            msg = redact_secret_text(str(exc))
            warnings.append(f"cycle {cycles_run} TRANSIENT_BACKOFF ({transient_streak}): {msg}")
            _write_drain_status_atomic(
                status_path,
                {
                    "state": state,
                    "cycle": cycles_run,
                    "timestamp": float(get_now()),
                    "reason": msg,
                    "transient_streak": transient_streak,
                },
            )
            if transient_streak >= max(1, int(max_transient_errors)):
                state = "FAILED"
                break
            if max_cycles > 0 and cycles_run >= max_cycles:
                break
            sleep_fn(min(300.0, max(0.0, float(transient_backoff_sec)) * (2 ** (transient_streak - 1))))
            continue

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
            warnings.append(
                f"cycle {cycles_run} PAUSED_DAILY_QUOTA: remaining_oci_daily_bytes={rep.remaining_oci_daily_bytes}"
            )
            _write_drain_status_atomic(
                status_path,
                {
                    "state": state,
                    "cycle": cycles_run,
                    "timestamp": float(get_now()),
                    "remaining_oci_daily_bytes": rep.remaining_oci_daily_bytes,
                    "quota_cooldowns": quota_cooldowns,
                    "unverified_pods": sorted(remaining_unverified.keys()),
                },
            )
            if max_cycles > 0 and cycles_run >= max_cycles:
                break
            sleep_fn(max(0.0, float(quota_cooldown_sec)))
            continue

        # Partial unverified pods without quota cliff -> back off before retry cycle
        transient_retries += 1
        state = "TRANSIENT_BACKOFF"
        if max_cycles > 0 and cycles_run >= max_cycles:
            break
        sleep_fn(min(300.0, max(0.0, float(transient_backoff_sec))))

    overall_ok = state == "COMPLETED" or (dry_run and state == "STOPPED_MAX_CYCLES" and not remaining_unverified)
    _write_drain_status_atomic(
        status_path,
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
    "GOOGLE_DRIVE_DAILY_CLIFF_BYTES",
    "LOCAL_HOST_RESERVE_BYTES",
    "MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES",
    "MAX_OAUTH_TOKEN_AGE_SEC",
    "MAX_PEER_LEDGER_STALENESS_SEC",
    "MIN_A1_ROOT_FREE_BYTES",
    "MIN_OAUTH_EXPIRY_REMAINING_SEC",
    "OCI_MAX_DAILY_UPLOAD_BYTES",
    "RCLONE_CUTOFF_MODE_FLAG",
    "RCLONE_DRIVE_CHUNK_SIZE_FLAG",
    "RCLONE_MAX_DURATION_FLAG",
    "CoordinatedUploadLedger",
    "CrossArchDeterminismReport",
    "DrainCycleReport",
    "DrainDaemonReport",
    "OAuthTokenStaleError",
    "Priority0HandoffReport",
    "build_drain_rclone_args",
    "purge_interrupted_preemptible_partials",
    "run_priority0_fast_handoff",
    "run_priority_drive_drain_cycle",
    "run_resilient_drain_daemon",
    "scale_block_volume_vpu",
    "select_drain_head_shape_and_ad",
    "verify_aarch64_vs_x86_64_vcf_determinism",
    "verify_bundle_remote_md5_and_sq_m5",
]
