#!/usr/bin/env python3
"""
QoS-governed rclone Google Drive archive engine (`requires_any_prep`) for the
VarDictRust clinical-v2-study.

Archives 100% of manifest items that require any local preparation (Tier 1 heavy /
multi-step / post_action prep prioritized ahead of Tier 2 single-pass public WGS
CRAM transcodes), plus generated sidecars, VDB cSRA refseq cache, and versioned
run artifacts under Google Drive folder `1EH_OmbI22Ldl-M5ZgKnI-gaGBFOyYUR1`.

Security & storage invariants:
- Stores rclone.conf strictly outside git at $STUDY_CACHE_DIR/xdg_config/rclone/rclone.conf (chmod 0600).
- Never passes OAuth tokens on argv or logs rclone.conf contents.
- Uses a 0700 Unix-domain RC socket (`unix://$STUDY_CACHE_DIR/xdg_runtime/rclone_rc_<id>.sock`,
  `--rc-no-auth`, unlinked in finally) wrapped in `nice -n 19 ionice -c 3` with a 5s live
  `core/bwlimit` watcher driven by `QoSHysteresisController`.
- Never places TMPDIR, locks, ledgers, or DuckDB on a FUSE mount.
"""

from __future__ import annotations

import argparse
import configparser
import contextlib
import dataclasses
import datetime
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import pwd
import re
import secrets
import shlex
import shutil
import signal
import subprocess
import sys
import threading
import time
from typing import Any, Callable, Literal, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    APPEND_DECOYS_SIDECARS,
    DEFAULT_CACHE_DIR,
    DEFAULT_MANIFEST,
    MEDIA_QOS_HYSTERESIS_SEC,
    MEDIA_QOS_RPC_POLL_SEC,
    MediaQoSSnapshot,
    ProcessGroupSupervisor,
    QoSHysteresisController,
    StudyNetworkQoSBudget,
    StudySandboxEnv,
    _verify_post_action_outputs,
    get_conveyor_module,
    probe_media_qos_snapshot,
    resolve_cache_paths,
    solve_study_network_qos,
    validate_cram_or_bam,
    validate_media_backups_path,
    wait_for_media_qos_clear,
)

_conveyor = get_conveyor_module()
_BWA_INDEX_EXTS: tuple[str, ...] = tuple(getattr(_conveyor, "BWA_INDEX_EXTS", (".amb", ".ann", ".bwt", ".pac", ".sa")))

DEFAULT_DRIVE_FOLDER_ID = "1EH_OmbI22Ldl-M5ZgKnI-gaGBFOyYUR1"
DEFAULT_RCLONE_REMOTE = "vardictrust_gdrive"
DEFAULT_REMOTE_PREFIX = "clinical-v2-study"
MAX_DAILY_UPLOAD_BYTES = 700 * (1024**3)
TIER2_MIN_DRIVE_FREE_BYTES = 3200 * (1024**3)
LARGE_UPLOAD_THRESHOLD_BYTES = 40 * (1024**3)
LARGE_UPLOAD_DRIVE_CHUNK_SIZE = "128M"

DAILY_UPLOAD_WINDOW_SEC = 24.0 * 3600.0
DEFAULT_UPLOAD_LEDGER_NAME = "drive_upload_ledger.jsonl"
DEFAULT_MOUNT_DIR_NAME = "drive_ro_mount"
STANDARD_WGS_CONTIGS: tuple[str, ...] = tuple([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"])

PrepTier = Literal[0, 1, 2]

_ENGINE_TAG_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")
_RCLONE_TRANSFER_SUBCMDS = frozenset({"copy", "copyto", "sync", "move", "moveto", "check"})
_MAX_UNIX_SOCK_BYTES = 100
_SYNC_TEMP_EXCLUDES: tuple[str, ...] = (
    "*.part",
    "*.part.*",
    "*.part_*",
    "*.tmp",
    "*.tmp.*",
    "*.aria2",
    "*.lock",
    "*.duckdb.wal",
)


@dataclasses.dataclass(frozen=True)
class DriveQuotaInfo:
    """Parsed `rclone about --json` quota telemetry for Tier-2 gating."""

    remote: str
    total_bytes: int | None
    used_bytes: int | None
    free_bytes: int | None
    trashed_bytes: int | None
    other_bytes: int | None
    tier2_eligible: bool
    raw: dict[str, Any]


@dataclasses.dataclass(frozen=True)
class UploadQuotaState:
    """Rolling 24h Google Drive upload budget snapshot."""

    uploaded_last_24h_bytes: int
    remaining_daily_bytes: int
    max_daily_upload_bytes: int
    window_sec: float


@dataclasses.dataclass(frozen=True)
class RcloneRunResult:
    """Structured execution receipt from `run_rclone_with_live_qos`."""

    returncode: int
    ok: bool
    stdout: str
    stderr: str
    cmd: tuple[str, ...]
    rc_socket_path: Path
    initial_budget: StudyNetworkQoSBudget
    final_budget: StudyNetworkQoSBudget
    bwlimit_updates: tuple[dict[str, Any], ...]
    bytes_transferred: int | None = None


def classify_item_prep_tier(item: Mapping[str, Any]) -> Literal[0, 1, 2]:
    """
    Classify a manifest item into Drive archive priority tiers:
    - 0 (Direct As-Is — skip Drive): INPLACE_SYMLINK/INPLACE_G4, STATIC_DOWNLOAD without
      post_action, or DIRECT_CRAM where primary URL & dest both end with `.cram`,
      `strip_tags` is empty, and a remote index URL (`bai_url`/`crai_url`) is supplied.
    - 1 (Heavy / Multi-Step / Post-Action Prep — Priority 1): STATIC_DOWNLOAD with any
      post_action, all SRA_*, BAM_REHEADER_COLLATE_BWA_CRAM, HTTP_RANGE_EXOME_CRAM_M,
      BAM-source / tag-stripped / locally-indexed DIRECT_CRAM, and PER_CONTIG_HTTPS_CRAM
      with non-empty `strip_tags` or custom `contigs`.
    - 2 (Single-Pass Public WGS Transcode Prep — Priority 2): standard PER_CONTIG_HTTPS_CRAM
      (chr1..22,X,Y with no strip_tags).
    """
    recipe = str(item.get("transform_recipe") or "").strip()
    if recipe in ("INPLACE_SYMLINK", "INPLACE_G4"):
        return 0
    if recipe == "STATIC_DOWNLOAD":
        return 1 if item.get("post_action") else 0
    if recipe == "DIRECT_CRAM":
        raw_urls = item.get("urls")
        if raw_urls:
            urls = [str(u) for u in raw_urls if str(u).strip()]
        elif item.get("url"):
            urls = [str(item["url"])]
        else:
            urls = []
        u0_clean = urls[0].split("?", 1)[0].strip().lower() if urls else ""
        dest_clean = str(item.get("dest") or "").strip().lower()
        strip_tags = str(item.get("strip_tags") or "").strip()
        has_remote_index = bool(item.get("bai_url") or item.get("crai_url"))
        if u0_clean.endswith(".cram") and dest_clean.endswith(".cram") and not strip_tags and has_remote_index:
            return 0
        return 1
    if recipe == "PER_CONTIG_HTTPS_CRAM":
        strip_tags = str(item.get("strip_tags") or "").strip()
        raw_contigs = item.get("contigs")
        has_custom_contigs = bool(raw_contigs) and tuple(str(c) for c in raw_contigs) != STANDARD_WGS_CONTIGS
        if strip_tags or has_custom_contigs:
            return 1
        return 2
    return 1


def requires_any_prep(item: Mapping[str, Any]) -> bool:
    """Return True iff the manifest item requires any preparation (Tier 1 or Tier 2)."""
    return classify_item_prep_tier(item) > 0


def _is_partial_or_temp_path(path: Path) -> bool:
    """Return True if path looks like an incomplete `.part*`, `.tmp*`, or `.aria2` artifact."""
    name = path.name.lower()
    if not name:
        return False
    stripped = name.lstrip(".")
    parts = stripped.split(".")
    if len(parts) < 2:
        return stripped in ("part", "tmp", "aria2")
    for tok in parts[1:]:
        if tok == "aria2" or tok.startswith("part") or tok.startswith("tmp"):
            return True
    return False


def _dedupe_paths(paths: Sequence[Path]) -> list[Path]:
    seen: set[Path] = set()
    out: list[Path] = []
    for p in paths:
        if p not in seen:
            seen.add(p)
            out.append(p)
    return out


def _resolve_dest_lexical(dest_rel: str, prestage_dir: Path) -> Path:
    cleaned = dest_rel[len("prestage/") :] if dest_rel.startswith("prestage/") else dest_rel
    rel_posix = PurePosixPath(cleaned)
    if rel_posix.is_absolute() or ".." in rel_posix.parts or not rel_posix.parts:
        raise ValueError(f"item.dest must be a safe relative path under prestage/, got {dest_rel!r}")
    base = validate_media_backups_path(prestage_dir, label="prestage_dir")
    return base.joinpath(*rel_posix.parts)


def _enumerate_item_bundle_candidates(
    dest_path: Path,
    item: Mapping[str, Any],
    references: Mapping[str, Any],
    study_root: Path,
    prestage_dir: Path,
) -> tuple[list[Path], list[Path]]:
    """
    Return `(required_paths, optional_paths)` matching `plane0_conveyor._verify_post_action_outputs`
    and all alignment/reference/truth index sidecars.
    """
    required: list[Path] = [dest_path]
    optional: list[Path] = []
    post_action = str(item.get("post_action") or "").strip()
    name = dest_path.name

    if name.endswith(".cram"):
        crai = Path(f"{dest_path}.crai")
        required.append(crai)
        alt_crai = dest_path.with_suffix(".crai")
        if alt_crai != crai:
            optional.append(alt_crai)
    elif name.endswith(".bam"):
        bai = Path(f"{dest_path}.bai")
        optional.extend([bai, dest_path.with_suffix(".bai"), Path(f"{dest_path}.csi")])
    elif name.endswith((".vcf.gz", ".bcf", ".bed.gz", ".gz")) and post_action != "gunzip_faidx":
        optional.extend([Path(f"{dest_path}.tbi"), Path(f"{dest_path}.csi")])

    if post_action == "append_is_decoys":
        for ext in APPEND_DECOYS_SIDECARS:
            required.append(Path(f"{dest_path}{ext}"))
        optional.extend([dest_path.with_suffix(".dict"), Path(f"{dest_path}.dict")])
    elif post_action == "gunzip_faidx":
        target_fa = Path(str(dest_path)[: -len(".gz")]) if name.endswith(".gz") else dest_path
        if target_fa != dest_path:
            required.append(target_fa)
        required.append(Path(f"{target_fa}.fai"))
        optional.extend([target_fa.with_suffix(".dict"), Path(f"{target_fa}.dict")])
        for ext in _BWA_INDEX_EXTS:
            optional.append(Path(f"{target_fa}{ext}"))
    elif post_action == "hisat2_build":
        default_prestage = DEFAULT_CACHE_DIR / "prestage"
        remapped_refs = _remap_references_for_staging(references, default_prestage, prestage_dir)
        remapped_item = dict(item)
        if remapped_item.get("hisat2_prefix"):
            remapped_item["hisat2_prefix"] = _remap_path_prefix(
                str(remapped_item["hisat2_prefix"]), default_prestage, prestage_dir
            )
        hs_prefix = _conveyor._resolve_hisat2_prefix(dest_path, remapped_item, remapped_refs, study_root, prestage_dir)
        hs_prefix = Path(_remap_path_prefix(str(hs_prefix), default_prestage, prestage_dir))
        for shard_idx in range(1, 9):
            required.append(Path(f"{hs_prefix}.{shard_idx}.ht2"))
    elif post_action == "normalize_colo829_sv_truth":
        if name.endswith(".gz"):
            required.append(Path(f"{dest_path}.tbi"))
            optional.append(Path(f"{dest_path}.csi"))
    elif post_action in ("liftover_bed", "merge_exome_plus_drivers_bed"):
        optional.extend([Path(f"{dest_path}.tbi"), Path(f"{dest_path}.csi")])

    if dest_path.suffix.lower() in (".fa", ".fasta", ".fna"):
        optional.append(Path(f"{dest_path}.fai"))
        optional.extend([dest_path.with_suffix(".dict"), Path(f"{dest_path}.dict")])
        for ext in _BWA_INDEX_EXTS:
            optional.append(Path(f"{dest_path}{ext}"))

    req_dedup = _dedupe_paths(required)
    req_set = set(req_dedup)
    opt_dedup = [p for p in _dedupe_paths(optional) if p not in req_set]
    return req_dedup, opt_dedup


def collect_item_bundle_paths(
    dest_path: Path,
    item: Mapping[str, Any],
    references: Mapping[str, Any],
    study_root: Path,
    prestage_dir: Path,
) -> list[Path]:
    """
    Collect an item's primary output plus ALL prep-generated sidecars present on disk
    (`.crai`, `.bai`, `.tbi`, `.csi`, `.fai`, `.dict`, `APPEND_DECOYS_SIDECARS`,
    `gunzip_faidx` uncompressed FASTA + `.fai`/`.dict`, and `hisat2_build` `.1..8.ht2`).

    Strictly rejects any `.part*`, `.tmp*`, or `.aria2` path (or active sibling `.aria2`
    or `.part.cram` in-flight file) by raising `ValueError`.
    """
    dest = Path(dest_path)
    if _is_partial_or_temp_path(dest):
        raise ValueError(f"Refusing partial/temporary artifact in Drive bundle: {dest}")

    inflight_aria2 = Path(f"{dest}.aria2")
    inflight_part_cram = dest.with_name(f".{dest.name}.part.cram")
    if inflight_aria2.exists() or inflight_part_cram.exists():
        raise ValueError(
            f"Refusing in-flight partial/aria2 artifact in Drive bundle: {dest} "
            f"(aria2={inflight_aria2.exists()}, part_cram={inflight_part_cram.exists()})"
        )

    required, optional = _enumerate_item_bundle_candidates(dest, item, references, study_root, prestage_dir)
    all_candidates = required + optional
    for cand in all_candidates:
        if _is_partial_or_temp_path(cand):
            raise ValueError(f"Refusing partial/temporary sidecar in Drive bundle: {cand}")

    if not dest.exists() or dest.is_symlink() or not dest.is_file():
        return []

    existing: list[Path] = []
    for cand in all_candidates:
        if cand.is_symlink():
            continue
        if cand.is_file() and cand.stat().st_size > 0:
            existing.append(cand)
    return existing


def _relative_posix_under(path: Path, base_dir: Path) -> str:
    base_res = validate_media_backups_path(base_dir, label="base_dir")
    p_res = validate_media_backups_path(path, label="bundle_path")
    try:
        rel = p_res.relative_to(base_res)
    except ValueError as exc:
        raise ValueError(f"Bundle path {p_res} escapes prestage_dir {base_res}") from exc
    return rel.as_posix()


def _resolve_rclone_bin(
    rclone_bin: str | None = None,
    env: Mapping[str, str] | None = None,
) -> str:
    if rclone_bin:
        return str(rclone_bin)
    resolved = _conveyor._resolve_tool("rclone", env)
    if resolved and resolved != "rclone":
        return resolved
    cand = DEFAULT_CACHE_DIR / "conda-cli" / "bin" / "rclone"
    if cand.is_file():
        return str(cand)
    return "rclone"


def resolve_rclone_config_path(
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    rclone_config: Path | str | None = None,
) -> Path:
    """Resolve and validate rclone.conf strictly under `/mnt/media_backups/`."""
    study_root, _ = resolve_cache_paths(cache_dir)
    raw = Path(rclone_config) if rclone_config is not None else (study_root / "xdg_config" / "rclone" / "rclone.conf")
    return validate_media_backups_path(raw, label="rclone_config")


def _enforce_rclone_conf_permissions(conf_path: Path) -> None:
    try:
        if conf_path.parent.exists():
            os.chmod(conf_path.parent, 0o700)
        if conf_path.is_file():
            os.chmod(conf_path, 0o600)
    except OSError:
        pass


@contextlib.contextmanager
def _per_invocation_tmpfs_rclone_conf(conf_path: Path):
    """
    Create an isolated per-invocation `0600` copy of `rclone.conf` strictly inside the same
    tmpfs directory (`conf_path.parent`) for long `>= 40 GiB` uploads, unlinking it in `finally:`.
    """
    validated = validate_media_backups_path(conf_path, label="rclone_config")
    if not validated.is_file():
        yield validated
        return
    inv_conf = validated.parent / f".rclone_inv_{os.getpid()}_{secrets.token_hex(4)}.conf"
    raw_bytes = validated.read_bytes()
    fd = os.open(str(inv_conf), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(raw_bytes)
        os.chmod(inv_conf, 0o600)
        yield inv_conf
    finally:
        try:
            inv_conf.unlink(missing_ok=True)
        except OSError:
            pass


def is_rclone_remote_configured(
    remote: str = DEFAULT_RCLONE_REMOTE,
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    rclone_config: Path | str | None = None,
) -> bool:
    """Return True iff `[<remote>]` exists inside the sandboxed rclone.conf (never logs secrets)."""
    conf_path = resolve_rclone_config_path(cache_dir, rclone_config)
    if not conf_path.is_file():
        return False
    parser = configparser.ConfigParser(interpolation=None)
    try:
        parser.read(str(conf_path), encoding="utf-8")
    except (OSError, configparser.Error):
        return False
    return parser.has_section(remote.rstrip(":"))


def _build_rclone_env(
    study_root: Path,
    conf_path: Path,
    base_env: Mapping[str, str] | None = None,
    *,
    materialize: bool = True,
) -> dict[str, str]:
    sandbox = StudySandboxEnv(study_root, base_env=base_env, materialize=materialize)
    run_env = dict(sandbox.env)
    run_env["RCLONE_CONFIG"] = str(conf_path)
    run_env["RCLONE_TEMP_DIR"] = str(sandbox.tmp_dir)
    return run_env


def _resolve_rclone_rc_socket_path(
    study_root: Path,
    env: Mapping[str, str] | None = None,
    *,
    sock_name: str | None = None,
    materialize: bool = True,
) -> Path:
    """
    Create a 0700 Unix-domain RC socket path strictly under `/mnt/media_backups/`
    respecting Linux's 108-byte `sockaddr_un.sun_path` ceiling.
    """
    eff_name = sock_name or f"rclone_rc_{secrets.token_hex(6)}.sock"
    candidates: list[Path] = [study_root / "xdg_runtime"]
    if env and env.get("XDG_RUNTIME_DIR"):
        candidates.append(Path(env["XDG_RUNTIME_DIR"]))
    candidates.append(DEFAULT_CACHE_DIR / "xdg_runtime")

    for cand_dir in candidates:
        try:
            validated_dir = validate_media_backups_path(cand_dir, label="xdg_runtime")
        except ValueError:
            continue
        sock_path = validated_dir / eff_name
        if len(str(sock_path).encode("utf-8")) <= _MAX_UNIX_SOCK_BYTES:
            if materialize:
                validated_dir.mkdir(parents=True, exist_ok=True)
                try:
                    os.chmod(validated_dir, 0o700)
                except OSError:
                    pass
            return sock_path

    # Shortest valid directory under /mnt/media_backups/ (study_root itself or its parent)
    fallback_dir = validate_media_backups_path(DEFAULT_CACHE_DIR / "xdg_runtime", label="xdg_runtime")
    if materialize:
        fallback_dir.mkdir(parents=True, exist_ok=True)
        try:
            os.chmod(fallback_dir, 0o700)
        except OSError:
            pass
    return fallback_dir / eff_name


def _resolve_mount_rc_socket_path(
    study_root: Path,
    mount_point: Path,
    env: Mapping[str, str] | None = None,
    *,
    materialize: bool = True,
) -> Path:
    mp_hash = hashlib.sha256(str(mount_point.resolve()).encode("utf-8")).hexdigest()[:12]
    return _resolve_rclone_rc_socket_path(
        study_root,
        env,
        sock_name=f"rclone_mount_{mp_hash}.sock",
        materialize=materialize,
    )


def _has_flag(args: Sequence[str], flag: str) -> bool:
    prefix = flag + "="
    return any(tok == flag or tok.startswith(prefix) for tok in args)


def _get_flag_value(args: Sequence[str], flag: str) -> str | None:
    prefix = flag + "="
    for idx, tok in enumerate(args):
        if tok == flag and idx + 1 < len(args):
            val = str(args[idx + 1]).strip()
            return val or None
        if tok.startswith(prefix):
            val = tok[len(prefix) :].strip()
            return val or None
    return None


def _is_drive_remote_in_conf(conf_path: Path, rclone_args: Sequence[str]) -> bool:
    """Return True iff any remote:path token in rclone_args targets a `type = drive` section in conf_path."""
    if not conf_path.is_file():
        return False
    remote_names: set[str] = set()
    for tok in rclone_args:
        s = str(tok)
        if not s or s.startswith("-") or s.startswith("/") or "://" in s or ":" not in s:
            continue
        rem = s.split(":", 1)[0].strip()
        if rem and "/" not in rem:
            remote_names.add(rem)
    if not remote_names:
        return False
    cfg = configparser.ConfigParser(interpolation=None)
    try:
        cfg.read(str(conf_path), encoding="utf-8")
    except (OSError, configparser.Error):
        return False
    for rem in remote_names:
        if cfg.has_section(rem) and cfg.get(rem, "type", fallback="").strip().lower() == "drive":
            return True
    return False


def _rclone_rc_set_bwlimit(
    rclone_bin: str,
    sock_path: Path,
    bwlimit: str,
    *,
    rclone_config: Path,
    env: Mapping[str, str],
    timeout_sec: float = 4.0,
) -> dict[str, Any] | None:
    cmd = [
        rclone_bin,
        "rc",
        "--config",
        str(rclone_config),
        "--unix-socket",
        str(sock_path),
        "core/bwlimit",
        f"rate={bwlimit}",
    ]
    try:
        res = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=dict(env),
            timeout=timeout_sec,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    if res.returncode != 0:
        return None
    try:
        parsed = json.loads(res.stdout)
        return parsed if isinstance(parsed, dict) else {"raw": res.stdout.strip()}
    except ValueError:
        return {"raw": res.stdout.strip()}


def _rclone_rc_get_stats(
    rclone_bin: str,
    sock_path: Path,
    *,
    rclone_config: Path,
    env: Mapping[str, str],
    timeout_sec: float = 4.0,
) -> dict[str, Any] | None:
    cmd = [
        rclone_bin,
        "rc",
        "--config",
        str(rclone_config),
        "--unix-socket",
        str(sock_path),
        "core/stats",
    ]
    try:
        res = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=dict(env),
            timeout=timeout_sec,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    if res.returncode != 0:
        return None
    try:
        parsed = json.loads(res.stdout)
        return parsed if isinstance(parsed, dict) else None
    except ValueError:
        return None


def run_rclone_with_live_qos(
    rclone_args: Sequence[str],
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    hysteresis_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
    on_bwlimit_change: Callable[[StudyNetworkQoSBudget, dict[str, Any]], None] | None = None,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
) -> RcloneRunResult:
    """
    Execute an `rclone` invocation wrapped in `nice -n 19 ionice -c 3` with a 0700
    Unix-domain RC socket (`--rc --rc-no-auth --rc-addr unix://<sock>`, unlinked in
    `finally`) and a live watcher updating `core/bwlimit` via `QoSHysteresisController`.
    """
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    probe_fn = qos_probe_fn or (lambda: probe_media_qos_snapshot(ignore_blackout=ignore_blackout))
    qos_ctrl = QoSHysteresisController(cooldown_sec=hysteresis_sec)

    init_snap = probe_fn()
    if ignore_blackout and init_snap.in_maintenance_blackout:
        init_snap = dataclasses.replace(init_snap, in_maintenance_blackout=False)
    initial_budget = qos_ctrl.update(solve_study_network_qos(init_snap))

    sock_path = _resolve_rclone_rc_socket_path(study_root, run_env)
    try:
        if sock_path.exists():
            sock_path.unlink()
    except OSError:
        pass

    args_list = [str(a) for a in rclone_args]
    subcmd = next((a for a in args_list if not a.startswith("-")), "")
    is_transfer = subcmd in _RCLONE_TRANSFER_SUBCMDS

    explicit_bwlimit = _get_flag_value(args_list, "--bwlimit")
    env_bwlimit = str(run_env.get("RCLONE_BWLIMIT") or "").strip() or None
    pinned_bwlimit = explicit_bwlimit or env_bwlimit

    env_tpslimit = str(run_env.get("RCLONE_TPSLIMIT") or "").strip() or None
    env_tpslimit_burst = str(run_env.get("RCLONE_TPSLIMIT_BURST") or "").strip() or None
    env_transfers = str(run_env.get("RCLONE_TRANSFERS") or "").strip() or None

    base_cmd: list[str] = [rc_bin, *args_list]
    if not _has_flag(args_list, "--config"):
        base_cmd.extend(["--config", str(conf_path)])
    if not _has_flag(args_list, "--rc"):
        base_cmd.append("--rc")
    if not _has_flag(args_list, "--rc-no-auth"):
        base_cmd.append("--rc-no-auth")
    if not _has_flag(args_list, "--rc-addr"):
        base_cmd.extend(["--rc-addr", f"unix://{sock_path}"])
    if not _has_flag(args_list, "--bwlimit"):
        base_cmd.extend(["--bwlimit", pinned_bwlimit if pinned_bwlimit is not None else initial_budget.rclone_bwlimit])
    if not _has_flag(args_list, "--tpslimit"):
        base_cmd.extend(["--tpslimit", env_tpslimit if env_tpslimit is not None else str(initial_budget.rclone_tpslimit)])
    if not _has_flag(args_list, "--tpslimit-burst"):
        if env_tpslimit_burst is not None:
            eff_burst = env_tpslimit_burst
        else:
            eff_tps_str = _get_flag_value(args_list, "--tpslimit") or env_tpslimit
            try:
                eff_tps_val = float(eff_tps_str) if eff_tps_str is not None else float(initial_budget.rclone_tpslimit)
            except ValueError:
                eff_tps_val = float(initial_budget.rclone_tpslimit)
            eff_burst = str(max(1, int(math.ceil(eff_tps_val))))
        base_cmd.extend(["--tpslimit-burst", eff_burst])
    if is_transfer:
        if not _has_flag(args_list, "--transfers"):
            base_cmd.extend(["--transfers", env_transfers if env_transfers is not None else str(initial_budget.rclone_transfers)])
        if not _has_flag(args_list, "--checkers"):
            base_cmd.extend(["--checkers", str(initial_budget.rclone_checkers)])
        if not _has_flag(args_list, "--low-level-retries"):
            base_cmd.extend(["--low-level-retries", "10"])
        if not _has_flag(args_list, "--retries"):
            base_cmd.extend(["--retries", "3"])
        if _is_drive_remote_in_conf(conf_path, args_list):
            eff_chunk = str(run_env.get("RCLONE_DRIVE_CHUNK_SIZE") or "64M").strip() or "64M"
            eff_cutoff = str(run_env.get("RCLONE_DRIVE_UPLOAD_CUTOFF") or eff_chunk).strip() or eff_chunk
            if not _has_flag(args_list, "--drive-chunk-size"):
                base_cmd.extend(["--drive-chunk-size", eff_chunk])
            if not _has_flag(args_list, "--drive-upload-cutoff"):
                base_cmd.extend(["--drive-upload-cutoff", eff_cutoff])

    wrapped_cmd = _conveyor._wrap_low_priority_cmd(base_cmd, env=run_env)
    sup = supervisor or ProcessGroupSupervisor()
    sup.register_temp_path(sock_path)

    proc: subprocess.Popen[Any] | None = None
    stdout_chunks: list[str] = []
    stderr_chunks: list[str] = []
    bwlimit_updates: list[dict[str, Any]] = []
    bwlimit_pinned = pinned_bwlimit is not None
    current_applied_bwlimit = pinned_bwlimit if bwlimit_pinned else initial_budget.rclone_bwlimit
    desired_budget = initial_budget
    observed_bytes_transferred: int | None = None

    try:
        proc = sup.popen(
            wrapped_cmd,
            env=run_env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        def _drain(stream: Any, sink: list[str]) -> None:
            if stream is None:
                return
            try:
                for chunk in stream:
                    sink.append(chunk)
            except Exception:  # noqa: BLE001
                pass

        out_thread = threading.Thread(target=_drain, args=(proc.stdout, stdout_chunks), daemon=True)
        err_thread = threading.Thread(target=_drain, args=(proc.stderr, stderr_chunks), daemon=True)
        out_thread.start()
        err_thread.start()

        poll_interval = max(0.05, float(qos_poll_sec))
        tick_sleep = min(0.1, max(0.02, poll_interval / 2.0))
        last_qos_check = time.monotonic()
        last_rc_attempt = 0.0

        while proc.poll() is None:
            now_mono = time.monotonic()
            if (now_mono - last_qos_check) >= poll_interval:
                last_qos_check = now_mono
                snap = probe_fn()
                if ignore_blackout and snap.in_maintenance_blackout:
                    snap = dataclasses.replace(snap, in_maintenance_blackout=False)
                desired_budget = qos_ctrl.update(solve_study_network_qos(snap), now_mono=now_mono)
                if is_transfer and sock_path.exists():
                    stats_resp = _rclone_rc_get_stats(
                        rc_bin,
                        sock_path,
                        rclone_config=conf_path,
                        env=run_env,
                    )
                    if isinstance(stats_resp, dict) and stats_resp.get("bytes") is not None:
                        try:
                            b_val = int(stats_resp["bytes"])
                            if b_val >= 0:
                                observed_bytes_transferred = max(observed_bytes_transferred or 0, b_val)
                        except (TypeError, ValueError):
                            pass

            if (
                not bwlimit_pinned
                and desired_budget.rclone_bwlimit != current_applied_bwlimit
                and sock_path.exists()
                and (now_mono - last_rc_attempt) >= min(0.1, poll_interval)
            ):
                last_rc_attempt = now_mono
                rc_resp = _rclone_rc_set_bwlimit(
                    rc_bin,
                    sock_path,
                    desired_budget.rclone_bwlimit,
                    rclone_config=conf_path,
                    env=run_env,
                )
                if rc_resp is not None:
                    current_applied_bwlimit = desired_budget.rclone_bwlimit
                    rec = {
                        "timestamp": time.time(),
                        "tier": desired_budget.tier,
                        "bwlimit": desired_budget.rclone_bwlimit,
                        "reason": desired_budget.reason,
                        "rc_response": rc_resp,
                    }
                    bwlimit_updates.append(rec)
                    if on_bwlimit_change is not None:
                        on_bwlimit_change(desired_budget, rc_resp)

            time.sleep(tick_sleep)

        out_thread.join(timeout=2.0)
        err_thread.join(timeout=2.0)
        rc = int(proc.returncode if proc.returncode is not None else 1)
        return RcloneRunResult(
            returncode=rc,
            ok=(rc == 0),
            stdout="".join(stdout_chunks),
            stderr="".join(stderr_chunks),
            cmd=tuple(wrapped_cmd),
            rc_socket_path=sock_path,
            initial_budget=initial_budget,
            final_budget=desired_budget,
            bwlimit_updates=tuple(bwlimit_updates),
            bytes_transferred=observed_bytes_transferred,
        )
    finally:
        if proc is not None:
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
                except OSError:
                    pass
                try:
                    proc.wait(timeout=3.0)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                    except OSError:
                        pass
            for strm in (proc.stdout, proc.stderr):
                if strm is not None:
                    try:
                        strm.close()
                    except OSError:
                        pass
            with sup._lock:
                sup._procs.pop(proc.pid, None)
        sup.unregister_temp_path(sock_path)
        try:
            if sock_path.exists() or sock_path.is_symlink():
                sock_path.unlink()
        except OSError:
            pass


_TRANSIENT_RCLONE_ERR_TOKENS: tuple[str, ...] = (
    "timeout",
    "timed out",
    "rate",
    "429",
    "500",
    "502",
    "503",
    "504",
    "temporary",
    "connection reset",
    "eof",
    "tls handshake",
)


def _is_transient_rclone_stderr(stderr_text: str) -> bool:
    low = (stderr_text or "").lower()
    return any(tok in low for tok in _TRANSIENT_RCLONE_ERR_TOKENS)


class RcloneOAuthHoldError(RuntimeError):
    """Raised when Google Drive OAuth token is stale/expired or blocked by cloud-NAT challenge."""


_OAUTH_STALE_RCLONE_ERR_TOKENS: tuple[str, ...] = (
    "oauth2:",
    "invalid_grant",
    "token expired",
    "token has been expired",
    "401 unauthorized",
    "error 401",
    "unauthenticated",
    "automated queries",
    "support.google.com/websearch/answer/86640",
)

_DAILY_QUOTA_RCLONE_ERR_TOKENS: tuple[str, ...] = (
    "userratelimitexceeded",
    "storagequotaexceeded",
    "daily limit",
    "750 gb",
    "upload limit",
)

_EXTRA_TRANSIENT_RCLONE_ERR_TOKENS: tuple[str, ...] = (
    "ratelimitexceeded",
    "backenderror",
    "internalerror",
    "broken pipe",
    "unexpected eof",
)


def _redact_rclone_stderr(stderr_text: str) -> str:
    out = str(stderr_text or "")
    out = re.sub(r'("(?:access_token|refresh_token|client_secret)"\s*:\s*")[^"]+(")', r"\1<REDACTED>\2", out)
    out = re.sub(r"((?:client_secret|access_token|refresh_token)\s*=\s*)[^\s,;\"']+", r"\1<REDACTED>", out)
    out = re.sub(r"\bya29\.[A-Za-z0-9._-]+", "<REDACTED>", out)
    out = re.sub(r"1//0[A-Za-z0-9._-]+", "<REDACTED>", out)
    out = re.sub(r"\bGOCSPX-[A-Za-z0-9._-]+", "<REDACTED>", out)
    return out


def classify_rclone_drive_error(stderr: str, returncode: int) -> str:
    """
    Classify an rclone Google Drive invocation outcome into one of:
    `'ok'`, `'daily_quota'`, `'oauth_stale'`, `'transient'`, or `'fatal'`.
    Checks daily quota and OAuth errors strictly before generic transient tokens.
    """
    if int(returncode) == 0:
        return "ok"
    low = (stderr or "").lower()
    if any(tok in low for tok in _DAILY_QUOTA_RCLONE_ERR_TOKENS):
        return "daily_quota"
    if any(tok in low for tok in _OAUTH_STALE_RCLONE_ERR_TOKENS):
        return "oauth_stale"
    if _is_transient_rclone_stderr(stderr) or any(tok in low for tok in _EXTRA_TRANSIENT_RCLONE_ERR_TOKENS):
        return "transient"
    return "fatal"


def probe_drive_quota(
    remote: str = DEFAULT_RCLONE_REMOTE,
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    tier2_min_free_bytes: int = TIER2_MIN_DRIVE_FREE_BYTES,
    env: Mapping[str, str] | None = None,
    timeout_sec: float = 90.0,
    retries: int = 3,
    retry_backoff_sec: float = 2.0,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> DriveQuotaInfo:
    """
    Query `rclone about --json <remote>:` and compute Tier-2 eligibility.
    Unlimited Workspace remotes report `free=None`, which is treated as Tier-2 eligible.
    """
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    remote_name = remote.rstrip(":")
    attempts = max(1, int(retries))
    last_err = ""
    res: subprocess.CompletedProcess[str] | None = None
    for attempt in range(attempts):
        try:
            res = subprocess.run(
                [rc_bin, "about", "--json", "--config", str(conf_path), f"{remote_name}:"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                env=run_env,
                timeout=timeout_sec,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            res = None
            last_err = str(exc)
            if attempt + 1 < attempts:
                sleep_fn(float(retry_backoff_sec) * (2**attempt))
                continue
            raise RuntimeError(f"rclone about timed out/failed on {remote_name}: {last_err}") from exc
        if res.returncode == 0:
            break
        last_err = res.stderr.strip()[-300:]
        if attempt + 1 < attempts and _is_transient_rclone_stderr(res.stderr):
            sleep_fn(float(retry_backoff_sec) * (2**attempt))
            continue
        raise RuntimeError(f"rclone about failed on {remote_name}: {last_err}")
    if res is None or res.returncode != 0:
        raise RuntimeError(f"rclone about failed on {remote_name}: {last_err}")
    try:
        raw = json.loads(res.stdout)
    except ValueError as exc:
        raise RuntimeError(f"rclone about returned invalid JSON for {remote_name}: {res.stdout[:200]}") from exc
    if not isinstance(raw, dict):
        raise RuntimeError(f"rclone about returned non-dict payload for {remote_name}: {type(raw).__name__}")

    def _opt_int(val: Any) -> int | None:
        if val is None or isinstance(val, bool):
            return None
        try:
            return int(val)
        except (TypeError, ValueError):
            return None

    total_b = _opt_int(raw.get("total"))
    used_b = _opt_int(raw.get("used"))
    free_b = _opt_int(raw.get("free"))
    trashed_b = _opt_int(raw.get("trashed"))
    other_b = _opt_int(raw.get("other"))
    tier2_ok = free_b is None or free_b >= int(tier2_min_free_bytes)

    return DriveQuotaInfo(
        remote=remote_name,
        total_bytes=total_b,
        used_bytes=used_b,
        free_bytes=free_b,
        trashed_bytes=trashed_b,
        other_bytes=other_b,
        tier2_eligible=tier2_ok,
        raw=raw,
    )


class RollingUploadLedger:
    """
    Append-only JSONL ledger tracking Google Drive uploads over a rolling 24h window
    so total uploads stay strictly beneath Google Drive's 750 GiB/day cliff (700 GiB cap).
    """

    def __init__(
        self,
        ledger_path: Path | str,
        *,
        max_daily_bytes: int = MAX_DAILY_UPLOAD_BYTES,
        window_sec: float = DAILY_UPLOAD_WINDOW_SEC,
    ) -> None:
        self.ledger_path = validate_media_backups_path(ledger_path, label="upload_ledger_path")
        self.lock_path = self.ledger_path.with_suffix(self.ledger_path.suffix + ".lock")
        self.max_daily_bytes = max(0, int(max_daily_bytes))
        self.window_sec = max(1.0, float(window_sec))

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

    def _load_entries_unlocked(self) -> list[dict[str, Any]]:
        if not self.ledger_path.is_file():
            return []
        entries: list[dict[str, Any]] = []
        with open(self.ledger_path, "r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                try:
                    rec = json.loads(s)
                except ValueError:
                    continue
                if isinstance(rec, dict):
                    entries.append(rec)
        return entries

    def _uploaded_bytes_in_window_unlocked(self, now_epoch: float | None = None) -> int:
        now = time.time() if now_epoch is None else float(now_epoch)
        cutoff = now - self.window_sec
        total = 0
        for rec in self._load_entries_unlocked():
            try:
                ts = float(rec.get("timestamp", 0.0))
                b = int(rec.get("bytes_uploaded", 0))
            except (TypeError, ValueError):
                continue
            if cutoff <= ts <= (now + 60.0) and b > 0:
                total += b
        return total

    def load_entries(self) -> list[dict[str, Any]]:
        with self._flock(shared=True):
            return self._load_entries_unlocked()

    def uploaded_bytes_in_window(self, now_epoch: float | None = None) -> int:
        with self._flock(shared=True):
            return self._uploaded_bytes_in_window_unlocked(now_epoch)

    def remaining_bytes(self, now_epoch: float | None = None) -> int:
        return max(0, self.max_daily_bytes - self.uploaded_bytes_in_window(now_epoch))

    def can_upload(self, needed_bytes: int, now_epoch: float | None = None) -> bool:
        need = max(0, int(needed_bytes))
        if need == 0:
            return True
        return need <= self.remaining_bytes(now_epoch)

    def try_reserve_or_check(
        self,
        needed_bytes: int,
        *,
        reserve_bytes: int = 0,
        now_epoch: float | None = None,
    ) -> bool:
        need = max(0, int(needed_bytes))
        res = max(0, int(reserve_bytes))
        with self._flock(shared=False):
            used = self._uploaded_bytes_in_window_unlocked(now_epoch)
            rem = max(0, self.max_daily_bytes - used)
            return (need + res) <= rem

    def record_upload(
        self,
        item_id: str,
        remote_path: str,
        bytes_uploaded: int,
        *,
        tier: int = 1,
        now_epoch: float | None = None,
    ) -> dict[str, Any]:
        now = time.time() if now_epoch is None else float(now_epoch)
        rec = {
            "timestamp": now,
            "item_id": str(item_id),
            "remote_path": str(remote_path),
            "bytes_uploaded": max(0, int(bytes_uploaded)),
            "tier": int(tier),
        }
        self.ledger_path.parent.mkdir(parents=True, exist_ok=True)
        with self._flock(shared=False):
            with open(self.ledger_path, "a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec, sort_keys=True) + "\n")
                fh.flush()
                os.fsync(fh.fileno())
        return rec

    def state(self, now_epoch: float | None = None) -> UploadQuotaState:
        used = self.uploaded_bytes_in_window(now_epoch)
        return UploadQuotaState(
            uploaded_last_24h_bytes=used,
            remaining_daily_bytes=max(0, self.max_daily_bytes - used),
            max_daily_upload_bytes=self.max_daily_bytes,
            window_sec=self.window_sec,
        )


def _remote_file_info(
    remote_target: str,
    *,
    rclone_bin: str,
    rclone_config: Path,
    env: Mapping[str, str],
    timeout_sec: float = 90.0,
    retries: int = 3,
    retry_backoff_sec: float = 2.0,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> dict[str, Any] | None:
    """
    Return remote object metadata via `rclone lsjson --stat`, or None if absent or
    unreachable after retries. Catches subprocess.TimeoutExpired / OSError so a
    single transient Google Drive p99 latency spike never crashes a multi-hour sync.
    """
    attempts = max(1, int(retries))
    res: subprocess.CompletedProcess[str] | None = None
    for attempt in range(attempts):
        try:
            res = subprocess.run(
                [
                    rclone_bin,
                    "lsjson",
                    "--stat",
                    "--config",
                    str(rclone_config),
                    "--no-modtime",
                    "--no-mimetype",
                    remote_target,
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                env=dict(env),
                timeout=timeout_sec,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired):
            res = None
            if attempt + 1 < attempts:
                sleep_fn(float(retry_backoff_sec) * (2**attempt))
                continue
            return None
        if res.returncode == 0:
            break
        if attempt + 1 < attempts and _is_transient_rclone_stderr(res.stderr):
            sleep_fn(float(retry_backoff_sec) * (2**attempt))
            continue
        return None
    if res is None or res.returncode != 0:
        return None
    try:
        parsed = json.loads(res.stdout)
    except ValueError:
        return None
    if isinstance(parsed, dict):
        if parsed.get("IsDir"):
            return None
        return parsed
    if isinstance(parsed, list) and len(parsed) == 1 and isinstance(parsed[0], dict):
        if parsed[0].get("IsDir"):
            return None
        return parsed[0]
    return None


def _parse_iso_epoch(raw: Any) -> float | None:
    if not isinstance(raw, str):
        return None
    text = raw.strip()
    if not text:
        return None
    if text.endswith("Z"):
        text = text[:-1] + "+00:00"
    m = re.match(r"^(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2})(\.\d+)?([+-]\d{2}:\d{2})?$", text)
    if m:
        base, frac, tz = m.groups()
        if frac and len(frac) > 7:
            frac = frac[:7]
        text = f"{base}{frac or ''}{tz or ''}"
    try:
        dt = datetime.datetime.fromisoformat(text)
    except ValueError:
        return None
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=datetime.timezone.utc)
    return dt.timestamp()


def _list_remote_files_recursive(
    remote_dir: str,
    *,
    rclone_bin: str,
    rclone_config: Path,
    env: Mapping[str, str],
    timeout_sec: float = 180.0,
    retries: int = 2,
    retry_backoff_sec: float = 3.0,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> tuple[bool, dict[str, dict[str, Any]]]:
    """
    List remote files recursively via `rclone lsjson -R --files-only`.
    Returns `(listing_ok, {rel_posix_path: entry})`. Missing remote directories
    return `(True, {})`; config/auth/transport errors return `(False, {})`.
    """
    attempts = max(1, int(retries))
    res: subprocess.CompletedProcess[str] | None = None
    for attempt in range(attempts):
        try:
            res = subprocess.run(
                [
                    rclone_bin,
                    "lsjson",
                    "-R",
                    "--files-only",
                    "--no-mimetype",
                    "--config",
                    str(rclone_config),
                    remote_dir,
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                env=dict(env),
                timeout=timeout_sec,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired):
            res = None
            if attempt + 1 < attempts:
                sleep_fn(float(retry_backoff_sec) * (2**attempt))
                continue
            return False, {}
        if res.returncode == 0:
            break
        err_low = (res.stderr or "").lower()
        is_config_err = "didn't find section" in err_low or ("config" in err_low and "not found" in err_low)
        if not is_config_err and (
            res.returncode == 3 or "directory not found" in err_low or "doesn't exist" in err_low
        ):
            return True, {}
        if attempt + 1 < attempts and _is_transient_rclone_stderr(res.stderr):
            sleep_fn(float(retry_backoff_sec) * (2**attempt))
            continue
        return False, {}
    if res is None or res.returncode != 0:
        return False, {}
    try:
        parsed = json.loads(res.stdout)
    except ValueError:
        return False, {}
    if not isinstance(parsed, list):
        return False, {}
    out: dict[str, dict[str, Any]] = {}
    for entry in parsed:
        if not isinstance(entry, dict) or entry.get("IsDir"):
            continue
        rel = str(entry.get("Path") or "").lstrip("/")
        if rel:
            out[rel] = entry
    return True, out


def _compute_directory_upload_delta(
    local_root: Path,
    local_files: Sequence[Path],
    remote_dir: str,
    *,
    rclone_bin: str,
    rclone_config: Path,
    env: Mapping[str, str],
) -> tuple[bool, dict[str, dict[str, Any]], int, int]:
    """
    Compute `(remote_listing_ok, remote_map, delta_bytes, delta_files_count)` so unchanged
    files already present on Drive do not burn the 700 GiB/24h upload ledger.
    """
    remote_ok, remote_map = _list_remote_files_recursive(
        remote_dir,
        rclone_bin=rclone_bin,
        rclone_config=rclone_config,
        env=env,
    )
    delta_bytes = 0
    delta_files = 0
    for f in local_files:
        rel = f.relative_to(local_root).as_posix()
        st = f.stat()
        sz = int(st.st_size)
        if remote_ok:
            rem = remote_map.get(rel)
            if rem is not None and int(rem.get("Size", -1)) == sz:
                rem_mtime = _parse_iso_epoch(rem.get("ModTime"))
                if rem_mtime is None or abs(float(st.st_mtime) - rem_mtime) <= 1.0:
                    continue
        delta_bytes += sz
        delta_files += 1
    return remote_ok, remote_map, delta_bytes, delta_files


def _measure_post_failure_uploaded_bytes(
    pre_remote_map: Mapping[str, Mapping[str, Any]] | None,
    remote_dir: str,
    *,
    rclone_bin: str,
    rclone_config: Path,
    env: Mapping[str, str],
    rc_bytes_transferred: int | None,
) -> int:
    if rc_bytes_transferred is not None and rc_bytes_transferred > 0:
        return int(rc_bytes_transferred)
    if pre_remote_map is None:
        return 0
    post_ok, post_map = _list_remote_files_recursive(
        remote_dir,
        rclone_bin=rclone_bin,
        rclone_config=rclone_config,
        env=env,
    )
    if not post_ok:
        return 0
    uploaded = 0
    for rel, post_entry in post_map.items():
        sz = int(post_entry.get("Size", 0) or 0)
        if sz <= 0:
            continue
        pre_entry = pre_remote_map.get(rel)
        if pre_entry is None:
            uploaded += sz
        elif int(pre_entry.get("Size", -1)) != sz or pre_entry.get("ModTime") != post_entry.get("ModTime"):
            uploaded += sz
    return uploaded


def _remote_prestage_root(remote: str, remote_prefix: str) -> str:
    prefix = remote_prefix.strip("/")
    remote_name = remote.rstrip(":")
    if prefix:
        return f"{remote_name}:{prefix}/prestage"
    return f"{remote_name}:prestage"


def _remote_target_for_prestage_file(
    local_file: Path,
    prestage_dir: Path,
    remote: str,
    remote_prefix: str,
) -> str:
    rel_posix = _relative_posix_under(local_file, prestage_dir)
    return f"{_remote_prestage_root(remote, remote_prefix)}/{rel_posix}"


def _load_manifest_and_items(
    manifest_path: Path | str,
    pod_id: str | None,
    items: Sequence[Mapping[str, Any]] | None,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    references = dict(manifest.get("references") or {})
    if items is not None:
        selected = [dict(it) for it in items]
    else:
        all_items = [dict(it) for it in (manifest.get("items") or [])]
        if pod_id is not None:
            selected = [it for it in all_items if str(it.get("pod_id") or "") == pod_id]
        else:
            selected = all_items
    return references, selected


def archive_pod_items_to_drive(
    *,
    pod_id: str | None = None,
    items: Sequence[Mapping[str, Any]] | None = None,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    verify_remote: bool = True,
    max_daily_upload_bytes: int = MAX_DAILY_UPLOAD_BYTES,
    tier2_min_free_bytes: int = TIER2_MIN_DRIVE_FREE_BYTES,
    upload_ledger_path: Path | str | None = None,
    quota_probe_fn: Callable[[], DriveQuotaInfo] | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    hysteresis_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
    now_fn: Callable[[], float] | None = None,
    dry_run: bool = False,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    pre_file_transfer_hook: Callable[[Path, str, int], None] | None = None,
    per_file_max_attempts: int = 1,
    per_file_retry_backoff_sec: float = 15.0,
    retry_sleep_fn: Callable[[float], None] = time.sleep,
    rclone_flags: Sequence[str] = (),
) -> dict[str, Any]:
    """
    Archive all `requires_any_prep(item)` artifacts (+ all generated sidecars) for `pod_id`
    (or explicit `items`) to Google Drive via live-QoS `rclone`, prioritizing Tier 1 before
    Tier 2, gating Tier 2 on `probe_drive_quota()`, enforcing the 700 GiB / 24h rolling
    upload ledger, and verifying remote byte sizes before reporting success.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    if not dry_run:
        _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env, materialize=not dry_run)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    references, selected_items = _load_manifest_and_items(manifest_path, pod_id, items)
    references = _remap_references_for_staging(references, DEFAULT_CACHE_DIR / "prestage", prestage_dir)
    ledger_p = Path(upload_ledger_path) if upload_ledger_path is not None else (study_root / DEFAULT_UPLOAD_LEDGER_NAME)
    ledger = RollingUploadLedger(ledger_p, max_daily_bytes=max_daily_upload_bytes)
    get_now = now_fn or time.time

    skipped_tier0: list[str] = []
    tier1_items: list[dict[str, Any]] = []
    tier2_items: list[dict[str, Any]] = []
    for it in selected_items:
        tier = classify_item_prep_tier(it)
        if tier == 0:
            skipped_tier0.append(str(it.get("id") or it.get("dest") or ""))
        elif tier == 1:
            tier1_items.append(it)
        else:
            tier2_items.append(it)

    quota: DriveQuotaInfo | None = None
    warnings: list[str] = []
    deferred_tier2_quota: list[dict[str, Any]] = []

    if quota_probe_fn is not None:
        quota = quota_probe_fn()
    elif tier2_items and not dry_run:
        quota = probe_drive_quota(
            remote=remote,
            cache_dir=study_root,
            rclone_config=conf_path,
            rclone_bin=rc_bin,
            tier2_min_free_bytes=tier2_min_free_bytes,
            env=run_env,
        )

    tier2_allowed = True
    if quota is not None:
        tier2_allowed = bool(quota.tier2_eligible) and (
            quota.free_bytes is None or quota.free_bytes >= int(tier2_min_free_bytes)
        )

    ordered_work: list[tuple[int, dict[str, Any]]] = [(1, it) for it in tier1_items]
    if tier2_items:
        if tier2_allowed:
            ordered_work.extend((2, it) for it in tier2_items)
        else:
            free_gib = (quota.free_bytes / (1024**3)) if (quota and quota.free_bytes is not None) else 0.0
            min_gib = tier2_min_free_bytes / (1024**3)
            warn_msg = (
                f"Deferring {len(tier2_items)} Tier-2 PER_CONTIG_HTTPS_CRAM item(s): "
                f"Drive free space {free_gib:.1f} GiB < threshold {min_gib:.1f} GiB (Tier-1 protected)"
            )
            warnings.append(warn_msg)
            for it in tier2_items:
                deferred_tier2_quota.append(
                    {
                        "id": str(it.get("id") or ""),
                        "tier": 2,
                        "dest": str(it.get("dest") or ""),
                        "free_bytes": quota.free_bytes if quota else None,
                        "threshold_bytes": int(tier2_min_free_bytes),
                        "reason": f"drive_free_below_tier2_threshold ({free_gib:.1f} GiB < {min_gib:.1f} GiB)",
                    }
                )

    archived: list[dict[str, Any]] = []
    already_archived: list[dict[str, Any]] = []
    skipped_missing: list[str] = []
    skipped_partial: list[dict[str, Any]] = []
    deferred_daily_cap: list[dict[str, Any]] = []
    failed: list[dict[str, Any]] = []

    preindex_fetched = False
    preindex_ok = False
    preindex_map: dict[str, dict[str, Any]] = {}
    prestage_remote_root = _remote_prestage_root(remote, remote_prefix)
    quota_cooldown_triggered = False

    for work_idx, (tier, it) in enumerate(ordered_work):
        iid = str(it.get("id") or it.get("dest") or "")
        dest_raw = str(it.get("dest") or "")
        if not dest_raw:
            skipped_missing.append(iid)
            continue

        try:
            dest_path = _resolve_dest_lexical(dest_raw, prestage_dir)
            bundle = collect_item_bundle_paths(dest_path, it, references, study_root, prestage_dir)
        except ValueError as exc:
            skipped_partial.append({"id": iid, "tier": tier, "reason": str(exc)})
            continue

        if not dest_path.exists() or dest_path.is_symlink() or not dest_path.is_file():
            skipped_missing.append(iid)
            continue

        required_paths, _ = _enumerate_item_bundle_candidates(dest_path, it, references, study_root, prestage_dir)
        missing_req = [
            req_p.name
            for req_p in required_paths
            if req_p.is_symlink() or not req_p.is_file() or req_p.stat().st_size <= 0
        ]
        if missing_req:
            failed.append(
                {
                    "id": iid,
                    "tier": tier,
                    "reason": f"incomplete bundle: missing or empty required file(s): {', '.join(missing_req)}",
                }
            )
            continue

        if not bundle:
            skipped_missing.append(iid)
            continue

        if it.get("post_action"):
            pa_ok, pa_msg = _verify_post_action_outputs(
                dest_path,
                it,
                references=references,
                study_cache_root=study_root,
                prestage_dir=prestage_dir,
            )
            if not pa_ok:
                failed.append({"id": iid, "tier": tier, "reason": f"incomplete post_action bundle: {pa_msg}"})
                continue

        # Determine which files in bundle actually need upload vs already verified on remote
        if not dry_run and not preindex_fetched:
            preindex_fetched = True
            preindex_ok, preindex_map = _list_remote_files_recursive(
                prestage_remote_root,
                rclone_bin=rc_bin,
                rclone_config=conf_path,
                env=run_env,
            )

        file_plan: list[tuple[Path, str, str, int, bool]] = []
        plan_err: str | None = None
        for local_file in bundle:
            sz = int(local_file.stat().st_size)
            try:
                rel_posix = _relative_posix_under(local_file, prestage_dir)
                remote_target = _remote_target_for_prestage_file(local_file, prestage_dir, remote, remote_prefix)
            except ValueError as exc:
                plan_err = str(exc)
                break
            already_ok = False
            if not dry_run:
                if preindex_ok:
                    info = preindex_map.get(rel_posix)
                    if info is None:
                        info = _remote_file_info(
                            remote_target,
                            rclone_bin=rc_bin,
                            rclone_config=conf_path,
                            env=run_env,
                        )
                else:
                    info = _remote_file_info(
                        remote_target,
                        rclone_bin=rc_bin,
                        rclone_config=conf_path,
                        env=run_env,
                    )
                if info is not None and int(info.get("Size", -1)) == sz:
                    already_ok = True
            file_plan.append((local_file, rel_posix, remote_target, sz, already_ok))

        if plan_err is not None:
            failed.append({"id": iid, "tier": tier, "reason": plan_err})
            continue

        needed_bytes = sum(sz for _, _, _, sz, ok_rem in file_plan if not ok_rem)
        total_bundle_bytes = sum(sz for _, _, _, sz, _ in file_plan)

        if needed_bytes == 0 and not dry_run:
            already_archived.append(
                {
                    "id": iid,
                    "tier": tier,
                    "files": [str(p) for p, _, _, _, _ in file_plan],
                    "remote_paths": [r for _, _, r, _, _ in file_plan],
                    "bytes": total_bundle_bytes,
                    "verified": True,
                }
            )
            continue

        now_ts = float(get_now())
        if not ledger.can_upload(needed_bytes, now_epoch=now_ts):
            rem = ledger.remaining_bytes(now_epoch=now_ts)
            warnings.append(
                f"Deferring {iid} (Tier {tier}): needed {needed_bytes} B > remaining 24h Drive upload cap {rem} B"
            )
            deferred_daily_cap.append(
                {
                    "id": iid,
                    "tier": tier,
                    "needed_bytes": needed_bytes,
                    "remaining_daily_bytes": rem,
                    "reason": "daily_upload_cap_700gib_reached",
                }
            )
            continue

        if dry_run:
            archived.append(
                {
                    "id": iid,
                    "tier": tier,
                    "files": [str(p) for p, _, _, _, _ in file_plan],
                    "remote_paths": [r for _, _, r, _, _ in file_plan],
                    "bytes": total_bundle_bytes,
                    "verified": False,
                    "dry_run": True,
                }
            )
            continue

        wait_for_media_qos_clear(
            probe_fn=qos_probe_fn,
            sleep_fn=qos_sleep_fn,
            ignore_blackout=ignore_blackout,
        )

        item_err: str | None = None
        uploaded_bytes_item = 0
        hit_daily_quota = False
        max_attempts = max(1, int(per_file_max_attempts))
        for local_file, _rel_posix, remote_target, sz, already_ok in file_plan:
            if already_ok:
                continue
            file_ok = False
            for attempt in range(max_attempts):
                if pre_file_transfer_hook is not None:
                    try:
                        pre_file_transfer_hook(local_file, remote_target, sz)
                    except RcloneOAuthHoldError:
                        if uploaded_bytes_item > 0:
                            ledger.record_upload(
                                iid,
                                file_plan[0][2],
                                uploaded_bytes_item,
                                tier=tier,
                                now_epoch=float(get_now()),
                            )
                        raise
                    except RuntimeError as exc:
                        if uploaded_bytes_item > 0:
                            ledger.record_upload(
                                iid,
                                file_plan[0][2],
                                uploaded_bytes_item,
                                tier=tier,
                                now_epoch=float(get_now()),
                            )
                        raise RcloneOAuthHoldError(_redact_rclone_stderr(str(exc))) from exc

                is_large_upload = int(sz) >= LARGE_UPLOAD_THRESHOLD_BYTES
                extra_flags = [str(f) for f in rclone_flags]
                caller_pinned_chunk = _has_flag(extra_flags, "--drive-chunk-size") or bool(
                    str((env or {}).get("RCLONE_DRIVE_CHUNK_SIZE") or "").strip()
                )
                caller_pinned_cutoff = _has_flag(extra_flags, "--drive-upload-cutoff") or bool(
                    str((env or {}).get("RCLONE_DRIVE_UPLOAD_CUTOFF") or "").strip()
                )
                copyto_args: list[str] = ["copyto", *extra_flags]
                if is_large_upload and not caller_pinned_chunk:
                    copyto_args.extend(["--drive-chunk-size", LARGE_UPLOAD_DRIVE_CHUNK_SIZE])
                    if not caller_pinned_cutoff:
                        copyto_args.extend(["--drive-upload-cutoff", LARGE_UPLOAD_DRIVE_CHUNK_SIZE])
                copyto_args.extend([str(local_file), remote_target])
                conf_cm = (
                    _per_invocation_tmpfs_rclone_conf(conf_path)
                    if is_large_upload
                    else contextlib.nullcontext(conf_path)
                )
                with conf_cm as eff_conf_path:
                    inv_env = dict(run_env)
                    inv_env["RCLONE_CONFIG"] = str(eff_conf_path)
                    if is_large_upload and not caller_pinned_chunk:
                        inv_env["RCLONE_DRIVE_CHUNK_SIZE"] = LARGE_UPLOAD_DRIVE_CHUNK_SIZE
                        if not caller_pinned_cutoff:
                            inv_env["RCLONE_DRIVE_UPLOAD_CUTOFF"] = LARGE_UPLOAD_DRIVE_CHUNK_SIZE
                    res = run_rclone_with_live_qos(
                        copyto_args,
                        cache_dir=study_root,
                        rclone_config=eff_conf_path,
                        rclone_bin=rc_bin,
                        qos_probe_fn=qos_probe_fn,
                        qos_poll_sec=qos_poll_sec,
                        hysteresis_sec=hysteresis_sec,
                        ignore_blackout=ignore_blackout,
                        env=inv_env,
                        supervisor=supervisor,
                    )
                if res.ok:
                    uploaded_bytes_item += sz
                    file_ok = True
                    break

                if res.bytes_transferred is not None and res.bytes_transferred > 0:
                    uploaded_bytes_item += int(res.bytes_transferred)

                err_kind = classify_rclone_drive_error(res.stderr, res.returncode)
                redacted_tail = _redact_rclone_stderr(res.stderr.strip()[-250:])

                if err_kind == "oauth_stale":
                    if uploaded_bytes_item > 0:
                        ledger.record_upload(
                            iid,
                            file_plan[0][2],
                            uploaded_bytes_item,
                            tier=tier,
                            now_epoch=float(get_now()),
                        )
                    raise RcloneOAuthHoldError(
                        f"rclone copyto OAuth hold on {local_file.name} (rc={res.returncode}): {redacted_tail}"
                    )

                if err_kind == "daily_quota":
                    hit_daily_quota = True
                    quota_cooldown_triggered = True
                    warnings.append(
                        f"Drive API daily quota hit on {iid}/{local_file.name}; entering cooldown: {redacted_tail}"
                    )
                    break

                if err_kind == "transient" and (attempt + 1) < max_attempts:
                    backoff = min(300.0, max(0.0, float(per_file_retry_backoff_sec)) * (2**attempt))
                    retry_sleep_fn(backoff)
                    remote_parent = remote_target.rsplit("/", 1)[0]
                    try:
                        subprocess.run(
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
                            timeout=120.0,
                            check=False,
                        )
                    except (OSError, subprocess.TimeoutExpired):
                        pass
                    continue

                item_err = f"rclone copyto failed for {local_file.name} (rc={res.returncode}): {redacted_tail}"
                break

            if hit_daily_quota or not file_ok:
                break

        if hit_daily_quota:
            if uploaded_bytes_item > 0:
                ledger.record_upload(
                    iid,
                    file_plan[0][2],
                    uploaded_bytes_item,
                    tier=tier,
                    now_epoch=float(get_now()),
                )
            rem_now = ledger.remaining_bytes(now_epoch=float(get_now()))
            deferred_daily_cap.append(
                {
                    "id": iid,
                    "tier": tier,
                    "needed_bytes": needed_bytes,
                    "remaining_daily_bytes": rem_now,
                    "reason": "drive_api_user_rate_limit_exceeded",
                }
            )
            for rem_tier, rem_it in ordered_work[work_idx + 1 :]:
                deferred_daily_cap.append(
                    {
                        "id": str(rem_it.get("id") or rem_it.get("dest") or ""),
                        "tier": rem_tier,
                        "needed_bytes": int(rem_it.get("est_dest_bytes") or 0),
                        "remaining_daily_bytes": rem_now,
                        "reason": "drive_api_user_rate_limit_exceeded",
                    }
                )
            break

        if item_err is None and verify_remote:
            for local_file, rel_posix, remote_target, sz, already_ok in file_plan:
                if already_ok and preindex_ok:
                    continue
                info = _remote_file_info(
                    remote_target,
                    rclone_bin=rc_bin,
                    rclone_config=conf_path,
                    env=run_env,
                )
                if info is None:
                    item_err = f"remote verification failed: missing {remote_target}"
                    break
                rem_sz = int(info.get("Size", -1))
                if rem_sz != sz:
                    item_err = f"remote verification size mismatch for {local_file.name}: local={sz}, remote={rem_sz}"
                    break
                if preindex_ok:
                    preindex_map[rel_posix] = info

        if uploaded_bytes_item > 0:
            ledger.record_upload(
                iid,
                file_plan[0][2],
                uploaded_bytes_item,
                tier=tier,
                now_epoch=float(get_now()),
            )

        if item_err is not None:
            failed.append(
                {
                    "id": iid,
                    "tier": tier,
                    "reason": item_err,
                    "uploaded_bytes": uploaded_bytes_item,
                }
            )
            continue

        archived.append(
            {
                "id": iid,
                "tier": tier,
                "files": [str(p) for p, _, _, _, _ in file_plan],
                "remote_paths": [r for _, _, r, _, _ in file_plan],
                "bytes": total_bundle_bytes,
                "uploaded_bytes": uploaded_bytes_item,
                "verified": bool(verify_remote),
            }
        )

    tier1_failed_count = sum(1 for f in failed if int(f.get("tier", 1)) == 1)
    return {
        "pod_id": pod_id,
        "remote": remote.rstrip(":"),
        "remote_prefix": remote_prefix,
        "dry_run": dry_run,
        "quota": dataclasses.asdict(quota) if quota is not None else None,
        "upload_quota": dataclasses.asdict(ledger.state(float(get_now()))),
        "archived": archived,
        "already_archived": already_archived,
        "skipped_tier0": skipped_tier0,
        "skipped_missing": skipped_missing,
        "skipped_partial": skipped_partial,
        "deferred_tier2_quota": deferred_tier2_quota,
        "deferred_daily_cap": deferred_daily_cap,
        "quota_cooldown_triggered": quota_cooldown_triggered,
        "failed": failed,
        "tier1_failed_count": tier1_failed_count,
        "warnings": warnings,
        "ok": len(failed) == 0,
    }


def _remap_path_prefix(raw_path: str, old_base: Path, new_base: Path) -> str:
    if not raw_path:
        return raw_path
    p = Path(raw_path)
    if not p.is_absolute():
        return raw_path
    try:
        rel = p.resolve().relative_to(old_base.resolve())
        return str(new_base / rel)
    except ValueError:
        return raw_path


def _remap_references_for_staging(
    references: Mapping[str, Any],
    old_prestage: Path,
    stage_prestage: Path,
) -> dict[str, Any]:
    default_prestage = DEFAULT_CACHE_DIR / "prestage"
    remapped: dict[str, Any] = {}
    for ref_id, cfg in references.items():
        if not isinstance(cfg, Mapping):
            remapped[ref_id] = cfg
            continue
        copy_cfg = dict(cfg)
        for key in ("fasta_path", "bwa_prefix", "hisat2_prefix"):
            if copy_cfg.get(key):
                raw = str(copy_cfg[key])
                val = _remap_path_prefix(raw, old_prestage, stage_prestage)
                if val == raw:
                    val = _remap_path_prefix(raw, default_prestage, stage_prestage)
                copy_cfg[key] = val
        remapped[ref_id] = copy_cfg
    return remapped


def _verify_staged_item_before_promotion(
    *,
    stage_dest: Path,
    item: Mapping[str, Any],
    references: Mapping[str, Any],
    stage_root: Path,
    stage_prestage: Path,
    real_prestage: Path,
    env: Mapping[str, str],
) -> tuple[bool, str]:
    if not stage_dest.is_file() or stage_dest.stat().st_size <= 0:
        return False, f"staged primary output missing or empty: {stage_dest}"

    stage_refs = _remap_references_for_staging(references, real_prestage, stage_prestage)
    stage_item = dict(item)
    if stage_item.get("hisat2_prefix"):
        raw_hs = str(stage_item["hisat2_prefix"])
        remapped_hs = _remap_path_prefix(raw_hs, real_prestage, stage_prestage)
        if remapped_hs == raw_hs:
            remapped_hs = _remap_path_prefix(raw_hs, DEFAULT_CACHE_DIR / "prestage", stage_prestage)
        stage_item["hisat2_prefix"] = remapped_hs

    if stage_item.get("post_action"):
        pa_ok, pa_msg = _verify_post_action_outputs(
            stage_dest,
            stage_item,
            references=stage_refs,
            study_cache_root=stage_root,
            prestage_dir=stage_prestage,
        )
        if not pa_ok:
            return False, f"post_action verification failed: {pa_msg}"

    name = stage_dest.name
    if name.endswith((".cram", ".bam")):
        if name.endswith(".cram"):
            crai = Path(f"{stage_dest}.crai")
            if not crai.is_file() or crai.stat().st_size <= 0:
                return False, f"missing or empty .crai index for restored CRAM: {crai.name}"
        ref_id = item.get("ref_fasta_id")
        ref_entry = references.get(ref_id, {}) if ref_id else {}
        expected_sq_md5: Mapping[str, str] | None = (
            item.get("expected_sq_md5_subset") or ref_entry.get("expected_sq_md5_subset") or None
        )
        ok_al, msg_al = validate_cram_or_bam(
            stage_dest,
            expected_sq_md5=expected_sq_md5,
            min_mapped_reads=1,
            env=env,
        )
        if not ok_al:
            return False, msg_al
    elif name.endswith((".gz", ".bgz")):
        with open(stage_dest, "rb") as fh:
            if fh.read(2) != b"\x1f\x8b":
                return False, f"invalid gzip header magic on restored file: {stage_dest.name}"

    return True, "OK"


def restore_pod_items_from_drive(
    *,
    pod_id: str | None = None,
    items: Sequence[Mapping[str, Any]] | None = None,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    overwrite: bool = False,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    hysteresis_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
    dry_run: bool = False,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
) -> dict[str, Any]:
    """
    Restore prepped (`requires_any_prep`) items + all sidecars from Google Drive into an
    isolated staging directory under `$STUDY_CACHE_DIR/tmp/`, validate BOTH
    `validate_cram_or_bam` (`@SQ M5` + `quickcheck` + `idxstats`) and
    `_verify_post_action_outputs`, and atomically promote via `os.replace` ONLY after
    all checks pass.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    if not dry_run:
        _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env, materialize=not dry_run)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    references, selected_items = _load_manifest_and_items(manifest_path, pod_id, items)
    references = _remap_references_for_staging(references, DEFAULT_CACHE_DIR / "prestage", prestage_dir)
    sup = supervisor or ProcessGroupSupervisor()

    restored: list[dict[str, Any]] = []
    already_present: list[str] = []
    skipped_tier0: list[str] = []
    missing_on_remote: list[dict[str, Any]] = []
    failed: list[dict[str, Any]] = []

    preindex_fetched = False
    preindex_ok = False
    preindex_map: dict[str, dict[str, Any]] = {}
    prestage_remote_root = _remote_prestage_root(remote, remote_prefix)

    for it in selected_items:
        iid = str(it.get("id") or it.get("dest") or "")
        tier = classify_item_prep_tier(it)
        if tier == 0:
            skipped_tier0.append(iid)
            continue

        dest_raw = str(it.get("dest") or "")
        if not dest_raw:
            continue
        try:
            dest_path = _resolve_dest_lexical(dest_raw, prestage_dir)
            required_paths, optional_paths = _enumerate_item_bundle_candidates(
                dest_path, it, references, study_root, prestage_dir
            )
        except ValueError as exc:
            failed.append({"id": iid, "tier": tier, "reason": str(exc)})
            continue

        # Skip if already locally valid and overwrite=False
        if not overwrite and all(p.is_file() and not p.is_symlink() and p.stat().st_size > 0 for p in required_paths):
            ok_local, _ = _verify_staged_item_before_promotion(
                stage_dest=dest_path,
                item=it,
                references=references,
                stage_root=study_root,
                stage_prestage=prestage_dir,
                real_prestage=prestage_dir,
                env=run_env,
            )
            if ok_local:
                already_present.append(iid)
                continue

        # Probe remote for required + optional bundle files (using 1 lazy lsjson -R pre-index when not dry_run)
        if not dry_run and not preindex_fetched:
            preindex_fetched = True
            preindex_ok, preindex_map = _list_remote_files_recursive(
                prestage_remote_root,
                rclone_bin=rc_bin,
                rclone_config=conf_path,
                env=run_env,
            )

        missing_req: list[str] = []
        download_plan: list[tuple[Path, str]] = []
        plan_err: str | None = None
        for req_p in required_paths:
            try:
                rel_posix = _relative_posix_under(req_p, prestage_dir)
                rem_t = _remote_target_for_prestage_file(req_p, prestage_dir, remote, remote_prefix)
            except ValueError as exc:
                plan_err = str(exc)
                break
            if preindex_ok:
                info = preindex_map.get(rel_posix)
            else:
                info = _remote_file_info(rem_t, rclone_bin=rc_bin, rclone_config=conf_path, env=run_env)
            if info is None or int(info.get("Size", 0)) <= 0:
                missing_req.append(rem_t)
            else:
                download_plan.append((req_p, rem_t))

        if plan_err is not None:
            failed.append({"id": iid, "tier": tier, "reason": plan_err})
            continue

        if missing_req:
            missing_on_remote.append({"id": iid, "tier": tier, "missing": missing_req})
            continue

        for opt_p in optional_paths:
            try:
                rel_posix = _relative_posix_under(opt_p, prestage_dir)
                rem_t = _remote_target_for_prestage_file(opt_p, prestage_dir, remote, remote_prefix)
            except ValueError:
                continue
            if preindex_ok:
                info = preindex_map.get(rel_posix)
            else:
                info = _remote_file_info(rem_t, rclone_bin=rc_bin, rclone_config=conf_path, env=run_env)
            if info is not None and int(info.get("Size", 0)) > 0:
                download_plan.append((opt_p, rem_t))

        if dry_run:
            restored.append(
                {
                    "id": iid,
                    "tier": tier,
                    "files": [str(p) for p, _ in download_plan],
                    "dry_run": True,
                }
            )
            continue

        wait_for_media_qos_clear(
            probe_fn=qos_probe_fn,
            sleep_fn=qos_sleep_fn,
            ignore_blackout=ignore_blackout,
        )

        safe_iid = re.sub(r"[^A-Za-z0-9_.-]+", "_", iid)[:64]
        stage_root = study_root / "tmp" / f"drive_restore_{safe_iid}_{os.getpid()}_{secrets.token_hex(4)}"
        stage_prestage = stage_root / "prestage"
        stage_prestage.mkdir(parents=True, exist_ok=True)
        sup.register_temp_path(stage_root)

        try:
            staged_pairs: list[tuple[Path, Path]] = []
            dl_err: str | None = None
            for final_p, rem_t in download_plan:
                rel_posix = _relative_posix_under(final_p, prestage_dir)
                staged_p = stage_prestage.joinpath(*PurePosixPath(rel_posix).parts)
                staged_p.parent.mkdir(parents=True, exist_ok=True)
                res = run_rclone_with_live_qos(
                    ["copyto", rem_t, str(staged_p)],
                    cache_dir=study_root,
                    rclone_config=conf_path,
                    rclone_bin=rc_bin,
                    qos_probe_fn=qos_probe_fn,
                    qos_poll_sec=qos_poll_sec,
                    hysteresis_sec=hysteresis_sec,
                    ignore_blackout=ignore_blackout,
                    env=run_env,
                    supervisor=sup,
                )
                if not res.ok:
                    dl_err = f"rclone copyto restore failed for {final_p.name} (rc={res.returncode}): {res.stderr.strip()[-250:]}"
                    break
                staged_pairs.append((staged_p, final_p))

            if dl_err is not None:
                failed.append({"id": iid, "tier": tier, "reason": dl_err})
                continue

            dest_rel_posix = _relative_posix_under(dest_path, prestage_dir)
            stage_dest = stage_prestage.joinpath(*PurePosixPath(dest_rel_posix).parts)
            v_ok, v_msg = _verify_staged_item_before_promotion(
                stage_dest=stage_dest,
                item=it,
                references=references,
                stage_root=stage_root,
                stage_prestage=stage_prestage,
                real_prestage=prestage_dir,
                env=run_env,
            )
            if not v_ok:
                failed.append({"id": iid, "tier": tier, "reason": v_msg})
                continue

            # Atomic promotion: sidecars FIRST, primary dest LAST
            sidecar_pairs = [(sp, fp) for sp, fp in staged_pairs if fp != dest_path]
            primary_pairs = [(sp, fp) for sp, fp in staged_pairs if fp == dest_path]
            for sp, fp in sidecar_pairs + primary_pairs:
                validate_media_backups_path(fp.parent, label="restore_parent")
                fp.parent.mkdir(parents=True, exist_ok=True)
                os.replace(sp, fp)

            if it.get("post_action"):
                post_ok, post_msg = _verify_post_action_outputs(
                    dest_path,
                    it,
                    references=references,
                    study_cache_root=study_root,
                    prestage_dir=prestage_dir,
                )
                if not post_ok:
                    failed.append({"id": iid, "tier": tier, "reason": f"post-promotion verify failed: {post_msg}"})
                    continue

            restored.append(
                {
                    "id": iid,
                    "tier": tier,
                    "files": [str(fp) for _, fp in staged_pairs],
                    "verified": True,
                }
            )
        finally:
            sup.unregister_temp_path(stage_root)
            shutil.rmtree(stage_root, ignore_errors=True)

    return {
        "pod_id": pod_id,
        "remote": remote.rstrip(":"),
        "remote_prefix": remote_prefix,
        "dry_run": dry_run,
        "restored": restored,
        "already_present": already_present,
        "skipped_tier0": skipped_tier0,
        "missing_on_remote": missing_on_remote,
        "failed": failed,
        "ok": len(failed) == 0,
    }


def _collect_regular_files_non_temp(root_dir: Path) -> list[Path]:
    if not root_dir.is_dir():
        return []
    out: list[Path] = []
    for p in sorted(root_dir.rglob("*")):
        if p.is_symlink() or not p.is_file():
            continue
        if _is_partial_or_temp_path(p) or p.name.endswith((".lock", ".duckdb.wal")):
            continue
        out.append(p)
    return out


def _exclude_args(patterns: Sequence[str] = _SYNC_TEMP_EXCLUDES) -> list[str]:
    args: list[str] = []
    for pat in patterns:
        args.extend(["--exclude", pat])
    return args


def sync_csra_refseq_cache_with_drive(
    *,
    direction: Literal["push", "pull"] = "push",
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    max_daily_upload_bytes: int = MAX_DAILY_UPLOAD_BYTES,
    upload_ledger_path: Path | str | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    hysteresis_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
    now_fn: Callable[[], float] | None = None,
    dry_run: bool = False,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    rclone_flags: Sequence[str] = (),
) -> dict[str, Any]:
    """Mirror `$STUDY_CACHE_DIR/ncbi/public/refseq/` <-> `<remote>:<prefix>/ncbi/public/refseq/`."""
    if direction not in ("push", "pull"):
        raise ValueError(f"direction must be 'push' or 'pull', got {direction!r}")

    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    if not dry_run:
        _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env, materialize=not dry_run)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    local_refseq = validate_media_backups_path(study_root / "ncbi" / "public" / "refseq", label="refseq_dir")
    prefix = remote_prefix.strip("/")
    remote_dir = f"{remote.rstrip(':')}:{prefix}/ncbi/public/refseq" if prefix else f"{remote.rstrip(':')}:ncbi/public/refseq"
    ledger_p = Path(upload_ledger_path) if upload_ledger_path is not None else (study_root / DEFAULT_UPLOAD_LEDGER_NAME)
    ledger = RollingUploadLedger(ledger_p, max_daily_bytes=max_daily_upload_bytes)
    get_now = now_fn or time.time

    if direction == "push":
        files = _collect_regular_files_non_temp(local_refseq)
        total_bytes = sum(p.stat().st_size for p in files)
        if dry_run:
            return {
                "direction": "push",
                "local_dir": str(local_refseq),
                "remote_dir": remote_dir,
                "files_count": len(files),
                "bytes": total_bytes,
                "delta_bytes": total_bytes,
                "dry_run": True,
                "ok": True,
            }
        local_refseq.mkdir(parents=True, exist_ok=True)
        wait_for_media_qos_clear(
            probe_fn=qos_probe_fn,
            sleep_fn=qos_sleep_fn,
            ignore_blackout=ignore_blackout,
        )
        remote_ok, pre_remote_map, delta_bytes, delta_files = _compute_directory_upload_delta(
            local_refseq,
            files,
            remote_dir,
            rclone_bin=rc_bin,
            rclone_config=conf_path,
            env=run_env,
        )
        now_ts = float(get_now())
        if not ledger.can_upload(delta_bytes, now_epoch=now_ts):
            return {
                "direction": "push",
                "local_dir": str(local_refseq),
                "remote_dir": remote_dir,
                "files_count": len(files),
                "bytes": total_bytes,
                "delta_bytes": delta_bytes,
                "uploaded_bytes": 0,
                "deferred_daily_cap": True,
                "ok": False,
                "reason": "daily_upload_cap_700gib_reached",
            }
        if remote_ok and delta_files == 0:
            return {
                "direction": "push",
                "local_dir": str(local_refseq),
                "remote_dir": remote_dir,
                "files_count": len(files),
                "bytes": total_bytes,
                "delta_bytes": 0,
                "uploaded_bytes": 0,
                "skipped_unchanged": len(files),
                "returncode": 0,
                "stderr": "",
                "ok": True,
            }
        res = run_rclone_with_live_qos(
            ["copy", *[str(f) for f in rclone_flags], str(local_refseq), remote_dir, *_exclude_args()],
            cache_dir=study_root,
            rclone_config=conf_path,
            rclone_bin=rc_bin,
            qos_probe_fn=qos_probe_fn,
            qos_poll_sec=qos_poll_sec,
            hysteresis_sec=hysteresis_sec,
            ignore_blackout=ignore_blackout,
            env=run_env,
            supervisor=supervisor,
        )
        if res.ok:
            uploaded_bytes = delta_bytes
        else:
            uploaded_bytes = _measure_post_failure_uploaded_bytes(
                pre_remote_map if remote_ok else None,
                remote_dir,
                rclone_bin=rc_bin,
                rclone_config=conf_path,
                env=run_env,
                rc_bytes_transferred=res.bytes_transferred,
            )
        if uploaded_bytes > 0:
            ledger.record_upload("VDB_CSRA_REFSEQ", remote_dir, uploaded_bytes, tier=1, now_epoch=float(get_now()))
        return {
            "direction": "push",
            "local_dir": str(local_refseq),
            "remote_dir": remote_dir,
            "files_count": len(files),
            "bytes": total_bytes,
            "delta_bytes": delta_bytes,
            "uploaded_bytes": uploaded_bytes,
            "returncode": res.returncode,
            "stderr": res.stderr.strip()[-300:],
            "ok": res.ok,
        }

    # direction == "pull" -> stage then promote atomically
    if dry_run:
        return {
            "direction": "pull",
            "local_dir": str(local_refseq),
            "remote_dir": remote_dir,
            "dry_run": True,
            "ok": True,
        }

    wait_for_media_qos_clear(
        probe_fn=qos_probe_fn,
        sleep_fn=qos_sleep_fn,
        ignore_blackout=ignore_blackout,
    )

    sup = supervisor or ProcessGroupSupervisor()
    stage_dir = study_root / "tmp" / f"drive_refseq_pull_{os.getpid()}_{secrets.token_hex(4)}"
    stage_dir.mkdir(parents=True, exist_ok=True)
    sup.register_temp_path(stage_dir)
    try:
        res = run_rclone_with_live_qos(
            ["copy", remote_dir, str(stage_dir), *_exclude_args()],
            cache_dir=study_root,
            rclone_config=conf_path,
            rclone_bin=rc_bin,
            qos_probe_fn=qos_probe_fn,
            qos_poll_sec=qos_poll_sec,
            hysteresis_sec=hysteresis_sec,
            ignore_blackout=ignore_blackout,
            env=run_env,
            supervisor=sup,
        )
        if not res.ok:
            return {
                "direction": "pull",
                "local_dir": str(local_refseq),
                "remote_dir": remote_dir,
                "returncode": res.returncode,
                "stderr": res.stderr.strip()[-300:],
                "ok": False,
            }
        staged_files = _collect_regular_files_non_temp(stage_dir)
        local_refseq.mkdir(parents=True, exist_ok=True)
        for sf in staged_files:
            rel = sf.relative_to(stage_dir)
            dst = local_refseq / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            os.replace(sf, dst)
        return {
            "direction": "pull",
            "local_dir": str(local_refseq),
            "remote_dir": remote_dir,
            "files_count": len(staged_files),
            "bytes": sum((local_refseq / sf.relative_to(stage_dir)).stat().st_size for sf in staged_files),
            "returncode": 0,
            "ok": True,
        }
    finally:
        sup.unregister_temp_path(stage_dir)
        shutil.rmtree(stage_dir, ignore_errors=True)


def _validate_engine_tag(engine_tag: str) -> str:
    tag = str(engine_tag or "").strip()
    if not tag or "/" in tag or "\\" in tag or ".." in tag or not _ENGINE_TAG_RE.match(tag):
        raise ValueError(
            f"Invalid engine_tag {engine_tag!r}; expected safe identifier matching {_ENGINE_TAG_RE.pattern}"
        )
    return tag


def sync_run_artifacts_to_drive(
    engine_tag: str,
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    source_dir: Path | str | None = None,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    results_only: bool = False,
    max_daily_upload_bytes: int = MAX_DAILY_UPLOAD_BYTES,
    upload_ledger_path: Path | str | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    hysteresis_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
    now_fn: Callable[[], float] | None = None,
    dry_run: bool = False,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    rclone_flags: Sequence[str] = (),
) -> dict[str, Any]:
    """Push versioned run outputs under `$STUDY_CACHE_DIR/runs/<engine_tag>/` to Google Drive."""
    tag = _validate_engine_tag(engine_tag)
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    if not dry_run:
        _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env, materialize=not dry_run)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    local_run = validate_media_backups_path(
        Path(source_dir) if source_dir is not None else (study_root / "runs" / tag),
        label="run_source_dir",
    )
    if not local_run.is_dir():
        raise FileNotFoundError(f"Run artifacts directory not found: {local_run}")

    prefix = remote_prefix.strip("/")
    remote_dir = f"{remote.rstrip(':')}:{prefix}/runs/{tag}" if prefix else f"{remote.rstrip(':')}:runs/{tag}"
    excludes = list(_SYNC_TEMP_EXCLUDES)
    if results_only:
        excludes.append("calls/**")

    files = _collect_regular_files_non_temp(local_run)
    if results_only:
        files = [f for f in files if f.relative_to(local_run).parts[:1] != ("calls",)]
    total_bytes = sum(f.stat().st_size for f in files)

    ledger_p = Path(upload_ledger_path) if upload_ledger_path is not None else (study_root / DEFAULT_UPLOAD_LEDGER_NAME)
    ledger = RollingUploadLedger(ledger_p, max_daily_bytes=max_daily_upload_bytes)
    get_now = now_fn or time.time

    if dry_run:
        return {
            "engine_tag": tag,
            "local_dir": str(local_run),
            "remote_dir": remote_dir,
            "files_count": len(files),
            "bytes": total_bytes,
            "delta_bytes": total_bytes,
            "dry_run": True,
            "ok": True,
        }

    wait_for_media_qos_clear(
        probe_fn=qos_probe_fn,
        sleep_fn=qos_sleep_fn,
        ignore_blackout=ignore_blackout,
    )
    remote_ok, pre_remote_map, delta_bytes, delta_files = _compute_directory_upload_delta(
        local_run,
        files,
        remote_dir,
        rclone_bin=rc_bin,
        rclone_config=conf_path,
        env=run_env,
    )
    now_ts = float(get_now())
    if not ledger.can_upload(delta_bytes, now_epoch=now_ts):
        return {
            "engine_tag": tag,
            "local_dir": str(local_run),
            "remote_dir": remote_dir,
            "files_count": len(files),
            "bytes": total_bytes,
            "delta_bytes": delta_bytes,
            "uploaded_bytes": 0,
            "deferred_daily_cap": True,
            "ok": False,
            "reason": "daily_upload_cap_700gib_reached",
        }
    if remote_ok and delta_files == 0:
        return {
            "engine_tag": tag,
            "local_dir": str(local_run),
            "remote_dir": remote_dir,
            "files_count": len(files),
            "bytes": total_bytes,
            "delta_bytes": 0,
            "uploaded_bytes": 0,
            "skipped_unchanged": len(files),
            "returncode": 0,
            "stderr": "",
            "ok": True,
        }

    res = run_rclone_with_live_qos(
        ["copy", *[str(f) for f in rclone_flags], str(local_run), remote_dir, *_exclude_args(excludes)],
        cache_dir=study_root,
        rclone_config=conf_path,
        rclone_bin=rc_bin,
        qos_probe_fn=qos_probe_fn,
        qos_poll_sec=qos_poll_sec,
        hysteresis_sec=hysteresis_sec,
        ignore_blackout=ignore_blackout,
        env=run_env,
        supervisor=supervisor,
    )
    if res.ok:
        uploaded_bytes = delta_bytes
    else:
        uploaded_bytes = _measure_post_failure_uploaded_bytes(
            pre_remote_map if remote_ok else None,
            remote_dir,
            rclone_bin=rc_bin,
            rclone_config=conf_path,
            env=run_env,
            rc_bytes_transferred=res.bytes_transferred,
        )
    if uploaded_bytes > 0:
        ledger.record_upload(f"RUN:{tag}", remote_dir, uploaded_bytes, tier=1, now_epoch=float(get_now()))
    return {
        "engine_tag": tag,
        "local_dir": str(local_run),
        "remote_dir": remote_dir,
        "files_count": len(files),
        "bytes": total_bytes,
        "delta_bytes": delta_bytes,
        "uploaded_bytes": uploaded_bytes,
        "returncode": res.returncode,
        "stderr": res.stderr.strip()[-300:],
        "ok": res.ok,
    }


def sync_goldens_to_drive(
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    source_dir: Path | str | None = None,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    max_daily_upload_bytes: int = MAX_DAILY_UPLOAD_BYTES,
    upload_ledger_path: Path | str | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    hysteresis_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
    now_fn: Callable[[], float] | None = None,
    dry_run: bool = False,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
    rclone_flags: Sequence[str] = (),
) -> dict[str, Any]:
    """Push harvested G1-G4 goldens under `$STUDY_CACHE_DIR/goldens/` to Google Drive with delta ledgering."""
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    if not dry_run:
        _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env, materialize=not dry_run)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    local_goldens = validate_media_backups_path(
        Path(source_dir) if source_dir is not None else (study_root / "goldens"),
        label="goldens_dir",
    )
    prefix = remote_prefix.strip("/")
    remote_dir = f"{remote.rstrip(':')}:{prefix}/goldens" if prefix else f"{remote.rstrip(':')}:goldens"
    files = _collect_regular_files_non_temp(local_goldens)
    total_bytes = sum(f.stat().st_size for f in files)

    ledger_p = Path(upload_ledger_path) if upload_ledger_path is not None else (study_root / DEFAULT_UPLOAD_LEDGER_NAME)
    ledger = RollingUploadLedger(ledger_p, max_daily_bytes=max_daily_upload_bytes)
    get_now = now_fn or time.time

    if dry_run:
        return {
            "stage": "drive-sync-goldens",
            "local_dir": str(local_goldens),
            "remote_dir": remote_dir,
            "files_count": len(files),
            "bytes": total_bytes,
            "delta_bytes": total_bytes,
            "dry_run": True,
            "ok": True,
        }

    wait_for_media_qos_clear(
        probe_fn=qos_probe_fn,
        sleep_fn=qos_sleep_fn,
        ignore_blackout=ignore_blackout,
    )
    if not local_goldens.is_dir():
        return {
            "stage": "drive-sync-goldens",
            "local_dir": str(local_goldens),
            "remote_dir": remote_dir,
            "files_count": 0,
            "bytes": 0,
            "delta_bytes": 0,
            "uploaded_bytes": 0,
            "returncode": 0,
            "stderr": "",
            "ok": True,
        }

    remote_ok, pre_remote_map, delta_bytes, delta_files = _compute_directory_upload_delta(
        local_goldens,
        files,
        remote_dir,
        rclone_bin=rc_bin,
        rclone_config=conf_path,
        env=run_env,
    )
    now_ts = float(get_now())
    if not ledger.can_upload(delta_bytes, now_epoch=now_ts):
        return {
            "stage": "drive-sync-goldens",
            "local_dir": str(local_goldens),
            "remote_dir": remote_dir,
            "files_count": len(files),
            "bytes": total_bytes,
            "delta_bytes": delta_bytes,
            "uploaded_bytes": 0,
            "deferred_daily_cap": True,
            "ok": False,
            "reason": "daily_upload_cap_700gib_reached",
        }
    if remote_ok and delta_files == 0:
        return {
            "stage": "drive-sync-goldens",
            "local_dir": str(local_goldens),
            "remote_dir": remote_dir,
            "files_count": len(files),
            "bytes": total_bytes,
            "delta_bytes": 0,
            "uploaded_bytes": 0,
            "skipped_unchanged": len(files),
            "returncode": 0,
            "stderr": "",
            "ok": True,
        }

    res = run_rclone_with_live_qos(
        ["copy", *[str(f) for f in rclone_flags], str(local_goldens), remote_dir, *_exclude_args()],
        cache_dir=study_root,
        rclone_config=conf_path,
        rclone_bin=rc_bin,
        qos_probe_fn=qos_probe_fn,
        qos_poll_sec=qos_poll_sec,
        hysteresis_sec=hysteresis_sec,
        ignore_blackout=ignore_blackout,
        env=run_env,
        supervisor=supervisor,
    )
    if res.ok:
        uploaded_bytes = delta_bytes
    else:
        uploaded_bytes = _measure_post_failure_uploaded_bytes(
            pre_remote_map if remote_ok else None,
            remote_dir,
            rclone_bin=rc_bin,
            rclone_config=conf_path,
            env=run_env,
            rc_bytes_transferred=res.bytes_transferred,
        )
    if uploaded_bytes > 0:
        ledger.record_upload("GOLDENS_G1_G4", remote_dir, uploaded_bytes, tier=1, now_epoch=float(get_now()))
    return {
        "stage": "drive-sync-goldens",
        "local_dir": str(local_goldens),
        "remote_dir": remote_dir,
        "files_count": len(files),
        "bytes": total_bytes,
        "delta_bytes": delta_bytes,
        "uploaded_bytes": uploaded_bytes,
        "returncode": res.returncode,
        "stderr": res.stderr.strip()[-300:],
        "ok": res.ok,
    }


def pull_baseline_results_from_drive(
    engine_tag: str,
    *,
    dest_dir: Path | str | None = None,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    results_only: bool = False,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    qos_sleep_fn: Callable[[float], None] | None = None,
    qos_poll_sec: float = MEDIA_QOS_RPC_POLL_SEC,
    hysteresis_sec: float = MEDIA_QOS_HYSTERESIS_SEC,
    ignore_blackout: bool = False,
    dry_run: bool = False,
    env: Mapping[str, str] | None = None,
    supervisor: ProcessGroupSupervisor | None = None,
) -> dict[str, Any]:
    """Pull frozen baseline summaries (`runs/<engine_tag>/`) from Google Drive into local cache."""
    tag = _validate_engine_tag(engine_tag)
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    if not dry_run:
        _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env, materialize=not dry_run)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    target_dir = validate_media_backups_path(
        Path(dest_dir) if dest_dir is not None else (study_root / "runs" / tag),
        label="baseline_dest_dir",
    )
    prefix = remote_prefix.strip("/")
    remote_dir = f"{remote.rstrip(':')}:{prefix}/runs/{tag}" if prefix else f"{remote.rstrip(':')}:runs/{tag}"
    excludes = list(_SYNC_TEMP_EXCLUDES)
    if results_only:
        excludes.append("calls/**")

    if dry_run:
        return {
            "engine_tag": tag,
            "dest_dir": str(target_dir),
            "remote_dir": remote_dir,
            "dry_run": True,
            "ok": True,
        }

    wait_for_media_qos_clear(
        probe_fn=qos_probe_fn,
        sleep_fn=qos_sleep_fn,
        ignore_blackout=ignore_blackout,
    )

    sup = supervisor or ProcessGroupSupervisor()
    stage_dir = study_root / "tmp" / f"drive_run_pull_{tag}_{os.getpid()}_{secrets.token_hex(4)}"
    stage_dir.mkdir(parents=True, exist_ok=True)
    sup.register_temp_path(stage_dir)
    try:
        res = run_rclone_with_live_qos(
            ["copy", remote_dir, str(stage_dir), *_exclude_args(excludes)],
            cache_dir=study_root,
            rclone_config=conf_path,
            rclone_bin=rc_bin,
            qos_probe_fn=qos_probe_fn,
            qos_poll_sec=qos_poll_sec,
            hysteresis_sec=hysteresis_sec,
            ignore_blackout=ignore_blackout,
            env=run_env,
            supervisor=sup,
        )
        if not res.ok:
            return {
                "engine_tag": tag,
                "dest_dir": str(target_dir),
                "remote_dir": remote_dir,
                "returncode": res.returncode,
                "stderr": res.stderr.strip()[-300:],
                "ok": False,
            }
        staged_files = _collect_regular_files_non_temp(stage_dir)
        target_dir.mkdir(parents=True, exist_ok=True)
        restored_paths: list[str] = []
        for sf in staged_files:
            rel = sf.relative_to(stage_dir)
            dst = target_dir / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            os.replace(sf, dst)
            restored_paths.append(str(dst))
        return {
            "engine_tag": tag,
            "dest_dir": str(target_dir),
            "remote_dir": remote_dir,
            "files_restored": restored_paths,
            "files_count": len(restored_paths),
            "returncode": 0,
            "ok": True,
        }
    finally:
        sup.unregister_temp_path(stage_dir)
        shutil.rmtree(stage_dir, ignore_errors=True)


def _validate_safe_fuse_mount_point(mount_point: Path, study_root: Path) -> Path:
    """Enforce that FUSE mount_point never shadows TMPDIR, locks, ledgers, or DuckDB."""
    mp = validate_media_backups_path(mount_point, label="mount_point")
    forbidden_targets = (
        study_root,
        study_root / "tmp",
        study_root / "prestage",
        study_root / "xdg_runtime",
        study_root / "xdg_config",
        study_root / "runs",
        study_root / "study_compute.lock",
        study_root / "checkpoint_ledger.jsonl",
    )
    for target in forbidden_targets:
        t_res = target.resolve()
        if mp == t_res or mp in t_res.parents:
            raise ValueError(
                f"Refusing unsafe FUSE mount_point {mp}: would shadow TMPDIR/locks/ledgers/cache ({t_res})"
            )
    env_tmpdir = os.environ.get("TMPDIR")
    if env_tmpdir:
        try:
            tmp_res = Path(env_tmpdir).resolve()
            if mp == tmp_res or mp in tmp_res.parents:
                raise ValueError(f"Refusing unsafe FUSE mount_point {mp}: shadows TMPDIR ({tmp_res})")
        except OSError:
            pass
    return mp


def mount_drive_readonly(
    *,
    mount_point: Path | str | None = None,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    qos_probe_fn: Callable[[], MediaQoSSnapshot] | None = None,
    ignore_blackout: bool = False,
    foreground: bool = False,
    dry_run: bool = False,
    env: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """
    Mount `<remote>:<prefix>` strictly `--read-only` via `rclone mount` wrapped in
    `nice -n 19 ionice -c 3` with a 0700 Unix-domain RC socket and VFS cache in
    `$STUDY_CACHE_DIR/xdg_cache/rclone_vfs`. Never allows mounting over TMPDIR/locks/ledgers.
    """
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    if not dry_run:
        _enforce_rclone_conf_permissions(conf_path)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env, materialize=not dry_run)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)

    raw_mp = Path(mount_point) if mount_point is not None else (study_root / DEFAULT_MOUNT_DIR_NAME)
    mp = _validate_safe_fuse_mount_point(raw_mp, study_root)
    vfs_cache = validate_media_backups_path(study_root / "xdg_cache" / "rclone_vfs", label="rclone_vfs_cache")

    probe_fn = qos_probe_fn or (lambda: probe_media_qos_snapshot(ignore_blackout=ignore_blackout))
    snap = probe_fn()
    if ignore_blackout and snap.in_maintenance_blackout:
        snap = dataclasses.replace(snap, in_maintenance_blackout=False)
    budget = solve_study_network_qos(snap)

    sock_path = _resolve_mount_rc_socket_path(study_root, mp, run_env, materialize=not dry_run)
    prefix = remote_prefix.strip("/")
    remote_spec = f"{remote.rstrip(':')}:{prefix}" if prefix else f"{remote.rstrip(':')}:"

    base_cmd: list[str] = [
        rc_bin,
        "mount",
        remote_spec,
        str(mp),
        "--config",
        str(conf_path),
        "--read-only",
        "--vfs-cache-mode",
        "minimal",
        "--cache-dir",
        str(vfs_cache),
        "--dir-cache-time",
        "10m",
        "--rc",
        "--rc-no-auth",
        "--rc-addr",
        f"unix://{sock_path}",
        "--bwlimit",
        budget.rclone_bwlimit,
        "--tpslimit",
        str(budget.rclone_tpslimit),
    ]
    if not foreground:
        base_cmd.append("--daemon")

    wrapped_cmd = _conveyor._wrap_low_priority_cmd(base_cmd, env=run_env)
    if dry_run:
        return {
            "mount_point": str(mp),
            "remote_spec": remote_spec,
            "rc_socket_path": str(sock_path),
            "budget_tier": budget.tier,
            "cmd": wrapped_cmd,
            "dry_run": True,
            "ok": True,
        }

    mp.mkdir(parents=True, exist_ok=True)
    vfs_cache.mkdir(parents=True, exist_ok=True)
    try:
        if sock_path.exists() or sock_path.is_symlink():
            sock_path.unlink()
    except OSError:
        pass
    res = subprocess.run(
        wrapped_cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=run_env,
        check=False,
    )
    if res.returncode != 0:
        try:
            if sock_path.exists() or sock_path.is_symlink():
                sock_path.unlink()
        except OSError:
            pass
    return {
        "mount_point": str(mp),
        "remote_spec": remote_spec,
        "rc_socket_path": str(sock_path),
        "budget_tier": budget.tier,
        "cmd": wrapped_cmd,
        "returncode": res.returncode,
        "stderr": res.stderr.strip()[-300:],
        "ok": res.returncode == 0,
    }


def unmount_drive(
    *,
    mount_point: Path | str | None = None,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    rc_socket_path: Path | str | None = None,
    dry_run: bool = False,
) -> dict[str, Any]:
    """Unmount a read-only rclone FUSE mount cleanly and unlink its Unix-domain RC socket."""
    study_root, _ = resolve_cache_paths(cache_dir)
    raw_mp = Path(mount_point) if mount_point is not None else (study_root / DEFAULT_MOUNT_DIR_NAME)
    mp = validate_media_backups_path(raw_mp, label="mount_point")
    sock_path = (
        validate_media_backups_path(rc_socket_path, label="rc_socket_path")
        if rc_socket_path is not None
        else _resolve_mount_rc_socket_path(study_root, mp, materialize=False)
    )

    fusermount = shutil.which("fusermount3") or shutil.which("fusermount")
    cmd = [fusermount, "-u", str(mp)] if fusermount else ["umount", str(mp)]
    if dry_run:
        return {
            "mount_point": str(mp),
            "rc_socket_path": str(sock_path),
            "cmd": cmd,
            "dry_run": True,
            "ok": True,
        }

    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    unlinked = False
    if res.returncode == 0:
        try:
            if sock_path.exists() or sock_path.is_symlink():
                sock_path.unlink()
                unlinked = True
        except OSError:
            pass
    return {
        "mount_point": str(mp),
        "rc_socket_path": str(sock_path),
        "rc_socket_unlinked": unlinked,
        "cmd": cmd,
        "returncode": res.returncode,
        "stderr": res.stderr.strip()[-300:],
        "ok": res.returncode == 0,
    }


def _load_oauth_client_credentials(oauth_client_json: Path | str) -> tuple[str, str, str | None]:
    """Load (client_id, client_secret, project_id) from a Google OAuth client JSON file."""
    p = Path(oauth_client_json).expanduser()
    if not p.is_file():
        raise FileNotFoundError(f"OAuth client JSON not found: {p}")
    raw = json.loads(p.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ValueError(f"Invalid OAuth client JSON object: {p}")
    section = raw.get("installed") if isinstance(raw.get("installed"), dict) else raw.get("web")
    if not isinstance(section, dict):
        raise ValueError(f"OAuth client JSON missing 'installed' or 'web' section: {p}")
    client_id = str(section.get("client_id") or "").strip()
    client_secret = str(section.get("client_secret") or "").strip()
    if not client_id or not client_secret:
        raise ValueError(f"OAuth client JSON missing non-empty client_id/client_secret: {p}")
    project_id = str(section.get("project_id")).strip() if section.get("project_id") else None
    return client_id, client_secret, project_id


def _resolve_browser_binary(browser: str | None) -> str | None:
    """Resolve explicit browser binary or prefer Google Chrome over system default xdg-open."""
    if browser is not None:
        tok = str(browser).strip()
        if not tok or tok.lower() in ("none", "default"):
            return None
        cand = Path(tok)
        if cand.is_file() and os.access(cand, os.X_OK):
            return str(cand)
        found = shutil.which(tok)
        if not found:
            raise FileNotFoundError(f"Requested browser binary not found: {browser!r}")
        return found
    for default_name in ("google-chrome", "google-chrome-stable"):
        found = shutil.which(default_name)
        if found:
            return found
    return None


def _create_browser_xdg_shim(
    tmp_dir: Path,
    browser_bin: str,
    base_env: Mapping[str, str] | None = None,
) -> Path:
    """Create a temporary 0700 xdg-open shim forwarding desktop display env directly to browser_bin."""
    src_env = os.environ if base_env is None else base_env
    uid = os.getuid()
    try:
        real_home = pwd.getpwuid(uid).pw_dir
    except KeyError:
        real_home = src_env.get("HOME", "")
    runtime_dir = f"/run/user/{uid}"
    env_pairs: list[str] = []
    if real_home:
        env_pairs.append(f"HOME={shlex.quote(real_home)}")
    if Path(runtime_dir).is_dir():
        env_pairs.append(f"XDG_RUNTIME_DIR={shlex.quote(runtime_dir)}")
        dbus_sock = Path(runtime_dir) / "bus"
        dbus_addr = src_env.get("DBUS_SESSION_BUS_ADDRESS") or (
            f"unix:path={dbus_sock}" if dbus_sock.exists() else ""
        )
        if dbus_addr:
            env_pairs.append(f"DBUS_SESSION_BUS_ADDRESS={shlex.quote(dbus_addr)}")
    display = src_env.get("DISPLAY") or ":0"
    env_pairs.append(f"DISPLAY={shlex.quote(display)}")
    xauth = src_env.get("XAUTHORITY") or (
        f"{runtime_dir}/gdm/Xauthority" if Path(f"{runtime_dir}/gdm/Xauthority").is_file() else ""
    )
    if xauth:
        env_pairs.append(f"XAUTHORITY={shlex.quote(xauth)}")

    tmp_dir.mkdir(parents=True, exist_ok=True)
    shim_dir = tmp_dir / f"xdg_browser_{secrets.token_hex(6)}"
    shim_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(shim_dir, 0o700)
    shim_path = shim_dir / "xdg-open"
    shim_body = (
        "#!/usr/bin/env bash\n"
        f"exec env {' '.join(env_pairs)} {shlex.quote(browser_bin)} \"$@\" >/dev/null 2>&1 &\n"
    )
    fd = os.open(str(shim_path), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o700)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(shim_body)
    os.chmod(shim_path, 0o700)
    return shim_dir


def bootstrap_rclone_remote(
    *,
    remote: str = DEFAULT_RCLONE_REMOTE,
    folder_id: str = DEFAULT_DRIVE_FOLDER_ID,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    rclone_config: Path | str | None = None,
    rclone_bin: str | None = None,
    oauth_client_json: Path | str | None = None,
    browser: str | None = None,
    headless: bool = False,
    dry_run: bool = False,
    env: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """
    Bootstrap `$STUDY_CACHE_DIR/xdg_config/rclone/rclone.conf` (`chmod 0600`) with
    `scope=drive` and `root_folder_id=1EH_OmbI22Ldl-M5ZgKnI-gaGBFOyYUR1`.
    When `oauth_client_json` is supplied, writes `client_id` + `client_secret` directly
    into `0600` `rclone.conf` in-memory (zero secrets on argv/stdout) and reconnects
    via `rclone config reconnect --auto-confirm` to avoid rclone's shared-client rate cap.
    Never accepts or prints OAuth tokens or client_secret on argv/stdout.
    """
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_path = resolve_rclone_config_path(study_root, rclone_config)
    run_env = _build_rclone_env(study_root, conf_path, base_env=env, materialize=not dry_run)
    rc_bin = _resolve_rclone_bin(rclone_bin, run_env)
    browser_bin = None if headless else _resolve_browser_binary(browser)

    client_creds: tuple[str, str, str | None] | None = None
    if oauth_client_json is not None:
        client_creds = _load_oauth_client_credentials(oauth_client_json)

    remote_name = remote.rstrip(":")
    if client_creds is not None:
        if headless:
            cmd = [
                rc_bin,
                "config",
                "update",
                remote_name,
                "config_is_local=false",
                "--config",
                str(conf_path),
            ]
        else:
            cmd = [
                rc_bin,
                "config",
                "reconnect",
                f"{remote_name}:",
                "--config",
                str(conf_path),
                "--auto-confirm",
            ]
    else:
        cmd = [
            rc_bin,
            "config",
            "create",
            remote_name,
            "drive",
            "scope=drive",
            f"root_folder_id={folder_id}",
            "--config",
            str(conf_path),
        ]
        if headless:
            cmd.extend(["config_is_local=false"])

    if dry_run:
        return {
            "remote": remote_name,
            "folder_id": folder_id,
            "rclone_config": str(conf_path),
            "browser_bin": browser_bin,
            "oauth_client_project_id": client_creds[2] if client_creds is not None else None,
            "cmd": cmd,
            "dry_run": True,
            "ok": True,
        }

    conf_path.parent.mkdir(parents=True, exist_ok=True)
    os.chmod(conf_path.parent, 0o700)
    if client_creds is not None:
        cid, csec, _proj = client_creds
        cp = configparser.ConfigParser(interpolation=None)
        if conf_path.is_file():
            cp.read(conf_path, encoding="utf-8")
        cp[remote_name] = {
            "type": "drive",
            "scope": "drive",
            "root_folder_id": str(folder_id),
            "client_id": cid,
            "client_secret": csec,
        }
        fd = os.open(str(conf_path), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            cp.write(fh)
        os.chmod(conf_path, 0o600)

    shim_dir: Path | None = None
    try:
        if browser_bin is not None:
            shim_dir = _create_browser_xdg_shim(study_root / "tmp", browser_bin, base_env=env)
            run_env["PATH"] = f"{shim_dir}{os.pathsep}{run_env.get('PATH', '')}"
        res = subprocess.run(cmd, env=run_env, check=False)
    finally:
        if shim_dir is not None:
            shutil.rmtree(shim_dir, ignore_errors=True)
    _enforce_rclone_conf_permissions(conf_path)
    return {
        "remote": remote_name,
        "folder_id": folder_id,
        "rclone_config": str(conf_path),
        "browser_bin": browser_bin,
        "oauth_client_project_id": client_creds[2] if client_creds is not None else None,
        "remote_configured": is_rclone_remote_configured(remote_name, cache_dir=study_root, rclone_config=conf_path),
        "returncode": res.returncode,
        "ok": res.returncode == 0,
    }


def _manifest_prep_counts(manifest_path: Path | str) -> dict[str, int]:
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    items = manifest.get("items") or []
    counts = {0: 0, 1: 0, 2: 0}
    for it in items:
        counts[classify_item_prep_tier(it)] += 1
    return {
        "total": len(items),
        "tier0": counts[0],
        "tier1": counts[1],
        "tier2": counts[2],
        "requires_any_prep": counts[1] + counts[2],
    }


def _add_common_args(
    p: argparse.ArgumentParser,
    *,
    include_remote: bool = True,
    include_remote_prefix: bool = True,
    include_ignore_blackout: bool = True,
    include_dry_run: bool = True,
) -> None:
    p.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR), help="Study cache directory under /mnt/media_backups/")
    if include_remote:
        p.add_argument("--remote", default=DEFAULT_RCLONE_REMOTE, help="rclone remote name")
        if include_remote_prefix:
            p.add_argument("--remote-prefix", default=DEFAULT_REMOTE_PREFIX, help="Remote path prefix inside Drive folder")
        p.add_argument("--rclone-config", default=None, help="Explicit rclone.conf path under /mnt/media_backups/")
        p.add_argument("--rclone-bin", default=None, help="Explicit rclone binary path")
    if include_ignore_blackout:
        p.add_argument("--ignore-blackout", action="store_true", help="Ignore 03:35-05:20 local maintenance blackout")
    if include_dry_run:
        p.add_argument("--dry-run", action="store_true", help="Plan actions without mutating local/remote state or mounting")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="QoS-governed rclone Google Drive archive engine (requires_any_prep) for clinical-v2-study"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_status = sub.add_parser("status", help="Print archive configuration, manifest prep counts, QoS, and upload quota")
    _add_common_args(p_status, include_dry_run=False)
    p_status.add_argument("--manifest", default=str(DEFAULT_MANIFEST), help="Path to plane0_pods_manifest.json")
    p_status.add_argument("--probe-quota", action="store_true", help="Also run live rclone about --json")

    p_boot = sub.add_parser("bootstrap-remote", help="Create 0600 rclone.conf entry for Google Drive archive folder")
    _add_common_args(p_boot, include_remote_prefix=False, include_ignore_blackout=False)
    p_boot.add_argument("--folder-id", default=DEFAULT_DRIVE_FOLDER_ID, help="Google Drive root_folder_id")
    p_boot.add_argument(
        "--oauth-client-json",
        default=None,
        help="Optional GCP Desktop OAuth client_secret_*.json (written to 0600 rclone.conf with zero argv leak)",
    )
    p_boot.add_argument(
        "--browser",
        default=None,
        help="Browser binary for OAuth popup (defaults to google-chrome when installed; 'none' for system default)",
    )
    p_boot.add_argument("--headless", action="store_true", help="Set config_is_local=false for headless OAuth")

    p_push_pod = sub.add_parser("push-pod", help="Archive requires_any_prep items (+ sidecars) for a pod to Drive")
    _add_common_args(p_push_pod)
    p_push_pod.add_argument("--pod", default=None, help="Pod ID (e.g. P0, P1, P4a); omit for all manifest items")
    p_push_pod.add_argument("--manifest", default=str(DEFAULT_MANIFEST), help="Path to plane0_pods_manifest.json")
    p_push_pod.add_argument("--no-verify", action="store_true", help="Skip post-upload remote size verification")

    p_pull_pod = sub.add_parser("pull-pod", help="Restore requires_any_prep items (+ sidecars) for a pod from Drive")
    _add_common_args(p_pull_pod)
    p_pull_pod.add_argument("--pod", default=None, help="Pod ID (e.g. P0, P1, P4a); omit for all manifest items")
    p_pull_pod.add_argument("--manifest", default=str(DEFAULT_MANIFEST), help="Path to plane0_pods_manifest.json")
    p_pull_pod.add_argument("--overwrite", action="store_true", help="Re-download even if already locally verified")

    p_push_rs = sub.add_parser("push-refseq", help="Push $STUDY_CACHE_DIR/ncbi/public/refseq/ to Drive")
    _add_common_args(p_push_rs)

    p_pull_rs = sub.add_parser("pull-refseq", help="Pull $STUDY_CACHE_DIR/ncbi/public/refseq/ from Drive")
    _add_common_args(p_pull_rs)

    p_push_run = sub.add_parser("push-run", help="Push versioned run artifacts ($STUDY_CACHE_DIR/runs/<engine_tag>/)")
    _add_common_args(p_push_run)
    p_push_run.add_argument("--engine-tag", required=True, help="Versioned run tag (e.g. v1.0.0-baseline)")
    p_push_run.add_argument("--source-dir", default=None, help="Optional override source directory")
    p_push_run.add_argument("--results-only", action="store_true", help="Exclude raw calls/ directory")

    p_pull_run = sub.add_parser(
        "pull-run",
        help="Pull versioned run artifacts from Drive (pass --results-only to exclude calls/)",
    )
    _add_common_args(p_pull_run)
    p_pull_run.add_argument("--engine-tag", required=True, help="Versioned run tag (e.g. v1.0.0-baseline)")
    p_pull_run.add_argument("--dest-dir", default=None, help="Optional override destination directory")
    p_pull_run.add_argument("--results-only", action="store_true", help="Exclude raw calls/ directory")

    p_mount = sub.add_parser(
        "mount",
        help="Mount Drive archive strictly read-only with initial QoS limits and Unix-domain RC socket",
    )
    _add_common_args(p_mount)
    p_mount.add_argument("--mount-point", default=None, help="Read-only mount point under /mnt/media_backups/")
    p_mount.add_argument("--foreground", action="store_true", help="Run rclone mount in foreground")

    p_umount = sub.add_parser("unmount", help="Unmount read-only Drive FUSE mount and unlink its RC socket")
    _add_common_args(p_umount, include_remote=False, include_ignore_blackout=False)
    p_umount.add_argument("--mount-point", default=None, help="Read-only mount point under /mnt/media_backups/")
    p_umount.add_argument("--rc-socket", default=None, help="Optional explicit mount RC socket path to unlink")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    cmd = args.command

    if cmd == "status":
        study_root, _ = resolve_cache_paths(args.cache_dir)
        conf_path = resolve_rclone_config_path(study_root, args.rclone_config)
        configured = is_rclone_remote_configured(args.remote, cache_dir=study_root, rclone_config=conf_path)
        snap = probe_media_qos_snapshot(ignore_blackout=bool(args.ignore_blackout))
        budget = solve_study_network_qos(snap)
        ledger = RollingUploadLedger(study_root / DEFAULT_UPLOAD_LEDGER_NAME)
        payload: dict[str, Any] = {
            "remote": args.remote.rstrip(":"),
            "folder_id": DEFAULT_DRIVE_FOLDER_ID,
            "remote_prefix": args.remote_prefix,
            "rclone_bin": _resolve_rclone_bin(args.rclone_bin),
            "rclone_config": str(conf_path),
            "rclone_config_exists": conf_path.is_file(),
            "remote_configured": configured,
            "manifest_prep_counts": _manifest_prep_counts(args.manifest),
            "qos_snapshot": dataclasses.asdict(snap),
            "qos_budget": dataclasses.asdict(budget),
            "upload_quota": dataclasses.asdict(ledger.state()),
            "ok": True,
        }
        if args.probe_quota and configured:
            payload["drive_quota"] = dataclasses.asdict(
                probe_drive_quota(
                    remote=args.remote,
                    cache_dir=study_root,
                    rclone_config=conf_path,
                    rclone_bin=args.rclone_bin,
                )
            )
        print(json.dumps(payload, indent=2, sort_keys=True))
        return 0

    if cmd == "bootstrap-remote":
        rep = bootstrap_rclone_remote(
            remote=args.remote,
            folder_id=args.folder_id,
            cache_dir=args.cache_dir,
            rclone_config=args.rclone_config,
            rclone_bin=args.rclone_bin,
            oauth_client_json=args.oauth_client_json,
            browser=args.browser,
            headless=bool(args.headless),
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(rep, indent=2, sort_keys=True))
        return 0 if rep.get("ok") else 1

    if cmd == "push-pod":
        rep = archive_pod_items_to_drive(
            pod_id=args.pod,
            cache_dir=args.cache_dir,
            manifest_path=args.manifest,
            remote=args.remote,
            remote_prefix=args.remote_prefix,
            rclone_config=args.rclone_config,
            rclone_bin=args.rclone_bin,
            verify_remote=not bool(args.no_verify),
            ignore_blackout=bool(args.ignore_blackout),
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(rep, indent=2, sort_keys=True))
        if (
            rep.get("deferred_daily_cap")
            or rep.get("deferred_tier2_quota")
            or rep.get("quota_cooldown_triggered")
        ):
            return 2
        return 0 if rep.get("ok") else 1

    if cmd == "pull-pod":
        rep = restore_pod_items_from_drive(
            pod_id=args.pod,
            cache_dir=args.cache_dir,
            manifest_path=args.manifest,
            remote=args.remote,
            remote_prefix=args.remote_prefix,
            rclone_config=args.rclone_config,
            rclone_bin=args.rclone_bin,
            overwrite=bool(args.overwrite),
            ignore_blackout=bool(args.ignore_blackout),
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(rep, indent=2, sort_keys=True))
        return 0 if rep.get("ok") else 1

    if cmd in ("push-refseq", "pull-refseq"):
        rep = sync_csra_refseq_cache_with_drive(
            direction="push" if cmd == "push-refseq" else "pull",
            cache_dir=args.cache_dir,
            remote=args.remote,
            remote_prefix=args.remote_prefix,
            rclone_config=args.rclone_config,
            rclone_bin=args.rclone_bin,
            ignore_blackout=bool(args.ignore_blackout),
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(rep, indent=2, sort_keys=True))
        return 0 if rep.get("ok") else 1

    if cmd == "push-run":
        rep = sync_run_artifacts_to_drive(
            engine_tag=args.engine_tag,
            cache_dir=args.cache_dir,
            source_dir=args.source_dir,
            remote=args.remote,
            remote_prefix=args.remote_prefix,
            rclone_config=args.rclone_config,
            rclone_bin=args.rclone_bin,
            results_only=bool(args.results_only),
            ignore_blackout=bool(args.ignore_blackout),
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(rep, indent=2, sort_keys=True))
        return 0 if rep.get("ok") else 1

    if cmd == "pull-run":
        rep = pull_baseline_results_from_drive(
            engine_tag=args.engine_tag,
            dest_dir=args.dest_dir,
            cache_dir=args.cache_dir,
            remote=args.remote,
            remote_prefix=args.remote_prefix,
            rclone_config=args.rclone_config,
            rclone_bin=args.rclone_bin,
            results_only=bool(args.results_only),
            ignore_blackout=bool(args.ignore_blackout),
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(rep, indent=2, sort_keys=True))
        return 0 if rep.get("ok") else 1

    if cmd == "mount":
        rep = mount_drive_readonly(
            mount_point=args.mount_point,
            cache_dir=args.cache_dir,
            remote=args.remote,
            remote_prefix=args.remote_prefix,
            rclone_config=args.rclone_config,
            rclone_bin=args.rclone_bin,
            ignore_blackout=bool(args.ignore_blackout),
            foreground=bool(args.foreground),
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(rep, indent=2, sort_keys=True))
        return 0 if rep.get("ok") else 1

    if cmd == "unmount":
        rep = unmount_drive(
            mount_point=args.mount_point,
            cache_dir=args.cache_dir,
            rc_socket_path=args.rc_socket,
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(rep, indent=2, sort_keys=True))
        return 0 if rep.get("ok") else 1

    parser.error(f"Unknown command: {cmd}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
