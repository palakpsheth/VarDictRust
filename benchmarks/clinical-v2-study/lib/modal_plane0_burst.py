#!/usr/bin/env python3
"""
Cost-governed Modal 1.7.1 Plane-0 cloud burst orchestrator for the VarDictRust
clinical-v2-study.

Design invariants:
- Zero top-level `import modal`: offline planning, cost accounting, candidate
  scheduling, secret hygiene, and rclone verification run under
  `$STUDY_CACHE_DIR/venv/bin/pytest` without `modal` installed; live bursts run
  under `$STUDY_CACHE_DIR/modal-venv/bin/python` (`modal 1.7.1`).
- 100% direct reuse of `scripts/plane0_conveyor.py:_execute_item` and
  `lib/drive_archive.py` by mounting the read-only reference Volume directly at
  `/mnt/media_backups/modal_refs` and rooting container ephemeral-SSD scratch at
  `/mnt/media_backups/modal_cache_<task_id>`.
- Hard-capped elastic `(request, limit)` CPU & RAM tuples (`nonpreemptible=False`,
  `region=None`, `ephemeral_disk=None` [512 GiB default], `retries=0`), cgroup
  metering, and conservative wall-clock spend tracking strictly capped `<= $28.50`.
- Zero persistent Modal Secrets (ephemeral `modal.Secret.from_dict` popped from
  `os.environ` on line 1 before `StudySandboxEnv`, materialized `0600`, zeroed +
  unlinked in `finally:`) and mandatory `0.0 GiB` Volume deletion on teardown.
"""

from __future__ import annotations

import argparse
import base64
import contextlib
import dataclasses
import datetime
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
import uuid
from typing import Any, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    DEFAULT_CACHE_DIR,
    DEFAULT_MANIFEST,
    MediaQoSSnapshot,
    ProcessGroupSupervisor,
    SingleInstanceLock,
    StudySandboxEnv,
    _execute_item,
    _has_complete_bwa_index,
    resolve_cache_paths,
    solve_recipe_thread_plan,
    validate_media_backups_path,
)
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    DEFAULT_UPLOAD_LEDGER_NAME,
    MAX_DAILY_UPLOAD_BYTES,
    RollingUploadLedger,
    _list_remote_files_recursive,
    _remote_prestage_root,
    classify_item_prep_tier,
    resolve_rclone_config_path,
    restore_pod_items_from_drive,
    sync_csra_refseq_cache_with_drive,
)

# Modal Starter exact rates (physical core = 2 vCPUs)
MODAL_CORE_SEC_USD: float = 0.0000131
MODAL_CORE_HR_USD: float = MODAL_CORE_SEC_USD * 3600.0  # $0.04716 / physical-core-hr
MODAL_MEM_GIB_SEC_USD: float = 0.00000222
MODAL_MEM_GIB_HR_USD: float = MODAL_MEM_GIB_SEC_USD * 3600.0  # $0.007992 / GiB-hr
MODAL_EGRESS_GIB_USD: float = 0.04  # Empirically observed ~$0.04/GiB egress billed to Starter credits

# Hard budget, egress & upload guardrails ($1.50 below $30.00 Starter credit)
MAX_MODAL_BUDGET_USD: float = 28.50
SPAWN_CUTOFF_BUDGET_USD: float = 26.50
MAX_MODAL_EGRESS_BYTES: int = 850 * (1024**3)
LOCAL_DRIVE_SYNC_RESERVE_BYTES: int = 50 * (1024**3)
DEFAULT_SPEND_LEDGER_REL: str = "logs/modal_spend_ledger.jsonl"

MODAL_APP_NAME: str = "vardictrust-plane0-burst"
MODAL_VOL_NAME: str = "vardictrust-plane0-refs"
MODAL_REFS_MOUNT: str = "/mnt/media_backups/modal_refs"
MODAL_REMOTE_STUDY_DIR: str = "/opt/vardictrust/benchmarks/clinical-v2-study"
RCLONE_SECRET_ENV_KEY: str = "VARDICTRUST_RCLONE_CONF_B64"

FGUMI_RECIPES: frozenset[str] = frozenset(
    {
        "SRA_FGUMI_DUPLEX_CRAM",
        "SRA_FGUMI_SIMPLEX_CRAM",
        "SRA_TECH_FGUMI_SIMPLEX_CRAM",
    }
)

MODAL_CPU_ELIGIBLE_RECIPES: frozenset[str] = frozenset(
    {
        "SRA_FGUMI_DUPLEX_CRAM",
        "SRA_FGUMI_SIMPLEX_CRAM",
        "SRA_TECH_FGUMI_SIMPLEX_CRAM",
        "SRA_SAMDUMP_RX_CRAM",
        "SRA_STREAM_BWA_CRAM",
        "SRA_STREAM_MINIMAP2_SR_CRAM",
        "SRA_MINIMAP2_SPLICE_CRAM",
        "SRA_HISAT2_CRAM",
        "BAM_REHEADER_COLLATE_BWA_CRAM",
    }
)

# Pinned real-data reference provenance from harness/assets.tsv:2-4 and local .fai/.dict digests
REF_PROVENANCE: dict[str, dict[str, Any]] = {
    "GRCh38.d1.vd1": {
        "subdir": "GRCh38.d1.vd1",
        "fasta_filename": "GRCh38.d1.vd1.fa",
        "fasta_archive_url": (
            "https://ftp-trace.ncbi.nlm.nih.gov/seqc/ftp/Somatic_Mutation_WG/"
            "technical/reference_genome/GRCh38/GRCh38.d1.vd1.fa"
        ),
        "fasta_archive_sha256": "fbde121e898f00cc064eaafe5acc58940d7fe069ad14d34acd40c5d675e6b69b",
        "fasta_uncompressed_bytes": 3_152_288_848,
        "fai_rows": 2779,
        "fai_sha256": "fae1bdc573139e2ff8eaef2f8dcec2603bcf9d93d2668f5966a430fe7df721b4",
        "sq_digest_sha256": "69408a99b712a7bcf4df203bef314ba4072058a1a5ddfbedacb087a57da15612",
        "bwa_archive_url": (
            "https://ftp-trace.ncbi.nlm.nih.gov/seqc/ftp/Somatic_Mutation_WG/"
            "technical/reference_genome/GRCh38/GRCh38.d1.vd1_BWA.tar.gz"
        ),
        "bwa_archive_sha256": "a354f980bc141e6ed8cb1b51aba48b989a41b8fb280b09e3f20fd66df97825c6",
    },
    "GRCh38_GIABv3": {
        "subdir": "GRCh38_GIABv3",
        "fasta_filename": "GRCh38_GIABv3.fasta",
        "fasta_gz_urls": (
            "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/"
            "GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz",
            "https://ftp.ncbi.nlm.nih.gov/giab/ftp/release/references/GRCh38/"
            "GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz",
            "https://giab.s3.amazonaws.com/release/references/GRCh38/"
            "GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz",
        ),
        "fasta_gz_sha256": "b37cb9a9c0f8716fdb13e2c5c60f08cb8be40de39c3088176f1f62d9e8eeeed8",
        "fasta_uncompressed_bytes": 3_145_187_795,
        "fasta_uncompressed_sha256": "0713026dfdd61fb1cd68be4b9689a9e5c55c8708a3843248b0b574506fd0f0e9",
        "fai_rows": 218,
        "fai_sha256": "41a18c49dd97005d216e9313ba4bd3c646e1110f728e7988183aa44e3f000ad9",
    },
}

DEFAULT_USD_PER_GIB_BY_PROFILE: dict[str, float] = {
    "umi_heavy": 1.15,
    "bwa_standard": 0.25,
    "wgs_heavy": 0.11,
}

CANARY_ITEM_IDS: tuple[str, str] = (
    "P1_C06D1_QGN1_SampleC_SRR13224712",
    "P1_C13D4_TSO500_SRR19345719",
)

DISJOINT_LOCAL_P1_NETWORK_IDS: tuple[str, ...] = (
    "P1_C17D1_HG002_GM26105_mRNA",
    "P1_C14D1_FFX_IL_N2h",
    "P1_C14D1_FFX_IL_N6h",
)

BWA_SIDECAR_EXTS: tuple[str, ...] = (".amb", ".ann", ".bwt", ".pac", ".sa")


@dataclasses.dataclass(frozen=True)
class ModalProfileSpec:
    name: str
    cpu_request: float
    cpu_limit: float
    mem_request_mib: int
    mem_limit_mib: int
    scaledown_window: int
    max_containers: int
    timeout_sec: int
    threads: int
    mem_gib: int


MODAL_PROFILES: dict[str, ModalProfileSpec] = {
    "umi_heavy": ModalProfileSpec(
        name="umi_heavy",
        cpu_request=2.0,
        cpu_limit=16.0,
        mem_request_mib=6144,
        mem_limit_mib=24576,
        scaledown_window=2,
        max_containers=8,
        timeout_sec=14400,
        threads=16,
        mem_gib=22,
    ),
    "bwa_standard": ModalProfileSpec(
        name="bwa_standard",
        cpu_request=2.0,
        cpu_limit=12.0,
        mem_request_mib=4096,
        mem_limit_mib=16384,
        scaledown_window=15,
        max_containers=8,
        timeout_sec=14400,
        threads=12,
        mem_gib=15,
    ),
    "wgs_heavy": ModalProfileSpec(
        name="wgs_heavy",
        cpu_request=2.0,
        cpu_limit=16.0,
        mem_request_mib=8192,
        mem_limit_mib=24576,
        scaledown_window=2,
        max_containers=2,
        timeout_sec=18000,
        threads=16,
        mem_gib=22,
    ),
    "setup_refs": ModalProfileSpec(
        name="setup_refs",
        cpu_request=1.0,
        cpu_limit=2.0,
        mem_request_mib=4096,
        mem_limit_mib=8192,
        scaledown_window=2,
        max_containers=2,
        timeout_sec=5400,
        threads=2,
        mem_gib=8,
    ),
    "micro_smoke": ModalProfileSpec(
        name="micro_smoke",
        cpu_request=1.0,
        cpu_limit=2.0,
        mem_request_mib=2048,
        mem_limit_mib=4096,
        scaledown_window=2,
        max_containers=1,
        timeout_sec=300,
        threads=2,
        mem_gib=4,
    ),
}


@dataclasses.dataclass(frozen=True)
class BurstWavePlan:
    wave1_umi_items: list[dict[str, Any]]
    wave2_p1_std_items: list[dict[str, Any]]
    wave3_p2_batches: list[list[dict[str, Any]]]
    wave4_p6_wgs_items: list[dict[str, Any]]
    deferred_items: list[dict[str, Any]]
    spent_usd: float
    projected_added_usd: float
    projected_total_usd: float
    projected_egress_bytes: int


def _import_modal() -> Any:
    """Lazy-import modal so host pytest runs without modal installed."""
    import modal  # type: ignore[import-not-found]

    return modal


def profile_for_item(item: Mapping[str, Any]) -> str:
    recipe = str(item.get("transform_recipe") or "")
    if recipe in FGUMI_RECIPES:
        return "umi_heavy"
    pod_id = str(item.get("pod_id") or "")
    est_dest = int(item.get("est_dest_bytes") or 0)
    if pod_id in ("P6a", "P6b") and est_dest >= 15 * (1024**3):
        return "wgs_heavy"
    return "bwa_standard"


def compute_profile_ceiling_hourly_usd(profile: ModalProfileSpec) -> float:
    return (profile.cpu_limit * MODAL_CORE_HR_USD) + ((profile.mem_limit_mib / 1024.0) * MODAL_MEM_GIB_HR_USD)


def compute_metered_run_cost_usd(
    elapsed_sec: float,
    profile: ModalProfileSpec,
    *,
    cpu_usage_usec: int | None = None,
    memory_peak_bytes: int | None = None,
    bytes_uploaded: int = 0,
) -> tuple[float, float]:
    """Return (metered_usd, hard_cap_ceiling_usd) under Modal's max(request, actual) elastic + egress model."""
    sec = max(0.0, float(elapsed_sec))
    limit_mem_gib = profile.mem_limit_mib / 1024.0
    req_mem_gib = profile.mem_request_mib / 1024.0
    egress_usd = (max(0, int(bytes_uploaded)) / float(1024**3)) * MODAL_EGRESS_GIB_USD
    hard_cap_ceiling = sec * (profile.cpu_limit * MODAL_CORE_SEC_USD + limit_mem_gib * MODAL_MEM_GIB_SEC_USD) + egress_usd

    if cpu_usage_usec is not None and cpu_usage_usec >= 0:
        actual_core_sec = min(profile.cpu_limit * sec, float(cpu_usage_usec) / 1_000_000.0)
        billed_core_sec = max(profile.cpu_request * sec, actual_core_sec)
    else:
        billed_core_sec = profile.cpu_limit * sec

    if memory_peak_bytes is not None and memory_peak_bytes >= 0:
        peak_gib = min(limit_mem_gib, float(memory_peak_bytes) / float(1024**3))
        billed_gib = max(req_mem_gib, peak_gib)
    elif cpu_usage_usec is not None and cpu_usage_usec >= 0:
        # Under Modal gVisor (no cgroup memory.peak), empirically actual RAM is ~0.30x of limit; use 0.65x safely
        billed_gib = max(req_mem_gib, 0.65 * limit_mem_gib)
    else:
        billed_gib = limit_mem_gib

    metered = (billed_core_sec * MODAL_CORE_SEC_USD) + (billed_gib * sec * MODAL_MEM_GIB_SEC_USD) + egress_usd
    return round(metered, 6), round(hard_cap_ceiling, 6)


def read_process_tree_cpu_usec() -> int:
    """Return cumulative user+system CPU microseconds for self + reaped child processes (works inside gVisor)."""
    ru_self = resource.getrusage(resource.RUSAGE_SELF)
    ru_child = resource.getrusage(resource.RUSAGE_CHILDREN)
    total_sec = float(ru_self.ru_utime + ru_self.ru_stime + ru_child.ru_utime + ru_child.ru_stime)
    return max(0, int(round(total_sec * 1_000_000.0)))


def read_cgroup_usage(cgroup_root: Path = Path("/sys/fs/cgroup")) -> tuple[int | None, int | None]:
    """Read cgroup v2 cpu.stat usage_usec and memory.peak (falling back to memory.current)."""
    cpu_usec: int | None = None
    mem_bytes: int | None = None
    cpu_stat = cgroup_root / "cpu.stat"
    if cpu_stat.is_file():
        try:
            for ln in cpu_stat.read_text(encoding="utf-8", errors="replace").splitlines():
                parts = ln.strip().split()
                if len(parts) == 2 and parts[0] == "usage_usec":
                    cpu_usec = int(parts[1])
                    break
        except (OSError, ValueError):
            cpu_usec = None
    for fname in ("memory.peak", "memory.current"):
        mp = cgroup_root / fname
        if mp.is_file():
            try:
                raw = mp.read_text(encoding="utf-8", errors="replace").strip()
                if raw.isdigit():
                    mem_bytes = int(raw)
                    break
            except (OSError, ValueError):
                continue
    return cpu_usec, mem_bytes


def cloud_unthrottled_qos_probe() -> MediaQoSSnapshot:
    """Return an unthrottled cloud-container QoS snapshot (paired with VARDICTRUST_CLOUD_BURST=1)."""
    return MediaQoSSnapshot(
        state_fresh=True,
        state_age_sec=0.0,
        minimal_mode_active=True,
        is_video_streaming=False,
        audio_only_abs_excluded=False,
        remote_video_count=0,
        local_video_count=0,
        livetv_count=0,
        high_bitrate_4k_count=0,
        video_transcode_count=0,
        teamviewer_active=False,
        load_1min=0.0,
        load_shed_applied=False,
        domain_backup_saturated=False,
        domain_backup_util_pct=0.0,
        domain_backup_total_mb_s=0.0,
        backup_or_maintenance_lock_active=False,
        in_maintenance_blackout=False,
    )


def rewrite_references_for_modal_volume(
    manifest_refs: Mapping[str, Any],
    refs_mount: Path | str = MODAL_REFS_MOUNT,
) -> dict[str, Any]:
    """Rewrite manifest references dict so fasta_path, bwa_prefix, and hisat2_prefix point into modal_refs."""
    root = Path(refs_mount)
    hisat2_prefix = str(root / "hisat2" / "grch38_snp_tran" / "genome_snp_tran")
    rewritten: dict[str, Any] = {}
    for ref_id, entry in manifest_refs.items():
        if not isinstance(entry, Mapping):
            continue
        cloned = dict(entry)
        if ref_id in REF_PROVENANCE:
            prov = REF_PROVENANCE[ref_id]
            fa_path = str(root / prov["subdir"] / prov["fasta_filename"])
            cloned["fasta_path"] = fa_path
            cloned["bwa_prefix"] = fa_path
            if cloned.get("hisat2_prefix"):
                cloned["hisat2_prefix"] = hisat2_prefix
        rewritten[str(ref_id)] = cloned
    return rewritten


def redact_secret_text(text: str, secret_values: Sequence[str] = ()) -> str:
    """Strip OAuth tokens, client secrets, and explicit secret substrings before logging."""
    out = str(text)
    for secret in secret_values:
        if secret and len(secret) >= 4:
            out = out.replace(secret, "<REDACTED>")
    out = re.sub(r'("(?:access_token|refresh_token|client_secret)"\s*:\s*")[^"]+(")', r"\1<REDACTED>\2", out)
    out = re.sub(r"((?:client_secret|access_token|refresh_token)\s*=\s*)[^\s,;\"']+", r"\1<REDACTED>", out)
    return out


def _extract_secret_tokens_from_conf(conf_text: str) -> list[str]:
    tokens: list[str] = []
    for pat in (
        r'client_secret\s*=\s*([^\s]+)',
        r'"access_token"\s*:\s*"([^"]+)"',
        r'"refresh_token"\s*:\s*"([^"]+)"',
    ):
        for m in re.finditer(pat, conf_text):
            val = m.group(1).strip()
            if len(val) >= 4:
                tokens.append(val)
    return tokens


def prepare_container_rclone_config(task_cache_dir: Path | str, raw_b64: str) -> Path:
    """Decode base64 rclone.conf into 0600 writable file inside task_cache_dir/xdg_config/rclone."""
    root = validate_media_backups_path(task_cache_dir, label="modal_task_cache_dir")
    conf_dir = root / "xdg_config" / "rclone"
    conf_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(conf_dir, 0o700)
    conf_path = conf_dir / "rclone.conf"
    decoded = base64.b64decode(raw_b64.encode("ascii"), validate=True)
    fd = os.open(str(conf_path), os.O_CREAT | os.O_TRUNC | os.O_WRONLY, 0o600)
    try:
        os.write(fd, decoded)
        os.fsync(fd)
    finally:
        os.close(fd)
    os.chmod(conf_path, 0o600)
    return conf_path


def secure_zero_and_unlink(path: Path) -> None:
    """Zero-overwrite and unlink a sensitive file (best-effort in finally)."""
    try:
        if path.is_file() and not path.is_symlink():
            sz = path.stat().st_size
            if sz > 0:
                with open(path, "r+b") as fh:
                    fh.seek(0)
                    fh.write(b"\x00" * sz)
                    fh.flush()
                    os.fsync(fh.fileno())
            path.unlink()
    except OSError:
        try:
            path.unlink(missing_ok=True)
        except OSError:
            pass


def _sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def _md5_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def _sq_digest_from_dict_text(dict_text: str) -> str:
    rows: list[str] = []
    for ln in dict_text.splitlines():
        if not ln.startswith("@SQ\t"):
            continue
        kv = dict(tok.split(":", 1) for tok in ln.split("\t")[1:] if ":" in tok)
        rows.append(f"{kv['SN']}\t{kv['LN']}\t{kv['M5'].lower()}\n")
    return hashlib.sha256("".join(rows).encode("utf-8")).hexdigest()


def upload_cram_bundle_to_drive_verified(
    *,
    local_cram: Path,
    dest_rel: str,
    rclone_bin: str,
    rclone_config: Path,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    env: Mapping[str, str] | None = None,
    secret_values: Sequence[str] = (),
) -> dict[str, Any]:
    """
    Upload .crai BEFORE .cram via rclone copyto with Drive API pacing, deduplicate any
    retry twin, and verify single-object uniqueness + MD5 via rclone lsjson --hash.
    """
    local_crai = Path(f"{local_cram}.crai")
    if not local_cram.is_file() or local_cram.stat().st_size <= 0:
        raise FileNotFoundError(f"Missing or empty local CRAM: {local_cram}")
    if not local_crai.is_file() or local_crai.stat().st_size <= 0:
        raise FileNotFoundError(f"Missing or empty local CRAI: {local_crai}")

    clean_rel = dest_rel.lstrip("/")
    prefix = remote_prefix.strip("/")
    remote_base = f"{remote.rstrip(':')}:{prefix}/prestage" if prefix else f"{remote.rstrip(':')}:prestage"
    remote_cram = f"{remote_base}/{clean_rel}"
    remote_crai = f"{remote_cram}.crai"
    remote_parent = remote_cram.rsplit("/", 1)[0]

    run_env = dict(os.environ if env is None else env)
    run_env.pop(RCLONE_SECRET_ENV_KEY, None)
    run_env["RCLONE_CONFIG"] = str(rclone_config)

    common_flags = [
        "--config",
        str(rclone_config),
        "--tpslimit",
        "4",
        "--tpslimit-burst",
        "4",
        "--drive-chunk-size",
        "64M",
        "--drive-upload-cutoff",
        "64M",
        "--retries",
        "5",
        "--low-level-retries",
        "10",
        "--drive-use-trash=false",
        "--stats",
        "0",
        "--log-level",
        "ERROR",
    ]

    md5s: dict[str, str] = {}
    total_bytes = 0
    # Upload .crai strictly BEFORE .cram
    for label, src_p, dst_r in (("crai", local_crai, remote_crai), ("cram", local_cram, remote_cram)):
        expected_sz = int(src_p.stat().st_size)
        expected_md5 = _md5_file(src_p)
        cmd = [rclone_bin, "copyto", *common_flags, str(src_p), dst_r]
        res = subprocess.run(cmd, env=run_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
        if res.returncode != 0:
            err = redact_secret_text(res.stderr.strip()[-400:], secret_values)
            raise RuntimeError(f"rclone copyto {label} failed (rc={res.returncode}): {err}")

        # Verify single-ID uniqueness & MD5 via lsjson --hash
        ls_cmd = [rclone_bin, "lsjson", "--config", str(rclone_config), "--hash", "--files-only", dst_r]
        ls_res = subprocess.run(ls_cmd, env=run_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
        if ls_res.returncode != 0:
            err = redact_secret_text(ls_res.stderr.strip()[-400:], secret_values)
            raise RuntimeError(f"rclone lsjson verify failed for {label}: {err}")
        parsed = json.loads(ls_res.stdout or "[]")
        if len(parsed) > 1:
            subprocess.run(
                [
                    rclone_bin,
                    "dedupe",
                    "--config",
                    str(rclone_config),
                    "--dedupe-mode",
                    "newest",
                    "--non-interactive",
                    remote_parent,
                ],
                env=run_env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            ls_res = subprocess.run(ls_cmd, env=run_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
            parsed = json.loads(ls_res.stdout or "[]")

        if len(parsed) != 1:
            raise RuntimeError(f"Expected exactly 1 remote object at {dst_r}, got {len(parsed)}")
        entry = parsed[0]
        if int(entry.get("Size", -1)) != expected_sz:
            raise RuntimeError(f"Remote size mismatch at {dst_r}: {entry.get('Size')} != {expected_sz}")
        rem_md5 = str((entry.get("Hashes") or {}).get("md5") or "").strip().lower()
        if rem_md5 and rem_md5 != expected_md5:
            raise RuntimeError(f"Remote MD5 mismatch at {dst_r}: {rem_md5} != {expected_md5}")

        md5s[label] = expected_md5
        total_bytes += expected_sz

    return {
        "verified": True,
        "remote_cram": remote_cram,
        "remote_crai": remote_crai,
        "cram_md5": md5s["cram"],
        "crai_md5": md5s["crai"],
        "bytes_uploaded": total_bytes,
    }


class ModalSpendLedger:
    """Flock+fsync append-only JSONL spend ledger enforcing strict <= $28.50 budget safety."""

    def __init__(
        self,
        ledger_path: Path | str,
        *,
        max_budget_usd: float = MAX_MODAL_BUDGET_USD,
        spawn_cutoff_usd: float = SPAWN_CUTOFF_BUDGET_USD,
    ) -> None:
        self.ledger_path = validate_media_backups_path(ledger_path, label="modal_spend_ledger_path")
        self.lock_path = self.ledger_path.with_suffix(self.ledger_path.suffix + ".lock")
        self.max_budget_usd = float(max_budget_usd)
        self.spawn_cutoff_usd = float(spawn_cutoff_usd)
        self._anchored_live_usd: float | None = None
        self._anchored_metered_base: float = 0.0

    def anchor_workspace_spend(self, live_usd: float | None) -> float:
        """Anchor effective spend to Modal's live workspace billing report without ever moving backward."""
        cur_eff = self.effective_spent_usd() if self._anchored_live_usd is not None else 0.0
        if live_usd is not None and live_usd >= 0.0:
            self._anchored_live_usd = max(float(live_usd), cur_eff)
            self._anchored_metered_base = self.cumulative_metered_usd()
        return self.effective_spent_usd()

    def effective_spent_usd(self) -> float:
        if self._anchored_live_usd is not None:
            delta = max(0.0, self.cumulative_metered_usd() - self._anchored_metered_base)
            return round(self._anchored_live_usd + delta, 6)
        return self.cumulative_conservative_usd()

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
                    d = json.loads(s)
                except ValueError:
                    continue
                if isinstance(d, dict):
                    rows.append(d)
        return rows

    def load_entries(self) -> list[dict[str, Any]]:
        with self._flock(shared=True):
            return self._load_unlocked()

    def record(
        self,
        *,
        phase: str,
        profile: str,
        item_ids: Sequence[str],
        status: str,
        elapsed_sec: float,
        metered_usd: float,
        conservative_usd: float,
        bytes_uploaded: int = 0,
        note: str = "",
    ) -> dict[str, Any]:
        rec = {
            "timestamp": time.time(),
            "iso_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "phase": str(phase),
            "profile": str(profile),
            "item_ids": [str(x) for x in item_ids],
            "status": str(status),
            "elapsed_sec": round(float(elapsed_sec), 2),
            "metered_usd": round(float(metered_usd), 6),
            "conservative_usd": round(float(conservative_usd), 6),
            "bytes_uploaded": max(0, int(bytes_uploaded)),
            "note": str(note)[:300],
        }
        self.ledger_path.parent.mkdir(parents=True, exist_ok=True)
        with self._flock(shared=False):
            with open(self.ledger_path, "a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec, sort_keys=True) + "\n")
                fh.flush()
                os.fsync(fh.fileno())
        return rec

    def cumulative_metered_usd(self) -> float:
        return round(sum(float(r.get("metered_usd", 0.0)) for r in self.load_entries()), 6)

    def cumulative_conservative_usd(self) -> float:
        return round(sum(float(r.get("conservative_usd", 0.0)) for r in self.load_entries()), 6)

    def cumulative_bytes_uploaded(self) -> int:
        return sum(int(r.get("bytes_uploaded", 0)) for r in self.load_entries())

    def can_spawn(self, next_est_usd: float, active_in_flight_max_usd: float = 0.0) -> bool:
        spent = self.effective_spent_usd()
        if spent >= self.spawn_cutoff_usd:
            return False
        return (spent + max(0.0, float(active_in_flight_max_usd)) + max(0.0, float(next_est_usd))) <= self.max_budget_usd

    def calibrated_usd_per_gib(self) -> dict[str, float]:
        totals_usd: dict[str, float] = {}
        totals_gib: dict[str, float] = {}
        for rec in self.load_entries():
            if rec.get("status") != "OK":
                continue
            # Ignore pre-calibration gVisor wall-ceiling canary records where metered == conservative
            if (
                rec.get("phase") == "canary"
                and abs(float(rec.get("metered_usd", 0.0)) - float(rec.get("conservative_usd", -1.0))) < 1e-6
            ):
                continue
            prof = str(rec.get("profile") or "")
            if prof not in DEFAULT_USD_PER_GIB_BY_PROFILE:
                continue
            b = int(rec.get("bytes_uploaded") or 0)
            if b <= 0:
                continue
            totals_usd[prof] = totals_usd.get(prof, 0.0) + float(rec.get("metered_usd") or 0.0)
            totals_gib[prof] = totals_gib.get(prof, 0.0) + (float(b) / float(1024**3))
        out = dict(DEFAULT_USD_PER_GIB_BY_PROFILE)
        for prof, gib in totals_gib.items():
            if gib >= 0.5:
                # Apply 1.15x safety margin to empirical calibration
                out[prof] = round(max(0.02, (totals_usd[prof] / gib) * 1.15), 4)
        return out


def _detect_live_local_exclusions(prestage_dir: Path, study_root: Path) -> tuple[str | None, set[str]]:
    """Read prestage/plane0_status.json and scan active .part / item_* temp artifacts."""
    current_item: str | None = None
    status_p = prestage_dir / "plane0_status.json"
    if status_p.is_file():
        try:
            st = json.loads(status_p.read_text(encoding="utf-8"))
            if st.get("state") in ("RUNNING", "PAUSED_MEDIA_QOS", "PAUSED_LOW_HEADROOM", "PAUSED_MAINTENANCE_BLACKOUT"):
                cid = st.get("current_item")
                if cid:
                    current_item = str(cid)
        except (OSError, ValueError):
            pass

    active_tokens: set[str] = set()
    if current_item:
        active_tokens.add(current_item)
    tmp_dir = study_root / "tmp"
    if tmp_dir.is_dir():
        for p in tmp_dir.glob("item_*"):
            active_tokens.add(p.name)
    a1_dir = prestage_dir / "a1_cram"
    if a1_dir.is_dir():
        for p in a1_dir.glob("*.part*"):
            active_tokens.add(p.name)
    return current_item, active_tokens


def select_modal_burst_candidates(
    *,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    pods: Sequence[str] = ("P1", "P2", "P6a", "P6b"),
    remote_preindex_map: Mapping[str, Mapping[str, Any]] | None = None,
    upload_ledger: RollingUploadLedger | None = None,
    local_daemon_disjoint: bool = False,
    local_forward_buffer_sec: float = 21600.0,
    max_egress_bytes: int = MAX_MODAL_EGRESS_BYTES,
    local_drive_reserve_bytes: int = LOCAL_DRIVE_SYNC_RESERVE_BYTES,
) -> list[dict[str, Any]]:
    """
    Select Tier-1 CPU-eligible manifest items for Modal burst while guaranteeing zero
    collision with local Plane 0, zero duplicate Drive uploads, and strict egress/24h caps.
    """
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    pod_set = set(pods)
    remote_map = remote_preindex_map or {}
    current_item, active_tokens = _detect_live_local_exclusions(prestage_dir, study_root)

    ledger = upload_ledger or RollingUploadLedger(study_root / DEFAULT_UPLOAD_LEDGER_NAME)
    daily_remaining = max(0, ledger.remaining_bytes() - max(0, int(local_drive_reserve_bytes)))
    effective_byte_cap = min(max(0, int(max_egress_bytes)), daily_remaining)

    pending_by_pod: dict[str, list[dict[str, Any]]] = {p: [] for p in pods}
    for it in manifest.get("items", []):
        pod_id = str(it.get("pod_id") or "")
        if pod_id not in pod_set:
            continue
        recipe = str(it.get("transform_recipe") or "")
        if recipe not in MODAL_CPU_ELIGIBLE_RECIPES:
            continue
        if classify_item_prep_tier(it) != 1:
            continue
        iid = str(it["id"])
        if current_item and iid == current_item:
            continue
        dest_rel = str(it.get("dest") or "").lstrip("/")
        if not dest_rel:
            continue
        # Skip if already staged locally with companion .crai
        local_dest = prestage_dir / dest_rel
        local_crai = Path(f"{local_dest}.crai")
        if local_dest.is_file() and local_dest.stat().st_size > 0 and local_crai.is_file() and local_crai.stat().st_size > 0:
            continue
        # Skip if already verified remotely on Google Drive (.cram + .crai both present)
        rem_cram = remote_map.get(dest_rel)
        rem_crai = remote_map.get(f"{dest_rel}.crai")
        if rem_cram and int(rem_cram.get("Size", 0)) > 0 and rem_crai and int(rem_crai.get("Size", 0)) > 0:
            continue
        # Skip if active .part / item_<iid> work_dir exists
        safe_iid = re.sub(r"[^A-Za-z0-9_.-]+", "_", iid)
        dest_base = Path(dest_rel).name
        if any(safe_iid in tok or dest_base in tok for tok in active_tokens):
            continue
        pending_by_pod.setdefault(pod_id, []).append(it)

    # Apply >= 6h forward horizon buffer on P1 when local daemon is running unrestricted P1 queue
    p1_items = pending_by_pod.get("P1", [])
    if not local_daemon_disjoint and local_forward_buffer_sec > 0 and p1_items:
        p1_small_first = sorted(p1_items, key=lambda x: (int(x.get("est_dest_bytes") or 0), str(x["id"])))
        reserved_ids: set[str] = set()
        acc_sec = 0.0
        for it in p1_small_first:
            reserved_ids.add(str(it["id"]))
            acc_sec += max(60.0, float(it.get("est_duration_sec") or 600.0))
            if acc_sec >= float(local_forward_buffer_sec):
                break
        p1_items = [it for it in p1_items if str(it["id"]) not in reserved_ids]

    # Ordering: P1 umi_heavy (largest first) -> P1 bwa_standard (largest first) -> P2 (largest first) -> P6a/P6b (smallest first)
    p1_umi = sorted(
        [it for it in p1_items if profile_for_item(it) == "umi_heavy"],
        key=lambda x: (-int(x.get("est_dest_bytes") or 0), str(x["id"])),
    )
    p1_std = sorted(
        [it for it in p1_items if profile_for_item(it) != "umi_heavy"],
        key=lambda x: (-int(x.get("est_dest_bytes") or 0), str(x["id"])),
    )
    p2_items = sorted(
        pending_by_pod.get("P2", []),
        key=lambda x: (-int(x.get("est_dest_bytes") or 0), str(x["id"])),
    )
    p6_items = sorted(
        pending_by_pod.get("P6a", []) + pending_by_pod.get("P6b", []),
        key=lambda x: (int(x.get("est_dest_bytes") or 0), str(x["id"])),
    )

    ordered = [*p1_umi, *p1_std, *p2_items, *p6_items]
    selected: list[dict[str, Any]] = []
    acc_bytes = 0
    for it in ordered:
        est_b = int(it.get("est_dest_bytes") or 0)
        if acc_bytes + est_b > effective_byte_cap:
            continue
        selected.append(it)
        acc_bytes += est_b
    return selected


def group_p2_batches(
    p2_items: Sequence[dict[str, Any]],
    *,
    max_items_per_batch: int = 5,
    small_item_threshold_bytes: int = int(3.5 * (1024**3)),
    max_batch_bytes: int = int(6.5 * (1024**3)),
) -> list[list[dict[str, Any]]]:
    """Pack P2 items (<= 3.5 GiB) into warm 2-5 item batches to keep the 5.2 GiB BWA index cached."""
    batches: list[list[dict[str, Any]]] = []
    large_items: list[dict[str, Any]] = []
    small_items: list[dict[str, Any]] = []
    for it in p2_items:
        if int(it.get("est_dest_bytes") or 0) > small_item_threshold_bytes:
            large_items.append(it)
        else:
            small_items.append(it)

    for it in sorted(large_items, key=lambda x: (-int(x.get("est_dest_bytes") or 0), str(x["id"]))):
        batches.append([it])

    cur_batch: list[dict[str, Any]] = []
    cur_bytes = 0
    for it in sorted(small_items, key=lambda x: (-int(x.get("est_dest_bytes") or 0), str(x["id"]))):
        b = int(it.get("est_dest_bytes") or 0)
        if cur_batch and (len(cur_batch) >= max_items_per_batch or cur_bytes + b > max_batch_bytes):
            batches.append(cur_batch)
            cur_batch = []
            cur_bytes = 0
        cur_batch.append(it)
        cur_bytes += b
    if cur_batch:
        batches.append(cur_batch)
    return batches


def estimate_item_usd(
    item: Mapping[str, Any],
    usd_per_gib_by_profile: Mapping[str, float] | None = None,
) -> float:
    rates = usd_per_gib_by_profile or DEFAULT_USD_PER_GIB_BY_PROFILE
    prof = profile_for_item(item)
    rate = float(rates.get(prof, 0.10))
    gib = max(0.25, float(int(item.get("est_dest_bytes") or 0)) / float(1024**3))
    return round(gib * rate, 4)


def plan_budget_bounded_waves(
    candidates: Sequence[dict[str, Any]],
    *,
    max_budget_usd: float = MAX_MODAL_BUDGET_USD,
    spent_usd: float = 0.0,
    observed_usd_per_gib_by_profile: Mapping[str, float] | None = None,
) -> BurstWavePlan:
    """Partition candidates into Waves 1..4 and trim tail items so projected total spend <= max_budget_usd."""
    rates = dict(DEFAULT_USD_PER_GIB_BY_PROFILE)
    if observed_usd_per_gib_by_profile:
        rates.update({str(k): float(v) for k, v in observed_usd_per_gib_by_profile.items()})

    budget_rem = max(0.0, float(max_budget_usd) - float(spent_usd))
    w1: list[dict[str, Any]] = []
    w2: list[dict[str, Any]] = []
    w3_raw: list[dict[str, Any]] = []
    w4: list[dict[str, Any]] = []
    deferred: list[dict[str, Any]] = []
    added_usd = 0.0
    egress_b = 0

    for it in candidates:
        est_usd = estimate_item_usd(it, rates)
        if added_usd + est_usd > budget_rem:
            deferred.append(it)
            continue
        pod_id = str(it.get("pod_id") or "")
        prof = profile_for_item(it)
        if pod_id == "P1" and prof == "umi_heavy":
            w1.append(it)
        elif pod_id == "P1":
            w2.append(it)
        elif pod_id == "P2":
            w3_raw.append(it)
        else:
            w4.append(it)
        added_usd += est_usd
        egress_b += int(it.get("est_dest_bytes") or 0)

    w3_batches = group_p2_batches(w3_raw)
    return BurstWavePlan(
        wave1_umi_items=w1,
        wave2_p1_std_items=w2,
        wave3_p2_batches=w3_batches,
        wave4_p6_wgs_items=w4,
        deferred_items=deferred,
        spent_usd=round(float(spent_usd), 4),
        projected_added_usd=round(added_usd, 4),
        projected_total_usd=round(float(spent_usd) + added_usd, 4),
        projected_egress_bytes=egress_b,
    )


# ---------------------------------------------------------------------------
# Pure Container Worker Implementations (executed inside Modal containers)
# ---------------------------------------------------------------------------


def _download_url_verified(urls: Sequence[str], dst_path: Path, expected_sha256: str) -> None:
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    last_err = "no urls"
    for url in urls:
        part = dst_path.with_name(dst_path.name + ".part")
        part.unlink(missing_ok=True)
        try:
            aria2 = shutil.which("aria2c")
            if aria2:
                r = subprocess.run(
                    [
                        aria2,
                        "--allow-overwrite=true",
                        "--auto-file-renaming=false",
                        "-x",
                        "8",
                        "-s",
                        "8",
                        "--file-allocation=none",
                        "--retry-wait=5",
                        "--max-tries=5",
                        "--console-log-level=warn",
                        "-d",
                        str(part.parent),
                        "-o",
                        part.name,
                        url,
                    ],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                    check=False,
                )
                if r.returncode != 0 or not part.is_file():
                    last_err = f"aria2c rc={r.returncode}: {r.stderr.strip()[-200:]}"
                    continue
            else:
                urllib.request.urlretrieve(url, str(part))
            got = _sha256_file(part)
            if got != expected_sha256.lower():
                part.unlink(missing_ok=True)
                last_err = f"sha256 mismatch for {url}: got {got} != expected {expected_sha256}"
                continue
            os.replace(part, dst_path)
            return
        except Exception as exc:
            part.unlink(missing_ok=True)
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed verified download for {dst_path.name}: {last_err}")


def _validate_modal_refs_mount(raw_path: Path | str = MODAL_REFS_MOUNT) -> Path:
    """Validate Modal refs mount under /mnt/media_backups/, allowing Modal's /__modal/volumes/ symlink in cloud burst."""
    abs_str = os.path.abspath(str(raw_path))
    if not abs_str.startswith("/mnt/media_backups/"):
        raise ValueError(f"modal_refs must reside strictly under /mnt/media_backups/, got {raw_path!r}")
    try:
        return validate_media_backups_path(raw_path, label="modal_refs")
    except ValueError:
        p = Path(raw_path)
        if (
            os.environ.get("VARDICTRUST_CLOUD_BURST") == "1"
            and abs_str == MODAL_REFS_MOUNT
            and str(p.resolve()).startswith("/__modal/volumes/")
            and p.is_dir()
        ):
            return p
        raise


def _worker_micro_smoke_impl() -> dict[str, Any]:
    """Container-side micro-smoke verifying binaries, paths, cgroup metering, secret scrub, and Drive lsd."""
    t0 = time.monotonic()
    cpu_start, _ = read_cgroup_usage()
    raw_b64 = os.environ.pop(RCLONE_SECRET_ENV_KEY, "")
    os.environ["VARDICTRUST_CLOUD_BURST"] = "1"
    if not raw_b64:
        raise RuntimeError(f"Missing {RCLONE_SECRET_ENV_KEY} in container environment")

    task_cache_dir = Path(f"/mnt/media_backups/modal_smoke_{os.getpid()}_{uuid.uuid4().hex[:8]}")
    task_cache_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(task_cache_dir, 0o700)
    conf_path: Path | None = None
    try:
        sandbox = StudySandboxEnv(task_cache_dir, materialize=True)
        sandbox.env["VARDICTRUST_CLOUD_BURST"] = "1"
        if RCLONE_SECRET_ENV_KEY in sandbox.env or RCLONE_SECRET_ENV_KEY in os.environ:
            raise RuntimeError("Secret env var leaked into sandbox.env or os.environ!")

        conf_path = prepare_container_rclone_config(task_cache_dir, raw_b64)
        secret_tokens = _extract_secret_tokens_from_conf(conf_path.read_text(encoding="utf-8"))

        # Check /mnt/media_backups/modal_refs mount & statvfs free space
        refs_p = _validate_modal_refs_mount(MODAL_REFS_MOUNT)
        st = os.statvfs(str(task_cache_dir))
        free_gib = round((st.f_bavail * st.f_frsize) / float(1024**3), 2)

        # Verify all 9 required bioinformatics + transfer tool versions on PATH
        version_checks = {
            "bwa": (["bwa"], "0.7.19"),
            "fgumi": (["fgumi", "--version"], "0.9.0"),
            "samtools": (["samtools", "--version"], "1.24"),
            "minimap2": (["minimap2", "--version"], "2.31"),
            "hisat2": (["hisat2", "--version"], "2.2.3"),
            "fasterq-dump": (["fasterq-dump", "--version"], "3.4.1"),
            "sam-dump": (["sam-dump", "--version"], "3.4.1"),
            "vdb-dump": (["vdb-dump", "--version"], "3.4.1"),
            "pigz": (["pigz", "--version"], "2.8"),
            "rclone": (["rclone", "version"], "v1.76.0"),
            "aria2c": (["aria2c", "--version"], "1.37.0"),
        }
        observed_versions: dict[str, str] = {}
        for tool, (cmd, expected_sub) in version_checks.items():
            resolved = shutil.which(cmd[0], path=sandbox.env.get("PATH"))
            if not resolved:
                raise RuntimeError(f"Tool missing on PATH: {tool}")
            r = subprocess.run([resolved, *cmd[1:]], env=sandbox.env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
            out_txt = r.stdout or ""
            if expected_sub not in out_txt:
                raise RuntimeError(f"Tool version mismatch for {tool}: expected {expected_sub!r}, got {out_txt[:200]!r}")
            first_ln = next((ln.strip() for ln in out_txt.splitlines() if ln.strip()), "")
            observed_versions[tool] = first_ln[:100]

        # Test rclone lsd against vardictrust_gdrive:clinical-v2-study
        rclone_bin = shutil.which("rclone", path=sandbox.env.get("PATH")) or "rclone"
        lsd = subprocess.run(
            [rclone_bin, "lsd", "--config", str(conf_path), f"{DEFAULT_RCLONE_REMOTE}:{DEFAULT_REMOTE_PREFIX}"],
            env=sandbox.env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if lsd.returncode != 0:
            raise RuntimeError(f"rclone lsd failed: {redact_secret_text(lsd.stderr.strip()[-300:], secret_tokens)}")

        # Test cloud unthrottled QoS + non-ionice bypass
        from lib._conveyor import _conveyor, solve_study_network_qos

        budget = solve_study_network_qos(cloud_unthrottled_qos_probe())
        if budget.download_mb_s != 500 or budget.rclone_bwlimit != "off":
            raise RuntimeError(f"Unexpected cloud QoS budget: {budget}")
        if _conveyor._wrap_low_priority_cmd(["echo", "ok"], env=sandbox.env) != ["echo", "ok"]:
            raise RuntimeError("_wrap_low_priority_cmd did not bypass nice/ionice under VARDICTRUST_CLOUD_BURST=1")

        elapsed = time.monotonic() - t0
        cpu_end, mem_peak = read_cgroup_usage()
        cpu_delta = (cpu_end - cpu_start) if (cpu_end is not None and cpu_start is not None) else cpu_end
        return {
            "ok": True,
            "os_cpu_count": os.cpu_count(),
            "free_scratch_gib": free_gib,
            "refs_mount_exists": refs_p.exists(),
            "tools_verified": len(observed_versions),
            "versions": observed_versions,
            "drive_lsd_lines": len([ln for ln in lsd.stdout.splitlines() if ln.strip()]),
            "secret_scrubbed": True,
            "cgroup_cpu_usec": cpu_delta,
            "cgroup_mem_peak_bytes": mem_peak,
            "elapsed_sec": round(elapsed, 2),
        }
    finally:
        if conf_path is not None:
            secure_zero_and_unlink(conf_path)
        shutil.rmtree(task_cache_dir, ignore_errors=True)


def _resolve_downloaded_d1vd1_fasta(
    dl_path: Path,
    ext_dir: Path,
    *,
    min_bytes: int = 1_000_000_000,
) -> Path:
    """Resolve GRCh38.d1.vd1.fa download whether served as plain FASTA ('>') or gzipped tarball (0x1f 0x8b)."""
    ext_dir.mkdir(parents=True, exist_ok=True)
    with open(dl_path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        with tarfile.open(dl_path, "r:gz") as tf:
            tf.extractall(ext_dir)
        dl_path.unlink(missing_ok=True)
        found_fa = next((p for p in ext_dir.rglob("*.fa") if p.is_file() and p.stat().st_size > min_bytes), None)
        if found_fa is None:
            raise RuntimeError("Extracted GRCh38.d1.vd1 archive did not contain FASTA > 1 GB")
        return found_fa
    if magic.startswith(b">"):
        out_fa = ext_dir / "GRCh38.d1.vd1.fa"
        os.replace(dl_path, out_fa)
        return out_fa
    raise RuntimeError(f"Unrecognized GRCh38.d1.vd1.fa payload header: {magic!r}")


def _worker_seed_refs_impl(*, ref_subset: str = "all") -> dict[str, Any]:
    """
    Seed /mnt/media_backups/modal_refs with SHA-256-verified GRCh38.d1.vd1 (+ pre-built BWA),
    GRCh38_GIABv3 (+ bwa index), hisat2/*.ht2, and 159 ncbi/public/refseq scaffolds.
    """
    t0 = time.monotonic()
    cpu_start, _ = read_cgroup_usage()
    raw_b64 = os.environ.pop(RCLONE_SECRET_ENV_KEY, "")
    os.environ["VARDICTRUST_CLOUD_BURST"] = "1"
    if not raw_b64:
        raise RuntimeError(f"Missing {RCLONE_SECRET_ENV_KEY} for ref seeding")

    refs_root = _validate_modal_refs_mount(MODAL_REFS_MOUNT)
    refs_root.mkdir(parents=True, exist_ok=True)
    task_cache_dir = Path(f"/mnt/media_backups/modal_seed_{os.getpid()}_{uuid.uuid4().hex[:8]}")
    task_cache_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(task_cache_dir, 0o700)
    conf_path: Path | None = None
    summary: dict[str, Any] = {}

    try:
        sandbox = StudySandboxEnv(task_cache_dir, materialize=True)
        sandbox.env["VARDICTRUST_CLOUD_BURST"] = "1"
        conf_path = prepare_container_rclone_config(task_cache_dir, raw_b64)
        secret_tokens = _extract_secret_tokens_from_conf(conf_path.read_text(encoding="utf-8"))
        samtools = shutil.which("samtools", path=sandbox.env.get("PATH")) or "samtools"
        bwa = shutil.which("bwa", path=sandbox.env.get("PATH")) or "bwa"
        pigz = shutil.which("pigz", path=sandbox.env.get("PATH")) or "pigz"
        rclone = shutil.which("rclone", path=sandbox.env.get("PATH")) or "rclone"

        # 1. GRCh38.d1.vd1 + pre-built BWA index (skips 75-min bwa index!)
        if ref_subset in ("all", "d1vd1"):
            prov = REF_PROVENANCE["GRCh38.d1.vd1"]
            d1_dir = refs_root / prov["subdir"]
            d1_dir.mkdir(parents=True, exist_ok=True)
            d1_fa = d1_dir / prov["fasta_filename"]
            d1_fai = Path(f"{d1_fa}.fai")
            d1_dict1 = d1_fa.with_suffix(".dict")
            d1_dict2 = Path(f"{d1_fa}.dict")

            need_fa = not (
                d1_fa.is_file()
                and d1_fa.stat().st_size == prov["fasta_uncompressed_bytes"]
                and d1_fai.is_file()
                and _sha256_file(d1_fai) == prov["fai_sha256"]
                and d1_dict1.is_file()
                and d1_dict2.is_file()
            )
            if need_fa:
                fa_dl = sandbox.tmp_dir / "GRCh38.d1.vd1.fa.download"
                _download_url_verified([prov["fasta_archive_url"]], fa_dl, prov["fasta_archive_sha256"])
                ext_dir = sandbox.tmp_dir / "ext_d1_fa"
                found_fa = _resolve_downloaded_d1vd1_fasta(fa_dl, ext_dir)
                if found_fa.stat().st_size != prov["fasta_uncompressed_bytes"]:
                    raise RuntimeError(f"GRCh38.d1.vd1.fa size {found_fa.stat().st_size} != {prov['fasta_uncompressed_bytes']}")
                subprocess.check_call([samtools, "faidx", str(found_fa)], env=sandbox.env)
                found_fai = Path(f"{found_fa}.fai")
                fai_lines = [ln for ln in found_fai.read_text(encoding="utf-8").splitlines() if ln.strip()]
                if len(fai_lines) != prov["fai_rows"]:
                    raise RuntimeError(f"GRCh38.d1.vd1.fa.fai rows {len(fai_lines)} != {prov['fai_rows']}")
                got_fai_sha = _sha256_file(found_fai)
                if got_fai_sha != prov["fai_sha256"]:
                    raise RuntimeError(f"GRCh38.d1.vd1.fa.fai sha256 {got_fai_sha} != {prov['fai_sha256']}")
                dict_txt = subprocess.check_output([samtools, "dict", str(found_fa)], env=sandbox.env, text=True)
                got_sq_sha = _sq_digest_from_dict_text(dict_txt)
                if got_sq_sha != prov["sq_digest_sha256"]:
                    raise RuntimeError(f"GRCh38.d1.vd1 @SQ digest {got_sq_sha} != {prov['sq_digest_sha256']}")
                shutil.copy2(found_fa, d1_fa)
                shutil.copy2(found_fai, d1_fai)
                d1_dict1.write_text(dict_txt, encoding="utf-8")
                d1_dict2.write_text(dict_txt, encoding="utf-8")
                shutil.rmtree(ext_dir, ignore_errors=True)

            if not _has_complete_bwa_index(d1_fa):
                bwa_tar = sandbox.tmp_dir / "GRCh38.d1.vd1_BWA.tar.gz"
                _download_url_verified([prov["bwa_archive_url"]], bwa_tar, prov["bwa_archive_sha256"])
                ext_bwa = sandbox.tmp_dir / "ext_d1_bwa"
                ext_bwa.mkdir(parents=True, exist_ok=True)
                with tarfile.open(bwa_tar, "r:gz") as tf:
                    tf.extractall(ext_bwa)
                bwa_tar.unlink(missing_ok=True)
                for ext in BWA_SIDECAR_EXTS:
                    found_sc = next((p for p in ext_bwa.rglob(f"*{ext}") if p.is_file() and p.stat().st_size > 0), None)
                    if found_sc is None:
                        raise RuntimeError(f"Missing BWA sidecar {ext} in GRCh38.d1.vd1_BWA.tar.gz")
                    shutil.copy2(found_sc, Path(f"{d1_fa}{ext}"))
                shutil.rmtree(ext_bwa, ignore_errors=True)
            if not _has_complete_bwa_index(d1_fa):
                raise RuntimeError("GRCh38.d1.vd1 BWA index incomplete after seed")
            summary["GRCh38.d1.vd1"] = "verified_ok"

        # 2. GRCh38_GIABv3 + bwa index
        if ref_subset in ("all", "giabv3"):
            prov = REF_PROVENANCE["GRCh38_GIABv3"]
            g_dir = refs_root / prov["subdir"]
            g_dir.mkdir(parents=True, exist_ok=True)
            g_fa = g_dir / prov["fasta_filename"]
            g_fai = Path(f"{g_fa}.fai")
            g_dict1 = g_fa.with_suffix(".dict")
            g_dict2 = Path(f"{g_fa}.dict")

            need_g = not (
                g_fa.is_file()
                and g_fa.stat().st_size == prov["fasta_uncompressed_bytes"]
                and g_fai.is_file()
                and _sha256_file(g_fai) == prov["fai_sha256"]
                and g_dict1.is_file()
                and g_dict2.is_file()
                and _has_complete_bwa_index(g_fa)
            )
            if need_g:
                local_fa = sandbox.tmp_dir / prov["fasta_filename"]
                if not (g_fa.is_file() and g_fa.stat().st_size == prov["fasta_uncompressed_bytes"]):
                    gz_p = sandbox.tmp_dir / "GRCh38_GIABv3.fasta.gz"
                    _download_url_verified(prov["fasta_gz_urls"], gz_p, prov["fasta_gz_sha256"])
                    with open(local_fa, "wb") as out_fh:
                        subprocess.check_call([pigz, "-dc", str(gz_p)], stdout=out_fh, env=sandbox.env)
                    gz_p.unlink(missing_ok=True)
                    got_fa_sha = _sha256_file(local_fa)
                    if got_fa_sha != prov["fasta_uncompressed_sha256"]:
                        raise RuntimeError(f"GRCh38_GIABv3.fasta sha256 {got_fa_sha} != {prov['fasta_uncompressed_sha256']}")
                    subprocess.check_call([samtools, "faidx", str(local_fa)], env=sandbox.env)
                    local_fai = Path(f"{local_fa}.fai")
                    if _sha256_file(local_fai) != prov["fai_sha256"]:
                        raise RuntimeError("GRCh38_GIABv3.fasta.fai sha256 mismatch")
                    dict_txt = subprocess.check_output([samtools, "dict", str(local_fa)], env=sandbox.env, text=True)
                    shutil.copy2(local_fa, g_fa)
                    shutil.copy2(local_fai, g_fai)
                    g_dict1.write_text(dict_txt, encoding="utf-8")
                    g_dict2.write_text(dict_txt, encoding="utf-8")
                else:
                    shutil.copy2(g_fa, local_fa)

                if not _has_complete_bwa_index(g_fa):
                    subprocess.check_call([bwa, "index", str(local_fa)], env=sandbox.env)
                    for ext in BWA_SIDECAR_EXTS:
                        shutil.copy2(Path(f"{local_fa}{ext}"), Path(f"{g_fa}{ext}"))
                for ext in ("", ".fai", *BWA_SIDECAR_EXTS):
                    Path(f"{local_fa}{ext}").unlink(missing_ok=True)
            if not _has_complete_bwa_index(g_fa):
                raise RuntimeError("GRCh38_GIABv3 BWA index incomplete after seed")
            summary["GRCh38_GIABv3"] = "verified_ok"

        # 3. HISAT2 *.ht2 shards + 159 ncbi/public/refseq scaffolds from vardictrust_gdrive
        if ref_subset in ("all", "d1vd1", "drive_aux"):
            hs_dir = refs_root / "hisat2" / "grch38_snp_tran"
            hs_dir.mkdir(parents=True, exist_ok=True)
            if not all((hs_dir / f"genome_snp_tran.{i}.ht2").is_file() for i in range(1, 9)):
                r_hs = subprocess.run(
                    [
                        rclone,
                        "copy",
                        "--config",
                        str(conf_path),
                        "--exclude",
                        "*.tar.gz",
                        "--transfers",
                        "4",
                        "--tpslimit",
                        "4",
                        "--retries",
                        "5",
                        f"{DEFAULT_RCLONE_REMOTE}:{DEFAULT_REMOTE_PREFIX}/prestage/static/ref/hisat2/grch38_snp_tran",
                        str(hs_dir),
                    ],
                    env=sandbox.env,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                    check=False,
                )
                if r_hs.returncode != 0:
                    raise RuntimeError(f"rclone copy hisat2 failed: {redact_secret_text(r_hs.stderr[-300:], secret_tokens)}")
            if not all((hs_dir / f"genome_snp_tran.{i}.ht2").is_file() for i in range(1, 9)):
                raise RuntimeError("Incomplete HISAT2 .1..8.ht2 shards on modal_refs")
            summary["hisat2_shards"] = 8

            refseq_dir = refs_root / "ncbi" / "public" / "refseq"
            refseq_dir.mkdir(parents=True, exist_ok=True)
            r_rs = subprocess.run(
                [
                    rclone,
                    "copy",
                    "--config",
                    str(conf_path),
                    "--transfers",
                    "8",
                    "--tpslimit",
                    "6",
                    "--retries",
                    "5",
                    f"{DEFAULT_RCLONE_REMOTE}:{DEFAULT_REMOTE_PREFIX}/ncbi/public/refseq",
                    str(refseq_dir),
                ],
                env=sandbox.env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            if r_rs.returncode != 0:
                raise RuntimeError(f"rclone copy ncbi/public/refseq failed: {redact_secret_text(r_rs.stderr[-300:], secret_tokens)}")
            rs_count = sum(1 for p in refseq_dir.iterdir() if p.is_file())
            if rs_count < 1:
                raise RuntimeError("ncbi/public/refseq on modal_refs is empty after Drive pull")
            summary["ncbi_refseq_files"] = rs_count

        elapsed = time.monotonic() - t0
        cpu_end, mem_peak = read_cgroup_usage()
        cpu_delta = (cpu_end - cpu_start) if (cpu_end is not None and cpu_start is not None) else cpu_end
        return {
            "ok": True,
            "ref_subset": ref_subset,
            "summary": summary,
            "cgroup_cpu_usec": cpu_delta,
            "cgroup_mem_peak_bytes": mem_peak,
            "elapsed_sec": round(elapsed, 2),
        }
    finally:
        if conf_path is not None:
            secure_zero_and_unlink(conf_path)
        shutil.rmtree(task_cache_dir, ignore_errors=True)


def _stage_active_fastas_to_local_ssd(
    items: Sequence[Mapping[str, Any]],
    rewritten_refs: Mapping[str, Mapping[str, Any]],
    local_refs_dir: Path,
) -> dict[str, dict[str, Any]]:
    """
    Copy active FASTA + .fai + .dict sidecars (~3.15 GiB) once from Modal Volume FUSE onto
    container ephemeral NVMe SSD so fgumi/samtools random faidx seeks hit local NVMe/page cache.
    Leaves bwa_prefix and hisat2_prefix on modal_refs (loaded sequentially into RAM once).
    """
    staged: dict[str, dict[str, Any]] = {str(k): dict(v) for k, v in rewritten_refs.items()}
    needed_ids = {str(it.get("ref_fasta_id") or "") for it in items}
    for ref_id in sorted(needed_ids):
        if not ref_id or ref_id not in staged:
            continue
        fa_raw = staged[ref_id].get("fasta_path")
        if not fa_raw:
            continue
        src_fa = Path(str(fa_raw))
        if not src_fa.is_file():
            continue
        dst_dir = local_refs_dir / ref_id
        dst_dir.mkdir(parents=True, exist_ok=True)
        dst_fa = dst_dir / src_fa.name
        if not dst_fa.is_file():
            shutil.copy2(src_fa, dst_fa)
        for src_sc, dst_sc in (
            (Path(f"{src_fa}.fai"), Path(f"{dst_fa}.fai")),
            (src_fa.with_suffix(".dict"), dst_fa.with_suffix(".dict")),
            (Path(f"{src_fa}.dict"), Path(f"{dst_fa}.dict")),
        ):
            if src_sc.is_file() and not dst_sc.is_file():
                shutil.copy2(src_sc, dst_sc)
        staged[ref_id]["fasta_path"] = str(dst_fa)
    return staged


def _worker_run_batch_impl(
    *,
    items: Sequence[dict[str, Any]],
    manifest_references: Mapping[str, Any],
    profile_name: str,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
) -> dict[str, Any]:
    """Execute 1..N Plane 0 items inside a Modal container via _execute_item and upload verified CRAM+CRAI."""
    t0 = time.monotonic()
    cpu_start, _ = read_cgroup_usage()
    proc_cpu_start = read_process_tree_cpu_usec()
    raw_b64 = os.environ.pop(RCLONE_SECRET_ENV_KEY, "")
    os.environ["VARDICTRUST_CLOUD_BURST"] = "1"
    if not raw_b64:
        raise RuntimeError(f"Missing {RCLONE_SECRET_ENV_KEY} in worker container")

    profile = MODAL_PROFILES[profile_name]
    thread_plan = solve_recipe_thread_plan(threads=profile.threads, mem_gib=profile.mem_gib)
    task_cache_dir = Path(f"/mnt/media_backups/modal_cache_{os.getpid()}_{uuid.uuid4().hex[:8]}")
    task_cache_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(task_cache_dir, 0o700)
    conf_path: Path | None = None
    supervisor = ProcessGroupSupervisor()
    item_results: list[dict[str, Any]] = []
    total_uploaded = 0

    try:
        sandbox = StudySandboxEnv(task_cache_dir, materialize=True)
        sandbox.env["VARDICTRUST_CLOUD_BURST"] = "1"
        if RCLONE_SECRET_ENV_KEY in sandbox.env:
            raise RuntimeError("Refusing to run with rclone secret present in sandbox.env")
        conf_path = prepare_container_rclone_config(task_cache_dir, raw_b64)
        secret_tokens = _extract_secret_tokens_from_conf(conf_path.read_text(encoding="utf-8"))

        # Symlink pre-seeded 159 ncbi/public/refseq files into sandbox.ncbi_public_dir / "refseq"
        vol_refseq = Path(MODAL_REFS_MOUNT) / "ncbi" / "public" / "refseq"
        dst_refseq = sandbox.ncbi_public_dir / "refseq"
        dst_refseq.mkdir(parents=True, exist_ok=True)
        if vol_refseq.is_dir():
            for src_f in vol_refseq.iterdir():
                if src_f.is_file():
                    link_p = dst_refseq / src_f.name
                    if not link_p.exists() and not link_p.is_symlink():
                        os.symlink(src_f, link_p)

        rewritten_refs = rewrite_references_for_modal_volume(manifest_references, MODAL_REFS_MOUNT)
        rclone_bin = shutil.which("rclone", path=sandbox.env.get("PATH")) or "rclone"

        # Fail-fast assert required BWA index exists on read-only modal_refs
        for it in items:
            ref_id = str(it.get("ref_fasta_id") or "")
            recipe = str(it.get("transform_recipe") or "")
            if ref_id in rewritten_refs and recipe in (
                "SRA_FGUMI_DUPLEX_CRAM",
                "SRA_FGUMI_SIMPLEX_CRAM",
                "SRA_TECH_FGUMI_SIMPLEX_CRAM",
                "SRA_SAMDUMP_RX_CRAM",
                "SRA_STREAM_BWA_CRAM",
                "BAM_REHEADER_COLLATE_BWA_CRAM",
            ):
                bwa_p = Path(rewritten_refs[ref_id]["bwa_prefix"])
                if not _has_complete_bwa_index(bwa_p):
                    raise RuntimeError(f"Missing BWA index on read-only modal_refs for {ref_id}: {bwa_p}")

        # Stage active FASTA + .fai + .dict once onto local container NVMe SSD (zero FUSE faidx seeks)
        rewritten_refs = _stage_active_fastas_to_local_ssd(items, rewritten_refs, task_cache_dir / "local_refs")

        for it in items:
            iid = str(it["id"])
            dest_rel = str(it["dest"]).lstrip("/")
            est_dest = int(it.get("est_dest_bytes") or 0)
            st = os.statvfs(str(task_cache_dir))
            free_bytes = st.f_bavail * st.f_frsize
            min_need = max(120 * (1024**3), int(4.5 * est_dest)) if profile_name == "wgs_heavy" else max(20 * (1024**3), int(3.0 * est_dest))
            if free_bytes < min_need:
                raise RuntimeError(
                    f"Insufficient container scratch on {iid}: free {free_bytes / 1024**3:.1f} GiB < need {min_need / 1024**3:.1f} GiB"
                )

            dest_path = sandbox.prestage_dir / dest_rel
            dest_path.parent.mkdir(parents=True, exist_ok=True)
            item_t0 = time.monotonic()
            ok_item, msg_item, sz_bytes = _execute_item(
                item=it,
                dest_path=dest_path,
                references=rewritten_refs,
                sandbox=sandbox,
                max_rate_mbps=500,
                supervisor=supervisor,
                qos_probe_fn=cloud_unthrottled_qos_probe,
                ignore_blackout=True,
                thread_plan=thread_plan,
            )
            if not ok_item:
                raise RuntimeError(f"_execute_item failed on {iid}: {redact_secret_text(msg_item, secret_tokens)}")

            up_res = upload_cram_bundle_to_drive_verified(
                local_cram=dest_path,
                dest_rel=dest_rel,
                rclone_bin=rclone_bin,
                rclone_config=conf_path,
                remote=remote,
                remote_prefix=remote_prefix,
                env=sandbox.env,
                secret_values=secret_tokens,
            )
            total_uploaded += int(up_res["bytes_uploaded"])
            # Immediately unlink local CRAM+CRAI before next item in warm batch
            dest_path.unlink(missing_ok=True)
            Path(f"{dest_path}.crai").unlink(missing_ok=True)

            item_results.append(
                {
                    "id": iid,
                    "dest": dest_rel,
                    "ok": True,
                    "msg": msg_item,
                    "local_bytes": sz_bytes,
                    "bytes_uploaded": int(up_res["bytes_uploaded"]),
                    "remote_cram": up_res["remote_cram"],
                    "cram_md5": up_res["cram_md5"],
                    "item_elapsed_sec": round(time.monotonic() - item_t0, 2),
                }
            )

        elapsed = time.monotonic() - t0
        cpu_end, mem_peak = read_cgroup_usage()
        cpu_delta = (cpu_end - cpu_start) if (cpu_end is not None and cpu_start is not None) else cpu_end
        if cpu_delta is None:
            cpu_delta = max(0, read_process_tree_cpu_usec() - proc_cpu_start)
        metered_usd, ceiling_usd = compute_metered_run_cost_usd(
            elapsed,
            profile,
            cpu_usage_usec=cpu_delta,
            memory_peak_bytes=mem_peak,
            bytes_uploaded=total_uploaded,
        )
        return {
            "ok": True,
            "profile": profile_name,
            "items": item_results,
            "bytes_uploaded": total_uploaded,
            "elapsed_sec": round(elapsed, 2),
            "cgroup_cpu_usec": cpu_delta,
            "cgroup_mem_peak_bytes": mem_peak,
            "metered_usd": metered_usd,
            "ceiling_usd": ceiling_usd,
        }
    finally:
        supervisor.terminate_all()
        if conf_path is not None:
            secure_zero_and_unlink(conf_path)
        shutil.rmtree(task_cache_dir, ignore_errors=True)


# ---------------------------------------------------------------------------
# Live Modal 1.7.1 App Builder & Host Orchestration
# ---------------------------------------------------------------------------


def _parse_rfc3339_epoch(raw: str) -> float | None:
    text = str(raw or "").strip()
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


def parse_rclone_token_expiry_epoch(
    conf_text: str,
    remote: str = DEFAULT_RCLONE_REMOTE,
) -> float | None:
    """Extract UTC epoch seconds for `[remote]` `token = {\"expiry\": ...}` from rclone.conf text."""
    target_sec = f"[{remote.rstrip(':')}]"
    in_section = False
    for raw_line in str(conf_text or "").splitlines():
        stripped = raw_line.strip()
        if not stripped or stripped.startswith(("#", ";")):
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            in_section = stripped == target_sec
            continue
        if not in_section:
            continue
        m = re.match(r"^token\s*=\s*(\{.*\})\s*$", stripped)
        if not m:
            continue
        try:
            tok_obj = json.loads(m.group(1))
        except ValueError:
            return None
        if not isinstance(tok_obj, Mapping):
            return None
        exp_raw = tok_obj.get("expiry")
        if not isinstance(exp_raw, str):
            return None
        return _parse_rfc3339_epoch(exp_raw)
    return None


def _atomic_write_0600(path: Path, payload: bytes) -> None:
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}.{uuid.uuid4().hex[:6]}")
    fd = os.open(str(tmp), os.O_CREAT | os.O_TRUNC | os.O_WRONLY, 0o600)
    try:
        os.write(fd, payload)
        os.fsync(fd)
    except Exception:
        try:
            tmp.unlink(missing_ok=True)
        except OSError:
            pass
        raise
    finally:
        os.close(fd)
    os.chmod(tmp, 0o600)
    os.replace(tmp, path)


def _force_expire_rclone_token_if_needed(
    conf_path: Path,
    *,
    remote: str = DEFAULT_RCLONE_REMOTE,
    min_remaining_ttl_sec: float = 3300.0,
    now_epoch: float | None = None,
) -> bytes | None:
    """
    If `[remote]` token expiry has `< min_remaining_ttl_sec` (default 55m, strictly above
    `LARGE_UPLOAD_MIN_OAUTH_EXPIRY_SEC` 50m so an 8m refresh timer always refreshes before
    TTL drops below 50m), atomically mark `expiry` as `1970-01-01T00:00:00Z` so `rclone about`
    unconditionally exchanges `refresh_token` on the home IP for a fresh 60m access token.
    Returns original bytes backup if rewritten, else None.
    """
    if not conf_path.is_file():
        return None
    orig_bytes = conf_path.read_bytes()
    orig_text = orig_bytes.decode("utf-8", errors="replace")
    now = time.time() if now_epoch is None else float(now_epoch)
    exp_epoch = parse_rclone_token_expiry_epoch(orig_text, remote=remote)
    if exp_epoch is None or (exp_epoch - now) >= float(min_remaining_ttl_sec):
        return None

    target_sec = f"[{remote.rstrip(':')}]"
    in_section = False
    rewritten = False
    out_lines: list[str] = []
    for raw_line in orig_text.splitlines(keepends=True):
        stripped = raw_line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            in_section = stripped == target_sec
            out_lines.append(raw_line)
            continue
        if in_section and not rewritten:
            m = re.match(r"^(\s*token\s*=\s*)(\{.*\})(\s*)$", raw_line.rstrip("\r\n"))
            if m:
                try:
                    tok_obj = json.loads(m.group(2))
                except ValueError:
                    tok_obj = None
                if isinstance(tok_obj, dict) and "expiry" in tok_obj:
                    tok_obj["expiry"] = "1970-01-01T00:00:00Z"
                    eol = "\r\n" if raw_line.endswith("\r\n") else ("\n" if raw_line.endswith("\n") else "")
                    out_lines.append(
                        f"{m.group(1)}{json.dumps(tok_obj, separators=(',', ':'))}{m.group(3)}{eol}"
                    )
                    rewritten = True
                    continue
        out_lines.append(raw_line)

    if not rewritten:
        return None
    _atomic_write_0600(conf_path, "".join(out_lines).encode("utf-8"))
    return orig_bytes


def _refresh_and_read_rclone_conf_b64(
    cache_dir: Path | str,
    rclone_config: Path | str | None = None,
    *,
    remote: str = DEFAULT_RCLONE_REMOTE,
    min_remaining_ttl_sec: float = 3300.0,
) -> str:
    """Proactively refresh Google OAuth access_token via rclone about and base64-encode 0600 rclone.conf in memory."""
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_p = resolve_rclone_config_path(study_root, rclone_config)
    rclone_bin = str(study_root / "conda-cli" / "bin" / "rclone")
    if not Path(rclone_bin).is_file():
        rclone_bin = shutil.which("rclone") or "rclone"
    backup_bytes = _force_expire_rclone_token_if_needed(
        conf_p,
        remote=remote,
        min_remaining_ttl_sec=min_remaining_ttl_sec,
    )
    try:
        res = subprocess.run(
            [rclone_bin, "about", "--config", str(conf_p), f"{remote.rstrip(':')}:"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
    except OSError:
        if backup_bytes is not None:
            _atomic_write_0600(conf_p, backup_bytes)
        raise
    if res.returncode != 0:
        if backup_bytes is not None:
            _atomic_write_0600(conf_p, backup_bytes)
        err = redact_secret_text(res.stderr.strip()[-300:])
        raise RuntimeError(f"rclone about OAuth pre-refresh failed (rc={res.returncode}): {err}")
    raw_bytes = conf_p.read_bytes()
    return base64.b64encode(raw_bytes).decode("ascii")


def _build_modal_runtime(rclone_conf_b64: str) -> dict[str, Any]:
    """Construct ephemeral Modal 1.7.1 App, pinned micromamba image, Volume, and serialized workers."""
    modal = _import_modal()
    vol = modal.Volume.from_name(MODAL_VOL_NAME, create_if_missing=True)
    vol_ro = vol.with_mount_options(read_only=True)
    ephemeral_secret = modal.Secret.from_dict({RCLONE_SECRET_ENV_KEY: rclone_conf_b64})

    image = (
        modal.Image.micromamba(python_version="3.13")
        .micromamba_install(
            "bwa=0.7.19",
            "fgumi=0.9.0",
            "samtools=1.24",
            "minimap2=2.31",
            "hisat2=2.2.3",
            "sra-tools=3.4.1",
            "pigz=2.8",
            "rclone=1.76.0",
            "aria2=1.37.0",
            "curl",
            "ca-certificates",
            channels=["conda-forge", "bioconda"],
        )
        .env(
            {
                "PATH": "/opt/conda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin",
                "PYTHONPATH": MODAL_REMOTE_STUDY_DIR,
            }
        )
        .run_commands(
            "(bwa 2>&1 || true) | grep '0.7.19'",
            "(fgumi --version 2>&1 || true) | grep '0.9.0'",
            "(samtools --version 2>&1 || true) | grep 'samtools 1.24'",
            "(minimap2 --version 2>&1 || true) | grep '2.31'",
            "(hisat2 --version 2>&1 || true) | grep '2.2.3'",
            "(fasterq-dump --version 2>&1 || true) | grep '3.4.1'",
            "(sam-dump --version 2>&1 || true) | grep '3.4.1'",
            "(vdb-dump --version 2>&1 || true) | grep '3.4.1'",
            "(pigz --version 2>&1 || true) | grep '2.8'",
            "(rclone version 2>&1 || true) | grep 'v1.76.0'",
            "(aria2c --version 2>&1 || true) | grep '1.37.0'",
            "mkdir -p /mnt/media_backups && chmod 0755 /mnt/media_backups",
        )
        .add_local_dir(
            str(_STUDY_DIR),
            remote_path=MODAL_REMOTE_STUDY_DIR,
            copy=True,
            ignore=[".pytest_cache", "__pycache__", "*.pyc", "results", "slides", "tests"],
        )
    )

    app = modal.App(MODAL_APP_NAME)
    p_smoke = MODAL_PROFILES["micro_smoke"]
    p_seed = MODAL_PROFILES["setup_refs"]
    p_umi = MODAL_PROFILES["umi_heavy"]
    p_bwa = MODAL_PROFILES["bwa_standard"]
    p_wgs = MODAL_PROFILES["wgs_heavy"]

    @app.function(
        image=image,
        secrets=[ephemeral_secret],
        volumes={MODAL_REFS_MOUNT: vol_ro},
        cpu=(p_smoke.cpu_request, p_smoke.cpu_limit),
        memory=(p_smoke.mem_request_mib, p_smoke.mem_limit_mib),
        scaledown_window=p_smoke.scaledown_window,
        max_containers=p_smoke.max_containers,
        timeout=p_smoke.timeout_sec,
        retries=0,
        nonpreemptible=False,
        serialized=True,
        include_source=False,
    )
    def fn_micro_smoke() -> dict[str, Any]:
        from lib.modal_plane0_burst import _worker_micro_smoke_impl

        return _worker_micro_smoke_impl()

    @app.function(
        image=image,
        secrets=[ephemeral_secret],
        volumes={MODAL_REFS_MOUNT: vol},
        cpu=(p_seed.cpu_request, p_seed.cpu_limit),
        memory=(p_seed.mem_request_mib, p_seed.mem_limit_mib),
        scaledown_window=p_seed.scaledown_window,
        max_containers=p_seed.max_containers,
        timeout=p_seed.timeout_sec,
        retries=0,
        nonpreemptible=False,
        serialized=True,
        include_source=False,
    )
    def fn_seed_refs(ref_subset: str = "all") -> dict[str, Any]:
        from lib.modal_plane0_burst import _worker_seed_refs_impl

        res = _worker_seed_refs_impl(ref_subset=ref_subset)
        vol.commit()
        return res

    def _make_worker(prof: ModalProfileSpec, fn_name: str):
        @app.function(
            name=fn_name,
            image=image,
            secrets=[ephemeral_secret],
            volumes={MODAL_REFS_MOUNT: vol_ro},
            cpu=(prof.cpu_request, prof.cpu_limit),
            memory=(prof.mem_request_mib, prof.mem_limit_mib),
            scaledown_window=prof.scaledown_window,
            max_containers=prof.max_containers,
            timeout=prof.timeout_sec,
            retries=0,
            nonpreemptible=False,
            serialized=True,
            include_source=False,
        )
        def _fn(
            items: list[dict[str, Any]],
            manifest_references: dict[str, Any],
            profile_name: str,
            remote: str,
            remote_prefix: str,
        ) -> dict[str, Any]:
            from lib.modal_plane0_burst import _worker_run_batch_impl

            return _worker_run_batch_impl(
                items=items,
                manifest_references=manifest_references,
                profile_name=profile_name,
                remote=remote,
                remote_prefix=remote_prefix,
            )

        return _fn

    return {
        "modal": modal,
        "app": app,
        "vol": vol,
        "fn_micro_smoke": fn_micro_smoke,
        "fn_seed_refs": fn_seed_refs,
        "workers": {
            "umi_heavy": _make_worker(p_umi, "worker_umi_heavy"),
            "bwa_standard": _make_worker(p_bwa, "worker_bwa_standard"),
            "wgs_heavy": _make_worker(p_wgs, "worker_wgs_heavy"),
        },
    }


def _fetch_host_remote_preindex(cache_dir: Path | str) -> dict[str, dict[str, Any]]:
    study_root, _ = resolve_cache_paths(cache_dir)
    conf_p = resolve_rclone_config_path(study_root, None)
    rclone_bin = str(study_root / "conda-cli" / "bin" / "rclone")
    if not Path(rclone_bin).is_file():
        rclone_bin = shutil.which("rclone") or "rclone"
    sandbox = StudySandboxEnv(study_root, materialize=False)
    ok, pre_map = _list_remote_files_recursive(
        _remote_prestage_root(DEFAULT_RCLONE_REMOTE, DEFAULT_REMOTE_PREFIX),
        rclone_bin=rclone_bin,
        rclone_config=conf_p,
        env=sandbox.env,
    )
    return pre_map if ok else {}


def query_live_workspace_spend_usd() -> float | None:
    """Query Modal's ground-truth monthly workspace billing report via `modal billing report --json`."""
    modal_cli = Path(sys.executable).parent / "modal"
    cmd_bin = str(modal_cli) if modal_cli.is_file() else shutil.which("modal")
    if not cmd_bin:
        return None
    try:
        res = subprocess.run(
            [cmd_bin, "billing", "report", "--for", "this month", "--json"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=25,
            check=False,
        )
        if res.returncode != 0 or not res.stdout.strip():
            return None
        rows = json.loads(res.stdout)
        if not isinstance(rows, list):
            return None
        return round(sum(float(r.get("cost") or 0.0) for r in rows if isinstance(r, Mapping)), 6)
    except Exception:
        return None


def _run_spawn_batches(
    *,
    phase: str,
    batches: Sequence[tuple[str, list[dict[str, Any]]]],
    manifest_references: dict[str, Any],
    workers: Mapping[str, Any],
    spend_ledger: ModalSpendLedger,
    upload_ledger: RollingUploadLedger,
    max_consecutive_failures: int = 3,
    usd_per_gib_by_profile: Mapping[str, float] | None = None,
) -> dict[str, Any]:
    """Dispatch bounded .spawn() FunctionCall handles with live budget & failure-streak cutoffs."""
    queue = list(batches)
    active: list[dict[str, Any]] = []
    completed: list[dict[str, Any]] = []
    failed: list[dict[str, Any]] = []
    consecutive_failures = 0
    budget_halted = False
    failure_halted = False

    def _active_in_flight_est() -> float:
        total = 0.0
        now = time.monotonic()
        for slot in active:
            prof = MODAL_PROFILES[slot["profile"]]
            elapsed_so_far = max(0.0, now - slot["submit_ts"])
            accrued_ceiling = (elapsed_so_far / 3600.0) * compute_profile_ceiling_hourly_usd(prof)
            total += max(slot["est_usd"] * 1.25, accrued_ceiling * 0.75)
        return total

    try:
        while queue or active:
            # Spawn new handles while under concurrency, daily upload, and budget limits
            while queue:
                next_prof_name, next_items = queue[0]
                next_prof = MODAL_PROFILES[next_prof_name]
                in_flight_same = sum(1 for s in active if s["profile"] == next_prof_name)
                if in_flight_same >= next_prof.max_containers or len(active) >= 8:
                    break
                next_est_usd = sum(estimate_item_usd(it, usd_per_gib_by_profile) for it in next_items)
                if not spend_ledger.can_spawn(next_est_usd, 0.0):
                    budget_halted = True
                    queue.clear()
                    break
                if not spend_ledger.can_spawn(next_est_usd, _active_in_flight_est()):
                    # Wait for in-flight containers to settle their true metered cost rather than clearing queue!
                    break
                batch_est_bytes = sum(int(it.get("est_dest_bytes") or 0) for it in next_items)
                in_flight_bytes = sum(s["est_bytes"] for s in active)
                if not upload_ledger.try_reserve_or_check(
                    int(1.15 * (batch_est_bytes + in_flight_bytes)),
                    reserve_bytes=LOCAL_DRIVE_SYNC_RESERVE_BYTES,
                ):
                    if active:
                        break
                    budget_halted = True
                    queue.clear()
                    break

                queue.pop(0)
                call = workers[next_prof_name].spawn(
                    next_items,
                    manifest_references,
                    next_prof_name,
                    DEFAULT_RCLONE_REMOTE,
                    DEFAULT_REMOTE_PREFIX,
                )
                active.append(
                    {
                        "call": call,
                        "profile": next_prof_name,
                        "items": next_items,
                        "item_ids": [str(it["id"]) for it in next_items],
                        "est_usd": next_est_usd,
                        "est_bytes": batch_est_bytes,
                        "submit_ts": time.monotonic(),
                    }
                )
                print(
                    f"[modal:{phase}] SPAWN {next_prof_name} items={len(next_items)} "
                    f"first={next_items[0]['id']} active={len(active)} eff_spent=${spend_ledger.effective_spent_usd():.3f}",
                    flush=True,
                )

            if not active:
                break

            still_active: list[dict[str, Any]] = []
            progressed = False
            for slot in active:
                prof = MODAL_PROFILES[slot["profile"]]
                try:
                    res = slot["call"].get(timeout=0.5)
                    progressed = True
                    wall_sec = max(0.1, time.monotonic() - slot["submit_ts"])
                    _, wall_ceiling = compute_metered_run_cost_usd(wall_sec, prof)
                    metered_usd = float(res.get("metered_usd", wall_ceiling))
                    conservative_usd = max(metered_usd, min(wall_ceiling, float(res.get("ceiling_usd", wall_ceiling))))
                    spend_ledger.record(
                        phase=phase,
                        profile=slot["profile"],
                        item_ids=slot["item_ids"],
                        status="OK",
                        elapsed_sec=wall_sec,
                        metered_usd=metered_usd,
                        conservative_usd=conservative_usd,
                        bytes_uploaded=int(res.get("bytes_uploaded", 0)),
                    )
                    for ir in res.get("items", []):
                        upload_ledger.record_upload(
                            item_id=str(ir["id"]),
                            remote_path=str(ir["remote_cram"]),
                            bytes_uploaded=int(ir["bytes_uploaded"]),
                            tier=1,
                        )
                    completed.append(res)
                    consecutive_failures = 0
                    print(
                        f"[modal:{phase}] OK {slot['item_ids']} wall={wall_sec:.1f}s "
                        f"metered=${metered_usd:.4f} ceiling=${conservative_usd:.4f} "
                        f"eff_spent=${spend_ledger.effective_spent_usd():.3f}",
                        flush=True,
                    )
                except TimeoutError:
                    still_active.append(slot)
                except Exception as exc:
                    progressed = True
                    wall_sec = max(0.1, time.monotonic() - slot["submit_ts"])
                    _, wall_ceiling = compute_metered_run_cost_usd(wall_sec, prof)
                    err_txt = redact_secret_text(str(exc))[:260]
                    spend_ledger.record(
                        phase=phase,
                        profile=slot["profile"],
                        item_ids=slot["item_ids"],
                        status="FAILED",
                        elapsed_sec=wall_sec,
                        metered_usd=wall_ceiling,
                        conservative_usd=wall_ceiling,
                        bytes_uploaded=0,
                        note=err_txt,
                    )
                    failed.append({"item_ids": slot["item_ids"], "profile": slot["profile"], "error": err_txt, "wall_sec": round(wall_sec, 1)})
                    consecutive_failures += 1
                    print(
                        f"[modal:{phase}] FAIL {slot['item_ids']} wall={wall_sec:.1f}s "
                        f"est_cost=${wall_ceiling:.4f} streak={consecutive_failures}: {err_txt}",
                        flush=True,
                    )
                    if consecutive_failures >= max_consecutive_failures:
                        failure_halted = True
                        queue.clear()
            active = still_active
            if failure_halted:
                break
            if active and not progressed:
                time.sleep(2.0)
    finally:
        for slot in active:
            try:
                slot["call"].cancel()
            except Exception:
                pass
            wall_sec = max(0.1, time.monotonic() - slot["submit_ts"])
            _, wall_ceiling = compute_metered_run_cost_usd(wall_sec, MODAL_PROFILES[slot["profile"]])
            spend_ledger.record(
                phase=phase,
                profile=slot["profile"],
                item_ids=slot["item_ids"],
                status="CANCELLED",
                elapsed_sec=wall_sec,
                metered_usd=wall_ceiling,
                conservative_usd=wall_ceiling,
                bytes_uploaded=0,
                note="cancelled in finally",
            )

    return {
        "phase": phase,
        "completed_batches": len(completed),
        "completed_items": sum(len(r.get("items", [])) for r in completed),
        "failed_batches": len(failed),
        "failures": failed,
        "budget_halted": budget_halted,
        "failure_halted": failure_halted,
        "cumulative_metered_usd": spend_ledger.cumulative_metered_usd(),
        "cumulative_conservative_usd": spend_ledger.cumulative_conservative_usd(),
    }


def run_micro_smoke(cache_dir: Path | str = DEFAULT_CACHE_DIR) -> dict[str, Any]:
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    spend_ledger = ModalSpendLedger(prestage_dir / DEFAULT_SPEND_LEDGER_REL)
    rclone_b64 = _refresh_and_read_rclone_conf_b64(study_root)
    rt = _build_modal_runtime(rclone_b64)
    t0 = time.monotonic()
    with rt["app"].run():
        res = rt["fn_micro_smoke"].remote()
    wall_sec = time.monotonic() - t0
    metered, ceiling = compute_metered_run_cost_usd(
        wall_sec,
        MODAL_PROFILES["micro_smoke"],
        cpu_usage_usec=res.get("cgroup_cpu_usec"),
        memory_peak_bytes=res.get("cgroup_mem_peak_bytes"),
    )
    spend_ledger.record(
        phase="micro-smoke",
        profile="micro_smoke",
        item_ids=["micro_smoke"],
        status="MICRO_SMOKE",
        elapsed_sec=wall_sec,
        metered_usd=metered,
        conservative_usd=ceiling,
    )
    res["host_wall_sec"] = round(wall_sec, 2)
    res["metered_usd"] = metered
    res["conservative_usd"] = ceiling
    return res


def seed_modal_refs_volume(cache_dir: Path | str = DEFAULT_CACHE_DIR) -> dict[str, Any]:
    """Seed GRCh38.d1.vd1 + hisat2 + refseq + GRCh38_GIABv3 atomically in a single Volume v1 writer container."""
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    spend_ledger = ModalSpendLedger(prestage_dir / DEFAULT_SPEND_LEDGER_REL)
    rclone_b64 = _refresh_and_read_rclone_conf_b64(study_root)
    rt = _build_modal_runtime(rclone_b64)
    t0 = time.monotonic()
    with rt["app"].run():
        # Single writer prevents Modal VOLUME_FS_VERSION_V1 concurrent-commit clobber.
        r_all = rt["fn_seed_refs"].remote("all")
    top_entries = sorted({e.path.strip("/") for e in rt["vol"].listdir("/", recursive=False)})
    required_top = {"GRCh38.d1.vd1", "GRCh38_GIABv3", "hisat2", "ncbi"}
    missing_top = sorted(required_top - set(top_entries))
    if missing_top:
        raise RuntimeError(f"Volume {MODAL_VOL_NAME} missing committed directories after seed: {missing_top} (got {top_entries})")
    wall_sec = time.monotonic() - t0
    m, c = compute_metered_run_cost_usd(
        float(r_all.get("elapsed_sec", wall_sec)),
        MODAL_PROFILES["setup_refs"],
        cpu_usage_usec=r_all.get("cgroup_cpu_usec"),
        memory_peak_bytes=r_all.get("cgroup_mem_peak_bytes"),
    )
    spend_ledger.record(
        phase="setup-refs",
        profile="setup_refs",
        item_ids=["ref_all"],
        status="SETUP",
        elapsed_sec=float(r_all.get("elapsed_sec", wall_sec)),
        metered_usd=m,
        conservative_usd=c,
    )
    return {
        "ok": True,
        "volume_top_dirs": top_entries,
        "seed": r_all,
        "wall_sec": round(wall_sec, 2),
        "metered_usd": round(m, 6),
        "conservative_usd": round(c, 6),
    }


def run_canary_gate(
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    item_ids: Sequence[str] = CANARY_ITEM_IDS,
    max_canary_usd: float = 1.25,
) -> dict[str, Any]:
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    spend_ledger = ModalSpendLedger(prestage_dir / DEFAULT_SPEND_LEDGER_REL)
    upload_ledger = RollingUploadLedger(study_root / DEFAULT_UPLOAD_LEDGER_NAME)
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    by_id = {str(it["id"]): it for it in manifest["items"]}
    batches: list[tuple[str, list[dict[str, Any]]]] = []
    for iid in item_ids:
        if iid not in by_id:
            raise KeyError(f"Canary item not found in manifest: {iid}")
        it = by_id[iid]
        batches.append((profile_for_item(it), [it]))

    rclone_b64 = _refresh_and_read_rclone_conf_b64(study_root)
    rt = _build_modal_runtime(rclone_b64)
    spent_before = spend_ledger.cumulative_conservative_usd()
    with rt["app"].run():
        rep = _run_spawn_batches(
            phase="canary",
            batches=batches,
            manifest_references=manifest["references"],
            workers=rt["workers"],
            spend_ledger=spend_ledger,
            upload_ledger=upload_ledger,
            max_consecutive_failures=2,
        )
    canary_cost = round(spend_ledger.cumulative_conservative_usd() - spent_before, 4)
    rep["canary_conservative_usd"] = canary_cost
    rep["calibrated_usd_per_gib"] = spend_ledger.calibrated_usd_per_gib()
    rep["canary_budget_ok"] = canary_cost <= max_canary_usd and rep["failed_batches"] == 0
    return rep


def run_modal_burst_waves(
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    waves: Sequence[str] = ("wave1", "wave2", "wave3", "wave4"),
    local_daemon_disjoint: bool = True,
) -> dict[str, Any]:
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    spend_ledger = ModalSpendLedger(prestage_dir / DEFAULT_SPEND_LEDGER_REL)
    spend_ledger.anchor_workspace_spend(query_live_workspace_spend_usd())
    upload_ledger = RollingUploadLedger(study_root / DEFAULT_UPLOAD_LEDGER_NAME)
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    remote_map = _fetch_host_remote_preindex(study_root)
    cands = select_modal_burst_candidates(
        manifest_path=manifest_path,
        cache_dir=study_root,
        pods=("P1", "P2", "P6a", "P6b"),
        remote_preindex_map=remote_map,
        upload_ledger=upload_ledger,
        local_daemon_disjoint=local_daemon_disjoint,
    )
    cal_rates = spend_ledger.calibrated_usd_per_gib()
    # Assemble full prioritized queue (36.0 planning ceiling) and enforce strict <= $26.50/$28.50 live in _run_spawn_batches
    wave_plan = plan_budget_bounded_waves(
        cands,
        max_budget_usd=36.0,
        spent_usd=spend_ledger.effective_spent_usd(),
        observed_usd_per_gib_by_profile=cal_rates,
    )

    wave_batches_map: dict[str, list[tuple[str, list[dict[str, Any]]]]] = {
        "wave1": [(profile_for_item(it), [it]) for it in wave_plan.wave1_umi_items],
        "wave2": [(profile_for_item(it), [it]) for it in wave_plan.wave2_p1_std_items],
        "wave3": [("bwa_standard", batch) for batch in wave_plan.wave3_p2_batches],
        "wave4": [(profile_for_item(it), [it]) for it in wave_plan.wave4_p6_wgs_items],
    }

    reports: dict[str, Any] = {}
    for wname in waves:
        spend_ledger.anchor_workspace_spend(query_live_workspace_spend_usd())
        w_batches = wave_batches_map.get(wname, [])
        if not w_batches:
            reports[wname] = {"phase": wname, "skipped": "no_pending_items"}
            continue
        if not spend_ledger.can_spawn(0.10, 0.0):
            reports[wname] = {"phase": wname, "skipped": "budget_cutoff_reached"}
            break
        # Refresh OAuth access_token before every wave so containers always start with a fresh 60m token
        rclone_b64 = _refresh_and_read_rclone_conf_b64(study_root)
        rt = _build_modal_runtime(rclone_b64)
        with rt["app"].run():
            w_rep = _run_spawn_batches(
                phase=wname,
                batches=w_batches,
                manifest_references=manifest["references"],
                workers=rt["workers"],
                spend_ledger=spend_ledger,
                upload_ledger=upload_ledger,
                max_consecutive_failures=3,
                usd_per_gib_by_profile=spend_ledger.calibrated_usd_per_gib(),
            )
        reports[wname] = w_rep
        if w_rep.get("failure_halted") or w_rep.get("budget_halted"):
            break

    live_end_usd = query_live_workspace_spend_usd()
    return {
        "waves": reports,
        "live_workspace_spend_usd": live_end_usd,
        "effective_spent_usd": spend_ledger.effective_spent_usd(),
        "cumulative_metered_usd": spend_ledger.cumulative_metered_usd(),
        "cumulative_conservative_usd": spend_ledger.cumulative_conservative_usd(),
        "cumulative_bytes_uploaded": spend_ledger.cumulative_bytes_uploaded(),
        "deferred_count": len(wave_plan.deferred_items),
    }


def pull_p1_under_compute_lock(
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    manifest_path: Path | str = DEFAULT_MANIFEST,
    item_ids: Sequence[str] | None = None,
    require_compute_lock: bool = True,
) -> dict[str, Any]:
    """Restore Modal-produced P1 CRAMs into local prestage/a1_cram under study_compute.lock + media QoS."""
    if not require_compute_lock and not item_ids:
        raise ValueError("require_compute_lock=False is only allowed when explicit disjoint item_ids are provided")
    study_root, _ = resolve_cache_paths(cache_dir)
    selected_items: list[dict[str, Any]] | None = None
    if item_ids:
        want = {str(x) for x in item_ids}
        manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
        selected_items = [it for it in manifest.get("items", []) if str(it.get("id")) in want]
        found = {str(it.get("id")) for it in selected_items}
        missing = sorted(want - found)
        if missing:
            raise KeyError(f"Requested pull-p1 item_ids not found in manifest: {missing}")
    lock_cm = SingleInstanceLock(study_root / "study_compute.lock") if require_compute_lock else contextlib.nullcontext()
    with lock_cm:
        return restore_pod_items_from_drive(
            pod_id="P1",
            items=selected_items,
            cache_dir=study_root,
            manifest_path=Path(manifest_path),
        )


def teardown_modal_resources(cache_dir: Path | str = DEFAULT_CACHE_DIR) -> dict[str, Any]:
    """Delete temporary modal_refs Volume after app.run() exit and verify 0 retained project volumes/secrets."""
    modal = _import_modal()
    modal.Volume.objects.delete(MODAL_VOL_NAME, allow_missing=True)
    vol_gone = False
    try:
        modal.Volume.from_name(MODAL_VOL_NAME).hydrate()
    except modal.exception.NotFoundError:
        vol_gone = True
    remaining_vols = [getattr(v, "name", str(v)) for v in modal.Volume.objects.list()]
    remaining_secrets = [
        getattr(s, "name", str(s))
        for s in modal.Secret.objects.list()
        if "vardictrust" in str(getattr(s, "name", str(s))).lower()
    ]
    _, prestage_dir = resolve_cache_paths(cache_dir)
    spend_ledger = ModalSpendLedger(prestage_dir / DEFAULT_SPEND_LEDGER_REL)
    return {
        "volume_deleted": vol_gone,
        "remaining_volumes": remaining_vols,
        "remaining_vardictrust_secrets": remaining_secrets,
        "live_workspace_spend_usd": query_live_workspace_spend_usd(),
        "cumulative_metered_usd": spend_ledger.cumulative_metered_usd(),
        "cumulative_conservative_usd": spend_ledger.cumulative_conservative_usd(),
        "cumulative_bytes_uploaded": spend_ledger.cumulative_bytes_uploaded(),
    }


def _cmd_plan(args: argparse.Namespace) -> int:
    study_root, prestage_dir = resolve_cache_paths(args.cache_dir)
    spend_ledger = ModalSpendLedger(prestage_dir / DEFAULT_SPEND_LEDGER_REL)
    upload_ledger = RollingUploadLedger(study_root / DEFAULT_UPLOAD_LEDGER_NAME)
    remote_map = {} if args.offline else _fetch_host_remote_preindex(study_root)
    cands = select_modal_burst_candidates(
        manifest_path=args.manifest,
        cache_dir=study_root,
        pods=tuple(p.strip() for p in args.pods.split(",") if p.strip()),
        remote_preindex_map=remote_map,
        upload_ledger=upload_ledger,
        local_daemon_disjoint=bool(args.local_daemon_disjoint),
    )
    wp = plan_budget_bounded_waves(
        cands,
        max_budget_usd=MAX_MODAL_BUDGET_USD,
        spent_usd=spend_ledger.cumulative_conservative_usd(),
        observed_usd_per_gib_by_profile=spend_ledger.calibrated_usd_per_gib(),
    )
    out = {
        "wave1_umi_count": len(wp.wave1_umi_items),
        "wave2_p1_std_count": len(wp.wave2_p1_std_items),
        "wave3_p2_batches": len(wp.wave3_p2_batches),
        "wave3_p2_items": sum(len(b) for b in wp.wave3_p2_batches),
        "wave4_p6_wgs_count": len(wp.wave4_p6_wgs_items),
        "deferred_count": len(wp.deferred_items),
        "spent_usd": wp.spent_usd,
        "projected_added_usd": wp.projected_added_usd,
        "projected_total_usd": wp.projected_total_usd,
        "projected_egress_gib": round(wp.projected_egress_bytes / float(1024**3), 2),
        "drive_24h_remaining_gib": round(upload_ledger.remaining_bytes() / float(1024**3), 2),
    }
    print(json.dumps(out, indent=2))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Budget-governed Modal Plane-0 Cloud Burst Orchestrator")
    sub = p.add_subparsers(dest="subcmd", required=True)

    sp_plan = sub.add_parser("plan")
    sp_plan.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    sp_plan.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    sp_plan.add_argument("--pods", default="P1,P2,P6a,P6b")
    sp_plan.add_argument("--local-daemon-disjoint", action="store_true")
    sp_plan.add_argument("--offline", action="store_true")

    for name in ("micro-smoke", "setup-refs", "teardown"):
        sp = sub.add_parser(name)
        sp.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))

    sp_can = sub.add_parser("canary")
    sp_can.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    sp_can.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    sp_can.add_argument("--item-ids", default=",".join(CANARY_ITEM_IDS))

    sp_run = sub.add_parser("run-waves")
    sp_run.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    sp_run.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    sp_run.add_argument("--waves", default="wave1,wave2,wave3,wave4")
    sp_run.add_argument("--local-daemon-disjoint", action=argparse.BooleanOptionalAction, default=True)

    sp_pull = sub.add_parser("pull-p1")
    sp_pull.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    sp_pull.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    sp_pull.add_argument("--item-ids", default="")
    sp_pull.add_argument("--no-compute-lock", dest="require_compute_lock", action="store_false", default=True)

    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.subcmd == "plan":
        return _cmd_plan(args)
    if args.subcmd == "micro-smoke":
        print(json.dumps(run_micro_smoke(args.cache_dir), indent=2))
        return 0
    if args.subcmd == "setup-refs":
        print(json.dumps(seed_modal_refs_volume(args.cache_dir), indent=2))
        return 0
    if args.subcmd == "canary":
        ids = [x.strip() for x in args.item_ids.split(",") if x.strip()]
        rep = run_canary_gate(cache_dir=args.cache_dir, manifest_path=args.manifest, item_ids=ids)
        print(json.dumps(rep, indent=2))
        return 0 if rep.get("canary_budget_ok") else 1
    if args.subcmd == "run-waves":
        wlist = [x.strip() for x in args.waves.split(",") if x.strip()]
        rep = run_modal_burst_waves(
            cache_dir=args.cache_dir,
            manifest_path=args.manifest,
            waves=wlist,
            local_daemon_disjoint=bool(args.local_daemon_disjoint),
        )
        print(json.dumps(rep, indent=2))
        return 0
    if args.subcmd == "pull-p1":
        ids = [x.strip() for x in args.item_ids.split(",") if x.strip()] or None
        rep = pull_p1_under_compute_lock(
            cache_dir=args.cache_dir,
            manifest_path=args.manifest,
            item_ids=ids,
            require_compute_lock=bool(args.require_compute_lock),
        )
        print(json.dumps(rep, indent=2))
        return 0 if rep.get("ok") else 1
    if args.subcmd == "teardown":
        rep = teardown_modal_resources(args.cache_dir)
        print(json.dumps(rep, indent=2))
        return 0 if rep.get("volume_deleted") else 1
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
