#!/usr/bin/env python3
"""Full-autosome Unseen SoC (DeepSomatic:1.11.0-gpu + ClairS:v0.4.1) worker for GCP Spot L4.

Executes the 3 Hs578T (P7) tumor-normal pairs pulling directly from Google Drive ($0.00):
  1. w16_soc_hs578t_hifi (HPC-8)
  2. w15_soc_hs578t_ilmn (C03-D4)
  3. w17_soc_hs578t_ont  (HPC-9; waits up to 3h if HPC-9b Tumor ONT is still draining from OCI)

Outputs match oci_colocated_orchestrator.py contracts:
  - <CACHE>/runs/v1.3.x-baseline/soc/<ds_id>/<item_id>.<arm_id>.vcf.gz (+.tbi)
  - <CACHE>/runs/v1.3.x-baseline/stats/<ds_id>/<item_id>.<arm_id>.stats.json
Each completed tool uploads immediately to Google Drive. After ALL_DONE, syncs status JSON
to Drive and calls `sudo poweroff` so the Spot L4 GPU never idles.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

CACHE_DIR = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
LOGS_DIR = Path("/mnt/media_backups/logs")
STATUS_PATH = LOGS_DIR / "gcp_soc_status.json"
SCRATCH_DIR = Path("/scratch")
RCLONE_CONF = "/run/vardictrust-rclone/rclone.conf"
GDRIVE_ROOT = "vardictrust_gdrive:clinical-v2-study"
GCS_STAGE_REMOTE = "gcs_stage:vardictrust-study-stage-us-west1"
ENGINE_TAG = "v1.3.x-baseline-markdup"

AUTOSOMES_SPACED = " ".join(f"chr{i}" for i in range(1, 23))
AUTOSOMES_CSV = ",".join(f"chr{i}" for i in range(1, 23))
DEEPSOMATIC_REGION_CHUNKS: tuple[tuple[str, str], ...] = (
    ("c01_chr1", "chr1"),
    ("c02_chr2", "chr2"),
    ("c03_chr3", "chr3"),
    ("c04_chr4", "chr4"),
    ("c05_chr5_6", "chr5 chr6"),
    ("c06_chr7_8", "chr7 chr8"),
    ("c07_chr9_10", "chr9 chr10"),
    ("c08_chr11_12", "chr11 chr12"),
    ("c09_chr13_15", "chr13 chr14 chr15"),
    ("c10_chr16_18", "chr16 chr17 chr18"),
    ("c11_chr19_22", "chr19 chr20 chr21 chr22"),
)

DS_IMAGE = "google/deepsomatic:1.11.0-gpu"
CS_IMAGE = "hkubal/clairs:v0.4.1"
THREADS = os.cpu_count() or 16

REF_DIR = CACHE_DIR / "prestage/static/ref"
REF_FA = REF_DIR / "GRCh38.d1.vd1.fa"
REF_FILES = (
    "GRCh38.d1.vd1.fa",
    "GRCh38.d1.vd1.fa.fai",
    "GRCh38.d1.vd1.fa.dict",
)

PAIRS: list[dict[str, Any]] = [
    {
        "worker_id": "w16_soc_hs578t_hifi",
        "ds_id": "HPC-8",
        "item_id": "P7_HPC8a_Hs578_Tumor_HiFi_vs_P7_HPC8a_Hs578_Normal_HiFi",
        "pod": "P7",
        "tumor_cram": "HPC-8a_Hs578_Tumor_HiFi.cram",
        "normal_cram": "HPC-8a_Hs578_Normal_HiFi.cram",
        "ds_model": "PACBIO",
        "cs_platform": "hifi_revio",
        "min_tumor_bytes": 27000000000,
        "min_normal_bytes": 7000000000,
    },
    {
        "worker_id": "w15_soc_hs578t_ilmn",
        "ds_id": "C03-D4",
        "item_id": "P7_C03D4_Hs578_Tumor_Illumina_vs_P7_C03D4_Hs578_Normal_Illumina",
        "pod": "P7",
        "tumor_cram": "C03-D4_Hs578_Tumor_Illumina.cram",
        "normal_cram": "C03-D4_Hs578_Normal_Illumina.cram",
        "ds_model": "WGS",
        "cs_platform": "ilmn",
        "min_tumor_bytes": 85000000000,
        "min_normal_bytes": 15000000000,
    },
    {
        "worker_id": "w17_soc_hs578t_ont",
        "ds_id": "HPC-9",
        "item_id": "P7_HPC9b_Hs578_Tumor_ONT_vs_P7_HPC9b_Hs578_Normal_ONT",
        "pod": "P7",
        "tumor_cram": "HPC-9b_Hs578_Tumor_ONT.cram",
        "normal_cram": "HPC-9b_Hs578_Normal_ONT.cram",
        "ds_model": "ONT",
        "cs_platform": "ont_r10_dorado_sup_5khz",
        "min_tumor_bytes": 134000000000,
        "min_normal_bytes": 84000000000,
        "wait_for_drive_sec": 3 * 3600,
    },
    {
        "worker_id": "w12_soc_colo829_ilmn",
        "ds_id": "C03-D3",
        "item_id": "P6_C03D3_COLO829T_ERR2752450_vs_P6_C03D3_COLO829R_ERR2752449",
        "pod": "P6",
        "tumor_cram": "C03-D3_COLO829T_ERR2752450.cram",
        "normal_cram": "C03-D3_COLO829R_ERR2752449.cram",
        "ds_model": "WGS",
        "cs_platform": "ilmn",
        "min_tumor_bytes": 60_000_000_000,
        "min_normal_bytes": 20_000_000_000,
        "wait_for_drive_sec": 6 * 3600,
    },
    {
        "worker_id": "w13_soc_colo829_hifi",
        "ds_id": "C15-D4",
        "item_id": "P6_C15D4_COLO829_Revio_HiFi_T_vs_P6_C15D4_COLO829_Revio_HiFi_N",
        "pod": "P6",
        "tumor_cram": "C15-D4_COLO829_Revio_HiFi_T.cram",
        "normal_cram": "C15-D4_COLO829_Revio_HiFi_N.cram",
        "ds_model": "PACBIO",
        "cs_platform": "hifi_revio",
        "min_tumor_bytes": 35_000_000_000,
        "min_normal_bytes": 35_000_000_000,
        "wait_for_drive_sec": 6 * 3600,
    },
    {
        "worker_id": "w14_soc_colo829_ont",
        "ds_id": "C16-D4",
        "item_id": "P6_C16D4_COLO829_ONT_SUP_T_PAU59949_vs_P6_C16D4_COLO829_ONT_SUP_N_PAU59807",
        "pod": "P6",
        "tumor_cram": "C16-D4_COLO829_ONT_SUP_T_PAU59949.cram",
        "normal_cram": "C16-D4_COLO829_ONT_SUP_N_PAU59807.cram",
        "ds_model": "ONT",
        "cs_platform": "ont_r10_dorado_sup_5khz",
        "min_tumor_bytes": 60_000_000_000,
        "min_normal_bytes": 75_000_000_000,
        "wait_for_drive_sec": 6 * 3600,
    },
]
DEFAULT_PAIR_IDS: tuple[str, ...] = (
    "w16_soc_hs578t_hifi",
    "w15_soc_hs578t_ilmn",
    "w17_soc_hs578t_ont",
)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def log(msg: str) -> None:
    print(f"[{utc_now()}] {msg}", flush=True)


def write_status(state: dict[str, Any]) -> None:
    state["updated_utc"] = utc_now()
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    tmp = STATUS_PATH.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(state, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, STATUS_PATH)


def atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def run_cmd(cmd: list[str], *, check: bool = True, stream: bool = False) -> subprocess.CompletedProcess[str]:
    log(f"RUN: {' '.join(cmd)}")
    if stream:
        proc = subprocess.run(cmd, text=True, check=False)
        if check and proc.returncode != 0:
            raise RuntimeError(f"Command failed (rc={proc.returncode}): {' '.join(cmd)}")
        return proc
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if check and proc.returncode != 0:
        err = (proc.stderr or proc.stdout or "")[-800:]
        raise RuntimeError(f"Command failed (rc={proc.returncode}): {' '.join(cmd)} | {err}")
    return proc


def rclone_remote_size(remote_path: str) -> int | None:
    proc = run_cmd(["rclone", "--config", RCLONE_CONF, "lsjson", remote_path], check=False)
    if proc.returncode != 0 or not proc.stdout.strip():
        return None
    try:
        items = json.loads(proc.stdout)
        if isinstance(items, list) and len(items) == 1 and not items[0].get("IsDir"):
            return int(items[0].get("Size", -1))
    except (ValueError, KeyError, TypeError):
        return None
    return None


def tool_done_on_drive(ds_id: str, item_id: str, arm_id: str) -> bool:
    vcf_r = f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/soc/{ds_id}/{item_id}.{arm_id}.vcf.gz"
    tbi_r = f"{vcf_r}.tbi"
    st_r = f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/stats/{ds_id}/{item_id}.{arm_id}.stats.json"
    s_v = rclone_remote_size(vcf_r)
    s_t = rclone_remote_size(tbi_r)
    s_s = rclone_remote_size(st_r)
    return bool(s_v and s_v > 0 and s_t and s_t > 0 and s_s and s_s > 2)


def tool_done_locally(soc_out: Path, stats_out: Path) -> bool:
    tbi_out = Path(f"{soc_out}.tbi")
    return (
        soc_out.is_file()
        and soc_out.stat().st_size > 0
        and tbi_out.is_file()
        and tbi_out.stat().st_size > 0
        and stats_out.is_file()
        and stats_out.stat().st_size > 2
    )


def stage_reference(state: dict[str, Any]) -> None:
    state["stage"] = "STAGE_REF"
    write_status(state)
    REF_DIR.mkdir(parents=True, exist_ok=True)
    for fname in REF_FILES:
        dst = REF_DIR / fname
        if dst.is_file() and dst.stat().st_size > 0:
            log(f"REF exists: {dst} ({dst.stat().st_size} bytes)")
            continue
        run_cmd(
            [
                "rclone",
                "--config",
                RCLONE_CONF,
                "copyto",
                "--drive-chunk-size",
                "64M",
                "--multi-thread-streams",
                "8",
                f"{GDRIVE_ROOT}/prestage/static/ref/{fname}",
                str(dst),
            ],
            stream=True,
        )
    if not (REF_FA.is_file() and Path(f"{REF_FA}.fai").is_file()):
        raise RuntimeError("Reference GRCh38.d1.vd1.fa or .fai missing after staging")


def gcs_stage_configured() -> bool:
    try:
        return "[gcs_stage]" in Path(RCLONE_CONF).read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return False


def _resolve_remote_source(
    pair: dict[str, Any],
    fname: str,
    *,
    require_markdup_ilmn: bool = True,
) -> tuple[str | None, int | None]:
    """Resolve GCS-first then Drive remote path.

    For Illumina WGS pairs when require_markdup_ilmn=True, strictly checks
    `prestage_markdup/pods/{pod}/{fname}` (never raw `prestage/`).
    """
    pod = pair["pod"]
    is_ilmn = pair.get("ds_model") == "WGS"
    rel_prefix = (
        f"prestage_markdup/pods/{pod}/{fname}"
        if (is_ilmn and require_markdup_ilmn)
        else f"prestage/pods/{pod}/{fname}"
    )
    candidates: list[str] = []
    if gcs_stage_configured():
        candidates.append(f"{GCS_STAGE_REMOTE}/{rel_prefix}")
    candidates.append(f"{GDRIVE_ROOT}/{rel_prefix}")
    for rpath in candidates:
        sz = rclone_remote_size(rpath)
        if sz is not None:
            return rpath, sz
    return None, None


def wait_for_pair_on_drive(
    pair: dict[str, Any],
    state: dict[str, Any],
    *,
    require_markdup_ilmn: bool = True,
) -> None:
    wait_budget = int(pair.get("wait_for_drive_sec", 0))
    deadline = time.time() + wait_budget
    pod = pair["pod"]
    src_label = (
        f"prestage_markdup/pods/{pod}"
        if (pair.get("ds_model") == "WGS" and require_markdup_ilmn)
        else f"prestage/pods/{pod}"
    )
    checks = [
        (pair["tumor_cram"], int(pair["min_tumor_bytes"])),
        (f"{pair['tumor_cram']}.crai", 1000),
        (pair["normal_cram"], int(pair["min_normal_bytes"])),
        (f"{pair['normal_cram']}.crai", 1000),
    ]
    while True:
        missing = []
        for fname, min_sz in checks:
            _rpath, sz = _resolve_remote_source(pair, fname, require_markdup_ilmn=require_markdup_ilmn)
            if sz is None or sz < min_sz:
                missing.append(f"{src_label}/{fname} (got={sz}, need>={min_sz})")
        if not missing:
            log(f"All remote inputs verified ready for {pair['worker_id']} ({src_label})")
            return
        if time.time() >= deadline:
            raise RuntimeError(f"Remote inputs not ready before deadline for {pair['worker_id']}: {missing}")
        state["stage"] = f"WAIT_REMOTE:{pair['worker_id']}"
        state["detail"] = "; ".join(missing)
        write_status(state)
        log(f"Waiting 300s for remote inputs of {pair['worker_id']}: {missing}")
        time.sleep(300)


def pull_pair_crams(
    pair: dict[str, Any],
    state: dict[str, Any],
    *,
    require_markdup_ilmn: bool = True,
) -> tuple[Path, Path]:
    state["stage"] = f"PULL_CRAMS:{pair['worker_id']}"
    state["detail"] = ""
    write_status(state)
    pod_dir = CACHE_DIR / "prestage/pods" / pair["pod"]
    pod_dir.mkdir(parents=True, exist_ok=True)
    fnames = [
        pair["tumor_cram"],
        f"{pair['tumor_cram']}.crai",
        pair["normal_cram"],
        f"{pair['normal_cram']}.crai",
    ]
    for fname in fnames:
        dst = pod_dir / fname
        min_sz = (
            int(pair["min_tumor_bytes"])
            if fname == pair["tumor_cram"]
            else int(pair["min_normal_bytes"])
            if fname == pair["normal_cram"]
            else 1000
        )
        if dst.is_file() and dst.stat().st_size >= min_sz:
            log(f"CRAM/CRAI already local: {dst} ({dst.stat().st_size} bytes)")
            continue
        rpath, _sz = _resolve_remote_source(pair, fname, require_markdup_ilmn=require_markdup_ilmn)
        if rpath is None:
            raise RuntimeError(f"Remote source vanished for {pair['worker_id']}/{fname}")
        t0 = time.time()
        cmd = [
            "rclone",
            "--config",
            RCLONE_CONF,
            "copyto",
            "--multi-thread-streams",
            "8",
            "--buffer-size",
            "64M",
            "--stats",
            "30s",
            "--stats-one-line",
        ]
        if rpath.startswith(f"{GDRIVE_ROOT}/"):
            cmd.extend(["--drive-chunk-size", "64M"])
        cmd.extend([rpath, str(dst)])
        run_cmd(cmd, stream=True)
        dt = max(0.01, time.time() - t0)
        sz = dst.stat().st_size
        log(f"Pulled {rpath} -> {fname}: {sz / 1e9:.2f} GB in {dt:.1f}s ({sz / 1e6 / dt:.1f} MB/s)")
    return pod_dir / pair["tumor_cram"], pod_dir / pair["normal_cram"]


def upload_tool_outputs(ds_id: str, soc_out: Path, stats_out: Path, state: dict[str, Any], label: str) -> None:
    state["stage"] = f"UPLOAD_DRIVE:{label}"
    write_status(state)
    tbi_out = Path(f"{soc_out}.tbi")
    run_cmd(
        [
            "rclone",
            "--config",
            RCLONE_CONF,
            "copyto",
            str(soc_out),
            f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/soc/{ds_id}/{soc_out.name}",
        ],
        stream=True,
    )
    run_cmd(
        [
            "rclone",
            "--config",
            RCLONE_CONF,
            "copyto",
            str(tbi_out),
            f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/soc/{ds_id}/{tbi_out.name}",
        ],
        stream=True,
    )
    run_cmd(
        [
            "rclone",
            "--config",
            RCLONE_CONF,
            "copyto",
            str(stats_out),
            f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/stats/{ds_id}/{stats_out.name}",
        ],
        stream=True,
    )
    log(f"Uploaded {label} outputs + .tbi + .stats.json to Drive")


def verify_nonempty_vcf(vcf_path: Path, label: str) -> tuple[int, int]:
    total_variants = 0
    pass_variants = 0
    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            total_variants += 1
            parts = line.split("\t", 7)
            if len(parts) >= 7 and parts[6] == "PASS":
                pass_variants += 1
    if total_variants <= 0 or pass_variants <= 0:
        raise RuntimeError(
            f"Empty/invalid VCF for {label}: total={total_variants}, pass={pass_variants} ({vcf_path})"
        )
    log(f"Verified VCF {label}: total_variants={total_variants}, pass_variants={pass_variants}")
    return total_variants, pass_variants


def cram_to_autosome_bam(cram_path: Path, bam_path: Path, state: dict[str, Any], label: str) -> int:
    autosomes = [f"chr{i}" for i in range(1, 23)]
    autosome_set = set(autosomes)
    bai_path = Path(f"{bam_path}.bai")
    if bam_path.is_file() and bai_path.is_file() and bam_path.stat().st_size > 1_000_000:
        idx_proc = run_cmd(["samtools", "idxstats", str(bam_path)], check=False)
        if idx_proc.returncode == 0:
            mapped_reads = 0
            for line in idx_proc.stdout.splitlines():
                cols = line.split("\t")
                if len(cols) >= 3 and cols[0] in autosome_set:
                    mapped_reads += int(cols[2])
            if mapped_reads > 0:
                bam_gb = bam_path.stat().st_size / 1e9
                log(f"REUSE existing BAM for {label}: {bam_path} ({bam_gb:.2f} GB, mapped_reads={mapped_reads})")
                return mapped_reads

    bam_path.parent.mkdir(parents=True, exist_ok=True)
    state["detail"] = f"converting {label}: {cram_path.name} -> {bam_path}"
    write_status(state)
    t0 = time.time()
    run_cmd(
        [
            "samtools",
            "view",
            "-@",
            str(THREADS),
            "-T",
            str(REF_FA),
            "-b",
            "--output-fmt-option",
            "level=4",
            "-o",
            str(bam_path),
            str(cram_path),
            *autosomes,
        ],
        stream=True,
    )
    run_cmd(["samtools", "index", "-@", str(THREADS), str(bam_path)], stream=True)
    idx_proc = run_cmd(["samtools", "idxstats", str(bam_path)])
    mapped_reads = 0
    for line in idx_proc.stdout.splitlines():
        cols = line.split("\t")
        if len(cols) >= 3 and cols[0] in autosome_set:
            mapped_reads += int(cols[2])
    if mapped_reads <= 0:
        raise RuntimeError(f"Zero mapped autosome reads after CRAM->BAM conversion for {label}: {bam_path}")
    dt = max(0.01, time.time() - t0)
    bam_gb = bam_path.stat().st_size / 1e9
    log(f"Converted {label} -> {bam_path} ({bam_gb:.2f} GB, mapped_reads={mapped_reads}, {dt:.1f}s)")
    return mapped_reads


def finalize_index(vcf_path: Path) -> None:
    tbi_path = Path(f"{vcf_path}.tbi")
    if not (tbi_path.is_file() and tbi_path.stat().st_size > 0):
        run_cmd(["tabix", "-p", "vcf", "-f", str(vcf_path)])
    if not (vcf_path.is_file() and vcf_path.stat().st_size > 0 and tbi_path.is_file() and tbi_path.stat().st_size > 0):
        raise RuntimeError(f"Missing non-empty VCF or TBI after indexing: {vcf_path}")


def wait_for_local_sentinel_crams(pair: dict[str, Any], sentinel_path: Path, state: dict[str, Any], wait_sec: int = 6 * 3600) -> tuple[Path, Path]:
    deadline = time.time() + wait_sec
    pod_dir = CACHE_DIR / "prestage/pods" / pair["pod"]
    t_cram = pod_dir / pair["tumor_cram"]
    n_cram = pod_dir / pair["normal_cram"]
    t_crai = Path(f"{t_cram}.crai")
    n_crai = Path(f"{n_cram}.crai")
    while True:
        if sentinel_path.is_file():
            missing = []
            for p, min_sz in (
                (t_cram, int(pair["min_tumor_bytes"])),
                (t_crai, 1000),
                (n_cram, int(pair["min_normal_bytes"])),
                (n_crai, 1000),
            ):
                if not p.is_file() or p.stat().st_size < min_sz:
                    got = p.stat().st_size if p.is_file() else None
                    missing.append(f"{p.name} (got={got}, need>={min_sz})")
            if not missing:
                log(f"Local sentinel & CRAMs verified ready for {pair['worker_id']}: {sentinel_path}")
                return t_cram, n_cram
            raise RuntimeError(f"Sentinel present ({sentinel_path}) but local CRAMs invalid: {missing}")
        if time.time() >= deadline:
            raise RuntimeError(f"Timed out waiting for local sentinel {sentinel_path} for {pair['worker_id']}")
        state["stage"] = f"WAIT_LOCAL_SENTINEL:{pair['worker_id']}"
        state["detail"] = str(sentinel_path)
        write_status(state)
        log(f"Waiting 60s for local sentinel {sentinel_path} ({pair['worker_id']})")
        time.sleep(60)


def _chunk_vcf_valid(vcf_p: Path) -> bool:
    tbi_p = Path(f"{vcf_p}.tbi")
    if not (vcf_p.is_file() and vcf_p.stat().st_size > 100 and tbi_p.is_file() and tbi_p.stat().st_size > 0):
        return False
    saw_header = False
    try:
        with gzip.open(vcf_p, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#CHROM\tPOS\t"):
                    saw_header = True
    except (OSError, EOFError):
        return False
    return saw_header


def run_deepsomatic(
    pair: dict[str, Any],
    tumor_cram: Path,
    normal_cram: Path,
    state: dict[str, Any],
    *,
    force: bool = False,
) -> None:
    wid = pair["worker_id"]
    ds_id = pair["ds_id"]
    item_id = pair["item_id"]
    arm_id = "Arm_SoC_deepsomatic"
    soc_out = CACHE_DIR / f"runs/{ENGINE_TAG}/soc/{ds_id}/{item_id}.{arm_id}.vcf.gz"
    stats_out = CACHE_DIR / f"runs/{ENGINE_TAG}/stats/{ds_id}/{item_id}.{arm_id}.stats.json"
    soc_out.parent.mkdir(parents=True, exist_ok=True)
    stats_out.parent.mkdir(parents=True, exist_ok=True)

    if not force and tool_done_locally(soc_out, stats_out):
        verify_nonempty_vcf(soc_out, f"{wid}:{arm_id}")
        upload_tool_outputs(ds_id, soc_out, stats_out, state, f"{wid}:ds")
        state["completed_tools"].append(f"{wid}:{arm_id}")
        return

    # Persistent checkpoint directory + GCS mirror (`ds_shards/`, untouched by relay)
    # so Spot preemption or zone switch loses at most 1 chunk.
    shard_dir = soc_out.parent / f".ds_shards_{item_id}"
    gcs_shard_prefix = f"{GCS_STAGE_REMOTE}/ds_shards/{item_id}"
    meta = {
        "item_id": item_id,
        "ds_model": pair["ds_model"],
        "image": DS_IMAGE,
        "tumor_bytes": tumor_cram.stat().st_size,
        "normal_bytes": normal_cram.stat().st_size,
        "chunks": [k for k, _ in DEEPSOMATIC_REGION_CHUNKS],
    }
    meta_path = shard_dir / "shard_meta.json"
    if shard_dir.exists():
        existing_meta: dict[str, Any] | None = None
        if meta_path.is_file():
            try:
                existing_meta = json.loads(meta_path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                existing_meta = None
        if existing_meta != meta:
            log(f"DS_SHARD_META_MISMATCH {wid}: purging {shard_dir}")
            shutil.rmtree(shard_dir, ignore_errors=True)
    shard_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(shard_dir, 0o777)
    if not meta_path.is_file():
        atomic_write_json(meta_path, meta)

    use_gcs_shards = gcs_stage_configured()
    if use_gcs_shards:
        rem_meta_proc = run_cmd(
            ["rclone", "--config", RCLONE_CONF, "cat", f"{gcs_shard_prefix}/shard_meta.json"],
            check=False,
        )
        rem_meta: dict[str, Any] | None = None
        if rem_meta_proc.returncode == 0 and rem_meta_proc.stdout.strip():
            try:
                rem_meta = json.loads(rem_meta_proc.stdout)
            except ValueError:
                rem_meta = None
        if rem_meta == meta:
            log(f"DS_SHARD_GCS_RESTORE {wid} <- {gcs_shard_prefix}")
            run_cmd(
                [
                    "rclone", "--config", RCLONE_CONF, "copy",
                    "--transfers=8",
                    "--include", "*.vcf.gz",
                    "--include", "*.vcf.gz.tbi",
                    f"{gcs_shard_prefix}/",
                    f"{shard_dir}/",
                ],
                check=True,
                stream=True,
            )
        else:
            if rem_meta_proc.returncode == 0 and rem_meta_proc.stdout.strip():
                log(f"DS_SHARD_GCS_MISMATCH {wid}: purging {gcs_shard_prefix}")
                run_cmd(["rclone", "--config", RCLONE_CONF, "purge", gcs_shard_prefix], check=False)
            run_cmd(
                ["rclone", "--config", RCLONE_CONF, "copyto", str(meta_path), f"{gcs_shard_prefix}/shard_meta.json"],
                check=True,
            )

    uid_gid = f"{os.getuid()}:{os.getgid()}"
    t0 = time.time()
    chunk_vcfs: list[Path] = []
    for idx, (chunk_id, regions_str) in enumerate(DEEPSOMATIC_REGION_CHUNKS, start=1):
        chunk_vcf = shard_dir / f"{chunk_id}.vcf.gz"
        chunk_tbi = Path(f"{chunk_vcf}.tbi")
        chunk_vcfs.append(chunk_vcf)
        if _chunk_vcf_valid(chunk_vcf):
            log(f"DS_CHUNK_RESUME_SKIP {wid} {chunk_id} ({idx}/{len(DEEPSOMATIC_REGION_CHUNKS)})")
            continue

        work_dir = SCRATCH_DIR / f"ds_{wid}_{chunk_id}"
        shutil.rmtree(work_dir, ignore_errors=True)
        work_dir.mkdir(parents=True, exist_ok=True)
        os.chmod(work_dir, 0o777)

        tmp_vcf = shard_dir / f"{chunk_id}.tmp.vcf.gz"
        tmp_tbi = Path(f"{tmp_vcf}.tbi")
        tmp_vcf.unlink(missing_ok=True)
        tmp_tbi.unlink(missing_ok=True)

        state["stage"] = f"RUN_DEEPSOMATIC:{wid}"
        state["detail"] = f"model_type={pair['ds_model']} num_shards={THREADS} chunk={chunk_id} ({idx}/{len(DEEPSOMATIC_REGION_CHUNKS)}) regions={regions_str}"
        write_status(state)

        tc = time.time()
        try:
            run_cmd(
                [
                    "sudo",
                    "docker",
                    "run",
                    "--rm",
                    "--ulimit",
                    "nofile=65536:65536",
                    "--runtime=nvidia",
                    "-e",
                    "NVIDIA_VISIBLE_DEVICES=all",
                    "-e",
                    "NVIDIA_DRIVER_CAPABILITIES=compute,utility",
                    "--user",
                    uid_gid,
                    "-v",
                    "/mnt/media_backups:/mnt/media_backups",
                    "-v",
                    "/scratch:/scratch",
                    DS_IMAGE,
                    "run_deepsomatic",
                    f"--model_type={pair['ds_model']}",
                    f"--ref={REF_FA}",
                    f"--reads_tumor={tumor_cram}",
                    f"--reads_normal={normal_cram}",
                    f"--sample_name_tumor={ds_id}_TUMOR",
                    f"--sample_name_normal={ds_id}_NORMAL",
                    f"--output_vcf={tmp_vcf}",
                    f"--num_shards={THREADS}",
                    f"--intermediate_results_dir={work_dir}",
                    "--regions",
                    regions_str,
                ],
                stream=True,
            )
            finalize_index(tmp_vcf)
            os.replace(tmp_tbi, chunk_tbi)
            os.replace(tmp_vcf, chunk_vcf)
            if not _chunk_vcf_valid(chunk_vcf):
                raise RuntimeError(f"DeepSomatic chunk failed validation: {chunk_vcf}")
            if use_gcs_shards:
                run_cmd(
                    ["rclone", "--config", RCLONE_CONF, "copyto", str(chunk_vcf), f"{gcs_shard_prefix}/{chunk_vcf.name}"],
                    check=True,
                )
                run_cmd(
                    ["rclone", "--config", RCLONE_CONF, "copyto", str(chunk_tbi), f"{gcs_shard_prefix}/{chunk_tbi.name}"],
                    check=True,
                )
                log(f"DS_CHUNK_GCS_BAK {wid} {chunk_id}")
            log(f"DS_CHUNK_DONE {wid} {chunk_id} ({idx}/{len(DEEPSOMATIC_REGION_CHUNKS)}) in {time.time() - tc:.1f}s")
        finally:
            shutil.rmtree(work_dir, ignore_errors=True)

    tmp_soc_out = Path(f"{soc_out}.concat_tmp.vcf.gz")
    tmp_soc_tbi = Path(f"{tmp_soc_out}.tbi")
    tmp_soc_out.unlink(missing_ok=True)
    tmp_soc_tbi.unlink(missing_ok=True)
    run_cmd(["bcftools", "concat", "-O", "z", "-o", str(tmp_soc_out), *[str(p) for p in chunk_vcfs]], stream=True)
    run_cmd(["tabix", "-p", "vcf", "-f", str(tmp_soc_out)])
    os.replace(tmp_soc_tbi, Path(f"{soc_out}.tbi"))
    os.replace(tmp_soc_out, soc_out)

    wall = round(time.time() - t0, 3)
    total_variants, pass_variants = verify_nonempty_vcf(soc_out, f"{wid}:{arm_id}")
    atomic_write_json(
        stats_out,
        {
            "arm_id": arm_id,
            "dataset_id": ds_id,
            "item_id": item_id,
            "mode": "soc_unseen_gcp_gpu",
            "image": DS_IMAGE,
            "model_type_or_platform": pair["ds_model"],
            "regions": "chr1..chr22",
            "region_chunks": len(DEEPSOMATIC_REGION_CHUNKS),
            "wall_seconds": wall,
            "total_variants": total_variants,
            "pass_variants": pass_variants,
            "exceptions_caught": 0,
            "gpu": "nvidia-l4",
            "host_machine_type": "g2-standard-16",
        },
    )
    upload_tool_outputs(ds_id, soc_out, stats_out, state, f"{wid}:ds")
    shutil.rmtree(shard_dir, ignore_errors=True)
    if use_gcs_shards:
        run_cmd(["rclone", "--config", RCLONE_CONF, "purge", gcs_shard_prefix], check=False)
    state["completed_tools"].append(f"{wid}:{arm_id}")
    state["timings_sec"][f"{wid}:{arm_id}"] = wall
    write_status(state)


def run_clairs(
    pair: dict[str, Any],
    tumor_cram: Path,
    normal_cram: Path,
    state: dict[str, Any],
    *,
    resume_skip_steps: str = "",
    host_machine_type: str = "g2-standard-16",
    gpu_label: str = "nvidia-l4",
    force: bool = False,
) -> None:
    wid = pair["worker_id"]
    ds_id = pair["ds_id"]
    item_id = pair["item_id"]
    arm_id = "Arm_SoC_clairs"
    soc_out = CACHE_DIR / f"runs/{ENGINE_TAG}/soc/{ds_id}/{item_id}.{arm_id}.vcf.gz"
    stats_out = CACHE_DIR / f"runs/{ENGINE_TAG}/stats/{ds_id}/{item_id}.{arm_id}.stats.json"
    soc_out.parent.mkdir(parents=True, exist_ok=True)
    stats_out.parent.mkdir(parents=True, exist_ok=True)

    if not force and tool_done_locally(soc_out, stats_out):
        verify_nonempty_vcf(soc_out, f"{wid}:{arm_id}")
        upload_tool_outputs(ds_id, soc_out, stats_out, state, f"{wid}:cs")
        state["completed_tools"].append(f"{wid}:{arm_id}")
        return

    work_dir = SCRATCH_DIR / f"cs_{wid}"
    tumor_bam_dir = SCRATCH_DIR / f"cs_bam_{wid}"
    normal_bam_dir = Path("/mnt/media_backups") / f"tmp_cs_bam_{wid}"
    tumor_bam = tumor_bam_dir / "tumor.bam"
    normal_bam = normal_bam_dir / "normal.bam"

    skip_steps_args: list[str] = []
    if resume_skip_steps and (work_dir / "tmp/clair3_output/phased_output").is_dir():
        cand_dir = work_dir / "tmp/candidates"
        if cand_dir.is_dir():
            for child in cand_dir.iterdir():
                if child.is_dir():
                    shutil.rmtree(child, ignore_errors=True)
                else:
                    child.unlink(missing_ok=True)
        log(f"RESUME-CLAIRS {wid} using existing {work_dir} with --skip_steps {resume_skip_steps}")
        skip_steps_args = ["--skip_steps", resume_skip_steps]
    else:
        shutil.rmtree(work_dir, ignore_errors=True)
        work_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(work_dir, 0o777)

    uid_gid = f"{os.getuid()}:{os.getgid()}"
    clairs_ok = False
    try:
        state["stage"] = f"CRAM_TO_BAM:{wid}"
        write_status(state)
        cram_to_autosome_bam(normal_cram, normal_bam, state, f"{wid}:normal")
        cram_to_autosome_bam(tumor_cram, tumor_bam, state, f"{wid}:tumor")

        state["stage"] = f"RUN_CLAIRS:{wid}"
        state["detail"] = f"platform={pair['cs_platform']} threads={THREADS}" + (
            f" skip_steps={resume_skip_steps}" if skip_steps_args else ""
        )
        write_status(state)

        t0 = time.time()
        run_cmd(
            [
                "sudo",
                "docker",
                "run",
                "--rm",
                "--ulimit",
                "nofile=65536:65536",
                "--user",
                uid_gid,
                "-v",
                "/mnt/media_backups:/mnt/media_backups",
                "-v",
                "/scratch:/scratch",
                CS_IMAGE,
                "/opt/bin/run_clairs",
                "--tumor_bam_fn",
                str(tumor_bam),
                "--normal_bam_fn",
                str(normal_bam),
                "--ref_fn",
                str(REF_FA),
                "--platform",
                pair["cs_platform"],
                "--threads",
                str(THREADS),
                "--output_dir",
                str(work_dir),
                "--ctg_name",
                AUTOSOMES_CSV,
                *skip_steps_args,
            ],
            stream=True,
        )
        wall = round(time.time() - t0, 3)

        merged_cand = work_dir / "output.vcf.gz"
        if merged_cand.is_file() and merged_cand.stat().st_size > 0:
            shutil.copy2(merged_cand, soc_out)
        else:
            split_vcfs = [p for p in (work_dir / "snv.vcf.gz", work_dir / "indel.vcf.gz") if p.is_file() and p.stat().st_size > 0]
            if not split_vcfs:
                raise RuntimeError(f"ClairS produced no output.vcf.gz, snv.vcf.gz, or indel.vcf.gz in {work_dir}")
            run_cmd(["bcftools", "concat", "-a", "-D", "-Oz", "-o", str(soc_out), *[str(p) for p in split_vcfs]])

        finalize_index(soc_out)
        total_variants, pass_variants = verify_nonempty_vcf(soc_out, f"{wid}:{arm_id}")
        atomic_write_json(
            stats_out,
            {
                "arm_id": arm_id,
                "dataset_id": ds_id,
                "item_id": item_id,
                "mode": "soc_unseen_gcp_cpu" if gpu_label == "none" else "soc_unseen_gcp_gpu",
                "image": CS_IMAGE,
                "model_type_or_platform": pair["cs_platform"],
                "regions": "chr1..chr22",
                "wall_seconds": wall,
                "total_variants": total_variants,
                "pass_variants": pass_variants,
                "exceptions_caught": 0,
                "gpu": gpu_label,
                "host_machine_type": host_machine_type,
            },
        )
        upload_tool_outputs(ds_id, soc_out, stats_out, state, f"{wid}:cs")
        clairs_ok = True
        state["completed_tools"].append(f"{wid}:{arm_id}")
        state["timings_sec"][f"{wid}:{arm_id}"] = wall
        write_status(state)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
        if clairs_ok:
            shutil.rmtree(tumor_bam_dir, ignore_errors=True)
            shutil.rmtree(normal_bam_dir, ignore_errors=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="GCP Unseen SoC worker (DeepSomatic / ClairS)")
    parser.add_argument("--mode", choices=("all", "clairs-only", "deepsomatic-only"), default="all")
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 16)
    parser.add_argument("--pairs", type=str, default="", help="Optional comma-separated ordered worker_ids")
    parser.add_argument("--force-pairs", type=str, default="", help="Comma-separated worker_ids to bypass resume-skip")
    parser.add_argument(
        "--wait-local-sentinel",
        action="append",
        default=[],
        help="Repeatable wid=path sentinel for VPC-rsynced local CRAMs (skips Drive wait/pull)",
    )
    parser.add_argument(
        "--require-markdup-ilmn",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Require prestage_markdup/pods/<pod>/ for Illumina WGS pairs (default: True)",
    )
    parser.add_argument("--clairs-resume-pair", type=str, default="")
    parser.add_argument("--clairs-skip-steps", type=str, default="")
    parser.add_argument("--host-machine-type", type=str, default="")
    parser.add_argument("--engine-tag", type=str, default=ENGINE_TAG, help="Output/Drive runs/<engine_tag>/ folder (default: v1.3.x-baseline-markdup)")
    return parser.parse_args()


def main() -> int:
    global THREADS, ENGINE_TAG
    args = parse_args()
    ENGINE_TAG = args.engine_tag
    THREADS = max(1, int(args.threads))
    host_machine_type = args.host_machine_type or (
        "c2d-standard-32" if args.mode == "clairs-only" else "g2-standard-16"
    )
    gpu_label = "none" if args.mode == "clairs-only" else "nvidia-l4"

    pair_by_id = {p["worker_id"]: p for p in PAIRS}
    selected_ids = (
        [x.strip() for x in args.pairs.split(",") if x.strip()]
        if args.pairs
        else list(DEFAULT_PAIR_IDS)
    )
    unknown = [wid for wid in selected_ids if wid not in pair_by_id]
    if unknown:
        raise ValueError(f"Unknown --pairs worker_id(s): {unknown}")
    selected_pairs = [pair_by_id[wid] for wid in selected_ids]
    force_pairs = {x.strip() for x in args.force_pairs.split(",") if x.strip()}
    sentinel_map: dict[str, Path] = {}
    for entry in args.wait_local_sentinel:
        if "=" not in entry:
            raise ValueError(f"Invalid --wait-local-sentinel {entry!r}; expected wid=path")
        k, v = entry.split("=", 1)
        sentinel_map[k.strip()] = Path(v.strip())

    t_start = time.time()
    state: dict[str, Any] = {
        "started_utc": utc_now(),
        "mode": args.mode,
        "threads": THREADS,
        "host_machine_type": host_machine_type,
        "stage": "INIT",
        "detail": "",
        "completed_tools": [],
        "completed_pairs": [],
        "timings_sec": {},
        "error": None,
    }
    write_status(state)

    try:
        stage_reference(state)
        for pair in selected_pairs:
            wid = pair["worker_id"]
            ds_id = pair["ds_id"]
            item_id = pair["item_id"]
            is_forced = wid in force_pairs
            ds_remote_done = False if is_forced else tool_done_on_drive(ds_id, item_id, "Arm_SoC_deepsomatic")
            cs_remote_done = False if is_forced else tool_done_on_drive(ds_id, item_id, "Arm_SoC_clairs")

            need_ds = args.mode in ("all", "deepsomatic-only") and not ds_remote_done
            need_cs = args.mode in ("all", "clairs-only") and not cs_remote_done

            if not need_ds and not need_cs:
                log(f"RESUME-SKIP pair {wid} (mode={args.mode}): required tools already verified on Drive")
                if ds_remote_done:
                    state["completed_tools"].append(f"{wid}:Arm_SoC_deepsomatic")
                if cs_remote_done:
                    state["completed_tools"].append(f"{wid}:Arm_SoC_clairs")
                state["completed_pairs"].append(wid)
                write_status(state)
                continue

            if wid in sentinel_map:
                tumor_cram, normal_cram = wait_for_local_sentinel_crams(pair, sentinel_map[wid], state)
            else:
                wait_for_pair_on_drive(pair, state, require_markdup_ilmn=args.require_markdup_ilmn)
                tumor_cram, normal_cram = pull_pair_crams(pair, state, require_markdup_ilmn=args.require_markdup_ilmn)

            if args.mode in ("all", "deepsomatic-only"):
                if need_ds:
                    run_deepsomatic(pair, tumor_cram, normal_cram, state, force=is_forced)
                else:
                    log(f"RESUME-SKIP {wid}:Arm_SoC_deepsomatic (already on Drive)")
                    state["completed_tools"].append(f"{wid}:Arm_SoC_deepsomatic")

            if args.mode in ("all", "clairs-only"):
                if need_cs:
                    resume_skip = args.clairs_skip_steps if wid == args.clairs_resume_pair else ""
                    run_clairs(
                        pair,
                        tumor_cram,
                        normal_cram,
                        state,
                        resume_skip_steps=resume_skip,
                        host_machine_type=host_machine_type,
                        gpu_label=gpu_label,
                        force=is_forced,
                    )
                else:
                    log(f"RESUME-SKIP {wid}:Arm_SoC_clairs (already on Drive)")
                    state["completed_tools"].append(f"{wid}:Arm_SoC_clairs")

            # Clean pair CRAMs after required tools are verified uploaded to Drive
            for p in (tumor_cram, Path(f"{tumor_cram}.crai"), normal_cram, Path(f"{normal_cram}.crai")):
                p.unlink(missing_ok=True)
            log(f"Cleaned local CRAMs for completed pair {wid} (mode={args.mode})")
            state["completed_pairs"].append(wid)
            state["stage"] = f"PAIR_DONE:{wid}"
            write_status(state)

        state["stage"] = "ALL_DONE"
        state["total_elapsed_sec"] = round(time.time() - t_start, 2)
        write_status(state)
        run_cmd(
            [
                "rclone",
                "--config",
                RCLONE_CONF,
                "copyto",
                str(STATUS_PATH),
                f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/results/gcp_soc_p7_status.json",
            ],
            check=False,
        )
        log("ALL_DONE — syncing disks and powering off to avoid idle GPU burn.")
        run_cmd(["sync"], check=False)
        run_cmd(["sudo", "poweroff"], check=False)
        return 0
    except Exception as exc:
        state["stage"] = "FAILED"
        state["error"] = f"{type(exc).__name__}: {exc}"
        state["total_elapsed_sec"] = round(time.time() - t_start, 2)
        write_status(state)
        log(f"FATAL: {state['error']}")
        run_cmd(
            [
                "rclone",
                "--config",
                RCLONE_CONF,
                "copyto",
                str(STATUS_PATH),
                f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/results/gcp_soc_p7_status.json",
            ],
            check=False,
        )
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
