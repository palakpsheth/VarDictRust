#!/usr/bin/env python3
"""GCP Spot WGS markdup + v1.3.x-baseline rerun worker (Wave WGS-1 -> Wave WGS-2).

Hard invariants:
- Lossless flag-only `samtools markdup -S` (NO `-r` read deletion).
- Exact reference FASTA per dataset (`GRCh38.d1.vd1.fa` vs `GRCh38_GIABv3.fasta`).
- Verify `samtools quickcheck`, `.crai` size > 0, and `after_total_reads == before_total_reads`.
- Exact locked `v1.3.x-baseline` binaries (`vardictrust` sha256 `88832f10...`,
  `vardictrust-gate-g` sha256 `dd6f8e72...`).
- Drive cap protection: upload ONLY small finalized outputs (`calls/<ds>/`, `stats/<ds>/`,
  `results/<claim>/<ds>.*`, `markdup_standardization_ledger_gcp.jsonl`) immediately after
  non-empty VCF verification. Do NOT upload bulky re-markdup'd CRAMs while OCI drain runs.
"""

from __future__ import annotations

import argparse
import errno
import hashlib
import json
import os
import pathlib
import shlex
import shutil
import socket
import subprocess
import sys
import time
from datetime import datetime, timezone
from typing import Any

CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
STUDY_DIR = pathlib.Path("/scratch/vt_study")
PRESTAGE_DIR = CACHE_DIR / "prestage"
REF_DIR = PRESTAGE_DIR / "static" / "ref"
LOGS_DIR = CACHE_DIR / "logs"
STATUS_PATH = LOGS_DIR / "gcp_wgs_std_status.json"
LEDGER_PATH = LOGS_DIR / "markdup_standardization_ledger_gcp.jsonl"
STATS_DIR = LOGS_DIR / "markdup_stats"
WORK_DIR = pathlib.Path("/scratch/wgs_work")

RCLONE_CONF = "/run/vardictrust-rclone/rclone.conf"
GDRIVE_ROOT = "vardictrust_gdrive:clinical-v2-study"
GCS_STAGE_REMOTE = "gcs_stage:vardictrust-study-stage-us-west1"
ENGINE_TAG = "v1.3.x-baseline-markdup"

BASELINE_BIN = pathlib.Path("/scratch/vt_bin/vardictrust")
GATE_G_BIN = CACHE_DIR / "cargo-target" / "release" / "vardictrust-gate-g"
EXPECTED_BASELINE_SHA = "88832f10b1aa8449b4708b91e5e157a66ec86907f3b04ec6327a4878d5e7dc4b"
EXPECTED_GATE_G_SHA = "dd6f8e72ab39a56489c14e8786ce208d5330bf6a3c02abe70fa7c44a64a3a494"

def _detect_total_ram_gb() -> float:
    try:
        return (os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")) / (1024**3)
    except (AttributeError, OSError, ValueError):
        return 128.0


THREADS = os.cpu_count() or 32
MD_THREADS = max(8, min(28, THREADS))
TOTAL_RAM_GB = _detect_total_ram_gb()
SORT_MEM_PER_THREAD = "768M" if TOTAL_RAM_GB <= 72.0 else ("1000M" if TOTAL_RAM_GB <= 140.0 else "1500M")
HOST_LABEL = socket.gethostname()

# 5 Drive-ready P1/P2 cohorts (401 CRAMs; SE RNA-seq C17-D4 excluded per Bansal het test) routed to GCP Spot.
HYBRID_P1_P2_COHORTS: dict[str, dict[str, str]] = {
    "C08-D3": {"pod_id": "P1", "claim_id": "C08", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C18-D3": {"pod_id": "P1", "claim_id": "C18", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C14-D3": {"pod_id": "P1", "claim_id": "C14", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C07-D1": {"pod_id": "P1", "claim_id": "C07", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C17-D3": {"pod_id": "P1", "claim_id": "C17", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
}
# Tier 1: Already on Google Drive (include C13-D4 ILM2* fgumi duplex consensus with skip_markdup=True).
TIER1_DRIVE_P1_P2_COHORTS: dict[str, dict[str, str]] = {
    "C14-D1": {"pod_id": "P1", "claim_id": "C14", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C14-D2": {"pod_id": "P1", "claim_id": "C14", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C13-D4": {"pod_id": "P1", "claim_id": "C13", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
}
# Tier 2: Pre-aligned public URLs / sam-dump RX via plane0_conveyor.py when not yet on GCS/Drive.
TIER2_CONVEYOR_P1_P2_COHORTS: dict[str, dict[str, str]] = {
    "C07-D4": {"pod_id": "P2", "claim_id": "C07", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "HPC-2": {"pod_id": "P2", "claim_id": "HPC", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C04-D3": {"pod_id": "P1", "claim_id": "C04", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C07-D2": {"pod_id": "P1", "claim_id": "C07", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
}
# Tier 3 (small, uploaded from home -> GCS): C04-D4 prefers prestage_markdup/a1_cram/ with skip_markdup=True.
# C17-D4 is single-end RNA-seq (PE=0.00): skip_markdup=True, staged via HISAT2 conveyor for new MPM693 + MPM673_TC runs.
TIER3_GCS_P1_P2_COHORTS: dict[str, dict[str, str]] = {
    "C04-D4": {"pod_id": "P1", "claim_id": "C04", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C17-D4": {"pod_id": "P2", "claim_id": "C17", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C18-D4": {"pod_id": "P1", "claim_id": "C18", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C07-D3": {"pod_id": "P1", "claim_id": "C07", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C10-D3": {"pod_id": "P1", "claim_id": "C10", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "HPC-3": {"pod_id": "P2", "claim_id": "HPC", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "C02-D1": {"pod_id": "P1", "claim_id": "C02", "ref_id": "GRCh38_GIABv3", "ref_file": "GRCh38_GIABv3.fasta"},
    "C02-D2": {"pod_id": "P1", "claim_id": "C02", "ref_id": "GRCh38_GIABv3", "ref_file": "GRCh38_GIABv3.fasta"},
    "C02-D4": {"pod_id": "P1", "claim_id": "C02", "ref_id": "GRCh38_GIABv3", "ref_file": "GRCh38_GIABv3.fasta"},
    "HPC-4": {"pod_id": "P2", "claim_id": "HPC", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
}
# Tier 3 Option A: Re-pull from AWS S3 + bwa + markdup directly on GCP 32c Spot (0 home upload).
TIER3_SRA_CLOUD_P1_P2_COHORTS: dict[str, dict[str, str]] = {
    "C14-D4": {"pod_id": "P2", "claim_id": "C14", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
    "HPC-5": {"pod_id": "P2", "claim_id": "HPC", "ref_id": "GRCh38.d1.vd1", "ref_file": "GRCh38.d1.vd1.fa"},
}
P1_P2_GROUP_MAP: dict[str, dict[str, dict[str, str]]] = {
    "P1_P2_HYBRID": HYBRID_P1_P2_COHORTS,
    "P1_P2_TIER1_DRIVE": TIER1_DRIVE_P1_P2_COHORTS,
    "P1_P2_TIER2_CONVEYOR": TIER2_CONVEYOR_P1_P2_COHORTS,
    "P1_P2_TIER3_GCS": TIER3_GCS_P1_P2_COHORTS,
    "P1_P2_TIER3_SRA_CLOUD": TIER3_SRA_CLOUD_P1_P2_COHORTS,
}
ALL_P1_P2_COHORTS: dict[str, dict[str, str]] = {}
for _grp in P1_P2_GROUP_MAP.values():
    ALL_P1_P2_COHORTS.update(_grp)
BWA_INDEX_SUFFIXES: tuple[str, ...] = (".amb", ".ann", ".bwt", ".pac", ".sa")
HIGH_DUP_RETURN_COHORTS: frozenset[str] = frozenset({"C08-D3", "C14-D3", "C07-D1"})
SELECTIVE_ARM_A_COHORTS: tuple[tuple[str, str], ...] = (
    ("C08-D4", "P3"),
    ("C03-D1", "P8a"),
    ("C03-D2", "P9"),
    ("C03-D3", "P6a"),
    ("C03-D4", "P7"),
)

# Ordered Wave WGS-1 -> Wave WGS-2 cohorts
COHORTS: list[dict[str, Any]] = [
    # Wave WGS-1: 3.8%-9.1% dup + unfinished P6
    {
        "dataset_id": "C03-D4",
        "pod_id": "P7",
        "claim_id": "C03",
        "ref_id": "GRCh38.d1.vd1",
        "ref_file": "GRCh38.d1.vd1.fa",
        "items": [
            {
                "id": "P7_C03D4_Hs578_Normal_Illumina",
                "dest": "pods/P7/C03-D4_Hs578_Normal_Illumina.cram",
                "gcs_prefer": "prestage_markdup/pods/P7/C03-D4_Hs578_Normal_Illumina.cram",
                "gdrive": "prestage/pods/P7/C03-D4_Hs578_Normal_Illumina.cram",
                "url": "https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/illumina/bwa_mem2_grch38_bams/bwa_mem2_grch38_bams/578_Normal_Illumina.GRCh38.sorted.bam",
            },
            {
                "id": "P7_C03D4_Hs578_Tumor_Illumina",
                "dest": "pods/P7/C03-D4_Hs578_Tumor_Illumina.cram",
                "gcs_prefer": "prestage_markdup/pods/P7/C03-D4_Hs578_Tumor_Illumina.cram",
                "gdrive": "prestage/pods/P7/C03-D4_Hs578_Tumor_Illumina.cram",
                "url": "https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/illumina/bwa_mem2_grch38_bams/bwa_mem2_grch38_bams/578_Tumor_Illumina.GRCh38.sorted.bam",
            },
        ],
    },
    {
        "dataset_id": "HPC-6b",
        "pod_id": "P7",
        "claim_id": "HPC",
        "ref_id": "GRCh38.d1.vd1",
        "ref_file": "GRCh38.d1.vd1.fa",
        "items": [
            {
                "id": "P7_HPC6b_Hs578_TiN_1xT_33xN",
                "dest": "pods/P7/HPC-6b_Hs578_TiN_1xT_33xN.cram",
                "gdrive": "prestage/pods/P7/HPC-6b_Hs578_TiN_1xT_33xN.cram",
                "url": "https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/illumina/bwa_mem2_grch38_bams/bwa_mem2_grch38_bams/titration_bams/578_normal_purity_titration/578_Illumina.GRCh38.1xT_33xN.bam",
            },
            {
                "id": "P7_HPC6b_Hs578_TiN_3xT_31xN",
                "dest": "pods/P7/HPC-6b_Hs578_TiN_3xT_31xN.cram",
                "gdrive": "prestage/pods/P7/HPC-6b_Hs578_TiN_3xT_31xN.cram",
                "url": "https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/illumina/bwa_mem2_grch38_bams/bwa_mem2_grch38_bams/titration_bams/578_normal_purity_titration/578_Illumina.GRCh38.3xT_31xN.bam",
            },
        ],
        "partner_items": [
            {
                "id": "P7_C03D4_Hs578_Tumor_Illumina",
                "dest": "pods/P7/C03-D4_Hs578_Tumor_Illumina.cram",
                "gcs_prefer": "prestage_markdup/pods/P7/C03-D4_Hs578_Tumor_Illumina.cram",
                "gdrive": "prestage/pods/P7/C03-D4_Hs578_Tumor_Illumina.cram",
                "url": "https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/illumina/bwa_mem2_grch38_bams/bwa_mem2_grch38_bams/578_Tumor_Illumina.GRCh38.sorted.bam",
                "reuse_if_staged": True,
            },
        ],
    },
    # Wave WGS-1b prioritized ahead of C03-D1: COLO829 P6a/P6b (unblocks w12 SoC on L4 GPU)
    {
        "dataset_id": "C03-D3",
        "pod_id": "P6a",
        "claim_id": "C03",
        "ref_id": "GRCh38.d1.vd1",
        "ref_file": "GRCh38.d1.vd1.fa",
        "wait_for_gdrive": True,
        "items": [
            {
                "id": "P6_C03D3_COLO829R_ERR2752449",
                "dest": "pods/P6/C03-D3_COLO829R_ERR2752449.cram",
                "gdrive": "prestage/pods/P6/C03-D3_COLO829R_ERR2752449.cram",
            },
            {
                "id": "P6_C03D3_COLO829T_ERR2752450",
                "dest": "pods/P6/C03-D3_COLO829T_ERR2752450.cram",
                "gdrive": "prestage/pods/P6/C03-D3_COLO829T_ERR2752450.cram",
            },
        ],
    },
    {
        "dataset_id": "C08-D2",
        "pod_id": "P6b",
        "claim_id": "C08",
        "ref_id": "GRCh38.d1.vd1",
        "ref_file": "GRCh38.d1.vd1.fa",
        "wait_for_gdrive": True,
        "items": [
            {
                "id": "P6_C08D2_COLO829_75pct_ERR4093259",
                "dest": "pods/P6/C08-D2_COLO829_75pct_ERR4093259.cram",
                "gdrive": "prestage/pods/P6/C08-D2_COLO829_75pct_ERR4093259.cram",
            },
        ],
        "partner_items": [
            {
                "id": "P6_C03D3_COLO829R_ERR2752449",
                "dest": "pods/P6/C03-D3_COLO829R_ERR2752449.cram",
                "gdrive": "prestage/pods/P6/C03-D3_COLO829R_ERR2752449.cram",
                "reuse_if_staged": True,
            },
        ],
    },
    {
        "dataset_id": "C03-D1",
        "pod_id": "P8a",
        "claim_id": "C03",
        "ref_id": "GRCh38_GIABv3",
        "ref_file": "GRCh38_GIABv3.fasta",
        "items": [
            {
                "id": "P8_C03D1_HG008_BCM_ILMN_N_D_169x",
                "dest": "pods/P8/C03-D1_HG008_N_D_169x.cram",
                "gdrive": "prestage/pods/P8/C03-D1_HG008_N_D_169x.cram",
                "gcs_prefer": "prestage_markdup/pods/P8/C03-D1_HG008_N_D_169x.cram",
                "url": "https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/BCM_Illumina-WGS_20240313/HG008-N-D_Illumina_169x_GRCh38-GIABv3.bam",
            },
            {
                "id": "P8_C03D1_HG008_BCM_ILMN_T_195x",
                "dest": "pods/P8/C03-D1_HG008_T_195x.cram",
                "gdrive": "prestage/pods/P8/C03-D1_HG008_T_195x.cram",
                "gcs_prefer": "prestage_markdup/pods/P8/C03-D1_HG008_T_195x.cram",
                "url": "https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/BCM_Illumina-WGS_20240313/HG008-T_Illumina_195x_GRCh38-GIABv3.bam",
            },
            {
                "id": "P8_C03D1_HG008_BCM_ILMN_p13",
                "dest": "pods/P8/C03-D1_HG008T_p13.cram",
                "gcs_prefer": "prestage_markdup/pods/P8/C03-D1_HG008T_p13.cram",
                "ref_file_override": "GRCh38.d1.vd1.fa",
                "skip_if_already_marked": True,
                "url": "https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/other_passages/BCM_ILMN-HG008Tp13_20250521/BCM_HTB3066_MGH3066_p13_MGH3066_p13_1.cram",
            },
            {
                "id": "P8_C03D1_HG008_BCM_ILMN_p2",
                "dest": "pods/P8/C03-D1_HG008T_p2.cram",
                "gcs_prefer": "prestage_markdup/pods/P8/C03-D1_HG008T_p2.cram",
                "ref_file_override": "GRCh38.d1.vd1.fa",
                "skip_if_already_marked": True,
                "url": "https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/other_passages/BCM_ILMN-HG008Tp2_20250521/BCM_HTB3066_MGH3066_p2_MGH3066_p2_1.cram",
            },
        ],
    },
    # Tier-3 COLO829 long-read cohorts (NO markdup; VarDictRust P6a/P6b baseline calling)
    {
        "dataset_id": "C15-D4",
        "pod_id": "P6a",
        "claim_id": "C15",
        "ref_id": "GRCh38.d1.vd1",
        "ref_file": "GRCh38.d1.vd1.fa",
        "wait_for_gdrive": True,
        "skip_markdup": True,
        "items": [
            {
                "id": "P6_C15D4_COLO829_Revio_HiFi_N",
                "dest": "pods/P6/C15-D4_COLO829_Revio_HiFi_N.cram",
                "gdrive": "prestage/pods/P6/C15-D4_COLO829_Revio_HiFi_N.cram",
            },
            {
                "id": "P6_C15D4_COLO829_Revio_HiFi_T",
                "dest": "pods/P6/C15-D4_COLO829_Revio_HiFi_T.cram",
                "gdrive": "prestage/pods/P6/C15-D4_COLO829_Revio_HiFi_T.cram",
            },
        ],
    },
    {
        "dataset_id": "C16-D4",
        "pod_id": "P6b",
        "claim_id": "C16",
        "ref_id": "GRCh38.d1.vd1",
        "ref_file": "GRCh38.d1.vd1.fa",
        "wait_for_gdrive": True,
        "skip_markdup": True,
        "items": [
            {
                "id": "P6_C16D4_COLO829_ONT_SUP_N_PAU59807",
                "dest": "pods/P6/C16-D4_COLO829_ONT_SUP_N_PAU59807.cram",
                "gdrive": "prestage/pods/P6/C16-D4_COLO829_ONT_SUP_N_PAU59807.cram",
            },
            {
                "id": "P6_C16D4_COLO829_ONT_SUP_T_PAU59949",
                "dest": "pods/P6/C16-D4_COLO829_ONT_SUP_T_PAU59949.cram",
                "gdrive": "prestage/pods/P6/C16-D4_COLO829_ONT_SUP_T_PAU59949.cram",
            },
        ],
    },
]

# 5 Element AVITI PCR-free WGS cohorts included for cross-platform markdup equality
# (lossless samtools markdup -S -d 2500; settled /grill-me decision 2026-12-29).
WGS_AVITI_COHORTS: list[dict[str, Any]] = [
    {
        "dataset_id": "C01-D1",
        "pod_id": "P3",
        "claim_id": "C01",
        "ref_id": "GRCh38_GIABv3",
        "ref_file": "GRCh38_GIABv3.fasta",
        "allow_conveyor": True,
        "items": [
            {
                "id": "P3_C01D1_HG002_AVITI_80x",
                "dest": "pods/P3/C01-D1_HG002_AVITI_80x.cram",
                "gdrive": "prestage/pods/P3/C01-D1_HG002_AVITI_80x.cram",
            },
        ],
    },
    {
        "dataset_id": "C01-D2",
        "pod_id": "P4b",
        "claim_id": "C01",
        "ref_id": "GRCh38_GIABv3",
        "ref_file": "GRCh38_GIABv3.fasta",
        "allow_conveyor": True,
        "items": [
            {
                "id": "P4_C01D2_HG005_AVITI_78x",
                "dest": "pods/P4/C01-D2_HG005_AVITI_78x.cram",
                "gdrive": "prestage/pods/P4/C01-D2_HG005_AVITI_78x.cram",
            },
        ],
    },
    {
        "dataset_id": "C01-D4",
        "pod_id": "P4a",
        "claim_id": "C01",
        "ref_id": "GRCh38_GIABv3",
        "ref_file": "GRCh38_GIABv3.fasta",
        "allow_conveyor": True,
        "items": [
            {
                "id": "P4_C01D4_HG003_AVITI_79x",
                "dest": "pods/P4/C01-D4_HG003_AVITI_79x.cram",
                "gdrive": "prestage/pods/P4/C01-D4_HG003_AVITI_79x.cram",
            },
        ],
    },
    {
        "dataset_id": "C12-D3",
        "pod_id": "P3",
        "claim_id": "C12",
        "ref_id": "GRCh38_GIABv3",
        "ref_file": "GRCh38_GIABv3.fasta",
        "allow_conveyor": True,
        "items": [
            {
                "id": "P3_C12D3_HG002_AVITI_LngInsert_34x",
                "dest": "pods/P3/C12-D3_HG002_AVITI_LngInsert_34x.cram",
                "gdrive": "prestage/pods/P3/C12-D3_HG002_AVITI_LngInsert_34x.cram",
            },
        ],
    },
    {
        "dataset_id": "C11-D3",
        "pod_id": "P8c",
        "claim_id": "C11",
        "ref_id": "GRCh38_GIABv3",
        "ref_file": "GRCh38_GIABv3.fasta",
        "allow_conveyor": True,
        "items": [
            {
                "id": "P8_C11D3_HG008_AVITI_T_111x",
                "dest": "pods/P8/C11-D3_HG008_AVITI_T_111x.cram",
                "gdrive": "prestage/pods/P8/C11-D3_HG008_AVITI_T_111x.cram",
            },
            {
                "id": "P8_C11D3_HG008_AVITI_N_D_77x",
                "dest": "pods/P8/C11-D3_HG008_AVITI_N_D_77x.cram",
                "gdrive": "prestage/pods/P8/C11-D3_HG008_AVITI_N_D_77x.cram",
            },
        ],
    },
]

# Low-dup non-patterned WGS equality cohorts (included in WGS_WAVE2_EQUALITY / WGS_ALL).
OPTIONAL_LOW_DUP_WGS_COHORTS: list[dict[str, Any]] = [
    {
        "dataset_id": "HPC-6a",
        "pod_id": "P5b",
        "claim_id": "HPC",
        "ref_id": "GRCh38.d1.vd1",
        "ref_file": "GRCh38.d1.vd1.fa",
        "items": [
            {
                "id": "P5_HPC6a_HCC1395_TiN_1xT_33xN",
                "dest": "pods/P5/HPC-6a_HCC1395_TiN_1xT_33xN.cram",
                "gdrive": "prestage/pods/P5/HPC-6a_HCC1395_TiN_1xT_33xN.cram",
                "url": "https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/illumina/bwa_mem2_grch38_bams/bwa_mem2_grch38_bams/titration_bams/1395_normal_purity_titration/1395_Illumina.GRCh38.1xT_33xN.bam",
            },
            {
                "id": "P5_HPC6a_HCC1395_TiN_3xT_31xN",
                "dest": "pods/P5/HPC-6a_HCC1395_TiN_3xT_31xN.cram",
                "gdrive": "prestage/pods/P5/HPC-6a_HCC1395_TiN_3xT_31xN.cram",
                "url": "https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/illumina/bwa_mem2_grch38_bams/bwa_mem2_grch38_bams/titration_bams/1395_normal_purity_titration/1395_Illumina.GRCh38.3xT_31xN.bam",
            },
        ],
        "partner_items": [
            {
                "id": "P5_C03D2_HCC1395_WGS_IL_T_1",
                "dest": "pods/P5/C03-D2_WGS_IL_T_1.cram",
                "gdrive": "prestage/pods/P5/C03-D2_WGS_IL_T_1.cram",
                "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WGS/WGS_IL_T_1.bwa.dedup.bam",
                "skip_markdup": True,
                "reuse_if_staged": True,
            },
        ],
    },
    {
        "dataset_id": "C11-D1",
        "pod_id": "P8b",
        "claim_id": "C11",
        "ref_id": "GRCh38_GIABv3",
        "ref_file": "GRCh38_GIABv3.fasta",
        "items": [
            {
                "id": "P8_C11D1_HG008_Onso_N_D_48x",
                "dest": "pods/P8/C11-D1_HG008_Onso_N_D_48x.cram",
                "url": "https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/PacBio_Onso_20240415/HG008-N-D_Pacbio-onso_48x_GRCh38-GIABv3.bam",
            },
            {
                "id": "P8_C11D1_HG008_Onso_T_136x",
                "dest": "pods/P8/C11-D1_HG008_Onso_T_136x.cram",
                "url": "https://giab.s3.amazonaws.com/data_somatic/HG008/Liss_lab/PacBio_Onso_20240415/HG008-T_Pacbio-onso_136x_GRCh38-GIABv3.bam",
            },
        ],
    },
    {
        "dataset_id": "C01-D3",
        "pod_id": "P4a",
        "claim_id": "C01",
        "ref_id": "GRCh38.d1.vd1",
        "ref_file": "GRCh38.d1.vd1.fa",
        "items": [
            {
                "id": "P4_C01D3_HG004_Illumina_2x250",
                "dest": "pods/P4/C01-D3_HG004_Illumina_2x250.cram",
                "url": "https://giab.s3.amazonaws.com/data/AshkenazimTrio/HG004_NA24143_mother/NIST_Illumina_2x250bps/novoalign_bams/HG004.GRCh38.2x250.bam",
            },
        ],
    },
]


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def log(msg: str) -> None:
    print(f"[{utc_now()}] {msg}", flush=True)


def move_file_safe(src: pathlib.Path, dst: pathlib.Path) -> None:
    """Atomic rename when possible; translates /scratch -> /mnt/media_backups bind mount on EXDEV."""
    try:
        os.replace(src, dst)
        return
    except OSError as exc:
        if exc.errno != errno.EXDEV:
            raise
    src_s = str(src)
    dst_s = str(dst)
    if src_s.startswith("/scratch/") and dst_s.startswith("/mnt/media_backups/"):
        alt_src = pathlib.Path("/mnt/media_backups") / src.relative_to("/scratch")
        if alt_src.exists():
            os.replace(alt_src, dst)
            return
    shutil.move(src_s, dst_s)


def write_status(state: dict[str, Any]) -> None:
    state["updated_utc"] = utc_now()
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    tmp = STATUS_PATH.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(state, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, STATUS_PATH)


def append_ledger(rec: dict[str, Any]) -> None:
    LEDGER_PATH.parent.mkdir(parents=True, exist_ok=True)
    rec.setdefault("utc", utc_now())
    with open(LEDGER_PATH, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, sort_keys=True) + "\n")


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(8 * 1024 * 1024)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def resolve_tool(name: str) -> str:
    for d in ("/scratch/conda/bin", "/usr/local/bin", "/usr/bin"):
        p = pathlib.Path(d) / name
        if p.is_file():
            return str(p)
    found = shutil.which(name)
    if found:
        return found
    raise RuntimeError(f"Tool not found: {name}")


def gcs_stage_configured() -> bool:
    p = pathlib.Path(RCLONE_CONF)
    try:
        return p.is_file() and "[gcs_stage]" in p.read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return False


def gcs_exists(remote_rel: str) -> bool:
    if not gcs_stage_configured():
        return False
    rc = resolve_tool("rclone")
    res = subprocess.run(
        [rc, "--config", RCLONE_CONF, "lsjson", f"{GCS_STAGE_REMOTE}/{remote_rel}"],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0 or not res.stdout.strip():
        return False
    try:
        items = json.loads(res.stdout)
        return isinstance(items, list) and len(items) == 1 and int(items[0].get("Size", 0)) > 0
    except ValueError:
        return False


def rclone_exists(remote_rel: str) -> bool:
    rc = resolve_tool("rclone")
    res = subprocess.run(
        [rc, "--config", RCLONE_CONF, "lsjson", f"{GDRIVE_ROOT}/{remote_rel}"],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0 or not res.stdout.strip():
        return False
    try:
        items = json.loads(res.stdout)
        return isinstance(items, list) and len(items) == 1 and int(items[0].get("Size", 0)) > 0
    except ValueError:
        return False


def ensure_bwa_indexes(ref_file: str) -> None:
    """Ensure BWA index files exist in REF_DIR, pulling them from Google Drive if absent."""
    missing = [f"{ref_file}{sfx}" for sfx in BWA_INDEX_SUFFIXES if not (REF_DIR / f"{ref_file}{sfx}").is_file()]
    if not missing:
        return
    rclone = resolve_tool("rclone")
    cmd = [rclone, "--config", RCLONE_CONF, "copy", "--transfers=8"]
    for fn in missing:
        cmd.extend(["--filter", f"+ {fn}"])
    cmd.extend(["--filter", "- *", f"{GDRIVE_ROOT}/prestage/static/ref", str(REF_DIR)])
    log(f"PULL_BWA_INDEXES {ref_file}: {missing}")
    subprocess.run(cmd, check=True)


def ensure_hisat2_index() -> None:
    """Ensure HISAT2 GRCh38 snp_tran index exists in REF_DIR, staging via conveyor if absent."""
    sentinel = REF_DIR / "hisat2" / "grch38_snp_tran" / "genome_snp_tran.1.ht2"
    if sentinel.is_file():
        return
    conveyor_py = STUDY_DIR / "scripts" / "plane0_conveyor.py"
    manifest_p = STUDY_DIR / "config" / "plane0_pods_manifest.json"
    py_bin = "/scratch/conda/bin/python" if pathlib.Path("/scratch/conda/bin/python").is_file() else sys.executable
    conv_env = dict(os.environ)
    conv_env["PYTHONPATH"] = str(STUDY_DIR)
    conv_env["STUDY_CACHE_DIR"] = str(CACHE_DIR)
    conv_env["VARDICTRUST_CLOUD_BURST"] = "1"
    conv_env["PATH"] = f"/scratch/conda/bin:/scratch/vt_bin:/scratch/conda-soc/bin:{conv_env.get('PATH', '')}"
    conv_cmd = [
        py_bin, str(conveyor_py), "run-worker",
        "--only-id", "P0_hisat2_grch38_snptran",
        "--ignore-blackout",
        "--threads", str(MD_THREADS),
        "--cache-dir", str(CACHE_DIR),
        "--manifest", str(manifest_p),
    ]
    log(f"STAGE_HISAT2_INDEX: {' '.join(conv_cmd)}")
    subprocess.run(conv_cmd, cwd=str(STUDY_DIR), env=conv_env, check=True)


def download_and_markdup_item(
    ds: str,
    item: dict[str, Any],
    ref_fa: pathlib.Path,
    *,
    wait_for_gdrive: bool = False,
    skip_markdup: bool = False,
    reuse_if_staged: bool = False,
    allow_conveyor: bool = False,
    skip_if_already_marked: bool = False,
) -> pathlib.Path:
    samtools = resolve_tool("samtools")
    rclone = resolve_tool("rclone")
    dest_cram = PRESTAGE_DIR / item["dest"]
    dest_crai = pathlib.Path(f"{dest_cram}.crai")
    dest_cram.parent.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    STATS_DIR.mkdir(parents=True, exist_ok=True)

    if reuse_if_staged and dest_cram.is_file() and dest_cram.stat().st_size > 0 and dest_crai.is_file() and dest_crai.stat().st_size > 0:
        qc = subprocess.run([samtools, "quickcheck", str(dest_cram)], check=False)
        if qc.returncode == 0:
            log(f"REUSE_STAGED {ds} {item['id']} -> {dest_cram}")
            return dest_cram
        log(f"REUSE_STAGED_FAILED_QC {ds} {item['id']} -> re-staging {dest_cram}")

    # Pull source alignment into WORK_DIR
    src_local = WORK_DIR / f"{item['id']}.src"
    if src_local.exists():
        src_local.unlink()

    used_source = ""
    prefer_gcs_rel = item.get("gcs_prefer")
    if prefer_gcs_rel:
        if gcs_exists(prefer_gcs_rel):
            log(f"PULL_PREMARKDUP gcs:{prefer_gcs_rel} -> {src_local}")
            dl = subprocess.run(
                [rclone, "--config", RCLONE_CONF, "copyto", "--transfers=4",
                 f"{GCS_STAGE_REMOTE}/{prefer_gcs_rel}", str(src_local)],
                check=False,
            )
            if dl.returncode == 0 and src_local.is_file() and src_local.stat().st_size > 0:
                used_source = f"gcs:{prefer_gcs_rel}"
                skip_markdup = True
                gdrive_rel = prefer_gcs_rel
            else:
                log(f"PULL_PREMARKDUP_GCS_RETRY_DRIVE gcs:{prefer_gcs_rel} rc={dl.returncode}")
                src_local.unlink(missing_ok=True)
        if not used_source and rclone_exists(prefer_gcs_rel):
            used_source = f"gdrive:{prefer_gcs_rel}"
            log(f"PULL_PREMARKDUP {used_source} -> {src_local}")
            subprocess.run(
                [rclone, "--config", RCLONE_CONF, "copyto", "--transfers=4", "--drive-chunk-size=64M",
                 f"{GDRIVE_ROOT}/{prefer_gcs_rel}", str(src_local)],
                check=True,
            )
            skip_markdup = True
            gdrive_rel = prefer_gcs_rel
        if not used_source:
            gdrive_rel = item.get("gdrive")
    else:
        gdrive_rel = item.get("gdrive")

    if not used_source and gdrive_rel:
        if gcs_exists(gdrive_rel):
            used_source = f"gcs:{gdrive_rel}"
            log(f"PULL {used_source} -> {src_local}")
            subprocess.run(
                [rclone, "--config", RCLONE_CONF, "copyto", "--transfers=4",
                 f"{GCS_STAGE_REMOTE}/{gdrive_rel}", str(src_local)],
                check=True,
            )
        elif rclone_exists(gdrive_rel):
            used_source = f"gdrive:{gdrive_rel}"
            log(f"PULL {used_source} -> {src_local}")
            subprocess.run(
                [rclone, "--config", RCLONE_CONF, "copyto", "--transfers=4", "--drive-chunk-size=64M",
                 f"{GDRIVE_ROOT}/{gdrive_rel}", str(src_local)],
                check=True,
            )
        elif wait_for_gdrive and not item.get("url") and not allow_conveyor:
            raise FileNotFoundError(f"GDRIVE_NOT_READY:{gdrive_rel}")

    if not used_source and allow_conveyor:
        conveyor_py = STUDY_DIR / "scripts" / "plane0_conveyor.py"
        manifest_p = STUDY_DIR / "config" / "plane0_pods_manifest.json"
        if item.get("needs_bwa_index"):
            ensure_bwa_indexes(ref_fa.name)
        if item.get("needs_hisat2_index"):
            ensure_hisat2_index()
        py_bin = "/scratch/conda/bin/python" if pathlib.Path("/scratch/conda/bin/python").is_file() else sys.executable
        conv_env = dict(os.environ)
        conv_env["PYTHONPATH"] = str(STUDY_DIR)
        conv_env["STUDY_CACHE_DIR"] = str(CACHE_DIR)
        conv_env["VARDICTRUST_CLOUD_BURST"] = "1"
        conv_env["PATH"] = f"/scratch/conda/bin:/scratch/vt_bin:/scratch/conda-soc/bin:{conv_env.get('PATH', '')}"
        conv_cmd = [
            py_bin, str(conveyor_py), "run-worker",
            "--only-id", str(item["id"]),
            "--ignore-blackout",
            "--threads", str(MD_THREADS),
            "--cache-dir", str(CACHE_DIR),
            "--manifest", str(manifest_p),
        ]
        log(f"CONVEYOR_STAGE {ds} {item['id']}: {' '.join(conv_cmd)}")
        subprocess.run(conv_cmd, cwd=str(STUDY_DIR), env=conv_env, check=True)
        if not dest_cram.is_file() or dest_cram.stat().st_size <= 0:
            raise RuntimeError(f"Conveyor finished without staging {dest_cram}")
        if not dest_crai.is_file() or dest_crai.stat().st_size <= 0:
            subprocess.run([samtools, "index", "-@", str(MD_THREADS), str(dest_cram), str(dest_crai)], check=True)
        subprocess.run([samtools, "quickcheck", str(dest_cram)], check=True)
        if skip_markdup:
            log(f"CONVEYOR_STAGED_NO_MARKDUP {ds} {item['id']} -> {dest_cram}")
            return dest_cram
        move_file_safe(dest_cram, src_local)
        dest_crai.unlink(missing_ok=True)
        used_source = f"conveyor:{item['id']}"

    if not used_source and item.get("url"):
        url = str(item["url"])
        src_local = WORK_DIR / (f"{item['id']}.bam" if url.endswith(".bam") else f"{item['id']}.cram")
        used_source = url
        log(f"DOWNLOAD {url} -> {src_local}")
        subprocess.run(["curl", "-fSL", "--retry", "5", "--retry-delay", "10", "-o", str(src_local), url], check=True)

    if not src_local.is_file() or src_local.stat().st_size <= 0:
        raise RuntimeError(f"Failed to acquire source for {item['id']}")

    in_is_cram = src_local.suffix == ".cram" or (gdrive_rel and str(gdrive_rel).endswith(".cram"))
    ref_opt = f"--reference {shlex.quote(str(ref_fa))}" if in_is_cram else ""

    if not skip_markdup and skip_if_already_marked:
        pre_dup = int(
            subprocess.check_output(
                f"{shlex.quote(samtools)} view -@ {min(8, MD_THREADS)} -c -f 0x400 {ref_opt} {shlex.quote(str(src_local))}",
                shell=True, text=True,
            ).strip()
        )
        if pre_dup > 0:
            log(f"SKIP_ALREADY_MARKED_UPSTREAM {ds} {item['id']}: upstream_0x400={pre_dup}")
            append_ledger({
                "status": "SKIPPED_ALREADY_MARKED_UPSTREAM",
                "dataset_id": ds,
                "item_id": item["id"],
                "source": used_source,
                "upstream_0x400_reads": pre_dup,
                "host": HOST_LABEL,
            })
            skip_markdup = True

    if skip_markdup:
        samtools_bin = resolve_tool("samtools")
        move_file_safe(src_local, dest_cram)
        crai_gdrive = f"{gdrive_rel}.crai" if gdrive_rel else None
        if crai_gdrive and gcs_exists(crai_gdrive):
            subprocess.run(
                [rclone, "--config", RCLONE_CONF, "copyto", f"{GCS_STAGE_REMOTE}/{crai_gdrive}", str(dest_crai)],
                check=True,
            )
        elif crai_gdrive and rclone_exists(crai_gdrive):
            subprocess.run(
                [rclone, "--config", RCLONE_CONF, "copyto", f"{GDRIVE_ROOT}/{crai_gdrive}", str(dest_crai)],
                check=True,
            )
        else:
            subprocess.run([samtools_bin, "index", "-@", str(MD_THREADS), str(dest_cram), str(dest_crai)], check=True)
        subprocess.run([samtools_bin, "quickcheck", str(dest_cram)], check=True)
        log(f"STAGED_NO_MARKDUP {ds} {item['id']} -> {dest_cram}")
        return dest_cram

    t0 = time.monotonic()
    before_total = int(
        subprocess.check_output(
            f"{shlex.quote(samtools)} view -@ {min(16, MD_THREADS)} -c {ref_opt} {shlex.quote(str(src_local))}",
            shell=True, text=True,
        ).strip()
    )

    stats_file = STATS_DIR / f"{dest_cram.name}.markdup.stats.txt"
    tmp_col = WORK_DIR / f"col_{item['id']}"
    tmp_sort = WORK_DIR / f"sort_{item['id']}"
    tmp_md = WORK_DIR / f"md_{item['id']}"
    tmp_out = WORK_DIR / f"{dest_cram.name}.md.cram"
    tmp_out_crai = pathlib.Path(f"{tmp_out}.crai")
    for p in (tmp_out, tmp_out_crai):
        p.unlink(missing_ok=True)

    cmd = (
        f"set -euo pipefail; "
        f"{shlex.quote(samtools)} collate -@ {MD_THREADS} -u -O {ref_opt} {shlex.quote(str(src_local))} {shlex.quote(str(tmp_col))} | "
        f"{shlex.quote(samtools)} fixmate -@ {MD_THREADS} -m -u - - | "
        f"{shlex.quote(samtools)} sort -@ {MD_THREADS} -m {SORT_MEM_PER_THREAD} -u -T {shlex.quote(str(tmp_sort))} - | "
        f"{shlex.quote(samtools)} markdup -@ {MD_THREADS} -S -d 2500 -f {shlex.quote(str(stats_file))} "
        f"-T {shlex.quote(str(tmp_md))} --reference {shlex.quote(str(ref_fa))} "
        f"-O cram,version=3.1,use_tok=0 --write-index - {shlex.quote(str(tmp_out))}"
    )
    log(f"MARKDUP {item['id']} ({MD_THREADS}t, ref={ref_fa.name}, before_reads={before_total})")
    subprocess.run(["bash", "-c", cmd], check=True)
    # Remove source right away to keep /scratch spacious
    src_local.unlink(missing_ok=True)

    subprocess.run([samtools, "quickcheck", str(tmp_out)], check=True)
    if not tmp_out_crai.is_file() or tmp_out_crai.stat().st_size <= 0:
        subprocess.run([samtools, "index", "-@", str(MD_THREADS), str(tmp_out), str(tmp_out_crai)], check=True)

    after_total = int(
        subprocess.check_output(
            f"{shlex.quote(samtools)} view -@ {min(16, MD_THREADS)} -c -T {shlex.quote(str(ref_fa))} {shlex.quote(str(tmp_out))}",
            shell=True, text=True,
        ).strip()
    )
    if after_total != before_total:
        raise RuntimeError(f"READ_COUNT_MISMATCH {item['id']}: before={before_total} != after={after_total}")
    after_dup = int(
        subprocess.check_output(
            f"{shlex.quote(samtools)} view -@ {min(16, MD_THREADS)} -c -f 0x400 -T {shlex.quote(str(ref_fa))} {shlex.quote(str(tmp_out))}",
            shell=True, text=True,
        ).strip()
    )
    move_file_safe(tmp_out_crai, dest_crai)
    move_file_safe(tmp_out, dest_cram)
    elapsed = round(time.monotonic() - t0, 2)
    dup_pct = round(100.0 * after_dup / max(1, after_total), 3)
    rec = {
        "status": "MARKED_OK",
        "dataset_id": ds,
        "item_id": item["id"],
        "source": used_source,
        "ref_fasta": str(ref_fa),
        "after_size_bytes": dest_cram.stat().st_size,
        "before_total_reads": before_total,
        "after_total_reads": after_total,
        "after_0x400_reads": after_dup,
        "after_0x400_pct": dup_pct,
        "wall_sec": elapsed,
        "host": HOST_LABEL,
    }
    append_ledger(rec)
    log(f"MARKED_OK {ds} {item['id']}: reads={after_total} 0x400={after_dup} ({dup_pct:.2f}%) {elapsed:.1f}s")
    return dest_cram


def upload_small_outputs(ds: str, claim_id: str) -> None:
    rclone = resolve_tool("rclone")
    run_root = CACHE_DIR / "runs" / ENGINE_TAG
    pairs = [
        (run_root / "calls" / ds, f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/calls/{ds}"),
        (run_root / "stats" / ds, f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/stats/{ds}"),
        (run_root / "soc" / ds, f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/soc/{ds}"),
    ]
    for loc, rem in pairs:
        if loc.is_dir():
            log(f"UPLOAD {loc} -> {rem}")
            subprocess.run([rclone, "--config", RCLONE_CONF, "copy", "--transfers=8", str(loc), rem], check=True)
    res_claim = run_root / "results" / claim_id
    if res_claim.is_dir():
        rem_res = f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/results/{claim_id}"
        log(f"UPLOAD {res_claim} ({ds}.*) -> {rem_res}")
        subprocess.run(
            [rclone, "--config", RCLONE_CONF, "copy", "--transfers=8", "--include", f"{ds}.*", str(res_claim), rem_res],
            check=True,
        )
    if LEDGER_PATH.is_file():
        subprocess.run(
            [rclone, "--config", RCLONE_CONF, "copyto", str(LEDGER_PATH),
             f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/logs/{LEDGER_PATH.name}"],
            check=True,
        )


def build_manifest_p1_p2_cohorts(
    selected_groups: set[str] | None = None,
    manifest_path: pathlib.Path | None = None,
) -> list[dict[str, Any]]:
    """Expand remaining non-SE-RNA P1/P2 cohorts dynamically from plane0_pods_manifest.json."""
    mpath = manifest_path or (STUDY_DIR / "config" / "plane0_pods_manifest.json")
    if not mpath.is_file():
        return []
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    active_meta: dict[str, dict[str, str]] = {}
    groups = selected_groups if selected_groups is not None else {"P1_P2_HYBRID"}
    for gname, gmap in P1_P2_GROUP_MAP.items():
        if gname in groups:
            for ds, meta in gmap.items():
                active_meta[ds] = {**meta, "group": gname}

    by_ds: dict[str, list[dict[str, Any]]] = {k: [] for k in active_meta}
    for it in manifest.get("items") or []:
        ds = str(it.get("dataset_id") or "")
        if ds not in by_ds:
            continue
        rec = str(it.get("transform_recipe") or "")
        if rec in ("STATIC_DOWNLOAD", "INPLACE_SYMLINK"):
            continue
        if rec in ("SRA_FGUMI_DUPLEX_CRAM", "SRA_FGUMI_SIMPLEX_CRAM", "SRA_TECH_FGUMI_SIMPLEX_CRAM") and ds != "C13-D4":
            continue
        dest = str(it.get("dest") or "")
        if not dest.endswith(".cram"):
            continue
        bn = pathlib.Path(dest).name
        meta = active_meta[ds]
        grp = meta["group"]
        entry: dict[str, Any] = {
            "id": str(it.get("id") or bn),
            "dest": f"a1_cram/{bn}",
            "gdrive": f"prestage/a1_cram/{bn}",
            "skip_if_already_marked": True,
        }
        if rec in ("SRA_FGUMI_DUPLEX_CRAM", "SRA_FGUMI_SIMPLEX_CRAM", "SRA_TECH_FGUMI_SIMPLEX_CRAM"):
            entry["skip_markdup"] = True
        if rec == "SRA_HISAT2_CRAM" and ds == "C17-D4":
            entry["skip_markdup"] = True
            entry["needs_hisat2_index"] = True
        if ds == "C04-D4":
            entry["gcs_prefer"] = f"prestage_markdup/a1_cram/{bn}"
        if grp in ("P1_P2_TIER2_CONVEYOR", "P1_P2_TIER3_GCS", "P1_P2_TIER3_SRA_CLOUD"):
            entry["allow_conveyor"] = True
        if rec in ("SRA_STREAM_BWA_CRAM", "BAM_REHEADER_COLLATE_BWA_CRAM"):
            entry["needs_bwa_index"] = True
        by_ds[ds].append(entry)

    out: list[dict[str, Any]] = []
    for ds, meta in active_meta.items():
        if by_ds[ds]:
            grp = meta["group"]
            cohort_entry: dict[str, Any] = {
                "dataset_id": ds,
                "pod_id": meta["pod_id"],
                "claim_id": meta["claim_id"],
                "ref_id": meta["ref_id"],
                "ref_file": meta["ref_file"],
                "group": grp,
                "wait_for_gdrive": grp in ("P1_P2_HYBRID", "P1_P2_TIER1_DRIVE"),
                "allow_conveyor": grp in ("P1_P2_TIER2_CONVEYOR", "P1_P2_TIER3_GCS", "P1_P2_TIER3_SRA_CLOUD"),
                "items": by_ds[ds],
            }
            if ds == "C17-D4":
                cohort_entry["skip_markdup"] = True
                cohort_entry["upload_unmarked_to_prestage"] = True
            out.append(cohort_entry)
    return out


def rsync_cohort_to_peer_gpu(
    ds: str,
    staged_files: list[pathlib.Path],
    peer_gpu_ip: str,
    peer_gpu_key: str,
    peer_gpu_dest_dir: str,
) -> None:
    """Internal VPC rsync of markdup'd C03-D4 CRAMs+CRAIs ($0 egress, zero Drive cap burn)."""
    if ds != "C03-D4" or not peer_gpu_ip or not staged_files:
        return
    ssh_cmd = f"ssh -i {shlex.quote(peer_gpu_key)} -o StrictHostKeyChecking=accept-new -o ConnectTimeout=15"
    subprocess.run(
        ["bash", "-c", f"{ssh_cmd} ubuntu@{shlex.quote(peer_gpu_ip)} 'mkdir -p {shlex.quote(peer_gpu_dest_dir)}'"],
        check=True,
    )
    srcs: list[str] = []
    for p in staged_files:
        srcs.append(str(p))
        crai = pathlib.Path(f"{p}.crai")
        if crai.is_file():
            srcs.append(str(crai))
    log(f"VPC_RSYNC {ds} ({len(srcs)} files) -> ubuntu@{peer_gpu_ip}:{peer_gpu_dest_dir}/")
    subprocess.run(
        ["rsync", "-a", "--partial", "-e", ssh_cmd, *srcs, f"ubuntu@{peer_gpu_ip}:{peer_gpu_dest_dir}/"],
        check=True,
    )
    sentinel_tmp = f"{peer_gpu_dest_dir}/.{ds}.vpc_rsync_done.tmp"
    sentinel = f"{peer_gpu_dest_dir}/.{ds}.vpc_rsync_done"
    subprocess.run(
        [
            "bash",
            "-c",
            f"{ssh_cmd} ubuntu@{shlex.quote(peer_gpu_ip)} "
            f"\"date -u +%Y-%m-%dT%H:%M:%SZ > {shlex.quote(sentinel_tmp)} && mv {shlex.quote(sentinel_tmp)} {shlex.quote(sentinel)}\"",
        ],
        check=True,
    )
    log(f"VPC_RSYNC_OK {ds} -> {peer_gpu_ip} (sentinel={sentinel})")


def upload_markdup_crams_to_gcs(
    ds: str,
    staged_files: list[pathlib.Path],
    *,
    skip_markdup: bool = False,
) -> None:
    """Upload every markdup'd CRAM, CRAI, and markdup stats file to GCS `prestage_markdup/`."""
    if skip_markdup or not staged_files:
        return
    if not gcs_stage_configured():
        log(f"UPLOAD_MARKDUP_GCS_SKIP {ds}: [gcs_stage] not configured in {RCLONE_CONF}")
        return
    rclone = resolve_tool("rclone")
    for p in staged_files:
        if not p.is_file() or p.stat().st_size <= 0:
            continue
        try:
            rel = p.relative_to(PRESTAGE_DIR).as_posix()
        except ValueError:
            rel = f"pods/{p.parent.name}/{p.name}"
        rem_rel = f"prestage_markdup/{rel}"
        rem = f"{GCS_STAGE_REMOTE}/{rem_rel}"
        local_sz = p.stat().st_size

        def _remote_exact_size(target: str) -> int:
            chk_r = subprocess.run(
                [rclone, "--config", RCLONE_CONF, "lsjson", target],
                capture_output=True, text=True, check=False,
            )
            if chk_r.returncode == 0 and chk_r.stdout.strip():
                try:
                    arr = json.loads(chk_r.stdout)
                    if isinstance(arr, list) and len(arr) == 1:
                        return int(arr[0].get("Size", -1))
                except ValueError:
                    pass
            return -1

        drive_rem = f"{GDRIVE_ROOT}/{rem_rel}"
        if _remote_exact_size(drive_rem) == local_sz:
            log(f"UPLOAD_MARKDUP_ALREADY_ON_DRIVE {ds} {p.name} -> {rem_rel} ({local_sz} B)")
            append_ledger({
                "status": "UPLOAD_MARKDUP_GCS_OK",
                "dataset_id": ds,
                "file": p.name,
                "gcs_rel": rem_rel,
                "bytes": local_sz,
                "reused_drive_existing": True,
                "host": HOST_LABEL,
            })
            continue

        need_upload = (_remote_exact_size(rem) != local_sz)
        if need_upload:
            log(f"UPLOAD_MARKDUP_GCS {ds} {p.name} ({local_sz/1e9:.2f} GB) -> {rem_rel}")
            subprocess.run(
                [rclone, "--config", RCLONE_CONF, "copyto",
                 str(p), rem],
                check=True,
            )
        rem_sz = _remote_exact_size(rem)
        if rem_sz != local_sz:
            raise RuntimeError(f"GCS_SIZE_MISMATCH {rem_rel}: local={local_sz} remote={rem_sz}")
        crai = pathlib.Path(f"{p}.crai")
        if crai.is_file() and crai.stat().st_size > 0:
            crai_sz = crai.stat().st_size
            if need_upload or (
                _remote_exact_size(f"{rem}.crai") != crai_sz
                and _remote_exact_size(f"{drive_rem}.crai") != crai_sz
            ):
                subprocess.run([rclone, "--config", RCLONE_CONF, "copyto", str(crai), f"{rem}.crai"], check=True)
        stats_f = STATS_DIR / f"{p.name}.markdup.stats.txt"
        if stats_f.is_file() and stats_f.stat().st_size > 0:
            stats_sz = stats_f.stat().st_size
            stats_rel = f"prestage_markdup/markdup_stats/{stats_f.name}"
            if need_upload or (
                _remote_exact_size(f"{GCS_STAGE_REMOTE}/{stats_rel}") != stats_sz
                and _remote_exact_size(f"{GDRIVE_ROOT}/{stats_rel}") != stats_sz
            ):
                subprocess.run(
                    [rclone, "--config", RCLONE_CONF, "copyto", str(stats_f),
                     f"{GCS_STAGE_REMOTE}/{stats_rel}"],
                    check=True,
                )
        append_ledger({
            "status": "UPLOAD_MARKDUP_GCS_OK",
            "dataset_id": ds,
            "file": p.name,
            "gcs_rel": rem_rel,
            "bytes": local_sz,
            "reused_existing": not need_upload,
            "host": HOST_LABEL,
        })
        log(f"UPLOAD_MARKDUP_GCS_OK {ds} {p.name} -> {rem_rel} ({local_sz} B)")


def upload_unmarked_crams_to_prestage(
    ds: str,
    staged_files: list[pathlib.Path],
) -> None:
    """Upload unmarked SE RNA-Seq CRAMs+CRAIs to GCS `prestage/` so relay mirrors to Drive."""
    if not staged_files:
        return
    if not gcs_stage_configured():
        log(f"UPLOAD_PRESTAGE_GCS_SKIP {ds}: [gcs_stage] not configured in {RCLONE_CONF}")
        return
    rclone = resolve_tool("rclone")

    def _remote_exact_size(target: str) -> int:
        chk_r = subprocess.run(
            [rclone, "--config", RCLONE_CONF, "lsjson", target],
            capture_output=True, text=True, check=False,
        )
        if chk_r.returncode == 0 and chk_r.stdout.strip():
            try:
                arr = json.loads(chk_r.stdout)
                if isinstance(arr, list) and len(arr) == 1:
                    return int(arr[0].get("Size", -1))
            except ValueError:
                pass
        return -1

    for p in staged_files:
        if not p.is_file() or p.stat().st_size <= 0:
            continue
        try:
            rel = p.relative_to(PRESTAGE_DIR).as_posix()
        except ValueError:
            rel = f"a1_cram/{p.name}"
        rem_rel = f"prestage/{rel}"
        rem = f"{GCS_STAGE_REMOTE}/{rem_rel}"
        drive_rem = f"{GDRIVE_ROOT}/{rem_rel}"
        local_sz = p.stat().st_size
        if _remote_exact_size(drive_rem) == local_sz:
            log(f"UPLOAD_PRESTAGE_ALREADY_ON_DRIVE {ds} {p.name} -> {rem_rel} ({local_sz} B)")
            continue
        need_upload = (_remote_exact_size(rem) != local_sz)
        if need_upload:
            log(f"UPLOAD_PRESTAGE_GCS {ds} {p.name} ({local_sz/1e9:.2f} GB) -> {rem_rel}")
            subprocess.run([rclone, "--config", RCLONE_CONF, "copyto", str(p), rem], check=True)
        rem_sz = _remote_exact_size(rem)
        if rem_sz != local_sz:
            raise RuntimeError(f"GCS_SIZE_MISMATCH {rem_rel}: local={local_sz} remote={rem_sz}")
        crai = pathlib.Path(f"{p}.crai")
        if crai.is_file() and crai.stat().st_size > 0:
            crai_sz = crai.stat().st_size
            if need_upload or (
                _remote_exact_size(f"{rem}.crai") != crai_sz
                and _remote_exact_size(f"{drive_rem}.crai") != crai_sz
            ):
                subprocess.run([rclone, "--config", RCLONE_CONF, "copyto", str(crai), f"{rem}.crai"], check=True)
        append_ledger({
            "status": "UPLOAD_PRESTAGE_GCS_OK",
            "dataset_id": ds,
            "file": p.name,
            "gcs_rel": rem_rel,
            "bytes": local_sz,
            "reused_existing": not need_upload,
            "host": HOST_LABEL,
        })
        log(f"UPLOAD_PRESTAGE_GCS_OK {ds} {p.name} -> {rem_rel} ({local_sz} B)")


def upload_high_dup_crams(ds: str, staged_files: list[pathlib.Path]) -> None:
    """Upload markdup'd CRAMs+CRAIs only for high-dup (>5%) Hybrid P1/P2 cohorts."""
    if ds not in HIGH_DUP_RETURN_COHORTS:
        return
    rclone = resolve_tool("rclone")
    for p in staged_files:
        rel_dir = "a1_cram" if "a1_cram" in p.parts else f"pods/{p.parent.name}"
        rem = f"{GDRIVE_ROOT}/markdup_return/{rel_dir}/{p.name}"
        log(f"UPLOAD_HIGH_DUP_CRAM {p.name} -> {rem}")
        subprocess.run([rclone, "--config", RCLONE_CONF, "copyto", "--drive-chunk-size=64M", str(p), rem], check=True)
        crai = pathlib.Path(f"{p}.crai")
        if crai.is_file():
            subprocess.run([rclone, "--config", RCLONE_CONF, "copyto", str(crai), f"{rem}.crai"], check=True)


def run_cohort(
    c: dict[str, Any],
    state: dict[str, Any],
    *,
    peer_gpu_ip: str = "",
    peer_gpu_key: str = "",
    peer_gpu_dest_dir: str = "",
    do_upload_high_dup_crams: bool = False,
    do_upload_markdup_gcs: bool = False,
    selective_arm_a: bool = False,
    full_autosome_arm_a: bool = False,
    reuse_staged: bool = False,
    resume_from_gcs: bool = False,
    keep_dests: set[str] | None = None,
) -> str:
    ds = c["dataset_id"]
    pod = c["pod_id"]
    claim = c["claim_id"]
    log(f"=== COHORT START {ds} (pod={pod}) ===")
    state["current_dataset"] = ds
    write_status(state)

    staged_files: list[pathlib.Path] = []
    all_items = list(c["items"]) + list(c.get("partner_items") or [])
    try:
        for it in all_items:
            ref_name = it.get("ref_file_override") or c["ref_file"]
            ref_fa = REF_DIR / ref_name
            if not ref_fa.is_file():
                raise RuntimeError(f"Missing ref FASTA: {ref_fa}")
            p = download_and_markdup_item(
                ds,
                it,
                ref_fa,
                wait_for_gdrive=bool(c.get("wait_for_gdrive")),
                skip_markdup=bool(it.get("skip_markdup", c.get("skip_markdup"))),
                reuse_if_staged=bool(reuse_staged or it.get("reuse_if_staged")),
                allow_conveyor=bool(it.get("allow_conveyor", c.get("allow_conveyor"))),
                skip_if_already_marked=bool(it.get("skip_if_already_marked", c.get("skip_if_already_marked"))),
            )
            staged_files.append(p)
    except FileNotFoundError as exc:
        if "GDRIVE_NOT_READY" in str(exc):
            log(f"SKIP_NOT_READY {ds}: {exc}")
            for p in staged_files:
                if keep_dests and str(p) in keep_dests:
                    continue
                p.unlink(missing_ok=True)
                pathlib.Path(f"{p}.crai").unlink(missing_ok=True)
            return "SKIPPED_GDRIVE_NOT_READY"
        raise

    if peer_gpu_ip and peer_gpu_key and ds == "C03-D4":
        rsync_cohort_to_peer_gpu(ds, staged_files, peer_gpu_ip, peer_gpu_key, peer_gpu_dest_dir)

    py_bin = "/scratch/conda/bin/python" if pathlib.Path("/scratch/conda/bin/python").is_file() else sys.executable
    env = dict(os.environ)
    env["PYTHONPATH"] = str(STUDY_DIR)
    env["STUDY_CACHE_DIR"] = str(CACHE_DIR)
    env["PATH"] = f"/scratch/conda/bin:/scratch/vt_bin:/scratch/conda-soc/bin:{env.get('PATH', '')}"
    if not full_autosome_arm_a:
        env["VARDICTRUST_ARM_A_STRATUM3"] = "1"

    if resume_from_gcs and gcs_stage_configured():
        rclone = resolve_tool("rclone")
        for sub in ("calls", "stats"):
            rem = f"{GCS_STAGE_REMOTE}/resume_markdup/{ds}/{sub}/"
            chk = subprocess.run([rclone, "--config", RCLONE_CONF, "lsf", rem], capture_output=True, text=True, check=False)
            if chk.returncode == 0 and chk.stdout.strip():
                loc = CACHE_DIR / "runs" / ENGINE_TAG / sub / ds
                loc.mkdir(parents=True, exist_ok=True)
                log(f"RESUME_PULL_GCS {rem} -> {loc}")
                subprocess.run([rclone, "--config", RCLONE_CONF, "copy", "--transfers=8", rem, str(loc)], check=True)

    cmd = [
        py_bin, "-m", "lib.oci_colocated_orchestrator", "compute-pod",
        "--pod", pod, "--datasets", ds,
    ]
    if not resume_from_gcs:
        cmd.append("--force-rerun")
    cmd.extend([
        "--no-unseen-soc",
        "--manifest", str(STUDY_DIR / "config" / "plane0_pods_manifest.json"),
        "--cache-dir", str(CACHE_DIR),
        "--engine-tag", ENGINE_TAG,
        "--vardictrust-bin", str(BASELINE_BIN),
        "--compute-only", "--lock-held",
    ])
    if selective_arm_a:
        cmd.extend(["--arms", "Arm_A"])
    log(f"CALLING+SCORING {ds}: {' '.join(cmd)}")
    subprocess.run(cmd, cwd=str(STUDY_DIR), env=env, check=True)

    # Verify non-empty VCFs produced before upload
    vcfs = list((CACHE_DIR / "runs" / ENGINE_TAG / "calls" / ds).glob("*.vcf.gz"))
    if not vcfs or all(v.stat().st_size < 100 for v in vcfs):
        raise RuntimeError(f"No non-empty VCF outputs produced for {ds}")

    upload_small_outputs(ds, claim)
    if do_upload_markdup_gcs:
        if c.get("upload_unmarked_to_prestage"):
            upload_unmarked_crams_to_prestage(ds, staged_files)
        else:
            upload_markdup_crams_to_gcs(ds, staged_files, skip_markdup=bool(c.get("skip_markdup")))
    if do_upload_high_dup_crams:
        upload_high_dup_crams(ds, staged_files)
    # Clean CRAMs from scratch to keep headroom generous (preserving partner CRAMs still needed later)
    for p in staged_files:
        if keep_dests and str(p) in keep_dests:
            log(f"KEEP_PARTNER_STAGED {ds} -> {p}")
            continue
        p.unlink(missing_ok=True)
        pathlib.Path(f"{p}.crai").unlink(missing_ok=True)
    log(f"=== COHORT DONE {ds} (vcfs={len(vcfs)}) ===")
    return "DONE"


def main() -> int:
    global ENGINE_TAG
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine-tag", default=ENGINE_TAG, help="Output/Drive runs/<engine_tag>/ folder (default: v1.3.x-baseline-markdup)")
    ap.add_argument("--datasets", default=None, help="Optional comma-separated subset (supports WGS_WAVE1, WGS_WAVE2_EQUALITY, WGS_ALL, P1_P2_ALL, and P1_P2_* aliases)")
    ap.add_argument("--include-hybrid-p1-p2", action="store_true", help="Append the 5 Drive-ready P1/P2 cohorts")
    ap.add_argument("--upload-high-dup-crams", action="store_true", help="Upload >5% dup markdup'd CRAMs to markdup_return/")
    ap.add_argument("--upload-markdup-gcs", action="store_true", help="Upload ALL markdup'd CRAMs+CRAIs+stats to GCS prestage_markdup/")
    ap.add_argument("--selective-arm-a", action="store_true", help="Run Arm_A only (w18-w22 Selective Arm_A)")
    ap.add_argument("--full-autosome-arm-a", action="store_true", help="Run full 22-autosome Arm_A instead of default 3-contig stratum (VARDICTRUST_ARM_A_STRATUM3=1)")
    ap.add_argument("--reuse-staged", action="store_true", help="Reuse existing quickcheck-valid CRAM+CRAI in prestage")
    ap.add_argument("--resume-from-gcs", action="store_true", help="Pull clean markdup shards from GCS resume_markdup/<ds>/ and omit --force-rerun")
    ap.add_argument("--manifest", default=None, help="Optional manifest path override (for --dry-run)")
    ap.add_argument("--dry-run", action="store_true", help="Print expanded cohort list and item counts without touching cloud or binaries")
    ap.add_argument("--peer-gpu-ip", default="", help="Internal VPC IP of g2-standard-16 for C03-D4 rsync")
    ap.add_argument("--peer-gpu-ssh-key", default="/run/vardictrust-rclone/peer_ed25519")
    ap.add_argument(
        "--peer-gpu-dest-dir",
        default="/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/pods/P7",
    )
    ap.add_argument("--no-poweroff", action="store_true")
    args = ap.parse_args()
    ENGINE_TAG = args.engine_tag

    wgs_wave1_ids = {c["dataset_id"] for c in COHORTS}
    wgs_wave2_eq_ids = {c["dataset_id"] for c in OPTIONAL_LOW_DUP_WGS_COHORTS} | {c["dataset_id"] for c in WGS_AVITI_COHORTS}
    raw_sel = {x.strip() for x in args.datasets.split(",") if x.strip()} if args.datasets else None
    selected_groups: set[str] = set()
    if args.include_hybrid_p1_p2:
        selected_groups.add("P1_P2_HYBRID")
    if raw_sel is not None:
        if "WGS_ALL" in raw_sel:
            raw_sel.discard("WGS_ALL")
            raw_sel |= wgs_wave1_ids | wgs_wave2_eq_ids
        if "WGS_WAVE1" in raw_sel:
            raw_sel.discard("WGS_WAVE1")
            raw_sel |= wgs_wave1_ids
        if "WGS_WAVE2_EQUALITY" in raw_sel:
            raw_sel.discard("WGS_WAVE2_EQUALITY")
            raw_sel |= wgs_wave2_eq_ids
        if "P1_P2_ALL" in raw_sel:
            raw_sel.discard("P1_P2_ALL")
            selected_groups |= set(P1_P2_GROUP_MAP.keys())
            raw_sel |= set(ALL_P1_P2_COHORTS.keys())
        for gname, gmap in P1_P2_GROUP_MAP.items():
            if gname in raw_sel:
                raw_sel.discard(gname)
                selected_groups.add(gname)
                raw_sel |= set(gmap.keys())
        for gname, gmap in P1_P2_GROUP_MAP.items():
            if raw_sel & set(gmap.keys()):
                selected_groups.add(gname)

    all_cohorts = list(COHORTS)
    if args.datasets:
        all_cohorts.extend(OPTIONAL_LOW_DUP_WGS_COHORTS)
        all_cohorts.extend(WGS_AVITI_COHORTS)
    if selected_groups:
        manifest_override = pathlib.Path(args.manifest) if args.manifest else None
        all_cohorts.extend(build_manifest_p1_p2_cohorts(selected_groups, manifest_path=manifest_override))

    sel: set[str] | None = raw_sel
    todo = [c for c in all_cohorts if sel is None or c["dataset_id"] in sel]

    if args.dry_run:
        tot_items = 0
        print(f"DRY_RUN cohorts={len(todo)} groups={sorted(selected_groups)}")
        for c in todo:
            n_it = len(c.get("items") or [])
            tot_items += n_it
            n_skip = sum(1 for x in (c.get("items") or []) if x.get("skip_markdup"))
            n_conv = sum(1 for x in (c.get("items") or []) if x.get("allow_conveyor"))
            n_gcs_p = sum(1 for x in (c.get("items") or []) if x.get("gcs_prefer"))
            print(
                f"  {c['dataset_id']:8s} pod={c['pod_id']:3s} grp={c.get('group', 'WGS'):21s} "
                f"items={n_it:3d} skip_md={n_skip:2d} conveyor={n_conv:2d} gcs_prefer={n_gcs_p:2d} ref={c['ref_file']}"
            )
        print(f"DRY_RUN total_items={tot_items}")
        return 0

    # Verify exact locked baseline binaries
    b_sha = sha256_file(BASELINE_BIN)
    g_sha = sha256_file(GATE_G_BIN)
    if b_sha != EXPECTED_BASELINE_SHA:
        raise RuntimeError(f"Baseline binary sha mismatch: {b_sha} != {EXPECTED_BASELINE_SHA}")
    if g_sha != EXPECTED_GATE_G_SHA:
        raise RuntimeError(f"Gate-G binary sha mismatch: {g_sha} != {EXPECTED_GATE_G_SHA}")
    log(f"VERIFIED baseline binaries: {b_sha[:12]} / {g_sha[:12]}")
    state: dict[str, Any] = {
        "state": "RUNNING",
        "host": HOST_LABEL,
        "completed": [],
        "skipped": [],
        "failed": [],
        "current_dataset": "",
    }
    write_status(state)

    for idx, c in enumerate(todo):
        ds = c["dataset_id"]
        keep_dests = {
            str(PRESTAGE_DIR / pit["dest"])
            for later in todo[idx + 1 :]
            for pit in (later.get("partner_items") or [])
        }
        try:
            res = run_cohort(
                c,
                state,
                peer_gpu_ip=args.peer_gpu_ip,
                peer_gpu_key=args.peer_gpu_ssh_key,
                peer_gpu_dest_dir=args.peer_gpu_dest_dir,
                do_upload_high_dup_crams=args.upload_high_dup_crams,
                do_upload_markdup_gcs=args.upload_markdup_gcs,
                selective_arm_a=args.selective_arm_a,
                full_autosome_arm_a=args.full_autosome_arm_a,
                reuse_staged=args.reuse_staged,
                resume_from_gcs=args.resume_from_gcs,
                keep_dests=keep_dests,
            )
            if res == "DONE":
                state["completed"].append(ds)
            else:
                state["skipped"].append({ds: res})
        except Exception as exc:
            log(f"ERROR {ds}: {exc}")
            state["failed"].append({"dataset_id": ds, "error": str(exc)[-600:]})
            write_status(state)
            raise
        write_status(state)

    state["state"] = "ALL_DONE"
    state["current_dataset"] = ""
    write_status(state)
    rclone = resolve_tool("rclone")
    subprocess.run(
        [rclone, "--config", RCLONE_CONF, "copyto", str(STATUS_PATH),
         f"{GDRIVE_ROOT}/runs/{ENGINE_TAG}/logs/{STATUS_PATH.name}"],
        check=False,
    )
    if not args.no_poweroff:
        log("ALL_DONE -> poweroff")
        subprocess.run(["sudo", "poweroff"], check=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
