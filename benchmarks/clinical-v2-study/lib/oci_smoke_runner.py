#!/usr/bin/env python3
"""
2-Stage Pre-Burst Live OCI Infrastructure Smoke Gate (`smoke-live`, <$0.06, ~15 min)
for the VarDictRust clinical-v2-study.

Validates the entire OCI burst architecture end-to-end before launching full Phase-1 waves:
- Stage S0 (VCN Intra-Subnet Security List Pre-Flight): Idempotently ensures TCP port 22
  ingress from `infra.vcn_cidr` (`10.42.0.0/16`) on the VCN security list so private
  `10.42.1.x -> 10.42.1.y` SSH/rsync works without public-IP hairpin.
- Stage S1 (Live On-Demand Head Node — A1.Flex probed first, 1 OCPU / 4 GB E5.Flex
  `$0.038/hr` fallback, kept running via `--keep-head` default True so $0 wasted):
  verifies `cloud-init`, `16 MiB` `0700` RAM `tmpfs`, Head binaries (`rclone`, `samtools`,
  `pigz`, `zstd`, `oci`), `vardictrust-deadman.service`, home `0400` SSH OAuth + peer-ledger
  push, live `PAUSED_OAUTH_WAIT` fault injection & auto-resume, and `--auth instance_principal`
  `.tar.zst` put/head/delete against Always-Free Object Storage (`<= 9_000_000_000` B cap).
- Stage S2 (2 OCPU / 16 GB Preemptible `compute_x86` Canary + 50 GB @ 20 VPU Block Volume):
  verifies `Plane 0`/`Plane 1` binaries + Docker `data-root`, builds & `@SQ M5`-verifies a
  real CRAM 3.1 + `.crai` from git-tracked `VarDictJava` `172T_S8` reads on the 50 GB volume,
  verifies private-VCN TCP 22 reachability to Head VM, triggers Instance-Principal
  `vardictrust-oci-self-terminate.sh` (`TERMINATED` + 0 orphan worker boot volumes), executes
  `20 -> 0 VPU` downgrade + zero-copy re-attach to Head VM, uploads to `_oci_smoke/` on Google
  Drive with `64M` chunks + `verify_bundle_remote_md5_and_sq_m5`, purges `_oci_smoke/`, and
  detaches & deletes the 50 GB smoke volume (`--force`) with fail-closed `finally:` cleanup.

Design invariants:
- Zero `import oci` SDK dependency: all OCI calls go through `lib.oci_control_plane.OciCliRunner`.
- Smoke Block Volume mounts at `/mnt/media_backups/oci_volumes/smoke_s2` (passing
  `validate_media_backups_path` while NEVER shadowing `/mnt/media_backups/vardictrust-clinical-v2-study-cache`
  or the RAM `tmpfs` at `.../xdg_config/rclone`).
"""

from __future__ import annotations

import base64
from dataclasses import dataclass
import io
import ipaddress
import json
import os
from pathlib import Path
import secrets
import shlex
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
    REPO_ROOT,
    validate_media_backups_path,
)
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    resolve_rclone_config_path,
)
from lib.modal_plane0_burst import redact_secret_text  # noqa: E402
from lib.oci_always_free_drain import (  # noqa: E402
    MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES,
    select_drain_head_shape_and_ad,
)
from lib.oci_control_plane import (  # noqa: E402
    DEFAULT_PHOENIX_AARCH64_IMAGE_OCID,
    DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
    PHOENIX_ADS,
    OciCliRunner,
    OciInfraManifest,
    OciSpendLedger,
    compute_block_volume_cost_usd,
    compute_vm_hourly_usd,
    scale_block_volume_vpu,
)
from lib.oci_lifecycle_guard import A1_PERMANENT_BOOT_GB  # noqa: E402
from lib.oci_vm_bootstrap import (  # noqa: E402
    MAX_DRAIN_X86_DEADMAN_SEC,
    REMOTE_TMPFS_RCLONE_CONF,
    REMOTE_TMPFS_RCLONE_DIR,
    assert_cloud_init_has_no_secrets,
    push_rclone_conf_and_ledgers_to_vm_tmpfs,
    render_worker_cloud_init,
)

# Smoke gate resource bounds & constants
SMOKE_MAX_BUDGET_USD: float = 0.25
SMOKE_CANARY_VOLUME_GB: int = 50
SMOKE_CANARY_VOLUME_VPUS: int = 20
SMOKE_CANARY_WORKER_OCPUS: int = 2
SMOKE_CANARY_WORKER_MEM_GBS: int = 16
SMOKE_CANARY_WORKER_BOOT_GB: int = 50
SMOKE_CANARY_WORKER_RUNTIME_MAX_SEC: int = 3600
SMOKE_CANARY_FALLBACK_CANDIDATES: tuple[tuple[str, bool], ...] = (
    ("VM.Standard.E5.Flex", True),
    ("VM.Standard3.Flex", True),
    ("VM.Standard.E3.Flex", True),
)
SMOKE_VOLUME_LABEL: str = "vt_smoke"
SMOKE_VOLUME_MOUNT_DIR: str = "/mnt/media_backups/oci_volumes/smoke_s2"
SMOKE_REMOTE_PREFIX_SUFFIX: str = "_oci_smoke"
DEFAULT_SMOKE_OBJECT_STORAGE_BUCKET: str = "vt-clinical-v2-free"
DEFAULT_SMOKE_OBJECT_STORAGE_NAMESPACE: str = "axwlaaa2nx28"

REQUIRED_HEAD_BINARIES: tuple[str, ...] = ("rclone", "samtools", "pigz", "zstd", "oci")
REQUIRED_WORKER_BINARIES: tuple[str, ...] = (
    "bwa",
    "fgumi",
    "samtools",
    "minimap2",
    "hisat2",
    "fasterq-dump",
    "rtg",
    "truvari",
    "aardvark",
    "java",
    "Rscript",
    "perl",
    "docker",
    "oci",
)

_TERMINATED_STATES: frozenset[str] = frozenset({"TERMINATED", "TERMINATING"})
_HEAD_ROLES: frozenset[str] = frozenset({"drain_head", "drain_a1", "drain_x86"})
_STUDY_SYNC_ENTRIES: tuple[str, ...] = (
    "lib",
    "scripts",
    "config",
    "env",
    "reproduce_study.sh",
    "pyproject.toml",
    "uv.lock",
)
_REPO_HARNESS_SYNC_ENTRIES: tuple[str, ...] = (
    "harness/confusion_ratchet.py",
    "harness/compare_vcf.py",
    "harness/perf_budget.py",
    "harness/courtesy.sh",
    "harness/sysscope.sh",
)


@dataclass(frozen=True)
class StageS0SecurityListReceipt:
    """Receipt for Stage S0 intra-VCN TCP 22 ingress security-list pre-flight."""

    security_list_ocid: str
    vcn_cidr: str
    rule_already_present: bool
    rule_added: bool
    total_ingress_rules: int
    dry_run: bool
    ok: bool


@dataclass(frozen=True)
class StageS1HeadNodeReceipt:
    """Receipt for Stage S1 On-Demand Head VM, tmpfs OAuth fault-injection, and Object Storage smoke."""

    instance_ocid: str
    reused_existing: bool
    availability_domain: str
    shape: str
    role: str
    ocpus: int
    memory_gbs: int
    hourly_usd: float
    public_ip: str
    private_ip: str
    tmpfs_verified: bool
    binaries_verified: tuple[str, ...]
    deadman_active: bool
    oauth_push_ok: bool
    oauth_fault_injection_paused_verified: bool
    oauth_fault_injection_resumed_verified: bool
    object_storage_bucket: str
    object_storage_namespace: str
    object_storage_live_bytes: int
    object_storage_put_delete_verified: bool
    dry_run: bool
    ok: bool


@dataclass(frozen=True)
class StageS2WorkerCanaryReceipt:
    """Receipt for Stage S2 2-OCPU Preemptible worker canary, 50 GB BV handoff, and Drive verification."""

    skipped: bool
    worker_ocid: str
    smoke_volume_ocid: str
    availability_domain: str
    shape: str
    ocpus: int
    memory_gbs: int
    preemptible: bool
    binaries_verified: tuple[str, ...]
    docker_data_root_verified: bool
    cram_sq_m5_verified: bool
    private_vcn_ssh_to_head_verified: bool
    self_terminated_verified: bool
    orphan_worker_boot_volumes: int
    vpu_downgraded_to_zero: bool
    head_reattach_verified: bool
    drive_upload_md5_sq_m5_verified: bool
    drive_smoke_cleaned: bool
    smoke_volume_deleted: bool
    dry_run: bool
    ok: bool


@dataclass(frozen=True)
class OciLiveSmokeReport:
    """Unified structured receipt for the 2-stage OCI pre-burst `smoke-live` gate."""

    stage_s0: StageS0SecurityListReceipt
    stage_s1: StageS1HeadNodeReceipt
    stage_s2: StageS2WorkerCanaryReceipt
    keep_head: bool
    head_kept_ocid: str | None
    projected_smoke_usd: float
    recorded_smoke_usd: float
    elapsed_sec: float
    cleanup_actions: tuple[str, ...]
    leaked_worker_vms: int
    leaked_smoke_volumes: int
    dry_run: bool
    ok: bool
    warnings: tuple[str, ...] = ()


def resolve_object_storage_config(
    cache_dir: Path | str,
    *,
    bucket: str = "",
    namespace: str = "",
) -> tuple[str, str]:
    """
    Resolve Always-Free Object Storage `(bucket, namespace)` from explicit CLI arguments,
    `$CACHE_DIR/xdg_config/oci/bootstrap_state.json`, or verified tenancy defaults.
    """
    bkt = str(bucket or "").strip()
    ns = str(namespace or "").strip()
    if bkt and ns:
        return bkt, ns

    base_cache = validate_media_backups_path(cache_dir, label="oci_smoke_cache_dir")
    state_path = base_cache / "xdg_config" / "oci" / "bootstrap_state.json"
    if state_path.is_file():
        try:
            raw = json.loads(state_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            raw = {}
        if isinstance(raw, Mapping):
            os_obj = raw.get("object_storage") if isinstance(raw.get("object_storage"), Mapping) else {}
            if not bkt:
                for cand in (
                    raw.get("object_storage_bucket"),
                    raw.get("always_free_bucket"),
                    raw.get("bucket_name"),
                    raw.get("bucket"),
                    os_obj.get("bucket"),
                    os_obj.get("bucket_name"),
                    os_obj.get("name"),
                ):
                    if isinstance(cand, str) and cand.strip():
                        bkt = cand.strip()
                        break
            if not ns:
                for cand in (
                    raw.get("object_storage_namespace"),
                    raw.get("namespace"),
                    raw.get("namespace_name"),
                    os_obj.get("namespace"),
                    os_obj.get("namespace_name"),
                ):
                    if isinstance(cand, str) and cand.strip():
                        ns = cand.strip()
                        break

    return (
        bkt or DEFAULT_SMOKE_OBJECT_STORAGE_BUCKET,
        ns or DEFAULT_SMOKE_OBJECT_STORAGE_NAMESPACE,
    )


def _as_list(resp: Mapping[str, Any] | None) -> list[dict[str, Any]]:
    if not isinstance(resp, Mapping):
        return []
    data = resp.get("data")
    if not isinstance(data, list):
        return []
    return [row for row in data if isinstance(row, dict)]


def _extract_data_dict(resp: Mapping[str, Any] | None) -> Mapping[str, Any]:
    if not isinstance(resp, Mapping):
        return {}
    data = resp.get("data")
    return data if isinstance(data, Mapping) else {}


def _port_range_contains(port_range: Any, port: int) -> bool:
    if port_range is None:
        return True
    if not isinstance(port_range, Mapping):
        return False
    try:
        p_min = int(port_range.get("min"))
        p_max = int(port_range.get("max"))
    except (TypeError, ValueError):
        return False
    return p_min <= port <= p_max


def _rule_allows_vcn_ssh(rule: Mapping[str, Any], vcn_cidr: str) -> bool:
    source = str(rule.get("source") or "").strip()
    if source not in (vcn_cidr, "0.0.0.0/0"):
        return False
    proto = str(rule.get("protocol") or "").strip().lower()
    if proto == "all":
        return True
    if proto != "6":
        return False
    tcp = rule.get("tcp-options") if "tcp-options" in rule else rule.get("tcpOptions")
    if tcp is None:
        return True
    if not isinstance(tcp, Mapping):
        return False
    dpr = tcp.get("destination-port-range") if "destination-port-range" in tcp else tcp.get("destinationPortRange")
    return _port_range_contains(dpr, 22)


def _normalize_port_range(raw: Any) -> dict[str, int] | None:
    if not isinstance(raw, Mapping):
        return None
    if raw.get("min") is None or raw.get("max") is None:
        return None
    return {"min": int(raw["min"]), "max": int(raw["max"])}


def _normalize_l4_options(raw: Any) -> dict[str, Any] | None:
    if not isinstance(raw, Mapping):
        return None
    out: dict[str, Any] = {}
    dpr = _normalize_port_range(
        raw.get("destination-port-range") if "destination-port-range" in raw else raw.get("destinationPortRange")
    )
    spr = _normalize_port_range(
        raw.get("source-port-range") if "source-port-range" in raw else raw.get("sourcePortRange")
    )
    if dpr is not None:
        out["destinationPortRange"] = dpr
    if spr is not None:
        out["sourcePortRange"] = spr
    return out or None


def _normalize_icmp_options(raw: Any) -> dict[str, int] | None:
    if not isinstance(raw, Mapping):
        return None
    if raw.get("type") is None:
        return None
    out: dict[str, int] = {"type": int(raw["type"])}
    if raw.get("code") is not None:
        out["code"] = int(raw["code"])
    return out


def _normalize_ingress_rule_for_cli_update(rule: Mapping[str, Any]) -> dict[str, Any]:
    """
    Convert an OCI `security-list get` ingress rule into clean camelCase JSON accepted by
    `oci network security-list update --ingress-security-rules`, omitting null optional fields.
    """
    out: dict[str, Any] = {
        "isStateless": bool(rule.get("is-stateless", rule.get("isStateless", False))),
        "protocol": str(rule.get("protocol") or ""),
        "source": str(rule.get("source") or ""),
    }
    src_type = rule.get("source-type") if "source-type" in rule else rule.get("sourceType")
    if src_type:
        out["sourceType"] = str(src_type)
    desc = rule.get("description")
    if desc is not None and str(desc).strip():
        out["description"] = str(desc)

    tcp = _normalize_l4_options(rule.get("tcp-options") if "tcp-options" in rule else rule.get("tcpOptions"))
    if tcp is not None:
        out["tcpOptions"] = tcp
    udp = _normalize_l4_options(rule.get("udp-options") if "udp-options" in rule else rule.get("udpOptions"))
    if udp is not None:
        out["udpOptions"] = udp
    icmp = _normalize_icmp_options(rule.get("icmp-options") if "icmp-options" in rule else rule.get("icmpOptions"))
    if icmp is not None:
        out["icmpOptions"] = icmp
    return out


def ensure_intra_vcn_ssh_ingress(
    oci_runner: OciCliRunner,
    infra: OciInfraManifest,
    *,
    dry_run: bool = False,
) -> StageS0SecurityListReceipt:
    """
    Stage S0: Idempotently ensure the VCN security list permits TCP port 22 ingress from
    `infra.vcn_cidr` (`10.42.0.0/16`) so private-VCN `10.42.1.x -> 10.42.1.y` SSH/rsync
    succeeds without public-IP hairpin, preserving all existing ingress rules.
    """
    vcn_cidr = str(infra.vcn_cidr or "10.42.0.0/16").strip()
    sl_ocid = str(infra.default_security_list_ocid or "").strip()

    if dry_run or oci_runner.dry_run:
        return StageS0SecurityListReceipt(
            security_list_ocid=sl_ocid or "ocid1.securitylist.oc1.phx.dryrun",
            vcn_cidr=vcn_cidr,
            rule_already_present=False,
            rule_added=False,
            total_ingress_rules=0,
            dry_run=True,
            ok=True,
        )

    if not sl_ocid.startswith("ocid1."):
        vcn_data = _extract_data_dict(
            oci_runner.run_json(["network", "vcn", "get", "--vcn-id", infra.vcn_ocid])
        )
        sl_ocid = str(
            vcn_data.get("default-security-list-id") or vcn_data.get("defaultSecurityListId") or ""
        ).strip()

    if not sl_ocid.startswith("ocid1."):
        sub_data = _extract_data_dict(
            oci_runner.run_json(["network", "subnet", "get", "--subnet-id", infra.public_subnet_ocid])
        )
        sl_ids = sub_data.get("security-list-ids") or sub_data.get("securityListIds") or []
        if isinstance(sl_ids, list) and sl_ids:
            sl_ocid = str(sl_ids[0] or "").strip()

    if not sl_ocid.startswith("ocid1."):
        raise RuntimeError(
            f"Unable to resolve default security list OCID for VCN {infra.vcn_ocid} / subnet {infra.public_subnet_ocid}"
        )

    sl_data = _extract_data_dict(
        oci_runner.run_json(["network", "security-list", "get", "--security-list-id", sl_ocid])
    )
    raw_rules = sl_data.get("ingress-security-rules")
    if raw_rules is None:
        raw_rules = sl_data.get("ingressSecurityRules")
    ingress_rules = [r for r in (raw_rules or []) if isinstance(r, Mapping)]

    if any(_rule_allows_vcn_ssh(r, vcn_cidr) for r in ingress_rules):
        return StageS0SecurityListReceipt(
            security_list_ocid=sl_ocid,
            vcn_cidr=vcn_cidr,
            rule_already_present=True,
            rule_added=False,
            total_ingress_rules=len(ingress_rules),
            dry_run=False,
            ok=True,
        )

    updated_rules = [_normalize_ingress_rule_for_cli_update(r) for r in ingress_rules]
    updated_rules.append(
        {
            "isStateless": False,
            "protocol": "6",
            "source": vcn_cidr,
            "sourceType": "CIDR_BLOCK",
            "tcpOptions": {"destinationPortRange": {"min": 22, "max": 22}},
            "description": "VarDictRust study intra-VCN private SSH/rsync",
        }
    )
    oci_runner.run_json(
        [
            "network",
            "security-list",
            "update",
            "--security-list-id",
            sl_ocid,
            "--ingress-security-rules",
            json.dumps(updated_rules, separators=(",", ":")),
            "--force",
        ]
    )
    return StageS0SecurityListReceipt(
        security_list_ocid=sl_ocid,
        vcn_cidr=vcn_cidr,
        rule_already_present=False,
        rule_added=True,
        total_ingress_rules=len(updated_rules),
        dry_run=False,
        ok=True,
    )


def _resolve_local_samtools_bin(samtools_bin: Path | str | None = None) -> Path:
    if samtools_bin is not None:
        p = Path(samtools_bin)
        if p.is_file() and os.access(p, os.X_OK):
            return p
        raise FileNotFoundError(f"samtools executable not found: {p}")
    candidates = [
        Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "samtools",
        Path("/home/palak/miniconda3/envs/g4-tools/bin/samtools"),
        Path("/home/palak/miniconda3/bin/samtools"),
    ]
    which_st = shutil.which("samtools")
    if which_st:
        candidates.append(Path(which_st))
    for cand in candidates:
        try:
            if cand.is_file() and os.access(cand, os.X_OK):
                return cand
        except OSError:
            continue
    raise FileNotFoundError("samtools executable not found in study conda-cli, g4-tools, or PATH")


def prepare_real_172t_smoke_inputs(
    out_dir: Path | str,
    *,
    samtools_bin: Path | str | None = None,
    repo_root: Path | str | None = None,
) -> dict[str, Any]:
    """
    Build deterministic real-data smoke inputs (`hs38DH_chr1.fa`, `.fai`, `.dict`, and
    `172T_S8.reheader.sam`) from git-tracked `VarDictJava` `172T_S8.final.chr1_sliced_SOOBE.bam`
    and `VarDictJava/testdata/fastas/hs38DH.fa` contig `1`.
    """
    out_p = validate_media_backups_path(out_dir, label="smoke_172t_out_dir")
    out_p.mkdir(parents=True, exist_ok=True)
    rr = Path(repo_root) if repo_root is not None else Path(REPO_ROOT)
    bam_path = (
        rr
        / "VarDictJava"
        / "src"
        / "test"
        / "resources"
        / "com"
        / "astrazeneca"
        / "vardict"
        / "integrationtests"
        / "172T_S8.final.chr1_sliced_SOOBE.bam"
    )
    hs38_fa = rr / "VarDictJava" / "testdata" / "fastas" / "hs38DH.fa"
    if not bam_path.is_file():
        raise FileNotFoundError(f"Missing git-tracked real 172T_S8 BAM: {bam_path}")
    if not hs38_fa.is_file():
        raise FileNotFoundError(f"Missing git-tracked real hs38DH FASTA: {hs38_fa}")
    st_bin = _resolve_local_samtools_bin(samtools_bin)

    ref_fa = out_p / "hs38DH_chr1.fa"
    with open(ref_fa, "wb") as fh:
        subprocess.check_call([str(st_bin), "faidx", str(hs38_fa), "1"], stdout=fh)
    subprocess.check_call([str(st_bin), "faidx", str(ref_fa)])
    dict_txt = subprocess.check_output([str(st_bin), "dict", str(ref_fa)], text=True)
    dict_path = out_p / "hs38DH_chr1.dict"
    dict_path.write_text(dict_txt, encoding="utf-8")

    m5_contig_1 = ""
    contig_len = 0
    hdr_lines: list[str] = []
    for line in dict_txt.splitlines():
        if line.startswith("@HD"):
            hdr_lines.append("@HD\tVN:1.6\tSO:coordinate")
        elif line.startswith("@SQ"):
            hdr_lines.append(line)
            fields = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            if fields.get("SN") == "1":
                m5_contig_1 = fields["M5"].lower()
                contig_len = int(fields["LN"])
    if not m5_contig_1 or contig_len <= 0:
        raise RuntimeError(f"Failed to extract contig 1 M5/LN from {dict_path}")

    orig_hdr = subprocess.check_output([str(st_bin), "view", "-H", str(bam_path)], text=True)
    for line in orig_hdr.splitlines():
        if line.startswith("@RG"):
            hdr_lines.append(line)
    if not any(ln.startswith("@RG") for ln in hdr_lines):
        hdr_lines.append("@RG\tID:172T_S8\tSM:172T_S8\tPL:ILLUMINA")

    raw_reads = subprocess.check_output([str(st_bin), "view", str(bam_path)], text=True).splitlines()
    kept: list[str] = []
    for rline in raw_reads:
        cols = rline.split("\t")
        if len(cols) < 10 or cols[2] != "1":
            continue
        pos = int(cols[3])
        if pos + len(cols[9]) > contig_len:
            continue
        rnext, pnext = cols[6], int(cols[7])
        if rnext not in ("=", "*") and rnext != "1":
            continue
        if rnext in ("=", "1") and pnext > contig_len:
            continue
        kept.append(rline)
    if len(kept) < 100:
        raise RuntimeError(f"Expected >= 100 real 172T_S8 reads on contig 1, got {len(kept)}")

    sam_path = out_p / "172T_S8.reheader.sam"
    sam_path.write_text("\n".join(hdr_lines + kept) + "\n", encoding="utf-8")
    return {
        "ref_fa": ref_fa,
        "fai_path": Path(f"{ref_fa}.fai"),
        "dict_path": dict_path,
        "sam_path": sam_path,
        "m5_contig_1": m5_contig_1,
        "contig_len": contig_len,
        "read_count": len(kept),
    }


def _compute_projected_smoke_usd(*, skip_stage_s2: bool) -> float:
    head_hr = compute_vm_hourly_usd(
        "VM.Standard.E5.Flex",
        1,
        4,
        preemptible=False,
        boot_volume_gb=A1_PERMANENT_BOOT_GB,
        bill_boot_volume=True,
    )
    total = head_hr * 0.25
    if not skip_stage_s2:
        worker_hr = compute_vm_hourly_usd(
            "VM.Standard.E5.Flex",
            SMOKE_CANARY_WORKER_OCPUS,
            SMOKE_CANARY_WORKER_MEM_GBS,
            preemptible=True,
            boot_volume_gb=SMOKE_CANARY_WORKER_BOOT_GB,
            bill_boot_volume=True,
        )
        vol_usd = compute_block_volume_cost_usd(
            SMOKE_CANARY_VOLUME_GB,
            SMOKE_CANARY_VOLUME_VPUS,
            0.5,
        )
        total += (worker_hr * 0.25) + vol_usd
    return round(total, 6)


def _ssh_base_cmd(vm_ip: str, ssh_key_path: Path, ssh_user: str = "ubuntu") -> list[str]:
    return [
        "ssh",
        "-i",
        str(ssh_key_path),
        "-o",
        "BatchMode=yes",
        "-o",
        "IdentitiesOnly=yes",
        "-o",
        "StrictHostKeyChecking=accept-new",
        "-o",
        "ConnectTimeout=15",
        f"{ssh_user}@{vm_ip}",
    ]


def _run_ssh(
    vm_ip: str,
    ssh_key_path: Path,
    remote_script: str,
    *,
    ssh_user: str = "ubuntu",
    input_text: str | None = None,
    timeout_sec: float = 600.0,
    allowed_rcs: Sequence[int] = (0,),
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> subprocess.CompletedProcess[str]:
    cmd = [*_ssh_base_cmd(vm_ip, ssh_key_path, ssh_user), f"bash -lc {shlex.quote(remote_script)}"]
    res = subprocess_runner(
        cmd,
        input=input_text,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=float(timeout_sec),
        check=False,
    )
    if res.returncode not in allowed_rcs:
        err = redact_secret_text((res.stderr or "").strip()[-500:])
        out = redact_secret_text((res.stdout or "").strip()[-300:])
        raise RuntimeError(
            f"SSH command on {vm_ip} failed (rc={res.returncode}): stderr={err} stdout={out}"
        )
    return res


def _wait_for_ssh_and_cloud_init(
    vm_ip: str,
    ssh_key_path: Path,
    *,
    timeout_sec: float = 900.0,
    poll_sec: float = 10.0,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> None:
    deadline = monotonic_fn() + float(timeout_sec)
    ssh_ready = False
    last_err = ""
    while monotonic_fn() <= deadline:
        res = subprocess_runner(
            [*_ssh_base_cmd(vm_ip, ssh_key_path), "true"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=20.0,
            check=False,
        )
        if res.returncode == 0:
            ssh_ready = True
            break
        last_err = redact_secret_text((res.stderr or "").strip()[-200:])
        sleep_fn(float(poll_sec))
    if not ssh_ready:
        raise RuntimeError(f"Timed out waiting for SSH on {vm_ip}: {last_err}")

    ci_cmd = (
        "(cloud-init status --wait && test -f /var/lib/cloud/instance/vardictrust_bootstrap_ok) || "
        "{ echo '--- cloud-init-output.log tail ---' >&2; "
        "sudo tail -n 80 /var/log/cloud-init-output.log >&2 || true; exit 1; }"
    )
    _run_ssh(
        vm_ip,
        ssh_key_path,
        ci_cmd,
        timeout_sec=max(120.0, deadline - monotonic_fn()),
        subprocess_runner=subprocess_runner,
    )


def _tar_gz_b64_entries(base_dir: Path, rel_entries: Sequence[str]) -> str:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        for rel in rel_entries:
            src = base_dir / rel
            if not src.exists():
                continue

            def _exclude_cache(ti: tarfile.TarInfo) -> tarfile.TarInfo | None:
                parts = Path(ti.name).parts
                if "__pycache__" in parts or ".pytest_cache" in parts or ti.name.endswith(".pyc"):
                    return None
                return ti

            tf.add(src, arcname=rel, filter=_exclude_cache)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _stream_tar_gz_b64_to_vm(
    vm_ip: str,
    ssh_key_path: Path,
    tar_gz_b64: str,
    remote_dest_dir: str,
    *,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> None:
    q_dst = shlex.quote(remote_dest_dir)
    _run_ssh(
        vm_ip,
        ssh_key_path,
        f"set -euo pipefail; mkdir -p {q_dst} && base64 -d | tar -xzf - -C {q_dst}",
        input_text=tar_gz_b64,
        timeout_sec=300.0,
        subprocess_runner=subprocess_runner,
    )


def _find_existing_running_head_vm(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
    *,
    shape: str | None = None,
) -> dict[str, Any] | None:
    instances = _as_list(
        oci_runner.run_json(["compute", "instance", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    for inst in instances:
        state = str(inst.get("lifecycle-state") or "").upper()
        if state != "RUNNING":
            continue
        if shape and str(inst.get("shape") or "").strip() != str(shape).strip():
            continue
        tags = inst.get("freeform-tags") if isinstance(inst.get("freeform-tags"), Mapping) else {}
        role = str(tags.get("vardictrust_role") or "").strip().lower()
        if role in _HEAD_ROLES:
            return inst
    return None


def _launch_oci_vm(
    oci_runner: OciCliRunner,
    infra: OciInfraManifest,
    cache_dir: Path,
    *,
    display_name: str,
    availability_domain: str,
    shape: str,
    ocpus: int,
    memory_gbs: int,
    image_ocid: str,
    boot_volume_gb: int,
    cloud_init_text: str,
    freeform_tags: Mapping[str, str],
    preemptible: bool = False,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> str:
    assert_cloud_init_has_no_secrets(cloud_init_text)
    tmp_dir = validate_media_backups_path(cache_dir / "tmp", label="oci_smoke_tmp_dir")
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ci_file = tmp_dir / f".oci_cloud_init_{os.getpid()}_{secrets.token_hex(4)}.yaml"
    try:
        fd = os.open(str(ci_file), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(cloud_init_text)

        shape_cfg = json.dumps({"ocpus": ocpus, "memoryInGBs": memory_gbs}, separators=(",", ":"))
        tags_json = json.dumps(dict(freeform_tags), separators=(",", ":"))
        args: list[str] = [
            "compute",
            "instance",
            "launch",
            "--availability-domain",
            availability_domain,
            "--compartment-id",
            infra.compartment_ocid,
            "--display-name",
            display_name,
            "--shape",
            shape,
            "--shape-config",
            shape_cfg,
            "--image-id",
            image_ocid,
            "--subnet-id",
            infra.public_subnet_ocid,
            "--assign-public-ip",
            "true",
            "--boot-volume-size-in-gbs",
            str(int(boot_volume_gb)),
            "--ssh-authorized-keys-file",
            str(infra.ssh_public_key_path),
            "--user-data-file",
            str(ci_file),
            "--freeform-tags",
            tags_json,
            "--wait-for-state",
            "RUNNING",
        ]
        if preemptible:
            preempt_cfg = json.dumps(
                {"preemptionAction": {"type": "TERMINATE", "preserveBootVolume": False}},
                separators=(",", ":"),
            )
            args.extend(["--preemptible-instance-config", preempt_cfg])

        resp: dict[str, Any] | None = None
        retry_delays = (35.0, 70.0, 70.0)
        for attempt in range(4):
            try:
                resp = oci_runner.run_json(args, timeout_sec=600.0, no_retry=True)
                break
            except RuntimeError as exc:
                low = str(exc).lower()
                if attempt < 3 and ("toomanyrequests" in low or "too many requests" in low or '"status": 429' in low or "status: 429" in low):
                    sleep_fn(retry_delays[attempt])
                    continue
                raise
        assert resp is not None
        data = _extract_data_dict(resp)
        inst_id = str(data.get("id") or "").strip()
        if not inst_id.startswith("ocid1."):
            raise RuntimeError(f"OCI compute instance launch did not return a valid instance OCID: {resp}")
        return inst_id
    finally:
        ci_file.unlink(missing_ok=True)


def _resolve_instance_ips(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
    instance_ocid: str,
    vcn_cidr: str,
) -> tuple[str, str]:
    vnics = _as_list(
        oci_runner.run_json(
            [
                "compute",
                "instance",
                "list-vnics",
                "--compartment-id",
                compartment_ocid,
                "--instance-id",
                instance_ocid,
                "--all",
            ]
        )
    )
    if not vnics:
        raise RuntimeError(f"No VNICs returned for instance {instance_ocid}")
    primary = next((v for v in vnics if v.get("is-primary") or v.get("isPrimary")), vnics[0])
    pub_ip = str(primary.get("public-ip") or primary.get("publicIp") or "").strip()
    priv_ip = str(primary.get("private-ip") or primary.get("privateIp") or "").strip()
    if not pub_ip or not priv_ip:
        raise RuntimeError(f"Missing public/private IP on VNIC for {instance_ocid}: pub={pub_ip!r} priv={priv_ip!r}")
    net = ipaddress.ip_network(vcn_cidr, strict=False)
    if ipaddress.ip_address(priv_ip) not in net:
        raise RuntimeError(f"Instance {instance_ocid} private IP {priv_ip} outside VCN CIDR {vcn_cidr}")
    return pub_ip, priv_ip


def _create_smoke_block_volume(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
    availability_domain: str,
    *,
    size_gbs: int = SMOKE_CANARY_VOLUME_GB,
    vpus_per_gb: int = SMOKE_CANARY_VOLUME_VPUS,
) -> str:
    tags = json.dumps({"vardictrust_role": "smoke_ephemeral"}, separators=(",", ":"))
    resp = oci_runner.run_json(
        [
            "bv",
            "volume",
            "create",
            "--compartment-id",
            compartment_ocid,
            "--availability-domain",
            availability_domain,
            "--display-name",
            "vardictrust-oci-smoke-s2",
            "--size-in-gbs",
            str(int(size_gbs)),
            "--vpus-per-gb",
            str(int(vpus_per_gb)),
            "--freeform-tags",
            tags,
            "--wait-for-state",
            "AVAILABLE",
        ],
        timeout_sec=300.0,
    )
    vol_id = str(_extract_data_dict(resp).get("id") or "").strip()
    if not vol_id.startswith("ocid1."):
        raise RuntimeError(f"OCI bv volume create did not return a valid volume OCID: {resp}")
    return vol_id


def _wait_for_volume_available(
    oci_runner: OciCliRunner,
    volume_ocid: str,
    *,
    timeout_sec: float = 600.0,
    poll_sec: float = 5.0,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> None:
    if oci_runner.dry_run:
        return
    deadline = monotonic_fn() + float(timeout_sec)
    while monotonic_fn() <= deadline:
        resp = oci_runner.run_json(["bv", "volume", "get", "--volume-id", volume_ocid])
        state = str(_extract_data_dict(resp).get("lifecycle-state") or "").upper()
        if state in ("", "AVAILABLE"):
            return
        sleep_fn(float(poll_sec))
    raise RuntimeError(f"Block volume {volume_ocid} did not reach AVAILABLE within {timeout_sec}s")


def _attach_paravirtualized_volume(
    oci_runner: OciCliRunner,
    instance_ocid: str,
    volume_ocid: str,
    *,
    is_read_only: bool = False,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> tuple[str, str]:
    resp: dict[str, Any] | None = None
    for attempt in range(18):
        try:
            resp = oci_runner.run_json(
                [
                    "compute",
                    "volume-attachment",
                    "attach-paravirtualized-volume",
                    "--instance-id",
                    instance_ocid,
                    "--volume-id",
                    volume_ocid,
                    "--is-read-only",
                    "true" if is_read_only else "false",
                    "--wait-for-state",
                    "ATTACHED",
                ],
                timeout_sec=300.0,
                no_retry=True,
            )
            break
        except RuntimeError as exc:
            low = str(exc).lower()
            if attempt < 17 and any(
                tok in low for tok in ("available volume matching id", "conflict", "incorrectstate")
            ):
                sleep_fn(5.0)
                continue
            raise
    assert resp is not None
    data = _extract_data_dict(resp)
    att_id = str(data.get("id") or "").strip()
    dev = str(data.get("device") or "").strip()
    if not att_id.startswith("ocid1."):
        raise RuntimeError(f"OCI volume attach did not return a valid attachment OCID: {resp}")
    return att_id, dev


def _is_oci_not_found_error(exc: Exception) -> bool:
    msg = str(exc).lower()
    return "404" in msg or "notauthorizedornotfound" in msg or "not found" in msg


def _is_oci_capacity_or_preemptible_error(exc: Exception) -> bool:
    msg = str(exc).lower()
    return any(
        tok in msg
        for tok in (
            "out of host capacity",
            "outofhostcapacity",
            "internalerror",
            '"status": 500',
            "status: 500",
            "limitexceeded",
            "limit exceeded",
            "preemptible",
        )
    )


def _poll_volume_attachment_detached(
    oci_runner: OciCliRunner,
    attachment_ocid: str,
    *,
    timeout_sec: float = 300.0,
    poll_sec: float = 5.0,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> bool:
    if oci_runner.dry_run:
        return True
    deadline = monotonic_fn() + float(timeout_sec)
    while monotonic_fn() <= deadline:
        try:
            resp = oci_runner.run_json(
                ["compute", "volume-attachment", "get", "--volume-attachment-id", attachment_ocid]
            )
        except RuntimeError as exc:
            if _is_oci_not_found_error(exc):
                return True
            raise
        state = str(_extract_data_dict(resp).get("lifecycle-state") or "").upper()
        if state in ("", "DETACHED"):
            return True
        sleep_fn(float(poll_sec))
    return False


def _detach_volume_and_wait(
    oci_runner: OciCliRunner,
    attachment_ocid: str,
    *,
    timeout_sec: float = 300.0,
    poll_sec: float = 5.0,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> None:
    oci_runner.run_json(
        [
            "compute",
            "volume-attachment",
            "detach",
            "--volume-attachment-id",
            attachment_ocid,
            "--force",
        ],
        timeout_sec=120.0,
    )
    if not _poll_volume_attachment_detached(
        oci_runner,
        attachment_ocid,
        timeout_sec=timeout_sec,
        poll_sec=poll_sec,
        sleep_fn=sleep_fn,
        monotonic_fn=monotonic_fn,
    ):
        raise RuntimeError(f"Volume attachment {attachment_ocid} did not reach DETACHED within {timeout_sec}s")


def _poll_instance_terminated(
    oci_runner: OciCliRunner,
    instance_ocid: str,
    *,
    timeout_sec: float = 300.0,
    poll_sec: float = 10.0,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> bool:
    if oci_runner.dry_run:
        return True
    deadline = monotonic_fn() + float(timeout_sec)
    while monotonic_fn() <= deadline:
        try:
            resp = oci_runner.run_json(["compute", "instance", "get", "--instance-id", instance_ocid])
        except RuntimeError as exc:
            if _is_oci_not_found_error(exc):
                return True
            raise
        state = str(_extract_data_dict(resp).get("lifecycle-state") or "").upper()
        if state in ("", "TERMINATED"):
            return True
        sleep_fn(float(poll_sec))
    return False


def _terminate_instance_and_wait(
    oci_runner: OciCliRunner,
    instance_ocid: str,
    *,
    timeout_sec: float = 300.0,
    poll_sec: float = 10.0,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> None:
    oci_runner.run_json(
        [
            "compute",
            "instance",
            "terminate",
            "--instance-id",
            instance_ocid,
            "--preserve-boot-volume",
            "false",
            "--force",
        ],
        timeout_sec=120.0,
    )
    if not _poll_instance_terminated(
        oci_runner,
        instance_ocid,
        timeout_sec=timeout_sec,
        poll_sec=poll_sec,
        sleep_fn=sleep_fn,
        monotonic_fn=monotonic_fn,
    ):
        raise RuntimeError(f"Instance {instance_ocid} did not reach TERMINATED within {timeout_sec}s")


def _count_unattached_boot_volumes(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
    availability_domain: str,
) -> int:
    boot_vols = _as_list(
        oci_runner.run_json(
            [
                "bv",
                "boot-volume",
                "list",
                "--compartment-id",
                compartment_ocid,
                "--availability-domain",
                availability_domain,
                "--all",
            ]
        )
    )
    if not boot_vols:
        return 0
    bv_atts = _as_list(
        oci_runner.run_json(
            [
                "compute",
                "boot-volume-attachment",
                "list",
                "--compartment-id",
                compartment_ocid,
                "--availability-domain",
                availability_domain,
                "--all",
            ]
        )
    )
    attached = {
        str(att.get("boot-volume-id") or "").strip()
        for att in bv_atts
        if str(att.get("lifecycle-state") or "").upper() not in ("DETACHED", "DETACHING")
        and str(att.get("boot-volume-id") or "").strip()
    }
    orphans = 0
    for bv in boot_vols:
        bv_id = str(bv.get("id") or "").strip()
        state = str(bv.get("lifecycle-state") or "").upper()
        if not bv_id or state in _TERMINATED_STATES:
            continue
        if bv_id not in attached:
            orphans += 1
    return orphans


def _count_leaked_smoke_resources(
    oci_runner: OciCliRunner,
    compartment_ocid: str,
) -> tuple[int, int]:
    instances = _as_list(
        oci_runner.run_json(["compute", "instance", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    leaked_vms = 0
    for inst in instances:
        state = str(inst.get("lifecycle-state") or "").upper()
        if state in _TERMINATED_STATES:
            continue
        tags = inst.get("freeform-tags") if isinstance(inst.get("freeform-tags"), Mapping) else {}
        if str(tags.get("vardictrust_role") or "").strip().lower() == "smoke_canary":
            leaked_vms += 1

    volumes = _as_list(
        oci_runner.run_json(["bv", "volume", "list", "--compartment-id", compartment_ocid, "--all"])
    )
    leaked_vols = 0
    for vol in volumes:
        state = str(vol.get("lifecycle-state") or "").upper()
        if state in _TERMINATED_STATES:
            continue
        tags = vol.get("freeform-tags") if isinstance(vol.get("freeform-tags"), Mapping) else {}
        if str(tags.get("vardictrust_role") or "").strip().lower() == "smoke_ephemeral":
            leaked_vols += 1
    return leaked_vms, leaked_vols


def _build_stage1_oauth_fault_script(remote_name: str) -> str:
    q_rem = shlex.quote(remote_name)
    return (
        "set -euo pipefail\n"
        'export STUDY_CACHE_DIR="/mnt/media_backups/vardictrust-clinical-v2-study-cache"\n'
        'export PYTHONPATH="$STUDY_CACHE_DIR/repo/benchmarks/clinical-v2-study"\n'
        'PY="$STUDY_CACHE_DIR/conda-cli/bin/python"\n'
        f"REMOTE_NAME={q_rem} \"$PY\" - <<'PY'\n"
        "import datetime, json, os\n"
        "from pathlib import Path\n"
        "from lib.oci_always_free_drain import CoordinatedUploadLedger, run_resilient_drain_daemon\n"
        "from lib.oci_control_plane import OciCliRunner\n"
        "remote = os.environ['REMOTE_NAME']\n"
        "root = Path('/mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp/smoke_oauth_fault')\n"
        "root.mkdir(parents=True, exist_ok=True)\n"
        "conf_dir = root / 'xdg_config' / 'rclone'\n"
        "conf_dir.mkdir(parents=True, exist_ok=True)\n"
        "short_exp = (datetime.datetime.now(datetime.timezone.utc) + datetime.timedelta(minutes=10)).isoformat()\n"
        "tok = json.dumps({'access_token': 'dummy', 'expiry': short_exp}, separators=(',', ':'))\n"
        "conf_p = conf_dir / 'rclone.conf'\n"
        "conf_p.write_text(f'[{remote}]\\ntype = drive\\nscope = drive\\ntoken = {tok}\\n', encoding='utf-8')\n"
        "os.chmod(conf_p, 0o400)\n"
        "mf = root / 'manifest.json'\n"
        "mf.write_text(json.dumps({'schema_version': 2, 'references': {}, 'items': ["
        "{'id': 'P2_SMOKE_FAULT', 'pod': 'P2', 'dest': 'prestage/smoke/smoke.cram', 'recipe': 'SRA_STREAM_BWA_CRAM'}]}), encoding='utf-8')\n"
        "cram = root / 'prestage' / 'smoke' / 'smoke.cram'\n"
        "cram.parent.mkdir(parents=True, exist_ok=True)\n"
        "cram.write_bytes(b'SMOKE')\n"
        "coord = CoordinatedUploadLedger(root / 'logs' / 'oci_upload_ledger.jsonl')\n"
        "rep = run_resilient_drain_daemon(\n"
        "    pod_volume_map={'P2': 'ocid1.volume.oc1.phx.smokedummy'},\n"
        "    manifest_path=mf,\n"
        "    cache_dir=root,\n"
        "    coordinated_ledger=coord,\n"
        "    oci_runner=OciCliRunner(dry_run=True),\n"
        "    rclone_config=conf_p,\n"
        "    remote=remote,\n"
        "    oauth_poll_sec=0.0,\n"
        "    max_cycles=1,\n"
        "    sleep_fn=lambda _: None,\n"
        ")\n"
        "st = json.loads(Path(rep.status_path).read_text(encoding='utf-8'))\n"
        "assert st['state'] == 'PAUSED_OAUTH_WAIT', f'Expected PAUSED_OAUTH_WAIT, got {st}'\n"
        "assert rep.oauth_waits == 1, f'Expected oauth_waits==1, got {rep.oauth_waits}'\n"
        "print(json.dumps({'state': st['state'], 'oauth_waits': rep.oauth_waits}))\n"
        "PY\n"
    )


def _build_stage1_oauth_resume_script(remote_name: str) -> str:
    q_rem = shlex.quote(remote_name)
    return (
        "set -euo pipefail\n"
        'export STUDY_CACHE_DIR="/mnt/media_backups/vardictrust-clinical-v2-study-cache"\n'
        'export PYTHONPATH="$STUDY_CACHE_DIR/repo/benchmarks/clinical-v2-study"\n'
        'PY="$STUDY_CACHE_DIR/conda-cli/bin/python"\n'
        f"REMOTE_NAME={q_rem} \"$PY\" - <<'PY'\n"
        "import json, os, shutil\n"
        "from pathlib import Path\n"
        "from lib.oci_always_free_drain import CoordinatedUploadLedger, _check_rclone_token_age, run_resilient_drain_daemon\n"
        "from lib.oci_control_plane import OciCliRunner\n"
        "from lib.oci_vm_bootstrap import REMOTE_TMPFS_RCLONE_CONF\n"
        "remote = os.environ['REMOTE_NAME']\n"
        "tmpfs_conf = Path(REMOTE_TMPFS_RCLONE_CONF)\n"
        "age = _check_rclone_token_age(tmpfs_conf, remote=remote)\n"
        "root = Path('/mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp/smoke_oauth_fault')\n"
        "mf = root / 'manifest.json'\n"
        "coord = CoordinatedUploadLedger(root / 'logs' / 'oci_upload_ledger.jsonl')\n"
        "rep = run_resilient_drain_daemon(\n"
        "    pod_volume_map={},\n"
        "    manifest_path=mf,\n"
        "    cache_dir=root,\n"
        "    coordinated_ledger=coord,\n"
        "    oci_runner=OciCliRunner(dry_run=True),\n"
        "    rclone_config=tmpfs_conf,\n"
        "    remote=remote,\n"
        "    oauth_poll_sec=0.0,\n"
        "    max_cycles=1,\n"
        "    sleep_fn=lambda _: None,\n"
        ")\n"
        "st = json.loads(Path(rep.status_path).read_text(encoding='utf-8'))\n"
        "assert st['state'] == 'COMPLETED', f'Expected COMPLETED, got {st}'\n"
        "shutil.rmtree(root, ignore_errors=True)\n"
        "print(json.dumps({'state': st['state'], 'token_age_sec': round(age, 2)}))\n"
        "PY\n"
    )


def _build_stage1_object_storage_script(bucket: str, namespace: str) -> str:
    q_bkt = shlex.quote(bucket)
    q_ns = shlex.quote(namespace)
    cap = int(MAX_ALWAYS_FREE_OBJECT_STORAGE_BYTES)
    return (
        "set -euo pipefail\n"
        'export PATH="/mnt/media_backups/vardictrust-clinical-v2-study-cache/conda-cli/bin:/opt/vardictrust/oci-venv/bin:/mnt/media_backups/vardictrust-clinical-v2-study-cache/oci-venv/bin:$PATH"\n'
        f"BKT={q_bkt}\n"
        f"NS={q_ns}\n"
        'TMP_DIR="/mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp/smoke_os_s1"\n'
        'rm -rf "$TMP_DIR" && mkdir -p "$TMP_DIR"\n'
        'trap \'rm -rf "$TMP_DIR"\' EXIT\n'
        'LIVE_JSON="$(oci os bucket get --auth instance_principal --namespace-name "$NS" --bucket-name "$BKT" --fields approximateSize)"\n'
        'LIVE_BYTES="$(printf \'%s\' "$LIVE_JSON" | python3 -c \'import json,sys; d=(json.load(sys.stdin) or {}).get("data") or {}; print(int(d.get("approximate-size") or d.get("approximateSize") or 0))\')"\n'
        'printf \'{"smoke":"s1"}\\n\' > "$TMP_DIR/smoke_s1.json"\n'
        'tar -cf "$TMP_DIR/smoke_s1.tar" -C "$TMP_DIR" smoke_s1.json\n'
        'zstd -q -f -3 "$TMP_DIR/smoke_s1.tar" -o "$TMP_DIR/smoke_s1.tar.zst"\n'
        'BUNDLE_BYTES="$(stat -c \'%s\' "$TMP_DIR/smoke_s1.tar.zst")"\n'
        f'if (( LIVE_BYTES + BUNDLE_BYTES > {cap} )); then echo "Object storage cap exceeded" >&2; exit 1; fi\n'
        'OBJ_NAME="_oci_smoke/smoke_s1.tar.zst"\n'
        'oci os object put --auth instance_principal --namespace-name "$NS" --bucket-name "$BKT" --name "$OBJ_NAME" --file "$TMP_DIR/smoke_s1.tar.zst" --force >/dev/null\n'
        'oci os object head --auth instance_principal --namespace-name "$NS" --bucket-name "$BKT" --name "$OBJ_NAME" >/dev/null\n'
        'oci os object delete --auth instance_principal --namespace-name "$NS" --bucket-name "$BKT" --name "$OBJ_NAME" --force >/dev/null\n'
        'printf \'{"live_bytes": %s, "bundle_bytes": %s, "ok": true}\\n\' "$LIVE_BYTES" "$BUNDLE_BYTES"\n'
    )


def _render_fail_closed_binary_checks(binaries: Sequence[str]) -> str:
    return "\n".join(
        f"command -v {shlex.quote(b)} >/dev/null || {{ echo {shlex.quote(f'MISSING_BIN:{b}')} >&2; exit 1; }}"
        for b in binaries
    )


def _build_stage2_mount_format_script(device_hint: str, *, format_ext4: bool) -> str:
    q_mnt = shlex.quote(SMOKE_VOLUME_MOUNT_DIR)
    q_dev = shlex.quote(device_hint)
    q_lbl = shlex.quote(SMOKE_VOLUME_LABEL)
    fmt_block = (
        f'sudo mkfs.ext4 -F -m 0 -L {q_lbl} "$DEV"\n'
        if format_ext4
        else ""
    )
    return (
        "set -euo pipefail\n"
        f"DEV_HINT={q_dev}\n"
        'DEV=""\n'
        'for _attempt in $(seq 1 15); do\n'
        '  if [ -n "$DEV_HINT" ] && [ -b "$DEV_HINT" ]; then DEV="$DEV_HINT"; fi\n'
        f'  if [ -z "$DEV" ] && [ -b "/dev/disk/by-label/{SMOKE_VOLUME_LABEL}" ]; then DEV="/dev/disk/by-label/{SMOKE_VOLUME_LABEL}"; fi\n'
        '  if [ -z "$DEV" ]; then\n'
        '    ROOT_SRC="$(findmnt -n -o SOURCE /)"\n'
        '    ROOT_PK="$(lsblk -no PKNAME "$ROOT_SRC" 2>/dev/null || basename "$ROOT_SRC")"\n'
        '    for cand in $(lsblk -dn -o NAME,TYPE | awk \'$2=="disk"{print $1}\'); do\n'
        '      if [ "$cand" != "$ROOT_PK" ]; then DEV="/dev/$cand"; break; fi\n'
        '    done\n'
        '  fi\n'
        '  if [ -n "$DEV" ] && [ -b "$DEV" ]; then break; fi\n'
        '  sudo udevadm settle 2>/dev/null || true\n'
        '  sleep 1\n'
        'done\n'
        'test -n "$DEV" && test -b "$DEV"\n'
        f"{fmt_block}"
        f"sudo mkdir -p {q_mnt}\n"
        f'sudo mount "$DEV" {q_mnt}\n'
        f"sudo chown -R ubuntu:ubuntu {q_mnt}\n"
        f'SRC_MNT="$(findmnt -n -o SOURCE {q_mnt})"\n'
        f'printf \'{{"device": "%s", "mount": "{SMOKE_VOLUME_MOUNT_DIR}"}}\\n\' "$SRC_MNT"\n'
    )


def _build_stage2_head_drive_verify_script(
    remote: str,
    remote_prefix: str,
    m5_contig_1: str,
) -> str:
    smoke_prefix = f"{remote_prefix.strip('/')}/{SMOKE_REMOTE_PREFIX_SUFFIX}".strip("/")
    q_rem = shlex.quote(remote)
    q_pfx = shlex.quote(smoke_prefix)
    q_m5 = shlex.quote(m5_contig_1)
    q_mnt = shlex.quote(SMOKE_VOLUME_MOUNT_DIR)
    return (
        "set -euo pipefail\n"
        'export STUDY_CACHE_DIR="/mnt/media_backups/vardictrust-clinical-v2-study-cache"\n'
        'export PYTHONPATH="$STUDY_CACHE_DIR/repo/benchmarks/clinical-v2-study"\n'
        'export PATH="$STUDY_CACHE_DIR/conda-cli/bin:/opt/vardictrust/oci-venv/bin:$STUDY_CACHE_DIR/oci-venv/bin:$PATH"\n'
        f"MNT={q_mnt}\n"
        f"REMOTE={q_rem}\n"
        f"SMOKE_PREFIX={q_pfx}\n"
        'CRAM="$MNT/prestage/smoke_172t/172T_S8.final.cram"\n'
        'CRAI="$MNT/prestage/smoke_172t/172T_S8.final.cram.crai"\n'
        'REF_FA="$MNT/prestage/smoke_172t/hs38DH_chr1.fa"\n'
        'samtools quickcheck -v "$CRAM"\n'
        'test -s "$CRAI"\n'
        f'RCLONE_CONF="{REMOTE_TMPFS_RCLONE_CONF}"\n'
        'REMOTE_DIR="${REMOTE}:${SMOKE_PREFIX}/prestage/smoke_172t"\n'
        'trap \'rclone purge --config "$RCLONE_CONF" "${REMOTE}:${SMOKE_PREFIX}" >/dev/null 2>&1 || true\' EXIT\n'
        'rclone copyto --config "$RCLONE_CONF" --drive-chunk-size 64M --drive-upload-cutoff 0 "$CRAM" "${REMOTE_DIR}/172T_S8.final.cram"\n'
        'rclone copyto --config "$RCLONE_CONF" --drive-chunk-size 64M --drive-upload-cutoff 64M "$CRAI" "${REMOTE_DIR}/172T_S8.final.cram.crai"\n'
        f'M5_CONTIG_1={q_m5} REMOTE_NAME="$REMOTE" SMOKE_PREFIX="$SMOKE_PREFIX" "$STUDY_CACHE_DIR/conda-cli/bin/python" - <<\'PY\'\n'
        "import json, os\n"
        "from pathlib import Path\n"
        "from lib.oci_always_free_drain import verify_bundle_remote_md5_and_sq_m5\n"
        "from lib.oci_vm_bootstrap import REMOTE_TMPFS_RCLONE_CONF\n"
        f"mnt = Path({SMOKE_VOLUME_MOUNT_DIR!r})\n"
        "prestage = mnt / 'prestage'\n"
        "cram = prestage / 'smoke_172t' / '172T_S8.final.cram'\n"
        "crai = prestage / 'smoke_172t' / '172T_S8.final.cram.crai'\n"
        "ref_fa = prestage / 'smoke_172t' / 'hs38DH_chr1.fa'\n"
        "item = {'id': 'OCI_SMOKE_172T', 'dest': 'prestage/smoke_172t/172T_S8.final.cram'}\n"
        "res = verify_bundle_remote_md5_and_sq_m5(\n"
        "    item,\n"
        "    [cram, crai],\n"
        "    rclone_config=REMOTE_TMPFS_RCLONE_CONF,\n"
        "    remote=os.environ['REMOTE_NAME'],\n"
        "    remote_prefix=os.environ['SMOKE_PREFIX'],\n"
        "    ref_fasta=ref_fa,\n"
        "    prestage_dir=prestage,\n"
        "    expected_sq_md5={'1': os.environ['M5_CONTIG_1']},\n"
        ")\n"
        "assert res['verified'] is True, f'Smoke Drive verify failed: {res}'\n"
        "print(json.dumps({'verified': True, 'files': len(res['files_verified']), 'sq_m5': len(res['sq_m5_checked'])}))\n"
        "PY\n"
        'rclone purge --config "$RCLONE_CONF" "${REMOTE}:${SMOKE_PREFIX}"\n'
        "trap - EXIT\n"
        f"sudo umount {q_mnt}\n"
    )


def run_oci_live_smoke_suite(
    *,
    infra: OciInfraManifest | None,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    oci_runner: OciCliRunner | None = None,
    spend_ledger: OciSpendLedger | None = None,
    rclone_config: Path | str | None = None,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    object_storage_bucket: str = "",
    object_storage_namespace: str = "",
    keep_head: bool = True,
    skip_stage_s2: bool = False,
    dry_run: bool = False,
    max_budget_usd: float = 1.00,
    repo_root: Path | str | None = None,
    samtools_bin: Path | str | None = None,
    subprocess_runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
    push_oauth_fn: Callable[..., dict[str, Any]] = push_rclone_conf_and_ledgers_to_vm_tmpfs,
    sleep_fn: Callable[[float], None] = time.sleep,
    monotonic_fn: Callable[[], float] = time.monotonic,
) -> OciLiveSmokeReport:
    """
    Execute (or dry-run plan) the 2-stage `<$0.06` OCI pre-burst live smoke gate (`S0 -> S1 -> S2`)
    with strict fail-closed `finally:` cleanup guaranteeing zero leaked worker VMs or smoke volumes.
    """
    t0 = monotonic_fn()
    cache_root = validate_media_backups_path(cache_dir, label="oci_smoke_cache_dir")
    bucket, namespace = resolve_object_storage_config(
        cache_root,
        bucket=object_storage_bucket,
        namespace=object_storage_namespace,
    )
    projected_usd = _compute_projected_smoke_usd(skip_stage_s2=skip_stage_s2)
    if projected_usd > SMOKE_MAX_BUDGET_USD:
        raise RuntimeError(
            f"Projected smoke cost ${projected_usd:.4f} exceeds SMOKE_MAX_BUDGET_USD (${SMOKE_MAX_BUDGET_USD:.2f})"
        )

    eff_ledger = spend_ledger or OciSpendLedger(
        cache_root / "logs" / "oci_spend_ledger.jsonl",
        max_budget_usd=max(SMOKE_MAX_BUDGET_USD, float(max_budget_usd)),
    )
    if not eff_ledger.can_spawn(SMOKE_MAX_BUDGET_USD):
        raise RuntimeError(
            f"OCI spend/egress watchdog blocked smoke-live spawn (summary={eff_ledger.summary()})"
        )

    # Always validate rendered cloud-init templates have zero embedded secrets
    head_ci_check = render_worker_cloud_init("drain_x86", runtime_max_sec=MAX_DRAIN_X86_DEADMAN_SEC)
    assert_cloud_init_has_no_secrets(head_ci_check)
    worker_ci_check = render_worker_cloud_init(
        "compute_x86",
        runtime_max_sec=SMOKE_CANARY_WORKER_RUNTIME_MAX_SEC,
        include_unseen_soc_containers=False,
    )
    assert_cloud_init_has_no_secrets(worker_ci_check)

    if dry_run:
        ad_default = (infra.availability_domains[0] if infra is not None else PHOENIX_ADS[0])
        vcn_cidr = infra.vcn_cidr if infra is not None else "10.42.0.0/16"
        s0_dry = StageS0SecurityListReceipt(
            security_list_ocid=(
                infra.default_security_list_ocid
                if (infra is not None and infra.default_security_list_ocid)
                else "ocid1.securitylist.oc1.phx.dryrun"
            ),
            vcn_cidr=vcn_cidr,
            rule_already_present=False,
            rule_added=False,
            total_ingress_rules=0,
            dry_run=True,
            ok=True,
        )
        s1_dry = StageS1HeadNodeReceipt(
            instance_ocid="ocid1.instance.oc1.phx.dryrunhead",
            reused_existing=False,
            availability_domain=ad_default,
            shape="VM.Standard.E5.Flex",
            role="drain_x86",
            ocpus=1,
            memory_gbs=4,
            hourly_usd=0.038,
            public_ip="0.0.0.0",
            private_ip="10.42.1.10",
            tmpfs_verified=False,
            binaries_verified=REQUIRED_HEAD_BINARIES,
            deadman_active=False,
            oauth_push_ok=False,
            oauth_fault_injection_paused_verified=False,
            oauth_fault_injection_resumed_verified=False,
            object_storage_bucket=bucket,
            object_storage_namespace=namespace,
            object_storage_live_bytes=0,
            object_storage_put_delete_verified=False,
            dry_run=True,
            ok=True,
        )
        s2_dry = StageS2WorkerCanaryReceipt(
            skipped=bool(skip_stage_s2),
            worker_ocid="" if skip_stage_s2 else "ocid1.instance.oc1.phx.dryrunworker",
            smoke_volume_ocid="" if skip_stage_s2 else "ocid1.volume.oc1.phx.dryrunvol",
            availability_domain=ad_default,
            shape="VM.Standard.E5.Flex",
            ocpus=SMOKE_CANARY_WORKER_OCPUS,
            memory_gbs=SMOKE_CANARY_WORKER_MEM_GBS,
            preemptible=True,
            binaries_verified=() if skip_stage_s2 else REQUIRED_WORKER_BINARIES,
            docker_data_root_verified=False,
            cram_sq_m5_verified=False,
            private_vcn_ssh_to_head_verified=False,
            self_terminated_verified=False,
            orphan_worker_boot_volumes=0,
            vpu_downgraded_to_zero=False,
            head_reattach_verified=False,
            drive_upload_md5_sq_m5_verified=False,
            drive_smoke_cleaned=False,
            smoke_volume_deleted=False,
            dry_run=True,
            ok=True,
        )
        return OciLiveSmokeReport(
            stage_s0=s0_dry,
            stage_s1=s1_dry,
            stage_s2=s2_dry,
            keep_head=bool(keep_head),
            head_kept_ocid=s1_dry.instance_ocid if keep_head else None,
            projected_smoke_usd=projected_usd,
            recorded_smoke_usd=0.0,
            elapsed_sec=round(max(0.0, monotonic_fn() - t0), 3),
            cleanup_actions=(),
            leaked_worker_vms=0,
            leaked_smoke_volumes=0,
            dry_run=True,
            ok=True,
        )

    if infra is None:
        raise FileNotFoundError("Live smoke-live requires loaded OciInfraManifest (infra_manifest.json)")
    runner = oci_runner or OciCliRunner(
        config_file=(
            cache_root / "xdg_config" / "oci" / "config"
            if (cache_root / "xdg_config" / "oci" / "config").is_file()
            else None
        ),
        dry_run=False,
    )
    local_rclone_conf = resolve_rclone_config_path(cache_root, rclone_config)
    peer_ledgers = [
        p
        for p in (cache_root / "drive_upload_ledger.jsonl",)
        if p.is_file()
    ]

    # Live state tracked for fail-closed `finally:` cleanup
    head_ocid: str = ""
    head_launched_by_us: bool = False
    head_public_ip: str = ""
    head_private_ip: str = ""
    head_ad: str = infra.availability_domains[0]
    head_shape: str = "VM.Standard.E5.Flex"
    head_role: str = "drain_x86"
    head_ocpus: int = 1
    head_mem_gbs: int = 4
    head_hourly_usd: float = 0.038
    s1_passed: bool = False

    worker_ocid: str = ""
    worker_terminated: bool = False
    smoke_vol_ocid: str = ""
    smoke_vol_deleted: bool = False
    active_attachment_ocid: str = ""
    drive_smoke_uploaded: bool = False
    drive_smoke_cleaned: bool = False

    cleanup_actions: list[str] = []
    warnings: list[str] = []
    run_status: str = "FAILED"
    recorded_usd: float = 0.0

    try:
        # ------------------------------------------------------------------
        # Stage S0: Intra-VCN TCP 22 Ingress Security List Pre-Flight
        # ------------------------------------------------------------------
        s0_receipt = ensure_intra_vcn_ssh_ingress(runner, infra, dry_run=False)

        # ------------------------------------------------------------------
        # Stage S1: Live On-Demand Head Node (A1.Flex -> E5.Flex fallback)
        # ------------------------------------------------------------------
        existing_head = _find_existing_running_head_vm(runner, infra.compartment_ocid)
        if existing_head is not None:
            head_ocid = str(existing_head["id"])
            head_ad = str(existing_head.get("availability-domain") or infra.availability_domains[0])
            head_shape = str(existing_head.get("shape") or "VM.Standard.E5.Flex")
            cfg = existing_head.get("shape-config") if isinstance(existing_head.get("shape-config"), Mapping) else {}
            head_ocpus = int(float(cfg.get("ocpus") or (2 if head_shape == "VM.Standard.A1.Flex" else 1)))
            head_mem_gbs = int(float(cfg.get("memory-in-gbs") or (12 if head_shape == "VM.Standard.A1.Flex" else 4)))
            head_role = "drain_a1" if head_shape == "VM.Standard.A1.Flex" else "drain_x86"
            head_hourly_usd = 0.0 if head_role == "drain_a1" else 0.038
            reused_existing = True
        else:
            pick = select_drain_head_shape_and_ad(
                runner,
                infra.tenancy_ocid,
                availability_domains=infra.availability_domains,
                allow_e5_fallback=True,
                x86_image_ocid=infra.x86_64_image_ocid or DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
                aarch64_image_ocid=infra.aarch64_image_ocid or DEFAULT_PHOENIX_AARCH64_IMAGE_OCID,
            )
            head_ad = str(pick["availability_domain"])
            head_shape = str(pick["shape"])
            head_role = str(pick["role"])
            head_ocpus = int(pick["ocpus"])
            head_mem_gbs = int(pick["memory_gbs"])
            head_hourly_usd = float(pick["hourly_usd"])
            head_runtime_max = int(pick["runtime_max_sec"])
            head_ci = render_worker_cloud_init(head_role, runtime_max_sec=head_runtime_max)  # type: ignore[arg-type]
            head_tags = {
                "vardictrust_role": "drain_head",
                "vardictrust_head_flavor": head_role,
                "vardictrust_max_runtime_sec": str(head_runtime_max),
            }
            head_ocid = _launch_oci_vm(
                runner,
                infra,
                cache_root,
                display_name=f"vardictrust-{head_role}-head",
                availability_domain=head_ad,
                shape=head_shape,
                ocpus=head_ocpus,
                memory_gbs=head_mem_gbs,
                image_ocid=str(pick["image_ocid"]),
                boot_volume_gb=A1_PERMANENT_BOOT_GB,
                cloud_init_text=head_ci,
                freeform_tags=head_tags,
                preemptible=False,
                sleep_fn=sleep_fn,
            )
            head_launched_by_us = True
            reused_existing = False

        head_public_ip, head_private_ip = _resolve_instance_ips(
            runner, infra.compartment_ocid, head_ocid, infra.vcn_cidr
        )
        _wait_for_ssh_and_cloud_init(
            head_public_ip,
            infra.ssh_private_key_path,
            subprocess_runner=subprocess_runner,
            sleep_fn=sleep_fn,
            monotonic_fn=monotonic_fn,
        )

        # Sync study Python code + REPO_ROOT/harness/ onto Head VM so `run_resilient_drain_daemon`,
        # `verify_bundle_remote_md5_and_sq_m5`, and `compare_vcf.py` run natively
        eff_repo_root = Path(repo_root) if repo_root else Path(REPO_ROOT)
        study_src_dir = (eff_repo_root / "benchmarks" / "clinical-v2-study") if repo_root else _STUDY_DIR
        study_b64 = _tar_gz_b64_entries(study_src_dir, _STUDY_SYNC_ENTRIES)
        _stream_tar_gz_b64_to_vm(
            head_public_ip,
            infra.ssh_private_key_path,
            study_b64,
            "/mnt/media_backups/vardictrust-clinical-v2-study-cache/repo/benchmarks/clinical-v2-study",
            subprocess_runner=subprocess_runner,
        )
        harness_b64 = _tar_gz_b64_entries(eff_repo_root, _REPO_HARNESS_SYNC_ENTRIES)
        _stream_tar_gz_b64_to_vm(
            head_public_ip,
            infra.ssh_private_key_path,
            harness_b64,
            "/mnt/media_backups/vardictrust-clinical-v2-study-cache/repo",
            subprocess_runner=subprocess_runner,
        )

        # Verify tmpfs mount, mode 0700, Head binaries, and deadman service
        head_bin_checks = _render_fail_closed_binary_checks((*REQUIRED_HEAD_BINARIES, "python"))
        deadman_check = (
            "systemctl is-active --quiet vardictrust-deadman.service"
            if head_role == "drain_x86"
            else "true"
        )
        s1_verify_script = (
            "set -euo pipefail\n"
            'export PATH="/mnt/media_backups/vardictrust-clinical-v2-study-cache/conda-cli/bin:/opt/vardictrust/oci-venv/bin:/mnt/media_backups/vardictrust-clinical-v2-study-cache/oci-venv/bin:$PATH"\n'
            f"mountpoint -q {shlex.quote(REMOTE_TMPFS_RCLONE_DIR)}\n"
            f'test "$(stat -c \'%a\' {shlex.quote(REMOTE_TMPFS_RCLONE_DIR)})" = "700"\n'
            f'test "$(stat -f -c \'%T\' {shlex.quote(REMOTE_TMPFS_RCLONE_DIR)})" = "tmpfs"\n'
            f"{head_bin_checks}\n"
            f"{deadman_check}\n"
            'echo "HEAD_OK"\n'
        )
        _run_ssh(
            head_public_ip,
            infra.ssh_private_key_path,
            s1_verify_script,
            subprocess_runner=subprocess_runner,
        )

        # Push home OAuth + peer ledger to Head VM RAM tmpfs (0400)
        push_receipt_1 = push_oauth_fn(
            head_public_ip,
            infra.ssh_private_key_path,
            local_rclone_conf,
            peer_ledger_paths=peer_ledgers,
            remote=remote,
            cache_dir=cache_root,
            runner=subprocess_runner,
        )
        oauth_push_ok = bool(push_receipt_1.get("ok"))
        if not oauth_push_ok:
            raise RuntimeError(f"Initial OAuth push to Head VM {head_public_ip} did not return ok=True")

        # Live PAUSED_OAUTH_WAIT fault injection -> home push -> auto-resume COMPLETED
        _run_ssh(
            head_public_ip,
            infra.ssh_private_key_path,
            _build_stage1_oauth_fault_script(remote),
            subprocess_runner=subprocess_runner,
        )
        push_receipt_2 = push_oauth_fn(
            head_public_ip,
            infra.ssh_private_key_path,
            local_rclone_conf,
            peer_ledger_paths=peer_ledgers,
            remote=remote,
            cache_dir=cache_root,
            runner=subprocess_runner,
        )
        if not bool(push_receipt_2.get("ok")):
            raise RuntimeError("OAuth refresh push after PAUSED_OAUTH_WAIT fault injection failed")
        _run_ssh(
            head_public_ip,
            infra.ssh_private_key_path,
            _build_stage1_oauth_resume_script(remote),
            subprocess_runner=subprocess_runner,
        )

        # Live Instance-Principal Always-Free Object Storage put/head/delete <= 9.0 GB decimal cap
        os_res = _run_ssh(
            head_public_ip,
            infra.ssh_private_key_path,
            _build_stage1_object_storage_script(bucket, namespace),
            subprocess_runner=subprocess_runner,
        )
        os_live_bytes = 0
        os_stdout = (os_res.stdout or "").strip()
        if os_stdout:
            try:
                last_ln = os_stdout.splitlines()[-1]
                parsed_os = json.loads(last_ln)
                os_live_bytes = max(0, int(parsed_os.get("live_bytes", 0)))
            except (ValueError, TypeError):
                os_live_bytes = 0

        s1_passed = True
        s1_receipt = StageS1HeadNodeReceipt(
            instance_ocid=head_ocid,
            reused_existing=reused_existing,
            availability_domain=head_ad,
            shape=head_shape,
            role=head_role,
            ocpus=head_ocpus,
            memory_gbs=head_mem_gbs,
            hourly_usd=head_hourly_usd,
            public_ip=head_public_ip,
            private_ip=head_private_ip,
            tmpfs_verified=True,
            binaries_verified=REQUIRED_HEAD_BINARIES,
            deadman_active=(head_role == "drain_x86"),
            oauth_push_ok=True,
            oauth_fault_injection_paused_verified=True,
            oauth_fault_injection_resumed_verified=True,
            object_storage_bucket=bucket,
            object_storage_namespace=namespace,
            object_storage_live_bytes=os_live_bytes,
            object_storage_put_delete_verified=True,
            dry_run=False,
            ok=True,
        )

        # ------------------------------------------------------------------
        # Stage S2: 2 OCPU / 16 GB Preemptible Worker Canary + 50 GB BV Handoff
        # ------------------------------------------------------------------
        if skip_stage_s2:
            s2_receipt = StageS2WorkerCanaryReceipt(
                skipped=True,
                worker_ocid="",
                smoke_volume_ocid="",
                availability_domain=head_ad,
                shape="VM.Standard.E5.Flex",
                ocpus=SMOKE_CANARY_WORKER_OCPUS,
                memory_gbs=SMOKE_CANARY_WORKER_MEM_GBS,
                preemptible=True,
                binaries_verified=(),
                docker_data_root_verified=False,
                cram_sq_m5_verified=False,
                private_vcn_ssh_to_head_verified=False,
                self_terminated_verified=False,
                orphan_worker_boot_volumes=0,
                vpu_downgraded_to_zero=False,
                head_reattach_verified=False,
                drive_upload_md5_sq_m5_verified=False,
                drive_smoke_cleaned=False,
                smoke_volume_deleted=False,
                dry_run=False,
                ok=True,
            )
        else:
            smoke_vol_ocid = _create_smoke_block_volume(
                runner,
                infra.compartment_ocid,
                head_ad,
                size_gbs=SMOKE_CANARY_VOLUME_GB,
                vpus_per_gb=SMOKE_CANARY_VOLUME_VPUS,
            )
            worker_ci = render_worker_cloud_init(
                "compute_x86",
                runtime_max_sec=SMOKE_CANARY_WORKER_RUNTIME_MAX_SEC,
                include_unseen_soc_containers=False,
            )
            stage2_candidates = list(SMOKE_CANARY_FALLBACK_CANDIDATES)
            worker_shape: str = stage2_candidates[0][0]
            worker_preemptible: bool = stage2_candidates[0][1]
            for cand_idx, (cand_shape, cand_preempt) in enumerate(stage2_candidates):
                try:
                    worker_ocid = _launch_oci_vm(
                        runner,
                        infra,
                        cache_root,
                        display_name="vardictrust-oci-smoke-s2-canary",
                        availability_domain=head_ad,
                        shape=cand_shape,
                        ocpus=SMOKE_CANARY_WORKER_OCPUS,
                        memory_gbs=SMOKE_CANARY_WORKER_MEM_GBS,
                        image_ocid=infra.x86_64_image_ocid or DEFAULT_PHOENIX_X86_64_IMAGE_OCID,
                        boot_volume_gb=SMOKE_CANARY_WORKER_BOOT_GB,
                        cloud_init_text=worker_ci,
                        freeform_tags={
                            "vardictrust_role": "smoke_canary",
                            "vardictrust_max_runtime_sec": str(SMOKE_CANARY_WORKER_RUNTIME_MAX_SEC),
                        },
                        preemptible=cand_preempt,
                        sleep_fn=sleep_fn,
                    )
                    worker_shape = cand_shape
                    worker_preemptible = cand_preempt
                    break
                except RuntimeError as exc:
                    has_more = cand_idx + 1 < len(stage2_candidates)
                    if has_more and _is_oci_capacity_or_preemptible_error(exc):
                        warnings.append(
                            f"Stage S2 canary fallback from {cand_shape} (preemptible={cand_preempt}): "
                            f"{redact_secret_text(str(exc))[:240]}"
                        )
                        sleep_fn(65.0)
                        continue
                    raise
            active_attachment_ocid, worker_dev_hint = _attach_paravirtualized_volume(
                runner, worker_ocid, smoke_vol_ocid, is_read_only=False, sleep_fn=sleep_fn
            )
            worker_public_ip, _worker_private_ip = _resolve_instance_ips(
                runner, infra.compartment_ocid, worker_ocid, infra.vcn_cidr
            )
            _wait_for_ssh_and_cloud_init(
                worker_public_ip,
                infra.ssh_private_key_path,
                subprocess_runner=subprocess_runner,
                sleep_fn=sleep_fn,
                monotonic_fn=monotonic_fn,
            )

            # Format & mount 50 GB @ 20 VPU smoke Block Volume at /mnt/media_backups/oci_volumes/smoke_s2
            _run_ssh(
                worker_public_ip,
                infra.ssh_private_key_path,
                _build_stage2_mount_format_script(worker_dev_hint, format_ext4=True),
                subprocess_runner=subprocess_runner,
            )

            # Sync REPO_ROOT/harness/ onto worker VM into $CACHE/repo/harness/
            _stream_tar_gz_b64_to_vm(
                worker_public_ip,
                infra.ssh_private_key_path,
                harness_b64,
                "/mnt/media_backups/vardictrust-clinical-v2-study-cache/repo",
                subprocess_runner=subprocess_runner,
            )

            # Verify Plane 0/1 binaries & Docker data-root under /mnt/media_backups/
            worker_bin_checks = _render_fail_closed_binary_checks((*REQUIRED_WORKER_BINARIES, "python"))
            worker_verify_script = (
                "set -euo pipefail\n"
                'export PATH="/mnt/media_backups/vardictrust-clinical-v2-study-cache/conda-cli/bin:/opt/vardictrust/oci-venv/bin:/mnt/media_backups/vardictrust-clinical-v2-study-cache/oci-venv/bin:$PATH"\n'
                f"{worker_bin_checks}\n"
                'python3 -c \'import json; d=json.load(open("/etc/docker/daemon.json")); assert str(d.get("data-root","")).startswith("/mnt/media_backups/"), d\'\n'
                'echo "WORKER_BINS_OK"\n'
            )
            _run_ssh(
                worker_public_ip,
                infra.ssh_private_key_path,
                worker_verify_script,
                subprocess_runner=subprocess_runner,
            )

            # Build real 172T_S8 smoke inputs locally, stream to worker 50 GB BV, transcode CRAM 3.1 + .crai + @SQ M5
            local_172t_dir = cache_root / "tmp" / f"smoke_172t_{os.getpid()}_{secrets.token_hex(4)}"
            try:
                smoke_172t = prepare_real_172t_smoke_inputs(
                    local_172t_dir,
                    samtools_bin=samtools_bin,
                    repo_root=repo_root,
                )
                m5_contig_1 = str(smoke_172t["m5_contig_1"])
                inputs_b64 = _tar_gz_b64_entries(
                    local_172t_dir,
                    ("hs38DH_chr1.fa", "hs38DH_chr1.fa.fai", "hs38DH_chr1.dict", "172T_S8.reheader.sam"),
                )
            finally:
                shutil.rmtree(local_172t_dir, ignore_errors=True)

            remote_172t_dir = f"{SMOKE_VOLUME_MOUNT_DIR}/prestage/smoke_172t"
            _stream_tar_gz_b64_to_vm(
                worker_public_ip,
                infra.ssh_private_key_path,
                inputs_b64,
                remote_172t_dir,
                subprocess_runner=subprocess_runner,
            )

            cram_script = (
                "set -euo pipefail\n"
                'export PATH="/mnt/media_backups/vardictrust-clinical-v2-study-cache/conda-cli/bin:$PATH"\n'
                f"DIR={shlex.quote(remote_172t_dir)}\n"
                'samtools sort -O cram,version=3.1 --reference "$DIR/hs38DH_chr1.fa" '
                '--write-index -o "$DIR/172T_S8.final.cram##idx##$DIR/172T_S8.final.cram.crai" '
                '"$DIR/172T_S8.reheader.sam"\n'
                'samtools quickcheck -v "$DIR/172T_S8.final.cram"\n'
                f'samtools view -H "$DIR/172T_S8.final.cram" | grep -qi {shlex.quote(f"M5:{m5_contig_1}")}\n'
                'rm -f "$DIR/172T_S8.reheader.sam"\n'
                f"sync && sudo umount {shlex.quote(SMOKE_VOLUME_MOUNT_DIR)}\n"
            )
            _run_ssh(
                worker_public_ip,
                infra.ssh_private_key_path,
                cram_script,
                subprocess_runner=subprocess_runner,
            )

            # Verify private-VCN 10.42.1.x TCP port 22 connectivity directly from worker to Head VM
            vcn_ssh_script = (
                "set -euo pipefail\n"
                f"timeout 10 bash -c 'exec 3<>/dev/tcp/{head_private_ip}/22 && head -c 16 <&3 | grep -q SSH-'\n"
            )
            _run_ssh(
                worker_public_ip,
                infra.ssh_private_key_path,
                vcn_ssh_script,
                subprocess_runner=subprocess_runner,
            )

            # Trigger Instance-Principal self-termination on worker VM and verify TERMINATED + 0 orphan boot volumes
            _run_ssh(
                worker_public_ip,
                infra.ssh_private_key_path,
                "sudo /usr/local/bin/vardictrust-oci-self-terminate.sh",
                allowed_rcs=(0, 255),
                timeout_sec=120.0,
                subprocess_runner=subprocess_runner,
            )
            if not _poll_instance_terminated(
                runner,
                worker_ocid,
                sleep_fn=sleep_fn,
                monotonic_fn=monotonic_fn,
            ):
                raise RuntimeError(f"Worker VM {worker_ocid} did not reach TERMINATED after self-terminate trigger")
            worker_terminated = True
            worker_att_ocid = active_attachment_ocid
            active_attachment_ocid = ""
            if worker_att_ocid and not _poll_volume_attachment_detached(
                runner,
                worker_att_ocid,
                sleep_fn=sleep_fn,
                monotonic_fn=monotonic_fn,
            ):
                raise RuntimeError(
                    f"Worker volume attachment {worker_att_ocid} did not reach DETACHED after worker termination"
                )

            bv_deadline = monotonic_fn() + 60.0
            orphan_bvs = _count_unattached_boot_volumes(runner, infra.compartment_ocid, head_ad)
            while orphan_bvs != 0 and monotonic_fn() < bv_deadline:
                sleep_fn(5.0)
                orphan_bvs = _count_unattached_boot_volumes(runner, infra.compartment_ocid, head_ad)
            if orphan_bvs != 0:
                raise RuntimeError(
                    f"Expected 0 orphan unattached worker boot volumes in {head_ad}, found {orphan_bvs}"
                )

            # 20 -> 0 VPU downgrade + wait for AVAILABLE + zero-copy re-attach to Head VM
            scale_block_volume_vpu(runner, smoke_vol_ocid, 0)
            _wait_for_volume_available(
                runner,
                smoke_vol_ocid,
                sleep_fn=sleep_fn,
                monotonic_fn=monotonic_fn,
            )
            active_attachment_ocid, head_dev_hint = _attach_paravirtualized_volume(
                runner, head_ocid, smoke_vol_ocid, is_read_only=False, sleep_fn=sleep_fn
            )
            _run_ssh(
                head_public_ip,
                infra.ssh_private_key_path,
                _build_stage2_mount_format_script(head_dev_hint, format_ext4=False),
                subprocess_runner=subprocess_runner,
            )

            # Upload 172T_S8 CRAM+CRAI with 64M chunks -> verify MD5 + @SQ M5 -> purge _oci_smoke/ -> umount
            drive_smoke_uploaded = True
            _run_ssh(
                head_public_ip,
                infra.ssh_private_key_path,
                _build_stage2_head_drive_verify_script(remote, remote_prefix, m5_contig_1),
                subprocess_runner=subprocess_runner,
            )
            drive_smoke_cleaned = True

            # Detach & delete 50 GB smoke Block Volume (--force)
            _detach_volume_and_wait(
                runner,
                active_attachment_ocid,
                sleep_fn=sleep_fn,
                monotonic_fn=monotonic_fn,
            )
            active_attachment_ocid = ""
            for del_attempt in range(6):
                try:
                    runner.run_json(["bv", "volume", "delete", "--volume-id", smoke_vol_ocid, "--force"])
                    break
                except RuntimeError as exc:
                    low = str(exc).lower()
                    if del_attempt < 5 and any(tok in low for tok in ("conflict", "incorrectstate", "attached")):
                        sleep_fn(5.0)
                        continue
                    raise
            smoke_vol_deleted = True

            s2_receipt = StageS2WorkerCanaryReceipt(
                skipped=False,
                worker_ocid=worker_ocid,
                smoke_volume_ocid=smoke_vol_ocid,
                availability_domain=head_ad,
                shape=worker_shape,
                ocpus=SMOKE_CANARY_WORKER_OCPUS,
                memory_gbs=SMOKE_CANARY_WORKER_MEM_GBS,
                preemptible=worker_preemptible,
                binaries_verified=REQUIRED_WORKER_BINARIES,
                docker_data_root_verified=True,
                cram_sq_m5_verified=True,
                private_vcn_ssh_to_head_verified=True,
                self_terminated_verified=True,
                orphan_worker_boot_volumes=orphan_bvs,
                vpu_downgraded_to_zero=True,
                head_reattach_verified=True,
                drive_upload_md5_sq_m5_verified=True,
                drive_smoke_cleaned=True,
                smoke_volume_deleted=True,
                dry_run=False,
                ok=True,
            )

        # If caller explicitly asked --no-keep-head, terminate our launched Head VM before leak audit
        if head_launched_by_us and not keep_head and head_ocid:
            _terminate_instance_and_wait(
                runner,
                head_ocid,
                sleep_fn=sleep_fn,
                monotonic_fn=monotonic_fn,
            )
            cleanup_actions.append(f"terminated_head:{head_ocid}")
            head_ocid_kept: str | None = None
            head_launched_by_us = False
        else:
            head_ocid_kept = head_ocid if keep_head else None

        leaked_vms, leaked_vols = _count_leaked_smoke_resources(runner, infra.compartment_ocid)
        elapsed_sec = max(0.0, monotonic_fn() - t0)
        recorded_usd = round(max(0.001, projected_usd * max(0.25, elapsed_sec / 900.0)), 6)
        run_status = "OK" if (leaked_vms == 0 and leaked_vols == 0) else "LEAK_DETECTED"
        overall_ok = bool(
            s0_receipt.ok
            and s1_receipt.ok
            and s2_receipt.ok
            and leaked_vms == 0
            and leaked_vols == 0
        )
        return OciLiveSmokeReport(
            stage_s0=s0_receipt,
            stage_s1=s1_receipt,
            stage_s2=s2_receipt,
            keep_head=bool(keep_head),
            head_kept_ocid=head_ocid_kept,
            projected_smoke_usd=projected_usd,
            recorded_smoke_usd=recorded_usd,
            elapsed_sec=round(elapsed_sec, 3),
            cleanup_actions=tuple(cleanup_actions),
            leaked_worker_vms=leaked_vms,
            leaked_smoke_volumes=leaked_vols,
            dry_run=False,
            ok=overall_ok,
            warnings=tuple(warnings),
        )
    finally:
        # Fail-closed cleanup: detach active smoke volume first, terminate canary worker,
        # delete smoke volume, purge temporary Drive objects, and reap unverified/unwanted Head VM.
        if active_attachment_ocid:
            try:
                _detach_volume_and_wait(
                    runner,
                    active_attachment_ocid,
                    sleep_fn=sleep_fn,
                    monotonic_fn=monotonic_fn,
                )
                cleanup_actions.append(f"finally_detached_volume:{active_attachment_ocid}")
                active_attachment_ocid = ""
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"finally volume detach failed: {redact_secret_text(str(exc))}")

        if worker_ocid and not worker_terminated:
            try:
                _terminate_instance_and_wait(
                    runner,
                    worker_ocid,
                    sleep_fn=sleep_fn,
                    monotonic_fn=monotonic_fn,
                )
                cleanup_actions.append(f"finally_terminated_worker:{worker_ocid}")
                worker_terminated = True
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"finally worker terminate failed: {redact_secret_text(str(exc))}")

        if smoke_vol_ocid and not smoke_vol_deleted:
            try:
                runner.run_json(["bv", "volume", "delete", "--volume-id", smoke_vol_ocid, "--force"])
                cleanup_actions.append(f"finally_deleted_volume:{smoke_vol_ocid}")
                smoke_vol_deleted = True
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"finally volume delete failed: {redact_secret_text(str(exc))}")

        if drive_smoke_uploaded and not drive_smoke_cleaned and head_public_ip:
            smoke_prefix = f"{remote_prefix.strip('/')}/{SMOKE_REMOTE_PREFIX_SUFFIX}".strip("/")
            try:
                _run_ssh(
                    head_public_ip,
                    infra.ssh_private_key_path,
                    (
                        'export PATH="/mnt/media_backups/vardictrust-clinical-v2-study-cache/conda-cli/bin:$PATH"; '
                        f"rclone purge --config {shlex.quote(REMOTE_TMPFS_RCLONE_CONF)} "
                        f"{shlex.quote(f'{remote}:{smoke_prefix}')}"
                    ),
                    timeout_sec=120.0,
                    subprocess_runner=subprocess_runner,
                )
                cleanup_actions.append(f"finally_purged_drive:{remote}:{smoke_prefix}")
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"finally drive purge failed: {redact_secret_text(str(exc))}")

        if head_launched_by_us and head_ocid and ((not keep_head) or (not s1_passed)):
            try:
                _terminate_instance_and_wait(
                    runner,
                    head_ocid,
                    sleep_fn=sleep_fn,
                    monotonic_fn=monotonic_fn,
                )
                cleanup_actions.append(f"finally_terminated_head:{head_ocid}")
            except Exception as exc:  # noqa: BLE001
                warnings.append(f"finally head terminate failed: {redact_secret_text(str(exc))}")

        elapsed_final = max(0.0, monotonic_fn() - t0)
        est_usd = recorded_usd if recorded_usd > 0.0 else round(
            max(0.001, projected_usd * max(0.1, elapsed_final / 900.0)), 6
        )
        try:
            eff_ledger.record(
                phase="smoke-live",
                resource_id=head_ocid or worker_ocid or "smoke-live",
                shape_or_sku=f"{head_shape}+canary" if not skip_stage_s2 else head_shape,
                status=run_status,
                elapsed_sec=elapsed_final,
                estimated_usd=est_usd,
                conservative_usd=max(est_usd, projected_usd),
                boot_volume_gb=float(A1_PERMANENT_BOOT_GB + (0 if skip_stage_s2 else SMOKE_CANARY_WORKER_BOOT_GB)),
                note=f"keep_head={keep_head} skip_s2={skip_stage_s2} cleanup={len(cleanup_actions)}",
            )
        except Exception as exc:  # noqa: BLE001
            warnings.append(f"finally spend ledger record failed: {redact_secret_text(str(exc))}")


__all__ = [
    "DEFAULT_SMOKE_OBJECT_STORAGE_BUCKET",
    "DEFAULT_SMOKE_OBJECT_STORAGE_NAMESPACE",
    "REQUIRED_HEAD_BINARIES",
    "REQUIRED_WORKER_BINARIES",
    "SMOKE_CANARY_VOLUME_GB",
    "SMOKE_CANARY_VOLUME_VPUS",
    "SMOKE_CANARY_WORKER_BOOT_GB",
    "SMOKE_CANARY_WORKER_MEM_GBS",
    "SMOKE_CANARY_WORKER_OCPUS",
    "SMOKE_CANARY_WORKER_RUNTIME_MAX_SEC",
    "SMOKE_MAX_BUDGET_USD",
    "SMOKE_REMOTE_PREFIX_SUFFIX",
    "SMOKE_VOLUME_LABEL",
    "SMOKE_VOLUME_MOUNT_DIR",
    "OciLiveSmokeReport",
    "StageS0SecurityListReceipt",
    "StageS1HeadNodeReceipt",
    "StageS2WorkerCanaryReceipt",
    "ensure_intra_vcn_ssh_ingress",
    "prepare_real_172t_smoke_inputs",
    "resolve_object_storage_config",
    "run_oci_live_smoke_suite",
]
