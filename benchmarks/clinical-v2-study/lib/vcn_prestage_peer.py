#!/usr/bin/env python3
"""
Intra-VCN (`10.42.0.0/16`) Read-Only Prestage Peer & Multi-Tier Retained Item Restorer.

Eliminates Google Drive `/sorry` HTTP 429 bottlenecks and redundant multi-hundred-GB
public S3 downloads across OCI Phoenix workers:
- Uses a dedicated OpenSSH forced-command (`vcn_prestage_ro_cat.py`) keypair scoped
  strictly to `from="10.42.0.0/16"` and stored only in RAM `tmpfs` (`0400`) on VMs
  (zero master SSH private keys placed on remote instances).
- Provides `restore_retained_items_multi_tier`:
    Tier A: Private VCN `10.42.1.x` LAN stream from `drain_a1` or active peer workers
    Tier B: Google Drive (`rclone copyto`)
    Tier C: Scoped `plane0_conveyor.py` direct public download (for Tier-0 or fallback items)
"""

from __future__ import annotations

import fcntl
import hashlib
import ipaddress
import json
import os
from pathlib import Path, PurePosixPath
import secrets
import shlex
import shutil
import socket
import subprocess
import sys
from typing import Any, Callable, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    DEFAULT_CACHE_DIR,
    resolve_cache_paths,
    validate_media_backups_path,
)
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    DEFAULT_REMOTE_PREFIX,
    _resolve_rclone_bin,
    classify_item_prep_tier,
)
from lib.modal_plane0_burst import redact_secret_text  # noqa: E402
from scripts.vcn_prestage_ro_cat import validate_prestage_rel_path  # noqa: E402

VCN_RO_KEY_REL: str = "xdg_config/oci/oci_vcn_ro_ed25519"
REMOTE_TMPFS_VCN_RO_KEY: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/rclone/vcn_ro_ed25519"
REMOTE_TMPFS_VCN_PEERS_JSON: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/rclone/vcn_peers.json"
FORCED_CMD_SCRIPT: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/repo/benchmarks/clinical-v2-study/scripts/vcn_prestage_ro_cat.py"

_OCI_VCN_NET = ipaddress.ip_network("10.42.0.0/16")
_REMOTE_TMPFS_DIR = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/rclone"


def _normalize_vcn_ip(raw_ip: str) -> str | None:
    cand = str(raw_ip or "").strip()
    if not cand:
        return None
    try:
        ip_obj = ipaddress.ip_address(cand)
    except ValueError:
        return None
    if ip_obj.version != 4 or ip_obj not in _OCI_VCN_NET:
        return None
    return str(ip_obj)


def _local_host_ipv4s() -> set[str]:
    ips: set[str] = {"127.0.0.1"}
    try:
        res = subprocess.run(
            ["hostname", "-I"],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=5.0,
            check=False,
        )
        for tok in (res.stdout or "").split():
            norm = _normalize_vcn_ip(tok)
            if norm:
                ips.add(norm)
    except (OSError, subprocess.SubprocessError):
        pass
    try:
        for info in socket.getaddrinfo(socket.gethostname(), None, socket.AF_INET):
            norm = _normalize_vcn_ip(str(info[4][0]))
            if norm:
                ips.add(norm)
    except OSError:
        pass
    return ips


def _run_quickcheck_if_aln(
    cand_path: Path,
    rel: str,
    *,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[Any]] = subprocess.run,
) -> bool:
    if not rel.lower().endswith((".bam", ".cram")):
        return True
    eff_path = (env or os.environ).get("PATH", "")
    st_bin = shutil.which("samtools", path=eff_path) or shutil.which("samtools")
    if not st_bin:
        c_st = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache/conda-cli/bin/samtools")
        if c_st.is_file():
            st_bin = str(c_st)
    if not st_bin:
        return True
    try:
        qc = runner(
            [st_bin, "quickcheck", str(cand_path)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
            text=True,
            timeout=120.0,
            check=False,
        )
        return int(getattr(qc, "returncode", 1)) == 0
    except (OSError, subprocess.SubprocessError):
        return False


def ensure_local_vcn_ro_keypair(
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
) -> tuple[Path, str]:
    """Ensure `<cache_dir>/xdg_config/oci/oci_vcn_ro_ed25519` (`0600`) + `.pub` exist cleanly."""
    cache_root = validate_media_backups_path(cache_dir, label="vcn_ro_cache_dir")
    priv_p = validate_media_backups_path(cache_root / VCN_RO_KEY_REL, label="vcn_ro_priv_key")
    pub_p = Path(f"{priv_p}.pub")
    priv_p.parent.mkdir(parents=True, exist_ok=True)
    lock_p = priv_p.parent / ".oci_vcn_ro_ed25519.lock"

    with open(lock_p, "a+", encoding="utf-8") as lfh:
        fcntl.flock(lfh.fileno(), fcntl.LOCK_EX)
        try:
            if not (priv_p.is_file() and priv_p.stat().st_size > 0 and pub_p.is_file() and pub_p.stat().st_size > 0):
                priv_p.unlink(missing_ok=True)
                pub_p.unlink(missing_ok=True)
                res = subprocess.run(
                    [
                        "ssh-keygen",
                        "-q",
                        "-t",
                        "ed25519",
                        "-N",
                        "",
                        "-C",
                        "vardictrust-vcn-ro",
                        "-f",
                        str(priv_p),
                    ],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                    timeout=30.0,
                    check=False,
                )
                if res.returncode != 0:
                    raise RuntimeError(
                        f"ssh-keygen failed for {priv_p} (rc={res.returncode}): {(res.stderr or '').strip()}"
                    )
            os.chmod(priv_p, 0o600)
            os.chmod(pub_p, 0o644)
            pub_line = pub_p.read_text(encoding="utf-8").strip()
        finally:
            fcntl.flock(lfh.fileno(), fcntl.LOCK_UN)

    if not pub_line.startswith("ssh-ed25519 "):
        raise RuntimeError(f"Unexpected VCN RO public key format in {pub_p}")
    return priv_p, pub_line


def build_vcn_ro_authorized_keys_entry(
    pubkey_line: str,
    script_path: str = FORCED_CMD_SCRIPT,
) -> str:
    """Build restricted OpenSSH `authorized_keys` line locked to `10.42.0.0/16` + forced command."""
    pub = " ".join(str(pubkey_line or "").strip().splitlines()).strip()
    if not pub.startswith("ssh-ed25519 ") or any(c in pub for c in ("\n", "\r", '"')):
        raise ValueError(f"Unsafe VCN RO SSH public key line: {pubkey_line!r}")
    scr = str(script_path or "").strip()
    if not scr.startswith("/") or any(c in scr for c in ("\n", "\r", '"', "'")):
        raise ValueError(f"Unsafe forced-command script path: {script_path!r}")
    return (
        'from="10.42.0.0/16",no-port-forwarding,no-X11-forwarding,no-agent-forwarding,no-pty,'
        f'command="/usr/bin/python3 {scr}" {pub}'
    )


def sync_vcn_ro_credentials_to_vm(
    vm_ip: str,
    master_ssh_key: Path | str,
    cache_dir: Path | str,
    peer_private_ips: Sequence[str],
    *,
    head_private_ip: str = "",
    ssh_user: str = "ubuntu",
    script_path: str = FORCED_CMD_SCRIPT,
    remote_tmpfs_key_path: str = REMOTE_TMPFS_VCN_RO_KEY,
    remote_tmpfs_peers_path: str = REMOTE_TMPFS_VCN_PEERS_JSON,
    runner: Callable[..., subprocess.CompletedProcess[Any]] = subprocess.run,
) -> dict[str, Any]:
    """
    Push forced-command `authorized_keys` entry + RAM-tmpfs VCN read-only key & peer list to a VM.

    Streams all credentials via SSH stdin (never on `argv`) and asserts `mountpoint -q`
    on the target RAM `tmpfs` directory so keys never land on block/boot disk.
    """
    master_key = validate_media_backups_path(master_ssh_key, label="master_ssh_key")
    priv_p, pub_line = ensure_local_vcn_ro_keypair(cache_dir)
    priv_text = priv_p.read_text(encoding="utf-8")
    auth_line = build_vcn_ro_authorized_keys_entry(pub_line, script_path=script_path)

    norm_head = _normalize_vcn_ip(head_private_ip) or ""
    ordered_peers: list[str] = []
    if norm_head:
        ordered_peers.append(norm_head)
    for raw_ip in peer_private_ips:
        norm = _normalize_vcn_ip(raw_ip)
        if norm and norm not in ordered_peers:
            ordered_peers.append(norm)

    peers_payload = {
        "head_private_ip": norm_head,
        "peer_private_ips": ordered_peers,
    }
    remote_key_p = validate_media_backups_path(remote_tmpfs_key_path, label="remote_tmpfs_vcn_ro_key")
    remote_peers_p = validate_media_backups_path(remote_tmpfs_peers_path, label="remote_tmpfs_vcn_peers")
    remote_tmpfs_dir = str(remote_key_p.parent)

    payload_json = json.dumps(
        {
            "auth_line": auth_line,
            "priv_key": priv_text,
            "peers_json": json.dumps(peers_payload, indent=2, sort_keys=True) + "\n",
            "tmpfs_dir": remote_tmpfs_dir,
            "remote_key": str(remote_key_p),
            "remote_peers": str(remote_peers_p),
        }
    )

    remote_py = """
import json, os, subprocess, sys
from pathlib import Path
d = json.load(sys.stdin)
tmpfs_dir = d["tmpfs_dir"]
subprocess.check_call(["mkdir", "-p", tmpfs_dir])
subprocess.check_call(["chmod", "0700", tmpfs_dir])
subprocess.check_call(["mountpoint", "-q", tmpfs_dir])

ssh_dir = Path.home() / ".ssh"
ssh_dir.mkdir(parents=True, exist_ok=True)
os.chmod(ssh_dir, 0o700)
ak = ssh_dir / "authorized_keys"
existing = [
    ln for ln in (ak.read_text(encoding="utf-8").splitlines() if ak.is_file() else [])
    if ln.strip() and "vardictrust-vcn-ro" not in ln
]
existing.append(d["auth_line"])
ak_tmp = ssh_dir / f".authorized_keys.{os.getpid()}.tmp"
fd = os.open(str(ak_tmp), os.O_CREAT | os.O_TRUNC | os.O_WRONLY, 0o600)
try:
    os.write(fd, ("\\n".join(existing) + "\\n").encode("utf-8"))
finally:
    os.close(fd)
os.replace(ak_tmp, ak)

def _atomic_tmpfs(dst_str: str, content: str, mode: int) -> None:
    dst = Path(dst_str)
    tmp = dst.with_name(f".{dst.name}.{os.getpid()}.tmp")
    wfd = os.open(str(tmp), os.O_CREAT | os.O_TRUNC | os.O_WRONLY, mode)
    try:
        os.write(wfd, content.encode("utf-8"))
    finally:
        os.close(wfd)
    os.replace(tmp, dst)

_atomic_tmpfs(d["remote_key"], d["priv_key"], 0o400)
_atomic_tmpfs(d["remote_peers"], d["peers_json"], 0o600)
print("VCN_RO_SYNC_OK")
"""

    res = runner(
        [
            "ssh",
            "-i",
            str(master_key),
            "-o",
            "BatchMode=yes",
            "-o",
            "IdentitiesOnly=yes",
            "-o",
            "StrictHostKeyChecking=accept-new",
            "-o",
            "ConnectTimeout=15",
            f"{ssh_user}@{str(vm_ip).strip()}",
            "python3 -c " + shlex.quote(remote_py),
        ],
        input=payload_json,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=60.0,
        check=False,
    )
    if int(getattr(res, "returncode", 1)) != 0:
        err = redact_secret_text((getattr(res, "stderr", "") or "").strip()[-400:])
        raise RuntimeError(f"VCN RO credential sync to {vm_ip} failed (rc={res.returncode}): {err}")

    return {
        "ok": True,
        "vm_ip": str(vm_ip).strip(),
        "peer_private_ips": ordered_peers,
        "head_private_ip": norm_head,
        "remote_key": str(remote_key_p),
        "remote_peers": str(remote_peers_p),
        "key_sha256": hashlib.sha256(priv_text.encode("utf-8")).hexdigest()[:16],
    }


def probe_items_on_head_volumes(
    head_public_ip: str,
    master_ssh_key: Path | str,
    rel_paths: Sequence[str],
    *,
    ssh_user: str = "ubuntu",
    runner: Callable[..., subprocess.CompletedProcess[Any]] = subprocess.run,
) -> bool:
    """
    Bounded (`timeout=20s`) SSH probe checking whether `rel_paths` are present as
    non-empty regular files under `drain_a1` mounted `/mnt/media_backups/oci_volumes/*/prestage/`
    or `/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage/`.
    """
    host = str(head_public_ip or "").strip()
    if not host or not rel_paths:
        return False
    valid_rels: list[str] = []
    for raw in rel_paths:
        valid_rels.append(validate_prestage_rel_path(raw))
    master_key = validate_media_backups_path(master_ssh_key, label="master_ssh_key")

    probe_py = (
        "import json, sys\n"
        "from pathlib import Path\n"
        "rels = json.load(sys.stdin)\n"
        "roots = [Path('/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage')]\n"
        "ov = Path('/mnt/media_backups/oci_volumes')\n"
        "if ov.is_dir(): roots.extend(sorted(ov.glob('*/prestage')))\n"
        "for rel in rels:\n"
        "    found = False\n"
        "    for r in roots:\n"
        "        c = r / rel\n"
        "        try:\n"
        "            if r.is_dir() and not c.is_symlink() and c.is_file() and c.stat().st_size > 0:\n"
        "                found = True\n"
        "                break\n"
        "        except OSError:\n"
        "            pass\n"
        "    if not found:\n"
        "        sys.exit(2)\n"
        "print('OK')\n"
    )
    try:
        res = runner(
            [
                "ssh",
                "-i",
                str(master_key),
                "-o",
                "BatchMode=yes",
                "-o",
                "IdentitiesOnly=yes",
                "-o",
                "StrictHostKeyChecking=accept-new",
                "-o",
                "ConnectTimeout=15",
                f"{ssh_user}@{host}",
                "python3 -c " + shlex.quote(probe_py),
            ],
            input=json.dumps(valid_rels),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=20.0,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return int(getattr(res, "returncode", 1)) == 0 and "OK" in str(getattr(res, "stdout", "") or "")


def _required_rels_for_dest(dest_rel: str) -> list[str]:
    clean = dest_rel[len("prestage/") :] if dest_rel.startswith("prestage/") else dest_rel
    clean = clean.lstrip("/")
    if not clean:
        return []
    rels = [clean]
    if clean.endswith(".cram"):
        rels.append(clean + ".crai")
    elif clean.endswith(".bam"):
        rels.append(clean + ".bai")
    return rels


def restore_retained_items_multi_tier(
    target_item_ids: Sequence[str],
    *,
    manifest_path: Path | str,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    rclone_config: Path | str | None = None,
    remote: str = DEFAULT_RCLONE_REMOTE,
    remote_prefix: str = DEFAULT_REMOTE_PREFIX,
    allow_direct_conveyor_fallback: bool = True,
    vcn_ro_key_path: Path | str = REMOTE_TMPFS_VCN_RO_KEY,
    vcn_peers_json_path: Path | str = REMOTE_TMPFS_VCN_PEERS_JSON,
    env: Mapping[str, str] | None = None,
    runner: Callable[..., subprocess.CompletedProcess[Any]] = subprocess.run,
) -> dict[str, Any]:
    """
    Restore retained manifest items across 3 resilient tiers:
      Tier A: Private VCN (`10.42.1.x`) read-only forced-command SSH stream (`head_private_ip` first)
      Tier B: Google Drive (`rclone copyto`)
      Tier C: Scoped `plane0_conveyor.py` public mirror download (Tier-0 or allowed fallback)
    """
    mf_p = validate_media_backups_path(manifest_path, label="manifest_path")
    study_root, prestage_dir = resolve_cache_paths(cache_dir)
    prestage_dir.mkdir(parents=True, exist_ok=True)
    mf = json.loads(mf_p.read_text(encoding="utf-8"))
    all_items = [dict(it) for it in (mf.get("items") or []) if isinstance(it, Mapping)]
    items_by_id = {str(it.get("id") or ""): it for it in all_items if it.get("id")}

    ordered_ids: list[str] = []
    for raw_iid in target_item_ids:
        iid = str(raw_iid or "").strip()
        if iid and iid not in ordered_ids:
            ordered_ids.append(iid)

    # Discover configured private VCN peers (head_private_ip first), skipping local IPs
    peer_ips: list[str] = []
    vcn_key_p = Path(vcn_ro_key_path)
    vcn_peers_p = Path(vcn_peers_json_path)
    if vcn_key_p.is_file() and vcn_peers_p.is_file():
        try:
            p_obj = json.loads(vcn_peers_p.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            p_obj = {}
        local_ips = _local_host_ipv4s()
        cand_raw: list[str] = []
        if isinstance(p_obj, Mapping):
            if p_obj.get("head_private_ip"):
                cand_raw.append(str(p_obj["head_private_ip"]))
            for pip in (p_obj.get("peer_private_ips") or []):
                cand_raw.append(str(pip))
        for raw_ip in cand_raw:
            norm = _normalize_vcn_ip(raw_ip)
            if norm and norm not in local_ips and norm not in peer_ips:
                peer_ips.append(norm)

    eff_rclone_conf: Path | None = None
    if rclone_config is not None:
        cp = Path(rclone_config)
        if cp.is_file():
            eff_rclone_conf = cp
    else:
        cand_conf = study_root / "xdg_config" / "rclone" / "rclone.conf"
        if cand_conf.is_file():
            eff_rclone_conf = cand_conf

    rc_bin = "rclone"
    if eff_rclone_conf is not None:
        try:
            rc_bin = _resolve_rclone_bin(env=env)
        except FileNotFoundError:
            rc_bin = "rclone"

    pfx = remote_prefix.strip("/")
    already_present: list[str] = []
    restored_vcn: list[str] = []
    restored_drive: list[str] = []
    materialized_conveyor: list[str] = []
    conveyor_fallback_items: list[dict[str, Any]] = []

    for iid in ordered_ids:
        it = items_by_id.get(iid)
        if not it:
            continue
        dest_rel = str(it.get("dest") or "").strip()
        rels = _required_rels_for_dest(dest_rel)
        if not rels:
            continue

        item_has_missing_after_ab = False
        for rel in rels:
            rel_norm = validate_prestage_rel_path(rel)
            dst = prestage_dir / PurePosixPath(rel_norm)
            if dst.is_file() and not dst.is_symlink() and dst.stat().st_size > 0:
                already_present.append(rel_norm)
                continue

            dst.parent.mkdir(parents=True, exist_ok=True)
            restored = False

            # Tier A: Private VCN 10.42.1.x peer pull
            if peer_ips and vcn_key_p.is_file():
                for pip in peer_ips:
                    dst_part = dst.with_name(f".{dst.name}.vcn.{os.getpid()}.{secrets.token_hex(4)}.part")
                    try:
                        with open(dst_part, "wb") as out_fh:
                            res = runner(
                                [
                                    "ssh",
                                    "-i",
                                    str(vcn_key_p),
                                    "-o",
                                    "BatchMode=yes",
                                    "-o",
                                    "IdentitiesOnly=yes",
                                    "-o",
                                    "StrictHostKeyChecking=accept-new",
                                    "-o",
                                    "ConnectTimeout=10",
                                    "-o",
                                    "Compression=no",
                                    f"ubuntu@{pip}",
                                    rel_norm,
                                ],
                                stdout=out_fh,
                                stderr=subprocess.PIPE,
                                timeout=14400.0,
                                check=False,
                            )
                        if (
                            int(getattr(res, "returncode", 1)) == 0
                            and dst_part.is_file()
                            and dst_part.stat().st_size > 0
                            and _run_quickcheck_if_aln(dst_part, rel_norm, env=env, runner=runner)
                        ):
                            os.replace(dst_part, dst)
                            restored_vcn.append(rel_norm)
                            restored = True
                            break
                    except (OSError, subprocess.SubprocessError):
                        pass
                    finally:
                        dst_part.unlink(missing_ok=True)

            # Tier B: Google Drive rclone copyto
            if not restored and eff_rclone_conf is not None:
                remote_target = f"{remote}:{pfx}/prestage/{rel_norm}" if pfx else f"{remote}:prestage/{rel_norm}"
                dst_part = dst.with_name(f".{dst.name}.drv.{os.getpid()}.{secrets.token_hex(4)}.part")
                try:
                    res = runner(
                        [
                            rc_bin,
                            "copyto",
                            "--config",
                            str(eff_rclone_conf),
                            "--retries",
                            "2",
                            "--low-level-retries",
                            "3",
                            remote_target,
                            str(dst_part),
                        ],
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        text=True,
                        timeout=14400.0,
                        check=False,
                    )
                    if (
                        int(getattr(res, "returncode", 1)) == 0
                        and dst_part.is_file()
                        and dst_part.stat().st_size > 0
                        and _run_quickcheck_if_aln(dst_part, rel_norm, env=env, runner=runner)
                    ):
                        os.replace(dst_part, dst)
                        restored_drive.append(rel_norm)
                        restored = True
                except (OSError, subprocess.SubprocessError):
                    pass
                finally:
                    dst_part.unlink(missing_ok=True)

            if not restored:
                item_has_missing_after_ab = True

        if item_has_missing_after_ab:
            is_tier0 = classify_item_prep_tier(it) == 0
            has_public_src = bool(it.get("urls") or it.get("url") or it.get("sra_accession"))
            if (is_tier0 or allow_direct_conveyor_fallback) and has_public_src:
                it_copy = dict(it)
                it_copy["pod_id"] = "P1"
                conveyor_fallback_items.append(it_copy)

    # Tier C: Scoped plane0_conveyor.py public materialization
    if conveyor_fallback_items:
        p0_items = [dict(it) for it in all_items if str(it.get("pod_id") or "") == "P0"]
        scoped_mf = dict(mf)
        scoped_mf["items"] = p0_items + conveyor_fallback_items
        tmp_dir = study_root / "tmp"
        tmp_dir.mkdir(parents=True, exist_ok=True)
        tmp_mf = tmp_dir / f"manifest_retained_fallback_{os.getpid()}_{secrets.token_hex(4)}.json"
        conveyor_script = _STUDY_DIR / "scripts" / "plane0_conveyor.py"
        try:
            tmp_mf.write_text(json.dumps(scoped_mf, indent=2) + "\n", encoding="utf-8")
            conv_env = dict(os.environ if env is None else env)
            conv_env.setdefault("STUDY_CACHE_DIR", str(study_root))
            conv_env.setdefault("VARDICTRUST_CLOUD_BURST", "1")
            conv_env.setdefault("SKIP_BLACKOUT", "1")
            conv_env.setdefault("STUDY_OCI_PATH_OVERRIDE", "1")
            runner(
                [
                    sys.executable,
                    str(conveyor_script),
                    "run-worker",
                    "--cache-dir",
                    str(study_root),
                    "--manifest",
                    str(tmp_mf),
                    "--min-free-gb",
                    "15",
                    "--max-rate-mbps",
                    "500",
                    "--threads",
                    str(max(2, os.cpu_count() or 2)),
                    "--pods",
                    "P1",
                ],
                env=conv_env,
                check=False,
            )
        finally:
            tmp_mf.unlink(missing_ok=True)

        for it_fb in conveyor_fallback_items:
            for rel in _required_rels_for_dest(str(it_fb.get("dest") or "")):
                rel_norm = validate_prestage_rel_path(rel)
                dst = prestage_dir / PurePosixPath(rel_norm)
                if dst.is_file() and not dst.is_symlink() and dst.stat().st_size > 0:
                    if rel_norm not in restored_vcn and rel_norm not in restored_drive:
                        materialized_conveyor.append(rel_norm)

    still_missing: list[str] = []
    for iid in ordered_ids:
        it = items_by_id.get(iid)
        if not it:
            still_missing.append(iid)
            continue
        rels = _required_rels_for_dest(str(it.get("dest") or ""))
        if not rels:
            still_missing.append(iid)
            continue
        for rel in rels:
            rel_norm = validate_prestage_rel_path(rel)
            dst = prestage_dir / PurePosixPath(rel_norm)
            if not (dst.is_file() and not dst.is_symlink() and dst.stat().st_size > 0):
                still_missing.append(rel_norm)

    return {
        "ok": len(still_missing) == 0,
        "already_present": already_present,
        "restored_vcn": restored_vcn,
        "restored_drive": restored_drive,
        "materialized_conveyor": materialized_conveyor,
        "still_missing": still_missing,
    }


__all__ = [
    "FORCED_CMD_SCRIPT",
    "REMOTE_TMPFS_VCN_PEERS_JSON",
    "REMOTE_TMPFS_VCN_RO_KEY",
    "VCN_RO_KEY_REL",
    "build_vcn_ro_authorized_keys_entry",
    "ensure_local_vcn_ro_keypair",
    "probe_items_on_head_volumes",
    "restore_retained_items_multi_tier",
    "sync_vcn_ro_credentials_to_vm",
]
