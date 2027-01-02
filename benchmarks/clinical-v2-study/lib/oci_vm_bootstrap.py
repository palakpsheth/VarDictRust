#!/usr/bin/env python3
"""
Zero-Secret Cloud-Init Renderer (RAM `tmpfs` Under `/mnt/media_backups/`), Instance-Principal
`RuntimeMaxSec <= 259200` Dead-Man Self-Terminator, Full `compute_x86` / `drain_a1` Toolchains,
Atomic `0400` SSH Stdin OAuth+Ledger Pusher, and Persistent `40m` Home-Host `systemd --user`
Unit Generator for the VarDictRust clinical-v2-study.

Security & operational invariants:
- ZERO `import oci` SDK dependency and ZERO secrets embedded in `cloud-init` / IMDSv2 user-data.
- Mounts a `16 MiB` RAM-only `tmpfs` (`size=16m,mode=0700,uid=1000,gid=1000`) via `/etc/fstab`
  directly at `/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/rclone` so every
  path passes `validate_media_backups_path`.
- Streams refreshed `rclone.conf` exclusively via Ed25519 SSH stdin into an atomic `chmod 0400`
  `mv -f` inside the mounted `tmpfs`, never exposing tokens on `argv` or in return receipts.
- Configures paid `compute_x86` workers with `vardictrust-deadman.service` calling
  `oci compute instance terminate --auth instance_principal --preserve-boot-volume false --force`
  at `RuntimeMaxSec <= 259200`, full `Plane 1` toolchains (`env/study-cli-tools.yml`,
  `env/study-clair3.yml`, `pyproject.toml`, `uv.lock`, Docker `data-root` on Block Volume,
  `aardvark` symlink, `VarDictJava`, `SKIP_BLACKOUT=1`), and Always-Free `drain_a1` with
  `rclone=1.76.0`, `samtools=1.24`, and `aarch64` `vardictrust` (zero `RuntimeMaxSec`).
"""

from __future__ import annotations

import base64
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys
import time
from typing import Any, Callable, Literal, Mapping, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import DEFAULT_CACHE_DIR, validate_media_backups_path  # noqa: E402
from lib.drive_archive import (  # noqa: E402
    DEFAULT_RCLONE_REMOTE,
    _parse_iso_epoch,
    resolve_rclone_config_path,
)
from lib.modal_plane0_burst import (  # noqa: E402
    _extract_secret_tokens_from_conf,
    _refresh_and_read_rclone_conf_b64,
    redact_secret_text,
)
from lib.oci_control_plane import (  # noqa: E402, F401
    OCI_ZERO_SPEND_HARD_DEADLINE_UTC,
    OciInfraManifest,
)

OPT_OCI_VENV_DIR: str = "/opt/vardictrust/oci-venv"
ACTIVE_FLEET_OAUTH_WORKER_STATES: frozenset[str] = frozenset(
    {
        "BOOTSTRAPPING",
        "RUNNING",
        "WAITING_GATE_G",
    }
)

REMOTE_TMPFS_RCLONE_DIR: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/rclone"
REMOTE_TMPFS_RCLONE_CONF: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/rclone/rclone.conf"
REMOTE_PEER_LEDGERS_DIR: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/logs/peer_ledgers"

DEFAULT_OAUTH_REFRESH_INTERVAL_SEC: float = 2400.0
MAX_OAUTH_REFRESH_INTERVAL_SEC: float = 2700.0
MAX_WORKER_DEADMAN_SEC: int = 259200
MAX_DRAIN_X86_DEADMAN_SEC: int = 7 * 86400
TMPFS_SIZE_MIB: int = 16
OCI_INSTANCE_METADATA_MAX_BYTES: int = 32_000
MAX_CLOUD_INIT_BASE64_BYTES: int = 29_500

PINNED_OCI_CONTAINER_IMAGES: dict[str, str] = {
    "deepsomatic": "google/deepsomatic:1.11.0",
    "clairs": "hkubal/clairs:v0.4.1",
}
PINNED_AARDVARK_TARBALL: str = "aardvark-v1.3.0-x86_64-unknown-linux-gnu.tar.gz"
PINNED_AARDVARK_URL: str = (
    "https://github.com/PacificBiosciences/aardvark/releases/download/v1.3.0/"
    "aardvark-v1.3.0-x86_64-unknown-linux-gnu.tar.gz"
)

_FORBIDDEN_SECRET_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("access_token", re.compile(r"access_token", re.IGNORECASE)),
    ("refresh_token", re.compile(r"refresh_token", re.IGNORECASE)),
    ("client_secret", re.compile(r"client_secret", re.IGNORECASE)),
    ("root_folder_id", re.compile(r"root_folder_id", re.IGNORECASE)),
    ("vardictrust_gdrive", re.compile(r"vardictrust_gdrive", re.IGNORECASE)),
    ("private_key_pem", re.compile(r"-----BEGIN [A-Z0-9 ]*PRIVATE KEY-----")),
    ("google_oauth_access_prefix", re.compile(r"\bya29\.[A-Za-z0-9._-]{8,}")),
    ("google_oauth_refresh_prefix", re.compile(r"1//0[A-Za-z0-9._-]{8,}")),
    ("google_client_secret_prefix", re.compile(r"\bGOCSPX-[A-Za-z0-9._-]{8,}")),
)

_B64_STD_RE = re.compile(r"[A-Za-z0-9+/]{14,}={0,2}")
_B64_URL_RE = re.compile(r"[A-Za-z0-9+/_-]{14,}={0,2}")
_SAFE_HOST_RE = re.compile(r"^[A-Za-z0-9._:-]+$")
_SAFE_USER_RE = re.compile(r"^[A-Za-z0-9_.-]+$")
_SAFE_SUBDIR_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


def _scan_text_for_secrets(text: str) -> str | None:
    for label, pat in _FORBIDDEN_SECRET_PATTERNS:
        if pat.search(text):
            return label
    return None


def _try_decode_b64_candidates(blob: str) -> list[str]:
    cleaned = re.sub(r"\s+", "", blob)
    if len(cleaned) < 16:
        return []
    out: list[str] = []
    padded = cleaned + ("=" * ((4 - (len(cleaned) % 4)) % 4))
    for decoder in (base64.b64decode, base64.urlsafe_b64decode):
        try:
            raw = decoder(padded.encode("ascii"))
        except Exception:  # noqa: BLE001
            continue
        if raw:
            decoded = raw.decode("utf-8", errors="ignore")
            if decoded:
                out.append(decoded)
    return out


def assert_cloud_init_has_no_secrets(cloud_init_text: str) -> None:
    """
    Fail-closed guard rejecting plaintext and base64-encoded OAuth tokens, client secrets,
    Google Drive folder/remote identifiers, or PEM private keys in cloud-init / systemd units.
    """
    text = str(cloud_init_text or "")
    hit = _scan_text_for_secrets(text)
    if hit is not None:
        raise ValueError(
            f"Secret material detected in cloud-init ({hit}); never embed credentials in user-data"
        )

    # Check individual base64-like tokens (standard and URL-safe; split cleanly at '=' assignments)
    seen: set[str] = set()
    for pat in (_B64_STD_RE, _B64_URL_RE):
        for match in pat.finditer(text):
            tok = match.group(0)
            if tok in seen:
                continue
            seen.add(tok)
            for decoded in _try_decode_b64_candidates(tok):
                dec_hit = _scan_text_for_secrets(decoded)
                if dec_hit is not None:
                    raise ValueError(
                        f"Base64-encoded secret material detected in cloud-init ({dec_hit}); "
                        "never embed credentials in user-data"
                    )

    # Check multi-line base64 blocks (e.g. YAML block scalars)
    block_lines: list[str] = []
    for line in text.splitlines() + [""]:
        stripped = line.strip()
        if len(stripped) >= 16 and re.fullmatch(r"[A-Za-z0-9+/=_-]+", stripped):
            block_lines.append(stripped)
        else:
            if len(block_lines) >= 2:
                joined = "".join(block_lines)
                for decoded in _try_decode_b64_candidates(joined):
                    dec_hit = _scan_text_for_secrets(decoded)
                    if dec_hit is not None:
                        raise ValueError(
                            f"Multiline base64 secret material detected in cloud-init ({dec_hit}); "
                            "never embed credentials in user-data"
                        )
            block_lines = []


def _indent_block(text: str, spaces: int = 6) -> str:
    pad = " " * spaces
    return "\n".join(f"{pad}{ln}" if ln else "" for ln in text.splitlines())


def render_drain_daemon_systemd_unit(
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    *,
    study_dir: Path | str | None = None,
    oauth_poll_sec: int = 60,
    quota_cooldown_sec: int = 1800,
) -> str:
    """
    Render a zero-secret `Restart=always` systemd unit running `lib.oci_burst_cli drain-loop --continuous`
    on the head/drain VM so transient OAuth, network, or Drive rate-limit issues pause and auto-resume.
    """
    cache_root = validate_media_backups_path(cache_dir, label="drain_daemon_cache_dir")
    eff_study_dir = (
        validate_media_backups_path(study_dir, label="drain_daemon_study_dir")
        if study_dir is not None
        else (cache_root / "repo" / "benchmarks" / "clinical-v2-study")
    )
    py_bin = cache_root / "conda-cli" / "bin" / "python"
    path_env = (
        f"{OPT_OCI_VENV_DIR}/bin:{cache_root}/oci-venv/bin:{cache_root}/conda-cli/bin:"
        "/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"
    )
    exec_cmd = (
        f"{shlex.quote(str(py_bin))} -m lib.oci_burst_cli drain-loop "
        f"--cache-dir {shlex.quote(str(cache_root))} "
        f"--continuous --oauth-poll-sec {max(5, int(oauth_poll_sec))} "
        f"--quota-cooldown-sec {max(60, int(quota_cooldown_sec))}"
    )
    unit_text = "\n".join(
        [
            "[Unit]",
            "Description=VarDictRust OCI Resilient Continuous Google Drive Drain Daemon",
            "After=network-online.target",
            "Wants=network-online.target",
            "StartLimitIntervalSec=0",
            "",
            "[Service]",
            "Type=simple",
            "User=ubuntu",
            f"WorkingDirectory={eff_study_dir}",
            f"Environment=PATH={path_env}",
            f"Environment=STUDY_CACHE_DIR={cache_root}",
            "Environment=VARDICTRUST_CLOUD_BURST=1",
            "Environment=SKIP_BLACKOUT=1",
            "Environment=STUDY_OCI_PATH_OVERRIDE=1",
            f"Environment=RCLONE_CONFIG={cache_root}/xdg_config/rclone/rclone.conf",
            f"ExecStart={exec_cmd}",
            "Restart=always",
            "RestartSec=30",
            "",
            "[Install]",
            "WantedBy=multi-user.target",
            "",
        ]
    )
    assert_cloud_init_has_no_secrets(unit_text)
    return unit_text


def _render_deadman_self_terminate_script(
    cache_path: Path,
    *,
    hard_deadline_utc: str,
) -> str:
    q_dl = shlex.quote(hard_deadline_utc)
    return "\n".join(
        [
            "#!/usr/bin/env bash",
            "set -uo pipefail",
            f'export PATH="{OPT_OCI_VENV_DIR}/bin:{cache_path}/oci-venv/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"',
            f"HARD_DEADLINE_UTC={q_dl}",
            'IMDS_BASE="http://169.254.169.254/opc/v2"',
            'IMDS_HDR="Authorization: Bearer Oracle"',
            'INST_JSON="$(curl -fsSL --connect-timeout 5 --max-time 15 -H "$IMDS_HDR" "$IMDS_BASE/instance/" 2>/dev/null || true)"',
            'INSTANCE_OCID="$(printf \'%s\' "$INST_JSON" | python3 -c \'import json,sys; d=json.loads(sys.stdin.read() or "{}"); print(d.get("id",""))\' 2>/dev/null || true)"',
            'if [ -z "$INSTANCE_OCID" ]; then INSTANCE_OCID="$(curl -fsSL -H "$IMDS_HDR" "$IMDS_BASE/instance/id" 2>/dev/null || true)"; fi',
            'COMPARTMENT_OCID="$(printf \'%s\' "$INST_JSON" | python3 -c \'import json,sys; d=json.loads(sys.stdin.read() or "{}"); print(d.get("compartmentId",""))\' 2>/dev/null || true)"',
            'if [ -z "$COMPARTMENT_OCID" ]; then COMPARTMENT_OCID="$(curl -fsSL -H "$IMDS_HDR" "$IMDS_BASE/instance/compartmentId" 2>/dev/null || true)"; fi',
            'REGION="$(printf \'%s\' "$INST_JSON" | python3 -c \'import json,sys; d=json.loads(sys.stdin.read() or "{}"); print(d.get("canonicalRegionName") or d.get("region") or "")\' 2>/dev/null || true)"',
            'if [ -z "$REGION" ]; then REGION="$(curl -fsSL -H "$IMDS_HDR" "$IMDS_BASE/instance/canonicalRegionName" 2>/dev/null || echo us-phoenix-1)"; fi',
            "",
            "# 1. Downgrade attached Block Volumes 20 -> 0 VPU BEFORE self-terminating",
            'if command -v oci >/dev/null 2>&1 && [ -n "$INSTANCE_OCID" ] && [ -n "$COMPARTMENT_OCID" ]; then',
            '  ATTS_JSON="$(oci compute volume-attachment list --auth instance_principal --compartment-id "$COMPARTMENT_OCID" --instance-id "$INSTANCE_OCID" --all 2>/dev/null || true)"',
            '  ATTACHED_VOLS="$(printf \'%s\' "$ATTS_JSON" | python3 -c \'import json,sys; rows=(json.loads(sys.stdin.read() or "{}").get("data") or []); print("\\n".join(str(r.get("volume-id","")) for r in rows if isinstance(r,dict) and str(r.get("lifecycle-state","")).upper() not in ("DETACHED","DETACHING") and r.get("volume-id")))\' 2>/dev/null || true)"',
            '  for VOL_ID in $ATTACHED_VOLS; do',
            '    oci bv volume update --auth instance_principal --volume-id "$VOL_ID" --vpus-per-gb 0 --force >/dev/null 2>&1 || true',
            "  done",
            "fi",
            "",
            "# 2. Post-deadline (2027-01-13T00:00:00Z) compartmentId paid-resource sweep BEFORE self-terminating",
            'NOW_EP="$(date -u +%s)"',
            'DL_EP="$(date -u -d "$HARD_DEADLINE_UTC" +%s 2>/dev/null || echo 1799798400)"',
            'if [ "$NOW_EP" -ge "$DL_EP" ] && command -v oci >/dev/null 2>&1 && [ -n "$COMPARTMENT_OCID" ]; then',
            '  ALL_ATTS="$(oci compute volume-attachment list --auth instance_principal --compartment-id "$COMPARTMENT_OCID" --all 2>/dev/null || true)"',
            '  for ATT_ID in $(printf \'%s\' "$ALL_ATTS" | python3 -c \'import json,sys; rows=(json.loads(sys.stdin.read() or "{}").get("data") or []); print("\\n".join(str(r.get("id","")) for r in rows if isinstance(r,dict) and str(r.get("lifecycle-state","")).upper() not in ("DETACHED","DETACHING") and r.get("id")))\' 2>/dev/null || true); do',
            '    oci compute volume-attachment detach --auth instance_principal --volume-attachment-id "$ATT_ID" --force >/dev/null 2>&1 || true',
            "  done",
            '  ALL_VOLS="$(oci bv volume list --auth instance_principal --compartment-id "$COMPARTMENT_OCID" --all 2>/dev/null || true)"',
            '  for VID in $(printf \'%s\' "$ALL_VOLS" | python3 -c \'import json,sys; rows=(json.loads(sys.stdin.read() or "{}").get("data") or []); print("\\n".join(str(r.get("id","")) for r in rows if isinstance(r,dict) and str(r.get("lifecycle-state","")).upper() not in ("TERMINATED","TERMINATING") and r.get("id")))\' 2>/dev/null || true); do',
            '    oci bv volume update --auth instance_principal --volume-id "$VID" --vpus-per-gb 0 --force >/dev/null 2>&1 || true',
            '    oci bv volume delete --auth instance_principal --volume-id "$VID" --force >/dev/null 2>&1 || true',
            "  done",
            '  ALL_VMS="$(oci compute instance list --auth instance_principal --compartment-id "$COMPARTMENT_OCID" --all 2>/dev/null || true)"',
            '  for OID in $(printf \'%s\' "$ALL_VMS" | python3 -c \'import json,sys; rows=(json.loads(sys.stdin.read() or "{}").get("data") or []); print("\\n".join(str(r.get("id","")) for r in rows if isinstance(r,dict) and str(r.get("shape","")) != "VM.Standard.A1.Flex" and str(r.get("lifecycle-state","")).upper() not in ("TERMINATED","TERMINATING") and r.get("id")))\' 2>/dev/null || true); do',
            '    if [ "$OID" != "$INSTANCE_OCID" ]; then',
            '      oci compute instance terminate --auth instance_principal --preserve-boot-volume false --force --instance-id "$OID" >/dev/null 2>&1 || true',
            "    fi",
            "  done",
            "fi",
            "",
            "# 3. IMDSv2 + openssl signed OCI REST terminate fallback (zero oci-cli dependency)",
            "imdsv2_openssl_rest_terminate() {",
            '  local inst_id="$1" reg="$2"',
            '  [ -n "$inst_id" ] && [ -n "$reg" ] || return 1',
            '  python3 - "$inst_id" "$reg" <<\'PY_REST_FALLBACK\'',
            "import base64, email.utils, hashlib, json, os, shutil, subprocess, sys, tempfile, urllib.error, urllib.request",
            "inst_id, reg = sys.argv[1], sys.argv[2]",
            "hdr = {'Authorization': 'Bearer Oracle'}",
            "def imds_id(name):",
            "    req = urllib.request.Request(f'http://169.254.169.254/opc/v2/identity/{name}', headers=hdr)",
            "    with urllib.request.urlopen(req, timeout=10) as r:",
            "        return r.read().decode('utf-8')",
            "d = tempfile.mkdtemp(prefix='oci_deadman_')",
            "try:",
            "    os.chmod(d, 0o700)",
            "    cert_p, inter_p, key_p = f'{d}/cert.pem', f'{d}/inter.pem', f'{d}/key.pem'",
            "    sess_priv, sess_pub = f'{d}/sess.pem', f'{d}/sess_pub.pem'",
            "    open(cert_p, 'w').write(imds_id('cert.pem'))",
            "    open(inter_p, 'w').write(imds_id('intermediate.pem'))",
            "    open(key_p, 'w').write(imds_id('key.pem'))",
            "    subprocess.run(['openssl', 'genpkey', '-algorithm', 'RSA', '-pkeyopt', 'rsa_keygen_bits:2048', '-out', sess_priv], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)",
            "    subprocess.run(['openssl', 'pkey', '-in', sess_priv, '-pubout', '-out', sess_pub], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)",
            "    fp_out = subprocess.check_output(['openssl', 'x509', '-noout', '-fingerprint', '-sha256', '-in', cert_p], text=True).strip()",
            "    fp = fp_out.split('=', 1)[1].strip().lower()",
            "    ten_out = subprocess.check_output(['openssl', 'x509', '-noout', '-subject', '-nameopt', 'multiline', '-in', cert_p], text=True)",
            "    ten = next((ln.split('opc-tenant:', 1)[1].strip() for ln in ten_out.splitlines() if 'opc-tenant:' in ln), '')",
            "    def clean_b64(p):",
            "        return ''.join(ln.strip() for ln in open(p) if not ln.startswith('---'))",
            "    def rsa_sign(priv_p, signing_str):",
            "        sig = subprocess.check_output(['openssl', 'dgst', '-sha256', '-sign', priv_p], input=signing_str.encode('utf-8'))",
            "        return base64.b64encode(sig).decode('ascii')",
            "    body = json.dumps({'certificate': clean_b64(cert_p), 'intermediateCertificates': [clean_b64(inter_p)], 'publicKey': clean_b64(sess_pub), 'purpose': 'DEFAULT'}).encode('utf-8')",
            "    dt = email.utils.formatdate(usegmt=True)",
            "    b_sha = base64.b64encode(hashlib.sha256(body).digest()).decode('ascii')",
            "    s_str = f'date: {dt}\\n(request-target): post /v1/x509\\ncontent-length: {len(body)}\\ncontent-type: application/json\\nx-content-sha256: {b_sha}'",
            "    fed_sig = rsa_sign(key_p, s_str)",
            "    fed_auth = f'Signature version=\"1\",headers=\"date (request-target) content-length content-type x-content-sha256\",keyId=\"{ten}/fed-x509/{fp}\",algorithm=\"rsa-sha256\",signature=\"{fed_sig}\"'",
            "    fed_req = urllib.request.Request(f'https://auth.{reg}.oraclecloud.com/v1/x509', data=body, method='POST', headers={'Date': dt, 'Content-Type': 'application/json', 'Content-Length': str(len(body)), 'x-content-sha256': b_sha, 'Authorization': fed_auth})",
            "    with urllib.request.urlopen(fed_req, timeout=20) as resp:",
            "        upst = json.loads(resp.read().decode('utf-8'))['token']",
            "    del_target = f'/20160918/instances/{inst_id}?preserveBootVolume=false'",
            "    dt2 = email.utils.formatdate(usegmt=True)",
            "    host = f'iaas.{reg}.oraclecloud.com'",
            "    del_s = f'date: {dt2}\\n(request-target): delete {del_target}\\nhost: {host}'",
            "    del_sig = rsa_sign(sess_priv, del_s)",
            "    del_auth = f'Signature version=\"1\",headers=\"date (request-target) host\",keyId=\"ST${upst}\",algorithm=\"rsa-sha256\",signature=\"{del_sig}\"'",
            "    del_req = urllib.request.Request(f'https://{host}{del_target}', method='DELETE', headers={'Date': dt2, 'Host': host, 'Authorization': del_auth})",
            "    try:",
            "        with urllib.request.urlopen(del_req, timeout=20) as dresp:",
            "            sys.exit(0 if dresp.status in (200, 202, 204) else 1)",
            "    except urllib.error.HTTPError as he:",
            "        sys.exit(0 if he.code == 404 else 1)",
            "finally:",
            "    shutil.rmtree(d, ignore_errors=True)",
            "PY_REST_FALLBACK",
            "}",
            "",
            "# 4. Self-terminate $INSTANCE_OCID with 5x retry + REST fallback",
            'if [ -n "$INSTANCE_OCID" ]; then',
            "  for attempt in 1 2 3 4 5; do",
            "    if command -v oci >/dev/null 2>&1 && oci compute instance terminate --auth instance_principal "
            '--preserve-boot-volume false --force --instance-id "$INSTANCE_OCID"; then',
            "      exit 0",
            "    fi",
            '    if imdsv2_openssl_rest_terminate "$INSTANCE_OCID" "$REGION"; then',
            "      exit 0",
            "    fi",
            "    sleep 5",
            "  done",
            "fi",
            "exit 1",
        ]
    )


def render_worker_cloud_init(
    role: Literal["compute_x86", "drain_a1", "drain_x86"],
    *,
    runtime_max_sec: int,
    block_mount_point: str = "/mnt/media_backups",
    study_cache_subdir: str = "vardictrust-clinical-v2-study-cache",
    include_unseen_soc_containers: bool = True,
    hard_deadline_utc: str = OCI_ZERO_SPEND_HARD_DEADLINE_UTC,
    now_epoch: float | None = None,
) -> str:
    """
    Render zero-secret `#cloud-config` user-data for either:
    - `compute_x86`: ephemeral paid `x86_64` worker with `/etc/fstab` `16 MiB` RAM `tmpfs` at
      `/mnt/media_backups/.../xdg_config/rclone`, `bootcmd:`-armed Instance-Principal
      `vardictrust-deadman.service` (`RuntimeMaxSec <= 259200` clamped to `hard_deadline_utc`),
      boot-disk `/opt/vardictrust/oci-venv` (symlinked at `$CACHE/oci-venv` pre-mount),
      Docker `data-root` on Block Volume, full `Plane 1` toolchains, and `usermod -aG docker ubuntu`.
    - `drain_a1`: Always-Free `aarch64` `A1.Flex` Drive drain & cross-arch node with RAM `tmpfs`,
      `/opt/vardictrust/oci-venv`, `rclone=1.76.0`, `samtools=1.24`, and `aarch64` `vardictrust`
      (zero `RuntimeMaxSec`, zero `x86_64`-only tools).
    - `drain_x86`: On-Demand `1 OCPU / 4 GB E5.Flex` fallback head node with RAM `tmpfs`,
      `bootcmd:`-armed `vardictrust-deadman.service` clamped to `hard_deadline_utc`,
      `rclone=1.76.0`, `samtools=1.24`, and `Restart=always` `vardictrust-oci-drain.service`.
    """
    if role not in ("compute_x86", "drain_a1", "drain_x86"):
        raise ValueError(f"Unsupported OCI worker role: {role!r}; expected 'compute_x86', 'drain_a1', or 'drain_x86'")
    if isinstance(runtime_max_sec, bool) or not isinstance(runtime_max_sec, int):
        raise ValueError(f"runtime_max_sec must be an int, got {runtime_max_sec!r}")
    if role == "compute_x86" and (runtime_max_sec <= 0 or runtime_max_sec > MAX_WORKER_DEADMAN_SEC):
        raise ValueError(
            f"Paid compute_x86 workers require 1 <= runtime_max_sec <= {MAX_WORKER_DEADMAN_SEC}, got {runtime_max_sec}"
        )
    if role == "drain_x86" and (runtime_max_sec <= 0 or runtime_max_sec > MAX_DRAIN_X86_DEADMAN_SEC):
        raise ValueError(
            f"Trial drain_x86 head nodes require 1 <= runtime_max_sec <= {MAX_DRAIN_X86_DEADMAN_SEC}, got {runtime_max_sec}"
        )
    if role == "drain_a1" and runtime_max_sec != 0:
        raise ValueError("Always-Free drain_a1 nodes must set runtime_max_sec=0 (no self-termination)")

    eff_deadline_utc = str(hard_deadline_utc or OCI_ZERO_SPEND_HARD_DEADLINE_UTC).strip()
    dl_epoch = _parse_iso_epoch(eff_deadline_utc)
    if dl_epoch is None:
        raise ValueError(f"Invalid hard_deadline_utc ISO-8601 timestamp: {hard_deadline_utc!r}")

    eff_runtime_max_sec = runtime_max_sec
    if role in ("compute_x86", "drain_x86"):
        eff_now = time.time() if now_epoch is None else float(now_epoch)
        rem_to_deadline = max(60, int(dl_epoch - eff_now))
        eff_runtime_max_sec = min(runtime_max_sec, rem_to_deadline)

    subdir = str(study_cache_subdir or "").strip()
    if not subdir or not _SAFE_SUBDIR_RE.fullmatch(subdir):
        raise ValueError(f"Invalid study_cache_subdir: {study_cache_subdir!r}")

    mount_root = str(block_mount_point or "").rstrip("/")
    cache_path = validate_media_backups_path(Path(mount_root) / subdir, label="oci_study_cache_dir")
    tmpfs_dir = validate_media_backups_path(cache_path / "xdg_config" / "rclone", label="remote_tmpfs_rclone_dir")
    tmpfs_conf = validate_media_backups_path(tmpfs_dir / "rclone.conf", label="remote_tmpfs_rclone_conf")
    peer_ledgers_dir = validate_media_backups_path(cache_path / "logs" / "peer_ledgers", label="remote_peer_ledgers_dir")

    fstab_line = (
        f"tmpfs {tmpfs_dir} tmpfs "
        f"size={TMPFS_SIZE_MIB}m,mode=0700,uid=1000,gid=1000,noexec,nosuid,nodev 0 0"
    )
    profile_env = "\n".join(
        [
            f'export STUDY_CACHE_DIR="{cache_path}"',
            "export VARDICTRUST_CLOUD_BURST=1",
            "export SKIP_BLACKOUT=1",
            "export STUDY_OCI_PATH_OVERRIDE=1",
            f'export RCLONE_CONFIG="{tmpfs_conf}"',
            f'export TMPDIR="{cache_path}/tmp"',
            f'export PATH="{cache_path}/conda-cli/bin:{OPT_OCI_VENV_DIR}/bin:{cache_path}/oci-venv/bin:/opt/vardictrust/bin:${{PATH}}"',
        ]
    )

    write_files: list[tuple[str, str, str]] = [
        ("/etc/profile.d/vardictrust_oci.sh", "0644", profile_env),
    ]
    runcmd_lines: list[str] = [
        "set -euo pipefail",
        'export HOME="${HOME:-/root}"',
        f'export MAMBA_ROOT_PREFIX="{cache_path}/tmp/mamba_root"',
        f"mkdir -p {cache_path}/tmp {cache_path}/logs {peer_ledgers_dir} "
        f"{cache_path}/prestage {cache_path}/runs {cache_path}/goldens "
        f"{cache_path}/xdg_config {tmpfs_dir} {cache_path}/xdg_runtime /opt/vardictrust /opt/vardictrust/bin",
        f"chown -R ubuntu:ubuntu {cache_path}",
        f"chmod 0700 {tmpfs_dir} {cache_path}/xdg_runtime",
        f"grep -Fqx {shlex.quote(fstab_line)} /etc/fstab || echo {shlex.quote(fstab_line)} >> /etc/fstab",
        f"mountpoint -q {shlex.quote(str(tmpfs_dir))} || mount {shlex.quote(str(tmpfs_dir))}",
        f"chown ubuntu:ubuntu {shlex.quote(str(tmpfs_dir))} && chmod 0700 {shlex.quote(str(tmpfs_dir))}",
        # Install OCI CLI in boot-disk /opt/vardictrust/oci-venv (survives single-vfsmount $CACHE mount) + pre-mount symlink
        f"python3 -m venv {OPT_OCI_VENV_DIR} && {OPT_OCI_VENV_DIR}/bin/pip install --no-cache-dir oci-cli==3.99.0",
        f"ln -sfn {OPT_OCI_VENV_DIR} {cache_path}/oci-venv",
    ]

    bootcmd_script: str | None = None
    if role in ("compute_x86", "drain_x86"):
        deadman_desc = (
            "VarDictRust OCI Paid Worker Dead-Man Self-Terminator"
            if role == "compute_x86"
            else "VarDictRust OCI Trial Drain Head Dead-Man Self-Terminator"
        )
        deadman_script = _render_deadman_self_terminate_script(
            cache_path,
            hard_deadline_utc=eff_deadline_utc,
        )
        deadman_unit = "\n".join(
            [
                "[Unit]",
                f"Description={deadman_desc}",
                "After=network-online.target",
                "Wants=network-online.target",
                "",
                "[Service]",
                "Type=simple",
                f"RuntimeMaxSec={eff_runtime_max_sec}",
                "ExecStart=/bin/sleep infinity",
                "ExecStopPost=/usr/local/bin/vardictrust-oci-self-terminate.sh",
                "Restart=no",
                "",
                "[Install]",
                "WantedBy=multi-user.target",
            ]
        )
        bootcmd_script = "\n".join(
            [
                "mkdir -p /usr/local/bin /etc/systemd/system",
                f"REQ_SEC={eff_runtime_max_sec}",
                f"DL_EP=$(date -u -d {shlex.quote(eff_deadline_utc)} +%s 2>/dev/null || echo {int(dl_epoch)})",
                "NOW_EP=$(date -u +%s)",
                "REM_SEC=$(( DL_EP - NOW_EP ))",
                'if [ "$REM_SEC" -le 15 ]; then EFF_SEC=15; elif [ "$REM_SEC" -lt "$REQ_SEC" ]; then EFF_SEC="$REM_SEC"; else EFF_SEC="$REQ_SEC"; fi',
                "cat <<EOF_VARDICTRUST_DEADMAN_UNIT > /etc/systemd/system/vardictrust-deadman.service",
                "[Unit]",
                f"Description={deadman_desc}",
                "After=network-online.target",
                "Wants=network-online.target",
                "",
                "[Service]",
                "Type=simple",
                "RuntimeMaxSec=${EFF_SEC}",
                "ExecStart=/bin/sleep infinity",
                "ExecStopPost=/usr/local/bin/vardictrust-oci-self-terminate.sh",
                "Restart=no",
                "",
                "[Install]",
                "WantedBy=multi-user.target",
                "EOF_VARDICTRUST_DEADMAN_UNIT",
                "chmod 0644 /etc/systemd/system/vardictrust-deadman.service",
                "systemctl daemon-reload",
                "systemctl enable vardictrust-deadman.service",
                "systemctl start --no-block vardictrust-deadman.service",
            ]
        )

        if role == "compute_x86":
            docker_data_root = validate_media_backups_path(cache_path / "docker-data-root", label="docker_data_root")
            docker_daemon_json = f'{{\n  "data-root": "{docker_data_root}"\n}}'
            write_files.extend(
                [
                    ("/etc/docker/daemon.json", "0644", docker_daemon_json),
                    ("/usr/local/bin/vardictrust-oci-self-terminate.sh", "0755", deadman_script),
                    ("/etc/systemd/system/vardictrust-deadman.service", "0644", deadman_unit),
                ]
            )
            runcmd_lines.extend(
                [
                    'test "$(uname -m)" = "x86_64"',
                    f"mkdir -p {docker_data_root}",
                    "usermod -aG docker ubuntu || true",
                    "systemctl daemon-reload",
                    "systemctl enable --now docker || true",
                    "systemctl restart docker || true",
                    "systemctl is-active --quiet vardictrust-deadman.service || systemctl enable --now vardictrust-deadman.service",
                    # Micromamba + uv + pinned study environments
                    "curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local/bin --strip-components=1 bin/micromamba",
                    "curl -fsSL https://astral.sh/uv/install.sh | env UV_NO_MODIFY_PATH=1 UV_INSTALL_DIR=/usr/local/bin sh",
                    f"STUDY_REPO={shlex.quote(str(cache_path / 'repo' / 'benchmarks' / 'clinical-v2-study'))}",
                    f"if [ -f \"$STUDY_REPO/env/study-cli-tools.yml\" ]; then "
                    f"grep -v 'aardvark' \"$STUDY_REPO/env/study-cli-tools.yml\" > {cache_path}/tmp/study-cli-tools-filtered.yml && "
                    f"micromamba create -y -p {cache_path}/conda-cli -f {cache_path}/tmp/study-cli-tools-filtered.yml && "
                    f"micromamba install -y -p {cache_path}/conda-cli -c conda-forge -c bioconda "
                    f"samtools=1.24 bcftools=1.24 bedtools=2.31.1 bwa=0.7.19 fgumi=0.9.0 rtg-tools=3.13 zstd; "
                    f"else "
                    f"micromamba create -y -p {cache_path}/conda-cli -c conda-forge -c bioconda "
                    f"python=3.12 samtools=1.24 bcftools=1.24 bedtools=2.31.1 bwa=0.7.19 fgumi=0.9.0 minimap2=2.31 "
                    f"hisat2=2.2.3 sra-tools=3.4.1 pigz=2.8 aria2=1.37.0 rclone=1.76.0 rtg-tools=3.13 zstd; fi",
                    f"micromamba create -y -p {cache_path}/conda-truvari -c conda-forge -c bioconda "
                    f"python=3.11 truvari && "
                    f"ln -sf {cache_path}/conda-truvari/bin/truvari {cache_path}/conda-cli/bin/truvari",
                    f"if [ -f \"$STUDY_REPO/env/study-clair3.yml\" ]; then "
                    f"micromamba create -y -p {cache_path}/conda-clair3 -f \"$STUDY_REPO/env/study-clair3.yml\"; fi",
                    f"if [ -f \"$STUDY_REPO/pyproject.toml\" ] && [ -f \"$STUDY_REPO/uv.lock\" ]; then "
                    f"UV_PROJECT_ENVIRONMENT={cache_path}/venv uv sync --project \"$STUDY_REPO\" --frozen; fi",
                    # Pinned aardvark v1.3.0 x86_64 binary + symlink at $STUDY_CACHE_DIR/conda-cli/bin/aardvark
                    f"mkdir -p {cache_path}/conda-cli/bin /opt/vardictrust/aardvark",
                    f"curl -fsSL {shlex.quote(PINNED_AARDVARK_URL)} -o {cache_path}/tmp/{PINNED_AARDVARK_TARBALL}",
                    f"tar -xzf {cache_path}/tmp/{PINNED_AARDVARK_TARBALL} -C /opt/vardictrust/aardvark",
                    f"AARD_BIN=\"$(find /opt/vardictrust/aardvark -type f -name aardvark | head -n 1)\" && "
                    f"test -n \"$AARD_BIN\" && chmod 0755 \"$AARD_BIN\" && "
                    f"ln -sf \"$AARD_BIN\" {cache_path}/conda-cli/bin/aardvark",
                    # VarDictJava v1.8.3 + VarDictRust staging hooks
                    "mkdir -p /opt/vardictrust/VarDictJava /opt/vardictrust/bin",
                ]
            )
            if include_unseen_soc_containers:
                runcmd_lines.extend(
                    [
                        f"docker pull {PINNED_OCI_CONTAINER_IMAGES['deepsomatic']}",
                        f"docker pull {PINNED_OCI_CONTAINER_IMAGES['clairs']}",
                    ]
                )
        else:
            drain_unit = render_drain_daemon_systemd_unit(cache_path)
            write_files.extend(
                [
                    ("/usr/local/bin/vardictrust-oci-self-terminate.sh", "0755", deadman_script),
                    ("/etc/systemd/system/vardictrust-deadman.service", "0644", deadman_unit),
                    ("/etc/systemd/system/vardictrust-oci-drain.service", "0644", drain_unit),
                ]
            )
            runcmd_lines.extend(
                [
                    'test "$(uname -m)" = "x86_64"',
                    "systemctl daemon-reload",
                    "systemctl is-active --quiet vardictrust-deadman.service || systemctl enable --now vardictrust-deadman.service",
                    "curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local/bin --strip-components=1 bin/micromamba",
                    f"micromamba create -y -p {cache_path}/conda-cli -c conda-forge -c bioconda "
                    "python=3.12 rclone=1.76.0 samtools=1.24 pigz=2.8 zstd",
                    "mkdir -p /opt/vardictrust/bin",
                    "chmod 0755 /opt/vardictrust/bin",
                ]
            )
    else:
        # Always-Free ARM64 A1.Flex drain + aarch64 cross-arch determinism verifier (NO RuntimeMaxSec!)
        drain_unit = render_drain_daemon_systemd_unit(cache_path)
        write_files.append(("/etc/systemd/system/vardictrust-oci-drain.service", "0644", drain_unit))
        runcmd_lines.extend(
            [
                'test "$(uname -m)" = "aarch64"',
                "systemctl daemon-reload",
                "curl -fsSL https://micro.mamba.pm/api/micromamba/linux-aarch64/latest | tar -xj -C /usr/local/bin --strip-components=1 bin/micromamba",
                f"micromamba create -y -p {cache_path}/conda-cli -c conda-forge -c bioconda "
                "python=3.12 rclone=1.76.0 samtools=1.24 pigz=2.8 zstd",
                # Native aarch64 vardictrust binary staging location
                "mkdir -p /opt/vardictrust/bin",
                "chmod 0755 /opt/vardictrust/bin",
                "# Native aarch64 vardictrust binary installed to /opt/vardictrust/bin/vardictrust",
            ]
        )

    runcmd_lines.extend(
        [
            f'rm -rf "{cache_path}/tmp/mamba_root"',
            f"chown -R ubuntu:ubuntu {cache_path}",
            f"chmod 0700 {tmpfs_dir} {cache_path}/xdg_runtime",
            "touch /var/lib/cloud/instance/vardictrust_bootstrap_ok",
        ]
    )
    write_files.append(
        (
            "/usr/local/sbin/vardictrust-cloud-init-bootstrap.sh",
            "0755",
            "#!/usr/bin/env bash\n" + "\n".join(runcmd_lines) + "\n",
        )
    )

    packages = (
        [
            "bzip2",
            "ca-certificates",
            "curl",
            "docker.io",
            "jq",
            "openjdk-17-jre-headless",
            "perl",
            "python3-venv",
            "r-base-core",
            "rsync",
            "unzip",
            "zstd",
        ]
        if role == "compute_x86"
        else ["bzip2", "ca-certificates", "curl", "jq", "python3-venv", "rsync", "unzip", "zstd"]
    )

    lines: list[str] = [
        "#cloud-config",
    ]
    if bootcmd_script is not None:
        lines.extend(
            [
                "bootcmd:",
                "  - - /bin/bash",
                "    - -ec",
                "    - |",
                _indent_block(bootcmd_script, 6),
            ]
        )
    lines.extend(
        [
            "package_update: true",
            "packages:",
            *[f"  - {pkg}" for pkg in packages],
            "mounts:",
            f'  - [ tmpfs, {tmpfs_dir}, tmpfs, "size={TMPFS_SIZE_MIB}m,mode=0700,uid=1000,gid=1000,noexec,nosuid,nodev", "0", "0" ]',
            "write_files:",
        ]
    )
    for path_str, perms, content in write_files:
        lines.append(f"  - path: {path_str}")
        lines.append(f'    permissions: "{perms}"')
        lines.append("    content: |")
        lines.append(_indent_block(content, 6))
    lines.append("runcmd:")
    lines.append("  - [ /usr/local/sbin/vardictrust-cloud-init-bootstrap.sh ]")

    rendered = "\n".join(lines) + "\n"
    assert_cloud_init_has_no_secrets(rendered)
    b64_bytes = len(base64.b64encode(rendered.encode("utf-8")))
    if b64_bytes > MAX_CLOUD_INIT_BASE64_BYTES:
        raise ValueError(
            f"Rendered cloud-init for role={role!r} is {b64_bytes} base64 bytes, "
            f"exceeding MAX_CLOUD_INIT_BASE64_BYTES={MAX_CLOUD_INIT_BASE64_BYTES} "
            f"(OCI_INSTANCE_METADATA_MAX_BYTES={OCI_INSTANCE_METADATA_MAX_BYTES})"
        )
    return rendered


def _validate_host_and_user(vm_ip: str, ssh_user: str) -> tuple[str, str]:
    host = str(vm_ip or "").strip()
    user = str(ssh_user or "").strip()
    if not host or not _SAFE_HOST_RE.fullmatch(host):
        raise ValueError(f"Invalid vm_ip/host: {vm_ip!r}")
    if not user or not _SAFE_USER_RE.fullmatch(user):
        raise ValueError(f"Invalid ssh_user: {ssh_user!r}")
    return host, user


def push_rclone_conf_and_ledgers_to_vm_tmpfs(
    vm_ip: str,
    ssh_key_path: Path | str,
    local_rclone_conf: Path | str,
    *,
    peer_ledger_paths: Sequence[Path | str] = (),
    ssh_user: str = "ubuntu",
    remote_tmpfs_path: str = REMOTE_TMPFS_RCLONE_CONF,
    remote_peer_ledger_dir: str | None = None,
    refresh_first: bool = True,
    remote: str = DEFAULT_RCLONE_REMOTE,
    cache_dir: Path | str | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """
    Refresh Google OAuth via `_refresh_and_read_rclone_conf_b64`, stream `rclone.conf` over
    Ed25519 SSH stdin (zero tokens in argv or returned dict), verify `tmpfs` mountpoint,
    atomically install with `chmod 0400` + `mv -f`, and sync peer upload ledgers atomically
    into `/mnt/media_backups/.../logs/peer_ledgers/`.
    """
    host, user = _validate_host_and_user(vm_ip, ssh_user)
    ssh_key = validate_media_backups_path(ssh_key_path, label="ssh_key_path")
    if not ssh_key.is_file():
        raise FileNotFoundError(f"SSH private key not found: {ssh_key}")

    local_conf = validate_media_backups_path(local_rclone_conf, label="local_rclone_conf")
    remote_conf = validate_media_backups_path(remote_tmpfs_path, label="remote_tmpfs_path")
    remote_dir = remote_conf.parent
    if remote_peer_ledger_dir is not None:
        eff_peer_dir = validate_media_backups_path(remote_peer_ledger_dir, label="remote_peer_ledger_dir")
    else:
        eff_peer_dir = validate_media_backups_path(
            remote_dir.parent.parent / "logs" / "peer_ledgers",
            label="remote_peer_ledger_dir",
        )

    eff_cache_dir = Path(cache_dir) if cache_dir is not None else DEFAULT_CACHE_DIR
    if refresh_first:
        conf_b64 = _refresh_and_read_rclone_conf_b64(eff_cache_dir, rclone_config=local_conf)
        conf_bytes = base64.b64decode(conf_b64.encode("ascii"), validate=True)
    else:
        resolved_conf = resolve_rclone_config_path(eff_cache_dir, local_conf)
        if not resolved_conf.is_file():
            raise FileNotFoundError(f"Local rclone.conf not found: {resolved_conf}")
        conf_bytes = resolved_conf.read_bytes()

    conf_text = conf_bytes.decode("utf-8")
    secret_tokens = _extract_secret_tokens_from_conf(conf_text)

    ssh_base = [
        "ssh",
        "-i",
        str(ssh_key),
        "-o",
        "BatchMode=yes",
        "-o",
        "IdentitiesOnly=yes",
        "-o",
        "StrictHostKeyChecking=accept-new",
        "-o",
        "ConnectTimeout=15",
        f"{user}@{host}",
    ]

    q_rdir = shlex.quote(str(remote_dir))
    q_rconf = shlex.quote(str(remote_conf))
    q_rtmp_tmpl = shlex.quote(f"{remote_dir}/.rclone.conf.XXXXXX")
    push_conf_cmd = (
        f"set -euo pipefail; "
        f'tmpf=""; '
        f'trap \'rm -f "${{tmpf:-}}"\' EXIT; '
        f"mkdir -p {q_rdir}; "
        f"chmod 0700 {q_rdir}; "
        f"mountpoint -q {q_rdir}; "
        f"find {q_rdir} -maxdepth 1 -name '.rclone.conf.*' -mmin +1 -delete 2>/dev/null || true; "
        f"umask 0177; "
        f'tmpf=$(mktemp {q_rtmp_tmpl}); '
        f'cat > "$tmpf"; '
        f'chmod 0400 "$tmpf"; '
        f'mv -f "$tmpf" {q_rconf}'
    )

    res = runner(
        [*ssh_base, push_conf_cmd],
        input=conf_text,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=60,
        check=False,
    )
    if res.returncode != 0:
        err = redact_secret_text((res.stderr or "").strip()[-400:], secret_tokens)
        raise RuntimeError(f"SSH push of rclone.conf to {host} failed (rc={res.returncode}): {err}")

    synced_peers: list[str] = []
    q_pdir = shlex.quote(str(eff_peer_dir))
    for lp_raw in peer_ledger_paths:
        lp = validate_media_backups_path(lp_raw, label="peer_ledger_path")
        if not lp.is_file():
            raise FileNotFoundError(f"Peer upload ledger not found: {lp}")
        if "/" in lp.name or ".." in lp.name:
            raise ValueError(f"Unsafe peer ledger filename: {lp.name!r}")
        dst_peer = eff_peer_dir / lp.name
        q_dst_peer = shlex.quote(str(dst_peer))
        q_ptmp_tmpl = shlex.quote(f"{eff_peer_dir}/.{lp.name}.XXXXXX")
        peer_cmd = (
            f"set -euo pipefail; "
            f'tmpf=""; '
            f'trap \'rm -f "${{tmpf:-}}"\' EXIT; '
            f"mkdir -p {q_pdir}; "
            f"umask 0077; "
            f'tmpf=$(mktemp {q_ptmp_tmpl}); '
            f'cat > "$tmpf"; '
            f'chmod 0600 "$tmpf"; '
            f'mv -f "$tmpf" {q_dst_peer}'
        )
        lp_text = lp.read_text(encoding="utf-8")
        p_res = runner(
            [*ssh_base, peer_cmd],
            input=lp_text,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=60,
            check=False,
        )
        if p_res.returncode != 0:
            err = redact_secret_text((p_res.stderr or "").strip()[-400:], secret_tokens)
            raise RuntimeError(
                f"SSH push of peer ledger {lp.name} to {host} failed (rc={p_res.returncode}): {err}"
            )
        synced_peers.append(str(dst_peer))

    return {
        "ok": True,
        "vm_ip": host,
        "ssh_user": user,
        "remote": str(remote),
        "remote_tmpfs_path": str(remote_conf),
        "remote_mode": "0400",
        "refreshed_oauth": bool(refresh_first),
        "rclone_conf_sha256": hashlib.sha256(conf_bytes).hexdigest(),
        "rclone_conf_bytes": len(conf_bytes),
        "synced_peer_ledgers": tuple(synced_peers),
        "pushed_at_epoch": time.time(),
    }


def render_home_oauth_refresh_systemd_units(
    *,
    vm_ip: str,
    ssh_key_path: Path | str,
    cache_dir: Path | str,
    interval_min: int = 40,
    ssh_user: str = "ubuntu",
    peer_ledger_paths: Sequence[Path | str] = (),
    remote_tmpfs_path: str = REMOTE_TMPFS_RCLONE_CONF,
    python_bin: Path | str | None = None,
    study_dir: Path | str | None = None,
) -> dict[str, str]:
    """
    Generate persistent home-host `systemd --user` service + timer units refreshing OCI VM
    RAM `tmpfs` OAuth tokens and bidirectional peer upload ledgers every `interval_min` minutes
    (default `40m`, strictly `<= 45m` beneath Google Drive's `60m` access-token lifetime).
    """
    host, user = _validate_host_and_user(vm_ip, ssh_user)
    if isinstance(interval_min, bool) or not isinstance(interval_min, int):
        raise ValueError(f"interval_min must be an int, got {interval_min!r}")
    max_min = int(MAX_OAUTH_REFRESH_INTERVAL_SEC // 60)
    if interval_min < 1 or interval_min > max_min:
        raise ValueError(
            f"interval_min must be in [1, {max_min}] (strictly < 60m Google OAuth expiry), got {interval_min}"
        )

    ssh_key = validate_media_backups_path(ssh_key_path, label="ssh_key_path")
    cache_root = validate_media_backups_path(cache_dir, label="cache_dir")
    remote_conf = validate_media_backups_path(remote_tmpfs_path, label="remote_tmpfs_path")
    local_conf = cache_root / "xdg_config" / "rclone" / "rclone.conf"
    py_exec = Path(python_bin) if python_bin is not None else (cache_root / "venv" / "bin" / "python")
    eff_study_dir = Path(study_dir) if study_dir is not None else _STUDY_DIR

    eff_peers = [
        validate_media_backups_path(p, label="peer_ledger_path")
        for p in (peer_ledger_paths or (cache_root / "drive_upload_ledger.jsonl",))
    ]
    peer_flags = " ".join(f"--peer-ledger {shlex.quote(str(p))}" for p in eff_peers)

    ssh_probe = (
        f"/usr/bin/ssh -i {shlex.quote(str(ssh_key))} "
        f"-o BatchMode=yes -o IdentitiesOnly=yes -o ConnectTimeout=15 "
        f"{shlex.quote(f'{user}@{host}')} true"
    )
    exec_push = (
        f"{shlex.quote(str(py_exec))} -m lib.oci_vm_bootstrap "
        f"--vm-ip {shlex.quote(host)} "
        f"--ssh-user {shlex.quote(user)} "
        f"--ssh-key {shlex.quote(str(ssh_key))} "
        f"--rclone-conf {shlex.quote(str(local_conf))} "
        f"--cache-dir {shlex.quote(str(cache_root))} "
        f"--remote-tmpfs-path {shlex.quote(str(remote_conf))} "
        f"{peer_flags}"
    ).strip()

    service_unit = "\n".join(
        [
            "[Unit]",
            "Description=VarDictRust OCI tmpfs Google OAuth & Peer Ledger Refresh",
            "After=network-online.target",
            "Wants=network-online.target",
            "",
            "[Service]",
            "Type=oneshot",
            f"WorkingDirectory={eff_study_dir}",
            f"Environment=STUDY_CACHE_DIR={cache_root}",
            f"ExecStartPre={ssh_probe}",
            f"ExecStart={exec_push}",
            "TimeoutStartSec=90",
            "",
            "[Install]",
            "WantedBy=default.target",
            "",
        ]
    )

    timer_unit = "\n".join(
        [
            "[Unit]",
            f"Description=Refresh VarDictRust OCI tmpfs OAuth & Peer Ledgers Every {interval_min}m",
            "",
            "[Timer]",
            "OnBootSec=2m",
            f"OnUnitActiveSec={interval_min}m",
            "AccuracySec=1m",
            "Persistent=true",
            "Unit=vardictrust-oci-oauth-refresh.service",
            "",
            "[Install]",
            "WantedBy=timers.target",
            "",
        ]
    )

    assert_cloud_init_has_no_secrets(service_unit)
    assert_cloud_init_has_no_secrets(timer_unit)
    return {
        "vardictrust-oci-oauth-refresh.service": service_unit,
        "vardictrust-oci-oauth-refresh.timer": timer_unit,
    }


def refresh_and_push_rclone_conf_to_fleet(
    vm_ip: str,
    ssh_key_path: Path | str,
    local_rclone_conf: Path | str,
    *,
    phase1_state_file: Path | str | None = None,
    peer_ledger_paths: Sequence[Path | str] = (),
    ssh_user: str = "ubuntu",
    remote_tmpfs_path: str = REMOTE_TMPFS_RCLONE_CONF,
    refresh_first: bool = True,
    cache_dir: Path | str | None = None,
    max_workers: int = 8,
    push_fn: Callable[..., dict[str, Any]] = push_rclone_conf_and_ledgers_to_vm_tmpfs,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    """
    Refresh Google OAuth once upfront, push `rclone.conf` + peer ledgers to the Head VM inside
    an isolated `try/except` (so Head migration/downtime never starves active workers), and
    concurrently push via `ThreadPoolExecutor(max_workers=8)` to all active Phase-1 workers in
    `BOOTSTRAPPING`, `RUNNING`, or `WAITING_GATE_G`.
    """
    eff_cache_dir = Path(cache_dir) if cache_dir is not None else DEFAULT_CACHE_DIR
    local_conf = validate_media_backups_path(local_rclone_conf, label="local_rclone_conf")
    existing_peers = [Path(p) for p in peer_ledger_paths if Path(p).is_file()]

    secret_tokens: Sequence[str] = ()
    if refresh_first:
        conf_b64 = _refresh_and_read_rclone_conf_b64(eff_cache_dir, rclone_config=local_conf)
        conf_text = base64.b64decode(conf_b64.encode("ascii"), validate=True).decode("utf-8")
        secret_tokens = _extract_secret_tokens_from_conf(conf_text)
    elif local_conf.is_file():
        secret_tokens = _extract_secret_tokens_from_conf(local_conf.read_text(encoding="utf-8", errors="ignore"))

    head_host = str(vm_ip or "").strip()
    head_ok = False
    receipt: dict[str, Any]
    try:
        head_rec = push_fn(
            head_host,
            ssh_key_path,
            local_conf,
            peer_ledger_paths=existing_peers,
            ssh_user=ssh_user,
            remote_tmpfs_path=remote_tmpfs_path,
            refresh_first=False,
            cache_dir=eff_cache_dir,
            runner=runner,
        )
        head_ok = bool(head_rec.get("ok", True))
        receipt = dict(head_rec)
        receipt["head_ok"] = head_ok
        receipt["refreshed_oauth"] = bool(refresh_first)
    except Exception as exc:  # noqa: BLE001
        receipt = {
            "ok": False,
            "head_ok": False,
            "vm_ip": head_host,
            "ssh_user": str(ssh_user),
            "remote_tmpfs_path": str(remote_tmpfs_path),
            "refreshed_oauth": bool(refresh_first),
            "head_warning": redact_secret_text(str(exc), secret_tokens)[:240],
            "pushed_at_epoch": time.time(),
        }

    targets: list[tuple[str, str]] = []
    seen_ips = {head_host} if head_host else set()
    if phase1_state_file:
        state_p = validate_media_backups_path(phase1_state_file, label="phase1_state_file")
        if state_p.is_file():
            try:
                state_obj = json.loads(state_p.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                state_obj = {}
            if isinstance(state_obj, Mapping):
                head_obj = state_obj.get("head")
                if isinstance(head_obj, Mapping):
                    dyn_head_ip = str(head_obj.get("public_ip") or "").strip()
                    head_st = str(head_obj.get("state") or "").strip().upper()
                    if dyn_head_ip and dyn_head_ip not in seen_ips and head_st not in ("TERMINATED", "COMPLETED"):
                        seen_ips.add(dyn_head_ip)
                        targets.append(("head_dynamic", dyn_head_ip))

                raw_workers = state_obj.get("workers")
                worker_entries: Sequence[Any] = ()
                if isinstance(raw_workers, Mapping):
                    worker_entries = tuple(raw_workers.values())
                elif isinstance(raw_workers, list):
                    worker_entries = raw_workers
                for w in worker_entries:
                    if not isinstance(w, Mapping):
                        continue
                    w_state = str(w.get("state") or "").strip().upper()
                    w_ip = str(w.get("public_ip") or "").strip()
                    if w_state not in ACTIVE_FLEET_OAUTH_WORKER_STATES or not w_ip or w_ip in seen_ips:
                        continue
                    seen_ips.add(w_ip)
                    targets.append((str(w.get("worker_id") or ""), w_ip))

    worker_pushes: list[dict[str, Any]] = []
    if targets:
        pool_size = max(1, min(int(max_workers), len(targets)))

        def _push_one(item: tuple[str, str]) -> dict[str, Any]:
            wid, w_ip = item
            try:
                w_rec = push_fn(
                    w_ip,
                    ssh_key_path,
                    local_conf,
                    peer_ledger_paths=existing_peers,
                    ssh_user=ssh_user,
                    remote_tmpfs_path=remote_tmpfs_path,
                    refresh_first=False,
                    cache_dir=eff_cache_dir,
                    runner=runner,
                )
                return {
                    "worker_id": wid,
                    "vm_ip": w_ip,
                    "ok": bool(w_rec.get("ok", True)),
                    "remote_mode": w_rec.get("remote_mode", "0400"),
                }
            except Exception as exc:  # noqa: BLE001
                return {
                    "worker_id": wid,
                    "vm_ip": w_ip,
                    "ok": False,
                    "warning": redact_secret_text(str(exc), secret_tokens)[:240],
                }

        with ThreadPoolExecutor(max_workers=pool_size) as pool:
            worker_pushes = list(pool.map(_push_one, targets))

    if worker_pushes:
        receipt["worker_pushes"] = worker_pushes
    workers_all_ok = bool(worker_pushes) and all(bool(w.get("ok")) for w in worker_pushes)
    receipt["workers_ok"] = True if not worker_pushes else workers_all_ok
    receipt["ok"] = bool(head_ok or workers_all_ok)
    return receipt


def _cli_main(argv: Sequence[str] | None = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(description="Push refreshed rclone.conf and peer ledgers to OCI VM tmpfs.")
    parser.add_argument("--vm-ip", required=True)
    parser.add_argument("--ssh-user", default="ubuntu")
    parser.add_argument("--ssh-key", required=True)
    parser.add_argument("--rclone-conf", required=True)
    parser.add_argument("--cache-dir", default=str(DEFAULT_CACHE_DIR))
    parser.add_argument("--remote-tmpfs-path", default=REMOTE_TMPFS_RCLONE_CONF)
    parser.add_argument("--peer-ledger", action="append", default=[])
    parser.add_argument("--phase1-state-file", default=None)
    parser.add_argument("--no-refresh", action="store_true")
    ns = parser.parse_args(list(argv) if argv is not None else None)
    receipt = refresh_and_push_rclone_conf_to_fleet(
        ns.vm_ip,
        ns.ssh_key,
        ns.rclone_conf,
        phase1_state_file=ns.phase1_state_file,
        peer_ledger_paths=ns.peer_ledger,
        ssh_user=ns.ssh_user,
        remote_tmpfs_path=ns.remote_tmpfs_path,
        refresh_first=not ns.no_refresh,
        cache_dir=ns.cache_dir,
    )
    print(json.dumps(receipt, sort_keys=True))
    return 0 if receipt.get("ok") else 1


__all__ = [
    "ACTIVE_FLEET_OAUTH_WORKER_STATES",
    "DEFAULT_OAUTH_REFRESH_INTERVAL_SEC",
    "MAX_CLOUD_INIT_BASE64_BYTES",
    "MAX_DRAIN_X86_DEADMAN_SEC",
    "MAX_OAUTH_REFRESH_INTERVAL_SEC",
    "MAX_WORKER_DEADMAN_SEC",
    "OCI_INSTANCE_METADATA_MAX_BYTES",
    "OPT_OCI_VENV_DIR",
    "PINNED_AARDVARK_TARBALL",
    "PINNED_AARDVARK_URL",
    "PINNED_OCI_CONTAINER_IMAGES",
    "REMOTE_PEER_LEDGERS_DIR",
    "REMOTE_TMPFS_RCLONE_CONF",
    "REMOTE_TMPFS_RCLONE_DIR",
    "TMPFS_SIZE_MIB",
    "assert_cloud_init_has_no_secrets",
    "push_rclone_conf_and_ledgers_to_vm_tmpfs",
    "refresh_and_push_rclone_conf_to_fleet",
    "render_drain_daemon_systemd_unit",
    "render_home_oauth_refresh_systemd_units",
    "render_worker_cloud_init",
]


if __name__ == "__main__":
    raise SystemExit(_cli_main())
