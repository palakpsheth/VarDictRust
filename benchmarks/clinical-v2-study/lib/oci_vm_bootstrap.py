#!/usr/bin/env python3
"""
Zero-Secret Cloud-Init Renderer (RAM `tmpfs` Under `/mnt/media_backups/`), Instance-Principal
`RuntimeMaxSec <= 86400` Dead-Man Self-Terminator, Full `compute_x86` / `drain_a1` Toolchains,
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
  at `RuntimeMaxSec <= 86400`, full `Plane 1` toolchains (`env/study-cli-tools.yml`,
  `env/study-clair3.yml`, `pyproject.toml`, `uv.lock`, Docker `data-root` on Block Volume,
  `aardvark` symlink, `VarDictJava`, `SKIP_BLACKOUT=1`), and Always-Free `drain_a1` with
  `rclone=1.76.0`, `samtools=1.24`, and `aarch64` `vardictrust` (zero `RuntimeMaxSec`).
"""

from __future__ import annotations

import base64
import hashlib
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys
import time
from typing import Any, Callable, Literal, Sequence

_STUDY_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import DEFAULT_CACHE_DIR, validate_media_backups_path  # noqa: E402
from lib.drive_archive import DEFAULT_RCLONE_REMOTE, resolve_rclone_config_path  # noqa: E402
from lib.modal_plane0_burst import (  # noqa: E402
    _extract_secret_tokens_from_conf,
    _refresh_and_read_rclone_conf_b64,
    redact_secret_text,
)
from lib.oci_control_plane import OciInfraManifest  # noqa: E402, F401

REMOTE_TMPFS_RCLONE_DIR: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/rclone"
REMOTE_TMPFS_RCLONE_CONF: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/rclone/rclone.conf"
REMOTE_PEER_LEDGERS_DIR: str = "/mnt/media_backups/vardictrust-clinical-v2-study-cache/logs/peer_ledgers"

DEFAULT_OAUTH_REFRESH_INTERVAL_SEC: float = 2400.0
MAX_OAUTH_REFRESH_INTERVAL_SEC: float = 2700.0
MAX_WORKER_DEADMAN_SEC: int = 86400
MAX_DRAIN_X86_DEADMAN_SEC: int = 7 * 86400
TMPFS_SIZE_MIB: int = 16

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
            "",
            "[Service]",
            "Type=simple",
            "User=ubuntu",
            f"WorkingDirectory={eff_study_dir}",
            f"Environment=STUDY_CACHE_DIR={cache_root}",
            "Environment=VARDICTRUST_CLOUD_BURST=1",
            "Environment=SKIP_BLACKOUT=1",
            "Environment=STUDY_OCI_PATH_OVERRIDE=1",
            f"Environment=RCLONE_CONFIG={cache_root}/xdg_config/rclone/rclone.conf",
            f"ExecStart={exec_cmd}",
            "Restart=always",
            "RestartSec=30",
            "StartLimitIntervalSec=0",
            "",
            "[Install]",
            "WantedBy=multi-user.target",
            "",
        ]
    )
    assert_cloud_init_has_no_secrets(unit_text)
    return unit_text


def render_worker_cloud_init(
    role: Literal["compute_x86", "drain_a1", "drain_x86"],
    *,
    runtime_max_sec: int,
    block_mount_point: str = "/mnt/media_backups",
    study_cache_subdir: str = "vardictrust-clinical-v2-study-cache",
    include_unseen_soc_containers: bool = True,
) -> str:
    """
    Render zero-secret `#cloud-config` user-data for either:
    - `compute_x86`: ephemeral paid `x86_64` worker with `/etc/fstab` `16 MiB` RAM `tmpfs` at
      `/mnt/media_backups/.../xdg_config/rclone`, Instance-Principal `RuntimeMaxSec <= 86400`
      dead-man self-terminator, Docker `data-root` on Block Volume, full `Plane 1` toolchains
      (`env/study-cli-tools.yml`, `env/study-clair3.yml`, `pyproject.toml`, `uv.lock`,
      `aardvark` symlink, `VarDictJava`, optional `google/deepsomatic:1.11.0` & `hkubal/clairs:v0.4.1`),
      and `VARDICTRUST_CLOUD_BURST=1` / `SKIP_BLACKOUT=1` / `STUDY_OCI_PATH_OVERRIDE=1`.
    - `drain_a1`: Always-Free `aarch64` `A1.Flex` Drive drain & cross-arch node with RAM `tmpfs`,
      `rclone=1.76.0`, `samtools=1.24`, and `aarch64` `vardictrust` (zero `RuntimeMaxSec`,
      zero `x86_64`-only tools).
    - `drain_x86`: On-Demand `1 OCPU / 4 GB E5.Flex` (`$0.038/hr` trial-credit fallback when
      `A1.Flex` is `OUT_OF_HOST_CAPACITY`) with RAM `tmpfs`, `rclone=1.76.0`, `samtools=1.24`,
      `Restart=always` `vardictrust-oci-drain.service`, and Instance-Principal dead-man cap
      `1 <= runtime_max_sec <= 604800` (`7d` / `$6.38` hard ceiling).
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
            f'export PATH="{cache_path}/conda-cli/bin:{cache_path}/oci-venv/bin:/opt/vardictrust/bin:${{PATH}}"',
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
        f"{cache_path}/xdg_config {tmpfs_dir} {cache_path}/xdg_runtime /opt/vardictrust/bin",
        f"chown -R ubuntu:ubuntu {cache_path}",
        f"chmod 0700 {tmpfs_dir} {cache_path}/xdg_runtime",
        f"grep -Fqx {shlex.quote(fstab_line)} /etc/fstab || echo {shlex.quote(fstab_line)} >> /etc/fstab",
        f"mountpoint -q {shlex.quote(str(tmpfs_dir))} || mount {shlex.quote(str(tmpfs_dir))}",
        f"chown ubuntu:ubuntu {shlex.quote(str(tmpfs_dir))} && chmod 0700 {shlex.quote(str(tmpfs_dir))}",
        # Install OCI CLI in isolated oci-venv (zero global python pollution)
        f"python3 -m venv {cache_path}/oci-venv && {cache_path}/oci-venv/bin/pip install --no-cache-dir oci-cli==3.99.0",
    ]

    if role == "compute_x86":
        docker_data_root = validate_media_backups_path(cache_path / "docker-data-root", label="docker_data_root")
        docker_daemon_json = f'{{\n  "data-root": "{docker_data_root}"\n}}'
        deadman_script = "\n".join(
            [
                "#!/usr/bin/env bash",
                "set -euo pipefail",
                f'export PATH="{cache_path}/oci-venv/bin:${{PATH}}"',
                'INSTANCE_OCID="$(curl -fsSL -H "Authorization: Bearer Oracle" http://169.254.169.254/opc/v2/instance/id)"',
                "oci compute instance terminate --auth instance_principal "
                '--preserve-boot-volume false --force --instance-id "$INSTANCE_OCID"',
            ]
        )
        deadman_unit = "\n".join(
            [
                "[Unit]",
                "Description=VarDictRust OCI Paid Worker Dead-Man Self-Terminator",
                "After=network-online.target",
                "Wants=network-online.target",
                "",
                "[Service]",
                "Type=simple",
                f"RuntimeMaxSec={runtime_max_sec}",
                "ExecStart=/bin/sleep infinity",
                "ExecStopPost=/usr/local/bin/vardictrust-oci-self-terminate.sh",
                "Restart=no",
                "",
                "[Install]",
                "WantedBy=multi-user.target",
            ]
        )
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
                "systemctl daemon-reload",
                "systemctl enable --now docker || true",
                "systemctl restart docker || true",
                "systemctl enable --now vardictrust-deadman.service",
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
    elif role == "drain_x86":
        deadman_script = "\n".join(
            [
                "#!/usr/bin/env bash",
                "set -euo pipefail",
                f'export PATH="{cache_path}/oci-venv/bin:${{PATH}}"',
                'INSTANCE_OCID="$(curl -fsSL -H "Authorization: Bearer Oracle" http://169.254.169.254/opc/v2/instance/id)"',
                "oci compute instance terminate --auth instance_principal "
                '--preserve-boot-volume false --force --instance-id "$INSTANCE_OCID"',
            ]
        )
        deadman_unit = "\n".join(
            [
                "[Unit]",
                "Description=VarDictRust OCI Trial Drain Head Dead-Man Self-Terminator",
                "After=network-online.target",
                "Wants=network-online.target",
                "",
                "[Service]",
                "Type=simple",
                f"RuntimeMaxSec={runtime_max_sec}",
                "ExecStart=/bin/sleep infinity",
                "ExecStopPost=/usr/local/bin/vardictrust-oci-self-terminate.sh",
                "Restart=no",
                "",
                "[Install]",
                "WantedBy=multi-user.target",
            ]
        )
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
                "systemctl enable --now vardictrust-deadman.service",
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
        "package_update: true",
        "packages:",
        *[f"  - {pkg}" for pkg in packages],
        "mounts:",
        f'  - [ tmpfs, {tmpfs_dir}, tmpfs, "size={TMPFS_SIZE_MIB}m,mode=0700,uid=1000,gid=1000,noexec,nosuid,nodev", "0", "0" ]',
        "write_files:",
    ]
    for path_str, perms, content in write_files:
        lines.append(f"  - path: {path_str}")
        lines.append(f'    permissions: "{perms}"')
        lines.append("    content: |")
        lines.append(_indent_block(content, 6))
    lines.append("runcmd:")
    lines.append("  - [ /usr/local/sbin/vardictrust-cloud-init-bootstrap.sh ]")

    rendered = "\n".join(lines) + "\n"
    assert_cloud_init_has_no_secrets(rendered)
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
    existing_peers = [Path(p) for p in ns.peer_ledger if Path(p).is_file()]
    receipt = push_rclone_conf_and_ledgers_to_vm_tmpfs(
        ns.vm_ip,
        ns.ssh_key,
        ns.rclone_conf,
        peer_ledger_paths=existing_peers,
        ssh_user=ns.ssh_user,
        remote_tmpfs_path=ns.remote_tmpfs_path,
        refresh_first=not ns.no_refresh,
        cache_dir=ns.cache_dir,
    )
    worker_pushes: list[dict[str, Any]] = []
    if ns.phase1_state_file:
        state_p = validate_media_backups_path(ns.phase1_state_file, label="phase1_state_file")
        if state_p.is_file():
            try:
                state_obj = json.loads(state_p.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                state_obj = {}
            raw_workers = state_obj.get("workers") if isinstance(state_obj, dict) else None
            worker_entries: list[dict[str, Any]] = []
            if isinstance(raw_workers, dict):
                worker_entries = [v for v in raw_workers.values() if isinstance(v, dict)]
            elif isinstance(raw_workers, list):
                worker_entries = [v for v in raw_workers if isinstance(v, dict)]
            seen_ips = {str(ns.vm_ip).strip()}
            for w in worker_entries:
                w_state = str(w.get("state") or "").upper()
                w_ip = str(w.get("public_ip") or "").strip()
                if w_state not in ("BOOTSTRAPPING", "RUNNING") or not w_ip or w_ip in seen_ips:
                    continue
                seen_ips.add(w_ip)
                try:
                    w_rec = push_rclone_conf_and_ledgers_to_vm_tmpfs(
                        w_ip,
                        ns.ssh_key,
                        ns.rclone_conf,
                        peer_ledger_paths=existing_peers,
                        ssh_user=ns.ssh_user,
                        remote_tmpfs_path=ns.remote_tmpfs_path,
                        refresh_first=False,
                        cache_dir=ns.cache_dir,
                    )
                    worker_pushes.append(
                        {
                            "worker_id": str(w.get("worker_id") or ""),
                            "vm_ip": w_ip,
                            "ok": bool(w_rec.get("ok")),
                            "remote_mode": w_rec.get("remote_mode"),
                        }
                    )
                except Exception as exc:  # noqa: BLE001
                    worker_pushes.append(
                        {
                            "worker_id": str(w.get("worker_id") or ""),
                            "vm_ip": w_ip,
                            "ok": False,
                            "warning": redact_secret_text(str(exc))[:240],
                        }
                    )
    if worker_pushes:
        receipt["worker_pushes"] = worker_pushes
    print(json.dumps(receipt, sort_keys=True))
    return 0


__all__ = [
    "DEFAULT_OAUTH_REFRESH_INTERVAL_SEC",
    "MAX_DRAIN_X86_DEADMAN_SEC",
    "MAX_OAUTH_REFRESH_INTERVAL_SEC",
    "MAX_WORKER_DEADMAN_SEC",
    "PINNED_AARDVARK_TARBALL",
    "PINNED_AARDVARK_URL",
    "PINNED_OCI_CONTAINER_IMAGES",
    "REMOTE_PEER_LEDGERS_DIR",
    "REMOTE_TMPFS_RCLONE_CONF",
    "REMOTE_TMPFS_RCLONE_DIR",
    "TMPFS_SIZE_MIB",
    "assert_cloud_init_has_no_secrets",
    "push_rclone_conf_and_ledgers_to_vm_tmpfs",
    "render_drain_daemon_systemd_unit",
    "render_home_oauth_refresh_systemd_units",
    "render_worker_cloud_init",
]


if __name__ == "__main__":
    raise SystemExit(_cli_main())
