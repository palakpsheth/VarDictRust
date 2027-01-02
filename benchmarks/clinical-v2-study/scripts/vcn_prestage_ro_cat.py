#!/usr/bin/env python3
"""
Read-only intra-VCN forced-command file streamer for `prestage/` artifacts.

Installed as OpenSSH `authorized_keys` forced command with `from="10.42.0.0/16"`
so peer compute workers can stream completed `.cram`/`.crai`/`.bam`/`.bai`/truth
files over the private VCN without master SSH keys or public Google Drive egress.
"""

from __future__ import annotations

import os
from pathlib import Path, PurePosixPath
import re
import sys

DEFAULT_PRESTAGE_ROOT = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache/prestage")
DEFAULT_OCI_VOLUMES_ROOT = Path("/mnt/media_backups/oci_volumes")
CHUNK_BYTES = 262_144

_SAFE_REL_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_./-]{0,511}$")


def _is_partial_name(rel_posix: PurePosixPath) -> bool:
    for part in rel_posix.parts:
        low = part.lower()
        if not low:
            return True
        if any(
            low.endswith(suf)
            for suf in (".part", ".tmp", ".aria2", ".lock", ".wal", ".duckdb.wal")
        ):
            return True
        tokens = low.lstrip(".").split(".")
        if len(tokens) >= 2 and any(
            tok == "aria2"
            or tok == "lock"
            or tok == "wal"
            or tok.startswith("part")
            or tok.startswith("tmp")
            for tok in tokens[1:]
        ):
            return True
    return False


def validate_prestage_rel_path(raw_rel: str) -> str:
    rel = str(raw_rel or "").strip()
    if rel.startswith("prestage/"):
        rel = rel[len("prestage/") :]
    if not rel or rel.startswith("/") or "\\" in rel:
        raise ValueError(f"Invalid prestage relative path: {raw_rel!r}")
    if not _SAFE_REL_RE.fullmatch(rel):
        raise ValueError(f"Unsafe characters in prestage path: {raw_rel!r}")
    posix_rel = PurePosixPath(rel)
    if posix_rel.is_absolute() or not posix_rel.parts or ".." in posix_rel.parts:
        raise ValueError(f"Path traversal rejected: {raw_rel!r}")
    if _is_partial_name(posix_rel):
        raise ValueError(f"Partial/temp artifact refused: {raw_rel!r}")
    return posix_rel.as_posix()


def resolve_candidate_roots() -> list[Path]:
    env_override = os.environ.get("STUDY_VCN_PRESTAGE_ROOTS", "").strip()
    if env_override:
        return [Path(tok) for tok in env_override.split(os.pathsep) if tok.strip()]

    roots: list[Path] = [DEFAULT_PRESTAGE_ROOT]
    if DEFAULT_OCI_VOLUMES_ROOT.is_dir():
        roots.extend(sorted(DEFAULT_OCI_VOLUMES_ROOT.glob("*/prestage")))
    return roots


def find_prestage_file(rel: str, roots: list[Path] | None = None) -> tuple[Path, int] | None:
    cand_roots = roots if roots is not None else resolve_candidate_roots()
    for root in cand_roots:
        if not root.is_dir():
            continue
        try:
            root_resolved = root.resolve()
        except OSError:
            continue
        cand = root / rel
        if cand.is_symlink() or not cand.is_file():
            continue
        try:
            cand_resolved = cand.resolve()
            if not cand_resolved.is_relative_to(root_resolved):
                continue
            expected_size = int(cand.stat().st_size)
        except OSError:
            continue
        if expected_size <= 0:
            continue
        return cand, expected_size
    return None


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    raw_cmd = os.environ.get("SSH_ORIGINAL_COMMAND", "").strip()
    if not raw_cmd and args:
        raw_cmd = str(args[0] or "").strip()

    try:
        rel = validate_prestage_rel_path(raw_cmd)
    except ValueError as exc:
        sys.stderr.write(f"vcn_prestage_ro_cat: {exc}\n")
        return 1

    hit = find_prestage_file(rel)
    if hit is None:
        sys.stderr.write(f"vcn_prestage_ro_cat: not found: {rel}\n")
        return 2

    file_path, expected_size = hit
    sent_bytes = 0
    out_buf = sys.stdout.buffer
    with open(file_path, "rb") as fh:
        while True:
            chunk = fh.read(CHUNK_BYTES)
            if not chunk:
                break
            out_buf.write(chunk)
            sent_bytes += len(chunk)
    out_buf.flush()

    if sent_bytes != expected_size:
        sys.stderr.write(
            f"vcn_prestage_ro_cat: size mismatch for {rel}: sent={sent_bytes} expected={expected_size}\n"
        )
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
