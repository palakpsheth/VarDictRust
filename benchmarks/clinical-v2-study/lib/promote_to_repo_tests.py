"""
Fail-closed golden/fixture repository promotion helper for VarDictRust clinical-v2-study:
- `promote_golden_case(...)`:
  1. Validates source fixture files (and optional `HarvestManifest` SHA-256 digests).
  2. Copies fixtures into `<repo_root>/<dest_subdir>/<case_id>/`.
  3. Appends a structured SHA-256 provenance record to `<repo_root>/golden/PROVENANCE`
     (strictly append-only, preserving all existing entries verbatim).
  4. Executes live `harness/confusion_ratchet.py --check-portable` AND
     `harness/confusion_ratchet.py --verify-git-monotonic <base_ref>` (default `origin/main`).
  5. Rolls back all staged edits fail-closed if either ratchet gate fails.
"""

from __future__ import annotations

from dataclasses import dataclass
import datetime
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from typing import Any, Mapping, Sequence

from lib.engine_introspector import READONLY_FALLBACK_BIN
from lib.golden_fixture_harvester import HarvestManifest

_CASE_ID_RE = re.compile(r"^[A-Za-z0-9._-]+$")


@dataclass(frozen=True)
class PromotionReceipt:
    """Audit receipt returned by `promote_golden_case`."""

    case_id: str
    repo_root: Path
    dest_dir: Path
    promoted_files: dict[str, str]
    provenance_path: Path
    provenance_entry: str
    check_portable_passed: bool
    check_portable_stdout: str
    check_portable_stderr: str
    verify_git_monotonic_passed: bool
    verify_git_monotonic_stdout: str
    verify_git_monotonic_stderr: str
    base_ref: str
    passed: bool


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _resolve_vdr_bin(explicit: Path | str | None) -> Path:
    if explicit is not None:
        p = Path(explicit)
    elif os.environ.get("VARDICTRUST_BIN"):
        p = Path(os.environ["VARDICTRUST_BIN"])
    elif os.environ.get("VARDICT_BIN"):
        p = Path(os.environ["VARDICT_BIN"])
    else:
        p = READONLY_FALLBACK_BIN
    if not (p.is_file() and os.access(p, os.X_OK)):
        raise FileNotFoundError(f"Executable vardictrust binary not found: {p}")
    return p


def _format_provenance_block(
    *,
    case_id: str,
    date_utc: str,
    source_dataset: str,
    region: str,
    rationale: str,
    command_line: str,
    promoted_files: Mapping[str, str],
    ratchet_cell_id: str | None = None,
) -> str:
    lines = [
        f"{case_id} ({date_utc})",
        f"  Source: {source_dataset}",
        f"  Region: {region}",
        f"  Rationale: {rationale}",
        f"  Command: {command_line}",
        "  SHA-256:",
    ]
    for rel_path, digest in sorted(promoted_files.items()):
        lines.append(f"    {rel_path}  {digest}")
    if ratchet_cell_id:
        digest_list = " ".join(digest for _, digest in sorted(promoted_files.items()))
        lines.append(f"  Ratchet: {ratchet_cell_id} {digest_list}")
    return "\n".join(lines) + "\n"


def _atomic_write_text(path: Path, text: str) -> None:
    tmp_p = path.parent / f".{path.name}.tmp.{os.getpid()}"
    tmp_p.write_text(text, encoding="utf-8")
    os.replace(tmp_p, path)


def promote_golden_case(
    *,
    case_id: str,
    repo_root: Path | str,
    fixture_files: Sequence[Path | str],
    source_dataset: str,
    region: str,
    rationale: str,
    command_line: str,
    dest_subdir: str = "fixtures/clinical_v2",
    base_ref: str = "origin/main",
    ratchet_cell_id: str | None = None,
    harvest_manifest: HarvestManifest | Mapping[str, Any] | None = None,
    vardictrust_bin: Path | str | None = None,
    overwrite: bool = False,
    rollback_on_failure: bool = True,
) -> PromotionReceipt:
    """
    Promote a verified harvested golden/fixture case into `repo_root`:
      1. Copies fixture artifacts into `<repo_root>/<dest_subdir>/<case_id>/`.
      2. Appends a SHA-256 provenance block to `<repo_root>/golden/PROVENANCE`.
      3. Runs `harness/confusion_ratchet.py --check-portable` AND
         `harness/confusion_ratchet.py --verify-git-monotonic <base_ref>`.
      4. Rolls back cleanly and raises `RuntimeError` if either ratchet gate fails.
    """
    if not _CASE_ID_RE.fullmatch(case_id):
        raise ValueError(f"Invalid case_id {case_id!r}")
    if not fixture_files:
        raise ValueError("fixture_files must be non-empty")

    root = Path(repo_root).resolve()
    prov_path = root / "golden" / "PROVENANCE"
    ratchet_script = root / "harness" / "confusion_ratchet.py"
    if not prov_path.is_file():
        raise FileNotFoundError(f"Missing golden/PROVENANCE in repo_root: {prov_path}")
    if not ratchet_script.is_file():
        raise FileNotFoundError(f"Missing harness/confusion_ratchet.py in repo_root: {ratchet_script}")

    bin_p = _resolve_vdr_bin(vardictrust_bin)

    # Validate optional harvest manifest (must have passed all G1-G4 gates + matching digests)
    manifest_shas: dict[str, str] = {}
    if harvest_manifest is not None:
        m_dict = harvest_manifest.to_dict() if isinstance(harvest_manifest, HarvestManifest) else dict(harvest_manifest)
        if not m_dict.get("all_gates_passed"):
            raise RuntimeError(f"Refusing promotion of {case_id}: harvest manifest did not pass all G1-G4 gates")
        for art in m_dict.get("artifacts") or []:
            if art.get("path") and art.get("sha256"):
                manifest_shas[str(Path(art["path"]).resolve())] = str(art["sha256"])

    src_paths: list[Path] = []
    for raw_f in fixture_files:
        p = Path(raw_f).resolve()
        if not p.is_file():
            raise FileNotFoundError(f"Fixture file not found: {p}")
        actual_sha = _sha256_file(p)
        if str(p) in manifest_shas and manifest_shas[str(p)] != actual_sha:
            raise RuntimeError(
                f"SHA-256 mismatch for {p}: actual={actual_sha} != manifest={manifest_shas[str(p)]}"
            )
        src_paths.append(p)

    # Safe lexical destination strictly inside repo_root
    dest_dir = (root / dest_subdir / case_id).resolve()
    if root not in dest_dir.parents:
        raise ValueError(f"dest_subdir escapes repo_root: {dest_dir}")
    existed_before = dest_dir.exists()
    if existed_before and not overwrite:
        raise FileExistsError(f"Destination fixture directory already exists: {dest_dir}")

    orig_prov_text = prov_path.read_text(encoding="utf-8")
    promoted_files: dict[str, str] = {}

    def _rollback() -> None:
        _atomic_write_text(prov_path, orig_prov_text)
        if not existed_before and dest_dir.exists():
            shutil.rmtree(dest_dir, ignore_errors=True)

    try:
        dest_dir.mkdir(parents=True, exist_ok=True)
        for src in src_paths:
            dst = dest_dir / src.name
            shutil.copy2(src, dst)
            rel_key = dst.relative_to(root).as_posix()
            promoted_files[rel_key] = _sha256_file(dst)

        date_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d")
        entry_block = _format_provenance_block(
            case_id=case_id,
            date_utc=date_utc,
            source_dataset=source_dataset,
            region=region,
            rationale=rationale,
            command_line=command_line,
            promoted_files=promoted_files,
            ratchet_cell_id=ratchet_cell_id,
        )
        sep = "\n" if orig_prov_text.endswith("\n") else "\n\n"
        new_prov = orig_prov_text + sep + entry_block
        _atomic_write_text(prov_path, new_prov)

        # Execute live confusion_ratchet.py --check-portable & --verify-git-monotonic
        run_env = dict(os.environ)
        run_env["VARDICTRUST_BIN"] = str(bin_p)
        run_env["VARDICT_BIN"] = str(bin_p)

        portable_res = subprocess.run(
            [
                sys.executable,
                str(ratchet_script),
                "--repo-root",
                str(root),
                "--check-portable",
            ],
            env=run_env,
            capture_output=True,
            text=True,
            check=False,
        )
        mono_res = subprocess.run(
            [
                sys.executable,
                str(ratchet_script),
                "--repo-root",
                str(root),
                "--verify-git-monotonic",
                str(base_ref),
            ],
            env=run_env,
            capture_output=True,
            text=True,
            check=False,
        )

        portable_ok = portable_res.returncode == 0
        mono_ok = mono_res.returncode == 0
        passed = portable_ok and mono_ok

        if not passed:
            if rollback_on_failure:
                _rollback()
            failures: list[str] = []
            if not portable_ok:
                failures.append(
                    f"--check-portable failed (rc={portable_res.returncode}): "
                    f"{(portable_res.stderr or portable_res.stdout).strip()}"
                )
            if not mono_ok:
                failures.append(
                    f"--verify-git-monotonic {base_ref} failed (rc={mono_res.returncode}): "
                    f"{(mono_res.stderr or mono_res.stdout).strip()}"
                )
            raise RuntimeError(f"Promotion of {case_id} blocked: {'; '.join(failures)}")

        return PromotionReceipt(
            case_id=case_id,
            repo_root=root,
            dest_dir=dest_dir,
            promoted_files=promoted_files,
            provenance_path=prov_path,
            provenance_entry=entry_block,
            check_portable_passed=portable_ok,
            check_portable_stdout=portable_res.stdout,
            check_portable_stderr=portable_res.stderr,
            verify_git_monotonic_passed=mono_ok,
            verify_git_monotonic_stdout=mono_res.stdout,
            verify_git_monotonic_stderr=mono_res.stderr,
            base_ref=str(base_ref),
            passed=True,
        )
    except Exception:
        if rollback_on_failure:
            _rollback()
        raise


__all__ = [
    "PromotionReceipt",
    "promote_golden_case",
]
