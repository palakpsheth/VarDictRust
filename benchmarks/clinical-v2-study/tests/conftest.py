"""
Zero-spill pytest configuration for benchmarks/clinical-v2-study/tests/.

Redirects pytest `basetemp`/`tmp_path`, `TMPDIR`/`TMP`/`TEMP`, `tempfile.tempdir`,
and `MPLCONFIGDIR` under `/mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp/pytest_auto`
whenever `basetemp` (or temp env vars) is unset or outside `/mnt/media_backups/` and
the study cache directory exists on disk.
"""

from __future__ import annotations

import os
from pathlib import Path
import shutil
import sys
import tempfile
import uuid

import pytest

STUDY_DIR = Path(__file__).resolve().parent.parent
if str(STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(STUDY_DIR))

MEDIA_BACKUPS_PREFIX = "/mnt/media_backups/"
STUDY_CACHE_DIR = Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
PYTEST_AUTO_ROOT = STUDY_CACHE_DIR / "tmp" / "pytest_auto"

_AUTO_SESSION_BASETEMP: Path | None = None


def _is_under_media_backups(raw_path: Path | str | None) -> bool:
    if raw_path is None:
        return False
    text = str(raw_path).strip()
    if not text:
        return False
    try:
        resolved = str(Path(text).resolve())
    except OSError:
        return False
    return resolved.startswith(MEDIA_BACKUPS_PREFIX)


def _enforce_zero_spill_temp_env() -> None:
    """Confine Python tempfile and matplotlib caches under $CACHE/tmp when present."""
    if not STUDY_CACHE_DIR.is_dir():
        return
    PYTEST_AUTO_ROOT.mkdir(parents=True, exist_ok=True)
    tmp_str = str(PYTEST_AUTO_ROOT)
    for var in ("TMPDIR", "TMP", "TEMP"):
        if not _is_under_media_backups(os.environ.get(var)):
            os.environ[var] = tmp_str
    tempfile.tempdir = tmp_str

    mpl_dir = STUDY_CACHE_DIR / "tmp" / "mplconfig"
    if not _is_under_media_backups(os.environ.get("MPLCONFIGDIR")):
        mpl_dir.mkdir(parents=True, exist_ok=True)
        os.environ["MPLCONFIGDIR"] = str(mpl_dir)


_enforce_zero_spill_temp_env()


@pytest.hookimpl(tryfirst=True)
def pytest_configure(config: pytest.Config) -> None:
    """Redirect pytest basetemp / tmp_path strictly under $CACHE/tmp/pytest_auto."""
    global _AUTO_SESSION_BASETEMP

    if not STUDY_CACHE_DIR.is_dir():
        return

    _enforce_zero_spill_temp_env()

    current_basetemp = getattr(config.option, "basetemp", None)
    if _is_under_media_backups(current_basetemp):
        return

    PYTEST_AUTO_ROOT.mkdir(parents=True, exist_ok=True)
    session_dir = PYTEST_AUTO_ROOT / f"run_{os.getpid()}_{uuid.uuid4().hex[:8]}"
    config.option.basetemp = str(session_dir)
    _AUTO_SESSION_BASETEMP = session_dir

    # If pytest's built-in tmpdir plugin already attached _tmp_path_factory before this
    # conftest loaded, retarget it in place so tmp_path never touches /tmp.
    factory = getattr(config, "_tmp_path_factory", None)
    if factory is not None:
        existing_base = getattr(factory, "_basetemp", None)
        if existing_base is None or not _is_under_media_backups(existing_base):
            factory._given_basetemp = Path(os.path.abspath(str(session_dir)))
            factory._basetemp = None


def pytest_unconfigure(config: pytest.Config) -> None:
    """Clean up this session's auto-created basetemp directory after tests finish."""
    global _AUTO_SESSION_BASETEMP
    if _AUTO_SESSION_BASETEMP is not None:
        shutil.rmtree(_AUTO_SESSION_BASETEMP, ignore_errors=True)
        _AUTO_SESSION_BASETEMP = None
