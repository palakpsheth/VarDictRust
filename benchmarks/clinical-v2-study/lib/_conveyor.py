"""
Reuse bridge loading benchmarks/clinical-v2-study/scripts/plane0_conveyor.py
once via importlib.util.spec_from_file_location and exposing harness module
loading helpers.
"""

from __future__ import annotations

import importlib.util
import pathlib
import sys
from types import ModuleType

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
CONVEYOR_SCRIPT_PATH = STUDY_DIR / "scripts" / "plane0_conveyor.py"

_CONVEYOR_MOD_NAME = "_vardictrust_plane0_conveyor"
_CACHED_CONVEYOR_MODULE: ModuleType | None = None
_HARNESS_MODULE_CACHE: dict[pathlib.Path, ModuleType] = {}


def get_conveyor_module() -> ModuleType:
    """Load and cache scripts/plane0_conveyor.py once."""
    global _CACHED_CONVEYOR_MODULE
    if _CACHED_CONVEYOR_MODULE is not None:
        return _CACHED_CONVEYOR_MODULE
    existing = sys.modules.get(_CONVEYOR_MOD_NAME)
    if existing is not None:
        _CACHED_CONVEYOR_MODULE = existing
        return existing
    if not CONVEYOR_SCRIPT_PATH.is_file():
        raise FileNotFoundError(f"Missing conveyor script: {CONVEYOR_SCRIPT_PATH}")
    spec = importlib.util.spec_from_file_location(_CONVEYOR_MOD_NAME, CONVEYOR_SCRIPT_PATH)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not create module spec for {CONVEYOR_SCRIPT_PATH}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[_CONVEYOR_MOD_NAME] = mod
    try:
        spec.loader.exec_module(mod)
    except Exception:
        sys.modules.pop(_CONVEYOR_MOD_NAME, None)
        raise
    _CACHED_CONVEYOR_MODULE = mod
    return mod


def load_harness_module(name: str, repo_root: pathlib.Path | None = None) -> ModuleType:
    """Load and cache a pure-stdlib module from harness/<name>.py cleanly."""
    raw_name = name.strip()
    if raw_name.endswith(".py"):
        raw_name = raw_name[:-3]
    if not raw_name or "/" in raw_name or "\\" in raw_name or ".." in raw_name:
        raise ValueError(f"Invalid harness module name: {name!r}")

    root = (repo_root or REPO_ROOT).resolve()
    harness_dir = root / "harness"
    mod_path = (harness_dir / f"{raw_name}.py").resolve()
    if mod_path.parent != harness_dir or not mod_path.is_file():
        raise FileNotFoundError(f"Harness module not found: {mod_path}")

    cached = _HARNESS_MODULE_CACHE.get(mod_path)
    if cached is not None:
        return cached

    harness_dir_str = str(harness_dir)
    if harness_dir_str not in sys.path:
        sys.path.insert(0, harness_dir_str)

    full_mod_name = f"_vardictrust_harness_{raw_name}"
    existing = sys.modules.get(full_mod_name)
    if existing is not None:
        _HARNESS_MODULE_CACHE[mod_path] = existing
        return existing

    spec = importlib.util.spec_from_file_location(full_mod_name, mod_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not create module spec for {mod_path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[full_mod_name] = mod
    try:
        spec.loader.exec_module(mod)
    except Exception:
        sys.modules.pop(full_mod_name, None)
        raise
    _HARNESS_MODULE_CACHE[mod_path] = mod
    return mod


_conveyor = get_conveyor_module()

StudySandboxEnv = _conveyor.StudySandboxEnv
SingleInstanceLock = _conveyor.SingleInstanceLock
AlreadyRunningError = _conveyor.AlreadyRunningError
validate_media_backups_path = _conveyor.validate_media_backups_path
resolve_cache_paths = _conveyor.resolve_cache_paths
read_mem_available_bytes = _conveyor.read_mem_available_bytes
check_statvfs_headroom = _conveyor.check_statvfs_headroom
compute_projected_blackout_sleep = _conveyor.compute_projected_blackout_sleep
ProcessGroupSupervisor = _conveyor.ProcessGroupSupervisor
extract_sq_m5_map = _conveyor.extract_sq_m5_map
validate_cram_or_bam = _conveyor.validate_cram_or_bam
pod_sort_key = _conveyor.pod_sort_key
run_conveyor_worker = _conveyor.run_conveyor_worker
verify_manifest_and_cache = _conveyor.verify_manifest_and_cache
DEFAULT_MANIFEST = _conveyor.DEFAULT_MANIFEST
DEFAULT_CACHE_DIR = _conveyor.DEFAULT_CACHE_DIR
VALID_PODS = _conveyor.VALID_PODS

__all__ = [
    "CONVEYOR_SCRIPT_PATH",
    "DEFAULT_CACHE_DIR",
    "DEFAULT_MANIFEST",
    "REPO_ROOT",
    "STUDY_DIR",
    "VALID_PODS",
    "AlreadyRunningError",
    "ProcessGroupSupervisor",
    "SingleInstanceLock",
    "StudySandboxEnv",
    "check_statvfs_headroom",
    "compute_projected_blackout_sleep",
    "extract_sq_m5_map",
    "get_conveyor_module",
    "load_harness_module",
    "pod_sort_key",
    "read_mem_available_bytes",
    "resolve_cache_paths",
    "run_conveyor_worker",
    "validate_cram_or_bam",
    "validate_media_backups_path",
    "verify_manifest_and_cache",
]
