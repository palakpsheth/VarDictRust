#!/usr/bin/env python3
"""
Pure-stdlib read-only bridge to the unified media-stack & DOMAIN_BACKUP QoS engine
defined in benchmarks/clinical-v2-study/scripts/plane0_conveyor.py.

Never writes to /home/palak/Documents/** or /dev/shm/**.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import pathlib
import sys
from typing import Sequence

_STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
if str(_STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_DIR))

from lib._conveyor import (  # noqa: E402
    BACKUP_ENGINE_LOCK_NAME,
    DEFAULT_MEDIA_LOCK_DIR,
    DEFAULT_MEDIA_QOS_STATE_PATHS,
    DEFAULT_MINIMAL_MODE_PATHS,
    DEFAULT_PROC_LOCKS_PATH,
    GRACEFUL_RELOAD_FLAG_NAME,
    MEDIA_QOS_HYSTERESIS_SEC,
    MEDIA_QOS_MAX_STALE_SEC,
    MEDIA_QOS_RPC_POLL_SEC,
    NIGHTLY_MAINT_LOCK_NAME,
    MediaQoSSnapshot,
    QoSHysteresisController,
    QoSTier,
    StudyNetworkQoSBudget,
    probe_media_qos_snapshot,
    solve_study_network_qos,
    wait_for_media_qos_clear,
)

__all__ = [
    "BACKUP_ENGINE_LOCK_NAME",
    "DEFAULT_MEDIA_LOCK_DIR",
    "DEFAULT_MEDIA_QOS_STATE_PATHS",
    "DEFAULT_MINIMAL_MODE_PATHS",
    "DEFAULT_PROC_LOCKS_PATH",
    "GRACEFUL_RELOAD_FLAG_NAME",
    "MEDIA_QOS_HYSTERESIS_SEC",
    "MEDIA_QOS_MAX_STALE_SEC",
    "MEDIA_QOS_RPC_POLL_SEC",
    "NIGHTLY_MAINT_LOCK_NAME",
    "MediaQoSSnapshot",
    "QoSHysteresisController",
    "QoSTier",
    "StudyNetworkQoSBudget",
    "probe_media_qos_snapshot",
    "solve_study_network_qos",
    "wait_for_media_qos_clear",
]


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Read-only Media-Stack & DOMAIN_BACKUP QoS Telemetry Bridge"
    )
    parser.add_argument(
        "--status",
        action="store_true",
        help="Print current MediaQoSSnapshot and solved StudyNetworkQoSBudget as JSON",
    )
    parser.add_argument(
        "--ignore-blackout",
        action="store_true",
        help="Ignore 03:35-05:20 local maintenance blackout in snapshot",
    )
    args = parser.parse_args(list(argv) if argv is not None else None)
    snap = probe_media_qos_snapshot(ignore_blackout=bool(args.ignore_blackout))
    budget = solve_study_network_qos(snap)
    print(
        json.dumps(
            {
                "snapshot": dataclasses.asdict(snap),
                "budget": dataclasses.asdict(budget),
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
