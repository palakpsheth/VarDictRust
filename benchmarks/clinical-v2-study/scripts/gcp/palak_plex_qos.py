#!/usr/bin/env python3
"""
Native palak-plex QoS telemetry reader & minimum-cap arbitrator for background
VarDictRust CRAM pull (Stage 1) and Google Drive upload (Stage 2) services.

Directly mirrors ~/Documents/media_stack_lib/qos.py, media_stack_config.json,
and media_stream_qos_daemon.py:
- Reads RAM-backed /dev/shm/media_streaming_state.json (fallback /tmp/media_streaming_state.json),
  enforcing max_stale_seconds=90 from media_stack_config.json.
- Blanket Audiobookshelf exemption (0.0x weight: never throttles downloads or uploads).
- Multi-constraint minimum-cap arbitration:
    min(streaming_pause, livetv_pause, teamviewer_cap, load_shed_cap, nvme_cap)
- Active video/LiveTV streaming (remote, local LAN, or Live TV; Audiobookshelf exempt)
  pauses both download and upload (`0 KiB/s`, `pause_download=True`, `pause_upload=True`)
  and holds the pause for WAN_COOLDOWN_SEC=60s after playback stops.
- Stateful relaxation hysteresis: WAN_COOLDOWN_SEC=60s, TEAMVIEWER_COOLDOWN_SEC=30s
  (tightening is immediate; relaxing waits for continuous clear window).
- NVMe free-space floor: pauses when nvme_free_gb < 150 GB (CONFIG.disk.nvme_floor_gb)
  or DOMAIN_NVME storage bus is saturated.
"""

from __future__ import annotations

import json
import os
import shutil
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

CONFIG_PATH = Path(os.environ.get("MEDIA_STACK_CONFIG", str(Path.home() / "Documents" / "media_stack_config.json")))
PRIMARY_STATE_FILE = Path("/dev/shm/media_streaming_state.json")
FALLBACK_STATE_FILE = Path("/tmp/media_streaming_state.json")

WAN_COOLDOWN_SEC = 60.0
TEAMVIEWER_COOLDOWN_SEC = 30.0
DEFAULT_MAX_STALE_SEC = 90.0
DEFAULT_NVME_FLOOR_GB = 150.0
NVME_RESTORE_MARGIN_GB = 15.0  # hysteresis before resuming after low NVMe pause

# Download caps (KiB/s) — aligned with media_stream_qos_daemon.py SABnzbd tiers
DL_IDLE_KIB = 20480       # 20M (SABNZBD_MAX_SPEEDLIMIT)
DL_REMOTE_1_KIB = 15360   # 15M (SABNZBD_STREAM_TIER1_LIMIT)
DL_LOCAL_KIB = 10240      # 10M (SABNZBD_LOCAL_SPEEDLIMIT_MB)
DL_TEAMVIEWER_KIB = 10240 # 10M (SABNZBD_TEAMVIEWER_SPEEDLIMIT)
DL_REMOTE_2_KIB = 10240   # 10M (SABNZBD_STREAM_TIER2_LIMIT)
DL_REMOTE_3_KIB = 5120    # 5M  (SABNZBD_STREAM_TIER3_LIMIT / 4K >30 Mbps)
DL_LIVETV_KIB = 2048      # 2M  (SABNZBD_LIVETV_SPEEDLIMIT_MB)

# Upload caps (KiB/s) — user policy: unlimited (-1 -> rclone "off") when idle (no TeamViewer /
# no active streaming / no load shed); 10 MiB/s (10240 KiB/s) when TeamViewer or QoS is active.
UL_UNLIMITED_KIB = -1     # Unlimited ("off") when 100% idle
UL_IDLE_KIB = UL_UNLIMITED_KIB
UL_LOCAL_KIB = 10240      # 10M during local LAN video
UL_TEAMVIEWER_KIB = 10240 # 10M during TeamViewer remote screen-share
UL_REMOTE_1_KIB = 10240   # 10M during 1 remote video stream
UL_LIVETV_KIB = 10240     # 10M during active Live TV / IPTV
UL_REMOTE_2_KIB = 5120    # 5M during 2 remote video streams
UL_REMOTE_3_KIB = 2048    # 2M during 3+ remote video streams, 4K >30 Mbps, or load shed


@dataclass(frozen=True)
class QoSDecision:
    download_kib: int  # 0 = PAUSE
    upload_kib: int    # 0 = PAUSE
    pause_download: bool
    pause_upload: bool
    reason: str
    state_fresh: bool
    remote_videos: int
    local_videos: int
    livetv_active: bool
    teamviewer_active: bool
    nvme_saturated: bool
    nvme_free_gb: float
    load_shed: bool


def _load_qos_config() -> tuple[float, float]:
    max_stale = DEFAULT_MAX_STALE_SEC
    nvme_floor = DEFAULT_NVME_FLOOR_GB
    try:
        cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
        max_stale = float(cfg.get("qos", {}).get("max_stale_seconds", DEFAULT_MAX_STALE_SEC))
        nvme_floor = float(cfg.get("disk", {}).get("nvme_floor_gb", DEFAULT_NVME_FLOOR_GB))
    except Exception:
        pass
    return max_stale, nvme_floor


def read_streaming_state() -> tuple[dict[str, Any], bool]:
    max_stale, _ = _load_qos_config()
    now = time.time()
    for p in (PRIMARY_STATE_FILE, FALLBACK_STATE_FILE):
        if not p.is_file():
            continue
        try:
            data = json.loads(p.read_text(encoding="utf-8"))
            if not isinstance(data, dict):
                continue
            ts = float(data.get("updated_at") or data.get("timestamp") or 0.0)
            fresh = (ts > 0.0) and (ts <= now + 30.0) and ((now - ts) <= max_stale)
            return data, fresh
        except Exception:
            continue
    return {}, False


def _extract_stream_signals(state: Mapping[str, Any]) -> tuple[int, int, bool, bool]:
    """
    Return (remote_video_count, local_video_count, high_bitrate_4k, livetv_active).
    Blanket Audiobookshelf exemption (0.0x weight) strictly enforced.
    """
    streams = state.get("streams") or []
    remote_v = 0
    local_v = 0
    total_remote_kbps = 0
    livetv = False

    if isinstance(streams, list) and streams:
        for s in streams:
            if not isinstance(s, Mapping):
                continue
            svc = str(s.get("service") or "").strip().lower()
            if svc == "audiobookshelf":
                continue  # 0.0x weight blanket exemption
            st = str(s.get("state") or "").strip().lower()
            if st not in ("playing", "buffering"):
                continue
            is_live = bool(s.get("is_livetv")) or svc == "threadfin" or str(s.get("type") or "").lower() == "livetv"
            if is_live:
                livetv = True
            if s.get("is_video") is False and not is_live:
                continue
            if bool(s.get("is_local")):
                local_v += 1
            else:
                remote_v += 1
                try:
                    total_remote_kbps += int(s.get("bandwidth_kbps") or 0)
                except (TypeError, ValueError):
                    pass

    # Cross-check summary counters (covers cases where daemon reports counts directly)
    if bool(state.get("is_streaming")):
        remote_v = max(remote_v, int(state.get("remote_video_count") or 0))
        local_v = max(local_v, int(state.get("local_video_count") or 0))

    high_bitrate_4k = total_remote_kbps > 30000
    return remote_v, local_v, high_bitrate_4k, livetv


class PalakPlexQoSGovernor:
    """Stateful minimum-cap QoS arbitrator with anti-flapping relaxation hysteresis."""

    def __init__(self, archive_root: Path | None = None) -> None:
        archive_root = archive_root or Path(os.environ.get("LOCAL_ARCHIVE_DIR", str(Path.home() / "vardictrust-cram-archive")))
        self.archive_root = archive_root
        self._last_stream_busy_ts: float = 0.0
        self._last_stream_reason: str = ""
        self._last_tv_active_ts: float = 0.0
        self._space_paused: bool = False

    def evaluate(self, state_override: Mapping[str, Any] | None = None, *, fresh_override: bool | None = None, now: float | None = None) -> QoSDecision:
        ts_now = time.time() if now is None else now
        _, nvme_floor_gb = _load_qos_config()

        if state_override is not None:
            state = dict(state_override)
            fresh = True if fresh_override is None else fresh_override
        else:
            state, fresh = read_streaming_state()

        # Real-time local NVMe free check (never relies solely on stale state)
        try:
            probe_path = self.archive_root if self.archive_root.exists() else Path("/")
            nvme_free_gb = shutil.disk_usage(probe_path).free / (1024**3)
        except Exception:
            nvme_free_gb = float(state.get("nvme_free_gb") or 999.0)

        if state_override is not None and "nvme_free_gb" in state_override:
            nvme_free_gb = float(state_override["nvme_free_gb"])

        if not fresh:
            # Fail-safe conservative caps when daemon heartbeat is stale/absent
            space_pause = nvme_free_gb < nvme_floor_gb
            return QoSDecision(
                download_kib=0 if space_pause else DL_TEAMVIEWER_KIB,
                upload_kib=0 if space_pause else UL_TEAMVIEWER_KIB,
                pause_download=space_pause,
                pause_upload=space_pause,
                reason="nvme_space_floor" if space_pause else "qos_heartbeat_stale_safe_cap",
                state_fresh=False,
                remote_videos=0,
                local_videos=0,
                livetv_active=False,
                teamviewer_active=False,
                nvme_saturated=False,
                nvme_free_gb=round(nvme_free_gb, 1),
                load_shed=False,
            )

        remote_v, local_v, high_4k, livetv = _extract_stream_signals(state)
        teamviewer = bool(state.get("teamviewer_active"))
        load_shed = bool(state.get("load_shed_applied"))
        nvme_metrics = (state.get("storage_bus_metrics") or {}).get("DOMAIN_NVME") or {}
        nvme_sat = bool(nvme_metrics.get("saturated"))

        # NVMe free-space floor with hysteresis
        if self._space_paused:
            self._space_paused = nvme_free_gb < (nvme_floor_gb + NVME_RESTORE_MARGIN_GB)
        else:
            self._space_paused = nvme_free_gb < nvme_floor_gb

        dl_caps: list[tuple[int, str]] = [(DL_IDLE_KIB, "idle")]
        ul_caps: list[tuple[int, str]] = []  # empty => UL_UNLIMITED_KIB (-1, "idle")
        pause_dl = False
        pause_ul = False
        reasons: list[str] = []

        # 1. Active video/LiveTV streaming pauses both download and upload (+ 60s cooldown).
        # Audiobookshelf is already excluded by _extract_stream_signals().
        stream_reasons: list[str] = []
        if remote_v >= 3 or high_4k:
            stream_reasons.append(f"remote_video_{remote_v}_4k" if high_4k else f"remote_video_{remote_v}")
        elif remote_v == 2:
            stream_reasons.append("remote_video_2")
        elif remote_v == 1:
            stream_reasons.append("remote_video_1")

        if local_v > 0:
            stream_reasons.append(f"local_video_{local_v}")

        if livetv:
            stream_reasons.append("livetv")

        if stream_reasons:
            self._last_stream_busy_ts = ts_now
            self._last_stream_reason = "+".join(stream_reasons)
            pause_dl = True
            pause_ul = True
            dl_caps.append((0, self._last_stream_reason))
            ul_caps.append((0, self._last_stream_reason))
            reasons.extend(stream_reasons)
        elif self._last_stream_busy_ts > 0.0 and (ts_now - self._last_stream_busy_ts) < WAN_COOLDOWN_SEC:
            pause_dl = True
            pause_ul = True
            dl_caps.append((0, "stream_cooldown"))
            ul_caps.append((0, "stream_cooldown"))
            reasons.append("stream_cooldown")

        # 2. TeamViewer remote session + 30s cooldown
        if teamviewer:
            self._last_tv_active_ts = ts_now
            dl_caps.append((DL_TEAMVIEWER_KIB, "teamviewer"))
            ul_caps.append((UL_TEAMVIEWER_KIB, "teamviewer"))
        elif self._last_tv_active_ts > 0.0 and (ts_now - self._last_tv_active_ts) < TEAMVIEWER_COOLDOWN_SEC:
            dl_caps.append((DL_TEAMVIEWER_KIB, "teamviewer_cooldown"))
            ul_caps.append((UL_TEAMVIEWER_KIB, "teamviewer_cooldown"))

        # 3. Load shed / DOMAIN_NVME saturation / NVMe space floor
        if self._space_paused:
            pause_dl = True
            dl_caps.append((0, f"nvme_space_floor:{nvme_free_gb:.1f}GB<{nvme_floor_gb:.0f}GB"))
            reasons.append(f"nvme_space_floor({nvme_free_gb:.1f}GB)")

        if nvme_sat:
            pause_dl = True
            pause_ul = True
            dl_caps.append((0, "domain_nvme_saturated"))
            ul_caps.append((0, "domain_nvme_saturated"))
            reasons.append("domain_nvme_saturated")

        if load_shed:
            # Match media_stream_qos_daemon decoupling: cap upload & heavy disk writes during load shed
            dl_caps.append((DL_REMOTE_3_KIB, "load_shed"))
            ul_caps.append((UL_REMOTE_3_KIB, "load_shed"))
            reasons.append("load_shed")

        best_dl, dl_reason = min(dl_caps, key=lambda x: x[0])
        if ul_caps:
            best_ul, ul_reason = min(ul_caps, key=lambda x: x[0])
        else:
            best_ul, ul_reason = UL_UNLIMITED_KIB, "idle"

        if not reasons:
            combined = dl_reason if dl_reason == ul_reason else f"dl={dl_reason},ul={ul_reason}"
        else:
            combined = "+".join(reasons)

        return QoSDecision(
            download_kib=0 if pause_dl else best_dl,
            upload_kib=0 if pause_ul else best_ul,
            pause_download=pause_dl,
            pause_upload=pause_ul,
            reason=combined,
            state_fresh=True,
            remote_videos=remote_v,
            local_videos=local_v,
            livetv_active=livetv,
            teamviewer_active=teamviewer,
            nvme_saturated=nvme_sat,
            nvme_free_gb=round(nvme_free_gb, 1),
            load_shed=load_shed,
        )
