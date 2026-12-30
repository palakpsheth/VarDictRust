# GCP Spot & Zero-Spend Orchestration Scripts

Env-parameterized scripts used for Phase-1 GCP Spot WGS markdup reruns, unseen SoC
comparators (`DeepSomatic` + `ClairS`), GCS-to-Google-Drive trickle relay, and
zero-out-of-pocket spend enforcement.

## Required Environment Variables

- `GCP_PROJECT` — compute project hosting Spot workers, GCS staging, Pub/Sub budget topic, and BQ billing export.
- `GCP_ACCOUNT` — authenticated `gcloud` account for `GCP_PROJECT`.
- `GCP_BILLING_ACCOUNT` — Cloud Billing account ID (for `gcp_zero_spend_guard.py`).
- `GCP_BQ_BILLING_TABLE` — fully qualified BigQuery billing export table (optional until export populates).
- `STUDY_CACHE_DIR` — local/VM study cache directory (default: `/mnt/media_backups/vardictrust-clinical-v2-study-cache`).
- `STUDY_REPO_DIR` — path to `VarDictRust-clinical-v2-study` checkout (default: `/mnt/media_backups/VarDictRust-clinical-v2-study`).
- `LOCAL_ARCHIVE_DIR` — local archive root for `push_local_archive_to_gcs.py`, `palak_plex_qos.py`, and `gcs_to_gdrive_relay.py` (default: `$HOME/vardictrust-cram-archive`).
- `MEDIA_STACK_CONFIG` — optional path to `media_stack_config.json` for `palak_plex_qos.py` (default: `$HOME/Documents/media_stack_config.json`).
- `RCLONE_CONF`, `GCS_SA_KEY`, `SSH_KEY`, `SSH_META`, `GCLOUD_BIN`, `CACHE_PY`, `BASELINE_BIN`, `GATE_G_BIN` — optional path overrides.
- `RELAY_GCP_ACCOUNT`, `RELAY_GCP_PROJECT`, `RELAY_GCP_ZONE` — Always Free `e2-micro` relay VM settings for `gcs_to_gdrive_relay.py`.
- `HARD_CAP_USD` — Cloud Function killswitch unlink threshold in `cloud_functions/gcp_billing_killswitch/main.py` (default: `270.0`).

## Zero-Out-of-Pocket Guard Ceilings (`gcp_zero_spend_guard.py`)

Against a `$300.00` credit budget (with 48h pre-expiry hard stop):
- `SPAWN_FREEZE_USD = 250.00` — blocks new Spot launches (`spawn_allowed=false`).
- `STAGE1_VM_KILL_USD = 265.00` — deletes all Compute Engine VMs and writes `gcp_emergency_halt.flag`.
- `STAGE2_DISK_PURGE_USD = 275.00` — deletes all unattached Persistent Disks.
- `STAGE3_UNLINK_USD = 280.00` — unlinks Cloud Billing from `GCP_PROJECT`.
- Any live VM that is non-`SPOT` or lacks `maxRunDuration` is terminated immediately, even at `$0.00`.

## L4 Spot Auto-Failover (`launch_gcp_soc_gpu_split.sh`)

- Defaults to `ZONES=("us-west1-a" "us-west1-c" "us-west1-b" "us-central1-a")` and `--no-data-disk` (local NVMe scratch bind-mounted onto `/mnt/media_backups`; `--data-disk <name>` opts in).
- Injects `[gcs_stage]` only in `us-west1-*` (same-region `$0.00` GCS access); outside `us-west1-*`, omits `[gcs_stage]` so the worker falls back strictly to `$0.00` Google Drive.
- `gcp_unseen_soc_worker.py` uses `--runtime=nvidia -e NVIDIA_VISIBLE_DEVICES=all -e NVIDIA_DRIVER_CAPABILITIES=compute,utility` (CDI) with `nvidia-container-cli.no-cgroups=true` and 11-chunk `chr1..chr22` GCS `ds_shards/` checkpointing.
- Both `gcp_wgs_std_worker.py` and `gcp_unseen_soc_worker.py` default to `--engine-tag v1.3.x-baseline-markdup` so legacy `runs/v1.3.x-baseline/` stays untouched.

## Post-`WGS_WAVE1` `ClairS` Launch Command

All 4 post-markdup `ClairS` pairs (`w15`, `w12`, `w13`, `w14`) run on `c2d-standard-32` (`$0.58/hr`, 32 vCPUs) writing to `runs/v1.3.x-baseline-markdup/`:

```bash
python3 scripts/gcp/gcp_unseen_soc_worker.py \
  --mode clairs-only \
  --threads 32 \
  --host-machine-type c2d-standard-32 \
  --pairs w15_soc_hs578t_ilmn,w12_soc_colo829_ilmn,w13_soc_colo829_hifi,w14_soc_colo829_ont \
  --engine-tag v1.3.x-baseline-markdup \
  --require-markdup-ilmn
```
