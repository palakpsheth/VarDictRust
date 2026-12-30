# Settled Study & `v1.4.0` Plan (Confirmed `/grill-me` Record)

**Date:** `2026-12-30` (updated from `2026-12-29` `15:24 PST` `/grill-me` record)  
**Study Repo:** `VarDictRust-clinical-v2-study` (`feat/clinical-v2-study`)  
**Hard Firewall:** ZERO edits to `/mnt/media_backups/VarDictRust` during Phase-1 baseline execution. Blind hold-out cohorts (`NA12878/HG001`, `HG005`, `COLO829`, `Hs578T`) remain strictly quarantined from `sv-engine` until Phase 2.

## Branch A — Phase-1 GCP Compute, Drive Isolation & SoC Scope

1. **Post-Markdup Drive Isolation (`runs/v1.3.x-baseline-markdup/`):**
   - Route all newly completed GCP Phase-1 runs (markdup reruns + `w12`/`w13`/`w14`/`w15` SoC + `C15-D4`/`C16-D4`) into `runs/v1.3.x-baseline-markdup/` on Drive, keeping legacy `runs/v1.3.x-baseline/` untouched for before/after ablation.
   - Completed `C03-D4` (`115` `.vcf.gz` + `115` `.tbi` + `115` stats + `results/C03` `C03-D4.*` + ledger) is mirrored directly into `runs/v1.3.x-baseline-markdup/`, after which temporary GCS `resume_markdup/C03-D4/` is purged.
   - Step 2 aggregation reads `runs/v1.3.x-baseline-markdup/` first, falling back to `runs/v1.3.x-baseline/` strictly for untouched Tier-3 cohorts (amplicon, UMI, `C17-D4` SE-RNA, already-completed `w16`/`w17` SoC).
2. **Unseen SoC Comparators (`DeepSomatic` + `ClairS` on GCP Spot):**
   - Run full `COLO829` trio: `w12` Illumina (`C03-D3`, post-markdup CRAMs from `prestage_markdup/`), `w13` HiFi (`C15-D4`, raw `prestage/`), `w14` ONT (`C16-D4`, raw `prestage/`).
   - Run all 4 post-markdup `ClairS` pairs (`w15` `C03-D4`, `w12` `C03-D3`, `w13` `C15-D4`, `w14` `C16-D4`) on GCP `c2d-standard-32` (`$0.58/hr`, 32 vCPUs) immediately after `WGS_WAVE1`, writing to `runs/v1.3.x-baseline-markdup/`.
3. **L4 Spot Failover, GPU CDI Fix & `vt-soc-data-1` Retirement:**
   - Auto-failover L4 Spot across `us-west1-a -> us-west1-c -> us-west1-b` (with `us-central1-a` Drive-only fallback that omits `[gcs_stage]` to avoid cross-region GCS egress).
   - 11-chunk `chr1..chr22` DeepSomatic checkpointing mirrors each verified chunk to GCS `ds_shards/` (outside relay `ALLOWED_PREFIXES`), bounding preemption loss to `<= 1` chunk.
   - DeepSomatic containers use `--runtime=nvidia -e NVIDIA_VISIBLE_DEVICES=all -e NVIDIA_DRIVER_CAPABILITIES=compute,utility` (CDI) plus `nvidia-ctk config --set nvidia-container-cli.no-cgroups --in-place` (`0.122–0.125s/100` vs CPU `0.528s/100`, `4.3x` speedup; immune to Ubuntu 24.04 cgroup v2 `systemd` reloads).
   - Detached `vt-soc-data-1` (`500 GB`, `us-west1-b`) deleted once `c01_chr1` verified GCS `ds_shards/` backup.
4. **WGS Markdup Equality & Optional Cohorts:**
   - Run lossless `samtools markdup -S -d 2500` (NO `-r`) + rerun on:
     - Wave WGS-1 (`C03-D4`, `HPC-6b`, `C03-D1`, `C03-D3`, `C08-D2`, plus Tier-3 `C15-D4` / `C16-D4` with `skip_markdup=True`).
     - Wave WGS-2 equality cohorts: `HPC-6a` (paired T-N fix), `C11-D1` (`HG008` Onso `2.32%` dup), `C01-D3` (`HG004` `2x250` `3.07%` dup), **and all 5 Element AVITI PCR-free WGS cohorts (`C01-D1`, `C01-D2`, `C01-D4`, `C12-D3`, `C11-D3`)** for cross-platform methodological equality.
   - All markdup'd CRAMs, `.crai` indexes, and `markdup_stats/` files archive to the separate GCS/Drive folder `prestage_markdup/`, preserving raw originals in `prestage/`.
5. **Post-Markdup `Arm_A` Clinical Delta Baseline:**
   - Skip full 22-autosome post-markdup `Arm_A` on WGS (parity proof already established via `harness/compare.sh`, golden ratchets, and P1/P2 `Arm_A`).
   - Run the fast **3-contig stratum (`chr1,chr21,chr22` / `1,21,22`, ~10x cheaper)** post-markdup `Arm_A` (`--compat=vardictjava`) via `VARDICTRUST_ARM_A_STRATUM3=1` so the manuscript keeps an apples-to-apples `v1.8.3 -> v1.4` clinical F1 delta table.

## Branch B — Phase-1 Edge Cases

1. **`C04-D3` / `C07-D2` (`ROC1` non-UMI cfDNA):** Keep uniform baseline `-F 0x504` AND run **`SubArm_keep_dup_F0x104` (`--preset ctdna -F 0x104`)** during Phase 1 on GCP Spot to directly measure the collision-loss vs. `0.1%–0.5%` sensitivity curve.
2. **`C17-D4` (single-end RNA-seq, `PE=0.00`):** Permanently excluded from positional markdup (`78.7%–99.4%` false natural-transcript loss); keep existing unmarked baseline.
3. **Sample-Pair Fingerprinting (`verify_pairs_fingerprint.py`):** If any unexpected swap/mismatch is flagged, quarantine and report for user review without stalling unaffected cohorts.

## Branch C — Local Transfers, Retention & OCI Guard Sunset

1. **`cram_gcs_push` Uplink Tuning & Zero-ISP-Wait Fallback:**
   - Ephemeral 16 MiB GCS upload probes (`_probe/` verified 32-char MD5 then deleted) proved the home ISP uplink itself is the bottleneck (`~0.5–0.7 MB/s` total TX on `enp87s0`): `A_baseline_h2_16M` `0.175 MB/s`, `B_noh2_64M` `0.172 MB/s`, `C_noh2_64M_mmap` `0.164 MB/s`, `D_noh2_2x16M_t2` `0.268 MB/s` (total host TX `0.614 MB/s`; matches historical `cram_gdrive_push.log` `batch_avg=0.30 MB/s`). `rclone v1.76.0` has no `--gcs-chunk-size` flag, and GCS Parallel Composite Uploads are prohibited because they drop GCS `md5Hash`.
   - Decision: keep `push_local_archive_to_gcs.py` single-stream `rclone copyto` untouched (preserves MD5 + `PalakPlexQoSGovernor`), and enable automatic `allow_conveyor=True` (+ `needs_bwa_index=True` for `BWA` recipes) fallback on `P1_P2_TIER3_GCS` in `gcp_wgs_std_worker.py` so GCP pulls/re-aligns directly from public sources whenever a file is not yet in GCS or Drive.
2. **Storage Retention:**
   - Keep `a1_cram/` locally for Step 2 RCA pileup inspection (`-p -D`).
   - Keep `/mnt/plexCold` untouched until Drive verifies all pods.
   - Keep `vardictrust-oci-zero-spend-guard.timer` active for 48h post-closeout to confirm `$0.00` trailing OCI billing before disabling.

## Branch D — Step 2 RCA -> Step 3 `v1.4.0` -> Phase 2 Re-Benchmark -> `v2.0.0`

1. **`v1.4.0` Release Scope:**
   - Step 2 RCA fixes + open bug issues (`#246`, `#234`, `#233`, `#231`, `#229`).
   - Markdup/SV Gaps B/C/D (`sv_local.rs`/`sv_collect.rs`/`sv_poa.rs` honoring `-F`, `--preset amplicon` clearing `0x400`, upstream `0x400` `INFO/DUPRATE` + `--stats-json` reporting).
   - Issue **`#185`** (pre-VCF hard-drop audit & soft-`FILTER`), **gated under `--compat=v1.4` / `--compat=off`**, leaving `--compat=vardictjava`, `v1.1`, `v1.2`, and `v1.3` immutable.
2. **Native Multi-Platform / Hybrid Calling in `v1.4.0`:**
   - Keep legacy colon-separated `-b bam1:bam2` read pooling 100% bit-identical under default `--compat=vardictjava` (`crates/vardictrust-core/src/bam.rs:6963`).
   - Under `--compat=v1.4`/`off`, auto-detect distinct `@RG PL:` platforms on `-b a.cram:b.cram` (plus optional explicit `ilmn=a:ont=b` / repeatable `--input` override, including RNA-tagged input).
   - Emit `INFO/PLAT_SUP`, `INFO/PLAT_VAF`, and platform-aware arbitration across **both SNV/indel and SV** before Phase 2 re-benchmarking: short reads for homopolymers; long reads for low-mappability/SV/phasing; RNA for expressed-allele evidence guarded against RNA-editing/splice-junction FPs.
   - **Phase-2 hybrid evaluation matrix** (tune strictly on Dev; lock before Blind Hold-Outs):
     - All **8 matched DNA multi-platform specimens** — Dev: `HG002`, `HG003`, `HG004`, `HG008`, `HCC1395`; Hold-Outs: `HG005`, `COLO829`, `Hs578T` — across all Short-Read (`Illumina`/`AVITI`/`Onso`/`Ultima`/`BGISEQ`/`Axelios`) + Long-Read (`HiFi`/`ONT`) pairs and 3-way `Short+HiFi+ONT` (`HG002`, `HG008`, `HCC1395`, `COLO829`, `Hs578T`).
     - Plus **`DNA+RNA` hybrid pairs** (`HG002`, `HG004`, `HG005`, `HCC1395`, `Hs578T`).
3. **`sv-engine` Unified Merge:**
   - Merge `sv-engine`'s `v1.4` SV fixes (PR `#247` + UCSC mappability/GC/repeat features) into the **same unified `v1.4.0` binary** for one combined SNV + Indel + SV Phase-2 re-benchmark.
4. **Deferred to `v2.0.0`:**
   - Issue `#184` (promoting `--compat=off` to default + `release/v1.x` LTS branch).
   - Issue `#214` (`CompatProfile` regrouping).

## Branch E — Promoted GCP Orchestration Scripts

Env-parameterized, `gitleaks`-clean GCP Spot and zero-spend guard scripts live under:
- `benchmarks/clinical-v2-study/scripts/gcp/` (`launch_gcp_wgs_std.sh`, `launch_gcp_soc_gpu_split.sh`, `gcp_wgs_std_worker.py`, `gcp_unseen_soc_worker.py`, `gcp_zero_spend_guard.py`, `gcs_to_gdrive_relay.py`, `push_local_archive_to_gcs.py`, `palak_plex_qos.py`, `README.md`)
- `benchmarks/clinical-v2-study/cloud_functions/gcp_billing_killswitch/` (`main.py`, `requirements.txt`)
- `benchmarks/clinical-v2-study/tests/test_gcp_zero_spend_guard.py`
