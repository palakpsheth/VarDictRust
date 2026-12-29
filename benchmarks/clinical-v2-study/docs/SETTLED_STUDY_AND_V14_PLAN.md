# Settled Study & `v1.4.0` Plan (Confirmed `/grill-me` Record)

**Date:** `2026-12-29` (`15:24 PST` / `23:24Z`)  
**Study Repo:** `VarDictRust-clinical-v2-study` (`feat/clinical-v2-study`)  
**Hard Firewall:** ZERO edits to `/mnt/media_backups/VarDictRust` during Phase-1 baseline execution. Blind hold-out cohorts (`NA12878/HG001`, `HG005`, `COLO829`, `Hs578T`) remain strictly quarantined from `sv-engine` until Phase 2.

## Branch A — Phase-1 GCP Compute & SoC Scope

1. **Unseen SoC Comparators (`DeepSomatic` + `ClairS` on GCP Spot):**
   - Run full `COLO829` trio: `w12` Illumina (`C03-D3`, post-markdup CRAMs from `prestage_markdup/`), `w13` HiFi (`C15-D4`, raw `prestage/`), `w14` ONT (`C16-D4`, raw `prestage/`).
   - Re-run `C03-D4` (`Hs578T` Illumina) `ClairS` on the post-markdup CRAMs (`~$0.40`) for full apples-to-apples Phase-1 SoC consistency with `w15` `DeepSomatic`.
2. **WGS Markdup Equality & Optional Cohorts:**
   - Run lossless `samtools markdup -S -d 2500` (NO `-r`) + rerun on:
     - Wave WGS-1 (`C03-D4`, `HPC-6b`, `C03-D1`, `C03-D3`, `C08-D2`, plus Tier-3 `C15-D4` / `C16-D4` with `skip_markdup=True`).
     - Wave WGS-2 equality cohorts: `HPC-6a` (paired T-N fix), `C11-D1` (`HG008` Onso `2.32%` dup), `C01-D3` (`HG004` `2x250` `3.07%` dup), **and all 5 Element AVITI PCR-free WGS cohorts (`C01-D1`, `C01-D2`, `C01-D4`, `C12-D3`, `C11-D3`)** for cross-platform methodological equality.
   - All markdup'd CRAMs, `.crai` indexes, and `markdup_stats/` files archive to the separate GCS/Drive folder `prestage_markdup/`, preserving raw originals in `prestage/`.
3. **Post-Markdup `Arm_A` Clinical Delta Baseline:**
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
   - Keep legacy colon-separated `-b bam1:bam2` read pooling backward-compatible (`crates/vardictrust-core/src/bam.rs:6963`).
   - Add **platform-tagged multi-input** (explicit prefix or `@RG PL:` auto-detection) with per-platform noise/homopolymer weighting and `INFO/PLAT_SUP` concordance across **both SNV/indel and SV** before Phase 2 re-benchmarking.
3. **`sv-engine` Unified Merge:**
   - Merge `sv-engine`'s `v1.4` SV fixes (PR `#247` + UCSC mappability/GC/repeat features) into the **same unified `v1.4.0` binary** for one combined SNV + Indel + SV Phase-2 re-benchmark.
4. **Deferred to `v2.0.0`:**
   - Issue `#184` (promoting `--compat=off` to default + `release/v1.x` LTS branch).
   - Issue `#214` (`CompatProfile` regrouping).
