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
3. **Sample-Pair Fingerprinting (`verify_pairs_fingerprint.py`, registry: `config/sample_fingerprint_qc.json`):**
   - Full `somalier v0.2.19` + NGSCheckMate VAF Pearson `r` audit (`327` samples, `0` extract errors, `80` expected pairs checked, `9` cloud-only WGS pairs pending full-CRAM `somalier`) confirmed **`0` DNA/WES/WGS tumor-normal swaps**, **`0` cross-cohort DNA swaps**, and **`0` within-cohort cross-patient DNA swaps**.
   - **Confirmed real defect #1 — `C17-D4` `P1_C17D4_MPM673_RNA_ERR11242644` (upstream ENA swap/duplication; QUARANTINED):**
     - `ERR11242644` is genuinely labeled `LIBRARY_NAME=MPM673` (`SAMEA112903602`) in `PRJEB61319` (`ERA22027500`, Laure et al. *Cancers* 2023 `PMC10216513`), not a local download bug, yet matches **`MPM659`** (`vs MPM673_T/N: rel=-0.221/-0.121, ibs0=91/86`; `vs MPM659_RNA ERR11242643: rel=0.998, ibs0=0`; `vs MPM659_T/N: rel=0.988/0.989, ibs0=0`; carries `MPM659` somatic `NF2 chr22:29696010 C>T` at `4/10` reads vs `5/10`).
     - Zero impact on Phase-1 `C04-D4` WES. Retain CRAM for provenance, do **not** edit `plane0_pods_manifest.json`, and exclude `ERR11242644` from `MPM673` Phase-2 `DNA+RNA` pairing.
     - **Empirical `PRJEB61319` recovery probe (5 untested RNA-Seq runs via HISAT2 + `_remap-sam-to-fai` + `somalier`):** `0/4` primary-tumor runs recovered `MPM673` — `ERR11242645` (`MPM687`) is a **3rd `MPM659` duplicate** (`rel=0.991/0.989, ibs0=0` vs `MPM659_T/N`, `rel=0.998` vs `ERR11242643`/`44`, `NF2 C=5,T=2`), while `ERR11242642` (`MPM655`), `ERR11242647` (`MPM693`), and `ERR11242649` (`MPM700`) are unrelated to all 7 `C04-D4` WES patients. However, **`ERR11242655` (`MPM673_TC`, early-passage tumor cell line RNA-Seq)** uniquely matches `MPM673` WES (`vs MPM673_T: n=1565, rel=0.550, ibs0=0, hom_conc=0.721`; `vs MPM673_N: n=1614, rel=0.539, ibs0=0, hom_conc=0.710`; clonal LOH `n_het=213/1672`). Wave-2 cell-line probe was not needed.
     - **Confirmed recovery decision (user-approved `2026-12-30`):** Add **both** (1) the `MPM693` primary-tumor trio (`P1_C04D4_MPM693_N_ERR11478646`, `P1_C04D4_MPM693_T_ERR11478647`, `P1_C17D4_MPM693_RNA_ERR11242647`) to restore `N=7` primary-tumor MPM `DNA+RNA` pairs (gated by mandatory post-staging `somalier` check verifying `ERR11242647` vs `MPM693` WES), and (2) `P1_C17D4_MPM673_TC_RNA_ERR11242655` (`MPM673_TC`, already `somalier`-verified `ibs0=0`) as an explicitly tagged `early_passage_cell_line_rna` secondary sensitivity pairing for `MPM673` (reported separately from primary tissue due to clonal LOH and passage drift). Stage, `somalier`-verify, and run baseline calling on **GCP Spot (`c2d-standard-32`)** immediately after `WGS_WAVE1` (`C04-D4` markdup -> `prestage_markdup/a1_cram/`, unmarked SE RNA-Seq `C17-D4` -> `prestage/a1_cram/`, calls -> `runs/v1.3.x-baseline-markdup/`). Retain quarantined `ERR11242644` in `plane0_pods_manifest.json` for provenance.
     - Provenance note: legacy `PRJEB60516` in `claims_72_matrix.tsv` (`C04-D4`/`C17-D4`) is a typo (actually rat gut microbiome); all MPM accessions belong to `PRJEB61319` (`ERP146423`). Keep `claims_72_matrix.tsv` untouched to avoid manifest/test churn.
   - **Confirmed real defect #2 — `C14-D4` `P2_C14D4_PRJEB44073_ERR5644725` (~15–20% human cross-sample contamination; KEPT & QC-FLAGGED):**
     - `PRJEB44073` (Chong et al. *J. Clin. Med.* 2021 `PMC7826535`) has strictly 32 WXS runs (`16` fresh-frozen + `16` FFPE, zero extra replicates). `ERR5644725` (`Sample_B83_0015`, frozen) still pairs with `ERR5644741` (`Sample_B83_0031`, FFPE; `rel=0.997, ibs0=0`), but exhibits `het_frac=0.573` (cohort median `0.399`, 2nd-highest `0.428`) and `p_middling_ab=0.193` (other 15 frozen samples: `0.003–0.012`), creating spurious `cluster_06` links to `ERR5644716`/`ERR5644732`.
     - **Confirmed policy (user-approved):** **Keep** `ERR5644725` in `C14-D4` (retain CRAM and calls). Report `C14-D4` FFPE-vs-frozen PPA/NPA **stratified both ways: `16/16` all pairs vs `15/15` clean pairs** (excluding `ERR5644725+ERR5644741`). Use `ERR5644725` as a **dedicated real-world contamination benchmark** in Step 2 RCA (quantifying foreign germline bleed-in at ~5–15% VAF vs true somatic/FFPE calls) and evaluate whether `v1.4.0` needs contamination estimation/warnings in `--stats-json`, contamination-aware soft-`FILTER` (`--compat=v1.4`/`off`), or paired-sample cross-contamination mitigation.
   - **Threshold / panel artifacts (`15/17` remaining mismatch rows, not swaps):** `11` DNA LOH pairs (`HCC1395`/`CASTLE_1937`, `ibs0=0–2`, `ncm_r=0.8058–0.8340`), `2` `COLO829` chr1 VCF LOH pairs (`ncm_ibs0=0`, `ncm_r=0.5644–0.5818`), `1` `C17-D3` RNA-RNA pair (confirmed vs `C03-D2` DNA), and `1` `MPM690_RNA vs MPM690_T` low-depth row (`gt_dp=11.0`; `MPM690_N` passes `rel=0.749, ibs0=7`); plus `C18-D3` 2 ultra-het bridge nodes (`SRR13973833`/`SRR13973841`), `C17-D4` RNA-RNA inflation (anchor RNA to DNA only), and `LOW_SITE_COUNT` (`C05-D3`, `HPC-3`, `C05-D4`).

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
     - Plus **`DNA+RNA` hybrid pairs** (`HG002`, `HG004`, `HG005`, `HCC1395`, `Hs578T`). For clinical MPM (`C17-D4`+`C04-D4`), exclude quarantined `ERR11242644` and use **7 primary-tumor MPM pairs** (`MPM659`, `MPM671`, `MPM680`, `MPM686`, `MPM690`, `MPM716`, plus `MPM693` `ERR11478646`/`ERR11478647`/`ERR11242647` after post-staging `somalier` gate), plus verified `ERR11242655` (`MPM673_TC`, `early_passage_cell_line_rna`) reported separately as a secondary sensitivity check — staged, verified, and baseline-called on GCP Spot right after `WGS_WAVE1` (see Branch B.3 and `config/sample_fingerprint_qc.json`).
3. **`sv-engine` Unified Merge:**
   - Merge `sv-engine`'s `v1.4` SV fixes (PR `#247` + UCSC mappability/GC/repeat features) into the **same unified `v1.4.0` binary** for one combined SNV + Indel + SV Phase-2 re-benchmark.
4. **Deferred to `v2.0.0`:**
   - Issue `#184` (promoting `--compat=off` to default + `release/v1.x` LTS branch).
   - Issue `#214` (`CompatProfile` regrouping).
5. **Cross-Platform Equality & Phase-2 Local/Cloud Budget Split (user-confirmed `2026-12-31`):**
   - **Retain all 5 Element AVITI PCR-free WGS cohorts** (`C01-D1`, `C01-D2`, `C01-D4`, `C12-D3`, `C11-D3`) in Phase-1 Wave WGS-2 lossless markdup + rerun for strict apples-to-apples cross-platform equality (skipping AVITI rejected).
   - **Phase-2 local/cloud split accepted:** run Phase-2 P1/P2 small cohorts (`a1_cram/` + `DNA+RNA`) locally (`$0` GCP), and reserve GCP Spot strictly for heavy Phase-2 WGS + multi-platform WGS hybrid pairs using `v1.4.0` production/ablation arms only (skipping legacy `v1.3.x` SubArms).
   - **Projected GCP total (`$300` credit, `$280` unlink ceiling):** Phase 1 full scope `~$207–$249` + Phase-2 cloud WGS `~$35–$50` = **`~$242–$299`**. Re-check exact credit headroom at the `$160` soft-cap check-in (and before Phase 2) to decide whether to adjust the `$250` spawn-freeze inside the `$280` zero-out-of-pocket wall or offload selected Phase-2 germline WGS runs locally if tight.

## Branch E — Promoted GCP Orchestration Scripts

Env-parameterized, `gitleaks`-clean GCP Spot and zero-spend guard scripts live under:
- `benchmarks/clinical-v2-study/scripts/gcp/` (`launch_gcp_wgs_std.sh`, `launch_gcp_soc_gpu_split.sh`, `gcp_wgs_std_worker.py`, `gcp_unseen_soc_worker.py`, `gcp_zero_spend_guard.py`, `gcs_to_gdrive_relay.py`, `push_local_archive_to_gcs.py`, `palak_plex_qos.py`, `README.md`)
- `benchmarks/clinical-v2-study/cloud_functions/gcp_billing_killswitch/` (`main.py`, `requirements.txt`)
- `benchmarks/clinical-v2-study/tests/test_gcp_zero_spend_guard.py`
