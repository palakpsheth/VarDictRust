# VarDictRust Pre-v2.0.0 Clinical Validation Study (`PR #170`)

End-to-end scripted clinical validation harness, 72-library primary matrix (`4 x 18` claims `C01`–`C18`), 9 companion cohorts (`HPC-1`–`HPC-9`), Go/No-Go gate evaluator (`Gate G -> F -> D -> E -> C -> B -> A`), pure-stdlib assay calibration kit, and publication slide builder for `VarDictRust v2.0.0`.

- **Executive overview:** [STUDY_SUMMARY.md](STUDY_SUMMARY.md)
- **Full study protocol & accessions:** [STUDY_PLAN.md](STUDY_PLAN.md)
- **End-user assay calibration kit (`NOT CLSI EP17-A2 LoB/LoD95`):** [ASSAY_CALIBRATION_RUNBOOK.md](ASSAY_CALIBRATION_RUNBOOK.md) + [scripts/calibrate_assay.py](scripts/calibrate_assay.py)

> **Scope Notice (Research Use Only):** `VarDictRust` is Research Use Only (`RUO`) variant-calling software, not a clinical diagnostic test. `v2.0.0` will **not** release without demonstrable out-of-donor Leave-One-Specimen-Out (`LOSO`) lift in Recall, Specificity (`FP/Mb` and blank `LoB`), and `F1` over `VarDictJava v1.8.3` and `VarDictRust v1.3.x`.

---

## 1. Quickstart & Pinned Reproducible Environments

All heavy study caches, temporary files (`TMPDIR`, `MPLCONFIGDIR`), DuckDB spill directories, and streamed alignments stay strictly inside `/mnt/media_backups/vardictrust-clinical-v2-study-cache` (zero root-disk spill).

### Python Environment (`uv`)

Pinned via [pyproject.toml](pyproject.toml) and [uv.lock](uv.lock):

```bash
export STUDY_CACHE_DIR="/mnt/media_backups/vardictrust-clinical-v2-study-cache"
export TMPDIR="${STUDY_CACHE_DIR}/tmp"
export UV_PROJECT_ENVIRONMENT="${STUDY_CACHE_DIR}/venv"

cd benchmarks/clinical-v2-study
uv sync --frozen
```

### External Bioinformatics CLI Tools (`conda`)

Pinned in [env/study-cli-tools.yml](env/study-cli-tools.yml) (`sra-tools`, `hisat2`, `minimap2`, `aardvark>=1.3.0`, `ferro-hgvs`, `ont-modkit`, `rclone`, etc.) and [env/study-clair3.yml](env/study-clair3.yml) (reusing read-only `samtools`, `bcftools`, `bedtools`, `bwa`, `rtg-tools`, and `fgumi` from host `g4-tools`):

```bash
conda env create -f benchmarks/clinical-v2-study/env/study-cli-tools.yml
conda env create -f benchmarks/clinical-v2-study/env/study-clair3.yml
```

### Verify Configuration & Run Dry-Run Plan

```bash
# Verify Plane-0 manifest, 72-cohort matrix, RCA taxonomy, and HP-01..HP-14 registry
bash benchmarks/clinical-v2-study/reproduce_study.sh --verify

# Preview Stage-1 Gate G (Issue #185) -> pilot pods P1..P3 -> pilot-audit (zero state mutation)
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage pilot-pods --dry-run
```

---

## 2. Repository & Module Layout

| Path | Responsibility |
| :--- | :--- |
| [reproduce_study.sh](reproduce_study.sh) | Top-level strict-allowlist orchestrator (14 stages incl. lock-free `drive-sync`, exclusive `study_compute.lock`, `--lock-held` handoff, `--engine-tag`/`--arms`/`--baseline-results-dir`/`--drive-archive`, `--gcp-burst=off` default & `<= $50` cap) |
| [scripts/plane0_conveyor.py](scripts/plane0_conveyor.py) | Pure-stdlib Plane-0 streaming pod conveyor (`P0`–`P10b`), bounded disk (`<= 506 GiB`), `@SQ M5` validation, and embedded read-only media-stack & `DOMAIN_BACKUP` QoS governor |
| [scripts/calibrate_assay.py](scripts/calibrate_assay.py) | Pure-stdlib end-user assay calibrator (`2`–`5` BAMs, log-space Lentz Clopper-Pearson 95% CIs, `NOT CLSI EP17-A2 LoB/LoD95`) |
| [lib/media_qos_bridge.py](lib/media_qos_bridge.py) | Read-only Python & CLI (`--status`) bridge to the unified 7-tier media-stack and `DOMAIN_BACKUP` QoS engine |
| [lib/drive_archive.py](lib/drive_archive.py) | QoS-governed `rclone` Google Drive archive engine (`requires_any_prep` Tier-0/1/2, live Unix-socket RC, `700 GiB/24h` rolling cap, read-only FUSE mount) |
| [lib/engine_introspector.py](lib/engine_introspector.py) | Verifies `>= 57` `CompatProfile` switches, dynamic `COMPAT_*` constants, `>= 97` CLI entries, built-in presets, and `--allow-detached-bin` live `--help` |
| [lib/resource_governor.py](lib/resource_governor.py) | Zero-spill sandbox enforcement, `flock` re-entrancy (`--lock-held`), `/proc/meminfo` + QoS-tiered compute slots (`qos_throttled`, `baseline`, `minimal_sprint`), `CheckpointLedger` |
| [lib/cohort_stager.py](lib/cohort_stager.py) | Manifest-anchored `72`-cohort matrix loader, Drive-first pod materialization, and fail-closed `COMPLETED && HARVESTED` + Tier-1 Drive eviction guard |
| [lib/caller_arms.py](lib/caller_arms.py) | Command builders for `Arm A`, `Arm B1`, `B1_gateG`, `Arm B2`, `Arm B2_cal`, `Arm SoC`, and `L0` multi-BAM invocations, plus `--engine-tag` isolation, `--arms` filtering, baseline seeding, and dynamic preset routing |
| [lib/confusion_eval.py](lib/confusion_eval.py) | `Aardvark v1.3.0` wrapper, `NCCN Tier-1` `UTA`/`hgvs` gate, `FoCR TMB` (`>= 0.80 Mb`), `CLSI` `LoB`/`LoD95`, donor-clustered tests, Holm-Bonferroni |
| [lib/fragmentomics_engine.py](lib/fragmentomics_engine.py) | Compact Tier D1 fragmentomics (`UFEC`, doubled-integer `fmed_alt`/`fmed_ref`, `< 24` bytes/variant) |
| [lib/forensics_extractor.py](lib/forensics_extractor.py) | Read-level BAM/CRAM pileup and Zstd forensics Parquet extraction for discordant loci |
| [lib/golden_fixture_harvester.py](lib/golden_fixture_harvester.py) | Real-read micro-BAM harvesting across permanent CI tiers `G1`–`G4` prior to pod eviction |
| [lib/promote_to_repo_tests.py](lib/promote_to_repo_tests.py) | Size-capped, SHA-256-verified promotion of harvested micro-BAMs into regression suites |
| [lib/render_pileup.py](lib/render_pileup.py) | Deterministic `2400x1800` (`300 DPI`) discordant-locus pileup renderer |
| [lib/hypothesis_probes.py](lib/hypothesis_probes.py) | Evaluates `HP-01`–`HP-14` (extensible `HP-15..HP-NN`), including `HP-14` Issue `#185` `perf_budget.py` (`<= +10%`) |
| [lib/rca_classifier.py](lib/rca_classifier.py) | Mutually exclusive, 100% exhaustive 3-category RCA partition (`IMP-*`, `REG-*`, `GAP-*`, `0` unclassified) |
| [lib/ceiling_estimator.py](lib/ceiling_estimator.py) | Bounded DuckDB (`512 MB`, `2` threads) strict-LOSO theoretical ceiling (`Option 2A` vs `2C`) & `Gate E` `<= 1e-4` log-odds check |
| [lib/multiplatform_prototype.py](lib/multiplatform_prototype.py) | `L0` (`@SQ M5`), `L1` (`Switch 49`), and `L2` multi-platform prototype with `M5` benchmark-only `Gate C` bar |
| [lib/run_claim_shard.py](lib/run_claim_shard.py) | Plane 2A claim-shard pre-computer emitting `<= 2048`-byte Markdown digests with `0` `aardvark` subprocesses |
| [lib/issue_generator.py](lib/issue_generator.py) | `Gate G->A` evaluator, dry-run spec/ticket/ledger stager (0 `gh` calls by default), `#184`/`#185`/`#214` router, claim & manuscript linter |
| [lib/build_slide_deck.py](lib/build_slide_deck.py) | `50`–`60` slide `16:9` publication deck builder (`.pptx` via `python-pptx`; `.odp`/`.pdf` via headless LibreOffice) |
| [config/claims_72_matrix.tsv](config/claims_72_matrix.tsv) | `72` primary libraries (`4 x 18` claims) plus `9` companion cohorts metadata table |
| [config/error_mode_hypotheses.yaml](config/error_mode_hypotheses.yaml) | `HP-01`–`HP-14` hypothesis registry (`HP-15..HP-NN` extensible) |
| [config/rca_taxonomy.json](config/rca_taxonomy.json) | Complete `IMP-*`, `REG-*`, `GAP-*` RCA taxonomy |
| [config/plane0_pods_manifest.json](config/plane0_pods_manifest.json) | Checksummed Plane-0 streaming pod manifest (`P0`–`P10b`) |

---

## 3. Orchestrator Stages (`reproduce_study.sh`)

Execute stages locally at `$0.00` via [reproduce_study.sh](reproduce_study.sh) (pass `--dry-run` / `--dry-run-only` to inspect without locking or mutating state):

```bash
# 1. Initialize sandbox dirs and introspect engine capabilities
bash benchmarks/clinical-v2-study/reproduce_study.sh --bootstrap

# 2. Pre-bake Plane-0 manifest and run Stage-1 Gate G (#185) -> P1 -> P2 -> P3 -> pilot-audit
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage plane0-prebake
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage pilot-pods

# 3. Execute remaining streaming pods P4a..P10b and Plane 2A claim shards
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage remaining-pods
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage precompute-shards --scope all --workers 2

# 4. Aggregate LOSO ceilings, RCA partition, and HP-01..HP-14 probes
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage aggregate
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage rca

# 5. Stage curated v2.0.0 spec, 100% feature ledger, and existing-issue updates (0 gh calls)
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage stage-curated-spec --dry-run
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage stage-curated-spec --confirm-owner-approved

# 6. Render 50-60 slide 16:9 presentation (.pptx, .odp, .pdf)
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage slides

# 7. Lock-free read-only backup of finalized prepped items, VDB refseq, goldens, and run outputs to Drive
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage drive-sync
```

Optional GCP Spot burst (`--gcp-burst=soc` or `--gcp-burst=pods`) defaults strictly to `off` and rejects any non-`off` mode unless `--confirm-gcp-budget-usd` matches `^[0-9]+(\.[0-9]{1,2})?$` and is `<= 50` USD. See Section 7 below for Google Drive archiving (`--drive-archive`, `--rclone-remote`), unified media-stack QoS pacing, and incremental candidate binary reruns (`--engine-tag`, `--vardictrust-bin`, `--arms`, `--baseline-results-dir`).

---

## 4. Go / No-Go Gates (`Gate G -> F -> D -> E -> C -> B -> A`)

Generated study artifacts live under the runtime results directory (never committed directly to git): `results/v200_go_nogo_verdict.json`, `results/v200_curated_spec.md`, `results/v200_feature_evaluation_ledger.tsv`, `results/curated_spec/issue185_vardictjava62_spec.md`, and `results/slides/`.

| Order | Gate | Core Requirement |
| :--- | :--- | :--- |
| `1` | `Gate G` (`#185`) | Truth-blind `PASS`-invariant soft-`FILTER` rows, `0` frozen-tier diffs (`--compat=vardictjava\|v1.1\|v1.2\|v1.3`), `<= +10%` `HP-14` wall/RSS overhead |
| `2` | `Gate F` | Per-base UMI error-tag (`ae/ad`, `ce/cE`) `QUAL` weighting beats hard cutoffs on held-out `ctDNA` `AUROC`/`LoD95` with `0` blank FPs |
| `3` | `Gate D` | Compact `< 24` B/variant fragment-length `INFO` tags + `Plasma \| PBMC` `CHIP` filter with significant FP drop and `0` sheared gDNA loss |
| `4` | `Gate E` | External hotspot priors (`--hotspot=builtin-solid\|builtin-heme`) match in-engine scoring within `1e-4` `AUROC` with `0` myeloid `CHIP` rescues |
| `5` | `Gate C` | Multi-platform merging (`+1.0%` recall or `-25%` FP out-of-donor); external VCF default; `M5` benchmark-only pairings strictly barred |
| `6` | `Gate B` | `v2.0.0` presets (`2A` vs `2A+2C`), verified `Switch 57` (`#220`), `0` blank FP regressions; ships calibration kit either way |
| `7` | `Gate A` (`#184`, `#214`) | `0` net loss across `11` `NCCN Tier-1` rows, co-primary non-inferiority, **demonstrable out-of-donor LOSO Recall, Specificity, and F1 lift**, pin-equivalent `#214` flags, cross-arch bit identity |

### Dry-Run Issue Staging & Claim-Defensibility Lint Gate

- [lib/issue_generator.py](lib/issue_generator.py) defaults to dry-run (`0` `gh` calls), routes `#184`/`#185`/`#214` to `existing_issue_{184,185,214}_*_spec.md`, validates all `7` required sections in `issue185_vardictjava62_spec.md`, imposes `0` arbitrary cap on verified net-new bugs/features, and records `100%` of evaluated ideas in `results/v200_feature_evaluation_ledger.tsv`.
- Publishing via `gh` requires passing **both** `--publish` and `--confirm-owner-approved` explicitly.
- `lint_claim_defensibility_and_manuscript()` flags barred clinical/methodological claims, in-sample `QUAL >= 126/128/176` cherry-picks, and deterministic-CLI Clopper-Pearson CIs, enforcing `0` violations when `STUDY_POST_PHASE_B=1`.

---

## 5. End-User Assay Calibration (`scripts/calibrate_assay.py`)

For standalone `2`–`5` BAM preset calibration with zero PyPI dependencies (labeled `NOT CLSI EP17-A2 LoB/LoD95`), follow [ASSAY_CALIBRATION_RUNBOOK.md](ASSAY_CALIBRATION_RUNBOOK.md):

```bash
python3 benchmarks/clinical-v2-study/scripts/calibrate_assay.py \
  --controls <control_1.bam> <control_2.bam> \
  --blanks <blank_1.bam> <blank_2.bam> \
  --bed <targets.bed> \
  --ref <reference.fa> \
  --vardictrust-bin /path/to/vardictrust \
  --out-dir <out-dir>
```

---

## 6. Verification & Automated Test Suite

Run all static, unit, stdlib-purity, Markdown hygiene, and secret-scanning gates:

```bash
# 1. Shell syntax check
bash -n benchmarks/clinical-v2-study/reproduce_study.sh

# 2. Full study pytest suite (with zero-spill TMPDIR)
TMPDIR=/mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp \
  /mnt/media_backups/vardictrust-clinical-v2-study-cache/venv/bin/pytest -q benchmarks/clinical-v2-study/tests

# 3. Pure-stdlib Plane-0 conveyor, Markdown static hygiene, and AST stdlib-purity tests
python3 -m unittest benchmarks/clinical-v2-study/tests/test_plane0_conveyor.py
python3 -m unittest harness.tests.test_docs_ui.TestMarkdownStaticHygiene
python3 -m unittest harness.tests.test_stdlib_purity.TestStdlibPurity

# 4. Secret scanning
gitleaks detect --source . --no-git
```

---

## 7. Google Drive Archive (`rclone`), Unified Media-Stack QoS, and Candidate Reruns

### 7.1 `requires_any_prep` Google Drive Archive (`lib/drive_archive.py`)

[lib/drive_archive.py](lib/drive_archive.py) provides QoS-governed expandable storage in Google Drive folder [`VarDictRust` (`1EH_OmbI22Ldl-M5ZgKnI-gaGBFOyYUR1`)](https://drive.google.com/drive/folders/1EH_OmbI22Ldl-M5ZgKnI-gaGBFOyYUR1) under default remote `vardictrust_gdrive` and remote prefix `clinical-v2-study`. Every manifest item that undergoes any local preparation (`1,020` of `1,394` items in [config/plane0_pods_manifest.json](config/plane0_pods_manifest.json)) is archived with its generated sidecars, while verbatim zero-prep files and symlinks stay out of Drive.

| Prep Tier | Manifest Count | Est. Size | Scope and Gating Policy |
| :--- | :--- | :--- | :--- |
| **Tier 0 (Skipped)** | `374` | `128.23 GiB` | Direct as-is items: `49` `INPLACE_SYMLINK`/`INPLACE_G4` symlinks, `320` raw `STATIC_DOWNLOAD` files with no `post_action`, and `5` raw `.cram` `DIRECT_CRAM` files with empty `strip_tags` and a remote `.crai`/`.bai` URL |
| **Tier 1 (Priority 1)** | `972` | `896.8 GiB` + sidecars | Heavy, multi-step, or post-action prep: `STATIC_DOWNLOAD` with `post_action` (`append_is_decoys`, `gunzip_faidx`, `hisat2_build`, `liftover_bed`, `merge_exome_plus_drivers_bed`, `normalize_colo829_sv_truth`), all `SRA_*`, `BAM_REHEADER_COLLATE_BWA_CRAM`, `HTTP_RANGE_EXOME_CRAM_M`, BAM-source / tag-stripped / locally-indexed `DIRECT_CRAM`, and `PER_CONTIG_HTTPS_CRAM` with `strip_tags` or custom `contigs` |
| **Tier 2 (Priority 2)** | `48` | `2,658.4 GiB` | Standard `chr1..22,X,Y` single-pass `PER_CONTIG_HTTPS_CRAM` CRAM 3.1 transcodes; uploaded only when live `rclone about --json` reports `>= 3,200 GiB` free (or `free=None` on unlimited Workspace drives) and deferred with a quota warning on smaller plans so Tier 1 never starves |

Archived bundles include the primary file plus all generated sidecars (`.crai`, `.bai`, `.tbi`, `.csi`, `.fai`, `.dict`, BWA `.amb/.ann/.bwt/.pac/.sa`, and HISAT2 `.1..8.ht2`), strictly rejecting any `.part*`, `.tmp*`, or `.aria2` file. Beyond manifest pods, the archive also stores:

- **VDB cSRA `refseq` cache (`159` objects):** `$STUDY_CACHE_DIR/ncbi/public/refseq/` synced to `clinical-v2-study/ncbi/public/refseq`.
- **Harvested `G1`–`G4` goldens:** `$STUDY_CACHE_DIR/goldens/` synced to `clinical-v2-study/goldens`.
- **Versioned run outputs:** `$STUDY_CACHE_DIR/runs/<engine_tag>/` synced to `clinical-v2-study/runs/<engine_tag>` (when `--engine-tag` is omitted, `--stage drive-sync` pushes `$RESULTS_DIR` to `clinical-v2-study/runs/default-results`; an explicit `--results-dir` override is honored when set).

**Security, quota, pod lifecycle, and FUSE guardrails:**

- **Config outside git (`0600`):** `rclone.conf` is stored strictly at `$STUDY_CACHE_DIR/xdg_config/rclone/rclone.conf` (`chmod 0600`, parent dir `0700`). OAuth tokens never appear on `argv` or logs.
- **Rolling `700 GiB / 24h` upload cap:** `$STUDY_CACHE_DIR/drive_upload_ledger.jsonl` tracks uploaded bytes over a rolling 24-hour window to stay below Google Drive's `750 GiB/24h` limit.
- **Pod restore and fail-closed eviction (`lib/cohort_stager.py`):** With `--drive-archive=auto` (when configured) or `--drive-archive=on`, `materialize_pod` restores missing `P0` prepped references/indexes and pod prepped items from Drive into `$STUDY_CACHE_DIR/tmp/`, validates `@SQ M5` + `quickcheck` + `idxstats` (`validate_cram_or_bam`) and `_verify_post_action_outputs`, and promotes atomically via `os.replace` before falling back to `plane0_conveyor.py`. Before unlinking expired files, `evict_pod` archives prepped items and fails closed (`0` files unlinked) under `--drive-archive=on` if any Tier-1 remote size check fails.
- **Read-only FUSE limits:** `mount` always passes `--read-only` (`--vfs-cache-mode minimal`, VFS cache in `$STUDY_CACHE_DIR/xdg_cache/rclone_vfs`, default mount `$STUDY_CACHE_DIR/drive_ro_mount`) and rejects any mount point shadowing `TMPDIR`, `study_compute.lock`, `checkpoint_ledger.jsonl`, `prestage`, `runs`, `xdg_config`, or `xdg_runtime`. Never place `TMPDIR`, locks, ledgers, or `DuckDB` databases on a FUSE mount. Unmount cleanly via `unmount` (`fusermount3 -u`).

`lib/drive_archive.py` exposes 10 CLI subcommands (`status`, `bootstrap-remote`, `push-pod`, `pull-pod`, `push-refseq`, `pull-refseq`, `push-run`, `pull-run`, `mount`, `unmount`):

```bash
PY="$STUDY_CACHE_DIR/venv/bin/python"

# 1. Create 0600 rclone.conf entry outside git (add --headless on SSH/headless hosts)
"$PY" benchmarks/clinical-v2-study/lib/drive_archive.py bootstrap-remote --remote vardictrust_gdrive --folder-id 1EH_OmbI22Ldl-M5ZgKnI-gaGBFOyYUR1

# 2. Check manifest prep counts, live QoS tier, 24h upload ledger, and Drive free space
"$PY" benchmarks/clinical-v2-study/lib/drive_archive.py status --probe-quota

# 3. Lock-free backup alongside live Plane 0 (finalized pods, VDB refseq, G1-G4 goldens, runs)
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage drive-sync --drive-archive=auto --rclone-remote vardictrust_gdrive

# 4. Pull frozen baseline results or mount the archive strictly read-only
"$PY" benchmarks/clinical-v2-study/lib/drive_archive.py pull-run --engine-tag v1.3.x-baseline --results-only
"$PY" benchmarks/clinical-v2-study/lib/drive_archive.py mount && "$PY" benchmarks/clinical-v2-study/lib/drive_archive.py unmount
```

### 7.2 Unified Read-Only Media-Stack and `DOMAIN_BACKUP` QoS (`lib/media_qos_bridge.py`)

A pure-stdlib read-only QoS governor in [scripts/plane0_conveyor.py](scripts/plane0_conveyor.py) (re-exported via [lib/media_qos_bridge.py](lib/media_qos_bridge.py)) shapes every network downloader and compute worker in the study without writing to `/home/palak/Documents/**` or `/dev/shm/**`. It probes `/dev/shm/media_streaming_state.json` (fallback `/tmp/media_streaming_state.json`, `90s` freshness; stale or missing state fails open to `normal_idle`), `/dev/shm/media_stack_minimal_mode.flag` (fallback `/home/palak/Documents/.minimal_mode_state.json`), read-only `/proc/locks` inode + live PID state for `/dev/shm/locks/media_stack_backup_engine.lock` and `/dev/shm/locks/stack_nightly_maintenance.lock`, and the daily `03:35`–`05:20` local maintenance blackout window.

Two guardrails keep pacing responsive and non-disruptive:
- **Blanket Audiobookshelf (`ABS`) exclusion:** audio-only and `audiobookshelf`/`abs` streams never trigger video QoS throttling.
- **Asymmetric `45s` hysteresis (`QoSHysteresisController`):** contention tightens caps immediately (`0s` delay), while ramping back up requires `45s` of continuous clear telemetry.

| QoS Tier | Trigger Condition | Download Cap | Upload Cap | `rclone --bwlimit` (`UP:DOWN`) | `aria2c` Conns | `rclone` Transfers / Checkers / TPS | `samtools -@` | `defer_heavy_io` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `minimal_sprint` | `minimal_mode_active` while idle | `50 MB/s` | `32,768 KiB/s` | `32M:64M` | `6` | `3 / 6 / 6.0` | `4` | `false` |
| `normal_idle` | Idle, ABS-only, or stale/missing state (fail-open) | `25 MB/s` | `16,384 KiB/s` | `16M:30M` | `4` | `2 / 4 / 4.0` | `4` | `false` |
| `interactive_tv_or_lan` | TeamViewer active, LAN video, or video cooldown | `10 MB/s` | `4,096 KiB/s` | `4M:10M` | `2` | `1 / 2 / 3.0` | `2` | `false` |
| `tier1_single_remote` | `1` remote WAN video stream | `10 MB/s` | `1,536 KiB/s` | `1536k:10M` | `2` | `1 / 2 / 3.0` | `2` | `false` |
| `tier2_multi_remote` | `>= 2` remote WAN video streams (or weighted WAN score `> 1.0`) | `5 MB/s` | `768 KiB/s` | `768k:5M` | `1` | `1 / 2 / 2.0` | `2` | `false` |
| `tier3_livetv_or_4k` | Live TV, 4K / `>= 30 Mbps` WAN stream, or `>= 3` remote streams | `2 MB/s` | `256 KiB/s` | `256k:2M` | `1` | `1 / 2 / 2.0` | `1` | `false` |
| `paused_bus_or_backup` | `03:35`–`05:20` blackout, backup/maintenance lock, `DOMAIN_BACKUP` bus saturation, or `load_shed_applied` | `1 MB/s` | `128 KiB/s` | `128k:512k` | `1` | `1 / 1 / 1.0` | `1` | `true` |

Every study downloader and worker enforces this budget:

- **`Plane 0` `aria2c`:** starts with an ephemeral `0600` conf file in `$STUDY_CACHE_DIR/xdg_runtime/aria2_rpc_*.conf` (never passing `--rpc-secret` on `argv`) and polls loopback `127.0.0.1` JSON-RPC every `5s` via `aria2.changeGlobalOption` to update `max-overall-download-limit` mid-download without aborting.
- **`Plane 0` `curl` and `gs://` URLs:** `curl` enforces `--limit-rate`; `gs://` URLs convert via `normalize_gcs_to_https_url` and route through rate-capped `aria2c`/`curl` whenever `tier != minimal_sprint` so `gsutil` never bypasses WAN caps.
- **`Plane 0` `samtools view -X` (`slice_bam_exome_to_cram`, `stage_per_contig_https_cram`):** gates on `wait_for_media_qos_clear()`, clamps `-@` to `1..4` threads, and wraps execution in `nice -n 19 ionice -c 3`.
- **`Plane 0` `fasterq-dump`, `ensure_csra_refseq_cache`, and serialized steps:** yield as `PAUSED_MEDIA_QOS` between items, between `PipelineStep`s, and before VDB `refseq` downloads whenever `defer_heavy_io` is `true`.
- **`rclone` (`lib/drive_archive.py`):** runs under `nice -n 19 ionice -c 3` with a `0700` Unix-domain RC socket (`unix://$STUDY_CACHE_DIR/xdg_runtime/rclone_rc_<id>.sock`, `--rc-no-auth`) updated every `5s` via `rclone rc core/bwlimit`.
- **`ComputeSlot` (`lib/resource_governor.py`):** adds a `qos_throttled` tier (`4G`/`-th 2` calling, `4G`/`--threads 1` `aardvark`, `800M`/`DuckDB 256MB` `plane2a_shard` when backup/bus locks, `load_shed_applied`, transcodes, Live TV, 4K WAN, or `load_1min >= 18.0` are active), promotes to `minimal_sprint` at `MemAvailable >= 22 GiB` (or `>= 14 GiB` in `minimal_mode_active`), and waits on `wait_for_media_qos_clear()` before launching jobs.
- **`HGVS_UTA_ONLINE=1` (`lib/confusion_eval.py`):** paces online `uta.biocommons.org` queries by waiting whenever QoS is in `paused_bus_or_backup` or `tier3_livetv_or_4k`.

Inspect live QoS state at any time with:

```bash
"$STUDY_CACHE_DIR/venv/bin/python" benchmarks/clinical-v2-study/lib/media_qos_bridge.py --status
```

### 7.3 One-Command Incremental Candidate Binary Reruns

Re-benchmark any candidate `VarDictRust` binary (for example `v2.0.0-rc1`) without recomputing `Arm_A`/`Arm_SoC` or re-prepping archived alignments:

```bash
# Run pilot pods against a candidate binary, restoring prepped CRAMs from Drive and reusing frozen baselines
bash benchmarks/clinical-v2-study/reproduce_study.sh \
  --bootstrap \
  --stage pilot-pods \
  --engine-tag v2.0.0-rc1 \
  --vardictrust-bin /path/to/vardictrust-v2.0.0-rc1 \
  --arms Arm_B1,Arm_B2,Arm_B2_cal \
  --baseline-results-dir /mnt/media_backups/vardictrust-clinical-v2-study-cache/results \
  --drive-archive=auto \
  --rclone-remote vardictrust_gdrive

# Continue remaining pods and sync candidate run outputs back to Drive (lock-free)
bash benchmarks/clinical-v2-study/reproduce_study.sh \
  --stage remaining-pods \
  --engine-tag v2.0.0-rc1 \
  --vardictrust-bin /path/to/vardictrust-v2.0.0-rc1 \
  --arms Arm_B1,Arm_B2,Arm_B2_cal \
  --baseline-results-dir /mnt/media_backups/vardictrust-clinical-v2-study-cache/results \
  --drive-archive=auto \
  --rclone-remote vardictrust_gdrive

bash benchmarks/clinical-v2-study/reproduce_study.sh \
  --stage drive-sync \
  --engine-tag v2.0.0-rc1 \
  --drive-archive=auto \
  --rclone-remote vardictrust_gdrive
```

Key rerun invariants enforced by [reproduce_study.sh](reproduce_study.sh), [lib/engine_introspector.py](lib/engine_introspector.py), and [lib/caller_arms.py](lib/caller_arms.py):

- **Isolated run trees:** `--engine-tag <tag>` writes all calls, stats, results, and checkpoints under `$STUDY_CACHE_DIR/runs/<tag>/{calls,stats,results,checkpoint_ledger.jsonl}` without mutating the baseline run.
- **Baseline seeding:** `--baseline-results-dir <dir>` links frozen `Arm_A` and `Arm_SoC` summaries into `$STUDY_CACHE_DIR/runs/<tag>/results/` without overwriting fresh candidate outputs. Frozen baselines archived on Drive can be pulled first with `"$STUDY_CACHE_DIR/venv/bin/python" benchmarks/clinical-v2-study/lib/drive_archive.py pull-run --engine-tag <baseline_tag> --results-only`.
- **Forward-compatible introspection and presets:** `lib/engine_introspector.py` accepts `>= 57` `CompatProfile` switches (`>= 97` CLI entries), discovers future `COMPAT_*` constants dynamically while preserving frozen `0 / 32 / 53` pins for `vardictjava` / `v1.1` / `v1.2`, and receives `--allow-detached-bin` automatically when `--vardictrust-bin` or `--engine-tag` is passed. `lib/caller_arms.py` auto-routes newly introduced presets (`rna`, `crispr`, `umi-duplex`, `germline`, `somatic`) whenever present in `available_presets`, keeping the `BED8` guard active on `C05` and `C06`.
