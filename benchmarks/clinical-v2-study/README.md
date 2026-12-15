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

Pinned in [env/study-cli-tools.yml](env/study-cli-tools.yml) (`samtools`, `bcftools`, `aardvark`, `rtg-tools`, `fgumi`, `ont-modkit`, etc.) and [env/study-clair3.yml](env/study-clair3.yml):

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
| [reproduce_study.sh](reproduce_study.sh) | Top-level strict-allowlist orchestrator (13 stages, exclusive `study_compute.lock`, `--lock-held` worker handoff, `--gcp-burst=off` default & `<= $50` cap) |
| [scripts/plane0_conveyor.py](scripts/plane0_conveyor.py) | Pure-stdlib Plane-0 streaming pod conveyor (`P0`–`P10b`), bounded disk (`<= 506 GiB`), `@SQ M5` validation |
| [scripts/calibrate_assay.py](scripts/calibrate_assay.py) | Pure-stdlib end-user assay calibrator (`2`–`5` BAMs, log-space Lentz Clopper-Pearson 95% CIs, `NOT CLSI EP17-A2 LoB/LoD95`) |
| [lib/engine_introspector.py](lib/engine_introspector.py) | Verifies `57` `CompatProfile` switches, `97` CLI flags across `7` groups, and built-in presets |
| [lib/resource_governor.py](lib/resource_governor.py) | Zero-spill sandbox enforcement, `flock` re-entrancy (`--lock-held`), `/proc/meminfo`-tiered compute slots, `CheckpointLedger` |
| [lib/cohort_stager.py](lib/cohort_stager.py) | Manifest-anchored `72`-cohort matrix loader, pod materialization, and `COMPLETED && HARVESTED` eviction guard |
| [lib/caller_arms.py](lib/caller_arms.py) | Command builders for `Arm A`, `Arm B1`, `B1_gateG`, `Arm B2`, `Arm SoC`, and `L0` multi-BAM invocations |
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
```

Optional GCP Spot burst (`--gcp-burst=soc` or `--gcp-burst=pods`) defaults strictly to `off` and rejects any non-`off` mode unless `--confirm-gcp-budget-usd` matches `^[0-9]+(\.[0-9]{1,2})?$` and is `<= 50` USD.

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
