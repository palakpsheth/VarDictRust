# Pre-v2.0.0 Clinical NGS Benchmark, Pileup RCA, Theoretical Max Clinical Ceiling, & Roadmap Study Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use `superpowers:subagent-driven-development` (sequential per-task SDD for code implementation Tasks 1–5 & 7, and **`SDD_MAX_WORKERS=5` parallel shard-isolated SDD workers** for cognitive/RCA waves in Task 6) or `superpowers:executing-plans` to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Execute a fully reproducible, fresh-checkout end-to-end clinical evaluation and **theoretical maximum performance ceiling study** of `VarDictRust` against **whatever `origin/main` HEAD is current at study execution time** (prior to cutting `v2.0.0`), acting as an experienced clinical NGS bioinformatician / novice VarDict user across all **12 `README.md` clinical and operational claims** (**36 globally unique, live-verified open-access public NGS datasets with published/consortium truth sets**, running **unmasked full `chr1..chr22` autosomes [plus `chrX`/`chrY`]** across every primary, admixture, and perturbation arm), producing:
1. Complete FDA/CLSI/AMP/CAP/GA4GH-standardized clinical metric suites (`TP`, `FP`, `TN`, `FN`, **`Sensitivity`/`Specificity`**, **`PPA`/`NPA`/`OPA`**, **`Youden's J Statistic (Youden's Index)`** [$J_{\text{site}}$, $J_{\text{cand}}$, optimal cutoff $\tau^*_J$, and cost/prevalence-weighted $J_w$], **`LR+`/`LR-`/`DOR`**, **`PPV`/`NPV`** including `1%/5%/15%` clinical prevalence adjustment, **`F0.5`/`F1`/`F2`**, **`Balanced Accuracy`**, **`MCC`**, **Cohen's $\kappa$**, **Decision-Curve `Net Benefit`**, **`FP/Mb`**, **GA4GH `Genotype Concordance` & `NRD`**, **`Ti/Tv` / `Het/Hom` / `Ins/Del`**, **Clinical `TMB` (`mut/Mb` bias & `10 mut/Mb` cutoff concordance)**, **`AUROC`/`pAUC`/`AUPRC` + DeLong's test + `Brier`/`ECE`**, **CLSI EP17-A2 `LoB`/`LoD95`/`LoQ`** vs physical Poisson molecule floors, **5 VAF × 5 GA4GH v3.5 strata**, and **Passing–Bablok / Bland–Altman `LoA` / Lin's CCC / `RMSE`**) across both **Novice Out-of-the-Box (`PASS`)** and **Calibrated Operating Points**;
2. Automated 300-DPI IGV-style read-pileup screenshots (`PNG`/`SVG` + interactive `igv-reports` HTML);
3. Deep 3-category root-cause analyses (`1`: `compat=off` wins over `compat=vardictjava`; `2`: `compat=off` regressions vs `compat=vardictjava`; `3`: `compat=off` residual `FP`/`FN` vs truth including multi-platform truth synthesis and somatic purity/ploidy/clonality);
4. **3-Tier Cumulative Theoretical Max Clinical Ceiling (`Ceiling C1` Single-BAM Engine $\subset$ `Ceiling C2` + Clinical Priors $\subset$ `Ceiling C3` + Multi-Platform Joint Intake vs Irreducible Physical/Biological Floor)** bounded by both a **5-fold Chromosome-CV Empirical Feature-Separability Bound (`AUROC`/`AUPRC`)** and a **Mechanistic Zero-Collateral Oracle Upper Bound**;
5. **Uncapped, automatically published per-mechanism GitHub issues** (ranked by Theoretical Ceiling $\Delta$) + umbrella-RFC evidence comments on `palakpsheth/VarDictRust`, an explicit **`v2.0.0` Go/No-Go & Pareto Roadmap Verdict**, and a comprehensive **`35–45` slide `16:9` `.pptx`/`.odp`/`.pdf` deck** (embedding `ROC`/`PR`, `LoD95`, `C1/C2/C3` ceiling waterfalls, 300-DPI pileups, and live GitHub issue links).

**Architecture:** Two-plane, future-`main`-agnostic pipeline executing **100% on `/mnt/media_backups`** (`STUDY_WORKTREE_DIR=/mnt/media_backups/VarDictRust-clinical-v2-study` and `STUDY_CACHE_DIR=/mnt/media_backups/vardictrust-clinical-v2-study-cache` — zero writes to `/` NVMe or `/mnt/plex*`) so active repository work and `git status` in `/mnt/media_backups/VarDictRust` remain **100% untouched**. Public datasets pre-stage offline **before compute starts** in **2 cohesive batches strictly within `/mnt/media_backups`'s `918 GiB` free space** (`<= 650 GiB` peak/batch, preserving `>= 250 GiB` free headroom for outputs and daily `04:10` host backups): **Batch A (`31/36` non-`HG008` cohorts, co-staging all `HG002` multi-platform chemistries)** and **Batch B (`5/36` ultra-deep `HG008` multi-platform cohorts)**. **Plane 1 (Unmasked Full-Autosome Sequential Chrom-by-Chrom Compute)** runs `chr1` $\to$ `chr22` (`+chrX/Y`) across every primary arm, admixture, flag sub-arm, and live full-autosome `-b bam1:bam2` multi-BAM pairing inside `system.slice` (`SYSSCOPE_MEM_MAX=10G SYSSCOPE_SWAP_MAX=1G bash harness/sysscope.sh`, escaping `user@1000.service` `systemd-oomd`) while retaining **unfiltered (`PASS` + non-`PASS` + all `STATUS`) query VCFs** and cross-platform `mpileup` vectors in `Parquet`. **Plane 2 (`SDD_MAX_WORKERS=5` Parallel SDD Shard Workers)** then renders 300-DPI pileups, runs AST-reflected `CompatProfile` ablations (`rust_ablator`), executes 3-category RCA + `C1/C2/C3` ceiling estimation, auto-posts uncapped per-mechanism GitHub issues, and compiles the `35–45` slide deck.

**Tech Stack:** Rust (`vardictrust` `origin/main` HEAD release binary + standalone `rust_ablator` linked to `vardictrust-core`), **unified `uv`-managed Python 3.13 `.venv`** (`uv venv --python 3.13` installing `pysam`, `truvari>=5.5`, `umi_tools`, `igv-reports`, `matplotlib`, `pillow`, `cairosvg`, `python-pptx`, `duckdb`, `pyarrow`, `scipy`, `scikit-learn`, `statsmodels`, `crispresso2`, `pytest`), C/Java bioinformatics CLIs (`g4-tools` reused read-only + isolated `$STUDY_CACHE_DIR/conda-cli` from `env/study-cli-tools.yml`: `samtools`, `bcftools`, `bedtools`, `bwa`, `minimap2`, `rtg-tools=3.13`, `fgbio`, `ucsc-liftover`), LibreOffice Headless (`/usr/bin/libreoffice --headless`) + `pdftoppm`, and `gh` CLI.

**Spec:** Self-contained in this plan artifact (`STUDY_PLAN.md`), grounded in [`AGENTS.md`](../../AGENTS.md) §§0–19, [`README.md`](../../README.md), [`ROADMAP.md`](../../ROADMAP.md), [`docs/migration.md`](../../docs/migration.md), [`docs/upstream-bugs.md`](../../docs/upstream-bugs.md), and [`.agents/skills/vardictrust-issue/SKILL.md`](../../.agents/skills/vardictrust-issue/SKILL.md).

---

## Locked Owner Decisions & `/grill-me` Design Tree Resolutions

> **IMPORTANT:**
> **Two-Stage Execution Contract (`Task 0` Now vs `Tasks 1–8` Pre-`v2.0.0` on the Draft PR Branch):**
> - **Immediate Action Upon Approval (`Task 0` ONLY — Stage Open Draft PR Branch):** Clicking **Proceed** on this plan executes **only `Task 0`**: creates external worktree `/mnt/media_backups/VarDictRust-clinical-v2-study` on branch `feat/clinical-v2-study` off `origin/main` (leaving `/mnt/media_backups/VarDictRust` 100% untouched), commits `benchmarks/clinical-v2-study/STUDY_PLAN.md` + registers `benchmarks/clinical-v2-study/*.md` in `zensical.toml` `not_in_nav`, passes `test_docs_ui.py` + `zensical build --clean --strict` + `pr_check.sh` + `gitleaks`, pushes `feat/clinical-v2-study`, opens an **open GitHub Draft Pull Request** (`gh pr create --draft`), and **stops cleanly**.
> - **Deferred Study Execution (`Tasks 1–8` — Run Sometime Before Cutting `v2.0.0` on `feat/clinical-v2-study`):** All future study implementation and execution happens directly on `feat/clinical-v2-study`, starting with `git fetch origin && git rebase origin/main` so `Tasks 1–8` evaluate whatever `origin/main` HEAD is latest at that time.
>
> **All 12 Locked Study & `/grill-me` Decisions (Owner-Confirmed 2026-11-28):**
> 1. **Parallel SDD Worker Cap (`SDD_MAX_WORKERS = 5`):** Plane-2 cognitive/RCA/visualization waves run at **`5` concurrent SDD subagents** (`Wave 1: C01–C05`, `Wave 2: C06–C10`, `Wave 3: C11–C12`), all using `Model: "inherit"` (`Gemini 4 Carbon (High)`).
> 2. **Disk Isolation & 2-Batch Offline Pre-Stage Strictly on `/mnt/media_backups` (`<= 650 GiB`/batch, `>= 250 GiB` Headroom):** Both `STUDY_WORKTREE_DIR` and `STUDY_CACHE_DIR` (`venv`, `conda-cli`, `TMPDIR`, staged alignments, `Parquet`/`DuckDB`, deliverables) reside **exclusively on `/mnt/media_backups`** (`918 GiB` free; `0` bytes staged on `/` or `/mnt/plex*`, reusing `/mnt/media_backups/VarDictRust/scratch/g4` read-only). Datasets pre-download completely offline before each batch runs: **Batch A (`31/36` non-`HG008` cohorts, `~580 GiB` in lossless `CRAM 3.1` for WGS + native `.bam` for WES/panels/RNA/`C12` twins + in-silico `SPP` admixtures)** runs to completion, evicts bulk Batch-A WGS CRAMs while keeping `Parquet`/mini-BAMs, and then **Batch B (`5/36` ultra-deep `145×–195×` `HG008` cohorts, `~630 GiB`)** pre-downloads offline and runs to completion—zero depth capping or dataset compromises.
> 3. **Unmasked Full Contigs Everywhere Without Circuit-Breakers (`--scope full-autosomes`):** Every genome-wide primary arm (`Arm A`, `Arm B1`, `Arm B2`), synthetic/SPP dilution, flag-perturbation sub-arm (`-t`, `-3`, `-u`/`-UN`, `--paired-strict`, tumor-only), and live `-b bam1:bam2` multi-BAM run executes across **unmasked full `chr1..chr22` autosomes (plus `chrX`/`chrY` where truth sets include sex chromosomes)** without centromere/BED calling masks or artificial wall-clock timeout skips (`~200–350+ h` runtime budget).
> 4. **Dual-Track Operating Points (Novice Out-of-the-Box `PASS` + Calibrated Operating Points):** Every cohort reports **both** (a) strict Novice Out-of-the-Box `FILTER=PASS` (`Threshold=None`, surfacing CLI UX traps such as `--preset wgs` `-f 0.05` dropping `<5%` somatic calls and germline `-f 0.01` + `canonical_vcf_gt` diploid `FP`s) and (b) **Calibrated Operating Points** (`rtg vcfeval` ROC-optimal `QUAL` + germline `AF >= 0.20` zygosity filter on `C01`/`C02`, and matched `--preset wgs -f 0.01 --vcf-af 0.01` somatic sub-arm on `C03`).
> 5. **3-Tier Cumulative Theoretical Max Clinical Ceiling (`C1` $\subset$ `C2` $\subset$ `C3`) vs Irreducible Floor:** Quantifies three cumulative improvement horizons—**`Ceiling C1`** (self-contained single-BAM/CRAM engine fixes), **`Ceiling C2`** (+ optional `--pon`/`gnomAD`/`--hotspot` clinical priors), and **`Ceiling C3`** (+ multi-platform/multi-chemistry joint intake)—explicitly separated from the **Irreducible Physical & Biological Floor** (`ALT_raw == 0` with zero clip/mate/`SA:Z` rescue signal, `DP_raw == 0` dropout, biological RNA–DNA divergence, passage drift, truth-set errors).
> 6. **Dual-Bound Tradeoff Modeling + `AUROC`/`pAUC`/`AUPRC` Curves:** Retains **unfiltered (`PASS` + non-`PASS` + all `STATUS`) query VCFs** in Plane-1 `Parquet` and computes **both** (a) a **5-Fold Chromosome-CV Empirical Separability Bound** (achievable sensitivity at matched/lower `FP/Mb` + full **`AUROC`**, low-FPR **`pAUC`**, and **`AUPRC`** curves) and (b) a **Mechanistic Zero-Collateral Oracle Upper Bound**.
> 7. **Full FDA/CLSI/AMP/CAP/GA4GH Clinical Metric Matrix, `Youden's J Statistic`, & Non-Circular `TN` Denominators:** Reports **`Sensitivity`/`Specificity`** on locked gold-standard truths (`NIST GIAB v4.2.1/v5.0q`, `FDA SEQC2 v1.2.1`, certified dPCR `HD776–780`/`HD829`) and **`PPA`/`NPA`/`OPA`** on draft/consensus/orthogonal comparators (`HG008 v0.4/V0.6`, `COLO829`, `CRISPR-DS`, `FiLT3r`, `CRISPECTOR`/`CRISPResso2`, `MAS-Seq`, `CRAM`); computes **`Youden's J Statistic (Youden's Index)`** where clinically non-degenerate ($J_{\text{site}}$ on `KnownNegatives`/`WT` panels, $J_{\text{cand}}$ + optimal cutoff $\tau^*_J$ on noisy candidate-pileup ROCs, and prevalence/cost-weighted $J_w$, guarding against naive `2.58 Gbp` unweighted $J_{\text{bp}}$), alongside **`LR+`/`LR-`/`DOR`**, **`F0.5`/`F1`/`F2`**, **`Balanced Accuracy`**, **`MCC`**, **Cohen's $\kappa$**, **McNemar's paired test**, **Decision-Curve `Net Benefit`**, **Bayes `1%/5%/15%` prevalence `PPV`/`NPV`**, **GA4GH `GT Concordance` & `NRD`**, **`Ti/Tv` / `Het/Hom` / `Ins/Del`**, and **Clinical `TMB` (`10 mut/Mb` immunotherapy cutoff concordance)**.
> 8. **CLSI EP17-A2 `LoB`/`LoD95`/`LoQ` (vs Poisson Floor), `5×5` VAF/GA4GH Strata, Passing–Bablok / Bland–Altman / CCC, & Expressed-RNA Conditioning:** Computes Blank **`LoB`**, probit **`LoD95`** (vs exact **Poisson molecule floor**), and **`LoQ` (`CV <= 20%`)** across titrations, stratifies metrics across **5 VAF bins × 5 GA4GH v3.5 strata**, computes **Passing–Bablok slope/intercept, Bland–Altman bias & 95% `LoA`, `RMSE`/`MAE`, Lin's CCC ($\rho_c$)**, **Brier/`ECE` calibration**, and **DeLong's paired `AUROC` test**, and evaluates `C10-V` across both All Exons and **Expressed Callable Exons (`RNA DP >= 10`, non-`REDIportal` `A>I`)**.
> 9. **Full-Autosome Multi-Platform `Ceiling C3` + Live Full-Autosome `vardictrust -b bam1:bam2`:** Persists cross-platform `mpileup`+VCF vectors across `chr1..22` on co-staged `HG002` (Batch A) and `HG008` (Batch B) cohorts for exact full-autosome `Ceiling C3` metrics/ROC, **and** runs live full-autosome `vardictrust -b bam1:bam2` to benchmark naive read pooling vs chemistry-weighted joint calling.
> 10. **Uncapped Auto-Published Per-Mechanism GitHub Issues, `v2.0.0` Go/No-Go Gates, & Comprehensive `35–45` Slide Deck:** Automatically posts **every distinct root-cause mechanism** as its own standalone GitHub issue (**zero artificial cap**, deduplicated by `<!-- vardictrust-clinical-v2-study-id: <slug> -->`, ranked by Theoretical Ceiling $\Delta$, plus cross-linked comments on open umbrella RFCs `#96`/`#160`), evaluates explicit **`v2.0.0` Go/No-Go & Pareto tiering gates**, and builds a **`35–45` slide** `.pptx`/`.odp`/`.pdf` deck.
> 11. **Strict Separation of New Functionalities/Parameters vs Specific Thresholds (`Existing-Param Thresholds` vs `New Functionality/Param` vs `New-Param Thresholds`):** Every RCA remediation, Theoretical Ceiling waterfall, auto-posted GitHub issue, and slide explicitly separates (a) **recalibrating scalar thresholds on *existing* parameters / `--preset` bundles** (`-f`, `-r`, `-q`, `-Q`, `-P`, `-m`, `--vcf-msi`, `--vcf-pval`, `--vcf-af`, `--vcf-gt-freq`, `QUAL` — zero new engine features!), (b) **parameter-free internal engine bugfixes** (`CompatProfile` / coordinate / alignment mechanics), and (c) **introducing net-new engine functionalities or CLI parameters** (`--orientation-bias*`, `--umi-tag/--duplex`, purity/ploidy `CCF`, `--pon`/`--hotspot`, chemistry-weighted `-b`), where the **threshold-free capability gain (`\Delta AUROC` / `\Delta AUPRC`)** is strictly decoupled from **selecting specific scalar threshold cutoffs** along that new or existing parameter's multi-cohort calibration curve.

> **WARNING:**
> **31.1 GiB Host Memory Safety (`systemd-oomd` Escape), `/mnt/media_backups` Headroom, & Media-Stack Minimal Floor:**
> Live host telemetry shows `MemTotal = 31.1 GiB`, `MemAvailable ~ 11.3 GiB`, `systemd-oomd` active on `user@1000.service`, `918 GiB` free on `/mnt/media_backups` (with daily `04:10` backup jobs writing `~6 GiB/day`), and Media Stack in `minimal` mode (`plex`, `jellyfin`, `audiobookshelf`, `cloudflared`, `cabo-wedding-*` running).
> 1. Heavy Plane-1 jobs wrap in `SYSSCOPE_MEM_MAX=10G SYSSCOPE_SWAP_MAX=1G bash harness/sysscope.sh` (`system.slice`; if an unmasked `Arm A` repeat sink hits `10 GiB` cgroup OOM exit `137`, `resource_governor.py` records `OOM_10G_CGROUP` cleanly in `Parquet` so subsequent arms/chromosomes proceed uninterrupted) + `harness/courtesy.sh` (`03:40–05:15` pause covering the `04:10` `/mnt/media_backups` daily backup window).
> 2. Preflight and per-batch guards enforce `MIN_FREE_MEDIA_BACKUPS_GB=250` on `/mnt/media_backups` and renew Media Stack `minimal` outage markers (`48h` rolling TTL; `never` calling `down`).
> 3. **Local `STAR` human genome indexing (`~32 GiB` RAM) is strictly banned** (`C10` uses GIAB pre-aligned mRNA BAMs).
> 4. **Plane 1 (Batch A + Batch B) completes 100% before Plane 2 spawns the `5` parallel SDD shard workers.**

---

## Approaches Considered (`brainstorming` Alignment)

| Approach | Summary | Tradeoffs | Verdict |
| :--- | :--- | :--- | :--- |
| **1. `/mnt/media_backups`-Isolated 2-Batch Pre-Stage + Unmasked Full-Autosome Compute + Dual-Bound `C1/C2/C3` Theoretical Ceiling + `5` Parallel SDD Shard Workers (Selected)** | Pre-stages Batch A (`31/36`, `~580 GiB` lossless CRAM 3.1 + native panel BAMs) and Batch B (`5/36` `HG008`, `~630 GiB`) strictly on `/mnt/media_backups`; runs unmasked full-autosome calling (`PASS` + unfiltered `Parquet` + cross-platform `mpileup` + live `-b bam1:bam2`); fans out `5` SDD shard workers for 300-DPI pileups, `CompatProfile` ablation, 3-category RCA, 5-fold CV `AUROC`/`AUPRC` & `LoD95` `C1/C2/C3` ceilings, uncapped per-mechanism GitHub issues, and a `35–45` slide deck. | Zero `/` NVMe or `/mnt/plex*` footprint; `>=250 GiB` `/mnt/media_backups` headroom; zero region/depth shortcuts; rigorous FDA/CLSI + ROC-constrained theoretical ceiling; works unchanged on any future `origin/main` head. | **ADOPTED** |
| **2. Single-Shot Raw `.bam` Pre-Download + Concurrent End-to-End SDD Workers** | Download all 36 raw `.bam` cohorts at once (`~3.8–4.5 TiB`) and run `STAR`/`bwa`/`vardictrust`/`vcfeval` across 5–10 parallel workers. | Overflows `918 GiB` `/mnt/media_backups` by `4.5×`, triggers `31 GiB` host OOM, and corrupts `.git/index.lock`. | **Rejected** |
| **3. Optimistic-Only Bucket-Flip Ceiling on Circular `FP`-Union `TN`s** | Estimate theoretical max solely via `TP + FN_fixable` and `TN_site = union(FPs)` without retaining unfiltered candidates or modeling collateral `FP`s. | Mathematically circular `Specificity` on discovery cohorts and ignores sensitivity–specificity tradeoffs when relaxing filters. | **Rejected** |

---

## Global Constraints

- **Zero Impact on Active Repo Work & Root/Plex Disks:** Execute exclusively inside `STUDY_WORKTREE_DIR=/mnt/media_backups/VarDictRust-clinical-v2-study` (`feat/clinical-v2-study`) and `STUDY_CACHE_DIR=/mnt/media_backups/vardictrust-clinical-v2-study-cache` (`TMPDIR="$STUDY_CACHE_DIR/tmp"`), keeping `>= 250 GiB` free on `/mnt/media_backups` and leaving `/mnt/media_backups/VarDictRust`, `/`, and `/mnt/plex*` untouched.
- **Future-`main` Generalization Invariant:** Zero hardcoded `vardictrust` version strings, commit SHAs, test counts, CLI flag counts, or `CompatProfile` switch counts (`38` vs `41+`). Always pass explicit `--compat=vardictjava` (`Arm A`) and `--compat=off` (`Arm B1`), reflect `CompatProfile` fields from `crates/vardictrust-core/src/config.rs` via `rust_ablator/build.rs`, probe `vardictrust --help` for newly landed `--preset hifi|ont` / `--umi-*` / `--orientation-bias*` / `--pon` / `--hotspot` flags (if any `C1`/`C2` feature has already landed on `origin/main`, credit it to Observed `Arm B2` and exclude it from remaining `GAP-*` automatically!), and handle `0`-row RCA categories gracefully.
- **Subagent Model & Concurrency Lock (`Max 5`):** Every `invoke_subagent` call **must** set `Model: "inherit"` (`Gemini 4 Carbon (High)`). Code-writing SDD tasks (`Tasks 1–6, 8`) run `1` implementer at a time; Plane-2 cognitive shard workers (`Task 7 Step 3`) run at **`SDD_MAX_WORKERS=5`** (`3` waves across `C01..C12`) and **never** run `git add` or `git commit`.
- **`uv`-Managed Python 3.13 + Isolated CLI Prefix:** Bootstrap all Python packages via `uv venv --python 3.13 "$STUDY_CACHE_DIR/venv"` + `uv pip install`; reuse `g4-tools` read-only and install extra C/Java CLIs (`minimap2`, `fgbio`, `liftOver`) into `$STUDY_CACHE_DIR/conda-cli`.
- **Git, Docs-Site & Provenance Hygiene (`AGENTS.md §§0, 0b, 0c, 18`):** Register `"benchmarks/clinical-v2-study/"` in `prepare_docs_site.py:EXCLUDED_DIRS` / `zensical.toml` `not_in_nav`, ignore binary `.pptx`/`.odp`/`.pdf`/`.png`/`.html`/`.vcf*` via `benchmarks/clinical-v2-study/.gitignore`, sanitize local paths in tracked `.tsv`/`.json` summaries, **ban `fixtures/micro/micro.bam` (`random.choice("ACGT")`) from all new tests**, and require live-verified open-access URLs + `Real-data provenance:` citations everywhere.

---

## Review Focus

1. **2-Batch `/mnt/media_backups`-Only Offline Pre-Stage & Co-Resident Multi-Platform Pairing:** Batch A (`31/36` non-`HG008` cohorts, `~580 GiB`) co-stages all `HG002` platforms (`AVITI`, `Revio HiFi`, `LngInsert`, `mRNA`, `WES`, plus read-only `scratch/g4` `2×250`), and Batch B (`5/36` `HG008` cohorts, `~630 GiB`) co-stages all `HG008` platforms (`BCM Illumina + p2/p13`, `NYGC`, `ONT`, `Ultima`, `Onso`, `NovaSeqX`), streaming WGS `.bam` downloads directly through `samtools view -C -T <ref.fa> -@ 4` (`CRAM 3.1`) while preserving native `.bam` for WES/panels/RNA/`C12` twins so peak usage never exceeds `650 GiB` on `/mnt/media_backups`.
2. **Unfiltered Candidate Retention & Dual-Track Operating Points (`caller_arms.py`, `confusion_eval.py`):** Emitting `--pass-only` in Plane 1 would destroy soft-filtered candidates needed for `AUROC`/`AUPRC` curves and `Ceiling C1/C2/C3` collateral-`FP` modeling. Every `vardictrust` invocation emits **all candidate rows** (never `--pass-only`), and `confusion_eval.py` evaluates (a) Novice Out-of-the-Box `PASS` (`Threshold=None`), (b) Calibrated Operating Points (`QUAL` ROC-optimal + germline `AF >= 0.20`; `--preset wgs -f 0.01` on `C03`), and (c) Unfiltered candidate `Parquet` tables (`PASS` + soft-filtered + all `STATUS`) for 5-fold chromosome-CV separability bounds.
3. **Non-Circular FDA/CLSI Clinical Metrics & Truth-Space Joins (`confusion_eval.py`, `ceiling_estimator.py`):** Replaces circular `FP`-union `TN_site` with arm-independent `KnownNegatives`/`WT` `Spec_site`/`NPA_site`, exact callable-base `FP/Mb` + `Spec_bp`/`NPA_bp`, noisy-pileup `TNR_cand` (`ALT_raw >= 1` negative loci), and prevalence-standardized `PPV`/`NPV` (`1%/5%/15%`), while joining recall transitions strictly on `vcfeval/tp-baseline.vcf.gz` so left-aligned indels (`#264`) are never double-counted.
4. **Non-Amplicon 0-Based BED `-z -c 1 -S 2 -E 3` & Modality Contracts (`C08` `truvari`, `C09` `-J`, `C10` `-i` + `REDIportal`, `C12` `0xD04`):** Preserves `-z -c 1 -S 2 -E 3` across all 0-based non-amplicon BEDs (and mini-BAM ablations; full unmasked contig BEDs `0..contig_len` on genome-wide runs), quarantines sizeless `Arm A` SVs before `truvari bench --sizemin 20 --sizemax -1 --dup-to-ins --typeignore`, runs scalar per-target `-J` with `##INFO=<ID=CRISPR,...>` header injection on `C09`, conditions `C10-V` on `RNA DP >= 10` & non-`REDIportal` `A>I` loci alongside unconditioned exons, and validates `0xD04` `depth > 0` `-p` retention on `C12`.
5. **Uncapped Per-Mechanism Idempotent GitHub Issue Auto-Posting:** Deduplicates strictly by root-cause mechanism ID (`<!-- vardictrust-clinical-v2-study-id: <slug> -->`) with **zero artificial cap**, ranking every standalone issue by empirical `Ceiling C1/C2/C3` $\Delta$ and cross-linking umbrella RFCs (`#96`/`#160`).

---

## 1. Hardware & Storage Budget, Future-`main` Generalization, & Two-Plane SDD Architecture

### 1.1 Measured Host & `/mnt/media_backups`-Only Operating Envelope

| Resource | Live Measured Host State | Hardened `/mnt/media_backups` Envelope | Enforcement Mechanism |
| :--- | :--- | :--- | :--- |
| **CPU** | `i7-13700H` (`14c / 20t`, AVX2) | Plane 1: `-th 8` (`<=100×` WGS/WES), `-th 4 --tile-size 500000` (`>120×` WGS / HiFi / ONT); Plane 2 ablator: `-th 1` | Explicit `-th` + `RAYON_NUM_THREADS` |
| **RAM & Cgroup** | `31.1 GiB` total, `~11.3 GiB` avail (`systemd-oomd` on `user@1000.service`) | **Single Global Compute Pool `<= 10 GiB`** inside `system.slice` (`MemoryMax=10G`, `MemorySwapMax=1G`, catching exit `137` per arm/chrom); `rtg` `RTG_MEM=2G -T 2`; `bwa -t 4 \| samtools sort -@ 2 -m 512M`; `minimap2 -I 2G -K 200M -t 4`; `fgbio -Xmx3g` | `harness/sysscope.sh` + `/dev/shm/vardictrust_v2_locks/` `flock` |
| **Disk (`/mnt/media_backups` ONLY)** | `918 GiB` free on `/mnt/media_backups` (`168 GiB` already in `scratch/g4`; `/` NVMe & `/mnt/plex*` off-limits) | **2-Batch Offline Pre-Stage:** Batch A `~580 GiB` (`31` cohorts) $\to$ compute $\to$ evict bulk Batch-A WGS CRAMs $\to$ Batch B `~630 GiB` (`5` `HG008` cohorts) $\to$ compute; persistent `Parquet` + mini-BAMs + deliverables `< 85 GiB` (`>= 250 GiB` free headroom at all times) | `MIN_FREE_MEDIA_BACKUPS_GB=250` guard + `TMPDIR="$STUDY_CACHE_DIR/tmp"` |
| **Unmasked Runtime & Resilience** | Unmasked full contigs across all primary, dilution, perturbation, & `-b b1:b2` arms (`~200–350+ h` Plane 1 + `~3 h` Plane 2) | Per-`(batch, dataset_id, arm_id, chrom)` atomic checkpoint + `03:40–05:15` pause (protecting `04:10` `/mnt/media_backups` daily backup) + `48h` Media-Stack `minimal` TTL renewal | `CheckpointLedger` (`flock` + `mkstemp` + `fsync`) |

### 1.2 Two-Plane Execution & Theoretical Ceiling Flow

```mermaid
flowchart TD
    subgraph Prep ["Phase 0–1: /mnt/media_backups Worktree, uv Python 3.13 Venv & Dynamic main Introspector"]
        WT["External Worktree (/mnt/media_backups/VarDictRust-clinical-v2-study)\n+ Cache (/mnt/media_backups/vardictrust-clinical-v2-study-cache)"] --> INTRO["engine_introspector.py + rust_ablator/build.rs:\nReflect CompatProfile Fields, Probe --preset/--umi/--pon/--help,\nDiff origin/main:README.md Claims, Query Live GitHub Issues/PRs"]
    end

    subgraph Plane1 ["Plane 1: 2-Batch Offline Pre-Stage -> Unmasked Full-Autosome Compute (sysscope.sh <=10 GiB)"]
        INTRO --> BA["Batch A Offline Pre-Stage (31/36 Non-HG008 Cohorts, ~580 GiB):\nLossless CRAM 3.1 WGS + Native Panel/WES/RNA/C12 BAMs + HG002 Co-Staged"]
        BA --> CA["Unmasked chr1..22 [+XY] Calling (No --pass-only, Zero Timeouts):\nArm A + Arm B1 + Arm B2 + Sub-Arms + Live Full-Autosome HG002 -b bam1:bam2"]
        CA --> EA["Evaluate Novice PASS + Calibrated Operating Points + Unfiltered Parquet\n+ Persist Cross-Platform mpileup/TNR_cand Vectors + Mini-BAMs -> Evict Bulk WGS CRAMs"]
        EA --> BB["Batch B Offline Pre-Stage (5/36 Ultra-Deep HG008 Cohorts, ~630 GiB):\nBCM 195x/169x + p2/p13, NYGC, ONT, Ultima, Onso, NovaSeqX Co-Staged"]
        BB --> CB["Unmasked chr1..22 [+X] Calling + Live Full-Autosome HG008 -b bam1:bam2\n-> Parquet + Cross-Platform Vectors + Mini-BAMs -> Evict Bulk WGS CRAMs"]
    end

    subgraph Plane2 ["Plane 2: SDD_MAX_WORKERS=5 Parallel Shard Subagents (3 Waves: C01..C05, C06..C10, C11..C12)"]
        CB --> W1["5 Parallel SDD Shard Workers (Model: inherit, No Git Commits)"]
        W1 --> VIZ["300-DPI IGV-Style Pileup PNGs/SVGs + Capped igv-reports HTML\n+ Dynamic N-Switch rust_ablator Attribution"]
        VIZ --> RCA["3-Category RCA (IMP-*, REG-*, GAP-*) + Dual-Bound C1/C2/C3 Ceiling:\n5-Fold Chrom-CV AUROC/pAUC/AUPRC + Probit LoD95 vs Poisson Floor + Oracle Bound"]
    end

    subgraph Synth ["Phase 4: Uncapped Per-Mechanism GitHub Issues, v2.0.0 Verdict & 35–45 Slide Deck"]
        RCA --> ISS["Cold-Tempdir Repro Check -> Auto-Post Uncapped Per-Mechanism Issues\n(Ranked by Ceiling Delta) + Umbrella RFC Comments -> Record Live URLs"]
        ISS --> DECK["Comprehensive 35–45 Slide 16:9 Deck (.pptx + LibreOffice .odp/.pdf)\nwith ROC/PR, LoD95, C1/C2/C3 Waterfalls, 300-DPI Pileups & v2.0.0 Go/No-Go Verdict"]
    end
```

---

## 2. Comprehensive `README.md` Clinical Claims Scan & 36 Globally Unique Public Datasets (`Batch A` + `Batch B`)

Every row uses a **globally unique sequencing library (`36/36`)**, **100% live-verified open-access HTTP/FTP/ENA URLs**, explicit FDA/CLSI regulatory metric class (**`Sens/Spec`** on locked gold-standard truth vs **`PPA/NPA`** on draft/consensus/orthogonal comparators), `/mnt/media_backups` offline pre-stage batch (`A` or `B`), and **unmasked full contigs (`chr1..22` [+`X/Y`])**:

| Claim ID & `README.md` Surface | Dataset ID & Batch | Cohort, Specimen & Release Recency | Platform, Ref & Regulatory Class | Verified Open-Access Alignment / Read Source | Verified Ground Truth, Strata & Evaluator | Unmasked Scope |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`C01` Germline WGS**<br>(`SimpleMode`, `--preset wgs`, SNV/Indel/MNV/CMRG, `-b b1:b2`, `-t`) | `C01-D1` (`Batch A`) | **GIAB `HG002`** Ashkenazi Son WGS (**2024-09 / 2026 T2T**) | Element AVITI `80×` (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../HG002_NA24385_son/Element_AVITI_20240920/HG002_Element-StdInsert_80x_GRCh38-GIABv3.{bam,bam.bai}` | **NIST GIAB `v5.0q` (`T2T-Q100`) `smvar` + `CMRG v1.00` + `chrXY v1.0` + GA4GH `v3.5` Strata** (`rtg vcfeval`) | **Unmasked `chr1..22,X,Y`** |
| | `C01-D2` (`Batch A`) | **GIAB `HG005`** Han Chinese Son WGS (**2024-09**) | Element AVITI `78×` (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../ChineseTrio/HG005_NA24631_son/Element_AVITI_20240920/HG005_Element-StdInsert_78x_GRCh38-GIABv3.{bam,bam.bai}` | **NIST GIAB `HG005 v4.2.1` + GA4GH `v3.5` (`MHC`/`HLA-*`)** (`rtg vcfeval`) | **Unmasked `chr1..22`** |
| | `C01-D3` (`Batch A`) | **GIAB `HG004`** Ashkenazi Mother WGS (**2023/2024**) | Illumina `2×250 bp` (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../AshkenazimTrio/HG004_NA24143_mother/NIST_Illumina_2x250bps/novoalign_bams/HG004.GRCh38.2x250.{bam,bai}` | **NIST GIAB `HG004 v4.2.1` + GA4GH `v3.5` TandemRepeats** (`rtg vcfeval`) | **Unmasked `chr1..22`** |
| **`C02` Germline WES / Capture**<br>(`SimpleMode`, `--preset wes`, `-3`) | `C02-D1` (`Batch A`) | **GIAB `HG002`** RNU + Extended WES (**2026-09**) | MGI DNBSEQ-G50 WES (`GRCh38_GIABv3`, **`Sens/Spec`**) | ENA `PRJDB37987` (`DRR792289` FASTQ $\to$ `bwa mem` native BAM) | **NIST `HG002 v5.0q` ∩ (`GRCh38_refseq_cds.bed.gz` ∪ GENCODE `snRNA`)** (`rtg vcfeval`) | **Full Extended WES** |
| | `C02-D2` (`Batch A`) | **GIAB `HG001` (`NA12878`)** Extended WES (**2026-09**) | MGI DNBSEQ-G50 WES (`GRCh38_GIABv3`, **`Sens/Spec`**) | ENA `PRJDB37987` (`DRR1045491` FASTQ $\to$ `bwa mem` native BAM) | **NIST `HG001 v4.2.1` GRCh38 ∩ `GRCh38_refseq_cds.bed.gz`** (`rtg vcfeval`) | **Full Extended WES** |
| | `C02-D3` (`Batch A`) | **GIAB `HG005`** Clinical WES (GRCh37 surface) | SureSelect V5 WES (`GRCh37`, **`Sens/Spec`**) | GIAB FTP `.../ChineseTrio/HG005_NA24631_son/OsloUniversityHospital_Exome/*.markDup.{bam,bai}` | **NIST `HG005 GRCh37 v4.2.1` ∩ `GRCh37` RefSeq CDS BED** (`rtg vcfeval`) | **Full WES (`1..22`)** |
| **`C03` Paired Somatic WGS**<br>(`SomaticMode`, `--preset wgs` [raw & `-f 0.01`], `--paired-strict`, Purity/Ploidy/LOH) | `C03-D1` (`Batch B`) | **Cancer GIAB `HG008-T / HG008-N-D`** PDAC + `p2`/`p13` Passages (**2026-10**) | NovaSeq `195×/169×` + `p2`/`p13` (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `data_somatic/HG008/` (`195×/169×` + `other_passages/BCM_ILMN-HG008Tp{2,13}_20250521/*.cram`) | **NIST `HG008-T v0.4` (`2026-10-06`) + `V0.6` Clonal BED + CNV `calls.bedpe`** (`rtg vcfeval`) | **Unmasked `chr1..22,X` (all arms & passages)** |
| | `C03-D2` (`Batch A`) | **FDA SEQC2 `HCC1395 / HCC1395BL`** WGS + `SPP` Purity Titration (`100%→5%`) | Illumina WGS `ploidy ~2.85` (`GRCh38.d1.vd1`, **`Sens/Spec` + `LoD95`**) | NCBI SEQC2 FTP `.../data/WGS/WGS_IL_{T,N}_1.bwa.dedup.{bam,bai}` (+ deterministic `50%/20%/10%/5%` unmasked CRAM admixtures) | **FDA SEQC2 `v1.2.1` HC sSNV + sINDEL** (`rtg vcfeval` + CLSI EP17-A2 `LoD95`) | **Unmasked `chr1..22,X` (`100%` + all `4` dilutions)** |
| | `C03-D3` (`Batch A`) | **Hartwig `COLO829T / COLO829R`** Melanoma WGS + `20%/10%` Admixtures | HiSeq X Ten WGS (`GRCh37`, **`PPA/NPA` + `LoD95`**) | ENA `PRJEB27698` (`ERR2752450` \| `ERR2752449` + unmasked `20%/10%` admixtures) | **NYGC `COLO-829` HC Somatic VCF** (lifted to `GRCh37` + `LoD95`) | **Unmasked `1..22,X,Y` (`100%` + dilutions)** |
| **`C04` Somatic WES, FFPE & Tumor-Only**<br>(`SomaticMode`, `--preset wes`, `-u`/`-UN`, Tumor-Only + `C2` `gnomAD`/PoN) | `C04-D1` (`Batch A`) | **FDA SEQC2 Fresh-Frozen `HCC1395 / HCC1395BL`** WES | SureSelect V6 `300×/100×` (`GRCh38.d1.vd1`, **`Sens/Spec`**) | `scratch/g4/seqc2/HCC1395{,BL}.bam` (fresh-clone FTP `.../WES/WES_IL_{T,N}_1.bwa.dedup.{bam,bai}`) | **FDA SEQC2 `v1.2.1` Exome HC Truth** (paired + tumor-only + `C2` `gnomAD`/PoN ceiling) | **Full WES (`chr1..22,X`)** |
| | `C04-D2` (`Batch A`) | **FDA SEQC2 `24h` FFPE-Damaged `HCC1395 / HCC1395BL`** WES | Illumina FFPE WES (`GRCh38.d1.vd1`, **`Sens/Spec`**) | NCBI SEQC2 FTP `.../data/FFX/FFX_IL_{T_24h_1,N_24h_2}.bwa.dedup.{bam,bai}` | **FDA SEQC2 `v1.2.1` Exome Truth** (`F1R2`/`F2R1` `C>T` `C1` ceiling & `-u` vs `-UN`) | **Full WES (`chr1..22,X`)** |
| | `C04-D3` (`Batch A`) | **SEQC2 Oncopanel Roche SeqCap EZ PanCancer (`ROC`)** (**2022**) | NovaSeq Capture (`GRCh38.d1.vd1`, **`Sens/Spec` + `Spec_site`**) | ENA `SRP295113` (`SRR13386727` `A` vs `SRR13386700` `B` native BAMs) | **Figshare `ROC_hg38.bed` + `KnownPositives` & `KnownNegatives` (`Spec_site` + `1/5/15% PPV/NPV`)** | **Full Panel (`chr1..22,X`)** |
| **`C05` PCR Amplicon Panels**<br>(`AmpliconMode` `-a 10:0.95`, `--preset amplicon`, `AMPBIAS`) | `C05-D1` (`Batch A`) | **SEQC2 Oncopanel Illumina PE Two-Primer Amplicon** (**2022**) | Illumina PE Amplicon (`GRCh38.d1.vd1`, **`Sens/Spec` + `Spec_site`**) | ENA `SRP295113` (`SRR13289946` / `SRR13289937` + `ilm_twoprimer_grch38.amp8.bed`) | **SEQC2 `KnownPositives` & `KnownNegatives`** (`Spec_site`, `FP/Mb`, single & paired) | **Full Panel** |
| | `C05-D2` (`Batch A`) | **SEQC2 Oncopanel Ion AmpliSeq S5 XL Homopolymer Panel** (**2022**) | Ion Torrent Amplicon (`GRCh38.d1.vd1`, **`Sens/Spec` + `Spec_site`**) | ENA `SRP295113` (`SRR13169349` / `SRR13169319` + `tfs_iontorrent_grch38.amp8.bed`) | **SEQC2 `KnownPositives` & `KnownNegatives`** (`#402` homopolymer + `C1` flow-indel ceiling) | **Full Panel** |
| | `C05-D3` (`Batch A`) | **FDA SEQC2 `HCC1395 / HCC1395BL` Oncology AmpliSeq** | AmpliSeq BAMs (`GRCh38.d1.vd1`, **`Sens/Spec`**) | NCBI SEQC2 FTP `.../AmpliSeq_bams/AmpliSeq.bwa.HCC1395{,BL}_1.{bam,bai}` (+ 8-col BED) | **FDA SEQC2 `v1.2.1` Truth ∩ AmpliSeq Insert BED** (`rtg vcfeval` + `1/5/15% PPV/NPV`) | **Full Panel** |
| **`C06` Single-Primer Extension (`-sp`)**<br>(`QIAseq V3` / `ArcherDX`, `--preset amplicon -sp`) | `C06-D1` (`Batch A`) | **SEQC2 QIAGEN `QIAseq V3` Solid-Tumor SPE Panel** (**2022**) | QIAseq V3 SPE (`GRCh38.d1.vd1`, **`Sens/Spec` + `Spec_site`**) | ENA `SRP295113` (`SRR13224707` / `SRR13224695` + `qiaseq_spe_grch38.amp8.bed`) | **SEQC2 `KnownPositives` & `KnownNegatives`** (`-sp` vs non-`-sp`, single & paired) | **Full Panel** |
| | `C06-D2` (`Batch A`) | **ArcherDX *VariantPlex Myeloid* SPE Titration on `HD829`** (**2025**) | ArcherDX SPE (`GRCh38.d1.vd1`, **`Sens/Spec` + `LoD95` + CCC**) | ENA `PRJNA1215026` (`SRR32106250` `1.56%`, `SRR32106251` `3.13%`, `SRR32106257` `6.25%` + 8-col SPE BED) | **Certified Horizon `HD829` Myeloid SNV/Indel/*FLT3*-ITD Truth** (`LoD95` + VAF Lin's CCC) | **Full Panel** |
| | `C06-D3` (`Batch A`) | **QIAGEN `QIAseq-DNA` UMI SPE on GIAB `NA12878`** | MiSeq QIAseq V3 UMI SPE (`GRCh38.d1.vd1`, **`Sens/Spec`**) | ENA `PRJNA481357` (`SRR7526730`, 23-bp R2 UMI trimmed + 8-col SPE BED) | **NIST GIAB `HG001 v4.2.1` ∩ SPE Insert BED** (raw vs UMI `C1` ceiling) | **Full Panel** |
| **`C07` Liquid-Biopsy ctDNA / MRD**<br>(`--preset ctdna`, `--adaptor`, `0.1%–5%` VAF, UMI/Duplex) | `C07-D1` (`Batch A`) | **Horizon `HD776–HD780` cfDNA Titration (`5%→0.1%` & `0% WT`)** | AVENIO ctDNA (`GRCh38.d1.vd1`, **`Sens/Spec` + `Spec_site` + `LoD95`**) | ENA `PRJNA663929` (`SRR12656960` `5%`, `...57` `1%`, `...47` `0.5%`, `...53` `0.1%`, `...62` `0% WT`) | **Certified `HD780` Truth & `0% WT` Blank (`LOB` + Probit `LoD95` vs Poisson Floor)** | **Full Panel (`5` levels)** |
| | `C07-D2` (`Batch A`) | **FDA SEQC2 ctDNA Low-VAF `Sample AC5`** + *BRCA2* Chimera (**2022**) | Deep SPE/Capture (`GRCh38.d1.vd1`, **`Sens/Spec` + `LoD95`**) | ENA `SRP295113` (`SRR13224675` `20% A + 80% C`) + `PolinaBevad` `brca2_adaptor` | **Figshare `13511829.v4` Dilution-Adjusted Truth & Adapter-Chimera `TN`** (`LoD95`) | **Full Panel** |
| | `C07-D3` (`Batch A`) | **UW CRISPR-DS Ultra-Deep *TP53* Duplex MRD** | MiSeq Duplex UMI (`GRCh38.d1.vd1`, **`PPA/NPA`**) | ENA `PRJNA412416` (`SRR6109255` `PF1` & `SRR6109253` `PF3`; raw vs `fgbio` Duplex) | **`CRISPR-DS` `p53_CAS9_CutSites.bed` + Duplex-Consensus Truth** (`C1` Duplex ceiling) | **Full *TP53* Locus** |
| **`C08` Structural Variants & *FLT3*-ITD**<br>(`<DEL>`, `<DUP>`, `<INV>`, `<INS>`, `-L`) | `C08-D1` (`Batch B`) | **Cancer GIAB `HG008-T / HG008-N` Somatic SV `V0.6`** (**2026-10**) | NYGC Illumina `161×/118×` WGS (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `.../HG008/Liss_lab/NYGC_Illumina-WGS_20231023/` (lossless `CRAM 3.1`) | **NIST `HG008 V0.6` `somatic-stvar_PASS.draftbenchmark.vcf.gz`** (`truvari bench`) | **Unmasked `chr1..22,X`** |
| | `C08-D2` (`Batch A`) | **UMCU / Hartwig `COLO829 / COLO829R` Somatic SV** (**2022**) | NovaSeq WGS (`GRCh37`, **`PPA/NPA`**) | ENA `PRJEB27698` (`ERR2820167` \| `ERR2820166` lossless `CRAM 3.1`) | **Valle-Inclan *Cell Genomics* 2022 `Zenodo 7515830` SV Truth** (`truvari bench`) | **Unmasked `1..22,X,Y`** |
| | `C08-D3` (`Batch A`) | **`FiLT3r` Clinical Adult AML *FLT3*-ITD Cohort** (`21–213 bp`, **2022**) | MiSeq AML Capture (`GRCh38.d1.vd1`, **`PPA/NPA` + `NPA_site` + CCC**) | ENA `PRJNA742684` (`SRR15006375`, `...76`, `...540` + WT `SRR15006386`) | **GitLab `filt3r` `genescan_sra_corrected.csv` ITD Lengths & Ratios** (`NPA_site` + Lin's CCC) | **Full Myeloid Panel** |
| **`C09` CRISPR Editing (`-J`, `-j`)**<br>(Scalar per-target `SimpleMode` `-R ... -J <cut1> -j <flank>`) | `C09-D1` (`Batch A`) | **`CRISPECTOR` Human CD34+ HSPC Cas9 Multiplex** (*RAG1/2/EMX1*) | MiSeq rhAmpSeq (`GRCh38.d1.vd1`, **`PPA/NPA` + `NPA_site` + CCC**) | ENA `PRJNA630002` (`SRR11670823`–`SRR11670829` Treated + matched WT) | **Amit et al. *Nat. Commun.* 2021 (`PMC8144550`) Truth + WT `NPA_site`** (edit-% RMSE/CCC) | **All On/Off-Target Sites** |
| | `C09-D2` (`Batch A`) | **`CRISPResso2` Human HEK293T Cas9 Reference Suite** | Illumina Amplicon (`GRCh38.d1.vd1`, **`PPA/NPA` + `NPA_site` + CCC**) | ENA `PRJNA316460` (`SRR3305543`–`SRR3305546` Treated + Untreated WT) | **Clement et al. 2019 Published Allele/Indel `%` + WT `NPA_site`** (edit-% RMSE/CCC) | **All Target Sites** |
| | `C09-D3` (`Batch A`) | **Human Cas9 DNA-Repair Indel Spectrum** (HEK293/HCT116/K562) | Cas9 Amplicons (`GRCh38.d1.vd1`, **`PPA/NPA` + `NPA_site` + CCC**) | ENA `PRJNA326019` (`SRR3696631` WT + 12 matched Cas9 target `SRR`s) | **van Overbeek et al. *Mol. Cell* 2016 Table S3 Indel `%` + WT `NPA_site`** (RMSE/CCC) | **All Enrolled Target Sites** |
| **`C10` RNA-Seq Splicing (`-i`) & cDNA**<br>(Pre-aligned GIAB mRNA BAMs; `C10-S` `-i` & `C10-V` cDNA) | `C10-D1` (`Batch A`) | **GIAB `HG002` (`GM24385`)** Pre-Aligned mRNA-Seq (**2024/2025**) | Illumina mRNA (`GRCh38_GIABv3`, **`PPA/NPA` + CCC**) | GIAB FTP `.../HG002_NA24385_son/Google_Illumina/mRNA/alignments/hg002_gm24385.mrna.grch38.{bam,bai}` | **MAS-Seq Pigeon Junctions (`C10-S`) + `HG002 v5.0q` Exonic DNA (`C10-V`: All vs `DP>=10` non-`REDIportal`)** | **Unmasked `chr1..22,X,Y`** |
| | `C10-D2` (`Batch A`) | **GIAB `HG004` (`GM24143`)** Pre-Aligned mRNA-Seq (**2024/2025**) | Illumina mRNA (`GRCh38_GIABv3`, **`PPA/NPA` + CCC**) | GIAB FTP `.../HG004_NA24143_mother/Google_Illumina/mRNA/alignments/hg004_gm24143.mrna.grch38.{bam,bai}` | **MAS-Seq Pigeon Junctions (`C10-S`) + `HG004 v4.2.1` Exonic DNA (`C10-V`: All vs `DP>=10` non-`REDIportal`)** | **Unmasked `chr1..22,X`** |
| | `C10-D3` (`Batch A`) | **GIAB `HG005` (`GM24631`)** Pre-Aligned mRNA-Seq (**2024/2025**) | Illumina mRNA (`GRCh38_GIABv3`, **`PPA/NPA` + CCC**) | GIAB FTP `.../HG005_NA24631_son/Google_Illumina/mRNA/alignments/hg005_gm24631.mrna.grch38.{bam,bai}` | **MAS-Seq Pigeon Junctions (`C10-S`) + `HG005 v4.2.1` Exonic DNA (`C10-V`: All vs `DP>=10` non-`REDIportal`)** | **Unmasked `chr1..22`** |
| **`C11` `=`/`X` CIGAR, Long-Read & Multi-Platform**<br>(`eqx_cigar_read_length`, `hifi`/`ont`, Live `-b b1:b2` & `Ceiling C3`) | `C11-D1` (`Batch A`) | **GIAB `HG002` PacBio Revio HiFi `48×`** (`=`/`X`, **2023-10**) | PacBio Revio HiFi (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.{bam,bai}` | **NIST `HG002 v5.0q` (`smvar` + `stvar`)** + live full-autosome `AVITI:HiFi` `-b` & `C3` fusion | **Unmasked `chr1..22,X,Y`** |
| | `C11-D2` (`Batch B`) | **Cancer GIAB `HG008-T / HG008-N` ONT R10.4.1 Dorado** (**2024**) | ONT R10.4.1 `63×/41×` (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `UCSC_ONT_20231003/HG008-T...63x...bam` \| `Northeastern_ONT-std_20240422/HG008-N-P...41x.bam` | **NIST `HG008 v0.4` Somatic Truth** + live full-autosome `Illumina:ONT` `-b` & `C3` fusion | **Unmasked `chr1..22,X`** |
| | `C11-D3` (`Batch B`) | **Cancer GIAB `HG008-T / HG008-N` Ultima `ppmSeq` + PacBio `Onso`** (**2024-10**) | Ultima UG100 + PacBio `Onso` (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `Ultima-ppmSeq-UG100-20241028/*.cram` + `PacBio_Onso_20240415/*.bam` | **NIST `HG008 v0.4`** + live full-autosome `Illumina:Ultima` / `Illumina:Onso` `-b` & `C3` fusion | **Unmasked `chr1..22,X`** |
| **`C12` Pileup QC (`-p`) & CRAM 3.0/3.1**<br>(`BAM == CRAM`, `#330`, `UB-1/2`, `.fa.gz`/`.bed.gz`) | `C12-D1` (`Batch B`) | **Cancer GIAB `HG008-N-D` NovaSeq X `145×`** CRAM Twin + `-p` (**2025-11**) | NovaSeq X BAM + CRAM (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `.../BCM_ILMN-WGS_20251124/HG008-N-D-9a_ILMN-NovaSeqX_145X_GRCh38-GIABv3.{bam,bai}` | **Bitwise `BAM == CRAM` + `samtools depth -G 0xD04 -Q 1` (`>0`) Retention (`#330`)** | **Multi-Autosome `chr1..22` Panel** |
| | `C12-D2` (`Batch A`) | **Platinum Genomes `NA12878` `35×`** CRAM Twin + `-p` Audit | PCR-Free BAM + CRAM (`GRCh38_GIABv3`, **`Sens/Spec`**) | GCS `.../platinum/bam/NA12878.GRCh38.haplotagged.35x.{bam,bam.bai}` | **`BAM == CRAM` + `UB-1`/`UB-2` Suppression + `NIST HG001 v4.2.1` Truth** | **Multi-Autosome `chr1..22` Panel** |
| | `C12-D3` (`Batch A`) | **GIAB `HG002` Element AVITI LngInsert `34×`** `CMRG` CRAM Twin + `-p` (**2024-09**) | AVITI Long-Insert BAM + CRAM (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../Element_AVITI_20240920/HG002_Element-LngInsert_34x_GRCh38-GIABv3.{bam,bam.bai}` | **`100%` Non-`N` `0xD04` Retention Across `273` `CMRG` Genes + Live `AVITI:LngInsert` `-b`** | **All `273` `CMRG` Genes (`chr1..22`)** |

---

## 3. Clinical Metrics (`Sens/Spec`, `PPA/NPA`, `PPV/NPV`, `LoD95`, `ROC/PR`), 3-Category RCA, & Theoretical Max Ceiling Math

### 3.1 FDA/CLSI Clinical Metric Matrix & Non-Circular Negative Denominators

1. **Modality-Matched Regulatory Nomenclature (FDA CDRH 2018 / AMP / CLSI EP12-A2):**
   - Cohorts with locked consortium/reference-material truth (`NIST GIAB v4.2.1/v5.0q`, `FDA SEQC2 v1.2.1`, `SEQC2 Oncopanel`, certified dPCR `HD829`/`HD776–780`) report **`Sensitivity` (`Recall`)** and **`Specificity`**.
   - Cohorts with draft, multi-caller consensus, or orthogonal-assay comparators (`HG008 v0.4/V0.6`, `COLO829`, `CRISPR-DS`, `FiLT3r`, `CRISPECTOR`/`CRISPResso2`/`van Overbeek`, `MAS-Seq` & RNA-vs-DNA, `CRAM`/`samtools`) report **`PPA` (Positive Percent Agreement)** and **`NPA` (Negative Percent Agreement)**.
2. **Three Non-Circular Negative (`TN`) Denominators (Eliminating Comparator-Dependent Bias):**
   - **Arm-Independent Locus `Spec_site` / `NPA_site`:** Evaluated **strictly** on pre-specified negative sites (`SEQC2 KnownNegatives` in `C04-D3`, `C05-D1..D2`, `C06-D1`; `0% WT` cfDNA `HD776–780` in `C07-D1`; untreated `WT` controls in `C08-D3` & `C09-D1..D3`):
     $$\text{Spec}_{\text{site}} \text{ (or NPA}_{\text{site}}\text{)} = \frac{TN_{\text{known-neg}}}{TN_{\text{known-neg}} + FP_{\text{known-neg}}}$$
   - **Callable-Base `FP/Mb` & `Spec_bp` / `NPA_bp`:** Evaluated across `|eval.bed|` minus truth-variant footprint on all discovery WGS/WES/RNA/SV cohorts:
     $$\text{FP/Mb} = \frac{FP \times 10^6}{|\text{eval.bed}|_{\text{bp}}}, \qquad \text{Spec}_{\text{bp}} \text{ (or NPA}_{\text{bp}}\text{)} = \frac{TN_{\text{bp}}}{TN_{\text{bp}} + FP}$$
   - **Noisy Candidate-Pileup `Spec_cand` / `NPA_cand` (`TNR_cand` for `AUROC`):** Evaluated across all callable sites inside `eval.bed` with $\ge 1$ non-reference read (`ALT_raw >= 1` via `samtools mpileup` / unfiltered query pileup, $N_{\text{cand}} \sim 10^7$ per WGS) that are negative in truth:
     $$\text{TNR}_{\text{cand}} = \frac{TN_{\text{cand}}}{TN_{\text{cand}} + FP}$$
3. **`Youden's J Statistic (Youden's Index)` — Exact Clinical Appropriateness Rules & Weighted Formulation:**
   - **Definition:** $J = \text{Sens} + \text{Spec} - 1 = \text{TPR} - \text{FPR} \in [-1, 1]$ (and $J_{\text{agr}} = \text{PPA} + \text{NPA} - 1$), geometrically equal to the maximum vertical distance from the `ROC` diagonal (Two-Sample Kolmogorov–Smirnov `KS` statistic).
   - **Where Unweighted $J$ Is Reported as Primary:**
     1. **Targeted Negative-Control Panels ($J_{\text{site}}$):** Computed on all cohorts with arm-independent `KnownNegatives` or `WT` blank controls (`C04-D3`, `C05-D1..D2`, `C06-D1`, `C07-D1`, `C08-D3`, `C09-D1..D3`), where $J_{\text{site}} = \text{Sens} + \text{Spec}_{\text{site}} - 1$ (or $\text{PPA} + \text{NPA}_{\text{site}} - 1$) weights missed drivers and false-positive hotspot calls symmetrically.
     2. **Candidate-Pileup ROC Discrimination ($J_{\text{cand}}(\tau)$ & Optimal Cutoff $\tau^*_J$):** Computed over noisy candidate loci (`ALT_raw >= 1`) across all 36 cohorts ($J_{\text{cand}}(\tau) = \text{TPR}(\tau) + \text{TNR}_{\text{cand}}(\tau) - 1$, reporting $\max_\tau J_{\text{cand}}(\tau)$ alongside `F1`-optimal cutoffs).
   - **Degeneracy Guard & Prevalence/Cost-Weighted Youden's Index ($J_w$):** Across `2.58 Gbp` callable WGS bases, $\text{Spec}_{\text{bp}} \approx 0.99999$ collapses unweighted $J_{\text{bp}} \approx \text{Sens}$ (ignoring `>10,000` FPs). Unweighted $J_{\text{bp}}$ is therefore **never** used to select WGS thresholds; instead, clinical threshold optimization reports **Cost/Prevalence-Weighted Youden's Index** (Perkins & Schisterman 2006 / CLSI EP24-A2):
     $$J_w(\tau) = 2\bigl(w\cdot\text{Sens}(\tau) + (1 - w)\cdot\text{Spec}(\tau)\bigr) - 1, \qquad w = \frac{\pi}{\pi + (c_{\text{FP}}/c_{\text{FN}})(1 - \pi)}$$
4. **Full Clinical Diagnostic, Predictive, & Decision-Utility Suite (CLSI EP12-A2 / CAP / AMP):**
   - **Likelihood Ratios & Odds:** Positive Likelihood Ratio $\text{LR}^+ = \text{Sens}/(1 - \text{Spec})$, Negative Likelihood Ratio $\text{LR}^- = (1 - \text{Sens})/\text{Spec}$, and Diagnostic Odds Ratio $\text{DOR} = \text{LR}^+/\text{LR}^-$ (computed on `Spec_site` and `TNR_cand` with Haldane–Anscombe $+0.5$ zero-cell continuity correction and Katz/Woolf log-method 95% CIs).
   - **Predictive Values & F-Beta Family:** Empirical `PPV`, `NPV`, **Bayes prevalence-standardized `PPV(\pi)` and `NPV(\pi)`** at $\pi \in \{0.01, 0.05, 0.15\}$:
     $$\text{PPV}(\pi) = \frac{\text{Sens}\cdot\pi}{\text{Sens}\cdot\pi + (1 - \text{Spec})\cdot(1 - \pi)}, \qquad \text{NPV}(\pi) = \frac{\text{Spec}\cdot(1 - \pi)}{(1 - \text{Sens})\cdot\pi + \text{Spec}\cdot(1 - \pi)}$$
     plus $F_1$, **Screening Recall-Weighted $F_2$** ($\beta = 2$, MRD/rule-out), **Confirmatory Therapy-Selection $F_{0.5}$** ($\beta = 0.5$, rule-in), **Balanced Accuracy** $\text{BA} = (J + 1)/2$, **Fowlkes–Mallows Index** $\text{FM} = \sqrt{\text{PPV}\cdot\text{Sens}}$, **`MCC`**, **Overall Percent Agreement (`OPA`)**, **Cohen's $\kappa$**, and **Vickers–Elkin Decision-Curve Net Benefit** $\text{NB}(p_t) = \frac{TP}{N} - \frac{FP}{N}\frac{p_t}{1 - p_t}$ across clinical action thresholds $p_t \in [0.01, 0.25]$.
   - **Paired Statistical Inference & Uncertainty:** Exact Wilson / Clopper–Pearson 95% CIs on proportions, **McNemar's Exact Paired Test** ($p$-value + discordant odds ratio) for `Arm A` vs `Arm B1` and `Observed` vs `Ceiling`, **DeLong's Non-Parametric Paired Test** (plus 1,000× chromosome-block bootstrap 95% CIs) on $\Delta\text{AUROC}$ / $\Delta\text{AUPRC}$, and probabilistic **Brier Score** + **Expected Calibration Error (`ECE`)** on calibrated variant probabilities.
5. **GA4GH Genomic QC Biomarkers, Clinical `TMB` Concordance, `LoB`/`LoD95`/`LoQ`, & Quantitative Agreement:**
   - **Germline Diploid Zygosity & Callset QC (GA4GH Krusche et al. 2019):** **Genotype Concordance (`GT_Conc`)**, **Non-Reference Discrepancy Rate (`NRD`)** (separating `Het <-> HomAlt` errors from site misses), **Transition/Transversion Ratio (`Ti/Tv`)** (flagging FFPE `C>T` / 8-oxoG `G>T` skew), **`Het/Hom` Ratio**, and **Indel `Ins/Del` Ratio**.
   - **Clinical Oncology Biomarker Concordance (`TMB` & *FLT3*-ITD Risk Tiering):** On somatic WGS/WES/panels (`C03`, `C04`, `C05`, `C06`), compute coding/panel **Tumor Mutational Burden (`TMB`, somatic `PASS` mut/Mb)** error ($\Delta\text{TMB} = \text{TMB}_{\text{called}} - \text{TMB}_{\text{truth}}$) and misclassification at the **FDA `10 mut/Mb` immunotherapy biomarker cutoff** (critical for FFPE `C04-D2` and Tumor-Only `C04-D1`); on `C08-D3`, evaluate **ELN AML `0.50` *FLT3*-ITD allelic-ratio risk-stratum concordance**.
   - **Dual-Track Operating Points & `5×5` Stratifications:** Track 1 (`Novice PASS` `Threshold=None`) + Track 2 (`Calibrated`: ROC-optimal `QUAL` via $J_{\text{cand}}$/$J_w$/$F_1$ + germline `AF >= 0.20`; somatic `--preset wgs -f 0.01`), stratified across `<0.5%`, `0.5–1%`, `1–5%`, `5–20%`, `>=20%` VAF × `{All, RefSeq CDS, CMRG, Homopolymer>=7bp & TandemRepeats, SegDup & MHC}`.
   - **CLSI EP17-A2 / EP06 Analytical Triad (`LoB`, `LoD95`, `LoQ`) vs Physical Poisson Floor:** Measure **Limit of Blank (`LoB`)** on `0% WT` / untreated `WT` blanks (`C07-D1`, `C08-D3`, `C09`), probit **`LoD95` (+ 95% fiducial CIs)** across all 5 titration cohorts vs the physical molecule-sampling bound:
     $$\text{LoD}_{95,\text{physical}}(DP_{\text{dedup}}) = \inf\!\left\{f \in (0,1) : 1 - \sum_{k=0}^{k_{\min}(\text{LoB})-1} \frac{(DP_{\text{dedup}} f)^k e^{-DP_{\text{dedup}} f}}{k!} \ge 0.95\right\}$$
     and **Limit of Quantitation (`LoQ` at `CV <= 20%`)**.
   - **Quantitative Linearity, Agreement, & Expressed-RNA Conditioning:** Compute **Passing–Bablok / Deming regression slope & intercept**, $R^2$, **Bland–Altman mean bias & 95% Limits of Agreement (`LoA`)**, `RMSE`, `MAE`, and **Lin's CCC ($\rho_c$)** across VAF, *FLT3*-ITD ratio (`C08-D3`), Cas9 edit `%` (`C09`), and splice junction counts (`C10-S`); report `C10-V` across both **All Exons** and **Expressed Callable Exons (`RNA DP >= 10`, excluding `REDIportal` `ADAR` `A>I` sites)**.

### 3.2 3-Tier Cumulative Theoretical Max Clinical Ceiling (`C1`, `C2`, `C3`) & Dual-Bound Tradeoff Math

Every discordant and truth locus across all 36 cohorts is assigned to its exact theoretical ceiling tier and bounded by two complementary statistical estimators:

1. **Three Cumulative Improvement Horizons vs Irreducible Floor:**
   - **`Ceiling C1` (Self-Contained Single-BAM/CRAM Engine):** Resolves all `REG-*` regressions + all single-BAM algorithmic gaps where the input alignment carries physical variant/artifact evidence: `WFA2`/haplotype local realignment & cis/trans phasing (`#363`), soft-clip/`SA:Z` split-read SV chaining, calibrated homopolymer/MSI (`#62`/`#381`) & flow/long-read indel models (`--preset hifi|ont`), `F1R2`/`F2R1` Beta-Binomial orientation-bias filtering (`C>T` FFPE / `G>T` 8-oxoG), somatic purity/ploidy/CNV log-odds (`CCF`), streaming UMI/duplex consensus (`--umi-tag RX --duplex`), and germline `AF`/zygosity calibration.
   - **`Ceiling C2` (`C1` + External Clinical Priors):** Adds `--pon` (Panel-of-Normals), `--germline-resource` (`gnomAD` population AF), and `--hotspot` (`COSMIC`/ClinVar prior log-odds) where clinically applicable (`C04` Tumor-Only somatic calling, `C06`/`C07` targeted/ctDNA MRD).
   - **`Ceiling C3` (`C2` + Multi-Platform / Multi-Chemistry Joint Intake):** Cross-chemistry (`Illumina + AVITI + Ultima + Onso + HiFi + ONT`) and cross-ome (`DNA + mRNA`) joint evidence across full autosomes (`HG002` in Batch A; `HG008` in Batch B), rescuing single-platform `MAPQ=0` dark regions (`CMRG`/segdups) via HiFi/ONT/LngInsert reads while vetoing platform-specific homopolymer/systematic errors via AVITI/Illumina/Onso orthogonality—directly benchmarked against VarDictRust's existing naive read-level `-b bam1:bam2` pooling!
   - **Irreducible Physical & Biological Floor (Unfixable by Any Variant Caller on Given Data):** Zero variant molecules (`ALT_raw == 0` with zero soft-clip/mate/`SA:Z` signal in single BAM for `C1`/`C2`, or across all BAMs for `C3`), `DP_raw == 0` capture/expression dropout, biological RNA–DNA divergence (`C10-V` unexpressed genes, monoallelic imprinting/ASE, `REDIportal` `A>I` RNA editing; `C03-D1` `p2/p13` passage drift), and verified truth-set curation artifacts.

2. **Dual-Bound Counterfactual Sensitivity–Specificity Estimators (`ceiling_estimator.py`):**
   - **Estimator 1 — Empirical Feature-Separability Bound (Constrained 5-Fold Chromosome-Grouped CV + `AUROC`/`pAUC`/`AUPRC` Curves):**
     - Trains out-of-fold (`GroupKFold` grouped by chromosome so zero LD/haplotype/tile leakage occurs!) regularized gradient-boosted decision trees + L2-penalized logistic/isotonic models over the **complete unfiltered candidate + rescued-FN pool** (`PASS` + non-`PASS` + all somatic `STATUS` + local-assembly/clip-rescued candidates + `TNR_cand` background), stratified by feature set:
       - $\mathcal{X}_{C1}$: single-BAM VCF + forensic covariates (`AF`, `VD`, `DP`, `QMEAN`, `MQ`, `PMEAN`, `NM`, `MSI`, `MSILEN`, `SHIFT3`, `SBF`, `SSF`, `F1R2_alt`, `F2R1_alt`, `SA_tag_count`, `sclip_consensus_len`, `UMI_duplex_support`, `CCF_expected_ratio`).
       - $\mathcal{X}_{C2} = \mathcal{X}_{C1} \cup \{\text{gnomAD-AF}, \text{PoN-hit}, \text{COSMIC-hotspot}\}$.
       - $\mathcal{X}_{C3} = \mathcal{X}_{C2} \cup \{\text{cross-platform-VD-DP-MQ-homopolymer-vectors}\}$.
     - Outputs full **`ROC` (`TPR` vs `1 - TNR_cand` and `TPR` vs `FP/Mb`)**, **`AUROC`**, **clinical low-FPR partial `pAUC` (`FP/Mb <= 1.0`)**, **`Precision–Recall` (`AUPRC`) curves**, and **Constrained Ceiling `Sens/PPA`** evaluated at $\text{FP/Mb} \le \text{FP/Mb}(\text{Arm B1})$ (and at clinical targets `FP/Mb <= {0.1, 0.5, 1.0}`).
   - **Estimator 2 — Mechanistic Zero-Collateral Oracle Upper Bound:**
     - Deterministic upper envelope assuming ideal surgical implementation of all mechanistically fixable `REG-*` and `GAP-*` buckets (`TP_oracle(Ck) = TP + FN_fixable(<=Ck)`, `FP_oracle(Ck) = FP - FP_fixable(<=Ck)`), bounding true achievable `v2.0+` performance inside `[Empirical Separability Bound, Mechanistic Oracle Bound]`.

### 3.3 Orthogonal Remediation Decomposition: New Functionalities/Parameters vs Specific Parameter Thresholds

To prevent conflating **missing engine capabilities** with **suboptimal scalar cutoffs**, every classified `REG-*` and `GAP-*` finding, ceiling step, GitHub issue, and slide enforces a 4-way remediation split:

| Remediation Class | What Changes in `VarDictRust` | How Gain Is Quantified (De-Confounded) | GitHub Issue Routing |
| :--- | :--- | :--- | :--- |
| **`REM-1: Existing-Param / Preset Threshold Recalibration`** | **Zero new engine features or flags:** tunes scalar cutoffs on *already-shipped* parameters (`-f`/`--vcf-af`, `-r`/`--vcf-min-vd`, `-q`/`--vcf-qmean`, `-Q`/`--vcf-mapq`, `-P`/`--vcf-pmean`, `-m`/`--vcf-max-nm`, `--vcf-msi`, `--vcf-pval`, `--vcf-gt-freq`, `--vcf-cluster-dist`, `-a`, `-L`, `QUAL`, or `--preset wgs\|wes\|amplicon\|ctdna` defaults). | $\Delta_{\text{thresh-existing}}$: movement **along the existing feature space's ROC/PR curve** ($\Delta\text{AUROC} = 0$, large $\Delta\text{Sens}/\text{Spec}/J/J_w/F_1/\text{PPV}$), reported as a multi-cohort threshold sensitivity sweep table. | Standalone `[existing-param-threshold]` / `[preset-calibration]` issue (never mixed into new-feature RFCs). |
| **`REM-2: Parameter-Free Engine Mechanic / Bugfix`** | Deterministic internal fix in `vardictrust-core` requiring **zero user-tunable thresholds** (e.g., `CompatProfile` schema/CIGAR/left-alignment/split-allele reconciliation, `SA:Z` breakpoint linking, `--eqx` length handling). | $\Delta_{\text{bugfix}}$: discrete point-jump in `(TPR, FPR)` with zero threshold degrees of freedom. | Standalone `[engine-bugfix]` / `[compat-regression]` issue. |
| **`REM-3A: Net-New Functionality / Parameter (Capability Surface)`** | Adds a **genuinely new signal, statistical model, or input parameter** not present in current `VarDictRust` (e.g., `F1R2`/`F2R1` Beta-Binomial statistic, `--umi-tag RX --duplex` consensus, somatic `--tumor-purity`/`--tumor-ploidy` `CCF` log-odds, `--pon`/`--germline-resource`/`--hotspot`, chemistry-weighted `-b` error model, `WFA2` haplotype realigner). | $\Delta_{\text{new-func-ROC}}$: **threshold-independent outward shift of the entire ROC/PR frontier** ($\Delta\text{AUROC}$, $\Delta\text{pAUC}$, $\Delta\text{AUPRC}$ via DeLong's paired test), proving new information content before any cutoff is picked! | Standalone `[new-functionality]` / `[new-param]` issue (**Section A: Capability & Mathematical Statistic**). |
| **`REM-3B: Specific Operating Thresholds on New (or Coupled Existing) Params`** | Selects concrete scalar threshold(s) / default preset values on a newly proposed parameter (`e.g., orientation bias p-cutoff`, `min duplex family depth`, `max gnomAD AF`, `WFA2 score margin`). | $\Delta_{\text{thresh-new}}$: full threshold-sweep sensitivity table (`Sens`/`PPA`, `Spec`/`NPA`, `Youden's J` / $J_w$, `PPV`/`NPV`, `FP/Mb`, `LoD95`) across candidate cutoffs, separating **recommended `--preset` defaults** from **tunable CLI overrides**. | Documented in **Section B: Empirical Threshold Calibration Table** of the corresponding `[new-param]` issue (or separate calibration issue if tuning across modalities). |

---

## 4. Proposed Changes (Inside External Worktree `/mnt/media_backups/VarDictRust-clinical-v2-study`)

### Docs-Site & Git Hygiene Guard
#### [MODIFY] [prepare_docs_site.py](../../harness/prepare_docs_site.py) & [test_docs_ui.py](../../harness/tests/test_docs_ui.py) & [zensical.toml](../../zensical.toml)
Register `"benchmarks/clinical-v2-study/"` in `EXCLUDED_DIRS` / `not_in_nav` in the study worktree so `.githooks/pre-commit`, `.githooks/pre-push` (`zensical build --clean --strict`), and `test_docs_ui.py` stay 100% green.

---

### Study Infrastructure, `/mnt/media_backups` 2-Batch Pre-Stager, Ablator, Ceiling Engine & Deliverables (`benchmarks/clinical-v2-study/`)
#### [NEW] `benchmarks/clinical-v2-study/.gitignore`
Excludes binary/transient outputs (`*.pptx`, `*.odp`, `*.pdf`, `*.png`, `*.svg`, `*.html`, `*.bam*`, `*.cram*`, `*.vcf*`, `*.var*`, `*.parquet`, `*.duckdb*`, `rust_ablator/target/`), routing heavy artifacts to `/mnt/media_backups/vardictrust-clinical-v2-study-cache` while tracking compact `.tsv`/`.json` summaries (`summary_36_datasets.tsv`, `theoretical_ceiling_matrix.tsv`, `lod95_probit_summary.tsv`, `roc_pr_auc_summary.tsv`, `v200_go_nogo_verdict.json`, `published_github_issues.tsv`, `SHA256SUMS.tsv`).
#### [NEW] `benchmarks/clinical-v2-study/requirements.txt` & `benchmarks/clinical-v2-study/env/study-cli-tools.yml`
Pinned `uv` Python 3.13 packages (`pysam`, `truvari>=5.5`, `umi_tools`, `igv-reports`, `matplotlib`, `pillow`, `cairosvg`, `python-pptx`, `duckdb`, `pyarrow`, `scipy`, `scikit-learn`, `statsmodels`, `crispresso2`, `pytest`) + C/Java CLI recipe (`samtools`, `bcftools`, `bedtools`, `bwa`, `minimap2`, `rtg-tools=3.13`, `fgbio`, `ucsc-liftover`).
#### [NEW] `benchmarks/clinical-v2-study/rust_ablator/{Cargo.toml, build.rs, src/main.rs}`
Standalone Cargo binary reflecting `CompatProfile` boolean fields from `origin/main:crates/vardictrust-core/src/config.rs` at compile time (`only_<field>`, `without_<field>`, closure masks).
#### [NEW] `benchmarks/clinical-v2-study/config/{claims_36_matrix.tsv, rca_taxonomy.json}`
36-cohort registry (`batch={A,B}`, `regulatory_metric_class={SENS_SPEC,PPA_NPA}`, `scope_default="full-autosomes"`, unmasked contigs) and `IMP-*`/`REG-*`/`GAP-*` taxonomy mapped to `ceiling_tier={C1,C2,C3,FLOOR}`.
#### [NEW] `benchmarks/clinical-v2-study/lib/{engine_introspector.py, resource_governor.py, cohort_stager.py, caller_arms.py, confusion_eval.py, forensics_extractor.py, render_pileup.py, rca_classifier.py, ceiling_estimator.py, multiplatform_prototype.py, run_claim_shard.py, issue_generator.py, build_slide_deck.py}`
Modular Python 3.13 pipeline implementing `/mnt/media_backups`-isolated 2-batch offline pre-staging, unmasked full-autosome calling (retaining unfiltered VCFs + live `-b bam1:bam2`), FDA/CLSI metrics + `LoD95` + quantitative CCC/RMSE, 300-DPI pileups, `CompatProfile` ablations, 5-fold chrom-CV `C1/C2/C3` ceiling + `AUROC`/`pAUC`/`AUPRC` curves, uncapped per-mechanism GitHub issue auto-posting, `v2.0.0` Go/No-Go verdict, and the `35–45` slide `.pptx`/`.odp`/`.pdf` deck.
#### [NEW] `benchmarks/clinical-v2-study/reproduce_study.sh` & `benchmarks/clinical-v2-study/README.md` & `benchmarks/clinical-v2-study/tests/test_*.py`
Turnkey orchestrator (`--bootstrap`, `--stage prefetch --batch {A,B}`, `--stage compute --batch {A,B}`, `--stage rca`, `--stage publish-issues`, `--stage slides`, `--verify-only`) + Red-Green TDD pytest suites strictly on real git-tracked `VarDictJava` integration BAMs (`0` synthetic `fixtures/micro/` reads).

---

## 5. Task-by-Task SDD Implementation Plan

### Task 0 (IMMEDIATE ACTION ON APPROVAL — STOP AFTER THIS TASK): Stage Study Plan as Open Draft PR Branch (`feat/clinical-v2-study`)

**Files (in isolated external worktree `/mnt/media_backups/VarDictRust-clinical-v2-study`):**
- Modify: `zensical.toml` (append `benchmarks/clinical-v2-study/*.md` to `not_in_nav`)
- Create: `benchmarks/clinical-v2-study/STUDY_PLAN.md` (repo-link-normalized, KaTeX- & angle-bracket-escaped copy of this finalized study plan)

**Interfaces:**
- Produces: Live remote branch `origin/feat/clinical-v2-study` + open **GitHub Draft Pull Request** on `palakpsheth/VarDictRust` (`vardictrust-pr` & `.github/pull_request_template.md` compliant) that serves as the single canonical base branch for all future `Tasks 1–8` pre-`v2.0.0` study commits.

- [ ] **Step 1: Create external Git worktree `/mnt/media_backups/VarDictRust-clinical-v2-study` on branch `feat/clinical-v2-study` off `origin/main` & configure hooks**

Run:
```bash
REPO_ROOT="/mnt/media_backups/VarDictRust"
WT_DIR="${STUDY_WORKTREE_DIR:-/mnt/media_backups/VarDictRust-clinical-v2-study}"
git -C "$REPO_ROOT" fetch origin
git -C "$REPO_ROOT" worktree add "$WT_DIR" -b feat/clinical-v2-study origin/main
cd "$WT_DIR"
git submodule update --init --recursive
python3 harness/convert_fastas.py
bash harness/setup_hooks.sh
```
Expected: External worktree created cleanly on `/mnt/media_backups`; `git -C "$REPO_ROOT" status --porcelain` remains completely empty.

- [ ] **Step 2: Author `benchmarks/clinical-v2-study/STUDY_PLAN.md` + register `benchmarks/clinical-v2-study/*.md` in `zensical.toml` `not_in_nav`, and run docs/consistency/PR gates**

Convert `file:///mnt/media_backups/VarDictRust/...` links to repo-relative links (`../../README.md`, `../../AGENTS.md`, `../../ROADMAP.md`, etc.), ensure zero unescaped `<...>` tokens or underscores inside `\text{...}` math, and run:
```bash
cd "$WT_DIR"
bash harness/run_self_tests.sh
/mnt/media_backups/VarDictRust/.venv/bin/python harness/prepare_docs_site.py \
  && /mnt/media_backups/VarDictRust/.venv/bin/zensical build --clean --strict \
  && rm -rf .docs_staged site .cache
python3 .agents/skills/vardictrust-release/scripts/check_release_consistency.py --phase pre-tag
RUST_TEST_THREADS=4 bash harness/pr_check.sh
```
Expected: `0` errors across `run_self_tests.sh`, `zensical build --clean --strict`, `check_release_consistency.py`, and `pr_check.sh` (6/6 stages).

- [ ] **Step 3: Commit atomically (zero `Co-Authored-By` trailers), push `feat/clinical-v2-study`, and open Draft PR (`gh pr create --draft`)**

Run:
```bash
cd "$WT_DIR"
git add zensical.toml benchmarks/clinical-v2-study/STUDY_PLAN.md
git commit -m "docs(benchmarks): stage pre-v2.0.0 36-cohort clinical NGS & theoretical ceiling study plan"
git push -u origin feat/clinical-v2-study
GH_PROMPT_DISABLED=1 GH_PAGER=cat gh pr create --repo palakpsheth/VarDictRust \
  --draft \
  --base main \
  --head feat/clinical-v2-study \
  --title "feat(benchmarks): pre-v2.0.0 36-cohort clinical NGS benchmark, pileup RCA, and theoretical ceiling study" \
  --body-file "$PR_BODY_SCRATCH_FILE"
git -C "/mnt/media_backups/VarDictRust" status --porcelain
```
Expected: Pre-commit & pre-push hooks pass; Draft PR URL returned on `palakpsheth/VarDictRust`; `/mnt/media_backups/VarDictRust` `git status --porcelain` empty. **STOP HERE until the owner triggers deferred pre-`v2.0.0` study execution (`Tasks 1–8`).**

---

### Task 1 (DEFERRED PRE-`v2.0.0` STUDY START — ON `feat/clinical-v2-study`): Rebase onto Latest `origin/main`, `/mnt/media_backups` Cache/`uv` Bootstrap, Dynamic `main` Introspector, & `sysscope` Governor

**Files:**
- Modify (on `feat/clinical-v2-study`): `harness/prepare_docs_site.py`, `harness/tests/test_docs_ui.py`
- Create: `benchmarks/clinical-v2-study/.gitignore`
- Create: `benchmarks/clinical-v2-study/requirements.txt`
- Create: `benchmarks/clinical-v2-study/env/study-cli-tools.yml`
- Create: `benchmarks/clinical-v2-study/lib/{__init__.py, engine_introspector.py, resource_governor.py}`
- Test: `benchmarks/clinical-v2-study/tests/test_introspector_and_governor.py`

**Interfaces:**
- Produces:
  - `introspect_main_head(repo_root: Path, bin_path: Path) -> EngineCapabilities` (reflects `CompatProfile` fields, probes `--preset`/`--umi-*`/`--orientation-bias*`/`--pon`/`--hotspot`/`--help` flags, diffs `origin/main:README.md` claims, queries live GitHub issues/PRs)
  - `ensure_media_backups_only_paths(cache_dir: Path, min_free_gb: float = 250.0) -> None` (verifies `os.stat(cache_dir).st_dev == os.stat("/mnt/media_backups").st_dev` on this host, sets `TMPDIR="$STUDY_CACHE_DIR/tmp"`, enforces `>= 250 GiB` free space)
  - `ensure_media_stack_minimal_floor(...)` + `ComputeSlot(...)` (`sysscope.sh` `MemoryMax=10G`, catching exit `137` cleanly without wall-clock timeouts; `03:40–05:15` blackout pause) + `CheckpointLedger(...)`

- [ ] **Step 1: Rebase `feat/clinical-v2-study` onto latest `origin/main`, initialize `/mnt/media_backups/vardictrust-clinical-v2-study-cache` (`uv` Python 3.13 `.venv`), write failing tests, implement Task 1, verify PASS, and commit**

Run:
```bash
WT_DIR="${STUDY_WORKTREE_DIR:-/mnt/media_backups/VarDictRust-clinical-v2-study}"
STUDY_CACHE_DIR="${STUDY_CACHE_DIR:-/mnt/media_backups/vardictrust-clinical-v2-study-cache}"
export TMPDIR="$STUDY_CACHE_DIR/tmp"
mkdir -p "$STUDY_CACHE_DIR" "$TMPDIR"
cd "$WT_DIR" && git fetch origin && git rebase origin/main && git submodule update --init --recursive
uv venv --python 3.13 "$STUDY_CACHE_DIR/venv"
uv pip install --python "$STUDY_CACHE_DIR/venv/bin/python" -r benchmarks/clinical-v2-study/requirements.txt
"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_introspector_and_governor.py -v
python3 -m unittest harness/tests/test_docs_ui.py
```
Expected: PASS; `0` files written outside `/mnt/media_backups`.

---

### Task 2: 36-Cohort `Batch A`/`Batch B` Offline Pre-Stager (`CRAM 3.1` + Native Panel BAMs + Strata/Priors) & Unmasked Full-Contig Multi-Arm CLI Builder

**Files:**
- Create: `benchmarks/clinical-v2-study/config/claims_36_matrix.tsv`
- Create: `benchmarks/clinical-v2-study/lib/{cohort_stager.py, caller_arms.py}`
- Test: `benchmarks/clinical-v2-study/tests/test_cohort_and_arms.py`

**Interfaces:**
- Produces:
  - `prefetch_batch(batch_id: Literal["A", "B"], cache_dir: Path) -> BatchManifest` (downloads 100% of cohorts in Batch `A` [`31/36`, `~580 GiB`] or Batch `B` [`5/36` `HG008`, `~630 GiB`] onto `/mnt/media_backups` before any compute runs: streams large WGS `.bam` sources through `samtools view -C -T <ref.fa> -@ 4` + `samtools index`, generates deterministic unmasked `SPP` `50%/20%/10%/5%` and `COLO829` `20%/10%` CRAM admixtures, stages GA4GH `v3.5` stratification BEDs + `gnomAD` sites-only AF index + `REDIportal` `A>I` RNA-editing mask + `COSMIC`/ClinVar hotspot BED, and verifies `>= 250 GiB` free headroom)
  - `build_arm_invocations(...) -> list[ArmInvocation]` (unmasked full `0..contig_len` BEDs with `-z -c 1 -S 2 -E 3` across all genome-wide primary, admixture, perturbation, and live `-b bam1:bam2` arms; **never** passes `--pass-only` so unfiltered candidates are retained; includes `--preset wgs -f 0.01 --vcf-af 0.01` calibrated somatic arm on `C03`, scalar per-target `-J` on `C09`, and `-i` without `--tbi`/`--csi` on `C10-S`)

- [ ] **Step 1: Write failing test (`tests/test_cohort_and_arms.py` on real `VarDictJava` integration BAMs), implement Task 2 modules, verify PASS, and commit in `$WT_DIR`**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_cohort_and_arms.py -v`
Expected: PASS

---

### Task 3: FDA/CLSI Clinical Metrics, Dual-Track Operating Points, `LoD95`, Quantitative CCC/RMSE, & Unfiltered `Parquet` Evaluator

**Files:**
- Create: `benchmarks/clinical-v2-study/lib/confusion_eval.py`
- Test: `benchmarks/clinical-v2-study/tests/test_confusion_eval.py`

**Interfaces:**
- Produces:
  - `evaluate_unit_arms(...) -> UnitEvalResult` scoring **Track 1 (`Novice PASS`)**, **Track 2 (`Calibrated` `QUAL`-ROC optimal + germline `AF >= 0.20` + somatic `-f 0.01`)**, and **Unfiltered (`PASS` + non-`PASS` + all `STATUS`)** `Parquet` tables across `5` VAF bins × `5` GA4GH `v3.5` strata.
  - Exact FDA/CLSI/AMP/CAP/GA4GH metric suite: `Sens/Spec` vs `PPA/NPA`/`OPA` dispatch, arm-independent `KnownNegatives`/`WT` `Spec_site`/`NPA_site` + **`Youden's J_site`**, callable-base `FP/Mb` + `Spec_bp`/`NPA_bp`, candidate-pileup `TNR_cand` (`ALT_raw >= 1`) + **`Youden's J_cand` ($\tau^*_J$) & Cost/Prevalence-Weighted $J_w$**, `LR+`/`LR-`/`DOR` (Haldane–Anscombe + Katz 95% CIs), empirical + Bayes `1%/5%/15%` prevalence `PPV`/`NPV`, `F0.5`/`F1`/`F2`, `Balanced Accuracy`, `FM`, `MCC`, Cohen's $\kappa$, McNemar's exact paired test, Decision-Curve `Net Benefit`, GA4GH `GT_Conc` & `NRD`, `Ti/Tv` / `Het/Hom` / `Ins/Del`, clinical `TMB` (`10 mut/Mb` cutoff concordance), CLSI EP17-A2 `LoB` + probit **`LoD95` (vs physical Poisson molecule floor)** + `LoQ`, **Passing–Bablok / Bland–Altman `LoA` / `RMSE` / `MAE` / Lin's CCC ($\rho_c$)** (incl. ELN `0.50` *FLT3*-ITD risk concordance), `truvari` SV benchmarks, and `C10-V` All-Exons vs Expressed/non-`REDIportal` conditioning.

- [ ] **Step 1: Write failing test (`tests/test_confusion_eval.py` on real `L861Q`/`Colo829`/`Tcov_zero` BAMs), implement `lib/confusion_eval.py`, verify PASS, and commit in `$WT_DIR`**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_confusion_eval.py -v`
Expected: PASS

---

### Task 4: Build-Time Reflected Rust Switch Ablator, Cross-Platform/Noisy-Pileup Forensics Extractor, & 300-DPI Pileup Renderer

**Files:**
- Create: `benchmarks/clinical-v2-study/rust_ablator/{Cargo.toml, build.rs, src/main.rs}`
- Create: `benchmarks/clinical-v2-study/lib/{forensics_extractor.py, render_pileup.py}`
- Test: `benchmarks/clinical-v2-study/tests/test_forensics_and_pileup.py`

**Interfaces:**
- Produces:
  - `rust_ablator` binary reflecting all `CompatProfile` fields from `origin/main`.
  - `extract_unit_forensics_and_minibam(...)` streaming `mpileup -aa -Q 0 -q 0 -d 100000` across `100%` of `FN`s + cross-platform candidate union (`HG002`/`HG008`) + `TNR_cand` (`ALT_raw >= 1`) count histograms, annotating `F1R2`/`F2R1`, `SA:Z`, `sclip_consensus`, `RX`/duplex UMI, `gnomAD_AF`, `REDIportal`, and `COSMIC`, and writing stratified `±500–1000 bp` mini-BAMs.
  - `render_locus_pileup(...)` (`2400 × 1600 px` 300-DPI PNG + SVG in `<50 MiB` RAM) + capped `build_igv_html_report(...)` (`<= 25` exemplars/claim).

- [ ] **Step 1: Write failing test (`tests/test_forensics_and_pileup.py` on real `VarDictJava` integration BAMs), implement `rust_ablator/` + Task 4 modules, verify PASS, and commit in `$WT_DIR`**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_forensics_and_pileup.py -v`
Expected: PASS

---

### Task 5: 3-Category RCA Classifier, Somatic Purity/Ploidy/CCF Model, Dual-Bound `C1/C2/C3` Theoretical Ceiling (`AUROC`/`AUPRC`), & Multi-Platform Prototype

**Files:**
- Create: `benchmarks/clinical-v2-study/config/rca_taxonomy.json`
- Create: `benchmarks/clinical-v2-study/lib/{rca_classifier.py, ceiling_estimator.py, multiplatform_prototype.py}`
- Test: `benchmarks/clinical-v2-study/tests/test_rca_ceiling_and_multiplatform.py`

**Interfaces:**
- Produces:
  - `classify_discordant_loci(...) -> RcaBundle` mapping `100%` of Category 1 (`IMP-*`), Category 2 (`REG-*`), and Category 3 (`GAP-*`) loci to exact root-cause mechanisms, dynamic PR links, `ceiling_tier={C1,C2,C3,FLOOR}`, and **`remediation_class={REM1_EXISTING_PARAM_THRESHOLD, REM2_PARAM_FREE_MECHANIC, REM3_NEW_FUNC_AND_THRESHOLD}`** (explicitly recording which CLI flag(s) already exist vs what net-new parameter/functionality is required).
  - `estimate_theoretical_ceilings(...) -> CeilingReport` computing **both** the **5-fold Chromosome-Grouped CV Empirical Separability Bound** (`scikit-learn` `HistGradientBoostingClassifier` + calibrated L2 logistic/isotonic scoring over $\mathcal{X}_{\text{existing}} \subset \mathcal{X}_{C1} \subset \mathcal{X}_{C2} \subset \mathcal{X}_{C3}$ unfiltered candidates, decomposing every waterfall into **`Step 1: Existing-Param Threshold Calibration` ($\Delta_{\text{thresh-existing}}$ on $\mathcal{X}_{\text{existing}}$)** $\to$ **`Step 2: Parameter-Free Bugfixes` ($\Delta_{\text{bugfix}}$)** $\to$ **`Step 3A: New Functionality / Parameter Frontier Shift` ($\Delta\text{AUROC}$ / $\Delta\text{AUPRC}$ / DeLong's $p$)** $\to$ **`Step 3B: New-Param Specific Threshold Sweep` (`Youden's J_cand`, Weighted $J_w$, `FP/Mb`, `LoD95`, `TMB`)**) **and** the **Mechanistic Zero-Collateral Oracle Upper Bound**, plus per-mechanism $\Delta$ attribution and `results/param_threshold_sweeps.tsv`.
  - `evaluate_multiplatform_joint_calling(...) -> dict` comparing full-autosome **chemistry-weighted joint calling (`Ceiling C3`)** directly against live full-autosome **`vardictrust -b bam1:bam2` naive read pooling** across `HG002` and `HG008`.

- [ ] **Step 1: Write failing test (`tests/test_rca_ceiling_and_multiplatform.py`), implement Task 5 modules, verify PASS, and commit in `$WT_DIR`**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_rca_ceiling_and_multiplatform.py -v`
Expected: PASS

---

### Task 6: Execute Full 36-Dataset Study on `/mnt/media_backups` (`Batch A` Pre-Stage & Compute $\to$ `Batch B` Pre-Stage & Compute $\to$ `5` Parallel SDD Shard Workers)

**Files:**
- Create: `benchmarks/clinical-v2-study/lib/run_claim_shard.py`
- Create: `benchmarks/clinical-v2-study/reproduce_study.sh`
- Produce (tracked compact outputs in `benchmarks/clinical-v2-study/results/`): `engine_capabilities.json`, `summary_36_datasets.tsv`, `theoretical_ceiling_matrix.tsv`, `lod95_probit_summary.tsv`, `roc_pr_auc_summary.tsv`, `rca_category1_improvements.tsv`, `rca_category2_regressions.tsv`, `rca_category3_roadmap_targets.tsv`, `subarm_sensitivity_matrix.tsv`, `multiplatform_joint_rescue.json`, `v200_go_nogo_verdict.json`, `SHA256SUMS.tsv`

- [ ] **Step 1: Build `origin/main` `vardictrust` + `rust_ablator` once & verify `/mnt/media_backups` `>=250 GiB` headroom + Media-Stack `minimal` floor**

Run:
```bash
cd "$WT_DIR"
CARGO_TARGET_DIR="$STUDY_CACHE_DIR/cargo-target" CARGO_BUILD_JOBS=6 cargo build --release
CARGO_TARGET_DIR="$STUDY_CACHE_DIR/ablator-target" CARGO_BUILD_JOBS=6 cargo build --release --manifest-path benchmarks/clinical-v2-study/rust_ablator/Cargo.toml
"$STUDY_CACHE_DIR/venv/bin/python" -m lib.engine_introspector --out benchmarks/clinical-v2-study/results/engine_capabilities.json
```
Expected: Clean builds on `/mnt/media_backups`; `EngineCapabilities` recorded; Media Stack verified in `minimal` floor.

- [ ] **Step 2: Pre-Download Batch A Offline (`31/36` Non-`HG008` Cohorts, `<=580 GiB`), Run Unmasked Full-Autosome Compute (Incl. Live `HG002` `-b bam1:bam2`), & Evict Bulk Batch-A WGS CRAMs**

Run:
```bash
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage prefetch --batch A
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage compute --batch A --scope full-autosomes
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage evict-bulk --batch A
```
Expected: `31/31` Batch-A datasets pre-staged offline before compute starts, evaluated across unmasked full autosomes/panels, `Parquet` + cross-platform vectors + mini-BAMs saved, and bulk WGS CRAMs evicted (`>= 750 GiB` free on `/mnt/media_backups` restored before Batch B).

- [ ] **Step 3: Pre-Download Batch B Offline (`5/36` Ultra-Deep `HG008` Cohorts, `<=630 GiB`), Run Unmasked Full-Autosome Compute (Incl. Live `HG008` `-b bam1:bam2`), & Evict Bulk Batch-B WGS CRAMs**

Run:
```bash
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage prefetch --batch B
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage compute --batch B --scope full-autosomes
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage evict-bulk --batch B
```
Expected: `5/5` `HG008` cohorts pre-staged offline before compute starts and evaluated across unmasked full autosomes; all `36/36` cohorts complete in `Parquet`.

- [ ] **Step 4: Dispatch `5` Parallel Plane-2 SDD Shard Subagents (`Model: "inherit"`, `3` Waves: `C01–C05`, `C06–C10`, `C11–C12`, Zero Git Commits Inside Workers) & Aggregate `C1/C2/C3` Ceilings**

Each shard worker runs `run_claim_shard.py --claim Cxx` (rendering 300-DPI pileups, `igv-reports` HTML, `rust_ablator` attribution, `rca_classifier.py`, and `ceiling_estimator.py`), visually audits rendered 300-DPI pileup PNGs + `ROC`/`PR`/`LoD95` plots via `read_file`, traces `crates/vardictrust-core/src/*.rs` & `VarDictJava/src/*.java` lines, and writes `results/claims/Cxx_rca.json`, followed by `bash benchmarks/clinical-v2-study/reproduce_study.sh --stage aggregate --verify`.

---

### Task 7: Uncapped Auto-Published Per-Mechanism GitHub Issues (`vardictrust-issue`), `v2.0.0` Go/No-Go Verdict, & Comprehensive `35–45` Slide Deck (`.pptx` / `.odp` / `.pdf`)

**Files:**
- Create: `benchmarks/clinical-v2-study/lib/{issue_generator.py, build_slide_deck.py}`
- Create: `benchmarks/clinical-v2-study/README.md`
- Test: `benchmarks/clinical-v2-study/tests/test_issues_and_slides.py`

**Interfaces:**
- Produces:
  - **Uncapped Per-Mechanism GitHub Issues (`$STUDY_CACHE_DIR/deliverables/github_issues/` + `results/published_github_issues.tsv`):**
    - Strictly separates **`[existing-param-threshold]` / `[preset-calibration]` issues** (recalibrating existing CLI flags or `--preset` bundles with zero new features), **`[engine-bugfix]` / `[compat-regression]` issues** (parameter-free fixes), and **`[new-functionality]` / `[new-param]` issues** (net-new engine signals/models/flags); every parameter-bearing issue renders two distinct mandatory blocks—**`## A. Functionality / Parameter Surface (Threshold-Free Capability & \Delta AUROC/\Delta AUPRC)`** vs **`## B. Multi-Cohort Parameter Threshold Sweep (Specific Cutoffs, Youden's J / J_w, FP/Mb & Preset Defaults)`**—with **zero artificial issue cap**, deduplicated strictly by `<!-- vardictrust-clinical-v2-study-id: <slug> -->` against `gh issue list --state all --limit 500`, plus cross-linking summary comments on open umbrella RFCs (`#96`/`#160`).
    - Gates automatic `gh issue create`/`comment` execution on `VARDICT_DATA_ROOT=/nonexistent bash verify_all_issue_repros.sh` (`exit 0`) and `gitleaks`.
  - **Explicit `v2.0.0` Go/No-Go & Pareto Roadmap Verdict (`results/v200_go_nogo_verdict.json`):**
    - **Gate A (`--compat=off` Default Promotion):** `GO` iff `0` unmitigated Category-2 clinical regressions across `C01..C12` (else `NO-GO` listing exact blocking issue URLs).
    - **Gate B (Pareto Roadmap Tiering):** Ranks all filed mechanism issues by `%` of `(Ceiling C1/C2/C3 - Observed Arm B1)` gap closed across `v2.0.0` (`C1` must-ship) vs `v2.1+` (`C2` priors & `C3` multi-platform intake).
  - **Comprehensive `35–45` Slide `16:9` Deck (`vardictrust_pre_v2_clinical_study.{pptx, odp, pdf}`):**
    - Slides `1–3`: Executive Summary, `v2.0.0` Go/No-Go Verdict, & 36-Cohort / 2-Batch Unmasked Architecture.
    - Slides `4–6`: Master 12-Claim Observed Scorecard (Novice `PASS` vs Calibrated Operating Points; `Sens/Spec` & `PPA/NPA` + `FP/Mb` + `1/5/15% PPV/NPV`).
    - Slides `7–12`: Theoretical Max Clinical Ceiling (`Ceiling C1` vs `C2` vs `C3` vs Irreducible Floor Waterfalls, 5-Fold CV `AUROC`/`pAUC` & `AUPRC` Curves, CLSI EP17-A2 `LoD95` vs Physical Poisson Floor Curves, and Live `-b bam1:bam2` vs Chemistry-Weighted Multi-Platform Fusion).
    - Slides `13–36`: Dedicated Per-Claim Deep Dives (`2` slides × `12` claims `C01..C12`: Quantitative/Stratified Metrics + Embedded `2400×1600` 300-DPI Pileup Exemplars across `IMP-*`, `REG-*`, and `GAP-*`).
    - Slides `37–42`: Uncapped Ranked Per-Mechanism GitHub Issue Ledger (with clickable live GitHub URLs + Ceiling $\Delta$ ROI) & Prioritized `v2.0.0` / `v2.1+` Engineering Roadmap (`<= 5` bullets and `<= 12` words/bullet on every text slide, visually QA'd via `libreoffice --headless -env:UserInstallation=file://$STUDY_CACHE_DIR/tmp/lo_profile` + `pdftoppm`).

- [ ] **Step 1: Write failing test (`tests/test_issues_and_slides.py`), implement `issue_generator.py`, `build_slide_deck.py`, & `README.md`, verify unit tests PASS**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/ -v`
Expected: PASS

- [ ] **Step 2: Run cold-tempdir repro verification + `gitleaks`, auto-publish all deduplicated per-mechanism GitHub issues/comments, build `35–45` slide `.pptx`/`.odp`/`.pdf` deck, visually audit rendered slide PNGs, and commit in `$WT_DIR`**

Run:
```bash
VARDICT_DATA_ROOT=/nonexistent TMPDIR="$STUDY_CACHE_DIR/tmp" bash "$STUDY_CACHE_DIR/deliverables/github_issues/verify_all_issue_repros.sh"
gitleaks detect --source "$WT_DIR" -v
bash "$STUDY_CACHE_DIR/deliverables/github_issues/publish_issues.sh"
"$STUDY_CACHE_DIR/venv/bin/python" -m lib.build_slide_deck \
  --results-dir "$WT_DIR/benchmarks/clinical-v2-study/results" \
  --out-dir "$STUDY_CACHE_DIR/deliverables/slides"
python3 -m unittest harness/tests/test_docs_ui.py harness/tests/test_stdlib_purity.py
```
Expected: All per-mechanism issues posted idempotently (`published_github_issues.tsv` populated); `35–45` slide `.pptx`, `.odp`, and `.pdf` rendered with `0` visual defects; `0` secrets or binary blobs staged in `$WT_DIR`.

---

## Verification Plan

### Automated Tests (Executed After Plan Approval Inside `/mnt/media_backups/VarDictRust-clinical-v2-study`)

```bash
# 1. Confirm active main workspace and root/Plex disks were never touched:
git -C /mnt/media_backups/VarDictRust status --porcelain   # Expected: empty
df -BG /mnt/media_backups                                  # Expected: >= 250G Avail

# 2. Run full study pytest suite + repo hygiene / docs / stdlib-purity gates in external worktree:
WT_DIR="${STUDY_WORKTREE_DIR:-/mnt/media_backups/VarDictRust-clinical-v2-study}"
STUDY_CACHE_DIR="${STUDY_CACHE_DIR:-/mnt/media_backups/vardictrust-clinical-v2-study-cache}"
"$STUDY_CACHE_DIR/venv/bin/pytest" "$WT_DIR/benchmarks/clinical-v2-study/tests/" -v
(cd "$WT_DIR" && python3 -m unittest harness/tests/test_docs_ui.py harness/tests/test_stdlib_purity.py)
(cd "$WT_DIR" && /mnt/media_backups/VarDictRust/.venv/bin/python harness/prepare_docs_site.py && /mnt/media_backups/VarDictRust/.venv/bin/zensical build --clean --strict && rm -rf .docs_staged site .cache)

# 3. Verify SHA-256 study bundle integrity, unmasked full-autosome completeness, & C1/C2/C3 ceiling tables:
bash "$WT_DIR/benchmarks/clinical-v2-study/reproduce_study.sh" --verify-only
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/theoretical_ceiling_matrix.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/roc_pr_auc_summary.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/lod95_probit_summary.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/v200_go_nogo_verdict.json"

# 4. Verify every posted GitHub issue reproduction snippet from an isolated /mnt/media_backups temp directory:
VARDICT_DATA_ROOT=/nonexistent TMPDIR="$STUDY_CACHE_DIR/tmp" bash "$STUDY_CACHE_DIR/deliverables/github_issues/verify_all_issue_repros.sh"

# 5. Verify live-published GitHub issue ledger & 35–45 slide .pptx / .odp / .pdf deliverables + gitleaks:
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/published_github_issues.tsv"
test -s "$STUDY_CACHE_DIR/deliverables/slides/vardictrust_pre_v2_clinical_study.pptx"
test -s "$STUDY_CACHE_DIR/deliverables/slides/vardictrust_pre_v2_clinical_study.odp"
test -s "$STUDY_CACHE_DIR/deliverables/slides/vardictrust_pre_v2_clinical_study.pdf"
gitleaks detect --source "$WT_DIR" -v
```

### Manual Verification
1. Open `/mnt/media_backups/vardictrust-clinical-v2-study-cache/deliverables/slides/vardictrust_pre_v2_clinical_study.pptx` in **Google Slides** or `.odp` in **LibreOffice Impress** to inspect the `35–45` slide deck (`Sens/Spec` & `PPA/NPA` scorecards, `C1/C2/C3` Theoretical Max Ceiling waterfalls, `AUROC`/`AUPRC` & `LoD95` curves, per-claim 300-DPI pileups, clickable GitHub Issue URLs, and the `v2.0.0` Go/No-Go verdict).
2. Open `/mnt/media_backups/vardictrust-clinical-v2-study-cache/igv_html/igv_report_C01..C12.html` in any browser to interactively inspect alignments alongside the static 300-DPI PNGs.
3. Click the live GitHub URLs in `benchmarks/clinical-v2-study/results/published_github_issues.tsv` on `palakpsheth/VarDictRust`.
