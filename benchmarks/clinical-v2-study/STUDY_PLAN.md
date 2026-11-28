# Pre-v2.0.0 Clinical NGS Benchmark, Pileup RCA, Theoretical Max Clinical Ceiling, & Roadmap Study Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use `superpowers:subagent-driven-development` (sequential per-task SDD for code implementation Tasks 1–5 & 7, and **`SDD_MAX_WORKERS=5` parallel shard-isolated SDD workers** across `4` cognitive/RCA waves in Task 6) or `superpowers:executing-plans` to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Execute a fully reproducible, fresh-checkout end-to-end clinical evaluation and **theoretical maximum performance ceiling study** of `VarDictRust` against **whatever `origin/main` HEAD is current at study execution time** (specifically encompassing the post-`v1.2.0` `16`-modality / `95`-flag / `41+`-switch baseline after `Wave-7 #160` + `#96` `--umi-tag`/`--umi-duplex` + `--orientation-bias` + `--preset hifi|ont` + `release/v1.2.0`, prior to cutting `v2.0.0`), acting as an experienced clinical NGS bioinformatician / novice VarDict user across all **16 `README.md` clinical and operational claims (`C01`–`C16`)** (**48 globally unique, live-verified open-access public NGS datasets with published/consortium truth sets**, running **unmasked full `chr1..chr22` autosomes [plus `chrX`/`chrY`]** across every primary, feature-isolated, admixture, perturbation, and multi-BAM arm), producing:
1. Complete FDA/CLSI/AMP/CAP/GA4GH-standardized clinical metric suites (`TP`, `FP`, `TN`, `FN`, **`Sensitivity`/`Specificity`**, **`PPA`/`NPA`/`OPA`**, **`Youden's J Statistic (Youden's Index)`** [$J_{\text{site}}$, $J_{\text{cand}}$, optimal cutoff $\tau^*_J$, and cost/prevalence-weighted $J_w$], **`LR+`/`LR-`/`DOR`**, **`PPV`/`NPV`** including `1%/5%/15%` clinical prevalence adjustment, **`F0.5`/`F1`/`F2`**, **`Balanced Accuracy`**, **`MCC`**, **Cohen's $\kappa$**, **Decision-Curve `Net Benefit`**, **`FP/Mb`**, **GA4GH `Genotype Concordance` & `NRD`**, **`Ti/Tv` / `Het/Hom` / `Ins/Del`**, **Clinical `TMB` (`mut/Mb` bias & `10 mut/Mb` cutoff concordance)**, **`AUROC`/`pAUC`/`AUPRC` + DeLong's test + `Brier`/`ECE`**, **CLSI EP17-A2 `LoB`/`LoD95`/`LoQ`** vs physical Poisson molecule floors, **5 VAF × 5 GA4GH v3.5 strata**, and **Passing–Bablok / Bland–Altman `LoA` / Lin's CCC / `RMSE`**) across both **Novice Out-of-the-Box (`PASS`)** and **Calibrated Operating Points**;
2. Automated 300-DPI IGV-style read-pileup screenshots (`PNG`/`SVG` + interactive `igv-reports` HTML, rendering UMI family depth/duplex tags, `F1R2`/`F2R1` strand-pair orientation, and long-read `=`/`X`/`SA:Z` alignments);
3. Deep 3-category root-cause analyses (`1`: `compat=off` / `v1.2.0+` modern mode wins over `compat=vardictjava`, isolating `CompatProfile` switches `1..41+` vs `--umi-tag`/`--umi-duplex`, `--orientation-bias`, and `--preset hifi|ont`; `2`: `compat=off` / `v1.2.0+` regressions vs `compat=vardictjava` or vs uncollapsed/unfiltered baselines; `3`: modern `compat=off` / `v1.2.0+` residual `FP`/`FN` vs truth including multi-platform truth synthesis and somatic purity/ploidy/clonality);
4. **3-Tier Cumulative Theoretical Max Clinical Ceiling (`Ceiling C1` Single-BAM Engine $\subset$ `Ceiling C2` + Clinical Priors $\subset$ `Ceiling C3` + Multi-Platform Joint Intake vs Irreducible Physical/Biological Floor)** bounded by both a **5-fold Chromosome-CV Empirical Feature-Separability Bound (`AUROC`/`AUPRC`)** and a **Mechanistic Zero-Collateral Oracle Upper Bound**, with every proposed fix strictly decomposed into **`REM-1` (`Existing-Param / Preset Threshold Calibration`)**, **`REM-2` (`Parameter-Free Engine Mechanic / Bugfix`)**, and **`REM-3A` (`Net-New Functionality / Parameter Capability`) vs `REM-3B` (`Specific Operating Thresholds on New/Existing Params`)**;
5. **4-Tier Golden, Benchmark-Slice, & CI-Portable Regression-Test Bundles (`G1`–`G4`, Harvested & Equivalence-Verified *Before* Bulk Eviction)** across all `16` modalities (`Level 1` local-ref `<50 KiB` Rust/CI micro-fixtures, `Level 2` `.var` tables, `Level 3` `48`-cohort `10–100 kbp` `golden_store.py`-pinned `VarDictJava v1.8.3`/`vardictcpp`/`VarDictRust` slices, and `Level 4` BGZF full-cohort `.vcf.gz` + `{tp,fp,fn}` truth site lists), **uncapped automatically published per-mechanism GitHub issues** + umbrella-RFC comments, an explicit **`v2.0.0` Go/No-Go (`Gates A, B, C`) & Pareto Roadmap Verdict**, and a comprehensive **`45–55` slide `16:9` `.pptx`/`.odp`/`.pdf` deck**.

**Architecture:** Two-plane, future-`main`-agnostic pipeline executing **100% on `/mnt/media_backups`** (`STUDY_WORKTREE_DIR=/mnt/media_backups/VarDictRust-clinical-v2-study` on Draft PR [#170](https://github.com/palakpsheth/VarDictRust/pull/170) branch `feat/clinical-v2-study`, and `STUDY_CACHE_DIR=/mnt/media_backups/vardictrust-clinical-v2-study-cache` — zero writes to `/` NVMe or `/mnt/plex*`) so active repository work and `git status` in `/mnt/media_backups/VarDictRust` remain **100% untouched**. All **48 public datasets** pre-stage offline **before compute starts** in **3 cohesive multi-platform batches strictly within `/mnt/media_backups`'s `918 GiB` free space** (`<= 590 GiB` peak/batch, preserving `>= 320 GiB` free headroom for outputs and daily `04:10` host backups): **Batch A (`33/48` non-`HG008` short-read + all `HG002` short/long/RNA platforms co-resident)**, **Batch B (`11/48` germline Revio/`ONT-UL` + `HG008` short-read `Illumina`/`Axelios`/`Onso`/`AVITI`/`NovaSeqX` platforms co-resident)**, and **Batch C (`4/48` ultra-deep `HG008` `Ultima`/`Revio HiFi`/`ONT`/`ONT-UL` platforms + retained `HG008` `Illumina` anchor co-resident)**. **Plane 1 (Unmasked Full-Autosome Sequential Chrom-by-Chrom Compute)** runs `chr1` $\to$ `chr22` (`+chrX/Y`) inside `system.slice` (`SYSSCOPE_MEM_MAX=10G SYSSCOPE_SWAP_MAX=1G bash harness/sysscope.sh`) while retaining **unfiltered (`PASS` + non-`PASS` + all `STATUS`) query VCFs** and cross-platform `mpileup` vectors in `Parquet`. **Plane 2 (`SDD_MAX_WORKERS=5` Parallel SDD Shard Workers across `4` Waves: `C01–C05`, `C06–C10`, `C11–C15`, `C16`)** renders 300-DPI pileups, runs `CompatProfile` + `v1.2.0`-feature ablations, executes 3-category RCA + `C1/C2/C3` ceiling estimation, auto-posts uncapped per-mechanism GitHub issues, and compiles the `45–55` slide deck.

**Tech Stack:** Rust (`vardictrust` `origin/main` HEAD release binary + standalone `rust_ablator` linked to `vardictrust-core`), **unified `uv`-managed Python 3.13 `.venv`** (`uv venv --python 3.13` installing `pysam`, `truvari>=5.5`, `umi_tools`, `igv-reports`, `matplotlib`, `pillow`, `cairosvg`, `python-pptx`, `duckdb`, `pyarrow`, `scipy`, `scikit-learn`, `statsmodels`, `crispresso2`, `pytest`), C/Java bioinformatics CLIs (`g4-tools` reused read-only + isolated `$STUDY_CACHE_DIR/conda-cli` from `env/study-cli-tools.yml`: `samtools`, `bcftools`, `bedtools`, `bwa`, `minimap2`, `rtg-tools=3.13`, `fgbio`, `ucsc-liftover`), LibreOffice Headless (`/usr/bin/libreoffice --headless`) + `pdftoppm`, and `gh` CLI.

**Spec:** Self-contained in this plan artifact (`STUDY_PLAN.md`), grounded in [`AGENTS.md`](../../AGENTS.md) §§0–19, [`README.md`](../../README.md), [`ROADMAP.md`](../../ROADMAP.md), [`docs/migration.md`](../../docs/migration.md), [`docs/upstream-bugs.md`](../../docs/upstream-bugs.md), [`.agents/skills/vardictrust-issue/SKILL.md`](../../.agents/skills/vardictrust-issue/SKILL.md), and the `v1.2.0` 3-PR roadmap (`Wave-7 #160` switches `39..41` + `#96` `--umi-tag`/`--umi-duplex`, `--orientation-bias`, and `--preset hifi|ont`).

---

## Locked Owner Decisions & `/grill-me` Design Tree Resolutions

> **IMPORTANT:**
> **Two-Stage Execution Contract (`Task 0` Update on Draft PR `#170` Now vs `Tasks 1–7` Pre-`v2.0.0` on `feat/clinical-v2-study`):**
> - **Immediate Action Upon Approval (`Task 0` ONLY — Sync Expanded `16`-Claim / `48`-Cohort Plan to Open Draft PR `#170`):** Clicking **Proceed** on this updated plan executes **only `Task 0`**: syncs this expanded `16`-claim / `48`-cohort study plan into `/mnt/media_backups/VarDictRust-clinical-v2-study/benchmarks/clinical-v2-study/STUDY_PLAN.md` (leaving `/mnt/media_backups/VarDictRust` 100% untouched), passes `TestMarkdownStaticHygiene` + `zensical build --clean --strict` + `check_release_consistency.py` + `gitleaks`, commits and pushes to `origin/feat/clinical-v2-study`, updates the Draft PR [#170](https://github.com/palakpsheth/VarDictRust/pull/170) description, and **stops cleanly**.
> - **Deferred Study Execution (`Tasks 1–7` — Run After `v1.2.0` PR 3 Lands / Before Cutting `v2.0.0` on `feat/clinical-v2-study`):** All future study implementation and execution happens directly on `feat/clinical-v2-study`, starting with `git fetch origin && git rebase origin/main` so `Tasks 1–7` evaluate the post-`v1.2.0` `origin/main` HEAD (and any subsequent pre-`v2.0.0` merges).
>
> **All 13 Locked Study & `/grill-me` Decisions (Owner-Confirmed 2026-11-28):**
> 1. **Expanded `16`-Claim × `3`-Dataset Scope (`48` Globally Unique Cohorts Matching Post-`v1.2.0` `main`):** Covers all `12` `v1.1.x` claims (`C01–C12`, enriched with Wave-7 `#160` switches `39..41`: `somatic_loh_homozygous_alt`, `mnp_exact_right_fold`, `strict_unspanned_lgins_stitch`) **plus** `4` dedicated 3-cohort claims for the `v1.2.0` `#96` trio: **`C13` Streaming Simplex & Duplex UMI (`--umi-tag`, `--umi-duplex`)**, **`C14` Read-Pair `F1R2`/`F2R1` Orientation Bias (`--orientation-bias`, `OBP`/`SOB`)**, **`C15` PacBio HiFi Long-Read (`--preset hifi`)**, and **`C16` Oxford Nanopore & Ultra-Long `ONT-UL` (`--preset ont`)**.
> 2. **Parallel SDD Worker Cap (`SDD_MAX_WORKERS = 5`):** Plane-2 cognitive/RCA/visualization waves run at **`5` concurrent SDD subagents** across `4` waves (`Wave 1: C01–C05`, `Wave 2: C06–C10`, `Wave 3: C11–C15`, `Wave 4: C16` + cross-claim multi-platform synthesis), all using `Model: "inherit"` (`Gemini 4 Carbon (High)`).
> 3. **Disk Isolation & 3-Batch Offline Pre-Stage Strictly on `/mnt/media_backups` (`<= 590 GiB`/batch, `>= 320 GiB` Headroom):** Both `STUDY_WORKTREE_DIR` and `STUDY_CACHE_DIR` (`venv`, `conda-cli`, `TMPDIR`, staged alignments, `Parquet`/`DuckDB`, deliverables) reside **exclusively on `/mnt/media_backups`** (`918 GiB` free; `0` bytes staged on `/` or `/mnt/plex*`, reusing `/mnt/media_backups/VarDictRust/scratch/g4` read-only). All `48` datasets pre-download completely offline before their batch executes: **Batch A (`33/48` non-`HG008` + all `HG002` short/long/RNA platforms, `~560 GiB`)**, **Batch B (`11/48` `HG003` HiFi + `HG005` `ONT-UL` + all `HG008` short-read platforms, `~580 GiB`)**, and **Batch C (`4/48` `HG008` `Ultima`/`Revio HiFi`/`ONT`/`ONT-UL` + retained `HG008` `Illumina` anchor, `~590 GiB`)**—zero depth capping or dataset compromises.
> 4. **Unmasked Full Contigs Everywhere Without Circuit-Breakers (`--scope full-autosomes`):** Every genome-wide primary arm (`Arm A`, `Arm B1`, `Arm B2`), `v1.2.0` feature-isolation sub-arm (`± --umi-tag`/`--umi-duplex`, `± --orientation-bias`, `--compat=off` vs `--preset hifi|ont`, `fgbio`/`umi_tools` external UMI comparator), synthetic/SPP dilution, flag-perturbation sub-arm (`-t`, `-3`, `-u`/`-UN`, `--paired-strict`, tumor-only), and live `-b bam1:bam2` multi-BAM run executes across **unmasked full `chr1..chr22` autosomes (plus `chrX`/`chrY` where truth sets include sex chromosomes)** without centromere/BED calling masks or artificial wall-clock timeout skips (`~260–420+ h` runtime budget).
> 5. **Dual-Track Operating Points (Novice Out-of-the-Box `PASS` + Calibrated Operating Points):** Reports **both** (a) strict Novice Out-of-the-Box `FILTER=PASS` (`Threshold=None`, surfacing CLI UX/preset traps such as `--preset wgs` `-f 0.05` on `<5%` somatic calls, `--umi-tag` default `min_family_size = 1` vs `>= 2..3`, hardcoded `OBP < 0.01 / SOB >= 0.80 / AF < 0.10` boundaries, and germline `-f 0.01` + `canonical_vcf_gt` diploid `FP`s) and (b) **Calibrated Operating Points** (`QUAL` ROC-optimal + germline `AF >= 0.20`, somatic `--preset wgs|hifi|ont -f 0.01`, and calibrated UMI/OrientationBias cutoffs).
> 6. **3-Tier Cumulative Theoretical Max Clinical Ceiling (`C1` $\subset$ `C2` $\subset$ `C3`) vs Irreducible Floor:** Quantifies **`Ceiling C1`** (self-contained single-BAM/CRAM engine improvements beyond `v1.2.0`: `WFA2`/haplotype graph realignment `#363`, `HP`/`PS` phasing & multi-segment `SA:Z` SV chaining, context-aware Beta-Binomial `F1R2`/`F2R1` priors, Phred-posterior Bayesian UMI/duplex error modeling, somatic purity/ploidy/CNV `CCF` log-odds, homopolymer/flow indel models), **`Ceiling C2`** (+ optional `--pon`/`gnomAD`/`--hotspot` clinical priors), and **`Ceiling C3`** (+ multi-platform/multi-chemistry short+long+RNA joint intake)—separated cleanly from the **Irreducible Physical & Biological Floor**.
> 7. **Dual-Bound Tradeoff Modeling + `AUROC`/`pAUC`/`AUPRC` Curves:** Retains **unfiltered (`PASS` + non-`PASS` + all `STATUS`) query VCFs** in Plane-1 `Parquet` and computes **both** a **5-Fold Chromosome-CV Empirical Separability Bound** (`AUROC`, `pAUC@FP/Mb<=1`, `AUPRC`, DeLong's paired test) and a **Mechanistic Zero-Collateral Oracle Upper Bound**.
> 8. **Full FDA/CLSI/AMP/CAP/GA4GH Clinical Metric Matrix, `Youden's J Statistic`, & Non-Circular `TN` Denominators:** Reports **`Sensitivity`/`Specificity`** (gold-standard truth) vs **`PPA`/`NPA`/`OPA`** (draft/consensus/orthogonal comparators), **`Youden's J Statistic (Youden's Index)`** ($J_{\text{site}}$ on `KnownNegatives`/`WT` panels, $J_{\text{cand}}$ + $\tau^*_J$ on noisy candidate-pileup ROCs, and cost/prevalence-weighted $J_w$, guarding against degenerate `2.58 Gbp` unweighted $J_{\text{bp}}$), **`LR+`/`LR-`/`DOR`**, **`F0.5`/`F1`/`F2`**, **`Balanced Accuracy`**, **`MCC`**, **Cohen's $\kappa$**, **McNemar's test**, **Decision-Curve `Net Benefit`**, **Bayes `1%/5%/15%` prevalence `PPV`/`NPV`**, **GA4GH `GT Concordance` & `NRD`**, **`Ti/Tv` / `Het/Hom` / `Ins/Del`**, and **Clinical `TMB` (`10 mut/Mb` immunotherapy cutoff concordance)**.
> 9. **CLSI EP17-A2 `LoB`/`LoD95`/`LoQ` (vs Poisson Floor), `5×5` VAF/GA4GH Strata, Passing–Bablok / Bland–Altman / CCC, & Expressed-RNA Conditioning:** Computes Blank **`LoB`**, probit **`LoD95`** (vs exact **Poisson molecule/duplex-family floor**), and **`LoQ` (`CV <= 20%`)**, stratifies across **5 VAF bins × 5 GA4GH v3.5 strata**, computes **Passing–Bablok, Bland–Altman `LoA`, `RMSE`/`MAE`, Lin's CCC ($\rho_c$)**, **Brier/`ECE`**, and evaluates `C10-V` across All Exons vs **Expressed Callable Exons (`RNA DP >= 10`, non-`REDIportal` `A>I`)**.
> 10. **Full-Autosome Multi-Platform `Ceiling C3`, Live `-b bam1:bam2`, & Explicit `L0 vs L1 vs L2` Multi-Type Integration ROI Gate (`Gate C`):** Quantifies the complete global supply of open-access multi-type truth specimens (`12` Tier-1 non-circular consortium specimens + `5` Tier-2 consensus cell lines across `13` post-`v1.2.0` data types; `9/12` Tier-1 specimens already staged in our `48` cohorts, plus lightweight `PRJNA504037` `HCC1395/BL` RNA-Seq `~5 GiB` in Batch A for paired somatic DNA+RNA replication) and tests **`L0` (Current Naive `-b bam1:bam2` Read Pooling)** vs **`L1` (Zero-Engine-Change Native-Per-Modality Post-VCF/`.var` Merger)** vs **`L2` (In-Engine Joint Multi-Type Pileup/Realignment)** across real clinical workflows (`M1` DNA+RNA, `M2` FFPE+cfDNA-UMI, `M3` Short+Long `HiFi`/`ONT`, `M4` Capture+Amplicon/SPE, explicitly separated from `M5` consortium-only multi-short-read pairs and circular truth strata) to render a hard quantitative **`GO` / `NO-GO` verdict (`Gate C`)** on whether multi-type engine integration is worth building.
> 11. **Strict Separation of New Functionalities/Parameters vs Specific Thresholds (`REM-1` vs `REM-2` vs `REM-3A` vs `REM-3B`):** Explicitly separates recalibrating scalar thresholds on *already-shipped* parameters/presets (including `v1.2.0`'s `--umi-tag`/`--umi-duplex`, `--orientation-bias` `OBP`/`SOB`/`AF` cutoffs, and `--preset hifi|ont` defaults!) from parameter-free bugfixes and net-new `v2.0+` engine functionalities/parameters (decoupling threshold-free `$\Delta\text{AUROC}$`/`$\Delta\text{AUPRC}$` from specific cutoff sweeps).
> 12. **Uncapped Auto-Published Per-Mechanism GitHub Issues, `v2.0.0` Go/No-Go Gates, & Comprehensive `45–55` Slide Deck:** Posts every distinct root-cause mechanism as a standalone GitHub issue (**zero artificial cap**, deduplicated by `<!-- vardictrust-clinical-v2-study-id: <slug> -->`), evaluates explicit **`v2.0.0` Go/No-Go & Pareto tiering gates**, and compiles a **`45–55` slide** `.pptx`/`.odp`/`.pdf` deck covering all `16` claims.
> 13. **Pre-Eviction 4-Tier Golden, Benchmark-Slice, & CI-Portable Test Retention (`G1`–`G4`, Equivalence-Gated Before `evict-bulk`):** Before any batch's bulk CRAMs/BAMs are evicted, `golden_fixture_harvester.py` extracts, pins, and verifies **slice-vs-full-contig call equivalence** across 4 permanent golden/test tiers (`<= 22 GiB` total persistent disk): **`G1`** self-contained `<50 KiB` local-`ref.fa` CI micro-fixtures (`BAM/CRAM` + `.bed` + `.var`/`.vcf` across `VarDictJava v1.8.3` & `VarDictRust` `Arm A/B1/B2` + `truth.vcf.gz` + `golden/PROVENANCE` stanza + Rust `engine_behavior.rs` stub), **`G2`** `48`-cohort `10–100 kbp` multimodal slices pinned in a `harness/golden_store.py` schema-v2 store (`VarDictJava` + `vardictcpp` + `VarDictRust` `.var`/`.vcf` + `slices_v2_48.tsv`), **`G3`** permanent BGZF full-cohort `.vcf.gz` + `rtg`/`truvari` `{tp,fp,fn}` `Tier-3` site-list goldens, and **`G4`** `promote_to_repo_tests.py` zero-hand-edit repo promoter.

> **WARNING:**
> **31.1 GiB Host Memory Safety (`systemd-oomd` Escape), `/mnt/media_backups` Headroom, & Media-Stack Minimal Floor:**
> Live host telemetry shows `MemTotal = 31.1 GiB`, `MemAvailable ~ 11.3 GiB`, `systemd-oomd` active on `user@1000.service`, `918 GiB` free on `/mnt/media_backups` (with daily `04:10` backup jobs writing `~6 GiB/day`), and Media Stack in `minimal` mode (`plex`, `jellyfin`, `audiobookshelf`, `cloudflared`, `cabo-wedding-*` running).
> 1. Heavy Plane-1 jobs wrap in `SYSSCOPE_MEM_MAX=10G SYSSCOPE_SWAP_MAX=1G bash harness/sysscope.sh` (`system.slice`; catching cgroup OOM exit `137` per arm/chrom cleanly in `Parquet`) + `harness/courtesy.sh` (`03:40–05:15` pause).
> 2. Preflight and per-batch guards enforce `MIN_FREE_MEDIA_BACKUPS_GB=250` (`>= 320 GiB` target across all 3 batches) and renew Media Stack `minimal` outage markers (`48h` rolling TTL; `never` calling `down`).
> 3. **Local `STAR` human genome indexing (`~32 GiB` RAM) is strictly banned** (`C10` uses GIAB pre-aligned mRNA BAMs); `HiFi`/`ONT-UL` WGS BAMs strip unused `MM`/`ML` 5mC kinetics tags (`0`-diff in `VarDictRust`, verified on `chr20` before Batch A/C transcoding) when streaming into lossless `CRAM 3.1`.
> 4. **Plane 1 (Batches A, B, & C) completes 100% before Plane 2 spawns the `5` parallel SDD shard workers.**

---

## Approaches Considered (`brainstorming` Alignment)

| Approach | Summary | Tradeoffs | Verdict |
| :--- | :--- | :--- | :--- |
| **1. `/mnt/media_backups`-Isolated 3-Batch Pre-Stage (`48` Cohorts / `16` Claims) + Unmasked Full-Autosome Compute + Dual-Bound `C1/C2/C3` & `REM-1..3B` Ceiling + `5` Parallel SDD Shard Workers (Selected)** | Pre-stages all `48` datasets (`16` post-`v1.2.0` claims × `3`) across Batches A (`33`), B (`11`), and C (`4`) strictly on `/mnt/media_backups` (`<=590 GiB`/batch); runs unmasked full-autosome calling (`PASS` + unfiltered `Parquet` + feature-isolation sub-arms + live short/long `-b bam1:bam2`); fans out `5` SDD shard workers (`4` waves) for 300-DPI pileups, `41+`-switch & `v1.2.0`-feature ablations, 3-category RCA, `REM-1..3B` `C1/C2/C3` ceilings, uncapped GitHub issues, and a `45–55` slide deck. | Zero `/` NVMe or `/mnt/plex*` writes; `>=320 GiB` `/mnt/media_backups` headroom; tests 100% of post-`v1.2.0` UMI, `F1R2`/`F2R1`, `hifi`/`ont`, and Wave-7 `#160` claims without shortcuts. | **ADOPTED** |
| **2. Freeze Study at `v1.1.0` `12` Claims (`36` Cohorts)** | Evaluate only pre-`v1.2.0` `12` modalities and treat UMI, `--orientation-bias`, and `--preset hifi\|ont` purely as hypothetical unimplemented features. | Obsolete as soon as `v1.2.0` (`PR 1`–`PR 3`) lands on `main`; leaves 4 headline `README.md` clinical claims untested before `v2.0.0`. | **Rejected** |
| **3. Single-Shot Raw `.bam` Download (`48` Cohorts = `~5.4 TiB`)** | Download all 48 raw short- and long-read BAMs simultaneously before compute. | Overflows `918 GiB` `/mnt/media_backups` by `6×`. | **Rejected** |

---

## Global Constraints

- **Zero Impact on Active Repo Work & Root/Plex Disks:** Execute exclusively inside `STUDY_WORKTREE_DIR=/mnt/media_backups/VarDictRust-clinical-v2-study` (`feat/clinical-v2-study`, Draft PR [#170](https://github.com/palakpsheth/VarDictRust/pull/170)) and `STUDY_CACHE_DIR=/mnt/media_backups/vardictrust-clinical-v2-study-cache` (`TMPDIR="$STUDY_CACHE_DIR/tmp"`), keeping `>= 250 GiB` free on `/mnt/media_backups` and leaving `/mnt/media_backups/VarDictRust`, `/`, and `/mnt/plex*` untouched.
- **Future-`main` (`v1.2.0+` / `v2.0.0-rc*`) Generalization Invariant:** Zero hardcoded version strings, commit SHAs, test counts, CLI flag counts (`92` vs `95+`), or `CompatProfile` switch counts (`38` vs `41+`). Always pass explicit `--compat=vardictjava` (`Arm A`) and `--compat=off` (`Arm B1`), reflect `CompatProfile` fields (`CompatProfile::all_switches()` / `from_mask(u64)`) from `crates/vardictrust-core/src/config.rs` via `rust_ablator/build.rs`, probe `vardictrust --help` for `--umi-tag`, `--umi-duplex`, `--orientation-bias`, `--preset hifi|ont`, and any newer `--pon`/`--hotspot` flags, diff `origin/main:README.md` claims at preflight, and handle `0`-row RCA categories gracefully.
- **Subagent Model & Concurrency Lock (`Max 5`):** Every `invoke_subagent` call **must** set `Model: "inherit"` (`Gemini 4 Carbon (High)`). Code-writing SDD tasks (`Tasks 1–5, 7`) run `1` implementer at a time; Plane-2 cognitive shard workers (`Task 6 Step 5`) run at **`SDD_MAX_WORKERS=5`** (`4` waves across `C01..C16`) and **never** run `git add` or `git commit`.
- **Git, Docs-Site & Provenance Hygiene (`AGENTS.md §§0, 0b, 0c, 18`):** Register `"benchmarks/clinical-v2-study/"` in `prepare_docs_site.py:EXCLUDED_DIRS` / `zensical.toml` `not_in_nav`, ignore binary `.pptx`/`.odp`/`.pdf`/`.png`/`.html`/`.vcf*` via `benchmarks/clinical-v2-study/.gitignore`, sanitize local paths in tracked `.tsv`/`.json` summaries, **ban `fixtures/micro/micro.bam` and synthetic toy sequences from all new tests**, and require live-verified open-access URLs + `Real-data provenance:` citations everywhere.

---

## Review Focus

1. **De-Confounded Isolation of `v1.2.0` Features (`C13` UMI, `C14` Orientation Bias, `C15`/`C16` `hifi`/`ont`, & Wave-7 `#160` Switches `39..41`):**
   - On **`C13` (UMI/Duplex)**, running only `Arm A` vs `--preset ctdna --umi-tag RX` would confound `CompatProfile` fixes with `StreamingUmiCollapser`. `caller_arms.py` therefore runs: `Arm A` (`--compat=vardictjava` raw), `Arm B1_no_umi` (`--compat=off --vcf-all-alleles`), `Arm B1_umi` (`--compat=off --vcf-all-alleles --umi-tag RX [--umi-duplex]`), `Arm B2` (`--preset ctdna|amplicon [-sp] --umi-tag RX [--umi-duplex] --vcf-all-alleles`), **and** an orthogonal `fgbio`/`umi_tools`-precollapsed BAM sub-arm to benchmark `StreamingUmiCollapser` directly against external consensus tools (plus testing `-u` `Switch 34` + `ReadOrientation::DuplexBalanced` neutrality under `--orientation-bias`!).
   - On **`C14` (Orientation Bias)**, runs `Arm A`, `Arm B1_no_ob` (`--compat=off`), `Arm B1_ob` (`--compat=off --orientation-bias`), and `Arm B2` (`--preset wes|ctdna --orientation-bias`), extracting `INFO/OBP`, `INFO/SOB`, and `FORMAT/F1R2,F2R1` (`Number=R` cardinality audited on `ALT="."` too!) to run full `REM-1` threshold sweeps over `v1.2.0`'s hardcoded `(AF < 0.10, SOB >= 0.80, OBP < 0.01)` rule vs `REM-3A/3B` trinucleotide Beta-Binomial priors.
   - On **`C15` (`--preset hifi`) & `C16` (`--preset ont`)**, runs `Arm A` (`--compat=vardictjava` — quantifying `=`/`X` & dual-soft-clip drops), `Arm B1` (bare `--compat=off --vcf-all-alleles` — isolating `eqx_cigar_read_length` alone), and `Arm B2` (`--preset hifi|ont --vcf-all-alleles`, plus `-f 0.01` on somatic `C15-D3`/`C16-D2` — isolating `MAX_LONG_READ_SCLIP_BASES=2048`, `indel_size=2000`, `tile_halo_bp=25000`, and `ONT-UL` overhang reference chunking!).
   - On **`C01`, `C03`, `C07`, `C08`**, `rust_ablator` explicitly attributes Wave-7 switches `39..41` (`somatic_loh_homozygous_alt` against `HG008`/`SEQC2` CNV/LOH truth, `mnp_exact_right_fold` on cis/trans MNVs, and `strict_unspanned_lgins_stitch` on *BRCA2* adapter chimeras vs *FLT3*-ITDs).
2. **3-Batch `/mnt/media_backups`-Only Co-Resident Multi-Platform Layout (`<= 590 GiB`/batch):** Keeps peak disk strictly `<= 590 GiB` (`>= 320 GiB` free headroom on `/mnt/media_backups`) across all `48` datasets while guaranteeing co-residence for every live full-autosome `-b bam1:bam2` run (`HG002` short+HiFi+`ONT-UL` in Batch A; `HG008` `Illumina`+`Onso`+`AVITI`+`Axelios` in Batch B; `HG008` `Illumina`+`HiFi`+`ONT`+`Ultima` in Batch C).
3. **Unfiltered Candidate Retention, Non-Circular FDA/CLSI Metrics, & `Youden's J` Appropriateness:** Never passes `--pass-only` in Plane 1; computes `Sens/Spec` vs `PPA/NPA`/`OPA`, non-circular `Spec_site`/`NPA_site` + `Youden's J_site`, discovery `FP/Mb` + `Spec_bp`, noisy-pileup `TNR_cand` + `Youden's J_cand` ($\tau^*_J$) + Weighted $J_w$, `LR+`/`LR-`/`DOR`, `1/5/15%` `PPV/NPV`, `TMB` (`10 mut/Mb` cutoff), `LoB`/`LoD95`/`LoQ`, Passing–Bablok / Bland–Altman `LoA`, and DeLong/McNemar paired tests.
4. **Strict 4-Way Remediation Decomposition (`REM-1` vs `REM-2` vs `REM-3A` vs `REM-3B`):** Separates recalibrating scalar thresholds of shipped `v1.2.0` flags/presets (`--umi-tag`, `--orientation-bias`, `--preset wgs|wes|amplicon|ctdna|hifi|ont`) from parameter-free engine mechanics and net-new `v2.0.0+` functionalities/parameters across all waterfalls, GitHub issues, and slides.

---

## 1. Hardware & Storage Budget, Future-`main` Generalization, & Two-Plane SDD Architecture

### 1.1 Measured Host & `/mnt/media_backups`-Only 3-Batch Operating Envelope

| Resource | Live Measured Host State | Hardened `48`-Cohort `/mnt/media_backups` Envelope | Enforcement Mechanism |
| :--- | :--- | :--- | :--- |
| **CPU** | `i7-13700H` (`14c / 20t`, AVX2) | Plane 1: `-th 8` (`<=100×` short-read WGS/WES), `-th 4 --tile-size 500000` (`>120×` WGS / `--preset hifi\|ont`); Plane 2 ablator: `-th 1` | Explicit `-th` + `RAYON_NUM_THREADS` |
| **RAM & Cgroup** | `31.1 GiB` total, `~11.3 GiB` avail (`systemd-oomd` on `user@1000.service`) | **Single Global Compute Pool `<= 10 GiB`** inside `system.slice` (`MemoryMax=10G`, `MemorySwapMax=1G`, catching exit `137` per arm/chrom); `rtg` `RTG_MEM=2G -T 2`; `bwa -t 4 \| samtools sort -@ 2 -m 512M`; `minimap2 -I 2G -K 200M -t 4`; `fgbio -Xmx3g` | `harness/sysscope.sh` + `/dev/shm/vardictrust_v2_locks/` `flock` |
| **Disk (`/mnt/media_backups` ONLY)** | `918 GiB` free on `/mnt/media_backups` (`168 GiB` already in `scratch/g4`; `/` NVMe & `/mnt/plex*` off-limits) | **3-Batch Pre-Stage + Pre-Eviction Golden Harvest:** Batch A `~565 GiB` $\to$ compute $\to$ **harvest & verify `G1–G3` goldens/slices** $\to$ evict bulk CRAMs $\to$ Batch B `~580 GiB` $\to$ compute $\to$ **harvest `G1–G3`** $\to$ evict bulk CRAMs (keep `HG008` ILMN anchor) $\to$ Batch C `~590 GiB` $\to$ compute $\to$ **harvest `G1–G3`** $\to$ evict bulk; persistent `Parquet` + `G1–G3` goldens/slices (`~20 GiB`) + deliverables `< 115 GiB` (`>= 310 GiB` free headroom!) | `MIN_FREE_MEDIA_BACKUPS_GB=250` + pre-eviction `SliceEquivalenceGate` |
| **Unmasked Runtime & Resilience** | Unmasked full contigs across all `48` cohorts, feature-isolation sub-arms, dilutions, & `-b b1:b2` arms (`~260–420+ h` Plane 1 + `~4 h` Plane 2 across `4` SDD waves) | Per-`(batch, dataset_id, arm_id, chrom)` atomic checkpoint + `03:40–05:15` pause (protecting `04:10` `/mnt/media_backups` daily backup) + `48h` Media-Stack `minimal` TTL renewal | `CheckpointLedger` (`flock` + `mkstemp` + `fsync`) |

### 1.2 Two-Plane Execution & Theoretical Ceiling Flow (`16` Claims / `48` Datasets)

```mermaid
flowchart TD
    subgraph Prep ["Phase 0–1: /mnt/media_backups Worktree (#170), uv Python 3.13 Venv & v1.2.0+ Introspector"]
        WT["External Worktree (/mnt/media_backups/VarDictRust-clinical-v2-study)\n+ Cache (/mnt/media_backups/vardictrust-clinical-v2-study-cache)"] --> INTRO["engine_introspector.py + rust_ablator/build.rs:\nReflect 41+ CompatProfile Switches, Probe --umi-tag/--umi-duplex,\n--orientation-bias, --preset hifi|ont (95+ flags), & README Claims"]
    end

    subgraph Plane1 ["Plane 1: 3-Batch Pre-Stage -> Unmasked Compute -> Pre-Eviction Golden/Slice Harvest (<=10 GiB)"]
        INTRO --> BA["Batch A Pre-Stage (33/48 + HCC1395 RNA, ~565 GiB) -> Unmasked chr1..22 [+XY]\n-> Harvest & Equivalence-Verify G1-G3 Goldens/Slices -> Evict Bulk"]
        BA --> BB["Batch B Pre-Stage (11/48 HG003/005 + HG008 Short-Read, ~580 GiB) -> Unmasked chr1..22 [+X]\n-> Harvest & Equivalence-Verify G1-G3 Goldens/Slices -> Keep HG008 ILMN Anchor & Evict Rest"]
        BB --> BC["Batch C Pre-Stage (4/48 HG008 Ultima/HiFi/ONT/ONT-UL + Anchor, ~590 GiB) -> Unmasked chr1..22 [+X]\n-> Harvest & Equivalence-Verify G1-G3 Goldens/Slices -> Evict Bulk"]
    end

    subgraph Plane2 ["Plane 2: SDD_MAX_WORKERS=5 Parallel Shard Subagents (4 Waves: C01..C05, C06..C10, C11..C15, C16)"]
        BC --> W1["5 Parallel SDD Shard Workers (Model: inherit, No Git Commits)"]
        W1 --> VIZ["300-DPI IGV-Style Pileup PNGs/SVGs (UMI/F1R2-F2R1/Long-Read Tracks)\n+ igv-reports HTML + Dynamic 41+-Switch & Feature Ablation"]
        VIZ --> RCA["3-Category RCA (IMP-*, REG-*, GAP-*) + REM-1..3B & C1/C2/C3 Ceiling:\n5-Fold Chrom-CV AUROC/pAUC/AUPRC + Youden's J/Jw + LoB/LoD95/LoQ + TMB"]
    end

    subgraph Synth ["Phase 4: Uncapped Per-Mechanism GitHub Issues, v2.0.0 Verdict & 45–55 Slide Deck"]
        RCA --> ISS["Cold-Tempdir Repro Check -> Auto-Post Uncapped Issues\n(Separated by REM-1 Existing-Param Thresholds vs REM-3A/3B New Params)"]
        ISS --> DECK["Comprehensive 45–55 Slide 16:9 Deck (.pptx + LibreOffice .odp/.pdf)\nCovering All 16 Claims, ROC/PR, LoD95, C1/C2/C3 Waterfalls & v2.0.0 Verdict"]
    end
```

---

## 2. Comprehensive Post-`v1.2.0` `README.md` Scan & 48 Globally Unique Verified Public Datasets (`16 × 3`)

Every row uses a **globally unique sequencing library (`48/48`, zero cross-claim dataset reuse)**, **100% live-verified open-access HTTP/FTP/ENA URLs**, explicit FDA/CLSI regulatory metric class (**`Sens/Spec`** vs **`PPA/NPA`**), `/mnt/media_backups` offline pre-stage batch (`A`, `B`, or `C`), and **unmasked full contigs (`chr1..22` [+`X/Y`])**:

| Claim ID & Post-`v1.2.0` `README.md` Surface | Dataset ID & Batch | Cohort, Specimen & Release Recency | Platform, Ref & Regulatory Class | Verified Open-Access Alignment / Read Source | Verified Ground Truth, Strata & Evaluator | Unmasked Scope |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`C01` Germline Short-Read WGS**<br>(`SimpleMode`, `--preset wgs`, SNV/Indel/MNV/`CMRG`, Wave-7 `Switch 40 mnp_exact_right_fold`, `-b b1:b2`, `-t`) | `C01-D1` (`Batch A`) | **GIAB `HG002`** Ashkenazi Son WGS (**2024-09 / 2026 T2T**) | Element AVITI `80×` (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../HG002_NA24385_son/Element_AVITI_20240920/HG002_Element-StdInsert_80x_GRCh38-GIABv3.{bam,bam.bai}` | **NIST GIAB `v5.0q` (`T2T-Q100`) `smvar` + `CMRG v1.00` + `chrXY v1.0` + GA4GH `v3.5`** (`rtg vcfeval`) | **Unmasked `chr1..22,X,Y`** |
| | `C01-D2` (`Batch A`) | **GIAB `HG005`** Han Chinese Son WGS (**2024-09**) | Element AVITI `78×` (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../ChineseTrio/HG005_NA24631_son/Element_AVITI_20240920/HG005_Element-StdInsert_78x_GRCh38-GIABv3.{bam,bam.bai}` | **NIST GIAB `HG005 v4.2.1` + GA4GH `v3.5` (`MHC`/`HLA-*`)** (`rtg vcfeval`) | **Unmasked `chr1..22`** |
| | `C01-D3` (`Batch A`) | **GIAB `HG004`** Ashkenazi Mother WGS (**2023/2024**) | Illumina `2×250 bp` (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../AshkenazimTrio/HG004_NA24143_mother/NIST_Illumina_2x250bps/novoalign_bams/HG004.GRCh38.2x250.{bam,bai}` | **NIST GIAB `HG004 v4.2.1` + GA4GH `v3.5` TandemRepeats** (`rtg vcfeval`) | **Unmasked `chr1..22`** |
| **`C02` Germline WES / Capture**<br>(`SimpleMode`, `--preset wes`, `-3`) | `C02-D1` (`Batch A`) | **GIAB `HG002`** RNU + Extended WES (**2026-09**) | MGI DNBSEQ-G50 WES (`GRCh38_GIABv3`, **`Sens/Spec`**) | ENA `PRJDB37987` (`DRR792289` FASTQ $\to$ `bwa mem` native BAM) | **NIST `HG002 v5.0q` ∩ (`GRCh38_refseq_cds.bed.gz` ∪ GENCODE `snRNA`)** (`rtg vcfeval`) | **Full Extended WES** |
| | `C02-D2` (`Batch A`) | **GIAB `HG001` (`NA12878`)** Extended WES (**2026-09**) | MGI DNBSEQ-G50 WES (`GRCh38_GIABv3`, **`Sens/Spec`**) | ENA `PRJDB37987` (`DRR1045491` FASTQ $\to$ `bwa mem` native BAM) | **NIST `HG001 v4.2.1` GRCh38 ∩ `GRCh38_refseq_cds.bed.gz`** (`rtg vcfeval`) | **Full Extended WES** |
| | `C02-D3` (`Batch A`) | **GIAB `HG005`** Clinical WES (GRCh37 surface) | SureSelect V5 WES (`GRCh37`, **`Sens/Spec`**) | GIAB FTP `.../ChineseTrio/HG005_NA24631_son/OsloUniversityHospital_Exome/*.markDup.{bam,bai}` | **NIST `HG005 GRCh37 v4.2.1` ∩ `GRCh37` RefSeq CDS BED** (`rtg vcfeval`) | **Full WES (`1..22`)** |
| **`C03` Paired Somatic WGS & LOH**<br>(`SomaticMode`, `--preset wgs` [raw & `-f 0.01`], `--paired-strict`, Purity/Ploidy/CCF, Wave-7 **`Switch 39 somatic_loh_homozygous_alt`**) | `C03-D1` (`Batch B`) | **Cancer GIAB `HG008-T / HG008-N-D`** PDAC + `p2`/`p13` Passages (**2026-10**) | NovaSeq `195×/169×` + `p2`/`p13` (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `data_somatic/HG008/` (`195×/169×` + `other_passages/BCM_ILMN-HG008Tp{2,13}_20250521/*.cram`) | **NIST `HG008-T v0.4` (`2026-10-06`) + `V0.6` Clonal BED + CNV/LOH `calls.bedpe`** (`rtg vcfeval` + `TMB`) | **Unmasked `chr1..22,X` (all arms & passages)** |
| | `C03-D2` (`Batch A`) | **FDA SEQC2 `HCC1395 / HCC1395BL`** WGS + `SPP` Purity Titration (`100%→5%`) | Illumina WGS `ploidy ~2.85` (`GRCh38.d1.vd1`, **`Sens/Spec` + `LoD95`**) | NCBI SEQC2 FTP `.../data/WGS/WGS_IL_{T,N}_1.bwa.dedup.{bam,bai}` (+ `50%/20%/10%/5%` unmasked CRAM admixtures) | **FDA SEQC2 `v1.2.1` HC sSNV + sINDEL** (`rtg vcfeval` + `LoD95` + `TMB`) | **Unmasked `chr1..22,X` (`100%` + `4` dilutions)** |
| | `C03-D3` (`Batch A`) | **Hartwig `COLO829T / COLO829R`** Melanoma WGS + `20%/10%` Admixtures | HiSeq X Ten WGS (`GRCh37`, **`PPA/NPA` + `LoD95`**) | ENA `PRJEB27698` (`ERR2752450` \| `ERR2752449` + unmasked `20%/10%` admixtures) | **NYGC `COLO-829` HC Somatic VCF** (lifted to `GRCh37` + `LoD95` + `TMB`) | **Unmasked `1..22,X,Y` (`100%` + dilutions)** |
| **`C04` Somatic WES, Broad Capture & Tumor-Only**<br>(`SomaticMode`, `--preset wes`, `-u`/`-UN`, Tumor-Only + `C2` `gnomAD`/PoN) | `C04-D1` (`Batch A`) | **FDA SEQC2 `HCC1395 / HCC1395BL` Illumina Center** Fresh WES | SureSelect V6 `300×/100×` (`GRCh38.d1.vd1`, **`Sens/Spec`**) | `scratch/g4/seqc2/HCC1395{,BL}.bam` (`.../WES/WES_IL_{T,N}_1.bwa.dedup.{bam,bai}`) | **FDA SEQC2 `v1.2.1` Exome HC Truth** (paired + tumor-only + `C2` `gnomAD`/PoN + `10 mut/Mb` `TMB`) | **Full WES (`chr1..22,X`)** |
| | `C04-D2` (`Batch A`) | **FDA SEQC2 `HCC1395 / HCC1395BL` Fudan Center** Independent WES | Independent Capture WES (`GRCh38.d1.vd1`, **`Sens/Spec`**) | NCBI SEQC2 FTP `.../data/WES/WES_FD_{T,N}_1.bwa.dedup.{bam,bai}` (`3.61 + 3.43 GiB`) | **FDA SEQC2 `v1.2.1` Exome HC Truth** (`-u` vs `-UN`, paired + tumor-only + `TMB`) | **Full WES (`chr1..22,X`)** |
| | `C04-D3` (`Batch A`) | **SEQC2 Oncopanel Roche SeqCap EZ PanCancer (`ROC1`)** (**2022**) | NovaSeq Capture (`GRCh38.d1.vd1`, **`Sens/Spec` + `Spec_site` + `J_site`**) | ENA `SRP295113` (`SRR13386727` `Sample A` vs `SRR13386700` `Sample B` native BAMs) | **Figshare `ROC_hg38.bed` + `KnownPositives` & `KnownNegatives` (`J_site` + `1/5/15% PPV/NPV`)** | **Full Panel (`chr1..22,X`)** |
| **`C05` Two-Primer PCR Amplicon Panels**<br>(`AmpliconMode` `-a 10:0.95`, `--preset amplicon`, `AMPBIAS`, single & paired) | `C05-D1` (`Batch A`) | **SEQC2 Oncopanel Illumina PE Two-Primer Amplicon** (**2022**) | Illumina PE Amplicon (`GRCh38.d1.vd1`, **`Sens/Spec` + `J_site`**) | ENA `SRP295113` (`SRR13289946` / `SRR13289937` + `ilm_twoprimer_grch38.amp8.bed`) | **SEQC2 `KnownPositives` & `KnownNegatives`** (`Spec_site`, `J_site`, `FP/Mb`, single & paired) | **Full Panel** |
| | `C05-D2` (`Batch A`) | **SEQC2 Oncopanel Ion AmpliSeq S5 XL Homopolymer Panel** (**2022**) | Ion Torrent Amplicon (`GRCh38.d1.vd1`, **`Sens/Spec` + `J_site`**) | ENA `SRP295113` (`SRR13169349` / `SRR13169319` + `tfs_iontorrent_grch38.amp8.bed`) | **SEQC2 `KnownPositives` & `KnownNegatives`** (`#402` homopolymer + `C1` flow-indel ceiling) | **Full Panel** |
| | `C05-D3` (`Batch A`) | **FDA SEQC2 `HCC1395 / HCC1395BL` Oncology AmpliSeq** | AmpliSeq BAMs (`GRCh38.d1.vd1`, **`Sens/Spec`**) | NCBI SEQC2 FTP `.../AmpliSeq_bams/AmpliSeq.bwa.HCC1395{,BL}_1.{bam,bai}` (+ 8-col BED) | **FDA SEQC2 `v1.2.1` Truth ∩ AmpliSeq Insert BED** (`rtg vcfeval` + `1/5/15% PPV/NPV`) | **Full Panel** |
| **`C06` Single-Primer Extension (`-sp`)**<br>(`QIAseq V3` / `ArcherDX`, `--preset amplicon -sp`, single & paired) | `C06-D1` (`Batch A`) | **SEQC2 QIAGEN `QIAseq V3` Solid-Tumor SPE Panel** (`A` vs `B`, **2022**) | QIAseq V3 SPE (`GRCh38.d1.vd1`, **`Sens/Spec` + `J_site`**) | ENA `SRP295113` (`SRR13224707` `SampleA_QGN1` / `SRR13224695` `SampleB_QGN1` + `qiaseq_spe_grch38.amp8.bed`) | **SEQC2 `KnownPositives` & `KnownNegatives`** (`-sp` vs non-`-sp`, single & paired) | **Full Panel** |
| | `C06-D2` (`Batch A`) | **ArcherDX *VariantPlex Myeloid* SPE Titration on `HD829`** (**2025**) | ArcherDX SPE (`GRCh38.d1.vd1`, **`Sens/Spec` + `LoD95` + CCC**) | ENA `PRJNA1215026` (`SRR32106250` `1.56%`, `SRR32106251` `3.13%`, `SRR32106257` `6.25%` + 8-col SPE BED) | **Certified Horizon `HD829` Myeloid SNV/Indel/*FLT3*-ITD Truth** (`LoD95` + Passing–Bablok/CCC) | **Full Panel** |
| | `C06-D3` (`Batch A`) | **SEQC2 `AccuGenomics` Spike-In SPE (`SampleAIS_QG` vs `SampleC_QGN1`)** (**2022**) | QIAseq SPE + IS (`GRCh38.d1.vd1`, **`Sens/Spec` + `J_site`**) | ENA `SRP295113` (`SRR13224682` `SampleAIS_QG` vs `SRR13224714` `SampleC_QGN1` + 8-col SPE BED) | **Figshare `13511829.v4` `Sample A`/Spike-In Truth & `Sample C` WT `Spec_site`** | **Full Panel** |
| **`C07` Liquid-Biopsy ctDNA / MRD**<br>(`--preset ctdna`, `--adaptor`, Wave-7 **`Switch 41`**, `0.1%–5%` VAF) | `C07-D1` (`Batch A`) | **Horizon `HD776–HD780` cfDNA Titration (`5%→0.1%` & `0% WT`)** | AVENIO ctDNA (`GRCh38.d1.vd1`, **`Sens/Spec` + `J_site` + `LoD95`**) | ENA `PRJNA663929` (`SRR12656960` `5%`, `...57` `1%`, `...47` `0.5%`, `...53` `0.1%`, `...62` `0% WT`) | **Certified `HD780` Truth & `0% WT` Blank (`LoB` + Probit `LoD95`/`LoQ` vs Poisson Floor)** | **Full Panel (`5` levels)** |
| | `C07-D2` (`Batch A`) | **FDA SEQC2 ctDNA Low-VAF `SampleAC5_RO`** + *BRCA2* Chimera (**2022**) | Roche Deep ctDNA (`GRCh38.d1.vd1`, **`Sens/Spec` + `LoD95`**) | ENA `SRP295113` (`SRR13386663` `SampleAC5_RO`) + `PolinaBevad` `brca2_adaptor` | **Figshare `13511829.v4` Dilution Truth & Adapter-Chimera `TN` (`Switch 19` + `Switch 41`)** | **Full Panel** |
| | `C07-D3` (`Batch A`) | **FDA SEQC2 Burning Rock (`BRP`) Ultra-Deep ctDNA (`AC5` vs `WT C`)** (**2022**) | Burning Rock ctDNA (`GRCh38.d1.vd1`, **`Sens/Spec` + `J_site` + `LoD95`**) | ENA `SRP295113` (`SRR13167092` `SampleAC5_BR` vs `SRR13167060` `SampleC_BRP1` WT) | **Figshare `13511829.v4` Dilution Truth & `Sample C` Blank (`LoB`/`LoD95` + Decision-Curve `NB`)** | **Full Panel** |
| **`C08` Structural Variants & *FLT3*-ITD**<br>(`<DEL>`, `<DUP>`, `<INV>`, `<INS>`, `-L`, Wave-7 **`Switch 41`**) | `C08-D1` (`Batch B`) | **Cancer GIAB `HG008-T / HG008-N` Somatic SV `V0.6`** (**2026-09 / 2026-10**) | Hartwig Roche `Axelios-1` `119×/44×` (`GRCh38`, **`PPA/NPA`**) | GIAB FTP `.../HG008/Liss_lab/Hartwig_Roche-Axelios1_20260904/HG008-{T_Roche-Axelios1_119X,N-D_Roche-Axelios1_44X}_GRCh38.bam` | **NIST `HG008 V0.6` `somatic-stvar_PASS.draftbenchmark.vcf.gz`** (`truvari bench`) | **Unmasked `chr1..22,X`** |
| | `C08-D2` (`Batch A`) | **UMCU / Hartwig `COLO829 / COLO829R` Somatic SV** (**2022**) | NovaSeq WGS (`GRCh37`, **`PPA/NPA`**) | ENA `PRJEB27698` (`ERR2820167` \| `ERR2820166` lossless `CRAM 3.1`) | **Valle-Inclan *Cell Genomics* 2022 `Zenodo 7515830` SV Truth** (`truvari bench`) | **Unmasked `1..22,X,Y`** |
| | `C08-D3` (`Batch A`) | **`FiLT3r` Clinical Adult AML *FLT3*-ITD Cohort** (`21–213 bp`, **2022**) | MiSeq AML Capture (`GRCh38.d1.vd1`, **`PPA/NPA` + `J_site` + CCC**) | ENA `PRJNA742684` (`SRR15006375`, `...76`, `...540` + WT `SRR15006386`) | **GitLab `filt3r` `genescan_sra_corrected.csv` ITD Lengths & ELN `0.50` Ratio Concordance** | **Full Myeloid Panel** |
| **`C09` CRISPR Editing (`-J`, `-j`)**<br>(Scalar per-target `SimpleMode` `-R ... -J <cut1> -j <flank>`) | `C09-D1` (`Batch A`) | **`CRISPECTOR` Human CD34+ HSPC Cas9 Multiplex** (*RAG1/2/EMX1*) | MiSeq rhAmpSeq (`GRCh38.d1.vd1`, **`PPA/NPA` + `J_site` + CCC**) | ENA `PRJNA630002` (`SRR11670823`–`SRR11670829` Treated + matched WT) | **Amit et al. *Nat. Commun.* 2021 (`PMC8144550`) Truth + WT `NPA_site`** (`LoB`/RMSE/CCC) | **All On/Off-Target Sites** |
| | `C09-D2` (`Batch A`) | **`CRISPResso2` Human HEK293T Cas9 Reference Suite** | Illumina Amplicon (`GRCh38.d1.vd1`, **`PPA/NPA` + `J_site` + CCC**) | ENA `PRJNA316460` (`SRR3305543`–`SRR3305546` Treated + Untreated WT) | **Clement et al. 2019 Published Allele/Indel `%` + WT `NPA_site`** (Bland–Altman/RMSE/CCC) | **All Target Sites** |
| | `C09-D3` (`Batch A`) | **Human Cas9 DNA-Repair Indel Spectrum** (HEK293/HCT116/K562) | Cas9 Amplicons (`GRCh38.d1.vd1`, **`PPA/NPA` + `J_site` + CCC**) | ENA `PRJNA326019` (`SRR3696631` WT + 12 matched Cas9 target `SRR`s) | **van Overbeek et al. *Mol. Cell* 2016 Table S3 Indel `%` + WT `NPA_site`** (RMSE/CCC) | **All Enrolled Target Sites** |
| **`C10` RNA-Seq Splicing (`-i`) & cDNA**<br>(Pre-aligned GIAB mRNA BAMs; `C10-S` `-i` & `C10-V` cDNA) | `C10-D1` (`Batch A`) | **GIAB `HG002` (`GM24385`)** Pre-Aligned mRNA-Seq (**2024/2025**) | Illumina mRNA (`GRCh38_GIABv3`, **`PPA/NPA` + CCC**) | GIAB FTP `.../HG002_NA24385_son/Google_Illumina/mRNA/alignments/hg002_gm24385.mrna.grch38.{bam,bai}` | **MAS-Seq Pigeon Junctions (`C10-S`) + `HG002 v5.0q` Exonic DNA (`C10-V`: All vs `DP>=10` non-`REDIportal`)** | **Unmasked `chr1..22,X,Y`** |
| | `C10-D2` (`Batch A`) | **GIAB `HG004` (`GM24143`)** Pre-Aligned mRNA-Seq (**2024/2025**) | Illumina mRNA (`GRCh38_GIABv3`, **`PPA/NPA` + CCC**) | GIAB FTP `.../HG004_NA24143_mother/Google_Illumina/mRNA/alignments/hg004_gm24143.mrna.grch38.{bam,bai}` | **MAS-Seq Pigeon Junctions (`C10-S`) + `HG004 v4.2.1` Exonic DNA (`C10-V`: All vs `DP>=10` non-`REDIportal`)** | **Unmasked `chr1..22,X`** |
| | `C10-D3` (`Batch A`) | **GIAB `HG005` (`GM24631`)** Pre-Aligned mRNA-Seq (**2024/2025**) | Illumina mRNA (`GRCh38_GIABv3`, **`PPA/NPA` + CCC**) | GIAB FTP `.../HG005_NA24631_son/Google_Illumina/mRNA/alignments/hg005_gm24631.mrna.grch38.{bam,bai}` | **MAS-Seq Pigeon Junctions (`C10-S`) + `HG005 v4.2.1` Exonic DNA (`C10-V`: All vs `DP>=10` non-`REDIportal`)** | **Unmasked `chr1..22`** |
| **`C11` SAM `=`/`X` Short-Read & Emerging Short-Read Chemistries**<br>(`eqx_cigar_read_length`, `Onso` SBB, `Ultima` `ppmSeq`, `AVITI`, `-b b1:b2` & `Ceiling C3`) | `C11-D1` (`Batch B`) | **Cancer GIAB `HG008-T / HG008-N-D` PacBio `Onso` SBB** (**2024-04**) | PacBio `Onso` `136×/48×` (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `.../HG008/Liss_lab/PacBio_Onso_20240415/HG008-{T_Pacbio-onso_136x,N-D_Pacbio-onso_48x}_GRCh38-GIABv3.bam` | **NIST `HG008 v0.4` Truth** (+ `minimap2 --eqx` `=`/`X` audit & live `Illumina:Onso` `-b`) | **Unmasked `chr1..22,X`** |
| | `C11-D2` (`Batch C`) | **Cancer GIAB `HG008-T / HG008-N-D` Ultima `UG100 ppmSeq`** (**2024-10**) | Ultima `ppmSeq` `157×/160×` (`GRCh38`, **`PPA/NPA`**) | GIAB FTP `.../HG008/Liss_lab/Ultima-ppmSeq-UG100-20241028/HG008-{T_Ultima_157x,N-D_Ultima_160x}_GRCh38.cram` | **NIST `HG008 v0.4` Truth** (homopolymer flow errors + live `Illumina:Ultima` `-b` & `C3` fusion) | **Unmasked `chr1..22,X`** |
| | `C11-D3` (`Batch B`) | **Cancer GIAB `HG008-T / HG008-N-D` Element `AVITI` WGS** (**2024-12**) | Element `AVITI` `111×/77×` (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `.../HG008/Liss_lab/Element-AVITI-20241216/HG008-{T_Element-StdInsert_111x,N-D_Element-StdInsert_77x}_GRCh38-GIABv3.bam` | **NIST `HG008 v0.4` Truth** (avidity homopolymer accuracy + live `Illumina:AVITI` `-b` & `C3` fusion) | **Unmasked `chr1..22,X`** |
| **`C12` Pileup QC (`-p`) & CRAM 3.0/3.1**<br>(`BAM == CRAM`, `#330`, `UB-1/2`, `.fa.gz`/`.bed.gz`, `--tbi`/`--csi`) | `C12-D1` (`Batch B`) | **Cancer GIAB `HG008-N-D` NovaSeq X `145×`** CRAM Twin + `-p` (**2025-11**) | NovaSeq X BAM + CRAM (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `.../BCM_ILMN-WGS_20251124/HG008-N-D-9a_ILMN-NovaSeqX_145X_GRCh38-GIABv3.{bam,bai}` | **Bitwise `BAM == CRAM` + `samtools depth -G 0xD04 -Q 1` (`>0`) Retention (`#330`)** | **Multi-Autosome `chr1..22` Panel** |
| | `C12-D2` (`Batch A`) | **Platinum Genomes `NA12878` `35×`** CRAM Twin + `-p` Audit | PCR-Free BAM + CRAM (`GRCh38_GIABv3`, **`Sens/Spec`**) | GCS `.../platinum/bam/NA12878.GRCh38.haplotagged.35x.{bam,bam.bai}` | **`BAM == CRAM` + `UB-1`/`UB-2` Suppression + `NIST HG001 v4.2.1` Truth** | **Multi-Autosome `chr1..22` Panel** |
| | `C12-D3` (`Batch A`) | **GIAB `HG002` Element AVITI LngInsert `34×`** `CMRG` CRAM Twin + `-p` (**2024-09**) | AVITI Long-Insert BAM + CRAM (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../Element_AVITI_20240920/HG002_Element-LngInsert_34x_GRCh38-GIABv3.{bam,bam.bai}` | **`100%` Non-`N` `0xD04` Retention Across `273` `CMRG` Genes + Live `AVITI:LngInsert` `-b`** | **All `273` `CMRG` Genes (`chr1..22`)** |
| **`C13` (`v1.2.0` Modality 13) Streaming Simplex & Duplex UMI Consensus**<br>(`--umi-tag <TAG>`, `--umi-duplex`, `##VarDictRustUmi`, `-u` & `DuplexBalanced` neutrality) | `C13-D1` (`Batch A`) | **UW `CRISPR-DS` Human *TP53* Duplex-Seq** (`PRJNA412416` — `v1.2.0` Modality 13) | MiSeq Inline Duplex UMI (`GRCh38.d1.vd1`, **`PPA/NPA` + `LoB` + CCC**) | ENA `PRJNA412416` (`SRR6109255` `PF1` & `SRR6109273` `PF3`, `10M1S+T` `RX:Z:<α>-<β>` duplex BAMs) | **Nachmanson *Genome Res.* 2018 Duplex Truth + `fgbio CallDuplexConsensusReads` Comparator** | **Full *TP53* Locus (`size 3..256+` families)** |
| | `C13-D2` (`Batch A`) | **FDA SEQC2 `IDT` xGen Dual-Index Duplex UMI ctDNA Panel** (**2022**) | NovaSeq `IDT` Duplex UMI (`GRCh38.d1.vd1`, **`Sens/Spec` + `J_site` + `LoD95`**) | ENA `SRP295113` (`SRR13240791` `SampleAC5_ID` & `SRR13240793` `SampleA_IDT1` vs `SRR13240807` `SampleB_IDT1`) | **Figshare `KnownPositives` & `KnownNegatives` (`--umi-tag RX --umi-duplex` vs uncollapsed vs `fgbio`)** | **Full Panel** |
| | `C13-D3` (`Batch A`) | **QIAGEN `QIAseq-DNA` 12-bp Simplex UMI (`NA12878` + `SampleAC5_QG`)** | MiSeq/NovaSeq `RX:Z:<12bp>` (`GRCh38.d1.vd1`, **`Sens/Spec` + `LoD95`**) | ENA `PRJNA481357` (`SRR7526730` `NA12878`) + `SRP295113` (`SRR13224697` `SampleAC5_QG` — `v1.2.0` Modality 13) | **NIST `HG001 v4.2.1` + SEQC2 `AC5` Truth (`--umi-tag RX` family-size `1..5` sweep vs `umi_tools`/`fgbio`)** | **Full Panels** |
| **`C14` (`v1.2.0` Modality 14) `F1R2`/`F2R1` Orientation Bias Filtering**<br>(`--orientation-bias`, `INFO/OBP`, `INFO/SOB`, `FORMAT/F1R2,F2R1`, `FILTER=OrientationBias`) | `C14-D1` (`Batch A`) | **FDA SEQC2 Illumina `1h/2h/6h/24h` FFPE Time-Course `HCC1395` WES** (`v1.2.0` Modality 14) | Illumina FFPE WES (`GRCh38.d1.vd1`, **`Sens/Spec` + `Ti/Tv` + `TMB`**) | NCBI SEQC2 FTP `.../data/FFX/FFX_IL_{T_1h_1,T_2h_1,T_6h_1,T_24h_1,N_24h_2}.bwa.dedup.{bam,bai}` | **FDA SEQC2 `v1.2.1` Exome Truth** (`C>T` FFPE suppression, `10 mut/Mb` `TMB` rescue, `OBP`/`SOB`/`AF` sweep) | **Full WES (`chr1..22,X` × `4` fixation times)** |
| | `C14-D2` (`Batch A`) | **FDA SEQC2 Guangzhou `24h` FFPE + Acoustic-Shear `8-oxoG` `HCC1395` WES** | Guangzhou FFPE WES (`GRCh38.d1.vd1`, **`Sens/Spec` + `Ti/Tv` + `TMB`**) | NCBI SEQC2 FTP `.../data/FFX/FFX_GZ_{T_24h_1,N_24h_1}.bwa.dedup.{bam,bai}` (`6.83 + 4.87 GiB`) | **FDA SEQC2 `v1.2.1` Exome Truth** (`G>T` `8-oxoG` + `C>T` deamination vs `C1` trinucleotide Beta-Binomial ceiling) | **Full WES (`chr1..22,X`)** |
| | `C14-D3` (`Batch A`) | **FDA SEQC2 Deep `24h` FFPE Clinical Oncopanel (`PRJNA730887`)** (`v1.2.0` Modality 14) | NovaSeq & NextSeq FFPE (`GRCh38.d1.vd1`, **`Sens/Spec` + `J_site`**) | ENA `PRJNA730887` (`SRR15202015` NovaSeq & `SRR15202206` NextSeq `24h` FFPE vs Fresh `SampleB`) | **`KnownNegatives_hg38.bed.gz` & `Sample B` Truth (`Spec_site`, `J_site`, `FP/Mb`, `OBP`/`SOB` cutoff sweep)** | **Full Panel** |
| **`C15` (`v1.2.0` Modality 15) PacBio HiFi Long-Read Calling**<br>(`--preset hifi`, `2048 bp` sclip, `indel_size=2000`, `25 kbp` halo) | `C15-D1` (`Batch A`) | **GIAB `HG002` PacBio Revio HiFi `48×`** (**2023-10**, `v1.2.0` Modality 15) | PacBio Revio HiFi (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../HG002_NA24385_son/PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.{bam,bai}` | **NIST `HG002 v5.0q` (`smvar` + `stvar` + `CMRG` + `TR`)** + live `AVITI:HiFi` `-b` & `C3` fusion | **Unmasked `chr1..22,X,Y`** |
| | `C15-D2` (`Batch B`) | **GIAB `HG003` Ashkenazi Father PacBio Revio HiFi `46×`** (**2023-10**) | PacBio Revio HiFi (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../HG003_NA24149_father/PacBio_HiFi-Revio_20231031/HG003_PacBio-HiFi-Revio_20231031_46x_GRCh38-GIABv3.{bam,bai}` | **NIST `HG003 v4.2.1` + GA4GH `v3.5` Strata** (`rtg vcfeval`, `GT_Conc`/`NRD`) | **Unmasked `chr1..22`** |
| | `C15-D3` (`Batch C`) | **Cancer GIAB `HG008-T / HG008-N-D` BCM PacBio Revio HiFi `106×/68×`** (**2024-03**) | Paired Somatic Revio HiFi (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `.../HG008/Liss_lab/BCM_Revio_20240313/HG008-{T_PacBio-HiFi-Revio_20240313_106x,N-D_PacBio-HiFi-Revio_20240313_68x}_GRCh38-GIABv3.bam` | **NIST `HG008 v0.4 smvar` + `V0.6 stvar`** (`rtg vcfeval` + `truvari` + live `Illumina:HiFi` `-b`) | **Unmasked `chr1..22,X`** |
| **`C16` (`v1.2.0` Modality 16) Oxford Nanopore & Ultra-Long `ONT-UL` Calling**<br>(`--preset ont`, `>50 kbp` overhang ref chunking, `2048 bp` sclip) | `C16-D1` (`Batch A`) | **GIAB `HG002` UCSC PromethION Ultra-Long `ONT-UL` Phased** (`v1.2.0` Modality 16) | `ONT-UL` PromethION (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../HG002_NA24385_son/UCSC_Ultralong_OxfordNanopore_Promethion/HG002_GRCh38_ONT-UL_UCSC_20200508.phased.{bam,bai}` | **NIST `HG002 v5.0q` (`smvar` + `stvar` + `CMRG`)** (`>50 kbp` overhang safety + live `AVITI:ONT-UL` `-b`) | **Unmasked `chr1..22,X,Y`** |
| | `C16-D2` (`Batch C`) | **Cancer GIAB `HG008-T / HG008-N` ONT R10.4.1 Dorado + `2024-12 ONT-UL`** (`v1.2.0` Modality 16) | ONT R10.4.1 `54×–63×/41×` (`GRCh38_GIABv3`, **`PPA/NPA`**) | GIAB FTP `Northeastern-ONT-UL-20241216/HG008-T...54x...bam` (and `UCSC_ONT_20231003` `63×`) \| `Northeastern_ONT-std_20240422/HG008-N-P...41x.bam` | **NIST `HG008 v0.4 smvar` + `V0.6 stvar`** (homopolymer indels, `SA:Z` SVs, live `Illumina:ONT` `-b`) | **Unmasked `chr1..22,X`** |
| | `C16-D3` (`Batch B`) | **GIAB `HG005` UCSC PromethION Ultra-Long `ONT-UL` Phased WGS** | `ONT-UL` PromethION (`GRCh38_GIABv3`, **`Sens/Spec`**) | GIAB FTP `.../HG005_NA24631_son/UCSC_Ultralong_OxfordNanopore_Promethion/HG005_GRCh38_ONT-UL_UCSC_20200109.phased.{bam,bai}` | **NIST `HG005 v4.2.1` + GA4GH `v3.5` (`MHC`/`HLA-*` & Homopolymers)** (`rtg vcfeval`) | **Unmasked `chr1..22`** |

---

## 3. Clinical Metrics (`Sens/Spec`, `PPA/NPA`, `Youden's J`, `LoB/LoD95/LoQ`, `TMB`, `ROC/PR`), 3-Category RCA, & Theoretical Max Ceiling Math

### 3.1 FDA/CLSI Clinical Metric Matrix, `Youden's J Statistic`, & Non-Circular Negative Denominators

1. **Modality-Matched Regulatory Nomenclature (FDA CDRH 2018 / AMP / CLSI EP12-A2):**
   - Cohorts with locked consortium/reference-material truth (`NIST GIAB v4.2.1/v5.0q`, `FDA SEQC2 v1.2.1`, `SEQC2 Oncopanel`, certified dPCR `HD829`/`HD776–780`) report **`Sensitivity` (`Recall`)** and **`Specificity`**.
   - Cohorts with draft, multi-caller consensus, or orthogonal-assay comparators (`HG008 v0.4/V0.6`, `COLO829`, `CRISPR-DS`, `FiLT3r`, `CRISPECTOR`/`CRISPResso2`/`van Overbeek`, `MAS-Seq` & RNA-vs-DNA, `CRAM`/`samtools`) report **`PPA` (Positive Percent Agreement)**, **`NPA` (Negative Percent Agreement)**, and **`OPA` (Overall Percent Agreement)**.
2. **Three Non-Circular Negative (`TN`) Denominators:**
   - **Arm-Independent Locus `Spec_site` / `NPA_site`:** Evaluated **strictly** on pre-specified negative sites (`SEQC2 KnownNegatives` in `C04-D3`, `C05-D1..D2`, `C06-D1`, `C13-D2`, `C14-D3`; `Sample C` / `0% WT` blanks in `C06-D3`, `C07-D1`, `C07-D3`; untreated `WT` controls in `C08-D3` & `C09-D1..D3`):
     $$\text{Spec}_{\text{site}} \text{ (or NPA}_{\text{site}}\text{)} = \frac{TN_{\text{known-neg}}}{TN_{\text{known-neg}} + FP_{\text{known-neg}}}$$
   - **Callable-Base `FP/Mb` & `Spec_bp` / `NPA_bp`:** Evaluated across `|eval.bed|` minus truth-variant footprint on all discovery WGS/WES/RNA/SV/Long-Read cohorts:
     $$\text{FP/Mb} = \frac{FP \times 10^6}{|\text{eval.bed}|_{\text{bp}}}, \qquad \text{Spec}_{\text{bp}} \text{ (or NPA}_{\text{bp}}\text{)} = \frac{TN_{\text{bp}}}{TN_{\text{bp}} + FP}$$
   - **Noisy Candidate-Pileup `Spec_cand` / `NPA_cand` (`TNR_cand` for `AUROC`):** Evaluated across all callable sites inside `eval.bed` with $\ge 1$ non-reference read (`ALT_raw >= 1`, $N_{\text{cand}} \sim 10^7$ per WGS) that are negative in truth:
     $$\text{TNR}_{\text{cand}} = \frac{TN_{\text{cand}}}{TN_{\text{cand}} + FP}$$
3. **`Youden's J Statistic (Youden's Index)` — Exact Clinical Appropriateness Rules & Weighted Formulation:**
   - **Definition:** $J = \text{Sens} + \text{Spec} - 1 = \text{TPR} - \text{FPR} \in [-1, 1]$ (and $J_{\text{agr}} = \text{PPA} + \text{NPA} - 1$), equal to the Two-Sample Kolmogorov–Smirnov (`KS`) maximum vertical distance from the `ROC` chance line.
   - **Where Unweighted $J$ Is Reported as Primary:** (a) **$J_{\text{site}}$** on all `13` cohorts with arm-independent `KnownNegatives` or `WT` blanks (`C04-D3`, `C05-D1..D2`, `C06-D1,D3`, `C07-D1,D3`, `C08-D3`, `C09-D1..D3`, `C13-D2`, `C14-D3`); and (b) **$J_{\text{cand}}(\tau)$ + Optimal Cutoff $\tau^*_J$** over noisy candidate loci (`ALT_raw >= 1`) across all `48` cohorts.
   - **Degeneracy Guard & Prevalence/Cost-Weighted Youden's Index ($J_w$):** Across `2.58 Gbp` callable WGS bases, $\text{Spec}_{\text{bp}} \approx 0.99999$ collapses unweighted $J_{\text{bp}} \approx \text{Sens}$. Unweighted $J_{\text{bp}}$ is **never** used to select WGS thresholds; instead, clinical threshold optimization reports **Cost/Prevalence-Weighted Youden's Index** (Perkins & Schisterman 2006 / CLSI EP24-A2):
     $$J_w(\tau) = 2\bigl(w\cdot\text{Sens}(\tau) + (1 - w)\cdot\text{Spec}(\tau)\bigr) - 1, \qquad w = \frac{\pi}{\pi + (c_{\text{FP}}/c_{\text{FN}})(1 - \pi)}$$
4. **Full Clinical Diagnostic, Predictive, & Decision-Utility Suite (CLSI EP12-A2 / CAP / AMP):**
   - **Likelihood Ratios & Odds:** $\text{LR}^+ = \text{Sens}/(1 - \text{Spec})$, $\text{LR}^- = (1 - \text{Sens})/\text{Spec}$, and $\text{DOR} = \text{LR}^+/\text{LR}^-$ (Haldane–Anscombe $+0.5$ continuity correction + Katz/Woolf log-method 95% CIs).
   - **Predictive Values, F-Beta Family & Net Benefit:** Empirical `PPV`, `NPV`, **Bayes prevalence-standardized `PPV(\pi)` and `NPV(\pi)`** at $\pi \in \{0.01, 0.05, 0.15\}$:
     $$\text{PPV}(\pi) = \frac{\text{Sens}\cdot\pi}{\text{Sens}\cdot\pi + (1 - \text{Spec})\cdot(1 - \pi)}, \qquad \text{NPV}(\pi) = \frac{\text{Spec}\cdot(1 - \pi)}{(1 - \text{Sens})\cdot\pi + \text{Spec}\cdot(1 - \pi)}$$
     plus $F_1$, **Screening Recall-Weighted $F_2$**, **Confirmatory $F_{0.5}$**, **Balanced Accuracy** $\text{BA} = (J + 1)/2$, **Fowlkes–Mallows** $\text{FM} = \sqrt{\text{PPV}\cdot\text{Sens}}$, **`MCC`**, **Cohen's $\kappa$**, and **Vickers–Elkin Decision-Curve Net Benefit** $\text{NB}(p_t) = \frac{TP}{N} - \frac{FP}{N}\frac{p_t}{1 - p_t}$.
   - **Paired Statistical Inference & Calibration:** Wilson / Clopper–Pearson 95% CIs, **McNemar's Exact Paired Test**, **DeLong's Non-Parametric Paired Test** (+ 1,000× chromosome-block bootstrap 95% CIs on $\Delta\text{AUROC}$ / $\Delta\text{AUPRC}$), and probabilistic **Brier Score** + **Expected Calibration Error (`ECE`)**.
5. **GA4GH Genomic QC Biomarkers, Clinical `TMB`, `LoB`/`LoD95`/`LoQ`, & Quantitative Agreement:**
   - **Germline Zygosity & Callset QC:** **Genotype Concordance (`GT_Conc`)**, **Non-Reference Discrepancy (`NRD`)**, **`Ti/Tv`** (tracking `C14` FFPE `C>T` & `8-oxoG` `G>T` artifact suppression!), **`Het/Hom`**, and **`Ins/Del`** (tracking `C11`/`C15`/`C16` homopolymer indel balance!).
   - **Clinical Oncology Biomarker Concordance (`TMB`, LOH, & *FLT3*-ITD Risk Tiering):** Coding/panel **`TMB` (`mut/Mb` error & `10 mut/Mb` immunotherapy cutoff misclassification)** across `C03`, `C04`, `C05`, `C06`, `C14`; **`LikelyLOH`/`StrongLOH` concordance** (`Switch 39`) against `HG008`/`SEQC2` CNV/LOH segments; and **ELN AML `0.50` *FLT3*-ITD allelic-ratio concordance** on `C08-D3`.
   - **CLSI EP17-A2 / EP06 Analytical Triad (`LoB`, `LoD95`, `LoQ`) vs Physical Poisson Floor:** Blank **`LoB`**, probit **`LoD95` (+ 95% fiducial CIs)** vs the exact **Poisson molecule / UMI-family floor**:
     $$\text{LoD}_{95,\text{physical}}(DP_{\text{mol}}) = \inf\!\left\{f \in (0,1) : 1 - \sum_{k=0}^{k_{\min}(\text{LoB})-1} \frac{(DP_{\text{mol}} f)^k e^{-DP_{\text{mol}} f}}{k!} \ge 0.95\right\}$$
     and **`LoQ` (`CV <= 20%`)**, plus **Passing–Bablok slope/intercept**, **Bland–Altman bias & 95% `LoA`**, `RMSE`, `MAE`, and **Lin's CCC ($\rho_c$)**; `C10-V` reported across both **All Exons** and **Expressed Callable Exons (`RNA DP >= 10`, non-`REDIportal` `A>I`)**.

### 3.2 3-Tier Cumulative Theoretical Max Clinical Ceiling (`C1`, `C2`, `C3`) Post-`v1.2.0`

Because `v1.2.0` (`PR 1`–`PR 3`) ships `41` `CompatProfile` switches, `StreamingUmiCollapser` (`--umi-tag`/`--umi-duplex`), Fisher `F1R2`/`F2R1` (`--orientation-bias`), and `--preset hifi|ont`, their empirical gains over `VarDictJava v1.8.3` are measured directly in **Observed `Arm B1`/`B2` (`Category 1` `IMP-*` & `Category 2` `REG-*`)**, while **`Category 3` (`GAP-*`) & Theoretical Ceilings (`C1`, `C2`, `C3`)** quantify the exact remaining clinical headroom toward `v2.0.0+`:

1. **`Ceiling C1` (Self-Contained Single-BAM/CRAM Engine Beyond `v1.2.0`):**
   - Resolves any `v1.2.0` `REG-*` regressions + optimal `REM-1` threshold calibration of `v1.2.0` flags (`--umi-tag` `min_family_size`/`max_umi_mismatches`, `--orientation-bias` `OBP`/`SOB`/`AF` cutoffs, `--preset wgs|wes|amplicon|ctdna|hifi|ont` thresholds) **plus** net-new single-BAM `v2.0.0` algorithms (`REM-3A/3B`):
     - Step-bounded 2-piece affine **`WFA2` / local haplotype graph assembly** (`#363`) + **`HP`/`PS` haplotype-tag phasing** & multi-segment **`SA:Z` split-read SV chaining** (`sawfish`/`trgt`-grade long-read & complex indel resolution);
     - Sample-level **trinucleotide-context empirical Beta-Binomial `F1R2`/`F2R1` prior** (`LearnReadOrientationModel`-grade vs `v1.2.0`'s per-site Fisher exact `OBP`);
     - **Base-quality & strand-weighted Bayesian UMI / Duplex family posterior error model** (`fgbio`/`CoderB`-grade posterior Phred propagation vs `v1.2.0`'s majority/`N`-masking consensus);
     - **Somatic tumor purity, ploidy & local copy-number (`CCF`) log-odds model** and **polymerase/flow homopolymer indel error calibration** (`#62`/`#381`).
2. **`Ceiling C2` (`C1` + External Clinical Priors):** Adds `--pon` (Panel-of-Normals), `--germline-resource` (`gnomAD` population AF), and `--hotspot` (`COSMIC`/ClinVar prior log-odds) on `C04` Tumor-Only and `C06`/`C07`/`C13` targeted/ctDNA/MRD panels.
3. **`Ceiling C3` (`C2` + Multi-Platform / Multi-Chemistry Short+Long+RNA Joint Intake):** Full-autosome chemistry-weighted joint calling across `HG002` (`AVITI + LngInsert + 2×250 + Revio HiFi + ONT-UL + mRNA`) and `HG008` (`Illumina + Axelios + Onso + AVITI + Ultima + Revio HiFi + ONT + ONT-UL`), directly benchmarked against live full-autosome `vardictrust -b bam1:bam2` naive read pooling.
4. **Irreducible Physical & Biological Floor:** Zero variant molecules (`ALT_raw == 0` with zero clip/mate/`SA:Z` signal), `DP_raw == 0` capture/expression dropout, biological RNA–DNA divergence (`ADAR` `A>I`, ASE, unexpressed genes), `p2/p13` passage drift, and verified truth-set artifacts.
5. **Dual-Bound Estimators (`ceiling_estimator.py`):** Bounded between **Estimator 1 (5-Fold Chromosome-Grouped CV Empirical Feature-Separability Bound: `AUROC`, `pAUC@FP/Mb<=1`, `AUPRC`, `Youden's J_cand`/`J_w`, `Brier`/`ECE`, constrained `Sens/PPA` at matched/target `FP/Mb`)** over $\mathcal{X}_{\text{existing}} \subset \mathcal{X}_{C1} \subset \mathcal{X}_{C2} \subset \mathcal{X}_{C3}$ unfiltered candidates and **Estimator 2 (Mechanistic Zero-Collateral Oracle Upper Bound)**.

### 3.3 Orthogonal Remediation Decomposition: New Functionalities/Parameters vs Specific Parameter Thresholds

Every classified `REG-*` and `GAP-*` finding, ceiling waterfall, GitHub issue, and slide enforces a strict 4-way split:

| Remediation Class | What Changes in `VarDictRust` | How Gain Is Quantified (De-Confounded) | GitHub Issue Routing |
| :--- | :--- | :--- | :--- |
| **`REM-1: Existing-Param / Preset Threshold Recalibration`** | **Zero new engine features or flags:** tunes scalar cutoffs on *already-shipped* `v1.2.0` parameters (`-f`/`--vcf-af`, `-r`/`--vcf-min-vd`, `-q`, `-Q`, `-P`, `-m`, `--vcf-msi`, `--vcf-pval`, `--vcf-gt-freq`, `--umi-tag` family/mismatch cutoffs, `--orientation-bias` `OBP`/`SOB`/`AF` cutoffs, `QUAL`, or `--preset wgs\|wes\|amplicon\|ctdna\|hifi\|ont` bundles). | $\Delta_{\text{thresh-existing}}$: movement **along the existing feature space's ROC/PR curve** ($\Delta\text{AUROC} = 0$, large $\Delta\text{Sens}/\text{Spec}/J/J_w/F_1/\text{PPV}$), reported as a multi-cohort threshold sensitivity sweep table. | Standalone `[existing-param-threshold]` / `[preset-calibration]` issue (never mixed into new-feature RFCs). |
| **`REM-2: Parameter-Free Engine Mechanic / Bugfix`** | Deterministic internal fix in `vardictrust-core` requiring **zero user-tunable thresholds** (`CompatProfile` schema/CIGAR/left-alignment/split-allele/LOH/MNV fixes, `SA:Z` breakpoint linking, `ONT-UL` reference chunking, `F1R2`/`F2R1` `Number=R` cardinality). | $\Delta_{\text{bugfix}}$: discrete point-jump in `(TPR, FPR)` with zero threshold degrees of freedom. | Standalone `[engine-bugfix]` / `[compat-regression]` issue. |
| **`REM-3A: Net-New Functionality / Parameter (Capability Surface)`** | Adds a **genuinely new signal, statistical model, or input parameter** beyond `v1.2.0` (e.g., trinucleotide Beta-Binomial orientation prior, Bayesian Phred UMI posterior, `WFA2` haplotype graph + `HP`/`PS` phasing, somatic `--tumor-purity`/`--tumor-ploidy` `CCF`, `--pon`/`--germline-resource`/`--hotspot`, chemistry-weighted `-b`). | $\Delta_{\text{new-func-ROC}}$: **threshold-independent outward shift of the entire ROC/PR frontier** ($\Delta\text{AUROC}$, $\Delta\text{pAUC}$, $\Delta\text{AUPRC}$ via DeLong's paired test), proving new information content before any cutoff is picked! | Standalone `[new-functionality]` / `[new-param]` issue (**Section A: Capability & Mathematical Statistic**). |
| **`REM-3B: Specific Operating Thresholds on New (or Coupled Existing) Params`** | Selects concrete scalar threshold(s) / default `--preset` values on a newly proposed parameter (`e.g., posterior log-odds cutoff`, `min duplex family depth`, `max gnomAD AF`, `WFA2 score margin`). | $\Delta_{\text{thresh-new}}$: full threshold-sweep sensitivity table (`Sens`/`PPA`, `Spec`/`NPA`, `Youden's J` / $J_w$, `PPV`/`NPV`, `FP/Mb`, `LoD95`) separating **recommended `--preset` defaults** from **tunable CLI overrides**. | Documented in **Section B: Empirical Threshold Calibration Table** of the `[new-param]` issue. |

### 3.4 Pluggable Exploratory Error-Mode Hypothesis Registry (`HP-01..HP-NN` — Designed for Iterative Expansion)

Because new error-mode hypotheses will continue to be added iteratively (`"... more to come"`), error-mode exploration is architected as a **declarative, zero-Plane-1-recompute plugin registry** (`config/error_mode_hypotheses.yaml` + `lib/hypothesis_probes.py`) operating over persisted `Parquet` locus tables, reference FASTAs, and `±500–2000 bp` mini-BAMs (`< 5 min` incremental runtime per newly added hypothesis):

1. **`HP-01` — Multi-Scale Regional GC Content, GC/AT-Skew, & CpG-Island Architecture:**
   - **Extracted Features (`forensics_extractor.py` directly from `Reference` FASTA):** Exact `GC%` across **3 nested biological scales** around every `TP`, `FP`, `FN`, and `TNR_cand` site—**`GC_51bp` (`±25 bp` polymerase footprint)**, **`GC_201bp` (`±100 bp` short-read fragment / capture probe)**, and **`GC_1001bp` (`±500 bp` amplicon / CpG-island window)**—plus **strand GC-skew** $(G - C)/(G + C)$, **AT-skew** $(A - T)/(A + T)$, and **CpG observed/expected ratio (`CpG_OE`)**, stratified into `<25%`, `25–35%`, `35–55%`, `55–65%`, `65–75%`, and `>75%` GC bins.
   - **Mechanisms Tested:** (a) Extreme high-GC (`>70%` in exon-1 CpG islands) polymerase stalling, `DP`/`QMEAN` dropout (`FN`), and `G>C` transversion `FP`s; (b) Extreme AT-rich (`<25%`) hybrid-capture dropout & `MAPQ` collapse; (c) High `|GC-skew|` causing strand-asymmetric read stalling that falsely trips VarDict's `SBF`/`BIAS` strand-bias filter (`REM-1` vs `REM-3A` GC-conditioned strand/depth model).
2. **`HP-02` — Sequence Motif, $k$-mer Spectrum, DNA Secondary Structure, & Cryptic Repeat Entropy:**
   - **Extracted Features:** Canonical **`96`-channel trinucleotide (`3-mer`) SBS context**, **`5-mer` & `7-mer` flanking motifs**, **Shannon `1/2/3-mer` linguistic entropy** (catching interrupted/imperfect low-complexity repeats missed by VarDict's exact-unit `findMSI`), **G-quadruplex (`G4`: `G3+N1-7G3+N1-7G3+N1-7G3+`) overlap**, **inverted-repeat / stem-loop hairpin folding energy proxy (`±40 bp` quasi-palindromes)**, **Cas9 `PAM` / microhomology (`MMEJ`) flank length**, and **`TSD` overlap**.
   - **Mechanisms Tested:** Separates true mutational signatures (`CpG>TpG`, `APOBEC`, `UV CC>TT` in `COLO829`) from motif-driven caller errors: Illumina `GGT`/`GGG` phased substitutions, `NpCpG` FFPE `C>T` vs `GpGpN` `8-oxoG` `G>T` (`C14`), `ONT` `5mCpG` / pore-$k$-mer errors (`C16`), quasi-palindromic hairpin template-switching creating false `Complex`/`MNV` calls in `realign_indels`/`adjust_mnp`, and interrupted-repeat indels bypassing or tripping `MSI`/`SHIFT3`.
3. **`HP-03` — Cross-Platform & Library-Prep Chemistry Bias Matrix (`10` Sequencers × `7` Prep Chemistries on Matched Genomes):**
   - **Controlled Same-Specimen Cross-Chemistry Contrasts (`HG002`, `HG005`, `HCC1395`, `COLO829`, `HG008`):** Systematically profiles error signatures and `VarDictRust` filter interactions across:
     1. **4-Color Illumina (`HiSeq`, `MiSeq`) vs 2-Color / `XLEAP-SBS` Patterned Flowcell (`NextSeq`, `NovaSeq 6000`, `NovaSeq X`):** Dark-cycle `poly-G` soft-clips/sinks, optical pad duplicates, and **quantized 4-bin Phred quality scores (`Q2/Q12/Q23/Q37`) interacting with VarDict's `-q 22.5` `HICNT`/`QMEAN` threshold boundary**!
     2. **Element `AVITI` Avidity (`StdInsert` & `LngInsert`):** Ultra-low homopolymer indel error rate where VarDict's legacy Illumina-tuned `MSI12` filter falsely rejects true `AVITI` indels (`REM-1` preset calibration!).
     3. **PacBio `Onso` (`SBB` `Q40+`) & MGI `DNBSEQ-G50` (PCR-free rolling-circle nanoballs):** Substitution vs indel `QUAL` calibration skew.
     4. **Open-Flow Chemistries (`Ultima UG100 ppmSeq` & `Ion Torrent AmpliSeq S5 XL`):** Cycle/flow-phase homopolymer length noise (`1-bp` `T_n`/`A_n` indels) vs high non-homopolymer SNV accuracy.
     5. **Roche `Axelios-1` (`SBX`, `2026-09`), PacBio `Revio HiFi` (`[AT]_n` stutter), & `ONT R10.4.1`/`ONT-UL` (asymmetric forward/reverse pore deletions & `SA:Z` split reads)**, crossed with **library prep** (`PCR-Free`, `PCR+`, `Hybrid Capture`, `2-Primer Amplicon`, `SPE -sp`, `FFPE`, `Simplex/Duplex UMI`).
4. **`HP-04..HP-NN` — Extensible Drop-In Hypothesis Protocol (`hypothesis_probes.py`):**
   - Each hypothesis entry in `config/error_mode_hypotheses.yaml` declares `(id, name, feature_extractors, strata_bins, target_error_modes, candidate_remediation_class)` and automatically produces:
     - Covariate enrichment Odds Ratios + Benjamini–Hochberg `FDR` $q$-values (`FP` vs `TP` and `FN` vs `TP` controlled for depth/VAF),
     - Stratified `Sens`/`Spec`/`PPA`/`NPA`/`Youden's J`/`FP-per-Mb`/`AUROC` curves in `results/error_mode_hypothesis_matrix.tsv`,
     - Direct ablation in `ceiling_estimator.py` testing whether the covariate yields a **threshold-free `$\Delta\text{AUROC}$`/`$\Delta\text{AUPRC}$` shift (`REM-3A` new parameter/model)** or **chemistry/context-specific preset threshold tuning (`REM-1`/`REM-3B`)**, feeding standalone GitHub issues and slide visuals.

### 3.5 Exhaustive Global Multi-Type Truth-Sample Census & Explicit Multi-Type Integration ROI Gate (`Gate C`)

To determine objectively whether engineering multi-type integration into `VarDictRust` post-`v1.2.0` is worth the `vardictrust-core` complexity, we conducted an exhaustive census across GIAB FTP (`data/`, `data_somatic/`, `data_RNAseq/`), NCBI SEQC2 FTP, ENA/SRA (`SRP295113`, `PRJNA730887`, `SRP162370`, `PRJNA504037`, `PRJNA934933`, `PRJEB27698`, `PRJNA1086849`), `Platinum Pedigree` (`v1.2`), and `SMaHT` across all **`13` distinct post-`v1.2.0` `VarDictRust`-compatible sequencing data types**:
- **Short-Read WGS (`6`):** `T01` Illumina SBS/XLEAP WGS, `T02` Element `AVITI` WGS, `T03` PacBio `Onso` SBB WGS, `T04` Ultima `UG100`/`ppmSeq` Flow WGS, `T05` MGI `DNBSEQ` WGS, `T06` Roche `Axelios-1` SBX WGS.
- **Long-Read WGS (`2`, `v1.2.0`):** `T07` PacBio `HiFi`/`Revio` (`--preset hifi`), `T08` ONT `R10.4`/`ONT-UL` (`--preset ont`).
- **Targeted / Clinical Oncology DNA (`4`, incl. `v1.2.0`):** `T09` Fresh Hybrid-Capture WES/Panel (`--preset wes`), `T10` FFPE / Oxidative-Damage WES/Panel (`--orientation-bias`), `T11` 2-Primer PCR Amplicon / SPE (`--preset amplicon [-sp]`), `T12` Simplex/Duplex UMI & ctDNA (`--preset ctdna --umi-tag [--umi-duplex]`).
- **Transcriptomics (`1`):** `T13` Spliced cDNA / mRNA-Seq (`-i`).

#### 1. Complete Global Inventory of Open-Access Truth Specimens with $\ge 2$ Supported Data Types (`12` Tier-1 + `5` Tier-2 = `17` Total Worldwide)

| Tier & Specimen / Reference Cohort | Truth Set & Circularity Profile | Post-`v1.2.0` Supported Data Types (`k / 13`) | Pairwise Type Combos $\binom{k}{2}$ | Already Staged in Our `48` Cohorts? |
| :--- | :--- | :--- | :--- | :--- |
| **Tier 1 (Germline #1): `GIAB HG002` (`GM24385`)** | `NIST v5.0q T2T-Q100` + `CMRG v1.00` + `stvar` (assembly-based; low circularity) | **`9/13`:** `T01, T02, T03, T04, T05, T07, T08, T09, T13` | `36` | **Yes — `6` types staged** (`C01-D1`, `C02-D1`, `C10-D1`, `C12-D3`, `C15-D1`, `C16-D1`) |
| **Tier 1 (Germline #2): `GIAB HG001 / NA12878`** | `NIST v4.2.1` + `2025 Platinum Pedigree v1.2` (pedigree transmission; non-circular) | **`9/13`:** `T01, T02, T05, T07, T08, T09, T11, T12, T13` | `36` | **Yes — `3` types staged** (`C02-D2`, `C12-D2`, `C13-D3`) |
| **Tier 1 (Germline #3–#4): `GIAB HG004` & `HG005`** | `NIST v4.2.1` Ashkenazi Mother & Han Chinese Son | **`7/13` each:** `T01, T02, T05, T07, T08, T09, T13` | `21 × 2 = 42` | **Yes — `HG004` (`2`), `HG005` (`4` staged)** (`C01`, `C02`, `C10`, `C16`) |
| **Tier 1 (Germline #5): `GIAB HG003`** | `NIST v4.2.1` Ashkenazi Father | **`6/13`:** `T01, T02, T05, T07, T08, T09` | `15` | **Yes — `1` staged** (`C15-D2`; + public `AVITI`/`ILMN` FTP) |
| **Tier 1 (Germline #6–#7): `GIAB HG006` & `HG007`** | `NIST v4.2.1` Han Chinese Parents | **`4/13` each:** `T01, T05, T07, T08` | `6 × 2 = 12` | Not needed (`HG001–005` cover `100%` of pairs) |
| **Tier 1 (Somatic #1): `FDA SEQC2 HCC1395 / HCC1395BL`** | `FDA SEQC2 v1.2.1` (21-center multi-platform + orthogonal capture validation; **gold standard**) | **`9/13`:** `T01` (WGS+`SPP`), `T05` (MGI), `T07` (`SRP162370`/`PRJNA1086849`), `T08` (ONT), `T09` (WES), `T10` (`1h–24h` FFPE), `T11` (AmpliSeq+Ion), `T12` (`LBP`), `T13` (`PRJNA504037` ILMN & `PRJNA934933` ONT RNA) | `36` | **Yes — `5` types staged** (`C03-D2`, `C04-D1/D2`, `C05-D3`, `C14-D1/D2`) **+ `PRJNA504037` RNA companion (`~5 GiB`, Batch A)** |
| **Tier 1 (Somatic #2): `Cancer GIAB HG008-T / HG008-N`** | `NIST Draft v0.4 smvar` + `V0.6 stvar/CNV` (`2026-10`; multi-tech consensus — **circularity-controlled**) | **`7/13`:** `T01` (`NovaSeq`/`NovaSeqX`+`p2/p13`), `T02` (`AVITI`), `T03` (`Onso`), `T04` (`Ultima`), `T06` (`Axelios-1`), `T07` (`Revio HiFi`), `T08` (`ONT`/`ONT-UL`) *(0 public RNA or UMI/FFPE)* | `21` | **Yes — `7/7` (`100%`!) staged** (`C03-D1`, `C08-D1`, `C11-D1..D3`, `C12-D1`, `C15-D3`, `C16-D2`) |
| **Tier 1 (Somatic #3): `COLO829 / COLO829BL`** | `NYGC` HC Somatic + `Valle-Inclan` PCR-validated SV truth + `SMaHT` open admixtures | **`5/13`:** `T01` (WGS), `T07` (`HiFi` `PRJNA1086849`), `T08` (`ONT` `PRJEB27698`/`PRJNA1086849`), `T09` (WES), `T13` (RNA) | `10` | **Yes — `T01` WGS (`2` independent libraries)** staged (`C03-D3`, `C08-D2`) |
| **Tier 1 (Targeted Oncology #1): `FDA SEQC2 Sample A/B/C/AC5`** | `SRP295113` + `PRJNA730887` (`KnownPositives` & `KnownNegatives` across `8` panels on identical DNA) | **`4/13` classes (`8` panels):** `T09` (Roche/TSO500), `T10` (`24h` FFPE), `T11` (ILMN 2-primer, Ion, QIAseq SPE), `T12` (`IDT` Duplex, `BRP`, `QIAseq` UMI) | `6` (`28` panel pairs) | **Yes — all `8/8` panels (`100%`!) staged** (`C04-D3`, `C05`, `C06`, `C07`, `C13`, `C14`) |
| **Tier 1 (Targeted Oncology #2): `Horizon HD776–780` & `HD829`** | Digital-PCR (`dPCR`) certified variant & WT blank reference standards | **`3/13`:** `T09` (Capture), `T11` (ArcherDX SPE / Amplicon), `T12` (`AVENIO` ctDNA UMI) | `3` | **Yes — `2` staged** (`C06-D2`, `C07-D1`) |
| **Tier 2 (Secondary Consensus): `5` `DeepSomatic` Cell Lines** (`HCC1954`, `HCC1937`, `H1437`, `H2009`, `Hs578T` + matched `BL`, `PRJNA1086849`) | Multi-platform `DeepSomatic` consensus (`2025`) — **high circularity** (truth called from the same `ILMN+HiFi+ONT` BAMs) | **`4/13` each:** `T01` (ILMN WGS), `T07` (Revio HiFi), `T08` (ONT PromethION), `T13` (PacBio Kinnex RNA) | `6 × 5 = 30` | **Excluded from primary `Gate C`** (circular consensus truth; zero non-cell-line patients) |

*Note on Excluded Cohorts:* `GIAB HG009` currently exposes raw `HG009-{T,N}_bulk` data on GIAB FTP with **no published NIST truth VCF**, and primary human tissue cohorts in `SMaHT`, `TCGA`, `PCAWG`, and `Hartwig` require **controlled-access `dbGaP`/DAC credentials** (`0` open-access primary patient truth cohorts with $\ge 2$ modalities exist publicly).

#### 2. Clinical Workflow Reality Split (`M1–M4` Real Clinical Workflows vs `M5` Benchmark-Only Pairings) & `L0 vs L1 vs L2` ROI Gate (`Gate C`)

1. **Separating Real Clinical Practice (`M1–M4`) from Consortium-Only Artifacts (`M5`):**
   - **`M1` (`Tumor/Germline DNA + Matched Spliced RNA-Seq` — High Clinical Adoption):** Routine in precision oncology (`xT+xR`-class assays) for expressed driver rescue and splice validation; tested on **`HCC1395/BL` (`C04-D1`/`C03-D2` + lightweight `PRJNA504037` `SRR9134450`/`SRR9134445` RNA companion in Batch A, `~5 GiB`)** and **`HG002/004/005` (`C01` + `C10`)**.
   - **`M2` (`Tissue FFPE WES/Panel + Matched Plasma cfDNA UMI/Duplex` — High Clinical Adoption):** Standard in longitudinal MRD and resistance monitoring; tested on **`SEQC2` (`C14-D3` `24h FFPE` + `C13-D2/D3` `IDT Duplex` / `QIAseq UMI` ctDNA)** and **`HCC1395` (`C14-D1` FFPE WES + `LBP` cfDNA)**.
   - **`M3` (`Short-Read Illumina/AVITI + Long-Read PacBio HiFi or ONT` — Rare-Disease & Cancer Center Adoption):** Short reads suppress long-read homopolymer indels while long reads span `MAPQ=0` `CMRG` dark genes & SVs; tested on **`HG002` (`C01-D1` + `C15-D1`/`C16-D1`)** and **`HG008` (`C03-D1` + `C15-D3`/`C16-D2`)**, strictly **stratified into (a) non-circular single-tech-callable regions vs (b) `CMRG` / `MAPQ=0` / SV regions** so truth-construction circularity cannot inflate ROI.
   - **`M4` (`Hybrid Capture + Orthogonal Amplicon / SPE` — Reflex Confirmation):** Tested on **`HCC1395` (`C04-D1` WES + `C05-D3` AmpliSeq)** and **`SEQC2` (`C04-D3` Roche Capture + `C06-D1` QIAseq SPE)**.
   - **`M5` (`Competing Short-Read WGS Pairings`, e.g., `Illumina + AVITI + Onso + Ultima + Axelios` — `~65%` of Public Pairs, Zero Clinical Adoption):** Valuable for `HP-03` chemistry-error attribution, **never eligible** to trigger a `GO` for multi-type clinical product work.
2. **Three-Level Architectural Comparison (`multiplatform_prototype.py` $\to$ `results/multitype_integration_roi.tsv`):**
   - **`L0` (`Current Naive vardictrust -b bam1:bam2`):** Pools reads under one global CLI config—quantifies failure modes when incompatible modalities (`DNA + -i RNA`, `FFPE --orientation-bias + --umi-duplex`, or `short + --preset ont`) share global filters and `DP`/`AF`/`SBF` denominators.
   - **`L1` (`Zero-Engine-Change Native-Per-Modality Calling + Post-VCF / .var Ensemble Merger`, `~200 LoC`):** Runs `vardictrust` independently on each modality with its **own native preset/UMI/orientation/splice flags** and merges `.var`/VCF evidence (`QUAL`/log-odds/tag annotation)—**zero risk to `vardictrust-core` single-BAM speed, memory, or parity**.
   - **`L2` (`In-Engine Cross-Modality Joint Pileup / Local Realignment Prototype`, `~2,500–4,000 LoC` Equivalent):** Tests sub-threshold read/haplotype rescue (`e.g., VD=1..2` split across modalities or hybrid short+long local `WFA2` graph assembly) over co-staged `Parquet` pileup vectors and mini-BAMs.
3. **Hard Quantitative Worth-It Decision Rule (`Gate C` in `v200_go_nogo_verdict.json`):**
   - **`GO` for `L2` In-Engine Multi-Type Integration (`v2.1+`):** **If and only if**, on $\ge 1$ **clinically real workflow (`M1`–`M4`)** replicated across $\ge 2$ independent Tier-1 specimens (on non-circular truth strata), `L2` beats **both** the best single modality **and** zero-engine-change `L1` by **$\Delta_{L2 - L1}\text{Sens/PPA} \ge +1.0\%$ at matched/lower `FP/Mb` (or $\ge 25\%$ `FP/Mb` reduction at matched `Sens/PPA`, DeLong $p < 0.01$)**.
   - **`GO` for `L1` Lightweight `merge-modalities` Subcommand/Utility ONLY (`NO-GO` on `vardictrust-core` Multi-Type Engine Changes):** If `L1` clears $\Delta\text{Sens/PPA} \ge +1.0\%$ (or rescues `CMRG`/expressed somatic drivers/MRD) over single-modality calling while $\Delta_{L2 - L1} < +1.0\%$.
   - **`NO-GO` (Defer Multi-Type Integration Entirely):** If neither `L1` nor `L2` clears the threshold on `M1–M4`, concentrating `100%` of `v2.0.0` engineering on single-BAM `Ceiling C1` improvements.

### 3.6 4-Tier Golden, Benchmark-Slice, & CI-Portable Regression-Test Retention Architecture (`G1`–`G4`, Harvested Before Bulk Eviction)

Because Batches A, B, and C evict multi-hundred-GiB raw CRAMs/BAMs between batches to fit on `/mnt/media_backups`, naive `±500 bp` screenshot mini-BAMs would lose distant discordant mates, `SA:Z` supplementary split reads, multi-ten-kbp `-i` RNA introns, UMI mate-end coordinates, overlapping amplicon neighbors, and upstream `maxReadLength` seed context—preventing downstream reuse as deterministic `VarDictRust` tests or goldens without re-downloading `>100 GiB` cohorts. To make every study finding immediately usable across all **Seven Testing Levels (`Tier-1` `.var`, `Tier-2` Oracle Differential, `Tier-3` Truth Concordance, and `Level 1` Rust CI Tests)** in [`docs/testing/test-matrix-and-ci-audit.md`](../../docs/testing/test-matrix-and-ci-audit.md), `golden_fixture_harvester.py` enforces a **hard Pre-Eviction Harvest & Equivalence Gate** (`--stage harvest-goldens --batch {A,B,C}` **must exit `0` before `--stage evict-bulk` can delete any file**):

| Saved Golden / Test Tier | Persistent Cache Location & Footprint | Exact Saved Artifacts (100% Real-Data Provenance, Zero Toy Reads) | Conservation / Oracle Gate Verified *Before* Bulk Eviction | Direct Downstream Repo Target |
| :--- | :--- | :--- | :--- | :--- |
| **`Tier G1`: CI-Portable Local-Ref Per-Mechanism Micro-Fixtures** (`~100–150` cases covering every `IMP-*`, `REG-*`, `GAP-*`, & `HP-01..NN` mechanism) | `$STUDY_CACHE_DIR/goldens/g1_ci_micro_fixtures/<slug>/` (`< 50 KiB`/case, **`< 50 MiB` total**) | Self-contained coordinate-rebased `ref.fa`+`.fai` (`0` external GB-scale FASTA needed), mate/`SA:Z`/UMI/intron-complete `tumor.bam`+`.bai` (`+ normal.bam` or `.cram`+`.crai` twin), `region.bed` (`3/4/8`-col), **all `.var` (`36/38/40/55/61/4`-col) & `.vcf` goldens** (`VarDictJava v1.8.3` oracle where supported + `VarDictRust` `Arm A`/`B1`/`B2`), locus `truth.vcf.gz`+`callable.bed`, `PROVENANCE.json` + ready-to-append `golden/PROVENANCE` stanza, & auto-generated **Rust test stub (`test_case.rs` citing `Real-data provenance:`)**. | **Two-Pass Closure + `SliceEquivalenceGate`:** Fetches primary window + discordant `(RNEXT,PNEXT)` + `SA:Z` + UMI fragment mates + `maxReadLength` seed read; re-runs `vardictrust` on the micro-fixture and asserts **exact variant/FILTER/INFO/FORMAT match** to the full-contig `Parquet` call (auto-widening halo if needed). | `crates/vardictrust-core/tests/engine_behavior.rs`, `crates/vardictrust/tests/robustness.rs`, `fixtures/<slug>/`, `golden/` (`< 50 ms` GitHub Actions CI) |
| **`Tier G2`: `48`-Cohort Multi-Kilobase `Tier-2` Multimodal Slices + `golden_store.py` Oracle Cache** (`1–2` variant-rich `10–100 kbp` slices × `48` cohorts) | `$STUDY_CACHE_DIR/goldens/g2_multimodal_48_slices/` + `$STUDY_CACHE_DIR/golden-store/` (**`~2.5–4.0 GiB` total**) | Mate/`SA:Z`/intron-complete `10–100 kbp` `.bam`/`.bai` (`+.cram`/`.crai` on `C12`), `.bed`, `truth.vcf.gz`+`.tbi`+`eval.bed`, **`harness/golden_store.py` schema-v2 pinned cells** (`VarDictJava v1.8.3` raw `.var` + `R` + `var2vcf_*.pl` [default & `-A`] + advisory `vardictcpp`), `VarDictRust` `Arm A`/`B1`/`B2` `.var` + `.vcf.gz` + `.tbi`/`.csi` + `--stats-json`, & drop-in `slices_v2_48.tsv`. | `bash harness/golden_store.sh verify` PASS + `compare_var.py` / `compare_vcf.py --strict-bytes` (`Arm A` vs `VarDictJava v1.8.3` on Java-supported modes) + `--tile-size` seam conservation check + full-contig slice equivalence PASS. | `harness/slices.tsv`, `harness/run_multimodal_slices.sh`, `harness/run_extended_coverage.sh`, `benchmarks/data/oracle-cache-v183/golden-store/` |
| **`Tier G3`: Permanent Full-Cohort Whole-Autosome `.vcf.gz` & `Tier-3` Truth Site-List Goldens** (`48` cohorts × all primary/sub-arms, **never evicted**) | `$STUDY_CACHE_DIR/goldens/g3_full_cohort_callsets/` (**`~12–18 GiB` BGZF total**) | Unfiltered BGZF-compressed `.vcf.gz` + `.tbi`/`.csi` + `--stats-json` + `rtg vcfeval` / `truvari` `{tp,fp,fn}.vcf.gz` + sorted bitwise `tp/fp/fn.sites` lists + `SHA256SUMS` across all `48` cohorts (`C01..C16`). | Verified non-empty BGZF EOF + tabix/CSI queryability + exact count reconciliation against `summary_48_datasets.tsv` (`diff tp/fp/fn.sites` baseline ready for `v2.0.0` `Level 4` truth-concordance gates). | `harness/concordance*.sh` (`Level 4` / `Tier-3` Ground Truth Concordance & `v2.0.0` diff-confinement gates) |
| **`Tier G4`: Zero-Hand-Edit Repo Test & Golden Promoter CLI** (`lib/promote_to_repo_tests.py`) | Tracked CLI in `benchmarks/clinical-v2-study/lib/` + index `results/golden_test_catalog.tsv` | Deterministic promotion tool (`--case <slug\|slice_id> --target {engine-behavior,corpus-var,multimodal-slice,golden-store}`) copying `G1` fixtures or `G2` slices/`golden-store` cells into the repo, appending `golden/PROVENANCE`, and re-verifying SHA-256 digests (`0` manual golden edits per `AGENTS.md §0b`). | Tested end-to-end in `tests/test_golden_harvester_and_promoter.py` inside a scratch worktree copy (`cargo test` + `golden_store.sh verify` `exit 0`). | One-command test & golden promotion for every `v2.0.0` bugfix / feature PR |

---

## 4. Proposed Changes (Inside External Worktree `/mnt/media_backups/VarDictRust-clinical-v2-study` on Draft PR `#170`)

### Docs-Site & Git Hygiene Guard
#### [MODIFY] [prepare_docs_site.py](../../harness/prepare_docs_site.py) & [test_docs_ui.py](../../harness/tests/test_docs_ui.py) & [zensical.toml](../../zensical.toml)
Keep `"benchmarks/clinical-v2-study/*.md"` registered in `zensical.toml` `not_in_nav` (already staged in Draft PR `#170`) and add `"benchmarks/clinical-v2-study/"` to `prepare_docs_site.py:EXCLUDED_DIRS` in Task 1 when code/data subdirectories are added.

---

### Study Infrastructure, `/mnt/media_backups` 3-Batch Pre-Stager, Golden Harvester, Ablator, Ceiling Engine & Deliverables (`benchmarks/clinical-v2-study/`)
#### [NEW] `benchmarks/clinical-v2-study/.gitignore`
Excludes binary/transient outputs (`*.pptx`, `*.odp`, `*.pdf`, `*.png`, `*.svg`, `*.html`, `*.bam*`, `*.cram*`, `*.vcf*`, `*.var*`, `*.parquet`, `*.duckdb*`, `rust_ablator/target/`), routing heavy artifacts and `G1–G3` golden/slice stores to `/mnt/media_backups/vardictrust-clinical-v2-study-cache` while tracking compact `.tsv`/`.json` summaries (`summary_48_datasets.tsv`, `golden_test_catalog.tsv`, `slices_v2_48.tsv`, `theoretical_ceiling_matrix.tsv`, `param_threshold_sweeps.tsv`, `error_mode_hypothesis_matrix.tsv`, `multitype_integration_roi.tsv`, `lod95_probit_summary.tsv`, `roc_pr_auc_summary.tsv`, `v200_go_nogo_verdict.json`, `published_github_issues.tsv`, `SHA256SUMS.tsv`).
#### [NEW] `benchmarks/clinical-v2-study/requirements.txt` & `benchmarks/clinical-v2-study/env/study-cli-tools.yml`
Pinned `uv` Python 3.13 packages (`pysam`, `truvari>=5.5`, `umi_tools`, `igv-reports`, `matplotlib`, `pillow`, `cairosvg`, `python-pptx`, `duckdb`, `pyarrow`, `scipy`, `scikit-learn`, `statsmodels`, `crispresso2`, `pytest`) + C/Java CLI recipe (`samtools`, `bcftools`, `bedtools`, `bwa`, `minimap2`, `rtg-tools=3.13`, `fgbio`, `ucsc-liftover`).
#### [NEW] `benchmarks/clinical-v2-study/rust_ablator/{Cargo.toml, build.rs, src/main.rs}`
Standalone Cargo binary reflecting all `CompatProfile` boolean switches (`41+` post-Wave-7) + `UmiConfig`/`orientation_bias`/`WorkflowPreset::{Hifi,Ont}` fields from `origin/main:crates/vardictrust-core/src/config.rs` at compile time (`only_<field>`, `without_<field>`, closure masks, and parameter-sweep grid evaluation on mini-BAMs).
#### [NEW] `benchmarks/clinical-v2-study/config/{claims_48_matrix.tsv, rca_taxonomy.json, error_mode_hypotheses.yaml}`
48-cohort registry (`C01–C16 × D1..D3`, `batch={A,B,C}`, `sequencer_chemistry`, `library_prep`, `qscore_binning_regime`, `regulatory_metric_class={SENS_SPEC,PPA_NPA}`), `IMP-*`/`REG-*`/`GAP-*` taxonomy mapped to `ceiling_tier={C1,C2,C3,FLOOR}` and `remediation_class={REM1,REM2,REM3A,REM3B}`, and declarative **Exploratory Error-Mode Hypothesis Registry** (`HP-01` GC/skew, `HP-02` motif/$k$-mer/hairpin/`G4`/entropy, `HP-03` platform/chemistry biases, + extensible `HP-04..HP-NN` slots).
#### [NEW] `benchmarks/clinical-v2-study/lib/{engine_introspector.py, resource_governor.py, cohort_stager.py, caller_arms.py, confusion_eval.py, forensics_extractor.py, golden_fixture_harvester.py, promote_to_repo_tests.py, render_pileup.py, hypothesis_probes.py, rca_classifier.py, ceiling_estimator.py, multiplatform_prototype.py, run_claim_shard.py, issue_generator.py, build_slide_deck.py}`
Modular Python 3.13 pipeline implementing `/mnt/media_backups`-isolated 3-batch offline pre-staging, unmasked full-autosome calling across all `16` modalities, **pre-eviction `G1–G4` golden/slice/micro-fixture harvesting & `golden_store.py` pinning (`golden_fixture_harvester.py` + `promote_to_repo_tests.py`)**, FDA/CLSI + `Youden's J` + `LoB/LoD95/LoQ` + `TMB` + Passing–Bablok/Bland–Altman/CCC metrics, 300-DPI pileups, `HP-01..NN` probes, `REM-1..3B` `C1/C2/C3` ceilings, `Gate C` `L0 vs L1 vs L2` multi-type ROI, uncapped per-mechanism GitHub issues, `v2.0.0` Go/No-Go verdict, and the `45–55` slide `.pptx`/`.odp`/`.pdf` deck.
#### [NEW] `benchmarks/clinical-v2-study/reproduce_study.sh` & `benchmarks/clinical-v2-study/README.md` & `benchmarks/clinical-v2-study/tests/test_*.py`
Turnkey orchestrator (`--bootstrap`, `--stage prefetch --batch {A,B,C}`, `--stage compute --batch {A,B,C}`, `--stage harvest-goldens --batch {A,B,C}`, `--stage evict-bulk --batch {A,B,C}`, `--stage rca`, `--stage publish-issues`, `--stage slides`, `--verify-only`) + Red-Green TDD pytest suites strictly on real git-tracked `VarDictJava` integration BAMs and verbatim real-data-provenance tuples (`0` synthetic `fixtures/micro/` reads).

---

## 5. Task-by-Task SDD Implementation Plan

### Task 0 (IMMEDIATE ACTION ON APPROVAL — STOP AFTER THIS TASK): Sync Expanded `16`-Claim / `48`-Cohort Plan onto Open Draft PR `#170` (`feat/clinical-v2-study`)

**Files (in existing isolated external worktree `/mnt/media_backups/VarDictRust-clinical-v2-study`):**
- Modify: `benchmarks/clinical-v2-study/STUDY_PLAN.md` (repo-link-normalized, KaTeX- & angle-bracket-escaped copy of this expanded `16`-claim / `48`-cohort study plan)

**Interfaces:**
- Updates: Live remote branch `origin/feat/clinical-v2-study` + open **GitHub Draft Pull Request [#170](https://github.com/palakpsheth/VarDictRust/pull/170)** title & body on `palakpsheth/VarDictRust`.

- [ ] **Step 1: Sync normalized `benchmarks/clinical-v2-study/STUDY_PLAN.md` in `/mnt/media_backups/VarDictRust-clinical-v2-study` and run docs/consistency/hygiene gates**

Run:
```bash
WT_DIR="/mnt/media_backups/VarDictRust-clinical-v2-study"
cd "$WT_DIR"
git add benchmarks/clinical-v2-study/STUDY_PLAN.md
python3 -m unittest harness.tests.test_docs_ui.TestMarkdownStaticHygiene
python3 harness/prepare_docs_site.py \
  && .venv/bin/zensical build --clean --strict \
  && VARDICTRUST_REQUIRE_BUILT_SITE=1 python3 -m unittest harness.tests.test_docs_ui.TestZensicalBuiltSiteHtml \
  && rm -rf .docs_staged site .cache
python3 .agents/skills/vardictrust-release/scripts/check_release_consistency.py --phase pre-tag
```
Expected: `0` errors across `TestMarkdownStaticHygiene`, `zensical build --clean --strict`, `TestZensicalBuiltSiteHtml`, and `check_release_consistency.py`.

- [ ] **Step 2: Commit atomically (zero `Co-Authored-By` trailers), push `feat/clinical-v2-study`, update Draft PR `#170` title & body via `gh api`, and stop cleanly**

Run:
```bash
cd "$WT_DIR"
git commit -m "docs(benchmarks): expand pre-v2.0.0 clinical study plan to 16 claims / 48 cohorts for v1.2.0+"
git push origin feat/clinical-v2-study
gh api -X PATCH repos/palakpsheth/VarDictRust/pulls/170 \
  -f title="feat(benchmarks): pre-v2.0.0 48-cohort (16-claim) clinical NGS benchmark, pileup RCA, and theoretical ceiling study" \
  -F body=@"$PR_BODY_SCRATCH_FILE" < /dev/null
git -C "/mnt/media_backups/VarDictRust" status --porcelain
```
Expected: Pre-commit & pre-push hooks pass; Draft PR `#170` updated cleanly on GitHub; `/mnt/media_backups/VarDictRust` `git status --porcelain` empty. **STOP HERE until the owner triggers deferred pre-`v2.0.0` study execution (`Tasks 1–7`) after `v1.2.0` PR 3 merges.**

---

### Task 1 (DEFERRED POST-`v1.2.0` / PRE-`v2.0.0` STUDY START — ON `feat/clinical-v2-study`): Rebase onto Latest `origin/main`, `/mnt/media_backups` Cache/`uv` Bootstrap, `v1.2.0+` Introspector, & `sysscope` Governor

**Files:**
- Modify (on `feat/clinical-v2-study`): `harness/prepare_docs_site.py`, `harness/tests/test_docs_ui.py`
- Create: `benchmarks/clinical-v2-study/{.gitignore, requirements.txt, env/study-cli-tools.yml}`
- Create: `benchmarks/clinical-v2-study/lib/{__init__.py, engine_introspector.py, resource_governor.py}`
- Test: `benchmarks/clinical-v2-study/tests/test_introspector_and_governor.py`

**Interfaces:**
- Produces:
  - `introspect_main_head(repo_root: Path, bin_path: Path) -> EngineCapabilities` (reflects all `41+` `CompatProfile` fields + `UmiConfig`, `orientation_bias`, `WorkflowPreset::{Wgs,Wes,Amplicon,Ctdna,Hifi,Ont}`, probes `95+` CLI flags including `--umi-tag`, `--umi-duplex`, `--orientation-bias`, `--preset hifi|ont`, `--pon`, `--hotspot`, diffs `origin/main:README.md` operational modalities against `C01..C16`, and queries live GitHub issues/PRs)
  - `ensure_media_backups_only_paths(cache_dir: Path, min_free_gb: float = 250.0) -> None` + `ensure_media_stack_minimal_floor(...)` + `ComputeSlot(...)` (`sysscope.sh` `MemoryMax=10G`, `03:40–05:15` blackout pause) + `CheckpointLedger(...)`

- [ ] **Step 1: Rebase `feat/clinical-v2-study` onto post-`v1.2.0` `origin/main`, initialize `/mnt/media_backups/vardictrust-clinical-v2-study-cache` (`uv` Python 3.13 `.venv`), write failing tests, implement Task 1, verify PASS, and commit**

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

### Task 2: 48-Cohort `Batch A`/`B`/`C` Offline Pre-Stager (`CRAM 3.1` + Inline UMI/Duplex BAMs + Strata/Priors) & Unmasked Full-Contig Multi-Arm CLI Builder

**Files:**
- Create: `benchmarks/clinical-v2-study/config/claims_48_matrix.tsv`
- Create: `benchmarks/clinical-v2-study/lib/{cohort_stager.py, caller_arms.py}`
- Test: `benchmarks/clinical-v2-study/tests/test_cohort_and_arms.py`

**Interfaces:**
- Produces:
  - `prefetch_batch(batch_id: Literal["A", "B", "C"], cache_dir: Path) -> BatchManifest` (reuses `harness/get_wave4_public_slices.sh` & `harness/get_v120_public_slices.sh` conventions where applicable; downloads 100% of Batch `A` [`33/48` + lightweight `PRJNA504037` `HCC1395/BL` RNA companion for `M1` somatic DNA+RNA ROI, `~565 GiB`], Batch `B` [`11/48`, `~580 GiB`], or Batch `C` [`4/48` + `HG008` Illumina anchor, `~590 GiB`] onto `/mnt/media_backups` before compute starts: extracts inline `RX:Z` duplex/simplex UMI tags for `C13`, verifies `0`-diff `MM/ML` tag stripping on `HiFi`/`ONT-UL` `chr20` before streaming WGS `.bam`s into lossless `CRAM 3.1`, generates `fgbio` / `umi_tools` pre-collapsed comparator BAMs on `C13`, builds `SPP` & `COLO829` admixtures, stages GA4GH `v3.5` BEDs + `gnomAD` AF + `REDIportal` + `COSMIC` priors, and enforces `>= 250 GiB` free headroom)
  - `build_arm_invocations(...) -> list[ArmInvocation]` (unmasked full `0..contig_len` BEDs with `-z -c 1 -S 2 -E 3`, never `--pass-only`; builds de-confounded `C13` `± --umi-tag`/`--umi-duplex` + `fgbio` arms, `C14` `± --orientation-bias` arms, `C15`/`C16` `--compat=vardictjava` vs `--compat=off` vs `--preset hifi|ont` [raw & `-f 0.01`] arms, `C03` `--preset wgs -f 0.01` arm, `C09` scalar `-J`, `C10-S` `-i`, and live short/long `-b bam1:bam2` pairings)

- [ ] **Step 1: Write failing test (`tests/test_cohort_and_arms.py` on real `VarDictJava` integration BAMs + verbatim UMI/HiFi/ONT read tuples), implement Task 2 modules, verify PASS, and commit in `$WT_DIR`**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_cohort_and_arms.py -v`
Expected: PASS

---

### Task 3: FDA/CLSI Clinical Metrics, `Youden's J`, `LoB/LoD95/LoQ`, `TMB`, Quantitative Agreement, & Unfiltered `Parquet` Evaluator

**Files:**
- Create: `benchmarks/clinical-v2-study/lib/confusion_eval.py`
- Test: `benchmarks/clinical-v2-study/tests/test_confusion_eval.py`

**Interfaces:**
- Produces:
  - `evaluate_unit_arms(...) -> UnitEvalResult` scoring **Track 1 (`Novice PASS`)**, **Track 2 (`Calibrated` `QUAL`-ROC optimal + germline `AF >= 0.20` + somatic `-f 0.01` + calibrated UMI/OB cutoffs)**, and **Unfiltered (`PASS` + non-`PASS` + all `STATUS`)** `Parquet` tables across `5` VAF bins × `5` GA4GH `v3.5` strata.
  - Full FDA/CLSI/AMP/CAP/GA4GH suite: `Sens/Spec` vs `PPA/NPA`/`OPA`, `Spec_site`/`NPA_site` + **`Youden's J_site`**, `FP/Mb` + `Spec_bp`/`NPA_bp`, `TNR_cand` (`ALT_raw >= 1`) + **`Youden's J_cand` ($\tau^*_J$) & Weighted $J_w$**, `LR+`/`LR-`/`DOR`, empirical + Bayes `1/5/15%` `PPV`/`NPV`, `F0.5`/`F1`/`F2`, `BA`, `FM`, `MCC`, Cohen's $\kappa$, McNemar's test, Decision-Curve `Net Benefit`, `GT_Conc`/`NRD`, `Ti/Tv`/`Het/Hom`/`Ins/Del`, clinical `TMB` (`10 mut/Mb` cutoff) & `Switch 39` `LikelyLOH` concordance, CLSI EP17-A2 `LoB`/`LoD95`/`LoQ` vs physical Poisson molecule/UMI-family floors, Passing–Bablok / Bland–Altman `LoA` / `RMSE` / `MAE` / Lin's CCC ($\rho_c$), `truvari` SV benchmarks (`C08`, `C15`, `C16`), and `C10-V` All-Exons vs Expressed/non-`REDIportal` conditioning.

- [ ] **Step 1: Write failing test (`tests/test_confusion_eval.py` on real `VarDictJava` BAMs), implement `lib/confusion_eval.py`, verify PASS, and commit in `$WT_DIR`**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_confusion_eval.py -v`
Expected: PASS

---

### Task 4: Build-Time Reflected `41+`-Switch & `v1.2.0`-Feature Rust Ablator, Forensics Extractor, Pre-Eviction Golden/Test Harvester (`G1`–`G4`), & 300-DPI Pileup Renderer

**Files:**
- Create: `benchmarks/clinical-v2-study/rust_ablator/{Cargo.toml, build.rs, src/main.rs}`
- Create: `benchmarks/clinical-v2-study/lib/{forensics_extractor.py, golden_fixture_harvester.py, promote_to_repo_tests.py, render_pileup.py}`
- Test: `benchmarks/clinical-v2-study/tests/{test_forensics_and_pileup.py, test_golden_harvester_and_promoter.py}`

**Interfaces:**
- Produces:
  - `rust_ablator` binary reflecting all `41+` `CompatProfile` fields (`CompatProfile::all_switches()` / `from_mask`) + `UmiConfig` (`min_family_size`, `max_umi_mismatches`, `duplex`), `orientation_bias`, and `WorkflowPreset` overrides at `-th 1` on mini-BAMs.
  - `extract_unit_forensics_and_minibam(...)` streaming `mpileup` across `100%` of `FN`s + cross-platform candidate union (`HG002`/`HG008`) + `TNR_cand` histograms, extracting multi-scale reference FASTA features (`GC_51bp`, `GC_201bp`, `GC_1001bp`, `GC_skew`, `AT_skew`, `CpG_OE`, `3-mer`/`5-mer`/`7-mer` motifs, Shannon `1/2/3-mer` entropy, `G4` quadruplex & `±40 bp` hairpin stem-loop scores, `TSD`/microhomology) + BAM/chemistry features (`Phred` empirical histogram/4-bin quantization, `poly-G` tail rate, `INFO/OBP`, `INFO/SOB`, `FORMAT/F1R2,F2R1`, `RX` family sizes, `SA:Z`, `HP`/`PS`, `gnomAD_AF`, `REDIportal`, `COSMIC`).
  - `harvest_batch_goldens_and_fixtures(batch_id: Literal["A", "B", "C"], ...) -> HarvestManifest` (**mandatory pre-eviction gate**): archives `G3` permanent BGZF full-cohort `.vcf.gz` + `.tbi`/`.csi` + `{tp,fp,fn}.vcf.gz` & `tp/fp/fn.sites` lists; extracts mate/`SA:Z`/UMI/intron/`maxReadLength`-complete `G2` `10–100 kbp` multimodal slices across all `48` cohorts (`slices_v2_48.tsv`) and pins live `VarDictJava v1.8.3` + `vardictcpp` `.var`/`.vcf` cells in `$STUDY_CACHE_DIR/golden-store/` via `harness/golden_store.sh`; builds `G1` `<50 KiB` self-contained local-`ref.fa` CI micro-fixtures (`.var` + `.vcf` across `VarDictJava` & `Arm A/B1/B2` + `truth.vcf.gz` + `golden/PROVENANCE` stanza + Rust `test_case.rs` skeleton) for every `IMP-*`/`REG-*`/`GAP-*`/`HP-*` mechanism; and enforces `SliceEquivalenceGate` (re-running `vardictrust` on every harvested slice/fixture to prove exact call reproduction vs full-contig `Parquet` *before* `evict-bulk` is unlocked), paired with `promote_to_repo_tests.py` (`G4`).
  - `render_locus_pileup(...)` (`2400 × 1600 px` 300-DPI PNG + SVG in `<50 MiB` RAM, color-coding `F1R2` vs `F2R1` pairs on `C14`, UMI duplex/simplex family ribbons on `C13`, and `=`/`X`/indel spans on `C15`/`C16`) + capped `build_igv_html_report(...)` (`<= 25` exemplars/claim).

- [ ] **Step 1: Write failing tests (`test_forensics_and_pileup.py` & `test_golden_harvester_and_promoter.py` on real `VarDictJava` BAMs), implement `rust_ablator/` + Task 4 modules, verify PASS, and commit in `$WT_DIR`**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_forensics_and_pileup.py benchmarks/clinical-v2-study/tests/test_golden_harvester_and_promoter.py -v`
Expected: PASS

---

### Task 5: Pluggable Error-Mode Hypothesis Engine (`HP-01..HP-NN`), 3-Category RCA Classifier, `REM-1..3B` Ceiling Decomposer, & Multi-Platform Prototype

**Files:**
- Create: `benchmarks/clinical-v2-study/config/{rca_taxonomy.json, error_mode_hypotheses.yaml}`
- Create: `benchmarks/clinical-v2-study/lib/{hypothesis_probes.py, rca_classifier.py, ceiling_estimator.py, multiplatform_prototype.py}`
- Test: `benchmarks/clinical-v2-study/tests/test_rca_ceiling_and_multiplatform.py`

**Interfaces:**
- Produces:
  - `run_hypothesis_probes(...) -> Path` executing all registered `HP-01..HP-NN` error-mode probes (`HP-01` regional `GC%`/`GC-skew`/`CpG_OE`, `HP-02` `3/5/7-mer` motifs, `G4`, hairpins & cryptic repeat entropy, `HP-03` 10-platform/chemistry & quantized-Phred bias matrix, plus any future `HP-04+` entries) without re-running Plane 1, writing `results/error_mode_hypothesis_matrix.tsv` (depth/VAF-adjusted Odds Ratios, `FDR` $q$-values, and stratified clinical metrics).
  - `classify_discordant_loci(...) -> RcaBundle` mapping `100%` of Category 1 (`IMP-*`: `CompatProfile` `1..41+` wins + `v1.2.0` `--umi-tag`/`--umi-duplex`, `--orientation-bias`, and `--preset hifi|ont` wins), Category 2 (`REG-*`: `compat=off` or `v1.2.0` feature regressions), and Category 3 (`GAP-*`: post-`v1.2.0` truth residuals) to exact mechanisms, `HP-*` covariate tags, dynamic PR links, `ceiling_tier={C1,C2,C3,FLOOR}`, and **`remediation_class={REM1_EXISTING_PARAM_THRESHOLD, REM2_PARAM_FREE_MECHANIC, REM3_NEW_FUNC_AND_THRESHOLD}`**.
  - `estimate_theoretical_ceilings(...) -> CeilingReport` computing **both** the **5-Fold Chromosome-Grouped CV Empirical Separability Bound** (`HistGradientBoostingClassifier` + calibrated L2 logistic/isotonic scoring over $\mathcal{X}_{\text{existing}} \subset \mathcal{X}_{C1} \subset \mathcal{X}_{C2} \subset \mathcal{X}_{C3}$, decomposing waterfalls into **`REM-1` Existing `v1.2.0` Param/Preset Thresholds** $\to$ **`REM-2` Parameter-Free Mechanics** $\to$ **`REM-3A` Net-New `v2.0+` Functionality Frontier Shift (`\Delta AUROC`/`\Delta AUPRC`/DeLong's $p$)** $\to$ **`REM-3B` New-Param Threshold Sweeps (`Youden's J`/`J_w`, `FP/Mb`, `LoD95`, `TMB`)**) **and** the **Mechanistic Zero-Collateral Oracle Upper Bound**, writing `results/param_threshold_sweeps.tsv`.
  - `evaluate_multiplatform_joint_calling(...) -> dict` comparing **`L0` (live `vardictrust -b bam1:bam2` naive read pooling)** vs **`L1` (zero-engine-change native-per-modality `.var`/VCF ensemble merger)** vs **`L2` (in-engine cross-modality sub-threshold pileup/haplotype rescue, `Ceiling C3`)** across real clinical workflows (`M1` DNA+RNA on `HCC1395/BL` & `HG002/004/005`, `M2` FFPE+cfDNA-UMI on `SEQC2` & `HCC1395`, `M3` Short+Long `HiFi`/`ONT` on `HG002` & `HG008` stratified by non-circular vs `CMRG` regions, and `M4` Capture+Amplicon/SPE on `HCC1395` & `SEQC2`, separated from `M5` consortium-only multi-short-read pairs), writing `results/multitype_integration_roi.tsv`.

- [ ] **Step 1: Write failing test (`tests/test_rca_ceiling_and_multiplatform.py`), implement Task 5 modules, verify PASS, and commit in `$WT_DIR`**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/test_rca_ceiling_and_multiplatform.py -v`
Expected: PASS

---

### Task 6: Execute Full 48-Dataset (`16`-Claim) Study on `/mnt/media_backups` (`Batch A` $\to$ `Batch B` $\to$ `Batch C` $\to$ `4` Waves of `5` Parallel SDD Shard Workers)

**Files:**
- Create: `benchmarks/clinical-v2-study/lib/run_claim_shard.py`
- Create: `benchmarks/clinical-v2-study/reproduce_study.sh`
- Produce (tracked compact outputs in `benchmarks/clinical-v2-study/results/`): `engine_capabilities.json`, `summary_48_datasets.tsv`, `golden_test_catalog.tsv`, `slices_v2_48.tsv`, `theoretical_ceiling_matrix.tsv`, `param_threshold_sweeps.tsv`, `error_mode_hypothesis_matrix.tsv`, `multitype_integration_roi.tsv`, `lod95_probit_summary.tsv`, `roc_pr_auc_summary.tsv`, `rca_category1_improvements.tsv`, `rca_category2_regressions.tsv`, `rca_category3_roadmap_targets.tsv`, `subarm_sensitivity_matrix.tsv`, `multiplatform_joint_rescue.json`, `v200_go_nogo_verdict.json`, `SHA256SUMS.tsv`

- [ ] **Step 1: Build post-`v1.2.0` `origin/main` `vardictrust` + `rust_ablator` once & verify `/mnt/media_backups` `>=250 GiB` headroom + Media-Stack `minimal` floor**

Run:
```bash
cd "$WT_DIR"
CARGO_TARGET_DIR="$STUDY_CACHE_DIR/cargo-target" CARGO_BUILD_JOBS=6 cargo build --release
CARGO_TARGET_DIR="$STUDY_CACHE_DIR/ablator-target" CARGO_BUILD_JOBS=6 cargo build --release --manifest-path benchmarks/clinical-v2-study/rust_ablator/Cargo.toml
"$STUDY_CACHE_DIR/venv/bin/python" -m lib.engine_introspector --out benchmarks/clinical-v2-study/results/engine_capabilities.json
```
Expected: Clean builds on `/mnt/media_backups`; `41+` switches + `95+` flags (`--umi-tag`, `--umi-duplex`, `--orientation-bias`, `--preset hifi|ont`) recorded; Media Stack verified in `minimal` floor.

- [ ] **Step 2: Batch A Offline Pre-Stage (`33/48` + `HCC1395` RNA, `<=565 GiB`) $\to$ Unmasked Compute $\to$ Pre-Eviction `G1–G3` Golden/Slice Harvest & Equivalence Gate $\to$ Evict Bulk CRAMs**

Run:
```bash
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage prefetch --batch A
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage compute --batch A --scope full-autosomes
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage harvest-goldens --batch A
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage evict-bulk --batch A
```
Expected: `33/33` Batch-A datasets completed; Batch-A `G1` CI micro-fixtures, `G2` `10–100 kbp` `golden_store.py` slices, and `G3` full-cohort `.vcf.gz`/`{tp,fp,fn}.sites` verified equivalent before bulk eviction; `>= 740 GiB` free on `/mnt/media_backups` restored.

- [ ] **Step 3: Batch B Offline Pre-Stage (`11/48` `HG003` HiFi + `HG005` `ONT-UL` + `HG008` Short-Read Suite, `<=580 GiB`) $\to$ Unmasked Compute $\to$ Pre-Eviction `G1–G3` Golden/Slice Harvest $\to$ Evict Non-Anchor Bulk CRAMs**

Run:
```bash
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage prefetch --batch B
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage compute --batch B --scope full-autosomes
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage harvest-goldens --batch B
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage evict-bulk --batch B --keep-hg008-ilmn-anchor
```
Expected: `11/11` Batch-B datasets + `G1–G3` goldens/slices completed & equivalence-verified; `HG008` Illumina CRAM anchor retained for Batch C.

- [ ] **Step 4: Batch C Offline Pre-Stage (`4/48` `HG008` `Ultima` + `Revio HiFi` + `ONT` + `ONT-UL`, `<=590 GiB` Incl. Anchor) $\to$ Unmasked Compute $\to$ Pre-Eviction `G1–G3` Golden/Slice Harvest $\to$ Evict Bulk CRAMs**

Run:
```bash
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage prefetch --batch C
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage compute --batch C --scope full-autosomes
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage harvest-goldens --batch C
bash benchmarks/clinical-v2-study/reproduce_study.sh --stage evict-bulk --batch C
```
Expected: All `48/48` cohorts across `C01..C16` completed in `Parquet` and `100%` of `G1–G3` goldens/slices permanently archived & SHA-256 verified (`golden_store.sh verify` PASS).

- [ ] **Step 5: Dispatch `5` Parallel Plane-2 SDD Shard Subagents (`Model: "inherit"`, `4` Waves: `C01–C05`, `C06–C10`, `C11–C15`, `C16`, Zero Git Commits Inside Workers) & Aggregate `C1/C2/C3` Ceilings**

Each shard worker runs `run_claim_shard.py --claim Cxx`, visually audits rendered 300-DPI pileup PNGs + `ROC`/`PR`/`LoD95`/threshold-sweep plots via `read_file`, traces `crates/vardictrust-core/src/*.rs` & `VarDictJava/src/*.java` lines, and writes `results/claims/Cxx_rca.json`, followed by `bash benchmarks/clinical-v2-study/reproduce_study.sh --stage aggregate --verify`.

---

### Task 7: Uncapped Auto-Published Per-Mechanism GitHub Issues (`REM-1..3B` Separated), `v2.0.0` Go/No-Go Verdict, & Comprehensive `45–55` Slide Deck (`.pptx` / `.odp` / `.pdf`)

**Files:**
- Create: `benchmarks/clinical-v2-study/lib/{issue_generator.py, build_slide_deck.py}`
- Create: `benchmarks/clinical-v2-study/README.md`
- Test: `benchmarks/clinical-v2-study/tests/test_issues_and_slides.py`

**Interfaces:**
- Produces:
  - **Uncapped Per-Mechanism GitHub Issues (`$STUDY_CACHE_DIR/deliverables/github_issues/` + `results/published_github_issues.tsv`):**
    - Strictly separates **`[existing-param-threshold]` / `[preset-calibration]` issues (`REM-1`: including `v1.2.0` `--umi-tag`, `--orientation-bias` `OBP`/`SOB`/`AF`, and `--preset wgs|wes|amplicon|ctdna|hifi|ont` threshold calibrations)**, **`[engine-bugfix]` / `[compat-regression]` issues (`REM-2`)**, and **`[new-functionality]` / `[new-param]` issues (`REM-3A/3B`)**; every parameter-bearing issue renders **`## A. Functionality / Parameter Surface (Threshold-Free Capability & \Delta AUROC/\Delta AUPRC)`** vs **`## B. Multi-Cohort Parameter Threshold Sweep (Specific Cutoffs, Youden's J / J_w, FP/Mb & Preset Defaults)`**, with **zero artificial issue cap**, deduplicated by `<!-- vardictrust-clinical-v2-study-id: <slug> -->`, gated on `VARDICT_DATA_ROOT=/nonexistent bash verify_all_issue_repros.sh` (`exit 0`) and `gitleaks`.
  - **Explicit `v2.0.0` Go/No-Go & Pareto Roadmap Verdict (`results/v200_go_nogo_verdict.json`):**
    - **Gate A (`--compat=off` Default Promotion & `v1.2.0` Modality Readiness):** Evaluates `0` unmitigated Category-2 clinical regressions across all `16` claims (`C01..C16`).
    - **Gate B (`REM-1..3B` Pareto Roadmap Tiering):** Ranks every issue by `%` of `(Ceiling C1/C2/C3 - Observed)` gap closed, separating immediate zero-new-code `REM-1` preset/parameter threshold calibrations from `v2.0.0` `C1` engine features (`WFA2`, Beta-Binomial `F1R2`/`F2R1`, Bayesian UMI, `CCF`) and `v2.1+` `C2`/`C3` priors & multi-platform intake.
    - **Gate C (Multi-Type Integration Worth-It Verdict — `L0 vs L1 vs L2` on Clinical Workflows `M1–M4`):** Explicitly rules **`GO_IN_ENGINE_L2`**, **`GO_POST_VCF_MERGER_L1_ONLY`**, or **`NO_GO_DEFER`** by requiring $\Delta_{L2 - L1}\text{Sens/PPA} \ge +1.0\%$ at matched/lower `FP/Mb` (or $\ge 25\%$ `FP/Mb` reduction at matched `Sens/PPA`, DeLong $p < 0.01$) across $\ge 2$ independent Tier-1 specimens on real clinical workflows (`M1` DNA+RNA, `M2` FFPE+cfDNA-UMI, `M3` Short+Long non-circular/CMRG, `M4` Capture+Amplicon/SPE; benchmark-only `M5` excluded).
  - **Comprehensive `45–55` Slide `16:9` Deck (`vardictrust_pre_v2_clinical_study.{pptx, odp, pdf}`):**
    - Slides `1–3`: Executive Summary, `v2.0.0` Go/No-Go (`Gates A, B, C`) Verdict, & `48`-Cohort / 3-Batch Unmasked Architecture.
    - Slides `4–7`: Master `16`-Claim Observed Scorecard (Novice `PASS` vs Calibrated Operating Points; `Sens/Spec` & `PPA/NPA` + `Youden's J` + `FP/Mb` + `1/5/15% PPV/NPV` + `TMB`).
    - Slides `8–14`: Theoretical Max Clinical Ceiling, `HP-01..HP-NN` Error-Mode Matrix, `REM-1..3B` Decomposition, & **`Gate C` Multi-Type Integration ROI (`L0` Naive `-b` vs `L1` Native Post-VCF Merger vs `L2` In-Engine Joint Pileup across `M1–M4` vs `M5`)**.
    - Slides `15–46`: Dedicated Per-Claim Deep Dives (`2` slides × `16` claims `C01..C16`: Quantitative/Stratified Metrics + Embedded `2400×1600` 300-DPI Pileup Exemplars across `IMP-*`, `REG-*`, and `GAP-*`, including UMI family ribbons, `F1R2`/`F2R1` orientation pairs, and HiFi/`ONT-UL` alignments).
    - Slides `47–52`: Uncapped Ranked GitHub Issue Ledger (`REM-1` vs `REM-2` vs `REM-3A/3B` with clickable live GitHub URLs + Ceiling $\Delta$ ROI) & Prioritized `v2.0.0` / `v2.1+` Roadmap (`<= 5` bullets and `<= 12` words/bullet on every text slide, visually QA'd via `libreoffice --headless` + `pdftoppm`).

- [ ] **Step 1: Write failing test (`tests/test_issues_and_slides.py`), implement `issue_generator.py`, `build_slide_deck.py`, & `README.md`, verify unit tests PASS**

Run: `"$STUDY_CACHE_DIR/venv/bin/pytest" benchmarks/clinical-v2-study/tests/ -v`
Expected: PASS

- [ ] **Step 2: Run cold-tempdir repro verification + `gitleaks`, auto-publish all deduplicated per-mechanism GitHub issues/comments, build `45–55` slide `.pptx`/`.odp`/`.pdf` deck, visually audit rendered slide PNGs, and commit in `$WT_DIR`**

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
Expected: All per-mechanism issues posted idempotently (`published_github_issues.tsv` populated); `45–55` slide `.pptx`, `.odp`, and `.pdf` rendered with `0` visual defects; `0` secrets or binary blobs staged in `$WT_DIR`.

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
(cd "$WT_DIR" && python3 harness/prepare_docs_site.py && .venv/bin/zensical build --clean --strict && rm -rf .docs_staged site .cache)

# 3. Verify SHA-256 study bundle integrity, 48-cohort / 16-claim unmasked completeness, REM-1..3B sweeps, & C1/C2/C3 ceiling tables:
bash "$WT_DIR/benchmarks/clinical-v2-study/reproduce_study.sh" --verify-only
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/summary_48_datasets.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/golden_test_catalog.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/slices_v2_48.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/theoretical_ceiling_matrix.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/param_threshold_sweeps.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/error_mode_hypothesis_matrix.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/multitype_integration_roi.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/roc_pr_auc_summary.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/lod95_probit_summary.tsv"
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/v200_go_nogo_verdict.json"
GOLDEN_STORE_DIR="$STUDY_CACHE_DIR/golden-store" bash "$WT_DIR/harness/golden_store.sh" verify --quiet

# 4. Verify every posted GitHub issue reproduction snippet from an isolated /mnt/media_backups temp directory:
VARDICT_DATA_ROOT=/nonexistent TMPDIR="$STUDY_CACHE_DIR/tmp" bash "$STUDY_CACHE_DIR/deliverables/github_issues/verify_all_issue_repros.sh"

# 5. Verify live-published GitHub issue ledger & 45–55 slide .pptx / .odp / .pdf deliverables + gitleaks:
test -s "$WT_DIR/benchmarks/clinical-v2-study/results/published_github_issues.tsv"
test -s "$STUDY_CACHE_DIR/deliverables/slides/vardictrust_pre_v2_clinical_study.pptx"
test -s "$STUDY_CACHE_DIR/deliverables/slides/vardictrust_pre_v2_clinical_study.odp"
test -s "$STUDY_CACHE_DIR/deliverables/slides/vardictrust_pre_v2_clinical_study.pdf"
gitleaks detect --source "$WT_DIR" -v
```

### Manual Verification
1. Open `/mnt/media_backups/vardictrust-clinical-v2-study-cache/deliverables/slides/vardictrust_pre_v2_clinical_study.pptx` in **Google Slides** or `.odp` in **LibreOffice Impress** to inspect the `45–55` slide deck (`16`-claim scorecards, `REM-1..3B` & `C1/C2/C3` Theoretical Max Ceiling waterfalls, `AUROC`/`AUPRC` & `LoD95` curves, per-claim 300-DPI pileups across `C01..C16`, clickable GitHub Issue URLs, and the `v2.0.0` Go/No-Go verdict).
2. Open `/mnt/media_backups/vardictrust-clinical-v2-study-cache/igv_html/igv_report_C01..C16.html` in any browser to interactively inspect alignments alongside the static 300-DPI PNGs.
3. Click the live GitHub URLs in `benchmarks/clinical-v2-study/results/published_github_issues.tsv` on `palakpsheth/VarDictRust`.
