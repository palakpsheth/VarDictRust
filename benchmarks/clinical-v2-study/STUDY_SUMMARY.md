# VarDictRust Pre-v2.0.0 Validation Study Summary

This summary explains how we test `VarDictRust` before releasing `v2.0.0`. See [STUDY_PLAN.md](STUDY_PLAN.md) for full methods, dataset accessions, and commands.

## What VarDictRust Is and Why We Run This Study

`VarDictJava v1.8.3` is an open-source caller that finds DNA and RNA mutations in sequencing reads. `VarDictRust v1.3.0` rewrites that Java, R, and Perl pipeline as one fast, memory-safe Rust binary. By default, `VarDictRust` reproduces `VarDictJava` output exactly, including `56` known `VarDictJava` bugs and VCF formatting quirks. Today, users pass `--compat=off` to turn off `VarDictJava` bug-compatibility mode and enable all `56` fixes.

`VarDictRust v2.0.0` will make `--compat=off` the default only if this study passes. First, we must prove all `56` fixes help on real patient and reference samples without losing true mutations.

## Study Goals

This study answers four questions:

- **Stage-1 visible filtering ([Issue #185](https://github.com/palakpsheth/VarDictRust/issues/185)):** `VarDictJava` mode silently drops some candidate variants before writing the VCF. We test this fix first in Stage 1 to expose hidden variants as non-`PASS` soft `FILTER` rows. Later stages can then rescue true calls and tune filters on the full candidate set.
- **Default safety ([Issue #184](https://github.com/palakpsheth/VarDictRust/issues/184)):** Can `--compat=off` become the `v2.0.0` default without dropping known cancer drivers or breaking downstream VCF tools?
- **Modern benchmark standing:** How does `VarDictRust` compare in accuracy, speed, and memory against standard-of-care (`SoC`) callers (`DRAGEN`, `DeepSomatic`, `DeepVariant`, `Mutect2`, `Strelka2`, `ClairS`, `Clair3`, `SAGE`, `LoFreq`, and `FiLT3r`)? We score official published callsets first before running external tools locally.
- **Evidence-gated `v2.0.0` scope and preset design:** Which candidate presets (`rna`, `crispr`, `umi-duplex`, single-primer `amplicon` `-sp`, and separate `germline` vs `somatic` defaults) improve accuracy? Which depth-adaptive cutoffs, verified bugfixes, and new features pass testing for `v2.0.0`?

## Scope Boundary

- **Research software only:** `VarDictRust` is a Research Use Only (`RUO`) caller that turns aligned `BAM` or `CRAM` reads into `VCF` variant calls. It is not a clinical diagnostic test.
- **Tumor-only limits:** `VarDictRust` alone cannot separate somatic cancer mutations from inherited variants in a single tumor sample. Separating them requires a matched normal sample, or a matched-assay Panel of Normals (`PoN`) with population databases.
- **Upstream tools stay upstream:** Dedicated tools still align raw reads (`bwa`, `minimap2`, `HISAT2`) and group raw UMI reads (`fgumi`, `fgbio`, `DRAGEN`, `UMI-tools`). `VarDictRust` reads the UMI consensus tags those tools write.
- **Structural callers stay separate:** Dedicated structural-variant tools still call inter-chromosomal gene fusions and large tandem-repeat expansions.

## Test Data and Latest Reference Truths

We test **`72` unique primary sequencing libraries**, using `4` libraries per benchmark claim across `18` claims (`4 x 18`, `C01` to `C18`). We also run **`9` companion cohorts** (`HPC-1` to `HPC-9`). Together, these datasets cover **`>640` sequencing runs** from **`>340` cancer patients** and **`20` reference donors or cell lines** across **`13` data types**. The benchmark uses **`0` synthetic reads**. We score every callset against the latest public truth releases and `GA4GH / GIAB genome-stratifications v3.6`.

| Modality Group | Claims and Cohorts | Platforms and Sample Types | Latest Reference Standards and Patient Cohorts |
| :--- | :--- | :--- | :--- |
| **Short-read whole genomes (germline and cancer)** | `C01`, `C03`, `C08`, `C11`, `C12` | Illumina, Element `AVITI`, PacBio `Onso`, Ultima `UG100`, MGI `DNBSEQ`, Roche `Axelios-1`, `BAM` vs `CRAM` | NIST GIAB `HG002 v5.0q` (`T2T-Q100`) + `CMRG v1.00` + `Mosaic SNV v1.10`, `Platinum Pedigree v1.2.1` (`NA12878`), `HG003` to `HG005 v4.2.1`, `HG008 v0.4` small-variant and `v0.6` `SV`/`CNV`, `SEQC2 HCC1395 v1.2.1`, `NYGC COLO829 v6`, `CASTLE Hs578T` |
| **Long-read genomes, phasing, and DNA methylation** | `C15`, `C16`, `HPC-8`, `HPC-9` | PacBio `HiFi` (`Revio`) and Oxford Nanopore `R10.4.1` simplex and duplex with native `CpG` methylation tags | `HG002 v5.0q` Trio, `HG005`, `HG008 v0.4/v0.6`, `COLO829`, `HCC1395`, `Hs578T`, and clinical hereditary cancer blood (`ONT`) |
| **Exomes and formalin-fixed (`FFPE`) tumors** | `C02`, `C04`, `C14`, `HPC-1`, `HPC-2` | Fresh and `1h` to `24h` `FFPE`-damaged whole exomes (`WES`) and whole genomes | GIAB and `Platinum Pedigree v1.2.1` exomes, `SEQC2` `FFPE` time-course, `29` surgical `FFPE` vs frozen patient exomes, and `7` mesothelioma patients |
| **PCR amplicon, myeloid cancer, and `MSI` panels** | `C05`, `C06`, `C08-D3`, `HPC-5` | Two-primer PCR, single-primer extension (`SPE`), Ion Torrent, `dMMR` vs `MSS` colorectal lines | `139` adult `AML` runs (`114` GeneScan *FLT3*-ITD+ and `25` wild-type), `111` `MPN` patient runs (`44` *CALR*-mutant and `67` *JAK2* `V617F`+ *CALR*-wild-type controls), `14` surgical `CRC` patients, `Horizon` standards |
| **UMI consensus and liquid biopsy (`ctDNA`)** | `C07`, `C13`, `C18`, `HPC-3`, `HPC-6` | Duplex and simplex UMI cell-free DNA (`fgumi`, `fgbio`, `UMI-tools`, `DRAGEN`), `1` to `250 ng` input, tumor-in-normal (`TiN`) | All `8` FDA `SEQC2` ctDNA panels (`Deveson 2021`), `>95` zero-variant (`0% WT`) blanks, `134` metastatic `CRC` plasma, tissue, and white-blood-cell runs (`~40` patients) |
| **Spliced `RNA-Seq` and `CRISPR` editing** | `C09`, `C10`, `C17` | Short-read (`STAR`, `HISAT2`) and long-read (`PacBio Kinnex`/`MAS-Seq`) `RNA-Seq`; on- and off-target `CRISPR` amplicons | GIAB `MAS-Seq` `RNA-Seq`, `HCC1395` and mesothelioma tumor `DNA+RNA` pairs, *MET* exon 14 skipping, human *RAG1*/*RAG2* `CRISPR` edits |

## Methods

We verify locked (`frozen`) `v1.1` and `v1.2` snapshots with fast (`< 30 s`) CI slice tests instead of repeating full-genome runs. That keeps full-study compute focused on four core arms:

| Study Arm | Configuration | What It Measures |
| :--- | :--- | :--- |
| **`Arm A` (`VarDictJava` Parity)** | `--compat=vardictjava` (`0` fixes) | Baseline behavior matching original `VarDictJava v1.8.3` |
| **`Arm B1` and `B1_gateG` (`--compat=off`)** | `--compat=off` (`56` `v1.3.0` fixes) + Stage-1 `Gate G` soft-`FILTER` rows | Current `v1.3.0` fixes (`Arm B1`), plus `B1_gateG` keeping previously dropped variants as soft-`FILTER` VCF rows (`Issue #185`) |
| **`Arm B2` (Workflow Presets)** | `--preset wgs\|wes\|amplicon\|ctdna\|hifi\|ont` (where applicable) + candidate `rna`, `crispr`, `umi-duplex`, and `germline`/`somatic` presets | Built-in workflow presets, comparing fixed per-assay defaults (`Option 2A`) against cutoffs that scale with read depth and UMI family size (`Option 2C`) |
| **`Arm SoC` (Published External Callers First)** | Official published VCFs and tables (`GIAB`, `DeepSomatic v1.11`, `Platinum Pedigree`, `SEQC2`, `FiLT3r`, `CRISPECTOR`, `CRISPResso2`) | Accuracy gap against external `SoC` callers scored with the same evaluator; we run external tools locally only for `ont-modkit` methylation and small primary panels lacking published VCFs |

Six rules keep the study fair and reproducible:

- **Stage 1 runs `Gate G` (`Issue #185`) first:** We audit silent pre-VCF drops before running any downstream gate. Keeping those previously dropped variants as soft-`FILTER` rows lets later steps rescue true calls and tune presets without blind spots.
- **Presets plus end-user assay calibration (`Hybrid 2A + 2C`):** Lab protocols vary widely in read depth, tumor purity, DNA input, and UMI family size. Under our `Hybrid 2A + 2C` design, we benchmark fixed per-assay presets (`2A`) against depth-adaptive cutoffs (`2C`). We also ship an **Assay Calibration Runbook and CLI script** (`docs/assay-calibration-runbook.md` + `scripts/calibrate_assay.py`). Labs can run that script on `2` to `5` control and blank BAMs from their own wet-lab SOP to tune assay-specific thresholds.
- **Hold-out testing and donor-clustered statistics:** We tune parameters on one donor group and score them only on held-out donors (`Leave-One-Specimen-Out`). We group multiple runs from one patient into a single cluster. Across `Gates A-G`, we control false discoveries with Holm-Bonferroni (`alpha = 0.05`).
- **Clinical biomarker, blank, and `CHIP` controls:** We check NCCN Tier-1 protein changes (`HGVSp`) against `UTA` `hgvs` and score `TMB` only on `>= 0.80 Mb` coding panels. On long reads, we check phasing with `Aardvark v1.3.0` and `CpG` methylation with `ont-modkit`. Across `>95` wild-type (`0% WT`) blanks, we measure false-positive floors (`LoB`) and `95%` detection limits (`LoD95`). On plasma `ctDNA`, matched white-blood-cell filtering (`Plasma | PBMC`) separates blood `CHIP` mutations from tumor variants.
- **No arbitrary ticket cap and full feature ledger:** We draft an issue for every verified real-data bug, plus every new feature that passes `Gates B-G`. We log every tested idea in `results/v200_feature_evaluation_ledger.tsv`, whether promoted, deferred to `v2.1+`, moved to the calibration runbook, or falsified.
- **100% scripted `uv` and `conda` reproducibility:** We run every pipeline stage, figure, calibration tool, and slide from pinned `uv` (`pyproject.toml` + `uv.lock`) and `conda` (`env/*.yml`) environments. Streaming public data in donor pods keeps peak disk at `<= 506 GiB`, documented end-to-end in `benchmarks/clinical-v2-study/README.md` (PR `#170`).

## Go / No-Go Gates for `VarDictRust v2.0.0` (In Execution Order)

Every `v2.0.0` design choice must pass its fixed numerical gate in `results/v200_go_nogo_verdict.json`:

| Order and Gate | Decision | Pass Requirement |
| :--- | :--- | :--- |
| **`1. Gate G` (`Issue #185`, Stage 1)** | Convert silent pre-VCF variant drops into visible soft `FILTER` tags where safe | `0` unintended `FILTER=PASS` regressions, `0` diff on frozen `--compat=vardictjava\|v1.1\|v1.2\|v1.3` slice checks, and `<= +10%` runtime/memory overhead; passes uncensored candidates to `Gates F-A` |
| **`2. Gate F`** | Weight `QUAL` by per-base UMI consensus error BAM tags (`ae/ad`, `ce/cE`) | Beats hard pass/fail UMI error-rate cutoffs on held-out `ctDNA` `AUROC` and `LoD95` while keeping `0` false positives across blank controls |
| **`3. Gate D`** | Write three fragment-length `INFO` tags (`< 24` bytes/variant) and `Plasma \| PBMC` `CHIP` filters | Statistically significant `ctDNA` or `FFPE` false-positive drop on held-out donors with `0` sensitivity loss on sheared genomic DNA (`gDNA`) or myeloid panels |
| **`4. Gate E`** | Keep clinical hotspot priors outside the core binary (optional `--hotspot=builtin-solid\|builtin-heme` hook) | Post-VCF log-odds scoring on unadjusted `VarDictRust` `QUAL` scores matches in-engine prior scoring within `1e-4` `AUROC`, and `builtin-solid` falsely rescues `0` myeloid `CHIP` sites |
| **`5. Gate C`** | Add multi-platform merging (such as `DNA + RNA` or `short + long` reads) | Beats single-platform calls on held-out donors by at least `+1.0%` recall or `-25%` false positives; merge output VCFs outside `VarDictRust` unless internal read pooling beats VCF merging by `+1.0%` |
| **`6. Gate B`** | Select `v2.0.0` presets (`germline`/`somatic`, `rna`, `crispr`, `umi-duplex`, `amplicon` `-sp`; `2A` vs `2A + 2C` depth-adaptive cutoffs) and gate-passing `v2.0.0` tickets | Accuracy gain on held-out donors across depths (`1` to `250 ng`, `30x` to `5,000x+`) with `0` added false positives on blanks; we ship `docs/assay-calibration-runbook.md` + `scripts/calibrate_assay.py` either way |
| **`7. Gate A` (`Issue #184`, Final Sign-Off)** | Make `--compat=off` the `v2.0.0` default; keep `--parity` (`VarDictJava` parity mode) forever and branch `release/v1.x` from `v1.3.x` | `0` net loss of NCCN Tier-1 drivers, non-inferior recall on reference genomes, and bit-identical VCF output on `x86_64` and `aarch64` |

## Deliverables Committed in PR `#170`

- **Reproducible codebase and full docs (`benchmarks/clinical-v2-study/README.md`):** We commit pinned `uv` (`pyproject.toml` + `uv.lock`) and `conda` (`env/*.yml`) scripts that stream data, run callers, score truth sets, plot figures, and build slides.
- **End-user assay calibration kit (`docs/assay-calibration-runbook.md` + `scripts/calibrate_assay.py`):** We ship a step-by-step protocol and CLI script for end users. Labs can tune `VarDictRust` cutoffs, `LoB`, and `LoD95` on their own control and blank BAMs.
- **Complete feature ledger and curated `v2.0.0` spec (`results/v200_feature_evaluation_ledger.tsv` + `results/v200_curated_spec.md`):** We log every tested idea with empirical metrics in the feature ledger. We also generate dry-run draft tickets for verified bugs and gate-passing features, posting `0` GitHub issues without owner sign-off.
- **Permanent CI test slices (`Tiers G1` to `G4`) and scripted slide deck (`50` to `60` slides):** Before deleting streamed pod files, we save real-read micro-BAMs across four automated CI test tiers. The script `lib/build_slide_deck.py` builds a `100%` script-generated deck in `.pptx`, `.odp`, and `.pdf`.
