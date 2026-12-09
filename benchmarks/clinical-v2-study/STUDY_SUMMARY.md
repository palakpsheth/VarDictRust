# VarDictRust Pre-v2.0.0 Validation Study Summary

This summary explains how we test `VarDictRust` before releasing `v2.0.0`. See [STUDY_PLAN.md](STUDY_PLAN.md) for full methods, dataset accessions, and commands.

## What VarDictRust Is and Why We Run This Study

`VarDictJava v1.8.3` is an open-source caller that finds DNA and RNA mutations in sequencing reads. `VarDictRust v1.3.0` rewrites that Java, R, and Perl pipeline as one fast, memory-safe Rust binary. By default, `VarDictRust` reproduces `VarDictJava` output exactly, including `56` known `VarDictJava` bugs and VCF formatting quirks. Today, users pass `--compat=off` to turn off `VarDictJava` bug-compatibility mode and enable all `56` fixes.

`VarDictRust v2.0.0` will make `--compat=off` the default only if this study passes. First, we must prove all `56` fixes help on real patient and reference samples without losing true mutations.

## Study Goals

This study answers four questions:

- **Default safety ([Issue #184](https://github.com/palakpsheth/VarDictRust/issues/184)):** Can `--compat=off` become the `v2.0.0` default without dropping known cancer drivers or breaking downstream VCF tools?
- **Visible filtering ([Issue #185](https://github.com/palakpsheth/VarDictRust/issues/185)):** `VarDictJava` mode silently drops some candidate variants before writing the VCF. Which hidden drops should stay in the VCF with non-`PASS` soft `FILTER` tags instead?
- **Modern benchmark standing:** How does `VarDictRust` compare in accuracy, speed, and memory against current callers (`DRAGEN`, `DeepSomatic`, `DeepVariant`, `Mutect2`, `Strelka2`, `ClairS`, `Clair3`, `SAGE`, `LoFreq`, and `FiLT3r`)?
- **`v2.0.0` scope:** Which preset updates and `<= 8` owner-approved code changes close the largest remaining accuracy gaps?

## Scope Boundary

- **Research software only:** `VarDictRust` is a Research Use Only (`RUO`) caller that turns aligned `BAM` or `CRAM` reads into `VCF` variant calls. It is not a clinical diagnostic test.
- **Tumor-only limits:** `VarDictRust` alone cannot separate somatic cancer mutations from inherited variants in a single tumor sample. Separating them requires a matched normal sample, or a matched-assay Panel of Normals (`PoN`) with population databases.
- **Upstream tools stay upstream:** Dedicated tools still align raw reads (`bwa`, `minimap2`, `HISAT2`) and group raw UMI reads (`fgumi`, `fgbio`, `DRAGEN`, `UMI-tools`). `VarDictRust` reads the UMI consensus tags those tools write.
- **Structural callers stay separate:** Dedicated structural-variant tools still call inter-chromosomal gene fusions and large tandem-repeat expansions.

## Test Data

We test **`72` unique primary sequencing libraries**, using `4` libraries per benchmark claim across `18` claims (`4 x 18`, `C01` to `C18`). We also run **`9` companion cohorts** (`HPC-1` to `HPC-9`). Together, these datasets cover **`>450` sequencing runs** from **`>145` cancer patients** and **`20` reference donors or cell lines** across **`13` data types**. The benchmark uses **`0` synthetic reads**.

| Modality Group | Claims and Cohorts | Platforms and Sample Types | Key Reference Standards and Patient Cohorts |
| :--- | :--- | :--- | :--- |
| **Short-read whole genomes (germline and cancer)** | `C01`, `C03`, `C08`, `C11`, `C12` | Illumina, Element `AVITI`, PacBio `Onso`, Ultima `UG100`, MGI `DNBSEQ`, Roche `Axelios-1`, `BAM` vs `CRAM` | NIST GIAB `HG001` to `HG005` (Ashkenazi Trio), `HG008` pancreatic cancer pair, FDA `SEQC2 HCC1395`, `COLO829` melanoma, `CASTLE Hs578T` |
| **Long-read genomes, phasing, and DNA methylation** | `C15`, `C16`, `HPC-8`, `HPC-9` | PacBio `HiFi` (`Revio`) and Oxford Nanopore `R10.4.1` simplex and duplex with native `CpG` methylation tags | `HG002` Trio, `HG005`, `HG008`, `COLO829`, `HCC1395`, `Hs578T`, and clinical hereditary cancer blood (`ONT`) |
| **Exomes and formalin-fixed (`FFPE`) tumors** | `C02`, `C04`, `C14`, `HPC-1`, `HPC-2` | Fresh and `1h` to `24h` `FFPE`-damaged whole exomes (`WES`) and whole genomes | GIAB exomes, `SEQC2` `FFPE` time-course, `29` surgical `FFPE` vs frozen patient exomes, and `7` mesothelioma patients |
| **PCR amplicon, myeloid cancer, and `MSI` panels** | `C05`, `C06`, `C08-D3`, `HPC-5` | Two-primer PCR, single-primer extension (`SPE`), Ion Torrent, `dMMR` vs `MSS` colorectal lines | `50` adult `AML` runs (*FLT3*-ITD), `10` `MPN` patients (*CALR*), `14` surgical `CRC` patients, `Horizon` standards |
| **UMI consensus and liquid biopsy (`ctDNA`)** | `C07`, `C13`, `C18`, `HPC-3`, `HPC-6` | Duplex and simplex UMI cell-free DNA (`fgumi`, `fgbio`, `UMI-tools`, `DRAGEN`), `1` to `250 ng` input, tumor-in-normal (`TiN`) | All `8` FDA `SEQC2` ctDNA panels, `>95` zero-variant (`0% WT`) blanks, `134` metastatic `CRC` plasma, tissue, and white-blood-cell runs (`~40` patients) |
| **Spliced `RNA-Seq` and `CRISPR` editing** | `C09`, `C10`, `C17` | Short-read (`STAR`, `HISAT2`) and long-read (`PacBio Kinnex`) `RNA-Seq`; on- and off-target `CRISPR` amplicons | GIAB `RNA-Seq`, `HCC1395` and mesothelioma tumor `DNA+RNA` pairs, *MET* exon 14 skipping, human *RAG1*/*RAG2* `CRISPR` edits |

## Methods

We compare `6` caller arms on the same alignments and truth regions:

| Study Arm | Configuration | What It Measures |
| :--- | :--- | :--- |
| **`Arm A` (`VarDictJava` Parity)** | `--compat=vardictjava` (`0` fixes) | Baseline behavior matching original `VarDictJava v1.8.3` |
| **`Arm B0_v11`** | `--compat=v1.1` (`32` fixes) | Locked (`frozen`) `VarDictRust v1.1` release snapshot (`32` fixes) for reproducible older pipelines |
| **`Arm B0_v12`** | `--compat=v1.2` (`53` fixes) | Locked (`frozen`) `VarDictRust v1.2` release snapshot (`53` fixes) for reproducible older pipelines |
| **`Arm B1` (`v1.3.0` Fixes)** | `--compat=v1.3` / `--compat=off` (`56` fixes) | All `56` accuracy, UMI, phasing, and VCF fixes in `VarDictRust v1.3.0` (candidate `v2.0.0` default) |
| **`Arm B2` & `B2_cal` (Presets)** | `--preset wgs\|wes\|amplicon\|ctdna\|hifi\|ont` | Current workflow presets (`Arm B2`) and presets calibrated on held-out donors (`B2_cal`) |
| **`Arm SoC` (External Callers)** | `DRAGEN`, `DeepSomatic v1.11`, `DeepVariant`, `Mutect2`, `Strelka2`, `ClairS`, `Clair3`, `SAGE`, `LoFreq`, `FiLT3r` | Accuracy gap against standard-of-care (`SoC`) external callers, including `chr1` and tumors outside `DeepSomatic` training |

Five rules keep the comparison fair and reproducible:

- **Hold-out testing by donor:** We never tune thresholds and test them on the same person or cell line. We tune parameters on one donor group and score them only on held-out donors (`Leave-One-Specimen-Out`).
- **Donor-clustered statistics:** We group multiple runs from one patient into a single cluster rather than counting them as independent samples. Across decision `Gates A-G` below, we control false discoveries with Holm-Bonferroni (`alpha = 0.05`).
- **Clinical biomarker checks:** We check predicted protein changes (`HGVSp`) on NCCN Tier-1 cancer drivers against the `UTA` `hgvs` reference database. We measure Tumor Mutational Burden (`TMB`) only on panels covering at least `0.80 Mb` of coding DNA. On long reads, we check haplotype phasing with `Aardvark v1.3.0` and `CpG` methylation with `ont-modkit`.
- **Liquid-biopsy blank and `CHIP` controls:** We measure false-positive floors (`LoB`) and `95%` detection limits (`LoD95`) across `>95` zero-variant wild-type (`0% WT`) blanks. On plasma `ctDNA`, we also run matched white-blood-cell filtering (`Plasma | PBMC`). Filtering out `PBMC` variants keeps age-related blood mutations (`CHIP` in *DNMT3A*, *TET2*, or *TP53*) from looking like tumor relapse.
- **Bounded-disk cloud streaming:** We stream public datasets in `10` donor pods (`Pods P1` to `P10`) and cap peak disk usage at `<= 506 GiB`. Before deleting a pod's full downloads, the pipeline saves small real-read slices for permanent CI regression tests.

## Go / No-Go Gates for `VarDictRust v2.0.0`

Every `v2.0.0` design choice must pass a fixed numerical gate recorded in `results/v200_go_nogo_verdict.json`:

| Gate | Decision | Pass Requirement |
| :--- | :--- | :--- |
| **`Gate A` (`Issue #184`)** | Make `--compat=off` the `v2.0.0` default; keep `--parity` (`VarDictJava` parity mode) forever and branch `release/v1.x` from `v1.3.x` | `0` net loss of NCCN Tier-1 drivers, non-inferior recall on reference genomes, and bit-identical VCF output on `x86_64` and `aarch64` |
| **`Gate B`** | Ship donor-calibrated presets for `14` use cases (`UC-1` to `UC-14`) and select `<= 8` owner-approved `v2.0.0` issues | Accuracy gain over current presets on held-out donors; rank candidate issues by how much of the gap to `Arm SoC` each closes |
| **`Gate C`** | Add multi-platform merging (such as `DNA + RNA` or `short + long` reads) | Beats single-platform calls on held-out donors by at least `+1.0%` recall or `-25%` false positives; merge output VCFs outside `VarDictRust` unless internal read pooling beats VCF merging by `+1.0%` |
| **`Gate D`** | Write three fragment-length `INFO` tags (`< 24` bytes/variant) and `Plasma \| PBMC` `CHIP` filters | Statistically significant `ctDNA` or `FFPE` false-positive drop on held-out donors with `0` sensitivity loss on sheared genomic DNA (`gDNA`) or myeloid panels |
| **`Gate E`** | Keep clinical hotspot priors outside the core binary (optional `--hotspot=builtin-solid\|builtin-heme` hook) | Post-VCF log-odds scoring on unadjusted `VarDictRust` `QUAL` scores matches in-engine prior scoring within `1e-4` `AUROC`, and `builtin-solid` falsely rescues `0` myeloid `CHIP` sites |
| **`Gate F`** | Weight `QUAL` by per-base UMI consensus error BAM tags (`ae/ad`, `ce/cE`) | Beats hard pass/fail UMI error-rate cutoffs on held-out `ctDNA` `AUROC` and `LoD95` while keeping `0` false positives across blank controls |
| **`Gate G` (`Issue #185`)** | Convert silent pre-VCF variant drops into visible soft `FILTER` tags where safe | `0` change to `FILTER=PASS` calls, `0` diff on frozen `--compat=vardictjava\|v1.1\|v1.2\|v1.3` tiers, and `<= +10%` runtime and memory overhead |

## Deliverables

- **Curated `v2.0.0` specification (`results/v200_curated_spec.md`):** We write `<= 8` prioritized, deduplicated, owner-approved draft issues, plus closure plans for `#184` and `#185`. The study auto-posts `0` issues to GitHub without owner sign-off.
- **Permanent CI test slices (`Tiers G1` to `G4`):** Before deleting streamed pod files, we save and verify real-read micro-BAMs and `72`-library slices across four automated CI test tiers.
- **Study slide deck (`50` to `60` slides in `.pptx`, `.odp`, and `.pdf`):** We build full benchmark scorecards, 300-DPI read-pileup figures, and a `"When Not to Use VarDictRust Alone"` clinical boundary table.
