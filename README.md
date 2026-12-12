<a id="readme"></a>
# VarDictRust (`vardictrust`)

[![CI](https://github.com/palakpsheth/VarDictRust/actions/workflows/ci.yml/badge.svg)](https://github.com/palakpsheth/VarDictRust/actions/workflows/ci.yml)
[![Differential Parity](https://github.com/palakpsheth/VarDictRust/actions/workflows/differential.yml/badge.svg)](https://github.com/palakpsheth/VarDictRust/actions/workflows/differential.yml)
[![Documentation Status](https://img.shields.io/readthedocs/vardictrust/latest?label=docs)](https://vardictrust.readthedocs.io/en/latest/)
[![Release](https://img.shields.io/github/v/release/palakpsheth/VarDictRust?color=blue)](https://github.com/palakpsheth/VarDictRust/releases)
[![Crates.io](https://img.shields.io/crates/v/vardictrust.svg?logo=rust)](https://crates.io/crates/vardictrust)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/vardictrust.svg?color=green)](https://anaconda.org/bioconda/vardictrust)
[![Nextflow nf-core](https://img.shields.io/badge/nf--core-vardictrust-23aa62?logo=nextflow&logoColor=white)](packaging/nf-core/modules/vardictrust/main.nf)
[![rewrites.bio](https://img.shields.io/badge/rewrites.bio-manifesto-blueviolet.svg)](https://rewrites.bio)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Security Policy](https://img.shields.io/badge/security-policy-blue.svg)](.github/SECURITY.md)

**VarDictRust** is a fast, memory-safe Rust NGS variant caller that delivers byte-identical results to [VarDictJava](https://github.com/AstraZeneca-NGS/VarDictJava) v1.8.3 by default (`--compat=vardictjava` / `--parity`)—with opt-in `--compat=off` accuracy, SV/mate-pileup, and SAM `=`/`X`-aligner fixes plus `--vcf-all-alleles` multi-allelic VCF emission—while running **3.3×–15.3× faster on WGS/WES** (up to **41.0× faster** on amplicons) in **7.6×–16.8× less memory**. It consolidates the Java → R → Perl pipeline (plus native multithreaded BGZF and `.tbi`/`.csi` indexing) into a **single binary**, eliminating JVM crashes, WGS out-of-memory errors, and runtime dependency friction.

- **Dual-Mode Parity & Opt-In Accuracy (`--compat=vardictjava|v1.1|v1.2|v1.3|off` & `--preset`):** Bitwise identical variant calls, `FILTER` tags, and somatic `STATUS` decisions to VarDictJava v1.8.3 by default (`--compat=vardictjava` / `--parity`, $\varepsilon = 10^{-6}$, 0 diffs), with opt-in `--compat=v1.1|v1.2|v1.3|off` activating up to 56 accuracy, SV/mate-pileup/VCFv4.2-BND-interop, `100 kbp` dynamic-halo tiling (`tile_span_100k`), somatic multi-allelic/amplicon/LOH/zeroed-normal-indel-`StrongSomatic`, spliced RNA-Seq overhang/stutter, anchored bilateral soft-clip rescue, `Q23` *cis*-MNV phasing, consensus-BAM/CRAM (`fgumi`/`fgbio`, `DRAGEN`, `UMI-tools`, including `-K` consensus-`'N'` exemption), Complex/MNV non-conflicting reference-depth (`AD[0]`/`REFBIAS`/`METH`), `-p` pileup left-alignment/sorting/seam dedup, VCF schema/Welford-SD, and `=`/`X`-aligner fixes (`##VarDictRustCompat=v1.1|v1.2|v1.3|off`) plus `--preset wgs|wes|amplicon|ctdna|hifi|ont` clinical workflow presets (`##VarDictRustPreset=<PRESET>`), `--hotspot` `Policy B` dual-assembly (`GRCh38`/`GRCh37`) somatic hotspot rescue (`INFO/HOTSPOT`), `--noise-model` polymer-stutter filtering, `--methylation` cis-CpG epigenetic annotation, `--orientation-bias` sample-adaptive `NetAsym` 12-channel MAP EM & `F1R2`/`F2R1` FFPE/8-oxoG filtering, `--vcf-all-alleles` multi-allelic emission, and `--amplicon-single-primer` (`-sp`) single-primer panel support.
- **High-Throughput Speed:** **3.3×–15.3× faster** on WGS/WES, **41.0× faster** on amplicon panels, and **4.00× parallel scaling** on 8 threads across full chromosomes (`7:43.23` $\to$ `1:55.87` on `chr1`, where VarDictJava OOM-crashes on 31 GiB hosts).
- **Bounded $O(1)$ Memory:** Flat RSS scaling ($1.33\times$ from 10 Mbp to 249 Mbp on Chr1, `1.49` $\to$ `1.98 GiB`), using **7.6×–16.8× less RAM** than VarDictJava on WGS/WES and **12.3× less RAM** than unchunked `vardictcpp` (`24.34 GiB`) on whole-chromosome 1.
- **Zero External Runtimes:** Prebuilt static Linux (`x86_64`/`aarch64` `musl`) and native Linux (`x86_64` `gnu`) / macOS (`arm64`/`x86_64`) binaries—no JVM, R, or Perl.
- **Robust by Construction:** `#![forbid(unsafe_code)]`. Malformed CIGARs, missing indexes, and corrupt records return actionable errors instead of crashing.

```bash
# Install via Bioconda (or see static binaries, Cargo, Seqera Wave containers & Nextflow below)
conda install -c bioconda -c conda-forge vardictrust

# Somatic paired calling (tumor vs normal) — emits standard VCFv4.2 to stdout
vardictrust -G GRCh38.fa -f 0.01 -N "TUMOR|NORMAL" -b "tumor.bam|normal.bam" -R chr7:55000000-55300000 > somatic.vcf

# Output format: standard VCFv4.2 with VarDict paired somatic annotations
# (19-field FORMAT: GT:DP:VD:ALD:RD:AD:AF:BIAS:PMEAN:PSTD:QUAL:QSTD:SBF:ODDRATIO:MQ:SN:HIAF:ADJAF:NM)
# CHROM  POS       ID  REF  ALT  QUAL  FILTER  INFO                                                                FORMAT                     TUMOR                             NORMAL
# chr7   55152340  .   G    A    184   PASS    STATUS=StrongSomatic;SAMPLE=TUMOR;TYPE=SNV;DP=120;VD=29;AF=0.2417;...  GT:DP:VD:ALD:RD:AD:...     0/1:120:29:15,14:46,45:91,29:...  0/0:115:0:0,0:58,57:115,0:...

# Opt-in v1.1.0+ correctness & multi-allelic mode
vardictrust -G GRCh38.fa -f 0.01 -N "TUMOR|NORMAL" -b "tumor.bam|normal.bam" -R chr7:55000000-55300000 --compat=off --vcf-all-alleles --output somatic.vcf.gz --tbi
```

Built under the [rewrites.bio](https://rewrites.bio) manifesto (*a faster, more robust tool that produces the same results* by default), with opt-in `v1.1+` correctness fixes (`--compat=off`) and consolidated VCF capabilities governed in [`ROADMAP.md`](ROADMAP.md). Migrating from `VarDictJava` + `teststrandbias.R`/`testsomatic.R` + `var2vcf_*.pl`? Start with the [VarDictJava Migration Guide](docs/migration.md). See the [Omnibus Empirical Validation Report](docs/validation/omnibus-empirical-validation.md) for biological provenance, mathematical proofs, and cohort datasets. The repository-tracked evaluation manuscript (compiled text, typeset PDFs, figures, tables, and one-command reproduction) lives in the [paper reproducibility package](paper/README.md): [manuscript](paper/manuscript.md) ([PDF](paper/manuscript.pdf)) and [supplement](paper/supplement.md) ([PDF](paper/supplement.pdf)).

---

## Table of Contents

- [Performance & Scaling Scoreboard](#performance--scaling-scoreboard)
- [Installation](#installation)
- [Usage & Pipeline Recipes](#usage--pipeline-recipes)
- [VarDictJava Migration Guide](docs/migration.md)
- [Operational Modalities](#operational-modalities)
- [Empirical Parity & Validation Status](#empirical-parity--validation-status)
- [Evaluation Manuscript & Reproducibility](#evaluation-manuscript--reproducibility)
- [Architectural Parity & Upstream Policy](#architectural-parity--upstream-policy)
- [CLI Parameter Reference](#cli-parameter-reference)
- [AI Tooling & Verification Transparency](#ai-tooling--verification-transparency)
- [Attribution & Citation](#attribution--citation)
- [License](#license)

---

<a id="performance--scaling-scoreboard"></a>
<a id="performance-scaling-scoreboard"></a>
## Performance & Scaling Scoreboard

Evaluated on an isolated GCP `n2-standard-32` host (Intel Xeon @ 2.80 GHz, Linux x86_64, local NVMe RAID-0), 8 worker threads (`-th 8`; `hg008-tier2` and `seqc2-exome-tier2` at `-th 4`²), comparing `vardictrust` against the `VarDictJava v1.8.3` pipeline (Java + R + Perl) and `vardictcpp`¹:

| Workload / Benchmark | Threads | VarDictJava Wall Time | vardictcpp Wall Time¹ | VarDictRust Wall Time | Speedup (vs Java) | VarDictJava Peak RSS | vardictcpp Peak RSS¹ | VarDictRust Peak RSS | Memory Use (vs Java) | Evidence Artifact |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :---: |
| **Targeted Amplicon Panel** | `8` (`-th 8`) | `0:02.05` | `0:03.75` ([`CPP-3`](docs/upstream-bugs.md#cpp-3)) | **`0:00.05`** | **41.0× faster** | `118.9 MiB` | `88.9 MiB` | **`14.2 MiB`** | **8.4× less** | [`amplicon-tier2.json`](benchmarks/evidence/amplicon-tier2.json) |
| **GIAB HG002 (chr20:10M–30M, 30×)** | `8` (`-th 8`) | `1:31.72` | `0:18.87` ([`CPP-9`](docs/upstream-bugs.md#cpp-9)) | **`0:24.34`** | **3.8× faster** | `4.02 GiB` | `853.1 MiB` | **`251.8 MiB`** | **16.4× less** | [`hg002-tier2.json`](benchmarks/evidence/hg002-tier2.json) |
| **SEQC2 HCC1395 Somatic Exome** | `4` (`-th 4`²) | `51:10.05` | `7:11.99` ([`CPP-9`](docs/upstream-bugs.md#cpp-9)) | **`6:47.84`** | **7.5× faster** | `3.70 GiB` | `2.15 GiB` | **`464.5 MiB`** | **8.2× less** | [`seqc2-exome-tier2.json`](benchmarks/evidence/seqc2-exome-tier2.json) |
| **SEQC2 HCC1395 Somatic Slices** | `8` (`-th 8`) | `0:27.44` | `0:06.14` ([`CPP-1`](docs/upstream-bugs.md#cpp-1)) | **`0:01.79`** | **15.3× faster** | `2.29 GiB` | `247.1 MiB` | **`309.8 MiB`** | **7.6× less** | [`seqc2-slices-tier2.json`](benchmarks/evidence/seqc2-slices-tier2.json) |
| **GIAB HG008 Somatic PDAC** | `4` (`-th 4`²) | `1:19.70` | `0:21.96` ([`CPP-9`](docs/upstream-bugs.md#cpp-9)) | **`0:24.20`** | **3.3× faster** | `3.34 GiB` | `303.6 MiB` | **`203.9 MiB`** | **16.8× less** | [`hg008-tier2.json`](benchmarks/evidence/hg008-tier2.json) |
| **GIAB HG008 CRAM-vs-BAM Twin** | `4` (`-th 4`²) | `0:15.81` (Rust BAM) | — | **`0:29.37` (Rust CRAM)** | **1.86× CRAM/BAM** | `207.0 MiB` (BAM) | — | **`1.03 GiB` (CRAM)** | **Bounded `512 MiB` cache** | [`hg008-cram-twin.json`](benchmarks/evidence/hg008-cram-twin.json) |
| **Whole Chromosome 1 Scale (249 Mbp)** | `1 → 8` (`-th 8`³) | `7:43.23` (Rust `-th 1`³; Java `OOM`) | `3:02.80` ([`CPP-5`](docs/upstream-bugs.md#cpp-5)) | **`1:55.87`** | **4.00× parallel** | `>31.0 GiB` (`OOM`³) | `24.34 GiB` ([`CPP-5`](docs/upstream-bugs.md#cpp-5)) | **`1.98 GiB`** | **1.33× flat RSS**⁴ | [`scale.json`](benchmarks/evidence/scale.json) |

¹ **`vardictcpp` comparison (`vardictcpp 3 hc52dbad_0`, bioconda).** Runs beside each benchmark under identical thread and timer constraints (`LC_ALL=C /usr/bin/time -v`). Release acceptance gates strictly on `VarDictRust == VarDictJava v1.8.3`; linked `CPP-*` codes document where `vardictcpp` diverges from `VarDictJava` (e.g., [`CPP-3`](docs/upstream-bugs.md#cpp-3) TSV-only `-a`, [`CPP-5`](docs/upstream-bugs.md#cpp-5) `24.34 GiB` unchunked `-R` RSS vs `815.7 MiB` with `--chunk 50000`, [`CPP-9`](docs/upstream-bugs.md#cpp-9) caller variant deltas).
² `hg008-tier2` and `seqc2-exome-tier2` run at `-th 4` because `VarDictJava` at `-th 8` is OOM-killed on 31 GiB hosts (bisected `1✓ / 4✓ / 8✗`); exact commands in evidence.
³ On `Whole Chromosome 1 Scale`, `VarDictJava` at `-th 8` OOMs on 31 GiB hosts (completed in `57:16.00` on an 8-core Ryzen host; see the [`Omnibus Empirical Validation Report`](docs/validation/omnibus-empirical-validation.md)); `7:43.23` (`463.23 s`) → **`1:55.87`** (`115.87 s`) reports the 3-run median 1-core vs 8-core `VarDictRust` parallel scaling on `chr1`.
⁴ **Flat $O(1)$ memory ratio ([Issues #197 and #384](https://github.com/AstraZeneca-NGS/VarDictJava/issues/197)):** Bounded halo-tile RAII streaming keeps peak RSS at `1.98 GiB` (`2,081,224 KB`) across all 249 Mbp of `chr1` vs `1.49 GiB` (`1,565,208 KB`) on a 10 Mbp slice (**1.33× RSS ratio** across a 25× span increase; pre-registered gate $\le 1.50\times$).

---

## Installation

VarDictRust ships across five channels: pre-compiled static/native binaries (`cargo-dist` with SLSA Level 3 provenance), Cargo (`crates.io`), multi-arch Seqera Wave containers, Bioconda (`conda`/`mamba`/`pixi`), and Nextflow (`nf-core/modules`).

### 1. Pre-Compiled Binaries (`cargo-dist` & SLSA Level 3 Provenance)

Prebuilt archives on [GitHub Releases](https://github.com/palakpsheth/VarDictRust/releases/latest) cover 5 targets: static Linux (`x86_64-unknown-linux-musl`, `aarch64-unknown-linux-musl`), native Linux (`x86_64-unknown-linux-gnu`), and native macOS (`aarch64-apple-darwin`, `x86_64-apple-darwin`):

```bash
# Option A: One-line shell installer (auto-detects Linux/macOS architecture)
curl --proto '=https' --tlsv1.2 -LsSf https://github.com/palakpsheth/VarDictRust/releases/latest/download/vardictrust-installer.sh | sh

# Option B: Manual download of standalone Linux x86_64 musl archive + SHA-256 & SLSA verification
curl -LO https://github.com/palakpsheth/VarDictRust/releases/latest/download/vardictrust-x86_64-unknown-linux-musl.tar.xz
curl -LO https://github.com/palakpsheth/VarDictRust/releases/latest/download/vardictrust-x86_64-unknown-linux-musl.tar.xz.sha256
sha256sum --check vardictrust-x86_64-unknown-linux-musl.tar.xz.sha256
gh attestation verify --owner palakpsheth vardictrust-x86_64-unknown-linux-musl.tar.xz
tar -xf vardictrust-x86_64-unknown-linux-musl.tar.xz && sudo mv vardictrust /usr/local/bin/
```

### 2. Install via Cargo

Requires a Rust stable toolchain (`rustc >= 1.91.0`):

```bash
# Install from crates.io
cargo install vardictrust

# Or build the latest tagged release from source
cargo install --git https://github.com/palakpsheth/VarDictRust.git --tag v1.3.0
```

### 3. Containerized Execution (Docker, Podman, Apptainer via Seqera Wave)

Multi-arch Seqera Wave containers bundle `vardictrust` and `htslib` (`bgzip`/`tabix`) from the published Bioconda package (pinned digests and exact package version tracked in [`packaging/nf-core/modules/vardictrust/meta.yml`](packaging/nf-core/modules/vardictrust/meta.yml) and [`environment.yml`](packaging/nf-core/modules/vardictrust/environment.yml)):

```bash
# Docker / Podman (linux/amd64: 8e6fd2fa9924d063 | linux/arm64: ad558d83a9c24379)
docker run --rm -v $(pwd):/data community.wave.seqera.io/library/htslib_vardictrust:8e6fd2fa9924d063 \
  vardictrust -G /data/ref.fa -b /data/sample.bam -R chr1:1000-2000 > output.vcf

# Apptainer / Singularity ORAS (linux/amd64: b603893bd98569d2 | linux/arm64: dcf7214823b2eb9c)
apptainer exec oras://community.wave.seqera.io/library/htslib_vardictrust:b603893bd98569d2 vardictrust --help
```

### 4. Conda / Bioconda (`conda`, `mamba`, `pixi`)

Pre-compiled packages (`linux-64`, `linux-aarch64`, `osx-arm64`, `osx-64`) on [Bioconda](https://anaconda.org/bioconda/vardictrust) ([`meta.yaml`](packaging/bioconda/recipes/vardictrust/meta.yaml)) install a standalone binary with no JVM, R, or Perl dependencies:

```bash
# Install into active environment (conda or mamba)
conda install -c bioconda -c conda-forge vardictrust
mamba install -c bioconda -c conda-forge vardictrust

# Create isolated environment
conda create -n vardictrust -c bioconda -c conda-forge vardictrust && conda activate vardictrust

# Install globally via pixi
pixi global install --channel conda-forge --channel bioconda vardictrust
```

### 5. Nextflow (`nf-core/modules`)

Install the [`vardictrust` module](packaging/nf-core/modules/vardictrust/main.nf) ([`meta.yml`](packaging/nf-core/modules/vardictrust/meta.yml), multi-arch Wave containers + `bgzip` output) into any Nextflow DSL2 pipeline:

```bash
nf-core modules install vardictrust
```

```groovy
include { VARDICTRUST } from './modules/nf-core/vardictrust/main'

workflow {
    // Germline: bams = sample.bam | Somatic: bams = [tumor.bam, normal.bam]
    // Default task.ext.args = '-c 1 -S 2 -E 3 -z'
    VARDICTRUST (
        ch_bam_bai_bed,   // tuple val(meta), path(bams), path(bais), path(bed)
        ch_fasta,         // tuple val(meta2), path(fasta)
        ch_fasta_fai      // tuple val(meta3), path(fasta_fai)
    )
}
```

### 10-Second Installation Verification

Verify BAM decoding, CIGAR realignment, and VCF emission:

```bash
# 1. Verify build and version metadata
vardictrust --version

# 2. Functional smoke test (from a repository checkout; emits single synthetic SNV in <0.1s)
vardictrust -G fixtures/micro/micro.ref.fa -b fixtures/micro/micro.bam -R chr1:40-260
```

---

<a id="usage-recipes"></a>
<a id="usage--pipeline-recipes"></a>
## Usage & Pipeline Recipes

<a id="preset-quickstart"></a>
### Recommended Quickstart for New NGS Projects (`--preset`, v1.1.0+)

Starting a new pipeline rather than migrating an existing `VarDictJava` script? Pass **`--preset <wgs|wes|amplicon|ctdna|hifi|ont>`** to automatically enable **standard `0`-based BED coordinates**, all 56 `--compat=off` VCF/somatic/SV/BND/RNA-Seq/dual-sclip/Q23-MNV/consensus-BAM/Complex-ref/pileup-sort/`100 kbp`-tiling/`--eqx` accuracy fixes, and modality-calibrated filters (any explicit CLI flag still overrides; see the [preset threshold table](docs/migration.md#clinical-workflow-presets)):

```bash
# Germline WES or WGS (standard 0-based BED, BAM or CRAM, direct BGZF + Tabix)
vardictrust --preset wes -G GRCh38.fa -b sample.bam -N SAMPLE \
  --vcf-all-alleles -th 8 --output sample.vcf.gz --tbi exome_0based.bed

# Paired tumor-normal somatic WES or FFPE WES (--preset wes enables learned NetAsym orientation-bias by default)
vardictrust --preset wes -G GRCh38.fa -b "tumor.bam|normal.bam" -N "TUMOR|NORMAL" \
  --vcf-all-alleles -th 8 --output somatic.vcf.gz --tbi exome_0based.bed

# Single-primer extension panel (QIAGEN QIAseq V3 / ArcherDX, 8-column amplicon BED)
vardictrust --preset amplicon -sp -G GRCh38.fa -b panel.bam -N SAMPLE \
  -th 8 --output panel.vcf.gz --tbi qiaseq_8col.bed

# Liquid-biopsy ctDNA (~0.05%–1% VAF + fgumi/DRAGEN/UMI-tools consensus interop + --hotspot=builtin-solid CHIP-safe Policy B + learned NetAsym OB)
vardictrust --preset ctdna --hotspot=builtin-solid -G GRCh38.fa -b cfdna.consensus.bam -N CFDNA \
  --adaptor AGATCGGAAGAGCACACGTCTGAACTCCAGTCA,AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
  --vcf-all-alleles -th 8 --output cfdna.vcf.gz --tbi hotspot_0based.bed

# PacBio HiFi or Oxford Nanopore R10.4+/UL long-read calling (pbmm2 / minimap2 --eqx BAM or CRAM)
vardictrust --preset hifi -G GRCh38.fa -b sample.hifi.bam -N SAMPLE \
  --vcf-all-alleles -th 8 --output hifi.vcf.gz --tbi targets_0based.bed
vardictrust --preset ont -G GRCh38.fa -b sample.ont.bam -N SAMPLE \
  --vcf-all-alleles -th 8 --output ont.vcf.gz --tbi targets_0based.bed
```

*Note for UMI / duplex ctDNA assays (`fgumi` / `fgbio` / `DRAGEN` / `UMI-tools` interop):* collapse molecular barcodes upstream with Fulcrum Genomics [`fgumi`](https://github.com/fulcrumgenomics/fgumi) (`fgumi extract` $\to$ `fgumi fastq | bwa mem -p -Y | fgumi zipper` $\to$ `fgumi sort --order template-coordinate` $\to$ `fgumi group` $\to$ `fgumi duplex` / `simplex` $\to$ `fgumi fastq | bwa mem -p -Y | fgumi zipper` $\to$ `fgumi filter` $\to$ `vardictrust --preset ctdna --hotspot=builtin-solid`; see [`docs/migration.md`](docs/migration.md#clinical-workflow-presets)), `fgbio`, Illumina `DRAGEN`, or `UMI-tools` (raw UMI read collapsing stays permanently delegated to dedicated upstream tools; [`ROADMAP.md`](ROADMAP.md)). Under `--compat=off` / `--preset`, `CompatProfile::consensus_bam_compat` (`Switch 42`) automatically neutralizes `cD >= 1` consensus `'N'`-masked `NM` inflation, preserves distinct `MI`/`UG` molecules under `-t`, and enforces strict per-base `DuplexBalanced` (`ad >= 1 && bd >= 1`, `ac == bc` non-`N` when both `ac` and `bc` are present, and `ae/ad <= 0.05 && be/bd <= 0.05`, with read-level `aD`/`bD` or `XV`/`XW` fallback when per-base `ad`/`bd` tags are absent) so single-strand mate overhangs are never miscounted as duplex-confirmed by `--hotspot` or `--orientation-bias`. For exact `VarDictJava v1.8.3` default parity (`--compat=vardictjava`), omit `--preset` and `--compat=off` in recipes `1–5` below (recipe `3`'s paired somatic `-sp` example passes `--compat=off` because upstream `VarDictJava v1.8.3` lacks paired somatic amplicon VCF support and `-sp`).

> [!WARNING]
> **The Silent BED Coordinate Trap (`-c 1 -S 2 -E 3 -z` When `--preset` Is Omitted):**
> - **3-, 4-, 5-, and 6-Column BED Files (`chr start end ...`):** VarDict defaults to 13-column UCSC `refGene` columns (`-c 3 -S 7 -E 8 -s 10 -e 11 -g 13`, 1-based inclusive) and auto-detects 8-column amplicon BEDs. Omitting `-c` on a 4-column BED triggers VarDictJava's `CUSTOM_BED_ROW_FORMAT` quirk (`thick_start=3, thick_end=1, gene=2`, 0-based indices), which parses column 4 as an integer and drops every interval where `start < end`. Whenever `--preset` is omitted, pass **`-c 1 -S 2 -E 3 -g 4 -z`** on standard 4-column 0-based BED files (and **`-c 1 -S 2 -E 3 -z`** on 3-, 5-, and 6-column 0-based BED files) to prevent silent interval drops, coordinate shifts, or parser aborts; see the [VarDictJava Migration Guide](docs/migration.md) for side-by-side pipeline translation.
> - **Direct Region Specification:** Pass `-R chr:start-end[:gene]` to bypass BED parsing.

### 1. Germline Single-Sample Calling

Constitutional variant discovery from single-sample WGS, WES, or targeted panels:

```bash
vardictrust -G GRCh38.fa -f 0.01 -N SAMPLE -b sample.bam -c 1 -S 2 -E 3 -z targets.bed > germline.vcf
```

### 2. Somatic Paired Calling (Tumor vs Normal)

Pair-matched somatic calling with LOH detection and somatic `STATUS` classification (`StrongSomatic`, `LikelySomatic`, `Germline`, `SampleSpecific`):

```bash
vardictrust -G GRCh38.fa -f 0.01 -N "TUMOR|NORMAL" -b "tumor.bam|normal.bam" -c 1 -S 2 -E 3 -z target.bed > somatic.vcf
```

### 3. Targeted Amplicon Panels (8-Column BED, Single-Primer `-sp` & Paired Somatic)

Trims primer bias artifacts (`AMPBIAS`) using overlapping primer coordinates from an 8-column BED file (`chr, start, end, gene, score, strand, insert_start, insert_end`). For QIAseq / ArcherDX single-primer extension (SPE) panels—where `col8 == col3` (5'-primed) or `col7 == col2` (3'-primed) and opposite fragment ends shear randomly—pass `-sp` (`--amplicon-single-primer`); for paired tumor-normal amplicon calling, add `--compat=off`:

```bash
# Single-sample two-primer amplicon panel
vardictrust -G GRCh38.fa -f 0.01 -N SAMPLE -a 10:0.95 -z -b amplicon.bam amplicon_8col.bed > amplicon.vcf

# Single-primer extension (QIAseq / ArcherDX) paired tumor-normal amplicon panel
vardictrust -G GRCh38.fa -f 0.01 -N "TUMOR|NORMAL" -b "tumor.bam|normal.bam" -a 10:0.95 -sp -z --compat=off qiaseq_8col.bed > somatic_amp.vcf
```

### 4. RNA-Seq Splicing Analysis

Quantifies splice junction coverage and outputs a 4-column intron count matrix (`-i` / `--splice`):

```bash
vardictrust -G GRCh38.fa -i -b rna.bam -c 1 -S 2 -E 3 -z junctions.bed > splice_counts.txt
```

### 5. High-Throughput Streaming UNIX Pipeline

Stream from indexed BAM/CRAM files into compressed, tabix-indexed VCF archives, or write multithreaded BGZF output and run telemetry directly:

```bash
# Stream into bcftools + tabix
vardictrust -G GRCh38.fa -f 0.01 -N SAMPLE -b sample.bam -R chr1:1000000-2000000 -th 8 \
  | bcftools filter -i 'FILTER="PASS"' -Oz -o filtered.vcf.gz \
  && tabix -p vcf filtered.vcf.gz

# Or write native multithreaded BGZF VCF + Tabix (.tbi) index + JSON run telemetry directly
vardictrust -G GRCh38.fa -f 0.01 -N SAMPLE -b sample.bam -R chr1:1000000-2000000 -th 8 \
  --output filtered.vcf.gz --tbi --stats-json stats.json
```

### 6. Correctness Mode (--compat=off|v1.1|v1.2|v1.3), =/X Alignments & Multi-Allelic VCF (v1.1.0+)

Enable all 56 `CompatProfile` accuracy, SV/mate-pileup, somatic multi-allelic/amplicon/LOH/zeroed-normal-indel-`StrongSomatic`, spliced RNA-Seq, anchored bilateral soft-clip rescue, `Q23` *cis*-MNV phasing, `fgumi`/`fgbio`/`DRAGEN`/`UMI-tools` consensus-BAM/CRAM (including `-K` consensus-`'N'` exemption), Complex/MNV non-conflicting reference-depth, `-p` pileup left-alignment/sorting/seam dedup, VCFv4.2/v4.3 SV/BND interop, `100 kbp` dynamic-halo tiling (`tile_span_100k`), Welford-SD, and SAM `=`/`X` (`minimap2 --eqx` / `pbmm2`) fixes (`##VarDictRustCompat=off`), or pin a minor-series profile via `--compat=v1.1` (immutable `v1.1.0` switches `1..=32`, `##VarDictRustCompat=v1.1`), `--compat=v1.2` (immutable `v1.2.1` switches `1..=53`, `##VarDictRustCompat=v1.2`), or `--compat=v1.3` (`v1.3` series latest switches `1..=56`, `##VarDictRustCompat=v1.3`), alongside multi-allelic VCF emission:

```bash
vardictrust -G GRCh38.fa -f 0.01 -N SAMPLE -b eqx_aligned.bam -c 1 -S 2 -E 3 -z targets.bed --compat=off --vcf-all-alleles --output calls.vcf.gz --tbi
```

---

## Operational Modalities

| Modality | Engine Mode & Flag Signature | Input Assays | Output Schema | Typical Use Case |
| :--- | :--- | :--- | :--- | :--- |
| **Germline Calling** | `SimpleMode` (`-b sample.bam`) | WGS, WES, Targeted Panels | `VCFv4.2` (`10` cols) or `.var` (`36` / `38` cols with `--fisher`; `37` / `39` with `-J` / `--crispr`) | Constitutional SNV, InDel, and MNV discovery; family trios; population cohorts. |
| **Somatic Paired Calling** | `SomaticMode` (`-b "tumor\|normal"`) | Paired Tumor / Normal WGS & WES | `VCFv4.2` (`11` cols) or `.var` (`55` / `61` cols with `--fisher`) | Cancer somatic mutations down to 1% AF, LOH detection, `STATUS` classification. |
| **Targeted Amplicon Panel** | `AmpliconMode` (`-a 10:0.95` [`-sp`]; paired with `--compat=off`) | AmpliSeq, QIAseq SPE, Ion Torrent, PCR Panels | `VCFv4.2` (`10` / `11` cols) or `.var` (`38`/`40` or `55`/`61` cols) | Two-primer and single-primer (`-sp`) panels; trims primer bias ([`AMPBIAS`](DIVERGENCES.md#amplicon-primer-trimming)) via 8-col BED. |
| **RNA-Seq Splicing** | `SplicingMode` (`-i` / `--splice`) | Spliced RNA-Seq BAM / CRAM | `4` columns (`Sample`, `Chr`, `Intron`, `Intron count`) | Exon-intron splice junction quantification and split-read intron coverage matrix. |
| **Structural Variants & CRISPR** | SVs: `SimpleMode` / `SomaticMode` (`-L`); CRISPR: `SimpleMode` only (`-J`, `-j`) | Short-Read/Long-Read WGS, WES, CRISPR Assays | `VCFv4.2` (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`) + `SimpleMode`-only `;CRISPR=<INT>` (`.var`: `37` / `39` cols) | Large split-read/discordant-mate SV discovery (disable via `-U`) and `SimpleMode`-only CRISPR cut-site (`-J`/`-j`) scoring. |
| **Pileup-Only Inspection** | `SimpleMode` / `AmpliconMode` (`-p`) | Any Indexed BAM / CRAM | `VCFv4.2` or `.var` across every reference locus | Unfiltered per-base depth, reference quality, and non-variant pileup auditing (including [`--emit-intermediate -p` to `vartovcf` gVCF/mutagenesis piping](docs/migration.md#mutagenesis-gvcf-vartovcf-pipe)). |

> [!NOTE]
> **Assumptions & Coordinate Conventions:**
> - **Coordinate Contracts:** BAM/CRAM alignments use 0-based half-open intervals (`[start, end)`); VCF records use 1-based closed intervals (`[start, end]`). Passing `-z` (or `-z 1`) shifts `start` (and amplicon `insert_start`) by `+1` when `start < end` (leaving `end` and single-base `start == end` intervals unchanged).
> - **Statistical Rounding:** Variant frequencies (`AF`), quality scores (`QUAL`), and p-values use IEEE 754 round-to-nearest-even (**Banker's rounding**), matching Java `RoundingMode.HALF_EVEN` and R `round()` by default ([`round_half_even`](DIVERGENCES.md#statistical-rounding--floating-point-half-even), replicating OpenJDK `DecimalFormat` fixed-point underflow ties) and exact binary IEEE 754 ties via `round_half_even_compat` under `--compat=off`.
> - **Compatibility Profiles (`--compat=vardictjava|v1.1|v1.2|v1.3|off`):** Default invocations (`--compat=vardictjava`, aliases `vardictjava-1.8.3` / `1.8.3`, or `--parity`) preserve 100% VarDictJava v1.8.3 byte-for-byte parity; opt-in `--compat=v1.1` pins immutable `v1.1.0` switches `1..=32` (`##VarDictRustCompat=v1.1`), `--compat=v1.2` pins immutable `v1.2.1` switches `1..=53` (`##VarDictRustCompat=v1.2`), `--compat=v1.3` pins `v1.3` series latest switches `1..=56` (`##VarDictRustCompat=v1.3`), and rolling `--compat=off` activates all 56 [`CompatProfile`](ROADMAP.md) correctness switches (`##VarDictRustCompat=off`).
> - **Multi-Allelic Collapsing:** Single-sample and paired somatic VCF output select the top-AF candidate per locus by default matching [`var2vcf_valid.pl` / `var2vcf_paired.pl`](DIVERGENCES.md#consolidation-of-the-three-language-pipeline); pass `--vcf-all-alleles` (`--all-alleles`) to emit all alleles at multi-allelic loci (`var2vcf_*.pl -A`).

---

<a id="validation-status"></a>
<a id="empirical-parity--validation-status"></a>
<a id="empirical-parity-validation-status"></a>
## Empirical Parity & Validation Status

Every release passes dual-engine differential testing against **VarDictJava v1.8.3** (commit `0886261`, Perl submodule `009e017`; pinned in [`UPSTREAM.toml`](UPSTREAM.toml)) in default parity mode (`--compat=vardictjava`), alongside diff-confinement verification under `--compat=off`, and matches biological ground truth across reference benchmarks:

### 1. Three-Way Parity Matrix (VarDictJava vs VarDictRust vs vardictcpp)

All comparisons evaluate end-to-end VCF output under float tolerance $\varepsilon = 10^{-6}$:

| Dataset / Benchmark | Modality | Target Region / Assay | Verification Tier | VarDictJava Variants | VarDictRust Variants | vardictcpp Variants¹ | Rust vs Java Parity | vardictcpp vs Java Parity¹ |
| :--- | :--- | :--- | :---: | :--- | :--- | :--- | :--- | :--- |
| **Upstream Integration Corpus** | `Simple`, `Somatic`, `Amplicon` | 92 micro-fixtures | **[Tier-1](docs/testing/test-matrix-and-ci-audit.md#tier-1)** | `91 PASS / 1 XFAIL*` | **`91 PASS / 1 XFAIL*`** | `34 PASS / 32 MISMATCH / 26 SKIP` | **MATCH** (0 live diffs) | [`MISMATCH (CPP-1)`](docs/upstream-bugs.md#cpp-1), [`SKIP (CPP-4)`](docs/upstream-bugs.md#cpp-4) |
| **GIAB HG002 Germline WGS** | `SimpleMode` (Germline) | `chr20:10M–30M` (30×) | **[Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2)** | `227,562` | **`227,562`** | `227,560` | **MATCH** (0 diffs, $\varepsilon = 10^{-6}$) | [`MISMATCH (CPP-9)`](docs/upstream-bugs.md#cpp-9), [`CPP-1`](docs/upstream-bugs.md#cpp-1) |
| **GIAB HG002 Full 22-Autosome WGS** | `SimpleMode` (Germline) | `chr1..chr22` (`482,436` $\le 50\text{kbp}$ GIAB tiles) | **[Tier-3](docs/testing/test-matrix-and-ci-audit.md#tier-3)** | `8,111,171` | **`8,111,171`** | `8,111,565` | **MATCH** (`22/22` chrs Gates A–D: count + `PASS` site + `rtg vcfeval` byte-identical) | [`MISMATCH (CPP-9)`](docs/upstream-bugs.md#cpp-9) (`+394` calls; `+24/-15` TP) |
| **SEQC2 HCC1395/BL Exome** | `SomaticMode` (`tumor\|normal`) | Whole Exome (WES) | **[Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2)** | `623,444` | **`623,444`** | `623,442` | **MATCH** (0 diffs, $\varepsilon = 10^{-6}$) | [`MISMATCH (CPP-9)`](docs/upstream-bugs.md#cpp-9), [`CPP-1`](docs/upstream-bugs.md#cpp-1) |
| **SEQC2 Somatic Slices** | `SomaticMode` (`tumor\|normal`) | `chr1, 2, 3, 17, 19, 21` slices | **[Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2)** | `4,151` | **`4,151`** | `4,151` | **MATCH** (0 diffs in SNV/InDel/SV) | [`MISMATCH (CPP-1)`](docs/upstream-bugs.md#cpp-1), [`CPP-9`](docs/upstream-bugs.md#cpp-9) |
| **GIAB HG008 Somatic PDAC** | `SomaticMode` (`tumor\|normal`) | PDAC high-depth slices | **[Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2)** | `18,426` | **`18,426`** | `18,425` | **MATCH** (0 diffs in somatic status) | [`MISMATCH (CPP-9)`](docs/upstream-bugs.md#cpp-9), [`CPP-1`](docs/upstream-bugs.md#cpp-1) |
| **GIAB HG008 CRAM Twin** | `SomaticMode` (CRAM vs BAM) | PDAC CRAM reference decode | **[Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2)** | `18,426` | **`18,426`** | `18,425` | **MATCH** (0 diffs, BAM == CRAM) | [`MISMATCH (CPP-9)`](docs/upstream-bugs.md#cpp-9), [`CPP-1`](docs/upstream-bugs.md#cpp-1) |
| **Targeted Amplicon Panel** | `AmpliconMode` (`-a 10:0.95`) | Overlapping primer assay | **[Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2)** | `2` | **`2`** | `N/A` (TSV-only) | **MATCH** (0 diffs, `AMPBIAS`) | [`SKIP (CPP-3)`](docs/upstream-bugs.md#cpp-3) |
| **Chr1 Scale Benchmark** | `SimpleMode` (Germline) | `chr1:1–248,956,422` (249 Mbp) | **[Level 5 Scale](docs/testing/test-matrix-and-ci-audit.md#level-5)** | `N/A` | **`N/A`** | `N/A` | **PASS** (scaling) | [`MISMATCH (CPP-5)`](docs/upstream-bugs.md#cpp-5), [`CPP-1`](docs/upstream-bugs.md#cpp-1) |
| **Extended Modalities Suite** | `Splicing`, `<INV>`, `<DUP>`, CRISPR, Flags | 17 biological assays | **[Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2)** | `4,977` (`17/17 PASS`) | **`4,977` (`17/17 PASS`)** | `2,304` (`0/17 PASS`) | **MATCH** (0 diffs in `.var` & VCF) | [`SKIP (CPP-3)`](docs/upstream-bugs.md#cpp-3), [`MISMATCH (CPP-1)`](docs/upstream-bugs.md#cpp-1), [`CPP-2`](docs/upstream-bugs.md#cpp-2), [`CPP-7`](docs/upstream-bugs.md#cpp-7), [`CPP-8`](docs/upstream-bugs.md#cpp-8), [`CPP-10`](docs/upstream-bugs.md#cpp-10) |
| **Multi-Modal Multi-Slice Suite** | `Germline`, `Somatic`, `RNA` | 18 slices across 6 cohorts & 9 chrs | **[Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2)** | `1,129` (`18/18 PASS`) | **`1,129` (`18/18 PASS`)** | `1,103` (`0/18 PASS`) | **MATCH** (0 diffs, GRCh38 & b37) | `SKIP (-i)`, [`MISMATCH (CPP-1)`](docs/upstream-bugs.md#cpp-1), [`CPP-9`](docs/upstream-bugs.md#cpp-9) |

\* *The 91 PASS / 1 XFAIL metric compares against static files in `VarDictJava/testdata/integrationtestcases/`. For `hard_clip_case.fa`, the upstream fixture encodes conflicting reference chunks ([Class D / UB-4](docs/upstream-bugs.md#ub-4)); against live `VarDictJava v1.8.3`, VarDictRust matches 100% (7/7 `.var` rows, 5/5 VCF variants, 0 diffs).*
¹ **`vardictcpp` third-arm comparison (`vardictcpp 3 hc52dbad_0`, bioconda).** Executed beside each Tier-1/Tier-2 comparator arm; the release gate remains strictly `VarDictRust == VarDictJava v1.8.3` in default parity mode (`--compat=vardictjava`), supplemented by diff-confinement verification under `--compat=off`. Linked `CPP-*` identifiers reference [`docs/upstream-bugs.md`](docs/upstream-bugs.md#cpp-divergences).

- **Intermediate Table Parity ([Tier-1](docs/testing/test-matrix-and-ci-audit.md#tier-1)):** Intermediate `.var` tables match 100% of upstream columns and ordering (Simple: 36/38; Amplicon: 38/40; Somatic: 55/61 without/with `--fisher`). Standard CLI output is VCFv4.2 (10 or 11 columns); `-i` emits a 4-column intron count table.
- **92-Chromosome Per-Contig Parity Suite ([`docs/validation/chr-parity-v107.md`](docs/validation/chr-parity-v107.md), [`benchmarks/chr-parity-v107.json`](benchmarks/chr-parity-v107.json)):** Certified **`92 / 92` chromosome runs `MATCH`** (`0` diffs vs `VarDictJava v1.8.3`) across `70` Tier-2 full-VCF `compare_vcf.py` runs (`HG008_WGS_Somatic` `21` chrs, `SEQC2_Paired_Somatic` `24` chrs, `SEQC2_Single_Sample_Scale` `24` chrs, `HG002_chr20_Full_VCF` `1` chr) and `22` Tier-3 Gates A–D count/`PASS`-site/`rtg vcfeval` concordance runs (`HG002_Full_WGS_GIAB_v4.2.1` `chr1..chr22`, `8,111,171` total / `7,292,435` `vcfeval` `PASS` variants, `5/5` `rtg vcfeval` files byte-identical to `VarDictJava v1.8.3`).
- **Full-Corpus 12-Cell Sweep ([Omnibus Empirical Validation Report](docs/validation/omnibus-empirical-validation.md)):** Certified **89 / 89 MATCH** (`fp=0, fn=0` across `1,202,444` oracle `.var`/`.vcf`/splice records) spanning `7,361×–173,132×` ultra-deep AML MRD panels, `51.8 GiB` HG002 STAR RNA-Seq (`-i` splice & cDNA), whole-chromosome `-R chr1:1-249250621`, `--fisher` stress matrices, and CRAM 3.0 twins.

<a id="2-ground-truth-concordance-tier-3-via-rtg-vcfeval-vardictcpp-advisory"></a>
### 2. Ground Truth Concordance ([Tier-3](docs/testing/test-matrix-and-ci-audit.md#tier-3) via RTG vcfeval)

Evaluated against physical ground truth using Real Time Genomics [`rtg vcfeval`](docs/validation/omnibus-empirical-validation.md#pillar-1):

| Benchmark Dataset | Truth Standard | Assay / Threshold | Java & Rust Sites (TP / FP / FN) | vardictcpp Sites (TP / FP / FN)¹ | VarDictJava vcfeval | VarDictRust vcfeval | vardictcpp vcfeval¹ | Rust vs Java | vardictcpp Notes¹ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :---: | :--- |
| **GIAB HG002** (`chr20` Operating Point) | NIST v4.2.1 High-Confidence | Germline (`QUAL >= 128`) | `22,748 / 553 / 871` | `22,748 / 553 / 871` | `F1: 0.9699 (P: 0.9763, R: 0.9635)` | **`F1: 0.9699 (P: 0.9763, R: 0.9635)`** | `F1: 0.9699 (P: 0.9763, R: 0.9635)` | **EQUAL** | [`CPP-6`](docs/upstream-bugs.md#cpp-6) |
| **GIAB HG002** (`chr20` Raw Baseline) | NIST v4.2.1 High-Confidence | Germline (`None` / raw) | `22,803 / 22,458 / 813` | `22,803 / 22,442 / 813` | `F1: 0.6622 (P: 0.5038, R: 0.9659)` | **`F1: 0.6622 (P: 0.5038, R: 0.9659)`** | `F1: 0.6624 (P: 0.5040, R: 0.9659)` | **EQUAL** | [`CPP-6`](docs/upstream-bugs.md#cpp-6), [`CPP-9`](docs/upstream-bugs.md#cpp-9) |
| **GIAB HG002** (`chr1..chr22` Operating Point) | NIST v4.2.1 High-Confidence | Full 22-Autosome WGS (`QUAL >= 103`) | `3,675,845 / 98,898 / 169,002` | `3,675,843 / 98,875 / 169,006` | `F1: 0.9651 (P: 0.9738, R: 0.9566)` | **`F1: 0.9651 (P: 0.9738, R: 0.9566)`** | `F1: 0.9651 (P: 0.9738, R: 0.9566)` | **EQUAL** | [`CPP-9`](docs/upstream-bugs.md#cpp-9) |
| **GIAB HG002** (`chr1..chr22` Raw Baseline) | NIST v4.2.1 High-Confidence | Full 22-Autosome WGS (`None` / raw) | `3,688,079 / 3,604,334 / 156,281` | `3,688,070 / 3,604,277 / 156,295` | `F1: 0.6624 (P: 0.5057, R: 0.9598)` | **`F1: 0.6624 (P: 0.5057, R: 0.9598)`** | `F1: 0.6624 (P: 0.5057, R: 0.9598)` | **EQUAL** | [`CPP-9`](docs/upstream-bugs.md#cpp-9) (`+24/-15` TP) |
| **GIAB HG005** (Operating Point) | NIST v4.2.1 Han Chinese | Germline (`QUAL >= 226`) | `29 / 1 / 1` | `29 / 1 / 1` | `F1: 0.9667 (P: 0.9667, R: 0.9667)` | **`F1: 0.9667 (P: 0.9667, R: 0.9667)`** | `F1: 0.9667 (P: 0.9667, R: 0.9667)` | **EQUAL** | [`CPP-6`](docs/upstream-bugs.md#cpp-6) |
| **GIAB NA24385 b37** (Operating Point) | NIST v4.2.1 Ashkenazi Son | Germline b37 (`QUAL >= 160`) | `5 / 0 / 0` | `5 / 0 / 0` | `F1: 1.0000 (P: 1.0000, R: 1.0000)` | **`F1: 1.0000 (P: 1.0000, R: 1.0000)`** | `F1: 1.0000 (P: 1.0000, R: 1.0000)` | **EQUAL** | [`CPP-6`](docs/upstream-bugs.md#cpp-6), [`CPP-7`](docs/upstream-bugs.md#cpp-7) |
| **SEQC2 HCC1395** (Raw Baseline) | SEQC2 v1.2.1 Somatic Truth | Somatic (`None` / raw) | `1,056 / 11,334 / 140` | `1,056 / 11,333 / 140` | `F1: 0.1555 (P: 0.0852, R: 0.8842)` | **`F1: 0.1555 (P: 0.0852, R: 0.8842)`** | `F1: 0.1555 (P: 0.0852, R: 0.8842)` | **EQUAL** | [`CPP-6`](docs/upstream-bugs.md#cpp-6), [`CPP-9`](docs/upstream-bugs.md#cpp-9) |
| **GIAB HG008** (Raw Baseline) | NIST Draft Benchmark v0.3 | Somatic (`None` / raw) | `575 / 1,565 / 288` | `575 / 1,563 / 288` | `F1: 0.3856 (P: 0.2687, R: 0.6825)` | **`F1: 0.3856 (P: 0.2687, R: 0.6825)`** | `F1: 0.3858 (P: 0.2689, R: 0.6825)` | **EQUAL** | [`CPP-6`](docs/upstream-bugs.md#cpp-6), [`CPP-9`](docs/upstream-bugs.md#cpp-9) |

¹ **`vardictcpp` vcfeval normalization (`vardictcpp 3 hc52dbad_0`).** Native `vardictcpp -vcf` omits `##contig` headers ([`CPP-6`](docs/upstream-bugs.md#cpp-6)) and strips `chr` on ambiguous b37 FASTAs ([`CPP-7`](docs/upstream-bugs.md#cpp-7)); the concordance harness injects contigs before `rtg vcfeval`. Residual 1–16 FP deltas on raw HG002, SEQC2, and HG008 reflect [`CPP-9`](docs/upstream-bugs.md#cpp-9); `VarDictRust` and `VarDictJava` produce identical TP, FP, FN, Precision, Recall, and $F_1$ across every threshold.

*See the [`Omnibus Empirical Validation Report`](docs/validation/omnibus-empirical-validation.md) for reference checksums and reproduction commands across all 10 cohorts and 17 modalities, and [`docs/testing/test-matrix-and-ci-audit.md`](docs/testing/test-matrix-and-ci-audit.md) for the Seven-Level Testing Matrix.*

---

<a id="evaluation-manuscript--reproducibility"></a>
<a id="evaluation-manuscript-reproducibility"></a>
## Evaluation Manuscript & Reproducibility

The `v1.0.6` cloud benchmark study and `v1.1.0` clinical `--compat=off` and `--preset` validation expansion are written up as a repository-tracked manuscript (not yet peer-reviewed): [manuscript](paper/manuscript.md) ([typeset PDF](paper/manuscript.pdf)) with [supplement](paper/supplement.md) ([typeset PDF](paper/supplement.pdf)).

- **Oracle equivalence** — Tier-1/2 parity across 13 modes and the 87-arm sweep ([Table 1](paper/tables/table1.md), [Figure 1](paper/figures/fig1.svg)).
- **AML replication** — benchmark replication and field-caller comparison ([Table 2](paper/tables/table2.md), [Figure 2](paper/figures/fig2.svg)).
- **Truth accuracy** — germline/somatic truth sets and QUAL operating points ([Table 3](paper/tables/table3.md), [Figure 3](paper/figures/fig3.svg)).
- **Bounded-memory scaling** — multicore work-stealing and node packing ([Table 4](paper/tables/table4.md), [Figure 4](paper/figures/fig4.svg)).
- **Whole-genome scaling** — unchunked full chromosomes vs callable intervals ([Table 5](paper/tables/table5.md), [Figure 5](paper/figures/fig5.svg)).
- **Cross-platform generalization** — 10 chemistries and the 70-cell GA4GH stratification ([Table 6](paper/tables/table6.md), [Figure 6](paper/figures/fig6.svg)).
- **New-biology discovery** — GIAB v5.0q/CMRG/Mosaic via unchunked calling ([Table 7](paper/tables/table7.md), [Figure 7](paper/figures/fig7.svg)).
- **Caller landscape & hardening** — deep-learning/commercial comparison, low-VAF titration, supply-chain ([Table 8](paper/tables/table8.md), [Figure 8](paper/figures/fig8.svg)).
- **Opt-in clinical fixes & presets** — targeted VCFv4.2/v4.3 schema/canonicalization fixes, diploid subclonal somatic truth recovery, and workflow presets ([Table 9](paper/tables/table9.md), [Figure 9](paper/figures/fig9.svg)).

Figures ([`fig1..fig9`](paper/figures/)) and tables ([main 1–9 and supplementary S1–S7](paper/tables/)) regenerate deterministically via the [paper reproducibility package](paper/README.md) (`bash paper/reproduce_all.sh`).

---

<a id="architectural-parity--upstream-policy"></a>
<a id="architectural-parity-upstream-policy"></a>
## Architectural Parity & Upstream Policy

VarDictRust enforces the **[rewrites.bio](https://rewrites.bio) Prime Directive**:

1. **Fidelity by Default:** Matches every VarDictJava v1.8.3 output decision on valid inputs in default parity mode (`--compat=vardictjava` / `--parity`), including IEEE 754 banker's rounding ([`round_half_even`](DIVERGENCES.md#statistical-rounding--floating-point-half-even)), exact odds ratios, OpenJDK [`JavaHashMap`](DIVERGENCES.md#ub-3-var-row-order-across-positions-follows-hashmap-iteration-order-282-family) iteration order, and in-engine somatic classification ([`SomaticPostProcessModule`](DIVERGENCES.md#somatic-status-determination)).
2. **Robustness by Construction:** Enforces `#![forbid(unsafe_code)]` and returns `Result<_, VardictError>` without panicking where VarDictJava crashes on malformed CIGARs ([`modifyCigar` #341 family](docs/upstream-bugs.md), [PR #402](DIVERGENCES.md#category-1-cigar-and-realignment-resilience) — safely skipped per read by default and repaired via `cigar_homopolymer_merge` under `--compat=off`), null pointers, or missing indexes ([Issue #187](DIVERGENCES.md#category-7-cli-diagnostics-and-error-messages)).
3. **Bounded Memory at Any Depth:** Processes reads in bounded halo tiles with cross-tile `.var` boundary deduplication (`SplitVarDeduper`, `200 kbp` retention window), disk-backed whole-stream VCF candidate spilling (`SpillableVcfAccumulator` above `8 MiB`), and zero-allocation hot-path stack scratch buffers, eliminating whole-chromosome JVM heap exhaustion ([Issues #197 and #384](https://github.com/AstraZeneca-NGS/VarDictJava/issues/197)).
4. **Dual-Mode Compatibility & Opt-In Features:** Replicates upstream output quirks by default ([UB-1 through UB-7](docs/upstream-bugs.md)), pinned explicitly via `--parity` / `--compat=vardictjava` (aliases `vardictjava-1.8.3`, `1.8.3`); opt-in `--compat=v1.1` (`1..=32`) / `--compat=v1.2` (`1..=53`, immutable `v1.2.1`) / `--compat=v1.3` (`1..=56`, `v1.3` series latest) / `--compat=off` activates up to 56 `CompatProfile` switches (`sanitize_sample_info`, `standard_dup_symbolic_alt`, `shift3_3prime_alleles`, `strict_region_bounds`, `suppress_pileup_sentinels`, `live_duprate`, `preserve_mixed_sex_contigs`, `cigar_homopolymer_merge`, `eqx_cigar_read_length`, `preserve_discordant_svs`, `mark_dup_sv_inclusive_end`, `sv_lazy_mate_pileup`, `exact_binary_half_even`, `reconcile_vd_dp`, `coordinate_sorted_vars`, `exact_35_overlap`, `exact_cigar_dlen_match`, `somatic_continue_after_bad_var`, `adaptor_all_consensus_dirs`, `canonical_sv_vcf_anchoring`, `paired_somatic_amplicon`, `cigar_strip_outer_hard_clips`, `nonnegative_subtracted_means`, `reconcile_strand_and_hq_sums`, `reconcile_rd_vd_dp`, `sanitize_iupac_alt_alleles`, `sv_respect_min_len`, `pileup_preserve_shifted_ref`, `recompute_vartype_after_adj_complex`, `strict_vcf_ad_number_r`, `omit_nonsv_vcf_end`, `canonical_vcf_gt`, `sclip_majority_count_first`, `mate_overlap_both_strands`, `canonical_vcf_complex_left_align`, `somatic_reconcile_split_alleles`, `adj_snv_full_sclip_match`, `indel_only_shift3`, `somatic_loh_homozygous_alt`, `mnp_exact_right_fold`, `strict_unspanned_lgins_stitch`, `consensus_bam_compat`, `insertion_hicov_and_local_amp_dp`, `mnp_cis_haplotype_phasing`, `complex_indel_and_lgins_concordance`, `spliced_overhang_and_homopolymer_filter`, `somatic_multiallelic_loh_rescue`, `continuous_pstd_qstd`, `sv_downstream_vcf_interop`, `tile_span_100k`, `consensus_n_exempt_with_include_n`, `complex_non_conflicting_ref_depth`, `pileup_left_align_sort_and_seam`, `cigar_rescue_anchored_dual_sclip`, `cigar_mnv_no_plus5_qcliff`, and `somatic_is_noise_indel_strong`, stamping `##VarDictRustCompat={v1.1|v1.2|v1.3|off}` in VCF headers without per-bug `--fix` flag sprawl) alongside explicit opt-in CLI capabilities (`--preset wgs|wes|amplicon|ctdna|hifi|ont`, `--hotspot`, `--orientation-bias`, `--noise-model`, `--methylation`, `--vcf-all-alleles` / `--all-alleles`, `--amplicon-single-primer` / `-sp`, `--output`, `--tbi` / `--csi`, `--stats-json`) per [`ROADMAP.md`](ROADMAP.md).
5. **Documented Quirks & Testing Matrix:** Cataloged in [`DIVERGENCES.md`](DIVERGENCES.md) and [`docs/testing/test-matrix-and-ci-audit.md`](docs/testing/test-matrix-and-ci-audit.md).

---

## CLI Parameter Reference

The CLI surface (`96` CLI flags across 7 functional groups) combines full VarDictJava v1.8.3 [`CmdParser.java`](https://github.com/AstraZeneca-NGS/VarDictJava/blob/0886261/src/main/java/com/astrazeneca/vardict/CmdParser.java) flag parity with `--amplicon-single-primer` (`-sp`), all 18/18 consolidated `var2vcf_valid.pl` / `var2vcf_paired.pl` post-filters plus `--hotspot`, `--orientation-bias`, `--noise-model`, and `--methylation`, `--compat=vardictjava|v1.1|v1.2|v1.3|off` profile selection, `--preset wgs|wes|amplicon|ctdna|hifi|ont` clinical workflow presets, and native compressed VCF/index/telemetry options (see the [Migration Guide](docs/migration.md) for side-by-side pipeline translation), verified by differential testing:

*Evidence Status Vocabulary:*
- `corpus` — Verified against integration corpus test cases or [Tier-2](docs/testing/test-matrix-and-ci-audit.md#tier-2) oracle sweeps.
- `unexercised` — Implemented to Java source specification without dedicated corpus fixtures (`0` flags — all supported VarDictJava engine flags are `corpus`, `no-output`, or `parity-exempt`).
- `no-output` — Performance or concurrency flag; does not alter output bytes.
- `parity-exempt` — Accepted for CLI compatibility matching upstream semantics.

### 1. Core Inputs & Outputs

| Short | Long | Description | Default | Status |
| :--- | :--- | :--- | :--- | :--- |
| `-G` | `--reference` | Reference FASTA file path (`.fai` index required) | required | `corpus` |
| `-b` | `--bam` | Indexed BAM/CRAM; somatic: `"tumor.bam\|normal.bam"` | required | `corpus` |
| `-N` | `--name` | Sample name (somatic: `"TUMOR\|NORMAL"`) | derived from BAM | `corpus` |
| `-n` | — | Regular expression (`REGEXP`) to extract sample name from BAM filename | — | `corpus` |
| `-R` | `--region` | Region `chr:start-end[:gene]` instead of BED | — | `corpus` |
| positional | — | BED file (used when `-R` absent) | — | `corpus` |
| `-h` | `--header` | Print `.var` column header before results (not help; use `-H`/`-?`/`--help`) | off | `corpus` |
| `-H`, `-?` | `--help` | Print CLI help message and exit (also accepts `--?`) | — | `parity-exempt` |
| — | `--version` | Print version, upstream provenance, and AI disclosure metadata | — | `parity-exempt` |
| — | `--completions` | Print shell completion script (`bash`, `zsh`, or `fish` `<SHELL>`) to `stdout` and exit | — | `parity-exempt` |
| — | `--manpage` | Print standalone `roff` `vardictrust(1)` manual page to `stdout` and exit | — | `parity-exempt` |
| — | `--output` | Write output (`.vcf`, `.var`, or `-i` splice counts) directly to file; `.gz`/`.bgz` suffixes use multithreaded BGZF (`StagedFileTarget` + `File::sync_all` + input-collision guard) | `stdout` | `parity-exempt` |
| — | `--tbi`, `--index` | Write a pure-Rust Tabix (`.tbi`) index alongside a BGZF-compressed `--output` `.vcf.gz`/`.vcf.bgz` file (`noodles::tabix`; contigs `<= 512 Mbp`, hints `--csi` above `512 Mbp`) | off | `parity-exempt` |
| — | `--csi` | Write a pure-Rust CSI (`.csi`) index alongside a BGZF-compressed `--output` `.vcf.gz`/`.vcf.bgz` file (`noodles::csi` with 16 kbp linear-window `loffset` propagation for spanning SVs; supports contigs `> 512 Mbp`) | off | `parity-exempt` |
| — | `--stats-json` | Write run telemetry JSON (`mode`, `threads`, `regions_count`, `tiles_count`, `elapsed_ms`, `peak_rss_kb`, `exceptions_caught`) to `<PATH>` | — | `no-output` |
| — | `--parity` | Explicitly lock 100% VarDictJava v1.8.3 byte-for-byte parity mode (default in `v1.x`) | on | `parity-exempt` |
| — | `--compat` | Pin target compatibility contract (`'vardictjava'` [aliases `'vardictjava-1.8.3'`, `'1.8.3'`] for 100% upstream parity, `'v1.1'` [alias `'1.1'`] for immutable `v1.1.0` switches `1..=32` [`##VarDictRustCompat=v1.1`], `'v1.2'` [alias `'1.2'`] for immutable `v1.2.1` switches `1..=53` [`##VarDictRustCompat=v1.2`], `'v1.3'` [alias `'1.3'`] for `v1.3` series latest switches `1..=56` [`##VarDictRustCompat=v1.3`], or `'off'` to activate all 56 `CompatProfile` accuracy, SV/mate-pileup, somatic multi-allelic/amplicon/LOH/zeroed-normal-indel-`StrongSomatic`, spliced RNA-Seq, anchored bilateral soft-clip rescue, `Q23` *cis*-MNV phasing, `fgumi`/`fgbio`/`DRAGEN`/`UMI-tools` consensus-BAM/CRAM [including `-K` consensus-`'N'` exemption], Complex/MNV non-conflicting reference-depth, `-p` pileup left-alignment/sorting/seam dedup, VCFv4.2/v4.3 SV/BND interop, `100 kbp` dynamic-halo tiling, Welford-SD, and SAM `=`/`X` fixes [`##VarDictRustCompat=off`]) | `vardictjava` | `parity-exempt` |
| — | `--preset` | Clinical workflow preset (`wgs`, `wes`, `amplicon`, `ctdna`, `hifi`, or `ont` `<PRESET>`): enables `--compat=off` by default (accepts explicit `--compat=v1.1\|v1.2\|v1.3\|off`; stamps `##VarDictRustPreset=<PRESET>`), 0-based BED coordinates (preserving 1-based `-R`), and modality-calibrated candidate/VCF `FILTER` defaults (`--preset wes\|ctdna` enable `--orientation-bias=learn` [stamping `##VarDictRustOrientationPrior`] by default; `--preset hifi\|ont` enable `--noise-model=0.005`, leave `--vcf-max-nm` unset, emit phased `FORMAT/GT` + `FORMAT/PS`, `INFO/HAP` [`HP:i:1,HP:i:2` ALT counts] & `INFO/HPS` [dominant `PS:i`], and apply `FILTER=HapBias`; explicit CLI flags override preset defaults — see [`docs/migration.md`](docs/migration.md#clinical-workflow-presets); for paired T/N somatic cfDNA/WBC workflows add `--paired-strict`, and for `< 5%` VAF somatic WGS add `-f 0.01`) | — | `parity-exempt` |
| — | `--emit-intermediate` | Emit legacy `.var` table instead of VCF | off | `corpus` |
| `-d` | — | Delimiter for splitting region info | `\t` | `corpus` |
| `-v` | — | Accepted and ignored (never read by VarDictJava v1.8.3) | — | `parity-exempt` |
| `-y` | `--verbose` | Verbose mode | off | `no-output` |
| `-D` | `--debug` | Debug mode (append per-read debug columns to `.var`) | off | `corpus` |
| — | `--DP`, `--default-printer` | Debug print destination (`OUT` or `ERR`; alias: `--defaultPrinter`) | — | `corpus` |

### 2. VCF Post-Filtering (var2vcf)

| Short | Long | Description | Default | Status |
| :--- | :--- | :--- | :--- | :--- |
| — | `--no-end` | Omit `END` tag in VCF `INFO` (ports `var2vcf_valid.pl -E`; `-E <COL>` and `--compat=off` `omit_nonsv_vcf_end` omit non-SV `INFO/END`, while symbolic SVs under `--compat=off` retain `INFO/END` unless `--no-end` / `--noend` is passed explicitly) | off | `parity-exempt` |
| — | `--pass-only` | Emit only `PASS` variants in VCF output (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -S`) | off | `parity-exempt` |
| — | `--paired-strict` | Disable germline rescue in paired somatic VCF filtering, enable `FILTER=P<FLOAT>` (via `--vcf-pval`), and emit `INFO` `Flag` annotations `P0.01Likely` and `InDelLikely` (ports `var2vcf_paired.pl -M`) | off | `parity-exempt` |
| — | `--vcf-all-alleles`, `--all-alleles` | Emit all alleles at the same position in single-sample, amplicon, and paired somatic VCF output instead of collapsing to the top-AF winner (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -A`) | off | `parity-exempt` |
| — | `--vcf-pval` | Maximum Fisher p-value `<FLOAT>` for high-confidence somatic calls under `--paired-strict` (ports `var2vcf_paired.pl -P`) | `0.05` | `parity-exempt` |
| — | `--min-splitreads` | Minimum split reads `<INT>` required to emit symbolic structural variants in single-sample VCF output (ports `var2vcf_valid.pl -T`; under `--compat=off`, discordant-pair SVs with `SPANPAIR > 0` bypass the default `1` floor unless `--min-splitreads` is passed explicitly; `UB-5`) | `1` | `parity-exempt` |
| — | `--no-pstd-filter` | Disable `pSTD` (`PSTD=0`) read-position standard-deviation filter in single-sample VCF output (ports `var2vcf_valid.pl -P 0`) | off | `parity-exempt` |
| — | `--vcf-af` | Override VCF minimum allele-frequency filter (`f<FLOAT>`) and `0/0` vs `0/1` `GT` threshold `<FLOAT>` independently of engine `-f` (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -f`; `0` honored via `defined()` semantics) | `-f` (`0.02` if `-f 0` in single) | `parity-exempt` |
| — | `--vcf-min-depth` | Minimum total read depth `<INT>` (`DP`) for VCF `d<INT>` filter (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -d`) | `3` (single) / `5` (paired) | `parity-exempt` |
| — | `--vcf-min-vd` | Minimum variant read depth `<INT>` (`VD`) for VCF `v<INT>` filter (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -v`) | `2` (single) / `3` (paired) | `parity-exempt` |
| — | `--vcf-qmean` | Minimum mean base quality `<FLOAT>` (`QUAL`) for VCF `q<FLOAT>` filter (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -q`) | `22.5` | `parity-exempt` |
| — | `--vcf-mapq` | Minimum mean mapping quality `<FLOAT>` (`MQ`) for VCF `Q<FLOAT>` filter (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -Q`) | `10` (single) / `0` (paired) | `parity-exempt` |
| — | `--vcf-pmean` | Minimum mean read-position distance `<FLOAT>` (`PMEAN`) for VCF `p<FLOAT>` filter (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -p`) | `8` | `parity-exempt` |
| — | `--vcf-sn` | Minimum signal-to-noise ratio `<FLOAT>` (`SN`) for VCF `SN<FLOAT>` filter (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -o`) | `1.5` | `parity-exempt` |
| — | `--vcf-max-nm` | Maximum mean mismatches `<FLOAT>` (`NM`) before VCF `NM<FLOAT>` filter (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -m`; unset by default under `--preset hifi\|ont` unless `--vcf-max-nm` is passed explicitly) | `5.25` (unset on `--preset hifi\|ont`) | `parity-exempt` |
| — | `--vcf-gt-freq` | Homozygous-alt genotype gap `<FLOAT>` in `[0, 1]` (`GT` is `1/1` if `1 - AF < <FLOAT>`, else `1/0` if `AF >= 0.5`, else `0/1` if `AF >= --vcf-af`/`-f`, else `0/0`; under `--compat=v1.1\|v1.2\|v1.3\|off`, `canonical_vcf_gt` [`Switch 32`] normalizes unphased `1/0` to `0/1` and promotes non-dot `0/0` carriers [`VD > 0`] to `0/1`; on `--preset hifi\|ont` with `--vcf-gt-freq` omitted, concrete non-SV `GT` + `FORMAT/PS` are resolved to phased `1\|1`, `1\|0`, or `0\|1` with `PS=<HPS>` from `HP:i` phased haplotype read counts when dominant phase-set fraction `>= 0.85`, `HPS > 0`, and phased depth `>= 8` [else unphased `GT` + `PS=.`]; ports `var2vcf_valid.pl` / `var2vcf_paired.pl -F`) | `0.2` | `parity-exempt` |
| — | `--vcf-msi` | Non-monomer microsatellite (`MSILEN > 1`) repeat threshold `<FLOAT>` for VCF `MSI<FLOAT>` filter (ports `var2vcf_valid.pl` / `var2vcf_paired.pl -I`) | `12` | `parity-exempt` |
| — | `--vcf-cluster-dist` | Adjacent SNV-only cluster window `<INT>` in bp for VCF `Cluster<INT>bp` filter across single-sample, amplicon, and paired somatic streams (evaluates `PASS` SNVs only; ports `var2vcf_valid.pl` / `var2vcf_paired.pl -c`) | `0` | `parity-exempt` |
| — | `--orientation-bias` | Annotate `F1R2`/`F2R1` read-pair orientation counts, `INFO/OBP` & `SOB`, and optionally apply `FILTER=OrientationBias` via `--orientation-bias[=MAX_AF:MIN_SOB:MAX_OBP\|learn[:MAX_FDR]\|annotate\|off]` (`0.10:0.80:0.01` when bare; `=learn[:MAX_FDR]` fits sample-adaptive 12-channel `NetAsym` MAP EM Beta-Binomial posteriors [`0.05` default FDR; default on `--preset wes\|ctdna`] and stamps `##VarDictRustOrientationPrior=model=NetAsym12;iters=8;n=<N>;A>C=<f1>:<f2>;...` in VCF headers; `=annotate` emits `OBP`/`SOB`/`F1R2`/`F2R1` without filtering; `=off` disables both; strict per-base `ad`/`bd` duplex guard under `--compat=off`) | off (`learn` on `--preset wes\|ctdna`) | `parity-exempt` |
| — | `--hotspot` | Annotate `INFO/HOTSPOT` and apply `Policy B` somatic hotspot rescue via `--hotspot[=FILE\|builtin\|builtin-solid\|builtin-heme[:MIN_AF:MIN_VD]\|off]` (`=builtin` loads the 6-resource [9-publication] dual-assembly `GRCh38`/`GRCh37` pan-cancer catalog verified against `.fai` contig lengths; `=builtin-solid` selects the `CHIP`-safe solid-tumor lineage subset excluding hematologic/myeloid-restricted loci; `=builtin-heme` selects the hematologic/myeloid lineage subset; `min_af = 0.0005`, `min_vd = 2` on simplex or `VD >= 1` when per-base duplex-confirmed `duplex_cnt >= 1`; `=off` [aliases `none`, `false`] disables rescue) | off | `parity-exempt` |
| — | `--noise-model` | Annotate calibrated Beta-Binomial polymer-stutter upper-tail p-value `INFO/ERRP` and optionally apply `FILTER=PolymerNoise` via `--noise-model[=MAX_ERRP\|annotate\|off]` (`0.005` when bare and enabled by default in `--preset hifi\|ont`; `=annotate` emits `ERRP` without filtering; `=off` disables both; `100%` immunity on SNVs, SVs, and non-repeat indels) | off (`0.005` on `--preset hifi\|ont`) | `parity-exempt` |
| — | `--methylation` | Annotate 5mC+5hmC cis-CpG epigenetic fractions within `±200 bp` (`FORMAT/METH` `Number=R` and `INFO/DMETH` `ALT - REF` difference) from SAM `MM:Z` and `ML:B:C` tags | off | `parity-exempt` |

*Additional Opt-In VCF Headers & Long-Read Tags:* Learned orientation-bias runs (`--orientation-bias=learn`, including `--preset wes|ctdna`) stamp `##VarDictRustOrientationPrior=model=NetAsym12;iters=8;n=<N>;A>C=<f1>:<f2>;...` (12 directional SNV channels). Long-read presets (`--preset hifi|ont`) emit phased `FORMAT/GT` (`1|0`, `0|1`, `1|1`) with `FORMAT/PS` (`Number=1,Type=Integer`: phase set identifier, `.` when unphased), `INFO/HAP` (`Number=2,Type=Integer`: phased ALT counts on `HP:i:1,HP:i:2`), `INFO/HPS` (`Number=1,Type=Integer`: dominant `PS:i` phase set ID), and `FILTER=HapBias` (`Unphased homopolymer/repeat indel artifact contradicting local HP:i haplotype structure`, evaluated in single-sample mode and on paired somatic tumor calls when normal `VD == 0`).

### 3. Coordinate & BED Column Mapping

| Short | Long | Description | Default | Status |
| :--- | :--- | :--- | :--- | :--- |
| `-c` | — | BED chromosome column (1-based; default 3 for 13-col UCSC `refGene`; 8-col amplicon BED auto-detected; omitting `-c` on a 4-col BED triggers VarDictJava's `CUSTOM_BED_ROW_FORMAT` quirk, so pass `-c 1 -S 2 -E 3 -g 4 -z` without `--preset`) | `3` | `corpus` |
| `-S` | — | BED start column (default 7 for 13-col UCSC `refGene`) | `7` | `corpus` |
| `-E` | — | BED end column (default 8 for 13-col UCSC `refGene`; also omits single-sample non-SV VCF `INFO/END` matching `var2vcf_valid.pl -E`, while symbolic SVs under `--compat=off` retain `INFO/END` unless `--no-end` / `--noend` is passed) | `8` | `corpus` |
| `-s` | — | BED segment-start column | `10` (= `-S` if set) | `corpus` |
| `-e` | — | BED segment-end column | `11` (= `-E` if set) | `corpus` |
| `-g` | — | BED gene column | `13` | `corpus` |
| `-z` | — | BED coordinates are 0-based half-open | off (1-based) | `corpus` |
| `-x` | — | Region extension (bp) for non-amplicon BED intervals and `-R` regions (not applied to 8-col amplicon BEDs) | `0` | `corpus` |
| `-X` | — | Nucleotide extension | `2` | `corpus` |
| `-Y` | `--ref-extension` | Reference extension beyond region bounds (bp) | `1200` | `corpus` |

### 4. Variant Calling & Quality Thresholds

| Short | Long | Description | Default | Status |
| :--- | :--- | :--- | :--- | :--- |
| `-f` | `--af-threshold` | Allele-frequency threshold | `0.01` | `corpus` |
| `-r` | — | Minimum variant reads | `2` | `corpus` |
| `-q` | — | Minimum base quality | `22.5` | `corpus` |
| `-Q` | — | Minimum mapping quality | — | `corpus` |
| `-P` | — | Mean read position filter | `5` | `corpus` |
| `-m` | — | Maximum mismatches | `8` | `corpus` |
| `-M` | — | Min match+insertion read length (shorter reads ignored) | `0` | `corpus` |
| `-B` | — | Minimum reads for bias | `2` | `corpus` |
| `-o` | — | qratio filter | `1.5` | `corpus` |
| `-O` | — | Output MAPQ threshold | `0` | `corpus` |
| `-F` | — | SAM flag filter | `0x504` | `corpus` |
| `-k` | — | Local realignment 0/1 | `1` | `corpus` |
| `-3` | — | Move indels to 3′ ([`moveIndelsTo3`](ROADMAP.md)) | off | `corpus` |
| `-K` | — | Include Ns in depth calculation | off | `corpus` |
| `-p` | — | Pileup-only mode | off | `corpus` |
| `-t` | `--dedup` | Remove duplicated reads in `RecordPreprocessor`: deduplicates single-end and `PNEXT < 10` reads on `(start, mate_ref, mate_pos)` and paired unmapped-mate (`0x8`, `PNEXT >= 10`) reads on `(start, CIGAR)` (leaving mapped paired-end `PNEXT >= 10` reads unkeyed to SAM `0x400` under `-F 0x504`, while SV discordant mate clusters track `(start, mate_end)`; `Switch 42` preserves distinct `MI`/`UG` consensus molecules and `Switch 6` tracks live `u64` `DUPRATE`) | off | `corpus` |
| `-u` | — | Unique mode: count overlapping mates once (forward read) | off | `corpus` |
| `-UN` | `--UN` | Unique mode: count overlapping mates once (first read in pair) | off | `corpus` |
| `-T` | `--trim` | Trim bases after `INT` bases in each read (`0` = disabled) | `0` | `corpus` |
| — | `--VS` | SAM/BAM validation stringency (`SILENT` or `LENIENT`; `STRICT` unsupported) | `LENIENT` | `parity-exempt` |
| — | `--adaptor` | Adaptor sequence(s), comma-separated, excluded from realignment | — | `corpus` |

### 5. Modality Flags: Somatic & Amplicon

| Short | Long | Description | Default | Status |
| :--- | :--- | :--- | :--- | :--- |
| `-V` | — | Low-frequency noise ceiling (`lofreq`) for somatic/LOH classification (`< lofreq` normal AF / `> 1 - lofreq` germline/LOH margin) | `0.05` | `corpus` |
| — | `--fisher` | In-engine Fisher exact test (p-value / odds ratio) | off | `corpus` |
| `-a` | `--amplicon` | Amplicon mode `"int:float"` (distance:fraction) | auto `10:0.95` on 8-col BED | `corpus` |
| `-sp` | `--amplicon-single-primer` | Single-primer extension amplicon mode: check `-a` distance only on primed edge (`col8 == col3` or `col7 == col2`) and bypass un-primed overlap fraction ([`AstraZeneca-NGS/VarDictJava#303`](https://github.com/AstraZeneca-NGS/VarDictJava/pull/303)) | off | `corpus` |
| `-i` | `--splice` | RNA splicing mode (emits sorted 4-column intron count table) | off | `corpus` |
| — | `--mfreq` | Mono frequency threshold | `0.25` | `corpus` |
| — | `--nmfreq` | Non-monomer MSI frequency threshold (`msint > 1`, `msi >= 12`) | `0.1` | `corpus` |
| `-J` | `--crispr` | CRISPR cutting site coordinate | — | `corpus` |
| `-j` | — | CRISPR flanking size | — | `corpus` |

### 6. Structural Variants & Complex Indels

| Short | Long | Description | Default | Status |
| :--- | :--- | :--- | :--- | :--- |
| `-U` | `--nosv` | Disable structural variant calling | off | `corpus` |
| `-L` | — | SV minimum length in bp | `1000` | `corpus` |
| `-w` | `--insert-size` | Mean insert size (bp) for discordant SV cutoff (`insert_size + multiplier * insert_std`) | `300` | `corpus` |
| `-W` | `--insert-std` | Insert-size standard deviation (bp) for discordant SV cutoff | `100` | `corpus` |
| `-A` | — | Insert-size standard-deviation multiplier for discordant SV cutoff (not `var2vcf_*.pl -A`; use `--vcf-all-alleles`) | `4` | `corpus` |
| `-I` | — | Indel size | `50` | `corpus` |
| — | `--chimeric` | Chimeric read handling | off | `corpus` |
| — | `--deldupvar` | Delete/dup variant handling | off | `corpus` |

### 7. Performance & Concurrency

| Short | Long | Description | Default | Status |
| :--- | :--- | :--- | :--- | :--- |
| — | `--threads` | Thread count (`-th`/`--th`/`-th<N>` aliases; bare `-th` = all cores; falls back to `RAYON_NUM_THREADS` when `-th` is omitted) | `RAYON_NUM_THREADS` or all cores | `no-output` |
| — | `--tile-size` | Region tile size in bp (bounded-memory WGS) | auto (`<= 1 Mbp` untiled under `--compat=vardictjava\|v1.1`; `<= 100 kbp` untiled under `--compat=v1.2\|v1.3\|off` / `--preset` [`Switch 50`]; `100 kbp` tiles above ceiling with dynamic SV halo `max(base_halo, min(sv_min_len, 32_768) + 500)`; max `500 Mbp`) | `no-output` |

*Commons-CLI Single-Dash & `vardictcpp` Alias Compatibility:* Upstream Java single-dash long options (`-th`, `-th<N>`, `-UN`, `-sp`, `-fisher`, `-chimeric`, `-deldupvar`, `-nosv`, `-splice`, `-header`, `-dedup`, `-debug`, `-verbose`, `-amplicon`, `-DP`, `-default-printer`, `-defaultPrinter`, `-adaptor`, `-mfreq`, `-nmfreq`, `-insert-std`, `-insert-size`, `-ref-extension`, `-crispr`, `-trim`, `-VS`; plus unsupported `-downsample`, recognized before cluster splitting and rejected loudly), hidden double-dash `vardictcpp v2..v4` drop-in CLI aliases (`--vcfall` for `--vcf-all-alleles`, `--noend` for `--no-end`, `--vcfpass` for `--pass-only`, and `--vcf` for explicit VCF mode, which errors loudly with `VardictError::Parse` if combined with `--emit-intermediate` or `-i` / `-splice` / `--splice`, whereas legacy `-v` stays accepted and ignored; [`MHH-Bioinformatics-Hematology/vardictcpp#4`](https://github.com/MHH-Bioinformatics-Hematology/vardictcpp/pull/4)), and boolean-prefix short-option clusters (`-pz`, `-pz0`, `-uk`, `-ua`, `-pR`) are normalized transparently alongside standard `--` GNU long flags. All 48 GNU-only long flags reject single-dash typos (`-pass-only`, `-vcfpass`, `-paired-strict`, `-vcf-all-alleles`, `-all-alleles`, `-vcfall`, `-orientation-bias`, `-noise-model`, `-methylation`, `-hotspot`, `-vcf-pval`, `-min-splitreads`, `-no-pstd-filter`, `-vcf-af`, `-vcf-min-depth`, `-vcf-min-vd`, `-vcf-qmean`, `-vcf-mapq`, `-vcf-pmean`, `-vcf-sn`, `-vcf-max-nm`, `-vcf-gt-freq`, `-vcf-msi`, `-vcf-cluster-dist`, `-no-end`, `-noend`, `-vcf`, `-amplicon-single-primer`, `-output`, `-tbi`, `-csi`, `-index`, `-stats-json`, `-parity`, `-compat`, `-preset`, `-completions`, `-manpage`, `-reference`, `-bam`, `-af-threshold`, `-name`, `-region`, `-threads`, `-emit-intermediate`, `-tile-size`, `-version`, `-help`) with an actionable `--` hint before short-flag cluster splitting (`crates/vardictrust/src/cli.rs:34-172`).

*Loud-Error Legacy Flags (`AGENTS.md §12`):* Passing either of the 2 remaining unimplemented VarDictJava options (`-C`, `-Z` / `-downsample` / `--downsample`) or `-VS STRICT` fails fast with `VardictError::Unsupported`, paired BAM (`-b "tumor|normal"`) combined with amplicon mode (`-a`) in default `--compat=vardictjava` VCF mode fails fast with `VardictError::Unsupported` (`AstraZeneca-NGS/VarDictJava#378`; supported under `--compat=off` and `--preset amplicon`), unknown `--compat` targets fail fast with `VardictError::Unsupported`, and unknown `--preset` values or conflicting `--compat`/`--parity`/`--preset` flags fail fast with `VardictError::Parse` rather than ignoring the flag.

*Reproducible Profiling Hooks:* When compiled with opt-in Cargo features (`profile-cpu`, `profile-heap`, or `profile-dhat`), `vardictrust` honors `VARDICT_PROFILE_CPU`, `VARDICT_PROFILE_HEAP`, and `VARDICT_PROFILE_DHAT` output directory environment variables (driven via [`harness/profile.sh`](harness/README.md)).

---

<a id="ai-disclosure"></a>
<a id="ai-tooling--verification-transparency"></a>
<a id="ai-tooling-verification-transparency"></a>
## AI Tooling & Verification Transparency

Per the [rewrites.bio](https://rewrites.bio) manifesto, we disclose all AI tools, their operational roles, and human verification gates:

- **AI Systems Used:** Google DeepMind Gemini / Antigravity CLI, Anthropic Claude Code, and Qoder.
- **Scope of AI Assistance:** Implementation of core Rust modules under human architectural direction, cleanroom Rust statistical and VCF post-filtering routines, test harness engineering, and adversarial differential verification.
- **Verification Guarantee (Evidence Before Completion):** **Zero** AI-generated code was accepted on model assertion. Every algorithmic component was validated against VarDictJava v1.8.3 across 1028 automated Cargo workspace tests (754 core library tests, 110 corpus and modality parity tests, 76 engine behavior tests, 2 amplicon streaming memory tests, 3 CRAM stack tests, 6 audit memory and allocator integration tests, 40 CLI tests, and 37 CLI integration binary tests) enforcing a `>= 90%` line-coverage gate (`cargo-llvm-cov`), 9 ASan `cargo-fuzz` targets (`harness/run_deep_fuzz.sh`), 42 harness diagnostic self-tests (25 shell tests and 17 Python test suites), permanent two-tier 4-quadrant clinical confusion-matrix ratchets (`harness/confusion_ratchet.py`), the 92-case integration corpus, 10 slice fixtures, 18 multi-modal slices across 6 cohorts, the 89-job 12-cell full-corpus sweep, and multi-gigabyte public benchmarks (SEQC2, GIAB HG008, GIAB HG002, GIAB HG005, GIAB NA24385 b37) under float tolerance $\varepsilon = 10^{-6}$, with reproducibility documented in [`docs/testing/test-matrix-and-ci-audit.md`](docs/testing/test-matrix-and-ci-audit.md) and workflow skills in [`.agents/skills/`](AGENTS.md#19-repository-specific-agent-skills).

---

<a id="attribution--citation"></a>
<a id="attribution-citation"></a>
## Attribution & Citation

VarDictRust is authored and maintained by **[Palak Sheth](https://www.linkedin.com/in/palak-p-sheth/)** (<palakpsheth@gmail.com>), developed as an idiomatic Rust rewrite of **VarDict** and **VarDictJava** originally created by Zhongwu Lai and the AstraZeneca-NGS team:

> Lai Z, Markovets A, Ahdesmäki M, et al. VarDict: a novel and versatile variant caller for next-generation sequencing in cancer research. *Nucleic Acids Research*, 2016;44(11):e108. doi:[10.1093/nar/gkw227](https://doi.org/10.1093/nar/gkw227)

```bibtex
@article{lai2016vardict,
  author    = {Lai, Zhongwu and Markovets, Aleksandra and Ahdesmäki, Miika and Chapman, Brad and Hofmann, Oliver and McEwen, Robert and Johnson, Justin and Dougherty, Brian and Barrett, J. Carl and Dry, Jonathan R.},
  title     = {{VarDict: a novel and versatile variant caller for next-generation sequencing in cancer research}},
  journal   = {Nucleic Acids Research},
  volume    = {44},
  number    = {11},
  pages     = {e108},
  year      = {2016},
  doi       = {10.1093/nar/gkw227}
}

@article{seqc2_2021_reference,
  author    = {Fang, Li Tai and Zhu, Bin and Zhao, Yongmei and Chen, Wanqiu and Yang, Zhaowei and Kerrigan, Liz and others},
  title     = {{Establishing community reference samples, data and call sets for benchmarking cancer mutation detection using whole-genome sequencing}},
  journal   = {Nature Biotechnology},
  volume    = {39},
  number    = {9},
  pages     = {1151--1160},
  year      = {2021},
  doi       = {10.1038/s41587-021-00993-6}
}

@article{giab_2020_benchmark,
  author    = {Zook, Justin M. and Hansen, Nancy F. and Olson, Nathan D. and Chapman, Lesley and Mullikin, James C. and Xiao, Chunlin and others},
  title     = {{A robust benchmark for detection of germline large deletions and insertions}},
  journal   = {Nature Biotechnology},
  volume    = {38},
  number    = {11},
  pages     = {1347--1355},
  year      = {2020},
  doi       = {10.1038/s41587-020-0538-8}
}
```

If you use VarDictRust in published research, cite both Lai et al. (2016) and this software:

```bibtex
@software{sheth2026vardictrust,
  author    = {Sheth, Palak},
  title     = {{VarDictRust: Memory-Safe, High-Performance Variant Calling for NGS}},
  year      = {2026},
  version   = {1.3.0},
  url       = {https://github.com/palakpsheth/VarDictRust}
}
```
Full citation metadata is available in [`CITATION.cff`](CITATION.cff).

### Acknowledgments

We thank Nils Homer ([Fulcrum Genomics](https://fulcrumgenomics.com)), who reviewed the fgumi tag handling in `Switch 42` (`consensus_bam_compat`) and reported the `@PG` orientation, hard-clipped per-base tag, and duplicate auxiliary tag defects fixed in [Issue #204](https://github.com/palakpsheth/VarDictRust/issues/204). Any remaining errors are our own.

### Methodological, Specification & Dataset Citations (`--compat=off` & Clinical Opt-In Modules)

In accordance with [`AGENTS.md §15.10`](AGENTS.md#15-definition-of-done-every-change), opt-in `--compat=v1.1|v1.2|v1.3|off` switches, statistical/noise/orientation models, consensus/epigenetic tags, and the built-in `--hotspot` catalog build upon the following primary peer-reviewed publications and community specifications (while `Lai et al. 2016` remains the primary VarDict citation):

1. **Variant Left-Alignment (`Switches 3, 35`) & Numerical Kernels (`Switches 13, 48`, `stats/hypergeom.rs`):** Tan et al., *Bioinformatics* 2015 ([`doi:10.1093/bioinformatics/btv112`](https://doi.org/10.1093/bioinformatics/btv112)); Welford, *Technometrics* 1962 ([`doi:10.1080/00401706.1962.10490022`](https://doi.org/10.1080/00401706.1962.10490022)) & Chan, Golub & LeVeque, *Am. Stat.* 1983 ([`doi:10.1080/00031305.1983.10483115`](https://doi.org/10.1080/00031305.1983.10483115)); Loader C., *Fast and Accurate Computation of Binomial Probabilities* (Bell Laboratories, 2000).
2. **Strand Orientation Bias, 8-oxoG, FFPE Deamination & UV Signatures (`--orientation-bias`, `NetAsym` MAP EM):** Costello et al., *Nucleic Acids Res.* 2013 ([`doi:10.1093/nar/gks1443`](https://doi.org/10.1093/nar/gks1443)); Chen et al., *Science* 2017 ([`doi:10.1126/science.aai8690`](https://doi.org/10.1126/science.aai8690)); Benjamin et al., *bioRxiv* 2019 ([`doi:10.1101/861054`](https://doi.org/10.1101/861054)); Alexandrov et al., *Nature* 2020 ([`doi:10.1038/s41586-020-1943-3`](https://doi.org/10.1038/s41586-020-1943-3), COSMIC `SBS7` UV / `SBS1`); Xiao et al., *Nat. Biotechnol.* 2021 ([`doi:10.1038/s41587-021-00994-5`](https://doi.org/10.1038/s41587-021-00994-5), SEQC2 FFPE fixation timecourse) & Zhang et al., *Genome Biol.* 2022 ([`doi:10.1186/s13059-022-02709-8`](https://doi.org/10.1186/s13059-022-02709-8)).
3. **Polymer-Stutter Beta-Binomial Noise Model (`--noise-model`) & Long-Read Epigenetics/Phasing/SVs (`--methylation`, `Switches 9, 49`):** Prentice, *JASA* 1986 ([`doi:10.1080/01621459.1986.10478275`](https://doi.org/10.1080/01621459.1986.10478275)); Wenger et al., *Nat. Biotechnol.* 2019 ([`doi:10.1038/s41587-019-0217-9`](https://doi.org/10.1038/s41587-019-0217-9)); Sereika et al., *Nat. Methods* 2022 ([`doi:10.1038/s41592-022-01539-7`](https://doi.org/10.1038/s41592-022-01539-7)); Li, *Bioinformatics* 2018 ([`doi:10.1093/bioinformatics/bty191`](https://doi.org/10.1093/bioinformatics/bty191), `minimap2 --eqx`); Martin et al., *bioRxiv* 2016 ([`doi:10.1101/085050`](https://doi.org/10.1101/085050), `WhatsHap`); Holt et al., *Bioinformatics* 2024 ([`doi:10.1093/bioinformatics/btae042`](https://doi.org/10.1093/bioinformatics/btae042), `HiPhase`); GA4GH [`samtools/hts-specs`](https://github.com/samtools/hts-specs) (`SAMtags.pdf`, `VCFv4.2`/`VCFv4.3`), Danecek et al., *GigaScience* 2021 ([`doi:10.1093/gigascience/giab008`](https://doi.org/10.1093/gigascience/giab008)), & English et al., *Genome Biol.* 2022 ([`doi:10.1186/s13059-022-02840-6`](https://doi.org/10.1186/s13059-022-02840-6), `Truvari`).
4. **Duplex/UMI Consensus Interop (`Switch 42`) & Single-Primer Extension (`-sp`):** Schmitt et al., *PNAS* 2012 ([`doi:10.1073/pnas.1208715109`](https://doi.org/10.1073/pnas.1208715109)); Nachmanson et al., *Genome Res.* 2018 ([`doi:10.1101/gr.235291.118`](https://doi.org/10.1101/gr.235291.118), CRISPR-DS); Smith, Heger & Sudbery, *Genome Res.* 2017 ([`doi:10.1101/gr.209601.116`](https://doi.org/10.1101/gr.209601.116), `UMI-tools`); Behera et al., *Nat. Biotechnol.* 2025 ([`doi:10.1038/s41587-024-02382-1`](https://doi.org/10.1038/s41587-024-02382-1), `DRAGEN`); Gong et al., *Sci. Data* 2022 ([`doi:10.1038/s41597-022-01359-6`](https://doi.org/10.1038/s41597-022-01359-6), QIAseq V3 SPE); Fulcrum Genomics [`fgbio`](https://github.com/fulcrumgenomics/fgbio) / [`fgumi`](https://github.com/fulcrumgenomics/fgumi).
5. **Built-In `--hotspot` Catalog — 6 open-data resources (9 publications) (`hotspot_builtin.rs`):** MSK CancerHotspots v2 — Chang et al., *Nat. Biotechnol.* 2016 ([`doi:10.1038/nbt.3391`](https://doi.org/10.1038/nbt.3391)) & *Cancer Discov.* 2018 ([`doi:10.1158/2159-8290.CD-17-0321`](https://doi.org/10.1158/2159-8290.CD-17-0321)); 3D-Hotspots — Gao et al., *Genome Med.* 2017 ([`doi:10.1186/s13073-016-0393-x`](https://doi.org/10.1186/s13073-016-0393-x)); CIViC — Griffith et al., *Nat. Genet.* 2017 ([`doi:10.1038/ng.3774`](https://doi.org/10.1038/ng.3774)); NCBI ClinVar (`ONC`/`SCI`) — Landrum et al., *Nucleic Acids Res.* 2020 ([`doi:10.1093/nar/gkz972`](https://doi.org/10.1093/nar/gkz972)); DoCM — Ainscough et al., *Nat. Methods* 2016 ([`doi:10.1038/nmeth.4000`](https://doi.org/10.1038/nmeth.4000)); Clonal Hematopoiesis (CHIP) — Jaiswal et al., *N. Engl. J. Med.* 2014 ([`doi:10.1056/NEJMoa1408617`](https://doi.org/10.1056/NEJMoa1408617)), Bick et al., *Nature* 2020 ([`doi:10.1038/s41586-020-2819-2`](https://doi.org/10.1038/s41586-020-2819-2)), & Vlasschaert et al., *Blood* 2023 ([`doi:10.1182/blood.2022018825`](https://doi.org/10.1182/blood.2022018825)).
6. **Undecoded BAM Pre-Filtering, 8-Byte ASCII SWAR & IUPAC Nomenclature (`bam.rs`, `realign.rs`, `Switch 26`):** Li et al., *Bioinformatics* 2009 ([`doi:10.1093/bioinformatics/btp352`](https://doi.org/10.1093/bioinformatics/btp352), SAM/BAM binary specification); Zare Jousheghani, Singh & Patro, *Bioinformatics* 2025 ([`doi:10.1093/bioinformatics/btaf240`](https://doi.org/10.1093/bioinformatics/btaf240), `oarfish` undecoded BAM CIGAR inspection); Cornish-Bowden, *Nucleic Acids Res.* 1985 ([`doi:10.1093/nar/13.9.3021`](https://doi.org/10.1093/nar/13.9.3021), IUPAC-IUB ambiguity nomenclature); Warren H. S. Jr., *Hacker's Delight*, 2nd ed. (Addison-Wesley Professional, 2012, ISBN `978-0-321-84268-8`, SWAR byte-lane arithmetic).

The evaluation manuscript itself is repository-tracked (not yet peer-reviewed): [manuscript Markdown](paper/manuscript.md) ([typeset PDF](paper/manuscript.pdf)), [supplement Markdown](paper/supplement.md) ([typeset PDF](paper/supplement.pdf)), with figures, tables, and the deterministic reproduction pipeline documented in the [paper reproducibility package](paper/README.md).

---

## License

VarDictRust source code and binary distributions are licensed under the permissive [MIT License](LICENSE) (SPDX `MIT`), including the cleanroom `MIT` saddlepoint binomial and hypergeometric statistical routines in `crates/vardictrust-core/src/stats/hypergeom.rs`, with third-party permissive crate notices cataloged in [`LICENSE-3RD-PARTY`](LICENSE-3RD-PARTY) and [`deny.toml`](deny.toml).
