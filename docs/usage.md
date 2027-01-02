# Installation, Usage & Operational Modalities

Install channels, workflow presets, BED coordinate rules and per-modality examples for `vardictrust`.

## Terminology

Several label families overlap. Use the qualified form in prose.

| Label | Meaning | Reference |
| :--- | :--- | :--- |
| **Verification Tier-1 / 2 / 3** | `.var` table parity / full-VCF differential parity against VarDictJava / biological truth concordance via `rtg vcfeval` | [Test matrix](testing/test-matrix-and-ci-audit.md#tier-1) |
| **Toolchain Tier 1 / 2 / 3** | Rust engine / stdlib-only Python harness / conda oracle and benchmark tools | [CONTRIBUTING §2.3](../CONTRIBUTING.md#23-the-three-tier-environment-model-zero-virtualenv-architecture) |
| **Sample Tier P / E / G** | GCP study samples: targeted panel / whole exome / whole genome | [GCP protocol](validation/gcp-study-protocol.md) |
| **Level 1-7** | Seven-level engineering test architecture | [Test matrix](testing/test-matrix-and-ci-audit.md#level-1) |
| **Wave-N** | `CompatProfile` development waves 1-8 in `ROADMAP.md`. The unrelated harness suites are "public-data Wave-4/5/6" | [ROADMAP](../ROADMAP.md) |
| **Stage N** | GCP study stage 1-6; also `pr_check.sh` stage 1-6 and release phases, always qualified in prose | [GCP protocol](validation/gcp-study-protocol.md) |
| **Arm A / Arm B** | Full-genome BED geometries: whole chromosomes / pre-tiled GIAB intervals. The "cpp third arm" is the advisory vardictcpp comparator, not a BED arm | [Omnibus report](validation/omnibus-empirical-validation.md) |
| **Cell / Cohort** | One benchmark execution cell / one biological sample group | [Paper package](../paper/README.md) |
| **M1-M17** | Extended-coverage modality cells in `harness/run_extended_coverage.sh` order (`M4` = CRISPR `-J/-j`, `M17` = `--DP` stderr routing). Prefer the modality name in prose | [Harness guide](../harness/README.md) |
| **UB-n / CPP-n / PB-n** | Upstream bug / vardictcpp divergence / parity-breaking optimization candidate from #34 | [Upstream bugs](upstream-bugs.md), [ROADMAP](../ROADMAP.md) |
| **M-Dn / Switch N** | Ungated parity-restoration ID (`ROADMAP.md` "Landed as Default") / `CompatProfile` switch number | [ROADMAP](../ROADMAP.md) |
| **v106 / v110 / v120 / v183** | Version shorthand in paths: v1.0.6 / v1.1.0 / v1.2.0 / VarDictJava 1.8.3 | - |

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

Requires a Rust stable toolchain (MSRV is tracked in the top-level README):

```bash
# Install from crates.io
cargo install vardictrust
```
For a pinned source build, use the `cargo install --tag` command in the [README quickstart](../README.md#quick-start).

### 3. Containerized Execution (Docker, Podman, Apptainer via Seqera Wave)

Multi-arch Seqera Wave containers bundle `vardictrust` and `htslib` (`bgzip`/`tabix`) from the published Bioconda package. Pinned digests and the exact package version are tracked in [`packaging/nf-core/modules/vardictrust/meta.yml`](../packaging/nf-core/modules/vardictrust/meta.yml) and [`environment.yml`](../packaging/nf-core/modules/vardictrust/environment.yml):

```bash
# Docker / Podman (linux/amd64: 8e6fd2fa9924d063 | linux/arm64: ad558d83a9c24379)
docker run --rm -v $(pwd):/data community.wave.seqera.io/library/htslib_vardictrust:8e6fd2fa9924d063 \
  vardictrust -G /data/ref.fa -b /data/sample.bam -R chr1:1000-2000 > output.vcf

# Apptainer / Singularity ORAS (linux/amd64: b603893bd98569d2 | linux/arm64: dcf7214823b2eb9c)
apptainer exec oras://community.wave.seqera.io/library/htslib_vardictrust:b603893bd98569d2 vardictrust --help
```

### 4. Conda / Bioconda (`conda`, `mamba`, `pixi`)

Pre-compiled packages (`linux-64`, `linux-aarch64`, `osx-arm64`, `osx-64`) on [Bioconda](https://anaconda.org/bioconda/vardictrust) ([`meta.yaml`](../packaging/bioconda/recipes/vardictrust/meta.yaml)) install a standalone binary with no JVM, R, or Perl dependencies:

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

Install the [`vardictrust` module](../packaging/nf-core/modules/vardictrust/main.nf) ([`meta.yml`](../packaging/nf-core/modules/vardictrust/meta.yml), multi-arch Wave containers + `bgzip` output) into any Nextflow DSL2 pipeline:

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

## Usage & Pipeline Recipes

<a id="preset-quickstart"></a>
### Recommended Quickstart for New NGS Projects (`--preset`, v1.1.0+)

New pipeline instead of migrating an existing `VarDictJava` script? Pass **`--preset <wgs|somatic|wes|amplicon|ctdna|hifi|ont|ultima>`**. It enables **standard `0`-based BED coordinates**, all 68 `--compat=off` VCF/somatic/SV/BND/RNA-Seq/dual-sclip/Q23-MNV/paired-`pSTD`/majority-sclip-span/proper-pair-`<DUP>`/weak-unpaired-`<INV>`/AF-bounded-`hi_check`/long-unpaired-`<INV>`/sv-rescan-sink-guard/homopolymer-indel-noise/hybrid-multi-platform/pre-vcf-drop/rc-deam-coupling/consensus-BAM/Complex-ref/pileup-sort/`100 kbp`-tiling/`--eqx` accuracy fixes, and modality-calibrated filters. Any explicit CLI flag still overrides; see the [preset threshold table](migration.md#clinical-workflow-presets):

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

*Note for UMI / duplex ctDNA assays (`fgumi` / `fgbio` / `DRAGEN` / `UMI-tools` interop):* collapse molecular barcodes upstream with Fulcrum Genomics [`fgumi`](https://github.com/fulcrumgenomics/fgumi) (`fgumi extract` $\to$ `fgumi fastq | bwa mem -p -Y | fgumi zipper` $\to$ `fgumi sort --order template-coordinate` $\to$ `fgumi group` $\to$ `fgumi duplex` / `simplex` $\to$ `fgumi fastq | bwa mem -p -Y | fgumi zipper` $\to$ `fgumi filter` $\to$ `vardictrust --preset ctdna --hotspot=builtin-solid`; see [`docs/migration.md`](migration.md#clinical-workflow-presets)), `fgbio`, Illumina `DRAGEN`, or `UMI-tools`. Raw UMI read collapsing stays permanently delegated to dedicated upstream tools ([`ROADMAP.md`](../ROADMAP.md)). Under `--compat=off` / `--preset`, `CompatProfile::consensus_bam_compat` (`Switch 42`) neutralizes `cD >= 1` consensus `'N'`-masked `NM` inflation, preserves distinct `MI`/`UG` molecules under `-t`, and enforces strict per-base `DuplexBalanced` (`ad >= 1 && bd >= 1`, `ac == bc` non-`N` when both `ac` and `bc` are present, and `ae/ad <= 0.05 && be/bd <= 0.05`, with read-level `aD`/`bD` or `XV`/`XW` fallback when per-base `ad`/`bd` tags are absent). Single-strand mate overhangs are never miscounted as duplex-confirmed by `--hotspot` or `--orientation-bias`. For exact `VarDictJava v1.8.3` default parity (`--compat=vardictjava`), omit `--preset` and `--compat=off` in recipes `1–5` below. Recipe `3`'s paired somatic `-sp` example passes `--compat=off` because upstream `VarDictJava v1.8.3` lacks paired somatic amplicon VCF support and `-sp`.

> [!WARNING]
> **The Silent BED Coordinate Trap (`-c 1 -S 2 -E 3 -z` When `--preset` Is Omitted):**
> - **3-, 4-, 5-, and 6-Column BED Files (`chr start end ...`):** VarDict defaults to 13-column UCSC `refGene` columns (`-c 3 -S 7 -E 8 -s 10 -e 11 -g 13`, 1-based inclusive) and auto-detects 8-column amplicon BEDs. Omitting `-c` on a 4-column BED triggers VarDictJava's `CUSTOM_BED_ROW_FORMAT` quirk (`thick_start=3, thick_end=1, gene=2`, 0-based indices): column 4 is parsed as an integer, and every interval where `start < end` is dropped. Whenever `--preset` is omitted, pass **`-c 1 -S 2 -E 3 -g 4 -z`** on standard 4-column 0-based BED files, and **`-c 1 -S 2 -E 3 -z`** on 3-, 5-, and 6-column 0-based BED files. This prevents silent interval drops, coordinate shifts, or parser aborts; see the [VarDictJava Migration Guide](migration.md) for side-by-side pipeline translation.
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

Trims primer bias artifacts (`AMPBIAS`) using overlapping primer coordinates from an 8-column BED file (`chr, start, end, gene, score, strand, insert_start, insert_end`). For QIAseq / ArcherDX single-primer extension (SPE) panels, where `col8 == col3` (5'-primed) or `col7 == col2` (3'-primed) and opposite fragment ends shear randomly, pass `-sp` (`--amplicon-single-primer`). For paired tumor-normal amplicon calling, add `--compat=off`:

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

Enable all 68 `CompatProfile` accuracy, SV/mate-pileup, somatic multi-allelic/amplicon/LOH/zeroed-normal-indel-`StrongSomatic`, spliced RNA-Seq, anchored bilateral soft-clip rescue, `Q23` *cis*-MNV phasing, paired `pSTD` filter opt-out, majority-supported soft-clip `adjust_mnp`/`adj_snv` consensus truncation, proper-pair/adapter-dovetail `<DUP>` rejection, weak unpaired split-only `<INV>` hardening, AF-bounded `hi_check`, long unpaired split-only `<INV>` suppression, legacy `sv.rs` index-sink guard (`sv_rescan_sink_guard`), homopolymer-stratified Del/Ins/GC indel noise modeling (`homopolymer_indel_noise_model`), native multi-platform/hybrid calling (`hybrid_multi_platform`), `PreVcfDrop` soft-filtering (`soft_filter_pre_vcf_drops`), Watson-Crick `C>T <-> G>A` RC deamination coupling (`orientation_bias_rc_deamination_coupling`), `fgumi`/`fgbio`/`DRAGEN`/`UMI-tools` consensus-BAM/CRAM (including `-K` consensus-`'N'` exemption), Complex/MNV non-conflicting reference-depth, `-p` pileup left-alignment/sorting/seam dedup, VCFv4.2/v4.3 SV/BND interop, `100 kbp` dynamic-halo tiling (`tile_span_100k`), exact-moment/Welford-SD, and SAM `=`/`X` (`minimap2 --eqx` / `pbmm2`) fixes (`##VarDictRustCompat=off`), or pin an immutable minor-series profile: `--compat=v1.1` (immutable `v1.1.0` switches `1..=32`, `##VarDictRustCompat=v1.1`), `--compat=v1.2` (immutable `v1.2.1` switches `1..=53`, `##VarDictRustCompat=v1.2`), or `--compat=v1.3` (immutable `v1.3` switches `1..=57`, `##VarDictRustCompat=v1.3`). All profiles work alongside multi-allelic VCF emission:

```bash
vardictrust -G GRCh38.fa -f 0.01 -N SAMPLE -b eqx_aligned.bam -c 1 -S 2 -E 3 -z targets.bed --compat=off --vcf-all-alleles --output calls.vcf.gz --tbi
```

---

## Operational Modalities

| Modality | Engine Mode & Flag Signature | Input Assays | Output Schema | Typical Use Case |
| :--- | :--- | :--- | :--- | :--- |
| **Germline Calling** | `SimpleMode` (`-b sample.bam`) | WGS, WES, Targeted Panels | `VCFv4.2` (`10` cols) or `.var` (`36` / `38` cols with `--fisher`; `37` / `39` with `-J` / `--crispr`) | Constitutional SNV, InDel, and MNV discovery; family trios; population cohorts. |
| **Somatic Paired Calling** | `SomaticMode` (`-b "tumor\|normal"`) | Paired Tumor / Normal WGS & WES | `VCFv4.2` (`11` cols) or `.var` (`55` / `61` cols with `--fisher`) | Cancer somatic mutations down to 1% AF, LOH detection, `STATUS` classification. |
| **Targeted Amplicon Panel** | `AmpliconMode` (`-a 10:0.95` [`-sp`]; paired with `--compat=off`) | AmpliSeq, QIAseq SPE, Ion Torrent, PCR Panels | `VCFv4.2` (`10` / `11` cols) or `.var` (`38`/`40` or `55`/`61` cols) | Two-primer and single-primer (`-sp`) panels; trims primer bias ([`AMPBIAS`](../DIVERGENCES.md#amplicon-primer-trimming)) via 8-col BED. |
| **RNA-Seq Splicing** | `SplicingMode` (`-i` / `--splice`) | Spliced RNA-Seq BAM / CRAM | `4` columns (`Sample`, `Chr`, `Intron`, `Intron count`) | Exon-intron splice junction quantification and split-read intron coverage matrix. |
| **Structural Variants & CRISPR** | SVs: `SimpleMode` / `SomaticMode` (`-L`); CRISPR: `SimpleMode` only (`-J`, `-j`) | Short-Read/Long-Read WGS, WES, CRISPR Assays | `VCFv4.2` (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`) + `SimpleMode`-only `;CRISPR=<INT>` (`.var`: `37` / `39` cols) | Large split-read/discordant-mate SV discovery (disable via `-U`) and `SimpleMode`-only CRISPR cut-site (`-J`/`-j`) scoring. |
| **Pileup-Only Inspection** | `SimpleMode` / `AmpliconMode` (`-p`) | Any Indexed BAM / CRAM | `VCFv4.2` or `.var` across every reference locus | Unfiltered per-base depth, reference quality, and non-variant pileup auditing (including [`--emit-intermediate -p` to `vartovcf` gVCF/mutagenesis piping](migration.md#mutagenesis-gvcf-vartovcf-pipe); pass `--pileup-sort` for monotonic `Start`-ordered rows with split-tile seam holdback under any `--compat` (Simple mode only)). |

> [!NOTE]
> **Assumptions & Coordinate Conventions:**
> - **Coordinate Contracts:** BAM/CRAM alignments use 0-based half-open intervals (`[start, end)`); VCF records use 1-based closed intervals (`[start, end]`). Passing `-z` (or `-z 1`) shifts `start` (and amplicon `insert_start`) by `+1` when `start < end` (leaving `end` and single-base `start == end` intervals unchanged).
> - **Statistical Rounding:** Variant frequencies (`AF`), quality scores (`QUAL`), and p-values use IEEE 754 round-to-nearest-even (**Banker's rounding**). This matches Java `RoundingMode.HALF_EVEN` and R `round()` by default ([`round_half_even`](../DIVERGENCES.md#statistical-rounding--floating-point-half-even), replicating OpenJDK `DecimalFormat` fixed-point underflow ties). Exact binary IEEE 754 ties use `round_half_even_compat` under `--compat=off`.
> - **Compatibility Profiles (`--compat=vardictjava|v1.1|v1.2|v1.3|off`):** Default invocations (`--compat=vardictjava`, aliases `vardictjava-1.8.3` / `1.8.3`, or `--parity`) preserve 100% VarDictJava v1.8.3 byte-for-byte parity. Opt-in profiles pin switches: `--compat=v1.1` pins immutable `v1.1.0` switches `1..=32` (`##VarDictRustCompat=v1.1`), `--compat=v1.2` pins immutable `v1.2.1` switches `1..=53` (`##VarDictRustCompat=v1.2`), and `--compat=v1.3` pins immutable `v1.3` switches `1..=57` (`##VarDictRustCompat=v1.3`). Rolling `--compat=off` activates all 68 [`CompatProfile`](../ROADMAP.md) correctness switches (`##VarDictRustCompat=off`).
> - **Multi-Allelic Collapsing:** Single-sample and paired somatic VCF output select the top-AF candidate per locus by default, matching [`var2vcf_valid.pl` / `var2vcf_paired.pl`](../DIVERGENCES.md#consolidation-of-the-three-language-pipeline). Pass `--vcf-all-alleles` (`--all-alleles`) to emit all alleles at multi-allelic loci (`var2vcf_*.pl -A`).
