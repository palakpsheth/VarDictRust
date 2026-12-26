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

**VarDictRust** is a fast, memory-safe Rust variant caller for NGS. By default it reproduces [VarDictJava](https://github.com/AstraZeneca-NGS/VarDictJava) v1.8.3 output (`--compat=vardictjava` / `--parity`, float tolerance $\varepsilon = 10^{-6}$), while running **3.3×–15.3× faster on WGS/WES** (up to **41.0× faster** on amplicons) in **7.6×–16.8× less memory**. One static binary replaces the Java, R and Perl pipeline.

## Why VarDictRust

- **Drop-in parity:** identical variant set, `FILTER`, `INFO`/`FORMAT`, genotypes, `TYPE` and somatic `STATUS` to VarDictJava v1.8.3.
- **High-Throughput Speed:** **3.3×–15.3× faster** on WGS/WES, **41.0× faster** on amplicon panels, and **4.00× parallel scaling** from 1 to 8 threads (`7:43.23` $\to$ `1:55.87` on `chr1`, where VarDictJava OOM-crashes on 31 GiB hosts).
- **Bounded $O(1)$ Memory:** Bounded RSS scaling ($1.33\times$ from 10 Mbp to 249 Mbp on Chr1, `1.49` $\to$ `1.98 GiB`), using **7.6×–16.8× less RAM** than VarDictJava on WGS/WES and **12.3× less RAM** than unchunked `vardictcpp` (`24.34 GiB`) on whole-chromosome 1.
- **One binary:** native BAM/CRAM, multithreaded BGZF and `.tbi`/`.csi` indexing; no JVM, R or Perl at runtime.
- **Memory-safe engine:** `#![forbid(unsafe_code)]`; malformed input returns an actionable error instead of crashing.

## Quick start

```bash
# Install
conda install -c bioconda -c conda-forge vardictrust
# Prebuilt packages: linux-64, linux-aarch64, osx-arm64, osx-64

# Or build from source (Rust 1.91.0 or newer: rustc >= 1.91.0)
cargo install --git https://github.com/palakpsheth/VarDictRust.git --tag v1.3.0

# Germline
vardictrust -G GRCh38.fa -f 0.01 -N SAMPLE -b sample.bam -c 1 -S 2 -E 3 -z targets.bed > germline.vcf

# Somatic, tumor vs normal
vardictrust -G GRCh38.fa -f 0.01 -N "TUMOR|NORMAL" -b "tumor.bam|normal.bam" -c 1 -S 2 -E 3 -z targets.bed > somatic.vcf

# Amplicon panel, single-primer extension
vardictrust -G GRCh38.fa -f 0.01 -N SAMPLE -b panel.bam -a 10:0.95 -sp -z panel_8col.bed > panel.vcf

# Duplex / UMI consensus ctDNA
vardictrust --preset ctdna --hotspot=builtin-solid -G GRCh38.fa -b consensus.bam -N CFDNA \
  --vcf-all-alleles -th 8 --output cfdna.vcf.gz --tbi panel_0based.bed
```

Default is VarDictJava parity. Add `--compat=off` or a `--preset` for opt-in correctness fixes. RNA-seq, long-read and streaming recipes are in [docs/usage.md](docs/usage.md); MutSeqR gVCF piping is in [docs/migration.md](docs/migration.md).

> [!WARNING]
> On a standard 4-column BED without `--preset`, pass `-c 1 -S 2 -E 3 -g 4 -z`. Omitting `-c` triggers VarDictJava's `CUSTOM_BED_ROW_FORMAT` quirk and silently drops intervals. See [docs/usage.md](docs/usage.md).

## Documentation

| Doc | Covers |
| :--- | :--- |
| [Installation & usage](https://github.com/palakpsheth/VarDictRust/blob/main/docs/usage.md) | Install channels, presets, BED coordinates, modalities |
| [Migration guide](https://github.com/palakpsheth/VarDictRust/blob/main/docs/migration.md) | VarDictJava + R + Perl translation, `var2vcf` flag map |
| [CLI reference](https://github.com/palakpsheth/VarDictRust/blob/main/docs/cli-reference.md) | Every flag, grouped by function |
| [Testing matrix](https://github.com/palakpsheth/VarDictRust/blob/main/docs/testing/test-matrix-and-ci-audit.md) | Seven-level test architecture |
| [Validation report](https://github.com/palakpsheth/VarDictRust/blob/main/docs/validation/omnibus-empirical-validation.md) | Cohort provenance and parity evidence |
| [Benchmark ledger](https://github.com/palakpsheth/VarDictRust/blob/main/benchmarks/README.md) | Hardware, scoreboard, scaling |
| [Roadmap](https://github.com/palakpsheth/VarDictRust/blob/main/ROADMAP.md) / [Divergences](https://github.com/palakpsheth/VarDictRust/blob/main/DIVERGENCES.md) | `--compat` profiles and upstream quirks |
| [Paper package](https://github.com/palakpsheth/VarDictRust/blob/main/paper/README.md) | Manuscript, figures, tables, reproduction |

## Performance & validation

Accuracy against biological truth sets (`rtg vcfeval`, [Tier-3](docs/testing/test-matrix-and-ci-audit.md#tier-3)). VarDictRust and VarDictJava v1.8.3 call identical sites, so both share these F1 values:

| Truth set | Condition | F1 vs truth |
| :--- | :--- | ---: |
| GIAB HG002 chr20 (operating point) | QUAL >= 128 | 0.9699 |
| GIAB HG002 chr20 (raw) | raw | 0.6622 |
| GIAB HG005 10 kbp | QUAL >= 226 | 0.9667 |
| GIAB NA24385 b37 | QUAL >= 160 | 1.0000 |
| SEQC2 HCC1395 exome | somatic | 0.1555 |
| GIAB HG008 PDAC | somatic | 0.3856 |

> Operating-point rows use each truth set's optimal `QUAL` cutoff. HG005 (10 kbp slice) and NA24385 b37 (20.7 kbp slice, 5 truth variants) are slice-level checks; SEQC2 and HG008 rows are filtered somatic calls. Full scope per evidence file in [benchmarks/README.md](https://github.com/palakpsheth/VarDictRust/blob/main/benchmarks/README.md).

Benchmark scoreboards, scaling curves and the full test ledger: [benchmarks/README.md](https://github.com/palakpsheth/VarDictRust/blob/main/benchmarks/README.md), [Omnibus validation report](https://github.com/palakpsheth/VarDictRust/blob/main/docs/validation/omnibus-empirical-validation.md), [test matrix](https://github.com/palakpsheth/VarDictRust/blob/main/docs/testing/test-matrix-and-ci-audit.md).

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
Full citation metadata is available in [`CITATION.cff`](CITATION.cff). Opt-in `--sv` structural-variant, graph-assembly, wavefront-alignment, and partial-order consensus methods build on FiLT3r ([Boudry et al., *BMC Bioinformatics* 2022](https://doi.org/10.1186/s12859-022-04983-6)), Lancet ([Narzisi et al., *Commun. Biol.* 2018](https://doi.org/10.1038/s42003-018-0023-9)), WFA/BiWFA ([Marco-Sola et al., *Bioinformatics* 2021](https://doi.org/10.1093/bioinformatics/btaa777), [2023](https://doi.org/10.1093/bioinformatics/btad074)), and SPOA ([Vaser et al., *Genome Res.* 2017](https://doi.org/10.1101/gr.214270.116)).

AI tooling disclosure, acknowledgments and methodological citations: [docs/attribution.md](https://github.com/palakpsheth/VarDictRust/blob/main/docs/attribution.md).

## License

VarDictRust is licensed under the [MIT License](LICENSE) (SPDX `MIT`). Third-party notices are in [`LICENSE-3RD-PARTY`](LICENSE-3RD-PARTY).

---

<!-- Redirect anchors: old README section links still resolve. -->
<a id="1-core-inputs--outputs"></a><a id="1-germline-single-sample-calling"></a><a id="1-pre-compiled-binaries-cargo-dist--slsa-level-3-provenance"></a><a id="1-three-way-parity-matrix-vardictjava-vs-vardictrust-vs-vardictcpp"></a><a id="10-second-installation-verification"></a>
<a id="2-ground-truth-concordance-tier-3-via-rtg-vcfeval-vardictcpp-advisory"></a><a id="2-ground-truth-concordance-tier-3docstestingtest-matrix-and-ci-auditmdtier-3-via-rtg-vcfeval"></a><a id="2-install-via-cargo"></a><a id="2-somatic-paired-calling-tumor-vs-normal"></a><a id="2-vcf-post-filtering-var2vcf"></a>
<a id="3-containerized-execution-docker-podman-apptainer-via-seqera-wave"></a><a id="3-coordinate--bed-column-mapping"></a><a id="3-targeted-amplicon-panels-8-column-bed-single-primer--sp--paired-somatic"></a><a id="4-conda--bioconda-conda-mamba-pixi"></a><a id="4-rna-seq-splicing-analysis"></a>
<a id="4-variant-calling--quality-thresholds"></a><a id="5-high-throughput-streaming-unix-pipeline"></a><a id="5-modality-flags-somatic--amplicon"></a><a id="5-nextflow-nf-coremodules"></a><a id="6-correctness-mode---compatoffv11v12v13-x-alignments--multi-allelic-vcf-v110"></a>
<a id="6-structural-variants--complex-indels"></a><a id="7-performance--concurrency"></a><a id="acknowledgments"></a><a id="ai-disclosure"></a><a id="ai-tooling--verification-transparency"></a>
<a id="ai-tooling-verification-transparency"></a><a id="architectural-parity--upstream-policy"></a><a id="architectural-parity-upstream-policy"></a><a id="attribution-citation"></a><a id="cli-parameter-reference"></a>
<a id="empirical-parity--validation-status"></a><a id="empirical-parity-validation-status"></a><a id="evaluation-manuscript--reproducibility"></a><a id="evaluation-manuscript-reproducibility"></a><a id="installation"></a>
<a id="methodological-specification--dataset-citations---compatoff--clinical-opt-in-modules"></a><a id="operational-modalities"></a><a id="performance--scaling-scoreboard"></a><a id="performance-scaling-scoreboard"></a><a id="preset-quickstart"></a>
<a id="recommended-quickstart-for-new-ngs-projects---preset-v110"></a><a id="table-of-contents"></a><a id="usage--pipeline-recipes"></a><a id="usage-recipes"></a><a id="validation-status"></a>
