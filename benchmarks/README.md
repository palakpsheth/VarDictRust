# VarDictRust Benchmark Suite & Evidence Ledger

This directory houses the performance evidence, execution logs, benchmark drivers, and environment specifications for **VarDictRust v1.3.0** (certified in [`docs/release/v1.3.0-pr.md`](../docs/release/v1.3.0-pr.md)).

Every benchmark claim is backed by a verifiable, machine-readable evidence artifact in [`benchmarks/evidence/`](evidence/) (evaluating default `--compat=vardictjava` parity execution), bound to the certified release engine fingerprint `1bb02714d94ebdaa`. For complete statistical analyses, biological cohort descriptions, and methodology, see the [Omnibus Empirical Validation Report](../docs/validation/omnibus-empirical-validation.md) and the [Master Test Matrix](../docs/testing/test-matrix-and-ci-audit.md).

---

## 1. Pinned Hardware & Host Environment

All release benchmarks ran under the standardized host constraints below.
Every performance number here is measured on the stated host against VarDictJava
as the baseline; paper figures are never quoted as ours.
- **CPU/host:** Isolated GCP `n2-standard-32` (Intel Xeon @ 2.80 GHz, Linux x86_64, 8 worker threads / `$P = 4$` pinned physical cores `0-7` for `scale.json`, Ubuntu LTS).
- **Concurrency:** Normalized to **8 CPU threads** (`-th 8`) as a standard multi-tenant cluster baseline (not an engine scaling ceiling).
- **Storage:** Local NVMe SSD.
- **Toolchain:** Rust 1.96.0 (`x86_64-unknown-linux-musl` and `x86_64-unknown-linux-gnu`), OpenJDK 25.0.2 / OpenJDK 8 for oracle (`vardict-oracle`).

---

## 2. Five-Target Performance Budget

Evaluated via `harness/perf_budget.py`, comparing `vardictrust` against the `VarDictJava v1.8.3` pipeline (Java + R + Perl). Requirement: Rust wall time $\le$ Java wall time AND Rust peak RSS $\le$ Java peak RSS. For the 5th target (`hg008-cram-twin`), CRAM-to-BAM wall time ratio must remain $\le 2.50\times$ with 100% bitwise VCF identity (bounded by a `512 MiB` LRU FASTA reference cache plus `160 MiB` thread-local CRAM container caches).

| Workload / Target | Modality | Java Wall | Cpp Wall¹ | Rust Wall | Speedup (vs Java) | Java Peak RSS | Cpp Peak RSS¹ | Rust Peak RSS | Memory Scaling (vs Java) | Cpp vs Java Parity¹ | Evidence File |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Targeted Amplicon Panel** | AmpliconMode (`-a 10:0.95`) | `0:02.05` | `0:03.75` | **`0:00.05`** | **41.0× faster** | `118.9 MiB` | `88.9 MiB` | **`14.2 MiB`** | **8.4× less** | **[SKIP (`CPP-3`)](../docs/upstream-bugs.md#cpp-3)** | [`amplicon-tier2.json`](evidence/amplicon-tier2.json) |
| **GIAB HG002 (chr20:10M–30M, 30×)** | SimpleMode (`-f 0.01`) | `1:31.72` | `0:18.87` | **`0:24.34`** | **3.8× faster** | `4.02 GiB` | `853.1 MiB` | **`251.8 MiB`** | **16.4× less** | **[MISMATCH (`CPP-9`)](../docs/upstream-bugs.md#cpp-9)** · **[`CPP-1`](../docs/upstream-bugs.md#cpp-1)** | [`hg002-tier2.json`](evidence/hg002-tier2.json) |
| **SEQC2 HCC1395 Somatic Exome** | SomaticMode (`tumor\|normal`, `-th 4`²) | `51:10.05` | `7:11.99` | **`6:47.84`** | **7.5× faster** | `3.70 GiB` | `2.15 GiB` | **`464.5 MiB`** | **8.2× less** | **[MISMATCH (`CPP-9`)](../docs/upstream-bugs.md#cpp-9)** | [`seqc2-exome-tier2.json`](evidence/seqc2-exome-tier2.json) |
| **GIAB HG008 Somatic PDAC** | SomaticMode (`tumor\|normal`, `-th 4`²) | `1:19.70` | `0:21.96` | **`0:24.20`** | **3.3× faster** | `3.34 GiB` | `303.6 MiB` | **`203.9 MiB`** | **16.8× less** | **[MISMATCH (`CPP-9`)](../docs/upstream-bugs.md#cpp-9)** | [`hg008-tier2.json`](evidence/hg008-tier2.json) |
| **GIAB HG008 CRAM-vs-BAM Twin** | SomaticMode CRAM vs BAM (`-th 4`²) | `0:15.81` (Rust BAM) | — | **`0:29.37` (Rust CRAM)** | **1.86× CRAM/BAM** | `207.0 MiB` (BAM) | — | **`1.03 GiB` (CRAM)** | **Bounded `512 MiB` cache** | **MATCH (`18,426` Rust; `18,425` Cpp CRAM==BAM)** | [`hg008-cram-twin.json`](evidence/hg008-cram-twin.json) |

¹ Cpp (pinned **vardictcpp 3 `hc52dbad_0` bioconda**, same `vardict-oracle` env) runs beside each gate arm via `harness/perf_budget.py`. The budget verdict stays Rust-vs-Java only. Per-cell cpp wall/RSS above are transcribed from the linked evidence `extra` (`cpp_wall_s`, `cpp_maxrss_kb`, ratios). Known cpp divergences are normalized in [`docs/upstream-bugs.md`](../docs/upstream-bugs.md#cpp-divergences). A missing `cpp_time` records a loud `SKIP`, never a silent pass.
² hg008/seqc2-exome at `-th 4`: Java `-th 8` is OOM-killed on 31G hosts (bisected 1✓/4✓/8✗); exact cmds in evidence.

### Reproduction Command:
```bash
python3 harness/perf_budget.py hg008-tier2 seqc2-exome-tier2 hg002-tier2 amplicon-tier2 hg008-cram-twin
```

---

## 3. Master Evidence Ledger (16 Release Artifacts)

| Workload / Target | Evidence Artifact | Verification Tier | Scope / Modality | Output Metric | Result |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **GIAB HG002 Germline** | [`hg002-tier2.json`](evidence/hg002-tier2.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Differential | chr20 (10–30 Mbp, 30×) | 227,562 variants | **MATCH** (0 diffs) |
| **GIAB HG002 Truth** | [`hg002-truth.json`](evidence/hg002-truth.json) | [Tier-3](../docs/testing/test-matrix-and-ci-audit.md#tier-3) Concordance | NIST v4.2.1 High-Confidence, chr20, `QUAL >= 128` | **$F_1 = 0.9699$ at optimal QUAL** | **EQUAL** |
| **SEQC2 Somatic Exome** | [`seqc2-exome-tier2.json`](evidence/seqc2-exome-tier2.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Differential | HCC1395 / HCC1395BL Somatic | 623,444 variants | **MATCH** (0 diffs) |
| **SEQC2 Somatic Truth** | [`seqc2-truth.json`](evidence/seqc2-truth.json) | [Tier-3](../docs/testing/test-matrix-and-ci-audit.md#tier-3) Concordance | SEQC2 v1.2.1 Somatic Truth, exome | $F_1 = 0.1555$ | **EQUAL** (0 site diffs) |
| **SEQC2 Somatic Slices** | [`seqc2-slices-tier2.json`](evidence/seqc2-slices-tier2.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Differential | Multi-Chr Slices (chr1–21) | 4,151 variants | **MATCH** (0 diffs) |
| **GIAB HG008 Somatic PDAC** | [`hg008-tier2.json`](evidence/hg008-tier2.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Differential | Tumor/Normal WGS 60×/40× | 18,426 variants | **MATCH** (0 diffs) |
| **GIAB HG008 CRAM Twin** | [`hg008-cram-twin.json`](evidence/hg008-cram-twin.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Differential | CRAM vs BAM Reference Decode | Bitwise identity | **MATCH** (0 diffs) |
| **GIAB HG008 Truth** | [`hg008-truth.json`](evidence/hg008-truth.json) | [Tier-3](../docs/testing/test-matrix-and-ci-audit.md#tier-3) Concordance | NIST Draft v0.3 Somatic Truth, PDAC slices | $F_1 = 0.3856$ | **EQUAL** |
| **Targeted Amplicon Panel** | [`amplicon-tier2.json`](evidence/amplicon-tier2.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Differential | Primer-trimmed panel (`-a`) | 2 variants | **MATCH** (0 diffs) |
| **GIAB HG005 Truth** | [`hg005-truth.json`](evidence/hg005-truth.json) | [Tier-3](../docs/testing/test-matrix-and-ci-audit.md#tier-3) Concordance | NIST v4.2.1 Han Chinese WGS, 10 kbp slice, `QUAL >= 226` | **$F_1 = 0.9667$ at optimal QUAL** | **EQUAL** |
| **GIAB NA24385 b37 Truth** | [`na24385-b37-truth.json`](evidence/na24385-b37-truth.json) | [Tier-3](../docs/testing/test-matrix-and-ci-audit.md#tier-3) Concordance | NIST v4.2.1 Ashkenazi Son b37, 20.7 kbp slice, 5 truth variants, `QUAL >= 160` | **$F_1 = 1.0000$ at optimal QUAL** | **EQUAL** |
| **Extended Modalities** | [`extended-coverage-tier2.json`](evidence/extended-coverage-tier2.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Differential | 17 Modes (RNA `-i`, SVs, flags) | 4,977 variants + 16 .var rows | **MATCH** (0 diffs) |
| **Multi-Modal Slices** | [`multimodal-slices-tier2.json`](evidence/multimodal-slices-tier2.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Differential | 18 Slices across 6 Cohorts | 1,129 variants | **MATCH** (0 diffs) |
| **Chromosome 1 Scaling** | [`scale.json`](evidence/scale.json) | [Tier-2](../docs/testing/test-matrix-and-ci-audit.md#tier-2) Scaling | Full chr1 Span (249 Mbp) | $S_8 = 4.00\times$, RSS 1.33× | **PASS** |
| **Performance Budget** | [`perf-budget.json`](evidence/perf-budget.json) | Regression Gate | 5 Target Workload Regression | Wall/RAM gates | **PASS** |
| **Musl CI Packaging** | [`musl-ci.json`](evidence/musl-ci.json) | Release Gate | Static PIE Linux Packaging | Bitwise identity | **PASS** |

- **92-Chromosome Per-Contig Parity Suite (`v1.0.7`):** Full per-chromosome breakdowns across `HG008_WGS_Somatic` (`21` chrs), `SEQC2_Paired_Somatic` (`24` chrs), `SEQC2_Single_Sample_Scale` (`24` chrs), `HG002_chr20_Full_VCF` (`1` chr), and `HG002_Full_WGS_GIAB_v4.2.1` (`22` autosomes `chr1..chr22`, `8,111,171` variants, `5/5` `rtg vcfeval` files byte-identical to `VarDictJava v1.8.3`) are recorded in [`chr-parity-v107.json`](chr-parity-v107.json) and [`docs/validation/chr-parity-v107.md`](../docs/validation/chr-parity-v107.md) (**`92 / 92 MATCH`**).

---

## 4. Whole Chromosome 1 Scaling & Flat Memory Footprint

Evaluated via `harness/scale_bench.sh` on HCC1395 across all 248,956,422 bp of chromosome 1. Values below are the 3-run median certified evidence recorded in `scale.json` (`perf_fingerprint: c0a4d26f49b3bbf5`).

### Multi-Thread Parallel Speedup (chr1 full span, 3-run medians):
| Threads (`-th`) | Wall Clock Time | Speedup Ratio |
| :--- | :--- | :--- |
| 1 core | 7m 43s (463.23 s) | 1.00× (baseline) |
| 2 cores | 4m 03s (242.78 s) | 1.91× |
| 4 cores | 2m 01s (120.66 s) | 3.84× |
| 8 threads | 1m 56s (115.87 s) | **4.00× parallel** |

### Bounded Resident Memory vs Genomic Span (at `-th 8`, 3-run medians):
| Genomic Span | Peak RSS |
| :--- | :--- |
| 1 Mbp | 575.8 MiB (589,580 KB) |
| 10 Mbp | 1.49 GiB (1,565,208 KB) |
| 100 Mbp | 1.57 GiB (1,647,612 KB) |
| 249 Mbp (Full chr1) | **1.98 GiB (2,081,224 KB)** |

**Observed RSS Ratio (249 Mbp vs 10 Mbp): 1.33× (`1.330×`)** (Passing pre-registered threshold $\le 1.5\times$). Memory remains bounded across deep genomic spans via tiled execution with boundary halo deduplication (`SplitVarDeduper` `200 kbp` cross-tile `.var` ownership window and `SpillableVcfAccumulator` `8 MiB` disk-backed whole-stream VCF spill bound).

Pinned **vardictcpp 3 `hc52dbad_0`** runs beside each loop above (`harness/scale_bench.sh` via `harness/run_cpp.sh`, advisory only): per-thread cpp wall (`cpp_wall_s`, exome BED workload) and per-span cpp RSS (`cpp_maxrss_kb`, `-R` full-span workload at `-th 8`) land separately in `scale.json` `extra` — at `-th 8` BED wall 182.80 s, full-span (249 Mbp) unchunked `-R` RSS 24.34 GiB (25,521,616 KB per [CPP-5](../docs/upstream-bugs.md#cpp-5)).

### Reproduction Command:
```bash
DATA_DIR="${DATA_DIR:-scratch/g4}"
bash harness/scale_bench.sh \
  "${DATA_DIR}/ref/d1vd1/GRCh38.d1.vd1.fa" \
  "${DATA_DIR}/seqc2/HCC1395.bam" \
  "${DATA_DIR}/seqc2/exome.engine.bed" \
  HCC1395 \
  "${DATA_DIR}/scale"
```

---

## 5. Multi-Thread Determinism

Guarantees bitwise-identical VCF records across varying worker thread allocations (1, 2, 4, 8 threads).

```bash
cargo test -p vardictrust-core --test engine_behavior concurrency::
```

---

## 6. Micro-Benchmarks (Criterion)

In-memory pileup, realignment, map, rounding, Fisher, BAM pre-filter, and SWAR micro-benchmarks (`10` Criterion benches in `crates/vardictrust-core/benches/engine.rs`; fixtures constructed in-code with zero external genomic data).

```bash
cargo bench            # Full run, report under target/criterion/
cargo bench --no-run   # Compile-only gate
```

| Benchmark | Target Function | Fixture Profile | Baseline Latency¹ |
| :--- | :--- | :--- | :--- |
| `parse_cigar/100_reads_mixed_cigars` | `vardictrust_core::cigar::parse::pileup` | 100 sorted 150 bp reads over 20 kb synthetic 64-bp de Bruijn ref; mixed M/S/D/I | $\approx 21.6\,\mu\text{s}$ / read |
| `find_bp/60bp_consensus_indel40` | `vardictrust_core::realign::find_bp` | 60 bp synthetic consensus (~10% mismatches), indel size 40 | $\approx 5.48\,\mu\text{s}$ |
| `find_35_match` | `vardictrust_core::realign::find_35_match` | 128 bp 5' and 128 bp 3' soft-clip consensus sequences with 24 bp reverse-complement overlap (1 mismatch) | Run `cargo bench` |
| `javamap/get_or_put` | `vardictrust_core::javamap::JavaHashMap::get_or_put_with` | 2,000 pileup position lookups/updates over 200 distinct keys (~10:1 hit-to-miss ratio) | Run `cargo bench` |
| `javamap_stride_collisions/2000_same_bucket` | `vardictrust_core::javamap::JavaHashMap` (`insert` / `get` / `remove`) | 2,000 $2^{16}$-stride colliding `i32` keys exercising `TreeNode` Red-Black bin ops (`SEC-17b`) | Run `cargo bench` |
| `round_half_even` | `vardictrust_core::types::round_half_even` | 12 representative AF, quality, and Fisher `logdc` tie/boundary floats | Run `cargo bench` |
| `modify_cigar` | `vardictrust_core::cigar::modify::CigarModifier::modify_cigar` | 5 synthetic 150 bp reads with matched, soft-clipped, and multi-indel CIGARs | Run `cargo bench` |
| `fisher` | `vardictrust_core::stats::fisher::FisherExact` (`new` & `new_java`) | 6 representative $2 \times 2$ contingency tables across R-mode and `--fisher` Java mode | Run `cargo bench` |
| `bam_prefilter/128_raw_records` | `vardictrust_core::bam::BamPreFilter::matches` | 128 undecoded `noodles::bam::Record` headers (primary, duplicate, secondary, low-MAPQ) | Run `cargo bench` |
| `swar_overhang/find_mm5_mm3_64bp` | `vardictrust_core::realign::{find_mm5, find_mm3}` | 8-byte ASCII SWAR scanning over 64-bp 5' and 3' soft-clip overhangs (1 mismatch each) | Run `cargo bench` |

¹ Criterion latencies are host-dependent; only the two original baseline cells carry pinned figures. Run `cargo bench` locally to compare all 10 benches under `target/criterion/` on the same hardware.

---

## 7. Dataset Provenance & End-to-End Cold-Start Bootstrap

All external genomic benchmark assets are tracked with cryptographic SHA-256 (and legacy MD5) checksums in [`harness/assets.tsv`](../harness/assets.tsv) and recorded upon download in [`benchmarks/MANIFEST`](MANIFEST). A bare repository clone can reproduce every reference genome, BAM/CRAM slice, truth VCF/BED, and all 16 release evidence artifacts end-to-end with the commands below:

```bash
# 1. Provision pinned oracle + C++ conda environments (vardict-oracle, vardict-cpp, g4-tools)
bash harness/setup_oracle.sh
conda env create -f harness/env/g4-tools.yml

# 2. Fetch, SHA-256-verify, unpack, index, and stage all references & biological cohorts into scratch/g4/
#    (or run individual targets: refs | amplicon | hg002 | hg008 | seqc2 | multimodal)
bash harness/stage_g4.sh all

# 3. Run full live certification (populates scratch/golden-store/ on first run and stamps benchmarks/evidence/*.json)
bash harness/recertify.sh
```

Individual cohort staging scripts invoked by [`harness/stage_g4.sh`](../harness/stage_g4.sh):
- **Public assets + SHA-256 check:** `bash harness/fetch_data.sh refs hg002 hg008 seqc2`
- **Targeted amplicon panel (`scratch/g4/amplicon/`):** `bash harness/get_amplicon_fixture.sh`
- **GIAB HG002 chr20 slice (`scratch/g4/hg002/`):** `bash harness/get_hg002_slice.sh`
- **GIAB HG008 paired PDAC slices + CRAM twins (`scratch/g4/hg008/`):** `bash harness/get_hg008_slice.sh`
- **SEQC2 WES alignment + BED derivation (`scratch/g4/seqc2/`):** `bash harness/stage_g4.sh seqc2` (calls [`harness/seqc2_align.sh`](../harness/seqc2_align.sh) and [`harness/select_slice_regions.py`](../harness/select_slice_regions.py))
- **18 Multi-modal slices (`scratch/g4/multimodal/`):** `bash harness/get_multimodal_slices.sh`

### 7.1 Deterministic v1.1.0 --compat=off & Clinical Preset Study Bundle

In addition to the 16 default-parity release evidence artifacts in [`benchmarks/evidence/`](evidence/) and the 60-cell cloud performance study in [`benchmarks/gcp-study-v106/`](gcp-study-v106/), [`benchmarks/v110-compat-study/`](v110-compat-study/) archives the host-independent deterministic callset, validator, and truth-set evaluation for **VarDictRust v1.1.0** opt-in `--compat=off` (`32` `CompatProfile` switches) and `--preset` (`wgs`, `wes`, `amplicon`, `ctdna`) modes (pinned `v1.1.0` study fingerprint `b18477ae0a7b07c1`, performance fingerprint `5c41be8047133842`; zero host-dependent wall-clock or RSS measurements mixed across hosts):

- **[`v110_compat_metrics.json`](v110-compat-study/v110_compat_metrics.json) & [`v110_compat_arms.tsv`](v110-compat-study/v110_compat_arms.tsv):** Machine-readable summary across all 6 evaluation domains (`19` callsets targeted `CompatProfile` VCFv4.2/v4.3 schema/canonicalization/accounting audit & `bcftools norm --check-ref e` reference concordance, diploid `SEQC2` `rtg vcfeval` subclonal somatic recovery without `--squash-ploidy`, `5`-pair multi-allelic somatic continuation + *MUC19* paralog depth reconciliation, patient *BRCA2* `--adaptor` chimera suppression, `4` clinical workflow presets + wet-lab `QIAseq V3` `-sp` + `0.5%` VAF `ctDNA` spike-in, and multi-BGZF-block `--csi` spanning `<DEL>`/`<DUP>`/`<INV>` retrieval + `-p` homopolymer pileup tiling) plus the `35`-entry `CompatProfile` and CLI capability catalog feeding [`Figure 9`](../paper/figures/fig9.svg), [`Table 9`](../paper/tables/table9.md), and [`Supplementary Table S7`](../paper/tables/supp_table7.md).
- **[`SHA256SUMS.tsv`](v110-compat-study/SHA256SUMS.tsv):** Cryptographic SHA-256 manifest verified offline by [`paper/collect_v110_compat_metrics.py`](../paper/collect_v110_compat_metrics.py).

```bash
# Offline checksum, schema, and 32-switch config.rs alignment verification:
python3 paper/collect_v110_compat_metrics.py --verify

# Full local deterministic re-execution across all 6 evaluation domains:
python3 paper/collect_v110_compat_metrics.py --run
```
