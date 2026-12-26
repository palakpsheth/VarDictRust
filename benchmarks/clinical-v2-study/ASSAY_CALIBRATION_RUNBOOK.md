# VarDictRust End-User Assay Calibration Runbook

> **WARNING — NOT CLSI EP17-A2 LoB/LoD95**
>
> This runbook and the accompanying pure-stdlib CLI tool ([scripts/calibrate_assay.py](scripts/calibrate_assay.py)) are scoped strictly to **2 to 5 user control and blank BAM/CRAM files** for `VarDictRust` preset selection, operational quality checks, and exact binomial Clopper-Pearson 95% confidence intervals (**Research Use Only**). They are **NOT** a clinical diagnostic validation and **NOT CLSI EP17-A2 LoB/LoD95**.

---

## 1. Purpose and Scope Boundary

Laboratory sequencing workflows differ substantially in read depth (`30x` to `5,000x+`), DNA input (`1` to `250 ng`), formalin fixation (`FFPE`), amplicon primer layout (`BED8` vs 4-column `BED`), and UMI duplex/simplex collapsing. This runbook gives end users a fast, zero-dependency protocol to:

1. Compare built-in `VarDictRust` presets (`compat_off_default`, `wgs`, `wes`, `ctdna`, and `amplicon` when 8-column `BED8` targets are verified) on your own assay alignments.
2. Measure blank-control false-positive burden (`FP/Mb`) and exact two-sided Clopper-Pearson 95% binomial confidence intervals on control detection and zero-FP blank replicates.
3. Emit a reproducible recommended `vardictrust` CLI invocation without installing any third-party Python packages.

**Out of scope:**

- Formal clinical analytical validation (`CLSI EP17-A2` Limit of Blank / Limit of Detection 95%, multi-lot reagent precision, or CAP/CLIA/FDA IVD submission).
- Tumor-only somatic versus germline classification (`VarDictRust` alone cannot separate somatic mutations from inherited germline variants in a single tumor sample without a matched normal or matched-assay Panel of Normals).
- Raw read alignment (`bwa`, `minimap2`, `HISAT2`) or UMI consensus collapsing (`fgumi`, `fgbio`, `DRAGEN`, `UMI-tools`), which stay upstream of `VarDictRust`.

---

## 2. Prerequisites

| Requirement | Notes |
| :--- | :--- |
| Python `3.8+` | `100%` Python standard library only (`0` PyPI packages, `0` virtual environment needed for [scripts/calibrate_assay.py](scripts/calibrate_assay.py)) |
| `VarDictRust` binary | `v1.3.0+` release binary (e.g., `vardictrust --version`) supporting `--compat=off` and `--preset` |
| Indexed reference FASTA | Reference `.fa` plus `.fa.fai` matching alignment `@SQ` contigs |
| Target BED file | 3/4-column `BED` for capture/WGS/ctDNA, or verified 8-column `BED8` for two-primer/SPE amplicon (`--preset amplicon`) |
| `2` to `5` indexed BAM/CRAM files | Positive control(s) (`--controls`) plus unpooled blank/negative control(s) (`--blanks`) with `.bai`/`.crai` indexes |

---

## 3. Step-by-Step Calibration Protocol

### Step 1: Assemble Unpooled Control and Blank Cohorts (`2` to `5` BAMs)

Keep negative-control strata **strictly unpooled** — never mix technical blanks (`Sample B` replicates), biological locus wild-type controls, and `CHIP`-bearing `PBMC` samples into one pooled denominator.

- `--controls`: `1` to `3` indexed positive-control BAM/CRAM files (e.g., reference cell-line blend, known-positive clinical control, or contrived low-VAF titration).
- `--blanks`: `1` to `3` indexed negative-control / wild-type blank BAM/CRAM files from the same library prep and sequencing chemistry.
- Optional `--truth-vcf`: if you have a truth VCF for your positive controls, pass `--truth-vcf <truth.vcf.gz>` to compute exact truth-matched sensitivity `k/n` and Clopper-Pearson 95% CIs. Without `--truth-vcf`, the script computes cross-preset control-locus detection consistency and blank `FP/Mb`.

### Step 2: Verify Target BED Geometry (`BED3/4` vs Amplicon `BED8`)

[scripts/calibrate_assay.py](scripts/calibrate_assay.py) automatically inspects your `--bed` file:

- On 3- or 4-column `BED` files, `--preset amplicon` (`-a` / `-sp`) is **never** invoked (preventing primer-boundary artifacts on capture or WGS BEDs).
- On verified 8-column `BED8` files (valid integer amplicon insert coordinates in columns `7` and `8`), `amplicon` is automatically added to the candidate preset matrix.

### Step 3: Run `scripts/calibrate_assay.py`

Standard end-user invocation (zero virtual environment required):

```bash
python3 benchmarks/clinical-v2-study/scripts/calibrate_assay.py \
  --controls /path/to/control_1.bam /path/to/control_2.bam \
  --blanks /path/to/blank_1.bam /path/to/blank_2.bam \
  --bed /path/to/targets.bed \
  --ref /path/to/reference.fa \
  --vardictrust-bin /path/to/vardictrust \
  --out-dir /path/to/calibration_out
```

Optional flags:

- `--presets compat_off_default,wgs,wes,ctdna`: restrict or customize candidate presets (`compat_off_default`, `wgs`, `wes`, `ctdna`, `amplicon`, `hifi`, `ont`).
- `--truth-vcf <truth.vcf.gz>`: score exact positive-control truth recall `k/n`.
- `--threads <N>`: threads passed to `vardictrust -th` (default: `2`).
- `--alpha 0.05`: two-sided significance level for exact Clopper-Pearson confidence intervals (default `0.05` yields `95%` CIs).

### Step 4: Real-Data Smoke Test (Bundled `Colo829` Alignments)

Verify the tool end-to-end on real public `Colo829` BAM slices shipped in the repository:

```bash
python3 benchmarks/clinical-v2-study/scripts/calibrate_assay.py \
  --controls VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam \
  --blanks VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-19_S4-sort.bam \
  --bed harness/slices/s3.bed \
  --ref VarDictJava/testdata/fastas/hg19.fa \
  --vardictrust-bin /mnt/media_backups/VarDictRust/target/release/vardictrust \
  --out-dir /tmp/vardictrust_cal_smoke
```

---

## 4. Interpreting Outputs and Exact Clopper-Pearson Statistics

Running [scripts/calibrate_assay.py](scripts/calibrate_assay.py) writes three artifacts under `<out-dir>`:

| Output File | Contents |
| :--- | :--- |
| `<out-dir>/calibration_report.md` | Human-readable summary prefixed with the mandatory `NOT CLSI EP17-A2 LoB/LoD95` banner, preset table, and recommended CLI |
| `<out-dir>/calibration_report.json` | Machine-readable diagnostics (`banner`, `recommended_preset`, `recommended_cli`, `bed_summary`, per-preset `control_detection_ci95` and `blank_fp_per_mb`) |
| `<out-dir>/calibration_summary.tsv` | Tab-delimited summary table across all evaluated presets |

### Pure-Stdlib Clopper-Pearson Statistical Method

For `k` detections in `n` independent trials at two-sided significance level `alpha = 0.05`:

- **Boundary closed forms (`k = 0` and `k = n`):**
  - `k = 0`: lower bound `0.0`, upper bound `-expm1(log(alpha / 2) / n)`.
  - `k = n`: lower bound `exp(log(alpha / 2) / n)`, upper bound `1.0`.
- **Interior cases (`0 < k < n`):** log-space `lgamma` / `log1p` regularized incomplete beta via Modified Lentz continued fractions, inverted by safeguarded Newton-Raphson with bisection fallback. Verified against `scipy.stats.beta.ppf` within `atol = 1e-9` across `n` in `{8, 20, 100000}`.

### Preset Ranking Policy

Candidate presets are ranked deterministically in priority order:

1. Minimum blank `PASS` false positives (`blank_total_pass_calls`, preferring `0`).
2. Highest positive-control detection rate (`control_detection_rate`).
3. Highest positive-control `PASS` call count and canonical preset order.

---

## 5. Escalating Beyond This Runbook to Formal CLSI EP17-A2 Validation

When advancing a laboratory-developed test (LDT) beyond Research Use Only preset selection toward formal clinical validation (`CLSI EP17-A2`), labs must independently execute outside this script:

- **Limit of Blank (`LoB`):** At least `20` independent blank measurements across multiple reagent lots and days, stratified separately for technical blanks, biological wild-type controls, and `CHIP`-bearing `PBMC`s (`Plasma \| PBMC` paired filtering).
- **Limit of Detection (`LoD95`):** Parametric probit `LoD95` requires `>= 20` independent truth loci per variant class across multiple VAF dilution levels; smaller panels (such as `8`-locus `HD780`) must report exact binomial Clopper-Pearson intervals instead of parametric probit extrapolation.
- **Out-of-donor generalization:** Lock thresholds on held-out specimens (`Leave-One-Specimen-Out`) rather than tuning `QUAL` or `AF` cutoffs in-sample.

For full study methodology and Go/No-Go gate thresholds, see [STUDY_SUMMARY.md](STUDY_SUMMARY.md) and [README.md](README.md).
