# Migrating from VarDictJava + R + Perl to VarDictRust

`vardictrust` folds the three-stage [`VarDictJava` v1.8.3](https://github.com/AstraZeneca-NGS/VarDictJava/tree/0886261) + [`VarDict` R/Perl](https://github.com/AstraZeneca-NGS/VarDict/tree/009e017) pipeline (`VarDictJava` $\to$ `teststrandbias.R` / `testsomatic.R` $\to$ `var2vcf_valid.pl` / `var2vcf_paired.pl`) into a **single statically-compiled binary**. No JVM, R, or Perl runtime is needed.

By default (`--compat=vardictjava`, aliases `vardictjava-1.8.3` / `1.8.3`, or `--parity`), `vardictrust` produces VCF 4.2 (`VCFv4.2`) and intermediate `.var` output **byte-for-byte identical** on valid inputs (within floating-point tolerance $\varepsilon \le 10^{-6}$ after R 5-decimal banker's rounding) to `VarDictJava` v1.8.3 (`0886261`) + `VarDict` (`009e017`). It also offers opt-in `--compat=v1.1|v1.2|v1.3|off` (aliases `1.1` / `1.2` / `1.3`, `68` `CompatProfile` correctness switches), clinical and long-read workflow presets via `--preset <wgs|somatic|wes|amplicon|ctdna|hifi|ont|ultima>`, `--hotspot` `Policy B` somatic hotspot rescue, `--noise-model` polymer-stutter filtering, `--methylation` cis-CpG epigenetic annotation, sample-adaptive `NetAsym` MAP EM and `F1R2`/`F2R1` orientation-bias filtering via `--orientation-bias`, `--amplicon-single-primer` (`-sp`) for single-primer extension panels, `--vcf-all-alleles` (`var2vcf_*.pl -A` multi-allelic emission), and drop-in `vardictcpp v2..v4` CLI aliases (`--vcfall`, `--noend`, `--vcfpass`, `--vcf`). See [`DIVERGENCES.md`](../DIVERGENCES.md), [`ROADMAP.md`](../ROADMAP.md), and [`docs/validation/omnibus-empirical-validation.md`](validation/omnibus-empirical-validation.md) for empirical parity and diff-confinement receipts.

---

> [!TIP]
> **Not migrating an existing `VarDictJava` script?** Start directly with **`--preset <wgs|somatic|wes|amplicon|ctdna|hifi|ont|ultima>`** (`v1.1.0+` / `v1.2.0+` / `v1.3.0+` / `v1.4.0+`). It sets `0`-based BED coordinates, turns on all 68 `--compat=off` VCF/somatic/SV/BND/RNA-Seq/consensus-BAM/Complex-ref/pileup-sort/anchored-dual-sclip/Q23-MNV/paired-`pSTD`/majority-sclip-span/proper-pair-`<DUP>`/weak-unpaired-`<INV>`/AF-bounded-`hi_check`/long-unpaired-`<INV>`/sv-rescan-sink-guard/homopolymer-indel-noise/hybrid-multi-platform/pre-vcf-drop/rc-deam-coupling/`100 kbp`-tiling/`--eqx` fixes, and applies modality-tuned filters; see [Clinical Workflow Presets (`--preset`)](#clinical-workflow-presets) below and the [README `--preset` Quickstart](../README.md#preset-quickstart).

## 1. Side-by-Side Pipeline Translation

### Single-Sample / Germline Calling

**Legacy 3-process pipe (`VarDictJava` + R + Perl on a standard 0-based UCSC BED):**

```bash
VarDict \
  -G ref.fa \
  -f 0.01 \
  -N SAMPLE \
  -b sample.bam \
  -c 1 -S 2 -E 3 -g 4 -z 1 \
  targets.bed \
  | teststrandbias.R \
  | var2vcf_valid.pl -N SAMPLE -E -f 0.01 \
  > sample.vcf
```

**Single-binary `vardictrust` equivalent (stdout VCF or direct BGZF + Tabix):**

```bash
# Uncompressed VCF to stdout (drop-in replacement; note `-E 3` already omits INFO/END
# automatically to match `var2vcf_valid.pl -E`, while `--no-end` omits it when `-E` is absent):
vardictrust \
  -G ref.fa \
  -f 0.01 \
  -N SAMPLE \
  -b sample.bam \
  -c 1 -S 2 -E 3 -g 4 -z \
  --no-end \
  targets.bed \
  > sample.vcf

# Or write multithreaded BGZF + Tabix (.tbi) directly with zero samtools/bgzip/tabix pipes:
vardictrust \
  -G ref.fa \
  -f 0.01 \
  -N SAMPLE \
  -b sample.bam \
  -c 1 -S 2 -E 3 -g 4 -z \
  --no-end \
  --output sample.vcf.gz \
  --tbi \
  targets.bed
```

### Paired Tumor/Normal Somatic Calling

**Legacy 3-process pipe (`VarDictJava` + `testsomatic.R` + `var2vcf_paired.pl` on a standard 0-based UCSC BED):**

```bash
VarDict \
  -G ref.fa \
  -f 0.01 \
  -N "TUMOR|NORMAL" \
  -b "tumor.bam|normal.bam" \
  -c 1 -S 2 -E 3 -g 4 -z 1 \
  targets.bed \
  | testsomatic.R \
  | var2vcf_paired.pl -N "TUMOR|NORMAL" -M -f 0.01 \
  > somatic.vcf
```

**Single-binary `vardictrust` equivalent:**

```bash
vardictrust \
  -G ref.fa \
  -f 0.01 \
  -N "TUMOR|NORMAL" \
  -b "tumor.bam|normal.bam" \
  -c 1 -S 2 -E 3 -g 4 -z \
  --paired-strict \
  --output somatic.vcf.gz \
  --tbi \
  targets.bed
```

### Targeted 8-Column Amplicon Calling (`-a`, `-sp`, & Paired `--compat=off`)

```bash
# 8-column amplicon BED (chr, gene_start, gene_end, gene, score, strand, insert_start, insert_end)
# Pass -z when supplying explicit -a on a standard 0-based BED (omitting -a auto-detects both -a 10:0.95 and -z)
vardictrust \
  -G ref.fa \
  -f 0.01 \
  -N SAMPLE \
  -b amplicon.bam \
  -a 10:0.95 -z \
  amplicon_8col.bed \
  > amplicon.vcf

# Single-primer extension panels (QIAseq V3 / ArcherDX, where col8 == col3 or col7 == col2)
# and paired tumor/normal somatic amplicon calling (--compat=off):
vardictrust \
  -G ref.fa \
  -f 0.01 \
  -N "TUMOR|NORMAL" \
  -b "tumor.bam|normal.bam" \
  -a 10:0.95 -sp -z \
  --compat=off \
  --output somatic_amp.vcf.gz \
  --tbi \
  qiaseq_8col.bed
```

### Intermediate `.var` Tabular Output (`--emit-intermediate`)

If your downstream scripts consume raw `.var` tables instead of VCF:

- **`vardictrust ... --emit-intermediate`**: emits the unannotated Java `.var` schema (`36` columns in Simple mode [`37` with non-zero `-J` / `--crispr`], `38` in Amplicon mode, `55` in Somatic mode), identical to running `VarDictJava` alone without R.
- **`vardictrust ... --emit-intermediate --fisher`**: runs the in-engine `VarDictJava --fisher` port (`FisherExact.java` / Apache Commons Math, matching R within $\varepsilon \le 10^{-6}$ modulo the dyadic-midpoint 1-ulp rounding documented in [`DIVERGENCES.md`](../DIVERGENCES.md)) and emits the 38/40/61-column `.var` schema (`38` in Simple mode [`39` with non-zero `-J` / `--crispr`], `40` in Amplicon mode, `61` in Somatic mode, reproducing `VarDictJava --fisher`). By contrast, default VCF output mode (without `--emit-intermediate`) always runs R-exact `dhyper` / `uniroot` (`teststrandbias.R` / `testsomatic.R`) inline with no `--fisher` flag needed.

<a id="mutagenesis-gvcf-vartovcf-pipe"></a>
### Per-Base Mutagenesis / gVCF Piping (`--emit-intermediate -p` to `vartovcf`)

For per-base mutagenesis and gVCF workflows (such as `vartovcf 9.2.0 --context-3mer --fill-gvcf` feeding `MutSeqR 1.3.0`; extended gVCF conversion stays in `vartovcf`, while sort-only pileup ordering ships as `--pileup-sort` ([`palakpsheth/VarDictRust#211`](https://github.com/palakpsheth/VarDictRust/issues/211)) and the `vartovcf` interop is covered by the optional [`harness/tests/test_vartovcf_interop.sh`](../harness/tests/test_vartovcf_interop.sh) ([`palakpsheth/VarDictRust#213`](https://github.com/palakpsheth/VarDictRust/issues/213)), which skips cleanly when `vartovcf` is absent), stream raw pileup rows directly via `--emit-intermediate -p` (which bypasses native VCF spill accumulation and holds bounded $O(\text{tile})$ memory):

```bash
# v1.2.1+ (--compat=v1.2 / --compat=v1.3 / --compat=off): Switch 53 emits monotonically sorted, seam-deduped
# per-base pileup rows directly (no external sort needed; Switch 51 also keeps consensus 'N'
# exemption active if -K is passed for DP_N):
vardictrust \
  --compat=v1.2 --emit-intermediate -p -z 1 \
  -G ref.fa \
  -N SAMPLE \
  -b sample.bam \
  -c 1 -S 2 -E 3 -g 4 \
  targets_0based.bed \
  | vartovcf --sample SAMPLE --reference ref.fa --context-3mer --fill-gvcf --fill-gvcf-bed targets_0based.bed \
  > sample.gvcf.vcf

# Any --compat (including default --compat=vardictjava and --compat=v1.1): --pileup-sort orders rows
# by Start with split-tile seam holdback only (no 5' left-alignment or 3' shifts), so no external
# sort is needed before vartovcf --fill-gvcf:
vardictrust \
  --emit-intermediate -p --pileup-sort -z 1 \
  -G ref.fa \
  -N SAMPLE \
  -b sample.bam \
  -c 1 -S 2 -E 3 -g 4 \
  targets_0based.bed \
  | vartovcf --sample SAMPLE --reference ref.fa --context-3mer --fill-gvcf --fill-gvcf-bed targets_0based.bed \
  > sample.gvcf.vcf

# Without --pileup-sort (e.g. legacy v1.2.0 binaries): pipe through stable coordinate
# sort before vartovcf --fill-gvcf (for multi-contig karyotypic panels, sort per contig to
# preserve .fai/BED contig order):
vardictrust \
  --emit-intermediate -p -z 1 \
  -G ref.fa \
  -N SAMPLE \
  -b sample.bam \
  -c 1 -S 2 -E 3 -g 4 \
  targets_0based.bed \
  | LC_ALL=C sort -s -t $'\t' -k3,3 -k4,4n \
  | vartovcf --sample SAMPLE --reference ref.fa --context-3mer --fill-gvcf --fill-gvcf-bed targets_0based.bed \
  > sample.gvcf.vcf
```

Key pipe invariants, throughput baselines, and safety rules:

- **Coordinate conventions (`Pos0` `-z 1` vs `Pos1` `-R`):** Standard UCSC BED intervals are **0-based half-open (`Pos0`)** and require `-c 1 -S 2 -E 3 -g 4 -z 1` (shifting BED `start` by `+1` when `start < end`). Inline `-R chr:start-end` targets are **1-based closed (`Pos1`)**; omit `-z` / `-z 1` with `-R` unless intentionally converting a 0-based start.
- **Pipe-first producer throughput provenance:** Because `--emit-intermediate -p` streams directly through the tile deduplicator without buffering VCF candidates, the `vardictrust` producer stays lightweight on the `170`-amplicon QIAseq SPE panel (`SampleA_QGN1.bam`, 4-column BED): `#190` debug-binary baseline (`vardictrust --emit-intermediate -p`, default threads) ran in `0.79 s` wall / `91,548 kB` peak RSS (`58,481` rows), and the release-binary baseline (`vardictrust --emit-intermediate -p -z 1 -th 4`) ran in `0.26 s` wall / `55.5 MiB` peak RSS (`65,979` `.var` rows on the outer 4-column BED; `62,108` rows on the insert-bounds `cols 7..8` 4-column BED below). Both figures measure `vardictrust` producer-only cost rather than end-to-end `vartovcf` wall/RSS.
- **Coordinate sorting & split-tile seam dedup (`v1.2.1+` native via `Switch 53` vs legacy `sort -s -t $'\t' -k3,3 -k4,4n`):** In **`v1.2.1+`** under `--compat=v1.2` / `--compat=v1.3` / `--compat=off`, **`Switch 53` (`CompatProfile::pileup_left_align_sort_and_seam`)** enables `Switch 35` (`CompatProfile::canonical_vcf_complex_left_align`) 5' left-alignment, post-normalization collision deduplication, **native monotonic `Start` coordinate sorting** (preserving BED/.fai contig order and ordering pos-0 companions by `origin_pos`), and split-tile `(null, pos0, v2)` seam holdback/dedup directly under `-p`. So `--compat=v1.2 -p [-K] | vartovcf --fill-gvcf` (or `--compat=v1.3` / `--compat=off`) streams cleanly **without** external `sort -s -t $'\t' -k3,3 -k4,4n` while guaranteeing `Tiled == Untiled`. Under `--compat=vardictjava`, `--compat=v1.1`, or legacy **`v1.2.0`** (where `Switch 53` is inactive), `--emit-intermediate -p` can emit non-monotonic `Start` coordinates (deletions stored at deleted base `P` anchor at `P - 1` even under `--compat=v1.1`, alongside `JavaHashMap` order under `--compat=vardictjava`), so those profiles still require piping `.var` rows through `LC_ALL=C sort -s -t $'\t' -k3,3 -k4,4n` (`-s` keeps same-`Start` ties deterministic; sort per contig on multi-contig karyotypic panels so `-k3,3` does not put `chr10` before `chr2`). Note also that default `--compat=vardictjava -p` replicates the upstream shifted-deletion pileup hole at first deleted bases (e.g., `NA24631` `1:20099` behind `1:20098 CAG>C`), whereas `--compat=v1.1` / `--compat=v1.2` / `--compat=v1.3` / `--compat=off` (`Switch 28` `CompatProfile::pileup_preserve_shifted_ref`) hydrates that reference row. **`--pileup-sort`** is the order-only alternative under any `--compat` (including `--compat=vardictjava` and `--compat=v1.1`): it emits monotonic `Start`-ordered rows with split-tile seam holdback (multiset-equal to unsorted output), without `Switch 53`'s 5' left-alignment or 3-prime shifts; BED intervals must be contig-grouped, Start-ascending, and non-overlapping.
- **Never combine `-3` with `-p` + `vartovcf --fill-gvcf`:** Passing `-3` shifts indel `Start`/`End` coordinates 3' (for example `33` `shift3 > 0` indels on `N13532` `11:1279500-1281000`, displacing the unshifted reference row `11:1280136 C>C`), desynchronizing indel spans from unshifted per-base `ref_coverage` rows and corrupting downstream `SPANNED`/`NO_READS` accounting.
- **`-K` (`DP_N`) behavior across raw `.var`/native VCF, `vartovcf`, and consensus BAMs (`v1.2.1+` native via `Switch 51` vs `v1.2.0` two-pass workaround):** Because `.var` has no dedicated `DP_N` column, `-K` folds query-`'N'` bases directly into col-8 `DP`, diluting `AF = VD / (DP_ACGT + DP_N)` in **raw `.var`** tables and **native `vardictrust` VCF** output (e.g., `SEQC2` `chr7:151176124 G>T`: `DP` `189` $\to$ `190`, native `AF` `0.0106` $\to$ `0.0105`). By contrast, when piping into `vartovcf 9.2.0 --fill-gvcf`, passing `-K` is supported: `vartovcf`'s `SITE_DP` excludes `-K` `'N'` bases, reconstructs `FORMAT/DP_N` (which stays `.` when `-K` is omitted), and restores `AF = AD[1] / (DP - DP_N)` (verified on `SEQC2` `chr7:151176124 G>T`: `DP=190`, `DP_N=1`, `AD=187,2`, `AF=0.010582`). When consuming raw `.var`/native VCF directly, or at loci where `vartovcf` cannot reconstruct `DP_N` unambiguously from single-pass `DP` excess (for example reads excluded by VarDict read-level filters or complex multi-allelic/spanning-deletion overlaps), avoid `-K` on the primary native VCF run and compute `DP_N` from a separate two-pass `DP(-p -K) - DP(-p)` delta. On **`fgumi`/`fgbio`/`DRAGEN` duplex consensus BAMs** under **`v1.2.1+`** `--compat=v1.2` / `--compat=v1.3` / `--compat=off`, **`Switch 51` (`CompatProfile::consensus_n_exempt_with_include_n`)** keeps `Switch 42` (`CompatProfile::consensus_bam_compat`) consensus-`'N'` `NM` subtraction and `CigarModifier` terminal-`'N'` clipping exemption active natively when `-K` is passed (guaranteeing `DP(-p -K) >= DP(-p)` and preserved consensus `VD` under default `-k 1`, so single-pass `--compat=v1.2 --emit-intermediate -p -K -z 1 | vartovcf --fill-gvcf` [or `--compat=v1.3` / `--compat=off`] works natively without `-k 0` workarounds). *`v1.2.0`-only workaround:* on **`v1.2.0` binaries** (prior to `Switch 51`), passing `-K` on `--compat=v1.2` / `--compat=off` disabled `exempt_consensus_n` (`!config.include_n`), counting masked `'N'` bases against `-m` and triggering `CigarModifier` terminal-`'N'` soft-clipping; **never** work around `v1.2.0` with `--compat=v1.1 -m 150` (which disables `Switch 42` `MI:Z` deduplication, `cD`/`ad`/`bd` duplex handling, and `Switches 33..=50`, while still soft-clipping terminal `'N'` overhangs and admitting `NM > 8` ACGT chimeras). On `v1.2.0`, either upgrade to `v1.2.1+` or run the primary `SITE_DP` + variant stream under `--compat=v1.2 --emit-intermediate -p -z 1` (without `-K`) and compute only the optional `v1.2.0` `DP_N` delta from a paired `-k 0` pass:
  `DP_N = max(0, DP(--compat=v1.2 --emit-intermediate -p -z 1 -k 0 -m 1000 -K) - DP(--compat=v1.2 --emit-intermediate -p -z 1 -k 0 -m 1000))`
  (preserving identical `Switch 42` `MI:Z` deduplication while bypassing `CigarModifier` terminal-`'N'` clipping).
- **Amplicon panels with `vartovcf --fill-gvcf` (4-column insert BED cols `7..8` + `samtools ampliconclip`):** Auto-detected 8-column amplicon BEDs (`-a`) emit outer primer spans on variant rows and `1-bp` `chr:pos-pos` `Seg` values on reference rows (and mix `max(DP)` ref rows with `max(AF)` variant rows across overlapping amplicons), so `vartovcf --fill-gvcf-bed` rejects 8-column amplicon `.var` tables. For amplicon gVCF piping, clip PCR primers upstream with `samtools ampliconclip` and pass a **4-column BED built from insert bounds (columns `7..8` of the 8-column amplicon BED: `chr`, `insert_start_0based`, `insert_end_1based`, `name`)** with `-c 1 -S 2 -E 3 -g 4 -z 1` (never outer primer columns `2..3`, which disable primer masking and expose synthetic primer mismatches; note that 4-column `SimpleMode` bypasses `-a`/`-sp` `AMPBIAS` filtering).
- **Downstream HTSJDK / BCF2 VCF compatibility:** See [`DIVERGENCES.md#htsjdk-ad-and-bcf2-meth-interop`](../DIVERGENCES.md#htsjdk-ad-and-bcf2-meth-interop) for `FORMAT/AD` integer preservation (HTSJDK `decodeInts`, including `Switch 43` (`CompatProfile::insertion_hicov_and_local_amp_dp`) and `Switch 52` (`CompatProfile::complex_non_conflicting_ref_depth`)) and the `--methylation` BCF2 `FORMAT/METH` caveat.

---

## 2. `var2vcf_valid.pl` & `var2vcf_paired.pl` Flag Rosetta Stone

Because `vardictrust` fuses [`VarDictJava`](https://github.com/AstraZeneca-NGS/VarDictJava/blob/0886261/src/main/java/com/astrazeneca/vardict/CmdParser.java) and the Perl [`var2vcf_valid.pl`](https://github.com/AstraZeneca-NGS/VarDict/blob/009e017/var2vcf_valid.pl) / [`var2vcf_paired.pl`](https://github.com/AstraZeneca-NGS/VarDict/blob/009e017/var2vcf_paired.pl) post-filters into one CLI, Perl single-letter flags that collided with Java flags (`-A`, `-S`, `-E`, `-M`, `-P`, `-T`, `-d`, `-v`, `-q`, `-Q`, `-p`, `-o`, `-m`, `-F`, `-I`, `-c`) map to explicit `--vcf-*` / long flags in Group 2 (`VCF Post-Filtering (var2vcf)`):

| Legacy Perl Flag (`var2vcf_valid.pl` / `var2vcf_paired.pl`) | `vardictrust` Flag | Single-Sample Default (`valid`) | Paired Somatic Default (`paired`) | Notes & Exact Parity Semantics |
| :--- | :--- | :--- | :--- | :--- |
| `-N <NAME>` (`TUMOR\|NORMAL` in paired) | `-N <NAME>` / `--name <NAME>` | BAM stem (`"null"` for `.cram`) | `<bam1>\|<bam2>` stems (`"null"` for `.cram`) | Shared directly between pileup engine and VCF `#CHROM` sample columns. Built-in regexes match `.bam` filenames (`VarDictLauncher.java:75-102`), so `.cram` inputs without `-N` or custom `-n` regex fall back to `"null"`. |
| `-E` (`var2vcf_valid.pl` only) | `--no-end` / `--noend` (or `-E <COL>`) | Emit `END=` (omits non-SV `END=` under `--compat=off`) | Omit `END=` (emits `END=` on symbolic SVs under `--compat=off`) | Omits `END=<INT>` in VCF `INFO`. Passing BED end column `-E <COL>` (for example `-c 1 -S 2 -E 3 -z`) or enabling `--compat=off` (`CompatProfile::omit_nonsv_vcf_end`, [`clintval/vartovcf#105`](https://github.com/clintval/vartovcf/pull/105)) omits single-sample non-SV `INFO/END` automatically, whereas symbolic SVs under `--compat=off` emit canonical `END;SVTYPE;SVLEN` unless `--no-end` (`--noend`) is passed explicitly. |
| `-S` | `--pass-only` (alias: `--vcfpass`) | Emit all (`FILTER` tagged) | Emit all (`FILTER` tagged) | Emits only `PASS` variants; non-`PASS` sites short-circuit before expensive VCF Fisher formatting when safe. |
| `-M` (`var2vcf_paired.pl` only) | `--paired-strict` | N/A | Off (germline rescue on) | Disables germline/LOH rescue and restricts paired output to strict somatic candidates (`var2vcf_paired.pl -M`). |
| `-P <FLOAT>` (`var2vcf_paired.pl`) | `--vcf-pval <FLOAT>` | N/A | `0.05` | Maximum somatic Fisher p-value (`SSF`) threshold and `FILTER=P<FLOAT>` tag in paired VCF output; **applied only when `--paired-strict` (`-M`) is enabled** (which also emits `INFO` `Flag` tags `P0.01Likely` and `InDelLikely`). |
| `-P 0` (`var2vcf_valid.pl`) | `--no-pstd-filter` | Filter `PSTD=0` on | N/A | Disables the read filter (`PSTD == 0`) in VCF output. Paired somatic mode honors it under `--compat=v1.3\|off` (`Switch 57`); `--compat=vardictjava\|v1.1\|v1.2` keep upstream `var2vcf_paired.pl` behavior (`-P` there is the Fisher p-value). |
| `-T <INT>` (`var2vcf_valid.pl`) | `--min-splitreads <INT>` | `1` | N/A | Minimum `SPLITREAD` support required for structural variants in single-sample VCF output (under `--compat=off`, discordant-pair SVs with `SPANPAIR > 0` bypass the default `1` floor unless `--min-splitreads` is passed explicitly; `UB-5`). |
| `-f <FLOAT>` | `--vcf-af <FLOAT>` (or `-f <FLOAT>`) | Inherits `-f` (`0.02` if `-f 0`) | Inherits `-f` | Overrides VCF `FILTER`/`GT` minimum AF independently of pileup `-f` and preserves raw string spelling in `##FILTER=<ID=f...>` / `FILTER` (`-f 0.0` $\to$ `f0.0`, `-f 0.050` $\to$ `f0.050`, `-f 1e-5` $\to$ `f1e-5`, `-f .01` $\to$ `f.01`, matching [`AstraZeneca-NGS/VarDict@009e017`](https://github.com/AstraZeneca-NGS/VarDict/commit/009e017)). Passing `--vcf-af 0` explicitly sets `0` (`defined()` semantics) in both modes; when `--vcf-af` is omitted, single-sample `var2vcf_valid.pl` preserves Perl's falsy fallback (`-f 0` $\to$ `0.02`; pass `-f 0.0` or `--vcf-af 0` for zero single-sample VCF AF cutoff), whereas paired somatic `var2vcf_paired.pl` uses `defined($opt_f)` so `-f 0` stays `0`. |
| `-d <INT>` | `--vcf-min-depth <INT>` | `3` | `5` | Minimum total read depth (`DP`) before `d<INT>` soft-filter. |
| `-v <INT>` | `--vcf-min-vd <INT>` | `2` | `3` | Minimum variant read depth (`VD`) before `v<INT>` soft-filter. |
| `-q <FLOAT>` | `--vcf-qmean <FLOAT>` | `22.5` | `22.5` | Minimum mean base quality (`QUAL`) before `q<FLOAT>` soft-filter. |
| `-Q <FLOAT>` | `--vcf-mapq <FLOAT>` | `10` | `0` | Minimum mean mapping quality (`MQ`) before `Q<FLOAT>` soft-filter. |
| `-p <FLOAT>` | `--vcf-pmean <FLOAT>` | `8` | `8` | Minimum mean read position (`PMEAN`) before `p<FLOAT>` soft-filter. |
| `-o <FLOAT>` | `--vcf-sn <FLOAT>` | `1.5` | `1.5` | Minimum signal-to-noise ratio (`SN`) before `SN<FLOAT>` soft-filter. |
| `-m <FLOAT>` | `--vcf-max-nm <FLOAT>` | `5.25` | `5.25` | Maximum mean mismatches (`NM`) before `NM<FLOAT>` soft-filter. |
| `-F <FLOAT>` | `--vcf-gt-freq <FLOAT>` | `0.2` | `0.2` | Homozygous `1/1` genotype margin (`1 - AF < FLOAT`). |
| `-I <FLOAT>` | `--vcf-msi <FLOAT>` | `12` | `12` | Maximum non-monomer microsatellite repeat count (`MSI`) before `MSI<FLOAT>` filter. |
| `-c <INT>` | `--vcf-cluster-dist <INT>` | `0` (disabled) | `0` (disabled) | Adjacent **SNV-only** cluster window in bp (`Cluster<INT>bp` filter evaluated on `PASS` SNVs across single-sample, amplicon, and paired somatic streams; indels, MNVs, and SVs are excluded). |
| `-A` (`var2vcf_valid.pl` / `var2vcf_paired.pl` all-alleles) | `--vcf-all-alleles` (aliases: `--all-alleles`, hidden `--vcfall`) | `Single-winner` (`1` row per `POS`) | `Single-winner` (`1` row per `POS`) | Default `Single-winner` (`1` row per `POS`, `UB-7`); passing `--vcf-all-alleles` (`--all-alleles` / `--vcfall`) emits all distinct `(chr, start, end, ref, alt)` alleles at each position sorted by 4dp `AF` descending (`var2vcf_valid.pl:137` / `var2vcf_paired.pl:129`). **Important:** `-A <INT>` on `vardictrust` remains `VarDictJava`'s insert-size standard-deviation multiplier for discordant SV cutoff (`insert_size + multiplier * insert_std`, `[default: 4]`, internal field `sv_min_af`), **not** `var2vcf_*.pl -A`. |

More `var2vcf_*.pl` nuances when translating legacy shell wrappers:

- **Omit `var2vcf_*.pl -b <contigs.bed>` and `var2vcf_*.pl -G <ref.fa>`:** `vardictrust` populates `##contig=<ID=...,length=...>` and `##reference=` headers automatically from the engine's `-G <ref.fa>` and companion `.fai` index (`-b` on `vardictrust` is `--bam`).
- **Drop unused/colliding Perl flags (`-D`, `-a`, `-C`):**
  - `var2vcf_paired.pl -D <FLOAT>` (commented out in Perl's filter logic; only wrote the static `##FILTER=<ID=DIFF0.2,...>` header) **must be omitted**: `-D` on `vardictrust` enables `--debug`.
  - `var2vcf_valid.pl -a` (unused `Getopt` flag in Perl; amplicon `AMPBIAS` annotations are emitted automatically from 8-column BED / `-a` amplicon runs) collides with `-a` / `--amplicon` (`int:float`) on `vardictrust`.
  - `var2vcf_*.pl -C` (commented-out contig check in Perl) **must be omitted**: `-C` on `vardictrust` is `VarDictJava`'s unsupported chromosome-as-numbers flag and fails loudly per Section 5.
- **Explicit `0` thresholds are honored (`defined()` vs Perl truthiness):** `var2vcf_valid.pl` / `var2vcf_paired.pl` tested `-d`, `-v`, `-q`, `-p`, `-o`, `-m`, and `-I` with Perl truthiness (`$opt_q ? $opt_q : 22.5`), silently reverting `-q 0` / `-d 0` / `-v 0` back to non-zero defaults (`22.5`, `3`/`5`, `2`/`3`). `vardictrust` uses `Option` (`defined()`) semantics, so `--vcf-min-depth 0`, `--vcf-min-vd 0`, `--vcf-qmean 0`, `--vcf-pmean 0`, `--vcf-sn 0`, `--vcf-max-nm 0`, `--vcf-msi 0`, and `--vcf-af 0` all honor explicit `0`.

---

## 3. Four Common Migration Gotchas

### 1. `-h` Prints the `.var` Column Header — Use `-H`, `-?`, or `--help` for Help

Following [`CmdParser.java`](https://github.com/AstraZeneca-NGS/VarDictJava/blob/0886261/src/main/java/com/astrazeneca/vardict/CmdParser.java#L67), `-h` / `--header` sets `printHeader = true` and emits the `.var` (or `-i` 4-column splice) column header row **unconditionally**, even ahead of VCF `##fileformat` headers in default VCF mode (and fails fast with `VardictError::Parse` when combined with `--tbi` / `--csi`). To print the 7-group CLI help screen, run:

```bash
vardictrust -H
# or:
vardictrust --help
```

### 2. BED Column Indices & 0-Based Coordinate Indexing (`-c 1 -S 2 -E 3 -z`)

Following [`RegionBuilder.java`](https://github.com/AstraZeneca-NGS/VarDictJava/blob/0886261/src/main/java/com/astrazeneca/vardict/RegionBuilder.java#L48-L68), `VarDictJava`'s default non-amplicon table layout is 13-column UCSC `refGene` (`-c 3 -S 7 -E 8 -s 10 -e 11 -g 13`, **1-based inclusive**; 8-column amplicon BEDs are auto-detected separately):

- **4-column UCSC BED (`chr`, `start_0based`, `end_1based`, `gene`) invoked *without* `-c` (and without `--preset`):** both `VarDictJava` and `vardictrust` apply the legacy `CUSTOM_BED_ROW_FORMAT` quirk (`thick_start=3, thick_end=1, gene=2`, 0-based indices; `regions.rs:55-64, 754-813`), which attempts to parse column 4 as an integer and drops every interval where `start < end`. Always pass explicit **`-c 1 -S 2 -E 3 -g 4 -z`** on standard 4-column 0-based BEDs when `--preset` is omitted.
- **3-, 5-, and 6-column 0-based UCSC BEDs (and 4-column 0-based BEDs whenever `--preset` is omitted):** you **must** pass **`-c 1 -S 2 -E 3 -z`** (or `-z 1`, plus `-g 4` when column 4 is the region/gene name)! Passing `-c 1` without `-z` leaves `zero_based = false` (**1-based inclusive**), silently shifting every region start coordinate by 1 bp; omitting `-c 1 -S 2 -E 3` on `< 11`-column non-4-column BEDs fails fast with `VardictError::Parse` expecting at least 11 `refGene` columns. Note that `vardictrust` accepts both bare `-z` and `-z 1` even immediately before the positional `BED` path, whereas legacy `VarDictJava` requires explicit `-z 1` there (Commons CLI `hasOptionalArgs(1)` otherwise consumes the `BED` path as `-z`'s numeric value). `-z` / `-z 1` increments `start` (and amplicon `insert_start`) by `+1` only when `start < end`; omit `-z` when your region file uses 1-based inclusive coordinates.
- **`--preset wgs|somatic|wes|amplicon|ctdna|hifi|ont|ultima` (`v1.1.0+` / `v1.2.0+` / `v1.4.0+`):** automatically enables 0-based BED coordinates (`zero_based = true`, with `-c 1 -S 2 -E 3 -g 4` on `wgs`/`somatic`/`wes`/`ctdna`/`hifi`/`ont`/`ultima` while keeping UCSC 8-column capture BEDs in `SimpleMode` and 4-column `3'_UTR` gene names intact, and 8-column `-a 10:0.95` `AmpliconMode` on `--preset amplicon`) while preserving **1-based inclusive** coordinates on `-R chr:start-end` unless `-z` is passed explicitly (pass `-z 0` to override a preset back to 1-based BED coordinates).

### 3. Single-Dash Legacy Java Flags vs GNU `--` Flags

- **Accepted with one or two dashes (`VarDictJava` Commons-CLI compatibility; `cli.rs:140-172`):** `-th` / `-th<N>` / `--threads`, `-UN` / `--UN`, `-sp` / `--amplicon-single-primer`, `-fisher` / `--fisher`, `-chimeric` / `--chimeric`, `-deldupvar` / `--deldupvar`, `-nosv` / `--nosv`, `-splice` / `--splice`, `-header` / `--header`, `-dedup` / `--dedup`, `-debug` / `--debug`, `-verbose` / `--verbose`, `-amplicon` / `--amplicon`, `-DP` / `--DP`, `-default-printer` / `--default-printer`, `-defaultPrinter` / `--defaultPrinter`, `-adaptor` / `--adaptor`, `-mfreq` / `--mfreq`, `-nmfreq` / `--nmfreq`, `-insert-std` / `--insert-std`, `-insert-size` / `--insert-size`, `-ref-extension` / `--ref-extension`, `-crispr` / `--crispr`, `-trim` / `--trim`, `-VS` / `--VS` (plus unsupported `-downsample`, recognized before cluster splitting and rejected loudly alongside `-Z` and `--downsample`).
- **Require double-dash `--` (all 48 GNU-only long flags in `cli.rs:34-83`, including hidden `vardictcpp v2..v4` aliases):** `--pass-only`, `--vcfpass`, `--paired-strict`, `--vcf-all-alleles`, `--all-alleles`, `--vcfall`, `--orientation-bias`, `--noise-model`, `--methylation`, `--hotspot`, `--vcf-pval`, `--min-splitreads`, `--no-pstd-filter`, `--vcf-af`, `--vcf-min-depth`, `--vcf-min-vd`, `--vcf-qmean`, `--vcf-mapq`, `--vcf-pmean`, `--vcf-sn`, `--vcf-max-nm`, `--vcf-gt-freq`, `--vcf-msi`, `--vcf-cluster-dist`, `--no-end`, `--noend`, `--vcf` ([`MHH-Bioinformatics-Hematology/vardictcpp#4`](https://github.com/MHH-Bioinformatics-Hematology/vardictcpp/pull/4); rejected with `VardictError::Parse` if combined with `--emit-intermediate` or `-i` / `-splice` / `--splice`, whereas legacy `-v` stays accepted and ignored), `--amplicon-single-primer` (or `-sp`), `--output`, `--tbi`, `--csi`, `--index`, `--stats-json`, `--parity`, `--compat`, `--preset`, `--completions`, `--manpage`, `--reference`, `--bam`, `--af-threshold`, `--name`, `--region`, `--threads`, `--emit-intermediate`, `--tile-size`, `--version`, `--help`. Passing any of those 48 flags with a single dash (for example `-pass-only`, `-vcf`, `-output`, `-reference`, or `-help`) fails fast with `Unknown single-dash option '-pass-only'; did you mean '--pass-only'?` rather than being misinterpreted as a short-flag cluster.

### 4. Default Thread Count (`-th` / `RAYON_NUM_THREADS`)

`VarDictJava` runs single-threaded unless `-th <INT>` is passed. Because `vardictrust` guarantees worker-count-invariant deterministic output and bounded $O(1)$ per-tile memory, omitting `-th` defaults to `RAYON_NUM_THREADS` (if set) or all available logical cores. Inside shared HPC/SLURM/Nextflow allocations, pin threads explicitly via `-th <INT>` (for example `-th 8`).

---

## 4. Direct Compressed I/O, Indexing, Telemetry & Shell Ergonomics

`vardictrust` eliminates external wrapper plumbing around compressed inputs, BGZF outputs, and container streams:

- **CRAM & Companion Index Discovery:** Pass `-b sample.cram -G ref.fa` directly. Both standard (`sample.bam.bai`, `sample.cram.crai`, `ref.fa.fai`) and HTSJDK companion (`sample.bai`, `sample.crai`, `ref.fai`, plus symlink targets) index layouts are discovered automatically.
- **BGZF-Compressed Reference FASTA & BED (`v1.0.8+`):** Pass `-G ref.fa.gz` when indexed with `bgzip` + `samtools faidx ref.fa.gz` (`.fai` + `.gzi` present; plain non-BGZF `gzip` FASTAs fail fast with a `bgzip` + `samtools faidx` remediation hint), and pass `.bed.gz`, `.bed.bgz`, or process-substitution FIFOs (`<(zcat targets.bed.gz)`) directly as the positional `BED` input.
- **Direct BGZF + Tabix/CSI Output & Stream Safety:** Use `--output variants.vcf.gz --tbi` (or `--csi` when contigs exceed `512 Mbp`, built via `noodles::csi` `Indexer::<LinearIndex>` 16 kbp linear-window `loffset` propagation so spanning SVs across multiple BGZF blocks are never dropped by `tabix` / `bcftools view -r`, [`clintval/vartovcf#161`](https://github.com/clintval/vartovcf/pull/161)) for atomic staged file output with `fsync` verification, or `--output -` / `/dev/stdout` in streaming container pipelines.
- **Run Telemetry (`--stats-json <PATH>`):** Emit structured JSON metrics (`mode`, `threads`, `regions_count`, `tiles_count`, `elapsed_ms`, `peak_rss_kb`, `exceptions_caught`) alongside variant calling.
- **Compatibility Profiles (`--compat=vardictjava|v1.1|v1.2|v1.3|off`):**
  - **`--compat=vardictjava` (default in `v1.x`; aliases: `vardictjava-1.8.3`, `1.8.3`, or `--parity`):** Locks 100% byte-for-byte `VarDictJava` v1.8.3 + `var2vcf_*.pl` parity across `v1.x` and future `v2.0+` releases.
  - **`--compat=v1.1` (`COMPAT_V1_1`, alias: `1.1`), `--compat=v1.2` (`COMPAT_V1_2`, alias: `1.2`), & `--compat=v1.3` (`COMPAT_V1_3`, alias: `1.3`):** Pin immutable minor-series `CompatProfile` masks (`1..=32` immutable `v1.1.0` stamping `##VarDictRustCompat=v1.1`, `1..=53` permanently frozen `v1.2.1` stamping `##VarDictRustCompat=v1.2`, or `1..=57` permanently frozen `v1.3` stamping `##VarDictRustCompat=v1.3`). Under `Switch 48` (`continuous_pstd_qstd`, active in `v1.2`, `v1.3`, and `off`), exact commutative integer `(sum, sum_sq)` moments ([`palakpsheth/VarDictRust#230`](https://github.com/palakpsheth/VarDictRust/issues/230)) apply unconditionally across `v1.2`/`v1.3`/`off` as a tie-order determinism fix following the [PR #206](https://github.com/palakpsheth/VarDictRust/pull/206) (`#204`) frozen-tier defect-fix precedent (eliminating read-order/tile-merge floating-point Welford drift across `0.05` half-even ties, e.g., `HG008` `C15-D3` `chr1:30923` `QSTD` `1.3 -> 1.2`, with `0` `FILTER`/`GT`/`STATUS`/ratchet diffs; `--compat=vardictjava` and `--compat=v1.1` are untouched).
  - **`--compat=off` (`v1.1.0+`):** Activates all 68 `VarDictRust` `CompatProfile` (`COMPAT_OFF`) correctness switches without per-bug `--fix` flag sprawl and stamps `##VarDictRustCompat=off` in VCF headers (`AstraZeneca-NGS/VarDictJava#116` bijective `INFO/SAMPLE` percent-encoding, `AstraZeneca-NGS/VarDictJava#342` standard `<DUP>` symbolic `ALT` when `mlen < 100`, `AstraZeneca-NGS/VarDictJava#292` FASTA-valid 3'-shifted `REF`/`ALT` alleles [[Tan et al. 2015](https://doi.org/10.1093/bioinformatics/btv112)], `AstraZeneca-NGS/VarDictJava#369` strict merged-interval target bounds, `UB-1`/`UB-2` `-p` pileup sentinel suppression, live `u64` `DUPRATE` accounting, mixed `X`+`chrX` / `Y`+`chrY` / `MT`+`chrM` contig preservation, `AstraZeneca-NGS/VarDictJava#402` `CigarModifier` homopolymer multi-indel merge, `minimap2 --eqx` [[Li 2018](https://doi.org/10.1093/bioinformatics/bty191)] `=`/`X` CIGAR read-length and coalescing support, `UB-5` single-sample discordant-pair `<DUP>`/`<INV>`/`<DEL>` SV preservation, `UB-6` inclusive `mark_dup_sv` `svfdup` boundary, `sv_lazy_mate_pileup` lazy mate-window pileup in `find_inv_sub`, exact IEEE-754 binary `HALF_EVEN` tie rounding, `AstraZeneca-NGS/VarDictJava#92`/`AstraZeneca-NGS/VarDictJava#386`/`AstraZeneca-NGS/VarDictJava#400` `reconcile_vd_dp` enforcing `VD <= DP` / `AF <= 1.0` / `ADJAF <= 1.0` / `HICNT <= HICOV`, `UB-3`/`AstraZeneca-NGS/VarDictJava#282` `coordinate_sorted_vars` ascending coordinate position-map iteration, `palakpsheth/VarDictRust#34 PB-2` `exact_35_overlap`, `palakpsheth/VarDictRust#34 PB-4` `exact_cigar_dlen_match`, `joachimwolff/VarDictJava#4` / `clintval/vartovcf#139` `somatic_continue_after_bad_var`, `AstraZeneca-NGS/VarDictJava#240` / `AstraZeneca-NGS/VarDict#119` `adaptor_all_consensus_dirs`, `AstraZeneca-NGS/VarDictJava#398` / `clintval/vartovcf#192` `canonical_sv_vcf_anchoring` [[Danecek et al. 2021](https://doi.org/10.1093/gigascience/giab008), [English et al. 2022](https://doi.org/10.1186/s13059-022-02840-6)], `AstraZeneca-NGS/VarDictJava#378` / `AstraZeneca-NGS/VarDict#109` `paired_somatic_amplicon`, `AstraZeneca-NGS/VarDictJava#341` / `AstraZeneca-NGS/VarDictJava#103` `cigar_strip_outer_hard_clips`, `bcbio/bcbio-nextgen#1704` `nonnegative_subtracted_means`, `AstraZeneca-NGS/VarDictJava#316` `reconcile_strand_and_hq_sums`, `AstraZeneca-NGS/VarDict#168` `reconcile_rd_vd_dp`, `AstraZeneca-NGS/VarDictJava#267` `sanitize_iupac_alt_alleles` [[Cornish-Bowden 1985](https://doi.org/10.1093/nar/13.9.3021)], `AstraZeneca-NGS/VarDictJava#328` `sv_respect_min_len`, `AstraZeneca-NGS/VarDictJava#330` `pileup_preserve_shifted_ref`, `clintval/vartovcf#109` `recompute_vartype_after_adj_complex`, `clintval/vartovcf#101` `strict_vcf_ad_number_r`, `clintval/vartovcf#105` `omit_nonsv_vcf_end`, `clintval/vartovcf#99` `canonical_vcf_gt`, `VariationUtils.java:90` `sclip_majority_count_first`, `Clinical-Genomics/BALSAMIC#1396` `mate_overlap_both_strands`, `AstraZeneca-NGS/VarDictJava#264` `canonical_vcf_complex_left_align` [[Tan et al. 2015](https://doi.org/10.1093/bioinformatics/btv112)], `clintval/vartovcf#191` `somatic_reconcile_split_alleles`, `clintval/vartovcf#181` `adj_snv_full_sclip_match`, `AstraZeneca-NGS/VarDictJava#263` `indel_only_shift3`, `SomaticPostProcessModule.java:221,238` `somatic_loh_homozygous_alt`, `clintval/vartovcf#160` `mnp_exact_right_fold`, `AstraZeneca-NGS/VarDictJava#363` `strict_unspanned_lgins_stitch`, `palakpsheth/VarDictRust#96` `consensus_bam_compat` `fgumi`/`fgbio`/`DRAGEN`/`UMI-tools` consensus-BAM/CRAM interop [[Schmitt et al. 2012](https://doi.org/10.1073/pnas.1208715109), [Smith et al. 2017](https://doi.org/10.1101/gr.209601.116), [Nachmanson et al. 2018](https://doi.org/10.1101/gr.235291.118), [Behera et al. 2025](https://doi.org/10.1038/s41587-024-02382-1)], `insertion_hicov_and_local_amp_dp`, `mnp_cis_haplotype_phasing`, `complex_indel_and_lgins_concordance`, `spliced_overhang_and_homopolymer_filter`, `somatic_multiallelic_loh_rescue`, `continuous_pstd_qstd` [[Welford 1962](https://doi.org/10.1080/00401706.1962.10490022), [Chan et al. 1983](https://doi.org/10.1080/00031305.1983.10483115)], `sv_downstream_vcf_interop`, `tile_span_100k` `100 kbp` dynamic-halo auto-tiling, `palakpsheth/VarDictRust#190` `consensus_n_exempt_with_include_n`, `palakpsheth/VarDictRust#188` `complex_non_conflicting_ref_depth`, `palakpsheth/VarDictRust#190` `pileup_left_align_sort_and_seam`, `palakpsheth/VarDictRust#199` `cigar_rescue_anchored_dual_sclip`, `palakpsheth/VarDictRust#199` `cigar_mnv_no_plus5_qcliff`, `palakpsheth/VarDictRust#199` `somatic_is_noise_indel_strong`, `palakpsheth/VarDictRust#220` `paired_pstd_respects_vcf_filter`, `palakpsheth/VarDictRust#240` `adjust_mnp_sclip_min_span_support`, `palakpsheth/VarDictRust#231` (`#214` Group 1) `sv_filter_proper_pair_and_dovetail_dup`, and `palakpsheth/VarDictRust#231` (`#214` Group 2) `sv_filter_weak_unpaired_split_inv`, `palakpsheth/VarDictRust#231` Part 2 `hi_check_bounded_by_af`, and `palakpsheth/VarDictRust#231` Part 2 `sv_filter_long_unpaired_split_inv`, and `palakpsheth/VarDictRust#246`/`#231` `somatic_likely_requires_tumor_af_gt_normal`, and `palakpsheth/VarDictRust#229` `sv_rescan_sink_guard`, and `palakpsheth/VarDictRust#232` `homopolymer_indel_noise_model`, and `palakpsheth/VarDictRust#261` `hybrid_multi_platform`, and `palakpsheth/VarDictRust#185` `soft_filter_pre_vcf_drops`, and `palakpsheth/VarDictRust#233` `orientation_bias_rc_deamination_coupling`; see [`ROADMAP.md`](../ROADMAP.md)). Combining `--parity` with non-`vardictjava` `--compat` targets (or conflicting `--compat` values) fails fast with `VardictError::Parse`.
- **Shell Completions & Manual Page (`v1.0.8+`):**
  ```bash
  # Generate shell completions (installed automatically in Bioconda environments):
  vardictrust --completions bash > ~/.local/share/bash-completion/completions/vardictrust
  vardictrust --completions zsh  > ~/.zfunc/_vardictrust
  vardictrust --completions fish > ~/.config/fish/completions/vardictrust.fish

  # View the standalone roff manual page:
  vardictrust --manpage | man -l -
  ```

<a id="clinical-workflow-presets"></a>
### Clinical Workflow Presets (`--preset <wgs|somatic|wes|amplicon|ctdna|hifi|ont|ultima>`, `v1.1.0+` / `v1.2.0+` / `v1.4.0+`)

Passing `--preset <wgs|somatic|wes|amplicon|ctdna|hifi|ont|ultima>` ([`palakpsheth/VarDictRust#94`](https://github.com/palakpsheth/VarDictRust/issues/94), [`palakpsheth/VarDictRust#96`](https://github.com/palakpsheth/VarDictRust/issues/96), [`palakpsheth/VarDictRust#232`](https://github.com/palakpsheth/VarDictRust/issues/232), [`palakpsheth/VarDictRust#262`](https://github.com/palakpsheth/VarDictRust/issues/262)) enables `--compat=off` (`COMPAT_OFF` by default, or explicit `--compat=v1.1|v1.2|v1.3|off` [aliases `1.1` / `1.2` / `1.3`], stamping `##VarDictRustPreset=<PRESET>`; conflicts with `--parity` and `--compat=vardictjava`), sets `0`-based BED coordinates (`zero_based = true` on BED inputs while keeping `-R` 1-based unless `-z` is passed explicitly), deduplicates paired somatic `Q20`/`Q15` `FILTER` tags, and seeds modality-calibrated candidate/VCF `FILTER` defaults (`cli.rs:1985-2003, 2171-2175`). **Override nuances & inherited defaults:** explicit `-f` resets the preset's `vcf_af` back to inheriting `-f` (unless `--vcf-af` is also passed); explicit `-r` or `-q` without `--vcf-min-vd` / `--vcf-qmean` only *lowers* the preset's VCF threshold when smaller (it never raises it; pass `--vcf-min-vd` / `--vcf-qmean` to raise); `--no-pstd-filter` (seeded `false` on `hifi|ont`) has no inverse boolean flag, whereas `--orientation-bias=off` and `--noise-model=off` turn off preset defaults. Unlisted thresholds inherit base defaults (`-q 22.5`, `-Q` unset, `-m 8`, `-I 50`, `--vcf-pmean 8`, `--vcf-sn 1.5`, `--vcf-max-nm 5.25` [unset on `hifi|ont`], `--vcf-gt-freq 0.2`, `--vcf-msi 12` [`16` on `ont`], `--vcf-pval 0.05` under `--paired-strict`):

| Preset | Target Assay & Coordinate Defaults | Candidate Pileup Defaults (`-f`, `-r`, `-q`, `-Q`, `-m`, `-I`) | VCF `FILTER` Defaults (`--vcf-*`) | Clinical Override Guidance |
| :--- | :--- | :--- | :--- | :--- |
| `--preset wgs` | 30×–100× germline or paired T/N WGS; 0-based BED (`-c 1 -S 2 -E 3 -g 4`, UCSC BED8 kept in `SimpleMode`) | `-f 0.05`, `-r 2`, `-u` *(inherits `-q 22.5`, `-Q` unset, `-m 8`, `-I 50`)* | `--vcf-af 0.05`, `--vcf-min-depth 10`, `--vcf-min-vd 3`, `--vcf-mapq 20` *(inherits `--vcf-qmean 22.5`)* | For `< 5%` VAF subclonal somatic WGS, prefer `--preset somatic` or add **`-f 0.01`** (which also resets the VCF AF floor to `0.01` unless `--vcf-af` is passed explicitly). |
| `--preset somatic` | 30×–100× paired tumor/normal WGS; 0-based BED (`-c 1 -S 2 -E 3 -g 4`, UCSC BED8 kept in `SimpleMode`) | `-f 0.05`, `-r 2`, `-V 0.02`, `-u` *(inherits `-q 22.5`, `-Q` unset, `-m 8`, `-I 50`)* | `--vcf-af 0.05`, `--vcf-min-depth 10`, `--vcf-min-vd 3`, `--vcf-mapq 20`, `--vcf-pval 0.01`, `--orientation-bias=learn`, `--noise-model=0.005` *(inherits `--vcf-qmean 22.5`)* | Pass explicit `-V`/`--vcf-pval`, `--orientation-bias=off`, or `--noise-model=off` to override preset defaults; add `-f 0.01` for subclonal somatic WGS or `--paired-strict` to suppress germline/LOH rescue. |
| `--preset wes` | 100×–500× germline or paired T/N WES / broad capture; 0-based BED (`-c 1 -S 2 -E 3 -g 4`) | `-f 0.01`, `-r 2` *(inherits `-q 22.5`, `-Q` unset, `-m 8`, `-I 50`)* | `--vcf-af 0.02`, `--vcf-min-depth 20`, `--vcf-min-vd 4`, `--vcf-mapq 20` *(inherits `--vcf-qmean 22.5`)*, `--orientation-bias=learn` ([Costello et al. 2013](https://doi.org/10.1093/nar/gks1443), [Chen et al. 2017](https://doi.org/10.1126/science.aai8690), [Benjamin et al. 2019](https://doi.org/10.1101/861054), [Alexandrov et al. 2020](https://doi.org/10.1038/s41586-020-1943-3), [Xiao et al. 2021](https://doi.org/10.1038/s41587-021-00994-5), [Zhang et al. 2022](https://doi.org/10.1186/s13059-022-02709-8)) | Pass `--orientation-bias=off` (or `=annotate` / `=MAX_AF:MIN_SOB:MAX_OBP`) to override default learned `NetAsym` MAP EM orientation filtering (which stamps `##VarDictRustOrientationPrior`), `--hotspot` for curated hotspot rescue, and `--paired-strict` when germline/LOH rescue should be suppressed. |
| `--preset amplicon` | Targeted 8-col PCR or SPE amplicon BED (`-a 10:0.95`, `-F 0x104` [keeps `0x400` dup-flagged reads], `dedup = false`; rejects `-R` and `-i`) | `-f 0.01`, `-r 2`, `-F 0x104` *(inherits `-q 22.5`, `-Q` unset, `-m 8`, `-I 50`)* | `--vcf-af 0.01`, `--vcf-min-depth 50`, `--vcf-min-vd 5`, `--vcf-mapq 20` *(inherits `--vcf-qmean 22.5`)* | Add **`-sp`** (`--amplicon-single-primer`, [Gong et al. 2022](https://doi.org/10.1038/s41597-022-01359-6)) for QIAseq V3 / ArcherDX SPE panels (combining `-sp` with a non-amplicon `--preset` requires explicit `-a`); explicit `-F` overrides `0x104` (e.g. `-F 0x504` to drop `0x400` reads); supports paired `-b "tumor\|normal"` natively under `COMPAT_OFF`. |
| `--preset ctdna` | 1,000×–50,000× liquid-biopsy / cfDNA hybrid capture; 0-based BED (`-c 1 -S 2 -E 3 -g 4`) | `-f 0.001`, `-r 3` *(inherits `-q 22.5`, `-Q` unset, `-m 8`, `-I 50`)* | `--vcf-af 0.002`, `--vcf-min-depth 100`, `--vcf-min-vd 4`, `--vcf-qmean 25`, `--vcf-mapq 20`, `--orientation-bias=learn` | Pair with **`--hotspot=builtin-solid`** (`CHIP`-safe solid-tumor cfDNA), **`--hotspot=builtin-heme`** (myeloid/heme), or **`--hotspot`** (`=builtin` pan-cancer; `Policy B` `VD >= 1` duplex / `VD >= 2` simplex rescue; 6 open-data resources / 9 publications: [Chang et al. 2016](https://doi.org/10.1038/nbt.3391), [Chang et al. 2018](https://doi.org/10.1158/2159-8290.CD-17-0321), [Gao et al. 2017](https://doi.org/10.1186/s13073-016-0393-x), [Griffith et al. 2017](https://doi.org/10.1038/ng.3774), [Landrum et al. 2020](https://doi.org/10.1093/nar/gkz972), [Ainscough et al. 2016](https://doi.org/10.1038/nmeth.4000), [Jaiswal et al. 2014](https://doi.org/10.1056/NEJMoa1408617), [Bick et al. 2020](https://doi.org/10.1038/s41586-020-2819-2), [Vlasschaert et al. 2023](https://doi.org/10.1182/blood.2022018825)) and **`--paired-strict`** (`var2vcf_paired.pl -M`) on cfDNA/WBC duplex or simplex capture assays. |
| `--preset hifi` | 20×–60× PacBio HiFi (`pbmm2` / `minimap2 -ax map-hifi --eqx`, [Wenger et al. 2019](https://doi.org/10.1038/s41587-019-0217-9)); 0-based BED (`-c 1 -S 2 -E 3 -g 4`), `25 kbp` base tile halo | `-f 0.10`, `-r 3`, `-q 20`, `-Q 10`, `-m 200`, `-I 2000` | `--vcf-af` unset *(inherits `-f 0.10`)*, `--vcf-min-depth 6`, `--vcf-min-vd 3`, `--vcf-qmean 20`, `--vcf-mapq 20`, `--no-pstd-filter`, `--noise-model=0.005` (`PolymerNoise` [[Prentice 1986](https://doi.org/10.1080/01621459.1986.10478275)]; `--vcf-max-nm` unset, relying on span-proportional read-level mismatch filtering unless `--vcf-max-nm` is passed) | For somatic mosaic/tumor-normal HiFi calling, add **`-f 0.02`** (and `--methylation` / `--vcf-all-alleles` with `HP:i`/`PS:i` phasing [[Martin et al. 2016](https://doi.org/10.1101/085050), [Holt et al. 2024](https://doi.org/10.1093/bioinformatics/btae042)]; pass `--noise-model=off` or `--noise-model=annotate` to disable `PolymerNoise` filtering). |
| `--preset ont` | 30×–80× Oxford Nanopore R10.4+ / ONT-UL (`minimap2 -ax map-ont --eqx`, [Sereika et al. 2022](https://doi.org/10.1038/s41592-022-01539-7)); 0-based BED (`-c 1 -S 2 -E 3 -g 4`), `25 kbp` base tile halo | `-f 0.15`, `-r 4`, `-q 12`, `-Q 10`, `-m 500`, `-I 2000` | `--vcf-af` unset *(inherits `-f 0.15`)*, `--vcf-min-depth 8`, `--vcf-min-vd 4`, `--vcf-qmean 12`, `--vcf-mapq 15`, `--vcf-msi 16`, `--no-pstd-filter`, `--noise-model=0.005` (`PolymerNoise`; `--vcf-max-nm` unset, relying on span-proportional read-level mismatch filtering unless `--vcf-max-nm` is passed) | Add **`-f 0.05`** for subclonal somatic ONT R10.4+ tumor-normal calling (`60×+` tumor coverage recommended; pass `--noise-model=off` or `--noise-model=annotate` to disable `PolymerNoise` filtering). |
| `--preset ultima` | 30×–160× Ultima Genomics UG100 flow-based WGS; 0-based BED (`-c 1 -S 2 -E 3 -g 4`), short-read tile halo (`!is_long_read_preset()`) | `-f 0.05`, `-r 2` *(inherits `-q 22.5`, `-Q` unset, `-m 8`, `-I 50`)* | `--vcf-af 0.05`, `--vcf-min-depth 10`, `--vcf-min-vd 3`, `--vcf-mapq 20`, `--noise-model=0.005` (`PolymerNoise`, Del/Ins flow-homopolymer stratified from `MSI=2` DEL / `MSI=3` INS; retains short-read `--vcf-max-nm 5.25`) | For `< 5%` VAF subclonal somatic Ultima UG100 calling, add **`-f 0.01`** (pass `--noise-model=off` or `--noise-model=annotate` to disable `PolymerNoise` filtering). |

**Additional Preset & Module VCF Headers / Tags:**
- **`##VarDictRustOrientationPrior=model=NetAsym12;iters=8;n=<N>;A>C=<f1>:<f2>;...`:** Emitted in VCF headers whenever sample-adaptive `--orientation-bias=learn` runs (default on `--preset somatic|wes|ctdna`), recording the 12 fitted directional SNV channel priors (`pi_f1:pi_f2`). When both `--hotspot` and `--orientation-bias` (`Fixed` or `Learned`, including `--preset wes|ctdna --hotspot`) are active, non-extreme ref-normalized hotspot alleles (`min(af1, af2) >= 2`, `rf1 > 0 && rf2 > 0`, `SOB < 0.80`, exact `u128` symmetric `OR < 7/2`) are exempted from `FILTER=OrientationBias` across all `--compat` tiers while preserving `OBP`/`SOB`/`F1R2`/`F2R1` annotations and continuing to filter extreme/unilateral or ref-skewed artifacts ([`palakpsheth/VarDictRust#233`](https://github.com/palakpsheth/VarDictRust/issues/233) Part 1, following the [PR #203](https://github.com/palakpsheth/VarDictRust/pull/203) Class B opt-in active-hotspot `MSI12` exemption precedent; `0` effect whenever `--hotspot` or `--orientation-bias` is absent).
- **`FORMAT/GT` + `FORMAT/PS`, `INFO/HAP`, `INFO/HPS`, & `FILTER=HapBias` (`--preset hifi|ont`):** On phased long-read alignments (`HP:i` / `PS:i`), both single-sample and paired VCFs declare `##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set identifier">`, emit `INFO/HAP` (`Number=2,Type=Integer`: ALT read counts on `HP:i:1,HP:i:2`) and `INFO/HPS` (`Number=1,Type=Integer`: dominant `PS:i` phase set ID), resolve concrete non-SV `FORMAT/GT` + `FORMAT/PS` to phased `1|1`, `1|0`, or `0|1` with `PS=<HPS>` when `--vcf-gt-freq` is omitted, dominant `PS:i` concordance `>= 0.85`, `HPS > 0`, and phased depth `>= 8` (falling back to unphased `GT` + `PS=.` otherwise), and apply `FILTER=HapBias` to unphased homopolymer/repeat indels (`MSI >= 5`) contradicting local `HP:i` haplotype structure (across single-sample calls and paired somatic tumor calls with clean matched normal `VD == 0`).

#### Recommended External UMI / Duplex Consensus Workflow (`fgumi` + `--preset ctdna --hotspot`)

For duplex, simplex, or CODEC UMI assays, collapse molecular families upstream with Fulcrum Genomics [`fgumi`](https://github.com/fulcrumgenomics/fgumi) (`bioconda::fgumi >= 0.9.0`), [`fgbio`](https://github.com/fulcrumgenomics/fgbio), Illumina `DRAGEN` (`XV`/`XW`), or `UMI-tools` (`UG`) before running `vardictrust` (`CompatProfile::consensus_bam_compat` handles `cD`, `aD`, `bD`, `MI`, per-base `ad`/`bd`/`ae`/`be`/`cd`/`ce`/`ac`/`bc`, `XV`/`XW`, and `UG` consensus tags automatically under `--compat=off` / `--preset`, while raw UMI read collapsing stays permanently delegated to dedicated upstream tools):

```bash
samtools dict ref.fa -o ref.dict
fgumi extract --inputs R1.fq.gz R2.fq.gz --read-structures 8M2S+T 8M2S+T --sample CFDNA --library LIB1 --output unmapped.umi.bam
fgumi fastq -i unmapped.umi.bam | bwa mem -t 8 -p -Y ref.fa - | fgumi zipper -u unmapped.umi.bam -r ref.fa -o aligned.bam
fgumi sort -i aligned.bam --order template-coordinate -o grouped_input.bam
fgumi group -i grouped_input.bam -o grouped.bam --strategy paired --edits 1
fgumi duplex -i grouped.bam -o consensus.unmapped.bam --min-reads 2,1,1
fgumi fastq -i consensus.unmapped.bam | bwa mem -t 8 -p -Y ref.fa - | fgumi zipper -u consensus.unmapped.bam -r ref.fa -o consensus.aligned.bam
fgumi filter -i consensus.aligned.bam -o consensus.filtered.bam -r ref.fa --min-reads 2,1,1 --min-base-quality 30 --reverse-per-base-tags --require-single-strand-agreement true
samtools sort -@ 8 -o cfdna.duplex.bam consensus.filtered.bam && samtools index cfdna.duplex.bam

vardictrust --preset ctdna --hotspot=builtin-solid -G ref.fa -b cfdna.duplex.bam -N CFDNA --vcf-all-alleles --output cfdna.vcf.gz --tbi panel_0based.bed
```

`Switch 42` derives the minus-strand (`0x10`) orientation of per-base consensus tags from the `@PG` chain (walked in `PP:` order): `fgumi zipper` / `fgbio ZipperBams` `--tags-to-reverse` (numeric `ad`/`bd`/`ae`/`be`/`cd`/`ce`) and `--tags-to-revcomp` (`ac`/`bc`) are tracked independently, `fgumi filter` / `FilterConsensusReads` `-R` / `--reverse-per-base-tags` reverses them again (default off), and `fgumi realign` output is genomic. Per-base tags that span hard-clipped bases are sliced to the aligned `SEQ`; tags whose lengths fit neither `SEQ` nor the unclipped read, and any duplicated consensus tag (`SAMv1 §1.5`, reported once per read on stderr), are ignored for that read instead of being guessed ([Issue #204](https://github.com/palakpsheth/VarDictRust/issues/204)). Nils Homer (Fulcrum Genomics) reviewed the fgumi tag handling and reported these defects.

---

## 5. Unsupported Legacy `VarDictJava` Options (Fail-Loud Policy)

Per [`AGENTS.md §12`](../AGENTS.md#12-unsupported-features-error-loudly), `vardictrust` **never** silently ignores unimplemented legacy flags:

| Legacy Flag | Upstream Behavior | `vardictrust` Behavior & Recommended Alternative |
| :--- | :--- | :--- |
| `-C` | Strip `chr` prefix / treat chromosome names as bare integers (deprecated upstream). | Rejected loudly (`-C not implemented in VarDictRust; use VarDictJava`). Match BED/region contig names directly to your BAM/FASTA header (`chr1` vs `1`). |
| `-Z <FLOAT>` / `-downsample <FLOAT>` / `--downsample <FLOAT>` | Nondeterministic `Math.random()` read subsampling (`CmdParser.java:125-127`, [`AstraZeneca-NGS/VarDict#198`](https://github.com/AstraZeneca-NGS/VarDict/issues/198)). | Rejected loudly (`-Z` / `-downsample` / `--downsample not implemented in VarDictRust; use VarDictJava`). Halo tiling bounds memory without downsampling; if subsampling is required for benchmarking, run `samtools view -s <SEED.FRAC>` beforehand for deterministic reproducibility. |
| `-VS STRICT` | HTSJDK strict SAM validation aborting on benign BAM tag quirks. | Rejected loudly (`-VS STRICT not implemented in VarDictRust; use VarDictJava`). `-VS SILENT` and `-VS LENIENT` are accepted and match `noodles` lenient decoding. |
| `-b "tumor\|normal"` + `-a` (default parity VCF mode) | Upstream `VarDictJava` v1.8.3 ignores the normal BAM and emits single-sample `.var` rows rather than paired somatic amplicon VCF ([`AstraZeneca-NGS/VarDictJava#378`](https://github.com/AstraZeneca-NGS/VarDictJava/issues/378)). | Rejected loudly with `VardictError::Unsupported` under default `--compat=vardictjava` VCF mode (`lib.rs:6184-6193`). Pass `--compat=off` (`--compat=v1.1\|v1.2\|v1.3`, `Switch 21` `paired_somatic_amplicon`) or `--preset amplicon` for native paired somatic amplicon VCF output, or `--emit-intermediate` for legacy single-sample `.var` parity. |
