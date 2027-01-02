# VarDictRust CLI Reference

Complete command-line reference for `vardictrust`. The binary's `--help`, `--completions` and `--manpage` output is authoritative; this page documents the same surface.

## CLI Parameter Reference

The CLI surface (`102` CLI flags across 7 functional groups) combines full VarDictJava v1.8.3 [`CmdParser.java`](https://github.com/AstraZeneca-NGS/VarDictJava/blob/0886261/src/main/java/com/astrazeneca/vardict/CmdParser.java) flag parity with governed opt-in capabilities (compatibility profiles, clinical presets, and native compressed VCF/index/telemetry options), all documented in the tables below. Differential testing verifies this surface; the [Migration Guide](migration.md) has side-by-side pipeline translation:

*Evidence Status Vocabulary:*
- `corpus` — Verified against integration corpus test cases or [Tier-2](testing/test-matrix-and-ci-audit.md#tier-2) oracle sweeps.
- `unexercised` — Implemented to Java source specification without dedicated corpus fixtures (`0` flags — all supported VarDictJava engine flags are `corpus`, `no-output`, or `parity-exempt`).
- `no-output` — Performance or concurrency flag; does not alter output bytes.
- `parity-exempt` — Accepted for CLI compatibility matching upstream semantics.

### 1. Core Inputs & Outputs

| Short | Long | Description | Default | Status |
| :--- | :--- | :--- | :--- | :--- |
| `-G` | `--reference` | Reference FASTA file path (`.fai` index required) | required | `corpus` |
| `-b` | `--bam` | Indexed BAM/CRAM; somatic: `"tumor.bam\|normal.bam"` | required | `corpus` |
| — | `--input` | Repeatable multi-platform input spec (`--input ilmn=a.cram --input ont=b.cram`, or paired `--input tumor:ilmn=t.bam --input normal:ilmn=n.bam`; requires `--compat=off` / `hybrid_multi_platform` [`#261`]; cannot combine with `-b`/`--bam`) | — | `parity-exempt` |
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
| — | `--stats-json` | Write run telemetry JSON (`mode`, `threads`, `regions_count`, `tiles_count`, `elapsed_ms`, `peak_rss_kb`, `exceptions_caught`, `upstream_dup_reads_filtered`, `upstream_dup_rate` [owned-span primary-mapped `!(0x4\|0x100\|0x800)` feed-level pre-filter counts independent of `-Q`; pooled `T+N` in paired somatic mode], plus `"sv_caps"` with 23 evidence-limiting categories and 4 informational counters when `--sv=local\|graph\|full` is active or when `--compat=off` legacy SV re-scan sink guards (`sv_rescan_sink_guard`), `PreVcfDrop` audit cap (`pre_vcf_drop_audit_capped`), or a long-read `--preset` [with `!no_sv`] or `--methylation` triggers a cap) to `<PATH>` | — | `no-output` |
| — | `--parity` | Explicitly lock 100% VarDictJava v1.8.3 byte-for-byte parity mode (default in `v1.x`) | on | `parity-exempt` |
| — | `--compat` | Pin target compatibility contract (`'vardictjava'` [aliases `'vardictjava-1.8.3'`, `'1.8.3'`] for 100% upstream parity, `'v1.1'` [alias `'1.1'`] for immutable `v1.1.0` switches `1..=32` [`##VarDictRustCompat=v1.1`], `'v1.2'` [alias `'1.2'`] for immutable `v1.2.1` switches `1..=53` [`##VarDictRustCompat=v1.2`], `'v1.3'` [alias `'1.3'`] for immutable `v1.3` series switches `1..=57` [`##VarDictRustCompat=v1.3`], or `'off'` to activate all 68 `CompatProfile` accuracy, SV/mate-pileup, somatic multi-allelic/amplicon/LOH/zeroed-normal-indel-`StrongSomatic`, spliced RNA-Seq, anchored bilateral soft-clip rescue, `Q23` *cis*-MNV phasing, paired `pSTD` filter opt-out, majority-supported soft-clip `adjust_mnp` span-guard / `adj_snv` `< 20%` minority-tail fallback (`#240`, `#246`), proper-pair/adapter-dovetail `<DUP>` rejection (`#231`, `#214` Group 1), weak unpaired split-only `<INV>` hardening (`#231`, `#214` Group 2), AF-bounded `hi_check` (`#231`), long unpaired split-only `<INV>` suppression (`#231`), legacy `sv.rs` remote mate/endpoint index-sink guard (`sv_rescan_sink_guard`, `#229`), homopolymer-stratified Del/Ins/GC indel noise modeling (`homopolymer_indel_noise_model`, `#232`), native multi-platform/hybrid calling (`hybrid_multi_platform`, `#261`), `PreVcfDrop` soft-filtering of clean `is_good_var` drops (`soft_filter_pre_vcf_drops`, `#185`), Watson-Crick `C>T <-> G>A` RC deamination coupling (`orientation_bias_rc_deamination_coupling`, `#233`), `fgumi`/`fgbio`/`DRAGEN`/`UMI-tools` consensus-BAM/CRAM [including `-K` consensus-`'N'` exemption], Complex/MNV non-conflicting reference-depth, `-p` pileup left-alignment/sorting/seam dedup, VCFv4.2/v4.3 SV/BND interop, `100 kbp` dynamic-halo tiling, exact-moment/Welford-SD, and SAM `=`/`X` fixes [`##VarDictRustCompat=off`]) | `vardictjava` | `parity-exempt` |
| — | `--preset` | Clinical workflow preset (`wgs`, `somatic`, `wes`, `amplicon`, `ctdna`, `hifi`, `ont`, or `ultima` `<PRESET>`): enables `--compat=off` by default (accepts explicit `--compat=v1.1\|v1.2\|v1.3\|off`; stamps `##VarDictRustPreset=<PRESET>`), 0-based BED coordinates (preserving 1-based `-R`), and modality-calibrated candidate/VCF `FILTER` defaults (`--preset wgs` enables `-u`; `--preset somatic` enables paired tumor-normal WGS defaults [`-V 0.02`, `--vcf-pval 0.01`, `-u`, `--orientation-bias=learn`, `--noise-model=0.005`]; `--preset wes\|ctdna` enable `--orientation-bias=learn` [stamping `##VarDictRustOrientationPrior`] by default; `--preset ultima` enables Ultima UG100 flow-homopolymer-stratified `--noise-model=0.005` while keeping short-read `--vcf-max-nm 5.25`; `--preset hifi\|ont` enable `--noise-model=0.005`, leave `--vcf-max-nm` unset, emit phased `FORMAT/GT` + `FORMAT/PS`, `INFO/HAP` [`HP:i:1,HP:i:2` ALT counts] & `INFO/HPS` [dominant `PS:i`], and apply `FILTER=HapBias`; explicit CLI flags override preset defaults — see [`docs/migration.md`](migration.md#clinical-workflow-presets); for paired T/N somatic cfDNA/WBC workflows add `--paired-strict`, for ultra-low-AF ctDNA LoD pair `--preset ctdna --hotspot=builtin-solid:0.001:4`, and for `< 5%` VAF somatic WGS add `-f 0.01`) | — | `parity-exempt` |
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
| — | `--no-pstd-filter` | Disable `pSTD` (`PSTD=0`) read-position standard-deviation filter in VCF output (ports `var2vcf_valid.pl -P 0`; paired somatic mode honors it under `--compat=v1.3\|off` / `Switch 57`) | off | `parity-exempt` |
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
| — | `--orientation-bias` | Annotate `F1R2`/`F2R1` read-pair orientation counts, `INFO/OBP` & `SOB`, and optionally apply `FILTER=OrientationBias` via `--orientation-bias[=MAX_AF:MIN_SOB:MAX_OBP\|learn[:MAX_FDR]\|annotate\|off]` (`0.10:0.80:0.01` when bare; `=learn[:MAX_FDR]` fits sample-adaptive 12-channel `NetAsym` MAP EM Beta-Binomial posteriors [`0.05` default FDR; default on `--preset wes\|ctdna`] and stamps `##VarDictRustOrientationPrior=model=NetAsym12;iters=8;n=<N>;A>C=<f1>:<f2>;...` in VCF headers; `=annotate` emits `OBP`/`SOB`/`F1R2`/`F2R1` without filtering; `=off` disables both; strict per-base `ad`/`bd` duplex guard under `--compat=off`; active curated `--hotspot` calls with non-extreme bilateral ref-normalized orientation skew [`min(F1R2, F2R1) >= 2 && SOB < 0.80 && sym_OR < 3.5`] are exempted from `FILTER=OrientationBias` while still emitting `INFO/OBP`, `INFO/SOB`, and `FORMAT/F1R2,F2R1`) | off (`learn` on `--preset wes\|ctdna`) | `parity-exempt` |
| — | `--hotspot` | Annotate `INFO/HOTSPOT` and apply `Policy B` somatic hotspot rescue via `--hotspot[=FILE\|builtin\|builtin-solid\|builtin-heme[:MIN_AF:MIN_VD]\|off]` (`=builtin` loads the 6-resource [9-publication] dual-assembly `GRCh38`/`GRCh37` pan-cancer catalog verified against `.fai` contig lengths; `=builtin-solid` selects the `CHIP`-safe solid-tumor lineage subset excluding hematologic/myeloid-restricted loci; `=builtin-heme` selects the hematologic/myeloid lineage subset; `min_af = 0.0005`, `min_vd = 2` on simplex or `VD >= 1` when per-base duplex-confirmed `duplex_cnt >= 1`; pair `--preset ctdna --hotspot=builtin-solid:0.001:4` for calibrated ctDNA LoD; exempts active curated hotspot calls from `FILTER=OrientationBias` only when `min(F1R2, F2R1) >= 2 && SOB < 0.80 && sym_OR < 3.5` [preserving `INFO/OBP`, `INFO/SOB`, and `FORMAT/F1R2,F2R1`, `parity-exempt` scope]; `=off` [aliases `none`, `false`] disables rescue) | off | `parity-exempt` |
| — | `--noise-model` | Annotate calibrated Beta-Binomial polymer-stutter upper-tail p-value `INFO/ERRP` and optionally apply `FILTER=PolymerNoise` via `--noise-model[=MAX_ERRP\|annotate\|off]` (`0.005` when bare and enabled by default in `--preset hifi\|ont`; `=annotate` emits `ERRP` without filtering; `=off` disables both; `100%` immunity on SNVs, SVs, and non-repeat indels) | off (`0.005` on `--preset hifi\|ont`) | `parity-exempt` |
| — | `--methylation` | Annotate 5mC+5hmC cis-CpG epigenetic fractions within `±200 bp` (`FORMAT/METH` `Number=R` and `INFO/DMETH` `ALT - REF` difference) from SAM `MM:Z` and `ML:B:C` tags | off | `parity-exempt` |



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
| `-3` | — | Move indels to 3′ ([`moveIndelsTo3`](../ROADMAP.md)) | off | `corpus` |
| `-K` | — | Include Ns in depth calculation | off | `corpus` |
| `-p` | — | Pileup-only mode | off | `corpus` |
| — | `--pileup-sort` | Sort `--emit-intermediate -p` rows by `Start` with split-tile seam holdback, without activating `--compat` normalization switches (Simple pileup mode only; BED intervals must be contig-grouped, Start-ascending, non-overlapping) | off | `corpus` |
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
| — | `--sv` | Opt-in unified structural-variant engine mode via `--sv[=local\|graph\|full\|off]` (bare `--sv` defaults to `full`; omitted uses legacy SV calling; `--sv=off` disables SV calling). `--sv=local` runs local assembly/realignment SV calling across single-sample, somatic, and amplicon modes; `--sv=graph` adds two-pass global breakpoint-graph VCF `SVTYPE=BND` calling (`MATEID`/`EVENT`/`IMPRECISE`/`OFFTARGET_MATE`) in single-sample and somatic VCF modes; `--sv=full` additionally enables EOF unplaced-OEA `<INS>` rescue. Under `--preset hifi\|ont --sv=local\|graph\|full`, long-read indels/SVs (`>= 30 bp`) run bounded banded affine partial-order alignment (POA) consensus (SPOA-inspired, [Vaser et al. 2017](https://doi.org/10.1101/gr.214270.116); `<= 24` reads/allele, `<= 4,096 bp` window, `<= 12,000` DAG nodes), routing insertions `> 3,596 bp` to split-junction `<INS>` consensus without prefix truncation. Active `--sv=local\|graph\|full` requires `--compat=off` (or a `--preset` enabling `--compat=off`), emits `##VarDictRustSv=mode={local\|graph\|full}` in VCF headers, scales read-length/TLEN/tile caps dynamically (`SA:Z` `256 KiB–16 MiB` and `(seq_len / 250).clamp(32, 512)` segments, `MM:Z` `1–32 MiB`, `ML:B:C` `1–24 MiB`, `UnplacedScanBudget` `2,048–65,536 bp`, `TLEN_HIST_BINS = 1,024`, Pass 2 flank `600–1,500 bp` with CRAI sink pinned at `1,201 bp`, `tile_scale_for_span` `1–64` up to `HARD_MAX_LONG_READ_CLUSTERS = 65,536`, plus host/cgroup-aware I/O cache budgets via `sys_budget`), tracks all 23 evidence-limiting resource caps in `--stats-json` `"sv_caps"` (and emits an unconditional deterministic `stderr` warning with up to 3 lexicographically-smallest `chrom:start-end` example loci — or missing partner contig names for `pass2_off_fasta_partners_skipped` — per triggered cap category when any evidence-limiting cap is reached; silent otherwise), and fails fast with `Unsupported` on `-U`/`--nosv`, `-p`/`--pileup-sort`, `-i`/`--splice`, and (for `graph`/`full`) `-a`/`--amplicon` or `--emit-intermediate`. | legacy | `parity-exempt` |
| — | `--sv-tandem-repeats` | Optional BED/BED.gz tandem-repeat track for repeat-bounded (`<= 10 kbp`) SV clustering and `INFO/SV_TRF` annotation (requires `--sv=local\|graph\|full` under `--compat=off`; `#241`) | off | `parity-exempt` |
| — | `--sv-blacklist` | Optional BED/BED.gz blacklist track for soft `FILTER=Blacklist` annotation on SVs recorded in `--stats-json` `"sv_caps"` (`sv_blacklist_filtered`; never hard-drops calls; requires `--sv=local\|graph\|full` under `--compat=off`; `#241`) | off | `parity-exempt` |
| — | `--sv-rmsk` | Optional repeatable BED/BED.gz RepeatMasker track(s) for `INFO/SV_RMSK` annotation and Rule `M-RMSK` dispersed same-class donor repeat collapse (requires `--sv=local\|graph\|full` under `--compat=off`; `#241`) | off | `parity-exempt` |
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

## Alias, Compatibility & Error Surface

*Commons-CLI Single-Dash & `vardictcpp` Alias Compatibility:* Upstream Java-style single-dash long options, hidden `vardictcpp` drop-in aliases, and boolean-prefix short-option clusters are normalized transparently alongside standard `--` GNU long flags ([`MHH-Bioinformatics-Hematology/vardictcpp#4`](https://github.com/MHH-Bioinformatics-Hematology/vardictcpp/pull/4)).

### Accepted single-dash long options

| Single-dash form | Canonical flag |
| :--- | :--- |
| `-th`, `-th<N>` | `--threads` (bare `-th` = all cores) |
| `-UN` | `--UN` |
| `-sp` | `--amplicon-single-primer` |
| `-fisher` | `--fisher` |
| `-chimeric` | `--chimeric` |
| `-deldupvar` | `--deldupvar` |
| `-nosv` | `--nosv` |
| `-splice` | `-i` / `--splice` |
| `-header` | `-h` / `--header` |
| `-dedup` | `-t` / `--dedup` |
| `-debug` | `-D` / `--debug` |
| `-verbose` | `-y` / `--verbose` |
| `-amplicon` | `-a` / `--amplicon` |
| `-DP` | `--DP` / `--default-printer` |
| `-default-printer`, `-defaultPrinter` | `--default-printer` |
| `-adaptor` | `--adaptor` |
| `-mfreq` | `--mfreq` |
| `-nmfreq` | `--nmfreq` |
| `-insert-std` | `-W` / `--insert-std` |
| `-insert-size` | `-w` / `--insert-size` |
| `-ref-extension` | `-Y` / `--ref-extension` |
| `-crispr` | `-J` / `--crispr` |
| `-trim` | `-T` / `--trim` |
| `-VS` | `--VS` |
| `-downsample` | rejected: `VardictError::Unsupported` |

### Hidden double-dash aliases (`vardictcpp` drop-in)

| Alias | Canonical flag | Notes |
| :--- | :--- | :--- |
| `--vcfall` | `--vcf-all-alleles` / `--all-alleles` | hidden |
| `--noend` | `--no-end` | hidden |
| `--vcfpass` | `--pass-only` | hidden |
| `--vcf` | explicit VCF mode | hidden; `VardictError::Parse` when combined with `--emit-intermediate` or `-i` / `-splice` / `--splice` |

### Boolean-prefix short-option clusters

| Cluster examples | Behavior |
| :--- | :--- |
| `-pz`, `-pz0`, `-uk`, `-ua`, `-pR` | split into their constituent short options before parsing |

### GNU-only long flags

| Surface | Rule |
| :--- | :--- |
| every GNU-only long option (`GNU_ONLY_LONG_FLAGS_SINGLE_DASH`, `crates/vardictrust/src/cli.rs:34`) | a single-dash typo (e.g. `-pass-only`) is rejected with an actionable `--` hint before short-flag cluster splitting (`crates/vardictrust/src/cli.rs:34-172`) |

### Loud-error inputs (`AGENTS.md §12`)

| Input | Result |
| :--- | :--- |
| `-C` | `VardictError::Unsupported` |
| `-Z`, `-downsample`, `--downsample` | `VardictError::Unsupported` |
| `-VS STRICT` | `VardictError::Unsupported` |
| paired `-b "tumor\|normal"` + `-a` in default `--compat=vardictjava` VCF mode | `VardictError::Unsupported`; supported under `--compat=off` / `--preset amplicon` (`AstraZeneca-NGS/VarDictJava#378`) |
| unknown `--compat` target | `VardictError::Unsupported` |
| `--sv=local\|graph\|full` without `--compat=off`, or combined with `-U`/`--nosv`, `-p`/`--pileup-sort`, `-i`/`--splice`, or (for `graph`/`full`) `-a`/`--amplicon` or `--emit-intermediate` | `VardictError::Unsupported` |
| unknown `--preset`, unknown `--sv` mode, or conflicting `--compat` / `--parity` / `--preset` | `VardictError::Parse` |

### Profiling hooks

| Environment variable | Cargo feature | Output |
| :--- | :--- | :--- |
| `VARDICT_PROFILE_CPU` | `profile-cpu` | CPU profile output directory |
| `VARDICT_PROFILE_HEAP` | `profile-heap` | heap profile output directory |
| `VARDICT_PROFILE_DHAT` | `profile-dhat` | allocation profile output directory |

Driven via [`harness/profile.sh`](../harness/README.md).

### Opt-in VCF headers & long-read tags

| Header / tag | Type | Meaning |
| :--- | :--- | :--- |
| `##VarDictRustOrientationPrior` | header metadata | learned orientation-bias runs (`--orientation-bias=learn`, including `--preset wes\|ctdna`): `model=NetAsym12;iters=8;n=<N>;A>C=<f1>:<f2>;...` (12 directional SNV channels) |
| `##VarDictRustSv` | header metadata | opt-in unified SV engine runs (`--sv[=local\|graph\|full]`, emitted immediately after `##VarDictRustOrientationPrior` when active; omitted for default legacy SV mode and `--sv=off`): `mode={local\|graph\|full}` |
| `FORMAT/GT`, `FORMAT/PS` | phased genotype, phase-set ID | `--preset hifi\|ont`: `GT` `1\|0`, `0\|1`, `1\|1`; `PS` `Number=1,Type=Integer`, `.` when unphased |
| `INFO/HAP` | `Number=2,Type=Integer` | phased ALT counts on `HP:i:1,HP:i:2` |
| `INFO/HPS` | `Number=1,Type=Integer` | dominant `PS:i` phase-set ID |
| `FILTER=HapBias` | filter | unphased homopolymer/repeat indel artifact contradicting local `HP:i` haplotype structure (single-sample, and paired somatic tumor calls when normal `VD == 0`) |
| `FILTER=AltHaplotype` | filter | `--sv=graph\|full` only: breakend pair links a primary chromosome to its own `_alt`/`_fix` haplotype patch (or two patches of the same parent chromosome) when both contigs exist in `-G` and neither `_alt`/`_fix` side was explicitly targeted in `BED`/`-R` |
| `FILTER=AltContig` | filter | `--sv=graph\|full` only: breakend partner maps to an `_alt`, `_decoy`, `_random`, `_fix`, `chrUn_`, or `HLA-` contig present in `-G` that was not explicitly targeted in `BED`/`-R` |

### `--sv` Resource-Cap Transparency (`stderr` & `--stats-json`)

When `--sv=local|graph|full` is active (`!no_sv`), VarDictRust tracks all 21 evidence-limiting resource caps (`sink_guard_local_windows`, `sink_guard_pass2_windows`, `sink_guard_legacy_rescan_windows`, `local_sv_reads_evicted`, `local_logical_windows_capped`, `asm_graph_kmers_capped_windows`, `asm_search_truncated_windows`, `asm_candidate_paths_capped_windows`, `local_scored_events_capped_windows`, `local_window_span_clamped_windows`, `poa_reads_capped_by_nodes`, `poa_tile_cap_evictions`, `graph_dropped_edges`, `graph_dropped_oea_anchors`, `pass2_clusters_capped`, `pass2_scan_truncated_windows`, `pass2_window_reads_capped_windows`, `pass2_off_fasta_partners_skipped`, `sv_align_score_capped`, `bam_aux_tag_or_oea_capped`, `sv_collector_or_sink_evicted`) plus 4 informational counters (`local_wt_reads_downsampled`, `poa_clusters_subsampled`, `sink_untripped_bins_evicted`, `asm_snp_bubble_dedup_capped_windows`):

- **`stderr` warning (not gated by `-y`/`--verbose`):** emitted once before exit iff at least one of the 21 evidence-limiting caps triggered (`any_triggered == true`), listing each triggered category, its count, `<cap_name>=<limit>`, and up to 3 lexicographically-smallest `chrom:start-end` example loci (or missing partner contig names for `pass2_off_fasta_partners_skipped`, e.g. `chr6_KI270800v1_alt` when BAM/CRAM headers reference `_alt`/decoy/HLA contigs absent from `-G <ref>.fa.fai`). Clean `--sv` runs (`!any_triggered`) and legacy runs emit zero `stderr` bytes.
- **`--stats-json` `"sv_caps"` object:** included when `--sv=local|graph|full` is active (`"any_triggered"`, all 20 cap counters, all 4 informational counters, and `"example_loci"`), or when a long-read `--preset hifi|ont` (with SV enabled) or `--methylation` triggers an auxiliary-tag (`SA:Z`/`MM`/`ML`) cap. Omitted on default legacy runs (no `--sv`, no `--methylation`, non-long-read preset) and `--sv=off` without `--methylation` so legacy `--stats-json` output remains byte-identical.
- **Dynamic scaling bounds:** auxiliary tag ceilings scale with read length (`SA:Z` `256 KiB–16 MiB` and `(seq_len / 250).clamp(64, 512)` segments; `ML:B:C` `1–24 MiB`; `MM:Z` `1–32 MiB`; `UnplacedScanBudget` `2,048–65,536 bp`), insert-size histogram spans `TLEN_HIST_BINS = 1,024` (`16,384 bp`), Pass 2 window flanks scale in `600–1,500 bp` (CRAI sink check pinned at `1,201 bp`), tile capacities scale by `tile_scale_for_span(tile_span_bp)` (`1..=64`, long-read cluster hard ceiling `HARD_MAX_LONG_READ_CLUSTERS = 65,536`), and runtime cache/spill/backpressure budgets derive from cgroup/`/proc/meminfo` available memory (`sys_budget`).


