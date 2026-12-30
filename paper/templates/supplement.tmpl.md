# Supplementary Material: VarDictRust: A Memory-Bounded, Oracle-Equivalent Rust Consolidation of the VarDict Variant-Calling Pipeline for Deep Whole-Genome and Ultra-Low-VAF Sequencing

**Authors:** [Palak Sheth](https://www.linkedin.com/in/palak-p-sheth/)<sup>1,*</sup>  
<sup>1</sup>Independent Researcher ([palakpsheth@gmail.com](mailto:palakpsheth@gmail.com) | [https://www.linkedin.com/in/palak-p-sheth/](https://www.linkedin.com/in/palak-p-sheth/))  
**Cloud Study Engine Baseline:** `VarDictRust` `v{{m:version}}` (commit `{{m:commit}}`, engine fingerprint `{{m:fingerprint}}`, performance fingerprint `{{m:perf_fingerprint}}`)  
**Deterministic Clinical & Validator Study Baseline:** `VarDictRust` `v{{m:v110_study_version}}` (`benchmarks/v110-compat-study/`, source fingerprint `{{m:v110_study_fingerprint}}`, performance fingerprint `{{m:v110_study_perf_fingerprint}}`; `rtg-tools` `v{{m:v110_rtg_version}}`, `bcftools` `v{{m:v110_bcftools_version}}`, `samtools` `v{{m:v110_samtools_version}}`, `tabix` `v{{m:v110_tabix_version}}`)  
**Latest Certified Release:** Certified release `VarDictRust` `v{{m:current_release_version}}` (engine fingerprint `{{m:current_release_fingerprint}}`, performance fingerprint `{{m:current_perf_fingerprint}}`, exposing `{{m:cli_flag_count}}` CLI flags across `{{m:cli_group_count}}` functional groups, certified with `{{m:release_workspace_test_count}}` Cargo workspace tests / `{{m:release_core_lib_test_count}}` core library unit tests + `{{m:harness_self_test_count}}` harness self-tests)  
**Reference Oracles:** `{{m:oracle_version}}` and `{{m:cpp_version}}`  
**Cloud Benchmark Host:** `{{m:host}}` (`{{m:nvme_raid0_tb}}` TB NVMe RAID0 scratch; `-Xmx200g` full-WGS comparator baselines provisioned on `n2-highmem-32` `256` GiB RAM with identical Intel Xeon Platinum 8373C Ice Lake silicon; exploratory staging also verified on `c3d-standard-32`)

---

## Table of Contents

1. **Supplementary Methods: Exact Command-Line Invocations Across All 60 Cloud Cells and 6 Deterministic v{{m:v110_study_version}} Domains**
    - 1.0 Manuscript Figure and Table Provenance Crosswalk
    - 1.1 Domain 1: Ceiling, Multi-Region Boundary, and Tile-Invariance Cells (`4` cells)
    - 1.2 Domain 2: Wolff AML Panel Replication, 13-Mode Sweep, Field Callers, and `-R chr1` (`17` cells)
    - 1.3 Domain 3: Full-Sample {{m:s3_rna_bam_gib}} GiB RNA-Seq Splice Calling (`1` cell)
    - 1.4 Domain 4: Whole-Exome Scaling, Chromosome 1 Span-to-RSS, Node Packing, and `QUAL` ROC (`15` cells)
    - 1.5 Multi-Regime Parameter Sweep: Comprehensive 87-Arm `.var` and `.vcf` Parity Sweep (`12` cells)
    - 1.6 Domain 5: Full-Genome WGS (Unchunked Full Chromosomes vs. Pre-Chunked Callable Intervals), 10-Platform Chr20 Panel, and Supply Chain (`7` cells)
    - 1.7 Domain 6: GA4GH v3.5 Stratification, GIAB v5.0q/CMRG/Mosaic, HG008 v0.4 11-Caller Matrix, and Low-VAF Titration (`4` cells)
    - 1.8 Deterministic `v{{m:v110_study_version}}` Opt-In `--compat=off` & Clinical Workflow Preset Evaluation (`benchmarks/v110-compat-study/`, `{{m:v110_total_arms}}` domains)

2. **Supplementary Note 1: Analytical Derivation of JVM (`VarDictJava`) and `vardictcpp` Heap Retention (Unchunked Chromosomes vs. Pre-Chunked Callable Intervals)**

3. **Supplementary Note 2: Twelve-Point Technical Audit of `vardictcpp` Divergences (`CPP-1` through `CPP-12`)**

4. **Supplementary Note 3: Biostatistical Methodology, Exact Clopper-Pearson Intervals, and `--compat=vardictjava|off` Governance**

5. **Supplementary Tables (`Supplementary Table S1` – `Supplementary Table S7`) and Complete 60-Cell Verification Ledger**

6. **References**

---

## 1. Supplementary Methods: Exact Command-Line Invocations Across All 60 Cloud Cells and 6 Deterministic v{{m:v110_study_version}} Domains

All `{{m:total_cells}}` cloud verification cells (`Figures 1–8`, `Tables 1–8`, `Supplementary Tables S1–S6`) ran on `{{m:host}}` (`Ubuntu 24.04 LTS`, Linux kernel `6.8`, `{{m:nvme_raid0_tb}}` TB 4-way NVMe RAID0 scratch mounted at `/var/tmp/vardict-paper`; `VarDictRust` ran within `128` GiB `n2-standard-32` bounds while `-Xmx200g` full-WGS baselines ran on `256` GiB `n2-highmem-32` instances sharing identical Intel Xeon Platinum 8373C Ice Lake silicon). They comprise `{{m:compute_cells}}` cloud compute cells plus `1` certified local-to-cloud evidence bundle `evidence_certified`. Timed runs used `/usr/bin/time -v` across `n = 3` independent technical replicates. The cap was `timeout 10800` (`3` hours, exit code `rc=124` on timeout; `rc=3` on JVM `OutOfMemoryError`). All `{{m:v110_total_arms}}` `v{{m:v110_study_version}}` `--compat=off` and `--preset` domains (`Figure 9`, `Table 9`, `Supplementary Table S7`) evaluate host-independent deterministic callset, targeted `CompatProfile` VCF schema/canonicalization/accounting, `bcftools norm` [26], and diploid `rtg vcfeval` [12] metrics archived in `benchmarks/v110-compat-study/` (`Subsection 1.8`), recording zero host-dependent wall-clock or RSS timings.

### 1.0 Manuscript Figure and Table Provenance Crosswalk

The crosswalk below maps `Figure 1`–`Figure 8` and `Table 1`–`Table 8` (`Supplementary Tables S1–S6`) to the `{{m:total_cells}}` benchmark directories in `benchmarks/gcp-study-v106/`, and maps `Figure 9`, `Table 9`, and `Supplementary Table S7` separately to the deterministic `v{{m:v110_study_version}}` study bundle in `benchmarks/v110-compat-study/`. `Supplementary Table S1` holds the full `{{m:total_cells}}`-cell ledger.

- **`Figure 1` and `Table 1` (Architecture, Operational Modes, and 87-Arm Equivalence Sweep):** `s1_ceiling_amplicon`, `s1_ceiling_hg008`, `s1_gate7_ref_multiregion`, `s1_h1a_simple_tiles`, `s2_tierp_mode_parity_sweep`, `s3_rna_splice_parity_n3`, `s4_multimodal_and_cram_twin`, and `evidence_certified`. The `12` `sweep_*` cells add `sweep_4targets_full`, `sweep_R_chr1_full`, `sweep_hg002_chr20_exome`, `sweep_multimodal_and_cram_twin`, `sweep_rna_hg002_52gb`, `sweep_span_chr1_f0`, `sweep_tierp_13modes`, `sweep_tierp_SRR15006540`, `sweep_tierp_SRR8657348`, `sweep_tierp_somatic_76_86`, `sweep_ultradeep_mrd_stress`, and `sweep_wgs_mrd_matrix`.

- **`Figure 2` and `Table 2` (Wolff AML Cohort, Field Callers, and Contiguous `-R chr1`):** The `12` AML panel cells are `s2_tierp_v2_SRR15006375_th1`, `s2_tierp_v2_SRR15006375_th8`, `s2_tierp_v2_SRR15006376_th1`, `s2_tierp_v2_SRR15006376_th8`, `s2_tierp_v2_SRR15006386_th1`, and `s2_tierp_v2_SRR15006386_th8`. They continue with `s2_tierp_v2_SRR15006540_th1`, `s2_tierp_v2_SRR15006540_th8`, `s2_tierp_v2_SRR8657348_th1`, `s2_tierp_v2_SRR8657348_th8`, `s2_tierp_v2_somatic_76_86_th1`, and `s2_tierp_v2_somatic_76_86_th8`. Contiguous `-R chr1` adds `s2_table3_R_chr1_java_200g_n3` and `s2_table3_R_chr1_rust_and_cpp`. Field callers add `s2_fig1_fig3_field_callers`.

- **`Figure 3` and `Table 3` (Germline/Somatic Truth Concordance and `QUAL` Operating Points):** `s2_fig2_hg002_chr20_truth`, `s4_tier3_truth_and_qual_sweep`, `s5_grch38_field_callers_truth`, and `evidence_certified`. The full unfiltered-vs-optimal `QUAL` ROC pairs and the low-VAF titration detail matrix (`s6_low_vaf_titration_truth_curve`) live in `Supplementary Table S4`.

- **`Figure 4` and `Table 4` (Multicore Scaling, Chromosome 1 Span-to-RSS Invariance, and Node Packing):** `s4_perf_budget_4targets_n3`, `s4_scale_exome_3way_th1`, `s4_scale_exome_3way_th2`, `s4_scale_exome_3way_th4`, `s4_scale_exome_3way_th8`, `s4_scale_exome_3way_th16`, and `s4_scale_exome_3way_th32`. Span invariance adds `s4_span_chr1_3way_th8`, `s4_span_chr1_3way_th16`, `s4_span_chr1_3way_th32`, and `s4_span_chr1_f0`. Node packing adds `s4_jobs_per_node_2x4c_n3`.

- **`Figure 5` and `Table 5` (Full-Genome WGS Unchunked Contigs vs. Pre-Chunked Callable Intervals):** `s5_wgs_hg002_full_contigs_3way_th32`, `s5_wgs_hg002_full_giab_3way_th32`, `s5_wgs_hg008_full_contigs_3way_th32`, and `s5_wgs_hg008_full_giab_3way_th32`.

- **`Figure 6` and `Table 6` (10-Chemistry Chr20 Panel, `-f 0.0` Noise Floor, and 70-Cell GA4GH `v3.5` Matrix):** `s5_cross_platform_short_read_chr20_panel` and `s6_ga4gh_v35_stratification_matrix`.

- **`Figure 7` and `Table 7` (Next-Generation `GIAB v5.0q T2T-Q100`, `CMRG v1.00`, `Mosaic v1.10`, and 11-Caller `HG008 v0.4` Benchmark):** `s6_hg002_v50q_cmrg_mosaic_eval` and `s6_hg008_modern_ml_and_commercial_callers`.

- **`Figure 8` and `Table 8` (Software Supply Chain and 12-Point `vardictcpp` Divergence Audit):** `s5_h4_maintenance_security_matrix` and `s2_tierp_mode_parity_sweep`.

- **`Figure 9`, `Table 9`, and `Supplementary Table S7` (Deterministic `v{{m:v110_study_version}}` Opt-In `--compat=off` Corrections, Clinical `--preset` Modes, and `{{m:v110_switch_catalog_total}}`-Entry Catalog):** `benchmarks/v110-compat-study/v110_compat_metrics.json` and `benchmarks/v110-compat-study/v110_compat_arms.tsv` (`paper/collect_v110_compat_metrics.py --verify`; `{{m:v110_total_arms}}` deterministic validation domains, zero host-timing mixing).

### 1.1 Domain 1: Ceiling, Multi-Region Boundary, and Tile-Invariance Cells (`s1_*`)
Domain 1 comprises `4` cells (`s1_ceiling_amplicon`, `s1_ceiling_hg008`, `s1_gate7_ref_multiregion`, and `s1_h1a_simple_tiles`):
```bash
# Cell 1: s1_ceiling_amplicon (EGFR/MRE11a amplicon -a {{m:amp_param}}, {{m:s1_amplicon_vars}} variants)
vardictrust -G hg19.fa -f {{m:f_std}} -N SAMPLE -b amplicon.bam \
  -a {{m:amp_param}} --fisher -c 1 -S 2 -E 3 -g 4 amplicon.bed > rust_amp.vcf

# Cell 2: s1_ceiling_hg008 (NIST GIAB HG008 somatic slice, {{m:s1_hg008_vars}} variants)
vardictrust -G GRCh38_GIABv3.fasta -f {{m:f_std}} -N "HG008-T|HG008-N" \
  -b "HG008-T.bam|HG008-N.bam" -th 8 --fisher -z -c 1 -S 2 -E 3 -g 4 \
  hg008_slice.bed > rust_hg008.vcf

# Cell 3: s1_gate7_ref_multiregion (HG002 chr20 multi-region boundary gate, {{m:s1_gate7_vars}} variants)
vardictrust -G GRCh38.fa -f {{m:f_std}} -N HG002 -b hg002_chr20.bam \
  -th 8 --fisher -c 1 -S 2 -E 3 -g 4 chr20_multiregion.bed > rust_chr20_multiregion.vcf

# Cell 4: s1_h1a_simple_tiles (Tile-size invariance: {{m:s1_tile_sizes_bp_list}} bp -> {{m:s1_tile_vars}} variants)
for TILE in 500000 1000000 2000000 10000000; do
  vardictrust -G GRCh38.fa -f {{m:f_std}} -N HCC1395 \
    -b HCC1395.bam -th 8 --fisher -z -c 1 -S 2 -E 3 -g 4 \
    --tile-size "${TILE}" seqc2_slice.bed > "tile_${TILE}.vcf"
done
```

### 1.2 Domain 2: Wolff AML Panel Replication, 13-Mode Sweep, Field Callers, and `-R chr1` (`s2_*`)
Domain 2 comprises `17` cells replicating and extending Wolff (2026) [11]:

- **12 AML Panel Cells (`n = 3` technical replicates each at `-th 1` and `-th 8`):** `s2_tierp_v2_SRR15006375_th1`, `s2_tierp_v2_SRR15006375_th8`, `s2_tierp_v2_SRR15006376_th1`, `s2_tierp_v2_SRR15006376_th8`, `s2_tierp_v2_SRR15006386_th1`, `s2_tierp_v2_SRR15006386_th8`, `s2_tierp_v2_SRR15006540_th1`, `s2_tierp_v2_SRR15006540_th8`, `s2_tierp_v2_SRR8657348_th1`, `s2_tierp_v2_SRR8657348_th8`, `s2_tierp_v2_somatic_76_86_th1`, and `s2_tierp_v2_somatic_76_86_th8`.

- **Contiguous Chromosome 1 (`-R chr1:1-249250621`, `{{m:s2_rchr1_bp}}` bp on `{{m:s2_rchr1_sample}}`):** `s2_table3_R_chr1_java_200g_n3` covers `JAVA_OPTS="-Xmx4g"` OOM `rc=3` at `{{m:s2_rchr1_java4g_oom_wall_s}}` s. It also covers `JAVA_OPTS="-Xmx200g"` completing in `{{m:s2_rchr1_java200g_wall_s}}` s at `{{m:s2_rchr1_java200g_rss_gib}}` GiB RSS. `s2_table3_R_chr1_rust_and_cpp` compares `VarDictRust` (`{{m:s2_rchr1_rust_wall_s}}` s, `{{m:s2_rchr1_rust_rss_mb}}` MB RSS) against `vardictcpp` (`{{m:s2_rchr1_cpp_wall_s}}` s, `{{m:s2_rchr1_cpp_rss_gib}}` GiB RSS).

- **13-Mode Functional Sweep & Field Callers:** `s2_tierp_mode_parity_sweep` (`{{m:s2_modes_rust_match}}/{{m:s2_modes_total}}` modes), `s2_fig1_fig3_field_callers` (`FreeBayes` [3], `LoFreq` [7], `Mutect2` [8], `Octopus` [5], `Strelka2` [4]), and `s2_fig2_hg002_chr20_truth` (`{{m:s2_fig2_parity_vars}}` candidate variants).

```bash
# AML single-sample & paired somatic replication (s2_tierp_v2_*):
/usr/bin/time -v vardictrust -G hg19.fa -f {{m:f_std}} -N {{m:s2_rchr1_sample}} \
  -b {{m:s2_rchr1_sample}}.bam -th 8 --fisher -z -c 1 -S 2 -E 3 -g 4 {{m:s2_rchr1_sample}}.bed > {{m:s2_rchr1_sample}}.vcf

# Table 3 contiguous chromosome 1 (-R chr1:1-249250621 on {{m:s2_rchr1_sample}}, s2_table3_R_chr1_*):
/usr/bin/time -v vardictrust -G hg19.fa -f {{m:f_std}} -N {{m:s2_rchr1_sample}} \
  -b {{m:s2_rchr1_sample}}.bam -th 8 -R chr1:1-249250621 > rust_R_chr1.vcf
JAVA_OPTS="-Xmx200g" /usr/bin/time -v vardict-java -G hg19.fa -f {{m:f_std}} -N {{m:s2_rchr1_sample}} \
  -b {{m:s2_rchr1_sample}}.bam -th 8 -R chr1:1-249250621 > java_chr1.var
```

### 1.3 Domain 3: Full-Sample {{m:s3_rna_bam_gib}} GiB RNA-Seq Splice Calling (`s3_rna_splice_parity_n3`)

Cell `s3_rna_splice_parity_n3` (`n = 3` technical replicates) evaluates `-i` RNA splice-junction mode on the `{{m:s3_rna_bam_gib}}` GiB HG002 GM24385 RNA-seq alignment. It produced `{{m:s3_rna_splice_rows}}` `.var` and `.splice.tsv` records in `{{m:s3_rna_rust_wall_s}}` s vs `{{m:s3_rna_java_wall_s}}` s (`{{m:s3_rna_speedup_vs_java}}`× speedup, `{{m:s3_rna_rss_ratio_vs_java}}`× RSS reduction):
```bash
/usr/bin/time -v vardictrust -G GRCh38.fa -f {{m:f_std}} -N HG002_RNA \
  -b HG002_GM24385_RNA.bam -z -i --emit-intermediate -th 8 -c 1 -S 2 -E 3 -g 4 gencode_exons.bed > rust.splice.tsv
```

### 1.4 Domain 4: Whole-Exome Scaling, Chromosome 1 Span-to-RSS, Node Packing, and `QUAL` ROC (`s4_*`)
Domain 4 comprises `15` cells. The scaling series runs `s4_perf_budget_4targets_n3`, `s4_scale_exome_3way_th1`, `s4_scale_exome_3way_th2`, `s4_scale_exome_3way_th4`, `s4_scale_exome_3way_th8`, `s4_scale_exome_3way_th16`, and `s4_scale_exome_3way_th32`. Span invariance adds `s4_span_chr1_3way_th8`, `s4_span_chr1_3way_th16`, `s4_span_chr1_3way_th32`, and `s4_span_chr1_f0`. Node packing, twin calling, truth sweeps, and certification add `s4_jobs_per_node_2x4c_n3`, `s4_multimodal_and_cram_twin`, `s4_tier3_truth_and_qual_sweep`, and `evidence_certified`:
```bash
# Whole-exome scaling across 1, 2, 4, 8, 16, 32 threads on SEQC2 HCC1395 (s4_scale_exome_3way_th1..th32):
for TH in 1 2 4 8 16 32; do
  /usr/bin/time -v vardictrust -G GRCh38.fa -f {{m:f_std}} -N HCC1395 \
    -b HCC1395.bam -th "${TH}" --fisher -z -c 1 -S 2 -E 3 -g 4 \
    seqc2_exome.bed > "seqc2_th${TH}.vcf"
done

# Chromosome 1 span-to-RSS invariance across 1M, 10M, 100M, 249M bp on SEQC2 HCC1395 (s4_span_chr1_3way_th8..th32):
for SPAN in 1000000 10000000 100000000 248956422; do
  /usr/bin/time -v vardictrust -G GRCh38.fa -f {{m:f_std}} -N HCC1395 \
    -b HCC1395.bam -th 32 -R "chr1:1-${SPAN}" > "chr1_${SPAN}.vcf"
done

# All-positions (-f {{m:f_zero}}) pileup stress on chr1 10 Mbp (s4_span_chr1_f0) and 2x4c node packing (s4_jobs_per_node_2x4c_n3):
/usr/bin/time -v vardictrust -G GRCh38.fa -f {{m:f_zero}} -N HCC1395 \
  -b HCC1395.bam -c 1 -S 2 -E 3 -g 4 -z --tile-size 10000000 -th 8 chr1_10m.bed > chr1_10m_f0.vcf
```

### 1.5 Multi-Regime Parameter Sweep: Comprehensive 87-Arm `.var` and `.vcf` Parity Sweep (`sweep_*`)

The `12` multi-regime sweep cells are `sweep_4targets_full`, `sweep_R_chr1_full`, `sweep_hg002_chr20_exome`, `sweep_multimodal_and_cram_twin`, `sweep_rna_hg002_52gb`, and `sweep_span_chr1_f0`. They continue with `sweep_tierp_13modes`, `sweep_tierp_SRR15006540`, `sweep_tierp_SRR8657348`, `sweep_tierp_somatic_76_86`, `sweep_ultradeep_mrd_stress`, and `sweep_wgs_mrd_matrix`. Together they validate `.var` and `.vcf` equivalence across `{{m:sweep_total_arms}}` comparative arms (`{{m:sweep_match_arms}}/{{m:sweep_total_arms}}` `MATCH`, `{{m:sweep_match_pct}}`, `Supplementary Table S2`):
```bash
# Ultra-deep 45000x ctDNA MRD stress (-f {{m:f_mrd_ud}} and -f {{m:f_zero}} with --fisher, sweep_ultradeep_mrd_stress):
vardictrust -G GRCh38.fa -f {{m:f_mrd_ud}} -N SAMPLE -b ultradeep_45000x.bam --fisher --emit-intermediate -c 1 -S 2 -E 3 -g 4 panel.bed > rust_ultradeep_f0005.var
# WGS & exome MRD matrix (-f {{m:f_mrd_wgs}} and -f {{m:f_zero}}, sweep_wgs_mrd_matrix):
vardictrust -G GRCh38.fa -f {{m:f_mrd_wgs}} -N HG005 -b hg005_300x.bam --fisher -c 1 -S 2 -E 3 -g 4 mrd_targets.bed > rust_hg005_300x_mrd.vcf
```

### 1.6 Domain 5: Full-Genome WGS (Unchunked Full Chromosomes vs. Pre-Chunked Callable Intervals), 10-Platform Chr20 Panel, and Supply Chain (`s5_*`)
Domain 5 comprises `7` cells (`s5_wgs_hg002_full_contigs_3way_th32`, `s5_wgs_hg002_full_giab_3way_th32`, `s5_wgs_hg008_full_contigs_3way_th32`, `s5_wgs_hg008_full_giab_3way_th32`, `s5_grch38_field_callers_truth`, `s5_cross_platform_short_read_chr20_panel`, and `s5_h4_maintenance_security_matrix`):
```bash
# Unchunked full chromosomes (chr1..chr22, s5_wgs_hg002_full_contigs_3way_th32 & s5_wgs_hg008_full_contigs_3way_th32):
timeout 10800 /usr/bin/time -v vardictrust -G GRCh38_GIABv3.fasta -f {{m:f_std}} -N HG002 \
  -b HG002_2x250_131GB.bam -th 32 --fisher -z -c 1 -S 2 -E 3 -g 4 grch38_22autosomes_full.bed > hg002_unchunked.vcf

timeout 10800 /usr/bin/time -v vardictrust -G GRCh38_GIABv3.fasta -f {{m:f_std}} -N "HG008-T|HG008-N" \
  -b "HG008-T_195x.bam|HG008-N_169x.bam" -th 32 -U --fisher -z -c 1 -S 2 -E 3 -g 4 grch38_22autosomes_full.bed > hg008_unchunked.vcf

# Pre-chunked <=50 kbp GIAB callable intervals (s5_wgs_hg002_full_giab_3way_th32 & s5_wgs_hg008_full_giab_3way_th32):
timeout 10800 /usr/bin/time -v vardictrust -G GRCh38_GIABv3.fasta -f {{m:f_std}} -N HG002 \
  -b HG002_2x250_131GB.bam -th 32 --fisher -z -c 1 -S 2 -E 3 -g 4 HG002_GRCh38_v421_50kb.bed > hg002_giab50kb.vcf

timeout 10800 /usr/bin/time -v vardictrust -G GRCh38_GIABv3.fasta -f {{m:f_std}} -N "HG008-T|HG008-N" \
  -b "HG008-T_195x.bam|HG008-N_169x.bam" -th 32 -U --fisher -z -c 1 -S 2 -E 3 -g 4 HG008_GRCh38_v0.3_50kb.bed > hg008_giab50kb.vcf
```

### 1.7 Domain 6: GA4GH v3.5 Stratification, GIAB v5.0q/CMRG/Mosaic, HG008 v0.4 11-Caller Matrix, and Low-VAF Titration (`s6_*`)
Domain 6 comprises `4` cells: `s6_ga4gh_v35_stratification_matrix`, `s6_hg002_v50q_cmrg_mosaic_eval`, `s6_hg008_modern_ml_and_commercial_callers`, and `s6_low_vaf_titration_truth_curve`. The caller-matrix cell includes the official NIST GIAB `Liss_lab` somatic callsets for `DRAGEN v4.2.4` [21], `DeepSomatic v1.6.0` [22], and `ClairS v0.4.1` [23]. It also includes `Lancet2 (NYGC)` [24], `Hartwig SAGE` [25], and `Ultima DeepVariant Somatic` [6] alongside local callsets:
```bash
# Controlled in silico tumor-purity titration (20%, 10%, 5%, 2%, 1% purity at -f {{m:f_titration}}, s6_low_vaf_titration_truth_curve):
for PURITY in 20 10 5 2 1; do
  vardictrust -G GRCh38_GIABv3.fasta -f {{m:f_titration}} -N "HG008_P${PURITY}|HG008-N" \
    -b "hg008_titration_p${PURITY}.bam|HG008-N.bam" -th 16 --fisher -z -c 1 -S 2 -E 3 -g 4 \
    hg008_slice.bed > "rust_titration_p${PURITY}.vcf"
done

# Next-gen GIAB v5.0q T2T-Q100, CMRG v1.00, and Mosaic v1.10 evaluation (s6_hg002_v50q_cmrg_mosaic_eval):
rtg vcfeval -b HG002_GRCh38_v5.0q_T2T.vcf.gz -e HG002_GRCh38_v5.0q_T2T.bed \
  -c hg002_unchunked.vcf.gz -t GRCh38.sdf -o eval_v50q_unchunked
```

### 1.8 Deterministic `v{{m:v110_study_version}}` Opt-In `--compat=off` & Clinical Workflow Preset Evaluation (`benchmarks/v110-compat-study/`)
The `{{m:v110_total_arms}}` deterministic validation domains (`Figure 9`, `Table 9`, `Supplementary Table S7`) are collected and verified by `paper/collect_v110_compat_metrics.py` (`--run` or offline `--verify`, pinned to `VarDictRust` `v{{m:v110_study_version}}`, source fingerprint `{{m:v110_study_fingerprint}}`, `rtg-tools` `v{{m:v110_rtg_version}}` [12], `bcftools` `v{{m:v110_bcftools_version}}`, `samtools` `v{{m:v110_samtools_version}}`, and `tabix` `v{{m:v110_tabix_version}}` [26, 60]).

All `{{m:v110_preset_count}}` clinical workflow presets (`##VarDictRustPreset=<PRESET>`) activate `--compat=off`, `0`-based BED coordinates (`-z`, seeding standard `BED4` columns `-c 1 -S 2 -E 3 -g 4` on `wgs`, `wes`, and `ctdna` so UCSC `BED8` files are never auto-hijacked into amplicon mode), and `--vcf-mapq {{m:preset_shared_mapq}}`:

- **`--preset wgs`:** Discovery `-f {{m:preset_wgs_freq}}`, `-r {{m:preset_wgs_min_reads}}`, `--vcf-af {{m:preset_wgs_vcf_af}}`, `--vcf-min-depth {{m:preset_wgs_min_dp}}`, `--vcf-min-vd {{m:preset_wgs_min_vd}}`, `--vcf-qmean {{m:preset_wgs_qmean}}`.
- **`--preset wes`:** Discovery `-f {{m:preset_wes_freq}}`, `-r {{m:preset_wes_min_reads}}`, `--vcf-af {{m:preset_wes_vcf_af}}`, `--vcf-min-depth {{m:preset_wes_min_dp}}`, `--vcf-min-vd {{m:preset_wes_min_vd}}`, `--vcf-qmean {{m:preset_wes_qmean}}`.
- **`--preset amplicon`:** Primer-edge `-a {{m:preset_amp_param}}` (pair with `-sp` / `--amplicon-single-primer` on single-primer extension assays), `-f {{m:preset_amp_freq}}`, `-r {{m:preset_amp_min_reads}}`, `--vcf-af {{m:preset_amp_vcf_af}}`, `--vcf-min-depth {{m:preset_amp_min_dp}}`, `--vcf-min-vd {{m:preset_amp_min_vd}}`, `--vcf-qmean {{m:preset_amp_qmean}}`.
- **`--preset ctdna`:** Liquid-biopsy discovery `-f {{m:preset_ctdna_freq}}`, `-r {{m:preset_ctdna_min_reads}}`, `--vcf-af {{m:preset_ctdna_vcf_af}}`, `--vcf-min-depth {{m:preset_ctdna_min_dp}}`, `--vcf-min-vd {{m:preset_ctdna_min_vd}}`, `--vcf-qmean {{m:preset_ctdna_qmean}}`.

Explicit CLI flags override any preset-seeded threshold (`--preset amplicon` requires an 8-column amplicon BED and rejects `-R` / `-i`; on non-preset runs, `-R` clears implicit `-a`, and on `wgs`/`wes`/`ctdna` `-R` resets implicit `-z` unless `-z` was passed explicitly). In paired tumor-normal VCF formatting (`var2vcf_paired.pl` parity), soft-filters on a tumor call (`q`, `d`, `v`, `Bias`, `MSI12`) are promoted to `PASS` when the matched normal satisfies `normal_clean` unless `--paired-strict` (`-M` in `var2vcf_paired.pl`) is supplied (`AMPBIAS` is always enforced outside `normal_clean`).

```bash
# Domain 1: Targeted VCF schema/canonicalization audit & bcftools norm --check-ref e across {{m:v110_arm1_callsets}} callsets ({{m:v110_arm1_bams}} BAMs):
vardictrust --compat=off -G GRCh38.d1.vd1.fa -b "HCC1395.bam|HCC1395BL.bam" -N "TUMOR|NORMAL" \
  -z -c 1 -S 2 -E 3 -g 4 -f {{m:v110_arm2_discovery_af}} --vcf-af {{m:v110_arm2_vcf_af}} \
  --fisher -th 4 --output seqc2_off.vcf slices.bed
bcftools norm --check-ref e -f GRCh38.d1.vd1.fa seqc2_off.vcf -o seqc2_norm.vcf

# Domain 2: Diploid SEQC2 HCC1395/HCC1395BL rtg vcfeval ({{m:v110_arm2_intervals}} intervals, {{m:v110_arm2_bp}} bp; no --squash-ploidy):
awk -F'\t' '/^#/ || (($8 ~ /STATUS=(Strong|Likely)Somatic/) && ($7 == "PASS" || $7 == "f0.30" || $7 == "PASS;f0.30" || $7 == "f0.30;PASS"))' \
  seqc2_off.vcf | bgzip -c > seqc2_off_somatic.vcf.gz && tabix -f -p vcf seqc2_off_somatic.vcf.gz
rtg RTG_MEM=4G RTG_JAVA_OPTS=-Dtalkback=false vcfeval -T 4 \
  -b seqc2_truth_diploid.vcf.gz -c seqc2_off_somatic.vcf.gz \
  -e seqc2_scoped_eval.bed -t GRCh38_scoped.sdf \
  --all-records --vcf-score-field=QUAL --sample=TUMOR,TUMOR -o vcfeval_off

# Domain 3 & Domain 4: Multi-allelic somatic continuation ({{m:v110_arm3_pairs}} pairs, {{m:v110_arm3_runs}} runs) & BRCA2 --adaptor chimera:
vardictrust --compat=off --vcf-all-alleles -G hg19.fa -b "Tumor.bam|Normal.bam" -R chr1:755917-756517 -f {{m:f_std}} -v > ma_off.vcf
vardictrust --compat=off --adaptor AGATCGGAAGAGCACACGTCTGAACTCCAGTCA,AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
  -G GRCh38.d1.vd1.fa -b adaptor_insertion.bam -R {{m:v110_arm4_chrom}}:32683877-32684023 -f {{m:f_std}} -q 25 -r 2 -UN -v > brca2_off.vcf

# Domain 5: Clinical workflow presets (wgs, wes, amplicon, ctdna) & wet-lab QIAseq V3 -sp [27]:
vardictrust --preset wgs -G GRCh38_GIABv3.fasta -b "HG008-T.bam|HG008-N.bam" -N "HG008_T|HG008_N" --fisher --output hg008_wgs.vcf.gz --csi -th 4 hg008_3col.bed
vardictrust --preset wes -G GRCh38.d1.vd1.fa -b "HCC1395.bam|HCC1395BL.bam" -N "HCC1395|HCC1395BL" --fisher --output seqc2_wes.vcf.gz --tbi -th 4 seqc2_ucsc.bed8
vardictrust --preset amplicon -sp -UN -G GRCh38.d1.vd1.fa -b SampleA_QGN1.bam --output qgn_sp.vcf.gz --tbi -th 4 qiaseq_spe_grch38.amp8.bed
vardictrust --preset ctdna -G GRCh38.d1.vd1.fa -b ctdna_0p5pct.bam -N CTDNA_0P5 --output ctdna.vcf.gz --tbi ctdna_locus_3col.bed

# Domain 6: Multi-BGZF-block --csi spanning-SV retrieval ({{m:v110_arm6_csi_pass}}/{{m:v110_arm6_csi_tot}} interior {{m:v110_arm6_csi_bin_bp}}-bp queries) & -p tiling:
vardictrust --compat=off --vcf-all-alleles -p -G hg19.fa -b span3_sv.bam -R chr20:46841200-46895000 \
  -f {{m:f_mrd_wgs}} --output span3_sv_pileup.vcf.gz --csi -th 4
tabix span3_sv_pileup.vcf.gz chr20:46858752-46858752
```

---

## 2. Supplementary Note 1: Analytical Derivation of JVM (`VarDictJava`) and `vardictcpp` Heap Retention (Unchunked Chromosomes vs. Pre-Chunked Callable Intervals)

In `VarDictJava` v1.8.3 (`CigarParser.java` and `VariationRealigner.java`), the pileup engine processes each BED region $[S, E]$ of length $L = E - S + 1$. It instantiates two region-wide heap structures before emitting any variant row:

1. A reference base map `Reference.referenceSequences` (`Map<Integer, Character>`) holding $O(L)$ boxed `java.lang.Integer` (`16` bytes) and `java.lang.Character` (`16` bytes) objects plus `HashMap$Node` headers (`32` bytes). That costs $\approx 64\text{–}96$ bytes per reference base ($\approx 16\text{–}24$ GiB for human `chr1` of length $L = {{m:s2_rchr1_bp}}$ bp per worker thread).

2. A position-indexed variation map `Map<Integer, VariationMap<String, Variation>> nonInsertionVariants` and `insertionVariants`. Each covered coordinate $p \in [S, E]$ allocates a `VariationMap` and one `Variation` object per observed allele. At sequencing depth $D$, the active heap footprint across $T$ worker threads scales as:
   $$\text{RSS}_{\text{Java / C++} }(L, T) = \Theta\!\left(\sum_{t=1}^{T} L_t \cdot (c_{\text{ref} } + c_{\text{var} } \cdot \bar{a}(D))\right)$$
   where $L_t$ is the region length assigned to thread $t$ and $\bar{a}(D)$ is the mean allele count per locus. When $L_t \le {{m:giab_arm_b_max_kbp}}$ kbp (pre-chunked intervals), garbage collection reclaims objects between intervals (`{{m:s5_hg002_giab_java_rss_gb}}` GB on HG002; `{{m:s5_hg008_giab_java_rss_gb}}` GB with timeout `rc=124` on HG008). When $L_t \in [50, 249]$ Mbp (unchunked chromosomes or `-R chr1:1-249250621`), live objects remain reachable until the chromosome finishes. That drives `VarDictJava` to `{{m:s2_rchr1_java200g_rss_gib}}` GiB on `chr1` and `>{{m:s5_hg002_contigs_java_rss_gb}}` GB (`rc=3` `OutOfMemoryError`) on multi-threaded full genomes (`Table 2`, `Table 5`). `vardictcpp` similarly retains per-region C++ hash tables across each interval. It consumes `{{m:s2_rchr1_cpp_rss_gib}}` GiB on `chr1`, `{{m:s5_hg002_contigs_cpp_rss_gb}}` GB on HG002 unchunked chromosomes, and `{{m:s5_hg008_contigs_cpp_rss_gb}}` GB (`rc=124` timeout) on HG008 unchunked chromosomes. An external script must pre-split the BED file (`CPP_CHUNK={{m:cpp_chunk_bp}}`) to avoid this.

`VarDictRust` leaves intervals $\le {{m:s1_tile_1m}}$ bp untiled. Any region $L > {{m:s1_tile_1m}}$ bp splits into tiles. Default width is $W = {{m:rust_default_tile_kbp}}$ kbp with halo $H = {{m:rust_halo_kbp}}$ kbp (`{{m:rust_splice_halo_kbp}}` kbp in `-i` splice mode; `Figure 2b`, `Figure 4d`). Memory is then bounded by:
$$\text{RSS}_{\text{VarDictRust} }(L, T) = O\!\left(T \cdot (W + 2H)\right) \perp L$$
Increasing $L$ by `250`× on chromosome 1 (`1` Mbp to `249` Mbp, `s4_span_chr1_3way_th8`..`th32`) changes `VarDictRust` RSS by `{{m:s4_span_th8_ratio_249m_10m}}`×–`{{m:s4_span_th32_ratio_249m_10m}}`× (`{{m:s4_span_th8_249m_rust_gib}}`–`{{m:s4_span_th32_249m_rust_gib}}` GiB), allowing unchunked full-genome calling in `{{m:s5_hg002_contigs_rust_rss_gb}}` GB (HG002) and `{{m:s5_hg008_contigs_rust_rss_gb}}` GB (HG008).

---

## 3. Supplementary Note 2: Twelve-Point Technical Audit of `vardictcpp` Divergences (`CPP-1` through `CPP-12`)

Across cells `s2_tierp_mode_parity_sweep`, `s5_h4_maintenance_security_matrix`, `s5_wgs_hg002_full_contigs_3way_th32`, and `s6_low_vaf_titration_truth_curve`, we cataloged 12 reproducibility and capability gaps in `{{m:cpp_version}}` (`Table 8`, `Supplementary Table S6`):

- **`CPP-1` (VCF Header & `INFO/END` Schema):** `vardictcpp` omits the `##INFO=<ID=END>` header definition and diverges from `var2vcf_valid.pl` / `var2vcf_paired.pl` VCF 4.2 schema formatting.

- **`CPP-2` (CRISPR (`-J`/`-j`) & Structural Variant Modes):** `vardictcpp` sets `--nosv` (`-U`) by default. It omits CRISPR cleavage-site (`-J`/`-j`) and structural variant (`StructuralVariantsProcessor`) assembly. That failed `1/13` modes in `s2_tierp_mode_parity_sweep` (`{{m:s2_modes_cpp_exact}}/{{m:s2_modes_total}}` exact).

- **`CPP-3` (Amplicon (`-a`) Output Format):** In amplicon primer-clipping mode (`-a {{m:amp_param}}`, `s1_ceiling_amplicon`), `vardictcpp` emits raw tab-separated `.var` text instead of VCF (`0` VCF lines), breaking downstream `bcftools` and `rtg vcfeval` consumers.

- **`CPP-4` (Concatenated CLI Flag Parsing):** Bundled single-character flags (e.g., `-z -c 1` combined or legacy `VarDictJava` bundled options) break `vardictcpp` CLI parsing. It exits with code `120`.

- **`CPP-5` (50 kbp Chunk Boundary Deduplication):** Without external BED splitting (`--chunk {{m:cpp_chunk_bp}}` / `CPP_CHUNK={{m:cpp_chunk_bp}}`), `vardictcpp` consumes `{{m:s2_rchr1_cpp_rss_gib}}` GiB on `chr1`. It consumes `{{m:s5_hg002_contigs_cpp_rss_gb}}` GB on HG002 unchunked chromosomes and `{{m:s5_hg008_contigs_cpp_rss_gb}}` GB (`rc=124` timeout) on HG008 unchunked chromosomes. When intervals are chunked, `vardictcpp` lacks boundary deduplication. It emits `+{{m:s5_hg002_contigs_cpp_excess}}` duplicate/shifted calls on HG002 unchunked chromosomes (`{{m:s5_hg002_contigs_cpp_vars}}` vs `{{m:s5_hg002_contigs_rust_vars}}`) and `+{{m:s5_hg002_giab_cpp_diff_vars}}` on pre-chunked intervals (`{{m:s5_hg002_giab_cpp_vars}}` vs `{{m:s5_hg002_giab_vars}}`).

- **`CPP-6` (Missing `##contig` Header Lines):** `vardictcpp` omits `##contig=<ID=...,length=...>` lines from VCF headers (`AstraZeneca-NGS/VarDictJava#320`). Strict VCF validators and `rtg vcfeval` header checks then warn or fail.

- **`CPP-7` (GRCh37 / b37 Chromosome Naming):** `vardictcpp` hardcodes `chr`-prefix assumptions in internal chromosome handling. That breaks or diverges on `b37` / `GRCh37` numeric contigs (`1`..`22`, `X`, `Y`, `MT`).

- **`CPP-8` (N-REF Rows Emitted in Native `-vcf`):** When `vardictcpp` queries the decoy `>chr20` N-stub in `GRCh37.fa`, it reads all `N`s and emits a variant call with `REF=N` at every covered position across the window, whereas `VarDictJava`'s `var2vcf` drops N-base rows.

- **`CPP-9` (MNP Phasing, Tie-Break & Somatic SV Drops):** `vardictcpp` diverges from `VarDictJava` on complex MNP phasing, realignment tie-breaking, and somatic variant retention. At `20%` tumor purity (`s6_low_vaf_titration_truth_curve`), `vardictcpp` drops somatic indel $F_1$ to `{{m:s6_tit_p20_vardictcpp_indel_f1}}` (recall `{{m:s6_tit_p20_vardictcpp_indel_r_pct}}`). SNV $F_1$ drops to `{{m:s6_tit_p20_vardictcpp_snv_f1}}` (recall `{{m:s6_tit_p20_vardictcpp_snv_r_pct}}`). `VarDictRust` matches `VarDictJava` instead (`Indel` $F_1 = {{m:s6_tit_p20_VarDictRust_indel_f1}}$, recall `{{m:s6_tit_p20_VarDictRust_indel_r_pct}}`; `SNV` $F_1 = {{m:s6_tit_p20_VarDictRust_snv_f1}}$, recall `{{m:s6_tit_p20_VarDictRust_snv_r_pct}}`).

- **`CPP-10` (`-DP`/`--DP` Parsed but Ignored):** Pinned `vardictcpp` accepts `-DP`/`--DP ERR` but still prints variants to stdout, so the stderr printer-redirect comparison reports a `CPP-MISMATCH` while `VarDictJava` and `VarDictRust` honor the flag.

- **`CPP-11` (BAM/CRAM Reference & Decode):** `vardictcpp` diverges on CRAM reference decoding (`-G ref.fa`). It requires dynamic linkage against external `libhts`, `libcurl`, `liblzma`, `libbz2`, and `libdeflate`. `VarDictRust` natively decodes BAM and CRAM in a `{{m:s5_h4_musl_mb}}` MiB zero-dependency static `musl` binary (`s4_multimodal_and_cram_twin`).

- **`CPP-12` (RNA-Seq Splice Mode, `-i` `.var` / `.splice.tsv`):** `vardictcpp` does not implement `-i` exon-junction splice-site accounting (`s3_rna_splice_parity_n3`, `{{m:s3_rna_bam_gib}}` GiB RNA-seq BAM, `{{m:s3_rna_splice_rows}}` records).

---

## 4. Supplementary Note 3: Biostatistical Methodology, Exact Clopper-Pearson Intervals, and `--compat=vardictjava|off` Governance

### 4.1 Exact Clopper-Pearson Binomial Confidence Intervals

For binary oracle-concordance (Tier-1 `.var` and Tier-2 `.vcf`) and completion rates, let $k$ be successes out of $n$ independent cells or arms. We compute exact two-sided $1 - \alpha = 95\%$ Clopper-Pearson binomial CIs $[p_{\text{lo} }, p_{\text{hi} }]$ via the inverse Beta distribution:

$$p_{\text{lo} } = \text{Beta}^{-1}\!\left(\frac{\alpha}{2};\, k,\, n - k + 1\right), \quad p_{\text{hi} } = \text{Beta}^{-1}\!\left(1 - \frac{\alpha}{2};\, k + 1,\, n - k\right)$$

with $p_{\text{lo} } = 0$ when $k = 0$ and $p_{\text{hi} } = 1$ when $k = n$:

- Complete `{{m:total_cells}}`-cell verification campaign (`{{m:total_cells}}/{{m:total_cells}}` exit `0`): `100%` (`95%` CI `{{m:cp95_60_60}}`)
- `13`-mode functional parity sweep (`{{m:s2_modes_rust_match}}/{{m:s2_modes_total}}`): `100%` (`95%` CI `{{m:cp95_13_13}}`)
- Extended coverage functional modalities (`{{m:s4_ext_cov_modalities}}`): `100%` (`95%` CI `{{m:cp95_17_17}}`)
- Multimodal clinical and edge-case slices (`{{m:s4_multimodal_slices}}`): `100%` (`95%` CI `{{m:cp95_18_18}}`)
- Cross-platform chr20 runs where `VarDictJava` completed (`{{m:s5_chr20_java_completed_runs}}/{{m:s5_chr20_java_completed_runs}}`): `100%` (`95%` CI `{{m:cp95_chr20_java_completed}}`)
- Cross-platform `-f {{m:f_zero}}` somatic noise-floor `STRICT-BYTES` sweep (`{{m:s5_f0_noise_floor_strict_match}}`): `100%` (`95%` CI `{{m:cp95_noise_18_18}}`)
- GA4GH `v3.5` `{{m:s6_ga4gh_cells}}`-cell stratification matrix (`{{m:s6_ga4gh_cells}}/{{m:s6_ga4gh_cells}}`): `100%` (`95%` CI `{{m:cp95_70_70}}`)
- Multi-regime parity sweep across `12` suites (`{{m:optc_match_arms}}/{{m:optc_total_arms}}`): `{{m:optc_match_pct}}%` (`95%` CI `{{m:cp95_optc_sweep}}`). Scope covers `{{m:optc_bed_arms}}` untiled $\le {{m:s1_tile_1m}}$ bp BED sub-arms plus `{{m:optc_single_win_arms}}` single-window `--tile-size` runs on `sweep_span_chr1_f0` (`{{m:sw_span_f0_rows}}` `.var` / `{{m:s4_span_f0_vars}}` `.vcf`) and `sweep_R_chr1_full` (`{{m:sw_rchr1_rows}}` `.var`; `Supplementary Table S2`)
- NIST Mosaic SNV `v1.10` sensitivity (`{{m:s6_mosaic_rust_tp}}/{{m:s6_mosaic_truth_total}}`): `{{m:s6_mosaic_rust_r_pct}}` (`95%` CI `{{m:cp95_84_85}}`)
- `v{{m:v110_study_version}}` diploid `SEQC2` subclonal somatic recall without `--squash-ploidy` (`Table 9`): unthresholded default `--compat=vardictjava` `{{m:v110_arm2_vj_tp}}/{{m:v110_arm2_truth_total}}` (`95%` CI `{{m:cp95_v110_seqc2_vj_r}}`) vs. opt-in `--compat=off` `{{m:v110_arm2_off_tp}}/{{m:v110_arm2_truth_total}}` (`95%` CI `{{m:cp95_v110_seqc2_off_r}}`), and optimal `QUAL` default `{{m:v110_arm2_vj_best_tp}}/{{m:v110_arm2_truth_total}}` (`95%` CI `{{m:cp95_v110_seqc2_vj_best_r}}`) vs. opt-in `--compat=off` `{{m:v110_arm2_off_best_tp}}/{{m:v110_arm2_truth_total}}` (`95%` CI `{{m:cp95_v110_seqc2_off_best_r}}`)
- `v{{m:v110_study_version}}` normalized high-confidence somatic truth recall (`Table 9` Domain 3): `SEQC2` `{{m:v110_arm3_seqc2_tp}}/{{m:v110_arm3_seqc2_truth}}` (`95%` CI `{{m:cp95_v110_arm3_seqc2_r}}`) and `GIAB HG008 v0.4` `{{m:v110_arm3_hg008_tp}}/{{m:v110_arm3_hg008_truth}}` (`95%` CI `{{m:cp95_v110_arm3_hg008_r}}`)
- `v{{m:v110_study_version}}` wet-lab `QIAseq V3` `-sp` `KnownPositives` recall [27] (`Table 9`): at `DP >= 50` (`SampleA_QGN1`), without `-sp` `{{m:v110_arm5_qia_dp50_nosp}}/{{m:v110_arm5_qia_dp50_tot}}` (`95%` CI `{{m:cp95_v110_qiaseq_dp50_nosp}}`) vs. with `-sp` `{{m:v110_arm5_qia_dp50_sp}}/{{m:v110_arm5_qia_dp50_tot}}` (`95%` CI `{{m:cp95_v110_qiaseq_kp}}`), and across unmasked full-panel inserts without `-sp` `{{m:v110_arm5_qia_panel_nosp}}/{{m:v110_arm5_qia_panel_tot}}` (`95%` CI `{{m:cp95_v110_qiaseq_panel_nosp}}`) vs. with `-sp` `{{m:v110_arm5_qia_panel_sp}}/{{m:v110_arm5_qia_panel_tot}}` (`95%` CI `{{m:cp95_v110_qiaseq_panel_sp}}`; Clopper-Pearson intervals are restricted strictly to independent biological truth-set variant denominators rather than correlated per-callset VCF schema rows)

### 4.2 Non-Parametric Runtime and Memory Hypothesis Testing

Across the $N = 12$ AML sample-by-thread cells (`s2_tierp_v2_*`, pairing `6` AML cohorts across `1` and `8` threads, `n = 3` technical replicates each), we report the mean and min–max replicate range (`Supplementary Table S3`). Comparing `VarDictRust` against `VarDictJava` across $N = 12$ gives two-sided Mann-Whitney $U = {{m:s2_tierp_mwu_wall_u}}$ ($p = {{m:s2_tierp_mwu_wall_p}}$) for wall time and $U = {{m:s2_tierp_mwu_rss_u}}$ ($p = {{m:s2_tierp_mwu_rss_p}}$) for peak RSS. A two-sided exact paired sign-flip permutation test gives $p = 2 \times 2^{-12} = {{m:s2_tierp_sign_perm_p_twosided}}$ ($2^{-{{m:s2_tierp_sign_perm_exp_twosided}}}$; one-sided $2^{-12} = {{m:s2_tierp_sign_perm_p}}$).

### 4.3 Release Governance: Default Parity Consolidation (`v{{m:version}}` to `v{{m:current_release_version}}`) Versus `v{{m:v110_study_version}}` Opt-In `--compat=off`
All default invocations (`--compat=vardictjava` / `--parity`) from the `v{{m:version}}` cloud benchmark baseline through certified release `v{{m:certified_release_version}}` (engine fingerprint `{{m:current_release_fingerprint}}`, performance fingerprint `{{m:current_perf_fingerprint}}`, `{{m:release_workspace_test_count}}` certified Cargo workspace tests / `{{m:release_core_lib_test_count}}` core library unit tests, with all committed `benchmarks/evidence/*.json` manifests refreshed via live `harness/recertify.sh`) enforce strict `VarDictJava v1.8.3` parity on valid inputs for drop-in clinical sequencing and portable `nf-core/sarek` pipelines [2, 9]. Certified `VarDictRust` `v{{m:certified_release_version}}` exposes `{{m:cli_flag_count}}` CLI flags across `{{m:cli_group_count}}` functional groups and consolidates the native `{{m:v110_var2vcf_flags}}` `var2vcf` post-filters, `--vcf-all-alleles` / `--all-alleles`, fixed and sample-adaptive `12`-channel `NetAsym` MAP EM `--orientation-bias` `F1R2`/`F2R1` filtering [8, 32–36], `--amplicon-single-primer` / `-sp` [27], `--hotspot` `Policy B` dual-assembly somatic hotspot rescue [47–54, 59], `--noise-model` polymer-stutter filtering [37], `--methylation` cis-CpG annotation, `--sv` opt-in structural-variant discovery (alignment-free *k*-mer jump indexing [64], localized de Bruijn graph assembly [24], wavefront gap-affine alignment [65, 66], and partial-order consensus [67]), `6` `--preset` profiles across `wgs`, `wes`, `amplicon`, `ctdna`, `hifi` [38], and `ont` [39] stamping `##VarDictRustPreset=<PRESET>`, `{{m:certified_compat_switches}}`-switch opt-in `--compat=off` paired with series pins `--compat=v1.1` (immutable `v1.1.0`), `--compat=v1.2` (immutable `v1.2.1`), and `--compat=v1.3` (`v1.3` series latest), undecoded BAM record pre-filtering (`BamPreFilter` [55, 56]), 8-byte ASCII SWAR overhang comparison (`find_mm5`/`find_mm3` [58]), multithreaded BGZF `--output`, `--tbi`/`--csi` indexing with `{{m:v110_arm6_csi_bin_kbp}}` kbp linear-window `loffset` propagation for spanning SVs across BGZF blocks (`clintval/vartovcf#161`), OpenJDK 8 `TreeNode` Red-Black treeification in `JavaHashMap`, cleanroom Loader saddlepoint binomial/hypergeometric evaluation [31], `{{m:vcf_spill_cap_mib}}` MiB `SpillableVcfAccumulator` VCF disk spilling, singleflight CRAM container caching (`{{m:cram_container_cap_mib}}` MiB per container across a `{{m:cram_total_cache_mib}}` MiB `{{m:cram_cache_shards}}`-shard LRU cache) plus a `{{m:fasta_cache_cap_mib}}` MiB shared FASTA reference cache, two-slot `CRAM_META_TLS` and `SeekWindowReader` validation, pre-validated `.bai`/`.csi` index bounds (`{{m:max_bai_cap_mib}}`/`{{m:max_csi_cap_mib}}` MiB), `{{m:harness_self_test_count}}` harness diagnostic self-tests, and in-process `cargo-fuzz` targets without altering default valid-input variant calls. Under our two-tier verification policy, intermediate PRs between release cuts are gated by the Tier A pre-PR check (`harness/pr_check.sh`, `--no-record`) and the local public-data omnibus verifier (`harness/verify_public_data.py`), while every release cut runs full live recertification (`harness/recertify.sh`) to refresh all committed `benchmarks/evidence/*.json` receipts to the release fingerprint (`{{m:current_release_fingerprint}}` for `v{{m:certified_release_version}}`). Under opt-in `--compat=off` (`##VarDictRustCompat=off`, paired with series pins `--compat=v1.1` [immutable `v1.1.0`], `--compat=v1.2` [immutable `v1.2.1`], and `--compat=v1.3` [`v1.3` series latest], zero per-bug `--fix` CLI flag sprawl), `VarDictRust` `v{{m:v110_study_version}}` activates the `{{m:v110_compat_switches}}` `CompatProfile` switches cataloged in declaration order with their upstream lineage and associated study domains in `Supplementary Table S7` (`Table 9`, `Figure 9`; switch-isolated behavioral assertions enforced by the Cargo workspace test suite), expanded to `{{m:certified_compat_switches}}` switches in certified `v{{m:certified_release_version}}` (`AstraZeneca-NGS/VarDictJava#267` IUPAC ambiguity reduction [57], `AstraZeneca-NGS/VarDictJava#264` 5' left-alignment [28], `AstraZeneca-NGS/VarDictJava#363` unspanned large-insertion stitch guards, `AstraZeneca-NGS/VarDictJava#239` overlapping-mate strand balancing, `clintval/vartovcf#191` split-allele somatic reconciliation, `clintval/vartovcf#160` right-fold and cis-haplotype MNV accounting, `palakpsheth/VarDictRust#96` `fgumi`/`fgbio`, `DRAGEN` [21], and `UMI-tools` [46] `consensus_bam_compat` [44, 45], `continuous_pstd_qstd` parallel Welford sample standard deviations [29, 30], `sv_downstream_vcf_interop` VCFv4.2/v4.3 SV interop [26, 43], `tile_span_100k` `{{m:compat_untiled_kbp}}` kbp dynamic-halo auto-tiling, `consensus_n_exempt_with_include_n`, `complex_non_conflicting_ref_depth`, `pileup_left_align_sort_and_seam`, `cigar_rescue_anchored_dual_sclip`, `cigar_mnv_no_plus5_qcliff`, and `somatic_is_noise_indel_strong`, alongside `minimap2 --eqx` [40] and `HP:i`/`PS:i` phasing [41, 42]), while raw UMI collapsing, full-read gap-affine mapping, and VNTR motif genotyping stay permanently delegated to external tools, specification-gated `AstraZeneca-NGS/VarDictJava#62` over-filtering and promoting `--compat=off` to default remain slated for `v2.0`, and parity-restoring fixes (`splice-tile-ownership`, `mate-window-ownership`, `raw-af-filter-token`, `csi-linear-loffset-spanning-sv`) ship as verified defaults.

---

## 5. Supplementary Tables (`Supplementary Table S1` – `Supplementary Table S7`) and Complete 60-Cell Verification Ledger

{{table:supp_table1}}

---

{{table:supp_table2}}

---

{{table:supp_table3}}

---

{{table:supp_table4}}

---

{{table:supp_table5}}

---

{{table:supp_table6}}

---

{{table:supp_table7}}

---

## 6. References

1. Lai Z, Markovets A, Ahdesmäki M, Chapman B, Hofmann O, McEwen R, et al. VarDict: a novel and versatile variant caller for next-generation sequencing in cancer research. *Nucleic Acids Res.* 2016;44(11):e108. doi:10.1093/nar/gkw227.
2. Koboldt DC. Best practices for variant calling in clinical sequencing. *Genome Med.* 2020;12(1):91. doi:10.1186/s13073-020-00791-w.
3. Garrison E, Marth G. Haplotype-based variant detection from short-read sequencing. *arXiv* [Preprint]. 2012;arXiv:1207.3907.
4. Kim S, Scheffler K, Halpern AL, Bekritsky MA, Noh E, Källberg M, et al. Strelka2: fast and accurate calling of germline and somatic variants. *Nat Methods.* 2018;15(8):591–4. doi:10.1038/s41592-018-0051-x.
5. Cooke DP, Wedge DC, Lunter G. A unified haplotype-based method for accurate and comprehensive variant calling. *Nat Biotechnol.* 2021;39(7):885–92. doi:10.1038/s41587-021-00861-3.
6. Poplin R, Chang PC, Alexander D, Schwartz S, Colthurst T, Ku A, et al. A universal SNP and small-indel variant caller using deep neural networks. *Nat Biotechnol.* 2018;36(10):983–7. doi:10.1038/nbt.4235.
7. Wilm A, Aw PPK, Bertrand D, Yeo GHT, Ong SH, Wong CH, et al. LoFreq: a sequence-quality aware, ultra-sensitive variant caller for uncovering cell-population heterogeneity from high-throughput sequencing datasets. *Nucleic Acids Res.* 2012;40(22):11189–201. doi:10.1093/nar/gks918.
8. Benjamin D, Sato T, Cibulskis K, Getz G, Stewart C, Lichtenstein L. Calling somatic SNVs and indels with Mutect2. *bioRxiv* [Preprint]. 2019;doi:10.1101/861054.
9. Garcia M, Juhos S, Larsson M, Olason PI, Martin M, Eisfeldt J, et al. Sarek: a portable workflow for whole-genome sequencing analysis of germline and somatic variants. *F1000Research.* 2020;9:63. doi:10.12688/f1000research.16665.2.
10. Fang LT, Zhu B, Zhao Y, Chen W, Yang Z, Kerrigan L, et al. Establishing community reference samples, data and call sets for benchmarking cancer mutation detection using whole-genome sequencing. *Nat Biotechnol.* 2021;39(9):1151–60. doi:10.1038/s41587-021-00993-6.
11. Wolff J. vardictcpp: a C++ reimplementation of VarDict variant caller. *GigaByte.* 2026. doi:10.46471/gigabyte.194.
12. Cleary JG, Braithwaite R, Gaastra K, Hilbush BS, Inglis S, Irvine SA, et al. Comparing variant call files for performance benchmarking of next-generation sequencing variant calling pipelines. *bioRxiv* [Preprint]. 2015;doi:10.1101/023754.
13. Wagner J, Olson ND, Harris L, Khan Z, Farek J, Mahmoud M, et al. Benchmarking challenging small variants with linked and long reads. *Cell Genomics.* 2022;2(5):100128. doi:10.1016/j.xgen.2022.100128.
14. Rhie A, Nurk S, Cechova M, Hoyt SJ, Taylor DJ, Altemose N, et al. The complete sequence of a human Y chromosome. *Nature.* 2023;621(7978):344–54. doi:10.1038/s41586-023-06457-y.
15. Wagner J, Olson ND, Harris L, McDaniel J, Cheng H, Fungtammasan A, et al. Curated variation benchmarks for challenging medically relevant autosomal genes. *Nat Biotechnol.* 2022;40(5):672–80. doi:10.1038/s41587-021-01158-1.
16. Nurk S, Koren S, Rhie A, Rautiainen M, Bzikadze AV, Mikheenko A, et al. The complete sequence of a human genome. *Science.* 2022;376(6588):44–53. doi:10.1126/science.abj6987.
17. Krusche P, Trigg L, Boutros PC, Mason CE, De La Vega FM, Moore BL, et al. Best practices for benchmarking germline small-variant calls in human genomes. *Nat Biotechnol.* 2019;37(5):555–60. doi:10.1038/s41587-019-0054-x.
18. Zook JM, Catoe D, McDaniel J, Vang L, Spies N, Sidow A, et al. Extensive sequencing of seven human genomes to characterize benchmark reference materials. *Sci Data.* 2016;3:160025. doi:10.1038/sdata.2016.25.
19. McDaniel JH, Patel V, Olson ND, He HJ, He Z, Cole KD, et al. Development and extensive sequencing of a broadly-consented Genome in a Bottle matched tumor-normal pair. *Sci Data.* 2025;12(1):1195. doi:10.1038/s41597-025-05438-2.
20. Daniels CA, Abdulkadir AA, Cleveland MH, McDaniel JH, Jáspez D, Rubio-Rodríguez LA, et al. Characterization of subclonal variants in HG002 Genome in a Bottle reference material as a resource for benchmarking variant callers. *Cell Genomics.* 2026;6(4):101104. doi:10.1016/j.xgen.2025.101104.
21. Behera S, Catreux S, Rossi M, Truong S, Huang Z, Ruehle M, et al. Comprehensive genome analysis and variant detection at scale using DRAGEN. *Nat Biotechnol.* 2025;43(7):1177–91. doi:10.1038/s41587-024-02382-1.
22. Park J, Cook DE, Chang PC, Kolesnikov A, Brambrink L, Mier JC, et al. Accurate somatic small variant discovery for multiple sequencing technologies with DeepSomatic. *Nat Biotechnol.* 2026;44(9):1569–78. doi:10.1038/s41587-025-02839-x.
23. Zheng Z, Chen L, Su J, Yu X, He M, Lee Y-L, et al. ClairS: a deep-learning method for long-read tumor–normal pair somatic small variant calling. *Nat Methods.* 2026;23(8):1507–20. doi:10.1038/s41592-026-03152-4.
24. Narzisi G, Corvelo A, Arora K, Bergmann EA, Shah M, Musunuri R, et al. Genome-wide somatic variant calling using localized colored de Bruijn graphs. *Commun Biol.* 2018;1:20. doi:10.1038/s42003-018-0023-9.
25. Hartwig Medical Foundation. SAGE somatic variant caller. HMFTools. https://github.com/hartwigmedical/hmftools/tree/master/sage.
26. Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, et al. Twelve years of SAMtools and BCFtools. *GigaScience.* 2021;10(2):giab008. doi:10.1093/gigascience/giab008.
27. Gong B, Kusko R, Jones W, Tong W, Xu J. Ultra-deep multi-oncopanel sequencing of benchmarking samples with a wide range of variant allele frequencies. *Sci Data.* 2022;9(1):288. doi:10.1038/s41597-022-01359-6.
28. Tan A, Abecasis GR, Kang HM. Unified representation of genetic variants. *Bioinformatics.* 2015;31(13):2202–4. doi:10.1093/bioinformatics/btv112.
29. Welford BP. Note on a method for calculating corrected sums of squares and products. *Technometrics.* 1962;4(3):419–20. doi:10.1080/00401706.1962.10490022.
30. Chan TF, Golub GH, LeVeque RJ. Algorithms for computing the sample variance: analysis and recommendations. *Am Stat.* 1983;37(3):242–7. doi:10.1080/00031305.1983.10483115.
31. Loader C. Fast and accurate computation of binomial probabilities. Murray Hill (NJ): Bell Laboratories; 2000.
32. Costello M, Pugh TJ, Fennell TJ, Stewart C, Lichtenstein L, Meldrim JC, et al. Discovery and characterization of artifactual mutations in deep coverage targeted capture sequencing data due to oxidative DNA damage during sample preparation. *Nucleic Acids Res.* 2013;41(6):e67. doi:10.1093/nar/gks1443.
33. Chen L, Liu P, Evans TC Jr, Ettwiller LM. DNA damage is a pervasive cause of sequencing errors, directly confounding variant identification. *Science.* 2017;355(6326):752–6. doi:10.1126/science.aai8690.
34. Alexandrov LB, Kim J, Haradhvala NJ, Huang MN, Tian Ng AW, Wu Y, et al. The repertoire of mutational signatures in human cancer. *Nature.* 2020;578(7793):94–101. doi:10.1038/s41586-020-1943-3.
35. Xiao W, Ren L, Chen Z, Fang LT, Zhao Y, Lack J, et al. Toward best practice in cancer mutation detection with whole-genome and whole-exome sequencing. *Nat Biotechnol.* 2021;39(9):1141–50. doi:10.1038/s41587-021-00994-5.
36. Zhang Y, Blomquist TM, Kusko R, Stetson D, Zhang Z, Yin L, et al. Deep oncopanel sequencing reveals within block position-dependent quality degradation in FFPE processed samples. *Genome Biol.* 2022;23:141. doi:10.1186/s13059-022-02709-8.
37. Prentice RL. Binary regression using an extended beta-binomial distribution, with discussion of correlation induced by covariate measurement errors. *J Am Stat Assoc.* 1986;81(394):321–7. doi:10.1080/01621459.1986.10478275.
38. Wenger AM, Peluso P, Rowell WJ, Chang PC, Hall RJ, Concepcion GT, et al. Accurate circular consensus long-read sequencing improves variant detection and assembly of a human genome. *Nat Biotechnol.* 2019;37(10):1155–62. doi:10.1038/s41587-019-0217-9.
39. Sereika M, Kirkegaard RH, Karst SM, Michaelsen TY, Sørensen EA, Wollenberg RD, et al. Oxford Nanopore R10.4 long-read sequencing enables the generation of near-finished bacterial genomes from pure cultures and metagenomes without short-read or reference polishing. *Nat Methods.* 2022;19(7):823–6. doi:10.1038/s41592-022-01539-7.
40. Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics.* 2018;34(18):3094–100. doi:10.1093/bioinformatics/bty191.
41. Martin M, Patterson M, Garg S, Fischer SO, Pisanti N, Klau GW, et al. WhatsHap: fast and accurate read-based phasing. *bioRxiv* [Preprint]. 2016;doi:10.1101/085050.
42. Holt JM, Saunders CT, Rowell WJ, Kronenberg Z, Wenger AM, Eberle MA. HiPhase: jointly phasing small, structural, and tandem repeat variants from HiFi sequencing. *Bioinformatics.* 2024;40(2):btae042. doi:10.1093/bioinformatics/btae042.
43. English AC, Menon VK, Gibbs RA, Metcalf GA, Sedlazeck FJ. Truvari: refined structural variant comparison preserves allelic diversity. *Genome Biol.* 2022;23:271. doi:10.1186/s13059-022-02840-6.
44. Schmitt MW, Kennedy SR, Salk JJ, Fox EJ, Hiatt JB, Loeb LA. Detection of ultra-rare mutations by next-generation sequencing. *Proc Natl Acad Sci U S A.* 2012;109(36):14508–13. doi:10.1073/pnas.1208715109.
45. Nachmanson D, Lian S, Schmidt EK, Hipp MJ, Baker KT, Zhang Y, et al. Targeted genome fragmentation with CRISPR/Cas9 enables fast and efficient enrichment of small genomic regions and ultra-accurate sequencing with low DNA input (CRISPR-DS). *Genome Res.* 2018;28(10):1589–99. doi:10.1101/gr.235291.118.
46. Smith T, Heger A, Sudbery I. UMI-tools: modeling sequencing errors in Unique Molecular Identifiers to improve quantification accuracy. *Genome Res.* 2017;27(3):491–9. doi:10.1101/gr.209601.116.
47. Chang MT, Asthana S, Gao SP, Lee BH, Chapman JS, Kandoth C, et al. Identifying recurrent mutations in cancer reveals widespread lineage diversity and mutational specificity. *Nat Biotechnol.* 2016;34(2):155–63. doi:10.1038/nbt.3391.
48. Chang MT, Bhattarai TS, Schram AM, Bielski CM, Donoghue MTA, Jonsson P, et al. Accelerating discovery of functional mutant alleles in cancer. *Cancer Discov.* 2018;8(2):174–83. doi:10.1158/2159-8290.CD-17-0321.
49. Gao J, Chang MT, Johnsen HC, Gao SP, Sylvester BE, Sumer SO, et al. 3D clusters of somatic mutations in cancer reveal numerous rare mutations as functional targets. *Genome Med.* 2017;9:4. doi:10.1186/s13073-016-0393-x.
50. Griffith M, Spies NC, Krysiak K, McMichael JF, Coffman AC, Danos AM, et al. CIViC is a community knowledgebase for expert crowdsourcing the clinical interpretation of variants in cancer. *Nat Genet.* 2017;49(2):170–4. doi:10.1038/ng.3774.
51. Landrum MJ, Chitipiralla S, Brown GR, Chen C, Gu B, Hart J, et al. ClinVar: improvements to accessing data. *Nucleic Acids Res.* 2020;48(D1):D835–44. doi:10.1093/nar/gkz972.
52. Ainscough BJ, Griffith M, Coffman AC, Wagner AH, Kunisaki J, Choudhary MNK, et al. DoCM: a database of curated mutations in cancer. *Nat Methods.* 2016;13(10):806–7. doi:10.1038/nmeth.4000.
53. Jaiswal S, Fontanillas P, Flannick J, Manning A, Grauman PV, Mar BG, et al. Age-related clonal hematopoiesis associated with adverse outcomes. *N Engl J Med.* 2014;371(26):2488–98. doi:10.1056/NEJMoa1408617.
54. Bick AG, Weinstock JS, Nandakumar SK, Fulco CP, Bao EL, Zekavat SM, et al. Inherited causes of clonal haematopoiesis in {{m:bick_wgs_cohort_n}} whole genomes. *Nature.* 2020;586(7831):763–8. doi:10.1038/s41586-020-2819-2.
55. Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, et al. The Sequence Alignment/Map format and SAMtools. *Bioinformatics.* 2009;25(16):2078–9. doi:10.1093/bioinformatics/btp352.
56. Zare Jousheghani Z, Singh NP, Patro R. Oarfish: enhanced probabilistic modeling leads to improved accuracy in long read transcriptome quantification. *Bioinformatics.* 2025;41(Suppl 1):i304–13. doi:10.1093/bioinformatics/btaf240.
57. Cornish-Bowden A. Nomenclature for incompletely specified bases in nucleic acid sequences: recommendations 1984. *Nucleic Acids Res.* 1985;13(9):3021–30. doi:10.1093/nar/13.9.3021.
58. Warren HS Jr. *Hacker's Delight.* 2nd ed. Upper Saddle River (NJ): Addison-Wesley Professional; 2012.
59. Vlasschaert C, Mack T, Heimlich JB, Niroula A, Uddin MM, Weinstock JS, et al. A practical approach to curate clonal hematopoiesis of indeterminate potential in human genetic datasets. *Blood.* 2023;141(18):2214–23. doi:10.1182/blood.2022018825.
60. Bonfield JK, Marshall J, Danecek P, Li H, Ohan V, Whitwham A, et al. HTSlib: C library for reading/writing high-throughput sequencing data. *GigaScience.* 2021;10(2):giab007. doi:10.1093/gigascience/giab007.
61. Almogy G, Pratt M, Oberstrass F, Lee L, Mazur D, Beckett N, et al. Cost-efficient whole genome-sequencing using novel mostly natural sequencing-by-synthesis chemistry and open fluidics platform. *bioRxiv* [Preprint]. 2022;doi:10.1101/2022.05.29.493900.
62. Hansen NF, Dwarshuis N, Ji HJ, Rhie A, Loucks H, Logsdon GA, et al. A complete diploid human genome benchmark for personalized genomics. *Cell.* 2026;189(16):4857–75.e31. doi:10.1016/j.cell.2026.06.016.
63. Dwarshuis N, Kalra D, McDaniel J, Sanio P, Alvarez Jerez P, Jadhav B, et al. The GIAB genomic stratifications resource for human reference genomes. *Nat Commun.* 2024;15(1):9029. doi:10.1038/s41467-024-53260-y.
64. Boudry A, Darmon S, Duployez N, Figeac M, Geffroy S, Bucci M, et al. Frugal alignment-free identification of FLT3-internal tandem duplications with FiLT3r. *BMC Bioinformatics.* 2022;23(1):448. doi:10.1186/s12859-022-04983-6.
65. Marco-Sola S, Moure JC, Moreto M, Espinosa A. Fast gap-affine pairwise alignment using the wavefront algorithm. *Bioinformatics.* 2021;37(4):456–63. doi:10.1093/bioinformatics/btaa777.
66. Marco-Sola S, Eizenga JM, Guarracino A, Paten B, Garrison E, Moreto M. Optimal gap-affine alignment in *O*(*s*) space. *Bioinformatics.* 2023;39(2):btad074. doi:10.1093/bioinformatics/btad074.
67. Vaser R, Sović I, Nagarajan N, Šikić M. Fast and accurate de novo genome assembly from long uncorrected reads. *Genome Res.* 2017;27(5):737–46. doi:10.1101/gr.214270.116.
