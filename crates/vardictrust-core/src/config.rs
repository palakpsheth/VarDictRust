//! Engine, var2vcf post-filter, and [`CompatProfile`] compatibility configuration.

/// Opt-in VCF post-filter numeric override carrying an optional normalized CLI token
/// (<= 64 ASCII bytes) so `##FILTER=<ID=...>` and record `FILTER` tags reproduce Perl
/// dualvar interpolation verbatim (e.g. `--vcf-qmean 20.0` -> `q20.0`, programmatic
/// `VcfThreshold::new(20.0)` -> `q20`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VcfThreshold<T> {
    pub value: T,
    pub raw: Option<String>,
}

impl<T> VcfThreshold<T> {
    #[inline]
    pub const fn new(value: T) -> Self {
        Self { value, raw: None }
    }

    #[inline]
    pub fn with_raw(value: T, raw: String) -> Self {
        Self {
            value,
            raw: Some(raw),
        }
    }
}

impl<T> From<T> for VcfThreshold<T> {
    #[inline]
    fn from(value: T) -> Self {
        Self::new(value)
    }
}

/// Per-sample amplicon concordance counts (`GDAMP`, `TLAMP`, `NCAMP`, `AMPFLAG`)
/// for single-sample and paired somatic amplicon VCF emission (`AstraZeneca-NGS/VarDictJava#378`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct AmpliconConcordance {
    pub gdamp: i32,
    pub tlamp: i32,
    pub ncamp: i32,
    pub ampflag: bool,
}

/// Compatibility profile selector modeled on `bwa-mem3`'s `--compat` target enum.
///
/// Default across `v1.x` is [`Self::VardictJava183`] (100% VarDictJava v1.8.3 / `var2vcf` parity).
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum CompatTarget {
    /// Exact VarDictJava v1.8.3 (`0886261`) + `var2vcf_*.pl` (`009e017`) output parity (`--compat=vardictjava`).
    #[default]
    VardictJava183,
    /// Immutable `v1.1.0` compatibility profile (`--compat=v1.1`): enables the exact 32 `v1.1.0` switches (`1..=32`) and stamps `##VarDictRustCompat=v1.1` in the VCF header.
    V1_1,
    /// Immutable `v1.2` series compatibility profile (`--compat=v1.2`): permanently freezes switches `1..=53` (`v1.2.1`, keeping `54..=68` disabled) and stamps `##VarDictRustCompat=v1.2` in the VCF header.
    V1_2,
    /// Immutable `v1.3` series compatibility profile (`--compat=v1.3`): permanently freezes switches `1..=57` (`v1.3.0`, keeping `58..=68` disabled) and stamps `##VarDictRustCompat=v1.3` in the VCF header.
    V1_3,
    /// Compatibility off (`--compat=off`): rolling alias for the latest [`CompatProfile`] (`1..=68`) and stamps `##VarDictRustCompat=off` in the VCF header.
    Off,
}

impl std::fmt::Display for CompatTarget {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::VardictJava183 => f.write_str("vardictjava"),
            Self::V1_1 => f.write_str("v1.1"),
            Self::V1_2 => f.write_str("v1.2"),
            Self::V1_3 => f.write_str("v1.3"),
            Self::Off => f.write_str("off"),
        }
    }
}

impl CompatTarget {
    /// Return the resolved [`CompatProfile`] for this target.
    #[inline]
    pub const fn profile(self) -> CompatProfile {
        match self {
            Self::VardictJava183 => COMPAT_VARDICTJAVA_1_8_3,
            Self::V1_1 => COMPAT_V1_1,
            Self::V1_2 => COMPAT_V1_2,
            Self::V1_3 => COMPAT_V1_3,
            Self::Off => COMPAT_OFF,
        }
    }
}

/// Resolved compatibility behavior switches (68 independent correctness, scale, SV/BND interop, amplicon, VCF schema, `--eqx`, consensus-BAM/CRAM, Wave-8 `Issue #160`, `Issues #188`/`#190`/`#199`, paired `pSTD`, `Issues #240`/`#246`, `Issue #231` Parts 1–2, `Issue #229` legacy SV rescan sink-guard, `Issue #232` homopolymer-stratified indel noise, `Issue #261` hybrid multi-platform, `Issue #185` Gate G pre-VCF soft-filter audit, and `Issue #233` Part 2 RC deamination coupling flags) derived from [`CompatTarget`].
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct CompatProfile {
    pub target: CompatTarget,
    /// `#116`: Bijective VCF 4.2 percent-encoding on `INFO/SAMPLE=...` (`%`, `;`, `=`, `,`, whitespace/control, `""` -> `-`, `-` -> `%2D`, `.` -> `%2E`).
    pub sanitize_sample_info: bool,
    /// `#342`: Normalize `<dup-N>` (`mlen < 100`) to `<DUP>` with non-negative `i64` span (including `-L <= 100`) and unify homozygous `genotype1` `<DUP>` span (`2 * SVFLANK + dup_val`, `ToVarsBuilder.java:619` vs `:700`).
    pub standard_dup_symbolic_alt: bool,
    /// `#292`: Shift 3'-moved (`-3`) deletion/insertion `REF`/`ALT` alleles to match shifted coordinates.
    pub shift3_3prime_alleles: bool,
    /// `#369`: Restrict emitted variants to merged requested target intervals (`start_pos >= 1`).
    pub strict_region_bounds: bool,
    /// `UB-1`/`UB-2`: Suppress `-p` pileup `<R,R>`/`N/N` zero-depth sentinel rows in Simple and Amplicon modes.
    pub suppress_pileup_sentinels: bool,
    /// Populate `DUPRATE` from live `u64` `RecordPreprocessor` duplicate/total read counts instead of `0`.
    pub live_duprate: bool,
    /// Preserve both unprefixed and `chr`-prefixed sex/mito contigs (`X`+`chrX`, `Y`+`chrY`, `MT`+`chrM`) in VCF output.
    pub preserve_mixed_sex_contigs: bool,
    /// `PR #402`: Absorb negative trailing `M` (`rm < 0`) into `rdoff_corr` during homopolymer multi-indel merges in `CigarModifier` (returning `Err(JavaThrows)` immediately if `rdoff_corr <= 0`).
    pub cigar_homopolymer_merge: bool,
    /// `eqx-read-length`: Treat `CigarKind::SequenceMatch` (`=`) and `CigarKind::SequenceMismatch` (`X`) equivalently to `CigarKind::Match` (`M`) across read-length, coalescing, realignment, dedup, and prescan paths.
    pub eqx_cigar_read_length: bool,
    /// `UB-5`: Preserve single-sample symbolic SVs (`<DUP>`, `<INV>`, `<DEL>`) with `spanpairs > 0` when `splitreads == 0` unless `--min-splitreads` was explicitly overridden.
    pub preserve_discordant_svs: bool,
    /// `UB-6`: Pass pre-decrement cluster end `mark_pe` to `mark_dup_sv` in `svfdup` when `tbp != 0 && tbp < pe`.
    pub mark_dup_sv_inclusive_end: bool,
    /// `sv-lazy-mate-pileup`: Gate `find_inv_sub_paths` mate-window loads on local soft-clip presence (`>= 12 bp`) and defer `partial_pipeline_paths` until `find_match_rev` + gap validation succeed (`sv.rs` `find_inv_sub_paths` / `StructuralVariantsProcessor.java:627-628`).
    pub sv_lazy_mate_pileup: bool,
    /// `rounding-underflow-tie`: Bypass OpenJDK `DecimalFormat` `DigitList` underflow truncation (`±5e-{4,5,6,9}`) so exact binary IEEE-754 `f64` values round to `±10^-d`.
    pub exact_binary_half_even: bool,
    /// #92 / #386 / #400 / VarDict #113: Enforce VD <= DP, AF <= 1.0, ADJAF <= 1.0, and HICNT <= HICOV (HIAF <= 1.0) across all variant types.
    pub reconcile_vd_dp: bool,
    /// UB-3 (#282) / #34 PB-1: Iterate variant and post-processing position maps in ascending genomic coordinate order instead of JavaHashMap bucket order.
    pub coordinate_sorted_vars: bool,
    /// #34 PB-2 (VariationRealigner.java:2006-2042, :2016-2024): Omit Java's out-of-bounds while-loop sentinel +1 mismatch and +1 length increment when rem5 < rem3 in find_35_match.
    pub exact_35_overlap: bool,
    /// #34 PB-4 (VariationRealigner.java:2056-2065): Match exact deletion CIGAR operator length (len == dlen) in no_passing_reads instead of Java's getCigarString().contains(dlen + "D") suffix match.
    pub exact_cigar_dlen_match: bool,
    /// `joachimwolff/VarDictJava#4`, `clintval/vartovcf#139`, `clintval/vartovcf#149` (`SomaticPostProcessModule.java:156-226`): Continue evaluating subsequent candidate alleles at a multi-allelic locus when an earlier candidate fails `is_good_var`.
    pub somatic_continue_after_bad_var: bool,
    /// `AstraZeneca-NGS/VarDictJava#240`, `AstraZeneca-NGS/VarDictJava#241`, `AstraZeneca-NGS/VarDict#119` (`VariationUtils.java:136-146`): Pass directional `5`/`3` soft-clip orientation across all consensus assembly sites and thread `AdaptorSet` through `adjust_mnp` and `adj_snv`.
    pub adaptor_all_consensus_dirs: bool,
    /// `AstraZeneca-NGS/VarDictJava#398`, `AstraZeneca-NGS/VarDictJava#225`, `AstraZeneca-NGS/VarDictJava#229`, `AstraZeneca-NGS/VarDict#111`, `clintval/vartovcf#107`, `clintval/vartovcf#192` (VCFv4.2 §1.4.5/§5.4): Emit canonical 1-bp-upstream-anchored symbolic `<DEL>`, `<DUP>`, and `<INV>` alleles with signed `SVLEN` and paired somatic `END`/`SVTYPE`/`SVLEN` `INFO` tags.
    pub canonical_sv_vcf_anchoring: bool,
    /// `AstraZeneca-NGS/VarDictJava#378`, `AstraZeneca-NGS/VarDictJava#155`, `AstraZeneca-NGS/VarDict#109`, `MHH-Bioinformatics-Hematology/vardictcpp#1`, `palakpsheth/VarDictRust#95`: Enable bounded-memory paired tumor/normal somatic amplicon calling (`-b "tumor|normal" -a`) in both `.var` and VCF modes.
    pub paired_somatic_amplicon: bool,
    /// `AstraZeneca-NGS/VarDictJava#341`, `AstraZeneca-NGS/VarDictJava#103`: Permanently strip outer positive-length hard-clip/pad (`H`/`P`) CIGAR operators without advancing alignment start coordinates, and treat interior `P` as non-consuming.
    pub cigar_strip_outer_hard_clips: bool,
    /// `bcbio/bcbio-nextgen#1704`: Floor subtracted mean read position, base quality, mapping quality, mismatch count (`NM`), and VCF `QUAL` at `0` (`>= 0.0`).
    pub nonnegative_subtracted_means: bool,
    /// `AstraZeneca-NGS/VarDictJava#316`, `clintval/vartovcf#120`, `clintval/vartovcf#142`: Reset all auxiliary `Variation` count/sum accumulators alongside `cnt = 0` and reconcile `fwd + rev == VD` and `0 <= hicnt <= VD` (`locnt = VD - hicnt`).
    pub reconcile_strand_and_hq_sums: bool,
    /// `AstraZeneca-NGS/VarDict#168`, `AstraZeneca-NGS/VarDictJava#323`: Enforce `DP >= RD + VD` (`total_pos_cov >= ref_fwd + ref_rev + pos_coverage`) across all variant and somatic placeholder builders.
    pub reconcile_rd_vd_dp: bool,
    /// `AstraZeneca-NGS/VarDictJava#267`, `AstraZeneca-NGS/VarDictJava#287`, `AstraZeneca-NGS/VarDict#137`, `bcbio/bcbio-nextgen#3321`: Reduce IUPAC ambiguity codes in `ALT` alleles outside symbolic `<...>` tags and skip non-pileup `REF == ALT` records.
    pub sanitize_iupac_alt_alleles: bool,
    /// `AstraZeneca-NGS/VarDictJava#328`, `AstraZeneca-NGS/VarDict#157`: Respect `-L` (`--min-sv-len`) by materializing bounded explicit sequence alleles for split-refined SVs shorter than `-L` and filtering discordant-only clusters shorter than `-L`.
    pub sv_respect_min_len: bool,
    /// `AstraZeneca-NGS/VarDictJava#330`: Hydrate and emit the reference pileup row at `-p` positions when all surviving variants shift away via deletions or `adj_complex`.
    pub pileup_preserve_shifted_ref: bool,
    /// `clintval/vartovcf#109`, `clintval/vartovcf#147`: Recompute `Variant::var_type` after `adj_complex` trims a complex allele into an `SNV`, `Insertion`, or `Deletion`.
    pub recompute_vartype_after_adj_complex: bool,
    /// `clintval/vartovcf#101`, `AstraZeneca-NGS/VarDict#75`, `AstraZeneca-NGS/VarDict#76`, `EBIvariation/vcf-validator#99`: Emit single-sample and paired somatic `FORMAT/AD` with `Number=R` cardinality (`RD` when `ALT == "."`, `RD,VD` including `RD,0` when `ALT != "."`).
    pub strict_vcf_ad_number_r: bool,
    /// `clintval/vartovcf#105`: Omit `INFO/END` on non-symbolic VCF records by default (retaining `INFO/END` strictly on symbolic `<...>` SV alleles unless `--no-end` is set).
    pub omit_nonsv_vcf_end: bool,
    /// `clintval/vartovcf#99`, `clintval/vartovcf#54`, `AstraZeneca-NGS/VarDictJava#344`, `AstraZeneca-NGS/VarDict#186`: Canonicalize unphased `1/0` to `0/1` and promote concrete non-dot `0/0` carrier genotypes with `VD > 0` to `0/1`.
    pub canonical_vcf_gt: bool,
    /// VariationUtils.java:90 / Issue #160 Item 4: Require current_count > max_count before breaking ties by mean_qual > max_quality in find_conseq soft-clip consensus.
    pub sclip_majority_count_first: bool,
    /// Clinical-Genomics/BALSAMIC#1396 / AstraZeneca-NGS/VarDictJava#239 / Issue #160 Item 8: Rebalance agreed overlapping FR mate-pair support across forward and reverse strands under -u without inflating VD or DP.
    pub mate_overlap_both_strands: bool,
    /// AstraZeneca-NGS/VarDictJava#264 / mskcc/vcf2maf#279 / Issue #160 Item 5: Apply Tan et al. (2015) parsimonious 5' left-alignment and 1-bp upstream FASTA anchoring to non-symbolic unequal-length alleles when -3 and CRISPR modes are inactive.
    pub canonical_vcf_complex_left_align: bool,
    /// clintval/vartovcf#191 / clintval/vartovcf#195 / Issue #160 Item 11: Reconcile paired tumor/normal alleles matching on normalized (start_pos, ref_allele, var_allele) when raw description strings differ.
    pub somatic_reconcile_split_alleles: bool,
    /// clintval/vartovcf#181 / clintval/vartovcf#186 / AstraZeneca-NGS/VarDict#174 / Issue #160 Item 10A: Require >= 2 bp soft-clip consensus and full flanking reference match across seq[1..] in adj_snv.
    pub adj_snv_full_sclip_match: bool,
    /// AstraZeneca-NGS/VarDictJava#263 / clintval/vartovcf#117 / Issue #160 Item 12B: Clamp SHIFT3 to 0 on equal-length substitutions (SNVs and equal-length MNVs) while preserving MSI and MSILEN.
    pub indel_only_shift3: bool,
    /// SomaticPostProcessModule.java:221, 238 / Issue #160 Item 7A: Classify normal-rescued variants in emit_v2_loh_fallback as LikelyLOH when tumor is homozygous-alt (t_freq > 1.0 - lofreq) and normal is heterozygous (0.2 < n_freq < 0.8).
    pub somatic_loh_homozygous_alt: bool,
    /// VariationRealigner.java:320-351 / clintval/vartovcf#101 / clintval/vartovcf#155 / clintval/vartovcf#160 / Issue #160 Item 9: Increment ref_coverage in adjust_mnp RIGHT CHECK strictly for 5'-truncated reads that did not already cover position, and prune 100%-split cis prefix partials stranded by CigarParser's +5.0 MNV extension quality step.
    pub mnp_exact_right_fold: bool,
    /// VariationRealigner.java:1872-1960 / AstraZeneca-NGS/VarDictJava#363 / Issue #160 Item 10B: Require >= 6 bp flanking reference overhang or clean proximal TSD/blunt overlap in realignlgins30 so unspanned chimeric/adapter soft-clip dovetails are rejected while preserving spanned and realignlgins <DUP>/amplicon calls.
    pub strict_unspanned_lgins_stitch: bool,
    /// Issue #96 (`fgumi` / `fgbio`, `DRAGEN`, and `UMI-tools` consensus BAM/CRAM interop): Neutralize consensus-masked query `'N'`/`'n'` `NM` inflation on `cD >= 1` or `DRAGEN` `XV + XW >= 1` records, preserve distinct `MI` / `UMI-tools` `UG` molecular consensus records under `-t` (`dedup`, skipping untagged consensus molecules), and balance double-strand-confirmed duplex observations across `F1R2`/`F2R1` using per-base `ad`/`bd`/`ae`/`be`/`cd`/`ce`/`ac`/`bc` tags (`ad >= 1 && bd >= 1`, `ac == bc` non-`'N'` when present, `ae/ad <= 0.05 && be/bd <= 0.05`, last-seen-wins) with read-level fallback to `aD >= 1 && bD >= 1` or `XV >= 1 && XW >= 1`.
    pub consensus_bam_compat: bool,
    /// Issue #160 Wave-8 (`Switch 43`): Include `insertion_variations` `hicnt` in `calc_hicov`, keep `var_hicov`/`ins_pos_cov` non-mutating across insertion overlays, seed `&`-insertion `DP`/strand/orientation from `position + 1`, and restrict `LongMSI` Clause 1 to `msint == 1`.
    pub insertion_hicov_and_local_amp_dp: bool,
    /// Issue #160 Wave-8 (`Switch 44`): Fold cis-phased or 5'-truncated `MnpContextKey` buckets in `adjust_mnp` while retaining trans-haplotype read support on downstream SNVs with exact remainder conservation.
    pub mnp_cis_haplotype_phasing: bool,
    /// Issue #160 Wave-8 (`Switch 45`): Fix `find_mm5_compact` `n2 > 2` scanning, sum and strip internal/trailing `^\d+` deletion lengths outside `<...>` in `realigndel` and `realignins`, fold low-Q-stranded `+ins` matching dominant `+ins&X` in `realignins`, and enforce template/mate/bilateral-clip concordance on `realignlgins` `bi == 0`.
    pub complex_indel_and_lgins_concordance: bool,
    /// Issue #160 Wave-8 (`Switch 46`): Clamp `tp` bilaterally across un-anchored `CigarKind::Skip` (`N`) junctions (`<= 10 bp` exonic anchor) and filter `< 1%` non-duplex `8 <= MSI <= 12` 1-bp monomer stutter indels (`MSI12`).
    pub spliced_overhang_and_homopolymer_filter: bool,
    /// Issue #160 Wave-8 (`Switch 47`): Rescue un-emitted normal germline alleles at multi-allelic `1/2` somatic sites and require `t_dp >= 10 && n_dp >= 8 && Fisher < 0.05` for sub-homozygous LOH rescue (`0.80..=1.0-lofreq` and `lofreq..=0.20` on quality-passing tumor alleles in `determinate_type`, plus `0.80..=1.0-lofreq` in `is_fallback_likely_loh` when `v1` failed `is_good_var`).
    pub somatic_multiallelic_loh_rescue: bool,
    /// Issue #160 Wave-8 (`Switch 48`): Emit continuous sample standard deviations `PSTD` and `QSTD` via Chan's parallel Welford `(p_m2, q_m2)` accumulators across `INFO`, paired `FORMAT`, and `.var` while preserving boolean `Variant::pstd` as the sole `FILTER=pSTD` predicate.
    pub continuous_pstd_qstd: bool,
    /// Task 2.2 (`Switch 49`): Emit VCFv4.2-compliant `##INFO=<ID=SVLEN,Number=A,Type=Integer,...>` and `##ALT=<ID=INS,Description="Insertion">` in single and paired headers, declare and stamp paired somatic `;SPLITREAD=;SPANPAIR=` on symbolic SVs, and exclude symbolic `<...>` SVs from false `;InDelLikely` stamping for zero-warning `bcftools` / `htsjdk` / `SURVIVOR` / `Truvari` interoperability with external `BND`/SV callers.
    pub sv_downstream_vcf_interop: bool,
    /// Task 4.2 (`Switch 50`): Lower auto-untiled region span ceiling from `DEFAULT_UNTILED_SPAN_MAX` (`1 Mbp`) to `COMPAT_UNTILED_SPAN_MAX` (`100 kbp`) when `--tile-size` is omitted, and scale [`Config::tile_halo_bp`] dynamically with `sv_min_len` (`max(500, min(sv_min_len, 32_768) + 500)`) so `< -L` explicit-sequence SVs straddling `100 kbp` tile seams retain `0` seam drops while cutting peak RSS and multi-hundred-kbp BED latency.
    pub tile_span_100k: bool,
    /// Issue #190 (`Switch 51`): Keep `Switch 42` ([`Self::consensus_bam_compat`]) consensus-`'N'` `NM` subtraction and `CigarModifier` terminal-`'N'` clipping exemption active when `-K` (`--include-n`) is enabled on consensus-depth records (`cD >= 1` or `DRAGEN` `XV + XW >= 1`).
    pub consensus_n_exempt_with_include_n: bool,
    /// Issue #188 (`Switch 52`): Refresh Complex and MNV candidate reference depth (`AD[0]`, `REFBIAS`, `BIAS`, `F1R2`/`F2R1`, `ref_hp1`/`ref_hp2`, `HPS`/`dom_ps`, `METH`/`DMETH`, and `Sw14`/`Sw25` `DP`/`AF`/`HICOV`) from non-conflicting `M_conflict` reference alignments across the canonical post-normalization span in one coalesced streaming sweep per tile.
    pub complex_non_conflicting_ref_depth: bool,
    /// Issue #190 (`Switch 53`): Enable post-`Switch 35` collision deduplication, monotonic `Start` coordinate sorting, and cross-tile seam holdback under `-p` (`--pileup`) across Simple, Somatic, and Amplicon modes while preserving `REF == ALT` pileup rows and pos-0 sentinel companions.
    pub pileup_left_align_sort_and_seam: bool,
    /// Issue #199 (`Switch 54`): Rescue non-long-read `(10..=99)S..>=10S` bilateral soft-clipped alignments (`Patterns.java:161`, `CigarParser.java:296-299`) across `CigarParser`, `scan_multi_tile_max_read_lengths`, and `complex_ref` when `aligned_mx >= max(minmatch, 25) && 2 * aligned_mx >= total_len_mis`.
    pub cigar_rescue_anchored_dual_sclip: bool,
    /// Issue #199 (`Switch 55`): Gate adjacent and `vext`-bridged *cis* MNV base extension on `qual_phred >= config.base_qual` instead of `config.base_qual + 5.0` (`CigarParser.java:416-419, 459-462`) so 4-bin `Q23` NovaSeq/XLEAP *cis* dinucleotide/trinucleotide mutations stay phased.
    pub cigar_mnv_no_plus5_qcliff: bool,
    /// Issue #199 (`Switch 56`): When `vtc.is_noise(config.base_qual, config.lofreq)` zeroes normal support in `determinate_type` (`SomaticPostProcessModule.java:365-367`), promote all concrete non-symbolic alleles (`!vartype.is_empty() && !var_allele.contains('<')`) to `StrongSomatic`.
    pub somatic_is_noise_indel_strong: bool,
    /// Issue #220 (`var2vcf_paired.pl:168,179`): Honor [`Config::vcf_pstd_filter`]
    /// (`--no-pstd-filter`, `--preset hifi|ont`) for the paired tumor `FILTER=pSTD`.
    pub paired_pstd_respects_vcf_filter: bool,
    /// Issue #240 / #246 (`VariationRealigner.java:346-374`, `StructuralVariantsProcessor.java:1977-2027`, `Switch 58`): Apply the `>= 50%` read-support majority-prefix length (`sum(sclip.nt[k]) * 2 >= sclip.variation.cnt`) as a span-only guard in `adjust_mnp` (preserving full `seq` for `is_match_ref`) and, in `adj_snv`, run the unmodified primary check first on full `seq` before falling back to `&seq[..keep]` only when `pmean <= 5.0 * cnt`, `(2..=5).contains(&keep) && keep < seq.len()`, and `sclip_pos_count(keep) * 5 < cnt` (`< 20%` minority tail) with full `1..keep` reference validation.
    pub adjust_mnp_sclip_min_span_support: bool,
    /// Issue #231 / #214 Group 1 (`CigarParser.java:2114-2135`, `Switch 59`): Reject non-disjoint proper-pair (`0x0002`), same-start (`start == mate_start` or equal raw `POS == PNEXT`), overlapping mis-signed FR, and `>= 12 bp` adapter-readthrough dovetail alignments from `svfdup`/`svrdup` discordant duplication seeding while preserving outward RF (`81`/`161`, `97`/`145`), short BWA-MEM `<DUP>`, and `bwa mem` `pes[RF]` disjoint outward `0x0002` duplications.
    pub sv_filter_proper_pair_and_dovetail_dup: bool,
    /// Issue #231 / #214 Group 2 (`StructuralVariantsProcessor.java:534-580, 760-900`, `Switch 60`): Suppress weak unpaired split-read `<INV>` candidates (`cnt < min_reads + 3` on non-long-read presets without anchor `INV`, overlapping discordant `svfinv5`/`svrinv5`/`svfinv3`/`svrinv3` pairs, or short-span `<= 3 * eff_max_rl` reciprocal opposite-breakpoint soft-clips; single-sample early-`continue` and paired-somatic `StrongSomatic`/`StrongLOH`-only suppression preserving `Germline`) and require `scv.variation.cnt >= min_reads` in `find_inv_sub_paths`.
    pub sv_filter_weak_unpaired_split_inv: bool,
    /// Issue #231 Part 2 (`Switch 61`): Bound single-sample VCF `hi_check` high-quality rescue by `AF` (`hicnt * hiaf.min(af) >= 0.5`), matching paired somatic `af1 * vd1 >= 0.5` so low-AF `Switch 52` sites cannot bypass `min_vd` via `HIAF = 1.0`.
    pub hi_check_bounded_by_af: bool,
    /// Issue #231 Part 2 (`Switch 62`): Suppress long-span (`> 3 * eff_max_rl`) split-only `<INV>` candidates of any read count on paired short-read non-amplicon runs lacking discordant-pair, anchor, and reciprocal opposite-breakpoint soft-clip backing (preserving paired-somatic `Germline` calls via a dedicated `long_unpaired_split_inv` flag).
    pub sv_filter_long_unpaired_split_inv: bool,
    /// `SomaticPostProcessModule.java:346-363` / `palakpsheth/VarDictRust#246`, `#231` (`Switch 63`):
    /// Require tumor AF strictly greater than matched-normal AF (or single-read normal artifact
    /// `pos_coverage <= 1 && frequency < 0.5`) before assigning `LikelySomatic` in
    /// `determinate_type`, reclassifying `T_AF <= N_AF` variants (and 1x homozygous germline
    /// normal alleles) to `Germline` or `AFDiff` without altering `is_noise` `StrongSomatic`
    /// promotion.
    pub somatic_likely_requires_tumor_af_gt_normal: bool,
    /// Issue #229 (`Switch 64`): Guard legacy `sv.rs` remote mate/endpoint re-scans
    /// (`ensure_sv_mate_window_piled`, `partial_pipeline_subinterval_into`,
    /// `ensure_split_tile_sv_pos_piled`, and `find_inv_seam_backing` BAM support) with
    /// `sv_pass2::bam_paths_trip_index_sink`, vetoing remote collapsed-repeat sink re-scans
    /// and discordant SVs anchored in confirmed collapsed-repeat sinks while emitting
    /// transparent `SvCapCategory::SinkGuardLegacyRescanWindows` telemetry (`stderr` + `--stats-json`).
    pub sv_rescan_sink_guard: bool,
    /// Issue #232 (`Switch 65`): Enable homopolymer-stratified Beta-Binomial indel error
    /// modeling in `noise.rs` (Del/Ins and GC-monomer asymmetry, uncapped `msi` progression
    /// with physical saturation caps, universal `vd2 >= 1` paired normal-rate prior updates
    /// across `ShortRead`/`Hifi`/`Ont`/`Ultima`, and somatic-vs-germline VAF ceilings).
    pub homopolymer_indel_noise_model: bool,
    /// Issue #261 (`Switch 66`): Enable native multi-platform / hybrid calling (`@RG PL:`
    /// auto-detection, explicit `tag=path` / repeatable `--input` overrides, RNA-tagged inputs,
    /// `INFO/PLAT_SUP` & `INFO/PLAT_VAF`, and SNV/indel + SV platform arbitration).
    pub hybrid_multi_platform: bool,
    /// Issue #185 Gate G (`Switch 67`): Retain clean realigned `is_good_var` hard-dropped
    /// candidates as soft `FILTER=PreVcfDrop` VCF records under `--compat=off` (disabled in
    /// `-p`/`--pileup` and `--vcf-pass-only`, bounded by `MAX_AUDIT_RECORDS_TOTAL = 200,000`
    /// with `SvCapCategory::PreVcfDropAuditCapped` telemetry).
    pub soft_filter_pre_vcf_drops: bool,
    /// Issue #233 Part 2 (`Switch 68`): Couple Watson-Crick `C>T <-> G>A` FFPE cytosine
    /// deamination priors in `NetAsym12` MAP EM orientation bias while preserving symmetric
    /// `SBS7` cancellation and bit-exact `F1R2`/`F2R1` swap equivariance.
    pub orientation_bias_rc_deamination_coupling: bool,
}

/// Default `v1.x` VarDictJava v1.8.3 / `var2vcf_*.pl` parity profile (`--compat=vardictjava`, all 68 [`CompatProfile`] fixes disabled).
pub const COMPAT_VARDICTJAVA_1_8_3: CompatProfile = CompatProfile {
    target: CompatTarget::VardictJava183,
    sanitize_sample_info: false,
    standard_dup_symbolic_alt: false,
    shift3_3prime_alleles: false,
    strict_region_bounds: false,
    suppress_pileup_sentinels: false,
    live_duprate: false,
    preserve_mixed_sex_contigs: false,
    cigar_homopolymer_merge: false,
    eqx_cigar_read_length: false,
    preserve_discordant_svs: false,
    mark_dup_sv_inclusive_end: false,
    sv_lazy_mate_pileup: false,
    exact_binary_half_even: false,
    reconcile_vd_dp: false,
    coordinate_sorted_vars: false,
    exact_35_overlap: false,
    exact_cigar_dlen_match: false,
    somatic_continue_after_bad_var: false,
    adaptor_all_consensus_dirs: false,
    canonical_sv_vcf_anchoring: false,
    paired_somatic_amplicon: false,
    cigar_strip_outer_hard_clips: false,
    nonnegative_subtracted_means: false,
    reconcile_strand_and_hq_sums: false,
    reconcile_rd_vd_dp: false,
    sanitize_iupac_alt_alleles: false,
    sv_respect_min_len: false,
    pileup_preserve_shifted_ref: false,
    recompute_vartype_after_adj_complex: false,
    strict_vcf_ad_number_r: false,
    omit_nonsv_vcf_end: false,
    canonical_vcf_gt: false,
    sclip_majority_count_first: false,
    mate_overlap_both_strands: false,
    canonical_vcf_complex_left_align: false,
    somatic_reconcile_split_alleles: false,
    adj_snv_full_sclip_match: false,
    indel_only_shift3: false,
    somatic_loh_homozygous_alt: false,
    mnp_exact_right_fold: false,
    strict_unspanned_lgins_stitch: false,
    consensus_bam_compat: false,
    insertion_hicov_and_local_amp_dp: false,
    mnp_cis_haplotype_phasing: false,
    complex_indel_and_lgins_concordance: false,
    spliced_overhang_and_homopolymer_filter: false,
    somatic_multiallelic_loh_rescue: false,
    continuous_pstd_qstd: false,
    sv_downstream_vcf_interop: false,
    tile_span_100k: false,
    consensus_n_exempt_with_include_n: false,
    complex_non_conflicting_ref_depth: false,
    pileup_left_align_sort_and_seam: false,
    cigar_rescue_anchored_dual_sclip: false,
    cigar_mnv_no_plus5_qcliff: false,
    somatic_is_noise_indel_strong: false,
    paired_pstd_respects_vcf_filter: false,
    adjust_mnp_sclip_min_span_support: false,
    sv_filter_proper_pair_and_dovetail_dup: false,
    sv_filter_weak_unpaired_split_inv: false,
    hi_check_bounded_by_af: false,
    sv_filter_long_unpaired_split_inv: false,
    somatic_likely_requires_tumor_af_gt_normal: false,
    sv_rescan_sink_guard: false,
    homopolymer_indel_noise_model: false,
    hybrid_multi_platform: false,
    soft_filter_pre_vcf_drops: false,
    orientation_bias_rc_deamination_coupling: false,
};

/// Immutable `v1.1.0` compatibility profile (`--compat=v1.1`) enabling the exact 32 `v1.1.0`
/// switches (`1..=32`: `sanitize_sample_info` through `canonical_vcf_gt`) while keeping `33..=68` disabled.
pub const COMPAT_V1_1: CompatProfile = CompatProfile {
    target: CompatTarget::V1_1,
    sanitize_sample_info: true,
    standard_dup_symbolic_alt: true,
    shift3_3prime_alleles: true,
    strict_region_bounds: true,
    suppress_pileup_sentinels: true,
    live_duprate: true,
    preserve_mixed_sex_contigs: true,
    cigar_homopolymer_merge: true,
    eqx_cigar_read_length: true,
    preserve_discordant_svs: true,
    mark_dup_sv_inclusive_end: true,
    sv_lazy_mate_pileup: true,
    exact_binary_half_even: true,
    reconcile_vd_dp: true,
    coordinate_sorted_vars: true,
    exact_35_overlap: true,
    exact_cigar_dlen_match: true,
    somatic_continue_after_bad_var: true,
    adaptor_all_consensus_dirs: true,
    canonical_sv_vcf_anchoring: true,
    paired_somatic_amplicon: true,
    cigar_strip_outer_hard_clips: true,
    nonnegative_subtracted_means: true,
    reconcile_strand_and_hq_sums: true,
    reconcile_rd_vd_dp: true,
    sanitize_iupac_alt_alleles: true,
    sv_respect_min_len: true,
    pileup_preserve_shifted_ref: true,
    recompute_vartype_after_adj_complex: true,
    strict_vcf_ad_number_r: true,
    omit_nonsv_vcf_end: true,
    canonical_vcf_gt: true,
    sclip_majority_count_first: false,
    mate_overlap_both_strands: false,
    canonical_vcf_complex_left_align: false,
    somatic_reconcile_split_alleles: false,
    adj_snv_full_sclip_match: false,
    indel_only_shift3: false,
    somatic_loh_homozygous_alt: false,
    mnp_exact_right_fold: false,
    strict_unspanned_lgins_stitch: false,
    consensus_bam_compat: false,
    insertion_hicov_and_local_amp_dp: false,
    mnp_cis_haplotype_phasing: false,
    complex_indel_and_lgins_concordance: false,
    spliced_overhang_and_homopolymer_filter: false,
    somatic_multiallelic_loh_rescue: false,
    continuous_pstd_qstd: false,
    sv_downstream_vcf_interop: false,
    tile_span_100k: false,
    consensus_n_exempt_with_include_n: false,
    complex_non_conflicting_ref_depth: false,
    pileup_left_align_sort_and_seam: false,
    cigar_rescue_anchored_dual_sclip: false,
    cigar_mnv_no_plus5_qcliff: false,
    somatic_is_noise_indel_strong: false,
    paired_pstd_respects_vcf_filter: false,
    adjust_mnp_sclip_min_span_support: false,
    sv_filter_proper_pair_and_dovetail_dup: false,
    sv_filter_weak_unpaired_split_inv: false,
    hi_check_bounded_by_af: false,
    sv_filter_long_unpaired_split_inv: false,
    somatic_likely_requires_tumor_af_gt_normal: false,
    sv_rescan_sink_guard: false,
    homopolymer_indel_noise_model: false,
    hybrid_multi_platform: false,
    soft_filter_pre_vcf_drops: false,
    orientation_bias_rc_deamination_coupling: false,
};

/// Immutable `v1.2` series compatibility profile (`--compat=v1.2`) permanently freezing switches
/// `1..=53` (`sanitize_sample_info` through `pileup_left_align_sort_and_seam`) while keeping `54..=68` disabled.
pub const COMPAT_V1_2: CompatProfile = CompatProfile {
    target: CompatTarget::V1_2,
    sanitize_sample_info: true,
    standard_dup_symbolic_alt: true,
    shift3_3prime_alleles: true,
    strict_region_bounds: true,
    suppress_pileup_sentinels: true,
    live_duprate: true,
    preserve_mixed_sex_contigs: true,
    cigar_homopolymer_merge: true,
    eqx_cigar_read_length: true,
    preserve_discordant_svs: true,
    mark_dup_sv_inclusive_end: true,
    sv_lazy_mate_pileup: true,
    exact_binary_half_even: true,
    reconcile_vd_dp: true,
    coordinate_sorted_vars: true,
    exact_35_overlap: true,
    exact_cigar_dlen_match: true,
    somatic_continue_after_bad_var: true,
    adaptor_all_consensus_dirs: true,
    canonical_sv_vcf_anchoring: true,
    paired_somatic_amplicon: true,
    cigar_strip_outer_hard_clips: true,
    nonnegative_subtracted_means: true,
    reconcile_strand_and_hq_sums: true,
    reconcile_rd_vd_dp: true,
    sanitize_iupac_alt_alleles: true,
    sv_respect_min_len: true,
    pileup_preserve_shifted_ref: true,
    recompute_vartype_after_adj_complex: true,
    strict_vcf_ad_number_r: true,
    omit_nonsv_vcf_end: true,
    canonical_vcf_gt: true,
    sclip_majority_count_first: true,
    mate_overlap_both_strands: true,
    canonical_vcf_complex_left_align: true,
    somatic_reconcile_split_alleles: true,
    adj_snv_full_sclip_match: true,
    indel_only_shift3: true,
    somatic_loh_homozygous_alt: true,
    mnp_exact_right_fold: true,
    strict_unspanned_lgins_stitch: true,
    consensus_bam_compat: true,
    insertion_hicov_and_local_amp_dp: true,
    mnp_cis_haplotype_phasing: true,
    complex_indel_and_lgins_concordance: true,
    spliced_overhang_and_homopolymer_filter: true,
    somatic_multiallelic_loh_rescue: true,
    continuous_pstd_qstd: true,
    sv_downstream_vcf_interop: true,
    tile_span_100k: true,
    consensus_n_exempt_with_include_n: true,
    complex_non_conflicting_ref_depth: true,
    pileup_left_align_sort_and_seam: true,
    cigar_rescue_anchored_dual_sclip: false,
    cigar_mnv_no_plus5_qcliff: false,
    somatic_is_noise_indel_strong: false,
    paired_pstd_respects_vcf_filter: false,
    adjust_mnp_sclip_min_span_support: false,
    sv_filter_proper_pair_and_dovetail_dup: false,
    sv_filter_weak_unpaired_split_inv: false,
    hi_check_bounded_by_af: false,
    sv_filter_long_unpaired_split_inv: false,
    somatic_likely_requires_tumor_af_gt_normal: false,
    sv_rescan_sink_guard: false,
    homopolymer_indel_noise_model: false,
    hybrid_multi_platform: false,
    soft_filter_pre_vcf_drops: false,
    orientation_bias_rc_deamination_coupling: false,
};

/// Immutable `v1.3` series compatibility profile (`--compat=v1.3`) permanently freezing switches
/// `1..=57` (`sanitize_sample_info` through `paired_pstd_respects_vcf_filter`) while keeping `58..=68` disabled.
pub const COMPAT_V1_3: CompatProfile = CompatProfile {
    target: CompatTarget::V1_3,
    sanitize_sample_info: true,
    standard_dup_symbolic_alt: true,
    shift3_3prime_alleles: true,
    strict_region_bounds: true,
    suppress_pileup_sentinels: true,
    live_duprate: true,
    preserve_mixed_sex_contigs: true,
    cigar_homopolymer_merge: true,
    eqx_cigar_read_length: true,
    preserve_discordant_svs: true,
    mark_dup_sv_inclusive_end: true,
    sv_lazy_mate_pileup: true,
    exact_binary_half_even: true,
    reconcile_vd_dp: true,
    coordinate_sorted_vars: true,
    exact_35_overlap: true,
    exact_cigar_dlen_match: true,
    somatic_continue_after_bad_var: true,
    adaptor_all_consensus_dirs: true,
    canonical_sv_vcf_anchoring: true,
    paired_somatic_amplicon: true,
    cigar_strip_outer_hard_clips: true,
    nonnegative_subtracted_means: true,
    reconcile_strand_and_hq_sums: true,
    reconcile_rd_vd_dp: true,
    sanitize_iupac_alt_alleles: true,
    sv_respect_min_len: true,
    pileup_preserve_shifted_ref: true,
    recompute_vartype_after_adj_complex: true,
    strict_vcf_ad_number_r: true,
    omit_nonsv_vcf_end: true,
    canonical_vcf_gt: true,
    sclip_majority_count_first: true,
    mate_overlap_both_strands: true,
    canonical_vcf_complex_left_align: true,
    somatic_reconcile_split_alleles: true,
    adj_snv_full_sclip_match: true,
    indel_only_shift3: true,
    somatic_loh_homozygous_alt: true,
    mnp_exact_right_fold: true,
    strict_unspanned_lgins_stitch: true,
    consensus_bam_compat: true,
    insertion_hicov_and_local_amp_dp: true,
    mnp_cis_haplotype_phasing: true,
    complex_indel_and_lgins_concordance: true,
    spliced_overhang_and_homopolymer_filter: true,
    somatic_multiallelic_loh_rescue: true,
    continuous_pstd_qstd: true,
    sv_downstream_vcf_interop: true,
    tile_span_100k: true,
    consensus_n_exempt_with_include_n: true,
    complex_non_conflicting_ref_depth: true,
    pileup_left_align_sort_and_seam: true,
    cigar_rescue_anchored_dual_sclip: true,
    cigar_mnv_no_plus5_qcliff: true,
    somatic_is_noise_indel_strong: true,
    paired_pstd_respects_vcf_filter: true,
    adjust_mnp_sclip_min_span_support: false,
    sv_filter_proper_pair_and_dovetail_dup: false,
    sv_filter_weak_unpaired_split_inv: false,
    hi_check_bounded_by_af: false,
    sv_filter_long_unpaired_split_inv: false,
    somatic_likely_requires_tumor_af_gt_normal: false,
    sv_rescan_sink_guard: false,
    homopolymer_indel_noise_model: false,
    hybrid_multi_platform: false,
    soft_filter_pre_vcf_drops: false,
    orientation_bias_rc_deamination_coupling: false,
};

/// Compatibility-off profile (`--compat=off`) enabling all 68 [`CompatProfile`] accuracy, scale, symbolic SV (`<DUP>`, `<INV>`, `<DEL>`, `<INS>`), paired somatic amplicon, VCF schema, `--eqx`, consensus-BAM/CRAM, Wave-8 (`Issue #160`), SV downstream interop, `100 kbp` dynamic-halo tiling, and `Issues #188`/`#190`/`#199`/`#220`/`#240`/`#231`/`#229`/`#232`/`#261`/`#185`/`#233` fixes.
pub const COMPAT_OFF: CompatProfile = CompatProfile {
    target: CompatTarget::Off,
    sanitize_sample_info: true,
    standard_dup_symbolic_alt: true,
    shift3_3prime_alleles: true,
    strict_region_bounds: true,
    suppress_pileup_sentinels: true,
    live_duprate: true,
    preserve_mixed_sex_contigs: true,
    cigar_homopolymer_merge: true,
    eqx_cigar_read_length: true,
    preserve_discordant_svs: true,
    mark_dup_sv_inclusive_end: true,
    sv_lazy_mate_pileup: true,
    exact_binary_half_even: true,
    reconcile_vd_dp: true,
    coordinate_sorted_vars: true,
    exact_35_overlap: true,
    exact_cigar_dlen_match: true,
    somatic_continue_after_bad_var: true,
    adaptor_all_consensus_dirs: true,
    canonical_sv_vcf_anchoring: true,
    paired_somatic_amplicon: true,
    cigar_strip_outer_hard_clips: true,
    nonnegative_subtracted_means: true,
    reconcile_strand_and_hq_sums: true,
    reconcile_rd_vd_dp: true,
    sanitize_iupac_alt_alleles: true,
    sv_respect_min_len: true,
    pileup_preserve_shifted_ref: true,
    recompute_vartype_after_adj_complex: true,
    strict_vcf_ad_number_r: true,
    omit_nonsv_vcf_end: true,
    canonical_vcf_gt: true,
    sclip_majority_count_first: true,
    mate_overlap_both_strands: true,
    canonical_vcf_complex_left_align: true,
    somatic_reconcile_split_alleles: true,
    adj_snv_full_sclip_match: true,
    indel_only_shift3: true,
    somatic_loh_homozygous_alt: true,
    mnp_exact_right_fold: true,
    strict_unspanned_lgins_stitch: true,
    consensus_bam_compat: true,
    insertion_hicov_and_local_amp_dp: true,
    mnp_cis_haplotype_phasing: true,
    complex_indel_and_lgins_concordance: true,
    spliced_overhang_and_homopolymer_filter: true,
    somatic_multiallelic_loh_rescue: true,
    continuous_pstd_qstd: true,
    sv_downstream_vcf_interop: true,
    tile_span_100k: true,
    consensus_n_exempt_with_include_n: true,
    complex_non_conflicting_ref_depth: true,
    pileup_left_align_sort_and_seam: true,
    cigar_rescue_anchored_dual_sclip: true,
    cigar_mnv_no_plus5_qcliff: true,
    somatic_is_noise_indel_strong: true,
    paired_pstd_respects_vcf_filter: true,
    adjust_mnp_sclip_min_span_support: true,
    sv_filter_proper_pair_and_dovetail_dup: true,
    sv_filter_weak_unpaired_split_inv: true,
    hi_check_bounded_by_af: true,
    sv_filter_long_unpaired_split_inv: true,
    somatic_likely_requires_tumor_af_gt_normal: true,
    sv_rescan_sink_guard: true,
    homopolymer_indel_noise_model: true,
    hybrid_multi_platform: true,
    soft_filter_pre_vcf_drops: true,
    orientation_bias_rc_deamination_coupling: true,
};

impl Default for CompatProfile {
    #[inline]
    fn default() -> Self {
        COMPAT_VARDICTJAVA_1_8_3
    }
}

/// Canonical count of [`CompatProfile`] switches (`1..=68`).
pub const COMPAT_SWITCH_COUNT: usize = 68;
const _: () = assert!(COMPAT_SWITCH_COUNT < 128);

/// Descriptor for one [`CompatProfile`] boolean switch (`0..COMPAT_SWITCH_COUNT`).
#[derive(Clone, Copy, Debug)]
pub struct CompatSwitchSpec {
    pub index: usize,
    pub name: &'static str,
    pub get: fn(&CompatProfile) -> bool,
    pub set: fn(&mut CompatProfile, bool),
}

impl CompatProfile {
    /// Return the immutable `v1.1` compatibility profile (`1..=32` switches).
    #[inline]
    pub const fn v1_1() -> Self {
        COMPAT_V1_1
    }

    /// Return the immutable `v1.2` series compatibility profile (`1..=53` switches).
    #[inline]
    pub const fn v1_2() -> Self {
        COMPAT_V1_2
    }

    /// Return the immutable `v1.3` series compatibility profile (`1..=57` switches).
    #[inline]
    pub const fn v1_3() -> Self {
        COMPAT_V1_3
    }

    /// Return all [`COMPAT_SWITCH_COUNT`] switches in canonical `1..=68` order.
    ///
    /// Includes a compile-time-exhaustive destructure of [`CompatProfile`] so adding
    /// a new switch field is a compile error until [`COMPAT_SWITCH_COUNT`] and
    /// [`Self::all_switches`] are updated together.
    pub fn all_switches() -> [CompatSwitchSpec; COMPAT_SWITCH_COUNT] {
        let CompatProfile {
            target: _,
            sanitize_sample_info: _,
            standard_dup_symbolic_alt: _,
            shift3_3prime_alleles: _,
            strict_region_bounds: _,
            suppress_pileup_sentinels: _,
            live_duprate: _,
            preserve_mixed_sex_contigs: _,
            cigar_homopolymer_merge: _,
            eqx_cigar_read_length: _,
            preserve_discordant_svs: _,
            mark_dup_sv_inclusive_end: _,
            sv_lazy_mate_pileup: _,
            exact_binary_half_even: _,
            reconcile_vd_dp: _,
            coordinate_sorted_vars: _,
            exact_35_overlap: _,
            exact_cigar_dlen_match: _,
            somatic_continue_after_bad_var: _,
            adaptor_all_consensus_dirs: _,
            canonical_sv_vcf_anchoring: _,
            paired_somatic_amplicon: _,
            cigar_strip_outer_hard_clips: _,
            nonnegative_subtracted_means: _,
            reconcile_strand_and_hq_sums: _,
            reconcile_rd_vd_dp: _,
            sanitize_iupac_alt_alleles: _,
            sv_respect_min_len: _,
            pileup_preserve_shifted_ref: _,
            recompute_vartype_after_adj_complex: _,
            strict_vcf_ad_number_r: _,
            omit_nonsv_vcf_end: _,
            canonical_vcf_gt: _,
            sclip_majority_count_first: _,
            mate_overlap_both_strands: _,
            canonical_vcf_complex_left_align: _,
            somatic_reconcile_split_alleles: _,
            adj_snv_full_sclip_match: _,
            indel_only_shift3: _,
            somatic_loh_homozygous_alt: _,
            mnp_exact_right_fold: _,
            strict_unspanned_lgins_stitch: _,
            consensus_bam_compat: _,
            insertion_hicov_and_local_amp_dp: _,
            mnp_cis_haplotype_phasing: _,
            complex_indel_and_lgins_concordance: _,
            spliced_overhang_and_homopolymer_filter: _,
            somatic_multiallelic_loh_rescue: _,
            continuous_pstd_qstd: _,
            sv_downstream_vcf_interop: _,
            tile_span_100k: _,
            consensus_n_exempt_with_include_n: _,
            complex_non_conflicting_ref_depth: _,
            pileup_left_align_sort_and_seam: _,
            cigar_rescue_anchored_dual_sclip: _,
            cigar_mnv_no_plus5_qcliff: _,
            somatic_is_noise_indel_strong: _,
            paired_pstd_respects_vcf_filter: _,
            adjust_mnp_sclip_min_span_support: _,
            sv_filter_proper_pair_and_dovetail_dup: _,
            sv_filter_weak_unpaired_split_inv: _,
            hi_check_bounded_by_af: _,
            sv_filter_long_unpaired_split_inv: _,
            somatic_likely_requires_tumor_af_gt_normal: _,
            sv_rescan_sink_guard: _,
            homopolymer_indel_noise_model: _,
            hybrid_multi_platform: _,
            soft_filter_pre_vcf_drops: _,
            orientation_bias_rc_deamination_coupling: _,
        } = COMPAT_OFF;

        [
            CompatSwitchSpec {
                index: 0,
                name: "sanitize_sample_info",
                get: |p| p.sanitize_sample_info,
                set: |p, v| p.sanitize_sample_info = v,
            },
            CompatSwitchSpec {
                index: 1,
                name: "standard_dup_symbolic_alt",
                get: |p| p.standard_dup_symbolic_alt,
                set: |p, v| p.standard_dup_symbolic_alt = v,
            },
            CompatSwitchSpec {
                index: 2,
                name: "shift3_3prime_alleles",
                get: |p| p.shift3_3prime_alleles,
                set: |p, v| p.shift3_3prime_alleles = v,
            },
            CompatSwitchSpec {
                index: 3,
                name: "strict_region_bounds",
                get: |p| p.strict_region_bounds,
                set: |p, v| p.strict_region_bounds = v,
            },
            CompatSwitchSpec {
                index: 4,
                name: "suppress_pileup_sentinels",
                get: |p| p.suppress_pileup_sentinels,
                set: |p, v| p.suppress_pileup_sentinels = v,
            },
            CompatSwitchSpec {
                index: 5,
                name: "live_duprate",
                get: |p| p.live_duprate,
                set: |p, v| p.live_duprate = v,
            },
            CompatSwitchSpec {
                index: 6,
                name: "preserve_mixed_sex_contigs",
                get: |p| p.preserve_mixed_sex_contigs,
                set: |p, v| p.preserve_mixed_sex_contigs = v,
            },
            CompatSwitchSpec {
                index: 7,
                name: "cigar_homopolymer_merge",
                get: |p| p.cigar_homopolymer_merge,
                set: |p, v| p.cigar_homopolymer_merge = v,
            },
            CompatSwitchSpec {
                index: 8,
                name: "eqx_cigar_read_length",
                get: |p| p.eqx_cigar_read_length,
                set: |p, v| p.eqx_cigar_read_length = v,
            },
            CompatSwitchSpec {
                index: 9,
                name: "preserve_discordant_svs",
                get: |p| p.preserve_discordant_svs,
                set: |p, v| p.preserve_discordant_svs = v,
            },
            CompatSwitchSpec {
                index: 10,
                name: "mark_dup_sv_inclusive_end",
                get: |p| p.mark_dup_sv_inclusive_end,
                set: |p, v| p.mark_dup_sv_inclusive_end = v,
            },
            CompatSwitchSpec {
                index: 11,
                name: "sv_lazy_mate_pileup",
                get: |p| p.sv_lazy_mate_pileup,
                set: |p, v| p.sv_lazy_mate_pileup = v,
            },
            CompatSwitchSpec {
                index: 12,
                name: "exact_binary_half_even",
                get: |p| p.exact_binary_half_even,
                set: |p, v| p.exact_binary_half_even = v,
            },
            CompatSwitchSpec {
                index: 13,
                name: "reconcile_vd_dp",
                get: |p| p.reconcile_vd_dp,
                set: |p, v| p.reconcile_vd_dp = v,
            },
            CompatSwitchSpec {
                index: 14,
                name: "coordinate_sorted_vars",
                get: |p| p.coordinate_sorted_vars,
                set: |p, v| p.coordinate_sorted_vars = v,
            },
            CompatSwitchSpec {
                index: 15,
                name: "exact_35_overlap",
                get: |p| p.exact_35_overlap,
                set: |p, v| p.exact_35_overlap = v,
            },
            CompatSwitchSpec {
                index: 16,
                name: "exact_cigar_dlen_match",
                get: |p| p.exact_cigar_dlen_match,
                set: |p, v| p.exact_cigar_dlen_match = v,
            },
            CompatSwitchSpec {
                index: 17,
                name: "somatic_continue_after_bad_var",
                get: |p| p.somatic_continue_after_bad_var,
                set: |p, v| p.somatic_continue_after_bad_var = v,
            },
            CompatSwitchSpec {
                index: 18,
                name: "adaptor_all_consensus_dirs",
                get: |p| p.adaptor_all_consensus_dirs,
                set: |p, v| p.adaptor_all_consensus_dirs = v,
            },
            CompatSwitchSpec {
                index: 19,
                name: "canonical_sv_vcf_anchoring",
                get: |p| p.canonical_sv_vcf_anchoring,
                set: |p, v| p.canonical_sv_vcf_anchoring = v,
            },
            CompatSwitchSpec {
                index: 20,
                name: "paired_somatic_amplicon",
                get: |p| p.paired_somatic_amplicon,
                set: |p, v| p.paired_somatic_amplicon = v,
            },
            CompatSwitchSpec {
                index: 21,
                name: "cigar_strip_outer_hard_clips",
                get: |p| p.cigar_strip_outer_hard_clips,
                set: |p, v| p.cigar_strip_outer_hard_clips = v,
            },
            CompatSwitchSpec {
                index: 22,
                name: "nonnegative_subtracted_means",
                get: |p| p.nonnegative_subtracted_means,
                set: |p, v| p.nonnegative_subtracted_means = v,
            },
            CompatSwitchSpec {
                index: 23,
                name: "reconcile_strand_and_hq_sums",
                get: |p| p.reconcile_strand_and_hq_sums,
                set: |p, v| p.reconcile_strand_and_hq_sums = v,
            },
            CompatSwitchSpec {
                index: 24,
                name: "reconcile_rd_vd_dp",
                get: |p| p.reconcile_rd_vd_dp,
                set: |p, v| p.reconcile_rd_vd_dp = v,
            },
            CompatSwitchSpec {
                index: 25,
                name: "sanitize_iupac_alt_alleles",
                get: |p| p.sanitize_iupac_alt_alleles,
                set: |p, v| p.sanitize_iupac_alt_alleles = v,
            },
            CompatSwitchSpec {
                index: 26,
                name: "sv_respect_min_len",
                get: |p| p.sv_respect_min_len,
                set: |p, v| p.sv_respect_min_len = v,
            },
            CompatSwitchSpec {
                index: 27,
                name: "pileup_preserve_shifted_ref",
                get: |p| p.pileup_preserve_shifted_ref,
                set: |p, v| p.pileup_preserve_shifted_ref = v,
            },
            CompatSwitchSpec {
                index: 28,
                name: "recompute_vartype_after_adj_complex",
                get: |p| p.recompute_vartype_after_adj_complex,
                set: |p, v| p.recompute_vartype_after_adj_complex = v,
            },
            CompatSwitchSpec {
                index: 29,
                name: "strict_vcf_ad_number_r",
                get: |p| p.strict_vcf_ad_number_r,
                set: |p, v| p.strict_vcf_ad_number_r = v,
            },
            CompatSwitchSpec {
                index: 30,
                name: "omit_nonsv_vcf_end",
                get: |p| p.omit_nonsv_vcf_end,
                set: |p, v| p.omit_nonsv_vcf_end = v,
            },
            CompatSwitchSpec {
                index: 31,
                name: "canonical_vcf_gt",
                get: |p| p.canonical_vcf_gt,
                set: |p, v| p.canonical_vcf_gt = v,
            },
            CompatSwitchSpec {
                index: 32,
                name: "sclip_majority_count_first",
                get: |p| p.sclip_majority_count_first,
                set: |p, v| p.sclip_majority_count_first = v,
            },
            CompatSwitchSpec {
                index: 33,
                name: "mate_overlap_both_strands",
                get: |p| p.mate_overlap_both_strands,
                set: |p, v| p.mate_overlap_both_strands = v,
            },
            CompatSwitchSpec {
                index: 34,
                name: "canonical_vcf_complex_left_align",
                get: |p| p.canonical_vcf_complex_left_align,
                set: |p, v| p.canonical_vcf_complex_left_align = v,
            },
            CompatSwitchSpec {
                index: 35,
                name: "somatic_reconcile_split_alleles",
                get: |p| p.somatic_reconcile_split_alleles,
                set: |p, v| p.somatic_reconcile_split_alleles = v,
            },
            CompatSwitchSpec {
                index: 36,
                name: "adj_snv_full_sclip_match",
                get: |p| p.adj_snv_full_sclip_match,
                set: |p, v| p.adj_snv_full_sclip_match = v,
            },
            CompatSwitchSpec {
                index: 37,
                name: "indel_only_shift3",
                get: |p| p.indel_only_shift3,
                set: |p, v| p.indel_only_shift3 = v,
            },
            CompatSwitchSpec {
                index: 38,
                name: "somatic_loh_homozygous_alt",
                get: |p| p.somatic_loh_homozygous_alt,
                set: |p, v| p.somatic_loh_homozygous_alt = v,
            },
            CompatSwitchSpec {
                index: 39,
                name: "mnp_exact_right_fold",
                get: |p| p.mnp_exact_right_fold,
                set: |p, v| p.mnp_exact_right_fold = v,
            },
            CompatSwitchSpec {
                index: 40,
                name: "strict_unspanned_lgins_stitch",
                get: |p| p.strict_unspanned_lgins_stitch,
                set: |p, v| p.strict_unspanned_lgins_stitch = v,
            },
            CompatSwitchSpec {
                index: 41,
                name: "consensus_bam_compat",
                get: |p| p.consensus_bam_compat,
                set: |p, v| p.consensus_bam_compat = v,
            },
            CompatSwitchSpec {
                index: 42,
                name: "insertion_hicov_and_local_amp_dp",
                get: |p| p.insertion_hicov_and_local_amp_dp,
                set: |p, v| p.insertion_hicov_and_local_amp_dp = v,
            },
            CompatSwitchSpec {
                index: 43,
                name: "mnp_cis_haplotype_phasing",
                get: |p| p.mnp_cis_haplotype_phasing,
                set: |p, v| p.mnp_cis_haplotype_phasing = v,
            },
            CompatSwitchSpec {
                index: 44,
                name: "complex_indel_and_lgins_concordance",
                get: |p| p.complex_indel_and_lgins_concordance,
                set: |p, v| p.complex_indel_and_lgins_concordance = v,
            },
            CompatSwitchSpec {
                index: 45,
                name: "spliced_overhang_and_homopolymer_filter",
                get: |p| p.spliced_overhang_and_homopolymer_filter,
                set: |p, v| p.spliced_overhang_and_homopolymer_filter = v,
            },
            CompatSwitchSpec {
                index: 46,
                name: "somatic_multiallelic_loh_rescue",
                get: |p| p.somatic_multiallelic_loh_rescue,
                set: |p, v| p.somatic_multiallelic_loh_rescue = v,
            },
            CompatSwitchSpec {
                index: 47,
                name: "continuous_pstd_qstd",
                get: |p| p.continuous_pstd_qstd,
                set: |p, v| p.continuous_pstd_qstd = v,
            },
            CompatSwitchSpec {
                index: 48,
                name: "sv_downstream_vcf_interop",
                get: |p| p.sv_downstream_vcf_interop,
                set: |p, v| p.sv_downstream_vcf_interop = v,
            },
            CompatSwitchSpec {
                index: 49,
                name: "tile_span_100k",
                get: |p| p.tile_span_100k,
                set: |p, v| p.tile_span_100k = v,
            },
            CompatSwitchSpec {
                index: 50,
                name: "consensus_n_exempt_with_include_n",
                get: |p| p.consensus_n_exempt_with_include_n,
                set: |p, v| p.consensus_n_exempt_with_include_n = v,
            },
            CompatSwitchSpec {
                index: 51,
                name: "complex_non_conflicting_ref_depth",
                get: |p| p.complex_non_conflicting_ref_depth,
                set: |p, v| p.complex_non_conflicting_ref_depth = v,
            },
            CompatSwitchSpec {
                index: 52,
                name: "pileup_left_align_sort_and_seam",
                get: |p| p.pileup_left_align_sort_and_seam,
                set: |p, v| p.pileup_left_align_sort_and_seam = v,
            },
            CompatSwitchSpec {
                index: 53,
                name: "cigar_rescue_anchored_dual_sclip",
                get: |p| p.cigar_rescue_anchored_dual_sclip,
                set: |p, v| p.cigar_rescue_anchored_dual_sclip = v,
            },
            CompatSwitchSpec {
                index: 54,
                name: "cigar_mnv_no_plus5_qcliff",
                get: |p| p.cigar_mnv_no_plus5_qcliff,
                set: |p, v| p.cigar_mnv_no_plus5_qcliff = v,
            },
            CompatSwitchSpec {
                index: 55,
                name: "somatic_is_noise_indel_strong",
                get: |p| p.somatic_is_noise_indel_strong,
                set: |p, v| p.somatic_is_noise_indel_strong = v,
            },
            CompatSwitchSpec {
                index: 56,
                name: "paired_pstd_respects_vcf_filter",
                get: |p| p.paired_pstd_respects_vcf_filter,
                set: |p, v| p.paired_pstd_respects_vcf_filter = v,
            },
            CompatSwitchSpec {
                index: 57,
                name: "adjust_mnp_sclip_min_span_support",
                get: |p| p.adjust_mnp_sclip_min_span_support,
                set: |p, v| p.adjust_mnp_sclip_min_span_support = v,
            },
            CompatSwitchSpec {
                index: 58,
                name: "sv_filter_proper_pair_and_dovetail_dup",
                get: |p| p.sv_filter_proper_pair_and_dovetail_dup,
                set: |p, v| p.sv_filter_proper_pair_and_dovetail_dup = v,
            },
            CompatSwitchSpec {
                index: 59,
                name: "sv_filter_weak_unpaired_split_inv",
                get: |p| p.sv_filter_weak_unpaired_split_inv,
                set: |p, v| p.sv_filter_weak_unpaired_split_inv = v,
            },
            CompatSwitchSpec {
                index: 60,
                name: "hi_check_bounded_by_af",
                get: |p| p.hi_check_bounded_by_af,
                set: |p, v| p.hi_check_bounded_by_af = v,
            },
            CompatSwitchSpec {
                index: 61,
                name: "sv_filter_long_unpaired_split_inv",
                get: |p| p.sv_filter_long_unpaired_split_inv,
                set: |p, v| p.sv_filter_long_unpaired_split_inv = v,
            },
            CompatSwitchSpec {
                index: 62,
                name: "somatic_likely_requires_tumor_af_gt_normal",
                get: |p| p.somatic_likely_requires_tumor_af_gt_normal,
                set: |p, v| p.somatic_likely_requires_tumor_af_gt_normal = v,
            },
            CompatSwitchSpec {
                index: 63,
                name: "sv_rescan_sink_guard",
                get: |p| p.sv_rescan_sink_guard,
                set: |p, v| p.sv_rescan_sink_guard = v,
            },
            CompatSwitchSpec {
                index: 64,
                name: "homopolymer_indel_noise_model",
                get: |p| p.homopolymer_indel_noise_model,
                set: |p, v| p.homopolymer_indel_noise_model = v,
            },
            CompatSwitchSpec {
                index: 65,
                name: "hybrid_multi_platform",
                get: |p| p.hybrid_multi_platform,
                set: |p, v| p.hybrid_multi_platform = v,
            },
            CompatSwitchSpec {
                index: 66,
                name: "soft_filter_pre_vcf_drops",
                get: |p| p.soft_filter_pre_vcf_drops,
                set: |p, v| p.soft_filter_pre_vcf_drops = v,
            },
            CompatSwitchSpec {
                index: 67,
                name: "orientation_bias_rc_deamination_coupling",
                get: |p| p.orientation_bias_rc_deamination_coupling,
                set: |p, v| p.orientation_bias_rc_deamination_coupling = v,
            },
        ]
    }

    /// Construct a [`CompatProfile`] with `target = CompatTarget::Off` and only switch `index` enabled.
    pub fn only_switch(index: usize) -> Option<Self> {
        let switches = Self::all_switches();
        let spec = switches.get(index)?;
        let mut p = COMPAT_VARDICTJAVA_1_8_3;
        p.target = CompatTarget::Off;
        (spec.set)(&mut p, true);
        Some(p)
    }

    /// Construct a [`CompatProfile`] from [`COMPAT_OFF`] with only switch `index` disabled.
    pub fn without_switch(index: usize) -> Option<Self> {
        let switches = Self::all_switches();
        let spec = switches.get(index)?;
        let mut p = COMPAT_OFF;
        (spec.set)(&mut p, false);
        Some(p)
    }

    /// Construct a [`CompatProfile`] from a [`COMPAT_SWITCH_COUNT`]-bit bitmask (`bit i` controls switch `i`).
    pub fn from_mask(mask: u128) -> Self {
        let active_mask = mask & ((1u128 << COMPAT_SWITCH_COUNT) - 1);
        let mut p = COMPAT_VARDICTJAVA_1_8_3;
        p.target = if active_mask == 0 {
            CompatTarget::VardictJava183
        } else {
            CompatTarget::Off
        };
        for spec in Self::all_switches() {
            (spec.set)(&mut p, ((mask >> spec.index) & 1) != 0);
        }
        p
    }
}

/// Parse a `--compat <TARGET>` string into [`CompatTarget`].
///
/// # Errors
///
/// Returns [`crate::types::VardictError::Unsupported`] (`Err(VardictError::Unsupported(...))`)
/// when `raw` is not a recognized compatibility target (`vardictjava`, `vardictjava-1.8.3`,
/// `1.8.3`, `v1.1`, `1.1`, `v1.2`, `1.2`, `v1.3`, `1.3`, or `off`).
pub fn parse_compat_target(raw: &str) -> Result<CompatTarget, crate::types::VardictError> {
    let trimmed = raw.trim();
    if trimmed.eq_ignore_ascii_case("vardictjava")
        || trimmed.eq_ignore_ascii_case("vardictjava-1.8.3")
        || trimmed == "1.8.3"
    {
        Ok(CompatTarget::VardictJava183)
    } else if trimmed.eq_ignore_ascii_case("v1.1") || trimmed == "1.1" {
        Ok(CompatTarget::V1_1)
    } else if trimmed.eq_ignore_ascii_case("v1.2") || trimmed == "1.2" {
        Ok(CompatTarget::V1_2)
    } else if trimmed.eq_ignore_ascii_case("v1.3") || trimmed == "1.3" {
        Ok(CompatTarget::V1_3)
    } else if trimmed.eq_ignore_ascii_case("off") {
        Ok(CompatTarget::Off)
    } else {
        Err(crate::types::VardictError::Unsupported(format!(
            "--compat {raw} not supported; expected 'vardictjava' (or 'vardictjava-1.8.3' / '1.8.3'), 'v1.1' (or '1.1'), 'v1.2' (or '1.2'), 'v1.3' (or '1.3'), or 'off'"
        )))
    }
}

/// Default region tile halo (`500 bp`, `M-DOCUMENTED-MAGIC`) for short-read and default calling.
pub const SHORT_READ_TILE_HALO_BP: u32 = 500;

/// Region tile halo (`25,000 bp`, `M-DOCUMENTED-MAGIC`) for long-read presets (`--preset hifi|ont`).
pub const LONG_READ_TILE_HALO_BP: u32 = 25_000;

/// Minimum region tile halo (`3,000 bp`, `M-DOCUMENTED-MAGIC`) for `--sv=local|graph|full`.
///
/// Ensures `1,024 bp` local assembly windows and flanking read pairs straddling tile seams
/// retain complete breakpoint support.
pub const SV_LOCAL_TILE_HALO_BP: u32 = 3_000;

/// Split-tile coordinate seam holdback halo (`32,768 bp`, `M-DOCUMENTED-MAGIC`) for short-read
/// calling (`Switch 35` / `Switch 36` cross-seam indel roll and split-allele reconciliation).
pub const SHORT_READ_SPLIT_TILE_SEAM_HALO_BP: i32 = 32_768;

/// Split-tile coordinate seam holdback halo (`163,840 bp` = `160 kbp`, `M-DOCUMENTED-MAGIC`)
/// for long-read presets (`--preset hifi|ont`).
pub const LONG_READ_SPLIT_TILE_SEAM_HALO_BP: i32 = 163_840;

/// Clinical short-read and long-read workflow preset selector (`--preset <PRESET>`, Issues #94, #96).
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WorkflowPreset {
    /// 30x-100x germline whole-genome sequencing (`--preset wgs`).
    Wgs,
    /// Paired tumor-normal whole-genome somatic sequencing (`--preset somatic`, Issue #262).
    Somatic,
    /// 100x-500x germline or somatic whole-exome / broad capture sequencing (`--preset wes`).
    Wes,
    /// Targeted PCR or single-primer extension amplicon panels (`--preset amplicon`).
    Amplicon,
    /// 1,000x-50,000x liquid biopsy / cfDNA hybrid capture & UMI consensus (`--preset ctdna`).
    Ctdna,
    /// PacBio HiFi Revio / Sequel IIe CCS long-read sequencing (`--preset hifi`).
    Hifi,
    /// Oxford Nanopore Simplex / Duplex R10.4.1 Dorado long-read sequencing (`--preset ont`).
    Ont,
    /// Ultima Genomics UG100 flow-based single-end WGS (`--preset ultima`).
    Ultima,
}

impl WorkflowPreset {
    /// Canonical lowercase CLI token for this preset.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Wgs => "wgs",
            Self::Somatic => "somatic",
            Self::Wes => "wes",
            Self::Amplicon => "amplicon",
            Self::Ctdna => "ctdna",
            Self::Hifi => "hifi",
            Self::Ont => "ont",
            Self::Ultima => "ultima",
        }
    }
}

impl std::fmt::Display for WorkflowPreset {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

impl std::str::FromStr for WorkflowPreset {
    type Err = crate::types::VardictError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        parse_workflow_preset(s)
    }
}

/// Parse a `--preset <PRESET>` string into [`WorkflowPreset`] (`AR-11`, `Issue #96`, `Issue #232`, `Issue #262`).
///
/// # Errors
///
/// - Returns [`crate::types::VardictError::Parse`] if `raw` contains ASCII control characters
///   (`< 0x20` or `0x7F`) or is not one of `wgs`, `somatic`, `wes`, `amplicon`, `ctdna`, `hifi`, `ont`, or `ultima`.
pub fn parse_workflow_preset(raw: &str) -> Result<WorkflowPreset, crate::types::VardictError> {
    let invalid_preset_err = |input: &str| {
        let sanitized =
            crate::util::SanitizedBytes(input.as_bytes().get(..64).unwrap_or(input.as_bytes()));
        crate::types::VardictError::Parse(format!(
            "Invalid --preset '{sanitized}': expected 'wgs', 'somatic', 'wes', 'amplicon', 'ctdna', 'hifi', 'ont', or 'ultima'"
        ))
    };
    if raw.bytes().any(|b| b < 0x20 || b == 0x7F) {
        return Err(invalid_preset_err(raw));
    }
    let trimmed = raw.trim_matches(' ');
    if trimmed.eq_ignore_ascii_case("wgs") {
        Ok(WorkflowPreset::Wgs)
    } else if trimmed.eq_ignore_ascii_case("somatic") {
        Ok(WorkflowPreset::Somatic)
    } else if trimmed.eq_ignore_ascii_case("wes") {
        Ok(WorkflowPreset::Wes)
    } else if trimmed.eq_ignore_ascii_case("amplicon") {
        Ok(WorkflowPreset::Amplicon)
    } else if trimmed.eq_ignore_ascii_case("ctdna") {
        Ok(WorkflowPreset::Ctdna)
    } else if trimmed.eq_ignore_ascii_case("hifi") {
        Ok(WorkflowPreset::Hifi)
    } else if trimmed.eq_ignore_ascii_case("ont") {
        Ok(WorkflowPreset::Ont)
    } else if trimmed.eq_ignore_ascii_case("ultima") {
        Ok(WorkflowPreset::Ultima)
    } else {
        Err(invalid_preset_err(raw))
    }
}

pub use crate::orientation::OrientationBiasMode;

/// Configuration for `F1R2`/`F2R1` read-pair orientation-bias VCF annotation and filtering
/// (`--orientation-bias[=MAX_AF:MIN_SOB:MAX_OBP|learn[:MAX_FDR]|annotate|off]`, `Issue #96`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OrientationBiasConfig {
    /// Exclusive upper `AF` threshold (`af_r < max_af`; default: `0.10`) for [`OrientationBiasMode::Fixed`].
    pub max_af: f64,
    /// Inclusive lower symmetric orientation-bias threshold (`sob_r >= min_sob`; default: `0.80`) for [`OrientationBiasMode::Fixed`].
    pub min_sob: f64,
    /// Exclusive upper Fisher two-sided `OBP` threshold (`obp_r < max_obp`; default: `0.01`) for [`OrientationBiasMode::Fixed`].
    pub max_obp: f64,
    /// Operating mode (`Off`, `Fixed`, `AnnotateOnly`, or `Learned { max_fdr }`).
    pub mode: OrientationBiasMode,
}

impl Default for OrientationBiasConfig {
    #[inline]
    fn default() -> Self {
        Self {
            max_af: 0.10,
            min_sob: 0.80,
            max_obp: 0.01,
            mode: OrientationBiasMode::Fixed,
        }
    }
}

impl OrientationBiasConfig {
    /// Explicitly disabled configuration (`--orientation-bias=off`), overriding preset defaults.
    #[inline]
    pub const fn off() -> Self {
        Self {
            max_af: 0.10,
            min_sob: 0.80,
            max_obp: 0.01,
            mode: OrientationBiasMode::Off,
        }
    }

    /// Annotation-only configuration (`--orientation-bias=annotate`): emits `OBP`, `SOB`,
    /// `F1R2`, and `F2R1` without stamping `FILTER=OrientationBias`.
    #[inline]
    pub const fn annotate() -> Self {
        Self {
            max_af: 0.10,
            min_sob: 0.80,
            max_obp: 0.01,
            mode: OrientationBiasMode::AnnotateOnly,
        }
    }

    /// Sample-adaptive `NetAsym` 12-channel MAP EM configuration (`--orientation-bias=learn`,
    /// default in `--preset wes|ctdna`) with `max_fdr = 0.05`.
    #[inline]
    pub const fn learned() -> Self {
        Self::learned_with_fdr(crate::orientation::DEFAULT_LEARNED_MAX_FDR)
    }

    /// Sample-adaptive `NetAsym` 12-channel MAP EM configuration with custom `max_fdr` (`--orientation-bias=learn:MAX_FDR`).
    #[inline]
    pub const fn learned_with_fdr(max_fdr: f64) -> Self {
        Self {
            max_af: 0.10,
            min_sob: 0.80,
            max_obp: 0.01,
            mode: OrientationBiasMode::Learned { max_fdr },
        }
    }

    /// Returns `true` unless `mode` is [`OrientationBiasMode::Off`].
    #[inline]
    pub const fn is_active(&self) -> bool {
        !matches!(self.mode, OrientationBiasMode::Off)
    }

    /// Returns `true` when `##FILTER=<ID=OrientationBias,...>` and `FILTER=OrientationBias` are enabled.
    #[inline]
    pub const fn filter_enabled(&self) -> bool {
        matches!(
            self.mode,
            OrientationBiasMode::Fixed | OrientationBiasMode::Learned { .. }
        )
    }

    /// Returns `true` when `mode` is [`OrientationBiasMode::Learned`].
    #[inline]
    pub const fn is_learned(&self) -> bool {
        matches!(self.mode, OrientationBiasMode::Learned { .. })
    }
}

impl std::fmt::Display for OrientationBiasConfig {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.mode {
            OrientationBiasMode::Off => f.write_str("off"),
            OrientationBiasMode::AnnotateOnly => f.write_str("annotate"),
            OrientationBiasMode::Learned { max_fdr } => {
                if max_fdr.to_bits() == crate::orientation::DEFAULT_LEARNED_MAX_FDR.to_bits() {
                    f.write_str("learn")
                } else {
                    write!(f, "learn:{max_fdr}")
                }
            }
            OrientationBiasMode::Fixed => {
                if *self == Self::default() {
                    f.write_str("0.10:0.80:0.01")
                } else {
                    write!(f, "{}:{}:{}", self.max_af, self.min_sob, self.max_obp)
                }
            }
        }
    }
}

impl std::str::FromStr for OrientationBiasConfig {
    type Err = crate::types::VardictError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        parse_orientation_bias_spec(s)
    }
}

/// Parse a `--orientation-bias[=SPEC]` argument into [`OrientationBiasConfig`].
///
/// Accepts case-insensitive `"off"`, `"annotate"`, `"learn"`, `"learn:<MAX_FDR>"`, or
/// exact 3-part `"MAX_AF:MIN_SOB:MAX_OBP"` where each float component is finite in `[0.0, 1.0]`.
///
/// # Errors
///
/// Returns [`crate::types::VardictError::Parse`] on empty, control-character, malformed,
/// non-finite (`NaN`/`inf`), or out-of-range (`< 0.0` or `> 1.0`) inputs.
pub fn parse_orientation_bias_spec(
    s: &str,
) -> Result<OrientationBiasConfig, crate::types::VardictError> {
    let invalid_err = |input: &str| {
        let sanitized =
            crate::util::SanitizedBytes(input.as_bytes().get(..64).unwrap_or(input.as_bytes()));
        crate::types::VardictError::Parse(format!(
            "Invalid --orientation-bias '{sanitized}': expected 'MAX_AF:MIN_SOB:MAX_OBP', 'learn[:MAX_FDR]', 'annotate', or 'off' with finite values in [0.0, 1.0]"
        ))
    };
    if s.is_empty() || s.bytes().any(|b| b < 0x20 || b == 0x7F) {
        return Err(invalid_err(s));
    }
    if s.eq_ignore_ascii_case("off") {
        return Ok(OrientationBiasConfig::off());
    }
    if s.eq_ignore_ascii_case("annotate") {
        return Ok(OrientationBiasConfig::annotate());
    }
    if s.eq_ignore_ascii_case("learn") {
        return Ok(OrientationBiasConfig::learned());
    }
    let parse_unit = |tok: &str| -> Result<f64, crate::types::VardictError> {
        let (val, _) = validate_vcf_nonneg_float_token(tok).map_err(|_| invalid_err(s))?;
        if val > 1.0 {
            return Err(invalid_err(s));
        }
        Ok(val)
    };
    if let Some((lhs, rhs)) = s.split_once(':') {
        if lhs.eq_ignore_ascii_case("learn") {
            return Ok(OrientationBiasConfig::learned_with_fdr(parse_unit(rhs)?));
        }
    }
    let mut parts = s.split(':');
    let (Some(p_af), Some(p_sob), Some(p_obp), None) =
        (parts.next(), parts.next(), parts.next(), parts.next())
    else {
        return Err(invalid_err(s));
    };
    Ok(OrientationBiasConfig {
        max_af: parse_unit(p_af)?,
        min_sob: parse_unit(p_sob)?,
        max_obp: parse_unit(p_obp)?,
        mode: OrientationBiasMode::Fixed,
    })
}

/// Structural variant calling engine selector (`--sv[=local|graph|full|off]`).
///
/// Default is [`Self::Legacy`], preserving 100% VarDictJava v1.8.3 / existing SV calling
/// behavior with zero output or header changes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SvMode {
    /// Default legacy SV calling engine (100% backward-compatible; emits no `##VarDictRustSv` header).
    #[default]
    Legacy,
    /// Explicitly disable SV calling (`--sv=off`; equivalent to `-U` / `--nosv`; emits no `##VarDictRustSv` header).
    Off,
    /// New unified SV engine — local split/clip/indel stage only (`--sv=local`; requires `--compat=off`).
    Local,
    /// New unified SV engine — local + assembly/graph stage (`--sv=graph`; requires `--compat=off`).
    Graph,
    /// New unified SV engine — full local + assembly/graph + long-range/BND pipeline (`--sv=full` or bare `--sv`; requires `--compat=off`).
    Full,
}

impl SvMode {
    /// Returns `true` when the new unified SV engine is enabled (`Local`, `Graph`, or `Full`).
    #[inline]
    pub const fn is_new_engine(self) -> bool {
        matches!(self, Self::Local | Self::Graph | Self::Full)
    }

    /// Returns `true` when assembly/graph SV reconstruction is enabled (`Graph` or `Full`).
    #[inline]
    pub const fn is_graph_enabled(self) -> bool {
        matches!(self, Self::Graph | Self::Full)
    }

    /// Value for the VCF `##VarDictRustSv=mode=<label>` metadata line (`None` for `Legacy`/`Off`).
    #[inline]
    pub const fn header_label(self) -> Option<&'static str> {
        match self {
            Self::Legacy | Self::Off => None,
            Self::Local => Some("local"),
            Self::Graph => Some("graph"),
            Self::Full => Some("full"),
        }
    }

    /// Canonical lowercase name of this mode.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Legacy => "legacy",
            Self::Off => "off",
            Self::Local => "local",
            Self::Graph => "graph",
            Self::Full => "full",
        }
    }
}

impl std::fmt::Display for SvMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

impl std::str::FromStr for SvMode {
    type Err = crate::types::VardictError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        parse_sv_mode(s)
    }
}

/// Parse a `--sv[=local|graph|full|off]` argument into [`SvMode`].
///
/// Accepts case-insensitive `"local"`, `"graph"`, `"full"`, or `"off"`.
///
/// # Errors
///
/// Returns [`crate::types::VardictError::Parse`] on empty, control-character, or
/// unrecognized inputs (including `"legacy"`).
pub fn parse_sv_mode(s: &str) -> Result<SvMode, crate::types::VardictError> {
    let invalid_err = |input: &str| {
        let sanitized =
            crate::util::SanitizedBytes(input.as_bytes().get(..64).unwrap_or(input.as_bytes()));
        crate::types::VardictError::Parse(format!(
            "Invalid --sv '{sanitized}': expected 'local', 'graph', 'full', or 'off'"
        ))
    };
    if s.is_empty() || s.bytes().any(|b| b < 0x20 || b == 0x7F) {
        return Err(invalid_err(s));
    }
    if s.eq_ignore_ascii_case("local") {
        Ok(SvMode::Local)
    } else if s.eq_ignore_ascii_case("graph") {
        Ok(SvMode::Graph)
    } else if s.eq_ignore_ascii_case("full") {
        Ok(SvMode::Full)
    } else if s.eq_ignore_ascii_case("off") {
        Ok(SvMode::Off)
    } else {
        Err(invalid_err(s))
    }
}

/// Central engine and `var2vcf` post-filter configuration struct.
///
/// Preserves all VarDictJava v1.8.3 (`Configuration.java`) and `var2vcf_*.pl` defaults;
/// constructed programmatically via [`Config::default()`] or from CLI arguments via
/// `Cli::to_config()` in the `vardictrust` binary crate.
#[derive(Debug, Clone)]
pub struct Config {
    pub exception_counter: std::sync::Arc<std::sync::atomic::AtomicUsize>,
    /// Reference FASTA path.
    pub reference: String,
    /// BAM/CRAM path(s). Somatic: "tumor.bam|normal.bam".
    pub bam: String,
    /// Allele frequency threshold (default: 0.01).
    pub freq: f64,
    /// Sample name(s).
    pub sample: String,
    /// True when `-N` was explicitly passed on the CLI (`Configuration.sample` != null before `initResources`).
    pub sample_explicit: bool,
    /// Region string (if -R provided).
    pub region: Option<String>,
    /// BED file path (positional).
    pub bed: Option<String>,
    /// Delimiter for BED files (default: "\t")
    pub delimiter: String,
    /// BED column indices (0-based internally).
    pub col_chr: usize,
    pub col_start: usize,
    pub col_end: usize,
    pub col_seg_start: usize,
    pub col_seg_end: usize,
    pub col_gene: Option<usize>,
    /// Track if column for chromosome was explicitly set
    pub column_for_chromosome: Option<usize>,
    /// Thread count.
    pub threads: usize,
    /// Local realignment (0 or 1).
    pub realign: u8,
    /// Minimum variant reads (default: 2).
    pub min_reads: u32,
    /// Base quality threshold (default: 22.5).
    pub base_qual: f64,
    /// Mapping quality filter.
    pub map_qual: Option<u32>,
    /// Read position filter (default: 5.0).
    pub read_pos: f64,
    /// Max mismatches (default: 8).
    pub max_mismatches: u32,
    /// True when `-m` was explicitly passed on the CLI (`false` in `Config::default()`).
    pub max_mismatches_explicit: bool,
    /// Minimum match+insertion read length; reads shorter are ignored (Java -M, default: 0).
    pub minmatch: u32,
    /// Low frequency threshold for somatic STATUS determination (default: 0.05, -V flag).
    pub lofreq: f64,
    /// Disable SV calling.
    pub no_sv: bool,
    /// Structural variant calling engine mode (`--sv[=local|graph|full|off]`; default: [`SvMode::Legacy`]).
    pub sv_mode: SvMode,
    /// SV minimum length (default: 1000).
    pub sv_min_len: u32,
    /// Emit intermediate .var instead of VCF.
    pub emit_intermediate: bool,
    /// Include Fisher p-value/OR columns.
    pub fisher: bool,
    /// Tile size for bounded memory (None = auto).
    pub tile_size: Option<u32>,
    /// Amplicon mode string (e.g. "10:0.95").
    pub amplicon: Option<String>,
    /// Single-primer amplicon mode (`-sp` / `--amplicon-single-primer`, ports `AstraZeneca-NGS/VarDictJava#303`).
    pub amplicon_single_primer: bool,

    // -- Additional flags added in T027-T032 --
    /// Extension for BED region (default: 0).
    pub extension: i32,
    /// Number of bases to extend for reads (default: 2).
    pub extension_nuc: i32,
    /// Shift indels to 3'-most alternative alignment (-3 / moveIndelsTo3).
    pub three_prime: bool,
    /// Minimum # of reads to call with (default: 2).
    pub min_reads_bias: u32,
    /// qratio threshold (default: 1.5).
    pub qratio: f64,
    /// MapQ for output (`Configuration.outputMapq: Double`, default: 0.0).
    pub out_mapq: f64,
    /// Indel size (default: 50).
    pub indel_size: u32,
    /// Zero-based BED coordinates.
    pub zero_based: bool,
    /// True when `-z` was explicitly supplied on the command line (`Configuration.isZeroBasedDefined()`).
    pub zero_based_defined: bool,
    /// SAM flag filter (default: 0x504).
    pub flag_filter: u32,
    /// Raw `-F` CLI string (`Configuration.samfilter: String`, default: `"0x504"`).
    pub samfilter_raw: String,
    /// SV parameters.
    pub sv_read_len: u32,
    pub sv_flanking: u32,
    pub sv_min_af: u32,
    pub max_region_len: u32,
    /// Mono/di frequency thresholds.
    pub mfreq: f64,
    pub nmfreq: f64,
    /// Chimeric read handling.
    pub chimeric: bool,
    /// Delete/dup variant handling.
    pub deldupvar: bool,
    /// Splice mode.
    pub splice: bool,
    /// Pileup-only mode.
    pub pileup: bool,
    /// Explicit `-p` row-ordering capability (`--pileup-sort`): monotonic `Start`
    /// order and split-tile seam holdback without activating any `CompatProfile`
    /// normalization switch (`Switch 3/15/35/37/38/53`). Requires `--emit-intermediate -p`.
    pub pileup_sort: bool,
    /// Debug mode (-D): append per-read debug columns to intermediate output.
    pub debug: bool,
    /// Debug print target.
    pub debug_print: Option<String>,
    /// CRISPR parameters.
    pub crispr_cutting_site: Option<i32>,
    pub crispr_flanking_size: Option<i32>,
    /// Column header output.
    pub column_header: bool,
    /// Dedup flag.
    pub dedup: bool,
    /// List of adaptor sequences.
    pub adaptor: Vec<String>,
    /// Verbose mode.
    pub verbose: bool,
    /// The literal -f value for the VCF writer's $Freq (var2vcf_valid.pl /
    /// var2vcf_paired.pl get it from their own command line, independent of the
    /// engine's pileup override that sets `freq` to -1, CmdParser.java:134-136).
    pub af_threshold: f64,
    /// True when `-f` was given as a non-`"0"` zero string (e.g. `-f 0.0` or `-f 0.00`),
    /// which is truthy in Perl (`var2vcf_valid.pl:21` `my $Freq = $opt_f ? $opt_f : 0.02;`)
    /// whereas `-f 0` (`"0"`) is falsy and falls back to `0.02`.
    pub af_threshold_truthy_zero: bool,
    /// Normalized raw CLI token supplied to `-f` / `--af-threshold` for verbatim `f$Freq`
    /// VCF header/FILTER formatting (`None` when `-f` was not explicitly passed;
    /// `AstraZeneca-NGS/VarDict@009e017`, `MHH-Bioinformatics-Hematology/vardictcpp#4`).
    pub af_threshold_raw: Option<String>,
    /// unique mode alignment enabled (-u)
    pub unique_mode_alignment_enabled: bool,
    /// unique mode second in pair enabled (-UN)
    pub unique_mode_second_in_pair_enabled: bool,
    /// Omit END tag in VCF output (matches var2vcf_valid.pl -E)
    pub omit_end_tag: bool,
    /// True only when `--no-end` (or `--noend`) was explicitly passed on the CLI
    /// (`false` in `Config::default()`, so symbolic SVs under `canonical_sv_vcf_anchoring`
    /// emit canonical VCF `INFO/END` unless `--no-end` / `--noend` was explicitly requested).
    pub vcf_no_end_explicit: bool,
    /// Include Ns in depth calculation (-K)
    pub include_n: bool,
    /// Opt-in output file path (`--output <PATH>`; plain file or `.gz`/`.bgz` BGZF).
    pub output_path: Option<String>,
    /// Write a Tabix (.tbi) index alongside a BGZF-compressed --output .vcf.gz file (--tbi / --index).
    pub index_output: bool,
    /// Opt-in JSON execution telemetry path (`--stats-json <PATH>`).
    pub stats_json_path: Option<String>,
    /// Trim bases after N bases from 5' end (`-T` / `--trim`, default: 0 = disabled).
    pub trim_bases_after: i32,
    /// Sample name regular expression (`-n`, with outer `/` stripped).
    pub sample_regexp: Option<String>,
    /// Write a CSI (`.csi`) index alongside a BGZF-compressed `--output .vcf.gz` file (`--csi`).
    pub index_csi: bool,
    /// Emit only PASS variants in VCF output (`--pass-only`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -S`).
    pub vcf_pass_only: bool,
    /// Disable germline rescue in paired somatic VCF filtering (`--paired-strict`, ports `var2vcf_paired.pl -M`).
    pub vcf_paired_strict: bool,
    /// Maximum p-value threshold for high-confidence somatic calls (`--vcf-pval`, default: 0.05, ports `var2vcf_paired.pl -P`).
    pub vcf_pval: f64,
    /// Normalized raw CLI token supplied to `--vcf-pval` for verbatim `P$PVAL` formatting (`None` when unset).
    pub vcf_pval_raw: Option<String>,
    /// Minimum split reads required for structural variants in single-sample VCF (`--min-splitreads`, default: 1, ports `var2vcf_valid.pl -T`).
    pub vcf_min_splitreads: i32,
    /// True when `--min-splitreads` was explicitly passed on the CLI (`var2vcf_valid.pl -T`).
    pub vcf_min_splitreads_explicit: bool,
    /// Enable the PSTD=0 single-position read filter in single-sample VCF output (`true` by default; `--no-pstd-filter` sets `false`, ports `var2vcf_valid.pl -P 0`).
    pub vcf_pstd_filter: bool,
    /// Opt-in VCF allele-frequency filter/GT threshold override (`--vcf-af`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -f`).
    pub vcf_af: Option<VcfThreshold<f64>>,
    /// Opt-in VCF minimum total read depth override (`--vcf-min-depth`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -d`).
    pub vcf_min_depth: Option<VcfThreshold<i32>>,
    /// Opt-in VCF minimum variant depth override (`--vcf-min-vd`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -v`).
    pub vcf_min_vd: Option<VcfThreshold<i32>>,
    /// Opt-in VCF minimum mean base quality override (`--vcf-qmean`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -q`).
    pub vcf_qmean: Option<VcfThreshold<f64>>,
    /// Opt-in VCF minimum mean mapping quality override (`--vcf-mapq`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -Q`).
    pub vcf_mapq: Option<VcfThreshold<f64>>,
    /// Opt-in VCF minimum mean read-position override (`--vcf-pmean`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -p`).
    pub vcf_pmean: Option<VcfThreshold<f64>>,
    /// Opt-in VCF minimum signal-to-noise (`qratio`) override (`--vcf-sn`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -o`).
    pub vcf_sn: Option<VcfThreshold<f64>>,
    /// Opt-in VCF maximum mean mismatches (`NM`) override (`--vcf-max-nm`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -m`).
    pub vcf_max_nm: Option<VcfThreshold<f64>>,
    /// Opt-in VCF homozygous `1/1` allele-frequency margin override (`--vcf-gt-freq`, `1 - AF < F`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -F`).
    pub vcf_gt_freq: Option<f64>,
    /// Opt-in VCF non-monomer MSI repeat-count threshold override (`--vcf-msi`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -I`).
    pub vcf_msi: Option<VcfThreshold<f64>>,
    /// Opt-in VCF SNV cluster window in bp (`--vcf-cluster-dist`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -c`).
    pub vcf_cluster_dist: Option<VcfThreshold<i32>>,
    /// Compatibility profile (`--compat=vardictjava|v1.1|v1.2|v1.3|off`; default: [`COMPAT_VARDICTJAVA_1_8_3`]).
    pub compat: CompatProfile,
    /// Optional clinical workflow preset (`--preset wgs|somatic|wes|amplicon|ctdna|hifi|ont|ultima`).
    pub preset: Option<WorkflowPreset>,
    /// Emit all alleles passing filters at the same locus in VCF output (`--vcf-all-alleles` / `--all-alleles`, ports `var2vcf_valid.pl` / `var2vcf_paired.pl -A`).
    pub vcf_all_alleles: bool,
    /// Annotate `F1R2`/`F2R1` read-pair orientation counts, `INFO/OBP` & `SOB`, and optionally apply `FILTER=OrientationBias` (`--orientation-bias[=MAX_AF:MIN_SOB:MAX_OBP|learn[:MAX_FDR]|annotate|off]`).
    pub orientation_bias: Option<OrientationBiasConfig>,
    /// Opt-in cis-CpG epigenetic annotation (`--methylation`, default: `false`), scanning `MM:Z`/`ML:B:C` tags within `±200 bp` of candidate variants to emit `FORMAT/METH` and `INFO/DMETH`.
    pub methylation: bool,
    /// Calibrated Beta-Binomial polymer-stutter VCF annotation (`INFO/ERRP`) and filtering (`FILTER=PolymerNoise`; `--noise-model[=MAX_ERRP|annotate|off]`, enabled by default in `Config::from_preset(Hifi | Ont | Ultima)`).
    pub noise_model: Option<crate::noise::NoiseModelConfig>,
    /// Opt-in somatic hotspot rescue & `INFO/HOTSPOT` annotation (`--hotspot[=<FILE|builtin|builtin-solid|builtin-heme>[:MIN_AF:MIN_VD]|off]`, `Policy B`).
    pub hotspot: Option<crate::hotspot::HotspotConfig>,
    /// Pre-validated shared [`crate::hotspot::HotspotCatalog`] populated once at pipeline startup when `hotspot.is_some()`.
    pub hotspot_catalog: Option<std::sync::Arc<crate::hotspot::HotspotCatalog>>,
    /// Pre-resolved multi-platform / hybrid execution plan (`Issue #261`, `Switch #66`).
    pub hybrid_plan: Option<std::sync::Arc<crate::hybrid::HybridPlan>>,
    /// True when the user supplied repeatable `--input` or explicit `tag=path` platform specs.
    pub has_explicit_platform_inputs: bool,
    /// True when `--noise-model=off` was passed explicitly (suppresses hybrid auto-activation).
    pub noise_model_explicit_off: bool,
    /// Pre-parsed single-sample/tumor `--input` specs preserving literal colons (`AR-17`, `Issue #261`).
    pub hybrid_bam1_inputs: Vec<crate::hybrid::TaggedBamPath>,
    /// Pre-parsed normal `--input` specs preserving literal colons (`AR-17`, `Issue #261`).
    pub hybrid_bam2_inputs: Vec<crate::hybrid::TaggedBamPath>,
    /// Opt-in per-run collector for `Issue #185` Gate G `FILTER=PreVcfDrop` soft-filtered rows (`Switch #67`).
    pub pre_vcf_audit: Option<std::sync::Arc<crate::pre_vcf_audit::PreVcfAuditCollector>>,
    /// Opt-in BED/BED.gz tandem-repeat track for SV clustering & `INFO/SV_TRF` (`--sv-tandem-repeats`, `#241`).
    pub sv_tandem_repeats: Option<String>,
    /// Opt-in BED/BED.gz blacklist track for soft `FILTER=Blacklist` (`--sv-blacklist`, `#241`).
    pub sv_blacklist: Option<String>,
    /// Opt-in repeatable BED/BED.gz RepeatMasker track(s) for `INFO/SV_RMSK` & `M-RMSK` (`--sv-rmsk`, `#241`).
    pub sv_rmsk: Vec<String>,
    /// Pre-loaded shared [`crate::sv_tracks::SvTracks`] populated once at pipeline startup when any SV track is configured.
    pub sv_tracks: Option<std::sync::Arc<crate::sv_tracks::SvTracks>>,
}

impl Default for Config {
    fn default() -> Self {
        Config {
            exception_counter: std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0)),
            reference: String::new(),
            bam: String::new(),
            freq: 0.01,
            af_threshold: 0.01,
            af_threshold_truthy_zero: false,
            af_threshold_raw: None,
            sample: "SAMPLE".to_string(),
            sample_explicit: false,
            region: None,
            bed: None,
            delimiter: "\t".to_string(),
            col_chr: 2,
            col_start: 6,
            col_end: 7,
            col_seg_start: 9,
            col_seg_end: 10,
            col_gene: Some(12),
            column_for_chromosome: None,
            threads: num_cpus(),
            realign: 1,
            min_reads: 2,
            base_qual: 22.5,
            map_qual: None,
            read_pos: 5.0,
            max_mismatches: 8,
            max_mismatches_explicit: false,
            minmatch: 0,
            lofreq: 0.05,
            no_sv: false,
            sv_mode: SvMode::Legacy,
            sv_min_len: 1000,
            emit_intermediate: false,
            fisher: false,
            tile_size: None,
            amplicon: None,
            amplicon_single_primer: false,
            extension: 0,
            extension_nuc: 2,
            three_prime: false,
            min_reads_bias: 2,
            qratio: 1.5,
            out_mapq: 0.0,
            indel_size: 50,
            zero_based: false,
            zero_based_defined: false,
            flag_filter: 0x504,
            samfilter_raw: "0x504".to_string(),
            sv_read_len: 300,
            sv_flanking: 100,
            sv_min_af: 4,
            max_region_len: 1200,
            mfreq: 0.25,
            nmfreq: 0.1,
            chimeric: false,
            deldupvar: false,
            splice: false,
            pileup: false,
            pileup_sort: false,
            debug: false,
            debug_print: None,
            crispr_cutting_site: None,
            crispr_flanking_size: None,
            column_header: false,
            dedup: false,
            adaptor: Vec::new(),
            verbose: false,
            unique_mode_alignment_enabled: false,
            unique_mode_second_in_pair_enabled: false,
            omit_end_tag: true,
            vcf_no_end_explicit: false,
            include_n: false,
            output_path: None,
            index_output: false,
            stats_json_path: None,
            trim_bases_after: 0,
            sample_regexp: None,
            index_csi: false,
            vcf_pass_only: false,
            vcf_paired_strict: false,
            vcf_pval: 0.05,
            vcf_pval_raw: None,
            vcf_min_splitreads: 1,
            vcf_min_splitreads_explicit: false,
            vcf_pstd_filter: true,
            vcf_af: None,
            vcf_min_depth: None,
            vcf_min_vd: None,
            vcf_qmean: None,
            vcf_mapq: None,
            vcf_pmean: None,
            vcf_sn: None,
            vcf_max_nm: None,
            vcf_gt_freq: None,
            vcf_msi: None,
            vcf_cluster_dist: None,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            preset: None,
            vcf_all_alleles: false,
            orientation_bias: None,
            methylation: false,
            noise_model: None,
            hotspot: None,
            hotspot_catalog: None,
            hybrid_plan: None,
            has_explicit_platform_inputs: false,
            noise_model_explicit_off: false,
            hybrid_bam1_inputs: Vec::new(),
            hybrid_bam2_inputs: Vec::new(),
            pre_vcf_audit: None,
            sv_tandem_repeats: None,
            sv_blacklist: None,
            sv_rmsk: Vec::new(),
            sv_tracks: None,
        }
    }
}

fn num_cpus() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
}

fn validate_opt_vcf_f64_threshold(
    slot: &mut Option<VcfThreshold<f64>>,
    field_name: &str,
) -> Result<(), crate::types::VardictError> {
    if let Some(thr) = slot.as_mut() {
        if !thr.value.is_finite() || thr.value < 0.0 {
            return Err(crate::types::VardictError::Parse(format!(
                "Invalid {field_name} '{}': must be a finite number >= 0.0",
                thr.value
            )));
        }
        if thr.value == 0.0 {
            thr.value = 0.0;
        }
        if let Some(ref mut raw) = thr.raw {
            let (norm_val, norm_str) = validate_vcf_nonneg_float_token(raw).map_err(|reason| {
                crate::types::VardictError::Parse(format!(
                    "Invalid {field_name}.raw '{raw}': {reason}"
                ))
            })?;
            if norm_val.to_bits() != thr.value.to_bits() {
                return Err(crate::types::VardictError::Parse(format!(
                    "Invalid {field_name}.raw '{raw}': parsed value {norm_val} disagrees with {field_name} '{}'",
                    thr.value
                )));
            }
            if raw.as_str() != norm_str {
                *raw = norm_str.to_string();
            }
        }
    }
    Ok(())
}

fn validate_opt_vcf_i32_threshold(
    slot: &mut Option<VcfThreshold<i32>>,
    field_name: &str,
) -> Result<(), crate::types::VardictError> {
    if let Some(thr) = slot.as_mut() {
        if thr.value < 0 {
            return Err(crate::types::VardictError::Parse(format!(
                "Invalid {field_name} '{}': must be an integer >= 0",
                thr.value
            )));
        }
        if let Some(ref mut raw) = thr.raw {
            let (norm_val, norm_str) = validate_vcf_nonneg_i32_token(raw).map_err(|reason| {
                crate::types::VardictError::Parse(format!(
                    "Invalid {field_name}.raw '{raw}': {reason}"
                ))
            })?;
            if norm_val != thr.value {
                return Err(crate::types::VardictError::Parse(format!(
                    "Invalid {field_name}.raw '{raw}': parsed value {norm_val} disagrees with {field_name} '{}'",
                    thr.value
                )));
            }
            if raw.as_str() != norm_str {
                *raw = norm_str.to_string();
            }
        }
    }
    Ok(())
}

impl Config {
    /// Construct a [`Config`] seeded with modality-calibrated defaults for `preset` (`Issue #94`).
    pub fn from_preset(preset: WorkflowPreset) -> Self {
        let mut cfg = Self::default();
        cfg.preset = Some(preset);
        cfg.compat = COMPAT_OFF;
        cfg.zero_based = true;
        cfg.vcf_mapq = Some(VcfThreshold::new(20.0));
        if preset != WorkflowPreset::Amplicon {
            cfg.col_chr = 0;
            cfg.col_start = 1;
            cfg.col_end = 2;
            cfg.col_seg_start = 1;
            cfg.col_seg_end = 2;
            cfg.col_gene = Some(3);
            cfg.column_for_chromosome = Some(0);
        }
        match preset {
            WorkflowPreset::Wgs => {
                cfg.freq = 0.05;
                cfg.af_threshold = 0.05;
                cfg.vcf_af = Some(VcfThreshold::new(0.05));
                cfg.vcf_min_depth = Some(VcfThreshold::new(10));
                cfg.vcf_min_vd = Some(VcfThreshold::new(3));
                cfg.unique_mode_alignment_enabled = true;
            }
            WorkflowPreset::Somatic => {
                // `Issue #262`: Paired tumor-normal WGS somatic preset calibrated on non-holdout
                // HG008 v0.4 & SEQC2 HCC1395 0h. Keeps `vcf_paired_strict = false` to avoid
                // losing low-depth somatic TPs on 50x WGS; pass `--paired-strict` on >150x WGS.
                cfg.freq = 0.05;
                cfg.af_threshold = 0.05;
                cfg.vcf_af = Some(VcfThreshold::new(0.05));
                cfg.vcf_min_depth = Some(VcfThreshold::new(10));
                cfg.vcf_min_vd = Some(VcfThreshold::new(3));
                cfg.lofreq = 0.02;
                cfg.vcf_pval = 0.01;
                cfg.unique_mode_alignment_enabled = true;
                cfg.orientation_bias = Some(OrientationBiasConfig::learned());
                cfg.noise_model = Some(crate::noise::NoiseModelConfig::default());
            }
            WorkflowPreset::Wes => {
                cfg.vcf_af = Some(VcfThreshold::new(0.02));
                cfg.vcf_min_depth = Some(VcfThreshold::new(20));
                cfg.vcf_min_vd = Some(VcfThreshold::new(4));
                cfg.orientation_bias = Some(OrientationBiasConfig::learned());
            }
            WorkflowPreset::Amplicon => {
                cfg.amplicon = Some("10:0.95".to_string());
                cfg.flag_filter = 0x104;
                cfg.samfilter_raw = "0x104".to_string();
                cfg.vcf_af = Some(VcfThreshold::new(0.01));
                cfg.vcf_min_depth = Some(VcfThreshold::new(50));
                cfg.vcf_min_vd = Some(VcfThreshold::new(5));
            }
            WorkflowPreset::Ctdna => {
                cfg.freq = 0.001;
                cfg.af_threshold = 0.001;
                cfg.min_reads = 3;
                cfg.vcf_af = Some(VcfThreshold::new(0.002));
                cfg.vcf_min_depth = Some(VcfThreshold::new(100));
                cfg.vcf_min_vd = Some(VcfThreshold::new(4));
                cfg.vcf_qmean = Some(VcfThreshold::new(25.0));
                cfg.orientation_bias = Some(OrientationBiasConfig::learned());
            }
            WorkflowPreset::Hifi => {
                cfg.freq = 0.10;
                cfg.af_threshold = 0.10;
                cfg.min_reads = 3;
                cfg.vcf_min_vd = Some(VcfThreshold::new(3));
                cfg.vcf_min_depth = Some(VcfThreshold::new(6));
                cfg.base_qual = 20.0;
                cfg.vcf_qmean = Some(VcfThreshold::new(20.0));
                cfg.map_qual = Some(10);
                cfg.max_mismatches = 200;
                cfg.indel_size = 2_000;
                cfg.vcf_pstd_filter = false;
                cfg.noise_model = Some(crate::noise::NoiseModelConfig::default());
            }
            WorkflowPreset::Ont => {
                cfg.freq = 0.15;
                cfg.af_threshold = 0.15;
                cfg.min_reads = 4;
                cfg.vcf_min_vd = Some(VcfThreshold::new(4));
                cfg.vcf_min_depth = Some(VcfThreshold::new(8));
                cfg.base_qual = 12.0;
                cfg.vcf_qmean = Some(VcfThreshold::new(12.0));
                cfg.map_qual = Some(10);
                cfg.vcf_mapq = Some(VcfThreshold::new(15.0));
                cfg.max_mismatches = 500;
                cfg.vcf_msi = Some(VcfThreshold::new(16.0));
                cfg.indel_size = 2_000;
                cfg.vcf_pstd_filter = false;
                cfg.noise_model = Some(crate::noise::NoiseModelConfig::default());
            }
            WorkflowPreset::Ultima => {
                // `M-DOCUMENTED-MAGIC`: Mirrors short-read WGS floors (0.05/10/3/MAPQ 20, keeping
                // `--vcf-max-nm 5.25`) while enabling Ultima UG100 flow-homopolymer `--noise-model=0.005`.
                cfg.freq = 0.05;
                cfg.af_threshold = 0.05;
                cfg.vcf_af = Some(VcfThreshold::new(0.05));
                cfg.vcf_min_depth = Some(VcfThreshold::new(10));
                cfg.vcf_min_vd = Some(VcfThreshold::new(3));
                cfg.noise_model = Some(crate::noise::NoiseModelConfig::default());
            }
        }
        cfg
    }

    /// Active non-`Off` orientation-bias configuration, if enabled.
    #[inline]
    pub const fn active_orientation_bias(&self) -> Option<OrientationBiasConfig> {
        match self.orientation_bias {
            Some(ob) if ob.is_active() => Some(ob),
            _ => None,
        }
    }

    /// True when sample-adaptive `NetAsym` 12-channel MAP EM orientation bias (`Learned`) is active.
    #[inline]
    pub const fn has_learned_orientation_bias(&self) -> bool {
        matches!(
            self.orientation_bias,
            Some(OrientationBiasConfig {
                mode: OrientationBiasMode::Learned { .. },
                ..
            })
        )
    }

    /// True when `self.preset` selects a long-read workflow (`WorkflowPreset::Hifi` or `WorkflowPreset::Ont`).
    #[inline]
    pub const fn is_long_read_preset(&self) -> bool {
        matches!(
            self.preset,
            Some(WorkflowPreset::Hifi | WorkflowPreset::Ont)
        )
    }

    /// True when `Switch #67` (`PreVcfDrop` soft-filter retention) applies to emitted VCF output.
    #[inline]
    pub const fn pre_vcf_drop_enabled(&self) -> bool {
        self.compat.soft_filter_pre_vcf_drops
            && !self.pileup
            && !self.vcf_pass_only
            && !self.emit_intermediate
            && !self.splice
    }

    /// Active per-run `PreVcfDrop` audit collector when `Switch #67` is enabled on non-pileup, non-PASS-only VCF output.
    #[inline]
    pub fn active_pre_vcf_audit(&self) -> Option<&crate::pre_vcf_audit::PreVcfAuditCollector> {
        if !self.pre_vcf_drop_enabled() {
            return None;
        }
        self.pre_vcf_audit.as_deref()
    }

    /// True when multi-platform hybrid calling (`Switch #66`) is active for this run.
    #[inline]
    pub fn hybrid_active(&self) -> bool {
        self.compat.hybrid_multi_platform && self.hybrid_plan.as_ref().is_some_and(|p| p.active)
    }

    /// True when active hybrid calling includes at least one long-read DNA platform (`Hifi` or `Ont`).
    #[inline]
    pub fn has_hybrid_long_read(&self) -> bool {
        self.compat.hybrid_multi_platform
            && self
                .hybrid_plan
                .as_ref()
                .is_some_and(|p| p.active && p.has_long_read)
    }

    /// True when long-read halos, phasing, POA routing, or `SA:Z:` lookbacks apply
    /// (either via `--preset hifi|ont` or active hybrid long-read inputs).
    #[inline]
    pub fn effective_long_read_mode(&self) -> bool {
        self.is_long_read_preset() || self.has_hybrid_long_read()
    }

    /// Minimum split-read count (`min_reads + 3`) required for an unpaired split-read `<INV>`
    /// candidate without discordant-pair, backed-anchor, or short-span reciprocal-clip support
    /// under `CompatProfile::sv_filter_weak_unpaired_split_inv` (`Switch 60`).
    #[inline]
    pub fn weak_split_inv_floor(&self) -> i32 {
        i32::try_from(self.min_reads)
            .unwrap_or(i32::MAX)
            .saturating_add(3)
    }

    /// True when consensus-masked query `'N'`/`'n'` bases on a consensus-depth read
    /// (`has_consensus_depth`: `cD >= 1` or `DRAGEN` `XV + XW >= 1`) are exempted from `-m` (`NM`)
    /// mismatch drops and `CigarModifier` terminal-mismatch soft-clipping (`Switch 42`
    /// [`CompatProfile::consensus_bam_compat`] + `Switch 51`
    /// [`CompatProfile::consensus_n_exempt_with_include_n`]).
    #[inline]
    pub const fn exempt_consensus_n(&self, has_consensus_depth: bool) -> bool {
        self.compat.consensus_bam_compat
            && has_consensus_depth
            && (self.compat.consensus_n_exempt_with_include_n || !self.include_n)
    }

    /// Tile overlap halo in bp (`25,000+` on `Hifi | Ont`; under short-read, `500` when
    /// `!self.compat.tile_span_100k`, or `max(500, min(sv_min_len, 32_768) + 500)` when
    /// `Switch 50` [`CompatProfile::tile_span_100k`] is active so `< -L` explicit-sequence
    /// SVs straddling `100 kbp` tile seams retain both breakpoints inside the owning tile;
    /// floored at [`SV_LOCAL_TILE_HALO_BP`] = `3,000` whenever [`SvMode::is_new_engine`] is active).
    #[inline]
    pub fn tile_halo_bp(&self) -> u32 {
        const _: () = assert!(crate::sv::MAX_EXPLICIT_SV_SEQ_BP >= 0);
        const MAX_SV_HALO_SPAN_BP: u32 = crate::sv::MAX_EXPLICIT_SV_SEQ_BP as u32;
        let base_halo = if self.effective_long_read_mode() {
            LONG_READ_TILE_HALO_BP
        } else {
            SHORT_READ_TILE_HALO_BP
        };
        let halo = if !self.compat.tile_span_100k {
            base_halo
        } else {
            let clamped = if self.sv_min_len < MAX_SV_HALO_SPAN_BP {
                self.sv_min_len
            } else {
                MAX_SV_HALO_SPAN_BP
            };
            let sv_halo = clamped.saturating_add(SHORT_READ_TILE_HALO_BP);
            if base_halo > sv_halo {
                base_halo
            } else {
                sv_halo
            }
        };
        if self.sv_mode.is_new_engine() && halo < SV_LOCAL_TILE_HALO_BP {
            SV_LOCAL_TILE_HALO_BP
        } else {
            halo
        }
    }

    /// Split-tile coordinate seam holdback halo in bp (`163,840` on `Hifi | Ont`, else `32,768`).
    #[inline]
    pub fn seam_halo_bp(&self) -> i32 {
        if self.effective_long_read_mode() {
            LONG_READ_SPLIT_TILE_SEAM_HALO_BP
        } else {
            SHORT_READ_SPLIT_TILE_SEAM_HALO_BP
        }
    }

    /// Effective local-realignment / SV search window capped at `10,000 bp` on long-read presets.
    #[inline]
    pub fn effective_realign_window(&self, max_read_length: i32) -> i32 {
        if self.effective_long_read_mode() {
            max_read_length.min(10_000)
        } else {
            max_read_length
        }
    }

    /// Effective substitution-mismatch ceiling (`NM - (I + D)`) for `ref_span_bp`.
    /// Returns `self.max_mismatches` verbatim whenever `-m` was explicitly supplied on the CLI
    /// (`self.max_mismatches_explicit`); otherwise scales default preset ceilings (`200` on
    /// `--preset hifi`, `500` on `--preset ont`) proportionally with ultra-long aligned span.
    #[inline]
    pub const fn effective_max_mismatches(&self, ref_span_bp: u32) -> u32 {
        if self.max_mismatches_explicit {
            return self.max_mismatches;
        }
        match self.preset {
            Some(WorkflowPreset::Ont) if self.max_mismatches == 500 => {
                let scaled = ref_span_bp / 10;
                if scaled > self.max_mismatches {
                    scaled
                } else {
                    self.max_mismatches
                }
            }
            Some(WorkflowPreset::Hifi) if self.max_mismatches == 200 => {
                let scaled = ref_span_bp / 50;
                if scaled > self.max_mismatches {
                    scaled
                } else {
                    self.max_mismatches
                }
            }
            _ => self.max_mismatches,
        }
    }

    /// Effective per-read substitution-mismatch ceiling (`NM - (I + D)`) for `ref_span_bp`
    /// and optional hybrid `platform` tag.
    ///
    /// When `-m` was passed explicitly (`self.max_mismatches_explicit`), returns
    /// `self.max_mismatches` verbatim. Under active hybrid calling with a known read platform,
    /// applies `Hifi` (`200.max(ref_span_bp / 50)`), `Ont` (`500.max(ref_span_bp / 10)`), or
    /// short-read (`8` when a long-read preset was passed alongside short reads, else
    /// `self.max_mismatches`). Otherwise delegates to [`Self::effective_max_mismatches`].
    #[inline]
    pub fn effective_max_mismatches_for_platform(
        &self,
        ref_span_bp: u32,
        platform: Option<crate::hybrid::PlatformTag>,
    ) -> u32 {
        if self.max_mismatches_explicit {
            return self.max_mismatches;
        }
        if let Some(tag) = platform {
            return match tag.class() {
                crate::hybrid::PlatformClass::Ont => 500u32.max(ref_span_bp / 10),
                crate::hybrid::PlatformClass::Hifi => 200u32.max(ref_span_bp / 50),
                crate::hybrid::PlatformClass::ShortReadDna
                | crate::hybrid::PlatformClass::Ultima
                | crate::hybrid::PlatformClass::Rna => {
                    if self.is_long_read_preset() {
                        8
                    } else {
                        self.max_mismatches
                    }
                }
            };
        }
        self.effective_max_mismatches(ref_span_bp)
    }

    /// Apply pileup mode (`-p`) parameter overrides matching `Configuration.java:162-165`.
    pub fn apply_pileup_overrides(&mut self) {
        if self.pileup {
            self.freq = -1.0;
            self.min_reads = 0;
        }
    }

    /// True when `-p` rows should be ordered by `--pileup-sort` independently of
    /// `Switch 53` (`CompatProfile::pileup_left_align_sort_and_seam`).
    pub fn pileup_sort_enabled(&self) -> bool {
        self.pileup && self.pileup_sort
    }

    /// Ports `!conf.samfilter.equals("0")` in `SamView.java:101` (`0x100` secondary alignment skip)
    /// and `CigarParser.java:367` (`0x800` supplementary alignment skip).
    /// When `samfilter_raw` was updated from default `"0x504"`, checks `samfilter_raw != "0"`;
    /// otherwise falls back to `flag_filter != 0` so programmatic tests setting `config.flag_filter = 0` work.
    pub fn skip_secondary_and_supplementary(&self) -> bool {
        if self.samfilter_raw != "0x504" {
            self.samfilter_raw != "0"
        } else {
            self.flag_filter != 0
        }
    }

    /// Validates and canonicalizes all VCF post-filter thresholds (`vcf_pval`,
    /// `vcf_min_splitreads`, and all 11 `vcf_*` override fields), canonicalizing `-0.0`/`-0`
    /// and verifying every `raw` CLI token via [`validate_vcf_nonneg_float_token`] /
    /// [`validate_vcf_nonneg_i32_token`] agreement so programmatic `&Config` callers share
    /// identical guards.
    pub fn validate_vcf_thresholds(&mut self) -> Result<(), crate::types::VardictError> {
        if self.af_threshold == 0.0 {
            self.af_threshold = 0.0;
        }
        if let Some(ref mut raw) = self.af_threshold_raw {
            let (f_norm, norm_raw) = validate_vcf_nonneg_float_token(raw).map_err(|reason| {
                crate::types::VardictError::Parse(format!(
                    "Invalid af_threshold_raw '{raw}': {reason}"
                ))
            })?;
            if f_norm.to_bits() != self.af_threshold.to_bits() {
                return Err(crate::types::VardictError::Parse(format!(
                    "Invalid af_threshold_raw '{raw}': parsed value {f_norm} disagrees with af_threshold '{}'",
                    self.af_threshold
                )));
            }
            if raw.as_str() != norm_raw {
                *raw = norm_raw.to_string();
            }
        }
        if !self.vcf_pval.is_finite() || self.vcf_pval < 0.0 {
            return Err(crate::types::VardictError::Parse(format!(
                "Invalid vcf_pval '{}': must be a finite number >= 0.0",
                self.vcf_pval
            )));
        }
        if self.vcf_pval == 0.0 {
            self.vcf_pval = 0.0;
        }
        if let Some(ref mut raw) = self.vcf_pval_raw {
            let (p_norm, norm_raw) = validate_vcf_nonneg_float_token(raw).map_err(|reason| {
                crate::types::VardictError::Parse(format!("Invalid vcf_pval_raw '{raw}': {reason}"))
            })?;
            if p_norm.to_bits() != self.vcf_pval.to_bits() {
                return Err(crate::types::VardictError::Parse(format!(
                    "Invalid vcf_pval_raw '{raw}': parsed value {p_norm} disagrees with vcf_pval '{}'",
                    self.vcf_pval
                )));
            }
            if raw.as_str() != norm_raw {
                *raw = norm_raw.to_string();
            }
        }
        if self.vcf_min_splitreads < 0 {
            return Err(crate::types::VardictError::Parse(format!(
                "Invalid vcf_min_splitreads '{}': must be an integer >= 0",
                self.vcf_min_splitreads
            )));
        }

        validate_opt_vcf_f64_threshold(&mut self.vcf_af, "vcf_af")?;
        validate_opt_vcf_f64_threshold(&mut self.vcf_qmean, "vcf_qmean")?;
        validate_opt_vcf_f64_threshold(&mut self.vcf_mapq, "vcf_mapq")?;
        validate_opt_vcf_f64_threshold(&mut self.vcf_pmean, "vcf_pmean")?;
        validate_opt_vcf_f64_threshold(&mut self.vcf_sn, "vcf_sn")?;
        validate_opt_vcf_f64_threshold(&mut self.vcf_max_nm, "vcf_max_nm")?;
        validate_opt_vcf_f64_threshold(&mut self.vcf_msi, "vcf_msi")?;

        validate_opt_vcf_i32_threshold(&mut self.vcf_min_depth, "vcf_min_depth")?;
        validate_opt_vcf_i32_threshold(&mut self.vcf_min_vd, "vcf_min_vd")?;
        validate_opt_vcf_i32_threshold(&mut self.vcf_cluster_dist, "vcf_cluster_dist")?;

        if let Some(ref mut gt_freq) = self.vcf_gt_freq {
            if !gt_freq.is_finite() || *gt_freq < 0.0 || *gt_freq > 1.0 {
                return Err(crate::types::VardictError::Parse(format!(
                    "Invalid vcf_gt_freq '{gt_freq}': must be a finite number in [0.0, 1.0]"
                )));
            }
            if *gt_freq == 0.0 {
                *gt_freq = 0.0;
            }
        }

        if self
            .orientation_bias
            .is_some_and(|ob| matches!(ob.mode, OrientationBiasMode::Off))
        {
            self.orientation_bias = None;
        }
        if let Some(ref mut ob) = self.orientation_bias {
            for (field, val) in [
                ("orientation_bias.max_af", &mut ob.max_af),
                ("orientation_bias.min_sob", &mut ob.min_sob),
                ("orientation_bias.max_obp", &mut ob.max_obp),
            ] {
                if !val.is_finite() || !(0.0..=1.0).contains(val) {
                    return Err(crate::types::VardictError::Parse(format!(
                        "Invalid {field} '{val}': must be a finite number in [0.0, 1.0]"
                    )));
                }
                if *val == 0.0 {
                    *val = 0.0;
                }
            }
            if let OrientationBiasMode::Learned { ref mut max_fdr } = ob.mode {
                if !max_fdr.is_finite() || !(0.0..=1.0).contains(max_fdr) {
                    return Err(crate::types::VardictError::Parse(format!(
                        "Invalid orientation_bias.max_fdr '{max_fdr}': must be a finite number in [0.0, 1.0]"
                    )));
                }
                if *max_fdr == 0.0 {
                    *max_fdr = 0.0;
                }
            }
        }

        if let Some(ref mut nm) = self.noise_model {
            if !nm.max_errp.is_finite() || !(0.0..=1.0).contains(&nm.max_errp) {
                return Err(crate::types::VardictError::Parse(format!(
                    "Invalid noise_model.max_errp '{}': must be a finite number in [0.0, 1.0]",
                    nm.max_errp
                )));
            }
            if nm.max_errp == 0.0 {
                nm.max_errp = 0.0;
            }
        }

        if let Some(ref hs) = self.hotspot {
            if !hs.min_af.is_finite() || hs.min_af <= 0.0 || hs.min_af > 1.0 {
                return Err(crate::types::VardictError::Parse(format!(
                    "Invalid hotspot.min_af '{}': must be a finite number in (0.0, 1.0]",
                    hs.min_af
                )));
            }
            if let Some(min_vd) = hs.min_vd_override {
                if min_vd < 1 {
                    return Err(crate::types::VardictError::Parse(format!(
                        "Invalid hotspot.min_vd '{min_vd}': must be >= 1"
                    )));
                }
            }
        }

        self.validate_sv_mode()?;

        Ok(())
    }

    /// Returns `true` when any opt-in `#241` external SV track flag or preloaded catalog is configured.
    #[inline]
    #[must_use]
    pub fn any_sv_track_configured(&self) -> bool {
        self.sv_tandem_repeats.is_some()
            || self.sv_blacklist.is_some()
            || !self.sv_rmsk.is_empty()
            || self.sv_tracks.is_some()
    }

    /// Validates [`Self::sv_mode`] compatibility and mode guards, and reconciles
    /// [`SvMode::Off`] with [`Self::no_sv`].
    ///
    /// Called automatically by [`Self::validate_vcf_thresholds`] (and therefore by both
    /// `Cli::to_config` and `vardictrust_core::run`'s `resolve_effective_config`), and
    /// again after auto-detecting an 8-column amplicon BED in `resolve_effective_config`.
    ///
    /// # Errors
    ///
    /// Returns [`crate::types::VardictError::Unsupported`] when an active unified SV mode
    /// (`local`, `graph`, or `full`) is combined with:
    /// - `-U` / `--nosv` (`self.no_sv == true`),
    /// - any compatibility profile other than [`COMPAT_OFF`],
    /// - `-p` / `--pileup`, `--pileup-sort`, or `-i` / `--splice`, or
    /// - (`graph` / `full` only) amplicon mode (`-a`, `--preset amplicon`, or an auto-detected
    ///   8-column amplicon BED) or `--emit-intermediate`.
    pub fn validate_sv_mode(&mut self) -> Result<(), crate::types::VardictError> {
        if self.any_sv_track_configured() {
            if self.compat.target == CompatTarget::VardictJava183 {
                return Err(crate::types::VardictError::Unsupported(
                    "--sv-tandem-repeats/--sv-blacklist/--sv-rmsk cannot be combined with --compat=vardictjava/--parity"
                        .to_string(),
                ));
            }
            if !self.sv_mode.is_new_engine() {
                if self.sv_mode == SvMode::Off {
                    self.no_sv = true;
                }
                return Err(crate::types::VardictError::Unsupported(
                    "--sv-tandem-repeats/--sv-blacklist/--sv-rmsk require --sv=local|graph|full"
                        .to_string(),
                ));
            }
        }
        if self.sv_mode == SvMode::Off {
            self.no_sv = true;
            return Ok(());
        }
        if !self.sv_mode.is_new_engine() {
            return Ok(());
        }
        if self.no_sv {
            return Err(crate::types::VardictError::Unsupported(format!(
                "--sv={} cannot be combined with -U / --nosv",
                self.sv_mode
            )));
        }
        if self.compat != COMPAT_OFF {
            return Err(crate::types::VardictError::Unsupported(
                "--sv=local|graph|full requires --compat=off (or a --preset that enables --compat=off)"
                    .to_string(),
            ));
        }
        if self.pileup || self.pileup_sort || self.splice {
            return Err(crate::types::VardictError::Unsupported(format!(
                "--sv={} is not supported with -p/--pileup, --pileup-sort, or -i/--splice",
                self.sv_mode
            )));
        }
        if self.sv_mode.is_graph_enabled() && (self.amplicon.is_some() || self.emit_intermediate) {
            return Err(crate::types::VardictError::Unsupported(format!(
                "--sv={} is not supported in amplicon mode (-a, --preset amplicon, or an 8-column amplicon BED) or with --emit-intermediate (use --sv=local)",
                self.sv_mode
            )));
        }
        Ok(())
    }
}

/// Ports `java.lang.Integer.decode(String)` (`Configuration.java:155` / `SamView.java:53`):
/// - Rejects empty strings and strings with leading/trailing whitespace.
/// - Handles optional leading `+` or `-` sign.
/// - Detects radix from prefix: `0x` / `0X` / `#` -> 16, leading `0` with remaining length > 1 -> 8, else 10.
/// - Rejects a second sign character after the radix prefix (`0x-1`, `0x+1`, `#-1`).
/// - Parses into `i64` and validates `i32::MIN..=i32::MAX` (so `"0xFFFFFFFF"` is rejected).
pub fn java_integer_decode(s: &str) -> Result<i32, String> {
    if s.is_empty() || s.trim() != s {
        return Err(format!("For input string: \"{s}\""));
    }
    let (negative, rest) = if let Some(r) = s.strip_prefix('-') {
        (true, r)
    } else if let Some(r) = s.strip_prefix('+') {
        (false, r)
    } else {
        (false, s)
    };
    let (radix, digits) =
        if let Some(r) = rest.strip_prefix("0x").or_else(|| rest.strip_prefix("0X")) {
            (16u32, r)
        } else if let Some(r) = rest.strip_prefix('#') {
            (16u32, r)
        } else if let Some(r) = rest.strip_prefix('0').filter(|r| !r.is_empty()) {
            (8u32, r)
        } else {
            (10u32, rest)
        };
    if digits.is_empty() || digits.starts_with('-') || digits.starts_with('+') {
        return Err(format!("For input string: \"{s}\""));
    }
    let mag =
        i64::from_str_radix(digits, radix).map_err(|_| format!("For input string: \"{s}\""))?;
    let val = if negative { -mag } else { mag };
    i32::try_from(val).map_err(|_| format!("For input string: \"{s}\""))
}

/// Ports `org.apache.commons.cli.TypeHandler.createNumber(String).doubleValue()` and
/// `Double.parseDouble` (`CmdParser.java:114`):
/// - If trimmed `s` (after stripping optional trailing `f`/`F`/`d`/`D`) contains `.`, `e`, or `E`:
///   parses as finite `f64` (rejecting `NaN`/`Infinity`).
/// - Otherwise: parses as `Long.valueOf(s)` (strict base-10 signed 64-bit integer, no whitespace)
///   and converts to `f64`.
pub fn parse_java_number_f64(s: &str) -> Result<f64, String> {
    let trimmed = s.trim();
    let core = trimmed
        .strip_suffix(['f', 'F', 'd', 'D'])
        .unwrap_or(trimmed);
    if trimmed.contains('.') || trimmed.contains('e') || trimmed.contains('E') {
        if core.is_empty() {
            return Err(format!("Invalid numeric value '{s}'"));
        }
        let v = core
            .parse::<f64>()
            .map_err(|_| format!("Invalid numeric value '{s}'"))?;
        if !v.is_finite() {
            return Err(format!("Invalid numeric value '{s}'"));
        }
        Ok(v)
    } else {
        if s.is_empty() || s.trim() != s {
            return Err(format!("Invalid numeric value '{s}'"));
        }
        let v = s
            .parse::<i64>()
            .map_err(|_| format!("Invalid numeric value '{s}'"))?;
        Ok(v as f64)
    }
}

/// Ports `((Number) cmd.getParsedOptionValue(...)).intValue()` (`CmdParser.java`).
pub fn parse_java_number_i32(s: &str) -> Result<i32, String> {
    if s.contains('.') {
        let v = parse_java_number_f64(s)?;
        Ok(v as i32)
    } else {
        if s.is_empty() || s.trim() != s {
            return Err(format!("Invalid integer value '{s}'"));
        }
        let v = s
            .parse::<i64>()
            .map_err(|_| format!("Invalid integer value '{s}'"))?;
        Ok(v as i32)
    }
}

/// Unsigned `u32` wrapper around [`parse_java_number_i32`] rejecting negative results.
pub fn parse_java_number_u32(s: &str) -> Result<u32, String> {
    let v = parse_java_number_i32(s)?;
    u32::try_from(v).map_err(|_| format!("Invalid non-negative integer value '{s}'"))
}

/// Unsigned `usize` wrapper around [`parse_java_number_i32`] rejecting negative results.
pub fn parse_java_number_usize(s: &str) -> Result<usize, String> {
    let v = parse_java_number_i32(s)?;
    usize::try_from(v).map_err(|_| format!("Invalid non-negative integer value '{s}'"))
}

/// Unsigned `u8` wrapper around [`parse_java_number_i32`] rejecting out-of-range results.
#[deprecated(
    since = "1.4.0",
    note = "use parse_java_number_u32 or parse_java_number_usize with try_from; removal planned for 2.0"
)]
pub fn parse_java_number_u8(s: &str) -> Result<u8, String> {
    let v = parse_java_number_i32(s)?;
    u8::try_from(v).map_err(|_| format!("Invalid u8 value '{s}'"))
}

/// Ports `Double.parseDouble`'s full grammar: surrounding whitespace, optional sign,
/// `NaN`/`Infinity`, decimal and hexadecimal (`0x1.0p-1`) significands, and the optional
/// `f`/`F`/`d`/`D` suffix.
pub fn parse_java_double(s: &str) -> Result<f64, String> {
    // Java's `String.trim()` strips only code points <= U+0020, not Unicode whitespace.
    let trimmed = s.trim_matches(|c: char| c <= ' ');
    let (negative, unsigned) = match trimmed.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, trimmed.strip_prefix('+').unwrap_or(trimmed)),
    };
    if unsigned == "NaN" {
        return Ok(f64::NAN);
    }
    if unsigned == "Infinity" {
        return Ok(if negative {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        });
    }
    let core = trimmed
        .strip_suffix(['f', 'F', 'd', 'D'])
        .unwrap_or(trimmed);
    let unsigned_core = unsigned
        .strip_suffix(['f', 'F', 'd', 'D'])
        .unwrap_or(unsigned);
    if let Some(hex) = unsigned_core
        .strip_prefix("0x")
        .or_else(|| unsigned_core.strip_prefix("0X"))
    {
        let magnitude =
            parse_hex_float_magnitude(hex).ok_or_else(|| format!("Invalid numeric value '{s}'"))?;
        return Ok(if negative { -magnitude } else { magnitude });
    }
    let value = core
        .parse::<f64>()
        .map_err(|_| format!("Invalid numeric value '{s}'"))?;
    // Rust also accepts `inf`/`infinity` (and `NaN` with a suffix), which Java rejects;
    // overflow always contains a digit.
    if !value.is_finite() && !core.bytes().any(|b| b.is_ascii_digit()) {
        return Err(format!("Invalid numeric value '{s}'"));
    }
    Ok(value)
}

/// Magnitude of a Java hexadecimal floating-point significand (the part after `0x`):
/// hex digits with an optional `.` and a mandatory `p`/`P` binary exponent.
///
/// The significand is accumulated exactly in a `u128` window while digits that no
/// longer fit only feed a sticky bit, so an arbitrarily long significand cannot
/// overflow before its exponent compensates: `0x1` followed by 256 zeroes and
/// `p-1024` is exactly `1.0`, which an `f64` accumulation turns into `Infinity`
/// before the final scaling. The exact value is then rounded to nearest-even.
fn parse_hex_float_magnitude(body: &str) -> Option<f64> {
    let (significand, exponent) = body.split_once(['p', 'P'])?;
    let exponent: i64 = exponent.parse().ok()?;
    let (int_part, frac_part) = significand.split_once('.').unwrap_or((significand, ""));
    let frac_len = i64::try_from(frac_part.len()).ok()?;
    let mut mant: u128 = 0;
    let mut sticky = false;
    let mut dropped_digits: i64 = 0;
    let mut any_digit = false;
    for c in int_part.bytes().chain(frac_part.bytes()) {
        let digit = (c as char).to_digit(16)?;
        any_digit = true;
        if mant == 0 && digit == 0 {
            continue;
        }
        if mant >> 116 == 0 {
            mant = mant * 16 + u128::from(digit);
        } else {
            dropped_digits = dropped_digits.saturating_add(1);
            sticky |= digit != 0;
        }
    }
    if !any_digit {
        return None;
    }
    if mant == 0 {
        // `0 * 2^huge` would be NaN, but Java parses a zero significand as zero.
        return Some(0.0);
    }
    let exp2 = exponent
        .saturating_sub(4_i64.saturating_mul(frac_len))
        .saturating_add(4_i64.saturating_mul(dropped_digits));
    round_hex_significand_to_f64(mant, exp2, sticky)
}

/// Rounds `(mant + fraction) * 2^exp2` to the nearest `f64`, ties to even, where
/// `sticky` marks a nonzero fraction below `mant`'s last bit.
fn round_hex_significand_to_f64(mant: u128, exp2: i64, sticky: bool) -> Option<f64> {
    let hb = i64::from(127 - mant.leading_zeros());
    let mut e = hb.saturating_add(exp2);
    if e > 1023 {
        return Some(f64::INFINITY);
    }
    if e < -1075 {
        return Some(0.0);
    }
    if e >= -1022 {
        // Normal result: keep a 53-bit significand.
        let mut m = round_shift_right(mant, hb - 52, sticky);
        if m == 1u128 << 53 {
            m >>= 1;
            e += 1;
            if e > 1023 {
                return Some(f64::INFINITY);
            }
        }
        return Some((m as f64) * pow2(e - 52)?);
    }
    // Subnormal result: round to a multiple of 2^-1074.
    let shift = exp2.saturating_add(1074);
    let m = if shift >= 0 {
        // `e < -1022` bounds the value below 2^-1022, so this cannot overflow.
        mant << u32::try_from(shift).ok()?
    } else {
        round_shift_right(mant, -shift, sticky)
    };
    Some((m as f64) * pow2(-1074)?)
}

/// Shifts `mant` right by `shift` bits (left when negative), rounding to nearest
/// with ties to even. Discarded bits and `sticky` form the inexact remainder.
fn round_shift_right(mant: u128, shift: i64, sticky: bool) -> u128 {
    if shift <= 0 {
        // Callers only shift left within a 53-bit significand.
        return mant << u32::try_from(-shift).unwrap_or(0);
    }
    let shift = u32::try_from(shift).unwrap_or(u32::MAX);
    let kept = if shift >= 128 { 0 } else { mant >> shift };
    let guard = shift <= 128 && (mant >> (shift - 1)) & 1 == 1;
    let rest = sticky
        || if shift > 128 {
            mant != 0
        } else if shift >= 2 {
            mant & ((1u128 << (shift - 1)) - 1) != 0
        } else {
            false
        };
    if guard && (rest || kept & 1 == 1) {
        kept + 1
    } else {
        kept
    }
}

/// Exactly representable `2^exp`, or `None` outside `f64`'s finite range.
fn pow2(exp: i64) -> Option<f64> {
    if !(-1074..=1023).contains(&exp) {
        return None;
    }
    Some(f64::from_bits(if exp >= -1022 {
        ((exp + 1023) as u64) << 52
    } else {
        1u64 << (exp + 1074)
    }))
}

/// Strict `-a`/`--amplicon` `"distance:overlap[:ignored...]"` parser, matching
/// `CigarParser.parseCigarWithAmpCase` (`CigarParser.java:1311-1321`):
/// `split(":")[0]` via `Integer.parseInt` (strict, no whitespace) and `split[1]`
/// via `Double.parseDouble` (trims surrounding whitespace). Extra fields are
/// ignored. `None` when either field is malformed.
pub fn parse_amplicon_param(raw: &str) -> Option<(i32, f64)> {
    let mut fields = raw.split(':');
    let distance = fields.next()?.parse::<i32>().ok()?;
    let overlap = parse_java_double(fields.next()?).ok()?;
    Some((distance, overlap))
}

fn strip_outer_slashes(raw: &str) -> &str {
    let pat = raw.strip_prefix('/').unwrap_or(raw);
    pat.strip_suffix('/').unwrap_or(pat)
}

const SAMPLE_REGEX_SIZE_LIMIT: usize = 1 << 20;

fn compile_sample_regex(pat: &str) -> Result<regex::Regex, regex::Error> {
    regex::RegexBuilder::new(pat)
        .size_limit(SAMPLE_REGEX_SIZE_LIMIT)
        .build()
}

fn extract_sample_name_clean(bam_path: &str, clean_pat: Option<&str>) -> String {
    static SAMPLE_RE1: std::sync::LazyLock<Option<regex::Regex>> =
        std::sync::LazyLock::new(|| regex::Regex::new(r"([^/\._]+).sorted[^/]*\.bam").ok());
    static SAMPLE_RE2: std::sync::LazyLock<Option<regex::Regex>> =
        std::sync::LazyLock::new(|| regex::Regex::new(r"([^/]+)[_\.][^/]*bam").ok());

    if let Some(pat) = clean_pat {
        if let Ok(re) = compile_sample_regex(pat) {
            if let Some(caps) = re.captures(bam_path) {
                if let Some(m) = caps.get(1) {
                    return m.as_str().to_string();
                }
            }
        }
    } else if let Some(re1) = SAMPLE_RE1.as_ref() {
        if let Some(caps) = re1.captures(bam_path) {
            if let Some(m) = caps.get(1) {
                return m.as_str().to_string();
            }
        }
    }

    if let Some(re2) = SAMPLE_RE2.as_ref() {
        if let Some(caps) = re2.captures(bam_path) {
            if let Some(m) = caps.get(1) {
                return m.as_str().to_string();
            }
        }
    }

    "null".to_string()
}

/// Extract sample name from a BAM file path (or `bam1|bam2` specification),
/// matching `VarDictLauncher.java:75-102` and `Patterns.java:65-67`:
/// 1. `SAMPLE_PATTERN` (`([^/\\._]+).sorted[^/]*\.bam`) or custom `-n` regex (with leading/trailing `/` stripped)
///    applied to the full `bam_path` (`conf.bam.getBamRaw()`).
/// 2. `SAMPLE_PATTERN2` (`([^/]+)[_\.][^/]*bam`) applied to the full `bam_path`.
/// 3. Fallback `"null"` (`VarDictLauncher.java:76`).
pub fn extract_sample_name(bam_path: &str, sample_regexp: Option<&str>) -> String {
    let clean_pat = sample_regexp
        .map(strip_outer_slashes)
        .filter(|s| !s.is_empty());
    extract_sample_name_clean(bam_path, clean_pat)
}

/// Validates a `-n` / `--sample-regexp` CLI pattern after stripping a single
/// leading `'/'` and single trailing `'/'` (`CmdParser.java:88-92`).
///
/// Uses the same linear-time `regex` DFA compiler (`size_limit = 1 MiB`) as
/// `extract_sample_name` and `resolve_sample_names`; non-regular backtracking
/// constructs (lookaround/backreferences) fail fast per `AGENTS.md §12` rather
/// than silently falling back to `"null"`.
pub fn validate_sample_regexp(raw: &str) -> Result<Option<String>, String> {
    let pat = strip_outer_slashes(raw);
    if pat.is_empty() {
        return Ok(None);
    }
    compile_sample_regex(pat).map_err(|e| format!("Invalid sample name regex '{raw}': {e}"))?;
    Ok(Some(pat.to_string()))
}

/// Validates a non-negative VCF threshold `<FLOAT>` token without allocating.
///
/// Enforces `1..=64` trimmed ASCII float bytes (`[0-9.+-eE]`), rejects non-finite numbers
/// (`NaN`/`inf`/overflow) and negative values (including negative non-zero mantissas that
/// underflow `f64` to `-0.0` such as `"-1e-400"`), and canonicalizes signed zeros
/// (`"-0"` -> `(0.0, "0")`, `"-0.0"` / `"+0.0"` -> `(0.0, "0.0")`, `"+0.00"` -> `(0.0, "0.00")`)
/// while preserving verbatim positive formatting (`"1e-5"`, `"0.050"`, `"20.0"`).
pub fn validate_vcf_nonneg_float_token(s: &str) -> Result<(f64, &str), &'static str> {
    if s.is_empty() || s.trim() != s {
        return Err("must be a non-empty trimmed float token");
    }
    if s.len() > 64 {
        return Err("must be <= 64 ASCII bytes");
    }
    if !s
        .bytes()
        .all(|b| matches!(b, b'0'..=b'9' | b'.' | b'+' | b'-' | b'e' | b'E'))
    {
        return Err("must contain only ASCII float characters [0-9.+-eE]");
    }
    let v = s
        .parse::<f64>()
        .map_err(|_| "invalid floating-point syntax")?;
    let neg_nonzero_mantissa = s.starts_with('-')
        && s.split(['e', 'E'])
            .next()
            .is_some_and(|m| m.bytes().any(|b| b.is_ascii_digit() && b != b'0'));
    if !v.is_finite() || v < 0.0 || neg_nonzero_mantissa {
        return Err("must be a finite number >= 0.0");
    }
    if v == 0.0 {
        Ok((0.0, s.strip_prefix(['-', '+']).unwrap_or(s)))
    } else {
        Ok((v, s))
    }
}

/// Inline alias for [`validate_vcf_nonneg_float_token`] retained for `--vcf-pval` callers.
#[inline]
pub fn validate_vcf_pval_token(s: &str) -> Result<(f64, &str), &'static str> {
    validate_vcf_nonneg_float_token(s)
}

/// Validates and normalizes a `--vcf-pval <FLOAT>` (`var2vcf_paired.pl -P`) token into
/// `(f64, String)` for CLI parsing and [`Config`] validation.
pub fn parse_vcf_pval_token(s: &str) -> Result<(f64, String), String> {
    validate_vcf_nonneg_float_token(s)
        .map(|(v, norm)| (v, norm.to_string()))
        .map_err(|reason| format!("Invalid --vcf-pval value '{s}': {reason}"))
}

/// Parses a non-negative VCF threshold `<FLOAT>` flag (`flag`, e.g. `"--vcf-qmean"`) into
/// [`VcfThreshold<f64>`], preserving the normalized raw token for Perl dualvar formatting.
pub fn parse_vcf_threshold_nonneg_f64(s: &str, flag: &str) -> Result<VcfThreshold<f64>, String> {
    let (value, norm) = validate_vcf_nonneg_float_token(s)
        .map_err(|reason| format!("Invalid {flag} value '{s}': {reason}"))?;
    Ok(VcfThreshold::with_raw(value, norm.to_string()))
}

/// Parses a unit-interval `[0.0, 1.0]` VCF float flag (`flag`, e.g. `"--vcf-gt-freq"`).
/// Canonicalizes signed zero (`-0.0` -> `0.0`) and rejects values `> 1.0` or `< 0.0`.
pub fn parse_vcf_unit_f64(s: &str, flag: &str) -> Result<f64, String> {
    let (value, _) = validate_vcf_nonneg_float_token(s)
        .map_err(|reason| format!("Invalid {flag} value '{s}': {reason}"))?;
    if value > 1.0 {
        return Err(format!(
            "Invalid {flag} value '{s}': must be a finite number in [0.0, 1.0]"
        ));
    }
    Ok(value)
}

/// Parses a trimmed base-10 non-negative `i32` (`>= 0`) for `--min-splitreads`.
pub fn parse_vcf_nonneg_i32(s: &str, flag: &str) -> Result<i32, String> {
    if s.is_empty() || s.trim() != s {
        return Err(format!("Invalid {flag} value '{s}'"));
    }
    let v = s
        .parse::<i32>()
        .map_err(|e| format!("Invalid {flag} value '{s}': {e}"))?;
    if v < 0 {
        return Err(format!(
            "Invalid {flag} value '{s}': must be an integer >= 0"
        ));
    }
    Ok(v)
}

/// Validates a non-negative VCF threshold `<INT>` token without allocating.
///
/// Enforces `1..=64` trimmed ASCII integer bytes (`[0-9+-]`), rejects negative values,
/// and canonicalizes `-0` (`"-0"` -> `(0, "0")`) while preserving leading zeros and `+`
/// signs verbatim (`"03"`, `"+02"`, `"010"`, `"00"`, `"+0"`) to match Perl dualvar
/// interpolation in `var2vcf_valid.pl` and `var2vcf_paired.pl`.
pub fn validate_vcf_nonneg_i32_token(s: &str) -> Result<(i32, &str), &'static str> {
    if s.is_empty() || s.trim() != s {
        return Err("must be a non-empty trimmed integer token");
    }
    if s.len() > 64 {
        return Err("must be <= 64 ASCII bytes");
    }
    if !s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'+' | b'-')) {
        return Err("must contain only ASCII integer characters [0-9+-]");
    }
    let v = s.parse::<i32>().map_err(|_| "invalid integer syntax")?;
    if v < 0 {
        return Err("must be an integer >= 0");
    }
    if v == 0 {
        Ok((0, s.strip_prefix('-').unwrap_or(s)))
    } else {
        Ok((v, s))
    }
}

/// Parses a non-negative VCF threshold `<INT>` flag (`flag`, e.g. `"--vcf-min-depth"`) into
/// [`VcfThreshold<i32>`], preserving the normalized raw token for Perl dualvar formatting.
pub fn parse_vcf_threshold_nonneg_i32(s: &str, flag: &str) -> Result<VcfThreshold<i32>, String> {
    let (value, norm) = validate_vcf_nonneg_i32_token(s)
        .map_err(|reason| format!("Invalid {flag} value '{s}': {reason}"))?;
    Ok(VcfThreshold::with_raw(value, norm.to_string()))
}

/// Resolves sample name(s) matching `VarDictLauncher.java:82-86, 206-268` and `var2vcf_paired.pl:45-48`.
/// Splits `bam_raw` ONLY on `'|'` (never on `':'`).
pub fn resolve_sample_names(
    bam_raw: &str,
    explicit_sample: Option<&str>,
    sample_regexp: Option<&str>,
    has_region: bool,
    emit_intermediate_or_splice: bool,
) -> String {
    let clean_pat = sample_regexp
        .map(strip_outer_slashes)
        .filter(|s| !s.is_empty());
    if let Some((bam1, bam2)) = bam_raw.split_once('|') {
        if has_region && emit_intermediate_or_splice {
            let mut base1 = match explicit_sample {
                Some(exp) if clean_pat.is_some() => exp.to_string(),
                Some(exp) => exp.split('|').next().unwrap_or(exp).to_string(),
                None => extract_sample_name_clean(bam_raw, clean_pat),
            };
            if let Some(pat) = clean_pat {
                if let Ok(re) = compile_sample_regex(pat) {
                    if let Some(caps) = re.captures(bam1) {
                        if let Some(m) = caps.get(1) {
                            base1 = m.as_str().to_string();
                        }
                    }
                }
            }
            base1
        } else if let Some(exp) = explicit_sample {
            exp.to_string()
        } else if emit_intermediate_or_splice {
            extract_sample_name_clean(bam_raw, clean_pat)
        } else {
            format!(
                "{}|{}",
                extract_sample_name_clean(bam1, clean_pat),
                extract_sample_name_clean(bam2, clean_pat)
            )
        }
    } else if let Some(exp) = explicit_sample {
        exp.to_string()
    } else {
        extract_sample_name_clean(bam_raw, clean_pat)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_match_vardict() {
        let c = Config::default();
        assert!((c.freq - 0.01).abs() < f64::EPSILON);
        assert_eq!(c.min_reads, 2);
        assert!((c.base_qual - 22.5).abs() < f64::EPSILON);
        assert_eq!(c.realign, 1);
        assert_eq!(c.flag_filter, 0x504);
        assert_eq!(c.samfilter_raw, "0x504");
        assert!((c.mfreq - 0.25).abs() < f64::EPSILON);
        assert!((c.nmfreq - 0.1).abs() < f64::EPSILON);
        assert_eq!(c.col_chr, 2);
        assert_eq!(c.col_start, 6);
        assert_eq!(c.col_end, 7);
        assert_eq!(c.col_seg_start, 9);
        assert_eq!(c.col_seg_end, 10);
        assert_eq!(c.col_gene, Some(12));
        assert_eq!(c.column_for_chromosome, None);
        assert_eq!(c.trim_bases_after, 0);
        assert_eq!(c.sample_regexp, None);
        assert!(!c.index_csi);
        assert_eq!(c.compat, COMPAT_VARDICTJAVA_1_8_3);
        assert!(!c.vcf_all_alleles);
        assert!(c.af_threshold_raw.is_none());
        assert!(!c.amplicon_single_primer);
        assert_eq!(c.vcf_min_splitreads, 1);
        assert!(!c.vcf_min_splitreads_explicit);
        assert!(c.orientation_bias.is_none());
        assert!(!c.is_long_read_preset());
        assert_eq!(c.tile_halo_bp(), SHORT_READ_TILE_HALO_BP);
        assert_eq!(c.effective_realign_window(151), 151);
        assert_eq!(c.effective_realign_window(18_432), 18_432);

        let core_desc = env!("CARGO_PKG_DESCRIPTION");
        assert!(
            core_desc.is_ascii(),
            "vardictrust-core description must be pure ASCII: {core_desc}"
        );
        assert!(
            core_desc.chars().count() <= 80,
            "vardictrust-core description must be <= 80 chars (got {}): {core_desc}",
            core_desc.chars().count()
        );
        assert!(
            !core_desc.ends_with('.'),
            "vardictrust-core description must not end with '.': {core_desc}"
        );
        assert!(
            core_desc.contains("VarDictRust"),
            "vardictrust-core description must contain 'VarDictRust': {core_desc}"
        );
        assert!(
            !core_desc.contains("--compat"),
            "vardictrust-core description must not contain '--compat': {core_desc}"
        );
    }

    #[test]
    fn compat_wave2_switches_and_min_splitreads_explicit_contract() {
        let vj = std::hint::black_box(COMPAT_VARDICTJAVA_1_8_3);
        assert!(!vj.cigar_homopolymer_merge);
        assert!(!vj.eqx_cigar_read_length);
        assert!(!vj.preserve_discordant_svs);
        assert!(!vj.mark_dup_sv_inclusive_end);
        assert!(!vj.sv_lazy_mate_pileup);
        assert!(!vj.exact_binary_half_even);

        let off = std::hint::black_box(COMPAT_OFF);
        assert!(off.cigar_homopolymer_merge);
        assert!(off.eqx_cigar_read_length);
        assert!(off.preserve_discordant_svs);
        assert!(off.mark_dup_sv_inclusive_end);
        assert!(off.sv_lazy_mate_pileup);
        assert!(off.exact_binary_half_even);

        let mut cfg = Config::default();
        assert!(!cfg.vcf_min_splitreads_explicit);
        cfg.vcf_min_splitreads_explicit = true;
        assert!(cfg.vcf_min_splitreads_explicit);
    }

    #[test]
    fn compat_target_and_profile_contract() {
        assert_eq!(CompatTarget::default(), CompatTarget::VardictJava183);
        assert_eq!(CompatTarget::VardictJava183.to_string(), "vardictjava");
        assert_eq!(CompatTarget::Off.to_string(), "off");
        assert_eq!(
            CompatTarget::VardictJava183.profile(),
            COMPAT_VARDICTJAVA_1_8_3
        );
        assert_eq!(CompatTarget::Off.profile(), COMPAT_OFF);
        assert_eq!(CompatProfile::default(), COMPAT_VARDICTJAVA_1_8_3);

        let vj = std::hint::black_box(COMPAT_VARDICTJAVA_1_8_3);
        let CompatProfile {
            target: vj_target,
            sanitize_sample_info,
            standard_dup_symbolic_alt,
            shift3_3prime_alleles,
            strict_region_bounds,
            suppress_pileup_sentinels,
            live_duprate,
            preserve_mixed_sex_contigs,
            cigar_homopolymer_merge,
            eqx_cigar_read_length,
            preserve_discordant_svs,
            mark_dup_sv_inclusive_end,
            sv_lazy_mate_pileup,
            exact_binary_half_even,
            reconcile_vd_dp,
            coordinate_sorted_vars,
            exact_35_overlap,
            exact_cigar_dlen_match,
            somatic_continue_after_bad_var,
            adaptor_all_consensus_dirs,
            canonical_sv_vcf_anchoring,
            paired_somatic_amplicon,
            cigar_strip_outer_hard_clips,
            nonnegative_subtracted_means,
            reconcile_strand_and_hq_sums,
            reconcile_rd_vd_dp,
            sanitize_iupac_alt_alleles,
            sv_respect_min_len,
            pileup_preserve_shifted_ref,
            recompute_vartype_after_adj_complex,
            strict_vcf_ad_number_r,
            omit_nonsv_vcf_end,
            canonical_vcf_gt,
            sclip_majority_count_first,
            mate_overlap_both_strands,
            canonical_vcf_complex_left_align,
            somatic_reconcile_split_alleles,
            adj_snv_full_sclip_match,
            indel_only_shift3,
            somatic_loh_homozygous_alt,
            mnp_exact_right_fold,
            strict_unspanned_lgins_stitch,
            consensus_bam_compat,
            insertion_hicov_and_local_amp_dp,
            mnp_cis_haplotype_phasing,
            complex_indel_and_lgins_concordance,
            spliced_overhang_and_homopolymer_filter,
            somatic_multiallelic_loh_rescue,
            continuous_pstd_qstd,
            sv_downstream_vcf_interop,
            tile_span_100k,
            consensus_n_exempt_with_include_n,
            complex_non_conflicting_ref_depth,
            pileup_left_align_sort_and_seam,
            cigar_rescue_anchored_dual_sclip,
            cigar_mnv_no_plus5_qcliff,
            somatic_is_noise_indel_strong,
            paired_pstd_respects_vcf_filter,
            adjust_mnp_sclip_min_span_support,
            sv_filter_proper_pair_and_dovetail_dup,
            sv_filter_weak_unpaired_split_inv,
            hi_check_bounded_by_af,
            sv_filter_long_unpaired_split_inv,
            somatic_likely_requires_tumor_af_gt_normal,
            sv_rescan_sink_guard,
            homopolymer_indel_noise_model,
            hybrid_multi_platform,
            soft_filter_pre_vcf_drops,
            orientation_bias_rc_deamination_coupling,
        } = vj;
        assert_eq!(vj_target, CompatTarget::VardictJava183);
        let vj_switches: [bool; 68] = [
            sanitize_sample_info,
            standard_dup_symbolic_alt,
            shift3_3prime_alleles,
            strict_region_bounds,
            suppress_pileup_sentinels,
            live_duprate,
            preserve_mixed_sex_contigs,
            cigar_homopolymer_merge,
            eqx_cigar_read_length,
            preserve_discordant_svs,
            mark_dup_sv_inclusive_end,
            sv_lazy_mate_pileup,
            exact_binary_half_even,
            reconcile_vd_dp,
            coordinate_sorted_vars,
            exact_35_overlap,
            exact_cigar_dlen_match,
            somatic_continue_after_bad_var,
            adaptor_all_consensus_dirs,
            canonical_sv_vcf_anchoring,
            paired_somatic_amplicon,
            cigar_strip_outer_hard_clips,
            nonnegative_subtracted_means,
            reconcile_strand_and_hq_sums,
            reconcile_rd_vd_dp,
            sanitize_iupac_alt_alleles,
            sv_respect_min_len,
            pileup_preserve_shifted_ref,
            recompute_vartype_after_adj_complex,
            strict_vcf_ad_number_r,
            omit_nonsv_vcf_end,
            canonical_vcf_gt,
            sclip_majority_count_first,
            mate_overlap_both_strands,
            canonical_vcf_complex_left_align,
            somatic_reconcile_split_alleles,
            adj_snv_full_sclip_match,
            indel_only_shift3,
            somatic_loh_homozygous_alt,
            mnp_exact_right_fold,
            strict_unspanned_lgins_stitch,
            consensus_bam_compat,
            insertion_hicov_and_local_amp_dp,
            mnp_cis_haplotype_phasing,
            complex_indel_and_lgins_concordance,
            spliced_overhang_and_homopolymer_filter,
            somatic_multiallelic_loh_rescue,
            continuous_pstd_qstd,
            sv_downstream_vcf_interop,
            tile_span_100k,
            consensus_n_exempt_with_include_n,
            complex_non_conflicting_ref_depth,
            pileup_left_align_sort_and_seam,
            cigar_rescue_anchored_dual_sclip,
            cigar_mnv_no_plus5_qcliff,
            somatic_is_noise_indel_strong,
            paired_pstd_respects_vcf_filter,
            adjust_mnp_sclip_min_span_support,
            sv_filter_proper_pair_and_dovetail_dup,
            sv_filter_weak_unpaired_split_inv,
            hi_check_bounded_by_af,
            sv_filter_long_unpaired_split_inv,
            somatic_likely_requires_tumor_af_gt_normal,
            sv_rescan_sink_guard,
            homopolymer_indel_noise_model,
            hybrid_multi_platform,
            soft_filter_pre_vcf_drops,
            orientation_bias_rc_deamination_coupling,
        ];
        assert!(vj_switches.iter().all(|&flag| !flag));

        let off = std::hint::black_box(COMPAT_OFF);
        let CompatProfile {
            target: off_target,
            sanitize_sample_info,
            standard_dup_symbolic_alt,
            shift3_3prime_alleles,
            strict_region_bounds,
            suppress_pileup_sentinels,
            live_duprate,
            preserve_mixed_sex_contigs,
            cigar_homopolymer_merge,
            eqx_cigar_read_length,
            preserve_discordant_svs,
            mark_dup_sv_inclusive_end,
            sv_lazy_mate_pileup,
            exact_binary_half_even,
            reconcile_vd_dp,
            coordinate_sorted_vars,
            exact_35_overlap,
            exact_cigar_dlen_match,
            somatic_continue_after_bad_var,
            adaptor_all_consensus_dirs,
            canonical_sv_vcf_anchoring,
            paired_somatic_amplicon,
            cigar_strip_outer_hard_clips,
            nonnegative_subtracted_means,
            reconcile_strand_and_hq_sums,
            reconcile_rd_vd_dp,
            sanitize_iupac_alt_alleles,
            sv_respect_min_len,
            pileup_preserve_shifted_ref,
            recompute_vartype_after_adj_complex,
            strict_vcf_ad_number_r,
            omit_nonsv_vcf_end,
            canonical_vcf_gt,
            sclip_majority_count_first,
            mate_overlap_both_strands,
            canonical_vcf_complex_left_align,
            somatic_reconcile_split_alleles,
            adj_snv_full_sclip_match,
            indel_only_shift3,
            somatic_loh_homozygous_alt,
            mnp_exact_right_fold,
            strict_unspanned_lgins_stitch,
            consensus_bam_compat,
            insertion_hicov_and_local_amp_dp,
            mnp_cis_haplotype_phasing,
            complex_indel_and_lgins_concordance,
            spliced_overhang_and_homopolymer_filter,
            somatic_multiallelic_loh_rescue,
            continuous_pstd_qstd,
            sv_downstream_vcf_interop,
            tile_span_100k,
            consensus_n_exempt_with_include_n,
            complex_non_conflicting_ref_depth,
            pileup_left_align_sort_and_seam,
            cigar_rescue_anchored_dual_sclip,
            cigar_mnv_no_plus5_qcliff,
            somatic_is_noise_indel_strong,
            paired_pstd_respects_vcf_filter,
            adjust_mnp_sclip_min_span_support,
            sv_filter_proper_pair_and_dovetail_dup,
            sv_filter_weak_unpaired_split_inv,
            hi_check_bounded_by_af,
            sv_filter_long_unpaired_split_inv,
            somatic_likely_requires_tumor_af_gt_normal,
            sv_rescan_sink_guard,
            homopolymer_indel_noise_model,
            hybrid_multi_platform,
            soft_filter_pre_vcf_drops,
            orientation_bias_rc_deamination_coupling,
        } = off;
        assert_eq!(off_target, CompatTarget::Off);
        let off_switches: [bool; 68] = [
            sanitize_sample_info,
            standard_dup_symbolic_alt,
            shift3_3prime_alleles,
            strict_region_bounds,
            suppress_pileup_sentinels,
            live_duprate,
            preserve_mixed_sex_contigs,
            cigar_homopolymer_merge,
            eqx_cigar_read_length,
            preserve_discordant_svs,
            mark_dup_sv_inclusive_end,
            sv_lazy_mate_pileup,
            exact_binary_half_even,
            reconcile_vd_dp,
            coordinate_sorted_vars,
            exact_35_overlap,
            exact_cigar_dlen_match,
            somatic_continue_after_bad_var,
            adaptor_all_consensus_dirs,
            canonical_sv_vcf_anchoring,
            paired_somatic_amplicon,
            cigar_strip_outer_hard_clips,
            nonnegative_subtracted_means,
            reconcile_strand_and_hq_sums,
            reconcile_rd_vd_dp,
            sanitize_iupac_alt_alleles,
            sv_respect_min_len,
            pileup_preserve_shifted_ref,
            recompute_vartype_after_adj_complex,
            strict_vcf_ad_number_r,
            omit_nonsv_vcf_end,
            canonical_vcf_gt,
            sclip_majority_count_first,
            mate_overlap_both_strands,
            canonical_vcf_complex_left_align,
            somatic_reconcile_split_alleles,
            adj_snv_full_sclip_match,
            indel_only_shift3,
            somatic_loh_homozygous_alt,
            mnp_exact_right_fold,
            strict_unspanned_lgins_stitch,
            consensus_bam_compat,
            insertion_hicov_and_local_amp_dp,
            mnp_cis_haplotype_phasing,
            complex_indel_and_lgins_concordance,
            spliced_overhang_and_homopolymer_filter,
            somatic_multiallelic_loh_rescue,
            continuous_pstd_qstd,
            sv_downstream_vcf_interop,
            tile_span_100k,
            consensus_n_exempt_with_include_n,
            complex_non_conflicting_ref_depth,
            pileup_left_align_sort_and_seam,
            cigar_rescue_anchored_dual_sclip,
            cigar_mnv_no_plus5_qcliff,
            somatic_is_noise_indel_strong,
            paired_pstd_respects_vcf_filter,
            adjust_mnp_sclip_min_span_support,
            sv_filter_proper_pair_and_dovetail_dup,
            sv_filter_weak_unpaired_split_inv,
            hi_check_bounded_by_af,
            sv_filter_long_unpaired_split_inv,
            somatic_likely_requires_tumor_af_gt_normal,
            sv_rescan_sink_guard,
            homopolymer_indel_noise_model,
            hybrid_multi_platform,
            soft_filter_pre_vcf_drops,
            orientation_bias_rc_deamination_coupling,
        ];
        assert!(off_switches.iter().all(|&flag| flag));

        for valid_vj in [
            "vardictjava",
            "VARDICTJAVA",
            "vardictjava-1.8.3",
            "VarDictJava-1.8.3",
            "1.8.3",
            " vardictjava ",
        ] {
            assert_eq!(
                parse_compat_target(valid_vj).unwrap(),
                CompatTarget::VardictJava183,
                "expected VardictJava183 for {valid_vj:?}"
            );
        }
        for valid_off in ["off", "OFF", " off ", "\toff\n"] {
            assert_eq!(
                parse_compat_target(valid_off).unwrap(),
                CompatTarget::Off,
                "expected Off for {valid_off:?}"
            );
        }
        for bad in ["modern", "foo", "", "-G"] {
            let err = parse_compat_target(bad).expect_err("expected Unsupported for bad compat");
            assert!(
                matches!(err, crate::types::VardictError::Unsupported(_)),
                "expected VardictError::Unsupported for {bad:?}, got {err:?}"
            );
            let expected_msg = format!(
                "--compat {bad} not supported; expected 'vardictjava' (or 'vardictjava-1.8.3' / '1.8.3'), 'v1.1' (or '1.1'), 'v1.2' (or '1.2'), 'v1.3' (or '1.3'), or 'off'"
            );
            assert_eq!(err.to_string(), format!("unsupported: {expected_msg}"));
        }

        // Cross-module Wave-1/Wave-2 contract checks
        assert_eq!(
            crate::output::vcf::reorder_chromosomes_with_compat(&["chrX", "X", "chr1"], false),
            crate::output::vcf::perl_reorder_chromosomes(&["chrX", "X", "chr1"])
        );
        assert_eq!(
            crate::output::vcf::reorder_chromosomes_with_compat(&["chrX", "X", "chr1"], true),
            vec!["chr1", "X", "chrX"]
        );
        let reference = crate::reference::Reference::new();
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(10),
            gene: "G1".to_string(),
            amplicon: None,
        };
        let cfg = Config::default();
        let mut parser =
            crate::cigar::parse::CigarParser::new(&reference, &region, &cfg, false, 0, 0, 0);
        parser.set_live_read_counts(100, 5);
    }

    #[test]
    fn java_integer_decode_table() {
        assert_eq!(java_integer_decode("0x504").unwrap(), 0x504);
        assert_eq!(java_integer_decode("0X504").unwrap(), 0x504);
        assert_eq!(java_integer_decode("#504").unwrap(), 0x504);
        assert_eq!(java_integer_decode("1284").unwrap(), 1284);
        assert_eq!(java_integer_decode("+1284").unwrap(), 1284);
        assert_eq!(java_integer_decode("02404").unwrap(), 0o2404);
        assert_eq!(java_integer_decode("0").unwrap(), 0);
        assert_eq!(java_integer_decode("00").unwrap(), 0);
        assert_eq!(java_integer_decode("-0x10").unwrap(), -16);
        assert_eq!(java_integer_decode("-010").unwrap(), -8);
        assert!(java_integer_decode("0x-1").is_err());
        assert!(java_integer_decode("0x+1").is_err());
        assert!(java_integer_decode("08").is_err());
        assert!(java_integer_decode("0xFFFFFFFF").is_err());
        assert!(java_integer_decode(" 10").is_err());
        assert!(java_integer_decode("").is_err());
    }

    #[test]
    fn extract_sample_name_and_pileup_overrides() {
        assert_eq!(
            extract_sample_name("/path/to/MySample.sorted.bam", None),
            "MySample"
        );
        assert_eq!(
            extract_sample_name("sample_ABC_123.bam", Some(r"sample_([A-Z]+)_\d+")),
            "ABC"
        );
        assert_eq!(extract_sample_name("", None), "null");

        let mut cfg = Config::default();
        cfg.apply_pileup_overrides();
        assert!((cfg.freq - 0.01).abs() < f64::EPSILON);
        assert_eq!(cfg.min_reads, 2);

        cfg.pileup = true;
        cfg.apply_pileup_overrides();
        assert!((cfg.freq - (-1.0)).abs() < f64::EPSILON);
        assert_eq!(cfg.min_reads, 0);
    }

    #[test]
    fn extract_sample_name_java_exact() {
        assert_eq!(
            extract_sample_name("/dir/foo_bar.sorted.dup.bam", None),
            "bar"
        );
        assert_eq!(extract_sample_name("/dir/foo.sorted.dup.bam", None), "foo");
        assert_eq!(
            extract_sample_name("/dir/fooXsorted.bam", None),
            "foo",
            "SAMPLE_PATTERN has unescaped '.' before 'sorted'"
        );
        assert_eq!(
            extract_sample_name("aligned_bams/NA12878.bam", None),
            "aligned",
            "SAMPLE_PATTERN2 matches 'aligned_bam' in directory name when applied to raw -b path"
        );
        assert_eq!(extract_sample_name("/dir/foo_bar.bam", None), "foo_bar");
        assert_eq!(extract_sample_name("/dir/foo.cram", None), "null");
        assert_eq!(
            extract_sample_name("t.bam|n.bam", None),
            "t.bam|n",
            "SAMPLE_PATTERN2 is greedy across `|` when applied to full bamRaw"
        );
        assert_eq!(
            extract_sample_name("/dir/sample_42.bam", Some("/sample_(\\d+)/")),
            "42"
        );
        // -n "/" and -n "//" strip outer slashes first to "" and fall through to SAMPLE_RE1
        assert_eq!(
            extract_sample_name("/dir/foo.sorted.dup.bam", Some("/")),
            "foo"
        );
        assert_eq!(
            extract_sample_name("/dir/foo.sorted.dup.bam", Some("//")),
            "foo"
        );

        // validate_sample_regexp checks
        assert_eq!(validate_sample_regexp(""), Ok(None));
        assert_eq!(validate_sample_regexp("/"), Ok(None));
        assert_eq!(validate_sample_regexp("//"), Ok(None));
        assert_eq!(
            validate_sample_regexp("/sample_(\\d+)/"),
            Ok(Some("sample_(\\d+)".to_string()))
        );
        assert!(validate_sample_regexp("([unclosed").is_err());
        assert!(validate_sample_regexp(r"(?<=/)([^/]+)\.bam$").is_err());

        // resolve_sample_names matrix (paired -R .var/-i, paired BED .var/-i, paired VCF, single)
        assert_eq!(
            resolve_sample_names("t.sorted.bam|n.sorted.bam", None, None, true, true),
            "t"
        );
        assert_eq!(
            resolve_sample_names("t.bam|n.bam", None, None, true, true),
            "t.bam|n"
        );
        assert_eq!(
            resolve_sample_names(
                "t_1.bam:t_2.bam|n_1.bam",
                None,
                Some(r":t_(\d+)\.bam"),
                true,
                true
            ),
            "2"
        );
        assert_eq!(
            resolve_sample_names("t_1.bam|n_2.bam", Some("EXP_T|EXP_N"), None, true, true),
            "EXP_T"
        );
        assert_eq!(
            resolve_sample_names(
                "t_1.bam|n_2.bam",
                Some("EXP_T|EXP_N"),
                Some(r"t_(\d+)"),
                true,
                true
            ),
            "1"
        );
        assert_eq!(
            resolve_sample_names(
                "t_1.bam|n_2.bam",
                Some("EXP_T|EXP_N"),
                Some(r"t_(\d+)"),
                false,
                true
            ),
            "EXP_T|EXP_N"
        );
        assert_eq!(
            resolve_sample_names("t.bam|n.bam", None, None, false, true),
            "t.bam|n"
        );
        assert_eq!(
            resolve_sample_names(
                "t_1.bam|n_2.bam",
                Some("EXP_T|EXP_N"),
                Some(r"t_(\d+)"),
                true,
                false
            ),
            "EXP_T|EXP_N"
        );
        assert_eq!(
            resolve_sample_names(
                "dir/T1.sorted.bam|dir/N1.sorted.bam",
                None,
                None,
                false,
                false
            ),
            "T1|N1"
        );
        assert_eq!(
            resolve_sample_names(
                "dir/s_T9.bam|dir/s_N8.bam",
                None,
                Some("s_([A-Z0-9]+)\\.bam"),
                true,
                false
            ),
            "T9|N8"
        );
        assert_eq!(
            resolve_sample_names(
                "dir/s_T9.bam",
                Some("EXPLICIT"),
                Some("s_([A-Z0-9]+)"),
                false,
                false
            ),
            "EXPLICIT"
        );
        assert_eq!(
            resolve_sample_names("a_1.bam:b_2.bam", None, Some(r":b_(\d+)\.bam"), false, true),
            "2"
        );
        // Single outer-slash strip (`CmdParser.java:86-93`): escaped trailing `\/` and `//...//` anchors
        assert_eq!(
            extract_sample_name("/mnt/cohort/SAMP_ESC/aln.bam", Some(r"/cohort\/([^/]+)\//")),
            "SAMP_ESC"
        );
        assert_eq!(
            resolve_sample_names(
                "/mnt/cohort/T_ESC/t.bam|/mnt/cohort/N_ESC/n.bam",
                None,
                Some(r"/cohort\/([^/]+)\//"),
                false,
                false,
            ),
            "T_ESC|N_ESC"
        );
        assert_eq!(
            resolve_sample_names(
                "/mnt/cohort/T_ESC/t.bam|/mnt/cohort/N_ESC/n.bam",
                None,
                Some(r"/cohort\/([^/]+)\//"),
                true,
                true,
            ),
            "T_ESC"
        );
        assert_eq!(
            extract_sample_name("/cohort/ANCHORED/aln.bam", Some(r"//cohort/([^/]+)//")),
            "ANCHORED"
        );
        assert_eq!(
            extract_sample_name("not_cohort/FAKE/aln_1.bam", Some(r"//cohort/([^/]+)//")),
            "aln_1",
            "double-slash pattern strips once to `/cohort/([^/]+)/` and must not match `not_cohort/`"
        );
    }

    #[test]
    fn vcf_threshold_constructors_and_defaults() {
        let c = Config::default();
        assert!(c.vcf_af.is_none());
        assert!(c.vcf_min_depth.is_none());
        assert!(c.vcf_min_vd.is_none());
        assert!(c.vcf_qmean.is_none());
        assert!(c.vcf_mapq.is_none());
        assert!(c.vcf_pmean.is_none());
        assert!(c.vcf_sn.is_none());
        assert!(c.vcf_max_nm.is_none());
        assert!(c.vcf_gt_freq.is_none());
        assert!(c.vcf_msi.is_none());
        assert!(c.vcf_cluster_dist.is_none());

        let t_new = VcfThreshold::new(20.0_f64);
        assert_eq!(t_new.value, 20.0);
        assert_eq!(t_new.raw, None);

        let t_from: VcfThreshold<f64> = 20.0.into();
        assert_eq!(t_from, t_new);

        let t_raw = VcfThreshold::with_raw(20.0, "20.0".to_string());
        assert_eq!(t_raw.value, 20.0);
        assert_eq!(t_raw.raw.as_deref(), Some("20.0"));
    }

    #[test]
    fn validate_vcf_nonneg_float_token_and_parsers() {
        let (v0, r0) = validate_vcf_nonneg_float_token("+0.00").unwrap();
        assert_eq!(v0.to_bits(), 0.0_f64.to_bits());
        assert_eq!(r0, "0.00");

        let (vn0, rn0) = validate_vcf_nonneg_float_token("-0").unwrap();
        assert_eq!(vn0.to_bits(), 0.0_f64.to_bits());
        assert_eq!(rn0, "0");

        let (vn00, rn00) = validate_vcf_nonneg_float_token("-0.0").unwrap();
        assert_eq!(vn00.to_bits(), 0.0_f64.to_bits());
        assert_eq!(rn00, "0.0");

        let (v_sci, r_sci) = validate_vcf_nonneg_float_token("1e-5").unwrap();
        assert_eq!(v_sci.to_bits(), 1e-5_f64.to_bits());
        assert_eq!(r_sci, "1e-5");

        let exact_64 = format!("0.{}", "0".repeat(62));
        assert_eq!(exact_64.len(), 64);
        assert!(validate_vcf_nonneg_float_token(&exact_64).is_ok());

        let over_64 = format!("0.{}", "0".repeat(63));
        assert_eq!(over_64.len(), 65);
        assert!(validate_vcf_nonneg_float_token(&over_64).is_err());

        for bad in [
            "", " 0.05", "0.05 ", "0.05\n", "0.05\t", "0.05;bad", "-0.01", "-1e-400", "-3", "NaN",
            "inf", "Infinity", "1e500", "0.01f", "-", "+", ".",
        ] {
            assert!(
                validate_vcf_nonneg_float_token(bad).is_err(),
                "expected Err for {bad:?}"
            );
        }

        let thr = parse_vcf_threshold_nonneg_f64("+0.00", "--vcf-af").unwrap();
        assert_eq!(thr.value.to_bits(), 0.0_f64.to_bits());
        assert_eq!(thr.raw.as_deref(), Some("0.00"));

        assert_eq!(
            parse_vcf_unit_f64("-0.0", "--vcf-gt-freq")
                .unwrap()
                .to_bits(),
            0.0_f64.to_bits()
        );
        assert_eq!(parse_vcf_unit_f64("1.0", "--vcf-gt-freq").unwrap(), 1.0);
        assert!(parse_vcf_unit_f64("1.0001", "--vcf-gt-freq").is_err());
        assert!(parse_vcf_unit_f64("-0.1", "--vcf-gt-freq").is_err());

        assert_eq!(parse_vcf_nonneg_i32("0", "--min-splitreads").unwrap(), 0);
        assert_eq!(parse_vcf_nonneg_i32("15", "--min-splitreads").unwrap(), 15);
        for bad_int in ["", " 1", "-1", "-3", "2.5", "0x2"] {
            assert!(
                parse_vcf_nonneg_i32(bad_int, "--min-splitreads").is_err(),
                "expected Err for {bad_int:?}"
            );
            assert!(
                validate_vcf_nonneg_i32_token(bad_int).is_err(),
                "expected validate_vcf_nonneg_i32_token Err for {bad_int:?}"
            );
        }
        assert_eq!(validate_vcf_nonneg_i32_token("03").unwrap(), (3, "03"));
        assert_eq!(validate_vcf_nonneg_i32_token("+02").unwrap(), (2, "+02"));
        assert_eq!(validate_vcf_nonneg_i32_token("010").unwrap(), (10, "010"));
        assert_eq!(validate_vcf_nonneg_i32_token("00").unwrap(), (0, "00"));
        assert_eq!(validate_vcf_nonneg_i32_token("+0").unwrap(), (0, "+0"));
        assert_eq!(validate_vcf_nonneg_i32_token("-0").unwrap(), (0, "0"));
        assert!(validate_vcf_nonneg_i32_token(&"0".repeat(64)).is_ok());
        assert!(validate_vcf_nonneg_i32_token(&"0".repeat(65)).is_err());
        assert_eq!(
            parse_vcf_threshold_nonneg_i32("03", "--vcf-min-depth").unwrap(),
            VcfThreshold::with_raw(3, "03".to_string())
        );
        assert_eq!(
            parse_vcf_threshold_nonneg_i32("+02", "--vcf-min-vd").unwrap(),
            VcfThreshold::with_raw(2, "+02".to_string())
        );
        assert_eq!(
            parse_vcf_threshold_nonneg_i32("010", "--vcf-cluster-dist").unwrap(),
            VcfThreshold::with_raw(10, "010".to_string())
        );
        assert_eq!(
            parse_vcf_threshold_nonneg_i32("-0", "--vcf-cluster-dist").unwrap(),
            VcfThreshold::with_raw(0, "0".to_string())
        );
    }

    #[test]
    fn config_validate_vcf_thresholds_checks_all_fields() {
        let mut cfg = Config {
            af_threshold: -0.0,
            vcf_pval: -0.0,
            vcf_pval_raw: Some("-0.0".to_string()),
            vcf_af: Some(VcfThreshold::with_raw(-0.0, "+0.00".to_string())),
            vcf_min_depth: Some(VcfThreshold::with_raw(3, "03".to_string())),
            vcf_min_vd: Some(VcfThreshold::with_raw(2, "+02".to_string())),
            vcf_qmean: Some(VcfThreshold::with_raw(20.0, "20.0".to_string())),
            vcf_mapq: Some(VcfThreshold::with_raw(0.0, "-0".to_string())),
            vcf_pmean: Some(VcfThreshold::with_raw(7.5, "7.5".to_string())),
            vcf_sn: Some(VcfThreshold::new(2.0)),
            vcf_max_nm: Some(VcfThreshold::with_raw(4.0, "4.0".to_string())),
            vcf_gt_freq: Some(-0.0),
            vcf_msi: Some(VcfThreshold::with_raw(10.5, "10.5".to_string())),
            vcf_cluster_dist: Some(VcfThreshold::with_raw(0, "-0".to_string())),
            ..Config::default()
        };
        cfg.validate_vcf_thresholds().unwrap();
        assert_eq!(cfg.af_threshold.to_bits(), 0.0_f64.to_bits());
        assert_eq!(cfg.vcf_pval.to_bits(), 0.0_f64.to_bits());
        assert_eq!(cfg.vcf_pval_raw.as_deref(), Some("0.0"));
        assert_eq!(
            cfg.vcf_af.as_ref().unwrap().value.to_bits(),
            0.0_f64.to_bits()
        );
        assert_eq!(cfg.vcf_af.as_ref().unwrap().raw.as_deref(), Some("0.00"));
        assert_eq!(
            cfg.vcf_min_depth.as_ref().unwrap().raw.as_deref(),
            Some("03")
        );
        assert_eq!(cfg.vcf_min_vd.as_ref().unwrap().raw.as_deref(), Some("+02"));
        assert_eq!(
            cfg.vcf_cluster_dist.as_ref().unwrap().raw.as_deref(),
            Some("0")
        );
        assert_eq!(cfg.vcf_mapq.as_ref().unwrap().raw.as_deref(), Some("0"));
        assert_eq!(cfg.vcf_gt_freq.unwrap().to_bits(), 0.0_f64.to_bits());

        // Reject negative integer overrides, >1.0 gt_freq, mismatched/hostile raw tokens
        let mut bad_depth = Config {
            vcf_min_depth: Some(VcfThreshold::new(-1)),
            ..Config::default()
        };
        assert!(bad_depth.validate_vcf_thresholds().is_err());

        let mut bad_vd = Config {
            vcf_min_vd: Some(VcfThreshold::new(-2)),
            ..Config::default()
        };
        assert!(bad_vd.validate_vcf_thresholds().is_err());

        let mut bad_cluster = Config {
            vcf_cluster_dist: Some(VcfThreshold::new(-5)),
            ..Config::default()
        };
        assert!(bad_cluster.validate_vcf_thresholds().is_err());

        let mut bad_int_raw_mismatch = Config {
            vcf_cluster_dist: Some(VcfThreshold::with_raw(10, "015".to_string())),
            ..Config::default()
        };
        assert!(bad_int_raw_mismatch.validate_vcf_thresholds().is_err());

        let mut bad_gt = Config {
            vcf_gt_freq: Some(1.1),
            ..Config::default()
        };
        assert!(bad_gt.validate_vcf_thresholds().is_err());

        let mut bad_raw_mismatch = Config {
            vcf_qmean: Some(VcfThreshold::with_raw(20.0, "25.0".to_string())),
            ..Config::default()
        };
        assert!(bad_raw_mismatch.validate_vcf_thresholds().is_err());

        let mut bad_raw_inject = Config {
            vcf_qmean: Some(VcfThreshold::with_raw(20.0, "20.0\n##evil".to_string())),
            ..Config::default()
        };
        assert!(bad_raw_inject.validate_vcf_thresholds().is_err());

        let mut bad_raw_over64 = Config {
            vcf_msi: Some(VcfThreshold::with_raw(0.0, format!("0.{}", "0".repeat(63)))),
            ..Config::default()
        };
        assert!(bad_raw_over64.validate_vcf_thresholds().is_err());
    }

    #[test]
    fn batch12_parse_java_number_usize_enforces_java_int_bounds() {
        assert_eq!(parse_java_number_usize("0").unwrap(), 0);
        assert_eq!(
            parse_java_number_usize("2147483647").unwrap(),
            i32::MAX as usize
        );
        for bad in [
            "-1",
            "2147483648",
            "18446744073709551615",
            "\x00all_cores",
            "",
            " 1",
        ] {
            assert!(
                parse_java_number_usize(bad).is_err(),
                "expected Err from parse_java_number_usize({bad:?})"
            );
        }
    }

    #[test]
    fn wave4_schema_compat_21_java_float_and_amplicon_concordance_contract() {
        use std::collections::HashSet;

        let amp_a = AmpliconConcordance {
            gdamp: 3,
            tlamp: 4,
            ncamp: 1,
            ampflag: true,
        };
        let amp_b = amp_a;
        assert_eq!(amp_a, amp_b);
        let mut set = HashSet::new();
        assert!(set.insert(amp_a));
        assert!(!set.insert(amp_b));

        for (raw, expected) in [
            ("1e-5", 1e-5),
            ("1E-5", 1e-5),
            ("1e1", 10.0),
            ("1.5e2", 150.0),
            ("0.05d", 0.05),
            ("0.05f", 0.05),
            (" 0.05D ", 0.05),
            (" 1e-5f ", 1e-5),
            (".01", 0.01),
            ("0e0", 0.0),
        ] {
            let got = parse_java_number_f64(raw)
                .unwrap_or_else(|e| panic!("parse_java_number_f64({raw:?}) failed: {e}"));
            assert!(
                (got - expected).abs() <= 1e-15,
                "raw={raw:?}: got {got}, expected {expected}"
            );
        }
        assert!(parse_java_number_i32("1e1").is_err());
        for bad in [
            "1e", "e", "1e500", "-1e500", "NaN", "inf", "Infinity", " 10", "10 ", "",
        ] {
            assert!(
                parse_java_number_f64(bad).is_err(),
                "expected Err from parse_java_number_f64({bad:?})"
            );
        }

        let var_new = crate::variations::Variation::new();
        assert!(!var_new.pre_anchored_dup);
        assert!(!crate::variations::Variation::default().pre_anchored_dup);

        let som = crate::postprocess::somatic::SomaticVariant {
            variant1: crate::variations::Variant::new(),
            variant2: None,
            status: "StrongSomatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: Some(amp_a),
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        assert_eq!(som.tumor_amplicon, Some(amp_a));
        assert!(som.normal_amplicon.is_none());

        let mut cfg_af = Config {
            af_threshold: -0.0,
            af_threshold_raw: Some("-0.0".to_string()),
            ..Config::default()
        };
        cfg_af.validate_vcf_thresholds().unwrap();
        assert_eq!(cfg_af.af_threshold.to_bits(), 0.0_f64.to_bits());
        assert_eq!(cfg_af.af_threshold_raw.as_deref(), Some("0.0"));

        let mut bad_af_mismatch = Config {
            af_threshold: 0.05,
            af_threshold_raw: Some("0.01".to_string()),
            ..Config::default()
        };
        assert!(bad_af_mismatch.validate_vcf_thresholds().is_err());

        let mut bad_af_inject = Config {
            af_threshold: 0.05,
            af_threshold_raw: Some("0.05;evil".to_string()),
            ..Config::default()
        };
        assert!(bad_af_inject.validate_vcf_thresholds().is_err());
    }

    #[test]
    fn amplicon_overlap_accepts_full_java_double_grammar() {
        assert_eq!(parse_amplicon_param("10:0.95d"), Some((10, 0.95)));
        assert_eq!(parse_amplicon_param("10:0.95F"), Some((10, 0.95)));
        assert_eq!(parse_amplicon_param("10: .5 "), Some((10, 0.5)));
        assert_eq!(parse_amplicon_param("10:1e1"), Some((10, 10.0)));
        assert_eq!(parse_amplicon_param("10:0x1.0p-1"), Some((10, 0.5)));
        assert_eq!(parse_amplicon_param("10: 0x1.8p1 "), Some((10, 3.0)));
        assert_eq!(parse_amplicon_param("10:-0x1p3"), Some((10, -8.0)));
        assert_eq!(parse_amplicon_param("10:0x0p100000"), Some((10, 0.0)));
        assert_eq!(
            parse_amplicon_param("10:0x1p100000"),
            Some((10, f64::INFINITY))
        );
        // Java's String.trim() strips code points <= U+0020 only.
        assert_eq!(parse_amplicon_param("10:\t0.5\u{0}"), Some((10, 0.5)));
        assert_eq!(
            parse_amplicon_param("10:Infinity"),
            Some((10, f64::INFINITY))
        );
        assert!(
            parse_amplicon_param("10:NaN").is_some_and(|(_, v)| v.is_nan()),
            "Double.parseDouble accepts NaN"
        );
        // Java rejects these spellings/grammars.
        assert!(parse_amplicon_param("10:inf").is_none());
        assert!(parse_amplicon_param("10:\u{a0}0.5").is_none());
        assert!(parse_amplicon_param("10:NaNf").is_none());
        assert!(parse_amplicon_param("10:Infinityd").is_none());
        assert!(parse_amplicon_param("10:0x1p").is_none());
        assert!(parse_amplicon_param("10:0x.p1").is_none());
        assert!(parse_amplicon_param("10:0.95dd").is_none());
    }

    #[test]
    fn hex_float_long_significand_does_not_overflow_before_exponent_scales_it() {
        // `0x1` followed by 256 zeroes is 2^1024; `p-1024` scales it back to exactly
        // 1.0. Accumulating the significand in f64 reaches Infinity first, and no
        // later multiplication by 2^-1024 can recover the finite value.
        let zeros = "0".repeat(256);
        assert_eq!(parse_java_double(&format!("0x1{zeros}p-1024")), Ok(1.0));
        // Neighbours: dropped low digits only act through the sticky bit.
        assert_eq!(
            parse_java_double(&format!("0x1{}8p-1024", "0".repeat(255))),
            Ok(1.0)
        );
        assert_eq!(
            parse_java_double(&format!("0x1{}8p-1023", "0".repeat(255))),
            Ok(2.0)
        );
        assert_eq!(parse_java_double(&format!("0x1{zeros}p-1025")), Ok(0.5));
        // Rounding still applies at the edges of the exponent range.
        assert_eq!(parse_java_double("0x1.00000000000008p0"), Ok(1.0));
        assert_eq!(
            parse_java_double("0x1.00000000000018p0"),
            Ok(1.0 + 2.0f64.powi(-51))
        );
        assert_eq!(parse_java_double("0x1p-1074"), Ok(f64::from_bits(1)));
        assert_eq!(parse_java_double("0x1p-1075"), Ok(0.0));
        assert_eq!(parse_java_double("0x1.8p-1075"), Ok(f64::from_bits(1)));
        assert_eq!(parse_java_double("0x1p1024"), Ok(f64::INFINITY));
    }

    #[test]
    fn workflow_preset_display_parse_and_from_preset_contract() {
        use crate::types::VardictError;

        assert_eq!(Config::default().preset, None);
        assert_eq!(WorkflowPreset::Wgs.as_str(), "wgs");
        assert_eq!(WorkflowPreset::Somatic.as_str(), "somatic");
        assert_eq!(WorkflowPreset::Wes.as_str(), "wes");
        assert_eq!(WorkflowPreset::Amplicon.as_str(), "amplicon");
        assert_eq!(WorkflowPreset::Ctdna.as_str(), "ctdna");
        assert_eq!(WorkflowPreset::Hifi.as_str(), "hifi");
        assert_eq!(WorkflowPreset::Ont.as_str(), "ont");
        assert_eq!(WorkflowPreset::Ultima.as_str(), "ultima");
        assert_eq!(WorkflowPreset::Wgs.to_string(), "wgs");
        assert_eq!(WorkflowPreset::Somatic.to_string(), "somatic");
        assert_eq!(WorkflowPreset::Wes.to_string(), "wes");
        assert_eq!(WorkflowPreset::Amplicon.to_string(), "amplicon");
        assert_eq!(WorkflowPreset::Ctdna.to_string(), "ctdna");
        assert_eq!(WorkflowPreset::Hifi.to_string(), "hifi");
        assert_eq!(WorkflowPreset::Ont.to_string(), "ont");
        assert_eq!(WorkflowPreset::Ultima.to_string(), "ultima");

        for (raw, exp) in [
            ("wgs", WorkflowPreset::Wgs),
            ("WGS", WorkflowPreset::Wgs),
            ("  wgs  ", WorkflowPreset::Wgs),
            ("somatic", WorkflowPreset::Somatic),
            ("SOMATIC", WorkflowPreset::Somatic),
            ("  somatic  ", WorkflowPreset::Somatic),
            ("wes", WorkflowPreset::Wes),
            ("WES", WorkflowPreset::Wes),
            ("amplicon", WorkflowPreset::Amplicon),
            ("Amplicon", WorkflowPreset::Amplicon),
            ("ctdna", WorkflowPreset::Ctdna),
            ("ctDNA", WorkflowPreset::Ctdna),
            ("hifi", WorkflowPreset::Hifi),
            ("HiFi", WorkflowPreset::Hifi),
            (" hifi ", WorkflowPreset::Hifi),
            ("ont", WorkflowPreset::Ont),
            ("ONT", WorkflowPreset::Ont),
            (" ont ", WorkflowPreset::Ont),
            ("ultima", WorkflowPreset::Ultima),
            ("Ultima", WorkflowPreset::Ultima),
            (" ultima ", WorkflowPreset::Ultima),
        ] {
            assert_eq!(
                parse_workflow_preset(raw).unwrap(),
                exp,
                "failed for {raw:?}"
            );
            assert_eq!(
                raw.parse::<WorkflowPreset>().unwrap(),
                exp,
                "FromStr failed for {raw:?}"
            );
        }

        for bad in [
            "",
            "   ",
            "unknown",
            "-G",
            "wgs\n",
            "\twgs",
            "wgs\r",
            "wgs\x7f",
            "\x1b]52;c;dGVzdA==\x07",
            &"x".repeat(120),
        ] {
            let err = parse_workflow_preset(bad).expect_err("invalid preset must return Parse");
            assert!(
                matches!(err, VardictError::Parse(_)),
                "expected Parse for {bad:?}, got {err:?}"
            );
            assert!(bad.parse::<WorkflowPreset>().is_err());
            let msg = err.to_string();
            assert!(
                msg.contains("Invalid --preset") && !msg.bytes().any(|b| b < 0x20 || b == 0x7F),
                "error message must be sanitized and free of control chars: {msg:?}"
            );
        }

        for preset in [
            WorkflowPreset::Wgs,
            WorkflowPreset::Wes,
            WorkflowPreset::Amplicon,
            WorkflowPreset::Ctdna,
            WorkflowPreset::Hifi,
            WorkflowPreset::Ont,
            WorkflowPreset::Ultima,
        ] {
            let mut cfg = Config::from_preset(preset);
            assert_eq!(cfg.preset, Some(preset));
            assert_eq!(cfg.compat, COMPAT_OFF);
            let CompatProfile {
                target: preset_target,
                sanitize_sample_info,
                standard_dup_symbolic_alt,
                shift3_3prime_alleles,
                strict_region_bounds,
                suppress_pileup_sentinels,
                live_duprate,
                preserve_mixed_sex_contigs,
                cigar_homopolymer_merge,
                eqx_cigar_read_length,
                preserve_discordant_svs,
                mark_dup_sv_inclusive_end,
                sv_lazy_mate_pileup,
                exact_binary_half_even,
                reconcile_vd_dp,
                coordinate_sorted_vars,
                exact_35_overlap,
                exact_cigar_dlen_match,
                somatic_continue_after_bad_var,
                adaptor_all_consensus_dirs,
                canonical_sv_vcf_anchoring,
                paired_somatic_amplicon,
                cigar_strip_outer_hard_clips,
                nonnegative_subtracted_means,
                reconcile_strand_and_hq_sums,
                reconcile_rd_vd_dp,
                sanitize_iupac_alt_alleles,
                sv_respect_min_len,
                pileup_preserve_shifted_ref,
                recompute_vartype_after_adj_complex,
                strict_vcf_ad_number_r,
                omit_nonsv_vcf_end,
                canonical_vcf_gt,
                sclip_majority_count_first,
                mate_overlap_both_strands,
                canonical_vcf_complex_left_align,
                somatic_reconcile_split_alleles,
                adj_snv_full_sclip_match,
                indel_only_shift3,
                somatic_loh_homozygous_alt,
                mnp_exact_right_fold,
                strict_unspanned_lgins_stitch,
                consensus_bam_compat,
                insertion_hicov_and_local_amp_dp,
                mnp_cis_haplotype_phasing,
                complex_indel_and_lgins_concordance,
                spliced_overhang_and_homopolymer_filter,
                somatic_multiallelic_loh_rescue,
                continuous_pstd_qstd,
                sv_downstream_vcf_interop,
                tile_span_100k,
                consensus_n_exempt_with_include_n,
                complex_non_conflicting_ref_depth,
                pileup_left_align_sort_and_seam,
                cigar_rescue_anchored_dual_sclip,
                cigar_mnv_no_plus5_qcliff,
                somatic_is_noise_indel_strong,
                paired_pstd_respects_vcf_filter,
                adjust_mnp_sclip_min_span_support,
                sv_filter_proper_pair_and_dovetail_dup,
                sv_filter_weak_unpaired_split_inv,
                hi_check_bounded_by_af,
                sv_filter_long_unpaired_split_inv,
                somatic_likely_requires_tumor_af_gt_normal,
                sv_rescan_sink_guard,
                homopolymer_indel_noise_model,
                hybrid_multi_platform,
                soft_filter_pre_vcf_drops,
                orientation_bias_rc_deamination_coupling,
            } = cfg.compat;
            assert_eq!(preset_target, CompatTarget::Off);
            let preset_switches: [bool; 68] = [
                sanitize_sample_info,
                standard_dup_symbolic_alt,
                shift3_3prime_alleles,
                strict_region_bounds,
                suppress_pileup_sentinels,
                live_duprate,
                preserve_mixed_sex_contigs,
                cigar_homopolymer_merge,
                eqx_cigar_read_length,
                preserve_discordant_svs,
                mark_dup_sv_inclusive_end,
                sv_lazy_mate_pileup,
                exact_binary_half_even,
                reconcile_vd_dp,
                coordinate_sorted_vars,
                exact_35_overlap,
                exact_cigar_dlen_match,
                somatic_continue_after_bad_var,
                adaptor_all_consensus_dirs,
                canonical_sv_vcf_anchoring,
                paired_somatic_amplicon,
                cigar_strip_outer_hard_clips,
                nonnegative_subtracted_means,
                reconcile_strand_and_hq_sums,
                reconcile_rd_vd_dp,
                sanitize_iupac_alt_alleles,
                sv_respect_min_len,
                pileup_preserve_shifted_ref,
                recompute_vartype_after_adj_complex,
                strict_vcf_ad_number_r,
                omit_nonsv_vcf_end,
                canonical_vcf_gt,
                sclip_majority_count_first,
                mate_overlap_both_strands,
                canonical_vcf_complex_left_align,
                somatic_reconcile_split_alleles,
                adj_snv_full_sclip_match,
                indel_only_shift3,
                somatic_loh_homozygous_alt,
                mnp_exact_right_fold,
                strict_unspanned_lgins_stitch,
                consensus_bam_compat,
                insertion_hicov_and_local_amp_dp,
                mnp_cis_haplotype_phasing,
                complex_indel_and_lgins_concordance,
                spliced_overhang_and_homopolymer_filter,
                somatic_multiallelic_loh_rescue,
                continuous_pstd_qstd,
                sv_downstream_vcf_interop,
                tile_span_100k,
                consensus_n_exempt_with_include_n,
                complex_non_conflicting_ref_depth,
                pileup_left_align_sort_and_seam,
                cigar_rescue_anchored_dual_sclip,
                cigar_mnv_no_plus5_qcliff,
                somatic_is_noise_indel_strong,
                paired_pstd_respects_vcf_filter,
                adjust_mnp_sclip_min_span_support,
                sv_filter_proper_pair_and_dovetail_dup,
                sv_filter_weak_unpaired_split_inv,
                hi_check_bounded_by_af,
                sv_filter_long_unpaired_split_inv,
                somatic_likely_requires_tumor_af_gt_normal,
                sv_rescan_sink_guard,
                homopolymer_indel_noise_model,
                hybrid_multi_platform,
                soft_filter_pre_vcf_drops,
                orientation_bias_rc_deamination_coupling,
            ];
            assert!(
                preset_switches.iter().all(|&flag| flag),
                "expected all 68 CompatProfile switches enabled for preset {preset}"
            );
            assert!(cfg.zero_based);
            assert!(!cfg.zero_based_defined);
            assert!(cfg.af_threshold_raw.is_none());
            cfg.validate_vcf_thresholds()
                .expect("preset thresholds must validate");
        }

        let wgs = Config::from_preset(WorkflowPreset::Wgs);
        assert_eq!(
            (
                wgs.col_chr,
                wgs.col_start,
                wgs.col_end,
                wgs.col_seg_start,
                wgs.col_seg_end,
                wgs.col_gene,
                wgs.column_for_chromosome
            ),
            (0, 1, 2, 1, 2, Some(3), Some(0))
        );
        assert!((wgs.freq - 0.05).abs() < f64::EPSILON);
        assert!((wgs.af_threshold - 0.05).abs() < f64::EPSILON);
        assert_eq!(wgs.min_reads, 2);
        assert_eq!(wgs.vcf_af, Some(VcfThreshold::new(0.05)));
        assert_eq!(wgs.vcf_min_depth, Some(VcfThreshold::new(10)));
        assert_eq!(wgs.vcf_min_vd, Some(VcfThreshold::new(3)));
        assert_eq!(wgs.vcf_qmean, None);
        assert_eq!(wgs.vcf_mapq, Some(VcfThreshold::new(20.0)));
        assert_eq!(wgs.amplicon, None);
        assert!(wgs.unique_mode_alignment_enabled);

        let somatic = Config::from_preset(WorkflowPreset::Somatic);
        assert_eq!(somatic.column_for_chromosome, Some(0));
        assert!((somatic.freq - 0.05).abs() < f64::EPSILON);
        assert!((somatic.af_threshold - 0.05).abs() < f64::EPSILON);
        assert_eq!(somatic.min_reads, 2);
        assert_eq!(somatic.vcf_af, Some(VcfThreshold::new(0.05)));
        assert_eq!(somatic.vcf_min_depth, Some(VcfThreshold::new(10)));
        assert_eq!(somatic.vcf_min_vd, Some(VcfThreshold::new(3)));
        assert_eq!(somatic.vcf_mapq, Some(VcfThreshold::new(20.0)));
        assert!((somatic.lofreq - 0.02).abs() < f64::EPSILON);
        assert!((somatic.vcf_pval - 0.01).abs() < f64::EPSILON);
        assert!(somatic.unique_mode_alignment_enabled);
        assert!(!somatic.vcf_paired_strict);
        assert_eq!(
            somatic.orientation_bias,
            Some(OrientationBiasConfig::learned())
        );
        assert_eq!(
            somatic.noise_model,
            Some(crate::noise::NoiseModelConfig::default())
        );
        assert_eq!(somatic.amplicon, None);

        let wes = Config::from_preset(WorkflowPreset::Wes);
        assert_eq!(wes.column_for_chromosome, Some(0));
        assert!((wes.freq - 0.01).abs() < f64::EPSILON);
        assert!((wes.af_threshold - 0.01).abs() < f64::EPSILON);
        assert_eq!(wes.min_reads, 2);
        assert_eq!(wes.vcf_af, Some(VcfThreshold::new(0.02)));
        assert_eq!(wes.vcf_min_depth, Some(VcfThreshold::new(20)));
        assert_eq!(wes.vcf_min_vd, Some(VcfThreshold::new(4)));
        assert_eq!(wes.vcf_qmean, None);
        assert_eq!(wes.vcf_mapq, Some(VcfThreshold::new(20.0)));
        assert_eq!(wes.flag_filter, 0x504);
        assert_eq!(wes.samfilter_raw, "0x504");
        assert!(!wes.unique_mode_alignment_enabled);

        let amp = Config::from_preset(WorkflowPreset::Amplicon);
        assert_eq!(amp.column_for_chromosome, None);
        assert_eq!(amp.amplicon.as_deref(), Some("10:0.95"));
        assert!(!amp.dedup);
        assert_eq!(amp.flag_filter, 0x104);
        assert_eq!(amp.samfilter_raw, "0x104");
        assert!((amp.freq - 0.01).abs() < f64::EPSILON);
        assert!((amp.af_threshold - 0.01).abs() < f64::EPSILON);
        assert_eq!(amp.min_reads, 2);
        assert_eq!(amp.vcf_af, Some(VcfThreshold::new(0.01)));
        assert_eq!(amp.vcf_min_depth, Some(VcfThreshold::new(50)));
        assert_eq!(amp.vcf_min_vd, Some(VcfThreshold::new(5)));
        assert_eq!(amp.vcf_qmean, None);
        assert_eq!(amp.vcf_mapq, Some(VcfThreshold::new(20.0)));
        assert!(!amp.unique_mode_alignment_enabled);

        let ctdna = Config::from_preset(WorkflowPreset::Ctdna);
        assert_eq!(ctdna.flag_filter, 0x504);
        assert_eq!(ctdna.samfilter_raw, "0x504");
        assert_eq!(ctdna.column_for_chromosome, Some(0));
        assert!((ctdna.freq - 0.001).abs() < f64::EPSILON);
        assert!((ctdna.af_threshold - 0.001).abs() < f64::EPSILON);
        assert_eq!(ctdna.min_reads, 3);
        assert_eq!(ctdna.vcf_af, Some(VcfThreshold::new(0.002)));
        assert_eq!(ctdna.vcf_min_depth, Some(VcfThreshold::new(100)));
        assert_eq!(ctdna.vcf_min_vd, Some(VcfThreshold::new(4)));
        assert_eq!(ctdna.vcf_qmean, Some(VcfThreshold::new(25.0)));
        assert_eq!(ctdna.vcf_mapq, Some(VcfThreshold::new(20.0)));
        assert!(!ctdna.unique_mode_alignment_enabled);
    }

    #[test]
    fn test_lane3_compat_profile_all_switches_exhaustive_roundtrip() {
        let specs = CompatProfile::all_switches();
        assert_eq!(specs.len(), COMPAT_SWITCH_COUNT);
        assert_eq!(COMPAT_SWITCH_COUNT, 68);
        assert_eq!(specs[0].name, "sanitize_sample_info");
        assert_eq!(specs[40].name, "strict_unspanned_lgins_stitch");
        assert_eq!(specs[41].name, "consensus_bam_compat");
        assert_eq!(specs[42].name, "insertion_hicov_and_local_amp_dp");
        assert_eq!(specs[43].name, "mnp_cis_haplotype_phasing");
        assert_eq!(specs[44].name, "complex_indel_and_lgins_concordance");
        assert_eq!(specs[45].name, "spliced_overhang_and_homopolymer_filter");
        assert_eq!(specs[46].name, "somatic_multiallelic_loh_rescue");
        assert_eq!(specs[47].name, "continuous_pstd_qstd");
        assert_eq!(specs[48].name, "sv_downstream_vcf_interop");
        assert_eq!(specs[49].name, "tile_span_100k");
        assert_eq!(specs[50].name, "consensus_n_exempt_with_include_n");
        assert_eq!(specs[51].name, "complex_non_conflicting_ref_depth");
        assert_eq!(specs[52].name, "pileup_left_align_sort_and_seam");
        assert_eq!(specs[53].name, "cigar_rescue_anchored_dual_sclip");
        assert_eq!(specs[54].name, "cigar_mnv_no_plus5_qcliff");
        assert_eq!(specs[55].name, "somatic_is_noise_indel_strong");
        assert_eq!(specs[56].name, "paired_pstd_respects_vcf_filter");
        assert_eq!(specs[57].name, "adjust_mnp_sclip_min_span_support");
        assert_eq!(specs[58].name, "sv_filter_proper_pair_and_dovetail_dup");
        assert_eq!(specs[59].name, "sv_filter_weak_unpaired_split_inv");
        assert_eq!(specs[60].name, "hi_check_bounded_by_af");
        assert_eq!(specs[61].name, "sv_filter_long_unpaired_split_inv");
        assert_eq!(specs[62].name, "somatic_likely_requires_tumor_af_gt_normal");
        assert_eq!(specs[63].name, "sv_rescan_sink_guard");
        assert_eq!(specs[64].name, "homopolymer_indel_noise_model");
        assert_eq!(specs[65].name, "hybrid_multi_platform");
        assert_eq!(specs[66].name, "soft_filter_pre_vcf_drops");
        assert_eq!(
            specs[COMPAT_SWITCH_COUNT - 1].name,
            "orientation_bias_rc_deamination_coupling"
        );

        let mut seen_names = std::collections::HashSet::new();
        for (idx, spec) in specs.iter().enumerate() {
            assert_eq!(spec.index, idx, "spec index mismatch at {idx}");
            assert!(!spec.name.is_empty(), "empty switch name at {idx}");
            assert!(
                seen_names.insert(spec.name),
                "duplicate switch name '{}' at {idx}",
                spec.name
            );
            assert!(
                !(spec.get)(&COMPAT_VARDICTJAVA_1_8_3),
                "switch {} ('{}') must be false in COMPAT_VARDICTJAVA_1_8_3",
                idx,
                spec.name
            );
            assert!(
                (spec.get)(&COMPAT_OFF),
                "switch {} ('{}') must be true in COMPAT_OFF",
                idx,
                spec.name
            );
        }

        // Round-trip COMPAT_VARDICTJAVA_1_8_3 -> COMPAT_OFF and COMPAT_OFF -> COMPAT_VARDICTJAVA_1_8_3
        let mut built_off = COMPAT_VARDICTJAVA_1_8_3;
        built_off.target = CompatTarget::Off;
        for spec in &specs {
            (spec.set)(&mut built_off, true);
        }
        assert_eq!(built_off, COMPAT_OFF);

        let mut built_vj = COMPAT_OFF;
        built_vj.target = CompatTarget::VardictJava183;
        for spec in &specs {
            (spec.set)(&mut built_vj, false);
        }
        assert_eq!(built_vj, COMPAT_VARDICTJAVA_1_8_3);

        // only_switch(0..64) and without_switch(0..64) + out-of-range None
        assert_eq!(CompatProfile::only_switch(COMPAT_SWITCH_COUNT), None);
        assert_eq!(CompatProfile::only_switch(usize::MAX), None);
        assert_eq!(CompatProfile::without_switch(COMPAT_SWITCH_COUNT), None);
        assert_eq!(CompatProfile::without_switch(usize::MAX), None);

        let full_mask = (1u128 << COMPAT_SWITCH_COUNT) - 1;
        assert_eq!(CompatProfile::from_mask(0), COMPAT_VARDICTJAVA_1_8_3);
        assert_eq!(
            CompatProfile::from_mask(1u128 << COMPAT_SWITCH_COUNT),
            COMPAT_VARDICTJAVA_1_8_3,
            "bits above COMPAT_SWITCH_COUNT must be masked out"
        );
        assert_eq!(CompatProfile::from_mask(full_mask), COMPAT_OFF);
        assert_eq!(CompatProfile::from_mask(u128::MAX), COMPAT_OFF);

        for i in 0..COMPAT_SWITCH_COUNT {
            let only =
                CompatProfile::only_switch(i).expect("only_switch in 0..64 must return Some");
            assert_eq!(only.target, CompatTarget::Off);
            assert_ne!(only, COMPAT_VARDICTJAVA_1_8_3);
            assert_eq!(CompatProfile::from_mask(1u128 << i), only);

            let without =
                CompatProfile::without_switch(i).expect("without_switch in 0..64 must return Some");
            assert_eq!(without.target, CompatTarget::Off);
            assert_ne!(without, COMPAT_OFF);
            assert_ne!(without, COMPAT_VARDICTJAVA_1_8_3);
            assert_eq!(CompatProfile::from_mask(full_mask & !(1u128 << i)), without);

            for (j, spec) in specs.iter().enumerate() {
                assert_eq!((spec.get)(&only), i == j);
                assert_eq!((spec.get)(&without), i != j);
            }
        }
    }

    #[test]
    fn pileup_sort_is_a_capability_not_a_compat_switch() {
        assert!(!Config::default().pileup_sort);
        assert!(!CompatProfile::all_switches()
            .iter()
            .any(|s| s.name == "pileup_sort"));
        let mut cfg = Config {
            pileup_sort: true,
            ..Config::default()
        };
        assert!(
            !cfg.pileup_sort_enabled(),
            "flag without -p must not enable sorting"
        );
        cfg.pileup = true;
        assert!(cfg.pileup_sort_enabled());
    }

    /// Real-data provenance:
    /// - NIST GIAB `HG002` PacBio HiFi Revio CCS (`m84011_220902_175841_s1`, ~18.4 kbp mean read
    ///   length, `Q20+` base accuracy) and Oxford Nanopore R10.4.1 Dorado Simplex/UL (`ONT-UL`
    ///   reads >100 kbp, `Q12+` homopolymer floor, `MSI <= 16`) long-read calling parameters.
    /// - ENA `PRJNA412416` `SRR6109255` (`PF1` CRISPR-DS *TP53* capture) processed with
    ///   `bioconda::fgumi 0.9.0` (`cD:i >= 2`, `aD:i >= 1`, `bD:i >= 1`, `MI:Z:...`) activating
    ///   Switch 42 (`CompatProfile::consensus_bam_compat`, `index = 41`).
    #[test]
    fn v120_switch42_consensus_bam_and_hifi_ont_presets_contract() {
        assert_eq!(SHORT_READ_TILE_HALO_BP, 500);
        assert_eq!(LONG_READ_TILE_HALO_BP, 25_000);
        assert_eq!(SHORT_READ_SPLIT_TILE_SEAM_HALO_BP, 32_768);
        assert_eq!(LONG_READ_SPLIT_TILE_SEAM_HALO_BP, 163_840);
        assert_eq!(Config::default().seam_halo_bp(), 32_768);

        let only_42 = CompatProfile::only_switch(41).expect("Switch 42 (index 41) must exist");
        assert!(only_42.consensus_bam_compat);
        assert!(!only_42.strict_unspanned_lgins_stitch);
        let loo_42 = CompatProfile::without_switch(41).expect("without_switch(41) must exist");
        assert!(!loo_42.consensus_bam_compat);
        assert!(loo_42.strict_unspanned_lgins_stitch);

        for short_preset in [
            WorkflowPreset::Wgs,
            WorkflowPreset::Wes,
            WorkflowPreset::Amplicon,
            WorkflowPreset::Ctdna,
        ] {
            let short_cfg = Config::from_preset(short_preset);
            assert!(!short_cfg.is_long_read_preset());
            assert!(short_cfg.compat.tile_span_100k);
            assert_eq!(
                short_cfg.tile_halo_bp(),
                short_cfg.sv_min_len.min(32_768) + SHORT_READ_TILE_HALO_BP
            );
            let mut short_v11 = short_cfg.clone();
            short_v11.compat = COMPAT_V1_1;
            assert_eq!(short_v11.tile_halo_bp(), SHORT_READ_TILE_HALO_BP);
            let mut short_cap = short_cfg.clone();
            short_cap.sv_min_len = 100_000;
            assert_eq!(short_cap.tile_halo_bp(), 32_768 + SHORT_READ_TILE_HALO_BP);
            assert_eq!(short_cfg.seam_halo_bp(), SHORT_READ_SPLIT_TILE_SEAM_HALO_BP);
            assert_eq!(short_cfg.effective_realign_window(151), 151);
            assert_eq!(short_cfg.effective_realign_window(25_000), 25_000);
            assert_eq!(
                short_cfg.orientation_bias,
                matches!(short_preset, WorkflowPreset::Wes | WorkflowPreset::Ctdna)
                    .then_some(OrientationBiasConfig::learned())
            );
            assert!(short_cfg.noise_model.is_none());
            assert!(short_cfg.vcf_pstd_filter);
        }

        let hifi = Config::from_preset(WorkflowPreset::Hifi);
        assert!(hifi.is_long_read_preset());
        assert_eq!(hifi.tile_halo_bp(), LONG_READ_TILE_HALO_BP);
        let mut hifi_sv30k = hifi.clone();
        hifi_sv30k.sv_min_len = 30_000;
        assert_eq!(hifi_sv30k.tile_halo_bp(), 30_000 + SHORT_READ_TILE_HALO_BP);
        assert_eq!(hifi.seam_halo_bp(), LONG_READ_SPLIT_TILE_SEAM_HALO_BP);
        assert_eq!(hifi.effective_realign_window(8_500), 8_500);
        assert_eq!(hifi.effective_realign_window(18_432), 10_000);
        assert_eq!(hifi.column_for_chromosome, Some(0));
        assert_eq!(hifi.col_gene, Some(3));
        assert!((hifi.freq - 0.10).abs() < f64::EPSILON);
        assert!((hifi.af_threshold - 0.10).abs() < f64::EPSILON);
        assert_eq!(hifi.min_reads, 3);
        assert_eq!(hifi.vcf_min_vd, Some(VcfThreshold::new(3)));
        assert_eq!(hifi.vcf_min_depth, Some(VcfThreshold::new(6)));
        assert!((hifi.base_qual - 20.0).abs() < f64::EPSILON);
        assert_eq!(hifi.vcf_qmean, Some(VcfThreshold::new(20.0)));
        assert_eq!(hifi.map_qual, Some(10));
        assert_eq!(hifi.vcf_mapq, Some(VcfThreshold::new(20.0)));
        assert_eq!(hifi.max_mismatches, 200);
        assert_eq!(hifi.vcf_max_nm, None);
        assert_eq!(hifi.vcf_msi, None);
        assert_eq!(hifi.indel_size, 2_000);
        assert!(!hifi.vcf_pstd_filter);
        assert!(hifi.orientation_bias.is_none());
        assert_eq!(
            hifi.noise_model,
            Some(crate::noise::NoiseModelConfig::default())
        );

        let ont = Config::from_preset(WorkflowPreset::Ont);
        assert!(ont.is_long_read_preset());
        assert_eq!(ont.tile_halo_bp(), LONG_READ_TILE_HALO_BP);
        assert_eq!(ont.seam_halo_bp(), LONG_READ_SPLIT_TILE_SEAM_HALO_BP);
        assert_eq!(ont.effective_realign_window(4_200), 4_200);
        assert_eq!(ont.effective_realign_window(112_640), 10_000);
        assert_eq!(ont.column_for_chromosome, Some(0));
        assert_eq!(ont.col_gene, Some(3));
        assert!((ont.freq - 0.15).abs() < f64::EPSILON);
        assert!((ont.af_threshold - 0.15).abs() < f64::EPSILON);
        assert_eq!(ont.min_reads, 4);
        assert_eq!(ont.vcf_min_vd, Some(VcfThreshold::new(4)));
        assert_eq!(ont.vcf_min_depth, Some(VcfThreshold::new(8)));
        assert!((ont.base_qual - 12.0).abs() < f64::EPSILON);
        assert_eq!(ont.vcf_qmean, Some(VcfThreshold::new(12.0)));
        assert_eq!(ont.map_qual, Some(10));
        assert_eq!(ont.vcf_mapq, Some(VcfThreshold::new(15.0)));
        assert_eq!(ont.max_mismatches, 500);
        assert_eq!(ont.vcf_max_nm, None);
        assert_eq!(ont.vcf_msi, Some(VcfThreshold::new(16.0)));
        assert_eq!(ont.indel_size, 2_000);
        assert!(!ont.vcf_pstd_filter);
        assert!(ont.orientation_bias.is_none());
        assert_eq!(
            ont.noise_model,
            Some(crate::noise::NoiseModelConfig::default())
        );

        let ultima = Config::from_preset(WorkflowPreset::Ultima);
        assert_eq!(WorkflowPreset::Ultima.as_str(), "ultima");
        assert_eq!(
            parse_workflow_preset("ULTIMA").unwrap(),
            WorkflowPreset::Ultima
        );
        assert_eq!(
            parse_workflow_preset("ultima").unwrap(),
            WorkflowPreset::Ultima
        );
        assert!(!ultima.is_long_read_preset());
        assert_eq!(ultima.compat, COMPAT_OFF);
        assert!(ultima.zero_based);
        assert_eq!(ultima.column_for_chromosome, Some(0));
        assert_eq!(ultima.col_gene, Some(3));
        assert!((ultima.freq - 0.05).abs() < f64::EPSILON);
        assert!((ultima.af_threshold - 0.05).abs() < f64::EPSILON);
        assert_eq!(ultima.vcf_af, Some(VcfThreshold::new(0.05)));
        assert_eq!(ultima.vcf_min_depth, Some(VcfThreshold::new(10)));
        assert_eq!(ultima.vcf_min_vd, Some(VcfThreshold::new(3)));
        assert_eq!(ultima.vcf_mapq, Some(VcfThreshold::new(20.0)));
        assert!(ultima.vcf_pstd_filter);
        assert!(ultima.orientation_bias.is_none());
        assert!(!ultima.unique_mode_alignment_enabled);
        assert_eq!(
            ultima.noise_model,
            Some(crate::noise::NoiseModelConfig::default())
        );
        let err_bad = parse_workflow_preset("bogus").unwrap_err().to_string();
        assert!(err_bad.contains("'ultima'"), "got {err_bad}");
        let mut bad_nm = ont.clone();
        bad_nm.noise_model = Some(crate::noise::NoiseModelConfig {
            max_errp: 1.5,
            annotate_only: false,
        });
        assert!(bad_nm.validate_vcf_thresholds().is_err());

        // OrientationBiasConfig & parse_orientation_bias_spec contract
        let ob_def = OrientationBiasConfig::default();
        assert_eq!(
            ob_def,
            OrientationBiasConfig {
                max_af: 0.10,
                min_sob: 0.80,
                max_obp: 0.01,
                mode: OrientationBiasMode::Fixed,
            }
        );
        let ob_ann = OrientationBiasConfig::annotate();
        assert_eq!(
            ob_ann,
            OrientationBiasConfig {
                max_af: 0.10,
                min_sob: 0.80,
                max_obp: 0.01,
                mode: OrientationBiasMode::AnnotateOnly,
            }
        );
        let ob_learn = OrientationBiasConfig::learned();
        assert_eq!(ob_learn.to_string(), "learn");
        assert_eq!(
            ob_learn
                .to_string()
                .parse::<OrientationBiasConfig>()
                .unwrap(),
            ob_learn
        );
        let ob_learn_fdr = OrientationBiasConfig::learned_with_fdr(0.02);
        assert_eq!(ob_learn_fdr.to_string(), "learn:0.02");
        assert_eq!(
            ob_learn_fdr
                .to_string()
                .parse::<OrientationBiasConfig>()
                .unwrap(),
            ob_learn_fdr
        );
        let ob_off = OrientationBiasConfig::off();
        assert_eq!(ob_off.to_string(), "off");
        assert_eq!(
            ob_off.to_string().parse::<OrientationBiasConfig>().unwrap(),
            ob_off
        );
        assert_eq!(ob_def.to_string(), "0.10:0.80:0.01");
        assert_eq!(
            ob_def.to_string().parse::<OrientationBiasConfig>().unwrap(),
            ob_def
        );
        assert_eq!(ob_ann.to_string(), "annotate");
        assert_eq!(
            ob_ann.to_string().parse::<OrientationBiasConfig>().unwrap(),
            ob_ann
        );
        assert_eq!(
            parse_orientation_bias_spec("0.10:0.80:0.01").unwrap(),
            ob_def
        );
        assert_eq!(parse_orientation_bias_spec("annotate").unwrap(), ob_ann);
        assert_eq!(parse_orientation_bias_spec("ANNOTATE").unwrap(), ob_ann);
        assert_eq!(parse_orientation_bias_spec("Annotate").unwrap(), ob_ann);
        assert_eq!(parse_orientation_bias_spec("learn").unwrap(), ob_learn);
        assert_eq!(parse_orientation_bias_spec("LEARN").unwrap(), ob_learn);
        assert_eq!(
            parse_orientation_bias_spec("learn:0.02").unwrap(),
            ob_learn_fdr
        );
        assert_eq!(parse_orientation_bias_spec("off").unwrap(), ob_off);
        assert_eq!(parse_orientation_bias_spec("OFF").unwrap(), ob_off);
        assert_eq!(
            parse_orientation_bias_spec("0.20:0.75:0.05").unwrap(),
            OrientationBiasConfig {
                max_af: 0.20,
                min_sob: 0.75,
                max_obp: 0.05,
                mode: OrientationBiasMode::Fixed,
            }
        );
        assert_eq!(
            parse_orientation_bias_spec("0.0:0.0:0.0").unwrap(),
            OrientationBiasConfig {
                max_af: 0.0,
                min_sob: 0.0,
                max_obp: 0.0,
                mode: OrientationBiasMode::Fixed,
            }
        );
        assert_eq!(
            parse_orientation_bias_spec("1.0:1.0:1.0").unwrap(),
            OrientationBiasConfig {
                max_af: 1.0,
                min_sob: 1.0,
                max_obp: 1.0,
                mode: OrientationBiasMode::Fixed,
            }
        );
        let mut off_override_cfg = Config::from_preset(WorkflowPreset::Wes);
        off_override_cfg.orientation_bias = Some(OrientationBiasConfig::off());
        assert!(off_override_cfg.active_orientation_bias().is_none());
        off_override_cfg.validate_vcf_thresholds().unwrap();
        assert!(off_override_cfg.orientation_bias.is_none());
        for bad_spec in [
            "",
            "bad",
            "learn:",
            "learn:1.5",
            "learn:-0.01",
            "learn:NaN",
            "0.10:0.80",
            "0.10:0.80:0.01:0.5",
            "1.5:0.80:0.01",
            "0.10:1.2:0.01",
            "0.10:0.80:1.5",
            "-0.1:0.80:0.01",
            "NaN:0.80:0.01",
            "inf:0.80:0.01",
            "0.10:0.80:\x070.01",
        ] {
            let err = parse_orientation_bias_spec(bad_spec)
                .expect_err(&format!("expected Parse error on {bad_spec:?}"));
            assert!(
                matches!(err, crate::types::VardictError::Parse(_)),
                "expected VardictError::Parse for {bad_spec:?}, got {err:?}"
            );
            assert!(
                !err.to_string().bytes().any(|b| b < 0x20 && b != b'\n'),
                "error string must sanitize ASCII control bytes for {bad_spec:?}: {err}"
            );
        }

        let mut bad_prog_cfg = Config::default();
        bad_prog_cfg.orientation_bias = Some(OrientationBiasConfig {
            max_af: f64::NAN,
            min_sob: 0.80,
            max_obp: 0.01,
            mode: OrientationBiasMode::Fixed,
        });
        assert!(bad_prog_cfg.validate_vcf_thresholds().is_err());
        bad_prog_cfg.orientation_bias = Some(OrientationBiasConfig::learned_with_fdr(1.5));
        assert!(bad_prog_cfg.validate_vcf_thresholds().is_err());

        let mut rec = crate::bam::SamRecord::default();
        assert_eq!(rec.consensus_depth, None);
        assert!(!rec.duplex_both_strands);
        assert_eq!(rec.consensus_mol_id, None);
        rec.consensus_depth = std::num::NonZeroU32::new(4);
        rec.duplex_both_strands = true;
        rec.consensus_mol_id = Some(0x4d49_5a00_0000_0001);
        let mut cloned_rec = crate::bam::SamRecord::default();
        cloned_rec.clone_from_record(&rec);
        assert_eq!(cloned_rec, rec);
        cloned_rec.clear();
        assert_eq!(cloned_rec.consensus_depth, None);
        assert!(!cloned_rec.duplex_both_strands);
        assert_eq!(cloned_rec.consensus_mol_id, None);
    }

    /// Real-data provenance:
    /// - Immutable `v1.1` (`1..=32`), immutable `v1.2` (`1..=53`), and immutable `v1.3` (`1..=57`)
    ///   compatibility profile contract validated against git-tracked `VarDictJava/` fixtures and `v1.1.0`/`v1.2.1`/`v1.3.0` cohorts.
    #[test]
    fn compat_v1_1_and_v1_2_profile_and_parse_contract() {
        assert_eq!(CompatTarget::V1_1.to_string(), "v1.1");
        assert_eq!(CompatTarget::V1_2.to_string(), "v1.2");
        assert_eq!(CompatTarget::V1_3.to_string(), "v1.3");
        assert_eq!(CompatTarget::V1_1.profile(), COMPAT_V1_1);
        assert_eq!(CompatTarget::V1_2.profile(), COMPAT_V1_2);
        assert_eq!(CompatTarget::V1_3.profile(), COMPAT_V1_3);
        assert_eq!(CompatProfile::v1_1(), COMPAT_V1_1);
        assert_eq!(CompatProfile::v1_2(), COMPAT_V1_2);
        assert_eq!(CompatProfile::v1_3(), COMPAT_V1_3);

        let switches = CompatProfile::all_switches();
        assert_eq!(switches.len(), COMPAT_SWITCH_COUNT);
        assert_eq!(COMPAT_V1_1.target, CompatTarget::V1_1);
        for (idx, spec) in switches.iter().enumerate() {
            let expected = idx < 32;
            assert_eq!(
                (spec.get)(&COMPAT_V1_1),
                expected,
                "COMPAT_V1_1 switch {} ({}) expected {expected}",
                idx + 1,
                spec.name
            );
        }
        assert_eq!(switches[31].name, "canonical_vcf_gt");
        assert_eq!(switches[32].name, "sclip_majority_count_first");
        const {
            assert!(COMPAT_V1_1.canonical_vcf_gt);
            assert!(!COMPAT_V1_1.sclip_majority_count_first);
        }

        assert_eq!(COMPAT_V1_2.target, CompatTarget::V1_2);
        for (idx, spec) in switches.iter().enumerate() {
            let expected = idx < 53;
            assert_eq!(
                (spec.get)(&COMPAT_V1_2),
                expected,
                "COMPAT_V1_2 switch {} ({}) expected {expected}",
                idx + 1,
                spec.name
            );
        }
        assert_eq!(switches[52].name, "pileup_left_align_sort_and_seam");
        assert_eq!(switches[53].name, "cigar_rescue_anchored_dual_sclip");
        const {
            assert!(COMPAT_V1_2.pileup_left_align_sort_and_seam);
            assert!(!COMPAT_V1_2.cigar_rescue_anchored_dual_sclip);
            assert!(!COMPAT_V1_2.cigar_mnv_no_plus5_qcliff);
            assert!(!COMPAT_V1_2.somatic_is_noise_indel_strong);
        }

        assert_eq!(COMPAT_V1_3.target, CompatTarget::V1_3);
        for (idx, spec) in switches.iter().enumerate() {
            let expected = idx < 57;
            assert_eq!(
                (spec.get)(&COMPAT_V1_3),
                expected,
                "COMPAT_V1_3 switch {} ({}) expected {expected}",
                idx + 1,
                spec.name
            );
        }
        assert_eq!(switches[56].name, "paired_pstd_respects_vcf_filter");
        assert_eq!(switches[57].name, "adjust_mnp_sclip_min_span_support");
        assert_eq!(switches[58].name, "sv_filter_proper_pair_and_dovetail_dup");
        assert_eq!(switches[59].name, "sv_filter_weak_unpaired_split_inv");
        assert_eq!(switches[60].name, "hi_check_bounded_by_af");
        assert_eq!(switches[61].name, "sv_filter_long_unpaired_split_inv");
        assert_eq!(
            switches[62].name,
            "somatic_likely_requires_tumor_af_gt_normal"
        );
        assert_eq!(switches[63].name, "sv_rescan_sink_guard");
        assert_eq!(switches[64].name, "homopolymer_indel_noise_model");
        assert_eq!(switches[65].name, "hybrid_multi_platform");
        assert_eq!(switches[66].name, "soft_filter_pre_vcf_drops");
        assert_eq!(
            switches[67].name,
            "orientation_bias_rc_deamination_coupling"
        );
        const {
            assert!(COMPAT_V1_3.paired_pstd_respects_vcf_filter);
            assert!(!COMPAT_V1_3.adjust_mnp_sclip_min_span_support);
            assert!(!COMPAT_V1_3.sv_filter_proper_pair_and_dovetail_dup);
            assert!(!COMPAT_V1_3.sv_filter_weak_unpaired_split_inv);
            assert!(!COMPAT_V1_3.hi_check_bounded_by_af);
            assert!(!COMPAT_V1_3.sv_filter_long_unpaired_split_inv);
            assert!(!COMPAT_V1_3.somatic_likely_requires_tumor_af_gt_normal);
            assert!(!COMPAT_V1_3.sv_rescan_sink_guard);
            assert!(!COMPAT_V1_3.homopolymer_indel_noise_model);
            assert!(!COMPAT_V1_3.hybrid_multi_platform);
            assert!(!COMPAT_V1_3.soft_filter_pre_vcf_drops);
            assert!(!COMPAT_V1_3.orientation_bias_rc_deamination_coupling);
            assert!(COMPAT_OFF.paired_pstd_respects_vcf_filter);
            assert!(COMPAT_OFF.adjust_mnp_sclip_min_span_support);
            assert!(COMPAT_OFF.sv_filter_proper_pair_and_dovetail_dup);
            assert!(COMPAT_OFF.sv_filter_weak_unpaired_split_inv);
            assert!(COMPAT_OFF.hi_check_bounded_by_af);
            assert!(COMPAT_OFF.sv_filter_long_unpaired_split_inv);
            assert!(COMPAT_OFF.somatic_likely_requires_tumor_af_gt_normal);
            assert!(COMPAT_OFF.sv_rescan_sink_guard);
            assert!(COMPAT_OFF.homopolymer_indel_noise_model);
            assert!(COMPAT_OFF.hybrid_multi_platform);
            assert!(COMPAT_OFF.soft_filter_pre_vcf_drops);
            assert!(COMPAT_OFF.orientation_bias_rc_deamination_coupling);
        }
        let mask_65 = CompatProfile::from_mask(1u128 << 65);
        assert!(mask_65.hybrid_multi_platform);
        assert!(!mask_65.homopolymer_indel_noise_model);
        assert_eq!(mask_65.target, CompatTarget::Off);
        let mask_66 = CompatProfile::from_mask(1u128 << 66);
        assert!(mask_66.soft_filter_pre_vcf_drops);
        assert!(!mask_66.orientation_bias_rc_deamination_coupling);
        let mask_67 = CompatProfile::from_mask(1u128 << 67);
        assert!(mask_67.orientation_bias_rc_deamination_coupling);
        assert!(!mask_67.soft_filter_pre_vcf_drops);

        for raw in ["v1.1", "V1.1", "1.1", " v1.1 "] {
            assert_eq!(parse_compat_target(raw).unwrap(), CompatTarget::V1_1);
        }
        for raw in ["v1.2", "V1.2", "1.2", " v1.2 "] {
            assert_eq!(parse_compat_target(raw).unwrap(), CompatTarget::V1_2);
        }
        for raw in ["v1.3", "V1.3", "1.3", " v1.3 "] {
            assert_eq!(parse_compat_target(raw).unwrap(), CompatTarget::V1_3);
        }

        // Config::exempt_consensus_n truth-table check across Sw42, Sw51, include_n, and has_consensus_depth:
        let mut c = Config::default();
        assert!(!c.exempt_consensus_n(true));
        c.compat = CompatProfile::only_switch(50).unwrap(); // Sw51 only (Sw42=false)
        assert!(!c.exempt_consensus_n(true));
        c.compat = CompatProfile::only_switch(41).unwrap(); // Sw42 only (Sw51=false)
        assert!(c.exempt_consensus_n(true));
        assert!(!c.exempt_consensus_n(false));
        c.include_n = true;
        assert!(!c.exempt_consensus_n(true));
        c.compat = COMPAT_V1_2;
        assert!(c.exempt_consensus_n(true));
        assert!(!c.exempt_consensus_n(false));
        c.compat = COMPAT_OFF;
        assert!(c.exempt_consensus_n(true));
    }

    #[test]
    fn sv_mode_parse_and_validation_contract() {
        assert_eq!(SvMode::default(), SvMode::Legacy);
        assert_eq!(Config::default().sv_mode, SvMode::Legacy);
        assert_eq!(COMPAT_SWITCH_COUNT, 68);
        assert_eq!(CompatProfile::all_switches().len(), 68);

        for (raw, expected) in [
            ("local", SvMode::Local),
            ("LOCAL", SvMode::Local),
            ("Local", SvMode::Local),
            ("graph", SvMode::Graph),
            ("GRAPH", SvMode::Graph),
            ("full", SvMode::Full),
            ("FULL", SvMode::Full),
            ("off", SvMode::Off),
            ("OFF", SvMode::Off),
        ] {
            assert_eq!(parse_sv_mode(raw).unwrap(), expected, "raw={raw:?}");
            assert_eq!(raw.parse::<SvMode>().unwrap(), expected);
        }

        for bad in [
            "", "legacy", "LEGACY", " local", "full ", "on", "all", "local\n", "off\x00",
        ] {
            assert!(
                matches!(
                    parse_sv_mode(bad),
                    Err(crate::types::VardictError::Parse(_))
                ),
                "expected VardictError::Parse on {bad:?}"
            );
            assert!(
                matches!(
                    bad.parse::<SvMode>(),
                    Err(crate::types::VardictError::Parse(_))
                ),
                "expected FromStr VardictError::Parse on {bad:?}"
            );
        }

        assert!(!SvMode::Legacy.is_new_engine());
        assert!(!SvMode::Off.is_new_engine());
        assert!(SvMode::Local.is_new_engine());
        assert!(SvMode::Graph.is_new_engine());
        assert!(SvMode::Full.is_new_engine());

        assert!(!SvMode::Legacy.is_graph_enabled());
        assert!(!SvMode::Off.is_graph_enabled());
        assert!(!SvMode::Local.is_graph_enabled());
        assert!(SvMode::Graph.is_graph_enabled());
        assert!(SvMode::Full.is_graph_enabled());

        assert_eq!(SvMode::Legacy.header_label(), None);
        assert_eq!(SvMode::Off.header_label(), None);
        assert_eq!(SvMode::Local.header_label(), Some("local"));
        assert_eq!(SvMode::Graph.header_label(), Some("graph"));
        assert_eq!(SvMode::Full.header_label(), Some("full"));

        // SvMode::Off sets no_sv = true and is idempotent across repeated validate calls,
        // including under default COMPAT_VARDICTJAVA_1_8_3.
        let mut off_cfg = Config {
            sv_mode: SvMode::Off,
            ..Config::default()
        };
        assert!(!off_cfg.no_sv);
        off_cfg.validate_vcf_thresholds().unwrap();
        assert!(off_cfg.no_sv);
        off_cfg.validate_vcf_thresholds().unwrap();
        assert!(off_cfg.no_sv);

        // New engine modes + compat != COMPAT_OFF must fail with exact guidance.
        for mode in [SvMode::Local, SvMode::Graph, SvMode::Full] {
            for compat in [
                COMPAT_VARDICTJAVA_1_8_3,
                COMPAT_V1_1,
                COMPAT_V1_2,
                COMPAT_V1_3,
            ] {
                let mut cfg = Config {
                    sv_mode: mode,
                    compat,
                    ..Config::default()
                };
                let err = cfg.validate_vcf_thresholds().unwrap_err();
                assert!(
                    matches!(err, crate::types::VardictError::Unsupported(_)),
                    "mode={mode} compat={:?} got {err:?}",
                    compat.target
                );
                assert!(
                    err.to_string().contains(
                        "--sv=local|graph|full requires --compat=off (or a --preset that enables --compat=off)"
                    ),
                    "unexpected msg: {err}"
                );
            }
        }

        // New engine modes + no_sv must fail with VardictError::Unsupported.
        for mode in [SvMode::Local, SvMode::Graph, SvMode::Full] {
            let mut cfg = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                no_sv: true,
                ..Config::default()
            };
            assert!(matches!(
                cfg.validate_vcf_thresholds().unwrap_err(),
                crate::types::VardictError::Unsupported(_)
            ));
        }

        // New engine modes + pileup / pileup_sort / splice must fail with VardictError::Unsupported.
        for mode in [SvMode::Local, SvMode::Graph, SvMode::Full] {
            for (label, mutate) in [
                (
                    "pileup",
                    (|c: &mut Config| c.pileup = true) as fn(&mut Config),
                ),
                ("pileup_sort", |c: &mut Config| c.pileup_sort = true),
                ("splice", |c: &mut Config| c.splice = true),
            ] {
                let mut cfg = Config {
                    sv_mode: mode,
                    compat: COMPAT_OFF,
                    ..Config::default()
                };
                mutate(&mut cfg);
                assert!(
                    matches!(
                        cfg.validate_vcf_thresholds().unwrap_err(),
                        crate::types::VardictError::Unsupported(_)
                    ),
                    "mode={mode} {label} must fail with Unsupported"
                );
            }
        }

        // Graph-enabled modes reject amplicon and emit_intermediate, while Local allows both.
        for mode in [SvMode::Graph, SvMode::Full] {
            let mut amp_cfg = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                amplicon: Some("10:0.95".to_string()),
                ..Config::default()
            };
            assert!(matches!(
                amp_cfg.validate_vcf_thresholds().unwrap_err(),
                crate::types::VardictError::Unsupported(_)
            ));

            let mut var_cfg = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                emit_intermediate: true,
                ..Config::default()
            };
            assert!(matches!(
                var_cfg.validate_vcf_thresholds().unwrap_err(),
                crate::types::VardictError::Unsupported(_)
            ));
        }

        let mut local_amp = Config {
            sv_mode: SvMode::Local,
            compat: COMPAT_OFF,
            amplicon: Some("10:0.95".to_string()),
            ..Config::default()
        };
        local_amp.validate_vcf_thresholds().unwrap();

        let mut local_var = Config {
            sv_mode: SvMode::Local,
            compat: COMPAT_OFF,
            emit_intermediate: true,
            ..Config::default()
        };
        local_var.validate_vcf_thresholds().unwrap();
    }

    #[test]
    fn sv_mode_tile_halo_bp_floor_and_legacy_off_invariance() {
        assert_eq!(SV_LOCAL_TILE_HALO_BP, 3_000);

        // Legacy & Off remain completely unchanged across all compatibility profiles and presets.
        for mode in [SvMode::Legacy, SvMode::Off] {
            let def_cfg = Config {
                sv_mode: mode,
                ..Config::default()
            };
            assert_eq!(def_cfg.tile_halo_bp(), SHORT_READ_TILE_HALO_BP);

            let v11_cfg = Config {
                sv_mode: mode,
                compat: COMPAT_V1_1,
                ..Config::default()
            };
            assert_eq!(v11_cfg.tile_halo_bp(), SHORT_READ_TILE_HALO_BP);

            let off_1k = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                sv_min_len: 1_000,
                ..Config::default()
            };
            assert_eq!(off_1k.tile_halo_bp(), 1_000 + SHORT_READ_TILE_HALO_BP);

            let off_5k = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                sv_min_len: 5_000,
                ..Config::default()
            };
            assert_eq!(off_5k.tile_halo_bp(), 5_000 + SHORT_READ_TILE_HALO_BP);

            let mut hifi_cfg = Config::from_preset(WorkflowPreset::Hifi);
            hifi_cfg.sv_mode = mode;
            assert_eq!(hifi_cfg.tile_halo_bp(), LONG_READ_TILE_HALO_BP);
        }

        // Local, Graph, and Full floor `tile_halo_bp()` at `SV_LOCAL_TILE_HALO_BP` (3,000)
        // while preserving larger halos (`sv_min_len + 500 > 3_000` or long-read `25_000`).
        for mode in [SvMode::Local, SvMode::Graph, SvMode::Full] {
            let off_default_l = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                sv_min_len: 1_000,
                ..Config::default()
            };
            assert_eq!(off_default_l.tile_halo_bp(), SV_LOCAL_TILE_HALO_BP);

            let off_small_l = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                sv_min_len: 50,
                ..Config::default()
            };
            assert_eq!(off_small_l.tile_halo_bp(), SV_LOCAL_TILE_HALO_BP);

            let no_sw50 = Config {
                sv_mode: mode,
                compat: CompatProfile {
                    tile_span_100k: false,
                    ..COMPAT_OFF
                },
                sv_min_len: 1_000,
                ..Config::default()
            };
            assert_eq!(no_sw50.tile_halo_bp(), SV_LOCAL_TILE_HALO_BP);

            let off_large_l = Config {
                sv_mode: mode,
                compat: COMPAT_OFF,
                sv_min_len: 5_000,
                ..Config::default()
            };
            assert_eq!(off_large_l.tile_halo_bp(), 5_000 + SHORT_READ_TILE_HALO_BP);

            let mut hifi_new = Config::from_preset(WorkflowPreset::Hifi);
            hifi_new.sv_mode = mode;
            assert_eq!(hifi_new.tile_halo_bp(), LONG_READ_TILE_HALO_BP);

            let mut ont_new = Config::from_preset(WorkflowPreset::Ont);
            ont_new.sv_mode = mode;
            assert_eq!(ont_new.tile_halo_bp(), LONG_READ_TILE_HALO_BP);
        }
    }
}
