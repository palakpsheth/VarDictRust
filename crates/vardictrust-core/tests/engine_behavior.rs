//! First-class functional engine behavior integration suite (`72` tests).
//!
//! Exercises CRAM decoding, Fisher exact test tables/VCFs, VCF filter edge cases,
//! structural variant calling, read/pileup filtering flags, hostile inputs,
//! multi-thread tile determinism, CI-portable Perl `-A` (`var2vcf_{valid,paired}.pl -A`)
//! multi-allelic differential equivalence, and `--compat=off` (`COMPAT_OFF`)
//! end-to-end switches via `vardictrust_core::run_with_writer`.

use std::fs;
use std::sync::atomic::Ordering;

use noodles::core::Position;
use noodles::sam::alignment::{
    record::cigar::{op::Kind, Op},
    record_buf::{Cigar, RecordBuf},
};
use tempfile::TempDir;
use vardictrust_core::{
    config::{extract_sample_name, Config},
    types::VardictError,
};

mod common;
use common::{
    data_root, ensure_fastas_converted, extract_variants, indexed_bam, run_core_var, run_core_vcf,
    snv_record, workspace_root, write_indexed_cram, write_ref,
};

fn base_micro_config() -> Config {
    let root = workspace_root();
    let bam = root
        .join("fixtures/micro/micro.bam")
        .to_string_lossy()
        .into_owned();
    Config {
        reference: root
            .join("fixtures/micro/micro.ref.fa")
            .to_string_lossy()
            .into_owned(),
        sample: extract_sample_name(&bam, None),
        bam,
        threads: 1,
        region: Some("chr1:40-260".to_string()),
        ..Config::default()
    }
}

fn normalize_var_rows(text: &str, expected_cols: usize) -> Vec<String> {
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let mut cols: Vec<&str> = l.split('\t').collect();
            if !cols.is_empty() {
                cols[0] = "SAMPLE";
            }
            assert_eq!(
                cols.len(),
                expected_cols,
                ".var row must emit {expected_cols} columns"
            );
            cols.join("\t")
        })
        .collect()
}

fn vcf_format_field<'a>(format_keys: &str, sample_vals: &'a str, key: &str) -> &'a str {
    let key_cnt = format_keys.split(':').count();
    let val_cnt = sample_vals.split(':').count();
    assert_eq!(
        key_cnt, val_cnt,
        "FORMAT/sample field count mismatch ({key_cnt} != {val_cnt}): keys='{format_keys}', sample='{sample_vals}'"
    );
    format_keys
        .split(':')
        .zip(sample_vals.split(':'))
        .find_map(|(k, v)| (k == key).then_some(v))
        .unwrap_or_else(|| {
            panic!("missing FORMAT key '{key}' in keys='{format_keys}', sample='{sample_vals}'")
        })
}

fn n13532_pileup_config() -> (Config, String) {
    ensure_fastas_converted();
    let droot = data_root();
    let start1 = vardictrust_core::types::Pos1(1_279_500);
    let end1 = vardictrust_core::types::Pos1(1_281_000);
    let region_spec = format!("11:{}-{}", start1.0, end1.0);
    let cfg = Config {
        reference: droot
            .join("VarDictJava/testdata/fastas/GRCh37.fa")
            .to_string_lossy()
            .into_owned(),
        bam: droot
            .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/N13532.TwoDels1InsStringBoundError.bam")
            .to_string_lossy()
            .into_owned(),
        sample: "N13532".to_string(),
        sample_explicit: true,
        region: Some(region_spec.clone()),
        pileup: true,
        threads: 1,
        ..Config::default()
    };
    (cfg, region_spec)
}

// 1. mod cram (1 test)
mod cram {
    use super::*;

    #[test]
    fn soft_masked_lowercase_ref_and_omitted_nm_matches_bam() {
        ensure_fastas_converted();
        let droot = data_root();
        let ref_fa = droot.join("VarDictJava/testdata/fastas/hg19.fa");
        let bam_path = droot.join(
            "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.CRISPR.bam",
        );

        let tmp_dir = tempfile::tempdir().expect("tempdir");
        let cram_path = tmp_dir.path().join("crispr.cram");
        write_indexed_cram(&bam_path, &ref_fa, &cram_path, true, Some("chr20"))
            .expect("pure-Rust CRAM 3.0 encode with stripped NM");

        let cfg_bam = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: bam_path.to_string_lossy().into_owned(),
            sample: "COLO829".to_string(),
            region: Some("chr20:50454281-50455444".to_string()),
            freq: 0.001,
            af_threshold: 0.001,
            threads: 1,
            ..Config::default()
        };

        let mut cfg_cram = cfg_bam.clone();
        cfg_cram.bam = cram_path.to_string_lossy().into_owned();

        let vcf_bam = run_core_vcf(&cfg_bam).expect("BAM VCF");
        let vcf_cram = run_core_vcf(&cfg_cram).expect("CRAM VCF");

        let bam_vars = extract_variants(&vcf_bam);
        let cram_vars = extract_variants(&vcf_cram);
        assert_eq!(bam_vars.len(), 8, "expected 8 real COLO829 variants");
        assert_eq!(
            bam_vars, cram_vars,
            "soft-masked hg19 CRAM with omitted NM must produce byte-identical VCF variants to BAM"
        );

        let mut cfg_tiled = cfg_cram.clone();
        cfg_tiled.tile_size = Some(400);
        let vcf_tiled = run_core_vcf(&cfg_tiled).expect("tiled CRAM VCF");
        assert_eq!(
            bam_vars,
            extract_variants(&vcf_tiled),
            "tiled CRAM run (--tile-size 400) must match untiled BAM output"
        );
    }
}

// 2. mod fisher (1 test)
mod fisher {
    use super::*;

    #[test]
    fn java_exact_test_vcf_and_intermediate_table() {
        ensure_fastas_converted();
        let droot = data_root();

        // (A) Simple --fisher: 38-column .var + VCF PMEAN/PSTD/QSTD/SBF/ODDRATIO
        let mut cfg_simple = base_micro_config();
        cfg_simple.fisher = true;
        let simple_var = run_core_var(&cfg_simple).expect("simple --fisher .var");
        let simple_rows = normalize_var_rows(&simple_var, 38);
        assert!(!simple_rows.is_empty(), "simple --fisher must emit rows");
        let simple_vcf = run_core_vcf(&cfg_simple).expect("simple --fisher VCF");
        let simple_vars = extract_variants(&simple_vcf);
        assert!(
            !simple_vars.is_empty()
                && simple_vars.iter().all(|v| {
                    v.contains("PMEAN=")
                        && v.contains("PSTD=")
                        && v.contains("QSTD=")
                        && v.contains("SBF=")
                        && v.contains("ODDRATIO=")
                }),
            "simple --fisher VCF must emit PMEAN, PSTD, QSTD, SBF, and ODDRATIO"
        );

        // (B) Somatic --fisher: 61-column .var oracle comparison + VCF SSF/SOR
        let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
        let bam_dir =
            droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
        let bam_pair = format!(
            "{}|{}",
            bam_dir.join("ArgumentNA_Tumor.bam").display(),
            bam_dir.join("ArgumentNA_Normal.bam").display()
        );
        let mut cfg_somatic = Config {
            reference: ref_hg19.to_string_lossy().into_owned(),
            sample: extract_sample_name(&bam_pair, None),
            bam: bam_pair,
            threads: 1,
            zero_based: true,
            omit_end_tag: true,
            column_for_chromosome: Some(0),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            region: Some("chr7:140453010-140453158:testbed".to_string()),
            base_qual: 25.0,
            flag_filter: 0x100,
            freq: 0.001,
            af_threshold: 0.001,
            realign: 1,
            minmatch: 20,
            pileup: true,
            fisher: true,
            ..Config::default()
        };
        let somatic_var = run_core_var(&cfg_somatic).expect("somatic --fisher .var");
        let expected_path = droot.join(
            "VarDictJava/testdata/integrationtestcases/Somatic;hg19.fa;ArgumentNA_Tumor.bam-ArgumentNA_Normal.bam;chr7;140453010-140453158;-q25-F0x100-f0.001-k1-M20-p-fisher;.txt",
        );
        let expected_raw = fs::read_to_string(&expected_path).expect("read somatic fisher oracle");
        let expected_body: String = expected_raw
            .lines()
            .skip(1)
            .collect::<Vec<&str>>()
            .join("\n");
        let actual_rows = normalize_var_rows(&somatic_var, 61);
        let expected_rows = normalize_var_rows(&expected_body, 61);
        assert_eq!(actual_rows, expected_rows);

        cfg_somatic.pileup = false;
        let somatic_vcf = run_core_vcf(&cfg_somatic).expect("somatic --fisher VCF");
        let somatic_vars = extract_variants(&somatic_vcf);
        assert!(
            !somatic_vars.is_empty()
                && somatic_vars
                    .iter()
                    .all(|v| v.contains(";SSF=") && v.contains(";SOR=")),
            "somatic --fisher VCF must emit SSF and SOR"
        );

        // (C) Amplicon --fisher: 40-column .var table
        let tmp = tempfile::tempdir().expect("tempdir");
        let amp_bed = tmp.path().join("amp.bed");
        fs::write(&amp_bed, "chr1\t81\t140\tmicro_amp\t0\t+\t81\t140\n").expect("write amp bed");
        let mut cfg_amp = base_micro_config();
        cfg_amp.region = None;
        cfg_amp.bed = Some(amp_bed.to_string_lossy().into_owned());
        cfg_amp.zero_based = true;
        cfg_amp.col_chr = 0;
        cfg_amp.col_start = 1;
        cfg_amp.col_end = 2;
        cfg_amp.col_seg_start = 1;
        cfg_amp.col_seg_end = 2;
        cfg_amp.col_gene = Some(3);
        cfg_amp.column_for_chromosome = Some(0);
        cfg_amp.omit_end_tag = true;
        cfg_amp.amplicon = Some("30:0.5".to_string());
        cfg_amp.freq = 0.01;
        cfg_amp.af_threshold = 0.01;
        cfg_amp.min_reads = 1;
        cfg_amp.fisher = true;
        let amp_var = run_core_var(&cfg_amp).expect("amplicon --fisher .var");
        let amp_rows = normalize_var_rows(&amp_var, 40);
        assert!(
            !amp_rows.is_empty(),
            "amplicon --fisher must emit 40-col rows"
        );

        // (D) R-mode (145, 494, 1, 0) exact 5-decimal midpoint regression check (73/320 = 0.228125):
        // glibc libm (0x3fcd333333333333) rounds p_less to 0.22812; musl libm (0x3fcd333333333334)
        // is 1 ULP higher across transcendental dhyper evaluation and rounds p_less to 0.22813.
        let fe_r = vardictrust_core::stats::fisher::FisherExact::new(145, 494, 1, 0);
        assert_eq!(fe_r.get_p_value().to_bits(), 0.22812_f64.to_bits());
        assert_eq!(fe_r.get_p_value_greater().to_bits(), 1.0_f64.to_bits());
        assert_eq!(fe_r.get_odds_ratio(), "0");
        #[cfg(not(target_env = "musl"))]
        assert_eq!(fe_r.get_p_value_less().to_bits(), 0.22812_f64.to_bits());
        #[cfg(target_env = "musl")]
        assert_eq!(fe_r.get_p_value_less().to_bits(), 0.22813_f64.to_bits());
    }
}

// 3. mod vcf_filters (1 test)
mod vcf_filters {
    use super::*;

    #[test]
    fn zero_allele_frequency_perl_falsy_fallback_vs_zero_decimal() {
        ensure_fastas_converted();
        let droot = data_root();
        let ref_fa = droot.join("VarDictJava/testdata/fastas/GRCh37.fa");
        let bam = droot.join(
            "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24385_chr_20_20156208_20234556.bam",
        );

        let mut cfg_f0 = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            sample: "NA24385".to_string(),
            bam: bam.to_string_lossy().into_owned(),
            region: Some("20:20156208-20157500".to_string()),
            freq: 0.0,
            af_threshold: 0.0,
            af_threshold_truthy_zero: false, // -f 0
            threads: 1,
            ..Config::default()
        };
        let mut cfg_f0_dec = cfg_f0.clone();
        cfg_f0_dec.af_threshold_truthy_zero = true; // -f 0.0

        let stdout_f0 = run_core_vcf(&cfg_f0).expect("VCF with -f 0");
        let stdout_f0_dec = run_core_vcf(&cfg_f0_dec).expect("VCF with -f 0.0");

        assert!(
            stdout_f0.contains("##FILTER=<ID=f0.02,Description=\"Allele frequency < 0.02\">"),
            "-f 0 header must emit f0.02 filter description"
        );
        assert!(
            stdout_f0_dec.contains("##FILTER=<ID=f0,Description=\"Allele frequency < 0\">"),
            "-f 0.0 header must emit f0 filter description"
        );

        let vars_f0 = extract_variants(&stdout_f0);
        let vars_f0_dec = extract_variants(&stdout_f0_dec);
        assert_eq!(vars_f0.len(), vars_f0_dec.len());
        assert!(
            vars_f0
                .iter()
                .any(|v| v.contains("f0.02") && v.contains("\t0/0:")),
            "sub-2% AF candidate in NA24385 must receive f0.02 filter and GT=0/0 under -f 0"
        );
        assert!(
            !vars_f0_dec.iter().any(|v| v.contains("f0.02")),
            "-f 0.0 must not apply f0.02 filter to sub-2% AF candidates"
        );

        // With `af_threshold_raw = Some("0.0")` (CLI `-f 0.0`, `AstraZeneca-NGS/VarDict@009e017`,
        // `MHH-Bioinformatics-Hematology/vardictcpp#4`), verbatim `ID=f0.0` is emitted while
        // keeping the exact same `0.0` numeric threshold as `af_threshold_truthy_zero = true`.
        let mut cfg_f0_raw = cfg_f0_dec.clone();
        cfg_f0_raw.af_threshold_raw = Some("0.0".to_string());
        let stdout_f0_raw = run_core_vcf(&cfg_f0_raw).expect("VCF with raw -f 0.0");
        assert!(
            stdout_f0_raw.contains("##FILTER=<ID=f0.0,Description=\"Allele frequency < 0.0\">"),
            "raw -f 0.0 header must emit verbatim f0.0 filter description"
        );
        assert_eq!(extract_variants(&stdout_f0_raw), vars_f0_dec);
        let _ = &mut cfg_f0;
    }
}

// 4. mod structural_variants (3 tests)
mod structural_variants {
    use super::*;

    #[test]
    fn duplication_5prime_deletion_and_out_of_bounds_deletion() {
        ensure_fastas_converted();
        let droot = data_root();
        let cases = [
            (
                "VarDictJava/testdata/fastas/hg19.fa",
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.MarkingDUPSV.bam",
                "chr20:47131954-47132045:testbed",
                "VarDictJava/testdata/integrationtestcases/Simple;hg19.fa;Colo829.chr20.MarkingDUPSV.bam;chr20;47131954-47132045;-f 0.001;.txt",
                Some("C/+196"),
            ),
            (
                "VarDictJava/testdata/fastas/hg19.fa",
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.CandDel5SV.bam",
                "chr20:506503-507295:testbed",
                "VarDictJava/testdata/integrationtestcases/Simple;hg19.fa;Colo829.chr20.CandDel5SV.bam;chr20;506503-507295;-f 0.001;.txt",
                Some("T/-632"),
            ),
            (
                "VarDictJava/testdata/fastas/hg38.fa",
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/DelOutOfBound.chr1_150578117_150578617.bam",
                "chr1:150578117-150578617:testbed",
                "VarDictJava/testdata/integrationtestcases/Simple;hg38.fa;DelOutOfBound.bam;chr1;150578117-150578617;-f0.001.txt",
                Some("C/-752"),
            ),
        ];

        for (fa_rel, bam_rel, region, oracle_rel, required_tok) in cases {
            let bam = droot.join(bam_rel).to_string_lossy().into_owned();
            let cfg = Config {
                reference: droot.join(fa_rel).to_string_lossy().into_owned(),
                sample: extract_sample_name(&bam, None),
                bam,
                threads: 1,
                zero_based: true,
                omit_end_tag: true,
                column_for_chromosome: Some(0),
                col_chr: 0,
                col_start: 1,
                col_end: 2,
                col_seg_start: 1,
                col_seg_end: 2,
                col_gene: Some(3),
                region: Some(region.to_string()),
                freq: 0.001,
                af_threshold: 0.001,
                ..Config::default()
            };
            let var_out = run_core_var(&cfg).expect("SV fixture .var");
            if let Some(tok) = required_tok {
                assert!(
                    var_out.contains(tok),
                    "expected token {tok} in {bam_rel} output"
                );
            }
            let expected_raw = fs::read_to_string(droot.join(oracle_rel)).expect("read oracle");
            let expected_body: String = expected_raw
                .lines()
                .skip(1)
                .collect::<Vec<&str>>()
                .join("\n");
            let mut actual_rows = normalize_var_rows(&var_out, 36);
            let mut expected_rows = normalize_var_rows(&expected_body, 36);
            actual_rows.sort();
            expected_rows.sort();
            assert_eq!(
                actual_rows, expected_rows,
                "SV parity mismatch on {bam_rel}"
            );
        }
    }

    #[test]
    fn deldupvar_boundary_inclusion() {
        ensure_fastas_converted();
        let droot = data_root();
        let bam = droot
            .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/DelOutOfBound.chr1_150578117_150578617.bam")
            .to_string_lossy()
            .into_owned();
        let mut cfg = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/hg38.fa")
                .to_string_lossy()
                .into_owned(),
            sample: extract_sample_name(&bam, None),
            bam,
            threads: 1,
            zero_based: true,
            omit_end_tag: true,
            column_for_chromosome: Some(0),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            region: Some("chr1:150578117-150578617:testbed".to_string()),
            freq: 0.001,
            af_threshold: 0.001,
            deldupvar: false,
            ..Config::default()
        };
        let without_flag = run_core_var(&cfg).expect("without --deldupvar");
        cfg.deldupvar = true;
        let with_flag = run_core_var(&cfg).expect("with --deldupvar");

        let rows_without = normalize_var_rows(&without_flag, 36);
        let rows_with = normalize_var_rows(&with_flag, 36);
        assert_eq!(rows_without.len(), 7);
        assert_eq!(rows_with.len(), 6);
        assert!(
            without_flag.contains("C/-752") && !with_flag.contains("C/-752"),
            "--deldupvar must filter out boundary-spanning deletion C/-752 whose start precedes region start"
        );
    }

    #[test]
    fn nosv_suppresses_structural_variants() {
        ensure_fastas_converted();
        let droot = data_root();
        let bam = droot
            .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.INVSV.bam")
            .to_string_lossy()
            .into_owned();
        let mut cfg = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/hg19.fa")
                .to_string_lossy()
                .into_owned(),
            sample: "Colo829".to_string(),
            bam,
            threads: 1,
            zero_based: true,
            region: Some("chr20:46841555-46845755:testbed".to_string()),
            freq: 0.001,
            af_threshold: 0.001,
            no_sv: false,
            ..Config::default()
        };
        let vcf_with_sv = run_core_vcf(&cfg).expect("VCF with SV enabled");
        assert!(
            vcf_with_sv.contains("<INV>"),
            "INVSV fixture must emit <INV> when SV calling is enabled"
        );

        cfg.no_sv = true;
        let vcf_nosv = run_core_vcf(&cfg).expect("VCF with --nosv");
        assert!(
            !vcf_nosv.contains("<INV>")
                && !vcf_nosv.contains("<DEL>")
                && !vcf_nosv.contains("<DUP>"),
            "--nosv must suppress <DEL>/<DUP>/<INV> structural variants"
        );
    }
}

// 5. mod filtering_and_pileup (13 tests)
mod filtering_and_pileup {
    use super::*;

    #[test]
    fn min_matches_threshold() {
        let mut cfg_filtered = base_micro_config();
        cfg_filtered.minmatch = 200;
        let vars_filtered = extract_variants(&run_core_vcf(&cfg_filtered).expect("-M 200"));
        assert!(
            vars_filtered.is_empty(),
            "-M 200 should filter out ~80bp reads and produce 0 variants"
        );

        let mut cfg_pass = base_micro_config();
        cfg_pass.minmatch = 50;
        let vars_pass = extract_variants(&run_core_vcf(&cfg_pass).expect("-M 50"));
        assert!(
            !vars_pass.is_empty(),
            "-M 50 should retain ~80bp reads and emit variants"
        );
    }

    #[test]
    fn output_mapq_cap() {
        ensure_fastas_converted();
        let droot = data_root();
        let cfg_unfiltered = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/GRCh37.fa")
                .to_string_lossy()
                .into_owned(),
            bam: droot
                .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24385_chr_20_20156208_20234556.bam")
                .to_string_lossy()
                .into_owned(),
            sample: "NA24385".to_string(),
            region: Some("20:20156208-20157000".to_string()),
            out_mapq: 0.0,
            threads: 1,
            ..Config::default()
        };
        let mut cfg_filtered = cfg_unfiltered.clone();
        cfg_filtered.out_mapq = 65.0;

        let vars_unfiltered = extract_variants(&run_core_vcf(&cfg_unfiltered).expect("-O 0"));
        let vars_filtered = extract_variants(&run_core_vcf(&cfg_filtered).expect("-O 65"));
        assert!(
            vars_filtered.len() < vars_unfiltered.len(),
            "-O 65 must filter low-MAPQ candidates relative to -O 0"
        );
        assert!(
            !vars_filtered.is_empty(),
            "-O 65 must still retain high-AF / high-MAPQ variants"
        );
    }

    /// Real-data provenance:
    /// - Git-tracked `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/N13532.TwoDels1InsStringBoundError.bam`
    ///   against `VarDictJava/testdata/fastas/GRCh37.fa` (`11:1279500-1281000`, `Pos1` closed):
    ///   locks `-p` unshifted vs `-3` 3'-shifted `.var` anchor shifts (`33` `shift3 > 0` indels, e.g.
    ///   `11:1279535 A>AG` -> `11:1279538 A>AG` with `shift3=3`) and ref-row displacement at
    ///   `11:1280136 C>C` (Issue `#190` W2).
    #[test]
    fn move_indels_to_3_prime() {
        let mut cfg = base_micro_config();
        cfg.region = Some("chr2:110-230".to_string());
        cfg.three_prime = true;
        let vars = extract_variants(&run_core_vcf(&cfg).expect("-3"));
        assert!(
            !vars.is_empty(),
            "-3 must call variants on chr2 indel region"
        );

        // Issue #190 W2: real-data `-p` unshifted vs `-3` indel shift lock on N13532 (`11:1279500-1281000`).
        let (mut n13532_cfg, _) = n13532_pileup_config();
        let unshifted_rows: std::collections::BTreeSet<String> =
            normalize_var_rows(&run_core_var(&n13532_cfg).expect("N13532 -p unshifted"), 36)
                .into_iter()
                .collect();
        n13532_cfg.three_prime = true;
        let shifted_rows: std::collections::BTreeSet<String> =
            normalize_var_rows(&run_core_var(&n13532_cfg).expect("N13532 -p -3"), 36)
                .into_iter()
                .collect();

        let only_unshifted: Vec<Vec<&str>> = unshifted_rows
            .difference(&shifted_rows)
            .map(|r| r.split('\t').collect())
            .collect();
        let only_shifted: Vec<Vec<&str>> = shifted_rows
            .difference(&unshifted_rows)
            .map(|r| r.split('\t').collect())
            .collect();

        let u_shifted_indels: Vec<&Vec<&str>> = only_unshifted
            .iter()
            .filter(|c| c[24].parse::<i32>().unwrap_or(0) > 0)
            .collect();
        let s_shifted_indels: Vec<&Vec<&str>> = only_shifted
            .iter()
            .filter(|c| c[24].parse::<i32>().unwrap_or(0) > 0)
            .collect();
        assert_eq!(
            u_shifted_indels.len(),
            33,
            "expected exactly 33 unshifted shift3>0 indel rows on N13532 11:1279500-1281000"
        );
        assert_eq!(
            s_shifted_indels.len(),
            33,
            "expected exactly 33 3'-shifted shift3>0 indel rows on N13532 11:1279500-1281000"
        );
        assert!(
            u_shifted_indels.iter().any(|c| {
                c[2] == "11"
                    && c[3] == "1279535"
                    && c[4] == "1279535"
                    && c[5] == "A"
                    && c[6] == "AG"
                    && c[24] == "3"
            }) && s_shifted_indels.iter().any(|c| {
                c[2] == "11"
                    && c[3] == "1279538"
                    && c[4] == "1279538"
                    && c[5] == "A"
                    && c[6] == "AG"
                    && c[24] == "3"
            }),
            "expected concrete +3 bp shift 11:1279535 A>AG -> 11:1279538 A>AG under -3"
        );
        assert!(
            only_unshifted.iter().any(|c| {
                c[2] == "11"
                    && c[3] == "1280136"
                    && c[4] == "1280136"
                    && c[5] == "C"
                    && c[6] == "C"
                    && c[24] == "0"
            }) && only_shifted.iter().all(|c| c[24] != "0"),
            "-3 under -p displaces unshifted ref row 11:1280136 C>C onto the shifted deletion anchor"
        );
    }

    #[test]
    fn reference_extension_window() {
        let root = workspace_root();
        let mut cfg = base_micro_config();
        cfg.region = None;
        cfg.bed = Some(
            root.join("fixtures/micro/micro.bed")
                .to_string_lossy()
                .into_owned(),
        );
        cfg.zero_based = true;
        cfg.col_chr = 0;
        cfg.col_start = 1;
        cfg.col_end = 2;
        cfg.col_seg_start = 1;
        cfg.col_seg_end = 2;
        cfg.col_gene = Some(3);
        cfg.column_for_chromosome = Some(0);
        cfg.omit_end_tag = true;
        cfg.extension = 50;
        let vars = extract_variants(&run_core_vcf(&cfg).expect("-x 50"));
        assert!(
            !vars.is_empty(),
            "-x 50 must expand regions and call variants"
        );
    }

    #[test]
    fn duplicate_read_filtering() {
        let root = workspace_root();
        let cfg_nodedup = Config {
            reference: root
                .join("fixtures/pr402/ref.fa")
                .to_string_lossy()
                .into_owned(),
            bam: root
                .join("fixtures/pr402/pr402.bam")
                .to_string_lossy()
                .into_owned(),
            sample: "test".to_string(),
            region: Some("chr7:1-140".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            omit_end_tag: false,
            dedup: false,
            threads: 1,
            ..Config::default()
        };
        let vars_nodedup = extract_variants(&run_core_vcf(&cfg_nodedup).expect("without -t"));
        assert_eq!(vars_nodedup.len(), 1);
        assert!(vars_nodedup[0].contains("DP=30;END=30;VD=30"));

        let mut cfg_dedup = cfg_nodedup.clone();
        cfg_dedup.dedup = true;
        let vars_dedup = extract_variants(&run_core_vcf(&cfg_dedup).expect("with -t"));
        assert_eq!(
            vars_dedup.len(),
            0,
            "with -t, duplicate reads at chr7:1 are removed and 0 variants called"
        );

        // Issue G Part 1: when -t removes duplicate reads but a variant still passes
        // (e.g. 2 identical single-end reads at pos 20 + 1 at pos 21 + 1 at pos 22, all
        // carrying SNV at pos 40 -> 1 of 4 reads is a duplicate, leaving DP=3, VD=3),
        // VarDictJava v1.8.3 snapshots totalReads/duplicateReads before the read loop
        // (CigarParser.java:78,162-163), so DUPRATE is always "0" in .var and VCF.
        let tmp = tempfile::tempdir().expect("tempdir");
        let fa = write_ref(&tmp, "chr1", 200, true);
        let bam_path = tmp.path().join("dedup_snv.bam");
        let make_read_with_snv_at_40 = |name: &str, start: usize| -> RecordBuf {
            let snv_offset = 40 - start;
            let mut seq = vec![b'A'; 50];
            seq[snv_offset] = b'C';
            let cigar: Cigar = [Op::new(Kind::Match, 50)].into_iter().collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start).unwrap())
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![40u8; 50].into())
                .build()
        };
        let recs = vec![
            make_read_with_snv_at_40("r1_dup_a", 20),
            make_read_with_snv_at_40("r1_dup_b", 20),
            make_read_with_snv_at_40("r2_uniq", 21),
            make_read_with_snv_at_40("r3_uniq", 22),
        ];
        indexed_bam(&bam_path, "chr1", 200, &recs).expect("write dedup_snv.bam");
        let cfg_dup_rate = Config {
            reference: fa.to_string_lossy().into_owned(),
            bam: bam_path.to_string_lossy().into_owned(),
            sample: "S".to_string(),
            region: Some("chr1:1-150".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            dedup: true,
            threads: 1,
            ..Config::default()
        };
        let var_out = run_core_var(&cfg_dup_rate).expect(".var with -t");
        let var_cols: Vec<&str> = var_out
            .lines()
            .next()
            .expect("one .var row")
            .split('\t')
            .collect();
        assert_eq!(var_cols[7], "3", "DP must reflect 1 removed duplicate read");
        assert_eq!(var_cols[34], "0", "36-col .var Duprate must be 0");

        let vcf_out = extract_variants(&run_core_vcf(&cfg_dup_rate).expect("VCF with -t"));
        assert_eq!(vcf_out.len(), 1);
        assert!(
            vcf_out[0].contains(";DUPRATE=0;"),
            "VCF INFO must contain DUPRATE=0, got: {}",
            vcf_out[0]
        );
    }

    #[test]
    fn region_segment_column_indexing() {
        let tmp = tempfile::tempdir().expect("tempdir");
        let bed_a = tmp.path().join("se_a.bed");
        let bed_b = tmp.path().join("se_b.bed");
        fs::write(
            &bed_a,
            "chr1\t40\t120\tmicro_chr1\t0\t+\t40\t120\t0\t40\t80\tmicro_chr1\n",
        )
        .expect("write bed_a");
        fs::write(
            &bed_b,
            "chr1\t40\t120\tmicro_chr1\t0\t+\t40\t120\t0\t90\t120\tmicro_chr1\n",
        )
        .expect("write bed_b");

        let mut cfg_a = base_micro_config();
        cfg_a.region = None;
        cfg_a.bed = Some(bed_a.to_string_lossy().into_owned());
        cfg_a.zero_based = true;
        cfg_a.col_chr = 0;
        cfg_a.col_start = 1;
        cfg_a.col_end = 2;
        cfg_a.col_seg_start = 9;
        cfg_a.col_seg_end = 10;
        cfg_a.col_gene = Some(3);
        cfg_a.column_for_chromosome = Some(0);
        cfg_a.omit_end_tag = true;
        cfg_a.extension = 0;

        let mut cfg_b = cfg_a.clone();
        cfg_b.bed = Some(bed_b.to_string_lossy().into_owned());

        let vars_a = extract_variants(&run_core_vcf(&cfg_a).expect("segment 40..80"));
        let vars_b = extract_variants(&run_core_vcf(&cfg_b).expect("segment 90..120"));
        assert_eq!(vars_a.len(), 0, "segment 40..80 must exclude chr1:101");
        assert_eq!(vars_b.len(), 1, "segment 90..120 must include chr1:101");
        assert!(vars_b[0].contains("chr1\t101\t"));
    }

    #[test]
    fn unique_first_alignment_dedup() {
        ensure_fastas_converted();
        let droot = data_root();
        let bam = droot
            .join(
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/L861Q.bam",
            )
            .to_string_lossy()
            .into_owned();
        let mut cfg = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/hg19.fa")
                .to_string_lossy()
                .into_owned(),
            sample: extract_sample_name(&bam, None),
            bam,
            threads: 1,
            zero_based: true,
            omit_end_tag: true,
            column_for_chromosome: Some(0),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            region: Some("chr7:55259400-55259600:testbed".to_string()),
            unique_mode_second_in_pair_enabled: true,
            ..Config::default()
        };
        let var_un = run_core_var(&cfg).expect("--UN .var");
        cfg.unique_mode_second_in_pair_enabled = false;
        let var_default = run_core_var(&cfg).expect("default .var");
        assert!(!var_un.is_empty());
        assert_ne!(
            var_un, var_default,
            "--UN must deduplicate overlapping mate pairs relative to default"
        );
    }

    /// Real-data provenance:
    /// - Git-tracked `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/N13532.TwoDels1InsStringBoundError.bam`
    ///   against `VarDictJava/testdata/fastas/GRCh37.fa` (`11:1279500-1281000`, `Pos1` closed):
    ///   locks `-p` vs `-p -K` col-8 (`DP`) confinement (`766` rows with strictly higher `DP`, `18`
    ///   derived col-15 `AF` dilutions, `0` diffs in all other `34` columns; pinned at
    ///   `11:1280024 C>A` `DP 438 -> 439` with `0` other col diffs, Issue `#190` W3).
    /// - Optional live FDA SEQC2 `scratch/g4/seqc2/HCC1395.bam` (`GRCh38.d1.vd1.fa`,
    ///   `chr7:151176124 G>T`, `DP 189 -> 190`, `AF 0.0106 -> 0.0105`), gated on file presence for CI.
    #[test]
    fn pileup_mode_all_positions() {
        let mut cfg = base_micro_config();
        cfg.region = Some("chr1:100-105".to_string());
        cfg.pileup = true;
        let var_out = run_core_var(&cfg).expect("-p .var");
        let rows: Vec<&str> = var_out.lines().filter(|l| !l.trim().is_empty()).collect();
        assert_eq!(
            rows.len(),
            6,
            "-p on chr1:100-105 (1-based) must emit all 6 positions"
        );

        // Issue #190 W3: real-data `-p` vs `-p -K` col-8 `DP` confinement on N13532 (`11:1279500-1281000`).
        let (mut n13532_cfg, _) = n13532_pileup_config();
        n13532_cfg.include_n = false;
        let mut rows_no_k = normalize_var_rows(&run_core_var(&n13532_cfg).expect("N13532 -p"), 36);
        n13532_cfg.include_n = true;
        let mut rows_with_k =
            normalize_var_rows(&run_core_var(&n13532_cfg).expect("N13532 -p -K"), 36);

        let key_of = |row: &str| -> (String, u32, u32, String, String) {
            let c: Vec<&str> = row.split('\t').collect();
            (
                c[2].to_string(),
                c[3].parse::<u32>().unwrap_or(0),
                c[4].parse::<u32>().unwrap_or(0),
                c[5].to_string(),
                c[6].to_string(),
            )
        };
        rows_no_k.sort_by_key(|r| key_of(r));
        rows_with_k.sort_by_key(|r| key_of(r));
        assert_eq!(
            rows_no_k.len(),
            rows_with_k.len(),
            "-p and -p -K must emit identical row counts on N13532"
        );

        let mut dp_diffs = 0usize;
        let mut af_dilution_diffs = 0usize;
        let mut other_col_diffs = 0usize;
        let mut saw_1280024 = false;
        for (r0, rk) in rows_no_k.iter().zip(rows_with_k.iter()) {
            let c0: Vec<&str> = r0.split('\t').collect();
            let ck: Vec<&str> = rk.split('\t').collect();
            assert_eq!(
                &c0[2..=6],
                &ck[2..=6],
                "-K must preserve identical (chr, start, end, ref, alt) keys"
            );
            let diff_cols: Vec<usize> = (0..36).filter(|&i| c0[i] != ck[i]).collect();
            if diff_cols.is_empty() {
                continue;
            }
            if c0[2] == "11" && c0[3] == "1280024" && c0[5] == "C" && c0[6] == "A" {
                saw_1280024 = true;
                assert_eq!(c0[7], "438", "expected 11:1280024 C>A DP=438 without -K");
                assert_eq!(ck[7], "439", "expected 11:1280024 C>A DP=439 with -K");
                assert_eq!(
                    diff_cols,
                    vec![7],
                    "11:1280024 C>A must differ ONLY in col-8 DP (0 other col diffs), got cols: {diff_cols:?}"
                );
            }
            let dp0: u32 = c0[7].parse().expect("dp0");
            let dpk: u32 = ck[7].parse().expect("dpk");
            assert!(
                dpk > dp0,
                "every -K row diff must strictly increase col-8 DP: {c0:?} vs {ck:?}"
            );
            dp_diffs += 1;
            for &col in &diff_cols {
                match col {
                    7 => {}
                    14 => {
                        let vd: u32 = c0[8].parse().expect("vd");
                        let af0: f64 = c0[14].parse().expect("af0");
                        let afk: f64 = ck[14].parse().expect("afk");
                        assert!(
                            vd > 0 && afk < af0,
                            "-K col-15 AF diff must be strict AF dilution on VD>0 row: {c0:?} -> {ck:?}"
                        );
                        af_dilution_diffs += 1;
                    }
                    _ => other_col_diffs += 1,
                }
            }
        }
        assert!(saw_1280024, "expected pinned 11:1280024 C>A row on N13532");
        assert_eq!(
            dp_diffs, 766,
            "expected exactly 766 col-8 DP diffs under -p -K on N13532 11:1279500-1281000"
        );
        assert_eq!(
            af_dilution_diffs, 18,
            "expected exactly 18 derived col-15 AF dilutions under -p -K on N13532"
        );
        assert_eq!(
            other_col_diffs, 0,
            "-K must leave all 34 non-DP/non-AF columns completely unchanged"
        );

        // Optional live FDA SEQC2 check (`scratch/g4/seqc2/HCC1395.bam`, chr7:151176124 G>T):
        let root = workspace_root();
        let live_bam = root.join("scratch/g4/seqc2/HCC1395.bam");
        let live_ref = root.join("scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa");
        if live_bam.is_file() && live_ref.is_file() {
            let mut seqc2_cfg = Config {
                reference: live_ref.to_string_lossy().into_owned(),
                bam: live_bam.to_string_lossy().into_owned(),
                sample: "HCC1395".to_string(),
                sample_explicit: true,
                region: Some("chr7:151176124-151176124".to_string()),
                pileup: true,
                include_n: false,
                threads: 1,
                ..Config::default()
            };
            let s0 = normalize_var_rows(&run_core_var(&seqc2_cfg).expect("SEQC2 -p"), 36);
            seqc2_cfg.include_n = true;
            let sk = normalize_var_rows(&run_core_var(&seqc2_cfg).expect("SEQC2 -p -K"), 36);
            let r0: Vec<&str> = s0
                .iter()
                .find(|r| r.contains("\tchr7\t151176124\t151176124\tG\tT\t"))
                .expect("SEQC2 chr7:151176124 G>T without -K")
                .split('\t')
                .collect();
            let rk: Vec<&str> = sk
                .iter()
                .find(|r| r.contains("\tchr7\t151176124\t151176124\tG\tT\t"))
                .expect("SEQC2 chr7:151176124 G>T with -K")
                .split('\t')
                .collect();
            let diff_cols: Vec<usize> = (0..36).filter(|&i| r0[i] != rk[i]).collect();
            assert_eq!(r0[7], "189");
            assert_eq!(rk[7], "190");
            assert_eq!(r0[8], "2");
            assert_eq!(rk[8], "2");
            assert_eq!(r0[14], "0.0106");
            assert_eq!(rk[14], "0.0105");
            assert_eq!(
                diff_cols,
                vec![7, 14],
                "SEQC2 chr7:151176124 G>T -K delta must touch only col-8 DP and derived col-15 AF, got: {diff_cols:?}"
            );
        }
    }

    #[test]
    fn splice_junction_counting() {
        ensure_fastas_converted();
        let droot = data_root();
        let bam = droot
            .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Tcov_zero_SV_DEL_candidate3.bam")
            .to_string_lossy()
            .into_owned();
        let cfg = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/hg38.fa")
                .to_string_lossy()
                .into_owned(),
            sample: extract_sample_name(&bam, None),
            bam,
            threads: 1,
            zero_based: true,
            region: Some("chr8:90534611-90620070:testbed".to_string()),
            freq: 0.1,
            af_threshold: 0.1,
            splice: true,
            ..Config::default()
        };
        let splice_out = run_core_var(&cfg).expect("-i splice table");
        let rows: Vec<&str> = splice_out
            .lines()
            .filter(|l| !l.trim().is_empty())
            .collect();
        assert_eq!(rows.len(), 16, "-i must emit 16 splice junction rows");
    }

    #[test]
    fn amplicon_edge_assignment() {
        let tmp = tempfile::tempdir().expect("tempdir");
        let amp_bed = tmp.path().join("amp.bed");
        fs::write(&amp_bed, "chr1\t81\t140\tmicro_amp\t0\t+\t81\t140\n").expect("write amp bed");
        let mut cfg = base_micro_config();
        cfg.region = None;
        cfg.bed = Some(amp_bed.to_string_lossy().into_owned());
        cfg.zero_based = true;
        cfg.col_chr = 0;
        cfg.col_start = 1;
        cfg.col_end = 2;
        cfg.col_seg_start = 1;
        cfg.col_seg_end = 2;
        cfg.col_gene = Some(3);
        cfg.column_for_chromosome = Some(0);
        cfg.omit_end_tag = true;
        cfg.amplicon = Some("30:0.5".to_string());
        cfg.freq = 0.01;
        cfg.af_threshold = 0.01;
        cfg.min_reads = 1;

        let vcf_out = run_core_vcf(&cfg).expect("amplicon VCF");
        assert!(
            vcf_out.contains("GDAMP=1") || vcf_out.contains("TLAMP=1"),
            "amplicon output must contain GDAMP/TLAMP annotations"
        );
    }

    #[test]
    fn paired_amplicon_vcf_rejected_while_intermediate_var_runs_first_bam() {
        let dir = TempDir::new().expect("tempdir");
        let fa = write_ref(&dir, "chr1", 500, true);

        // First BAM carries an SNV at chr1:100 (50bp at 80..129); second BAM carries an SNV at
        // chr1:102 (50bp at 82..131) so both satisfy auto-detected `10:0.95` bounds on `80..131`.
        let first_bam = dir.path().join("tumor_amp.bam");
        let second_bam = dir.path().join("normal_amp.bam");
        indexed_bam(
            &first_bam,
            "chr1",
            500,
            &[snv_record("t0", 80), snv_record("t1", 80)],
        )
        .expect("write first_bam");
        indexed_bam(
            &second_bam,
            "chr1",
            500,
            &[snv_record("n0", 82), snv_record("n1", 82)],
        )
        .expect("write second_bam");

        let amp_bed = dir.path().join("paired_amp.bed");
        fs::write(&amp_bed, "chr1\t79\t131\tAMP1\t0\t+\t80\t131\n").expect("write 8-col amp bed");

        let single_cfg = Config {
            reference: fa.to_string_lossy().into_owned(),
            sample: "TUMOR_AMP".to_string(),
            bam: first_bam.to_string_lossy().into_owned(),
            bed: Some(amp_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            omit_end_tag: true,
            amplicon: Some("30:0.5".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            ..Config::default()
        };
        let expected_single_var = run_core_var(&single_cfg).expect("single-BAM amplicon .var");
        let single_rows = normalize_var_rows(&expected_single_var, 38);
        assert_eq!(single_rows.len(), 1);
        assert!(expected_single_var.contains("\tchr1\t100\t100\tA\tC\t"));

        // Exercise both explicit `-a 30:0.5` and 8-column BED amplicon auto-detection (`amplicon: None`).
        for amp_opt in [Some("30:0.5".to_string()), None] {
            let mut paired_cfg = single_cfg.clone();
            paired_cfg.bam = format!("{}|{}", first_bam.display(), second_bam.display());
            paired_cfg.amplicon = amp_opt.clone();

            // 1. VCF mode (`emit_intermediate == false`) rejects paired + amplicon (#378)
            let vcf_err = run_core_vcf(&paired_cfg)
                .expect_err("paired + amplicon VCF must fail with Unsupported (#378)");
            match vcf_err {
                VardictError::Unsupported(msg) => {
                    assert!(
                        msg.contains("not supported in VCF mode (#378)"),
                        "unexpected #378 message for amplicon={amp_opt:?}: {msg}"
                    );
                }
                other => panic!("expected VardictError::Unsupported for #378, got: {other:?}"),
            }

            // 2. Intermediate `.var` mode (`emit_intermediate == true`) succeeds on the first BAM only
            let paired_var =
                run_core_var(&paired_cfg).expect("paired + amplicon intermediate .var must run");
            let paired_rows = normalize_var_rows(&paired_var, 38);
            assert_eq!(paired_rows.len(), 1);
            assert!(
                paired_var.contains("\tchr1\t100\t100\tA\tC\t"),
                "first BAM SNV at chr1:100 must be called in .var mode"
            );
            assert!(
                !paired_var.contains("\tchr1\t102\t102\t"),
                "second BAM SNV at chr1:102 must NOT be called in AmpliconMode (#378)"
            );
            assert_eq!(
                paired_var, expected_single_var,
                "paired amplicon .var must match single first-BAM amplicon .var byte-for-byte for amplicon={amp_opt:?}"
            );
        }

        // 3. Direct library `run_with_writer` validates `Config::sample_regexp` and resolves
        //    samples across single-sample, BED, `-R`, paired VCF, and paired `.var` while
        //    preserving `Config::default()` (`"SAMPLE"`) when `sample_regexp: None`.
        let t_cohort_dir = dir.path().join("cohort").join("T_LIB");
        let n_cohort_dir = dir.path().join("cohort").join("N_LIB");
        fs::create_dir_all(&t_cohort_dir).expect("mkdir T_LIB");
        fs::create_dir_all(&n_cohort_dir).expect("mkdir N_LIB");
        let t_cohort_bam = t_cohort_dir.join("t.bam");
        let n_cohort_bam = n_cohort_dir.join("n.bam");
        fs::copy(&first_bam, &t_cohort_bam).expect("copy t_cohort_bam");
        fs::copy(
            first_bam.with_extension("bam.bai"),
            t_cohort_bam.with_extension("bam.bai"),
        )
        .expect("copy t_cohort_bam.bai");
        fs::copy(&second_bam, &n_cohort_bam).expect("copy n_cohort_bam");
        fs::copy(
            second_bam.with_extension("bam.bai"),
            n_cohort_bam.with_extension("bam.bai"),
        )
        .expect("copy n_cohort_bam.bai");
        let plain_bed = dir.path().join("plain.bed");
        fs::write(&plain_bed, "chr1\t79\t131\tGENE1\n").expect("write plain.bed");

        let default_sample_cfg = Config {
            reference: fa.to_string_lossy().into_owned(),
            bam: t_cohort_bam.to_string_lossy().into_owned(),
            region: Some("chr1:80-131".to_string()),
            threads: 1,
            ..Config::default()
        };
        let mut default_buf = Vec::new();
        vardictrust_core::run_with_writer(&default_sample_cfg, &mut default_buf)
            .expect("run_with_writer default sample");
        assert!(
            String::from_utf8_lossy(&default_buf)
                .contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"),
            "Config::default() with sample_regexp: None must keep SAMPLE"
        );

        let mut bad_regex_cfg = default_sample_cfg.clone();
        bad_regex_cfg.sample_regexp = Some("([unclosed".to_string());
        let mut bad_buf = Vec::new();
        let bad_err = vardictrust_core::run_with_writer(&bad_regex_cfg, &mut bad_buf)
            .expect_err("malformed Config::sample_regexp must fail fast");
        assert!(
            matches!(bad_err, VardictError::Parse(_)),
            "expected VardictError::Parse for malformed sample_regexp, got {bad_err:?}"
        );

        for pat in [r"/cohort\/([^/]+)\//", r"//cohort/([^/]+)//"] {
            let mut single_r_cfg = default_sample_cfg.clone();
            single_r_cfg.sample_regexp = Some(pat.to_string());
            let mut out_r = Vec::new();
            vardictrust_core::run_with_writer(&single_r_cfg, &mut out_r)
                .expect("single -R sample_regexp");
            assert!(
                String::from_utf8_lossy(&out_r)
                    .contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT_LIB\n"),
                "single -R failed for {pat}"
            );

            let single_bed_cfg = Config {
                reference: fa.to_string_lossy().into_owned(),
                bam: t_cohort_bam.to_string_lossy().into_owned(),
                bed: Some(plain_bed.to_string_lossy().into_owned()),
                zero_based: true,
                zero_based_defined: true,
                col_chr: 0,
                col_start: 1,
                col_end: 2,
                col_seg_start: 1,
                col_seg_end: 2,
                col_gene: Some(3),
                column_for_chromosome: Some(0),
                sample_regexp: Some(pat.to_string()),
                threads: 1,
                ..Config::default()
            };
            let mut out_bed = Vec::new();
            vardictrust_core::run_with_writer(&single_bed_cfg, &mut out_bed)
                .expect("single BED sample_regexp");
            assert!(
                String::from_utf8_lossy(&out_bed)
                    .contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT_LIB\n"),
                "single BED failed for {pat}"
            );

            let mut paired_vcf_cfg = single_bed_cfg.clone();
            paired_vcf_cfg.bam = format!("{}|{}", t_cohort_bam.display(), n_cohort_bam.display());
            let mut out_paired_vcf = Vec::new();
            vardictrust_core::run_with_writer(&paired_vcf_cfg, &mut out_paired_vcf)
                .expect("paired VCF sample_regexp");
            assert!(
                String::from_utf8_lossy(&out_paired_vcf).contains(
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT_LIB\tN_LIB\n"
                ),
                "paired VCF failed for {pat}"
            );

            let paired_var_cfg = Config {
                reference: fa.to_string_lossy().into_owned(),
                bam: format!("{}|{}", t_cohort_bam.display(), n_cohort_bam.display()),
                region: Some("chr1:80-131".to_string()),
                emit_intermediate: true,
                sample_regexp: Some(pat.to_string()),
                threads: 1,
                ..Config::default()
            };
            let mut out_paired_var = Vec::new();
            vardictrust_core::run_with_writer(&paired_var_cfg, &mut out_paired_var)
                .expect("paired -R .var sample_regexp");
            let paired_var_str = String::from_utf8_lossy(&out_paired_var);
            assert!(
                paired_var_str.lines().any(|l| l.starts_with("T_LIB\t")),
                "paired -R .var failed for {pat}: {paired_var_str}"
            );
        }
    }

    #[test]
    fn qratio_threshold_calculation() {
        let mut cfg_pass = base_micro_config();
        cfg_pass.freq = 0.01;
        cfg_pass.af_threshold = 0.01;
        cfg_pass.qratio = 0.0;
        let vars_pass = extract_variants(&run_core_vcf(&cfg_pass).expect("-o 0.0"));
        assert!(!vars_pass.is_empty(), "-o 0.0 must allow variant calls");

        let mut cfg_filter = cfg_pass.clone();
        cfg_filter.qratio = 100.0;
        let vars_filter = extract_variants(&run_core_vcf(&cfg_filter).expect("-o 100.0"));
        assert!(
            vars_filter.is_empty(),
            "-o 100.0 must filter out variants with qratio < 100.0"
        );
    }

    #[test]
    fn realignment_chimeric_adapter_and_crispr_options() {
        let mut cfg = base_micro_config();
        cfg.sample = "CUSTOM_SAMPLE".to_string();
        cfg.fisher = true;
        cfg.column_header = true;
        cfg.debug = true;
        cfg.unique_mode_alignment_enabled = true;
        cfg.include_n = true;
        cfg.freq = 0.01;
        cfg.af_threshold = 0.01;
        cfg.min_reads = 2;
        cfg.min_reads_bias = 1;
        cfg.base_qual = 20.0;
        cfg.map_qual = Some(10);
        cfg.max_mismatches = 5;
        cfg.read_pos = 3.0;
        cfg.extension_nuc = 2;
        cfg.max_region_len = 1000;
        cfg.indel_size = 40;
        cfg.flag_filter = 0x504;
        cfg.sv_read_len = 250;
        cfg.sv_flanking = 80;
        cfg.sv_min_af = 2;
        cfg.sv_min_len = 500;
        cfg.lofreq = 0.02;
        cfg.no_sv = true;
        cfg.chimeric = true;
        cfg.mfreq = 0.2;
        cfg.nmfreq = 0.08;
        cfg.crispr_cutting_site = Some(100);
        cfg.crispr_flanking_size = Some(5);
        cfg.tile_size = Some(500);
        cfg.adaptor = vec!["AGATCGGAAGAGC".to_string()];
        cfg.realign = 0;
        cfg.qratio = 1.5;

        let var_out = run_core_var(&cfg).expect("complex operational options");
        let lines: Vec<&str> = var_out.lines().collect();
        assert!(!lines.is_empty(), "must emit table lines");
        assert!(
            lines[0].starts_with("Sample\t"),
            "with column_header and emit_intermediate, first line must be column header"
        );
        assert!(var_out.contains("CUSTOM_SAMPLE"));

        // E2E forward + reverse `-T` (`trim_bases_after`) 5'-distance read trimming
        let trim_dir = TempDir::new().expect("trim tempdir");
        let trim_fa = write_ref(&trim_dir, "chr1", 500, true);
        let cigar_30m: Cigar = [(30usize, Kind::Match)]
            .iter()
            .map(|&(l, k)| Op::new(k, l))
            .collect();
        let mut trim_recs = Vec::new();
        for idx in 0..4 {
            // Forward 30M @ 100..=129: read_pos_inc=9 (pos 109, dist=9 <= 15) and read_pos_inc=19 (pos 119, dist=19 > 15)
            let mut fwd_seq = vec![b'A'; 30];
            fwd_seq[9] = b'C';
            fwd_seq[19] = b'G';
            trim_recs.push(
                RecordBuf::builder()
                    .set_name(format!("fwd_var_{idx}"))
                    .set_flags(noodles::sam::alignment::record::Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(100usize).unwrap())
                    .set_cigar(cigar_30m.clone())
                    .set_sequence(fwd_seq.into())
                    .set_quality_scores(vec![40u8; 30].into())
                    .build(),
            );
            trim_recs.push(
                RecordBuf::builder()
                    .set_name(format!("fwd_ref_{idx}"))
                    .set_flags(noodles::sam::alignment::record::Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(100usize).unwrap())
                    .set_cigar(cigar_30m.clone())
                    .set_sequence(vec![b'A'; 30].into())
                    .set_quality_scores(vec![40u8; 30].into())
                    .build(),
            );
            // Reverse 30M @ 200..=229 (5' of sequenced read is right end):
            // read_pos_inc=9 (pos 209, dist=30-9=21 > 15) and read_pos_inc=20 (pos 220, dist=30-20=10 <= 15)
            let mut rev_seq = vec![b'A'; 30];
            rev_seq[9] = b'T';
            rev_seq[20] = b'C';
            trim_recs.push(
                RecordBuf::builder()
                    .set_name(format!("rev_var_{idx}"))
                    .set_flags(noodles::sam::alignment::record::Flags::REVERSE_COMPLEMENTED)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(200usize).unwrap())
                    .set_cigar(cigar_30m.clone())
                    .set_sequence(rev_seq.into())
                    .set_quality_scores(vec![40u8; 30].into())
                    .build(),
            );
            trim_recs.push(
                RecordBuf::builder()
                    .set_name(format!("rev_ref_{idx}"))
                    .set_flags(noodles::sam::alignment::record::Flags::REVERSE_COMPLEMENTED)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(200usize).unwrap())
                    .set_cigar(cigar_30m.clone())
                    .set_sequence(vec![b'A'; 30].into())
                    .set_quality_scores(vec![40u8; 30].into())
                    .build(),
            );
        }
        trim_recs.sort_by_key(|r| r.alignment_start());
        let trim_bam = trim_dir.path().join("trim_e2e.bam");
        indexed_bam(&trim_bam, "chr1", 500, &trim_recs).expect("write trim_e2e.bam");

        let mut untrimmed_cfg = Config {
            reference: trim_fa.to_string_lossy().into_owned(),
            bam: trim_bam.to_string_lossy().into_owned(),
            sample: "TRIM".to_string(),
            region: Some("chr1:90-240".to_string()),
            max_mismatches: 5,
            threads: 1,
            ..Config::default()
        };
        let untrimmed_vcf = run_core_vcf(&untrimmed_cfg).expect("untrimmed vcf");
        for pos in [109, 119, 209, 220] {
            assert!(
                untrimmed_vcf.contains(&format!("chr1\t{pos}\t")),
                "expected untrimmed VCF to contain pos {pos}, got:\n{untrimmed_vcf}"
            );
        }

        untrimmed_cfg.trim_bases_after = 15;
        let trimmed_vcf = run_core_vcf(&untrimmed_cfg).expect("trimmed -T 15 vcf");
        for kept in [109, 220] {
            assert!(
                trimmed_vcf.contains(&format!("chr1\t{kept}\t")),
                "expected -T 15 VCF to retain pos {kept}, got:\n{trimmed_vcf}"
            );
        }
        for dropped in [119, 209] {
            assert!(
                !trimmed_vcf.contains(&format!("chr1\t{dropped}\t")),
                "expected -T 15 VCF to trim pos {dropped}, got:\n{trimmed_vcf}"
            );
        }
    }
}

// 6. mod hostile_inputs (6 tests)
mod hostile_inputs {
    use super::*;

    #[rustfmt::skip]
    #[allow(clippy::type_complexity)]
    const BAD_CIGARS: &[(&str, usize, &[(usize, Kind)])] = &[
        ("del-at-chr-start",   1,   &[(10, Kind::Match), (200, Kind::Deletion), (10, Kind::Match)]),
        ("leading-D",          50,  &[(2, Kind::Deletion), (10, Kind::Match)]),
        ("trailing-D",         70,  &[(10, Kind::Match), (3, Kind::Deletion)]),
        ("giant-ins",          90,  &[(5, Kind::Match), (100, Kind::Insertion), (5, Kind::Match)]),
        ("mixed-mid",          120, &[(1, Kind::Match), (1, Kind::Insertion), (1, Kind::Deletion), (1, Kind::Match)]),
        ("h-before-s",         140, &[(5, Kind::HardClip), (5, Kind::SoftClip), (10, Kind::Match)]),
        ("del-past-ref-end",   985, &[(10, Kind::Match), (500, Kind::Deletion), (10, Kind::Match)]),
    ];

    fn make_read(pos: usize, ops: &[(usize, Kind)]) -> RecordBuf {
        let cigar: Cigar = ops.iter().map(|&(l, k)| Op::new(k, l)).collect();
        let rl = cigar.read_length();
        assert!(rl > 0, "zero-read-length CIGARs are unspecifiable");
        RecordBuf::builder()
            .set_name(format!("r{pos}"))
            .set_flags(noodles::sam::alignment::record::Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(pos).unwrap())
            .set_cigar(cigar)
            .set_sequence(vec![b'A'; rl].into())
            .set_quality_scores(vec![40; rl].into())
            .build()
    }

    fn bed_config(
        dir: &TempDir,
        bed_lines: &str,
        fasta: &std::path::Path,
        bam: &std::path::Path,
    ) -> Config {
        let bed = dir.path().join("case.bed");
        fs::write(&bed, bed_lines).expect("write bed");
        Config {
            reference: fasta.to_string_lossy().into_owned(),
            bam: bam.to_string_lossy().into_owned(),
            sample: "HOSTILE".to_string(),
            bed: Some(bed.to_string_lossy().into_owned()),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            omit_end_tag: true,
            threads: 1,
            ..Config::default()
        }
    }

    #[test]
    fn empty_bam_produces_empty_output() {
        let dir = TempDir::new().expect("tempdir");
        let empty_bam = dir.path().join("empty.bam");
        indexed_bam(&empty_bam, "chr1", 1000, &[]).expect("write empty bam");
        let fa = write_ref(&dir, "chr1", 1000, true);
        let cfg = bed_config(&dir, "chr1\t100\t200\tG1\n", &fa, &empty_bam);

        let vcf = run_core_vcf(&cfg).expect("empty BAM must succeed cleanly");
        assert!(vcf.contains("#CHROM"));
        assert!(extract_variants(&vcf).is_empty());
    }

    #[test]
    fn malformed_cigar_returns_clean_result() {
        let dir = TempDir::new().expect("tempdir");
        let bad_bam = dir.path().join("bad.bam");
        let recs: Vec<_> = BAD_CIGARS
            .iter()
            .map(|(_, pos, ops)| make_read(*pos, ops))
            .collect();
        indexed_bam(&bad_bam, "chr1", 1000, &recs).expect("write bad cigar bam");
        let fa = write_ref(&dir, "chr1", 1000, true);
        let cfg = bed_config(&dir, "chr1\t50\t999\tG2\n", &fa, &bad_bam);

        let vcf = run_core_vcf(&cfg).expect("malformed CIGARs must not crash or error");
        assert!(vcf.contains("#CHROM"));
    }

    #[test]
    fn out_of_bounds_bed_region_clamps_cleanly() {
        let dir = TempDir::new().expect("tempdir");
        let empty_bam = dir.path().join("empty.bam");
        indexed_bam(&empty_bam, "chr1", 1000, &[]).expect("write empty bam");
        let fa = write_ref(&dir, "chr1", 1000, true);
        let cfg = bed_config(
            &dir,
            "chr1\t300\t100\tBAD\nchr1\t900\t5000\tOOB\n",
            &fa,
            &empty_bam,
        );
        // Either succeeds after clamping OOB region or returns a clean Parse/Other error, never panicking.
        let res = run_core_vcf(&cfg);
        assert!(
            res.is_ok() || matches!(res, Err(VardictError::Parse(_) | VardictError::Other(_))),
            "unexpected result on OOB BED: {res:?}"
        );
    }

    #[test]
    fn missing_fasta_index_returns_error() {
        let dir = TempDir::new().expect("tempdir");
        let empty_bam = dir.path().join("empty.bam");
        indexed_bam(&empty_bam, "chr1", 1000, &[]).expect("write empty bam");
        let fa_no_idx = write_ref(&dir, "chr1", 1000, false);
        let cfg = bed_config(&dir, "chr1\t100\t200\tG4\n", &fa_no_idx, &empty_bam);

        let err = run_core_vcf(&cfg).expect_err("missing .fai must return Err");
        assert!(
            matches!(err, VardictError::Io(_) | VardictError::Other(_)),
            "expected Io or Other error for missing .fai, got: {err:?}"
        );
    }

    #[test]
    fn absent_chromosome_skips_cleanly() {
        let dir = TempDir::new().expect("tempdir");
        let chrz_bam = dir.path().join("chrz.bam");
        indexed_bam(
            &chrz_bam,
            "chrZ",
            500,
            &[make_read(50, &[(15, Kind::Match)])],
        )
        .expect("write chrZ bam");
        let fa = write_ref(&dir, "chr1", 1000, true);
        let cfg = bed_config(&dir, "chrZ\t50\t200\tG5\n", &fa, &chrz_bam);

        let res = run_core_vcf(&cfg);
        assert!(
            res.is_ok() || matches!(res, Err(VardictError::Io(_) | VardictError::Parse(_))),
            "absent chromosome must return clean result without panicking, got: {res:?}"
        );
    }

    #[test]
    fn validation_error_rate_threshold_enforced() {
        let root = workspace_root();
        let orig_bam = root.join("fixtures/pr402/pr402.bam");
        let ref_fa = root.join("fixtures/pr402/ref.fa");
        let bed_path = root.join("fixtures/pr402/pr402.bed");

        let mut reader = noodles::bam::io::reader::Builder
            .build_from_path(&orig_bam)
            .expect("open fixture bam");
        let header = reader.read_header().expect("read bam header");

        let mut records: Vec<RecordBuf> = Vec::new();
        let mut bad_template: Option<RecordBuf> = None;
        for rec_res in reader.record_bufs(&header) {
            let rec = rec_res.expect("read record");
            if rec.name().map(|n| n == "bad_read").unwrap_or(false) {
                bad_template = Some(rec.clone());
            }
            records.push(rec);
        }
        let template = bad_template.expect("fixture must contain bad_read");
        for i in 1..=10 {
            let mut dup = template.clone();
            *dup.name_mut() = Some(format!("bad_read_{i}").into());
            records.push(dup);
        }
        records.sort_by_key(|r| r.alignment_start().map(|p| p.get()).unwrap_or(usize::MAX));

        let dir = TempDir::new().expect("tempdir");
        let bam_11 = dir.path().join("sabotaged_11.bam");
        indexed_bam(&bam_11, "chr7", 600, &records).expect("write indexed 11-bad-read BAM");

        let cfg1 = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: orig_bam.to_string_lossy().into_owned(),
            sample: "SAMPLE".to_string(),
            bed: Some(bed_path.to_string_lossy().into_owned()),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            omit_end_tag: true,
            threads: 1,
            ..Config::default()
        };
        let mut cfg11 = cfg1.clone();
        cfg11.bam = bam_11.to_string_lossy().into_owned();
        cfg11.exception_counter = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));

        let out1 = run_core_vcf(&cfg1).expect("1 bad read must succeed");
        let out11 = run_core_vcf(&cfg11).expect("11 bad reads (>10 threshold) must succeed");

        assert_eq!(
            cfg1.exception_counter.load(Ordering::Relaxed),
            1,
            "expected 1 caught CIGAR modification exception on 1-bad-read BAM"
        );
        assert_eq!(
            cfg11.exception_counter.load(Ordering::Relaxed),
            11,
            "expected 11 caught CIGAR modification exceptions (>10 ceiling) on 11-bad-read BAM"
        );
        assert_eq!(
            out1, out11,
            "VCF output must be byte-identical between 1 bad read and 11 bad reads"
        );
    }
}

// 7. mod concurrency (4 tests)
mod concurrency {
    use super::*;

    fn snv_pair(pos: usize) -> Vec<RecordBuf> {
        (0..2)
            .map(|i| snv_record(&format!("s{pos}r{i}"), pos - 20))
            .collect()
    }

    fn insertion_pair(pos: usize) -> Vec<RecordBuf> {
        let cigar: Cigar = [
            (40usize, Kind::Match),
            (10, Kind::Insertion),
            (10, Kind::Match),
        ]
        .iter()
        .map(|&(l, k)| Op::new(k, l))
        .collect();
        (0..2)
            .map(|i| {
                RecordBuf::builder()
                    .set_name(format!("i{pos}r{i}"))
                    .set_flags(noodles::sam::alignment::record::Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(pos - 20).unwrap())
                    .set_cigar(cigar.clone())
                    .set_sequence(
                        [vec![b'A'; 40], vec![b'T'; 10], vec![b'A'; 10]]
                            .concat()
                            .into(),
                    )
                    .set_quality_scores(vec![40u8; 60].into())
                    .build()
            })
            .collect()
    }

    fn deletion_pair(pos: usize, del_len: usize) -> Vec<RecordBuf> {
        let cigar: Cigar = [
            (20usize, Kind::Match),
            (del_len, Kind::Deletion),
            (30, Kind::Match),
        ]
        .iter()
        .map(|&(l, k)| Op::new(k, l))
        .collect();
        (0..2)
            .map(|i| {
                RecordBuf::builder()
                    .set_name(format!("d{pos}r{i}"))
                    .set_flags(noodles::sam::alignment::record::Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(pos - 20).unwrap())
                    .set_cigar(cigar.clone())
                    .set_sequence(vec![b'A'; 50].into())
                    .set_quality_scores(vec![40u8; 50].into())
                    .build()
            })
            .collect()
    }

    #[test]
    fn vcf_output_byte_identical_across_thread_counts() {
        let dir = TempDir::new().expect("tempdir");
        let fa = write_ref(&dir, "chr1", 2000, true);

        let mut recs = Vec::new();
        for pos in (150..=1000).step_by(80) {
            recs.extend(snv_pair(pos));
        }
        recs.extend(insertion_pair(600));
        recs.sort_by_key(|r| r.alignment_start());
        let bam = dir.path().join("det.bam");
        indexed_bam(&bam, "chr1", 2000, &recs).expect("write indexed bam");

        let bed = dir.path().join("det.bed");
        fs::write(&bed, "chr1\t100\t1100\tDET\n").expect("write bed");

        let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
        let mut counts: Vec<usize> = [1usize, 2, 8].iter().map(|t| (*t).min(cores)).collect();
        counts.dedup();

        let runs: Vec<Vec<u8>> = counts
            .iter()
            .map(|&t| {
                let bam_str = bam.to_string_lossy().into_owned();
                let cfg = Config {
                    reference: fa.to_string_lossy().into_owned(),
                    sample: extract_sample_name(&bam_str, None),
                    bam: bam_str,
                    bed: Some(bed.to_string_lossy().into_owned()),
                    col_chr: 0,
                    col_start: 1,
                    col_end: 2,
                    col_seg_start: 1,
                    col_seg_end: 2,
                    col_gene: Some(3),
                    column_for_chromosome: Some(0),
                    omit_end_tag: true,
                    threads: t,
                    tile_size: Some(300),
                    emit_intermediate: false,
                    ..Config::default()
                };
                let mut buf = Vec::new();
                vardictrust_core::run_with_writer(&cfg, &mut buf).expect("run_with_writer");
                buf
            })
            .collect();

        let s = String::from_utf8_lossy(&runs[0]);
        assert!(s.contains("CHROM"), "no VCF header");
        let rows = s.lines().filter(|l| l.starts_with("chr1\t")).count();
        assert!(
            rows >= 12,
            "expected >=12 variant rows spanning multiple tiles, got {rows}"
        );
        for pos in [150, 950] {
            assert!(
                s.contains(&format!("chr1\t{pos}\t")),
                "tile-spanning variant @{pos} missing"
            );
        }
        for pair in runs.windows(2) {
            assert_eq!(pair[0], pair[1], "VCF bytes differ across thread counts");
        }
    }

    #[test]
    fn amplicon_multithreaded_deterministic() {
        let dir = TempDir::new().expect("tempdir");
        let fa = write_ref(&dir, "chr1", 2000, true);

        let mut recs = Vec::new();
        for pos in [150usize, 450, 750, 1050] {
            recs.extend(snv_pair(pos));
        }
        recs.sort_by_key(|r| r.alignment_start());
        let bam = dir.path().join("amp_det.bam");
        indexed_bam(&bam, "chr1", 2000, &recs).expect("write indexed bam");

        // 4 non-overlapping amplicon segments matching the 50bp reads at pos-20..pos+29
        let bed = dir.path().join("amp_det.bed");
        fs::write(
            &bed,
            "chr1\t130\t179\tAMP1\t0\t+\t135\t174\n\
             chr1\t430\t479\tAMP2\t0\t+\t435\t474\n\
             chr1\t730\t779\tAMP3\t0\t+\t735\t774\n\
             chr1\t1030\t1079\tAMP4\t0\t+\t1035\t1074\n",
        )
        .expect("write amplicon bed");

        let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
        let mut counts: Vec<usize> = [1usize, 2, 4].iter().map(|t| (*t).min(cores)).collect();
        counts.dedup();

        for emit_intermediate in [true, false] {
            let runs: Vec<Vec<u8>> = counts
                .iter()
                .map(|&t| {
                    let bam_str = bam.to_string_lossy().into_owned();
                    let cfg = Config {
                        reference: fa.to_string_lossy().into_owned(),
                        sample: extract_sample_name(&bam_str, None),
                        bam: bam_str,
                        bed: Some(bed.to_string_lossy().into_owned()),
                        col_chr: 0,
                        col_start: 1,
                        col_end: 2,
                        col_seg_start: 1,
                        col_seg_end: 2,
                        col_gene: Some(3),
                        column_for_chromosome: Some(0),
                        amplicon: Some("10:0.95".to_string()),
                        omit_end_tag: true,
                        threads: t,
                        emit_intermediate,
                        ..Config::default()
                    };
                    let mut buf = Vec::new();
                    vardictrust_core::run_with_writer(&cfg, &mut buf).expect("run_with_writer");
                    buf
                })
                .collect();

            let s = String::from_utf8_lossy(&runs[0]);
            let data_rows = s.lines().filter(|l| !l.starts_with('#')).count();
            assert!(
                data_rows >= 4,
                "expected >=4 amplicon variant rows (emit_intermediate={emit_intermediate}), got {data_rows}"
            );
            for pair in runs.windows(2) {
                assert_eq!(
                    pair[0], pair[1],
                    "amplicon output differs across thread counts (emit_intermediate={emit_intermediate})"
                );
            }
        }
    }

    /// Real-data provenance:
    /// - Git-tracked `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/N13532.TwoDels1InsStringBoundError.bam`
    ///   against `VarDictJava/testdata/fastas/GRCh37.fa` (`11:1279500-1281000`, `Pos1` closed):
    ///   locks `-p` and `-p -K` tiled (`tile_size = Some(500)`) == untiled `.var` conservation and
    ///   parent-region col-33 (`Seg`) preservation across `--compat=vardictjava`, `--compat=v1.1`,
    ///   and `--compat=v1.2` (Issue `#190` W1).
    #[test]
    fn tiled_vs_untiled_var_and_vcf_conservation_simple_and_somatic() {
        let dir = TempDir::new().expect("tempdir");
        let fa = write_ref(&dir, "chr1", 2000, true);

        let mut tumor_recs = Vec::new();
        for pos in (150..=1000).step_by(80) {
            tumor_recs.extend(snv_pair(pos));
        }
        // Boundary-straddling 10-bp insertions (`pos + 19` = 250, 350, 600) across
        // tile_size = 150 (250, 400, 550, 700, 850, 1000), 250 (350, 600, 850), and 500 (600),
        // alongside deletion_pair(500, 3).
        tumor_recs.extend(insertion_pair(231));
        tumor_recs.extend(insertion_pair(331));
        tumor_recs.extend(insertion_pair(581));
        tumor_recs.extend(deletion_pair(500, 3));
        // Seam-spanning 25-bp CIGAR deletions anchored at 240/340/590 extending across
        // tile cuts 250, 350, and 600 into downstream SNV positions.
        tumor_recs.extend(deletion_pair(240, 25));
        tumor_recs.extend(deletion_pair(340, 25));
        tumor_recs.extend(deletion_pair(590, 25));
        tumor_recs.sort_by_key(|r| r.alignment_start());
        let tumor_bam = dir.path().join("tumor.bam");
        indexed_bam(&tumor_bam, "chr1", 2000, &tumor_recs).expect("write tumor bam");

        let ref_cigar: Cigar = [(50usize, Kind::Match)]
            .iter()
            .map(|&(l, k)| Op::new(k, l))
            .collect();
        let mut normal_recs = Vec::new();
        for pos in (150..=1000).step_by(80).chain([231, 331, 500, 581]) {
            for i in 0..2 {
                normal_recs.push(
                    RecordBuf::builder()
                        .set_name(format!("n{pos}r{i}"))
                        .set_flags(noodles::sam::alignment::record::Flags::empty())
                        .set_reference_sequence_id(0)
                        .set_alignment_start(Position::try_from(pos - 20).unwrap())
                        .set_cigar(ref_cigar.clone())
                        .set_sequence(vec![b'A'; 50].into())
                        .set_quality_scores(vec![40u8; 50].into())
                        .build(),
                );
            }
        }
        normal_recs.extend(snv_pair(310));
        normal_recs.sort_by_key(|r| r.alignment_start());
        let normal_bam = dir.path().join("normal.bam");
        indexed_bam(&normal_bam, "chr1", 2000, &normal_recs).expect("write normal bam");

        let bed = dir.path().join("multi_tile.bed");
        fs::write(&bed, "chr1\t100\t1100\tDET\n").expect("write bed");

        let base_cfg = Config {
            reference: fa.to_string_lossy().into_owned(),
            sample: "TUMOR".to_string(),
            bam: tumor_bam.to_string_lossy().into_owned(),
            bed: Some(bed.to_string_lossy().into_owned()),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            omit_end_tag: true,
            threads: 1,
            ..Config::default()
        };

        // Compute the 4 untiled (tile_size = None) baselines once before the tile-size loop.
        let mut simple_untiled = base_cfg.clone();
        simple_untiled.tile_size = None;
        let mut untiled_simple_var = normalize_var_rows(
            &run_core_var(&simple_untiled).expect("simple untiled .var"),
            36,
        );
        assert!(
            untiled_simple_var.len() >= 15,
            "expected >=15 simple .var rows across tiles, got {}",
            untiled_simple_var.len()
        );
        untiled_simple_var.sort();
        let untiled_simple_vcf =
            extract_variants(&run_core_vcf(&simple_untiled).expect("simple untiled .vcf"));

        let somatic_bam = format!("{}|{}", tumor_bam.display(), normal_bam.display());
        let mut somatic_untiled = base_cfg.clone();
        somatic_untiled.bam = somatic_bam;
        somatic_untiled.sample = "TUMOR|NORMAL".to_string();
        somatic_untiled.tile_size = None;
        let mut untiled_somatic_var = normalize_var_rows(
            &run_core_var(&somatic_untiled).expect("somatic untiled .var"),
            55,
        );
        assert!(
            untiled_somatic_var.len() >= 15,
            "expected >=15 somatic .var rows across tiles, got {}",
            untiled_somatic_var.len()
        );
        untiled_somatic_var.sort();
        let untiled_somatic_vcf =
            extract_variants(&run_core_vcf(&somatic_untiled).expect("somatic untiled .vcf"));

        for tile_size in [150u32, 250, 500] {
            let mut simple_tiled = simple_untiled.clone();
            simple_tiled.tile_size = Some(tile_size);

            let mut simple_var_tiled =
                normalize_var_rows(&run_core_var(&simple_tiled).expect("simple tiled .var"), 36);
            simple_var_tiled.sort();
            assert_eq!(
                simple_var_tiled, untiled_simple_var,
                "simple .var row set must be identical between tiled ({tile_size}bp) and untiled runs"
            );

            let simple_vcf_tiled =
                extract_variants(&run_core_vcf(&simple_tiled).expect("simple tiled .vcf"));
            assert_eq!(
                simple_vcf_tiled, untiled_simple_vcf,
                "simple .vcf variant lines must be identical between tiled ({tile_size}bp) and untiled runs"
            );

            let mut somatic_tiled = somatic_untiled.clone();
            somatic_tiled.tile_size = Some(tile_size);

            let mut somatic_var_tiled = normalize_var_rows(
                &run_core_var(&somatic_tiled).expect("somatic tiled .var"),
                55,
            );
            somatic_var_tiled.sort();
            assert_eq!(
                somatic_var_tiled, untiled_somatic_var,
                "somatic .var row set must be identical between tiled ({tile_size}bp) and untiled runs"
            );

            let somatic_vcf_tiled =
                extract_variants(&run_core_vcf(&somatic_tiled).expect("somatic tiled .vcf"));
            assert_eq!(
                somatic_vcf_tiled, untiled_somatic_vcf,
                "somatic .vcf variant lines must be identical between tiled ({tile_size}bp) and untiled runs"
            );
        }

        // Issue #190 W1 & Switch 53 (`pileup_left_align_sort_and_seam`): real-data `-p` / `-p -K`
        // tiled (`tile_size = Some(500)`) == untiled conservation, parent-region col-33 (`Seg`)
        // preservation, and monotonic positive col-4 `Start` ordering under `--compat=v1.2` / `--compat=off`.
        let (w1_base, w1_seg) = n13532_pileup_config();
        let is_monotonic_positive_start = |rows: &[String]| -> bool {
            let mut prev = 0i32;
            for r in rows {
                let s: i32 = r
                    .split('\t')
                    .nth(3)
                    .and_then(|tok| tok.parse().ok())
                    .unwrap_or(-1);
                if s > 0 {
                    if s < prev {
                        return false;
                    }
                    prev = s;
                }
            }
            prev > 0
        };
        for (label, compat, expect_exact_order, expect_monotonic) in [
            (
                "vardictjava",
                vardictrust_core::config::COMPAT_VARDICTJAVA_1_8_3,
                false,
                false,
            ),
            ("v1.1", vardictrust_core::config::COMPAT_V1_1, true, false),
            ("v1.2", vardictrust_core::config::COMPAT_V1_2, true, true),
            ("off", vardictrust_core::config::COMPAT_OFF, true, true),
        ] {
            for include_n in [false, true] {
                let mut w1_untiled = Config {
                    include_n,
                    compat,
                    tile_size: None,
                    ..w1_base.clone()
                };
                let untiled_rows =
                    normalize_var_rows(&run_core_var(&w1_untiled).expect("W1 untiled -p"), 36);
                w1_untiled.tile_size = Some(500);
                let tiled_rows =
                    normalize_var_rows(&run_core_var(&w1_untiled).expect("W1 tiled -p"), 36);
                assert!(
                    untiled_rows.len() >= 1_500,
                    "W1 ({label}, include_n={include_n}) expected >=1500 pileup rows, got {}",
                    untiled_rows.len()
                );
                assert!(
                    untiled_rows
                        .iter()
                        .all(|r| r.split('\t').nth(32) == Some(w1_seg.as_str())),
                    "W1 ({label}, include_n={include_n}) untiled col-33 Seg must preserve parent region {w1_seg}"
                );
                assert!(
                    tiled_rows
                        .iter()
                        .all(|r| r.split('\t').nth(32) == Some(w1_seg.as_str())),
                    "W1 ({label}, include_n={include_n}) tiled (500bp) col-33 Seg must preserve parent region {w1_seg}"
                );
                if expect_monotonic {
                    assert!(
                        is_monotonic_positive_start(&untiled_rows)
                            && is_monotonic_positive_start(&tiled_rows),
                        "W1 ({label}, include_n={include_n}) Switch 53 must enforce monotonic col-4 Start across untiled and tiled (500bp) -p .var"
                    );
                }
                if expect_exact_order {
                    assert_eq!(
                        tiled_rows, untiled_rows,
                        "W1 ({label}, include_n={include_n}) tiled (500bp) -p .var must match untiled in exact row order"
                    );
                } else {
                    let mut u_sorted = untiled_rows;
                    let mut t_sorted = tiled_rows;
                    u_sorted.sort();
                    t_sorted.sort();
                    assert_eq!(
                        t_sorted, u_sorted,
                        "W1 ({label}, include_n={include_n}) tiled (500bp) -p .var sorted row set must match untiled"
                    );
                }
            }
        }
        let w1_loo53_rows = normalize_var_rows(
            &run_core_var(&Config {
                compat: vardictrust_core::config::CompatProfile::without_switch(52)
                    .expect("without Switch 53"),
                tile_size: Some(500),
                ..w1_base
            })
            .expect("W1 loo_53 -p"),
            36,
        );
        assert!(
            !is_monotonic_positive_start(&w1_loo53_rows),
            "W1 without_switch(52) (Switch 53 disabled while Switch 35 stays active) must revert N13532 -p .var to non-monotonic Start"
        );

        // Somatic RefSiteMode (`CompactOut` + `KeepWhere` + `hydrate_compact_ref_site` +
        // `combine_analysis` `DropAll`) E2E equivalence against `KeepAll` (`debug = true`):
        //   1. Pure ref-only tumor site right after a `p - 1` insertion (p = 250 after +GG at 249)
        //      + normal variant at p = 250, plus pure ref-only tumor site at q = 360 hydrated via
        //      `hydrate_compact_ref_site`.
        //   2. BAM1 sub-threshold allele (AF = 1/40 = 0.025 < freq = 0.05) + BAM2 germline/LOH call
        //      at r = 470.
        //   3. `combine_analysis` low-AF rescue (`combined AF = 5/120 <= freq = 0.05`) on `-12`
        //      deletion at d = 600 (3 explicit `25M12D25M` reads in tumor + 2 `25M6S` soft-clips
        //      in normal rescued as Germline).
        let mut lcg = 0x1234_5678u32;
        let ref_bytes: Vec<u8> = (0..1200)
            .map(|_| {
                lcg = lcg.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((lcg >> 24) & 3) as usize]
            })
            .collect();
        let ref_fa = dir.path().join("somatic_refmode.fa");
        fs::write(
            &ref_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_bytes).unwrap()),
        )
        .expect("write somatic_refmode.fa");
        fs::write(
            ref_fa.with_extension("fa.fai"),
            "chr1\t1200\t6\t1200\t1201\n",
        )
        .expect("write somatic_refmode.fa.fai");

        let slice_1b =
            |pos1: usize, len: usize| -> Vec<u8> { ref_bytes[pos1 - 1..pos1 - 1 + len].to_vec() };
        let alt_of = |pos1: usize| -> u8 {
            match ref_bytes[pos1 - 1] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            }
        };
        let mk_read = |name: String, start1: usize, ops: &[(usize, Kind)], seq: Vec<u8>| {
            let rl = seq.len();
            let cigar: Cigar = ops.iter().map(|&(l, k)| Op::new(k, l)).collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start1).unwrap())
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![40u8; rl].into())
                .build()
        };

        let mut t_recs = Vec::new();
        let mut n_recs = Vec::new();

        // Case 1a: p = 250 right after +GG insertion at 249 in tumor; normal SNV at 250
        for i in 0..4 {
            let mut seq = slice_1b(230, 20);
            seq.extend_from_slice(b"GG");
            seq.extend_from_slice(&slice_1b(250, 20));
            t_recs.push(mk_read(
                format!("t_ins249_{i}"),
                230,
                &[(20, Kind::Match), (2, Kind::Insertion), (20, Kind::Match)],
                seq,
            ));
        }
        for i in 0..6 {
            t_recs.push(mk_read(
                format!("t_ref250_{i}"),
                230,
                &[(40, Kind::Match)],
                slice_1b(230, 40),
            ));
        }
        for i in 0..6 {
            let mut seq = slice_1b(230, 40);
            seq[20] = alt_of(250);
            n_recs.push(mk_read(
                format!("n_snv250_{i}"),
                230,
                &[(40, Kind::Match)],
                seq,
            ));
        }
        for i in 0..4 {
            n_recs.push(mk_read(
                format!("n_ref250_{i}"),
                230,
                &[(40, Kind::Match)],
                slice_1b(230, 40),
            ));
        }

        // Case 1b: q = 360 pure ref-only tumor site (hydrated from CompactRefSite) + normal SNV
        for i in 0..10 {
            t_recs.push(mk_read(
                format!("t_ref360_{i}"),
                340,
                &[(40, Kind::Match)],
                slice_1b(340, 40),
            ));
        }
        for i in 0..6 {
            let mut seq = slice_1b(340, 40);
            seq[20] = alt_of(360);
            n_recs.push(mk_read(
                format!("n_snv360_{i}"),
                340,
                &[(40, Kind::Match)],
                seq,
            ));
        }
        for i in 0..4 {
            n_recs.push(mk_read(
                format!("n_ref360_{i}"),
                340,
                &[(40, Kind::Match)],
                slice_1b(340, 40),
            ));
        }

        // Case 2: r = 470 sub-threshold tumor allele (1/40 = 0.025 < freq 0.05) + normal SNV (10/20)
        {
            let mut seq = slice_1b(450, 40);
            seq[20] = alt_of(470);
            t_recs.push(mk_read(
                "t_sub470".to_string(),
                450,
                &[(40, Kind::Match)],
                seq,
            ));
        }
        for i in 0..39 {
            t_recs.push(mk_read(
                format!("t_ref470_{i}"),
                450,
                &[(40, Kind::Match)],
                slice_1b(450, 40),
            ));
        }
        for i in 0..10 {
            let mut seq = slice_1b(450, 40);
            seq[20] = alt_of(470);
            n_recs.push(mk_read(
                format!("n_snv470_{i}"),
                450,
                &[(40, Kind::Match)],
                seq,
            ));
        }
        for i in 0..10 {
            n_recs.push(mk_read(
                format!("n_ref470_{i}"),
                450,
                &[(40, Kind::Match)],
                slice_1b(450, 40),
            ));
        }

        // Case 3: d = 600 12-bp deletion rescued via combine_analysis with combined AF = 5/120 <= 0.05
        for i in 0..3 {
            let mut seq = slice_1b(575, 25);
            seq.extend_from_slice(&slice_1b(612, 25));
            t_recs.push(mk_read(
                format!("t_del600_{i}"),
                575,
                &[(25, Kind::Match), (12, Kind::Deletion), (25, Kind::Match)],
                seq,
            ));
        }
        for i in 0..17 {
            t_recs.push(mk_read(
                format!("t_ref600_{i}"),
                575,
                &[(50, Kind::Match)],
                slice_1b(575, 50),
            ));
        }
        for i in 0..2 {
            let mut seq = slice_1b(575, 25);
            seq.extend_from_slice(&slice_1b(612, 6));
            n_recs.push(mk_read(
                format!("n_sc600_{i}"),
                575,
                &[(25, Kind::Match), (6, Kind::SoftClip)],
                seq,
            ));
        }
        for i in 0..98 {
            n_recs.push(mk_read(
                format!("n_ref600_{i}"),
                575,
                &[(50, Kind::Match)],
                slice_1b(575, 50),
            ));
        }

        t_recs.sort_by_key(|r| r.alignment_start());
        n_recs.sort_by_key(|r| r.alignment_start());
        let t_bam = dir.path().join("refmode_tumor.bam");
        let n_bam = dir.path().join("refmode_normal.bam");
        indexed_bam(&t_bam, "chr1", 1200, &t_recs).expect("write refmode_tumor.bam");
        indexed_bam(&n_bam, "chr1", 1200, &n_recs).expect("write refmode_normal.bam");

        let refmode_cfg = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: format!("{}|{}", t_bam.display(), n_bam.display()),
            sample: "TUMOR|NORMAL".to_string(),
            region: Some("chr1:200-700".to_string()),
            freq: 0.05,
            af_threshold: 0.05,
            min_reads: 2,
            threads: 1,
            ..Config::default()
        };
        let mut keepall_cfg = refmode_cfg.clone();
        keepall_cfg.debug = true;

        let refmode_vcf = run_core_vcf(&refmode_cfg).expect("somatic RefSiteMode vcf");
        let keepall_vcf = run_core_vcf(&keepall_cfg).expect("somatic KeepAll debug vcf");
        assert_eq!(
            refmode_vcf, keepall_vcf,
            "somatic RefSiteMode VCF must match KeepAll (debug=true) byte-for-byte"
        );

        let refmode_var = run_core_var(&refmode_cfg).expect("somatic RefSiteMode var");
        let keepall_var_raw = run_core_var(&keepall_cfg).expect("somatic KeepAll debug var");
        let refmode_rows: Vec<String> = refmode_var
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(str::to_string)
            .collect();
        let keepall_rows_55: Vec<String> = keepall_var_raw
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| {
                let cols: Vec<&str> = l.split('\t').collect();
                assert_eq!(cols.len(), 56, "debug somatic .var row must emit 56 cols");
                cols[..55].join("\t")
            })
            .collect();
        assert_eq!(
            refmode_rows, keepall_rows_55,
            "somatic RefSiteMode .var 55-col table must match KeepAll (debug=true) identically"
        );
        assert!(
            refmode_rows.iter().any(|r| r.contains("\t250\t250\t")),
            "expected normal variant at p=250 right after p-1 insertion in somatic .var, got:\n{refmode_var}"
        );
        assert!(
            refmode_rows.iter().any(|r| r.contains("\t360\t360\t")),
            "expected hydrated CompactRefSite variant at q=360 in somatic .var, got:\n{refmode_var}"
        );
        assert!(
            refmode_rows
                .iter()
                .any(|r| r.contains("\t470\t470\t") && r.contains("\t40\t1\t")),
            "expected sub-threshold BAM1 allele (DP=40, VD=1) paired at r=470, got:\n{refmode_var}"
        );
        assert!(
            refmode_rows
                .iter()
                .any(|r| r.contains("\t599\t") && r.contains("\tGermline\t")),
            "expected combine_analysis low-AF deletion at 599..611 rescued as Germline, got:\n{refmode_var}"
        );
    }

    #[test]
    fn tiled_vs_untiled_sv_and_splice_conservation() {
        ensure_fastas_converted();
        let droot = data_root();

        // 1. Symbolic `<DEL>` and `<INV>` SV BAM fixtures: `tile_size = Some(200)` vs `None`
        let sv_cases = [
            (
                "VarDictJava/testdata/fastas/hg19.fa",
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr10.DELDiscReverse.bam",
                "chr10:89712340-89713976:testbed",
                "\t<DEL>\t",
            ),
            (
                "VarDictJava/testdata/fastas/hg19.fa",
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.INVSV.bam",
                "chr20:46842754-46845755:testbed",
                "\t<INV>\t",
            ),
            (
                "VarDictJava/testdata/fastas/hs38DH.fa",
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA12878.chrom20.INVSimpleSV.bam",
                "20:1961050-1961650:testbed",
                "\t<INV>\t",
            ),
        ];

        for (fa_rel, bam_rel, region, expected_sv_tag) in sv_cases {
            let bam = droot.join(bam_rel).to_string_lossy().into_owned();
            let untiled_cfg = Config {
                reference: droot.join(fa_rel).to_string_lossy().into_owned(),
                sample: extract_sample_name(&bam, None),
                bam,
                threads: 1,
                zero_based: true,
                zero_based_defined: true,
                region: Some(region.to_string()),
                freq: 0.001,
                af_threshold: 0.001,
                tile_size: None,
                ..Config::default()
            };
            let mut tiled_cfg = untiled_cfg.clone();
            tiled_cfg.tile_size = Some(200);
            tiled_cfg.threads = 4;

            let untiled_vcf = run_core_vcf(&untiled_cfg).expect("untiled SV VCF");
            let tiled_vcf = run_core_vcf(&tiled_cfg).expect("tiled (200bp) SV VCF");
            assert!(
                untiled_vcf.contains(expected_sv_tag),
                "expected symbolic SV {expected_sv_tag:?} in untiled VCF for {bam_rel}"
            );
            assert_eq!(
                tiled_vcf, untiled_vcf,
                "tiled (tile_size=Some(200)) SV VCF must match untiled None byte-for-byte on {bam_rel}"
            );

            let mut untiled_var =
                normalize_var_rows(&run_core_var(&untiled_cfg).expect("untiled SV .var"), 36);
            let mut tiled_var = normalize_var_rows(
                &run_core_var(&tiled_cfg).expect("tiled (200bp) SV .var"),
                36,
            );
            untiled_var.sort();
            tiled_var.sort();
            assert_eq!(
                tiled_var, untiled_var,
                "tiled (tile_size=Some(200)) SV .var row set must match untiled None on {bam_rel}"
            );
        }

        // 1b. Paired somatic seam-spanning 35-bp deletion (`chr1:756285` spanning `756317..756320`
        // across `tile_size = Some(200)`): verify `DP=15` conservation under both compat modes.
        let colo_pair = format!(
            "{}|{}",
            droot
                .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam")
                .display(),
            droot
                .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-19_S4-sort.bam")
                .display()
        );
        for compat in [
            vardictrust_core::config::COMPAT_VARDICTJAVA_1_8_3,
            vardictrust_core::config::COMPAT_OFF,
        ] {
            let colo_untiled_cfg = Config {
                reference: droot
                    .join("VarDictJava/testdata/fastas/hg19.fa")
                    .to_string_lossy()
                    .into_owned(),
                sample: "Colo829-18_S3-sort".to_string(),
                bam: colo_pair.clone(),
                threads: 1,
                region: Some("chr1:755917-756517".to_string()),
                freq: 0.01,
                af_threshold: 0.01,
                compat,
                tile_size: None,
                ..Config::default()
            };
            let mut colo_tiled_cfg = colo_untiled_cfg.clone();
            colo_tiled_cfg.tile_size = Some(200);
            colo_tiled_cfg.threads = 4;
            let colo_u_vcf = run_core_vcf(&colo_untiled_cfg).expect("Colo829 untiled VCF");
            let colo_t_vcf = run_core_vcf(&colo_tiled_cfg).expect("Colo829 tiled VCF");
            assert!(
                colo_u_vcf
                    .lines()
                    .any(|l| l.starts_with("chr1\t756320\t.\tG\tA\t") && l.contains(";DP=15;")),
                "expected DP=15 at chr1:756320 in Colo829 untiled VCF"
            );
            assert_eq!(colo_t_vcf, colo_u_vcf);
        }

        // 1c. Out-of-BED far breakpoint (`bp = 1961372 > orig_end = 1961350`) on
        // `NA12878.chrom20.INVSimpleSV.bam` (`-R 20:1961050-1961350:testbed`, `tile_size = Some(100)`
        // vs `None`): verify `ensure_split_tile_sv_pos_piled` does NOT hydrate `bp > orig_end`.
        let inv_oob_bam = droot
            .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA12878.chrom20.INVSimpleSV.bam")
            .to_string_lossy()
            .into_owned();
        for compat in [
            vardictrust_core::config::COMPAT_VARDICTJAVA_1_8_3,
            vardictrust_core::config::COMPAT_OFF,
        ] {
            let oob_untiled_cfg = Config {
                reference: droot
                    .join("VarDictJava/testdata/fastas/hs38DH.fa")
                    .to_string_lossy()
                    .into_owned(),
                sample: extract_sample_name(&inv_oob_bam, None),
                bam: inv_oob_bam.clone(),
                threads: 1,
                zero_based: true,
                zero_based_defined: true,
                region: Some("20:1961050-1961350:testbed".to_string()),
                freq: 0.001,
                af_threshold: 0.001,
                compat,
                tile_size: None,
                ..Config::default()
            };
            let mut oob_tiled_cfg = oob_untiled_cfg.clone();
            oob_tiled_cfg.tile_size = Some(100);
            oob_tiled_cfg.threads = 4;
            let oob_u_vcf = run_core_vcf(&oob_untiled_cfg).expect("out-of-BED INV untiled VCF");
            let oob_t_vcf = run_core_vcf(&oob_tiled_cfg).expect("out-of-BED INV tiled VCF");
            assert!(
                oob_u_vcf
                    .lines()
                    .any(|l| l.starts_with("20\t196117")
                        && l.contains(";DP=107;")
                        && l.contains(";SPLITREAD=2;")),
                "expected DP=107 (unhydrated out-of-BED bp=1961372) on INV in NA12878.chrom20.INVSimpleSV untiled VCF ({compat:?})"
            );
            assert_eq!(
                oob_t_vcf, oob_u_vcf,
                "out-of-BED bp > orig_end must NOT be hydrated on split tiles ({compat:?})"
            );
        }

        // 2. `-i` splice junction output: `tile_size = Some(200)` vs `None` byte-for-byte
        let splice_bam = droot
            .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Tcov_zero_SV_DEL_candidate3.bam")
            .to_string_lossy()
            .into_owned();
        let splice_untiled_cfg = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/hg38.fa")
                .to_string_lossy()
                .into_owned(),
            sample: extract_sample_name(&splice_bam, None),
            bam: splice_bam,
            threads: 1,
            zero_based: true,
            zero_based_defined: true,
            region: Some("chr8:90534611-90620070:testbed".to_string()),
            freq: 0.1,
            af_threshold: 0.1,
            splice: true,
            tile_size: None,
            ..Config::default()
        };
        let mut splice_tiled_cfg = splice_untiled_cfg.clone();
        splice_tiled_cfg.tile_size = Some(200);
        splice_tiled_cfg.threads = 4;

        let untiled_splice = run_core_var(&splice_untiled_cfg).expect("untiled -i splice");
        let tiled_splice = run_core_var(&splice_tiled_cfg).expect("tiled (200bp) -i splice");
        let splice_rows: Vec<&str> = untiled_splice
            .lines()
            .filter(|l| !l.trim().is_empty())
            .collect();
        assert_eq!(
            splice_rows.len(),
            16,
            "expected 16 splice junction rows on Tcov_zero_SV_DEL_candidate3.bam"
        );
        assert_eq!(
            tiled_splice, untiled_splice,
            "tiled (tile_size=Some(200)) -i splice output must match untiled None byte-for-byte"
        );
    }
}

// 8. mod parity_edge_cases (5 tests)
mod parity_edge_cases {
    use super::*;
    use noodles::sam::alignment::record::Flags;
    use vardictrust_core::variations::Variant;

    fn lcg_ref_bytes(len: usize) -> Vec<u8> {
        let mut s = 0x9E37_79B9_7F4A_7C15_u64;
        let bases = [b'A', b'C', b'G', b'T'];
        (0..len)
            .map(|_| {
                s = s
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                bases[((s >> 33) & 3) as usize]
            })
            .collect()
    }

    fn write_custom_ref(dir: &TempDir, tag: &str, name: &str, seq: &[u8]) -> std::path::PathBuf {
        let fa = dir.path().join(format!("{tag}.fa"));
        let mut content = Vec::with_capacity(name.len() + seq.len() + 4);
        content.push(b'>');
        content.extend_from_slice(name.as_bytes());
        content.push(b'\n');
        content.extend_from_slice(seq);
        content.push(b'\n');
        fs::write(&fa, &content).expect("write custom fasta");
        let len = seq.len();
        fs::write(
            fa.with_extension("fa.fai"),
            format!("{name}\t{len}\t{}\t{len}\t{}\n", name.len() + 2, len + 1),
        )
        .expect("write custom fai");
        fa
    }

    fn alt_base(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    fn mk_rec(
        name: &str,
        flags: Flags,
        pos_1b: usize,
        ops: &[(usize, Kind)],
        seq: Vec<u8>,
        qual: Vec<u8>,
        mate: Option<(usize, i32)>,
    ) -> RecordBuf {
        let cigar: Cigar = ops.iter().map(|&(l, k)| Op::new(k, l)).collect();
        let (mate_pos_1b, tlen) = mate.map_or((None, 0), |(mp, tl)| (Some(mp), tl));
        let mut b = RecordBuf::builder()
            .set_name(name)
            .set_flags(flags)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(pos_1b).expect("pos"))
            .set_mapping_quality(noodles::sam::alignment::record::MappingQuality::new(60).unwrap())
            .set_cigar(cigar)
            .set_sequence(seq.into())
            .set_quality_scores(qual.into())
            .set_template_length(tlen);
        if let Some(mp) = mate_pos_1b {
            b = b
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(Position::try_from(mp).expect("mate pos"));
        }
        b.build()
    }

    #[test]
    fn gap1_split_tile_multi_bam_active_limit_and_tail_validation() {
        let dir = tempfile::tempdir().expect("tempdir");
        let ref_len = 605_000usize;
        let ref_seq = lcg_ref_bytes(ref_len);
        let ref_fa = write_custom_ref(&dir, "gap1_ref", "chr1", &ref_seq);

        let slice_1b = |pos_1b: usize, len: usize| ref_seq[pos_1b - 1..pos_1b - 1 + len].to_vec();
        let snv_at = |read_pos_1b: usize, len: usize, var_pos_1b: usize| {
            let mut s = slice_1b(read_pos_1b, len);
            let off = var_pos_1b - read_pos_1b;
            s[off] = alt_base(s[off]);
            s
        };

        // --- (A) Simple mode `b1:b2:b3` over 600 kbp (6 tiles of 100 kbp, 3 prescan bands):
        // b2 has 0 reads in Tile 0 (1..=100_000) and passing reads in Tile 3 (320_000);
        // b3 has SNV reads in Tile 0 (pos = 200, var at 225).
        let b1 = dir.path().join("g1_b1.bam");
        let b2 = dir.path().join("g1_b2.bam");
        let b3 = dir.path().join("g1_b3.bam");
        let b2_empty = dir.path().join("g1_b2_empty.bam");
        let b4_unindexed = dir.path().join("g1_b4_no_bai.bam");

        indexed_bam(
            &b1,
            "chr1",
            ref_len,
            &[
                mk_rec(
                    "b1_t0_1",
                    Flags::empty(),
                    200,
                    &[(50, Kind::Match)],
                    slice_1b(200, 50),
                    vec![40; 50],
                    None,
                ),
                mk_rec(
                    "b1_t3_1",
                    Flags::empty(),
                    320_000,
                    &[(50, Kind::Match)],
                    slice_1b(320_000, 50),
                    vec![40; 50],
                    None,
                ),
            ],
        )
        .expect("b1");

        indexed_bam(
            &b2,
            "chr1",
            ref_len,
            &[mk_rec(
                "b2_t3_only",
                Flags::empty(),
                320_100,
                &[(50, Kind::Match)],
                slice_1b(320_100, 50),
                vec![40; 50],
                None,
            )],
        )
        .expect("b2");

        indexed_bam(
            &b3,
            "chr1",
            ref_len,
            &[
                mk_rec(
                    "b3_t0_v1",
                    Flags::empty(),
                    200,
                    &[(50, Kind::Match)],
                    snv_at(200, 50, 225),
                    vec![38; 50],
                    None,
                ),
                mk_rec(
                    "b3_t0_v2",
                    Flags::REVERSE_COMPLEMENTED,
                    202,
                    &[(50, Kind::Match)],
                    snv_at(202, 50, 225),
                    vec![41; 50],
                    None,
                ),
                mk_rec(
                    "b3_t0_v3",
                    Flags::empty(),
                    204,
                    &[(50, Kind::Match)],
                    snv_at(204, 50, 225),
                    vec![39; 50],
                    None,
                ),
            ],
        )
        .expect("b3");

        indexed_bam(&b2_empty, "chr1", ref_len, &[]).expect("b2_empty");
        indexed_bam(&b4_unindexed, "chr1", ref_len, &[]).expect("b4_unindexed");
        fs::remove_file(b4_unindexed.with_extension("bam.bai")).expect("remove b4 bai");

        let simple_untiled = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: format!("{}:{}:{}", b1.display(), b2.display(), b3.display()),
            sample: "G1".to_string(),
            region: Some("chr1:1-600000".to_string()),
            threads: 1,
            tile_size: None,
            ..Config::default()
        };
        let expected_simple_vcf = run_core_vcf(&simple_untiled).expect("untiled simple vcf");
        let expected_simple_var = run_core_var(&simple_untiled).expect("untiled simple var");
        assert!(
            expected_simple_vcf.contains("chr1\t225\t"),
            "untiled b1:b2:b3 must retain b3 SNV at pos 225, got:\n{expected_simple_vcf}"
        );

        for threads in [1usize, 4] {
            let mut tiled_cfg = simple_untiled.clone();
            tiled_cfg.tile_size = Some(100_000);
            tiled_cfg.threads = threads;
            let mut vcf_buf = Vec::new();
            vardictrust_core::run_with_writer(&tiled_cfg, &mut vcf_buf).expect("tiled simple vcf");
            assert_eq!(
                String::from_utf8(vcf_buf).unwrap(),
                expected_simple_vcf,
                "tiled simple b1:b2:b3 (threads={threads}) must match untiled VCF"
            );
            let mut var_cfg = tiled_cfg.clone();
            var_cfg.emit_intermediate = true;
            let mut var_buf = Vec::new();
            vardictrust_core::run_with_writer(&var_cfg, &mut var_buf).expect("tiled simple var");
            assert_eq!(
                String::from_utf8(var_buf).unwrap(),
                expected_simple_var,
                "tiled simple b1:b2:b3 (threads={threads}) must match untiled .var"
            );
        }

        // When b2 is empty across the ENTIRE parent region (`b1:b2_empty:b3`), active_bam_limit == 2
        // stops before b3 on both untiled and tiled runs.
        let mut stopped_untiled = simple_untiled.clone();
        stopped_untiled.bam = format!("{}:{}:{}", b1.display(), b2_empty.display(), b3.display());
        let stopped_vcf = run_core_vcf(&stopped_untiled).expect("stopped untiled");
        assert!(
            extract_variants(&stopped_vcf).is_empty(),
            "empty b2 across parent region must stop before b3"
        );
        for threads in [1usize, 4] {
            let mut stopped_tiled = stopped_untiled.clone();
            stopped_tiled.tile_size = Some(100_000);
            stopped_tiled.threads = threads;
            let mut out = Vec::new();
            vardictrust_core::run_with_writer(&stopped_tiled, &mut out).expect("stopped tiled");
            assert_eq!(String::from_utf8(out).unwrap(), stopped_vcf);
        }

        // --- (B) AR-9: Trailing `b4` (`idx = 3 >= limit = 2`) with missing `.bai` still fails fast (#187)
        let mut missing_bai_cfg = stopped_untiled.clone();
        missing_bai_cfg.bam = format!(
            "{}:{}:{}:{}",
            b1.display(),
            b2_empty.display(),
            b3.display(),
            b4_unindexed.display()
        );
        missing_bai_cfg.tile_size = Some(100_000);
        missing_bai_cfg.threads = 2;
        let mut err_buf = Vec::new();
        assert!(
            vardictrust_core::run_with_writer(&missing_bai_cfg, &mut err_buf).is_err(),
            "trailing unindexed BAM beyond active_bam_limit must still fail fast (#187)"
        );

        // AR-9: Out-of-region SV & large-indel `partial_pipeline` still inspect full `bam_paths`
        // (`idx >= active_bam_limit`): region `chr1:1-2100` (`tile_size = Some(1000)`),
        // `sv_b1` has forward discordant+5'-matched split reads at pos 500 -> mate window ~10001
        // (outside loaded reference!) AND a 5'-clipped 400 bp `realignlgdel` anchor at pos 2020 -> 2470,
        // `sv_b2` has 0 reads in 1..=2100 (`active_bam_limit = 2`) and ref reads at 2480 & 10030,
        // `sv_b3` (`idx = 2 >= 2`) has 0 reads in 1..=2100 and reverse mate/3'-clip reads at 2470 & 10001!
        let sv_b1 = dir.path().join("g1_sv_b1.bam");
        let sv_b2 = dir.path().join("g1_sv_b2.bam");
        let sv_b3 = dir.path().join("g1_sv_b3.bam");
        let mut sv_b1_recs = Vec::new();
        for i in 0..4usize {
            let mut seq = slice_1b(500 + i, 50 - i);
            seq.extend_from_slice(&slice_1b(10_001, 20));
            sv_b1_recs.push(mk_rec(
                &format!("sv_f_{i}"),
                Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                500 + i,
                &[(50 - i, Kind::Match), (20, Kind::SoftClip)],
                seq,
                vec![40; 70 - i],
                Some((10_001, 9551 - i as i32)),
            ));
        }
        for i in 0..3usize {
            let mut seq = slice_1b(2020 + i, 50 - i);
            seq.extend_from_slice(&slice_1b(2470, 20));
            sv_b1_recs.push(mk_rec(
                &format!("lgdel_5p_{i}"),
                Flags::empty(),
                2020 + i,
                &[(50 - i, Kind::Match), (20, Kind::SoftClip)],
                seq,
                vec![40; 70 - i],
                None,
            ));
        }
        sv_b1_recs.sort_by_key(|r| r.alignment_start());
        indexed_bam(&sv_b1, "chr1", ref_len, &sv_b1_recs).expect("sv_b1");
        indexed_bam(
            &sv_b2,
            "chr1",
            ref_len,
            &[
                mk_rec(
                    "sv_b2_lgdel_ref",
                    Flags::empty(),
                    2480,
                    &[(50, Kind::Match)],
                    slice_1b(2480, 50),
                    vec![40; 50],
                    None,
                ),
                mk_rec(
                    "sv_b2_mate_ref",
                    Flags::empty(),
                    10_030,
                    &[(50, Kind::Match)],
                    slice_1b(10_030, 50),
                    vec![40; 50],
                    None,
                ),
            ],
        )
        .expect("sv_b2");
        let mut sv_b3_recs = Vec::new();
        for i in 0..3usize {
            let mut seq = slice_1b(2050, 20);
            seq.extend_from_slice(&slice_1b(2470, 50));
            sv_b3_recs.push(mk_rec(
                &format!("lgdel_3p_{i}"),
                Flags::REVERSE_COMPLEMENTED,
                2470,
                &[(20, Kind::SoftClip), (50, Kind::Match)],
                seq,
                vec![40; 70],
                None,
            ));
        }
        for i in 0..4usize {
            let mut seq = slice_1b(530, 20);
            seq.extend_from_slice(&slice_1b(10_001, 50));
            sv_b3_recs.push(mk_rec(
                &format!("sv_r_{i}"),
                Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED | Flags::REVERSE_COMPLEMENTED,
                10_001,
                &[(20, Kind::SoftClip), (50, Kind::Match)],
                seq,
                vec![40; 70],
                Some((500 + i, -(9551 - i as i32))),
            ));
        }
        sv_b3_recs.sort_by_key(|r| r.alignment_start());
        indexed_bam(&sv_b3, "chr1", ref_len, &sv_b3_recs).expect("sv_b3");

        let sv_untiled_cfg = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: format!(
                "{}:{}:{}",
                sv_b1.display(),
                sv_b2.display(),
                sv_b3.display()
            ),
            sample: "G1SV".to_string(),
            region: Some("chr1:1-2100".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            threads: 1,
            tile_size: None,
            ..Config::default()
        };
        let sv_untiled_vcf = run_core_vcf(&sv_untiled_cfg).expect("sv untiled vcf");
        let mut sv_without_b3_cfg = sv_untiled_cfg.clone();
        sv_without_b3_cfg.bam = format!("{}:{}", sv_b1.display(), sv_b2.display());
        let sv_without_b3_vcf = run_core_vcf(&sv_without_b3_cfg).expect("sv without b3 vcf");
        assert_ne!(
            sv_untiled_vcf, sv_without_b3_vcf,
            "sv_b3 out-of-region reads at 2470 & 10001 must alter SV/indel calls vs b1:b2 alone"
        );
        let mut sv_tiled_cfg = sv_untiled_cfg.clone();
        sv_tiled_cfg.tile_size = Some(1_000);
        sv_tiled_cfg.threads = 2;
        let mut sv_tiled_buf = Vec::new();
        vardictrust_core::run_with_writer(&sv_tiled_cfg, &mut sv_tiled_buf).expect("sv tiled vcf");
        assert_eq!(
            String::from_utf8(sv_tiled_buf).unwrap(),
            sv_untiled_vcf,
            "tiled SV & realign_indels partial_pipeline must still inspect full bam_paths beyond active_bam_limit"
        );

        // --- (C) Somatic mode (`bam1 = t1:t2:t3`, `bam2 = n1:n2:n3`) across 600 kbp:
        // Both t2 and n2 have 0 reads in Tile 0 and passing reads in Tile 3;
        // t3 has tumor SNV reads at pos 225 in Tile 0, and n3 has normal SNV reads at pos 225
        // (turning Status into Germline and increasing normal DP!).
        let n1 = dir.path().join("g1_n1.bam");
        let n2 = dir.path().join("g1_n2.bam");
        let n3 = dir.path().join("g1_n3.bam");
        fs::copy(&b1, &n1).unwrap();
        fs::copy(b1.with_extension("bam.bai"), n1.with_extension("bam.bai")).unwrap();
        fs::copy(&b2, &n2).unwrap();
        fs::copy(b2.with_extension("bam.bai"), n2.with_extension("bam.bai")).unwrap();
        fs::copy(&b3, &n3).unwrap();
        fs::copy(b3.with_extension("bam.bai"), n3.with_extension("bam.bai")).unwrap();

        let som_untiled = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: format!(
                "{}:{}:{}|{}:{}:{}",
                b1.display(),
                b2.display(),
                b3.display(),
                n1.display(),
                n2.display(),
                n3.display()
            ),
            sample: "TUM|NRM".to_string(),
            region: Some("chr1:1-600000".to_string()),
            threads: 1,
            tile_size: None,
            ..Config::default()
        };
        let expected_som_vcf = run_core_vcf(&som_untiled).expect("untiled somatic vcf");
        let expected_som_var = run_core_var(&som_untiled).expect("untiled somatic var");
        assert!(
            expected_som_vcf.contains("chr1\t225\t") && expected_som_vcf.contains("STATUS=Germline;"),
            "untiled somatic t1:t2:t3|n1:n2:n3 must retain both t3 and n3 at pos 225 as Germline, got:\n{expected_som_vcf}"
        );
        for threads in [1usize, 4] {
            let mut som_tiled = som_untiled.clone();
            som_tiled.tile_size = Some(100_000);
            som_tiled.threads = threads;
            let mut vcf_buf = Vec::new();
            vardictrust_core::run_with_writer(&som_tiled, &mut vcf_buf).expect("tiled somatic vcf");
            assert_eq!(
                String::from_utf8(vcf_buf).unwrap(),
                expected_som_vcf,
                "tiled somatic t1:t2:t3|n1:n2:n3 (threads={threads}) must match untiled VCF"
            );
            let mut var_cfg = som_tiled.clone();
            var_cfg.emit_intermediate = true;
            let mut var_buf = Vec::new();
            vardictrust_core::run_with_writer(&var_cfg, &mut var_buf).expect("tiled somatic var");
            assert_eq!(
                String::from_utf8(var_buf).unwrap(),
                expected_som_var,
                "tiled somatic t1:t2:t3|n1:n2:n3 (threads={threads}) must match untiled .var"
            );
        }
    }

    #[test]
    fn gap2_amplicon_bam_feed_uses_region_bounds_without_halo() {
        let dir = tempfile::tempdir().expect("tempdir");
        let ref_len = 2_000usize;
        let ref_seq = lcg_ref_bytes(ref_len);
        let ref_fa = write_custom_ref(&dir, "gap2_ref", "chr1", &ref_seq);
        let slice_1b = |pos_1b: usize, len: usize| ref_seq[pos_1b - 1..pos_1b - 1 + len].to_vec();
        let snv_at = |read_pos_1b: usize, len: usize, var_pos_1b: usize| {
            let mut s = slice_1b(read_pos_1b, len);
            let off = var_pos_1b - read_pos_1b;
            s[off] = alt_base(s[off]);
            s
        };

        // 8-column 0-based amplicon BED -> 1-based [600, 700], insert [600, 700]
        let amp_bed = dir.path().join("gap2_amp.bed");
        fs::write(&amp_bed, "chr1\t599\t700\tAMP1\t0\t+\t599\t700\n").expect("write amp bed");

        // (A) Multi-BAM `-a` (`b1:b2:b3`): `b2` has a read ONLY in `[region.start - 500, region.start - 1]`
        // (`200..=249`) and 0 reads overlapping `[600, 700]`, so `SamView.java:20-21` stops before `b3`.
        let b1 = dir.path().join("g2_b1.bam");
        let b2_halo = dir.path().join("g2_b2_halo.bam");
        let b3_snv = dir.path().join("g2_b3_snv.bam");

        indexed_bam(
            &b1,
            "chr1",
            ref_len,
            &[
                mk_rec(
                    "a_ref_1",
                    Flags::empty(),
                    600,
                    &[(101, Kind::Match)],
                    slice_1b(600, 101),
                    vec![40; 101],
                    None,
                ),
                mk_rec(
                    "a_ref_2",
                    Flags::REVERSE_COMPLEMENTED,
                    600,
                    &[(101, Kind::Match)],
                    slice_1b(600, 101),
                    vec![40; 101],
                    None,
                ),
            ],
        )
        .expect("g2_b1");

        indexed_bam(
            &b2_halo,
            "chr1",
            ref_len,
            &[mk_rec(
                "b2_upstream_halo_only",
                Flags::empty(),
                200,
                &[(50, Kind::Match)],
                slice_1b(200, 50),
                vec![40; 50],
                None,
            )],
        )
        .expect("g2_b2_halo");

        indexed_bam(
            &b3_snv,
            "chr1",
            ref_len,
            &[
                mk_rec(
                    "b3_amp_v1",
                    Flags::empty(),
                    600,
                    &[(101, Kind::Match)],
                    snv_at(600, 101, 630),
                    vec![39; 101],
                    None,
                ),
                mk_rec(
                    "b3_amp_v2",
                    Flags::REVERSE_COMPLEMENTED,
                    601,
                    &[(100, Kind::Match)],
                    snv_at(601, 100, 630),
                    vec![41; 100],
                    None,
                ),
                mk_rec(
                    "b3_amp_v3",
                    Flags::empty(),
                    602,
                    &[(99, Kind::Match)],
                    snv_at(602, 99, 630),
                    vec![40; 99],
                    None,
                ),
            ],
        )
        .expect("g2_b3_snv");

        let amp_multi_cfg = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: format!(
                "{}:{}:{}",
                b1.display(),
                b2_halo.display(),
                b3_snv.display()
            ),
            sample: "AMP_MULTI".to_string(),
            bed: Some(amp_bed.to_string_lossy().into_owned()),
            amplicon: Some("10:0.95".to_string()),
            zero_based: true,
            zero_based_defined: true,
            freq: 0.01,
            af_threshold: 0.01,
            threads: 1,
            ..Config::default()
        };
        let multi_vcf = run_core_vcf(&amp_multi_cfg).expect("amplicon multi-bam vcf");
        assert!(
            extract_variants(&multi_vcf).is_empty(),
            "amplicon b2 with reads only in upstream 500bp halo must stop before b3 (SamView.java:20-21), got:\n{multi_vcf}"
        );

        // (B) `-a -t` (`dedup`): an SE upstream-halo read at `pos = 595` (`3M`, `595..=597` < `600`)
        // must NOT enter `SamView.queryOverlapping(chr, 600, 700)` and must NOT deduplicate a valid
        // amplicon read starting at `pos = 595` (`106M`, `595..=700`, overlap 101/106 = 0.9528 >= 0.95)!
        let b_dedup = dir.path().join("g2_dedup.bam");
        indexed_bam(
            &b_dedup,
            "chr1",
            ref_len,
            &[
                mk_rec(
                    "halo_short_non_ov",
                    Flags::empty(),
                    595,
                    &[(3, Kind::Match)],
                    slice_1b(595, 3),
                    vec![40; 3],
                    None,
                ),
                mk_rec(
                    "amp_snv_pos595",
                    Flags::empty(),
                    595,
                    &[(106, Kind::Match)],
                    snv_at(595, 106, 630),
                    vec![39; 106],
                    None,
                ),
                mk_rec(
                    "amp_snv_pos596",
                    Flags::REVERSE_COMPLEMENTED,
                    596,
                    &[(105, Kind::Match)],
                    snv_at(596, 105, 630),
                    vec![41; 105],
                    None,
                ),
                mk_rec(
                    "amp_ref_pos600",
                    Flags::empty(),
                    600,
                    &[(101, Kind::Match)],
                    slice_1b(600, 101),
                    vec![40; 101],
                    None,
                ),
            ],
        )
        .expect("g2_dedup");

        let mut amp_dedup_cfg = amp_multi_cfg.clone();
        amp_dedup_cfg.bam = b_dedup.to_string_lossy().into_owned();
        amp_dedup_cfg.dedup = true;
        amp_dedup_cfg.min_reads = 2;
        let dedup_vcf = run_core_vcf(&amp_dedup_cfg).expect("amplicon -t vcf");
        let dedup_vars = extract_variants(&dedup_vcf);
        assert_eq!(
            dedup_vars.len(),
            1,
            "upstream non-overlapping read 595..=597 must not -t dedup amplicon read at pos=595, got:\n{dedup_vcf}"
        );
        assert!(dedup_vars[0].starts_with("chr1\t630\t"));
    }

    #[test]
    fn gap3_crispr_filter_counts_eqx_cigar_ops() {
        let dir = tempfile::tempdir().expect("tempdir");
        let ref_fa = write_ref(&dir, "chr1", 400, true);
        let mut seq_125 = vec![b'A'; 150];
        seq_125[75] = b'C'; // 1-based pos 200
        let mut seq_126 = vec![b'A'; 150];
        seq_126[74] = b'C'; // 1-based pos 200

        let eqx_bam = dir.path().join("gap3_eqx.bam");
        indexed_bam(
            &eqx_bam,
            "chr1",
            400,
            &[
                // Boundary read at pos = 75: 75 + 150 - 200 = 25 (NOT > 25 -> must be skipped!)
                mk_rec(
                    "eqx_skip_75",
                    Flags::empty(),
                    75,
                    &[
                        (125, Kind::SequenceMatch),
                        (1, Kind::SequenceMismatch),
                        (24, Kind::SequenceMatch),
                    ],
                    {
                        let mut s = vec![b'A'; 150];
                        s[125] = b'G';
                        s
                    },
                    vec![40; 150],
                    None,
                ),
                // Target read 1 at pos = 125: 75=1X74= -> rlen3 = 150, 200-125=75>25 && 125+150-200=75>25
                mk_rec(
                    "eqx_keep_125",
                    Flags::empty(),
                    125,
                    &[
                        (75, Kind::SequenceMatch),
                        (1, Kind::SequenceMismatch),
                        (74, Kind::SequenceMatch),
                    ],
                    seq_125,
                    vec![38; 150],
                    None,
                ),
                // Target read 2 at pos = 126: 74=1X75= -> rlen3 = 150, 200-126=74>25 && 126+150-200=76>25
                mk_rec(
                    "eqx_keep_126",
                    Flags::REVERSE_COMPLEMENTED,
                    126,
                    &[
                        (74, Kind::SequenceMatch),
                        (1, Kind::SequenceMismatch),
                        (75, Kind::SequenceMatch),
                    ],
                    seq_126,
                    vec![41; 150],
                    None,
                ),
            ],
        )
        .expect("gap3_eqx.bam");

        for realign in [0, 1] {
            let cfg = Config {
                reference: ref_fa.to_string_lossy().into_owned(),
                bam: eqx_bam.to_string_lossy().into_owned(),
                sample: "CRISPR_EQX".to_string(),
                region: Some("chr1:100-300".to_string()),
                crispr_cutting_site: Some(200),
                crispr_flanking_size: Some(25),
                realign,
                read_pos: -100.0,
                min_reads: 2,
                freq: 0.01,
                af_threshold: 0.01,
                threads: 1,
                ..Config::default()
            };
            let var_out = run_core_var(&cfg).expect("crispr =/X .var");
            let rows = normalize_var_rows(&var_out, 37); // 36 + 1 CRISPR column
            assert_eq!(
                rows.len(),
                1,
                "CRISPR -J 200 -j 25 -k {realign} must retain 75=1X74= variant at pos 200 and skip pos 75, got:\n{var_out}"
            );
            assert!(
                rows[0].contains("\tchr1\t200\t200\tA\tC\t"),
                "expected SNV A->C at pos 200 under -k {realign}, got: {}",
                rows[0]
            );
        }
    }

    #[test]
    fn gap4_tiled_splice_prescan_halo_max_rl_and_boundary_dedup() {
        let dir = tempfile::tempdir().expect("tempdir");
        let ref_len = 265_000usize;
        let ref_seq = lcg_ref_bytes(ref_len);
        let ref_fa = write_custom_ref(&dir, "gap4_ref", "chr1", &ref_seq);
        let slice_1b = |pos_1b: usize, len: usize| ref_seq[pos_1b - 1..pos_1b - 1 + len].to_vec();

        let rc12 = |pos_1b: usize| -> Vec<u8> {
            let mut v = slice_1b(pos_1b, 12);
            vardictrust_core::util::reverse_complement(&mut v);
            v
        };

        // Region `chr1:1001-261000`, `tile_size = Some(1000)` (260 tiles, 2 `250 kbp` prescan bands!):
        // Tile 0: start=1001..=2000 (halo 1001..=2500)
        // Tile 1: start=2001..=3000 (halo 1501..=3500)
        let mut recs = Vec::new();

        // 1. Seed initial `max_read_length = 150` at pos = 1100 in Tile 0.
        recs.push(mk_rec(
            "t0_seed_150m",
            Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED,
            1100,
            &[(150, Kind::Match)],
            slice_1b(1100, 150),
            vec![40; 150],
            Some((20, 150)),
        ));

        // 2. Boundary `-i -t` (`dedup`) test at `pos = 1400 < tile1.halo_start (1501)`:
        //    - `early_non_ov`: SE read at pos = 1400, 50M (`1400..=1449`, ends < 1501!)
        //    - `spliced_dup`: SE read at pos = 1400, 40M600N40M200N40M (M=120 <= 150; introns `1439-2039` in Tile 0
        //      and `2079-2279` owned by Tile 1!)
        //    - `spliced_unique`: SE read at pos = 1405, 35M600N40M200N40M (M=115 <= 150; introns `1439-2039` and `2079-2279`, count = 1!)
        recs.push(mk_rec(
            "early_non_ov_1400",
            Flags::empty(),
            1400,
            &[(50, Kind::Match)],
            slice_1b(1400, 50),
            vec![40; 50],
            None,
        ));
        {
            let mut seq = slice_1b(1400, 40);
            seq.extend_from_slice(&slice_1b(2040, 40));
            seq.extend_from_slice(&slice_1b(2280, 40));
            recs.push(mk_rec(
                "spliced_dup_1400",
                Flags::empty(),
                1400,
                &[
                    (40, Kind::Match),
                    (600, Kind::Skip),
                    (40, Kind::Match),
                    (200, Kind::Skip),
                    (40, Kind::Match),
                ],
                seq,
                vec![40; 120],
                None,
            ));
        }
        {
            let mut seq = slice_1b(1405, 35);
            seq.extend_from_slice(&slice_1b(2040, 40));
            seq.extend_from_slice(&slice_1b(2280, 40));
            recs.push(mk_rec(
                "spliced_unique_1405",
                Flags::empty(),
                1405,
                &[
                    (35, Kind::Match),
                    (600, Kind::Skip),
                    (40, Kind::Match),
                    (200, Kind::Skip),
                    (40, Kind::Match),
                ],
                seq,
                vec![40; 115],
                None,
            ));
        }

        // 3. AR-2 halo `MaxRlStep` alignment test at `pos = 1600` inside `[tile1.halo_start (1501), tile1.start (2001))`:
        //    All three reads are paired with distinct mapped `PNEXT >= 10` so `-t` keeps all three:
        //    - Read 0 (`pos = 1600`, `50M`, `read_end = 1650`): overlaps halo `1501..=3500`, NOT core `2001..=3000`.
        //    - Read 1 (`pos = 1600`, `12S40M400N40M300N40M12S`, `[MIS] = 144 <= 150`, `read_end = 2420`,
        //      introns `1639-2039` and `2079-2379` owned by Tile 1):
        //      5' `12S` is RC of unique 12-mer at `ref_pos = 2000` (`|1600 - 2000| = 400`).
        //      Before Read 2, `max_read_length == 150` (`2 * 150 = 300 <= 400`), so `is_chimeric_seed_hit` is FALSE
        //      and `12S...12S` drops Read 1! (If Read 2's `new_max = 300` step misfires early because `eff_start`
        //      used `2001` instead of `1501`, `2 * 300 = 600 > 400` strips 5' `12S` and emits phantom `2079-2379`!)
        //    - Read 2 (`pos = 1600`, `300M`, `read_end = 1900`): overlaps halo `1501..=3500`, NOT core `2001..=3000`,
        //      raising `max_read_length` to `300` AFTER Read 1!
        recs.push(mk_rec(
            "halo_r0_50m",
            Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED,
            1600,
            &[(50, Kind::Match)],
            slice_1b(1600, 50),
            vec![40; 50],
            Some((25, 50)),
        ));
        {
            let mut seq = rc12(2000);
            seq.extend_from_slice(&slice_1b(1600, 40));
            seq.extend_from_slice(&slice_1b(2040, 40));
            seq.extend_from_slice(&slice_1b(2380, 40));
            seq.extend_from_slice(b"AAAAAAAAAAAA");
            recs.push(mk_rec(
                "halo_r1_chimeric_12s_12s",
                Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED,
                1600,
                &[
                    (12, Kind::SoftClip),
                    (40, Kind::Match),
                    (400, Kind::Skip),
                    (40, Kind::Match),
                    (300, Kind::Skip),
                    (40, Kind::Match),
                    (12, Kind::SoftClip),
                ],
                seq,
                vec![40; 144],
                Some((35, 820)),
            ));
        }
        recs.push(mk_rec(
            "halo_r2_300m",
            Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED,
            1600,
            &[(300, Kind::Match)],
            slice_1b(1600, 300),
            vec![40; 300],
            Some((45, 300)),
        ));

        recs.sort_by_key(|r| r.alignment_start());
        let splice_bam = dir.path().join("gap4_splice.bam");
        indexed_bam(&splice_bam, "chr1", ref_len, &recs).expect("gap4_splice.bam");

        // Decoy normal BAM for `-b "t|n" -i` routing test (`VarDictLauncher.java:54-55` -> `bam1` only).
        let decoy_normal = dir.path().join("gap4_normal_decoy.bam");
        {
            let mut dseq = slice_1b(2500, 50);
            dseq.extend_from_slice(&slice_1b(2700, 50));
            indexed_bam(
                &decoy_normal,
                "chr1",
                ref_len,
                &[mk_rec(
                    "decoy_intron",
                    Flags::empty(),
                    2500,
                    &[(50, Kind::Match), (150, Kind::Skip), (50, Kind::Match)],
                    dseq,
                    vec![40; 100],
                    None,
                )],
            )
            .expect("decoy_normal");
        }

        let untiled_cfg = Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: splice_bam.to_string_lossy().into_owned(),
            sample: "SPLICE_S".to_string(),
            sample_explicit: true,
            region: Some("chr1:1001-261000".to_string()),
            splice: true,
            dedup: true,
            realign: 1,
            threads: 1,
            tile_size: None,
            ..Config::default()
        };
        let expected_splice = run_core_var(&untiled_cfg).expect("untiled -i -t");
        assert_eq!(
            expected_splice.trim(),
            "SPLICE_S\tchr1\t1439-2039\t1\nSPLICE_S\tchr1\t2079-2279\t1",
            "untiled -i -t must count 1439-2039 and 2079-2279 once (deduping pos=1400) and drop 1639-2039 / 2079-2379 (max_rl=150 before halo_r2_300m)"
        );

        for bam_spec in [
            splice_bam.to_string_lossy().into_owned(),
            format!("{}|{}", splice_bam.display(), decoy_normal.display()),
        ] {
            for threads in [1usize, 4] {
                let mut tiled_cfg = untiled_cfg.clone();
                tiled_cfg.bam = bam_spec.clone();
                tiled_cfg.tile_size = Some(1_000);
                tiled_cfg.threads = threads;
                let mut out = Vec::new();
                vardictrust_core::run_with_writer(&tiled_cfg, &mut out).expect("tiled -i -t");
                assert_eq!(
                    String::from_utf8(out).unwrap(),
                    expected_splice,
                    "tiled -i -t (threads={threads}, bam={bam_spec}) must match untiled byte-for-byte"
                );
            }
        }
    }

    #[test]
    fn gap5_vcf_chrom_spaces_unicode_linesep_and_debug_half_even() {
        // --- (A) Single-sample `-N "My Sample"` + hostile Unicode line separators (`\u{0085}`, `\u{2028}`, `\u{2029}`)
        let mut single_cfg = base_micro_config();
        single_cfg.sample = "My Sample".to_string();
        single_cfg.sample_explicit = true;
        let single_vcf = run_core_vcf(&single_cfg).expect("single vcf with space");
        let single_chrom = single_vcf
            .lines()
            .find(|l| l.starts_with("#CHROM\t"))
            .expect("#CHROM line");
        assert_eq!(
            single_chrom,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMy Sample"
        );
        let single_vars = extract_variants(&single_vcf);
        assert!(!single_vars.is_empty());
        assert!(
            single_vars[0].contains("\tSAMPLE=My_Sample;TYPE="),
            "INFO/SAMPLE must translate spaces to underscores (var2vcf_valid.pl:44,236), got: {}",
            single_vars[0]
        );

        let mut unicode_single_cfg = single_cfg.clone();
        unicode_single_cfg.sample = "My Sample\u{0085}A\u{2028}B\u{2029}C".to_string();
        let unicode_single_vcf = run_core_vcf(&unicode_single_cfg).expect("unicode single vcf");
        let unicode_chrom_lines: Vec<&str> = unicode_single_vcf
            .lines()
            .filter(|l| l.starts_with("#CHROM\t"))
            .collect();
        assert_eq!(
            unicode_chrom_lines,
            vec!["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMy Sample_A_B_C"],
            "Unicode NEL/LS/PS must be replaced with '_' while preserving ASCII space in #CHROM"
        );
        assert!(
            extract_variants(&unicode_single_vcf)[0].contains("\tSAMPLE=My_Sample_A_B_C;TYPE="),
            "INFO/SAMPLE must replace both ASCII space and Unicode whitespace with '_'"
        );

        // --- (B) Paired somatic `-N "Tumor A|Normal B"` and `-N "Tumor A"` -> `Tumor A-match`
        let dir = tempfile::tempdir().expect("tempdir");
        let ref_fa = write_ref(&dir, "chr1", 400, true);
        let t_bam = dir.path().join("t_space.bam");
        let n_bam = dir.path().join("n_space.bam");
        let mk_snv_125 = |name: &str, flags: Flags, start_1b: usize, q: u8| {
            let mut seq = vec![b'A'; 50];
            seq[125 - start_1b] = b'C';
            mk_rec(
                name,
                flags,
                start_1b,
                &[(50, Kind::Match)],
                seq,
                vec![q; 50],
                None,
            )
        };
        indexed_bam(
            &t_bam,
            "chr1",
            400,
            &[
                mk_snv_125("t1", Flags::empty(), 100, 38),
                mk_snv_125("t2", Flags::REVERSE_COMPLEMENTED, 102, 40),
                mk_snv_125("t3", Flags::empty(), 104, 41),
                mk_snv_125("t4", Flags::REVERSE_COMPLEMENTED, 106, 39),
            ],
        )
        .expect("t_bam");
        indexed_bam(
            &n_bam,
            "chr1",
            400,
            &[
                mk_rec(
                    "n1",
                    Flags::empty(),
                    100,
                    &[(50, Kind::Match)],
                    vec![b'A'; 50],
                    vec![40; 50],
                    None,
                ),
                mk_rec(
                    "n2",
                    Flags::REVERSE_COMPLEMENTED,
                    102,
                    &[(50, Kind::Match)],
                    vec![b'A'; 50],
                    vec![40; 50],
                    None,
                ),
            ],
        )
        .expect("n_bam");

        for (sample_arg, expected_tail, expected_info_sample) in [
            (
                "Tumor A|Normal B",
                "\tFORMAT\tTumor A\tNormal B",
                ";SAMPLE=Tumor_A;TYPE=",
            ),
            (
                "Tumor A",
                "\tFORMAT\tTumor A\tTumor A-match",
                ";SAMPLE=Tumor_A;TYPE=",
            ),
            (
                "Tumor A\u{2028}X|Normal B\u{2029}Y\u{0085}Z",
                "\tFORMAT\tTumor A_X\tNormal B_Y_Z",
                ";SAMPLE=Tumor_A_X;TYPE=",
            ),
        ] {
            let som_cfg = Config {
                reference: ref_fa.to_string_lossy().into_owned(),
                bam: format!("{}|{}", t_bam.display(), n_bam.display()),
                sample: sample_arg.to_string(),
                sample_explicit: true,
                region: Some("chr1:80-200".to_string()),
                min_reads: 2,
                freq: 0.01,
                af_threshold: 0.01,
                threads: 1,
                ..Config::default()
            };
            let som_vcf = run_core_vcf(&som_cfg).expect("paired space vcf");
            let som_chrom = som_vcf
                .lines()
                .find(|l| l.starts_with("#CHROM\t"))
                .expect("paired #CHROM");
            assert!(
                som_chrom.ends_with(expected_tail),
                "expected paired #CHROM ending with {expected_tail:?} for -N {sample_arg:?}, got: {som_chrom:?}"
            );
            let som_vars = extract_variants(&som_vcf);
            assert!(!som_vars.is_empty());
            assert!(
                som_vars[0].contains(expected_info_sample),
                "expected {expected_info_sample:?} in paired INFO, got: {}",
                som_vars[0]
            );
        }

        // --- (C) Gap 5b: `Variant::debug_variants_content` (`Variant.java:268-282`) `round_half_even`
        // including `1.0 / 20_000.0` (`5e-5` `DecimalFormat("0.0000")` underflow tie `M-D1`) -> `"0.0000"`
        let mut v = Variant::new();
        v.description = "C".to_string();
        v.fwd = 1;
        v.rev = 0;
        v.frequency = 1.0 / 20_000.0;
        v.bias = "0;1".to_string();
        v.mean_position = 12.25; // exact binary half-way tie -> HALF_EVEN rounds to 12.2 (not 12.3!)
        v.pstd = true;
        v.mean_quality = 30.25; // exact binary half-way tie -> HALF_EVEN rounds to 30.2 (not 30.3!)
        v.qstd = true;
        v.hi_freq = 1.0 / 20_000.0;
        v.mean_mapping_quality = 60.0;
        v.hq_lq_ratio = 1.0 / 2_000.0; // 5e-4 underflow tie for "0.000" -> "0.000" (not "0.001"!)
        assert_eq!(
            v.debug_variants_content(),
            "C:1:F-1:R-0:0.0000:0;1:12.2:1:30.2:1:0.0000:60.0:0.000"
        );
    }
}

// 9. mod vcf_all_alleles_and_compat_off (5 tests)
mod vcf_all_alleles_and_compat_off {
    use super::*;
    use noodles::bam::bai;
    use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::LinearIndex};
    use noodles::csi::binning_index::Indexer;
    use noodles::sam::{
        alignment::{io::Write as _, record::Flags},
        header::record::value::{map::ReferenceSequence as RefSeqMap, Map as HeaderMap},
        Header,
    };
    use std::io::Write as _;
    use std::path::{Path, PathBuf};
    use std::process::{Command, Stdio};
    use vardictrust_core::config::{VcfThreshold, COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};

    fn lcg_ref_bytes(mut seed: u64, len: usize) -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        (0..len)
            .map(|i| {
                seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                let mut b = bases[((seed >> 33) & 3) as usize];
                // Prevent accidental homopolymer >= 6 runs so synthetic non-MSI tests stay deterministic
                if i % 5 == 0 {
                    b = bases[(i / 5) % 4];
                }
                b
            })
            .collect()
    }

    fn write_multi_contig_fasta(dir: &Path, stem: &str, contigs: &[(&str, &[u8])]) -> PathBuf {
        let fa_path = dir.join(format!("{stem}.fa"));
        let fai_path = dir.join(format!("{stem}.fa.fai"));
        let mut fa_bytes = Vec::new();
        let mut fai_text = String::new();
        let mut offset = 0usize;
        for &(name, seq) in contigs {
            fa_bytes.push(b'>');
            fa_bytes.extend_from_slice(name.as_bytes());
            fa_bytes.push(b'\n');
            offset += name.len() + 2;
            let len = seq.len();
            use std::fmt::Write as _;
            let _ = writeln!(fai_text, "{name}\t{len}\t{offset}\t{len}\t{}", len + 1);
            fa_bytes.extend_from_slice(seq);
            fa_bytes.push(b'\n');
            offset += len + 1;
        }
        fs::write(&fa_path, &fa_bytes).expect("write multi-contig fasta");
        fs::write(&fai_path, &fai_text).expect("write multi-contig fai");
        fa_path
    }

    fn write_multi_contig_bam(
        path: &Path,
        contigs: &[(&str, usize)],
        mut recs: Vec<RecordBuf>,
    ) -> std::io::Result<()> {
        recs.sort_by_key(|r| {
            (
                r.reference_sequence_id().expect("ref_id"),
                r.alignment_start().expect("alignment_start").get(),
            )
        });
        let mut hdr_builder = Header::builder();
        for &(name, len) in contigs {
            let rs = HeaderMap::<RefSeqMap>::builder()
                .set_length(len.try_into().expect("nonzero contig len"))
                .build()
                .expect("valid contig map");
            hdr_builder = hdr_builder.add_reference_sequence(name, rs);
        }
        let hd = hdr_builder.build();
        let bgzf = noodles::bgzf::io::Writer::new(fs::File::create(path)?);
        let mut w = noodles::bam::io::Writer::from(bgzf);
        w.write_alignment_header(&hd)?;
        let mut indexer = Indexer::<LinearIndex>::new(14, 5).expect("valid BAI parameters");
        for rec in &recs {
            let vstart = w.get_ref().virtual_position();
            w.write_alignment_record(&hd, rec)?;
            let vend = w.get_ref().virtual_position();
            let ref_id = rec.reference_sequence_id().expect("ref_id");
            let s = rec.alignment_start().expect("alignment_start");
            let span = rec.cigar().alignment_span().saturating_sub(1).max(1);
            let e = Position::new(s.get() + span).unwrap_or(Position::MIN);
            indexer
                .add_record(Some((ref_id, s, e, true)), Chunk::new(vstart, vend))
                .map_err(std::io::Error::other)?;
        }
        w.try_finish()?;
        let mut bai_path = PathBuf::from(path);
        bai_path.set_extension("bam.bai");
        bai::io::Writer::new(fs::File::create(bai_path)?).write_index(&indexer.build(contigs.len()))
    }

    #[allow(clippy::too_many_arguments)]
    fn mk_contig_rec(
        name: &str,
        ref_id: usize,
        flags: Flags,
        pos_1b: usize,
        ops: &[(usize, Kind)],
        seq: Vec<u8>,
        qual: Vec<u8>,
        mate: Option<(usize, usize, i32)>,
    ) -> RecordBuf {
        let cigar: Cigar = ops.iter().map(|&(l, k)| Op::new(k, l)).collect();
        let mut b = RecordBuf::builder()
            .set_name(name)
            .set_flags(flags)
            .set_reference_sequence_id(ref_id)
            .set_alignment_start(Position::try_from(pos_1b).expect("pos"))
            .set_mapping_quality(noodles::sam::alignment::record::MappingQuality::new(60).unwrap())
            .set_cigar(cigar)
            .set_sequence(seq.into())
            .set_quality_scores(qual.into());
        if let Some((m_ref_id, m_pos_1b, tlen)) = mate {
            b = b
                .set_mate_reference_sequence_id(m_ref_id)
                .set_mate_alignment_start(Position::try_from(m_pos_1b).expect("mate pos"))
                .set_template_length(tlen);
        }
        b.build()
    }

    fn perl_var2vcf_script(script_name: &str) -> PathBuf {
        let ws = workspace_root()
            .join("VarDictJava/VarDict")
            .join(script_name);
        if ws.is_file() {
            return ws;
        }
        let dr = data_root().join("VarDictJava/VarDict").join(script_name);
        if dr.is_file() {
            return dr;
        }
        if let Ok(out) = Command::new("git")
            .args([
                "-C",
                workspace_root().to_str().unwrap_or("."),
                "rev-parse",
                "--path-format=absolute",
                "--git-common-dir",
            ])
            .output()
        {
            if out.status.success() {
                let common = String::from_utf8_lossy(&out.stdout).trim().to_string();
                if let Some(parent) = std::path::Path::new(&common).parent() {
                    let common_script = parent.join("VarDictJava/VarDict").join(script_name);
                    if common_script.is_file() {
                        return common_script;
                    }
                }
            }
        }
        panic!(
            "missing in-tree Perl oracle script {}: checked {} and {}",
            script_name,
            ws.display(),
            dr.display()
        );
    }

    fn run_perl_var2vcf(script_name: &str, args: &[&str], var_stdin: &str) -> Vec<String> {
        let script = perl_var2vcf_script(script_name);
        let mut child = Command::new("perl")
            .env("LC_ALL", "C")
            .arg(&script)
            .args(args)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("spawn system perl for var2vcf_*.pl");
        let mut stdin = child.stdin.take().expect("perl stdin");
        let out = std::thread::scope(|s| {
            let writer = s.spawn(move || {
                stdin
                    .write_all(var_stdin.as_bytes())
                    .expect("write .var to perl stdin");
            });
            let output = child.wait_with_output().expect("wait perl var2vcf");
            writer.join().expect("join perl stdin writer");
            output
        });
        assert!(
            out.status.success(),
            "perl {} {:?} failed: {}",
            script.display(),
            args,
            String::from_utf8_lossy(&out.stderr)
        );
        extract_variants(&String::from_utf8(out.stdout).expect("perl utf8 stdout"))
    }

    #[test]
    fn perl_all_alleles_simple_and_amplicon_differential_equivalence() {
        let dir = tempfile::tempdir().expect("tempdir");
        let ref_len = 400usize;
        let mut chr1_seq = lcg_ref_bytes(0x1234_5678_9ABC_DEF0, ref_len);
        let mut chr2_seq = lcg_ref_bytes(0xFEDC_BA98_7654_3210, ref_len);
        // Pin reference bases at multi-allelic and cluster loci so non-ref alleles are explicit
        chr1_seq[99] = b'A'; // chr1:100
        chr1_seq[100] = b'T'; // avoid homopolymer run with +GG / +CC
        chr1_seq[105] = b'A'; // chr1:106 (6 bp downstream for Cluster10bp)
        chr1_seq[119] = b'A'; // chr1:120 (overlapping 2-amplicon multi-allelic locus)
        chr1_seq[127] = b'A'; // chr1:128 (overlapping 2-amplicon PASS locus)
        chr1_seq[179] = b'A'; // chr1:180 (single-amplicon AMP_B multi-allelic PASS locus)
        chr1_seq[185] = b'A'; // chr1:186 (single-amplicon AMP_B cluster SNV locus)
        chr2_seq[149] = b'A'; // chr2:150

        let fa_path = write_multi_contig_fasta(
            dir.path(),
            "perl_aa_simple",
            &[("chr1", &chr1_seq), ("chr2", &chr2_seq)],
        );

        let mut simple_recs = Vec::new();
        // Locus chr1:100 — 3 PASS SNVs ('G' 9 reads, 'C' 4 reads tie #1, 'T' 4 reads tie #2)
        // + 1 PASS 2bp insertion ('+GG', 3 reads) + 1 filtered 2bp insertion ('+CC', 2 reads at start=94 -> PMEAN=6 < 8, PSTD=0)
        // + 5 ref reads (also carrying SNV 'G' on 6 reads at chr1:106).
        let snv_specs: &[(u8, usize, usize)] = &[(b'G', 9, 0), (b'C', 4, 10), (b'T', 4, 20)];
        for &(alt_b, count, tag_base) in snv_specs {
            for i in 0..count {
                let start = 78 + (i % 6);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = chr1_seq[start - 1..start - 1 + 50].to_vec();
                seq[100 - start] = alt_b;
                simple_recs.push(mk_contig_rec(
                    &format!("c1_snv_{}_{}", alt_b as char, tag_base + i),
                    0,
                    flags,
                    start,
                    &[(50, Kind::Match)],
                    seq,
                    vec![38; 50],
                    None,
                ));
            }
        }
        // Co-located PASS insertion +GG at chr1:100 (3 reads with varied starts 80, 82, 84)
        for i in 0..3usize {
            let start = 80 + i * 2;
            let left_len = 100 - start + 1;
            let right_len = 25usize;
            let mut seq = chr1_seq[start - 1..100].to_vec();
            seq.extend_from_slice(b"GG");
            seq.extend_from_slice(&chr1_seq[100..100 + right_len]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            simple_recs.push(mk_contig_rec(
                &format!("c1_ins_gg_{i}"),
                0,
                flags,
                start,
                &[
                    (left_len, Kind::Match),
                    (2, Kind::Insertion),
                    (right_len, Kind::Match),
                ],
                seq,
                vec![38; left_len + 2 + right_len],
                None,
            ));
        }
        // Co-located filtered insertion +CC at chr1:100 (2 reads both starting at 94 -> PMEAN=7 < 8, PSTD=0 -> p8;pSTD)
        for i in 0..2usize {
            let start = 94usize;
            let left_len = 100 - start + 1; // 7M -> PMEAN = 7 < 8, > engine read_pos 5!
            let right_len = 35usize;
            let mut seq = chr1_seq[start - 1..100].to_vec();
            seq.extend_from_slice(b"CC");
            seq.extend_from_slice(&chr1_seq[100..100 + right_len]);
            let flags = if i == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            simple_recs.push(mk_contig_rec(
                &format!("c1_ins_cc_filt_{i}"),
                0,
                flags,
                start,
                &[
                    (left_len, Kind::Match),
                    (2, Kind::Insertion),
                    (right_len, Kind::Match),
                ],
                seq,
                vec![38; left_len + 2 + right_len],
                None,
            ));
        }
        // Nearby PASS SNV 'G' at chr1:106 (6 reads, ref at chr1:100 -> also serves as ref depth at chr1:100)
        for i in 0..6usize {
            let start = 82 + (i % 5);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut seq = chr1_seq[start - 1..start - 1 + 50].to_vec();
            seq[106 - start] = b'G';
            simple_recs.push(mk_contig_rec(
                &format!("c1_cluster106_{i}"),
                0,
                flags,
                start,
                &[(50, Kind::Match)],
                seq,
                vec![39; 50],
                None,
            ));
        }
        // Contig chr2:150 — bi-allelic PASS SNVs 'C' (6 reads) and 'G' (4 reads) + 5 ref reads
        for &(alt_b, count, tag_base) in &[(b'C', 6usize, 0usize), (b'G', 4, 10), (b'A', 5, 20)] {
            for i in 0..count {
                let start = 128 + (i % 5);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = chr2_seq[start - 1..start - 1 + 50].to_vec();
                seq[150 - start] = alt_b;
                simple_recs.push(mk_contig_rec(
                    &format!("c2_150_{}_{}", alt_b as char, tag_base + i),
                    1,
                    flags,
                    start,
                    &[(50, Kind::Match)],
                    seq,
                    vec![39; 50],
                    None,
                ));
            }
        }

        let simple_bam = dir.path().join("simple_aa.bam");
        write_multi_contig_bam(
            &simple_bam,
            &[("chr1", ref_len), ("chr2", ref_len)],
            simple_recs,
        )
        .expect("write simple_aa.bam");

        let simple_bed = dir.path().join("simple_aa.bed");
        fs::write(
            &simple_bed,
            "chr1\t49\t220\tG_CHR1\nchr2\t99\t220\tG_CHR2\n",
        )
        .expect("write simple_aa.bed");

        let base_simple = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            bam: simple_bam.to_string_lossy().into_owned(),
            sample: "SMPL".to_string(),
            sample_explicit: true,
            bed: Some(simple_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            omit_end_tag: false,
            realign: 0,
            fisher: true,
            freq: 0.01,
            af_threshold: 0.01,
            threads: 1,
            ..Config::default()
        };

        // Baseline without --vcf-all-alleles emits only 1 record at chr1:100
        let single_winner_vars =
            extract_variants(&run_core_vcf(&base_simple).expect("single winner"));
        assert_eq!(
            single_winner_vars
                .iter()
                .filter(|l| l.starts_with("chr1\t100\t"))
                .count(),
            1,
            "default vcf_all_alleles=false must emit exactly 1 record at chr1:100"
        );

        let simple_var_table = run_core_var(&base_simple).expect("simple --fisher .var");
        let mut simple_all = base_simple.clone();
        simple_all.vcf_all_alleles = true;

        // 1. Default --vcf-all-alleles (with END tag) vs perl var2vcf_valid.pl -A
        let rust_all_default_vcf = run_core_vcf(&simple_all).expect("rust simple all-alleles");
        let rust_all_default = extract_variants(&rust_all_default_vcf);
        let perl_all_default = run_perl_var2vcf(
            "var2vcf_valid.pl",
            &["-A", "-N", "SMPL", "-f", "0.01"],
            &simple_var_table,
        );
        assert_eq!(rust_all_default, perl_all_default);
        let c1_100_alts: Vec<&str> = rust_all_default
            .iter()
            .filter(|l| l.starts_with("chr1\t100\t"))
            .map(|l| l.split('\t').nth(4).unwrap())
            .collect();
        assert_eq!(
            c1_100_alts,
            vec!["G", "C", "T", "AGG", "ACC"],
            "expected 3 SNVs (including C/T AF tie in first-seen order) + PASS AGG + filtered ACC at chr1:100"
        );
        assert!(
            rust_all_default
                .iter()
                .any(|l| l.starts_with("chr1\t100\t.\tA\tACC\t") && !l.contains("\tPASS\t")),
            "expected ACC at chr1:100 to carry non-PASS filter"
        );
        assert_eq!(
            rust_all_default
                .iter()
                .filter(|l| l.starts_with("chr2\t150\t"))
                .count(),
            2,
            "expected both alleles on chr2:150"
        );

        // 2. --no-end vs perl -A -E
        let mut simple_no_end = simple_all.clone();
        simple_no_end.omit_end_tag = true;
        assert_eq!(
            extract_variants(&run_core_vcf(&simple_no_end).expect("no-end")),
            run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-A", "-E", "-N", "SMPL", "-f", "0.01"],
                &simple_var_table,
            )
        );

        // 3. --pass-only vs perl -A -S
        let mut simple_pass = simple_all.clone();
        simple_pass.vcf_pass_only = true;
        let rust_pass = extract_variants(&run_core_vcf(&simple_pass).expect("pass-only"));
        assert_eq!(
            rust_pass,
            run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-A", "-S", "-N", "SMPL", "-f", "0.01"],
                &simple_var_table,
            )
        );
        assert_eq!(
            rust_pass
                .iter()
                .filter(|l| l.starts_with("chr1\t100\t"))
                .count(),
            4,
            "--pass-only must drop filtered ACC and retain all 4 PASS alleles at chr1:100"
        );

        // 4. --vcf-cluster-dist 10 (with and without --pass-only) vs perl -A -c 10 [-S]
        let mut simple_cluster = simple_all.clone();
        simple_cluster.vcf_cluster_dist = Some(VcfThreshold::new(10));
        let rust_cluster = extract_variants(&run_core_vcf(&simple_cluster).expect("cluster 10"));
        assert_eq!(
            rust_cluster,
            run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-A", "-c", "10", "-N", "SMPL", "-f", "0.01"],
                &simple_var_table,
            )
        );
        assert!(
            rust_cluster.iter().any(|l| l.contains("Cluster10bp")),
            "expected Cluster10bp filter under --vcf-cluster-dist 10"
        );

        let mut simple_cluster_pass = simple_cluster.clone();
        simple_cluster_pass.vcf_pass_only = true;
        assert_eq!(
            extract_variants(&run_core_vcf(&simple_cluster_pass).expect("cluster 10 pass-only")),
            run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-A", "-c", "10", "-S", "-N", "SMPL", "-f", "0.01"],
                &simple_var_table,
            )
        );

        // 5. Split tiles (--tile-size 60, threads = 4) must match untiled and Perl -A byte-for-byte
        let mut simple_tiled = simple_cluster.clone();
        simple_tiled.tile_size = Some(60);
        simple_tiled.threads = 4;
        let mut tiled_buf = Vec::new();
        vardictrust_core::run_with_writer(&simple_tiled, &mut tiled_buf).expect("tiled simple -A");
        let tiled_vcf = String::from_utf8(tiled_buf).expect("utf8");
        assert_eq!(
            extract_variants(&tiled_vcf),
            rust_cluster,
            "split-tile multi-allelic Simple VCF (--tile-size 60, -c 10) must match untiled and Perl -A"
        );

        // --- Amplicon mode (8-col BED with 2 overlapping amplicons + AMPBIAS + multi-allelic locus) ---
        let mut amp_recs = Vec::new();
        // Amp A: 1-based [70, 170], insert [75, 165] (reads start=70, len=101 -> 100% overlap)
        //   6 'G' at 120, 4 'C' at 120 (AMP_A only -> AMPBIAS!), 4 'T' at 120, 5 'G' at 128
        for &(pos_v, alt_b, count, tag) in &[
            (120usize, b'G', 6usize, "a_g120"),
            (120, b'C', 4, "a_c120_bias"),
            (120, b'T', 4, "a_t120"),
            (128, b'G', 5, "a_g128"),
        ] {
            for i in 0..count {
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = chr1_seq[69..170].to_vec();
                seq[pos_v - 70] = alt_b;
                amp_recs.push(mk_contig_rec(
                    &format!("{tag}_{i}"),
                    0,
                    flags,
                    70,
                    &[(101, Kind::Match)],
                    seq,
                    vec![39; 101],
                    None,
                ));
            }
        }
        // Amp B: 1-based [95, 195], insert [100, 190] (reads start=95, len=101 -> 100% overlap)
        //   - At overlapping chr1:120: 6 'G', 0 'C' (GDAMP=1 < TLAMP=2), 4 'T'
        //   - At overlapping chr1:128: 5 'G' (1 allele in both amplicons -> PASS)
        //   - At AMP_B-only chr1:180: multi-allelic 6 'G' + 4 'T' (1 amplicon -> PASS!) + cluster 'G' at 186
        for &(pos_v, alt_b, count, tag) in &[
            (120usize, b'G', 6usize, "b_g120"),
            (120, b'T', 4, "b_t120"),
            (128, b'G', 5, "b_g128"),
            (180, b'G', 6, "b_g180"),
            (180, b'T', 4, "b_t180"),
            (186, b'G', 5, "b_g186"),
            (120, b'A', 4, "b_ref"),
        ] {
            for i in 0..count {
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = chr1_seq[94..195].to_vec();
                seq[pos_v - 95] = alt_b;
                amp_recs.push(mk_contig_rec(
                    &format!("{tag}_{i}"),
                    0,
                    flags,
                    95,
                    &[(101, Kind::Match)],
                    seq,
                    vec![39; 101],
                    None,
                ));
            }
        }

        let amp_bam = dir.path().join("amp_aa.bam");
        write_multi_contig_bam(&amp_bam, &[("chr1", ref_len), ("chr2", ref_len)], amp_recs)
            .expect("write amp_aa.bam");
        let amp_bed = dir.path().join("amp_aa.bed");
        fs::write(
            &amp_bed,
            "chr1\t69\t170\tAMP_A\t0\t+\t74\t165\nchr1\t94\t195\tAMP_B\t0\t+\t99\t190\n",
        )
        .expect("write amp_aa.bed");

        let mut amp_cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            bam: amp_bam.to_string_lossy().into_owned(),
            sample: "AMP_SMPL".to_string(),
            sample_explicit: true,
            bed: Some(amp_bed.to_string_lossy().into_owned()),
            amplicon: Some("10:0.95".to_string()),
            zero_based: true,
            zero_based_defined: true,
            omit_end_tag: true,
            fisher: true,
            freq: 0.01,
            af_threshold: 0.01,
            vcf_all_alleles: true,
            threads: 1,
            ..Config::default()
        };
        let amp_var_table = run_core_var(&amp_cfg).expect("amp --fisher .var");
        let rust_amp_all = extract_variants(&run_core_vcf(&amp_cfg).expect("amp all-alleles"));
        assert_eq!(
            rust_amp_all,
            run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-A", "-a", "-E", "-N", "AMP_SMPL", "-f", "0.01"],
                &amp_var_table,
            )
        );
        assert!(
            rust_amp_all
                .iter()
                .any(|l| l.starts_with("chr1\t120\t.\tA\tC\t")
                    && l.contains("\tAMPBIAS\t")
                    && l.contains(";GDAMP=1;TLAMP=2;")),
            "expected 'C' at chr1:120 to carry AMPBIAS with GDAMP=1;TLAMP=2, got:\n{}",
            rust_amp_all.join("\n")
        );
        assert_eq!(
            rust_amp_all
                .iter()
                .filter(|l| l.starts_with("chr1\t120\t"))
                .count(),
            3,
            "expected all 3 alleles (G, C, T) emitted at overlapping chr1:120"
        );
        assert_eq!(
            rust_amp_all
                .iter()
                .filter(|l| l.starts_with("chr1\t180\t") && l.contains("\tPASS\t"))
                .count(),
            2,
            "expected both 'G' and 'T' at chr1:180 to PASS, got:\n{}",
            rust_amp_all.join("\n")
        );

        // Amplicon --pass-only & --vcf-cluster-dist 15 vs perl -A -a
        amp_cfg.vcf_pass_only = true;
        assert_eq!(
            extract_variants(&run_core_vcf(&amp_cfg).expect("amp pass-only")),
            run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-A", "-a", "-E", "-S", "-N", "AMP_SMPL", "-f", "0.01"],
                &amp_var_table,
            )
        );
        amp_cfg.vcf_pass_only = false;
        amp_cfg.vcf_cluster_dist = Some(VcfThreshold::new(15));
        assert_eq!(
            extract_variants(&run_core_vcf(&amp_cfg).expect("amp cluster 15")),
            run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-A", "-a", "-E", "-c", "15", "-N", "AMP_SMPL", "-f", "0.01"],
                &amp_var_table,
            )
        );
    }

    #[test]
    fn perl_all_alleles_somatic_differential_equivalence() {
        let dir = tempfile::tempdir().expect("tempdir");
        let ref_len = 400usize;
        let mut chr1_seq = lcg_ref_bytes(0xCAFE_BABE_1122_3344, ref_len);
        let mut chr2_seq = lcg_ref_bytes(0x5566_7788_DEAD_BEEF, ref_len);
        chr1_seq[119] = b'A'; // chr1:120 multi-allelic somatic + germline + indel + filtered
        chr1_seq[120] = b'T';
        chr1_seq[125] = b'A'; // chr1:126 somatic cluster SNV
        chr2_seq[149] = b'A'; // chr2:150 bi-allelic somatic SNVs

        let fa_path = write_multi_contig_fasta(
            dir.path(),
            "perl_aa_som",
            &[("chr1", &chr1_seq), ("chr2", &chr2_seq)],
        );

        let mut tum_recs = Vec::new();
        let mut norm_recs = Vec::new();

        // Tumor chr1:120 — 'G' (10 reads, StrongSomatic), 'C' (6 reads, Germline), '+GG' (5 reads, StrongSomatic),
        // 'T' (2 reads at start=114 -> filtered v3;p8;pSTD), plus 8 reads with SNV 'G' at chr1:126 (ref at 120)
        for &(alt_b, count, tag_base) in &[(b'G', 10usize, 0usize), (b'C', 6, 20)] {
            for i in 0..count {
                let start = 98 + (i % 6);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = chr1_seq[start - 1..start - 1 + 50].to_vec();
                seq[120 - start] = alt_b;
                tum_recs.push(mk_contig_rec(
                    &format!("tum_c1_{}_{}", alt_b as char, tag_base + i),
                    0,
                    flags,
                    start,
                    &[(50, Kind::Match)],
                    seq,
                    vec![39; 50],
                    None,
                ));
            }
        }
        for i in 0..5usize {
            let start = 100 + (i % 5);
            let left_len = 120 - start + 1;
            let right_len = 25usize;
            let mut seq = chr1_seq[start - 1..120].to_vec();
            seq.extend_from_slice(b"GG");
            seq.extend_from_slice(&chr1_seq[120..120 + right_len]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            tum_recs.push(mk_contig_rec(
                &format!("tum_c1_ins_{i}"),
                0,
                flags,
                start,
                &[
                    (left_len, Kind::Match),
                    (2, Kind::Insertion),
                    (right_len, Kind::Match),
                ],
                seq,
                vec![39; left_len + 2 + right_len],
                None,
            ));
        }
        // Filtered tumor SNV 'T' at chr1:120 (2 reads at start=114 -> VD=2 < 3, PMEAN=7 < 8, PSTD=0)
        for i in 0..2usize {
            let start = 114usize;
            let flags = if i == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut seq = chr1_seq[start - 1..start - 1 + 45].to_vec();
            seq[120 - start] = b'T';
            tum_recs.push(mk_contig_rec(
                &format!("tum_c1_filt_t_{i}"),
                0,
                flags,
                start,
                &[(45, Kind::Match)],
                seq,
                vec![39; 45],
                None,
            ));
        }
        // Somatic SNV 'G' at chr1:126 (8 reads, ref 'A' at chr1:120)
        for i in 0..8usize {
            let start = 102 + (i % 5);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut seq = chr1_seq[start - 1..start - 1 + 50].to_vec();
            seq[126 - start] = b'G';
            tum_recs.push(mk_contig_rec(
                &format!("tum_c1_126_{i}"),
                0,
                flags,
                start,
                &[(50, Kind::Match)],
                seq,
                vec![39; 50],
                None,
            ));
        }
        // Normal chr1: 8 reads with Germline 'C' at chr1:120 + 12 pure reference reads
        for i in 0..20usize {
            let start = 98 + (i % 6);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut seq = chr1_seq[start - 1..start - 1 + 50].to_vec();
            if i < 8 {
                seq[120 - start] = b'C';
            }
            norm_recs.push(mk_contig_rec(
                &format!("norm_c1_{i}"),
                0,
                flags,
                start,
                &[(50, Kind::Match)],
                seq,
                vec![39; 50],
                None,
            ));
        }

        // Contig chr2:150 — bi-allelic StrongSomatic SNVs 'G' (7 reads) and 'T' (5 reads) + 8 ref in tumor; 16 ref in normal
        for &(alt_b, count, tag) in &[(b'G', 7usize, "g"), (b'T', 5, "t"), (b'A', 8, "ref")] {
            for i in 0..count {
                let start = 128 + (i % 5);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = chr2_seq[start - 1..start - 1 + 50].to_vec();
                seq[150 - start] = alt_b;
                tum_recs.push(mk_contig_rec(
                    &format!("tum_c2_{tag}_{i}"),
                    1,
                    flags,
                    start,
                    &[(50, Kind::Match)],
                    seq,
                    vec![39; 50],
                    None,
                ));
            }
        }
        for i in 0..16usize {
            let start = 128 + (i % 5);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let seq = chr2_seq[start - 1..start - 1 + 50].to_vec();
            norm_recs.push(mk_contig_rec(
                &format!("norm_c2_{i}"),
                1,
                flags,
                start,
                &[(50, Kind::Match)],
                seq,
                vec![39; 50],
                None,
            ));
        }

        let tum_bam = dir.path().join("som_tum.bam");
        let norm_bam = dir.path().join("som_norm.bam");
        write_multi_contig_bam(&tum_bam, &[("chr1", ref_len), ("chr2", ref_len)], tum_recs)
            .expect("write som_tum.bam");
        write_multi_contig_bam(
            &norm_bam,
            &[("chr1", ref_len), ("chr2", ref_len)],
            norm_recs,
        )
        .expect("write som_norm.bam");

        let som_bed = dir.path().join("som_aa.bed");
        fs::write(&som_bed, "chr1\t79\t220\tG1\nchr2\t99\t220\tG2\n").expect("write som_aa.bed");

        let base_som = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            bam: format!("{}|{}", tum_bam.display(), norm_bam.display()),
            sample: "TUM|NORM".to_string(),
            sample_explicit: true,
            bed: Some(som_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            realign: 0,
            fisher: true,
            freq: 0.01,
            af_threshold: 0.01,
            threads: 1,
            ..Config::default()
        };

        assert_eq!(
            extract_variants(&run_core_vcf(&base_som).expect("som single winner"))
                .iter()
                .filter(|l| l.starts_with("chr1\t120\t"))
                .count(),
            1,
            "somatic vcf_all_alleles=false must emit 1 winner at chr1:120"
        );

        let som_var_table = run_core_var(&base_som).expect("somatic --fisher .var");
        let mut som_all = base_som.clone();
        som_all.vcf_all_alleles = true;

        // 1. Default -A
        let rust_som_default = extract_variants(&run_core_vcf(&som_all).expect("som -A"));
        assert_eq!(
            rust_som_default,
            run_perl_var2vcf(
                "var2vcf_paired.pl",
                &["-A", "-N", "TUM|NORM", "-f", "0.01"],
                &som_var_table,
            )
        );
        assert_eq!(
            rust_som_default
                .iter()
                .filter(|l| l.starts_with("chr1\t120\t"))
                .count(),
            4,
            "somatic vcf_all_alleles=true must emit all 4 alleles (G, C, AGG, T) at chr1:120"
        );

        // 2. --pass-only (-S), --paired-strict (-M), --paired-strict + --pass-only (-M -S), and --vcf-cluster-dist 10 (-c 10)
        let mut som_pass = som_all.clone();
        som_pass.vcf_pass_only = true;
        assert_eq!(
            extract_variants(&run_core_vcf(&som_pass).expect("som -A -S")),
            run_perl_var2vcf(
                "var2vcf_paired.pl",
                &["-A", "-S", "-N", "TUM|NORM", "-f", "0.01"],
                &som_var_table,
            )
        );

        let mut som_strict = som_all.clone();
        som_strict.vcf_paired_strict = true;
        assert_eq!(
            extract_variants(&run_core_vcf(&som_strict).expect("som -A -M")),
            run_perl_var2vcf(
                "var2vcf_paired.pl",
                &["-A", "-M", "-N", "TUM|NORM", "-f", "0.01"],
                &som_var_table,
            )
        );

        let mut som_strict_pass = som_strict.clone();
        som_strict_pass.vcf_pass_only = true;
        assert_eq!(
            extract_variants(&run_core_vcf(&som_strict_pass).expect("som -A -M -S")),
            run_perl_var2vcf(
                "var2vcf_paired.pl",
                &["-A", "-M", "-S", "-N", "TUM|NORM", "-f", "0.01"],
                &som_var_table,
            )
        );

        let mut som_cluster = som_all.clone();
        som_cluster.vcf_cluster_dist = Some(VcfThreshold::new(10));
        let rust_som_cluster = extract_variants(&run_core_vcf(&som_cluster).expect("som -A -c 10"));
        assert_eq!(
            rust_som_cluster,
            run_perl_var2vcf(
                "var2vcf_paired.pl",
                &["-A", "-c", "10", "-N", "TUM|NORM", "-f", "0.01"],
                &som_var_table,
            )
        );
        assert!(
            rust_som_cluster.iter().any(|l| l.contains("Cluster10bp")),
            "expected Cluster10bp in somatic -A -c 10 VCF"
        );

        // 3. Split tiles (--tile-size 60, threads = 4) must match untiled and Perl -A
        let mut som_tiled = som_cluster.clone();
        som_tiled.tile_size = Some(60);
        som_tiled.threads = 4;
        let mut som_tiled_buf = Vec::new();
        vardictrust_core::run_with_writer(&som_tiled, &mut som_tiled_buf).expect("som tiled -A");
        assert_eq!(
            extract_variants(&String::from_utf8(som_tiled_buf).expect("utf8")),
            rust_som_cluster,
            "split-tile multi-allelic Somatic VCF (--tile-size 60, -c 10) must match untiled and Perl -A"
        );
    }

    #[test]
    fn compat_off_all_seven_switches_and_mixed_contigs_e2e() {
        let dir = tempfile::tempdir().expect("tempdir");

        // --- Switch 1 & Switch 2: ##VarDictRustCompat=off header + #116 bijective INFO/SAMPLE ---
        let mut single_dot_vj = base_micro_config();
        single_dot_vj.sample = ".".to_string();
        single_dot_vj.sample_explicit = true;
        let vcf_dot_vj = run_core_vcf(&single_dot_vj).expect("single '.' VJ");
        assert!(!vcf_dot_vj.contains("##VarDictRustCompat=off"));
        assert!(extract_variants(&vcf_dot_vj)[0].contains("\tSAMPLE=.;TYPE="));

        let mut single_dot_off = single_dot_vj.clone();
        single_dot_off.compat = COMPAT_OFF;
        let vcf_dot_off = run_core_vcf(&single_dot_off).expect("single '.' OFF");
        assert!(vcf_dot_off.contains("##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n"));
        assert!(extract_variants(&vcf_dot_off)[0].contains("\tSAMPLE=%2E;TYPE="));

        let e2e_sample_cases = [
            ("", "-", ""),
            ("-", "%2D", "-"),
            ("%2D", "%252D", "%2D"),
            (".", "%2E", "."),
            ("%2E", "%252E", "%2E"),
            ("_", "_", "_"),
            ("HG008-T", "HG008-T", "HG008-T"),
            ("a b;T=1", "a%20b%3BT%3D1", "a_b;T=1"),
            ("a_b;T=1", "a_b%3BT%3D1", "a_b;T=1"),
        ];
        let mut seen_e2e_samples = std::collections::HashSet::with_capacity(e2e_sample_cases.len());
        for (raw_s, expected_off, expected_vj) in e2e_sample_cases {
            let mut s_vj = base_micro_config();
            s_vj.sample = raw_s.to_string();
            s_vj.sample_explicit = true;
            let out_vj = run_core_vcf(&s_vj).expect("single sample VJ");
            assert!(
                extract_variants(&out_vj)[0].contains(&format!("\tSAMPLE={expected_vj};TYPE=")),
                "single VJ mismatch for {raw_s:?}"
            );

            let mut s_off = s_vj;
            s_off.compat = COMPAT_OFF;
            let out_off = run_core_vcf(&s_off).expect("single sample OFF");
            let first_info_off = extract_variants(&out_off)[0]
                .split('\t')
                .nth(7)
                .unwrap()
                .to_string();
            assert!(
                first_info_off.starts_with(&format!("SAMPLE={expected_off};TYPE=")),
                "single OFF mismatch for {raw_s:?}: {first_info_off}"
            );
            let encoded_tok = first_info_off
                .split(';')
                .next()
                .unwrap()
                .strip_prefix("SAMPLE=")
                .unwrap()
                .to_string();
            assert!(
                seen_e2e_samples.insert(encoded_tok),
                "E2E collision in sanitized INFO/SAMPLE for {raw_s:?}"
            );
        }

        // Direct record formatter check for NUL ("\0" -> "%00"), which header validation rejects on -N
        {
            let nul_cfg = Config {
                compat: COMPAT_OFF,
                sample: "\0".to_string(),
                ..Config::default()
            };
            let mut nul_var = vardictrust_core::variations::Variant::new();
            nul_var.start_pos = 100;
            nul_var.end_pos = 100;
            nul_var.ref_allele = "A".to_string();
            nul_var.var_allele = "G".to_string();
            nul_var.var_type = "SNV".to_string();
            nul_var.total_pos_cov = 20;
            nul_var.pos_coverage = 10;
            nul_var.frequency = 0.5;
            nul_var.mean_quality = 35.0;
            let nul_reg = vardictrust_core::regions::Region {
                chr: "chr1".to_string(),
                start: vardictrust_core::types::Pos1(1),
                end: vardictrust_core::types::Pos1(200),
                gene: "G".to_string(),
                amplicon: None,
            };
            let mut nul_buf = String::new();
            vardictrust_core::output::vcf::format_vcf_record_into(
                &mut nul_buf,
                &nul_var,
                &nul_reg,
                &nul_cfg,
                &[],
                1.0,
                "1.0",
                None,
            );
            assert!(nul_buf.contains("\tSAMPLE=%00;TYPE=SNV;"));
        }

        // Paired somatic header + bijective INFO/SAMPLE ("TUM;X=1,Y%20|NORM")
        let som_ref_seq = lcg_ref_bytes(0x9988_7766_5544_3322, 300);
        let som_fa = write_multi_contig_fasta(dir.path(), "compat_som", &[("chr1", &som_ref_seq)]);
        let som_t_bam = dir.path().join("compat_t.bam");
        let som_n_bam = dir.path().join("compat_n.bam");
        let alt_120 = if som_ref_seq[119] == b'A' { b'G' } else { b'A' };
        let mut som_t_recs = Vec::new();
        let mut som_n_recs = Vec::new();
        for i in 0..6usize {
            let start = 100 + i;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut tseq = som_ref_seq[start - 1..start - 1 + 45].to_vec();
            tseq[120 - start] = alt_120;
            som_t_recs.push(mk_contig_rec(
                &format!("ct_{i}"),
                0,
                flags,
                start,
                &[(45, Kind::Match)],
                tseq,
                vec![39; 45],
                None,
            ));
            som_n_recs.push(mk_contig_rec(
                &format!("cn_{i}"),
                0,
                flags,
                start,
                &[(45, Kind::Match)],
                som_ref_seq[start - 1..start - 1 + 45].to_vec(),
                vec![39; 45],
                None,
            ));
        }
        write_multi_contig_bam(&som_t_bam, &[("chr1", 300)], som_t_recs).expect("compat_t.bam");
        write_multi_contig_bam(&som_n_bam, &[("chr1", 300)], som_n_recs).expect("compat_n.bam");

        let som_vj_cfg = Config {
            reference: som_fa.to_string_lossy().into_owned(),
            bam: format!("{}|{}", som_t_bam.display(), som_n_bam.display()),
            sample: "TUM;X=1,Y%20|NORM".to_string(),
            sample_explicit: true,
            region: Some("chr1:80-180".to_string()),
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let som_vj_vcf = run_core_vcf(&som_vj_cfg).expect("paired VJ");
        assert!(!som_vj_vcf.contains("##VarDictRustCompat=off"));
        assert!(extract_variants(&som_vj_vcf)[0].contains(";SAMPLE=TUM;X=1,Y%20;TYPE="));

        let mut som_off_cfg = som_vj_cfg.clone();
        som_off_cfg.compat = COMPAT_OFF;
        let som_off_vcf = run_core_vcf(&som_off_cfg).expect("paired OFF");
        assert!(som_off_vcf.contains("##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n"));
        assert!(som_off_vcf.contains("\tFORMAT\tTUM;X=1,Y%20\tNORM\n"));
        assert!(extract_variants(&som_off_vcf)[0].contains(";SAMPLE=TUM%3BX%3D1%2CY%2520;TYPE="));

        // --- Switch 3: #342 <DUP> normalization end-to-end when mlen < 100 ---
        let dup_ref_seq = lcg_ref_bytes(0x4242_1337_A5A5_5A5A, 500);
        let dup_fa = write_multi_contig_fasta(dir.path(), "compat_dup", &[("chr1", &dup_ref_seq)]);
        let dup_bam = dir.path().join("compat_dup80.bam");
        let mut dup_recs = Vec::new();
        // 4 reference reads covering bp=200..280
        for i in 0..4usize {
            let start = 185 + i * 2;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            dup_recs.push(mk_contig_rec(
                &format!("dup_ref_{i}"),
                0,
                flags,
                start,
                &[(105, Kind::Match)],
                dup_ref_seq[start - 1..start - 1 + 105].to_vec(),
                vec![40; 105],
                None,
            ));
        }
        // 8 discordant forward reads at pos=230 (50M20S -> end=279, soft3=280; 20S = ref[200..220]),
        // mate reverse at 200, tlen = -80 -> mlen = 280 - 200 = 80 < 100 (<dup-20>) with splits = 8
        for i in 0..8usize {
            let mut seq = dup_ref_seq[229..279].to_vec();
            seq.extend_from_slice(&dup_ref_seq[199..219]);
            dup_recs.push(mk_contig_rec(
                &format!("dup_disc_f_{i}"),
                0,
                Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                230,
                &[(50, Kind::Match), (20, Kind::SoftClip)],
                seq,
                vec![40; 70],
                Some((0, 200, -80)),
            ));
        }
        write_multi_contig_bam(&dup_bam, &[("chr1", 500)], dup_recs).expect("compat_dup80.bam");

        let dup_vj_cfg = Config {
            reference: dup_fa.to_string_lossy().into_owned(),
            bam: dup_bam.to_string_lossy().into_owned(),
            sample: "DUP_S".to_string(),
            region: Some("chr1:150-350".to_string()),
            omit_end_tag: false,
            realign: 0,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let dup_vj_vcf = run_core_vcf(&dup_vj_cfg).expect("dup VJ VCF");
        assert!(
            dup_vj_vcf.contains("<dup-20>"),
            "COMPAT_VARDICTJAVA_1_8_3 must preserve upstream #342 <dup-20>, got:\n{dup_vj_vcf}"
        );

        let mut dup_off_cfg = dup_vj_cfg.clone();
        dup_off_cfg.compat = COMPAT_OFF;
        // Under default `-L 1000` (`sv_respect_min_len`), `mlen = 80 < 1000` materializes
        // the split-refined `<DUP>` into an explicit `TYPE=Insertion` allele (`AstraZeneca-NGS/VarDictJava#328`).
        let dup_off_default_l_vcf = run_core_vcf(&dup_off_cfg).expect("dup OFF default -L VCF");
        let dup_off_default_l_vars = extract_variants(&dup_off_default_l_vcf);
        assert_eq!(dup_off_default_l_vars.len(), 1);
        let expected_explicit_dup = format!(
            "chr1\t199\t.\t{}\t{}{}\t",
            dup_ref_seq[198] as char,
            dup_ref_seq[198] as char,
            std::str::from_utf8(&dup_ref_seq[199..279]).expect("ascii ref"),
        );
        assert!(
            dup_off_default_l_vars[0].starts_with(&expected_explicit_dup)
                && dup_off_default_l_vars[0].contains(";TYPE=Insertion;")
                && !dup_off_default_l_vars[0].contains(";END="),
            "COMPAT_OFF with default -L 1000 must materialize mlen=80 <DUP> as explicit Insertion without non-SV END, got:\n{}",
            dup_off_default_l_vars[0]
        );
        // With `-L 50` (`mlen = 80 >= 50`), `COMPAT_OFF` keeps the symbolic `<DUP>` and
        // normalizes `<dup-20>` to canonical 1-bp upstream `POS=199 ALT=<DUP> END=279 SVTYPE=DUP SVLEN=80`.
        dup_off_cfg.sv_min_len = 50;
        let dup_off_vcf = run_core_vcf(&dup_off_cfg).expect("dup OFF -L 50 VCF");
        let dup_off_vars = extract_variants(&dup_off_vcf);
        assert_eq!(dup_off_vars.len(), 1);
        assert!(
            !dup_off_vcf.contains("<dup-")
                && dup_off_vars[0].starts_with(&format!(
                    "chr1\t199\t.\t{}\t<DUP>\t",
                    dup_ref_seq[198] as char
                ))
                && dup_off_vars[0].contains(";END=279;")
                && dup_off_vars[0].contains(";SVTYPE=DUP;SVLEN=80;"),
            "COMPAT_OFF (-L 50) must normalize AstraZeneca-NGS/VarDictJava#342 + clintval/vartovcf#192 mlen=80 <dup-20> to canonical 1-bp upstream POS=199 ALT=<DUP> END=279 SVTYPE=DUP SVLEN=80, got:\n{}",
            dup_off_vars[0]
        );

        // --- Switch 4 & Switch 5: #292 -3 allele shift + #369 strict_region_bounds ---
        let mut s3_seq = lcg_ref_bytes(0x7777_8888_1234_4321, 350);
        // Locus A (110..=115 = G A T A C G): 2bp deletion of AT at 111..=112 shifts 3' by 1 to POS=111 (ATA -> A)
        for (off, b) in [b'G', b'A', b'T', b'A', b'C', b'G'].into_iter().enumerate() {
            s3_seq[109 + off] = b;
        }
        // Locus B (160..=165 = G A T A C G): 2bp insertion +AT after 160:G shifts 3' by 3 to POS=163 (A -> ATA)
        for (off, b) in [b'G', b'A', b'T', b'A', b'C', b'G'].into_iter().enumerate() {
            s3_seq[159 + off] = b;
        }
        // Boundary locus (99..=101 = C G T): left-anchored 1bp deletion of pos 100 anchored at pos 99 = region.start - 1
        s3_seq[98] = b'C';
        s3_seq[99] = b'G';
        s3_seq[100] = b'T';
        // Right-boundary -3 locus (199..=204 = G A T A C G): +AT at 199 shifts 3' to POS=202 > BED end 200!
        for (off, b) in [b'G', b'A', b'T', b'A', b'C', b'G'].into_iter().enumerate() {
            s3_seq[198 + off] = b;
        }
        // Overlap locus (145): SNV inside overlapping BED intervals [100, 150] and [140, 200]
        s3_seq[144] = b'A';

        let s3_fa = write_multi_contig_fasta(dir.path(), "compat_s3_bounds", &[("chr1", &s3_seq)]);
        let s3_bam = dir.path().join("compat_s3_bounds.bam");
        let mut s3_recs = Vec::new();

        // Reads with left-anchored 1D at pos 99 (deleting base 100 inside [100, 150])
        for i in 0..4usize {
            let start = 80 + i;
            let left = 99 - start + 1;
            let right = 25usize;
            let mut seq = s3_seq[start - 1..99].to_vec();
            seq.extend_from_slice(&s3_seq[100..100 + right]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            s3_recs.push(mk_contig_rec(
                &format!("b_del99_{i}"),
                0,
                flags,
                start,
                &[
                    (left, Kind::Match),
                    (1, Kind::Deletion),
                    (right, Kind::Match),
                ],
                seq,
                vec![39; left + right],
                None,
            ));
        }
        // Reads with 2D at 111..=112 (anchored at 110 in CIGAR -> shifts to POS=111 under -3)
        for i in 0..5usize {
            let start = 92 + i;
            let left = 110 - start + 1;
            let right = 25usize;
            let mut seq = s3_seq[start - 1..110].to_vec();
            seq.extend_from_slice(&s3_seq[112..112 + right]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            s3_recs.push(mk_contig_rec(
                &format!("s3_del111_{i}"),
                0,
                flags,
                start,
                &[
                    (left, Kind::Match),
                    (2, Kind::Deletion),
                    (right, Kind::Match),
                ],
                seq,
                vec![39; left + right],
                None,
            ));
        }
        // Reads with SNV A->G at 145 (inside overlap of [100, 150] and [140, 200])
        for i in 0..5usize {
            let start = 126 + i;
            let mut seq = s3_seq[start - 1..start - 1 + 40].to_vec();
            seq[145 - start] = b'G';
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            s3_recs.push(mk_contig_rec(
                &format!("ov_snv145_{i}"),
                0,
                flags,
                start,
                &[(40, Kind::Match)],
                seq,
                vec![39; 40],
                None,
            ));
        }
        // Reads with +AT after 160:G (shifts to POS=163 REF=A ALT=ATA under -3 + COMPAT_OFF)
        for i in 0..5usize {
            let start = 142 + i;
            let left = 160 - start + 1;
            let right = 25usize;
            let mut seq = s3_seq[start - 1..160].to_vec();
            seq.extend_from_slice(b"AT");
            seq.extend_from_slice(&s3_seq[160..160 + right]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            s3_recs.push(mk_contig_rec(
                &format!("s3_ins160_{i}"),
                0,
                flags,
                start,
                &[
                    (left, Kind::Match),
                    (2, Kind::Insertion),
                    (right, Kind::Match),
                ],
                seq,
                vec![39; left + 2 + right],
                None,
            ));
        }
        // Reads with +AT after 199:G (shifts 3' by 3 to POS=202 > BED end 200!)
        for i in 0..5usize {
            let start = 180 + i;
            let left = 199 - start + 1;
            let right = 25usize;
            let mut seq = s3_seq[start - 1..199].to_vec();
            seq.extend_from_slice(b"AT");
            seq.extend_from_slice(&s3_seq[199..199 + right]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            s3_recs.push(mk_contig_rec(
                &format!("s3_ins199_oob_{i}"),
                0,
                flags,
                start,
                &[
                    (left, Kind::Match),
                    (2, Kind::Insertion),
                    (right, Kind::Match),
                ],
                seq,
                vec![39; left + 2 + right],
                None,
            ));
        }
        write_multi_contig_bam(&s3_bam, &[("chr1", 350)], s3_recs).expect("s3_bam");

        // Overlapping 0-based BED intervals: [99, 150) -> 1-based [100, 150] and [139, 200) -> 1-based [140, 200]
        let ov_bed = dir.path().join("ov_bounds.bed");
        fs::write(&ov_bed, "chr1\t99\t150\tSEG1\nchr1\t139\t200\tSEG2\n").expect("write ov_bed");

        let s3_vj_cfg = Config {
            reference: s3_fa.to_string_lossy().into_owned(),
            bam: s3_bam.to_string_lossy().into_owned(),
            sample: "S3B".to_string(),
            bed: Some(ov_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            three_prime: true,
            realign: 0,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let s3_vj_vars = extract_variants(&run_core_vcf(&s3_vj_cfg).expect("s3+bounds VJ"));
        // Legacy emits out-of-bounds pos 99 & pos 202 (#369) and unshifted alleles GAT->G at 111 & G->GAT at 163 (#292)
        assert!(s3_vj_vars.iter().any(|l| l.starts_with("chr1\t99\t")));
        assert!(s3_vj_vars.iter().any(|l| l.starts_with("chr1\t202\t")));
        assert!(s3_vj_vars
            .iter()
            .any(|l| l.starts_with("chr1\t111\t.\tGAT\tG\t")));
        assert!(s3_vj_vars
            .iter()
            .any(|l| l.starts_with("chr1\t163\t.\tG\tGAT\t")));

        let mut s3_off_cfg = s3_vj_cfg.clone();
        s3_off_cfg.compat = COMPAT_OFF;
        let s3_off_vars = extract_variants(&run_core_vcf(&s3_off_cfg).expect("s3+bounds OFF"));
        assert!(
            !s3_off_vars.iter().any(|l| l.starts_with("chr1\t99\t"))
                && !s3_off_vars.iter().any(|l| l.starts_with("chr1\t202\t")),
            "COMPAT_OFF strict_region_bounds must drop out-of-BED variants at pos 99 and 202, got:\n{}",
            s3_off_vars.join("\n")
        );
        assert!(
            s3_off_vars
                .iter()
                .any(|l| l.starts_with("chr1\t111\t.\tATA\tA\t"))
                && s3_off_vars
                    .iter()
                    .any(|l| l.starts_with("chr1\t163\t.\tA\tATA\t"))
                && s3_off_vars
                    .iter()
                    .any(|l| l.starts_with("chr1\t145\t.\tA\tG\t")),
            "COMPAT_OFF must emit FASTA-matched 3'-shifted alleles at 111 & 163 and preserve overlap SNV at 145, got:\n{}",
            s3_off_vars.join("\n")
        );
        // Verify every emitted COMPAT_OFF record's REF matches the exact FASTA slice at POS
        for line in &s3_off_vars {
            let cols: Vec<&str> = line.split('\t').collect();
            let pos: usize = cols[1].parse().unwrap();
            let ref_col = cols[3].as_bytes();
            assert_eq!(
                ref_col,
                &s3_seq[pos - 1..pos - 1 + ref_col.len()],
                "COMPAT_OFF REF mismatch vs FASTA at POS={pos}: {line}"
            );
        }

        // Multi-amplicon 8-col BED under COMPAT_OFF strict_region_bounds + Switch 6 (UB-1/UB-2 -p sentinels)
        let amp_bounds_bed = dir.path().join("amp_bounds.bed");
        // AMP_LEFT [80,109] insert [100,109] (del at 99 < 100), overlapping AMP_OV1 [126,169] insert [135,155]
        // + AMP_OV2 [127,170] insert [140,158] (snv at 145 inside both!), abutting non-overlapping segments
        // AMP_SEAM1 [144,185] insert [159,161] and AMP_SEAM2 [158,198] insert [162,180] (regions.rs splits
        // into two segments because 162 > 161; s3_ins160 piled up at 160 shifts -3 to POS=163 across the
        // 161 -> 162 seam and MUST be retained!), AMP_RIGHT [180,226] insert [185,200] (+AT at 199 shifts
        // -3 to 202 > 200!), and AMP_EMPTY [260,270] insert [260,270] (0 reads for -p UB-2)
        fs::write(
            &amp_bounds_bed,
            "chr1\t79\t109\tAMP_LEFT\t0\t+\t99\t109\n\
             chr1\t125\t169\tAMP_OV1\t0\t+\t134\t155\n\
             chr1\t126\t170\tAMP_OV2\t0\t+\t139\t158\n\
             chr1\t143\t185\tAMP_SEAM1\t0\t+\t158\t161\n\
             chr1\t157\t198\tAMP_SEAM2\t0\t+\t161\t180\n\
             chr1\t179\t226\tAMP_RIGHT\t0\t+\t184\t200\n\
             chr1\t259\t270\tAMP_EMPTY\t0\t+\t259\t270\n",
        )
        .expect("write amp_bounds_bed");
        let mut amp_off_cfg = Config {
            reference: s3_fa.to_string_lossy().into_owned(),
            bam: s3_bam.to_string_lossy().into_owned(),
            sample: "AMP_OFF".to_string(),
            bed: Some(amp_bounds_bed.to_string_lossy().into_owned()),
            amplicon: Some("10:0.8".to_string()),
            zero_based: true,
            zero_based_defined: true,
            three_prime: true,
            realign: 0,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let amp_vj_vars = extract_variants(&run_core_vcf(&amp_off_cfg).expect("amp VJ bounds"));
        assert!(
            amp_vj_vars.iter().any(|l| l.starts_with("chr1\t202\t"))
                && amp_vj_vars.iter().any(|l| l.starts_with("chr1\t163\t"))
                && amp_vj_vars.iter().any(|l| l.starts_with("chr1\t145\t")),
            "legacy Amplicon VCF must emit -3 out-of-insert variant at 202 (#369), got:\n{}",
            amp_vj_vars.join("\n")
        );
        amp_off_cfg.compat = COMPAT_OFF;
        let amp_off_vars = extract_variants(&run_core_vcf(&amp_off_cfg).expect("amp OFF bounds"));
        assert!(
            !amp_off_vars.iter().any(|l| l.starts_with("chr1\t99\t"))
                && !amp_off_vars.iter().any(|l| l.starts_with("chr1\t202\t"))
                && amp_off_vars
                    .iter()
                    .any(|l| l.starts_with("chr1\t163\t.\tA\tATA\t"))
                && amp_off_vars
                    .iter()
                    .any(|l| l.starts_with("chr1\t145\t") && l.contains(";GDAMP=2;TLAMP=2;")),
            "COMPAT_OFF amplicon strict_region_bounds must drop out-of-insert 99/202, retain seam-shifted 163 across abutting segments, and keep multi-amplicon 145, got:\n{}",
            amp_off_vars.join("\n")
        );

        // --- Switch 6: UB-1 / UB-2 -p pileup zero-depth sentinel rows suppressed in Simple & Amplicon ---
        amp_off_cfg.pileup = true;
        amp_off_cfg.compat = COMPAT_VARDICTJAVA_1_8_3;
        let amp_p_vj = run_core_var(&amp_off_cfg).expect("amp -p VJ .var");
        amp_off_cfg.compat = COMPAT_OFF;
        let amp_p_off = run_core_var(&amp_off_cfg).expect("amp -p OFF .var");
        assert!(
            amp_p_off.lines().any(|l| l.contains("\t163\t163\tA\tATA\t"))
                && !amp_p_off.lines().any(|l| l.contains("\t202\t")),
            "COMPAT_OFF Amplicon -p must also retain seam-shifted 163 across abutting segments and drop 202"
        );
        assert!(
            amp_p_vj
                .lines()
                .any(|l| l.contains("\t265\t265\t\t\t0\t0\t")),
            "legacy Amplicon -p must emit zero-depth UB-2 sentinel rows on uncovered [260, 270]"
        );
        assert!(
            !amp_p_off.lines().any(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                c.get(3) == Some(&"0") || c.get(5) == Some(&"")
            }) && !amp_p_off.trim().is_empty(),
            "COMPAT_OFF Amplicon -p must suppress zero-depth sentinel rows while keeping covered rows"
        );

        ensure_fastas_converted();
        let droot = data_root();
        let hc_bam = droot
            .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/hard_clip_next_to_del_test2.bam")
            .to_string_lossy()
            .into_owned();
        let mut simple_p_cfg = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/hard_clip_case.fa")
                .to_string_lossy()
                .into_owned(),
            sample: "HC".to_string(),
            bam: hc_bam,
            zero_based: true,
            zero_based_defined: true,
            region: Some("test:6434-6564:testbed".to_string()),
            freq: 0.0,
            af_threshold: 0.0,
            min_reads: 1,
            pileup: true,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let simple_p_vj = run_core_var(&simple_p_cfg).expect("simple -p VJ .var");
        simple_p_cfg.compat = COMPAT_OFF;
        let simple_p_off = run_core_var(&simple_p_cfg).expect("simple -p OFF .var");
        assert!(
            simple_p_vj.lines().any(|l| l.contains("\ttest\t0\t0\t")),
            "legacy Simple -p must emit UB-1 pos 0/0 sentinel row"
        );
        assert!(
            !simple_p_off.lines().any(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                c.get(3) == Some(&"0") || c.get(5) == Some(&"")
            }) && simple_p_off.lines().count() >= 2,
            "COMPAT_OFF Simple -p must suppress UB-1/UB-2 sentinel rows while retaining >=2 real rows, got:\n{simple_p_off}"
        );

        // --- Switch 7: live_duprate (dedup = true) untiled vs split-tile (--tile-size 60) ---
        // 8 single-end reads across chr1:1..300 -> 3 duplicates + 5 unique => dup/total = 3/8 = 0.375
        let dup_rate_seq = lcg_ref_bytes(0x3141_5926_5358_9793, 320);
        let dup_rate_fa = write_multi_contig_fasta(
            dir.path(),
            "compat_live_duprate",
            &[("chr1", &dup_rate_seq)],
        );
        let dup_rate_bam = dir.path().join("compat_live_duprate.bam");
        let alt_95 = if dup_rate_seq[94] == b'A' { b'G' } else { b'A' };
        let mk_se_var = |name: &str, start: usize, carry_snv: bool| -> RecordBuf {
            let mut seq = dup_rate_seq[start - 1..start - 1 + 45].to_vec();
            if carry_snv && (start..start + 45).contains(&95) {
                seq[95 - start] = alt_95;
            }
            mk_contig_rec(
                name,
                0,
                Flags::empty(),
                start,
                &[(45, Kind::Match)],
                seq,
                vec![40; 45],
                None,
            )
        };
        let dr_recs = vec![
            mk_se_var("r70_a", 70, true),
            mk_se_var("r70_dup1", 70, true),
            mk_se_var("r70_dup2", 70, true),
            mk_se_var("r72_u", 72, true),
            mk_se_var("r74_u", 74, true),
            mk_se_var("r76_ref", 76, false),
            mk_se_var("r210_u", 210, false),
            mk_se_var("r210_dup3", 210, false),
        ];
        write_multi_contig_bam(&dup_rate_bam, &[("chr1", 320)], dr_recs)
            .expect("compat_live_duprate.bam");

        let mut dr_cfg = Config {
            reference: dup_rate_fa.to_string_lossy().into_owned(),
            bam: dup_rate_bam.to_string_lossy().into_owned(),
            sample: "DR".to_string(),
            region: Some("chr1:50-280".to_string()),
            dedup: true,
            fisher: true,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_OFF,
            threads: 1,
            ..Config::default()
        };
        // 3 / 8 = 0.375 -> Simple38 & --fisher VCF format 2dp HALF_EVEN = "0.38"
        let dr_var_untiled = run_core_var(&dr_cfg).expect("dr untiled .var");
        let dr_vcf_untiled = run_core_vcf(&dr_cfg).expect("dr untiled .vcf");
        assert!(
            dr_var_untiled.lines().next().unwrap().split('\t').nth(36) == Some("0.38"),
            "expected Simple38 Duprate=0.38 for 3/8=0.375 under COMPAT_OFF, got: {dr_var_untiled}"
        );
        assert!(
            extract_variants(&dr_vcf_untiled)[0].contains(";DUPRATE=0.38;"),
            "expected VCF INFO DUPRATE=0.38 under COMPAT_OFF --fisher, got: {}",
            extract_variants(&dr_vcf_untiled)[0]
        );

        dr_cfg.tile_size = Some(60);
        dr_cfg.threads = 4;
        let mut dr_var_tiled = Vec::new();
        let mut dr_var_tiled_cfg = dr_cfg.clone();
        dr_var_tiled_cfg.emit_intermediate = true;
        vardictrust_core::run_with_writer(&dr_var_tiled_cfg, &mut dr_var_tiled)
            .expect("dr tiled .var");
        assert_eq!(
            String::from_utf8(dr_var_tiled).unwrap(),
            dr_var_untiled,
            "COMPAT_OFF live_duprate .var must match across untiled and split-tile (--tile-size 60) runs"
        );
        let mut dr_vcf_tiled = Vec::new();
        vardictrust_core::run_with_writer(&dr_cfg, &mut dr_vcf_tiled).expect("dr tiled .vcf");
        assert_eq!(
            String::from_utf8(dr_vcf_tiled).unwrap(),
            dr_vcf_untiled,
            "COMPAT_OFF live_duprate VCF must match across untiled and split-tile (--tile-size 60) runs"
        );

        // --- Switch 8: Mixed sex/mito contigs (X + chrX, Y + chrY, MT + chrM) ---
        let sex_names = ["chrM", "MT", "chrY", "Y", "chrX", "X"];
        let sex_seq = lcg_ref_bytes(0x2468_ACE0_1357_9BDF, 200);
        let sex_contigs_fa: Vec<(&str, &[u8])> =
            sex_names.iter().map(|&n| (n, sex_seq.as_slice())).collect();
        let sex_contigs_bam: Vec<(&str, usize)> = sex_names.iter().map(|&n| (n, 200)).collect();
        let sex_fa = write_multi_contig_fasta(dir.path(), "compat_sex", &sex_contigs_fa);
        let sex_bam = dir.path().join("compat_sex.bam");
        let alt_100 = if sex_seq[99] == b'A' { b'G' } else { b'A' };
        let mut sex_recs = Vec::new();
        for (cid, &cname) in sex_names.iter().enumerate() {
            for i in 0..4usize {
                let start = 80 + i * 2;
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = sex_seq[start - 1..start - 1 + 45].to_vec();
                seq[100 - start] = alt_100;
                sex_recs.push(mk_contig_rec(
                    &format!("{cname}_{i}"),
                    cid,
                    flags,
                    start,
                    &[(45, Kind::Match)],
                    seq,
                    vec![40; 45],
                    None,
                ));
            }
        }
        write_multi_contig_bam(&sex_bam, &sex_contigs_bam, sex_recs).expect("compat_sex.bam");
        let sex_bed = dir.path().join("compat_sex.bed");
        let sex_bed_text: String = sex_names
            .iter()
            .map(|n| format!("{n}\t49\t160\tG_{n}\n"))
            .collect();
        fs::write(&sex_bed, sex_bed_text).expect("write compat_sex.bed");

        let mut sex_cfg = Config {
            reference: sex_fa.to_string_lossy().into_owned(),
            bam: sex_bam.to_string_lossy().into_owned(),
            sample: "SEX_S".to_string(),
            bed: Some(sex_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let sex_chrs_vj: Vec<String> = extract_variants(&run_core_vcf(&sex_cfg).expect("sex VJ"))
            .iter()
            .map(|l| l.split('\t').next().unwrap().to_string())
            .collect();
        assert_eq!(
            sex_chrs_vj,
            vec!["X", "Y", "MT"],
            "COMPAT_VARDICTJAVA_1_8_3 must replicate Perl sub reorder drop of chrX/chrY/chrM"
        );

        sex_cfg.compat = COMPAT_OFF;
        let sex_chrs_off: Vec<String> = extract_variants(&run_core_vcf(&sex_cfg).expect("sex OFF"))
            .iter()
            .map(|l| l.split('\t').next().unwrap().to_string())
            .collect();
        assert_eq!(
            sex_chrs_off,
            vec!["X", "chrX", "Y", "chrY", "MT", "chrM"],
            "COMPAT_OFF must preserve all 6 mixed sex/mitochondrial contigs in canonical order"
        );
    }

    #[test]
    fn compat_off_wave2_eqx_pr402_ub5_ub6_lazy_sv_and_rounding_e2e() {
        let dir = tempfile::tempdir().expect("tempdir");

        let run_via_core_run = |base_cfg: &Config, tag: &str, intermediate: bool| -> String {
            let ext = if intermediate { "var" } else { "vcf" };
            let out_path = dir.path().join(format!("{tag}.{ext}"));
            let mut cfg = base_cfg.clone();
            cfg.emit_intermediate = intermediate;
            cfg.output_path = Some(out_path.to_string_lossy().into_owned());
            vardictrust_core::run(&cfg).unwrap_or_else(|e| panic!("{tag}.{ext} run failed: {e}"));
            fs::read_to_string(&out_path)
                .unwrap_or_else(|e| panic!("read {tag}.{ext} output failed: {e}"))
        };

        let to_eqx_ops = |pos_1b: usize,
                          ops_m: &[(usize, Kind)],
                          seq: &[u8],
                          ref_seq: &[u8]|
         -> Vec<(usize, Kind)> {
            let mut out: Vec<(usize, Kind)> = Vec::new();
            let mut q_idx = 0usize;
            let mut r_idx = pos_1b - 1;
            let push_op = |vec: &mut Vec<(usize, Kind)>, kind: Kind, len: usize| {
                if len == 0 {
                    return;
                }
                if let Some(last) = vec.last_mut() {
                    if last.1 == kind {
                        last.0 += len;
                        return;
                    }
                }
                vec.push((len, kind));
            };
            for &(len, kind) in ops_m {
                match kind {
                    Kind::Match => {
                        for _ in 0..len {
                            let eq = seq[q_idx].eq_ignore_ascii_case(&ref_seq[r_idx]);
                            push_op(
                                &mut out,
                                if eq {
                                    Kind::SequenceMatch
                                } else {
                                    Kind::SequenceMismatch
                                },
                                1,
                            );
                            q_idx += 1;
                            r_idx += 1;
                        }
                    }
                    Kind::Insertion | Kind::SoftClip => {
                        push_op(&mut out, kind, len);
                        q_idx += len;
                    }
                    Kind::Deletion | Kind::Skip => {
                        push_op(&mut out, kind, len);
                        r_idx += len;
                    }
                    _ => push_op(&mut out, kind, len),
                }
            }
            out
        };

        // =========================================================================
        // (a) --eqx Twin Equivalence across Simple, -t Dedup, >=5bp no_passing_reads,
        //     Amplicon (-a), Somatic, Untiled & --tile-size 60 Split Tiles
        // =========================================================================
        let eqx_ref_len = 1_600usize;
        let eqx_ref = lcg_ref_bytes(0xE0E0_1122_3344_5566, eqx_ref_len);
        let eqx_fa = write_multi_contig_fasta(dir.path(), "wave2_eqx", &[("chr1", &eqx_ref)]);
        let flip_nt = |b: u8| -> u8 {
            match b {
                b'A' => b'G',
                b'G' => b'C',
                b'C' => b'T',
                _ => b'A',
            }
        };

        struct DualReadSpec {
            name: String,
            flags: Flags,
            pos_1b: usize,
            ops_m: Vec<(usize, Kind)>,
            seq: Vec<u8>,
            qual: Vec<u8>,
            mate: Option<(usize, usize, i32)>,
        }
        let mut tum_specs: Vec<DualReadSpec> = Vec::new();
        let mut push_dual = |name: &str,
                             flags: Flags,
                             pos_1b: usize,
                             ops_m: Vec<(usize, Kind)>,
                             seq: Vec<u8>,
                             mate: Option<(usize, usize, i32)>| {
            let qual = vec![40u8; seq.len()];
            tum_specs.push(DualReadSpec {
                name: name.to_string(),
                flags,
                pos_1b,
                ops_m,
                seq,
                qual,
                mate,
            });
        };

        // 1. SNV at chr1:130 (6 variant reads + 4 wild-type 150M / 150= reads)
        let snv_130_alt = flip_nt(eqx_ref[129]);
        for i in 0..10usize {
            let start = 75 + (i % 5);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut seq = eqx_ref[start - 1..start - 1 + 150].to_vec();
            if i < 6 {
                seq[130 - start] = snv_130_alt;
            }
            push_dual(
                &format!("eqx_snv130_{i}"),
                flags,
                start,
                vec![(150, Kind::Match)],
                seq,
                None,
            );
        }

        // 2. 2-bp MNP (`2X`) at chr1:175..=176 (6 variant reads ending <= 243 so chr1:260 has exact h.cnt = 3)
        let mnp_alt0 = flip_nt(eqx_ref[174]);
        let mnp_alt1 = flip_nt(eqx_ref[175]);
        for i in 0..6usize {
            let start = 90 + (i % 5);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut seq = eqx_ref[start - 1..start - 1 + 150].to_vec();
            seq[175 - start] = mnp_alt0;
            seq[176 - start] = mnp_alt1;
            push_dual(
                &format!("eqx_mnp175_{i}"),
                flags,
                start,
                vec![(150, Kind::Match)],
                seq,
                None,
            );
        }

        // 3. >=5 bp (6D) deletion at chr1:261..=266 (anchored at 260) with 7 deletion reads
        //    + 3 wild-type spanning 150M / 150= reads so vref.cnt (7) > 2 * 3 * (1 - 6/150) = 5.76,
        //    forcing realigndel into realign::no_passing_reads!
        for i in 0..7usize {
            let start = 200 + (i % 5);
            let left = 260 - start + 1;
            let right = 150 - left;
            let mut seq = eqx_ref[start - 1..260].to_vec();
            seq.extend_from_slice(&eqx_ref[266..266 + right]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            push_dual(
                &format!("eqx_del6_{i}"),
                flags,
                start,
                vec![
                    (left, Kind::Match),
                    (6, Kind::Deletion),
                    (right, Kind::Match),
                ],
                seq,
                None,
            );
        }
        for i in 0..3usize {
            let start = 201 + i * 2;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            push_dual(
                &format!("eqx_wt_span260_{i}"),
                flags,
                start,
                vec![(150, Kind::Match)],
                eqx_ref[start - 1..start - 1 + 150].to_vec(),
                None,
            );
        }

        // 4. Indel adjacent to mismatch: exact `74=1X3D72=` (75M3D72M starting at 310:
        //    mismatch at 384 + 3D of 385..=387, plus staggered supporting reads)
        let adj_mm_alt = flip_nt(eqx_ref[383]);
        for i in 0..6usize {
            let start = if i < 2 { 310 } else { 308 + i }; // i=0,1 produce exact `74=1X3D72=`
            let left = 384 - start + 1; // 75 when start == 310
            let right = 147 - left; // 72 when start == 310
            let mut seq = eqx_ref[start - 1..384].to_vec();
            seq[left - 1] = adj_mm_alt;
            seq.extend_from_slice(&eqx_ref[387..387 + right]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            push_dual(
                &format!("eqx_mm_del_{i}"),
                flags,
                start,
                vec![
                    (left, Kind::Match),
                    (3, Kind::Deletion),
                    (right, Kind::Match),
                ],
                seq,
                None,
            );
        }

        // 5. Unmapped-mate PCR duplicates (`-t` / `dedup`): at pos=430 (mate_pos=430 >= 10),
        //    first read is wild-type `150=` (`150M`) and its PCR duplicate has a sequencing
        //    error at offset 74 (`74=1X75=`), plus a second sequencing-error read at 431 so
        //    without dedup VD=2 at chr1:504, whereas with `-t` VD=1 (dropped at min_reads=2)
        //    and DUPRATE reflects the deduplicated `74=1X75=` read identically to `150M`!
        let err_504_alt = flip_nt(eqx_ref[503]);
        push_dual(
            "eqx_um_dup_orig",
            Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_UNMAPPED,
            430,
            vec![(150, Kind::Match)],
            eqx_ref[429..579].to_vec(),
            Some((0, 430, 0)),
        );
        {
            let mut dup_err_seq = eqx_ref[429..579].to_vec();
            dup_err_seq[74] = err_504_alt; // 74=1X75= at pos 504
            push_dual(
                "eqx_um_dup_err",
                Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_UNMAPPED,
                430,
                vec![(150, Kind::Match)],
                dup_err_seq,
                Some((0, 430, 0)),
            );
        }
        {
            let mut companion_err = eqx_ref[430..580].to_vec();
            companion_err[73] = err_504_alt; // pos 504
            push_dual(
                "eqx_um_uniq_err",
                Flags::SEGMENTED
                    | Flags::FIRST_SEGMENT
                    | Flags::MATE_UNMAPPED
                    | Flags::REVERSE_COMPLEMENTED,
                431,
                vec![(150, Kind::Match)],
                companion_err,
                Some((0, 431, 0)),
            );
        }
        for i in 0..4usize {
            let start = 440 + i * 2;
            push_dual(
                &format!("eqx_wt_504_{i}"),
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                start,
                vec![(150, Kind::Match)],
                eqx_ref[start - 1..start - 1 + 150].to_vec(),
                None,
            );
        }

        // 6. Soft-clips + discordant SV pairs (<DUP> across chr1:600..859 with paired reverse + forward reads)
        for i in 0..4usize {
            let start = 585 + i * 2;
            push_dual(
                &format!("eqx_sv_ref_{i}"),
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                start,
                vec![(130, Kind::Match)],
                eqx_ref[start - 1..start - 1 + 130].to_vec(),
                None,
            );
        }
        for i in 0..8usize {
            let mut rseq = eqx_ref[839..859].to_vec(); // 20S matching 840..=859
            rseq.extend_from_slice(&eqx_ref[599..729]); // 130M at 600..=729
            push_dual(
                &format!("eqx_sv_dup_r_{i}"),
                Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
                600,
                vec![(20, Kind::SoftClip), (130, Kind::Match)],
                rseq,
                Some((0, 730, 260)),
            );
            let mut seq = eqx_ref[729..859].to_vec(); // 130M at 730..=859
            seq.extend_from_slice(&eqx_ref[599..619]); // 20S matching 600..=619
            push_dual(
                &format!("eqx_sv_dup_f_{i}"),
                Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                730,
                vec![(130, Kind::Match), (20, Kind::SoftClip)],
                seq,
                Some((0, 600, -260)),
            );
        }

        let mut m_tum_recs = Vec::with_capacity(tum_specs.len());
        let mut eqx_tum_recs = Vec::with_capacity(tum_specs.len());
        let mut saw_2x = false;
        let mut saw_74eq_1x_3d_72eq = false;
        let mut saw_150eq = false;
        let mut saw_74eq_1x_75eq = false;
        for DualReadSpec {
            name,
            flags,
            pos_1b,
            ops_m,
            seq,
            qual,
            mate,
        } in &tum_specs
        {
            let ops_eqx = to_eqx_ops(*pos_1b, ops_m, seq, &eqx_ref);
            if ops_eqx.contains(&(2, Kind::SequenceMismatch)) {
                saw_2x = true;
            }
            if ops_eqx.as_slice()
                == [
                    (74, Kind::SequenceMatch),
                    (1, Kind::SequenceMismatch),
                    (3, Kind::Deletion),
                    (72, Kind::SequenceMatch),
                ]
            {
                saw_74eq_1x_3d_72eq = true;
            }
            if ops_eqx.as_slice() == [(150, Kind::SequenceMatch)] {
                saw_150eq = true;
            }
            if ops_eqx.as_slice()
                == [
                    (74, Kind::SequenceMatch),
                    (1, Kind::SequenceMismatch),
                    (75, Kind::SequenceMatch),
                ]
            {
                saw_74eq_1x_75eq = true;
            }
            m_tum_recs.push(mk_contig_rec(
                name,
                0,
                *flags,
                *pos_1b,
                ops_m,
                seq.clone(),
                qual.clone(),
                *mate,
            ));
            eqx_tum_recs.push(mk_contig_rec(
                name,
                0,
                *flags,
                *pos_1b,
                &ops_eqx,
                seq.clone(),
                qual.clone(),
                *mate,
            ));
        }
        assert!(
            saw_2x && saw_74eq_1x_3d_72eq && saw_150eq && saw_74eq_1x_75eq,
            "twin --eqx BAM must contain 2X, 74=1X3D72=, 150=, and 74=1X75= CIGARs"
        );

        // Normal BAMs (wild-type + shared germline SNV at chr1:130) for Somatic twin mode
        let mut m_norm_recs = Vec::new();
        let mut eqx_norm_recs = Vec::new();
        for window_start in [75usize, 115, 200, 310, 435, 590, 725] {
            for i in 0..8usize {
                let start = window_start + (i % 4);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = eqx_ref[start - 1..start - 1 + 150].to_vec();
                if window_start == 75 && i < 4 {
                    seq[130 - start] = snv_130_alt;
                }
                let ops_m = vec![(150, Kind::Match)];
                let ops_eqx = to_eqx_ops(start, &ops_m, &seq, &eqx_ref);
                let qual = vec![40u8; 150];
                let rname = format!("eqx_norm_{window_start}_{i}");
                m_norm_recs.push(mk_contig_rec(
                    &rname,
                    0,
                    flags,
                    start,
                    &ops_m,
                    seq.clone(),
                    qual.clone(),
                    None,
                ));
                eqx_norm_recs.push(mk_contig_rec(
                    &rname, 0, flags, start, &ops_eqx, seq, qual, None,
                ));
            }
        }

        let m_bam = dir.path().join("twin_m.bam");
        let eqx_bam = dir.path().join("twin_eqx.bam");
        let m_norm_bam = dir.path().join("twin_m_norm.bam");
        let eqx_norm_bam = dir.path().join("twin_eqx_norm.bam");
        write_multi_contig_bam(&m_bam, &[("chr1", eqx_ref_len)], m_tum_recs).expect("twin_m.bam");
        write_multi_contig_bam(&eqx_bam, &[("chr1", eqx_ref_len)], eqx_tum_recs)
            .expect("twin_eqx.bam");
        write_multi_contig_bam(&m_norm_bam, &[("chr1", eqx_ref_len)], m_norm_recs)
            .expect("twin_m_norm.bam");
        write_multi_contig_bam(&eqx_norm_bam, &[("chr1", eqx_ref_len)], eqx_norm_recs)
            .expect("twin_eqx_norm.bam");

        let assert_m_eq_eqx_and_tiled = |m_cfg: &Config, eqx_cfg: &Config, label: &str| {
            let m_var_u = run_via_core_run(m_cfg, &format!("{label}_m_u"), true);
            let eqx_var_u = run_via_core_run(eqx_cfg, &format!("{label}_eqx_u"), true);
            let m_vcf_u = run_via_core_run(m_cfg, &format!("{label}_m_u"), false);
            let eqx_vcf_u = run_via_core_run(eqx_cfg, &format!("{label}_eqx_u"), false);
            assert!(
                !m_var_u.trim().is_empty() && !extract_variants(&m_vcf_u).is_empty(),
                "{label}: expected non-empty variants"
            );
            assert_eq!(m_var_u, eqx_var_u, "{label}: untiled .var M vs --eqx");
            assert_eq!(m_vcf_u, eqx_vcf_u, "{label}: untiled .vcf M vs --eqx");

            let mut m_tiled = m_cfg.clone();
            m_tiled.tile_size = Some(60);
            m_tiled.threads = 4;
            let mut eqx_tiled = eqx_cfg.clone();
            eqx_tiled.tile_size = Some(60);
            eqx_tiled.threads = 4;

            let m_var_t = run_via_core_run(&m_tiled, &format!("{label}_m_t60"), true);
            let eqx_var_t = run_via_core_run(&eqx_tiled, &format!("{label}_eqx_t60"), true);
            let m_vcf_t = run_via_core_run(&m_tiled, &format!("{label}_m_t60"), false);
            let eqx_vcf_t = run_via_core_run(&eqx_tiled, &format!("{label}_eqx_t60"), false);
            assert_eq!(
                m_var_t, eqx_var_t,
                "{label}: --tile-size 60 .var M vs --eqx"
            );
            assert_eq!(
                m_vcf_t, eqx_vcf_t,
                "{label}: --tile-size 60 .vcf M vs --eqx"
            );
            (m_var_u, m_vcf_u)
        };

        let base_eqx_m = Config {
            reference: eqx_fa.to_string_lossy().into_owned(),
            bam: m_bam.to_string_lossy().into_owned(),
            sample: "EQX_SMPL".to_string(),
            sample_explicit: true,
            region: Some("chr1:70-900".to_string()),
            sv_min_len: 200,
            fisher: true,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_OFF,
            threads: 1,
            ..Config::default()
        };
        let mut base_eqx_x = base_eqx_m.clone();
        base_eqx_x.bam = eqx_bam.to_string_lossy().into_owned();

        // Simple mode (untiled & --tile-size 60)
        let (_simple_var, simple_vcf) =
            assert_m_eq_eqx_and_tiled(&base_eqx_m, &base_eqx_x, "simple");
        // Confirm >=5 bp (6D) deletion at chr1:260 kept VD=7 / DP=10 (7 > 2*3*(1-6/150)=5.76 entered no_passing_reads,
        // which counted the 3 `150=` wt spanning reads!) and pos 504 sequencing error was present before `-t` dedup
        assert!(
            simple_vcf.contains("chr1\t260\t") && simple_vcf.contains(";TYPE=Deletion;DP=10;VD=7;"),
            "Simple COMPAT_OFF must preserve VD=7/DP=10 at 6D deletion (no_passing_reads), got:\n{simple_vcf}"
        );
        assert!(
            simple_vcf.contains("chr1\t504\t"),
            "without -t dedup, pos 504 has 2 reads and must be called"
        );
        assert!(
            simple_vcf.contains("<DUP>"),
            "Simple COMPAT_OFF must call <DUP> SV identically across M and --eqx"
        );

        // `-t` Dedup mode (untiled & --tile-size 60): `74=1X75=` deduplicated against `150=`, dropping pos 504!
        let mut dedup_m = base_eqx_m.clone();
        dedup_m.dedup = true;
        let mut dedup_x = base_eqx_x.clone();
        dedup_x.dedup = true;
        let (_dedup_var, dedup_vcf) = assert_m_eq_eqx_and_tiled(&dedup_m, &dedup_x, "dedup");
        assert!(
            !dedup_vcf.contains("chr1\t504\t"),
            "-t dedup under COMPAT_OFF must deduplicate 74=1X75= against 150= and drop chr1:504"
        );

        // Amplicon `-a` mode (8-col BED covering SNV, MNP, 6D deletion, and 74=1X3D72= loci)
        let eqx_amp_bed = dir.path().join("eqx_amp.bed");
        fs::write(
            &eqx_amp_bed,
            "chr1\t74\t225\tAMP1\t0\t+\t79\t220\n\
             chr1\t199\t355\tAMP2\t0\t+\t204\t350\n\
             chr1\t309\t460\tAMP3\t0\t+\t314\t455\n",
        )
        .expect("write eqx_amp.bed");
        let mut amp_m = base_eqx_m.clone();
        amp_m.region = None;
        amp_m.bed = Some(eqx_amp_bed.to_string_lossy().into_owned());
        amp_m.amplicon = Some("10:0.90".to_string());
        amp_m.zero_based = true;
        amp_m.zero_based_defined = true;
        let mut amp_x = amp_m.clone();
        amp_x.bam = eqx_bam.to_string_lossy().into_owned();
        assert_m_eq_eqx_and_tiled(&amp_m, &amp_x, "amplicon");

        // Somatic mode (untiled & --tile-size 60)
        let mut som_m = base_eqx_m.clone();
        som_m.bam = format!("{}|{}", m_bam.display(), m_norm_bam.display());
        som_m.sample = "EQX_T|EQX_N".to_string();
        let mut som_x = som_m.clone();
        som_x.bam = format!("{}|{}", eqx_bam.display(), eqx_norm_bam.display());
        assert_m_eq_eqx_and_tiled(&som_m, &som_x, "somatic");

        // =========================================================================
        // (b) PR #402 Duplex Read E2E Rescue (`104M1I2M2D1M1D5M1D2M9D27M`, `-r 1`)
        // =========================================================================
        let pr402_seq = b"AATCCTCTGTTTGGAAACCAGCCCGATTCAAGGAGGGTTCTGATGCACTGCGGTGAATTTTTGGCAATGAGCGGGCCAGCAGCTCAATAGAGGCGAGAATCTACAAAAAAAAAAAAAAAAAAAAGAAAAAAGAAAAAAAAAG";
        let pr402_qual_ascii = b"BBFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=74??44444444FFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        let pr402_ref = b"AATCCTCTGTTTGGAAACCAGCCCGATTCAAGGAGGGTTCTGATGCACTGCGGTGAATTTTTGGCAATGAGCGGGCCAGCAGCTCAATAGAGGCGAGAATCTACAAAAAAAAAAAGAAAAAAAAAAGAAAAAAAAAGAAAAAAGAAAAAAAAAGAAAGAAAGAAAAAGAAAAAACAGAAAGAAGAATGAAAATCTGGGTG";
        let pr402_fa = write_multi_contig_fasta(dir.path(), "wave2_pr402", &[("chr1", pr402_ref)]);
        let pr402_bam = dir.path().join("wave2_pr402.bam");
        let pr402_ops = [
            (104, Kind::Match),
            (1, Kind::Insertion),
            (2, Kind::Match),
            (2, Kind::Deletion),
            (1, Kind::Match),
            (1, Kind::Deletion),
            (5, Kind::Match),
            (1, Kind::Deletion),
            (2, Kind::Match),
            (9, Kind::Deletion),
            (27, Kind::Match),
        ];
        let pr402_phred: Vec<u8> = pr402_qual_ascii.iter().map(|&q| q - 33).collect();
        write_multi_contig_bam(
            &pr402_bam,
            &[("chr1", pr402_ref.len())],
            vec![mk_contig_rec(
                "pr402_duplex_1",
                0,
                Flags::empty(),
                1,
                &pr402_ops,
                pr402_seq.to_vec(),
                pr402_phred,
                None,
            )],
        )
        .expect("wave2_pr402.bam");

        let pr402_vj_cfg = Config {
            reference: pr402_fa.to_string_lossy().into_owned(),
            bam: pr402_bam.to_string_lossy().into_owned(),
            sample: "PR402".to_string(),
            sample_explicit: true,
            region: Some("chr1:1-180".to_string()),
            min_reads: 1,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let pr402_vj_var = run_via_core_run(&pr402_vj_cfg, "pr402_vj", true);
        let pr402_vj_vcf = run_via_core_run(&pr402_vj_cfg, "pr402_vj", false);
        assert!(
            pr402_vj_var.trim().is_empty() && extract_variants(&pr402_vj_vcf).is_empty(),
            "COMPAT_VARDICTJAVA_1_8_3 must skip PR #402 JavaThrows read and emit 0 variants"
        );
        assert_eq!(
            pr402_vj_cfg.exception_counter.load(Ordering::Relaxed),
            2,
            "both .var and .vcf runs under COMPAT_VARDICTJAVA_1_8_3 must count the PR #402 JavaThrows read"
        );

        let mut pr402_off_cfg = pr402_vj_cfg.clone();
        pr402_off_cfg.exception_counter =
            std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
        pr402_off_cfg.compat = COMPAT_OFF;
        let pr402_off_var = run_via_core_run(&pr402_off_cfg, "pr402_off", true);
        let pr402_off_vcf = run_via_core_run(&pr402_off_cfg, "pr402_off", false);
        let pr402_off_vars = extract_variants(&pr402_off_vcf);
        assert_eq!(pr402_off_cfg.exception_counter.load(Ordering::Relaxed), 0);
        assert_eq!(
            pr402_off_vars.len(),
            2,
            "COMPAT_OFF must rescue PR #402 duplex read (104M14D11I9D27M -> Complex + Deletion), got:\n{pr402_off_vcf}"
        );
        assert!(
            !pr402_off_var.trim().is_empty()
                && pr402_off_vars[0].starts_with("chr1\t113\t.\tAAAG\tA\t")
                && pr402_off_vars[0].contains("TYPE=Deletion;")
                && pr402_off_vars[1].starts_with("chr1\t118\t.\tAAAAAAAAAG\tA\t")
                && pr402_off_vars[1].contains("TYPE=Deletion;"),
            "expected rescued Deletion variants (canonically 5' left-aligned to chr1:113 AAAG>A by Switch 35 and reclassified from stale Complex to Deletion by Switch 29) from AstraZeneca-NGS/VarDictJava#402 read, got:\n{}",
            pr402_off_vars.join("\n")
        );

        let mut pr402_sw8_only = pr402_vj_cfg.clone();
        pr402_sw8_only.exception_counter =
            std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
        let mut p_sw8 = COMPAT_VARDICTJAVA_1_8_3;
        p_sw8.cigar_homopolymer_merge = true;
        pr402_sw8_only.compat = p_sw8;
        let pr402_sw8_vars =
            extract_variants(&run_via_core_run(&pr402_sw8_only, "pr402_sw8", false));
        assert_eq!(pr402_sw8_only.exception_counter.load(Ordering::Relaxed), 0);
        assert!(
            pr402_sw8_vars.len() == 2
                && pr402_sw8_vars[0].starts_with("chr1\t115\t.\tAGAA\tA\t")
                && pr402_sw8_vars[0].contains("TYPE=Complex;")
                && pr402_sw8_vars[1].starts_with("chr1\t118\t.\tAAAAAAAAAG\tA\t"),
            "isolated cigar_homopolymer_merge (canonical_vcf_complex_left_align=false) must retain unshifted chr1:115 AGAA>A, got:\n{}",
            pr402_sw8_vars.join("\n")
        );

        // =========================================================================
        // (c) UB-5 Discordant <DUP> / <INV> VCF Preservation + Override
        // =========================================================================
        let ub5_len = 1_500usize;
        let ub5_seq = lcg_ref_bytes(0x0B05_D15C_5678_9ABC, ub5_len);
        let ub5_fa = write_multi_contig_fasta(dir.path(), "wave2_ub5", &[("chr1", &ub5_seq)]);
        let ub5_bam = dir.path().join("wave2_ub5.bam");
        let mut ub5_recs = Vec::new();
        // Wild-type coverage around <DUP> (190..260) and <INV> (780..860)
        for &wstart in &[185usize, 785] {
            for i in 0..4usize {
                let s = wstart + i * 2;
                ub5_recs.push(mk_contig_rec(
                    &format!("ub5_wt_{wstart}_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(70, Kind::Match)],
                    ub5_seq[s - 1..s - 1 + 70].to_vec(),
                    vec![40; 70],
                    None,
                ));
            }
        }
        // Discordant-only <DUP>: 8 pure-50M forward reads at 450, mate reverse at 200 (SPLITREAD=0;SPANPAIR=8)
        for i in 0..8usize {
            ub5_recs.push(mk_contig_rec(
                &format!("ub5_dup_f_{i}"),
                0,
                Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                450,
                &[(50, Kind::Match)],
                ub5_seq[449..499].to_vec(),
                vec![40; 50],
                Some((0, 200, -250)),
            ));
        }
        // Discordant-only <INV>: 8 forward-forward reads at 1200 (mate 800, tlen=-400) +
        // 4 reverse-reverse reads at 1210 (mate 810, tlen=-400), pure 50M -> SPLITREAD=0;SPANPAIR=8
        for i in 0..8usize {
            ub5_recs.push(mk_contig_rec(
                &format!("ub5_inv_ff_{i}"),
                0,
                Flags::SEGMENTED,
                1200,
                &[(50, Kind::Match)],
                ub5_seq[1199..1249].to_vec(),
                vec![40; 50],
                Some((0, 800, -400)),
            ));
        }
        for i in 0..4usize {
            ub5_recs.push(mk_contig_rec(
                &format!("ub5_inv_rr_{i}"),
                0,
                Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                1210,
                &[(50, Kind::Match)],
                ub5_seq[1209..1259].to_vec(),
                vec![40; 50],
                Some((0, 810, -400)),
            ));
        }
        write_multi_contig_bam(&ub5_bam, &[("chr1", ub5_len)], ub5_recs).expect("wave2_ub5.bam");

        let ub5_vj_cfg = Config {
            reference: ub5_fa.to_string_lossy().into_owned(),
            bam: ub5_bam.to_string_lossy().into_owned(),
            sample: "UB5_S".to_string(),
            sample_explicit: true,
            region: Some("chr1:150-1350".to_string()),
            sv_min_len: 100,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        assert!(
            extract_variants(&run_via_core_run(&ub5_vj_cfg, "ub5_vj", false)).is_empty(),
            "default VCF must drop discordant-only SVs (SPLITREAD=0;SPANPAIR=8)"
        );

        let mut ub5_off_cfg = ub5_vj_cfg.clone();
        ub5_off_cfg.compat = COMPAT_OFF;
        assert_eq!(ub5_off_cfg.vcf_min_splitreads, 1);
        assert!(!ub5_off_cfg.vcf_min_splitreads_explicit);
        let ub5_off_vars = extract_variants(&run_via_core_run(&ub5_off_cfg, "ub5_off", false));
        assert!(
            ub5_off_vars
                .iter()
                .any(|l| l.contains("\t<DUP>\t") && l.contains(";SPLITREAD=0;SPANPAIR=8\t"))
                && ub5_off_vars
                    .iter()
                    .any(|l| l.contains("\t<INV>\t") && l.contains(";SPLITREAD=0;SPANPAIR=8\t")),
            "COMPAT_OFF must emit discordant-only <DUP> and <INV> with SPLITREAD=0;SPANPAIR=8, got:\n{}",
            ub5_off_vars.join("\n")
        );

        let mut ub5_exp1_cfg = ub5_off_cfg.clone();
        ub5_exp1_cfg.vcf_min_splitreads_explicit = true;
        assert!(
            extract_variants(&run_via_core_run(&ub5_exp1_cfg, "ub5_exp1", false)).is_empty(),
            "explicit vcf_min_splitreads_explicit=true (min=1) must drop SPLITREAD=0 SVs under COMPAT_OFF"
        );

        let mut ub5_min2_cfg = ub5_off_cfg.clone();
        ub5_min2_cfg.vcf_min_splitreads = 2;
        assert!(
            extract_variants(&run_via_core_run(&ub5_min2_cfg, "ub5_min2", false)).is_empty(),
            "vcf_min_splitreads=2 must drop SPLITREAD=0 SVs under COMPAT_OFF"
        );

        // =========================================================================
        // (d) UB-6 Boundary Mate Clustering, sv_lazy_mate_pileup Side::Three Tiled
        //     Conservation, & exact_binary_half_even (1 / 20_000 == 5e-5 -> 0.0001)
        // =========================================================================
        // d1. UB-6 boundary mate clustering: split-refined svfdup at pe=500 -> 499 + svrdup mstart=499
        let ub6_len = 1_200usize;
        let mut ub6_seq = lcg_ref_bytes(0x0B06_BEEF_CAFE_1234, ub6_len);
        ub6_seq[198] = b'G'; // 1-based 199 != 1-based 499 ('A') so homology shift stops at tbp=200
        ub6_seq[498] = b'A';
        let ub6_anchor_200 = b"TTCGAAGGTTCCAAGGTTCC";
        ub6_seq[199..219].copy_from_slice(ub6_anchor_200);
        let ub6_fa = write_multi_contig_fasta(dir.path(), "wave2_ub6", &[("chr1", &ub6_seq)]);
        let ub6_bam = dir.path().join("wave2_ub6.bam");
        let mut ub6_recs = Vec::new();
        for i in 0..4usize {
            let s = 165 + i * 2;
            ub6_recs.push(mk_contig_rec(
                &format!("ub6_ref_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(150, Kind::Match)],
                ub6_seq[s - 1..s - 1 + 150].to_vec(),
                vec![40; 150],
                None,
            ));
        }
        // 8 forward reads at 450 (50M20S -> end = 500, soft3 = 500, 20S = ub6_anchor_200), mate at 200
        for i in 0..8usize {
            let mut seq = ub6_seq[449..499].to_vec();
            seq.extend_from_slice(ub6_anchor_200);
            ub6_recs.push(mk_contig_rec(
                &format!("ub6_fdup_{i}"),
                0,
                Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                450,
                &[(50, Kind::Match), (20, Kind::SoftClip)],
                seq,
                vec![40; 70],
                Some((0, 200, -300)),
            ));
        }
        // 4 reverse reads at 560 (50M) with mate forward at mstart = 499 (< mark_pe 500, == decremented pe 499!)
        for i in 0..4usize {
            ub6_recs.push(mk_contig_rec(
                &format!("ub6_rdup_{i}"),
                0,
                Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
                560,
                &[(50, Kind::Match)],
                ub6_seq[559..609].to_vec(),
                vec![40; 50],
                Some((0, 499, 110)),
            ));
        }
        write_multi_contig_bam(&ub6_bam, &[("chr1", ub6_len)], ub6_recs).expect("wave2_ub6.bam");

        let mut ub6_cfg = Config {
            reference: ub6_fa.to_string_lossy().into_owned(),
            bam: ub6_bam.to_string_lossy().into_owned(),
            sample: "UB6_S".to_string(),
            sample_explicit: true,
            region: Some("chr1:150-700".to_string()),
            sv_min_len: 100,
            realign: 0,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let ub6_vj_var = run_via_core_run(&ub6_cfg, "ub6_vj", true);
        ub6_cfg.compat = COMPAT_OFF;
        let ub6_off_var = run_via_core_run(&ub6_cfg, "ub6_off", true);
        assert!(
            ub6_vj_var.lines().any(|l| l.ends_with("\t8-8-1")),
            "default UB-6 must leave mstart=499 svrdup unmarked (clusters=1: 8-8-1), got:\n{ub6_vj_var}"
        );
        assert!(
            ub6_off_var.lines().any(|l| l.ends_with("\t8-8-2")),
            "COMPAT_OFF UB-6 must mark mstart=499 svrdup (clusters 1->2: 8-8-2), got:\n{ub6_off_var}"
        );

        // d2. sv_lazy_mate_pileup Side::Three <INV> across >9.6 kbp distant mate window
        //     (with halo overlap between Tile 0 [9000..9999] and Tile 1 [10000..10999] over 9850..9900):
        //     tiled (--tile-size 1000) == untiled conservation under COMPAT_OFF
        let inv3_len = 12_000usize;
        let mut inv3_seq = lcg_ref_bytes(0x51DE_0003_7788_99AA, inv3_len);
        let inv3_target_200 = b"GGGAAATTTCCCGGGAAATT";
        inv3_seq[180..200].copy_from_slice(inv3_target_200); // 1-based 181..=200
        inv3_seq[200] = b'A';
        inv3_seq[9898] = b'A';
        inv3_seq[9899] = b'T';
        inv3_seq[199] = b'T';
        let inv3_fa = write_multi_contig_fasta(dir.path(), "wave2_inv3", &[("chr1", &inv3_seq)]);
        let inv3_bam = dir.path().join("wave2_inv3.bam");
        let mut inv3_recs = Vec::new();
        for k in 0..12usize {
            let s = 180 + (k % 5);
            inv3_recs.push(mk_contig_rec(
                &format!("inv3_mate_wt_{k}"),
                0,
                if k % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(50, Kind::Match)],
                inv3_seq[s - 1..s - 1 + 50].to_vec(),
                vec![40; 50],
                None,
            ));
        }
        for k in 0..10usize {
            let s = 9870 + (k % 5);
            inv3_recs.push(mk_contig_rec(
                &format!("inv3_local_wt_{k}"),
                0,
                if k % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(50, Kind::Match)],
                inv3_seq[s - 1..s - 1 + 50].to_vec(),
                vec![40; 50],
                None,
            ));
        }
        let mut rc_200 = inv3_target_200.to_vec();
        vardictrust_core::util::reverse_complement(&mut rc_200);
        for k in 0..8usize {
            // Side::Three cluster at 9850..9900 (seen by BOTH Tile 0 [9000..9999] and Tile 1 [10000..10999]'s halo!)
            let mut seq = inv3_seq[9849..9899].to_vec();
            seq.extend_from_slice(&rc_200);
            inv3_recs.push(mk_contig_rec(
                &format!("inv3_split_{k}"),
                0,
                Flags::SEGMENTED,
                9850,
                &[(50, Kind::Match), (20, Kind::SoftClip)],
                seq,
                vec![40; 70],
                Some((0, 190, -9660)),
            ));
        }
        write_multi_contig_bam(&inv3_bam, &[("chr1", inv3_len)], inv3_recs)
            .expect("wave2_inv3.bam");

        let inv3_bed = dir.path().join("wave2_inv3.bed");
        fs::write(
            &inv3_bed,
            "chr1\t99\t300\tSEG_UP\nchr1\t8999\t11500\tSEG_DOWN\n",
        )
        .expect("write wave2_inv3.bed");
        let inv3_untiled_cfg = Config {
            reference: inv3_fa.to_string_lossy().into_owned(),
            bam: inv3_bam.to_string_lossy().into_owned(),
            sample: "INV3_S".to_string(),
            sample_explicit: true,
            bed: Some(inv3_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            deldupvar: false,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_OFF,
            threads: 1,
            ..Config::default()
        };
        let inv3_var_u = run_via_core_run(&inv3_untiled_cfg, "inv3_u", true);
        let inv3_vcf_u = run_via_core_run(&inv3_untiled_cfg, "inv3_u", false);
        assert!(
            inv3_vcf_u.contains("chr1\t200\t.\t")
                && inv3_vcf_u.contains("\t<INV>\t")
                && inv3_vcf_u.contains(";DP=20;END=9899;VD=8;")
                && inv3_vcf_u.contains(";SVTYPE=INV;SVLEN=9699;")
                && inv3_vcf_u.contains("\t0/1:20:8:12,8:"),
            "expected canonical 1-bp upstream Side::Three <INV> at chr1:200 (AstraZeneca-NGS/VarDictJava#398) with END=9899 and reconciled mate-window DP=20 (RD=12 + VD=8) under COMPAT_OFF, got:\n{inv3_vcf_u}"
        );
        let mut inv3_tiled_cfg = inv3_untiled_cfg.clone();
        inv3_tiled_cfg.tile_size = Some(1_000);
        inv3_tiled_cfg.threads = 4;
        let inv3_var_t = run_via_core_run(&inv3_tiled_cfg, "inv3_t1000", true);
        let inv3_vcf_t = run_via_core_run(&inv3_tiled_cfg, "inv3_t1000", false);
        assert_eq!(
            inv3_var_t, inv3_var_u,
            "COMPAT_OFF sv_lazy_mate_pileup Side::Three <INV> .var must match across tiled and untiled runs"
        );
        assert_eq!(
            inv3_vcf_t, inv3_vcf_u,
            "COMPAT_OFF sv_lazy_mate_pileup Side::Three <INV> .vcf must match across tiled and untiled runs"
        );

        // d3. exact_binary_half_even: 1 / 20_000 == 5e-5 -> AF=0.0001 under COMPAT_OFF vs 0.0000 / 0 under default
        let tie_len = 200usize;
        let mut tie_seq = lcg_ref_bytes(0x5E05_0001_2000_0000, tie_len);
        tie_seq[89] = b'A'; // chr1:90
        let tie_fa = write_multi_contig_fasta(dir.path(), "wave2_tie5e5", &[("chr1", &tie_seq)]);
        let tie_bam = dir.path().join("wave2_tie5e5.bam");
        let mut tie_recs = Vec::with_capacity(20_000);
        {
            let mut vseq = tie_seq[64..114].to_vec(); // start = 65, len = 50 -> covers chr1:90
            vseq[90 - 65] = b'G';
            tie_recs.push(mk_contig_rec(
                "tie_var_0",
                0,
                Flags::empty(),
                65,
                &[(50, Kind::Match)],
                vseq,
                vec![40; 50],
                None,
            ));
        }
        for i in 0..19_999usize {
            let s = 60 + (i % 10);
            tie_recs.push(mk_contig_rec(
                &format!("tie_wt_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(50, Kind::Match)],
                tie_seq[s - 1..s - 1 + 50].to_vec(),
                vec![40; 50],
                None,
            ));
        }
        write_multi_contig_bam(&tie_bam, &[("chr1", tie_len)], tie_recs).expect("wave2_tie5e5.bam");

        let mut tie_cfg = Config {
            reference: tie_fa.to_string_lossy().into_owned(),
            bam: tie_bam.to_string_lossy().into_owned(),
            sample: "TIE_S".to_string(),
            sample_explicit: true,
            region: Some("chr1:90-90".to_string()),
            omit_end_tag: false,
            min_reads: 1,
            freq: 0.0,
            af_threshold: 0.0,
            af_threshold_truthy_zero: true,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        // Without `-p`, default truncates 5e-5 -> 0.0 (`!(0.0 > 0.0)` drops the site),
        // whereas COMPAT_OFF rounds 5e-5 -> 0.0001 > 0.0 and emits it!
        assert!(
            run_via_core_run(&tie_cfg, "tie_nop_vj", true)
                .trim()
                .is_empty(),
            "default -f 0.0 without -p drops 1/20000 (5e-5 -> 0.0 <= 0.0)"
        );
        let mut tie_nop_off = tie_cfg.clone();
        tie_nop_off.compat = COMPAT_OFF;
        assert_eq!(
            run_via_core_run(&tie_nop_off, "tie_nop_off", true)
                .lines()
                .next()
                .unwrap()
                .split('\t')
                .nth(14),
            Some("0.0001"),
            "COMPAT_OFF -f 0.0 without -p must rescue 1/20000 as 0.0001 > 0.0"
        );

        // With `-p` (`freq = -1.0`), default emits 0.0000 / AF=0 vs COMPAT_OFF 0.0001 / AF=0.0001
        tie_cfg.pileup = true;
        let tie_vj_var = run_via_core_run(&tie_cfg, "tie_vj", true);
        let tie_vj_vcf = run_via_core_run(&tie_cfg, "tie_vj", false);
        let tie_vj_snv_row = tie_vj_var
            .lines()
            .find(|l| l.split('\t').nth(6) == Some("G"))
            .unwrap_or_else(|| panic!("missing G row in tie_vj_var:\n{tie_vj_var}"));
        assert_eq!(
            tie_vj_snv_row.split('\t').nth(14),
            Some("0"),
            "default 1/20000 (5e-5) .var AlleleFreq must truncate to 0, got: {tie_vj_snv_row}"
        );
        let tie_vj_line = &extract_variants(&tie_vj_vcf)[0];
        assert!(
            tie_vj_line.contains(";DP=20000;END=90;VD=1;AF=0;") && tie_vj_line.contains(";HIAF=0;"),
            "default 1/20000 (5e-5) .vcf must emit AF=0 and HIAF=0, got: {tie_vj_line}"
        );

        tie_cfg.compat = COMPAT_OFF;
        let tie_off_var = run_via_core_run(&tie_cfg, "tie_off", true);
        let tie_off_vcf = run_via_core_run(&tie_cfg, "tie_off", false);
        let tie_off_snv_row = tie_off_var
            .lines()
            .find(|l| l.split('\t').nth(6) == Some("G"))
            .unwrap_or_else(|| panic!("missing G row in tie_off_var:\n{tie_off_var}"));
        assert_eq!(
            tie_off_snv_row.split('\t').nth(14),
            Some("0.0001"),
            "COMPAT_OFF 1/20000 (5e-5) .var AlleleFreq must round to 0.0001, got: {tie_off_snv_row}"
        );
        let tie_off_line = &extract_variants(&tie_off_vcf)[0];
        assert!(
            tie_off_line.contains(";DP=20000;VD=1;AF=0.0001;")
                && !tie_off_line.contains(";END=")
                && tie_off_line.contains(";HIAF=0.0001;")
                && tie_off_line.contains(":0.0001:"),
            "COMPAT_OFF 1/20000 (5e-5) .vcf must omit non-SV END= and emit AF=0.0001, HIAF=0.0001, and FORMAT AF=0.0001, got: {tie_off_line}"
        );

        // =========================================================================
        // (e) Discordant-Only <INV> (`SPLITREAD=0`) in >= 100x Wild-Type Mate Window:
        //     True Mate-Window DP (`DP=120`, NOT fabricated `2 * cnt`!) + Tiled == Untiled
        // =========================================================================
        let inv_disc_len = 12_000usize;
        let inv_disc_seq = lcg_ref_bytes(0xD15C_1470_0120_BEEF, inv_disc_len);
        let inv_disc_fa = write_multi_contig_fasta(
            dir.path(),
            "wave2_inv_disc_deep",
            &[("chr1", &inv_disc_seq)],
        );
        let inv_disc_bam = dir.path().join("wave2_inv_disc_deep.bam");
        let mut inv_disc_recs = Vec::new();
        // 120 wild-type 50M reads covering 200..=239 (bp = midpoint(me=240, rms=200) = 220 -> true DP = 120!)
        for k in 0..120usize {
            let s = 190 + (k % 10);
            inv_disc_recs.push(mk_contig_rec(
                &format!("inv_disc_mate_wt_{k}"),
                0,
                if k % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(50, Kind::Match)],
                inv_disc_seq[s - 1..s - 1 + 50].to_vec(),
                vec![40; 50],
                None,
            ));
        }
        // Local wild-type coverage in SEG_DOWN around 9850..9910
        for k in 0..10usize {
            let s = 9855 + (k % 5);
            inv_disc_recs.push(mk_contig_rec(
                &format!("inv_disc_local_wt_{k}"),
                0,
                if k % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(50, Kind::Match)],
                inv_disc_seq[s - 1..s - 1 + 50].to_vec(),
                vec![40; 50],
                None,
            ));
        }
        // Pure 50M discordant inversion pairs (`SPLITREAD=0`) at 9850..9910 (overlapped by BOTH
        // Tile 0 [9000..9999] and Tile 1 [10000..10999]'s halo under `--tile-size 1000`):
        // 8 FF reads (svfinv3: mstart=190, mend=240) + 6 RR reads (svrinv3: mstart=200, mend=250)
        for k in 0..8usize {
            inv_disc_recs.push(mk_contig_rec(
                &format!("inv_disc_ff_{k}"),
                0,
                Flags::SEGMENTED,
                9850,
                &[(50, Kind::Match)],
                inv_disc_seq[9849..9899].to_vec(),
                vec![40; 50],
                Some((0, 190, -9660)),
            ));
        }
        for k in 0..6usize {
            inv_disc_recs.push(mk_contig_rec(
                &format!("inv_disc_rr_{k}"),
                0,
                Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                9860,
                &[(50, Kind::Match)],
                inv_disc_seq[9859..9909].to_vec(),
                vec![40; 50],
                Some((0, 200, -9660)),
            ));
        }
        write_multi_contig_bam(&inv_disc_bam, &[("chr1", inv_disc_len)], inv_disc_recs)
            .expect("wave2_inv_disc_deep.bam");

        let inv_disc_bed = dir.path().join("wave2_inv_disc_deep.bed");
        fs::write(
            &inv_disc_bed,
            "chr1\t99\t350\tSEG_UP\nchr1\t8999\t11500\tSEG_DOWN\n",
        )
        .expect("write wave2_inv_disc_deep.bed");
        let inv_disc_vj_cfg = Config {
            reference: inv_disc_fa.to_string_lossy().into_owned(),
            bam: inv_disc_bam.to_string_lossy().into_owned(),
            sample: "INVDISC_S".to_string(),
            sample_explicit: true,
            bed: Some(inv_disc_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            deldupvar: false,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        assert!(
            extract_variants(&run_via_core_run(&inv_disc_vj_cfg, "inv_disc_vj", false)).is_empty(),
            "COMPAT_VARDICTJAVA_1_8_3 must drop SPLITREAD=0 <INV> in VCF"
        );

        let mut inv_disc_off_cfg = inv_disc_vj_cfg.clone();
        inv_disc_off_cfg.compat = COMPAT_OFF;
        let inv_disc_var_u = run_via_core_run(&inv_disc_off_cfg, "inv_disc_off_u", true);
        let inv_disc_vcf_u = run_via_core_run(&inv_disc_off_cfg, "inv_disc_off_u", false);
        let inv_disc_vars_u = extract_variants(&inv_disc_vcf_u);
        assert_eq!(
            inv_disc_vars_u.len(),
            1,
            "COMPAT_OFF must emit exactly 1 discordant-only <INV> in VCF, got:\n{inv_disc_vcf_u}"
        );
        assert!(
            inv_disc_vars_u[0].contains("\t<INV>\t")
                && inv_disc_vars_u[0].contains(";DP=134;")
                && inv_disc_vars_u[0].contains(";VD=14;")
                && inv_disc_vars_u[0].contains(";SPLITREAD=0;SPANPAIR=8\tGT:DP:VD:AD:AF:RD:ALD\t0/1:134:14:120,14:"),
            "COMPAT_OFF <INV> must report reconciled mate-window DP=134 (RD=120 + VD=14, NOT fabricated 2*cnt=16!) with SPLITREAD=0;SPANPAIR=8, got:\n{}",
            inv_disc_vars_u[0]
        );

        let mut inv_disc_tiled_cfg = inv_disc_off_cfg.clone();
        inv_disc_tiled_cfg.tile_size = Some(1_000);
        inv_disc_tiled_cfg.threads = 4;
        let inv_disc_var_t = run_via_core_run(&inv_disc_tiled_cfg, "inv_disc_off_t1000", true);
        let inv_disc_vcf_t = run_via_core_run(&inv_disc_tiled_cfg, "inv_disc_off_t1000", false);
        assert_eq!(
            inv_disc_var_t, inv_disc_var_u,
            "COMPAT_OFF discordant-only <INV> .var must match byte-for-byte across tiled and untiled runs"
        );
        assert_eq!(
            inv_disc_vcf_t, inv_disc_vcf_u,
            "COMPAT_OFF discordant-only <INV> .vcf must match byte-for-byte across tiled and untiled runs"
        );

        let mut inv_disc_exp_cfg = inv_disc_off_cfg.clone();
        inv_disc_exp_cfg.vcf_min_splitreads_explicit = true;
        assert!(
            extract_variants(&run_via_core_run(&inv_disc_exp_cfg, "inv_disc_exp1", false))
                .is_empty(),
            "vcf_min_splitreads_explicit=true must drop SPLITREAD=0 <INV> again under COMPAT_OFF"
        );
    }

    #[test]
    fn compat_off_wave3_reconcile_sorted_realign_utr172_and_fai393_e2e() {
        let dir = tempfile::tempdir().expect("tempdir");
        let flip_nt = |b: u8| -> u8 {
            match b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            }
        };

        // =========================================================================
        // (a) `reconcile_vd_dp` (`VarDictJava #92`, `#386`, `#400`):
        //     `w3_rec` exercises `#92` (`DP < VD` / `AF > 1.0`) E2E on a 200-bp `<DUP>`
        //     across `chr1:200..=399` (`sv_min_len = 150`), while `#386` (`ADJAF > 1.0`)
        //     and `#400` (`HICNT > HICOV`) are verified directly in
        //     `tovars::tests::compat_off_reconcile_vd_dp_clamps_dp_af_adjaf_and_hicov`:
        //     - 2 wild-type reads covering `399` (`HICOV = 2` since `<dup>` in
        //       `non_insertion_variants` starts with `'+'` and is skipped by `calc_hicov`)
        //     - 2 forward split reads `60M20S` at `340..=399` (`DP = 2 + 2 = 4` at `399`)
        //     - 8 reverse split reads `20S60M` at `200..=259` paired with 8 forward
        //       discordant mates `60M` at `330..=389` (ending before `399`).
        //     Under `COMPAT_VARDICTJAVA_1_8_3`, this triggers `#92` (`VD > DP`, `AF > 1.0`);
        //     under `COMPAT_OFF`, `reconcile_vd_dp` enforces `0 <= VD <= DP`,
        //     `0.0 <= AF <= 1.0`, `0.0 <= ADJAF <= 1.0`, `0 <= HICNT <= HICOV`, and
        //     `0.0 <= HIAF <= 1.0`.
        // =========================================================================
        let mut rec_ref = lcg_ref_bytes(0x9238_6400_CAFE_BABE, 600);
        // Pin junction bases around 200 and 399 so `modify_cigar` preserves 20S soft-clips
        rec_ref[198] = b'A'; // pos 199 (before 200)
        rec_ref[199] = b'C'; // pos 200 (first DUP base)
        rec_ref[398] = b'G'; // pos 399 (last DUP base != A -> 20S at 200 won't absorb into 199)
        rec_ref[399] = b'T'; // pos 400 (after DUP != C -> 20S at 400 won't absorb into 400)

        let rec_fa = write_multi_contig_fasta(dir.path(), "w3_rec", &[("chr1", &rec_ref)]);
        let mut rec_reads = Vec::new();
        for i in 0..2usize {
            let start = 360 + i * 2;
            rec_reads.push(mk_contig_rec(
                &format!("dup_rec_wt_{i}"),
                0,
                if i == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                start,
                &[(80, Kind::Match)],
                rec_ref[start - 1..start - 1 + 80].to_vec(),
                vec![38; 80],
                None,
            ));
        }
        for i in 0..2usize {
            let mut fseq = rec_ref[339..399].to_vec(); // 60M at 340..=399
            fseq.extend_from_slice(&rec_ref[199..219]); // 20S matching 200..=219
            rec_reads.push(mk_contig_rec(
                &format!("dup_rec_fsplit_{i}"),
                0,
                Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                340,
                &[(60, Kind::Match), (20, Kind::SoftClip)],
                fseq,
                vec![38; 80],
                Some((0, 200, -200)),
            ));
        }
        for i in 0..8usize {
            let mut rseq = rec_ref[379..399].to_vec(); // 20S matching 380..=399
            rseq.extend_from_slice(&rec_ref[199..259]); // 60M at 200..=259
            rec_reads.push(mk_contig_rec(
                &format!("dup_rec_rsplit_{i}"),
                0,
                Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
                200,
                &[(20, Kind::SoftClip), (60, Kind::Match)],
                rseq,
                vec![38; 80],
                Some((0, 330, 200)),
            ));
            rec_reads.push(mk_contig_rec(
                &format!("dup_rec_fdisc_{i}"),
                0,
                Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                330,
                &[(60, Kind::Match)],
                rec_ref[329..389].to_vec(), // 330..=389 (ends before 399!)
                vec![38; 60],
                Some((0, 200, -200)),
            ));
        }
        let rec_bam = dir.path().join("w3_rec.bam");
        write_multi_contig_bam(&rec_bam, &[("chr1", rec_ref.len())], rec_reads)
            .expect("write w3_rec.bam");
        let rec_bed = dir.path().join("w3_rec.bed");
        fs::write(&rec_bed, "chr1\t180\t440\tREC_GENE\n").expect("write w3_rec.bed");

        let rec_vj_cfg = Config {
            reference: rec_fa.to_string_lossy().into_owned(),
            bam: rec_bam.to_string_lossy().into_owned(),
            sample: "REC_SMPL".to_string(),
            sample_explicit: true,
            bed: Some(rec_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            sv_min_len: 150,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let rec_vj_var = run_core_var(&rec_vj_cfg).expect("rec_vj_var");
        let rec_vj_vcf = run_core_vcf(&rec_vj_cfg).expect("rec_vj_vcf");
        assert!(
            rec_vj_var.lines().any(|l| {
                let cols: Vec<&str> = l.split('\t').collect();
                cols.len() == 36
                    && cols[7].parse::<i32>().unwrap_or(0) < cols[8].parse::<i32>().unwrap_or(0)
            }),
            "COMPAT_VARDICTJAVA_1_8_3 .var must exhibit #92 VD > DP (TotalCov < VarCov), got:\n{rec_vj_var}"
        );
        assert!(
            extract_variants(&rec_vj_vcf).iter().any(|l| {
                l.contains("\t<DUP>\t")
                    && l.split('\t').nth(7).is_some_and(|info| {
                        let mut dp = 0i32;
                        let mut vd = 0i32;
                        for kv in info.split(';') {
                            if let Some(v) = kv.strip_prefix("DP=") {
                                dp = v.parse().unwrap_or(0);
                            } else if let Some(v) = kv.strip_prefix("VD=") {
                                vd = v.parse().unwrap_or(0);
                            }
                        }
                        vd > dp
                    })
            }),
            "COMPAT_VARDICTJAVA_1_8_3 VCF must exhibit #92 VD > DP (DP=6;VD=10), got:\n{rec_vj_vcf}"
        );

        let mut rec_off_cfg = rec_vj_cfg.clone();
        rec_off_cfg.compat = COMPAT_OFF;
        let rec_off_var = run_core_var(&rec_off_cfg).expect("rec_off_var");
        let rec_off_vcf = run_core_vcf(&rec_off_cfg).expect("rec_off_vcf");
        assert!(
            extract_variants(&rec_off_vcf)
                .iter()
                .any(|l| l.contains("\t<DUP>\t")),
            "COMPAT_OFF must emit <DUP> SV with reconciled depths/frequencies, got:\n{rec_off_vcf}"
        );

        // Verify ALL reconciled invariants on `.var` and `.vcf` under `COMPAT_OFF`
        for line in rec_off_var.lines().filter(|l| !l.trim().is_empty()) {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 36);
            let dp: i32 = cols[7].parse().expect("dp");
            let vd: i32 = cols[8].parse().expect("vd");
            let af: f64 = cols[14].parse().expect("af");
            let hiaf: f64 = cols[22].parse().expect("hiaf");
            let adjaf: f64 = cols[23].parse().expect("adjaf");
            let hicnt: i32 = cols[28].parse().expect("hicnt");
            let hicov: i32 = cols[29].parse().expect("hicov");
            assert!(0 <= vd && vd <= dp, "expected 0 <= VD <= DP in {line}");
            assert!((0.0..=1.0).contains(&af), "expected AF in [0,1] in {line}");
            assert!(
                (0.0..=1.0).contains(&adjaf),
                "expected ADJAF in [0,1] in {line}"
            );
            assert!(
                0 <= hicnt && hicnt <= hicov,
                "expected 0 <= HICNT <= HICOV in {line}"
            );
            assert!(
                (0.0..=1.0).contains(&hiaf),
                "expected HIAF in [0,1] in {line}"
            );
        }
        for line in extract_variants(&rec_off_vcf) {
            let info = line.split('\t').nth(7).expect("INFO");
            let mut dp = None;
            let mut vd = None;
            for kv in info.split(';') {
                if let Some(v) = kv.strip_prefix("DP=") {
                    dp = Some(v.parse::<i32>().expect("DP"));
                } else if let Some(v) = kv.strip_prefix("VD=") {
                    vd = Some(v.parse::<i32>().expect("VD"));
                } else if let Some(v) = kv.strip_prefix("AF=") {
                    let af: f64 = v.parse().expect("AF");
                    assert!((0.0..=1.0).contains(&af), "VCF AF out of [0,1]: {line}");
                } else if let Some(v) = kv.strip_prefix("ADJAF=") {
                    let adjaf: f64 = v.parse().expect("ADJAF");
                    assert!(
                        (0.0..=1.0).contains(&adjaf),
                        "VCF ADJAF out of [0,1]: {line}"
                    );
                } else if let Some(v) = kv.strip_prefix("HIAF=") {
                    let hiaf: f64 = v.parse().expect("HIAF");
                    assert!((0.0..=1.0).contains(&hiaf), "VCF HIAF out of [0,1]: {line}");
                }
            }
            let (dp, vd) = (dp.expect("DP present"), vd.expect("VD present"));
            assert!(0 <= vd && vd <= dp, "VCF VD > DP: {line}");
        }

        // =========================================================================
        // (b) `coordinate_sorted_vars` (`UB-3` / `#282` / `#34 PB-1`):
        //     4 variant loci on `chr1:100-600`: `152` (bucket 8 at cap 16), `260`
        //     (bucket 4), `511` (bucket 15), and `512` (bucket 0) — so JavaHashMap
        //     iterates `[512, 260, 152, 511]` out of coordinate order!
        // =========================================================================
        let mut sort_ref = lcg_ref_bytes(0x2820_0034_BEEF_CAFE, 800);
        for &p in &[152usize, 260, 511, 512] {
            sort_ref[p - 1] = b'A';
        }
        let sort_fa = write_multi_contig_fasta(dir.path(), "w3_sort", &[("chr1", &sort_ref)]);
        let mut sort_reads = Vec::new();
        for &(locus, alt_b, alt_cnt) in &[
            (152usize, b'G', 6usize),
            (260usize, b'C', 8usize),
            (511usize, b'T', 5usize),
            (512usize, b'G', 10usize),
        ] {
            for i in 0..20usize {
                let start = locus - 25 + (i % 5);
                let mut seq = sort_ref[start - 1..start - 1 + 60].to_vec();
                // Keep 511 and 512 on separate clusters or non-overlapping alt subsets:
                // for 511 and 512 (adjacent), only mutate the target locus when i < alt_cnt
                // (use disjoint read indices for 511 vs 512 on overlapping window? No,
                // emit separate 40-bp reads only for 152 and 260, and for 511/512 share
                // one 20-read pool so total depth at 511 and 512 is cleanly 20!).
                if locus < 500 {
                    if i < alt_cnt {
                        seq[locus - start] = alt_b;
                    }
                    sort_reads.push(mk_contig_rec(
                        &format!("s_{locus}_{i}"),
                        0,
                        if i % 2 == 1 {
                            Flags::REVERSE_COMPLEMENTED
                        } else {
                            Flags::empty()
                        },
                        start,
                        &[(60, Kind::Match)],
                        seq,
                        vec![38; 60],
                        None,
                    ));
                }
            }
        }
        // Shared 20-read pool across 485..=550 so depth is exactly 20 at both 511 and 512:
        // reads 0..5 carry 511 A>T (AF = 5/20 = 0.25); reads 6..16 carry 512 A>G (AF = 10/20 = 0.50);
        // reads 16..20 are pure reference (avoiding MNP fusion on same read!).
        for i in 0..20usize {
            let start = 486 + (i % 5);
            let mut seq = sort_ref[start - 1..start - 1 + 60].to_vec();
            if i < 5 {
                seq[511 - start] = b'T';
            } else if (6..16).contains(&i) {
                seq[512 - start] = b'G';
            }
            sort_reads.push(mk_contig_rec(
                &format!("s_511_512_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                start,
                &[(60, Kind::Match)],
                seq,
                vec![38; 60],
                None,
            ));
        }
        let sort_bam = dir.path().join("w3_sort.bam");
        write_multi_contig_bam(&sort_bam, &[("chr1", sort_ref.len())], sort_reads)
            .expect("write w3_sort.bam");
        let sort_bed = dir.path().join("w3_sort.bed");
        fs::write(&sort_bed, "chr1\t99\t600\tSORT_GENE\n").expect("write w3_sort.bed");

        let sort_vj_cfg = Config {
            reference: sort_fa.to_string_lossy().into_owned(),
            bam: sort_bam.to_string_lossy().into_owned(),
            sample: "SORT_SMPL".to_string(),
            sample_explicit: true,
            bed: Some(sort_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            fisher: true,
            omit_end_tag: true,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let parse_var_starts = |var_text: &str| -> Vec<i32> {
            var_text
                .lines()
                .filter(|l| !l.trim().is_empty())
                .map(|l| {
                    l.split('\t')
                        .nth(3)
                        .expect("col 4 Start")
                        .parse::<i32>()
                        .expect("parse Start")
                })
                .collect()
        };
        let sort_vj_var = run_core_var(&sort_vj_cfg).expect("sort_vj_var");
        let vj_starts = parse_var_starts(&sort_vj_var);
        assert_eq!(
            vj_starts,
            vec![512, 260, 152, 511],
            "COMPAT_VARDICTJAVA_1_8_3 must preserve JavaHashMap bucket order [512, 260, 152, 511]"
        );

        let mut sort_off_cfg = sort_vj_cfg.clone();
        sort_off_cfg.compat = COMPAT_OFF;
        let sort_off_var_u = run_core_var(&sort_off_cfg).expect("sort_off_var_u");
        let sort_off_vcf_u = run_core_vcf(&sort_off_cfg).expect("sort_off_vcf_u");
        let off_starts = parse_var_starts(&sort_off_var_u);
        assert_eq!(
            off_starts,
            vec![152, 260, 511, 512],
            "COMPAT_OFF must emit .var rows in strictly ascending coordinate order"
        );
        assert!(off_starts.windows(2).all(|w| w[0] < w[1]));

        // Tiled == untiled conservation under `COMPAT_OFF`
        let mut sort_off_tiled = sort_off_cfg.clone();
        sort_off_tiled.tile_size = Some(120);
        sort_off_tiled.threads = 4;
        let sort_off_var_t = run_core_var(&sort_off_tiled).expect("sort_off_var_t");
        let sort_off_vcf_t = run_core_vcf(&sort_off_tiled).expect("sort_off_vcf_t");
        assert_eq!(
            sort_off_var_t, sort_off_var_u,
            "COMPAT_OFF coordinate-sorted .var must be byte-identical across tiled and untiled runs"
        );
        assert_eq!(
            sort_off_vcf_t, sort_off_vcf_u,
            "COMPAT_OFF coordinate-sorted .vcf must be byte-identical across tiled and untiled runs"
        );

        let native_vars = extract_variants(&sort_off_vcf_u);
        assert_eq!(native_vars.len(), 4);

        // Pipe isolated `coordinate_sorted_vars` `.var` into `perl VarDictJava/VarDict/var2vcf_valid.pl`
        if Command::new("perl")
            .arg("-v")
            .output()
            .is_ok_and(|o| o.status.success())
        {
            let mut sort_iso_cfg = sort_vj_cfg.clone();
            sort_iso_cfg.compat.coordinate_sorted_vars = true;
            let sort_iso_var = run_core_var(&sort_iso_cfg).expect("sort_iso_var");
            let sort_iso_vars =
                extract_variants(&run_core_vcf(&sort_iso_cfg).expect("sort_iso_vcf"));
            let perl_iso_vars = run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-N", "SORT_SMPL", "-E", "-f", "0.01"],
                &sort_iso_var,
            );
            assert_eq!(
                sort_iso_vars, perl_iso_vars,
                "isolated coordinate_sorted_vars VCF must match perl var2vcf_valid.pl byte-for-byte"
            );

            let perl_vars = run_perl_var2vcf(
                "var2vcf_valid.pl",
                &["-N", "SORT_SMPL", "-E", "-f", "0.01"],
                &sort_off_var_u,
            );
            let perl_canonical_gt: Vec<String> = perl_vars
                .iter()
                .map(|l| l.replace("\t1/0:", "\t0/1:"))
                .collect();
            assert!(
                native_vars.iter().all(|l| !l.contains("\t1/0:")),
                "COMPAT_OFF must canonicalize 1/0 -> 0/1: {native_vars:?}"
            );
            assert_eq!(
                native_vars, perl_canonical_gt,
                "native COMPAT_OFF VCF must match perl var2vcf_valid.pl on coordinate-sorted .var with canonical 0/1 GT"
            );
        }

        // =========================================================================
        // (c1) `exact_35_overlap` (`PB-2`): 35-bp large insertion assembly where
        //      `rem5 = 25 < rem3 = 35` with 2 mismatches (`indices 6 and 16`):
        //      dropped under `COMPAT_VARDICTJAVA_1_8_3`, rescued under `COMPAT_OFF`.
        // =========================================================================
        let ins35_ref: Vec<u8> = (0..1000)
            .map(|i| if i % 2 == 0 { b'T' } else { b'C' })
            .collect();
        let motif: Vec<u8> = (0..60)
            .map(|k| b"ACGT"[(k * 7 + (k / 4) * 3 + (k / 16)) % 4])
            .collect();
        let mut s3_rev_35 = motif[..35].to_vec();
        s3_rev_35[34] = b'G'; // != ins35_ref[499] ('C') -> prevents modify_cigar absorption at 500
        let s3_35: Vec<u8> = s3_rev_35.iter().copied().rev().collect();
        let mut s5_25 = motif[..25].to_vec();
        s5_25[6] = flip_nt(s5_25[6]);
        s5_25[16] = flip_nt(s5_25[16]);
        assert_ne!(s5_25[0], ins35_ref[498]); // 'A' != 'T' -> prevents modify_cigar absorption at 499
        let s5_read_bytes: Vec<u8> = s5_25.iter().copied().rev().collect();

        let ins35_fa = write_multi_contig_fasta(dir.path(), "w3_ins35", &[("chr1", &ins35_ref)]);
        let mut ins35_reads = Vec::new();
        for i in 0..8usize {
            // 3' soft-clip at pos 500: start = 450, 50M35S (covers 450..=499, clip key = 500)
            let mut seq3 = ins35_ref[449..499].to_vec();
            seq3.extend_from_slice(&s3_35);
            ins35_reads.push(mk_contig_rec(
                &format!("ins35_sc3_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                450,
                &[(50, Kind::Match), (35, Kind::SoftClip)],
                seq3,
                vec![38; 85],
                None,
            ));
            // 5' soft-clip at pos 500: start = 500, 25S50M (clip key = 500, covers 500..=549)
            let mut seq5 = s5_read_bytes.clone();
            seq5.extend_from_slice(&ins35_ref[499..549]);
            ins35_reads.push(mk_contig_rec(
                &format!("ins35_sc5_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                500,
                &[(25, Kind::SoftClip), (50, Kind::Match)],
                seq5,
                vec![38; 75],
                None,
            ));
        }
        for i in 0..4usize {
            let start = 470 + i * 2;
            ins35_reads.push(mk_contig_rec(
                &format!("ins35_wt_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                start,
                &[(70, Kind::Match)],
                ins35_ref[start - 1..start - 1 + 70].to_vec(),
                vec![38; 70],
                None,
            ));
        }
        let ins35_bam = dir.path().join("w3_ins35.bam");
        write_multi_contig_bam(&ins35_bam, &[("chr1", ins35_ref.len())], ins35_reads)
            .expect("write w3_ins35.bam");
        let ins35_vj_cfg = Config {
            reference: ins35_fa.to_string_lossy().into_owned(),
            bam: ins35_bam.to_string_lossy().into_owned(),
            sample: "INS35".to_string(),
            sample_explicit: true,
            region: Some("chr1:400-600".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        assert!(
            extract_variants(&run_core_vcf(&ins35_vj_cfg).expect("ins35_vj_vcf")).is_empty(),
            "COMPAT_VARDICTJAVA_1_8_3 must drop rem5=25 < rem3=35 2-mismatch 35bp insertion"
        );
        let mut ins35_off_cfg = ins35_vj_cfg.clone();
        ins35_off_cfg.compat = COMPAT_OFF;
        let ins35_off_vcf = run_core_vcf(&ins35_off_cfg).expect("ins35_off_vcf");
        let ins35_vars = extract_variants(&ins35_off_vcf);
        assert_eq!(
            ins35_vars.len(),
            1,
            "COMPAT_OFF must rescue the 35-bp insertion via exact_35_overlap, got:\n{ins35_off_vcf}"
        );
        assert!(
            ins35_vars[0].contains("chr1\t499\t") && ins35_vars[0].contains(";TYPE=Insertion;"),
            "expected rescued 35-bp Insertion at chr1:499, got: {}",
            ins35_vars[0]
        );

        // =========================================================================
        // (c2) `exact_cigar_dlen_match` (`PB-4`): 7 reads with a `5D` deletion at
        //      chr1:260 (deleted 261..=265) + 3 reads spanning 200..=365 that are
        //      wild-type across 260..=266 (`h.cnt = 3`) and carry a `15D` deletion
        //      downstream at 311..=325 (`110M15D40M`).
        //      `7 > 2 * 3 * (1 - 5/150) = 5.8` enters `no_passing_reads`:
        //      - `COMPAT_VARDICTJAVA_1_8_3`: `"15D"` substring-matches `"5D"`, returning
        //        `no_passing_reads == true` and inflating `5D` `VD` from `7` to `10`!
        //      - `COMPAT_OFF`: `15 != 5`, `no_passing_reads == false`, keeping `VD=7, DP=10`.
        // =========================================================================
        let mut dlen_ref = lcg_ref_bytes(0xD15D_0005_1234_5678, 600);
        // Prevent any homopolymer shift at 260..=266 and 310..=326
        dlen_ref[259] = b'A'; // 260
        dlen_ref[260] = b'C'; // 261 (5D start)
        dlen_ref[264] = b'G'; // 265 (5D end != A)
        dlen_ref[265] = b'T'; // 266 (post-5D != C)
        dlen_ref[309] = b'A'; // 310
        dlen_ref[310] = b'C'; // 311 (15D start)
        dlen_ref[324] = b'G'; // 325 (15D end != A)
        dlen_ref[325] = b'T'; // 326 (post-15D != C)

        let dlen_fa = write_multi_contig_fasta(dir.path(), "w3_dlen", &[("chr1", &dlen_ref)]);
        let mut dlen_reads = Vec::new();
        for i in 0..7usize {
            let start = 200 + (i % 4);
            let left = 260 - start + 1;
            let right = 150 - left;
            let mut seq = dlen_ref[start - 1..260].to_vec();
            seq.extend_from_slice(&dlen_ref[265..265 + right]);
            dlen_reads.push(mk_contig_rec(
                &format!("dlen_5d_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                start,
                &[
                    (left, Kind::Match),
                    (5, Kind::Deletion),
                    (right, Kind::Match),
                ],
                seq,
                vec![38; 150],
                None,
            ));
        }
        for i in 0..3usize {
            // start = 201: 110M covers 201..=310 (wild-type across 260..=266!), 15D deletes 311..=325, 40M covers 326..=365
            let mut seq = dlen_ref[200..310].to_vec();
            seq.extend_from_slice(&dlen_ref[325..365]);
            dlen_reads.push(mk_contig_rec(
                &format!("dlen_span_15d_{i}"),
                0,
                if i == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                201,
                &[(110, Kind::Match), (15, Kind::Deletion), (40, Kind::Match)],
                seq,
                vec![38; 150],
                None,
            ));
        }
        let dlen_bam = dir.path().join("w3_dlen.bam");
        write_multi_contig_bam(&dlen_bam, &[("chr1", dlen_ref.len())], dlen_reads)
            .expect("write w3_dlen.bam");
        let dlen_vj_cfg = Config {
            reference: dlen_fa.to_string_lossy().into_owned(),
            bam: dlen_bam.to_string_lossy().into_owned(),
            sample: "DLEN_SMPL".to_string(),
            sample_explicit: true,
            region: Some("chr1:220-290".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let dlen_vj_vcf = run_core_vcf(&dlen_vj_cfg).expect("dlen_vj_vcf");
        assert!(
            dlen_vj_vcf.contains("chr1\t260\t") && dlen_vj_vcf.contains(";DP=10;VD=10;AF=1;"),
            "COMPAT_VARDICTJAVA_1_8_3 must match '5D' inside '15D' and inflate VD to 10, got:\n{dlen_vj_vcf}"
        );
        let mut dlen_off_cfg = dlen_vj_cfg.clone();
        dlen_off_cfg.compat = COMPAT_OFF;
        let dlen_off_vcf = run_core_vcf(&dlen_off_cfg).expect("dlen_off_vcf");
        assert!(
            dlen_off_vcf.contains("chr1\t260\t") && dlen_off_vcf.contains(";DP=10;VD=7;AF=0.7;"),
            "COMPAT_OFF exact_cigar_dlen_match must ignore 15D and preserve DP=10;VD=7;AF=0.7, got:\n{dlen_off_vcf}"
        );

        // =========================================================================
        // (d) `VarDict #172` (`3'_UTR` apostrophes in 4-column BED col 4):
        //     Verify both default R-port (`stats::hypergeom`, `fisher = false`) and
        //     `--fisher` (`fisher = true`) succeed with zero quote-truncation errors
        //     and preserve `XXX_exon_11_3'_UTR` intact in `.var` column 2.
        // =========================================================================
        let utr_bed = dir.path().join("w3_utr172.bed");
        fs::write(&utr_bed, "chr1\t140\t280\tXXX_exon_11_3'_UTR\n").expect("write w3_utr172.bed");
        for fisher_flag in [false, true] {
            let utr_cfg = Config {
                reference: sort_fa.to_string_lossy().into_owned(),
                bam: sort_bam.to_string_lossy().into_owned(),
                sample: "UTR172".to_string(),
                sample_explicit: true,
                bed: Some(utr_bed.to_string_lossy().into_owned()),
                zero_based: true,
                zero_based_defined: true,
                col_chr: 0,
                col_start: 1,
                col_end: 2,
                col_seg_start: 1,
                col_seg_end: 2,
                col_gene: Some(3),
                column_for_chromosome: Some(0),
                fisher: fisher_flag,
                freq: 0.01,
                af_threshold: 0.01,
                compat: COMPAT_OFF,
                threads: 1,
                ..Config::default()
            };
            let utr_var = run_core_var(&utr_cfg).expect("utr_var");
            let utr_vcf = run_core_vcf(&utr_cfg).expect("utr_vcf");
            let expected_cols = if fisher_flag { 38 } else { 36 };
            let utr_lines: Vec<&str> = utr_var.lines().filter(|l| !l.trim().is_empty()).collect();
            assert_eq!(utr_lines.len(), 2, "expected 152 and 260 in UTR172 window");
            for line in &utr_lines {
                let cols: Vec<&str> = line.split('\t').collect();
                assert_eq!(cols.len(), expected_cols);
                assert_eq!(cols[1], "XXX_exon_11_3'_UTR");
            }
            assert_eq!(extract_variants(&utr_vcf).len(), 2);
        }

        // =========================================================================
        // (e) `VarDictJava #393`:
        //     1. BED interval starting past `.fai` contig end (`800`-bp `chr1` with
        //        `chr1\t110000\t110100\tG`) -> `Err(VardictError::Parse)` mentioning
        //        `"past end of contig"`.
        //     2. BED interval referencing contig `chrZ` absent from `.fai` (when BAM
        //        has `chrZ`) -> `Err(VardictError::Parse)` mentioning `.fai` missing contig.
        // =========================================================================
        let past_end_bed = dir.path().join("w3_past_end_393.bed");
        fs::write(&past_end_bed, "chr1\t110000\t110100\tPAST_END\n")
            .expect("write w3_past_end_393.bed");
        let past_end_cfg = Config {
            reference: sort_fa.to_string_lossy().into_owned(),
            bam: sort_bam.to_string_lossy().into_owned(),
            sample: "FAI393".to_string(),
            sample_explicit: true,
            bed: Some(past_end_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            threads: 1,
            ..Config::default()
        };
        let past_err = run_core_vcf(&past_end_cfg).expect_err("expected #393 past-end error");
        let VardictError::Parse(past_msg) = past_err else {
            panic!("expected VardictError::Parse for #393 past-end BED, got: {past_err:?}");
        };
        assert!(
            past_msg.contains("past end of contig"),
            "expected 'past end of contig' in #393 error, got: {past_msg}"
        );

        let chrz_bam = dir.path().join("w3_chrz_393.bam");
        write_multi_contig_bam(
            &chrz_bam,
            &[("chrZ", 500)],
            vec![mk_contig_rec(
                "chrz_r1",
                0,
                Flags::empty(),
                60,
                &[(50, Kind::Match)],
                vec![b'A'; 50],
                vec![38; 50],
                None,
            )],
        )
        .expect("write w3_chrz_393.bam");
        let chrz_bed = dir.path().join("w3_chrz_393.bed");
        fs::write(&chrz_bed, "chrZ\t50\t200\tMISSING_CHR\n").expect("write w3_chrz_393.bed");
        let chrz_cfg = Config {
            reference: sort_fa.to_string_lossy().into_owned(),
            bam: chrz_bam.to_string_lossy().into_owned(),
            sample: "FAI393_CHRZ".to_string(),
            sample_explicit: true,
            bed: Some(chrz_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            threads: 1,
            ..Config::default()
        };
        let chrz_err = run_core_vcf(&chrz_cfg).expect_err("expected #393 missing-contig error");
        let VardictError::Parse(chrz_msg) = chrz_err else {
            panic!("expected VardictError::Parse for #393 missing .fai contig, got: {chrz_err:?}");
        };
        assert!(
            past_msg.contains("does not contain contig")
                || past_msg.contains("not found in FASTA index")
                || chrz_msg.contains("does not contain contig")
                || chrz_msg.contains("not found in FASTA index"),
            "expected missing .fai contig message in #393 error, got: {chrz_msg}"
        );
    }

    #[test]
    fn wave4_single_switch_diff_confinement_negative_controls_and_single_primer_e2e() {
        ensure_fastas_converted();
        let droot = data_root();
        let dir = tempfile::tempdir().expect("tempdir");

        // =========================================================================
        // (0) Live Perl `var2vcf_valid.pl` & `var2vcf_paired.pl` raw `-f <TEXT>`
        //     VCF header & FILTER ID parity (`AstraZeneca-NGS/VarDict@009e017`,
        //     `MHH-Bioinformatics-Hematology/vardictcpp#4`)
        // =========================================================================
        let run_perl_full = |script_name: &str, args: &[&str], var_stdin: &str| -> String {
            let script = perl_var2vcf_script(script_name);
            let mut child = Command::new("perl")
                .env("LC_ALL", "C")
                .arg(&script)
                .args(args)
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .stderr(Stdio::piped())
                .spawn()
                .expect("spawn perl var2vcf");
            let mut stdin = child.stdin.take().expect("perl stdin");
            let out = std::thread::scope(|s| {
                let w = s.spawn(move || {
                    stdin.write_all(var_stdin.as_bytes()).expect("write stdin");
                });
                let res = child.wait_with_output().expect("wait perl");
                w.join().expect("join stdin");
                res
            });
            assert!(
                out.status.success(),
                "perl {} {:?} failed: {}",
                script.display(),
                args,
                String::from_utf8_lossy(&out.stderr)
            );
            String::from_utf8(out.stdout).expect("perl utf8")
        };

        let parse_f_hdr_and_filters = |vcf: &str| -> (Vec<String>, Vec<(String, String)>) {
            let hdrs = vcf
                .lines()
                .filter(|l| {
                    l.starts_with("##FILTER=<ID=f")
                        && l.contains("Description=\"Allele frequency < ")
                })
                .map(str::to_string)
                .collect();
            let flts = vcf
                .lines()
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
                .map(|l| {
                    let c: Vec<&str> = l.split('\t').collect();
                    (
                        format!("{}:{}:{}>{}", c[0], c[1], c[3], c[4]),
                        c[6].to_string(),
                    )
                })
                .collect();
            (hdrs, flts)
        };

        let b37_fa = droot.join("VarDictJava/testdata/fastas/GRCh37.fa");
        let hg19_fa = droot.join("VarDictJava/testdata/fastas/hg19.fa");
        let vj_bams =
            droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
        let na_bam = vj_bams.join("NA24385_chr_1_246981051_246981611.bam");
        let colo_pair = format!(
            "{}|{}",
            vj_bams.join("Colo829-18_S3-sort.bam").display(),
            vj_bams.join("Colo829-19_S4-sort.bam").display()
        );

        for (raw_f, num_f, truthy_zero) in [
            ("0", 0.0, false),
            ("0.0", 0.0, true),
            ("0.050", 0.05, false),
            ("1e-5", 1e-5, false),
            (".01", 0.01, false),
        ] {
            let single_f_cfg = Config {
                reference: b37_fa.to_string_lossy().into_owned(),
                bam: na_bam.to_string_lossy().into_owned(),
                sample: "NA24385".to_string(),
                region: Some("1:246981051-246981611".to_string()),
                freq: num_f,
                af_threshold: num_f,
                af_threshold_truthy_zero: truthy_zero,
                af_threshold_raw: Some(raw_f.to_string()),
                fisher: true,
                omit_end_tag: true,
                threads: 1,
                ..Config::default()
            };
            let s_var = run_core_var(&single_f_cfg).expect("single .var");
            let s_perl = run_perl_full(
                "var2vcf_valid.pl",
                &["-N", "NA24385", "-E", "-f", raw_f],
                &s_var,
            );
            let s_rust = run_core_vcf(&single_f_cfg).expect("single .vcf");
            assert_eq!(
                parse_f_hdr_and_filters(&s_perl),
                parse_f_hdr_and_filters(&s_rust),
                "single-sample raw -f {raw_f} mismatch vs var2vcf_valid.pl"
            );

            let paired_f_cfg = Config {
                reference: hg19_fa.to_string_lossy().into_owned(),
                bam: colo_pair.clone(),
                sample: "TUMOR|NORMAL".to_string(),
                region: Some("chr1:755917-756517".to_string()),
                freq: num_f,
                af_threshold: num_f,
                af_threshold_truthy_zero: truthy_zero,
                af_threshold_raw: Some(raw_f.to_string()),
                fisher: true,
                threads: 1,
                ..Config::default()
            };
            let p_var = run_core_var(&paired_f_cfg).expect("paired .var");
            let p_perl = run_perl_full(
                "var2vcf_paired.pl",
                &["-N", "TUMOR|NORMAL", "-f", raw_f],
                &p_var,
            );
            let p_rust = run_core_vcf(&paired_f_cfg).expect("paired .vcf");
            assert_eq!(
                parse_f_hdr_and_filters(&p_perl),
                parse_f_hdr_and_filters(&p_rust),
                "paired somatic raw -f {raw_f} mismatch vs var2vcf_paired.pl"
            );
        }

        // =========================================================================
        // (a) Switch 18 (`somatic_continue_after_bad_var`, `joachimwolff/VarDictJava#4`,
        //     `clintval/vartovcf#139`, `clintval/vartovcf#149`)
        //     1. Positive: `ArgumentNA_Tumor.bam|ArgumentNA_Normal.bam` recovers secondary
        //        multi-allelic somatic & StrongLOH alleles when isolated Switch 18 is enabled.
        //     2. Negative control: clean biallelic somatic pair has 0-byte diff vs default.
        // =========================================================================
        let mut sw18_only = COMPAT_VARDICTJAVA_1_8_3;
        sw18_only.somatic_continue_after_bad_var = true;
        let argna_vj_cfg = Config {
            reference: hg19_fa.to_string_lossy().into_owned(),
            bam: format!(
                "{}|{}",
                vj_bams.join("ArgumentNA_Tumor.bam").display(),
                vj_bams.join("ArgumentNA_Normal.bam").display()
            ),
            sample: "TUM|NRM".to_string(),
            region: Some("chr7:140453030-140453070".to_string()),
            base_qual: 25.0,
            freq: -1.0,
            af_threshold: 0.001,
            af_threshold_raw: Some("0.001".to_string()),
            flag_filter: 0x100,
            samfilter_raw: "0x100".to_string(),
            realign: 1,
            minmatch: 20,
            pileup: true,
            fisher: true,
            vcf_all_alleles: true,
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };
        let mut argna_s18_cfg = argna_vj_cfg.clone();
        argna_s18_cfg.compat = sw18_only;
        let argna_vj_vcf = run_core_vcf(&argna_vj_cfg).expect("ArgumentNA default VCF");
        let argna_s18_vcf = run_core_vcf(&argna_s18_cfg).expect("ArgumentNA sw18 VCF");
        assert!(
            !argna_vj_vcf.contains("chr7\t140453033\t.\tG\tT\t")
                && !argna_vj_vcf.contains("chr7\t140453035\t.\tC\tA\t")
                && !argna_vj_vcf.contains("chr7\t140453065\t.\tC\tT\t"),
            "default compat must drop secondary alleles behind bad v1[0]"
        );
        assert!(
            argna_s18_vcf.contains("chr7\t140453033\t.\tG\tT\t")
                && argna_s18_vcf.contains("chr7\t140453035\t.\tC\tA\t")
                && argna_s18_vcf.contains("chr7\t140453065\t.\tC\tT\t"),
            "isolated somatic_continue_after_bad_var must recover 140453033 G>T, 140453035 C>A, and 140453065 C>T"
        );

        // Negative control for Switch 18: clean biallelic somatic pair has 0-byte diff
        let mut clean_seq = lcg_ref_bytes(0xCAFE_1818_0001_0002, 300);
        clean_seq[119] = b'A';
        let clean_fa = write_multi_contig_fasta(dir.path(), "w4_sw18_neg", &[("chr1", &clean_seq)]);
        let clean_t = dir.path().join("w4_sw18_t.bam");
        let clean_n = dir.path().join("w4_sw18_n.bam");
        let mut t_recs = Vec::new();
        let mut n_recs = Vec::new();
        for idx in 0..20usize {
            let start_1b = 95 + (idx % 5);
            let mut rseq = clean_seq[start_1b - 1..start_1b - 1 + 50].to_vec();
            n_recs.push(mk_contig_rec(
                &format!("n_{idx}"),
                0,
                Flags::empty(),
                start_1b,
                &[(50, Kind::Match)],
                rseq.clone(),
                vec![38; 50],
                None,
            ));
            if idx < 8 {
                rseq[120 - start_1b] = b'G';
            }
            t_recs.push(mk_contig_rec(
                &format!("t_{idx}"),
                0,
                Flags::empty(),
                start_1b,
                &[(50, Kind::Match)],
                rseq,
                vec![38; 50],
                None,
            ));
        }
        write_multi_contig_bam(&clean_t, &[("chr1", 300)], t_recs).expect("write clean_t");
        write_multi_contig_bam(&clean_n, &[("chr1", 300)], n_recs).expect("write clean_n");
        let clean_som_vj = Config {
            reference: clean_fa.to_string_lossy().into_owned(),
            bam: format!("{}|{}", clean_t.display(), clean_n.display()),
            sample: "T_CLEAN|N_CLEAN".to_string(),
            region: Some("chr1:80-180".to_string()),
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };
        let mut clean_som_s18 = clean_som_vj.clone();
        clean_som_s18.compat = sw18_only;
        let clean_som_s18_vcf = run_core_vcf(&clean_som_s18).expect("clean som s18");
        assert!(
            clean_som_s18_vcf.contains("##VarDictRustCompat=off\n"),
            "S-08: isolated Switch 18 must stamp ##VarDictRustCompat=off"
        );
        assert_eq!(
            run_core_vcf(&clean_som_vj).expect("clean som vj"),
            clean_som_s18_vcf.replacen("##VarDictRustCompat=off\n", "", 1),
            "Switch 18 negative control must have 0-byte VCF body diff on clean biallelic somatic locus"
        );

        // =========================================================================
        // (b) Switch 19 (`adaptor_all_consensus_dirs`, `AstraZeneca-NGS/VarDictJava#240`,
        //     `AstraZeneca-NGS/VarDictJava#241`, `AstraZeneca-NGS/VarDict#119`)
        //     1. Positive: 3' TruSeq adapter + 3' anchor tail soft-clip realigns into a
        //        false chimeric insertion under default `dir = 0`, suppressed under Switch 19.
        //     2. Negative control: when `config.adaptor` is empty, Switch 19 has 0-byte diff.
        // =========================================================================
        let mut sw19_only = COMPAT_VARDICTJAVA_1_8_3;
        sw19_only.adaptor_all_consensus_dirs = true;
        let motif = b"ACGTACGTAGCTAGCTTGCAACGTTAGCATGC";
        let mut ad_seq: Vec<u8> = (0..400).map(|i| motif[i % motif.len()]).collect();
        ad_seq[174] = b'C'; // 1-based pos 175 ('C' != truseq[0] 'A', so modify_cigar keeps 3' clip at 175)
        ad_seq[175] = b'C'; // 1-based pos 176
        ad_seq[176] = b'C'; // 1-based pos 177 ('CCC' != 'AGA' lookahead)
        let ad_fa = write_multi_contig_fasta(dir.path(), "w4_sw19", &[("chr1", &ad_seq)]);
        let ad_bam = dir.path().join("w4_sw19.bam");
        let truseq = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
        let mut ad_recs = Vec::new();
        for idx in 0..24usize {
            let start_1b = 140 + (idx % 4);
            let flags = if idx % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            if idx < 8 {
                // 35..32M ending at pos 174 (0-based 173), followed by 35S at pos 175 =
                // 20bp TruSeq adapter + 15bp ref[174..189] (< SEED_1=17 so CigarParser keeps clip,
                // >= 10 so find_bi realigns +20bp once adjust_mnp memoizes dir=0 consensus)
                let mut seq = ad_seq[start_1b - 1..174].to_vec();
                seq.extend_from_slice(&truseq[..20]);
                seq.extend_from_slice(&ad_seq[174..189]);
                let m_len = 175 - start_1b;
                let s_len = seq.len() - m_len;
                let q = vec![38u8; seq.len()];
                ad_recs.push(mk_contig_rec(
                    &format!("ad_chim_{idx}"),
                    0,
                    flags,
                    start_1b,
                    &[(m_len, Kind::Match), (s_len, Kind::SoftClip)],
                    seq,
                    q,
                    None,
                ));
            } else if idx < 16 {
                // True 2-bp MNP (AA -> TT) at 1-based 175..=176 triggers `adjust_mnp` on pos 175
                let mut seq = ad_seq[start_1b - 1..start_1b - 1 + 60].to_vec();
                let off_175 = 175 - start_1b;
                seq[off_175] = b'T';
                seq[off_175 + 1] = b'T';
                ad_recs.push(mk_contig_rec(
                    &format!("ad_mnp_{idx}"),
                    0,
                    flags,
                    start_1b,
                    &[(60, Kind::Match)],
                    seq,
                    vec![38; 60],
                    None,
                ));
            } else {
                let seq = ad_seq[start_1b - 1..start_1b - 1 + 60].to_vec();
                ad_recs.push(mk_contig_rec(
                    &format!("ad_ref_{idx}"),
                    0,
                    flags,
                    start_1b,
                    &[(60, Kind::Match)],
                    seq,
                    vec![38; 60],
                    None,
                ));
            }
        }
        write_multi_contig_bam(&ad_bam, &[("chr1", 400)], ad_recs).expect("write w4_sw19.bam");
        let ad_vj_cfg = Config {
            reference: ad_fa.to_string_lossy().into_owned(),
            bam: ad_bam.to_string_lossy().into_owned(),
            sample: "BRCA2_AD".to_string(),
            region: Some("chr1:120-260".to_string()),
            adaptor: vec![String::from_utf8(truseq.to_vec()).expect("utf8")],
            freq: 0.01,
            af_threshold: 0.01,
            vcf_all_alleles: true,
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };
        let mut ad_s19_cfg = ad_vj_cfg.clone();
        ad_s19_cfg.compat = sw19_only;
        let ad_vj_vars = extract_variants(&run_core_vcf(&ad_vj_cfg).expect("ad vj vcf"));
        let ad_s19_vars = extract_variants(&run_core_vcf(&ad_s19_cfg).expect("ad s19 vcf"));
        assert!(
            ad_vj_vars
                .iter()
                .any(|v| v.contains("AGATCGGAAGAGCACACGTC")),
            "default compat (dir=0) must emit chimeric TruSeq adapter insertion, got: {ad_vj_vars:?}"
        );
        assert!(
            !ad_s19_vars
                .iter()
                .any(|v| v.contains("AGATCGGAAGAGCACACGTC")),
            "isolated adaptor_all_consensus_dirs must strip TruSeq adapter chimera, got: {ad_s19_vars:?}"
        );
        assert!(
            ad_s19_vars
                .iter()
                .any(|v| v.starts_with("chr1\t175\t.\tCC\tTT\t")),
            "isolated adaptor_all_consensus_dirs must preserve true non-adapter MNP at chr1:175, got: {ad_s19_vars:?}"
        );

        // Negative control for Switch 19: omitting `adaptor` yields 0-byte diff vs default
        let mut no_ad_vj = ad_vj_cfg.clone();
        no_ad_vj.adaptor.clear();
        let mut no_ad_s19 = no_ad_vj.clone();
        no_ad_s19.compat = sw19_only;
        let no_ad_s19_vcf = run_core_vcf(&no_ad_s19).expect("no_ad s19");
        assert!(
            no_ad_s19_vcf.contains("##VarDictRustCompat=off\n"),
            "S-08: isolated Switch 19 must stamp ##VarDictRustCompat=off"
        );
        assert_eq!(
            run_core_vcf(&no_ad_vj).expect("no_ad vj"),
            no_ad_s19_vcf.replacen("##VarDictRustCompat=off\n", "", 1),
            "Switch 19 negative control (empty adaptor) must have 0-byte VCF body diff"
        );

        // =========================================================================
        // (c) Switch 20 (`canonical_sv_vcf_anchoring`, `AstraZeneca-NGS/VarDictJava#398`,
        //     `clintval/vartovcf#107`, `clintval/vartovcf#192`)
        //     1. Positive: single-sample `<DEL>` & paired `<DEL>` emit canonical 1-bp REF,
        //        signed `SVLEN` (`END - POS == SVLEN.abs()`), and `END;SVTYPE;SVLEN` directly
        //        under `Config::default()` (`omit_end_tag = true`, `vcf_no_end_explicit = false`).
        //     2. Negative control: non-SV `micro.bam` variant rows have 0-byte diff.
        // =========================================================================
        let mut sw20_only = COMPAT_VARDICTJAVA_1_8_3;
        sw20_only.canonical_sv_vcf_anchoring = true;
        let sv_del_cfg = Config {
            reference: hg19_fa.to_string_lossy().into_owned(),
            bam: vj_bams
                .join("Colo829.chr10.DELDiscReverse.bam")
                .to_string_lossy()
                .into_owned(),
            sample: "COLO_DEL".to_string(),
            region: Some("chr10:89700380-89713976".to_string()),
            freq: 0.001,
            af_threshold: 0.001,
            threads: 1,
            compat: sw20_only,
            ..Config::default()
        };
        let sv_del_vcf = run_core_vcf(&sv_del_cfg).expect("Colo829 DELDiscReverse sw20 VCF");
        assert!(
            sv_del_vcf.contains("##ALT=<ID=DEL,Description=\"Deletion\">")
                && sv_del_vcf.contains("##ALT=<ID=DUP,Description=\"Duplication\">")
                && sv_del_vcf.contains("##ALT=<ID=INV,Description=\"Inversion\">"),
            "canonical_sv_vcf_anchoring must emit ##ALT=<ID=DEL|DUP|INV> headers"
        );
        let del_sv_lines: Vec<&str> = sv_del_vcf
            .lines()
            .filter(|l| !l.starts_with('#') && l.contains("\t<DEL>\t"))
            .collect();
        assert!(!del_sv_lines.is_empty(), "expected >= 1 <DEL> line");
        for l in del_sv_lines {
            let cols: Vec<&str> = l.split('\t').collect();
            let pos: i64 = cols[1].parse().expect("pos");
            assert_eq!(cols[3].len(), 1, "canonical <DEL> REF must be 1 bp: {l}");
            let info_map: std::collections::HashMap<&str, &str> = cols[7]
                .split(';')
                .filter_map(|kv| kv.split_once('='))
                .collect();
            let end_p: i64 = info_map["END"].parse().expect("END");
            let svlen: i64 = info_map["SVLEN"].parse().expect("SVLEN");
            assert!(
                svlen < 0 && (end_p - pos) == -svlen,
                "broken <DEL> SVLEN/END: {l}"
            );
        }

        let paired_sv_norm_bam = dir.path().join("w4_colo_del_norm.bam");
        write_multi_contig_bam(&paired_sv_norm_bam, &[("chr10", 135_534_747)], Vec::new())
            .expect("write empty chr10 normal BAM");
        let paired_del_cfg = Config {
            reference: hg19_fa.to_string_lossy().into_owned(),
            bam: format!(
                "{}|{}",
                vj_bams.join("Colo829.chr10.DELDiscReverse.bam").display(),
                paired_sv_norm_bam.display()
            ),
            sample: "CDEL_T|CDEL_N".to_string(),
            region: Some("chr10:89700380-89713976".to_string()),
            freq: 0.001,
            af_threshold: 0.001,
            fisher: true,
            vcf_all_alleles: true,
            threads: 1,
            compat: sw20_only,
            ..Config::default()
        };
        let paired_del_vcf =
            run_core_vcf(&paired_del_cfg).expect("Colo829 DELDiscReverse sw20 paired VCF");
        let p_sv_rows: Vec<&str> = paired_del_vcf
            .lines()
            .filter(|l| !l.starts_with('#') && l.contains("\t<DEL>\t"))
            .collect();
        assert!(
            !p_sv_rows.is_empty(),
            "expected >= 1 paired symbolic <DEL> SV row"
        );
        for l in &p_sv_rows {
            assert!(
                l.contains(";END=") && l.contains(";SVTYPE=DEL;SVLEN=-"),
                "paired symbolic <DEL> row must carry ;END=;SVTYPE=DEL;SVLEN=-...: {l}"
            );
            let cols: Vec<&str> = l.split('\t').collect();
            assert_eq!(
                cols[3].len(),
                1,
                "paired canonical <DEL> REF must be 1 bp: {l}"
            );
        }

        // Negative control for Switch 20 & full COMPAT_OFF: non-SV `micro.bam` variant lines are byte-identical
        let micro_vj = base_micro_config();
        let mut micro_s20 = micro_vj.clone();
        micro_s20.compat = sw20_only;
        let mut micro_off = micro_vj.clone();
        micro_off.compat = COMPAT_OFF;
        let micro_vj_vars = extract_variants(&run_core_vcf(&micro_vj).expect("micro vj"));
        assert_eq!(
            micro_vj_vars,
            extract_variants(&run_core_vcf(&micro_s20).expect("micro s20")),
            "Switch 20 negative control must have 0-byte variant diff on non-SV micro.bam"
        );
        let micro_off_vars = extract_variants(&run_core_vcf(&micro_off).expect("micro COMPAT_OFF"));
        assert!(
            micro_vj_vars[0].contains(";PSTD=1;") && micro_off_vars[0].contains(";PSTD=8.7;"),
            "Switch 48 must upgrade binary PSTD=1 to continuous sample SD PSTD=8.7 on micro.bam: vj={micro_vj_vars:?}, off={micro_off_vars:?}"
        );
        assert_eq!(
            micro_vj_vars
                .iter()
                .map(|r| r.replacen(";PSTD=1;", ";PSTD=8.7;", 1))
                .collect::<Vec<_>>(),
            micro_off_vars,
            "Full COMPAT_OFF must have 0 non-PSTD variant diff on clean non-SV micro.bam"
        );

        // =========================================================================
        // (d) Switch 21 (`paired_somatic_amplicon`, `AstraZeneca-NGS/VarDictJava#378`,
        //     `palakpsheth/VarDictRust#95`) + `--amplicon-single-primer` (`-sp`,
        //     `AstraZeneca-NGS/VarDictJava#303`, `AstraZeneca-NGS/VarDict#191`)
        // =========================================================================
        let mut sw21_only = COMPAT_VARDICTJAVA_1_8_3;
        sw21_only.paired_somatic_amplicon = true;
        let mut spe_seq = lcg_ref_bytes(0x5BE0_2121_0378_0303, 500);
        spe_seq[129] = b'C'; // somatic locus at chr1:130 (C>T in tumor only)
        spe_seq[149] = b'G'; // shared locus at chr1:150 (G>A on AMP1 only in both T & N -> Germline AMPBIAS!)
        let spe_fa = write_multi_contig_fasta(dir.path(), "w4_sw21_spe", &[("chr1", &spe_seq)]);
        let spe_t_bam = dir.path().join("w4_spe_t.bam");
        let spe_n_bam = dir.path().join("w4_spe_n.bam");
        // Two overlapping 5'-primed QIAseq SPE amplicons (`col8 == col3`, start delta 25 > 10):
        // AMP1: [80, 170] with 5' primer [80, 99], insert [100, 170] (`insert_end == end == 170`)
        // AMP2: [105, 195] with 5' primer [105, 124], insert [125, 195] (`insert_end == end == 195`)
        // Reads start at primed 5' edge (`80` / `105`) and shear 34 bp past `end` (`len = 125`),
        // so overlap fraction is `91 / 125 = 0.728 < 0.95` -> dropped without `-sp`, recovered with `-sp`!
        let spe_bed = dir.path().join("w4_spe_amp8.bed");
        fs::write(
            &spe_bed,
            "chr1\t79\t170\tSPE_AMP1\t0\t+\t99\t170\nchr1\t104\t195\tSPE_AMP2\t0\t+\t124\t195\n",
        )
        .expect("write w4_spe_amp8.bed");

        let mut spe_t_recs = Vec::new();
        let mut spe_n_recs = Vec::new();
        for idx in 0..16usize {
            // AMP1 reads starting at 80, length 125 (80..=204, sheared 34 bp past 170)
            let mut s1_t = spe_seq[79..79 + 125].to_vec();
            let s1_n = s1_t.clone();
            if idx < 8 {
                s1_t[130 - 80] = b'T'; // chr1:130 C>T in Tumor AMP1
            }
            if idx < 10 {
                s1_t[150 - 80] = b'A'; // chr1:150 G>A in Tumor AMP1 ONLY (discordant vs AMP2 -> AMPBIAS even with clean normal!)
            }
            spe_t_recs.push(mk_contig_rec(
                &format!("amp1_t_{idx}"),
                0,
                Flags::empty(),
                80,
                &[(125, Kind::Match)],
                s1_t,
                vec![38; 125],
                None,
            ));
            spe_n_recs.push(mk_contig_rec(
                &format!("amp1_n_{idx}"),
                0,
                Flags::empty(),
                80,
                &[(125, Kind::Match)],
                s1_n,
                vec![38; 125],
                None,
            ));

            // AMP2 reads starting at 105, length 125 (105..=229, sheared 34 bp past 195)
            let mut s2_t = spe_seq[104..104 + 125].to_vec();
            let s2_n = s2_t.clone(); // AMP2 has pure reference at chr1:150!
            if idx < 8 {
                s2_t[130 - 105] = b'T'; // chr1:130 C>T concordant in Tumor AMP2 too!
            }
            spe_t_recs.push(mk_contig_rec(
                &format!("amp2_t_{idx}"),
                0,
                Flags::empty(),
                105,
                &[(125, Kind::Match)],
                s2_t,
                vec![38; 125],
                None,
            ));
            spe_n_recs.push(mk_contig_rec(
                &format!("amp2_n_{idx}"),
                0,
                Flags::empty(),
                105,
                &[(125, Kind::Match)],
                s2_n,
                vec![38; 125],
                None,
            ));
        }
        write_multi_contig_bam(&spe_t_bam, &[("chr1", 500)], spe_t_recs).expect("write spe_t");
        write_multi_contig_bam(&spe_n_bam, &[("chr1", 500)], spe_n_recs).expect("write spe_n");

        let mut spe_paired_no_sp = Config {
            reference: spe_fa.to_string_lossy().into_owned(),
            bam: format!("{}|{}", spe_t_bam.display(), spe_n_bam.display()),
            sample: "SPE_T|SPE_N".to_string(),
            bed: Some(spe_bed.to_string_lossy().into_owned()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 6,
            col_seg_end: 7,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            amplicon: Some("10:0.95".to_string()),
            amplicon_single_primer: false,
            freq: 0.05,
            af_threshold: 0.05,
            fisher: true,
            vcf_all_alleles: true,
            threads: 1,
            compat: sw21_only,
            ..Config::default()
        };
        // Without `-sp`, `91 / 125 < 0.95` drops all SPE sheared reads -> 0 variants!
        let no_sp_vars = extract_variants(&run_core_vcf(&spe_paired_no_sp).expect("no_sp vcf"));
        assert!(
            no_sp_vars.is_empty(),
            "without amplicon_single_primer, sheared QIAseq SPE reads (overlap 0.728 < 0.95) must be filtered out, got: {no_sp_vars:?}"
        );

        // With `amplicon_single_primer = true` (`-sp`) + isolated Switch 21:
        spe_paired_no_sp.amplicon_single_primer = true;
        let sp_vcf = run_core_vcf(&spe_paired_no_sp).expect("sp paired amplicon vcf");
        assert!(
            sp_vcf.contains("##INFO=<ID=GDAMP,")
                && sp_vcf.contains("##FILTER=<ID=AMPBIAS,")
                && !sp_vcf.contains(";pSTD")
                && !sp_vcf.contains("\tpSTD"),
            "paired somatic amplicon VCF must declare GDAMP/AMPBIAS and suppress pSTD:\n{sp_vcf}"
        );
        let sp_vars = extract_variants(&sp_vcf);
        assert_eq!(
            sp_vars.len(),
            2,
            "expected chr1:130 PASS + chr1:150 AMPBIAS StrongSomatic rows: {sp_vars:?}"
        );
        assert!(
            sp_vars[0].starts_with("chr1\t130\t.\tC\tT\t")
                && sp_vars[0].contains("\tPASS\tSTATUS=StrongSomatic;")
                && sp_vars[0].contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=0\t"),
            "chr1:130 must be PASS StrongSomatic with GDAMP=2;TLAMP=2: {}",
            sp_vars[0]
        );
        assert!(
            sp_vars[1].starts_with("chr1\t150\t.\tG\tA\t")
                && sp_vars[1].contains("\tAMPBIAS\tSTATUS=StrongSomatic;")
                && sp_vars[1].contains(";GDAMP=1;TLAMP=2;NCAMP=0;AMPFLAG=0\t"),
            "chr1:150 discordant single-amplicon artifact must get FILTER=AMPBIAS even when normal is clean: {}",
            sp_vars[1]
        );
        let sp_var_61 = run_core_var(&spe_paired_no_sp).expect("sp paired amplicon 61-col .var");
        assert_eq!(normalize_var_rows(&sp_var_61, 61).len(), 2);

        // Negative control for Switch 21: non-amplicon somatic run has 0-byte diff vs default
        let mut clean_som_s21 = clean_som_vj.clone();
        clean_som_s21.compat = sw21_only;
        let clean_som_s21_vcf = run_core_vcf(&clean_som_s21).expect("clean som s21");
        assert!(
            clean_som_s21_vcf.contains("##VarDictRustCompat=off\n"),
            "S-08: isolated Switch 21 must stamp ##VarDictRustCompat=off"
        );
        assert_eq!(
            run_core_vcf(&clean_som_vj).expect("clean som vj"),
            clean_som_s21_vcf.replacen("##VarDictRustCompat=off\n", "", 1),
            "Switch 21 negative control must have 0-byte VCF body diff on non-amplicon somatic pair"
        );
    }

    /// Real-data provenance:
    /// - Git-tracked `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24631_sorted.chr1.1000k.bam`
    ///   against `VarDictJava/testdata/fastas/GRCh37.fa` (`1:20095-20105`, `Pos1` closed):
    ///   locks real-data E4 shifted-deletion `-p` pileup hole at `1:20099` behind `1:20098 CAG>C`
    ///   (deep physical BAM read coverage verified directly via `noodles::bam`, `0` `.var` rows
    ///   under default `--compat=vardictjava` vs hydrated `1:20099 A/A DP=139 VD=0` under
    ///   `COMPAT_OFF` Switch 28 `pileup_preserve_shifted_ref`, Issue `#190` W4).
    #[test]
    fn wave5_cross_module_compat_off_e2e() {
        let dir = TempDir::new().expect("tempdir");

        // =========================================================================
        // 1. `-p` `pileup_preserve_shifted_ref` (`AstraZeneca-NGS/VarDictJava#330`)
        //    + `strict_vcf_ad_number_r` (`clintval/vartovcf#101`)
        //    + `omit_nonsv_vcf_end` (`clintval/vartovcf#105`):
        //    At homopolymer start pos=61 (8-bp A run at 61..=68), all reads carry
        //    either a 2D (61..=62) or 3D (61..=63) deletion with zero reference 'A'
        //    reads at 61; both deletions shift 3' (`start_pos > 61`), leaving zero
        //    variants at `start_pos == 61` and `ref_variant == None` under default `-p`.
        //    Default `-p` drops pos 61; `COMPAT_OFF` hydrates & emits `ref_variant` at
        //    pos 61 (`ALT=.`, single `AD`), monotonically sorted, and byte-identical
        //    across untiled and `--tile-size 10`!
        // =========================================================================
        let mut p_ref = lcg_ref_bytes(0x0A15_0330_1234_5678, 220);
        p_ref[59] = b'C'; // pos 60
        for b in &mut p_ref[60..68] {
            *b = b'A'; // 8-bp homopolymer at 61..=68 -> 2D & 3D both shift 3' past pos 61!
        }
        p_ref[68] = b'G'; // pos 69
        let p_fa = write_multi_contig_fasta(dir.path(), "w5_pileup_330", &[("chr1", &p_ref)]);
        let p_bam = dir.path().join("w5_pileup_330.bam");
        let mut p_recs = Vec::new();
        for (del_len, tag) in [(2usize, "d2"), (3usize, "d3")] {
            for i in 0..4usize {
                let start = 42 + (i % 2);
                let left = 60 - start + 1; // match through pos 60, then del_len D starting at pos 61!
                let right = 40usize;
                let mut seq = p_ref[start - 1..60].to_vec();
                seq.extend_from_slice(&p_ref[60 + del_len..60 + del_len + right]);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                p_recs.push(mk_contig_rec(
                    &format!("p_{tag}_{i}"),
                    0,
                    flags,
                    start,
                    &[
                        (left, Kind::Match),
                        (del_len, Kind::Deletion),
                        (right, Kind::Match),
                    ],
                    seq,
                    vec![38; left + right],
                    None,
                ));
            }
        }
        write_multi_contig_bam(&p_bam, &[("chr1", p_ref.len())], p_recs)
            .expect("write w5_pileup_330.bam");

        let p_vj_cfg = Config {
            reference: p_fa.to_string_lossy().into_owned(),
            bam: p_bam.to_string_lossy().into_owned(),
            sample: "P330".to_string(),
            sample_explicit: true,
            region: Some("chr1:55-75".to_string()),
            pileup: true,
            freq: -1.0,
            af_threshold: 0.0,
            omit_end_tag: false,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let p_vj_vcf = run_core_vcf(&p_vj_cfg).expect("p_vj_vcf");
        let p_vj_pos: Vec<i32> = extract_variants(&p_vj_vcf)
            .iter()
            .map(|l| l.split('\t').nth(1).unwrap().parse::<i32>().unwrap())
            .collect();
        assert!(
            !p_vj_pos.contains(&61),
            "default VarDictJava -p must replicate AstraZeneca-NGS/VarDictJava#330 dropped anchor coordinate 61, got: {p_vj_pos:?}"
        );

        let mut p_off_cfg = p_vj_cfg.clone();
        p_off_cfg.compat = COMPAT_OFF;
        let p_off_var_u = run_core_var(&p_off_cfg).expect("p_off_var_u");
        let p_off_vcf_u = run_core_vcf(&p_off_cfg).expect("p_off_vcf_u");
        let mut p_off_tiled = p_off_cfg.clone();
        p_off_tiled.tile_size = Some(10);
        p_off_tiled.threads = 4;
        assert_eq!(
            p_off_var_u,
            run_core_var(&p_off_tiled).expect("p_off_var_t"),
            "COMPAT_OFF -p .var must match across untiled and split-tile runs"
        );
        assert_eq!(
            p_off_vcf_u,
            run_core_vcf(&p_off_tiled).expect("p_off_vcf_t"),
            "COMPAT_OFF -p .vcf must match across untiled and split-tile runs"
        );
        let p_off_rows = extract_variants(&p_off_vcf_u);
        let p_off_pos: Vec<i32> = p_off_rows
            .iter()
            .map(|l| l.split('\t').nth(1).unwrap().parse::<i32>().unwrap())
            .collect();
        // Positions 55..=61 and 64..=75 are covered (62..=63 are 100% deleted across all 8 reads, cov=0);
        // crucially pos 61 (multi-deletion shifted anchor) IS retained under COMPAT_OFF!
        for exp_p in (55..=61).chain(64..=75) {
            assert!(
                p_off_pos.contains(&exp_p),
                "COMPAT_OFF -p must retain coordinate {exp_p}, got: {p_off_pos:?}"
            );
        }
        assert!(
            p_off_pos.windows(2).all(|w| w[0] <= w[1]) && !p_off_pos.contains(&0),
            "COMPAT_OFF -p coordinates must be monotonic and free of pos-0 sentinels: {p_off_pos:?}"
        );
        for row in &p_off_rows {
            let cols: Vec<&str> = row.split('\t').collect();
            let alt = cols[4];
            let info = cols[7];
            let fmt_vals: Vec<&str> = cols[9].split(':').collect();
            let ad_parts: Vec<&str> = fmt_vals[3].split(',').collect();
            assert!(!info.contains(";END="), "non-SV row must omit END=: {row}");
            if alt == "." {
                assert_eq!(
                    ad_parts.len(),
                    1,
                    "ALT=. must emit single-element AD (Number=R): {row}"
                );
            } else {
                assert_eq!(
                    ad_parts.len(),
                    2,
                    "ALT!=. must emit two-element AD (RD,VD): {row}"
                );
            }
        }

        // Issue #190 W4: real-data E4 shifted-deletion `-p` hole on NA24631 (`1:20095-20105`,
        // `1:20099` behind `1:20098 CAG>C`): direct BAM read-coverage check proves `1:20099` is
        // deeply covered, yet default `--compat=vardictjava` emits 0 rows at `1:20099` whereas
        // `COMPAT_OFF` Switch 28 (`pileup_preserve_shifted_ref`) hydrates `A/A DP=139 VD=0`.
        {
            use noodles::sam::alignment::record::Cigar as _;
            use vardictrust_core::config::CompatProfile;
            use vardictrust_core::types::Pos1;

            ensure_fastas_converted();
            let droot = data_root();
            let na24631_bam = droot.join(
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24631_sorted.chr1.1000k.bam",
            );
            let na24631_ref = droot.join("VarDictJava/testdata/fastas/GRCh37.fa");
            let target_hole = Pos1(20_099);

            let mut reader = noodles::bam::io::indexed_reader::Builder::default()
                .build_from_path(&na24631_bam)
                .expect("open NA24631 indexed BAM");
            let bam_header = reader.read_header().expect("read NA24631 BAM header");
            let query_region: noodles::core::Region =
                format!("1:{}-{}", target_hole.0, target_hole.0)
                    .parse()
                    .expect("parse 1:20099-20099");
            let mut covering_primary_reads = 0usize;
            for rec in reader
                .query(&bam_header, &query_region)
                .expect("query NA24631 1:20099")
                .records()
            {
                let rec = rec.expect("decode NA24631 BAM record");
                let flags = rec.flags();
                if flags.is_unmapped() || flags.is_secondary() || flags.is_supplementary() {
                    continue;
                }
                if let Some(Ok(start_pos)) = rec.alignment_start() {
                    let span = rec.cigar().alignment_span().expect("alignment span");
                    let start1 = start_pos.get() as u32;
                    let end1 = start1.saturating_add(span as u32).saturating_sub(1);
                    if start1 <= target_hole.0 && target_hole.0 <= end1 {
                        covering_primary_reads += 1;
                    }
                }
            }
            assert!(
                covering_primary_reads >= 100,
                "NA24631 BAM must have >=100 primary reads physically spanning 1:20099 (proving E4 hole, not NO_READS), got {covering_primary_reads}"
            );

            let w4_base = Config {
                reference: na24631_ref.to_string_lossy().into_owned(),
                bam: na24631_bam.to_string_lossy().into_owned(),
                sample: "NA24631".to_string(),
                sample_explicit: true,
                region: Some("1:20095-20105".to_string()),
                pileup: true,
                threads: 1,
                ..Config::default()
            };
            let w4_vj = normalize_var_rows(
                &run_core_var(&Config {
                    compat: COMPAT_VARDICTJAVA_1_8_3,
                    ..w4_base.clone()
                })
                .expect("NA24631 default -p"),
                36,
            );
            assert!(
                w4_vj.iter().any(|r| {
                    let c: Vec<&str> = r.split('\t').collect();
                    c[2] == "1"
                        && c[3] == "20098"
                        && c[4] == "20100"
                        && c[5] == "CAG"
                        && c[6] == "C"
                        && c[7] == "139"
                        && c[8] == "30"
                }),
                "expected 1:20098 CAG>C deletion (DP=139, VD=30) in NA24631 default -p"
            );
            assert_eq!(
                w4_vj
                    .iter()
                    .filter(|r| r.split('\t').nth(3) == Some("20099"))
                    .count(),
                0,
                "default VarDictJava -p must exhibit E4 shifted-deletion hole (0 rows at 1:20099)"
            );

            let w4_off = normalize_var_rows(
                &run_core_var(&Config {
                    compat: COMPAT_OFF,
                    ..w4_base.clone()
                })
                .expect("NA24631 COMPAT_OFF -p"),
                36,
            );
            let off_20099: Vec<Vec<&str>> = w4_off
                .iter()
                .map(|r| r.split('\t').collect::<Vec<&str>>())
                .filter(|c| c[2] == "1" && c[3] == "20099")
                .collect();
            assert_eq!(
                off_20099.len(),
                1,
                "COMPAT_OFF Switch 28 must hydrate exactly 1 ref row at 1:20099, got: {off_20099:?}"
            );
            assert_eq!(off_20099[0][4], "20099");
            assert_eq!(off_20099[0][5], "A");
            assert_eq!(off_20099[0][6], "A");
            assert_eq!(off_20099[0][7], "139");
            assert_eq!(off_20099[0][8], "0");

            // Leave-one-out proof that Switch 28 (`pileup_preserve_shifted_ref`, index 27) owns hydration:
            let w4_no_sw28 = normalize_var_rows(
                &run_core_var(&Config {
                    compat: CompatProfile::without_switch(27).expect("without Switch 28"),
                    ..w4_base
                })
                .expect("NA24631 without Switch 28 -p"),
                36,
            );
            assert_eq!(
                w4_no_sw28
                    .iter()
                    .filter(|r| r.split('\t').nth(3) == Some("20099"))
                    .count(),
                0,
                "disabling Switch 28 (pileup_preserve_shifted_ref) must reproduce the 1:20099 hole"
            );
        }

        // =========================================================================
        // 2. `cigar_strip_outer_hard_clips` (`AstraZeneca-NGS/VarDictJava#341`,
        //    `AstraZeneca-NGS/VarDictJava#103`, `Kennedy-Lab-UW/VarDictJava@9a0beb0d`):
        //    Full `prescan -> CigarModifier -> cigar/parse -> tovars -> vcf` on
        //    `SEQ`-matched `90M3D15M3I` vs `12H90M3D15M3I20H` vs `45M4P45M3D15M3I20H`
        //    across untiled and `--tile-size 60` multi-tile runs.
        // =========================================================================
        let mut hc_ref = Vec::with_capacity(400);
        for i in 0..400usize {
            hc_ref.push(b"ACGT"[(i * 5 + (i / 3) * 3 + (i / 11)) % 4]);
        }
        let hc_fa = write_multi_contig_fasta(dir.path(), "w5_hc_twin", &[("chr1", &hc_ref)]);
        let bam_clean = dir.path().join("w5_hc_clean.bam");
        let bam_hclip = dir.path().join("w5_hc_outer.bam");
        let bam_pad = dir.path().join("w5_hc_pad.bam");
        let mut recs_clean = Vec::new();
        let mut recs_hclip = Vec::new();
        let mut recs_pad = Vec::new();
        for i in 0..6usize {
            let start = 80 + (i % 3);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt_seq = hc_ref[start - 1..start - 1 + 120].to_vec();
            let wt_q = vec![38u8; 120];
            let rname = format!("hc_wt_{i}");
            recs_clean.push(mk_contig_rec(
                &rname,
                0,
                flags,
                start,
                &[(120, Kind::Match)],
                wt_seq.clone(),
                wt_q.clone(),
                None,
            ));
            recs_hclip.push(mk_contig_rec(
                &rname,
                0,
                flags,
                start,
                &[
                    (12, Kind::HardClip),
                    (120, Kind::Match),
                    (20, Kind::HardClip),
                ],
                wt_seq.clone(),
                wt_q.clone(),
                None,
            ));
            recs_pad.push(mk_contig_rec(
                &rname,
                0,
                flags,
                start,
                &[
                    (12, Kind::HardClip),
                    (60, Kind::Match),
                    (4, Kind::Pad),
                    (60, Kind::Match),
                    (20, Kind::HardClip),
                ],
                wt_seq,
                wt_q,
                None,
            ));
        }
        // `90M3D15M3I` starting at pos 85: trailing `3I` adjacent to `20H` triggers AstraZeneca-NGS/VarDictJava#341 & AstraZeneca-NGS/VarDictJava#103!
        for i in 0..6usize {
            let start = 85;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut vseq = hc_ref[start - 1..start - 1 + 90].to_vec(); // 90M (85..=174)
                                                                       // 3D skips 175..=177
            vseq.extend_from_slice(&hc_ref[177..177 + 15]); // 15M (178..=192)
            vseq.extend_from_slice(b"ACG"); // trailing 3I -> SEQ len = 108!
            let vqual = vec![39u8; vseq.len()];
            let rname = format!("hc_var_{i}");
            recs_clean.push(mk_contig_rec(
                &rname,
                0,
                flags,
                start,
                &[
                    (90, Kind::Match),
                    (3, Kind::Deletion),
                    (15, Kind::Match),
                    (3, Kind::Insertion),
                ],
                vseq.clone(),
                vqual.clone(),
                None,
            ));
            recs_hclip.push(mk_contig_rec(
                &rname,
                0,
                flags,
                start,
                &[
                    (12, Kind::HardClip),
                    (90, Kind::Match),
                    (3, Kind::Deletion),
                    (15, Kind::Match),
                    (3, Kind::Insertion),
                    (20, Kind::HardClip),
                ],
                vseq.clone(),
                vqual.clone(),
                None,
            ));
            recs_pad.push(mk_contig_rec(
                &rname,
                0,
                flags,
                start,
                &[
                    (12, Kind::HardClip),
                    (45, Kind::Match),
                    (4, Kind::Pad),
                    (45, Kind::Match),
                    (3, Kind::Deletion),
                    (15, Kind::Match),
                    (3, Kind::Insertion),
                    (20, Kind::HardClip),
                ],
                vseq,
                vqual,
                None,
            ));
        }
        write_multi_contig_bam(&bam_clean, &[("chr1", hc_ref.len())], recs_clean)
            .expect("bam_clean");
        write_multi_contig_bam(&bam_hclip, &[("chr1", hc_ref.len())], recs_hclip)
            .expect("bam_hclip");
        write_multi_contig_bam(&bam_pad, &[("chr1", hc_ref.len())], recs_pad).expect("bam_pad");

        let mk_hc_cfg = |bam_p: &std::path::Path, compat, tile: Option<u32>| Config {
            reference: hc_fa.to_string_lossy().into_owned(),
            bam: bam_p.to_string_lossy().into_owned(),
            sample: "HC_TWIN".to_string(),
            sample_explicit: true,
            region: Some("chr1:70-260".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            tile_size: tile,
            threads: if tile.is_some() { 4 } else { 1 },
            compat,
            ..Config::default()
        };
        let vj_clean_vcf = run_core_vcf(&mk_hc_cfg(&bam_clean, COMPAT_VARDICTJAVA_1_8_3, None))
            .expect("vj_clean_vcf");
        let vj_hclip_vcf = run_core_vcf(&mk_hc_cfg(&bam_hclip, COMPAT_VARDICTJAVA_1_8_3, None))
            .expect("vj_hclip_vcf");
        assert_ne!(
            vj_clean_vcf, vj_hclip_vcf,
            "default VarDictJava mode must preserve upstream AstraZeneca-NGS/VarDictJava#341 & AstraZeneca-NGS/VarDictJava#103 divergence on 12H90M3D15M3I20H"
        );

        let off_clean_var_u =
            run_core_var(&mk_hc_cfg(&bam_clean, COMPAT_OFF, None)).expect("off_clean_var_u");
        let off_hclip_var_u =
            run_core_var(&mk_hc_cfg(&bam_hclip, COMPAT_OFF, None)).expect("off_hclip_var_u");
        let off_pad_var_u =
            run_core_var(&mk_hc_cfg(&bam_pad, COMPAT_OFF, None)).expect("off_pad_var_u");
        let off_clean_vcf_u =
            run_core_vcf(&mk_hc_cfg(&bam_clean, COMPAT_OFF, None)).expect("off_clean_vcf_u");
        let off_hclip_vcf_u =
            run_core_vcf(&mk_hc_cfg(&bam_hclip, COMPAT_OFF, None)).expect("off_hclip_vcf_u");
        let off_pad_vcf_u =
            run_core_vcf(&mk_hc_cfg(&bam_pad, COMPAT_OFF, None)).expect("off_pad_vcf_u");
        assert!(
            !extract_variants(&off_clean_vcf_u).is_empty(),
            "expected rescued deletion/insertion calls on 90M3D15M3I"
        );
        assert_eq!(
            off_clean_var_u, off_hclip_var_u,
            "untiled .var clean == outer H"
        );
        assert_eq!(
            off_clean_var_u, off_pad_var_u,
            "untiled .var clean == outer H + interior P"
        );
        assert_eq!(
            off_clean_vcf_u, off_hclip_vcf_u,
            "untiled .vcf clean == outer H"
        );
        assert_eq!(
            off_clean_vcf_u, off_pad_vcf_u,
            "untiled .vcf clean == outer H + interior P"
        );
        assert_eq!(
            off_clean_vcf_u,
            run_core_vcf(&mk_hc_cfg(&bam_hclip, COMPAT_OFF, Some(60))).expect("off_hclip_vcf_t60"),
            "multi-tile (--tile-size 60) .vcf on 12H90M3D15M3I20H must match untiled clean BAM byte-for-byte"
        );

        // =========================================================================
        // (c) Disjoint FASTA span loading for split-read `DEL` under `--compat=off -L 10000`
        //     (`sv.rs` `find_del_paths` / `find_sv` -> `ToVarsBuilder` -> `vcf`):
        //     Region `chr1:1000-1200` with a `5,000 bp` split-read + discordant-pair DEL
        //     (`chr1:1200..=6199`) initially leaves `2401..=5899` unloaded; `ensure_explicit_del_sv_span_loaded`
        //     must load the full span so VCF emits all `5,001 bp` of `REF` (`1` anchor + `5,000` deleted bases).
        // =========================================================================
        let mut del5k_ref = lcg_ref_bytes(0x5EED_DE15_0000_2026, 7_500);
        // Ensure non-homopolymer boundaries at 1199/6199 so deletion stays pinned at 1200..=6199
        del5k_ref[1_198] = b'G'; // 1-based 1199 anchor
        del5k_ref[1_199] = b'A'; // 1-based 1200 first deleted base
        del5k_ref[6_198] = b'C'; // 1-based 6199 last deleted base ('C' != 'G')
        del5k_ref[6_199] = b'T'; // 1-based 6200 first post-deletion base
        let del5k_fa =
            write_multi_contig_fasta(dir.path(), "w5_del5k_disjoint", &[("chr1", &del5k_ref)]);
        let del5k_bam = dir.path().join("w5_del5k_disjoint.bam");
        let mut del5k_recs = Vec::new();
        for idx in 0..8usize {
            let wt_start = 1_140 + (idx % 4);
            del5k_recs.push(mk_contig_rec(
                &format!("d5k_wt_{idx}"),
                0,
                Flags::empty(),
                wt_start,
                &[(100, Kind::Match)],
                del5k_ref[wt_start - 1..wt_start - 1 + 100].to_vec(),
                vec![38; 100],
                None,
            ));
        }
        // Discordant pairs + 3'-soft-clipped split reads across 1200..=6199 (5,000 bp deletion):
        // Forward read at 1140..=1199 (`60M30S` where `30S` = `del5k_ref[6199..6229]`), mate at 6230..=6309 (`80M`).
        for idx in 0..6usize {
            let r1_start = 1_140;
            let r2_start = 6_230 + (idx % 3);
            let mut r1_seq = del5k_ref[r1_start - 1..1_199].to_vec(); // 60M (1140..=1199)
            r1_seq.extend_from_slice(&del5k_ref[6_199..6_229]); // 30S matching 6200..=6229
            let tlen = (r2_start + 80 - r1_start) as i32;
            let qname = format!("d5k_sv_{idx}");
            del5k_recs.push(mk_contig_rec(
                &qname,
                0,
                Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED,
                r1_start,
                &[(60, Kind::Match), (30, Kind::SoftClip)],
                r1_seq,
                vec![39; 90],
                Some((0, r2_start, tlen)),
            ));
            del5k_recs.push(mk_contig_rec(
                &qname,
                0,
                Flags::SEGMENTED | Flags::LAST_SEGMENT | Flags::REVERSE_COMPLEMENTED,
                r2_start,
                &[(80, Kind::Match)],
                del5k_ref[r2_start - 1..r2_start - 1 + 80].to_vec(),
                vec![39; 80],
                Some((0, r1_start, -tlen)),
            ));
        }
        del5k_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&del5k_bam, &[("chr1", del5k_ref.len())], del5k_recs)
            .expect("write w5_del5k_disjoint.bam");
        let del5k_cfg = Config {
            reference: del5k_fa.to_string_lossy().into_owned(),
            bam: del5k_bam.to_string_lossy().into_owned(),
            sample: "DEL5K_E2E".to_string(),
            sample_explicit: true,
            region: Some("chr1:1000-1200".to_string()),
            sv_min_len: 10_000,
            freq: 0.01,
            af_threshold: 0.01,
            threads: 1,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let del5k_vcf = run_core_vcf(&del5k_cfg).expect("del5k_vcf");
        let del5k_rows = extract_variants(&del5k_vcf);
        let del5k_hit = del5k_rows
            .iter()
            .find(|l| l.starts_with("chr1\t1199\t"))
            .unwrap_or_else(|| {
                panic!("expected explicit 5000bp DEL at chr1:1199, got: {del5k_rows:?}")
            });
        let dcols: Vec<&str> = del5k_hit.split('\t').collect();
        assert_eq!(dcols[3].len(), 5_001, "expected full 5,001-bp REF allele");
        assert_eq!(dcols[3].as_bytes(), &del5k_ref[1_198..6_199]);
        assert_eq!(dcols[4], "G");
    }

    #[test]
    fn workflow_presets_bed_region_guards_and_paired_q20_dedup_e2e() {
        use noodles::sam::alignment::record::MappingQuality;
        use vardictrust_core::config::{VcfThreshold, WorkflowPreset};
        use vardictrust_core::output::vcf::{print_paired_vcf_header, print_vcf_header};

        let dir = tempfile::tempdir().expect("tempdir");
        let ref_seq = lcg_ref_bytes(0x9494_2026_1111_2222, 400);
        let fa_path = write_multi_contig_fasta(dir.path(), "preset_ref", &[("chr1", &ref_seq)]);
        let flip_nt = |b: u8| -> u8 {
            match b {
                b'A' => b'G',
                b'G' => b'C',
                b'C' => b'T',
                _ => b'A',
            }
        };

        // Build single/tumor BAM with:
        // - SNV at chr1:100 (boundary of 1-based `-R chr1:100-200`, 10 alt + 10 ref reads)
        // - SNV at chr1:140 (inside [100, 200], 12 alt + 12 ref reads, MQ=60)
        // - Low-MQ SNV at chr1:175 (inside [100, 200], 8 alt reads with MQ=5 + 12 ref reads with MQ=60 -> mapq1 = 5.0 < 10.0!)
        let tumor_bam = dir.path().join("preset_tumor.bam");
        let normal_bam = dir.path().join("preset_normal.bam");
        let mut t_recs = Vec::new();
        let mut n_recs = Vec::new();

        // Reads spanning 85..184 (100M) for amplicon [85..184] and capture intervals
        let alt_100 = flip_nt(ref_seq[99]);
        let alt_140 = flip_nt(ref_seq[139]);
        let alt_175 = flip_nt(ref_seq[174]);
        for i in 0..24usize {
            let start = 85;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut t_seq = ref_seq[start - 1..start - 1 + 100].to_vec();
            let mut mq = 60u8;
            if i < 10 {
                t_seq[100 - start] = alt_100;
            }
            if (4..16).contains(&i) {
                t_seq[140 - start] = alt_140;
            }
            if i >= 16 {
                t_seq[175 - start] = alt_175;
                mq = 5;
            }
            let mut rec = mk_contig_rec(
                &format!("pt_{i}"),
                0,
                flags,
                start,
                &[(100, Kind::Match)],
                t_seq,
                vec![38u8; 100],
                None,
            );
            *rec.mapping_quality_mut() = MappingQuality::new(mq);
            t_recs.push(rec);

            let n_seq = ref_seq[start - 1..start - 1 + 100].to_vec();
            n_recs.push(mk_contig_rec(
                &format!("pn_{i}"),
                0,
                flags,
                start,
                &[(100, Kind::Match)],
                n_seq,
                vec![38u8; 100],
                None,
            ));
        }
        write_multi_contig_bam(&tumor_bam, &[("chr1", ref_seq.len())], t_recs)
            .expect("write preset_tumor.bam");
        write_multi_contig_bam(&normal_bam, &[("chr1", ref_seq.len())], n_recs)
            .expect("write preset_normal.bam");

        // 1. BED3 (`chr1\t99\t200`) and BED4 with `3'_UTR` (`chr1\t99\t200\t3'_UTR`, AR-01)
        let bed3_path = dir.path().join("targets3.bed");
        fs::write(&bed3_path, "chr1\t99\t200\n").expect("bed3");
        let bed4_path = dir.path().join("targets4_utr.bed");
        fs::write(&bed4_path, "chr1\t99\t200\t3'_UTR\n").expect("bed4");

        for preset in [
            WorkflowPreset::Wgs,
            WorkflowPreset::Wes,
            WorkflowPreset::Ctdna,
        ] {
            let mut cfg4 = Config::from_preset(preset);
            cfg4.reference = fa_path.to_string_lossy().into_owned();
            cfg4.bam = tumor_bam.to_string_lossy().into_owned();
            cfg4.sample = "PRESET_SMPL".to_string();
            cfg4.sample_explicit = true;
            cfg4.bed = Some(bed4_path.to_string_lossy().into_owned());
            cfg4.threads = 1;
            if preset == WorkflowPreset::Ctdna {
                cfg4.vcf_min_depth = Some(VcfThreshold::new(20));
            }
            let var_out = run_core_var(&cfg4).expect("BED4 3'_UTR .var must not crash");
            assert!(
                var_out.lines().all(|l| {
                    let cols: Vec<&str> = l.split('\t').collect();
                    cols.len() == 36 && cols.get(1) == Some(&"3'_UTR")
                }),
                "{preset} BED4 must emit 36-col Simple .var with gene == 3'_UTR, got:\n{var_out}"
            );
            let vcf_out = run_core_vcf(&cfg4).expect("BED4 3'_UTR .vcf");
            let hdr_lines: Vec<&str> = vcf_out.lines().take(5).collect();
            assert_eq!(hdr_lines.get(2), Some(&"##VarDictRustCompat=off"));
            let exp_preset_hdr = format!("##VarDictRustPreset={preset}");
            assert_eq!(hdr_lines.get(3), Some(&exp_preset_hdr.as_str()));
            assert!(!extract_variants(&vcf_out).is_empty());
        }

        let mut cfg_bed3 = Config::from_preset(WorkflowPreset::Wgs);
        cfg_bed3.reference = fa_path.to_string_lossy().into_owned();
        cfg_bed3.bam = tumor_bam.to_string_lossy().into_owned();
        cfg_bed3.bed = Some(bed3_path.to_string_lossy().into_owned());
        cfg_bed3.threads = 1;
        let vcf_bed3 = run_core_vcf(&cfg_bed3).expect("BED3 under Wgs");
        assert!(
            extract_variants(&vcf_bed3)
                .iter()
                .any(|l| l.starts_with("chr1\t100\t")),
            "0-based BED3 [99, 200) -> 1-based [100, 200] must retain pos 100"
        );

        // 2. UCSC 8-col capture/CDS BED8 NOT hijacked into Amplicon under Wgs/Wes/Ctdna (AR-02),
        //    whereas WorkflowPreset::Amplicon runs Amplicon mode!
        let bed8_path = dir.path().join("ucsc_cds8.bed");
        fs::write(&bed8_path, "chr1\t84\t184\tTP53\t0\t+\t94\t178\n").expect("bed8");
        for preset in [
            WorkflowPreset::Wgs,
            WorkflowPreset::Wes,
            WorkflowPreset::Ctdna,
        ] {
            let mut cfg8 = Config::from_preset(preset);
            cfg8.reference = fa_path.to_string_lossy().into_owned();
            cfg8.bam = tumor_bam.to_string_lossy().into_owned();
            cfg8.bed = Some(bed8_path.to_string_lossy().into_owned());
            cfg8.threads = 1;
            let var8 = run_core_var(&cfg8).expect("BED8 .var under non-amplicon preset");
            assert!(
                !var8.is_empty() && var8.lines().all(|l| l.split('\t').count() == 36),
                "{preset} on UCSC BED8 must stay Simple (36 cols), never Amplicon (38 cols):\n{var8}"
            );
            let vcf8 = run_core_vcf(&cfg8).expect("BED8 .vcf under non-amplicon preset");
            assert!(
                !extract_variants(&vcf8).iter().any(|l| l.contains("GDAMP=")),
                "{preset} on UCSC BED8 must not emit GDAMP= in VCF records"
            );
        }

        let mut cfg_amp = Config::from_preset(WorkflowPreset::Amplicon);
        cfg_amp.reference = fa_path.to_string_lossy().into_owned();
        cfg_amp.bam = tumor_bam.to_string_lossy().into_owned();
        cfg_amp.bed = Some(bed8_path.to_string_lossy().into_owned());
        cfg_amp.vcf_min_depth = Some(VcfThreshold::new(20));
        cfg_amp.threads = 1;
        let var_amp = run_core_var(&cfg_amp).expect("Amplicon preset .var");
        assert!(
            !var_amp.is_empty() && var_amp.lines().all(|l| l.split('\t').count() == 38),
            "Amplicon preset must run 38-col Amplicon mode"
        );
        let vcf_amp = run_core_vcf(&cfg_amp).expect("Amplicon preset .vcf");
        assert!(vcf_amp.contains("##VarDictRustPreset=amplicon\n"));
        assert!(extract_variants(&vcf_amp)
            .iter()
            .all(|l| l.contains("GDAMP=")));

        // 3. `-R chr1:100-200` with Config::from_preset(Wgs) stays 1-based closed (AR-03),
        //    while explicit `-z` (`zero_based_defined = true`) shifts start to Pos1(101).
        let mut cfg_reg_1b = Config::from_preset(WorkflowPreset::Wgs);
        cfg_reg_1b.reference = fa_path.to_string_lossy().into_owned();
        cfg_reg_1b.bam = tumor_bam.to_string_lossy().into_owned();
        cfg_reg_1b.region = Some("chr1:100-200".to_string());
        cfg_reg_1b.threads = 1;
        let vcf_reg_1b = run_core_vcf(&cfg_reg_1b).expect("-R 1-based under Wgs");
        assert!(
            extract_variants(&vcf_reg_1b)
                .iter()
                .any(|l| l.starts_with("chr1\t100\t")),
            "-R chr1:100-200 without -z must retain 1-based pos 100 under Wgs preset"
        );

        let mut cfg_reg_0b = cfg_reg_1b.clone();
        cfg_reg_0b.zero_based = true;
        cfg_reg_0b.zero_based_defined = true;
        let vcf_reg_0b = run_core_vcf(&cfg_reg_0b).expect("-R + -z 0-based under Wgs");
        assert!(
            !extract_variants(&vcf_reg_0b)
                .iter()
                .any(|l| l.starts_with("chr1\t100\t"))
                && extract_variants(&vcf_reg_0b)
                    .iter()
                    .any(|l| l.starts_with("chr1\t140\t")),
            "-R chr1:100-200 with zero_based_defined=true must shift start to Pos1(101) and drop pos 100"
        );

        // 4. Programmatic validation guards (AR-03, AR-12)
        let mut bad_compat = Config::from_preset(WorkflowPreset::Wgs);
        bad_compat.reference = fa_path.to_string_lossy().into_owned();
        bad_compat.bam = tumor_bam.to_string_lossy().into_owned();
        bad_compat.region = Some("chr1:100-200".to_string());
        bad_compat.compat = COMPAT_VARDICTJAVA_1_8_3;
        let err_compat = run_core_vcf(&bad_compat).expect_err("preset + VardictJava183 must fail");
        assert!(
            matches!(err_compat, VardictError::Parse(_))
                && err_compat
                    .to_string()
                    .contains("--preset requires --compat=v1.1|v1.2|off"),
            "unexpected error: {err_compat}"
        );
        let mut hdr_sink = Vec::new();
        let mut bad_hdr_cfg = bad_compat.clone();
        bad_hdr_cfg.reference.clear();
        let hdr_err1 = print_vcf_header(
            &mut hdr_sink,
            &bad_hdr_cfg,
            &std::collections::HashMap::new(),
        )
        .expect_err("print_vcf_header must reject preset + VardictJava183");
        assert_eq!(hdr_err1.kind(), std::io::ErrorKind::InvalidInput);
        let hdr_err2 = print_paired_vcf_header(
            &mut hdr_sink,
            &bad_hdr_cfg,
            &std::collections::HashMap::new(),
        )
        .expect_err("print_paired_vcf_header must reject preset + VardictJava183");
        assert_eq!(hdr_err2.kind(), std::io::ErrorKind::InvalidInput);

        let mut bad_amp_reg = Config::from_preset(WorkflowPreset::Amplicon);
        bad_amp_reg.reference = fa_path.to_string_lossy().into_owned();
        bad_amp_reg.bam = tumor_bam.to_string_lossy().into_owned();
        bad_amp_reg.region = Some("chr1:100-200".to_string());
        let err_amp_reg = run_core_vcf(&bad_amp_reg).expect_err("Amplicon + -R must fail");
        assert!(
            matches!(err_amp_reg, VardictError::Parse(_))
                && err_amp_reg
                    .to_string()
                    .contains("cannot be combined with -R"),
            "unexpected error: {err_amp_reg}"
        );

        let mut bad_amp_splice = Config::from_preset(WorkflowPreset::Amplicon);
        bad_amp_splice.reference = fa_path.to_string_lossy().into_owned();
        bad_amp_splice.bam = tumor_bam.to_string_lossy().into_owned();
        bad_amp_splice.bed = Some(bed8_path.to_string_lossy().into_owned());
        bad_amp_splice.splice = true;
        let err_amp_splice =
            run_core_var(&bad_amp_splice).expect_err("Amplicon + splice must fail");
        assert!(
            matches!(err_amp_splice, VardictError::Parse(_))
                && err_amp_splice
                    .to_string()
                    .contains("cannot be combined with -i / --splice"),
            "unexpected error: {err_amp_splice}"
        );

        let mut bad_ctdna_sp = Config::from_preset(WorkflowPreset::Ctdna);
        bad_ctdna_sp.reference = fa_path.to_string_lossy().into_owned();
        bad_ctdna_sp.bam = tumor_bam.to_string_lossy().into_owned();
        bad_ctdna_sp.bed = Some(bed8_path.to_string_lossy().into_owned());
        bad_ctdna_sp.amplicon_single_primer = true;
        let err_ctdna_sp =
            run_core_var(&bad_ctdna_sp).expect_err("Ctdna + -sp without -a must fail");
        assert!(
            matches!(err_ctdna_sp, VardictError::Parse(_))
                && err_ctdna_sp
                    .to_string()
                    .contains("requires explicit -a (or use --preset amplicon)"),
            "unexpected error: {err_ctdna_sp}"
        );

        // 5. Paired somatic Q20 single-tag deduplication (AR-04)
        let bam_pair = format!("{}|{}", tumor_bam.display(), normal_bam.display());
        let mut som_wgs = Config::from_preset(WorkflowPreset::Wgs);
        som_wgs.reference = fa_path.to_string_lossy().into_owned();
        som_wgs.bam = bam_pair.clone();
        som_wgs.sample = "TUM|NORM".to_string();
        som_wgs.sample_explicit = true;
        som_wgs.region = Some("chr1:100-200".to_string());
        som_wgs.threads = 1;
        let som_wgs_vcf = run_core_vcf(&som_wgs).expect("paired Wgs VCF");
        let low_mq_row_wgs = extract_variants(&som_wgs_vcf)
            .into_iter()
            .find(|l| l.starts_with("chr1\t175\t"))
            .expect("expected low-MQ SNV at chr1:175");
        let wgs_filter = low_mq_row_wgs.split('\t').nth(6).unwrap_or("");
        assert_eq!(
            wgs_filter.split(';').filter(|&t| t == "Q20").count(),
            1,
            "paired Wgs must emit Q20 exactly once, got FILTER={wgs_filter} in {low_mq_row_wgs}"
        );

        let som_vj = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            bam: bam_pair,
            sample: "TUM|NORM".to_string(),
            sample_explicit: true,
            region: Some("chr1:100-200".to_string()),
            vcf_mapq: Some(VcfThreshold::new(20.0)),
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let som_vj_vcf = run_core_vcf(&som_vj).expect("paired VardictJava183 VCF");
        let low_mq_row_vj = extract_variants(&som_vj_vcf)
            .into_iter()
            .find(|l| l.starts_with("chr1\t175\t"))
            .expect("expected low-MQ SNV at chr1:175 in VJ mode");
        let vj_filter = low_mq_row_vj.split('\t').nth(6).unwrap_or("");
        assert_eq!(
            vj_filter.split(';').filter(|&t| t == "Q20").count(),
            2,
            "default VardictJava183 must preserve legacy duplicate Q20;Q20, got FILTER={vj_filter}"
        );
    }

    #[test]
    fn compat_wave6_switches_33_to_38_isolated_diff_confinement() {
        use vardictrust_core::config::{CompatProfile, VcfThreshold, WorkflowPreset};

        let dir = tempfile::tempdir().expect("tempdir");
        let run_via_core_run = |base_cfg: &Config, tag: &str, intermediate: bool| -> String {
            let ext = if intermediate { "var" } else { "vcf" };
            let out_path = dir.path().join(format!("{tag}.{ext}"));
            let mut cfg = base_cfg.clone();
            cfg.emit_intermediate = intermediate;
            cfg.output_path = Some(out_path.to_string_lossy().into_owned());
            vardictrust_core::run(&cfg).unwrap_or_else(|e| panic!("{tag}.{ext} run failed: {e}"));
            fs::read_to_string(&out_path)
                .unwrap_or_else(|e| panic!("read {tag}.{ext} output failed: {e}"))
        };

        // Non-repetitive 4-base de Bruijn-style reference (adjacent bases & k-mers differ unless overridden)
        let non_rep_ref = |seed: u64, len: usize| -> Vec<u8> {
            let mut out = lcg_ref_bytes(seed, len);
            for idx in 1..len {
                if out[idx] == out[idx - 1] {
                    out[idx] = match out[idx] {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                }
                if idx >= 2
                    && out[idx] == out[idx - 2]
                    && out[idx - 1] == out.get(idx.wrapping_sub(3)).copied().unwrap_or(0)
                {
                    out[idx] = match (out[idx - 1], out[idx]) {
                        (b'A', b'C') => b'G',
                        (b'C', b'G') => b'T',
                        (b'G', b'T') => b'A',
                        _ => b'C',
                    };
                }
            }
            out
        };

        // =====================================================================
        // Case 33 (`sclip_majority_count_first`, `VariationUtils.java:90`):
        // 15-bp deletion (`101..=115`, anchored at `100`) carried as `15S` 3' soft-clips
        // (`< SEED_1=17` and `>= 7` for `realignlgdel`).
        // - 2 majority reads carry true `ref[116..=130]` (`"AA..."`) with Phred=23 at idx 0..=1 (`sum=46.0`)
        // - 1 noisy Q50 read carries `"TT..."` at idx 0..=1 (`sum=50.0 > 46.0`, `'T' > 'A'` in BTreeMap)
        // Legacy (`Switch 33 = false`): `'T'` overwrites `'A'` at idx 0 & 1 (`flag` breaks at idx 1) -> 0 variants.
        // Isolated `Switch 33 = true`: majority count (2 > 1) preserves consensus -> rescues canonical `-15` DEL at 100!
        // =====================================================================
        let mut ref33 = non_rep_ref(0x3333_0001_2026_1111, 320);
        ref33[99] = b'G'; // 1-based 100 anchor ('G')
        ref33[100] = b'C'; // 1-based 101 first deleted base ('C' != 'A' and 'C' != 'T' so modify_cigar keeps 15S)
        ref33[101] = b'G';
        ref33[102] = b'C';
        ref33[114] = b'C'; // 1-based 115 last deleted base ('C' != 'G' so DEL at 100 is non-shiftable by Switch 35!)
                           // 1-based 116..=130 (`ref33[115..130]`, 15 bp, high-complexity & starting with "AA"):
        ref33[115..130].copy_from_slice(b"AACGATCGCTAGCTA");
        let fa33 = write_multi_contig_fasta(dir.path(), "w6_case33", &[("chr1", &ref33)]);
        let bam33 = dir.path().join("w6_case33.bam");
        let mut recs33 = Vec::new();
        for i in 0..8usize {
            let s = 70 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs33.push(mk_contig_rec(
                &format!("c33_wt_{i}"),
                0,
                flags,
                s,
                &[(75, Kind::Match)],
                ref33[s - 1..s - 1 + 75].to_vec(),
                vec![38u8; 75],
                None,
            ));
        }
        for (idx, (start_1b, flags, is_err)) in [
            (54usize, Flags::empty(), false),
            (55usize, Flags::REVERSE_COMPLEMENTED, false),
            (56usize, Flags::empty(), true),
        ]
        .into_iter()
        .enumerate()
        {
            let m_len = 101 - start_1b; // ends Match at 1-based 100; 15S starts at 101
            let mut seq = ref33[start_1b - 1..100].to_vec();
            let mut clip = ref33[115..130].to_vec();
            let mut qual = vec![38u8; m_len + 15];
            if is_err {
                clip[0] = b'T';
                clip[1] = b'T';
                qual[m_len] = 50;
                qual[m_len + 1] = 50;
            } else {
                qual[m_len] = 23 + (idx as u8); // 23 + 24 = 47.0 < 50.0, both >= 22.5!
                qual[m_len + 1] = 23 + (idx as u8);
            }
            seq.extend_from_slice(&clip);
            recs33.push(mk_contig_rec(
                &format!("c33_sc_{idx}"),
                0,
                flags,
                start_1b,
                &[(m_len, Kind::Match), (15, Kind::SoftClip)],
                seq,
                qual,
                None,
            ));
        }
        recs33.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam33, &[("chr1", ref33.len())], recs33).expect("bam33");
        let cfg33_base = Config {
            reference: fa33.to_string_lossy().into_owned(),
            bam: bam33.to_string_lossy().into_owned(),
            sample: "W6_C33".to_string(),
            sample_explicit: true,
            region: Some("chr1:60-160".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            omit_end_tag: true,
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };

        // =====================================================================
        // Case 34 (`mate_overlap_both_strands`, `BALSAMIC#1396` / `VarDictJava#239`):
        // Paired-end short-insert BAM with `-u` (`unique_mode_alignment_enabled = true`):
        // - At `pos = 140` (`C -> A`): 14 agreed FR molecules (`pair_0..pair_13`, R1+ @ 100..=179, R2- @ 110..=189)
        //   plus 10 non-overlapping WT reads (`5` fwd + `5` rev) so `REFBIAS` is bidirectional (`2`).
        // - At `pos = 160` (`T -> G`, Review Focus #1): 6 discordant FR molecules where R1+ carries REF `'T'`
        //   and R2- carries sequencing-error `'G'` -> must remain strand-biased (`ALD=0,6`, `BIAS=2:0`)!
        // =====================================================================
        let mut ref34 = non_rep_ref(0x3434_0002_2026_2222, 320);
        ref34[135..147].copy_from_slice(b"GTAGCTGATCGA"); // 1-based 140 (idx 139) == 'C'; non-repetitive -> SHIFT3=0
        ref34[155..167].copy_from_slice(b"CTAGTCGATAGC"); // 1-based 160 (idx 159) == 'T'; non-repetitive -> SHIFT3=0
        ref34[109] = if ref34[141] == b'A' { b'C' } else { b'A' };
        ref34[129] = if ref34[161] == b'A' { b'C' } else { b'A' };
        let fa34 = write_multi_contig_fasta(dir.path(), "w6_case34", &[("chr1", &ref34)]);
        let bam34 = dir.path().join("w6_case34.bam");
        let mut recs34 = Vec::new();
        for i in 0..10usize {
            let s = 92 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs34.push(mk_contig_rec(
                &format!("c34_wt_se_{i}"),
                0,
                flags,
                s,
                &[(95, Kind::Match)],
                ref34[s - 1..s - 1 + 95].to_vec(),
                vec![37 + (i % 3) as u8; 95],
                None,
            ));
        }
        let f_flags = Flags::SEGMENTED
            | Flags::PROPERLY_SEGMENTED
            | Flags::FIRST_SEGMENT
            | Flags::MATE_REVERSE_COMPLEMENTED;
        let r_flags = Flags::SEGMENTED
            | Flags::PROPERLY_SEGMENTED
            | Flags::LAST_SEGMENT
            | Flags::REVERSE_COMPLEMENTED;
        for idx in 0..14usize {
            let r1_s = 100 + (idx % 3);
            let r2_s = 110 + (idx % 3);
            let tlen = (r2_s + 80 - r1_s) as i32;
            let qname = format!("pair_{idx}");
            let mut s1 = ref34[r1_s - 1..r1_s - 1 + 80].to_vec();
            let mut s2 = ref34[r2_s - 1..r2_s - 1 + 80].to_vec();
            s1[140 - r1_s] = b'A';
            s2[140 - r2_s] = b'A';
            let qv = 36 + (idx % 4) as u8;
            recs34.push(mk_contig_rec(
                &qname,
                0,
                f_flags,
                r1_s,
                &[(80, Kind::Match)],
                s1,
                vec![qv; 80],
                Some((0, r2_s, tlen)),
            ));
            recs34.push(mk_contig_rec(
                &qname,
                0,
                r_flags,
                r2_s,
                &[(80, Kind::Match)],
                s2,
                vec![qv; 80],
                Some((0, r1_s, -tlen)),
            ));
        }
        for idx in 0..6usize {
            let r1_s = 100 + (idx % 2);
            let r2_s = 110 + (idx % 2);
            let tlen = (r2_s + 80 - r1_s) as i32;
            let qname = format!("disc_err_{idx}");
            let s1 = ref34[r1_s - 1..r1_s - 1 + 80].to_vec(); // R1+ has REF 'T' at 160!
            let mut s2 = ref34[r2_s - 1..r2_s - 1 + 80].to_vec();
            s2[160 - r2_s] = b'G'; // R2- alone has error 'G' at 160!
            let qv = 37 + (idx % 3) as u8;
            recs34.push(mk_contig_rec(
                &qname,
                0,
                f_flags,
                r1_s,
                &[(80, Kind::Match)],
                s1,
                vec![qv; 80],
                Some((0, r2_s, tlen)),
            ));
            recs34.push(mk_contig_rec(
                &qname,
                0,
                r_flags,
                r2_s,
                &[(80, Kind::Match)],
                s2,
                vec![qv; 80],
                Some((0, r1_s, -tlen)),
            ));
        }
        recs34.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam34, &[("chr1", ref34.len())], recs34).expect("bam34");
        let cfg34_base = Config {
            reference: fa34.to_string_lossy().into_owned(),
            bam: bam34.to_string_lossy().into_owned(),
            sample: "W6_C34".to_string(),
            sample_explicit: true,
            region: Some("chr1:95-200".to_string()),
            unique_mode_alignment_enabled: true,
            freq: 0.01,
            af_threshold: 0.01,
            omit_end_tag: true,
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };

        // =====================================================================
        // Case 35 (`canonical_vcf_complex_left_align`, `VarDictJava#264` / Tan et al. 2015):
        // Right-aligned 3-bp deletion in `TAAGAAG` (`100='T', 101..=103="AAG", 104..=106="AAG"`),
        // deleting `104..=106`:
        // - Legacy (`Switch 35 = false`): emits right-shifted `chr1:103 GAAG -> G`.
        // - Isolated `Switch 35 = true`: canonically left-aligns to `chr1:100 TAAG -> T`!
        // =====================================================================
        let mut ref35 = non_rep_ref(0x3535_0003_2026_3333, 300);
        ref35[97..110].copy_from_slice(b"GCTAAGAAGCTGA"); // 1-based 100 == 'T', 101..=106 == "AAGAAG"
        let fa35 = write_multi_contig_fasta(dir.path(), "w6_case35", &[("chr1", &ref35)]);
        let bam35 = dir.path().join("w6_case35.bam");
        let mut recs35 = Vec::new();
        for i in 0..8usize {
            let s = 75 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs35.push(mk_contig_rec(
                &format!("c35_wt_{i}"),
                0,
                flags,
                s,
                &[(65, Kind::Match)],
                ref35[s - 1..s - 1 + 65].to_vec(),
                vec![38u8; 65],
                None,
            ));
        }
        for i in 0..8usize {
            let s = 75 + (i % 3);
            let left_m = 104 - s; // covers s..=103; 3D deletes 104..=106 ("AAG")
            let right_m = 30usize; // covers 107..=136
            let mut seq = ref35[s - 1..103].to_vec();
            seq.extend_from_slice(&ref35[106..106 + right_m]);
            let mut qual = vec![37 + (i % 3) as u8; left_m + right_m];
            // Keep the 2 bases before 3D (`102..=103`) at Phred=20 so CigarParser records pure `-3` at 104 (`POS=103 GAAG->G`)
            qual[left_m - 2] = 20;
            qual[left_m - 1] = 20;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs35.push(mk_contig_rec(
                &format!("c35_del_{i}"),
                0,
                flags,
                s,
                &[
                    (left_m, Kind::Match),
                    (3, Kind::Deletion),
                    (right_m, Kind::Match),
                ],
                seq,
                qual,
                None,
            ));
        }
        recs35.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam35, &[("chr1", ref35.len())], recs35).expect("bam35");
        let cfg35_base = Config {
            reference: fa35.to_string_lossy().into_owned(),
            bam: bam35.to_string_lossy().into_owned(),
            sample: "W6_C35".to_string(),
            sample_explicit: true,
            region: Some("chr1:70-160".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            omit_end_tag: true,
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };

        // =====================================================================
        // Case 36 (`somatic_reconcile_split_alleles`, `clintval/vartovcf#191`/`#195`):
        // Paired Tumor|Normal BAM where BOTH samples carry the identical germline 3-bp deletion
        // `(chr1, 111, TCAG, T)` on a non-repetitive template (`Switch 35` is a 100% no-op!),
        // but represented with distinct pileup keys & descriptions:
        // - Tumor: `4D1I` (`-4^T` at key 111 -> `(111, TCAG, T)`, VD=12)
        // - Normal: `3D` (`-3` at key 112 -> `(111, TCAG, T)`, VD=12)
        // Legacy (`Switch 36 = false`): emits colliding `StrongSomatic` (N_VD=0) + `StrongLOH` (T_VD=0).
        // Isolated `Switch 36 = true`: reconciles into 1 `STATUS=Germline` row (T_VD=12, N_VD=12)!
        // =====================================================================
        let mut ref36 = non_rep_ref(0x3636_0004_2026_4444, 300);
        ref36[107..117].copy_from_slice(b"CGATCAGCTA"); // 111='T', 112..=114="CAG" -> (111, "TCAG", "T")
        let fa36 = write_multi_contig_fasta(dir.path(), "w6_case36", &[("chr1", &ref36)]);
        let bam36_t = dir.path().join("w6_case36_t.bam");
        let bam36_n = dir.path().join("w6_case36_n.bam");
        let mut recs36_t = Vec::new();
        let mut recs36_n = Vec::new();
        for i in 0..12usize {
            let s = 82 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt_seq = ref36[s - 1..s - 1 + 65].to_vec();
            let wt_q = vec![38u8; 65];
            recs36_t.push(mk_contig_rec(
                &format!("c36_twt_{i}"),
                0,
                flags,
                s,
                &[(65, Kind::Match)],
                wt_seq.clone(),
                wt_q.clone(),
                None,
            ));
            recs36_n.push(mk_contig_rec(
                &format!("c36_nwt_{i}"),
                0,
                flags,
                s,
                &[(65, Kind::Match)],
                wt_seq,
                wt_q,
                None,
            ));

            // Tumor variant read: Match s..=110 (`left_t`), 4D (`111..=114` "TCAG"), 1I (`'T'`), 28M (`115..=142`)
            let left_t = 111 - s;
            let right_m = 28usize;
            let mut t_seq = ref36[s - 1..110].to_vec();
            t_seq.push(b'T');
            t_seq.extend_from_slice(&ref36[114..114 + right_m]);
            let mut t_q = vec![37 + (i % 3) as u8; left_t + 1 + right_m];
            t_q[left_t - 2] = 20;
            t_q[left_t - 1] = 20;
            recs36_t.push(mk_contig_rec(
                &format!("c36_tvar_{i}"),
                0,
                flags,
                s,
                &[
                    (left_t, Kind::Match),
                    (4, Kind::Deletion),
                    (1, Kind::Insertion),
                    (right_m, Kind::Match),
                ],
                t_seq,
                t_q,
                None,
            ));

            // Normal variant read: Match s..=111 (`left_n`), 3D (`112..=114` "CAG"), 28M (`115..=142`)
            let left_n = 112 - s;
            let mut n_seq = ref36[s - 1..111].to_vec();
            n_seq.extend_from_slice(&ref36[114..114 + right_m]);
            let mut n_q = vec![37 + (i % 3) as u8; left_n + right_m];
            n_q[left_n - 2] = 20;
            n_q[left_n - 1] = 20;
            recs36_n.push(mk_contig_rec(
                &format!("c36_nvar_{i}"),
                0,
                flags,
                s,
                &[
                    (left_n, Kind::Match),
                    (3, Kind::Deletion),
                    (right_m, Kind::Match),
                ],
                n_seq,
                n_q,
                None,
            ));
        }
        recs36_t.sort_by_key(|r| r.alignment_start().unwrap().get());
        recs36_n.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam36_t, &[("chr1", ref36.len())], recs36_t).expect("bam36_t");
        write_multi_contig_bam(&bam36_n, &[("chr1", ref36.len())], recs36_n).expect("bam36_n");
        let cfg36_base = Config {
            reference: fa36.to_string_lossy().into_owned(),
            bam: format!("{}|{}", bam36_t.display(), bam36_n.display()),
            sample: "W6_T|W6_N".to_string(),
            sample_explicit: true,
            region: Some("chr1:80-155".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            vcf_all_alleles: true,
            fisher: true,
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };

        // =====================================================================
        // Case 37 (`adj_snv_full_sclip_match`, `clintval/vartovcf#181`/`#186`):
        // - At `pos = 150` (`T -> A` on `"CTGATCGATACG"`): 4 spanning `60M` variant reads +
        //   4 chimeric `4S` 3' soft-clipped reads (`"ACTT"` where `seq[1]=='C'==ref[151]`
        //   but `seq[2..=3]=="TT" != ref[152..=153]=="GA"`).
        //   Legacy (`Switch 37 = false`): lifts chimeric soft-clip -> `VD=8`.
        //   Isolated `Switch 37 = true`: rejects partial-flank soft-clip -> `VD=4`!
        // - At `pos = 210` (`G -> T` on `"CTAGCGATCAGT"`): 4 spanning `120M` variant reads without
        //   adjacent soft-clips -> control locus preserved untouched at `VD=4` in BOTH legacy and `Switch 37 = true`!
        // =====================================================================
        let mut ref37 = non_rep_ref(0x3737_0005_2026_5555, 320);
        ref37[146..158].copy_from_slice(b"CTGTCGATACGA"); // 150 (idx 149) == 'T', 151..=153 == "CGA"
        ref37[206..218].copy_from_slice(b"CTAGCGATCAGT"); // 210 (idx 209) == 'G', 211..=213 == "ATC"
        ref37[119] = if ref37[151] == b'A' { b'C' } else { b'A' };
        ref37[179] = if ref37[211] == b'A' { b'C' } else { b'A' };
        let fa37 = write_multi_contig_fasta(dir.path(), "w6_case37", &[("chr1", &ref37)]);
        let bam37 = dir.path().join("w6_case37.bam");
        let mut recs37 = Vec::new();
        for i in 0..12usize {
            let s = 115 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs37.push(mk_contig_rec(
                &format!("c37_wt_{i}"),
                0,
                flags,
                s,
                &[(130, Kind::Match)],
                ref37[s - 1..s - 1 + 130].to_vec(),
                vec![38u8; 130],
                None,
            ));
        }
        for i in 0..4usize {
            let s = 120 + i;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut seq = ref37[s - 1..s - 1 + 120].to_vec();
            seq[150 - s] = b'A';
            seq[210 - s] = b'T';
            recs37.push(mk_contig_rec(
                &format!("c37_snv_{i}"),
                0,
                flags,
                s,
                &[(120, Kind::Match)],
                seq,
                vec![37 + (i % 3) as u8; 120],
                None,
            ));

            // Chimeric 4S at pos 150 ("ACTT" vs ref[150..=153] == "TCGA": 3 mismatches so modify_cigar keeps 4S)
            let s_c1 = 118 + i;
            let m_c1 = 150 - s_c1;
            let mut seq_c1 = ref37[s_c1 - 1..149].to_vec();
            seq_c1.extend_from_slice(b"ACTT");
            recs37.push(mk_contig_rec(
                &format!("c37_chim150_{i}"),
                0,
                flags,
                s_c1,
                &[(m_c1, Kind::Match), (4, Kind::SoftClip)],
                seq_c1,
                vec![38u8; m_c1 + 4],
                None,
            ));
        }
        recs37.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam37, &[("chr1", ref37.len())], recs37).expect("bam37");
        let cfg37_base = Config {
            reference: fa37.to_string_lossy().into_owned(),
            bam: bam37.to_string_lossy().into_owned(),
            sample: "W6_C37".to_string(),
            sample_explicit: true,
            region: Some("chr1:115-240".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            omit_end_tag: true,
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };

        // =====================================================================
        // Case 38 (`indel_only_shift3`, `VarDictJava#263` / `clintval/vartovcf#117`):
        // - At `pos = 120` (`A -> G` followed by `"AAAAA"`): SNV gets spurious `SHIFT3=4` in legacy,
        //   clamped to `SHIFT3=0` (keeping `MSI=6;MSILEN=1`) under `Switch 38 = true`!
        // - At `pos = 165` (`AC -> TG` followed by `"ACACAC"`): equal-length 2-bp MNV gets spurious
        //   `SHIFT3 > 0` in legacy, clamped to `SHIFT3=0` under `Switch 38 = true`!
        // - At `pos = 209` (`TG -> T` anchored at `'T'` before `"GGGGGG"`): true 1-bp deletion
        //   (`ref.len() != alt.len()`, non-left-shiftable by `Switch 35`) retains `SHIFT3=5 > 0`!
        // =====================================================================
        let mut ref38 = non_rep_ref(0x3838_0006_2026_6666, 320);
        ref38[117..128].copy_from_slice(b"GCAAAAAATCG"); // 120..=125 == "AAAAAA"
        ref38[134..136].copy_from_slice(b"AC"); // 135..=136 == "AC" matches 167..=168 (`position-30` vs `position+2` in ToVarsBuilder#263!)
        ref38[162..175].copy_from_slice(b"GTACACACACGAT"); // 165..=172 == "ACACACAC"
        ref38[207..218].copy_from_slice(b"CTGGGGGGATC"); // 209 == 'T', 210..=215 == "GGGGGG"
        let fa38 = write_multi_contig_fasta(dir.path(), "w6_case38", &[("chr1", &ref38)]);
        let bam38 = dir.path().join("w6_case38.bam");
        let mut recs38 = Vec::new();
        for i in 0..10usize {
            let s = 95 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs38.push(mk_contig_rec(
                &format!("c38_wt_{i}"),
                0,
                flags,
                s,
                &[(145, Kind::Match)],
                ref38[s - 1..s - 1 + 145].to_vec(),
                vec![38u8; 145],
                None,
            ));
        }
        for i in 0..8usize {
            let s = 96 + (i % 3);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            // Read carrying SNV at 120 (A->G), 2-bp MNV at 165..=166 (AC->TG), and 1-bp DEL of 210 (`TG->T` at 209)
            let left_m = 210 - s; // covers s..=209
            let right_m = 28usize; // covers 211..=238
            let mut seq = ref38[s - 1..209].to_vec();
            seq[120 - s] = b'G';
            seq[165 - s] = b'T';
            seq[166 - s] = b'G';
            seq.extend_from_slice(&ref38[210..210 + right_m]);
            let mut q = vec![37 + (i % 3) as u8; left_m + right_m];
            q[left_m - 2] = 20;
            q[left_m - 1] = 20;
            recs38.push(mk_contig_rec(
                &format!("c38_var_{i}"),
                0,
                flags,
                s,
                &[
                    (left_m, Kind::Match),
                    (1, Kind::Deletion),
                    (right_m, Kind::Match),
                ],
                seq,
                q,
                None,
            ));
        }
        recs38.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam38, &[("chr1", ref38.len())], recs38).expect("bam38");
        let cfg38_base = Config {
            reference: fa38.to_string_lossy().into_owned(),
            bam: bam38.to_string_lossy().into_owned(),
            sample: "W6_C38".to_string(),
            sample_explicit: true,
            region: Some("chr1:95-240".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            omit_end_tag: true,
            threads: 1,
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..Config::default()
        };

        // =====================================================================
        // Evaluate Baseline + Strict 6x6 Single-Switch Isolation Matrix!
        // =====================================================================
        let cases: [(&str, &Config); 6] = [
            ("case33_sclip_majority", &cfg33_base),
            ("case34_mate_overlap_u", &cfg34_base),
            ("case35_left_align", &cfg35_base),
            ("case36_somatic_split", &cfg36_base),
            ("case37_adj_snv_flank", &cfg37_base),
            ("case38_indel_shift3", &cfg38_base),
        ];

        let mut sw33 = COMPAT_VARDICTJAVA_1_8_3;
        sw33.sclip_majority_count_first = true;
        let mut sw34 = COMPAT_VARDICTJAVA_1_8_3;
        sw34.mate_overlap_both_strands = true;
        let mut sw35 = COMPAT_VARDICTJAVA_1_8_3;
        sw35.canonical_vcf_complex_left_align = true;
        let mut sw36 = COMPAT_VARDICTJAVA_1_8_3;
        sw36.somatic_reconcile_split_alleles = true;
        let mut sw37 = COMPAT_VARDICTJAVA_1_8_3;
        sw37.adj_snv_full_sclip_match = true;
        let mut sw38 = COMPAT_VARDICTJAVA_1_8_3;
        sw38.indel_only_shift3 = true;

        let isolated_switches: [(&str, CompatProfile); 6] = [
            ("sw33_sclip_majority_count_first", sw33),
            ("sw34_mate_overlap_both_strands", sw34),
            ("sw35_canonical_vcf_complex_left_align", sw35),
            ("sw36_somatic_reconcile_split_alleles", sw36),
            ("sw37_adj_snv_full_sclip_match", sw37),
            ("sw38_indel_only_shift3", sw38),
        ];

        let baseline_vcfs: Vec<String> = cases
            .iter()
            .map(|(cname, cfg)| run_via_core_run(cfg, &format!("vj_{cname}"), false))
            .collect();
        let baseline_vars: Vec<String> = cases
            .iter()
            .map(|(cname, cfg)| run_via_core_run(cfg, &format!("vj_{cname}"), true))
            .collect();

        // 1. Verify legacy `COMPAT_VARDICTJAVA_1_8_3` behavior on all 6 cases
        assert!(
            extract_variants(&baseline_vcfs[0]).is_empty(),
            "Case 33 legacy must drop -15 DEL due to single Q50 error overwriting 2-read majority, got:\n{}",
            baseline_vcfs[0]
        );
        let vj34_rows = extract_variants(&baseline_vcfs[1]);
        let vj34_140 = vj34_rows
            .iter()
            .find(|l| l.starts_with("chr1\t140\t.\tC\tA\t"))
            .expect("Case 34 legacy pos 140");
        let vj34_160 = vj34_rows
            .iter()
            .find(|l| l.starts_with("chr1\t160\t.\tT\tG\t"))
            .expect("Case 34 legacy pos 160");
        assert!(
            vj34_140.contains(";BIAS=2:1;") && vj34_140.ends_with(":0,14"),
            "Case 34 legacy -u must starve fwd strand (ALD=0,14, BIAS=2:1), got: {vj34_140}"
        );
        assert!(
            vj34_160.contains(";BIAS=2:0;")
                && vj34_160.contains(";VARBIAS=0:6;")
                && vj34_160.ends_with(":0,6"),
            "Case 34 legacy pos 160 discordant error must have ALD=0,6 and BIAS=2:0, got: {vj34_160}"
        );
        let vj35_rows = extract_variants(&baseline_vcfs[2]);
        assert!(
            vj35_rows.len() == 1 && vj35_rows[0].starts_with("chr1\t103\t.\tGAAG\tG\t"),
            "Case 35 legacy must emit right-shifted chr1:103 GAAG->G, got:\n{}",
            vj35_rows.join("\n")
        );
        let vj36_rows = extract_variants(&baseline_vcfs[3]);
        assert!(
            baseline_vars[3]
                .lines()
                .filter(|l| !l.trim().is_empty())
                .count()
                == 2
                && baseline_vars[3].contains("\tStrongSomatic\t")
                && baseline_vars[3].contains("\tStrongLOH\t"),
            "Case 36 legacy .var must emit colliding StrongSomatic + StrongLOH rows, got:\n{}",
            baseline_vars[3]
        );
        assert!(
            vj36_rows.len() == 1
                && vj36_rows[0].contains("STATUS=StrongSomatic;")
                && vj36_rows[0].contains("\t0/0:24:0:"),
            "Case 36 legacy VCF must misclassify split 50%/50% germline indel as StrongSomatic (Normal 0/0, VD=0), got:\n{}",
            vj36_rows.join("\n")
        );
        let vj37_rows = extract_variants(&baseline_vcfs[4]);
        let vj37_150 = vj37_rows
            .iter()
            .find(|l| l.starts_with("chr1\t150\t.\tT\tA\t"))
            .expect("Case 37 legacy pos 150");
        assert!(
            vj37_150.contains(";VD=8;"),
            "Case 37 legacy adj_snv must lift partial-flank 4S onto pos 150 (VD=8), got: {vj37_150}"
        );
        let vj38_rows = extract_variants(&baseline_vcfs[5]);
        let vj38_120 = vj38_rows
            .iter()
            .find(|l| l.starts_with("chr1\t120\t.\tA\tG\t"))
            .expect("Case 38 legacy pos 120");
        let vj38_165 = vj38_rows
            .iter()
            .find(|l| l.starts_with("chr1\t165\t.\tAC\tTG\t"))
            .expect("Case 38 legacy pos 165");
        let vj38_209 = vj38_rows
            .iter()
            .find(|l| l.starts_with("chr1\t209\t.\tTG\tT\t"))
            .expect("Case 38 legacy pos 209");
        assert!(
            vj38_120.contains(";SHIFT3=1;MSI=6;MSILEN=1;")
                && !vj38_165.contains(";SHIFT3=0;")
                && vj38_209.contains(";SHIFT3=5;"),
            "Case 38 legacy must emit SHIFT3>0 on SNV/MNV as well as true deletion, got:\n{}",
            vj38_rows.join("\n")
        );

        // 2. Enforce strict 6x6 diagonal diff confinement across BOTH .vcf and .var!
        let mut diag_vcfs = Vec::with_capacity(6);
        let mut diag_vars = Vec::with_capacity(6);
        for (sw_idx, (sw_name, sw_prof)) in isolated_switches.iter().enumerate() {
            for (case_idx, (case_name, base_cfg)) in cases.iter().enumerate() {
                let mut cfg = (*base_cfg).clone();
                cfg.compat = *sw_prof;
                let got_vcf = run_via_core_run(&cfg, &format!("iso_{sw_name}_{case_name}"), false);
                let got_var = run_via_core_run(&cfg, &format!("iso_{sw_name}_{case_name}"), true);
                assert!(
                    got_vcf.contains("##VarDictRustCompat=off\n"),
                    "S-08: isolated {sw_name} must stamp ##VarDictRustCompat=off on {case_name}"
                );
                let got_vcf_body = got_vcf.replacen("##VarDictRustCompat=off\n", "", 1);
                if sw_idx == case_idx {
                    assert_ne!(
                        got_vcf_body, baseline_vcfs[case_idx],
                        "{sw_name} MUST change its targeted {case_name} VCF body"
                    );
                    assert_ne!(
                        got_var, baseline_vars[case_idx],
                        "{sw_name} MUST change its targeted {case_name} .var"
                    );
                    diag_vcfs.push(got_vcf);
                    diag_vars.push(got_var);
                } else {
                    assert_eq!(
                        got_vcf_body, baseline_vcfs[case_idx],
                        "OFF-TARGET VCF DIFF: {sw_name} unexpectedly altered {case_name}"
                    );
                    assert_eq!(
                        got_var, baseline_vars[case_idx],
                        "OFF-TARGET .VAR DIFF: {sw_name} unexpectedly altered {case_name}"
                    );
                }
            }
        }

        // 3. Verify exact isolated behavior on each diagonal cell (33..=38)
        let s33_rows = extract_variants(&diag_vcfs[0]);
        assert!(
            s33_rows.len() == 1
                && s33_rows[0].starts_with("chr1\t100\t.\tGC")
                && s33_rows[0].contains("\tG\t")
                && s33_rows[0].contains(";TYPE=Deletion;")
                && s33_rows[0].contains(";VD=3;"),
            "Switch 33 isolated must rescue 15-bp deletion at chr1:100 with VD=3, got:\n{}",
            s33_rows.join("\n")
        );

        let s34_rows = extract_variants(&diag_vcfs[1]);
        let s34_140 = s34_rows
            .iter()
            .find(|l| l.starts_with("chr1\t140\t.\tC\tA\t"))
            .expect("Switch 34 pos 140");
        let s34_160 = s34_rows
            .iter()
            .find(|l| l.starts_with("chr1\t160\t.\tT\tG\t"))
            .expect("Switch 34 pos 160");
        // Verify DP and VD unchanged vs legacy, ALD rebalanced to 7,7 (BIAS=2:2, SBF=1) on agreed pair,
        // and discordant R2-only error at 160 untouched at ALD=0,6 (BIAS=2:0)!
        let parse_dp_vd_ald = |row: &str| -> (i32, i32, String) {
            let smp = row.split('\t').nth(9).unwrap();
            let f: Vec<&str> = smp.split(':').collect();
            (
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
                f[6].to_string(),
            )
        };
        let (vj_dp140, vj_vd140, _) = parse_dp_vd_ald(vj34_140);
        let (s34_dp140, s34_vd140, s34_ald140) = parse_dp_vd_ald(s34_140);
        assert_eq!(
            (s34_dp140, s34_vd140, s34_ald140.as_str()),
            (vj_dp140, vj_vd140, "7,7"),
            "Switch 34 must preserve exact DP & VD while rebalancing agreed FR molecules to ALD=7,7"
        );
        assert!(
            s34_140.contains(";BIAS=2:2;") && s34_140.contains(";SBF=1;"),
            "Switch 34 must restore BIAS=2:2 and SBF=1 on agreed FR molecules: {s34_140}"
        );
        let (vj_dp160, vj_vd160, _) = parse_dp_vd_ald(vj34_160);
        let (s34_dp160, s34_vd160, s34_ald160) = parse_dp_vd_ald(s34_160);
        assert_eq!(
            (s34_dp160, s34_vd160, s34_ald160.as_str()),
            (vj_dp160, vj_vd160, "0,6"),
            "Switch 34 must NOT rebalance discordant R2-only error at pos 160 (ALD must stay 0,6): {s34_160}"
        );
        assert!(
            s34_160.contains(";BIAS=2:0;") && s34_160.contains(";VARBIAS=0:6;"),
            "Switch 34 must keep discordant R2-only error single-strand (VARBIAS=0:6, BIAS=2:0): {s34_160}"
        );

        let s35_rows = extract_variants(&diag_vcfs[2]);
        assert!(
            s35_rows.len() == 1 && s35_rows[0].starts_with("chr1\t100\t.\tTAAG\tT\t"),
            "Switch 35 isolated must left-align chr1:103 GAAG->G to chr1:100 TAAG->T, got:\n{}",
            s35_rows.join("\n")
        );
        // Review Focus #3: `-3` (`three_prime = true`) and CRISPR (`crispr_cutting_site`) bypass Switch 35
        let mut cfg35_3p = cfg35_base.clone();
        cfg35_3p.three_prime = true;
        let mut cfg35_3p_sw35 = cfg35_3p.clone();
        cfg35_3p_sw35.compat = sw35;
        let vcf_3p_sw35 = run_core_vcf(&cfg35_3p_sw35).expect("3p + sw35");
        assert!(
            vcf_3p_sw35.contains("##VarDictRustCompat=off\n"),
            "S-08: isolated Switch 35 with -3 must stamp ##VarDictRustCompat=off"
        );
        assert_eq!(
            vcf_3p_sw35.replacen("##VarDictRustCompat=off\n", "", 1),
            run_core_vcf(&cfg35_3p).expect("3p + vj"),
            "-3 (three_prime) must bypass canonical_vcf_complex_left_align"
        );
        let mut cfg35_crispr = cfg35_base.clone();
        cfg35_crispr.crispr_cutting_site = Some(105);
        let mut cfg35_crispr_sw35 = cfg35_crispr.clone();
        cfg35_crispr_sw35.compat = sw35;
        let vcf_crispr_sw35 = run_core_vcf(&cfg35_crispr_sw35).expect("crispr + sw35");
        assert!(
            vcf_crispr_sw35.contains("##VarDictRustCompat=off\n"),
            "S-08: isolated Switch 35 with -J must stamp ##VarDictRustCompat=off"
        );
        assert_eq!(
            vcf_crispr_sw35.replacen("##VarDictRustCompat=off\n", "", 1),
            run_core_vcf(&cfg35_crispr).expect("crispr + vj"),
            "CRISPR (-J) must bypass canonical_vcf_complex_left_align"
        );
        // Review Focus #4: Contig-start `POS == 1` homopolymer deletion stops cleanly at POS=1 (`POS >= 1`, valid anchor)
        let mut ref_pos1 = non_rep_ref(0x3535_9999_1111_0001, 120);
        ref_pos1[0..30].fill(b'A'); // pos 1..=30 == 'A'
        ref_pos1[30] = b'C'; // pos 31 == 'C'
        let fa_pos1 = write_multi_contig_fasta(dir.path(), "w6_pos1", &[("chr1", &ref_pos1)]);
        let bam_pos1 = dir.path().join("w6_pos1.bam");
        let mut recs_pos1 = Vec::new();
        for i in 0..6usize {
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            // 27M (1..=27 'A', PMEAN=27 >= 25) + 1D (deletes pos 28 'A') + 35M (29..=63)
            let mut dseq = vec![b'A'; 27];
            dseq.extend_from_slice(&ref_pos1[28..63]);
            let mut dq = vec![38u8; 62];
            dq[25] = 20;
            dq[26] = 20;
            recs_pos1.push(mk_contig_rec(
                &format!("p1_del_{i}"),
                0,
                flags,
                1,
                &[(27, Kind::Match), (1, Kind::Deletion), (35, Kind::Match)],
                dseq,
                dq,
                None,
            ));
        }
        write_multi_contig_bam(&bam_pos1, &[("chr1", ref_pos1.len())], recs_pos1)
            .expect("bam_pos1");
        let cfg_pos1 = Config {
            reference: fa_pos1.to_string_lossy().into_owned(),
            bam: bam_pos1.to_string_lossy().into_owned(),
            sample: "POS1".to_string(),
            sample_explicit: true,
            region: Some("chr1:1-90".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            omit_end_tag: true,
            threads: 1,
            compat: sw35,
            ..Config::default()
        };
        let pos1_rows = extract_variants(&run_core_vcf(&cfg_pos1).expect("pos1 vcf"));
        assert!(
            pos1_rows.len() == 1 && pos1_rows[0].starts_with("chr1\t1\t.\tAA\tA\t"),
            "contig-start POS=1 left-alignment must stop cleanly at POS=1 (chr1:1 AA->A), got:\n{}",
            pos1_rows.join("\n")
        );

        let s36_rows = extract_variants(&diag_vcfs[3]);
        assert_eq!(
            diag_vars[3]
                .lines()
                .filter(|l| !l.trim().is_empty())
                .count(),
            1,
            "Switch 36 isolated .var must reconcile split Tumor/Normal representations into 1 row"
        );
        assert!(
            s36_rows.len() == 1
                && s36_rows[0].starts_with("chr1\t111\t.\tTCAG\tT\t")
                && s36_rows[0].contains("STATUS=Germline;")
                && !s36_rows[0].contains("StrongSomatic")
                && !s36_rows[0].contains("StrongLOH"),
            "Switch 36 isolated VCF must emit 1 reconciled STATUS=Germline row with 0 shadow collisions, got:\n{}",
            s36_rows.join("\n")
        );
        let s36_cols: Vec<&str> = s36_rows[0].split('\t').collect();
        assert!(
            s36_cols[9].starts_with("1/0:24:12:")
                && s36_cols[10].starts_with("1/0:24:12:"),
            "Switch 36 isolated must preserve het GT and VD=12 in BOTH Tumor and Normal columns: {}",
            s36_rows[0]
        );

        let s37_rows = extract_variants(&diag_vcfs[4]);
        let s37_150 = s37_rows
            .iter()
            .find(|l| l.starts_with("chr1\t150\t.\tT\tA\t"))
            .expect("Switch 37 pos 150");
        let s37_210 = s37_rows
            .iter()
            .find(|l| l.starts_with("chr1\t210\t.\tG\tT\t"))
            .expect("Switch 37 pos 210");
        assert!(
            s37_150.contains(";VD=4;") && s37_210.contains(";VD=4;"),
            "Switch 37 isolated must reject partial-flank 4S at pos 150 (VD=8 -> VD=4) while keeping pos 210 intact: {s37_150}"
        );

        let s38_rows = extract_variants(&diag_vcfs[5]);
        let s38_120 = s38_rows
            .iter()
            .find(|l| l.starts_with("chr1\t120\t.\tA\tG\t"))
            .expect("Switch 38 pos 120");
        let s38_165 = s38_rows
            .iter()
            .find(|l| l.starts_with("chr1\t165\t.\tAC\tTG\t"))
            .expect("Switch 38 pos 165");
        let s38_209 = s38_rows
            .iter()
            .find(|l| l.starts_with("chr1\t209\t.\tTG\tT\t"))
            .expect("Switch 38 pos 209");
        assert!(
            s38_120.contains(";SHIFT3=0;MSI=6;MSILEN=1;")
                && s38_165.contains(";SHIFT3=0;")
                && s38_209.contains(";SHIFT3=5;"),
            "Switch 38 isolated must clamp SNV & equal-length MNV SHIFT3 to 0 while keeping MSI/MSILEN and indel SHIFT3=5: {}",
            s38_rows.join("\n")
        );

        // 4. Verify `COMPAT_OFF`, `--preset wes`, and `--preset ctdna` compose all 6 fixes cleanly!
        for (cname, base_cfg) in &cases {
            let mut off_cfg = (*base_cfg).clone();
            off_cfg.compat = COMPAT_OFF;
            let off_vcf = run_via_core_run(&off_cfg, &format!("off_{cname}"), false);
            assert!(
                off_vcf.contains("##VarDictRustCompat=off\n"),
                "COMPAT_OFF must stamp ##VarDictRustCompat=off on {cname}"
            );
            let off_rows = extract_variants(&off_vcf);
            match *cname {
                "case33_sclip_majority" => assert!(
                    off_rows.len() == 1
                        && off_rows[0].starts_with("chr1\t100\t")
                        && off_rows[0].contains(";VD=3;"),
                    "COMPAT_OFF case33: {off_rows:?}"
                ),
                "case34_mate_overlap_u" => {
                    let r140 = off_rows
                        .iter()
                        .find(|l| l.starts_with("chr1\t140\t"))
                        .unwrap();
                    let r160 = off_rows
                        .iter()
                        .find(|l| l.starts_with("chr1\t160\t"))
                        .unwrap();
                    assert!(r140.contains(";BIAS=2:2;") && r140.ends_with(":7,7"));
                    assert!(
                        r160.contains(";BIAS=2:0;")
                            && r160.contains(";VARBIAS=0:6;")
                            && r160.ends_with(":0,6")
                    );
                }
                "case35_left_align" => assert!(
                    off_rows.len() == 1 && off_rows[0].starts_with("chr1\t100\t.\tTAAG\tT\t"),
                    "COMPAT_OFF case35: {off_rows:?}"
                ),
                "case36_somatic_split" => assert!(
                    off_rows.len() == 1
                        && off_rows[0].starts_with("chr1\t111\t.\tTCAG\tT\t")
                        && off_rows[0].contains("STATUS=Germline;")
                        && off_rows[0].contains(";TYPE=Deletion;"),
                    "COMPAT_OFF case36 (Switch 36 + Switch 29): {off_rows:?}"
                ),
                "case37_adj_snv_flank" => {
                    let r150 = off_rows
                        .iter()
                        .find(|l| l.starts_with("chr1\t150\t"))
                        .unwrap();
                    assert!(r150.contains(";VD=4;"));
                }
                "case38_indel_shift3" => {
                    let r120 = off_rows
                        .iter()
                        .find(|l| l.starts_with("chr1\t120\t"))
                        .unwrap();
                    let r165 = off_rows
                        .iter()
                        .find(|l| l.starts_with("chr1\t165\t"))
                        .unwrap();
                    let r209 = off_rows
                        .iter()
                        .find(|l| l.starts_with("chr1\t209\t"))
                        .unwrap();
                    assert!(
                        r120.contains(";SHIFT3=0;")
                            && r165.contains(";SHIFT3=0;")
                            && r209.contains(";SHIFT3=5;")
                    );
                }
                _ => unreachable!(),
            }
        }

        for preset in [WorkflowPreset::Wes, WorkflowPreset::Ctdna] {
            let mut p_cfg = Config::from_preset(preset);
            assert!(
                p_cfg.compat.sclip_majority_count_first
                    && p_cfg.compat.mate_overlap_both_strands
                    && p_cfg.compat.canonical_vcf_complex_left_align
                    && p_cfg.compat.somatic_reconcile_split_alleles
                    && p_cfg.compat.adj_snv_full_sclip_match
                    && p_cfg.compat.indel_only_shift3,
                "Config::from_preset({preset}) must enable all 6 Wave-6 switches"
            );
            p_cfg.reference = fa36.to_string_lossy().into_owned();
            p_cfg.bam = format!("{}|{}", bam36_t.display(), bam36_n.display());
            p_cfg.sample = "W6_T|W6_N".to_string();
            p_cfg.sample_explicit = true;
            p_cfg.region = Some("chr1:80-155".to_string());
            p_cfg.vcf_min_depth = Some(VcfThreshold::new(10));
            p_cfg.vcf_all_alleles = true;
            p_cfg.threads = 1;
            let p_vcf = run_core_vcf(&p_cfg).expect("preset paired somatic VCF");
            let p_rows = extract_variants(&p_vcf);
            assert!(
                p_vcf.contains(&format!("##VarDictRustPreset={preset}\n"))
                    && p_rows.len() == 1
                    && p_rows[0].starts_with("chr1\t111\t.\tTCAG\tT\t")
                    && p_rows[0].contains("STATUS=Germline;"),
                "--preset {preset} must compose Wave-6 somatic split reconciliation cleanly, got:\n{p_vcf}"
            );
        }

        // 5a. Real-Data Bug #1 Regression (`GIAB HG002 chr20` distinct-`END` symbolic `<DUP>` SVs):
        //     Two distinct long insertions (`> sv_min_len = 50`: `55I` -> `END=205, SVLEN=55` and
        //     `64I` -> `END=214, SVLEN=64`) anchored at identical `start_pos = 150` emit symbolic
        //     `ALT = <DUP>` under `COMPAT_OFF`. `dedup_post_norm_vec` MUST key on `end_pos` alongside
        //     `(start_pos, ref_allele, var_allele)` so BOTH distinct-`END` `<DUP>` SVs survive in
        //     `--emit-intermediate` and `--vcf-all-alleles` while single-winner VCF retains the `VD=6` winner!
        let mut ref_dup2 = non_rep_ref(0xD092_2026_0150_ABCD, 340);
        ref_dup2[149] = b'A'; // 1-based 150 == 'A'
        ref_dup2[150] = b'G'; // 1-based 151 == 'G'
        let mut ins55 = non_rep_ref(0x5555_1111_2222_3333, 55);
        ins55[0] = b'C';
        ins55[54] = b'C';
        let mut ins64 = non_rep_ref(0x6464_4444_5555_6666, 64);
        ins64[0] = b'T';
        ins64[63] = b'T';
        let fa_dup2 = write_multi_contig_fasta(dir.path(), "w6_dup_2end", &[("chr1", &ref_dup2)]);
        let bam_dup2 = dir.path().join("w6_dup_2end.bam");
        let mut recs_dup2 = Vec::new();
        for i in 0..10usize {
            let s = 115 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs_dup2.push(mk_contig_rec(
                &format!("dup2_wt_{i}"),
                0,
                flags,
                s,
                &[(80, Kind::Match)],
                ref_dup2[s - 1..s - 1 + 80].to_vec(),
                vec![38u8; 80],
                None,
            ));
        }
        for i in 0..6usize {
            let s = 118 + (i % 3);
            let left_m = 151 - s; // covers s..=150 -> insertion anchored at 150
            let right_m = 32usize;
            let mut seq = ref_dup2[s - 1..150].to_vec();
            seq.extend_from_slice(&ins55);
            seq.extend_from_slice(&ref_dup2[150..150 + right_m]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs_dup2.push(mk_contig_rec(
                &format!("dup2_55_{i}"),
                0,
                flags,
                s,
                &[
                    (left_m, Kind::Match),
                    (55, Kind::Insertion),
                    (right_m, Kind::Match),
                ],
                seq,
                vec![39u8; left_m + 55 + right_m],
                None,
            ));
        }
        for i in 0..4usize {
            let s = 119 + (i % 2);
            let left_m = 151 - s;
            let right_m = 32usize;
            let mut seq = ref_dup2[s - 1..150].to_vec();
            seq.extend_from_slice(&ins64);
            seq.extend_from_slice(&ref_dup2[150..150 + right_m]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs_dup2.push(mk_contig_rec(
                &format!("dup2_64_{i}"),
                0,
                flags,
                s,
                &[
                    (left_m, Kind::Match),
                    (64, Kind::Insertion),
                    (right_m, Kind::Match),
                ],
                seq,
                vec![38u8; left_m + 64 + right_m],
                None,
            ));
        }
        recs_dup2.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam_dup2, &[("chr1", ref_dup2.len())], recs_dup2)
            .expect("bam_dup2");

        let mut cfg_dup2 = Config {
            reference: fa_dup2.to_string_lossy().into_owned(),
            bam: bam_dup2.to_string_lossy().into_owned(),
            sample: "DUP2".to_string(),
            sample_explicit: true,
            region: Some("chr1:115-240".to_string()),
            sv_min_len: 50,
            vcf_min_splitreads: 0,
            freq: 0.01,
            af_threshold: 0.01,
            vcf_all_alleles: true,
            threads: 1,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let dup2_var = run_via_core_run(&cfg_dup2, "dup2_var", true);
        let dup2_vcf_all = run_via_core_run(&cfg_dup2, "dup2_vcf_all", false);
        cfg_dup2.vcf_all_alleles = false;
        let dup2_vcf_one = run_via_core_run(&cfg_dup2, "dup2_vcf_one", false);

        let dup2_var_ends: Vec<&str> = dup2_var
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| l.split('\t').nth(4).unwrap())
            .collect();
        assert_eq!(
            dup2_var_ends,
            vec!["205", "214"],
            "COMPAT_OFF .var must preserve BOTH distinct-END <DUP> SVs at start_pos=150 (END=205 & END=214), got:\n{dup2_var}"
        );
        let dup2_all_rows = extract_variants(&dup2_vcf_all);
        assert_eq!(
            dup2_all_rows.len(),
            2,
            "COMPAT_OFF --vcf-all-alleles must emit BOTH distinct-END <DUP> SVs, got:\n{dup2_vcf_all}"
        );
        assert!(
            dup2_all_rows[0].contains(";END=205;")
                && dup2_all_rows[0].contains(";SVTYPE=DUP;SVLEN=55")
                && dup2_all_rows[1].contains(";END=214;")
                && dup2_all_rows[1].contains(";SVTYPE=DUP;SVLEN=64"),
            "distinct-END <DUP> rows must retain exact END=205/SVLEN=55 and END=214/SVLEN=64:\n{}",
            dup2_all_rows.join("\n")
        );
        let dup2_one_rows = extract_variants(&dup2_vcf_one);
        assert_eq!(
            dup2_one_rows.len(),
            2,
            "F-05: COMPAT_OFF single-allele VCF (vcf_all_alleles=false) must retain BOTH distinct-END co-anchored <DUP> SVs, got:\n{dup2_vcf_one}"
        );
        assert!(
            dup2_one_rows[0].contains(";END=205;")
                && dup2_one_rows[0].contains(";SVTYPE=DUP;SVLEN=55")
                && dup2_one_rows[1].contains(";END=214;")
                && dup2_one_rows[1].contains(";SVTYPE=DUP;SVLEN=64"),
            "F-05: COMPAT_OFF single-allele VCF must preserve END=205 and END=214 rows:\n{}",
            dup2_one_rows.join("\n")
        );
        let mut cfg_dup2_vj = cfg_dup2.clone();
        cfg_dup2_vj.compat = COMPAT_VARDICTJAVA_1_8_3;
        cfg_dup2_vj.vcf_all_alleles = false;
        let dup2_vj_one = run_via_core_run(&cfg_dup2_vj, "dup2_vj_one", false);
        let dup2_vj_one_rows = extract_variants(&dup2_vj_one);
        assert!(
            dup2_vj_one_rows.len() == 1
                && !dup2_vj_one.contains("##VarDictRustCompat=off")
                && dup2_vj_one_rows[0].contains("\t<DUP>\t")
                && dup2_vj_one_rows[0].contains(";VD=6;")
                && dup2_vj_one_rows[0].contains(";SVTYPE=DUP;SVLEN=56;"),
            "COMPAT_VARDICTJAVA_1_8_3 without --vcf-all-alleles must still collapse co-anchored <DUP> SVs to 1 highest-VD row (55I winner: VD=6, legacy SVLEN=56), got:\n{dup2_vj_one}"
        );

        // 5b. Real-Data Bug #2 Regression (`GIAB HG002` / `SEQC2` `-u` insertion next-position
        //     reference overlay shortfall subtraction + non-`-u` zero-diff confinement + `adjust_mnp`
        //     `adj_cnt` `overlap_agreed_pairs` propagation):
        //     At `pos = 145`, 6 overlapping FR pairs (`36M 1I 43M`) + 2 leading-`1I` reverse reads
        //     starting at `146` (`1I 55M`, recorded at `145` without incrementing `ref_coverage[145]`)
        //     yield `cnt.cnt = 8 > ref_coverage[145] = 6` (`extracnt = 0`), while `14` WT reads
        //     starting at `146` (`1` fwd + `13` rev) yield `ref_coverage[146] = 22` (`8 < 22 - 8 = 14`)
        //     and `next_var.fwd = 1 < cnt.fwd = 3`, directly executing `tovars.rs` shortfall transfer!
        let mut ref_u_ins = non_rep_ref(0x3434_1450_2026_9999, 320);
        ref_u_ins[144] = b'G'; // 1-based 145 == 'G'
        ref_u_ins[145] = b'T'; // 1-based 146 == 'T' (`next_pos` for insertion `+C` at 145)
        let fa_u_ins = write_multi_contig_fasta(dir.path(), "w6_u_ins_dp", &[("chr1", &ref_u_ins)]);
        let bam_u_ins = dir.path().join("w6_u_ins_dp.bam");
        let mut recs_u_ins = Vec::new();
        for idx in 0..6usize {
            let r1_s = 110 + (idx % 3);
            let r2_s = 116 + (idx % 3);
            let tlen = (r2_s + 79 - r1_s) as i32;
            let qname = format!("uins_pair_{idx}");
            let left1 = 146 - r1_s; // covers r1_s..=145, then 1I ('C') anchored at 145
            let right1 = 80 - left1 - 1;
            let mut s1 = ref_u_ins[r1_s - 1..145].to_vec();
            s1.push(b'C');
            s1.extend_from_slice(&ref_u_ins[145..145 + right1]);
            let left2 = 146 - r2_s;
            let right2 = 80 - left2 - 1;
            let mut s2 = ref_u_ins[r2_s - 1..145].to_vec();
            s2.push(b'C');
            s2.extend_from_slice(&ref_u_ins[145..145 + right2]);
            recs_u_ins.push(mk_contig_rec(
                &qname,
                0,
                f_flags,
                r1_s,
                &[
                    (left1, Kind::Match),
                    (1, Kind::Insertion),
                    (right1, Kind::Match),
                ],
                s1,
                vec![38u8; 80],
                Some((0, r2_s, tlen)),
            ));
            recs_u_ins.push(mk_contig_rec(
                &qname,
                0,
                r_flags,
                r2_s,
                &[
                    (left2, Kind::Match),
                    (1, Kind::Insertion),
                    (right2, Kind::Match),
                ],
                s2,
                vec![38u8; 80],
                Some((0, r1_s, -tlen)),
            ));
        }
        // 2 reverse single-end reads starting at 146 with leading `1I` ('C') + `55M`:
        // increments `insertion_variants[145]["+C"]` to `cnt = 8` while leaving `ref_coverage[145] = 6`!
        for i in 0..2usize {
            let mut seq_lead = vec![b'C'];
            seq_lead.extend_from_slice(&ref_u_ins[145..200]);
            recs_u_ins.push(mk_contig_rec(
                &format!("uins_lead146_{i}"),
                0,
                Flags::REVERSE_COMPLEMENTED,
                146,
                &[(1, Kind::Insertion), (55, Kind::Match)],
                seq_lead,
                vec![38u8; 56],
                None,
            ));
        }
        // 14 reverse-skewed WT reads starting at 146 (`1` fwd + `13` rev -> `next_var.fwd = 1 < cnt.fwd = 3`)!
        for i in 0..14usize {
            let flags = if i == 0 {
                Flags::empty()
            } else {
                Flags::REVERSE_COMPLEMENTED
            };
            recs_u_ins.push(mk_contig_rec(
                &format!("uins_wt146_{i}"),
                0,
                flags,
                146,
                &[(55, Kind::Match)],
                ref_u_ins[145..200].to_vec(),
                vec![38u8; 55],
                None,
            ));
        }
        // Also add a 2-bp MNP at 175..=176 (`adjust_mnp` merges 4 overlapping FR pairs with 2-bp MNP
        // + 2 overlapping FR pairs ending at 175 with 1-bp left-SNV via `adj_cnt`, proving `adj_cnt`
        // propagates `overlap_agreed_pairs` so `ALD` rebalances from `0,6` to `3,3`!)
        let b175 = if ref_u_ins[174] == b'A' { b'C' } else { b'A' };
        let b176 = if ref_u_ins[175] == b'G' { b'T' } else { b'G' };
        for idx in 0..4usize {
            let r1_s = 148 + (idx % 2);
            let r2_s = 152 + (idx % 2);
            let tlen = (r2_s + 52 - r1_s) as i32;
            let qname = format!("umnp_full_{idx}");
            let mut s1 = ref_u_ins[r1_s - 1..r1_s - 1 + 52].to_vec();
            s1[175 - r1_s] = b175;
            s1[176 - r1_s] = b176;
            let mut s2 = ref_u_ins[r2_s - 1..r2_s - 1 + 52].to_vec();
            s2[175 - r2_s] = b175;
            s2[176 - r2_s] = b176;
            recs_u_ins.push(mk_contig_rec(
                &qname,
                0,
                f_flags,
                r1_s,
                &[(52, Kind::Match)],
                s1,
                vec![38u8; 52],
                Some((0, r2_s, tlen)),
            ));
            recs_u_ins.push(mk_contig_rec(
                &qname,
                0,
                r_flags,
                r2_s,
                &[(52, Kind::Match)],
                s2,
                vec![38u8; 52],
                Some((0, r1_s, -tlen)),
            ));
        }
        for idx in 0..2usize {
            let r1_s = 148 + idx;
            let r2_s = 152 + idx;
            let tlen = (r2_s + 52 - r1_s) as i32;
            let qname = format!("umnp_left_{idx}");
            let mut s1 = ref_u_ins[r1_s - 1..r1_s - 1 + 52].to_vec();
            s1[176 - r1_s] = b176; // 1-bp right-SNV at 176 (`tref.cnt = 2 < vref.cnt = 4`), absorbed by adjust_mnp RIGHT CHECK via adj_cnt!
            let mut s2 = ref_u_ins[r2_s - 1..r2_s - 1 + 52].to_vec();
            s2[176 - r2_s] = b176;
            recs_u_ins.push(mk_contig_rec(
                &qname,
                0,
                f_flags,
                r1_s,
                &[(52, Kind::Match)],
                s1,
                vec![38u8; 52],
                Some((0, r2_s, tlen)),
            ));
            recs_u_ins.push(mk_contig_rec(
                &qname,
                0,
                r_flags,
                r2_s,
                &[(52, Kind::Match)],
                s2,
                vec![38u8; 52],
                Some((0, r1_s, -tlen)),
            ));
        }
        recs_u_ins.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam_u_ins, &[("chr1", ref_u_ins.len())], recs_u_ins)
            .expect("bam_u_ins");

        let mut compat_loo34 = COMPAT_OFF;
        compat_loo34.mate_overlap_both_strands = false;
        let cfg_uins_loo34 = Config {
            reference: fa_u_ins.to_string_lossy().into_owned(),
            bam: bam_u_ins.to_string_lossy().into_owned(),
            sample: "UINS".to_string(),
            sample_explicit: true,
            region: Some("chr1:105-205".to_string()),
            unique_mode_alignment_enabled: true,
            freq: 0.01,
            af_threshold: 0.01,
            threads: 1,
            compat: compat_loo34,
            ..Config::default()
        };
        let mut cfg_uins_off = cfg_uins_loo34.clone();
        cfg_uins_off.compat = COMPAT_OFF;
        let uins_loo_rows = extract_variants(&run_core_vcf(&cfg_uins_loo34).expect("uins loo34"));
        let uins_off_rows = extract_variants(&run_core_vcf(&cfg_uins_off).expect("uins off"));
        assert_eq!(
            uins_loo_rows.len(),
            3,
            "expected insertion@145 + cis MNP@175 + trans SNV@176 in loo34 (Switch 44 active): {uins_loo_rows:?}"
        );
        assert_eq!(
            uins_off_rows.len(),
            3,
            "expected insertion@145 + cis MNP@175 + trans SNV@176 in off (Switch 44 active): {uins_off_rows:?}"
        );
        // Check Locus 1 (`pos = 145` `+C` insertion borrowing `ref_coverage[146]`):
        let loo_smp: Vec<&str> = uins_loo_rows[0]
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .collect();
        let off_smp: Vec<&str> = uins_off_rows[0]
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .collect();
        // FORMAT: GT:DP:VD:AD:AF:RD:ALD
        assert_eq!(
            (off_smp[0], off_smp[1], off_smp[2], off_smp[3], off_smp[4]),
            (loo_smp[0], loo_smp[1], loo_smp[2], loo_smp[3], loo_smp[4]),
            "Switch 34 deferred rebalancing + shortfall transfer MUST conserve exact GT, DP, VD, AD(RD,VD), and AF on next-pos-borrowing insertions (loo34={:?} vs off={:?})",
            uins_loo_rows[0],
            uins_off_rows[0]
        );
        assert_eq!(
            (loo_smp[6], off_smp[6]),
            ("0,8", "3,5"),
            "Switch 34 must rebalance insertion ALD from 0,8 to 3,5 while conserving exact AD: {}",
            uins_off_rows[0]
        );
        // Check Locus 2 (`pos = 175` cis MNP `VD=4 -> ALD 2,2`) & Locus 3 (`pos = 176` trans SNV `VD=2 -> ALD 1,1`) under Switch 44:
        let loo_mnp: Vec<&str> = uins_loo_rows[1]
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .collect();
        let off_mnp: Vec<&str> = uins_off_rows[1]
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .collect();
        let loo_trans: Vec<&str> = uins_loo_rows[2]
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .collect();
        let off_trans: Vec<&str> = uins_off_rows[2]
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .collect();
        assert_eq!(
            (loo_mnp[2], off_mnp[2], loo_mnp[6], off_mnp[6]),
            ("4", "4", "0,4", "2,2"),
            "Switch 34 + Switch 44 must rebalance cis MNP@175 (VD=4 -> ALD 2,2): {}",
            uins_off_rows[1]
        );
        assert_eq!(
            (loo_trans[2], off_trans[2], loo_trans[6], off_trans[6]),
            ("2", "2", "0,2", "1,1"),
            "Switch 34 + Switch 44 must rebalance preserved trans SNV@176 (VD=2 -> ALD 1,1): {}",
            uins_off_rows[2]
        );
        // Also verify `adjust_mnp` `adj_cnt` `overlap_agreed_pairs` propagation (`4 + 2 = 6 -> ALD 3,3`) when Switch 44 is off:
        let mut cfg_uins_no44_loo34 = cfg_uins_loo34.clone();
        cfg_uins_no44_loo34.compat.mnp_cis_haplotype_phasing = false;
        let mut cfg_uins_no44_off = cfg_uins_off.clone();
        cfg_uins_no44_off.compat.mnp_cis_haplotype_phasing = false;
        let no44_loo_rows =
            extract_variants(&run_core_vcf(&cfg_uins_no44_loo34).expect("no44 loo34"));
        let no44_off_rows = extract_variants(&run_core_vcf(&cfg_uins_no44_off).expect("no44 off"));
        assert_eq!((no44_loo_rows.len(), no44_off_rows.len()), (2, 2));
        let no44_loo_mnp: Vec<&str> = no44_loo_rows[1]
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .collect();
        let no44_off_mnp: Vec<&str> = no44_off_rows[1]
            .split('\t')
            .nth(9)
            .unwrap()
            .split(':')
            .collect();
        assert_eq!(
            (
                no44_loo_mnp[2],
                no44_off_mnp[2],
                no44_loo_mnp[6],
                no44_off_mnp[6]
            ),
            ("6", "6", "0,6", "3,3"),
            "adjust_mnp adj_cnt must propagate overlap_agreed_pairs (4 + 2 = 6 -> ALD 3,3): {}",
            no44_off_rows[1]
        );
        // Check non-`-u` (`unique_mode_alignment_enabled = false`) zero-diff confinement:
        let mut cfg_nou_loo34 = cfg_uins_loo34.clone();
        cfg_nou_loo34.unique_mode_alignment_enabled = false;
        let mut cfg_nou_off = cfg_uins_off.clone();
        cfg_nou_off.unique_mode_alignment_enabled = false;
        assert_eq!(
            run_core_vcf(&cfg_nou_off).expect("no-u off"),
            run_core_vcf(&cfg_nou_loo34).expect("no-u loo34"),
            "Switch 34 MUST be a 100% byte-identical no-op whenever -u is disabled"
        );
        // Preserve downstream external-crate struct-update syntax `VariationData { ..Default::default() }` across v1.1.x:
        let ext_vd = vardictrust_core::variations::VariationData {
            duprate: 0.25,
            ..Default::default()
        };
        assert!(!ext_vd.overlap_strand_rebalanced && (ext_vd.duprate - 0.25).abs() < f64::EPSILON);
    }

    #[test]
    fn compat_wave6_split_tile_1_1mbp_seam_parity_switches_35_and_36() {
        use noodles::sam::alignment::record::cigar::op::Kind;
        use noodles::sam::alignment::record::Flags;
        use vardictrust_core::config::COMPAT_OFF;

        // `1,100,000 bp` (> `DEFAULT_UNTILED_SPAN_MAX = 1_000_000`) synthetic contig so default
        // `effective_tile_size` splits `[1, 1_100_000]` into 11 `100 kbp` tiles (`[1, 100_000]`,
        // `[100_001, 200_000]`, ..., `[1_000_001, 1_100_000]`) with a live tile seam at
        // `100_000 | 100_001`, while `[99_500, 100_500]` (`1,001 bp <= 1 Mbp`) runs untiled (`AGENTS.md §10`).
        let dir = tempfile::tempdir().expect("tempdir");
        let contig_len = 1_100_000usize;
        let mut s = 0x5EA4_2026_0111_6666_u64;
        let mut ref_seq = Vec::with_capacity(contig_len);
        let mut prev1 = 0u8;
        let mut prev2 = 0u8;
        for _ in 0..contig_len {
            loop {
                s = s
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                let b = b"ACGT"[((s >> 62) & 3) as usize];
                if b != prev1 && b != prev2 {
                    prev2 = prev1;
                    prev1 = b;
                    ref_seq.push(b);
                    break;
                }
            }
        }

        // Locus A (`Switch 35` repeat indel collision across `100_000 | 100_001`):
        // Place `"GCTAAGAAGAAGAAGCTGA"` starting at 1-based `99_993` (`idx = 99_992`):
        // - `99_995` (`idx 99_994`) = `'T'`
        // - `99_996..=100_007` (`idx 99_995..100_007`) = `"AAGAAGAAGAAG"` (4x `"AAG"` spanning `100_000 | 100_001`!)
        // Reads deleting `99_999..=100_001` (4 reads, pileup key `99_999 <= 100_000` in tile 0) and
        // reads deleting `100_005..=100_007` (10 reads, pileup key `100_005 >= 100_001` in tile 1)
        // BOTH left-align to `(chr1, 99_995, TAAG, T)` -> Ruling 3 must retain the `VD=10` winner across the seam!
        ref_seq[99_992..100_011].copy_from_slice(b"GCTAAGAAGAAGAAGCTGA");

        // Locus B (`Switch 36` split tumor/normal germline deletion across `100_000 | 100_001` on a second
        // `200_000 | 200_001` seam, AND also right across `100_000 | 100_001` in a dedicated paired BAM):
        // Place `"CGATCAGCTA"` at `99_997..=100_006` (`idx 99_996..100_006`) on a second contig `chr2` (`1_100_000 bp`)
        // OR place Locus A across `200_000 | 200_001` (`tile 1 | tile 2`) and Locus B across `100_000 | 100_001` (`tile 0 | tile 1`)
        // on the SAME `1_100_000 bp` `chr1` contig so ONE run tests BOTH seams simultaneously!
        // Let's place Locus B right at `100_000 | 100_001` and Locus A right at `200_000 | 200_001` (AND compare
        // `[1, 1_100_000]` tiled against `[99_500, 200_500]` `101,001 bp <= 1 Mbp` untiled!):
        // Reset `99_992..100_011` cleanly for Locus B at `100_000 | 100_001`, and put Locus A at `200_000 | 200_001`!
        ref_seq[99_996..100_006].copy_from_slice(b"CGATCAGCTA"); // 100_000='T', 100_001..=100_003="CAG" -> (100_000, "TCAG", "T")
        ref_seq[199_992..200_011].copy_from_slice(b"GCTAAGAAGAAGAAGCTGA"); // 199_995='T', 199_996..=200_007="AAGAAGAAGAAG"

        let fa = write_multi_contig_fasta(dir.path(), "w6_seam_1_1m", &[("chr1", &ref_seq)]);
        let bam_t = dir.path().join("w6_seam_t.bam");
        let bam_n = dir.path().join("w6_seam_n.bam");
        let mut recs_t = Vec::new();
        let mut recs_n = Vec::new();

        // 1) At seam `100_000 | 100_001` (`Switch 36`):
        //    - Tumor: 12 WT reads + 12 `4D1I` (`-4^T` at key `100_000` in tile 0 -> `(100_000, TCAG, T)`)
        //    - Normal: 12 WT reads + 12 `3D` (`-3` at key `100_001` in tile 1 -> `(100_000, TCAG, T)`)
        for i in 0..12usize {
            let s_pos = 99_972 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt_seq = ref_seq[s_pos - 1..s_pos - 1 + 65].to_vec();
            let wt_q = vec![38u8; 65];
            recs_t.push(mk_contig_rec(
                &format!("s36_twt_{i}"),
                0,
                flags,
                s_pos,
                &[(65, Kind::Match)],
                wt_seq.clone(),
                wt_q.clone(),
                None,
            ));
            recs_n.push(mk_contig_rec(
                &format!("s36_nwt_{i}"),
                0,
                flags,
                s_pos,
                &[(65, Kind::Match)],
                wt_seq,
                wt_q,
                None,
            ));

            // Tumor `4D1I` at 100_000..=100_003:
            let left_t = 100_000 - s_pos;
            let right_m = 28usize;
            let mut t_seq = ref_seq[s_pos - 1..99_999].to_vec();
            t_seq.push(b'T');
            t_seq.extend_from_slice(&ref_seq[100_003..100_003 + right_m]);
            let mut t_q = vec![37 + (i % 3) as u8; left_t + 1 + right_m];
            t_q[left_t - 2] = 20;
            t_q[left_t - 1] = 20;
            recs_t.push(mk_contig_rec(
                &format!("s36_tvar_{i}"),
                0,
                flags,
                s_pos,
                &[
                    (left_t, Kind::Match),
                    (4, Kind::Deletion),
                    (1, Kind::Insertion),
                    (right_m, Kind::Match),
                ],
                t_seq,
                t_q,
                None,
            ));

            // Normal `3D` at 100_001..=100_003:
            let left_n = 100_001 - s_pos;
            let mut n_seq = ref_seq[s_pos - 1..100_000].to_vec();
            n_seq.extend_from_slice(&ref_seq[100_003..100_003 + right_m]);
            let mut n_q = vec![37 + (i % 3) as u8; left_n + right_m];
            n_q[left_n - 2] = 20;
            n_q[left_n - 1] = 20;
            recs_n.push(mk_contig_rec(
                &format!("s36_nvar_{i}"),
                0,
                flags,
                s_pos,
                &[
                    (left_n, Kind::Match),
                    (3, Kind::Deletion),
                    (right_m, Kind::Match),
                ],
                n_seq,
                n_q,
                None,
            ));
        }

        // 2) At seam `200_000 | 200_001` (`Switch 35` Ruling 3 repeat indel collision under default `realign = 1`):
        //    - 12 WT reads in both Tumor & Normal
        //    - 4 Tumor reads with `3D` at `199_996..=199_998` (pileup key `199_995 <= 200_000` in tile `[100_001, 200_000]`, `(199_995, TAAG, T)`, VD=4)
        //    - 10 Tumor reads with `4D1I` (`-4^G`) at `200_004..=200_007` (pileup key `200_004 >= 200_001` in tile `[200_001, 300_000]`, which `adj_complex` + `Switch 35` left-aligns across the seam to `(199_995, TAAG, T)`, VD=10)
        for i in 0..12usize {
            let s_pos = 199_970 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt_seq = ref_seq[s_pos - 1..s_pos - 1 + 70].to_vec();
            let wt_q = vec![38u8; 70];
            recs_t.push(mk_contig_rec(
                &format!("s35_twt_{i}"),
                0,
                flags,
                s_pos,
                &[(70, Kind::Match)],
                wt_seq.clone(),
                wt_q.clone(),
                None,
            ));
            recs_n.push(mk_contig_rec(
                &format!("s35_nwt_{i}"),
                0,
                flags,
                s_pos,
                &[(70, Kind::Match)],
                wt_seq,
                wt_q,
                None,
            ));
        }
        for i in 0..4usize {
            let s_pos = 199_970 + (i % 3);
            let left_m = 199_996 - s_pos; // 3D deletes 199_996..=199_998 ("AAG") -> key 199_995
            let right_m = 30usize;
            let mut seq = ref_seq[s_pos - 1..199_995].to_vec();
            seq.extend_from_slice(&ref_seq[199_998..199_998 + right_m]);
            let mut q = vec![36u8; left_m + right_m];
            q[left_m - 2] = 20;
            q[left_m - 1] = 20;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs_t.push(mk_contig_rec(
                &format!("s35_t_left_{i}"),
                0,
                flags,
                s_pos,
                &[
                    (left_m, Kind::Match),
                    (3, Kind::Deletion),
                    (right_m, Kind::Match),
                ],
                seq,
                q,
                None,
            ));
        }
        for i in 0..10usize {
            let s_pos = 199_976 + (i % 3);
            let left_m = 200_004 - s_pos; // 4D1I deletes 200_004..=200_007 ("GAAG") + inserts 'G' -> key 200_004
            let right_m = 28usize;
            let mut seq = ref_seq[s_pos - 1..200_003].to_vec();
            seq.push(b'G');
            seq.extend_from_slice(&ref_seq[200_007..200_007 + right_m]);
            let mut q = vec![39u8; left_m + 1 + right_m];
            q[left_m - 2] = 20;
            q[left_m - 1] = 20;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs_t.push(mk_contig_rec(
                &format!("s35_t_right_{i}"),
                0,
                flags,
                s_pos,
                &[
                    (left_m, Kind::Match),
                    (4, Kind::Deletion),
                    (1, Kind::Insertion),
                    (right_m, Kind::Match),
                ],
                seq,
                q,
                None,
            ));
        }

        recs_t.sort_by_key(|r| r.alignment_start().unwrap().get());
        recs_n.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam_t, &[("chr1", contig_len)], recs_t).expect("bam_t");
        write_multi_contig_bam(&bam_n, &[("chr1", contig_len)], recs_n).expect("bam_n");

        let bed_tiled = dir.path().join("tiled_1_1m.bed");
        let bed_untiled = dir.path().join("untiled_101k.bed");
        std::fs::write(&bed_tiled, "chr1\t0\t1100000\tSEAM_GENE\n").expect("bed_tiled");
        std::fs::write(&bed_untiled, "chr1\t99499\t200500\tSEAM_GENE\n").expect("bed_untiled");

        // Verify BOTH (1) Single-sample Simple mode AND (2) Paired Somatic mode across VCF ($ALL=1 & --vcf-all-alleles) and .var!
        for is_paired in [false, true] {
            for vcf_all in [false, true] {
                for emit_inter in [false, true] {
                    if emit_inter && vcf_all {
                        continue;
                    }
                    let make_cfg = |bed_path: &std::path::Path, tile_sz: Option<u32>| Config {
                        reference: fa.to_string_lossy().into_owned(),
                        bam: if is_paired {
                            format!("{}|{}", bam_t.display(), bam_n.display())
                        } else {
                            bam_t.to_string_lossy().into_owned()
                        },
                        sample: if is_paired {
                            "SEAM_T|SEAM_N".to_string()
                        } else {
                            "SEAM_T".to_string()
                        },
                        sample_explicit: true,
                        bed: Some(bed_path.to_string_lossy().into_owned()),
                        col_chr: 0,
                        col_start: 1,
                        col_end: 2,
                        col_seg_start: 1,
                        col_seg_end: 2,
                        col_gene: Some(3),
                        column_for_chromosome: Some(0),
                        zero_based: true,
                        zero_based_defined: true,
                        freq: 0.01,
                        af_threshold: 0.01,
                        vcf_all_alleles: vcf_all,
                        emit_intermediate: emit_inter,
                        fisher: true,
                        threads: 2,
                        tile_size: tile_sz,
                        compat: COMPAT_OFF,
                        ..Config::default()
                    };

                    let out_tiled =
                        run_core_vcf(&make_cfg(&bed_tiled, None)).expect("tiled 1.1M run");
                    let out_untiled = run_core_vcf(&make_cfg(
                        &bed_untiled,
                        Some(vardictrust_core::MAX_TILE_SIZE),
                    ))
                    .expect("untiled 101k run");
                    assert_eq!(
                        out_tiled, out_untiled,
                        "1.1 Mbp 100 kbp-tiled output MUST be byte-identical to untiled single-region output (paired={is_paired}, all_alleles={vcf_all}, intermediate={emit_inter})"
                    );

                    if !emit_inter {
                        let rows = extract_variants(&out_tiled);
                        assert_eq!(
                            rows.len(),
                            2,
                            "expected exact 2 reconciled/deduplicated records across both seams, got:\n{}",
                            rows.join("\n")
                        );
                        assert!(
                            rows[0].starts_with("chr1\t100000\t.\tTCAG\tT\t"),
                            "expected seam 100000|100001 locus at chr1:100000 TCAG->T, got: {}",
                            rows[0]
                        );
                        if is_paired {
                            assert!(
                                rows[0].contains("STATUS=Germline;"),
                                "paired Switch 36 across 100000|100001 seam must reconcile into STATUS=Germline, got: {}",
                                rows[0]
                            );
                        }
                        assert!(
                            rows[1].starts_with("chr1\t199995\t.\tTAAG\tT\t")
                                && (rows[1].contains(";VD=10;") || rows[1].contains(":10:")),
                            "Switch 35 Ruling 3 across 200000|200001 seam must select VD=10 winner at chr1:199995 TAAG->T, got: {}",
                            rows[1]
                        );
                    }
                }
            }
        }

        // 3) Copilot review regression (`100,050 AA>A` inside a `20,051 bp` poly-`A` tract
        //    `80,000..=100,050` with `79,999 = 'C'`, rolling past the initial `~11.2 kbp` tile
        //    halo AND across the `100,000 | 100,001` split-tile seam):
        //    Verify BOTH untiled `[100_000, 100_200]` (whose initial cache only loads down to
        //    `88,800`) AND `1.1 Mbp` tiled `[1, 1_100_000]` (plus untiled `[79_999, 100_200]`
        //    under full `COMPAT_OFF` `strict_region_bounds = true`) fetch bounded upstream chunks
        //    on demand and emit `chr2:79999 CA->C` identically across Single, Somatic, and Amplicon!
        let mut poly_seq = ref_seq.clone();
        poly_seq[79_998] = b'C'; // 1-based 79_999 = 'C'
        poly_seq[79_999..100_050].fill(b'A'); // 1-based 80_000..=100_050 = 20,051 'A's
        poly_seq[100_050] = b'G'; // 1-based 100_051 = 'G' (anchor right of poly-A)

        let fa_poly = write_multi_contig_fasta(dir.path(), "w6_poly20k", &[("chr2", &poly_seq)]);
        let bam_poly_t = dir.path().join("w6_poly20k_t.bam");
        let bam_poly_n = dir.path().join("w6_poly20k_n.bam");
        let mut poly_t = Vec::new();
        let mut poly_n = Vec::new();
        for i in 0..10usize {
            let s_pos = 100_030 + (i % 3); // starts inside tile [100_001, 200_000] & [100_000, 100_200]
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt_seq = poly_seq[s_pos - 1..s_pos - 1 + 55].to_vec();
            let wt_q = vec![38u8; 55];
            poly_t.push(mk_contig_rec(
                &format!("poly_twt_{i}"),
                0,
                flags,
                s_pos,
                &[(55, Kind::Match)],
                wt_seq.clone(),
                wt_q.clone(),
                None,
            ));
            poly_n.push(mk_contig_rec(
                &format!("poly_nwt_{i}"),
                0,
                flags,
                s_pos,
                &[(55, Kind::Match)],
                wt_seq,
                wt_q,
                None,
            ));

            // 1D deleting 1-based 100_050 ('A') -> raw ToVars allele at 100_049..=100_050 ("AA" -> "A"),
            // which must roll 20,050 bp upstream across cache & tile boundaries to `79,999 CA -> C`!
            let left_m = 100_050 - s_pos;
            let right_m = 30usize;
            let mut d_seq = poly_seq[s_pos - 1..100_049].to_vec();
            d_seq.extend_from_slice(&poly_seq[100_050..100_050 + right_m]);
            let d_q = vec![39u8; left_m + right_m];
            poly_t.push(mk_contig_rec(
                &format!("poly_tdel_{i}"),
                0,
                flags,
                s_pos,
                &[
                    (left_m, Kind::Match),
                    (1, Kind::Deletion),
                    (right_m, Kind::Match),
                ],
                d_seq,
                d_q,
                None,
            ));
        }
        poly_t.sort_by_key(|r| r.alignment_start().unwrap().get());
        poly_n.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&bam_poly_t, &[("chr2", contig_len)], poly_t).expect("bam_poly_t");
        write_multi_contig_bam(&bam_poly_n, &[("chr2", contig_len)], poly_n).expect("bam_poly_n");

        let bed_poly_narrow = dir.path().join("poly_100k_200.bed"); // 1-based [100_000, 100_200]
        let bed_poly_strict = dir.path().join("poly_79999_100200.bed"); // 1-based [79_999, 100_200]
        let bed_poly_tiled = dir.path().join("poly_1_1m.bed"); // 1-based [1, 1_100_000]
        std::fs::write(&bed_poly_narrow, "chr2\t99999\t100200\tPOLY_GENE\n").expect("narrow bed");
        std::fs::write(&bed_poly_strict, "chr2\t79998\t100200\tPOLY_GENE\n").expect("strict bed");
        std::fs::write(&bed_poly_tiled, "chr2\t0\t1100000\tPOLY_GENE\n").expect("tiled bed");

        for is_paired in [false, true] {
            // (a) Untiled `[100_000, 100_200]` vs tiled `[1, 1_100_000]` with `strict_region_bounds = false`:
            //     both MUST roll `100,050 AA>A` all the way to `chr2:79999 CA>C`!
            let mut compat_no_strict = COMPAT_OFF;
            compat_no_strict.strict_region_bounds = false;
            let make_poly_cfg = |bed_p: &std::path::Path, compat_prof| Config {
                reference: fa_poly.to_string_lossy().into_owned(),
                bam: if is_paired {
                    format!("{}|{}", bam_poly_t.display(), bam_poly_n.display())
                } else {
                    bam_poly_t.to_string_lossy().into_owned()
                },
                sample: if is_paired {
                    "POLY_T|POLY_N".to_string()
                } else {
                    "POLY_T".to_string()
                },
                sample_explicit: true,
                bed: Some(bed_p.to_string_lossy().into_owned()),
                col_chr: 0,
                col_start: 1,
                col_end: 2,
                col_seg_start: 1,
                col_seg_end: 2,
                col_gene: Some(3),
                column_for_chromosome: Some(0),
                zero_based: true,
                zero_based_defined: true,
                freq: 0.01,
                af_threshold: 0.01,
                realign: 0,
                fisher: true,
                threads: 2,
                compat: compat_prof,
                ..Config::default()
            };

            let vcf_narrow =
                run_core_vcf(&make_poly_cfg(&bed_poly_narrow, compat_no_strict)).expect("narrow");
            let vcf_tiled_ns =
                run_core_vcf(&make_poly_cfg(&bed_poly_tiled, compat_no_strict)).expect("tiled ns");
            assert_eq!(
                vcf_narrow, vcf_tiled_ns,
                "untiled [100_000, 100_200] and tiled [1, 1_100_000] must match byte-for-byte on 20kbp repeat (paired={is_paired})"
            );
            let rows_ns = extract_variants(&vcf_narrow);
            assert_eq!(rows_ns.len(), 1, "expected 1 call, got: {rows_ns:?}");
            assert!(
                rows_ns[0].starts_with("chr2\t79999\t.\tCA\tC\t"),
                "20kbp poly-A deletion at 100,050 must left-align to chr2:79999 CA->C, got: {}",
                rows_ns[0]
            );

            // (b) Full `COMPAT_OFF` (`strict_region_bounds = true`): untiled `[79_999, 100_200]` vs
            //     tiled `[1, 1_100_000]` both emit `chr2:79999 CA->C` byte-identically!
            let vcf_strict_un =
                run_core_vcf(&make_poly_cfg(&bed_poly_strict, COMPAT_OFF)).expect("strict untiled");
            let vcf_strict_ti =
                run_core_vcf(&make_poly_cfg(&bed_poly_tiled, COMPAT_OFF)).expect("strict tiled");
            assert_eq!(
                vcf_strict_un, vcf_strict_ti,
                "full COMPAT_OFF untiled [79_999, 100_200] and tiled [1, 1_100_000] must match (paired={is_paired})"
            );
            let rows_st = extract_variants(&vcf_strict_ti);
            assert_eq!(rows_st.len(), 1);
            assert!(rows_st[0].starts_with("chr2\t79999\t.\tCA\tC\t"));

            // (c) Amplicon (single-sample & paired somatic amplicon) on narrow `[100_000, 100_200]`
            //     amplicon segment (`strict_region_bounds = false` so segment FASTA initially covers
            //     only `[89_990, 110_210]`): `load_amplicon_segment_postprocess_ref` +
            //     `ensure_left_align_ref_chunks` must also roll `100,050 AA>A` to `chr2:79999 CA>C`!
            let bed_poly_amp = dir.path().join("poly_amp_100k.bed");
            std::fs::write(
                &bed_poly_amp,
                "chr2\t100029\t100085\tPOLY_AMP\t0\t+\t100039\t100075\n",
            )
            .expect("amp bed");
            let mut amp_poly_cfg = make_poly_cfg(&bed_poly_amp, compat_no_strict);
            amp_poly_cfg.amplicon = Some("10:0.95".to_string());
            amp_poly_cfg.col_seg_start = Config::default().col_seg_start;
            amp_poly_cfg.col_seg_end = Config::default().col_seg_end;
            amp_poly_cfg.column_for_chromosome = None;
            let vcf_amp = run_core_vcf(&amp_poly_cfg).expect("amplicon 20kbp repeat");
            let rows_amp = extract_variants(&vcf_amp);
            assert_eq!(
                rows_amp.len(),
                1,
                "expected 1 amplicon call, got: {rows_amp:?}"
            );
            assert!(
                rows_amp[0].starts_with("chr2\t79999\t.\tCA\tC\t"),
                "amplicon (paired={is_paired}) 20kbp repeat must left-align to chr2:79999 CA->C, got: {}",
                rows_amp[0]
            );
        }
    }

    #[test]
    fn compat_all_switches_four_law_isolation_matrix() {
        use std::time::{Duration, Instant};
        use vardictrust_core::config::{CompatProfile, COMPAT_SWITCH_COUNT};
        use vardictrust_core::types::round_half_even_compat;

        let t0 = Instant::now();
        let specs = CompatProfile::all_switches();
        assert_eq!(COMPAT_SWITCH_COUNT, 53);
        assert_eq!(specs.len(), 53);
        for (i, spec) in specs.iter().enumerate() {
            assert_eq!(spec.index, i, "switch index must match position {i}");
        }

        let dir = TempDir::new().expect("tempdir");
        let non_rep = |seed: u64, len: usize| -> Vec<u8> {
            let mut out = lcg_ref_bytes(seed, len);
            for idx in 1..len {
                if out[idx] == out[idx - 1] {
                    out[idx] = match out[idx] {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                }
                if idx >= 2
                    && out[idx] == out[idx - 2]
                    && out[idx - 1] == out.get(idx.wrapping_sub(3)).copied().unwrap_or(0)
                {
                    out[idx] = match (out[idx - 1], out[idx]) {
                        (b'A', b'C') => b'G',
                        (b'C', b'G') => b'T',
                        (b'G', b'T') => b'A',
                        _ => b'C',
                    };
                }
            }
            out
        };
        let flip_nt = |b: u8| -> u8 {
            match b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            }
        };

        // Universal VCFv4.2 & .var accounting law verifier for full `COMPAT_OFF`.
        let assert_compat_off_universal_laws =
            |sw_label: &str, cfg: &Config, var_text: &str, vcf_text: &str| {
                assert!(
                    vcf_text.contains("##VarDictRustCompat=off\n"),
                    "{sw_label}: COMPAT_OFF VCF must emit ##VarDictRustCompat=off"
                );
                assert!(
                    !vcf_text.contains("NaN") && !var_text.contains("NaN"),
                    "{sw_label}: COMPAT_OFF must never emit NaN"
                );
                let is_paired = cfg.bam.contains('|');
                let is_amp = cfg.amplicon.is_some();

                // .var accounting invariants
                let mut prev_chr = String::new();
                let mut prev_start = 0i32;
                for line in var_text.lines().filter(|l| !l.trim().is_empty()) {
                    let cols: Vec<&str> = line.split('\t').collect();
                    let start: i32 = cols[3].parse().expect("var Start");
                    assert!(
                        start >= 1,
                        "{sw_label}: COMPAT_OFF .var Start must be >= 1: {line}"
                    );
                    if !is_amp {
                        if cols[2] == prev_chr {
                            assert!(
                                start >= prev_start,
                                "{sw_label}: COMPAT_OFF .var coordinates must be non-decreasing ({prev_start} -> {start}): {line}"
                            );
                        } else {
                            prev_chr.clear();
                            prev_chr.push_str(cols[2]);
                        }
                        prev_start = start;
                    }
                    let dp: i32 = cols[7].parse().expect("var DP");
                    let vd: i32 = cols[8].parse().expect("var VD");
                    let rfwd: i32 = cols[9].parse().expect("var RefFwd");
                    let rrev: i32 = cols[10].parse().expect("var RefRev");
                    let fwd: i32 = cols[11].parse().expect("var Fwd");
                    let rev: i32 = cols[12].parse().expect("var Rev");
                    let pmean: f64 = cols[16].parse().expect("var PMean");
                    let qmean: f64 = cols[18].parse().expect("var QMean");
                    let mq: f64 = cols[20].parse().expect("var MQ");
                    assert!(
                        0 <= vd && vd <= dp,
                        "{sw_label}: .var 0 <= VD <= DP: {line}"
                    );
                    if cols[5] != cols[6] {
                        assert!(
                            rfwd + rrev + vd <= dp,
                            "{sw_label}: .var RD + VD <= DP: {line}"
                        );
                    }
                    assert_eq!(fwd + rev, vd, "{sw_label}: .var Fwd + Rev == VD: {line}");
                    assert!(
                        pmean >= 0.0 && qmean >= 0.0 && mq >= 0.0,
                        "{sw_label}: .var means >= 0: {line}"
                    );
                }

                // VCFv4.2 accounting invariants
                for line in extract_variants(vcf_text) {
                    let cols: Vec<&str> = line.split('\t').collect();
                    let pos: i32 = cols[1].parse().expect("VCF POS");
                    assert!(pos >= 1, "{sw_label}: VCF POS >= 1: {line}");
                    let ref_a = cols[3];
                    let alt_a = cols[4];
                    let qual: f64 = cols[5].parse().expect("VCF QUAL");
                    assert!(
                        qual.is_finite() && qual >= 0.0,
                        "{sw_label}: VCF QUAL must be finite and >= 0: {line}"
                    );
                    let is_sym = alt_a.starts_with('<') && alt_a.ends_with('>');
                    let is_dot = alt_a == ".";
                    if !is_sym && !is_dot {
                        assert!(
                            alt_a
                                .bytes()
                                .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N' | b',')),
                            "{sw_label}: non-symbolic ALT must contain no IUPAC ambiguity bases: {line}"
                        );
                        if !cfg.pileup {
                            assert_ne!(
                                ref_a, alt_a,
                                "{sw_label}: non-pileup COMPAT_OFF VCF must not emit REF == ALT: {line}"
                            );
                        }
                        if ref_a.len() != alt_a.len()
                            && !cfg.three_prime
                            && cfg.crispr_cutting_site.is_none()
                            && !alt_a.contains(',')
                        {
                            assert!(
                                !ref_a.is_empty() && !alt_a.is_empty(),
                                "{sw_label}: allele must be non-empty: {line}"
                            );
                            if pos > 1 {
                                assert_ne!(
                                    ref_a.as_bytes().last(),
                                    alt_a.as_bytes().last(),
                                    "{sw_label}: unequal-length allele at POS>1 must have no unstripped 3' suffix (Tan et al. 2015 parsimony): {line}"
                                );
                            }
                            if ref_a.len() > 1 && alt_a.len() > 1 {
                                assert_ne!(
                                    ref_a.as_bytes()[0],
                                    alt_a.as_bytes()[0],
                                    "{sw_label}: multi-base delins must have no unstripped 5' prefix (Tan et al. 2015 parsimony): {line}"
                                );
                            }
                        }
                    }

                    let info = cols[7];
                    let mut info_dp = None;
                    let mut info_vd = None;
                    for kv in info.split(';') {
                        if let Some((k, v)) = kv.split_once('=') {
                            match k {
                                "DP" => info_dp = Some(v.parse::<i32>().expect("INFO DP")),
                                "VD" => info_vd = Some(v.parse::<i32>().expect("INFO VD")),
                                "AF" | "HIAF" | "ADJAF" => {
                                    let f: f64 = v.parse().expect("INFO AF");
                                    assert!(
                                        (0.0..=1.0).contains(&f),
                                        "{sw_label}: INFO {k} in [0,1]: {line}"
                                    );
                                }
                                "PMEAN" | "QUAL" | "MQ" | "NM" => {
                                    let m: f64 = v.parse().expect("INFO mean");
                                    assert!(m >= 0.0, "{sw_label}: INFO {k} >= 0: {line}");
                                }
                                "SHIFT3" if !is_sym && !is_dot && ref_a.len() == alt_a.len() => {
                                    assert_eq!(
                                        v, "0",
                                        "{sw_label}: equal-length substitution must have SHIFT3=0: {line}"
                                    );
                                }
                                _ => {}
                            }
                        }
                    }
                    if let (Some(dp), Some(vd)) = (info_dp, info_vd) {
                        assert!(
                            0 <= vd && vd <= dp,
                            "{sw_label}: INFO 0 <= VD <= DP: {line}"
                        );
                    }
                    if !is_sym && !cfg.vcf_no_end_explicit {
                        assert!(
                            !info.contains(";END="),
                            "{sw_label}: non-SV COMPAT_OFF VCF must omit INFO/END: {line}"
                        );
                    }

                    let fmt_keys: Vec<&str> = cols[8].split(':').collect();
                    let sample_cols = if is_paired {
                        &cols[9..=10]
                    } else {
                        &cols[9..=9]
                    };
                    for smp in sample_cols {
                        let vals: Vec<&str> = smp.split(':').collect();
                        assert_eq!(vals.len(), fmt_keys.len(), "{sw_label}: FORMAT len: {line}");
                        let fmap: std::collections::HashMap<&str, &str> =
                            fmt_keys.iter().copied().zip(vals.iter().copied()).collect();
                        let gt = fmap["GT"];
                        assert!(
                            matches!(gt, "0/0" | "0/1" | "1/1"),
                            "{sw_label}: canonical sorted GT required, got {gt}: {line}"
                        );
                        let s_dp: i32 = fmap["DP"].parse().expect("sample DP");
                        let s_vd: i32 = fmap["VD"].parse().expect("sample VD");
                        assert!(
                            0 <= s_vd && s_vd <= s_dp,
                            "{sw_label}: sample 0 <= VD <= DP: {line}"
                        );
                        if !is_paired && !is_dot && s_vd > 0 {
                            assert_ne!(
                                gt, "0/0",
                                "{sw_label}: single-sample carrier VD>0 must not have GT=0/0: {line}"
                            );
                        }
                        let ald_parts: Vec<i32> = fmap["ALD"]
                            .split(',')
                            .map(|x| x.parse::<i32>().expect("ALD int"))
                            .collect();
                        assert_eq!(ald_parts.len(), 2);
                        assert!(
                            ald_parts[0] >= 0
                                && ald_parts[1] >= 0
                                && ald_parts[0] + ald_parts[1] == s_vd,
                            "{sw_label}: ALD[0]+ALD[1] == VD: {line}"
                        );
                        let ad_parts: Vec<i32> = fmap["AD"]
                            .split(',')
                            .map(|x| x.parse::<i32>().expect("AD int"))
                            .collect();
                        if is_dot {
                            assert_eq!(
                                ad_parts.len(),
                                1,
                                "{sw_label}: ALT=. must emit single-element AD: {line}"
                            );
                            assert!(ad_parts[0] <= s_dp, "{sw_label}: AD[0] <= DP: {line}");
                        } else {
                            assert_eq!(
                                ad_parts.len(),
                                2,
                                "{sw_label}: ALT!=. must emit 2-element AD: {line}"
                            );
                            assert_eq!(ad_parts[1], s_vd, "{sw_label}: AD[1] == VD: {line}");
                            assert!(
                                ad_parts[0] >= 0 && ad_parts[0] + s_vd <= s_dp,
                                "{sw_label}: RD + VD <= DP: {line}"
                            );
                        }
                        let s_af: f64 = fmap["AF"].parse().expect("sample AF");
                        let exp_af = if s_dp > 0 {
                            round_half_even_compat(s_vd as f64 / s_dp as f64, 4, true)
                        } else {
                            0.0
                        };
                        assert!(
                            (s_af - exp_af).abs() <= 1e-6,
                            "{sw_label}: sample AF {s_af} != round(VD/DP, 4) {exp_af}: {line}"
                        );
                    }
                }
            };

        // -----------------------------------------------------------------
        // Build compact shared micro-BAM fixtures once (< 50 ms total setup)
        // -----------------------------------------------------------------

        // Fixture A: `<dup-20>` (mlen = 80 < 100) for switches 1, 19, 26
        let dup_ref = lcg_ref_bytes(0x4242_1337_A5A5_5A5A, 400);
        let dup_fa = write_multi_contig_fasta(dir.path(), "m_dup80", &[("chr1", &dup_ref)]);
        let dup_bam = dir.path().join("m_dup80.bam");
        {
            let mut recs = Vec::new();
            for i in 0..4usize {
                let s = 185 + i * 2;
                recs.push(mk_contig_rec(
                    &format!("dr_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(105, Kind::Match)],
                    dup_ref[s - 1..s - 1 + 105].to_vec(),
                    vec![40; 105],
                    None,
                ));
            }
            for i in 0..8usize {
                let mut seq = dup_ref[229..279].to_vec();
                seq.extend_from_slice(&dup_ref[199..219]);
                recs.push(mk_contig_rec(
                    &format!("dd_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                    230,
                    &[(50, Kind::Match), (20, Kind::SoftClip)],
                    seq,
                    vec![40; 70],
                    Some((0, 200, -80)),
                ));
            }
            write_multi_contig_bam(&dup_bam, &[("chr1", dup_ref.len())], recs).expect("m_dup80");
        }

        // Fixture B: `-3` 3'-shift + out-of-bounds + empty amplicon `-p` for switches 2, 3, 4
        let mut s3_seq = lcg_ref_bytes(0x7777_8888_1234_4321, 300);
        s3_seq[109..115].copy_from_slice(b"GATACG"); // 110..=115: 2D of 111..=112 shifts 3' to 111
        s3_seq[189] = b'A'; // in-bounds SNV at 190
        s3_seq[198..204].copy_from_slice(b"GATACG"); // 199..=204: +AT at 199 shifts 3' to 202 > 200
        let s3_fa = write_multi_contig_fasta(dir.path(), "m_s3", &[("chr1", &s3_seq)]);
        let s3_bam = dir.path().join("m_s3.bam");
        let s3_amp_bed = dir.path().join("m_s3_amp.bed");
        {
            let mut recs = Vec::new();
            for i in 0..6usize {
                let s = 92 + (i % 3);
                recs.push(mk_contig_rec(
                    &format!("s3_wt1_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(45, Kind::Match)],
                    s3_seq[s - 1..s - 1 + 45].to_vec(),
                    vec![39; 45],
                    None,
                ));
            }
            for i in 0..5usize {
                let s = 92 + i;
                let left = 110 - s + 1;
                let right = 25usize;
                let mut seq = s3_seq[s - 1..110].to_vec();
                seq.extend_from_slice(&s3_seq[112..112 + right]);
                recs.push(mk_contig_rec(
                    &format!("s3_d111_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[
                        (left, Kind::Match),
                        (2, Kind::Deletion),
                        (right, Kind::Match),
                    ],
                    seq,
                    vec![39; left + right],
                    None,
                ));
            }
            for i in 0..6usize {
                let s = 175 + (i % 3);
                let mut seq = s3_seq[s - 1..s - 1 + 45].to_vec();
                if i < 4 {
                    seq[190 - s] = b'G';
                }
                recs.push(mk_contig_rec(
                    &format!("s3_snv190_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(45, Kind::Match)],
                    seq,
                    vec![39; 45],
                    None,
                ));
            }
            for i in 0..5usize {
                let s = 180 + i;
                let left = 199 - s + 1;
                let right = 22usize;
                let mut seq = s3_seq[s - 1..199].to_vec();
                seq.extend_from_slice(b"AT");
                seq.extend_from_slice(&s3_seq[199..199 + right]);
                recs.push(mk_contig_rec(
                    &format!("s3_i199_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[
                        (left, Kind::Match),
                        (2, Kind::Insertion),
                        (right, Kind::Match),
                    ],
                    seq,
                    vec![39; left + 2 + right],
                    None,
                ));
            }
            write_multi_contig_bam(&s3_bam, &[("chr1", s3_seq.len())], recs).expect("m_s3");
            fs::write(
                &s3_amp_bed,
                "chr1\t174\t220\tAMP_COV\t0\t+\t180\t200\nchr1\t259\t270\tAMP_EMPTY\t0\t+\t259\t270\n",
            )
            .expect("m_s3_amp.bed");
        }

        // Fixture C: `live_duprate` (`-t`, 3/8 = 0.38) for switch 5
        let dr_seq = lcg_ref_bytes(0x3141_5926_5358_9793, 280);
        let dr_fa = write_multi_contig_fasta(dir.path(), "m_dr", &[("chr1", &dr_seq)]);
        let dr_bam = dir.path().join("m_dr.bam");
        {
            let alt = flip_nt(dr_seq[94]);
            let mk_dr = |name: &str, s: usize, v: bool| {
                let mut seq = dr_seq[s - 1..s - 1 + 45].to_vec();
                if v && (s..s + 45).contains(&95) {
                    seq[95 - s] = alt;
                }
                mk_contig_rec(
                    name,
                    0,
                    Flags::empty(),
                    s,
                    &[(45, Kind::Match)],
                    seq,
                    vec![40; 45],
                    None,
                )
            };
            write_multi_contig_bam(
                &dr_bam,
                &[("chr1", dr_seq.len())],
                vec![
                    mk_dr("d0", 70, true),
                    mk_dr("d1", 70, true),
                    mk_dr("d2", 70, true),
                    mk_dr("d3", 72, true),
                    mk_dr("d4", 74, true),
                    mk_dr("d5", 76, false),
                    mk_dr("d6", 210, false),
                    mk_dr("d7", 210, false),
                ],
            )
            .expect("m_dr");
        }

        // Fixture D: Mixed sex/mito contigs (`X`, `chrX`, `Y`, `chrY`, `MT`, `chrM`) for switch 6
        let sex_names = ["chrM", "MT", "chrY", "Y", "chrX", "X"];
        let sex_seq = lcg_ref_bytes(0x2468_ACE0_1357_9BDF, 180);
        let sex_fa = write_multi_contig_fasta(
            dir.path(),
            "m_sex",
            &sex_names
                .iter()
                .map(|&n| (n, sex_seq.as_slice()))
                .collect::<Vec<_>>(),
        );
        let sex_bam = dir.path().join("m_sex.bam");
        let sex_bed = dir.path().join("m_sex.bed");
        {
            let alt = flip_nt(sex_seq[99]);
            let mut recs = Vec::new();
            for (cid, &cname) in sex_names.iter().enumerate() {
                for i in 0..4usize {
                    let s = 80 + i * 2;
                    let mut seq = sex_seq[s - 1..s - 1 + 45].to_vec();
                    seq[100 - s] = alt;
                    recs.push(mk_contig_rec(
                        &format!("{cname}_{i}"),
                        cid,
                        if i % 2 == 1 {
                            Flags::REVERSE_COMPLEMENTED
                        } else {
                            Flags::empty()
                        },
                        s,
                        &[(45, Kind::Match)],
                        seq,
                        vec![40; 45],
                        None,
                    ));
                }
            }
            write_multi_contig_bam(
                &sex_bam,
                &sex_names.iter().map(|&n| (n, 180)).collect::<Vec<_>>(),
                recs,
            )
            .expect("m_sex");
            let bed_txt: String = sex_names
                .iter()
                .map(|n| format!("{n}\t49\t150\tG_{n}\n"))
                .collect();
            fs::write(&sex_bed, bed_txt).expect("m_sex.bed");
        }

        // Fixture E: PR #402 homopolymer multi-indel read for switch 7
        let pr402_seq = b"AATCCTCTGTTTGGAAACCAGCCCGATTCAAGGAGGGTTCTGATGCACTGCGGTGAATTTTTGGCAATGAGCGGGCCAGCAGCTCAATAGAGGCGAGAATCTACAAAAAAAAAAAAAAAAAAAAGAAAAAAGAAAAAAAAAG";
        let pr402_qual_ascii = b"BBFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=74??44444444FFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        let pr402_ref = b"AATCCTCTGTTTGGAAACCAGCCCGATTCAAGGAGGGTTCTGATGCACTGCGGTGAATTTTTGGCAATGAGCGGGCCAGCAGCTCAATAGAGGCGAGAATCTACAAAAAAAAAAAGAAAAAAAAAAGAAAAAAAAAGAAAAAAGAAAAAAAAAGAAAGAAAGAAAAAGAAAAAACAGAAAGAAGAATGAAAATCTGGGTG";
        let pr402_fa = write_multi_contig_fasta(dir.path(), "m_pr402", &[("chr1", pr402_ref)]);
        let pr402_bam = dir.path().join("m_pr402.bam");
        {
            let ops = [
                (104, Kind::Match),
                (1, Kind::Insertion),
                (2, Kind::Match),
                (2, Kind::Deletion),
                (1, Kind::Match),
                (1, Kind::Deletion),
                (5, Kind::Match),
                (1, Kind::Deletion),
                (2, Kind::Match),
                (9, Kind::Deletion),
                (27, Kind::Match),
            ];
            let phred: Vec<u8> = pr402_qual_ascii.iter().map(|&q| q - 33).collect();
            write_multi_contig_bam(
                &pr402_bam,
                &[("chr1", pr402_ref.len())],
                vec![mk_contig_rec(
                    "pr402_1",
                    0,
                    Flags::empty(),
                    1,
                    &ops,
                    pr402_seq.to_vec(),
                    phred,
                    None,
                )],
            )
            .expect("m_pr402");
        }

        // Fixture F: `--eqx` (`=`/`X`) CIGAR read length with `-M 100` for switch 8
        let eqx_seq = non_rep(0xE0E0_8888_1111_2222, 260);
        let eqx_fa = write_multi_contig_fasta(dir.path(), "m_eqx", &[("chr1", &eqx_seq)]);
        let eqx_bam = dir.path().join("m_eqx.bam");
        {
            let alt = flip_nt(eqx_seq[129]);
            let mut recs = Vec::new();
            for i in 0..12usize {
                let s = 60 + (i % 4);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = eqx_seq[s - 1..s - 1 + 150].to_vec();
                let ops: Vec<(usize, Kind)> = if i < 6 {
                    let off = 130 - s;
                    seq[off] = alt;
                    vec![
                        (off, Kind::SequenceMatch),
                        (1, Kind::SequenceMismatch),
                        (149 - off, Kind::SequenceMatch),
                    ]
                } else {
                    vec![(150, Kind::SequenceMatch)]
                };
                recs.push(mk_contig_rec(
                    &format!("eqx_{i}"),
                    0,
                    flags,
                    s,
                    &ops,
                    seq,
                    vec![39; 150],
                    None,
                ));
            }
            write_multi_contig_bam(&eqx_bam, &[("chr1", eqx_seq.len())], recs).expect("m_eqx");
        }

        // Fixture G: Discordant-only `<DUP>` (`SPLITREAD=0;SPANPAIR=8`, mlen=250) for switch 9
        let ub5_seq = lcg_ref_bytes(0x0B05_D15C_5678_9ABC, 650);
        let ub5_fa = write_multi_contig_fasta(dir.path(), "m_ub5", &[("chr1", &ub5_seq)]);
        let ub5_bam = dir.path().join("m_ub5.bam");
        {
            let mut recs = Vec::new();
            for i in 0..6usize {
                let s = 185 + i * 2;
                recs.push(mk_contig_rec(
                    &format!("ub5_wt_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(70, Kind::Match)],
                    ub5_seq[s - 1..s - 1 + 70].to_vec(),
                    vec![40; 70],
                    None,
                ));
            }
            for i in 0..8usize {
                recs.push(mk_contig_rec(
                    &format!("ub5_d_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                    450,
                    &[(50, Kind::Match)],
                    ub5_seq[449..499].to_vec(),
                    vec![40; 50],
                    Some((0, 200, -250)),
                ));
            }
            write_multi_contig_bam(&ub5_bam, &[("chr1", ub5_seq.len())], recs).expect("m_ub5");
        }

        // Fixture H: UB-6 `mark_dup_sv_inclusive_end` (`8-8-1` vs `8-8-2`) for switch 10
        let mut ub6_seq = lcg_ref_bytes(0x0B06_BEEF_CAFE_1234, 700);
        ub6_seq[198] = b'G';
        ub6_seq[498] = b'A';
        ub6_seq[199..219].copy_from_slice(b"TTCGAAGGTTCCAAGGTTCC");
        let ub6_fa = write_multi_contig_fasta(dir.path(), "m_ub6", &[("chr1", &ub6_seq)]);
        let ub6_bam = dir.path().join("m_ub6.bam");
        {
            let mut recs = Vec::new();
            for i in 0..4usize {
                let s = 165 + i * 2;
                recs.push(mk_contig_rec(
                    &format!("u6_w_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(150, Kind::Match)],
                    ub6_seq[s - 1..s - 1 + 150].to_vec(),
                    vec![40; 150],
                    None,
                ));
            }
            for i in 0..8usize {
                let mut seq = ub6_seq[449..499].to_vec();
                seq.extend_from_slice(b"TTCGAAGGTTCCAAGGTTCC");
                recs.push(mk_contig_rec(
                    &format!("u6_f_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                    450,
                    &[(50, Kind::Match), (20, Kind::SoftClip)],
                    seq,
                    vec![40; 70],
                    Some((0, 200, -300)),
                ));
            }
            for i in 0..4usize {
                recs.push(mk_contig_rec(
                    &format!("u6_r_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
                    560,
                    &[(50, Kind::Match)],
                    ub6_seq[559..609].to_vec(),
                    vec![40; 50],
                    Some((0, 499, 110)),
                ));
            }
            write_multi_contig_bam(&ub6_bam, &[("chr1", ub6_seq.len())], recs).expect("m_ub6");
        }

        // Fixture I: `sv_lazy_mate_pileup` (unmatched `svfinv3` FF cluster with `mstart=10 < loaded 50` under `region="chr1:100-350"`, `max_region_len=50`:
        // eager `find_inv_sub` mate pileup `[1..260]` double-piles `pos=180` from `DP=10;VD=4` to `DP=20;VD=8` when disabled!) for switch 11
        let mut inv11_seq = non_rep(0xD15C_1470_0120_BEEF, 500);
        inv11_seq[179] = b'A';
        let inv11_fa = write_multi_contig_fasta(dir.path(), "m_inv11", &[("chr1", &inv11_seq)]);
        let inv11_bam = dir.path().join("m_inv11.bam");
        {
            let mut recs = Vec::new();
            for k in 0..10usize {
                let s = 155 + (k % 4);
                let mut seq = inv11_seq[s - 1..s - 1 + 50].to_vec();
                if k < 4 {
                    seq[180 - s] = b'G';
                }
                recs.push(mk_contig_rec(
                    &format!("i11_snv_{k}"),
                    0,
                    if k % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(50, Kind::Match)],
                    seq,
                    vec![39; 50],
                    None,
                ));
            }
            for k in 0..6usize {
                let s = 260 + (k % 3);
                recs.push(mk_contig_rec(
                    &format!("i11_ff3_{k}"),
                    0,
                    Flags::SEGMENTED,
                    s,
                    &[(50, Kind::Match)],
                    inv11_seq[s - 1..s - 1 + 50].to_vec(),
                    vec![40; 50],
                    Some((0, 10, -250)),
                ));
            }
            write_multi_contig_bam(&inv11_bam, &[("chr1", inv11_seq.len())], recs)
                .expect("m_inv11");
        }

        // Fixture J: `exact_binary_half_even` (`1 / 20_000 == 5e-5` with compact 11M reads) for switch 12
        let mut tie_seq = non_rep(0x5E05_0001_2000_0000, 120);
        tie_seq[89] = b'A';
        let tie_fa = write_multi_contig_fasta(dir.path(), "m_tie", &[("chr1", &tie_seq)]);
        let tie_bam = dir.path().join("m_tie.bam");
        {
            let mut recs = Vec::with_capacity(20_000);
            let mut vseq = tie_seq[84..95].to_vec(); // start=85, len=11 -> pos 90 is offset 5 (>=5 bp from both ends!)
            vseq[5] = b'G';
            recs.push(mk_contig_rec(
                "tv",
                0,
                Flags::empty(),
                85,
                &[(11, Kind::Match)],
                vseq,
                vec![40; 11],
                None,
            ));
            let wt1 = tie_seq[83..94].to_vec();
            let wt2 = tie_seq[84..95].to_vec();
            for i in 0..19_999usize {
                let (s, seq) = if i % 2 == 0 {
                    (84, wt1.clone())
                } else {
                    (85, wt2.clone())
                };
                recs.push(mk_contig_rec(
                    "tw",
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(11, Kind::Match)],
                    seq,
                    vec![40; 11],
                    None,
                ));
            }
            write_multi_contig_bam(&tie_bam, &[("chr1", tie_seq.len())], recs).expect("m_tie");
        }

        // Fixture K: `reconcile_vd_dp` (#92 `VD=10 > raw DP=6, RD=2`) for switch 13
        let mut rec13_ref = lcg_ref_bytes(0x9238_6400_CAFE_BABE, 500);
        rec13_ref[198..200].copy_from_slice(b"AC");
        rec13_ref[398..400].copy_from_slice(b"GT");
        let rec13_fa = write_multi_contig_fasta(dir.path(), "m_rec13", &[("chr1", &rec13_ref)]);
        let rec13_bam = dir.path().join("m_rec13.bam");
        {
            let mut recs = Vec::new();
            for i in 0..2usize {
                let s = 360 + i * 2;
                recs.push(mk_contig_rec(
                    &format!("r13_w_{i}"),
                    0,
                    if i == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(80, Kind::Match)],
                    rec13_ref[s - 1..s - 1 + 80].to_vec(),
                    vec![38; 80],
                    None,
                ));
            }
            for i in 0..2usize {
                let mut fseq = rec13_ref[339..399].to_vec();
                fseq.extend_from_slice(&rec13_ref[199..219]);
                recs.push(mk_contig_rec(
                    &format!("r13_fs_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                    340,
                    &[(60, Kind::Match), (20, Kind::SoftClip)],
                    fseq,
                    vec![38; 80],
                    Some((0, 200, -200)),
                ));
            }
            for i in 0..8usize {
                let mut rseq = rec13_ref[379..399].to_vec();
                rseq.extend_from_slice(&rec13_ref[199..259]);
                recs.push(mk_contig_rec(
                    &format!("r13_rs_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
                    200,
                    &[(20, Kind::SoftClip), (60, Kind::Match)],
                    rseq,
                    vec![38; 80],
                    Some((0, 330, 200)),
                ));
                recs.push(mk_contig_rec(
                    &format!("r13_fd_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                    330,
                    &[(60, Kind::Match)],
                    rec13_ref[329..389].to_vec(),
                    vec![38; 60],
                    Some((0, 200, -200)),
                ));
            }
            write_multi_contig_bam(&rec13_bam, &[("chr1", rec13_ref.len())], recs)
                .expect("m_rec13");
        }

        // Fixture L: `coordinate_sorted_vars` (`[512, 260, 152, 511]`) + `AF=0.50` (`1/0` GT) for switches 14 & 31
        let mut sort_ref = non_rep(0x2820_0034_BEEF_CAFE, 620);
        for &p in &[152usize, 260, 511, 512] {
            sort_ref[p - 1] = b'A';
        }
        let sort_fa = write_multi_contig_fasta(dir.path(), "m_sort", &[("chr1", &sort_ref)]);
        let sort_bam = dir.path().join("m_sort.bam");
        {
            let mut recs = Vec::new();
            for &(locus, alt_b, alt_cnt) in &[(152usize, b'G', 6usize), (260usize, b'C', 8usize)] {
                for i in 0..20usize {
                    let s = locus - 25 + (i % 5);
                    let mut seq = sort_ref[s - 1..s - 1 + 60].to_vec();
                    if i < alt_cnt {
                        seq[locus - s] = alt_b;
                    }
                    recs.push(mk_contig_rec(
                        &format!("ms_{locus}_{i}"),
                        0,
                        if i % 2 == 1 {
                            Flags::REVERSE_COMPLEMENTED
                        } else {
                            Flags::empty()
                        },
                        s,
                        &[(60, Kind::Match)],
                        seq,
                        vec![38; 60],
                        None,
                    ));
                }
            }
            for i in 0..20usize {
                let s = 486 + (i % 5);
                let mut seq = sort_ref[s - 1..s - 1 + 60].to_vec();
                if i < 5 {
                    seq[511 - s] = b'T';
                } else if (6..16).contains(&i) {
                    seq[512 - s] = b'G'; // AF = 10/20 = 0.50 -> GT=1/0 in legacy!
                }
                recs.push(mk_contig_rec(
                    &format!("ms_511_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(60, Kind::Match)],
                    seq,
                    vec![38; 60],
                    None,
                ));
            }
            write_multi_contig_bam(&sort_bam, &[("chr1", sort_ref.len())], recs).expect("m_sort");
        }

        // Fixture M: `exact_35_overlap` (`rem5=25 < rem3=35` 2-mismatch 35bp insertion) for switch 15
        let ins35_ref: Vec<u8> = (0..700)
            .map(|i| if i % 2 == 0 { b'T' } else { b'C' })
            .collect();
        let ins35_fa = write_multi_contig_fasta(dir.path(), "m_ins35", &[("chr1", &ins35_ref)]);
        let ins35_bam = dir.path().join("m_ins35.bam");
        {
            let motif: Vec<u8> = (0..60)
                .map(|k| b"ACGT"[(k * 7 + (k / 4) * 3 + (k / 16)) % 4])
                .collect();
            let mut s3_rev_35 = motif[..35].to_vec();
            s3_rev_35[34] = b'G';
            let s3_35: Vec<u8> = s3_rev_35.iter().copied().rev().collect();
            let mut s5_25 = motif[..25].to_vec();
            s5_25[6] = flip_nt(s5_25[6]);
            s5_25[16] = flip_nt(s5_25[16]);
            let s5_bytes: Vec<u8> = s5_25.iter().copied().rev().collect();
            let mut recs = Vec::new();
            for i in 0..8usize {
                let mut seq3 = ins35_ref[449..499].to_vec();
                seq3.extend_from_slice(&s3_35);
                recs.push(mk_contig_rec(
                    &format!("i35_3_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    450,
                    &[(50, Kind::Match), (35, Kind::SoftClip)],
                    seq3,
                    vec![38; 85],
                    None,
                ));
                let mut seq5 = s5_bytes.clone();
                seq5.extend_from_slice(&ins35_ref[499..549]);
                recs.push(mk_contig_rec(
                    &format!("i35_5_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    500,
                    &[(25, Kind::SoftClip), (50, Kind::Match)],
                    seq5,
                    vec![38; 75],
                    None,
                ));
            }
            for i in 0..4usize {
                let s = 470 + i * 2;
                recs.push(mk_contig_rec(
                    &format!("i35_w_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(70, Kind::Match)],
                    ins35_ref[s - 1..s - 1 + 70].to_vec(),
                    vec![38; 70],
                    None,
                ));
            }
            write_multi_contig_bam(&ins35_bam, &[("chr1", ins35_ref.len())], recs)
                .expect("m_ins35");
        }

        // Fixture N: `exact_cigar_dlen_match` (`5D` vs downstream `15D`) for switch 16
        let mut dlen_ref = non_rep(0xD15D_0005_1234_5678, 420);
        dlen_ref[259] = b'A';
        dlen_ref[260] = b'C';
        dlen_ref[264] = b'G';
        dlen_ref[265] = b'T';
        dlen_ref[309] = b'A';
        dlen_ref[310] = b'C';
        dlen_ref[324] = b'G';
        dlen_ref[325] = b'T';
        let dlen_fa = write_multi_contig_fasta(dir.path(), "m_dlen", &[("chr1", &dlen_ref)]);
        let dlen_bam = dir.path().join("m_dlen.bam");
        {
            let mut recs = Vec::new();
            for i in 0..7usize {
                let s = 200 + (i % 4);
                let left = 260 - s + 1;
                let right = 150 - left;
                let mut seq = dlen_ref[s - 1..260].to_vec();
                seq.extend_from_slice(&dlen_ref[265..265 + right]);
                recs.push(mk_contig_rec(
                    &format!("dl5_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[
                        (left, Kind::Match),
                        (5, Kind::Deletion),
                        (right, Kind::Match),
                    ],
                    seq,
                    vec![38; 150],
                    None,
                ));
            }
            for i in 0..3usize {
                let mut seq = dlen_ref[200..310].to_vec();
                seq.extend_from_slice(&dlen_ref[325..365]);
                recs.push(mk_contig_rec(
                    &format!("dl15_{i}"),
                    0,
                    if i == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    201,
                    &[(110, Kind::Match), (15, Kind::Deletion), (40, Kind::Match)],
                    seq,
                    vec![38; 150],
                    None,
                ));
            }
            write_multi_contig_bam(&dlen_bam, &[("chr1", dlen_ref.len())], recs).expect("m_dlen");
        }

        // Fixture O: `somatic_continue_after_bad_var` (bad Q12 'G' ahead of good Q38 'T') for switch 17
        let mut s17_ref = non_rep(0x5017_0018_ABCD_EF01, 240);
        s17_ref[119] = b'A';
        let s17_fa = write_multi_contig_fasta(dir.path(), "m_s17", &[("chr1", &s17_ref)]);
        let s17_t = dir.path().join("m_s17_t.bam");
        let s17_n = dir.path().join("m_s17_n.bam");
        {
            let mut trecs = Vec::new();
            let mut nrecs = Vec::new();
            for i in 0..20usize {
                let s = 95 + (i % 5);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let wt = s17_ref[s - 1..s - 1 + 50].to_vec();
                nrecs.push(mk_contig_rec(
                    &format!("s17_n_{i}"),
                    0,
                    flags,
                    s,
                    &[(50, Kind::Match)],
                    wt.clone(),
                    vec![38; 50],
                    None,
                ));
                if i < 6 {
                    // start=117 -> 120 is 4th base (pmean=4.0 < read_pos=5.0, >=3bp from end so modify_cigar keeps it;
                    // Phred=35 >= 22.5 so CigarParser piles VD=6 ahead of 'T' VD=5, then fails is_good_var!)
                    let mut gseq = s17_ref[116..166].to_vec();
                    gseq[3] = b'G';
                    trecs.push(mk_contig_rec(
                        &format!("s17_tg_{i}"),
                        0,
                        Flags::empty(),
                        117,
                        &[(50, Kind::Match)],
                        gseq,
                        vec![35; 50],
                        None,
                    ));
                } else if i < 11 {
                    let mut tseq = wt;
                    tseq[120 - s] = b'T'; // passes is_good_var (VD=5, PMEAN>=20, Q=38)
                    trecs.push(mk_contig_rec(
                        &format!("s17_tt_{i}"),
                        0,
                        flags,
                        s,
                        &[(50, Kind::Match)],
                        tseq,
                        vec![38; 50],
                        None,
                    ));
                } else {
                    trecs.push(mk_contig_rec(
                        &format!("s17_tw_{i}"),
                        0,
                        flags,
                        s,
                        &[(50, Kind::Match)],
                        wt,
                        vec![38; 50],
                        None,
                    ));
                }
            }
            write_multi_contig_bam(&s17_t, &[("chr1", s17_ref.len())], trecs).expect("m_s17_t");
            write_multi_contig_bam(&s17_n, &[("chr1", s17_ref.len())], nrecs).expect("m_s17_n");
        }

        // Fixture P: `adaptor_all_consensus_dirs` (TruSeq 3' chimera + true MNP) for switch 18
        let truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
        let motif18 = b"ACGTACGTAGCTAGCTTGCAACGTTAGCATGC";
        let mut ad_seq: Vec<u8> = (0..320).map(|i| motif18[i % motif18.len()]).collect();
        ad_seq[174..177].copy_from_slice(b"CCC");
        let ad_fa = write_multi_contig_fasta(dir.path(), "m_ad18", &[("chr1", &ad_seq)]);
        let ad_bam = dir.path().join("m_ad18.bam");
        {
            let mut recs = Vec::new();
            for idx in 0..24usize {
                let s = 140 + (idx % 4);
                let flags = if idx % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                if idx < 8 {
                    let mut seq = ad_seq[s - 1..174].to_vec();
                    seq.extend_from_slice(&truseq.as_bytes()[..20]);
                    seq.extend_from_slice(&ad_seq[174..189]);
                    let m_len = 175 - s;
                    let s_len = seq.len() - m_len;
                    recs.push(mk_contig_rec(
                        &format!("ad_c_{idx}"),
                        0,
                        flags,
                        s,
                        &[(m_len, Kind::Match), (s_len, Kind::SoftClip)],
                        seq,
                        vec![38; m_len + s_len],
                        None,
                    ));
                } else if idx < 16 {
                    let mut seq = ad_seq[s - 1..s - 1 + 60].to_vec();
                    seq[175 - s] = b'T';
                    seq[176 - s] = b'T';
                    recs.push(mk_contig_rec(
                        &format!("ad_m_{idx}"),
                        0,
                        flags,
                        s,
                        &[(60, Kind::Match)],
                        seq,
                        vec![38; 60],
                        None,
                    ));
                } else {
                    recs.push(mk_contig_rec(
                        &format!("ad_w_{idx}"),
                        0,
                        flags,
                        s,
                        &[(60, Kind::Match)],
                        ad_seq[s - 1..s - 1 + 60].to_vec(),
                        vec![38; 60],
                        None,
                    ));
                }
            }
            write_multi_contig_bam(&ad_bam, &[("chr1", ad_seq.len())], recs).expect("m_ad18");
        }

        // Fixture Q: `paired_somatic_amplicon` for switch 20
        let mut spe_seq = non_rep(0x5BE0_2121_0378_0303, 300);
        spe_seq[129] = b'C';
        let spe_fa = write_multi_contig_fasta(dir.path(), "m_spe", &[("chr1", &spe_seq)]);
        let spe_t = dir.path().join("m_spe_t.bam");
        let spe_n = dir.path().join("m_spe_n.bam");
        let spe_bed = dir.path().join("m_spe.bed");
        {
            let mut trecs = Vec::new();
            let mut nrecs = Vec::new();
            for idx in 0..12usize {
                let mut st = spe_seq[89..179].to_vec();
                let sn = st.clone();
                if idx < 6 {
                    st[130 - 90] = b'T';
                }
                let flags = if idx % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                trecs.push(mk_contig_rec(
                    &format!("sp_t_{idx}"),
                    0,
                    flags,
                    90,
                    &[(90, Kind::Match)],
                    st,
                    vec![38; 90],
                    None,
                ));
                nrecs.push(mk_contig_rec(
                    &format!("sp_n_{idx}"),
                    0,
                    flags,
                    90,
                    &[(90, Kind::Match)],
                    sn,
                    vec![38; 90],
                    None,
                ));
            }
            write_multi_contig_bam(&spe_t, &[("chr1", spe_seq.len())], trecs).expect("m_spe_t");
            write_multi_contig_bam(&spe_n, &[("chr1", spe_seq.len())], nrecs).expect("m_spe_n");
            fs::write(&spe_bed, "chr1\t89\t180\tAMP1\t0\t+\t99\t170\n").expect("m_spe.bed");
        }

        // Fixture R: `cigar_strip_outer_hard_clips` (`12H90M3D15M3I20H`) for switch 21
        let hc_ref = non_rep(0x3410_0103_ABCD_9999, 300);
        let hc_fa = write_multi_contig_fasta(dir.path(), "m_hc21", &[("chr1", &hc_ref)]);
        let hc_bam = dir.path().join("m_hc21.bam");
        {
            let mut recs = Vec::new();
            for i in 0..6usize {
                let s = 80 + (i % 3);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                recs.push(mk_contig_rec(
                    &format!("hc_w_{i}"),
                    0,
                    flags,
                    s,
                    &[
                        (12, Kind::HardClip),
                        (120, Kind::Match),
                        (20, Kind::HardClip),
                    ],
                    hc_ref[s - 1..s - 1 + 120].to_vec(),
                    vec![38; 120],
                    None,
                ));
                let mut vseq = hc_ref[84..174].to_vec();
                vseq.extend_from_slice(&hc_ref[177..192]);
                vseq.extend_from_slice(b"ACG");
                recs.push(mk_contig_rec(
                    &format!("hc_v_{i}"),
                    0,
                    flags,
                    85,
                    &[
                        (12, Kind::HardClip),
                        (90, Kind::Match),
                        (3, Kind::Deletion),
                        (15, Kind::Match),
                        (3, Kind::Insertion),
                        (20, Kind::HardClip),
                    ],
                    vseq,
                    vec![39; 108],
                    None,
                ));
            }
            write_multi_contig_bam(&hc_bam, &[("chr1", hc_ref.len())], recs).expect("m_hc21");
        }

        // Fixture S: `nonnegative_subtracted_means` (`bcbio/bcbio-nextgen#1704` paired `combine_analysis`, switch 22)
        //            & `strict_vcf_ad_number_r` (`-p` wild-type `ALT=.`, switch 29)
        let mut sub_ref = non_rep(0x1704_2229_BEEF_CAFE, 240);
        sub_ref[100] = b'G'; // 101 anchor
        sub_ref[101] = b'C'; // 102 first deleted base
        sub_ref[112] = b'A'; // 113 last deleted base != 'G'
        sub_ref[113] = b'T'; // 114 != 'C' (keeps 12D pinned at 101)
        let sub_fa = write_multi_contig_fasta(dir.path(), "m_sub22", &[("chr1", &sub_ref)]);
        let sub22_t = dir.path().join("m_sub22_t.bam");
        let sub22_n = dir.path().join("m_sub22_n.bam");
        {
            let mut trecs = Vec::new();
            let mut nrecs = Vec::new();
            for i in 0..30usize {
                let s = 60 + (i % 4);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let wt = mk_contig_rec(
                    &format!("sb_w_{i}"),
                    0,
                    flags,
                    s,
                    &[(85, Kind::Match)],
                    sub_ref[s - 1..s - 1 + 85].to_vec(),
                    vec![38; 85],
                    None,
                );
                if i < 15 {
                    trecs.push(wt.clone());
                }
                nrecs.push(wt);
            }
            // Tumor: 4 `12D` reads (`base_pc = 4 < min_reads(3) + 3 = 6` so somatic gate calls `combine_analysis`!):
            //   3 reads @ MQ=61 + 1 read @ MQ=60 -> sum_mq=243, 243/4 = 60.75 -> HALF_EVEN 60.8 (60.8*4 = 243.2).
            for i in 0..4usize {
                let s = 66 + i;
                let pre = 102 - s;
                let post = 35usize;
                let mut seq = sub_ref[s - 1..101].to_vec();
                seq.extend_from_slice(&sub_ref[113..113 + post]);
                let mq_v = if i < 3 { 61u8 } else { 60u8 };
                let mut r = mk_contig_rec(
                    &format!("sb_td_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[
                        (pre, Kind::Match),
                        (12, Kind::Deletion),
                        (post, Kind::Match),
                    ],
                    seq,
                    vec![38u8; pre + post],
                    None,
                );
                *r.mapping_quality_mut() =
                    noodles::sam::alignment::record::MappingQuality::new(mq_v);
                trecs.push(r);
            }
            // Normal: 2 `12S 50M` @ p=114 + 1 `42M 12S` ending @ 101 (all MQ=0, min_reads=3):
            // - Alone in Normal: cnt=2 < 3 and cnt=1 < 3 -> skipped -> v2 is None -> triggers `combine_analysis`!
            // - Combined Tumor+Normal: existing 102:"-12" rescues all 3 clips -> comb_pc=7 (pcv=3 >= 3):
            //   mq = 243/7 = 34.714 -> 34.7 (34.7*7 = 242.9 < 243.2 -> var2.mean_mapping_quality = -0.1!).
            let mut sc5_seq = sub_ref[89..101].to_vec(); // 12S matching 90..=101 -> bp=102, dellen=12
            sc5_seq.extend_from_slice(&sub_ref[113..163]); // 50M matching 114..=163
            let mut sc3_seq = sub_ref[59..101].to_vec(); // 42M matching 60..=101 (sc3p=102)
            sc3_seq.extend_from_slice(&sub_ref[113..125]); // 12S matching 114..=125 -> dellen=12
            for (qname, fl, pos, ops, seq_v) in [
                (
                    "sb_nsc5_0",
                    Flags::empty(),
                    114usize,
                    [(12usize, Kind::SoftClip), (50usize, Kind::Match)],
                    sc5_seq.clone(),
                ),
                (
                    "sb_nsc5_1",
                    Flags::REVERSE_COMPLEMENTED,
                    114usize,
                    [(12usize, Kind::SoftClip), (50usize, Kind::Match)],
                    sc5_seq,
                ),
                (
                    "sb_nsc3_0",
                    Flags::empty(),
                    60usize,
                    [(42usize, Kind::Match), (12usize, Kind::SoftClip)],
                    sc3_seq,
                ),
            ] {
                let qlen = seq_v.len();
                let mut r = mk_contig_rec(qname, 0, fl, pos, &ops, seq_v, vec![38u8; qlen], None);
                *r.mapping_quality_mut() = noodles::sam::alignment::record::MappingQuality::new(0);
                nrecs.push(r);
            }
            trecs.sort_by_key(|r| r.alignment_start().unwrap().get());
            nrecs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&sub22_t, &[("chr1", sub_ref.len())], trecs).expect("m_sub22_t");
            write_multi_contig_bam(&sub22_n, &[("chr1", sub_ref.len())], nrecs).expect("m_sub22_n");
        }

        // Fixture T: `reconcile_strand_and_hq_sums` (`find_del_disc` stale `fwd`/`hicnt` on `-602`) for switch 23
        let sv23_ref = non_rep(0x0316_2323_DEAD_BEEF, 950);
        let sv23_fa = write_multi_contig_fasta(dir.path(), "m_sv23", &[("chr1", &sv23_ref)]);
        let sv23_bam = dir.path().join("m_sv23.bam");
        {
            let mut recs = Vec::new();
            for i in 0..8usize {
                let s = 170 + (i % 4);
                recs.push(mk_contig_rec(
                    &format!("s23_w_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(60, Kind::Match)],
                    sv23_ref[s - 1..s - 1 + 60].to_vec(),
                    vec![39; 60],
                    None,
                ));
            }
            for i in 0..7usize {
                recs.push(mk_contig_rec(
                    &format!("s23_fd_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED,
                    137,
                    &[(60, Kind::Match)],
                    sv23_ref[136..196].to_vec(),
                    vec![39; 60],
                    Some((0, 805, 728)),
                ));
                recs.push(mk_contig_rec(
                    &format!("s23_rd_{i}"),
                    0,
                    Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
                    805,
                    &[(60, Kind::Match)],
                    sv23_ref[804..864].to_vec(),
                    vec![39; 60],
                    Some((0, 137, -728)),
                ));
            }
            for i in 0..2usize {
                let mut seq = sv23_ref[168..199].to_vec(); // 31M (169..=199), 601D (200..=800 -> "T/-601" at 200!), 29M
                seq.extend_from_slice(&sv23_ref[800..829]);
                recs.push(mk_contig_rec(
                    &format!("s23_c_{i}"),
                    0,
                    Flags::empty(),
                    169,
                    &[(31, Kind::Match), (601, Kind::Deletion), (29, Kind::Match)],
                    seq,
                    vec![39; 60],
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&sv23_bam, &[("chr1", sv23_ref.len())], recs).expect("m_sv23");
        }

        // Fixture U: `sanitize_iupac_alt_alleles` (`ALT=R`, switch 25),
        //            `recompute_vartype_after_adj_complex` (`2D2I -> SNV`, switch 28),
        //            `strict_vcf_ad_number_r` (FASTA `REF=R` reduced to `A` == `ALT=A` with `VD=6 > 0` under `-p`, switch 29)
        let mut mix_ref = non_rep(0x2425_2800_1234_5678, 280);
        mix_ref[159] = b'R'; // 160 FASTA IUPAC 'R' -> reduced REF="A" == ALT="A" (VD=6 > 0 on ALT=".")!
        mix_ref[189] = b'T'; // 190 IUPAC 'R' -> 'A'
        mix_ref[219..221].copy_from_slice(b"GA"); // 220..=221: 2D2I "GT" trims to 221 A->T
        let mix_fa = write_multi_contig_fasta(dir.path(), "m_mix", &[("chr1", &mix_ref)]);
        let mix_bam = dir.path().join("m_mix.bam");
        {
            let mut recs = Vec::new();
            for i in 0..10usize {
                let s = 115 + (i % 4);
                let mut seq = mix_ref[s - 1..s - 1 + 55].to_vec();
                if i < 6 {
                    seq[160 - s] = b'A'; // 'A' != raw FASTA 'R' -> VD=6 on var_allele="A" == reduced ref_allele="A"!
                }
                recs.push(mk_contig_rec(
                    &format!("mx_w1_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(55, Kind::Match)],
                    seq,
                    vec![38; 55],
                    None,
                ));
            }
            for i in 0..4usize {
                let mut seq = b"CTG".to_vec();
                seq.extend_from_slice(&mix_ref[145..195]);
                recs.push(mk_contig_rec(
                    &format!("mx_l3i_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    146,
                    &[(3, Kind::Insertion), (50, Kind::Match)],
                    seq,
                    vec![38; 53],
                    None,
                ));
            }
            for i in 0..16usize {
                let s = 175 + (i % 4);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                if i < 6 {
                    let mut seq = mix_ref[s - 1..s - 1 + 65].to_vec();
                    seq[190 - s] = b'R'; // IUPAC ambiguity base
                    recs.push(mk_contig_rec(
                        &format!("mx_iup_{i}"),
                        0,
                        flags,
                        s,
                        &[(65, Kind::Match)],
                        seq,
                        vec![38; 65],
                        None,
                    ));
                } else if i < 12 {
                    let left = 220 - s;
                    let right = 35usize;
                    let mut seq = mix_ref[s - 1..219].to_vec();
                    seq.extend_from_slice(b"GT");
                    seq.extend_from_slice(&mix_ref[221..221 + right]);
                    recs.push(mk_contig_rec(
                        &format!("mx_cpx_{i}"),
                        0,
                        flags,
                        s,
                        &[
                            (left, Kind::Match),
                            (2, Kind::Deletion),
                            (2, Kind::Insertion),
                            (right, Kind::Match),
                        ],
                        seq,
                        vec![38; left + 2 + right],
                        None,
                    ));
                } else {
                    recs.push(mk_contig_rec(
                        &format!("mx_w2_{i}"),
                        0,
                        flags,
                        s,
                        &[(65, Kind::Match)],
                        mix_ref[s - 1..s - 1 + 65].to_vec(),
                        vec![38; 65],
                        None,
                    ));
                }
            }
            write_multi_contig_bam(&mix_bam, &[("chr1", mix_ref.len())], recs).expect("m_mix");
        }

        // Fixture V: `pileup_preserve_shifted_ref` (`2D` + `3D` shifting off pos 61) for switch 28 (0-based idx 27)
        let mut p27_ref = lcg_ref_bytes(0x0A15_0330_1234_5678, 160);
        p27_ref[59] = b'C';
        p27_ref[60..68].fill(b'A');
        p27_ref[68] = b'G';
        let p27_fa = write_multi_contig_fasta(dir.path(), "m_p27", &[("chr1", &p27_ref)]);
        let p27_bam = dir.path().join("m_p27.bam");
        {
            let mut recs = Vec::new();
            for (dlen, tag) in [(2usize, "d2"), (3usize, "d3")] {
                for i in 0..4usize {
                    let s = 42 + (i % 2);
                    let left = 60 - s + 1;
                    let right = 40usize;
                    let mut seq = p27_ref[s - 1..60].to_vec();
                    seq.extend_from_slice(&p27_ref[60 + dlen..60 + dlen + right]);
                    recs.push(mk_contig_rec(
                        &format!("p27_{tag}_{i}"),
                        0,
                        if i % 2 == 1 {
                            Flags::REVERSE_COMPLEMENTED
                        } else {
                            Flags::empty()
                        },
                        s,
                        &[
                            (left, Kind::Match),
                            (dlen, Kind::Deletion),
                            (right, Kind::Match),
                        ],
                        seq,
                        vec![38; left + right],
                        None,
                    ));
                }
            }
            write_multi_contig_bam(&p27_bam, &[("chr1", p27_ref.len())], recs).expect("m_p27");
        }

        // Fixtures W32..W37: Wave-6 switches 32..=37 (`sclip_majority_count_first`,
        // `mate_overlap_both_strands`, `canonical_vcf_complex_left_align`,
        // `somatic_reconcile_split_alleles`, `adj_snv_full_sclip_match`, `indel_only_shift3`)
        let mut ref32 = non_rep(0x3333_0001_2026_1111, 220);
        ref32[99..103].copy_from_slice(b"GCGC");
        ref32[114] = b'C';
        ref32[115..130].copy_from_slice(b"AACGATCGCTAGCTA");
        let fa32 = write_multi_contig_fasta(dir.path(), "m_w32", &[("chr1", &ref32)]);
        let bam32 = dir.path().join("m_w32.bam");
        {
            let mut recs = Vec::new();
            for i in 0..8usize {
                let s = 70 + (i % 4);
                recs.push(mk_contig_rec(
                    &format!("w32_w_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(75, Kind::Match)],
                    ref32[s - 1..s - 1 + 75].to_vec(),
                    vec![38; 75],
                    None,
                ));
            }
            for (idx, (s, flags, is_err)) in [
                (54usize, Flags::empty(), false),
                (55usize, Flags::REVERSE_COMPLEMENTED, false),
                (56usize, Flags::empty(), true),
            ]
            .into_iter()
            .enumerate()
            {
                let m_len = 101 - s;
                let mut seq = ref32[s - 1..100].to_vec();
                let mut clip = ref32[115..130].to_vec();
                let mut qual = vec![38u8; m_len + 15];
                if is_err {
                    clip[0] = b'T';
                    clip[1] = b'T';
                    qual[m_len] = 50;
                    qual[m_len + 1] = 50;
                } else {
                    qual[m_len] = 23 + (idx as u8);
                    qual[m_len + 1] = 23 + (idx as u8);
                }
                seq.extend_from_slice(&clip);
                recs.push(mk_contig_rec(
                    &format!("w32_s_{idx}"),
                    0,
                    flags,
                    s,
                    &[(m_len, Kind::Match), (15, Kind::SoftClip)],
                    seq,
                    qual,
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam32, &[("chr1", ref32.len())], recs).expect("m_w32");
        }

        let mut ref33 = non_rep(0x3434_0002_2026_2222, 240);
        ref33[135..147].copy_from_slice(b"GTAGCTGATCGA"); // 140 == 'C'
        let fa33 = write_multi_contig_fasta(dir.path(), "m_w33", &[("chr1", &ref33)]);
        let bam33 = dir.path().join("m_w33.bam");
        {
            let mut recs = Vec::new();
            for i in 0..8usize {
                let s = 92 + (i % 4);
                recs.push(mk_contig_rec(
                    &format!("w33_w_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(90, Kind::Match)],
                    ref33[s - 1..s - 1 + 90].to_vec(),
                    vec![38; 90],
                    None,
                ));
            }
            let f_fl = Flags::SEGMENTED
                | Flags::PROPERLY_SEGMENTED
                | Flags::FIRST_SEGMENT
                | Flags::MATE_REVERSE_COMPLEMENTED;
            let r_fl = Flags::SEGMENTED
                | Flags::PROPERLY_SEGMENTED
                | Flags::LAST_SEGMENT
                | Flags::REVERSE_COMPLEMENTED;
            for idx in 0..10usize {
                let r1 = 100 + (idx % 3);
                let r2 = 110 + (idx % 3);
                let tlen = (r2 + 80 - r1) as i32;
                let qn = format!("p33_{idx}");
                let mut s1 = ref33[r1 - 1..r1 - 1 + 80].to_vec();
                let mut s2 = ref33[r2 - 1..r2 - 1 + 80].to_vec();
                s1[140 - r1] = b'A';
                s2[140 - r2] = b'A';
                recs.push(mk_contig_rec(
                    &qn,
                    0,
                    f_fl,
                    r1,
                    &[(80, Kind::Match)],
                    s1,
                    vec![38; 80],
                    Some((0, r2, tlen)),
                ));
                recs.push(mk_contig_rec(
                    &qn,
                    0,
                    r_fl,
                    r2,
                    &[(80, Kind::Match)],
                    s2,
                    vec![38; 80],
                    Some((0, r1, -tlen)),
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam33, &[("chr1", ref33.len())], recs).expect("m_w33");
        }

        let mut ref34 = non_rep(0x3535_0003_2026_3333, 220);
        ref34[97..110].copy_from_slice(b"GCTAAGAAGCTGA");
        let fa34 = write_multi_contig_fasta(dir.path(), "m_w34", &[("chr1", &ref34)]);
        let bam34 = dir.path().join("m_w34.bam");
        {
            let mut recs = Vec::new();
            for i in 0..8usize {
                let s = 75 + (i % 4);
                recs.push(mk_contig_rec(
                    &format!("w34_w_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(65, Kind::Match)],
                    ref34[s - 1..s - 1 + 65].to_vec(),
                    vec![38; 65],
                    None,
                ));
                let sd = 75 + (i % 3);
                let lm = 104 - sd;
                let mut seq = ref34[sd - 1..103].to_vec();
                seq.extend_from_slice(&ref34[106..136]);
                let mut q = vec![38u8; lm + 30];
                q[lm - 2] = 20;
                q[lm - 1] = 20;
                recs.push(mk_contig_rec(
                    &format!("w34_d_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    sd,
                    &[(lm, Kind::Match), (3, Kind::Deletion), (30, Kind::Match)],
                    seq,
                    q,
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam34, &[("chr1", ref34.len())], recs).expect("m_w34");
        }

        let mut ref35 = non_rep(0x3636_0004_2026_4444, 220);
        ref35[107..117].copy_from_slice(b"CGATCAGCTA");
        let fa35 = write_multi_contig_fasta(dir.path(), "m_w35", &[("chr1", &ref35)]);
        let bam35_t = dir.path().join("m_w35_t.bam");
        let bam35_n = dir.path().join("m_w35_n.bam");
        {
            let mut rt = Vec::new();
            let mut rn = Vec::new();
            for i in 0..8usize {
                let s = 82 + (i % 4);
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let wt = ref35[s - 1..s - 1 + 65].to_vec();
                rt.push(mk_contig_rec(
                    &format!("w35_tw_{i}"),
                    0,
                    flags,
                    s,
                    &[(65, Kind::Match)],
                    wt.clone(),
                    vec![38; 65],
                    None,
                ));
                rn.push(mk_contig_rec(
                    &format!("w35_nw_{i}"),
                    0,
                    flags,
                    s,
                    &[(65, Kind::Match)],
                    wt,
                    vec![38; 65],
                    None,
                ));
                let lt = 111 - s;
                let mut tseq = ref35[s - 1..110].to_vec();
                tseq.push(b'T');
                tseq.extend_from_slice(&ref35[114..142]);
                let mut tq = vec![38u8; lt + 29];
                tq[lt - 2] = 20;
                tq[lt - 1] = 20;
                rt.push(mk_contig_rec(
                    &format!("w35_tv_{i}"),
                    0,
                    flags,
                    s,
                    &[
                        (lt, Kind::Match),
                        (4, Kind::Deletion),
                        (1, Kind::Insertion),
                        (28, Kind::Match),
                    ],
                    tseq,
                    tq,
                    None,
                ));
                let ln = 112 - s;
                let mut nseq = ref35[s - 1..111].to_vec();
                nseq.extend_from_slice(&ref35[114..142]);
                let mut nq = vec![38u8; ln + 28];
                nq[ln - 2] = 20;
                nq[ln - 1] = 20;
                rn.push(mk_contig_rec(
                    &format!("w35_nv_{i}"),
                    0,
                    flags,
                    s,
                    &[(ln, Kind::Match), (3, Kind::Deletion), (28, Kind::Match)],
                    nseq,
                    nq,
                    None,
                ));
            }
            write_multi_contig_bam(&bam35_t, &[("chr1", ref35.len())], rt).expect("m_w35_t");
            write_multi_contig_bam(&bam35_n, &[("chr1", ref35.len())], rn).expect("m_w35_n");
        }

        let mut ref36 = non_rep(0x3737_0005_2026_5555, 220);
        ref36[146..158].copy_from_slice(b"CTGTCGATACGA"); // 150=='T', 151..=153=="CGA"
        let fa36 = write_multi_contig_fasta(dir.path(), "m_w36", &[("chr1", &ref36)]);
        let bam36 = dir.path().join("m_w36.bam");
        {
            let mut recs = Vec::new();
            for i in 0..8usize {
                let s = 115 + (i % 4);
                recs.push(mk_contig_rec(
                    &format!("w36_w_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(65, Kind::Match)],
                    ref36[s - 1..s - 1 + 65].to_vec(),
                    vec![38; 65],
                    None,
                ));
            }
            for i in 0..4usize {
                let s = 120 + i;
                let flags = if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let mut seq = ref36[s - 1..s - 1 + 60].to_vec();
                seq[150 - s] = b'A';
                recs.push(mk_contig_rec(
                    &format!("w36_v_{i}"),
                    0,
                    flags,
                    s,
                    &[(60, Kind::Match)],
                    seq,
                    vec![38; 60],
                    None,
                ));
                let sc = 118 + i;
                let mc = 150 - sc;
                let mut cseq = ref36[sc - 1..149].to_vec();
                cseq.extend_from_slice(b"ACTT");
                recs.push(mk_contig_rec(
                    &format!("w36_c_{i}"),
                    0,
                    flags,
                    sc,
                    &[(mc, Kind::Match), (4, Kind::SoftClip)],
                    cseq,
                    vec![38; mc + 4],
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam36, &[("chr1", ref36.len())], recs).expect("m_w36");
        }

        let mut ref37 = non_rep(0x3838_0006_2026_6666, 250);
        ref37[117..128].copy_from_slice(b"GCAAAAAATCG");
        ref37[207..218].copy_from_slice(b"CTGGGGGGATC");
        let fa37 = write_multi_contig_fasta(dir.path(), "m_w37", &[("chr1", &ref37)]);
        let bam37 = dir.path().join("m_w37.bam");
        {
            let mut recs = Vec::new();
            for i in 0..8usize {
                let s = 95 + (i % 4);
                recs.push(mk_contig_rec(
                    &format!("w37_w_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    s,
                    &[(145, Kind::Match)],
                    ref37[s - 1..s - 1 + 145].to_vec(),
                    vec![38; 145],
                    None,
                ));
                let sv = 96 + (i % 3);
                let lm = 210 - sv;
                let mut seq = ref37[sv - 1..209].to_vec();
                seq[120 - sv] = b'G';
                seq.extend_from_slice(&ref37[210..238]);
                let mut q = vec![38u8; lm + 28];
                q[lm - 2] = 20;
                q[lm - 1] = 20;
                recs.push(mk_contig_rec(
                    &format!("w37_v_{i}"),
                    0,
                    if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    sv,
                    &[(lm, Kind::Match), (1, Kind::Deletion), (28, Kind::Match)],
                    seq,
                    q,
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam37, &[("chr1", ref37.len())], recs).expect("m_w37");
        }

        // Switch 39 (index 38, `somatic_loh_homozygous_alt` — `SomaticPostProcessModule.java:221, 238` / Issue #160 Item 7A):
        // Real-data provenance: `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/TumorA.StrongLOH.chr21.bam` |
        // `NormalA.StrongLOH.chr21.bam` (`hg1k.fa` `21:11057800-11058100`, local `150` == `21:11057949 T>C`),
        // replaying verbatim reads `ST-E00106:445:H7JN5CCXY:1:1101:27011:8833` (Tumor `149M`, `DP=1, VD=1, AF=1.0`)
        // and `ST-E00110:414:H7GWGCCXY:8:1101:26656:9730` + `ST-E00110:414:H7GWGCCXY:8:1101:4909:5774` (Normal `DP=3, VD=2, AF=0.6667`).
        let ref38: &[u8] = b"TTTTAGTGTAAAAGATGTTGAATACTGATTGACTTTTTAATAATTTTATAGTATAAGTCAGAAATACTGCACAGTCCCTATTTACATCTTTCTACAGTGGTTTTTAAAATGTTTTAAGAATAAAAAACATGCAAACTTTATTTGATTTTTCTGAGGAAATAACTTTTTGGATTTAATTTCAATGAAACCGTTGATAACATTTCCCTCCGCAACAATCTCTGGCAATGATCCCTCAGATTTTAAAGATTATGTATTATTACCTTTTAATACAAGTAGAATAACACTCAGGGAATTTACAACA";
        let fa38 = write_multi_contig_fasta(dir.path(), "m_w38", &[("21", ref38)]);
        let bam38_t = dir.path().join("m_w38_t.bam");
        let bam38_n = dir.path().join("m_w38_n.bam");
        {
            let t_seq = b"TGACTTTTTAATAATTTTATAGAATATGTCAGAAAAACTGCACAGTCCCTATTTACATCTTTCTACAGTGGTTTTTAAAATGTTTTAAGAATAAAAAACACGCAAACTTTATTTGATTTTCCTGAGGAAATAACTTTTTGGATTTAATT";
            let t_qual = b"??+??????????????????+'5???????????%???????????????????5??????????????????????????5?????5??????????????????????????'?????????????????????????????????";
            let t_phred: Vec<u8> = t_qual.iter().map(|b| b.saturating_sub(33)).collect();
            write_multi_contig_bam(
                &bam38_t,
                &[("21", ref38.len())],
                vec![mk_contig_rec(
                    "ST-E00106:445:H7JN5CCXY:1:1101:27011:8833",
                    0,
                    Flags::REVERSE_COMPLEMENTED,
                    30,
                    &[(149, Kind::Match)],
                    t_seq.to_vec(),
                    t_phred,
                    None,
                )],
            )
            .expect("m_w38_t");

            let n_reads = [
                (
                    "ST-E00110:414:H7GWGCCXY:8:1101:26656:9730",
                    147u16,
                    39usize,
                    b"AATAAGTATATAGTATAAGTAAGAAATACTGCACAGTCCCTATTTACATCTTTCTACAGTGGTTTTTAAAATGTTTTAAGAATAAAAAACATGCAAACATTATCTGATTTTTCTGAGGAAATAACTTTTTGGATTTAATTTCAATGAAAC".as_slice(),
                    b"5?5?5+5+?&5?555?+++++5+5++++5???5+555++?5?+5+?5?5??+??5?5+&5++???????'5+??5?????????????????????55&????%5?5????5?????55?????&??5??????5+????+55?5?????".as_slice(),
                ),
                (
                    "ST-E00110:414:H7GWGCCXY:8:1101:4909:5774",
                    163,
                    76,
                    b"CCCTATTTACATCTTTCTACAGTTGCTTTTAAAATGTTTTAAGAATAAAAACCACGCAAACTTTATTTTATTTTCCTGAGGAAATAACTTTTTGGATTTAATTTCAATGAAACCGTTGATAACATTTCCCTCCCCAACAAACTCTGGCA",
                    b"???????%?5????????????5'?&???%?????????????????????$???5????????????'????????5??'??????????&+?+5????????????'?????????????????????5??'?5????'???+5+??",
                ),
                (
                    "ST-E00110:414:H7GWGCCXY:8:1101:4909:5774_r",
                    83,
                    132,
                    b"CAAACTTTATTTGATTTTCCTGAGGAAATAACTTTTTGGATTTAATTTCAATGAAACCGTTGATAACATTTCCCTCCCCAACACTCTCTGGCAACGATCCCTCAGATTTTAATGATTATGTATTATTACCTTTTAATACAAGTAGAATAA",
                    b"5?5?+????????5????????5?????????????????????+?????????5??\"????5??+???????5????5???5&????????????'??????????????5???????$??????????????????????????????",
                ),
            ];
            let mut n_recs = Vec::with_capacity(n_reads.len());
            for (qname, flag, start_1, seq, qual_ascii) in n_reads {
                let phred: Vec<u8> = qual_ascii.iter().map(|b| b.saturating_sub(33)).collect();
                n_recs.push(mk_contig_rec(
                    qname,
                    0,
                    if (flag & 0x10) != 0 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    start_1,
                    &[(seq.len(), Kind::Match)],
                    seq.to_vec(),
                    phred,
                    None,
                ));
            }
            n_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam38_n, &[("21", ref38.len())], n_recs).expect("m_w38_n");
        }

        // Switch 40 (index 39, `mnp_exact_right_fold` — `clintval/vartovcf#160` / Issue #160 Item 9):
        // Real-data provenance: FDA SEQC2 `scratch/g4/seqc2/HCC1395.bam` (`GRCh38`
        // `chr9:137069850-137070150`, local 1-based `146..=149` == `137069995 GGGC->CGGT`),
        // replaying 13 verbatim `SRR7890879.*` Illumina HiSeq reads (`5` wild-type `GGGC`,
        // `6` full `CGGT`, and `2` interior-binned-quality `q=[41,12,41,41]` / `q=[41,27,41,41]`
        // `CGGT` reads that split into prefix `G->C` at `146` + suffix `C->T` at `149`).
        let ref39: &[u8] = b"GGAGAGCTACGAGGGTGCCCGGGGGCCGTCCGGAACTCACCTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCGGGCGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGGGCAGGGGCTTCCTCTCCAGGACCGTCCGCGGCTCGTCGGCCGGAGCGAACACCAGGCGCTGCGGCGGCGGCGGCGGCTGATCCCCGGGCCGGGCCGGGGCGCGCGTGGGGT";
        let fa39 = write_multi_contig_fasta(dir.path(), "m_w39", &[("chr9", ref39)]);
        let bam39 = dir.path().join("m_w39.bam");
        {
            let real_seqc2_reads = [
                ("SRR7890879.10022954", 147u16, 4usize, b"GAGCTACGAGGGTGCCCGGGGGCCGTCCGGAACTCACCTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCCGGTGGCG".as_slice(), b"JJFJJJJJFJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA".as_slice()),
                ("SRR7890879.3715169", 99, 9, b"ACGAGGGTGCCCGGGGGCCGTCCGGAACTCACCTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCGGGCGGCGGCGCT", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ"),
                ("SRR7890879.27015314", 163, 19, b"CCGGGGGCCGTCCGGAACTCACCTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCCGGTGGCGGCGCTGGGACCGGCC", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ<JJJJJ<FFFFAJJJFJFJJJAJJAF<JJJJJJJJJJJJJJJJ-JJJJ-<JJ-F<JJJ<JJJ<FF"),
                ("SRR7890879.23418845", 147, 25, b"GCCGTCCGGAACTCACCTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCCGGTGGCGGCGCTGGGACCGGCCAGAGGG", b"JJJJAFFFAJJJJJJJJJJJJJJJJA<JAJJFJJJJJJJJJJJJJJJ<FJFJFJAJJJJJJJJJJJJJJFJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJFJAFFFAAA"),
                ("SRR7890879.11836997", 99, 28, b"GTCCGGAACTCACCTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCCGGTGGCGGCGCTGGGACCGGCCAGAGGGGCG", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ"),
                ("SRR7890879.31710983", 163, 28, b"GTCCGGAACTCACCTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCGGGCGGCGGCGCTGGGACCGGCCAGAGGGGCG", b"AAAFFFJJJJJJJJJJJFJJJFFJJJJJJJJJJFAJJJJJJJAFAJJJJJJJJJJJJJJJFJJJJJJJJJJFJFJJFJJJJJJJFJJAJ<JJJJFJFJJJ7FAJFJJJ<FJFFFJ7JFFFJJFJJFJJJJJJF)7FJAFJJAF7<FJJJJ"),
                ("SRR7890879.2766138", 99, 41, b"CTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCGGGCGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGG", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ"),
                ("SRR7890879.31710983_r", 83, 52, b"CTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCGGGCGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGGGCAGGGGCTTC", b"FFFA77--7<F7AFF7FAF<JJJ<<<AFFJJFJJJAJ<FJFJJJAJJJJAFJFAJFJJFJ<JA<JFJJJJAJFAAA<<<JJFJJ<FJAJJJJJJJJJJJAJFJJJJ<JJFJAAJJFJJJJJJFJJJAJJJFAAJJFFFJFAJJFFFFAAA"),
                ("SRR7890879.27015314_r", 83, 61, b"GGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCCGGTGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGGGCAGGGGCTTCCTCTCCAGG", b"JJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJFAJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.11836997_r", 147, 65, b"CCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCCGGTGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGGGCAGGGGCTTCCTCTCCAGGACCG", b"JJJJJJJJJJJFJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.35296795", 99, 71, b"CCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCCGGTGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGGGCAGGGGCTTCCTCTCCAGGACCGTCCGCG", b"AAAFFJJJFFJJJJJJJJJJJJJJJJJJJJJJJJFJJJJFJFJJJJJJJJFJFAAJJJFJJJJJJJJJFFJJJJJJ<JJJJJJJJJJJJF<FJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJFJFJJJJJJFJJ<"),
                ("SRR7890879.35296795_r", 147, 76, b"CTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCCGGTGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGGGCAGGGGCTTCCTCTCCAGGACCGTCCGCGGCTCG", b"JJJJJF<JJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.3715169_r", 147, 94, b"TCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCGGGCGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGGGCAGGGGCTTCCTCTCCAGGACCGTCCGCGGCTCGTCGGCCGGAGCGAACACC", b"FA-JFJJJJJJJJJJJJJJJF7JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
            ];
            let mut recs = Vec::with_capacity(real_seqc2_reads.len());
            for (qname, flag, start_1, seq, qual_ascii) in real_seqc2_reads {
                let phred: Vec<u8> = qual_ascii.iter().map(|b| b.saturating_sub(33)).collect();
                recs.push(mk_contig_rec(
                    qname,
                    0,
                    if (flag & 0x10) != 0 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    start_1,
                    &[(seq.len(), Kind::Match)],
                    seq.to_vec(),
                    phred,
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam39, &[("chr9", ref39.len())], recs).expect("m_w39");
        }

        // Switch 41 (index 40, `strict_unspanned_lgins_stitch` — `AstraZeneca-NGS/VarDictJava#363` / Issue #160 Item 10B):
        // Real-data provenance: FDA SEQC2 `scratch/g4/seqc2/HCC1395.bam` (`SRP162370 / SRR7890879`,
        // `GRCh38` `chr9:137114200-137114700`, local `241` == `chr9:137114440 C -> +212 bp`),
        // replaying verbatim `SRR7890879.*` spanning wild-type and `79S71M` / `71M79S` TruSeq adapter
        // read-through alignments (`29239503`, `32386638`, `35375301`, `35375344`, `35375709`,
        // `15693682`, `15693824`, `15694276`).
        let ref40: &[u8] = b"CACGTGCCCCGCGACCCCGCCCGCGACCCCGCCCGGCACCCACGTGCTCCGCGAAGACCAGTAGAGCCCCCCGCTCGGCCGCCAGCTCCGCGACGAAGGCCGAGTTGTTGGCGAAGGCCCACACGTCGCCCTCGTTCCCAGTGTAGAAGAAGATGGGCCCCTCGCCCCGGACCCAGAACCTGTCTGTGGGGAGGGCGGATGAGGCGAGGGTGCCGGGGGGCGGCGGGACGGCGGGGGCGGCCGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGAGGGAAGGTCTTGTTGCCGAAGCGCTCGAAGTTGAAGTGGTCCAGACGCTGCTGGAAGAAGCGCTCCTGGAAGCCGGGGTCCGGGGCCCTGCGGGCTGTGGGGGGACGCGAACCTCAGAGGCGGGGCCGGGACCGGGGAATGGGCCGGGGGGCGCCGCCACTCACCCCCCGCCTGGAGGCCGCGCAGCCCGAGCGCCAGCAGCAGGACCGGGGCCCAGG";
        let fa40 = write_multi_contig_fasta(dir.path(), "m_w40", &[("chr9", ref40)]);
        let bam40 = dir.path().join("m_w40.bam");
        {
            type RealCigarRead<'a> = (&'a str, u16, usize, &'a [(usize, Kind)], &'a [u8], &'a [u8]);
            let real_lgins_reads: [RealCigarRead<'_>; 13] = [
                ("SRR7890879.15693682", 1123, 119, &[(150, Kind::Match)], b"CCACACGTCGCCCTCGTTCCCAGTGTAGAAGAAGATGGGCCCCTCGCCCCGGACCCAGAACCTGTCTGTGGGGAGGGCGGATGAGGCGAGGGTGCCGGGGGGCGGCGGGACGGCGGGGGCGGCCGGGCCGGGGCCGGGGTCTCACCCGAC", b"AAFFFJJJJJJJJJJJJJJJAFFFJJJJJJJJJJJFJJJJJJJJJJJJJJJFJJJJJJJFJJJJJJJJJJJJJ<JJAFJFJFJ-FJJJJJJF<JJJJJJJJJJJJFJJFJFJJJFJJJJJJFFAAFJFJJJJAFJJJJJFJJFFJ<AF<F"),
                ("SRR7890879.15693824", 99, 119, &[(150, Kind::Match)], b"CCACACGTCGCCCTCGTTCCCAGTGTAGAAGAAGATGGGCCCCTCGCCCCGGACCCAGAACCTGTCTGTGGGGAGGGCGGATGAGGCGAGGGTGCCGGGGGGCGGCGGGACGGCGGGGGCGGCCGGGCCGGGGCCGGGGTCTCACCCGAC", b"AAAFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJAJJJJFJJJJJJJJFJ"),
                ("SRR7890879.15694276", 1123, 119, &[(150, Kind::Match)], b"CCACACGTCGCCCTCGTTCCCAGTGTAGAAGAAGATGGGCCCCTCGCCCCGGACCCAGAACCTGTCTGTGGGGAGGGCGGATGAGGCGAGGGTGCCGGGGGGCGGCGGGACGGCGGGGGCGGCCGGGCCGGGGCCGGGGTCTCACCCGAC", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ"),
                ("SRR7890879.29239503", 163, 242, &[(71, Kind::Match), (79, Kind::SoftClip)], b"CGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAAAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAAAAAAATTTTTTTAAAC", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ7-77-"),
                ("SRR7890879.32386638", 1187, 242, &[(71, Kind::Match), (79, Kind::SoftClip)], b"CGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAAAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAAAAAAGAGTAATAGGCG", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJAJJAJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ---7--7--------"),
                ("SRR7890879.35375301", 1123, 242, &[(138, Kind::Match), (12, Kind::SoftClip)], b"CGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAAGTTGAAGTGGTCCAGACGCTGCTGGAAGAAGCGCTCCTGGAAGCCGGGGTCCGGGGCCCTGCGGGCTAGATCGGAAGAG", b"AAFAFJJJJJJJJJJJJJJJJJJJJJFJJJJJJJFJJJJ-FJJFJJJJJ<JJJJA<JAJJJFJJJJFJJJFJJJJJJJJFJJFJJJFAJJJJJFFFJFJJJJJJFJFFJFJ<FJJJJJJJ-A<JFJJJJFFJJFJJJJFJJJJJFFFJAF"),
                ("SRR7890879.35375344", 99, 242, &[(138, Kind::Match), (12, Kind::SoftClip)], b"CGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAAGTTGAAGTGGTCCAGACGCTGCTGGAAGAAGCGCTCCTGGAAGCCGGGGTCCGGGGCCCTGCGGGCTAGATCGGAAGAG", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJAJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ"),
                ("SRR7890879.35375709", 1123, 242, &[(138, Kind::Match), (12, Kind::SoftClip)], b"CGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAAGTTGAAGTGGTCCAGACGCTGCTGGAAGAAGCGCTCCTGGAAGCCGGGGTCCGGGGCCCTGCGGGCTAGATCGGAAGAG", b"AAFFFJJJJJJJJJJJJJJJJJJJJAFJJFJJJFJJJJJJJJJJJJJJJFJ<FJJJJJJJJJJJJJJJJJJJJJJJJJJJJAFJJJJJJJFJJAJJJJJFFJJJJFJFFJJJJJJJJJJJAFJJJJJJJJJJJJJJJ7<JAJJJJFJJJJ"),
                ("SRR7890879.29239503_r", 83, 242, &[(79, Kind::SoftClip), (71, Kind::Match)], b"AAAAAATTTTTTTCAAGCAGAAGACGGCATACGAGATTGCGTGAAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAA", b"JJJJJA7JJJJJJJJJJJJJJJJJJJJJJJJF7JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.32386638_r", 1107, 242, &[(79, Kind::SoftClip), (71, Kind::Match)], b"CGTTTCTTTTTTTCAAGCAGAAGACGGCATACGAGATTGCGTGAAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAA", b"-------JJJJFJJJJJJJJJJJJJJJJJJJJF-JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.35375301_r", 1171, 242, &[(12, Kind::SoftClip), (138, Kind::Match)], b"CTCTTCCGATCTCGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAAGTTGAAGTGGTCCAGACGCTGCTGGAAGAAGCGCTCCTGGAAGCCGGGGTCCGGGGCCCTGCGGGCT", b"JFJJJJFJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFAFJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.35375344_r", 147, 242, &[(12, Kind::SoftClip), (138, Kind::Match)], b"CTCTTCCGATCTCGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAAGTTGAAGTGGTCCAGACGCTGCTGGAAGAAGCGCTCCTGGAAGCCGGGGTCCGGGGCCCTGCGGGCT", b"JJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.35375709_r", 1171, 242, &[(12, Kind::SoftClip), (138, Kind::Match)], b"CTCTTCCGATCTCGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGGGGGAAGGTCTTGTTGCCGAAGCGCTCGAAGTTGAAGTGGTCCAGACGCTGCTGGAAGAAGCGCTCCTGGAAGCCGGGGTCCGGGGCCCTGCGGGCT", b"JJJJFF<JJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
            ];
            let mut recs = Vec::with_capacity(real_lgins_reads.len());
            for (qname, flag, start_1, cigar_ops, seq, qual_ascii) in real_lgins_reads {
                let phred: Vec<u8> = qual_ascii.iter().map(|b| b.saturating_sub(33)).collect();
                let mut flags = Flags::empty();
                if (flag & 0x10) != 0 {
                    flags |= Flags::REVERSE_COMPLEMENTED;
                }
                if (flag & 0x400) != 0 {
                    flags |= Flags::DUPLICATE;
                }
                recs.push(mk_contig_rec(
                    qname,
                    0,
                    flags,
                    start_1,
                    cigar_ops,
                    seq.to_vec(),
                    phred,
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam40, &[("chr9", ref40.len())], recs).expect("m_w40");
        }

        // Switch 42 (index 41, `consensus_bam_compat` — `palakpsheth/VarDictRust#96` / `SAMtags §1.5`):
        // Real-data provenance: ENA `PRJNA412416` `SRR6109255` (`PF1` CRISPR-DS human *TP53* duplex
        // capture processed with `fgumi 0.9.0`, `GRCh38` `chr17:7673791-7674433`, local `319` ==
        // `chr17:7674109 G>A` *TP53* R248Q), replaying verbatim `PF1:54895` & `PF1:54955` wild-type
        // duplex reads plus the 4 verbatim `'N'`-masked `NM > 8` duplex ALT reads (`PF1:56062` `NM=11,
        // ns=9`, `PF1:56787` `NM=11, ns=9`, `PF1:55987` `NM=10, ns=8`, `PF1:56216` `NM=10, ns=9`).
        let (fa41, bam41) = {
            let loci = common::v120_real_loci();
            let r248q_ref = loci.refs.get("tp53_r248q").expect("tp53_r248q ref");
            let r248q_sams = loci
                .sam_groups
                .get("tp53_r248q_tumor")
                .expect("tp53_r248q_tumor sams");
            let selected: Vec<&str> = [2usize, 3, 4, 5, 7, 9, 13, 15]
                .into_iter()
                .map(|idx| r248q_sams[idx].as_str())
                .collect();
            common::write_v120_shifted_fasta_and_bam(dir.path(), "m_w41", r248q_ref, &selected)
        };

        // Switch 43 (index 42, `insertion_hicov_and_local_amp_dp` — Issue #160 Wave-8):
        // Real-data provenance: NIST GIAB `HG002` `2x250` (`scratch/g4/hg002/HG002.chr20.bam`,
        // `GRCh38` `chr20:19262960-19263280`, local `74` == `chr20:19263033` `1/2` compound-het STR
        // `T>TTG` `+TG` & `T>TTGTGTGTGTG` `+TGTGTGTGTG`), replaying 4 verbatim `D00360` Illumina
        // reads (`D00360:97:H2YVMBCXX:2:1105:15798:33766` `12M2I126M`, `D00360:96:H2YLYBCXX:2:2201:5106:53656`
        // `6M2I240M`, `D00360:96:H2YLYBCXX:1:2106:8499:61913` `65M10I151M24S`, and
        // `D00360:96:H2YLYBCXX:2:2107:9307:32273` `63M10I149M28S`).
        let ref42: &[u8] = b"GTATGGGATTCCAGAAGAGACAGACACGCCCCTTTGTTCCTAGAATCCCTCGCTCCATCACCCACTCCAGCCTTTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTTTTCTGTTGACCCCCCCACGTTTGTTCCTGTTTCTTTCACTTTTAGAAACAATGGAAAAGGATTTTCTTTCTGGCTTCCCATCAGATGACTTGCTGACCTTGGCTGGTAGTGGCTGCAATGAGCAGGGTAGCTCACAGCATTGAGAAGGGAACAGTCTCATGTGGCTTTGGAGAGAGAATGTGGGCTGGAGAGAAGGAAGCAGAAAGC";
        let fa42 = write_multi_contig_fasta(dir.path(), "m_w42", &[("chr20", ref42)]);
        let bam42 = dir.path().join("m_w42.bam");
        {
            type RealCigRead<'a> = (&'a str, u16, usize, &'a [(usize, Kind)], &'a [u8], &'a [u8]);
            let reads42: [RealCigRead<'_>; 4] = [
                ("D00360:96:H2YLYBCXX:1:2106:8499:61913", 163, 10, &[(65, Kind::Match), (10, Kind::Insertion), (151, Kind::Match), (24, Kind::SoftClip)], b"TCCAGAAGAGACAGACACGCCCCTTTGTTCCTAGAATCCCTCGCTCCATCACCCACTCCAGCCTTTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTTTTCTGTTGACCCGCCCACGTTTGTTCCTGTTTCTTTCACTTTTAGAAACAATGAAAAAGTATTTTCTTTCTGGCTTCCCCTCAGTTGTCGTGCTGAACTTGGCTGGTAGTGTCGGCAATGGGGTGGGTATCTCAC", b"CDDDDHIIHHIIHIHIIIIIIIIIIIIGIIHIIHIIIIIIIIIIIIIIIIIIIIHHHHIIIGIGHHIHEHFHHE@<FCG@HIHHEHHHHHIIIIHIHIIIIHHHIIIIIIHIGHIEC@<11D?1<<C<<<<0</D1C0<<00D<F?EC@0<@//D@G@//<<F//<<</<CFF///<D/F@G@.8.:..7./:...-96.9..9-6--68...8.....8-6..-.6--+5++6----,+6+6@--6-66"),
                ("D00360:96:H2YLYBCXX:2:2107:9307:32273", 163, 12, &[(63, Kind::Match), (10, Kind::Insertion), (149, Kind::Match), (28, Kind::SoftClip)], b"CAGAAGAGACAGACACGCCCCTTTGTTCCTAGAATCCCTCGCTCCATCACCCACTCCAGCCTTTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTTTTGTGTTGACCCCCCCACGTTTGTTCCTGTTTCTTTCACTTTTAGACAAAATGGAAAAGGATTTTCTTTCTGGCTTCCCATCAGCTGTCTTGCTGACCTTGGCGGGTAGGCGCTGCTGTGCGCAGGGGCGCTCACGG", b"DDDCDHHHGHHIIHIIIIIIIIIIIHIHHHIGHHIHEHIHIIHIIHHIEHHIHHIIHEHIIEHEDDEFGGHHH<FHHFH1CDGFHCFGH?FCCHGHHFHHEHHIIIIIIG11<1<1<1<1111<@GD/C/<<C0</////</D/<////<//<@//<DE/<//<<..;F@....7D?..F.B6.....6.9AAG.66.8..8......8.6.6.6.++,7+5--+++,+---6--+++5++333+46---"),
                ("D00360:97:H2YVMBCXX:2:1105:15798:33766", 83, 63, &[(12, Kind::Match), (2, Kind::Insertion), (126, Kind::Match)], b"CACTCCAGCCTTTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTTTTCTGTTGACCCCCCCACGTTTGTTCCTGTTTCTTTCACTTTTAGAAACAATGGAAAAGGATTTTCTTTCTGGCTTCCCATCAGAT", b"D0HGEG?ECCHHHGHIIIHIIIHHIIHCIIHGHHHIHHEHDHFGIIIIIIIHHIIIIIHIHHEIGIIIHHHIIIIIHGIHIIIIIIIIIHHHIIHHGHIIIIIIIIIGIIIIIIIIIIIIIIIIIIIHHIIIIHGDDDDD"),
                ("D00360:96:H2YLYBCXX:2:2201:5106:53656", 99, 69, &[(6, Kind::Match), (2, Kind::Insertion), (240, Kind::Match)], b"AGCCTTTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTTTTCTGTTGACCCCCCCACGTTTGTTCCTGTTTCTTTCACTTTTAGAAACAATGGAAAAGGATTTTCTTTCTGGCTTCCCATCAGATGACTTGCTGACCTTGGCTGGTAGTGGCTGCAATGAGCAGGGTAGCTCACAGCATTGAGAAGGGAACAGTCTCATGTGGCTTTGGAGAGAGAATGTGGGCTGGAGAGAAGGAAGC", b"DDDDDIIGCHHIHHIIIIIIHIIIIIIIGHIFHIIHHIIIIGHIIIID<G@DEHH?HDGHHIDH<HCEEHCHGHII?HCCHI1@FF@<@GCEHHGGIG1CFD@D<<CCCGGCGEH@CEC@?1C<GCH1C@FEEH1FEECGHEH?FCF@FEEEH=<DEFE/CECE@EHHDE?CC/<</@FCGFH@CCE.::CCE...9..AB?BBFF.BG?GEE6B.FHBB.B-6-68F.6FEB.8@AF.6--8@G-@-"),
            ];
            let mut recs = Vec::with_capacity(reads42.len());
            for (qname, flag, start_1, cigar_ops, seq, qual_ascii) in reads42 {
                let phred: Vec<u8> = qual_ascii.iter().map(|b| b.saturating_sub(33)).collect();
                let flags = if (flag & 0x10) != 0 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                recs.push(mk_contig_rec(
                    qname,
                    0,
                    flags,
                    start_1,
                    cigar_ops,
                    seq.to_vec(),
                    phred,
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam42, &[("chr20", ref42.len())], recs).expect("m_w42");
        }

        // Switch 44 (index 43, `mnp_cis_haplotype_phasing` — Issue #160 Wave-8):
        // Real-data provenance: NIST GIAB `HG008-T` (`GRCh38` `chr8:75015540-75015855`, local
        // `156` == `chr8:75015695 AT>CC` & local `157` == `chr8:75015696 T>C`), replaying 7 verbatim
        // `A00593` / `A00529` / `A00900` NovaSeq reads (`4` `AT>CC` HQ + `1` `AT>CC` cis-split +
        // `2` pure trans `75015696 T>C`).
        let ref43: &[u8] = b"ACTTGTGCATTCAAGTGAACATTTTTTACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGATGCATTAACTAAAATGAGTAGACAAGAAGTGCCCATATATGTCCCTCTGTTGTGTAAGCCATTTTAAAATTCCTAGAAGCGTTTGCAGCATTTTTTCCTTGTGTGGGTGTTTTTCATATTCTCTGTGTCCAAACCTCCAACCTACCTGCCTCTTC";
        let fa43 = write_multi_contig_fasta(dir.path(), "m_w43", &[("chr8", ref43)]);
        let bam43 = dir.path().join("m_w43.bam");
        {
            let reads43 = [
                ("A00593:751:HVWWFDSX7:2:2450:1841:3396", 147u16, 21usize, b"ATTTTTTACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAAT".as_slice(), b"FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFF:FFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF".as_slice()),
                ("A00593:751:HVWWFDSX7:2:2477:10601:24831", 83, 22, b"TTTTTTACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAATG", b":FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:F:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
                ("A00593:751:HVWWFDSX7:2:1121:18023:34554", 99, 22, b"TTTTTTACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGACGCATTAACTAAAATG", b"FFFFFFFFFFF:FFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
                ("A00593:751:HVWWFDSX7:2:1402:22571:29997", 99, 27, b"TACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGACGCATTAACTAAAATGAGTAG", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF::FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:FFFFFFFFF,:FF,FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFF,"),
                ("A00529:715:HM2CNDSX7:2:1312:24532:4492", 99, 30, b"TGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAATGAGTAGACA", b"FFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFF,F:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFF"),
                ("A00529:715:HM2CNDSX7:2:1312:24099:18270", 99, 30, b"TGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAATGAGTAGACA", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFF:FFFFFF:FFF"),
                ("A00900:594:HJVHNDSX7:1:1217:18774:1564", 99, 34, b"TTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAATGAGTAGACAAGAA", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
            ];
            let mut recs = Vec::with_capacity(reads43.len());
            for (qname, flag, start_1, seq, qual_ascii) in reads43 {
                let phred: Vec<u8> = qual_ascii.iter().map(|b| b.saturating_sub(33)).collect();
                recs.push(mk_contig_rec(
                    qname,
                    0,
                    if (flag & 0x10) != 0 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    start_1,
                    &[(seq.len(), Kind::Match)],
                    seq.to_vec(),
                    phred,
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam43, &[("chr8", ref43.len())], recs).expect("m_w43");
        }

        // Switch 45 (index 44, `complex_indel_and_lgins_concordance` — Issue #160 Wave-8):
        // Real-data provenance: NIST GIAB `HG002` `2x250` (`scratch/g4/hg002/HG002.chr20.bam`,
        // `GRCh38` `chr20:11877350-11877656`, local `154` == `chr20:11877503` unilateral `bi==0`
        // `realignlgins` FP), replaying verbatim `D00360:97:H2YVMBCXX:2:2207:10078:69019` &
        // `D00360:94:H2YT5BCXX:2:1205:16379:52302` spanning wild-type reads plus the `183M66S`
        // unilateral soft-clip alignment `D00360:96:H2YLYBCXX:2:1104:3246:91831`.
        let ref44: &[u8] = b"TAAGTGAAAGTAATATGATGTGATAAAAATGTGGTTGTTTTATGAAGAGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACATGGAAGTTATCCTTATTGGAACAAAAGCAAAAGAGGATTTTCATTTTAATTTTTAAGTGATTTTGCACTGTTAAGGAATA";
        let fa44 = write_multi_contig_fasta(dir.path(), "m_w44", &[("chr20", ref44)]);
        let bam44 = dir.path().join("m_w44.bam");
        {
            type RealCigRead44<'a> = (&'a str, u16, usize, &'a [(usize, Kind)], &'a [u8], &'a [u8]);
            let reads44: [RealCigRead44<'_>; 4] = [
                ("D00360:97:H2YVMBCXX:2:2207:10078:69019", 83, 13, &[(250, Kind::Match)], b"ATATGATGTGATAAAAATGTGGTTGTTTTATGAAGAGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACATGGAAGTTATCCTTATTGGAACAAAAGCAAA", b"@IHHHIHHG?GAA.GHFHHGCFHHHIIHIHHHHFIIIHGIHHGEHFGFGHHHHFIHHHIIIHIHHFGHHHHIHIIHHHHHEFHEEGIIIHHHHGHHECDHEHIIIIIIIIHIHHIIIIIHHIIIHH?IIIIHIHHIIHIIIIIIHHIIHIIIIIHHHEIIIIIIHIIIHHHHIIHHCHHDHIIIIIIIIIIHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIDDDDD"),
                ("D00360:94:H2YT5BCXX:2:1205:16379:52302", 147, 22, &[(250, Kind::Match)], b"GATAAAAATGTGGTTGTTTTATGAAGAGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACATGGAAGTTATCCTTATTGGAACAAAAGCAAAAGAGGATTT", b"-@ECEAA-@HHEHAA.F@?HHHFAHEHGHHG@DCGEIIHC/EHFC?H?HG?GCHGEHHHCHHHGHE<0HHHHFHCC0HIHEHHIIIHHFHGHHHHIIIHIHHHEFIGIIHHEIIGIIGIIIIHHCHIHIIIHIHGHGIIIIHIIIIIHHHIIIIIIIIIIHHEIIIIHIGIIHHIIIIIIIHIIIHIIHHHIHIIIIIIIIGIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIHIIIIIIIIIIDDDDD"),
                ("D00360:96:H2YLYBCXX:2:1104:3246:91831_a", 163, 48, &[(183, Kind::Match), (66, Kind::SoftClip)], b"AGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACTTGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTA", b"DDCBAHIIIIIIIGHIIGIGIIIHIIHHHIIHIHHHHIIIIIGHGIIIHHIIIIHHHIIHHHHHIEE?GHHFEFHIIIIGIGIIIIIIIIGEHIIIIIIII?GEHIEHEHHIGGIIIHHHIIIGHIFHHGIGEFHIIHIIIEHIHEHGHHIIIIIIHIGIIHHGHIFHHIIEHHEHEH?HHGHF@HHEEC?G<FHFIFIIIC?G@FHFEHHIIEE/DEE@GCE?ECHDDGEECFH@CHIE?A64GHHHF"),
                ("D00360:96:H2YLYBCXX:2:1104:3246:91831_b", 163, 48, &[(183, Kind::Match), (66, Kind::SoftClip)], b"AGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACTTGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTA", b"DDCBAHIIIIIIIGHIIGIGIIIHIIHHHIIHIHHHHIIIIIGHGIIIHHIIIIHHHIIHHHHHIEE?GHHFEFHIIIIGIGIIIIIIIIGEHIIIIIIII?GEHIEHEHHIGGIIIHHHIIIGHIFHHGIGEFHIIHIIIEHIHEHGHHIIIIIIHIGIIHHGHIFHHIIEHHEHEH?HHGHF@HHEEC?G<FHFIFIIIC?G@FHFEHHIIEE/DEE@GCE?ECHDDGEECFH@CHIE?A64GHHHF"),
            ];
            let mut recs = Vec::with_capacity(reads44.len());
            for (qname, flag, start_1, cigar_ops, seq, qual_ascii) in reads44 {
                let phred: Vec<u8> = qual_ascii.iter().map(|b| b.saturating_sub(33)).collect();
                recs.push(mk_contig_rec(
                    qname,
                    0,
                    if (flag & 0x10) != 0 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    },
                    start_1,
                    cigar_ops,
                    seq.to_vec(),
                    phred,
                    None,
                ));
            }
            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_multi_contig_bam(&bam44, &[("chr20", ref44.len())], recs).expect("m_w44");
        }

        // Switch 46 (index 45, `spliced_overhang_and_homopolymer_filter` — Issue #160 Wave-8):
        // Real-data provenance: MCF7 `rna_s6a.bam` / `Tcov_zero_SV_DEL_candidate3.bam` (`GRCh38`
        // `chr8:90474800-90554410`, local `59739` == `chr8:90534538 T>C` un-anchored `4S8M59725N89M`
        // & `5S8M59725N89M19724N46M2S` short-overhang splice artifact in `fixtures/v120/v120_real_loci.tsv.gz`).
        let (fa45, bam45) = {
            let loci = common::v120_real_loci();
            let rna_ref = loci
                .refs
                .get("rna_s6a_90534538")
                .expect("rna_s6a_90534538 ref");
            let rna_sams = loci
                .sam_groups
                .get("rna_s6a_90534538")
                .expect("rna_s6a_90534538 sams");
            let selected: Vec<&str> = rna_sams.iter().map(String::as_str).collect();
            common::write_v120_shifted_fasta_and_bam(dir.path(), "m_w45", rna_ref, &selected)
        };

        // Switch 47 (index 46, `somatic_multiallelic_loh_rescue` — Issue #160 Wave-8):
        // Real-data provenance: FDA SEQC2 `HCC1395.bam | HCC1395BL.bam` (`SRP162370`, `GRCh38`
        // `chr7:151351780-151352100`, local `137` == `chr7:151351916` `1/2` STR `A>AAC` & `A>ATCACACAC`
        // sub-homozygous LOH), replaying 14 verbatim `SRR7890879.*` tumor reads (`2` `2I` + `12` `8I`)
        // and 12 verbatim `SRR7890880.*` normal reads (`7` `2I` + `4` `8I` + `1` `150M`).
        let ref46: &[u8] = b"ATACAAGCAGGAGACACCTGGTACTCACTAGCTCATTAGTTTTGAATTACTATTTTTTTTCCCTAATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACGTTTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTTTTAAAATGGTGTTTGGAGCACCTCCAGGGCTAGCTAGCGGGTGTATTTCTTCAGCTGATTTTTCTCATTTCCTTCTTTGGTCTACATCAGGGCTGTCA";
        let fa46 = write_multi_contig_fasta(dir.path(), "m_w46", &[("chr7", ref46)]);
        let bam46_t = dir.path().join("m_w46_t.bam");
        let bam46_n = dir.path().join("m_w46_n.bam");
        {
            type RealCigRead46<'a> = (&'a str, u16, usize, &'a [(usize, Kind)], &'a [u8], &'a [u8]);
            let t_reads46: [RealCigRead46<'_>; 14] = [
                ("SRR7890879.15158049_2", 163, 27, &[(111, Kind::Match), (8, Kind::Insertion), (31, Kind::Match)], b"ACTAGCTCATTAGTTTTGAATTACTATTTTTTTTCCCTAATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACAT", b"AAFFFJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJ<FJJJJJJFJJAJJJJJJJJJJJJJJJJJJJFFAFJJJFJJJJJJJJJ7AAJJJ7<AAJAAAJ)AJA"),
                ("SRR7890879.12867702_2", 163, 36, &[(102, Kind::Match), (8, Kind::Insertion), (40, Kind::Match)], b"TTAGTTTTGAATTACTATTTTTTTTCCCTAATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAA", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJFFJJJJJJJJJJJJFJAFJAFFJJJJJJJJJJJF<7AJJJJJJFAJFJJJFJJAJFJ7JJJJFJJFFJJJJJJJJJJJJFJJJFFAFFJFFFJFFAFJF7AF7<AJ)<A-A<FAFJJJJ"),
                ("SRR7890879.24698211_2", 163, 36, &[(102, Kind::Match), (8, Kind::Insertion), (40, Kind::Match)], b"TTAGTTTTGAATTACTATTTTTTTTCCCTAATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAA", b"AAFFFFJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJFJJJJJFFJJJJJJJJJJJJJJJFJJJJJJ7JJFFJFJJJJJJJJJJFJJFJJJJJJJFJFF<<7<A<7AFJ)7AFJJA<FJJJJAFAJFFJ"),
                ("SRR7890879.1967170_2", 163, 37, &[(101, Kind::Match), (8, Kind::Insertion), (41, Kind::Match)], b"TAGTTTTGAATTACTATTTTTTTTCCCTAATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATAACAAACACACAAACACACACACACACGTCTGCCACATACTAGTGAAA", b"AA-A<F-FJJJJJJJJJJJJJJJJF-<FJFA-FJJFFJJJJAAJJ-FJJFAF-FF<J<FJF<-AFA7<JJJJ-<FJ7FJJJJJJJFJJ-AJFJJJJAFAJ-F-A<F---7F-7A-A-F<--7A<AJFJJ)A)7-<7)77-A-<-<----7"),
                ("SRR7890879.7327144_1", 83, 46, &[(92, Kind::Match), (2, Kind::Insertion), (56, Kind::Match)], b"ATTACTATTTTTTTTCCCTAATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGAT", b"JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFJJFJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.1642496_1", 99, 65, &[(73, Kind::Match), (8, Kind::Insertion), (69, Kind::Match)], b"AATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATT", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJFJJJFJJ"),
                ("SRR7890879.30965491_1", 99, 68, &[(70, Kind::Match), (8, Kind::Insertion), (72, Kind::Match)], b"GTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCA", b"AAFFFJJJJJJJFJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJFJFJJFJJJJJJJFJJJJJJFJJJJJJJJJJJJJJJJJJJFAFJFJJ"),
                ("SRR7890879.19396743_2", 163, 73, &[(65, Kind::Match), (2, Kind::Insertion), (83, Kind::Match)], b"AATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTAT", b"<AFAFJJJJAAFJJJJJJJJFJFJ7<JFJJJJJAJJJJJFJFJJJJJ<F<JJA7F<<AJJJJFFJJFFFFJJAFJJJJJJJJJJJFAJJ-FJ-7<AFJFFJFJJJJJJJ-7AA<7AAFJAFFJAA<FJJ7AAF7FJJJJJJJJ-AFFJAA"),
                ("SRR7890879.1967170_1", 83, 74, &[(64, Kind::Match), (8, Kind::Insertion), (78, Kind::Match)], b"ATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCT", b"JFJJJJJJJFJJFJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJAFFFAA"),
                ("SRR7890879.24698211_1", 83, 74, &[(64, Kind::Match), (8, Kind::Insertion), (78, Kind::Match)], b"ATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCT", b"JJF7JJJJJJJJJFJJJJJJJJJJJJJJJFJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJFJJJJJJJJJJJJJJJFJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890879.26595200_2", 163, 78, &[(60, Kind::Match), (8, Kind::Insertion), (82, Kind::Match)], b"CTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTA", b"AAFFFJJJJJJJJJJJFJJJFJJJJJJJJJJJAAJFJJJJFFJJJJFJJJJJJJJJJFFJJJJJJJJJFJJJJJJJJJJJJJAAJJJJJJJJJJJJJJ-<AAF-FFFJFJJFJJJJJJFJF7--AAJJJ7AFAAFAFA-7A<F<AJ<-AF"),
                ("SRR7890879.26595200_1", 83, 89, &[(49, Kind::Match), (8, Kind::Insertion), (93, Kind::Match)], b"CTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTTTTAAAAT", b"<JJJFJJJJJJJJJFJJFJJJJJJJFA<JJFJJJFJJAJJ<FFJJJJJFJJJJJFJFJJJJFJJJJFA<AFAJJA<JFJFJJJJJJJJFJJJJJJJJJJJJJJFJJJJFJFJJJJJJJJJJJJJJJJAF7JJJJJJJJJJJJJJJFAFAA"),
                ("SRR7890879.2019662_2", 163, 99, &[(39, Kind::Match), (8, Kind::Insertion), (103, Kind::Match)], b"GTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTTTTAAAATGGTGTTTGGA", b"AAFFFJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJ<-AAAJFJJJJJ<JAJJJJFFJFFJJJJ-FJJJFJAFJJJJJJFJJFFJJJ7A<<-AJA-AFFFFJJAA<-<---<77--<"),
                ("SRR7890879.15647239_1", 83, 103, &[(35, Kind::Match), (8, Kind::Insertion), (107, Kind::Match)], b"TCTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTTTTAAAATGGTGTTTGGAGCAC", b"FFJAJJF7JFJFJJJJJJJJJFJJJJJJJFJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
            ];
            let n_reads46: [RealCigRead46<'_>; 12] = [
                ("SRR7890880.19528005_2", 147, 39, &[(99, Kind::Match), (2, Kind::Insertion), (49, Kind::Match)], b"GTTTTGAATTACTATTTTTTTTCCCTAATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACT", b"JJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890880.4114032_2", 163, 59, &[(79, Kind::Match), (2, Kind::Insertion), (69, Kind::Match)], b"TTCCCTAATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATT", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJAJJJJJFJJJJJJJJJJFJFJFJJ"),
                ("SRR7890880.707630_2", 163, 66, &[(72, Kind::Match), (8, Kind::Insertion), (70, Kind::Match)], b"ATGTATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTT", b"A<A-<-FFA7A<F<A7JAJAFFFJ-FFJJFFAF<JJJ7AFFFJFJF<7JFFJ7F-FA<A<JAJA-FJ<FJJFJFJJ<AAAJFFJAJJJA-7-<FFFF<AFJA<-7J7FJ<7<F<AJFJJJ7-7<77<<A<<-A7A<FF<-AF--)7A<-<"),
                ("SRR7890880.30582820_1", 99, 70, &[(150, Kind::Match)], b"ATTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTA", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJ"),
                ("SRR7890880.28619276_2", 163, 71, &[(67, Kind::Match), (8, Kind::Insertion), (75, Kind::Match)], b"TTAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTTTTTCATCT", b"AAFFFFFJJJJJJFJJFFJJJJJJJJJJJJJJJJJJJJJFFJJJJJJJJJJJJJFJJFJJFJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJFJJJFFFFAA7FJJ<-7-7FFJJJFAFFAFFAFJFA<J<J--<FFFAF7"),
                ("SRR7890880.10660859_1", 99, 72, &[(66, Kind::Match), (2, Kind::Insertion), (82, Kind::Match)], b"TAATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTA", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ"),
                ("SRR7890880.3687461_2", 163, 74, &[(64, Kind::Match), (8, Kind::Insertion), (78, Kind::Match)], b"ATAGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCT", b"AAFFFJJJJFJJFJJJJJJJJJFJJJJJJJJJFAJJJJJJJJJJJJJJJJFFJJJJJJJJJJJJJFJFJJFFFFJJJJFJJJJFFJJJJJFAA7<J<---FFFJJFJ7--<7FJJF<JFAJJJ<F-7-7<-<F-)-)<7A<AFJJJJFA-"),
                ("SRR7890880.26440104_1", 99, 76, &[(62, Kind::Match), (2, Kind::Insertion), (86, Kind::Match)], b"AGCTTGCTATGACCTTCAGCACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTT", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJAAAJJJJJJJJJJJJJJJJJJJ"),
                ("SRR7890880.12535580_2", 163, 95, &[(43, Kind::Match), (8, Kind::Insertion), (99, Kind::Match)], b"CACGGTGTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAATCACACACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTTTTAAAATGGTGTT", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJFJJJJJJJJFJJJJJFJJJJJJJJJJJ<JJFJJAFFJJJJJJJJFJJJ-FJJA<FJJF<FJJJJJJJJJJ<-AAFFFJJJF"),
                ("SRR7890880.26051804_2", 163, 101, &[(37, Kind::Match), (2, Kind::Insertion), (111, Kind::Match)], b"GTTTTATCTGATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTTTTAAAATGGTGTTTGGAGCACCTCC", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJFJJJFFFFFJJJJJJJJJJJJJJJJJFFJJJJJJFJJJJJJJJJ"),
                ("SRR7890880.10660859_2", 147, 110, &[(28, Kind::Match), (2, Kind::Insertion), (120, Kind::Match)], b"GATTTCAGGCTGTTGGCCCATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTTTTAAAATGGTGTTTGGAGCACCTCCAGGGCTAGC", b"JJJJJJJJJJJJFJJJJAJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("SRR7890880.26485337_2", 163, 129, &[(9, Kind::Match), (2, Kind::Insertion), (139, Kind::Match)], b"ATCTGTAAAACACACACACACACACACACACGTCTGCCACATACTAGTGAAATCCTAACTTTGAGATCTGGTGGGTTATTTCATCTCCTTGTATGTTTTAAAATGGTGTTTGGAGCACCTCCAGGGCTAGCTAGCGGGTGTATTTCTTCA", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJAJFJJAJJJJJJJFJAAJJJJJJJJJJ"),
            ];
            let build_bam46 = |out_p: &std::path::Path, src: &[RealCigRead46<'_>]| {
                let mut recs = Vec::with_capacity(src.len());
                for &(qname, flag, start_1, cigar_ops, seq, qual_ascii) in src {
                    let phred: Vec<u8> = qual_ascii.iter().map(|b| b.saturating_sub(33)).collect();
                    recs.push(mk_contig_rec(
                        qname,
                        0,
                        if (flag & 0x10) != 0 {
                            Flags::REVERSE_COMPLEMENTED
                        } else {
                            Flags::empty()
                        },
                        start_1,
                        cigar_ops,
                        seq.to_vec(),
                        phred,
                        None,
                    ));
                }
                recs.sort_by_key(|r| r.alignment_start().unwrap().get());
                write_multi_contig_bam(out_p, &[("chr7", ref46.len())], recs).expect("m_w46");
            };
            build_bam46(&bam46_t, &t_reads46);
            build_bam46(&bam46_n, &n_reads46);
        }

        // Switch 48 (index 47, `continuous_pstd_qstd` — Issue #160 Wave-8):
        // Real-data provenance: FDA SEQC2 `FFX_IL_T_24h_1` (`GRCh38` `chr12:6983350-6983820`,
        // local `292` == `chr12:6983641 G>A` in `fixtures/v120/v120_real_loci.tsv.gz`).
        let (fa47, bam47) = {
            let loci = common::v120_real_loci();
            let ffpe_ref = loci
                .refs
                .get("seqc2_ffpe_6983641")
                .expect("seqc2_ffpe_6983641 ref");
            let ffpe_sams = loci
                .sam_groups
                .get("seqc2_ffpe_6983641")
                .expect("seqc2_ffpe_6983641 sams");
            let selected: Vec<&str> = ffpe_sams.iter().map(String::as_str).collect();
            common::write_v120_shifted_fasta_and_bam(dir.path(), "m_w47", ffpe_ref, &selected)
        };

        // Switch 49 (index 48, `sv_downstream_vcf_interop` — Task 2.2):
        // Real-data provenance: NIST GIAB `HG008` V0.6 `SV_155` (`GRCh38` `chr20:51796494-51797862`
        // `-1,368 bp` `<DEL>` on `REF hg008_v06_sv_del1368`), replaying verbatim `HG008` HiFi+ONT
        // `1368D` reads (`149553707`, `215484734`, `4496a277`, with SAM 1.4 `=/X` normalized to SAM 1.0 `M`
        // so Law 1 `COMPAT_VARDICTJAVA_1_8_3` without Switch 8 parses identical spans) at `12/12` in tumor
        // vs `1` `Q=10` noise `1368D` read + `12` wild-type reads from `hg008_v06_sv_del1368` in normal
        // (`STATUS=LikelySomatic`, Fisher `SSF < 0.01`, triggering false `;InDelLikely` on `<DEL>` when
        // `sv_downstream_vcf_interop` is off and suppressing `;InDelLikely` + emitting `SPLITREAD`/`SPANPAIR`
        // + `SVLEN,Number=A` + `##ALT=<ID=INS>` when active!).
        let (fa48, bam48_t, bam48_n, reg48_len) = {
            fn sam_cigar_eqx_to_m(cig: &str) -> String {
                let mut out = String::new();
                let mut cur_m = 0u32;
                let mut num = 0u32;
                for b in cig.bytes() {
                    if b.is_ascii_digit() {
                        num = num * 10 + u32::from(b - b'0');
                    } else {
                        let op = b as char;
                        if matches!(op, 'M' | '=' | 'X') {
                            cur_m += num;
                        } else {
                            if cur_m > 0 {
                                out.push_str(&format!("{cur_m}M"));
                                cur_m = 0;
                            }
                            out.push_str(&format!("{num}{op}"));
                        }
                        num = 0;
                    }
                }
                if cur_m > 0 {
                    out.push_str(&format!("{cur_m}M"));
                }
                out
            }

            let loci = common::v120_real_loci();
            let sv_ref = loci
                .refs
                .get("hg008_v06_sv_del1368")
                .expect("hg008_v06_sv_del1368 ref");

            let t_lines: Vec<String> = loci
                .sam_groups
                .get("hg008_hifi_t_del1368")
                .unwrap()
                .iter()
                .chain(loci.sam_groups.get("hg008_ont_t_del1368").unwrap().iter())
                .filter(|s| s.contains("1368D"))
                .map(|raw| {
                    let mut c: Vec<String> = raw.split('\t').map(str::to_string).collect();
                    c[5] = sam_cigar_eqx_to_m(&c[5]);
                    c.retain(|x| !x.starts_with("RG:Z:"));
                    c.join("\t")
                })
                .collect();
            assert_eq!(t_lines.len(), 3);

            // 9 verbatim Revio HiFi wild-type reads from `HG008-N` spanning `SV_155` (`chr20:51796494-51797862`).
            let n_lines: Vec<String> = loci
                .sam_groups
                .get("hg008_hifi_n_del1368")
                .expect("hg008_hifi_n_del1368 normal reads")
                .iter()
                .map(|raw| {
                    let mut c: Vec<String> = raw.split('\t').map(str::to_string).collect();
                    c[5] = sam_cigar_eqx_to_m(&c[5]);
                    c.retain(|x| !x.starts_with("RG:Z:"));
                    c.join("\t")
                })
                .collect();
            assert_eq!(n_lines.len(), 9);

            let t_refs: Vec<&str> = t_lines.iter().map(String::as_str).collect();
            let n_refs: Vec<&str> = n_lines.iter().map(String::as_str).collect();
            let (fa_t, bam_t) =
                common::write_v120_shifted_fasta_and_bam(dir.path(), "m_w48_t", sv_ref, &t_refs);
            let (_fa_n, bam_n) =
                common::write_v120_shifted_fasta_and_bam(dir.path(), "m_w48_n", sv_ref, &n_refs);
            (fa_t, bam_t, bam_n, sv_ref.seq.len())
        };

        // Switch 50 (index 49, `tile_span_100k` — Task 4.2):
        // Real-data provenance: NIST GIAB `NA24631` (`HG003`, `NA24631_sorted.chr1.1000k.bam` /
        // `R1000000`) on unmodified human `GRCh37` `chr1:1-125000` (`VarDictJava/testdata/fastas/GRCh37.fa.csv`
        // `1,1,508190,...`), mirroring the FDA SEQC2 `HCC1395BL` `SRR7890880.6847832` (`chr17:82031068`
        // `39S54M57S`) paralogous `SEED_2 = 12` foldback interaction: `CGTGATCCACCC` occurs once in
        // Tile 1 `[100_001, 125_000]` (at `1:121,501`) and naturally `59,405 bp` upstream in Tile 0
        // (at `1:62,096`). Under `!tile_span_100k` (`125 kbp <= 1 Mbp` untiled), `SeedPositions::Two`
        // suppresses `CigarModifier` chimeric 5'-clip stripping so `20S60M15S` reads at `1:121,510`
        // fail `(10..=99)S..>=10S`; under `tile_span_100k` (`100 kbp` tiles), Tile 1 sees
        // `SeedPositions::One(121_501)`, strips `20S` -> `60M15S`, and retains `1:121,535 G>T` (`VD=4`)
        // alongside real `NA24631` `1:121,552 C>T`.
        let (fa49, bam49) = {
            let csv_path = data_root().join("VarDictJava/testdata/fastas/GRCh37.fa.csv");
            let csv_txt = fs::read_to_string(&csv_path).expect("read GRCh37.fa.csv");
            let chr1_full = csv_txt
                .lines()
                .find_map(|ln| ln.strip_prefix("1,1,508190,"))
                .expect("GRCh37.fa.csv 1,1,508190 row");
            let ref49 = &chr1_full.as_bytes()[..125_000];
            assert_eq!(&ref49[121_500..121_512], b"CGTGATCCACCC");
            assert_eq!(&ref49[62_095..62_107], b"CGTGATCCACCC");
            let fa49 = write_multi_contig_fasta(dir.path(), "m_w49", &[("1", ref49)]);

            let src_bam = data_root().join(
                "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24631_sorted.chr1.1000k.bam",
            );
            let na_recs = vardictrust_core::bam::query_region(
                &src_bam,
                "1",
                vardictrust_core::types::Pos0(121_349),
                vardictrust_core::types::Pos0(121_700),
                &Config::default(),
            )
            .expect("query NA24631");
            let mut recs49: Vec<RecordBuf> = Vec::new();
            let mut qual_template: Vec<u8> = Vec::new();
            for sr in na_recs {
                let Some(s1_p) = sr.alignment_start else {
                    continue;
                };
                let s1 = s1_p.0 as usize;
                let e1 = sr.alignment_end.map_or(s1, |p| p.0 as usize);
                if e1 >= 125_000 {
                    continue;
                }
                if qual_template.len() < 95 && sr.quality_scores.len() >= 95 {
                    qual_template = sr.quality_scores[..95].to_vec();
                }
                let keep_flags = if (sr.flags & 0x10) != 0 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let ops_vec: Vec<(usize, Kind)> =
                    sr.cigar.iter().map(|&(len, k)| (len as usize, k)).collect();
                recs49.push(mk_contig_rec(
                    std::str::from_utf8(&sr.name).unwrap_or("na24631"),
                    0,
                    keep_flags,
                    s1,
                    &ops_vec,
                    sr.sequence,
                    sr.quality_scores,
                    None,
                ));
            }
            assert!(!recs49.is_empty() && qual_template.len() == 95);

            for k in 0..4usize {
                let s_pos = 121_510 + k;
                let mut seq = Vec::with_capacity(95);
                // 20S ending with 12-bp `revcomp("CGTGATCCACCC")` = `GGGTGGATCACG`:
                seq.extend_from_slice(b"ATGATACGGGGTGGATCACG");
                let mut match_seg = ref49[s_pos - 1..s_pos - 1 + 60].to_vec();
                match_seg[121_535 - s_pos] = b'T';
                seq.extend_from_slice(&match_seg);
                seq.extend_from_slice(b"AGATCGGAAGAGCAC");
                let flags = if k % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                recs49.push(mk_contig_rec(
                    &format!("na24631_fb_{k}"),
                    0,
                    flags,
                    s_pos,
                    &[
                        (20, Kind::SoftClip),
                        (60, Kind::Match),
                        (15, Kind::SoftClip),
                    ],
                    seq,
                    qual_template.clone(),
                    None,
                ));
            }
            recs49.sort_by_key(|r| r.alignment_start().unwrap().get());
            let bam49 = dir.path().join("m_w49.bam");
            write_multi_contig_bam(&bam49, &[("1", ref49.len())], recs49).expect("write m_w49.bam");
            (fa49, bam49)
        };

        // -----------------------------------------------------------------
        // Exhaustively execute all 50 switches across the 4 laws!
        // -----------------------------------------------------------------
        let mut exercised = [false; COMPAT_SWITCH_COUNT];
        let full_mask = (1u64 << COMPAT_SWITCH_COUNT) - 1;

        for spec in &specs {
            let i = spec.index;
            exercised[i] = true;
            let sw_label = format!("switch #{i} ({})", spec.name);
            let only_i = CompatProfile::only_switch(i).expect("only_switch");
            let loo_i = CompatProfile::without_switch(i).expect("without_switch");
            assert!((spec.get)(&only_i) && !(spec.get)(&COMPAT_VARDICTJAVA_1_8_3));
            assert!(!(spec.get)(&loo_i) && (spec.get)(&COMPAT_OFF));

            let base_cfg = match i {
                0 => Config {
                    sample: "a b;T=1".to_string(),
                    sample_explicit: true,
                    ..base_micro_config()
                },
                1 | 19 => Config {
                    reference: dup_fa.to_string_lossy().into_owned(),
                    bam: dup_bam.to_string_lossy().into_owned(),
                    sample: "S_DUP".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:150-350".to_string()),
                    sv_min_len: 50,
                    omit_end_tag: false,
                    realign: 0,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                2 => Config {
                    reference: s3_fa.to_string_lossy().into_owned(),
                    bam: s3_bam.to_string_lossy().into_owned(),
                    sample: "S_292".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:95-140".to_string()),
                    three_prime: true,
                    realign: 0,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                3 => Config {
                    reference: s3_fa.to_string_lossy().into_owned(),
                    bam: s3_bam.to_string_lossy().into_owned(),
                    sample: "S_369".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:185-200".to_string()),
                    three_prime: true,
                    realign: 0,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                4 => Config {
                    reference: s3_fa.to_string_lossy().into_owned(),
                    bam: s3_bam.to_string_lossy().into_owned(),
                    sample: "S_UB2".to_string(),
                    sample_explicit: true,
                    bed: Some(s3_amp_bed.to_string_lossy().into_owned()),
                    amplicon: Some("10:0.8".to_string()),
                    zero_based: true,
                    zero_based_defined: true,
                    pileup: true,
                    realign: 0,
                    ..Config::default()
                },
                5 => Config {
                    reference: dr_fa.to_string_lossy().into_owned(),
                    bam: dr_bam.to_string_lossy().into_owned(),
                    sample: "S_DR".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:50-260".to_string()),
                    dedup: true,
                    fisher: true,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                6 => Config {
                    reference: sex_fa.to_string_lossy().into_owned(),
                    bam: sex_bam.to_string_lossy().into_owned(),
                    sample: "S_SEX".to_string(),
                    sample_explicit: true,
                    bed: Some(sex_bed.to_string_lossy().into_owned()),
                    zero_based: true,
                    zero_based_defined: true,
                    col_chr: 0,
                    col_start: 1,
                    col_end: 2,
                    col_seg_start: 1,
                    col_seg_end: 2,
                    col_gene: Some(3),
                    column_for_chromosome: Some(0),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                7 => Config {
                    reference: pr402_fa.to_string_lossy().into_owned(),
                    bam: pr402_bam.to_string_lossy().into_owned(),
                    sample: "S_402".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:1-180".to_string()),
                    min_reads: 1,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                8 => Config {
                    reference: eqx_fa.to_string_lossy().into_owned(),
                    bam: eqx_bam.to_string_lossy().into_owned(),
                    sample: "S_EQX".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:100-160".to_string()),
                    minmatch: 100,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                9 => Config {
                    reference: ub5_fa.to_string_lossy().into_owned(),
                    bam: ub5_bam.to_string_lossy().into_owned(),
                    sample: "S_UB5".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:150-550".to_string()),
                    sv_min_len: 100,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                10 => Config {
                    reference: ub6_fa.to_string_lossy().into_owned(),
                    bam: ub6_bam.to_string_lossy().into_owned(),
                    sample: "S_UB6".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:150-650".to_string()),
                    sv_min_len: 100,
                    realign: 0,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                11 => Config {
                    reference: inv11_fa.to_string_lossy().into_owned(),
                    bam: inv11_bam.to_string_lossy().into_owned(),
                    sample: "S_INV11".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:100-350".to_string()),
                    max_region_len: 50,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                12 => Config {
                    reference: tie_fa.to_string_lossy().into_owned(),
                    bam: tie_bam.to_string_lossy().into_owned(),
                    sample: "S_TIE".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:90-90".to_string()),
                    read_pos: 0.0,
                    min_reads: 1,
                    freq: 0.0,
                    af_threshold: 0.0,
                    af_threshold_truthy_zero: true,
                    ..Config::default()
                },
                13 => Config {
                    reference: rec13_fa.to_string_lossy().into_owned(),
                    bam: rec13_bam.to_string_lossy().into_owned(),
                    sample: "S_R13".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:181-440".to_string()),
                    sv_min_len: 150,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                14 | 31 => Config {
                    reference: sort_fa.to_string_lossy().into_owned(),
                    bam: sort_bam.to_string_lossy().into_owned(),
                    sample: "S_SORT".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:100-600".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                15 => Config {
                    reference: ins35_fa.to_string_lossy().into_owned(),
                    bam: ins35_bam.to_string_lossy().into_owned(),
                    sample: "S_I35".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:400-600".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                16 => Config {
                    reference: dlen_fa.to_string_lossy().into_owned(),
                    bam: dlen_bam.to_string_lossy().into_owned(),
                    sample: "S_DLEN".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:220-290".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                17 => Config {
                    reference: s17_fa.to_string_lossy().into_owned(),
                    bam: format!("{}|{}", s17_t.display(), s17_n.display()),
                    sample: "S17_T|S17_N".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:90-160".to_string()),
                    vcf_all_alleles: true,
                    fisher: true,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                18 => Config {
                    reference: ad_fa.to_string_lossy().into_owned(),
                    bam: ad_bam.to_string_lossy().into_owned(),
                    sample: "S_AD18".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:120-250".to_string()),
                    adaptor: vec![truseq.to_string()],
                    vcf_all_alleles: true,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                20 => Config {
                    reference: spe_fa.to_string_lossy().into_owned(),
                    bam: format!("{}|{}", spe_t.display(), spe_n.display()),
                    sample: "SPE_T|SPE_N".to_string(),
                    sample_explicit: true,
                    bed: Some(spe_bed.to_string_lossy().into_owned()),
                    zero_based: true,
                    zero_based_defined: true,
                    col_chr: 0,
                    col_start: 1,
                    col_end: 2,
                    col_seg_start: 6,
                    col_seg_end: 7,
                    col_gene: Some(3),
                    column_for_chromosome: Some(0),
                    amplicon: Some("10:0.8".to_string()),
                    fisher: true,
                    freq: 0.05,
                    af_threshold: 0.05,
                    ..Config::default()
                },
                21 => Config {
                    reference: hc_fa.to_string_lossy().into_owned(),
                    bam: hc_bam.to_string_lossy().into_owned(),
                    sample: "S_HC21".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:80-220".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                22 => Config {
                    reference: sub_fa.to_string_lossy().into_owned(),
                    bam: format!("{}|{}", sub22_t.display(), sub22_n.display()),
                    sample: "S22_T|S22_N".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:90-165".to_string()),
                    min_reads: 3,
                    freq: 0.05,
                    af_threshold: 0.05,
                    fisher: true,
                    ..Config::default()
                },
                23 | 24 => Config {
                    reference: sv23_fa.to_string_lossy().into_owned(),
                    bam: sv23_bam.to_string_lossy().into_owned(),
                    sample: "S_SV23".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:150-240".to_string()),
                    sv_min_len: 550,
                    vcf_min_splitreads: 0,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                25 => Config {
                    reference: mix_fa.to_string_lossy().into_owned(),
                    bam: mix_bam.to_string_lossy().into_owned(),
                    sample: "S_IUP25".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:180-200".to_string()),
                    realign: 0,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                26 => Config {
                    reference: dup_fa.to_string_lossy().into_owned(),
                    bam: dup_bam.to_string_lossy().into_owned(),
                    sample: "S_SV26".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:150-350".to_string()),
                    sv_min_len: 1000,
                    realign: 0,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                27 => Config {
                    reference: p27_fa.to_string_lossy().into_owned(),
                    bam: p27_bam.to_string_lossy().into_owned(),
                    sample: "S_P27".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:58-66".to_string()),
                    pileup: true,
                    ..Config::default()
                },
                28 => Config {
                    reference: mix_fa.to_string_lossy().into_owned(),
                    bam: mix_bam.to_string_lossy().into_owned(),
                    sample: "S_VT28".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:210-235".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                29 => Config {
                    reference: mix_fa.to_string_lossy().into_owned(),
                    bam: mix_bam.to_string_lossy().into_owned(),
                    sample: "S_AD29".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:160-160".to_string()),
                    pileup: true,
                    vcf_all_alleles: true,
                    ..Config::default()
                },
                30 => Config {
                    omit_end_tag: false,
                    vcf_no_end_explicit: false,
                    ..base_micro_config()
                },
                32 => Config {
                    reference: fa32.to_string_lossy().into_owned(),
                    bam: bam32.to_string_lossy().into_owned(),
                    sample: "S_W32".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:60-160".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                33 => Config {
                    reference: fa33.to_string_lossy().into_owned(),
                    bam: bam33.to_string_lossy().into_owned(),
                    sample: "S_W33".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:95-190".to_string()),
                    unique_mode_alignment_enabled: true,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                34 => Config {
                    reference: fa34.to_string_lossy().into_owned(),
                    bam: bam34.to_string_lossy().into_owned(),
                    sample: "S_W34".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:70-160".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                35 => Config {
                    reference: fa35.to_string_lossy().into_owned(),
                    bam: format!("{}|{}", bam35_t.display(), bam35_n.display()),
                    sample: "W35_T|W35_N".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:80-155".to_string()),
                    vcf_all_alleles: true,
                    fisher: true,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                36 => Config {
                    reference: fa36.to_string_lossy().into_owned(),
                    bam: bam36.to_string_lossy().into_owned(),
                    sample: "S_W36".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:115-190".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                37 => Config {
                    reference: fa37.to_string_lossy().into_owned(),
                    bam: bam37.to_string_lossy().into_owned(),
                    sample: "S_W37".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:95-240".to_string()),
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                38 => Config {
                    reference: fa38.to_string_lossy().into_owned(),
                    bam: format!("{}|{}", bam38_t.display(), bam38_n.display()),
                    sample: "W38_T|W38_N".to_string(),
                    sample_explicit: true,
                    region: Some("21:140-160".to_string()),
                    min_reads: 2,
                    map_qual: Some(10),
                    vcf_all_alleles: true,
                    fisher: true,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                39 => Config {
                    reference: fa39.to_string_lossy().into_owned(),
                    bam: bam39.to_string_lossy().into_owned(),
                    sample: "S_W39".to_string(),
                    sample_explicit: true,
                    region: Some("chr9:140-155".to_string()),
                    vcf_all_alleles: true,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                40 => Config {
                    reference: fa40.to_string_lossy().into_owned(),
                    bam: bam40.to_string_lossy().into_owned(),
                    sample: "S_W40".to_string(),
                    sample_explicit: true,
                    region: Some("chr9:200-340".to_string()),
                    vcf_all_alleles: true,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                41 => Config {
                    reference: fa41.to_string_lossy().into_owned(),
                    bam: bam41.to_string_lossy().into_owned(),
                    sample: "S_W41".to_string(),
                    sample_explicit: true,
                    region: Some("chr17:300-340".to_string()),
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                42 => Config {
                    reference: fa42.to_string_lossy().into_owned(),
                    bam: bam42.to_string_lossy().into_owned(),
                    sample: "S_W42".to_string(),
                    sample_explicit: true,
                    region: Some("chr20:65-95".to_string()),
                    vcf_all_alleles: true,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                43 => Config {
                    reference: fa43.to_string_lossy().into_owned(),
                    bam: bam43.to_string_lossy().into_owned(),
                    sample: "S_W43".to_string(),
                    sample_explicit: true,
                    region: Some("chr8:145-170".to_string()),
                    vcf_all_alleles: true,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                44 => Config {
                    reference: fa44.to_string_lossy().into_owned(),
                    bam: bam44.to_string_lossy().into_owned(),
                    sample: "S_W44".to_string(),
                    sample_explicit: true,
                    region: Some("chr20:40-260".to_string()),
                    vcf_all_alleles: true,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                45 => Config {
                    reference: fa45.to_string_lossy().into_owned(),
                    bam: bam45.to_string_lossy().into_owned(),
                    sample: "S_W45".to_string(),
                    sample_explicit: true,
                    region: Some("chr8:59730-59750".to_string()),
                    min_reads: 1,
                    read_pos: 0.0,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                46 => Config {
                    reference: fa46.to_string_lossy().into_owned(),
                    bam: format!("{}|{}", bam46_t.display(), bam46_n.display()),
                    sample: "W46_T|W46_N".to_string(),
                    sample_explicit: true,
                    region: Some("chr7:130-150".to_string()),
                    vcf_all_alleles: true,
                    fisher: true,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                47 => Config {
                    reference: fa47.to_string_lossy().into_owned(),
                    bam: bam47.to_string_lossy().into_owned(),
                    sample: "S_W47".to_string(),
                    sample_explicit: true,
                    region: Some("chr12:280-310".to_string()),
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                48 => Config {
                    reference: fa48.to_string_lossy().into_owned(),
                    bam: format!("{}|{}", bam48_t.display(), bam48_n.display()),
                    sample: "W48_T|W48_N".to_string(),
                    sample_explicit: true,
                    region: Some(format!("chr20:1-{reg48_len}")),
                    fisher: true,
                    vcf_paired_strict: true,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    max_mismatches: 200,
                    indel_size: 2_000,
                    ..Config::default()
                },
                49 => Config {
                    reference: fa49.to_string_lossy().into_owned(),
                    bam: bam49.to_string_lossy().into_owned(),
                    sample: "S_W49".to_string(),
                    sample_explicit: true,
                    region: Some("1:1-125000".to_string()),
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    threads: 2,
                    ..Config::default()
                },
                50 => Config {
                    reference: fa41.to_string_lossy().into_owned(),
                    bam: bam41.to_string_lossy().into_owned(),
                    sample: "S_W50".to_string(),
                    sample_explicit: true,
                    region: Some("chr17:300-340".to_string()),
                    include_n: true,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                51 => Config {
                    reference: fa43.to_string_lossy().into_owned(),
                    bam: bam43.to_string_lossy().into_owned(),
                    sample: "S_W51".to_string(),
                    sample_explicit: true,
                    region: Some("chr8:145-170".to_string()),
                    vcf_all_alleles: true,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    ..Config::default()
                },
                52 => Config {
                    tile_size: Some(500),
                    ..n13532_pileup_config().0
                },
                _ => unreachable!(),
            };

            // Switch 20 (`paired_somatic_amplicon`) errors loudly in VCF mode when disabled (`AGENTS.md §12`).
            if i == 20 {
                let mut cfg_vj = base_cfg.clone();
                cfg_vj.compat = COMPAT_VARDICTJAVA_1_8_3;
                assert!(
                    matches!(run_core_vcf(&cfg_vj), Err(VardictError::Unsupported(_))),
                    "{sw_label}: Law 1 must reject paired amplicon VCF with VardictError::Unsupported"
                );
                let mut cfg_only = base_cfg.clone();
                cfg_only.compat = only_i;
                let vcf_only = run_core_vcf(&cfg_only).expect("only_20 VCF");
                assert!(
                    vcf_only.contains("##VarDictRustCompat=off\n")
                        && extract_variants(&vcf_only)[0].contains(";GDAMP=1;TLAMP=1;"),
                    "{sw_label}: Law 2 standalone must emit paired amplicon VCF with ##VarDictRustCompat=off"
                );
                let mut cfg_off = base_cfg.clone();
                cfg_off.compat = COMPAT_OFF;
                let var_off = run_core_var(&cfg_off).expect("off_20 .var");
                let vcf_off = run_core_vcf(&cfg_off).expect("off_20 VCF");
                assert_compat_off_universal_laws(&sw_label, &cfg_off, &var_off, &vcf_off);
                assert!(extract_variants(&vcf_off)[0].contains(";GDAMP=1;TLAMP=1;"));
                assert_eq!(
                    var_off.lines().next().unwrap().split('\t').count(),
                    61,
                    "{sw_label}: COMPAT_OFF --fisher .var must emit 61-col paired amplicon table"
                );
                let mut cfg_loo = base_cfg.clone();
                cfg_loo.compat = loo_i;
                assert!(
                    matches!(run_core_vcf(&cfg_loo), Err(VardictError::Unsupported(_))),
                    "{sw_label}: Law 4 without_switch(20) must revert to VardictError::Unsupported"
                );
                let var_loo = run_core_var(&cfg_loo).expect("loo_20 .var");
                assert_eq!(
                    var_loo.lines().next().unwrap().split('\t').count(),
                    40,
                    "{sw_label}: Law 4 --fisher .var must revert to 40-col single-BAM AmpliconMode"
                );
                continue;
            }

            let run_pair = |prof: CompatProfile| -> (String, String) {
                let mut c = base_cfg.clone();
                c.compat = prof;
                (
                    run_core_var(&c).unwrap_or_else(|e| panic!("{sw_label} .var failed: {e}")),
                    run_core_vcf(&c).unwrap_or_else(|e| panic!("{sw_label} .vcf failed: {e}")),
                )
            };

            let (var_vj, vcf_vj) = run_pair(COMPAT_VARDICTJAVA_1_8_3);
            let (var_only, vcf_only) = run_pair(only_i);
            let (var_off, vcf_off) = run_pair(COMPAT_OFF);
            let (var_loo, vcf_loo) = run_pair(loo_i);

            // Universal header laws across all 4 configurations
            assert!(
                !vcf_vj.contains("##VarDictRustCompat=off"),
                "{sw_label}: Law 1 COMPAT_VARDICTJAVA_1_8_3 must NOT emit ##VarDictRustCompat=off"
            );
            assert!(
                vcf_only.contains("##VarDictRustCompat=off\n"),
                "{sw_label}: Law 2 only_switch({i}) must emit ##VarDictRustCompat=off"
            );
            assert!(
                vcf_loo.contains("##VarDictRustCompat=off\n"),
                "{sw_label}: Law 4 without_switch({i}) must emit ##VarDictRustCompat=off"
            );
            // Universal accounting laws on full `COMPAT_OFF`
            let mut cfg_off_chk = base_cfg.clone();
            cfg_off_chk.compat = COMPAT_OFF;
            assert_compat_off_universal_laws(&sw_label, &cfg_off_chk, &var_off, &vcf_off);

            // Switch-specific target predicate `holds(var, vcf)`:
            // `false` on Law 1 (`vj`), `true` on Law 2 (`only_i`) & Law 3 (`COMPAT_OFF`),
            // and `false` on Law 4 (`loo_i`, plus superset-closure check on `{1, 13}`).
            let target_holds = |var_s: &str, vcf_s: &str| -> bool {
                let rows = extract_variants(vcf_s);
                match i {
                    0 => rows
                        .first()
                        .is_some_and(|r| r.contains("SAMPLE=a%20b%3BT%3D1;TYPE=")),
                    1 => rows
                        .iter()
                        .any(|r| r.contains("\t<DUP>\t") && r.contains(";END=279;")),
                    2 => rows.iter().any(|r| r.starts_with("chr1\t111\t.\tATA\tA\t")),
                    3 => {
                        !rows.iter().any(|r| r.starts_with("chr1\t202\t"))
                            && rows.iter().any(|r| r.starts_with("chr1\t190\t"))
                    }
                    4 => {
                        !var_s.lines().any(|l| {
                            let c: Vec<&str> = l.split('\t').collect();
                            c.get(3) == Some(&"0") || c.get(5) == Some(&"")
                        }) && !var_s.trim().is_empty()
                    }
                    5 => rows.iter().any(|r| r.contains(";DUPRATE=0.38;")),
                    6 => {
                        let chrs: Vec<&str> =
                            rows.iter().map(|r| r.split('\t').next().unwrap()).collect();
                        chrs == ["X", "chrX", "Y", "chrY", "MT", "chrM"]
                    }
                    7 => rows.len() == 2,
                    8 => rows.len() == 1 && rows[0].contains(";DP=12;"),
                    9 => rows
                        .iter()
                        .any(|r| r.contains("\t<DUP>\t") && r.contains(";SPLITREAD=0;SPANPAIR=8")),
                    10 => var_s.lines().any(|l| l.ends_with("\t8-8-2")),
                    11 => rows.iter().any(|r| {
                        r.starts_with("chr1\t180\t")
                            && r.contains(";DP=10;")
                            && r.contains(";VD=4;")
                    }),
                    12 => rows.iter().any(|r| r.contains(";AF=0.0001;")),
                    13 => rows.iter().any(|r| {
                        let info = r.split('\t').nth(7).unwrap();
                        let mut dp = 0i32;
                        let mut vd = 0i32;
                        for kv in info.split(';') {
                            if let Some(v) = kv.strip_prefix("DP=") {
                                dp = v.parse().unwrap();
                            } else if let Some(v) = kv.strip_prefix("VD=") {
                                vd = v.parse().unwrap();
                            }
                        }
                        vd == 10 && dp >= vd
                    }),
                    14 => {
                        let starts: Vec<i32> = var_s
                            .lines()
                            .filter(|l| !l.trim().is_empty())
                            .map(|l| l.split('\t').nth(3).unwrap().parse().unwrap())
                            .collect();
                        starts == [152, 260, 511, 512]
                    }
                    15 => rows
                        .iter()
                        .any(|r| r.starts_with("chr1\t499\t") && r.contains(";TYPE=Insertion;")),
                    16 => rows.iter().any(|r| r.contains(";VD=7;AF=0.7;")),
                    17 => rows.iter().any(|r| {
                        r.starts_with("chr1\t120\t.\tA\tT\t") && r.contains("STATUS=StrongSomatic;")
                    }),
                    18 => {
                        !rows.iter().any(|r| r.contains("AGATCGGAAGAGCACACGTC"))
                            && rows.iter().any(|r| r.starts_with("chr1\t175\t.\tCC\tTT\t"))
                    }
                    19 => {
                        vcf_s.contains("##ALT=<ID=DUP,Description=\"Duplication\">")
                            && rows.iter().any(|r| {
                                r.starts_with("chr1\t199\t")
                                    && r.contains("\t<DUP>\t")
                                    && r.contains(";SVTYPE=DUP;SVLEN=80;")
                            })
                    }
                    21 => rows
                        .iter()
                        .any(|r| r.starts_with("chr1\t174\t") && r.contains(";PMEAN=15;")),
                    22 => var_s.lines().any(|l| {
                        let c: Vec<&str> = l.split('\t').collect();
                        // Somatic 61-col .var: start=c[3], normal VD=c[28], normal MQ=c[40] (-0.1 in legacy vs 0 in Switch 22!)
                        c.get(3) == Some(&"101")
                            && c.get(28) == Some(&"3")
                            && c.get(40)
                                .and_then(|v| v.parse::<f64>().ok())
                                .is_some_and(|mq| mq >= 0.0)
                    }),
                    23 => rows.iter().any(|r| {
                        r.contains("\t<DEL>\t") && r.ends_with(":7,7") && r.contains(";VD=14;")
                    }),
                    24 => rows
                        .iter()
                        .any(|r| r.contains(";DP=22;") && r.contains(";VD=14;")),
                    25 => rows.iter().any(|r| r.starts_with("chr1\t190\t.\tT\tA\t")),
                    26 => rows.iter().any(|r| {
                        !r.split('\t').nth(4).unwrap().contains('<')
                            && r.contains(";TYPE=Insertion;")
                    }),
                    27 => rows.iter().any(|r| r.starts_with("chr1\t61\t.\tA\t.\t")),
                    28 => rows
                        .iter()
                        .any(|r| r.starts_with("chr1\t221\t.\tA\tT\t") && r.contains(";TYPE=SNV;")),
                    29 => rows.iter().any(|r| {
                        let cols: Vec<&str> = r.split('\t').collect();
                        // Single-sample -p FASTA IUPAC R->A == ALT A (ALT=.):
                        // FORMAT/AD (index 3) is "4,6" in legacy vs single-element ("4" / "14") under Switch 29 & COMPAT_OFF!
                        cols[1] == "160"
                            && cols[4] == "."
                            && !cols[9].split(':').nth(3).unwrap().contains(',')
                    }),
                    30 => !rows.is_empty() && rows.iter().all(|r| !r.contains(";END=")),
                    31 => !rows.is_empty() && rows.iter().all(|r| !r.contains("\t1/0:")),
                    32 => rows
                        .iter()
                        .any(|r| r.starts_with("chr1\t100\t") && r.contains(";VD=3;")),
                    33 => rows
                        .iter()
                        .any(|r| r.starts_with("chr1\t140\t") && r.ends_with(":5,5")),
                    34 => rows
                        .iter()
                        .any(|r| r.starts_with("chr1\t100\t.\tTAAG\tT\t")),
                    35 => {
                        rows.len() == 1
                            && rows[0].starts_with("chr1\t111\t.\tTCAG\tT\t")
                            && rows[0].contains("STATUS=Germline;")
                    }
                    36 => rows
                        .iter()
                        .any(|r| r.starts_with("chr1\t150\t.\tT\tA\t") && r.contains(";VD=4;")),
                    37 => rows
                        .iter()
                        .any(|r| r.starts_with("chr1\t120\t.\tA\tG\t") && r.contains(";SHIFT3=0;")),
                    38 => rows.iter().any(|r| {
                        r.starts_with("21\t150\t.\tT\tC\t") && r.contains("STATUS=LikelyLOH;")
                    }),
                    39 => {
                        rows.len() == 1
                            && rows[0].starts_with("chr9\t146\t.\tGGGC\tCGGT\t")
                            && rows[0].contains(";DP=13;VD=8;")
                    }
                    40 => {
                        !rows.iter().any(|r| r.contains(";TYPE=Insertion;"))
                            && rows.iter().any(|r| r.starts_with("chr9\t283\t.\tA\tG\t"))
                    }
                    41 => rows.iter().any(|r| {
                        r.starts_with("chr17\t319\t.\tG\tA\t") && r.contains(";DP=8;VD=4;")
                    }),
                    42 => rows.iter().any(|r| {
                        r.starts_with("chr20\t74\t.\tT\tTTG\t") && r.contains(";HICNT=2;HICOV=4;")
                    }),
                    43 => {
                        rows.iter().any(|r| r.starts_with("chr8\t156\t.\tAT\tCC\t"))
                            && rows.iter().any(|r| r.starts_with("chr8\t157\t.\tT\tC\t"))
                    }
                    44 => !rows.iter().any(|r| r.contains(";TYPE=Insertion;")),
                    45 => rows.iter().any(|r| {
                        r.starts_with("chr8\t59739\t.\tT\tC\t")
                            && r.split('\t')
                                .nth(6)
                                .is_some_and(|flt| flt.split(';').any(|f| f == "p8"))
                    }),
                    46 => rows
                        .iter()
                        .any(|r| r.starts_with("chr7\t137\t") && r.contains("STATUS=LikelyLOH;")),
                    47 => rows.iter().any(|r| {
                        r.split('\t')
                            .nth(7)
                            .and_then(|info| {
                                info.split(';')
                                    .find_map(|kv| kv.strip_prefix("PSTD="))
                                    .and_then(|v| v.parse::<f64>().ok())
                            })
                            .is_some_and(|sd| sd > 1.0)
                    }),
                    48 => {
                        vcf_s.contains(
                            "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"The length of SV in bp\">",
                        ) && vcf_s.contains("##ALT=<ID=INS,Description=\"Insertion\">")
                            && vcf_s.contains("##INFO=<ID=SPLITREAD,")
                            && vcf_s.contains("##INFO=<ID=SPANPAIR,")
                            && rows.iter().any(|r| {
                                r.contains("\t<DEL>\t")
                                    && (r.contains("STATUS=StrongSomatic;")
                                        || r.contains("STATUS=LikelySomatic;"))
                                    && r.contains(";SPLITREAD=0;SPANPAIR=0")
                                    && !r.contains(";InDelLikely")
                            })
                    }
                    49 => {
                        rows.iter()
                            .any(|r| r.starts_with("1\t121535\t.\tG\tT\t") && r.contains(";VD=4;"))
                            && rows.iter().any(|r| r.starts_with("1\t121552\t.\tC\tT\t"))
                    }
                    50 => rows.iter().any(|r| {
                        r.starts_with("chr17\t319\t.\tG\tA\t") && r.contains(";DP=8;VD=4;")
                    }),
                    51 => rows.iter().any(|r| {
                        let cols: Vec<&str> = r.split('\t').collect();
                        r.starts_with("chr8\t156\t.\tAT\tCC\t")
                            && r.contains(";REFBIAS=0:0;")
                            && cols.len() >= 10
                            && vcf_format_field(cols[8], cols[9], "RD") == "0,0"
                            && vcf_format_field(cols[8], cols[9], "AD").starts_with("0,")
                    }),
                    52 => {
                        let mut prev = 0i32;
                        let mut count = 0usize;
                        let mut monotonic = true;
                        for l in var_s.lines() {
                            if l.is_empty() {
                                continue;
                            }
                            count += 1;
                            let s: i32 = l
                                .split('\t')
                                .nth(3)
                                .and_then(|t| t.parse().ok())
                                .unwrap_or(-1);
                            if s > 0 {
                                if s < prev {
                                    monotonic = false;
                                    break;
                                }
                                prev = s;
                            }
                        }
                        monotonic && count >= 1_500
                    }
                    _ => unreachable!(),
                }
            };

            assert!(
                !target_holds(&var_vj, &vcf_vj),
                "{sw_label}: Law 1 COMPAT_VARDICTJAVA_1_8_3 must reproduce legacy upstream behavior, got:\nVAR:\n{var_vj}\nVCF:\n{vcf_vj}"
            );
            if i == 50 {
                // Switch 51 (`consensus_n_exempt_with_include_n`, idx 50) extends Switch 42
                // (`consensus_bam_compat`, idx 41) under `-K`: `only_switch(50)` alone (`Sw42=false`)
                // is an intentional gated no-op, whereas `{41, 50}` flips `VD: 0 -> 4` (while `{41}`
                // alone keeps `VD=0` under `-K`).
                assert!(
                    !target_holds(&var_only, &vcf_only),
                    "{sw_label}: Law 2a only_switch(50) without Switch 42 must remain a gated no-op"
                );
                let (var_prereq, vcf_prereq) = run_pair(CompatProfile::from_mask(1u64 << 41));
                let (var_coupled, vcf_coupled) =
                    run_pair(CompatProfile::from_mask((1u64 << 41) | (1u64 << 50)));
                assert!(
                    !target_holds(&var_prereq, &vcf_prereq)
                        && target_holds(&var_coupled, &vcf_coupled),
                    "{sw_label}: Law 2b minimal coupled pair {{41, 50}} must flip -K duplex rescue while {{41}} alone does not"
                );
            } else if i == 52 {
                // Switch 53 (`pileup_left_align_sort_and_seam`, idx 52) reconciles `-p` coordinate
                // sorting (Switch 15, idx 14) and left-alignment (Switch 35, idx 34): `only_switch(52)`
                // alone is a gated no-op, whereas `{14, 34, 52}` enforces monotonic `-p` `Start` order
                // (while `{14, 34}` without `52` breaks monotonic `Start`).
                assert!(
                    !target_holds(&var_only, &vcf_only),
                    "{sw_label}: Law 2a only_switch(52) without Switches 15+35 must remain non-monotonic"
                );
                let prereq_mask = (1u64 << 14) | (1u64 << 34);
                let (var_prereq, vcf_prereq) = run_pair(CompatProfile::from_mask(prereq_mask));
                let (var_coupled, vcf_coupled) =
                    run_pair(CompatProfile::from_mask(prereq_mask | (1u64 << 52)));
                assert!(
                    !target_holds(&var_prereq, &vcf_prereq)
                        && target_holds(&var_coupled, &vcf_coupled),
                    "{sw_label}: Law 2b minimal coupled trio {{14, 34, 52}} must enforce monotonic -p Start while {{14, 34}} alone does not"
                );
            } else {
                assert!(
                    target_holds(&var_only, &vcf_only),
                    "{sw_label}: Law 2 only_switch({i}) must flip target invariant standalone, got:\nVAR:\n{var_only}\nVCF:\n{vcf_only}"
                );
            }
            assert!(
                target_holds(&var_off, &vcf_off),
                "{sw_label}: Law 3 COMPAT_OFF must preserve target invariant with all {COMPAT_SWITCH_COUNT} switches active, got:\nVAR:\n{var_off}\nVCF:\n{vcf_off}"
            );

            // Law 4 (`without_switch(i)` / `loo_i`):
            // - Switches `1` (`standard_dup_symbolic_alt` <= `{19, 26}`) and `13` (`reconcile_vd_dp` <= `{24}`)
            //   are intentionally subsumed by later-wave superset switches when those supersets stay active:
            //   verify `only_switch(13)` stopped at `DP=10 < RD+VD=12` (distinct from `24`!), `loo_i` runs
            //   cleanly with universal invariants intact, AND disabling the exact superset pair while keeping
            //   the other `COMPAT_SWITCH_COUNT - 3` / `COMPAT_SWITCH_COUNT - 2` switches active reverts the target behavior!
            // - All other switches must revert strictly under `without_switch(i)` alone!
            if i == 1 {
                assert!(
                    target_holds(&var_loo, &vcf_loo),
                    "{sw_label}: without_switch(1) keeps <DUP> via superset switches 19/26"
                );
                let mut cfg_loo_chk = base_cfg.clone();
                cfg_loo_chk.compat = loo_i;
                assert_compat_off_universal_laws(&sw_label, &cfg_loo_chk, &var_loo, &vcf_loo);
                let closure_loo = CompatProfile::from_mask(
                    full_mask & !((1u64 << 1) | (1u64 << 19) | (1u64 << 26)),
                );
                let (var_cl, vcf_cl) = run_pair(closure_loo);
                assert!(
                    vcf_cl.contains("##VarDictRustCompat=off\n") && !target_holds(&var_cl, &vcf_cl),
                    "{sw_label}: disabling superset closure {{1, 19, 26}} must revert to <dup-20> with {} switches active",
                    COMPAT_SWITCH_COUNT - 3
                );
            } else if i == 13 {
                assert!(
                    extract_variants(&vcf_only)[0].contains(";DP=10;VD=10;AF=1;"),
                    "{sw_label}: only_switch(13) must clamp DP=10 (==VD) and AF=1, got: {}",
                    extract_variants(&vcf_only)[0]
                );
                assert!(
                    target_holds(&var_loo, &vcf_loo),
                    "{sw_label}: without_switch(13) keeps DP=12>=VD via superset switch 24"
                );
                let mut cfg_loo_chk = base_cfg.clone();
                cfg_loo_chk.compat = loo_i;
                assert_compat_off_universal_laws(&sw_label, &cfg_loo_chk, &var_loo, &vcf_loo);
                let closure_loo =
                    CompatProfile::from_mask(full_mask & !((1u64 << 13) | (1u64 << 24)));
                let (var_cl, vcf_cl) = run_pair(closure_loo);
                assert!(
                    vcf_cl.contains("##VarDictRustCompat=off\n") && !target_holds(&var_cl, &vcf_cl),
                    "{sw_label}: disabling superset closure {{13, 24}} must revert to DP=6 < VD=10 with {} switches active",
                    COMPAT_SWITCH_COUNT - 2
                );
            } else if i == 29 {
                // Verify pure `without_switch(29)` (`COMPAT_SWITCH_COUNT - 1` switches active, ONLY Switch 29 disabled!) strictly
                // reverts `Number=R` on paired `-p` `ALT=.` (`AD="0"` -> `AD="0,0"`), AND disabling `{25, 29}`
                // reverts single-sample IUPAC `ALT=.` (`AD` back to `"4,6"`):
                let mut paired_p_off = Config {
                    reference: p27_fa.to_string_lossy().into_owned(),
                    bam: format!("{}|{}", p27_bam.display(), p27_bam.display()),
                    sample: "P29_T|P29_N".to_string(),
                    sample_explicit: true,
                    region: Some("chr1:58-66".to_string()),
                    pileup: true,
                    compat: COMPAT_OFF,
                    ..Config::default()
                };
                let vcf_poff = run_core_vcf(&paired_p_off).expect("paired p27 COMPAT_OFF");
                assert!(
                    extract_variants(&vcf_poff).iter().any(|r| {
                        let c: Vec<&str> = r.split('\t').collect();
                        c[1] == "61"
                            && c[4] == "."
                            && !c[9].split(':').nth(5).unwrap().contains(',')
                    }),
                    "{sw_label}: COMPAT_OFF paired -p ALT=. at 61 must emit single-element AD"
                );
                paired_p_off.compat = loo_i;
                let vcf_ploo = run_core_vcf(&paired_p_off).expect("paired p27 without_switch(29)");
                assert!(
                    vcf_ploo.contains("##VarDictRustCompat=off\n")
                        && extract_variants(&vcf_ploo).iter().any(|r| {
                            let c: Vec<&str> = r.split('\t').collect();
                            c[1] == "61"
                                && c[4] == "."
                                && c[9].split(':').nth(5) == Some("0,0")
                        }),
                    "{sw_label}: Law 4 without_switch(29) alone ({} switches active) must revert paired -p ALT=. AD to 0,0, got:\n{vcf_ploo}",
                    COMPAT_SWITCH_COUNT - 1
                );
                let closure_loo =
                    CompatProfile::from_mask(full_mask & !((1u64 << 25) | (1u64 << 29)));
                let (var_cl, vcf_cl) = run_pair(closure_loo);
                assert!(
                    vcf_cl.contains("##VarDictRustCompat=off\n") && !target_holds(&var_cl, &vcf_cl),
                    "{sw_label}: disabling {{25, 29}} must revert single-sample -p ALT=. AD to 4,6"
                );
            } else {
                assert!(
                    !target_holds(&var_loo, &vcf_loo),
                    "{sw_label}: Law 4 without_switch({i}) must revert target behavior while {} other switches stay active, got:\nVAR:\n{var_loo}\nVCF:\n{vcf_loo}",
                    COMPAT_SWITCH_COUNT - 1
                );
            }
        }

        assert!(
            exercised.iter().all(|&b| b),
            "every switch 0..{COMPAT_SWITCH_COUNT} must be exercised with zero skips: {exercised:?}"
        );
        let elapsed = t0.elapsed();
        assert!(
            elapsed < Duration::from_secs(120),
            "{COMPAT_SWITCH_COUNT}-switch 4-law matrix hung (> 120s): {elapsed:?}"
        );
    }

    #[test]
    fn compat_off_split_tile_seam_parity_somatic_simple_and_spilled_dup_svs() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        // 1,200 bp contig split across 5 tiles under `tile_size = Some(250)`:
        // Tile 1 [1..250], Tile 2 [251..500], Tile 3 [501..750], Tile 4 [751..1000], Tile 5 [1001..1200].
        let mut ref_seq = lcg_ref_bytes(0xF010_F040_F050_2026, 1_200);
        for idx in 1..ref_seq.len() {
            if ref_seq[idx] == ref_seq[idx - 1] {
                ref_seq[idx] = match ref_seq[idx] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
            }
        }

        // Locus 1 (`POS = 150`, Tile 1, `F-05`): co-anchored distinct-`END` symbolic `<DUP>` SVs
        // (`55I` -> `END=205, SVLEN=55` and `64I` -> `END=214, SVLEN=64`) + co-located SNV `A -> T`.
        ref_seq[149] = b'A';
        ref_seq[150] = b'G';
        let mut ins55 = lcg_ref_bytes(0x5555_AAAA_1111_2222, 55);
        ins55[0] = b'C';
        ins55[54] = b'C';
        let mut ins64 = lcg_ref_bytes(0x6464_BBBB_3333_4444, 64);
        ins64[0] = b'T';
        ins64[63] = b'T';

        // Locus 2 (`Seam 250 | 251`, `F-01.1`): `230 = 'T'`, `231..=275 = 15 x "AAG"` (`45 bp`).
        // Reads starting at `254..=255` (`origin_pos` in Tile 2 `[251, 500]` where 20 WT reads give `RD=20`,
        // while Tile 1 `[1, 250]` sees them in its right halo with `RD=0` and tied `(VD=8, QUAL=38)`)
        // delete `258..=260` (`3D`) and roll 5'-left via `Switch 35` across seam `250` to `chr1:230 TAAG -> T`.
        ref_seq[229] = b'T';
        for k in 0..15usize {
            let b0 = 230 + 3 * k;
            ref_seq[b0..b0 + 3].copy_from_slice(b"AAG");
        }
        ref_seq[275] = b'C';

        // Locus 3 (`Seam 500 | 501` + Tile 4, `F-01.2` 3+ tiles `LikelySomatic` + `StrongSomatic`):
        // `450 = 'C'`, `451..=535 = 85 x 'A'`, `536 = 'G'`.
        ref_seq[449] = b'C';
        ref_seq[450..535].fill(b'A');
        ref_seq[535] = b'G';

        // Locus 4 (`Seam 750 | 751`, `F-04` single-allele unowned `AF=1.0` spanning deletion vs owned SNV):
        // At `730` (Tile 3 `[501, 750]`): owned SNV `A -> G` (`AF = 8/26 = 0.3077`) + 6 spanning `40D` reads
        // (`705..=800`, deleting `731..=770` < `sv_min_len=50`: `AF = 6/26 = 0.2308` in Tile 3, vs unowned `AF = 1.0` in Tile 4).
        ref_seq[729] = b'A'; // 730
        ref_seq[730] = b'C'; // 731
        ref_seq[769] = b'T'; // 770 != 'A'
        ref_seq[770] = b'G'; // 771 != 'C'

        // Locus 5 (`POS = 1050`, Tile 5 `[1001, 1200]`): active somatic SNV `C -> A`.
        ref_seq[1049] = b'C';

        let fa_path = write_multi_contig_fasta(dir.path(), "seam_e2e", &[("chr1", &ref_seq)]);
        let tum_bam = dir.path().join("seam_tum.bam");
        let nrm_bam = dir.path().join("seam_nrm.bam");

        let mut t_recs = Vec::new();
        let mut n_recs = Vec::new();

        // 1. Pos 150 (`F-05`): 10 WT, 8 SNV `A->T`, 6 `55I` (`<DUP>` END=205), 4 `64I` (`<DUP>` END=214) in Tumor; 20 WT in Normal
        for i in 0..20usize {
            let s = 115 + (i % 4);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt = ref_seq[s - 1..s - 1 + 80].to_vec();
            n_recs.push(mk_contig_rec(
                &format!("n150_{i}"),
                0,
                flags,
                s,
                &[(80, Kind::Match)],
                wt.clone(),
                vec![38; 80],
                None,
            ));
            if i < 10 {
                t_recs.push(mk_contig_rec(
                    &format!("t150_wt_{i}"),
                    0,
                    flags,
                    s,
                    &[(80, Kind::Match)],
                    wt,
                    vec![38; 80],
                    None,
                ));
            } else if i < 18 {
                let mut s_snv = wt;
                s_snv[150 - s] = b'T';
                t_recs.push(mk_contig_rec(
                    &format!("t150_snv_{i}"),
                    0,
                    flags,
                    s,
                    &[(80, Kind::Match)],
                    s_snv,
                    vec![39; 80],
                    None,
                ));
            }
        }
        for i in 0..6usize {
            let s = 118 + (i % 3);
            let lm = 151 - s;
            let mut seq = ref_seq[s - 1..150].to_vec();
            seq.extend_from_slice(&ins55);
            seq.extend_from_slice(&ref_seq[150..182]);
            t_recs.push(mk_contig_rec(
                &format!("t150_d55_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(lm, Kind::Match), (55, Kind::Insertion), (32, Kind::Match)],
                seq,
                vec![39; lm + 87],
                None,
            ));
        }
        for i in 0..4usize {
            let s = 119 + (i % 2);
            let lm = 151 - s;
            let mut seq = ref_seq[s - 1..150].to_vec();
            seq.extend_from_slice(&ins64);
            seq.extend_from_slice(&ref_seq[150..182]);
            t_recs.push(mk_contig_rec(
                &format!("t150_d64_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(lm, Kind::Match), (64, Kind::Insertion), (32, Kind::Match)],
                seq,
                vec![38; lm + 96],
                None,
            ));
        }

        // 2. Seam 250|251 (`F-01.1`): 20 WT reads starting at 251 (in Tile 2 ONLY!) + 8 `3D` reads at `254..=255`
        for i in 0..20usize {
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt = ref_seq[250..310].to_vec();
            t_recs.push(mk_contig_rec(
                &format!("t251_wt_{i}"),
                0,
                flags,
                251,
                &[(60, Kind::Match)],
                wt.clone(),
                vec![38; 60],
                None,
            ));
            n_recs.push(mk_contig_rec(
                &format!("n251_wt_{i}"),
                0,
                flags,
                251,
                &[(60, Kind::Match)],
                wt,
                vec![38; 60],
                None,
            ));
        }
        for i in 0..8usize {
            let s = 240 + (i % 2);
            let pre = 258 - s; // 18..17M >= 16bp so modify_cigar keeps 3D intact; origin_pos=257 is owned by Tile 2!
            let post = 42usize;
            let mut seq = ref_seq[s - 1..257].to_vec();
            seq.extend_from_slice(&ref_seq[260..260 + post]);
            let mut q = vec![38u8; pre + post];
            q[pre - 2] = 20;
            q[pre - 1] = 20;
            t_recs.push(mk_contig_rec(
                &format!("t254_3d_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(pre, Kind::Match), (3, Kind::Deletion), (post, Kind::Match)],
                seq,
                q,
                None,
            ));
        }

        // 3. Seam 500|501 (`F-01.2`): Tile 2 [251, 500] has 6 Tumor `1D` + 2 Normal Q=11 noise `1D` (`is_noise` -> LikelySomatic),
        //    Tile 3 [501, 750] has 10 Tumor `1D` (`VD_T=10` winner rolling 505 -> 450!)
        let mk_1d = |name: &str, flags: Flags, s: usize, d1: usize, qlen: usize, q: u8| {
            let pre = d1 - s;
            let post = qlen - pre;
            let mut seq = ref_seq[s - 1..d1 - 1].to_vec();
            seq.extend_from_slice(&ref_seq[d1..d1 + post]);
            mk_contig_rec(
                name,
                0,
                flags,
                s,
                &[(pre, Kind::Match), (1, Kind::Deletion), (post, Kind::Match)],
                seq,
                vec![q; qlen],
                None,
            )
        };
        for i in 0..6usize {
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            t_recs.push(mk_1d(
                &format!("t465_1d_{i}"),
                fl,
                465 + (i % 2),
                475,
                34,
                35,
            ));
        }
        for i in 0..20usize {
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt = ref_seq[414..499].to_vec();
            t_recs.push(mk_contig_rec(
                &format!("t415_wt_{i}"),
                0,
                fl,
                415,
                &[(85, Kind::Match)],
                wt.clone(),
                vec![35; 85],
                None,
            ));
            n_recs.push(mk_contig_rec(
                &format!("n415_wt_{i}"),
                0,
                fl,
                415,
                &[(85, Kind::Match)],
                wt,
                vec![35; 85],
                None,
            ));
        }
        n_recs.push(mk_1d("n415_noise_0", Flags::empty(), 415, 455, 80, 11));
        n_recs.push(mk_1d(
            "n417_noise_1",
            Flags::REVERSE_COMPLEMENTED,
            417,
            455,
            80,
            11,
        ));
        for i in 0..10usize {
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            t_recs.push(mk_1d(
                &format!("t505_1d_{i}"),
                fl,
                505 + (i % 2),
                515,
                48,
                35,
            ));
        }
        for i in 0..25usize {
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt = ref_seq[500..555].to_vec();
            if i < 20 {
                t_recs.push(mk_contig_rec(
                    &format!("t501_wt_{i}"),
                    0,
                    fl,
                    501,
                    &[(55, Kind::Match)],
                    wt.clone(),
                    vec![35; 55],
                    None,
                ));
            }
            n_recs.push(mk_contig_rec(
                &format!("n501_wt_{i}"),
                0,
                fl,
                501,
                &[(55, Kind::Match)],
                wt,
                vec![35; 55],
                None,
            ));
        }

        // 4. Seam 750|751 (`F-04`): 20 short reads (`695..=748`, ending <= 750 so only in Tile 3: 12 WT + 8 SNV `A->G`)
        //    plus 6 spanning `40D` reads (`705..=800`, deleting `731..=770`, overlapping BOTH Tile 3 and Tile 4 -> unowned AF=1.0 in Tile 4!)
        for i in 0..20usize {
            let s = 695 + (i % 4);
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let mut seq = ref_seq[s - 1..s - 1 + 50].to_vec(); // ends at 744..=747 <= 750!
            let nseq = seq.clone();
            if i < 8 {
                seq[730 - s] = b'G';
            }
            t_recs.push(mk_contig_rec(
                &format!("t730_{i}"),
                0,
                fl,
                s,
                &[(50, Kind::Match)],
                seq,
                vec![36; 50],
                None,
            ));
            n_recs.push(mk_contig_rec(
                &format!("n730_{i}"),
                0,
                fl,
                s,
                &[(50, Kind::Match)],
                nseq,
                vec![36; 50],
                None,
            ));
        }
        for i in 0..6usize {
            let s = 705 + (i % 2);
            let pre = 731 - s; // covers s..=730
            let post = 30usize; // covers 771..=800 (overlaps Tile 4 [751, 1000]!)
            let mut seq = ref_seq[s - 1..730].to_vec();
            seq.extend_from_slice(&ref_seq[770..770 + post]);
            let mut q = vec![36u8; pre + post];
            q[pre - 2] = 18;
            q[pre - 1] = 18;
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            t_recs.push(mk_contig_rec(
                &format!("t730_40d_{i}"),
                0,
                fl,
                s,
                &[
                    (pre, Kind::Match),
                    (40, Kind::Deletion),
                    (post, Kind::Match),
                ],
                seq,
                q,
                None,
            ));
            n_recs.push(mk_contig_rec(
                &format!("n775_wt_{i}"),
                0,
                fl,
                772,
                &[(50, Kind::Match)],
                ref_seq[771..821].to_vec(),
                vec![36; 50],
                None,
            ));
        }

        // 5. Tile 5 [1001, 1200]: active StrongSomatic SNV at 1050 `C -> A`
        for i in 0..20usize {
            let s = 1020 + (i % 4);
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let nseq = ref_seq[s - 1..s - 1 + 60].to_vec();
            let mut tseq = nseq.clone();
            if i < 8 {
                tseq[1050 - s] = b'A';
            }
            t_recs.push(mk_contig_rec(
                &format!("t1050_{i}"),
                0,
                fl,
                s,
                &[(60, Kind::Match)],
                tseq,
                vec![38; 60],
                None,
            ));
            n_recs.push(mk_contig_rec(
                &format!("n1050_{i}"),
                0,
                fl,
                s,
                &[(60, Kind::Match)],
                nseq,
                vec![38; 60],
                None,
            ));
        }

        t_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
        n_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&tum_bam, &[("chr1", ref_seq.len())], t_recs).expect("seam_tum");
        write_multi_contig_bam(&nrm_bam, &[("chr1", ref_seq.len())], n_recs).expect("seam_nrm");

        let run_cfg = |cfg: &Config, emit_var: bool| -> String {
            let mut c = cfg.clone();
            c.emit_intermediate = emit_var;
            let mut buf = Vec::new();
            vardictrust_core::run_with_writer(&c, &mut buf).expect("seam run_with_writer");
            String::from_utf8(buf).expect("utf8")
        };

        for is_paired in [false, true] {
            for all_alleles in [false, true] {
                let make_cfg = |tile_sz: u32, threads: usize| Config {
                    reference: fa_path.to_string_lossy().into_owned(),
                    bam: if is_paired {
                        format!("{}|{}", tum_bam.display(), nrm_bam.display())
                    } else {
                        tum_bam.to_string_lossy().into_owned()
                    },
                    sample: if is_paired {
                        "SEAM_T|SEAM_N".to_string()
                    } else {
                        "SEAM_T".to_string()
                    },
                    sample_explicit: true,
                    region: Some("chr1:1-1120".to_string()),
                    tile_size: Some(tile_sz),
                    threads,
                    realign: 1,
                    indel_size: 200,
                    sv_min_len: 50,
                    vcf_min_splitreads: 0,
                    read_pos: 0.0,
                    base_qual: 5.0,
                    lofreq: 0.15,
                    mfreq: 0.01,
                    nmfreq: 0.01,
                    freq: 0.01,
                    af_threshold: 0.01,
                    min_reads: 2,
                    fisher: true,
                    vcf_all_alleles: all_alleles,
                    compat: COMPAT_OFF,
                    ..Config::default()
                };

                let untiled = make_cfg(50_000_000, 1);
                let tiled = make_cfg(250, 4);

                let vcf_u = run_cfg(&untiled, false);
                let vcf_t = run_cfg(&tiled, false);
                assert_eq!(
                    vcf_t, vcf_u,
                    "COMPAT_OFF 5-tile (tile_size=250) VCF must match untiled byte-for-byte (paired={is_paired}, all_alleles={all_alleles})"
                );
                let var_u = run_cfg(&untiled, true);
                let var_t = run_cfg(&tiled, true);
                assert_eq!(
                    var_t, var_u,
                    "COMPAT_OFF 5-tile (tile_size=250) .var must match untiled byte-for-byte (paired={is_paired}, all_alleles={all_alleles})"
                );

                let rows = extract_variants(&vcf_t);
                // F-01.1: Seam 250|251 rolled left to chr1:230 TAAG->T with owned RD=20 (DP=28, VD=8)
                assert!(
                    rows.iter()
                        .any(|r| r.starts_with("chr1\t230\t.\tTAAG\tT\t") && r.contains(";DP=28;")),
                    "F-01.1: owned full-depth chr1:230 TAAG->T (DP=28) must win over unowned halo RD=0 copy (paired={is_paired}, all_alleles={all_alleles}):\n{}",
                    rows.join("\n")
                );
                // F-04: In single-allele mode (!all_alleles), owned SNV `chr1:730 A->G` must beat Tile 4's unowned AF=1.0 deletion
                if !all_alleles {
                    assert!(
                        rows.iter().any(|r| r.starts_with("chr1\t730\t.\tA\tG\t")),
                        "F-04: owned SNV chr1:730 A->G must not be clobbered by unowned spanning deletion:\n{}",
                        rows.join("\n")
                    );
                }
                // F-05: Co-anchored distinct-END `<DUP>` SVs (`END=205` & `END=214`) survive BOTH with and without `-A`!
                assert!(
                    rows.iter()
                        .any(|r| r.starts_with("chr1\t150\t") && r.contains(";END=205;"))
                        && rows
                            .iter()
                            .any(|r| r.starts_with("chr1\t150\t") && r.contains(";END=214;")),
                    "F-05: both distinct-END co-anchored <DUP> SVs (END=205 & END=214) must survive (paired={is_paired}, all_alleles={all_alleles}):\n{}",
                    rows.join("\n")
                );
                // F-01.2: In paired somatic mode, chr1:450 CA->C must stay `LikelySomatic` (`VD=10`) alongside `StrongSomatic` at 1050!
                if is_paired {
                    assert!(
                        rows.iter().any(|r| {
                            r.starts_with("chr1\t450\t.\tCA\tC\t")
                                && r.contains("STATUS=LikelySomatic;")
                                && r.contains(";VD=5;")
                        }) && rows.iter().any(|r| {
                            r.starts_with("chr1\t1050\t.\tC\tA\t")
                                && r.contains("STATUS=StrongSomatic;")
                        }),
                        "F-01.2: 5-tile somatic must preserve LikelySomatic at 450 alongside StrongSomatic at 1050:\n{}",
                        rows.join("\n")
                    );
                }
            }
        }

        // Also verify `--preset wgs` single-allele (`vcf_all_alleles = false`) AND forced >8 MiB
        // `SpillableVcfAccumulator` disk spill (`DEFAULT_VCF_SPILL_BYTES = 8 MiB` exceeded via
        // a 3 MiB sample token across >= 6 VCF candidates -> >= 2 on-disk `.bin` spill runs)!
        let mut wgs_untiled = Config::from_preset(WorkflowPreset::Wgs);
        wgs_untiled.reference = fa_path.to_string_lossy().into_owned();
        wgs_untiled.bam = tum_bam.to_string_lossy().into_owned();
        wgs_untiled.sample = "WGS_DUP".to_string();
        wgs_untiled.sample_explicit = true;
        wgs_untiled.region = Some("chr1:1-1120".to_string());
        wgs_untiled.sv_min_len = 50;
        wgs_untiled.indel_size = 200;
        wgs_untiled.vcf_min_splitreads = 0;
        wgs_untiled.read_pos = 0.0;
        wgs_untiled.tile_size = Some(50_000_000);
        wgs_untiled.threads = 1;
        assert!(!wgs_untiled.vcf_all_alleles);

        let mut wgs_tiled = wgs_untiled.clone();
        wgs_tiled.tile_size = Some(250);
        wgs_tiled.threads = 4;

        let wgs_vcf_u = run_cfg(&wgs_untiled, false);
        let wgs_vcf_t = run_cfg(&wgs_tiled, false);
        assert_eq!(
            wgs_vcf_t, wgs_vcf_u,
            "--preset wgs 5-tile single-allele VCF must match untiled"
        );
        let wgs_rows = extract_variants(&wgs_vcf_t);
        assert!(
            wgs_rows
                .iter()
                .any(|r| r.starts_with("chr1\t150\t.\tA\tT\t"))
                && wgs_rows
                    .iter()
                    .any(|r| r.starts_with("chr1\t150\t.\tA\t<DUP>\t") && r.contains(";END=205;"))
                && wgs_rows
                    .iter()
                    .any(|r| r.starts_with("chr1\t150\t.\tA\t<DUP>\t") && r.contains(";END=214;")),
            "--preset wgs without -A must retain SNV + END=205 <DUP> + END=214 <DUP> at POS=150:\n{}",
            wgs_rows.join("\n")
        );

        let huge_sample = format!("WGS_SPILL_{}", "X".repeat(4_500_000));
        let mut wgs_spilled = wgs_tiled.clone();
        wgs_spilled.sample = huge_sample.clone();
        wgs_spilled.output_path = Some(
            dir.path()
                .join("spill_anchor.vcf")
                .to_string_lossy()
                .into_owned(),
        );
        let spilled_vcf = run_cfg(&wgs_spilled, false);
        assert!(
            spilled_vcf.len() > 24 * 1024 * 1024,
            "expected > 24 MiB VCF payload forcing POS=150 <DUP> END=205 and END=214 across separate 8-MiB SpillableVcfAccumulator disk spill runs, got {} B",
            spilled_vcf.len()
        );
        let normalized_spilled_rows: Vec<String> = extract_variants(&spilled_vcf)
            .into_iter()
            .map(|r| r.replacen(&huge_sample, "WGS_DUP", 1))
            .collect();
        assert_eq!(
            normalized_spilled_rows, wgs_rows,
            "F-05: multi-run disk-spilled SpillableVcfAccumulator single-allele VCF must match unspilled --preset wgs output"
        );
    }

    #[test]
    fn compat_off_portable_bam_equals_cram_twin_e2e() {
        let dir = TempDir::new().expect("tempdir");
        // Soft-masked mixed-case reference (`a/c/g/t` + `A/C/G/T`) exercising CRAM 3.0 external-ref
        // base normalization, stripped `NM`/`MD` reconstruction, and full `COMPAT_OFF` across:
        // - multi-allelic SNVs (`pos = 120`),
        // - right-shifted repeat deletion rolling 5'-left (`Switch 35`, `155..=160 "AAGAAG"` -> `pos = 154`),
        // - `-u` agreed overlapping FR mates (`Switch 34`, `pos = 210`),
        // - split Tumor/Normal germline deletion reconciliation (`Switch 36`, `pos = 260`),
        // - discordant + split-read `<DUP>` symbolic SV (`Switch 20` / `UB-5`, `310..=399`).
        let mut raw_ref = lcg_ref_bytes(0xC2A4_2026_CAFE_1234, 650);
        for idx in 1..raw_ref.len() {
            if raw_ref[idx] == raw_ref[idx - 1] {
                raw_ref[idx] = match raw_ref[idx] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
            }
        }
        raw_ref[119] = b'A';
        raw_ref[153..161].copy_from_slice(b"TAAGAAGC"); // 154='T', 155..=160="AAGAAG"
        raw_ref[209] = b'C';
        raw_ref[259..265].copy_from_slice(b"TCAGCT"); // 260='T', 261..=263="CAG"
        raw_ref[308..311].copy_from_slice(b"ACG");
        raw_ref[398..401].copy_from_slice(b"GTA");

        // Soft-mask every 3rd base to lowercase in the FASTA so CRAM external-ref decoding is genuinely tested!
        let masked_ref: Vec<u8> = raw_ref
            .iter()
            .enumerate()
            .map(|(i, &b)| {
                if i % 3 == 0 {
                    b.to_ascii_lowercase()
                } else {
                    b
                }
            })
            .collect();
        let fa_path = write_multi_contig_fasta(dir.path(), "cram_compat", &[("chr1", &masked_ref)]);

        let tum_bam = dir.path().join("twin_tum.bam");
        let nrm_bam = dir.path().join("twin_nrm.bam");
        let tum_cram = dir.path().join("twin_tum.cram");
        let nrm_cram = dir.path().join("twin_nrm.cram");

        let mut t_recs = Vec::new();
        let mut n_recs = Vec::new();

        // 1. Multi-allelic SNVs (`120 A->G` & `120 A->T`) + 5'-left-align `3D` (`158..=160 -> 154 TAAG->T`)
        for i in 0..16usize {
            let s = 95 + (i % 4);
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt = raw_ref[s - 1..s - 1 + 85].to_vec();
            n_recs.push(mk_contig_rec(
                &format!("cn1_{i}"),
                0,
                fl,
                s,
                &[(85, Kind::Match)],
                wt.clone(),
                vec![38; 85],
                None,
            ));
            if i < 5 {
                let mut s1 = wt;
                s1[120 - s] = b'G';
                t_recs.push(mk_contig_rec(
                    &format!("ct1_g_{i}"),
                    0,
                    fl,
                    s,
                    &[(85, Kind::Match)],
                    s1,
                    vec![39; 85],
                    None,
                ));
            } else if i < 9 {
                let mut s2 = wt;
                s2[120 - s] = b'T';
                t_recs.push(mk_contig_rec(
                    &format!("ct1_t_{i}"),
                    0,
                    fl,
                    s,
                    &[(85, Kind::Match)],
                    s2,
                    vec![38; 85],
                    None,
                ));
            } else if i < 14 {
                let pre = 158 - s;
                let post = 25usize;
                let mut sd = raw_ref[s - 1..157].to_vec();
                sd.extend_from_slice(&raw_ref[160..160 + post]);
                let mut q = vec![38u8; pre + post];
                q[pre - 2] = 20;
                q[pre - 1] = 20;
                t_recs.push(mk_contig_rec(
                    &format!("ct1_del_{i}"),
                    0,
                    fl,
                    s,
                    &[(pre, Kind::Match), (3, Kind::Deletion), (post, Kind::Match)],
                    sd,
                    q,
                    None,
                ));
            } else {
                t_recs.push(mk_contig_rec(
                    &format!("ct1_wt_{i}"),
                    0,
                    fl,
                    s,
                    &[(85, Kind::Match)],
                    wt,
                    vec![38; 85],
                    None,
                ));
            }
        }

        // 2. `-u` overlapping FR pairs at `210 C->A` + split germline deletion at `260 TCAG->T`
        let f_fl = Flags::SEGMENTED
            | Flags::PROPERLY_SEGMENTED
            | Flags::FIRST_SEGMENT
            | Flags::MATE_REVERSE_COMPLEMENTED;
        let r_fl = Flags::SEGMENTED
            | Flags::PROPERLY_SEGMENTED
            | Flags::LAST_SEGMENT
            | Flags::REVERSE_COMPLEMENTED;
        for idx in 0..8usize {
            let r1 = 180 + (idx % 3);
            let r2 = 190 + (idx % 3);
            let tlen = (r2 + 65 - r1) as i32;
            let qn = format!("cram_pair_{idx}");
            let mut s1 = raw_ref[r1 - 1..r1 - 1 + 65].to_vec();
            let mut s2 = raw_ref[r2 - 1..r2 - 1 + 65].to_vec();
            if idx < 5 {
                s1[210 - r1] = b'A';
                s2[210 - r2] = b'A';
            }
            t_recs.push(mk_contig_rec(
                &qn,
                0,
                f_fl,
                r1,
                &[(65, Kind::Match)],
                s1,
                vec![38; 65],
                Some((0, r2, tlen)),
            ));
            t_recs.push(mk_contig_rec(
                &qn,
                0,
                r_fl,
                r2,
                &[(65, Kind::Match)],
                s2,
                vec![38; 65],
                Some((0, r1, -tlen)),
            ));
            n_recs.push(mk_contig_rec(
                &format!("cn_210_{idx}"),
                0,
                if idx % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                r1,
                &[(65, Kind::Match)],
                raw_ref[r1 - 1..r1 - 1 + 65].to_vec(),
                vec![38; 65],
                None,
            ));
        }
        for i in 0..8usize {
            let s = 232 + (i % 3);
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt = raw_ref[s - 1..s - 1 + 65].to_vec();
            t_recs.push(mk_contig_rec(
                &format!("ct260_w_{i}"),
                0,
                fl,
                s,
                &[(65, Kind::Match)],
                wt.clone(),
                vec![38; 65],
                None,
            ));
            n_recs.push(mk_contig_rec(
                &format!("cn260_w_{i}"),
                0,
                fl,
                s,
                &[(65, Kind::Match)],
                wt,
                vec![38; 65],
                None,
            ));
            let lt = 260 - s;
            let mut ts = raw_ref[s - 1..259].to_vec();
            ts.push(b'T');
            ts.extend_from_slice(&raw_ref[263..291]);
            let mut tq = vec![38u8; lt + 29];
            tq[lt - 2] = 20;
            tq[lt - 1] = 20;
            t_recs.push(mk_contig_rec(
                &format!("ct260_v_{i}"),
                0,
                fl,
                s,
                &[
                    (lt, Kind::Match),
                    (4, Kind::Deletion),
                    (1, Kind::Insertion),
                    (28, Kind::Match),
                ],
                ts,
                tq,
                None,
            ));
            let ln = 261 - s;
            let mut ns = raw_ref[s - 1..260].to_vec();
            ns.extend_from_slice(&raw_ref[263..291]);
            let mut nq = vec![38u8; ln + 28];
            nq[ln - 2] = 20;
            nq[ln - 1] = 20;
            n_recs.push(mk_contig_rec(
                &format!("cn260_v_{i}"),
                0,
                fl,
                s,
                &[(ln, Kind::Match), (3, Kind::Deletion), (28, Kind::Match)],
                ns,
                nq,
                None,
            ));
        }

        // 3. Symbolic `<DUP>` SV (`310..=569`, tlen = -260 >= sv_min_len = 60) with paired mates
        for i in 0..8usize {
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let wt = raw_ref[299..389].to_vec();
            t_recs.push(mk_contig_rec(
                &format!("ct_svw_{i}"),
                0,
                fl,
                300,
                &[(90, Kind::Match)],
                wt.clone(),
                vec![40; 90],
                None,
            ));
            n_recs.push(mk_contig_rec(
                &format!("cn_svw_{i}"),
                0,
                fl,
                300,
                &[(90, Kind::Match)],
                wt,
                vec![40; 90],
                None,
            ));
            let qname = format!("ct_dup_{i}");
            let mut rseq = raw_ref[549..569].to_vec();
            rseq.extend_from_slice(&raw_ref[309..359]);
            t_recs.push(mk_contig_rec(
                &qname,
                0,
                Flags::SEGMENTED | Flags::LAST_SEGMENT | Flags::REVERSE_COMPLEMENTED,
                310,
                &[(20, Kind::SoftClip), (50, Kind::Match)],
                rseq,
                vec![40; 70],
                Some((0, 520, 260)),
            ));
            let mut fseq = raw_ref[519..569].to_vec();
            fseq.extend_from_slice(&raw_ref[309..329]);
            t_recs.push(mk_contig_rec(
                &qname,
                0,
                Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED,
                520,
                &[(50, Kind::Match), (20, Kind::SoftClip)],
                fseq,
                vec![40; 70],
                Some((0, 310, -260)),
            ));
        }

        let stamp_nm = |recs: &mut [RecordBuf]| {
            use noodles::sam::alignment::record::data::field::Tag;
            use noodles::sam::alignment::record_buf::data::field::Value;
            for rec in recs {
                let mut ref_idx = rec.alignment_start().unwrap().get() - 1;
                let mut seq_idx = 0usize;
                let seq = rec.sequence().as_ref();
                let mut nm = 0i32;
                for op in rec.cigar().as_ref() {
                    let len = op.len();
                    match op.kind() {
                        Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                            for k in 0..len {
                                if !seq[seq_idx + k].eq_ignore_ascii_case(&raw_ref[ref_idx + k]) {
                                    nm += 1;
                                }
                            }
                            seq_idx += len;
                            ref_idx += len;
                        }
                        Kind::Insertion => {
                            nm += len as i32;
                            seq_idx += len;
                        }
                        Kind::Deletion => {
                            nm += len as i32;
                            ref_idx += len;
                        }
                        Kind::SoftClip => {
                            seq_idx += len;
                        }
                        Kind::Skip => {
                            ref_idx += len;
                        }
                        Kind::HardClip | Kind::Pad => {}
                    }
                }
                rec.data_mut().insert(Tag::EDIT_DISTANCE, Value::from(nm));
            }
        };
        stamp_nm(&mut t_recs);
        stamp_nm(&mut n_recs);
        t_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
        n_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_multi_contig_bam(&tum_bam, &[("chr1", raw_ref.len())], t_recs).expect("twin_tum.bam");
        write_multi_contig_bam(&nrm_bam, &[("chr1", raw_ref.len())], n_recs).expect("twin_nrm.bam");

        // Encode both BAMs into indexed CRAM 3.0 + `.cram.crai` with `strip_nm = true` (zero external tools!)
        write_indexed_cram(&tum_bam, &fa_path, &tum_cram, true, None).expect("twin_tum.cram");
        write_indexed_cram(&nrm_bam, &fa_path, &nrm_cram, true, None).expect("twin_nrm.cram");

        for (is_paired, tile_sz, threads) in [
            (false, 50_000_000u32, 1usize),
            (false, 250, 4),
            (true, 50_000_000, 1),
            (true, 250, 4),
        ] {
            let mk_cfg = |use_cram: bool| Config {
                reference: fa_path.to_string_lossy().into_owned(),
                bam: match (is_paired, use_cram) {
                    (false, false) => tum_bam.to_string_lossy().into_owned(),
                    (false, true) => tum_cram.to_string_lossy().into_owned(),
                    (true, false) => format!("{}|{}", tum_bam.display(), nrm_bam.display()),
                    (true, true) => format!("{}|{}", tum_cram.display(), nrm_cram.display()),
                },
                sample: if is_paired {
                    "CRAM_T|CRAM_N".to_string()
                } else {
                    "CRAM_T".to_string()
                },
                sample_explicit: true,
                region: Some("chr1:90-600".to_string()),
                unique_mode_alignment_enabled: true,
                sv_min_len: 60,
                vcf_min_splitreads: 0,
                fisher: true,
                vcf_all_alleles: true,
                freq: 0.01,
                af_threshold: 0.01,
                tile_size: Some(tile_sz),
                threads,
                compat: COMPAT_OFF,
                ..Config::default()
            };

            let cfg_bam = mk_cfg(false);
            let cfg_cram = mk_cfg(true);
            let mut vcf_bam_buf = Vec::new();
            let mut vcf_cram_buf = Vec::new();
            vardictrust_core::run_with_writer(&cfg_bam, &mut vcf_bam_buf).expect("BAM VCF");
            vardictrust_core::run_with_writer(&cfg_cram, &mut vcf_cram_buf).expect("CRAM VCF");
            let vcf_bam = String::from_utf8(vcf_bam_buf).expect("utf8");
            let vcf_cram = String::from_utf8(vcf_cram_buf).expect("utf8");

            assert!(vcf_cram.contains("##VarDictRustCompat=off\n"));
            let rows_bam = extract_variants(&vcf_bam);
            assert!(
                rows_bam.len() >= 5
                    && rows_bam.iter().any(|r| r.contains("\t<DUP>\t"))
                    && rows_bam
                        .iter()
                        .any(|r| r.starts_with("chr1\t154\t.\tTAAG\tT\t")),
                "expected multi-allelic SNVs, left-aligned indel, -u SNV, split indel, and <DUP> SV (paired={is_paired}):\n{}",
                rows_bam.join("\n")
            );
            assert_eq!(
                vcf_cram, vcf_bam,
                "portable COMPAT_OFF + --vcf-all-alleles CRAM VCF must match BAM byte-for-byte (paired={is_paired}, tile_sz={tile_sz})"
            );

            let mut var_bam_cfg = cfg_bam;
            var_bam_cfg.emit_intermediate = true;
            let mut var_cram_cfg = cfg_cram;
            var_cram_cfg.emit_intermediate = true;
            let mut var_bam_buf = Vec::new();
            let mut var_cram_buf = Vec::new();
            vardictrust_core::run_with_writer(&var_bam_cfg, &mut var_bam_buf).expect("BAM .var");
            vardictrust_core::run_with_writer(&var_cram_cfg, &mut var_cram_buf).expect("CRAM .var");
            assert_eq!(
                String::from_utf8(var_cram_buf).expect("utf8"),
                String::from_utf8(var_bam_buf).expect("utf8"),
                "portable COMPAT_OFF CRAM .var must match BAM byte-for-byte (paired={is_paired}, tile_sz={tile_sz})"
            );
        }
    }

    #[test]
    fn acrocentric_leading_gap_csi_root_bin_loffset_and_queries() {
        use noodles::csi::binning_index::BinningIndex as _;
        use std::io::BufRead as _;

        let dir = TempDir::new().expect("tempdir");
        // Acrocentric `chr13` (`160,000 bp`): `[1..50,000)` is completely empty (`> 3 * 16,384 bp`
        // leading gap, so `windows[0..3]` are zero before `S-01` backfill!).
        // - First variant on `chr13`: SNV at `POS = 50,000` (window `3`);
        // - Spanning `<DEL>` SV: `POS = 50,100 .. END = 135,000` (crosses the `131,072 bp` CSI
        //   boundary, populating window-0-rooted top-most ancestor `bin 585` `[1..1,048,576]`,
        //   whose `csi_first_window(585, 6) == 0` — the exact same `w_idx == 0` backfill path as
        //   root `bin 0` on `> 536 Mbp` contigs tested in `lane1_s01_csi_leading_zero_linear_window_backfill`);
        // - Downstream SNV: `POS = 140,000`.
        let chr13_len = 160_000usize;
        let mut chr13_seq = lcg_ref_bytes(0xAC20_0013_5000_0135, chr13_len);
        chr13_seq[49_999] = b'A'; // POS = 50,000 ('A' -> 'G')
        chr13_seq[50_099] = b'C'; // POS = 50,100 anchor for 84,900-bp <DEL> (END = 135,000)
        chr13_seq[139_999] = b'G'; // POS = 140,000 ('G' -> 'T')

        let fa_path = write_multi_contig_fasta(dir.path(), "acro_chr13", &[("chr13", &chr13_seq)]);
        let bam_path = dir.path().join("acro_chr13.bam");
        let mut recs = Vec::new();

        // 1. First variant at POS = 50,000 (`A -> G`, 6 alt + 6 WT)
        for i in 0..12usize {
            let s = 49_975 + (i % 4);
            let mut seq = chr13_seq[s - 1..s - 1 + 60].to_vec();
            if i < 6 {
                seq[50_000 - s] = b'G';
            }
            recs.push(mk_contig_rec(
                &format!("c13_50k_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(60, Kind::Match)],
                seq,
                vec![39; 60],
                None,
            ));
        }

        // 2. Spanning `<DEL>` from POS = 50,100 to END = 135,000 (`40M 84900D 40M` starting at 50,061)
        for i in 0..8usize {
            let fl = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs.push(mk_contig_rec(
                &format!("c13_del_wt_{i}"),
                0,
                fl,
                50_065,
                &[(80, Kind::Match)],
                chr13_seq[50_064..50_144].to_vec(),
                vec![40; 80],
                None,
            ));
            let mut dseq = chr13_seq[50_060..50_100].to_vec(); // 50,061..=50,100 (40M)
            dseq.extend_from_slice(&chr13_seq[135_000..135_040]); // skips 50,101..=135,000 (84,900D), then 40M
            recs.push(mk_contig_rec(
                &format!("c13_del_{i}"),
                0,
                fl,
                50_061,
                &[
                    (40, Kind::Match),
                    (84_900, Kind::Deletion),
                    (40, Kind::Match),
                ],
                dseq,
                vec![40; 80],
                None,
            ));
        }

        // 3. Downstream SNV at POS = 140,000 (`G -> T`, 6 alt + 6 WT)
        for i in 0..12usize {
            let s = 139_975 + (i % 4);
            let mut seq = chr13_seq[s - 1..s - 1 + 60].to_vec();
            if i < 6 {
                seq[140_000 - s] = b'T';
            }
            recs.push(mk_contig_rec(
                &format!("c13_140k_{i}"),
                0,
                if i % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                },
                s,
                &[(60, Kind::Match)],
                seq,
                vec![39; 60],
                None,
            ));
        }
        write_multi_contig_bam(&bam_path, &[("chr13", chr13_len)], recs).expect("acro_chr13.bam");

        let out_vcf_gz = dir.path().join("acro_chr13.vcf.gz");
        let out_csi = dir.path().join("acro_chr13.vcf.gz.csi");
        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            bam: bam_path.to_string_lossy().into_owned(),
            sample: "HG002_CHR13".to_string(),
            sample_explicit: true,
            region: Some("chr13:1-150000".to_string()),
            sv_min_len: 1_000,
            vcf_min_splitreads: 0,
            freq: 0.01,
            af_threshold: 0.01,
            output_path: Some(out_vcf_gz.to_string_lossy().into_owned()),
            index_csi: true,
            threads: 2,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        vardictrust_core::run(&cfg).expect("run --output acro_chr13.vcf.gz --csi");
        assert!(out_vcf_gz.is_file() && out_csi.is_file());

        // Linear scan of `.vcf.gz`: capture exact BGZF VirtualPosition of the first variant record (`POS = 50,000`)
        // and all `(start, end, line)` tuples for linear-vs-CSI query comparison.
        let mut bgzf_lin =
            noodles::bgzf::io::Reader::new(fs::File::open(&out_vcf_gz).expect("open vcf.gz"));
        let mut first_record_vpos = None;
        let mut linear_records: Vec<(usize, usize, String)> = Vec::new();
        loop {
            let vpos_before = bgzf_lin.virtual_position();
            let mut raw = String::new();
            if bgzf_lin.read_line(&mut raw).expect("read_line") == 0 {
                break;
            }
            let line = raw.trim_end_matches(['\r', '\n']);
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            if first_record_vpos.is_none() {
                first_record_vpos = Some(vpos_before);
            }
            let cols: Vec<&str> = line.split('\t').collect();
            let rec_start: usize = cols[1].parse().expect("POS");
            let info_end = cols[7]
                .split(';')
                .find_map(|kv| kv.strip_prefix("END=")?.parse::<usize>().ok());
            let rec_end = info_end.unwrap_or_else(|| rec_start + cols[3].len().saturating_sub(1));
            linear_records.push((rec_start, rec_end, line.to_string()));
        }
        let first_vpos = first_record_vpos.expect("expected >= 1 variant record on chr13");
        assert_ne!(
            first_vpos,
            noodles::bgzf::VirtualPosition::default(),
            "first variant record must begin after BGZF VCF header (non-zero VirtualPosition)"
        );
        assert_eq!(
            linear_records
                .iter()
                .map(|(s, e, _)| (*s, *e))
                .collect::<Vec<_>>(),
            vec![(50_000, 50_000), (50_100, 135_000), (140_000, 140_000)],
            "expected exact chr13 variant spans [50000, 50100..135000, 140000]"
        );

        // Inspect `.csi` via `noodles::csi`: verify window-0-rooted top-most ancestor bin (`585`)
        // and all populated bins on `chr13` backfilled `loffset == first_vpos` (not 0!).
        let csi_index = noodles::csi::fs::read(&out_csi).expect("noodles::csi::fs::read");
        assert_eq!(csi_index.min_shift(), 14);
        assert_eq!(csi_index.depth(), 6);
        let hdr = csi_index.header().expect("CSI header");
        let ref_id = hdr
            .reference_sequence_names()
            .get_index_of(b"chr13".as_slice())
            .expect("chr13 in CSI header");
        let rs_chr13 = &csi_index.reference_sequences()[ref_id];
        let min_bin_id = *rs_chr13
            .index()
            .keys()
            .min()
            .expect("populated bins on chr13");
        assert_eq!(
            min_bin_id, 585,
            "spanning <DEL> 50100..135000 must populate window-0-rooted ancestor bin 585 ([1..1,048,576])"
        );
        assert_eq!(
            rs_chr13.index()[&585],
            first_vpos,
            "S-01: window-0-rooted ancestor bin 585 loffset must backfill to first_vpos (not VirtualPosition(0))"
        );
        for (&bin_id, &loffset) in rs_chr13.index() {
            assert_ne!(
                loffset,
                noodles::bgzf::VirtualPosition::default(),
                "S-01: chr13 bin {bin_id} must have non-zero loffset"
            );
            assert!(
                loffset >= first_vpos,
                "S-01: chr13 bin {bin_id} loffset ({loffset:?}) must be >= first_vpos ({first_vpos:?})"
            );
        }

        // Verify CSI indexed region queries match linear scan across leading gap, first locus, and spanning SV!
        for (q_start, q_end) in [
            (1usize, 60_000usize),
            (49_000, 51_000),
            (1, 10_000),
            (130_000, 142_000),
        ] {
            let s = Position::new(q_start).expect("q_start");
            let e = Position::new(q_end).expect("q_end");
            let chunks = csi_index
                .query(ref_id, (s..=e).into())
                .expect("csi_index.query");
            let mut reader =
                noodles::bgzf::io::Reader::new(fs::File::open(&out_vcf_gz).expect("open vcf.gz"));
            let mut csi_hits = Vec::new();
            for ch in chunks {
                assert!(
                    ch.start() >= first_vpos,
                    "S-01: CSI query chunk for chr13:{q_start}-{q_end} must start at/after first_vpos ({:?} < {:?})",
                    ch.start(),
                    first_vpos
                );
                reader.seek(ch.start()).expect("seek");
                while reader.virtual_position() < ch.end() {
                    let mut raw = String::new();
                    if reader.read_line(&mut raw).expect("read_line") == 0 {
                        break;
                    }
                    let line = raw.trim_end_matches(['\r', '\n']);
                    if line.is_empty() || line.starts_with('#') {
                        continue;
                    }
                    let cols: Vec<&str> = line.split('\t').collect();
                    if cols.first().copied() != Some("chr13") {
                        continue;
                    }
                    let rs_p: usize = cols[1].parse().expect("POS");
                    let re_p = cols[7]
                        .split(';')
                        .find_map(|kv| kv.strip_prefix("END=")?.parse::<usize>().ok())
                        .unwrap_or_else(|| rs_p + cols[3].len().saturating_sub(1));
                    if rs_p <= q_end && re_p >= q_start {
                        csi_hits.push(line.to_string());
                    }
                }
            }
            let linear_hits: Vec<String> = linear_records
                .iter()
                .filter(|(rs_p, re_p, _)| *rs_p <= q_end && *re_p >= q_start)
                .map(|(_, _, l)| l.clone())
                .collect();
            assert_eq!(
                csi_hits, linear_hits,
                "CSI query chr13:{q_start}-{q_end} must match linear scan"
            );
        }
    }

    /// Real-data provenance:
    /// 1. Switch 39 (`somatic_loh_homozygous_alt`): `TumorA.StrongLOH.chr21.bam|NormalA.StrongLOH.chr21.bam`
    ///    (`hg1k.fa`, `21:11057800-11075100`, `21:11057949 T>C` and `21:11074966 T>C`: `Germline -> LikelyLOH`).
    /// 2. Switch 40 (`mnp_exact_right_fold`): `Colo829.chr20.DUPDiscSV.bam` (`hg19.fa`, `chr20:47131019-47131329`,
    ///    `chr20:47131169 CCCA->TGCG`: `DP=20 -> DP=19` on cis read `K00172:44:H5LWLBBXX:8:2104:9567:40121`,
    ///    `flag=99`, `150M` at `47131090`, `TGCG` `q=[37,32,37,22]` splitting into `T&G` at `47131169` + `G` at `47131172`).
    /// 3. Switch 41 (`strict_unspanned_lgins_stitch`): `Colo829.chr10.LGINS30.bam` (`hg19.fa`,
    ///    `chr10:127800917-127802207`, `+27 bp` at `127801374`) and `HCC2218_BL_realigins.bam|HCC2218_C_realigins.bam`
    ///    (`hg19.fa`, `chrX:7811670-7811868`, `+45 bp` at `7811764`) preserved identically under `--compat=off`.
    #[test]
    fn compat_wave7_switches_39_to_41_committed_bams_real_data_confinement() {
        use vardictrust_core::config::CompatProfile;

        ensure_fastas_converted();
        let droot = data_root();
        let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
        let ref_hg1k = droot.join("VarDictJava/testdata/fastas/hg1k.fa");
        let vj_bams =
            droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");

        // 1. Switch 39 (`index 38`, `somatic_loh_homozygous_alt`) on committed `TumorA.StrongLOH.chr21.bam|NormalA.StrongLOH.chr21.bam`
        let loh_base = Config {
            reference: ref_hg1k.to_string_lossy().into_owned(),
            bam: format!(
                "{}|{}",
                vj_bams.join("TumorA.StrongLOH.chr21.bam").display(),
                vj_bams.join("NormalA.StrongLOH.chr21.bam").display()
            ),
            sample: "TUMOR|NORMAL".to_string(),
            sample_explicit: true,
            region: Some("21:11057800-11075100".to_string()),
            map_qual: Some(10),
            min_reads: 2,
            freq: 0.01,
            af_threshold: 0.01,
            vcf_all_alleles: true,
            fisher: true,
            ..Config::default()
        };
        let loh_vj = run_core_vcf(&Config {
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..loh_base.clone()
        })
        .expect("StrongLOH vj");
        let loh_off = run_core_vcf(&Config {
            compat: COMPAT_OFF,
            ..loh_base.clone()
        })
        .expect("StrongLOH off");
        let loh_loo38 = run_core_vcf(&Config {
            compat: CompatProfile::without_switch(38).unwrap(),
            ..loh_base
        })
        .expect("StrongLOH loo38");
        let loh_targets = ["21\t11057949\t.\tT\tC\t", "21\t11074966\t.\tT\tC\t"];
        for pos_str in loh_targets {
            assert!(
                extract_variants(&loh_vj)
                    .iter()
                    .any(|r| r.starts_with(pos_str) && r.contains("STATUS=Germline;")),
                "expected {pos_str} STATUS=Germline under --compat=vardictjava"
            );
            assert!(
                extract_variants(&loh_loo38)
                    .iter()
                    .any(|r| r.starts_with(pos_str) && r.contains("STATUS=Germline;")),
                "expected {pos_str} STATUS=Germline under without_switch(38)"
            );
            assert!(
                extract_variants(&loh_off)
                    .iter()
                    .any(|r| r.starts_with(pos_str) && r.contains("STATUS=LikelyLOH;")),
                "expected {pos_str} STATUS=LikelyLOH under --compat=off"
            );
        }
        let loh_off_non_target: Vec<String> = extract_variants(&loh_off)
            .into_iter()
            .filter(|r| !loh_targets.iter().any(|t| r.starts_with(t)))
            .collect();
        let loh_loo38_non_target: Vec<String> = extract_variants(&loh_loo38)
            .into_iter()
            .filter(|r| !loh_targets.iter().any(|t| r.starts_with(t)))
            .collect();
        assert_eq!(
            loh_off_non_target, loh_loo38_non_target,
            "Switch 39 diff on StrongLOH must be strictly confined to target LOH loci"
        );

        // 2. Switch 40 (`index 39`, `mnp_exact_right_fold`) on committed `Colo829.chr20.DUPDiscSV.bam`
        let dup_base = Config {
            reference: ref_hg19.to_string_lossy().into_owned(),
            bam: vj_bams
                .join("Colo829.chr20.DUPDiscSV.bam")
                .to_string_lossy()
                .into_owned(),
            sample: "COLO829".to_string(),
            sample_explicit: true,
            region: Some("chr20:47131019-47131329".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            vcf_all_alleles: true,
            ..Config::default()
        };
        let dup_vj = run_core_vcf(&Config {
            compat: COMPAT_VARDICTJAVA_1_8_3,
            ..dup_base.clone()
        })
        .expect("DUPDiscSV vj");
        let dup_off = run_core_vcf(&Config {
            compat: COMPAT_OFF,
            ..dup_base.clone()
        })
        .expect("DUPDiscSV off");
        let dup_loo39 = run_core_vcf(&Config {
            compat: CompatProfile::without_switch(39).unwrap(),
            ..dup_base
        })
        .expect("DUPDiscSV loo39");
        let dup_target = "chr20\t47131169\t.\tCCCA\tTGCG\t";
        assert!(
            extract_variants(&dup_vj)
                .iter()
                .any(|r| r.starts_with(dup_target) && r.contains(";DP=20;")),
            "expected chr20:47131169 CCCA->TGCG DP=20 in --compat=vardictjava"
        );
        assert!(
            extract_variants(&dup_loo39)
                .iter()
                .any(|r| r.starts_with(dup_target) && r.contains(";DP=20;")),
            "expected chr20:47131169 CCCA->TGCG DP=20 in without_switch(39)"
        );
        assert!(
            extract_variants(&dup_off)
                .iter()
                .any(|r| r.starts_with(dup_target) && r.contains(";DP=19;")),
            "expected chr20:47131169 CCCA->TGCG DP=19 in --compat=off"
        );
        let dup_off_non_target: Vec<String> = extract_variants(&dup_off)
            .into_iter()
            .filter(|r| !r.starts_with("chr20\t47131169\t"))
            .collect();
        let dup_loo39_non_target: Vec<String> = extract_variants(&dup_loo39)
            .into_iter()
            .filter(|r| !r.starts_with("chr20\t47131169\t"))
            .collect();
        assert_eq!(
            dup_off_non_target, dup_loo39_non_target,
            "Switch 40 diff on DUPDiscSV must be strictly confined to chr20:47131169"
        );

        // 3. Switch 41 (`index 40`, `strict_unspanned_lgins_stitch`) preserves committed `LGINS30` (+27bp) and `HCC2218` (+45bp)
        let lgins_base = Config {
            reference: ref_hg19.to_string_lossy().into_owned(),
            bam: vj_bams
                .join("Colo829.chr10.LGINS30.bam")
                .to_string_lossy()
                .into_owned(),
            sample: "LGINS30".to_string(),
            sample_explicit: true,
            region: Some("chr10:127800917-127802207".to_string()),
            freq: 0.001,
            af_threshold: 0.001,
            ..Config::default()
        };
        let lgins_off = run_core_vcf(&Config {
            compat: COMPAT_OFF,
            ..lgins_base.clone()
        })
        .expect("LGINS30 off");
        let lgins_loo40 = run_core_vcf(&Config {
            compat: CompatProfile::without_switch(40).unwrap(),
            ..lgins_base
        })
        .expect("LGINS30 loo40");
        assert!(
            extract_variants(&lgins_off).iter().any(|r| {
                r.starts_with("chr10\t127801374\t.\tG\tGGAAACTCCTGAAACCCAGTGTCCTCCT\t")
                    && r.contains("\tPASS\t")
                    && r.contains(";VD=3;")
            }),
            "Colo829.chr10.LGINS30.bam +27bp insertion must stay PASS VD=3 under --compat=off, got:\n{lgins_off}"
        );
        assert_eq!(
            extract_variants(&lgins_off),
            extract_variants(&lgins_loo40),
            "Switch 41 must preserve full callset equality on Colo829.chr10.LGINS30.bam"
        );

        let hcc_base = Config {
            reference: ref_hg19.to_string_lossy().into_owned(),
            bam: format!(
                "{}|{}",
                vj_bams.join("HCC2218_BL_realigins.bam").display(),
                vj_bams.join("HCC2218_C_realigins.bam").display()
            ),
            sample: "HCC2218_BL|HCC2218_C".to_string(),
            sample_explicit: true,
            region: Some("chrX:7811670-7811868".to_string()),
            freq: 0.001,
            af_threshold: 0.001,
            ..Config::default()
        };
        let hcc_off = run_core_vcf(&Config {
            compat: COMPAT_OFF,
            ..hcc_base.clone()
        })
        .expect("HCC2218 off");
        let hcc_loo40 = run_core_vcf(&Config {
            compat: CompatProfile::without_switch(40).unwrap(),
            ..hcc_base
        })
        .expect("HCC2218 loo40");
        assert!(
            extract_variants(&hcc_off).iter().any(|r| {
                r.starts_with(
                    "chrX\t7811764\t.\tC\tCTGGAGGAACCAGAGGTGGAAGAACCACTGAGTCAGGAGAGCCAGG\t",
                ) && r.contains("\tPASS\t")
                    && r.contains("STATUS=StrongLOH;")
            }),
            "HCC2218_C_realigins.bam +45bp insertion must stay PASS StrongLOH under --compat=off, got:\n{hcc_off}"
        );
        assert_eq!(
            extract_variants(&hcc_off)
                .into_iter()
                .filter(|r| !r.starts_with("chrX\t7811821\t"))
                .collect::<Vec<_>>(),
            extract_variants(&hcc_loo40)
                .into_iter()
                .filter(|r| !r.starts_with("chrX\t7811821\t"))
                .collect::<Vec<_>>(),
            "Switch 41 diff on HCC2218_BL|HCC2218_C must be strictly confined to chrX:7811821 (where rejecting the unspanned 7811812..7811818 repeat stitch preserves BL VD=3 instead of false StrongLOH VD=0)"
        );
        assert!(
            extract_variants(&hcc_loo40)
                .iter()
                .any(|r| r.starts_with("chrX\t7811821\t.\tC\tG\t")
                    && r.contains("STATUS=StrongLOH;SAMPLE=HCC2218_BL;TYPE=SNV;DP=109;VD=0;"))
                && extract_variants(&hcc_off).iter().any(|r| r
                    .starts_with("chrX\t7811821\t.\tC\tG\t")
                    && r.contains("STATUS=LikelySomatic;SAMPLE=HCC2218_BL;TYPE=SNV;DP=110;VD=3;")),
            "Switch 41 must preserve HCC2218_BL VD=3 at chrX:7811821 C>G"
        );
    }

    /// Real-data provenance:
    /// - ENA `PRJNA412416` `SRR6109255` (`PF1` CRISPR-DS *TP53* duplex capture) & `SRR6109262` (`B7`
    ///   matched normal) processed with `bioconda::fgumi 0.9.0`, extracted in `v120_real_read_tuples.json`:
    ///   1) `tp53_r248q_n_masked_locus` (`GRCh38` `chr17:7673791-7674433`, local `319` ==
    ///      `chr17:7674109 G>A` *TP53* R248Q): 20 verbatim duplex tumor reads (`PF1:54791` leading
    ///      `'N'` at local `198`, `PF1:54800` trailing `'N'` at local `487`, plus 4 reads with
    ///      `NM in {10, 11}` due to `8..9` aligned consensus `'N'`s) and 6 matched normal reads.
    ///   2) `low_vaf_f1r2_canonicalized_locus_7669304` (`GRCh38` `chr17:7669244-7669844`, local `61`
    ///      == `chr17:7669304 A>T`): 20 verbatim `FLAG=99` (`F1R2`-canonicalized) duplex reads
    ///      with `aD >= 1 && bD >= 1`.
    #[test]
    fn v120_switch42_srr6109255_nm_neutralization_terminal_n_and_duplex_orientation_rescue() {
        use vardictrust_core::config::{CompatProfile, OrientationBiasConfig};

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();

        // Part 1: SRR6109255 chr17:7674109 G>A (`local 319`) — NM neutralization, -K interaction,
        //         terminal 'N' preservation in modify_cigar, and Tiled == Untiled prescan parity.
        let r248q_ref = loci.refs.get("tp53_r248q").expect("tp53_r248q ref");
        let r248q_t: Vec<&str> = loci
            .sam_groups
            .get("tp53_r248q_tumor")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let r248q_n: Vec<&str> = loci
            .sam_groups
            .get("tp53_r248q_normal")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_r248q, bam_r248q_t) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "srr_r248q_t",
            r248q_ref,
            &r248q_t,
        );
        let (_, bam_r248q_n) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "srr_r248q_n",
            r248q_ref,
            &r248q_n,
        );

        let base_r248q = Config {
            reference: fa_r248q.to_string_lossy().into_owned(),
            bam: bam_r248q_t.to_string_lossy().into_owned(),
            sample: "PF1".to_string(),
            sample_explicit: true,
            region: Some("chr17:195-495".to_string()),
            min_reads: 2,
            freq: 0.01,
            af_threshold: 0.01,
            orientation_bias: Some(OrientationBiasConfig::default()),
            ..Config::default()
        };

        let vcf_loo41 = run_core_vcf(&Config {
            compat: CompatProfile::without_switch(41).unwrap(),
            ..base_r248q.clone()
        })
        .expect("loo41 VCF");
        let vcf_off = run_core_vcf(&Config {
            compat: COMPAT_OFF,
            ..base_r248q.clone()
        })
        .expect("off VCF");
        let row_loo41 = extract_variants(&vcf_loo41)
            .into_iter()
            .find(|r| r.starts_with("chr17\t319\t.\tG\tA\t"))
            .expect("chr17:319 G>A under loo41");
        let row_off = extract_variants(&vcf_off)
            .into_iter()
            .find(|r| r.starts_with("chr17\t319\t.\tG\tA\t"))
            .expect("chr17:319 G>A under COMPAT_OFF");
        assert!(
            row_loo41.contains(";DP=16;VD=12;") && row_off.contains(";DP=20;VD=16;"),
            "Switch 42 must rescue all 4 NM>8 'N'-masked duplex ALT reads (VD 12 -> 16):\nloo41={row_loo41}\noff={row_off}"
        );
        // Verify INFO/NM under Switch 42 is NOT inflated by consensus 'N' bases:
        let parse_info_nm = |row: &str| -> f64 {
            row.split('\t')
                .nth(7)
                .unwrap()
                .split(';')
                .find_map(|kv| kv.strip_prefix("NM="))
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        assert!(
            parse_info_nm(&row_off) < parse_info_nm(&row_loo41) && parse_info_nm(&row_off) <= 2.0,
            "Switch 42 must neutralize consensus 'N' NM inflation in INFO/NM: off={}, loo41={}",
            parse_info_nm(&row_off),
            parse_info_nm(&row_loo41)
        );
        // Under Switch 51 (`consensus_n_exempt_with_include_n`, active in `COMPAT_V1_2` and `COMPAT_OFF`),
        // `-K` (`include_n = true`) continues to exempt consensus `'N'` bases from `-m` (`adjusted_nm`)
        // and `CigarModifier` terminal soft-clipping (`VD=16` preserved), whereas disabling Switch 51
        // (`without_switch(50)`) reverts `-K` to `VD=12`:
        for (lbl, prof) in [
            ("v1.2", vardictrust_core::config::COMPAT_V1_2),
            ("off", COMPAT_OFF),
        ] {
            let vcf_inc_n = run_core_vcf(&Config {
                compat: prof,
                include_n: true,
                ..base_r248q.clone()
            })
            .expect("include_n VCF");
            let row_inc_n = extract_variants(&vcf_inc_n)
                .into_iter()
                .find(|r| r.starts_with("chr17\t319\t.\tG\tA\t"))
                .expect("chr17:319 G>A under include_n");
            assert!(
                row_inc_n.contains(";VD=16;"),
                "Switch 51 ({lbl}) with -K (include_n=true) must preserve consensus 'N' exemption (VD=16), got: {row_inc_n}"
            );
        }
        let vcf_inc_n_loo51 = run_core_vcf(&Config {
            compat: CompatProfile::without_switch(50).expect("without Switch 51"),
            include_n: true,
            ..base_r248q.clone()
        })
        .expect("include_n loo51 VCF");
        let row_inc_n_loo51 = extract_variants(&vcf_inc_n_loo51)
            .into_iter()
            .find(|r| r.starts_with("chr17\t319\t.\tG\tA\t"))
            .expect("chr17:319 G>A under include_n loo51");
        assert!(
            row_inc_n_loo51.contains(";VD=12;"),
            "without_switch(50) (Switch 51 disabled) + -K must revert VD to 12, got: {row_inc_n_loo51}"
        );

        // Terminal 'N' exemption in modify_cigar (isolated from NM via max_mismatches = 20):
        // B7:68641 (NM:i:15, cD:i:40) in srr_r248q_n starts at local 61 with "AN..." against
        // reference "AA..." (`61: A==A`, `62: N vs A`, followed by matches).
        // Without Switch 42 (`exempt_query_n = false`) — or under `-K` without Switch 51 —
        // `count_start_mismatch_clip` hits `62: N != A` before reaching 3 consecutive matches
        // (`rmch == 1 < 3`), soft-clipping `61..=62` (`2S`) and dropping local 61 coverage to 0.
        // Under Switch 42 (and Switch 51 when `-K` is set), `62: N` is exempt so `61` stays aligned (`DP = 1`)!
        let run_pileup_61 = |compat: CompatProfile, include_n: bool| -> String {
            let cfg = Config {
                reference: fa_r248q.to_string_lossy().into_owned(),
                bam: bam_r248q_n.to_string_lossy().into_owned(),
                sample: "B7".to_string(),
                sample_explicit: true,
                region: Some("chr17:61-61".to_string()),
                pileup: true,
                include_n,
                max_mismatches: 20,
                compat,
                ..Config::default()
            };
            let mut buf = Vec::new();
            vardictrust_core::run_with_writer(&cfg, &mut buf).expect("run .var pileup 61");
            String::from_utf8(buf).expect("utf8 .var")
        };
        let var_61_loo = run_pileup_61(CompatProfile::without_switch(41).unwrap(), false);
        let var_61_off = run_pileup_61(COMPAT_OFF, false);
        let var_61_k_loo51 = run_pileup_61(CompatProfile::without_switch(50).unwrap(), true);
        let var_61_k_v12 = run_pileup_61(vardictrust_core::config::COMPAT_V1_2, true);
        let var_61_k_off = run_pileup_61(COMPAT_OFF, true);
        assert!(
            extract_variants(&var_61_loo).is_empty()
                && extract_variants(&var_61_k_loo51).is_empty()
                && extract_variants(&var_61_off)
                    .iter()
                    .any(|r| r.starts_with("chr17\t61\t.\tG\t.\t") && r.contains(";DP=1;"))
                && extract_variants(&var_61_k_v12)
                    .iter()
                    .any(|r| r.starts_with("chr17\t61\t.\tG\t.\t") && r.contains(";DP=1;"))
                && extract_variants(&var_61_k_off)
                    .iter()
                    .any(|r| r.starts_with("chr17\t61\t.\tG\t.\t") && r.contains(";DP=1;")),
            "Switch 42 & Switch 51 (-K) must exempt B7:68641 'N' at local 62 so modify_cigar preserves 61 G:\nloo42={var_61_loo}\nloo51_k={var_61_k_loo51}\noff={var_61_off}\noff_k={var_61_k_off}"
        );

        // Paired somatic + Tiled (tile_size = 128) == Untiled parity under Switch 42:
        let paired_untiled = Config {
            bam: format!("{}|{}", bam_r248q_t.display(), bam_r248q_n.display()),
            sample: "PF1|B7".to_string(),
            compat: COMPAT_OFF,
            fisher: true,
            tile_size: None,
            ..base_r248q
        };
        let mut paired_tiled = paired_untiled.clone();
        paired_tiled.tile_size = Some(128);
        assert_eq!(
            run_core_vcf(&paired_tiled).expect("tiled Switch 42 VCF"),
            run_core_vcf(&paired_untiled).expect("untiled Switch 42 VCF"),
            "Switch 42 Tiled (tile_size=128) must equal Untiled byte-for-byte"
        );

        // Part 2: SRR6109255 chr17:7669304 A>T (`local 61`) — DuplexBalanced rescues canonicalized F1R2 duplex reads from OrientationBias!
        let l7669_ref = loci.refs.get("tp53_7669304").expect("tp53_7669304 ref");
        let l7669_sams: Vec<&str> = loci
            .sam_groups
            .get("tp53_7669304")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_7669, bam_7669) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "srr_7669",
            l7669_ref,
            &l7669_sams,
        );
        let cfg_7669_base = Config {
            reference: fa_7669.to_string_lossy().into_owned(),
            bam: bam_7669.to_string_lossy().into_owned(),
            sample: "PF1_7669".to_string(),
            sample_explicit: true,
            region: Some("chr17:50-80".to_string()),
            realign: 0,
            read_pos: 0.0,
            vcf_pstd_filter: false,
            min_reads: 2,
            freq: 0.01,
            af_threshold: 0.01,
            orientation_bias: Some(OrientationBiasConfig {
                max_af: 0.80,
                min_sob: 0.80,
                max_obp: 0.05,
                mode: vardictrust_core::config::OrientationBiasMode::Fixed,
            }),
            ..Config::default()
        };
        let vcf_7669_loo = run_core_vcf(&Config {
            compat: CompatProfile::without_switch(41).unwrap(),
            ..cfg_7669_base.clone()
        })
        .expect("7669 loo41");
        let row_7669_loo = extract_variants(&vcf_7669_loo)
            .into_iter()
            .find(|r| r.starts_with("chr17\t61\t.\tA\tT\t"))
            .expect("chr17:61 A>T under without_switch(41)");
        assert!(
            row_7669_loo.contains(";SOB=1\t") || row_7669_loo.contains(";SOB=1;"),
            "without Switch 42, canonicalized fgumi flag=99 duplex reads appear 100% F1R2 (SOB=1): {row_7669_loo}"
        );
        let vcf_7669_off = run_core_vcf(&Config {
            compat: COMPAT_OFF,
            ..cfg_7669_base
        })
        .expect("7669 off");
        let row_7669_off = extract_variants(&vcf_7669_off)
            .into_iter()
            .find(|r| r.starts_with("chr17\t61\t.\tA\tT\t"))
            .expect("chr17:61 A>T under COMPAT_OFF");
        assert!(
            row_7669_off.contains(";OBP=1;SOB=0\t") || row_7669_off.contains(";OBP=1;SOB=0;"),
            "DuplexBalanced (aD>=1 && bD>=1) under Switch 42 must split F1R2/F2R1 to OBP=1;SOB=0: {row_7669_off}"
        );
    }

    /// Real-data provenance:
    /// - FDA SEQC2 `FFX_IL_T_24h_1` & `FFX_IL_N_24h_2` (24-hour formalin-fixed WES on HCC1395 /
    ///   HCC1395BL, `v120_real_read_tuples.json` `modality_14_ffpe_24h_seqc2`):
    ///   1) `chr12:6983641 G>A` (`local 292` in `GRCh38.d1.vd1` `chr12:6983350-6983820`, `126`
    ///      verbatim reads including dovetailed short FR fragments): `F1R2`-skewed FFPE cytosine
    ///      deamination artifact (`FILTER=OrientationBias` under default `--orientation-bias`,
    ///      `FILTER=PASS` under `--orientation-bias=annotate`).
    ///   2) `chr12:7081700 C>T` (`local 211` in `GRCh38.d1.vd1` `chr12:7081490-7082150`, `52`
    ///      verbatim tumor reads + `65` verbatim normal reads): balanced high-confidence somatic
    ///      SNV (`STATUS=StrongSomatic`, `FILTER=PASS`).
    #[test]
    fn v120_seqc2_ffpe_24h_orientation_bias_and_balanced_somatic_e2e() {
        use vardictrust_core::config::OrientationBiasConfig;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();

        // 1. FFPE deamination artifact at chr12:6983641 G>A (`local 292`)
        let ffpe_ref = loci.refs.get("seqc2_ffpe_6983641").unwrap();
        let ffpe_sams: Vec<&str> = loci
            .sam_groups
            .get("seqc2_ffpe_6983641")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_ffpe, bam_ffpe) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "seqc2_ffpe",
            ffpe_ref,
            &ffpe_sams,
        );

        let cfg_ffpe = Config {
            reference: fa_ffpe.to_string_lossy().into_owned(),
            bam: bam_ffpe.to_string_lossy().into_owned(),
            sample: "FFX_IL_T_24h_1".to_string(),
            sample_explicit: true,
            region: Some("chr12:50-420".to_string()),
            min_reads: 2,
            freq: 0.01,
            af_threshold: 0.01,
            compat: COMPAT_OFF,
            orientation_bias: Some(OrientationBiasConfig::default()),
            ..Config::default()
        };
        let vcf_ffpe = run_core_vcf(&cfg_ffpe).expect("SEQC2 FFPE VCF");
        let row_ffpe = extract_variants(&vcf_ffpe)
            .into_iter()
            .find(|r| r.starts_with("chr12\t292\t.\tG\tA\t"))
            .unwrap_or_else(|| panic!("expected chr12:292 G>A in:\n{vcf_ffpe}"));
        assert!(
            row_ffpe
                .split('\t')
                .nth(6)
                .unwrap_or("")
                .split(';')
                .any(|f| f == "OrientationBias"),
            "SEQC2 FFPE artifact must trigger FILTER=OrientationBias end-to-end, got: {row_ffpe}"
        );
        assert!(
            row_ffpe.contains(";SOB=1\t") || row_ffpe.contains(";SOB=1;"),
            "expected SOB=1 on pure-F1R2 FFPE artifact, got: {row_ffpe}"
        );

        let vcf_ffpe_ann = run_core_vcf(&Config {
            orientation_bias: Some(OrientationBiasConfig::annotate()),
            ..cfg_ffpe
        })
        .expect("SEQC2 FFPE annotate VCF");
        let row_ffpe_ann = extract_variants(&vcf_ffpe_ann)
            .into_iter()
            .find(|r| r.starts_with("chr12\t292\t.\tG\tA\t"))
            .unwrap();
        assert_eq!(row_ffpe_ann.split('\t').nth(6), Some("PASS"));

        // 2. Balanced true somatic SNV at chr12:7081700 C>T (`local 211`)
        let som_ref = loci.refs.get("seqc2_som_7081700").unwrap();
        let som_t: Vec<&str> = loci
            .sam_groups
            .get("seqc2_som_7081700_tumor")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let som_n: Vec<&str> = loci
            .sam_groups
            .get("seqc2_som_7081700_normal")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_som, bam_som_t) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "seqc2_som_t", som_ref, &som_t);
        let (_, bam_som_n) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "seqc2_som_n", som_ref, &som_n);

        let cfg_som = Config {
            reference: fa_som.to_string_lossy().into_owned(),
            bam: format!("{}|{}", bam_som_t.display(), bam_som_n.display()),
            sample: "FFX_IL_T_24h_1|FFX_IL_N_24h_2".to_string(),
            sample_explicit: true,
            region: Some("chr12:180-250".to_string()),
            min_reads: 3,
            freq: 0.01,
            af_threshold: 0.01,
            fisher: true,
            compat: COMPAT_OFF,
            orientation_bias: Some(OrientationBiasConfig::default()),
            ..Config::default()
        };
        let vcf_som = run_core_vcf(&cfg_som).expect("SEQC2 paired somatic VCF");
        let row_som = extract_variants(&vcf_som)
            .into_iter()
            .find(|r| r.starts_with("chr12\t211\t.\tC\tT\t"))
            .unwrap_or_else(|| panic!("expected chr12:211 C>T in:\n{vcf_som}"));
        assert_eq!(row_som.split('\t').nth(6), Some("PASS"));
        assert!(
            row_som.contains("STATUS=StrongSomatic;") || row_som.contains("STATUS=LikelySomatic;"),
            "expected Somatic STATUS on chr12:211 C>T, got: {row_som}"
        );
        assert!(!row_som.ends_with(":0,0:0,0"));
    }

    /// Real-data provenance:
    /// - NIST GIAB `HG002` PacBio HiFi Revio CCS (`GRCh38_GIABv3` `chr20:9996363-10014383`, `17.8 kbp`
    ///   & `13.6 kbp` `--eqx` CCS reads).
    /// - NIST GIAB `HG008-T` ONT R10.4.1 Dorado v0.3.4 (`GRCh38_GIABv3` `chr20:10279131-10305249`,
    ///   `25.9 kbp` `37S..11S` and `10.0 kbp` `35S..21S` dual-soft-clipped reads carrying somatic
    ///   truth `chr20:10302797 A>T` == `local 23667 A>T`).
    /// - NIST GIAB `HG002` PromethION ONT-UL (`GRCh38_GIABv3` `chr20:9996000-10120000`, `124,001 bp`,
    ///   verbatim reads `2a72e0e2` `82S..40364S`, `36670939` `61.9 kbp`, and `b8244edc` `107.3 kbp`).
    #[test]
    fn v120_longread_hifi_ont_and_ont_ul_quantized_overhang_e2e() {
        use std::collections::HashMap;
        use vardictrust_core::bam::query_region;
        use vardictrust_core::cigar::parse::CigarParser;
        use vardictrust_core::config::WorkflowPreset;
        use vardictrust_core::realign::find_bp;
        use vardictrust_core::reference::{get_reference, Reference};
        use vardictrust_core::regions::Region;
        use vardictrust_core::types::{Pos0, Pos1};

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();

        // 1. HG002 PacBio HiFi Revio (`--preset hifi`, `Tiled == Untiled`):
        let hifi_ref = loci.refs.get("hg002_hifi").unwrap();
        let hifi_sams: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_hifi, bam_hifi) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "hg002_hifi",
            hifi_ref,
            &hifi_sams,
        );
        let mut cfg_hifi = Config::from_preset(WorkflowPreset::Hifi);
        cfg_hifi.reference = fa_hifi.to_string_lossy().into_owned();
        cfg_hifi.bam = bam_hifi.to_string_lossy().into_owned();
        cfg_hifi.sample = "HG002_HIFI".to_string();
        cfg_hifi.sample_explicit = true;
        cfg_hifi.region = Some("chr20:1000-14000".to_string());
        cfg_hifi.min_reads = 2;
        cfg_hifi.vcf_min_vd = Some(vardictrust_core::config::VcfThreshold::new(2));
        cfg_hifi.vcf_min_depth = Some(vardictrust_core::config::VcfThreshold::new(2));

        let vcf_hifi_untiled = run_core_vcf(&cfg_hifi).expect("HiFi untiled");
        let mut cfg_hifi_tiled = cfg_hifi.clone();
        cfg_hifi_tiled.tile_size = Some(4_096);
        let vcf_hifi_tiled = run_core_vcf(&cfg_hifi_tiled).expect("HiFi tiled");
        assert!(
            extract_variants(&vcf_hifi_untiled)
                .iter()
                .any(|r| r.split('\t').nth(6) == Some("PASS")),
            "HG002 HiFi must emit FILTER=PASS real germline calls, got:\n{vcf_hifi_untiled}"
        );
        assert_eq!(
            vcf_hifi_tiled, vcf_hifi_untiled,
            "--preset hifi Tiled (tile_size=4096) must equal Untiled byte-for-byte"
        );

        // 1b. Non-vacuous `MAX_LONG_READ_SCLIP_BASES == 2_048` cap on verbatim HG002 PacBio HiFi
        // Revio read `m84039_230928_213653_s3/150738165/ccs` (`chr20:10000650`, `2885S` with
        // `2,765` Q23+ soft-clipped bases inside `chr20:9996363-10014383`):
        let hifi_sclip2885_sams: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi_sclip2885")
            .expect("hg002_hifi_sclip2885 SAM group")
            .iter()
            .map(String::as_str)
            .collect();
        let (_fa_sclip2885, bam_sclip2885) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "hg002_hifi_sclip2885",
            hifi_ref,
            &hifi_sclip2885_sams,
        );
        let mut hifi_chr_lens = HashMap::new();
        hifi_chr_lens.insert("chr20".to_string(), hifi_ref.seq.len());
        let hifi_full_reg = Region {
            chr: "chr20".to_string(),
            start: Pos1(1),
            end: Pos1(hifi_ref.seq.len() as u32),
            gene: "HIFI_SCLIP2885".to_string(),
            amplicon: None,
        };
        let mut hifi_ref_tracker = Reference::new();
        get_reference(
            &hifi_full_reg,
            500,
            &hifi_chr_lens,
            &cfg_hifi,
            &mut hifi_ref_tracker,
        )
        .expect("load hifi_ref_tracker");
        let sclip2885_recs = query_region(
            &bam_sclip2885,
            "chr20",
            Pos0(0),
            Pos0(hifi_ref.seq.len() as u32),
            &cfg_hifi,
        )
        .expect("query hg002_hifi_sclip2885");
        assert_eq!(sclip2885_recs.len(), 1);
        let mut hifi_parser = CigarParser::new_mut(
            &mut hifi_ref_tracker,
            &hifi_full_reg,
            &cfg_hifi,
            false,
            0,
            0,
            0,
        );
        hifi_parser.set_chr_len(hifi_ref.seq.len() as u32);
        hifi_parser
            .parse_cigar(&sclip2885_recs[0])
            .expect("parse m84039_230928_213653_s3/150738165/ccs");
        let vd_sclip2885 = hifi_parser.into_variation_data();
        let capped_sc = vd_sclip2885
            .soft_clips_3_end
            .values()
            .find(|sc| sc.nt.len() == 2_048)
            .expect("2885S HiFi read must record a 3' Sclip capped at exactly 2048 bases");
        assert!(
            capped_sc.nt.len() == 2_048
                && capped_sc.seq.len() == 2_048
                && capped_sc.variation.cnt >= 1,
            "expected sc.nt.len()==2048 && sc.seq.len()==2048 && cnt>=1, got nt={}, seq={}, cnt={}",
            capped_sc.nt.len(),
            capped_sc.seq.len(),
            capped_sc.variation.cnt
        );

        // 2. HG008-T ONT R10.4.1 (`37S..11S` + `35S..21S` dual-soft-clip bypass + `Tiled == Untiled`):
        let ont8_ref = loci.refs.get("hg008_ont").unwrap();
        let ont8_sams: Vec<&str> = loci
            .sam_groups
            .get("hg008_ont")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_ont8, bam_ont8) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "hg008_ont", ont8_ref, &ont8_sams);
        let mut cfg_ont8 = Config::from_preset(WorkflowPreset::Ont);
        cfg_ont8.reference = fa_ont8.to_string_lossy().into_owned();
        cfg_ont8.bam = bam_ont8.to_string_lossy().into_owned();
        cfg_ont8.sample = "HG008_T".to_string();
        cfg_ont8.sample_explicit = true;
        cfg_ont8.region = Some("chr20:15000-25000".to_string());
        cfg_ont8.min_reads = 2;
        cfg_ont8.vcf_min_vd = Some(vardictrust_core::config::VcfThreshold::new(2));
        cfg_ont8.vcf_min_depth = Some(vardictrust_core::config::VcfThreshold::new(2));

        let vcf_ont8_untiled = run_core_vcf(&cfg_ont8).expect("HG008 ONT untiled");
        let mut cfg_ont8_tiled = cfg_ont8.clone();
        cfg_ont8_tiled.tile_size = Some(4_096);
        let vcf_ont8_tiled = run_core_vcf(&cfg_ont8_tiled).expect("HG008 ONT tiled");
        // Without is_long_read_preset() `(10..=99)S .. >=10S` bypass, BOTH 37S..11S and 35S..21S reads are dropped!
        assert!(
            extract_variants(&vcf_ont8_untiled)
                .iter()
                .any(|r| r.starts_with("chr20\t23667\t.\tA\tT\t")
                    && r.split('\t').nth(6) == Some("PASS")),
            "--preset ont must bypass short-read (10..=99)S..>=10S filter and emit FILTER=PASS on somatic truth chr20:10302797 A>T (local 23667), got:\n{vcf_ont8_untiled}"
        );
        assert_eq!(
            vcf_ont8_tiled, vcf_ont8_untiled,
            "--preset ont Tiled (tile_size=4096) must equal Untiled byte-for-byte"
        );

        // 3. HG002 PromethION ONT-UL: quantized >= 64 KiB interval-subtracted overhang FASTA chunks,
        //    MAX_LONG_READ_SCLIP_BASES = 2_048 on a real 40,364-bp soft-clip, and Tiled == Untiled!
        let ul_ref = loci.refs.get("hg002_ont_ul").unwrap();
        let ul_sams: Vec<&str> = loci
            .sam_groups
            .get("hg002_ont_ul")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_ul, bam_ul) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "hg002_ont_ul", ul_ref, &ul_sams);

        let mut cfg_ul = Config::from_preset(WorkflowPreset::Ont);
        cfg_ul.reference = fa_ul.to_string_lossy().into_owned();
        cfg_ul.bam = bam_ul.to_string_lossy().into_owned();
        cfg_ul.sample = "HG002_UL".to_string();
        cfg_ul.sample_explicit = true;
        cfg_ul.min_reads = 1;
        cfg_ul.vcf_min_vd = Some(vardictrust_core::config::VcfThreshold::new(1));
        cfg_ul.vcf_min_depth = Some(vardictrust_core::config::VcfThreshold::new(1));

        // Direct CigarParser verification on tile [1, 16_000] (preloaded with 500 bp extension -> [1, 16_500]):
        // staggered ONT-UL reads extend to ~72 kbp and ~122 kbp, spanning two 64 KiB overhang blocks!
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr20".to_string(), ul_ref.seq.len());
        let tile_reg = Region {
            chr: "chr20".to_string(),
            start: Pos1(1),
            end: Pos1(16_000),
            gene: "UL_TILE".to_string(),
            amplicon: None,
        };
        let mut ref_tracker = Reference::new();
        get_reference(&tile_reg, 500, &chr_lens, &cfg_ul, &mut ref_tracker)
            .expect("initial tile get_reference");
        assert_eq!(ref_tracker.loaded_regions.len(), 1);

        let ul_records = query_region(&bam_ul, "chr20", Pos0(0), Pos0(16_000), &cfg_ul)
            .expect("query ONT-UL BAM");
        assert_eq!(ul_records.len(), 3);
        {
            let mut parser =
                CigarParser::new_mut(&mut ref_tracker, &tile_reg, &cfg_ul, false, 0, 0, 0);
            parser.set_chr_len(ul_ref.seq.len() as u32);
            for rec in &ul_records {
                parser.parse_cigar(rec).expect("parse ONT-UL read");
            }
            let vd_ul = parser.into_variation_data();
            // Verify all ONT-UL Sclip structures stay bounded by MAX_LONG_READ_SCLIP_BASES (2,048)
            for sc in vd_ul
                .soft_clips_3_end
                .values()
                .chain(vd_ul.soft_clips_5_end.values())
            {
                assert!(
                    sc.nt.len() <= 2_048 && sc.seq.len() <= 2_048,
                    "long-read Sclip recording must cap at MAX_LONG_READ_SCLIP_BASES (2048), got nt={}, seq={}",
                    sc.nt.len(),
                    sc.seq.len()
                );
            }
        }
        // Verify overhang fetches were quantized into non-overlapping >= 64 KiB (or contig-end clamped) intervals!
        assert!(
            ref_tracker.loaded_regions.len() >= 2 && ref_tracker.loaded_regions.len() <= 3,
            "staggered 62 kbp + 107 kbp ONT-UL reads must load at most 2 quantized overhang chunks (not per-read duplicates), got: {:?}",
            ref_tracker.loaded_regions
        );
        let contig_len_u32 = ul_ref.seq.len() as u32;
        for pair in ref_tracker.loaded_regions.windows(2) {
            let prev_exposed_end = if pair[0].sequence_end < contig_len_u32 {
                pair[0].sequence_end.saturating_sub(17)
            } else {
                pair[0].sequence_end
            };
            assert_eq!(
                pair[1].sequence_start,
                prev_exposed_end + 1,
                "quantized overhang chunks must subtract already-exposed intervals without overlap or seam gap: {:?}",
                ref_tracker.loaded_regions
            );
        }
        for lr in ref_tracker.loaded_regions.iter().skip(1) {
            let exposed_end = if lr.sequence_end < contig_len_u32 {
                lr.sequence_end.saturating_sub(17)
            } else {
                lr.sequence_end
            };
            let exposed_len = exposed_end
                .saturating_sub(lr.sequence_start)
                .saturating_add(1);
            assert!(
                exposed_len >= 65_536 || lr.sequence_end == contig_len_u32,
                "non-terminal overhang chunk must be >= 64 KiB (65,536 bp), got exposed_len={exposed_len} on {lr:?}"
            );
        }

        // Verify end-to-end ONT-UL `Tiled (tile_size = 32_768) == Untiled` (with dedup=false and dedup=true)!
        for dedup_flag in [false, true] {
            let mut ul_untiled = cfg_ul.clone();
            ul_untiled.dedup = dedup_flag;
            ul_untiled.region = Some("chr20:10000-90000".to_string());
            let mut ul_tiled = ul_untiled.clone();
            ul_tiled.tile_size = Some(32_768);
            let ul_vcf_untiled = run_core_vcf(&ul_untiled).expect("ONT-UL untiled VCF");
            let ul_vcf_tiled = run_core_vcf(&ul_tiled).expect("ONT-UL tiled VCF");
            assert!(
                extract_variants(&ul_vcf_untiled)
                    .iter()
                    .any(|r| r.split('\t').nth(6) == Some("PASS")),
                "100+ kbp ONT-UL calls must emit FILTER=PASS without false static NM150 rejection, got:\n{ul_vcf_untiled}"
            );
            assert_eq!(
                ul_vcf_tiled, ul_vcf_untiled,
                "ONT-UL Tiled (tile_size=32768, dedup={dedup_flag}) must equal Untiled byte-for-byte"
            );
        }

        // 4. `realign::find_bp` preserves exact v1.8.3 `<= 400 bp` cap even when `indel_size > 500`
        //    under `--compat=vardictjava` / short-read `--compat=off`:
        let mut ref_bp = Reference::new();
        get_reference(
            &Region {
                chr: "chr20".to_string(),
                start: Pos1(1),
                end: Pos1(4_000),
                gene: "BP".to_string(),
                amplicon: None,
            },
            100,
            &chr_lens,
            &cfg_ul,
            &mut ref_bp,
        )
        .expect("load chr20 for find_bp");
        let target_60 = &ul_ref.seq[2_200..2_260];
        assert_eq!(
            find_bp(target_60, 1_000, &ref_bp, 1, "chr20", 50, contig_len_u32),
            0,
            "short-read indel_size=50 must stop at <=400 bp and return 0"
        );
        assert_eq!(
            find_bp(target_60, 1_000, &ref_bp, 1, "chr20", 2_000, contig_len_u32),
            0,
            "public find_bp(..., indel_size=2000) must preserve exact v1.8.3 search_cap=400 and return 0"
        );
    }

    /// Real-data provenance:
    /// - Git-tracked `Colo829.chr20.DUPDiscSV.bam` (`VarDictJava/testdata/fastas/hg19.fa`,
    ///   `chr20:47124929-47131802`), `Colo829.chr20.INVSV.bam` (`chr20:46841555-46845755`),
    ///   and `NA21144.chrom11.INV5Disc.bam` (`VarDictJava/testdata/fastas/hs38DH.fa`,
    ///   `11:57970876-57971275`).
    ///
    /// Verifies:
    /// 1. `sv::find_dup_disc` / `find_dup_disc_paths` propagates non-zero `(f1r2, f2r1, duplex_cnt)`
    ///    both when refining breakpoints via `current_sclip3` / `current_sclip5` on unmodified
    ///    `Colo829.chr20.DUPDiscSV.bam` and on unrefined discordant `<DUP>` (`SVLEN=842/843`) when
    ///    reads carry `fgumi` duplex consensus tags (`cD:i:4`, `aD:i:2`, `bD:i:2`).
    /// 2. `sv::find_inv_disc` / `find_inv_disc_paths` propagates non-zero `(f1r2, f2r1, duplex_cnt)`
    ///    from `invf.variation` + `invr.variation` into `<INV>` VCF records alongside split-read
    ///    `<INV>` on `Colo829.chr20.INVSV.bam`.
    /// 3. `-t` (`dedup: true`) pre-tile `ext_feed` reuses a single `query_region_iter` stream across
    ///    distinct pre-tile `first_pos` reads within `16,384 bp` on `Colo829.chr20.DUPDiscSV.bam`
    ///    while preserving byte-for-byte `Tiled == Untiled` parity.
    #[test]
    fn v120_fix_r1_sv_dup_and_inv_disc_propagate_f1r2_f2r1_and_dedup_ext_feed_reuse() {
        use std::collections::HashMap;
        use std::path::Path;
        use tempfile::TempDir;
        use vardictrust_core::bam::query_region;
        use vardictrust_core::cigar::parse::CigarParser;
        use vardictrust_core::config::{OrientationBiasConfig, COMPAT_OFF};
        use vardictrust_core::reference::{get_reference, Reference};
        use vardictrust_core::regions::Region;
        use vardictrust_core::sv::find_dup_disc;
        use vardictrust_core::types::{Pos0, Pos1};

        common::ensure_fastas_converted();
        let ws = common::data_root();
        let hg19_fa = ws.join("VarDictJava/testdata/fastas/hg19.fa");
        let hs38_fa = ws.join("VarDictJava/testdata/fastas/hs38DH.fa");
        let bam_dir =
            ws.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
        let dup_bam = bam_dir.join("Colo829.chr20.DUPDiscSV.bam");
        let inv_bam = bam_dir.join("Colo829.chr20.INVSV.bam");
        let inv5_bam = bam_dir.join("NA21144.chrom11.INV5Disc.bam");
        if !hg19_fa.is_file() || !hs38_fa.is_file() || !dup_bam.is_file() || !inv_bam.is_file() {
            return;
        }

        // Helper: copy a real git-tracked BAM slice and attach `fgumi` duplex consensus tags
        // (`cD:i:4`, `aD:i:2`, `bD:i:2`) to every mapped record while keeping sequences, CIGARs,
        // flags, mates, and coordinates 100% verbatim.
        let write_duplex_tagged_bam_copy = |src_bam: &Path, dst_bam: &Path| {
            use noodles::bam;
            use noodles::sam::alignment::io::Write as AlignmentWrite;
            use noodles::sam::alignment::record::data::field::Tag;
            use noodles::sam::alignment::record_buf::data::field::Value as BufValue;

            let mut reader = bam::io::reader::Builder.build_from_path(src_bam).unwrap();
            let header = reader.read_header().unwrap();
            let mut writer = bam::io::writer::Builder.build_from_path(dst_bam).unwrap();
            writer.write_header(&header).unwrap();
            let mut rec_buf = noodles::sam::alignment::RecordBuf::default();
            while reader.read_record_buf(&header, &mut rec_buf).unwrap() > 0 {
                rec_buf
                    .data_mut()
                    .insert(Tag::new(b'c', b'D'), BufValue::from(4i32));
                rec_buf
                    .data_mut()
                    .insert(Tag::new(b'a', b'D'), BufValue::from(2i32));
                rec_buf
                    .data_mut()
                    .insert(Tag::new(b'b', b'D'), BufValue::from(2i32));
                writer.write_alignment_record(&header, &rec_buf).unwrap();
            }
            writer.try_finish().unwrap();
            drop(writer);
            let bam::Index::Bai(bai) = bam::fs::index(dst_bam).unwrap() else {
                panic!("expected BAI index");
            };
            let bai_path = dst_bam.with_extension("bam.bai");
            bam::bai::fs::write(&bai_path, &bai).unwrap();
        };

        let parse_sv_f1r2_f2r1 = |vcf: &str, svtype: &str| -> Vec<(String, u32, u32)> {
            let mut out = Vec::new();
            for line in vcf.lines().filter(|l| !l.starts_with('#')) {
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() < 10 || !cols[7].contains(&format!("SVTYPE={svtype}")) {
                    continue;
                }
                let fmt_keys: Vec<&str> = cols[8].split(':').collect();
                let fmt_vals: Vec<&str> = cols[9].split(':').collect();
                let idx_f1r2 = fmt_keys.iter().position(|&k| k == "F1R2").unwrap();
                let idx_f2r1 = fmt_keys.iter().position(|&k| k == "F2R1").unwrap();
                let alt_f1r2: u32 = fmt_vals[idx_f1r2]
                    .split(',')
                    .nth(1)
                    .unwrap()
                    .parse()
                    .unwrap();
                let alt_f2r1: u32 = fmt_vals[idx_f2r1]
                    .split(',')
                    .nth(1)
                    .unwrap()
                    .parse()
                    .unwrap();
                out.push((format!("{}:{}", cols[0], cols[1]), alt_f1r2, alt_f2r1));
            }
            out
        };

        let dir = TempDir::new().unwrap();
        let dup_duplex_bam = dir.path().join("Colo829.chr20.DUPDiscSV.duplex.bam");
        let inv5_duplex_bam = dir.path().join("NA21144.chrom11.INV5Disc.duplex.bam");
        write_duplex_tagged_bam_copy(&dup_bam, &dup_duplex_bam);
        write_duplex_tagged_bam_copy(&inv5_bam, &inv5_duplex_bam);

        // Part 1: Direct `find_dup_disc` on real `Colo829.chr20.DUPDiscSV` reads carrying
        // `fgumi` duplex consensus tags (`cD:i:4`, `aD:i:2`, `bD:i:2`):
        let mut cfg_dup = Config {
            reference: hg19_fa.to_string_lossy().into_owned(),
            bam: dup_duplex_bam.to_string_lossy().into_owned(),
            compat: COMPAT_OFF,
            sv_min_len: 500,
            orientation_bias: Some(OrientationBiasConfig::default()),
            ..Config::default()
        };
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr20".to_string(), 63_025_520usize);
        let dup_reg = Region {
            chr: "chr20".to_string(),
            start: Pos1(47_124_930),
            end: Pos1(47_131_802),
            gene: "DUPDISC".to_string(),
            amplicon: None,
        };
        let mut ref_dup = Reference::new();
        get_reference(&dup_reg, 500, &chr_lens, &cfg_dup, &mut ref_dup).unwrap();
        let dup_recs = query_region(
            &dup_duplex_bam,
            "chr20",
            Pos0(47_124_929),
            Pos0(47_131_802),
            &cfg_dup,
        )
        .unwrap();
        let mut dup_parser = CigarParser::new_mut(&mut ref_dup, &dup_reg, &cfg_dup, false, 0, 0, 0);
        dup_parser.set_chr_len(63_025_520);
        for rec in &dup_recs {
            dup_parser.parse_cigar(rec).unwrap();
        }
        let mut vd_dup = dup_parser.into_variation_data();
        vardictrust_core::sv::filter_all_sv_structures_with_config(&mut vd_dup, &cfg_dup);
        find_dup_disc(
            &mut vd_dup,
            &dup_duplex_bam,
            &mut ref_dup,
            "chr20",
            &cfg_dup,
            &chr_lens,
        )
        .unwrap();
        let refined_dup_vars: Vec<_> = vd_dup
            .insertion_variants
            .iter()
            .flat_map(|(_, vm)| vm.map.iter())
            .filter(|(k, _)| k.contains("<dup"))
            .collect();
        assert!(
            !refined_dup_vars.is_empty()
                && refined_dup_vars
                    .iter()
                    .all(|(_, v)| (v.f1r2 + v.f2r1 + v.duplex_cnt) > 0 && v.duplex_cnt > 0),
            "find_dup_disc must propagate non-zero orientation/duplex_cnt into <dup> Variation, got: {:?}",
            refined_dup_vars
                .iter()
                .map(|(k, v)| (k, v.cnt, v.f1r2, v.f2r1, v.duplex_cnt))
                .collect::<Vec<_>>()
        );

        // Part 2: End-to-end VCF on Colo829.chr20.INVSV.bam + duplex-tagged Colo829.chr20.DUPDiscSV.bam
        // & NA21144.chrom11.INV5Disc.bam exercising both `find_dup_disc_paths` and `find_inv_disc_paths`:
        let vcf_colo_inv = run_core_vcf(&Config {
            reference: hg19_fa.to_string_lossy().into_owned(),
            bam: inv_bam.to_string_lossy().into_owned(),
            region: Some("chr20:46841555-46845755".to_string()),
            zero_based: true,
            zero_based_defined: true,
            freq: 0.001,
            af_threshold: 0.001,
            compat: COMPAT_OFF,
            orientation_bias: Some(OrientationBiasConfig::default()),
            ..Config::default()
        })
        .unwrap();
        let colo_inv_f1r2 = parse_sv_f1r2_f2r1(&vcf_colo_inv, "INV");
        assert!(
            colo_inv_f1r2.iter().any(|(_, f1, f2)| *f1 > 0 && *f2 > 0),
            "Colo829.chr20.INVSV.bam <INV> must emit non-zero F1R2/F2R1, got {colo_inv_f1r2:?}"
        );

        cfg_dup.bam = dup_duplex_bam.to_string_lossy().into_owned();
        cfg_dup.region = Some("chr20:47124929-47131802".to_string());
        cfg_dup.zero_based = true;
        cfg_dup.zero_based_defined = true;
        cfg_dup.freq = 0.001;
        cfg_dup.af_threshold = 0.001;
        cfg_dup.sv_min_len = 500;
        cfg_dup.vcf_min_splitreads = 0;
        cfg_dup.vcf_min_splitreads_explicit = true;
        let vcf_dup_disc = run_core_vcf(&cfg_dup).unwrap();
        let dup_disc_f1r2 = parse_sv_f1r2_f2r1(&vcf_dup_disc, "DUP");
        assert!(
            !dup_disc_f1r2.is_empty()
                && dup_disc_f1r2.iter().all(|(_, f1, f2)| *f1 > 0 && *f2 > 0),
            "find_dup_disc_paths <DUP> on duplex-tagged Colo829.chr20.DUPDiscSV.bam must propagate non-zero F1R2/F2R1, got {dup_disc_f1r2:?}"
        );

        let vcf_inv5_disc = run_core_vcf(&Config {
            reference: hs38_fa.to_string_lossy().into_owned(),
            bam: inv5_duplex_bam.to_string_lossy().into_owned(),
            region: Some("11:57970876-57971275".to_string()),
            zero_based: true,
            zero_based_defined: true,
            freq: 0.001,
            af_threshold: 0.001,
            compat: COMPAT_OFF,
            vcf_min_splitreads: 0,
            vcf_min_splitreads_explicit: true,
            orientation_bias: Some(OrientationBiasConfig::default()),
            ..Config::default()
        })
        .unwrap();
        let inv5_disc_f1r2 = parse_sv_f1r2_f2r1(&vcf_inv5_disc, "INV");
        assert!(
            !inv5_disc_f1r2.is_empty()
                && inv5_disc_f1r2.iter().all(|(_, f1, f2)| *f1 > 0 && *f2 > 0),
            "find_inv_disc_paths <INV> on duplex-tagged NA21144.chrom11.INV5Disc.bam must propagate non-zero F1R2/F2R1, got {inv5_disc_f1r2:?}"
        );

        // Part 3: `-t` (`dedup: true`) pre-tile `ext_feed` reuse across multiple pre-tile `first_pos`
        // groups on `Colo829.chr20.DUPDiscSV.bam` (`chr20:47124929-47131802`, `tile_size = 2_000`):
        let dedup_untiled = Config {
            reference: hg19_fa.to_string_lossy().into_owned(),
            bam: dup_bam.to_string_lossy().into_owned(),
            region: Some("chr20:47124929-47131802".to_string()),
            zero_based: true,
            zero_based_defined: true,
            freq: 0.001,
            af_threshold: 0.001,
            dedup: true,
            no_sv: true,
            threads: 1,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut dedup_tiled = dedup_untiled.clone();
        dedup_tiled.tile_size = Some(2_000);
        #[cfg(feature = "profile-counters")]
        let before_q = vardictrust_core::counters::snapshot()
            .get(vardictrust_core::counters::Ctr::QueryRegionCalls);
        let vcf_dedup_tiled = run_core_vcf(&dedup_tiled).unwrap();
        #[cfg(feature = "profile-counters")]
        let tiled_query_calls = vardictrust_core::counters::snapshot()
            .get(vardictrust_core::counters::Ctr::QueryRegionCalls)
            .saturating_sub(before_q);
        let vcf_dedup_untiled = run_core_vcf(&dedup_untiled).unwrap();
        assert_eq!(
            vcf_dedup_tiled, vcf_dedup_untiled,
            "dedup=true Tiled (tile_size=2000) must equal Untiled byte-for-byte"
        );
        #[cfg(feature = "profile-counters")]
        assert!(
            tiled_query_calls <= 12,
            "dedup=true across 4 tiles must reuse ext_feed per tile instead of re-opening O(K) times per pre-tile read (got QueryRegionCalls={tiled_query_calls})"
        );
    }

    /// Real-data provenance: NIST GIAB `HG008-T` (`GRCh38` `chr3:127561340-127561660`, local `157` ==
    /// `chr3:127561496 C>CA`, `MSI=12.0, MSILEN=1`), replaying verbatim `A00529` forward (`134M1I16M`)
    /// and reverse (`43M1I107M`) stutter reads + `A00593` `151M` wild-type reads (`AF = 2/212 = 0.0094 < 0.01`)
    /// across end-to-end single-sample, duplex-tagged (`aD:i:2, bD:i:2`), and paired somatic / LOH VCF runs.
    #[test]
    fn wave8_switch46_end_to_end_vcf_msi12_stutter_and_paired_loh_preservation() {
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record_buf::data::field::Value;
        use vardictrust_core::config::{CompatProfile, VcfThreshold};

        let dir = TempDir::new().expect("tempdir");
        let ref_c3: &[u8] = b"AAAAAATTAGCCGGGCGAGGTGGCGGGTGCCTGTAGTCCCAGCTAGCTACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCTGGGAGGCAGAGCTTGCAGCGAGCCAAGATTGTGCCACTGCACTCCAGCCTAGGCGACAGAGTGAGACTCTGTCAAAAAAAAAAAGAAGAAGGAGAATCTGCAGAAGGAGTGAGAATTCAGGTTCTGTGATGTCACCTCACCGTTCCCAATGCAATGCTGATTTTCCCCTTAGGTGTGCCTGCTCTGTGGAGCCACCACTGTCTATTACAGTTTTAGGAACCCAGCTGCTCCCCAGGC";
        let fa_c3 = write_multi_contig_fasta(dir.path(), "sw46_c3", &[("chr3", ref_c3)]);

        let wt_fwd = (
            "A00593:751:HVWWFDSX7:2:1256:23366:33786",
            0u16,
            43usize,
            b"CTAGCTACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCTGGGAGGCAGAGCTTGCAGCGAGCCAAGATTGTGCCACTGCACTCCAGCCTAGGCGACAGAGTGAGACTCTGTCAAAAAAAAAAAGAAGAAGGAGAATCTGCAGAAGGAG".as_slice(),
            b"F,FFFFFF,FFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFF:FFF,FFF:FFFFFFFFFFFFFFF:F:F:FFFF,FF,FF,:FFFF:F:FFF:F:FFF,F,FFFFFFFFF:FFFFFFFF,:,,FFFF,FFF,FFF".as_slice(),
        );
        let wt_rev = (
            "A00593:751:HVWWFDSX7:2:2429:9444:20259",
            16u16,
            41usize,
            b"AGCTAGCTACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCTGGGAGGCAGAGCTTGCAGCGAGCCAAGATTGTGCCACTGCACTCCAGCCTAGGCGACAGAGTGAGACTCTGTCAAAAAAAAAAAGAAGAAGGAGAATCTGCAGAAGG".as_slice(),
            b"F,FF:,FF:FF,FFF,F::FFFFF,FFFFF:,F:F:FFF,FFFF:F::,FFF:FFFFFFFFF:F,FFFFFFFFFFFF:FFFF::FFF,FF:FFFFFFF:FFF,FFF:FF::FFFFF,FFFFFFFFFFFFFFFFFFFFFF,:FFFFFFFFFF".as_slice(),
        );
        let ins_fwd = (
            "A00529:715:HM2CNDSX7:2:2130:2184:30671",
            99u16,
            24usize,
            &[(134usize, Kind::Match), (1, Kind::Insertion), (16, Kind::Match)][..],
            b"CGGGTGCCTGTAGTCCCAGCTAGCTACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCTGGGAGGCAGAGCTTGCAGCGAGCCAAGATTGTGCCACTGCACTCCAGCCTAGGCGACAGAGTGAGACTCTGTCAAAAAAAAAAAAGAAGA".as_slice(),
            b"FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF,FFFFFFFF,F:,F:,".as_slice(),
        );
        let ins_rev = (
            "A00529:715:HM2CNDSX7:2:1210:10610:31328",
            147u16,
            115usize,
            &[(43usize, Kind::Match), (1, Kind::Insertion), (107, Kind::Match)][..],
            b"GTTCCACTGCAATCCAGCCTAGGCGAAAGATTGATACTCTGTCAAAAAAAAAAAAGAAGAAGGAGAATCTGCAGAAGGAGTGAGAATTCAGGTTCTGTGATGTCACCTCACCGTTCCCAATGCAATGCTGATTTTCCCCTTAGGTGTGCCT".as_slice(),
            b",F,:FF,,FF,,,:F,,:F,:,F:,,,F,,,,F,,,:,F,:F,FFFFFFFFFFFFFFFF:FFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF".as_slice(),
        );

        let build_stutter_bam =
            |stem: &str, with_duplex: bool, n_ins_copies: usize, n_wt_pairs: usize| {
                let p = dir.path().join(format!("{stem}.bam"));
                let mut recs = Vec::new();
                for k in 0..n_wt_pairs {
                    for &(qn, flg, st, sq, ql) in &[wt_fwd, wt_rev] {
                        let phred: Vec<u8> = ql.iter().map(|b| b.saturating_sub(33)).collect();
                        recs.push(mk_contig_rec(
                            &format!("{qn}_{k}"),
                            0,
                            if (flg & 0x10) != 0 {
                                Flags::REVERSE_COMPLEMENTED
                            } else {
                                Flags::empty()
                            },
                            st,
                            &[(sq.len(), Kind::Match)],
                            sq.to_vec(),
                            phred,
                            None,
                        ));
                    }
                }
                for c_idx in 0..n_ins_copies {
                    for &(qn, flg, st, cig, sq, ql) in &[ins_fwd, ins_rev] {
                        let phred: Vec<u8> = ql.iter().map(|b| b.saturating_sub(33)).collect();
                        let mut r = mk_contig_rec(
                            &format!("{qn}_{c_idx}"),
                            0,
                            if (flg & 0x10) != 0 {
                                Flags::REVERSE_COMPLEMENTED
                            } else {
                                Flags::empty()
                            },
                            st,
                            cig,
                            sq.to_vec(),
                            phred,
                            None,
                        );
                        if with_duplex {
                            r.data_mut().insert(Tag::new(b'c', b'D'), Value::Int32(4));
                            r.data_mut().insert(Tag::new(b'a', b'D'), Value::Int32(2));
                            r.data_mut().insert(Tag::new(b'b', b'D'), Value::Int32(2));
                        }
                        recs.push(r);
                    }
                }
                recs.sort_by_key(|r| r.alignment_start().unwrap().get());
                write_multi_contig_bam(&p, &[("chr3", ref_c3.len())], recs)
                    .expect("write stutter bam");
                p
            };

        // 105 WT pairs (210 reads) + 1 ins pair (2 reads) => DP = 212, VD = 2, AF = 0.0094 < 0.01
        let bam_stutter = build_stutter_bam("stutter_nodup", false, 1, 105);
        let bam_duplex = build_stutter_bam("stutter_dup", true, 1, 105);
        // Pure WT BAM (20 reads, VD = 0) & het BAM (8 ins + 12 WT = 20 reads, VD = 8, AF = 0.40)
        let bam_wt = build_stutter_bam("wt_only", false, 0, 10);
        let bam_het = build_stutter_bam("het_norm", false, 4, 6);

        let single_cfg = |bam_p: &std::path::Path, compat: CompatProfile| Config {
            reference: fa_c3.to_string_lossy().into_owned(),
            bam: bam_p.to_string_lossy().into_owned(),
            sample: "HG008".to_string(),
            sample_explicit: true,
            region: Some("chr3:145-175".to_string()),
            min_reads: 2,
            freq: 0.005,
            af_threshold: 0.005,
            vcf_af: Some(VcfThreshold::new(0.005)),
            vcf_min_vd: Some(VcfThreshold::new(2)),
            compat,
            ..Config::default()
        };

        // Single-sample non-duplex: PASS in vardictjava, MSI12 under Switch 46 & COMPAT_OFF
        let vcf_vj = run_core_vcf(&single_cfg(&bam_stutter, COMPAT_VARDICTJAVA_1_8_3)).unwrap();
        assert!(
            extract_variants(&vcf_vj)
                .iter()
                .any(|r| r.starts_with("chr3\t157\t.\tC\tCA\t") && r.contains("\tPASS\t")),
            "default parity must keep PASS on <1% MSI=12 stutter, got:\n{vcf_vj}"
        );
        for compat in [CompatProfile::only_switch(45).unwrap(), COMPAT_OFF] {
            let vcf_s46 = run_core_vcf(&single_cfg(&bam_stutter, compat)).unwrap();
            assert!(
                extract_variants(&vcf_s46)
                    .iter()
                    .any(|r| r.starts_with("chr3\t157\t.\tC\tCA\t") && r.contains("\tMSI12\t")),
                "Switch 46 must filter <1% MSI=12 non-duplex stutter with MSI12, got:\n{vcf_s46}"
            );
        }

        // Single-sample duplex-confirmed (Switch 42 + Switch 46 in COMPAT_OFF): PASS preserved!
        let vcf_dup = run_core_vcf(&single_cfg(&bam_duplex, COMPAT_OFF)).unwrap();
        assert!(
            extract_variants(&vcf_dup)
                .iter()
                .any(|r| r.starts_with("chr3\t157\t.\tC\tCA\t") && r.contains("\tPASS\t")),
            "duplex_cnt >= 1 under COMPAT_OFF must preserve PASS on sub-1% duplex indel, got:\n{vcf_dup}"
        );

        // Paired somatic stutter (`bam_stutter | bam_wt`): MSI12 under COMPAT_OFF
        let paired_som_vcf = run_core_vcf(&Config {
            reference: fa_c3.to_string_lossy().into_owned(),
            bam: format!("{}|{}", bam_stutter.display(), bam_wt.display()),
            sample: "T|N".to_string(),
            sample_explicit: true,
            region: Some("chr3:145-175".to_string()),
            fisher: true,
            min_reads: 2,
            freq: 0.005,
            af_threshold: 0.005,
            vcf_af: Some(VcfThreshold::new(0.005)),
            vcf_min_vd: Some(VcfThreshold::new(2)),
            compat: COMPAT_OFF,
            ..Config::default()
        })
        .unwrap();
        assert!(
            extract_variants(&paired_som_vcf)
                .iter()
                .any(|r| r.starts_with("chr3\t157\t.\tC\tCA\t") && r.contains("\tMSI12\t")),
            "paired somatic <1% MSI=12 stutter must receive MSI12 under COMPAT_OFF, got:\n{paired_som_vcf}"
        );

        // Paired germline LOH (`bam_wt | bam_het`, tumor VD=0 / AF=0.0, normal AF=0.40, StrongLOH under --paired-strict):
        // MUST NOT receive MSI12!
        let paired_loh_vcf = run_core_vcf(&Config {
            reference: fa_c3.to_string_lossy().into_owned(),
            bam: format!("{}|{}", bam_wt.display(), bam_het.display()),
            sample: "T|N".to_string(),
            sample_explicit: true,
            region: Some("chr3:145-175".to_string()),
            fisher: true,
            vcf_paired_strict: true,
            min_reads: 2,
            freq: 0.005,
            af_threshold: 0.005,
            compat: COMPAT_OFF,
            ..Config::default()
        })
        .unwrap();
        let loh_rows = extract_variants(&paired_loh_vcf);
        assert!(
            loh_rows.iter().any(|r| {
                r.starts_with("chr3\t157\t.\tC\tCA\t")
                    && r.contains("STATUS=StrongLOH;")
                    && !r.split('\t').nth(6).unwrap().contains("MSI12")
            }),
            "paired StrongLOH indel with tumor AF=0.0 must never receive MSI12, got:\n{paired_loh_vcf}"
        );
    }

    fn find_bcftools_bin() -> Option<std::path::PathBuf> {
        if let Ok(p) = std::env::var("BCFTOOLS_BIN") {
            let pb = std::path::PathBuf::from(p);
            if pb.is_file() {
                return Some(pb);
            }
        }
        if let Ok(path_var) = std::env::var("PATH") {
            for dir in std::env::split_paths(&path_var) {
                let cand = dir.join("bcftools");
                if cand.is_file() {
                    return Some(cand);
                }
            }
        }
        if let Ok(home) = std::env::var("HOME") {
            for rel in [
                "miniconda3/envs/g4-tools/bin/bcftools",
                "miniconda3/envs/vardict-oracle/bin/bcftools",
                "mambaforge/envs/g4-tools/bin/bcftools",
            ] {
                let cand = std::path::PathBuf::from(&home).join(rel);
                if cand.is_file() {
                    return Some(cand);
                }
            }
        }
        None
    }

    /// Real-data provenance: NIST GIAB `HG002` PacBio Revio HiFi (`HG002.hifi.chr20_10_11p5M.bam`,
    /// `GRCh38` `chr20:10,807,816-10,808,434` `618 bp` heterozygous `<INV>` in
    /// `fixtures/v120/v120_real_loci.tsv.gz` group `hg002_hifi_inv_10807816` on `REF inv_10807816`).
    #[test]
    fn task22_hg002_hifi_saz_inv_10807816_bam_cram_and_tiled_parity() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let inv_ref = loci.refs.get("inv_10807816").expect("inv_10807816 ref");
        let inv_sams = loci
            .sam_groups
            .get("hg002_hifi_inv_10807816")
            .expect("hg002_hifi_inv_10807816 sams");
        let selected: Vec<&str> = inv_sams.iter().map(String::as_str).collect();
        let (fa_path, bam_path) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "hg002_inv", inv_ref, &selected);
        let cram_path =
            common::write_cram_from_bam_and_fasta(dir.path(), "hg002_inv", &fa_path, &bam_path);

        let offset = (inv_ref.start1 - 1) as i32;
        let expected_pos = 10_807_816 - offset; // 9839
        let expected_end = 10_808_434 - offset; // 10457
        let region_str = format!("{}:1-{}", inv_ref.chrom, inv_ref.seq.len());

        // 1. Default `--compat=vardictjava` and short-read `--compat=off` (`preset: None`) must NOT chain SA:Z!
        for non_lr_compat in [COMPAT_VARDICTJAVA_1_8_3, COMPAT_OFF] {
            let vcf_non_lr = run_core_vcf(&Config {
                reference: fa_path.to_string_lossy().into_owned(),
                bam: bam_path.to_string_lossy().into_owned(),
                sample: "HG002".to_string(),
                sample_explicit: true,
                region: Some(region_str.clone()),
                compat: non_lr_compat,
                ..Config::default()
            })
            .expect("non-longread VCF");
            assert!(
                !extract_variants(&vcf_non_lr)
                    .iter()
                    .any(|r| r.contains("\t<INV>\t")),
                "SA:Z chaining must be gated strictly on --preset hifi|ont, got:\n{vcf_non_lr}"
            );
        }

        // 2a. `--preset hifi` with `sv_min_len: 100` (`618 >= 100`) recovers exact PASS symbolic `<INV>` (`VD=4, DP=8, AF=0.5, SVLEN=618, SPLITREAD=4`).
        let base_hifi_cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            bam: bam_path.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(region_str.clone()),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            sv_min_len: 100,
            min_reads: 3,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        };
        let vcf_bam_untiled = run_core_vcf(&base_hifi_cfg).expect("HiFi BAM untiled VCF");
        let inv_prefix = format!("{}\t{expected_pos}\t.\t", inv_ref.chrom);
        let inv_row = extract_variants(&vcf_bam_untiled)
            .into_iter()
            .find(|r| r.starts_with(&inv_prefix) && r.contains("\t<INV>\t"))
            .unwrap_or_else(|| {
                panic!(
                    "expected HG002 <INV> at {}:{} in:\n{vcf_bam_untiled}",
                    inv_ref.chrom, expected_pos
                )
            });
        assert!(
            inv_row.contains("\tPASS\t")
                && inv_row.contains(&format!(";DP=8;END={expected_end};VD=4;AF=0.5;"))
                && inv_row.contains(";SVTYPE=INV;SVLEN=618;SPLITREAD=4;SPANPAIR=0"),
            "unexpected HG002 <INV> fields: {inv_row}"
        );

        // 2b. Default `sv_min_len: 1_000` (`618 < 1_000`) materializes explicit non-symbolic `REF`/`ALT` (`0` `<INV>` tokens) with `BAM == CRAM` & `Tiled == Untiled`.
        let mut explicit_hifi_cfg = base_hifi_cfg.clone();
        explicit_hifi_cfg.sv_min_len = 1_000;
        let vcf_explicit_untiled =
            run_core_vcf(&explicit_hifi_cfg).expect("HiFi explicit < sv_min_len Inv VCF");
        assert!(
            !extract_variants(&vcf_explicit_untiled)
                .iter()
                .any(|r| r.contains("\t<INV>\t")),
            "618 bp SA:Z inversion < sv_min_len=1000 must materialize explicit REF/ALT without <INV>, got:\n{vcf_explicit_untiled}"
        );
        let explicit_inv_row = extract_variants(&vcf_explicit_untiled)
            .into_iter()
            .find(|r| {
                let c: Vec<&str> = r.split('\t').collect();
                c.len() >= 8 && c[3].len() == 618 && c[4].len() == 618 && c[6] == "PASS"
            })
            .unwrap_or_else(|| {
                panic!("expected explicit 618-bp inversion row in:\n{vcf_explicit_untiled}")
            });
        assert!(
            explicit_inv_row.contains(";VD=4;")
                && explicit_inv_row.contains(";SPLITREAD=4;SPANPAIR=0"),
            "unexpected explicit 618-bp inversion row: {explicit_inv_row}"
        );
        let mut explicit_cram_cfg = explicit_hifi_cfg.clone();
        explicit_cram_cfg.bam = cram_path.to_string_lossy().into_owned();
        assert_eq!(
            vcf_explicit_untiled,
            run_core_vcf(&explicit_cram_cfg).expect("explicit Inv CRAM VCF"),
            "explicit < sv_min_len SA:Z Inv BAM == CRAM"
        );
        let mut explicit_tiled_cfg = explicit_hifi_cfg;
        explicit_tiled_cfg.tile_size = Some(3_000);
        assert_eq!(
            vcf_explicit_untiled,
            run_core_vcf(&explicit_tiled_cfg).expect("explicit Inv tiled VCF"),
            "explicit < sv_min_len SA:Z Inv Tiled == Untiled"
        );

        // 3. `BAM == CRAM` parity on the exact same `SA:Z` reads!
        let mut cram_cfg = base_hifi_cfg.clone();
        cram_cfg.bam = cram_path.to_string_lossy().into_owned();
        let vcf_cram = run_core_vcf(&cram_cfg).expect("HiFi CRAM VCF");
        assert_eq!(
            vcf_bam_untiled, vcf_cram,
            "BAM and CRAM must produce byte-identical VCF on SA:Z <INV>"
        );

        // 4. `Tiled == Untiled` bit-for-bit parity (`tile_size = 3,000 bp` splitting across 8 tiles!).
        let mut tiled_cfg = base_hifi_cfg.clone();
        tiled_cfg.tile_size = Some(3_000);
        let vcf_bam_tiled = run_core_vcf(&tiled_cfg).expect("HiFi BAM tiled VCF");
        assert_eq!(
            vcf_bam_untiled, vcf_bam_tiled,
            "Tiled (3 kbp) and Untiled must produce byte-identical VCF on SA:Z <INV>"
        );
    }

    /// Real-data provenance: NIST GIAB `HG008` V0.6 somatic SV truth & tumor/normal HiFi+ONT alignments
    /// (`SV_151` `chr20:21980692-22025084` `-44,392 bp <DEL>`, `SV_155` `chr20:51796494-51797862`
    /// `-1,368 bp <DEL>`, `SV_152`/`SV_197` `chr20:38428244-38429604` `INV:DUP` with inter-chr `chr2`
    /// `SA:Z` segments), plus real `HG002` HiFi reads testing intra-contig `<INS>` (`end_p == pos && svlen > 0`)
    /// and `<DUP>` (`pre_anchored_dup = false` under `Switch 45`).
    #[test]
    fn task22_hg008_v06_somatic_svs_del44k_del1368_invdup_and_ins_anchoring() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();

        // (A) SV_151: 44,392 bp somatic <DEL> (paired Tumor|Normal + Tiled == Untiled across 44 kbp span)
        {
            let sv_ref = loci.refs.get("hg008_v06_sv_del44k").unwrap();
            let t_sams: Vec<&str> = loci
                .sam_groups
                .get("hg008_hifi_t_del44k")
                .unwrap()
                .iter()
                .chain(loci.sam_groups.get("hg008_ont_t_del44k").unwrap().iter())
                .map(String::as_str)
                .collect();
            let n_sams: Vec<&str> = loci
                .sam_groups
                .get("hg008_hifi_n_del44k")
                .unwrap()
                .iter()
                .map(String::as_str)
                .collect();
            let (fa_44k, bam_t_44k) =
                common::write_v120_shifted_fasta_and_bam(dir.path(), "del44k_t", sv_ref, &t_sams);
            let (_fa_n, bam_n_44k) =
                common::write_v120_shifted_fasta_and_bam(dir.path(), "del44k_n", sv_ref, &n_sams);
            let offset = (sv_ref.start1 - 1) as i32;
            let exp_pos = 21_980_692 - offset;
            let exp_end = 22_025_084 - offset;
            let cfg_untiled = Config {
                reference: fa_44k.to_string_lossy().into_owned(),
                bam: format!("{}|{}", bam_t_44k.display(), bam_n_44k.display()),
                sample: "HG008_T|HG008_N".to_string(),
                sample_explicit: true,
                region: Some(format!("chr20:1-{}", sv_ref.seq.len())),
                preset: Some(WorkflowPreset::Hifi),
                compat: COMPAT_OFF,
                tile_size: Some(vardictrust_core::MAX_TILE_SIZE),
                fisher: true,
                min_reads: 2,
                freq: 0.10,
                af_threshold: 0.10,
                max_mismatches: 200,
                indel_size: 2_000,
                vcf_pstd_filter: false,
                vcf_max_nm: None,
                ..Config::default()
            };
            let vcf_untiled = run_core_vcf(&cfg_untiled).expect("del44k untiled");
            let del_row = extract_variants(&vcf_untiled)
                .into_iter()
                .find(|r| r.contains("\t<DEL>\t"))
                .unwrap_or_else(|| panic!("expected SV_151 <DEL> in:\n{vcf_untiled}"));
            assert!(
                del_row.starts_with(&format!("chr20\t{exp_pos}\t.\t"))
                    && del_row.contains("\tPASS\t")
                    && del_row.contains("STATUS=StrongSomatic;")
                    && del_row.contains(&format!(";END={exp_end};SVTYPE=DEL;SVLEN=-44392;"))
                    && del_row.contains(";SPLITREAD=5;SPANPAIR=0"),
                "unexpected SV_151 somatic <DEL>: {del_row}"
            );

            let mut cfg_tiled = cfg_untiled.clone();
            cfg_tiled.tile_size = Some(15_000);
            let vcf_tiled = run_core_vcf(&cfg_tiled).expect("del44k tiled");
            assert_eq!(
                vcf_untiled, vcf_tiled,
                "Tiled (15 kbp across 44 kbp deletion) must match Untiled bit-for-bit"
            );
        }

        // (B) SV_155: 1,368 bp <DEL> combining 2 inline `1368D` CIGAR reads + 1 `SA:Z` split read (`VD=3`, single record!)
        {
            let sv_ref = loci.refs.get("hg008_v06_sv_del1368").unwrap();
            let t_sams: Vec<&str> = loci
                .sam_groups
                .get("hg008_hifi_t_del1368")
                .unwrap()
                .iter()
                .map(String::as_str)
                .collect();
            let (fa_1368, bam_1368) =
                common::write_v120_shifted_fasta_and_bam(dir.path(), "del1368", sv_ref, &t_sams);
            let vcf_1368 = run_core_vcf(&Config {
                reference: fa_1368.to_string_lossy().into_owned(),
                bam: bam_1368.to_string_lossy().into_owned(),
                sample: "HG008_T".to_string(),
                sample_explicit: true,
                region: Some(format!("chr20:1-{}", sv_ref.seq.len())),
                preset: Some(WorkflowPreset::Hifi),
                compat: COMPAT_OFF,
                min_reads: 3,
                freq: 0.10,
                af_threshold: 0.10,
                max_mismatches: 200,
                indel_size: 2_000,
                vcf_pstd_filter: false,
                vcf_max_nm: None,
                ..Config::default()
            })
            .expect("del1368 VCF");
            let del_rows: Vec<String> = extract_variants(&vcf_1368)
                .into_iter()
                .filter(|r| r.contains("\t<DEL>\t"))
                .collect();
            assert_eq!(
                del_rows.len(),
                1,
                "inline 1368D + SA:Z split read must unify into 1 <DEL> record, got: {del_rows:?}"
            );
            assert!(
                del_rows[0].contains(";SVTYPE=DEL;SVLEN=-1368;") && del_rows[0].contains(";VD=3;"),
                "unified SV_155 <DEL> must have VD=3 and SVLEN=-1368, got: {}",
                del_rows[0]
            );
        }

        // (C) SV_152/SV_197: INV:DUP (`hg008_hifi_t_invdup` & `hg008_ont_t_invdup`) with inter-chr `chr2` SA:Z untouched
        for (grp, preset, exp_vd) in [
            ("hg008_hifi_t_invdup", WorkflowPreset::Hifi, 3),
            ("hg008_ont_t_invdup", WorkflowPreset::Ont, 4),
        ] {
            let sv_ref = loci.refs.get("hg008_v06_sv_invdup").unwrap();
            let sams: Vec<&str> = loci
                .sam_groups
                .get(grp)
                .unwrap()
                .iter()
                .map(String::as_str)
                .collect();
            let (fa_id, bam_id) =
                common::write_v120_shifted_fasta_and_bam(dir.path(), grp, sv_ref, &sams);
            let offset = (sv_ref.start1 - 1) as i32;
            let exp_pos = 38_428_242 - offset; // 1-bp upstream anchor of 38428243..38429604
            let vcf_id = run_core_vcf(&Config {
                reference: fa_id.to_string_lossy().into_owned(),
                bam: bam_id.to_string_lossy().into_owned(),
                sample: "HG008_T".to_string(),
                sample_explicit: true,
                region: Some(format!("chr20:1-{}", sv_ref.seq.len())),
                preset: Some(preset),
                compat: COMPAT_OFF,
                min_reads: 2,
                freq: 0.10,
                af_threshold: 0.10,
                max_mismatches: 500,
                indel_size: 2_000,
                vcf_pstd_filter: false,
                vcf_max_nm: None,
                ..Config::default()
            })
            .expect("invdup VCF");
            let inv_row = extract_variants(&vcf_id)
                .into_iter()
                .find(|r| r.contains("\t<INV>\t"))
                .unwrap_or_else(|| panic!("{grp}: expected <INV> in:\n{vcf_id}"));
            assert!(
                inv_row.starts_with(&format!("chr20\t{exp_pos}\t.\t"))
                    && inv_row.contains(";SVTYPE=INV;")
                    && inv_row.contains(&format!(";VD={exp_vd};"))
                    && !vcf_id.contains("chr2\t"),
                "{grp}: unexpected INV:DUP row or leaked inter-chr chr2 record: {inv_row}"
            );
        }

        // (D) Intra-contig `<INS>` (`end_p == pos && svlen > 0`) & `<DUP>` (`pre_anchored_dup = false` under Switch 45),
        // constructed from verbatim `HG002` HiFi reads (`150998117`, `143134756`, `227476049`, `158925845`).
        {
            let inv_ref = loci.refs.get("inv_10807816").unwrap();
            let wt_sams: Vec<&String> = loci
                .sam_groups
                .get("hg002_hifi_inv_10807816")
                .unwrap()
                .iter()
                .filter(|s| !s.contains("\tSA:Z:"))
                .collect();
            assert_eq!(wt_sams.len(), 4);

            // Targeted CIGAR/`SA:Z` tag-rewritten real-read unit check: preserve verbatim `HG002` HiFi
            // `SEQ`/`QUAL` bytes from `wt_sams[2..4]` while rewriting split CIGAR + `SA:Z` tags to exercise
            // unaligned 180 bp internal query `<INS>` and 200 bp tandem overlap `<DUP>` classification.
            let mut custom_sams: Vec<String> = vec![wt_sams[0].clone(), wt_sams[1].clone()];
            for (idx, raw) in wt_sams[2..4].iter().enumerate() {
                let cols: Vec<&str> = raw.split('\t').collect();
                let seq = cols[9];
                let qual = cols[10];
                let qname_ins = format!("{}_ins_{idx}", cols[0]);
                let g_anchor = inv_ref.start1 + 8_999; // local 9000: left [g_anchor-999..=g_anchor] (1000M), 180 bp unaligned query, right [g_anchor+1..=g_anchor+1000] (1000M)
                let g_left = g_anchor - 999;
                let g_right = g_anchor + 1;
                let tail_s = seq.len() - 1_000;
                let lead_s = 1_180usize;
                let trail_s = seq.len() - 2_180;
                let cig_a = format!("1000M{tail_s}S");
                let cig_b = format!("{lead_s}S1000M{trail_s}S");
                custom_sams.push(format!(
                    "{qname_ins}\t0\tchr20\t{g_left}\t60\t{cig_a}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_right},+,{cig_b},60,0;"
                ));
                custom_sams.push(format!(
                    "{qname_ins}\t2048\tchr20\t{g_right}\t60\t{cig_b}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_left},+,{cig_a},60,0;"
                ));

                // Tandem `<DUP>`: left [g_dup_lo..=g_dup_hi] (`200 bp` span = local `9501..=9700`), right restarts at `g_dup_lo`!
                let qname_dup = format!("{}_dup_{idx}", cols[0]);
                let g_dup_lo = inv_ref.start1 + 9_500; // local 9501
                let g_dup_left = g_dup_lo - 800; // 1001M ends at g_dup_lo + 200 (local 9701? 800+200 = 1000 -> 1000M ends at g_dup_lo + 199 = local 9700!)
                let tail_dup_a = seq.len() - 1_000;
                let trail_dup_b = seq.len() - 2_000;
                let cig_da = format!("1000M{tail_dup_a}S");
                let cig_db = format!("1000S1000M{trail_dup_b}S");
                custom_sams.push(format!(
                    "{qname_dup}\t0\tchr20\t{g_dup_left}\t60\t{cig_da}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_dup_lo},+,{cig_db},60,0;"
                ));
                custom_sams.push(format!(
                    "{qname_dup}\t2048\tchr20\t{g_dup_lo}\t60\t{cig_db}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_dup_left},+,{cig_da},60,0;"
                ));
            }
            let sam_refs: Vec<&str> = custom_sams.iter().map(String::as_str).collect();
            let (fa_id2, bam_id2) =
                common::write_v120_shifted_fasta_and_bam(dir.path(), "ins_dup", inv_ref, &sam_refs);
            let base_ins_dup_cfg = Config {
                reference: fa_id2.to_string_lossy().into_owned(),
                bam: bam_id2.to_string_lossy().into_owned(),
                sample: "HG002".to_string(),
                sample_explicit: true,
                region: Some(format!("chr20:1-{}", inv_ref.seq.len())),
                preset: Some(WorkflowPreset::Hifi),
                compat: COMPAT_OFF,
                sv_min_len: 100,
                min_reads: 2,
                freq: 0.05,
                af_threshold: 0.05,
                max_mismatches: 200,
                indel_size: 2_000,
                vcf_pstd_filter: false,
                vcf_max_nm: None,
                ..Config::default()
            };
            let vcf_ins_dup = run_core_vcf(&base_ins_dup_cfg).expect("symbolic ins_dup VCF");
            assert!(
                vcf_ins_dup.contains("##ALT=<ID=INS,Description=\"Insertion\">"),
                "COMPAT_OFF header must declare ##ALT=<ID=INS>"
            );
            let rows = extract_variants(&vcf_ins_dup);
            let ins_row = rows
                .iter()
                .find(|r| r.contains("\t<INS>\t"))
                .unwrap_or_else(|| panic!("expected <INS> row in:\n{vcf_ins_dup}"));
            assert!(
                ins_row.starts_with("chr20\t9000\t.\t")
                    && ins_row.contains(";END=9000;VD=2;")
                    && ins_row.contains(";SVTYPE=INS;SVLEN=180;SPLITREAD=2;SPANPAIR=0"),
                "expected <INS> with end_p == pos == 9000 and SVLEN=180, got: {ins_row}"
            );
            let dup_row = rows
                .iter()
                .find(|r| r.contains("\t<DUP>\t"))
                .unwrap_or_else(|| panic!("expected <DUP> row in:\n{vcf_ins_dup}"));
            assert!(
                dup_row.starts_with("chr20\t9500\t.\t")
                    && dup_row.contains(";END=9700;VD=2;")
                    && dup_row.contains(";SVTYPE=DUP;SVLEN=200;SPLITREAD=2;SPANPAIR=0"),
                "expected SA:Z <DUP> with pre_anchored_dup=false anchored at 9500..9700 (SVLEN=200), got: {dup_row}"
            );

            // Under default `sv_min_len: 1_000`, both `180 bp` Ins and `200 bp` Dup materialize explicit sequence-resolved REF/ALT!
            let mut explicit_ins_dup_cfg = base_ins_dup_cfg;
            explicit_ins_dup_cfg.sv_min_len = 1_000;
            let vcf_explicit =
                run_core_vcf(&explicit_ins_dup_cfg).expect("explicit < sv_min_len ins_dup VCF");
            let exp_rows = extract_variants(&vcf_explicit);
            assert!(
                !exp_rows
                    .iter()
                    .any(|r| r.contains("\t<INS>\t") || r.contains("\t<DUP>\t")),
                "180 bp Ins and 200 bp Dup < sv_min_len=1000 must materialize explicit REF/ALT, got:\n{vcf_explicit}"
            );
            assert!(
                exp_rows.iter().any(|r| {
                    let c: Vec<&str> = r.split('\t').collect();
                    c.len() >= 8
                        && c[4].len().saturating_sub(c[3].len()) == 180
                        && c[7].contains("SPLITREAD=2;SPANPAIR=0")
                }) && exp_rows.iter().any(|r| {
                    let c: Vec<&str> = r.split('\t').collect();
                    c.len() >= 8
                        && c[4].len().saturating_sub(c[3].len()) == 200
                        && c[7].contains("SPLITREAD=2;SPANPAIR=0")
                }),
                "expected explicit +180 bp and +200 bp VCF alleles, got:\n{vcf_explicit}"
            );
        }
    }

    /// Real-data provenance: NIST GIAB `HG008` ONT self-foldback hairpin artifacts (`hg008_ont_hairpin`
    /// `64dbed01` at `chr20:11012460` with empty `ML:B:C`, `hg008_ont_hairpin_11349` `2911a851` at
    /// `chr20:11349472` on `REF hg008_ont_stutter_11349710`), plus BAM/CRAM `SA` tag guard falsification
    /// (`Value::String`-only, `<= 65,536 B`, first-seen duplicate `SA`, `0x100` secondary skip, `MAPQ < 20`).
    #[test]
    fn task22_hg008_ont_hairpin_rejection_and_bam_cram_sa_guard_falsification() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();

        // 1. Both staged ONT self-foldback hairpins (`ov_frac >= 0.50`) must emit ZERO <INV>/SV calls!
        for (stem, ref_key, sam_key) in [
            ("hp_11012", "hg008_ont_hairpin", "hg008_ont_hairpin"),
            (
                "hp_11349",
                "hg008_ont_stutter_11349710",
                "hg008_ont_hairpin_11349",
            ),
        ] {
            let r_win = loci.refs.get(ref_key).unwrap();
            let sams: Vec<&str> = loci
                .sam_groups
                .get(sam_key)
                .unwrap()
                .iter()
                .map(String::as_str)
                .collect();
            let (fa_p, bam_p) =
                common::write_v120_shifted_fasta_and_bam(dir.path(), stem, r_win, &sams);
            let cram_p = common::write_cram_from_bam_and_fasta(dir.path(), stem, &fa_p, &bam_p);
            for input_p in [&bam_p, &cram_p] {
                let vcf_hp = run_core_vcf(&Config {
                    reference: fa_p.to_string_lossy().into_owned(),
                    bam: input_p.to_string_lossy().into_owned(),
                    sample: "HG008_ONT".to_string(),
                    sample_explicit: true,
                    region: Some(format!("chr20:1-{}", r_win.seq.len())),
                    preset: Some(WorkflowPreset::Ont),
                    compat: COMPAT_OFF,
                    min_reads: 1,
                    freq: 0.01,
                    af_threshold: 0.01,
                    max_mismatches: 500,
                    indel_size: 2_000,
                    vcf_pstd_filter: false,
                    vcf_max_nm: None,
                    ..Config::default()
                })
                .expect("ONT hairpin VCF");
                assert!(
                    !extract_variants(&vcf_hp)
                        .iter()
                        .any(|r| r.contains("\t<INV>\t") || r.contains(";SVTYPE=")),
                    "{stem} ({}): ONT self-foldback hairpin must be rejected by ov_frac < 0.50, got:\n{vcf_hp}",
                    input_p.display()
                );
            }
        }

        // 2. Guard falsification on real `hg002_hifi_inv_10807816` reads:
        //    - `0x100` secondary alignments skipped (Guard 1),
        //    - `min(mapq_A, mapq_B) < 20` skipped (Guard 2),
        //    - non-`Value::String` `SA:i:7` and `> 65,536 B` `SA:Z:` ignored -> `None`.
        let inv_ref = loci.refs.get("inv_10807816").unwrap();
        let inv_sams = loci.sam_groups.get("hg002_hifi_inv_10807816").unwrap();

        let mut falsified_sams: Vec<String> = Vec::new();
        let huge_sa = format!(
            "SA:Z:{};",
            "chr20,10807817,-,1855S618=9536S,60,0;".repeat(2_500)
        );
        assert!(huge_sa.len() > 75_000);
        let mut qname_mode: std::collections::BTreeMap<String, usize> =
            std::collections::BTreeMap::new();
        for line in inv_sams.iter() {
            if !line.contains("\tSA:Z:") {
                falsified_sams.push(line.clone());
                continue;
            }
            let mut cols: Vec<String> = line.split('\t').map(str::to_string).collect();
            let next_mode = qname_mode.len();
            let mode = *qname_mode.entry(cols[0].clone()).or_insert(next_mode);
            match mode % 4 {
                0 => {
                    // Mark secondary (0x100)
                    let f: u16 = cols[1].parse().unwrap();
                    cols[1] = (f | 0x100).to_string();
                }
                1 => {
                    // Drop segment MAPQ below 20
                    cols[4] = "19".to_string();
                    for aux in cols.iter_mut().skip(11) {
                        if aux.starts_with("SA:Z:") {
                            *aux = aux.replace(",60,", ",19,");
                        }
                    }
                }
                2 => {
                    // Replace SA:Z: with integer SA:i:1
                    for aux in cols.iter_mut().skip(11) {
                        if aux.starts_with("SA:Z:") {
                            *aux = "SA:i:1".to_string();
                        }
                    }
                }
                _ => {
                    // Replace SA:Z: with >65,536 B SA:Z:
                    for aux in cols.iter_mut().skip(11) {
                        if aux.starts_with("SA:Z:") {
                            *aux = huge_sa.clone();
                        }
                    }
                }
            }
            falsified_sams.push(cols.join("\t"));
        }
        let falsified_refs: Vec<&str> = falsified_sams.iter().map(String::as_str).collect();
        let (fa_f, bam_f) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "falsified_guards",
            inv_ref,
            &falsified_refs,
        );
        let cram_f =
            common::write_cram_from_bam_and_fasta(dir.path(), "falsified_guards", &fa_f, &bam_f);
        for p in [&bam_f, &cram_f] {
            let vcf_f = run_core_vcf(&Config {
                reference: fa_f.to_string_lossy().into_owned(),
                bam: p.to_string_lossy().into_owned(),
                sample: "HG002".to_string(),
                sample_explicit: true,
                region: Some(format!("chr20:1-{}", inv_ref.seq.len())),
                preset: Some(WorkflowPreset::Hifi),
                compat: COMPAT_OFF,
                min_reads: 1,
                freq: 0.01,
                af_threshold: 0.01,
                max_mismatches: 200,
                indel_size: 2_000,
                vcf_pstd_filter: false,
                vcf_max_nm: None,
                ..Config::default()
            })
            .expect("falsified guards VCF");
            assert!(
                !extract_variants(&vcf_f)
                    .iter()
                    .any(|r| r.contains("\t<INV>\t")),
                "secondary 0x100, MAPQ<20, non-String SA:i:, and >65536B SA:Z: must all be rejected ({}), got:\n{vcf_f}",
                p.display()
            );
        }

        // 3. When full staged `scratch/g4/v120/ont/HG008-{T,N}.ont.chr20_10_11p5M.bam` slices are present
        //    on disk, verify all opposite-strand ONT self-foldback hairpins across both BAMs are rejected
        //    (`0` multi-read `<INV>` clusters in `HG008-T` `chr20:10-11.5M`, preserving `chr20:10,807,817 <INV>` in `HG008-N`).
        let root = workspace_root();
        let ont_t_bam = root.join("scratch/g4/v120/ont/HG008-T.ont.chr20_10_11p5M.bam");
        let ont_n_bam = root.join("scratch/g4/v120/ont/HG008-N.ont.chr20_10_11p5M.bam");
        if ont_t_bam.exists() && ont_n_bam.exists() {
            let scan_cfg = Config {
                preset: Some(WorkflowPreset::Ont),
                compat: COMPAT_OFF,
                ..Config::default()
            };
            let count_sa_inv =
                |bam_p: &std::path::Path| -> (usize, Vec<vardictrust_core::sv::SaSvCandidate>) {
                    let mut feed = vardictrust_core::bam::query_region_iter(
                        bam_p,
                        "chr20",
                        vardictrust_core::types::Pos0(9_999_999),
                        vardictrust_core::types::Pos0(11_500_000),
                        &scan_cfg,
                    )
                    .expect("query ONT BAM");
                    let mut rec = vardictrust_core::bam::SamRecord::new();
                    let mut sa_records = 0usize;
                    let mut seen = vardictrust_core::sv::SaVoteFilterSet::default();
                    let mut cands = Vec::new();
                    while feed.next_into(&mut rec).expect("read ONT record") {
                        if rec.sa.is_some() && (rec.flags & 0x104) == 0 {
                            sa_records += 1;
                        }
                        vardictrust_core::sv::collect_sa_split_candidates(
                            &rec,
                            "chr20",
                            vardictrust_core::variations::ReadOrientation::Unpaired,
                            rec.nm.unwrap_or(0).max(0),
                            &mut seen,
                            &mut cands,
                            &scan_cfg,
                        );
                    }
                    (sa_records, cands)
                };
            let (t_sa_recs, t_cands) = count_sa_inv(&ont_t_bam);
            let (n_sa_recs, n_cands) = count_sa_inv(&ont_n_bam);
            assert!(
                t_sa_recs + n_sa_recs >= 900,
                "expected >= 900 ONT SA:Z records across HG008-T/N chr20:10-11.5M, got {}",
                t_sa_recs + n_sa_recs
            );
            assert!(
                !t_cands
                    .iter()
                    .any(|c| c.svtype == vardictrust_core::sv::SaSvType::Inv && c.variation.cnt >= 2),
                "HG008-T ONT chr20:10-11.5M must have 0 multi-read false <INV> clusters after hairpin guard, got: {:?}",
                t_cands
                    .iter()
                    .filter(|c| c.svtype == vardictrust_core::sv::SaSvType::Inv && c.variation.cnt >= 2)
                    .map(|c| (c.bp_lo, c.bp_hi, c.variation.cnt))
                    .collect::<Vec<_>>()
            );
            assert!(
                n_cands.iter().any(|c| {
                    c.svtype == vardictrust_core::sv::SaSvType::Inv
                        && (c.bp_lo - 10_807_817).abs() <= 5
                        && (c.svlen - 618).abs() <= 5
                }),
                "HG008-N ONT chr20:10-11.5M must retain genuine germline 618 bp <INV> at 10,807,817"
            );
        }
    }

    /// Real-data provenance: Guard (6) 1-read normal `SA:Z` somatic veto (`N_sa_vd >= 2 || N_sa_af >= 0.02 -> Germline`)
    /// on `chr20:10,807,816 <INV>`, pairing `hg002_hifi_inv_10807816` (`4/8` `<INV>`) as tumor against
    /// `hg008_ont_n_inv_10807816` (`3713f0aa` 1-read normal ONT `SA:Z` + 4 wild-type normal reads, `N_sa_af = 1/5 = 0.20`).
    #[test]
    fn task22_normal_saz_one_read_somatic_veto() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let inv_ref = loci.refs.get("inv_10807816").unwrap();
        let t_sams: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi_inv_10807816")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let wt_only: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi_inv_10807816")
            .unwrap()
            .iter()
            .filter(|s| !s.contains("\tSA:Z:"))
            .map(String::as_str)
            .collect();
        let mut n_1read_sams: Vec<&str> = wt_only.clone();
        for s in loci.sam_groups.get("hg008_ont_n_inv_10807816").unwrap() {
            n_1read_sams.push(s.as_str());
        }

        let (fa_p, bam_t) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "veto_t", inv_ref, &t_sams);
        let (_fa_wt, bam_n_clean) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "veto_n_clean", inv_ref, &wt_only);
        let (_fa_n1, bam_n_1read) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "veto_n_1read",
            inv_ref,
            &n_1read_sams,
        );

        let mk_paired_cfg = |bam_n: &std::path::Path, sv_min_len: u32| Config {
            reference: fa_p.to_string_lossy().into_owned(),
            bam: format!("{}|{}", bam_t.display(), bam_n.display()),
            sample: "TUMOR|NORMAL".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:1-{}", inv_ref.seq.len())),
            preset: Some(WorkflowPreset::Ont),
            compat: COMPAT_OFF,
            sv_min_len,
            fisher: true,
            vcf_pval: 0.25,
            min_reads: 3,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 500,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        };

        // (A) Symbolic (`sv_min_len = 100`) & (B) Explicit (`sv_min_len = 1_000`) 1-read normal SA:Z veto!
        for sv_min_len in [100, 1_000] {
            let is_match_inv = |r: &str| -> bool {
                if sv_min_len == 100 {
                    r.contains("\t<INV>\t")
                } else {
                    let c: Vec<&str> = r.split('\t').collect();
                    c.len() >= 8 && c[3].len() == 618 && c[4].len() == 618
                }
            };
            let vcf_clean =
                run_core_vcf(&mk_paired_cfg(&bam_n_clean, sv_min_len)).expect("clean normal VCF");
            let row_clean = extract_variants(&vcf_clean)
                .into_iter()
                .find(|r| is_match_inv(r))
                .expect("tumor inversion present");
            assert!(
                row_clean.contains("STATUS=StrongSomatic;"),
                "clean normal must keep StrongSomatic (sv_min_len={sv_min_len}), got: {row_clean}"
            );

            let vcf_veto = run_core_vcf(&mk_paired_cfg(&bam_n_1read, sv_min_len))
                .expect("1-read normal veto VCF");
            let row_veto = extract_variants(&vcf_veto)
                .into_iter()
                .find(|r| is_match_inv(r))
                .expect("vetoed inversion present");
            assert!(
                row_veto.contains("STATUS=Germline;"),
                "1-read normal SA:Z with N_sa_af >= 0.02 must veto StrongSomatic to STATUS=Germline (sv_min_len={sv_min_len}), got: {row_veto}"
            );
            let mut cfg_veto_tiled = mk_paired_cfg(&bam_n_1read, sv_min_len);
            cfg_veto_tiled.tile_size = Some(3_000);
            let vcf_veto_tiled =
                run_core_vcf(&cfg_veto_tiled).expect("1-read normal veto split-tile VCF");
            assert_eq!(
                extract_variants(&vcf_veto_tiled),
                extract_variants(&vcf_veto),
                "1-read normal SA:Z somatic veto must satisfy Tiled == Untiled (sv_min_len={sv_min_len})"
            );
        }
    }

    /// Real-data provenance: `Switch 49` (`sv_downstream_vcf_interop`) zero-warning downstream VCF
    /// interoperability with `noodles::vcf`, `bcftools norm`, and `bcftools concat -a` when combining
    /// `VarDictRust --compat=off` paired somatic SV VCFs with verbatim NIST GIAB `HG008` V0.6 external
    /// SV/`BND` records (`SV_224` `chr6:72018340 G]chr8:44599090]` + `hg008_v06_sv_chr20` rows).
    #[test]
    fn task22_switch49_downstream_vcf_interop_bcftools_norm_and_concat_bnd_sv224() {
        use std::process::Command;
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let sv_ref = loci.refs.get("hg008_v06_sv_del44k").unwrap();
        let t_sams: Vec<&str> = loci
            .sam_groups
            .get("hg008_hifi_t_del44k")
            .unwrap()
            .iter()
            .chain(loci.sam_groups.get("hg008_ont_t_del44k").unwrap().iter())
            .map(String::as_str)
            .collect();
        let n_sams: Vec<&str> = loci
            .sam_groups
            .get("hg008_hifi_n_del44k")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_p, bam_t) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "interop_t", sv_ref, &t_sams);
        let (_fa_n, bam_n) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "interop_n", sv_ref, &n_sams);

        let vr_vcf = run_core_vcf(&Config {
            reference: fa_p.to_string_lossy().into_owned(),
            bam: format!("{}|{}", bam_t.display(), bam_n.display()),
            sample: "HG008_T|HG008_N".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:1-{}", sv_ref.seq.len())),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            fisher: true,
            min_reads: 2,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        })
        .expect("VarDictRust paired COMPAT_OFF VCF");

        // 1. Strict VCFv4.2 schema validation (all emitted INFO/FORMAT/ALT/FILTER IDs declared,
        //    and `SVLEN` declared as `Number=A` matching standard external SV/BND callers).
        let parse_info_numbers = |vcf_txt: &str| -> std::collections::BTreeMap<String, String> {
            let mut m = std::collections::BTreeMap::new();
            for line in vcf_txt.lines() {
                if let Some(rest) = line.strip_prefix("##INFO=<") {
                    let mut id = None;
                    let mut num = None;
                    for part in rest.trim_end_matches('>').split(',') {
                        if let Some(v) = part.strip_prefix("ID=") {
                            id = Some(v.to_string());
                        } else if let Some(v) = part.strip_prefix("Number=") {
                            num = Some(v.to_string());
                        }
                    }
                    if let (Some(i), Some(n)) = (id, num) {
                        m.insert(i, n);
                    }
                }
            }
            m
        };
        let vr_info = parse_info_numbers(&vr_vcf);
        assert_eq!(
            vr_info.get("SVLEN").map(String::as_str),
            Some("A"),
            "Switch 49 paired VCF must declare SVLEN,Number=A"
        );
        assert!(
            vr_info.contains_key("SPLITREAD") && vr_info.contains_key("SPANPAIR"),
            "Switch 49 paired VCF must declare SPLITREAD and SPANPAIR"
        );
        for row in extract_variants(&vr_vcf) {
            let cols: Vec<&str> = row.split('\t').collect();
            assert_eq!(cols.len(), 11, "paired VCF row must have 11 cols: {row}");
            for kv in cols[7].split(';') {
                let key = kv.split('=').next().unwrap();
                assert!(
                    vr_info.contains_key(key),
                    "undeclared INFO key `{key}` in row: {row}"
                );
            }
        }

        // 2. Construct external SV/BND caller VCF containing verbatim GIAB HG008 `SV_224` (`chr6:72018340 G]chr8:44599090]`)
        //    with standard `SVLEN,Number=A` and same sample columns `HG008_T\tHG008_N`.
        let bnd_rows = loci
            .vcf_groups
            .get("hg008_v06_bnd_sv224")
            .expect("hg008_v06_bnd_sv224 VCF row");
        assert_eq!(bnd_rows.len(), 1);
        assert!(bnd_rows[0].contains("G]chr8:44599090]"));
        let bnd_cols: Vec<&str> = bnd_rows[0].split('\t').collect();
        let ext_vcf = format!(
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr6,length=170805979>\n\
             ##contig=<ID=chr8,length=145138636>\n\
             ##contig=<ID=chr20,length={}>\n\
             ##ALT=<ID=DEL,Description=\"Deletion\">\n\
             ##ALT=<ID=DUP,Description=\"Duplication\">\n\
             ##ALT=<ID=INV,Description=\"Inversion\">\n\
             ##ALT=<ID=INS,Description=\"Insertion\">\n\
             ##FILTER=<ID=CENSAT,Description=\"Centromere/satellite\">\n\
             ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n\
             ##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"The length of SV in bp\">\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
             ##INFO=<ID=EVENTTYPE,Number=.,Type=String,Description=\"Event type\">\n\
             ##INFO=<ID=MATEID,Number=.,Type=String,Description=\"Mate BND ID\">\n\
             ##INFO=<ID=EVENT,Number=1,Type=String,Description=\"Event ID\">\n\
             ##INFO=<ID=CN_HAP1,Number=1,Type=Integer,Description=\"CN hap1\">\n\
             ##INFO=<ID=CN_HAP2,Number=1,Type=Integer,Description=\"CN hap2\">\n\
             ##INFO=<ID=CENSAT,Number=1,Type=String,Description=\"CENSAT\">\n\
             ##INFO=<ID=CHROM_HG8N6.3,Number=1,Type=String,Description=\"HG8N6.3 chrom\">\n\
             ##INFO=<ID=POS_HG8N6.3,Number=1,Type=Integer,Description=\"HG8N6.3 pos\">\n\
             ##INFO=<ID=REF_HG8N6.3,Number=1,Type=String,Description=\"HG8N6.3 ref\">\n\
             ##INFO=<ID=ALT_HG8N6.3,Number=1,Type=String,Description=\"HG8N6.3 alt\">\n\
             ##INFO=<ID=SUBCLONAL,Number=1,Type=String,Description=\"Subclonal\">\n\
             ##INFO=<ID=COMPLEX,Number=1,Type=String,Description=\"Complex\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             ##FORMAT=<ID=PSL,Number=.,Type=String,Description=\"PSL\">\n\
             ##FORMAT=<ID=PSO,Number=.,Type=String,Description=\"PSO\">\n\
             ##FORMAT=<ID=CN,Number=1,Type=String,Description=\"CN\">\n\
             ##FORMAT=<ID=GTPG,Number=1,Type=String,Description=\"GTPG\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG008_T\tHG008_N\n\
             {}\t0/0:.:.:.:0|0\n",
            sv_ref.seq.len(),
            bnd_cols.join("\t")
        );
        let ext_info = parse_info_numbers(&ext_vcf);
        for (k, n_ext) in &ext_info {
            if let Some(n_vr) = vr_info.get(k) {
                assert_eq!(
                    n_vr, n_ext,
                    "shared INFO tag `{k}` Number mismatch between VarDictRust ({n_vr}) and external BND VCF ({n_ext})"
                );
            }
        }

        // Inject chr6 & chr8 contig lines into vr_vcf copy for sorted multi-VCF `bcftools concat -a`
        let vr_vcf_with_contigs = vr_vcf.replacen(
            "##contig=<ID=chr20,",
            "##contig=<ID=chr6,length=170805979>\n##contig=<ID=chr8,length=145138636>\n##contig=<ID=chr20,",
            1,
        );
        let vr_vcf_path = dir.path().join("vr_somatic.vcf");
        let ext_vcf_path = dir.path().join("ext_bnd.vcf");
        std::fs::write(&vr_vcf_path, &vr_vcf_with_contigs).unwrap();
        std::fs::write(&ext_vcf_path, &ext_vcf).unwrap();

        if let Some(bcftools) = find_bcftools_bin() {
            // (a) `bcftools norm -f <fa> -c s` on VarDictRust VCF: exit 0 AND zero stderr warnings!
            let norm_out = Command::new(&bcftools)
                .args([
                    "norm",
                    "-f",
                    fa_p.to_str().unwrap(),
                    "-c",
                    "s",
                    vr_vcf_path.to_str().unwrap(),
                ])
                .output()
                .expect("run bcftools norm");
            let norm_stderr = String::from_utf8_lossy(&norm_out.stderr);
            assert!(
                norm_out.status.success(),
                "bcftools norm failed ({}):\n{norm_stderr}",
                norm_out.status
            );
            let unexpected_norm_warn: Vec<&str> = norm_stderr
                .lines()
                .filter(|l| {
                    let lo = l.to_ascii_lowercase();
                    lo.contains("warn") || lo.contains("error") || lo.contains("svlen")
                })
                .collect();
            assert!(
                unexpected_norm_warn.is_empty(),
                "bcftools norm emitted warnings on Switch 49 VCF:\n{norm_stderr}"
            );

            // (b) Write BGZF + CSI via `bcftools view -Oz --write-index=csi` and run `bcftools concat -a`:
            //     must exit 0 with ZERO `SVLEN` / header mismatch warnings and preserve both `SV_224` BND & `<DEL>`!
            let ext_gz = dir.path().join("ext_bnd.vcf.gz");
            let vr_gz = dir.path().join("vr_somatic.vcf.gz");
            for (src, dst) in [(&ext_vcf_path, &ext_gz), (&vr_vcf_path, &vr_gz)] {
                let st = Command::new(&bcftools)
                    .args([
                        "view",
                        "-Oz",
                        "--write-index=csi",
                        "-o",
                        dst.to_str().unwrap(),
                        src.to_str().unwrap(),
                    ])
                    .output()
                    .expect("bcftools view -Oz");
                assert!(
                    st.status.success(),
                    "bcftools view -Oz failed: {}",
                    String::from_utf8_lossy(&st.stderr)
                );
            }
            let concat_out = Command::new(&bcftools)
                .args([
                    "concat",
                    "-a",
                    ext_gz.to_str().unwrap(),
                    vr_gz.to_str().unwrap(),
                ])
                .output()
                .expect("bcftools concat -a");
            let concat_stderr = String::from_utf8_lossy(&concat_out.stderr);
            let concat_stdout = String::from_utf8_lossy(&concat_out.stdout);
            assert!(
                concat_out.status.success(),
                "bcftools concat -a failed:\n{concat_stderr}"
            );
            assert!(
                !concat_stderr.to_ascii_lowercase().contains("warn")
                    && !concat_stderr.contains("SVLEN"),
                "bcftools concat -a emitted header/SVLEN warnings:\n{concat_stderr}"
            );
            assert!(
                concat_stdout.contains("SV_224\tG\tG]chr8:44599090]")
                    && concat_stdout.contains("\t<DEL>\t")
                    && concat_stdout.contains(";SPLITREAD=5;SPANPAIR=0"),
                "bcftools concat -a output missing SV_224 BND or Switch 49 <DEL>:\n{concat_stdout}"
            );
        }
    }

    /// Real-data provenance: NIST GIAB `HG002` PacBio Revio HiFi `hg002_hifi_hp_10990681` (`chr20:10990681`
    /// `T>TAC`, `MSI=15`, `PS:i:8903002`, `ah1=2, ah2=5, rh1=12, rh2=3`, `AF=0.3182 < 0.35`,
    /// `hp2_af=5/8=62.5% >= 40%` — and `hp2_af=16/21=76.2%` on full `HG002.hifi`), verifying:
    /// 1. `0`-TP-loss `HapBias` symmetry protection on `chr20:10990681 T>TAC` (`PASS`, `INFO/HAP=2,5;HPS=8903002`),
    /// 2. `FILTER=HapBias` firing on unphased homopolymer stutter chimeras (`hp1_af < 0.40 && hp2_af < 0.40`
    ///    on `Hifi`, `< 0.30` with `rh >= 5` on `Ont`), symmetric across `has_non_fisher_valid_filter`
    ///    winner selection and `collect_valid_filters_into`,
    /// 3. Non-firing guards (`!is_snv`, `!is_paired`, `config.freq >= 0.10`, `dom_ps >= 0.85`), and
    /// 4. Zero header/output diff under `--compat=vardictjava` and short-read `--compat=off`.
    #[test]
    fn task23_hg002_hifi_hp_10990681_tp_protection_and_hapbias_filtering() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let hp_ref = loci.refs.get("hg002_hifi_hp_10990681").unwrap();
        let hp_sams: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi_hp_10990681")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_p, bam_p) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "hp_10990681", hp_ref, &hp_sams);
        let cram_p =
            common::write_cram_from_bam_and_fasta(dir.path(), "hp_10990681", &fa_p, &bam_p);
        let local_pos = 10_990_681usize - (hp_ref.start1 - 1); // 12990

        // 0. Default `--compat=vardictjava` and short-read `--compat=off` emit ZERO HAP/HPS/HapBias/METH/DMETH
        for compat_cfg in [
            Config {
                reference: fa_p.to_string_lossy().into_owned(),
                bam: bam_p.to_string_lossy().into_owned(),
                sample: "HG002".to_string(),
                sample_explicit: true,
                region: Some(format!("chr20:{}-{}", local_pos - 50, local_pos + 50)),
                compat: vardictrust_core::config::COMPAT_VARDICTJAVA_1_8_3,
                ..Config::default()
            },
            Config {
                reference: fa_p.to_string_lossy().into_owned(),
                bam: bam_p.to_string_lossy().into_owned(),
                sample: "HG002".to_string(),
                sample_explicit: true,
                region: Some(format!("chr20:{}-{}", local_pos - 50, local_pos + 50)),
                compat: COMPAT_OFF,
                preset: Some(WorkflowPreset::Wgs),
                ..Config::default()
            },
        ] {
            let vcf_sr = run_core_vcf(&compat_cfg).expect("short-read / default parity VCF");
            for forbidden in [
                "ID=HAP,",
                "ID=HPS,",
                "ID=HapBias,",
                "ID=METH,",
                "ID=DMETH,",
                ";HAP=",
                ";HPS=",
            ] {
                assert!(
                    !vcf_sr.contains(forbidden),
                    "non-long-read VCF must never emit `{forbidden}`, got:\n{vcf_sr}"
                );
            }
        }

        // 1. Genuine GIAB `0/1` TP `chr20:10990681 T>TAC` (`ah1=2, ah2=5, rh1=12, rh2=3`, `hp2_af=62.5% >= 40%`)
        //    MUST stay `PASS` across BAM and CRAM and emit `;HAP=2,5;HPS=8903002`!
        let base_hifi_cfg = |in_path: &std::path::Path| Config {
            reference: fa_p.to_string_lossy().into_owned(),
            bam: in_path.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:{}-{}", local_pos - 50, local_pos + 50)),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            min_reads: 3,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        };
        let vcf_bam = run_core_vcf(&base_hifi_cfg(&bam_p)).expect("HiFi BAM VCF");
        let vcf_cram = run_core_vcf(&base_hifi_cfg(&cram_p)).expect("HiFi CRAM VCF");
        assert!(vcf_bam.contains("##INFO=<ID=HAP,Number=2,Type=Integer,"));
        assert!(vcf_bam.contains("##INFO=<ID=HPS,Number=1,Type=Integer,"));
        assert!(vcf_bam.contains("##FILTER=<ID=HapBias,"));
        assert_eq!(extract_variants(&vcf_bam), extract_variants(&vcf_cram));

        let tp_row = extract_variants(&vcf_bam)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_pos}\t.\tT\tTAC\t")))
            .unwrap_or_else(|| panic!("expected T>TAC TP row at {local_pos} in:\n{vcf_bam}"));
        let tp_cols: Vec<&str> = tp_row.split('\t').collect();
        assert_eq!(
            tp_cols[6], "PASS",
            "GIAB 0/1 TP chr20:10990681 T>TAC (hp2_af >= 40%) must be protected from HapBias: {tp_row}"
        );
        assert!(
            tp_cols[7].contains(";HAP=2,5;HPS=8903002"),
            "expected ;HAP=2,5;HPS=8903002 in INFO, got: {tp_row}"
        );

        // 2. Construct homopolymer stutter chimera from the SAME real `hg002_hifi_hp_10990681` reads:
        //    keep 2 `HP=1` + 2 `HP=2` `2I` reads (`ah1=2, ah2=2`) and 12 `HP=1` + 6 `HP=2` WT reads
        //    (`rh1=12, rh2=6`, `AF=4/22=0.1818 < 0.30`, `MSI=15 >= 5`, `hp1_af=14.3% < 30%`, `hp2_af=25.0% < 30%`):
        //    MUST trigger `FILTER=HapBias` on BOTH `--preset hifi` and `--preset ont`!
        let mut chimera_sams: Vec<String> = Vec::new();
        let mut kept_ins_hp1 = 0usize;
        let mut kept_ins_hp2 = 0usize;
        let mut wt_hp2_templates: Vec<&str> = Vec::new();
        for &s in &hp_sams {
            let is_ins = s.contains("75=2I") || s.contains("76=2I") || s.contains("606=2I");
            let is_hp2 = s.contains("\tHP:i:2");
            if is_ins {
                if is_hp2 && kept_ins_hp2 < 2 {
                    kept_ins_hp2 += 1;
                    chimera_sams.push(s.to_string());
                } else if !is_hp2 && kept_ins_hp1 < 2 {
                    kept_ins_hp1 += 1;
                    chimera_sams.push(s.to_string());
                }
            } else {
                if is_hp2 {
                    wt_hp2_templates.push(s);
                }
                chimera_sams.push(s.to_string());
            }
        }
        // Duplicate the 3 wild-type HP=2 reads with distinct QNAMEs so rh2 = 6 >= 5 (valid for ONT too!)
        for (i, &wt) in wt_hp2_templates.iter().enumerate() {
            let mut cols: Vec<String> = wt.split('\t').map(String::from).collect();
            cols[0] = format!("{}_dup{i}", cols[0]);
            chimera_sams.push(cols.join("\t"));
        }
        let chimera_refs: Vec<&str> = chimera_sams.iter().map(String::as_str).collect();
        let (_fa_c, bam_chimera) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "hp_chimera",
            hp_ref,
            &chimera_refs,
        );

        for preset in [WorkflowPreset::Hifi, WorkflowPreset::Ont] {
            let mut cfg_ch = base_hifi_cfg(&bam_chimera);
            cfg_ch.preset = Some(preset);
            cfg_ch.vcf_msi = Some(vardictrust_core::config::VcfThreshold::new(25.0));
            let vcf_ch = run_core_vcf(&cfg_ch).expect("chimera VCF");
            let ch_row = extract_variants(&vcf_ch)
                .into_iter()
                .find(|r| r.starts_with(&format!("chr20\t{local_pos}\t.\tT\tTAC\t")))
                .unwrap_or_else(|| panic!("expected chimera T>TAC row for {preset:?}:\n{vcf_ch}"));
            let ch_cols: Vec<&str> = ch_row.split('\t').collect();
            assert!(
                ch_cols[6].split(';').any(|f| f == "HapBias"),
                "expected FILTER=HapBias on {preset:?} stutter chimera, got: {ch_row}"
            );
            assert!(ch_cols[7].contains(";HAP=2,2;HPS=8903002"));
        }

        // 3. Guard checks on the exact same chimera BAM:
        //    (a) `config.freq < 0.10` (`0.05`) -> HapBias disabled (`PASS` when MSI threshold raised)!
        let mut cfg_lowfreq = base_hifi_cfg(&bam_chimera);
        cfg_lowfreq.freq = 0.05;
        cfg_lowfreq.af_threshold = 0.05;
        cfg_lowfreq.vcf_msi = Some(vardictrust_core::config::VcfThreshold::new(25.0));
        let vcf_lf = run_core_vcf(&cfg_lowfreq).unwrap();
        let lf_row = extract_variants(&vcf_lf)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_pos}\t.\tT\tTAC\t")))
            .unwrap();
        assert!(
            !lf_row.split('\t').nth(6).unwrap().contains("HapBias"),
            "HapBias must not fire when config.freq < 0.10: {lf_row}"
        );

        //    (b) `dom_ps < 0.85` (50/50 split PS blocks `8903002` vs `9999999`) -> HapBias disabled!
        let mixed_ps_sams: Vec<String> = chimera_sams
            .iter()
            .enumerate()
            .map(|(idx, s)| {
                if idx % 2 == 0 {
                    s.replace("PS:i:8903002", "PS:i:9999999")
                } else {
                    s.clone()
                }
            })
            .collect();
        let mixed_ps_refs: Vec<&str> = mixed_ps_sams.iter().map(String::as_str).collect();
        let (_fa_mp, bam_mixed_ps) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "hp_mixed_ps",
            hp_ref,
            &mixed_ps_refs,
        );
        let mut cfg_mp = base_hifi_cfg(&bam_mixed_ps);
        cfg_mp.vcf_msi = Some(vardictrust_core::config::VcfThreshold::new(25.0));
        let vcf_mp = run_core_vcf(&cfg_mp).unwrap();
        let mp_row = extract_variants(&vcf_mp)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_pos}\t.\tT\tTAC\t")))
            .unwrap();
        assert!(
            !mp_row.split('\t').nth(6).unwrap().contains("HapBias"),
            "HapBias must not fire across mixed PS boundary (dom_ps < 0.85): {mp_row}"
        );
    }

    /// Real-data provenance: NIST GIAB `HG002` HiFi `1/2` compound-het STR `hg002_hifi_str12_10891617`
    /// (`chr20:10891617`, `PS:i:8903002`, `3` `3D` reads + `3` `4D` reads, `0` wild-type reads),
    /// verifying:
    /// 1. Competing alt alleles NEVER increment `true_ref_hp1`/`true_ref_hp2` (both `1/2` alleles stay
    ///    `PASS` with `GT=0/1`, never `HapBias` and never `1/1`),
    /// 2. Diploid `GT` Lock rescues diluted homozygous-alt `1/1` (`0.55 <= AF < 0.80` with
    ///    `ah1 >= 3 && ah2 >= 3 && ah1 >= 2*rh1 && ah2 >= 2*rh2 && dom_ps >= 0.85 && phased_dp >= 8`)
    ///    to `GT=1/1`, while locking single-haplotype `AF >= 0.80` skews (`ah1 >= 10, ah2 = 0, rh2 >= 3`
    ///    Wait: `13/(13+3)=0.8125 >= 0.80`) to `GT=0/1`!
    #[test]
    fn task23_str12_10891617_true_ref_hp_safety_and_diploid_gt_lock() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let str_ref = loci.refs.get("hg002_hifi_str12_10891617").unwrap();
        let str_sams_raw = loci.sam_groups.get("hg002_hifi_str12_10891617").unwrap();

        // Scale the 6 real STR reads 3x with distinct QNAMEs (`9` `3D` + `9` `4D` = `18` reads,
        // `true_ref_hp1 = 0, true_ref_hp2 = 0`) so depths exceed all min_depth / phased_dp >= 8 gates!
        let mut str12_sams = Vec::new();
        for rep in 0..3 {
            for s in str_sams_raw {
                let mut cols: Vec<String> = s.split('\t').map(String::from).collect();
                cols[0] = format!("{}_r{rep}", cols[0]);
                str12_sams.push(cols.join("\t"));
            }
        }
        let str12_refs: Vec<&str> = str12_sams.iter().map(String::as_str).collect();
        let (fa_str, bam_str) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "str12", str_ref, &str12_refs);
        let local_str_pos = 10_891_617usize - (str_ref.start1 - 1); // 9692

        let vcf_str = run_core_vcf(&Config {
            reference: fa_str.to_string_lossy().into_owned(),
            bam: bam_str.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(format!(
                "chr20:{}-{}",
                local_str_pos - 40,
                local_str_pos + 40
            )),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            vcf_all_alleles: true,
            min_reads: 3,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            vcf_msi: Some(vardictrust_core::config::VcfThreshold::new(30.0)),
            ..Config::default()
        })
        .expect("1/2 STR VCF");
        let str_rows: Vec<String> = extract_variants(&vcf_str)
            .into_iter()
            .filter(|r| r.starts_with(&format!("chr20\t{local_str_pos}\t")))
            .collect();
        assert_eq!(
            str_rows.len(),
            2,
            "expected both 1/2 STR alleles at {local_str_pos}, got:\n{vcf_str}"
        );
        for row in &str_rows {
            let cols: Vec<&str> = row.split('\t').collect();
            assert_eq!(
                cols[6], "PASS",
                "1/2 compound-het STR allele must NEVER be filtered by HapBias (true_ref_hp==0): {row}"
            );
            assert!(
                cols[9].starts_with("0/1:"),
                "1/2 compound-het STR allele with AF=0.50 must stay 0/1 (never 1/1): {row}"
            );
        }

        // 2. Diploid GT Lock on real `hg002_hifi_hp_10990681` reads:
        //    (a) Diluted homozygous-alt `1/1` (`5` HP=1 + `5` HP=2 `2I` reads = `10` ALT, plus `2` HP=1 + `2` HP=2
        //        WT back-stutter reads = `4` REF -> `AF = 10/14 = 0.7143 < 0.80`, `ah1=5 >= 2*2`, `ah2=5 >= 2*2`):
        //        legacy `AF >= 0.80` would mis-genotype as `0/1`, Diploid GT Lock rescues to `1/1`!
        let hp_ref = loci.refs.get("hg002_hifi_hp_10990681").unwrap();
        let hp_sams = loci.sam_groups.get("hg002_hifi_hp_10990681").unwrap();
        let local_hp_pos = 10_990_681usize - (hp_ref.start1 - 1);
        let ins_hp1: Vec<&String> = hp_sams
            .iter()
            .filter(|s| {
                (s.contains("75=2I") || s.contains("76=2I") || s.contains("606=2I"))
                    && s.contains("\tHP:i:1")
            })
            .collect();
        let ins_hp2: Vec<&String> = hp_sams
            .iter()
            .filter(|s| {
                (s.contains("75=2I") || s.contains("76=2I") || s.contains("606=2I"))
                    && s.contains("\tHP:i:2")
            })
            .collect();
        let wt_hp1: Vec<&String> = hp_sams
            .iter()
            .filter(|s| {
                !s.contains("75=2I")
                    && !s.contains("76=2I")
                    && !s.contains("606=2I")
                    && s.contains("\tHP:i:1")
            })
            .collect();
        let wt_hp2: Vec<&String> = hp_sams
            .iter()
            .filter(|s| {
                !s.contains("75=2I")
                    && !s.contains("76=2I")
                    && !s.contains("606=2I")
                    && s.contains("\tHP:i:2")
            })
            .collect();

        let mut hom11_sams = Vec::new();
        for i in 0..5 {
            let mut c1: Vec<String> = ins_hp1[i % ins_hp1.len()]
                .split('\t')
                .map(String::from)
                .collect();
            c1[0] = format!("hom_ins_h1_{i}");
            hom11_sams.push(c1.join("\t"));
            let mut c2: Vec<String> = ins_hp2[i % ins_hp2.len()]
                .split('\t')
                .map(String::from)
                .collect();
            c2[0] = format!("hom_ins_h2_{i}");
            hom11_sams.push(c2.join("\t"));
        }
        for i in 0..2 {
            let mut w1: Vec<String> = wt_hp1[i].split('\t').map(String::from).collect();
            w1[0] = format!("hom_wt_h1_{i}");
            hom11_sams.push(w1.join("\t"));
            let mut w2: Vec<String> = wt_hp2[i].split('\t').map(String::from).collect();
            w2[0] = format!("hom_wt_h2_{i}");
            hom11_sams.push(w2.join("\t"));
        }
        let hom11_refs: Vec<&str> = hom11_sams.iter().map(String::as_str).collect();
        let (fa_h11, bam_h11) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "hom11_rescue",
            hp_ref,
            &hom11_refs,
        );
        let vcf_h11 = run_core_vcf(&Config {
            reference: fa_h11.to_string_lossy().into_owned(),
            bam: bam_h11.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:{}-{}", local_hp_pos - 40, local_hp_pos + 40)),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            min_reads: 3,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        })
        .unwrap();
        let h11_row = extract_variants(&vcf_h11)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_hp_pos}\t.\tT\tTAC\t")))
            .unwrap();
        assert!(
            h11_row.split('\t').nth(9).unwrap().starts_with("1/1:"),
            "Diploid GT Lock must rescue diluted 1/1 (AF=0.7143, ah1=5>=4, ah2=5>=4) to GT=1/1, got: {h11_row}"
        );

        //    (b) Single-haplotype `AF >= 0.80` skew (`13` HP=2 `2I` reads + `3` HP=1 WT reads, `ah2=13, ah1=0, rh1=3` ->
        //        `AF = 13/16 = 0.8125 >= 0.80`): legacy `AF >= 0.80` would mis-genotype as `1/1`, Diploid GT Lock locks to `0/1`!
        let mut het01_sams = Vec::new();
        for i in 0..13 {
            let mut c2: Vec<String> = ins_hp2[i % ins_hp2.len()]
                .split('\t')
                .map(String::from)
                .collect();
            c2[0] = format!("het_ins_h2_{i}");
            het01_sams.push(c2.join("\t"));
        }
        for (i, wt_row) in wt_hp1.iter().enumerate().take(3) {
            let mut w1: Vec<String> = wt_row.split('\t').map(String::from).collect();
            w1[0] = format!("het_wt_h1_{i}");
            het01_sams.push(w1.join("\t"));
        }
        let het01_refs: Vec<&str> = het01_sams.iter().map(String::as_str).collect();
        let (fa_h01, bam_h01) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "het01_lock", hp_ref, &het01_refs);
        let vcf_h01 = run_core_vcf(&Config {
            reference: fa_h01.to_string_lossy().into_owned(),
            bam: bam_h01.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:{}-{}", local_hp_pos - 40, local_hp_pos + 40)),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            min_reads: 3,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        })
        .unwrap();
        let h01_row = extract_variants(&vcf_h01)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_hp_pos}\t.\tT\tTAC\t")))
            .unwrap();
        assert!(
            h01_row.split('\t').nth(9).unwrap().starts_with("0/1:"),
            "Diploid GT Lock must keep single-haplotype skew (AF=0.8125, ah2=13, ah1=0, rh1=3) at GT=0/1, got: {h01_row}"
        );
    }

    /// Real-data provenance: NIST GIAB `HG002` PacBio Revio HiFi `hg002_hifi_asm_10020969`
    /// (`chr20:10020969 C>A`, `PS:i:8903002`, `9` `HP=2` `REF=C` hypermethylated CCS reads vs
    /// `6` `HP=1` `ALT=A` hypomethylated CCS reads, plus homozygous `chr20:10020980 G>A` across
    /// all `15` verbatim CCS reads), verifying `FORMAT/METH=0.7483,0.3783`, `INFO/DMETH=-0.37`,
    /// `INFO/HAP=6,0;HPS=8903002`, `BAM == CRAM`, `Tiled == Untiled`, zero-warning `bcftools norm`
    /// compliance, and Issue `#188` T1 (`RD=0, VD>0` -> integer `AD=0,VD`, leading-missing
    /// `METH=.,x`, omitted `INFO/DMETH`)!
    #[test]
    fn task23_hg002_hifi_asm_10020969_cis_cpg_methylation_and_tiled_cram_parity() {
        use std::process::Command;
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let asm_ref = loci.refs.get("hg002_hifi_asm_10020969").unwrap();
        let asm_sams: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi_asm_10020969")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_p, bam_p) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "asm_10020969",
            asm_ref,
            &asm_sams,
        );
        let cram_p =
            common::write_cram_from_bam_and_fasta(dir.path(), "asm_10020969", &fa_p, &bam_p);
        let local_pos = 10_020_969usize - (asm_ref.start1 - 1); // 13322

        let mk_cfg = |in_path: &std::path::Path, tile_sz: Option<u32>| Config {
            reference: fa_p.to_string_lossy().into_owned(),
            bam: in_path.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:1-{}", asm_ref.seq.len())),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            methylation: true,
            tile_size: tile_sz,
            min_reads: 3,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        };

        let vcf_untiled_bam = run_core_vcf(&mk_cfg(&bam_p, None)).expect("untiled BAM meth VCF");
        let vcf_tiled_bam = run_core_vcf(&mk_cfg(&bam_p, Some(3_000))).expect("tiled BAM meth VCF");
        let vcf_untiled_cram = run_core_vcf(&mk_cfg(&cram_p, None)).expect("untiled CRAM meth VCF");

        assert_eq!(
            extract_variants(&vcf_untiled_bam),
            extract_variants(&vcf_tiled_bam),
            "Tiled == Untiled bit-for-bit parity required for --methylation + HP/PS"
        );
        assert_eq!(
            extract_variants(&vcf_untiled_bam),
            extract_variants(&vcf_untiled_cram),
            "BAM == CRAM bit-for-bit parity required for --methylation + HP/PS"
        );
        assert!(vcf_untiled_bam.contains("##INFO=<ID=DMETH,Number=1,Type=Float,"));
        assert!(vcf_untiled_bam.contains("##FORMAT=<ID=METH,Number=R,Type=Float,"));

        let asm_row = extract_variants(&vcf_untiled_bam)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_pos}\t.\tC\tA\t")))
            .unwrap_or_else(|| {
                panic!("expected C>A ASM row at {local_pos} in:\n{vcf_untiled_bam}")
            });
        let cols: Vec<&str> = asm_row.split('\t').collect();
        assert!(
            cols[7].contains(";HAP=6,0;HPS=8903002") && cols[7].contains(";DMETH=-0.37"),
            "expected ;HAP=6,0;HPS=8903002 and ;DMETH=-0.37 in INFO, got: {asm_row}"
        );
        assert!(
            cols[8].ends_with(":METH") && cols[9].ends_with(":0.7483,0.3783"),
            "expected FORMAT/METH=0.7483,0.3783 on chr20:10020969 C>A, got: {asm_row}"
        );

        // Issue #188 T1 (A2/A3): homozygous real HiFi SNV `chr20:10020980 G>A` (local 13333, all
        // 15 reads ALT) must emit integer `AD=0,VD` (never `.,VD` for HTSJDK `decodeInts`),
        // leading-missing `Number=R` `METH=.,<x>`, and omit `INFO/DMETH` when `RD == 0`.
        let local_pos_980 = 10_020_980usize - (asm_ref.start1 - 1); // 13333
        let hom_row = extract_variants(&vcf_untiled_bam)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_pos_980}\t.\tG\tA\t")))
            .unwrap_or_else(|| {
                panic!("expected homozygous chr20:10020980 G>A row at local {local_pos_980} in:\n{vcf_untiled_bam}")
            });
        let hcols: Vec<&str> = hom_row.split('\t').collect();
        let hom_vd: u32 = vcf_format_field(hcols[8], hcols[9], "VD")
            .parse()
            .expect("VD int");
        let hom_ad = vcf_format_field(hcols[8], hcols[9], "AD");
        let hom_meth = vcf_format_field(hcols[8], hcols[9], "METH");
        let (hom_ref_m, hom_alt_m) = hom_meth
            .split_once(',')
            .unwrap_or_else(|| panic!("expected two-element Number=R METH, got: {hom_row}"));
        let hom_alt_m_val: f64 = hom_alt_m
            .parse()
            .unwrap_or_else(|e| panic!("expected finite alt METH float in {hom_row}: {e}"));
        assert!(
            hom_vd > 0 && hom_ad == format!("0,{hom_vd}"),
            "Issue #188 T1 (A2): RD=0, VD>0 must emit integer AD=0,{hom_vd} (never .,VD), got AD={hom_ad} in {hom_row}"
        );
        assert!(
            hom_ref_m == "." && (0.0..=1.0).contains(&hom_alt_m_val),
            "Issue #188 T1 (A3): RD=0, VD>0 must emit leading-missing METH=.,<x>, got METH={hom_meth} in {hom_row}"
        );
        assert!(
            !hcols[7].contains("DMETH="),
            "Issue #188 T1: RD=0 must omit INFO/DMETH, got: {hom_row}"
        );

        if let Some(bcftools) = find_bcftools_bin() {
            let vcf_file = dir.path().join("asm_meth.vcf");
            std::fs::write(&vcf_file, &vcf_untiled_bam).unwrap();
            let norm = Command::new(&bcftools)
                .args([
                    "norm",
                    "-f",
                    fa_p.to_str().unwrap(),
                    "-c",
                    "s",
                    vcf_file.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            let stderr = String::from_utf8_lossy(&norm.stderr);
            assert!(
                norm.status.success() && !stderr.to_ascii_lowercase().contains("warn"),
                "bcftools norm failed or warned on --methylation VCF:\n{stderr}"
            );
        }

        // Live staged 35 MB BAM check (`scratch/g4/v120/hifi/HG002.hifi.chr20_10_11p5M.bam`):
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let live_ref = root.join("scratch/g4/ref/giabv3/GRCh38_GIABv3.fa");
        let live_bam = root.join("scratch/g4/v120/hifi/HG002.hifi.chr20_10_11p5M.bam");
        if live_ref.exists() && live_bam.exists() {
            let live_hp_vcf = run_core_vcf(&Config {
                reference: live_ref.to_string_lossy().into_owned(),
                bam: live_bam.to_string_lossy().into_owned(),
                sample: "HG002".to_string(),
                sample_explicit: true,
                region: Some("chr20:10990640-10990740".to_string()),
                preset: Some(WorkflowPreset::Hifi),
                compat: COMPAT_OFF,
                min_reads: 3,
                freq: 0.10,
                af_threshold: 0.10,
                max_mismatches: 200,
                indel_size: 2_000,
                vcf_pstd_filter: false,
                vcf_max_nm: None,
                ..Config::default()
            })
            .expect("live HG002 chr20:10990681 VCF");
            let live_tp = extract_variants(&live_hp_vcf)
                .into_iter()
                .find(|r| r.starts_with("chr20\t10990681\t.\tT\tTAC\t"))
                .expect("live chr20:10990681 T>TAC TP");
            assert_eq!(live_tp.split('\t').nth(6).unwrap(), "PASS");
            assert!(
                live_tp.contains(";HAP=2,16;HPS=8903002"),
                "expected full-depth ;HAP=2,16;HPS=8903002 on live HG002.hifi, got: {live_tp}"
            );

            let live_asm_vcf = run_core_vcf(&Config {
                reference: live_ref.to_string_lossy().into_owned(),
                bam: live_bam.to_string_lossy().into_owned(),
                sample: "HG002".to_string(),
                sample_explicit: true,
                region: Some("chr20:10020950-10020990".to_string()),
                preset: Some(WorkflowPreset::Hifi),
                compat: COMPAT_OFF,
                methylation: true,
                min_reads: 3,
                freq: 0.10,
                af_threshold: 0.10,
                max_mismatches: 200,
                indel_size: 2_000,
                vcf_pstd_filter: false,
                vcf_max_nm: None,
                ..Config::default()
            })
            .expect("live HG002 chr20:10020969 ASM VCF");
            let live_asm = extract_variants(&live_asm_vcf)
                .into_iter()
                .find(|r| r.starts_with("chr20\t10020969\t.\tC\tA\t"))
                .expect("live chr20:10020969 C>A ASM");
            assert!(
                live_asm.contains(";HAP=28,0;HPS=8903002;DMETH=-0.4197")
                    && live_asm.ends_with(":0.7348,0.3151"),
                "expected exact full-depth ;HAP=28,0;HPS=8903002;DMETH=-0.4197 and METH=0.7348,0.3151 on live HG002.hifi, got: {live_asm}"
            );
        }
    }

    /// Real-data provenance: NIST GIAB `HG008-T` ONT Dorado `C+h?;C+m?` (`hg008_ont_t_dmr_qmark`)
    /// vs `HG008-N` ONT Dorado `C+h.;C+m.` (`hg008_ont_n_dmr_dot`, `> 1,400` non-CpG cytosines)
    /// across the `chr20:10217087-10217506` CpG-island DMR (`REF hg008_ont_meth_dmr`, including
    /// real tumor SNV `chr20:10217197 G>T` with Issue `#188` T2 normal `AD=2,0` + `METH=0.4386,.`,
    /// `chr20:10217295` `ALT=.` single-element `AD=2` + `METH=0.4231`), plus missing/truncated
    /// `ML:B:C` safety (`METH=.,.`).
    #[test]
    fn task23_hg008_ont_qmark_vs_dot_non_cpg_immunity_dmr_and_missing_ml_safety() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let dmr_ref = loci.refs.get("hg008_ont_meth_dmr").unwrap();
        let t_sams: Vec<&str> = loci
            .sam_groups
            .get("hg008_ont_t_dmr_qmark")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let n_sams: Vec<&str> = loci
            .sam_groups
            .get("hg008_ont_n_dmr_dot")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_p, bam_t) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "dmr_t", dmr_ref, &t_sams);
        let (_fa_n, bam_n) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "dmr_n", dmr_ref, &n_sams);
        let local_snv = 10_217_197usize - (dmr_ref.start1 - 1); // 10158
        let local_island_mid = 10_217_295usize - (dmr_ref.start1 - 1); // 10256

        // 1. Paired tumor-normal somatic VCF across the CpG island:
        let paired_vcf = run_core_vcf(&Config {
            reference: fa_p.to_string_lossy().into_owned(),
            bam: format!("{}|{}", bam_t.display(), bam_n.display()),
            sample: "HG008_T|HG008_N".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:{}-{}", local_snv - 20, local_snv + 20)),
            preset: Some(WorkflowPreset::Ont),
            compat: COMPAT_OFF,
            fisher: true,
            methylation: true,
            min_reads: 1,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 500,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        })
        .expect("paired ONT DMR VCF");
        assert!(paired_vcf.contains("##INFO=<ID=DMETH,Number=1,Type=Float,"));
        assert!(paired_vcf.contains("##FORMAT=<ID=METH,Number=R,Type=Float,"));
        let paired_row = extract_variants(&paired_vcf)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_snv}\t.\tG\tT\t")))
            .unwrap_or_else(|| panic!("expected chr20:10217197 G>T row in:\n{paired_vcf}"));
        let pcols: Vec<&str> = paired_row.split('\t').collect();
        assert!(pcols[8].ends_with(":METH"));
        let t_meth = pcols[9].rsplit(':').next().unwrap();
        let n_meth = pcols[10].rsplit(':').next().unwrap();
        let (t_ref_m, t_alt_m) = t_meth.split_once(',').unwrap();
        let (n_ref_m, n_alt_m) = n_meth.split_once(',').unwrap();
        assert!(
            t_ref_m.parse::<f64>().unwrap() > 0.74 && t_alt_m.parse::<f64>().unwrap() > 0.85,
            "HG008-T ?-mode CpG island must stay hypermethylated (>0.74/>0.85 under SAMtags /256.0), got T METH={t_meth}"
        );
        let n_ref_val = n_ref_m.parse::<f64>().unwrap();
        let n_ad = vcf_format_field(pcols[8], pcols[10], "AD");
        assert_eq!(
            n_ad, "2,0",
            "Issue #188 T2 (A2): HG008-N RD>0, VD=0 at chr20:10217197 G>T must emit integer AD=2,0, got: {paired_row}"
        );
        assert!(
            (0.35..=0.55).contains(&n_ref_val) && n_alt_m == ".",
            "HG008-N .-mode CpG island must report ~0.42 (immune to >1400 non-CpG 0s) and '.' on 0-VD alt, got N METH={n_meth}"
        );

        // 2. Single-sample pileup (`-p`) at `chr20:10217295` (`ALT == "."` -> `Number=R` single value!):
        let n_pileup_vcf = run_core_vcf(&Config {
            reference: fa_p.to_string_lossy().into_owned(),
            bam: bam_n.to_string_lossy().into_owned(),
            sample: "HG008_N".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:{local_island_mid}-{local_island_mid}")),
            preset: Some(WorkflowPreset::Ont),
            compat: COMPAT_OFF,
            pileup: true,
            methylation: true,
            freq: -1.0,
            max_mismatches: 500,
            ..Config::default()
        })
        .expect("pileup DMR VCF");
        let pil_row = extract_variants(&n_pileup_vcf).into_iter().next().unwrap();
        let pil_cols: Vec<&str> = pil_row.split('\t').collect();
        assert_eq!(pil_cols[4], ".");
        assert_eq!(
            vcf_format_field(pil_cols[8], pil_cols[9], "AD"),
            "2",
            "Issue #188 T2 (A2/Sw30): ALT='.' at chr20:10217295 must emit single-element integer AD=2: {pil_row}"
        );
        assert!(
            !pil_cols[7].contains("DMETH="),
            "ALT='.' reference pileup row must omit INFO/DMETH: {pil_row}"
        );
        assert_eq!(
            vcf_format_field(pil_cols[8], pil_cols[9], "METH"),
            "0.4231",
            "ALT='.' Number=R FORMAT/METH must emit single ref_cis value 0.4231: {pil_row}"
        );

        // 3. Missing ML:B:C on real reads must emit `METH=.,.` and omit `INFO/DMETH` cleanly!
        let stripped_ml_sams: Vec<String> = t_sams
            .iter()
            .map(|s| {
                s.split('\t')
                    .filter(|tok| !tok.starts_with("ML:B:C"))
                    .collect::<Vec<_>>()
                    .join("\t")
            })
            .collect();
        let stripped_refs: Vec<&str> = stripped_ml_sams.iter().map(String::as_str).collect();
        let (_fa_no_ml, bam_no_ml) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "dmr_no_ml",
            dmr_ref,
            &stripped_refs,
        );
        let no_ml_vcf = run_core_vcf(&Config {
            reference: fa_p.to_string_lossy().into_owned(),
            bam: bam_no_ml.to_string_lossy().into_owned(),
            sample: "HG008_T".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:{}-{}", local_snv - 20, local_snv + 20)),
            preset: Some(WorkflowPreset::Ont),
            compat: COMPAT_OFF,
            methylation: true,
            min_reads: 1,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 500,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        })
        .expect("missing-ML VCF");
        let no_ml_row = extract_variants(&no_ml_vcf)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_snv}\t.\tG\tT\t")))
            .unwrap();
        let nm_cols: Vec<&str> = no_ml_row.split('\t').collect();
        assert!(
            !nm_cols[7].contains("DMETH=") && nm_cols[9].ends_with(":.,."),
            "missing ML:B:C must omit INFO/DMETH and emit FORMAT/METH=.,., got: {no_ml_row}"
        );
    }

    /// Real-data provenance:
    /// - NIST GIAB `HG002` PacBio Revio HiFi `hg002_hifi_asm_10020969` (`chr20:10021811` `MSI=11`
    ///   `INS1` homopolymer stutter `VD=3/15`, `AF=0.20 < 0.245` alongside `chr20:10020969 C>A` SNV TP),
    /// - NIST GIAB `HG008-T|N` ONT R10.4.1 `hg008_ont_stutter_11349710` (`chr20:11349710 T>TA`
    ///   somatic homopolymer stutter `VD1=4/12`, `VD2=1/8`, `MSI=9/1`),
    /// - NIST GIAB `HG002` HiFi `hg002_hifi_hp_10990681` (`chr20:10990681 T>TAC` `0/1` TP, `AF=0.3182 >= 0.245`),
    ///
    /// Verifies default `--preset hifi|ont` Beta-Binomial `INFO/ERRP` + `FILTER=PolymerNoise`,
    /// `--noise-model=annotate` vs `--noise-model=off`, `SNV` `ERRP=0` immunity, `BAM == CRAM`,
    /// `Tiled == Untiled`, `bcftools norm` zero-warning compliance, and live `scratch/g4/v120/` slices!
    #[test]
    fn task24_polymer_noise_beta_binomial_hifi_and_paired_ont_stutter_vs_tp_immunity() {
        use std::process::Command;
        use vardictrust_core::config::WorkflowPreset;
        use vardictrust_core::noise::NoiseModelConfig;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();

        // 1. HG002 HiFi `hg002_hifi_asm_10020969`: `Config::from_preset(Hifi)` enables `noise_model` by default!
        //    Keep 3 of the 5 `+3` (`G>GTTT`) stutter reads at `chr20:10021810` (`local 14163`, `MSI=14/1`, where legacy
        //    `MSI12`/`LongMSI` miss `len_diff=3 != msint=1`) alongside all 7 `+2` (`G>GTT`) `0/1` reads and 6 `+1`/anchor reads
        //    (`DP=16, VD(G>GTTT)=3/16=0.1875 < 0.245`):
        //    - `chr20:10020969 C>A` (`local_snv`) SNV TP gets `ERRP=0` & `FILTER=PASS`!
        //    - `chr20:10021810 G>GTT` (`local_stutter`) `0/1` TP gets `ERRP < 0.005` & `FILTER=PASS`!
        //    - `chr20:10021810 G>GTTT` (`local_stutter`) multi-unit homopolymer stutter gets `FILTER=PolymerNoise`!
        let asm_ref = loci.refs.get("hg002_hifi_asm_10020969").unwrap();
        let asm_raw = loci.sam_groups.get("hg002_hifi_asm_10020969").unwrap();
        let mut asm_owned: Vec<String> = Vec::new();
        let mut kept_plus3 = 0usize;
        for s in asm_raw {
            let is_plus3 = s.starts_with("m84039_231005_222902_s1/76288297/ccs\t")
                || s.starts_with("m84039_230928_213653_s3/195691717/ccs\t")
                || s.starts_with("m84039_231005_222902_s1/265227742/ccs\t")
                || s.starts_with("m84039_231005_222902_s1/149426786/ccs\t")
                || s.starts_with("m84039_230928_213653_s3/261100403/ccs\t");
            if is_plus3 {
                if kept_plus3 < 3 {
                    kept_plus3 += 1;
                    asm_owned.push(s.clone());
                }
            } else {
                asm_owned.push(s.clone());
            }
        }
        let first_h2 = &asm_raw[0];
        for i in 0..3 {
            let mut cols: Vec<String> = first_h2.split('\t').map(String::from).collect();
            cols[0] = format!("{}_bg{i}", cols[0]);
            asm_owned.push(cols.join("\t"));
        }
        let asm_sams: Vec<&str> = asm_owned.iter().map(String::as_str).collect();
        let (fa_hifi, bam_hifi) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "t24_hifi_stutter",
            asm_ref,
            &asm_sams,
        );
        let cram_hifi = common::write_cram_from_bam_and_fasta(
            dir.path(),
            "t24_hifi_stutter",
            &fa_hifi,
            &bam_hifi,
        );
        let local_snv = 10_020_969usize - (asm_ref.start1 - 1);
        let local_stutter = 10_021_810usize - (asm_ref.start1 - 1); // 14163 (G>GTT PASS + G>GTTT PolymerNoise)

        let mut cfg_hifi = Config::from_preset(WorkflowPreset::Hifi);
        cfg_hifi.reference = fa_hifi.to_string_lossy().into_owned();
        cfg_hifi.bam = bam_hifi.to_string_lossy().into_owned();
        cfg_hifi.sample = "HG002".to_string();
        cfg_hifi.sample_explicit = true;
        cfg_hifi.region = Some(format!("chr20:1-{}", asm_ref.seq.len()));
        cfg_hifi.vcf_all_alleles = true;
        cfg_hifi.methylation = true;

        let vcf_hifi_bam = run_core_vcf(&cfg_hifi).expect("HiFi BAM with default noise_model");
        let mut cfg_hifi_tiled = cfg_hifi.clone();
        cfg_hifi_tiled.tile_size = Some(3_000);
        let vcf_hifi_tiled = run_core_vcf(&cfg_hifi_tiled).expect("HiFi tiled");
        let mut cfg_hifi_cram = cfg_hifi.clone();
        cfg_hifi_cram.bam = cram_hifi.to_string_lossy().into_owned();
        let vcf_hifi_cram = run_core_vcf(&cfg_hifi_cram).expect("HiFi CRAM");

        assert!(vcf_hifi_bam.contains("##INFO=<ID=ERRP,Number=1,Type=Float,"));
        assert!(vcf_hifi_bam.contains("##FILTER=<ID=PolymerNoise,Description=\"Repeat-unit polymer stutter artifact (ERRP >= 0.005)\">"));
        assert_eq!(
            extract_variants(&vcf_hifi_bam),
            extract_variants(&vcf_hifi_tiled),
            "Tiled == Untiled required for --preset hifi with noise_model + methylation"
        );
        assert_eq!(
            extract_variants(&vcf_hifi_bam),
            extract_variants(&vcf_hifi_cram),
            "BAM == CRAM required for --preset hifi with noise_model + methylation"
        );

        let rows_hifi = extract_variants(&vcf_hifi_bam);
        let snv_row = rows_hifi
            .iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_snv}\t.\tC\tA\t")))
            .expect("chr20:10020969 C>A SNV TP row");
        assert_eq!(snv_row.split('\t').nth(6).unwrap(), "PASS");
        assert!(
            snv_row.split('\t').nth(7).unwrap().contains(";ERRP=0"),
            "SNV TP must have exact ;ERRP=0 immunity, got: {snv_row}"
        );

        let gtt_tp_row = rows_hifi
            .iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_stutter}\t.\tG\tGTT\t")))
            .expect("14163 G>GTT true 0/1 allele");
        assert_eq!(
            gtt_tp_row.split('\t').nth(6).unwrap(),
            "PASS",
            "14163 G>GTT must stay PASS: {gtt_tp_row}"
        );

        let stutter_row = rows_hifi
            .iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_stutter}\t.\tG\tGTTT\t")))
            .unwrap_or_else(|| {
                panic!("expected G>GTTT stutter row at {local_stutter} in:\n{vcf_hifi_bam}")
            });
        let st_cols: Vec<&str> = stutter_row.split('\t').collect();
        assert!(
            st_cols[6].split(';').any(|f| f == "PolymerNoise"),
            "chr20:10021810 (local {local_stutter}) G>GTTT stutter must get FILTER=PolymerNoise, got: {stutter_row}"
        );
        let st_errp: f64 = st_cols[7]
            .split(';')
            .find_map(|kv| kv.strip_prefix("ERRP="))
            .expect("ERRP present")
            .parse()
            .unwrap();
        assert!(
            (0.005..=1.0).contains(&st_errp),
            "expected ERRP in [0.005, 1.0], got {st_errp}: {stutter_row}"
        );

        // `--noise-model=annotate` keeps `;ERRP=` but omits `##FILTER=<ID=PolymerNoise,...>` and `PolymerNoise`!
        let mut cfg_hifi_ann = cfg_hifi.clone();
        cfg_hifi_ann.noise_model = Some(NoiseModelConfig::annotate());
        let vcf_hifi_ann = run_core_vcf(&cfg_hifi_ann).expect("HiFi annotate");
        assert!(vcf_hifi_ann.contains("##INFO=<ID=ERRP,Number=1,Type=Float,"));
        assert!(!vcf_hifi_ann.contains("##FILTER=<ID=PolymerNoise,"));
        let ann_stutter = extract_variants(&vcf_hifi_ann)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_stutter}\t.\tG\tGTTT\t")))
            .unwrap();
        assert!(
            !ann_stutter
                .split('\t')
                .nth(6)
                .unwrap()
                .split(';')
                .any(|f| f == "PolymerNoise"),
            "annotate mode must never stamp PolymerNoise: {ann_stutter}"
        );
        assert!(ann_stutter.contains(";ERRP="));

        // `--noise-model=off` (`None`) omits `##INFO=<ID=ERRP,...>`, `##FILTER=<ID=PolymerNoise,...>`, and `;ERRP=`!
        let mut cfg_hifi_off = cfg_hifi.clone();
        cfg_hifi_off.noise_model = None;
        let vcf_hifi_off = run_core_vcf(&cfg_hifi_off).expect("HiFi noise_model=off");
        assert!(!vcf_hifi_off.contains("ID=ERRP,"));
        assert!(!vcf_hifi_off.contains("ID=PolymerNoise,"));
        assert!(!vcf_hifi_off.contains(";ERRP="));

        // Genuine GIAB `0/1` TP `chr20:10990681 T>TAC` (`AF=0.3182 >= 0.245`) stays `PASS` under `Config::from_preset(Hifi)`!
        let hp_ref = loci.refs.get("hg002_hifi_hp_10990681").unwrap();
        let hp_sams: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi_hp_10990681")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_hp, bam_hp) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "t24_hp_tp", hp_ref, &hp_sams);
        let local_hp_tp = 10_990_681usize - (hp_ref.start1 - 1);
        let mut cfg_hp_tp = Config::from_preset(WorkflowPreset::Hifi);
        cfg_hp_tp.reference = fa_hp.to_string_lossy().into_owned();
        cfg_hp_tp.bam = bam_hp.to_string_lossy().into_owned();
        cfg_hp_tp.sample = "HG002".to_string();
        cfg_hp_tp.sample_explicit = true;
        cfg_hp_tp.region = Some(format!("chr20:{}-{}", local_hp_tp - 40, local_hp_tp + 40));
        let vcf_hp_tp = run_core_vcf(&cfg_hp_tp).expect("HiFi TP with default noise_model");
        let hp_tp_row = extract_variants(&vcf_hp_tp)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_hp_tp}\t.\tT\tTAC\t")))
            .expect("chr20:10990681 T>TAC TP row");
        assert_eq!(
            hp_tp_row.split('\t').nth(6).unwrap(),
            "PASS",
            "GIAB 0/1 TP chr20:10990681 T>TAC must stay PASS under default --preset hifi noise_model: {hp_tp_row}"
        );

        // 2. Paired HG008-T|N ONT R10.4.1 `hg008_ont_stutter_11349710` (`chr20:11349710 T>TA`, `VD1=4/12, VD2=1/8, MSI=9/1`):
        let ont_ref = loci.refs.get("hg008_ont_stutter_11349710").unwrap();
        let ont_t_sams: Vec<&str> = loci
            .sam_groups
            .get("hg008_ont_t_stutter_11349710")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let ont_n_sams: Vec<&str> = loci
            .sam_groups
            .get("hg008_ont_n_stutter_11349710")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_ont, bam_ont_t) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "t24_ont_t", ont_ref, &ont_t_sams);
        let (_fa_ont_n, bam_ont_n) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "t24_ont_n", ont_ref, &ont_n_sams);
        let local_ont_stut = 11_349_710usize - (ont_ref.start1 - 1);

        let mut cfg_ont = Config::from_preset(WorkflowPreset::Ont);
        cfg_ont.reference = fa_ont.to_string_lossy().into_owned();
        cfg_ont.bam = format!("{}|{}", bam_ont_t.display(), bam_ont_n.display());
        cfg_ont.sample = "HG008_T|HG008_N".to_string();
        cfg_ont.sample_explicit = true;
        cfg_ont.region = Some(format!(
            "chr20:{}-{}",
            local_ont_stut - 80,
            local_ont_stut + 80
        ));
        cfg_ont.fisher = true;
        cfg_ont.vcf_paired_strict = true;
        cfg_ont.min_reads = 3;
        cfg_ont.vcf_min_vd = Some(vardictrust_core::config::VcfThreshold::new(3));

        let vcf_ont = run_core_vcf(&cfg_ont).expect("paired ONT stutter VCF");
        let mut cfg_ont_tiled = cfg_ont.clone();
        cfg_ont_tiled.tile_size = Some(64);
        let vcf_ont_tiled = run_core_vcf(&cfg_ont_tiled).expect("paired ONT tiled VCF");
        assert!(vcf_ont.contains("##INFO=<ID=ERRP,Number=1,Type=Float,"));
        assert!(vcf_ont.contains("##FILTER=<ID=PolymerNoise,"));
        assert_eq!(
            extract_variants(&vcf_ont),
            extract_variants(&vcf_ont_tiled),
            "Paired ONT PolymerNoise must satisfy Tiled == Untiled"
        );
        let ont_stut_row = extract_variants(&vcf_ont)
            .into_iter()
            .find(|r| r.starts_with(&format!("chr20\t{local_ont_stut}\t.\tT\tTA\t")))
            .unwrap_or_else(|| {
                panic!("expected paired ONT T>TA stutter row at {local_ont_stut} in:\n{vcf_ont}")
            });
        assert!(
            ont_stut_row
                .split('\t')
                .nth(6)
                .unwrap()
                .split(';')
                .any(|f| f == "PolymerNoise"),
            "paired ONT chr20:11349710 T>TA stutter must get FILTER=PolymerNoise, got: {ont_stut_row}"
        );

        if let Some(bcftools) = find_bcftools_bin() {
            for (tag, fa, vcf_txt) in [
                ("hifi_nm", &fa_hifi, &vcf_hifi_bam),
                ("ont_nm", &fa_ont, &vcf_ont),
            ] {
                let p = dir.path().join(format!("{tag}.vcf"));
                std::fs::write(&p, vcf_txt).unwrap();
                let norm = Command::new(&bcftools)
                    .args([
                        "norm",
                        "-f",
                        fa.to_str().unwrap(),
                        "-c",
                        "s",
                        p.to_str().unwrap(),
                    ])
                    .output()
                    .unwrap();
                let stderr = String::from_utf8_lossy(&norm.stderr);
                assert!(
                    norm.status.success() && !stderr.to_ascii_lowercase().contains("warn"),
                    "bcftools norm failed or warned on {tag}:\n{stderr}"
                );
            }
        }

        // 3. Live on-disk verification on `scratch/g4/v120/` when staged:
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let live_ref = root.join("scratch/g4/ref/giabv3/GRCh38_GIABv3.fa");
        let live_ont_t = root.join("scratch/g4/v120/ont/HG008-T.ont.chr20_10_11p5M.bam");
        let live_ont_n = root.join("scratch/g4/v120/ont/HG008-N.ont.chr20_10_11p5M.bam");
        if live_ref.exists() && live_ont_t.exists() && live_ont_n.exists() {
            let mut live_ont_cfg = Config::from_preset(WorkflowPreset::Ont);
            live_ont_cfg.reference = live_ref.to_string_lossy().into_owned();
            live_ont_cfg.bam = format!("{}|{}", live_ont_t.display(), live_ont_n.display());
            live_ont_cfg.sample = "HG008_T|HG008_N".to_string();
            live_ont_cfg.sample_explicit = true;
            live_ont_cfg.region = Some("chr20:11278680-11278740".to_string());
            live_ont_cfg.fisher = true;
            live_ont_cfg.vcf_paired_strict = true;
            let live_tp_vcf = run_core_vcf(&live_ont_cfg).expect("live HG008 ONT TP VCF");
            let live_tp_row = extract_variants(&live_tp_vcf)
                .into_iter()
                .find(|r| r.starts_with("chr20\t11278708\t.\tA\tAT\t"))
                .expect("live HG008.ont somatic TP chr20:11278708 A>AT");
            assert_eq!(
                live_tp_row.split('\t').nth(6).unwrap(),
                "PASS",
                "live HG008.ont somatic TP chr20:11278708 A>AT must stay PASS: {live_tp_row}"
            );
        }
    }

    /// Real-data provenance: Wave C split-tile seam `[ts - 64 .. ts)` `SA:Z` lookback order on
    /// verbatim NIST GIAB `HG002` Revio HiFi `<INV>` (`hg002_hifi_inv_10807816`, `tile_size = 9839`
    /// placing `ts == 9840 == bp_lo`!), normal `SA:Z` veto `FORMAT` population (`hg008_ont_n_inv_10807816`),
    /// and `<INS>` `SVLEN` non-collision across `single_allele_sv_bucket` & `NormalSaVeto`.
    #[test]
    fn wavec_sa_split_tile_seam_lookback_order_ins_svlen_discrimination_and_normal_veto_format() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let inv_ref = loci.refs.get("inv_10807816").expect("inv_10807816 ref");
        let inv_sams: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi_inv_10807816")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_inv, bam_inv) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "wavec_inv", inv_ref, &inv_sams);

        // 1. Place tile seam at `9839 | 9840` (`tile_size = 9839`): upstream `<INV>` arms end at `9839`
        //    (`[ts - 64 .. ts)`) while inverted downstream arms map in `[9840 ..= 10457]`.
        //    `Tiled (9839)` MUST equal `Untiled` byte-for-byte (including `ALD`, `BIAS`, `SBF`, `QUAL`, `NM`)!
        let base_cfg = Config {
            reference: fa_inv.to_string_lossy().into_owned(),
            bam: bam_inv.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(format!("{}:1-{}", inv_ref.chrom, inv_ref.seq.len())),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            min_reads: 3,
            freq: 0.10,
            af_threshold: 0.10,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        };
        let vcf_untiled = run_core_vcf(&base_cfg).expect("untiled VCF");
        let mut seam_cfg = base_cfg.clone();
        seam_cfg.tile_size = Some(9_839);
        let vcf_seam = run_core_vcf(&seam_cfg).expect("seam=9839 tiled VCF");
        assert_eq!(
            extract_variants(&vcf_seam),
            extract_variants(&vcf_untiled),
            "SA:Z seam at tile_size=9839 (ts=9840==bp_lo) must match untiled byte-for-byte"
        );

        // 2. Normal 1-read `SA:Z` veto (`hg008_ont_n_inv_10807816`) must populate normal `FORMAT`
        //    `PMEAN`, `QUAL`, `MQ`, and `BIAS` (`QUAL > 0`, `MQ > 0`, `PMEAN > 0`)!
        let wt_only: Vec<&str> = inv_sams
            .iter()
            .copied()
            .filter(|s| !s.contains("\tSA:Z:"))
            .collect();
        let mut n_1read: Vec<&str> = wt_only;
        for s in loci.sam_groups.get("hg008_ont_n_inv_10807816").unwrap() {
            n_1read.push(s.as_str());
        }
        let (_fa_n, bam_n1) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "wavec_n1", inv_ref, &n_1read);
        for sv_min_len in [100, 1_000] {
            let vcf_veto = run_core_vcf(&Config {
                reference: fa_inv.to_string_lossy().into_owned(),
                bam: format!("{}|{}", bam_inv.display(), bam_n1.display()),
                sample: "TUMOR|NORMAL".to_string(),
                sample_explicit: true,
                region: Some(format!("chr20:1-{}", inv_ref.seq.len())),
                preset: Some(WorkflowPreset::Ont),
                compat: COMPAT_OFF,
                sv_min_len,
                fisher: true,
                vcf_pval: 0.25,
                min_reads: 4,
                freq: 0.10,
                af_threshold: 0.10,
                max_mismatches: 500,
                indel_size: 2_000,
                vcf_pstd_filter: false,
                vcf_max_nm: None,
                ..Config::default()
            })
            .expect("vetoed paired VCF");
            let veto_row = extract_variants(&vcf_veto)
                .into_iter()
                .find(|r| {
                    if sv_min_len == 100 {
                        r.contains("\t<INV>\t")
                    } else {
                        let c: Vec<&str> = r.split('\t').collect();
                        c.len() >= 8 && c[3].len() == 618 && c[4].len() == 618
                    }
                })
                .expect("vetoed inversion row");
            let cols: Vec<&str> = veto_row.split('\t').collect();
            let fmt_keys: Vec<&str> = cols[8].split(':').collect();
            let norm_vals: Vec<&str> = cols[10].split(':').collect();
            let norm_map: std::collections::HashMap<&str, &str> =
                fmt_keys.into_iter().zip(norm_vals).collect();
            let n_qual: f64 = norm_map["QUAL"].parse().unwrap();
            let n_mq: f64 = norm_map["MQ"].parse().unwrap();
            let n_pmean: f64 = norm_map["PMEAN"].parse().unwrap();
            assert!(
                n_qual > 0.0 && n_mq >= 20.0 && n_pmean > 0.0 && norm_map["BIAS"] != "0,0",
                "vetoed normal FORMAT must populate non-zero QUAL/MQ/PMEAN/BIAS (sv_min_len={sv_min_len}), got: {}",
                cols[10]
            );
        }

        // 3. Co-localized `<INS>` alleles of distinct `SVLEN` (`120 bp` vs `360 bp`) at the exact same
        //    anchor (`local 9000`) must BOTH survive under `--vcf-all-alleles` (`AllAllelesMeta` /
        //    `SpillableVcfAccumulator`) AND across split-tile `.var` deduplication (`SplitVarDeduper`),
        //    both in single-sample and paired somatic modes!
        let wt_rows: Vec<&str> = inv_sams
            .iter()
            .copied()
            .filter(|s| !s.contains("\tSA:Z:"))
            .collect();
        let mut two_ins_sams: Vec<String> = vec![wt_rows[0].to_string(), wt_rows[1].to_string()];
        let g_anchor = inv_ref.start1 + 8_999; // local 9000
        let g_left = g_anchor - 999;
        let g_right = g_anchor + 1;
        for (ins_len, n_copies, tag) in [(120usize, 3usize, "ins120"), (360usize, 4usize, "ins360")]
        {
            for copy_idx in 0..n_copies {
                let raw = wt_rows[2 + (copy_idx % 2)];
                let rcols: Vec<&str> = raw.split('\t').collect();
                let seq = rcols[9];
                let qual = rcols[10];
                let qname = format!("{}_{tag}_{copy_idx}", rcols[0]);
                let tail_s = seq.len() - 1_000;
                let lead_s = 1_000 + ins_len;
                let trail_s = seq.len() - (2_000 + ins_len);
                let cig_a = format!("1000M{tail_s}S");
                let cig_b = format!("{lead_s}S1000M{trail_s}S");
                two_ins_sams.push(format!(
                    "{qname}\t0\tchr20\t{g_left}\t60\t{cig_a}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_right},+,{cig_b},60,0;"
                ));
                two_ins_sams.push(format!(
                    "{qname}\t2048\tchr20\t{g_right}\t60\t{cig_b}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_left},+,{cig_a},60,0;"
                ));
            }
        }
        let two_ins_refs: Vec<&str> = two_ins_sams.iter().map(String::as_str).collect();
        let (fa_2i, bam_2i) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "wavec_2ins",
            inv_ref,
            &two_ins_refs,
        );
        let cfg_2ins_all = Config {
            reference: fa_2i.to_string_lossy().into_owned(),
            bam: bam_2i.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:1-{}", inv_ref.seq.len())),
            tile_size: Some(8_500),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF,
            sv_min_len: 100,
            vcf_all_alleles: true,
            min_reads: 3,
            freq: 0.05,
            af_threshold: 0.05,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        };
        let vcf_2ins_all = run_core_vcf(&cfg_2ins_all).expect("vcf_all_alleles 2 <INS>");
        let ins_vcf_rows: Vec<String> = extract_variants(&vcf_2ins_all)
            .into_iter()
            .filter(|r| r.contains("\t<INS>\t"))
            .collect();
        assert!(
            ins_vcf_rows.iter().any(|r| r.contains(";SVLEN=120;"))
                && ins_vcf_rows.iter().any(|r| r.contains(";SVLEN=360;")),
            "--vcf-all-alleles must retain BOTH co-localized <INS> SVLEN=120 and SVLEN=360, got: {ins_vcf_rows:?}"
        );
        let var_2ins_tiled = run_core_var(&cfg_2ins_all).expect("tiled .var 2 <INS>");
        let ins_var_rows: Vec<&str> = var_2ins_tiled
            .lines()
            .filter(|l| l.contains("\t<INS>\t"))
            .collect();
        assert_eq!(
            ins_var_rows.len(),
            2,
            "SplitVarDeduper must retain BOTH co-localized <INS> rows across split tiles, got: {ins_var_rows:?}"
        );

        let (_fa_wt, bam_wt) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "wavec_2ins_n", inv_ref, &wt_rows);
        let mut cfg_2ins_paired = cfg_2ins_all.clone();
        cfg_2ins_paired.bam = format!("{}|{}", bam_2i.display(), bam_wt.display());
        cfg_2ins_paired.sample = "TUMOR|NORMAL".to_string();
        cfg_2ins_paired.fisher = true;
        let vcf_2ins_paired =
            run_core_vcf(&cfg_2ins_paired).expect("paired vcf_all_alleles 2 <INS>");
        let ins_paired_vcf: Vec<String> = extract_variants(&vcf_2ins_paired)
            .into_iter()
            .filter(|r| r.contains("\t<INS>\t"))
            .collect();
        assert!(
            ins_paired_vcf.iter().any(|r| r.contains(";SVLEN=120;"))
                && ins_paired_vcf.iter().any(|r| r.contains(";SVLEN=360;")),
            "paired --vcf-all-alleles must retain BOTH co-localized <INS> SVLEN=120 and SVLEN=360, got: {ins_paired_vcf:?}"
        );
        let var_2ins_paired = run_core_var(&cfg_2ins_paired).expect("paired tiled .var 2 <INS>");
        let ins_paired_var: Vec<&str> = var_2ins_paired
            .lines()
            .filter(|l| l.contains("\t<INS>\t"))
            .collect();
        assert_eq!(
            ins_paired_var.len(),
            2,
            "paired SplitVarDeduper must retain BOTH co-localized <INS> rows across split tiles, got: {ins_paired_var:?}"
        );

        // Polyclonal explicit `< sv_min_len` (`sv_min_len = 1_000`) co-localized `+120 bp` & `+360 bp` insertions:
        let mut cfg_2ins_explicit = cfg_2ins_all;
        cfg_2ins_explicit.sv_min_len = 1_000;
        let vcf_2ins_explicit =
            run_core_vcf(&cfg_2ins_explicit).expect("explicit polyclonal 2ins VCF");
        let exp_2ins_rows = extract_variants(&vcf_2ins_explicit);
        assert!(
            !exp_2ins_rows.iter().any(|r| r.contains("\t<INS>\t"))
                && exp_2ins_rows.iter().any(|r| {
                    let c: Vec<&str> = r.split('\t').collect();
                    c.len() >= 5 && c[4].len().saturating_sub(c[3].len()) == 120
                })
                && exp_2ins_rows.iter().any(|r| {
                    let c: Vec<&str> = r.split('\t').collect();
                    c.len() >= 5 && c[4].len().saturating_sub(c[3].len()) == 360
                }),
            "polyclonal < sv_min_len SA:Z insertions (+120 bp & +360 bp) must both materialize explicitly under --vcf-all-alleles:\n{vcf_2ins_explicit}"
        );
    }

    /// Real-data provenance:
    /// - NIST GIAB `HG002` PacBio HiFi Revio reads (`hg002_hifi_inv_10807816` on `REF inv_10807816`
    ///   `GRCh38_GIABv3` `chr20` in `fixtures/v120/v120_real_loci.tsv.gz`), testing intra-contig
    ///   `SA:Z` `52-bp` (*CALR*-scale) deletion and `285-bp` (*FLT3*-ITD-scale) tandem duplication
    ///   explicit non-symbolic `REF`/`ALT` materialization and Tan et al. (2015) 5' left-alignment
    ///   when shorter than `config.sv_min_len` (`-L 1000` default).
    #[test]
    fn task31_saz_sub_sv_min_len_52bp_del_and_285bp_itd_explicit_left_aligned_vcf() {
        use vardictrust_core::config::WorkflowPreset;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let inv_ref = loci.refs.get("inv_10807816").expect("inv_10807816 ref");
        let wt_rows: Vec<&str> = loci
            .sam_groups
            .get("hg002_hifi_inv_10807816")
            .expect("hg002_hifi_inv_10807816 sams")
            .iter()
            .filter(|s| !s.contains("\tSA:Z:"))
            .map(String::as_str)
            .collect();

        let mut sams: Vec<String> = vec![wt_rows[0].to_string(), wt_rows[1].to_string()];
        // 1) 52-bp deletion (*CALR* del52-scale): left segment ends at local `8200`, right resumes at local `8253` (`gap = 52 bp`).
        let g_del_lo = inv_ref.start1 + 8_199; // local 8200
        let g_del_left = g_del_lo - 999;
        let g_del_right = g_del_lo + 53; // local 8253 (`8253 - 8200 - 1 = 52 bp` deleted: local `8201..=8252`)
                                         // 2) 285-bp tandem duplication (*FLT3*-ITD-scale): left segment covers `[local 9101..=9385]`, right restarts at `local 9101` (`285 bp`).
        let g_itd_lo = inv_ref.start1 + 9_100; // local 9101
        let g_itd_left = g_itd_lo - 715; // 1000M ends at `g_itd_lo + 284` = local `9385` (`9385 - 9101 + 1 = 285 bp`)

        for (idx, raw) in wt_rows.iter().skip(1).take(3).enumerate() {
            let cols: Vec<&str> = raw.split('\t').collect();
            let seq = cols[9];
            let qual = cols[10];

            let q_del = format!("{}_calr52_{idx}", cols[0]);
            let tail_a = seq.len() - 1_000;
            let trail_b = seq.len() - 2_000;
            let cig_a = format!("1000M{tail_a}S");
            let cig_b = format!("1000S1000M{trail_b}S");
            sams.push(format!(
                "{q_del}\t0\tchr20\t{g_del_left}\t60\t{cig_a}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_del_right},+,{cig_b},60,0;"
            ));
            sams.push(format!(
                "{q_del}\t2048\tchr20\t{g_del_right}\t60\t{cig_b}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_del_left},+,{cig_a},60,0;"
            ));

            let q_itd = format!("{}_flt3itd285_{idx}", cols[0]);
            sams.push(format!(
                "{q_itd}\t0\tchr20\t{g_itd_left}\t60\t{cig_a}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_itd_lo},+,{cig_b},60,0;"
            ));
            sams.push(format!(
                "{q_itd}\t2048\tchr20\t{g_itd_lo}\t60\t{cig_b}\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\tSA:Z:chr20,{g_itd_left},+,{cig_a},60,0;"
            ));
        }

        let sam_refs: Vec<&str> = sams.iter().map(String::as_str).collect();
        let (fa_p, bam_p) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "task31_saz_itd",
            inv_ref,
            &sam_refs,
        );
        let cram_p =
            common::write_cram_from_bam_and_fasta(dir.path(), "task31_saz_itd", &fa_p, &bam_p);

        let cfg_explicit = Config {
            reference: fa_p.to_string_lossy().into_owned(),
            bam: bam_p.to_string_lossy().into_owned(),
            sample: "HG002".to_string(),
            sample_explicit: true,
            region: Some(format!("chr20:1-{}", inv_ref.seq.len())),
            preset: Some(WorkflowPreset::Hifi),
            compat: COMPAT_OFF, // sv_min_len = 1_000 default
            min_reads: 2,
            freq: 0.05,
            af_threshold: 0.05,
            max_mismatches: 200,
            indel_size: 2_000,
            vcf_pstd_filter: false,
            vcf_max_nm: None,
            ..Config::default()
        };
        let vcf_exp = run_core_vcf(&cfg_explicit).expect("explicit del52 + itd285 VCF");
        let rows = extract_variants(&vcf_exp);
        assert!(
            !rows
                .iter()
                .any(|r| r.contains("\t<DEL>\t") || r.contains("\t<DUP>\t") || r.contains("\t<INS>\t")),
            "52-bp DEL and 285-bp ITD < sv_min_len=1000 must emit 0 symbolic tokens, got:\n{vcf_exp}"
        );
        let del52_row = rows
            .iter()
            .find(|r| {
                let c: Vec<&str> = r.split('\t').collect();
                c.len() >= 8 && c[3].len() == 53 && c[4].len() == 1 && c[6] == "PASS"
            })
            .unwrap_or_else(|| panic!("expected explicit 52-bp deletion row in:\n{vcf_exp}"));
        let del52_pos: usize = del52_row.split('\t').nth(1).unwrap().parse().unwrap();
        assert!(
            del52_pos <= 8_200
                && &inv_ref.seq[del52_pos - 1..del52_pos - 1 + 53]
                    == del52_row.split('\t').nth(3).unwrap().as_bytes(),
            "52-bp deletion REF must match 5'-left-aligned FASTA slice: {del52_row}"
        );

        let itd285_row = rows
            .iter()
            .find(|r| {
                let c: Vec<&str> = r.split('\t').collect();
                c.len() >= 8 && c[3].len() == 1 && c[4].len() == 286 && c[6] == "PASS"
            })
            .unwrap_or_else(|| panic!("expected explicit 285-bp ITD row in:\n{vcf_exp}"));
        let itd285_pos: usize = itd285_row.split('\t').nth(1).unwrap().parse().unwrap();
        assert!(
            itd285_pos <= 9_100
                && itd285_row.contains(";VD=3;")
                && itd285_row.contains(";SPLITREAD=3;"),
            "285-bp ITD must be 5'-left-aligned with VD=3, SPLITREAD=3: {itd285_row}"
        );

        // BAM == CRAM & Tiled == Untiled invariance
        let mut cfg_cram = cfg_explicit.clone();
        cfg_cram.bam = cram_p.to_string_lossy().into_owned();
        assert_eq!(vcf_exp, run_core_vcf(&cfg_cram).expect("CRAM VCF"));
        let mut cfg_tiled = cfg_explicit.clone();
        cfg_tiled.tile_size = Some(3_000);
        assert_eq!(vcf_exp, run_core_vcf(&cfg_tiled).expect("Tiled VCF"));

        // With `sv_min_len: 50`, both switch to symbolic `<DEL>` (`SVLEN=-52`) and `<DUP>` (`SVLEN=285`)!
        let mut cfg_sym = cfg_explicit;
        cfg_sym.sv_min_len = 50;
        let vcf_sym = run_core_vcf(&cfg_sym).expect("symbolic -L 50 VCF");
        let sym_rows = extract_variants(&vcf_sym);
        assert!(
            sym_rows
                .iter()
                .any(|r| r.contains("\t<DEL>\t") && r.contains(";SVLEN=-52;"))
                && sym_rows
                    .iter()
                    .any(|r| r.contains("\t<DUP>\t") && r.contains(";SVLEN=285;")),
            "with sv_min_len=50, 52-bp DEL and 285-bp DUP must emit symbolic <DEL>/<DUP>:\n{vcf_sym}"
        );
    }

    /// Real-data provenance:
    /// - ENA `PRJNA412416` `SRR6109255` (`PF1` CRISPR-DS *TP53* duplex capture, `tp53_r248q` in
    ///   `fixtures/v120/v120_real_loci.tsv.gz`), verifying immutable version-pinned
    ///   `CompatTarget::{V1_1, V1_2}` profiles (`32` switches `1..=32` vs `50` switches `1..=50`),
    ///   `##VarDictRustCompat={v1.1|v1.2|off}` VCF headers vs default `--compat=vardictjava`, and
    ///   the documented `v1.2` `-k 0 -m 1000` consensus-BAM `DP_N` delta recipe (`DP(-K) >= DP(no -K)`
    ///   everywhere with strictly positive `DP_N` at `'N'`-masked positions, Issue `#190`).
    /// - Git-tracked `VarDictJava/.../integrationtests/NA24385_chr_20_20156208_20234556.bam`
    ///   (`GRCh37.fa`, `20:20159322 TC>CCG` `&`-insertion Complex: Switch 43 `AD=0,58` +
    ///   `REFBIAS=0:0` under `V1_2`/`OFF` vs `AD=75,58` + `REFBIAS=38:37` under `VJ` and
    ///   leave-one-out `without_switch(42)`, Issue `#188` T3).
    /// - Git-tracked `VarDictJava/.../integrationtests/Colo829.chr20.DUPDiscSV.bam`
    ///   (`hg19.fa`, `chr20:47131169 CCCA>TGCG` non-`&` Complex baseline `AD=10,9`, Issue `#188` T3).
    #[test]
    fn task31_compat_v1_1_and_v1_2_pinned_profiles_and_vcf_headers() {
        use vardictrust_core::config::parse_compat_target;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let r248q_ref = loci.refs.get("tp53_r248q").expect("tp53_r248q ref");
        let r248q_t: Vec<&str> = loci
            .sam_groups
            .get("tp53_r248q_tumor")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_p, bam_p) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "compat_pin", r248q_ref, &r248q_t);

        let run_target = |raw: &str| -> String {
            let target = parse_compat_target(raw).expect("valid compat target");
            run_core_vcf(&Config {
                reference: fa_p.to_string_lossy().into_owned(),
                bam: bam_p.to_string_lossy().into_owned(),
                sample: "PF1".to_string(),
                sample_explicit: true,
                region: Some("chr17:195-495".to_string()),
                min_reads: 2,
                freq: 0.01,
                af_threshold: 0.01,
                compat: target.profile(),
                ..Config::default()
            })
            .expect("run_core_vcf")
        };

        let vcf_vj = run_target("vardictjava");
        let vcf_v11 = run_target("v1.1");
        let vcf_v12 = run_target("v1.2");
        let vcf_off = run_target("off");

        assert!(
            !vcf_vj.contains("##VarDictRustCompat="),
            "default --compat=vardictjava must never emit ##VarDictRustCompat header"
        );
        assert!(vcf_v11.contains("##VarDictRustCompat=v1.1\n"));
        assert!(vcf_v12.contains("##VarDictRustCompat=v1.2\n"));
        assert!(vcf_off.contains("##VarDictRustCompat=off\n"));

        // Under v1.1 (switches 1..=32), Switch 31 (`omit_nonsv_vcf_end`) is ON (no `;END=` on SNV)
        // while Switch 42 (`consensus_bam_compat`) and Switch 48 (`continuous_pstd_qstd`) are OFF (`VD=12`, binary `PSTD=1`)!
        let row_v11 = extract_variants(&vcf_v11)
            .into_iter()
            .find(|r| r.starts_with("chr17\t319\t.\tG\tA\t"))
            .expect("v1.1 row");
        assert!(
            !row_v11.contains(";END=")
                && row_v11.contains(";DP=16;VD=12;")
                && row_v11.contains(";PSTD=1;"),
            "v1.1 must activate Switches 1..=32 only (no END, VD=12 without Switch 42, binary PSTD=1 without Switch 48), got: {row_v11}"
        );

        // Under v1.2 (switches 1..=53), Switch 42 rescues all 4 'N'-masked duplex reads (`VD=16`) and Switch 48 emits continuous SD!
        let row_v12 = extract_variants(&vcf_v12)
            .into_iter()
            .find(|r| r.starts_with("chr17\t319\t.\tG\tA\t"))
            .expect("v1.2 row");
        assert!(
            row_v12.contains(";DP=20;VD=16;") && !row_v12.contains(";PSTD=1;"),
            "v1.2 must activate Switches 1..=53 (VD=16 with Switch 42, continuous PSTD SD with Switch 48), got: {row_v12}"
        );
        assert_eq!(
            extract_variants(&vcf_v12),
            extract_variants(&vcf_off),
            "in v1.2.x (53 switches), --compat=v1.2 and --compat=off variant rows must match identically"
        );

        // Issue #190 & Switch 51 (`consensus_n_exempt_with_include_n`): both `-k 0 -m 1000` AND
        // native default `realign: 1` (`-m 8`) `-p -K` vs `-p` preserve `DP(-p -K) >= DP(-p)`
        // everywhere with strictly positive `DP_N` deltas on real `fgumi` duplex reads (`tp53_r248q_tumor`),
        // plus gated live replay across `scratch/g4/v120/umi/*.bam`.
        for (mode_lbl, realign_val, mm_val) in
            [("k0_m1000", 0u8, 1_000u32), ("native_default", 1u8, 8u32)]
        {
            let dp_n_base = Config {
                reference: fa_p.to_string_lossy().into_owned(),
                bam: bam_p.to_string_lossy().into_owned(),
                sample: "PF1".to_string(),
                sample_explicit: true,
                region: Some("chr17:195-495".to_string()),
                pileup: true,
                realign: realign_val,
                max_mismatches: mm_val,
                compat: vardictrust_core::config::COMPAT_V1_2,
                threads: 1,
                ..Config::default()
            };
            let dp_n_no_k = normalize_var_rows(
                &run_core_var(&Config {
                    include_n: false,
                    ..dp_n_base.clone()
                })
                .expect("consensus -p"),
                36,
            );
            let dp_n_with_k = normalize_var_rows(
                &run_core_var(&Config {
                    include_n: true,
                    ..dp_n_base
                })
                .expect("consensus -p -K"),
                36,
            );
            assert_eq!(
                dp_n_no_k.len(),
                dp_n_with_k.len(),
                "consensus ({mode_lbl}) -p and -p -K must emit identical row counts"
            );
            let mut positive_dp_n_rows = 0usize;
            for (r0, rk) in dp_n_no_k.iter().zip(dp_n_with_k.iter()) {
                let c0: Vec<&str> = r0.split('\t').collect();
                let ck: Vec<&str> = rk.split('\t').collect();
                assert_eq!(
                    &c0[2..=6],
                    &ck[2..=6],
                    "consensus ({mode_lbl}) -K must preserve identical (chr, start, end, ref, alt) keys"
                );
                let dp0: u32 = c0[7].parse().expect("dp0");
                let dpk: u32 = ck[7].parse().expect("dpk");
                assert!(
                    dpk >= dp0,
                    "consensus ({mode_lbl}) -p -K must never lose depth vs -p (0 negative DP_N deltas): {c0:?} vs {ck:?}"
                );
                if dpk > dp0 {
                    positive_dp_n_rows += 1;
                }
            }
            assert!(
                positive_dp_n_rows > 0,
                "expected strictly positive DP_N deltas ({mode_lbl}) on 'N'-masked duplex bases in tp53_r248q_tumor"
            );
        }

        // Issue #188 T3 & Switch 52 (`complex_non_conflicting_ref_depth`):
        // 1. Keep Switch 43 (`only_switch(42)`) intact when `Switch 52 = false` on `NA24385 20:20159322 TC>CCG` (`+C&CG`).
        // 2. Verify Switch 52 standalone (`only_switch(51)`) AND `COMPAT_V1_2`/`COMPAT_OFF` emit `AD=0,58` & `REFBIAS=0:0`
        //    on `NA24385 20:20159322 TC>CCG`, reverting to `AD=75,58` & `REFBIAS=38:37` when `{42, 51}` are both off.
        // 3. Preserve `Colo829 chr20:47131169 CCCA>TGCG` `AD=10,9` clean non-`&` Complex baseline.
        // 4. Gated live `scratch/g4/` verification across `umi/*.bam`, `HG008-T|N.ont`, `HG002.hifi`, `SEQC2`, and `HG002`.
        ensure_fastas_converted();
        let droot = data_root();
        let na24385_base = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/GRCh37.fa")
                .to_string_lossy()
                .into_owned(),
            bam: droot
                .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24385_chr_20_20156208_20234556.bam")
                .to_string_lossy()
                .into_owned(),
            sample: "NA24385".to_string(),
            sample_explicit: true,
            region: Some("20:20159250-20159400".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            threads: 1,
            ..Config::default()
        };
        let find_na24385_row = |compat: vardictrust_core::config::CompatProfile| -> String {
            let vcf = run_core_vcf(&Config {
                compat,
                ..na24385_base.clone()
            })
            .expect("NA24385 20:20159322 VCF");
            extract_variants(&vcf)
                .into_iter()
                .find(|r| r.starts_with("20\t20159322\t.\tTC\tCCG\t"))
                .unwrap_or_else(|| panic!("expected 20:20159322 TC>CCG row in:\n{vcf}"))
        };
        let na_vj = find_na24385_row(COMPAT_VARDICTJAVA_1_8_3);
        let na_only_sw43 = find_na24385_row(
            vardictrust_core::config::CompatProfile::only_switch(42).expect("only Switch 43"),
        );
        let na_only_sw52 = find_na24385_row(
            vardictrust_core::config::CompatProfile::only_switch(51).expect("only Switch 52"),
        );
        let na_v12 = find_na24385_row(vardictrust_core::config::COMPAT_V1_2);
        let na_off = find_na24385_row(COMPAT_OFF);
        let full_53_mask = (1u64 << vardictrust_core::config::COMPAT_SWITCH_COUNT) - 1;
        let na_no_sw43_sw52 = find_na24385_row(vardictrust_core::config::CompatProfile::from_mask(
            full_53_mask & !((1u64 << 42) | (1u64 << 51)),
        ));
        let na_vj_cols: Vec<&str> = na_vj.split('\t').collect();
        let na_sw43_cols: Vec<&str> = na_only_sw43.split('\t').collect();
        let na_sw52_cols: Vec<&str> = na_only_sw52.split('\t').collect();
        let na_v12_cols: Vec<&str> = na_v12.split('\t').collect();
        let na_no_both_cols: Vec<&str> = na_no_sw43_sw52.split('\t').collect();
        assert!(
            na_vj_cols[7].contains(";REFBIAS=38:37;")
                && vcf_format_field(na_vj_cols[8], na_vj_cols[9], "AD") == "75,58",
            "default --compat=vardictjava must replicate base-1 AD=75,58 and REFBIAS=38:37 on 20:20159322 TC>CCG, got: {na_vj}"
        );
        assert!(
            na_sw43_cols[7].contains(";REFBIAS=0:0;")
                && vcf_format_field(na_sw43_cols[8], na_sw43_cols[9], "AD") == "0,58",
            "Switch 43 standalone (Switch 52 = false) must stay intact and emit AD=0,58 and REFBIAS=0:0 on 20:20159322 TC>CCG, got: {na_only_sw43}"
        );
        assert!(
            na_sw52_cols[7].contains(";REFBIAS=0:0;")
                && vcf_format_field(na_sw52_cols[8], na_sw52_cols[9], "AD") == "0,58",
            "Switch 52 standalone (Switch 43 = false) must emit AD=0,58 and REFBIAS=0:0 on 20:20159322 TC>CCG, got: {na_only_sw52}"
        );
        assert!(
            na_v12_cols[7].contains(";REFBIAS=0:0;")
                && vcf_format_field(na_v12_cols[8], na_v12_cols[9], "AD") == "0,58",
            "--compat=v1.2 must emit integer AD=0,58 and REFBIAS=0:0 on 20:20159322 TC>CCG, got: {na_v12}"
        );
        assert!(
            na_no_both_cols[7].contains(";REFBIAS=38:37;")
                && vcf_format_field(na_no_both_cols[8], na_no_both_cols[9], "AD") == "75,58",
            "disabling both Switch 43 (idx 42) and Switch 52 (idx 51) must revert 20:20159322 TC>CCG to AD=75,58 and REFBIAS=38:37, got: {na_no_sw43_sw52}"
        );
        assert_eq!(
            na_v12, na_off,
            "--compat=v1.2 and --compat=off must agree identically on 20:20159322 TC>CCG"
        );

        let colo_base = Config {
            reference: droot
                .join("VarDictJava/testdata/fastas/hg19.fa")
                .to_string_lossy()
                .into_owned(),
            bam: droot
                .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.DUPDiscSV.bam")
                .to_string_lossy()
                .into_owned(),
            sample: "COLO829".to_string(),
            sample_explicit: true,
            region: Some("chr20:47131100-47131250".to_string()),
            freq: 0.01,
            af_threshold: 0.01,
            threads: 1,
            ..Config::default()
        };
        for (label, compat) in [
            ("vardictjava", COMPAT_VARDICTJAVA_1_8_3),
            ("v1.2", vardictrust_core::config::COMPAT_V1_2),
            ("off", COMPAT_OFF),
        ] {
            let vcf = run_core_vcf(&Config {
                compat,
                ..colo_base.clone()
            })
            .expect("Colo829 chr20:47131169 VCF");
            let row = extract_variants(&vcf)
                .into_iter()
                .find(|r| r.starts_with("chr20\t47131169\t.\tCCCA\tTGCG\t"))
                .unwrap_or_else(|| panic!("expected chr20:47131169 CCCA>TGCG row ({label})"));
            let cols: Vec<&str> = row.split('\t').collect();
            assert_eq!(
                vcf_format_field(cols[8], cols[9], "AD"),
                "10,9",
                "Colo829 chr20:47131169 CCCA>TGCG non-& Complex baseline must preserve AD=10,9 under {label}, got: {row}"
            );
        }

        // Gated live `scratch/g4/` empirical verification when staged BAMs are present on disk:
        let g4_root = droot.join("scratch/g4");
        let grch38_d1 = g4_root.join("ref/d1vd1/GRCh38.d1.vd1.fa");
        let giab_ref = g4_root.join("ref/giabv3/GRCh38_GIABv3.fa");
        let ont_t = g4_root.join("v120/ont/HG008-T.ont.chr20_10_11p5M.bam");
        let ont_n = g4_root.join("v120/ont/HG008-N.ont.chr20_10_11p5M.bam");
        if giab_ref.is_file() && ont_t.is_file() && ont_n.is_file() {
            let ont_cfg = Config {
                reference: giab_ref.to_string_lossy().into_owned(),
                bam: format!("{}|{}", ont_t.display(), ont_n.display()),
                sample: "HG008T|HG008N".to_string(),
                sample_explicit: true,
                region: Some("chr20:10017750-10017950".to_string()),
                fisher: true,
                methylation: true,
                threads: 1,
                ..Config::from_preset(vardictrust_core::config::WorkflowPreset::Ont)
            };
            let ont_vcf = run_core_vcf(&ont_cfg).expect("live HG008-T|N.ont Sw52 VCF");
            let ont_row = extract_variants(&ont_vcf)
                .into_iter()
                .find(|r| r.starts_with("chr20\t10017840\t.\tCA\tTG\t"))
                .expect("live HG008-T|N.ont chr20:10017840 CA>TG");
            let oc: Vec<&str> = ont_row.split('\t').collect();
            assert_eq!(vcf_format_field(oc[8], oc[9], "AD"), "0,43");
            assert_eq!(vcf_format_field(oc[8], oc[9], "METH"), ".,0.5867");
        }
        let hifi_bam = g4_root.join("v120/hifi/HG002.hifi.chr20_10_11p5M.bam");
        if giab_ref.is_file() && hifi_bam.is_file() {
            let hifi_cfg = Config {
                reference: giab_ref.to_string_lossy().into_owned(),
                bam: hifi_bam.to_string_lossy().into_owned(),
                sample: "HG002".to_string(),
                sample_explicit: true,
                region: Some("chr20:10476050-10476250".to_string()),
                methylation: true,
                threads: 1,
                ..Config::from_preset(vardictrust_core::config::WorkflowPreset::Hifi)
            };
            let hifi_vcf = run_core_vcf(&hifi_cfg).expect("live HG002.hifi Sw52 VCF");
            let hifi_row = extract_variants(&hifi_vcf)
                .into_iter()
                .find(|r| r.starts_with("chr20\t10476141\t.\tAC\tGCTG\t"))
                .expect("live HG002.hifi chr20:10476141 AC>GCTG");
            let hc: Vec<&str> = hifi_row.split('\t').collect();
            assert!(
                hc[7].contains(";DP=42;VD=40;")
                    && hc[7].contains(";BIAS=0:2;REFBIAS=0:0;")
                    && hc[7].contains(";HICNT=40;HICOV=40;")
                    && !hc[7].contains("DMETH="),
                "Switch 52 must reconcile HG002.hifi chr20:10476141 HICOV=40<=DP=42 and BIAS=0:2, got: {hifi_row}"
            );
            assert_eq!(vcf_format_field(hc[8], hc[9], "AD"), "0,40");
        }
        let seqc2_t = g4_root.join("seqc2/HCC1395.bam");
        let seqc2_n = g4_root.join("seqc2/HCC1395BL.bam");
        if grch38_d1.is_file() && seqc2_t.is_file() && seqc2_n.is_file() {
            let seqc2_vcf = run_core_vcf(&Config {
                reference: grch38_d1.to_string_lossy().into_owned(),
                bam: format!("{}|{}", seqc2_t.display(), seqc2_n.display()),
                sample: "HCC1395|HCC1395BL".to_string(),
                sample_explicit: true,
                region: Some("chr17:82036200-82036700".to_string()),
                freq: 0.01,
                af_threshold: 0.01,
                fisher: true,
                compat: vardictrust_core::config::COMPAT_V1_2,
                threads: 1,
                ..Config::default()
            })
            .expect("live SEQC2 chr17:82036311 VCF");
            let s_row = extract_variants(&seqc2_vcf)
                .into_iter()
                .find(|r| r.starts_with("chr17\t82036311\t"))
                .expect("live SEQC2 chr17:82036311 232bp Complex");
            let sc: Vec<&str> = s_row.split('\t').collect();
            assert_eq!(
                vcf_format_field(sc[8], sc[9], "AD"),
                "143,0",
                "M_conflict must preserve 143 clean partial-overlap REF reads on 232bp SEQC2 chr17:82036311 (never 0,0): {s_row}"
            );
            assert_eq!(vcf_format_field(sc[8], sc[10], "AD"), "77,3");
        }
    }

    /// Real-data provenance:
    /// - ENA `PRJNA412416` `SRR6109255` (`PF1` CRISPR-DS *TP53* duplex) & `SRR6109262` (`B7` WT
    ///   matched normal) verbatim `fgumi` consensus reads (`tp53_r248q` in `v120_real_loci.tsv.gz`)
    ///   plus FDA SEQC2 `SRR13224675` (`SampleAC5_QGN1` QIAseq V3 SPE simplex UMI, `srr13224675_pten`),
    ///   verifying `Switch 42` per-base `ad`/`bd`/`ae`/`be`/`ac`/`bc` overhang demotion, `ad=66,bd=31,be=1`
    ///   tolerance, `Policy B` `VD=1` duplex-only rescue (`pSTD`, `Bias`, and `--paired-strict` `P0.05`
    ///   exemptions + `INFO/HOTSPOT` across `SpillableVcfAccumulator`), and simplex `VD=1` rejection.
    #[test]
    fn task31_hotspot_policy_b_duplex_vd1_rescue_overhang_guard_and_simplex_block() {
        use std::io::Write as _;
        use vardictrust_core::config::{OrientationBiasConfig, VcfThreshold, WorkflowPreset};
        use vardictrust_core::hotspot::parse_hotspot_spec;

        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();
        let r248q_ref = loci.refs.get("tp53_r248q").expect("tp53_r248q ref");
        let r248q_n: Vec<&str> = loci
            .sam_groups
            .get("tp53_r248q_normal")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let r248q_t: Vec<&str> = loci
            .sam_groups
            .get("tp53_r248q_tumor")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();

        // Local coordinate `430` in `tp53_r248q` (`7673791 + 430 - 1 = 7674220`) is canonical *TP53* R248Q (`C>T`)!
        assert_eq!(&r248q_ref.seq[429..430], b"C");
        let hs_vcf_path = dir.path().join("tp53_hotspots.vcf");
        {
            let mut f = std::fs::File::create(&hs_vcf_path).unwrap();
            writeln!(f, "##fileformat=VCFv4.2").unwrap();
            writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
            writeln!(f, "chr17\t319\t.\tG\tA\t.\tPASS\t.").unwrap();
            writeln!(f, "chr17\t430\t.\tC\tT\t.\tPASS\t.").unwrap();
        }
        let hs_cfg = parse_hotspot_spec(&hs_vcf_path.to_string_lossy())
            .unwrap()
            .unwrap();

        // Build background WT duplex reads from real `B7` (`SRR6109262`) normal reads (`24` reads -> `DP >= 24`, so `VD=1` has `AF ~ 0.04 >= 0.0005`).
        let mut wt_bg: Vec<String> = Vec::new();
        for copy in 0..4 {
            for (idx, line) in r248q_n.iter().enumerate() {
                let mut cols: Vec<String> = line.split('\t').map(String::from).collect();
                cols[0] = format!("{}_bg_{copy}_{idx}", cols[0]);
                for col in &mut cols[11..] {
                    if let Some(mi) = col.strip_prefix("MI:Z:") {
                        *col = format!("MI:Z:{mi}_{copy}_{idx}");
                    }
                }
                wt_bg.push(cols.join("\t"));
            }
        }

        // Grab verbatim `PF1:54791` (`FLAG=99`, `pos=7673988` -> local `198`, `289M` covering local `430` at `qpos = 430 - 198 = 232`)
        // and mutate ONLY `qpos = 232` (`C -> T`, *TP53* R248Q) on 1 read (`VD = 1`)!
        let pf1_template = r248q_t
            .iter()
            .copied()
            .find(|l| l.starts_with("PF1:54791\t99\t"))
            .expect("PF1:54791 F1R2");
        let mk_single_mutant_read = |tag_suffix: &str| -> String {
            let mut cols: Vec<String> = pf1_template.split('\t').map(String::from).collect();
            cols[0] = "PF1:vd1_r248q".to_string();
            let mut seq_b = cols[9].as_bytes().to_vec();
            // Revert local 319 (`qpos = 319 - 198 = 121`) back to ref `G` and set local 430 (`qpos = 232`) to hotspot `T` (`C>T`):
            seq_b[121] = b'G';
            seq_b[232] = b'T';
            cols[9] = String::from_utf8(seq_b).unwrap();
            cols.truncate(11);
            cols.push("NM:i:1".to_string());
            cols.push("MI:Z:vd1_mol".to_string());
            format!("{}\t{tag_suffix}", cols.join("\t"))
        };
        let seq_len = pf1_template.split('\t').nth(9).unwrap().len();

        // Case 1 (Falsification — SRR6109262 overhang hazard):
        // Read-level `aD:i:66, bD:i:31` (`aD >= 1 && bD >= 1`!), BUT at `qpos = 232`, `ad[232] = 66, bd[232] = 0` (single-strand mate overhang!).
        // Under strict per-base `Switch 42` + `Policy B`, `duplex_cnt == 0` -> `eff_min_vd = 2` -> `VD=1` MUST BE BLOCKED (`0` PASS)!
        let mut ad_overhang = vec!["10".to_string(); seq_len];
        let mut bd_overhang = vec!["10".to_string(); seq_len];
        ad_overhang[232] = "66".to_string();
        bd_overhang[232] = "0".to_string();
        let overhang_tags = format!(
            "cD:i:97\taD:i:66\tbD:i:31\tad:B:S,{}\tbd:B:S,{}",
            ad_overhang.join(","),
            bd_overhang.join(",")
        );
        let mut overhang_sams = wt_bg.clone();
        overhang_sams.push(mk_single_mutant_read(&overhang_tags));
        let overhang_refs: Vec<&str> = overhang_sams.iter().map(String::as_str).collect();
        let (fa_ovh, bam_ovh) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "hs_overhang",
            r248q_ref,
            &overhang_refs,
        );

        let mut ctdna_hs_cfg = Config::from_preset(WorkflowPreset::Ctdna);
        ctdna_hs_cfg.reference = fa_ovh.to_string_lossy().into_owned();
        ctdna_hs_cfg.bam = bam_ovh.to_string_lossy().into_owned();
        ctdna_hs_cfg.sample = "PF1".to_string();
        ctdna_hs_cfg.sample_explicit = true;
        ctdna_hs_cfg.region = Some("chr17:400-460".to_string());
        ctdna_hs_cfg.vcf_min_depth = Some(VcfThreshold::new(10));
        ctdna_hs_cfg.hotspot = Some(hs_cfg.clone());
        ctdna_hs_cfg.orientation_bias = Some(OrientationBiasConfig::default());

        let vcf_ovh = run_core_vcf(&ctdna_hs_cfg).expect("overhang VCF");
        assert!(
            !extract_variants(&vcf_ovh)
                .iter()
                .any(|r| r.starts_with("chr17\t430\t.\tC\tT\t") && r.contains("\tPASS\t")),
            "VD=1 single-strand overhang (bd[232]==0 despite aD=66,bD=31) MUST NOT pass Policy B:\n{vcf_ovh}"
        );

        // Case 2 (Positive — SRR6109255 `ad=66, bd=31, ae=0, be=1` `be/bd = 3.23% <= 5%`):
        // True per-base duplex `VD=1` at *TP53* R248Q (`local 430 C>T`) -> `duplex_cnt == 1` -> `eff_min_vd == 1`!
        // Must PASS with `INFO/HOTSPOT`, exempting `pSTD`, `Bias`, and `OrientationBias`, AND persisting across `SpillableVcfAccumulator`!
        let mut ad_true = vec!["10".to_string(); seq_len];
        let mut bd_true = vec!["10".to_string(); seq_len];
        let ae_true = vec!["0".to_string(); seq_len];
        let mut be_true = vec!["0".to_string(); seq_len];
        ad_true[232] = "66".to_string();
        bd_true[232] = "31".to_string();
        be_true[232] = "1".to_string(); // 1/31 = 3.23% <= 5%
        let true_dup_tags = format!(
            "cD:i:97\taD:i:66\tbD:i:31\tad:B:S,{}\tbd:B:S,{}\tae:B:S,{}\tbe:B:S,{}",
            ad_true.join(","),
            bd_true.join(","),
            ae_true.join(","),
            be_true.join(",")
        );
        let mut true_dup_sams = wt_bg.clone();
        true_dup_sams.push(mk_single_mutant_read(&true_dup_tags));
        let true_dup_refs: Vec<&str> = true_dup_sams.iter().map(String::as_str).collect();
        let (fa_td, bam_td) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "hs_truedup",
            r248q_ref,
            &true_dup_refs,
        );
        let (_, bam_wt_n) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "hs_wt_n",
            r248q_ref,
            &wt_bg.iter().map(String::as_str).collect::<Vec<_>>(),
        );

        let mut cfg_td = ctdna_hs_cfg.clone();
        cfg_td.reference = fa_td.to_string_lossy().into_owned();
        cfg_td.bam = bam_td.to_string_lossy().into_owned();
        let vcf_td = run_core_vcf(&cfg_td).expect("true duplex VD=1 hotspot VCF");
        assert!(
            vcf_td.contains("##INFO=<ID=HOTSPOT,Number=0,Type=Flag,"),
            "hotspot VCF header must declare ##INFO=<ID=HOTSPOT>"
        );
        let row_td = extract_variants(&vcf_td)
            .into_iter()
            .find(|r| r.starts_with("chr17\t430\t.\tC\tT\t"))
            .unwrap_or_else(|| panic!("expected rescued VD=1 duplex hotspot row in:\n{vcf_td}"));
        assert!(
            row_td.contains("\tPASS\t")
                && row_td.contains(";VD=1;")
                && (row_td.contains(";HOTSPOT;") || row_td.contains("\tHOTSPOT;") || row_td.contains(";HOTSPOT\t")),
            "VD=1 per-base duplex hotspot (ad=66,bd=31,be=1) must PASS with INFO/HOTSPOT (exempting pSTD & Bias), got: {row_td}"
        );

        // Without `--hotspot`, the exact same `VD=1` duplex read is NOT rescued under `--preset ctdna` (`min_reads=3`)!
        let mut cfg_no_hs = cfg_td.clone();
        cfg_no_hs.hotspot = None;
        let vcf_no_hs = run_core_vcf(&cfg_no_hs).expect("no-hotspot VCF");
        assert!(
            !extract_variants(&vcf_no_hs)
                .iter()
                .any(|r| r.starts_with("chr17\t430\t.\tC\tT\t")),
            "without --hotspot, VD=1 must stay below ctdna min_reads=3:\n{vcf_no_hs}"
        );

        // Paired tumor-normal + `--paired-strict` (`P0.05` exemption when `normal_vd == 0`) + Tiled == Untiled!
        let mut cfg_paired_strict = cfg_td.clone();
        cfg_paired_strict.bam = format!("{}|{}", bam_td.display(), bam_wt_n.display());
        cfg_paired_strict.sample = "PF1|B7".to_string();
        cfg_paired_strict.fisher = true;
        cfg_paired_strict.vcf_paired_strict = true;
        let vcf_ps_untiled =
            run_core_vcf(&cfg_paired_strict).expect("paired-strict VD=1 duplex hotspot VCF");
        let row_ps = extract_variants(&vcf_ps_untiled)
            .into_iter()
            .find(|r| r.starts_with("chr17\t430\t.\tC\tT\t"))
            .unwrap_or_else(|| {
                panic!("expected paired-strict VD=1 duplex hotspot row in:\n{vcf_ps_untiled}")
            });
        assert!(
            row_ps.contains("\tPASS\t")
                && row_ps.contains("STATUS=StrongSomatic;")
                && row_ps.contains(";HOTSPOT"),
            "Policy B must exempt --paired-strict P0.05 on hotspot when normal_vd == 0, got: {row_ps}"
        );
        let mut cfg_ps_tiled = cfg_paired_strict;
        cfg_ps_tiled.tile_size = Some(64);
        assert_eq!(
            vcf_ps_untiled,
            run_core_vcf(&cfg_ps_tiled).expect("tiled paired-strict hotspot VCF"),
            "Hotspot Policy B must satisfy Tiled == Untiled across tile_size=64"
        );

        // Case 3 (Falsification — FDA SEQC2 `srr13224675_pten` simplex UMI `aD:i:3, bD:i:0`, `duplex_cnt == 0`):
        // On non-duplex reads, `Policy B` keeps `eff_min_vd = 2`: `VD=1` MUST BE BLOCKED while `VD=2` is rescued!
        let pten_ref = loci
            .refs
            .get("srr13224675_pten")
            .expect("srr13224675_pten ref");
        let pten_sams: Vec<&str> = loci
            .sam_groups
            .get("srr13224675_pten")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let mut pten_mut_1 = pten_sams
            .iter()
            .map(|s| (*s).to_string())
            .collect::<Vec<_>>();
        // Mutate 1 read (`VD=1`) vs 2 reads (`VD=2`) at interior aligned offset `+25` (`local 120`) on `chr10`:
        let target_local = 120usize;
        let ref_base = pten_ref.seq[target_local - 1];
        let alt_base = if ref_base == b'G' { b'A' } else { b'G' };
        let hs_pten_bed = dir.path().join("pten_hs.bed");
        std::fs::write(
            &hs_pten_bed,
            format!("chr10\t{}\t{}\tPTEN_HS\n", target_local - 1, target_local),
        )
        .unwrap();
        let hs_pten_cfg = parse_hotspot_spec(&hs_pten_bed.to_string_lossy())
            .unwrap()
            .unwrap();

        let mut mutated_indices = Vec::new();
        for (i, line) in pten_mut_1.iter().enumerate() {
            let cols: Vec<&str> = line.split('\t').collect();
            let pos1: usize = cols[3].parse().unwrap();
            let local_start = pos1 - (pten_ref.start1 - 1);
            if cols[5].ends_with('M')
                && !cols[5][..cols[5].len() - 1].contains(|c: char| !c.is_ascii_digit())
            {
                let mlen: usize = cols[5][..cols[5].len() - 1].parse().unwrap();
                if local_start + 15 <= target_local && target_local + 15 <= local_start + mlen {
                    mutated_indices.push((i, target_local - local_start));
                    if mutated_indices.len() == 2 {
                        break;
                    }
                }
            }
        }
        assert_eq!(
            mutated_indices.len(),
            2,
            "expected >= 2 spanning simplex reads"
        );
        let apply_mut = |line: &mut String, qpos: usize| {
            let mut cols: Vec<String> = line.split('\t').map(String::from).collect();
            let mut sb = cols[9].as_bytes().to_vec();
            sb[qpos] = alt_base;
            cols[9] = String::from_utf8(sb).unwrap();
            *line = cols.join("\t");
        };
        apply_mut(&mut pten_mut_1[mutated_indices[0].0], mutated_indices[0].1);
        let mut pten_mut_2 = pten_mut_1.clone();
        apply_mut(&mut pten_mut_2[mutated_indices[1].0], mutated_indices[1].1);

        let (fa_p1, bam_p1) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "pten_vd1",
            pten_ref,
            &pten_mut_1.iter().map(String::as_str).collect::<Vec<_>>(),
        );
        let (_, bam_p2) = common::write_v120_shifted_fasta_and_bam(
            dir.path(),
            "pten_vd2",
            pten_ref,
            &pten_mut_2.iter().map(String::as_str).collect::<Vec<_>>(),
        );
        let mk_pten_cfg = |bam: &std::path::Path, pstd_filter: bool| {
            let mut c = Config::from_preset(WorkflowPreset::Ctdna);
            c.reference = fa_p1.to_string_lossy().into_owned();
            c.bam = bam.to_string_lossy().into_owned();
            c.sample = "QGN1".to_string();
            c.sample_explicit = true;
            c.region = Some(format!("chr10:{}-{}", target_local - 20, target_local + 20));
            c.vcf_min_depth = Some(VcfThreshold::new(10));
            c.vcf_pstd_filter = pstd_filter;
            c.hotspot = Some(hs_pten_cfg.clone());
            c
        };
        // With `vcf_pstd_filter = true`, co-starting SPE simplex `VD=2` (`PSTD=0`) still receives `FILTER=pSTD`
        // (proving `Policy B` exempts `pSTD` strictly at `vd == 1 && eff_min_vd == 1`, never at `VD >= 2`).
        let vcf_simplex_vd2_pstd =
            run_core_vcf(&mk_pten_cfg(&bam_p2, true)).expect("simplex VD=2 pSTD VCF");
        assert!(
            extract_variants(&vcf_simplex_vd2_pstd).iter().any(|r| {
                r.starts_with(&format!("chr10\t{target_local}\t"))
                    && r.contains("\tpSTD\t")
                    && r.contains(";VD=2;")
                    && r.contains(";HOTSPOT")
            }),
            "Policy B must NOT exempt pSTD at VD=2 on simplex reads:\n{vcf_simplex_vd2_pstd}"
        );
        // Even with `vcf_pstd_filter = false`, simplex `VD=1` (`duplex_cnt == 0`) is BLOCKED (`eff_min_vd = 2`), while `VD=2` PASSes!
        let vcf_simplex_vd1 = run_core_vcf(&mk_pten_cfg(&bam_p1, false)).expect("simplex VD=1 VCF");
        assert!(
            !extract_variants(&vcf_simplex_vd1)
                .iter()
                .any(|r| r.starts_with(&format!("chr10\t{target_local}\t")) && r.contains("\tPASS\t")),
            "simplex UMI (duplex_cnt==0) VD=1 MUST be blocked by Policy B (eff_min_vd=2):\n{vcf_simplex_vd1}"
        );
        let vcf_simplex_vd2 = run_core_vcf(&mk_pten_cfg(&bam_p2, false)).expect("simplex VD=2 VCF");
        assert!(
            extract_variants(&vcf_simplex_vd2).iter().any(|r| {
                r.starts_with(&format!("chr10\t{target_local}\t"))
                    && r.contains("\tPASS\t")
                    && r.contains(";VD=2;")
                    && r.contains(";HOTSPOT")
            }),
            "simplex UMI VD=2 (below ctdna min_reads=3) MUST be rescued by Policy B (eff_min_vd=2) with INFO/HOTSPOT:\n{vcf_simplex_vd2}"
        );
    }

    /// Real-data provenance:
    /// - Full staged ENA `PRJNA412416` `SRR6109262.tp53_duplex.bam` (`B7` WT matched normal),
    ///   `SRR6109255.tp53_duplex.bam` (`PF1` *TP53* CRISPR-DS duplex), and FDA SEQC2
    ///   `SampleB_QGN1.raw.bam` (`SRR13224695` WT QIAseq SPE) against `GRCh38.d1.vd1.fa` when
    ///   staged under `scratch/g4/`, verifying `.fai` 24-contig `GRCh38` auto-detection, `0` WT
    ///   somatic PASS false positives on `SRR6109262`, *TP53* R248Q & `VD=1` R175H rescue on
    ///   `SRR6109255`, and `0` `VD=1` PASS calls on raw non-duplex `SampleB_QGN1.raw.bam`.
    #[test]
    fn task31_staged_srr6109262_srr6109255_and_sampleb_qgn1_full_bam_hotspot_gate() {
        use std::path::Path;
        use vardictrust_core::config::{OrientationBiasConfig, WorkflowPreset};
        use vardictrust_core::hotspot::parse_hotspot_spec;

        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let grch38_fa = root.join("scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa");
        let b7_bam = root.join("scratch/g4/v120/umi/SRR6109262.tp53_duplex.bam");
        let pf1_bam = root.join("scratch/g4/v120/umi/SRR6109255.tp53_duplex.bam");
        let tp53_bed = root.join("scratch/g4/v120/umi/tp53_duplex.bed");
        let sb_raw_bam = root.join("scratch/g4/v120/umi/SampleB_QGN1.raw.bam");
        let spe_bed = root.join("scratch/g4/v120/umi/qiaseq_spe_grch38.amp8.bed");
        if !(grch38_fa.is_file()
            && b7_bam.is_file()
            && pf1_bam.is_file()
            && tp53_bed.is_file()
            && sb_raw_bam.is_file()
            && spe_bed.is_file())
        {
            return;
        }

        let hs_builtin = parse_hotspot_spec("builtin").unwrap().unwrap();

        // 1. Single-sample `SRR6109262` (`B7` matched normal): `--hotspot=builtin` (`Policy B`) must introduce
        //    ZERO extra PASS false positives (`0` rescued `VD < 3` / `AF < 0.001` calls; `0` `VD=1` PASS calls)
        //    over baseline `--preset ctdna` (while annotating `B7`'s known `VD=8` *TP53* Y220C CHIP clone `chr17:7674947 A>G` with `INFO/HOTSPOT`):
        let mut cfg_b7_base = Config::from_preset(WorkflowPreset::Ctdna);
        cfg_b7_base.reference = grch38_fa.to_string_lossy().into_owned();
        cfg_b7_base.bam = b7_bam.to_string_lossy().into_owned();
        cfg_b7_base.bed = Some(tp53_bed.to_string_lossy().into_owned());
        cfg_b7_base.col_chr = 0;
        cfg_b7_base.col_start = 1;
        cfg_b7_base.col_end = 2;
        cfg_b7_base.col_gene = Some(3);
        cfg_b7_base.sample = "B7".to_string();
        cfg_b7_base.sample_explicit = true;
        cfg_b7_base.orientation_bias = Some(OrientationBiasConfig::default());
        let b7_base_vcf = run_core_vcf(&cfg_b7_base).expect("SRR6109262 baseline run");

        let mut cfg_b7 = cfg_b7_base.clone();
        cfg_b7.hotspot = Some(hs_builtin.clone());
        let b7_vcf = run_core_vcf(&cfg_b7).expect("SRR6109262 hotspot run");

        let pass_loci = |vcf: &str| -> Vec<(String, String, String, String)> {
            extract_variants(vcf)
                .into_iter()
                .filter_map(|r| {
                    let c: Vec<&str> = r.split('\t').collect();
                    (c.len() >= 7 && c[6] == "PASS").then(|| {
                        (
                            c[0].to_string(),
                            c[1].to_string(),
                            c[3].to_string(),
                            c[4].to_string(),
                        )
                    })
                })
                .collect()
        };
        assert_eq!(
            pass_loci(&b7_vcf),
            pass_loci(&b7_base_vcf),
            "SRR6109262 WT normal must introduce 0 extra PASS false positives under --hotspot=builtin Policy B"
        );
        assert!(
            !extract_variants(&b7_vcf)
                .iter()
                .any(|r| r.contains("\tPASS\t") && (r.contains(";VD=1;") || r.contains(";VD=2;"))),
            "SRR6109262 WT normal must have 0 VD<=2 PASS calls under Policy B"
        );

        // 2. Paired `SRR6109255 | SRR6109262` (`PF1|B7` with `--preset ctdna --hotspot=builtin --orientation-bias --fisher`):
        //    Preserves *TP53* R248Q (`chr17:7674220 C>T`) & `chr17:7674109 G>A` AND rescues `VD=1` *TP53* R175H (`chr17:7675088 C>T`)!
        let mut cfg_pf1_pair = cfg_b7.clone();
        cfg_pf1_pair.bam = format!("{}|{}", pf1_bam.display(), b7_bam.display());
        cfg_pf1_pair.sample = "PF1|B7".to_string();
        cfg_pf1_pair.fisher = true;
        let pf1_vcf = run_core_vcf(&cfg_pf1_pair).expect("SRR6109255|SRR6109262 run");
        let pf1_rows = extract_variants(&pf1_vcf);
        assert!(
            pf1_rows.iter().any(|r| {
                r.starts_with("chr17\t7674109\t.\tG\tA\t")
                    && r.contains("\tPASS\t")
                    && (r.contains("STATUS=StrongSomatic;") || r.contains("STATUS=LikelySomatic;"))
            }) && pf1_rows.iter().any(|r| {
                r.starts_with("chr17\t7674957\t.\tG\tA\t")
                    && r.contains("\tPASS\t")
                    && r.contains("STATUS=StrongSomatic;")
                    && r.contains(";HOTSPOT")
            }),
            "SRR6109255 must preserve PASS somatic chr17:7674109 G>A and HOTSPOT chr17:7674957 G>A:\n{pf1_vcf}"
        );
        assert!(
            pf1_rows.iter().any(|r| {
                r.starts_with("chr17\t7675088\t.\tC\tT\t")
                    && r.contains("\tPASS\t")
                    && r.contains("STATUS=StrongSomatic;")
                    && r.contains(";VD=1;AF=0.0005;")
                    && r.contains(";HOTSPOT")
            }),
            "SRR6109255 must rescue VD=1 duplex *TP53* R175H (chr17:7675088 C>T) with PASS + INFO/HOTSPOT:\n{pf1_vcf}"
        );

        // 3. `SampleB_QGN1.raw.bam` (non-duplex WT control): `0` `VD=1` PASS calls even with `--hotspot=builtin`!
        let mut cfg_sb = Config::from_preset(WorkflowPreset::Ctdna);
        cfg_sb.reference = grch38_fa.to_string_lossy().into_owned();
        cfg_sb.bam = sb_raw_bam.to_string_lossy().into_owned();
        cfg_sb.bed = Some(spe_bed.to_string_lossy().into_owned());
        cfg_sb.col_chr = 0;
        cfg_sb.col_start = 1;
        cfg_sb.col_end = 2;
        cfg_sb.col_gene = Some(3);
        cfg_sb.col_seg_start = 6;
        cfg_sb.col_seg_end = 7;
        cfg_sb.amplicon = Some("10:0.95".to_string());
        cfg_sb.amplicon_single_primer = true;
        cfg_sb.sample = "SampleB_QGN1".to_string();
        cfg_sb.sample_explicit = true;
        cfg_sb.hotspot = Some(hs_builtin);
        let sb_vcf = run_core_vcf(&cfg_sb).expect("SampleB_QGN1.raw run");
        let sb_vd1_pass: Vec<String> = extract_variants(&sb_vcf)
            .into_iter()
            .filter(|r| r.contains("\tPASS\t") && r.contains(";VD=1;"))
            .collect();
        assert!(
            sb_vd1_pass.is_empty(),
            "SampleB_QGN1.raw.bam (duplex_cnt==0) must have 0 VD=1 PASS calls under Policy B, got: {sb_vd1_pass:?}"
        );
    }

    /// Real-data provenance:
    /// - Git-tracked `VarDictJava` `Colo829-18_S3-sort.bam` / `Colo829-19_S4-sort.bam` (`hg19.fa`
    ///   `chr1:755917-756517`) and FDA SEQC2 `FFX_IL_T_24h_1` / `FFX_IL_N_24h_2` verbatim alignments
    ///   (`seqc2_ffpe_6983641` & `seqc2_som_7081700` in `v120_real_loci.tsv.gz`), verifying:
    ///   1) `Config::from_preset(Wes | Ctdna)` default `Learned { max_fdr: 0.05 }`, `--orientation-bias=off`
    ///      override, and bare `--orientation-bias` `Fixed` `0.10:0.80:0.01` preservation;
    ///   2) `##VarDictRustOrientationPrior=...` header placement immediately after `##VarDictRustPreset=...`
    ///      (or after `##VarDictRustCompat=...` / `##source=...` when `preset.is_none()`);
    ///   3) Pre-emission `;OBP=` and `FILTER=OrientationBias` patching before `Cluster` evaluation and
    ///      `-S` (`vcf_pass_only`) prior/PASS invariance;
    ///   4) Bit-for-bit `Tiled == Untiled` (`tile_size = Some(200)` vs `Some(MAX_TILE_SIZE)`) and
    ///      `Spill == Unspilled` (`max_mem_records = 2` vs unspilled) identity in single & paired modes;
    ///   5) Default `--compat=vardictjava` 100% untouched (`0` diffs).
    #[test]
    fn task32_learned_orientation_bias_preset_header_patch_tiled_and_spill_e2e() {
        use vardictrust_core::config::{
            OrientationBiasConfig, OrientationBiasMode, VcfThreshold, WorkflowPreset,
            COMPAT_VARDICTJAVA_1_8_3,
        };
        use vardictrust_core::{with_test_vcf_max_mem_records, MAX_TILE_SIZE};

        ensure_fastas_converted();
        let droot = data_root();
        let dir = TempDir::new().expect("tempdir");
        let loci = common::v120_real_loci();

        // 1. Preset defaults & overrides (`Wes` & `Ctdna` default to `Learned`; `=off` disables; bare keeps `Fixed`).
        assert_eq!(
            Config::from_preset(WorkflowPreset::Wes).orientation_bias,
            Some(OrientationBiasConfig::learned())
        );
        assert_eq!(
            Config::from_preset(WorkflowPreset::Ctdna).orientation_bias,
            Some(OrientationBiasConfig::learned())
        );
        assert_eq!(
            OrientationBiasConfig::default().mode,
            OrientationBiasMode::Fixed
        );

        let ffpe_ref = loci.refs.get("seqc2_ffpe_6983641").unwrap();
        let ffpe_sams: Vec<&str> = loci
            .sam_groups
            .get("seqc2_ffpe_6983641")
            .unwrap()
            .iter()
            .map(String::as_str)
            .collect();
        let (fa_ffpe, bam_ffpe) =
            common::write_v120_shifted_fasta_and_bam(dir.path(), "t32_ffpe", ffpe_ref, &ffpe_sams);

        // 2. Header placement + pre-emission `;OBP=` & `FILTER=OrientationBias` patching on real SEQC2 24h FFPE reads.
        //    (a) On a single-region (`n = 1`, `VD = 3` after mate-overlap dedup) window, Dirichlet `alpha_bio = 20.0`
        //        shrinks `G>A` `pi_f1` so `;OBP=` is patched from `1` to `0.11691` (`0.05 < OBP < 0.15`), avoiding
        //        single-locus overfitting at default `max_fdr = 0.05` while firing under `learn:0.15`!
        let mut wes_ffpe_n1 = Config::from_preset(WorkflowPreset::Wes);
        wes_ffpe_n1.reference = fa_ffpe.to_string_lossy().into_owned();
        wes_ffpe_n1.bam = bam_ffpe.to_string_lossy().into_owned();
        wes_ffpe_n1.sample = "FFX_IL_T_24h_1".to_string();
        wes_ffpe_n1.sample_explicit = true;
        wes_ffpe_n1.region = Some("chr12:50-420".to_string());
        wes_ffpe_n1.vcf_min_vd = Some(VcfThreshold::new(2));
        wes_ffpe_n1.vcf_af = Some(VcfThreshold::new(0.01));
        wes_ffpe_n1.threads = 1;

        let vcf_wes_n1 = run_core_vcf(&wes_ffpe_n1).expect("wes n1 ffpe");
        let row_n1 = extract_variants(&vcf_wes_n1)
            .into_iter()
            .find(|r| r.starts_with("chr12\t292\t.\tG\tA\t"))
            .expect("chr12:292 G>A in n=1 run");
        let obp_n1: f64 = row_n1
            .split('\t')
            .nth(7)
            .unwrap_or("")
            .split(';')
            .find_map(|kv| kv.strip_prefix("OBP="))
            .and_then(|v| v.parse().ok())
            .expect("patched numeric OBP on n=1");
        assert!(
            (0.05..0.15).contains(&obp_n1) && row_n1.split('\t').nth(6) == Some("PASS"),
            "Dirichlet alpha_bio=20 must shrink n=1 VD=3 locus to 0.05..0.15 (got OBP={obp_n1}): {row_n1}"
        );

        let mut wes_ffpe = wes_ffpe_n1.clone();
        wes_ffpe.orientation_bias = Some(OrientationBiasConfig::learned_with_fdr(0.15));
        let vcf_wes_learn = run_core_vcf(&wes_ffpe).expect("wes learned:0.15 ffpe");
        let hdr_wes: Vec<&str> = vcf_wes_learn
            .lines()
            .filter(|l| l.starts_with('#'))
            .collect();
        assert_eq!(hdr_wes.get(2), Some(&"##VarDictRustCompat=off"));
        assert_eq!(hdr_wes.get(3), Some(&"##VarDictRustPreset=wes"));
        assert!(
            hdr_wes.get(4).is_some_and(|l| {
                l.starts_with("##VarDictRustOrientationPrior=model=NetAsym12;iters=8;n=")
                    && !l.contains(";G>A=0.0000:0.0000;")
            }),
            "expected ##VarDictRustOrientationPrior immediately after ##VarDictRustPreset=wes with non-zero G>A prior, got: {:?}",
            hdr_wes.get(..6)
        );
        let row_ga = extract_variants(&vcf_wes_learn)
            .into_iter()
            .find(|r| r.starts_with("chr12\t292\t.\tG\tA\t"))
            .unwrap_or_else(|| panic!("missing chr12:292 G>A in:\n{vcf_wes_learn}"));
        assert!(
            row_ga
                .split('\t')
                .nth(6)
                .unwrap_or("")
                .split(';')
                .any(|f| f == "OrientationBias"),
            "Learned NetAsym EM must patch FILTER=OrientationBias onto SEQC2 24h FFPE G>A artifact: {row_ga}"
        );
        let obp_patched: f64 = row_ga
            .split('\t')
            .nth(7)
            .unwrap_or("")
            .split(';')
            .find_map(|kv| kv.strip_prefix("OBP="))
            .and_then(|v| v.parse().ok())
            .expect("patched numeric INFO/OBP");
        assert!(
            obp_patched < 0.15,
            "Learned NetAsym EM must patch posterior OBP < 0.15 before emission, got {obp_patched} in {row_ga}"
        );

        // `-S` (`vcf_pass_only = true`) must train the exact same prior and emit identical PASS rows.
        let mut wes_pass_only = wes_ffpe.clone();
        wes_pass_only.vcf_pass_only = true;
        let vcf_wes_pass_only = run_core_vcf(&wes_pass_only).expect("wes pass_only");
        assert_eq!(
            vcf_wes_pass_only
                .lines()
                .find(|l| l.starts_with("##VarDictRustOrientationPrior=")),
            hdr_wes.get(4).copied(),
            "-S (vcf_pass_only) must train identical ##VarDictRustOrientationPrior="
        );
        let expected_pass_rows: Vec<String> = extract_variants(&vcf_wes_learn)
            .into_iter()
            .filter(|r| r.split('\t').nth(6) == Some("PASS"))
            .collect();
        assert_eq!(extract_variants(&vcf_wes_pass_only), expected_pass_rows);

        // `preset.is_none()` header order (`##VarDictRustCompat=off` -> `##VarDictRustOrientationPrior=...`)
        let mut no_preset_learn = wes_ffpe.clone();
        no_preset_learn.preset = None;
        let vcf_no_preset = run_core_vcf(&no_preset_learn).expect("no-preset learned");
        let hdr_np: Vec<&str> = vcf_no_preset
            .lines()
            .filter(|l| l.starts_with('#'))
            .collect();
        assert_eq!(hdr_np.get(2), Some(&"##VarDictRustCompat=off"));
        assert!(hdr_np
            .get(3)
            .is_some_and(|l| l.starts_with("##VarDictRustOrientationPrior=model=NetAsym12;")));

        // `--orientation-bias=off` override suppresses all orientation headers and fields on `--preset wes`.
        let mut wes_off = wes_ffpe.clone();
        wes_off.orientation_bias = Some(OrientationBiasConfig::off());
        wes_off.validate_vcf_thresholds().expect("validate off");
        assert!(wes_off.orientation_bias.is_none());
        let vcf_wes_off = run_core_vcf(&wes_off).expect("wes ob=off");
        assert!(
            !vcf_wes_off.contains("VarDictRustOrientationPrior")
                && !vcf_wes_off.contains("OrientationBias")
                && !vcf_wes_off.contains(";OBP="),
            "--orientation-bias=off must disable learned orientation bias on --preset wes:\n{vcf_wes_off}"
        );

        // 3. `Tiled == Untiled` & `Spill == Unspilled` (`max_mem_records = 2`) bit-for-bit identity
        //    on real git-tracked COLO829 single-sample & paired somatic BAMs + default parity `0` diffs.
        let hg19_fa = droot.join("VarDictJava/testdata/fastas/hg19.fa");
        let vj_bams =
            droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
        let colo_t = vj_bams.join("Colo829-18_S3-sort.bam");
        let colo_n = vj_bams.join("Colo829-19_S4-sort.bam");

        let mut single_untiled = Config::from_preset(WorkflowPreset::Wes);
        single_untiled.reference = hg19_fa.to_string_lossy().into_owned();
        single_untiled.bam = colo_t.to_string_lossy().into_owned();
        single_untiled.sample = "COLO829_T".to_string();
        single_untiled.sample_explicit = true;
        single_untiled.region = Some("chr1:755917-756517".to_string());
        single_untiled.vcf_min_depth = Some(VcfThreshold::new(3));
        single_untiled.vcf_min_vd = Some(VcfThreshold::new(2));
        single_untiled.tile_size = Some(MAX_TILE_SIZE);
        single_untiled.threads = 2;

        let mut single_tiled = single_untiled.clone();
        single_tiled.tile_size = Some(200);

        let single_vcf_untiled = run_core_vcf(&single_untiled).expect("single untiled");
        let single_vcf_tiled = run_core_vcf(&single_tiled).expect("single tiled");
        let single_vcf_spilled = with_test_vcf_max_mem_records(2, || {
            run_core_vcf(&single_untiled).expect("single spilled max_mem_records=2")
        });
        assert!(
            extract_variants(&single_vcf_untiled).len() >= 3,
            "expected >= 3 COLO829 variants to force disk spill + trailing in-memory merge at max_mem_records=2"
        );
        assert_eq!(
            single_vcf_tiled, single_vcf_untiled,
            "Single-sample Learned OrientationBias violated Tiled == Untiled"
        );
        assert_eq!(
            single_vcf_spilled, single_vcf_untiled,
            "Single-sample Learned OrientationBias violated Spill == Unspilled (max_mem_records=2)"
        );

        let mut paired_untiled = single_untiled.clone();
        paired_untiled.bam = format!("{}|{}", colo_t.display(), colo_n.display());
        paired_untiled.sample = "COLO829_T|COLO829_N".to_string();
        paired_untiled.fisher = true;

        let mut paired_tiled = paired_untiled.clone();
        paired_tiled.tile_size = Some(200);

        let paired_vcf_untiled = run_core_vcf(&paired_untiled).expect("paired untiled");
        let paired_vcf_tiled = run_core_vcf(&paired_tiled).expect("paired tiled");
        let paired_vcf_spilled = with_test_vcf_max_mem_records(2, || {
            run_core_vcf(&paired_untiled).expect("paired spilled max_mem_records=2")
        });
        assert!(extract_variants(&paired_vcf_untiled).len() >= 3);
        assert_eq!(
            paired_vcf_tiled, paired_vcf_untiled,
            "Paired somatic Learned OrientationBias violated Tiled == Untiled"
        );
        assert_eq!(
            paired_vcf_spilled, paired_vcf_untiled,
            "Paired somatic Learned OrientationBias violated Spill == Unspilled (max_mem_records=2)"
        );

        // Default `--compat=vardictjava` untouched (`0` orientation headers or tags).
        let parity_cfg = Config {
            reference: hg19_fa.to_string_lossy().into_owned(),
            bam: format!("{}|{}", colo_t.display(), colo_n.display()),
            sample: "COLO829_T|COLO829_N".to_string(),
            sample_explicit: true,
            region: Some("chr1:755917-756517".to_string()),
            compat: COMPAT_VARDICTJAVA_1_8_3,
            threads: 1,
            ..Config::default()
        };
        let parity_vcf = run_core_vcf(&parity_cfg).expect("parity vcf");
        assert!(
            !parity_vcf.contains("##VarDictRust")
                && !parity_vcf.contains("OrientationBias")
                && !parity_vcf.contains(";OBP="),
            "default --compat=vardictjava must remain 100% untouched"
        );
    }

    /// Real-data provenance:
    /// - Full staged multi-sample cohorts under `scratch/g4/`:
    ///   1) FDA SEQC2 `HCC1395 | HCC1395BL` (`0h` fresh-frozen WES on `slices.bed` $\cap$ `eval.bed`
    ///      against orthogonal `scratch/g4/seqc2/truth/truth.vcf.gz`): `0` truth somatic TPs lost
    ///      (preserving skewed true somatic `chr17:82107530 C>A`), while cutting 8-oxoG FPs;
    ///   2) FDA SEQC2 `FFX` formalin-fixation timecourse (`2h`, `6h`, `24h` vs `0h`) + `SampleB_FFPE_ILM_24h`:
    ///      `0` truth somatic TPs lost across all 4 timepoints, elevated `C>T`/`G>A` deamination priors
    ///      relative to `0h`, `> 2x` `24h` FFPE somatic FP removal vs static `0.10:0.80:0.01`, and
    ///      `SampleB_FFPE_24h` `chr17:41941262` flagged `OrientationBias`;
    ///   3) `COLO829` melanoma UV `SBS7` `C>T` control (`colo829_s1a/s1b/s1c`): `0` somatic PASS SNVs lost;
    ///   4) `Spill == Unspilled` (`max_mem_records = 2`) bit-for-bit identity on `FFX_24h`.
    #[test]
    fn task32_staged_seqc2_hcc1395_ffx_timecourse_sampleb_and_colo829_falsification_gate() {
        use flate2::read::GzDecoder;
        use std::collections::{BTreeMap, HashSet};
        use std::fs::File;
        use std::io::{BufRead, BufReader};
        use std::path::Path;
        use vardictrust_core::config::{OrientationBiasConfig, VcfThreshold, WorkflowPreset};
        use vardictrust_core::with_test_vcf_max_mem_records;

        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let grch38_fa = root.join("scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa");
        let grch37_fa = root.join("scratch/g4/ref/grch37/human_g1k_v37.fasta");
        let hcc_t = root.join("scratch/g4/seqc2/HCC1395.bam");
        let hcc_n = root.join("scratch/g4/seqc2/HCC1395BL.bam");
        let seqc2_slices = root.join("scratch/g4/seqc2/slices.bed");
        let seqc2_exome = root.join("scratch/g4/seqc2/exome.engine.bed");
        let ffpe_eval = root.join("scratch/g4/v120/ffpe/eval.bed");
        let truth_gz = root.join("scratch/g4/seqc2/truth/truth.vcf.gz");
        let ffx_2h_t = root.join("scratch/g4/v120/ffpe/FFX_IL_T_2h_1.slice.bam");
        let ffx_2h_n = root.join("scratch/g4/v120/ffpe/FFX_IL_N_2h_2.slice.bam");
        let ffx_6h_t = root.join("scratch/g4/v120/ffpe/FFX_IL_T_6h_1.slice.bam");
        let ffx_6h_n = root.join("scratch/g4/v120/ffpe/FFX_IL_N_6h_2.slice.bam");
        let ffx_24h_t = root.join("scratch/g4/v120/ffpe/FFX_IL_T_24h_1.slice.bam");
        let ffx_24h_n = root.join("scratch/g4/v120/ffpe/FFX_IL_N_24h_2.slice.bam");
        let sampleb_ffpe = root.join("scratch/g4/v120/ffpe/SampleB_FFPE_ILM_24h.bam");
        let sampleb_bed = root.join("scratch/g4/wave4/beds/ilm_twoprimer_grch38.amp8.bed");
        let colo_bed = root.join("harness/slices/multimodal/colo829.bed");
        let colo_s1a_t = root.join("scratch/g4/multimodal/colo829_s1a_tumor.bam");
        let colo_s1a_n = root.join("scratch/g4/multimodal/colo829_s1a_normal.bam");
        let colo_s1b_t = root.join("scratch/g4/multimodal/colo829_s1b_tumor.bam");
        let colo_s1b_n = root.join("scratch/g4/multimodal/colo829_s1b_normal.bam");
        let colo_s1c_t = root.join("scratch/g4/multimodal/colo829_s1c_tumor.bam");
        let colo_s1c_n = root.join("scratch/g4/multimodal/colo829_s1c_normal.bam");

        if !(grch38_fa.is_file()
            && grch37_fa.is_file()
            && hcc_t.is_file()
            && hcc_n.is_file()
            && seqc2_slices.is_file()
            && seqc2_exome.is_file()
            && ffpe_eval.is_file()
            && truth_gz.is_file()
            && ffx_2h_t.is_file()
            && ffx_6h_t.is_file()
            && ffx_24h_t.is_file()
            && sampleb_ffpe.is_file()
            && sampleb_bed.is_file()
            && colo_s1a_t.is_file()
            && colo_s1b_t.is_file()
            && colo_s1c_t.is_file())
        {
            return;
        }

        let dir = TempDir::new().expect("tempdir");
        let run_mt_vcf = |cfg: &Config| -> String {
            let mut c = cfg.clone();
            c.emit_intermediate = false;
            c.apply_pileup_overrides();
            let mut out = Vec::with_capacity(65_536);
            vardictrust_core::run_with_writer(&c, &mut out).expect("run_with_writer");
            String::from_utf8(out).expect("valid utf8 vcf")
        };

        // Compact 7-interval coding sub-windows inside `slices.bed` (`799 kbp` total, 7 BGZF seeks per BAM)
        // covering true somatic `chr17:82107530 C>A`, `chr12:7081700 C>T`, and FFPE `chr12:6983641 G>A`.
        let exome_slice_bed = dir.path().join("seqc2_win7.bed");
        std::fs::write(
            &exome_slice_bed,
            concat!(
                "chr11\t6400000\t6459439\tslice_1\n",
                "chr12\t6960000\t7100000\tslice_2\n",
                "chr17\t74820000\t74910000\tslice_3\n",
                "chr17\t82050000\t82160000\tslice_4\n",
                "chr22\t50250000\t50350000\tslice_5\n",
                "chr7\t150900000\t151050000\tslice_6\n",
                "chr9\t137100000\t137250000\tslice_7\n",
            ),
        )
        .unwrap();

        // Load SEQC2 high-confidence intervals (`ffpe/eval.bed`) and orthogonal truth SNVs/indels.
        let mut hc_intervals: BTreeMap<String, Vec<(i32, i32)>> = BTreeMap::new();
        for ln in std::fs::read_to_string(&ffpe_eval).unwrap().lines() {
            let trimmed = ln.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            let s: i32 = cols[1].parse().unwrap();
            let e: i32 = cols[2].parse().unwrap();
            hc_intervals
                .entry(cols[0].to_string())
                .or_default()
                .push((s, e));
        }
        let in_hc = |chr: &str, pos1: i32| -> bool {
            hc_intervals
                .get(chr)
                .is_some_and(|ivs| ivs.iter().any(|&(s, e)| s < pos1 && pos1 <= e))
        };

        let mut truth_set: HashSet<(String, i32, String, String)> = HashSet::new();
        let tf = File::open(&truth_gz).unwrap();
        for line in BufReader::new(GzDecoder::new(tf))
            .lines()
            .map_while(Result::ok)
        {
            if line.starts_with('#') {
                continue;
            }
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() >= 5 {
                truth_set.insert((
                    c[0].to_string(),
                    c[1].parse().unwrap(),
                    c[3].to_string(),
                    c[4].to_string(),
                ));
            }
        }

        let parse_ct_ga_prior_sum = |vcf: &str| -> f64 {
            let hdr = vcf
                .lines()
                .find(|l| l.starts_with("##VarDictRustOrientationPrior="))
                .expect("missing ##VarDictRustOrientationPrior=");
            let mut sum = 0.0;
            for kv in hdr
                .trim_start_matches("##VarDictRustOrientationPrior=")
                .split(';')
            {
                if let Some(pair) = kv.strip_prefix("C>T=").or_else(|| kv.strip_prefix("G>A=")) {
                    let (a, b) = pair.split_once(':').unwrap();
                    sum += a.parse::<f64>().unwrap() + b.parse::<f64>().unwrap();
                }
            }
            sum
        };

        let eval_somatic_tp_fp = |vcf: &str| -> (usize, usize, usize, usize) {
            let mut base_tp = 0usize;
            let mut lost_tp = 0usize;
            let mut cut_fp = 0usize;
            let mut pass_fp = 0usize;
            for row in extract_variants(vcf) {
                let c: Vec<&str> = row.split('\t').collect();
                let pos: i32 = c[1].parse().unwrap();
                let info = c[7];
                if !(info.contains("STATUS=StrongSomatic;")
                    || info.contains("STATUS=LikelySomatic;"))
                    || !in_hc(c[0], pos)
                {
                    continue;
                }
                let is_tp = truth_set.contains(&(
                    c[0].to_string(),
                    pos,
                    c[3].to_string(),
                    c[4].to_string(),
                ));
                let flt = c[6];
                if flt == "PASS" {
                    if is_tp {
                        base_tp += 1;
                    } else {
                        pass_fp += 1;
                    }
                } else if flt == "OrientationBias" {
                    if is_tp {
                        base_tp += 1;
                        lost_tp += 1;
                    } else {
                        cut_fp += 1;
                    }
                }
            }
            (base_tp, lost_tp, cut_fp, pass_fp)
        };

        let mk_ffx_cfg = |t_bam: &Path, n_bam: &Path, ob: OrientationBiasConfig| -> Config {
            let mut cfg = Config::from_preset(WorkflowPreset::Wes);
            cfg.reference = grch38_fa.to_string_lossy().into_owned();
            cfg.bam = format!("{}|{}", t_bam.display(), n_bam.display());
            cfg.bed = Some(exome_slice_bed.to_string_lossy().into_owned());
            cfg.sample = "SEQC2_T|SEQC2_N".to_string();
            cfg.sample_explicit = true;
            cfg.vcf_min_vd = Some(VcfThreshold::new(3));
            cfg.fisher = true;
            cfg.orientation_bias = Some(ob);
            cfg.threads = 4;
            cfg
        };

        // 1 & 2. SEQC2 `0h` (`HCC1395`), `2h`, `6h`, `24h` timecourse + `SampleB_FFPE_24h`
        let vcf_0h = run_mt_vcf(&mk_ffx_cfg(
            &hcc_t,
            &hcc_n,
            OrientationBiasConfig::learned(),
        ));
        let vcf_2h = run_mt_vcf(&mk_ffx_cfg(
            &ffx_2h_t,
            &ffx_2h_n,
            OrientationBiasConfig::learned(),
        ));
        let vcf_6h = run_mt_vcf(&mk_ffx_cfg(
            &ffx_6h_t,
            &ffx_6h_n,
            OrientationBiasConfig::learned(),
        ));
        let cfg_24h_learn = mk_ffx_cfg(&ffx_24h_t, &ffx_24h_n, OrientationBiasConfig::learned());
        let vcf_24h = run_mt_vcf(&cfg_24h_learn);
        let vcf_24h_fixed = run_mt_vcf(&mk_ffx_cfg(
            &ffx_24h_t,
            &ffx_24h_n,
            OrientationBiasConfig::default(),
        ));

        let (tp_0h, lost_0h, cut_0h, _) = eval_somatic_tp_fp(&vcf_0h);
        let (_, lost_2h, _, _) = eval_somatic_tp_fp(&vcf_2h);
        let (_, lost_6h, cut_6h, _) = eval_somatic_tp_fp(&vcf_6h);
        let (_, lost_24h, cut_24h, _) = eval_somatic_tp_fp(&vcf_24h);
        let (_, _, cut_24h_fixed, _) = eval_somatic_tp_fp(&vcf_24h_fixed);

        assert_eq!(
            (lost_0h, lost_2h, lost_6h, lost_24h),
            (0, 0, 0, 0),
            "Learned NetAsym EM must preserve 100% of SEQC2 truth somatic TPs across 0h/2h/6h/24h (0h TPs={tp_0h})"
        );
        assert!(
            vcf_0h
                .lines()
                .any(|l| l.starts_with("chr17\t82107530\t.\tC\tA\t") && l.contains("\tPASS\t")),
            "skewed true somatic chr17:82107530 C>A must remain PASS on 0h HCC1395"
        );
        assert!(
            cut_0h >= 2 && cut_6h >= 3 && cut_24h > cut_24h_fixed * 2,
            "expected strong 8-oxoG/FFPE FP cuts (0h={cut_0h}, 6h={cut_6h}, 24h learned={cut_24h} vs fixed={cut_24h_fixed})"
        );

        let deam_0h = parse_ct_ga_prior_sum(&vcf_0h);
        let deam_2h = parse_ct_ga_prior_sum(&vcf_2h);
        let deam_6h = parse_ct_ga_prior_sum(&vcf_6h);
        let deam_24h = parse_ct_ga_prior_sum(&vcf_24h);
        assert!(
            deam_0h < deam_2h && deam_2h < deam_24h && deam_24h < deam_6h,
            "FFX C>T+G>A deamination prior must adapt upward from 0h ({deam_0h:.4}) across 2h ({deam_2h:.4}), 24h ({deam_24h:.4}), 6h ({deam_6h:.4})"
        );

        // `Spill == Unspilled` (`max_mem_records = 2`) on 7-slice paired `FFX_24h`
        let vcf_24h_spilled = with_test_vcf_max_mem_records(2, || run_mt_vcf(&cfg_24h_learn));
        assert_eq!(
            vcf_24h_spilled, vcf_24h,
            "FFX_24h violated Spill == Unspilled (max_mem_records=2)"
        );

        // `SampleB_FFPE_ILM_24h` (hybrid-capture Oncopanel, `--preset wes`): learns Watson-Crick
        // reciprocal C>T (`F1R2 > 0.25, F2R1 == 0`) & G>A (`F1R2 == 0, F2R1 > 0`) priors (`deam > 0.30`)
        // and filters low-AF orientation artifacts (`chr7:106867821 T>A` at default `max_fdr = 0.05`).
        let _ = &sampleb_bed;
        let sb_win_bed = dir.path().join("sampleb_ffpe_win8.bed");
        std::fs::write(
            &sb_win_bed,
            concat!(
                "chr1\t119910000\t119950000\toncopanel_1\n",
                "chr6\t41900000\t42000000\toncopanel_2\n",
                "chr6\t117300000\t117350000\toncopanel_3\n",
                "chr7\t55100000\t55250000\toncopanel_4\n",
                "chr7\t92800000\t92900000\toncopanel_5\n",
                "chr7\t106800000\t106900000\toncopanel_6\n",
                "chr7\t116700000\t116800000\toncopanel_7\n",
                "chr17\t7660000\t7690000\toncopanel_8\n",
            ),
        )
        .unwrap();
        let mut sb_cfg = Config::from_preset(WorkflowPreset::Wes);
        sb_cfg.reference = grch38_fa.to_string_lossy().into_owned();
        sb_cfg.bam = sampleb_ffpe.to_string_lossy().into_owned();
        sb_cfg.bed = Some(sb_win_bed.to_string_lossy().into_owned());
        sb_cfg.sample = "SampleB_FFPE_24h".to_string();
        sb_cfg.sample_explicit = true;
        sb_cfg.threads = 4;
        let sb_vcf = run_mt_vcf(&sb_cfg);
        let deam_sb = parse_ct_ga_prior_sum(&sb_vcf);
        assert!(
            deam_sb > 0.25 && deam_sb > deam_0h,
            "SampleB_FFPE_24h must learn elevated C>T+G>A FFPE prior > 0.25 (> 0h {deam_0h:.4}), got {deam_sb:.4}"
        );
        let sb_cut_def = extract_variants(&sb_vcf)
            .iter()
            .filter(|r| {
                r.split('\t')
                    .nth(6)
                    .unwrap_or("")
                    .split(';')
                    .any(|f| f == "OrientationBias")
            })
            .count();
        assert!(
            sb_cut_def >= 1,
            "expected >= 1 FFPE orientation artifact filtered on SampleB_FFPE_24h win8 at default max_fdr=0.05, got {sb_cut_def}"
        );

        // 3. `COLO829` UV `SBS7` `C>T` control (`s1a`, `s1b`, `s1c`): `0` somatic PASS calls lost!
        let _ = &colo_bed;
        for (lbl, t_bam, n_bam, reg) in [
            ("s1a", &colo_s1a_t, &colo_s1a_n, "1:10000001-10200000"),
            ("s1b", &colo_s1b_t, &colo_s1b_n, "3:10000001-10200000"),
            ("s1c", &colo_s1c_t, &colo_s1c_n, "20:45000001-45200000"),
        ] {
            let mut colo_cfg = Config::from_preset(WorkflowPreset::Wes);
            colo_cfg.reference = grch37_fa.to_string_lossy().into_owned();
            colo_cfg.bam = format!("{}|{}", t_bam.display(), n_bam.display());
            colo_cfg.region = Some(reg.to_string());
            colo_cfg.sample = format!("COLO829_{lbl}|COLO829BL_{lbl}");
            colo_cfg.sample_explicit = true;
            colo_cfg.fisher = true;
            colo_cfg.threads = 4;
            let colo_vcf = run_mt_vcf(&colo_cfg);
            let colo_lost = extract_variants(&colo_vcf)
                .iter()
                .filter(|r| {
                    let c: Vec<&str> = r.split('\t').collect();
                    (c[7].contains("STATUS=StrongSomatic;")
                        || c[7].contains("STATUS=LikelySomatic;"))
                        && c[6] == "OrientationBias"
                })
                .count();
            assert_eq!(
                colo_lost, 0,
                "COLO829 {lbl} UV SBS7 control must lose 0 somatic calls under Learned NetAsym EM"
            );
        }
    }

    /// Real-data provenance:
    /// - NIST GIAB `NA24631` (`HG003`, `NA24631_sorted.chr1.1000k.bam` `1:1-499702` / `R1000000`
    ///   and `GRCh37.fa.csv` `1,1,508190`) + git-tracked `TumorA.StrongLOH.chr21.bam |
    ///   NormalA.StrongLOH.chr21.bam` (`21:10996701-11186054` on `hg1k.fa`), verifying:
    ///   1) `Switch 50` (`CompatProfile::tile_span_100k`) preserves `tiles_count == 1` under
    ///      `--compat=vardictjava` & `--compat=v1.1` while partitioning `> 100 kbp` regions into
    ///      `100 kbp` tiles (`tiles_count == 5` on `499.7 kbp`, `tiles_count == 2` on `189.4 kbp`)
    ///      under `--compat=v1.2` & `--compat=off` with `0` variant diffs vs `--tile-size 10000000`.
    ///   2) Dynamic `Config::tile_halo_bp()` (`max(500, min(sv_min_len, 32_768) + 500)`) guarantees
    ///      `100 kbp == 10 Mbp` bit-for-bit VCF and `.var` invariance with `0` seam drops on `< -L`
    ///      explicit-sequence deletions and tandem duplications straddling the `100_000 | 100_001`
    ///      tile seam (`99_750..=100_599` / `99_800..=100_649` `850 bp < -L 1000`, and
    ///      `99_750..=104_699` `4,950 bp` / `99_800..=104_649` `4,850 bp < -L 5000`),
    ///      whose 3' breakpoints lie strictly past the legacy `500 bp` static short-read halo,
    ///      plus `>= -L` paired split-read + discordant SVs whose 3' mate windows lie past `halo_end`.
    #[test]
    fn task42_switch50_tile_span_100k_and_dynamic_sv_halo_zero_seam_drops() {
        use crate::vcf_all_alleles_and_compat_off::{
            mk_contig_rec, write_multi_contig_bam, write_multi_contig_fasta,
        };
        use noodles::sam::alignment::record::Flags;
        use vardictrust_core::config::{
            COMPAT_OFF, COMPAT_V1_1, COMPAT_V1_2, COMPAT_VARDICTJAVA_1_8_3,
        };

        ensure_fastas_converted();
        let dir = TempDir::new().expect("tempdir");

        // 1. `< -L` seam-straddling explicit-sequence SVs across `100_000 | 100_001` on unmodified
        //    human `GRCh37` `chr1:1-120000` (`GRCh37.fa.csv` `1,1,508190`) + real `NA24631` quality profile:
        let csv_path = data_root().join("VarDictJava/testdata/fastas/GRCh37.fa.csv");
        let csv_txt = fs::read_to_string(&csv_path).expect("read GRCh37.fa.csv");
        let chr1_full = csv_txt
            .lines()
            .find_map(|ln| ln.strip_prefix("1,1,508190,"))
            .expect("GRCh37.fa.csv 1,1,508190 row");
        let ref_120k = &chr1_full.as_bytes()[..120_000];
        let fa_120k = write_multi_contig_fasta(dir.path(), "sw50_seam", &[("1", ref_120k)]);

        let na_bam = data_root().join(
            "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24631_sorted.chr1.1000k.bam",
        );
        let real_qual_100 = {
            let qrecs = vardictrust_core::bam::query_region(
                &na_bam,
                "1",
                vardictrust_core::types::Pos0(120_899),
                vardictrust_core::types::Pos0(121_200),
                &Config::default(),
            )
            .expect("query NA24631");
            let q = qrecs
                .into_iter()
                .find_map(|r| {
                    (r.quality_scores.len() >= 100).then(|| r.quality_scores[..100].to_vec())
                })
                .expect("100-bp real NA24631 quality vector");
            assert_eq!(q.len(), 100);
            q
        };

        for (sv_min_len, del_start, del_end, dup_start, dup_end) in [
            (
                1_000u32,
                99_750usize,
                100_599usize,
                99_800usize,
                100_649usize,
            ),
            (
                5_000u32,
                99_750usize,
                104_699usize,
                99_800usize,
                104_649usize,
            ),
        ] {
            // Non-vacuity: 3' breakpoints (`100_599`/`100_649` and `104_699`/`104_649`) lie strictly beyond
            // the static `500 bp` short-read halo (`100_500`) of Tile 0 `[1, 100_000]`.
            assert!(del_start <= 100_000 && del_end > 100_500);
            assert!(dup_start <= 100_000 && dup_end > 100_500);

            let mut recs: Vec<RecordBuf> = Vec::new();
            // Wild-type real-template coverage across both breakpoints:
            for anchor in [del_start - 40, dup_start - 40, del_end - 20, dup_end - 20] {
                for k in 0..8usize {
                    let s1 = anchor + k * 4;
                    let flags = if k % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    };
                    recs.push(mk_contig_rec(
                        &format!("wt_{anchor}_{k}"),
                        0,
                        flags,
                        s1,
                        &[(100, Kind::Match)],
                        ref_120k[s1 - 1..s1 - 1 + 100].to_vec(),
                        real_qual_100.clone(),
                        None,
                    ));
                }
            }

            // `< -L` deletion split-reads (`3'`-clipped at `del_start`, balanced strands, matching `del_end + 1` past seam):
            for k in 0..8usize {
                let s5 = del_start - 65 + k;
                let m5 = del_start - s5;
                let sc3 = 100 - m5;
                let mut seq5 = ref_120k[s5 - 1..del_start - 1].to_vec();
                seq5.extend_from_slice(&ref_120k[del_end..del_end + sc3]);
                let flags = if k % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                recs.push(mk_contig_rec(
                    &format!("del5_{sv_min_len}_{k}"),
                    0,
                    flags,
                    s5,
                    &[(m5, Kind::Match), (sc3, Kind::SoftClip)],
                    seq5,
                    real_qual_100.clone(),
                    None,
                ));
            }

            // `< -L` tandem duplication split-reads (`3'` clip at `dup_end` wrapping back to `dup_start`,
            // and `5'` clip at `dup_start` wrapping from `dup_end`):
            for k in 0..6usize {
                let s_end = dup_end - 64 + k;
                let m_end = dup_end - s_end + 1;
                let sc_wrap = 100 - m_end;
                let mut seq_end = ref_120k[s_end - 1..dup_end].to_vec();
                seq_end.extend_from_slice(&ref_120k[dup_start - 1..dup_start - 1 + sc_wrap]);
                recs.push(mk_contig_rec(
                    &format!("dup3_{sv_min_len}_{k}"),
                    0,
                    Flags::empty(),
                    s_end,
                    &[(m_end, Kind::Match), (sc_wrap, Kind::SoftClip)],
                    seq_end,
                    real_qual_100.clone(),
                    None,
                ));

                let sc_pre = 35 - k;
                let m_beg = 100 - sc_pre;
                let mut seq_beg = ref_120k[dup_end - sc_pre..dup_end].to_vec();
                seq_beg.extend_from_slice(&ref_120k[dup_start - 1..dup_start - 1 + m_beg]);
                recs.push(mk_contig_rec(
                    &format!("dup5_{sv_min_len}_{k}"),
                    0,
                    Flags::REVERSE_COMPLEMENTED,
                    dup_start,
                    &[(sc_pre, Kind::SoftClip), (m_beg, Kind::Match)],
                    seq_beg,
                    real_qual_100.clone(),
                    None,
                ));
            }

            recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            let bam_seam = dir.path().join(format!("sw50_seam_{sv_min_len}.bam"));
            write_multi_contig_bam(&bam_seam, &[("1", ref_120k.len())], recs)
                .expect("write seam bam");

            for prof in [COMPAT_V1_2, COMPAT_OFF] {
                let stats_auto = dir
                    .path()
                    .join(format!("stats_auto_{sv_min_len}_{}.json", prof.target));
                let vcf_auto_path = dir
                    .path()
                    .join(format!("auto_{sv_min_len}_{}.vcf", prof.target));
                let base_cfg = Config {
                    reference: fa_120k.to_string_lossy().into_owned(),
                    bam: bam_seam.to_string_lossy().into_owned(),
                    sample: "SW50_SEAM".to_string(),
                    sample_explicit: true,
                    region: Some("1:1-120000".to_string()),
                    sv_min_len,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    threads: 2,
                    compat: prof,
                    output_path: Some(vcf_auto_path.to_string_lossy().into_owned()),
                    stats_json_path: Some(stats_auto.to_string_lossy().into_owned()),
                    ..Config::default()
                };
                assert_eq!(base_cfg.tile_halo_bp(), sv_min_len + 500);

                vardictrust_core::run(&base_cfg).expect("100k tiled VCF run");
                let vcf_100k = fs::read_to_string(&vcf_auto_path).expect("read 100k VCF");
                let stats_txt = fs::read_to_string(&stats_auto).expect("read stats json");
                assert!(
                    stats_txt.contains("\"tiles_count\": 2"),
                    "120 kbp region under {} must split into 2 100 kbp tiles, got:\n{stats_txt}",
                    prof.target
                );

                let mut untiled_10m = base_cfg.clone();
                untiled_10m.tile_size = Some(10_000_000);
                untiled_10m.output_path = None;
                untiled_10m.stats_json_path = None;
                let vcf_10m = run_core_vcf(&untiled_10m).expect("10M untiled VCF");
                assert_eq!(
                    vcf_100k, vcf_10m,
                    "Switch 50 100 kbp tiled VCF must equal 10 Mbp untiled VCF with 0 seam drops (sv_min_len={sv_min_len}, target={})",
                    prof.target
                );

                let var_100k = {
                    let mut c = base_cfg.clone();
                    c.output_path = None;
                    c.stats_json_path = None;
                    run_core_var(&c).expect("100k tiled .var")
                };
                let var_10m = run_core_var(&untiled_10m).expect("10M untiled .var");
                assert_eq!(
                    var_100k, var_10m,
                    "Switch 50 100 kbp tiled .var must equal 10 Mbp untiled .var with 0 seam drops (sv_min_len={sv_min_len})"
                );

                let rows = extract_variants(&vcf_100k);
                let exp_del_len = del_end - del_start + 1;
                let exp_dup_len = dup_end - dup_start + 1;
                assert!(
                    rows.iter().any(|r| {
                        let c: Vec<&str> = r.split('\t').collect();
                        !c[4].contains('<') && c[3].len() == exp_del_len + 1 && c[4].len() == 1
                    }),
                    "expected explicit {exp_del_len}-bp deletion across 100k seam (0 drops), got:\n{vcf_100k}"
                );
                assert!(
                    rows.iter().any(|r| {
                        let c: Vec<&str> = r.split('\t').collect();
                        !c[4].contains('<') && c[3].len() == 1 && c[4].len() == exp_dup_len + 1
                    }),
                    "expected explicit {exp_dup_len}-bp duplication across 100k seam (0 drops), got:\n{vcf_100k}"
                );
            }

            // Prove dynamic `tile_halo_bp()` non-vacuity on `-L 5000` (`del_end = 102_999 > 100_000 + 500 + 1200`):
            // under static `500 bp` halo (`without_switch(49)` + `--tile-size 100000`), both `>3 kbp` SVs drop!
            if sv_min_len == 5_000 {
                let static_halo_cfg = Config {
                    reference: fa_120k.to_string_lossy().into_owned(),
                    bam: bam_seam.to_string_lossy().into_owned(),
                    sample: "SW50_SEAM".to_string(),
                    sample_explicit: true,
                    region: Some("1:1-120000".to_string()),
                    tile_size: Some(100_000),
                    sv_min_len,
                    min_reads: 2,
                    freq: 0.01,
                    af_threshold: 0.01,
                    threads: 2,
                    compat: vardictrust_core::config::CompatProfile::without_switch(49)
                        .expect("loo_50"),
                    ..Config::default()
                };
                assert_eq!(static_halo_cfg.tile_halo_bp(), 500);
                let vcf_static_500 =
                    run_core_vcf(&static_halo_cfg).expect("static 500bp halo 100k run");
                assert!(
                    !extract_variants(&vcf_static_500)
                        .iter()
                        .any(|r| r.contains("TYPE=Deletion")),
                    "non-vacuity: static 500bp halo must drop 4,950bp < -L 5000 DEL past 101,700, got:\n{vcf_static_500}"
                );
            }
        }

        // 1b. Paired split-read + discordant `>= -L 1000` SVs straddling `100_000 | 100_001`
        //     with 3' mate window (`102_450..=102_580`) strictly past `halo_end` (`101_500`) inside
        //     `1:1-200000`: `realign::realign_indels` (`realignlgdel` on Event A `97_500..=102_449`)
        //     MUST propagate `VariationData::piled_split_overhang_spans` into
        //     `sv::find_all_sv_paths_with_sa` so Event B (`99_800..=102_499` `<DEL>` with discordant FR
        //     pairs + 13-bp `< SEED_1` 3' clip) and Event C (`99_550..=102_480` discordant `<DUP>`)
        //     match `10 Mbp` untiled byte-for-byte (`1x` mate depth, zero double-pile):
        {
            let ref_200k = &chr1_full.as_bytes()[..200_000];
            let fa_200k =
                write_multi_contig_fasta(dir.path(), "sw50_sv_handoff", &[("1", ref_200k)]);
            let raw_phred_100: Vec<u8> = real_qual_100
                .iter()
                .map(|&q| q.saturating_sub(33).clamp(25, 40))
                .collect();
            let mut sv_recs: Vec<RecordBuf> = Vec::new();

            // Wild-type spanning coverage across `97_450..=99_880` and `102_400..=102_580`:
            for anchor in [97_460usize, 99_520, 99_760, 102_420, 102_470] {
                for k in 0..6usize {
                    let s1 = anchor + k * 5;
                    let fl = if k % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    };
                    sv_recs.push(mk_contig_rec(
                        &format!("wt_sv_{anchor}_{k}"),
                        0,
                        fl,
                        s1,
                        &[(100, Kind::Match)],
                        ref_200k[s1 - 1..s1 - 1 + 100].to_vec(),
                        raw_phred_100.clone(),
                        None,
                    ));
                }
            }

            // Event A (`97_500..=102_449`, 4,950-bp `<DEL>`):
            // 35-bp 3' soft-clips (`>= SEED_1 = 17`) + 4 discordant FR reads (`SPLITREAD=6;SPANPAIR=4`)
            // handled in `realignlgdel`, triggering `partial_pipeline_split_aware` over `102_350..=102_550`:
            let a_p = 97_500usize;
            let a_bp = 102_450usize;
            for k in 0..6usize {
                let s5 = a_p - 65 + k;
                let m5 = a_p - s5;
                let sc3 = 100 - m5;
                let mut seq_a = ref_200k[s5 - 1..a_p - 1].to_vec();
                seq_a.extend_from_slice(&ref_200k[a_bp - 1..a_bp - 1 + sc3]);
                let fl = if k % 2 == 1 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                sv_recs.push(mk_contig_rec(
                    &format!("ev_a_del_{k}"),
                    0,
                    fl,
                    s5,
                    &[(m5, Kind::Match), (sc3, Kind::SoftClip)],
                    seq_a,
                    raw_phred_100.clone(),
                    None,
                ));
            }
            for k in 0..4usize {
                let a_r1 = a_p - 115 + k * 2;
                let a_r2 = a_bp + 5 + k * 2;
                let a_tlen = (a_r2 + 100 - a_r1) as i32;
                sv_recs.push(mk_contig_rec(
                    &format!("ev_a_fdel_{k}"),
                    0,
                    Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED,
                    a_r1,
                    &[(100, Kind::Match)],
                    ref_200k[a_r1 - 1..a_r1 - 1 + 100].to_vec(),
                    raw_phred_100.clone(),
                    Some((0, a_r2, a_tlen)),
                ));
            }

            // Event B (`99_550..=102_480` discordant `<DEL>`, 8 FR reads in `svfdel` whose 3' mate
            // endpoint `102_470` lies inside `[102_350, 102_550]` already piled by Event A in
            // `realign::realign_indels`, exercising `piled_split_overhang_spans` handoff into `sv.rs`):
            for k in 0..8usize {
                let disc_r1 = 99_550 + k * 2;
                let disc_r2 = 102_470 + k * 2;
                let disc_tlen = (disc_r2 + 100 - disc_r1) as i32;
                sv_recs.push(mk_contig_rec(
                    &format!("ev_b_fdel_{k}"),
                    0,
                    Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED,
                    disc_r1,
                    &[(100, Kind::Match)],
                    ref_200k[disc_r1 - 1..disc_r1 - 1 + 100].to_vec(),
                    raw_phred_100.clone(),
                    Some((0, disc_r2, disc_tlen)),
                ));
            }

            sv_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
            let bam_handoff = dir.path().join("sw50_sv_handoff.bam");
            write_multi_contig_bam(&bam_handoff, &[("1", ref_200k.len())], sv_recs)
                .expect("write sv handoff bam");

            let handoff_100k_cfg = Config {
                reference: fa_200k.to_string_lossy().into_owned(),
                bam: bam_handoff.to_string_lossy().into_owned(),
                sample: "SW50_HANDOFF".to_string(),
                sample_explicit: true,
                region: Some("1:1-200000".to_string()),
                sv_min_len: 1_000,
                min_reads: 2,
                freq: 0.01,
                af_threshold: 0.01,
                threads: 2,
                compat: COMPAT_OFF,
                ..Config::default()
            };
            let mut handoff_10m_cfg = handoff_100k_cfg.clone();
            handoff_10m_cfg.tile_size = Some(10_000_000);

            let vcf_handoff_100k = run_core_vcf(&handoff_100k_cfg).expect("100k sv handoff VCF");
            let vcf_handoff_10m = run_core_vcf(&handoff_10m_cfg).expect("10m sv handoff VCF");
            assert_eq!(
                vcf_handoff_100k, vcf_handoff_10m,
                "paired split+discordant > halo SVs across 100 kbp seam must match 10 Mbp untiled VCF (1x mate pileup)"
            );
            assert!(
                vcf_handoff_100k.contains("SPLITREAD=6;SPANPAIR=4")
                    && vcf_handoff_100k.contains("SPLITREAD=0;SPANPAIR=8"),
                "expected Event A <DEL> (SPLITREAD=6;SPANPAIR=4) and Event B <DEL> (SPLITREAD=0;SPANPAIR=8) across 100 kbp seam, got:\n{vcf_handoff_100k}"
            );
            let var_handoff_100k = run_core_var(&handoff_100k_cfg).expect("100k sv handoff .var");
            let var_handoff_10m = run_core_var(&handoff_10m_cfg).expect("10m sv handoff .var");
            assert_eq!(
                var_handoff_100k, var_handoff_10m,
                "paired split+discordant > halo SVs across 100 kbp seam must match 10 Mbp untiled .var (1x mate pileup)"
            );
        }

        // 2. Git-tracked multi-hundred-kbp real BAMs (`NA24631_sorted.chr1.1000k.bam` `499.7 kbp` &
        //    `TumorA.StrongLOH.chr21.bam|NormalA.StrongLOH.chr21.bam` `189.4 kbp`):
        //    `vardictjava` & `v1.1` keep `tiles_count == 1`, while `v1.2` & `off` tile into `5` / `2`
        //    `100 kbp` tiles and match `--tile-size 10000000` byte-for-byte!
        let b37_fa = data_root().join("VarDictJava/testdata/fastas/GRCh37.fa");
        let hg1k_fa = data_root().join("VarDictJava/testdata/fastas/hg1k.fa");
        let loh_pair = format!(
            "{}|{}",
            data_root()
                .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/TumorA.StrongLOH.chr21.bam")
                .display(),
            data_root()
                .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NormalA.StrongLOH.chr21.bam")
                .display()
        );
        for (tag, rfa, bspec, reg, exp_compat_tiles) in [
            (
                "na24631_500k",
                b37_fa.to_string_lossy().into_owned(),
                na_bam.to_string_lossy().into_owned(),
                "1:1-499702",
                5usize,
            ),
            (
                "strongloh_189k",
                hg1k_fa.to_string_lossy().into_owned(),
                loh_pair,
                "21:10996701-11186054",
                2usize,
            ),
        ] {
            for (lbl, prof, exp_tiles) in [
                ("vj", COMPAT_VARDICTJAVA_1_8_3, 1usize),
                ("v11", COMPAT_V1_1, 1usize),
                ("v12", COMPAT_V1_2, exp_compat_tiles),
                ("off", COMPAT_OFF, exp_compat_tiles),
            ] {
                let st_path = dir.path().join(format!("{tag}_{lbl}.stats.json"));
                let out_path = dir.path().join(format!("{tag}_{lbl}.vcf"));
                let cfg = Config {
                    reference: rfa.clone(),
                    bam: bspec.clone(),
                    sample: if bspec.contains('|') {
                        "TUMOR|NORMAL".to_string()
                    } else {
                        "NA24631".to_string()
                    },
                    sample_explicit: true,
                    region: Some(reg.to_string()),
                    map_qual: bspec.contains('|').then_some(10),
                    min_reads: 2,
                    freq: if bspec.contains('|') { 0.01 } else { 0.001 },
                    af_threshold: if bspec.contains('|') { 0.01 } else { 0.001 },
                    fisher: bspec.contains('|'),
                    threads: 2,
                    compat: prof,
                    output_path: Some(out_path.to_string_lossy().into_owned()),
                    stats_json_path: Some(st_path.to_string_lossy().into_owned()),
                    ..Config::default()
                };
                vardictrust_core::run(&cfg).expect("auto tile run");
                let vcf_auto = fs::read_to_string(&out_path).expect("read auto VCF");
                let st_json = fs::read_to_string(&st_path).expect("stats json");
                assert!(
                    st_json.contains(&format!("\"tiles_count\": {exp_tiles}")),
                    "{tag} ({lbl}) expected tiles_count={exp_tiles}, got:\n{st_json}"
                );
                if exp_tiles > 1 {
                    let mut cfg_10m = cfg;
                    cfg_10m.tile_size = Some(10_000_000);
                    cfg_10m.output_path = None;
                    cfg_10m.stats_json_path = None;
                    let vcf_10m = run_core_vcf(&cfg_10m).expect("10M untiled run");
                    assert_eq!(
                        vcf_auto, vcf_10m,
                        "{tag} ({lbl}) 100 kbp tiled VCF must equal 10 Mbp untiled VCF byte-for-byte"
                    );
                }
            }
        }
    }
}
