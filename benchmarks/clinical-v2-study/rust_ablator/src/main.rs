//! Standalone 57-switch [`CompatProfile`] leave-one-out (`--mode switch-loo`) and
//! Issue #185 6-module pre-VCF soft-filter sweep (`--mode pre-vcf-sweep`) ablator
//! for `benchmarks/clinical-v2-study`.

#![forbid(unsafe_code)]
#![cfg_attr(
    not(test),
    deny(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::unreachable,
        clippy::todo,
        clippy::unimplemented,
        clippy::dbg_macro,
        clippy::indexing_slicing,
    )
)]

use std::collections::BTreeSet;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

use anyhow::{bail, Context, Result};
use clap::{Parser, ValueEnum};
use flate2::read::MultiGzDecoder;
use vardictrust_core::config::{
    resolve_sample_names, CompatProfile, Config, COMPAT_OFF, COMPAT_SWITCH_COUNT,
    COMPAT_VARDICTJAVA_1_8_3,
};

/// Canonical 16-byte Tier-D1 molecular family geometry record (`Gate E` / `HP-10`).
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct TierD1Geometry {
    /// Total UMI consensus family count covering the locus (`UFEC`).
    pub ufec: u32,
    /// Variant-supporting family count (`ALT_N`).
    pub alt_n: u32,
    /// Reference-supporting family count (`REF_N`).
    pub ref_n: u32,
    /// Twice the median family size among `ALT` families (`2 * FMED_ALT`).
    pub fmed_alt_x2: u16,
    /// Twice the median family size among `REF` families (`2 * FMED_REF`).
    pub fmed_ref_x2: u16,
}

const _: () = assert!(core::mem::size_of::<TierD1Geometry>() == 16);

/// Compute `Gate F` molecular-family-calibrated Phred quality (`[0.0, 93.0]`).
#[must_use]
pub fn gate_f_umi_phred_qual(geom: TierD1Geometry, base_phred: f64, background_err: f64) -> f64 {
    if geom.alt_n == 0 || geom.ufec == 0 || !base_phred.is_finite() || base_phred <= 0.0 {
        return 0.0;
    }
    let eff_err = if background_err.is_finite() && background_err > 1e-9 && background_err < 0.5 {
        background_err
    } else {
        1e-4
    };
    let fmed_alt = f64::from(geom.fmed_alt_x2).mul_add(0.5, 0.0).max(1.0);
    let family_bonus = 10.0 * fmed_alt.log10();
    let support_llr = f64::from(geom.alt_n) * (-10.0 * eff_err.log10() - 20.0).max(0.0) * 0.25;
    (base_phred + family_bonus + support_llr).clamp(0.0, 93.0)
}

/// Canonical 6 pre-VCF hard-drop modules audited by Issue #185 (`Gate G`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PreVcfModuleSpec {
    pub bit_index: u8,
    pub mask_bit: u8,
    pub name: &'static str,
    pub source_module: &'static str,
    pub description: &'static str,
}

pub const PRE_VCF_MODULE_COUNT: usize = 6;

pub const PRE_VCF_MODULES: [PreVcfModuleSpec; PRE_VCF_MODULE_COUNT] = [
    PreVcfModuleSpec {
        bit_index: 0,
        mask_bit: 0x01,
        name: "tovars",
        source_module: "crates/vardictrust-core/src/tovars.rs",
        description: "Pre-realignment low-frequency and non-ref doomed pruning",
    },
    PreVcfModuleSpec {
        bit_index: 1,
        mask_bit: 0x02,
        name: "realign",
        source_module: "crates/vardictrust-core/src/realign.rs",
        description: "Local realignment no_passing_reads and soft-clip support pruning",
    },
    PreVcfModuleSpec {
        bit_index: 2,
        mask_bit: 0x04,
        name: "is_good_var",
        source_module: "crates/vardictrust-core/src/variations/mod.rs + postprocess/simple.rs",
        description: "Single-sample is_good_var pre-VCF hard drops",
    },
    PreVcfModuleSpec {
        bit_index: 3,
        mask_bit: 0x08,
        name: "postprocess_amplicon",
        source_module: "crates/vardictrust-core/src/postprocess/amplicon.rs",
        description: "Amplicon post-processing is_good_var and primer-concordance hard drops",
    },
    PreVcfModuleSpec {
        bit_index: 4,
        mask_bit: 0x10,
        name: "postprocess_somatic",
        source_module: "crates/vardictrust-core/src/postprocess/somatic.rs",
        description: "Paired tumor-normal somatic post-processing is_good_var hard drops",
    },
    PreVcfModuleSpec {
        bit_index: 5,
        mask_bit: 0x20,
        name: "vcf_bucketing",
        source_module: "crates/vardictrust-core/src/output/vcf.rs",
        description: "Single-allele per-position VCF bucketing and split-read SV drops",
    },
];

/// Primary operating mode for `rust_ablator`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum AblatorMode {
    /// Leave-one-out / single-switch ablation across the 57 `CompatProfile` switches.
    #[value(name = "switch-loo")]
    SwitchLoo,
    /// Issue #185 6-module pre-VCF gate mask sweep via `vardictrust-gate-g`.
    #[value(name = "pre-vcf-sweep")]
    PreVcfSweep,
}

/// Ablation direction for `--mode switch-loo`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum SwitchDirection {
    /// Disable one switch at a time starting from `COMPAT_OFF` (`without_switch`).
    Loo,
    /// Enable one switch at a time starting from `COMPAT_VARDICTJAVA_1_8_3` (`only_switch`).
    Only,
    /// Run both `without_switch` and `only_switch` passes.
    Both,
}

/// Command-line options for `rust_ablator`.
#[derive(Debug, Parser)]
#[command(
    name = "rust_ablator",
    version,
    about = "Standalone 57-switch CompatProfile LOO and 6-module pre-VCF sweep ablator"
)]
struct Cli {
    /// Ablation mode (`switch-loo` across 57 CompatProfile switches or `pre-vcf-sweep` across 6 pre-VCF modules).
    #[arg(long, value_enum, default_value_t = AblatorMode::SwitchLoo)]
    mode: AblatorMode,

    /// Print JSON inventory of all 57 `CompatProfile` switches and 6 pre-VCF modules, then exit 0.
    #[arg(long)]
    list: bool,

    /// Reference FASTA path (indexed with `.fai`).
    #[arg(short = 'G', long = "reference")]
    reference: Option<PathBuf>,

    /// BAM/CRAM path (`single.bam` or paired `"tumor.bam|normal.bam"`).
    #[arg(short = 'b', long = "bam")]
    bam: Option<String>,

    /// Target BED file path.
    #[arg(long = "bed")]
    bed: Option<PathBuf>,

    /// Optional positional BED file path fallback.
    #[arg(value_name = "BED_POSITIONAL")]
    bed_positional: Option<PathBuf>,

    /// Explicit genomic region (`chr:start-end`).
    #[arg(short = 'R', long = "region")]
    region: Option<String>,

    /// Sample name (`SAMPLE` or `"TUMOR|NORMAL"`).
    #[arg(short = 'N', long = "sample")]
    sample: Option<String>,

    /// Allele-frequency threshold (`-f`).
    #[arg(short = 'f', long = "af-threshold", default_value_t = 0.01)]
    freq: f64,

    /// Minimum variant read count (`-r`).
    #[arg(short = 'r', long = "min-reads", default_value_t = 2)]
    min_reads: u32,

    /// Amplicon distance:overlap parameter (`-a`, e.g. `10:0.95`).
    #[arg(short = 'a', long = "amplicon")]
    amplicon: Option<String>,

    /// Single-primer amplicon extension mode (`-sp` / `--amplicon-single-primer`).
    #[arg(long = "sp", visible_alias = "amplicon-single-primer")]
    amplicon_single_primer: bool,

    /// Emit all alleles passing filters per locus (`--vcf-all-alleles`).
    #[arg(long = "vcf-all-alleles")]
    vcf_all_alleles: bool,

    /// Treat BED start coordinates as 1-based instead of standard 0-based BED (`-z 0`).
    #[arg(long = "one-based-bed")]
    one_based_bed: bool,

    /// Worker thread count per engine invocation (`-th`).
    #[arg(long = "threads", default_value_t = 4)]
    threads: usize,

    /// Output directory for ablation VCFs and TSV/JSON summaries.
    #[arg(long = "out-dir")]
    out_dir: Option<PathBuf>,

    /// Comma-separated switch subset (`all`, 1-based numbers `1..=57`, or switch names).
    #[arg(long = "switches", default_value = "all")]
    switches: String,

    /// Switch ablation direction for `--mode switch-loo`.
    #[arg(long = "direction", value_enum, default_value_t = SwitchDirection::Loo)]
    direction: SwitchDirection,

    /// Path to `vardictrust-gate-g` binary compiled with `--features study-pre-vcf-audit` (used by `--mode pre-vcf-sweep`).
    #[arg(long = "gate-g-bin")]
    gate_g_bin: Option<PathBuf>,

    /// Keep per-run VCF files on disk instead of removing intermediate ablation VCFs after summarizing.
    #[arg(long = "keep-vcfs")]
    keep_vcfs: bool,
}

/// Canonical `(CHROM, POS, REF, ALT)` key for VCF comparison.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct VariantKey {
    chrom: String,
    pos: u64,
    ref_allele: String,
    alt_allele: String,
}

#[derive(Clone, Debug, Default)]
struct ParsedVcfSummary {
    total_records: usize,
    pass_records: usize,
    soft_filtered_records: usize,
    vd_gt_dp_violations: usize,
    non_monotonic_pos_violations: usize,
    pass_keys: BTreeSet<VariantKey>,
    all_keys: BTreeSet<VariantKey>,
}

fn json_escape(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len() + 8);
    for ch in raw.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let code = c as u32;
                out.push_str(&format!("\\u{code:04x}"));
            }
            c => out.push(c),
        }
    }
    out
}

fn parse_info_int(info_field: &str, key: &str) -> Option<i64> {
    for token in info_field.split(';') {
        if let Some((k, v)) = token.split_once('=') {
            if k == key {
                return v.parse::<i64>().ok();
            }
        }
    }
    None
}

fn summarize_vcf_file(path: &Path) -> Result<ParsedVcfSummary> {
    let file = File::open(path)
        .with_context(|| format!("failed opening VCF output at {}", path.display()))?;
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz") || ext.eq_ignore_ascii_case("bgz"));

    let reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };

    let mut summary = ParsedVcfSummary::default();
    let mut last_chrom = String::new();
    let mut last_pos: u64 = 0;

    for line_res in reader.lines() {
        let line =
            line_res.with_context(|| format!("failed reading VCF line in {}", path.display()))?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut cols = line.split('\t');
        let chrom = cols
            .next()
            .with_context(|| format!("missing CHROM in {}", path.display()))?;
        let pos_raw = cols
            .next()
            .with_context(|| format!("missing POS in {}", path.display()))?;
        let _id = cols
            .next()
            .with_context(|| format!("missing ID in {}", path.display()))?;
        let ref_allele = cols
            .next()
            .with_context(|| format!("missing REF in {}", path.display()))?;
        let alt_allele = cols
            .next()
            .with_context(|| format!("missing ALT in {}", path.display()))?;
        let _qual = cols
            .next()
            .with_context(|| format!("missing QUAL in {}", path.display()))?;
        let filter = cols
            .next()
            .with_context(|| format!("missing FILTER in {}", path.display()))?;
        let info = cols
            .next()
            .with_context(|| format!("missing INFO in {}", path.display()))?;

        let pos = pos_raw
            .parse::<u64>()
            .with_context(|| format!("invalid VCF POS '{pos_raw}' in {}", path.display()))?;

        if chrom == last_chrom {
            if pos < last_pos {
                summary.non_monotonic_pos_violations =
                    summary.non_monotonic_pos_violations.saturating_add(1);
            }
        } else {
            last_chrom.clear();
            last_chrom.push_str(chrom);
        }
        last_pos = pos;

        if let (Some(vd), Some(dp)) = (parse_info_int(info, "VD"), parse_info_int(info, "DP")) {
            if vd > dp {
                summary.vd_gt_dp_violations = summary.vd_gt_dp_violations.saturating_add(1);
            }
        }

        let key = VariantKey {
            chrom: chrom.to_string(),
            pos,
            ref_allele: ref_allele.to_string(),
            alt_allele: alt_allele.to_string(),
        };
        summary.total_records = summary.total_records.saturating_add(1);
        summary.all_keys.insert(key.clone());
        if filter == "PASS" || filter == "." {
            summary.pass_records = summary.pass_records.saturating_add(1);
            summary.pass_keys.insert(key);
        } else {
            summary.soft_filtered_records = summary.soft_filtered_records.saturating_add(1);
        }
    }
    Ok(summary)
}

fn print_inventory_json() -> Result<()> {
    let switches = CompatProfile::all_switches();
    let mut buf = String::with_capacity(8192);
    buf.push_str("{\n");
    buf.push_str(&format!("  \"compat_switch_count\": {COMPAT_SWITCH_COUNT},\n"));
    buf.push_str(&format!(
        "  \"pre_vcf_module_count\": {PRE_VCF_MODULE_COUNT},\n"
    ));
    buf.push_str("  \"switches\": [\n");
    for (idx, spec) in switches.iter().enumerate() {
        let one_based = spec.index.saturating_add(1);
        let trailing = if idx.saturating_add(1) < switches.len() {
            ","
        } else {
            ""
        };
        buf.push_str(&format!(
            "    {{\"switch_number\": {one_based}, \"index\": {}, \"name\": \"{}\"}}{trailing}\n",
            spec.index,
            json_escape(spec.name)
        ));
    }
    buf.push_str("  ],\n  \"pre_vcf_modules\": [\n");
    for (idx, m) in PRE_VCF_MODULES.iter().enumerate() {
        let trailing = if idx.saturating_add(1) < PRE_VCF_MODULES.len() {
            ","
        } else {
            ""
        };
        buf.push_str(&format!(
            "    {{\"bit_index\": {}, \"mask_hex\": \"0x{:02X}\", \"name\": \"{}\", \"source_module\": \"{}\", \"description\": \"{}\"}}{trailing}\n",
            m.bit_index,
            m.mask_bit,
            json_escape(m.name),
            json_escape(m.source_module),
            json_escape(m.description)
        ));
    }
    buf.push_str("  ]\n}\n");

    let mut out = io::stdout();
    out.write_all(buf.as_bytes())
        .context("failed writing inventory JSON to stdout")?;
    out.flush().context("failed flushing stdout")?;
    Ok(())
}

fn parse_selected_switch_indices(spec_raw: &str) -> Result<Vec<usize>> {
    let trimmed = spec_raw.trim();
    if trimmed.is_empty() || trimmed.eq_ignore_ascii_case("all") {
        return Ok((0..COMPAT_SWITCH_COUNT).collect());
    }
    let all_specs = CompatProfile::all_switches();
    let mut indices = BTreeSet::new();
    for tok in trimmed.split(',') {
        let item = tok.trim();
        if item.is_empty() {
            continue;
        }
        if let Ok(num_1based) = item.parse::<usize>() {
            if num_1based == 0 || num_1based > COMPAT_SWITCH_COUNT {
                bail!(
                    "switch number {num_1based} out of range; expected 1..={COMPAT_SWITCH_COUNT}"
                );
            }
            indices.insert(num_1based.saturating_sub(1));
        } else {
            let found = all_specs
                .iter()
                .find(|s| s.name.eq_ignore_ascii_case(item))
                .map(|s| s.index);
            match found {
                Some(idx) => {
                    indices.insert(idx);
                }
                None => bail!("unknown CompatProfile switch '{item}'"),
            }
        }
    }
    if indices.is_empty() {
        bail!("--switches resolved to an empty switch set");
    }
    Ok(indices.into_iter().collect())
}

fn build_base_engine_config(cli: &Cli, compat: CompatProfile, output_vcf: &Path) -> Result<Config> {
    let reference = cli
        .reference
        .as_ref()
        .context("-G / --reference <FASTA> is required unless --list is passed")?;
    let bam = cli
        .bam
        .as_ref()
        .context("-b / --bam <BAM> is required unless --list is passed")?;
    let effective_bed = cli.bed.as_ref().or(cli.bed_positional.as_ref());
    if effective_bed.is_none() && cli.region.is_none() {
        bail!("either --bed <BED> (or positional BED) or -R / --region <REGION> is required");
    }

    let explicit_sample = cli.sample.as_deref();
    let sample = resolve_sample_names(bam, explicit_sample, None, cli.region.is_some(), false);
    let mut cfg = Config {
        reference: reference.to_string_lossy().into_owned(),
        bam: bam.clone(),
        freq: cli.freq,
        af_threshold: cli.freq,
        min_reads: cli.min_reads,
        threads: cli.threads.max(1),
        amplicon: cli.amplicon.clone(),
        amplicon_single_primer: cli.amplicon_single_primer,
        vcf_all_alleles: cli.vcf_all_alleles,
        compat,
        output_path: Some(output_vcf.to_string_lossy().into_owned()),
        sample_explicit: explicit_sample.is_some(),
        sample,
        ..Config::default()
    };

    if let Some(ref reg) = cli.region {
        cfg.region = Some(reg.clone());
    } else if let Some(bed_path) = effective_bed {
        cfg.bed = Some(bed_path.to_string_lossy().into_owned());
        cfg.zero_based = !cli.one_based_bed;
        cfg.zero_based_defined = true;
        if cli.amplicon.is_none() {
            cfg.col_chr = 0;
            cfg.col_start = 1;
            cfg.col_end = 2;
            cfg.col_seg_start = 1;
            cfg.col_seg_end = 2;
            cfg.col_gene = Some(3);
            cfg.column_for_chromosome = Some(0);
        }
    }
    Ok(cfg)
}

#[derive(Debug)]
struct SwitchAblationRow {
    direction: &'static str,
    switch_number: usize,
    switch_name: &'static str,
    total_records: usize,
    pass_records: usize,
    pass_added_vs_anchor: usize,
    pass_lost_vs_anchor: usize,
    vd_gt_dp_violations: usize,
}

fn run_switch_loo(cli: &Cli, out_dir: &Path) -> Result<()> {
    fs::create_dir_all(out_dir)
        .with_context(|| format!("failed creating output dir {}", out_dir.display()))?;
    let vcf_dir = out_dir.join("vcfs");
    fs::create_dir_all(&vcf_dir)
        .with_context(|| format!("failed creating VCF dir {}", vcf_dir.display()))?;

    let selected = parse_selected_switch_indices(&cli.switches)?;
    let all_specs = CompatProfile::all_switches();

    let off_vcf = vcf_dir.join("baseline_compat_off.vcf");
    let off_cfg = build_base_engine_config(cli, COMPAT_OFF, &off_vcf)?;
    vardictrust_core::run(&off_cfg).context("baseline COMPAT_OFF engine run failed")?;
    let off_summary = summarize_vcf_file(&off_vcf)?;

    let vdj_vcf = vcf_dir.join("baseline_compat_vardictjava.vcf");
    let vdj_cfg = build_base_engine_config(cli, COMPAT_VARDICTJAVA_1_8_3, &vdj_vcf)?;
    vardictrust_core::run(&vdj_cfg)
        .context("baseline COMPAT_VARDICTJAVA_1_8_3 engine run failed")?;
    let vdj_summary = summarize_vcf_file(&vdj_vcf)?;

    let mut rows: Vec<SwitchAblationRow> = Vec::with_capacity(selected.len().saturating_mul(2));

    if matches!(cli.direction, SwitchDirection::Loo | SwitchDirection::Both) {
        for &idx in &selected {
            let spec = all_specs
                .get(idx)
                .with_context(|| format!("invalid switch index {idx}"))?;
            let profile = CompatProfile::without_switch(idx)
                .with_context(|| format!("without_switch({idx}) returned None"))?;
            let sw_num = idx.saturating_add(1);
            let run_vcf = vcf_dir.join(format!("loo_sw{sw_num:02}_{}.vcf", spec.name));
            let cfg = build_base_engine_config(cli, profile, &run_vcf)?;
            vardictrust_core::run(&cfg)
                .with_context(|| format!("LOO run failed for switch {sw_num} ({})", spec.name))?;
            let parsed = summarize_vcf_file(&run_vcf)?;
            let added = parsed.pass_keys.difference(&off_summary.pass_keys).count();
            let lost = off_summary.pass_keys.difference(&parsed.pass_keys).count();
            rows.push(SwitchAblationRow {
                direction: "loo_from_off",
                switch_number: sw_num,
                switch_name: spec.name,
                total_records: parsed.total_records,
                pass_records: parsed.pass_records,
                pass_added_vs_anchor: added,
                pass_lost_vs_anchor: lost,
                vd_gt_dp_violations: parsed.vd_gt_dp_violations,
            });
            if !cli.keep_vcfs {
                let _ = fs::remove_file(&run_vcf);
            }
        }
    }

    if matches!(cli.direction, SwitchDirection::Only | SwitchDirection::Both) {
        for &idx in &selected {
            let spec = all_specs
                .get(idx)
                .with_context(|| format!("invalid switch index {idx}"))?;
            let profile = CompatProfile::only_switch(idx)
                .with_context(|| format!("only_switch({idx}) returned None"))?;
            let sw_num = idx.saturating_add(1);
            let run_vcf = vcf_dir.join(format!("only_sw{sw_num:02}_{}.vcf", spec.name));
            let cfg = build_base_engine_config(cli, profile, &run_vcf)?;
            vardictrust_core::run(&cfg)
                .with_context(|| format!("ONLY run failed for switch {sw_num} ({})", spec.name))?;
            let parsed = summarize_vcf_file(&run_vcf)?;
            let added = parsed.pass_keys.difference(&vdj_summary.pass_keys).count();
            let lost = vdj_summary.pass_keys.difference(&parsed.pass_keys).count();
            rows.push(SwitchAblationRow {
                direction: "only_from_vardictjava",
                switch_number: sw_num,
                switch_name: spec.name,
                total_records: parsed.total_records,
                pass_records: parsed.pass_records,
                pass_added_vs_anchor: added,
                pass_lost_vs_anchor: lost,
                vd_gt_dp_violations: parsed.vd_gt_dp_violations,
            });
            if !cli.keep_vcfs {
                let _ = fs::remove_file(&run_vcf);
            }
        }
    }

    let tsv_path = out_dir.join("switch_loo_summary.tsv");
    let mut tsv = String::with_capacity(4096);
    tsv.push_str("direction\tswitch_number\tswitch_name\ttotal_records\tpass_records\tpass_added_vs_anchor\tpass_lost_vs_anchor\tvd_gt_dp_violations\n");
    for r in &rows {
        tsv.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.direction,
            r.switch_number,
            r.switch_name,
            r.total_records,
            r.pass_records,
            r.pass_added_vs_anchor,
            r.pass_lost_vs_anchor,
            r.vd_gt_dp_violations
        ));
    }
    fs::write(&tsv_path, tsv.as_bytes())
        .with_context(|| format!("failed writing {}", tsv_path.display()))?;

    let json_path = out_dir.join("switch_loo_summary.json");
    let mut js = String::with_capacity(8192);
    js.push_str("{\n");
    js.push_str("  \"mode\": \"switch-loo\",\n");
    js.push_str(&format!(
        "  \"compat_switch_count\": {COMPAT_SWITCH_COUNT},\n"
    ));
    js.push_str(&format!("  \"evaluated_rows\": {},\n", rows.len()));
    js.push_str(&format!(
        "  \"baseline_compat_off\": {{\"total_records\": {}, \"pass_records\": {}, \"vd_gt_dp_violations\": {}}},\n",
        off_summary.total_records, off_summary.pass_records, off_summary.vd_gt_dp_violations
    ));
    js.push_str(&format!(
        "  \"baseline_compat_vardictjava\": {{\"total_records\": {}, \"pass_records\": {}, \"vd_gt_dp_violations\": {}}},\n",
        vdj_summary.total_records, vdj_summary.pass_records, vdj_summary.vd_gt_dp_violations
    ));
    js.push_str("  \"rows\": [\n");
    for (i, r) in rows.iter().enumerate() {
        let comma = if i.saturating_add(1) < rows.len() {
            ","
        } else {
            ""
        };
        js.push_str(&format!(
            "    {{\"direction\": \"{}\", \"switch_number\": {}, \"switch_name\": \"{}\", \"total_records\": {}, \"pass_records\": {}, \"pass_added_vs_anchor\": {}, \"pass_lost_vs_anchor\": {}, \"vd_gt_dp_violations\": {}}}{comma}\n",
            json_escape(r.direction),
            r.switch_number,
            json_escape(r.switch_name),
            r.total_records,
            r.pass_records,
            r.pass_added_vs_anchor,
            r.pass_lost_vs_anchor,
            r.vd_gt_dp_violations
        ));
    }
    js.push_str("  ]\n}\n");
    fs::write(&json_path, js.as_bytes())
        .with_context(|| format!("failed writing {}", json_path.display()))?;
    Ok(())
}

fn resolve_gate_g_binary(cli: &Cli) -> Result<PathBuf> {
    if let Some(ref p) = cli.gate_g_bin {
        if p.is_file() {
            return Ok(p.clone());
        }
        bail!("--gate-g-bin {} does not exist", p.display());
    }
    if let Ok(exe) = std::env::current_exe() {
        if let Some(dir) = exe.parent() {
            let sibling = dir.join("vardictrust-gate-g");
            if sibling.is_file() {
                return Ok(sibling);
            }
        }
    }
    let default_cache_bin = PathBuf::from(
        "/mnt/media_backups/vardictrust-clinical-v2-study-cache/cargo-target/release/vardictrust-gate-g",
    );
    if default_cache_bin.is_file() {
        return Ok(default_cache_bin);
    }
    bail!(
        "unable to locate vardictrust-gate-g binary; pass --gate-g-bin <PATH> explicitly"
    )
}

fn invoke_gate_g_subprocess(
    cli: &Cli,
    gate_g_bin: &Path,
    mask_arg: Option<&str>,
    out_vcf: &Path,
) -> Result<()> {
    let reference = cli
        .reference
        .as_ref()
        .context("-G / --reference <FASTA> is required for --mode pre-vcf-sweep")?;
    let bam = cli
        .bam
        .as_ref()
        .context("-b / --bam <BAM> is required for --mode pre-vcf-sweep")?;
    let effective_bed = cli.bed.as_ref().or(cli.bed_positional.as_ref());
    if effective_bed.is_none() && cli.region.is_none() {
        bail!("either --bed <BED> (or positional BED) or -R / --region <REGION> is required");
    }

    let sample = resolve_sample_names(
        bam,
        cli.sample.as_deref(),
        None,
        cli.region.is_some(),
        false,
    );

    let mut cmd = Command::new(gate_g_bin);
    cmd.arg("-G")
        .arg(reference)
        .arg("-b")
        .arg(bam)
        .arg("-N")
        .arg(&sample)
        .arg("-f")
        .arg(cli.freq.to_string())
        .arg("-r")
        .arg(cli.min_reads.to_string())
        .arg("-th")
        .arg(cli.threads.max(1).to_string())
        .arg("--compat=off")
        .arg("--output")
        .arg(out_vcf);

    if cli.vcf_all_alleles {
        cmd.arg("--vcf-all-alleles");
    }
    if let Some(ref amp) = cli.amplicon {
        cmd.arg("-a").arg(amp);
    }
    if cli.amplicon_single_primer {
        cmd.arg("-sp");
    }
    if let Some(mask) = mask_arg {
        cmd.arg(format!("--pre-vcf-gate-mask={mask}"));
    }
    if let Some(ref reg) = cli.region {
        cmd.arg("-R").arg(reg);
    } else if let Some(bed_path) = effective_bed {
        if cli.amplicon.is_none() {
            cmd.args(["-c", "1", "-S", "2", "-E", "3", "-g", "4"]);
        }
        if cli.one_based_bed {
            cmd.arg("-z=0");
        } else {
            cmd.arg("-z");
        }
        cmd.arg(bed_path);
    }

    let output = cmd
        .output()
        .with_context(|| format!("failed spawning {}", gate_g_bin.display()))?;
    if !output.status.success() {
        let stderr_txt = String::from_utf8_lossy(&output.stderr);
        bail!(
            "vardictrust-gate-g failed (mask={:?}, status={}): {}",
            mask_arg,
            output.status,
            stderr_txt.trim()
        );
    }
    Ok(())
}

#[derive(Debug)]
struct PreVcfSweepRow {
    label: String,
    mask_hex: String,
    total_records: usize,
    pass_records: usize,
    soft_filtered_records: usize,
    rescued_soft_filter_delta: isize,
    pass_added_vs_unmasked: usize,
    pass_lost_vs_unmasked: usize,
    vd_gt_dp_violations: usize,
    non_monotonic_pos_violations: usize,
    pass_invariant: bool,
}

fn run_pre_vcf_sweep(cli: &Cli, out_dir: &Path) -> Result<()> {
    fs::create_dir_all(out_dir)
        .with_context(|| format!("failed creating output dir {}", out_dir.display()))?;
    let vcf_dir = out_dir.join("vcfs");
    fs::create_dir_all(&vcf_dir)
        .with_context(|| format!("failed creating VCF dir {}", vcf_dir.display()))?;

    let gate_g_bin = resolve_gate_g_binary(cli)?;

    let unmasked_vcf = vcf_dir.join("unmasked_compat_off.vcf");
    invoke_gate_g_subprocess(cli, &gate_g_bin, None, &unmasked_vcf)?;
    let base_summary = summarize_vcf_file(&unmasked_vcf)?;

    let mut sweep_specs: Vec<(String, u8)> = Vec::with_capacity(14);
    sweep_specs.push(("mask_0x00_none".to_string(), 0x00));
    for m in PRE_VCF_MODULES {
        sweep_specs.push((format!("single_{}", m.name), m.mask_bit));
    }
    for m in PRE_VCF_MODULES {
        sweep_specs.push((format!("loo_without_{}", m.name), 0x3F ^ m.mask_bit));
    }
    sweep_specs.push(("all_6_modules".to_string(), 0x3F));

    let mut rows: Vec<PreVcfSweepRow> = Vec::with_capacity(sweep_specs.len());
    let mut recommended_mask_bits: u8 = 0;

    for (label, mask_bits) in sweep_specs {
        let mask_hex = format!("0x{mask_bits:02X}");
        let run_vcf = vcf_dir.join(format!("sweep_{label}_{mask_hex}.vcf"));
        invoke_gate_g_subprocess(cli, &gate_g_bin, Some(&mask_hex), &run_vcf)?;
        let parsed = summarize_vcf_file(&run_vcf)?;

        let pass_added = parsed.pass_keys.difference(&base_summary.pass_keys).count();
        let pass_lost = base_summary.pass_keys.difference(&parsed.pass_keys).count();
        let pass_invariant = pass_added == 0
            && pass_lost == 0
            && parsed.vd_gt_dp_violations == 0
            && parsed.non_monotonic_pos_violations == 0;

        if mask_bits.count_ones() == 1 && pass_invariant {
            recommended_mask_bits |= mask_bits;
        }

        let rescued_delta = (parsed.soft_filtered_records as isize)
            .saturating_sub(base_summary.soft_filtered_records as isize);

        rows.push(PreVcfSweepRow {
            label,
            mask_hex,
            total_records: parsed.total_records,
            pass_records: parsed.pass_records,
            soft_filtered_records: parsed.soft_filtered_records,
            rescued_soft_filter_delta: rescued_delta,
            pass_added_vs_unmasked: pass_added,
            pass_lost_vs_unmasked: pass_lost,
            vd_gt_dp_violations: parsed.vd_gt_dp_violations,
            non_monotonic_pos_violations: parsed.non_monotonic_pos_violations,
            pass_invariant,
        });

        if !cli.keep_vcfs {
            let _ = fs::remove_file(&run_vcf);
        }
    }

    let all_pass_invariant = rows.iter().all(|r| r.pass_invariant);
    let recommended_hex = format!("0x{recommended_mask_bits:02X}");

    let tsv_path = out_dir.join("pre_vcf_sweep_summary.tsv");
    let mut tsv = String::with_capacity(4096);
    tsv.push_str("label\tmask_hex\ttotal_records\tpass_records\tsoft_filtered_records\trescued_soft_filter_delta\tpass_added_vs_unmasked\tpass_lost_vs_unmasked\tvd_gt_dp_violations\tnon_monotonic_pos_violations\tpass_invariant\n");
    for r in &rows {
        tsv.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.label,
            r.mask_hex,
            r.total_records,
            r.pass_records,
            r.soft_filtered_records,
            r.rescued_soft_filter_delta,
            r.pass_added_vs_unmasked,
            r.pass_lost_vs_unmasked,
            r.vd_gt_dp_violations,
            r.non_monotonic_pos_violations,
            r.pass_invariant
        ));
    }
    fs::write(&tsv_path, tsv.as_bytes())
        .with_context(|| format!("failed writing {}", tsv_path.display()))?;

    let json_path = out_dir.join("pre_vcf_sweep_summary.json");
    let mut js = String::with_capacity(8192);
    js.push_str("{\n");
    js.push_str("  \"mode\": \"pre-vcf-sweep\",\n");
    js.push_str(&format!(
        "  \"gate_g_bin\": \"{}\",\n",
        json_escape(&gate_g_bin.to_string_lossy())
    ));
    js.push_str(&format!(
        "  \"all_pass_invariant\": {all_pass_invariant},\n"
    ));
    js.push_str(&format!(
        "  \"recommended_gate_mask\": \"{recommended_hex}\",\n"
    ));
    js.push_str(&format!(
        "  \"unmasked_baseline\": {{\"total_records\": {}, \"pass_records\": {}, \"soft_filtered_records\": {}}},\n",
        base_summary.total_records,
        base_summary.pass_records,
        base_summary.soft_filtered_records
    ));
    js.push_str("  \"rows\": [\n");
    for (i, r) in rows.iter().enumerate() {
        let comma = if i.saturating_add(1) < rows.len() {
            ","
        } else {
            ""
        };
        js.push_str(&format!(
            "    {{\"label\": \"{}\", \"mask_hex\": \"{}\", \"total_records\": {}, \"pass_records\": {}, \"soft_filtered_records\": {}, \"rescued_soft_filter_delta\": {}, \"pass_added_vs_unmasked\": {}, \"pass_lost_vs_unmasked\": {}, \"vd_gt_dp_violations\": {}, \"non_monotonic_pos_violations\": {}, \"pass_invariant\": {}}}{comma}\n",
            json_escape(&r.label),
            json_escape(&r.mask_hex),
            r.total_records,
            r.pass_records,
            r.soft_filtered_records,
            r.rescued_soft_filter_delta,
            r.pass_added_vs_unmasked,
            r.pass_lost_vs_unmasked,
            r.vd_gt_dp_violations,
            r.non_monotonic_pos_violations,
            r.pass_invariant
        ));
    }
    js.push_str("  ]\n}\n");
    fs::write(&json_path, js.as_bytes())
        .with_context(|| format!("failed writing {}", json_path.display()))?;

    if !all_pass_invariant {
        bail!(
            "pre-vcf-sweep detected PASS-invariance or VD>DP/monotonicity violation (recommended_gate_mask={recommended_hex})"
        );
    }
    Ok(())
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    if cli.list {
        return print_inventory_json();
    }
    let out_dir = match cli.out_dir {
        Some(ref p) => p.clone(),
        None => bail!("--out-dir <DIR> is required unless --list is passed"),
    };
    match cli.mode {
        AblatorMode::SwitchLoo => run_switch_loo(&cli, &out_dir),
        AblatorMode::PreVcfSweep => run_pre_vcf_sweep(&cli, &out_dir),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compat_switch_and_module_inventory_counts_match_study_contract() {
        assert_eq!(COMPAT_SWITCH_COUNT, 57);
        assert_eq!(CompatProfile::all_switches().len(), 57);
        assert_eq!(PRE_VCF_MODULES.len(), 6);
        let union_mask = PRE_VCF_MODULES
            .iter()
            .fold(0u8, |acc, m| acc | m.mask_bit);
        assert_eq!(union_mask, 0x3F);
    }

    #[test]
    fn tier_d1_geometry_is_16_bytes_and_gate_f_phred_is_monotonic() {
        assert_eq!(core::mem::size_of::<TierD1Geometry>(), 16);
        let g_small = TierD1Geometry {
            ufec: 200,
            alt_n: 3,
            ref_n: 197,
            fmed_alt_x2: 2,
            fmed_ref_x2: 8,
        };
        let g_duplex_large = TierD1Geometry {
            ufec: 200,
            alt_n: 6,
            ref_n: 194,
            fmed_alt_x2: 12,
            fmed_ref_x2: 12,
        };
        let q1 = gate_f_umi_phred_qual(g_small, 30.0, 1e-4);
        let q2 = gate_f_umi_phred_qual(g_duplex_large, 30.0, 1e-4);
        assert!(q2 > q1, "expected larger UMI family to increase Gate F Phred: {q2} <= {q1}");
        assert!(q2 <= 93.0);
    }

    #[test]
    fn switch_selector_parses_numbers_and_names() -> Result<()> {
        let all = parse_selected_switch_indices("all")?;
        assert_eq!(all.len(), 57);
        let sub = parse_selected_switch_indices("1, reconcile_vd_dp, 57")?;
        assert_eq!(sub, vec![0, 13, 56]);
        assert!(parse_selected_switch_indices("0").is_err());
        assert!(parse_selected_switch_indices("58").is_err());
        assert!(parse_selected_switch_indices("nonexistent_switch").is_err());
        Ok(())
    }

    #[test]
    fn summarize_real_golden_vcf_counts_pass_and_checks_monotonicity() -> Result<()> {
        // Real-data provenance: git-tracked golden VCF produced from VarDictJava integration BAMs.
        let golden_vcf = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../golden/vardict.simple.vcf");
        let parsed = summarize_vcf_file(&golden_vcf)?;
        assert!(parsed.total_records > 0);
        assert_eq!(parsed.vd_gt_dp_violations, 0);
        assert_eq!(parsed.non_monotonic_pos_violations, 0);
        Ok(())
    }
}
