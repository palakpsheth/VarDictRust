#![no_main]

use std::collections::HashMap;
use std::io::Cursor;

use libfuzzer_sys::fuzz_target;
use vardictrust_core::config::{
    java_integer_decode, parse_compat_target, parse_java_number_f64, parse_java_number_i32,
    parse_orientation_bias_spec, parse_workflow_preset, validate_sample_regexp, CompatProfile,
    Config, OrientationBiasConfig, VcfThreshold, WorkflowPreset, COMPAT_OFF, COMPAT_SWITCH_COUNT,
    COMPAT_V1_1, COMPAT_V1_2, COMPAT_V1_3, COMPAT_VARDICTJAVA_1_8_3,
};
use vardictrust_core::hotspot::{parse_hotspot_bytes, parse_hotspot_spec, HotspotConfig};
use vardictrust_core::noise::{parse_noise_model_spec, NoiseModelConfig};
use vardictrust_core::regions::{
    parse_bed_from_reader, parse_region_flag, resolve_preset_col_gene,
};
use vardictrust_core::types::VardictError;

/// Maximum accepted libFuzzer input payload (`8 KiB`) to bound per-iteration runtime.
const MAX_FUZZ_INPUT_BYTES: usize = 8192;

/// Decoded custom BED column mapping (`-c/-S/-E/-g/-s/-e`).
#[derive(Clone, Copy)]
struct ColumnIndices {
    col_chr: usize,
    column_for_chromosome: Option<usize>,
    col_start: usize,
    col_end: usize,
    col_seg_start: usize,
    col_seg_end: usize,
    col_gene: Option<usize>,
}

impl ColumnIndices {
    fn from_selector(selector: u8, b1: u8, b2: u8) -> Self {
        let col_chr = usize::from(b1 & 0x0f);
        let column_for_chromosome = if (selector & 2) != 0 {
            Some(col_chr)
        } else {
            None
        };
        let col_start = usize::from((b1 >> 4) & 0x0f);
        let col_end = usize::from(b2 & 0x0f);
        let seg_mode = (selector >> 2) & 0x03;
        let (col_seg_start, col_seg_end) = match seg_mode {
            0 => (col_start, col_end),
            1 => (usize::from((b2 >> 4) & 0x0f), col_end),
            2 => (col_start, usize::from((b2 >> 4) & 0x0f)),
            _ => (
                usize::from((b2 >> 4) & 0x07),
                usize::from((b2 >> 5) & 0x07).saturating_add(1),
            ),
        };
        let gene_raw = (selector >> 4) & 0x0f;
        let col_gene = if gene_raw == 0 {
            None
        } else {
            Some(usize::from(gene_raw - 1))
        };
        Self {
            col_chr,
            column_for_chromosome,
            col_start,
            col_end,
            col_seg_start,
            col_seg_end,
            col_gene,
        }
    }

    fn apply_to(self, config: &mut Config) {
        config.col_chr = self.col_chr;
        config.column_for_chromosome = self.column_for_chromosome;
        config.col_start = self.col_start;
        config.col_end = self.col_end;
        config.col_seg_start = self.col_seg_start;
        config.col_seg_end = self.col_seg_end;
        config.col_gene = self.col_gene;
    }
}

fn fuzz_cli_and_preset_config(data: &[u8]) {
    let mut raw_mask = [0u8; 8];
    for (i, slot) in raw_mask.iter_mut().enumerate() {
        *slot = data.get(i % data.len()).copied().unwrap_or(0);
    }
    let mask64 = u64::from_le_bytes(raw_mask);
    let _ = CompatProfile::from_mask(u128::from(mask64));
    let _ = CompatProfile::only_switch((mask64 as usize) % COMPAT_SWITCH_COUNT);
    let _ = CompatProfile::without_switch((mask64 as usize) % COMPAT_SWITCH_COUNT);

    // Exercise `None` + all 8 `--preset {wgs,somatic,wes,amplicon,ctdna,hifi,ont,ultima}` modes (`% 9`)
    // plus explicit `-r` / `-q` floor relaxation.
    let preset_choices: [Option<WorkflowPreset>; 9] = [
        None,
        Some(WorkflowPreset::Wgs),
        Some(WorkflowPreset::Somatic),
        Some(WorkflowPreset::Wes),
        Some(WorkflowPreset::Amplicon),
        Some(WorkflowPreset::Ctdna),
        Some(WorkflowPreset::Hifi),
        Some(WorkflowPreset::Ont),
        Some(WorkflowPreset::Ultima),
    ];
    let maybe_preset = preset_choices[usize::from(data[0]) % preset_choices.len()];
    let mut preset_cfg = match maybe_preset {
        Some(preset) => {
            let cfg = Config::from_preset(preset);
            assert_eq!(cfg.compat, COMPAT_OFF);
            assert_eq!(cfg.preset, Some(preset));
            cfg
        }
        None => {
            let cfg = Config::default();
            assert_eq!(cfg.compat, COMPAT_VARDICTJAVA_1_8_3);
            assert_eq!(cfg.preset, None);
            cfg
        }
    };

    let orig_vd = preset_cfg.vcf_min_vd.as_ref().map(|t| t.value);
    let explicit_min_reads = u32::from(data.get(1).copied().unwrap_or(1) % 8);
    let explicit_base_qual = f64::from(data.get(2).copied().unwrap_or(10) % 35) * 0.5;
    preset_cfg.min_reads = explicit_min_reads;
    preset_cfg.base_qual = explicit_base_qual;

    if maybe_preset.is_some() {
        let explicit_vd = i32::try_from(explicit_min_reads).unwrap_or(i32::MAX);
        if let Some(cur_vd) = orig_vd {
            if explicit_vd < cur_vd {
                preset_cfg.vcf_min_vd = Some(VcfThreshold::new(explicit_vd));
            }
        }
        let cur_qmean = preset_cfg.vcf_qmean.as_ref().map_or(22.5, |t| t.value);
        let clamped_q = explicit_base_qual.max(0.0);
        if clamped_q < cur_qmean {
            preset_cfg.vcf_qmean = Some(VcfThreshold::new(clamped_q));
        }
        if let (Some(ref vd_thr), Some(cur_vd)) = (&preset_cfg.vcf_min_vd, orig_vd) {
            assert!(vd_thr.value >= 0 && vd_thr.value <= cur_vd && vd_thr.value <= explicit_vd);
        }
        if let Some(ref q_thr) = preset_cfg.vcf_qmean {
            assert!(q_thr.value >= 0.0 && q_thr.value <= cur_qmean);
        }
    }
    preset_cfg.orientation_bias = match data.get(3).copied().unwrap_or(0) % 6 {
        0 => None,
        1 => Some(OrientationBiasConfig::default()),
        2 => Some(OrientationBiasConfig::annotate()),
        3 => Some(OrientationBiasConfig::learned()),
        4 => Some(OrientationBiasConfig::off()),
        _ => Some(OrientationBiasConfig {
            max_af: f64::from(data.get(4).copied().unwrap_or(10) % 101) / 100.0,
            min_sob: f64::from(data.get(5).copied().unwrap_or(80) % 101) / 100.0,
            max_obp: f64::from(data.get(6).copied().unwrap_or(1) % 101) / 100.0,
            mode: if (data.get(7).copied().unwrap_or(1) & 1) != 0 {
                vardictrust_core::config::OrientationBiasMode::Fixed
            } else {
                vardictrust_core::config::OrientationBiasMode::AnnotateOnly
            },
        }),
    };
    assert!(preset_cfg.validate_vcf_thresholds().is_ok());

    // Also exercise out-of-range / NaN `OrientationBiasConfig` rejection in `validate_vcf_thresholds`.
    let mut bad_ob_cfg = preset_cfg.clone();
    bad_ob_cfg.orientation_bias = Some(OrientationBiasConfig {
        max_af: if (data[0] & 1) == 0 { 1.5 } else { f64::NAN },
        min_sob: 0.80,
        max_obp: 0.01,
        mode: vardictrust_core::config::OrientationBiasMode::Fixed,
    });
    assert!(bad_ob_cfg.validate_vcf_thresholds().is_err());
    let mut bad_nm_cfg = preset_cfg.clone();
    bad_nm_cfg.noise_model = Some(NoiseModelConfig {
        max_errp: if (data[0] & 2) == 0 { -0.01 } else { f64::NAN },
        annotate_only: false,
    });
    assert!(bad_nm_cfg.validate_vcf_thresholds().is_err());

    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| {
        for &(tok, expected) in &[
            ("wgs", Some(WorkflowPreset::Wgs)),
            ("somatic", Some(WorkflowPreset::Somatic)),
            ("wes", Some(WorkflowPreset::Wes)),
            ("amplicon", Some(WorkflowPreset::Amplicon)),
            ("ctdna", Some(WorkflowPreset::Ctdna)),
            ("hifi", Some(WorkflowPreset::Hifi)),
            ("ont", Some(WorkflowPreset::Ont)),
            ("ultima", Some(WorkflowPreset::Ultima)),
            ("invalid_preset", None),
        ] {
            match (parse_workflow_preset(tok), expected) {
                (Ok(got), Some(exp)) => assert_eq!(got, exp),
                (Err(VardictError::Parse(_)), None) => {}
                other => panic!("unexpected parse_workflow_preset({tok:?}): {other:?}"),
            }
        }
        assert_eq!(
            parse_orientation_bias_spec("0.10:0.80:0.01").ok(),
            Some(OrientationBiasConfig::default())
        );
        assert_eq!(
            parse_orientation_bias_spec("ANNOTATE").ok(),
            Some(OrientationBiasConfig::annotate())
        );
        assert!(parse_orientation_bias_spec("bad_spec").is_err());
        assert_eq!(
            parse_noise_model_spec("0.005").ok(),
            Some(Some(NoiseModelConfig::default()))
        );
        assert_eq!(
            parse_noise_model_spec("ANNOTATE").ok(),
            Some(Some(NoiseModelConfig::annotate()))
        );
        assert_eq!(parse_noise_model_spec("off").ok(), Some(None));
        assert!(parse_noise_model_spec("bad_spec").is_err());
        assert_eq!(
            parse_compat_target("vardictjava").ok(),
            Some(COMPAT_VARDICTJAVA_1_8_3.target)
        );
        assert_eq!(parse_compat_target("v1.1").ok(), Some(COMPAT_V1_1.target));
        assert_eq!(parse_compat_target("1.1").ok(), Some(COMPAT_V1_1.target));
        assert_eq!(parse_compat_target("v1.2").ok(), Some(COMPAT_V1_2.target));
        assert_eq!(parse_compat_target("1.2").ok(), Some(COMPAT_V1_2.target));
        assert_eq!(parse_compat_target("v1.3").ok(), Some(COMPAT_V1_3.target));
        assert_eq!(parse_compat_target("1.3").ok(), Some(COMPAT_V1_3.target));
        assert_eq!(parse_compat_target("off").ok(), Some(COMPAT_OFF.target));
        assert_eq!(
            parse_hotspot_spec("builtin").ok(),
            Some(Some(HotspotConfig::builtin()))
        );
        assert_eq!(
            parse_hotspot_spec("builtin-solid").ok(),
            Some(Some(HotspotConfig::builtin_solid()))
        );
        assert_eq!(
            parse_hotspot_spec("builtin-heme").ok(),
            Some(Some(HotspotConfig::builtin_heme()))
        );
        assert!(parse_hotspot_spec("builtin-solid:0.001:2").is_ok());
        assert!(parse_hotspot_spec("builtin-heme:0.002:1").is_ok());
        assert_eq!(parse_hotspot_spec("off").ok(), Some(None));
    });

    if let Ok(tok) = std::str::from_utf8(&data[..data.len().min(96)]) {
        let first_line = tok.lines().next().unwrap_or(tok);
        let _ = parse_compat_target(first_line);
        let _ = parse_workflow_preset(first_line);
        let _ = parse_orientation_bias_spec(first_line);
        let _ = parse_noise_model_spec(first_line);
        let _ = java_integer_decode(first_line);
        let _ = parse_java_number_f64(first_line);
        let _ = parse_java_number_i32(first_line);
        let _ = validate_sample_regexp(first_line);
    }
}

fuzz_target!(|data: &[u8]| {
    if data.is_empty() || data.len() > MAX_FUZZ_INPUT_BYTES {
        return;
    }

    fuzz_cli_and_preset_config(data);

    let preset_choices: [Option<WorkflowPreset>; 9] = [
        None,
        Some(WorkflowPreset::Wgs),
        Some(WorkflowPreset::Somatic),
        Some(WorkflowPreset::Wes),
        Some(WorkflowPreset::Amplicon),
        Some(WorkflowPreset::Ctdna),
        Some(WorkflowPreset::Hifi),
        Some(WorkflowPreset::Ont),
        Some(WorkflowPreset::Ultima),
    ];
    let selected_preset = preset_choices[usize::from(data[0]) % preset_choices.len()];
    let mut config = match selected_preset {
        Some(p) => Config::from_preset(p),
        None => Config::default(),
    };
    if selected_preset.is_none() {
        config.zero_based = (data[0] & 1) != 0;
        if (data[0] & 2) != 0 {
            config.amplicon = Some("10:0.95".to_string());
        }
    }
    config.extension = ((data[0] >> 2) as i32) - 16;
    if data.len() >= 12 {
        let mask64 = u64::from_le_bytes([
            data[4], data[5], data[6], data[7], data[8], data[9], data[10], data[11],
        ]);
        config.compat = match data[0] >> 5 {
            0 => COMPAT_VARDICTJAVA_1_8_3,
            1 => COMPAT_V1_1,
            2 => COMPAT_V1_2,
            3 => COMPAT_V1_3,
            4 => COMPAT_OFF,
            _ => CompatProfile::from_mask(u128::from(mask64)),
        };
    }

    let mut chromosomes_lengths = HashMap::new();
    chromosomes_lengths.insert("chr1".to_string(), 250_000_000usize);
    chromosomes_lengths.insert("1".to_string(), 250_000_000usize);
    chromosomes_lengths.insert("HLA-A*01:01:01:01".to_string(), 3_503usize);
    chromosomes_lengths.insert("chrX".to_string(), 156_040_895usize);

    let (payload, zero_override) = if data.len() >= 5 && (data[1] & 1) != 0 {
        let base_gene = config.col_gene;
        let cols = ColumnIndices::from_selector(data[1], data[2], data[3]);
        cols.apply_to(&mut config);
        let explicit_gene = ((data[1] >> 4) & 0x0f > 0).then(|| usize::from((data[1] >> 4) & 0x0f));
        config.col_gene = resolve_preset_col_gene(
            selected_preset,
            explicit_gene,
            (config.col_chr, config.col_start, config.col_end),
            config.col_seg_start,
            config.col_seg_end,
            base_gene,
        );
        config.zero_based_defined = (data[3] & 0x80) != 0;
        let z_ovr = match (data[1] >> 6) & 0x03 {
            0 => None,
            1 => Some(false),
            _ => Some(true),
        };
        (&data[4..], z_ovr)
    } else {
        (&data[1..], None)
    };

    let bed_result = parse_bed_from_reader(
        Cursor::new(payload),
        &config,
        &chromosomes_lengths,
        zero_override,
    );
    if let Ok(segments) = &bed_result {
        for segment in segments {
            let mut prev_insert_start: Option<u32> = None;
            for region in segment {
                // Known Java-parity quirk (documented, not fixed): the amplicon
                // path accepts rows whose end precedes their start, exactly like
                // VarDictJava's RegionBuilder; such a Region tiles to nothing
                // downstream. Keep the ordered-interval invariant for every
                // well-formed row and only exempt that quirk.
                let inverted_amp_quirk = region.amplicon.is_some() && region.end.0 < region.start.0;
                assert!(
                    region.start.0 >= 1,
                    "accepted BED region must be 1-based: {}:{}",
                    region.chr,
                    region.start.0
                );
                assert!(
                    inverted_amp_quirk || region.start.0 <= region.end.0,
                    "accepted BED region must be an ordered interval: {}:{}-{}",
                    region.chr,
                    region.start.0,
                    region.end.0
                );
                if let Some(amp) = &region.amplicon {
                    if let Some(prev) = prev_insert_start {
                        assert!(
                            amp.insert_start.0 >= prev,
                            "amplicon segment must be ordered by insert_start: {} < {} ({}:{}-{})",
                            amp.insert_start.0,
                            prev,
                            region.chr,
                            region.start.0,
                            region.end.0
                        );
                    }
                    prev_insert_start = Some(amp.insert_start.0);
                }
            }
        }
    }
    let _ = parse_hotspot_bytes(payload);

    if let Ok(region_str) = std::str::from_utf8(payload) {
        for (idx, line) in region_str.lines().take(8).enumerate() {
            let _ = parse_region_flag(line, &config, &chromosomes_lengths);
            let _ = parse_hotspot_spec(line);
            if idx == 0 && line.len() <= 128 {
                let hla_probe = format!("HLA-A*01:01:01:01:{line}");
                let _ = parse_region_flag(&hla_probe, &config, &chromosomes_lengths);
            }
        }
    }
});
