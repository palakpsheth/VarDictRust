#![no_main]

use std::fs::File;
use std::io::{BufRead, BufReader, Cursor};
use std::path::Path;
use std::sync::OnceLock;

use flate2::read::GzDecoder;
use libfuzzer_sys::fuzz_target;
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use vardictrust_core::bam::{RecordPreprocessor, SamRecord};
use vardictrust_core::config::{
    CompatProfile, Config, WorkflowPreset, COMPAT_OFF, COMPAT_SWITCH_COUNT, COMPAT_V1_1,
    COMPAT_V1_2, COMPAT_V1_3, COMPAT_VARDICTJAVA_1_8_3,
};
use vardictrust_core::types::Pos1;

/// Maximum accepted libFuzzer input payload (`8 KiB`) to bound per-iteration runtime.
const MAX_FUZZ_INPUT_BYTES: usize = 8192;

/// Cached verbatim GRCh38 CpG-island & HiFi ASM reference bytes + real `srr13224675_pten` QUAL
/// loaded once from `fixtures/v120/v120_real_loci.tsv.gz` (`AGENTS.md §0c`).
static CACHED_REAL_CPG_REF: OnceLock<(Vec<u8>, Vec<u8>)> = OnceLock::new();

fn cached_real_cpg_ref() -> &'static [u8] {
    &CACHED_REAL_CPG_REF
        .get_or_init(|| {
            let gz_path = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../../fixtures/v120/v120_real_loci.tsv.gz");
            let mut out = Vec::with_capacity(20_480);
            let mut qual_out = Vec::with_capacity(128);
            if let Ok(file) = File::open(gz_path) {
                let reader = BufReader::new(GzDecoder::new(file));
                for line in reader.lines().map_while(Result::ok) {
                    if let Some(rest) = line.strip_prefix("REF\thg008_ont_meth_dmr\t") {
                        if let Some(seq_col) = rest.split('\t').nth(3) {
                            out.extend_from_slice(seq_col.as_bytes());
                        }
                    } else if let Some(rest) = line.strip_prefix("REF\thg002_hifi_asm_10020969\t") {
                        if let Some(seq_col) = rest.split('\t').nth(3) {
                            out.extend_from_slice(seq_col.as_bytes());
                        }
                    } else if qual_out.len() < 30 {
                        if let Some(rest) = line.strip_prefix("SAM\tsrr13224675_pten\t") {
                            if let Some(q_col) = rest.split('\t').nth(10) {
                                qual_out.extend_from_slice(q_col.as_bytes());
                            }
                        }
                    }
                    if out.len() >= 4_096 && qual_out.len() >= 30 {
                        break;
                    }
                }
            }
            assert!(
                out.len() >= 2_048 && qual_out.len() >= 30,
                "fixtures/v120/v120_real_loci.tsv.gz missing hg008_ont_meth_dmr / srr13224675_pten"
            );
            (out, qual_out)
        })
        .0
}

fn cached_real_qual30() -> &'static [u8] {
    let _ = cached_real_cpg_ref();
    CACHED_REAL_CPG_REF
        .get()
        .map(|(_, q)| &q[..30])
        .unwrap_or(&[])
}

fn decode_compat(mode: u8, mask64: u64) -> CompatProfile {
    match mode % 9 {
        0 => COMPAT_VARDICTJAVA_1_8_3,
        1 => COMPAT_OFF,
        2 => COMPAT_V1_1,
        3 => COMPAT_V1_2,
        4 => COMPAT_V1_3,
        5 => CompatProfile::only_switch((mask64 as usize) % COMPAT_SWITCH_COUNT)
            .unwrap_or(COMPAT_OFF),
        6 => CompatProfile::without_switch((mask64 as usize) % COMPAT_SWITCH_COUNT)
            .unwrap_or(COMPAT_OFF),
        _ => CompatProfile::from_mask(mask64),
    }
}

fn exercise_dup_key_switches(config: &Config, seed_byte: u8) {
    // Exercise Switch 9 (`eqx_cigar_read_length`) and Switch 22 (`cigar_strip_outer_hard_clips`)
    // on paired unmapped-mate `DupKey::UnmappedMateCigar` (`flags = 0x1 | 0x8`, `mate_pos >= 10`).
    let aln_start = u32::from(seed_byte).saturating_add(100);
    let hp_len_l = u32::from(seed_byte % 7).saturating_add(1);
    let hp_len_r = u32::from((seed_byte >> 3) % 7).saturating_add(1);
    let pad_mid = u32::from((seed_byte >> 5) % 4).saturating_add(1);

    let rec_hp_eqx = SamRecord {
        name: b"dup_hp_eqx".to_vec(),
        flags: 0x1 | 0x8,
        reference_name: Some("chr1".to_string()),
        alignment_start: Some(Pos1(aln_start)),
        alignment_end: Some(Pos1(aln_start + 29)),
        mapping_quality: Some(60),
        cigar: vec![
            (hp_len_l, CigarKind::HardClip),
            (20, CigarKind::SequenceMatch),
            (pad_mid, CigarKind::Pad),
            (10, CigarKind::SequenceMismatch),
            (hp_len_r, CigarKind::HardClip),
        ],
        sequence: cached_real_cpg_ref()[..30].to_vec(),
        quality_scores: cached_real_qual30().to_vec(),
        mate_reference_name: Some("chr1".to_string()),
        mate_alignment_start: Some(Pos1(aln_start)),
        ..SamRecord::default()
    };
    let rec_plain = SamRecord {
        name: b"dup_plain".to_vec(),
        cigar: vec![(30, CigarKind::Match)],
        ..rec_hp_eqx.clone()
    };

    let mut dedup_cfg = config.clone();
    dedup_cfg.dedup = true;
    let mut pre = RecordPreprocessor::new();
    assert!(pre.preprocess_record(&rec_hp_eqx, &dedup_cfg));
    let kept_second = pre.preprocess_record(&rec_plain, &dedup_cfg);
    if dedup_cfg.compat.cigar_strip_outer_hard_clips && dedup_cfg.compat.eqx_cigar_read_length {
        assert!(
            !kept_second,
            "outer H + interior P + =/X must deduplicate against 30M when Switch 9 & Switch 22 are active"
        );
        assert_eq!(pre.duplicate_reads, 1);
    }

    // Exercise Switch 42 (`consensus_bam_compat`) MI-keyed `-t` deduplication across both
    // `DupKey::UnmappedMateCigar` (`0x1 | 0x8 | 0x40`, `PNEXT >= 100`) and `DupKey::MatePos` (`SE`).
    for (flags_probe, mate_pos_probe) in [(0x1 | 0x8 | 0x40, Some(Pos1(aln_start))), (0u16, None)] {
        let mut rec_cons_a = SamRecord {
            name: b"umi_mol_a".to_vec(),
            flags: flags_probe,
            mate_alignment_start: mate_pos_probe,
            consensus_depth: std::num::NonZeroU32::new(u32::from(seed_byte).saturating_add(1)),
            duplex_both_strands: (seed_byte & 1) != 0,
            consensus_mol_id: Some(100u64),
            ..rec_plain.clone()
        };
        if mate_pos_probe.is_none() {
            rec_cons_a.mate_reference_name = None;
        }
        let mut rec_cons_b = rec_cons_a.clone();
        rec_cons_b.name = b"umi_mol_b".to_vec();
        rec_cons_b.consensus_mol_id = Some(101u64);
        let mut rec_cons_a_dup = rec_cons_a.clone();
        rec_cons_a_dup.name = b"umi_mol_a_pcr_dup".to_vec();

        let mut pre_cons = RecordPreprocessor::new();
        assert!(pre_cons.preprocess_record(&rec_cons_a, &dedup_cfg));
        let kept_cons_b = pre_cons.preprocess_record(&rec_cons_b, &dedup_cfg);
        if dedup_cfg.compat.consensus_bam_compat {
            assert!(
                kept_cons_b,
                "Switch 42 must retain distinct MI consensus molecules under -t deduplication"
            );
            assert_eq!(pre_cons.duplicate_reads, 0);
            let kept_same_mi = pre_cons.preprocess_record(&rec_cons_a_dup, &dedup_cfg);
            assert!(
                !kept_same_mi,
                "Switch 42 must still collapse identical MI + strand consensus duplicates under -t"
            );
            assert_eq!(pre_cons.duplicate_reads, 1);
        } else {
            assert!(
                !kept_cons_b,
                "Without Switch 42, identical-coordinate SE / unmapped-mate reads collapse under -t"
            );
            assert_eq!(pre_cons.duplicate_reads, 1);
        }
    }
}

fuzz_target!(|data: &[u8]| {
    if data.len() > MAX_FUZZ_INPUT_BYTES {
        return;
    }

    let (ctrl, mask64, sam_payload) = if data.len() >= 10 {
        let m = u64::from_le_bytes([
            data[1], data[2], data[3], data[4], data[5], data[6], data[7], data[8],
        ]);
        (data[0], m, &data[9..])
    } else {
        (data.first().copied().unwrap_or(0), 0u64, data)
    };

    let mut config = Config::default();
    config.compat = decode_compat(ctrl >> 4, mask64);
    config.dedup = (ctrl & 1) != 0;
    config.methylation = (ctrl & 8) != 0;
    if (ctrl & 2) != 0 {
        config.flag_filter = 0;
        config.samfilter_raw = "0".to_string();
    }
    if (ctrl & 4) != 0 {
        config.map_qual = Some(u32::from(ctrl & 0x1f));
    }
    if config.compat != COMPAT_VARDICTJAVA_1_8_3 {
        config.preset = match (ctrl >> 2) & 3 {
            1 => Some(WorkflowPreset::Hifi),
            2 => Some(WorkflowPreset::Ont),
            _ => None,
        };
    }

    exercise_dup_key_switches(&config, ctrl);

    let header_src = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000000\n";
    let mut sam_bytes = Vec::with_capacity(header_src.len() + sam_payload.len() + 1);
    sam_bytes.extend_from_slice(header_src);
    sam_bytes.extend_from_slice(sam_payload);
    sam_bytes.push(b'\n');

    let mut reader = noodles::sam::io::Reader::new(Cursor::new(sam_bytes));
    let Ok(header) = reader.read_header() else {
        return;
    };

    let mut preprocessor = RecordPreprocessor::new();
    let mut sam_rec = SamRecord::new();
    let mut sa_seen = vardictrust_core::sv::SaVoteFilterSet::default();
    let mut sa_cands = Vec::new();
    let mut cpg_idx = vardictrust_core::methylation::ReadCisCpGIndex::empty();
    let meth_ref = if config.methylation {
        let real_cpg = cached_real_cpg_ref();
        let off = usize::from(sam_payload.first().copied().unwrap_or(0))
            .saturating_mul(7)
            .min(real_cpg.len().saturating_sub(2_048));
        let mut r = vardictrust_core::reference::Reference::new();
        r.loaded_regions
            .push(vardictrust_core::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 2_048,
            });
        r.region_sequences.push(real_cpg[off..off + 2_048].to_vec());
        Some(r)
    } else {
        None
    };

    for result in reader.records().take(16) {
        if let Ok(record) = result {
            if sam_rec
                .fill_from_alignment_record_with_methylation(&record, &header, config.methylation)
                .is_ok()
            {
                assert!(sam_rec.sa.as_ref().is_none_or(|s| s.len() <= 65_536));
                assert!(sam_rec.hp.is_none_or(|hp| hp == 1 || hp == 2));
                assert!(sam_rec.ps.is_none_or(|ps| ps > 0));
                assert!(sam_rec
                    .consensus_bases
                    .cd_len()
                    .is_none_or(|n| n <= sam_rec.sequence.len()));
                if !config.methylation {
                    assert!(sam_rec.mm.is_none() && sam_rec.ml.is_none());
                } else if let Some(ref r) = meth_ref {
                    cpg_idx.populate_from_record(&sam_rec, r, "chr1", 1, 2_048);
                    let pos_probe = sam_rec.alignment_start.map_or(100i32, |p| {
                        i32::try_from(p.0).unwrap_or(100).clamp(1, 2_048)
                    });
                    let (msum, mcnt) = cpg_idx.query_cis_window(pos_probe, &sam_rec, r, "chr1");
                    assert!(msum <= mcnt.saturating_mul(255));
                }
                if preprocessor.preprocess_record(&sam_rec, &config) && config.is_long_read_preset()
                {
                    vardictrust_core::sv::collect_sa_split_candidates(
                        &sam_rec,
                        "chr1",
                        vardictrust_core::variations::ReadOrientation::Unpaired,
                        sam_rec.nm.unwrap_or(0).max(0),
                        &mut sa_seen,
                        &mut sa_cands,
                        &config,
                    );
                }
            }
        }
    }
    assert!(sa_seen.len() <= 4_096);
    assert!(preprocessor.duplicate_reads <= preprocessor.total_reads);
});
