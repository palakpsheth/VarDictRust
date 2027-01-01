#![no_main]

use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::OnceLock;

use flate2::read::GzDecoder;
use libfuzzer_sys::fuzz_target;
use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::LinearIndex};
use noodles::csi::binning_index::Indexer;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::cigar::{op::Kind as CigarKind, Op as CigarOp};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record::{Flags, MappingQuality};
use noodles::sam::alignment::record_buf::{
    data::field::Value as BufValue, Cigar as CigarBuf, Data as DataBuf, RecordBuf,
};
use noodles::sam::header::record::value::{map::ReferenceSequence as RefSeqMap, Map as HeaderMap};
use noodles::sam::Header;
use vardictrust_core::bam::{clear_bam_caches, SamRecord};
use vardictrust_core::config::{
    CompatProfile, Config, OrientationBiasConfig, VcfThreshold, WorkflowPreset, COMPAT_OFF,
    COMPAT_SWITCH_COUNT, COMPAT_V1_1, COMPAT_V1_2, COMPAT_V1_3, COMPAT_VARDICTJAVA_1_8_3,
};
use vardictrust_core::methylation::{ReadCisCpGIndex, CIS_CPG_WINDOW_BP};
use vardictrust_core::output::vcf::{
    build_single_vcf_event, format_paired_vcf_record, SingleVcfEvent,
};
use vardictrust_core::postprocess::somatic::SomaticVariant;
use vardictrust_core::realign::{find_mm3, find_mm5};
use vardictrust_core::reference::{LoadedRegion, Reference};
use vardictrust_core::regions::Region;
use vardictrust_core::run_with_writer;
use vardictrust_core::sv::{
    collect_sa_split_candidates, filter_all_sv_structures_with_config, find_all_sv_paths,
    SaVoteFilterSet,
};
use vardictrust_core::types::{round_half_even, round_half_even_compat, Pos1};
use vardictrust_core::util::{
    char_at, complement, join_ref, ref_bases, ref_bases_into, ref_bases_with, reverse_complement,
    subseq,
};
use vardictrust_core::variations::{ReadOrientation, Sclip, Variant, VariationData};

/// Maximum accepted libFuzzer input payload (`4 KiB`) to bound per-iteration runtime.
const MAX_FUZZ_INPUT_BYTES: usize = 4096;

/// Verbatim GRCh38 CpG-rich (`hg008_ont_meth_dmr`) + natural repeat (`inv_10807816`) reference
/// slices loaded once from `fixtures/v120/v120_real_loci.tsv.gz` (`AGENTS.md §0c`).
static CACHED_REAL_REFS: OnceLock<(Vec<u8>, Vec<u8>)> = OnceLock::new();

fn cached_real_refs() -> &'static (Vec<u8>, Vec<u8>) {
    CACHED_REAL_REFS.get_or_init(|| {
        let gz_path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../fixtures/v120/v120_real_loci.tsv.gz");
        let mut cpg_seq = Vec::with_capacity(8_192);
        let mut repeat_seq = Vec::with_capacity(8_192);
        if let Ok(file) = File::open(gz_path) {
            let reader = BufReader::new(GzDecoder::new(file));
            for line in reader.lines().map_while(Result::ok) {
                if let Some(rest) = line.strip_prefix("REF\thg008_ont_meth_dmr\t") {
                    if let Some(seq_col) = rest.split('\t').nth(3) {
                        cpg_seq.extend(seq_col.bytes().map(|b| b.to_ascii_uppercase()));
                    }
                } else if let Some(rest) = line.strip_prefix("REF\tinv_10807816\t") {
                    if let Some(seq_col) = rest.split('\t').nth(3) {
                        repeat_seq.extend(seq_col.bytes().map(|b| b.to_ascii_uppercase()));
                    }
                }
            }
        }
        assert!(
            cpg_seq.len() >= 2_048 && repeat_seq.len() >= 2_048,
            "fixtures/v120/v120_real_loci.tsv.gz missing hg008_ont_meth_dmr / inv_10807816"
        );
        (cpg_seq, repeat_seq)
    })
}

struct CacheClearGuard;

impl Drop for CacheClearGuard {
    fn drop(&mut self) {
        clear_bam_caches();
    }
}

fn create_fuzz_tempdir() -> Option<tempfile::TempDir> {
    let shm_root = std::env::var_os("VDR_FUZZ_SHM_DIR")
        .filter(|v| !v.is_empty())
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| std::path::PathBuf::from("/dev/shm"));
    tempfile::Builder::new()
        .prefix("vdr-cms-fuzz-")
        .tempdir_in(&shm_root)
        .or_else(|_| tempfile::tempdir())
        .ok()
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
        _ => CompatProfile::from_mask(u128::from(mask64)),
    }
}

fn make_single_region_ref(chr: &str, start1: u32, seq: &[u8]) -> Reference {
    let mut r = Reference::new();
    let end1 = start1.saturating_add(seq.len().saturating_sub(1) as u32);
    r.loaded_regions.push(LoadedRegion {
        chr: chr.to_string(),
        sequence_start: start1,
        sequence_end: end1,
    });
    r.region_sequences.push(seq.to_vec());
    r
}

fn make_split_region_ref(chr: &str, seq: &[u8], split_at: usize) -> Reference {
    let split = split_at.clamp(1, seq.len().saturating_sub(1).max(1));
    let mut r = Reference::new();
    r.loaded_regions.push(LoadedRegion {
        chr: chr.to_string(),
        sequence_start: 1,
        sequence_end: split as u32,
    });
    r.region_sequences.push(seq[..split].to_vec());
    if split < seq.len() {
        r.loaded_regions.push(LoadedRegion {
            chr: chr.to_string(),
            sequence_start: (split + 1) as u32,
            sequence_end: seq.len() as u32,
        });
        r.region_sequences.push(seq[split..].to_vec());
    }
    r
}

fn write_indexed_bam(
    bam_path: &Path,
    chr_len: usize,
    mut raw_recs: Vec<(usize, RecordBuf)>,
) -> Option<()> {
    raw_recs.sort_by_key(|&(s, _)| s);
    let nz_len = std::num::NonZeroUsize::new(chr_len)?;
    let rs = HeaderMap::<RefSeqMap>::builder()
        .set_length(nz_len)
        .build()
        .ok()?;
    let header = Header::builder().add_reference_sequence("chr1", rs).build();
    let bai_path = bam_path.with_extension("bam.bai");

    let bgzf = noodles::bgzf::io::Writer::new(File::create(bam_path).ok()?);
    let mut bam_writer = noodles::bam::io::Writer::from(bgzf);
    bam_writer.write_alignment_header(&header).ok()?;
    let mut indexer = Indexer::<LinearIndex>::new(14, 5)?;
    for (_, rec) in &raw_recs {
        let s_vp = bam_writer.get_ref().virtual_position();
        bam_writer.write_alignment_record(&header, rec).ok()?;
        let e_vp = bam_writer.get_ref().virtual_position();
        let s = rec.alignment_start()?;
        let span = rec.cigar().alignment_span().max(1);
        let e = noodles::core::Position::new(s.get() + span - 1)?;
        indexer
            .add_record(Some((0, s, e, true)), Chunk::new(s_vp, e_vp))
            .ok()?;
    }
    bam_writer.try_finish().ok()?;
    noodles::bam::bai::fs::write(&bai_path, &indexer.build(1)).ok()
}

/// 1) Direct fuzzing of `util.rs`, `types.rs` rounding (`round_half_even` / `round_half_even_compat`),
///    and 8-byte SWAR (`find_mm5`/`find_mm3`) vs pure scalar byte-by-byte reference oracle.
fn exercise_util_rounding_and_swar(payload: &[u8], real_ref: &[u8]) {
    // 1a. `util.rs` sequence helpers (`char_at`, `subseq`, `complement`, `reverse_complement`, `ref_bases*`)
    let slice = &payload[..payload.len().min(96)];
    let idx_i = i8::from_ne_bytes([payload.first().copied().unwrap_or(0)]) as isize;
    let _ = char_at(slice, idx_i);
    let _ = char_at(slice, isize::MIN);
    let _ = char_at(slice, isize::MAX);
    let start_u = usize::from(payload.get(1).copied().unwrap_or(0));
    let len_u = usize::from(payload.get(2).copied().unwrap_or(0));
    if let Some(sub) = subseq(slice, start_u, len_u) {
        assert!(sub.len() <= slice.len().saturating_sub(start_u));
    }
    let _ = subseq(slice, start_u, usize::MAX);
    let _ = subseq(slice, usize::MAX, 1);

    let acgt_in: Vec<u8> = slice
        .iter()
        .map(|&b| b"ACGTNacgtn"[usize::from(b) % 10])
        .collect();
    let expected_rc: Vec<u8> = acgt_in
        .iter()
        .map(|&b| if b == b'n' { b'N' } else { b })
        .collect();
    let mut rc = acgt_in.clone();
    reverse_complement(&mut rc);
    reverse_complement(&mut rc);
    assert_eq!(
        rc, expected_rc,
        "reverse_complement must be an involution on ACGTNacgtn (normalizing n -> N)"
    );
    for &b in b"ACGTacgt" {
        assert_eq!(complement(complement(b)), b);
    }

    // Disjoint multi-region `Reference` parity between `ref_bases`, `ref_bases_into`, `join_ref`, `ref_bases_with`.
    let win_len = 512usize.min(real_ref.len());
    let mut multi_ref = Reference::new();
    multi_ref.loaded_regions.push(LoadedRegion {
        chr: "chr1".to_string(),
        sequence_start: 1,
        sequence_end: 128,
    });
    multi_ref.region_sequences.push(real_ref[..128].to_vec());
    multi_ref.loaded_regions.push(LoadedRegion {
        chr: "chr1".to_string(),
        sequence_start: 120,
        sequence_end: 256,
    });
    multi_ref.region_sequences.push(real_ref[119..256].to_vec());
    multi_ref.loaded_regions.push(LoadedRegion {
        chr: "chr1".to_string(),
        sequence_start: 500_000,
        sequence_end: 500_255,
    });
    multi_ref
        .region_sequences
        .push(real_ref[256..win_len].to_vec());

    let q_from = i32::from(payload.get(3).copied().unwrap_or(1)) - 10;
    let q_to = if (payload.get(4).copied().unwrap_or(0) & 1) == 0 {
        500_300
    } else {
        q_from.saturating_add(i32::from(payload.get(5).copied().unwrap_or(64)))
    };
    let rb = ref_bases(&multi_ref, "chr1", q_from, q_to);
    let jr = join_ref(&multi_ref, "chr1", q_from, q_to);
    let mut scratch = String::new();
    ref_bases_into(&mut scratch, &multi_ref, "chr1", q_from, q_to);
    assert_eq!(jr, scratch, "join_ref != ref_bases_into");
    assert_eq!(
        scratch.as_bytes(),
        rb.as_slice(),
        "ref_bases_into != ref_bases on ASCII genomic sequence"
    );
    let filled = ref_bases_with(&multi_ref, "chr1", 1, 64, Some(b'N'));
    assert_eq!(filled.len(), 64);

    // 1b. `types.rs` banker's rounding (`round_half_even` & `round_half_even_compat`)
    for (val, d, exp_java, exp_exact) in [
        (f64::from_bits(0x3f40_624d_d2f1_a9fc), 3, 0.0, 0.001),
        (f64::from_bits(0x3f0a_36e2_eb1c_432d), 4, 0.0, 0.0001),
        (f64::from_bits(0x3ed4_f8b5_88e3_68f1), 5, 0.0, 0.00001),
        (f64::from_bits(0x3e35_798e_e230_8c3a), 8, 0.0, 0.00000001),
    ] {
        assert_eq!(round_half_even(val, d), exp_java);
        assert_eq!(round_half_even_compat(val, d, false), exp_java);
        assert!((round_half_even_compat(val, d, true) - exp_exact).abs() < 1e-15);
    }
    for chunk in payload.chunks(9).take(8) {
        if chunk.len() < 9 {
            break;
        }
        let f = f64::from_bits(u64::from_le_bytes([
            chunk[0], chunk[1], chunk[2], chunk[3], chunk[4], chunk[5], chunk[6], chunk[7],
        ]));
        let digits = i32::from(chunk[8] % 13) - 2; // -2..=10
        for exact in [false, true] {
            let r = round_half_even_compat(f, digits, exact);
            if f.is_nan() {
                assert!(r.is_nan());
            } else if f.is_infinite() {
                assert!(r.is_infinite() && r.is_sign_positive() == f.is_sign_positive());
            } else {
                assert!(
                    r.is_finite(),
                    "finite {f} rounded to non-finite {r} at digits={digits}"
                );
                assert_eq!(r.is_sign_negative(), f.is_sign_negative());
                if (0..=8).contains(&digits) && f.abs() < 1e9 {
                    let r2 = round_half_even_compat(r, digits, exact);
                    assert_eq!(
                        r.to_bits(),
                        r2.to_bits(),
                        "round_half_even not idempotent on {f}"
                    );
                }
            }
        }
    }

    // 1c. 8-byte SWAR (`find_mm5` / `find_mm3`) vs pure scalar multi-region fallback + scalar oracle
    let swar_win = &real_ref[..1024.min(real_ref.len())];
    let contig_ref = make_single_region_ref("chr1", 1, swar_win);
    let split_at = usize::from(payload.first().copied().unwrap_or(64))
        .saturating_mul(3)
        .clamp(1, swar_win.len().saturating_sub(1));
    let split_ref = make_split_region_ref("chr1", swar_win, split_at);

    let ov_len = usize::from(payload.get(6).copied().unwrap_or(32))
        .saturating_add(usize::from(payload.get(7).copied().unwrap_or(0) & 1) * 128)
        .min(260)
        .min(swar_win.len());
    let start0 = usize::from(payload.get(8).copied().unwrap_or(0)).saturating_mul(3)
        % swar_win
            .len()
            .saturating_sub(ov_len.max(1))
            .saturating_add(1);
    let mut ov = swar_win[start0..start0 + ov_len].to_vec();
    for (k, &b) in payload.iter().skip(9).take(6).enumerate() {
        if !ov.is_empty() {
            let mpos = usize::from(b) % ov.len();
            ov[mpos] = match k % 5 {
                0 => {
                    if ov[mpos] == b'A' {
                        b'G'
                    } else {
                        b'A'
                    }
                }
                1 => b'N',
                2 => ov[mpos].to_ascii_lowercase(),
                3 => b'#',
                _ => b'^',
            };
        }
    }

    let pos5 = (start0 + ov_len) as i32;
    let pos3 = (start0 + 1) as i32;
    let mut sc5_a = BTreeMap::new();
    let mut sc5_b = BTreeMap::new();
    sc5_a.insert(pos5.saturating_sub(ov_len as i32), Sclip::new());
    sc5_b.insert(pos5.saturating_sub(ov_len as i32), Sclip::new());
    let r5_swar = find_mm5(&contig_ref, "chr1", pos5, &ov, &mut sc5_a);
    let r5_split = find_mm5(&split_ref, "chr1", pos5, &ov, &mut sc5_b);
    assert_eq!(r5_swar.nm, r5_split.nm, "find_mm5 SWAR != split scalar nm");
    assert_eq!(
        r5_swar.misp, r5_split.misp,
        "find_mm5 SWAR != split scalar misp"
    );
    assert_eq!(
        r5_swar.misnt, r5_split.misnt,
        "find_mm5 SWAR != split scalar misnt"
    );
    assert_eq!(
        r5_swar.scp, r5_split.scp,
        "find_mm5 SWAR != split scalar scp"
    );
    assert_eq!(
        r5_swar.mismatches, r5_split.mismatches,
        "find_mm5 SWAR != split scalar mismatches"
    );

    let mut sc3_a = BTreeMap::new();
    let mut sc3_b = BTreeMap::new();
    sc3_a.insert(pos3.saturating_add(ov_len as i32), Sclip::new());
    sc3_b.insert(pos3.saturating_add(ov_len as i32), Sclip::new());
    let r3_swar = find_mm3(&contig_ref, "chr1", pos3, &ov, &mut sc3_a);
    let r3_split = find_mm3(&split_ref, "chr1", pos3, &ov, &mut sc3_b);
    assert_eq!(r3_swar.nm, r3_split.nm, "find_mm3 SWAR != split scalar nm");
    assert_eq!(
        r3_swar.misp, r3_split.misp,
        "find_mm3 SWAR != split scalar misp"
    );
    assert_eq!(
        r3_swar.misnt, r3_split.misnt,
        "find_mm3 SWAR != split scalar misnt"
    );
    assert_eq!(
        r3_swar.scp, r3_split.scp,
        "find_mm3 SWAR != split scalar scp"
    );
    assert_eq!(
        r3_swar.mismatches, r3_split.mismatches,
        "find_mm3 SWAR != split scalar mismatches"
    );

    // Pure scalar byte-by-byte oracle for leading forward match length (`find_mm3` initial scan).
    let clean_ov: Vec<u8> = ov
        .iter()
        .copied()
        .filter(|&b| b != b'#' && b != b'^')
        .collect();
    let mut scalar_lead = 0usize;
    while scalar_lead < clean_ov.len() {
        let rp = pos3.saturating_add(scalar_lead as i32);
        let rb = u32::try_from(rp)
            .ok()
            .and_then(|u| contig_ref.get_base("chr1", u));
        if rb == Some(clean_ov[scalar_lead]) {
            scalar_lead += 1;
        } else {
            break;
        }
    }
    if let Some(&first_scp) = r3_swar.scp.first() {
        assert_eq!(
            first_scp,
            pos3.saturating_add(scalar_lead as i32),
            "find_mm3 SWAR leading match length diverged from scalar byte loop"
        );
    }
}

/// 2) Direct fuzzing of `methylation.rs` (`MM:Z`/`ML:B:C`, multi-series, ChEBI `27551`/`76792`,
///    reverse strand, indels, `>1024` CpG overflow fallback) + `BCF2`-safe `METH`/`DMETH` VCF formatting.
fn exercise_methylation_and_bcf2_vcf(payload: &[u8], cpg_ref: &[u8], compat: CompatProfile) {
    let ref_win = &cpg_ref[..2048.min(cpg_ref.len())];
    let reference = make_single_region_ref("chr1", 1, ref_win);

    let b0 = payload.first().copied().unwrap_or(0);
    let b1 = payload.get(1).copied().unwrap_or(0);
    let is_rev = (b0 & 1) != 0;
    let aln_start = (u32::from(b1) % 600).saturating_add(1);
    let read_len = ((usize::from(payload.get(2).copied().unwrap_or(64)) % 400) + 40)
        .min(ref_win.len().saturating_sub(aln_start as usize));
    if read_len < 16 {
        return;
    }

    let mut seq = ref_win[(aln_start as usize - 1)..(aln_start as usize - 1 + read_len)].to_vec();
    let cigar = match (b0 >> 1) % 4 {
        0 => vec![(read_len as u32, CigarKind::Match)],
        1 if read_len >= 24 => {
            let m1 = 10u32;
            let ins = 2u32;
            let m2 = (read_len as u32) - m1 - ins;
            vec![
                (m1, CigarKind::Match),
                (ins, CigarKind::Insertion),
                (m2, CigarKind::Match),
            ]
        }
        2 if read_len >= 24 => {
            let s1 = 4u32;
            let m1 = 10u32;
            let m2 = (read_len as u32) - s1 - m1;
            vec![
                (s1, CigarKind::SoftClip),
                (m1, CigarKind::Match),
                (3, CigarKind::Deletion),
                (m2, CigarKind::Match),
            ]
        }
        _ => vec![
            (3, CigarKind::HardClip),
            (read_len as u32, CigarKind::SequenceMatch),
            (2, CigarKind::HardClip),
        ],
    };

    // Build either structured valid SAMtags §1.7 `MM:Z`/`ML:B:C` or hostile raw payload.
    let (mm_bytes, ml_bytes) = if (b0 & 8) == 0 {
        let mut c_count = 0usize;
        for &b in &seq {
            if (!is_rev && b == b'C') || (is_rev && b == b'G') {
                c_count += 1;
            }
        }
        let series_hdr = match (b0 >> 4) % 6 {
            0 => "C+m?",
            1 => "C+m.",
            2 => "C+h.",
            3 => "C+mh.",
            4 => "C+27551.",
            _ => "C+76792?",
        };
        let k_mods = if series_hdr == "C+mh." {
            2usize
        } else {
            1usize
        };
        let n_obs = c_count.min(16);
        let mut mm = String::from(series_hdr);
        let mut ml = Vec::with_capacity(n_obs * k_mods);
        for i in 0..n_obs {
            let delta = usize::from(payload.get(3 + i).copied().unwrap_or(0) % 3);
            mm.push(',');
            mm.push_str(&delta.to_string());
            for m in 0..k_mods {
                ml.push(payload.get(20 + i * k_mods + m).copied().unwrap_or(128));
            }
        }
        mm.push(';');
        if (b0 & 0x80) != 0 {
            // Append opposite-strand G-m or wildcard N+m second series
            mm.push_str(if (b1 & 1) == 0 { "G-m.;" } else { "N+m.;" });
        }
        (mm.into_bytes(), ml)
    } else {
        let mid = payload.len() / 2;
        (payload[..mid].to_vec(), payload[mid..].to_vec())
    };

    // Also test a >1,024 CpG overflow read on 1/8 iterations so fallback scan is actively fuzzed.
    if (b1 & 0x07) == 0 {
        let cg_repeat: Vec<u8> = b"CG".repeat(1_100); // 1,100 CpGs > MAX_STACK_CPGS (1024)
        let cg_ref = make_single_region_ref("chr1", 1, &cg_repeat);
        let ov_rec = SamRecord {
            name: b"cpg_ovf".to_vec(),
            flags: if is_rev { 0x10 } else { 0 },
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(1)),
            alignment_end: Some(Pos1(cg_repeat.len() as u32)),
            mapping_quality: Some(60),
            cigar: vec![(cg_repeat.len() as u32, CigarKind::Match)],
            sequence: cg_repeat,
            quality_scores: vec![b'I'; 2_200],
            mm: Some(b"C+m.;".to_vec()),
            ml: Some(Vec::new()),
            ..SamRecord::default()
        };
        let mut idx_ovf = ReadCisCpGIndex::empty();
        idx_ovf.populate_from_record(&ov_rec, &cg_ref, "chr1", 1, 2_200);
        assert!(
            idx_ovf.query_indexed(500).is_none(),
            ">1024 CpG read must mark index incomplete and fall back to direct scan"
        );
        let (msum, mcnt) = idx_ovf.query_cis_window(500, &ov_rec, &cg_ref, "chr1");
        assert!(mcnt > 0 && msum <= mcnt.saturating_mul(255));
    }

    if !seq.is_empty() && (b1 & 0x40) != 0 {
        seq[0] = b'C';
    }
    let rec = SamRecord {
        name: b"meth_r".to_vec(),
        flags: if is_rev { 0x10 } else { 0 },
        reference_name: Some("chr1".to_string()),
        alignment_start: Some(Pos1(aln_start)),
        alignment_end: Some(Pos1(aln_start.saturating_add(read_len as u32))),
        mapping_quality: Some(60),
        cigar,
        sequence: seq,
        quality_scores: vec![b'I'; read_len],
        mm: Some(mm_bytes),
        ml: Some(ml_bytes),
        ..SamRecord::default()
    };

    let mut idx = ReadCisCpGIndex::empty();
    idx.populate_from_record(
        &rec,
        &reference,
        "chr1",
        aln_start as i32,
        (aln_start as i32) + read_len as i32,
    );
    let probe_pos = (aln_start as i32) + i32::from(payload.get(4).copied().unwrap_or(10) % 40);
    let (sum_q, cnt_q) = idx.query_cis_window(probe_pos, &rec, &reference, "chr1");
    let (sum_direct, cnt_direct) =
        ReadCisCpGIndex::empty().query_cis_window(probe_pos, &rec, &reference, "chr1");
    assert!(sum_q <= cnt_q.saturating_mul(255));
    assert!(sum_direct <= cnt_direct.saturating_mul(255));
    if let Some((sum_i, cnt_i)) = idx.query_indexed(probe_pos) {
        assert_eq!(
            (sum_i, cnt_i),
            (sum_direct, cnt_direct),
            "query_indexed disagreed with direct-scan fallback at pos={probe_pos} (window={CIS_CPG_WINDOW_BP})"
        );
    }

    // Verify BCF2-safe FORMAT/METH (`Number=R` with `.` missing entries) & INFO/DMETH formatting.
    let mut cfg = Config::default();
    cfg.compat = compat;
    cfg.methylation = true;
    cfg.sample = "METH_T|METH_N".to_string();
    let region = Region {
        chr: "chr1".to_string(),
        start: Pos1(1),
        end: Pos1(2_048),
        gene: "METH_G".to_string(),
        amplicon: None,
    };

    let mut v1 = Variant::new();
    v1.start_pos = probe_pos.max(1);
    v1.end_pos = v1.start_pos + 1;
    v1.ref_allele = "CA".to_string();
    v1.var_allele = "TG".to_string();
    v1.var_type = "Complex".to_string();
    v1.pos_coverage = 20;
    v1.fwd = 10;
    v1.rev = 10;
    v1.ref_fwd_cov = i32::from(b0 & 1) * 10;
    v1.ref_rev_cov = i32::from(b0 & 1) * 10;
    v1.total_pos_cov = v1.pos_coverage + v1.ref_fwd_cov + v1.ref_rev_cov;
    v1.frequency = (v1.pos_coverage as f64) / (v1.total_pos_cov.max(1) as f64);
    v1.mean_quality = 35.0;
    v1.mean_position = 20.0;
    v1.mean_mapping_quality = 60.0;
    v1.pstd = true;
    v1.qstd = true;
    v1.bias = "2;2".to_string();
    // Explicitly test zero-count `.` (ref missing, alt present; ref present, alt missing; both present; both missing)
    let meth_mode = (b1 >> 2) % 4;
    v1.ref_meth_cnt = if (meth_mode & 1) != 0 {
        cnt_q.max(1)
    } else {
        0
    };
    v1.ref_meth_sum = if v1.ref_meth_cnt > 0 {
        sum_q.min(v1.ref_meth_cnt * 255)
    } else {
        0
    };
    v1.alt_meth_cnt = if (meth_mode & 2) != 0 {
        cnt_q.max(1)
    } else {
        0
    };
    v1.alt_meth_sum = if v1.alt_meth_cnt > 0 {
        u64::from(b0)
            .saturating_mul(v1.alt_meth_cnt)
            .min(v1.alt_meth_cnt * 255)
    } else {
        0
    };

    let ref_missing = (v1.ref_fwd_cov + v1.ref_rev_cov) <= 0 || v1.ref_meth_cnt == 0;
    let alt_missing = v1.pos_coverage <= 0 || v1.alt_meth_cnt == 0;
    let mut vcf_buf = String::with_capacity(256);
    if let SingleVcfEvent::Record(rec) =
        build_single_vcf_event(&mut vcf_buf, &v1, &region, &cfg, None)
    {
        assert_bcf2_meth_invariants(rec.as_str(), ref_missing, alt_missing);
    }

    let mut v2 = v1.clone();
    v2.pos_coverage = 0;
    v2.fwd = 0;
    v2.rev = 0;
    v2.alt_meth_cnt = 0;
    v2.alt_meth_sum = 0;
    let som = SomaticVariant {
        variant1: v1,
        variant2: Some(v2),
        status: "StrongSomatic".to_string(),
        sv1: String::new(),
        sv2: String::new(),
        end_is_variant2: false,
        tumor_amplicon: None,
        normal_amplicon: None,
        v2_ref_variant: None,
    };
    let paired = format_paired_vcf_record(&som, "chr1", &cfg);
    assert_bcf2_meth_invariants(paired.as_str(), ref_missing, alt_missing);
}

fn assert_bcf2_meth_invariants(line: &str, ref_missing: bool, alt_missing: bool) {
    let cols: Vec<&str> = line.split('\t').collect();
    if cols.len() < 10 {
        return;
    }
    let info = cols[7];
    let fmt: Vec<&str> = cols[8].split(':').collect();
    let Some(m_idx) = fmt.iter().position(|&k| k == "METH") else {
        panic!("missing FORMAT/METH in methylation VCF line: {line}");
    };
    let s0: Vec<&str> = cols[9].split(':').collect();
    let shift = s0.len().saturating_sub(fmt.len());
    let meth_str = s0.get(m_idx + shift).copied().unwrap_or("");
    let toks: Vec<&str> = meth_str.split(',').collect();
    assert_eq!(
        toks.len(),
        2,
        "METH Number=R must emit 2 tokens on single ALT: {meth_str:?}"
    );
    if ref_missing {
        assert_eq!(
            toks[0], ".",
            "zero ref_meth_cnt must emit '.' for BCF2 safety: {line}"
        );
    } else {
        let v: f64 = toks[0].parse().expect("valid ref METH float");
        assert!(v.is_finite() && (0.0..=1.0).contains(&v));
    }
    if alt_missing {
        assert_eq!(
            toks[1], ".",
            "zero alt_meth_cnt must emit '.' for BCF2 safety: {line}"
        );
    } else {
        let v: f64 = toks[1].parse().expect("valid alt METH float");
        assert!(v.is_finite() && (0.0..=1.0).contains(&v));
    }
    let dmeth_opt = info.split(';').find_map(|kv| kv.strip_prefix("DMETH="));
    if ref_missing || alt_missing {
        assert!(
            dmeth_opt.is_none(),
            "INFO/DMETH must be omitted when ref or alt lacks CpG observations: {line}"
        );
    } else if let Some(ds) = dmeth_opt {
        let dm: f64 = ds.parse().expect("valid INFO/DMETH float");
        assert!(dm.is_finite() && (-1.0..=1.0).contains(&dm));
    }
}

/// 3) Direct fuzzing of `sv.rs` long-read `SA:Z` chaining (`collect_sa_split_candidates` &
///    `find_all_sv_paths`) + `Switch 49` (`sv_downstream_vcf_interop`) & `-L` materialization.
fn exercise_sv_sa_chaining(payload: &[u8], repeat_ref: &[u8], compat: CompatProfile) {
    let b0 = payload.first().copied().unwrap_or(0);
    let b1 = payload.get(1).copied().unwrap_or(0);
    let mut cfg = Config::from_preset(match b0 % 3 {
        0 => WorkflowPreset::Hifi,
        1 => WorkflowPreset::Ont,
        _ => WorkflowPreset::Ultima,
    });
    cfg.compat = compat;
    cfg.sv_min_len = if (b0 & 2) == 0 { 100 } else { 1000 };

    let mut sa_seen = SaVoteFilterSet::default();
    let mut sa_cands = Vec::new();
    let p_start = 100u32 + u32::from(b1 % 120);
    let sv_span = 120u32 + u32::from(payload.get(2).copied().unwrap_or(80)) * 4;
    let mate_pos = p_start.saturating_add(sv_span);

    // Structured intra-contig DEL / DUP / INV / INS SA:Z chains + raw hostile SA:Z suffix.
    let raw_sa =
        String::from_utf8_lossy(&payload[..payload.len().min(64)]).replace(['\n', '\r', '\t'], "");
    let sa_strings = [
        format!("chr1,{mate_pos},+,80S120M,60,1;"),
        format!("chr1,{mate_pos},-,80S120M,60,1;"),
        format!(
            "chr1,{},+,120M80S,60,0;chr1,{},-,40S120M40S,50,2;",
            p_start.saturating_sub(40).max(1),
            mate_pos
        ),
        raw_sa,
    ];
    for (idx, sa_s) in sa_strings.iter().enumerate() {
        let rec = SamRecord {
            name: format!("lr_sa_{idx}").into_bytes(),
            flags: if (b0 & (1 << (idx + 2))) != 0 {
                0x10
            } else {
                0
            },
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(Pos1(p_start)),
            alignment_end: Some(Pos1(p_start.saturating_add(119))),
            mapping_quality: Some(60),
            cigar: vec![(120, CigarKind::Match), (80, CigarKind::SoftClip)],
            sequence: repeat_ref[..200].to_vec(),
            quality_scores: vec![b'I'; 200],
            sa: Some(sa_s.clone()),
            nm: Some(1),
            ..SamRecord::default()
        };
        collect_sa_split_candidates(
            &rec,
            "chr1",
            ReadOrientation::Unpaired,
            1,
            &mut sa_seen,
            &mut sa_cands,
            &cfg,
        );
    }
    assert!(sa_seen.len() <= 4_096);
    for cand in &sa_cands {
        assert!(
            cand.bp_lo > 0 && cand.bp_hi >= cand.bp_lo,
            "invalid SA:Z SV breakpoint ordering: lo={}, hi={}",
            cand.bp_lo,
            cand.bp_hi
        );
        assert!(
            cand.svlen >= 0 && cand.variation.cnt >= 1,
            "invalid SA:Z SV stats: svlen={}, cnt={}",
            cand.svlen,
            cand.variation.cnt
        );
    }

    let ref_len = 2_048usize.min(repeat_ref.len());
    let mut reference = make_single_region_ref("chr1", 1, &repeat_ref[..ref_len]);
    let region = Region {
        chr: "chr1".to_string(),
        start: Pos1(1),
        end: Pos1(ref_len as u32),
        gene: "SV_FUZZ".to_string(),
        amplicon: None,
    };
    let mut vd = VariationData::new();
    vd.max_read_length = 200;
    for pos in (p_start as i32)..=(p_start as i32 + 120) {
        vd.ref_coverage.insert(pos, 20);
    }
    let bp3 = (p_start as i32) + 120;
    let bp5 = (mate_pos as i32).min(ref_len as i32 - 32).max(bp3 + 10);
    let mut sc3 = Sclip::new();
    sc3.softp = bp3;
    sc3.start = bp3;
    sc3.end = bp3 + 30;
    sc3.variation.cnt = 6;
    sc3.variation.fwd = 3;
    sc3.variation.rev = 3;
    sc3.variation.qmean = 180.0;
    sc3.variation.mqmean = 360.0;
    sc3.sequence = Some(repeat_ref[..40].to_vec());
    vd.soft_clips_3_end.insert(bp3, sc3);

    let mut sc5 = Sclip::new();
    sc5.softp = bp5;
    sc5.start = bp5.saturating_sub(30);
    sc5.end = bp5;
    sc5.variation.cnt = 6;
    sc5.variation.fwd = 3;
    sc5.variation.rev = 3;
    sc5.variation.qmean = 180.0;
    sc5.variation.mqmean = 360.0;
    sc5.sequence = Some(repeat_ref[40..80].to_vec());
    vd.soft_clips_5_end.insert(bp5, sc5);

    filter_all_sv_structures_with_config(&mut vd, &cfg);
    let mut chr_lens = HashMap::new();
    chr_lens.insert("chr1".to_string(), ref_len);
    let _ = find_all_sv_paths(
        &mut vd,
        &[],
        &mut reference,
        "chr1",
        ref_len as u32,
        &region,
        &cfg,
        &chr_lens,
    );
}

/// 4) End-to-end `Switch 52` (`complex_ref.rs` coalesced M_conflict REF depth + METH + Tiled==Untiled)
///    and `Switch 53` (`pileup_left_align_sort_and_seam` multi-tile `-p` Tiled==Untiled & monotonic Start).
fn exercise_complex_ref_and_pileup_seam(
    payload: &[u8],
    cpg_ref: &[u8],
    ctrl: u8,
    compat: CompatProfile,
) {
    clear_bam_caches();
    let Some(temp_dir) = create_fuzz_tempdir() else {
        return;
    };
    let _guard = CacheClearGuard;
    let dir = temp_dir.path();

    let ref_len = 320usize.min(cpg_ref.len());
    let slice_off = usize::from(payload.first().copied().unwrap_or(0))
        .saturating_mul(7)
        .min(cpg_ref.len().saturating_sub(ref_len));
    let ref_seq = &cpg_ref[slice_off..slice_off + ref_len];

    let fa_path = dir.join("cms_ref.fa");
    let fai_path = dir.join("cms_ref.fa.fai");
    let mut fa_bytes = Vec::with_capacity(ref_len + 8);
    fa_bytes.extend_from_slice(b">chr1\n");
    fa_bytes.extend_from_slice(ref_seq);
    fa_bytes.push(b'\n');
    let fai_txt = format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1);
    if fs::write(&fa_path, &fa_bytes).is_err() || fs::write(&fai_path, fai_txt.as_bytes()).is_err()
    {
        return;
    }

    // Build tumor BAM with:
    //  - 4 reads supporting a 2-bp Complex/MNV near tile seam `chr1:64` (plus a 1-bp deletion for Switch 53)
    //  - 3 clean REF reads (including partial overlap & overlapping mate pair)
    //  - 2 conflicting reads (interior mismatch & 3' soft-clip inside Complex span)
    let mut t_recs: Vec<(usize, RecordBuf)> = Vec::new();
    let mut n_recs: Vec<(usize, RecordBuf)> = Vec::new();
    let seam_pos = 64usize; // exact tile_size=64 boundary
    let r_len = 48usize;

    let flip_base = |b: u8| match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    };

    for i in 0..9usize {
        let start1 = (seam_pos.saturating_sub(20) + (i * 2)).clamp(10, ref_len - r_len - 10);
        let mut seq = ref_seq[start1 - 1..start1 - 1 + r_len].to_vec();
        let mut cigar_ops = vec![CigarOp::new(CigarKind::Match, r_len)];
        let mut nm = 0i32;

        if i < 4 {
            // 2-bp Complex MNV at `seam_pos` & `seam_pos + 1`
            let rel = seam_pos - start1;
            if rel + 2 < seq.len() {
                seq[rel] = flip_base(seq[rel]);
                seq[rel + 1] = flip_base(seq[rel + 1]);
                nm = 2;
            }
        } else if i == 4 {
            // 1-bp deletion right at tile seam to stress Switch 53 `-p` left-align + seam dedup
            let rel = seam_pos - start1;
            if rel > 4 && rel + 6 < r_len {
                seq.remove(rel);
                cigar_ops = vec![
                    CigarOp::new(CigarKind::Match, rel),
                    CigarOp::new(CigarKind::Deletion, 1),
                    CigarOp::new(CigarKind::Match, seq.len() - rel),
                ];
                nm = 1;
            }
        } else if i == 5 {
            // Conflicting read with mismatch at `seam_pos + 1` only
            let rel = (seam_pos + 1).saturating_sub(start1);
            if rel < seq.len() {
                seq[rel] = flip_base(seq[rel]);
                nm = 1;
            }
        } else if i == 6 {
            // Conflicting 3' soft-clip terminating inside Complex span (mutate tail so CigarModifier cannot rescue it into M)
            let cut = (seam_pos + 1).saturating_sub(start1).clamp(8, r_len - 4);
            for b in &mut seq[cut..] {
                *b = flip_base(*b);
            }
            cigar_ops = vec![
                CigarOp::new(CigarKind::Match, cut),
                CigarOp::new(CigarKind::SoftClip, r_len - cut),
            ];
        }
        // i == 7, 8: clean REF reads (i==8 reverse strand mate)

        let p_flags = payload.get(1).copied().unwrap_or(0);
        let qlen = seq.len();
        let cigar: CigarBuf = cigar_ops.into_iter().collect();
        let flags = if i % 2 == 0 {
            Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED | Flags::FIRST_SEGMENT
        } else {
            Flags::SEGMENTED
                | Flags::PROPERLY_SEGMENTED
                | Flags::REVERSE_COMPLEMENTED
                | Flags::LAST_SEGMENT
        };
        let mut fields = vec![(Tag::EDIT_DISTANCE, BufValue::from(nm))];
        if i == 6 {
            // Intra-contig SA:Z split-read chain exercising `find_all_sv_paths_with_sa` + Switch 49
            let sa_mate = (start1 + 140).min(ref_len.saturating_sub(24));
            let sa_strand = if (p_flags & 2) == 0 { "+" } else { "-" };
            fields.push((
                Tag::new(b'S', b'A'),
                BufValue::from(format!("chr1,{sa_mate},{sa_strand},20S28M,60,0;")),
            ));
        }
        if (ctrl & 4) != 0 {
            fields.push((Tag::new(b'M', b'M'), BufValue::from("C+m.;")));
            fields.push((
                Tag::new(b'M', b'L'),
                BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::UInt8(
                        Vec::new(),
                    ),
                ),
            ));
        }
        let data: DataBuf = fields.into_iter().collect();
        let Some(pos) = noodles::core::Position::try_from(start1).ok() else {
            continue;
        };
        let Some(mpos) = noodles::core::Position::try_from((start1 + 20).min(ref_len)).ok() else {
            continue;
        };
        let Some(mq) = MappingQuality::try_from(60u8).ok() else {
            continue;
        };
        let rec = RecordBuf::builder()
            .set_name(format!("cms_{i}"))
            .set_flags(flags)
            .set_reference_sequence_id(0)
            .set_alignment_start(pos)
            .set_mapping_quality(mq)
            .set_cigar(cigar)
            .set_mate_reference_sequence_id(0)
            .set_mate_alignment_start(mpos)
            .set_template_length(if i % 2 == 0 { 80 } else { -80 })
            .set_sequence(seq.into())
            .set_quality_scores(vec![35u8; qlen].into())
            .set_data(data)
            .build();
        t_recs.push((start1, rec.clone()));
        if i >= 7 {
            n_recs.push((start1, rec));
        }
    }

    let t_bam = dir.join("cms_t.bam");
    let n_bam = dir.join("cms_n.bam");
    if write_indexed_bam(&t_bam, ref_len, t_recs).is_none()
        || write_indexed_bam(&n_bam, ref_len, n_recs).is_none()
    {
        return;
    }

    let p_flags = payload.get(1).copied().unwrap_or(0);
    let somatic = (ctrl & 8) != 0;
    let pileup_mode = !somatic && (ctrl & 16) != 0;
    let mut cfg = Config {
        threads: 1,
        reference: fa_path.to_string_lossy().into_owned(),
        bam: if somatic {
            format!("{}|{}", t_bam.display(), n_bam.display())
        } else {
            t_bam.to_string_lossy().into_owned()
        },
        sample: if somatic {
            "TUMOR|NORMAL".to_string()
        } else {
            "TUMOR".to_string()
        },
        sample_explicit: true,
        region: Some("chr1:16-260".to_string()),
        zero_based: false,
        zero_based_defined: true,
        compat,
        pileup: pileup_mode,
        emit_intermediate: pileup_mode || (ctrl & 32) != 0,
        fisher: somatic,
        methylation: !pileup_mode && (ctrl & 4) != 0,
        dedup: (ctrl & 64) != 0,
        sv_min_len: if (p_flags & 2) == 0 { 100 } else { 1000 },
        min_reads: 2,
        vcf_min_vd: Some(VcfThreshold::new(2)),
        vcf_min_depth: Some(VcfThreshold::new(2)),
        ..Default::default()
    };
    if !pileup_mode && !somatic && compat != COMPAT_VARDICTJAVA_1_8_3 && (p_flags & 1) != 0 {
        cfg.preset = Some(match (p_flags >> 2) % 3 {
            0 => WorkflowPreset::Hifi,
            1 => WorkflowPreset::Ont,
            _ => WorkflowPreset::Ultima,
        });
    }
    if !pileup_mode && (ctrl & 128) != 0 {
        cfg.orientation_bias = Some(OrientationBiasConfig::annotate());
    }

    let mut untiled_buf = Vec::new();
    let mut tiled_buf = Vec::new();
    let mut tiled_cfg = cfg.clone();
    tiled_cfg.tile_size = Some(64);
    if run_with_writer(&cfg, &mut untiled_buf).is_ok()
        && run_with_writer(&tiled_cfg, &mut tiled_buf).is_ok()
    {
        let u_txt = String::from_utf8_lossy(&untiled_buf);
        let t_txt = String::from_utf8_lossy(&tiled_buf);
        if cfg.compat.complex_non_conflicting_ref_depth
            && (!pileup_mode || cfg.compat.pileup_left_align_sort_and_seam)
        {
            assert_eq!(
                t_txt, u_txt,
                "Switch 52/53 Tiled (64) != Untiled (somatic={somatic}, pileup={pileup_mode})"
            );
        }
        if pileup_mode && cfg.compat.pileup_left_align_sort_and_seam {
            let mut prev_start = i32::MIN;
            for line in t_txt.lines() {
                if line.is_empty() || line.starts_with('#') {
                    continue;
                }
                if let Some(pos_s) = line.split('\t').nth(3) {
                    if let Ok(p) = pos_s.parse::<i32>() {
                        assert!(
                            p >= prev_start,
                            "Switch 53 -p pileup Start regressed: {p} < {prev_start} in {line}"
                        );
                        prev_start = p;
                    }
                }
            }
        }
    }
}

fuzz_target!(|data: &[u8]| {
    if data.len() < 16 || data.len() > MAX_FUZZ_INPUT_BYTES {
        return;
    }

    let (cpg_ref, repeat_ref) = cached_real_refs();
    let ctrl = data[0];
    let mode = data[1];
    let mask64 = u64::from_le_bytes([
        data[2], data[3], data[4], data[5], data[6], data[7], data[8], data[9],
    ]);
    let compat = decode_compat(mode, mask64);
    let payload = &data[10..];

    exercise_util_rounding_and_swar(payload, repeat_ref);
    exercise_methylation_and_bcf2_vcf(payload, cpg_ref, compat);
    exercise_sv_sa_chaining(payload, repeat_ref, compat);
    if (ctrl & 0x03) == 0 {
        exercise_complex_ref_and_pileup_seam(payload, cpg_ref, ctrl, compat);
    }
});
