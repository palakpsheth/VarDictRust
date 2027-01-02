#![no_main]

use std::fs::{self, File};
use std::io::{BufRead, BufReader, Cursor};
use std::path::Path;
use std::sync::OnceLock;

use flate2::read::GzDecoder;
use libfuzzer_sys::fuzz_target;
use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::LinearIndex};
use noodles::csi::binning_index::Indexer;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use vardictrust_core::bam::{clear_bam_caches, query_region_iter, RecordPreprocessor, SamRecord};
use vardictrust_core::config::{
    CompatProfile, Config, WorkflowPreset, COMPAT_OFF, COMPAT_SWITCH_COUNT, COMPAT_V1_1,
    COMPAT_V1_2, COMPAT_V1_3, COMPAT_VARDICTJAVA_1_8_3,
};
use vardictrust_core::types::{Pos0, Pos1};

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
        _ => CompatProfile::from_mask(u128::from(mask64)),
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
        .prefix("vdr-aux-fuzz-")
        .tempdir_in(&shm_root)
        .or_else(|_| tempfile::tempdir())
        .ok()
}

/// Exercise Issue #204 4-path `SAM == BAM == BamFeed == CRAM` parity across:
///  - `@PG` `PP:` chains (`fgumi zipper`/`filter -R`/`realign`/`runall`, `fgbio ZipperBams`/
///    `FilterConsensusReads`, and decoy `samtools sort -T /tmp/ZipperBams`),
///  - outer `CIGAR H` hard-clip per-base slicing (`ad`/`bd`/`ae`/`be`/`cd`/`ce`/`ac`/`bc` at
///    `seq_len`, `full_len`, mismatched length, or `B:f` malformed float array),
///  - `SAMv1 §1.5` duplicate aux tags (`cD`, `aD`, `bD`, `MI`, `ad`, `NM`),
///  - `DRAGEN` (`XV:i`/`XW:i`) and `UMI-tools` (`UG:i`/`MI:Z`) consensus tags.
fn exercise_issue204_four_path_consensus_parity(ctrl: u8, mask64: u64, payload: &[u8]) {
    let b0 = payload.first().copied().unwrap_or(ctrl);
    let b1 = payload.get(1).copied().unwrap_or((mask64 & 0xff) as u8);
    let b2 = payload
        .get(2)
        .copied()
        .unwrap_or(((mask64 >> 8) & 0xff) as u8);
    let b3 = payload
        .get(3)
        .copied()
        .unwrap_or(((mask64 >> 16) & 0xff) as u8);

    let ref_slice = &cached_real_cpg_ref()[..256];
    let seq_len = 24usize;
    let lead_h = usize::from(b0 % 5); // 0..=4
    let trail_h = usize::from((b0 >> 3) % 5); // 0..=4
    let full_len = lead_h + seq_len + trail_h;
    let aln_start = 40usize;
    let read_seq = &ref_slice[aln_start - 1..aln_start - 1 + seq_len];
    let read_qual = &cached_real_qual30()[..seq_len];

    let mut cigar_str = String::new();
    if lead_h > 0 {
        cigar_str.push_str(&format!("{lead_h}H"));
    }
    cigar_str.push_str(&format!("{seq_len}M"));
    if trail_h > 0 {
        cigar_str.push_str(&format!("{trail_h}H"));
    }

    let pg_block = match b1 % 6 {
        0 => "@PG\tID:z1\tPN:fgumi\tCL:fgumi zipper --tags-to-reverse Consensus --tags-to-revcomp ac,bc\n\
              @PG\tID:f1\tPP:z1\tPN:fgumi\tCL:fgumi filter -R\n",
        1 => "@PG\tID:z1\tPN:fgumi\tCL:/usr/bin/fgumi --async-io zipper --tags-to-reverse ad,bd\n\
              @PG\tID:r1\tPP:z1\tPN:fgumi\tCL:fgumi realign\n",
        2 => "@PG\tID:z1\tPN:fgbio\tCL:java -jar fgbio.jar ZipperBams --tags-to-reverse Consensus\n\
              @PG\tID:f1\tPP:z1\tPN:fgbio\tCL:java -jar fgbio.jar FilterConsensusReads -R false\n",
        3 => "@PG\tID:s1\tPN:samtools\tCL:samtools sort -T /tmp/ZipperBams -o out.bam in.bam\n\
              @PG\tID:b1\tPP:s1\tPN:bwa\tCL:bwa mem -R @RG\\tID:1 ref.fa fq\n",
        4 => "@PG\tID:z1\tPN:fgumi\tCL:fgumi zipper\n\
              @PG\tID:f1\tPP:z1\tPN:fgumi\tCL:fgumi filter -R true\n\
              @PG\tID:f2\tPP:f1\tPN:fgumi\tCL:fgumi filter -R true\n",
        _ => "@PG\tID:c1\tPP:c2\tPN:fgumi\tCL:fgumi zipper\n\
              @PG\tID:c2\tPP:c1\tPN:fgumi\tCL:fgumi filter\n",
    };

    let tag_len = match b2 % 4 {
        0 => seq_len,
        1 => full_len,
        2 => seq_len.saturating_sub(2).max(1), // mismatched length -> must invalidate cleanly
        _ => full_len,
    };
    let mk_arr = |val: u8, n: usize| -> String {
        (0..n)
            .map(|i| ((u16::from(val) + (i as u16 % 3)) % 20 + 1).to_string())
            .collect::<Vec<_>>()
            .join(",")
    };
    let mk_bases = |n: usize| -> String {
        (0..n)
            .map(|i| b"ACGT"[(usize::from(b3) + i) % 4] as char)
            .collect()
    };

    let mut aux_parts: Vec<String> = Vec::new();
    match (b2 >> 2) % 4 {
        0 => {
            // fgumi / fgbio duplex per-base tags
            aux_parts.push("cD:i:12".to_string());
            aux_parts.push("aD:i:6".to_string());
            aux_parts.push("bD:i:6".to_string());
            aux_parts.push("MI:Z:901/A".to_string());
            if (b2 & 0x10) != 0 {
                // Malformed float array B:f must reject uniformly across all 4 loaders
                aux_parts.push(format!("ad:B:f,{}", vec!["1.5"; tag_len].join(",")));
            } else {
                aux_parts.push(format!("ad:B:s,{}", mk_arr(4, tag_len)));
            }
            aux_parts.push(format!("bd:B:s,{}", mk_arr(3, tag_len)));
            aux_parts.push(format!("cd:B:s,{}", mk_arr(7, tag_len)));
            aux_parts.push(format!("ac:Z:{}", mk_bases(tag_len)));
            aux_parts.push(format!("bc:Z:{}", mk_bases(tag_len)));
        }
        1 => {
            // DRAGEN consensus tags (`XV:i` family depth, `XW:i` duplex indicator)
            aux_parts.push(format!("XV:i:{}", u32::from(b3 % 20) + 1));
            aux_parts.push(format!("XW:i:{}", u32::from(b3 & 1)));
            aux_parts.push("MI:Z:dragen_77".to_string());
        }
        2 => {
            // UMI-tools consensus tags (`UG:i` unique group ID + `MI:Z`)
            aux_parts.push(format!("UG:i:{}", u32::from(b3) + 10));
            aux_parts.push("MI:Z:umitools_42".to_string());
        }
        _ => {
            // SAMv1 §1.5 duplicate aux tags (mixed valid + duplicate consensus tag)
            aux_parts.push("cD:i:10".to_string());
            aux_parts.push("aD:i:5".to_string());
            aux_parts.push("bD:i:5".to_string());
            aux_parts.push("MI:Z:dup_mol".to_string());
            aux_parts.push(format!("ad:B:s,{}", mk_arr(5, seq_len)));
            aux_parts.push(format!("bd:B:s,{}", mk_arr(5, seq_len)));
            // Inject duplicate tag (`cD`, `MI`, or `ad`)
            match b3 % 3 {
                0 => aux_parts.push("cD:i:11".to_string()),
                1 => aux_parts.push("MI:Z:dup_mol_2".to_string()),
                _ => aux_parts.push(format!("ad:B:s,{}", mk_arr(6, seq_len))),
            }
        }
    }

    let sam_flag: u16 = if (b1 & 0x10) != 0 { 0x10 } else { 0 };
    let seq_str = std::str::from_utf8(read_seq).unwrap_or("ACGT");
    let qual_str = std::str::from_utf8(read_qual).unwrap_or("IIII");
    let sam_txt = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{}\n{pg_block}r204\t{sam_flag}\tchr1\t{aln_start}\t60\t{cigar_str}\t*\t0\t0\t{seq_str}\t{qual_str}\t{}\n",
        ref_slice.len(),
        aux_parts.join("\t")
    );

    // Path 1: SAM reader
    let mut sam_reader = noodles::sam::io::Reader::new(Cursor::new(sam_txt.as_bytes()));
    let Ok(header) = sam_reader.read_header() else {
        return;
    };
    let mut raw_sam_rec = noodles::sam::Record::default();
    if sam_reader.read_record(&mut raw_sam_rec).ok().unwrap_or(0) == 0 {
        return;
    }
    let mut r_sam = SamRecord::new();
    if r_sam
        .fill_from_alignment_record(&raw_sam_rec, &header)
        .is_err()
    {
        return;
    }

    // Path 2: in-memory BAM reader (`RecordBuf` conversion via noodles preserves header + aux tags;
    // skip BAM round-trip when duplicate aux tags are present because `RecordBuf::Data` deduplicates keys).
    let has_dup_aux = ((b2 >> 2) % 4) == 3;
    if has_dup_aux {
        assert_eq!(
            r_sam.consensus_bases.present_mask(),
            0,
            "SAMv1 §1.5 duplicate consensus aux tag must clear consensus_bases"
        );
        assert!(
            r_sam.consensus_depth.is_none()
                && !r_sam.duplex_both_strands
                && r_sam.consensus_mol_id.is_none(),
            "SAMv1 §1.5 duplicate consensus aux tag must clear all 4 consensus fields"
        );
        return;
    }

    let mut rec_buf_reader = noodles::sam::io::Reader::new(Cursor::new(sam_txt.as_bytes()));
    let Ok(hdr2) = rec_buf_reader.read_header() else {
        return;
    };
    let Some(Ok(rec_buf)) = rec_buf_reader.record_bufs(&hdr2).next() else {
        return;
    };

    let mut bam_mem = Vec::new();
    {
        let mut bw = noodles::bam::io::Writer::from(Cursor::new(&mut bam_mem));
        if bw.write_alignment_header(&hdr2).is_err()
            || bw.write_alignment_record(&hdr2, &rec_buf).is_err()
        {
            return;
        }
    }
    let mut bam_reader = noodles::bam::io::Reader::from(Cursor::new(&bam_mem));
    let Ok(bhdr) = bam_reader.read_header() else {
        return;
    };
    let mut raw_bam_rec = noodles::bam::Record::default();
    if bam_reader.read_record(&mut raw_bam_rec).ok().unwrap_or(0) == 0 {
        return;
    }
    let mut r_bam = SamRecord::new();
    if r_bam
        .fill_from_alignment_record(&raw_bam_rec, &bhdr)
        .is_err()
    {
        return;
    }
    assert_eq!(
        r_sam.consensus_depth, r_bam.consensus_depth,
        "SAM != BAM consensus_depth"
    );
    assert_eq!(
        r_sam.duplex_both_strands, r_bam.duplex_both_strands,
        "SAM != BAM duplex_both_strands"
    );
    assert_eq!(
        r_sam.consensus_mol_id, r_bam.consensus_mol_id,
        "SAM != BAM consensus_mol_id"
    );
    assert_eq!(
        r_sam.consensus_bases, r_bam.consensus_bases,
        "SAM != BAM consensus_bases"
    );

    // Path 3 & 4 (1/16 gated): disk-backed `BamFeed` and `CramFeed` via `query_region_iter`
    if (ctrl & 0x0f) == 0 {
        clear_bam_caches();
        let Some(temp_dir) = create_fuzz_tempdir() else {
            return;
        };
        let _guard = CacheClearGuard;
        let dir = temp_dir.path();
        let fa_p = dir.join("r204.fa");
        let fai_p = dir.join("r204.fa.fai");
        let mut fa_b = Vec::with_capacity(ref_slice.len() + 8);
        fa_b.extend_from_slice(b">chr1\n");
        fa_b.extend_from_slice(ref_slice);
        fa_b.push(b'\n');
        let fai_s = format!(
            "chr1\t{}\t6\t{}\t{}\n",
            ref_slice.len(),
            ref_slice.len(),
            ref_slice.len() + 1
        );
        if fs::write(&fa_p, &fa_b).is_err() || fs::write(&fai_p, fai_s.as_bytes()).is_err() {
            return;
        }

        let bam_p = dir.join("r204.bam");
        let bai_p = dir.join("r204.bam.bai");
        let write_bam_ok = (|| -> Option<()> {
            let bgzf = noodles::bgzf::io::Writer::new(File::create(&bam_p).ok()?);
            let mut w = noodles::bam::io::Writer::from(bgzf);
            w.write_alignment_header(&hdr2).ok()?;
            let mut idxr = Indexer::<LinearIndex>::new(14, 5)?;
            let svp = w.get_ref().virtual_position();
            w.write_alignment_record(&hdr2, &rec_buf).ok()?;
            let evp = w.get_ref().virtual_position();
            let s = rec_buf.alignment_start()?;
            let e = noodles::core::Position::new(
                s.get() + rec_buf.cigar().alignment_span().max(1) - 1,
            )?;
            idxr.add_record(Some((0, s, e, true)), Chunk::new(svp, evp))
                .ok()?;
            w.try_finish().ok()?;
            noodles::bam::bai::fs::write(&bai_p, &idxr.build(1)).ok()
        })()
        .is_some();

        let cram_p = dir.join("r204.cram");
        let crai_p = dir.join("r204.cram.crai");
        let write_cram_ok = (|| -> Option<()> {
            let fr = noodles::fasta::io::IndexedReader::new(
                BufReader::new(File::open(&fa_p).ok()?),
                noodles::fasta::fai::fs::read(&fai_p).ok()?,
            );
            let repo = noodles::fasta::Repository::new(
                noodles::fasta::repository::adapters::IndexedReader::new(fr),
            );
            let mut cw = noodles::cram::io::writer::Builder::default()
                .set_reference_sequence_repository(repo)
                .build_from_path(&cram_p)
                .ok()?;
            cw.write_alignment_header(&hdr2).ok()?;
            cw.write_alignment_record(&hdr2, &rec_buf).ok()?;
            cw.try_finish(&hdr2).ok()?;
            let crai = noodles::cram::fs::index(&cram_p).ok()?;
            noodles::cram::crai::fs::write(&crai_p, &crai).ok()
        })()
        .is_some();

        if write_bam_ok && write_cram_ok {
            let mut cfg = Config::default();
            cfg.compat = COMPAT_V1_3;
            cfg.reference = fa_p.to_string_lossy().into_owned();
            cfg.flag_filter = 0;
            cfg.samfilter_raw = "0".to_string();
            let mut r_feed = SamRecord::new();
            let mut r_cram = SamRecord::new();
            let got_feed =
                query_region_iter(&bam_p, "chr1", Pos0(0), Pos0(ref_slice.len() as u32), &cfg)
                    .expect("BamFeed open on written fuzz BAM must succeed")
                    .next_into(&mut r_feed)
                    .expect("BamFeed read on written fuzz BAM must succeed");
            let got_cram =
                query_region_iter(&cram_p, "chr1", Pos0(0), Pos0(ref_slice.len() as u32), &cfg)
                    .expect("CRAM open on written fuzz CRAM must succeed")
                    .next_into(&mut r_cram)
                    .expect("CRAM read on written fuzz CRAM must succeed");
            assert!(
                got_feed,
                "BamFeed dropped alignment record after SAM/BAM fixture succeeded"
            );
            assert!(
                got_cram,
                "CRAM reader dropped alignment record after SAM/BAM fixture succeeded"
            );
            assert_eq!(
                r_sam.consensus_depth, r_feed.consensus_depth,
                "SAM != BamFeed consensus_depth"
            );
            assert_eq!(
                r_sam.duplex_both_strands, r_feed.duplex_both_strands,
                "SAM != BamFeed duplex"
            );
            assert_eq!(
                r_sam.consensus_mol_id, r_feed.consensus_mol_id,
                "SAM != BamFeed mol_id"
            );
            assert_eq!(
                r_sam.consensus_bases, r_feed.consensus_bases,
                "SAM != BamFeed consensus_bases"
            );

            assert_eq!(
                r_sam.consensus_depth, r_cram.consensus_depth,
                "SAM != CRAM consensus_depth"
            );
            assert_eq!(
                r_sam.duplex_both_strands, r_cram.duplex_both_strands,
                "SAM != CRAM duplex"
            );
            assert_eq!(
                r_sam.consensus_mol_id, r_cram.consensus_mol_id,
                "SAM != CRAM mol_id"
            );
            assert_eq!(
                r_sam.consensus_bases, r_cram.consensus_bases,
                "SAM != CRAM consensus_bases"
            );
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
            3 => Some(WorkflowPreset::Ultima),
            _ => None,
        };
    }

    exercise_dup_key_switches(&config, ctrl);
    exercise_issue204_four_path_consensus_parity(ctrl, mask64, sam_payload);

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
