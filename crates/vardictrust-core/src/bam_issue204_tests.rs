//! Issue #204 (`Switch 42` `consensus_bam_compat`) regression tests: chronological `@PG` `PP:`
//! orientation walk, decoupled `--tags-to-reverse` / `--tags-to-revcomp`, `-R` filter XOR,
//! outer hard-clip per-base slicing, and `SAMv1 §1.5` duplicate aux-tag invalidation.
//!
//! Real-data provenance: ENA `PRJNA412416` `SRR6109255` (`PF1` CRISPR-DS *TP53* duplex,
//! `fgumi 0.9.0` `duplex` → `bwa mem -Y` → `zipper` → `filter --reverse-per-base-tags`) read
//! `PF1:54791` (`chr17:7673988`, `289M`, verbatim `ad`/`bd`/`ae`/`be`/`ac`/`bc`).

use super::tests::{
    write_indexed_bam_and_cram_from_bufs, SRR6109255_CHR17_TP53_REF_WIN_SEQ,
    SRR6109255_CHR17_TP53_REF_WIN_START1, SRR6109255_PF1_54791_SAM_LINE,
};
use super::*;
use crate::config::Config;

const CONTIG_LEN: usize = 7_674_500;

const BWA_RG: &str =
    "@PG\tID:bwa\tPN:bwa\tVN:0.7.19-r1273\tCL:bwa mem -R '@RG\\tID:A\\tSM:PF1' -Y -t 4 ref.fa -";
const ZIP_UNREV: &str =
    "@PG\tID:fgumi.1\tPN:fgumi\tVN:0.9.0\tCL:fgumi zipper -i /dev/stdin -u u.bam -r ref.fa -o m.bam\tPP:bwa";
const ZIP_REV: &str = "@PG\tID:fgumi.1\tPN:fgumi\tVN:0.9.0\tCL:fgumi zipper -i /dev/stdin -u u.bam --tags-to-reverse Consensus --tags-to-revcomp Consensus -o m.bam\tPP:bwa";
const FILTER_R: &str = "@PG\tID:fgumi.2\tPN:fgumi\tVN:0.9.0\tCL:fgumi filter --threads 4 -i m.bam -o f.bam -r ref.fa --min-reads 2,1,1 --reverse-per-base-tags\tPP:fgumi.1";
const FILTER_NO_R: &str = "@PG\tID:fgumi.2\tPN:fgumi\tVN:0.9.0\tCL:fgumi filter --threads 4 -i m.bam -o f.bam -r ref.fa --min-reads 2,1,1\tPP:fgumi.1";

fn header_with_pg(pg_lines: &[&str]) -> noodles::sam::Header {
    let mut src =
        format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{CONTIG_LEN}\n@RG\tID:A\tSM:PF1\n");
    for l in pg_lines {
        src.push_str(l);
        src.push('\n');
    }
    let mut reader = noodles::sam::io::Reader::new(std::io::Cursor::new(src.into_bytes()));
    reader.read_header().unwrap()
}

fn orient(pg_lines: &[&str]) -> (bool, bool, bool) {
    let o = detect_pg_consensus_orientation(&header_with_pg(pg_lines));
    (
        o.arrays_unreversed,
        o.seq_tags_unrevcomped,
        o.has_explicit_signal,
    )
}

fn pg(id: &str, pp: Option<&str>, pn: &str, cl: &str) -> String {
    match pp {
        Some(pp) => format!("@PG\tID:{id}\tPN:{pn}\tCL:{cl}\tPP:{pp}"),
        None => format!("@PG\tID:{id}\tPN:{pn}\tCL:{cl}"),
    }
}

#[test]
fn issue204_pg_absent_and_bwa_r_read_group_never_collides() {
    assert_eq!(orient(&[]), (false, false, false));
    assert_eq!(orient(&[BWA_RG]), (false, false, false));
    // `bwa mem -R` / `samtools view -R` after an un-reversed zipper must not flip orientation.
    let sam_r = pg(
        "samtools",
        Some("fgumi.1"),
        "samtools",
        "samtools view -R rg.txt -b m.bam",
    );
    assert_eq!(orient(&[BWA_RG, ZIP_UNREV, &sam_r]), (true, true, true));
    let bwa_after = pg(
        "bwa.1",
        Some("fgumi.1"),
        "bwa",
        "bwa mem -R '@RG\\tID:1' ref.fa -",
    );
    assert_eq!(orient(&[BWA_RG, ZIP_UNREV, &bwa_after]), (true, true, true));
}

#[test]
fn issue204_pg_zipper_tags_to_reverse_and_revcomp_variants() {
    // Staged real SRR6109255 / SampleA_QGN1 topology: un-reversed zipper + `filter -R` → genomic.
    assert_eq!(orient(&[BWA_RG, ZIP_UNREV, FILTER_R]), (false, false, true));
    // Properly reversed zipper + filter without `-R` → genomic (old code: un-reversed).
    assert_eq!(
        orient(&[BWA_RG, ZIP_REV, FILTER_NO_R]),
        (false, false, true)
    );
    let cases: [(&str, &str, (bool, bool, bool)); 11] = [
        (
            "fgumi",
            "/opt/conda/bin/fgumi --threads 4 zipper --tags-to-reverse consensus --tags-to-revcomp CONSENSUS -i x",
            (false, false, true),
        ),
        (
            "fgumi",
            "fgumi zipper --tags-to-reverse cd,ce,ad,bd,ae,be --tags-to-revcomp ac,bc -i x",
            (false, false, true),
        ),
        ("fgumi", "fgumi zipper --tags-to-reverse=ce -i x", (false, true, true)),
        ("fgumi", "fgumi zipper --tags-to-reverse Consensus -i x", (false, true, true)),
        ("fgumi", "fgumi zipper --tags-to-revcomp Consensus -i x", (true, false, true)),
        ("fgumi", "fgumi zipper --tags-to-reverse aq,bq -i x", (true, true, true)),
        (
            "fgbio",
            "java -Xmx4g -jar /opt/fgbio.jar ZipperBams --input in.bam --unmapped u.bam --ref r.fa --tags-to-reverse Consensus --tags-to-revcomp Consensus",
            (false, false, true),
        ),
        (
            "fgbio",
            "fgbio ZipperBams --tags-to-reverse ce ae be --tags-to-revcomp ac bc --output o.bam",
            (false, false, true),
        ),
        ("fgbio", "fgbio ZipperBams --input in.bam --output o.bam", (true, true, true)),
        // Non-zipper fgumi subcommands carrying a `zipper` token later are ignored.
        ("fgumi", "fgumi duplex --threads 4 -i grouped.bam -o zipper", (false, false, false)),
        // A `ZipperBams` read-group *value* inside a quoted `bwa -R` token is not a tool token.
        ("bwa", "bwa mem -R '@RG\\tID:ZipperBams' ref.fa -", (false, false, false)),
    ];
    for (pn, cl, want) in &cases {
        let line = pg("p", None, pn, cl);
        assert_eq!(orient(&[&line]), *want, "{cl}");
    }
}

#[test]
fn issue204_pg_realign_and_runall_realign_are_genomic() {
    assert_eq!(
        orient(&[&pg("fgumi", None, "fgumi", "fgumi realign -i x -o y")]),
        (false, false, true)
    );
    assert_eq!(
        orient(&[
            BWA_RG,
            ZIP_UNREV,
            &pg(
                "fgumi.2",
                Some("fgumi.1"),
                "fgumi",
                "fgumi realign -i m.bam -o r.bam"
            ),
        ]),
        (false, false, true)
    );
    assert_eq!(
        orient(&[&pg("fgumi", None, "fgumi", "fgumi runall --realign -i x")]),
        (false, false, true)
    );
    assert_eq!(
        orient(&[&pg(
            "fgumi",
            None,
            "fgumi",
            "fgumi runall --realign=false -i x"
        )]),
        (false, false, false)
    );
    assert_eq!(
        orient(&[&pg("fgumi", None, "fgumi", "fgumi runall -i x")]),
        (false, false, false)
    );
}

#[test]
fn issue204_pg_filter_default_false_short_r_and_xor_double_reversal() {
    let fcr_unrev = pg(
        "fgbio.1",
        None,
        "fgbio",
        "fgbio ZipperBams --input in.bam --output z.bam",
    );
    let fcr = |args: &str| {
        pg(
            "fgbio.2",
            Some("fgbio.1"),
            "fgbio",
            &format!("fgbio FilterConsensusReads --input z.bam --output f.bam {args}"),
        )
    };
    // Default (`-R` omitted) leaves orientation unchanged (old code inverted this to `false`).
    assert_eq!(
        orient(&[&fcr_unrev, &fcr("--min-reads 1")]),
        (true, true, true)
    );
    for on in [
        "-R",
        "-R true",
        "-R=true",
        "--reverse-per-base-tags",
        "--reverse-per-base-tags=true",
        "--reverse-per-base-tags true",
    ] {
        assert_eq!(
            orient(&[&fcr_unrev, &fcr(on)]),
            (false, false, true),
            "{on}"
        );
    }
    for off in [
        "--reverse-per-base-tags=false",
        "--reverse-per-base-tags=0",
        "-R false",
        "-R=0",
    ] {
        assert_eq!(
            orient(&[&fcr_unrev, &fcr(off)]),
            (true, true, true),
            "{off}"
        );
    }
    // `zipper --tags-to-reverse/--tags-to-revcomp Consensus` + `filter -R`: XOR double reversal.
    assert_eq!(orient(&[BWA_RG, ZIP_REV, FILTER_R]), (true, true, true));
    let zip_split = pg(
        "fgumi.1",
        Some("bwa"),
        "fgumi",
        "fgumi zipper --tags-to-reverse Consensus -i x",
    );
    assert_eq!(orient(&[BWA_RG, &zip_split, FILTER_R]), (true, false, true));
    // `filter -R` without a preceding zipper → genomic.
    assert_eq!(
        orient(&[&pg("f", None, "fgumi", "fgumi filter -R -i x -o y")]),
        (false, false, true)
    );
    // Lower-case `-r <ref>` never matches `-R`.
    assert_eq!(
        orient(&[
            BWA_RG,
            ZIP_UNREV,
            &pg(
                "fgumi.2",
                Some("fgumi.1"),
                "fgumi",
                "fgumi filter -r ref.fa -i x"
            ),
        ]),
        (true, true, true)
    );
}

#[test]
fn issue204_pg_pp_chain_order_survives_reversed_header_lines() {
    for (zip, want) in [
        (ZIP_UNREV, (false, false, true)),
        (ZIP_REV, (true, true, true)),
    ] {
        assert_eq!(orient(&[BWA_RG, zip, FILTER_R]), want);
        // Reversed `@PG` line order linked via `PP:` (old code walked appearance order and
        // applied `filter -R` before `zipper`).
        assert_eq!(orient(&[FILTER_R, zip, BWA_RG]), want);
        assert_eq!(orient(&[zip, FILTER_R, BWA_RG]), want);
    }
}

#[test]
fn issue204_pg_chronological_order_is_cycle_safe() {
    let (a, b, c): (&[u8], &[u8], &[u8]) = (b"a", b"b", b"c");
    assert_eq!(
        pg_chronological_order(&[a, b, c], &[None, Some(a), Some(b)]),
        vec![0, 1, 2]
    );
    assert_eq!(
        pg_chronological_order(&[c, b, a], &[Some(b), Some(a), None]),
        vec![2, 1, 0]
    );
    let mut cyc = pg_chronological_order(&[a, b], &[Some(b), Some(a)]);
    cyc.sort_unstable();
    assert_eq!(cyc, vec![0, 1]);
    assert_eq!(pg_chronological_order(&[a], &[Some(a)]), vec![0]);
    assert_eq!(pg_chronological_order(&[a], &[Some(b"zz")]), vec![0]);
    assert_eq!(pg_chronological_order(&[], &[]), Vec::<usize>::new());
}

// ---------------------------------------------------------------------------------------------
// Hard-clipped per-base slicing (Defect 3) across BAM and CRAM
// ---------------------------------------------------------------------------------------------

const PER_BASE_NUMERIC: [&str; 6] = ["ad", "bd", "ae", "be", "cd", "ce"];
const PER_BASE_SEQ: [&str; 2] = ["ac", "bc"];

fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'T' => 'A',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'N',
        })
        .collect()
}

#[derive(Clone, Copy)]
struct Projection<'a> {
    name: &'a str,
    flag: u16,
    lead: usize,
    trail: usize,
    /// Slice per-base tags to the hard-clipped `SEQ` length (`raw_len == seq_len`).
    slice_tags: bool,
    /// Convert per-base tags to un-reversed sequencing order (`0x10` `fgumi zipper` defaults).
    unrev: bool,
    drop_seq_tags: bool,
}

/// Projects the real `PF1:54791` duplex read onto an outer hard-clipped alignment
/// (`{lead}H{m}M{trail}H`), mirroring supplementary alignments written without `bwa mem -Y`.
fn project(p: Projection<'_>) -> String {
    let src: Vec<&str> = SRR6109255_PF1_54791_SAM_LINE.split('\t').collect();
    let seq = src[9];
    let qual = src[10];
    let n = seq.len();
    let m = n - p.lead - p.trail;
    let pos: usize = src[3].parse::<usize>().unwrap() + p.lead;
    let mut cigar = String::new();
    if p.lead > 0 {
        cigar.push_str(&format!("{}H", p.lead));
    }
    cigar.push_str(&format!("{m}M"));
    if p.trail > 0 {
        cigar.push_str(&format!("{}H", p.trail));
    }
    let mut cols: Vec<String> = vec![
        p.name.to_string(),
        p.flag.to_string(),
        "chr17".to_string(),
        pos.to_string(),
        "60".to_string(),
        cigar,
        "*".to_string(),
        "0".to_string(),
        "0".to_string(),
        seq[p.lead..n - p.trail].to_string(),
        qual[p.lead..n - p.trail].to_string(),
    ];
    for t in &src[11..] {
        let key = &t[..2];
        if PER_BASE_NUMERIC.contains(&key) {
            let (prefix, vals) = t.split_at(t.find(',').unwrap());
            let mut v: Vec<&str> = vals[1..].split(',').collect();
            if p.slice_tags {
                v = v[p.lead..n - p.trail].to_vec();
            }
            if p.unrev {
                v.reverse();
            }
            cols.push(format!("{prefix},{}", v.join(",")));
        } else if PER_BASE_SEQ.contains(&key) {
            if p.drop_seq_tags {
                continue;
            }
            let mut s = t[5..].to_string();
            if p.slice_tags {
                s = s[p.lead..n - p.trail].to_string();
            }
            if p.unrev {
                s = revcomp(&s);
            }
            cols.push(format!("{key}:Z:{s}"));
        } else if ["MD", "MC", "MQ", "ms", "AS", "XS", "UQ", "aq", "bq", "RG"].contains(&key) {
            // `RG` is dropped because the `noodles` CRAM writer re-emits it from the read-group
            // field (a synthetic `SAMv1 §1.5` duplicate that `samtools`-written CRAMs never carry).
            continue;
        } else {
            cols.push((*t).to_string());
        }
    }
    cols.join("\t")
}

fn decode_bam_and_cram(
    dir: &Path,
    stem: &str,
    pg_lines: &[&str],
    sam_lines: &[String],
) -> (Vec<SamRecord>, Vec<SamRecord>) {
    let mut src =
        format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{CONTIG_LEN}\n@RG\tID:A\tSM:PF1\n");
    for l in pg_lines {
        src.push_str(l);
        src.push('\n');
    }
    let mut sorted: Vec<&String> = sam_lines.iter().collect();
    sorted.sort_by_key(|l| l.split('\t').nth(3).unwrap().parse::<usize>().unwrap());
    for l in sorted {
        src.push_str(l);
        src.push('\n');
    }
    let mut reader = noodles::sam::io::Reader::new(std::io::Cursor::new(src.into_bytes()));
    let header = reader.read_header().unwrap();
    let rec_bufs: Vec<_> = reader
        .records()
        .map(|r| {
            noodles::sam::alignment::RecordBuf::try_from_alignment_record(&header, &r.unwrap())
                .unwrap()
        })
        .collect();
    let mut chr17_seq = vec![b'N'; CONTIG_LEN];
    let win0 = SRR6109255_CHR17_TP53_REF_WIN_START1 - 1;
    chr17_seq[win0..win0 + SRR6109255_CHR17_TP53_REF_WIN_SEQ.len()]
        .copy_from_slice(SRR6109255_CHR17_TP53_REF_WIN_SEQ);
    let (ref_fa, bam_path, cram_path) =
        write_indexed_bam_and_cram_from_bufs(dir, stem, "chr17", &chr17_seq, &header, &rec_bufs);
    let cfg = Config {
        reference: ref_fa.to_str().unwrap().to_string(),
        ..Config::default()
    };
    let bam = query_region(&bam_path, "chr17", Pos0(7_673_980), Pos0(7_674_300), &cfg).unwrap();
    let cram = query_region(&cram_path, "chr17", Pos0(7_673_980), Pos0(7_674_300), &cfg).unwrap();
    assert_eq!(bam.len(), sam_lines.len());
    (bam, cram)
}

fn rec_named<'a>(recs: &'a [SamRecord], name: &str) -> &'a SamRecord {
    recs.iter()
        .find(|r| r.name == name.as_bytes())
        .unwrap_or_else(|| panic!("missing {name}"))
}

/// Asserts per-qpos equivalence of `clipped` (hard-clipped by `lead`) to `full`'s `qpos + lead`.
fn assert_clipped_matches_full(
    clipped: &SamRecord,
    full: &SamRecord,
    lead: usize,
    check_duplex: bool,
) {
    let cl = clipped.sequence.len();
    let fl = full.sequence.len();
    let (c, f) = (&clipped.consensus_bases, &full.consensus_bases);
    for q in 0..cl {
        let fq = q + lead;
        assert_eq!(c.ad_at(q, cl), f.ad_at(fq, fl), "ad q={q}");
        assert_eq!(c.bd_at(q, cl), f.bd_at(fq, fl), "bd q={q}");
        assert_eq!(c.ae_at(q, cl), f.ae_at(fq, fl), "ae q={q}");
        assert_eq!(c.be_at(q, cl), f.be_at(fq, fl), "be q={q}");
        if check_duplex {
            assert_eq!(
                c.is_base_duplex_confirmed(q, cl),
                f.is_base_duplex_confirmed(fq, fl),
                "duplex q={q}"
            );
        }
    }
}

#[test]
fn issue204_hard_clipped_per_base_slicing_bam_and_cram_genomic_topology() {
    let (lead, trail) = (7usize, 3usize);
    let base = Projection {
        name: "",
        flag: 0,
        lead: 0,
        trail: 0,
        slice_tags: false,
        unrev: false,
        drop_seq_tags: false,
    };
    let full = project(Projection {
        name: "full",
        ..base
    });
    let hc_fwd = project(Projection {
        name: "hc_fwd",
        lead,
        trail,
        ..base
    });
    let trim_fwd = project(Projection {
        name: "trim_fwd",
        lead,
        trail,
        slice_tags: true,
        ..base
    });
    let hc_rev = project(Projection {
        name: "hc_rev",
        flag: 16,
        lead,
        trail,
        ..base
    });
    let hc_rev_simplex = project(Projection {
        name: "hc_rev_simplex",
        flag: 16,
        lead,
        trail,
        drop_seq_tags: true,
        ..base
    });
    // Mixed lengths: `bd` sliced to `seq_len` while `ad` spans `full_len`.
    let bad_mixed = {
        let sliced = project(Projection {
            name: "bad_mixed",
            lead,
            trail,
            slice_tags: true,
            ..base
        });
        let full_ad = hc_fwd.split('\t').find(|t| t.starts_with("ad:B:")).unwrap();
        sliced
            .split('\t')
            .map(|t| if t.starts_with("ad:B:") { full_ad } else { t })
            .collect::<Vec<_>>()
            .join("\t")
    };
    // Un-clipped read with an oversized `ad` (old code silently truncated it).
    let bad_long = project(Projection {
        name: "bad_long",
        ..base
    })
    .split('\t')
    .map(|t| {
        if t.starts_with("ad:B:") {
            format!("{t},16,16,16")
        } else {
            t.to_string()
        }
    })
    .collect::<Vec<_>>()
    .join("\t");
    // Hard-clipped read whose tags (287) match neither `seq_len` (279) nor `full_len` (289).
    let bad_wrong_len = project(Projection {
        name: "bad_wrong_len",
        lead,
        trail,
        ..base
    })
    .split('\t')
    .enumerate()
    .map(|(i, t)| {
        let key = t.get(..2).unwrap_or("");
        if i >= 11 && PER_BASE_NUMERIC.contains(&key) {
            let mut v: Vec<&str> = t.split(',').collect();
            v.truncate(v.len() - 2);
            v.join(",")
        } else if i >= 11 && PER_BASE_SEQ.contains(&key) {
            t[..t.len() - 2].to_string()
        } else {
            t.to_string()
        }
    })
    .collect::<Vec<_>>()
    .join("\t");

    let dir = tempfile::tempdir().unwrap();
    let lines = vec![
        full,
        hc_fwd,
        trim_fwd,
        hc_rev,
        hc_rev_simplex,
        bad_mixed,
        bad_long,
        bad_wrong_len,
    ];
    let (bam, cram) = decode_bam_and_cram(
        dir.path(),
        "hc_genomic",
        &[BWA_RG, ZIP_UNREV, FILTER_R],
        &lines,
    );
    assert_eq!(bam, cram, "BAM == CRAM (Issue #204 hard-clip slicing)");

    let full = rec_named(&bam, "full");
    let hc_fwd = rec_named(&bam, "hc_fwd");
    let trim_fwd = rec_named(&bam, "trim_fwd");
    assert_eq!(hc_fwd.sequence.len(), 279);
    assert_eq!(hc_fwd.consensus_bases, trim_fwd.consensus_bases);
    assert_eq!(hc_fwd.consensus_bases.cd_len(), None);
    assert_clipped_matches_full(hc_fwd, full, lead, true);
    // Real `ae[42] = 1` vs `ad = 16` (5% error ceiling) → genomic qpos 42 is NOT duplex-confirmed,
    // i.e. hard-clipped qpos 35; a silent `.take(seq_len)` would have read `full[35]` (confirmed).
    assert!(!full.consensus_bases.is_base_duplex_confirmed(42, 289));
    assert!(full.consensus_bases.is_base_duplex_confirmed(35, 289));
    assert!(!hc_fwd.consensus_bases.is_base_duplex_confirmed(35, 279));
    assert!(hc_fwd.duplex_both_strands);

    for name in ["hc_rev", "hc_rev_simplex"] {
        let r = rec_named(&bam, name);
        assert!(!r.consensus_bases.is_reverse_indexed(), "{name}");
        assert!(!r.consensus_bases.is_seq_reverse_indexed(), "{name}");
        assert_clipped_matches_full(r, full, lead, name == "hc_rev");
    }

    for name in ["bad_mixed", "bad_long", "bad_wrong_len"] {
        let r = rec_named(&bam, name);
        assert_eq!(r.consensus_bases.present_mask(), 0, "{name}");
        assert!(
            !r.duplex_both_strands,
            "{name}: invalid per-base lengths must not fall back to scalar aD/bD"
        );
        assert_eq!(r.consensus_depth, std::num::NonZeroU32::new(46), "{name}");
        assert!(r.consensus_mol_id.is_some(), "{name}");
    }
}

#[test]
fn issue204_hard_clipped_unreversed_zipper_0x10_slicing_bam_and_cram() {
    let (lead, trail) = (7usize, 3usize);
    let base = Projection {
        name: "",
        flag: 16,
        lead: 0,
        trail: 0,
        slice_tags: false,
        unrev: true,
        drop_seq_tags: false,
    };
    let genomic_full = project(Projection {
        name: "genomic_full",
        flag: 0,
        unrev: false,
        ..base
    });
    let full_unrev = project(Projection {
        name: "full_unrev",
        ..base
    });
    let hc_unrev = project(Projection {
        name: "hc_unrev",
        lead,
        trail,
        ..base
    });
    let trim_unrev = project(Projection {
        name: "trim_unrev",
        lead,
        trail,
        slice_tags: true,
        ..base
    });
    let hc_unrev_simplex = project(Projection {
        name: "hc_unrev_simplex",
        lead,
        trail,
        drop_seq_tags: true,
        ..base
    });
    let dir = tempfile::tempdir().unwrap();
    let lines = vec![
        genomic_full,
        full_unrev,
        hc_unrev,
        trim_unrev,
        hc_unrev_simplex,
    ];
    let (bam, cram) = decode_bam_and_cram(dir.path(), "hc_unrev", &[BWA_RG, ZIP_UNREV], &lines);
    assert_eq!(
        bam, cram,
        "BAM == CRAM (Issue #204 un-reversed hard-clip slicing)"
    );

    let genomic_full = rec_named(&bam, "genomic_full");
    let full_unrev = rec_named(&bam, "full_unrev");
    assert!(full_unrev.consensus_bases.is_reverse_indexed());
    assert_clipped_matches_full(full_unrev, genomic_full, 0, true);
    for name in ["hc_unrev", "trim_unrev", "hc_unrev_simplex"] {
        let r = rec_named(&bam, name);
        assert!(r.consensus_bases.is_reverse_indexed(), "{name}");
        assert_clipped_matches_full(r, genomic_full, lead, name != "hc_unrev_simplex");
        assert_clipped_matches_full(r, full_unrev, lead, name != "hc_unrev_simplex");
    }
    assert_eq!(
        rec_named(&bam, "hc_unrev").consensus_bases,
        rec_named(&bam, "trim_unrev").consensus_bases
    );
}

#[test]
fn issue204_split_tags_to_reverse_keeps_numeric_arrays_on_pg() {
    // `--tags-to-revcomp Consensus` only: numeric arrays stay un-reversed (sequencing order) while
    // `ac`/`bc` are genomic; `ac`/`bc` strand voting must not flip the numeric arrays.
    let zip_revcomp_only = pg(
        "fgumi.1",
        Some("bwa"),
        "fgumi",
        "fgumi zipper --tags-to-revcomp Consensus -i x",
    );
    let src: Vec<&str> = SRR6109255_PF1_54791_SAM_LINE.split('\t').collect();
    let line = {
        let mut cols: Vec<String> = src.iter().map(|s| (*s).to_string()).collect();
        cols.retain(|c| !c.starts_with("RG:Z:"));
        cols[0] = "split_0x10".to_string();
        cols[1] = "16".to_string();
        cols[6] = "*".to_string();
        cols[7] = "0".to_string();
        cols[8] = "0".to_string();
        for c in cols.iter_mut().skip(11) {
            let key = c[..2].to_string();
            if PER_BASE_NUMERIC.contains(&key.as_str()) {
                let (prefix, vals) = c.split_at(c.find(',').unwrap());
                let mut v: Vec<&str> = vals[1..].split(',').collect();
                v.reverse();
                *c = format!("{prefix},{}", v.join(","));
            }
        }
        cols.join("\t")
    };
    let genomic = {
        let mut cols: Vec<String> = src.iter().map(|s| (*s).to_string()).collect();
        cols.retain(|c| !c.starts_with("RG:Z:"));
        cols[0] = "genomic".to_string();
        cols[1] = "0".to_string();
        cols[6] = "*".to_string();
        cols[7] = "0".to_string();
        cols[8] = "0".to_string();
        cols.join("\t")
    };
    let dir = tempfile::tempdir().unwrap();
    let (bam, cram) = decode_bam_and_cram(
        dir.path(),
        "split",
        &[BWA_RG, &zip_revcomp_only],
        &[line, genomic],
    );
    assert_eq!(bam, cram);
    let r = rec_named(&bam, "split_0x10");
    let g = rec_named(&bam, "genomic");
    assert!(r.consensus_bases.is_reverse_indexed());
    assert!(!r.consensus_bases.is_seq_reverse_indexed());
    assert_clipped_matches_full(r, g, 0, true);
}

// ---------------------------------------------------------------------------------------------
// `SAMv1 §1.5` duplicate aux tags (Defect 4)
// ---------------------------------------------------------------------------------------------

#[test]
fn issue204_duplicate_aux_tags_single_warning_and_full_invalidation_bam_and_cram() {
    use noodles::sam::alignment::io::Write as _;

    let base: Vec<String> = SRR6109255_PF1_54791_SAM_LINE
        .split('\t')
        .map(String::from)
        .collect();
    let mk = |name: &str, extra: &[&str]| -> String {
        let mut cols = base.clone();
        cols[0] = name.to_string();
        cols[1] = "0".to_string();
        cols[6] = "*".to_string();
        cols[7] = "0".to_string();
        cols[8] = "0".to_string();
        cols.retain(|c| !c.starts_with("RG:Z:"));
        cols.extend(extra.iter().map(|s| (*s).to_string()));
        cols.join("\t")
    };
    let ad_field = base
        .iter()
        .find(|t| t.starts_with("ad:B:"))
        .unwrap()
        .clone();
    // (name, extra tags, expected warning events, consensus invalidated)
    let cases: Vec<(&str, Vec<&str>, usize, bool)> = vec![
        ("clean", vec![], 0, false),
        ("dup_ad", vec![ad_field.as_str()], 1, true),
        ("dup_rx", vec!["RX:Z:AAAAAAAAAA-CCCCCCCCCC"], 1, true),
        ("dup_xs", vec!["XS:i:5"], 1, false),
        ("dup_nm_and_cd", vec!["NM:i:1", "cD:i:46"], 1, true),
    ];
    let lines: Vec<String> = cases.iter().map(|(n, e, _, _)| mk(n, e)).collect();

    let dir = tempfile::tempdir().unwrap();
    let mut chr17_seq = vec![b'N'; CONTIG_LEN];
    let win0 = SRR6109255_CHR17_TP53_REF_WIN_START1 - 1;
    chr17_seq[win0..win0 + SRR6109255_CHR17_TP53_REF_WIN_SEQ.len()]
        .copy_from_slice(SRR6109255_CHR17_TP53_REF_WIN_SEQ);
    let ref_fa = dir.path().join("dup.fa");
    let ref_fai = dir.path().join("dup.fa.fai");
    {
        let mut fa = b">chr17\n".to_vec();
        fa.extend_from_slice(&chr17_seq);
        fa.push(b'\n');
        std::fs::write(&ref_fa, fa).unwrap();
        std::fs::write(
            &ref_fai,
            format!("chr17\t{CONTIG_LEN}\t7\t{CONTIG_LEN}\t{}\n", CONTIG_LEN + 1),
        )
        .unwrap();
    }
    let sam_txt = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{CONTIG_LEN}\n@RG\tID:A\tSM:PF1\n{BWA_RG}\n{ZIP_UNREV}\n{FILTER_R}\n{}\n",
        lines.join("\n")
    );
    let mut sam_reader = noodles::sam::io::Reader::new(std::io::Cursor::new(sam_txt.as_bytes()));
    let header = sam_reader.read_header().unwrap();
    let raw_recs: Vec<noodles::sam::Record> = sam_reader.records().map(Result::unwrap).collect();

    // SAM path (`fill_from_alignment_record_with_methylation`): one warning event per record.
    for (rec, (name, _, want_events, _)) in raw_recs.iter().zip(&cases) {
        DUP_AUX_TAG_WARN_EVENTS.with(|c| c.set(0));
        let _ = SamRecord::from_alignment_record(rec, &header).unwrap();
        assert_eq!(
            DUP_AUX_TAG_WARN_EVENTS.with(std::cell::Cell::get),
            *want_events,
            "SAM {name}"
        );
    }

    let bam_path = dir.path().join("dup.bam");
    {
        let mut bw = noodles::bam::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
        bw.write_header(&header).unwrap();
        for r in &raw_recs {
            bw.write_alignment_record(&header, r).unwrap();
        }
        bw.try_finish().unwrap();
        let noodles::bam::Index::Bai(bai) = noodles::bam::fs::index(&bam_path).unwrap() else {
            panic!("expected BAI");
        };
        noodles::bam::bai::fs::write(bam_path.with_extension("bam.bai"), &bai).unwrap();
    }
    let cram_path = dir.path().join("dup.cram");
    {
        let fasta_reader = noodles::fasta::io::IndexedReader::new(
            std::io::BufReader::new(std::fs::File::open(&ref_fa).unwrap()),
            noodles::fasta::fai::fs::read(&ref_fai).unwrap(),
        );
        let repo = noodles::fasta::Repository::new(
            noodles::fasta::repository::adapters::IndexedReader::new(fasta_reader),
        );
        let mut cw = noodles::cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repo)
            .build_from_path(&cram_path)
            .unwrap();
        cw.write_alignment_header(&header).unwrap();
        for r in &raw_recs {
            cw.write_alignment_record(&header, r).unwrap();
        }
        cw.try_finish(&header).unwrap();
        let crai = noodles::cram::fs::index(&cram_path).unwrap();
        noodles::cram::crai::fs::write(cram_path.with_extension("cram.crai"), &crai).unwrap();
    }

    // Raw BAM path (`fill_from_bam_record` + raw consensus scanner): exactly one warning per record.
    let mut bam_reader = noodles::bam::io::Reader::new(std::fs::File::open(&bam_path).unwrap());
    let bam_header = bam_reader.read_header().unwrap();
    let mut direct = Vec::new();
    for (res, (name, _, want_events, _)) in bam_reader.records().zip(&cases) {
        let rec = res.unwrap();
        DUP_AUX_TAG_WARN_EVENTS.with(|c| c.set(0));
        let mut out = SamRecord::new();
        out.fill_from_bam_record(&rec, &bam_header).unwrap();
        assert_eq!(
            DUP_AUX_TAG_WARN_EVENTS.with(std::cell::Cell::get),
            *want_events,
            "BAM {name}"
        );
        direct.push(out);
    }

    let cfg = Config {
        reference: ref_fa.to_str().unwrap().to_string(),
        ..Config::default()
    };
    let bam = query_region(&bam_path, "chr17", Pos0(7_673_980), Pos0(7_674_300), &cfg).unwrap();
    DUP_AUX_TAG_WARN_EVENTS.with(|c| c.set(0));
    let cram = query_region(&cram_path, "chr17", Pos0(7_673_980), Pos0(7_674_300), &cfg).unwrap();
    let total_events: usize = cases.iter().map(|c| c.2).sum();
    assert_eq!(
        DUP_AUX_TAG_WARN_EVENTS.with(std::cell::Cell::get),
        total_events,
        "CRAM"
    );
    assert_eq!(bam, cram, "BAM == CRAM duplicate aux-tag handling");
    assert_eq!(bam, direct, "BamFeed == fill_from_bam_record");

    for (name, _, _, invalidated) in &cases {
        let r = rec_named(&bam, name);
        if *invalidated {
            assert_eq!(r.consensus_depth, None, "{name}");
            assert!(!r.duplex_both_strands, "{name}");
            assert_eq!(r.consensus_mol_id, None, "{name}");
            assert_eq!(r.consensus_bases.present_mask(), 0, "{name}");
        } else {
            assert_eq!(r.consensus_depth, std::num::NonZeroU32::new(46), "{name}");
            assert!(r.duplex_both_strands, "{name}");
            assert!(r.consensus_mol_id.is_some(), "{name}");
            assert_ne!(r.consensus_bases.present_mask(), 0, "{name}");
        }
    }
}
