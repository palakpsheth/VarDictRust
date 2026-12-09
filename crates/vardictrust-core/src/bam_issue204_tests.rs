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

fn orient(pg_lines: &[&str]) -> (u8, bool) {
    let o = detect_pg_consensus_orientation(&header_with_pg(pg_lines));
    (o.unreversed_mask, o.has_explicit_signal)
}

fn pg(id: &str, pp: Option<&str>, pn: &str, cl: &str) -> String {
    match pp {
        Some(pp) => format!("@PG\tID:{id}\tPN:{pn}\tCL:{cl}\tPP:{pp}"),
        None => format!("@PG\tID:{id}\tPN:{pn}\tCL:{cl}"),
    }
}

#[test]
fn issue204_pg_absent_and_bwa_r_read_group_never_collides() {
    assert_eq!(orient(&[]), (0, false));
    assert_eq!(orient(&[BWA_RG]), (0, false));
    // `bwa mem -R` / `samtools view -R` / non-fgbio paths ending in `ZipperBams` or
    // `FilterConsensusReads` must never flip orientation or match as fgbio.
    for (id, pn, cl) in [
        ("samtools", "samtools", "samtools view -R rg.txt -b m.bam"),
        ("bwa.1", "bwa", "bwa mem -R '@RG\\tID:1' ref.fa -"),
        (
            "samtools.1",
            "samtools",
            "samtools sort -T /tmp/ZipperBams -o out.bam in.bam",
        ),
        (
            "samtools.2",
            "samtools",
            "samtools view -o /work/FilterConsensusReads -R rg.txt in.bam",
        ),
        (
            "picard",
            "picard",
            "java -jar /opt/picard.jar SortSam -O /tmp/ZipperBams",
        ),
        (
            "fgbio.other",
            "fgbio",
            "fgbio --async-io CallDuplexConsensusReads -i in.bam -o ZipperBams",
        ),
        (
            "fgbio.tmp",
            "fgbio",
            "fgbio --tmp-dir /tmp/ZipperBams CallDuplexConsensusReads -i in.bam",
        ),
        (
            "fgumi.bool",
            "fgumi",
            "fgumi --async-io duplex -i in.bam -o zipper",
        ),
    ] {
        let step = pg(id, Some("fgumi.1"), pn, cl);
        assert_eq!(
            orient(&[BWA_RG, ZIP_UNREV, &step]),
            (CONS_ALL_BITS, true),
            "after ZIP_UNREV: {cl}"
        );
        let after_rev = pg(id, Some("fgumi.1"), pn, cl);
        assert_eq!(
            orient(&[BWA_RG, ZIP_REV, &after_rev]),
            (0, true),
            "after ZIP_REV: {cl}"
        );
    }
}

#[test]
fn issue204_pg_zipper_tags_to_reverse_and_revcomp_variants() {
    // Staged real SRR6109255 / SampleA_QGN1 topology: un-reversed zipper + `filter -R` → genomic.
    assert_eq!(orient(&[BWA_RG, ZIP_UNREV, FILTER_R]), (0, true));
    // Properly reversed zipper + filter without `-R` → genomic (old code: un-reversed).
    assert_eq!(orient(&[BWA_RG, ZIP_REV, FILTER_NO_R]), (0, true));
    let cases: [(&str, &str, (u8, bool)); 18] = [
        (
            "fgumi",
            "/opt/conda/bin/fgumi --threads 4 zipper --tags-to-reverse consensus --tags-to-revcomp CONSENSUS -i x",
            (0, true),
        ),
        (
            "fgumi",
            "fgumi zipper --tags-to-reverse cd,ce,ad,bd,ae,be --tags-to-revcomp ac,bc -i x",
            (0, true),
        ),
        (
            "fgumi",
            "fgumi zipper --tags-to-reverse=ce -i x",
            (CONS_ALL_BITS & !CONS_BIT_CE, true),
        ),
        (
            "fgumi",
            "fgumi zipper --tags-to-reverse ad,bd --tags-to-revcomp Consensus -i x",
            (CONS_BIT_AE | CONS_BIT_BE | CONS_BIT_CD | CONS_BIT_CE, true),
        ),
        (
            "fgumi",
            "fgumi zipper --tags-to-revcomp ac -i x",
            (CONS_ALL_BITS & !CONS_BIT_AC, true),
        ),
        (
            "fgumi",
            "fgumi zipper --tags-to-reverse Consensus -i x",
            (CONS_SEQ_BITS, true),
        ),
        (
            "fgumi",
            "fgumi zipper --tags-to-revcomp Consensus -i x",
            (CONS_NUMERIC_BITS, true),
        ),
        (
            "fgumi",
            "fgumi zipper --tags-to-reverse aq,bq -i x",
            (CONS_ALL_BITS, true),
        ),
        // `PN:fgumi` with omitted argv0 and leading global flag (`--threads 4 zipper`).
        (
            "fgumi",
            "--threads 4 zipper --tags-to-reverse Consensus --tags-to-revcomp Consensus -i x",
            (0, true),
        ),
        (
            "fgumi",
            "fgumi --async-io zipper --tags-to-reverse Consensus --tags-to-revcomp Consensus -i x",
            (0, true),
        ),
        (
            "fgbio",
            "java -Xmx4g -jar /opt/fgbio.jar ZipperBams --input in.bam --unmapped u.bam --ref r.fa --tags-to-reverse Consensus --tags-to-revcomp Consensus",
            (0, true),
        ),
        (
            "fgbio",
            "java -Xmx4g -cp /opt/fgbio-2.3.0.jar com.fulcrumgenomics.cmdline.FgBioMain --async-io true ZipperBams --tags-to-reverse Consensus --tags-to-revcomp Consensus",
            (0, true),
        ),
        (
            "fgbio",
            "fgbio ZipperBams --tags-to-reverse ce ae be --tags-to-revcomp ac bc --output o.bam",
            (CONS_BIT_AD | CONS_BIT_BD | CONS_BIT_CD, true),
        ),
        (
            "fgbio",
            "fgbio ZipperBams --input in.bam --output o.bam",
            (CONS_ALL_BITS, true),
        ),
        // Non-zipper fgumi subcommands carrying a `zipper` token later are ignored (with or without boolean global flags).
        (
            "fgumi",
            "fgumi duplex --threads 4 -i grouped.bam -o zipper",
            (0, false),
        ),
        (
            "fgumi",
            "fgumi --async-io duplex -i in.bam -o zipper",
            (0, false),
        ),
        // A `ZipperBams` read-group *value* inside a quoted `bwa -R` token is not a tool token.
        (
            "bwa",
            "bwa mem -R '@RG\\tID:ZipperBams' ref.fa -",
            (0, false),
        ),
        (
            "samtools",
            "samtools sort -T /tmp/ZipperBams -o out.bam in.bam",
            (0, false),
        ),
    ];
    for (pn, cl, want) in &cases {
        let line = pg("p", None, pn, cl);
        assert_eq!(orient(&[&line]), *want, "{cl}");
    }
}

#[test]
fn issue204_pg_realign_and_runall_realign_are_genomic() {
    let realign_pg = pg("fgumi.1", None, "fgumi", "fgumi realign -i x -o y");
    assert_eq!(orient(&[&realign_pg]), (0, true));
    // `realign` (genomic) followed by `filter -R` reverses into sequencing order (XOR).
    assert_eq!(
        orient(&[&realign_pg, FILTER_R]),
        (CONS_ALL_BITS, true),
        "realign + filter -R must XOR-toggle to un-reversed"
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
        (0, true)
    );
    assert_eq!(
        orient(&[&pg("fgumi", None, "fgumi", "fgumi runall --realign -i x")]),
        (0, true)
    );
    assert_eq!(
        orient(&[&pg(
            "fgumi",
            None,
            "fgumi",
            "fgumi runall --realign=false -i x"
        )]),
        (0, false)
    );
    assert_eq!(
        orient(&[&pg("fgumi", None, "fgumi", "fgumi runall -i x")]),
        (0, false)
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
        (CONS_ALL_BITS, true)
    );
    for on in [
        "-R",
        "-R true",
        "-R=true",
        "--reverse-per-base-tags",
        "--reverse-per-base-tags=true",
        "--reverse-per-base-tags true",
    ] {
        assert_eq!(orient(&[&fcr_unrev, &fcr(on)]), (0, true), "{on}");
    }
    for off in [
        "--reverse-per-base-tags=false",
        "--reverse-per-base-tags=0",
        "-R false",
        "-R=0",
    ] {
        assert_eq!(
            orient(&[&fcr_unrev, &fcr(off)]),
            (CONS_ALL_BITS, true),
            "{off}"
        );
    }
    // `zipper --tags-to-reverse/--tags-to-revcomp Consensus` + `filter -R`: XOR double reversal.
    assert_eq!(orient(&[BWA_RG, ZIP_REV, FILTER_R]), (CONS_ALL_BITS, true));
    let zip_split = pg(
        "fgumi.1",
        Some("bwa"),
        "fgumi",
        "fgumi zipper --tags-to-reverse Consensus -i x",
    );
    assert_eq!(
        orient(&[BWA_RG, &zip_split, FILTER_R]),
        (CONS_NUMERIC_BITS, true)
    );
    // `filter -R` without a preceding zipper → genomic; a second `filter -R` XOR-toggles back.
    let f1 = pg("f1", None, "fgumi", "fgumi filter -R -i x -o y");
    let f2 = pg("f2", Some("f1"), "fgumi", "fgumi filter -R -i y -o z");
    assert_eq!(orient(&[&f1]), (0, true));
    assert_eq!(
        orient(&[&f1, &f2]),
        (CONS_ALL_BITS, true),
        "double filter -R without zipper must XOR-toggle"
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
        (CONS_ALL_BITS, true)
    );
}

#[test]
fn issue204_pg_pp_chain_order_survives_reversed_header_lines() {
    for (zip, want) in [(ZIP_UNREV, (0, true)), (ZIP_REV, (CONS_ALL_BITS, true))] {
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

/// Helper: transforms individual per-base tags of real `PF1:54791` according to `unrev_mask`
/// (reversing numeric tags whose bit is set and reverse-complementing `ac`/`bc` whose bit is set),
/// optionally hard-clipping outer `(lead, trail)` bases while keeping full-length tags.
fn project_per_tag(name: &str, flag: u16, lead: usize, trail: usize, unrev_mask: u8) -> String {
    let src: Vec<&str> = SRR6109255_PF1_54791_SAM_LINE.split('\t').collect();
    let seq = src[9];
    let qual = src[10];
    let n = seq.len();
    let m = n - lead - trail;
    let pos: usize = src[3].parse::<usize>().unwrap() + lead;
    let mut cigar = String::new();
    if lead > 0 {
        cigar.push_str(&format!("{lead}H"));
    }
    cigar.push_str(&format!("{m}M"));
    if trail > 0 {
        cigar.push_str(&format!("{trail}H"));
    }
    let mut cols: Vec<String> = vec![
        name.to_string(),
        flag.to_string(),
        "chr17".to_string(),
        pos.to_string(),
        "60".to_string(),
        cigar,
        "*".to_string(),
        "0".to_string(),
        "0".to_string(),
        seq[lead..n - trail].to_string(),
        qual[lead..n - trail].to_string(),
    ];
    for t in &src[11..] {
        let key = &t[..2];
        let num_bit = match key {
            "ad" => Some(CONS_BIT_AD),
            "bd" => Some(CONS_BIT_BD),
            "ae" => Some(CONS_BIT_AE),
            "be" => Some(CONS_BIT_BE),
            "cd" => Some(CONS_BIT_CD),
            "ce" => Some(CONS_BIT_CE),
            _ => None,
        };
        if let Some(bit) = num_bit {
            let (prefix, vals) = t.split_at(t.find(',').unwrap());
            let mut v: Vec<&str> = vals[1..].split(',').collect();
            if (unrev_mask & bit) != 0 {
                v.reverse();
            }
            cols.push(format!("{prefix},{}", v.join(",")));
        } else if matches!(key, "ac" | "bc") {
            let bit = if key == "ac" {
                CONS_BIT_AC
            } else {
                CONS_BIT_BC
            };
            let mut s = t[5..].to_string();
            if (unrev_mask & bit) != 0 {
                s = revcomp(&s);
            }
            cols.push(format!("{key}:Z:{s}"));
        } else if ["MD", "MC", "MQ", "ms", "AS", "XS", "UQ", "aq", "bq", "RG"].contains(&key) {
            continue;
        } else {
            cols.push((*t).to_string());
        }
    }
    cols.join("\t")
}

#[test]
fn issue204_partial_tag_list_per_tag_orientation_and_hard_clip_split_bam_and_cram() {
    let dir = tempfile::tempdir().unwrap();
    let genomic = project_per_tag("genomic", 0, 0, 0, 0);

    // 1. Copilot #4852532731 exact regression: `--tags-to-reverse ad,bd --tags-to-revcomp Consensus`
    //    leaves `ae`/`be` in sequencing order while `ad`/`bd`/`ac`/`bc` are genomic.
    //    On real `PF1:54791`, qpos 42 has `ae=1` (`1/16 > 5%`), which must NOT be duplex-confirmed.
    let pg_partial_num = pg(
        "fgumi.1",
        Some("bwa"),
        "fgumi",
        "fgumi zipper --tags-to-reverse ad,bd --tags-to-revcomp Consensus -i x",
    );
    let partial_num_unrev = CONS_BIT_AE | CONS_BIT_BE;
    let partial_num = project_per_tag("partial_num", 16, 0, 0, partial_num_unrev);
    let hc_partial_num = project_per_tag("hc_partial_num", 16, 7, 3, partial_num_unrev);
    let (bam, cram) = decode_bam_and_cram(
        dir.path(),
        "partial_num",
        &[BWA_RG, &pg_partial_num],
        &[genomic.clone(), partial_num, hc_partial_num],
    );
    assert_eq!(bam, cram, "BAM == CRAM (partial --tags-to-reverse ad,bd)");
    let g = rec_named(&bam, "genomic");
    let pn = rec_named(&bam, "partial_num");
    assert_eq!(pn.consensus_bases.reverse_mask(), partial_num_unrev);
    assert_eq!(pn.consensus_bases.ae_at(42, 289), Some(1));
    assert!(!pn.consensus_bases.is_base_duplex_confirmed(42, 289));
    assert_clipped_matches_full(pn, g, 0, true);
    let hpn = rec_named(&bam, "hc_partial_num");
    assert_eq!(hpn.consensus_bases.reverse_mask(), partial_num_unrev);
    assert_eq!(hpn.consensus_bases.ae_at(35, 279), Some(1));
    assert!(!hpn.consensus_bases.is_base_duplex_confirmed(35, 279));
    assert_clipped_matches_full(hpn, g, 7, true);

    // 2. Partial `--tags-to-revcomp ac` alone: `ac` genomic while `bc` and `ad`/`bd`/`ae`/`be`
    //    stay in sequencing order; `is_base_duplex_confirmed` must complement `bc` before `au == bu`,
    //    and hard-clip slicing must use `lead_h` for `ac` and `trail_h` for `bc`/`ad`/`bd`/`ae`/`be`.
    let pg_ac_only = pg(
        "fgumi.1",
        Some("bwa"),
        "fgumi",
        "fgumi zipper --tags-to-revcomp ac -i x",
    );
    let ac_only_unrev = CONS_BIT_AD | CONS_BIT_BD | CONS_BIT_AE | CONS_BIT_BE | CONS_BIT_BC;
    let ac_only = project_per_tag("ac_only", 16, 0, 0, ac_only_unrev);
    let hc_ac_only = project_per_tag("hc_ac_only", 16, 7, 3, ac_only_unrev);
    // Flip a single base in `ac` at genomic qpos 100 (`A`/`C`/`G`/`T` -> different base) to prove
    // genomic disagreement between `ac` and complemented `bc` is caught.
    let ac_mismatch = {
        let mut cols: Vec<String> = ac_only.split('\t').map(String::from).collect();
        cols[0] = "ac_mismatch".to_string();
        for c in cols.iter_mut().skip(11) {
            if let Some(seq) = c.strip_prefix("ac:Z:") {
                let mut bytes = seq.as_bytes().to_vec();
                bytes[100] = if bytes[100] == b'A' { b'C' } else { b'A' };
                *c = format!("ac:Z:{}", String::from_utf8(bytes).unwrap());
            }
        }
        cols.join("\t")
    };
    let (bam2, cram2) = decode_bam_and_cram(
        dir.path(),
        "ac_only",
        &[BWA_RG, &pg_ac_only],
        &[genomic.clone(), ac_only, hc_ac_only, ac_mismatch],
    );
    assert_eq!(bam2, cram2, "BAM == CRAM (partial --tags-to-revcomp ac)");
    let g2 = rec_named(&bam2, "genomic");
    let ao = rec_named(&bam2, "ac_only");
    assert_eq!(ao.consensus_bases.reverse_mask(), ac_only_unrev);
    assert_clipped_matches_full(ao, g2, 0, true);
    let hao = rec_named(&bam2, "hc_ac_only");
    assert_eq!(hao.consensus_bases.reverse_mask(), ac_only_unrev);
    assert_clipped_matches_full(hao, g2, 7, true);
    let am = rec_named(&bam2, "ac_mismatch");
    assert!(g2.consensus_bases.is_base_duplex_confirmed(100, 289));
    assert!(
        !am.consensus_bases.is_base_duplex_confirmed(100, 289),
        "mismatching genomic ac vs complemented bc must fail duplex confirmation"
    );

    // 3. Hard-clipped split family (`--tags-to-reverse Consensus` without `--tags-to-revcomp`):
    //    numeric arrays slice at `lead_h = 7`, `ac`/`bc` slice at `trail_h = 3`.
    let pg_num_only = pg(
        "fgumi.1",
        Some("bwa"),
        "fgumi",
        "fgumi zipper --tags-to-reverse Consensus -i x",
    );
    let hc_split = project_per_tag("hc_split", 16, 7, 3, CONS_SEQ_BITS);
    let (bam3, cram3) = decode_bam_and_cram(
        dir.path(),
        "hc_split",
        &[BWA_RG, &pg_num_only],
        &[genomic, hc_split],
    );
    assert_eq!(bam3, cram3, "BAM == CRAM (hard-clipped split family)");
    let g3 = rec_named(&bam3, "genomic");
    let hs = rec_named(&bam3, "hc_split");
    assert_eq!(hs.consensus_bases.reverse_mask(), CONS_SEQ_BITS);
    assert!(!hs.consensus_bases.is_reverse_indexed());
    assert!(hs.consensus_bases.is_seq_reverse_indexed());
    assert_clipped_matches_full(hs, g3, 7, true);
}

#[test]
fn issue204_simplex_cd_ce_and_palindromic_tie_fallback_bam_and_cram() {
    let dir = tempfile::tempdir().unwrap();
    let src: Vec<&str> = SRR6109255_PF1_54791_SAM_LINE.split('\t').collect();
    let n = src[9].len();
    // Build asymmetric `cd`/`ce` arrays from real `PF1:54791` `ad`/`ae` (distinct values at pos 0,
    // 42, 79, 85, 104, 288) with NO `ac`/`bc` (simplex consensus read).
    let ad_vals: Vec<u32> = src[11..]
        .iter()
        .find(|t| t.starts_with("ad:B:"))
        .unwrap()
        .split(',')
        .skip(1)
        .map(|x| x.parse::<u32>().unwrap())
        .collect();
    let ae_vals: Vec<u32> = src[11..]
        .iter()
        .find(|t| t.starts_with("ae:B:"))
        .unwrap()
        .split(',')
        .skip(1)
        .map(|x| x.parse::<u32>().unwrap())
        .collect();
    assert_eq!(ad_vals.len(), n);
    assert_eq!(ae_vals[42], 1);
    assert_eq!(ae_vals[n - 1 - 42], 0);

    let mk_simplex = |name: &str, unrev: bool| {
        let mut cd = ad_vals.clone();
        let mut ce = ae_vals.clone();
        if unrev {
            cd.reverse();
            ce.reverse();
        }
        let cd_s = cd.iter().map(u32::to_string).collect::<Vec<_>>().join(",");
        let ce_s = ce.iter().map(u32::to_string).collect::<Vec<_>>().join(",");
        format!(
            "{name}\t16\tchr17\t{}\t60\t{n}M\t*\t0\t0\t{}\t{}\tNM:i:6\tcD:i:16\tMI:Z:simplex1\tcd:B:s,{cd_s}\tce:B:s,{ce_s}",
            src[3], src[9], src[10]
        )
    };
    let (bam_g, cram_g) = decode_bam_and_cram(
        dir.path(),
        "simplex_genomic",
        &[BWA_RG, ZIP_REV, FILTER_NO_R],
        &[mk_simplex("s_genomic", false)],
    );
    assert_eq!(bam_g, cram_g);
    let sg = rec_named(&bam_g, "s_genomic");
    assert!(!sg.consensus_bases.is_reverse_indexed());
    for q in 0..n {
        assert_eq!(sg.consensus_bases.cd_at(q, n), Some(ad_vals[q]), "cd q={q}");
        assert_eq!(sg.consensus_bases.ce_at(q, n), Some(ae_vals[q]), "ce q={q}");
    }

    let (bam_u, cram_u) = decode_bam_and_cram(
        dir.path(),
        "simplex_unrev",
        &[BWA_RG, ZIP_UNREV],
        &[mk_simplex("s_unrev", true)],
    );
    assert_eq!(bam_u, cram_u);
    let su = rec_named(&bam_u, "s_unrev");
    assert!(su.consensus_bases.is_reverse_indexed());
    for q in 0..n {
        assert_eq!(su.consensus_bases.cd_at(q, n), Some(ad_vals[q]), "cd q={q}");
        assert_eq!(su.consensus_bases.ce_at(q, n), Some(ae_vals[q]), "ce q={q}");
    }

    // Palindromic `0x10` duplex read (`revcomp(SEQ) == SEQ`, so `fwd_matches == revcomp_matches`):
    // strand voting ties and must fall back cleanly to `@PG` in both genomic and un-reversed headers.
    let pal = "ACGT".repeat(8); // 32 bp exact DNA palindrome: revcomp("ACGT" * 8) == "ACGT" * 8
    let pal_len = pal.len();
    assert_eq!(revcomp(&pal), pal);
    let pal_qual = "{".repeat(pal_len);
    let mut pal_ae = vec![0u32; pal_len];
    pal_ae[3] = 2; // asymmetric error at genomic qpos 3 (`2/10 > 5%`)
    let mk_pal = |name: &str, unrev: bool| {
        let mut ae = pal_ae.clone();
        if unrev {
            ae.reverse();
        }
        let ten = vec!["10"; pal_len].join(",");
        let zeros = vec!["0"; pal_len].join(",");
        let ae_s = ae.iter().map(u32::to_string).collect::<Vec<_>>().join(",");
        format!(
            "{name}\t16\tchr17\t7673988\t60\t{pal_len}M\t*\t0\t0\t{pal}\t{pal_qual}\tNM:i:0\taD:i:10\tbD:i:10\tcD:i:20\tMI:Z:pal1\tac:Z:{pal}\tbc:Z:{pal}\tad:B:s,{ten}\tbd:B:s,{ten}\tae:B:s,{ae_s}\tbe:B:s,{zeros}"
        )
    };
    let (pb_g, pc_g) = decode_bam_and_cram(
        dir.path(),
        "pal_genomic",
        &[BWA_RG, ZIP_REV, FILTER_NO_R],
        &[mk_pal("pal_g", false)],
    );
    assert_eq!(pb_g, pc_g);
    let pg_rec = rec_named(&pb_g, "pal_g");
    assert!(!pg_rec.consensus_bases.is_reverse_indexed());
    assert_eq!(pg_rec.consensus_bases.ae_at(3, pal_len), Some(2));
    assert!(!pg_rec.consensus_bases.is_base_duplex_confirmed(3, pal_len));
    assert!(pg_rec
        .consensus_bases
        .is_base_duplex_confirmed(pal_len - 4, pal_len));

    let (pb_u, pc_u) = decode_bam_and_cram(
        dir.path(),
        "pal_unrev",
        &[BWA_RG, ZIP_UNREV],
        &[mk_pal("pal_u", true)],
    );
    assert_eq!(pb_u, pc_u);
    let pu_rec = rec_named(&pb_u, "pal_u");
    assert!(pu_rec.consensus_bases.is_reverse_indexed());
    assert_eq!(pu_rec.consensus_bases.ae_at(3, pal_len), Some(2));
    assert!(!pu_rec.consensus_bases.is_base_duplex_confirmed(3, pal_len));
    assert!(pu_rec
        .consensus_bases
        .is_base_duplex_confirmed(pal_len - 4, pal_len));
}

#[test]
fn issue204_dup_aux_tag_overflow_gt32_and_mixed_consensus_tag_selection() {
    use noodles::sam::alignment::io::Write as _;

    // 1. Direct `DupAuxTagTracker` unit checks: >32 distinct tags + mixed duplicate tag selection.
    let mut tr = DupAuxTagTracker::default();
    for i in 0..35u8 {
        let tag = [b'x' + (i / 10) % 3, b'0' + (i % 10)];
        // Use distinct printable 2-char tags across 35 slots (forcing 3 entries into `overflow`).
        let tag = if i < 30 { tag } else { [b'w', b'0' + (i - 30)] };
        tr.observe(tag);
    }
    assert_eq!(tr.n_seen, DUP_AUX_TAG_INLINE_SLOTS);
    assert_eq!(tr.overflow.len(), 3);
    assert_eq!(tr.first_dup, None);
    tr.observe(*b"w4"); // duplicate of 35th tag (stored in `overflow`)
    assert_eq!(tr.first_dup, Some(*b"w4"));
    assert!(!tr.dup_consensus);

    // Mixed duplicate: non-consensus `NM` followed by consensus `cD` updates `first_dup` to `cD`.
    let mut mixed = DupAuxTagTracker::default();
    mixed.observe(*b"NM");
    mixed.observe(*b"cD");
    mixed.observe(*b"NM");
    assert_eq!(mixed.first_dup, Some(*b"NM"));
    assert!(!mixed.dup_consensus);
    mixed.observe(*b"cD");
    assert_eq!(mixed.first_dup, Some(*b"cD"));
    assert!(mixed.dup_consensus);
    // Subsequent consensus duplicate keeps the FIRST duplicated consensus tag (`cD`).
    mixed.observe(*b"MI");
    mixed.observe(*b"MI");
    assert_eq!(mixed.first_dup, Some(*b"cD"));

    // 2. End-to-end BAM == CRAM record with >32 distinct tags + duplicate `MI` in `overflow`.
    let mut cols: Vec<String> = SRR6109255_PF1_54791_SAM_LINE
        .split('\t')
        .map(String::from)
        .collect();
    cols[0] = "overflow_dup_mi".to_string();
    cols[1] = "0".to_string();
    cols[6] = "*".to_string();
    cols[7] = "0".to_string();
    cols[8] = "0".to_string();
    cols.retain(|c| !c.starts_with("RG:Z:") && !c.starts_with("MI:"));
    for i in 0..20u8 {
        cols.push(format!("z{}:i:{i}", (b'A' + i) as char));
    }
    // `MI` appears past the 32-tag inline buffer, then repeats.
    cols.push("MI:Z:54791".to_string());
    cols.push("MI:Z:99999".to_string());
    let sam_line = cols.join("\t");

    let dir = tempfile::tempdir().unwrap();
    let mut chr17_seq = vec![b'N'; CONTIG_LEN];
    let win0 = SRR6109255_CHR17_TP53_REF_WIN_START1 - 1;
    chr17_seq[win0..win0 + SRR6109255_CHR17_TP53_REF_WIN_SEQ.len()]
        .copy_from_slice(SRR6109255_CHR17_TP53_REF_WIN_SEQ);
    let ref_fa = dir.path().join("ovf.fa");
    let ref_fai = dir.path().join("ovf.fa.fai");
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
    let sam_txt =
        format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{CONTIG_LEN}\n{sam_line}\n");
    let mut sr = noodles::sam::io::Reader::new(std::io::Cursor::new(sam_txt.as_bytes()));
    let header = sr.read_header().unwrap();
    let raw_rec = sr.records().next().unwrap().unwrap();
    let bam_path = dir.path().join("ovf.bam");
    {
        let mut bw = noodles::bam::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
        bw.write_header(&header).unwrap();
        bw.write_alignment_record(&header, &raw_rec).unwrap();
        bw.try_finish().unwrap();
        let noodles::bam::Index::Bai(bai) = noodles::bam::fs::index(&bam_path).unwrap() else {
            panic!("expected BAI");
        };
        noodles::bam::bai::fs::write(bam_path.with_extension("bam.bai"), &bai).unwrap();
    }
    let cram_path = dir.path().join("ovf.cram");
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
        cw.write_alignment_record(&header, &raw_rec).unwrap();
        cw.try_finish(&header).unwrap();
        let crai = noodles::cram::fs::index(&cram_path).unwrap();
        noodles::cram::crai::fs::write(cram_path.with_extension("cram.crai"), &crai).unwrap();
    }
    let cfg = Config {
        reference: ref_fa.to_str().unwrap().to_string(),
        ..Config::default()
    };
    DUP_AUX_TAG_WARN_EVENTS.with(|c| c.set(0));
    let bam = query_region(&bam_path, "chr17", Pos0(7_673_980), Pos0(7_674_300), &cfg).unwrap();
    assert_eq!(DUP_AUX_TAG_WARN_EVENTS.with(std::cell::Cell::get), 1);
    DUP_AUX_TAG_WARN_EVENTS.with(|c| c.set(0));
    let cram = query_region(&cram_path, "chr17", Pos0(7_673_980), Pos0(7_674_300), &cfg).unwrap();
    assert_eq!(DUP_AUX_TAG_WARN_EVENTS.with(std::cell::Cell::get), 1);
    assert_eq!(bam, cram, "BAM == CRAM (>32-tag overflow duplicate MI)");
    assert_eq!(bam[0].consensus_depth, None);
    assert!(!bam[0].duplex_both_strands);
    assert_eq!(bam[0].consensus_mol_id, None);
    assert_eq!(bam[0].consensus_bases.present_mask(), 0);
}

#[test]
fn issue204_oversized_float_per_base_tag_bam_cram_parity() {
    let dir = tempfile::tempdir().unwrap();
    let base = project_per_tag("float_ce", 0, 0, 0, 0);
    let seq_len = base.split('\t').nth(9).unwrap().len();
    let oversized_float = format!(
        "ce:B:f,{}",
        std::iter::repeat_n("0.5", seq_len + 16)
            .collect::<Vec<_>>()
            .join(",")
    );
    let line = format!("{base}\t{oversized_float}");
    let (bam, cram) = decode_bam_and_cram(
        dir.path(),
        "oversized_float",
        &[BWA_RG, ZIP_REV, FILTER_NO_R],
        &[line],
    );
    assert_eq!(
        bam, cram,
        "BAM == CRAM on oversized malformed B:f per-base tag"
    );
    let r = rec_named(&bam, "float_ce");
    assert_eq!(r.consensus_bases.present_mask() & CONS_BIT_CE, 0);
    assert!(r.consensus_bases.has_ab_depths());
    assert!(r.duplex_both_strands);
}
