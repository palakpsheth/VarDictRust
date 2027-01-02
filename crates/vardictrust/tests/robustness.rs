//! Process-level CLI smoke and robustness tests (`31` tests).
//!
//! Verifies end-to-end binary stream redirection (`--DP ERR` / `--defaultPrinter ERR`),
//! verbose stderr region debug output (`-y` / `--verbose`), non-zero exit codes on
//! unsupported/invalid CLI flags, C vs `de_DE` locale independence on `micro.bam`,
//! clean jemalloc startup without `<jemalloc>:` stderr warnings, `--output` / `--tbi` /
//! `--stats-json` collision & BrokenPipe guards, hostile BAM records, and Commons-CLI
//! single-dash option normalization.

#[cfg(unix)]
use std::os::unix::process::ExitStatusExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::Once;

fn workspace_root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .and_then(|p| p.parent())
        .expect("workspace root")
}

fn data_root() -> PathBuf {
    let root = workspace_root();
    if root
        .join("VarDictJava/testdata/integrationtestcases")
        .is_dir()
    {
        return root.to_path_buf();
    }
    if let Ok(out) = Command::new("git")
        .args([
            "-C",
            root.to_str().unwrap_or("."),
            "rev-parse",
            "--path-format=absolute",
            "--git-common-dir",
        ])
        .output()
    {
        if out.status.success() {
            let common = String::from_utf8_lossy(&out.stdout).trim().to_string();
            if let Some(parent) = Path::new(&common).parent() {
                if parent
                    .join("VarDictJava/testdata/integrationtestcases")
                    .is_dir()
                {
                    return parent.to_path_buf();
                }
            }
        }
    }
    root.to_path_buf()
}

fn ensure_fastas_converted() {
    static INIT: Once = Once::new();
    INIT.call_once(|| {
        let droot = data_root();
        let fasta_dir = droot.join("VarDictJava/testdata/fastas");
        if !fasta_dir.join("GRCh37.fa").is_file()
            || !fasta_dir.join("GRCh37.fa.fai").is_file()
            || !fasta_dir.join("hg19.fa").is_file()
            || !fasta_dir.join("hg19.fa.fai").is_file()
            || !fasta_dir.join("hg38.fa").is_file()
            || !fasta_dir.join("hg38.fa.fai").is_file()
            || !fasta_dir.join("hs38DH.fa").is_file()
            || !fasta_dir.join("hs38DH.fa.fai").is_file()
            || !fasta_dir.join("mm10.fa").is_file()
            || !fasta_dir.join("mm10.fa.fai").is_file()
        {
            let script = workspace_root().join("harness/convert_fastas.py");
            let status = Command::new("python3")
                .arg(&script)
                .arg("--data-root")
                .arg(&droot)
                .current_dir(&droot)
                .status()
                .expect("run convert_fastas.py");
            assert!(status.success(), "convert_fastas.py failed");
        }
    });
}

fn write_indexed_bam(
    path: &Path,
    chr: &str,
    len: usize,
    recs: &[noodles::sam::alignment::record_buf::RecordBuf],
) -> std::io::Result<()> {
    use noodles::bam::bai;
    use noodles::core::Position;
    use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::LinearIndex};
    use noodles::csi::binning_index::Indexer;
    use noodles::sam::{
        alignment::io::Write as _,
        header::record::value::{map::ReferenceSequence as RefSeqMap, Map as HeaderMap},
        Header,
    };

    let rs = HeaderMap::<RefSeqMap>::builder()
        .set_length(len.try_into().expect("nonzero contig length"))
        .build()
        .expect("valid reference sequence header");
    let hd = Header::builder().add_reference_sequence(chr, rs).build();
    let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(path)?);
    let mut w = noodles::bam::io::Writer::from(bgzf);
    w.write_alignment_header(&hd)?;
    let mut indexer = Indexer::<LinearIndex>::new(14, 5).expect("valid BAI parameters");
    for rec in recs {
        let start = w.get_ref().virtual_position();
        w.write_alignment_record(&hd, rec)?;
        let end = w.get_ref().virtual_position();
        let s = rec.alignment_start().expect("aligned record");
        let e = Position::new(s.get() + rec.cigar().alignment_span().saturating_sub(1))
            .unwrap_or(Position::MIN);
        indexer
            .add_record(Some((0, s, e, true)), Chunk::new(start, end))
            .map_err(std::io::Error::other)?;
    }
    w.try_finish()?;
    let mut bai_path = PathBuf::from(path);
    bai_path.set_extension("bam.bai");
    bai::io::Writer::new(std::fs::File::create(bai_path)?).write_index(&indexer.build(1))
}

fn base_cmd() -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_vardictrust"));
    cmd.current_dir(workspace_root());
    cmd
}

#[test]
fn dp_err_and_default_printer_route_to_stderr() {
    for flag in ["--DP", "--defaultPrinter"] {
        let out = base_cmd()
            .args([
                "-G",
                "fixtures/micro/micro.ref.fa",
                "-b",
                "fixtures/micro/micro.bam",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "fixtures/micro/micro.bed",
                "--threads=1",
                flag,
                "ERR",
            ])
            .output()
            .unwrap_or_else(|e| panic!("run vardictrust with {flag} ERR: {e}"));

        assert!(
            out.status.success(),
            "command failed under {flag} ERR: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(
            out.stdout.is_empty(),
            "stdout must be empty under {flag} ERR, got {} bytes",
            out.stdout.len()
        );
        assert!(
            !out.stderr.is_empty(),
            "stderr must contain variant output under {flag} ERR"
        );
    }

    // H2: When -h (--header) is combined with --DP ERR, VarDictJava prints the .var
    // header to System.out (stdout) while routing variant rows to System.err (stderr).
    let out_hdr = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-h",
            "fixtures/micro/micro.bed",
            "--threads=1",
            "--DP",
            "ERR",
        ])
        .output()
        .expect("run vardictrust with -h --DP ERR");
    assert!(out_hdr.status.success(), "-h --DP ERR failed");
    let stdout_str = String::from_utf8_lossy(&out_hdr.stdout);
    assert!(
        stdout_str.starts_with("Sample\tGene\tChr\t"),
        "stdout must contain .var header under -h --DP ERR, got: {stdout_str}"
    );
    assert_eq!(
        stdout_str.lines().count(),
        1,
        "stdout must ONLY contain the single .var header line under -h --DP ERR"
    );
    assert!(
        !out_hdr.stderr.is_empty(),
        "stderr must contain variant rows under -h --DP ERR"
    );
}

#[test]
fn verbose_flag_y_emits_region_debug_to_stderr() {
    for flag in ["-y", "--verbose"] {
        let out = base_cmd()
            .args([
                "-G",
                "fixtures/micro/micro.ref.fa",
                "-b",
                "fixtures/micro/micro.bam",
                "-R",
                "chr1:40-260",
                "--threads=1",
                flag,
            ])
            .output()
            .unwrap_or_else(|e| panic!("run vardictrust with {flag}: {e}"));

        assert!(
            out.status.success(),
            "command failed under {flag}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(
            out.stdout.windows(5).any(|w| w == b"CHROM"),
            "stdout must contain VCF header under {flag}"
        );
    }
}

#[test]
fn unsupported_and_invalid_cli_flags_exit_nonzero() {
    for unsupported_args in [
        &["-C", "dummy_arg"][..],
        &["-Z", "dummy_arg"][..],
        &["--downsample", "dummy_arg"][..],
        &["-VS", "STRICT"][..],
        &["--VS", "STRICT"][..],
    ] {
        let out = base_cmd()
            .args([
                "-G",
                "fixtures/micro/micro.ref.fa",
                "-b",
                "fixtures/micro/micro.bam",
                "-R",
                "chr1:100-110",
            ])
            .args(unsupported_args)
            .output()
            .unwrap_or_else(|e| panic!("run vardictrust with {unsupported_args:?}: {e}"));

        assert!(
            !out.status.success(),
            "unsupported flag {unsupported_args:?} must exit non-zero"
        );
        #[cfg(unix)]
        assert_eq!(
            out.status.signal(),
            None,
            "{unsupported_args:?} died by signal"
        );
        assert_ne!(
            out.status.code(),
            Some(101),
            "{unsupported_args:?} died by panic"
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("not implemented in VarDictRust; use VarDictJava"),
            "flag {unsupported_args:?} stderr must mention VarDictRust rejection, got: {stderr}"
        );
    }

    for (invalid_args, expected_msg) in [
        (&["-F", "bogus"][..], "Invalid -F value"),
        (&["--tile-size", "0"][..], "Invalid --tile-size"),
        (&["-R", "chr1:1-3000000000"][..], "invalid integer"),
    ] {
        let mut cmd = base_cmd();
        cmd.args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
        ])
        .args(invalid_args);
        if !invalid_args.contains(&"-R") {
            cmd.args(["-R", "chr1:100-110"]);
        }
        let out = cmd.output().expect("spawn vardictrust");

        assert!(!out.status.success());
        #[cfg(unix)]
        assert_eq!(out.status.signal(), None, "died by signal");
        assert_ne!(out.status.code(), Some(101), "died by panic");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains(expected_msg),
            "stderr should contain '{expected_msg}', got: {stderr}"
        );
    }

    // H2 (#378): Paired BAM (-b tumor|normal) with amplicon mode (-a) in VCF mode
    // must return VardictError::Unsupported with non-zero exit code.
    let out_378 = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam|fixtures/micro/micro.bam",
            "-a",
            "10:0.95",
            "fixtures/beds/correct_8columns_amplicon.bed",
        ])
        .output()
        .expect("spawn vardictrust paired amplicon VCF");
    assert!(
        !out_378.status.success(),
        "paired + amplicon VCF (#378) must exit non-zero"
    );
    assert_ne!(out_378.status.code(), Some(101), "#378 died by panic");
    let stderr_378 = String::from_utf8_lossy(&out_378.stderr);
    assert!(
        stderr_378.contains("not supported in VCF mode (#378)"),
        "stderr should mention #378 unsupported VCF mode, got: {stderr_378}"
    );
}

#[test]
fn locale_independence_c_vs_de_de_on_micro_bam() {
    let de_installed = Command::new("locale")
        .arg("-a")
        .output()
        .map(|o| {
            String::from_utf8_lossy(&o.stdout)
                .to_lowercase()
                .contains("de_de")
        })
        .unwrap_or(false);
    if !de_installed {
        println!("SKIP: no de_DE locale on host; cross-locale byte equality not exercised");
        return;
    }

    let run = |envs: &[(&str, &str)]| {
        let mut cmd = base_cmd();
        cmd.args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-R",
            "chr1:40-260",
            "--threads=1",
        ]);
        for &(k, v) in envs {
            cmd.env(k, v);
        }
        cmd.output().expect("spawn vardictrust")
    };

    let c = run(&[("LC_ALL", "C"), ("LC_NUMERIC", "C")]);
    let de = run(&[("LC_ALL", "de_DE.UTF-8"), ("LC_NUMERIC", "de_DE.UTF-8")]);
    for (out, lc) in [(&c, "C"), (&de, "de_DE")] {
        assert!(out.status.success(), "{lc}: non-zero exit");
        let s = String::from_utf8_lossy(&out.stdout);
        assert!(s.contains("CHROM"), "{lc}: no VCF output");
        assert!(s.contains("AF="), "{lc}: no formatted float record emitted");
    }
    assert_eq!(
        c.stdout, de.stdout,
        "output bytes differ between LC_ALL=C and de_DE"
    );
}

#[test]
fn jemalloc_startup_emits_no_stderr_warnings() {
    let ver = base_cmd()
        .args(["--version"])
        .output()
        .expect("spawn vardictrust --version");
    assert!(
        ver.status.success(),
        "--version failed: {}",
        String::from_utf8_lossy(&ver.stderr)
    );
    let ver_stdout = String::from_utf8_lossy(&ver.stdout);
    assert!(
        ver_stdout.contains("License: MIT") && !ver_stdout.contains("GPL"),
        "expected pure 'License: MIT' without GPL on --version stdout, got: {ver_stdout}"
    );
    let ver_stderr = String::from_utf8_lossy(&ver.stderr);
    assert!(
        !ver_stderr.contains("<jemalloc>:"),
        "unexpected jemalloc warning on --version stderr: {ver_stderr}"
    );

    let call = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-R",
            "chr1:40-260",
            "--threads=1",
        ])
        .output()
        .expect("spawn vardictrust on micro.bam");
    assert!(
        call.status.success(),
        "micro.bam call failed: {}",
        String::from_utf8_lossy(&call.stderr)
    );
    assert!(
        call.stdout.windows(5).any(|w| w == b"CHROM"),
        "stdout must contain VCF header"
    );
    let call_stderr = String::from_utf8_lossy(&call.stderr);
    assert!(
        !call_stderr.contains("<jemalloc>:"),
        "unexpected jemalloc warning on micro.bam stderr: {call_stderr}"
    );
}

#[test]
fn output_plain_and_bgzf_match_stdout_and_stats_json_emits_telemetry() {
    use std::io::Read as _;

    let dir = tempfile::TempDir::new().expect("tempdir");
    let plain_vcf = dir.path().join("out.vcf");
    let bgzf_vcf = dir.path().join("out.vcf.gz");
    let stats_json = dir.path().join("stats.json");

    let common_args = [
        "-G",
        "fixtures/micro/micro.ref.fa",
        "-b",
        "fixtures/micro/micro.bam",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "-z",
        "fixtures/micro/micro.bed",
        "--threads=2",
    ];

    let stdout_run = base_cmd()
        .args(common_args)
        .output()
        .expect("spawn vardictrust stdout");
    assert!(
        stdout_run.status.success(),
        "stdout run failed: {}",
        String::from_utf8_lossy(&stdout_run.stderr)
    );
    assert!(!stdout_run.stdout.is_empty());

    // 1. --output <tmp>/out.vcf + --stats-json <tmp>/stats.json
    let plain_run = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&plain_vcf)
        .arg("--stats-json")
        .arg(&stats_json)
        .output()
        .expect("spawn vardictrust --output out.vcf");
    assert!(
        plain_run.status.success(),
        "plain --output run failed: {}",
        String::from_utf8_lossy(&plain_run.stderr)
    );
    assert!(
        plain_run.stdout.is_empty(),
        "stdout must be empty when --output is set"
    );
    let plain_bytes = std::fs::read(&plain_vcf).expect("read out.vcf");
    assert_eq!(
        plain_bytes, stdout_run.stdout,
        "--output out.vcf must be byte-for-byte identical to stdout"
    );

    // 2. --output <tmp>/out.vcf.gz (BGZF)
    let bgzf_run = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&bgzf_vcf)
        .output()
        .expect("spawn vardictrust --output out.vcf.gz");
    assert!(
        bgzf_run.status.success(),
        "bgzf --output run failed: {}",
        String::from_utf8_lossy(&bgzf_run.stderr)
    );
    assert!(
        bgzf_run.stdout.is_empty(),
        "stdout must be empty when --output out.vcf.gz is set"
    );
    let bgzf_file = std::fs::File::open(&bgzf_vcf).expect("open out.vcf.gz");
    let mut bgzf_reader = noodles::bgzf::io::Reader::new(bgzf_file);
    let mut decompressed = Vec::new();
    bgzf_reader
        .read_to_end(&mut decompressed)
        .expect("decompress BGZF out.vcf.gz");
    assert_eq!(
        decompressed, stdout_run.stdout,
        "decompressed --output out.vcf.gz must be byte-for-byte identical to stdout"
    );

    // 3. --stats-json <tmp>/stats.json telemetry keys
    let stats_text = std::fs::read_to_string(&stats_json).expect("read stats.json");
    let trimmed = stats_text.trim();
    assert!(
        trimmed.starts_with('{') && trimmed.ends_with('}'),
        "stats.json must be a JSON object, got: {stats_text}"
    );
    for key in [
        "\"mode\": \"Simple\"",
        "\"threads\": 2",
        "\"regions_count\":",
        "\"tiles_count\":",
        "\"elapsed_ms\":",
        "\"peak_rss_kb\":",
        "\"exceptions_caught\": 0",
    ] {
        assert!(
            stats_text.contains(key),
            "stats.json missing expected entry {key}, got:\n{stats_text}"
        );
    }

    // 4. Colliding --output and --stats-json paths must be rejected before creating or truncating either file
    let non_existent = dir.path().join("collide_new.vcf");
    let non_existent_dot = dir.path().join(".").join("collide_new.vcf");
    let collide_run = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&non_existent)
        .arg("--stats-json")
        .arg(&non_existent_dot)
        .output()
        .expect("spawn vardictrust colliding paths");
    assert!(
        !collide_run.status.success(),
        "colliding --output and --stats-json must fail"
    );
    assert!(
        !non_existent.exists(),
        "colliding destination must not be created"
    );
    let collide_stderr = String::from_utf8_lossy(&collide_run.stderr);
    assert!(
        collide_stderr.contains("--output and --stats-json must not point to the same file"),
        "expected collision error message, got: {collide_stderr}"
    );
}

#[test]
fn output_bgzf_tbi_and_parity_compat_flags() {
    use noodles::csi::BinningIndex as _;
    use std::io::Read as _;

    let dir = tempfile::TempDir::new().expect("tempdir");
    let common_args = [
        "-G",
        "fixtures/micro/micro.ref.fa",
        "-b",
        "fixtures/micro/micro.bam",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "-z",
        "fixtures/micro/micro.bed",
        "--threads=2",
    ];

    let stdout_run = base_cmd()
        .args(common_args)
        .output()
        .expect("spawn vardictrust stdout");
    assert!(stdout_run.status.success());

    // 1. --output <tmp>/indexed.vcf.gz --tbi and --index alias
    for (flag, file_name) in [
        ("--tbi", "indexed_tbi.vcf.gz"),
        ("--index", "indexed_alias.vcf.gz"),
    ] {
        let vcf_gz = dir.path().join(file_name);
        let tbi_path = dir.path().join(format!("{file_name}.tbi"));
        let run = base_cmd()
            .args(common_args)
            .arg("--output")
            .arg(&vcf_gz)
            .arg(flag)
            .output()
            .expect("spawn vardictrust --output .vcf.gz --tbi");
        assert!(
            run.status.success(),
            "{flag} run failed: {}",
            String::from_utf8_lossy(&run.stderr)
        );
        let mut reader = noodles::bgzf::io::Reader::new(
            std::fs::File::open(&vcf_gz).expect("open indexed .vcf.gz"),
        );
        let mut decompressed = Vec::new();
        reader
            .read_to_end(&mut decompressed)
            .expect("decompress indexed .vcf.gz");
        assert_eq!(decompressed, stdout_run.stdout);

        let index = noodles::tabix::fs::read(&tbi_path).expect("read generated .tbi");
        let hdr = index.header().expect("tabix header must be present");
        assert_eq!(
            hdr.format(),
            noodles::csi::binning_index::index::header::Format::Vcf,
            "tabix header format must be VCF (not default GFF)"
        );
        assert!(
            !hdr.reference_sequence_names().is_empty(),
            "tabix header reference_sequence_names must not be empty"
        );
        assert!(
            index
                .reference_sequences()
                .iter()
                .any(|rs| !rs.bins().is_empty()),
            "tabix reference_sequences must contain non-empty bins"
        );
    }

    // 2. 0-variant header-only VCF with --tbi still produces a valid VCF-formatted .tbi
    let empty_vcf_gz = dir.path().join("empty.vcf.gz");
    let empty_tbi = dir.path().join("empty.vcf.gz.tbi");
    let empty_run = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-R",
            "chr1:1-10",
            "-f",
            "0.99",
        ])
        .arg("--output")
        .arg(&empty_vcf_gz)
        .arg("--tbi")
        .output()
        .expect("spawn header-only --tbi");
    assert!(empty_run.status.success());
    let empty_index = noodles::tabix::fs::read(&empty_tbi).expect("read header-only .tbi");
    assert_eq!(
        empty_index.header().unwrap().format(),
        noodles::csi::binning_index::index::header::Format::Vcf
    );

    // 3. Invalid --tbi combinations fail fast before creating output files
    let bad_plain = dir.path().join("bad_plain.vcf");
    let bad_plain_run = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&bad_plain)
        .arg("--tbi")
        .output()
        .expect("spawn --tbi with plain .vcf");
    assert!(!bad_plain_run.status.success());
    assert!(!bad_plain.exists(), "bad_plain.vcf must not be created");
    assert!(String::from_utf8_lossy(&bad_plain_run.stderr)
        .contains("--tbi/--index requires --output <PATH> ending in .vcf.gz or .bgz"));

    let bad_inter = dir.path().join("bad_inter.vcf.gz");
    let bad_inter_run = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&bad_inter)
        .arg("--tbi")
        .arg("--emit-intermediate")
        .output()
        .expect("spawn --tbi with --emit-intermediate");
    assert!(!bad_inter_run.status.success());
    assert!(!bad_inter.exists(), "bad_inter.vcf.gz must not be created");
    assert!(String::from_utf8_lossy(&bad_inter_run.stderr)
        .contains("--tbi/--index is only supported for VCF output"));

    let bad_hdr_dp = dir.path().join("bad_hdr_dp.vcf.gz");
    let bad_hdr_dp_run = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&bad_hdr_dp)
        .arg("--tbi")
        .args(["-h", "--DP", "ERR"])
        .output()
        .expect("spawn --tbi with -h --DP ERR");
    assert!(!bad_hdr_dp_run.status.success());
    assert!(
        !bad_hdr_dp.exists(),
        "bad_hdr_dp.vcf.gz must not be created when -h --DP ERR is combined with --tbi"
    );
    assert!(String::from_utf8_lossy(&bad_hdr_dp_run.stderr)
        .contains("--tbi/--index is only supported for VCF output"));

    #[cfg(unix)]
    {
        let alias_vcf_gz = dir.path().join("alias_collision.vcf.gz");
        let alias_tbi = dir.path().join("alias_collision.vcf.gz.tbi");
        std::fs::write(&alias_vcf_gz, b"sentinel").expect("write sentinel");
        std::os::unix::fs::symlink(&alias_vcf_gz, &alias_tbi).expect("symlink .tbi to .vcf.gz");
        let alias_run = base_cmd()
            .args(common_args)
            .arg("--output")
            .arg(&alias_vcf_gz)
            .arg("--tbi")
            .output()
            .expect("spawn --tbi with colliding .tbi symlink");
        assert!(!alias_run.status.success());
        assert_eq!(
            std::fs::read(&alias_vcf_gz).expect("read sentinel after collision"),
            b"sentinel",
            "colliding .tbi symlink must neither truncate nor delete the target file"
        );
        assert!(
            String::from_utf8_lossy(&alias_run.stderr).contains("must not point to the same file")
        );
    }

    // 3b. --csi mutual exclusion with --tbi, .csi collision, /dev/null rejection,
    //     0-variant empty .csi roundtrip, and >512 Mbp (700 Mbp contig, pos = 600_000_100)
    //     --csi success vs --tbi clean error with zero .tmp residue.
    let both_idx_vcf = dir.path().join("both_idx.vcf.gz");
    let both_idx_run = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&both_idx_vcf)
        .args(["--tbi", "--csi"])
        .output()
        .expect("spawn --tbi --csi");
    assert!(!both_idx_run.status.success());
    assert!(
        !both_idx_vcf.exists(),
        "both_idx.vcf.gz must not be created"
    );
    assert!(String::from_utf8_lossy(&both_idx_run.stderr)
        .contains("--tbi/--index and --csi cannot be used together"));

    #[cfg(unix)]
    {
        let alias_csi_vcf = dir.path().join("alias_csi_collision.vcf.gz");
        let alias_csi = dir.path().join("alias_csi_collision.vcf.gz.csi");
        std::fs::write(&alias_csi_vcf, b"sentinel_csi").expect("write csi sentinel");
        std::os::unix::fs::symlink(&alias_csi_vcf, &alias_csi).expect("symlink .csi to .vcf.gz");
        let alias_csi_run = base_cmd()
            .args(common_args)
            .arg("--output")
            .arg(&alias_csi_vcf)
            .arg("--csi")
            .output()
            .expect("spawn --csi with colliding .csi symlink");
        assert!(!alias_csi_run.status.success());
        assert_eq!(
            std::fs::read(&alias_csi_vcf).expect("read csi sentinel"),
            b"sentinel_csi"
        );
        assert!(String::from_utf8_lossy(&alias_csi_run.stderr)
            .contains("must not point to the same file"));

        let dev_null_csi = base_cmd()
            .args(common_args)
            .args(["--output", "/dev/null", "--csi"])
            .output()
            .expect("spawn --output /dev/null --csi");
        assert!(!dev_null_csi.status.success());
        assert!(String::from_utf8_lossy(&dev_null_csi.stderr)
            .contains("--tbi/--csi requires a regular seekable --output file"));
    }

    let empty_csi_vcf = dir.path().join("empty_csi.vcf.gz");
    let empty_csi_path = dir.path().join("empty_csi.vcf.gz.csi");
    let empty_csi_run = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-R",
            "chr1:1-10",
            "-f",
            "0.99",
        ])
        .arg("--output")
        .arg(&empty_csi_vcf)
        .arg("--csi")
        .output()
        .expect("spawn header-only --csi");
    assert!(
        empty_csi_run.status.success(),
        "empty --csi failed: {}",
        String::from_utf8_lossy(&empty_csi_run.stderr)
    );
    let empty_csi_index = noodles::csi::io::Reader::new(
        std::fs::File::open(&empty_csi_path).expect("open empty .csi"),
    )
    .read_index()
    .expect("read header-only .csi");
    let empty_csi_hdr = empty_csi_index.header().expect("empty .csi VCF header");
    assert_eq!(
        empty_csi_hdr.format(),
        noodles::csi::binning_index::index::header::Format::Vcf
    );
    assert!(empty_csi_hdr.reference_sequence_names().is_empty());

    // Synthetic 700,000,000 bp contig (`chr_large`) with a variant at pos = 600,000,100:
    // sparse single-line FASTA (~20 KB real disk blocks) + .bam.csi input index.
    let large_fa = dir.path().join("large_700m.fa");
    let large_fai = dir.path().join("large_700m.fa.fai");
    let win_start_1b: usize = 599_995_001;
    let win_seq: Vec<u8> = (0..10_000usize)
        .map(|i| b"ACGT"[(i.wrapping_mul(7).wrapping_add(i / 4)) % 4])
        .collect();
    {
        use std::io::{Seek as _, SeekFrom, Write as _};
        let mut f = std::fs::File::create(&large_fa).expect("create sparse large_700m.fa");
        f.write_all(b">chr_large\n").expect("write fasta header");
        f.seek(SeekFrom::Start(11 + (win_start_1b as u64 - 1)))
            .expect("seek to 600M window");
        f.write_all(&win_seq).expect("write 600M window bases");
        f.seek(SeekFrom::Start(11 + 700_000_000))
            .expect("seek to 700M contig end");
        f.write_all(b"\n").expect("write trailing newline");
    }
    std::fs::write(
        &large_fai,
        "chr_large\t700000000\t11\t700000000\t700000001\n",
    )
    .expect("write large_700m.fa.fai");

    let large_bam = dir.path().join("large_700m.bam");
    {
        use noodles::core::Position;
        use noodles::csi::binning_index::index::reference_sequence::{
            bin::Chunk, index::BinnedIndex,
        };
        use noodles::csi::binning_index::Indexer;
        use noodles::sam::{
            alignment::{
                io::Write as _,
                record::cigar::{op::Kind, Op},
                record_buf::{Cigar, RecordBuf},
            },
            header::record::value::{map::ReferenceSequence as RefSeqMap, Map as HeaderMap},
            Header,
        };

        let rs = HeaderMap::<RefSeqMap>::builder()
            .set_length(std::num::NonZeroUsize::new(700_000_000).unwrap())
            .build()
            .expect("700M contig header");
        let hd = Header::builder()
            .add_reference_sequence("chr_large", rs)
            .build();
        let bgzf = noodles::bgzf::io::Writer::new(
            std::fs::File::create(&large_bam).expect("create large_700m.bam"),
        );
        let mut w = noodles::bam::io::Writer::from(bgzf);
        w.write_alignment_header(&hd).expect("write bam header");
        let mut bam_csi = Indexer::<BinnedIndex>::new(14, 6).expect("valid BAM CSI params");

        let read_start_1b: usize = 600_000_080;
        let win_off = read_start_1b - win_start_1b;
        let ref_50 = win_seq[win_off..win_off + 50].to_vec();
        let alt_b = match ref_50[20] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let cigar_50m: Cigar = [Op::new(Kind::Match, 50)].into_iter().collect();
        for idx in 0..6usize {
            let mut seq = ref_50.clone();
            if idx < 4 {
                seq[20] = alt_b; // pos = 600_000_080 + 20 = 600_000_100
            }
            let s_pos = Position::new(read_start_1b).unwrap();
            let e_pos = Position::new(read_start_1b + 49).unwrap();
            let rec = RecordBuf::builder()
                .set_name(format!("r600m_{idx}"))
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(s_pos)
                .set_cigar(cigar_50m.clone())
                .set_sequence(seq.into())
                .set_quality_scores(vec![40u8; 50].into())
                .build();
            let start_vp = w.get_ref().virtual_position();
            w.write_alignment_record(&hd, &rec)
                .expect("write 600M bam record");
            let end_vp = w.get_ref().virtual_position();
            bam_csi
                .add_record(Some((0, s_pos, e_pos, true)), Chunk::new(start_vp, end_vp))
                .expect("index 600M bam record");
        }
        w.try_finish().expect("finish large_700m.bam");
        let bam_csi_path = dir.path().join("large_700m.bam.csi");
        let mut csi_w = noodles::csi::io::Writer::new(
            std::fs::File::create(&bam_csi_path).expect("create large_700m.bam.csi"),
        );
        csi_w
            .write_index(&bam_csi.build(1))
            .expect("write large_700m.bam.csi");
        csi_w.into_inner().finish().expect("finish bam.csi");
    }

    let large_csi_vcf = dir.path().join("large_out.vcf.gz");
    let large_csi_idx = dir.path().join("large_out.vcf.gz.csi");
    let large_csi_run = base_cmd()
        .arg("-G")
        .arg(&large_fa)
        .arg("-b")
        .arg(&large_bam)
        .args(["-R", "chr_large:600000070-600000140", "--threads=1"])
        .arg("--output")
        .arg(&large_csi_vcf)
        .arg("--csi")
        .output()
        .expect("spawn --csi on 700M contig");
    assert!(
        large_csi_run.status.success(),
        "700M --csi run failed: {}",
        String::from_utf8_lossy(&large_csi_run.stderr)
    );
    let parsed_csi = noodles::csi::io::Reader::new(
        std::fs::File::open(&large_csi_idx).expect("open large_out.vcf.gz.csi"),
    )
    .read_index()
    .expect("read large_out.vcf.gz.csi");
    let parsed_csi_hdr = parsed_csi.header().expect("CSI VCF header present");
    assert_eq!(
        parsed_csi_hdr.format(),
        noodles::csi::binning_index::index::header::Format::Vcf
    );
    let ref_id = parsed_csi_hdr
        .reference_sequence_names()
        .get_index_of(b"chr_large".as_slice())
        .expect("chr_large registered in CSI header");
    let pos_600m = noodles::core::Position::new(600_000_100).unwrap();
    let chunks = parsed_csi
        .query(
            ref_id,
            noodles::core::region::Interval::from(pos_600m..=pos_600m),
        )
        .expect("query CSI at 600,000,100");
    assert!(
        !chunks.is_empty(),
        "CSI query at 600,000,100 returned no chunks"
    );
    {
        use std::io::BufRead as _;
        let mut bgzf_r = noodles::bgzf::io::Reader::new(
            std::fs::File::open(&large_csi_vcf).expect("open large_out.vcf.gz"),
        );
        bgzf_r
            .seek(chunks[0].start())
            .expect("seek BGZF to CSI chunk start");
        let mut queried_line = String::new();
        bgzf_r
            .read_line(&mut queried_line)
            .expect("read queried VCF line");
        assert!(
            queried_line.starts_with("chr_large\t600000100\t"),
            "CSI roundtrip seek must land on chr_large:600000100 record, got: {queried_line}"
        );
    }

    let tbi_600m_dir = dir.path().join("tbi_600m_fail");
    std::fs::create_dir(&tbi_600m_dir).expect("create tbi_600m_fail");
    let large_tbi_vcf = tbi_600m_dir.join("out.vcf.gz");
    let large_tbi_run = base_cmd()
        .arg("-G")
        .arg(&large_fa)
        .arg("-b")
        .arg(&large_bam)
        .args(["-R", "chr_large:600000070-600000140", "--threads=1"])
        .arg("--output")
        .arg(&large_tbi_vcf)
        .arg("--tbi")
        .output()
        .expect("spawn --tbi on 700M contig");
    assert!(!large_tbi_run.status.success());
    assert_ne!(large_tbi_run.status.code(), Some(101));
    let large_tbi_stderr = String::from_utf8_lossy(&large_tbi_run.stderr);
    assert!(
        large_tbi_stderr.contains("536,870,912") && large_tbi_stderr.contains("--csi"),
        "expected actionable >536,870,912 --csi hint, got: {large_tbi_stderr}"
    );
    assert!(
        !large_tbi_vcf.exists(),
        "out.vcf.gz must not exist on >512 Mbp --tbi failure"
    );
    assert!(
        !tbi_600m_dir.join("out.vcf.gz.tbi").exists(),
        ".tbi file must not exist on >512 Mbp failure"
    );
    let tmp_residue: Vec<_> = std::fs::read_dir(&tbi_600m_dir)
        .expect("read tbi_600m_fail")
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().contains(".tmp"))
        .collect();
    assert!(
        tmp_residue.is_empty(),
        "zero .tbi.tmp residue allowed after >512 Mbp --tbi failure, found: {tmp_residue:?}"
    );

    let pre_vcf_bytes = b"PREEXISTING_VCF_GZ_SENTINEL";
    let pre_tbi_bytes = b"PREEXISTING_TBI_SENTINEL";
    let pre_csi_bytes = b"PREEXISTING_CSI_SENTINEL";
    let large_tbi_idx = tbi_600m_dir.join("out.vcf.gz.tbi");
    let large_csi_sidecar = tbi_600m_dir.join("out.vcf.gz.csi");
    std::fs::write(&large_tbi_vcf, pre_vcf_bytes).expect("seed preexisting out.vcf.gz");
    std::fs::write(&large_tbi_idx, pre_tbi_bytes).expect("seed preexisting out.vcf.gz.tbi");
    std::fs::write(&large_csi_sidecar, pre_csi_bytes).expect("seed preexisting out.vcf.gz.csi");
    let large_tbi_preserve = base_cmd()
        .arg("-G")
        .arg(&large_fa)
        .arg("-b")
        .arg(&large_bam)
        .args(["-R", "chr_large:600000070-600000140", "--threads=1"])
        .arg("--output")
        .arg(&large_tbi_vcf)
        .arg("--tbi")
        .output()
        .expect("spawn --tbi over preexisting files on 700M contig");
    assert!(!large_tbi_preserve.status.success());
    assert_eq!(
        std::fs::read(&large_tbi_vcf).expect("read preexisting out.vcf.gz"),
        pre_vcf_bytes,
        "failing --tbi must leave preexisting out.vcf.gz bytes untouched"
    );
    assert_eq!(
        std::fs::read(&large_tbi_idx).expect("read preexisting out.vcf.gz.tbi"),
        pre_tbi_bytes,
        "failing --tbi must leave preexisting out.vcf.gz.tbi bytes untouched"
    );
    assert_eq!(
        std::fs::read(&large_csi_sidecar).expect("read preexisting out.vcf.gz.csi"),
        pre_csi_bytes,
        "failing pre-commit --tbi must preserve preexisting alternate .csi sidecar"
    );
    let tmp_residue_preserve: Vec<_> = std::fs::read_dir(&tbi_600m_dir)
        .expect("read tbi_600m_fail after preserve")
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().contains(".tmp"))
        .collect();
    assert!(
        tmp_residue_preserve.is_empty(),
        "zero .tmp residue allowed after preexisting --tbi failure, found: {tmp_residue_preserve:?}"
    );

    // 3c. Directory .tbi / .csi destinations fail before staging/commit and leave preexisting VCF untouched;
    //     rewriting with --tbi after --csi (and --csi after --tbi) invalidates the stale alternate sidecar
    //     while rejecting input / --stats-json alternate-sidecar collisions.
    let dir_target_vcf = dir.path().join("dir_target.vcf.gz");
    let dir_target_sentinel = b"PREEXISTING_VCF_BEFORE_DIR_IDX";
    std::fs::write(&dir_target_vcf, dir_target_sentinel).expect("seed dir_target.vcf.gz");
    for (idx_flag, idx_ext) in [("--tbi", "tbi"), ("--csi", "csi")] {
        let idx_dir = dir.path().join(format!("dir_target.vcf.gz.{idx_ext}"));
        std::fs::create_dir(&idx_dir).expect("create index destination directory");
        let dir_idx_run = base_cmd()
            .args(common_args)
            .arg("--output")
            .arg(&dir_target_vcf)
            .arg(idx_flag)
            .output()
            .expect("spawn with directory index destination");
        assert!(
            !dir_idx_run.status.success(),
            "{idx_flag} with directory destination must fail"
        );
        assert_ne!(dir_idx_run.status.code(), Some(101));
        assert_eq!(
            std::fs::read(&dir_target_vcf).expect("read dir_target.vcf.gz"),
            dir_target_sentinel,
            "directory {idx_flag} destination must leave preexisting VCF unchanged"
        );
        assert!(idx_dir.is_dir(), "{idx_flag} directory must remain intact");
        std::fs::remove_dir(&idx_dir).expect("cleanup index destination directory");
    }

    let swap_vcf = dir.path().join("sidecar_swap.vcf.gz");
    let swap_tbi = dir.path().join("sidecar_swap.vcf.gz.tbi");
    let swap_csi = dir.path().join("sidecar_swap.vcf.gz.csi");
    let swap_csi_first = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&swap_vcf)
        .arg("--csi")
        .output()
        .expect("spawn initial --csi for sidecar swap");
    assert!(
        swap_csi_first.status.success(),
        "initial --csi failed: {}",
        String::from_utf8_lossy(&swap_csi_first.stderr)
    );
    assert!(swap_csi.is_file() && !swap_tbi.exists());

    let swap_to_tbi = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&swap_vcf)
        .arg("--tbi")
        .output()
        .expect("spawn replacement --tbi over prior --csi");
    assert!(
        swap_to_tbi.status.success(),
        "replacement --tbi failed: {}",
        String::from_utf8_lossy(&swap_to_tbi.stderr)
    );
    assert!(swap_tbi.is_file(), "replacement .tbi must exist");
    assert!(
        !swap_csi.exists(),
        "stale .csi sidecar must be invalidated after --tbi replacement"
    );
    let _ = noodles::tabix::fs::read(&swap_tbi).expect("replacement .tbi must parse");

    let swap_to_csi = base_cmd()
        .args(common_args)
        .arg("--output")
        .arg(&swap_vcf)
        .arg("--csi")
        .output()
        .expect("spawn replacement --csi over prior --tbi");
    assert!(
        swap_to_csi.status.success(),
        "replacement --csi failed: {}",
        String::from_utf8_lossy(&swap_to_csi.stderr)
    );
    assert!(swap_csi.is_file(), "replacement .csi must exist");
    assert!(
        !swap_tbi.exists(),
        "stale .tbi sidecar must be invalidated after --csi replacement"
    );
    let _ = noodles::csi::io::Reader::new(std::fs::File::open(&swap_csi).expect("open swap .csi"))
        .read_index()
        .expect("replacement .csi must parse");

    #[cfg(unix)]
    {
        let alt_stats_vcf = dir.path().join("alt_stats_col.vcf.gz");
        let alt_stats_csi = dir.path().join("alt_stats_col.vcf.gz.csi");
        let stats_target = dir.path().join("protected_stats.json");
        std::fs::write(&alt_stats_vcf, b"ALT_STATS_VCF").expect("seed alt_stats_col.vcf.gz");
        std::fs::write(&stats_target, b"{\"keep\":true}").expect("seed protected_stats.json");
        std::os::unix::fs::symlink(&stats_target, &alt_stats_csi)
            .expect("symlink alternate .csi to --stats-json");
        let alt_stats_run = base_cmd()
            .args(common_args)
            .arg("--output")
            .arg(&alt_stats_vcf)
            .arg("--tbi")
            .arg("--stats-json")
            .arg(&stats_target)
            .output()
            .expect("spawn --tbi with alternate .csi colliding with --stats-json");
        assert!(!alt_stats_run.status.success());
        assert!(String::from_utf8_lossy(&alt_stats_run.stderr)
            .contains("must not point to the same file"));
        assert_eq!(
            std::fs::read(&alt_stats_vcf).expect("read alt_stats_col.vcf.gz"),
            b"ALT_STATS_VCF"
        );
        assert_eq!(
            std::fs::read(&stats_target).expect("read protected_stats.json"),
            b"{\"keep\":true}"
        );

        let alt_in_vcf = dir.path().join("alt_input_col.vcf.gz");
        let alt_in_csi = dir.path().join("alt_input_col.vcf.gz.csi");
        let micro_bam_abs = workspace_root().join("fixtures/micro/micro.bam");
        let micro_bam_len = std::fs::metadata(&micro_bam_abs)
            .expect("stat micro.bam")
            .len();
        std::fs::write(&alt_in_vcf, b"ALT_INPUT_VCF").expect("seed alt_input_col.vcf.gz");
        std::os::unix::fs::symlink(&micro_bam_abs, &alt_in_csi)
            .expect("symlink alternate .csi to input BAM");
        let alt_in_run = base_cmd()
            .args(common_args)
            .arg("--output")
            .arg(&alt_in_vcf)
            .arg("--tbi")
            .output()
            .expect("spawn --tbi with alternate .csi colliding with input BAM");
        assert!(!alt_in_run.status.success());
        assert!(
            String::from_utf8_lossy(&alt_in_run.stderr).contains("must not point to the same file")
        );
        assert_eq!(
            std::fs::read(&alt_in_vcf).expect("read alt_input_col.vcf.gz"),
            b"ALT_INPUT_VCF"
        );
        assert_eq!(
            std::fs::metadata(&micro_bam_abs)
                .expect("stat micro.bam after")
                .len(),
            micro_bam_len
        );
    }

    // 4. --parity and --compat vardictjava / vardictjava-1.8.3 / 1.8.3 match default stdout byte-for-byte; unknown --compat fails with Unsupported
    for compat_args in [
        vec!["--parity"],
        vec!["--compat", "vardictjava"],
        vec!["--compat", "vardictjava-1.8.3"],
        vec!["--compat=1.8.3"],
    ] {
        let run = base_cmd()
            .args(common_args)
            .args(&compat_args)
            .output()
            .expect("spawn --parity / --compat");
        assert!(
            run.status.success(),
            "{compat_args:?} failed: {}",
            String::from_utf8_lossy(&run.stderr)
        );
        assert_eq!(run.stdout, stdout_run.stdout);
    }

    let bad_compat = base_cmd()
        .args(common_args)
        .args(["--compat", "foo"])
        .output()
        .expect("spawn invalid --compat");
    assert!(!bad_compat.status.success());
    let bad_compat_stderr = String::from_utf8_lossy(&bad_compat.stderr);
    assert!(
        bad_compat_stderr.contains("unsupported:")
            && bad_compat_stderr.contains("--compat foo not supported"),
        "expected Unsupported error for --compat foo, got: {bad_compat_stderr}"
    );
}

#[test]
fn upstream_toml_manifest_present_and_pinned() {
    let upstream_path = workspace_root().join("UPSTREAM.toml");
    let content = std::fs::read_to_string(&upstream_path)
        .unwrap_or_else(|e| panic!("failed to read {}: {e}", upstream_path.display()));
    for expected in ["0886261", "009e017", "1.8.3"] {
        assert!(
            content.contains(expected),
            "UPSTREAM.toml must contain '{expected}', got:\n{content}"
        );
    }
}

#[test]
fn broken_pipe_stdout_and_stderr_exit_cleanly_and_preserve_stats_json() {
    use std::io::{BufRead as _, BufReader, Read as _};

    let dir = tempfile::TempDir::new().expect("tempdir");
    // Repeat micro.bed intervals 20x under `-p` so uncompressed output (~1.1 MB)
    // far exceeds the 64 KB BufWriter + 64 KB OS pipe buffer, forcing mid-stream
    // EPIPE (`BrokenPipe`) while `-th 4` workers are active.
    let repeated_bed = dir.path().join("repeated_micro.bed");
    let mut bed_text = String::new();
    for i in 0..20 {
        bed_text.push_str(&format!(
            "chr1\t40\t260\tmicro_chr1_{i}\nchr2\t20\t250\tmicro_chr2_{i}\n"
        ));
    }
    std::fs::write(&repeated_bed, &bed_text).expect("write repeated_micro.bed");

    // 1. Captured stderr + dropped stdout after 1 line -> exit 0, zero panic text, valid stats.json
    let stats_captured = dir.path().join("stats_captured_stderr.json");
    let mut cmd_a = base_cmd();
    cmd_a
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-p",
            "-th",
            "4",
            "-y",
        ])
        .arg("--stats-json")
        .arg(&stats_captured)
        .arg(&repeated_bed)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child_a = cmd_a.spawn().expect("spawn vardictrust for stdout EPIPE");
    drop(cmd_a);

    let mut first_line = String::new();
    {
        let stdout_a = child_a.stdout.take().expect("child stdout");
        let mut reader = BufReader::new(stdout_a);
        let n = reader
            .read_line(&mut first_line)
            .expect("read first VCF header line");
        assert!(n > 0, "expected at least one line on stdout");
        assert!(
            first_line.starts_with("##fileformat=VCF"),
            "unexpected first stdout line: {first_line}"
        );
    } // drop child stdout immediately after 1 line -> downstream EPIPE

    let mut stderr_bytes = Vec::new();
    if let Some(mut err_pipe) = child_a.stderr.take() {
        err_pipe
            .read_to_end(&mut stderr_bytes)
            .expect("drain child stderr");
    }
    let status_a = child_a.wait().expect("wait child_a");
    let stderr_str = String::from_utf8_lossy(&stderr_bytes);
    assert!(
        status_a.success(),
        "BrokenPipe on stdout must exit 0, got {status_a:?}, stderr:\n{stderr_str}"
    );
    #[cfg(unix)]
    assert_eq!(status_a.signal(), None, "child died by signal on EPIPE");
    assert_ne!(status_a.code(), Some(101), "child panicked on EPIPE");
    assert!(
        !stderr_str.contains("panicked"),
        "stderr must not contain panic message: {stderr_str}"
    );

    // 2. Closed stderr under `-y` + dropped stdout after 1 line + `--stats-json` -> exit 0 + valid JSON
    let stats_closed_err = dir.path().join("stats_closed_stderr.json");
    let mut cmd_b = base_cmd();
    cmd_b
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "-p",
            "-th",
            "4",
            "-y",
        ])
        .arg("--stats-json")
        .arg(&stats_closed_err)
        .arg(&repeated_bed)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child_b = cmd_b
        .spawn()
        .expect("spawn vardictrust with piped stderr and stdout");
    drop(cmd_b);
    // Close parent's stderr read end immediately so `-y` verbose writes hit EPIPE (`BrokenPipe`).
    drop(child_b.stderr.take());

    {
        let stdout_b = child_b.stdout.take().expect("child_b stdout");
        let mut reader = BufReader::new(stdout_b);
        let mut line = String::new();
        let n = reader.read_line(&mut line).expect("read first line");
        assert!(n > 0 && line.starts_with("##fileformat=VCF"));
    }
    let status_b = child_b.wait().expect("wait child_b");
    assert!(
        status_b.success(),
        "BrokenPipe on both `-y` stderr and stdout must exit 0, got {status_b:?}"
    );
    #[cfg(unix)]
    assert_eq!(status_b.signal(), None, "child_b died by signal");
    assert_ne!(status_b.code(), Some(101), "child_b panicked");

    for stats_path in [&stats_captured, &stats_closed_err] {
        let text = std::fs::read_to_string(stats_path).unwrap_or_else(|e| {
            panic!(
                "stats-json must be preserved on BrokenPipe ({}): {e}",
                stats_path.display()
            )
        });
        let trimmed = text.trim();
        assert!(
            trimmed.starts_with('{') && trimmed.ends_with('}'),
            "stats-json must be a complete JSON object, got:\n{text}"
        );
        for key in [
            "\"mode\": \"Simple\"",
            "\"threads\": 4",
            "\"regions_count\": 40",
            "\"tiles_count\":",
            "\"elapsed_ms\":",
            "\"peak_rss_kb\":",
            "\"exceptions_caught\": 0",
        ] {
            assert!(
                text.contains(key),
                "stats-json ({}) missing '{key}', got:\n{text}",
                stats_path.display()
            );
        }
    }
}

#[test]
fn output_and_stats_json_reject_input_collisions_and_leave_no_empty_residue() {
    let dir = tempfile::TempDir::new().expect("tempdir");
    let root = workspace_root();

    let ref_fa = dir.path().join("micro.ref.fa");
    let ref_fai = dir.path().join("micro.ref.fa.fai");
    let tumor_bam = dir.path().join("tumor.bam");
    let tumor_bai = dir.path().join("tumor.bam.bai");
    let normal_bam = dir.path().join("normal.bam");
    let normal_bai = dir.path().join("normal.bam.bai");
    let bed = dir.path().join("micro.bed");

    std::fs::copy(root.join("fixtures/micro/micro.ref.fa"), &ref_fa).expect("copy ref.fa");
    std::fs::copy(root.join("fixtures/micro/micro.ref.fa.fai"), &ref_fai).expect("copy ref.fa.fai");
    std::fs::copy(root.join("fixtures/micro/micro.bam"), &tumor_bam).expect("copy tumor.bam");
    std::fs::copy(root.join("fixtures/micro/micro.bam.bai"), &tumor_bai)
        .expect("copy tumor.bam.bai");
    std::fs::copy(root.join("fixtures/micro/micro.bam"), &normal_bam).expect("copy normal.bam");
    std::fs::copy(root.join("fixtures/micro/micro.bam.bai"), &normal_bai)
        .expect("copy normal.bam.bai");
    std::fs::copy(root.join("fixtures/micro/micro.bed"), &bed).expect("copy micro.bed");

    let protected = [
        &ref_fa,
        &ref_fai,
        &tumor_bam,
        &tumor_bai,
        &normal_bam,
        &normal_bai,
        &bed,
    ];
    let snapshots: Vec<Vec<u8>> = protected
        .iter()
        .map(|p| std::fs::read(p).expect("snapshot input"))
        .collect();

    let assert_parse_collision = |cmd: &mut Command, label: &str| {
        let out = cmd
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        assert!(!out.status.success(), "{label} must fail");
        assert_ne!(out.status.code(), Some(101), "{label} panicked");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("parse:") && stderr.contains("must not point to the same file"),
            "{label} must fail with Parse collision error, got: {stderr}"
        );
    };

    // 1. --output <bam>
    assert_parse_collision(
        base_cmd()
            .arg("-G")
            .arg(&ref_fa)
            .arg("-b")
            .arg(&tumor_bam)
            .args(["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z"])
            .arg(&bed)
            .arg("--output")
            .arg(&tumor_bam),
        "--output <bam>",
    );

    // 2. --output <bam.bai>
    assert_parse_collision(
        base_cmd()
            .arg("-G")
            .arg(&ref_fa)
            .arg("-b")
            .arg(&tumor_bam)
            .args(["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z"])
            .arg(&bed)
            .arg("--output")
            .arg(&tumor_bai),
        "--output <bam.bai>",
    );

    // 3. -i -b "<tumor>|<normal>" --output <normal>
    let paired_arg = format!("{}|{}", tumor_bam.display(), normal_bam.display());
    assert_parse_collision(
        base_cmd()
            .arg("-G")
            .arg(&ref_fa)
            .arg("-i")
            .arg("-b")
            .arg(&paired_arg)
            .args(["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z"])
            .arg(&bed)
            .arg("--output")
            .arg(&normal_bam),
        "-i -b <tumor>|<normal> --output <normal>",
    );

    // 4. --output <symlink_to_ref>
    #[cfg(unix)]
    {
        let symlink_to_ref = dir.path().join("symlink_to_ref.vcf");
        std::os::unix::fs::symlink(&ref_fa, &symlink_to_ref).expect("symlink ref.fa");
        assert_parse_collision(
            base_cmd()
                .arg("-G")
                .arg(&ref_fa)
                .arg("-b")
                .arg(&tumor_bam)
                .args(["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z"])
                .arg(&bed)
                .arg("--output")
                .arg(&symlink_to_ref),
            "--output <symlink_to_ref>",
        );
    }

    // 5. --stats-json <bed>
    assert_parse_collision(
        base_cmd()
            .arg("-G")
            .arg(&ref_fa)
            .arg("-b")
            .arg(&tumor_bam)
            .args(["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z"])
            .arg(&bed)
            .arg("--stats-json")
            .arg(&bed),
        "--stats-json <bed>",
    );

    // Verify zero truncation on any input/companion file
    for (p, expected) in protected.iter().zip(snapshots.iter()) {
        let actual = std::fs::read(p).expect("read protected input after collision checks");
        assert!(
            !actual.is_empty() && &actual == expected,
            "input file {} was truncated or modified!",
            p.display()
        );
    }

    // 6. --output /dev/null --stats-json /dev/null succeeds on Unix
    #[cfg(unix)]
    {
        let dev_null = base_cmd()
            .arg("-G")
            .arg(&ref_fa)
            .arg("-b")
            .arg(&tumor_bam)
            .args([
                "-R",
                "chr1:40-260",
                "--threads=1",
                "--output",
                "/dev/null",
                "--stats-json",
                "/dev/null",
            ])
            .output()
            .expect("spawn --output /dev/null --stats-json /dev/null");
        assert!(
            dev_null.status.success(),
            "--output /dev/null --stats-json /dev/null failed: {}",
            String::from_utf8_lossy(&dev_null.stderr)
        );
    }

    // 7. Malformed `-R chr1:bad --output new.vcf.gz` leaves NO 28-byte `new.vcf.gz` residue
    let new_vcf_gz = dir.path().join("new.vcf.gz");
    let new_stats = dir.path().join("new_stats.json");
    let bad_region = base_cmd()
        .arg("-G")
        .arg(&ref_fa)
        .arg("-b")
        .arg(&tumor_bam)
        .args(["-R", "chr1:bad", "--threads=1"])
        .arg("--output")
        .arg(&new_vcf_gz)
        .arg("--stats-json")
        .arg(&new_stats)
        .output()
        .expect("spawn malformed -R chr1:bad --output new.vcf.gz");
    assert!(!bad_region.status.success(), "-R chr1:bad must fail");
    let bad_stderr = String::from_utf8_lossy(&bad_region.stderr);
    assert!(
        bad_stderr.contains("parse:"),
        "expected Parse error on -R chr1:bad, got: {bad_stderr}"
    );
    assert!(
        !new_vcf_gz.exists(),
        "malformed -R chr1:bad must leave NO 28-byte new.vcf.gz residue"
    );
    assert!(
        !new_stats.exists(),
        "malformed -R chr1:bad must not commit stats.json"
    );
}

#[test]
fn bgzf_tbi_somatic_amplicon_and_sv_end_to_end() {
    use noodles::csi::BinningIndex as _;
    use std::io::Read as _;

    ensure_fastas_converted();
    let droot = data_root();
    let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let bam_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
    let dir = tempfile::TempDir::new().expect("tempdir");

    let query_bgzf_tbi = |vcf_path: &Path, tbi_path: &Path, region_str: &str| -> Vec<String> {
        // Decompress via `bgzf::io::IndexedReader` to verify valid BGZF framing
        let mut bgzf_indexed = noodles::bgzf::io::IndexedReader::new(
            std::fs::File::open(vcf_path).expect("open BGZF"),
            noodles::bgzf::gzi::Index::default(),
        );
        let mut raw_vcf = String::new();
        bgzf_indexed
            .read_to_string(&mut raw_vcf)
            .expect("decompress BGZF stream");
        assert!(
            raw_vcf.contains("#CHROM\tPOS\t"),
            "BGZF output {} missing VCF header",
            vcf_path.display()
        );

        // Read `.tbi` via `noodles::tabix` and verify both binning index chunks and VCF query records
        let index = noodles::tabix::fs::read(tbi_path).expect("read .tbi");
        let hdr = index.header().expect("tabix header");
        assert_eq!(
            hdr.format(),
            noodles::csi::binning_index::index::header::Format::Vcf
        );
        let region: noodles::core::Region = region_str.parse().expect("parse query region");
        let ref_seq_id = hdr
            .reference_sequence_names()
            .get_index_of(region.name())
            .expect("contig present in .tbi header");
        let chunks = index
            .query(ref_seq_id, region.interval())
            .expect("query .tbi chunks");
        assert!(
            !chunks.is_empty(),
            "expected non-empty .tbi chunks for {region_str} in {}",
            tbi_path.display()
        );

        // Seek BGZF virtual-position chunks and collect overlapping VCF lines (honoring INFO/END=)
        let mut vcf_reader = noodles::vcf::io::IndexedReader::new(
            std::fs::File::open(vcf_path).expect("open indexed VCF"),
            index,
        );
        let vcf_header = vcf_reader.read_header().expect("read VCF header");
        let query = vcf_reader
            .query(&vcf_header, &region)
            .expect("query indexed VCF");
        query
            .records()
            .map(|r| {
                let rec = r.expect("valid VCF record");
                let pos = rec
                    .variant_start()
                    .expect("POS present")
                    .expect("valid POS")
                    .get();
                format!(
                    "{}\t{pos}\t.\t{}\t{}\t.\t.\t{}",
                    rec.reference_sequence_name(),
                    rec.reference_bases(),
                    rec.alternate_bases().as_ref(),
                    rec.info().as_ref(),
                )
            })
            .collect()
    };

    // 1. Somatic: `--output som.vcf.gz --tbi` (`-b "tumor|normal"`)
    let som_vcf_gz = dir.path().join("som.vcf.gz");
    let som_tbi = dir.path().join("som.vcf.gz.tbi");
    let som_bams = format!(
        "{}|{}",
        bam_dir.join("ArgumentNA_Tumor.bam").display(),
        bam_dir.join("ArgumentNA_Normal.bam").display()
    );
    let som_run = base_cmd()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&som_bams)
        .args([
            "-R",
            "chr7:140453010-140453158:testbed",
            "-z",
            "-f",
            "0.001",
            "--threads=2",
        ])
        .arg("--output")
        .arg(&som_vcf_gz)
        .arg("--tbi")
        .output()
        .expect("spawn somatic --tbi");
    assert!(
        som_run.status.success(),
        "somatic --tbi failed: {}",
        String::from_utf8_lossy(&som_run.stderr)
    );
    let som_hits = query_bgzf_tbi(&som_vcf_gz, &som_tbi, "chr7:140453030-140453040");
    assert!(
        som_hits.iter().any(|l| l.contains("STATUS=")),
        "expected somatic STATUS= record in chr7:140453030-140453040, got: {som_hits:?}"
    );

    // 2. Amplicon: `--output amp.vcf.bgz --index` (`-a`)
    let amp_bed = dir.path().join("amp.bed");
    std::fs::write(&amp_bed, "chr1\t81\t140\tmicro_amp\t0\t+\t81\t140\n").expect("write amp.bed");
    let amp_vcf_bgz = dir.path().join("amp.vcf.bgz");
    let amp_tbi = dir.path().join("amp.vcf.bgz.tbi");
    let amp_run = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-a",
            "30:0.5",
            "-f",
            "0.01",
            "-r",
            "1",
            "-z",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "--threads=2",
        ])
        .arg(&amp_bed)
        .arg("--output")
        .arg(&amp_vcf_bgz)
        .arg("--index")
        .output()
        .expect("spawn amplicon .vcf.bgz --index");
    assert!(
        amp_run.status.success(),
        "amplicon --index failed: {}",
        String::from_utf8_lossy(&amp_run.stderr)
    );
    let amp_hits = query_bgzf_tbi(&amp_vcf_bgz, &amp_tbi, "chr1:95-105");
    assert!(
        amp_hits
            .iter()
            .any(|l| l.starts_with("chr1\t101\t") && (l.contains("GDAMP=") || l.contains("TLAMP="))),
        "expected amplicon GDAMP/TLAMP record at chr1:101, got: {amp_hits:?}"
    );

    // 3. Symbolic SV: `--output sv.vcf.gz --tbi`, mid-span query between POS=89700386 and END=89712332
    let sv_vcf_gz = dir.path().join("sv.vcf.gz");
    let sv_tbi = dir.path().join("sv.vcf.gz.tbi");
    let sv_bam = bam_dir.join("Colo829.chr10.DELDiscReverse.bam");
    let sv_run = base_cmd()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&sv_bam)
        .args([
            "-R",
            "chr10:89712340-89713976:testbed",
            "-z",
            "-f",
            "0.001",
            "--threads=2",
        ])
        .arg("--output")
        .arg(&sv_vcf_gz)
        .arg("--tbi")
        .output()
        .expect("spawn SV --tbi");
    assert!(
        sv_run.status.success(),
        "SV --tbi failed: {}",
        String::from_utf8_lossy(&sv_run.stderr)
    );
    // Mid-span window chr10:89706000-89706100 sits >5.6 kbp past POS=89700386 and >6.2 kbp
    // before INFO/END=89712332, containing zero point variants; only `END=` indexing returns `<DEL>`.
    let sv_hits = query_bgzf_tbi(&sv_vcf_gz, &sv_tbi, "chr10:89706000-89706100");
    assert!(
        sv_hits
            .iter()
            .any(|l| l.starts_with("chr10\t89700386\t") && l.contains("\t<DEL>\t") && l.contains("END=89712332")),
        "mid-span .tbi query must recover symbolic <DEL> spanning POS=89700386..END=89712332, got: {sv_hits:?}"
    );
}

#[test]
fn hostile_missing_qual_huge_deletion_and_i32_min_tlen_do_not_panic_or_oom() {
    use noodles::core::Position;
    use noodles::sam::alignment::{
        record::{
            cigar::{op::Kind, Op},
            Flags,
        },
        record_buf::{Cigar, QualityScores, RecordBuf},
    };

    let dir = tempfile::TempDir::new().expect("tempdir");
    let ref_fa = dir.path().join("hostile_ref.fa");
    let ref_fai = dir.path().join("hostile_ref.fa.fai");
    let ref_len = 5000usize;
    std::fs::write(&ref_fa, format!(">chr1\n{}\n", "A".repeat(ref_len))).expect("write ref.fa");
    std::fs::write(&ref_fai, format!("chr1\t{ref_len}\t6\t{ref_len}\t5001\n"))
        .expect("write ref.fa.fai");

    let mut snv_seq = vec![b'A'; 50];
    snv_seq[20] = b'C'; // SNV at chr1:100 when alignment_start == 80
    let match_50: Cigar = [Op::new(Kind::Match, 50)].into_iter().collect();

    // 1. `*` missing base quality scores (`QualityScores::default()`)
    let missing_qual_read = RecordBuf::builder()
        .set_name("missing_qual_star")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(75usize).unwrap())
        .set_cigar(match_50.clone())
        .set_sequence(snv_seq.clone().into())
        .set_quality_scores(QualityScores::default())
        .build();

    // 2. Valid high-quality SNV support reads at chr1:80 (variant at chr1:100)
    let valid_snv_1 = RecordBuf::builder()
        .set_name("valid_snv_1")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(80usize).unwrap())
        .set_cigar(match_50.clone())
        .set_sequence(snv_seq.clone().into())
        .set_quality_scores(vec![40u8; 50].into())
        .build();
    let valid_snv_2 = RecordBuf::builder()
        .set_name("valid_snv_2")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(80usize).unwrap())
        .set_cigar(match_50)
        .set_sequence(snv_seq.into())
        .set_quality_scores(vec![40u8; 50].into())
        .build();

    // 3. Paired read with `TLEN = i32::MIN` (-2147483648) and soft-clip
    let sc_cigar: Cigar = [Op::new(Kind::SoftClip, 10), Op::new(Kind::Match, 40)]
        .into_iter()
        .collect();
    let i32_min_tlen_read = RecordBuf::builder()
        .set_name("tlen_i32_min")
        .set_flags(Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED)
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(90usize).unwrap())
        .set_mate_reference_sequence_id(0)
        .set_mate_alignment_start(Position::try_from(500usize).unwrap())
        .set_template_length(i32::MIN)
        .set_cigar(sc_cigar)
        .set_sequence(vec![b'A'; 50].into())
        .set_quality_scores(vec![35u8; 50].into())
        .build();

    // 4. `1M268435455D1M` (28-bit max BAM CIGAR deletion op)
    let huge_del_cigar: Cigar = [
        Op::new(Kind::Match, 1),
        Op::new(Kind::Deletion, 268_435_455),
        Op::new(Kind::Match, 1),
    ]
    .into_iter()
    .collect();
    let huge_del_read = RecordBuf::builder()
        .set_name("huge_268m_del")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(120usize).unwrap())
        .set_cigar(huge_del_cigar)
        .set_sequence(b"AA".to_vec().into())
        .set_quality_scores(vec![40u8; 2].into())
        .build();

    let recs = vec![
        missing_qual_read,
        valid_snv_1,
        valid_snv_2,
        i32_min_tlen_read,
        huge_del_read,
    ];
    let hostile_bam = dir.path().join("hostile.bam");
    write_indexed_bam(&hostile_bam, "chr1", 300_000_000, &recs).expect("write hostile.bam");

    let out = base_cmd()
        .arg("-G")
        .arg(&ref_fa)
        .arg("-b")
        .arg(&hostile_bam)
        .args(["-R", "chr1:1-1000", "-f", "0.01", "--threads=2"])
        .output()
        .expect("spawn vardictrust on hostile.bam");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.success(),
        "hostile BAM must execute cleanly without OOM or panic, status={:?}, stderr:\n{stderr}",
        out.status
    );
    #[cfg(unix)]
    assert_eq!(out.status.signal(), None, "hostile BAM died by signal");
    assert_ne!(out.status.code(), Some(101), "hostile BAM panicked");
    assert!(!stderr.contains("panicked"), "unexpected panic in stderr");
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("#CHROM\tPOS\t"));
    assert!(
        stdout.contains("chr1\t100\t"),
        "valid SNV at chr1:100 must still be called alongside hostile records, got:\n{stdout}"
    );
}

#[test]
fn commons_cli_single_dash_flags_and_zero_bed_col_behavior() {
    let base_region_args = [
        "-G",
        "fixtures/micro/micro.ref.fa",
        "-b",
        "fixtures/micro/micro.bam",
        "-R",
        "chr1:40-260",
        "--threads=1",
    ];

    // Baseline default run
    let default_out = base_cmd()
        .args(base_region_args)
        .output()
        .expect("spawn default baseline");
    assert!(default_out.status.success());

    // 1. `-downsample 0.5` -> Unsupported error (exit non-zero, no panic)
    let downsample_out = base_cmd()
        .args(base_region_args)
        .args(["-downsample", "0.5"])
        .output()
        .expect("spawn -downsample 0.5");
    assert!(!downsample_out.status.success());
    assert_ne!(downsample_out.status.code(), Some(101));
    let downsample_stderr = String::from_utf8_lossy(&downsample_out.stderr);
    assert!(
        downsample_stderr.contains("unsupported:")
            && downsample_stderr
                .contains("-downsample not implemented in VarDictRust; use VarDictJava"),
        "expected Unsupported error for -downsample 0.5, got: {downsample_stderr}"
    );

    // 2. `-adaptor ACGTACGTACGT` -> accepted Commons-CLI single-dash long flag
    let adaptor_out = base_cmd()
        .args(base_region_args)
        .args(["-adaptor", "ACGTACGTACGT"])
        .output()
        .expect("spawn -adaptor ACGTACGTACGT");
    assert!(
        adaptor_out.status.success(),
        "-adaptor failed: {}",
        String::from_utf8_lossy(&adaptor_out.stderr)
    );
    assert!(String::from_utf8_lossy(&adaptor_out.stdout).contains("chr1\t101\t"));

    // 3. `-fisher` matches `--fisher` byte-for-byte
    let fisher_single = base_cmd()
        .args(base_region_args)
        .arg("-fisher")
        .output()
        .expect("spawn -fisher");
    let fisher_double = base_cmd()
        .args(base_region_args)
        .arg("--fisher")
        .output()
        .expect("spawn --fisher");
    assert!(fisher_single.status.success());
    assert!(fisher_double.status.success());
    assert_eq!(fisher_single.stdout, fisher_double.stdout);
    let fisher_vcf = String::from_utf8_lossy(&fisher_single.stdout);
    assert!(fisher_vcf.contains("SBF=") && fisher_vcf.contains("ODDRATIO="));

    // 4. `-N -fisher` preserves `-fisher` verbatim as the sample name (not rewritten to `--fisher`)
    let sample_dash_fisher = base_cmd()
        .args(base_region_args)
        .args(["-N", "-fisher"])
        .output()
        .expect("spawn -N -fisher");
    assert!(
        sample_dash_fisher.status.success(),
        "-N -fisher failed: {}",
        String::from_utf8_lossy(&sample_dash_fisher.stderr)
    );
    let sample_vcf = String::from_utf8_lossy(&sample_dash_fisher.stdout);
    assert!(
        sample_vcf.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t-fisher\n"),
        "-N -fisher must set VCF sample header to literal '-fisher', got:\n{sample_vcf}"
    );

    // 5. `-k` (bare optional-arg flag) accepted and matches default `realign = 1`
    let bare_k = base_cmd()
        .args(base_region_args)
        .arg("-k")
        .output()
        .expect("spawn bare -k");
    assert!(
        bare_k.status.success(),
        "bare -k failed: {}",
        String::from_utf8_lossy(&bare_k.stderr)
    );
    assert_eq!(bare_k.stdout, default_out.stdout);

    // 6. `-c 0`: Parse error without `-R`, accepted when `-R` is supplied
    let c0_no_region = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-c",
            "0",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "fixtures/micro/micro.bed",
        ])
        .output()
        .expect("spawn -c 0 without -R");
    assert!(
        !c0_no_region.status.success(),
        "-c 0 without -R must fail with Parse error"
    );
    assert_ne!(c0_no_region.status.code(), Some(101));
    let c0_stderr = String::from_utf8_lossy(&c0_no_region.stderr);
    assert!(
        c0_stderr.contains("parse:") && c0_stderr.contains("Invalid -c value: 0"),
        "expected Parse error for -c 0 without -R, got: {c0_stderr}"
    );

    let c0_with_region = base_cmd()
        .args(base_region_args)
        .args(["-c", "0"])
        .output()
        .expect("spawn -c 0 with -R");
    assert!(
        c0_with_region.status.success(),
        "-c 0 with -R must succeed, got stderr: {}",
        String::from_utf8_lossy(&c0_with_region.stderr)
    );
    assert_eq!(c0_with_region.stdout, default_out.stdout);

    // 7. Pre-existing --output .vcf.gz is preserved byte-for-byte on failed CLI run
    let tmp = tempfile::TempDir::new().expect("tempdir");
    let pre_vcf = tmp.path().join("existing.vcf.gz");
    std::fs::write(&pre_vcf, b"PREEXISTING_VCF_BYTES").expect("seed existing.vcf.gz");
    let fail_pre = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-R",
            "chr1:not_a_coord",
            "--output",
        ])
        .arg(&pre_vcf)
        .output()
        .expect("spawn failed run with pre-existing --output");
    assert!(!fail_pre.status.success());
    assert_eq!(
        std::fs::read(&pre_vcf).expect("read pre_vcf"),
        b"PREEXISTING_VCF_BYTES",
        "failed CLI run must not truncate pre-existing --output file"
    );

    // 8. Non-UTF-8 OS CLI argument exits cleanly (code != 101, zero panic) on Unix
    #[cfg(unix)]
    {
        use std::ffi::OsStr;
        use std::os::unix::ffi::OsStrExt as _;
        let bad_utf8 = base_cmd()
            .arg(OsStr::from_bytes(b"\xff\xfe"))
            .output()
            .expect("spawn non-UTF-8 arg");
        assert!(!bad_utf8.status.success());
        assert_ne!(bad_utf8.status.code(), Some(101), "non-UTF-8 arg panicked");
        let bad_stderr = String::from_utf8_lossy(&bad_utf8.stderr);
        assert!(
            !bad_stderr.contains("panicked") && bad_stderr.contains("not valid UTF-8"),
            "expected clean UTF-8 Parse error without panic, got: {bad_stderr}"
        );
    }

    // 9. Binary E2E runs for `-n` (sample regex), clustered `-uz 0`, `-VS LENIENT` / `STRICT`,
    //    `--no-end`, and `RAYON_NUM_THREADS=2`.
    let named_bam = tmp.path().join("sample_42_run.bam");
    let named_bai = tmp.path().join("sample_42_run.bam.bai");
    std::fs::copy(
        workspace_root().join("fixtures/micro/micro.bam"),
        &named_bam,
    )
    .expect("copy micro.bam -> sample_42_run.bam");
    std::fs::copy(
        workspace_root().join("fixtures/micro/micro.bam.bai"),
        &named_bai,
    )
    .expect("copy micro.bam.bai -> sample_42_run.bam.bai");

    let n_single = base_cmd()
        .args(["-G", "fixtures/micro/micro.ref.fa", "-b"])
        .arg(&named_bam)
        .args([
            "-R",
            "chr1:40-260",
            "-n",
            r"/sample_(\d+)_run/",
            "--threads=1",
        ])
        .output()
        .expect("spawn -n single-sample VCF");
    assert!(
        n_single.status.success(),
        "-n single-sample failed: {}",
        String::from_utf8_lossy(&n_single.stderr)
    );
    assert!(
        String::from_utf8_lossy(&n_single.stdout)
            .contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t42\n"),
        "-n must extract sample '42' into VCF header"
    );

    let paired_n_arg = format!("{}|fixtures/micro/micro.bam", named_bam.display());
    let n_paired_var = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            &paired_n_arg,
            "-R",
            "chr1:40-260",
            "-n",
            r"/sample_(\d+)_run/",
            "--emit-intermediate",
            "--threads=1",
        ])
        .output()
        .expect("spawn -n paired -R .var");
    assert!(
        n_paired_var.status.success(),
        "-n paired -R .var failed: {}",
        String::from_utf8_lossy(&n_paired_var.stderr)
    );
    let n_paired_stdout = String::from_utf8_lossy(&n_paired_var.stdout);
    assert!(
        n_paired_stdout.lines().any(|l| l.starts_with("42\t")),
        "-n paired -R .var must resolve sample column to '42', got:\n{n_paired_stdout}"
    );

    let cohort_dir = tmp.path().join("cohort").join("SAMP_ESC");
    std::fs::create_dir_all(&cohort_dir).expect("mkdir cohort/SAMP_ESC");
    let cohort_bam = cohort_dir.join("aln.bam");
    let cohort_bai = cohort_dir.join("aln.bam.bai");
    std::fs::copy(
        workspace_root().join("fixtures/micro/micro.bam"),
        &cohort_bam,
    )
    .expect("copy micro.bam -> cohort/SAMP_ESC/aln.bam");
    std::fs::copy(
        workspace_root().join("fixtures/micro/micro.bam.bai"),
        &cohort_bai,
    )
    .expect("copy micro.bam.bai -> cohort/SAMP_ESC/aln.bam.bai");
    for slash_pat in [r"/cohort\/([^/]+)\//", r"//cohort/([^/]+)//"] {
        let slash_single = base_cmd()
            .args(["-G", "fixtures/micro/micro.ref.fa", "-b"])
            .arg(&cohort_bam)
            .args(["-R", "chr1:40-260", "-n", slash_pat, "--threads=1"])
            .output()
            .expect("spawn -n slash pattern VCF");
        assert!(
            slash_single.status.success(),
            "-n {slash_pat} failed: {}",
            String::from_utf8_lossy(&slash_single.stderr)
        );
        assert!(
            String::from_utf8_lossy(&slash_single.stdout)
                .contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMP_ESC\n"),
            "-n {slash_pat} must extract SAMP_ESC without double-stripping slashes"
        );
    }

    let uz0_out = base_cmd()
        .args(base_region_args)
        .args(["-uz", "0"])
        .output()
        .expect("spawn clustered -uz 0");
    assert!(
        uz0_out.status.success(),
        "clustered -uz 0 failed: {}",
        String::from_utf8_lossy(&uz0_out.stderr)
    );
    assert!(String::from_utf8_lossy(&uz0_out.stdout).contains("chr1\t101\t"));

    let vs_lenient = base_cmd()
        .args(base_region_args)
        .args(["-VS", "LENIENT"])
        .output()
        .expect("spawn -VS LENIENT");
    assert!(
        vs_lenient.status.success(),
        "-VS LENIENT failed: {}",
        String::from_utf8_lossy(&vs_lenient.stderr)
    );
    assert_eq!(vs_lenient.stdout, default_out.stdout);

    let vs_strict = base_cmd()
        .args(base_region_args)
        .args(["-VS", "STRICT"])
        .output()
        .expect("spawn -VS STRICT");
    assert!(!vs_strict.status.success());
    assert!(String::from_utf8_lossy(&vs_strict.stderr)
        .contains("-VS STRICT not implemented in VarDictRust; use VarDictJava"));

    assert!(
        String::from_utf8_lossy(&default_out.stdout).contains(";END=101;"),
        "default -R VCF without -E/--no-end must emit ;END=101;"
    );
    let no_end_out = base_cmd()
        .args(base_region_args)
        .arg("--no-end")
        .output()
        .expect("spawn --no-end");
    assert!(
        no_end_out.status.success(),
        "--no-end failed: {}",
        String::from_utf8_lossy(&no_end_out.stderr)
    );
    let no_end_vcf = String::from_utf8_lossy(&no_end_out.stdout);
    assert!(no_end_vcf.contains("chr1\t101\t"));
    assert!(
        !no_end_vcf.contains(";END="),
        "--no-end must omit ;END= from VCF INFO column, got:\n{no_end_vcf}"
    );

    let rayon_stats = tmp.path().join("rayon_threads.json");
    let rayon_run = base_cmd()
        .env("RAYON_NUM_THREADS", "2")
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-R",
            "chr1:40-260",
            "--stats-json",
        ])
        .arg(&rayon_stats)
        .output()
        .expect("spawn with RAYON_NUM_THREADS=2");
    assert!(
        rayon_run.status.success(),
        "RAYON_NUM_THREADS=2 run failed: {}",
        String::from_utf8_lossy(&rayon_run.stderr)
    );
    let rayon_stats_text = std::fs::read_to_string(&rayon_stats).expect("read rayon_threads.json");
    assert!(
        rayon_stats_text.contains("\"threads\": 2"),
        "expected RAYON_NUM_THREADS=2 to resolve threads=2 in live binary, got:\n{rayon_stats_text}"
    );

    check_var2vcf_postfilter_flags_e2e(tmp.path());
}

fn check_var2vcf_postfilter_flags_e2e(tmp: &Path) {
    use noodles::csi::BinningIndex as _;
    use std::io::{BufRead as _, Read as _};

    ensure_fastas_converted();
    let droot = data_root();
    let fasta_dir = droot.join("VarDictJava/testdata/fastas");
    let ref_hg19 = fasta_dir.join("hg19.fa");
    let ref_grch37 = fasta_dir.join("GRCh37.fa");
    let ref_hs38dh = fasta_dir.join("hs38DH.fa");
    let bam_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");

    let run_ok = |cmd: &mut Command, label: &str| -> Vec<u8> {
        let out = cmd
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success(),
            "{label} failed (status={:?}):\n{stderr}",
            out.status
        );
        #[cfg(unix)]
        assert_eq!(out.status.signal(), None, "{label} died by signal");
        assert!(
            !stderr.contains("panicked"),
            "{label} emitted panic text:\n{stderr}"
        );
        out.stdout
    };

    let split_vcf = |raw: &[u8], label: &str| -> (Vec<u8>, Vec<Vec<u8>>) {
        let mut header = Vec::new();
        let mut records = Vec::new();
        for chunk in raw.split_inclusive(|&b| b == b'\n') {
            if chunk.starts_with(b"#") {
                header.extend_from_slice(chunk);
            } else if !chunk.is_empty() {
                records.push(chunk.to_vec());
            }
        }
        assert!(
            String::from_utf8_lossy(&header).contains("#CHROM\tPOS\t"),
            "{label} missing #CHROM header"
        );
        (header, records)
    };

    let expected_pass_subset = |raw: &[u8], label: &str| -> Vec<u8> {
        let (mut out, records) = split_vcf(raw, label);
        for rec in records {
            let line = std::str::from_utf8(&rec).expect("UTF-8 VCF record");
            let cols: Vec<&str> = line.trim_end_matches('\n').split('\t').collect();
            assert!(
                cols.len() >= 10,
                "expected >=10 VCF cols in {label}: {line}"
            );
            if cols[6] == "PASS" {
                out.extend_from_slice(&rec);
            }
        }
        out
    };

    let decompress_bgzf = |path: &Path| -> Vec<u8> {
        let mut reader = noodles::bgzf::io::Reader::new(
            std::fs::File::open(path)
                .unwrap_or_else(|e| panic!("open BGZF {}: {e}", path.display())),
        );
        let mut buf = Vec::new();
        reader
            .read_to_end(&mut buf)
            .unwrap_or_else(|e| panic!("decompress BGZF {}: {e}", path.display()));
        buf
    };

    let assert_empty_bgzf_indices = |base_args: &[&std::ffi::OsStr],
                                     prefix: &str|
     -> (Vec<u8>, Vec<u8>) {
        let tbi_vcf = tmp.join(format!("{prefix}_empty_tbi.vcf.gz"));
        let tbi_idx = tmp.join(format!("{prefix}_empty_tbi.vcf.gz.tbi"));
        let tbi_out = run_ok(
            base_cmd()
                .args(base_args)
                .arg("--pass-only")
                .arg("--output")
                .arg(&tbi_vcf)
                .arg("--tbi"),
            &format!("{prefix} --pass-only --tbi"),
        );
        assert!(tbi_out.is_empty(), "--output must keep stdout empty");
        let tbi_bytes = decompress_bgzf(&tbi_vcf);
        let parsed_tbi = noodles::tabix::fs::read(&tbi_idx).expect("read empty .tbi");
        let tbi_hdr = parsed_tbi.header().expect("empty .tbi header");
        assert_eq!(
            tbi_hdr.format(),
            noodles::csi::binning_index::index::header::Format::Vcf
        );
        assert!(tbi_hdr.reference_sequence_names().is_empty());
        assert!(parsed_tbi
            .reference_sequences()
            .iter()
            .all(|rs| rs.bins().is_empty()));

        let csi_vcf = tmp.join(format!("{prefix}_empty_csi.vcf.gz"));
        let csi_idx = tmp.join(format!("{prefix}_empty_csi.vcf.gz.csi"));
        let csi_out = run_ok(
            base_cmd()
                .args(base_args)
                .arg("--pass-only")
                .arg("--output")
                .arg(&csi_vcf)
                .arg("--csi"),
            &format!("{prefix} --pass-only --csi"),
        );
        assert!(csi_out.is_empty(), "--output must keep stdout empty");
        let csi_bytes = decompress_bgzf(&csi_vcf);
        let parsed_csi =
            noodles::csi::io::Reader::new(std::fs::File::open(&csi_idx).expect("open empty .csi"))
                .read_index()
                .expect("read empty .csi");
        let csi_hdr = parsed_csi.header().expect("empty .csi header");
        assert_eq!(
            csi_hdr.format(),
            noodles::csi::binning_index::index::header::Format::Vcf
        );
        assert!(csi_hdr.reference_sequence_names().is_empty());
        assert!(parsed_csi
            .reference_sequences()
            .iter()
            .all(|rs| rs.bins().is_empty()));

        (tbi_bytes, csi_bytes)
    };

    // 1a. Single-sample `micro.bam`: `--pass-only`, `--no-pstd-filter`, and header-only 0-record `--tbi` / `--csi`.
    let micro_mixed_args = [
        "-G",
        "fixtures/micro/micro.ref.fa",
        "-b",
        "fixtures/micro/micro.bam",
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "-z",
        "fixtures/micro/micro.bed",
        "-T",
        "8",
        "-P",
        "0",
        "-r",
        "1",
        "-f",
        "0.01",
        "--threads=1",
    ];
    let micro_default = run_ok(base_cmd().args(micro_mixed_args), "micro mixed default");
    let (micro_hdr, micro_recs) = split_vcf(&micro_default, "micro mixed default");
    assert_eq!(
        micro_recs.len(),
        2,
        "expected 1 filtered + 1 PASS on micro.bed"
    );
    assert!(
        String::from_utf8_lossy(&micro_recs[0]).contains("\tv2;p8;pSTD\t"),
        "expected chr1:101 to carry v2;p8;pSTD, got: {}",
        String::from_utf8_lossy(&micro_recs[0])
    );
    assert!(
        String::from_utf8_lossy(&micro_recs[1]).contains("\tPASS\t"),
        "expected chr2:150 to carry PASS, got: {}",
        String::from_utf8_lossy(&micro_recs[1])
    );

    let micro_pass_only = run_ok(
        base_cmd().args(micro_mixed_args).arg("--pass-only"),
        "micro --pass-only",
    );
    assert_eq!(
        micro_pass_only,
        expected_pass_subset(&micro_default, "micro mixed default"),
        "single-sample --pass-only must omit non-PASS records and preserve PASS records byte-for-byte"
    );

    let micro_no_pstd = run_ok(
        base_cmd().args(micro_mixed_args).arg("--no-pstd-filter"),
        "micro --no-pstd-filter",
    );
    let (micro_no_pstd_hdr, micro_no_pstd_recs) =
        split_vcf(&micro_no_pstd, "micro --no-pstd-filter");
    assert_eq!(micro_no_pstd_hdr, micro_hdr);
    assert_eq!(micro_no_pstd_recs.len(), 2);
    assert_eq!(micro_no_pstd_recs[1], micro_recs[1]);
    let orig_chr1_cols: Vec<&str> = std::str::from_utf8(&micro_recs[0])
        .unwrap()
        .trim_end_matches('\n')
        .split('\t')
        .collect();
    let nopstd_chr1_cols: Vec<&str> = std::str::from_utf8(&micro_no_pstd_recs[0])
        .unwrap()
        .trim_end_matches('\n')
        .split('\t')
        .collect();
    assert_eq!(orig_chr1_cols[6], "v2;p8;pSTD");
    assert_eq!(nopstd_chr1_cols[6], "v2;p8");
    for col_idx in (0..orig_chr1_cols.len()).filter(|&i| i != 6) {
        assert_eq!(
            nopstd_chr1_cols[col_idx], orig_chr1_cols[col_idx],
            "--no-pstd-filter must not alter column {col_idx}"
        );
    }

    let micro_all_filtered_strs = [
        "-G",
        "fixtures/micro/micro.ref.fa",
        "-b",
        "fixtures/micro/micro.bam",
        "-R",
        "chr1:40-260",
        "-T",
        "8",
        "-P",
        "0",
        "-r",
        "1",
        "-f",
        "0.01",
        "--threads=1",
    ];
    let micro_all_filtered_os: Vec<&std::ffi::OsStr> = micro_all_filtered_strs
        .iter()
        .map(std::ffi::OsStr::new)
        .collect();
    let micro_all_filtered_default = run_ok(
        base_cmd().args(&micro_all_filtered_os),
        "micro all-filtered default",
    );
    let (micro_empty_expected_hdr, micro_all_filtered_recs) =
        split_vcf(&micro_all_filtered_default, "micro all-filtered default");
    assert_eq!(micro_all_filtered_recs.len(), 1);
    assert!(!String::from_utf8_lossy(&micro_all_filtered_recs[0]).contains("\tPASS\t"));
    let micro_empty_pass = run_ok(
        base_cmd().args(&micro_all_filtered_os).arg("--pass-only"),
        "micro all-filtered --pass-only",
    );
    assert_eq!(micro_empty_pass, micro_empty_expected_hdr);
    let (single_tbi_bytes, single_csi_bytes) =
        assert_empty_bgzf_indices(&micro_all_filtered_os, "single");
    assert_eq!(single_tbi_bytes, micro_empty_expected_hdr);
    assert_eq!(single_csi_bytes, micro_empty_expected_hdr);

    // 1b. Single-sample real BAM `L861Q.bam`: `--no-pstd-filter` promotes sole `pSTD` -> `PASS` and strips `;pSTD` from `p8;pSTD`.
    let l861q_bam = bam_dir.join("L861Q.bam");
    let l861q_default = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&l861q_bam)
            .args([
                "-R",
                "chr7:55259400-55259600",
                "-z",
                "-f",
                "0.005",
                "--threads=1",
            ]),
        "L861Q default",
    );
    let l861q_no_pstd = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&l861q_bam)
            .args([
                "-R",
                "chr7:55259400-55259600",
                "-z",
                "-f",
                "0.005",
                "--no-pstd-filter",
                "--threads=1",
            ]),
        "L861Q --no-pstd-filter",
    );
    let (l861q_hdr, l861q_recs) = split_vcf(&l861q_default, "L861Q default");
    let (l861q_nopstd_hdr, l861q_nopstd_recs) = split_vcf(&l861q_no_pstd, "L861Q --no-pstd-filter");
    assert_eq!(l861q_nopstd_hdr, l861q_hdr);
    assert_eq!(l861q_nopstd_recs.len(), l861q_recs.len());
    let mut saw_sole_pstd_to_pass = false;
    let mut saw_multi_pstd_stripped = false;
    for (orig_rec, nopstd_rec) in l861q_recs.iter().zip(l861q_nopstd_recs.iter()) {
        let orig_cols: Vec<&str> = std::str::from_utf8(orig_rec)
            .unwrap()
            .trim_end_matches('\n')
            .split('\t')
            .collect();
        let nopstd_cols: Vec<&str> = std::str::from_utf8(nopstd_rec)
            .unwrap()
            .trim_end_matches('\n')
            .split('\t')
            .collect();
        let expected_filter = if orig_cols[6] == "pSTD" {
            saw_sole_pstd_to_pass = true;
            "PASS".to_string()
        } else {
            let kept: Vec<&str> = orig_cols[6].split(';').filter(|&t| t != "pSTD").collect();
            if kept.len() != orig_cols[6].split(';').count() {
                saw_multi_pstd_stripped = true;
            }
            kept.join(";")
        };
        assert_eq!(nopstd_cols[6], expected_filter);
        for col_idx in (0..orig_cols.len()).filter(|&i| i != 6) {
            assert_eq!(nopstd_cols[col_idx], orig_cols[col_idx]);
        }
    }
    assert!(
        saw_sole_pstd_to_pass,
        "expected sole pSTD -> PASS promotion on L861Q"
    );
    assert!(
        saw_multi_pstd_stripped,
        "expected p8;pSTD -> p8 stripping on L861Q"
    );

    let l861q_nopstd_pass = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&l861q_bam)
            .args([
                "-R",
                "chr7:55259400-55259600",
                "-z",
                "-f",
                "0.005",
                "--no-pstd-filter",
                "--pass-only",
                "--threads=1",
            ]),
        "L861Q --no-pstd-filter --pass-only",
    );
    assert_eq!(
        l861q_nopstd_pass,
        expected_pass_subset(&l861q_no_pstd, "L861Q --no-pstd-filter")
    );

    // 1b-2. Paired tumor|normal real BAMs (`Switch 57`): `--compat=off --no-pstd-filter`
    //       suppresses the paired tumor `pSTD` tag; `--compat=vardictjava` keeps it.
    let paired_tumor = bam_dir.join("threeIndels_zero_deletion_tumor.bam");
    let paired_normal = bam_dir.join("threeIndels_zero_deletion_normal.bam");
    if paired_tumor.is_file() && paired_normal.is_file() && ref_grch37.is_file() {
        let paired_bam = format!("{}|{}", paired_tumor.display(), paired_normal.display());
        let run_paired = |extra: &[&str], label: &str| -> Vec<Vec<u8>> {
            let mut cmd = base_cmd();
            cmd.arg("-G")
                .arg(&ref_grch37)
                .arg("-b")
                .arg(&paired_bam)
                .args([
                    "-N",
                    "T|N",
                    "-R",
                    "20:62355300-62355450",
                    "--vcf",
                    "--vcf-min-depth",
                    "20",
                    "--vcf-min-vd",
                    "2",
                    "--threads=1",
                ]);
            cmd.args(extra);
            let raw = run_ok(&mut cmd, label);
            split_vcf(&raw, label).1
        };
        let pstd_count = |recs: &[Vec<u8>]| -> usize {
            recs.iter()
                .filter(|rec| {
                    std::str::from_utf8(rec)
                        .expect("utf8 VCF record")
                        .split('\t')
                        .nth(6)
                        .expect("FILTER column")
                        .split(';')
                        .any(|f| f == "pSTD")
                })
                .count()
        };
        let paired_default = run_paired(&[], "paired default");
        assert!(
            pstd_count(&paired_default) >= 2,
            "expected >= 2 paired pSTD records by default"
        );
        let paired_no_pstd_off = run_paired(
            &["--compat=off", "--no-pstd-filter"],
            "paired off --no-pstd-filter",
        );
        assert_eq!(
            pstd_count(&paired_no_pstd_off),
            0,
            "Switch 57 must suppress paired pSTD under --compat=off --no-pstd-filter"
        );
        let paired_no_pstd_vj = run_paired(
            &["--compat=vardictjava", "--no-pstd-filter"],
            "paired vardictjava --no-pstd-filter",
        );
        assert_eq!(
            pstd_count(&paired_no_pstd_vj),
            pstd_count(&paired_default),
            "frozen --compat=vardictjava must keep upstream paired pSTD"
        );
    }

    // 1c. Amplicon `MRE11a.bam -a 10:0.95`: mixed `--pass-only` + header-only 0-record `--tbi` & `--csi`.
    let mre11a_bam = bam_dir.join("MRE11a.bam");
    let mre11a_bed = tmp.join("mre11a_amp.bed");
    std::fs::write(
        &mre11a_bed,
        "11\t94153228\t94153388\ttestbed\t0\t0\t94153261\t94153357\n",
    )
    .expect("write mre11a_amp.bed");

    let amp_mixed_default = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_grch37)
            .arg("-b")
            .arg(&mre11a_bam)
            .args([
                "-a",
                "10:0.95",
                "-p",
                "-f",
                "0.004",
                "-z",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "--threads=1",
            ])
            .arg(&mre11a_bed),
        "MRE11a amplicon mixed default",
    );
    let (_, amp_mixed_recs) = split_vcf(&amp_mixed_default, "MRE11a amplicon mixed default");
    let amp_pass_count = amp_mixed_recs
        .iter()
        .filter(|r| String::from_utf8_lossy(r).contains("\tPASS\t"))
        .count();
    assert!(
        amp_pass_count >= 2 && amp_mixed_recs.len() > amp_pass_count,
        "expected both PASS and filtered amplicon records on MRE11a -p -f 0.004, got total={} pass={amp_pass_count}",
        amp_mixed_recs.len()
    );
    let amp_mixed_pass_only = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_grch37)
            .arg("-b")
            .arg(&mre11a_bam)
            .args([
                "-a",
                "10:0.95",
                "-p",
                "-f",
                "0.004",
                "-z",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "--pass-only",
                "--threads=1",
            ])
            .arg(&mre11a_bed),
        "MRE11a amplicon mixed --pass-only",
    );
    assert_eq!(
        amp_mixed_pass_only,
        expected_pass_subset(&amp_mixed_default, "MRE11a amplicon mixed default"),
        "amplicon --pass-only must omit filtered calls and preserve PASS calls byte-for-byte"
    );
    assert!(
        String::from_utf8_lossy(&amp_mixed_pass_only).contains("GDAMP=1;TLAMP=1;NCAMP=0;AMPFLAG=0"),
        "expected amplicon INFO tags in PASS output"
    );

    let amp_all_filtered_owned: Vec<std::ffi::OsString> = vec![
        "-G".into(),
        ref_grch37.as_os_str().to_os_string(),
        "-b".into(),
        mre11a_bam.as_os_str().to_os_string(),
        "-a".into(),
        "10:0.95".into(),
        "-f".into(),
        "0".into(),
        "-z".into(),
        "-c".into(),
        "1".into(),
        "-S".into(),
        "2".into(),
        "-E".into(),
        "3".into(),
        "-g".into(),
        "4".into(),
        "--threads=1".into(),
        mre11a_bed.as_os_str().to_os_string(),
    ];
    let amp_all_filtered_os: Vec<&std::ffi::OsStr> = amp_all_filtered_owned
        .iter()
        .map(|s| s.as_os_str())
        .collect();
    let amp_all_filtered_default = run_ok(
        base_cmd().args(&amp_all_filtered_os),
        "MRE11a amplicon all-filtered default",
    );
    let (amp_empty_expected_hdr, amp_all_filtered_recs) = split_vcf(
        &amp_all_filtered_default,
        "MRE11a amplicon all-filtered default",
    );
    assert!(
        !amp_all_filtered_recs.is_empty()
            && amp_all_filtered_recs
                .iter()
                .all(|r| !String::from_utf8_lossy(r).contains("\tPASS\t")),
        "expected non-empty all-filtered amplicon baseline under -f 0"
    );
    let (amp_tbi_bytes, amp_csi_bytes) =
        assert_empty_bgzf_indices(&amp_all_filtered_os, "amp_mre11a");
    assert_eq!(amp_tbi_bytes, amp_empty_expected_hdr);
    assert_eq!(amp_csi_bytes, amp_empty_expected_hdr);

    // 1d. `--min-splitreads`: `NA21144.chrom11.INV5Disc.bam` 0-splitread `<INV>` rescue + `Colo829.chr20.INVSV.bam` suppression.
    let inv5disc_bam = bam_dir.join("NA21144.chrom11.INV5Disc.bam");
    let inv5disc_default = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_hs38dh)
            .arg("-b")
            .arg(&inv5disc_bam)
            .args([
                "-R",
                "11:57970876-57971275",
                "-z",
                "-f",
                "0.001",
                "--threads=1",
            ]),
        "INV5Disc default",
    );
    let (inv5_hdr, inv5_default_recs) = split_vcf(&inv5disc_default, "INV5Disc default");
    assert!(
        inv5_default_recs
            .iter()
            .all(|r| !String::from_utf8_lossy(r).contains("\t<INV>\t")),
        "default --min-splitreads=1 must omit 0-splitread <INV> on INV5Disc"
    );

    let inv5disc_t0 = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_hs38dh)
            .arg("-b")
            .arg(&inv5disc_bam)
            .args([
                "-R",
                "11:57970876-57971275",
                "-z",
                "-f",
                "0.001",
                "--min-splitreads",
                "0",
                "--threads=1",
            ]),
        "INV5Disc --min-splitreads 0",
    );
    let (inv5_t0_hdr, inv5_t0_recs) = split_vcf(&inv5disc_t0, "INV5Disc --min-splitreads 0");
    assert_eq!(inv5_t0_hdr, inv5_hdr);
    assert_eq!(inv5_t0_recs.len(), inv5_default_recs.len() + 1);
    let rescued_inv: Vec<&Vec<u8>> = inv5_t0_recs
        .iter()
        .filter(|r| String::from_utf8_lossy(r).contains("\t<INV>\t"))
        .collect();
    assert_eq!(rescued_inv.len(), 1, "expected exactly 1 rescued <INV>");
    let rescued_inv_line = String::from_utf8_lossy(rescued_inv[0]);
    assert!(
        rescued_inv_line.starts_with("11\t57971076\t.\tT\t<INV>\t")
            && rescued_inv_line.contains(";END=57982783;")
            && rescued_inv_line.contains(";SVTYPE=INV;SVLEN=11708;SPLITREAD=0;SPANPAIR=9\t"),
        "unexpected rescued INV5Disc record: {rescued_inv_line}"
    );
    let inv5_t0_without_sv: Vec<Vec<u8>> = inv5_t0_recs
        .into_iter()
        .filter(|r| !String::from_utf8_lossy(r).contains("\t<INV>\t"))
        .collect();
    assert_eq!(
        inv5_t0_without_sv, inv5_default_recs,
        "all non-SV records on INV5Disc must remain byte-for-byte identical under --min-splitreads 0"
    );

    let inv5_vcf_gz = tmp.join("inv5disc_t0.vcf.gz");
    let inv5_tbi = tmp.join("inv5disc_t0.vcf.gz.tbi");
    run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_hs38dh)
            .arg("-b")
            .arg(&inv5disc_bam)
            .args([
                "-R",
                "11:57970876-57971275",
                "-z",
                "-f",
                "0.001",
                "--min-splitreads",
                "0",
                "--threads=1",
            ])
            .arg("--output")
            .arg(&inv5_vcf_gz)
            .arg("--tbi"),
        "INV5Disc --min-splitreads 0 --tbi",
    );
    assert_eq!(decompress_bgzf(&inv5_vcf_gz), inv5disc_t0);
    let inv5_idx = noodles::tabix::fs::read(&inv5_tbi).expect("read inv5disc .tbi");
    let mut inv5_reader = noodles::vcf::io::IndexedReader::new(
        std::fs::File::open(&inv5_vcf_gz).expect("open inv5disc.vcf.gz"),
        inv5_idx,
    );
    let inv5_vcf_hdr = inv5_reader.read_header().expect("read inv5disc header");
    let inv5_mid_region: noodles::core::Region = "11:57976000-57976100"
        .parse()
        .expect("parse mid-span region");
    let inv5_mid_hits: Vec<String> = inv5_reader
        .query(&inv5_vcf_hdr, &inv5_mid_region)
        .expect("query inv5disc mid-span")
        .records()
        .map(|r| {
            let rec = r.expect("valid inv5disc VCF record");
            format!(
                "{}:{}:{}",
                rec.reference_sequence_name(),
                rec.variant_start().unwrap().unwrap().get(),
                rec.alternate_bases().as_ref()
            )
        })
        .collect();
    assert!(
        inv5_mid_hits.iter().any(|h| h == "11:57971076:<INV>"),
        "mid-span .tbi query must recover rescued 11:57971076 T><INV>, got: {inv5_mid_hits:?}"
    );

    let invsv_bam = bam_dir.join("Colo829.chr20.INVSV.bam");
    let invsv_default = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&invsv_bam)
            .args([
                "-R",
                "chr20:46841555-46845755",
                "-z",
                "-f",
                "0.001",
                "--threads=1",
            ]),
        "Colo829.INVSV default",
    );
    let (invsv_hdr, invsv_default_recs) = split_vcf(&invsv_default, "Colo829.INVSV default");
    assert!(
        invsv_default_recs.iter().any(|r| {
            let s = String::from_utf8_lossy(r);
            s.starts_with("chr20\t46843164\t.\tT\t<INV>\t")
                && s.contains(";SPLITREAD=2;SPANPAIR=2\t")
        }),
        "expected default Colo829.INVSV to emit chr20:46843164 T><INV>"
    );
    let invsv_t100 = run_ok(
        base_cmd()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&invsv_bam)
            .args([
                "-R",
                "chr20:46841555-46845755",
                "-z",
                "-f",
                "0.001",
                "--min-splitreads",
                "100",
                "--threads=1",
            ]),
        "Colo829.INVSV --min-splitreads 100",
    );
    let (invsv_t100_hdr, invsv_t100_recs) =
        split_vcf(&invsv_t100, "Colo829.INVSV --min-splitreads 100");
    assert_eq!(invsv_t100_hdr, invsv_hdr);
    assert!(
        invsv_t100_recs
            .iter()
            .all(|r| !String::from_utf8_lossy(r).contains("\t<INV>\t")),
        "--min-splitreads 100 must omit <INV> on Colo829.INVSV"
    );
    let invsv_expected_non_sv: Vec<Vec<u8>> = invsv_default_recs
        .into_iter()
        .filter(|r| !String::from_utf8_lossy(r).contains("\t<INV>\t"))
        .collect();
    assert_eq!(invsv_t100_recs, invsv_expected_non_sv);

    // 2. Paired somatic `--paired-strict`, `--vcf-pval` (`1e-5`, `0.050`, `0.1`), `--pass-only`, and BGZF `--tbi`/`--csi`.
    let som_bams = format!(
        "{}|{}",
        bam_dir.join("ArgumentNA_Tumor.bam").display(),
        bam_dir.join("ArgumentNA_Normal.bam").display()
    );
    let som_base_owned: Vec<std::ffi::OsString> = vec![
        "-G".into(),
        ref_hg19.as_os_str().to_os_string(),
        "-b".into(),
        som_bams.clone().into(),
        "-R".into(),
        "chr7:140453010-140453158".into(),
        "-z".into(),
        "-f".into(),
        "0.001".into(),
        "--threads=1".into(),
    ];
    let som_base: Vec<&std::ffi::OsStr> = som_base_owned.iter().map(|s| s.as_os_str()).collect();

    let som_default = run_ok(base_cmd().args(&som_base), "ArgumentNA somatic default");
    let (som_default_hdr, som_default_recs) = split_vcf(&som_default, "ArgumentNA somatic default");
    assert!(
        String::from_utf8_lossy(&som_default_hdr)
            .contains("##FILTER=<ID=P0.05,Description=\"Not significant with p-value > 0.05\">\n"),
        "expected default P0.05 FILTER header"
    );
    assert_eq!(som_default_recs.len(), 5);
    assert!(
        som_default_recs.iter().any(|r| {
            let s = String::from_utf8_lossy(r);
            s.starts_with("chr7\t140453035\t")
                && s.contains("\tPASS\t")
                && s.contains("STATUS=StrongLOH;")
        }),
        "expected chr7:140453035 StrongLOH to be rescued as PASS when --paired-strict is off"
    );
    let som_default_pass = run_ok(
        base_cmd().args(&som_base).arg("--pass-only"),
        "ArgumentNA default --pass-only",
    );
    assert_eq!(
        som_default_pass,
        expected_pass_subset(&som_default, "ArgumentNA somatic default")
    );

    let som_strict = run_ok(
        base_cmd().args(&som_base).arg("--paired-strict"),
        "ArgumentNA --paired-strict",
    );
    let (som_strict_hdr, som_strict_recs) = split_vcf(&som_strict, "ArgumentNA --paired-strict");
    assert_eq!(som_strict_hdr, som_default_hdr);
    assert_eq!(som_strict_recs.len(), 5);
    assert!(
        som_strict_recs.iter().any(|r| {
            let s = String::from_utf8_lossy(r);
            s.starts_with("chr7\t140453035\t") && s.contains("\tv3;f0.001;p8;pSTD;q22.5;Q0;SN1.5\t")
        }),
        "--paired-strict must disable germline/normal rescue on chr7:140453035, got:\n{}",
        String::from_utf8_lossy(&som_strict)
    );
    assert!(
        som_strict_recs
            .iter()
            .all(|r| !String::from_utf8_lossy(r).contains("\tPASS\t")),
        "expected all 5 ArgumentNA records to be filtered under --paired-strict (default pval=0.05)"
    );
    let som_strict_pass = run_ok(
        base_cmd()
            .args(&som_base)
            .args(["--paired-strict", "--pass-only"]),
        "ArgumentNA --paired-strict --pass-only",
    );
    assert_eq!(som_strict_pass, som_strict_hdr);

    let som_strict_owned: Vec<std::ffi::OsString> = som_base_owned
        .iter()
        .cloned()
        .chain(std::iter::once("--paired-strict".into()))
        .collect();
    let som_strict_os: Vec<&std::ffi::OsStr> =
        som_strict_owned.iter().map(|s| s.as_os_str()).collect();
    let (som_empty_tbi_bytes, som_empty_csi_bytes) =
        assert_empty_bgzf_indices(&som_strict_os, "som_strict");
    assert_eq!(som_empty_tbi_bytes, som_strict_hdr);
    assert_eq!(som_empty_csi_bytes, som_strict_hdr);

    let som_pval_1e5 = run_ok(
        base_cmd()
            .args(&som_base)
            .args(["--paired-strict", "--vcf-pval", "1e-5"]),
        "ArgumentNA --paired-strict --vcf-pval 1e-5",
    );
    let (som_1e5_hdr, som_1e5_recs) =
        split_vcf(&som_pval_1e5, "ArgumentNA --paired-strict --vcf-pval 1e-5");
    let som_1e5_hdr_str = String::from_utf8_lossy(&som_1e5_hdr);
    assert!(
        som_1e5_hdr_str
            .contains("##FILTER=<ID=P1e-5,Description=\"Not significant with p-value > 1e-5\">\n")
            && !som_1e5_hdr_str.contains("ID=P1e-05")
            && !som_1e5_hdr_str.contains("ID=P0.00001"),
        "expected verbatim P1e-5 header token, got:\n{som_1e5_hdr_str}"
    );
    assert_eq!(som_1e5_recs.len(), 5);
    for rec in &som_1e5_recs {
        let cols: Vec<&str> = std::str::from_utf8(rec)
            .unwrap()
            .trim_end_matches('\n')
            .split('\t')
            .collect();
        assert!(
            cols[6].split(';').any(|t| t == "P1e-5"),
            "expected verbatim P1e-5 FILTER tag under --paired-strict --vcf-pval 1e-5, got: {}",
            cols[6]
        );
    }

    let som_pval_050 = run_ok(
        base_cmd()
            .args(&som_base)
            .args(["--paired-strict", "--vcf-pval", "0.050"]),
        "ArgumentNA --paired-strict --vcf-pval 0.050",
    );
    let (som_050_hdr, som_050_recs) =
        split_vcf(&som_pval_050, "ArgumentNA --paired-strict --vcf-pval 0.050");
    let som_050_hdr_str = String::from_utf8_lossy(&som_050_hdr);
    assert!(
        som_050_hdr_str.contains(
            "##FILTER=<ID=P0.050,Description=\"Not significant with p-value > 0.050\">\n"
        ) && !som_050_hdr_str.contains("ID=P0.05,"),
        "expected verbatim P0.050 header token, got:\n{som_050_hdr_str}"
    );
    assert_eq!(som_050_recs.len(), 5);
    assert!(
        som_050_recs.iter().any(|r| {
            let cols: Vec<&str> = std::str::from_utf8(r)
                .unwrap()
                .trim_end_matches('\n')
                .split('\t')
                .collect();
            cols[1] == "140453035" && cols[6] == "v3;f0.001;p8;pSTD;q22.5;Q0;SN1.5"
        }),
        "chr7:140453035 (SSF=0.01361 <= 0.050) must not carry P0.050"
    );
    assert_eq!(
        som_050_recs
            .iter()
            .filter(|r| {
                std::str::from_utf8(r)
                    .unwrap()
                    .trim_end_matches('\n')
                    .split('\t')
                    .nth(6)
                    .unwrap()
                    .split(';')
                    .any(|t| t == "P0.050")
            })
            .count(),
        4,
        "expected verbatim P0.050 on the 4 records with SSF > 0.050"
    );

    let som_pval_01 = run_ok(
        base_cmd()
            .args(&som_base)
            .args(["--paired-strict", "--vcf-pval", "0.1"]),
        "ArgumentNA --paired-strict --vcf-pval 0.1",
    );
    let (_, som_01_recs) = split_vcf(&som_pval_01, "ArgumentNA --paired-strict --vcf-pval 0.1");
    let som_01_pass_recs: Vec<&Vec<u8>> = som_01_recs
        .iter()
        .filter(|r| String::from_utf8_lossy(r).contains("\tPASS\t"))
        .collect();
    assert_eq!(
        som_01_pass_recs.len(),
        1,
        "expected exactly 1 PASS record (chr7:140453081) under --paired-strict --vcf-pval 0.1"
    );
    let som_01_pass_line = String::from_utf8_lossy(som_01_pass_recs[0]);
    assert!(
        som_01_pass_line.starts_with("chr7\t140453081\t")
            && som_01_pass_line.contains(";P0.01Likely\t"),
        "expected chr7:140453081 PASS LikelySomatic with ;P0.01Likely, got: {som_01_pass_line}"
    );

    let som_01_pass_only = run_ok(
        base_cmd()
            .args(&som_base)
            .args(["--paired-strict", "--vcf-pval", "0.1", "--pass-only"]),
        "ArgumentNA --paired-strict --vcf-pval 0.1 --pass-only",
    );
    assert_eq!(
        som_01_pass_only,
        expected_pass_subset(&som_pval_01, "ArgumentNA --paired-strict --vcf-pval 0.1")
    );

    let som_tbi_vcf = tmp.join("som_strict_01_pass.vcf.gz");
    let som_tbi_idx = tmp.join("som_strict_01_pass.vcf.gz.tbi");
    run_ok(
        base_cmd()
            .args(&som_base)
            .args(["--paired-strict", "--vcf-pval", "0.1", "--pass-only"])
            .arg("--output")
            .arg(&som_tbi_vcf)
            .arg("--tbi"),
        "ArgumentNA --paired-strict --vcf-pval 0.1 --pass-only --tbi",
    );
    assert_eq!(decompress_bgzf(&som_tbi_vcf), som_01_pass_only);
    let parsed_som_tbi = noodles::tabix::fs::read(&som_tbi_idx).expect("read som .tbi");
    let mut som_tbi_reader = noodles::vcf::io::IndexedReader::new(
        std::fs::File::open(&som_tbi_vcf).expect("open som_tbi_vcf"),
        parsed_som_tbi,
    );
    let som_tbi_hdr = som_tbi_reader
        .read_header()
        .expect("read som_tbi_vcf header");
    let som_region: noodles::core::Region = "chr7:140453075-140453085".parse().unwrap();
    let som_tbi_positions: Vec<usize> = som_tbi_reader
        .query(&som_tbi_hdr, &som_region)
        .expect("query som .tbi")
        .records()
        .map(|r| r.unwrap().variant_start().unwrap().unwrap().get())
        .collect();
    assert_eq!(som_tbi_positions, vec![140_453_081]);

    let som_csi_vcf = tmp.join("som_strict_01_pass_csi.vcf.gz");
    let som_csi_idx = tmp.join("som_strict_01_pass_csi.vcf.gz.csi");
    run_ok(
        base_cmd()
            .args(&som_base)
            .args(["--paired-strict", "--vcf-pval", "0.1", "--pass-only"])
            .arg("--output")
            .arg(&som_csi_vcf)
            .arg("--csi"),
        "ArgumentNA --paired-strict --vcf-pval 0.1 --pass-only --csi",
    );
    assert_eq!(decompress_bgzf(&som_csi_vcf), som_01_pass_only);
    let parsed_som_csi =
        noodles::csi::io::Reader::new(std::fs::File::open(&som_csi_idx).expect("open som .csi"))
            .read_index()
            .expect("read som .csi");
    let som_csi_hdr = parsed_som_csi.header().expect("som .csi header");
    assert_eq!(
        som_csi_hdr.format(),
        noodles::csi::binning_index::index::header::Format::Vcf
    );
    let chr7_id = som_csi_hdr
        .reference_sequence_names()
        .get_index_of(b"chr7".as_slice())
        .expect("chr7 in som .csi");
    let pos_081 = noodles::core::Position::new(140_453_081).unwrap();
    let som_csi_chunks = parsed_som_csi
        .query(
            chr7_id,
            noodles::core::region::Interval::from(pos_081..=pos_081),
        )
        .expect("query som .csi");
    assert!(!som_csi_chunks.is_empty());
    let mut som_bgzf_r = noodles::bgzf::io::Reader::new(
        std::fs::File::open(&som_csi_vcf).expect("open som_csi_vcf"),
    );
    som_bgzf_r
        .seek(som_csi_chunks[0].start())
        .expect("seek som_csi_vcf");
    let mut som_csi_line = String::new();
    som_bgzf_r
        .read_line(&mut som_csi_line)
        .expect("read som_csi_vcf line");
    assert!(
        som_csi_line.starts_with("chr7\t140453081\t"),
        "expected chr7:140453081 from CSI seek, got: {som_csi_line}"
    );

    // 3. Hostile CLI & single-dash typo rejection E2E.
    let base_reject_args = [
        "-G",
        "fixtures/micro/micro.ref.fa",
        "-b",
        "fixtures/micro/micro.bam",
        "-R",
        "chr1:40-260",
        "--threads=1",
    ];
    let over64_af = format!("0.{}", "0".repeat(64));
    let reject_cases: &[(&[&str], &str)] = &[
        (
            &["--vcf-pval", "-0.05"],
            "Invalid --vcf-pval value '-0.05': must be a finite number >= 0.0",
        ),
        (
            &["--vcf-pval=-1e-400"],
            "Invalid --vcf-pval value '-1e-400': must be a finite number >= 0.0",
        ),
        (&["--vcf-pval", "-1e-400"], "unexpected argument '-1'"),
        (
            &["--vcf-pval", "NaN"],
            "Invalid --vcf-pval value 'NaN': must contain only ASCII float characters [0-9.+-eE]",
        ),
        (
            &["--vcf-pval", "inf"],
            "Invalid --vcf-pval value 'inf': must contain only ASCII float characters [0-9.+-eE]",
        ),
        (
            &["--vcf-pval", "1e400"],
            "Invalid --vcf-pval value '1e400': must be a finite number >= 0.0",
        ),
        (
            &["--min-splitreads", "-1"],
            "Invalid --min-splitreads value '-1': must be an integer >= 0",
        ),
        (
            &["--vcf-cluster-dist", "-1"],
            "Invalid --vcf-cluster-dist value '-1': must be an integer >= 0",
        ),
        (
            &["--vcf-gt-freq", "1.5"],
            "Invalid --vcf-gt-freq value '1.5': must be a finite number in [0.0, 1.0]",
        ),
        (
            &["--vcf-af", over64_af.as_str()],
            "must be <= 64 ASCII bytes",
        ),
        (
            &["-no-pstd-filter"],
            "Unknown single-dash option '-no-pstd-filter'; did you mean '--no-pstd-filter'?",
        ),
        (
            &["-pass-only"],
            "Unknown single-dash option '-pass-only'; did you mean '--pass-only'?",
        ),
        (
            &["-paired-strict"],
            "Unknown single-dash option '-paired-strict'; did you mean '--paired-strict'?",
        ),
        (
            &["-vcf-pval", "0.01"],
            "Unknown single-dash option '-vcf-pval'; did you mean '--vcf-pval'?",
        ),
        (
            &["-min-splitreads", "0"],
            "Unknown single-dash option '-min-splitreads'; did you mean '--min-splitreads'?",
        ),
    ];
    for &(bad_args, expected_err) in reject_cases {
        let out = base_cmd()
            .args(base_reject_args)
            .args(bad_args)
            .output()
            .unwrap_or_else(|e| panic!("spawn hostile CLI {bad_args:?}: {e}"));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success(),
            "hostile CLI {bad_args:?} must fail with non-zero exit"
        );
        #[cfg(unix)]
        assert_eq!(
            out.status.signal(),
            None,
            "hostile CLI {bad_args:?} died by signal"
        );
        assert_ne!(
            out.status.code(),
            Some(101),
            "hostile CLI {bad_args:?} panicked:\n{stderr}"
        );
        assert!(
            !stderr.contains("panicked"),
            "hostile CLI {bad_args:?} emitted panic:\n{stderr}"
        );
        assert!(
            stderr.contains(expected_err),
            "hostile CLI {bad_args:?} missing expected stderr '{expected_err}', got:\n{stderr}"
        );
    }
}

#[test]
fn vcf_threshold_overrides_and_cluster_streamer_e2e() {
    use noodles::core::Position;
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record::{Flags, MappingQuality};
    use noodles::sam::alignment::record_buf::{
        data::field::Value as BufValue, Cigar, Data, RecordBuf,
    };

    let dir = tempfile::TempDir::new().expect("tempdir");

    let run_vcf = |cmd: &mut Command, label: &str| -> String {
        let out = cmd
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success(),
            "{label} failed (status={:?}):\n{stderr}",
            out.status
        );
        #[cfg(unix)]
        assert_eq!(out.status.signal(), None, "{label} died by signal");
        assert!(
            !stderr.contains("panicked"),
            "{label} emitted panic:\n{stderr}"
        );
        String::from_utf8(out.stdout).expect("UTF-8 VCF stdout")
    };

    let find_rec = |vcf: &str, pos: i32| -> Vec<String> {
        let prefix = format!("chr1\t{pos}\t");
        let line = vcf
            .lines()
            .find(|l| l.starts_with(&prefix))
            .unwrap_or_else(|| panic!("missing VCF record at chr1:{pos} in:\n{vcf}"));
        line.split('\t').map(str::to_string).collect()
    };

    let mk_match_read = |name: &str,
                         start_1: usize,
                         seq: &[u8],
                         rev: bool,
                         mapq: u8,
                         qual: u8,
                         nm: i32|
     -> RecordBuf {
        let flags = if rev {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        let cigar: Cigar = [Op::new(Kind::Match, seq.len())].into_iter().collect();
        let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(nm))]
            .into_iter()
            .collect();
        RecordBuf::builder()
            .set_name(name)
            .set_flags(flags)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(start_1).unwrap())
            .set_mapping_quality(MappingQuality::new(mapq).expect("valid mapq"))
            .set_cigar(cigar)
            .set_sequence(seq.to_vec().into())
            .set_quality_scores(vec![qual; seq.len()].into())
            .set_data(data)
            .build()
    };

    // Build a 600bp non-repetitive reference with dedicated non-overlapping loci.
    let ref_len = 600usize;
    let motif = b"CGGCCAGTTGGACCGTAGGTTCAC";
    let mut ref_bytes: Vec<u8> = (0..ref_len).map(|i| motif[i % motif.len()]).collect();
    ref_bytes[34] = b'A'; // pos 35: decoupled -f 0.005 --vcf-af 0.05 (AF = 0.03)
    ref_bytes[114] = b'C'; // pos 115: --vcf-min-depth (+ paired pSTD), --vcf-min-vd, --vcf-qmean, --vcf-sn, --vcf-max-nm
    ref_bytes[194] = b'G'; // pos 195: --vcf-gt-freq (AF = 0.70 -> 1/0 vs 1/1)
    ref_bytes[274] = b'A'; // pos 275: --vcf-mapq 0 (MQ = 5 -> Q10 disabled -> PASS)
    ref_bytes[354] = b'C'; // pos 355: --vcf-pmean 7.5 (5.0 < PMEAN < 7.5)
                           // pos 449 = G, pos 450..=471 = 11x AT (22bp, MSI=11.0, MSILEN=2), pos 472 = C: --vcf-msi 10.5
    ref_bytes[448] = b'G';
    for k in 0..11usize {
        ref_bytes[449 + 2 * k] = b'A';
        ref_bytes[449 + 2 * k + 1] = b'T';
    }
    ref_bytes[471] = b'C';

    let ref_fa = dir.path().join("thresh_ref.fa");
    let ref_fai = dir.path().join("thresh_ref.fa.fai");
    std::fs::write(
        &ref_fa,
        format!(">chr1\n{}\n", String::from_utf8(ref_bytes.clone()).unwrap()),
    )
    .expect("write thresh_ref.fa");
    std::fs::write(&ref_fai, format!("chr1\t{ref_len}\t6\t{ref_len}\t601\n"))
        .expect("write thresh_ref.fa.fai");

    let mut single_reads = Vec::new();
    let mut tumor_reads = Vec::new();
    let mut normal_reads = Vec::new();

    // Locus 1: pos 35 (amplicon 10..=60) — 3 alt + 97 ref -> DP=100, VD=3, AF=0.03
    for idx in 0..100usize {
        let start_1 = if idx % 2 == 0 { 10 } else { 11 };
        let end_1 = 60usize;
        let mut seq = ref_bytes[(start_1 - 1)..end_1].to_vec();
        let rev = idx % 2 == 1;
        if idx < 50 {
            normal_reads.push(mk_match_read(
                &format!("l1_n_{idx}"),
                start_1,
                &seq,
                rev,
                60,
                38,
                0,
            ));
        }
        if idx < 3 {
            seq[35 - start_1] = b'T';
            let r = mk_match_read(&format!("l1_alt_{idx}"), start_1, &seq, rev, 60, 38, 1);
            single_reads.push(r.clone());
            tumor_reads.push(r);
        } else {
            let r = mk_match_read(&format!("l1_ref_{idx}"), start_1, &seq, rev, 60, 38, 0);
            single_reads.push(r.clone());
            tumor_reads.push(r);
        }
    }

    // Locus 2: pos 115 (amplicon 90..=140)
    // Single/Amplicon: 2 alt (starts 90, 91; qual=35; MQ=60; NM=3 -> variant.nm=2.0) + 8 ref (DP=10, VD=2, AF=0.20, hi_check=false)
    for idx in 0..10usize {
        let start_1 = if idx % 2 == 0 { 90 } else { 91 };
        let mut seq = ref_bytes[(start_1 - 1)..140].to_vec();
        let rev = idx % 2 == 1;
        if idx < 2 {
            seq[115 - start_1] = b'G';
            single_reads.push(mk_match_read(
                &format!("l2_s_alt_{idx}"),
                start_1,
                &seq,
                rev,
                60,
                35,
                3,
            ));
        } else {
            single_reads.push(mk_match_read(
                &format!("l2_s_ref_{idx}"),
                start_1,
                &seq,
                rev,
                60,
                35,
                0,
            ));
        }
    }
    // Paired Tumor/Normal at pos 115:
    // Tumor: 6 alt ALL starting at 90 (PSTD=0!, qual=35, MQ=30, NM=3 -> nm1=2.0) + 4 ref -> dp1=10, vd1=6, af1=0.60
    // Normal: 1 alt + 9 ref -> LikelySomatic (ss_exception=false AND vd2=1 < 3 so normal_clean=false!)
    for idx in 0..10usize {
        let rev = idx % 2 == 1;
        if idx < 6 {
            let mut seq = ref_bytes[89..140].to_vec();
            seq[115 - 90] = b'G';
            tumor_reads.push(mk_match_read(
                &format!("l2_t_alt_{idx}"),
                90,
                &seq,
                rev,
                30,
                35,
                3,
            ));
        } else {
            let start_1 = if idx % 2 == 0 { 90 } else { 91 };
            let seq = ref_bytes[(start_1 - 1)..140].to_vec();
            tumor_reads.push(mk_match_read(
                &format!("l2_t_ref_{idx}"),
                start_1,
                &seq,
                rev,
                60,
                35,
                0,
            ));
        }
        let n_start = if idx % 2 == 0 { 90 } else { 91 };
        let mut n_seq = ref_bytes[(n_start - 1)..140].to_vec();
        if idx < 1 {
            n_seq[115 - n_start] = b'G';
            normal_reads.push(mk_match_read(
                &format!("l2_n_alt_{idx}"),
                n_start,
                &n_seq,
                rev,
                60,
                35,
                1,
            ));
        } else {
            normal_reads.push(mk_match_read(
                &format!("l2_n_ref_{idx}"),
                n_start,
                &n_seq,
                rev,
                60,
                35,
                0,
            ));
        }
    }

    // Locus 3: pos 195 (amplicon 170..=220) — 7 alt + 3 ref -> AF=0.70 (1/0 at gt-freq 0.2, 1/1 at gt-freq 0.35)
    for idx in 0..10usize {
        let start_1 = if idx % 2 == 0 { 170 } else { 171 };
        let mut seq = ref_bytes[(start_1 - 1)..220].to_vec();
        let rev = idx % 2 == 1;
        normal_reads.push(mk_match_read(
            &format!("l3_n_{idx}"),
            start_1,
            &seq,
            rev,
            60,
            38,
            0,
        ));
        if idx < 7 {
            seq[195 - start_1] = b'T';
            let r = mk_match_read(&format!("l3_alt_{idx}"), start_1, &seq, rev, 60, 38, 1);
            single_reads.push(r.clone());
            tumor_reads.push(r);
        } else {
            let r = mk_match_read(&format!("l3_ref_{idx}"), start_1, &seq, rev, 60, 38, 0);
            single_reads.push(r.clone());
            tumor_reads.push(r);
        }
    }

    // Locus 4: pos 275 (amplicon 250..=300) — 15 alt + 15 ref all with MQ=5, qual=45 -> Q10 by default, PASS under --vcf-mapq 0
    for idx in 0..30usize {
        let start_1 = if idx % 2 == 0 { 250 } else { 251 };
        let mut seq = ref_bytes[(start_1 - 1)..300].to_vec();
        let rev = idx % 2 == 1;
        if idx < 15 {
            seq[275 - start_1] = b'T';
            single_reads.push(mk_match_read(
                &format!("l4_alt_{idx}"),
                start_1,
                &seq,
                rev,
                5,
                45,
                1,
            ));
        } else {
            single_reads.push(mk_match_read(
                &format!("l4_ref_{idx}"),
                start_1,
                &seq,
                rev,
                5,
                45,
                0,
            ));
        }
    }

    // Locus 5: pos 355 (amplicon 349..=399) — 18 alt (starts 349, 350 -> 5.0 < PMEAN < 7.5, qual=45) + 12 ref -> AF=0.60
    for idx in 0..30usize {
        let start_1 = if idx % 2 == 0 { 349 } else { 350 };
        let mut seq = ref_bytes[(start_1 - 1)..399].to_vec();
        let rev = idx % 2 == 1;
        normal_reads.push(mk_match_read(
            &format!("l5_n_{idx}"),
            start_1,
            &seq,
            rev,
            60,
            45,
            0,
        ));
        if idx < 18 {
            seq[355 - start_1] = b'A';
            let r = mk_match_read(&format!("l5_alt_{idx}"), start_1, &seq, rev, 60, 45, 1);
            single_reads.push(r.clone());
            tumor_reads.push(r);
        } else {
            let r = mk_match_read(&format!("l5_ref_{idx}"), start_1, &seq, rev, 60, 45, 0);
            single_reads.push(r.clone());
            tumor_reads.push(r);
        }
    }

    // Locus 6: pos 449 (amplicon 435..=489, len 55) — 3 reads deleting 450..=451 (AT) + 22 ref -> MSI=11.0, MSILEN=2, AF=0.12
    for idx in 0..25usize {
        let start_1 = if idx % 2 == 0 { 435 } else { 436 };
        let rev = idx % 2 == 1;
        let flags = if rev {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        if idx < 3 {
            let left_len = 449 - start_1 + 1;
            let right_len = 489 - 451;
            let mut seq = Vec::with_capacity(left_len + right_len);
            seq.extend_from_slice(&ref_bytes[(start_1 - 1)..449]);
            seq.extend_from_slice(&ref_bytes[451..489]);
            let cigar: Cigar = [
                Op::new(Kind::Match, left_len),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Match, right_len),
            ]
            .into_iter()
            .collect();
            let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(2i32))]
                .into_iter()
                .collect();
            let r = RecordBuf::builder()
                .set_name(format!("l6_del_{idx}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(cigar)
                .set_sequence(seq.clone().into())
                .set_quality_scores(vec![38u8; seq.len()].into())
                .set_data(data)
                .build();
            single_reads.push(r.clone());
            tumor_reads.push(r);
            let n_seq = ref_bytes[(start_1 - 1)..489].to_vec();
            normal_reads.push(mk_match_read(
                &format!("l6_n_ref_{idx}"),
                start_1,
                &n_seq,
                rev,
                60,
                38,
                0,
            ));
        } else {
            let seq = ref_bytes[(start_1 - 1)..489].to_vec();
            let r = mk_match_read(&format!("l6_ref_{idx}"), start_1, &seq, rev, 60, 38, 0);
            single_reads.push(r.clone());
            tumor_reads.push(r);
            let n_seq = ref_bytes[(start_1 - 1)..489].to_vec();
            normal_reads.push(mk_match_read(
                &format!("l6_n_ref_{idx}"),
                start_1,
                &n_seq,
                rev,
                60,
                38,
                0,
            ));
        }
    }

    single_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
    tumor_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
    normal_reads.sort_by_key(|r| r.alignment_start().unwrap().get());

    let single_bam = dir.path().join("single.bam");
    let tumor_bam = dir.path().join("tumor.bam");
    let normal_bam = dir.path().join("normal.bam");
    write_indexed_bam(&single_bam, "chr1", ref_len, &single_reads).expect("write single.bam");
    write_indexed_bam(&tumor_bam, "chr1", ref_len, &tumor_reads).expect("write tumor.bam");
    write_indexed_bam(&normal_bam, "chr1", ref_len, &normal_reads).expect("write normal.bam");

    let amp_bed = dir.path().join("loci_amp.bed");
    std::fs::write(
        &amp_bed,
        concat!(
            "chr1\t9\t60\tG1\t0\t+\t15\t55\n",
            "chr1\t89\t140\tG2\t0\t+\t95\t135\n",
            "chr1\t169\t220\tG3\t0\t+\t175\t215\n",
            "chr1\t249\t300\tG4\t0\t+\t255\t295\n",
            "chr1\t348\t399\tG5\t0\t+\t352\t395\n",
            "chr1\t434\t489\tG6\t0\t+\t440\t485\n",
        ),
    )
    .expect("write loci_amp.bed");

    let som_bams = format!("{}|{}", tumor_bam.display(), normal_bam.display());

    let run_simple = |extra: &[&str], label: &str| -> String {
        run_vcf(
            base_cmd()
                .arg("-G")
                .arg(&ref_fa)
                .arg("-b")
                .arg(&single_bam)
                .args(["-R", "chr1:1-520", "-f", "0.005", "--threads=1"])
                .args(extra),
            label,
        )
    };
    let run_amp = |extra: &[&str], label: &str| -> String {
        run_vcf(
            base_cmd()
                .arg("-G")
                .arg(&ref_fa)
                .arg("-b")
                .arg(&single_bam)
                .args([
                    "-a",
                    "10:0.95",
                    "-f",
                    "0.005",
                    "-z",
                    "-c",
                    "1",
                    "-S",
                    "2",
                    "-E",
                    "3",
                    "-g",
                    "4",
                    "--threads=1",
                ])
                .args(extra)
                .arg(&amp_bed),
            label,
        )
    };
    let run_som = |extra: &[&str], label: &str| -> String {
        run_vcf(
            base_cmd()
                .arg("-G")
                .arg(&ref_fa)
                .arg("-b")
                .arg(&som_bams)
                .args(["-R", "chr1:1-520", "-f", "0.005", "--threads=1"])
                .args(extra),
            label,
        )
    };

    // Baseline runs across Simple, Amplicon, and Paired Somatic.
    let base_simple = run_simple(&[], "baseline simple");
    let base_amp = run_amp(&[], "baseline amp");
    let base_som = run_som(&[], "baseline somatic");

    for (mode_name, base_vcf) in [
        ("simple", &base_simple),
        ("amp", &base_amp),
        ("somatic", &base_som),
    ] {
        assert_eq!(
            find_rec(base_vcf, 35)[6],
            "PASS",
            "{mode_name} pos 35 baseline"
        );
        assert!(
            find_rec(base_vcf, 35)[9].starts_with("0/1:"),
            "{mode_name} pos 35 baseline GT"
        );
        assert_eq!(
            find_rec(base_vcf, 115)[6],
            "PASS",
            "{mode_name} pos 115 baseline"
        );
        assert!(
            find_rec(base_vcf, 195)[9].starts_with("1/0:"),
            "{mode_name} pos 195 baseline GT 1/0"
        );
        assert_eq!(
            find_rec(base_vcf, 355)[6],
            "p8",
            "{mode_name} pos 355 baseline p8"
        );
        assert!(
            !find_rec(base_vcf, 449)[6].contains("MSI12"),
            "{mode_name} pos 449 baseline must not have MSI12"
        );
    }
    assert_eq!(find_rec(&base_simple, 275)[6], "Q10");
    assert_eq!(find_rec(&base_amp, 275)[6], "Q10");

    // 1. Decoupled `-f 0.005 --vcf-af 0.05` + 8. `--vcf-gt-freq 0.35` + 6. `--vcf-pmean 7.5` + 10. `--vcf-msi 10.5`
    for (mode_name, vcf) in [
        (
            "simple",
            run_simple(
                &[
                    "--vcf-af",
                    "0.05",
                    "--vcf-gt-freq",
                    "0.35",
                    "--vcf-pmean",
                    "7.5",
                    "--vcf-msi",
                    "10.5",
                ],
                "simple af/gt/pmean/msi",
            ),
        ),
        (
            "amp",
            run_amp(
                &[
                    "--vcf-af",
                    "0.05",
                    "--vcf-gt-freq",
                    "0.35",
                    "--vcf-pmean",
                    "7.5",
                    "--vcf-msi",
                    "10.5",
                ],
                "amp af/gt/pmean/msi",
            ),
        ),
        (
            "somatic",
            run_som(
                &[
                    "--vcf-af",
                    "0.05",
                    "--vcf-gt-freq",
                    "0.35",
                    "--vcf-pmean",
                    "7.5",
                    "--vcf-msi",
                    "10.5",
                ],
                "somatic af/gt/pmean/msi",
            ),
        ),
    ] {
        assert!(
            vcf.contains("##FILTER=<ID=f0.05,"),
            "{mode_name} f0.05 header"
        );
        assert!(
            vcf.contains("##FILTER=<ID=p7.5,"),
            "{mode_name} p7.5 header"
        );
        assert!(
            vcf.contains("##FILTER=<ID=MSI10.5,"),
            "{mode_name} MSI10.5 header"
        );
        assert_eq!(
            find_rec(&vcf, 35)[6],
            "f0.05",
            "{mode_name} pos 35 decoupled f0.05"
        );
        assert!(
            find_rec(&vcf, 35)[9].starts_with("0/0:"),
            "{mode_name} pos 35 GT 0/0 under --vcf-af 0.05"
        );
        assert!(
            find_rec(&vcf, 195)[9].starts_with("1/1:"),
            "{mode_name} pos 195 GT 1/1 under --vcf-gt-freq 0.35"
        );
        assert_eq!(find_rec(&vcf, 355)[6], "p7.5", "{mode_name} pos 355 p7.5");
        assert!(
            find_rec(&vcf, 449)[6].contains("MSI10.5"),
            "{mode_name} pos 449 MSI10.5, got {}",
            find_rec(&vcf, 449)[6]
        );
    }

    // 2–5, 7: `--vcf-min-depth` (+ paired `pSTD`), `--vcf-min-vd`, `--vcf-qmean`, `--vcf-mapq 0`, `--vcf-sn`, `--vcf-max-nm`
    for (mode_name, vcf) in [
        (
            "simple",
            run_simple(
                &[
                    "--vcf-min-depth",
                    "15",
                    "--vcf-min-vd",
                    "4",
                    "--vcf-qmean",
                    "40.5",
                    "--vcf-mapq",
                    "0",
                    "--vcf-pmean",
                    "5.0",
                    "--vcf-sn",
                    "25.5",
                    "--vcf-max-nm",
                    "1.5",
                ],
                "simple depth/vd/qmean/mapq0/sn/nm",
            ),
        ),
        (
            "amp",
            run_amp(
                &[
                    "--vcf-min-depth",
                    "15",
                    "--vcf-min-vd",
                    "4",
                    "--vcf-qmean",
                    "40.5",
                    "--vcf-mapq",
                    "0",
                    "--vcf-pmean",
                    "5.0",
                    "--vcf-sn",
                    "25.5",
                    "--vcf-max-nm",
                    "1.5",
                ],
                "amp depth/vd/qmean/mapq0/sn/nm",
            ),
        ),
    ] {
        for hdr_id in ["d15", "v4", "q40.5", "Q0", "p5.0", "SN25.5", "NM1.5"] {
            assert!(
                vcf.contains(&format!("##FILTER=<ID={hdr_id},")),
                "{mode_name} missing header ID={hdr_id}"
            );
        }
        assert_eq!(
            find_rec(&vcf, 115)[6],
            "d15;v4;q40.5;SN25.5;NM1.5",
            "{mode_name} pos 115 combined filters"
        );
        assert_eq!(
            find_rec(&vcf, 275)[6],
            "PASS",
            "{mode_name} --vcf-mapq 0 must disable Q10 via defined() zero override"
        );
        assert_eq!(
            find_rec(&vcf, 355)[6],
            "PASS",
            "{mode_name} --vcf-pmean 5.0 rescue"
        );
    }

    // Paired Somatic `--vcf-min-depth 8` -> `pSTD` interaction (`dp1=10 >= 8`, `vd1=6 < 8 && !pstd` -> `pSTD` only!)
    let som_pstd_only = run_som(
        &["--vcf-min-depth", "8", "--vcf-mapq", "0"],
        "somatic d8 pSTD",
    );
    assert!(som_pstd_only.contains("##FILTER=<ID=d8,"));
    assert!(som_pstd_only.contains("##FILTER=<ID=Q0,"));
    assert_eq!(
        find_rec(&som_pstd_only, 115)[6],
        "pSTD",
        "paired --vcf-min-depth 8 must trigger pSTD on vd1=6 < 8 without d8 on dp1=10"
    );

    // Paired Somatic combined `--vcf-min-depth 15`, `--vcf-min-vd 8`, `--vcf-qmean 40.5`, `--vcf-mapq 40`, `--vcf-sn 25.5`, `--vcf-max-nm 1.5`
    let som_combined = run_som(
        &[
            "--vcf-min-depth",
            "15",
            "--vcf-min-vd",
            "8",
            "--vcf-qmean",
            "40.5",
            "--vcf-mapq",
            "40",
            "--vcf-pmean",
            "5.0",
            "--vcf-sn",
            "25.5",
            "--vcf-max-nm",
            "1.5",
        ],
        "somatic combined filters",
    );
    for hdr_id in ["d15", "v8", "q40.5", "Q40", "p5.0", "SN25.5", "NM1.5"] {
        assert!(
            som_combined.contains(&format!("##FILTER=<ID={hdr_id},")),
            "somatic missing header ID={hdr_id}"
        );
    }
    assert_eq!(
        find_rec(&som_combined, 115)[6],
        "d15;v8;pSTD;q40.5;Q40;SN25.5;NM1.5"
    );
    assert_eq!(find_rec(&som_combined, 355)[6], "PASS");

    // 11. `--vcf-cluster-dist 10` (`Cluster10bp`, `--pass-only`, `AMPBIAS` probe, and `<SV>` `splitreads < opt_T` flush across `--tile-size 50`)
    let cl_len = 200usize;
    let mut cl_ref: Vec<u8> = (0..cl_len).map(|i| motif[i % motif.len()]).collect();
    cl_ref[47] = b'A'; // pos 48 (Tile 1: 1..=50)
    cl_ref[53] = b'C'; // pos 54 (Tile 2: 51..=100; 54 - 48 = 6 < 10)
    cl_ref[55] = b'G'; // pos 56 (Tile 2: 51..=100; 56 - 48 = 8 < 10)
    cl_ref[139] = b'G'; // pos 140 (Tile 3: 101..=150; unclustered PASS)
    let cl_fa = dir.path().join("cluster_ref.fa");
    let cl_fai = dir.path().join("cluster_ref.fa.fai");
    std::fs::write(
        &cl_fa,
        format!(">chr1\n{}\n", String::from_utf8(cl_ref.clone()).unwrap()),
    )
    .expect("write cluster_ref.fa");
    std::fs::write(&cl_fai, format!("chr1\t{cl_len}\t6\t{cl_len}\t201\n"))
        .expect("write cluster_ref.fa.fai");

    let record_filters = |vcf: &str| -> Vec<(String, String)> {
        vcf.lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                (c[1].to_string(), c[6].to_string())
            })
            .collect()
    };

    // 11a. Simple & Paired Somatic across `--tile-size 50`
    let mut cl_t_reads = Vec::new();
    let mut cl_n_reads = Vec::new();
    for idx in 0..20usize {
        let s1 = 30 + (idx % 6);
        let mut seq = cl_ref[(s1 - 1)..(s1 - 1 + 40)].to_vec();
        let rev = idx % 2 == 1;
        cl_n_reads.push(mk_match_read(
            &format!("cl_n1_{idx}"),
            s1,
            &seq,
            rev,
            60,
            38,
            0,
        ));
        if idx < 10 {
            seq[48 - s1] = b'T';
            seq[54 - s1] = b'T';
            cl_t_reads.push(mk_match_read(
                &format!("cl_t1_alt_{idx}"),
                s1,
                &seq,
                rev,
                60,
                38,
                2,
            ));
        } else {
            cl_t_reads.push(mk_match_read(
                &format!("cl_t1_ref_{idx}"),
                s1,
                &seq,
                rev,
                60,
                38,
                0,
            ));
        }
    }
    for idx in 0..20usize {
        let s1 = 120 + (idx % 6);
        let mut seq = cl_ref[(s1 - 1)..(s1 - 1 + 40)].to_vec();
        let rev = idx % 2 == 1;
        cl_n_reads.push(mk_match_read(
            &format!("cl_n2_{idx}"),
            s1,
            &seq,
            rev,
            60,
            38,
            0,
        ));
        if idx < 10 {
            seq[140 - s1] = b'T';
            cl_t_reads.push(mk_match_read(
                &format!("cl_t2_alt_{idx}"),
                s1,
                &seq,
                rev,
                60,
                38,
                1,
            ));
        } else {
            cl_t_reads.push(mk_match_read(
                &format!("cl_t2_ref_{idx}"),
                s1,
                &seq,
                rev,
                60,
                38,
                0,
            ));
        }
    }
    cl_t_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
    cl_n_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
    let cl_t_bam = dir.path().join("cl_tumor.bam");
    let cl_n_bam = dir.path().join("cl_normal.bam");
    write_indexed_bam(&cl_t_bam, "chr1", cl_len, &cl_t_reads).expect("write cl_tumor.bam");
    write_indexed_bam(&cl_n_bam, "chr1", cl_len, &cl_n_reads).expect("write cl_normal.bam");
    let cl_som_bams = format!("{}|{}", cl_t_bam.display(), cl_n_bam.display());

    for (label, bam_arg) in [
        ("simple cluster", cl_t_bam.to_string_lossy().into_owned()),
        ("somatic cluster", cl_som_bams),
    ] {
        let cl_vcf = run_vcf(
            base_cmd()
                .arg("-G")
                .arg(&cl_fa)
                .arg("-b")
                .arg(&bam_arg)
                .args([
                    "-R",
                    "chr1:1-180",
                    "--tile-size",
                    "50",
                    "--vcf-cluster-dist",
                    "10",
                    "--threads=2",
                ]),
            label,
        );
        assert!(cl_vcf.contains("##FILTER=<ID=Cluster10bp,"));
        assert_eq!(
            record_filters(&cl_vcf),
            vec![
                ("48".to_string(), "Cluster10bp".to_string()),
                ("54".to_string(), "Cluster10bp".to_string()),
                ("140".to_string(), "PASS".to_string()),
            ]
        );

        let cl_pass = run_vcf(
            base_cmd()
                .arg("-G")
                .arg(&cl_fa)
                .arg("-b")
                .arg(&bam_arg)
                .args([
                    "-R",
                    "chr1:1-180",
                    "--tile-size",
                    "50",
                    "--vcf-cluster-dist",
                    "10",
                    "--pass-only",
                    "--threads=2",
                ]),
            &format!("{label} --pass-only"),
        );
        assert_eq!(
            record_filters(&cl_pass),
            vec![("140".to_string(), "PASS".to_string())]
        );

        let cl_raw_tok = run_vcf(
            base_cmd()
                .arg("-G")
                .arg(&cl_fa)
                .arg("-b")
                .arg(&bam_arg)
                .args([
                    "-R",
                    "chr1:1-180",
                    "--tile-size",
                    "50",
                    "--vcf-min-depth",
                    "03",
                    "--vcf-min-vd",
                    "+02",
                    "--vcf-cluster-dist",
                    "010",
                    "--threads=2",
                ]),
            &format!("{label} raw int tokens"),
        );
        assert!(
            cl_raw_tok.contains(r#"##FILTER=<ID=d03,Description="Total Depth < 03">"#),
            "{label} missing d03 header"
        );
        assert!(
            cl_raw_tok.contains(r#"##FILTER=<ID=v+02,Description="Var Depth < +02">"#),
            "{label} missing v+02 header"
        );
        assert!(
            cl_raw_tok.contains("##FILTER=<ID=Cluster010bp,")
                && cl_raw_tok.contains("within 010 bp\">"),
            "{label} missing Cluster010bp header"
        );
        assert_eq!(
            record_filters(&cl_raw_tok),
            vec![
                ("48".to_string(), "Cluster010bp".to_string()),
                ("54".to_string(), "Cluster010bp".to_string()),
                ("140".to_string(), "PASS".to_string()),
            ]
        );
    }

    // 11a-raw: Low-depth 2-read BAMs exercise verbatim `d03;v+02` in record `FILTER` tags
    // for both single-sample (`DP=2 < 3`, `hicnt=0 < 2`, `hi_check=false` under `-p`) and paired somatic!
    let mut low_s_reads = Vec::new();
    let mut low_t_reads = Vec::new();
    let mut low_n_reads = Vec::new();
    for (idx, is_alt) in [(0usize, true), (1usize, false)] {
        let s1 = 30 + idx;
        let mut seq = cl_ref[(s1 - 1)..(s1 - 1 + 40)].to_vec();
        low_n_reads.push(mk_match_read(
            &format!("low_n_{idx}"),
            s1,
            &seq,
            idx == 1,
            60,
            30,
            0,
        ));
        if is_alt {
            seq[48 - s1] = b'T';
            low_s_reads.push(mk_match_read(
                &format!("low_s_{idx}"),
                s1,
                &seq,
                false,
                60,
                20, // qual=20 < base_qual(22.5) -> hicnt=0, hi_check=false!
                1,
            ));
            low_t_reads.push(mk_match_read(
                &format!("low_t_{idx}"),
                s1,
                &seq,
                false,
                60,
                30, // qual=30 -> called in somatic; dp1=2 < 3, vd1=1 < 2, ss_exception=false!
                1,
            ));
        } else {
            low_s_reads.push(mk_match_read(
                &format!("low_s_{idx}"),
                s1,
                &seq,
                true,
                60,
                30,
                0,
            ));
            low_t_reads.push(mk_match_read(
                &format!("low_t_{idx}"),
                s1,
                &seq,
                true,
                60,
                30,
                0,
            ));
        }
    }
    let low_s_bam = dir.path().join("low_raw_single.bam");
    let low_t_bam = dir.path().join("low_raw_tumor.bam");
    let low_n_bam = dir.path().join("low_raw_normal.bam");
    write_indexed_bam(&low_s_bam, "chr1", cl_len, &low_s_reads).expect("write low_raw_single.bam");
    write_indexed_bam(&low_t_bam, "chr1", cl_len, &low_t_reads).expect("write low_raw_tumor.bam");
    write_indexed_bam(&low_n_bam, "chr1", cl_len, &low_n_reads).expect("write low_raw_normal.bam");
    for (low_label, low_bam_arg, extra_flags) in [
        (
            "simple d03;v+02",
            low_s_bam.to_string_lossy().into_owned(),
            vec!["-p", "-r", "1", "-f", "0.01"],
        ),
        (
            "somatic d03;v+02",
            format!("{}|{}", low_t_bam.display(), low_n_bam.display()),
            vec!["-r", "1", "-f", "0.01"],
        ),
    ] {
        let mut cmd = base_cmd();
        cmd.arg("-G")
            .arg(&cl_fa)
            .arg("-b")
            .arg(&low_bam_arg)
            .args(&extra_flags)
            .args([
                "-R",
                "chr1:48-48",
                "--vcf-min-depth",
                "03",
                "--vcf-min-vd",
                "+02",
                "--vcf-cluster-dist",
                "010",
                "--threads=1",
            ]);
        let low_vcf = run_vcf(&mut cmd, low_label);
        let low_rec = find_rec(&low_vcf, 48);
        assert!(
            low_rec[6].starts_with("d03;v+02"),
            "{low_label} expected record FILTER starting with d03;v+02, got {}",
            low_rec[6]
        );
    }

    // 11b. Amplicon `AMPBIAS` cluster probe (`AmpBiasSnvClusterProbe`)
    let mut cl_amp_reads = Vec::new();
    for idx in 0..10usize {
        let mut seq = cl_ref[19..70].to_vec();
        let rev = idx % 2 == 1;
        if idx < 5 {
            seq[48 - 20] = b'T';
            seq[54 - 20] = b'T';
            cl_amp_reads.push(mk_match_read(
                &format!("ca1_alt_{idx}"),
                20,
                &seq,
                rev,
                60,
                38,
                2,
            ));
        } else {
            cl_amp_reads.push(mk_match_read(
                &format!("ca1_ref_{idx}"),
                20,
                &seq,
                rev,
                60,
                38,
                0,
            ));
        }
    }
    for idx in 0..10usize {
        let mut seq = cl_ref[34..85].to_vec();
        let rev = idx % 2 == 1;
        if idx < 5 {
            seq[48 - 35] = b'T';
            cl_amp_reads.push(mk_match_read(
                &format!("ca2_alt_{idx}"),
                35,
                &seq,
                rev,
                60,
                38,
                1,
            ));
        } else {
            cl_amp_reads.push(mk_match_read(
                &format!("ca2_ref_{idx}"),
                35,
                &seq,
                rev,
                60,
                38,
                0,
            ));
        }
    }
    for idx in 0..10usize {
        let mut seq = cl_ref[119..170].to_vec();
        let rev = idx % 2 == 1;
        if idx < 5 {
            seq[140 - 120] = b'T';
            cl_amp_reads.push(mk_match_read(
                &format!("ca3_alt_{idx}"),
                120,
                &seq,
                rev,
                60,
                38,
                1,
            ));
        } else {
            cl_amp_reads.push(mk_match_read(
                &format!("ca3_ref_{idx}"),
                120,
                &seq,
                rev,
                60,
                38,
                0,
            ));
        }
    }
    cl_amp_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
    let cl_amp_bam = dir.path().join("cl_amp.bam");
    write_indexed_bam(&cl_amp_bam, "chr1", cl_len, &cl_amp_reads).expect("write cl_amp.bam");
    let cl_amp_bed = dir.path().join("cl_amp.bed");
    std::fs::write(
        &cl_amp_bed,
        "chr1\t19\t70\tGA1\t0\t+\t30\t65\nchr1\t34\t85\tGA1\t0\t+\t40\t75\nchr1\t119\t170\tGA2\t0\t+\t125\t160\n",
    )
    .expect("write cl_amp.bed");

    let amp_cl_all = run_vcf(
        base_cmd()
            .arg("-G")
            .arg(&cl_fa)
            .arg("-b")
            .arg(&cl_amp_bam)
            .args([
                "-a",
                "10:0.95",
                "-z",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "--vcf-cluster-dist",
                "10",
                "--threads=2",
            ])
            .arg(&cl_amp_bed),
        "amp cluster all",
    );
    assert_eq!(
        record_filters(&amp_cl_all),
        vec![
            ("48".to_string(), "Cluster10bp".to_string()),
            ("54".to_string(), "Cluster10bp;AMPBIAS".to_string()),
            ("140".to_string(), "PASS".to_string()),
        ]
    );

    let amp_cl_pass = run_vcf(
        base_cmd()
            .arg("-G")
            .arg(&cl_fa)
            .arg("-b")
            .arg(&cl_amp_bam)
            .args([
                "-a",
                "10:0.95",
                "-z",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "--vcf-cluster-dist",
                "10",
                "--pass-only",
                "--threads=2",
            ])
            .arg(&cl_amp_bed),
        "amp cluster --pass-only (AmpBiasSnvClusterProbe)",
    );
    assert_eq!(
        record_filters(&amp_cl_pass),
        vec![("140".to_string(), "PASS".to_string())],
        "AMPBIAS SNV at 54 must retro-tag pending PASS SNV at 48 under --pass-only"
    );

    // 11c. `<SV>` `splitreads < opt_T` flush (`SvSplitreadFlush`) across `--tile-size 50`
    let mut cl_sv_reads = Vec::new();
    for idx in 0..20usize {
        let s1 = 30 + (idx % 6);
        let rev = idx % 2 == 1;
        let flags = if rev {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        if idx < 8 {
            let mut seq = cl_ref[(s1 - 1)..(s1 - 1 + 40)].to_vec();
            seq[48 - s1] = b'T';
            seq[56 - s1] = b'A';
            cl_sv_reads.push(mk_match_read(
                &format!("sv_snv_{idx}"),
                s1,
                &seq,
                rev,
                60,
                38,
                2,
            ));
        } else if idx < 13 {
            let left_len = 51 - s1 + 1;
            let right_len = 40 - left_len;
            let mut seq = Vec::with_capacity(40);
            seq.extend_from_slice(&cl_ref[(s1 - 1)..51]);
            seq.extend_from_slice(&cl_ref[53..(53 + right_len)]);
            let cigar: Cigar = [
                Op::new(Kind::Match, left_len),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Match, right_len),
            ]
            .into_iter()
            .collect();
            let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(2i32))]
                .into_iter()
                .collect();
            cl_sv_reads.push(
                RecordBuf::builder()
                    .set_name(format!("sv_del_{idx}"))
                    .set_flags(flags)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(s1).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![38u8; 40].into())
                    .set_data(data)
                    .build(),
            );
        } else {
            let seq = cl_ref[(s1 - 1)..(s1 - 1 + 40)].to_vec();
            cl_sv_reads.push(mk_match_read(
                &format!("sv_ref_{idx}"),
                s1,
                &seq,
                rev,
                60,
                38,
                0,
            ));
        }
    }
    cl_sv_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
    let cl_sv_bam = dir.path().join("cl_sv.bam");
    write_indexed_bam(&cl_sv_bam, "chr1", cl_len, &cl_sv_reads).expect("write cl_sv.bam");

    let sv_flush_all = run_vcf(
        base_cmd()
            .arg("-G")
            .arg(&cl_fa)
            .arg("-b")
            .arg(&cl_sv_bam)
            .args([
                "-R",
                "chr1:1-100",
                "--tile-size",
                "50",
                "-L",
                "2",
                "--min-splitreads",
                "1",
                "--vcf-cluster-dist",
                "10",
                "--threads=2",
            ]),
        "SV splitread flush all",
    );
    assert_eq!(
        record_filters(&sv_flush_all),
        vec![
            ("48".to_string(), "PASS".to_string()),
            ("56".to_string(), "Cluster10bp".to_string()),
        ]
    );

    let sv_flush_pass = run_vcf(
        base_cmd()
            .arg("-G")
            .arg(&cl_fa)
            .arg("-b")
            .arg(&cl_sv_bam)
            .args([
                "-R",
                "chr1:1-100",
                "--tile-size",
                "50",
                "-L",
                "2",
                "--min-splitreads",
                "1",
                "--vcf-cluster-dist",
                "10",
                "--pass-only",
                "--threads=2",
            ]),
        "SV splitread flush --pass-only",
    );
    assert_eq!(
        record_filters(&sv_flush_pass),
        vec![("48".to_string(), "PASS".to_string())],
        "dropped <DEL> at 51 must flush pending PASS SNV 48 before clustered SNV 56"
    );

    // Single-dash `-vcf-*` typo rejection for all 11 flags (both space-separated and `=val`).
    let single_dash_typos: &[(&[&str], &str)] = &[
        (&["-vcf-af", "0.05"], "'--vcf-af'?"),
        (&["-vcf-af=0.05"], "'--vcf-af'?"),
        (&["-vcf-min-depth", "10"], "'--vcf-min-depth'?"),
        (&["-vcf-min-vd", "4"], "'--vcf-min-vd'?"),
        (&["-vcf-qmean", "25"], "'--vcf-qmean'?"),
        (&["-vcf-mapq", "0"], "'--vcf-mapq'?"),
        (&["-vcf-pmean", "7.5"], "'--vcf-pmean'?"),
        (&["-vcf-sn", "2.0"], "'--vcf-sn'?"),
        (&["-vcf-max-nm", "3.0"], "'--vcf-max-nm'?"),
        (&["-vcf-gt-freq", "0.25"], "'--vcf-gt-freq'?"),
        (&["-vcf-msi", "10.5"], "'--vcf-msi'?"),
        (&["-vcf-cluster-dist", "10"], "'--vcf-cluster-dist'?"),
        (&["-vcf-cluster-dist=10"], "'--vcf-cluster-dist'?"),
    ];
    for &(typo_args, hint_tail) in single_dash_typos {
        let out = base_cmd()
            .args([
                "-G",
                "fixtures/micro/micro.ref.fa",
                "-b",
                "fixtures/micro/micro.bam",
                "-R",
                "chr1:40-260",
                "--threads=1",
            ])
            .args(typo_args)
            .output()
            .unwrap_or_else(|e| panic!("spawn typo {typo_args:?}: {e}"));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success(),
            "typo {typo_args:?} must exit non-zero"
        );
        #[cfg(unix)]
        assert_eq!(
            out.status.signal(),
            None,
            "typo {typo_args:?} died by signal"
        );
        assert_ne!(out.status.code(), Some(101), "typo {typo_args:?} panicked");
        assert!(
            stderr.contains("Unknown single-dash option") && stderr.contains(hint_tail),
            "typo {typo_args:?} missing helpful suggestion ({hint_tail}), got:\n{stderr}"
        );
    }
}

#[test]
fn high_min_reads_and_hla_colon_contig_bed_and_region_e2e() {
    use noodles::core::Position;
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    use noodles::sam::alignment::record::{Flags, MappingQuality};
    use noodles::sam::alignment::record_buf::{Cigar, RecordBuf};

    // 1. `-r 2147483645` no-panic execution on both `micro.bam` and SV fixture `Colo829.chr20.INVSV.bam`.
    ensure_fastas_converted();
    let droot = data_root();
    let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let invsv_bam = droot.join(
        "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.INVSV.bam",
    );

    for (label, ref_arg, bam_arg, region_arg) in [
        (
            "micro -r 2147483645",
            workspace_root().join("fixtures/micro/micro.ref.fa"),
            workspace_root().join("fixtures/micro/micro.bam"),
            "chr1:40-260",
        ),
        (
            "Colo829.INVSV -r 2147483645",
            ref_hg19,
            invsv_bam,
            "chr20:46841555-46845755",
        ),
    ] {
        let out = base_cmd()
            .arg("-G")
            .arg(&ref_arg)
            .arg("-b")
            .arg(&bam_arg)
            .args(["-R", region_arg, "-r", "2147483645", "--threads=1"])
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success(),
            "{label} must exit 0 without overflow/panic (status={:?}):\n{stderr}",
            out.status
        );
        #[cfg(unix)]
        assert_eq!(out.status.signal(), None, "{label} died by signal");
        assert_ne!(out.status.code(), Some(101), "{label} panicked");
        assert!(!stderr.contains("panicked"), "{label} emitted panic");
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(
            stdout.contains("#CHROM\tPOS\t"),
            "{label} missing VCF header:\n{stdout}"
        );
        assert_eq!(
            stdout.lines().filter(|l| !l.starts_with('#')).count(),
            0,
            "{label} must emit 0 variants at -r 2147483645"
        );
    }

    // 2. GRCh38 `HLA-A*01:01:01:01` colon-contig calling via BOTH BED and `-R "HLA-A*01:01:01:01:1-60"`.
    let dir = tempfile::TempDir::new().expect("tempdir");
    let contig = "HLA-A*01:01:01:01";
    let ref_len = 120usize;
    let motif = b"CGGCCAGTTGGACCGTAGGTTCAC";
    let mut ref_bytes: Vec<u8> = (0..ref_len).map(|i| motif[i % motif.len()]).collect();
    ref_bytes[29] = b'A'; // 1-based pos 30: A -> G SNV

    let hla_fa = dir.path().join("hla.fa");
    let hla_fai = dir.path().join("hla.fa.fai");
    let header_line = format!(">{contig}\n");
    std::fs::write(
        &hla_fa,
        format!(
            "{header_line}{}\n",
            String::from_utf8(ref_bytes.clone()).unwrap()
        ),
    )
    .expect("write hla.fa");
    // Byte offset of sequence is `header_line.len()` (`1 + 17 + 1 = 19`).
    std::fs::write(
        &hla_fai,
        format!(
            "{contig}\t{ref_len}\t{}\t{ref_len}\t{}\n",
            header_line.len(),
            ref_len + 1
        ),
    )
    .expect("write hla.fa.fai");

    let mut hla_reads = Vec::new();
    for idx in 0..16usize {
        let s1 = 12 + (idx % 5);
        let mut seq = ref_bytes[(s1 - 1)..(s1 - 1 + 40)].to_vec();
        let flags = if idx % 2 == 1 {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        if idx < 8 {
            seq[30 - s1] = b'G';
        }
        let cigar: Cigar = [Op::new(Kind::Match, 40)].into_iter().collect();
        hla_reads.push(
            RecordBuf::builder()
                .set_name(format!("hla_r_{idx}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(s1).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![38u8; 40].into())
                .build(),
        );
    }
    hla_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
    let hla_bam = dir.path().join("hla.bam");
    write_indexed_bam(&hla_bam, contig, ref_len, &hla_reads).expect("write hla.bam");

    let hla_bed = dir.path().join("hla.bed");
    std::fs::write(&hla_bed, format!("{contig}\t0\t60\tHLA-A\n")).expect("write hla.bed");

    let bed_out = base_cmd()
        .arg("-G")
        .arg(&hla_fa)
        .arg("-b")
        .arg(&hla_bam)
        .args([
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "--threads=1",
        ])
        .arg(&hla_bed)
        .output()
        .expect("spawn HLA BED run");
    assert!(
        bed_out.status.success(),
        "HLA BED run failed:\n{}",
        String::from_utf8_lossy(&bed_out.stderr)
    );
    let bed_vcf = String::from_utf8(bed_out.stdout).expect("UTF-8 HLA BED VCF");

    let reg_out = base_cmd()
        .arg("-G")
        .arg(&hla_fa)
        .arg("-b")
        .arg(&hla_bam)
        .args(["-R", "HLA-A*01:01:01:01:1-60", "--threads=1"])
        .output()
        .expect("spawn HLA -R 1-60 run");
    assert!(
        reg_out.status.success(),
        "HLA -R run failed:\n{}",
        String::from_utf8_lossy(&reg_out.stderr)
    );
    let reg_vcf = String::from_utf8(reg_out.stdout).expect("UTF-8 HLA -R VCF");

    let reg_gene_out = base_cmd()
        .arg("-G")
        .arg(&hla_fa)
        .arg("-b")
        .arg(&hla_bam)
        .args([
            "-R",
            "HLA-A*01:01:01:01:1-60:HLA-A",
            "-E",
            "3",
            "--threads=1",
        ])
        .output()
        .expect("spawn HLA -R 1-60:HLA-A run");
    assert!(
        reg_gene_out.status.success(),
        "HLA -R gene run failed:\n{}",
        String::from_utf8_lossy(&reg_gene_out.stderr)
    );
    let reg_gene_vcf = String::from_utf8(reg_gene_out.stdout).expect("UTF-8 HLA -R gene VCF");

    for (label, vcf) in [
        ("BED", &bed_vcf),
        ("-R", &reg_vcf),
        ("-R:gene", &reg_gene_vcf),
    ] {
        assert!(
            vcf.contains("##contig=<ID=HLA-A*01:01:01:01,length=120>"),
            "{label} missing ##contig=<ID=HLA-A*01:01:01:01,length=120>:\n{vcf}"
        );
        let recs: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(
            recs.len(),
            1,
            "{label} expected 1 variant call, got {recs:?}"
        );
        assert!(
            recs[0].starts_with("HLA-A*01:01:01:01\t30\t.\tA\tG\t") && recs[0].contains("\tPASS\t"),
            "{label} unexpected variant record: {}",
            recs[0]
        );
    }
    assert_eq!(
        bed_vcf, reg_gene_vcf,
        "HLA BED and -R HLA-A*01:01:01:01:1-60:HLA-A outputs must match byte-for-byte"
    );
}

#[test]
fn compressed_fasta_bed_companion_index_and_fd_stream_safety_e2e() {
    use std::io::{BufRead as _, BufReader, Read as _, Write as _};

    let dir = tempfile::TempDir::new().expect("tempdir");
    let root = workspace_root();

    let src_fa = root.join("fixtures/micro/micro.ref.fa");
    let src_fai = root.join("fixtures/micro/micro.ref.fa.fai");
    let src_bam = root.join("fixtures/micro/micro.bam");
    let src_bai = root.join("fixtures/micro/micro.bam.bai");
    let src_bed = root.join("fixtures/micro/micro.bed");

    let fa_bytes = std::fs::read(&src_fa).expect("read micro.ref.fa");
    let fai_bytes = std::fs::read(&src_fai).expect("read micro.ref.fa.fai");
    let bed_bytes = std::fs::read(&src_bed).expect("read micro.bed");

    let plain_fa = dir.path().join("micro.fa");
    let plain_fai = dir.path().join("micro.fa.fai");
    let plain_bam = dir.path().join("micro.bam");
    let plain_bai = dir.path().join("micro.bam.bai");
    let plain_bed = dir.path().join("micro.bed");
    std::fs::write(&plain_fa, &fa_bytes).expect("write micro.fa");
    std::fs::write(&plain_fai, &fai_bytes).expect("write micro.fa.fai");
    std::fs::copy(&src_bam, &plain_bam).expect("copy micro.bam");
    std::fs::copy(&src_bai, &plain_bai).expect("copy micro.bam.bai");
    std::fs::write(&plain_bed, &bed_bytes).expect("write micro.bed");

    let normalize_vcf_ref = |bytes: &[u8]| -> String {
        String::from_utf8(bytes.to_vec())
            .expect("UTF-8 VCF")
            .lines()
            .map(|l| {
                if l.starts_with("##reference=") {
                    "##reference=<NORM>"
                } else {
                    l
                }
            })
            .collect::<Vec<_>>()
            .join("\n")
    };

    let bed_flags = [
        "-c",
        "1",
        "-S",
        "2",
        "-E",
        "3",
        "-g",
        "4",
        "-z",
        "--threads=1",
    ];

    // Baseline uncompressed FASTA + BAM + BED
    let baseline_out = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn baseline micro run");
    assert!(
        baseline_out.status.success(),
        "baseline run failed: {}",
        String::from_utf8_lossy(&baseline_out.stderr)
    );
    let baseline_vcf = baseline_out.stdout;
    let baseline_norm = normalize_vcf_ref(&baseline_vcf);

    // -------------------------------------------------------------------------
    // 1. BGZF `.fa.gz` + `.fai` + `.gzi` on BAM & CRAM, plain-gzip / hostile `.gzi`,
    //    extensionless `-G micro_ref`, and `<stem>.fai` (`micro_stem.fasta` + `micro_stem.fai`)
    // -------------------------------------------------------------------------
    let bgzf_fa = dir.path().join("micro.fa.gz");
    let bgzf_fai = dir.path().join("micro.fa.gz.fai");
    let bgzf_gzi = dir.path().join("micro.fa.gz.gzi");
    std::fs::write(&bgzf_fai, &fai_bytes).expect("write micro.fa.gz.fai");
    {
        let split_upos = 150usize; // split mid-chr1 across 2 BGZF blocks
        let mut w =
            noodles::bgzf::io::Writer::new(std::fs::File::create(&bgzf_fa).expect("create .fa.gz"));
        w.write_all(&fa_bytes[..split_upos]).expect("write block 0");
        w.flush().expect("flush block 0");
        let block1_cpos = w.position();
        w.write_all(&fa_bytes[split_upos..]).expect("write block 1");
        w.finish().expect("finish .fa.gz");
        let gzi = noodles::bgzf::gzi::Index::from(vec![(block1_cpos, split_upos as u64)]);
        noodles::bgzf::gzi::fs::write(&bgzf_gzi, &gzi).expect("write .fa.gz.gzi");
    }

    let bgzf_bam_out = base_cmd()
        .arg("-G")
        .arg(&bgzf_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn -G micro.fa.gz on BAM");
    assert!(
        bgzf_bam_out.status.success(),
        "-G micro.fa.gz on BAM failed: {}",
        String::from_utf8_lossy(&bgzf_bam_out.stderr)
    );
    assert_eq!(normalize_vcf_ref(&bgzf_bam_out.stdout), baseline_norm);

    // Build indexed `micro.cram` + `micro.cram.crai` from `micro.bam` + `micro.fa`
    let micro_cram = dir.path().join("micro.cram");
    {
        use noodles::core::Position;
        use noodles::sam::alignment::io::Write as _;

        let fai = noodles::fasta::fai::fs::read(&plain_fai).expect("read fai");
        let fasta_reader = noodles::fasta::io::IndexedReader::new(
            std::io::BufReader::new(std::fs::File::open(&plain_fa).expect("open fa")),
            fai,
        );
        let repo = noodles::fasta::Repository::new(
            noodles::fasta::repository::adapters::IndexedReader::new(fasta_reader),
        );
        let mut bam_rdr = noodles::bam::io::reader::Builder
            .build_from_path(&plain_bam)
            .expect("open micro.bam");
        let bam_hdr = bam_rdr.read_header().expect("read bam header");
        let mut cram_w = noodles::cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repo)
            .build_from_path(&micro_cram)
            .expect("create micro.cram");
        cram_w
            .write_alignment_header(&bam_hdr)
            .expect("write cram header");
        for rec in bam_rdr.record_bufs(&bam_hdr) {
            let rec = rec.expect("read bam record");
            cram_w
                .write_alignment_record(&bam_hdr, &rec)
                .expect("write cram record");
        }
        cram_w.try_finish(&bam_hdr).expect("finish micro.cram");

        let mut rdr =
            noodles::cram::io::Reader::new(std::fs::File::open(&micro_cram).expect("open cram"));
        let _ = rdr.read_header().expect("read cram header");
        let container_pos = rdr.position().expect("cram container pos");
        let mut container = noodles::cram::io::reader::Container::default();
        let container_len = rdr.read_container(&mut container).expect("read container");
        assert!(container_len > 0);
        let landmark = container.header().landmarks()[0] as u64;
        let slice_len = (container_len - container.header().landmarks()[0]) as u64;
        let crai = vec![
            noodles::cram::crai::Record::new(
                Some(0),
                Position::try_from(1usize).ok(),
                300,
                container_pos,
                landmark,
                slice_len,
            ),
            noodles::cram::crai::Record::new(
                Some(1),
                Position::try_from(1usize).ok(),
                260,
                container_pos,
                landmark,
                slice_len,
            ),
        ];
        noodles::cram::crai::fs::write(micro_cram.with_extension("cram.crai"), &crai)
            .expect("write micro.cram.crai");
    }

    let cram_fa_out = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&micro_cram)
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn -G micro.fa on CRAM");
    assert!(
        cram_fa_out.status.success(),
        "-G micro.fa on CRAM failed: {}",
        String::from_utf8_lossy(&cram_fa_out.stderr)
    );
    let cram_bgzf_out = base_cmd()
        .arg("-G")
        .arg(&bgzf_fa)
        .arg("-b")
        .arg(&micro_cram)
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn -G micro.fa.gz on CRAM");
    assert!(
        cram_bgzf_out.status.success(),
        "-G micro.fa.gz on CRAM failed: {}",
        String::from_utf8_lossy(&cram_bgzf_out.stderr)
    );
    assert_eq!(
        normalize_vcf_ref(&cram_bgzf_out.stdout),
        normalize_vcf_ref(&cram_fa_out.stdout)
    );

    #[cfg(unix)]
    {
        // Symlinked BGZF FASTA `-G link_dir/link.fa.gz` where `.fai` + `.gzi` exist only beside
        // canonical `real_dir/ref.fa.gz` (`WF-2`).
        let real_ref_dir = dir.path().join("real_ref_dir");
        let link_ref_dir = dir.path().join("link_ref_dir");
        std::fs::create_dir_all(&real_ref_dir).expect("mkdir real_ref_dir");
        std::fs::create_dir_all(&link_ref_dir).expect("mkdir link_ref_dir");
        let canon_bgzf_fa = real_ref_dir.join("ref.fa.gz");
        std::fs::copy(&bgzf_fa, &canon_bgzf_fa).expect("copy real_ref_dir/ref.fa.gz");
        std::fs::copy(
            dir.path().join("micro.fa.gz.fai"),
            real_ref_dir.join("ref.fa.gz.fai"),
        )
        .expect("copy real_ref_dir/ref.fa.gz.fai");
        std::fs::copy(
            dir.path().join("micro.fa.gz.gzi"),
            real_ref_dir.join("ref.fa.gz.gzi"),
        )
        .expect("copy real_ref_dir/ref.fa.gz.gzi");
        let link_bgzf_fa = link_ref_dir.join("link.fa.gz");
        std::os::unix::fs::symlink(
            std::path::Path::new("../real_ref_dir/ref.fa.gz"),
            &link_bgzf_fa,
        )
        .expect("symlink link.fa.gz -> ../real_ref_dir/ref.fa.gz");
        let sym_fa_run = base_cmd()
            .arg("-G")
            .arg(&link_bgzf_fa)
            .arg("-b")
            .arg(&micro_cram)
            .args(bed_flags)
            .arg(&plain_bed)
            .output()
            .expect("spawn -G link_ref_dir/link.fa.gz on CRAM");
        assert!(
            sym_fa_run.status.success(),
            "-G link.fa.gz (canonical companions only) failed: {}",
            String::from_utf8_lossy(&sym_fa_run.stderr)
        );
        assert_eq!(
            normalize_vcf_ref(&sym_fa_run.stdout),
            normalize_vcf_ref(&cram_fa_out.stdout)
        );
    }

    // Plain-gzip `.fa.gz` and hostile `[0xff; 8]` `.gzi` fail cleanly with actionable messages
    let plain_gz_fa = dir.path().join("plain_gzip.fa.gz");
    {
        let mut gz = flate2::write::GzEncoder::new(
            std::fs::File::create(&plain_gz_fa).expect("create plain_gzip.fa.gz"),
            flate2::Compression::default(),
        );
        gz.write_all(&fa_bytes).expect("write plain gzip fa");
        gz.finish().expect("finish plain gzip fa");
    }
    std::fs::write(dir.path().join("plain_gzip.fa.gz.fai"), &fai_bytes).expect("write fai");
    let plain_gz_run = base_cmd()
        .arg("-G")
        .arg(&plain_gz_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn plain gzip .fa.gz");
    assert!(!plain_gz_run.status.success());
    assert_ne!(plain_gz_run.status.code(), Some(101));
    #[cfg(unix)]
    assert_eq!(plain_gz_run.status.signal(), None);
    let plain_gz_err = String::from_utf8_lossy(&plain_gz_run.stderr);
    assert!(
        plain_gz_err.contains("bgzip") && plain_gz_err.contains("samtools faidx"),
        "expected bgzip & samtools faidx hint, got: {plain_gz_err}"
    );

    let hostile_fa = dir.path().join("hostile.fa.gz");
    std::fs::copy(&bgzf_fa, &hostile_fa).expect("copy hostile.fa.gz");
    std::fs::write(dir.path().join("hostile.fa.gz.fai"), &fai_bytes).expect("write hostile fai");
    std::fs::write(dir.path().join("hostile.fa.gz.gzi"), [0xffu8; 8]).expect("write hostile gzi");
    let hostile_run = base_cmd()
        .arg("-G")
        .arg(&hostile_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn hostile .gzi");
    assert!(!hostile_run.status.success());
    assert_ne!(hostile_run.status.code(), Some(101));
    #[cfg(unix)]
    assert_eq!(hostile_run.status.signal(), None);
    let hostile_err = String::from_utf8_lossy(&hostile_run.stderr);
    assert!(
        hostile_err.contains(".gzi") || hostile_err.contains("samtools faidx"),
        "expected actionable .gzi error, got: {hostile_err}"
    );

    // Extensionless `-G micro_ref` (`micro_ref.fai`) + `<stem>.fai` (`micro_stem.fasta` + `micro_stem.fai`)
    let extless_fa = dir.path().join("micro_ref");
    let extless_fai = dir.path().join("micro_ref.fai");
    std::fs::write(&extless_fa, &fa_bytes).expect("write micro_ref");
    std::fs::write(&extless_fai, &fai_bytes).expect("write micro_ref.fai");
    let extless_run = base_cmd()
        .arg("-G")
        .arg(&extless_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn extensionless -G micro_ref");
    assert!(
        extless_run.status.success(),
        "extensionless -G micro_ref failed: {}",
        String::from_utf8_lossy(&extless_run.stderr)
    );
    assert_eq!(normalize_vcf_ref(&extless_run.stdout), baseline_norm);

    let stem_fa = dir.path().join("micro_stem.fasta");
    let stem_fai = dir.path().join("micro_stem.fai");
    let mut stem_fa_bytes = fa_bytes.clone();
    let extra_offset = stem_fa_bytes.len();
    stem_fa_bytes.extend_from_slice(b">chr_extra\nACGTACGTAC\n");
    let mut stem_fai_bytes = fai_bytes.clone();
    stem_fai_bytes
        .extend_from_slice(format!("chr_extra\t10\t{}\t10\t11\n", extra_offset + 11).as_bytes());
    std::fs::write(&stem_fa, &stem_fa_bytes).expect("write micro_stem.fasta");
    std::fs::write(&stem_fai, &stem_fai_bytes).expect("write micro_stem.fai");
    let stem_run = base_cmd()
        .arg("-G")
        .arg(&stem_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn <stem>.fai -G micro_stem.fasta");
    assert!(
        stem_run.status.success(),
        "<stem>.fai run failed: {}",
        String::from_utf8_lossy(&stem_run.stderr)
    );
    let stem_vcf = String::from_utf8_lossy(&stem_run.stdout);
    assert!(
        stem_vcf.contains("##contig=<ID=chr1,length=300>")
            && stem_vcf.contains("##contig=<ID=chr2,length=260>")
            && stem_vcf.contains("##contig=<ID=chr_extra,length=10>"),
        "expected ##contig headers from micro_stem.fai (including chr_extra), got:\n{stem_vcf}"
    );

    // -------------------------------------------------------------------------
    // 2. `.bed.gz`, `.bed.bgz`, UTF-8 BOM + `\r\r\n` BED, and Unix FIFO BED without `-a`
    // -------------------------------------------------------------------------
    let bed_gz = dir.path().join("micro.bed.gz");
    {
        let mut gz = flate2::write::GzEncoder::new(
            std::fs::File::create(&bed_gz).expect("create micro.bed.gz"),
            flate2::Compression::default(),
        );
        gz.write_all(&bed_bytes).expect("write bed.gz");
        gz.finish().expect("finish bed.gz");
    }
    let bed_bgz = dir.path().join("micro.bed.bgz");
    {
        let mut bgz = noodles::bgzf::io::Writer::new(
            std::fs::File::create(&bed_bgz).expect("create bed.bgz"),
        );
        bgz.write_all(&bed_bytes).expect("write bed.bgz");
        bgz.finish().expect("finish bed.bgz");
    }
    let bed_bom_crlf = dir.path().join("micro_bom_crlf.bed");
    {
        let text = String::from_utf8(bed_bytes.clone()).expect("UTF-8 bed");
        let crlf_body = text
            .lines()
            .map(|l| format!("{l}\r\r\n"))
            .collect::<String>();
        let mut raw = vec![0xEF, 0xBB, 0xBF];
        raw.extend_from_slice(crlf_body.as_bytes());
        std::fs::write(&bed_bom_crlf, raw).expect("write bom+crlf bed");
    }
    for (label, bed_arg) in [
        ("bed.gz", &bed_gz),
        ("bed.bgz", &bed_bgz),
        ("bom_crlf.bed", &bed_bom_crlf),
    ] {
        let out = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .arg(bed_arg)
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        assert!(
            out.status.success(),
            "{label} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(out.stdout, baseline_vcf, "{label} output mismatch");
    }

    #[cfg(unix)]
    {
        let fifo_bed = dir.path().join("micro_fifo.bed");
        let mkfifo_status = Command::new("mkfifo")
            .arg(&fifo_bed)
            .status()
            .expect("run mkfifo");
        assert!(mkfifo_status.success(), "mkfifo failed");

        let fifo_clone = fifo_bed.clone();
        let fifo_payload = bed_bytes.clone();
        let writer_handle = std::thread::spawn(move || {
            let mut f = std::fs::OpenOptions::new()
                .write(true)
                .open(&fifo_clone)
                .expect("open FIFO for writing");
            f.write_all(&fifo_payload).expect("write BED to FIFO");
        });

        let fifo_out = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags) // no `-a`: triggers amplicon auto-detection + BED parsing!
            .arg(&fifo_bed)
            .output()
            .expect("spawn FIFO BED run");
        writer_handle.join().expect("join FIFO writer thread");
        assert!(
            fifo_out.status.success(),
            "FIFO BED run failed: {}",
            String::from_utf8_lossy(&fifo_out.stderr)
        );
        assert_eq!(
            fifo_out.stdout, baseline_vcf,
            "FIFO BED must not drain to 0 regions and must match micro.bed byte-for-byte"
        );
    }

    // -------------------------------------------------------------------------
    // 3. Picard `<stem>.bai` (`sample.bam` + `sample.bai`) and symlinked `link.bam -> ../real/micro.bam`
    // -------------------------------------------------------------------------
    let picard_dir = dir.path().join("picard");
    std::fs::create_dir_all(&picard_dir).expect("mkdir picard");
    let picard_bam = picard_dir.join("sample.bam");
    let picard_bai = picard_dir.join("sample.bai");
    std::fs::copy(&src_bam, &picard_bam).expect("copy sample.bam");
    std::fs::copy(&src_bai, &picard_bai).expect("copy sample.bai");
    let picard_out = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&picard_bam)
        .args(["-N", "micro"])
        .args(bed_flags)
        .arg(&plain_bed)
        .output()
        .expect("spawn Picard sample.bai run");
    assert!(
        picard_out.status.success(),
        "Picard sample.bai run failed: {}",
        String::from_utf8_lossy(&picard_out.stderr)
    );
    assert_eq!(
        normalize_vcf_ref(&picard_out.stdout),
        baseline_norm,
        "Picard sample.bai output mismatch"
    );

    #[cfg(unix)]
    {
        let real_dir = dir.path().join("real");
        let work_dir = dir.path().join("work");
        std::fs::create_dir_all(&real_dir).expect("mkdir real");
        std::fs::create_dir_all(&work_dir).expect("mkdir work");
        let real_bam = real_dir.join("micro.bam");
        let real_bai = real_dir.join("micro.bam.bai");
        std::fs::copy(&src_bam, &real_bam).expect("copy real/micro.bam");
        std::fs::copy(&src_bai, &real_bai).expect("copy real/micro.bam.bai");
        let link_bam = work_dir.join("link.bam");
        std::os::unix::fs::symlink(Path::new("../real/micro.bam"), &link_bam)
            .expect("symlink link.bam");

        let link_out = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&link_bam)
            .args(["-N", "micro"])
            .args(bed_flags)
            .arg(&plain_bed)
            .output()
            .expect("spawn symlinked link.bam run");
        assert!(
            link_out.status.success(),
            "symlinked link.bam run failed: {}",
            String::from_utf8_lossy(&link_out.stderr)
        );
        assert_eq!(
            normalize_vcf_ref(&link_out.stdout),
            baseline_norm,
            "symlinked link.bam output mismatch"
        );

        // Collision guard protects canonical symlink companion index (`real/micro.bam.bai`) & Picard `<stem>.bai`
        let bai_snapshot = std::fs::read(&real_bai).expect("read real_bai");
        let col_sym_bai = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&link_bam)
            .args(bed_flags)
            .arg(&plain_bed)
            .arg("--output")
            .arg(&real_bai)
            .output()
            .expect("spawn collision against symlink target .bai");
        assert!(!col_sym_bai.status.success());
        assert_eq!(
            std::fs::read(&real_bai).expect("read real_bai after"),
            bai_snapshot
        );
    }

    // -------------------------------------------------------------------------
    // 4. `--output -`, `--stats-json -`, `/dev/fd/3`, `/dev/stdout` (incl. `>>`),
    //    symlink `out.vcf -> /dev/stdout`, `/dev/null` exemption, direct FD 1/2 collisions,
    //    and `.var.gz` / `-i .tsv.gz` BGZF parity
    // -------------------------------------------------------------------------
    for extra_flags in [&[][..], &["--DP", "ERR"][..]] {
        let dash_out = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(extra_flags)
            .args(["--output", "-"])
            .arg(&plain_bed)
            .output()
            .expect("spawn --output -");
        assert!(
            dash_out.status.success(),
            "--output - ({extra_flags:?}) failed: {}",
            String::from_utf8_lossy(&dash_out.stderr)
        );
        assert_eq!(dash_out.stdout, baseline_vcf);
        assert!(
            dash_out.stderr.is_empty(),
            "--output - ({extra_flags:?}) must write to stdout, not stderr"
        );
        assert!(
            !dir.path().join("-").exists() && !workspace_root().join("-").exists(),
            "--output - must never create a literal '-' file"
        );
    }

    // `--output -` exits 0 on BrokenPipe while still writing `--stats-json`
    let repeated_bed = dir.path().join("repeated_dash.bed");
    let mut rep_text = String::new();
    for i in 0..20 {
        rep_text.push_str(&format!(
            "chr1\t40\t260\tmicro_chr1_{i}\nchr2\t20\t250\tmicro_chr2_{i}\n"
        ));
    }
    std::fs::write(&repeated_bed, &rep_text).expect("write repeated_dash.bed");
    let dash_stats = dir.path().join("dash_epipe_stats.json");
    let mut dash_child = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args([
            "-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z", "-p", "-th", "4", "--output", "-",
        ])
        .arg("--stats-json")
        .arg(&dash_stats)
        .arg(&repeated_bed)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn --output - BrokenPipe");
    {
        let out_pipe = dash_child.stdout.take().expect("dash_child stdout");
        let mut rdr = BufReader::new(out_pipe);
        let mut first = String::new();
        let n = rdr.read_line(&mut first).expect("read first line");
        assert!(n > 0 && first.starts_with("##fileformat=VCF"));
    }
    let dash_status = dash_child.wait().expect("wait dash_child");
    assert!(
        dash_status.success(),
        "--output - must exit 0 on BrokenPipe, got {dash_status:?}"
    );
    #[cfg(unix)]
    assert_eq!(dash_status.signal(), None);
    let dash_stats_str = std::fs::read_to_string(&dash_stats).expect("read dash_epipe_stats.json");
    assert!(dash_stats_str.contains("\"regions_count\": 40"));

    // `--stats-json -` is rejected cleanly
    let stats_dash = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .args(["--stats-json", "-"])
        .arg(&plain_bed)
        .output()
        .expect("spawn --stats-json -");
    assert!(!stats_dash.status.success());
    assert_ne!(stats_dash.status.code(), Some(101));

    #[cfg(unix)]
    {
        let bin = env!("CARGO_BIN_EXE_vardictrust");

        // `--output /dev/fd/3` (FD 3 -> regular file)
        let fd3_dir = dir.path().join("fd3_case");
        std::fs::create_dir_all(&fd3_dir).expect("mkdir fd3_case");
        let fd3_file = fd3_dir.join("fd3_target.vcf");
        let fd3_run = Command::new("sh")
            .arg("-c")
            .arg("exec 3>\"$1\"; shift; exec \"$@\"")
            .arg("sh")
            .arg(&fd3_file)
            .arg(bin)
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(["--output", "/dev/fd/3"])
            .arg(&plain_bed)
            .output()
            .expect("spawn --output /dev/fd/3");
        assert!(
            fd3_run.status.success(),
            "--output /dev/fd/3 failed: {}",
            String::from_utf8_lossy(&fd3_run.stderr)
        );
        assert_eq!(
            std::fs::read(&fd3_file).expect("read fd3_file"),
            baseline_vcf
        );

        // `--output /dev/stdout` under `>>` append (`O_APPEND` on FD 1 -> regular file)
        let append_file = dir.path().join("append_dev_stdout.vcf");
        let pre_banner = b"#PRE_EXISTING_BANNER\n";
        std::fs::write(&append_file, pre_banner).expect("seed append_file");
        let append_fd = std::fs::OpenOptions::new()
            .append(true)
            .open(&append_file)
            .expect("open append_file O_APPEND");
        let dev_stdout_run = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(["--output", "/dev/stdout"])
            .arg(&plain_bed)
            .stdout(Stdio::from(append_fd))
            .output()
            .expect("spawn --output /dev/stdout with O_APPEND");
        assert!(
            dev_stdout_run.status.success(),
            "--output /dev/stdout failed: {}",
            String::from_utf8_lossy(&dev_stdout_run.stderr)
        );
        let mut expected_append = pre_banner.to_vec();
        expected_append.extend_from_slice(&baseline_vcf);
        assert_eq!(
            std::fs::read(&append_file).expect("read append_file"),
            expected_append,
            "--output /dev/stdout under O_APPEND must preserve pre-existing bytes"
        );

        // Symlink `out.vcf -> /dev/stdout` writes directly without creating `.tmp` or unlinking symlink
        let sym_dir = dir.path().join("sym_stdout_dir");
        std::fs::create_dir_all(&sym_dir).expect("mkdir sym_stdout_dir");
        let sym_out = sym_dir.join("out.vcf");
        std::os::unix::fs::symlink("/dev/stdout", &sym_out)
            .expect("symlink out.vcf -> /dev/stdout");
        let sym_backing = dir.path().join("sym_backing.vcf");
        let sym_fd = std::fs::File::create(&sym_backing).expect("create sym_backing.vcf");
        let sym_run = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .arg("--output")
            .arg(&sym_out)
            .arg(&plain_bed)
            .stdout(Stdio::from(sym_fd))
            .output()
            .expect("spawn symlink out.vcf -> /dev/stdout");
        assert!(
            sym_run.status.success(),
            "symlink out.vcf -> /dev/stdout failed: {}",
            String::from_utf8_lossy(&sym_run.stderr)
        );
        assert!(
            std::fs::symlink_metadata(&sym_out)
                .expect("lstat sym_out")
                .file_type()
                .is_symlink(),
            "out.vcf -> /dev/stdout symlink must not be unlinked or replaced"
        );
        let sym_entries: Vec<_> = std::fs::read_dir(&sym_dir)
            .expect("read sym_dir")
            .map(|e| e.expect("entry").file_name())
            .collect();
        assert_eq!(
            sym_entries,
            vec![std::ffi::OsString::from("out.vcf")],
            "sym_dir must not contain any .tmp staging residue: {sym_entries:?}"
        );
        assert_eq!(
            std::fs::read(&sym_backing).expect("read sym_backing"),
            baseline_vcf
        );

        // `WF-1`: (1) Relative symlink `sub/rel_out.vcf -> <relative-hops-to>/dev/fd/3` (or `/proc/self/fd/3`)
        // with `O_APPEND` fd 3 open to a pre-seeded file: symlink preserved, pre-seeded prefix honored,
        // and `--output sub/rel_out.vcf.gz --tbi` rejected cleanly before writing.
        let fd_base = if std::path::Path::new("/dev/fd").exists() {
            "dev/fd"
        } else {
            "proc/self/fd"
        };
        let rel_sub_dir = dir.path().join("sub");
        std::fs::create_dir_all(&rel_sub_dir).expect("mkdir sub");
        let canon_sub = std::fs::canonicalize(&rel_sub_dir).expect("canonicalize sub");
        let up_hops = canon_sub
            .components()
            .filter(|c| matches!(c, std::path::Component::Normal(_)))
            .count();
        let mut rel_fd3_target = std::path::PathBuf::new();
        for _ in 0..up_hops {
            rel_fd3_target.push("..");
        }
        rel_fd3_target.push(fd_base);
        rel_fd3_target.push("3");

        let rel_out_vcf = rel_sub_dir.join("rel_out.vcf");
        std::os::unix::fs::symlink(&rel_fd3_target, &rel_out_vcf)
            .expect("symlink sub/rel_out.vcf -> relative fd/3");
        let rel_fd3_backing = dir.path().join("rel_fd3_backing.vcf");
        let rel_seed_prefix = b"#REL_FD3_PRE_SEEDED_PREFIX\n";
        std::fs::write(&rel_fd3_backing, rel_seed_prefix).expect("seed rel_fd3_backing.vcf");
        let rel_fd3_run = Command::new("sh")
            .current_dir(dir.path())
            .arg("-c")
            .arg("exec 3>>\"$1\"; shift; exec \"$@\"")
            .arg("sh")
            .arg(&rel_fd3_backing)
            .arg(bin)
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(["--output", "sub/rel_out.vcf"])
            .arg(&plain_bed)
            .output()
            .expect("spawn --output sub/rel_out.vcf (O_APPEND fd 3)");
        assert!(
            rel_fd3_run.status.success(),
            "relative symlink sub/rel_out.vcf -> fd/3 failed: {}",
            String::from_utf8_lossy(&rel_fd3_run.stderr)
        );
        assert!(
            std::fs::symlink_metadata(&rel_out_vcf)
                .expect("lstat sub/rel_out.vcf")
                .file_type()
                .is_symlink(),
            "sub/rel_out.vcf must remain a symlink (not replaced by .tmp)"
        );
        let mut expected_rel_fd3 = rel_seed_prefix.to_vec();
        expected_rel_fd3.extend_from_slice(&baseline_vcf);
        assert_eq!(
            std::fs::read(&rel_fd3_backing).expect("read rel_fd3_backing.vcf"),
            expected_rel_fd3,
            "relative symlink to fd 3 must honor O_APPEND and preserve pre-seeded prefix"
        );

        let rel_out_vcf_gz = rel_sub_dir.join("rel_out.vcf.gz");
        std::os::unix::fs::symlink(&rel_fd3_target, &rel_out_vcf_gz)
            .expect("symlink sub/rel_out.vcf.gz -> relative fd/3");
        let rel_tbi_backing = dir.path().join("rel_tbi_backing.vcf.gz");
        std::fs::write(&rel_tbi_backing, rel_seed_prefix).expect("seed rel_tbi_backing.vcf.gz");
        let rel_tbi_run = Command::new("sh")
            .current_dir(dir.path())
            .arg("-c")
            .arg("exec 3>>\"$1\"; shift; exec \"$@\"")
            .arg("sh")
            .arg(&rel_tbi_backing)
            .arg(bin)
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(["--output", "sub/rel_out.vcf.gz", "--tbi"])
            .arg(&plain_bed)
            .output()
            .expect("spawn --output sub/rel_out.vcf.gz --tbi");
        assert!(
            !rel_tbi_run.status.success(),
            "--output sub/rel_out.vcf.gz --tbi targeting relative fd/3 must be rejected"
        );
        assert_eq!(
            std::fs::read(&rel_tbi_backing).expect("read rel_tbi_backing.vcf.gz"),
            rel_seed_prefix,
            "rejected --tbi on relative fd/3 symlink must not write or truncate fd 3 backing file"
        );

        // `WF-1`: (2) Directory symlink `fd_dir -> /dev/fd` with `--output fd_dir/3` and `--output fd_dir/3 --tbi`
        if std::path::Path::new("/dev/fd").exists() {
            let fd_dir = dir.path().join("fd_dir");
            std::os::unix::fs::symlink("/dev/fd", &fd_dir).expect("symlink fd_dir -> /dev/fd");
            let fd_dir_backing = dir.path().join("fd_dir_backing.vcf");
            std::fs::write(&fd_dir_backing, rel_seed_prefix).expect("seed fd_dir_backing.vcf");
            let fd_dir_run = Command::new("sh")
                .current_dir(dir.path())
                .arg("-c")
                .arg("exec 3>>\"$1\"; shift; exec \"$@\"")
                .arg("sh")
                .arg(&fd_dir_backing)
                .arg(bin)
                .arg("-G")
                .arg(&plain_fa)
                .arg("-b")
                .arg(&plain_bam)
                .args(bed_flags)
                .args(["--output", "fd_dir/3"])
                .arg(&plain_bed)
                .output()
                .expect("spawn --output fd_dir/3");
            assert!(
                fd_dir_run.status.success(),
                "--output fd_dir/3 failed: {}",
                String::from_utf8_lossy(&fd_dir_run.stderr)
            );
            assert_eq!(
                std::fs::read(&fd_dir_backing).expect("read fd_dir_backing.vcf"),
                expected_rel_fd3,
                "--output fd_dir/3 must honor O_APPEND stream safety"
            );

            let fd_dir_tbi_backing = dir.path().join("fd_dir_tbi_backing.vcf.gz");
            std::fs::write(&fd_dir_tbi_backing, rel_seed_prefix)
                .expect("seed fd_dir_tbi_backing.vcf.gz");
            let fd_dir_tbi_run = Command::new("sh")
                .current_dir(dir.path())
                .arg("-c")
                .arg("exec 3>>\"$1\"; shift; exec \"$@\"")
                .arg("sh")
                .arg(&fd_dir_tbi_backing)
                .arg(bin)
                .arg("-G")
                .arg(&plain_fa)
                .arg("-b")
                .arg(&plain_bam)
                .args(bed_flags)
                .args(["--output", "fd_dir/3", "--tbi"])
                .arg(&plain_bed)
                .output()
                .expect("spawn --output fd_dir/3 --tbi");
            assert!(
                !fd_dir_tbi_run.status.success(),
                "--output fd_dir/3 --tbi must be rejected as an FD alias"
            );
            let fd_dir_tbi_stderr = String::from_utf8_lossy(&fd_dir_tbi_run.stderr);
            assert!(
                fd_dir_tbi_stderr.contains("regular seekable --output file"),
                "expected FD-alias rejection message for fd_dir/3 --tbi, got: {fd_dir_tbi_stderr}"
            );
            assert_eq!(
                std::fs::read(&fd_dir_tbi_backing).expect("read fd_dir_tbi_backing.vcf.gz"),
                rel_seed_prefix
            );
        }

        // `WF-3`: Read-only parent directory (`chmod 0555 ro_dir`, non-root) containing non-empty
        // `ro_dir/out.vcf.gz` (with no `ro_dir/out.vcf.gz.tbi`) + `--output ro_dir/out.vcf.gz --tbi`
        // must fail AND leave `ro_dir/out.vcf.gz` byte-identical (never truncated to 0 bytes).
        {
            use std::os::unix::fs::PermissionsExt as _;
            let ro_dir = dir.path().join("ro_dir_tbi_guard");
            std::fs::create_dir_all(&ro_dir).expect("mkdir ro_dir_tbi_guard");
            let ro_vcf_gz = ro_dir.join("out.vcf.gz");
            let ro_seed = b"NON_EMPTY_PRE_EXISTING_RO_VCF_GZ_PAYLOAD";
            std::fs::write(&ro_vcf_gz, ro_seed).expect("seed ro_dir/out.vcf.gz");
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o555))
                .expect("chmod 0555 ro_dir_tbi_guard");

            let non_root_enforced = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(ro_dir.join("probe"))
                .is_err();
            if non_root_enforced {
                let doomed_ro_tbi = base_cmd()
                    .arg("-G")
                    .arg(&plain_fa)
                    .arg("-b")
                    .arg(&plain_bam)
                    .args(bed_flags)
                    .arg("--output")
                    .arg(&ro_vcf_gz)
                    .arg("--tbi")
                    .arg(&plain_bed)
                    .output()
                    .expect("spawn doomed --output ro_dir/out.vcf.gz --tbi");
                let after_bytes =
                    std::fs::read(&ro_vcf_gz).expect("read ro_dir/out.vcf.gz after failure");
                std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755))
                    .expect("restore chmod 0755 ro_dir_tbi_guard");
                assert!(
                    !doomed_ro_tbi.status.success(),
                    "doomed --tbi in 0555 ro_dir without pre-existing .tbi must fail"
                );
                assert_eq!(
                    after_bytes, ro_seed,
                    "ro_dir/out.vcf.gz must remain byte-identical (not truncated) when --tbi cannot be created"
                );
            } else {
                let _ = std::fs::remove_file(ro_dir.join("probe"));
                std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755))
                    .expect("restore chmod 0755 ro_dir_tbi_guard");
            }
        }

        // `--output /dev/null --stats-json /dev/null` succeeds (`AR-5`), while `/dev/stdout` pair collision fails
        let dev_null_ok = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(["--output", "/dev/null", "--stats-json", "/dev/null"])
            .arg(&plain_bed)
            .output()
            .expect("spawn /dev/null pair");
        assert!(
            dev_null_ok.status.success(),
            "/dev/null pair failed: {}",
            String::from_utf8_lossy(&dev_null_ok.stderr)
        );

        let pair_col_backing = dir.path().join("pair_col_backing.txt");
        let pair_fd = std::fs::File::create(&pair_col_backing).expect("create pair_col_backing");
        let dev_stdout_col = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(["--output", "/dev/stdout", "--stats-json", "/dev/stdout"])
            .arg(&plain_bed)
            .stdout(Stdio::from(pair_fd))
            .output()
            .expect("spawn /dev/stdout pair collision");
        assert!(
            !dev_stdout_col.status.success(),
            "--output /dev/stdout --stats-json /dev/stdout must be rejected"
        );

        // Attaching FD 1 directly onto `copy.bed` via `Stdio::from(OpenOptions::new().write(true).open(&copy_bed)?)` (no shell `>`, AR-16)
        let copy_bed = dir.path().join("copy.bed");
        std::fs::write(&copy_bed, &bed_bytes).expect("write copy.bed");
        let bed_fd1 = std::fs::OpenOptions::new()
            .write(true)
            .open(&copy_bed)
            .expect("open copy.bed without truncate");
        let fd1_bed_col = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .arg(&copy_bed)
            .stdout(Stdio::from(bed_fd1))
            .output()
            .expect("spawn FD 1 -> copy.bed collision");
        assert!(
            !fd1_bed_col.status.success(),
            "FD 1 -> copy.bed must fail fast"
        );
        assert_eq!(
            std::fs::read(&copy_bed).expect("read copy.bed after FD 1 collision"),
            bed_bytes,
            "copy.bed must not be truncated or overwritten when FD 1 points to it"
        );

        // Attaching FD 1 onto `--stats-json same.out` (and FD 2 under `-h --DP ERR`) fails fast without overwriting
        let same_out = dir.path().join("same.out");
        let sentinel = b"SENTINEL_VCF_CONTENT_UNTOUCHED\n";
        std::fs::write(&same_out, sentinel).expect("write same.out");
        let same_fd1 = std::fs::OpenOptions::new()
            .write(true)
            .open(&same_out)
            .expect("open same.out for FD 1");
        let fd1_stats_col = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .arg("--stats-json")
            .arg(&same_out)
            .arg(&plain_bed)
            .stdout(Stdio::from(same_fd1))
            .output()
            .expect("spawn FD 1 -> stats-json collision");
        assert!(
            !fd1_stats_col.status.success(),
            "FD 1 -> --stats-json same.out must fail fast"
        );
        assert_eq!(
            std::fs::read(&same_out).expect("read same.out after FD 1 collision"),
            sentinel
        );

        // Under `-h --DP ERR`, BOTH FD 1 (column header) and FD 2 (variant rows) are active:
        // 1) FD 1 -> `--stats-json same.out` fails fast leaving `same.out` byte-for-byte untouched
        let same_fd1_hdr = std::fs::OpenOptions::new()
            .write(true)
            .open(&same_out)
            .expect("open same.out for FD 1 under -h --DP ERR");
        let fd1_hdr_col = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(["-h", "--DP", "ERR", "--stats-json"])
            .arg(&same_out)
            .arg(&plain_bed)
            .stdout(Stdio::from(same_fd1_hdr))
            .output()
            .expect("spawn -h --DP ERR FD 1 -> stats-json collision");
        assert!(
            !fd1_hdr_col.status.success(),
            "FD 1 under -h --DP ERR -> --stats-json same.out must fail fast"
        );
        assert_eq!(
            std::fs::read(&same_out).expect("read same.out after -h --DP ERR FD 1 collision"),
            sentinel
        );

        // 2) FD 2 -> `--stats-json same_fd2.out` fails fast without truncating or writing VCF/JSON
        let same_fd2_path = dir.path().join("same_fd2.out");
        std::fs::write(&same_fd2_path, sentinel).expect("write same_fd2.out");
        let same_fd2 = std::fs::OpenOptions::new()
            .append(true)
            .open(&same_fd2_path)
            .expect("open same_fd2.out for FD 2");
        let fd2_hdr_col = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .args(["-h", "--DP", "ERR", "--stats-json"])
            .arg(&same_fd2_path)
            .arg(&plain_bed)
            .stderr(Stdio::from(same_fd2))
            .output()
            .expect("spawn -h --DP ERR FD 2 -> stats-json collision");
        assert!(
            !fd2_hdr_col.status.success(),
            "FD 2 under -h --DP ERR -> --stats-json same_fd2.out must fail fast"
        );
        let same_fd2_after =
            String::from_utf8(std::fs::read(&same_fd2_path).expect("read same_fd2.out"))
                .expect("UTF-8 same_fd2.out");
        assert!(
            same_fd2_after.starts_with("SENTINEL_VCF_CONTENT_UNTOUCHED\n")
                && same_fd2_after.contains("stderr (--DP ERR) and --stats-json")
                && !same_fd2_after.contains("\"mode\"")
                && !same_fd2_after.contains("#CHROM"),
            "unexpected same_fd2.out contents: {same_fd2_after}"
        );
    }

    // `--output out.var.gz --emit-intermediate` and `--output splice.tsv.gz -i` decompress byte-identically to stdout
    let stdout_var = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg("--emit-intermediate")
        .arg(&plain_bed)
        .output()
        .expect("spawn stdout --emit-intermediate");
    assert!(stdout_var.status.success());
    let out_var_gz = dir.path().join("out.var.gz");
    let file_var = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg("--emit-intermediate")
        .arg("--output")
        .arg(&out_var_gz)
        .arg(&plain_bed)
        .output()
        .expect("spawn --output out.var.gz --emit-intermediate");
    assert!(
        file_var.status.success(),
        "--output out.var.gz failed: {}",
        String::from_utf8_lossy(&file_var.stderr)
    );
    let mut decomp_var = Vec::new();
    noodles::bgzf::io::Reader::new(std::fs::File::open(&out_var_gz).expect("open out.var.gz"))
        .read_to_end(&mut decomp_var)
        .expect("BGZF-decompress out.var.gz");
    assert_eq!(decomp_var, stdout_var.stdout);

    let stdout_splice = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg("-i")
        .arg(&plain_bed)
        .output()
        .expect("spawn stdout -i");
    assert!(stdout_splice.status.success());
    let out_splice_gz = dir.path().join("splice.tsv.gz");
    let file_splice = base_cmd()
        .arg("-G")
        .arg(&plain_fa)
        .arg("-b")
        .arg(&plain_bam)
        .args(bed_flags)
        .arg("-i")
        .arg("--output")
        .arg(&out_splice_gz)
        .arg(&plain_bed)
        .output()
        .expect("spawn --output splice.tsv.gz -i");
    assert!(
        file_splice.status.success(),
        "--output splice.tsv.gz -i failed: {}",
        String::from_utf8_lossy(&file_splice.stderr)
    );
    let mut decomp_splice = Vec::new();
    noodles::bgzf::io::Reader::new(
        std::fs::File::open(&out_splice_gz).expect("open splice.tsv.gz"),
    )
    .read_to_end(&mut decomp_splice)
    .expect("BGZF-decompress splice.tsv.gz");
    assert_eq!(decomp_splice, stdout_splice.stdout);

    // -------------------------------------------------------------------------
    // 5. `--completions {bash,zsh,fish}` and `--manpage` without `-G`/`-b`, BrokenPipe, and `-completions`/`-manpage` rejection
    // -------------------------------------------------------------------------
    for shell in ["bash", "zsh", "fish"] {
        let comp = base_cmd()
            .args(["--completions", shell])
            .output()
            .unwrap_or_else(|e| panic!("spawn --completions {shell}: {e}"));
        assert!(
            comp.status.success(),
            "--completions {shell} must exit 0 without -G/-b: {}",
            String::from_utf8_lossy(&comp.stderr)
        );
        assert!(
            !comp.stdout.is_empty(),
            "--completions {shell} stdout must be non-empty"
        );
        if shell == "bash" {
            let bash_script = dir.path().join("vardictrust.bash");
            std::fs::write(&bash_script, &comp.stdout).expect("write vardictrust.bash");
            let bash_check = Command::new("bash")
                .arg("-n")
                .arg(&bash_script)
                .output()
                .expect("run bash -n");
            assert!(
                bash_check.status.success(),
                "bash -n rejected completion script: {}",
                String::from_utf8_lossy(&bash_check.stderr)
            );
        }
    }

    let man_out = base_cmd()
        .arg("--manpage")
        .output()
        .expect("spawn --manpage");
    assert!(
        man_out.status.success(),
        "--manpage must exit 0 without -G/-b: {}",
        String::from_utf8_lossy(&man_out.stderr)
    );
    let man_str = String::from_utf8_lossy(&man_out.stdout);
    assert!(
        man_str.contains(".TH ") && man_str.contains("vardictrust"),
        "expected roff manpage output, got:\n{man_str}"
    );

    // BrokenPipe on `--manpage` and `--completions bash` exits 0
    for util_args in [&["--manpage"][..], &["--completions", "bash"][..]] {
        let mut child = base_cmd()
            .args(util_args)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("spawn utility BrokenPipe");
        drop(child.stdout.take());
        let st = child.wait().expect("wait utility BrokenPipe");
        assert!(
            st.success(),
            "{util_args:?} must exit 0 on BrokenPipe, got {st:?}"
        );
        #[cfg(unix)]
        assert_eq!(st.signal(), None);
    }

    // Single-dash `-completions` and `-manpage` are rejected cleanly
    for bad_flag in [&["-completions", "bash"][..], &["-manpage"][..]] {
        let bad = base_cmd()
            .args(bad_flag)
            .output()
            .expect("spawn single-dash utility flag");
        assert!(!bad.status.success(), "{bad_flag:?} must exit non-zero");
        assert_ne!(bad.status.code(), Some(101));
    }
}

#[test]
fn malformed_fai_invariants_and_contig_injection_fail_before_vcf_header() {
    let dir = tempfile::TempDir::new().expect("tempdir");
    let root = workspace_root();
    let src_bam = root.join("fixtures/micro/micro.bam");
    let src_bai = root.join("fixtures/micro/micro.bam.bai");
    let bam = dir.path().join("micro.bam");
    std::fs::copy(&src_bam, &bam).expect("copy micro.bam");
    std::fs::copy(&src_bai, dir.path().join("micro.bam.bai")).expect("copy micro.bam.bai");

    let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    let cases: [(&str, &str, &str); 7] = [
        ("lbc_gt_lw", "chr1\t60\t6\t61\t60\n", "exceeds line_width"),
        (
            "end_offset_overflow",
            "chr1\t60\t9223372036854775800\t60\t61\n",
            "overflows i64::MAX",
        ),
        (
            "comma_contig_5col",
            "chr1\t60\t6\t60\t61\nchr2,evil=1\t60\t73\t60\t61\n",
            "Invalid contig name",
        ),
        (
            "gt_contig_5col",
            "chr1\t60\t6\t60\t61\nchr2>evil\t60\t73\t60\t61\n",
            "Invalid contig name",
        ),
        (
            "ctrl_contig_2col",
            "chr1\t60\nchr2\x01evil\t60\n",
            "Invalid contig name",
        ),
        (
            "dup_contig_5col",
            "chr1\t60\t6\t60\t61\nchr1\t60\t73\t60\t61\n",
            "Duplicate contig name",
        ),
        (
            "dup_contig_2col",
            "chr1\t60\nchr1\t60\n",
            "Duplicate contig name",
        ),
    ];

    for (idx, (label, fai_body, expected_msg)) in cases.iter().enumerate() {
        let fa_path = dir.path().join(format!("bad_{idx}_{label}.fa"));
        let fai_path = dir.path().join(format!("bad_{idx}_{label}.fa.fai"));
        std::fs::write(&fa_path, format!(">chr1\n{seq}\n>chr2\n{seq}\n")).expect("write .fa");
        std::fs::write(&fai_path, fai_body.as_bytes()).expect("write .fai");

        // 1. Capture stdout directly: must emit 0 partial VCF header bytes.
        let stdout_run = base_cmd()
            .arg("-G")
            .arg(&fa_path)
            .arg("-b")
            .arg(&bam)
            .args(["-R", "chr1:1-50", "--threads=1"])
            .output()
            .unwrap_or_else(|e| panic!("spawn {label} stdout run: {e}"));
        assert!(
            !stdout_run.status.success(),
            "{label} must fail cleanly on malformed .fai"
        );
        #[cfg(unix)]
        assert_eq!(stdout_run.status.signal(), None, "{label} died by signal");
        assert_ne!(stdout_run.status.code(), Some(101), "{label} panicked");
        let stderr = String::from_utf8_lossy(&stdout_run.stderr);
        assert!(
            !stderr.contains("panicked"),
            "{label} emitted panic on stderr: {stderr}"
        );
        assert!(
            stderr.contains(expected_msg),
            "{label} expected actionable error containing {expected_msg:?}, got: {stderr}"
        );
        assert!(
            stdout_run.stdout.is_empty(),
            "{label} must write 0 partial VCF header bytes to stdout, got {} bytes: {}",
            stdout_run.stdout.len(),
            String::from_utf8_lossy(&stdout_run.stdout)
        );

        // 2. Staged `--output` file: must not commit or create partial VCF output.
        let out_vcf = dir.path().join(format!("out_{idx}_{label}.vcf"));
        let file_run = base_cmd()
            .arg("-G")
            .arg(&fa_path)
            .arg("-b")
            .arg(&bam)
            .args(["-R", "chr1:1-50", "--threads=1", "--output"])
            .arg(&out_vcf)
            .output()
            .unwrap_or_else(|e| panic!("spawn {label} --output run: {e}"));
        assert!(
            !file_run.status.success(),
            "{label} --output run must fail cleanly"
        );
        assert_ne!(file_run.status.code(), Some(101), "{label} panicked");
        assert!(
            !out_vcf.exists(),
            "{label} must leave no partial --output VCF file at {}",
            out_vcf.display()
        );
    }
}

#[test]
fn spoofed_cram_container_length_and_slice_record_count_fail_cleanly_single_thread() {
    use noodles::core::Position;
    use noodles::sam::alignment::io::Write as _;
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    use noodles::sam::alignment::record::{Flags, MappingQuality};
    use noodles::sam::alignment::record_buf::{Cigar, RecordBuf};
    use noodles::sam::header::record::value::{map::ReferenceSequence, Map};
    use std::num::NonZeroUsize;

    let dir = tempfile::TempDir::new().expect("tempdir");
    let ref_fa = dir.path().join("cram_e2e.fa");
    let ref_fai = dir.path().join("cram_e2e.fa.fai");
    let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    std::fs::write(
        &ref_fa,
        format!(">chr1\n{}\n", std::str::from_utf8(seq).unwrap()),
    )
    .expect("write cram_e2e.fa");
    std::fs::write(
        &ref_fai,
        format!("chr1\t{}\t6\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1),
    )
    .expect("write cram_e2e.fa.fai");

    let header = noodles::sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZeroUsize::new(seq.len()).unwrap()),
        )
        .build();
    let rec = RecordBuf::builder()
        .set_name("r1")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(5usize).unwrap())
        .set_mapping_quality(MappingQuality::try_from(60u8).unwrap())
        .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect::<Cigar>())
        .set_sequence(seq[4..14].to_vec().into())
        .set_quality_scores(vec![35u8; 10].into())
        .build();

    let base_cram = dir.path().join("base.cram");
    {
        let fasta_reader = noodles::fasta::io::IndexedReader::new(
            std::io::BufReader::new(std::fs::File::open(&ref_fa).expect("open fa")),
            noodles::fasta::fai::fs::read(&ref_fai).expect("read fai"),
        );
        let repo = noodles::fasta::Repository::new(
            noodles::fasta::repository::adapters::IndexedReader::new(fasta_reader),
        );
        let mut w = noodles::cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repo)
            .build_from_path(&base_cram)
            .expect("build cram writer");
        w.write_alignment_header(&header).expect("write header");
        w.write_alignment_record(&header, &rec)
            .expect("write record");
        w.try_finish(&header).expect("finish cram");
    }
    let base_crai = noodles::cram::fs::index(&base_cram).expect("index base.cram");
    noodles::cram::crai::fs::write(base_cram.with_extension("cram.crai"), &base_crai)
        .expect("write base.cram.crai");
    let container_offset = base_crai[0].offset() as usize;
    let base_bytes = std::fs::read(&base_cram).expect("read base.cram");

    // Sanity check: valid base.cram succeeds cleanly under `-th 1`.
    let ok_run = base_cmd()
        .arg("-G")
        .arg(&ref_fa)
        .arg("-b")
        .arg(&base_cram)
        .args(["-R", "chr1:1-50", "-th", "1"])
        .output()
        .expect("spawn valid base.cram");
    assert!(
        ok_run.status.success(),
        "valid base.cram failed: {}",
        String::from_utf8_lossy(&ok_run.stderr)
    );

    // 1. Truncated CRAM container mid-header
    let trunc_cram = dir.path().join("truncated.cram");
    std::fs::write(&trunc_cram, &base_bytes[..container_offset + 6]).expect("write truncated.cram");
    noodles::cram::crai::fs::write(trunc_cram.with_extension("cram.crai"), &base_crai)
        .expect("write truncated.cram.crai");

    // 2. Spoofed `i32::MAX` 4-byte LE container length
    let huge_len_cram = dir.path().join("huge_len.cram");
    let mut huge_len_bytes = base_bytes.clone();
    huge_len_bytes[container_offset..container_offset + 4].copy_from_slice(&i32::MAX.to_le_bytes());
    std::fs::write(&huge_len_cram, &huge_len_bytes).expect("write huge_len.cram");
    noodles::cram::crai::fs::write(huge_len_cram.with_extension("cram.crai"), &base_crai)
        .expect("write huge_len.cram.crai");

    // 3. Spoofed `SliceHeader` `record_count = 5_000_000` (`> MAX_CRAM_CONTAINER_RECORDS`)
    //    while container header claims `record_count = 1`
    let spoof_slice_cram = dir.path().join("spoof_slice_rc.cram");
    {
        let mut rdr =
            noodles::cram::io::Reader::new(std::fs::File::open(&base_cram).expect("open cram"));
        let _ = rdr.read_header().expect("read cram header");
        let c_pos = rdr.position().expect("cram pos") as usize;
        let mut orig_cont = noodles::cram::io::reader::Container::default();
        let c_len = rdr.read_container(&mut orig_cont).expect("read container");
        let body_start =
            std::io::Seek::stream_position(rdr.get_mut()).expect("seek pos") as usize - c_len;
        let lm0 = orig_cont.header().landmarks()[0];
        let comp_hdr_bytes = &base_bytes[body_start..body_start + lm0];

        let mut sh_payload = vec![
            0x00, // ref_seq_id = 0
            0x05, // alignment_start = 5
            0x0a, // alignment_span = 10
            0xe0, 0x4c, 0x4b, 0x40, // ITF-8 record_count = 5_000_000
            0x00, // record_counter = 0
            0x01, // block_count = 1
            0x00, // block_content_ids len = 0
            0xff, 0xff, 0xff, 0xff, 0x0f, // embedded_ref = -1
        ];
        sh_payload.extend_from_slice(&[0u8; 16]);

        let mut sh_block = vec![
            0x00,
            0x02,
            0x00,
            sh_payload.len() as u8,
            sh_payload.len() as u8,
        ];
        sh_block.extend_from_slice(&sh_payload);
        let mut blk_crc = flate2::Crc::new();
        blk_crc.update(&sh_block);
        sh_block.extend_from_slice(&blk_crc.sum().to_le_bytes());

        let mut core_blk = vec![0x00, 0x01, 0x00, 0x00, 0x00];
        let mut c_crc = flate2::Crc::new();
        c_crc.update(&core_blk);
        core_blk.extend_from_slice(&c_crc.sum().to_le_bytes());

        let mut cont_body = Vec::new();
        cont_body.extend_from_slice(comp_hdr_bytes);
        let new_lm0 = cont_body.len();
        cont_body.extend_from_slice(&sh_block);
        cont_body.extend_from_slice(&core_blk);

        let mut hdr_body = Vec::new();
        hdr_body.extend_from_slice(&(cont_body.len() as i32).to_le_bytes());
        hdr_body.extend_from_slice(&[0x00, 0x05, 0x0a, 0x01, 0x00, 0x0a, 0x03, 0x01]);
        if new_lm0 < 0x80 {
            hdr_body.push(new_lm0 as u8);
        } else {
            hdr_body.push(0x80 | ((new_lm0 >> 8) as u8));
            hdr_body.push((new_lm0 & 0xff) as u8);
        }
        let mut h_crc = flate2::Crc::new();
        h_crc.update(&hdr_body);
        hdr_body.extend_from_slice(&h_crc.sum().to_le_bytes());

        let mut crafted = base_bytes[..c_pos].to_vec();
        crafted.extend_from_slice(&hdr_body);
        crafted.extend_from_slice(&cont_body);
        std::fs::write(&spoof_slice_cram, &crafted).expect("write spoof_slice_rc.cram");
        let crai_rec = vec![noodles::cram::crai::Record::new(
            Some(0),
            Position::try_from(5usize).ok(),
            10,
            c_pos as u64,
            new_lm0 as u64,
            (sh_block.len() + core_blk.len()) as u64,
        )];
        noodles::cram::crai::fs::write(spoof_slice_cram.with_extension("cram.crai"), &crai_rec)
            .expect("write spoof_slice_rc.cram.crai");
    }

    // 4. < 400 B crafted CRAM containers spoofing 2 GiB (0x7fff_ffff) in Gzip CoreData
    //    `uncompressed_size` and in Rans4x8 ExternalData inner codec header (`SEC-06`)
    let spoof_gzip_core_cram = dir.path().join("spoof_gzip_core_2gib.cram");
    let spoof_rans_ext_cram = dir.path().join("spoof_rans4x8_ext_2gib.cram");
    let spoof_nametok_ext_cram = dir.path().join("spoof_nametok_ext_8gib.cram");
    {
        let mut rdr =
            noodles::cram::io::Reader::new(std::fs::File::open(&base_cram).expect("open cram"));
        let _ = rdr.read_header().expect("read cram header");
        let c_pos = rdr.position().expect("cram pos") as usize;
        let mut orig_cont = noodles::cram::io::reader::Container::default();
        let c_len = rdr.read_container(&mut orig_cont).expect("read container");
        let body_start =
            std::io::Seek::stream_position(rdr.get_mut()).expect("seek pos") as usize - c_len;
        let lm0 = orig_cont.header().landmarks()[0];
        let comp_hdr_bytes = &base_bytes[body_start..body_start + lm0];

        let write_spoof = |dst_cram: &std::path::Path, core_raw: Vec<u8>, ext_raw: Vec<u8>| {
            let mut sh_payload = vec![
                0x00, // ref_seq_id = 0
                0x05, // alignment_start = 5
                0x0a, // alignment_span = 10
                0x01, // record_count = 1
                0x00, // record_counter = 0
                0x02, // block_count = 2
                0x01, // block_content_ids len = 1
                0x01, // block_content_ids[0] = 1
                0xff, 0xff, 0xff, 0xff, 0x0f, // embedded_ref = -1
            ];
            sh_payload.extend_from_slice(&[0u8; 16]);

            let mut sh_block = vec![
                0x00,
                0x02,
                0x00,
                sh_payload.len() as u8,
                sh_payload.len() as u8,
            ];
            sh_block.extend_from_slice(&sh_payload);
            let mut sh_crc = flate2::Crc::new();
            sh_crc.update(&sh_block);
            sh_block.extend_from_slice(&sh_crc.sum().to_le_bytes());

            let seal_crc = |mut blk: Vec<u8>| -> Vec<u8> {
                let mut c = flate2::Crc::new();
                c.update(&blk);
                blk.extend_from_slice(&c.sum().to_le_bytes());
                blk
            };
            let core_blk = seal_crc(core_raw);
            let ext_blk = seal_crc(ext_raw);

            let mut cont_body = Vec::new();
            cont_body.extend_from_slice(comp_hdr_bytes);
            let new_lm0 = cont_body.len();
            cont_body.extend_from_slice(&sh_block);
            cont_body.extend_from_slice(&core_blk);
            cont_body.extend_from_slice(&ext_blk);
            assert!(cont_body.len() < 400);

            let mut hdr_body = Vec::new();
            hdr_body.extend_from_slice(&(cont_body.len() as i32).to_le_bytes());
            hdr_body.extend_from_slice(&[0x00, 0x05, 0x0a, 0x01, 0x00, 0x0a, 0x04, 0x01]);
            if new_lm0 < 0x80 {
                hdr_body.push(new_lm0 as u8);
            } else {
                hdr_body.push(0x80 | ((new_lm0 >> 8) as u8));
                hdr_body.push((new_lm0 & 0xff) as u8);
            }
            let mut h_crc = flate2::Crc::new();
            h_crc.update(&hdr_body);
            hdr_body.extend_from_slice(&h_crc.sum().to_le_bytes());

            let mut crafted = base_bytes[..c_pos].to_vec();
            crafted.extend_from_slice(&hdr_body);
            crafted.extend_from_slice(&cont_body);
            std::fs::write(dst_cram, &crafted).expect("write spoof codec cram");
            let crai_rec = vec![noodles::cram::crai::Record::new(
                Some(0),
                Position::try_from(5usize).ok(),
                10,
                c_pos as u64,
                new_lm0 as u64,
                (sh_block.len() + core_blk.len() + ext_blk.len()) as u64,
            )];
            noodles::cram::crai::fs::write(dst_cram.with_extension("cram.crai"), &crai_rec)
                .expect("write spoof codec crai");
        };

        let rans4x8_2gib_ext = vec![
            0x04, 0x04, 0x01, 0x09, 0x10, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0x7f,
        ];
        let gzip_2gib_core = vec![
            0x01, 0x05, 0x00, 0x02, 0xf7, 0xff, 0xff, 0xff, 0x0f, 0x1f, 0x8b,
        ];
        let nametok_8gib_ext = vec![
            0x08, 0x04, 0x01, 0x09, 0x10, 0x10, 0x00, 0x00, 0x00, 0x80, 0x84, 0x1e, 0x00, 0x00,
        ];
        let valid_1b_core = vec![0x00, 0x05, 0x00, 0x01, 0x01, 0x00];

        write_spoof(
            &spoof_gzip_core_cram,
            gzip_2gib_core,
            rans4x8_2gib_ext.clone(),
        );
        write_spoof(
            &spoof_rans_ext_cram,
            valid_1b_core.clone(),
            rans4x8_2gib_ext,
        );
        write_spoof(&spoof_nametok_ext_cram, valid_1b_core, nametok_8gib_ext);
    }

    for (label, cram_path, require_exceeds) in [
        ("truncated_container", &trunc_cram, false),
        ("spoofed_i32_max_container_len", &huge_len_cram, true),
        ("spoofed_slice_record_count", &spoof_slice_cram, true),
        ("spoofed_gzip_core_2gib", &spoof_gzip_core_cram, true),
        ("spoofed_rans4x8_ext_2gib", &spoof_rans_ext_cram, true),
        ("spoof_nametok_ext_8gib", &spoof_nametok_ext_cram, true),
    ] {
        let out = base_cmd()
            .arg("-G")
            .arg(&ref_fa)
            .arg("-b")
            .arg(cram_path)
            .args(["-R", "chr1:1-50", "-th", "1"])
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        assert!(!out.status.success(), "{label} must exit non-zero cleanly");
        #[cfg(unix)]
        assert_eq!(out.status.signal(), None, "{label} died by signal");
        assert_ne!(out.status.code(), Some(101), "{label} panicked");
        assert!(
            out.stdout.is_empty(),
            "{label} must emit 0 VCF bytes to stdout before failing"
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            !stderr.contains("panicked"),
            "{label} emitted panic on stderr: {stderr}"
        );
        if require_exceeds {
            assert!(
                stderr.contains("exceeds"),
                "{label} expected 'exceeds' diagnostic on stderr, got: {stderr}"
            );
        }
    }
}

#[test]
fn cli_and_bed_control_char_rejection_sam_eq_bases_and_colon_bam_sv_success() {
    use noodles::core::Position;
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    use noodles::sam::alignment::record::{Flags, MappingQuality};
    use noodles::sam::alignment::record_buf::{Cigar, RecordBuf};

    ensure_fastas_converted();
    let dir = tempfile::TempDir::new().expect("tempdir");
    let root = workspace_root();
    let droot = data_root();

    let micro_fa = root.join("fixtures/micro/micro.ref.fa");
    let micro_bam = root.join("fixtures/micro/micro.bam");
    let micro_bai = root.join("fixtures/micro/micro.bam.bai");

    // -------------------------------------------------------------------------
    // 1. `--reference` / `-R` / `-N` / BED newline, tab, space, and NUL injection rejected cleanly
    // -------------------------------------------------------------------------
    for (label, bad_args) in [
        (
            "ref_newline",
            vec![
                "-G".to_string(),
                "bad\n##INJECT=1.fa".to_string(),
                "-b".to_string(),
                micro_bam.to_string_lossy().into_owned(),
                "-R".to_string(),
                "chr1:40-260".to_string(),
            ],
        ),
        (
            "ref_tab",
            vec![
                "--reference".to_string(),
                "bad\tref.fa".to_string(),
                "-b".to_string(),
                micro_bam.to_string_lossy().into_owned(),
                "-R".to_string(),
                "chr1:40-260".to_string(),
            ],
        ),
        (
            "region_newline",
            vec![
                "-G".to_string(),
                micro_fa.to_string_lossy().into_owned(),
                "-b".to_string(),
                micro_bam.to_string_lossy().into_owned(),
                "-R".to_string(),
                "chr1:40-260\nevil".to_string(),
            ],
        ),
        (
            "region_tab_gene",
            vec![
                "-G".to_string(),
                micro_fa.to_string_lossy().into_owned(),
                "-b".to_string(),
                micro_bam.to_string_lossy().into_owned(),
                "-R".to_string(),
                "chr1:40-260:GENE\tINJECT".to_string(),
                "-E".to_string(),
                "3".to_string(),
            ],
        ),
        (
            "region_space_contig",
            vec![
                "-G".to_string(),
                micro_fa.to_string_lossy().into_owned(),
                "-b".to_string(),
                micro_bam.to_string_lossy().into_owned(),
                "-R".to_string(),
                "chr 1:40-260".to_string(),
            ],
        ),
        (
            "sample_newline",
            vec![
                "-G".to_string(),
                micro_fa.to_string_lossy().into_owned(),
                "-b".to_string(),
                micro_bam.to_string_lossy().into_owned(),
                "-N".to_string(),
                "SAMPLE\n#INJECT".to_string(),
                "-R".to_string(),
                "chr1:40-260".to_string(),
            ],
        ),
    ] {
        let out = base_cmd()
            .args(&bad_args)
            .arg("--threads=1")
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        assert!(!out.status.success(), "{label} must be rejected cleanly");
        #[cfg(unix)]
        assert_eq!(out.status.signal(), None, "{label} died by signal");
        assert_ne!(out.status.code(), Some(101), "{label} panicked");
        assert!(
            out.stdout.is_empty(),
            "{label} must emit 0 VCF bytes to stdout"
        );
    }

    for (idx, (label, bed_payload)) in [
        ("bed_nul_gene", b"chr1\t40\t260\tTP\x0053\n".as_slice()),
        ("bed_nul_contig", b"chr\x001\t40\t260\tTP53\n".as_slice()),
        ("bed_del_gene", b"chr1\t40\t260\tTP\x7f53\n".as_slice()),
    ]
    .into_iter()
    .enumerate()
    {
        let bad_bed = dir.path().join(format!("bad_{idx}_{label}.bed"));
        std::fs::write(&bad_bed, bed_payload).expect("write bad bed");
        let out = base_cmd()
            .arg("-G")
            .arg(&micro_fa)
            .arg("-b")
            .arg(&micro_bam)
            .args(["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z", "-th", "1"])
            .arg(&bad_bed)
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        assert!(!out.status.success(), "{label} must be rejected cleanly");
        #[cfg(unix)]
        assert_eq!(out.status.signal(), None, "{label} died by signal");
        assert_ne!(out.status.code(), Some(101), "{label} panicked");
        assert!(
            out.stdout.is_empty(),
            "{label} must emit 0 VCF bytes to stdout"
        );
    }

    // -------------------------------------------------------------------------
    // 2. SAM `=` bases (BAM nybble-0 `Seq::Eq`) succeed cleanly without mapping to `N`
    // -------------------------------------------------------------------------
    let ref_len = 120usize;
    let motif = b"CGGCCAGTTGGACCGTAGGTTCAC";
    let mut ref_bytes: Vec<u8> = (0..ref_len).map(|i| motif[i % motif.len()]).collect();
    ref_bytes[29] = b'A'; // 1-based pos 30
    let eq_fa = dir.path().join("eq_ref.fa");
    let eq_fai = dir.path().join("eq_ref.fa.fai");
    std::fs::write(
        &eq_fa,
        format!(
            ">chr1\n{}\n",
            std::str::from_utf8(&ref_bytes).expect("ASCII ref")
        ),
    )
    .expect("write eq_ref.fa");
    std::fs::write(
        &eq_fai,
        format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
    )
    .expect("write eq_ref.fa.fai");

    let mut eq_reads = Vec::new();
    for idx in 0..16usize {
        let s1 = 12 + (idx % 5);
        let mut seq = ref_bytes[(s1 - 1)..(s1 - 1 + 40)].to_vec();
        if idx < 8 {
            seq[30 - s1] = b'=';
        }
        let flags = if idx % 2 == 1 {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        let cigar: Cigar = [Op::new(Kind::Match, 40)].into_iter().collect();
        eq_reads.push(
            RecordBuf::builder()
                .set_name(format!("eq_r_{idx}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(s1).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![38u8; 40].into())
                .build(),
        );
    }
    eq_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
    let eq_bam = dir.path().join("sam_eq.bam");
    write_indexed_bam(&eq_bam, "chr1", ref_len, &eq_reads).expect("write sam_eq.bam");

    let eq_out = base_cmd()
        .arg("-G")
        .arg(&eq_fa)
        .arg("-b")
        .arg(&eq_bam)
        .args(["-R", "chr1:1-60", "-th", "1"])
        .output()
        .expect("spawn sam_eq.bam");
    assert!(
        eq_out.status.success(),
        "SAM '=' BAM run failed: {}",
        String::from_utf8_lossy(&eq_out.stderr)
    );
    let eq_vcf = String::from_utf8(eq_out.stdout).expect("UTF-8 eq VCF");
    let eq_recs: Vec<&str> = eq_vcf.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(
        eq_recs.len(),
        1,
        "expected 1 variant record, got {eq_recs:?}"
    );
    assert!(
        eq_recs[0].starts_with("chr1\t30\t.\tA\t=\t"),
        "expected SAM '=' allele preserved at chr1:30, got: {}",
        eq_recs[0]
    );

    // -------------------------------------------------------------------------
    // 3. Colon-containing single-BAM paths (`chr17:100-200.bam` & `colon:sample.bam` SV run)
    // -------------------------------------------------------------------------
    let colon_micro_bam = dir.path().join("chr17:100-200.bam");
    let colon_micro_bai = dir.path().join("chr17:100-200.bam.bai");
    std::fs::copy(&micro_bam, &colon_micro_bam).expect("copy chr17:100-200.bam");
    std::fs::copy(&micro_bai, &colon_micro_bai).expect("copy chr17:100-200.bam.bai");

    let colon_micro_out = base_cmd()
        .arg("-G")
        .arg(&micro_fa)
        .arg("-b")
        .arg(&colon_micro_bam)
        .args(["-R", "chr1:40-260", "-N", "COLON_MICRO", "-th", "1"])
        .output()
        .expect("spawn chr17:100-200.bam");
    assert!(
        colon_micro_out.status.success(),
        "chr17:100-200.bam failed: {}",
        String::from_utf8_lossy(&colon_micro_out.stderr)
    );
    let colon_micro_vcf = String::from_utf8(colon_micro_out.stdout).expect("UTF-8 colon micro VCF");
    assert!(
        colon_micro_vcf.lines().any(|l| !l.starts_with('#')),
        "expected variant calls on chr17:100-200.bam, got:\n{colon_micro_vcf}"
    );

    // Exercise active SV calling (`sv::find_all_sv_paths`) on a colon-named BAM (`colon:sample.bam`)
    let hg19_fa = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let invsv_src = droot
        .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.INVSV.bam");
    let invsv_bai_src = droot
        .join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.INVSV.bam.bai");
    let colon_sv_bam = dir.path().join("colon:sample.bam");
    let colon_sv_bai = dir.path().join("colon:sample.bam.bai");
    std::fs::copy(&invsv_src, &colon_sv_bam).expect("copy colon:sample.bam");
    std::fs::copy(&invsv_bai_src, &colon_sv_bai).expect("copy colon:sample.bam.bai");

    let baseline_sv = base_cmd()
        .arg("-G")
        .arg(&hg19_fa)
        .arg("-b")
        .arg(&invsv_src)
        .args([
            "-R",
            "chr20:46841555-46845755",
            "-f",
            "0.001",
            "-L",
            "1000",
            "-N",
            "SV_SAMPLE",
            "-th",
            "1",
        ])
        .output()
        .expect("spawn baseline INVSV");
    assert!(baseline_sv.status.success());

    let colon_sv_out = base_cmd()
        .arg("-G")
        .arg(&hg19_fa)
        .arg("-b")
        .arg(&colon_sv_bam)
        .args([
            "-R",
            "chr20:46841555-46845755",
            "-f",
            "0.001",
            "-L",
            "1000",
            "-N",
            "SV_SAMPLE",
            "-th",
            "1",
        ])
        .output()
        .expect("spawn colon:sample.bam INVSV");
    assert!(
        colon_sv_out.status.success(),
        "colon:sample.bam SV calling failed: {}",
        String::from_utf8_lossy(&colon_sv_out.stderr)
    );
    assert_eq!(
        colon_sv_out.stdout, baseline_sv.stdout,
        "colon:sample.bam SV VCF must match baseline INVSV output byte-for-byte"
    );
    let colon_sv_vcf = String::from_utf8_lossy(&colon_sv_out.stdout);
    assert!(
        colon_sv_vcf.contains("<INV>"),
        "expected <INV> SV calls on colon:sample.bam, got:\n{colon_sv_vcf}"
    );
}

#[test]
fn stderr_neutralizes_ansi_osc_and_c1_escapes_on_clap_and_runtime_errors() {
    let dir = tempfile::TempDir::new().expect("tempdir");
    let osc_and_c1 = "evil_\x1b]52;c;SGVsbG8=\x07_\x1b[31m_\u{9b}2J_end";

    // 1. Fatal `clap` parse error containing raw ESC/BEL (OSC 52), standalone BEL, and C1 CSI (`U+009B`)
    let clap_payload = format!("{osc_and_c1}_\x07");
    let clap_err = base_cmd()
        .arg(format!("--threads={clap_payload}"))
        .output()
        .expect("spawn clap parse error with ANSI/OSC/C1 escapes");
    assert!(!clap_err.status.success(), "clap invalid value must fail");
    #[cfg(unix)]
    assert_eq!(clap_err.status.signal(), None);
    assert_ne!(clap_err.status.code(), Some(101));
    let clap_stderr = String::from_utf8(clap_err.stderr).expect("UTF-8 clap stderr");
    assert!(
        !clap_stderr.contains('\x1b')
            && !clap_stderr.contains('\x07')
            && !clap_stderr.contains('\u{9b}'),
        "clap stderr leaked raw terminal escape bytes: {clap_stderr:?}"
    );
    assert!(
        clap_stderr.contains("\\u{9b}"),
        "clap stderr must neutralize C1 CSI control bytes not stripped by clap, got: {clap_stderr}"
    );

    // 2. Fatal runtime `VardictError` exits:
    //    - `-G` hygiene error
    //    - derived-sample `-b` hygiene error (without `-N`)
    //    - `--output <hostile_dir>` runtime `IsADirectory` error (echoing the hostile path through `sanitize_for_terminal`)
    let unindexed_hostile_bam = dir.path().join(format!("{osc_and_c1}.bam"));
    std::fs::copy(
        workspace_root().join("fixtures/micro/micro.bam"),
        &unindexed_hostile_bam,
    )
    .expect("copy unindexed hostile bam");
    let hostile_out_dir = dir.path().join(format!("out_{osc_and_c1}"));
    std::fs::create_dir_all(&hostile_out_dir).expect("mkdir hostile_out_dir");

    for (label, mode) in [
        ("ref_hygiene_error", "ref"),
        ("bam_derived_sample_hygiene_error", "bam_sample"),
        ("output_dir_runtime_error", "out_dir"),
    ] {
        let mut cmd = base_cmd();
        match mode {
            "ref" => {
                cmd.arg("-G").arg(&unindexed_hostile_bam).args([
                    "-b",
                    "fixtures/micro/micro.bam",
                    "-R",
                    "chr1:40-260",
                ]);
            }
            "bam_sample" => {
                cmd.args(["-G", "fixtures/micro/micro.ref.fa", "-b"])
                    .arg(&unindexed_hostile_bam)
                    .args(["-R", "chr1:40-260"]);
            }
            _ => {
                cmd.args([
                    "-G",
                    "fixtures/micro/micro.ref.fa",
                    "-b",
                    "fixtures/micro/micro.bam",
                    "-R",
                    "chr1:40-260",
                    "--output",
                ])
                .arg(&hostile_out_dir);
            }
        }
        let rt_err = cmd
            .output()
            .unwrap_or_else(|e| panic!("spawn {label}: {e}"));
        assert!(!rt_err.status.success(), "{label} must exit non-zero");
        #[cfg(unix)]
        assert_eq!(rt_err.status.signal(), None);
        assert_ne!(rt_err.status.code(), Some(101));
        let rt_stderr = String::from_utf8(rt_err.stderr).expect("UTF-8 runtime stderr");
        assert!(
            !rt_stderr.contains('\x1b')
                && !rt_stderr.contains('\x07')
                && !rt_stderr.contains('\u{9b}'),
            "{label} leaked raw terminal escape bytes on stderr: {rt_stderr:?}"
        );
        if mode == "out_dir" {
            assert!(
                rt_stderr.contains("\\u{1b}")
                    && rt_stderr.contains("\\u{7}")
                    && rt_stderr.contains("\\u{9b}"),
                "{label} must neutralize ESC, BEL, and C1 CSI on stderr, got: {rt_stderr}"
            );
        }
    }
}

#[test]
fn readonly_parent_direct_temp_staged_and_nofollow_symlink_rejection() {
    #[cfg(unix)]
    {
        use std::os::unix::fs::{symlink, PermissionsExt as _};

        let dir = tempfile::TempDir::new().expect("tempdir");
        let root = workspace_root();
        let plain_fa = root.join("fixtures/micro/micro.ref.fa");
        let plain_bam = root.join("fixtures/micro/micro.bam");
        let plain_bed = root.join("fixtures/micro/micro.bed");
        let bed_flags = [
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "--threads=1",
        ];

        let baseline = base_cmd()
            .arg("-G")
            .arg(&plain_fa)
            .arg("-b")
            .arg(&plain_bam)
            .args(bed_flags)
            .arg(&plain_bed)
            .output()
            .expect("spawn baseline stdout");
        assert!(baseline.status.success());

        let victim_out = dir.path().join("victim_out.txt");
        let victim_stats = dir.path().join("victim_stats.txt");
        let victim_out_bytes = b"VICTIM_OUT_SENTINEL_UNTOUCHED\n";
        let victim_stats_bytes = b"VICTIM_STATS_SENTINEL_UNTOUCHED\n";
        std::fs::write(&victim_out, victim_out_bytes).expect("write victim_out.txt");
        std::fs::write(&victim_stats, victim_stats_bytes).expect("write victim_stats.txt");

        let ro_dir = dir.path().join("ro_dir_0555");
        std::fs::create_dir_all(&ro_dir).expect("mkdir ro_dir_0555");
        let ro_out = ro_dir.join("out.vcf");
        let ro_stats = ro_dir.join("stats.json");
        std::fs::write(&ro_out, b"OLD_RO_OUT_SEED\n").expect("seed ro_dir/out.vcf");
        std::fs::write(&ro_stats, b"OLD_RO_STATS_SEED\n").expect("seed ro_dir/stats.json");

        let sym_out = ro_dir.join("sym_out.vcf");
        let sym_stats = ro_dir.join("sym_stats.json");
        symlink(&victim_out, &sym_out).expect("symlink sym_out.vcf -> victim_out.txt");
        symlink(&victim_stats, &sym_stats).expect("symlink sym_stats.json -> victim_stats.txt");

        std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o555))
            .expect("chmod 0555 ro_dir_0555");

        let non_root_enforced = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(ro_dir.join("probe"))
            .is_err();

        if non_root_enforced {
            // 1. Pre-existing writable regular files in `0555` parent succeed via `DirectTempStaged` / `DirectPinned`
            let ok_ro = base_cmd()
                .arg("-G")
                .arg(&plain_fa)
                .arg("-b")
                .arg(&plain_bam)
                .args(bed_flags)
                .arg("--output")
                .arg(&ro_out)
                .arg("--stats-json")
                .arg(&ro_stats)
                .arg(&plain_bed)
                .output()
                .expect("spawn 0555 pre-existing regular output + stats-json");

            // 2. Failing mid-run invocation in `0555` parent preserves committed bytes untouched
            let fail_ro = base_cmd()
                .arg("-G")
                .arg(&plain_fa)
                .arg("-b")
                .arg(dir.path().join("missing_nonexistent.bam"))
                .args(["-R", "chr1:40-260", "--threads=1", "--output"])
                .arg(&ro_out)
                .arg("--stats-json")
                .arg(&ro_stats)
                .output()
                .expect("spawn 0555 failing run");

            // 3. Symlinked `--output` in `0555` parent is rejected via `O_NOFOLLOW` without mutating target
            let sym_out_run = base_cmd()
                .arg("-G")
                .arg(&plain_fa)
                .arg("-b")
                .arg(&plain_bam)
                .args(bed_flags)
                .arg("--output")
                .arg(&sym_out)
                .arg(&plain_bed)
                .output()
                .expect("spawn 0555 symlink --output");

            // 4. Symlinked `--stats-json` in `0555` parent is rejected via `O_NOFOLLOW` without mutating target
            let sym_stats_run = base_cmd()
                .arg("-G")
                .arg(&plain_fa)
                .arg("-b")
                .arg(&plain_bam)
                .args(bed_flags)
                .arg("--stats-json")
                .arg(&sym_stats)
                .arg(&plain_bed)
                .output()
                .expect("spawn 0555 symlink --stats-json");

            let committed_vcf = std::fs::read(&ro_out).expect("read ro_dir/out.vcf");
            let committed_stats =
                String::from_utf8(std::fs::read(&ro_stats).expect("read ro_dir/stats.json"))
                    .expect("UTF-8 stats.json");
            let after_victim_out = std::fs::read(&victim_out).expect("read victim_out.txt");
            let after_victim_stats = std::fs::read(&victim_stats).expect("read victim_stats.txt");

            // Restore 0755 BEFORE assertions so TempDir drop always succeeds.
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755))
                .expect("restore chmod 0755 ro_dir_0555");

            assert!(
                ok_ro.status.success(),
                "0555 pre-existing regular file DirectTempStaged run failed: {}",
                String::from_utf8_lossy(&ok_ro.stderr)
            );
            assert_eq!(
                committed_vcf, baseline.stdout,
                "0555 DirectTempStaged --output must match stdout VCF byte-for-byte, and failing run must preserve it"
            );
            assert!(
                committed_stats.contains("\"mode\": \"Simple\""),
                "0555 DirectPinned --stats-json must emit valid telemetry and preserve it on failure, got: {committed_stats}"
            );

            assert!(
                !fail_ro.status.success(),
                "failing 0555 run must exit non-zero"
            );
            assert_ne!(fail_ro.status.code(), Some(101));

            assert!(
                !sym_out_run.status.success(),
                "symlinked --output in 0555 parent must be rejected via O_NOFOLLOW"
            );
            assert_ne!(sym_out_run.status.code(), Some(101));
            assert_eq!(
                after_victim_out, victim_out_bytes,
                "symlink target victim_out.txt must remain 100% untouched"
            );

            assert!(
                !sym_stats_run.status.success(),
                "symlinked --stats-json in 0555 parent must be rejected via O_NOFOLLOW"
            );
            assert_ne!(sym_stats_run.status.code(), Some(101));
            assert_eq!(
                after_victim_stats, victim_stats_bytes,
                "symlink target victim_stats.txt must remain 100% untouched"
            );
        } else {
            let _ = std::fs::remove_file(ro_dir.join("probe"));
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755))
                .expect("restore chmod 0755 ro_dir_0555");
        }
    }
}

#[test]
fn output_bgzf_without_index_cleans_stale_sidecars_and_preflights_hazards() {
    use std::io::Read as _;

    let dir = tempfile::TempDir::new().expect("tempdir");
    let ref_abs = workspace_root().join("fixtures/micro/micro.ref.fa");
    let bam_abs = workspace_root().join("fixtures/micro/micro.bam");
    let bed_abs = workspace_root().join("fixtures/micro/micro.bed");

    let common_args = [
        "-G".to_string(),
        ref_abs.to_string_lossy().into_owned(),
        "-b".to_string(),
        bam_abs.to_string_lossy().into_owned(),
        "-c".to_string(),
        "1".to_string(),
        "-S".to_string(),
        "2".to_string(),
        "-E".to_string(),
        "3".to_string(),
        "-g".to_string(),
        "4".to_string(),
        "-z".to_string(),
        bed_abs.to_string_lossy().into_owned(),
        "--threads=1".to_string(),
    ];

    let stdout_run = base_cmd()
        .args(&common_args)
        .output()
        .expect("spawn baseline stdout");
    assert!(stdout_run.status.success());

    // 1. Write --output out.vcf.gz --tbi + dummy .csi, then re-run WITHOUT --tbi/--csi:
    //    both stale .tbi and .csi must be removed while out.vcf.gz is valid BGZF.
    let vcf_gz = dir.path().join("unindexed_clean.vcf.gz");
    let tbi_sidecar = dir.path().join("unindexed_clean.vcf.gz.tbi");
    let csi_sidecar = dir.path().join("unindexed_clean.vcf.gz.csi");
    let indexed_run = base_cmd()
        .args(&common_args)
        .arg("--output")
        .arg(&vcf_gz)
        .arg("--tbi")
        .output()
        .expect("spawn initial --tbi run");
    assert!(indexed_run.status.success());
    assert!(tbi_sidecar.is_file(), "initial .tbi must exist");
    std::fs::write(&csi_sidecar, b"STALE_CSI_BYTES").expect("seed dummy .csi");

    let unindexed_run = base_cmd()
        .args(&common_args)
        .arg("--output")
        .arg(&vcf_gz)
        .output()
        .expect("spawn unindexed overwrite run");
    assert!(
        unindexed_run.status.success(),
        "unindexed overwrite failed: {}",
        String::from_utf8_lossy(&unindexed_run.stderr)
    );
    assert!(
        !tbi_sidecar.exists(),
        "stale .tbi sidecar must be removed when overwriting .vcf.gz without --tbi/--csi"
    );
    assert!(
        !csi_sidecar.exists(),
        "stale .csi sidecar must be removed when overwriting .vcf.gz without --tbi/--csi"
    );
    let mut bgzf_reader =
        noodles::bgzf::io::Reader::new(std::fs::File::open(&vcf_gz).expect("open out.vcf.gz"));
    let mut decompressed = Vec::new();
    bgzf_reader
        .read_to_end(&mut decompressed)
        .expect("decompress out.vcf.gz");
    assert_eq!(decompressed, stdout_run.stdout);

    // 2. Bare relative filename "out.vcf.gz" in current working directory (parent == Some("") -> ".")
    let cwd_dir = dir.path().join("bare_cwd");
    std::fs::create_dir(&cwd_dir).expect("mkdir bare_cwd");
    let bare_tbi = cwd_dir.join("out.vcf.gz.tbi");
    let bare_csi = cwd_dir.join("out.vcf.gz.csi");
    std::fs::write(&bare_tbi, b"STALE_BARE_TBI").expect("seed bare .tbi");
    std::fs::write(&bare_csi, b"STALE_BARE_CSI").expect("seed bare .csi");
    let bare_run = Command::new(env!("CARGO_BIN_EXE_vardictrust"))
        .current_dir(&cwd_dir)
        .args(&common_args)
        .args(["--output", "out.vcf.gz"])
        .output()
        .expect("spawn bare out.vcf.gz in cwd");
    assert!(
        bare_run.status.success(),
        "bare out.vcf.gz failed: {}",
        String::from_utf8_lossy(&bare_run.stderr)
    );
    assert!(!bare_tbi.exists(), "bare out.vcf.gz.tbi must be removed");
    assert!(!bare_csi.exists(), "bare out.vcf.gz.csi must be removed");
    let mut bare_decompressed = Vec::new();
    noodles::bgzf::io::Reader::new(
        std::fs::File::open(cwd_dir.join("out.vcf.gz")).expect("open bare out.vcf.gz"),
    )
    .read_to_end(&mut bare_decompressed)
    .expect("decompress bare out.vcf.gz");
    assert_eq!(bare_decompressed, stdout_run.stdout);

    // 3. Directory sidecar `mkdir out.vcf.gz.tbi` (and `.csi`) without --tbi -> rejected up front (`is a directory`)
    let dir_guard_vcf = dir.path().join("dir_sidecar.vcf.gz");
    std::fs::write(&dir_guard_vcf, b"PREEXISTING_BGZF_SENTINEL").expect("seed dir_sidecar.vcf.gz");
    for ext in ["tbi", "csi"] {
        let sidecar_dir = dir.path().join(format!("dir_sidecar.vcf.gz.{ext}"));
        std::fs::create_dir(&sidecar_dir).expect("mkdir sidecar dir");
        let dir_run = base_cmd()
            .args(&common_args)
            .arg("--output")
            .arg(&dir_guard_vcf)
            .output()
            .expect("spawn with directory sidecar without --tbi/--csi");
        assert!(
            !dir_run.status.success(),
            "directory .{ext} sidecar must be rejected up front"
        );
        assert_ne!(dir_run.status.code(), Some(101));
        assert!(
            String::from_utf8_lossy(&dir_run.stderr).contains("is a directory"),
            "expected IsADirectory message for .{ext} sidecar, got: {}",
            String::from_utf8_lossy(&dir_run.stderr)
        );
        assert_eq!(
            std::fs::read(&dir_guard_vcf).expect("read dir_sidecar.vcf.gz"),
            b"PREEXISTING_BGZF_SENTINEL",
            "pre-existing target bytes must remain untouched when sidecar is a directory"
        );
        std::fs::remove_dir(&sidecar_dir).expect("rmdir sidecar dir");
    }

    #[cfg(unix)]
    {
        use std::os::unix::fs::{symlink, PermissionsExt as _};

        // 4. Symlink collisions on unindexed .vcf.gz sidecars (vs --output, --stats-json, and input BAM)
        let col_vcf = dir.path().join("col_unindexed.vcf.gz");
        let col_tbi = dir.path().join("col_unindexed.vcf.gz.tbi");
        std::fs::write(&col_vcf, b"COL_OUT_SENTINEL").expect("seed col_unindexed.vcf.gz");
        symlink(&col_vcf, &col_tbi).expect("symlink .tbi -> .vcf.gz");
        let col_out_run = base_cmd()
            .args(&common_args)
            .arg("--output")
            .arg(&col_vcf)
            .output()
            .expect("spawn unindexed colliding .tbi -> --output");
        assert!(!col_out_run.status.success());
        assert!(String::from_utf8_lossy(&col_out_run.stderr)
            .contains("must not point to the same file"));
        assert_eq!(
            std::fs::read(&col_vcf).expect("read col_unindexed.vcf.gz"),
            b"COL_OUT_SENTINEL"
        );
        std::fs::remove_file(&col_tbi).expect("rm col_tbi");

        let stats_file = dir.path().join("keep_stats.json");
        std::fs::write(&stats_file, b"{\"keep\":1}").expect("seed keep_stats.json");
        let col_csi = dir.path().join("col_unindexed.vcf.gz.csi");
        symlink(&stats_file, &col_csi).expect("symlink .csi -> stats.json");
        let col_stats_run = base_cmd()
            .args(&common_args)
            .arg("--output")
            .arg(&col_vcf)
            .arg("--stats-json")
            .arg(&stats_file)
            .output()
            .expect("spawn unindexed colliding .csi -> --stats-json");
        assert!(!col_stats_run.status.success());
        assert!(String::from_utf8_lossy(&col_stats_run.stderr)
            .contains("must not point to the same file"));
        assert_eq!(
            std::fs::read(&stats_file).expect("read keep_stats.json"),
            b"{\"keep\":1}"
        );
        std::fs::remove_file(&col_csi).expect("rm col_csi");

        let bam_len_before = std::fs::metadata(&bam_abs).expect("stat micro.bam").len();
        symlink(&bam_abs, &col_tbi).expect("symlink .tbi -> micro.bam");
        let col_in_run = base_cmd()
            .args(&common_args)
            .arg("--output")
            .arg(&col_vcf)
            .output()
            .expect("spawn unindexed colliding .tbi -> input BAM");
        assert!(!col_in_run.status.success());
        assert!(
            String::from_utf8_lossy(&col_in_run.stderr).contains("must not point to the same file")
        );
        assert_eq!(
            std::fs::metadata(&bam_abs).expect("stat micro.bam").len(),
            bam_len_before
        );
        std::fs::remove_file(&col_tbi).expect("rm col_tbi");

        // 5. Pre-existing out.vcf.gz + out.vcf.gz.tbi in a 0o555 read-only parent directory (non-root)
        //    without --tbi -> fails cleanly in preflight BEFORE overwriting out.vcf.gz!
        let ro_dir = dir.path().join("ro_stale_sidecar_0555");
        std::fs::create_dir(&ro_dir).expect("mkdir ro_stale_sidecar_0555");
        let ro_vcf = ro_dir.join("out.vcf.gz");
        let ro_tbi = ro_dir.join("out.vcf.gz.tbi");
        std::fs::write(&ro_vcf, b"RO_ORIG_VCF_GZ_BYTES").expect("seed ro out.vcf.gz");
        std::fs::write(&ro_tbi, b"RO_STALE_TBI_BYTES").expect("seed ro out.vcf.gz.tbi");
        std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o555))
            .expect("chmod 0555 ro_stale_sidecar_0555");

        let non_root_enforced = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(ro_dir.join("probe"))
            .is_err();

        if non_root_enforced {
            let ro_run = base_cmd()
                .args(&common_args)
                .arg("--output")
                .arg(&ro_vcf)
                .output()
                .expect("spawn unindexed overwrite in 0555 dir with stale .tbi");
            let after_ro_vcf = std::fs::read(&ro_vcf).expect("read ro out.vcf.gz");
            let after_ro_tbi = std::fs::read(&ro_tbi).expect("read ro out.vcf.gz.tbi");
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755))
                .expect("restore chmod 0755 ro_stale_sidecar_0555");

            assert!(
                !ro_run.status.success(),
                "0555 parent with unremovable stale .tbi must fail in preflight"
            );
            assert_ne!(ro_run.status.code(), Some(101));
            let ro_stderr = String::from_utf8_lossy(&ro_run.stderr);
            assert!(
                ro_stderr.contains("cannot remove stale")
                    && ro_stderr.contains("read-only parent directory"),
                "expected actionable read-only stale index preflight error, got: {ro_stderr}"
            );
            assert_eq!(
                after_ro_vcf, b"RO_ORIG_VCF_GZ_BYTES",
                "ro out.vcf.gz bytes must remain 100% untouched when stale .tbi preflight fails"
            );
            assert_eq!(after_ro_tbi, b"RO_STALE_TBI_BYTES");
        } else {
            let _ = std::fs::remove_file(ro_dir.join("probe"));
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755))
                .expect("restore chmod 0755 ro_stale_sidecar_0555");
        }
    }
}

#[test]
fn threads_flag_positional_bed_and_commons_cli_duplicate_parity() {
    let dir = tempfile::TempDir::new().expect("tempdir");
    let stats_all = dir.path().join("stats_all.json");
    let stats_dup_bed = dir.path().join("stats_dup_bed.json");
    let stats_dup_bogus = dir.path().join("stats_dup_bogus.json");

    let count_vcf_variants = |stdout: &[u8]| -> usize {
        String::from_utf8_lossy(stdout)
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .count()
    };

    let bed_cols = ["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z", "1"];

    // 1. `-th micro.bed` -> succeeds with 2 variants (`threads = all_cores`)
    let run1 = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
        ])
        .args(bed_cols)
        .arg("--stats-json")
        .arg(&stats_all)
        .args(["-th", "fixtures/micro/micro.bed"])
        .output()
        .expect("spawn -th micro.bed");
    assert!(
        run1.status.success(),
        "-th micro.bed failed: {}",
        String::from_utf8_lossy(&run1.stderr)
    );
    assert_eq!(count_vcf_variants(&run1.stdout), 2);
    let expected_all_cores = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    let stats_all_text = std::fs::read_to_string(&stats_all).expect("read stats_all.json");
    assert!(
        stats_all_text.contains(&format!("\"threads\": {expected_all_cores}")),
        "expected threads={expected_all_cores} in stats_all.json, got:\n{stats_all_text}"
    );

    // 2. `--threads micro.bed` -> succeeds with 2 variants
    let run2 = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
        ])
        .args(bed_cols)
        .args(["--threads", "fixtures/micro/micro.bed"])
        .output()
        .expect("spawn --threads micro.bed");
    assert!(
        run2.status.success(),
        "--threads micro.bed failed: {}",
        String::from_utf8_lossy(&run2.stderr)
    );
    assert_eq!(run2.stdout, run1.stdout);

    // 3. `-th micro.bed -N SAMPLE1` (trailing flag after positional BED) -> succeeds with SAMPLE1
    let run3 = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
        ])
        .args(bed_cols)
        .args(["-th", "fixtures/micro/micro.bed", "-N", "SAMPLE1"])
        .output()
        .expect("spawn -th micro.bed -N SAMPLE1");
    assert!(
        run3.status.success(),
        "-th micro.bed -N SAMPLE1 failed: {}",
        String::from_utf8_lossy(&run3.stderr)
    );
    assert_eq!(count_vcf_variants(&run3.stdout), 2);
    assert!(
        String::from_utf8_lossy(&run3.stdout).contains("\tFORMAT\tSAMPLE1\n"),
        "expected SAMPLE1 in #CHROM header"
    );

    // 4. `-th 2 -th micro.bed -N SAMPLE1` -> succeeds with threads = 2 and SAMPLE1
    let run4 = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
        ])
        .args(bed_cols)
        .arg("--stats-json")
        .arg(&stats_dup_bed)
        .args([
            "-th",
            "2",
            "-th",
            "fixtures/micro/micro.bed",
            "-N",
            "SAMPLE1",
        ])
        .output()
        .expect("spawn -th 2 -th micro.bed -N SAMPLE1");
    assert!(
        run4.status.success(),
        "-th 2 -th micro.bed -N SAMPLE1 failed: {}",
        String::from_utf8_lossy(&run4.stderr)
    );
    assert_eq!(run4.stdout, run3.stdout);
    assert!(
        std::fs::read_to_string(&stats_dup_bed)
            .expect("read stats_dup_bed.json")
            .contains("\"threads\": 2"),
        "expected threads=2 for -th 2 -th micro.bed"
    );

    // 5. `-th 2 -th bogus micro.bed` -> succeeds with threads = 2 (Commons-CLI first-wins parity)
    let run5 = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
        ])
        .args(bed_cols)
        .arg("--stats-json")
        .arg(&stats_dup_bogus)
        .args(["-th", "2", "-th", "bogus", "fixtures/micro/micro.bed"])
        .output()
        .expect("spawn -th 2 -th bogus micro.bed");
    assert!(
        run5.status.success(),
        "-th 2 -th bogus micro.bed failed: {}",
        String::from_utf8_lossy(&run5.stderr)
    );
    assert_eq!(run5.stdout, run1.stdout);
    assert!(
        std::fs::read_to_string(&stats_dup_bogus)
            .expect("read stats_dup_bogus.json")
            .contains("\"threads\": 2"),
        "expected threads=2 for -th 2 -th bogus micro.bed"
    );

    // 6. `-th bogus micro.bed` -> fails cleanly with invalid thread value "bogus"
    let run6 = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
        ])
        .args(bed_cols)
        .args(["-th", "bogus", "fixtures/micro/micro.bed"])
        .output()
        .expect("spawn -th bogus micro.bed");
    assert!(
        !run6.status.success(),
        "-th bogus micro.bed must exit non-zero"
    );
    assert_ne!(run6.status.code(), Some(101));
    let stderr6 = String::from_utf8_lossy(&run6.stderr);
    assert!(
        stderr6.contains("bogus"),
        "stderr must mention invalid thread value 'bogus', got: {stderr6}"
    );
}

#[test]
fn vcf_all_alleles_and_compat_off_bgzf_tbi_and_csi_e2e() {
    use noodles::bam::bai;
    use noodles::core::Position;
    use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::LinearIndex};
    use noodles::csi::binning_index::Indexer;
    use noodles::csi::BinningIndex as _;
    use noodles::sam::{
        alignment::{
            io::Write as _,
            record::{
                cigar::{op::Kind, Op},
                Flags, MappingQuality,
            },
            record_buf::{Cigar, RecordBuf},
        },
        header::record::value::{map::ReferenceSequence as RefSeqMap, Map as HeaderMap},
        Header,
    };
    use std::io::Read as _;

    let dir = tempfile::TempDir::new().expect("tempdir");
    let ref_len = 240usize;
    let motif = b"ACGTTGCAAGCTACGTGCAT";
    let mut ref_seq: Vec<u8> = (0..ref_len).map(|i| motif[i % motif.len()]).collect();
    ref_seq[99] = b'A'; // pos 100 multi-allelic locus on X
    ref_seq[119] = b'A'; // pos 120 locus on chrX

    let fa_path = dir.path().join("mixed_aa.fa");
    let fai_path = dir.path().join("mixed_aa.fa.fai");
    let seq_str = String::from_utf8(ref_seq.clone()).expect("ascii ref");
    let fa_text = format!(">X\n{seq_str}\n>chrX\n{seq_str}\n");
    std::fs::write(&fa_path, &fa_text).expect("write mixed_aa.fa");
    let x_off = 3usize; // ">X\n"
    let chrx_off = x_off + ref_len + 1 + 6; // + "\n>chrX\n"
    std::fs::write(
        &fai_path,
        format!(
            "X\t{ref_len}\t{x_off}\t{ref_len}\t{}\nchrX\t{ref_len}\t{chrx_off}\t{ref_len}\t{}\n",
            ref_len + 1,
            ref_len + 1
        ),
    )
    .expect("write mixed_aa.fa.fai");

    let mk_read = |name: &str, ref_id: usize, start_1: usize, pos_1: usize, alt: u8, rev: bool| {
        let mut seq = ref_seq[start_1 - 1..start_1 - 1 + 45].to_vec();
        seq[pos_1 - start_1] = alt;
        let flags = if rev {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        let cigar: Cigar = [Op::new(Kind::Match, 45)].into_iter().collect();
        RecordBuf::builder()
            .set_name(name)
            .set_flags(flags)
            .set_reference_sequence_id(ref_id)
            .set_alignment_start(Position::try_from(start_1).expect("pos"))
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar(cigar)
            .set_sequence(seq.into())
            .set_quality_scores(vec![39u8; 45].into())
            .build()
    };

    let mut recs = Vec::new();
    // Contig 0 ("X") pos 100: multi-allelic 'G' (7 reads), 'C' (4 reads), 'T' (4 reads), ref 'A' (3 reads)
    for (idx, alt) in (0..7)
        .map(|_| b'G')
        .chain((0..4).map(|_| b'C'))
        .chain((0..4).map(|_| b'T'))
        .chain((0..3).map(|_| b'A'))
        .enumerate()
    {
        recs.push(mk_read(
            &format!("x_{idx}"),
            0,
            80 + (idx % 5),
            100,
            alt,
            idx % 2 == 1,
        ));
    }
    // Contig 1 ("chrX") pos 120: SNV 'G' (6 reads) + ref 'A' (2 reads)
    for idx in 0..8usize {
        let alt = if idx < 6 { b'G' } else { b'A' };
        recs.push(mk_read(
            &format!("chrx_{idx}"),
            1,
            100 + (idx % 4),
            120,
            alt,
            idx % 2 == 1,
        ));
    }
    recs.sort_by_key(|r| {
        (
            r.reference_sequence_id().unwrap(),
            r.alignment_start().unwrap().get(),
        )
    });

    let bam_path = dir.path().join("mixed_aa.bam");
    {
        let rs_x = HeaderMap::<RefSeqMap>::builder()
            .set_length(ref_len.try_into().unwrap())
            .build()
            .unwrap();
        let rs_chrx = HeaderMap::<RefSeqMap>::builder()
            .set_length(ref_len.try_into().unwrap())
            .build()
            .unwrap();
        let hd = Header::builder()
            .add_reference_sequence("X", rs_x)
            .add_reference_sequence("chrX", rs_chrx)
            .build();
        let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
        let mut w = noodles::bam::io::Writer::from(bgzf);
        w.write_alignment_header(&hd).unwrap();
        let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();
        for rec in &recs {
            let vs = w.get_ref().virtual_position();
            w.write_alignment_record(&hd, rec).unwrap();
            let ve = w.get_ref().virtual_position();
            let rid = rec.reference_sequence_id().unwrap();
            let s = rec.alignment_start().unwrap();
            let e = Position::new(s.get() + 44).unwrap();
            indexer
                .add_record(Some((rid, s, e, true)), Chunk::new(vs, ve))
                .unwrap();
        }
        w.try_finish().unwrap();
        let mut bai_path = bam_path.clone();
        bai_path.set_extension("bam.bai");
        bai::io::Writer::new(std::fs::File::create(bai_path).unwrap())
            .write_index(&indexer.build(2))
            .unwrap();
    }

    let bed_path = dir.path().join("mixed_aa.bed");
    std::fs::write(&bed_path, "X\t49\t180\tGX\nchrX\t49\t180\tGCHRX\n")
        .expect("write mixed_aa.bed");

    let bed_cols = ["-c", "1", "-S", "2", "-E", "3", "-g", "4", "-z"];

    // 0. Baseline default CLI (no --vcf-all-alleles, --compat=vardictjava): 1 record on X, chrX dropped, no compat header
    let baseline = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&bam_path)
        .args(bed_cols)
        .args(["-N", "SMPL;A=1", "--threads=2"])
        .arg(&bed_path)
        .output()
        .expect("spawn baseline");
    assert!(
        baseline.status.success(),
        "baseline failed: {}",
        String::from_utf8_lossy(&baseline.stderr)
    );
    let base_text = String::from_utf8(baseline.stdout).expect("utf8");
    assert!(!base_text.contains("##VarDictRustCompat=off"));
    let base_vars: Vec<&str> = base_text
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect();
    assert_eq!(base_vars.len(), 1);
    assert!(base_vars[0].starts_with("X\t100\t.\tA\tG\t"));

    // 1. --vcf-all-alleles --compat=off --output out.vcf.gz --tbi
    let out_tbi_vcf = dir.path().join("out.vcf.gz");
    let out_tbi_idx = dir.path().join("out.vcf.gz.tbi");
    let tbi_run = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&bam_path)
        .args(bed_cols)
        .args([
            "-N",
            "SMPL;A=1",
            "--threads=2",
            "--vcf-all-alleles",
            "--compat=off",
            "--tbi",
        ])
        .arg("--output")
        .arg(&out_tbi_vcf)
        .arg(&bed_path)
        .output()
        .expect("spawn --vcf-all-alleles --compat=off --tbi");
    assert!(
        tbi_run.status.success(),
        "--tbi run failed: {}",
        String::from_utf8_lossy(&tbi_run.stderr)
    );
    assert!(tbi_run.stdout.is_empty());

    let mut dec_tbi = String::new();
    noodles::bgzf::io::Reader::new(std::fs::File::open(&out_tbi_vcf).expect("open out.vcf.gz"))
        .read_to_string(&mut dec_tbi)
        .expect("decompress out.vcf.gz");
    assert!(dec_tbi.contains("##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n"));
    let tbi_vars: Vec<&str> = dec_tbi
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect();
    assert_eq!(
        tbi_vars.len(),
        4,
        "expected 3 alleles on X:100 + 1 allele on chrX:120, got:\n{}",
        tbi_vars.join("\n")
    );
    let locus_alleles: Vec<(&str, &str, &str)> = tbi_vars
        .iter()
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c[0], c[1], c[4])
        })
        .collect();
    assert_eq!(
        locus_alleles,
        vec![
            ("X", "100", "G"),
            ("X", "100", "C"),
            ("X", "100", "T"),
            ("chrX", "120", "G"),
        ]
    );
    assert!(tbi_vars[0].contains("\tSAMPLE=SMPL%3BA%3D1;TYPE="));

    assert!(std::fs::metadata(&out_tbi_idx).expect("stat .tbi").len() > 0);
    let tbi = noodles::tabix::fs::read(&out_tbi_idx).expect("read out.vcf.gz.tbi");
    let tbi_hdr = tbi.header().expect("tabix header");
    assert_eq!(
        tbi_hdr.format(),
        noodles::csi::binning_index::index::header::Format::Vcf
    );
    let tbi_names: Vec<String> = tbi_hdr
        .reference_sequence_names()
        .iter()
        .map(|b| String::from_utf8_lossy(b.as_ref()).into_owned())
        .collect();
    assert_eq!(tbi_names, vec!["X".to_string(), "chrX".to_string()]);
    assert_eq!(
        tbi.reference_sequences()
            .iter()
            .filter(|rs| !rs.bins().is_empty())
            .count(),
        2,
        "both X and chrX must have indexed bins in .vcf.gz.tbi"
    );

    // 2. --all-alleles --compat off --output out_csi.vcf.gz --csi
    let out_csi_vcf = dir.path().join("out_csi.vcf.gz");
    let out_csi_idx = dir.path().join("out_csi.vcf.gz.csi");
    let csi_run = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&bam_path)
        .args(bed_cols)
        .args([
            "-N",
            "SMPL;A=1",
            "--threads=2",
            "--all-alleles",
            "--compat",
            "off",
            "--csi",
        ])
        .arg("--output")
        .arg(&out_csi_vcf)
        .arg(&bed_path)
        .output()
        .expect("spawn --all-alleles --compat off --csi");
    assert!(
        csi_run.status.success(),
        "--csi run failed: {}",
        String::from_utf8_lossy(&csi_run.stderr)
    );
    assert!(csi_run.stdout.is_empty());

    let mut dec_csi = String::new();
    noodles::bgzf::io::Reader::new(std::fs::File::open(&out_csi_vcf).expect("open out_csi.vcf.gz"))
        .read_to_string(&mut dec_csi)
        .expect("decompress out_csi.vcf.gz");
    assert_eq!(
        dec_csi, dec_tbi,
        "decompressed BGZF bytes from --all-alleles --csi must match --vcf-all-alleles --tbi"
    );

    assert!(std::fs::metadata(&out_csi_idx).expect("stat .csi").len() > 0);
    let csi = noodles::csi::io::Reader::new(
        std::fs::File::open(&out_csi_idx).expect("open out_csi.vcf.gz.csi"),
    )
    .read_index()
    .expect("read out_csi.vcf.gz.csi");
    let csi_hdr = csi.header().expect("csi VCF header");
    assert_eq!(
        csi_hdr.format(),
        noodles::csi::binning_index::index::header::Format::Vcf
    );
    let csi_names: Vec<String> = csi_hdr
        .reference_sequence_names()
        .iter()
        .map(|b| String::from_utf8_lossy(b.as_ref()).into_owned())
        .collect();
    assert_eq!(csi_names, vec!["X".to_string(), "chrX".to_string()]);
    assert_eq!(
        csi.reference_sequences()
            .iter()
            .filter(|rs| !rs.bins().is_empty())
            .count(),
        2,
        "both X and chrX must have indexed bins in .vcf.gz.csi"
    );

    // 3. UB-5 discordant-only symbolic SV (<DUP>, SPLITREAD=0;SPANPAIR=8):
    //    dropped by default CLI, emitted by `--compat=off`, and dropped again by `--compat=off --min-splitreads 1`
    let sv_ref_len = 700usize;
    let mut sv_seed = 0x5678_1234_9ABC_DEF0u64;
    let sv_bases = [b'A', b'C', b'G', b'T'];
    let sv_seq: Vec<u8> = (0..sv_ref_len)
        .map(|i| {
            sv_seed = sv_seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            if i % 5 == 0 {
                sv_bases[(i / 5) % 4]
            } else {
                sv_bases[((sv_seed >> 33) & 3) as usize]
            }
        })
        .collect();
    let sv_fa = dir.path().join("ub5_cli.fa");
    let sv_fai = dir.path().join("ub5_cli.fa.fai");
    let mut sv_fa_bytes = b">chr1\n".to_vec();
    sv_fa_bytes.extend_from_slice(&sv_seq);
    sv_fa_bytes.push(b'\n');
    std::fs::write(&sv_fa, &sv_fa_bytes).expect("write ub5_cli.fa");
    std::fs::write(
        &sv_fai,
        format!("chr1\t{sv_ref_len}\t6\t{sv_ref_len}\t{}\n", sv_ref_len + 1),
    )
    .expect("write ub5_cli.fa.fai");

    let sv_bam = dir.path().join("ub5_cli.bam");
    {
        let rs_c1 = HeaderMap::<RefSeqMap>::builder()
            .set_length(sv_ref_len.try_into().unwrap())
            .build()
            .unwrap();
        let hd = Header::builder()
            .add_reference_sequence("chr1", rs_c1)
            .build();
        let mut sv_recs = Vec::new();
        for i in 0..4usize {
            let s = 185 + i * 2;
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let cigar: Cigar = [Op::new(Kind::Match, 70)].into_iter().collect();
            sv_recs.push(
                RecordBuf::builder()
                    .set_name(format!("ub5_wt_{i}"))
                    .set_flags(flags)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(s).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar(cigar)
                    .set_sequence(sv_seq[s - 1..s - 1 + 70].to_vec().into())
                    .set_quality_scores(vec![40u8; 70].into())
                    .build(),
            );
        }
        for i in 0..8usize {
            let cigar: Cigar = [Op::new(Kind::Match, 50)].into_iter().collect();
            sv_recs.push(
                RecordBuf::builder()
                    .set_name(format!("ub5_disc_{i}"))
                    .set_flags(Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(450usize).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar(cigar)
                    .set_sequence(sv_seq[449..499].to_vec().into())
                    .set_quality_scores(vec![40u8; 50].into())
                    .set_mate_reference_sequence_id(0)
                    .set_mate_alignment_start(Position::try_from(200usize).unwrap())
                    .set_template_length(-250)
                    .build(),
            );
        }
        let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(&sv_bam).unwrap());
        let mut w = noodles::bam::io::Writer::from(bgzf);
        w.write_alignment_header(&hd).unwrap();
        let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();
        for rec in &sv_recs {
            let vs = w.get_ref().virtual_position();
            w.write_alignment_record(&hd, rec).unwrap();
            let ve = w.get_ref().virtual_position();
            let s = rec.alignment_start().unwrap();
            let span = rec.cigar().alignment_span().saturating_sub(1).max(1);
            let e = Position::new(s.get() + span).unwrap();
            indexer
                .add_record(Some((0, s, e, true)), Chunk::new(vs, ve))
                .unwrap();
        }
        w.try_finish().unwrap();
        let mut bai_path = sv_bam.clone();
        bai_path.set_extension("bam.bai");
        bai::io::Writer::new(std::fs::File::create(bai_path).unwrap())
            .write_index(&indexer.build(1))
            .unwrap();
    }

    let run_ub5_cli = |extra_args: &[&str]| -> Vec<String> {
        let out = base_cmd()
            .arg("-G")
            .arg(&sv_fa)
            .arg("-b")
            .arg(&sv_bam)
            .args([
                "-R",
                "chr1:150-550",
                "-N",
                "UB5_CLI",
                "-f",
                "0.01",
                "-L",
                "100",
            ])
            .args(extra_args)
            .output()
            .expect("spawn ub5 cli");
        assert!(
            out.status.success(),
            "ub5 cli {:?} failed: {}",
            extra_args,
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout)
            .expect("utf8")
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .map(str::to_string)
            .collect()
    };

    assert!(
        run_ub5_cli(&[]).is_empty(),
        "default CLI must drop discordant-only <DUP> (SPLITREAD=0;SPANPAIR=8)"
    );
    let ub5_compat_off_vars = run_ub5_cli(&["--compat=off"]);
    assert_eq!(
        ub5_compat_off_vars.len(),
        1,
        "expected --compat=off CLI to emit discordant-only <DUP>, got:\n{}",
        ub5_compat_off_vars.join("\n")
    );
    assert!(
        ub5_compat_off_vars[0].contains("\t<DUP>\t")
            && ub5_compat_off_vars[0].contains(";SVTYPE=DUP;")
            && ub5_compat_off_vars[0].contains(";SPLITREAD=0;SPANPAIR=8\t"),
        "expected <DUP> with SPLITREAD=0;SPANPAIR=8, got: {}",
        ub5_compat_off_vars[0]
    );
    assert!(
        run_ub5_cli(&["--compat=off", "--min-splitreads", "1"]).is_empty(),
        "--compat=off --min-splitreads 1 must honor explicit override and drop SPLITREAD=0 SV"
    );
}

#[test]
fn wave3_cli_fai_bounds_393_and_bed_apostrophe_172() {
    use noodles::core::Position;
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record_buf::{Cigar, RecordBuf};

    let dir = tempfile::tempdir().expect("tempdir");

    // 1. VarDict #172: 4-column BED with `3'_UTR` apostrophe in column 4 (both R-port and --fisher)
    let utr_bed = dir.path().join("utr172.bed");
    std::fs::write(&utr_bed, "chr1\t40\t260\tXXX_exon_11_3'_UTR\n").expect("write utr172.bed");
    for extra in [&[][..], &["--fisher"][..]] {
        let var_out = base_cmd()
            .args([
                "-G",
                "fixtures/micro/micro.ref.fa",
                "-b",
                "fixtures/micro/micro.bam",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "--emit-intermediate",
                "--threads=1",
            ])
            .args(extra)
            .arg(&utr_bed)
            .output()
            .expect("spawn utr172 --intermediate");
        assert!(
            var_out.status.success(),
            "utr172 --intermediate {:?} failed: {}",
            extra,
            String::from_utf8_lossy(&var_out.stderr)
        );
        let var_stdout = String::from_utf8_lossy(&var_out.stdout);
        assert!(
            var_stdout.contains("\tXXX_exon_11_3'_UTR\t"),
            "expected intact 3'_UTR gene column in .var stdout, got:\n{var_stdout}"
        );

        let vcf_out = base_cmd()
            .args([
                "-G",
                "fixtures/micro/micro.ref.fa",
                "-b",
                "fixtures/micro/micro.bam",
                "-c",
                "1",
                "-S",
                "2",
                "-E",
                "3",
                "-g",
                "4",
                "-z",
                "--threads=1",
            ])
            .args(extra)
            .arg(&utr_bed)
            .output()
            .expect("spawn utr172 vcf");
        assert!(
            vcf_out.status.success(),
            "utr172 vcf {:?} failed: {}",
            extra,
            String::from_utf8_lossy(&vcf_out.stderr)
        );
        let vcf_stdout = String::from_utf8_lossy(&vcf_out.stdout);
        assert!(
            vcf_stdout
                .lines()
                .any(|l| !l.starts_with('#') && !l.is_empty()),
            "expected variant calls for micro.bam with 3'_UTR BED, got:\n{vcf_stdout}"
        );
    }

    // 2. VarDictJava #393 (a): BED interval starting past `.fai` contig length (micro.ref.fa chr1 = 300 bp)
    let past_bed = dir.path().join("past_end_393.bed");
    std::fs::write(&past_bed, "chr1\t110000\t110100\tPAST_END\n").expect("write past_end_393.bed");
    let past_out = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "--threads=1",
        ])
        .arg(&past_bed)
        .output()
        .expect("spawn #393 past-end cli");
    assert!(
        !past_out.status.success(),
        "#393 BED coordinate past .fai contig end must exit non-zero"
    );
    let past_stderr = String::from_utf8_lossy(&past_out.stderr);
    assert!(
        past_stderr.contains("past end of contig") && !past_stderr.contains("panicked"),
        "expected clean 'past end of contig' error without panic, got:\n{past_stderr}"
    );

    // 3. VarDictJava #393 (b): BED interval referencing `chrZ` absent from `.fai`
    let chrz_bam = dir.path().join("chrz_393.bam");
    let cigar: Cigar = [Op::new(Kind::Match, 50)].into_iter().collect();
    let rec = RecordBuf::builder()
        .set_name("chrz_r1")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(60usize).expect("pos"))
        .set_cigar(cigar)
        .set_sequence(vec![b'A'; 50].into())
        .set_quality_scores(vec![38u8; 50].into())
        .build();
    write_indexed_bam(&chrz_bam, "chrZ", 500, &[rec]).expect("write chrz_393.bam");
    let chrz_bed = dir.path().join("chrz_393.bed");
    std::fs::write(&chrz_bed, "chrZ\t50\t200\tMISSING_CHR\n").expect("write chrz_393.bed");
    let chrz_out = base_cmd()
        .arg("-G")
        .arg("fixtures/micro/micro.ref.fa")
        .arg("-b")
        .arg(&chrz_bam)
        .args([
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-g",
            "4",
            "-z",
            "--threads=1",
        ])
        .arg(&chrz_bed)
        .output()
        .expect("spawn #393 missing-contig cli");
    assert!(
        !chrz_out.status.success(),
        "#393 BED contig absent from .fai must exit non-zero"
    );
    let chrz_stderr = String::from_utf8_lossy(&chrz_out.stderr);
    assert!(
        (chrz_stderr.contains("does not contain contig")
            || chrz_stderr.contains("not found in FASTA index"))
            && !chrz_stderr.contains("panicked"),
        "expected clean missing .fai contig error without panic, got:\n{chrz_stderr}"
    );
}

#[test]
fn wave4_vardictcpp_cli_aliases_and_paired_amplicon_cram_tbi_csi_stats_e2e() {
    use noodles::core::Position;
    use noodles::sam::alignment::io::Write as _;
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record_buf::{Cigar, RecordBuf};
    use std::io::Read as _;

    let dir = tempfile::tempdir().expect("tempdir");

    // 1. `vardictcpp v2..v4` CLI aliases (`--vcf`, `--vcfall`, `--noend`, `--vcfpass`;
    //    `MHH-Bioinformatics-Hematology/vardictcpp#4`) byte-equivalence & conflict guards
    let micro_fa = "fixtures/micro/micro.ref.fa";
    let micro_bam = "fixtures/micro/micro.bam";
    for (lhs, rhs) in [
        (vec!["--vcf"], vec!["-v"]),
        (vec!["-v", "--vcfall"], vec!["-v", "--vcf-all-alleles"]),
        (vec!["-v", "--noend"], vec!["-v", "--no-end"]),
        (vec!["-v", "--vcfpass"], vec!["-v", "--pass-only"]),
        (
            vec!["--vcf", "--vcfall", "--noend", "--vcfpass"],
            vec!["-v", "--vcf-all-alleles", "--no-end", "--pass-only"],
        ),
    ] {
        let out_l = base_cmd()
            .args([
                "-G",
                micro_fa,
                "-b",
                micro_bam,
                "-R",
                "chr1:40-260",
                "--threads=1",
            ])
            .args(&lhs)
            .output()
            .expect("spawn alias lhs");
        let out_r = base_cmd()
            .args([
                "-G",
                micro_fa,
                "-b",
                micro_bam,
                "-R",
                "chr1:40-260",
                "--threads=1",
            ])
            .args(&rhs)
            .output()
            .expect("spawn alias rhs");
        assert!(out_l.status.success() && out_r.status.success());
        assert_eq!(
            out_l.stdout, out_r.stdout,
            "CLI alias byte mismatch: {lhs:?} vs {rhs:?}"
        );
    }

    for conflicting_flag in ["--emit-intermediate", "-i"] {
        let bad = base_cmd()
            .args([
                "-G",
                micro_fa,
                "-b",
                micro_bam,
                "-R",
                "chr1:40-260",
                "--vcf",
                conflicting_flag,
            ])
            .output()
            .expect("spawn conflicting --vcf");
        assert!(
            !bad.status.success(),
            "--vcf combined with {conflicting_flag} must fail"
        );
        assert!(
            !String::from_utf8_lossy(&bad.stderr).contains("panicked"),
            "conflicting --vcf error must not panic"
        );
    }

    // 1b. CLI `-c 1 -S 2 -E 3 -z` `fixtures/micro/micro.bed` diff-confinement:
    //     `-E 3` keeps `omit_end_tag = true` on non-symbolic SNVs/indels under `--compat=off`
    //     (`chr1:101 T>A` differs solely in `Switch 48` `PSTD=1 -> PSTD=8.7` continuous sample SD,
    //     while `Switch 35` canonically 5' left-aligns `chr2:150 GCGG>G` to `chr2:149 AGCG>A`).
    let micro_bed = "fixtures/micro/micro.bed";
    let micro_bed_vj = base_cmd()
        .args([
            "-G",
            micro_fa,
            "-b",
            micro_bam,
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "--threads=1",
            micro_bed,
        ])
        .output()
        .expect("spawn micro.bed default");
    let micro_bed_off = base_cmd()
        .args([
            "-G",
            micro_fa,
            "-b",
            micro_bam,
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "-z",
            "--threads=1",
            "--compat=off",
            micro_bed,
        ])
        .output()
        .expect("spawn micro.bed --compat=off");
    assert!(micro_bed_vj.status.success() && micro_bed_off.status.success());
    let micro_bed_vj_str = String::from_utf8(micro_bed_vj.stdout).expect("utf8");
    let micro_bed_off_str = String::from_utf8(micro_bed_off.stdout).expect("utf8");
    let micro_vj_data: Vec<&str> = micro_bed_vj_str
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect();
    let micro_off_data: Vec<&str> = micro_bed_off_str
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect();
    assert_eq!(micro_vj_data.len(), 2);
    assert_eq!(micro_off_data.len(), 2);
    assert!(
        micro_off_data.iter().all(|l| !l.contains(";END=")),
        "-E 3 must omit ;END= on non-symbolic variants under --compat=off: {micro_off_data:?}"
    );
    assert!(
        micro_vj_data[0].contains(";PSTD=1;") && micro_off_data[0].contains(";PSTD=8.7;"),
        "Switch 48 must upgrade binary PSTD=1 to continuous sample SD PSTD=8.7 under --compat=off: vj={}, off={}",
        micro_vj_data[0],
        micro_off_data[0]
    );
    assert_eq!(
        micro_vj_data[0].replacen(";PSTD=1;", ";PSTD=8.7;", 1),
        micro_off_data[0],
        "-c 1 -S 2 -E 3 -z micro.bed chr1:101 T>A must produce 0 non-PSTD diffs under --compat=off"
    );
    assert!(
        micro_vj_data[1].starts_with("chr2\t150\t.\tGCGG\tG\t")
            && micro_off_data[1].starts_with("chr2\t149\t.\tAGCG\tA\t"),
        "micro.bed chr2 deletion must stay 150 GCGG>G in default parity and left-align to 149 AGCG>A under --compat=off: vj={}, off={}",
        micro_vj_data[1],
        micro_off_data[1]
    );

    // 2. Paired somatic amplicon on `.cram` (`tumor_amp.cram|normal_amp.cram`) with
    //    8-column QIAseq SPE BED (`col8 == col3`), `-a 10:0.95 -sp`, `--compat=off`,
    //    `--output .vcf.gz --tbi` & `--csi`, `--vcfall`, `--fisher`, and `--stats-json`
    //    (`AstraZeneca-NGS/VarDictJava#378`, `AstraZeneca-NGS/VarDictJava#303`,
    //    `palakpsheth/VarDictRust#95`).
    let ref_len = 500usize;
    let bases = [b'A', b'C', b'G', b'T'];
    let mut seed = 0x9537_8303_2026_1125u64;
    let mut ref_seq: Vec<u8> = (0..ref_len)
        .map(|i| {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let mut b = bases[((seed >> 33) & 3) as usize];
            if i % 5 == 0 {
                b = bases[(i / 5) % 4];
            }
            b
        })
        .collect();
    ref_seq[139] = b'A'; // chr1:140 A>G StrongSomatic
    ref_seq[159] = b'C'; // chr1:160 C>T Germline

    let fa_path = dir.path().join("paired_amp_cram.fa");
    let fai_path = dir.path().join("paired_amp_cram.fa.fai");
    {
        let mut fa_bytes = b">chr1\n".to_vec();
        fa_bytes.extend_from_slice(&ref_seq);
        fa_bytes.push(b'\n');
        std::fs::write(&fa_path, &fa_bytes).expect("write fa");
        std::fs::write(
            &fai_path,
            format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
        )
        .expect("write fai");
    }

    let mk_rec = |name: &str, pos_1b: usize, seq: Vec<u8>| -> RecordBuf {
        let len = seq.len();
        let cigar: Cigar = [Op::new(Kind::Match, len)].into_iter().collect();
        RecordBuf::builder()
            .set_name(name)
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(pos_1b).expect("pos"))
            .set_mapping_quality(noodles::sam::alignment::record::MappingQuality::new(60).unwrap())
            .set_cigar(cigar)
            .set_sequence(seq.into())
            .set_quality_scores(vec![38u8; len].into())
            .build()
    };

    let mut t_recs = Vec::new();
    let mut n_recs = Vec::new();
    for idx in 0..16usize {
        // 5'-primed SPE reads starting at 110 (AMP1: [110, 190], insert [130, 190]) and
        // 115 (AMP2: [115, 195], insert [135, 195]), length 115 (sheared past 190/195).
        let mut s1_t = ref_seq[109..109 + 115].to_vec();
        let mut s1_n = s1_t.clone();
        if idx < 8 {
            s1_t[140 - 110] = b'G';
        }
        if idx < 9 {
            s1_t[160 - 110] = b'T';
            s1_n[160 - 110] = b'T';
        }
        t_recs.push(mk_rec(&format!("t1_{idx}"), 110, s1_t));
        n_recs.push(mk_rec(&format!("n1_{idx}"), 110, s1_n));

        let mut s2_t = ref_seq[114..114 + 115].to_vec();
        let mut s2_n = s2_t.clone();
        if idx < 8 {
            s2_t[140 - 115] = b'G';
        }
        if idx < 9 {
            s2_t[160 - 115] = b'T';
            s2_n[160 - 115] = b'T';
        }
        t_recs.push(mk_rec(&format!("t2_{idx}"), 115, s2_t));
        n_recs.push(mk_rec(&format!("n2_{idx}"), 115, s2_n));
    }

    let t_bam = dir.path().join("tumor_spe.bam");
    let n_bam = dir.path().join("normal_spe.bam");
    t_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
    n_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
    write_indexed_bam(&t_bam, "chr1", ref_len, &t_recs).expect("write t_bam");
    write_indexed_bam(&n_bam, "chr1", ref_len, &n_recs).expect("write n_bam");

    let encode_cram = |bam_p: &Path, cram_p: &Path| {
        let fai = noodles::fasta::fai::fs::read(&fai_path).expect("read fai");
        let fasta_reader = noodles::fasta::io::IndexedReader::new(
            std::io::BufReader::new(std::fs::File::open(&fa_path).expect("open fa")),
            fai,
        );
        let repo = noodles::fasta::Repository::new(
            noodles::fasta::repository::adapters::IndexedReader::new(fasta_reader),
        );
        let mut bam_rdr = noodles::bam::io::reader::Builder
            .build_from_path(bam_p)
            .expect("open bam");
        let bam_hdr = bam_rdr.read_header().expect("read bam hdr");
        let mut cram_w = noodles::cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repo)
            .build_from_path(cram_p)
            .expect("create cram");
        cram_w
            .write_alignment_header(&bam_hdr)
            .expect("write cram hdr");
        for rec in bam_rdr.record_bufs(&bam_hdr) {
            let rec = rec.expect("bam rec");
            cram_w
                .write_alignment_record(&bam_hdr, &rec)
                .expect("write cram rec");
        }
        cram_w.try_finish(&bam_hdr).expect("finish cram");

        let mut rdr =
            noodles::cram::io::Reader::new(std::fs::File::open(cram_p).expect("open cram"));
        let _ = rdr.read_header().expect("read cram hdr");
        let container_pos = rdr.position().expect("cram pos");
        let mut container = noodles::cram::io::reader::Container::default();
        let container_len = rdr.read_container(&mut container).expect("read container");
        assert!(container_len > 0);
        let landmark = container.header().landmarks()[0] as u64;
        let slice_len = (container_len - container.header().landmarks()[0]) as u64;
        let crai = vec![noodles::cram::crai::Record::new(
            Some(0),
            Position::try_from(1usize).ok(),
            ref_len,
            container_pos,
            landmark,
            slice_len,
        )];
        noodles::cram::crai::fs::write(cram_p.with_extension("cram.crai"), &crai)
            .expect("write crai");
    };

    let t_cram = dir.path().join("tumor_spe.cram");
    let n_cram = dir.path().join("normal_spe.cram");
    encode_cram(&t_bam, &t_cram);
    encode_cram(&n_bam, &n_cram);

    let amp_bed = dir.path().join("spe_cram.amp8.bed");
    std::fs::write(
        &amp_bed,
        "chr1\t109\t190\tSPE_C1\t0\t+\t129\t190\nchr1\t114\t195\tSPE_C2\t0\t+\t134\t195\n",
    )
    .expect("write spe_cram.amp8.bed");

    let cram_pair = format!("{}|{}", t_cram.display(), n_cram.display());
    let out_tbi_gz = dir.path().join("paired_amp_tbi.vcf.gz");
    let out_tbi_stats = dir.path().join("paired_amp_stats.json");
    let tbi_run = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&cram_pair)
        .args([
            "-N",
            "TUMOR_CRAM|NORMAL_CRAM",
            "-a",
            "10:0.95",
            "-sp",
            "-f",
            "0.050",
            "--compat=off",
            "--vcfall",
            "--fisher",
            "--threads=1",
            "--tbi",
        ])
        .arg("--output")
        .arg(&out_tbi_gz)
        .arg("--stats-json")
        .arg(&out_tbi_stats)
        .arg(&amp_bed)
        .output()
        .expect("spawn paired cram amplicon --tbi");
    assert!(
        tbi_run.status.success(),
        "paired cram amplicon --tbi failed: {}",
        String::from_utf8_lossy(&tbi_run.stderr)
    );
    assert!(tbi_run.stdout.is_empty());

    let out_csi_gz = dir.path().join("paired_amp_csi.vcf.gz");
    let csi_run = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&cram_pair)
        .args([
            "-N",
            "TUMOR_CRAM|NORMAL_CRAM",
            "-a",
            "10:0.95",
            "--amplicon-single-primer",
            "-f",
            "0.050",
            "--compat=off",
            "--vcfall",
            "--fisher",
            "--threads=1",
            "--csi",
        ])
        .arg("--output")
        .arg(&out_csi_gz)
        .arg(&amp_bed)
        .output()
        .expect("spawn paired cram amplicon --csi");
    assert!(
        csi_run.status.success(),
        "paired cram amplicon --csi failed: {}",
        String::from_utf8_lossy(&csi_run.stderr)
    );

    let mut dec_tbi = String::new();
    noodles::bgzf::io::Reader::new(std::fs::File::open(&out_tbi_gz).expect("open tbi vcf.gz"))
        .read_to_string(&mut dec_tbi)
        .expect("decompress tbi vcf.gz");
    let mut dec_csi = String::new();
    noodles::bgzf::io::Reader::new(std::fs::File::open(&out_csi_gz).expect("open csi vcf.gz"))
        .read_to_string(&mut dec_csi)
        .expect("decompress csi vcf.gz");
    assert_eq!(
        dec_tbi, dec_csi,
        "paired amplicon CRAM --tbi vs --csi VCF bytes diverged"
    );
    assert!(
        dec_tbi.contains("##VarDictRustCompat=off\n")
            && dec_tbi.contains("##FILTER=<ID=f0.050,Description=\"Allele frequency < 0.050\">\n")
            && dec_tbi.contains("##INFO=<ID=GDAMP,")
            && dec_tbi.contains("##FILTER=<ID=AMPBIAS,")
    );
    let data_lines: Vec<&str> = dec_tbi
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .collect();
    assert_eq!(
        data_lines.len(),
        2,
        "expected 2 paired amplicon CRAM rows, got:\n{dec_tbi}"
    );
    assert!(
        data_lines[0].starts_with("chr1\t140\t.\tA\tG\t")
            && data_lines[0].contains("\tPASS\tSTATUS=StrongSomatic;")
            && data_lines[0].contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=0\t")
    );
    assert!(
        data_lines[1].starts_with("chr1\t160\t.\tC\tT\t")
            && data_lines[1].contains("\tPASS\tSTATUS=Germline;")
            && data_lines[1].contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=0\t")
    );

    let tbi_idx = noodles::tabix::fs::read(dir.path().join("paired_amp_tbi.vcf.gz.tbi"))
        .expect("read paired_amp_tbi.vcf.gz.tbi");
    assert_eq!(
        tbi_idx
            .reference_sequences()
            .iter()
            .filter(|rs| !rs.bins().is_empty())
            .count(),
        1
    );
    let csi_idx = noodles::csi::io::Reader::new(
        std::fs::File::open(dir.path().join("paired_amp_csi.vcf.gz.csi"))
            .expect("open paired_amp_csi.vcf.gz.csi"),
    )
    .read_index()
    .expect("read paired_amp_csi.vcf.gz.csi");
    assert_eq!(
        csi_idx
            .reference_sequences()
            .iter()
            .filter(|rs| !rs.bins().is_empty())
            .count(),
        1
    );

    let stats_text = std::fs::read_to_string(&out_tbi_stats).expect("read stats.json");
    assert!(
        stats_text.contains("\"regions_count\": 2")
            && stats_text.contains("\"tiles_count\": 1")
            && stats_text.contains("\"exceptions_caught\": 0"),
        "expected regions_count=2, tiles_count=1, exceptions_caught=0 in stats.json, got:\n{stats_text}"
    );
}

fn tabix_cmd() -> Command {
    let mut candidates: Vec<PathBuf> = Vec::new();
    let scratch_bin = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scratch/g4-tools/bin");
    if scratch_bin.is_dir() {
        candidates.push(scratch_bin);
    }
    if let Some(conda_prefix) = std::env::var_os("CONDA_PREFIX") {
        let p = PathBuf::from(conda_prefix).join("bin");
        if p.is_dir() {
            candidates.push(p);
        }
    }
    if let Some(home) = std::env::var_os("HOME") {
        let home_dir = PathBuf::from(home);
        for rel in [
            "miniconda3/envs/vardict-oracle/bin",
            "miniforge3/envs/vardict-oracle/bin",
            "miniconda3/bin",
        ] {
            let p = home_dir.join(rel);
            if p.is_dir() {
                candidates.push(p);
            }
        }
    }
    if let Some(existing) = std::env::var_os("PATH") {
        candidates.extend(std::env::split_paths(&existing));
    }
    let mut cmd = Command::new("tabix");
    if let Ok(joined) = std::env::join_paths(candidates) {
        cmd.env("PATH", joined);
    }
    cmd
}

fn run_optional_tabix(args: &[&std::ffi::OsStr]) -> Option<std::process::Output> {
    match tabix_cmd().args(args).output() {
        Ok(out) => {
            assert!(
                out.status.success(),
                "tabix {:?} failed: {}",
                args,
                String::from_utf8_lossy(&out.stderr)
            );
            Some(out)
        }
        Err(e)
            if e.kind() == std::io::ErrorKind::NotFound
                && std::env::var_os("VARDICTRUST_REQUIRE_TABIX").is_none() =>
        {
            None
        }
        Err(e) => panic!("failed to execute tabix {:?}: {e}", args),
    }
}

fn query_csi_overlapping_lines(
    vcf_gz: &Path,
    csi_path: &Path,
    contig: &str,
    q_start: usize,
    q_end: usize,
) -> Vec<String> {
    use noodles::csi::BinningIndex as _;
    use std::io::BufRead as _;

    let index = noodles::csi::fs::read(csi_path).expect("read .csi via noodles::csi::fs::read");
    assert_eq!(index.min_shift(), 14, "CSI min_shift must be 14");
    assert_eq!(index.depth(), 6, "CSI depth must be 6");
    let hdr = index.header().expect("CSI VCF header must be present");
    assert_eq!(
        hdr.format(),
        noodles::csi::binning_index::index::header::Format::Vcf
    );
    let ref_id = hdr
        .reference_sequence_names()
        .get_index_of(contig.as_bytes())
        .expect("contig present in CSI header");
    let s = noodles::core::Position::new(q_start).expect("valid query start");
    let e = noodles::core::Position::new(q_end).expect("valid query end");
    let chunks = index
        .query(ref_id, (s..=e).into())
        .expect("query CSI chunks");
    let mut reader =
        noodles::bgzf::io::Reader::new(std::fs::File::open(vcf_gz).expect("open .vcf.gz"));
    let mut hits = Vec::new();
    for ch in chunks {
        reader.seek(ch.start()).expect("seek BGZF to chunk start");
        while reader.virtual_position() < ch.end() {
            let mut raw = String::new();
            if reader.read_line(&mut raw).expect("read BGZF line") == 0 {
                break;
            }
            let line = raw.trim_end_matches(['\r', '\n']);
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.first().copied() != Some(contig) {
                continue;
            }
            let rec_start: usize = cols[1].parse().expect("parse VCF POS");
            let info_end = cols.get(7).and_then(|info| {
                info.split(';')
                    .find_map(|kv| kv.strip_prefix("END=")?.parse::<usize>().ok())
            });
            let rec_end = info_end.unwrap_or_else(|| rec_start + cols[3].len().saturating_sub(1));
            if rec_start <= q_end && rec_end >= q_start {
                hits.push(line.to_string());
            }
        }
    }
    hits
}

#[test]
fn csi_spanning_sv_returned_across_leaf_bins() {
    use noodles::core::Position;
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record_buf::{Cigar, RecordBuf};

    // Regression for `clintval/vartovcf#161` / CSIv1 linear `loffset` propagation:
    // A 5,000 bp <DEL> spanning chr1:130001..135000 crosses the 131,072 bp level-5 CSI
    // boundary (landing in level-4 bin 585), while an SNV at chr1:133020 lands in leaf
    // bin 37457 (whose direct level-5 parent 4682 is empty). Live `tabix` queries inside
    // leaf bin 37457 MUST return BOTH the spanning <DEL> and the SNV.
    let dir = tempfile::tempdir().expect("tempdir");
    let ref_len = 150_000usize;
    let bases = [b'A', b'C', b'G', b'T'];
    let mut seed = 0x0161_2026_1125_3a01u64;
    let ref_seq: Vec<u8> = (0..ref_len)
        .map(|i| {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            bases[(((seed >> 33) as usize) ^ (i / 11)) & 3]
        })
        .collect();
    let fa_path = dir.path().join("csi_span.fa");
    let fai_path = dir.path().join("csi_span.fa.fai");
    {
        let mut fa_bytes = b">chr1\n".to_vec();
        fa_bytes.extend_from_slice(&ref_seq);
        fa_bytes.push(b'\n');
        std::fs::write(&fa_path, &fa_bytes).expect("write csi_span.fa");
        std::fs::write(
            &fai_path,
            format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
        )
        .expect("write csi_span.fa.fai");
    }

    let mut recs = Vec::new();
    let del_cigar: Cigar = [
        Op::new(Kind::Match, 50),
        Op::new(Kind::Deletion, 5000),
        Op::new(Kind::Match, 50),
    ]
    .into_iter()
    .collect();
    for i in 0..8usize {
        let mut del_seq = Vec::with_capacity(100);
        del_seq.extend_from_slice(&ref_seq[129_950..130_000]);
        del_seq.extend_from_slice(&ref_seq[135_000..135_050]);
        let flags = if i % 2 == 1 {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        recs.push(
            RecordBuf::builder()
                .set_name(format!("del_{i}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(129_951usize).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(del_cigar.clone())
                .set_sequence(del_seq.into())
                .set_quality_scores(vec![40u8; 100].into())
                .build(),
        );
    }
    let m100_cigar: Cigar = [Op::new(Kind::Match, 100)].into_iter().collect();
    for i in 0..8usize {
        let flags = if i % 2 == 1 {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        recs.push(
            RecordBuf::builder()
                .set_name(format!("wt_del_{i}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(129_960usize).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(m100_cigar.clone())
                .set_sequence(ref_seq[129_959..130_059].to_vec().into())
                .set_quality_scores(vec![40u8; 100].into())
                .build(),
        );
    }
    let m50_cigar: Cigar = [Op::new(Kind::Match, 50)].into_iter().collect();
    let snv_alt = match ref_seq[133_019] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    for i in 0..8usize {
        let mut seq = ref_seq[132_999..133_049].to_vec();
        if i < 5 {
            seq[20] = snv_alt; // pos = 133_000 + 20 = 133_020
        }
        let flags = if i % 2 == 1 {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        recs.push(
            RecordBuf::builder()
                .set_name(format!("snv_{i}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(133_000usize).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(m50_cigar.clone())
                .set_sequence(seq.into())
                .set_quality_scores(vec![40u8; 50].into())
                .build(),
        );
    }
    recs.sort_by_key(|r| r.alignment_start().unwrap().get());
    let bam_path = dir.path().join("csi_span.bam");
    write_indexed_bam(&bam_path, "chr1", ref_len, &recs).expect("write csi_span.bam");

    let out_vcf_gz = dir.path().join("csi_span.vcf.gz");
    let run = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&bam_path)
        .args([
            "-R",
            "chr1:129940-135070",
            "--min-splitreads",
            "0",
            "--compat=off",
            "--threads=1",
            "--csi",
        ])
        .arg("--output")
        .arg(&out_vcf_gz)
        .output()
        .expect("spawn vardictrust --csi spanning SV");
    assert!(
        run.status.success(),
        "vardictrust --csi spanning SV failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );

    let out_csi = dir.path().join("csi_span.vcf.gz.csi");
    let csi_hits = query_csi_overlapping_lines(&out_vcf_gz, &out_csi, "chr1", 133_000, 133_100);
    assert!(
        csi_hits
            .iter()
            .any(|l| l.contains("\t<DEL>\t") && l.contains("END=135000")),
        "in-process noodles::csi query in leaf bin 37457 MUST return spanning <DEL>, got:\n{}",
        csi_hits.join("\n")
    );
    assert!(
        csi_hits.iter().any(|l| l.starts_with("chr1\t133020\t")),
        "in-process noodles::csi query in leaf bin 37457 MUST return SNV at 133020, got:\n{}",
        csi_hits.join("\n")
    );

    if let Some(tabix_leaf) = run_optional_tabix(&[
        out_vcf_gz.as_os_str(),
        std::ffi::OsStr::new("chr1:133000-133100"),
    ]) {
        let leaf_stdout = String::from_utf8(tabix_leaf.stdout).expect("utf8 tabix stdout");
        let leaf_lines: Vec<&str> = leaf_stdout.lines().collect();
        assert!(
            leaf_lines
                .iter()
                .any(|l| l.contains("\t<DEL>\t") && l.contains("END=135000")),
            "live tabix query in leaf bin 37457 MUST return spanning <DEL>, got:\n{leaf_stdout}"
        );
        assert!(
            leaf_lines.iter().any(|l| l.starts_with("chr1\t133020\t")),
            "live tabix query in leaf bin 37457 MUST return SNV at 133020, got:\n{leaf_stdout}"
        );
    }
}

#[test]
fn csi_empty_header_only_vcf_gz() {
    use noodles::csi::BinningIndex as _;

    let dir = tempfile::tempdir().expect("tempdir");
    let empty_vcf = dir.path().join("empty_only.vcf.gz");
    let empty_csi = dir.path().join("empty_only.vcf.gz.csi");
    let run = base_cmd()
        .args([
            "-G",
            "fixtures/micro/micro.ref.fa",
            "-b",
            "fixtures/micro/micro.bam",
            "-R",
            "chr1:1-10",
            "-f",
            "0.99",
            "--threads=1",
            "--csi",
        ])
        .arg("--output")
        .arg(&empty_vcf)
        .output()
        .expect("spawn header-only --csi");
    assert!(
        run.status.success(),
        "header-only --csi failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );
    let parsed = noodles::csi::fs::read(&empty_csi).expect("read .csi via noodles::csi::fs::read");
    assert_eq!(parsed.min_shift(), 14);
    assert_eq!(parsed.depth(), 6);
    let hdr = parsed.header().expect("header-only .csi VCF header");
    assert_eq!(
        hdr.format(),
        noodles::csi::binning_index::index::header::Format::Vcf
    );
    assert!(hdr.reference_sequence_names().is_empty());
    assert!(parsed.reference_sequences().is_empty());

    if let Some(list_out) = run_optional_tabix(&[std::ffi::OsStr::new("-l"), empty_vcf.as_os_str()])
    {
        assert!(list_out.stdout.is_empty());
    }
    if let Some(query_out) =
        run_optional_tabix(&[empty_vcf.as_os_str(), std::ffi::OsStr::new("chr1:1-100")])
    {
        assert!(query_out.stdout.is_empty());
    }
}

#[test]
fn csi_above_512mbp_spanning_sv() {
    use noodles::core::Position;
    use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::LinearIndex};
    use noodles::csi::binning_index::Indexer;
    use noodles::sam::{
        alignment::{
            io::Write as _,
            record::{
                cigar::{op::Kind, Op},
                Flags,
            },
            record_buf::{Cigar, RecordBuf},
        },
        header::record::value::{map::ReferenceSequence as RefSeqMap, Map as HeaderMap},
        Header,
    };

    // Spanning <DEL> above 512 Mbp (536,870,912 bp) crossing 600,047,616 (4578 * 131,072):
    // <DEL> spans 600,046,000..600,051,000 (level-4 bin 1157) and SNV sits at 600,049,020
    // (leaf bin 74073 under empty level-5 bin 9259) (`clintval/vartovcf#161`).
    let dir = tempfile::tempdir().expect("tempdir");
    let large_fa = dir.path().join("csi_600m_sv.fa");
    let large_fai = dir.path().join("csi_600m_sv.fa.fai");
    let win_start_1b: usize = 600_040_001;
    let bases = [b'A', b'C', b'G', b'T'];
    let mut seed = 0x0600_0512_2026_3a02u64;
    let win_seq: Vec<u8> = (0..20_000usize)
        .map(|i| {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            bases[(((seed >> 33) as usize) ^ (i / 13)) & 3]
        })
        .collect();
    {
        use std::io::{Seek as _, SeekFrom, Write as _};
        let mut f = std::fs::File::create(&large_fa).expect("create sparse csi_600m_sv.fa");
        f.write_all(b">chr_large\n").expect("write fasta header");
        f.seek(SeekFrom::Start(11 + (win_start_1b as u64 - 1)))
            .expect("seek to 600M window");
        f.write_all(&win_seq).expect("write 600M window bases");
        f.seek(SeekFrom::Start(11 + 700_000_000))
            .expect("seek to 700M contig end");
        f.write_all(b"\n").expect("write trailing newline");
    }
    std::fs::write(
        &large_fai,
        "chr_large\t700000000\t11\t700000000\t700000001\n",
    )
    .expect("write csi_600m_sv.fa.fai");

    let large_bam = dir.path().join("csi_600m_sv.bam");
    {
        let rs = HeaderMap::<RefSeqMap>::builder()
            .set_length(std::num::NonZeroUsize::new(700_000_000).unwrap())
            .build()
            .expect("700M contig header");
        let hd = Header::builder()
            .add_reference_sequence("chr_large", rs)
            .build();
        let bgzf = noodles::bgzf::io::Writer::new(
            std::fs::File::create(&large_bam).expect("create csi_600m_sv.bam"),
        );
        let mut w = noodles::bam::io::Writer::from(bgzf);
        w.write_alignment_header(&hd).expect("write bam header");
        let mut bam_lin = Indexer::<LinearIndex>::new(14, 6).expect("valid BAM CSI params");

        let mut recs: Vec<RecordBuf> = Vec::new();
        let del_cigar: Cigar = [
            Op::new(Kind::Match, 50),
            Op::new(Kind::Deletion, 5000),
            Op::new(Kind::Match, 50),
        ]
        .into_iter()
        .collect();
        let del_s_off = 600_045_951 - win_start_1b;
        let del_e_off = 600_051_001 - win_start_1b;
        for i in 0..8usize {
            let mut del_seq = Vec::with_capacity(100);
            del_seq.extend_from_slice(&win_seq[del_s_off..del_s_off + 50]);
            del_seq.extend_from_slice(&win_seq[del_e_off..del_e_off + 50]);
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs.push(
                RecordBuf::builder()
                    .set_name(format!("ldel_{i}"))
                    .set_flags(flags)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::new(600_045_951).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                    )
                    .set_cigar(del_cigar.clone())
                    .set_sequence(del_seq.into())
                    .set_quality_scores(vec![40u8; 100].into())
                    .build(),
            );
        }
        let m100_cigar: Cigar = [Op::new(Kind::Match, 100)].into_iter().collect();
        let wt_off = 600_045_960 - win_start_1b;
        for i in 0..8usize {
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs.push(
                RecordBuf::builder()
                    .set_name(format!("lwt_{i}"))
                    .set_flags(flags)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::new(600_045_960).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                    )
                    .set_cigar(m100_cigar.clone())
                    .set_sequence(win_seq[wt_off..wt_off + 100].to_vec().into())
                    .set_quality_scores(vec![40u8; 100].into())
                    .build(),
            );
        }
        let m50_cigar: Cigar = [Op::new(Kind::Match, 50)].into_iter().collect();
        let snv_off = 600_049_000 - win_start_1b;
        let snv_alt = match win_seq[snv_off + 20] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        for i in 0..8usize {
            let mut seq = win_seq[snv_off..snv_off + 50].to_vec();
            if i < 5 {
                seq[20] = snv_alt; // pos = 600_049_020
            }
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            recs.push(
                RecordBuf::builder()
                    .set_name(format!("lsnv_{i}"))
                    .set_flags(flags)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::new(600_049_000).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                    )
                    .set_cigar(m50_cigar.clone())
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![40u8; 50].into())
                    .build(),
            );
        }
        recs.sort_by_key(|r| r.alignment_start().unwrap().get());
        for rec in &recs {
            let start_vp = w.get_ref().virtual_position();
            w.write_alignment_record(&hd, rec)
                .expect("write 600M sv bam record");
            let end_vp = w.get_ref().virtual_position();
            let s = rec.alignment_start().unwrap();
            let e =
                Position::new(s.get() + rec.cigar().alignment_span().saturating_sub(1)).unwrap();
            bam_lin
                .add_record(Some((0, s, e, true)), Chunk::new(start_vp, end_vp))
                .expect("index 600M sv bam record");
        }
        w.try_finish().expect("finish csi_600m_sv.bam");

        let built_lin = bam_lin.build(1);
        let first_leaf = ((1usize << 18) - 1) / 7;
        let csi_rs = built_lin
            .reference_sequences()
            .iter()
            .map(|rs| {
                let windows = rs.index();
                let binned =
                    noodles::csi::binning_index::index::reference_sequence::index::BinnedIndex::from_iter(
                        rs.bins().keys().map(|&bin_id| {
                            let mut b = bin_id;
                            while b < first_leaf {
                                b = b * 8 + 1;
                            }
                            let loff = windows.get(b - first_leaf).copied().unwrap_or_default();
                            (bin_id, loff)
                        }),
                    );
                noodles::csi::binning_index::index::ReferenceSequence::new(
                    rs.bins().clone(),
                    binned,
                    noodles::csi::binning_index::ReferenceSequence::metadata(rs).cloned(),
                )
            })
            .collect();
        let bam_csi_idx = noodles::csi::Index::builder()
            .set_min_shift(14)
            .set_depth(6)
            .set_reference_sequences(csi_rs)
            .set_unplaced_unmapped_record_count(0)
            .build();
        let bam_csi_path = dir.path().join("csi_600m_sv.bam.csi");
        let mut csi_w = noodles::csi::io::Writer::new(
            std::fs::File::create(&bam_csi_path).expect("create csi_600m_sv.bam.csi"),
        );
        csi_w
            .write_index(&bam_csi_idx)
            .expect("write csi_600m_sv.bam.csi");
        csi_w.into_inner().finish().expect("finish bam.csi");
    }

    let out_vcf_gz = dir.path().join("csi_600m_sv.vcf.gz");
    let out_csi = dir.path().join("csi_600m_sv.vcf.gz.csi");
    let run = base_cmd()
        .arg("-G")
        .arg(&large_fa)
        .arg("-b")
        .arg(&large_bam)
        .args([
            "-R",
            "chr_large:600045940-600051070",
            "--min-splitreads",
            "0",
            "--compat=off",
            "--threads=1",
            "--csi",
        ])
        .arg("--output")
        .arg(&out_vcf_gz)
        .output()
        .expect("spawn vardictrust --csi >512M spanning SV");
    assert!(
        run.status.success(),
        "vardictrust --csi >512M spanning SV failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );
    let csi_hits =
        query_csi_overlapping_lines(&out_vcf_gz, &out_csi, "chr_large", 600_049_000, 600_049_100);
    assert!(
        csi_hits
            .iter()
            .any(|l| l.contains("\t<DEL>\t") && l.contains("END=600051000")),
        "in-process noodles::csi >512M query MUST return spanning <DEL> (600046000..600051000), got:\n{}",
        csi_hits.join("\n")
    );
    assert!(
        csi_hits
            .iter()
            .any(|l| l.starts_with("chr_large\t600049020\t")),
        "in-process noodles::csi >512M query MUST return SNV at 600049020, got:\n{}",
        csi_hits.join("\n")
    );

    if let Some(tabix_out) = run_optional_tabix(&[
        out_vcf_gz.as_os_str(),
        std::ffi::OsStr::new("chr_large:600049000-600049100"),
    ]) {
        let stdout_str = String::from_utf8(tabix_out.stdout).expect("utf8 tabix stdout");
        let lines: Vec<&str> = stdout_str.lines().collect();
        assert!(
            lines
                .iter()
                .any(|l| l.contains("\t<DEL>\t") && l.contains("END=600051000")),
            "live tabix >512M query MUST return spanning <DEL> (600046000..600051000), got:\n{stdout_str}"
        );
        assert!(
            lines
                .iter()
                .any(|l| l.starts_with("chr_large\t600049020\t")),
            "live tabix >512M query MUST return SNV at 600049020, got:\n{stdout_str}"
        );
    }
}

#[test]
fn index_rejects_unsorted_pos_split_contigs_and_bad_end() {
    use noodles::bam::bai;
    use noodles::core::Position;
    use noodles::csi::binning_index::index::reference_sequence::{bin::Chunk, index::LinearIndex};
    use noodles::csi::binning_index::Indexer;
    use noodles::sam::{
        alignment::{
            io::Write as _,
            record::{
                cigar::{op::Kind, Op},
                Flags, MappingQuality,
            },
            record_buf::{Cigar, RecordBuf},
        },
        header::record::value::{map::ReferenceSequence as RefSeqMap, Map as HeaderMap},
        Header,
    };

    let dir = tempfile::tempdir().expect("tempdir");
    let contig_len = 320usize;
    let bases = [b'A', b'C', b'G', b'T'];
    let mut seed = 0x3a00_0292_2026_1125u64;
    let mut make_seq = |salt: usize| -> Vec<u8> {
        (0..contig_len)
            .map(|i| {
                seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                bases[(((seed >> 33) as usize) ^ (i / 5) ^ salt) & 3]
            })
            .collect()
    };
    let mut chr1_seq = make_seq(1);
    let chr2_seq = make_seq(2);
    // Place a 10-bp homopolymer `A` run on chr1 at 1-based 131..=140 (`0`-based 130..140)
    // flanked by non-A bases (`G` at 130, `C` at 141) so `-3` (`--three-prime`) under
    // `--compat=vardictjava` (`AstraZeneca-NGS/VarDictJava#292`) shifts `POS` to 139 while
    // leaving `INFO/END=131` (`END < POS`)!
    chr1_seq[129] = b'G';
    for b in &mut chr1_seq[130..140] {
        *b = b'A';
    }
    chr1_seq[140] = b'C';

    let fa_path = dir.path().join("idx_strict.fa");
    let fai_path = dir.path().join("idx_strict.fa.fai");
    {
        let mut fa_bytes = Vec::new();
        fa_bytes.extend_from_slice(b">chr1\n");
        fa_bytes.extend_from_slice(&chr1_seq);
        fa_bytes.push(b'\n');
        let chr2_off = fa_bytes.len();
        fa_bytes.extend_from_slice(b">chr2\n");
        fa_bytes.extend_from_slice(&chr2_seq);
        fa_bytes.push(b'\n');
        std::fs::write(&fa_path, &fa_bytes).expect("write idx_strict.fa");
        std::fs::write(
            &fai_path,
            format!(
                "chr1\t{contig_len}\t6\t{contig_len}\t{}\nchr2\t{contig_len}\t{}\t{contig_len}\t{}\n",
                contig_len + 1,
                chr2_off + 6,
                contig_len + 1
            ),
        )
        .expect("write idx_strict.fa.fai");
    }

    let bam_path = dir.path().join("idx_strict.bam");
    {
        let rs1 = HeaderMap::<RefSeqMap>::builder()
            .set_length(std::num::NonZeroUsize::new(contig_len).unwrap())
            .build()
            .unwrap();
        let rs2 = HeaderMap::<RefSeqMap>::builder()
            .set_length(std::num::NonZeroUsize::new(contig_len).unwrap())
            .build()
            .unwrap();
        let hd = Header::builder()
            .add_reference_sequence("chr1", rs1)
            .add_reference_sequence("chr2", rs2)
            .build();

        let alt_for = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let mk_snv_group =
            |prefix: &str, ref_id: usize, ref_s: &[u8], start_1b: usize, snv_off: usize| {
                let cigar: Cigar = [Op::new(Kind::Match, 50)].into_iter().collect();
                let alt_b = alt_for(ref_s[start_1b - 1 + snv_off]);
                let mut out = Vec::new();
                for i in 0..8usize {
                    let mut seq = ref_s[start_1b - 1..start_1b - 1 + 50].to_vec();
                    if i < 5 {
                        seq[snv_off] = alt_b;
                    }
                    let flags = if i % 2 == 1 {
                        Flags::REVERSE_COMPLEMENTED
                    } else {
                        Flags::empty()
                    };
                    out.push(
                        RecordBuf::builder()
                            .set_name(format!("{prefix}_{i}"))
                            .set_flags(flags)
                            .set_reference_sequence_id(ref_id)
                            .set_alignment_start(Position::new(start_1b).unwrap())
                            .set_mapping_quality(MappingQuality::new(60).unwrap())
                            .set_cigar(cigar.clone())
                            .set_sequence(seq.into())
                            .set_quality_scores(vec![40u8; 50].into())
                            .build(),
                    );
                }
                out
            };

        let mut chr1_recs = Vec::new();
        // Low window SNV at chr1:75 (`start_1b = 55, snv_off = 20`)
        chr1_recs.extend(mk_snv_group("c1_lo", 0, &chr1_seq, 55, 20));
        // Middle homopolymer 1-bp deletion at chr1:131 (`30M1D30M` starting at 101)
        let del1_cigar: Cigar = [
            Op::new(Kind::Match, 30),
            Op::new(Kind::Deletion, 1),
            Op::new(Kind::Match, 30),
        ]
        .into_iter()
        .collect();
        let m60_cigar: Cigar = [Op::new(Kind::Match, 60)].into_iter().collect();
        for i in 0..8usize {
            let flags = if i % 2 == 1 {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            if i < 5 {
                let mut dseq = Vec::with_capacity(60);
                dseq.extend_from_slice(&chr1_seq[100..130]);
                dseq.extend_from_slice(&chr1_seq[131..161]);
                chr1_recs.push(
                    RecordBuf::builder()
                        .set_name(format!("c1_del_{i}"))
                        .set_flags(flags)
                        .set_reference_sequence_id(0)
                        .set_alignment_start(Position::new(101).unwrap())
                        .set_mapping_quality(MappingQuality::new(60).unwrap())
                        .set_cigar(del1_cigar.clone())
                        .set_sequence(dseq.into())
                        .set_quality_scores(vec![40u8; 60].into())
                        .build(),
                );
            } else {
                chr1_recs.push(
                    RecordBuf::builder()
                        .set_name(format!("c1_wt_{i}"))
                        .set_flags(flags)
                        .set_reference_sequence_id(0)
                        .set_alignment_start(Position::new(101).unwrap())
                        .set_mapping_quality(MappingQuality::new(60).unwrap())
                        .set_cigar(m60_cigar.clone())
                        .set_sequence(chr1_seq[100..160].to_vec().into())
                        .set_quality_scores(vec![40u8; 60].into())
                        .build(),
                );
            }
        }
        // High window SNV at chr1:230 (`start_1b = 210, snv_off = 20`)
        chr1_recs.extend(mk_snv_group("c1_hi", 0, &chr1_seq, 210, 20));
        chr1_recs.sort_by_key(|r| r.alignment_start().unwrap().get());

        // chr2 SNV at chr2:80 (`start_1b = 60, snv_off = 20`)
        let mut chr2_recs = mk_snv_group("c2", 1, &chr2_seq, 60, 20);
        chr2_recs.sort_by_key(|r| r.alignment_start().unwrap().get());

        let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
        let mut w = noodles::bam::io::Writer::from(bgzf);
        w.write_alignment_header(&hd).unwrap();
        let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();
        for (ref_id, group) in [(0usize, &chr1_recs), (1usize, &chr2_recs)] {
            for rec in group {
                let vs = w.get_ref().virtual_position();
                w.write_alignment_record(&hd, rec).unwrap();
                let ve = w.get_ref().virtual_position();
                let s = rec.alignment_start().unwrap();
                let e = Position::new(s.get() + rec.cigar().alignment_span().saturating_sub(1))
                    .unwrap();
                indexer
                    .add_record(Some((ref_id, s, e, true)), Chunk::new(vs, ve))
                    .unwrap();
            }
        }
        w.try_finish().unwrap();
        let mut bai_path = bam_path.clone();
        bai_path.set_extension("bam.bai");
        bai::io::Writer::new(std::fs::File::create(bai_path).unwrap())
            .write_index(&indexer.build(2))
            .unwrap();
    }

    // (c) Live CLI `END < POS` (`-3 --compat=vardictjava` on chr1:131..140 homopolymer 1-bp deletion,
    //     `AstraZeneca-NGS/VarDictJava#292`): both `--csi` and `--tbi` MUST exit non-zero with a
    //     `VardictError::Parse` message on stderr and cleanly roll back staged `.vcf.gz` + index!
    for (idx_flag, idx_ext) in [("--csi", "csi"), ("--tbi", "tbi")] {
        let sub = dir.path().join(format!("bad_end_{idx_ext}"));
        std::fs::create_dir(&sub).unwrap();
        let bad_vcf = sub.join("out.vcf.gz");
        let bad_idx = sub.join(format!("out.vcf.gz.{idx_ext}"));
        let bad_run = base_cmd()
            .arg("-G")
            .arg(&fa_path)
            .arg("-b")
            .arg(&bam_path)
            .args([
                "-R",
                "chr1:105-155",
                "-3",
                "--compat=vardictjava",
                "--threads=1",
                idx_flag,
            ])
            .arg("--output")
            .arg(&bad_vcf)
            .output()
            .expect("spawn bad_end CLI");
        assert!(
            !bad_run.status.success(),
            "expected {idx_flag} to reject END < POS under -3 --compat=vardictjava"
        );
        assert_ne!(bad_run.status.code(), Some(101), "must not panic");
        let stderr = String::from_utf8_lossy(&bad_run.stderr);
        assert!(
            stderr.contains("VCF INFO/END") && stderr.contains("< POS"),
            "expected VardictError::Parse END < POS message on stderr for {idx_flag}, got:\n{stderr}"
        );
        assert!(
            !bad_vcf.exists() && !bad_idx.exists(),
            "{idx_flag} failure must roll back both {} and {}",
            bad_vcf.display(),
            bad_idx.display()
        );
        let residue: Vec<_> = std::fs::read_dir(&sub)
            .unwrap()
            .filter_map(|e| e.ok())
            .collect();
        assert!(
            residue.is_empty(),
            "expected empty directory after {idx_flag} staging rollback, found: {residue:?}"
        );

        // Preexisting target files must also remain untouched on rollback, and `--compat=off` succeeds!
        std::fs::write(&bad_vcf, b"KEEP_VCF").unwrap();
        std::fs::write(&bad_idx, b"KEEP_IDX").unwrap();
        let bad_preserve = base_cmd()
            .arg("-G")
            .arg(&fa_path)
            .arg("-b")
            .arg(&bam_path)
            .args([
                "-R",
                "chr1:105-155",
                "-3",
                "--compat=vardictjava",
                "--threads=1",
                idx_flag,
            ])
            .arg("--output")
            .arg(&bad_vcf)
            .output()
            .expect("spawn bad_end preserve CLI");
        assert!(!bad_preserve.status.success());
        assert_eq!(std::fs::read(&bad_vcf).unwrap(), b"KEEP_VCF");
        assert_eq!(std::fs::read(&bad_idx).unwrap(), b"KEEP_IDX");

        let ok_vcf = sub.join("fixed_off.vcf.gz");
        let ok_idx = sub.join(format!("fixed_off.vcf.gz.{idx_ext}"));
        let ok_run = base_cmd()
            .arg("-G")
            .arg(&fa_path)
            .arg("-b")
            .arg(&bam_path)
            .args([
                "-R",
                "chr1:105-155",
                "-3",
                "--compat=off",
                "--threads=1",
                idx_flag,
            ])
            .arg("--output")
            .arg(&ok_vcf)
            .output()
            .expect("spawn -3 --compat=off CLI");
        assert!(
            ok_run.status.success(),
            "-3 --compat=off {idx_flag} must succeed: {}",
            String::from_utf8_lossy(&ok_run.stderr)
        );
        assert!(ok_vcf.is_file() && ok_idx.is_file());
    }

    // (a) Unsorted-coordinate 2-region BED (`chr1` high window 205..255 before low window 50..100)
    //     and (b) split-contig 3-region BED (`chr1` 50..100, `chr2` 55..105, `chr1` 205..255):
    //     `SpillableVcfAccumulator` normalizes unsorted/revisited BED intervals into ascending,
    //     contiguous-contig VCF output so both `--csi` and `--tbi` succeed cleanly.
    let unsorted_bed = dir.path().join("unsorted_pos.bed");
    std::fs::write(&unsorted_bed, "chr1\t205\t255\tHI\nchr1\t50\t100\tLO\n").unwrap();
    let split_bed = dir.path().join("split_contig.bed");
    std::fs::write(
        &split_bed,
        "chr1\t50\t100\tC1A\nchr2\t55\t105\tC2\nchr1\t205\t255\tC1B\n",
    )
    .unwrap();

    for (bed_label, bed_p, expect_chr2) in [
        ("unsorted", &unsorted_bed, false),
        ("split", &split_bed, true),
    ] {
        for (idx_flag, idx_ext) in [("--csi", "csi"), ("--tbi", "tbi")] {
            let out_vcf = dir.path().join(format!("{bed_label}_{idx_ext}.vcf.gz"));
            let out_idx = dir
                .path()
                .join(format!("{bed_label}_{idx_ext}.vcf.gz.{idx_ext}"));
            let run = base_cmd()
                .arg("-G")
                .arg(&fa_path)
                .arg("-b")
                .arg(&bam_path)
                .args([
                    "-c",
                    "1",
                    "-S",
                    "2",
                    "-E",
                    "3",
                    "-g",
                    "4",
                    "-z",
                    "--threads=1",
                    idx_flag,
                ])
                .arg("--output")
                .arg(&out_vcf)
                .arg(bed_p)
                .output()
                .expect("spawn BED index CLI");
            assert!(
                run.status.success(),
                "{bed_label} BED with {idx_flag} failed: {}",
                String::from_utf8_lossy(&run.stderr)
            );
            assert!(out_vcf.is_file() && out_idx.is_file());
            if idx_ext == "csi" {
                let c1_lo = query_csi_overlapping_lines(&out_vcf, &out_idx, "chr1", 70, 80);
                let c1_hi = query_csi_overlapping_lines(&out_vcf, &out_idx, "chr1", 225, 235);
                assert_eq!(c1_lo.len(), 1);
                assert_eq!(c1_hi.len(), 1);
                if expect_chr2 {
                    let c2_hits = query_csi_overlapping_lines(&out_vcf, &out_idx, "chr2", 75, 85);
                    assert_eq!(c2_hits.len(), 1);
                }
            } else {
                let parsed_tbi = noodles::tabix::fs::read(&out_idx).expect("read .tbi");
                assert_eq!(
                    parsed_tbi
                        .reference_sequences()
                        .iter()
                        .filter(|rs| !rs.bins().is_empty())
                        .count(),
                    if expect_chr2 { 2 } else { 1 }
                );
            }
        }
    }
}

/// Real-data provenance (`AGENTS.md §0c` — zero synthetic LCG or homopolymer sequences):
/// - `172T_S8.final.chr1_sliced_SOOBE.bam` (`VarDictJava/testdata/fastas/hs38DH.fa`, `1:11182030-11182188`,
///   `1:11182181 A>G`, `DP=360, VD=6, AF=0.0167`): git-tracked molecular-consensus tumor capture reads.
/// - `T7-75_S10_chr10_DEL.bam` (`VarDictJava/testdata/fastas/mm10.fa`, `10:11291564-11291566`, `DP>1100`):
///   git-tracked mouse chr10 sequencing alignments.
/// - `Zero_in_DUPSV_TUMOUR.bam` & `Zero_in_DUPSV_NORMAL.bam` (`VarDictJava/testdata/fastas/hg19.fa`,
///   `chr19:291450-291660`, `chr19:291571`, `DP=115, VD=6, MQ=14.2`): git-tracked paired tumor-normal reads
///   exercising paired somatic amplicon `Q20` deduplication.
/// - `modality_13_duplex_umi_srr6109255` (`v120_real_read_tuples.json`): ENA `PRJNA412416` `SRR6109255`
///   (`PF1`, Nachmanson et al., *Genome Res.* 2018) human *TP53* CRISPR-DS duplex consensus reads processed
///   with `bioconda::fgumi 0.9.0` (`chr17:7673980-7674385`, *TP53* R248Q `chr17:7674109 G>A`, `cD`/`aD`/`bD`/`MI`/`NM`).
/// - `modality_14_ffpe_24h_seqc2` (`v120_real_read_tuples.json`): FDA SEQC2 `FFX_IL_T_24h_1.bwa.dedup.bam`
///   (24h Formalin-Fixed HCC1395 WES, `chr12:6983467-6983793`, FFPE deamination artifact locus `chr12:6983641 G>A`).
/// - `modality_15_16_longread_hg002_hg008` (`v120_real_read_tuples.json`): NIST GIAB
///   `HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam` (`chr20:10005601-10005800`, `chr20:10005695 A>G`)
///   and `HG008-T_GRCh38_GIABv3_ONT-R10.4.1-doradov0.3.4-5mCG-5hmC_63x_UCSC_20230905.bam`
///   (`chr20:10302701-10302900`, somatic truth `chr20:10302797 A>T`).
#[test]
fn workflow_presets_cli_end_to_end() {
    use noodles::core::Position;
    use noodles::sam::alignment::{
        record::{
            cigar::{op::Kind, Op},
            data::field::Tag,
            Flags, MappingQuality,
        },
        record_buf::{data::field::Value as DataValue, Cigar, Data, RecordBuf},
    };

    ensure_fastas_converted();
    let droot = data_root();
    let hs38dh_fa = droot.join("VarDictJava/testdata/fastas/hs38DH.fa");
    let mm10_fa = droot.join("VarDictJava/testdata/fastas/mm10.fa");
    let hg19_fa = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let itest_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
    let soobe_t_bam = itest_dir.join("172T_S8.final.chr1_sliced_SOOBE.bam");
    let mm10_del_bam = itest_dir.join("T7-75_S10_chr10_DEL.bam");
    let dupsv_t_bam = itest_dir.join("Zero_in_DUPSV_TUMOUR.bam");
    let dupsv_n_bam = itest_dir.join("Zero_in_DUPSV_NORMAL.bam");

    let parse_cigar_str = |s: &str| -> Cigar {
        let mut ops = Vec::new();
        let mut num = 0usize;
        for b in s.bytes() {
            if b.is_ascii_digit() {
                num = num * 10 + usize::from(b - b'0');
            } else {
                let kind = match b {
                    b'M' => Kind::Match,
                    b'I' => Kind::Insertion,
                    b'D' => Kind::Deletion,
                    b'N' => Kind::Skip,
                    b'S' => Kind::SoftClip,
                    b'H' => Kind::HardClip,
                    b'P' => Kind::Pad,
                    b'=' => Kind::SequenceMatch,
                    b'X' => Kind::SequenceMismatch,
                    other => panic!("unexpected CIGAR op '{}'", char::from(other)),
                };
                ops.push(Op::new(kind, num));
                num = 0;
            }
        }
        ops.into_iter().collect()
    };

    let write_local_fasta = |path: &Path, contig: &str, seq: &str| {
        std::fs::write(path, format!(">{contig}\n{seq}\n")).unwrap();
        let header_len = contig.len() + 2;
        std::fs::write(
            path.with_extension("fa.fai"),
            format!(
                "{contig}\t{}\t{header_len}\t{}\t{}\n",
                seq.len(),
                seq.len(),
                seq.len() + 1
            ),
        )
        .unwrap();
    };

    let build_real_rec = |qname: &str,
                          flag_bits: u16,
                          pos1: usize,
                          mapq: u8,
                          cigar_str: &str,
                          seq_ascii: &str,
                          qual_ascii: &str,
                          data: Data|
     -> RecordBuf {
        let phred: Vec<u8> = qual_ascii.bytes().map(|b| b.saturating_sub(33)).collect();
        assert_eq!(
            seq_ascii.len(),
            phred.len(),
            "SEQ/QUAL len mismatch for {qname}"
        );
        RecordBuf::builder()
            .set_name(qname)
            .set_flags(Flags::from_bits_retain(flag_bits))
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::new(pos1).unwrap())
            .set_mapping_quality(MappingQuality::new(mapq).unwrap())
            .set_cigar(parse_cigar_str(cigar_str))
            .set_sequence(seq_ascii.as_bytes().to_vec().into())
            .set_quality_scores(phred.into())
            .set_data(data)
            .build()
    };

    let dir = tempfile::tempdir().expect("tempdir");

    // 1. Short-read presets (wgs, wes, ctdna) on git-tracked 172T_S8.final.chr1_sliced_SOOBE.bam
    //    (1:11182030-11182188, real variant 1:11182181 A>G with DP=360, VD=6, AF=0.0167)
    let bed4_soobe = dir.path().join("soobe_utr4.bed");
    std::fs::write(&bed4_soobe, "1\t11182030\t11182188\t3'_UTR\n").unwrap();
    let custom_soobe_tsv = dir.path().join("soobe_custom.tsv");
    std::fs::write(&custom_soobe_tsv, "ROW1\t1\t11182030\t11182188\n").unwrap();

    for (preset, exp_f, exp_d, exp_v, expect_pass_11182181) in [
        ("wgs", "f0.05", "d10", "v3", false),
        ("wes", "f0.02", "d20", "v4", false),
        ("ctdna", "f0.002", "d100", "v4", true),
    ] {
        let out = base_cmd()
            .arg("-G")
            .arg(&hs38dh_fa)
            .arg("-b")
            .arg(&soobe_t_bam)
            .args(["--preset", preset, "--threads=1"])
            .arg(&bed4_soobe)
            .output()
            .expect("spawn preset BED4");
        assert!(
            out.status.success(),
            "--preset {preset} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(stdout.contains(&format!(
            "##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n##VarDictRustPreset={preset}\n"
        )));
        assert!(stdout.contains(&format!("##FILTER=<ID={exp_f},")));
        assert!(stdout.contains(&format!("##FILTER=<ID={exp_d},")));
        assert!(stdout.contains(&format!("##FILTER=<ID={exp_v},")));
        assert!(stdout.contains("##FILTER=<ID=Q20,"));
        if expect_pass_11182181 {
            assert!(
                stdout
                    .lines()
                    .any(|l| l.starts_with("1\t11182181\t") && l.contains("\tPASS\t")),
                "expected PASS at 1:11182181 under --preset ctdna:\n{stdout}"
            );
        }
    }

    // Explicit -f 0.01 clears preset vcf_af -> ##FILTER=<ID=f0.01 and promotes 1:11182181 (AF=0.0167) to PASS under --preset wgs
    let out_f_override = base_cmd()
        .arg("-G")
        .arg(&hs38dh_fa)
        .arg("-b")
        .arg(&soobe_t_bam)
        .args(["--preset", "wgs", "-f", "0.01", "--threads=1"])
        .arg(&bed4_soobe)
        .output()
        .unwrap();
    assert!(out_f_override.status.success());
    let f_override_vcf = String::from_utf8_lossy(&out_f_override.stdout);
    assert!(f_override_vcf.contains("##FILTER=<ID=f0.01,"));
    assert!(
        f_override_vcf
            .lines()
            .any(|l| l.starts_with("1\t11182181\t") && l.contains("\tPASS\t")),
        "expected PASS at 1:11182181 with -f 0.01 override:\n{f_override_vcf}"
    );

    // Custom -c 2 -S 3 -E 4 with --preset wgs (AR-20) on git-tracked 172T_S8 + -p pileup on git-tracked T7-75_S10_chr10_DEL.bam
    let out_custom = base_cmd()
        .arg("-G")
        .arg(&hs38dh_fa)
        .arg("-b")
        .arg(&soobe_t_bam)
        .args([
            "--preset",
            "wgs",
            "-f",
            "0.01",
            "-c",
            "2",
            "-S",
            "3",
            "-E",
            "4",
            "--emit-intermediate",
            "--threads=1",
        ])
        .arg(&custom_soobe_tsv)
        .output()
        .unwrap();
    assert!(
        out_custom.status.success(),
        "custom cols failed: {}",
        String::from_utf8_lossy(&out_custom.stderr)
    );
    let custom_var = String::from_utf8_lossy(&out_custom.stdout);
    assert!(
        custom_var.lines().any(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            c.get(1) == Some(&"1") && c.get(3) == Some(&"11182181")
        }),
        "AR-20 col_gene fallback must set gene='1' rather than '11182188':\n{custom_var}"
    );

    let out_pileup = base_cmd()
        .arg("-G")
        .arg(&mm10_fa)
        .arg("-b")
        .arg(&mm10_del_bam)
        .args([
            "--preset",
            "wgs",
            "-p",
            "-R",
            "10:11291564-11291566",
            "--threads=1",
        ])
        .output()
        .unwrap();
    assert!(
        out_pileup.status.success(),
        "pileup failed: {}",
        String::from_utf8_lossy(&out_pileup.stderr)
    );
    let pileup_lines: Vec<&str> = std::str::from_utf8(&out_pileup.stdout)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect();
    assert_eq!(
        pileup_lines.len(),
        3,
        "expected 3 pileup positions 11291564..=11291566 on T7-75_S10_chr10_DEL.bam"
    );

    // 2. Verbatim Modality 13 real reads: ENA PRJNA412416 SRR6109255 (PF1) fgumi 0.9.0 duplex consensus
    //    (chr17:7673980-7674385 -> local 1..=406, TP53 R248Q chr17:7674109 G>A at local pos 130)
    //    Exercises both `--preset amplicon -sp` (5'-anchored reads with sheared 145M/241M/289M 3' ends)
    //    and `--preset ctdna --orientation-bias` on consensus-tagged (`cD`/`aD`/`bD`/`MI`) reads.
    let m13_fa = dir.path().join("srr6109255_tp53.fa");
    let m13_ref = "GAAGCCACAGGTTAAGAGGTCCCAAAGCCAGAGAAAAGAAAACTGAGTGGGAGCAGTAAGGAGATTCCCCGCCGGGGATGTGATGAGAGGTGGATGGGTAGTAGTATGGAAGAAATCGGTAAGAGGTGGGCCCAGGGGTCAGAGGCAAGCAGAGGCTGGGGCACAGCAGGCCAGTGTGCAGGGTGGCAAGTGGCTCCTGACCTGGAGTCTTCCAGTGTGATGATGGTGAGGATGGGCCTCCGGTTCATGCCGCCCATGCAGGAACTGTTACACATGTAGTTGTAGTGGATGGTGGTACAGTCAGAGCCAACCTAGGAGATAACACAGGCCCAAGATGAGGCCAGTGCGCCTTGGGGAGACCTGTGGCAAGCAGGGGAGGCCTTTTTTTTTTTTTTTTGAGATGGAA";
    write_local_fasta(&m13_fa, "chr17", m13_ref);
    let mut m13_recs: Vec<RecordBuf> = [
        (
            "PF1:54791",
            99u16,
            9usize,
            60u8,
            "289M",
            "NTGTTAAGAGGTCCCAAAGCCAGAGAAAAGAAAACTGAGTGGNAGCAGTAAGGAGATTCCCCGCCGGGGATGTGATGAGAGGTGGATGGGTAGTAGTATGGCAGAAATCGGTAAGAGGTGGACCCAGGGGTCAGAGGCAAGCAGAGGCTGGGGCACAGCAGGCCAGTGTGCAGGGTGGCAAGTGGCTCCTGACCTGGAGTCTTCCAGTGTGATGATGGTGAGGATGGGCCTCCGGTTCATGCCGCCCATGCAGGAACTGTTACACATGNAGTTGTAGTGGATGGTGGTA",
            "#{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{#{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{#{{{{{{{{{{{{{{{{{{{{",
            6i32,
            46i32,
            16i32,
            30i32,
            "54791",
        ),
        (
            "PF1:54800",
            99,
            10,
            60,
            "289M",
            "TGTTAAGAGGTCCCAAAGCCAGAGAAAAGAAAACTGAGTGGGAGCAGTAAGGAGATTCCCCGCCGGGGATGTGATGAGAGGTGGATGGGTAGTAGTATGGCAGAAATCGGTAAGAGGTGGACCCAGGGGTCAGAGGCAAGCAGAGGCTGGGGCACAGCAGGCCAGTGTGCAGGGTGGCAAGTGGNTCCTGACCTGGAGTCTTCCAGTGTGATGATGGTGAGGATGGGCCTCCGGTTCATGCCGCCCATGCAGGAACTGTTACACATGTAGTTGTAGTGGATGGTGGTAN",
            "{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{#{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{#",
            5,
            125,
            39,
            86,
            "54800",
        ),
        (
            "PF1:54895",
            99,
            11,
            60,
            "145M",
            "GTTAAGAGGTCCCAAAGCCAGAGAAAAGAAAACTGAGTGGGAGCAGTAAGGAGATTCCCCGCCGGGGATGTGATGAGAGGTGGATGGGTAGTAGTATGGAAGAAATCGGTAAGAGGTGGGCCCAGGGGTCAGAGGCAAGCAGAGG",
            "{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{",
            0,
            44,
            13,
            31,
            "54895",
        ),
        (
            "PF1:54955",
            99,
            11,
            60,
            "241M",
            "GTTAAGAGGTCCCAAAGCCAGAGAAAAGAAAACTGAGTGGGAGCAGTAAGGAGATTCCCCGCCGGGGATGTGATGAGAGGTGGATGGGTAGTAGTATGGAAGAAATCGGTAAGAGGTGGGCCCAGGGGTCAGAGGCAAGCAGAGGCTGGGGCACAGCAGGCCAGTGTGCAGGGTGGCAAGTGGCTCCTGACCTGGAGTCTTCCAGTGTGATGATGGTGAGGATGGGCCTCCGGTTCATGCC",
            "{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{",
            0,
            131,
            104,
            27,
            "54955",
        ),
        (
            "PF1:55987",
            99,
            11,
            60,
            "289M",
            "GTTAAGAGGTCCCAAAGCCNGAGNAAAGAAAACTGAGTGGGAGCAGTAAGGAGATTCCNCGCCGGGGATGTGATGAGAGGTGGATGGGTAGTAGTATGNCAGAAATCGGTAAGAGGTGGACCCAGGGGTCAGAGGCAAGCAGAGGCTGGGGCACAGCAGGCCAGTGTGCAGGGTGGCAAGTGGCTCCTGACCTGGAGTCTTCCAGTGTGATGATGGTGAGGATGGGCCTCCGGTTNATGCCGCCCATGCAGGAACTGTTACACATGTAGTTGTAGTGGATGGTGGTACA",
            "{{{{{{{{{{{{{{{{{{{#{{{#{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{#{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{#{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{#{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{{",
            7,
            103,
            18,
            85,
            "55987",
        ),
        (
            "PF1:65161",
            147,
            112,
            60,
            "282M7S",
            "GAAATCGGTAAGAGGTGGACCCAGGGGTCAGAGGCAAGCAGAGGCTGGGGCACAGCAGGCCAGTGTGCAGGGTGGCAAGTGGCTCCTGACCTGGAGTCTTCCAGTGTGATGATGGTGAGGATGGGCCTCCGGTTCATGCCGCCCATGCAGGAACTGTTACACATGTAGTTGTAGTGGATGGTGGTACAGTCAGAGCCAACCTAGGAGATAACACAGGCCCAAGATGAGGCCAGTGCGCCTTGGGGAGACCTGTGGCAAGCAGGGGAGGCCTTTTTTTTTTTTGAGATGG",
            "oopoopqppqpqopoooqppppqqqqqpppqqqppqqqpqqqqqppqqqpoppqqqqqpopqqqqqqpqqqqqqppqqqpqqpqqqpqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqpqqoppqqppppppppopppqpppppqqqppqqppqqppppqqopqqqpqqqqqqqqqogggggggggggggggggggggggggggggggggggggggggggggggggggggggggfggggggggggggggggggggggggggggggggggggggggggg",
            1,
            2,
            1,
            1,
            "65161",
        ),
    ]
    .into_iter()
    .map(|(qname, fl, p, mq, cig, seq, qual, nm, cd, ad, bd, mi)| {
        let data: Data = [
            (Tag::EDIT_DISTANCE, DataValue::from(nm)),
            (Tag::new(b'c', b'D'), DataValue::from(cd)),
            (Tag::new(b'a', b'D'), DataValue::from(ad)),
            (Tag::new(b'b', b'D'), DataValue::from(bd)),
            (Tag::UMI_ID, DataValue::String(mi.into())),
        ]
        .into_iter()
        .collect();
        build_real_rec(qname, fl, p, mq, cig, seq, qual, data)
    })
    .collect();
    m13_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
    let m13_bam = dir.path().join("srr6109255_pf1.bam");
    write_indexed_bam(&m13_bam, "chr17", m13_ref.len(), &m13_recs).unwrap();

    // 5'-primed SPE 8-column BED (col8 == col3 == 385 -> 3'-sheared 145M/241M/289M reads require -sp!)
    let spe_bed8 = dir.path().join("tp53_spe8.bed");
    std::fs::write(&spe_bed8, "chr17\t8\t385\tTP53\t0\t+\t28\t385\n").unwrap();
    let out_amp_sp = base_cmd()
        .arg("-G")
        .arg(&m13_fa)
        .arg("-b")
        .arg(&m13_bam)
        .args([
            "--preset",
            "amplicon",
            "-sp",
            "-r",
            "2",
            "--vcf-min-depth",
            "4",
            "--threads=1",
        ])
        .arg(&spe_bed8)
        .output()
        .unwrap();
    assert!(
        out_amp_sp.status.success(),
        "--preset amplicon -sp failed: {}",
        String::from_utf8_lossy(&out_amp_sp.stderr)
    );
    let amp_sp_vcf = String::from_utf8_lossy(&out_amp_sp.stdout);
    assert!(amp_sp_vcf.contains("##VarDictRustPreset=amplicon\n"));
    assert!(
        amp_sp_vcf
            .lines()
            .any(|l| l.starts_with("chr17\t130\t.\tG\tA\t") && l.contains("GDAMP=1;")),
        "expected TP53 R248Q G>A with GDAMP=1 under --preset amplicon -sp:\n{amp_sp_vcf}"
    );

    let m13_bed4 = dir.path().join("tp53_duplex.bed");
    std::fs::write(&m13_bed4, "chr17\t8\t385\tTP53\n").unwrap();
    let out_ctdna_ob = base_cmd()
        .arg("-G")
        .arg(&m13_fa)
        .arg("-b")
        .arg(&m13_bam)
        .args([
            "--preset",
            "ctdna",
            "--orientation-bias",
            "-r",
            "2",
            "--vcf-min-depth",
            "4",
            "--threads=1",
        ])
        .arg(&m13_bed4)
        .output()
        .unwrap();
    assert!(
        out_ctdna_ob.status.success(),
        "--preset ctdna --orientation-bias failed: {}",
        String::from_utf8_lossy(&out_ctdna_ob.stderr)
    );
    let ctdna_ob_vcf = String::from_utf8_lossy(&out_ctdna_ob.stdout);
    assert!(ctdna_ob_vcf.contains("##VarDictRustCompat=off\n##VarDictRustPreset=ctdna\n"));
    assert!(ctdna_ob_vcf
        .lines()
        .any(|l| l.starts_with("chr17\t130\t.\tG\tA\t")));

    // Paired tumor|normal somatic amplicon + Q20 dedup on git-tracked Zero_in_DUPSV_TUMOUR|NORMAL (chr19:291571, MQ=14.2 < 20)
    let dupsv_bed8 = dir.path().join("dupsv_amp8.bed");
    std::fs::write(
        &dupsv_bed8,
        "chr19\t291450\t291660\tGENE1\t0\t+\t291470\t291640\n",
    )
    .unwrap();
    let pair_arg = format!("{}|{}", dupsv_t_bam.display(), dupsv_n_bam.display());
    let out_amp_pair = base_cmd()
        .arg("-G")
        .arg(&hg19_fa)
        .arg("-b")
        .arg(&pair_arg)
        .args([
            "--preset",
            "amplicon",
            "-a",
            "200:0.20",
            "-f",
            "0.001",
            "-N",
            "TUM|NORM",
            "--threads=1",
        ])
        .arg(&dupsv_bed8)
        .output()
        .unwrap();
    assert!(
        out_amp_pair.status.success(),
        "paired --preset amplicon failed: {}",
        String::from_utf8_lossy(&out_amp_pair.stderr)
    );
    let amp_pair_vcf = String::from_utf8_lossy(&out_amp_pair.stdout);
    assert!(amp_pair_vcf.contains("##VarDictRustPreset=amplicon\n"));
    let row_291571 = amp_pair_vcf
        .lines()
        .find(|l| l.starts_with("chr19\t291571\t"))
        .unwrap_or_else(|| {
            panic!("expected chr19:291571 low-MQ variant in paired amplicon VCF:\n{amp_pair_vcf}")
        });
    let filt_291571 = row_291571.split('\t').nth(6).unwrap_or("");
    assert_eq!(
        filt_291571.split(';').filter(|&t| t == "Q20").count(),
        1,
        "paired --preset amplicon must emit Q20 once, got {filt_291571}"
    );
    assert!(row_291571.contains("GDAMP=1;"));

    // 3. Verbatim Modality 14 real reads: FDA SEQC2 FFX_IL_T_24h_1 24h FFPE WES (chr12:6983467-6983793, local pos 175 G>A)
    let m14_fa = dir.path().join("seqc2_ffpe24h.fa");
    let m14_ref = "GTATGGAAGAGGTGGATGAGGTAGGTCTCCTTGTAGAAAAGGTAATGCCGATAAAACAAAGCAAAGGGGTAACCTAGATGGGGGAAAAGATAAGAAGAGTGTTATTTGTGCCTGGTGCCATCCCAGTTTGGTTTGGAAGTTTATCTGGCATGAAACGCAGCCCAGAGGGAGAGAGAAAAAAAAAACAACATACATTATATGGATGGCAACAGAGAAGGCAATAACGGTATCCCCAAGAACCAAAAGTTTTTTGTAAATACAAATTTTGAACTAAAGATATTAATATTTGATTGAGGCAATATAAAGCTGGGTCCTAAGACTAGGTTT";
    write_local_fasta(&m14_fa, "chr12", m14_ref);
    let mut m14_recs: Vec<RecordBuf> = [
        (
            "K00169R:81:HNH35BBXX:8:1212:21724:48069",
            147u16,
            132usize,
            60u8,
            "56M",
            "TTTGGAAGTTTATCTGGCATGAAACGCAGCCCAGAAAGAAAAAAAAAAAAAAAACA",
            "JA<7-7--F<7JF-F<<-7FF<-7-----7<-<-<---J<F-JJJJJJJJJFFAAA",
            5i32,
        ),
        (
            "K00169R:81:HNH35BBXX:8:1101:30046:20814",
            147,
            136,
            40,
            "54M",
            "GAAGTTTAACTGGCATGAAACGCAGCCCATAGGAAAAAAAAAAAAAAAAACAAC",
            "7JF7FF<A-<A<<<F--JF<J-<AJJF-<-<--7J-JAJFJJJJJJJJJFFFAA",
            6,
        ),
        (
            "K00169R:81:HNH35BBXX:4:1122:17036:3477",
            147,
            142,
            40,
            "53M",
            "TATCTGGCATGAAACGCAGCCCAGAAAAAAAAAAAAAAAAAAAACAACATACA",
            "-A<-F7---A7AF-7--77-<---F-<AJFJJJFJJJJJJJJJJJJJJFFAAA",
            6,
        ),
        (
            "K00169R:81:HNH35BBXX:3:1101:13342:24015",
            147,
            162,
            60,
            "54M",
            "CCAAAGGGAGAGAAAAAAAAAAAACAACATACATTATATGGATGGCAACAGAGA",
            "7----A7-7---FAJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA",
            2,
        ),
        (
            "K00169R:81:HNH35BBXX:3:2127:4391:25421",
            83,
            51,
            60,
            "125M",
            "CTAAAACAAAGCAAAGGGGTAACCTAGATGGGGGAAAAGATAAGAAGAGTGTTATTTGTGCCTGGTGCCATCCCAGTTTGGTTTGGAAGTTTATCTGGCATGAAACGCAGCCCAGAGGGAGAGAG",
            "FJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA",
            1,
        ),
        (
            "K00169R:81:HNH35BBXX:3:2201:23683:7433",
            83,
            51,
            60,
            "125M",
            "ATAAAACAAAGCAAAGGGGTAACCTAGATGGGGGAAAAGATAAGAAGAGTGTTATTTGTGCCTGGTGCCATCCCAGTTTGGTTTGGAAGTTTATCTGGCATGAAACGCAGCCCAGAGGGAGAGAG",
            "JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA",
            0,
        ),
        (
            "K00169R:81:HNH35BBXX:4:2103:26839:10721",
            1107,
            51,
            60,
            "125M",
            "ATAAAACAAAGCAAAGGGGTAACCTAGATGGGGGAAAAGATAAGAAGAGTGTTATTTGTGCCTGGTGCCATCCCAGTTTGGTTTGGAAGTTTATCTGGCATGAAACGCAGCCCAGAGGGAGAGAG",
            "JJJJJJJJFJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA",
            0,
        ),
        (
            "K00169R:81:HNH35BBXX:7:1216:7050:23839",
            83,
            53,
            60,
            "124M",
            "AAAACAAAGCAAAGGGGTAACCTAGATGGGGGAAAAGATAAGAAGAGTGTTATTTGTGCCTGGTGCCATCCCAGTTTGGTTTGGAAGTTTATCTGGCATGAAACGCAGCCCAGAGGGAGAGAGA",
            "JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJAJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA",
            0,
        ),
    ]
    .into_iter()
    .map(|(qname, fl, p, mq, cig, seq, qual, nm)| {
        let data: Data = [(Tag::EDIT_DISTANCE, DataValue::from(nm))].into_iter().collect();
        build_real_rec(qname, fl, p, mq, cig, seq, qual, data)
    })
    .collect();
    m14_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
    let m14_bam = dir.path().join("seqc2_ffpe24h.bam");
    write_indexed_bam(&m14_bam, "chr12", m14_ref.len(), &m14_recs).unwrap();
    let m14_bed = dir.path().join("seqc2_ffpe24h.bed");
    std::fs::write(&m14_bed, "chr12\t50\t220\tFFPE_LOCUS\n").unwrap();
    let out_ffpe_ob = base_cmd()
        .arg("-G")
        .arg(&m14_fa)
        .arg("-b")
        .arg(&m14_bam)
        .args([
            "--preset",
            "wes",
            "--orientation-bias",
            "-r",
            "2",
            "-q",
            "5",
            "--vcf-min-depth",
            "4",
            "--threads=1",
        ])
        .arg(&m14_bed)
        .output()
        .unwrap();
    assert!(
        out_ffpe_ob.status.success(),
        "--preset wes --orientation-bias failed: {}",
        String::from_utf8_lossy(&out_ffpe_ob.stderr)
    );
    let ffpe_ob_vcf = String::from_utf8_lossy(&out_ffpe_ob.stdout);
    assert!(ffpe_ob_vcf.contains("##VarDictRustCompat=off\n##VarDictRustPreset=wes\n"));

    // 3b. Full 126-read SEQC2 FFX_IL_T_24h_1 FFPE deamination artifact locus (chr12:6983641 G>A,
    //     local pos 292 in chr12:6983350-6983820): verify bare `--orientation-bias`,
    //     custom `--orientation-bias=0.20:0.75:0.05`, `--orientation-bias=annotate`,
    //     first-wins `--orientation-bias=annotate --orientation-bias=0.20:0.75:0.05`,
    //     and invalid `--orientation-bias=bad` / `--orientation-bias=1.5:0.8:0.01`.
    {
        use std::io::Read as _;
        let fixture_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let gz_file = std::fs::File::open(&fixture_path)
            .unwrap_or_else(|e| panic!("open {}: {e}", fixture_path.display()));
        let mut decoder = flate2::read::GzDecoder::new(gz_file);
        let mut raw_tsv = String::new();
        decoder.read_to_string(&mut raw_tsv).unwrap();

        let mut ffpe_ref_seq = String::new();
        let mut ffpe_start1 = 0usize;
        let mut ffpe_sam_lines: Vec<&str> = Vec::new();
        for line in raw_tsv.lines() {
            if let Some(rest) = line.strip_prefix("REF\tseqc2_ffpe_6983641\t") {
                let parts: Vec<&str> = rest.split('\t').collect();
                ffpe_start1 = parts[1].parse().unwrap();
                ffpe_ref_seq = parts[3].to_string();
            } else if let Some(sam) = line.strip_prefix("SAM\tseqc2_ffpe_6983641\t") {
                ffpe_sam_lines.push(sam);
            }
        }
        assert_eq!(ffpe_sam_lines.len(), 126);
        let ffpe_full_fa = dir.path().join("seqc2_ffpe_full.fa");
        write_local_fasta(&ffpe_full_fa, "chr12", &ffpe_ref_seq);

        let offset = ffpe_start1 - 1;
        let ref_len = ffpe_ref_seq.len();
        let mut sam_doc = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr12\tLN:{ref_len}\n@RG\tID:FFX_IL_T_24h_1\tSM:FFX_IL_T_24h_1\n"
        );
        let mut shifted: Vec<(usize, String)> = ffpe_sam_lines
            .iter()
            .map(|&l| {
                let mut cols: Vec<String> = l.split('\t').map(str::to_string).collect();
                let pos_l = cols[3].parse::<usize>().unwrap() - offset;
                cols[3] = pos_l.to_string();
                let pnext_g: usize = cols[7].parse().unwrap_or(0);
                if pnext_g > 0 {
                    cols[7] = pnext_g.saturating_sub(offset).clamp(1, ref_len).to_string();
                }
                (pos_l, cols.join("\t"))
            })
            .collect();
        shifted.sort_by_key(|(p, _)| *p);
        for (_, r) in &shifted {
            sam_doc.push_str(r);
            sam_doc.push('\n');
        }
        let mut sam_rdr = noodles::sam::io::Reader::new(std::io::Cursor::new(sam_doc.into_bytes()));
        let sam_hdr = sam_rdr.read_header().unwrap();
        let full_recs: Vec<RecordBuf> = sam_rdr.record_bufs(&sam_hdr).map(|r| r.unwrap()).collect();
        let ffpe_full_bam = dir.path().join("seqc2_ffpe_full.bam");
        write_indexed_bam(&ffpe_full_bam, "chr12", ref_len, &full_recs).unwrap();
        let ffpe_full_bed = dir.path().join("seqc2_ffpe_full.bed");
        std::fs::write(&ffpe_full_bed, "chr12\t200\t360\tSEQC2_FFPE\n").unwrap();

        let run_ffpe_cli = |ob_flags: &[&str]| -> String {
            let out = base_cmd()
                .arg("-G")
                .arg(&ffpe_full_fa)
                .arg("-b")
                .arg(&ffpe_full_bam)
                .args([
                    "--preset",
                    "wes",
                    "--vcf-min-vd",
                    "2",
                    "-f",
                    "0.01",
                    "--threads=1",
                ])
                .args(ob_flags)
                .arg(&ffpe_full_bed)
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "FFPE CLI {ob_flags:?} failed: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            String::from_utf8_lossy(&out.stdout).into_owned()
        };

        // (i) Bare `--orientation-bias` (must NOT swallow trailing `ffpe_full_bed`!):
        let vcf_bare = run_ffpe_cli(&["--orientation-bias"]);
        assert!(vcf_bare.contains(
            r#"##FILTER=<ID=OrientationBias,Description="F1R2/F2R1 read-pair orientation artifact (AF < 0.10, SOB >= 0.80, OBP < 0.01)">"#
        ));
        let row_bare = vcf_bare
            .lines()
            .find(|l| l.starts_with("chr12\t292\t.\tG\tA\t"))
            .unwrap_or_else(|| {
                panic!("missing chr12:292 G>A in bare --orientation-bias:\n{vcf_bare}")
            });
        assert!(
            row_bare.split('\t').nth(6).unwrap_or("").contains("OrientationBias"),
            "bare --orientation-bias must stamp OrientationBias on SEQC2 FFPE artifact, got: {row_bare}"
        );
        assert!(row_bare.contains(";OBP="));
        assert!(row_bare.contains(";SOB="));
        assert!(row_bare.contains("\tGT:DP:VD:AD:AF:RD:ALD:F1R2:F2R1\t"));

        // (ii) Custom `--orientation-bias=0.20:0.75:0.05`:
        let vcf_custom = run_ffpe_cli(&["--orientation-bias=0.20:0.75:0.05"]);
        assert!(vcf_custom.contains(
            r#"##FILTER=<ID=OrientationBias,Description="F1R2/F2R1 read-pair orientation artifact (AF < 0.2, SOB >= 0.75, OBP < 0.05)">"#
        ));
        let row_custom = vcf_custom
            .lines()
            .find(|l| l.starts_with("chr12\t292\t.\tG\tA\t"))
            .unwrap();
        assert!(row_custom
            .split('\t')
            .nth(6)
            .unwrap_or("")
            .contains("OrientationBias"));

        // (iii) `--orientation-bias=annotate`: omits ##FILTER=<ID=OrientationBias,...> and never stamps OrientationBias!
        let vcf_ann = run_ffpe_cli(&["--orientation-bias=annotate"]);
        assert!(!vcf_ann.contains("##FILTER=<ID=OrientationBias"));
        assert!(vcf_ann.contains("##INFO=<ID=OBP,"));
        assert!(vcf_ann.contains("##FORMAT=<ID=F1R2,"));
        let row_ann = vcf_ann
            .lines()
            .find(|l| l.starts_with("chr12\t292\t.\tG\tA\t"))
            .unwrap();
        assert_eq!(row_ann.split('\t').nth(6), Some("PASS"));
        assert!(row_ann.contains(";OBP="));

        // (iv) First-wins `--orientation-bias=annotate --orientation-bias=0.20:0.75:0.05`:
        let vcf_first = run_ffpe_cli(&[
            "--orientation-bias=annotate",
            "--orientation-bias=0.20:0.75:0.05",
        ]);
        assert!(!vcf_first.contains("##FILTER=<ID=OrientationBias"));
        let row_first = vcf_first
            .lines()
            .find(|l| l.starts_with("chr12\t292\t.\tG\tA\t"))
            .unwrap();
        assert_eq!(row_first.split('\t').nth(6), Some("PASS"));

        // (v) Invalid `--orientation-bias=bad` and `--orientation-bias=1.5:0.8:0.01`:
        for bad_ob in ["--orientation-bias=bad", "--orientation-bias=1.5:0.8:0.01"] {
            let bad_res = base_cmd()
                .arg("-G")
                .arg(&ffpe_full_fa)
                .arg("-b")
                .arg(&ffpe_full_bam)
                .args(["--preset", "wes", bad_ob])
                .arg(&ffpe_full_bed)
                .output()
                .unwrap();
            assert!(
                !bad_res.status.success() && bad_res.status.code() != Some(101),
                "expected clean error on {bad_ob}, got status={:?}",
                bad_res.status
            );
            let bad_err = String::from_utf8_lossy(&bad_res.stderr);
            assert!(
                bad_err.contains("Invalid --orientation-bias"),
                "expected actionable error for {bad_ob}, got: {bad_err}"
            );
        }
    }

    // 4. Positive long-read presets (`--preset hifi` & `--preset ont`) on 200-bp regional sub-slice
    //    projections of real GIAB HG002 PacBio HiFi CCS (`chr20:10005601-10005800` -> local `1-200`)
    //    and GIAB HG008-T ONT R10.4.1 Dorado (`chr20:10302701-10302900` -> local `1-200`) alignments:
    let hifi_fa = dir.path().join("hg002_hifi.fa");
    let hifi_ref = "AGAATTCCGTGTTCTTCCTTCTTCCCAACTTGGCACCATAATACGCACGCTCCTCCTCCCCACCAAATTCATGCCTTTTATCAATCTCATTGGCATAATTACAAGGAGAAAATTTCATTTTAATTGTATTCATTTTATTTTAGAAAGGAGACTGAAACTCTGGAGGATTTATAAAAAATATTTACAAAGCTATGAAGTAT";
    write_local_fasta(&hifi_fa, "chr20", hifi_ref);
    let hifi_recs: Vec<RecordBuf> = [
        (
            "m84039_230928_213653_s3/69928698/ccs",
            16u16,
            1usize,
            60u8,
            "94=1X105=",
            "AGAATTCCGTGTTCTTCCTTCTTCCCAACTTGGCACCATAATACGCACGCTCCTCCTCCCCACCAAATTCATGCCTTTTATCAATCTCATTGGCGTAATTACAAGGAGAAAATTTCATTTTAATTGTATTCATTTTATTTTAGAAAGGAGACTGAAACTCTGGAGGATTTATAAAAAATATTTACAAAGCTATGAAGTAT",
            "<DI+I$+$<IDID<I277IDDIDDD2IDDIDI72DD7D<I7IID<$<DD<II7II2IDDI+<I2II<ID<2DDI$7DI22D+$7IDI7DIDI7DD2I<I7DDI2D+IDDII7ID<D<III2I+I<DIIIDDDI7<+7DDI7IDII2I22<DDIDII+DDDII7II7ID$$IDDIIII2DIII<I72D+DDIDDDIDD<7D",
            1i32,
        ),
        (
            "m84039_230928_213653_s3/172298468/ccs",
            0,
            1,
            60,
            "94=1X62=1X42=",
            "AGAATTCCGTGTTCTTCCTTCTTCCCAACTTGGCACCATAATACGCACGCTCCTCCTCCCCACCAAATTCATGCCTTTTATCAATCTCATTGGCGTAATTACAAGGAGAAAATTTCATTTTAATTGTATTCATTTTATTTTAGAAAGGAGACTGAAATTCTGGAGGATTTATAAAAAATATTTACAAAGCTATGAAGTAT",
            "ID2IDIIII7II<$IIDI7+D<I<II2IIIIIIIIDIIIIIDIIIIIIIIIIIIIII<IIIIII2IIII+D+27IIIIIIIIIIIIIIIDI<I7DIIIDIIIII+I<DIIID<IIIIDIIIDIIIIII7IIDIIIID<IIIIIIIIIIIIIDII2II<IDIIII2II<IIII+IIIII2IIIIIIDIIIII<$DIIII<<",
            2,
        ),
    ]
    .into_iter()
    .map(|(qname, fl, p, mq, cig, seq, qual, nm)| {
        let data: Data = [(Tag::EDIT_DISTANCE, DataValue::from(nm))].into_iter().collect();
        build_real_rec(qname, fl, p, mq, cig, seq, qual, data)
    })
    .collect();
    let hifi_bam = dir.path().join("hg002_hifi.bam");
    write_indexed_bam(&hifi_bam, "chr20", hifi_ref.len(), &hifi_recs).unwrap();
    let lr_bed = dir.path().join("lr_chr20.bed");
    std::fs::write(&lr_bed, "chr20\t0\t200\tHG002_LR\n").unwrap();

    let out_hifi_hdr = base_cmd()
        .arg("-G")
        .arg(&hifi_fa)
        .arg("-b")
        .arg(&hifi_bam)
        .args(["--preset", "hifi", "--threads=1"])
        .arg(&lr_bed)
        .output()
        .unwrap();
    assert!(
        out_hifi_hdr.status.success(),
        "--preset hifi failed: {}",
        String::from_utf8_lossy(&out_hifi_hdr.stderr)
    );
    let hifi_hdr_vcf = String::from_utf8_lossy(&out_hifi_hdr.stdout);
    assert!(hifi_hdr_vcf
        .contains("##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n##VarDictRustPreset=hifi\n"));
    for tag in ["f0.1", "d6", "v3", "q20", "Q20"] {
        assert!(
            hifi_hdr_vcf.contains(&format!("##FILTER=<ID={tag},")),
            "missing {tag} in --preset hifi VCF:\n{hifi_hdr_vcf}"
        );
    }
    assert!(
        !hifi_hdr_vcf.contains("##FILTER=<ID=NM"),
        "--preset hifi must keep vcf_max_nm == None unless --vcf-max-nm is passed:\n{hifi_hdr_vcf}"
    );
    let out_hifi_explicit_nm = base_cmd()
        .arg("-G")
        .arg(&hifi_fa)
        .arg("-b")
        .arg(&hifi_bam)
        .args(["--preset", "hifi", "--vcf-max-nm", "40", "--threads=1"])
        .arg(&lr_bed)
        .output()
        .unwrap();
    assert!(out_hifi_explicit_nm.status.success());
    assert!(
        String::from_utf8_lossy(&out_hifi_explicit_nm.stdout).contains("##FILTER=<ID=NM40,"),
        "explicit --vcf-max-nm 40 must re-enable ##FILTER=<ID=NM40, on --preset hifi"
    );

    let out_hifi_call = base_cmd()
        .arg("-G")
        .arg(&hifi_fa)
        .arg("-b")
        .arg(&hifi_bam)
        .args([
            "--preset",
            "hifi",
            "-r",
            "2",
            "--vcf-min-depth",
            "2",
            "--threads=1",
        ])
        .arg(&lr_bed)
        .output()
        .unwrap();
    assert!(out_hifi_call.status.success());
    let hifi_call_vcf = String::from_utf8_lossy(&out_hifi_call.stdout);
    assert!(
        hifi_call_vcf
            .lines()
            .any(|l| l.starts_with("chr20\t95\t.\tA\tG\t") && l.contains("\tPASS\t")),
        "expected PASS at chr20:95 A>G on GIAB HG002 HiFi CCS reads:\n{hifi_call_vcf}"
    );

    // 200-bp regional sub-slice projection of real GIAB HG008-T ONT R10.4.1 Dorado reads (`chr20:10302701-10302900` -> local `1-200`):
    let ont_fa = dir.path().join("hg008_ont.fa");
    let ont_ref = "TAAAGTCCTACAGCATATAAGTAGGGTGATCATAGGGGCATTCTCCAAATACCAGGAAGACATCTACAAGGAGATTCCAGACTTTTTTTTTTTTTTAAAAGAAGCTAATTCTTTTATATAATAAAGGGGCAGTACTTTCTGTGTCAAATATTGCATGGGGTGGAATTTTCATATGCTTCAGAAGTAAGTTAGGTGGAAAT";
    write_local_fasta(&ont_fa, "chr20", ont_ref);
    let ont_recs: Vec<RecordBuf> = [
        (
            "f4d38a2e-b87f-4212-a129-1018a6d7099f",
            0u16,
            1usize,
            60u8,
            "59=1D36=1X103=",
            "TAAAGTCCTACAGCATATAAGTAGGGTGATCATAGGGGCATTCTCCAAATACCAGGAAGCATCTACAAGGAGATTCCAGACTTTTTTTTTTTTTTTAAAGAAGCTAATTCTTTTATATAATAAAGGGGCAGTACTTTCTGTGTCAAATATTGCATGGGGTGGAATTTTCATATGCTTCAGAAGTAAGTTAGGTGGAAAT",
            "9IHDKLLSHRSHFMKSGHJPSHESLGMSLFQJH?==>=;CA=33333:C:+**()4///...-///077:ELSIFDKIEDEC:=8:DLGSSSSSHJFFMHJSHSSNKJSJGIHSMJJHJGSGJKJSKSHQEEEECFIHJLGGKBAAB3=<3/.-.,,,//5455689;;?ABBGIDGLDJHGEKKSEGFGFHSKSPSIE",
            2i32,
        ),
        (
            "051e59fa-bad3-4b62-bcfa-d485777e0bad",
            0,
            1,
            60,
            "82=1I14=1X103=",
            "TAAAGTCCTACAGCATATAAGTAGGGTGATCATAGGGGCATTCTCCAAATACCAGGAAGACATCTACAAGGAGATTCCAGACTTTTTTTTTTTTTTTTAAAGAAGCTAATTCTTTTATATAATAAAGGGGCAGTACTTTCTGTGTCAAATATTGCATGGGGTGGAATTTTCATATGCTTCAGAAGTAAGTTAGGTGGAAAT",
            "GMSIGSRSHJJMSKJSNISSHGSIHJHHOKSGD98888ACBB87677<AIHDDCCGMLPHMJNJSPKHIHSIFJPLHOGGEFB7897;?ACCFGEEGSDSMHIFJLOKGSIISKISGDIRRPKPMHHSSIHGOFFSHIFFIMLNGKHFHSMJHISSSSFSSGMSLGFSIHISHGKIKMIFEHJHGKIMHFQIGSSQSSJPS",
            2,
        ),
    ]
    .into_iter()
    .map(|(qname, fl, p, mq, cig, seq, qual, nm)| {
        let data: Data = [(Tag::EDIT_DISTANCE, DataValue::from(nm))].into_iter().collect();
        build_real_rec(qname, fl, p, mq, cig, seq, qual, data)
    })
    .collect();
    let ont_bam = dir.path().join("hg008_ont.bam");
    write_indexed_bam(&ont_bam, "chr20", ont_ref.len(), &ont_recs).unwrap();

    let out_ont_hdr = base_cmd()
        .arg("-G")
        .arg(&ont_fa)
        .arg("-b")
        .arg(&ont_bam)
        .args(["--preset", "ont", "--threads=1"])
        .arg(&lr_bed)
        .output()
        .unwrap();
    assert!(
        out_ont_hdr.status.success(),
        "--preset ont failed: {}",
        String::from_utf8_lossy(&out_ont_hdr.stderr)
    );
    let ont_hdr_vcf = String::from_utf8_lossy(&out_ont_hdr.stdout);
    assert!(ont_hdr_vcf
        .contains("##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n##VarDictRustPreset=ont\n"));
    for tag in ["f0.15", "d8", "v4", "q12", "Q15", "MSI16"] {
        assert!(
            ont_hdr_vcf.contains(&format!("##FILTER=<ID={tag},")),
            "missing {tag} in --preset ont VCF:\n{ont_hdr_vcf}"
        );
    }
    assert!(
        !ont_hdr_vcf.contains("##FILTER=<ID=NM"),
        "--preset ont must keep vcf_max_nm == None unless --vcf-max-nm is passed:\n{ont_hdr_vcf}"
    );

    let out_ont_call = base_cmd()
        .arg("-G")
        .arg(&ont_fa)
        .arg("-b")
        .arg(&ont_bam)
        .args([
            "--preset",
            "ont",
            "-r",
            "2",
            "--vcf-min-depth",
            "2",
            "--threads=1",
        ])
        .arg(&lr_bed)
        .output()
        .unwrap();
    assert!(out_ont_call.status.success());
    let ont_call_vcf = String::from_utf8_lossy(&out_ont_call.stdout);
    assert!(
        ont_call_vcf
            .lines()
            .any(|l| l.starts_with("chr20\t97\t.\tA\tT\t") && l.contains("\tPASS\t")),
        "expected PASS at chr20:97 A>T on GIAB HG008-T ONT R10.4.1 Dorado sub-slice:\n{ont_call_vcf}"
    );

    // 5. Process-level rejection cases (non-zero exit, never panic code 101)
    for bad_args in [
        vec![
            "--preset",
            "unknown",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ],
        vec![
            "--preset",
            "wgs\n",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ],
        vec!["--preset", "-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10"],
        vec![
            "-preset",
            "wgs",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ],
        vec![
            "-orientation-bias",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ],
        vec![
            "--preset",
            "wgs",
            "--parity",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ],
        vec![
            "--preset",
            "hifi",
            "--compat=vardictjava",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ],
        vec![
            "--preset",
            "ont",
            "-sp",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "targets.bed",
        ],
        vec![
            "--preset",
            "wgs",
            "--preset",
            "wes",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ],
        vec![
            "--preset",
            "amplicon",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ],
        vec![
            "--preset",
            "amplicon",
            "-i",
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "panel8.bed",
        ],
    ] {
        let res = base_cmd().args(&bad_args).output().unwrap();
        assert!(
            !res.status.success() && res.status.code() != Some(101),
            "expected clean non-zero exit for {bad_args:?}, got status={:?}, stderr={}",
            res.status,
            String::from_utf8_lossy(&res.stderr)
        );
    }

    // 6. Subprocess --completions bash|zsh|fish and --manpage include --preset hifi|ont, --orientation-bias, --noise-model & --methylation
    for shell in ["bash", "zsh", "fish"] {
        let comp = base_cmd().args(["--completions", shell]).output().unwrap();
        assert!(comp.status.success());
        let txt = String::from_utf8_lossy(&comp.stdout);
        for tok in [
            "preset",
            "ctdna",
            "hifi",
            "ont",
            "ultima",
            "orientation-bias",
            "noise-model",
            "methylation",
        ] {
            assert!(txt.contains(tok), "{shell} completions missing '{tok}'");
        }
    }
    let man = base_cmd().arg("--manpage").output().unwrap();
    assert!(man.status.success());
    let man_out = String::from_utf8_lossy(&man.stdout);
    assert!(man_out.contains("\\-\\-preset <PRESET>"));
    assert!(man_out.contains("\\-\\-orientation\\-bias"));
    assert!(man_out.contains("\\-\\-noise\\-model"));
    assert!(man_out.contains("\\-\\-methylation"));
}

/// Real-data provenance: NIST GIAB `HG002` PacBio Revio HiFi `hg002_hifi_asm_10020969`
/// (`chr20:10020969 C>A` cis-CpG ASM + `chr20:10021810` poly-T stutter) verifying subprocess CLI
/// wiring of `--noise-model[=MAX_ERRP|annotate|off]` and `--methylation` across `vardictrust`.
#[test]
fn cli_noise_model_and_methylation_subprocess_e2e_and_parity_silence() {
    use std::io::Read as _;

    let dir = tempfile::TempDir::new().expect("tempdir");
    let gz_path = workspace_root().join("fixtures/v120/v120_real_loci.tsv.gz");
    let mut decoder = flate2::read::GzDecoder::new(std::fs::File::open(&gz_path).unwrap());
    let mut tsv = String::new();
    decoder.read_to_string(&mut tsv).unwrap();

    let mut ref_start1 = 0usize;
    let mut ref_seq = String::new();
    let mut sams: Vec<String> = Vec::new();
    for line in tsv.lines() {
        if let Some(rest) = line.strip_prefix("REF\thg002_hifi_asm_10020969\t") {
            let mut it = rest.split('\t');
            let _chr = it.next().unwrap();
            ref_start1 = it.next().unwrap().parse().unwrap();
            let _ref_end1 = it.next().unwrap();
            ref_seq = it.next().unwrap().to_string();
        } else if let Some(rest) = line.strip_prefix("SAM\thg002_hifi_asm_10020969\t") {
            sams.push(rest.to_string());
        }
    }
    assert!(!ref_seq.is_empty() && sams.len() == 15);

    let fa_path = dir.path().join("asm_cli.fa");
    let fai_path = dir.path().join("asm_cli.fa.fai");
    std::fs::write(&fa_path, format!(">chr20\n{ref_seq}\n")).unwrap();
    std::fs::write(
        &fai_path,
        format!(
            "chr20\t{}\t7\t{}\t{}\n",
            ref_seq.len(),
            ref_seq.len(),
            ref_seq.len() + 1
        ),
    )
    .unwrap();

    // Shift SAM records to local coordinates 1..=ref_seq.len() and write indexed BAM via noodles
    let shift = ref_start1 - 1;
    let mut sam_txt = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20\tLN:{}\n",
        ref_seq.len()
    );
    let mut shifted_rows: Vec<(usize, String)> = Vec::new();
    for s in &sams {
        let mut cols: Vec<String> = s.split('\t').map(String::from).collect();
        let orig_pos: usize = cols[3].parse().unwrap();
        let new_pos = orig_pos - shift;
        cols[3] = new_pos.to_string();
        if cols[6] == "=" || cols[6] == "chr20" {
            if let Ok(pnext) = cols[7].parse::<usize>() {
                if pnext > shift {
                    cols[7] = (pnext - shift).to_string();
                }
            }
        }
        shifted_rows.push((new_pos, cols.join("\t")));
    }
    shifted_rows.sort_by_key(|(p, _)| *p);
    for (_, row) in &shifted_rows {
        sam_txt.push_str(row);
        sam_txt.push('\n');
    }

    let bam_path = dir.path().join("asm_cli.bam");
    {
        use noodles::sam;
        let mut sam_reader = sam::io::Reader::new(std::io::Cursor::new(sam_txt.as_bytes()));
        let header = sam_reader.read_header().unwrap();
        let recs: Vec<sam::alignment::record_buf::RecordBuf> = sam_reader
            .record_bufs(&header)
            .map(|r| r.unwrap())
            .collect();
        write_indexed_bam(&bam_path, "chr20", ref_seq.len(), &recs).unwrap();
    }

    let local_snv = 10_020_969usize - shift;
    let reg = format!("chr20:{}-{}", local_snv - 25, local_snv + 25);

    // 1. Default `--compat=vardictjava` run emits ZERO ERRP/PolymerNoise/DMETH/METH headers or tags
    let parity_out = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&bam_path)
        .args(["-R", &reg, "-m", "200", "-th", "1"])
        .output()
        .unwrap();
    assert!(parity_out.status.success());
    let parity_vcf = String::from_utf8(parity_out.stdout).unwrap();
    for forbidden in [
        "ID=ERRP,",
        "ID=PolymerNoise,",
        "ID=DMETH,",
        "ID=METH,",
        "ID=PS,",
        "ID=HapBias,",
        ";ERRP=",
        ";DMETH=",
    ] {
        assert!(!parity_vcf.contains(forbidden), "parity leaked {forbidden}");
    }

    // 2. `--preset hifi --methylation` enables BOTH default `noise_model` (`ERRP` + `PolymerNoise`) and `METH`/`DMETH`!
    let hifi_out = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&bam_path)
        .args(["-R", &reg, "--preset", "hifi", "--methylation", "-th", "1"])
        .output()
        .unwrap();
    assert!(
        hifi_out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&hifi_out.stderr)
    );
    let hifi_vcf = String::from_utf8(hifi_out.stdout).unwrap();
    assert!(hifi_vcf.contains("##INFO=<ID=ERRP,Number=1,Type=Float,"));
    assert!(hifi_vcf.contains("##FILTER=<ID=PolymerNoise,Description=\"Repeat-unit polymer stutter artifact (ERRP >= 0.005)\">"));
    assert!(hifi_vcf.contains("##INFO=<ID=DMETH,Number=1,Type=Float,"));
    assert!(hifi_vcf.contains("##FORMAT=<ID=METH,Number=R,Type=Float,"));
    assert!(hifi_vcf
        .contains("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set identifier\">"));
    assert!(hifi_vcf.contains(";DMETH=-0.37;ERRP=0\t"));
    assert!(hifi_vcf.contains("\tGT:DP:VD:AD:AF:RD:ALD:METH:PS\t1|0:"));
    assert!(hifi_vcf.contains(":0.7483,0.3783:8903002\n"));

    // 3. `--preset hifi --noise-model=annotate` omits `##FILTER=<ID=PolymerNoise,...>`, and `--noise-model=off` omits `ERRP` too!
    let ann_out = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&bam_path)
        .args([
            "-R",
            &reg,
            "--preset",
            "hifi",
            "--noise-model=annotate",
            "-th",
            "1",
        ])
        .output()
        .unwrap();
    assert!(ann_out.status.success());
    let ann_vcf = String::from_utf8(ann_out.stdout).unwrap();
    assert!(ann_vcf.contains("##INFO=<ID=ERRP,Number=1,Type=Float,"));
    assert!(!ann_vcf.contains("##FILTER=<ID=PolymerNoise,"));

    let off_out = base_cmd()
        .arg("-G")
        .arg(&fa_path)
        .arg("-b")
        .arg(&bam_path)
        .args([
            "-R",
            &reg,
            "--preset",
            "hifi",
            "--noise-model=off",
            "-th",
            "1",
        ])
        .output()
        .unwrap();
    assert!(off_out.status.success());
    let off_vcf = String::from_utf8(off_out.stdout).unwrap();
    assert!(!off_vcf.contains("ID=ERRP,"));
    assert!(!off_vcf.contains("ID=PolymerNoise,"));
    assert!(!off_vcf.contains(";ERRP="));

    // 4. Invalid `--noise-model` values and single-dash `-noise-model` / `-methylation` fail cleanly (no panic)
    for bad in [
        "--noise-model=bad",
        "--noise-model=-0.1",
        "--noise-model=1.5",
        "-noise-model",
        "-methylation",
    ] {
        let bad_run = base_cmd()
            .arg("-G")
            .arg(&fa_path)
            .arg("-b")
            .arg(&bam_path)
            .args(["-R", &reg, bad])
            .output()
            .unwrap();
        assert!(
            !bad_run.status.success() && bad_run.status.code() != Some(101),
            "expected clean error on {bad}"
        );
    }
}

/// Real-data provenance: CRISPR-DS *TP53* R248Q duplex slice (`tp53_r248q`, `SRR6109255`,
/// `chr17:7673791-7674433`) and FDA SEQC2 24h FFPE WES slice (`seqc2_ffpe_6983641`,
/// `FFX_IL_T_24h_1`, `chr12:6983350-6983820`) from `fixtures/v120/v120_real_loci.tsv.gz`,
/// verifying subprocess CLI wiring of `--hotspot[=<FILE|builtin>[:MIN_AF:MIN_VD]]`,
/// `--compat=v1.1|v1.2|off`, and `--orientation-bias=learn[:MAX_FDR]|off`.
#[test]
fn v120_pr3_cli_hotspot_compat_pins_and_learned_ob_subprocess_e2e() {
    use noodles::sam;
    use std::io::Read as _;

    let dir = tempfile::TempDir::new().expect("tempdir");
    let gz_path = workspace_root().join("fixtures/v120/v120_real_loci.tsv.gz");
    let mut decoder = flate2::read::GzDecoder::new(std::fs::File::open(&gz_path).unwrap());
    let mut tsv = String::new();
    decoder.read_to_string(&mut tsv).unwrap();

    // 1. Load real `tp53_r248q` duplex slice (`chr17:7673791-7674433`, somatic allele at 7674109 G>A -> local 319 G>A)
    let mut tp53_start1 = 0usize;
    let mut tp53_ref = String::new();
    let mut tp53_t_sams: Vec<String> = Vec::new();
    let mut tp53_n_sams: Vec<String> = Vec::new();
    let mut ffpe_start1 = 0usize;
    let mut ffpe_ref = String::new();
    let mut ffpe_sams: Vec<String> = Vec::new();
    for line in tsv.lines() {
        if let Some(rest) = line.strip_prefix("REF\ttp53_r248q\t") {
            let parts: Vec<&str> = rest.split('\t').collect();
            tp53_start1 = parts[1].parse().unwrap();
            tp53_ref = parts[3].to_string();
        } else if let Some(sam_row) = line.strip_prefix("SAM\ttp53_r248q_tumor\t") {
            tp53_t_sams.push(sam_row.to_string());
        } else if let Some(sam_row) = line.strip_prefix("SAM\ttp53_r248q_normal\t") {
            tp53_n_sams.push(sam_row.to_string());
        } else if let Some(rest) = line.strip_prefix("REF\tseqc2_ffpe_6983641\t") {
            let parts: Vec<&str> = rest.split('\t').collect();
            ffpe_start1 = parts[1].parse().unwrap();
            ffpe_ref = parts[3].to_string();
        } else if let Some(sam_row) = line.strip_prefix("SAM\tseqc2_ffpe_6983641\t") {
            ffpe_sams.push(sam_row.to_string());
        }
    }
    assert!(!tp53_ref.is_empty() && !tp53_t_sams.is_empty() && !tp53_n_sams.is_empty());
    assert!(!ffpe_ref.is_empty() && ffpe_sams.len() == 126);

    let tp53_fa = dir.path().join("tp53_local.fa");
    std::fs::write(&tp53_fa, format!(">chr17\n{tp53_ref}\n")).unwrap();
    std::fs::write(
        dir.path().join("tp53_local.fa.fai"),
        format!(
            "chr17\t{}\t7\t{}\t{}\n",
            tp53_ref.len(),
            tp53_ref.len(),
            tp53_ref.len() + 1
        ),
    )
    .unwrap();

    let tp53_shift = tp53_start1 - 1;
    let local_tp53_snv = 7_674_109usize - tp53_shift; // 319 G>A
    let shift_tp53_rows = |rows: &[String]| -> String {
        let mut doc = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{}\n",
            tp53_ref.len()
        );
        let mut shifted: Vec<(usize, String)> = rows
            .iter()
            .map(|s| {
                let mut cols: Vec<String> = s.split('\t').map(String::from).collect();
                let pos_l = cols[3].parse::<usize>().unwrap() - tp53_shift;
                cols[3] = pos_l.to_string();
                if let Ok(pnext) = cols[7].parse::<usize>() {
                    if pnext > tp53_shift {
                        cols[7] = (pnext - tp53_shift).clamp(1, tp53_ref.len()).to_string();
                    }
                }
                (pos_l, cols.join("\t"))
            })
            .collect();
        shifted.sort_by_key(|(p, _)| *p);
        for (_, r) in &shifted {
            doc.push_str(r);
            doc.push('\n');
        }
        doc
    };

    let tp53_bam = dir.path().join("tp53_local.bam");
    let tp53_vd1_bam = dir.path().join("tp53_vd1_duplex.bam");
    {
        let t_doc = shift_tp53_rows(&tp53_t_sams);
        let mut rdr = sam::io::Reader::new(std::io::Cursor::new(t_doc.as_bytes()));
        let hdr = rdr.read_header().unwrap();
        let t_recs: Vec<sam::alignment::record_buf::RecordBuf> =
            rdr.record_bufs(&hdr).map(|r| r.unwrap()).collect();
        write_indexed_bam(&tp53_bam, "chr17", tp53_ref.len(), &t_recs).unwrap();

        // Build real `VD=1` per-base duplex-confirmed (`ad:B:S` + `bd:B:S`) BAM keeping 1 PF1 alt molecule + 3 B7 WT molecules
        let n_doc = shift_tp53_rows(&tp53_n_sams);
        let mut nrdr = sam::io::Reader::new(std::io::Cursor::new(n_doc.as_bytes()));
        let nhdr = nrdr.read_header().unwrap();
        let mut vd1_recs: Vec<sam::alignment::record_buf::RecordBuf> =
            nrdr.record_bufs(&nhdr).map(|r| r.unwrap()).collect();
        let mut pf1_pair_reads = 0usize;
        for rec in t_recs {
            if rec.name().map(|n| -> &[u8] { n.as_ref() }) == Some(b"PF1:54791".as_slice()) {
                pf1_pair_reads += 1;
                vd1_recs.push(rec);
            }
        }
        assert_eq!(pf1_pair_reads, 2);
        vd1_recs.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_indexed_bam(&tp53_vd1_bam, "chr17", tp53_ref.len(), &vd1_recs).unwrap();
    }

    let tp53_reg = format!("chr17:{}-{}", local_tp53_snv - 30, local_tp53_snv + 30);

    // 1a. `--compat=v1.1` vs `--compat=v1.2` header & switch pinning on real `tp53_r248q`
    let v11_out = base_cmd()
        .arg("-G")
        .arg(&tp53_fa)
        .arg("-b")
        .arg(&tp53_bam)
        .args(["-R", &tp53_reg, "--compat=v1.1", "-f", "0.001", "-th", "1"])
        .output()
        .unwrap();
    assert!(v11_out.status.success());
    let v11_vcf = String::from_utf8(v11_out.stdout).unwrap();
    assert!(v11_vcf.contains("##VarDictRustCompat=v1.1\n"));
    assert!(!v11_vcf.contains("##VarDictRustCompat=off\n"));
    assert!(
        !v11_vcf.contains(";END="),
        "v1.1 includes Switch 31 omit_nonsv_vcf_end"
    );
    assert!(
        v11_vcf.contains(";PSTD=1;"),
        "v1.1 must preserve binary PSTD=1 (Switch 48 is v1.2+):\n{v11_vcf}"
    );

    let v12_out = base_cmd()
        .arg("-G")
        .arg(&tp53_fa)
        .arg("-b")
        .arg(&tp53_bam)
        .args(["-R", &tp53_reg, "--compat=v1.2", "-f", "0.001", "-th", "1"])
        .output()
        .unwrap();
    assert!(v12_out.status.success());
    let v12_vcf = String::from_utf8(v12_out.stdout).unwrap();
    assert!(v12_vcf.contains("##VarDictRustCompat=v1.2\n"));
    assert!(
        !v12_vcf.contains(";PSTD=1;"),
        "v1.2 must enable Switch 48 continuous PSTD:\n{v12_vcf}"
    );

    let v13_out = base_cmd()
        .arg("-G")
        .arg(&tp53_fa)
        .arg("-b")
        .arg(&tp53_bam)
        .args(["-R", &tp53_reg, "--compat=v1.3", "-f", "0.001", "-th", "1"])
        .output()
        .unwrap();
    assert!(v13_out.status.success());
    let v13_vcf = String::from_utf8(v13_out.stdout).unwrap();
    assert!(v13_vcf.contains("##VarDictRustCompat=v1.3\n"));
    assert!(!v13_vcf.contains("##VarDictRustCompat=off\n"));

    // 1b. `--hotspot=<custom.vcf>` Policy B rescues per-base duplex `VD=1` TP53 SNV with `PASS` + `INFO/HOTSPOT`
    let hs_vcf_path = dir.path().join("custom_tp53_hotspot.vcf");
    let hs_vcf_body = format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr17\t{local_tp53_snv}\t.\tG\tA\t.\t.\t.\n"
    );
    std::fs::write(&hs_vcf_path, &hs_vcf_body).unwrap();

    let hs_arg = format!("--hotspot={}", hs_vcf_path.display());
    let hs_out = base_cmd()
        .arg("-G")
        .arg(&tp53_fa)
        .arg("-b")
        .arg(&tp53_vd1_bam)
        .args([
            "-R",
            &tp53_reg,
            "--preset",
            "ctdna",
            "--vcf-min-depth",
            "4",
            &hs_arg,
            "-th",
            "1",
        ])
        .output()
        .unwrap();
    assert!(
        hs_out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&hs_out.stderr)
    );
    let hs_vcf = String::from_utf8(hs_out.stdout).unwrap();
    assert!(hs_vcf.contains("##INFO=<ID=HOTSPOT,Number=0,Type=Flag,"));
    let r248q_row = hs_vcf
        .lines()
        .find(|l| l.starts_with(&format!("chr17\t{local_tp53_snv}\t.\tG\tA\t")))
        .unwrap_or_else(|| panic!("expected VD=1 duplex TP53 SNV rescue:\n{hs_vcf}"));
    assert_eq!(r248q_row.split('\t').nth(6), Some("PASS"));
    assert!(
        r248q_row.contains(";HOTSPOT") || r248q_row.contains("\tHOTSPOT;"),
        "expected INFO/HOTSPOT flag on rescued R248Q: {r248q_row}"
    );

    // Input-collision guard: `--output <custom_hotspot.vcf>` must fail fast without clobbering `<custom_hotspot.vcf>`
    let collide_out = base_cmd()
        .arg("-G")
        .arg(&tp53_fa)
        .arg("-b")
        .arg(&tp53_vd1_bam)
        .args(["-R", &tp53_reg, "--preset", "ctdna", &hs_arg, "--output"])
        .arg(&hs_vcf_path)
        .output()
        .unwrap();
    assert!(!collide_out.status.success());
    assert_eq!(
        std::fs::read_to_string(&hs_vcf_path).unwrap(),
        hs_vcf_body,
        "custom --hotspot file must never be truncated on --output collision"
    );

    // `--hotspot=builtin`, `=builtin-solid`, and `=builtin-heme` on partial 1-contig FASTA fail cleanly
    for hs_mode in [
        "--hotspot=builtin",
        "--hotspot=builtin-solid",
        "--hotspot=builtin-heme",
    ] {
        let builtin_partial = base_cmd()
            .arg("-G")
            .arg(&tp53_fa)
            .arg("-b")
            .arg(&tp53_vd1_bam)
            .args(["-R", &tp53_reg, "--preset", "ctdna", hs_mode])
            .output()
            .unwrap();
        assert!(!builtin_partial.status.success() && builtin_partial.status.code() != Some(101));
        assert!(
            String::from_utf8_lossy(&builtin_partial.stderr)
                .contains("--hotspot=builtin rejected reference contig 'chr17'"),
            "got stderr for {hs_mode}: {}",
            String::from_utf8_lossy(&builtin_partial.stderr)
        );
    }

    // 2. `--preset wes` default `Learned` (`NetAsym12`) vs `--orientation-bias=off` on real SEQC2 24h FFPE
    let ffpe_fa = dir.path().join("ffpe_local.fa");
    std::fs::write(&ffpe_fa, format!(">chr12\n{ffpe_ref}\n")).unwrap();
    std::fs::write(
        dir.path().join("ffpe_local.fa.fai"),
        format!(
            "chr12\t{}\t7\t{}\t{}\n",
            ffpe_ref.len(),
            ffpe_ref.len(),
            ffpe_ref.len() + 1
        ),
    )
    .unwrap();
    let ffpe_shift = ffpe_start1 - 1;
    let mut ffpe_sam_doc = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr12\tLN:{}\n",
        ffpe_ref.len()
    );
    let mut ffpe_shifted: Vec<(usize, String)> = ffpe_sams
        .iter()
        .map(|s| {
            let mut cols: Vec<String> = s.split('\t').map(String::from).collect();
            let pos_l = cols[3].parse::<usize>().unwrap() - ffpe_shift;
            cols[3] = pos_l.to_string();
            if let Ok(pnext) = cols[7].parse::<usize>() {
                if pnext > 0 {
                    cols[7] = pnext
                        .saturating_sub(ffpe_shift)
                        .clamp(1, ffpe_ref.len())
                        .to_string();
                }
            }
            (pos_l, cols.join("\t"))
        })
        .collect();
    ffpe_shifted.sort_by_key(|(p, _)| *p);
    for (_, r) in &ffpe_shifted {
        ffpe_sam_doc.push_str(r);
        ffpe_sam_doc.push('\n');
    }
    let ffpe_bam = dir.path().join("ffpe_local.bam");
    {
        let mut rdr = sam::io::Reader::new(std::io::Cursor::new(ffpe_sam_doc.as_bytes()));
        let hdr = rdr.read_header().unwrap();
        let recs: Vec<sam::alignment::record_buf::RecordBuf> =
            rdr.record_bufs(&hdr).map(|r| r.unwrap()).collect();
        write_indexed_bam(&ffpe_bam, "chr12", ffpe_ref.len(), &recs).unwrap();
    }
    let ffpe_bed = dir.path().join("ffpe_local.bed");
    std::fs::write(&ffpe_bed, "chr12\t200\t360\tSEQC2_FFPE\n").unwrap();

    let wes_learn_out = base_cmd()
        .arg("-G")
        .arg(&ffpe_fa)
        .arg("-b")
        .arg(&ffpe_bam)
        .args([
            "--preset",
            "wes",
            "--compat=v1.2",
            "--vcf-min-vd",
            "2",
            "-f",
            "0.01",
            "-th",
            "1",
        ])
        .arg(&ffpe_bed)
        .output()
        .unwrap();
    assert!(wes_learn_out.status.success());
    let wes_learn_vcf = String::from_utf8(wes_learn_out.stdout).unwrap();
    assert!(wes_learn_vcf.contains("##VarDictRustCompat=v1.2\n##VarDictRustPreset=wes\n##VarDictRustOrientationPrior=model=NetAsym12;"));
    assert!(wes_learn_vcf.contains(
        r#"##FILTER=<ID=OrientationBias,Description="Sample-adaptive NetAsym 12-channel MAP EM read-pair orientation artifact (OBP < 0.05)">"#
    ));

    let wes_ob_off_out = base_cmd()
        .arg("-G")
        .arg(&ffpe_fa)
        .arg("-b")
        .arg(&ffpe_bam)
        .args([
            "--preset",
            "wes",
            "--orientation-bias=off",
            "--vcf-min-vd",
            "2",
            "-f",
            "0.01",
            "-th",
            "1",
        ])
        .arg(&ffpe_bed)
        .output()
        .unwrap();
    assert!(wes_ob_off_out.status.success());
    let wes_ob_off_vcf = String::from_utf8(wes_ob_off_out.stdout).unwrap();
    assert!(!wes_ob_off_vcf.contains("VarDictRustOrientationPrior"));
    assert!(!wes_ob_off_vcf.contains("ID=OrientationBias,"));
    assert!(!wes_ob_off_vcf.contains("ID=OBP,"));
    assert!(!wes_ob_off_vcf.contains("ID=F1R2,"));

    // 3. Negative CLI flag combinations exit cleanly (non-zero, != 101)
    for bad_argv in [
        &["-hotspot", "-R", "chr17:400-460"][..],
        &["--hotspot=builtin-solid:0.01", "-R", "chr17:400-460"][..],
        &["--hotspot=builtin-heme:bad:1", "-R", "chr17:400-460"][..],
        &["--compat=v1.1", "--compat=v1.2", "-R", "chr17:400-460"][..],
        &["--parity", "--compat=v1.2", "-R", "chr17:400-460"][..],
        &["--orientation-bias=learn:1.5", "-R", "chr17:400-460"][..],
    ] {
        let bad_res = base_cmd()
            .arg("-G")
            .arg(&tp53_fa)
            .arg("-b")
            .arg(&tp53_bam)
            .args(bad_argv)
            .output()
            .unwrap();
        assert!(
            !bad_res.status.success() && bad_res.status.code() != Some(101),
            "expected clean error on {bad_argv:?}"
        );
    }
}

/// Real-data provenance:
/// - `L861Q.bam` on `hg19.fa` (`chr7:55259400-55259600`);
/// - `NA21144.chrom11.INV5Disc.bam` on `hs38DH.fa` (`11:57970876-57971275`).
#[test]
fn sv_graph_full_and_bare_sv_fail_fast_with_pr3_and_default_off_byte_identical() {
    ensure_fastas_converted();
    let droot = data_root();
    let bam_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
    let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let l861q_bam = bam_dir.join("L861Q.bam");
    let ref_hs38dh = droot.join("VarDictJava/testdata/fastas/hs38DH.fa");
    let inv5_bam = bam_dir.join("NA21144.chrom11.INV5Disc.bam");

    // 1. Default omitted --sv == explicit --compat=vardictjava byte-for-byte with zero ##VarDictRustSv.
    let out_omitted = base_cmd()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&l861q_bam)
        .args(["-R", "chr7:55259400-55259600", "-f", "0.005", "--threads=1"])
        .output()
        .expect("run omitted --sv");
    let out_vj = base_cmd()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&l861q_bam)
        .args([
            "-R",
            "chr7:55259400-55259600",
            "-f",
            "0.005",
            "--compat=vardictjava",
            "--threads=1",
        ])
        .output()
        .expect("run --compat=vardictjava");
    assert!(out_omitted.status.success() && out_vj.status.success());
    assert_eq!(out_omitted.stdout, out_vj.stdout);
    assert!(!String::from_utf8_lossy(&out_omitted.stdout).contains("##VarDictRustSv"));

    // 2. --sv=off matches --nosv byte-for-byte under both default parity and --compat=off.
    for compat_arg in ["--compat=vardictjava", "--compat=off"] {
        let out_sv_off = base_cmd()
            .arg("-G")
            .arg(&ref_hs38dh)
            .arg("-b")
            .arg(&inv5_bam)
            .args([
                "-R",
                "11:57970876-57971275",
                "-f",
                "0.001",
                compat_arg,
                "--sv=off",
                "--threads=1",
            ])
            .output()
            .expect("run --sv=off");
        let out_nosv = base_cmd()
            .arg("-G")
            .arg(&ref_hs38dh)
            .arg("-b")
            .arg(&inv5_bam)
            .args([
                "-R",
                "11:57970876-57971275",
                "-f",
                "0.001",
                compat_arg,
                "--nosv",
                "--threads=1",
            ])
            .output()
            .expect("run --nosv");
        assert!(out_sv_off.status.success() && out_nosv.status.success());
        assert_eq!(out_sv_off.stdout, out_nosv.stdout);
        assert!(!String::from_utf8_lossy(&out_sv_off.stdout).contains("##VarDictRustSv"));
    }

    // 3. Live --sv=graph, --sv=full, and bare --sv succeed in Simple & Somatic VCF modes
    //    with ##VarDictRustSv=mode=graph|full and BND INFO headers, while --emit-intermediate
    //    and AmpliconMode (-a, --preset amplicon, 8-col amplicon BED) fail fast cleanly (!= 101).
    let amp_bed = bam_dir.join("beds/correct_8columns_amplicon.bed");
    let hcc_paired = format!(
        "{}|{}",
        bam_dir.join("HCC2218_BL_realigins.bam").display(),
        bam_dir.join("HCC2218_C_realigins.bam").display()
    );
    for compat_args in [&["--compat=off"][..], &["--preset", "wes"][..]] {
        for (sv_flag, expected_label) in [
            ("--sv=graph", "graph"),
            ("--sv=full", "full"),
            ("--sv", "full"),
        ] {
            let out_single = base_cmd()
                .arg("-G")
                .arg(&ref_hg19)
                .arg("-b")
                .arg(&l861q_bam)
                .args(["-R", "chr7:55259400-55259600", "-f", "0.005"])
                .args(compat_args)
                .args([sv_flag, "--threads=1"])
                .output()
                .expect("run live single graph/full --sv");
            assert!(
                out_single.status.success(),
                "{compat_args:?} {sv_flag} single VCF failed: {}",
                String::from_utf8_lossy(&out_single.stderr)
            );
            let single_vcf = String::from_utf8_lossy(&out_single.stdout);
            assert!(
                single_vcf.contains(&format!("##VarDictRustSv=mode={expected_label}\n")),
                "missing ##VarDictRustSv=mode={expected_label} in single VCF:\n{single_vcf}"
            );
            for bnd_hdr in [
                "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type: INV DUP DEL INS FUS BND\">",
                "##INFO=<ID=MATEID,Number=.,Type=String,Description=\"ID of mate breakend\">",
                "##INFO=<ID=EVENT,Number=1,Type=String,Description=\"ID of event associated to breakend\">",
                "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Imprecise structural variation\">",
                "##INFO=<ID=OFFTARGET_MATE,Number=0,Type=Flag,Description=\"Mate breakend lies outside target BED regions\">",
            ] {
                assert!(
                    single_vcf.contains(bnd_hdr),
                    "missing {bnd_hdr} under {sv_flag}:\n{single_vcf}"
                );
            }
            assert!(
                single_vcf.lines().any(
                    |ln| ln.starts_with("chr7\t55259524\t.\tT\tA\t") && ln.contains("\tPASS\t")
                ),
                "{sv_flag} must preserve EGFR L861Q call:\n{single_vcf}"
            );

            let out_som = base_cmd()
                .arg("-G")
                .arg(&ref_hg19)
                .arg("-b")
                .arg(&hcc_paired)
                .args([
                    "-N",
                    "HCC2218_BL|HCC2218_C",
                    "-R",
                    "chrX:7811670-7811868",
                    "-f",
                    "0.001",
                ])
                .args(compat_args)
                .args([sv_flag, "--threads=1"])
                .output()
                .expect("run live somatic graph/full --sv");
            assert!(
                out_som.status.success(),
                "{compat_args:?} {sv_flag} somatic VCF failed: {}",
                String::from_utf8_lossy(&out_som.stderr)
            );
            let som_vcf = String::from_utf8_lossy(&out_som.stdout);
            assert!(som_vcf.contains(&format!("##VarDictRustSv=mode={expected_label}\n")));
            assert!(som_vcf.contains("##INFO=<ID=MATEID,"));
            assert!(som_vcf.contains("##INFO=<ID=OFFTARGET_MATE,"));
        }
    }

    // Loud fail-fast for --sv=graph|full + --emit-intermediate AND --sv=graph|full + AmpliconMode.
    for (sv_flag, expected_label) in [
        ("--sv=graph", "graph"),
        ("--sv=full", "full"),
        ("--sv", "full"),
    ] {
        // (a) --emit-intermediate (single and paired)
        for bam_arg in [l861q_bam.to_string_lossy().into_owned(), hcc_paired.clone()] {
            let reg_arg = if bam_arg.contains('|') {
                "chrX:7811670-7811868"
            } else {
                "chr7:55259400-55259600"
            };
            let out_inter = base_cmd()
                .arg("-G")
                .arg(&ref_hg19)
                .arg("-b")
                .arg(&bam_arg)
                .args([
                    "-R",
                    reg_arg,
                    "--compat=off",
                    "--emit-intermediate",
                    sv_flag,
                    "--threads=1",
                ])
                .output()
                .expect("run graph/full --emit-intermediate");
            assert!(
                !out_inter.status.success() && out_inter.status.code() != Some(101),
                "{sv_flag} --emit-intermediate must fail cleanly"
            );
            let stderr = String::from_utf8_lossy(&out_inter.stderr);
            assert!(
                stderr.contains(&format!("--sv={expected_label}"))
                    && stderr.contains("--emit-intermediate"),
                "expected --emit-intermediate fail-fast for {sv_flag}, got: {stderr}"
            );
            assert!(out_inter.stdout.is_empty());
        }

        // (b) AmpliconMode: explicit `-a`, `--preset amplicon`, and auto-detected 8-column amplicon BED
        for amp_args in [
            &["--compat=off", "-a", "10:0.95"][..],
            &["--preset", "amplicon"][..],
            &["--compat=off"][..],
        ] {
            let out_amp = base_cmd()
                .arg("-G")
                .arg(&ref_hg19)
                .arg("-b")
                .arg(&l861q_bam)
                .args(amp_args)
                .args([sv_flag, "--threads=1"])
                .arg(&amp_bed)
                .output()
                .expect("run graph/full amplicon fail-fast");
            assert!(
                !out_amp.status.success() && out_amp.status.code() != Some(101),
                "{amp_args:?} {sv_flag} amplicon must fail cleanly"
            );
            let stderr = String::from_utf8_lossy(&out_amp.stderr);
            assert!(
                stderr.contains(&format!("--sv={expected_label}"))
                    && stderr.contains("not supported in amplicon mode"),
                "expected amplicon fail-fast for {amp_args:?} {sv_flag}, got: {stderr}"
            );
            assert!(out_amp.stdout.is_empty());
        }
    }
}

/// Real-data provenance:
/// - `L861Q.bam` + `beds/correct_8columns_amplicon.bed` on `hg19.fa` (`chr7:55259400-55259600`);
/// - `HCC2218_BL_realigins.bam|HCC2218_C_realigins.bam` on `hg19.fa` (`chrX:7811670-7811868`).
#[test]
fn sv_local_cli_single_somatic_amplicon_and_intermediate_e2e() {
    ensure_fastas_converted();
    let droot = data_root();
    let bam_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
    let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let l861q_bam = bam_dir.join("L861Q.bam");
    let amp_bed = bam_dir.join("beds/correct_8columns_amplicon.bed");
    let hcc_paired = format!(
        "{}|{}",
        bam_dir.join("HCC2218_BL_realigins.bam").display(),
        bam_dir.join("HCC2218_C_realigins.bam").display()
    );

    // 1. Single-sample CLI VCF
    let out_single = base_cmd()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&l861q_bam)
        .args([
            "-R",
            "chr7:55259400-55259600",
            "-f",
            "0.005",
            "--compat=off",
            "--sv=local",
            "--threads=1",
        ])
        .output()
        .expect("run CLI single --sv=local");
    assert!(
        out_single.status.success(),
        "CLI single --sv=local failed: {}",
        String::from_utf8_lossy(&out_single.stderr)
    );
    let single_vcf = String::from_utf8(out_single.stdout).expect("utf8 single vcf");
    assert!(single_vcf.contains("##VarDictRustCompat=off\n##VarDictRustSv=mode=local\n"));

    // 2. Single-sample CLI --emit-intermediate (.var)
    let out_inter = base_cmd()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&l861q_bam)
        .args([
            "-R",
            "chr7:55259400-55259600",
            "-f",
            "0.005",
            "--compat=off",
            "--sv=local",
            "--emit-intermediate",
            "--threads=1",
        ])
        .output()
        .expect("run CLI --sv=local --emit-intermediate");
    assert!(
        out_inter.status.success(),
        "CLI --sv=local --emit-intermediate failed: {}",
        String::from_utf8_lossy(&out_inter.stderr)
    );
    let inter_var = String::from_utf8(out_inter.stdout).expect("utf8 .var");
    assert!(!inter_var.contains("##VarDictRustSv"));
    assert!(inter_var.lines().any(|ln| ln.split('\t').count() == 36));

    // 3. Auto-detected 8-column amplicon BED CLI VCF
    let out_amp = base_cmd()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&l861q_bam)
        .args(["-f", "0.005", "--compat=off", "--sv=local", "--threads=1"])
        .arg(&amp_bed)
        .output()
        .expect("run CLI amplicon --sv=local");
    assert!(
        out_amp.status.success(),
        "CLI 8-col amplicon --sv=local failed: {}",
        String::from_utf8_lossy(&out_amp.stderr)
    );
    let amp_vcf = String::from_utf8(out_amp.stdout).expect("utf8 amp vcf");
    assert!(amp_vcf.contains("##VarDictRustSv=mode=local\n"));
    assert!(
        amp_vcf
            .lines()
            .any(|ln| ln.starts_with("chr7\t55259524\t.\tT\tA\t") && ln.contains("\tPASS\t")),
        "CLI 8-col amplicon --sv=local must call EGFR L861Q:\n{amp_vcf}"
    );

    // 4. Paired somatic CLI VCF
    let out_som = base_cmd()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&hcc_paired)
        .args([
            "-N",
            "HCC2218_BL|HCC2218_C",
            "-R",
            "chrX:7811670-7811868",
            "-f",
            "0.001",
            "--compat=off",
            "--sv=local",
            "--threads=1",
        ])
        .output()
        .expect("run CLI somatic --sv=local");
    assert!(
        out_som.status.success(),
        "CLI somatic --sv=local failed: {}",
        String::from_utf8_lossy(&out_som.stderr)
    );
    let som_vcf = String::from_utf8(out_som.stdout).expect("utf8 somatic vcf");
    assert!(som_vcf.contains("##VarDictRustSv=mode=local\n"));
    let som_rows: Vec<&str> = som_vcf.lines().filter(|ln| !ln.starts_with('#')).collect();
    assert!(
        som_rows
            .iter()
            .any(|r| r.starts_with("chrX\t7811747\t.\tT\tC\t")
                && r.contains("\tPASS\tSTATUS=Germline;")),
        "CLI somatic --sv=local must call chrX:7811747 Germline SNV:\n{som_vcf}"
    );
    assert!(
        som_rows
            .iter()
            .any(|r| r.starts_with("chrX\t7811810\t.\tGTCA\tCTGTGT\t")
                && r.contains("\tPASS\tSTATUS=Germline;")),
        "CLI somatic --sv=local must call chrX:7811810 Germline Complex:\n{som_vcf}"
    );
    assert!(
        som_rows.iter().any(|r| {
            let cols: Vec<&str> = r.split('\t').collect();
            cols.len() >= 8
                && cols[0] == "chrX"
                && cols[1] == "7811837"
                && cols[3].len() == 181
                && cols[4] == "T"
                && cols[6] == "PASS"
                && cols[7].contains("TYPE=Deletion;")
        }),
        "CLI somatic --sv=local must call chrX:7811837 180bp Deletion:\n{som_vcf}"
    );
    assert!(
        !som_rows.iter().any(|r| {
            r.starts_with("chrX\t7811764\t.\tC\tCTGGAGGAACCAGAGGTGGAAGAACCACTGAGTCAGGAGAGCCAGG\t")
        }),
        "CLI somatic --sv=local must suppress legacy MQ=0 VNTR +45bp artifact:\n{som_vcf}"
    );
}
