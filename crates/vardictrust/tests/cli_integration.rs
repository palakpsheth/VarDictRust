//! End-to-end subprocess CLI integration tests for `--sv[=local|graph|full|off]`
//! grounded in real sequencing BAMs under `VarDictJava/src/test/resources/...`.

use std::path::{Path, PathBuf};
use std::process::Command;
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
        if !fasta_dir.join("hg19.fa").is_file()
            || !fasta_dir.join("hg19.fa.fai").is_file()
            || !fasta_dir.join("hs38DH.fa").is_file()
            || !fasta_dir.join("hs38DH.fa.fai").is_file()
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

fn vardictrust_bin() -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_vardictrust"));
    cmd.current_dir(workspace_root());
    cmd
}

/// Real-data provenance:
/// - `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/L861Q.bam`
///   against `VarDictJava/testdata/fastas/hg19.fa` (`chr7:55259400-55259600`, EGFR L861Q locus).
/// - `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA21144.chrom11.INV5Disc.bam`
///   against `VarDictJava/testdata/fastas/hs38DH.fa` (`11:57970876-57971275`, real discordant `<INV>`).
#[test]
fn cli_sv_mode_real_bam_headers_off_parity_and_error_guards() {
    ensure_fastas_converted();
    let droot = data_root();
    let bam_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
    let ref_hs38dh = droot.join("VarDictJava/testdata/fastas/hs38DH.fa");
    let inv5_bam = bam_dir.join("NA21144.chrom11.INV5Disc.bam");
    let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let l861q_bam = bam_dir.join("L861Q.bam");

    // 1. Default parity run emits zero ##VarDictRustSv.
    let out_default = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&l861q_bam)
        .args(["-R", "chr7:55259400-55259600", "-f", "0.005", "--threads=1"])
        .output()
        .expect("run default L861Q");
    assert!(
        out_default.status.success(),
        "default L861Q failed: {}",
        String::from_utf8_lossy(&out_default.stderr)
    );
    let default_vcf = String::from_utf8(out_default.stdout).expect("utf8 default vcf");
    assert!(!default_vcf.contains("##VarDictRustSv"));

    // 2. --sv=off matches --nosv byte-for-byte on NA21144.chrom11.INV5Disc.bam under --compat=off,
    //    suppresses the <INV> call, and omits ##VarDictRustSv.
    let out_off = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hs38dh)
        .arg("-b")
        .arg(&inv5_bam)
        .args([
            "-R",
            "11:57970876-57971275",
            "-f",
            "0.001",
            "--compat=off",
            "--sv=off",
            "--threads=1",
        ])
        .output()
        .expect("run --sv=off");
    assert!(
        out_off.status.success(),
        "--sv=off failed: {}",
        String::from_utf8_lossy(&out_off.stderr)
    );
    let out_nosv = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hs38dh)
        .arg("-b")
        .arg(&inv5_bam)
        .args([
            "-R",
            "11:57970876-57971275",
            "-f",
            "0.001",
            "--compat=off",
            "--nosv",
            "--threads=1",
        ])
        .output()
        .expect("run --nosv");
    assert!(
        out_nosv.status.success(),
        "--nosv failed: {}",
        String::from_utf8_lossy(&out_nosv.stderr)
    );
    assert_eq!(out_off.stdout, out_nosv.stdout);
    let off_vcf = String::from_utf8(out_off.stdout).expect("utf8 --sv=off vcf");
    assert!(!off_vcf.contains("##VarDictRustSv"));
    assert!(
        !off_vcf.contains("\t<INV>\t"),
        "--sv=off must suppress <INV> on INV5Disc"
    );

    // 3a. --sv=local is wired under --compat=off or --preset wes and stamps ##VarDictRustSv=mode=local.
    for compat_args in [&["--compat=off"][..], &["--preset", "wes"][..]] {
        let out_local = vardictrust_bin()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&l861q_bam)
            .args(["-R", "chr7:55259400-55259600", "-f", "0.005"])
            .args(compat_args)
            .args(["--sv=local", "--threads=1"])
            .output()
            .unwrap_or_else(|e| panic!("spawn {compat_args:?} --sv=local: {e}"));
        assert!(
            out_local.status.success(),
            "{compat_args:?} --sv=local must succeed; stderr={}",
            String::from_utf8_lossy(&out_local.stderr)
        );
        let stdout = String::from_utf8(out_local.stdout).expect("utf8 --sv=local vcf");
        assert!(
            stdout.contains("##VarDictRustSv=mode=local"),
            "{compat_args:?} --sv=local must stamp ##VarDictRustSv=mode=local; stdout={stdout}"
        );
    }

    // 3b. --sv=graph, --sv=full, and bare --sv under --compat=off or --preset wes
    //     are live, exit 0, and stamp ##VarDictRustSv=mode=graph|full plus BND ##INFO headers.
    for compat_args in [&["--compat=off"][..], &["--preset", "wes"][..]] {
        for (sv_flag, expected_label) in [
            ("--sv=graph", "graph"),
            ("--sv=full", "full"),
            ("--sv", "full"),
        ] {
            let out = vardictrust_bin()
                .arg("-G")
                .arg(&ref_hg19)
                .arg("-b")
                .arg(&l861q_bam)
                .args(["-R", "chr7:55259400-55259600", "-f", "0.005"])
                .args(compat_args)
                .args([sv_flag, "--threads=1"])
                .output()
                .unwrap_or_else(|e| panic!("spawn {compat_args:?} {sv_flag}: {e}"));
            assert!(
                out.status.success(),
                "{compat_args:?} {sv_flag} must succeed once wired; stderr={}",
                String::from_utf8_lossy(&out.stderr)
            );
            let stdout = String::from_utf8(out.stdout).expect("utf8 --sv=graph|full vcf");
            assert!(
                stdout.contains(&format!("##VarDictRustSv=mode={expected_label}")),
                "{compat_args:?} {sv_flag}: expected ##VarDictRustSv=mode={expected_label}, got: {stdout}"
            );
            for bnd_hdr in [
                "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type: INV DUP DEL INS FUS BND\">",
                "##INFO=<ID=MATEID,",
                "##INFO=<ID=EVENT,",
                "##INFO=<ID=IMPRECISE,",
                "##INFO=<ID=OFFTARGET_MATE,",
            ] {
                assert!(
                    stdout.contains(bnd_hdr),
                    "{compat_args:?} {sv_flag}: expected BND header {bnd_hdr}, got: {stdout}"
                );
            }
        }
    }

    // 4. Error exit guards via CLI binary (including --emit-intermediate and AmpliconMode fail-fast).
    for (extra_args, expected_stderr) in [
        (&["-sv"][..], "did you mean '--sv'?"),
        (
            &["--sv=full"][..],
            "--sv=local|graph|full requires --compat=off (or a --preset that enables --compat=off)",
        ),
        (
            &["--compat=v1.3", "--sv=local"][..],
            "--sv=local|graph|full requires --compat=off (or a --preset that enables --compat=off)",
        ),
        (&["--compat=off", "--sv=local", "--nosv"][..], "--nosv"),
        (&["--compat=off", "--sv=local", "-p"][..], "--pileup"),
        (&["--compat=off", "--sv=local", "-i"][..], "--splice"),
        (
            &["--compat=off", "--sv=graph", "--emit-intermediate"][..],
            "--emit-intermediate",
        ),
        (
            &["--compat=off", "--sv=full", "--emit-intermediate"][..],
            "--emit-intermediate",
        ),
        (
            &["--compat=off", "--sv=graph", "-a", "10:0.95"][..],
            "not supported in amplicon mode",
        ),
        (
            &["--compat=off", "--sv=full", "-a", "10:0.95"][..],
            "not supported in amplicon mode",
        ),
        (
            &["--compat=off", "--sv", "off"][..],
            "--sv requires '=' when specifying a mode; did you mean '--sv=off'?",
        ),
    ] {
        let out = vardictrust_bin()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&l861q_bam)
            .args(["-R", "chr7:55259400-55259600", "--threads=1"])
            .args(extra_args)
            .output()
            .expect("run invalid --sv CLI");
        assert!(
            !out.status.success(),
            "expected non-zero exit for {extra_args:?}"
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains(expected_stderr),
            "expected '{expected_stderr}' in stderr for {extra_args:?}, got: {stderr}"
        );
        assert!(
            !stderr.contains("not yet wired"),
            "specific guard for {extra_args:?} must precede not-yet-wired check, got: {stderr}"
        );
    }
}

/// Real-data provenance:
/// - `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/L861Q.bam`
///   with 8-column amplicon BED
///   `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/beds/correct_8columns_amplicon.bed`
///   against `VarDictJava/testdata/fastas/hg19.fa` (`chr7:55259400-55259600`).
#[test]
fn cli_sv_mode_auto_detected_8col_amplicon_bed_guard() {
    ensure_fastas_converted();
    let droot = data_root();
    let bam_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
    let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let l861q_bam = bam_dir.join("L861Q.bam");
    let amp_bed = bam_dir.join("beds/correct_8columns_amplicon.bed");

    // Auto-detected 8-column amplicon BED (no -a, no --preset, no -R) must still reject
    // --sv=graph, --sv=full, and bare --sv with the amplicon-mode guard before not-yet-wired.
    for compat_and_sv in [
        &["--compat=off", "--sv=graph"][..],
        &["--compat=off", "--sv=full"][..],
        &["--compat=off", "--sv"][..],
        &["--preset", "amplicon", "--sv=graph"][..],
        &["--preset", "amplicon", "--sv=full"][..],
    ] {
        let out = vardictrust_bin()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&l861q_bam)
            .args(compat_and_sv)
            .arg("--threads=1")
            .arg(&amp_bed)
            .output()
            .unwrap_or_else(|e| panic!("spawn {compat_and_sv:?} on 8-col amplicon BED: {e}"));
        assert!(
            !out.status.success(),
            "8-column amplicon BED must reject {compat_and_sv:?}; stdout={}",
            String::from_utf8_lossy(&out.stdout)
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("not supported in amplicon mode") && stderr.contains("use --sv=local"),
            "expected amplicon-mode guard for {compat_and_sv:?}, got: {stderr}"
        );
        assert!(
            !stderr.contains("not yet wired"),
            "amplicon-mode guard must not emit not-yet-wired for {compat_and_sv:?}, got: {stderr}"
        );
    }

    // --sv=local passes the amplicon-mode guard on an 8-column amplicon BED and emits
    // ##VarDictRustSv=mode=local.
    let out_local = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&l861q_bam)
        .args(["-f", "0.005", "--compat=off", "--sv=local", "--threads=1"])
        .arg(&amp_bed)
        .output()
        .expect("run --sv=local on 8-col amplicon BED");
    assert!(
        out_local.status.success(),
        "--sv=local on 8-column amplicon BED must succeed; stderr={}",
        String::from_utf8_lossy(&out_local.stderr)
    );
    let stderr = String::from_utf8_lossy(&out_local.stderr);
    assert!(
        !stderr.contains("not supported in amplicon mode"),
        "--sv=local must not trigger the amplicon-mode guard, got: {stderr}"
    );
    let stdout = String::from_utf8(out_local.stdout).expect("utf8 --sv=local amplicon vcf");
    assert!(
        stdout.contains("##VarDictRustSv=mode=local"),
        "--sv=local on 8-column amplicon BED must stamp ##VarDictRustSv=mode=local, got: {stdout}"
    );
}

#[test]
fn cli_multi_platform_input_flags_conflicts_and_parity_guard() {
    let dir = tempfile::TempDir::new().expect("tempdir");
    let fa = dir.path().join("ref.fa");
    let fai = dir.path().join("ref.fa.fai");
    std::fs::write(
        &fa,
        ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
    )
    .unwrap();
    std::fs::write(&fai, "chr1\t52\t6\t52\t53\n").unwrap();
    let bam_a = dir.path().join("a.bam");
    let bam_b = dir.path().join("b.bam");
    std::fs::write(&bam_a, b"").unwrap();
    std::fs::write(&bam_b, b"").unwrap();

    // 1. Conflict between -b and --input.
    let out_conflict = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("-b")
        .arg(&bam_a)
        .arg("--input")
        .arg(format!("ilmn={}", bam_a.display()))
        .args(["-R", "chr1:1-50", "--compat=off"])
        .output()
        .expect("run conflicting -b and --input");
    assert!(!out_conflict.status.success());
    let err_conflict = String::from_utf8_lossy(&out_conflict.stderr);
    assert!(
        err_conflict.contains("--input") && err_conflict.contains("-b"),
        "expected conflict error mentioning --input and -b, got: {err_conflict}"
    );

    // 2. Explicit tag= rejected without --compat=off.
    let out_guard = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("--input")
        .arg(format!("ilmn={}", bam_a.display()))
        .arg("--input")
        .arg(format!("hifi={}", bam_b.display()))
        .args(["-R", "chr1:1-50"])
        .output()
        .expect("run --input without --compat=off");
    assert!(!out_guard.status.success());
    let err_guard = String::from_utf8_lossy(&out_guard.stderr);
    assert!(
        err_guard.contains("--compat=off") && err_guard.contains("66"),
        "expected Switch #66 --compat=off guard, got: {err_guard}"
    );

    // 3. Explicit tag= in -b rejected under --compat=vardictjava.
    let out_b_guard = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("-b")
        .arg(format!("ilmn={}:hifi={}", bam_a.display(), bam_b.display()))
        .args(["-R", "chr1:1-50", "--compat=vardictjava"])
        .output()
        .expect("run tagged -b with --compat=vardictjava");
    assert!(!out_b_guard.status.success());
    let err_b_guard = String::from_utf8_lossy(&out_b_guard.stderr);
    assert!(
        err_b_guard.contains("--compat=off"),
        "expected --compat=off guard for tagged -b, got: {err_b_guard}"
    );

    // 4. AR-17 literal colon inside path with tag= accepted by parser (fails later on missing file/index, not tag parse).
    let colon_path = format!("hifi={}/run:01/sample.bam", dir.path().display());
    let out_colon = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("--input")
        .arg(colon_path)
        .args(["-R", "chr1:1-50", "--compat=off"])
        .output()
        .expect("run AR-17 colon path");
    assert!(!out_colon.status.success());
    let err_colon = String::from_utf8_lossy(&out_colon.stderr);
    assert!(
        !err_colon.contains("Multi-platform --input"),
        "AR-17 tagged colon path should pass Switch #66 guard, got: {err_colon}"
    );

    // 5. --input tumor:... --input normal:... accepted by CLI parser (fails later on empty BAM, not flag parse).
    let out_tn = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("--input")
        .arg(format!("tumor:ilmn={}", bam_a.display()))
        .arg("--input")
        .arg(format!("normal:hifi={}", bam_b.display()))
        .args(["-R", "chr1:1-50", "--compat=off"])
        .output()
        .expect("run tumor/normal --input");
    assert!(!out_tn.status.success());
    let err_tn = String::from_utf8_lossy(&out_tn.stderr);
    assert!(
        !err_tn.contains("Multi-platform --input") && !err_tn.contains("conflict"),
        "paired tumor:/normal: --input should pass CLI validation, got: {err_tn}"
    );

    // 6. Single --input with '|' tumor:tag=path|normal:tag=path accepted by CLI parser.
    let out_pipe = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("--input")
        .arg(format!(
            "tumor:ilmn={}|normal:hifi={}",
            bam_a.display(),
            bam_b.display()
        ))
        .args(["-R", "chr1:1-50", "--compat=off"])
        .output()
        .expect("run single pipe --input");
    assert!(!out_pipe.status.success());
    let err_pipe = String::from_utf8_lossy(&out_pipe.stderr);
    assert!(
        !err_pipe.contains("Multi-platform --input")
            && !err_pipe.contains("conflict")
            && !err_pipe.contains("Unknown"),
        "pipe tumor:ilmn=|normal:hifi= --input should pass CLI validation, got: {err_pipe}"
    );

    // 7. Reject multi-'|', empty path "ilmn=", and unknown tag "illm=a.bam".
    for (bad_spec, label) in [
        (
            format!(
                "{}|{}|{}",
                bam_a.display(),
                bam_b.display(),
                bam_a.display()
            ),
            "multi-pipe",
        ),
        ("ilmn=".to_string(), "empty-path"),
        (format!("illm={}", bam_a.display()), "unknown-tag"),
    ] {
        let out_bad = vardictrust_bin()
            .arg("-G")
            .arg(&fa)
            .arg("--input")
            .arg(&bad_spec)
            .args(["-R", "chr1:1-50", "--compat=off"])
            .output()
            .expect("run invalid --input");
        assert!(
            !out_bad.status.success(),
            "expected error for {label} ({bad_spec})"
        );
        let err_bad = String::from_utf8_lossy(&out_bad.stderr);
        assert!(
            err_bad.contains("--input") || err_bad.contains("tag") || err_bad.contains("path"),
            "expected actionable CLI parse error for {label}, got: {err_bad}"
        );
    }
}

/// Real-data provenance:
/// - `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/HCC2218_BL_realigins.bam`
///   and `HCC2218_C_realigins.bam` against `VarDictJava/testdata/fastas/hg19.fa`
///   (`chrX:7811670-7811868`, real paired tumor/normal indel & SNV locus).
#[test]
fn test_cli_preset_somatic_headers_defaults_and_overrides() {
    ensure_fastas_converted();
    let droot = data_root();
    let bam_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
    let fa = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let pair = format!(
        "{}|{}",
        bam_dir.join("HCC2218_BL_realigins.bam").display(),
        bam_dir.join("HCC2218_C_realigins.bam").display()
    );

    let out_def = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("-b")
        .arg(&pair)
        .args([
            "--preset",
            "somatic",
            "-N",
            "TUM|NRM",
            "--fisher",
            "-R",
            "chrX:7811670-7811868",
        ])
        .output()
        .expect("run --preset somatic");
    assert!(
        out_def.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out_def.stderr)
    );
    let vcf = String::from_utf8(out_def.stdout).unwrap();
    for req in [
        "##VarDictRustCompat=off",
        "##VarDictRustPreset=somatic",
        "##VarDictRustOrientationPrior=model=NetAsym12;",
        "##INFO=<ID=ERRP,",
        "##FILTER=<ID=PolymerNoise,",
        "##FILTER=<ID=PreVcfDrop,",
        "##INFO=<ID=P0.01Likely,",
        "##FILTER=<ID=d10,",
        "##FILTER=<ID=v3,",
        "##FILTER=<ID=f0.05,",
        "##FILTER=<ID=P0.01,",
    ] {
        assert!(vcf.contains(req), "missing {req} in:\n{vcf}");
    }
    let data_rows: Vec<&str> = vcf
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .collect();
    assert!(
        data_rows.iter().any(|l| l.starts_with("chrX\t")),
        "expected >=1 somatic variant row on chrX in:\n{vcf}"
    );
    for row in &data_rows {
        let cols: Vec<&str> = row.split('\t').collect();
        if cols.len() >= 7 && cols[6].split(';').any(|f| f == "PreVcfDrop") {
            assert_ne!(cols[6], "PASS", "PreVcfDrop row must not be PASS: {row}");
        }
    }

    // Prove `-u` is enabled by default on `--preset somatic`.
    let out_u = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("-b")
        .arg(&pair)
        .args([
            "--preset",
            "somatic",
            "-u",
            "-N",
            "TUM|NRM",
            "--fisher",
            "-R",
            "chrX:7811670-7811868",
        ])
        .output()
        .expect("run --preset somatic -u");
    assert!(
        out_u.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out_u.stderr)
    );
    let vcf_u = String::from_utf8(out_u.stdout).unwrap();
    assert_eq!(
        vcf, vcf_u,
        "--preset somatic must produce identical output to --preset somatic -u"
    );

    // Override check: --orientation-bias=off, --noise-model=off, --paired-strict, --pass-only.
    let out_ov = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("-b")
        .arg(&pair)
        .args([
            "--preset",
            "somatic",
            "--orientation-bias=off",
            "--noise-model=off",
            "--paired-strict",
            "--pass-only",
            "-N",
            "TUM|NRM",
            "--fisher",
            "-R",
            "chrX:7811670-7811868",
        ])
        .output()
        .expect("run --preset somatic overrides");
    assert!(
        out_ov.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out_ov.stderr)
    );
    let vcf_ov = String::from_utf8(out_ov.stdout).unwrap();
    assert!(!vcf_ov.contains("##VarDictRustOrientationPrior="));
    assert!(!vcf_ov.contains("##FILTER=<ID=PolymerNoise,"));
    assert!(!vcf_ov.contains("##FILTER=<ID=PreVcfDrop,"));
    for row in vcf_ov
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
    {
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(
            cols.get(6).copied(),
            Some("PASS"),
            "expected PASS only under --pass-only: {row}"
        );
    }

    // Explicit -V and -P overrides take precedence over preset defaults.
    let out_vp = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("-b")
        .arg(&pair)
        .args([
            "--preset",
            "somatic",
            "-V",
            "0.05",
            "--vcf-pval",
            "0.001",
            "-N",
            "TUM|NRM",
            "--fisher",
            "-R",
            "chrX:7811670-7811868",
        ])
        .output()
        .expect("run --preset somatic -V/-P overrides");
    assert!(out_vp.status.success());
    let vcf_vp = String::from_utf8(out_vp.stdout).unwrap();
    assert!(
        vcf_vp.contains("##FILTER=<ID=P0.001,"),
        "missing overridden P0.001 in:\n{vcf_vp}"
    );

    // --preset somatic --parity must fail fast loudly.
    let out_conf = vardictrust_bin()
        .arg("-G")
        .arg(&fa)
        .arg("-b")
        .arg(&pair)
        .args([
            "--preset",
            "somatic",
            "--parity",
            "-R",
            "chrX:7811670-7811868",
        ])
        .output()
        .expect("run --preset somatic --parity conflict");
    assert!(!out_conf.status.success());
    assert!(
        String::from_utf8_lossy(&out_conf.stderr).contains("compat")
            || String::from_utf8_lossy(&out_conf.stderr).contains("parity"),
        "expected parity conflict error"
    );
}

/// Real-data provenance: `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr10.LGDEL3.bam`
/// against `VarDictJava/testdata/fastas/hg19.fa` (`chr10:127187158-127201055`, emitting reciprocal
/// `PASS` `SVTYPE=BND` pairs `VRBND_1` `127190681 <-> 127197219` and `VRBND_2` `127191657 <-> 127197237`
/// alongside the `PASS` SNV at `chr10:127191355 T>C`). Synthetic BED intervals wrap those real
/// coordinates to verify opt-in `#241` track wiring end-to-end.
#[test]
fn cli_sv_tracks_headers_annotations_blacklist_tiling_and_guards() {
    ensure_fastas_converted();
    let droot = data_root();
    let ref_hg19 = droot.join("VarDictJava/testdata/fastas/hg19.fa");
    let lgdel3_bam = droot.join(
        "VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr10.LGDEL3.bam",
    );

    let dir = tempfile::tempdir().expect("tempdir");
    let trf_bed = dir.path().join("trf.bed");
    let blk_bed = dir.path().join("blacklist.bed");
    let rmsk_bed = dir.path().join("hg19_ucsc_rmsk_LINE.bed");
    let bad_bed = dir.path().join("bad.bed");
    let stats_json = dir.path().join("stats.json");
    // Cover only VRBND_1_1 (127190681) and the real SNV (127191355); leave VRBND_2 uncovered.
    let intervals = "chr10\t127190600\t127190800\nchr10\t127191300\t127191400\n";
    std::fs::write(&trf_bed, intervals).expect("write trf");
    std::fs::write(
        &blk_bed,
        "chr10\t127190600\t127190800\tHigh Signal Region\nchr10\t127191300\t127191400\tHigh Signal Region\n",
    )
    .expect("write blk");
    std::fs::write(&rmsk_bed, intervals).expect("write rmsk");
    std::fs::write(&bad_bed, "chr10\t500\t100\n").expect("write bad");

    // 1. Baseline (--compat=off --sv=graph, no tracks): zero SV track headers or tags; both BNDs PASS.
    let base_out = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&lgdel3_bam)
        .args([
            "--compat=off",
            "--sv=graph",
            "-R",
            "chr10:127187158-127201055",
            "-f",
            "0.001",
            "--threads=1",
        ])
        .output()
        .expect("run baseline lgdel3");
    assert!(
        base_out.status.success(),
        "baseline failed: {}",
        String::from_utf8_lossy(&base_out.stderr)
    );
    let base_vcf = String::from_utf8(base_out.stdout).expect("utf8 base vcf");
    assert!(!base_vcf.contains("ID=SV_TRF"));
    assert!(!base_vcf.contains("ID=SV_RMSK"));
    assert!(!base_vcf.contains("ID=Blacklist"));
    assert!(!base_vcf.contains(";SV_TRF"));
    assert!(!base_vcf.contains(";SV_RMSK="));
    for id in ["VRBND_1_1", "VRBND_1_2", "VRBND_2_1", "VRBND_2_2"] {
        let row = base_vcf
            .lines()
            .find(|l| !l.starts_with('#') && l.split('\t').nth(2) == Some(id))
            .unwrap_or_else(|| panic!("missing baseline {id}:\n{base_vcf}"));
        assert_eq!(row.split('\t').nth(6), Some("PASS"), "expected PASS: {row}");
    }

    // 2. With all 3 tracks: headers, symmetric VRBND_1 tagging, untouched VRBND_2 and SNV, stderr + stats-json.
    let trk_out = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&lgdel3_bam)
        .arg("--sv-tandem-repeats")
        .arg(&trf_bed)
        .arg("--sv-blacklist")
        .arg(&blk_bed)
        .arg("--sv-rmsk")
        .arg(&rmsk_bed)
        .arg("--stats-json")
        .arg(&stats_json)
        .args([
            "--compat=off",
            "--sv=graph",
            "-R",
            "chr10:127187158-127201055",
            "-f",
            "0.001",
            "--threads=1",
        ])
        .output()
        .expect("run tracked lgdel3");
    assert!(
        trk_out.status.success(),
        "tracked run failed: {}",
        String::from_utf8_lossy(&trk_out.stderr)
    );
    let trk_vcf = String::from_utf8(trk_out.stdout).expect("utf8 trk vcf");
    let trk_err = String::from_utf8_lossy(&trk_out.stderr);
    assert!(trk_vcf.contains("##INFO=<ID=SV_TRF,"));
    assert!(trk_vcf.contains("##INFO=<ID=SV_RMSK,"));
    assert!(trk_vcf.contains("##FILTER=<ID=Blacklist,"));

    for id in ["VRBND_1_1", "VRBND_1_2"] {
        let row = trk_vcf
            .lines()
            .find(|l| !l.starts_with('#') && l.split('\t').nth(2) == Some(id))
            .unwrap_or_else(|| panic!("missing soft-filtered {id}:\n{trk_vcf}"));
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(
            cols[6], "Blacklist",
            "expected FILTER=Blacklist on {id}: {row}"
        );
        assert!(
            cols[7].contains(";SV_TRF"),
            "expected ;SV_TRF on {id}: {row}"
        );
        assert!(
            cols[7].contains(";SV_RMSK=LINE"),
            "expected ;SV_RMSK=LINE on {id}: {row}"
        );
    }
    for id in ["VRBND_2_1", "VRBND_2_2"] {
        let row = trk_vcf
            .lines()
            .find(|l| !l.starts_with('#') && l.split('\t').nth(2) == Some(id))
            .unwrap_or_else(|| panic!("missing uncovered {id}:\n{trk_vcf}"));
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(cols[6], "PASS", "expected PASS on {id}: {row}");
        assert!(
            !cols[7].contains(";SV_TRF"),
            "unexpected ;SV_TRF on {id}: {row}"
        );
        assert!(
            !cols[7].contains(";SV_RMSK="),
            "unexpected ;SV_RMSK= on {id}: {row}"
        );
    }
    let snv_row = trk_vcf
        .lines()
        .find(|l| {
            !l.starts_with('#')
                && l.split('\t').nth(1) == Some("127191355")
                && l.split('\t').nth(3) == Some("T")
                && l.split('\t').nth(4) == Some("C")
        })
        .expect("missing PASS SNV chr10:127191355 T>C");
    let scols: Vec<&str> = snv_row.split('\t').collect();
    assert_eq!(
        scols[6], "PASS",
        "SV tracks must never filter SNV: {snv_row}"
    );
    assert!(
        !scols[7].contains(";SV_TRF"),
        "SV tracks must never tag SNV: {snv_row}"
    );
    assert!(
        !scols[7].contains(";SV_RMSK="),
        "SV tracks must never tag SNV: {snv_row}"
    );

    assert!(
        trk_err.contains("sv_blacklist_filtered"),
        "expected stderr sv_caps warning mentioning sv_blacklist_filtered, got:\n{trk_err}"
    );
    let stats_txt = std::fs::read_to_string(&stats_json).expect("read stats json");
    let blk_cnt: u64 = stats_txt
        .split("\"sv_blacklist_filtered\":")
        .nth(1)
        .and_then(|s| s.trim_start().split(|c: char| !c.is_ascii_digit()).next())
        .and_then(|d| d.parse::<u64>().ok())
        .unwrap_or(0);
    assert_eq!(
        blk_cnt, 2,
        "expected sv_blacklist_filtered == 2 (VRBND_1_1 + VRBND_1_2) in stats.json: {stats_txt}"
    );
    assert!(
        stats_txt.contains("chr10:127190681-127190681")
            && stats_txt.contains("chr10:127197219-127197219"),
        "expected both BND example loci in stats.json: {stats_txt}"
    );

    // 3. Tiled == Untiled bitwise identity with all 3 tracks enabled.
    let tiled_out = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&lgdel3_bam)
        .arg("--sv-tandem-repeats")
        .arg(&trf_bed)
        .arg("--sv-blacklist")
        .arg(&blk_bed)
        .arg("--sv-rmsk")
        .arg(&rmsk_bed)
        .args([
            "--compat=off",
            "--sv=graph",
            "--tile-size",
            "4000",
            "-R",
            "chr10:127187158-127201055",
            "-f",
            "0.001",
            "--threads=2",
        ])
        .output()
        .expect("run tiled tracked lgdel3");
    assert!(
        tiled_out.status.success(),
        "tiled run failed: {}",
        String::from_utf8_lossy(&tiled_out.stderr)
    );
    let tiled_vcf = String::from_utf8(tiled_out.stdout).expect("utf8 tiled vcf");
    assert_eq!(
        trk_vcf, tiled_vcf,
        "Tiled (--tile-size 4000) vs Untiled VCF must match byte-for-byte with SV tracks enabled"
    );

    // 4. --pass-only (-S) suppresses VRBND_1_1/VRBND_1_2 while retaining VRBND_2_1/VRBND_2_2
    //    and records zero phantom sv_blacklist_filtered counts.
    let po_stats = dir.path().join("po_stats.json");
    let po_out = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&lgdel3_bam)
        .arg("--sv-blacklist")
        .arg(&blk_bed)
        .arg("--stats-json")
        .arg(&po_stats)
        .args([
            "--compat=off",
            "--sv=graph",
            "--pass-only",
            "-R",
            "chr10:127187158-127201055",
            "-f",
            "0.001",
            "--threads=1",
        ])
        .output()
        .expect("run pass-only tracked lgdel3");
    assert!(po_out.status.success());
    let po_stats_txt = std::fs::read_to_string(&po_stats).expect("read po_stats");
    let po_blk_cnt: u64 = po_stats_txt
        .split("\"sv_blacklist_filtered\":")
        .nth(1)
        .and_then(|s| s.trim_start().split(|c: char| !c.is_ascii_digit()).next())
        .and_then(|d| d.parse::<u64>().ok())
        .unwrap_or(u64::MAX);
    assert_eq!(
        po_blk_cnt, 0,
        "expected zero phantom sv_blacklist_filtered under --pass-only: {po_stats_txt}"
    );
    let po_vcf = String::from_utf8(po_out.stdout).expect("utf8 pass-only vcf");
    for id in ["VRBND_1_1", "VRBND_1_2"] {
        assert!(
            !po_vcf
                .lines()
                .any(|l| !l.starts_with('#') && l.split('\t').nth(2) == Some(id)),
            "--pass-only must suppress Blacklist {id}:\n{po_vcf}"
        );
    }
    for id in ["VRBND_2_1", "VRBND_2_2"] {
        assert!(
            po_vcf
                .lines()
                .any(|l| !l.starts_with('#') && l.split('\t').nth(2) == Some(id)),
            "--pass-only must retain PASS {id}:\n{po_vcf}"
        );
    }

    // 5. Negative CLI guards: --parity, missing --sv, --sv=off, missing file, malformed BED.
    let missing_bed = dir.path().join("does_not_exist.bed");
    for extra in [
        vec!["--parity", "--sv-blacklist"],
        vec!["--compat=off", "--sv-blacklist"],
        vec!["--compat=off", "--sv=off", "--sv-blacklist"],
    ] {
        let mut cmd = vardictrust_bin();
        cmd.arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&lgdel3_bam)
            .args(&extra)
            .arg(&blk_bed)
            .args(["-R", "chr10:127187158-127201055"]);
        let out = cmd.output().expect("run negative guard");
        assert!(!out.status.success(), "expected failure for {extra:?}");
    }
    for bad in [&missing_bed, &bad_bed] {
        let out = vardictrust_bin()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&lgdel3_bam)
            .arg("--sv-blacklist")
            .arg(bad)
            .args([
                "--compat=off",
                "--sv=graph",
                "-R",
                "chr10:127187158-127201055",
            ])
            .output()
            .expect("run bad bed guard");
        assert!(
            !out.status.success(),
            "expected failure for {}",
            bad.display()
        );
    }

    // 6. Paired somatic amplicon (--sv=local -a -b "T|N") loads tracks and fails fast on missing BED.
    let pair_dir =
        droot.join("VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests");
    let pair_bam = format!(
        "{}|{}",
        pair_dir.join("Zero_in_DUPSV_TUMOUR.bam").display(),
        pair_dir.join("Zero_in_DUPSV_NORMAL.bam").display()
    );
    let amp_bed = dir.path().join("pair_amp.bed");
    std::fs::write(
        &amp_bed,
        "chr19\t290742\t291636\tAMP1\t0\t.\t290762\t291616\n",
    )
    .expect("write amp bed");
    let amp_missing = vardictrust_bin()
        .arg("-G")
        .arg(&ref_hg19)
        .arg("-b")
        .arg(&pair_bam)
        .arg(&amp_bed)
        .arg("--sv-blacklist")
        .arg(&missing_bed)
        .args(["--compat=off", "--sv=local", "-a", "1:0.95", "-N", "T|N"])
        .output()
        .expect("run paired somatic amplicon missing BED");
    assert!(
        !amp_missing.status.success(),
        "paired somatic amplicon must fail fast on missing --sv-blacklist BED"
    );
}
