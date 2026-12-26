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

    // 3. --sv=local, --sv=graph, --sv=full, and bare --sv emit exact ##VarDictRustSv=mode=<label>
    //    immediately after ##VarDictRustOrientationPrior (when present) and before ##reference=.
    for (sv_flag, expected_label) in [
        ("--sv=local", "local"),
        ("--sv=graph", "graph"),
        ("--sv=full", "full"),
        ("--sv", "full"),
    ] {
        let out = vardictrust_bin()
            .arg("-G")
            .arg(&ref_hg19)
            .arg("-b")
            .arg(&l861q_bam)
            .args([
                "-R",
                "chr7:55259400-55259600",
                "-f",
                "0.005",
                "--preset",
                "wes",
                sv_flag,
                "--threads=1",
            ])
            .output()
            .unwrap_or_else(|e| panic!("spawn {sv_flag}: {e}"));
        assert!(
            out.status.success(),
            "{sv_flag} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let vcf = String::from_utf8(out.stdout).expect("utf8 vcf");
        let headers: Vec<&str> = vcf.lines().filter(|l| l.starts_with("##")).collect();
        let ob_idx = headers
            .iter()
            .position(|l| l.starts_with("##VarDictRustOrientationPrior="))
            .expect("expected ##VarDictRustOrientationPrior under --preset wes");
        let sv_idx = headers
            .iter()
            .position(|l| *l == format!("##VarDictRustSv=mode={expected_label}"))
            .unwrap_or_else(|| panic!("missing ##VarDictRustSv=mode={expected_label}:\n{vcf}"));
        let ref_idx = headers
            .iter()
            .position(|l| l.starts_with("##reference="))
            .expect("expected ##reference=");
        assert_eq!(
            sv_idx,
            ob_idx + 1,
            "{sv_flag}: must follow OrientationPrior"
        );
        assert_eq!(ref_idx, sv_idx + 1, "{sv_flag}: must precede ##reference=");
        assert!(
            vcf.lines().any(|l| !l.starts_with('#') && !l.is_empty()),
            "{sv_flag}: expected variant records on L861Q.bam"
        );
    }

    // 4. Error exit guards via CLI binary.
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
    }
}
