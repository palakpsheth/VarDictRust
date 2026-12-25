//! CRAM per-thread TLS cursor memory pin (audit finding 12).
//!
//! `CRAM_LAST_CONTAINER_TLS` keeps two strong `Arc`s per worker thread outside
//! the sharded cache budget, so at `-th 64` it could retain ~2 GiB on top of the
//! 160 MiB cache. The TLS cursor must stay bounded.
//!
//! Process-wide VmHWM cannot be pinned in-suite: parallel test threads pollute
//! it. Following `tests/amplicon_stream_mem.rs`, the engine therefore runs in an
//! isolated child process (re-executed test binary, `VDR_CRAM_TLS_CHILD=1`)
//! which self-reports its own VmHWM; the parent asserts it.
//!
//! Skipped when the scratch HG008 CRAM slice is absent (CI has no such data).

#![cfg(target_os = "linux")]

use std::path::{Path, PathBuf};
use std::process::Command;

use vardictrust_core::config::Config;

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../")
}

fn scratch_root() -> PathBuf {
    std::env::var_os("VDR_SCRATCH_ROOT")
        .map(PathBuf::from)
        .unwrap_or_else(workspace_root)
}

fn validated_child_path(root: &Path, rel: &str) -> PathBuf {
    let root_canon = std::fs::canonicalize(root).expect("canonicalize scratch root");
    let rel_path = Path::new(rel);
    assert!(
        !rel_path.is_absolute()
            && rel_path
                .components()
                .all(|c| matches!(c, std::path::Component::Normal(_))),
        "relative path must not contain traversal components: {rel}"
    );
    let candidate = std::fs::canonicalize(root_canon.join(rel_path)).expect("canonicalize path");
    assert!(
        candidate.starts_with(&root_canon),
        "path escapes scratch root: {}",
        candidate.display()
    );
    candidate
}

fn data_present(root: &Path) -> bool {
    root.join("scratch/g4/hg008/HG008-T.slice.cram").exists()
        && root
            .join("scratch/g4/hg008/HG008-T.slice.cram.crai")
            .exists()
        && root.join("scratch/g4/hg008/engine.bed").exists()
        && root.join("scratch/g4/ref/giabv3/GRCh38_GIABv3.fa").exists()
        && root
            .join("scratch/g4/ref/giabv3/GRCh38_GIABv3.fa.fai")
            .exists()
}

fn peak_kb() -> Option<u64> {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines().find_map(|l| {
                l.strip_prefix("VmHWM:")?
                    .split_whitespace()
                    .next()?
                    .parse()
                    .ok()
            })
        })
}

/// Engine VmHWM cap for 64 HG008 CRAM tiles at `-th 16`, measured on the
/// reference host in the debug test binary: 1,186,864 KiB with unbounded TLS
/// vs 1,004,188 KiB bounded. The cap sits between them so a regression back to
/// unbounded per-thread strong `Arc`s fails loudly.
///
/// This is a host pin, like the `amplicon_stream_mem` cap: VmHWM is
/// allocator-dependent (glibc arena retention, system vs jemalloc in the test
/// binary) and the margins are ~7–9% on each side, so a materially different
/// host may need re-calibration. The unit-level
/// `bam::tests::cram_tls_bytes_stay_within_the_cache_budget` is the exact,
/// host-independent bound; this test only proves the end-to-end engine effect.
const PEAK_KB_CAP: u64 = 1_100_000;
const TILES: usize = 64;

/// Child side: run the engine over 64 real HG008 CRAM tiles at `-th 16` and
/// self-report `PEAK_KB=<hwm>`.
#[test]
fn cram_tls_engine_child() {
    if std::env::var("VDR_CRAM_TLS_CHILD").is_err() {
        return;
    }
    let root = scratch_root();
    let cram = validated_child_path(&root, "scratch/g4/hg008/HG008-T.slice.cram");
    let reference = validated_child_path(&root, "scratch/g4/ref/giabv3/GRCh38_GIABv3.fa");
    let dir = tempfile::tempdir().expect("tempdir");
    let bed = dir.path().join("tiles.bed");
    let engine_bed_path = validated_child_path(&root, "scratch/g4/hg008/engine.bed");
    let engine_bed = std::fs::read_to_string(&engine_bed_path).expect("read engine.bed");
    let subset: String = engine_bed
        .lines()
        .take(TILES)
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(&bed, subset).expect("write tile subset");

    let config = Config {
        reference: reference.to_string_lossy().into_owned(),
        bam: cram.to_string_lossy().into_owned(),
        sample: "SAMPLE".to_string(),
        threads: 16,
        zero_based: true,
        bed: Some(bed.to_string_lossy().into_owned()),
        column_for_chromosome: Some(0),
        col_chr: 0,
        col_start: 1,
        col_end: 2,
        col_seg_start: 1,
        col_seg_end: 2,
        col_gene: Some(3),
        freq: 0.01,
        af_threshold: 0.01,
        ..Config::default()
    };
    let mut sink = std::io::sink();
    vardictrust_core::run_with_writer(&config, &mut sink).expect("engine run on HG008 CRAM tiles");
    let peak = peak_kb().expect("/proc/self/status VmHWM");
    println!("PEAK_KB={peak}");
}

fn run_child() -> std::process::Output {
    Command::new("/proc/self/exe")
        .arg("cram_tls_engine_child")
        .arg("--exact")
        .arg("--nocapture")
        .env("VDR_CRAM_TLS_CHILD", "1")
        .output()
        .expect("spawn child")
}

fn parse_field(stdout: &str, key: &str) -> u64 {
    stdout
        .split_whitespace()
        .find_map(|tok| {
            tok.strip_prefix(key)
                .and_then(|v| v.strip_prefix('='))
                .and_then(|v| v.parse().ok())
        })
        .unwrap_or_else(|| panic!("child stdout missing {key}=...: {stdout}"))
}

#[test]
fn cram_tls_peak_bounded_at_16_threads() {
    let root = scratch_root();
    if !data_present(&root) {
        eprintln!(
            "skipping cram_tls_peak_bounded_at_16_threads: HG008 CRAM slice absent under {}",
            root.display()
        );
        return;
    }
    let child = run_child();
    assert!(
        child.status.success(),
        "engine child failed ({}): {}",
        child.status,
        String::from_utf8_lossy(&child.stderr)
    );
    let stdout = String::from_utf8_lossy(&child.stdout).into_owned();
    let peak = parse_field(&stdout, "PEAK_KB");
    assert!(
        peak < PEAK_KB_CAP,
        "engine VmHWM {peak} KiB at -th 16 exceeds the {PEAK_KB_CAP} KiB cap \
         (unbounded CRAM TLS measured 1,186,864 KiB): {stdout}"
    );
}
