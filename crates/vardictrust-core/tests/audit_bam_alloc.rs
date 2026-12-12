//! Long-read record-buffer reuse (audit finding 52).
//!
//! Every BAM record over `BAM_RECORD_FAST_PATH_BYTES` (64 KiB) used to stage its
//! payload in a freshly allocated `Vec`, so an ONT/HiFi long read allocated and
//! regrew a new buffer per record. The staging buffer must be reused across
//! records: after the first long record warms it, reading further long records
//! of the same size allocates (essentially) nothing.
//!
//! Driven through the public BAM feed on verbatim ONT ultra-long reads from the
//! committed `fixtures/v120/v120_real_loci.tsv.gz` real-data fixture, with this
//! binary's own counting global allocator (allocation calls, thread-local).

#![expect(
    unsafe_code,
    reason = "the test registers a counting GlobalAlloc wrapper"
)]

mod common;

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

use vardictrust_core::bam::{query_region_iter, SamRecord};
use vardictrust_core::config::Config;
use vardictrust_core::types::Pos0;

thread_local! {
    static ALLOC_CALLS: Cell<u64> = const { Cell::new(0) };
}

struct CountingCalls;

unsafe impl GlobalAlloc for CountingCalls {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let _ = ALLOC_CALLS.try_with(|c| c.set(c.get().saturating_add(1)));
        // SAFETY: forwarding a valid allocation request to the system allocator.
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: `ptr` was returned by `System.alloc` for this same layout.
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static ALLOC: CountingCalls = CountingCalls;

fn alloc_calls() -> u64 {
    ALLOC_CALLS.try_with(Cell::get).unwrap_or(0)
}

fn reset_alloc_calls() {
    let _ = ALLOC_CALLS.try_with(|c| c.set(0));
}

/// Repeatedly reading a >100 kbp ONT record must not allocate a fresh staging
/// buffer per record: at most one allocation is allowed across all records read
/// after warm-up.
#[test]
fn long_ont_record_reallocates_no_buffer_after_warmup() {
    const COPIES: usize = 6;
    let loci = common::v120_real_loci();
    let ref_win = loci
        .refs
        .get("hg002_ont_ul")
        .expect("hg002_ont_ul REF window in fixtures/v120");
    let source = loci
        .sam_groups
        .get("hg002_ont_ul")
        .expect("hg002_ont_ul SAM group in fixtures/v120")
        .iter()
        .map(String::as_str)
        .find(|line| {
            line.split('\t')
                .nth(9)
                .is_some_and(|seq| seq.len() > 100_000)
        })
        .expect("a >100 kbp ONT read in hg002_ont_ul");

    let mut lines: Vec<String> = Vec::with_capacity(COPIES);
    for copy in 0..COPIES {
        let mut cols: Vec<String> = source.split('\t').map(str::to_string).collect();
        if let Some(name) = cols.first_mut() {
            name.push_str(&format!("_dup{copy}"));
        }
        lines.push(cols.join("\t"));
    }
    let line_refs: Vec<&str> = lines.iter().map(String::as_str).collect();

    let dir = tempfile::tempdir().expect("tempdir");
    let (fa, bam) =
        common::write_v120_shifted_fasta_and_bam(dir.path(), "ont_long_reads", ref_win, &line_refs);
    let config = Config {
        reference: fa.to_string_lossy().into_owned(),
        ..Default::default()
    };

    let mut feed = query_region_iter(
        &bam,
        &ref_win.chrom,
        Pos0(0),
        Pos0(ref_win.seq.len() as u32),
        &config,
    )
    .expect("open ONT BAM feed");
    let mut out = SamRecord::new();
    let mut first_pass = 0usize;
    while feed.next_into(&mut out).expect("first pass record") {
        first_pass += 1;
    }
    assert_eq!(first_pass, COPIES);
    drop(feed);

    // Second pass over the same region: the process-wide BGZF block cache and the
    // pooled reader are warm, so only this feed's own record/sequence buffers can
    // allocate, once, on the first long record. Everything after that must reuse.
    let mut feed = query_region_iter(
        &bam,
        &ref_win.chrom,
        Pos0(0),
        Pos0(ref_win.seq.len() as u32),
        &config,
    )
    .expect("reopen ONT BAM feed");
    assert!(feed.next_into(&mut out).expect("warm-up record"));
    assert!(
        out.sequence.len() > 100_000,
        "warm-up record must be a >100 kbp long read, got {} bp",
        out.sequence.len()
    );

    reset_alloc_calls();
    let mut read = 1usize;
    while feed.next_into(&mut out).expect("long record") {
        read += 1;
    }
    let calls = alloc_calls();
    assert_eq!(read, COPIES, "all duplicated ONT reads must be read");
    assert!(
        calls <= 1,
        "{calls} allocations while reading {} long records after warm-up",
        COPIES - 1
    );
}
