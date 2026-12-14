//! Fisher buffer ceiling (audit finding 13).
//!
//! `FisherExact` retains a `logdc` vector of one `f64` per support point and the
//! p-value / MLE passes allocate a second support-sized scratch vector, so a single
//! instance built per variant inside a Rayon worker could peak at hundreds of MiB.
//! Dense evaluation is capped at `MAX_DENSE_FISHER_SUPPORT` (1,048,576 points,
//! 8 MiB per vector); larger tables evaluate on the fly over the unimodal window.
//! These tests pin the 64 MiB ceiling at the dense cap and guard the unimodal path
//! with the historical 16.7M-point table.

mod common;

#[global_allocator]
static ALLOC: common::counting_alloc::CountingAlloc<std::alloc::System> =
    common::counting_alloc::CountingAlloc::new(std::alloc::System);

/// Peak heap cap for one `FisherExact`: 64 MiB.
const PEAK_CAP: usize = 64 << 20;

fn assert_peak_bounded(f: &vardictrust_core::stats::fisher::FisherExact, label: &str) {
    let _ = f.get_p_value();
    let _ = f.get_odds_ratio();
    let peak = common::counting_alloc::peak();
    assert!(
        peak <= PEAK_CAP,
        "{label}: FisherExact peak {} MiB exceeds the {} MiB cap",
        peak >> 20,
        PEAK_CAP >> 20
    );
}

/// At the dense cap: `support_len == 1,048,576`. m = 524287 + 524288 = 1,048,575,
/// n = 1,048,576, k = 1,048,575 -> lo = 0, hi = 1,048,575. This is the largest
/// table still evaluated on the dense `logdc` path, so it must stay under the cap.
#[test]
fn fisher_dense_peak_stays_bounded_at_cap() {
    common::counting_alloc::reset();
    let f = vardictrust_core::stats::fisher::FisherExact::new(524_287, 524_288, 524_288, 524_288);
    assert_peak_bounded(&f, "dense at cap");
}

/// Unimodal guard: `support_len == 16,777,216` (the historical dense cap) is above
/// `MAX_DENSE_FISHER_SUPPORT`, so it must evaluate on the active window instead of
/// allocating a 128 MiB `logdc`.
#[test]
fn fisher_unimodal_peak_stays_bounded_above_dense_cap() {
    common::counting_alloc::reset();
    let f = vardictrust_core::stats::fisher::FisherExact::new(
        8_388_608, 8_388_607, 8_388_608, 8_388_608,
    );
    assert_peak_bounded(&f, "unimodal above cap");
}
