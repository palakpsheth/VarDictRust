//! Dense Fisher buffer ceiling (audit finding 13).
//!
//! At `MAX_DENSE_FISHER_SUPPORT` the constructor retains a `logdc` vector of
//! one `f64` per support point (128 MiB at 16,777,216 points) and the p-value /
//! MLE passes allocate a second support-sized scratch vector, so a single
//! `FisherExact` built per variant inside a Rayon worker can peak at hundreds of
//! MiB. The dense path must stay bounded; larger tables belong on the unimodal
//! window.

mod common;

#[global_allocator]
static ALLOC: common::counting_alloc::CountingAlloc<std::alloc::System> =
    common::counting_alloc::CountingAlloc::new(std::alloc::System);

/// Peak heap cap for one `FisherExact` at the dense boundary: 64 MiB.
const PEAK_CAP: usize = 64 << 20;

#[test]
fn fisher_dense_peak_stays_bounded() {
    common::counting_alloc::reset();
    // support_len == 16,777,216 (the historical dense cap): m = 16,777,215,
    // n = 16,777,216, k = 16,777,216 -> lo = 0, hi = 16,777,215.
    let f = vardictrust_core::stats::fisher::FisherExact::new(
        8_388_608, 8_388_607, 8_388_608, 8_388_608,
    );
    let _ = f.get_p_value();
    let _ = f.get_odds_ratio();
    let peak = common::counting_alloc::peak();
    assert!(
        peak <= PEAK_CAP,
        "FisherExact peak {} MiB exceeds the {} MiB cap",
        peak >> 20,
        PEAK_CAP >> 20
    );
}
