//! Process-global counting-allocator registration and self-test.
//!
//! `peak()` is only meaningful in a binary that registers [`CountingAlloc`] as its
//! `#[global_allocator]`, so this file is both the registration and the self-test.

mod common;

#[global_allocator]
static ALLOC: common::counting_alloc::CountingAlloc<std::alloc::System> =
    common::counting_alloc::CountingAlloc::new(std::alloc::System);

#[test]
fn counting_allocator_sees_a_allocation() {
    common::counting_alloc::reset();
    let v = vec![0u8; 1 << 20];
    assert!(common::counting_alloc::peak() >= 1 << 20);
    drop(v);
}
