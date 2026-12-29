//! Utility functions — bounds-checked sequence helpers.
//!
//! These replace Java's `String.charAt(i)` / `String.substring(i, j)` with
//! safe alternatives that return `Option` instead of panicking on out-of-bounds.

/// Compile a static regex literal once in `#[cfg(test)]` legacy / differential oracles.
#[cfg(test)]
#[inline]
pub(crate) fn static_regex(pattern: &'static str) -> regex::Regex {
    regex::Regex::new(pattern).unwrap()
}

/// Bounds-checked byte access, supporting negative indices (Python-style).
///
/// Negative indices count from the end: `char_at(b"ACGT", -1)` → `Some(b'T')`.
/// Returns `None` if the index is out of bounds.
pub fn char_at(seq: &[u8], idx: isize) -> Option<u8> {
    let len = seq.len() as isize;
    let resolved = if idx < 0 { len + idx } else { idx };
    usize::try_from(resolved)
        .ok()
        .and_then(|i| seq.get(i).copied())
}

/// Bounds-checked subsequence extraction.
///
/// Returns `None` if `start` is out of bounds. If `start + len` exceeds the
/// slice length, returns the available suffix (matching Java's lenient behavior
/// in many VarDict paths).
pub fn subseq(seq: &[u8], start: usize, len: usize) -> Option<&[u8]> {
    let end = start.saturating_add(len).min(seq.len());
    seq.get(start..end)
}

/// Best-effort diagnostic output to `stderr` under `-y` / `--verbose`,
/// ignoring write errors instead of panicking (`AGENTS.md` §9).
#[macro_export]
macro_rules! verbose_eprintln {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let _ = writeln!(std::io::stderr(), $($arg)*);
    }};
}

/// Reverse-complement a DNA byte sequence in place.
pub fn reverse_complement(seq: &mut [u8]) {
    seq.reverse();
    for base in seq.iter_mut() {
        *base = complement(*base);
    }
}

/// Reverse-complement an exact `N`-byte DNA slice into a stack array without heap allocation,
/// returning `None` when `slice.len() != N`. Matches `cigar/modify.rs::rc_seq` byte-for-byte.
#[inline]
pub(crate) fn reverse_complement_bytes<const N: usize>(slice: &[u8]) -> Option<[u8; N]> {
    if slice.len() != N {
        return None;
    }
    let mut out = [0u8; N];
    out.copy_from_slice(slice);
    reverse_complement(&mut out);
    Some(out)
}

/// Complement a single DNA base.
pub fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'a' => b't',
        b't' => b'a',
        b'c' => b'g',
        b'g' => b'c',
        _ => b'N',
    }
}

/// Maximum inclusive coordinate span (`320,000` bp) scanned contiguously before
/// intersecting with sorted, merged `LoadedRegion` intervals on `chr`.
pub(crate) const MAX_CONTIGUOUS_REF_SCAN: i64 = 320_000;

/// Intersects `[eff_start, eff_end]` (`1 <= eff_start <= eff_end`) with all
/// `LoadedRegion`s on `chr`, returning sorted, merged, disjoint inclusive
/// `(start, end)` sub-intervals and their clamped total span (`<= 1 << 20`).
#[cold]
pub(crate) fn merged_loaded_subspans(
    reference: &crate::reference::Reference,
    chr: &str,
    eff_start: i32,
    eff_end: i32,
) -> (Vec<(i32, i32)>, usize) {
    let q_lo = eff_start as u32;
    let q_hi = eff_end as u32;
    let mut raw: Vec<(i32, i32)> = Vec::with_capacity(reference.loaded_regions.len());
    for lr in &reference.loaded_regions {
        if lr.chr == chr && lr.sequence_start <= lr.sequence_end {
            let s_u32 = lr.sequence_start.max(q_lo);
            let e_u32 = lr.sequence_end.min(q_hi);
            if s_u32 <= e_u32 {
                raw.push((s_u32 as i32, e_u32 as i32));
            }
        }
    }
    raw.sort_unstable_by_key(|&(s, _)| s);

    let mut merged: Vec<(i32, i32)> = Vec::with_capacity(raw.len());
    for (s, e) in raw {
        match merged.last_mut() {
            Some((_cs, ce)) if (s as i64) <= (*ce as i64) + 1 => {
                if e > *ce {
                    *ce = e;
                }
            }
            _ => merged.push((s, e)),
        }
    }

    let mut total_span: i64 = 0;
    for &(s, e) in &merged {
        total_span = total_span.saturating_add((e as i64) - (s as i64) + 1);
    }
    let clamped_span = total_span.clamp(0, 1 << 20) as usize;
    (merged, clamped_span)
}

/// Collect reference bases over the 1-based inclusive range `from..=to`.
///
/// Positions < 1 are skipped; positions missing from the reference render as
/// `missing` (`None` skips them entirely).
pub fn ref_bases_with(
    reference: &crate::reference::Reference,
    chr: &str,
    from: i32,
    to: i32,
    missing: Option<u8>,
) -> Vec<u8> {
    if to < from || to < 1 {
        return Vec::new();
    }
    let (eff_from, eff_to) = if missing.is_none() {
        let Some((min_s, max_e)) = reference.loaded_span_bounds(chr) else {
            return Vec::new();
        };
        if u64::from(min_s) > (to.max(0) as u64) {
            return Vec::new();
        }
        let min_i32 = i32::try_from(min_s).unwrap_or(i32::MAX);
        let max_i32 = i32::try_from(max_e).unwrap_or(i32::MAX);
        let clamped_from = from.max(1).max(min_i32);
        let clamped_to = to.min(max_i32);
        if clamped_to < clamped_from {
            return Vec::new();
        }
        if (clamped_to as i64) - (clamped_from as i64) > MAX_CONTIGUOUS_REF_SCAN
            && reference.loaded_regions.len() > 1
        {
            let (subspans, span) = merged_loaded_subspans(reference, chr, clamped_from, clamped_to);
            let mut sb = Vec::with_capacity(span);
            for (s, e) in subspans {
                for pos in s..=e {
                    if let Some(b) = reference.get_base(chr, pos as u32) {
                        sb.push(b);
                    }
                }
            }
            return sb;
        }
        (clamped_from, clamped_to)
    } else {
        (from.max(1), to)
    };
    let span = ((eff_to as i64) - (eff_from as i64) + 1).clamp(0, 1 << 20) as usize;
    let mut sb = Vec::with_capacity(span);
    for pos in eff_from..=eff_to {
        match reference.get_base(chr, pos as u32) {
            Some(b) => sb.push(b),
            None => {
                if let Some(fill) = missing {
                    sb.push(fill);
                }
            }
        }
    }
    sb
}

/// Like [`ref_bases_with`] but skipping positions missing from the reference.
pub fn ref_bases(
    reference: &crate::reference::Reference,
    chr: &str,
    from: i32,
    to: i32,
) -> Vec<u8> {
    ref_bases_with(reference, chr, from, to, None)
}

/// Appends reference bases over the 1-based inclusive range `start..=end` onto `out`
/// without clearing `out` first or allocating intermediate `Vec<u8>` / `String`.
pub(crate) fn push_ref_bases(
    out: &mut String,
    reference: &crate::reference::Reference,
    chr: &str,
    start: i32,
    end: i32,
) {
    if end < start || end < 1 {
        return;
    }
    let Some((min_s, max_e)) = reference.loaded_span_bounds(chr) else {
        return;
    };
    if u64::from(min_s) > (end.max(0) as u64) {
        return;
    }
    let min_i32 = i32::try_from(min_s).unwrap_or(i32::MAX);
    let max_i32 = i32::try_from(max_e).unwrap_or(i32::MAX);
    let eff_start = start.max(1).max(min_i32);
    let eff_end = end.min(max_i32);
    if eff_end < eff_start {
        return;
    }
    if (eff_end as i64) - (eff_start as i64) > MAX_CONTIGUOUS_REF_SCAN
        && reference.loaded_regions.len() > 1
    {
        let (subspans, span) = merged_loaded_subspans(reference, chr, eff_start, eff_end);
        if out.capacity() == 0 {
            out.reserve_exact(span);
        } else {
            out.reserve(span);
        }
        let base_len = out.len();
        for (s, e) in subspans {
            for pos in s..=e {
                if let Some(b) = reference.get_base(chr, pos as u32) {
                    if b.is_ascii() {
                        out.push(b as char);
                    } else {
                        out.truncate(base_len);
                        out.push_str(&String::from_utf8_lossy(&ref_bases(
                            reference, chr, eff_start, eff_end,
                        )));
                        return;
                    }
                }
            }
        }
        return;
    }
    let span = ((eff_end as i64) - (eff_start as i64) + 1).clamp(0, 1 << 20) as usize;
    if out.capacity() == 0 {
        out.reserve_exact(span);
    } else {
        out.reserve(span);
    }
    let base_len = out.len();
    for pos in eff_start..=eff_end {
        if let Some(b) = reference.get_base(chr, pos as u32) {
            if b.is_ascii() {
                out.push(b as char);
            } else {
                out.truncate(base_len);
                out.push_str(&String::from_utf8_lossy(&ref_bases(
                    reference, chr, eff_start, eff_end,
                )));
                return;
            }
        }
    }
}

/// Writes reference bases over the 1-based inclusive range `start..=end` into `out`,
/// clearing `out` first and reserving the span capacity without intermediate `Vec<u8>`
/// or `String` allocations (`L2`/`L8`).
pub fn ref_bases_into(
    out: &mut String,
    reference: &crate::reference::Reference,
    chr: &str,
    start: i32,
    end: i32,
) {
    out.clear();
    push_ref_bases(out, reference, chr, start, end);
}

/// Helper to construct a reference sequence from start to end position
/// (inclusive), as a lossy UTF-8 string.
///
/// Under 1-based coordinates.
pub fn join_ref(
    reference: &crate::reference::Reference,
    chr: &str,
    start: i32,
    end: i32,
) -> String {
    let mut out = String::new();
    ref_bases_into(&mut out, reference, chr, start, end);
    out
}

#[inline]
fn push_u64(buf: &mut String, mut v: u64) {
    let mut digits = [0_u8; 20];
    let mut idx = digits.len();
    loop {
        idx = idx.saturating_sub(1);
        if let Some(slot) = digits.get_mut(idx) {
            *slot = b'0' + (v % 10) as u8;
        }
        v /= 10;
        if v == 0 {
            break;
        }
    }
    if let Some(slice) = digits.get(idx..) {
        if let Ok(s) = std::str::from_utf8(slice) {
            buf.push_str(s);
        }
    }
}

/// Append decimal representation of `v` onto `buf` without heap allocation.
#[inline]
pub(crate) fn push_i32(buf: &mut String, v: i32) {
    if v < 0 {
        buf.push('-');
    }
    push_u32(buf, v.unsigned_abs());
}

/// Append decimal representation of `v` onto `buf` without heap allocation.
#[inline]
pub(crate) fn push_u32(buf: &mut String, v: u32) {
    push_u64(buf, u64::from(v));
}

/// Append decimal representation of `v` onto `buf` without heap allocation.
#[inline]
pub(crate) fn push_usize(buf: &mut String, v: usize) {
    push_u64(buf, v as u64);
}

/// Append decimal representation of `v` onto `buf` without heap allocation.
#[inline]
pub(crate) fn push_i64(buf: &mut String, v: i64) {
    if v < 0 {
        buf.push('-');
    }
    push_u64(buf, v.unsigned_abs());
}

/// Zero-allocation byte slice wrapper escaping terminal control characters,
/// non-ASCII bytes, and `\\` for safe diagnostic logging (`SEC-10b`).
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) struct SanitizedBytes<'a>(pub(crate) &'a [u8]);

impl std::fmt::Display for SanitizedBytes<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        use std::fmt::Write as _;
        for &b in self.0 {
            if b == b'\\' {
                f.write_str("\\\\")?;
            } else if (0x20..=0x7E).contains(&b) {
                f.write_char(b as char)?;
            } else {
                write!(f, "\\x{b:02x}")?;
            }
        }
        Ok(())
    }
}

impl std::fmt::Debug for SanitizedBytes<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(self, f)
    }
}

/// Multi-platform `>= 16 bp` universal sequencing adapter cores (checked forward + revcomp
/// against BND `consensus_tail`, `ins_side1`, and overlapping `<DUP>` read-through soft-clips).
pub(crate) const MULTI_PLATFORM_ADAPTER_CORES: &[&[u8]] = &[
    // Illumina / AVITI / Ultima:
    b"AGATCGGAAGAGCACA",
    b"AGATCGGAAGAGCGTC",
    b"CTGTCTCTTATACACATCT",
    b"TGGAATTCTCGGGTGCCAAGG",
    b"AATGATACGGCGACCACCGA",
    b"CAAGCAGAAGACGGCATACG",
    // MGI / BGISEQ / DNBSEQ:
    b"AAGTCGGAGGCCAAGC",
    b"AAGTCGGATCGTAGCC",
    // PacBio Onso SBB:
    b"ATCGATTCGTGCTCGATG",
    b"GTTGCTGAGTCGGAGACACG",
    // PacBio HiFi SMRTbell:
    b"ATCTCTCTCAACAACA",
    b"GGAGGAGGAAAAGAGA",
    // ONT LSK / Rapid:
    b"ACTTCGTTCAGTTACGTATT",
    b"GTTTTCGCATTTATCGTGAA",
    // Ion Torrent:
    b"CCATCTCATCCCTGCGTG",
    b"CCTCTCTATGGGCAGTCG",
];

/// Minimum boundary-anchored adapter prefix/suffix match length (`12 bp`, matching
/// `Configuration.SEED_2`) used when soft-clip tails are shorter than a full adapter motif.
pub(crate) const MIN_ADAPTER_PREFIX_LEN: usize = 12;

#[inline]
pub(crate) fn find_ascii_ci_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || haystack.len() < needle.len() {
        return None;
    }
    haystack
        .windows(needle.len())
        .position(|win| win.eq_ignore_ascii_case(needle))
}

#[inline]
pub(crate) fn rfind_ascii_ci_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || haystack.len() < needle.len() {
        return None;
    }
    haystack
        .windows(needle.len())
        .rposition(|win| win.eq_ignore_ascii_case(needle))
}

#[inline]
pub(crate) fn starts_with_ascii_ci(haystack: &[u8], prefix: &[u8]) -> bool {
    haystack
        .get(..prefix.len())
        .is_some_and(|sub| sub.eq_ignore_ascii_case(prefix))
}

#[inline]
pub(crate) fn ends_with_ascii_ci(haystack: &[u8], suffix: &[u8]) -> bool {
    haystack
        .len()
        .checked_sub(suffix.len())
        .and_then(|start| haystack.get(start..))
        .is_some_and(|sub| sub.eq_ignore_ascii_case(suffix))
}

/// Checks whether a soft-clip `tail` (`clip_is_right = true` for trailing 3' clip, `false` for
/// leading 5' clip) matches any universal [`MULTI_PLATFORM_ADAPTER_CORES`] motif or user `-x`
/// `adaptors` motif (forward + reverse-complement, ASCII case-insensitive), including
/// boundary-anchored prefix/suffix matching down to `Configuration.SEED_2`
/// ([`MIN_ADAPTER_PREFIX_LEN`], `12 bp`) when `12 <= tail.len() < motif.len()`.
pub(crate) fn clip_tail_matches_any_adapter(
    tail: &[u8],
    clip_is_right: bool,
    adaptors: &[String],
) -> bool {
    if tail.is_empty() {
        return false;
    }
    let tail_matches_long_motif = |motif: &[u8]| -> bool {
        if tail.len() >= motif.len() {
            return find_ascii_ci_subslice(tail, motif).is_some();
        }
        if tail.len() >= MIN_ADAPTER_PREFIX_LEN {
            if clip_is_right {
                if let Some(prefix) = motif.get(..tail.len()) {
                    return starts_with_ascii_ci(tail, prefix);
                }
            } else if let Some(suffix) = motif
                .len()
                .checked_sub(tail.len())
                .and_then(|s| motif.get(s..))
            {
                return ends_with_ascii_ci(tail, suffix);
            }
        }
        false
    };

    let mut rc_stack = [0u8; 64];
    for &core in MULTI_PLATFORM_ADAPTER_CORES {
        if tail_matches_long_motif(core) {
            return true;
        }
        if let Some(buf) = rc_stack.get_mut(..core.len()) {
            buf.copy_from_slice(core);
            reverse_complement(buf);
            if tail_matches_long_motif(buf) {
                return true;
            }
        } else {
            let mut rc = core.to_vec();
            reverse_complement(&mut rc);
            if tail_matches_long_motif(&rc) {
                return true;
            }
        }
    }

    for raw_ad in adaptors {
        let ad = raw_ad.trim().as_bytes();
        if ad.is_empty() {
            continue;
        }
        let mut rc_heap = Vec::new();
        let rc: &[u8] = if let Some(buf) = rc_stack.get_mut(..ad.len()) {
            buf.copy_from_slice(ad);
            reverse_complement(buf);
            buf
        } else {
            rc_heap.extend_from_slice(ad);
            reverse_complement(&mut rc_heap);
            rc_heap.as_slice()
        };
        if ad.len() >= MIN_ADAPTER_PREFIX_LEN {
            if tail_matches_long_motif(ad) || tail_matches_long_motif(rc) {
                return true;
            }
        } else if clip_is_right {
            if starts_with_ascii_ci(tail, ad) || starts_with_ascii_ci(tail, rc) {
                return true;
            }
        } else if ends_with_ascii_ci(tail, ad) || ends_with_ascii_ci(tail, rc) {
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_char_at_positive() {
        let seq = b"ACGT";
        assert_eq!(char_at(seq, 0), Some(b'A'));
        assert_eq!(char_at(seq, 3), Some(b'T'));
        assert_eq!(char_at(seq, 4), None);
    }

    #[test]
    fn test_char_at_negative() {
        let seq = b"ACGT";
        assert_eq!(char_at(seq, -1), Some(b'T'));
        assert_eq!(char_at(seq, -4), Some(b'A'));
        assert_eq!(char_at(seq, -5), None);
    }

    #[test]
    fn test_char_at_empty() {
        let seq: &[u8] = b"";
        assert_eq!(char_at(seq, 0), None);
        assert_eq!(char_at(seq, -1), None);
    }

    #[test]
    fn test_subseq_normal() {
        let seq = b"ACGTACGT";
        assert_eq!(subseq(seq, 2, 3), Some(b"GTA".as_ref()));
    }

    #[test]
    fn test_subseq_overflow() {
        let seq = b"ACGT";
        // Request goes past end — returns available suffix
        assert_eq!(subseq(seq, 2, 10), Some(b"GT".as_ref()));
    }

    #[test]
    fn test_subseq_out_of_bounds() {
        let seq = b"ACGT";
        assert_eq!(subseq(seq, 5, 1), None);
    }

    #[test]
    fn test_subseq_usize_max_saturation() {
        let seq = b"ACGT";
        assert_eq!(subseq(seq, 2, usize::MAX), Some(b"GT".as_ref()));
        assert_eq!(subseq(seq, 4, usize::MAX), Some(b"".as_ref()));
        assert_eq!(subseq(seq, usize::MAX, 1), None);
        assert_eq!(subseq(seq, usize::MAX, usize::MAX), None);
    }

    #[test]
    fn test_reverse_complement() {
        let mut seq = b"ACGT".to_vec();
        reverse_complement(&mut seq);
        assert_eq!(&seq, b"ACGT"); // palindrome
        let mut seq2 = b"AACG".to_vec();
        reverse_complement(&mut seq2);
        assert_eq!(&seq2, b"CGTT");
    }

    fn make_test_reference() -> crate::reference::Reference {
        let mut reference = crate::reference::Reference::new();
        let bases = b"ACGTACGTNNACGT".to_vec();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: bases.len() as u32,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), bases.clone());
        reference.region_sequences.push(bases);
        reference
    }

    #[test]
    fn ref_bases_into_matches_legacy() {
        let reference = make_test_reference();
        let mut scratch = String::new();
        for start in -2..=16 {
            for end in -2..=16 {
                ref_bases_into(&mut scratch, &reference, "chr1", start, end);
                let legacy = String::from_utf8_lossy(&ref_bases(&reference, "chr1", start, end))
                    .into_owned();
                assert_eq!(
                    scratch, legacy,
                    "mismatch for range {start}..={end}: got {scratch:?}, expected {legacy:?}"
                );
            }
        }
    }

    #[test]
    fn join_ref_capacity_exact() {
        let reference = make_test_reference();
        let s = join_ref(&reference, "chr1", 2, 10);
        assert_eq!(s, "CGTACGTNN");
        assert_eq!(s.len(), 9);
        assert_eq!(s.capacity(), 9);
    }

    #[test]
    fn reverse_complement_bytes_12_matches_rc_seq_and_checks_length() {
        assert_eq!(
            reverse_complement_bytes::<12>(b"AAACCCGGGTTN"),
            Some(*b"NAACCCGGGTTT")
        );

        for sample in [
            &b"AAACCCGGGTTN"[..],
            &b"AaCcGgTtNnXx"[..],
            &b"acgtACGTnN12"[..],
            &b"ttttggggcccc"[..],
        ] {
            let mut expected = sample.to_vec();
            reverse_complement(&mut expected);
            let got = reverse_complement_bytes::<12>(sample);
            assert_eq!(
                got.as_ref().map(|a| a.as_slice()),
                Some(expected.as_slice()),
                "mismatch for {sample:?}"
            );
        }

        assert_eq!(reverse_complement_bytes::<12>(b""), None);
        assert_eq!(reverse_complement_bytes::<12>(b"AAACCCGGGTT"), None);
        assert_eq!(reverse_complement_bytes::<12>(b"AAACCCGGGTTNN"), None);
    }

    #[test]
    fn verbose_eprintln_macro_formats_without_panic() {
        crate::verbose_eprintln!("verbose_eprintln smoke check: {} {}", "ok", 123);
    }

    #[test]
    fn stack_int_formatters_match_std_fmt() {
        for v in [
            i32::MIN,
            i32::MIN + 1,
            -1_000_000_000,
            -999,
            -10,
            -1,
            0,
            1,
            9,
            10,
            999,
            1_000_000_000,
            i32::MAX - 1,
            i32::MAX,
        ] {
            let mut buf = String::from("p:");
            push_i32(&mut buf, v);
            assert_eq!(buf, format!("p:{v}"), "push_i32 mismatch for {v}");
        }

        for v in [0_u32, 1, 9, 10, 42, 999_999, u32::MAX - 1, u32::MAX] {
            let mut buf = String::from("u:");
            push_u32(&mut buf, v);
            assert_eq!(buf, format!("u:{v}"), "push_u32 mismatch for {v}");
        }

        for v in [0_usize, 1, 9, 10, 12_345, usize::MAX - 1, usize::MAX] {
            let mut buf = String::from("z:");
            push_usize(&mut buf, v);
            assert_eq!(buf, format!("z:{v}"), "push_usize mismatch for {v}");
        }

        for v in [i64::MIN, -1, 0, 1, i64::MAX] {
            let mut buf = String::from("i64:");
            push_i64(&mut buf, v);
            assert_eq!(buf, format!("i64:{v}"), "push_i64 mismatch for {v}");
        }
    }

    #[test]
    fn batch12_ref_bases_clamps_to_loaded_span_with_u32_max_bounds() {
        let mut reference = crate::reference::Reference::new();
        reference.region_sequences.push(b"AC".to_vec());
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 10,
                sequence_end: u32::MAX,
            });

        // Must NOT wrap `u32::MAX as i32` to `-1` and drop loaded bases at 10..=11!
        let mut out = String::new();
        push_ref_bases(&mut out, &reference, "chr1", 1, 15);
        assert_eq!(out, "AC");
        assert_eq!(ref_bases(&reference, "chr1", 1, 15), b"AC");

        // Unloaded contig over a 50 Mbp span must short-circuit in O(1) via loaded_span_bounds
        // rather than walking 50,000,000 positions one-by-one.
        crate::reference::reset_get_base_calls();
        let t0 = std::time::Instant::now();
        let mut unloaded_out = String::new();
        push_ref_bases(&mut unloaded_out, &reference, "chr_unloaded", 1, 50_000_000);
        let unloaded_vec = ref_bases(&reference, "chr_unloaded", 1, 50_000_000);
        assert!(unloaded_out.is_empty());
        assert_eq!(unloaded_out.capacity(), 0);
        assert!(unloaded_vec.is_empty());
        assert_eq!(unloaded_vec.capacity(), 0);
        assert_eq!(
            crate::reference::get_base_calls(),
            0,
            "unloaded 50 Mbp span must short-circuit before calling Reference::get_base"
        );
        assert!(
            t0.elapsed() < std::time::Duration::from_secs(10),
            "unloaded 50 Mbp span hung: {:?}",
            t0.elapsed()
        );

        // When min_s > i32::MAX, querying `1..=50_000_000` must also short-circuit in O(1) via u64 check
        // rather than wrapping `min_s as i32` negative and scanning from 1.
        let mut high_ref = crate::reference::Reference::new();
        high_ref.region_sequences.push(b"G".to_vec());
        high_ref
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr_hi".to_string(),
                sequence_start: (i32::MAX as u32) + 100,
                sequence_end: u32::MAX,
            });
        crate::reference::reset_get_base_calls();
        let t1 = std::time::Instant::now();
        let mut hi_out = String::new();
        push_ref_bases(&mut hi_out, &high_ref, "chr_hi", 1, 50_000_000);
        let hi_vec = ref_bases(&high_ref, "chr_hi", 1, 50_000_000);
        assert!(hi_out.is_empty());
        assert_eq!(hi_out.capacity(), 0);
        assert!(hi_vec.is_empty());
        assert_eq!(hi_vec.capacity(), 0);
        assert_eq!(
            crate::reference::get_base_calls(),
            0,
            "high u32 loaded_span_bounds must short-circuit before calling Reference::get_base"
        );
        assert!(
            t1.elapsed() < std::time::Duration::from_secs(10),
            "high u32 loaded_span_bounds hung: {:?}",
            t1.elapsed()
        );

        // Missing fill `Some(b'N')` still preserves full requested width
        assert_eq!(
            ref_bases_with(&high_ref, "chr_hi", 2, 5, Some(b'N')),
            b"NNNN"
        );
    }

    #[test]
    fn test_sanitized_bytes_display_escapes_controls_and_backslash() {
        let raw = b"readA\\path\x1b[31mRED\n\r\t\0\x7f\xff~ !";
        let s = SanitizedBytes(raw);
        let expected = r"readA\\path\x1b[31mRED\x0a\x0d\x09\x00\x7f\xff~ !";
        assert_eq!(s.to_string(), expected);
        assert_eq!(format!("{s:?}"), expected);
    }

    #[test]
    fn batch12_ref_bases_and_join_ref_skip_disjoint_200mbp_gap() {
        let mut reference = crate::reference::Reference::new();
        let seq1: Vec<u8> = b"ACGT".repeat(325); // 1,300 bp covering 1..=1_300
        let seq_overlap: Vec<u8> = b"GTACGTGGGGTTTTAA".to_vec(); // 16 bp covering 1_295..=1_310
        let seq2: Vec<u8> = b"TGCA".repeat(200).into_iter().chain([b'C']).collect(); // 801 bp covering 199_999_800..=200_000_600

        reference.region_sequences.push(seq1.clone());
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 1_300,
            });
        reference.region_sequences.push(seq_overlap.clone());
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1_295,
                sequence_end: 1_310,
            });
        reference.region_sequences.push(seq2.clone());
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 199_999_800,
                sequence_end: 200_000_600,
            });

        let mut expected_bytes = seq1;
        expected_bytes.extend_from_slice(&seq_overlap[6..]); // 1_301..=1_310 (10 bp, no duplicate 1_295..=1_300)
        expected_bytes.extend_from_slice(&seq2[..201]); // 199_999_800..=200_000_000 (201 bp)
        assert_eq!(expected_bytes.len(), 1_511);

        crate::reference::reset_get_base_calls();
        let t0 = std::time::Instant::now();
        let joined = join_ref(&reference, "chr1", 1, 200_000_000);
        let elapsed_join = t0.elapsed();
        let join_calls = crate::reference::get_base_calls();

        crate::reference::reset_get_base_calls();
        let t1 = std::time::Instant::now();
        let raw_bases = ref_bases(&reference, "chr1", 1, 200_000_000);
        let elapsed_vec = t1.elapsed();
        let vec_calls = crate::reference::get_base_calls();

        assert_eq!(joined.as_bytes(), expected_bytes.as_slice());
        assert_eq!(raw_bases, expected_bytes);
        assert!(
            joined.capacity() <= 4_096,
            "join_ref across 200 Mbp unloaded gap must reserve merged loaded span, got capacity {}",
            joined.capacity()
        );
        assert!(
            raw_bases.capacity() <= 4_096,
            "ref_bases across 200 Mbp unloaded gap must reserve merged loaded span, got capacity {}",
            raw_bases.capacity()
        );
        assert_eq!(
            join_calls, 1_511,
            "join_ref must query only the 1,511 merged loaded positions across 200 Mbp gap, got {join_calls}"
        );
        assert_eq!(
            vec_calls, 1_511,
            "ref_bases must query only the 1,511 merged loaded positions across 200 Mbp gap, got {vec_calls}"
        );
        assert!(
            elapsed_join < std::time::Duration::from_secs(10),
            "join_ref across 200 Mbp unloaded gap hung: {elapsed_join:?}"
        );
        assert!(
            elapsed_vec < std::time::Duration::from_secs(10),
            "ref_bases across 200 Mbp unloaded gap hung: {elapsed_vec:?}"
        );
    }

    #[test]
    fn clip_tail_matches_any_adapter_covers_cores_boundary_prefixes_and_user_adaptors() {
        let empty_ad: &[String] = &[];

        // Empty and < 12 bp universal adapter fragments must NOT match.
        assert!(!clip_tail_matches_any_adapter(b"", true, empty_ad));
        assert!(!clip_tail_matches_any_adapter(b"", false, empty_ad));
        assert!(!clip_tail_matches_any_adapter(
            b"AGATCGGAAGA",
            true,
            empty_ad
        ));
        assert!(!clip_tail_matches_any_adapter(
            b"CTCTTCCGATC",
            false,
            empty_ad
        ));

        // Full >= 16 bp universal adapter subslices match forward + revcomp (case-insensitive)
        // regardless of surrounding read-through poly-A/index bases.
        assert!(clip_tail_matches_any_adapter(
            b"agatcggaagagcacacgtctgaactccagtcac",
            true,
            empty_ad
        ));
        assert!(clip_tail_matches_any_adapter(
            b"TTTTTTTTAATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
            false,
            empty_ad
        ));
        assert!(clip_tail_matches_any_adapter(
            b"CTGTCTCTTATACACATCTCCGAGCCCACGAGAC",
            true,
            empty_ad
        ));
        assert!(clip_tail_matches_any_adapter(
            b"AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",
            true,
            empty_ad
        ));

        // Boundary-anchored 12..core.len() prefixes (3' right clip) and suffixes (5' left clip):
        // revcomp("AGATCGGAAGAGCGTC") == "GACGCTCTTCCGATCT".
        assert!(clip_tail_matches_any_adapter(
            b"AGATCGGAAGAG",
            true,
            empty_ad
        ));
        assert!(clip_tail_matches_any_adapter(
            b"AGATCGGAAGAGC",
            true,
            empty_ad
        ));
        assert!(!clip_tail_matches_any_adapter(
            b"TCGGAAGAGCACA",
            true,
            empty_ad
        ));

        assert!(clip_tail_matches_any_adapter(
            b"CTCTTCCGATCT",
            false,
            empty_ad
        ));
        assert!(clip_tail_matches_any_adapter(
            b"GCTCTTCCGATCT",
            false,
            empty_ad
        ));
        assert!(!clip_tail_matches_any_adapter(
            b"GACGCTCTTCCGA",
            false,
            empty_ad
        ));

        // User `-x` (`adaptors`) custom motifs (>= 12 bp and < 12 bp, fwd + revcomp, lowercase-safe).
        let custom_long = vec!["cgatcgatcgatcgat".to_string()]; // palindrome
        assert!(clip_tail_matches_any_adapter(
            b"AAACCGATCGATCGATCGATTT",
            true,
            &custom_long
        ));
        assert!(clip_tail_matches_any_adapter(
            b"CGATCGATCGAT",
            true,
            &custom_long
        ));
        assert!(clip_tail_matches_any_adapter(
            b"ATCGATCGATCG",
            false,
            &custom_long
        ));

        let custom_short = vec!["tgaccagt".to_string()]; // revcomp = "actggtca"
        assert!(clip_tail_matches_any_adapter(
            b"TGACCAGTTTTT",
            true,
            &custom_short
        ));
        assert!(clip_tail_matches_any_adapter(
            b"AAAAACTGGTCA",
            false,
            &custom_short
        ));
        assert!(!clip_tail_matches_any_adapter(
            b"ACTGGTCAAAAA",
            false,
            &custom_short
        ));

        // Real-data provenance: GIAB HG002 `GRCh38` `chr21:17606640-17606725` non-adapter genomic sequence.
        let grch38_non_adapter =
            b"CTATGCTTCAACAAAATCTGCATACCTTACATGTTTTGTACTATTTTTTTTCACTCTACATACTACTTATCCATTAACTACTCTTC";
        for win in [
            &grch38_non_adapter[..12],
            &grch38_non_adapter[..13],
            &grch38_non_adapter[..30],
            &grch38_non_adapter[..],
        ] {
            assert!(!clip_tail_matches_any_adapter(win, true, empty_ad));
            assert!(!clip_tail_matches_any_adapter(win, false, empty_ad));
        }
    }
}
