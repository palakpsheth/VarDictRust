//! Local realignment and insertion adjustment — ports VariationRealigner.java.

use crate::reference::Reference;
use crate::types::{Pos0, Pos1};
use crate::variations::{
    get_variation, get_variation_maybe, get_variation_maybe_mut, Sclip, Variation, VariationMap,
};
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, OnceLock};

/// Maximum `realignlgins30` 3'-soft-clip window size (`1,024`) sorted into the scratch buffer
/// before falling back to caching a once-per-call sorted copy of `tmp3_by_pos` (`AR-07`).
const REALIGN_LGINS30_SORT_WINDOW_MAX: usize = 1_024;

#[cfg(test)]
thread_local! {
    static REALIGN_LGINS30_WINDOW_ELEMS_SUM: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static REALIGN_LGINS30_CANDIDATE_STEPS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static REALIGN_LGINS30_DENSE_FALLBACKS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
fn reset_realign_lgins30_window_stats() {
    REALIGN_LGINS30_WINDOW_ELEMS_SUM.with(|c| c.set(0));
    REALIGN_LGINS30_CANDIDATE_STEPS.with(|c| c.set(0));
    REALIGN_LGINS30_DENSE_FALLBACKS.with(|c| c.set(0));
}

#[cfg(test)]
fn realign_lgins30_window_stats() -> (usize, usize, usize) {
    (
        REALIGN_LGINS30_WINDOW_ELEMS_SUM.with(std::cell::Cell::get),
        REALIGN_LGINS30_CANDIDATE_STEPS.with(std::cell::Cell::get),
        REALIGN_LGINS30_DENSE_FALLBACKS.with(std::cell::Cell::get),
    )
}

#[inline]
pub(crate) fn btree_range_inclusive<K: Ord + Copy, V>(
    map: &BTreeMap<K, V>,
    lo: K,
    hi: K,
) -> impl Iterator<Item = (&K, &V)> {
    if lo <= hi {
        Some(map.range(lo..=hi))
    } else {
        None
    }
    .into_iter()
    .flatten()
}

#[cfg(test)]
#[inline]
pub(crate) fn btree_range_mut_inclusive<K: Ord + Copy, V>(
    map: &mut BTreeMap<K, V>,
    lo: K,
    hi: K,
) -> impl Iterator<Item = (&K, &mut V)> {
    if lo <= hi {
        Some(map.range_mut(lo..=hi))
    } else {
        None
    }
    .into_iter()
    .flatten()
}

/// Result of local insertion adjustment.
pub struct BaseInsertion {
    pub base_insert: i32,
    pub insertion_sequence: String,
    pub base_insert2: i32,
}

/// Adjusts the insertion position on a byte slice without allocating, returning
/// `(adjusted_bi, split_idx)` where `split_idx > 0` indicates rotating `ins` at `split_idx`.
/// Ports `VariationRealigner.java:2187-2201`.
pub(crate) fn adj_ins_pos_slice(
    mut bi: i32,
    ins: &[u8],
    reference: &Reference,
    chr: &str,
) -> (i32, usize) {
    let len = ins.len();
    if len == 0 {
        return (bi, 0);
    }
    let mut n = 1usize;
    while let Some(&ins_char) = ins.get(len.saturating_sub(n)) {
        if let Some(ref_char) = u32::try_from(bi)
            .ok()
            .and_then(|p| reference.get_base(chr, p))
        {
            if ref_char == ins_char {
                n += 1;
                if n > len {
                    n = 1;
                }
                bi = bi.saturating_sub(1);
                continue;
            }
        }
        break;
    }
    let split_idx = if n > 1 { len + 1 - n } else { 0 };
    (bi, split_idx)
}

/// Adjusts the insertion position if it falls in a repeat / homopolymer region.
/// Ports `VariationRealigner.java:2187-2201`.
pub fn adj_ins_pos(bi: i32, mut ins: String, reference: &Reference, chr: &str) -> BaseInsertion {
    let (adjusted_bi, split_idx) = adj_ins_pos_slice(bi, ins.as_bytes(), reference, chr);
    if split_idx > 0 && split_idx < ins.len() {
        if ins.is_char_boundary(split_idx) {
            // M-MEM-REUSE: rotating valid UTF-8 at a char boundary stays valid UTF-8 in place.
            let mut bytes = std::mem::take(&mut ins).into_bytes();
            bytes.rotate_left(split_idx);
            if let Ok(rotated) = String::from_utf8(bytes) {
                ins = rotated;
            }
        } else if let (Some(tail), Some(head)) = (
            ins.as_bytes().get(split_idx..),
            ins.as_bytes().get(..split_idx),
        ) {
            let mut new_ins = String::with_capacity(ins.len());
            new_ins.push_str(&String::from_utf8_lossy(tail));
            new_ins.push_str(&String::from_utf8_lossy(head));
            ins = new_ins;
        }
    }
    BaseInsertion {
        base_insert: adjusted_bi,
        insertion_sequence: ins,
        base_insert2: adjusted_bi,
    }
}

#[inline]
fn strip_markers(seq: &[u8]) -> std::borrow::Cow<'_, [u8]> {
    if !seq.contains(&b'#') && !seq.contains(&b'^') {
        std::borrow::Cow::Borrowed(seq)
    } else {
        std::borrow::Cow::Owned(
            seq.iter()
                .copied()
                .filter(|&b| b != b'#' && b != b'^')
                .collect(),
        )
    }
}

/// Returns the largest integer mismatch count `m <= mm_limit` satisfying
/// `(m as f64) / (len as f64) < 0.15`, or `None` when `len == 0` or `mm_limit < 0`.
#[inline]
fn max_allowed_mismatches(len: usize, mm_limit: i32) -> Option<usize> {
    if len == 0 || mm_limit < 0 {
        return None;
    }
    let mm_cap = usize::try_from(mm_limit).ok()?;
    let len_f64 = len as f64;
    let mut max_mm = ((len_f64 * 0.15) as usize).min(mm_cap).min(len);
    while max_mm < mm_cap && max_mm < len && ((max_mm + 1) as f64) / len_f64 < 0.15 {
        max_mm += 1;
    }
    while max_mm > 0 && (max_mm as f64) / len_f64 >= 0.15 {
        max_mm -= 1;
    }
    ((max_mm as f64) / len_f64 < 0.15).then_some(max_mm)
}

/// Check if seq1 matches seq2 with no more than MM mismatches and mismatches ratio < 0.15.
///
/// Ports `VariationRealigner.ismatch`.
pub fn is_match(seq1: &[u8], seq2: &[u8], dir: i32, mm_limit: i32) -> bool {
    let len = seq1.len();
    let Some(max_mm) = max_allowed_mismatches(len, mm_limit) else {
        return false;
    };
    let clean_seq2 = strip_markers(seq2);
    let limit = len.min(clean_seq2.len());
    let Some(s1) = seq1.get(..limit) else {
        return false;
    };

    let mut mm = 0usize;
    if dir == -1 {
        let start2 = clean_seq2.len().saturating_sub(limit);
        let Some(s2_tail) = clean_seq2.get(start2..) else {
            return false;
        };
        for (&base1, &base2) in s1.iter().zip(s2_tail.iter().rev()) {
            if base1 != base2 {
                mm += 1;
                if mm > max_mm {
                    return false;
                }
            }
        }
    } else {
        let Some(s2) = clean_seq2.get(..limit) else {
            return false;
        };
        for (&base1, &base2) in s1.iter().zip(s2.iter()) {
            if base1 != base2 {
                mm += 1;
                if mm > max_mm {
                    return false;
                }
            }
        }
    }

    mm <= max_mm && (mm as f64) / (len as f64) < 0.15
}

/// Check if sequence matches reference starting at position (1-based), in direction dir, with no more than mm_limit mismatches.
///
/// Ports `VariationRealigner.ismatchref`.
pub fn is_match_ref(
    sequence: &[u8],
    reference: &Reference,
    chr: &str,
    position: i32,
    dir: i32,
    mm_limit: i32,
) -> bool {
    let len = sequence.len();
    let Some(max_mm) = max_allowed_mismatches(len, mm_limit) else {
        return false;
    };

    if let (1 | -1, Some((prim_slice, prim_start))) = (dir, reference.primary_region_slice(chr)) {
        if let Ok(len_minus_1_i64) = i64::try_from(len.saturating_sub(1)) {
            let pos_i64 = i64::from(position);
            let (start_i64, end_i64) = if dir == 1 {
                (pos_i64, pos_i64.saturating_add(len_minus_1_i64))
            } else {
                (pos_i64.saturating_sub(len_minus_1_i64), pos_i64)
            };
            let prim_start_i64 = i64::from(prim_start);
            if start_i64 >= prim_start_i64 && end_i64 <= i64::from(i32::MAX) {
                if let Ok(off) = usize::try_from(start_i64 - prim_start_i64) {
                    if let Some(ref_sub) = off
                        .checked_add(len)
                        .and_then(|end| prim_slice.get(off..end))
                    {
                        let mut mm = 0usize;
                        for (&seq_ch, &ref_ch) in sequence.iter().zip(ref_sub.iter()) {
                            if seq_ch != ref_ch {
                                mm += 1;
                                if mm > max_mm {
                                    return false;
                                }
                            }
                        }
                        return mm <= max_mm && (mm as f64) / (len as f64) < 0.15;
                    }
                }
            }
        }
    }

    let mut mm = 0usize;
    for n in 0..len {
        let ref_ch = match i32::try_from(n)
            .ok()
            .and_then(|ni| dir.checked_mul(ni))
            .and_then(|off| position.checked_add(off))
            .and_then(|p| u32::try_from(p).ok())
            .and_then(|p| reference.get_base(chr, p))
        {
            Some(c) => c,
            None => return false,
        };

        let seq_idx = if dir == -1 { len - 1 - n } else { n };
        let Some(&seq_ch) = sequence.get(seq_idx) else {
            return false;
        };

        if seq_ch != ref_ch {
            mm += 1;
            if mm > max_mm {
                return false;
            }
        }
    }

    mm <= max_mm && (mm as f64) / (len as f64) < 0.15
}

/// Find breakpoint position.
///
/// Ports `VariationRealigner.findbp`.
pub fn find_bp(
    sequence: &[u8],
    start_position: i32,
    reference: &Reference,
    direction: i32,
    chr: &str,
    indel_size: i32,
    chr_len: u32,
) -> i32 {
    find_bp_with_mode(
        sequence,
        start_position,
        reference,
        direction,
        chr,
        indel_size,
        chr_len,
        false,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "ports VariationRealigner.findbp parameters plus explicit long-read indel scaling gate"
)]
pub(crate) fn find_bp_with_mode(
    sequence: &[u8],
    start_position: i32,
    reference: &Reference,
    direction: i32,
    chr: &str,
    indel_size: i32,
    chr_len: u32,
    long_indel_mode: bool,
) -> i32 {
    let maxmm = 3;
    let chr_len_i32 = i32::try_from(chr_len).unwrap_or(i32::MAX);
    let mut bp = 0;
    let mut score = 0;
    let search_cap = if long_indel_mode {
        indel_size.min(2_000)
    } else {
        // For `n >= 400`, `maxmm - n / 100 <= 3 - 4 = -1`, so `mm <= maxmm - n / 100`
        // is impossible (`mm >= 0`). Capping at 400 preserves 100% identical output
        // while preventing `-I 2147483647` (`indel_size == i32::MAX`) from spinning 2.1B times.
        indel_size.min(400)
    };

    for n in 0..search_cap {
        let allowed_mm = if long_indel_mode {
            (maxmm - n / 500).max(1)
        } else {
            maxmm - n / 100
        };
        let min_anchor_len = if long_indel_mode {
            8 + (n / 10).min(40)
        } else {
            8 + n / 10
        };
        let mut mm = 0;
        let mut i = 0;
        let mut m = crate::cigar::modify::ByteSet::new();

        while let Some(&seq_ch) = sequence.get(i) {
            let Some(ref_pos) = i32::try_from(i)
                .ok()
                .and_then(|ii| direction.checked_mul(ii))
                .and_then(|di| {
                    direction
                        .checked_mul(n)
                        .and_then(|dn| start_position.checked_add(dn))
                        .and_then(|p| p.checked_add(di))
                })
            else {
                break;
            };
            if ref_pos < 1 || ref_pos > chr_len_i32 {
                break;
            }

            let ref_ch = match reference.get_base(chr, ref_pos as u32) {
                Some(c) => c,
                None => break,
            };

            if seq_ch == ref_ch {
                m.insert(seq_ch);
            } else {
                mm += 1;
            }

            if mm > allowed_mm {
                break;
            }
            i += 1;
        }

        if m.len() < 3 {
            continue;
        }

        if mm <= allowed_mm
            && i as i32 >= (sequence.len() as i32) - 2
            && i as i32 >= min_anchor_len
            && i > 0
            && (mm as f64) / (i as f64) < 0.12
        {
            let Ok(lbp) = i32::try_from(
                i64::from(start_position) + i64::from(direction) * i64::from(n)
                    - i64::from(if direction < 0 { direction } else { 0 }),
            ) else {
                continue;
            };
            if mm == 0 && i == sequence.len() {
                return lbp;
            } else if (i as i32) - mm > score {
                bp = lbp;
                score = (i as i32) - mm;
            }
        }
    }

    bp
}

/// Find breakpoint insertion.
///
/// Ports `VariationRealigner.findbi`.
pub fn find_bi(
    seq: &[u8],
    position: i32,
    reference: &Reference,
    dir: i32,
    chr: &str,
    chr_len: u32,
) -> BaseInsertion {
    let maxmm = 3;
    let chr_len_i32 = i32::try_from(chr_len).unwrap_or(i32::MAX);
    let dir_ext = if dir == -1 { 1 } else { 0 };
    let mut score = 0;
    let mut bi = 0;
    let mut ins = String::new();
    let mut bi2 = 0;

    for n in 6..seq.len() {
        if position.saturating_add(6) >= chr_len_i32 {
            break;
        }

        let mut mm = 0;
        let mut i = 0;
        let mut m = crate::cigar::modify::ByteSet::new();

        while let Some(&seq_ch) = seq.get(i + n) {
            let Some(ref_pos) = i32::try_from(i)
                .ok()
                .and_then(|ii| dir.checked_mul(ii))
                .and_then(|di| position.checked_add(di))
                .and_then(|p| p.checked_sub(dir_ext))
            else {
                break;
            };
            if ref_pos < 1 || ref_pos > chr_len_i32 {
                break;
            }

            let ref_ch = match reference.get_base(chr, ref_pos as u32) {
                Some(c) => c,
                None => break,
            };

            if seq_ch != ref_ch {
                mm += 1;
            } else {
                m.insert(seq_ch);
            }

            if mm > maxmm {
                break;
            }
            i += 1;
        }

        let mnt = m.len() as i32;
        if mnt < 2 {
            continue;
        }

        let ratio = if i > 0 { (mm as f64) / (i as f64) } else { 0.0 };
        if (mnt >= 3 && (i + n) >= seq.len() - 1 && i >= 8 && ratio < 0.15)
            || (mnt >= 2 && mm == 0 && (i + n) == seq.len() && n >= 20 && i >= 8)
        {
            let mut insert = seq.get(..n).unwrap_or(&[]).to_vec();
            let mut extra = Vec::new();
            let mut ept = 0;

            while let (Some(&seq_ch1), Some(&seq_ch2)) = (seq.get(n + ept), seq.get(n + ept + 1)) {
                let ref_ch1 = i32::try_from(ept)
                    .ok()
                    .and_then(|ei| ei.checked_mul(dir))
                    .and_then(|off| position.checked_add(off))
                    .and_then(|p| p.checked_sub(dir_ext))
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|p| reference.get_base(chr, p));
                let ref_ch2 = i32::try_from(ept)
                    .ok()
                    .and_then(|ei| ei.checked_add(1))
                    .and_then(|ei1| ei1.checked_mul(dir))
                    .and_then(|off| position.checked_add(off))
                    .and_then(|p| p.checked_sub(dir_ext))
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|p| reference.get_base(chr, p));

                let matches1 = ref_ch1 == Some(seq_ch1);
                let matches2 = ref_ch2 == Some(seq_ch2);

                if !matches1 || !matches2 {
                    extra.push(seq_ch1);
                    ept += 1;
                } else {
                    break;
                }
            }

            if dir == -1 {
                let mut ins_vec = [insert, extra.clone()].concat();
                ins_vec.reverse();
                if !extra.is_empty() {
                    let insert_idx = ins_vec.len() - extra.len();
                    ins_vec.insert(insert_idx, b'&');
                }
                let ins_str = String::from_utf8_lossy(&ins_vec).into_owned();

                if mm == 0 && (i + n) == seq.len() {
                    let mut bi_val = position
                        .saturating_sub(1)
                        .saturating_sub(extra.len() as i32);
                    let mut ins_val = ins_str;
                    let mut bi2_val = position.saturating_sub(1);
                    if extra.is_empty() {
                        let tpl = adj_ins_pos(bi_val, ins_val, reference, chr);
                        bi_val = tpl.base_insert;
                        ins_val = tpl.insertion_sequence;
                        bi2_val = tpl.base_insert2;
                    }
                    return BaseInsertion {
                        base_insert: bi_val,
                        insertion_sequence: ins_val,
                        base_insert2: bi2_val,
                    };
                } else if (i as i32) - mm > score {
                    bi = position
                        .saturating_sub(1)
                        .saturating_sub(extra.len() as i32);
                    ins = ins_str;
                    bi2 = position.saturating_sub(1);
                    score = (i as i32) - mm;
                }
            } else {
                let mut s = -1;
                if !extra.is_empty() {
                    let mut tmp = insert;
                    tmp.push(b'&');
                    tmp.extend(&extra);
                    let ins_str = String::from_utf8_lossy(&tmp).into_owned();

                    if mm == 0 && (i + n) == seq.len() {
                        return BaseInsertion {
                            base_insert: position.saturating_add(s),
                            insertion_sequence: ins_str,
                            base_insert2: position
                                .saturating_add(s)
                                .saturating_add(extra.len() as i32),
                        };
                    } else if (i as i32) - mm > score {
                        bi = position.saturating_add(s);
                        ins = ins_str;
                        bi2 = position
                            .saturating_add(s)
                            .saturating_add(extra.len() as i32);
                        score = (i as i32) - mm;
                    }
                } else {
                    while s >= -(n as i32) {
                        let ins_ch = crate::util::char_at(&insert, s as isize);
                        let ref_ch = position
                            .checked_add(s)
                            .and_then(|p| u32::try_from(p).ok())
                            .and_then(|p| reference.get_base(chr, p));
                        if ins_ch.is_some() && ins_ch == ref_ch {
                            s -= 1;
                        } else {
                            break;
                        }
                    }

                    if s < -1 {
                        let shift = -(s + 1);
                        if shift > 0 {
                            let len_ins = insert.len();
                            let start_idx = len_ins.saturating_sub(shift as usize);
                            if let Some(suffix_slice) = insert.get(start_idx..) {
                                let suffix = suffix_slice.to_vec();
                                insert.truncate(start_idx);
                                insert = [suffix, insert].concat();
                            }
                        }
                    }

                    let ins_str = String::from_utf8_lossy(&insert).into_owned();

                    if mm == 0 && (i + n) == seq.len() {
                        let mut bi_val = position.saturating_add(s);
                        let mut ins_val = ins_str;
                        let mut bi2_val = position
                            .saturating_add(s)
                            .saturating_add(extra.len() as i32);
                        if extra.is_empty() {
                            let tpl = adj_ins_pos(bi_val, ins_val, reference, chr);
                            bi_val = tpl.base_insert;
                            ins_val = tpl.insertion_sequence;
                            bi2_val = tpl.base_insert2;
                        }
                        return BaseInsertion {
                            base_insert: bi_val,
                            insertion_sequence: ins_val,
                            base_insert2: bi2_val,
                        };
                    } else if (i as i32) - mm > score {
                        bi = position.saturating_add(s);
                        ins = ins_str;
                        bi2 = position
                            .saturating_add(s)
                            .saturating_add(extra.len() as i32);
                        score = (i as i32) - mm;
                    }
                }
            }
        }
    }

    if bi2 == bi && !ins.is_empty() && bi != 0 {
        let tpl = adj_ins_pos(bi, ins, reference, chr);
        bi = tpl.base_insert;
        ins = tpl.insertion_sequence;
    }

    BaseInsertion {
        base_insert: bi,
        insertion_sequence: ins,
        base_insert2: bi2,
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mismatch {
    pub mismatch_sequence: String,
    pub mismatch_position: i32,
    pub end: i32,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MismatchResult {
    pub mismatches: Vec<Mismatch>,
    pub scp: Vec<i32>,
    pub nm: i32,
    pub misp: i32,
    pub misnt: String,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct CompactMismatch {
    buf: [u8; 4],
    len: u8,
    end: u8,
    position: i32,
}

impl CompactMismatch {
    #[inline]
    fn from_slice(raw: &[u8], position: i32, end: u8) -> Self {
        let mut buf = [0u8; 4];
        let n = raw.len().min(buf.len());
        if let (Some(dst), Some(src)) = (buf.get_mut(..n), raw.get(..n)) {
            dst.copy_from_slice(src);
        }
        Self {
            buf,
            len: n as u8,
            end,
            position,
        }
    }

    #[inline]
    fn as_bytes(&self) -> &[u8] {
        self.buf.get(..usize::from(self.len)).unwrap_or(&[])
    }

    #[inline]
    fn into_mismatch(self) -> Mismatch {
        Mismatch {
            mismatch_sequence: String::from_utf8_lossy(self.as_bytes()).into_owned(),
            mismatch_position: self.position,
            end: i32::from(self.end),
        }
    }
}

#[derive(Clone, Debug, Default)]
struct CompactMismatches {
    inline: [CompactMismatch; 8],
    len: usize,
    overflow: Vec<CompactMismatch>,
}

impl CompactMismatches {
    #[inline]
    fn push(&mut self, item: CompactMismatch) {
        if let Some(slot) = self.inline.get_mut(self.len) {
            *slot = item;
            self.len += 1;
        } else {
            self.overflow.push(item);
        }
    }

    #[inline]
    fn len(&self) -> usize {
        self.len.saturating_add(self.overflow.len())
    }

    #[inline]
    fn iter(&self) -> impl Iterator<Item = &CompactMismatch> {
        self.inline
            .get(..self.len)
            .unwrap_or(&[])
            .iter()
            .chain(self.overflow.iter())
    }
}

/// Stack-allocated `[i32; 2]` buffer: `find_mm5_compact` and `find_mm3_compact` push at most 2 soft-clip positions.
#[derive(Clone, Copy, Debug, Default)]
struct CompactScp {
    buf: [i32; 2],
    len: u8,
}

impl CompactScp {
    #[inline]
    fn push(&mut self, pos: i32) {
        if let Some(slot) = self.buf.get_mut(usize::from(self.len)) {
            *slot = pos;
            self.len += 1;
        }
    }

    #[inline]
    fn as_slice(&self) -> &[i32] {
        self.buf.get(..usize::from(self.len)).unwrap_or(&[])
    }
}

#[derive(Clone, Debug, Default)]
struct CompactMismatchResult {
    mismatches: CompactMismatches,
    scp: CompactScp,
    nm: i32,
    misp: i32,
    misnt: Option<u8>,
}

impl CompactMismatchResult {
    fn into_mismatch_result(self) -> MismatchResult {
        MismatchResult {
            mismatches: self
                .mismatches
                .iter()
                .copied()
                .map(CompactMismatch::into_mismatch)
                .collect(),
            scp: self.scp.as_slice().to_vec(),
            nm: self.nm,
            misp: self.misp,
            misnt: self
                .misnt
                .map(|b| (b as char).to_string())
                .unwrap_or_default(),
        }
    }
}

#[inline]
fn format_compact_mismatch_key<'a>(
    raw: &'a [u8],
    stack_buf: &'a mut crate::types::StackBuf<16>,
    lossy_slot: &'a mut String,
    heap_fallback: &'a mut String,
) -> &'a str {
    use std::fmt::Write as _;
    let decoded: &str = match std::str::from_utf8(raw) {
        Ok(s) => s,
        Err(_) => {
            lossy_slot.clear();
            lossy_slot.push_str(&String::from_utf8_lossy(raw));
            lossy_slot.as_str()
        }
    };
    if let (Some(head), Some(tail)) = (decoded.get(..1), decoded.get(1..)) {
        if !tail.is_empty() {
            *stack_buf = crate::types::StackBuf::new();
            if write!(stack_buf, "{head}&{tail}").is_ok() {
                return stack_buf.as_str();
            }
            heap_fallback.clear();
            let _ = write!(heap_fallback, "{head}&{tail}");
            return heap_fallback.as_str();
        }
    }
    decoded
}

/// Fast single-base lookup via a pre-fetched [`Reference::primary_region_slice`],
/// falling back cleanly to [`Reference::get_base`] outside `prim_ref`.
#[inline]
fn fast_ref_base(
    prim_ref: Option<(&[u8], u32)>,
    reference: &Reference,
    chr: &str,
    pos: i32,
) -> Option<u8> {
    let pos_u32 = u32::try_from(pos).ok()?;
    if let Some((prim_slice, prim_start)) = prim_ref {
        if let Some(off) = pos_u32
            .checked_sub(prim_start)
            .and_then(|d| usize::try_from(d).ok())
        {
            if let Some(&b) = prim_slice.get(off) {
                return Some(b);
            }
        }
    }
    reference.get_base(chr, pos_u32)
}

/// Architecture-independent 8-byte raw ASCII SWAR forward exact-match scanner
/// (`u64::from_le_bytes`, `(w_seq ^ w_ref).trailing_zeros() / 8`).
///
/// Uses SWAR word-parallel zero-byte/mismatch lane detection (Warren, *Hacker's Delight*,
/// 2nd ed. 2012, §6-1) over raw ASCII bases, preserving exact 16-symbol NC-IUB/IUPAC byte
/// equality (`'N' == 'N'`, `'R' == 'R'`, `'R' != 'N'`; Cornish-Bowden, *Nucleic Acids Res.*
/// 1985, `doi:10.1093/nar/13.9.3021`) and falling back cleanly to scalar
/// [`Reference::get_base`] outside `prim_ref`.
#[inline]
fn forward_swar_match_len(
    seq: &[u8],
    seq_start_idx: usize,
    prim_ref: Option<(&[u8], u32)>,
    reference: &Reference,
    chr: &str,
    ref_start_pos: i32,
) -> usize {
    let Some(seq_tail) = seq.get(seq_start_idx..) else {
        return 0;
    };
    if ref_start_pos < 0 || seq_tail.is_empty() {
        return 0;
    }
    let mut matched = 0usize;
    if let (Some((prim_slice, prim_start)), Ok(ref_start_u32)) =
        (prim_ref, u32::try_from(ref_start_pos))
    {
        if let Some(ref_tail) = ref_start_u32
            .checked_sub(prim_start)
            .and_then(|d| usize::try_from(d).ok())
            .and_then(|r_off| prim_slice.get(r_off..))
        {
            let max_i32_span =
                usize::try_from((i32::MAX as u32) - ref_start_u32 + 1).unwrap_or(usize::MAX);
            let overlap_len = seq_tail.len().min(ref_tail.len()).min(max_i32_span);
            if let (Some(seq_sub), Some(ref_sub)) =
                (seq_tail.get(..overlap_len), ref_tail.get(..overlap_len))
            {
                let (seq_words, seq_rem) = seq_sub.as_chunks::<8>();
                let (ref_words, ref_rem) = ref_sub.as_chunks::<8>();
                for (&s_arr, &r_arr) in seq_words.iter().zip(ref_words.iter()) {
                    let diff = u64::from_le_bytes(s_arr) ^ u64::from_le_bytes(r_arr);
                    if diff != 0 {
                        return matched + (diff.trailing_zeros() / 8) as usize;
                    }
                    matched += 8;
                }
                for (&sb, &rb) in seq_rem.iter().zip(ref_rem.iter()) {
                    if sb != rb {
                        return matched;
                    }
                    matched += 1;
                }
            }
        }
    }
    while let Some(&c_seq) = seq_start_idx.checked_add(matched).and_then(|i| seq.get(i)) {
        let Some(pos) = i32::try_from(matched)
            .ok()
            .and_then(|mi| ref_start_pos.checked_add(mi))
        else {
            break;
        };
        if fast_ref_base(prim_ref, reference, chr, pos) == Some(c_seq) {
            matched += 1;
        } else {
            break;
        }
    }
    matched
}

/// Architecture-independent 8-byte raw ASCII SWAR reverse exact-match scanner
/// (`u64::from_le_bytes`, `(w_seq ^ w_ref).leading_zeros() / 8`).
///
/// Uses SWAR word-parallel mismatch lane detection from the highest byte lane
/// (Warren, *Hacker's Delight*, 2nd ed. 2012, §6-1), preserving exact 16-symbol
/// NC-IUB/IUPAC byte equality (`'N' == 'N'`, `'R' == 'R'`, `'R' != 'N'`;
/// Cornish-Bowden, *Nucleic Acids Res.* 1985, `doi:10.1093/nar/13.9.3021`) and
/// falling back cleanly to scalar [`Reference::get_base`] outside `prim_ref`.
#[inline]
fn reverse_swar_match_len(
    seq: &[u8],
    seq_right_idx: usize,
    prim_ref: Option<(&[u8], u32)>,
    reference: &Reference,
    chr: &str,
    ref_right_pos: i32,
) -> usize {
    let Some(seq_head) = seq.get(..=seq_right_idx) else {
        return 0;
    };
    if ref_right_pos < 0 || seq_head.is_empty() {
        return 0;
    }
    let mut matched = 0usize;
    if let (Some((prim_slice, prim_start)), Ok(ref_right_u32)) =
        (prim_ref, u32::try_from(ref_right_pos))
    {
        if let Some(ref_head) = ref_right_u32
            .checked_sub(prim_start)
            .and_then(|d| usize::try_from(d).ok())
            .and_then(|r_off| prim_slice.get(..=r_off))
        {
            let overlap_len = seq_head.len().min(ref_head.len());
            if let (Some(seq_sub), Some(ref_sub)) = (
                seq_head.get(seq_head.len() - overlap_len..),
                ref_head.get(ref_head.len() - overlap_len..),
            ) {
                let (seq_rem, seq_words) = seq_sub.as_rchunks::<8>();
                let (ref_rem, ref_words) = ref_sub.as_rchunks::<8>();
                for (&s_arr, &r_arr) in seq_words.iter().rev().zip(ref_words.iter().rev()) {
                    let diff = u64::from_le_bytes(s_arr) ^ u64::from_le_bytes(r_arr);
                    if diff != 0 {
                        return matched + (diff.leading_zeros() / 8) as usize;
                    }
                    matched += 8;
                }
                for (&sb, &rb) in seq_rem.iter().rev().zip(ref_rem.iter().rev()) {
                    if sb != rb {
                        return matched;
                    }
                    matched += 1;
                }
            }
        }
    }
    while let Some(s_idx) = seq_right_idx.checked_sub(matched) {
        let Some(&c_seq) = seq.get(s_idx) else {
            break;
        };
        let Some(pos) = i32::try_from(matched)
            .ok()
            .and_then(|mi| ref_right_pos.checked_sub(mi))
        else {
            break;
        };
        if fast_ref_base(prim_ref, reference, chr, pos) == Some(c_seq) {
            matched += 1;
        } else {
            break;
        }
    }
    matched
}

/// Ports `VariationRealigner.findMM5` using 8-byte raw ASCII SWAR (`u64::from_le_bytes`,
/// `(w_seq ^ w_ref).leading_zeros() / 8`; Warren 2012 *Hacker's Delight* §6-1)
/// over [`Reference::primary_region_slice`], preserving exact 16-symbol NC-IUB/IUPAC byte
/// equality (Cornish-Bowden 1985, `doi:10.1093/nar/13.9.3021`).
fn find_mm5_compact(
    reference: &Reference,
    chr: &str,
    position: i32,
    wupseq: &[u8],
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    fix_n2_scan: bool,
) -> CompactMismatchResult {
    let clean_seq2 = strip_markers(wupseq);
    let prim_ref = reference.primary_region_slice(chr);

    let longmm = 3;
    let mut mismatches = CompactMismatches::default();
    let mut n = 0;
    let mut mn: i32 = 0;
    let mut mcnt = 0;
    let mut mm_buf = [0u8; 3];
    let mut mm_len = 0usize;
    let mut sc5p = CompactScp::default();

    let clean_len_i32 = i32::try_from(clean_seq2.len()).unwrap_or(i32::MAX);
    loop {
        let seq_idx = clean_len_i32.saturating_sub(1).saturating_sub(n);
        let Some(&c_seq) = usize::try_from(seq_idx)
            .ok()
            .and_then(|idx| clean_seq2.get(idx))
        else {
            break;
        };
        let Some(ref_pos) = position.checked_sub(n) else {
            break;
        };

        if let Some(c_ref) = fast_ref_base(prim_ref, reference, chr, ref_pos) {
            if c_seq != c_ref && mcnt < longmm {
                mm_len += 1;
                let start = mm_buf.len().saturating_sub(mm_len);
                if let Some(slot) = mm_buf.get_mut(start) {
                    *slot = c_seq;
                }
                let raw = mm_buf.get(start..).unwrap_or(&[]);
                mismatches.push(CompactMismatch::from_slice(raw, ref_pos, 5));
                n += 1;
                mcnt += 1;
                continue;
            }
        }
        break;
    }
    if let Some(p_next) = position.checked_add(1) {
        sc5p.push(p_next);
    }

    let mut misp = 0;
    let mut misnt: Option<u8> = None;
    if mm_len == 1 {
        let seq_idx = clean_len_i32.saturating_sub(1).saturating_sub(n);
        if let (Ok(s_right), Some(r_right)) = (usize::try_from(seq_idx), position.checked_sub(n)) {
            let run =
                reverse_swar_match_len(&clean_seq2, s_right, prim_ref, reference, chr, r_right);
            let run_i32 = i32::try_from(run).unwrap_or(i32::MAX);
            n = n.saturating_add(run_i32);
            mn = mn.saturating_add(run_i32);
        }

        if mn > 1 {
            let mut n2: i32 = 0;
            let mut misaligned_mm: Option<(i32, u8)> = None;
            if fix_n2_scan {
                let mm2_seq_idx = (clean_seq2.len() as i64) - 1 - i64::from(n);
                let mm2_pos_opt = position.checked_sub(n);
                let mm2_base_opt = usize::try_from(mm2_seq_idx)
                    .ok()
                    .and_then(|idx| clean_seq2.get(idx).copied());
                if let (Some(mp2), Some(mb2)) = (mm2_pos_opt, mm2_base_opt) {
                    if let (Ok(s2_right), Some(r2_right)) =
                        (usize::try_from(mm2_seq_idx - 1), mp2.checked_sub(1))
                    {
                        let run2 = reverse_swar_match_len(
                            &clean_seq2,
                            s2_right,
                            prim_ref,
                            reference,
                            chr,
                            r2_right,
                        );
                        n2 = i32::try_from(run2).unwrap_or(i32::MAX);
                    }
                    if n2 > 2 {
                        misaligned_mm = Some((mp2, mb2));
                    }
                }
            }
            // Under default `--compat=vardictjava` (`!fix_n2_scan`), Java's n2-scanning loop
            // guard is `-1 - n - 1 - n2 >= 0` (dropped `seq.length()`), which never executes;
            // under `Switch 45` (`fix_n2_scan`), `n2 > 2` records `misp`/`misnt` and shifts
            // the 5' soft-clip probe to `position - n - n2`.
            if let Some((mp2, mb2)) = misaligned_mm {
                misp = mp2;
                misnt = Some(mb2);
                if let Some(target_pos) = position.checked_sub(n).and_then(|p| p.checked_sub(n2)) {
                    sc5p.push(target_pos);
                    if let Some(sclip) = soft_clips_5_end.get_mut(&target_pos) {
                        sclip.used = true;
                    }
                }
                mn = mn.saturating_add(n2);
            } else if let Some(target_pos) = position.checked_sub(n) {
                sc5p.push(target_pos);
                if let Some(sclip) = soft_clips_5_end.get_mut(&target_pos) {
                    sclip.used = true;
                }
            }
        }
    }

    CompactMismatchResult {
        mismatches,
        scp: sc5p,
        nm: mn,
        misp,
        misnt,
    }
}

/// Find mismatches and softclipping positions at the 5' end.
///
/// Ports `VariationRealigner.findMM5`.
pub fn find_mm5(
    reference: &Reference,
    chr: &str,
    position: i32,
    wupseq: &[u8],
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
) -> MismatchResult {
    find_mm5_compact(reference, chr, position, wupseq, soft_clips_5_end, false)
        .into_mismatch_result()
}

/// Ports `VariationRealigner.findMM3` using 8-byte raw ASCII SWAR (`u64::from_le_bytes`,
/// `(w_seq ^ w_ref).trailing_zeros() / 8`; Warren 2012 *Hacker's Delight* §6-1)
/// over [`Reference::primary_region_slice`], preserving exact 16-symbol NC-IUB/IUPAC byte
/// equality (Cornish-Bowden 1985, `doi:10.1093/nar/13.9.3021`).
fn find_mm3_compact(
    reference: &Reference,
    chr: &str,
    p: i32,
    sanpseq: &[u8],
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
) -> CompactMismatchResult {
    let clean_seq2 = strip_markers(sanpseq);
    let prim_ref = reference.primary_region_slice(chr);

    let longmm = 3;
    let mut mismatches = CompactMismatches::default();
    let mut mn: i32 = 0;
    let mut mcnt = 0;
    let mut sc3p = CompactScp::default();
    let mut mm_buf = [0u8; 4];
    let mut mm_len = 0usize;

    let mut n = forward_swar_match_len(&clean_seq2, 0, prim_ref, reference, chr, p);
    let tbp_opt = i32::try_from(n).ok().and_then(|ni| p.checked_add(ni));
    if let Some(tbp) = tbp_opt {
        sc3p.push(tbp);
    }

    while mcnt <= longmm {
        let (Some(&c_seq), Some(tbp)) = (clean_seq2.get(n), tbp_opt) else {
            break;
        };
        let ref_ch = i32::try_from(n)
            .ok()
            .and_then(|ni| p.checked_add(ni))
            .and_then(|pos| fast_ref_base(prim_ref, reference, chr, pos));
        if let Some(c_ref) = ref_ch {
            if c_ref != c_seq {
                if let Some(slot) = mm_buf.get_mut(mm_len) {
                    *slot = c_seq;
                }
                mm_len += 1;
                let raw = mm_buf.get(..mm_len).unwrap_or(&[]);
                mismatches.push(CompactMismatch::from_slice(raw, tbp, 3));
                n += 1;
                mcnt += 1;
                continue;
            }
        }
        break;
    }

    let mut misp = 0;
    let mut misnt = None;
    if mm_len == 1 {
        if let Some(ref_pos_b) = i32::try_from(n).ok().and_then(|ni| p.checked_add(ni)) {
            let run = forward_swar_match_len(&clean_seq2, n, prim_ref, reference, chr, ref_pos_b);
            n = n.saturating_add(run);
            mn = i32::try_from(run).unwrap_or(i32::MAX);
        }

        if mn > 1 {
            let mut n2 = 0i32;
            if let (Some(seq_start_c), Some(ref_pos_c)) = (
                n.checked_add(1),
                i32::try_from(n)
                    .ok()
                    .and_then(|ni| p.checked_add(ni))
                    .and_then(|pos| pos.checked_add(1)),
            ) {
                let run2 = forward_swar_match_len(
                    &clean_seq2,
                    seq_start_c,
                    prim_ref,
                    reference,
                    chr,
                    ref_pos_c,
                );
                n2 = i32::try_from(run2).unwrap_or(i32::MAX);
            }

            if n2 > 2
                && usize::try_from(n2)
                    .ok()
                    .and_then(|n2u| n.checked_add(n2u))
                    .and_then(|idx| idx.checked_add(1))
                    .is_some_and(|idx| idx < clean_seq2.len())
            {
                if let Some(base_pos) = i32::try_from(n).ok().and_then(|ni| p.checked_add(ni)) {
                    misp = base_pos;
                    misnt = clean_seq2.get(n).copied();
                    if let Some(target_pos) = base_pos.checked_add(n2) {
                        sc3p.push(target_pos);
                        if let Some(sclip) = soft_clips_3_end.get_mut(&target_pos) {
                            sclip.used = true;
                        }
                    }
                }
                mn = mn.saturating_add(n2);
            } else if let Some(target_pos) = i32::try_from(n).ok().and_then(|ni| p.checked_add(ni))
            {
                sc3p.push(target_pos);
                if let Some(sclip) = soft_clips_3_end.get_mut(&target_pos) {
                    sclip.used = true;
                }
            }
        }
    }

    CompactMismatchResult {
        mismatches,
        scp: sc3p,
        nm: mn,
        misp,
        misnt,
    }
}

/// Find mismatches and softclipping positions at the 3' end.
///
/// Ports `VariationRealigner.findMM3`.
pub fn find_mm3(
    reference: &Reference,
    chr: &str,
    p: i32,
    sanpseq: &[u8],
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
) -> MismatchResult {
    find_mm3_compact(reference, chr, p, sanpseq, soft_clips_3_end).into_mismatch_result()
}

#[derive(Debug, Clone, Eq, PartialEq)]
pub struct SortPositionDescription {
    pub position: i32,
    pub description_string: String,
    pub count: i32,
}

/// Ports `VariationRealigner.fillAndSortTmp`.
pub fn fill_and_sort_tmp(
    changes: &BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
) -> Vec<SortPositionDescription> {
    let mut tmp = Vec::new();
    for (&position, map) in changes {
        for (description_string, &count) in map {
            tmp.push(SortPositionDescription {
                position,
                description_string: description_string.clone(),
                count,
            });
        }
    }
    tmp.sort_by(|o1, o2| {
        let f = o2.count.cmp(&o1.count);
        if f != std::cmp::Ordering::Equal {
            return f;
        }
        let f = o1.position.cmp(&o2.position);
        if f != std::cmp::Ordering::Equal {
            return f;
        }
        o2.description_string.cmp(&o1.description_string)
    });
    tmp
}

type AdaptorMapPair = (BTreeMap<Vec<u8>, i32>, BTreeMap<Vec<u8>, i32>);

/// Fill adaptor maps from sequence string list.
#[deprecated(
    since = "1.0.10",
    note = "no public replacement; internal adaptor seed matching runs via realign::realign_indels and vardictrust_core::run"
)]
pub fn fill_adaptor_maps(adaptor_seqs: &[String]) -> AdaptorMapPair {
    if adaptor_seqs.is_empty() {
        return (BTreeMap::new(), BTreeMap::new());
    }
    let mut adaptor_forward = BTreeMap::new();
    let mut adaptor_reverse = BTreeMap::new();
    let adseed = 6;
    for sequence in adaptor_seqs {
        let seq_bytes = sequence.as_bytes();
        for i in 0..=6 {
            // Ports VarDictLauncher.java:108:
            //   for (int i = 0; i <= 6 && i + Configuration.ADSEED < sequence.length(); i++)
            if i + adseed >= seq_bytes.len() {
                break;
            }
            let Some(forward_slice) = seq_bytes.get(i..i + adseed) else {
                break;
            };
            let forward_seed = forward_slice.to_vec();
            // Ports VarDictLauncher.java:110 -> Utils.java:234-244 ->
            // htsjdk.samtools.util.SequenceUtil.complement(byte), which complements
            // only ACGTacgt and returns any other byte unchanged.
            let comp_reverse_seed: Vec<u8> = forward_seed
                .iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    b'a' => b't',
                    b'c' => b'g',
                    b'g' => b'c',
                    b't' => b'a',
                    other => other,
                })
                .collect();
            adaptor_forward.insert(forward_seed, (i + 1) as i32);
            adaptor_reverse.insert(comp_reverse_seed, (i + 1) as i32);
        }
    }
    (adaptor_forward, adaptor_reverse)
}

#[derive(Clone, Debug, Default)]
pub(crate) struct AdaptorSet(Option<Arc<rustc_hash::FxHashSet<[u8; 6]>>>);

impl AdaptorSet {
    #[inline]
    pub(crate) fn contains_seed(&self, seed: &[u8; 6]) -> bool {
        self.0.as_ref().is_some_and(|set| set.contains(seed))
    }
}

type AdaptorSetPair = (AdaptorSet, AdaptorSet);

static ADAPTOR_SET_CACHE: OnceLock<Mutex<rustc_hash::FxHashMap<Vec<String>, AdaptorSetPair>>> =
    OnceLock::new();

fn adaptor_set_cache() -> &'static Mutex<rustc_hash::FxHashMap<Vec<String>, AdaptorSetPair>> {
    ADAPTOR_SET_CACHE.get_or_init(|| Mutex::new(rustc_hash::FxHashMap::default()))
}

pub(crate) fn fill_adaptor_sets(adaptor_seqs: &[String]) -> AdaptorSetPair {
    if adaptor_seqs.is_empty() {
        return (AdaptorSet::default(), AdaptorSet::default());
    }
    let hit = match adaptor_set_cache().lock() {
        Ok(cache) => cache.get(adaptor_seqs).cloned(),
        Err(_) => None,
    };
    if let Some(pair) = hit {
        return pair;
    }
    let mut adaptor_forward = rustc_hash::FxHashSet::default();
    let mut adaptor_reverse = rustc_hash::FxHashSet::default();
    let adseed = 6;
    for sequence in adaptor_seqs {
        let seq_bytes = sequence.as_bytes();
        for i in 0..=6 {
            if i + adseed >= seq_bytes.len() {
                break;
            }
            let Some(slice) = seq_bytes.get(i..i + adseed) else {
                break;
            };
            let mut forward_seed = [0u8; 6];
            forward_seed.copy_from_slice(slice);
            let mut comp_reverse_seed = [0u8; 6];
            for (dst, &b) in comp_reverse_seed.iter_mut().zip(forward_seed.iter().rev()) {
                *dst = match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    b'a' => b't',
                    b'c' => b'g',
                    b'g' => b'c',
                    b't' => b'a',
                    other => other,
                };
            }
            adaptor_forward.insert(forward_seed);
            adaptor_reverse.insert(comp_reverse_seed);
        }
    }
    let built = (
        if adaptor_forward.is_empty() {
            AdaptorSet(None)
        } else {
            AdaptorSet(Some(Arc::new(adaptor_forward)))
        },
        if adaptor_reverse.is_empty() {
            AdaptorSet(None)
        } else {
            AdaptorSet(Some(Arc::new(adaptor_reverse)))
        },
    );
    if let Ok(mut cache) = adaptor_set_cache().lock() {
        if cache.len() < 16 {
            cache.insert(adaptor_seqs.to_vec(), built.clone());
        }
    }
    built
}

#[cfg(test)]
mod task3_tests {
    use super::*;
    use rustc_hash::FxHashMap;

    /// s8 INV-SV guard: `fill_adaptor_maps` / `fill_adaptor_sets` may only cache keyed by exact
    /// input. A global (non-keyed) cache would return `ma` for input `b`.
    #[test]
    #[expect(deprecated, reason = "verifies 1.0.x SemVer shim fill_adaptor_maps")]
    fn fill_adaptor_maps_is_keyed_by_input_contents() {
        let empty = fill_adaptor_maps(&[]);
        assert!(empty.0.is_empty() && empty.1.is_empty());

        let a = vec!["ACGTACGTACGT".to_string()];
        let b = vec!["TTTTTTTTTTTT".to_string()];
        let ma1 = fill_adaptor_maps(&a);
        let ma2 = fill_adaptor_maps(&a);
        assert_eq!(
            ma1, ma2,
            "same adaptor input must yield identical maps (cache hit must be exact)"
        );
        assert!(ma1.0.keys().all(|k| k.len() == 6));
        let mb = fill_adaptor_maps(&b);
        assert_ne!(
            ma1.0, mb.0,
            "different adaptor input must not reuse a cached forward map"
        );
        assert_ne!(
            ma1.1, mb.1,
            "different adaptor input must not reuse a cached reverse map"
        );
        // Empty input after fills must still return empty maps (fast path
        // skips the cache; the empty key must never collide with a fill).
        let empty_after = fill_adaptor_maps(&[]);
        assert!(empty_after.0.is_empty() && empty_after.1.is_empty());

        let empty_sets = fill_adaptor_sets(&[]);
        assert!(!empty_sets.0.contains_seed(b"ACGTAC"));
        let sa1 = fill_adaptor_sets(&a);
        let sa2 = fill_adaptor_sets(&a);
        assert!(sa1.0.contains_seed(b"ACGTAC") && sa2.0.contains_seed(b"ACGTAC"));
        assert!(sa1.1.contains_seed(b"GTACGT") && sa2.1.contains_seed(b"GTACGT"));
        let sb = fill_adaptor_sets(&b);
        assert!(sb.0.contains_seed(b"TTTTTT") && !sb.0.contains_seed(b"ACGTAC"));
        assert!(sb.1.contains_seed(b"AAAAAA") && !sb.1.contains_seed(b"GTACGT"));
    }

    /// Ports `VarDictLauncher.java:106-117` (`i <= 6 && i + ADSEED < sequence.length()`)
    /// and `Utils.java:228-244` (`htsjdk.samtools.util.SequenceUtil.complement(byte)`).
    #[test]
    #[expect(deprecated, reason = "verifies 1.0.x SemVer shim fill_adaptor_maps")]
    fn fill_adaptor_maps_java_seed_count() {
        let base_alphabet = b"ACGTGHKMRSTVWY";
        for len in 0..=14usize {
            let seq: String = (0..len)
                .map(|idx| base_alphabet[(idx * 3 + len) % base_alphabet.len()] as char)
                .collect();
            let (fwd, rev) = fill_adaptor_maps(std::slice::from_ref(&seq));
            let expected_count = (0..=6usize).filter(|&i| i + 6 < len).count();
            assert_eq!(
                fwd.len(),
                expected_count,
                "forward seed count mismatch for adaptor length {len} ({seq})"
            );
            assert_eq!(
                rev.len(),
                expected_count,
                "reverse seed count mismatch for adaptor length {len} ({seq})"
            );
        }

        for (len, expected) in [(6usize, 0usize), (9, 3), (10, 4), (12, 6), (13, 7), (33, 7)] {
            let seq: String = (0..len)
                .map(|i| {
                    let b = match i % 4 {
                        0 => b'A',
                        1 => b'C',
                        2 => b'G',
                        _ => b'T',
                    };
                    // Make every 6-mer distinct
                    (if i == 6 {
                        b'C'
                    } else if i == 7 {
                        b'A'
                    } else {
                        b
                    }) as char
                })
                .collect();
            let (fwd, _) = fill_adaptor_maps(&[seq]);
            let max_i = fwd.values().copied().max().unwrap_or(0) as usize;
            assert_eq!(max_i, expected, "max seed index 1-based for len={len}");
        }

        // 12-bp adaptor `AAAAAATTGCTC`: Java loop stops at i=5 (`5 + 6 < 12`),
        // so trailing 6-mer at i=6 (`TTGCTC`) is never inserted.
        let (fwd12, _) = fill_adaptor_maps(&["AAAAAATTGCTC".to_string()]);
        assert_eq!(fwd12.len(), 6);
        assert!(
            !fwd12.contains_key(b"TTGCTC".as_slice()),
            "12-bp adaptor must not include trailing 6-mer at i=6"
        );

        // Non-ACGT IUPAC byte ('R') in forward seed `ACGTRG` (reversed `GRTGCA`):
        // htsjdk SequenceUtil.complement(byte) complements only ACGTacgt and leaves
        // 'R' unchanged -> `CRACGT` (not `CNACGT`).
        let (fwd_iupac, rev_iupac) = fill_adaptor_maps(&["ACGTRGCTCAAAA".to_string()]);
        assert_eq!(fwd_iupac.get(b"ACGTRG".as_slice()), Some(&1));
        assert_eq!(rev_iupac.get(b"CRACGT".as_slice()), Some(&1));
        assert!(!rev_iupac.contains_key(b"CNACGT".as_slice()));

        // Trailing empty element (as produced when CLI splits on `,` cleanly or skips empty)
        let (fwd_clean, rev_clean) = fill_adaptor_maps(&["ACGTTGCTC".to_string()]);
        let (fwd_empty_tail, rev_empty_tail) =
            fill_adaptor_maps(&["ACGTTGCTC".to_string(), String::new()]);
        assert_eq!(fwd_clean, fwd_empty_tail);
        assert_eq!(rev_clean, rev_empty_tail);
    }

    fn task3_reference() -> Reference {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 2000,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 2000]);
        reference
    }

    fn task3_sclip(consensus: u8, cnt: i32) -> Sclip {
        let mut sc = Sclip::new();
        sc.variation.cnt = cnt;
        for idx in 0..8 {
            let mut nt = BTreeMap::new();
            nt.insert(consensus, 10);
            sc.nt.insert(idx, nt);
        }
        sc
    }

    /// s8 INV-SV branch pin (`-N^SEQ<INVn>SEQ` shape): `realigndel` must take
    /// the `inv5`/`inv3` override path and must consume each call's own `dels5`
    /// input. Regresses if `dels5` is cached across calls or the call is
    /// bypassed (soft clips stay unused, counts never move).
    #[test]
    fn realigndel_inv_sv_branch_consumes_per_call_dels5() {
        let reference = task3_reference();
        let config = crate::config::Config::default();
        let mut non_ins = crate::javamap::JavaHashMap::new();
        let mut ref_cov = rustc_hash::FxHashMap::default();
        let mut sc5 = BTreeMap::new();
        let mut sc3 = BTreeMap::new();

        // Call 1: INV deletion at p1; 5' soft clip consensus matches inv3.
        let p1 = 1000;
        let vn1 = "-50^AAAAAAAA<INV123>TTTTTTTT".to_string();
        let mut dels5_a: BTreeMap<i32, FxHashMap<String, i32>> = BTreeMap::new();
        let mut inner_a = FxHashMap::default();
        inner_a.insert(vn1.clone(), 7);
        dels5_a.insert(p1, inner_a);
        sc5.insert(1050, task3_sclip(b'T', 5));

        realigndel(
            None,
            &dels5_a,
            &reference,
            "chr1",
            2000,
            &config,
            &mut non_ins,
            &mut ref_cov,
            &mut sc5,
            &mut sc3,
            150,
        );

        assert!(
            sc5.get(&1050).map(|s| s.used).unwrap_or(false),
            "realigndel must absorb the 5' soft clip via the inv3 override (call skipped?)"
        );
        let cnt1 = non_ins
            .get(&p1)
            .and_then(|e| e.map.get(vn1.as_str()))
            .map(|v| v.cnt)
            .unwrap_or(-999);
        assert_eq!(cnt1, 5, "vn1 must absorb the soft-clip count");
        assert_eq!(ref_cov.get(&p1).copied().unwrap_or(-999), 5);

        // Call 2: a *different* dels5 at p2. If dels5 were cached, vn2 would
        // never apply and the fresh soft clip would stay unused.
        let p2 = 1200;
        let vn2 = "-30^CCCCCCCC<INV7>GGGGGGGG".to_string();
        let mut dels5_b: BTreeMap<i32, FxHashMap<String, i32>> = BTreeMap::new();
        let mut inner_b = FxHashMap::default();
        inner_b.insert(vn2.clone(), 7);
        dels5_b.insert(p2, inner_b);
        sc5.insert(1230, task3_sclip(b'G', 3));

        realigndel(
            None,
            &dels5_b,
            &reference,
            "chr1",
            2000,
            &config,
            &mut non_ins,
            &mut ref_cov,
            &mut sc5,
            &mut sc3,
            150,
        );

        assert!(
            sc5.get(&1230).map(|s| s.used).unwrap_or(false),
            "second dels5 input must be honored (dels5 must not be cached)"
        );
        let cnt2 = non_ins
            .get(&p2)
            .and_then(|e| e.map.get(vn2.as_str()))
            .map(|v| v.cnt)
            .unwrap_or(-999);
        assert_eq!(cnt2, 3, "vn2 must absorb the second soft-clip count");
        assert_eq!(ref_cov.get(&p2).copied().unwrap_or(-999), 3);
        // First call's effects intact and not double-applied.
        let cnt1_again = non_ins
            .get(&p1)
            .and_then(|e| e.map.get(vn1.as_str()))
            .map(|v| v.cnt)
            .unwrap_or(-999);
        assert_eq!(cnt1_again, 5);
    }
}

#[inline]
fn cigar_contains_dlen_d_compat(
    cigar: &[(u32, noodles::sam::alignment::record::cigar::op::Kind)],
    dlen: i32,
    exact_dlen: bool,
) -> bool {
    use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
    if dlen < 0 {
        return false;
    }
    if exact_dlen {
        return cigar
            .iter()
            .any(|&(len, k)| k == CigarKind::Deletion && u64::from(len) == dlen as u64);
    }
    let d = dlen as u64;
    let m = 10u64.pow(d.checked_ilog10().unwrap_or(0) + 1);
    cigar
        .iter()
        .any(|&(len, k)| k == CigarKind::Deletion && (len as u64) >= d && (len as u64) % m == d)
}

#[cfg(test)]
#[inline]
fn cigar_contains_dlen_d(
    cigar: &[(u32, noodles::sam::alignment::record::cigar::op::Kind)],
    dlen: i32,
) -> bool {
    cigar_contains_dlen_d_compat(cigar, dlen, false)
}

#[inline]
fn accum_no_passing_read_record(
    record: &crate::bam::SamRecord,
    dlen: i32,
    (start, end): (i32, i32),
    include_eqx: bool,
    exact_dlen: bool,
    cnt: &mut i32,
    midcnt: &mut i32,
) {
    if cigar_contains_dlen_d_compat(&record.cigar, dlen, exact_dlen) {
        return;
    }
    let read_start = match record.alignment_start {
        Some(Pos1(p)) => i32::try_from(p).unwrap_or(i32::MAX),
        None => return,
    };
    let read_len = crate::bam::get_aligned_length_md_compat(&record.cigar, include_eqx);
    let read_end = read_start.saturating_add(read_len);

    if read_end > end.saturating_add(2) && read_start < start.saturating_sub(2) {
        *cnt = cnt.saturating_add(1);
    }
    if read_start < start.saturating_sub(2) && read_end > start && read_end < end {
        *midcnt = midcnt.saturating_add(1);
    }
}

/// Check if there are no passing reads spanning the start-end coordinates.
///
/// Ports `VariationRealigner.noPassingReads`.
pub fn no_passing_reads(
    chr: &str,
    start: i32,
    end: i32,
    bams: &[String],
    config: &crate::config::Config,
) -> bool {
    let mut cnt = 0;
    let mut midcnt = 0;
    let dlen = end.saturating_sub(start);
    let include_eqx = config.compat.eqx_cigar_read_length;
    let exact_dlen = config.compat.exact_cigar_dlen_match;

    'bam: for bam in bams {
        let bam_path = std::path::Path::new(bam);
        let start_pos0 = Pos0(start.saturating_sub(1).max(0) as u32);
        let end_pos0 = Pos0(end.max(0) as u32);
        // Streaming counterpart of the old query_region-Vec shape: the whole
        // BAM is still skipped on any query/read error, exactly as the old
        // collecting query did. The old path failed atomically (no records
        // from a failed BAM were ever counted), so snapshot both counters
        // and restore them when the feed fails mid-query.
        let saved_cnt = cnt;
        let saved_midcnt = midcnt;
        let mut feed =
            match crate::bam::query_region_iter(bam_path, chr, start_pos0, end_pos0, config) {
                Ok(feed) => feed,
                Err(e) => {
                    log::warn!("no_passing_reads: failed to query bam '{}': {}", bam, e);
                    continue;
                }
            };

        let mut record = crate::bam::SamRecord::new();
        loop {
            match feed.next_into(&mut record) {
                Ok(false) => break,
                Ok(true) => {}
                Err(e) => {
                    log::warn!("no_passing_reads: failed to query bam '{}': {}", bam, e);
                    cnt = saved_cnt;
                    midcnt = saved_midcnt;
                    continue 'bam;
                }
            }
            accum_no_passing_read_record(
                &record,
                dlen,
                (start, end),
                include_eqx,
                exact_dlen,
                &mut cnt,
                &mut midcnt,
            );
        }
    }

    if config.verbose {
        crate::verbose_eprintln!(
            "    Passing Read CNT: {} {} {} {} {}",
            cnt,
            chr,
            start,
            end,
            midcnt
        );
    }

    cnt <= 0 && midcnt.saturating_add(1) > 0
}

#[cfg(test)]
mod task13_tests {
    use super::*;
    use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

    #[test]
    fn no_passing_reads_saturates_huge_cigar_without_i32_overflow() {
        let mut record = crate::bam::SamRecord::new();
        record.alignment_start = Some(Pos1(10));
        record.cigar = vec![
            (2_000_000_000, CigarKind::Match),
            (500_000_000, CigarKind::Deletion),
        ];
        let mut cnt = 0;
        let mut midcnt = 0;
        accum_no_passing_read_record(&record, 50, (100, 150), false, false, &mut cnt, &mut midcnt);
        assert_eq!(cnt, 1);
        assert_eq!(midcnt, 0);

        // Extreme negative coordinates (`start = i32::MIN`, `end = -5`) must not
        // overflow `start - 1`, wrap `end as u32`, or overflow `midcnt + 1`.
        let mut neg_cnt = 0;
        let mut neg_midcnt = i32::MAX;
        accum_no_passing_read_record(
            &record,
            (-5i32).saturating_sub(i32::MIN),
            (i32::MIN, -5),
            false,
            false,
            &mut neg_cnt,
            &mut neg_midcnt,
        );
        assert_eq!(neg_cnt, 0);
        assert_eq!(neg_midcnt, i32::MAX);
        assert!(no_passing_reads(
            "chr1",
            i32::MIN,
            -5,
            &["__nonexistent_bam_for_i32_min_guard__.bam".to_string()],
            &crate::config::Config::default(),
        ));
    }

    #[test]
    fn compat_off_no_passing_reads_counts_eqx_spanning_reads() {
        use noodles::bam::bai;
        use noodles::core::Position;
        use noodles::csi::binning_index::index::reference_sequence::{
            bin::Chunk, index::LinearIndex,
        };
        use noodles::csi::binning_index::Indexer;
        use noodles::sam::alignment::io::Write as _;
        use noodles::sam::alignment::record::cigar::Op;
        use noodles::sam::alignment::record_buf::{Cigar, RecordBuf};
        use noodles::sam::header::record::value::{
            map::ReferenceSequence as RefSeqMap, Map as HeaderMap,
        };
        use noodles::sam::Header;

        let dir = tempfile::tempdir().unwrap();
        let bam_path = dir.path().join("eqx_spanning.bam");

        let rs = HeaderMap::<RefSeqMap>::builder()
            .set_length(1000usize.try_into().unwrap())
            .build()
            .unwrap();
        let hd = Header::builder().add_reference_sequence("chr1", rs).build();
        let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
        let mut w = noodles::bam::io::Writer::from(bgzf);
        w.write_alignment_header(&hd).unwrap();
        let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();

        let cigar: Cigar = [Op::new(CigarKind::SequenceMatch, 150)]
            .into_iter()
            .collect();
        let rec = RecordBuf::builder()
            .set_name("wt_150eq")
            .set_flags(noodles::sam::alignment::record::Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(10usize).unwrap())
            .set_cigar(cigar)
            .set_sequence(vec![b'A'; 150].into())
            .set_quality_scores(vec![40u8; 150].into())
            .build();
        let vstart = w.get_ref().virtual_position();
        w.write_alignment_record(&hd, &rec).unwrap();
        let vend = w.get_ref().virtual_position();
        let s = Position::try_from(10usize).unwrap();
        let e = Position::try_from(159usize).unwrap();
        indexer
            .add_record(Some((0, s, e, true)), Chunk::new(vstart, vend))
            .unwrap();
        w.try_finish().unwrap();

        let mut bai_path = bam_path.clone();
        bai_path.set_extension("bam.bai");
        bai::io::Writer::new(std::fs::File::create(&bai_path).unwrap())
            .write_index(&indexer.build(1))
            .unwrap();

        let bams = vec![bam_path.to_string_lossy().into_owned()];
        let cfg_default = crate::config::Config::default();
        assert!(
            no_passing_reads("chr1", 50, 60, &bams, &cfg_default),
            "default profile ignores 150= in get_aligned_length_md -> cnt == 0"
        );

        let cfg_off = crate::config::Config {
            compat: crate::config::COMPAT_OFF,
            ..crate::config::Config::default()
        };
        assert!(
            !no_passing_reads("chr1", 50, 60, &bams, &cfg_off),
            "COMPAT_OFF must count 150= spanning reads in no_passing_reads -> cnt == 1"
        );
    }

    #[test]
    fn compat_off_exact_cigar_dlen_match_ignores_decimal_suffix_deletions() {
        use noodles::bam::bai;
        use noodles::core::Position;
        use noodles::csi::binning_index::index::reference_sequence::{
            bin::Chunk, index::LinearIndex,
        };
        use noodles::csi::binning_index::Indexer;
        use noodles::sam::alignment::io::Write as _;
        use noodles::sam::alignment::record::cigar::Op;
        use noodles::sam::alignment::record_buf::{Cigar, RecordBuf};
        use noodles::sam::header::record::value::{
            map::ReferenceSequence as RefSeqMap, Map as HeaderMap,
        };
        use noodles::sam::Header;

        let dir = tempfile::tempdir().unwrap();
        let write_del_bam = |name: &str, del_len: usize| -> String {
            let bam_path = dir.path().join(format!("{name}.bam"));
            let rs = HeaderMap::<RefSeqMap>::builder()
                .set_length(1000usize.try_into().unwrap())
                .build()
                .unwrap();
            let hd = Header::builder().add_reference_sequence("chr1", rs).build();
            let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
            let mut w = noodles::bam::io::Writer::from(bgzf);
            w.write_alignment_header(&hd).unwrap();
            let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();

            // 50M<del_len>D50M starting at 80 (< 100 - 2 = 98) and ending at 80 + 100 + del_len (> 105 + 2 = 107).
            let cigar: Cigar = [
                Op::new(CigarKind::Match, 50),
                Op::new(CigarKind::Deletion, del_len),
                Op::new(CigarKind::Match, 50),
            ]
            .into_iter()
            .collect();
            let rec = RecordBuf::builder()
                .set_name(name)
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(80usize).unwrap())
                .set_cigar(cigar)
                .set_sequence(vec![b'A'; 100].into())
                .set_quality_scores(vec![40u8; 100].into())
                .build();
            let vstart = w.get_ref().virtual_position();
            w.write_alignment_record(&hd, &rec).unwrap();
            let vend = w.get_ref().virtual_position();
            let s = Position::try_from(80usize).unwrap();
            let e = Position::try_from(80usize + 100 + del_len - 1).unwrap();
            indexer
                .add_record(Some((0, s, e, true)), Chunk::new(vstart, vend))
                .unwrap();
            w.try_finish().unwrap();

            let mut bai_path = bam_path.clone();
            bai_path.set_extension("bam.bai");
            bai::io::Writer::new(std::fs::File::create(&bai_path).unwrap())
                .write_index(&indexer.build(1))
                .unwrap();
            bam_path.to_string_lossy().into_owned()
        };

        let cfg_vj = crate::config::Config {
            compat: crate::config::COMPAT_VARDICTJAVA_1_8_3,
            ..crate::config::Config::default()
        };
        let cfg_off = crate::config::Config {
            compat: crate::config::COMPAT_OFF,
            ..crate::config::Config::default()
        };

        // Decimal-suffix deletions (15D, 25D, 105D) falsely match dlen=5 ("5D") under
        // COMPAT_VARDICTJAVA_1_8_3 (skipping the spanning read -> no_passing_reads == true),
        // but do NOT match dlen=5 under COMPAT_OFF (counting the spanning read -> false).
        for del_len in [15usize, 25, 105] {
            let bams = vec![write_del_bam(&format!("del_{del_len}d"), del_len)];
            assert!(
                no_passing_reads("chr1", 100, 105, &bams, &cfg_vj),
                "COMPAT_VARDICTJAVA_1_8_3 must treat 50M{del_len}D50M as containing '5D' -> no_passing_reads == true"
            );
            assert!(
                !no_passing_reads("chr1", 100, 105, &bams, &cfg_off),
                "COMPAT_OFF must NOT treat 50M{del_len}D50M as matching 5D -> no_passing_reads == false"
            );
        }

        // Exact 50M5D50M still matches dlen=5 in BOTH modes (read skipped -> no_passing_reads == true).
        let exact_5d_bams = vec![write_del_bam("del_5d", 5)];
        assert!(
            no_passing_reads("chr1", 100, 105, &exact_5d_bams, &cfg_vj),
            "COMPAT_VARDICTJAVA_1_8_3 must match exact 50M5D50M -> no_passing_reads == true"
        );
        assert!(
            no_passing_reads("chr1", 100, 105, &exact_5d_bams, &cfg_off),
            "COMPAT_OFF must still match exact 50M5D50M -> no_passing_reads == true"
        );

        // Direct unit checks on cigar_contains_dlen_d_compat edge cases:
        assert!(!cigar_contains_dlen_d_compat(
            &[(5, CigarKind::Deletion)],
            -1,
            true
        ));
        assert!(!cigar_contains_dlen_d_compat(
            &[(5, CigarKind::Deletion)],
            i32::MIN,
            true
        ));
        assert!(!cigar_contains_dlen_d_compat(
            &[(5, CigarKind::Match)],
            5,
            true
        ));
        assert!(!cigar_contains_dlen_d_compat(
            &[(u32::MAX, CigarKind::Deletion)],
            i32::MAX,
            true
        ));
        assert!(cigar_contains_dlen_d_compat(
            &[(i32::MAX as u32, CigarKind::Deletion)],
            i32::MAX,
            true
        ));
    }

    fn cigar_contains_dlen_d_legacy(cigar: &[(u32, CigarKind)], dlen: i32) -> bool {
        let dlenqr = format!("{dlen}D");
        let cigar_str = crate::bam::get_cigar_string(cigar);
        cigar_str.contains(&dlenqr)
    }

    #[test]
    fn cigar_contains_dlen_d_matches_string_contains() {
        let kinds = [
            CigarKind::Match,
            CigarKind::Insertion,
            CigarKind::Deletion,
            CigarKind::Skip,
            CigarKind::SoftClip,
            CigarKind::HardClip,
            CigarKind::Pad,
            CigarKind::SequenceMatch,
            CigarKind::SequenceMismatch,
        ];

        // 1. Exhaustive single-op: len, dlen in 0..2000 across Deletion and non-Deletion ops
        for len in 0..2000u32 {
            let del_cigar = [(len, CigarKind::Deletion)];
            let match_cigar = [(len, CigarKind::Match)];
            for dlen in 0..2000i32 {
                assert_eq!(
                    cigar_contains_dlen_d(&del_cigar, dlen),
                    cigar_contains_dlen_d_legacy(&del_cigar, dlen),
                    "single-op del mismatch for len={len}, dlen={dlen}"
                );
                assert!(!cigar_contains_dlen_d(&match_cigar, dlen));
            }
        }

        // 2. Explicit substring parity checks (`15D` vs `5D`, `11D` vs `1D`, `21D` vs `1D`, start/mid/multi-D)
        assert!(cigar_contains_dlen_d(&[(15, CigarKind::Deletion)], 5));
        assert!(cigar_contains_dlen_d(&[(11, CigarKind::Deletion)], 1));
        assert!(cigar_contains_dlen_d(&[(21, CigarKind::Deletion)], 1));
        assert!(!cigar_contains_dlen_d(&[(5, CigarKind::Deletion)], 15));
        assert!(cigar_contains_dlen_d(
            &[(10, CigarKind::Deletion), (50, CigarKind::Match)],
            10
        ));
        assert!(cigar_contains_dlen_d(
            &[
                (50, CigarKind::Match),
                (10, CigarKind::Deletion),
                (50, CigarKind::Match)
            ],
            10
        ));
        assert!(cigar_contains_dlen_d(
            &[
                (10, CigarKind::Deletion),
                (20, CigarKind::Match),
                (100, CigarKind::Deletion)
            ],
            100
        ));

        // 3. Extremes: len in {0, 1, 99999, 100000, u32::MAX}, dlen in {0, -1, -3, i32::MIN, i32::MAX}
        let extreme_lens = [0u32, 1, 5, 15, 99_999, 100_000, i32::MAX as u32, u32::MAX];
        let extreme_dlens = [
            i32::MIN,
            -100,
            -3,
            -1,
            0,
            1,
            5,
            15,
            95,
            99_999,
            100_000,
            i32::MAX,
        ];
        assert!(!cigar_contains_dlen_d(&[], 5));
        assert!(!cigar_contains_dlen_d(&[], 0));
        for &len in &extreme_lens {
            for &k in &kinds {
                let c = [(len, k)];
                for &dlen in &extreme_dlens {
                    assert_eq!(
                        cigar_contains_dlen_d(&c, dlen),
                        cigar_contains_dlen_d_legacy(&c, dlen),
                        "extreme mismatch for len={len}, kind={k:?}, dlen={dlen}"
                    );
                }
            }
        }

        // 4. 50,000 seeded multi-op CIGARs
        let mut rng: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut cigar = Vec::with_capacity(6);
        for case_idx in 0..50_000usize {
            cigar.clear();
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let n_ops = ((rng >> 32) as usize % 6) + 1;
            for _ in 0..n_ops {
                rng = rng
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let kind = kinds[(rng >> 16) as usize % kinds.len()];
                let len = match (rng >> 24) & 3 {
                    0 => (rng as u32) % 25,
                    1 => (rng as u32) % 500,
                    2 => (rng as u32) % 100_000,
                    _ => rng as u32,
                };
                cigar.push((len, kind));
            }
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let dlen = match (rng >> 40) & 3 {
                0 => -(((rng as i32).abs() % 50) + 1),
                1 => (rng as u32 % 25) as i32,
                2 => (rng as u32 % 500) as i32,
                _ => (rng as u32 % 100_000) as i32,
            };
            assert_eq!(
                cigar_contains_dlen_d(&cigar, dlen),
                cigar_contains_dlen_d_legacy(&cigar, dlen),
                "random multi-op mismatch at #{case_idx}: cigar={cigar:?}, dlen={dlen}"
            );
        }
    }
}

/// Realign deletions.
///
/// Ports `VariationRealigner.realigndel`.
pub fn realigndel(
    bams: Option<&[String]>,
    position_to_deletion_count: &BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
    config: &crate::config::Config,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    max_read_length: i32,
) {
    let max_read_length = config.effective_realign_window(max_read_length);
    if position_to_deletion_count.is_empty() {
        return;
    }
    let tmp = fill_and_sort_tmp(position_to_deletion_count);
    if tmp.is_empty() {
        return;
    }
    let (adaptor_forward, adaptor_reverse) = fill_adaptor_sets(&config.adaptor);
    let (conseq_dir5, conseq_dir3) = if config.compat.adaptor_all_consensus_dirs {
        (5, 3)
    } else {
        (0, 0)
    };
    let mut extra_buf = String::new();
    let mut wupseq = String::new();
    let mut sanpseq = String::new();
    let mut mm_lossy = String::new();
    let mut mm_heap = String::new();

    for tpl in &tmp {
        let p = tpl.position;
        let vn = &tpl.description_string;
        let dcnt = tpl.count;

        if config.verbose {
            let cov = ref_coverage.get(&p).copied().unwrap_or(0);
            crate::verbose_eprintln!("  Realigndel for: {} {} {} cov: {}", p, vn, dcnt, cov);
        }

        let mut dellen = 0;
        if let Some(m) = parse_begin_minus_number(vn) {
            dellen = m.parse::<i32>().unwrap_or(0);
        }
        if config.compat.complex_indel_and_lgins_concordance {
            dellen = dellen.saturating_add(sum_caret_digits_outside_angles(vn));
        } else if let Some(m) = parse_up_number_end(vn) {
            dellen = dellen.saturating_add(m.parse::<i32>().unwrap_or(0));
        }

        let mut extrains = "";
        extra_buf.clear();
        let mut inv5 = "";
        let mut inv3 = "";

        if let Some((i5, i3)) =
            parse_minus_number_atgnc_sv_atgnc_end_compat(vn, config.compat.sv_respect_min_len)
        {
            inv5 = i5;
            inv3 = i3;
        } else if let Some((_digits, rest)) = parse_begin_minus_number_any(vn) {
            if config.compat.complex_indel_and_lgins_concordance {
                push_stripping_caret_digits_and_markers(&mut extra_buf, rest);
            } else {
                extra_buf.reserve(rest.len());
                for ch in rest.chars() {
                    if !matches!(ch, '^' | '&' | '#') {
                        extra_buf.push(ch);
                    }
                }
            }
            extrains = parse_caret_atgnc(vn).unwrap_or("");
        }

        let chr_len_i32 = i32::try_from(chr_len).unwrap_or(i32::MAX);
        let wustart = p.saturating_sub(200).max(1);
        if !inv3.is_empty() {
            wupseq.clear();
            wupseq.push_str(inv3);
        } else {
            crate::util::ref_bases_into(&mut wupseq, reference, chr, wustart, p.saturating_sub(1));
            wupseq.push_str(&extra_buf);
        }

        let sanend = p.saturating_add(200).min(chr_len_i32);
        let start_pos_ref64 =
            i64::from(p) + i64::from(dellen) + (extra_buf.len() as i64) - (extrains.len() as i64);
        sanpseq.clear();
        if !inv5.is_empty() {
            sanpseq.push_str(inv5);
        } else {
            sanpseq.push_str(&extra_buf);
            if start_pos_ref64 <= i64::from(sanend) {
                if let Ok(start_pos_ref) = i32::try_from(start_pos_ref64) {
                    crate::util::push_ref_bases(
                        &mut sanpseq,
                        reference,
                        chr,
                        start_pos_ref,
                        sanend,
                    );
                }
            }
        }

        let r3 = find_mm3_compact(reference, chr, p, sanpseq.as_bytes(), soft_clips_3_end);
        let r5 = if let Ok(r5_pos) = i32::try_from(start_pos_ref64 - 1) {
            find_mm5_compact(
                reference,
                chr,
                r5_pos,
                wupseq.as_bytes(),
                soft_clips_5_end,
                config.compat.complex_indel_and_lgins_concordance,
            )
        } else {
            CompactMismatchResult::default()
        };

        let sc3p = r3.scp.as_slice();
        let sc5p = r5.scp.as_slice();
        let nm3 = r3.nm;
        let nm5 = r5.nm;
        let misp3 = r3.misp;
        let misp5 = r5.misp;
        let mut misnt3_buf = [0u8; 4];
        let misnt3: &str = r3
            .misnt
            .map_or("", |b| (b as char).encode_utf8(&mut misnt3_buf));
        let mut misnt5_buf = [0u8; 4];
        let misnt5: &str = r5
            .misnt
            .map_or("", |b| (b as char).encode_utf8(&mut misnt5_buf));
        let mm3_len_is_one = r3.mismatches.len() == 1;
        let mm5_len_is_one = r5.mismatches.len() == 1;

        if config.verbose {
            crate::verbose_eprintln!(
                "  Mismatches: misp3: {}-{} misp5: {}-{} sclip3: {:?} sclip5: {:?}",
                misp3,
                misnt3,
                misp5,
                misnt5,
                sc3p,
                sc5p
            );
        }

        for mismatch in r3.mismatches.iter().chain(r5.mismatches.iter()) {
            let mut mm_stack = crate::types::StackBuf::<16>::new();
            let mm = format_compact_mismatch_key(
                mismatch.as_bytes(),
                &mut mm_stack,
                &mut mm_lossy,
                &mut mm_heap,
            );
            let mp = mismatch.position;
            let me = i32::from(mismatch.end);

            let mut should_adjust = false;
            if let Some(entry) = non_insertion_variants.get(&mp) {
                if let Some(tv) = entry.map.get(mm) {
                    if tv.cnt > 0 {
                        let mean_qual = tv.qmean / (tv.cnt as f64);
                        let mean_pos = tv.pmean / (tv.cnt as f64);
                        let threshold_pos = if me == 3 {
                            nm3.saturating_add(4)
                        } else {
                            nm5.saturating_add(4)
                        };
                        if mean_qual >= config.base_qual
                            && mean_pos <= (threshold_pos as f64)
                            && (tv.cnt < dcnt.saturating_add(dellen)
                                && (tv.cnt as f64) / (dcnt as f64) < 8.0)
                        {
                            should_adjust = true;
                        }
                    }
                }
            }

            if !should_adjust {
                continue;
            }

            let tv = match non_insertion_variants
                .get_mut(&mp)
                .and_then(|entry| entry.map.swap_remove(mm))
            {
                Some(tv) => tv,
                None => continue,
            };

            if config.verbose {
                let cov = ref_coverage.get(&p).copied().unwrap_or(0);
                crate::verbose_eprintln!(
                    "  Realigndel Adj: {} {} {} {} {} {} {} {} cov: {}",
                    mm,
                    mp,
                    me,
                    nm3,
                    nm5,
                    p,
                    tv.cnt,
                    tv.qmean,
                    cov
                );
            }

            if mp > p && me == 5 {
                let mean_pos = if tv.cnt != 0 {
                    tv.pmean / (tv.cnt as f64)
                } else {
                    0.0
                };
                let f = if mean_pos != 0.0 {
                    ((mp - p) as f64) / mean_pos
                } else {
                    1.0
                };
                let mut f = f;
                if f > 1.0 {
                    f = 1.0;
                }
                let cov_entry = ref_coverage.entry(p).or_default();
                *cov_entry = cov_entry.saturating_add((tv.cnt as f64 * f) as i32);

                if let Some(ref_base) = reference.get_base(chr, p as u32) {
                    if let Some(ref_var) =
                        get_variation_maybe_mut(non_insertion_variants, p, Some(ref_base))
                    {
                        crate::variations::util::adj_ref_cnt(&tv, ref_var, dellen);
                    }
                }
            }

            let vref = get_variation(non_insertion_variants, p, vn);
            crate::variations::util::adj_cnt(vref, &tv, None);

            if mp > p && me == 3 {
                if let Some(ref_base) = reference.get_base(chr, p as u32) {
                    if let Some(lref) =
                        get_variation_maybe_mut(non_insertion_variants, p, Some(ref_base))
                    {
                        crate::variations::util::sub_variation_from_ref(lref, &tv, true);
                    }
                }
            }

            if let Some(entry) = non_insertion_variants.get(&mp) {
                if entry.map.is_empty() {
                    non_insertion_variants.remove(&mp);
                }
            }

            if config.verbose {
                let cov = ref_coverage.get(&p).copied().unwrap_or(0);
                let final_vref = get_variation(non_insertion_variants, p, vn);
                crate::verbose_eprintln!(
                    "  Realigndel AdjA: {} {} {} {} {} {} {} {} cov: {}",
                    mm,
                    mp,
                    me,
                    nm3,
                    nm5,
                    p,
                    final_vref.cnt,
                    final_vref.qmean,
                    cov
                );
            }
        }

        if misp3 != 0 && mm3_len_is_one {
            let mut remove_misp3 = false;
            if let Some(entry) = non_insertion_variants.get(&misp3) {
                if let Some(var) = entry.map.get(misnt3) {
                    if var.cnt < dcnt {
                        remove_misp3 = true;
                    }
                }
            }
            if remove_misp3 {
                if let Some(entry) = non_insertion_variants.get_mut(&misp3) {
                    entry.map.swap_remove(misnt3);
                    if entry.map.is_empty() {
                        non_insertion_variants.remove(&misp3);
                    }
                }
            }
        }

        if misp5 != 0 && mm5_len_is_one {
            let mut remove_misp5 = false;
            if let Some(entry) = non_insertion_variants.get(&misp5) {
                if let Some(var) = entry.map.get(misnt5) {
                    if var.cnt < dcnt {
                        remove_misp5 = true;
                    }
                }
            }
            if remove_misp5 {
                if let Some(entry) = non_insertion_variants.get_mut(&misp5) {
                    entry.map.swap_remove(misnt5);
                    if entry.map.is_empty() {
                        non_insertion_variants.remove(&misp5);
                    }
                }
            }
        }

        for &sc5pp in sc5p {
            if let Some(tv) = soft_clips_5_end.get_mut(&sc5pp) {
                if !tv.used {
                    let seq = crate::variations::util::find_conseq_sets(
                        tv,
                        conseq_dir5,
                        &adaptor_forward,
                        &adaptor_reverse,
                        config.compat.sclip_majority_count_first,
                    );
                    if dcnt <= 2 && tv.variation.cnt.checked_div(dcnt).is_none_or(|r| r > 5) {
                        continue;
                    }
                    if config.verbose {
                        let cov = ref_coverage.get(&p).copied().unwrap_or(0);
                        let wupseq_rev: String = wupseq.chars().rev().collect();
                        crate::verbose_eprintln!(
                            "  Realigndel 5: {} {} seq: '{}' Wuseq: {} cnt: {} {} {} {} cov: {}",
                            p,
                            sc5pp,
                            String::from_utf8_lossy(&seq),
                            wupseq_rev,
                            tv.variation.cnt,
                            dcnt,
                            vn,
                            p,
                            cov
                        );
                    }
                    if !seq.is_empty() && is_match(&seq, wupseq.as_bytes(), -1, 3) {
                        if sc5pp > p {
                            let cov_entry = ref_coverage.entry(p).or_default();
                            *cov_entry = cov_entry.saturating_add(tv.variation.cnt);
                        }
                        let vref = get_variation(non_insertion_variants, p, vn);
                        crate::variations::util::adj_cnt(vref, &tv.variation, None);

                        if let Some(tv_mut) = soft_clips_5_end.get_mut(&sc5pp) {
                            tv_mut.used = true;
                        }

                        if config.verbose {
                            let cov = ref_coverage.get(&p).copied().unwrap_or(0);
                            let wupseq_rev: String = wupseq.chars().rev().collect();
                            let final_tv_cnt = soft_clips_5_end
                                .get(&sc5pp)
                                .map_or(0, |sc| sc.variation.cnt);
                            crate::verbose_eprintln!(
                                "  Realigndel 5: {} {} {} {} {} {} {} {} used cov: {}",
                                p,
                                sc5pp,
                                String::from_utf8_lossy(&seq),
                                wupseq_rev,
                                final_tv_cnt,
                                dcnt,
                                vn,
                                p,
                                cov
                            );
                        }
                    }
                }
            }
        }

        for &sc3pp in sc3p {
            if let Some(tv) = soft_clips_3_end.get_mut(&sc3pp) {
                if !tv.used {
                    let seq = crate::variations::util::find_conseq_sets(
                        tv,
                        conseq_dir3,
                        &adaptor_forward,
                        &adaptor_reverse,
                        config.compat.sclip_majority_count_first,
                    );
                    if dcnt <= 2 && tv.variation.cnt.checked_div(dcnt).is_none_or(|r| r > 5) {
                        continue;
                    }

                    let slice_start = sc3pp.saturating_sub(p).max(0) as usize;
                    let sanpseq_slice = sanpseq.get(slice_start..).unwrap_or("");

                    if config.verbose {
                        crate::verbose_eprintln!(
                            "  Realigndel 3: {} {} seq '{}' Sanseq: {} cnt: {} {} {} {} {} {}",
                            p,
                            sc3pp,
                            String::from_utf8_lossy(&seq),
                            sanpseq,
                            tv.variation.cnt,
                            dcnt,
                            vn,
                            p,
                            dellen,
                            sanpseq_slice
                        );
                    }

                    if !seq.is_empty() && is_match(&seq, sanpseq_slice.as_bytes(), 1, 3) {
                        if config.verbose {
                            crate::verbose_eprintln!(
                                "  Realigndel 3: {} {} {} {} {} {} {} {} used",
                                p,
                                sc3pp,
                                String::from_utf8_lossy(&seq),
                                sanpseq,
                                tv.variation.cnt,
                                dcnt,
                                vn,
                                p
                            );
                        }
                        if sc3pp <= p {
                            let cov_entry = ref_coverage.entry(p).or_default();
                            *cov_entry = cov_entry.saturating_add(tv.variation.cnt);
                        }

                        let mut lref_owned = None;
                        if sc3pp > p {
                            if let Some(ref_base) = reference.get_base(chr, p as u32) {
                                if let Some(lref) = get_variation_maybe_mut(
                                    non_insertion_variants,
                                    p,
                                    Some(ref_base),
                                ) {
                                    lref_owned = Some(lref.clone());
                                }
                            }
                        }

                        let vref = get_variation(non_insertion_variants, p, vn);
                        crate::variations::util::adj_cnt(vref, &tv.variation, None);

                        if let Some(mut lref) = lref_owned {
                            crate::variations::util::sub_variation_from_ref(
                                &mut lref,
                                &tv.variation,
                                true,
                            );
                            if let Some(ref_base) = reference.get_base(chr, p as u32) {
                                if let Some(lref_mut) = get_variation_maybe_mut(
                                    non_insertion_variants,
                                    p,
                                    Some(ref_base),
                                ) {
                                    *lref_mut = lref;
                                }
                            }
                        }

                        if let Some(tv_mut) = soft_clips_3_end.get_mut(&sc3pp) {
                            tv_mut.used = true;
                        }
                    }
                }
            }
        }

        let pe64 = start_pos_ref64;
        let pe = pe64.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32;

        let mut h_owned = None;
        if let Some(ref_base) = reference.get_base(chr, p as u32) {
            if let Some(h) = get_variation_maybe(non_insertion_variants, p, Some(ref_base)) {
                h_owned = Some(h.clone());
            }
        }

        if let Some(bams_slice) = bams {
            let pe_diff64 = pe64 - i64::from(p);
            if !bams_slice.is_empty()
                && pe_diff64 >= 5
                && pe_diff64 < i64::from(max_read_length.saturating_sub(10))
            {
                if let Some(ref h) = h_owned {
                    if h.cnt != 0 {
                        let vref = get_variation(non_insertion_variants, p, vn);
                        let threshold_vref_cnt = 2.0
                            * (h.cnt as f64)
                            * (1.0 - (pe_diff64 as f64) / (max_read_length as f64));
                        if (vref.cnt as f64) > threshold_vref_cnt
                            && no_passing_reads(chr, p, pe, bams_slice, config)
                        {
                            crate::variations::util::adj_cnt(vref, h, None);
                            if let Some(ref_base) = reference.get_base(chr, p as u32) {
                                if let Some(h_mut) = get_variation_maybe_mut(
                                    non_insertion_variants,
                                    p,
                                    Some(ref_base),
                                ) {
                                    h_mut.reset_counts_compat(
                                        config.compat.reconcile_strand_and_hq_sums,
                                    );
                                    h_mut.hicnt = 0;
                                    h_mut.locnt = 0;
                                    h_mut.pmean = 0.0;
                                    h_mut.qmean = 0.0;
                                    h_mut.mqmean = 0.0;
                                    h_mut.nm = 0.0;
                                    h_mut.rev = 0;
                                    h_mut.fwd = 0;
                                    h_mut.overlap_agreed_pairs = 0;
                                    h_mut.f1r2 = 0;
                                    h_mut.f2r1 = 0;
                                    h_mut.duplex_cnt = 0;
                                    h_mut.hp1 = 0;
                                    h_mut.hp2 = 0;
                                    h_mut.ps = crate::variations::PhaseSetCounts::new();
                                    h_mut.meth_prob_sum = 0;
                                    h_mut.meth_cnt = 0;
                                    crate::variations::util::correct_cnt(h_mut);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if let Some(tail) = tmp.get(1..) {
        for tpl in tail.iter().rev() {
            let p = tpl.position;
            let vn = &tpl.description_string;
            if !non_insertion_variants.contains_key(&p) {
                continue;
            }

            if let Some(tn) = parse_minus_number_amp_atgcs_end(vn) {
                let mut vref_cnt = 0;
                let mut vref_exists = false;
                if let Some(entry) = non_insertion_variants.get(&p) {
                    if let Some(vref) = entry.map.get(vn) {
                        vref_cnt = vref.cnt;
                        vref_exists = true;
                    }
                }

                if !vref_exists {
                    continue;
                }

                let mut tref_cnt = 0;
                let mut tref_exists = false;
                if let Some(entry) = non_insertion_variants.get(&p) {
                    if let Some(tref) = entry.map.get(tn) {
                        tref_cnt = tref.cnt;
                        tref_exists = true;
                    }
                }

                if tref_exists && vref_cnt < tref_cnt {
                    let tv = match non_insertion_variants
                        .get_mut(&p)
                        .and_then(|entry| entry.map.swap_remove(vn))
                    {
                        Some(tv) => tv,
                        None => continue,
                    };

                    let tref = get_variation(non_insertion_variants, p, tn);
                    tref.tile_planted |= tv.tile_planted;
                    crate::variations::util::adj_cnt(tref, &tv, None);

                    if let Some(entry) = non_insertion_variants.get(&p) {
                        if entry.map.is_empty() {
                            non_insertion_variants.remove(&p);
                        }
                    }
                }
            }
        }
    }
}

/// Realign insertions.
///
/// Ports `VariationRealigner.realignins`.
pub fn realignins(
    _bams: Option<&[String]>,
    position_to_insertion_count: &BTreeMap<i32, rustc_hash::FxHashMap<String, i32>>,
    reference: &Reference,
    chr: &str,
    chr_len: u32,
    config: &crate::config::Config,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    max_read_length: i32,
) -> String {
    let max_read_length = config.effective_realign_window(max_read_length);
    if position_to_insertion_count.is_empty() {
        return String::new();
    }
    let tmp = fill_and_sort_tmp(position_to_insertion_count);
    if tmp.is_empty() {
        return String::new();
    }
    let (adaptor_forward, adaptor_reverse) = fill_adaptor_sets(&config.adaptor);
    let (conseq_dir5, conseq_dir3) = if config.compat.adaptor_all_consensus_dirs {
        (5, 3)
    } else {
        (0, 0)
    };
    let mut new_ins = String::new();
    let mut tn_buf = String::new();
    let mut wupseq = String::new();
    let mut sanpseq = String::new();
    let mut mm_lossy = String::new();
    let mut mm_heap = String::new();

    for tpl in &tmp {
        let p = tpl.position;
        let vn = &tpl.description_string;
        let insertion_count = tpl.count;

        if config.verbose {
            crate::verbose_eprintln!("  Realign Ins: {} {} {}", p, vn, insertion_count);
        }

        let Some(insert) = parse_begin_plus_atgc(vn) else {
            continue;
        };
        let insert_len_i32 = i32::try_from(insert.len()).unwrap_or(i32::MAX);

        let mut ins3 = "";
        let mut inslen = insert_len_i32;
        let mut sv_flanking = 50i32;
        if let Some((dup_num_str, ins3_match)) =
            parse_dup_num_atgc_compat(vn, config.compat.sv_respect_min_len)
        {
            ins3 = ins3_match;
            let dup_len = dup_num_str.parse::<i32>().unwrap_or(0);
            let ins3_len_i32 = i32::try_from(ins3.len()).unwrap_or(i32::MAX);
            if config.compat.sv_respect_min_len && dup_len < -50 {
                let dup_span = 100i32.saturating_add(dup_len);
                let flank = dup_span.max(1);
                let extra_ins3 = ins3_len_i32.saturating_sub(flank).max(0);
                inslen = flank.saturating_add(extra_ins3);
                sv_flanking = flank;
            } else {
                inslen = inslen.saturating_add(dup_len).saturating_add(ins3_len_i32);
            }
        }

        let extra = parse_amp_atgc(vn).unwrap_or("");
        let compm = parse_hash_atgc(vn).unwrap_or("");
        let newdel = if config.compat.complex_indel_and_lgins_concordance {
            sum_caret_digits_outside_angles(vn)
        } else {
            parse_up_number_end(vn).map_or(0, |s| s.parse::<i32>().unwrap_or(0))
        };

        normalize_realignins_tn_into_compat(
            &mut tn_buf,
            vn,
            config.compat.complex_indel_and_lgins_concordance,
        );

        let chr_len_i32 = i32::try_from(chr_len).unwrap_or(i32::MAX);
        let wustart = p.saturating_sub(150).max(1);
        crate::util::ref_bases_into(&mut wupseq, reference, chr, wustart, p);
        wupseq.push_str(&tn_buf);

        let sanend = p
            .saturating_add(i32::try_from(vn.len()).unwrap_or(i32::MAX))
            .saturating_add(100)
            .min(chr_len_i32);

        sanpseq.clear();
        let find_mm3_res = if !ins3.is_empty() {
            let p3_64 =
                i64::from(p) + i64::from(inslen) - (ins3.len() as i64) + i64::from(sv_flanking);
            if ins3.len() > sv_flanking as usize {
                // Ports VariationRealigner.java:744-746:
                // `sanpseq = substr(ins3, Configuration.SVFLANK - ins3.length());`
                // Because `SVFLANK - ins3.length() < 0`, `Utils.substr(ins3, neg)`
                // starts at `ins3.length() + (SVFLANK - ins3.length()) == SVFLANK`
                // (clamped to `flank = dup_span.max(1)` when `sv_respect_min_len && dup_len < -50`).
                let start_idx = sv_flanking as usize;
                sanpseq.push_str(ins3.get(start_idx..).unwrap_or(""));
            }
            if let Some(p_plus_1) = p.checked_add(1) {
                crate::util::push_ref_bases(
                    &mut sanpseq,
                    reference,
                    chr,
                    p_plus_1,
                    p.saturating_add(101),
                );
            }
            if let Ok(p3_plus_1) = i32::try_from(p3_64 + 1) {
                find_mm3_compact(
                    reference,
                    chr,
                    p3_plus_1,
                    sanpseq.as_bytes(),
                    soft_clips_3_end,
                )
            } else {
                CompactMismatchResult::default()
            }
        } else {
            let start_pos_ref64 =
                i64::from(p) + (extra.len() as i64) + 1 + (compm.len() as i64) + i64::from(newdel);
            sanpseq.push_str(&tn_buf);
            if start_pos_ref64 <= i64::from(sanend) {
                if let Ok(start_pos_ref) = i32::try_from(start_pos_ref64) {
                    crate::util::push_ref_bases(
                        &mut sanpseq,
                        reference,
                        chr,
                        start_pos_ref,
                        sanend,
                    );
                }
            }
            if let Some(p_plus_1) = p.checked_add(1) {
                find_mm3_compact(
                    reference,
                    chr,
                    p_plus_1,
                    sanpseq.as_bytes(),
                    soft_clips_3_end,
                )
            } else {
                CompactMismatchResult::default()
            }
        };

        let p5_pos64 =
            i64::from(p) + (extra.len() as i64) + (compm.len() as i64) + i64::from(newdel);
        let find_mm5_res = if let Ok(p5_pos) = i32::try_from(p5_pos64) {
            find_mm5_compact(
                reference,
                chr,
                p5_pos,
                wupseq.as_bytes(),
                soft_clips_5_end,
                config.compat.complex_indel_and_lgins_concordance,
            )
        } else {
            CompactMismatchResult::default()
        };

        let sc3p = find_mm3_res.scp.as_slice();
        let sc5p = find_mm5_res.scp.as_slice();
        let nm3 = find_mm3_res.nm;
        let nm5 = find_mm5_res.nm;
        let misp3 = find_mm3_res.misp;
        let misp5 = find_mm5_res.misp;
        let mut misnt3_buf = [0u8; 4];
        let misnt3: &str = find_mm3_res
            .misnt
            .map_or("", |b| (b as char).encode_utf8(&mut misnt3_buf));
        let mut misnt5_buf = [0u8; 4];
        let misnt5: &str = find_mm5_res
            .misnt
            .map_or("", |b| (b as char).encode_utf8(&mut misnt5_buf));
        let mm3_len_is_one = find_mm3_res.mismatches.len() == 1;
        let mm5_len_is_one = find_mm5_res.mismatches.len() == 1;

        for mismatch in find_mm3_res
            .mismatches
            .iter()
            .chain(find_mm5_res.mismatches.iter())
        {
            let mut mm_stack = crate::types::StackBuf::<16>::new();
            let mismatch_bases = format_compact_mismatch_key(
                mismatch.as_bytes(),
                &mut mm_stack,
                &mut mm_lossy,
                &mut mm_heap,
            );
            let mismatch_position = mismatch.position;
            let mismatch_end = i32::from(mismatch.end);

            let mut should_adjust = false;
            if let Some(entry) = non_insertion_variants.get(&mismatch_position) {
                if let Some(variation) = entry.map.get(mismatch_bases) {
                    if variation.cnt > 0 {
                        let mean_qual = variation.qmean / (variation.cnt as f64);
                        let mean_pos = variation.pmean / (variation.cnt as f64);
                        let threshold_pos = if mismatch_end == 3 {
                            nm3.saturating_add(4)
                        } else {
                            nm5.saturating_add(4)
                        };
                        if mean_qual >= config.base_qual
                            && mean_pos <= (threshold_pos as f64)
                            && (variation.cnt < insertion_count.saturating_add(insert_len_i32)
                                && (variation.cnt as f64) / (insertion_count as f64) < 8.0)
                        {
                            should_adjust = true;
                        }
                    }
                }
            }

            if !should_adjust {
                continue;
            }

            let variation = match non_insertion_variants
                .get_mut(&mismatch_position)
                .and_then(|entry| entry.map.swap_remove(mismatch_bases))
            {
                Some(variation) => variation,
                None => continue,
            };

            if config.verbose {
                let cov = ref_coverage.get(&p).copied().unwrap_or(0);
                crate::verbose_eprintln!(
                    "    insMM: {}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    mismatch_bases,
                    mismatch_position,
                    mismatch_end,
                    nm3,
                    nm5,
                    vn,
                    insertion_count,
                    variation.cnt,
                    variation.qmean,
                    variation.pmean,
                    cov
                );
            }

            if mismatch_position > p && mismatch_end == 5 {
                let cov_entry = ref_coverage.entry(p).or_default();
                *cov_entry = cov_entry.saturating_add(variation.cnt);
            }

            let mut lref_val = None;
            if mismatch_position > p && mismatch_end == 3 {
                if let Some(ref_base) = reference.get_base(chr, p as u32) {
                    let mut ch_buf = [0u8; 4];
                    let ref_base_str: &str = (ref_base as char).encode_utf8(&mut ch_buf);
                    if let Some(entry) = non_insertion_variants.get_mut(&p) {
                        if let Some(lref) = entry.map.get_mut(ref_base_str) {
                            lref_val = Some(lref);
                        }
                    }
                }
            }

            let vref_mut = get_variation(insertion_variants, p, vn);
            crate::variations::util::adj_cnt(vref_mut, &variation, lref_val);

            if let Some(entry) = non_insertion_variants.get_mut(&mismatch_position) {
                if entry.map.is_empty() {
                    non_insertion_variants.remove(&mismatch_position);
                }
            }
        }

        if misp3 != 0 && mm3_len_is_one {
            let mut remove_misp3 = false;
            if let Some(entry) = non_insertion_variants.get(&misp3) {
                if let Some(var) = entry.map.get(misnt3) {
                    if var.cnt < insertion_count {
                        remove_misp3 = true;
                    }
                }
            }
            if remove_misp3 {
                if let Some(entry) = non_insertion_variants.get_mut(&misp3) {
                    entry.map.swap_remove(misnt3);
                    if entry.map.is_empty() {
                        non_insertion_variants.remove(&misp3);
                    }
                }
            }
        }

        if misp5 != 0 && mm5_len_is_one {
            let mut remove_misp5 = false;
            if let Some(entry) = non_insertion_variants.get(&misp5) {
                if let Some(var) = entry.map.get(misnt5) {
                    if var.cnt < insertion_count {
                        remove_misp5 = true;
                    }
                }
            }
            if remove_misp5 {
                if let Some(entry) = non_insertion_variants.get_mut(&misp5) {
                    entry.map.swap_remove(misnt5);
                    if entry.map.is_empty() {
                        non_insertion_variants.remove(&misp5);
                    }
                }
            }
        }

        for &sc5pp in sc5p {
            if let Some(tv) = soft_clips_5_end.get_mut(&sc5pp) {
                if config.verbose {
                    crate::verbose_eprintln!(
                        "    55: {} {} VN: '{}'  5' seq: ^{}^\n",
                        p,
                        sc5pp,
                        vn,
                        wupseq
                    );
                }
                if !tv.used {
                    let seq = crate::variations::util::find_conseq_sets(
                        tv,
                        conseq_dir5,
                        &adaptor_forward,
                        &adaptor_reverse,
                        config.compat.sclip_majority_count_first,
                    );
                    if config.verbose {
                        crate::verbose_eprintln!(
                            "    ins5: {} {} {} {} VN: {} iCnt: {} vCnt: {}",
                            p,
                            sc5pp,
                            String::from_utf8_lossy(&seq),
                            wupseq,
                            vn,
                            insertion_count,
                            tv.variation.cnt
                        );
                    }
                    if !seq.is_empty() && is_match(&seq, wupseq.as_bytes(), -1, 3) {
                        if config.verbose {
                            crate::verbose_eprintln!(
                                "      ins5: {} {} {} {} VN: {} iCnt: {} cCnt: {} used",
                                p,
                                sc5pp,
                                String::from_utf8_lossy(&seq),
                                wupseq,
                                vn,
                                insertion_count,
                                tv.variation.cnt
                            );
                        }
                        if sc5pp > p {
                            let cov_entry = ref_coverage.entry(p).or_default();
                            *cov_entry = cov_entry.saturating_add(tv.variation.cnt);
                        }
                        let vref_mut = get_variation(insertion_variants, p, vn);
                        crate::variations::util::adj_cnt(vref_mut, &tv.variation, None);

                        if let Some(tv_mut) = soft_clips_5_end.get_mut(&sc5pp) {
                            tv_mut.used = true;
                        }
                    }
                }
            }
        }

        for &sc3pp in sc3p {
            if let Some(tv) = soft_clips_3_end.get_mut(&sc3pp) {
                if config.verbose {
                    crate::verbose_eprintln!(
                        "    33: {} {} VN: '{}'  3' seq: ^{}^\n",
                        p,
                        sc3pp,
                        vn,
                        sanpseq
                    );
                }
                if !tv.used {
                    let seq = crate::variations::util::find_conseq_sets(
                        tv,
                        conseq_dir3,
                        &adaptor_forward,
                        &adaptor_reverse,
                        config.compat.sclip_majority_count_first,
                    );
                    if config.verbose {
                        crate::verbose_eprintln!(
                            "    ins3: {} {} {} {} VN: {} iCnt: {} vCnt: {}",
                            p,
                            sc3pp,
                            String::from_utf8_lossy(&seq),
                            sanpseq,
                            vn,
                            insertion_count,
                            tv.variation.cnt
                        );
                    }
                    let mseq = if !ins3.is_empty() {
                        sanpseq.as_bytes()
                    } else {
                        substr_from(
                            sanpseq.as_bytes(),
                            sc3pp.saturating_sub(p).saturating_sub(1) as isize,
                        )
                    };

                    if !seq.is_empty() && is_match(&seq, mseq, 1, 3) {
                        if config.verbose {
                            crate::verbose_eprintln!(
                                "      ins3: {} {} {} VN: {} iCnt: {} vCnt: {} used",
                                p,
                                sc3pp,
                                String::from_utf8_lossy(&seq),
                                vn,
                                insertion_count,
                                tv.variation.cnt
                            );
                        }
                        if sc3pp <= p
                            || (insert.len() as f64)
                                > (tv.variation.pmean / (tv.variation.cnt as f64))
                        {
                            let cov_entry = ref_coverage.entry(p).or_default();
                            *cov_entry = cov_entry.saturating_add(tv.variation.cnt);
                        }

                        let mut lref_val = None;
                        let mut insert_gt_mean_pos = false;
                        if tv.variation.cnt > 0
                            && (insert.len() as f64)
                                > (tv.variation.pmean / (tv.variation.cnt as f64))
                        {
                            insert_gt_mean_pos = true;
                        }

                        if !insert_gt_mean_pos && sc3pp > p {
                            if let Some(ref_base) = reference.get_base(chr, p as u32) {
                                let mut ch_buf = [0u8; 4];
                                let ref_base_str: &str =
                                    (ref_base as char).encode_utf8(&mut ch_buf);
                                if let Some(entry) = non_insertion_variants.get_mut(&p) {
                                    if let Some(lref) = entry.map.get_mut(ref_base_str) {
                                        lref_val = Some(lref);
                                    }
                                }
                            }
                        }

                        let vref_mut = get_variation(insertion_variants, p, vn);
                        crate::variations::util::adj_cnt(vref_mut, &tv.variation, lref_val);

                        if let Some(tv_mut) = soft_clips_3_end.get_mut(&sc3pp) {
                            tv_mut.used = true;
                        }

                        if insert.len() + 1 == vn.len()
                            && insert.len() > max_read_length as usize
                            && i64::from(sc3pp) >= i64::from(p) + 1 + (insert.len() as i64)
                        {
                            let mut flag = 0;
                            let offset =
                                sc3pp.saturating_sub(p).saturating_sub(1) as usize % insert.len();
                            let mut tvn = vn.clone();
                            let insert_bytes = insert.as_bytes();

                            for (seqi, &seq_b) in seq.iter().enumerate() {
                                if let Some(&ins_b) = insert_bytes.get(seqi + offset) {
                                    let seq_char = seq_b as char;
                                    let ins_char = ins_b as char;
                                    if seq_char != ins_char {
                                        flag += 1;
                                        let shift = seqi + offset + 1;
                                        if let (Some(prefix), Some(suffix)) =
                                            (tvn.get(..shift), tvn.get(shift + 1..))
                                        {
                                            tvn = format!("{prefix}{seq_char}{suffix}");
                                        }
                                    }
                                }
                            }
                            if flag > 0 {
                                if let Some(entry) = insertion_variants.get_mut(&p) {
                                    if let Some(variation) = entry.map.swap_remove(vn) {
                                        entry.map.insert(tvn.clone(), variation);
                                    }
                                }
                                new_ins = tvn;
                            }
                        }
                    }
                }
            }
        }

        if let (Some(&first3), Some(&first5)) = (sc3p.first(), sc5p.first()) {
            let diff35 = i64::from(first3) - i64::from(first5);
            // ports VariationRealigner.java:921: the bound stays a double (no truncation).
            if first3 > first5.saturating_add(3)
                && (diff35 as f64) < (max_read_length as f64) * 0.75
            {
                if let Some(ref_base) = reference.get_base(chr, p as u32) {
                    let mut ch_buf = [0u8; 4];
                    let ref_base_str: &str = (ref_base as char).encode_utf8(&mut ch_buf);
                    if let Some(entry) = non_insertion_variants.get_mut(&p) {
                        if let Some(ref_var) = entry.map.get_mut(ref_base_str) {
                            crate::variations::util::adj_ref_factor(
                                ref_var,
                                ((diff35 - 1) as f64) / (max_read_length as f64),
                            );
                        }
                    }
                }
                let vref_mut = get_variation(insertion_variants, p, vn);
                crate::variations::util::adj_ref_factor(
                    vref_mut,
                    -((diff35 - 1) as f64) / (max_read_length as f64),
                );
            }
        }
    }

    for tpl in tmp.get(1..).unwrap_or(&[]).iter().rev() {
        let p = tpl.position;
        let vn = &tpl.description_string;

        if !insertion_variants.contains_key(&p) {
            continue;
        }

        let mut vref_cnt = 0;
        let mut vref_exists = false;
        if let Some(entry) = insertion_variants.get(&p) {
            if let Some(vref) = entry.map.get(vn) {
                vref_cnt = vref.cnt;
                vref_exists = true;
            }
        }

        if !vref_exists {
            continue;
        }

        if let Some(tn) = parse_atgs_amp_atgs_end(vn) {
            let mut tref_cnt = 0;
            let mut tref_exists = false;
            if let Some(entry) = insertion_variants.get(&p) {
                if let Some(tref) = entry.map.get(tn) {
                    tref_cnt = tref.cnt;
                    tref_exists = true;
                }
            }

            if tref_exists && vref_cnt < tref_cnt {
                let tv = match insertion_variants
                    .get_mut(&p)
                    .and_then(|entry| entry.map.swap_remove(vn))
                {
                    Some(tv) => tv,
                    None => continue,
                };

                let mut ref_base_var = None;
                if let Some(ref_base) = reference.get_base(chr, p as u32) {
                    let mut ch_buf = [0u8; 4];
                    let ref_base_str: &str = (ref_base as char).encode_utf8(&mut ch_buf);
                    if let Some(entry) = non_insertion_variants.get_mut(&p) {
                        if let Some(lref) = entry.map.get_mut(ref_base_str) {
                            ref_base_var = Some(lref);
                        }
                    }
                }

                let tref = get_variation(insertion_variants, p, tn);
                tref.tile_planted |= tv.tile_planted;
                crate::variations::util::adj_cnt(tref, &tv, ref_base_var);

                if let Some(entry) = insertion_variants.get_mut(&p) {
                    if entry.map.is_empty() {
                        insertion_variants.remove(&p);
                    }
                }
            }
        }
    }

    // `Switch 45` (`CompatProfile::complex_indel_and_lgins_concordance`):
    // Fold minority `+ins` partial variations whose downstream `&extra` bases fell below
    // `base_qual` (or were read-end stranded) into a dominant `+ins&extra` complex insertion
    // at the same locus (`vref_cnt >= 2 * tref_cnt`), without double-subtracting `lref`.
    if config.compat.complex_indel_and_lgins_concordance {
        let mut extra_mnp_key = String::new();
        let mut raw_buf = Vec::new();
        for tpl in &tmp {
            let p = tpl.position;
            let vn = tpl.description_string.as_str();
            let (Some(tn), Some(extra)) = (parse_atgs_amp_atgs_end(vn), parse_amp_atgc(vn)) else {
                continue;
            };
            if extra.is_empty() {
                continue;
            }
            let (vref_cnt, tref_stats) = match insertion_variants.get(&p) {
                Some(entry) => {
                    let vc = entry.map.get(vn).map_or(0, |v| v.cnt);
                    let ts = entry.map.get(tn).map(|t| (t.cnt, t.pmean, t.qmean));
                    (vc, ts)
                }
                None => continue,
            };
            let Some((tref_cnt, tref_pmean, tref_qmean)) = tref_stats else {
                continue;
            };
            if !(tref_cnt > 0 && tref_cnt.saturating_mul(2) <= vref_cnt) {
                continue;
            }

            let p_next = p.saturating_add(1);
            let first_extra = extra.as_bytes().first().copied();
            let mut lowq_matching_next: i32 = 0;
            if let Some(nentry) = non_insertion_variants.get(&p_next) {
                for (k, v) in nentry.map.iter() {
                    if v.locnt > 0
                        && first_extra.is_some_and(|eb| k.as_bytes().first() == Some(&eb))
                    {
                        lowq_matching_next = lowq_matching_next.saturating_add(v.locnt);
                    }
                }
            }
            let ins_seq_len = tn.len().saturating_sub(1) as f64;
            let is_lowq_or_end_stranded = lowq_matching_next.saturating_mul(2) >= tref_cnt
                || (tref_pmean / (tref_cnt as f64)) <= ins_seq_len
                || (tref_qmean / (tref_cnt as f64)) < config.base_qual;
            if !is_lowq_or_end_stranded {
                continue;
            }

            let Some(tv) = insertion_variants
                .get_mut(&p)
                .and_then(|entry| entry.map.shift_remove(tn))
            else {
                continue;
            };
            let vref = get_variation(insertion_variants, p, vn);
            vref.tile_planted |= tv.tile_planted;
            crate::variations::util::adj_cnt(vref, &tv, None);

            format_mnp_key_into(&mut extra_mnp_key, &mut raw_buf, extra.as_bytes());
            if let Some(nentry) = non_insertion_variants.get_mut(&p_next) {
                let drop_lowq_tail = nentry
                    .map
                    .get(&extra_mnp_key)
                    .is_some_and(|v| v.hicnt == 0 && v.cnt <= tv.cnt);
                if drop_lowq_tail {
                    nentry.map.shift_remove(&extra_mnp_key);
                    if nentry.map.is_empty() && nentry.sv.is_none() {
                        non_insertion_variants.remove(&p_next);
                    }
                }
            }
        }
    }

    new_ins
}

/// Computes the net indel length of a `realignlgins30` allele key (`None` for symbolic `<...>`).
#[inline]
fn lgins30_net_delta(ins_str: &str) -> Option<usize> {
    if ins_str.contains('<') {
        return None;
    }
    if let Some(rest) = ins_str.strip_prefix('+') {
        if let Some((part1, _)) = rest.split_once('&') {
            return Some(part1.len());
        }
        return Some(rest.len());
    }
    if let Some(rest) = ins_str.strip_prefix('-') {
        let n_digits = rest.bytes().take_while(u8::is_ascii_digit).count();
        let d = rest.get(..n_digits)?.parse::<usize>().ok()?;
        let tail = rest.get(n_digits..).unwrap_or("");
        if let Some(seq) = tail.strip_prefix('^') {
            return Some(d.abs_diff(seq.len()));
        }
        if let Some(seq) = tail.strip_prefix('&') {
            return Some(d.abs_diff(seq.len()));
        }
        return Some(d);
    }
    if let Some((d_str, seq)) = ins_str.split_once('^') {
        return d_str
            .parse::<isize>()
            .ok()
            .map(|d| d.unsigned_abs().abs_diff(seq.len()));
    }
    None
}

/// Ports `VariationRealigner.realignlgdel`.
pub fn realignlgdel(
    bams: Option<&[String]>,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    region: &crate::regions::Region,
    config: &crate::config::Config,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    max_read_length: i32,
    svfdel: &mut Vec<Sclip>,
    svrdel: &mut Vec<Sclip>,
    splice: &mut rustc_hash::FxHashSet<String>,
) {
    realignlgdel_with_split_origin(
        bams,
        reference,
        chr,
        chr_len,
        region,
        config,
        non_insertion_variants,
        insertion_variants,
        ref_coverage,
        soft_clips_5_end,
        soft_clips_3_end,
        max_read_length,
        svfdel,
        svrdel,
        splice,
        None,
        None,
        &mut Vec::new(),
        None,
    );
}

#[allow(clippy::too_many_arguments)]
fn realignlgdel_with_split_origin(
    bams: Option<&[String]>,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    region: &crate::regions::Region,
    config: &crate::config::Config,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    max_read_length: i32,
    svfdel: &mut Vec<Sclip>,
    svrdel: &mut Vec<Sclip>,
    splice: &mut rustc_hash::FxHashSet<String>,
    split_parent_start: Option<crate::types::Pos1>,
    split_parent_end: Option<crate::types::Pos1>,
    piled_split_overhang_spans: &mut Vec<(i32, i32)>,
    max_net_indel_bp: Option<usize>,
) {
    let max_read_length = config.effective_realign_window(max_read_length);
    let (adaptor_forward, adaptor_reverse) = fill_adaptor_sets(&config.adaptor);
    let min_reads = i32::try_from(config.min_reads).unwrap_or(i32::MAX);
    let indel_size = i32::try_from(config.indel_size).unwrap_or(i32::MAX);
    let extension = 5000;
    let longmm = 3;
    let region_start_i32 = i32::try_from(region.start.0).unwrap_or(i32::MAX);
    let region_end_i32 = i32::try_from(region.end.0).unwrap_or(i32::MAX);
    let min_clip_pos = region_start_i32.saturating_sub(extension);
    let max_clip_pos = region_end_i32.saturating_add(extension);
    let internal_split_orig_start = split_parent_start.filter(|orig| region.start.0 > orig.0);

    // Work on 5' clipped reads

    let mut tmp5 = Vec::new();
    for (&p, sc) in btree_range_inclusive(soft_clips_5_end, min_clip_pos, max_clip_pos) {
        tmp5.push((p, sc.variation.cnt));
    }
    tmp5.sort_by(|a, b| {
        let cmp_cnt = b.1.cmp(&a.1);
        if cmp_cnt != std::cmp::Ordering::Equal {
            cmp_cnt
        } else {
            a.0.cmp(&b.0)
        }
    });

    let mut svcov = 0;

    for (p, _) in tmp5 {
        let (cnt, seq, sc5_variation) = {
            let Some(sc) = soft_clips_5_end.get_mut(&p) else {
                continue;
            };
            let cnt = sc.variation.cnt;
            if cnt < min_reads {
                break;
            }
            if sc.used {
                continue;
            }
            let seq = crate::variations::util::find_conseq_sets(
                sc,
                5,
                &adaptor_forward,
                &adaptor_reverse,
                config.compat.sclip_majority_count_first,
            );
            if seq.len() < 7 {
                continue;
            }
            (cnt, seq, sc.variation.clone())
        };

        if config.verbose {
            crate::verbose_eprintln!(
                "  Working Realignlgdel: 5' {} '{}' {}",
                p,
                String::from_utf8_lossy(&seq),
                cnt
            );
        }

        let mut bp = find_bp_with_mode(
            &seq,
            p.saturating_sub(5),
            reference,
            -1,
            chr,
            indel_size,
            chr_len,
            config.is_long_read_preset() && indel_size > 500,
        );
        let mut extra = Vec::new();
        let mut extra_str = Vec::new();
        let from_find_match = bp == 0;

        if let Some(max_bp) = max_net_indel_bp {
            if bp != 0 {
                let d_est = p.saturating_sub(bp);
                if d_est <= 0 || usize::try_from(d_est).is_ok_and(|d| d > max_bp) {
                    continue;
                }
            }
        }

        if bp == 0 {
            if crate::variations::util::is_low_complex_seq(&seq) {
                continue;
            }
            let match_res =
                crate::sv::find_match(&seq, reference, p, -1, 17, 1, chr, config.verbose);
            bp = match_res.base_position;
            extra_str = match_res.matched_sequence;
            let p_minus_bp = i64::from(p) - i64::from(bp);
            if !(bp != 0 && p_minus_bp > 15 && p_minus_bp < 150000) {
                continue;
            }
            bp = bp.saturating_add(1);

            if let Some(max_bp) = max_net_indel_bp {
                let eff_del = p
                    .saturating_sub(bp)
                    .saturating_sub(i32::try_from(extra_str.len()).unwrap_or(i32::MAX));
                if eff_del < 0 || usize::try_from(eff_del).is_ok_and(|d| d > max_bp) {
                    continue;
                }
                svcov = 0;
                if cnt <= min_reads {
                    continue;
                }
            } else {
                let mut lists = [&mut *svfdel, &mut *svrdel];
                let sv_mark =
                    crate::sv::mark_sv(bp, p, &mut lists, max_read_length, config.verbose);
                svcov = sv_mark.0;
                let clusters = sv_mark.1;
                let pairs = sv_mark.2;

                if svcov == 0 && cnt <= min_reads {
                    continue;
                }

                let sv = crate::variations::VariationMap::get_sv(non_insertion_variants, bp);
                sv.r#type = "DEL".to_string();
                sv.pairs = sv.pairs.saturating_add(pairs);
                sv.splits = sv.splits.saturating_add(cnt);
                sv.clusters = sv.clusters.saturating_add(clusters);
            }

            if bp < region_start_i32 {
                let tts = bp.saturating_sub(max_read_length);
                let mut tte = bp.saturating_add(max_read_length);
                if tte >= region_start_i32 {
                    tte = region_start_i32.saturating_sub(1);
                }
                if let Err(e) = ensure_reference_loaded(
                    reference,
                    chr,
                    tts,
                    tte,
                    max_read_length,
                    chr_len,
                    config,
                ) {
                    log::warn!("ensure_reference_loaded failed: {:?}", e);
                }
                if internal_split_orig_start.is_none() {
                    if let Err(e) = partial_pipeline(
                        bams,
                        chr,
                        tts,
                        tte,
                        reference,
                        config,
                        region,
                        non_insertion_variants,
                        insertion_variants,
                        ref_coverage,
                        soft_clips_5_end,
                        soft_clips_3_end,
                        splice,
                        max_read_length,
                    ) {
                        log::warn!("partial_pipeline failed: {:?}", e);
                    }
                }
            }
        }

        let mut dellen = p.saturating_sub(bp);
        let mut en = 0;
        let gt;

        if extra_str.is_empty() {
            while let Some(&seq_b) = seq.get(en) {
                let ref_ch = i32::try_from(en)
                    .ok()
                    .and_then(|ei| bp.checked_sub(ei))
                    .and_then(|p| p.checked_sub(1))
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                if ref_ch.is_some() && ref_ch != Some(seq_b) {
                    extra.push(seq_b);
                    en += 1;
                } else {
                    break;
                }
            }
            if !extra.is_empty() {
                extra.reverse();
                let extra_str_val = String::from_utf8_lossy(&extra).into_owned();
                gt = format!("-{}&{}", dellen, extra_str_val).into_bytes();
                bp = bp.saturating_sub(extra.len() as i32);
            } else {
                gt = format!("-{}", dellen).into_bytes();
            }
        } else {
            dellen = dellen.saturating_sub(extra_str.len() as i32);
            if dellen == 0 {
                gt = format!(
                    "-{}^{}",
                    extra_str.len(),
                    String::from_utf8_lossy(&extra_str)
                )
                .into_bytes();
            } else {
                gt = format!("-{}&{}", dellen, String::from_utf8_lossy(&extra_str)).into_bytes();
            }
        }
        if let Some(max_bp) = max_net_indel_bp {
            let extra_len = extra.len().max(extra_str.len());
            let d_abs = dellen.max(0) as usize;
            if dellen < 0 || d_abs > max_bp || d_abs.abs_diff(extra_len) > max_bp {
                continue;
            }
        }

        if let Some(orig_start) = internal_split_orig_start {
            ensure_split_overhang_bp_piled(
                bp,
                orig_start,
                split_parent_end,
                from_find_match,
                piled_split_overhang_spans,
                bams,
                chr,
                chr_len,
                reference,
                config,
                region,
                non_insertion_variants,
                insertion_variants,
                ref_coverage,
                soft_clips_5_end,
                soft_clips_3_end,
                splice,
                max_read_length,
            );
        }

        if config.verbose {
            crate::verbose_eprintln!(
                "  Found Realignlgdel: {} {} 5' {} '{}' {}",
                bp,
                String::from_utf8_lossy(&gt),
                p,
                String::from_utf8_lossy(&seq),
                cnt
            );
        }

        let mut n: i32 = 0;
        if extra.is_empty() && extra_str.is_empty() {
            loop {
                let base_bp = bp
                    .checked_add(n)
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                let base_bp_del = bp
                    .checked_add(dellen)
                    .and_then(|p| p.checked_add(n))
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                if base_bp.is_some() && base_bp_del.is_some() && base_bp == base_bp_del {
                    if n == i32::MAX {
                        break;
                    }
                    n = n.saturating_add(1);
                } else {
                    break;
                }
            }
        }

        let mut sc3p = bp.saturating_add(n);
        let mut str_seq = Vec::new();
        let mut mcnt = 0;
        while mcnt <= longmm {
            let base_bp = bp
                .checked_add(n)
                .and_then(|p| u32::try_from(p).ok())
                .and_then(|pos| reference.get_base(chr, pos));
            let base_bp_del = bp
                .checked_add(dellen)
                .and_then(|p| p.checked_add(n))
                .and_then(|p| u32::try_from(p).ok())
                .and_then(|pos| reference.get_base(chr, pos));
            if let (Some(b_bp), Some(b_bp_del)) = (base_bp, base_bp_del) {
                if b_bp != b_bp_del {
                    str_seq.push(b_bp_del);
                    mcnt += 1;
                    if n == i32::MAX {
                        break;
                    }
                    n = n.saturating_add(1);
                    continue;
                }
            }
            break;
        }

        if str_seq.len() == 1 {
            let mut nm: i32 = 0;
            loop {
                let base_bp = bp
                    .checked_add(n)
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                let base_bp_del = bp
                    .checked_add(dellen)
                    .and_then(|p| p.checked_add(n))
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                if base_bp.is_some() && base_bp_del.is_some() && base_bp == base_bp_del {
                    if n == i32::MAX {
                        break;
                    }
                    n = n.saturating_add(1);
                    if n != 0 {
                        nm = nm.saturating_add(1);
                    }
                } else {
                    break;
                }
            }
            if nm >= 3 && !soft_clips_3_end.contains_key(&sc3p) {
                sc3p = bp.saturating_add(n);
            }
        }

        let mut should_continue = false;
        if let Some(entry) = non_insertion_variants.get(&bp) {
            if entry.sv.is_some()
                && !soft_clips_3_end.contains_key(&sc3p)
                && svcov == 0
                && cnt <= min_reads
            {
                crate::variations::VariationMap::remove_sv(non_insertion_variants, bp);
                should_continue = true;
            }
        }
        if should_continue {
            continue;
        }

        let gt_str = String::from_utf8_lossy(&gt).into_owned();
        {
            let tv = crate::variations::get_variation(non_insertion_variants, bp, &gt_str);
            tv.tile_planted = true;
            tv.qstd = true;
            tv.pstd = true;
            crate::variations::util::adj_cnt(tv, &sc5_variation, None);
        }

        if let Some(sc) = soft_clips_5_end.get_mut(&p) {
            sc.used = bp != 0;
        }

        if !ref_coverage.contains_key(&bp) {
            if let Some(&cov_p) = ref_coverage.get(&p) {
                ref_coverage.insert(bp, cov_p);
            }
        }

        if dellen < indel_size {
            inc_ref_coverage_bounded(
                ref_coverage,
                reference,
                chr,
                region,
                bp,
                bp.saturating_add(dellen),
                sc5_variation.cnt,
            );
        }

        if let Some(sclip) = soft_clips_3_end.get_mut(&sc3p) {
            if !sclip.used {
                {
                    let tv = crate::variations::get_variation(non_insertion_variants, bp, &gt_str);
                    crate::variations::util::adj_cnt(tv, &sclip.variation, None);
                }
                if sc3p > bp {
                    let ref_base_ch = u32::try_from(bp)
                        .ok()
                        .and_then(|pos| reference.get_base(chr, pos));
                    if let Some(ref_var) = crate::variations::get_variation_maybe_mut(
                        non_insertion_variants,
                        bp,
                        ref_base_ch,
                    ) {
                        crate::variations::util::sub_variation_from_ref(
                            ref_var,
                            &sclip.variation,
                            true,
                        );
                    }
                }

                if sc3p == bp && dellen < indel_size {
                    inc_ref_coverage_bounded(
                        ref_coverage,
                        reference,
                        chr,
                        region,
                        bp,
                        bp.saturating_add(dellen),
                        sclip.variation.cnt,
                    );
                }

                for ip in bp.saturating_add(1)..sc3p {
                    let ref_ch_opt = dellen
                        .checked_add(ip)
                        .and_then(|p| u32::try_from(p).ok())
                        .and_then(|pos| reference.get_base(chr, pos));
                    let mut cnt_is_zero = false;
                    if let Some(vv) = crate::variations::get_variation_maybe_mut(
                        non_insertion_variants,
                        ip,
                        ref_ch_opt,
                    ) {
                        rm_cnt(vv, &sclip.variation);
                        if vv.cnt == 0 {
                            cnt_is_zero = true;
                        }
                    }
                    if cnt_is_zero {
                        if let Some(ref_ch) = ref_ch_opt {
                            let mut ch_buf = [0u8; 4];
                            let ref_ch_str: &str = (ref_ch as char).encode_utf8(&mut ch_buf);
                            if let Some(vm) = non_insertion_variants.get_mut(&ip) {
                                vm.map.shift_remove(ref_ch_str);
                            }
                        }
                    }
                    if let Some(vm) = non_insertion_variants.get(&ip) {
                        if vm.map.is_empty() {
                            non_insertion_variants.remove(&ip);
                        }
                    }
                }

                sclip.used = bp != 0;
            }
        }

        let mut dels5 = BTreeMap::new();
        let mut inner_map = rustc_hash::FxHashMap::default();
        let tv_cnt = crate::variations::get_variation(non_insertion_variants, bp, &gt_str).cnt;
        inner_map.insert(gt_str.clone(), tv_cnt);
        dels5.insert(bp, inner_map);

        realigndel(
            bams,
            &dels5,
            reference,
            chr,
            chr_len,
            config,
            non_insertion_variants,
            ref_coverage,
            soft_clips_5_end,
            soft_clips_3_end,
            max_read_length,
        );

        if let Some(entry) = non_insertion_variants.get_mut(&bp) {
            if let Some(ref mut sv) = entry.sv {
                if let Some(inner) = dels5.get(&bp) {
                    if let Some(&dels5_cnt) = inner.get(&gt_str) {
                        let tv_cnt = entry.map.get(&gt_str).map(|v| v.cnt).unwrap_or(0);
                        sv.splits = sv.splits.saturating_add(tv_cnt.saturating_sub(dels5_cnt));
                    }
                }
            }
        }

        let tv_cnt = crate::variations::get_variation(non_insertion_variants, bp, &gt_str).cnt;
        if svcov > tv_cnt {
            let tv = crate::variations::get_variation(non_insertion_variants, bp, &gt_str);
            add_var_factor(
                tv,
                (i64::from(svcov) - i64::from(tv_cnt)) as f64 / tv_cnt as f64,
            );
        }

        if config.verbose {
            let tv_cnt = crate::variations::get_variation(non_insertion_variants, bp, &gt_str).cnt;
            crate::verbose_eprintln!(
                "  Found lgdel done: {} {} {} 5' {} {}\n",
                bp,
                gt_str,
                p,
                String::from_utf8_lossy(&seq),
                tv_cnt
            );
        }
    }

    // Work on 3' clipped reads
    // Ports VariationRealigner.java:1201 `svcov = 0;`: the 5' phase's SV coverage must not
    // leak into the 3' phase's `svcov == 0` removal check or `svcov > tv_cnt` factor.
    svcov = 0;
    let mut tmp3 = Vec::new();
    for (&p, sc) in btree_range_inclusive(soft_clips_3_end, min_clip_pos, max_clip_pos) {
        tmp3.push((p, sc.variation.cnt));
    }
    tmp3.sort_by(|a, b| {
        let cmp_cnt = b.1.cmp(&a.1);
        if cmp_cnt != std::cmp::Ordering::Equal {
            cmp_cnt
        } else {
            a.0.cmp(&b.0)
        }
    });

    for (p, _) in tmp3 {
        let (cnt, seq, mut sc3_variation) = {
            let Some(sc) = soft_clips_3_end.get_mut(&p) else {
                continue;
            };
            let cnt = sc.variation.cnt;
            if cnt < min_reads {
                break;
            }
            if sc.used {
                continue;
            }
            let seq = crate::variations::util::find_conseq_sets(
                sc,
                3,
                &adaptor_forward,
                &adaptor_reverse,
                config.compat.sclip_majority_count_first,
            );
            if seq.len() < 7 {
                continue;
            }
            (cnt, seq, sc.variation.clone())
        };

        if config.verbose {
            crate::verbose_eprintln!(
                "  Working Realignlgdel: 3' {} '{}' {}",
                p,
                String::from_utf8_lossy(&seq),
                cnt
            );
        }

        let mut bp = find_bp_with_mode(
            &seq,
            p.saturating_add(5),
            reference,
            1,
            chr,
            indel_size,
            chr_len,
            config.is_long_read_preset() && indel_size > 500,
        );
        let mut extra = Vec::new();
        let mut extra_str = Vec::new();
        let from_find_match = bp == 0;

        if let Some(max_bp) = max_net_indel_bp {
            if bp != 0 {
                let d_est = bp.saturating_sub(p);
                if d_est <= 0 || usize::try_from(d_est).is_ok_and(|d| d > max_bp) {
                    continue;
                }
            }
        }

        if bp == 0 {
            if crate::variations::util::is_low_complex_seq(&seq) {
                continue;
            }
            let match_res =
                crate::sv::find_match(&seq, reference, p, 1, 17, 1, chr, config.verbose);
            bp = match_res.base_position;
            extra_str = match_res.matched_sequence;
            let bp_minus_p = i64::from(bp) - i64::from(p);
            let p_minus_bp = i64::from(p) - i64::from(bp);
            if !(bp != 0 && bp_minus_p > 15 && p_minus_bp < 150000) {
                continue;
            }

            if let Some(max_bp) = max_net_indel_bp {
                let eff_del = bp
                    .saturating_sub(p)
                    .saturating_sub(i32::try_from(extra_str.len()).unwrap_or(i32::MAX));
                if eff_del < 0 || usize::try_from(eff_del).is_ok_and(|d| d > max_bp) {
                    continue;
                }
                svcov = 0;
                if cnt <= min_reads {
                    continue;
                }
            } else {
                let mut lists = [&mut *svfdel, &mut *svrdel];
                let sv_mark =
                    crate::sv::mark_sv(p, bp, &mut lists, max_read_length, config.verbose);
                svcov = sv_mark.0;
                let clusters = sv_mark.1;
                let pairs = sv_mark.2;

                if svcov == 0 && cnt <= min_reads {
                    continue;
                }

                let sv = crate::variations::VariationMap::get_sv(non_insertion_variants, p);
                sv.r#type = "DEL".to_string();
                sv.pairs = sv.pairs.saturating_add(pairs);
                sv.splits = sv.splits.saturating_add(cnt);
                sv.clusters = sv.clusters.saturating_add(clusters);
            }

            if bp > region_end_i32 {
                let mut tts = bp.saturating_sub(max_read_length);
                let tte = bp.saturating_add(max_read_length);
                if tts <= region_end_i32 {
                    tts = region_end_i32.saturating_add(1);
                }
                if let Err(e) = ensure_reference_loaded(
                    reference,
                    chr,
                    tts,
                    tte,
                    max_read_length,
                    chr_len,
                    config,
                ) {
                    log::warn!("ensure_reference_loaded failed: {:?}", e);
                }
                partial_pipeline_split_aware(
                    (split_parent_start, split_parent_end),
                    piled_split_overhang_spans,
                    bams,
                    chr,
                    tts,
                    tte,
                    reference,
                    config,
                    region,
                    non_insertion_variants,
                    insertion_variants,
                    ref_coverage,
                    soft_clips_5_end,
                    soft_clips_3_end,
                    splice,
                    max_read_length,
                );
            }
        }

        let mut dellen = bp.saturating_sub(p);
        let mut en = 0;
        if !extra_str.is_empty() {
            dellen = dellen.saturating_sub(extra_str.len() as i32);
        } else {
            while let Some(&seq_b) = seq.get(en) {
                let ref_ch = i32::try_from(en)
                    .ok()
                    .and_then(|ei| bp.checked_add(ei))
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                if ref_ch.is_some() && ref_ch != Some(seq_b) {
                    extra.push(seq_b);
                    en += 1;
                } else {
                    break;
                }
            }
        }

        let mut gt = format!("-{}", dellen).into_bytes();
        let mut sc5p = bp;
        bp = p;

        if !extra.is_empty() {
            let extra_str_val = String::from_utf8_lossy(&extra).into_owned();
            gt = format!("-{}&{}", dellen, extra_str_val).into_bytes();
            sc5p = sc5p.saturating_add(extra.len() as i32);
        } else if !extra_str.is_empty() {
            let extra_str_val = String::from_utf8_lossy(&extra_str).into_owned();
            gt = format!("-{}&{}", dellen, extra_str_val).into_bytes();
        } else {
            loop {
                let base_bp_prev = bp
                    .checked_sub(1)
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                let base_bp_del_prev = bp
                    .checked_add(dellen)
                    .and_then(|p| p.checked_sub(1))
                    .and_then(|p| u32::try_from(p).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                if base_bp_prev.is_some()
                    && base_bp_del_prev.is_some()
                    && base_bp_prev == base_bp_del_prev
                {
                    let Some(next_bp) = bp.checked_sub(1) else {
                        break;
                    };
                    bp = next_bp;
                    if bp != 0 {
                        sc5p = sc5p.saturating_sub(1);
                    }
                } else {
                    break;
                }
            }

            if bp != p {
                let mut move_sv = None;
                if let Some(entry) = non_insertion_variants.get_mut(&p) {
                    if let Some(sv) = entry.sv.take() {
                        move_sv = Some(sv);
                        entry.map.shift_remove("SV");
                    }
                }
                if let Some(sv) = move_sv {
                    let dest = non_insertion_variants.get_or_put_with(bp, VariationMap::new);
                    dest.sv = Some(sv);
                    dest.map
                        .insert("SV".to_string(), crate::variations::Variation::new());
                }
            }
        }

        if let Some(max_bp) = max_net_indel_bp {
            let extra_len = extra.len().max(extra_str.len());
            let d_abs = dellen.max(0) as usize;
            if dellen < 0 || d_abs > max_bp || d_abs.abs_diff(extra_len) > max_bp {
                continue;
            }
        }

        if p >= region_start_i32 {
            if let Some(orig_start) = internal_split_orig_start {
                ensure_split_overhang_bp_piled(
                    bp,
                    orig_start,
                    split_parent_end,
                    from_find_match,
                    piled_split_overhang_spans,
                    bams,
                    chr,
                    chr_len,
                    reference,
                    config,
                    region,
                    non_insertion_variants,
                    insertion_variants,
                    ref_coverage,
                    soft_clips_5_end,
                    soft_clips_3_end,
                    splice,
                    max_read_length,
                );
            }
        }

        let mut should_continue = false;
        if let Some(entry) = non_insertion_variants.get(&bp) {
            if entry.sv.is_some()
                && !soft_clips_5_end.contains_key(&sc5p)
                && svcov == 0
                && cnt <= min_reads
            {
                crate::variations::VariationMap::remove_sv(non_insertion_variants, bp);
                should_continue = true;
            }
        }
        if should_continue {
            continue;
        }

        let gt_str = String::from_utf8_lossy(&gt).into_owned();
        if config.verbose {
            crate::verbose_eprintln!(
                "  Found Realignlgdel: bp: {} {} 3' {} 5'clip: {} '{}' {}",
                bp,
                gt_str,
                p,
                sc5p,
                String::from_utf8_lossy(&seq),
                cnt
            );
        }

        {
            let tv = crate::variations::get_variation(non_insertion_variants, bp, &gt_str);
            if p >= region_start_i32
                || bp >= region_start_i32
                || internal_split_orig_start.is_none()
            {
                tv.tile_planted = true;
            }
            tv.qstd = true;
            tv.pstd = true;
        }

        if dellen < indel_size {
            let tp_end = bp
                .saturating_add(dellen)
                .saturating_add(extra.len() as i32)
                .saturating_add(extra_str.len() as i32);
            inc_ref_coverage_bounded(
                ref_coverage,
                reference,
                chr,
                region,
                bp,
                tp_end,
                sc3_variation.cnt,
            );
        }

        if !ref_coverage.contains_key(&bp) {
            if let Some(&cov_p_prev) = ref_coverage.get(&(p.saturating_sub(1))) {
                ref_coverage.insert(bp, cov_p_prev);
            } else {
                ref_coverage.insert(bp, sc3_variation.cnt);
            }
        }

        sc3_variation.invalidate_exact_moments();
        sc3_variation.pmean += (dellen as f64) * (sc3_variation.cnt as f64);
        {
            let tv = crate::variations::get_variation(non_insertion_variants, bp, &gt_str);
            crate::variations::util::adj_cnt(tv, &sc3_variation, None);
        }

        if let Some(sc) = soft_clips_3_end.get_mut(&p) {
            sc.used = p.saturating_add(dellen) != 0;
            sc.variation.invalidate_exact_moments();
            sc.variation.pmean = sc3_variation.pmean;
        }

        let mut dels5 = BTreeMap::new();
        let mut map = rustc_hash::FxHashMap::default();
        let tv_cnt = crate::variations::get_variation(non_insertion_variants, bp, &gt_str).cnt;
        map.insert(gt_str.clone(), tv_cnt);
        dels5.insert(bp, map);

        realigndel(
            bams,
            &dels5,
            reference,
            chr,
            chr_len,
            config,
            non_insertion_variants,
            ref_coverage,
            soft_clips_5_end,
            soft_clips_3_end,
            max_read_length,
        );

        if let Some(entry) = non_insertion_variants.get_mut(&bp) {
            if let Some(ref mut sv) = entry.sv {
                if let Some(inner) = dels5.get(&bp) {
                    if let Some(&dels5_cnt) = inner.get(&gt_str) {
                        let tv_cnt = entry.map.get(&gt_str).map(|v| v.cnt).unwrap_or(0);
                        sv.splits = sv.splits.saturating_add(tv_cnt.saturating_sub(dels5_cnt));
                    }
                }
            }
        }

        if config.verbose {
            let tv_cnt = crate::variations::get_variation(non_insertion_variants, bp, &gt_str).cnt;
            crate::verbose_eprintln!(
                "  Found lgdel: {} {} {} 3' '{}' {}\n",
                bp,
                gt_str,
                p,
                String::from_utf8_lossy(&seq),
                tv_cnt
            );
        }

        let tv_cnt = crate::variations::get_variation(non_insertion_variants, bp, &gt_str).cnt;
        if svcov > tv_cnt {
            let tv = crate::variations::get_variation(non_insertion_variants, bp, &gt_str);
            add_var_factor(
                tv,
                (i64::from(svcov) - i64::from(tv_cnt)) as f64 / tv_cnt as f64,
            );
        }
    }
}

/// Ports `VariationRealigner.realignlgins30`.
pub fn realignlgins30(
    bams: Option<&[String]>,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    region: &crate::regions::Region,
    config: &crate::config::Config,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    max_read_length: i32,
) {
    realignlgins30_with_max_net_indel(
        bams,
        reference,
        chr,
        chr_len,
        region,
        config,
        non_insertion_variants,
        insertion_variants,
        ref_coverage,
        soft_clips_5_end,
        soft_clips_3_end,
        max_read_length,
        None,
    );
}

#[expect(
    clippy::too_many_arguments,
    reason = "ports VarDictJava realignlgins30 state maps plus optional max_net_indel_bp cap"
)]
fn realignlgins30_with_max_net_indel(
    bams: Option<&[String]>,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    region: &crate::regions::Region,
    config: &crate::config::Config,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    max_read_length: i32,
    max_net_indel_bp: Option<usize>,
) {
    let max_read_length = config.effective_realign_window(max_read_length);
    let (adaptor_forward, adaptor_reverse) = fill_adaptor_sets(&config.adaptor);
    let extension = 5000;
    let region_start_i32 = i32::try_from(region.start.0).unwrap_or(i32::MAX);
    let region_end_i32 = i32::try_from(region.end.0).unwrap_or(i32::MAX);
    let min_clip_pos = region_start_i32.saturating_sub(extension);
    let max_clip_pos = region_end_i32.saturating_add(extension);

    let mut tmp5 = Vec::new();
    for (&p, sc) in btree_range_inclusive(soft_clips_5_end, min_clip_pos, max_clip_pos) {
        tmp5.push((p, sc.variation.cnt));
    }
    tmp5.sort_by(|a, b| {
        let cmp_cnt = b.1.cmp(&a.1);
        if cmp_cnt != std::cmp::Ordering::Equal {
            cmp_cnt
        } else {
            a.0.cmp(&b.0)
        }
    });

    let mut tmp3_by_pos = Vec::new();
    for (&p, sc) in btree_range_inclusive(soft_clips_3_end, min_clip_pos, max_clip_pos) {
        tmp3_by_pos.push((p, sc.variation.cnt));
    }
    let mut tmp3_sorted: Option<Vec<(i32, i32)>> = None;
    let mut win_buf: Vec<(i32, i32)> = Vec::new();
    let mut seq5_stack = [0u8; 512];
    let mut seq5_heap = Vec::new();
    let mut seq3_stack = [0u8; 512];
    let mut seq3_heap = Vec::new();

    let max_dist_53 = (max_read_length as f64 * 2.5) as i32;
    let max_dist_35 = max_read_length.saturating_sub(10);
    for (p5, cnt5) in tmp5 {
        if soft_clips_5_end.get(&p5).is_none_or(|sc| sc.used) {
            continue;
        }
        let lo_i64 = i64::from(p5) - i64::from(max_dist_53);
        let hi_i64 = i64::from(p5) + i64::from(max_dist_35);
        if lo_i64 > hi_i64 {
            continue;
        }
        let lo_idx = tmp3_by_pos.partition_point(|&(p, _)| i64::from(p) < lo_i64);
        let hi_idx = tmp3_by_pos.partition_point(|&(p, _)| i64::from(p) <= hi_i64);
        let Some(win) = tmp3_by_pos.get(lo_idx..hi_idx) else {
            continue;
        };
        if win.is_empty() {
            continue;
        }
        #[cfg(test)]
        REALIGN_LGINS30_WINDOW_ELEMS_SUM.with(|c| c.set(c.get().saturating_add(win.len())));
        let candidates: &[(i32, i32)] = if win.len() <= REALIGN_LGINS30_SORT_WINDOW_MAX {
            win_buf.clear();
            win_buf.extend_from_slice(win);
            win_buf.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
            win_buf.as_slice()
        } else {
            #[cfg(test)]
            REALIGN_LGINS30_DENSE_FALLBACKS.with(|c| c.set(c.get().saturating_add(1)));
            tmp3_sorted
                .get_or_insert_with(|| {
                    let mut v = tmp3_by_pos.clone();
                    v.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
                    v
                })
                .as_slice()
        };
        let mut sc5_used = false;
        for &(p3, cnt3) in candidates {
            if sc5_used {
                break;
            }
            #[cfg(test)]
            REALIGN_LGINS30_CANDIDATE_STEPS.with(|c| c.set(c.get().saturating_add(1)));
            if i64::from(p3) < lo_i64 || i64::from(p3) > hi_i64 {
                continue;
            }
            if soft_clips_3_end.get(&p3).is_none_or(|sc| sc.used) {
                continue;
            }
            let seq5_len = {
                let Some(sc5v) = soft_clips_5_end.get_mut(&p5) else {
                    break;
                };
                let s = crate::variations::util::find_conseq_slice(
                    sc5v,
                    5,
                    &adaptor_forward,
                    &adaptor_reverse,
                    config.compat.sclip_majority_count_first,
                );
                let n = s.len();
                if let Some(dst) = seq5_stack.get_mut(..n) {
                    dst.copy_from_slice(s);
                } else {
                    seq5_heap.clear();
                    seq5_heap.extend_from_slice(s);
                }
                sc5_used = sc5v.used;
                n
            };
            let seq3_len = {
                let Some(sc3v) = soft_clips_3_end.get_mut(&p3) else {
                    continue;
                };
                let s = crate::variations::util::find_conseq_slice(
                    sc3v,
                    3,
                    &adaptor_forward,
                    &adaptor_reverse,
                    config.compat.sclip_majority_count_first,
                );
                if let Some(dst) = seq3_stack.get_mut(..s.len()) {
                    dst.copy_from_slice(s);
                } else {
                    seq3_heap.clear();
                    seq3_heap.extend_from_slice(s);
                }
                s.len()
            };
            if seq5_len <= 10 || seq3_len <= 10 {
                continue;
            }
            let seq5: &[u8] = seq5_stack.get(..seq5_len).unwrap_or(&seq5_heap);
            let seq3: &[u8] = seq3_stack.get(..seq3_len).unwrap_or(&seq3_heap);
            if config.verbose {
                crate::verbose_eprintln!(
                    "  Working lgins30: {} {} 3: {} {} 5: {} {}",
                    p3,
                    p5,
                    String::from_utf8_lossy(seq3),
                    cnt3,
                    String::from_utf8_lossy(&reverse(seq5)),
                    cnt5
                );
            }
            if !((cnt5 as f64) / (cnt3 as f64) >= 0.08 && (cnt5 as f64) / (cnt3 as f64) <= 12.0) {
                continue;
            }
            let (match35, actual_mismatch) =
                find_35_match_inner(seq5, seq3, config.verbose, config.compat.exact_35_overlap);
            let bp5 = match35.matched_5_end as isize;
            let bp3 = match35.matched_3_end as isize;
            let score = match35.max_matched_length;
            if score == 0 {
                continue;
            }
            let smscore = (score / 2) as isize;
            let bp3_plus_sm = bp3.saturating_add(smscore);
            let mut ins = if bp3_plus_sm > 1 {
                substr(seq3, 0, 1_isize.saturating_sub(bp3_plus_sm)).to_vec()
            } else {
                seq3.to_vec()
            };
            let bp5_plus_sm = bp5.saturating_add(smscore);
            if bp5_plus_sm > 0 {
                ins.extend_from_slice(&reverse(substr(seq5, 0, bp5_plus_sm)));
            }
            if config.compat.strict_unspanned_lgins_stitch {
                // Minimum flanking anchor bases (`6 bp`) beyond `ins.len()` within one soft-clip
                // consensus required to treat a stitched insertion as directly clip-spanned.
                const MIN_SPANNED_FLANK_BP: usize = 6;
                // Maximum target-site duplication (TSD) / microhomology breakpoint separation
                // (`p3 - p5`, `15 bp`) permitted for unspanned soft-clip stitching.
                const MAX_UNSPANNED_TSD_BP: i32 = 15;
                // Minimum `find_35_match` overlap score (`18`) when clip-spanned across `|p3 - p5| > 15`.
                const MIN_WIDE_SPANNED_SCORE: i32 = 18;
                // Minimum `find_35_match` overlap score (`20`) for unspanned `0..=15 bp` TSD stitching.
                const MIN_UNSPANNED_TSD_SCORE: i32 = 20;
                // Overlap score threshold (`40`) above which 1-2 sequencing mismatches in a long TSD are tolerated.
                const LONG_TSD_MISMATCH_RESCUE_SCORE: i32 = 40;

                let min_spanned_clip = ins.len().saturating_add(MIN_SPANNED_FLANK_BP);
                let spanned_by_clip =
                    seq3.len() >= min_spanned_clip || seq5.len() >= min_spanned_clip;
                let p3_minus_p5 = p3.saturating_sub(p5);
                let keep = if p3_minus_p5.saturating_abs() > MAX_UNSPANNED_TSD_BP {
                    spanned_by_clip && score >= MIN_WIDE_SPANNED_SCORE
                } else {
                    spanned_by_clip
                        || ((0..=MAX_UNSPANNED_TSD_BP).contains(&p3_minus_p5)
                            && score >= MIN_UNSPANNED_TSD_SCORE
                            && !(p3_minus_p5 > 0
                                && actual_mismatch != 0
                                && score < LONG_TSD_MISMATCH_RESCUE_SCORE))
                };
                if !keep {
                    continue;
                }
            }
            if crate::variations::util::is_low_complex_seq(&ins) {
                if config.verbose {
                    crate::verbose_eprintln!(
                        "  Discard low complexity insertion found {}.",
                        String::from_utf8_lossy(&ins)
                    );
                }
                continue;
            }
            let bi;
            let ins_str;
            if config.verbose {
                crate::verbose_eprintln!(
                    "  Found candidate lgins30: {} {} {}",
                    p3,
                    p5,
                    String::from_utf8_lossy(&ins)
                );
            }
            if p5 > p3 {
                if seq3.len() > ins.len() {
                    let sub = substr_from(seq3, ins.len() as isize);
                    let jref = join_ref_int(
                        reference,
                        chr,
                        p5,
                        p5.saturating_add((seq3.len() - ins.len()) as i32)
                            .saturating_add(2),
                    );
                    if !is_match(sub, &jref, 1, 3) {
                        continue;
                    }
                }
                if seq5.len() > ins.len() {
                    let sub = substr_from(seq5, ins.len() as isize);
                    let jref = join_ref_int(
                        reference,
                        chr,
                        p3.saturating_sub((seq5.len() - ins.len()) as i32)
                            .saturating_sub(2),
                        p3.saturating_sub(1),
                    );
                    if !is_match(sub, &jref, -1, 3) {
                        continue;
                    }
                }
                if config.verbose {
                    crate::verbose_eprintln!(
                        "  Found lgins30 complex: {} {} {} {}",
                        p3,
                        p5,
                        ins.len(),
                        String::from_utf8_lossy(&ins)
                    );
                }
                let tmp = join_ref_int(reference, chr, p3, p5.saturating_sub(1));
                // Ports VariationRealigner.java:1478-1486: Java keeps the sign of `p3 - p5`
                // for both the `"^"` key and the negative `substr` index; both coordinates
                // are non-negative so plain subtraction cannot overflow.
                let p3_minus_p5 = p3 - p5;
                if tmp.len() > ins.len() {
                    ins_str = format!("{}^{}", p3_minus_p5, String::from_utf8_lossy(&ins));
                    bi = p3;
                } else if tmp.len() < ins.len() {
                    let part1 = substr(&ins, 0, ins.len() as isize - tmp.len() as isize);
                    let part2 = substr_from(&ins, p3_minus_p5 as isize);
                    ins_str = format!(
                        "+{}&{}",
                        String::from_utf8_lossy(part1),
                        String::from_utf8_lossy(part2)
                    );
                    bi = p3.saturating_sub(1);
                } else {
                    ins_str = format!("-{}^{}", ins.len(), String::from_utf8_lossy(&ins));
                    bi = p3;
                }
            } else {
                if seq3.len() > ins.len() {
                    let sub = substr_from(seq3, ins.len() as isize);
                    let jref = join_ref_int(
                        reference,
                        chr,
                        p5,
                        p5.saturating_add((seq3.len() - ins.len()) as i32)
                            .saturating_add(2),
                    );
                    if !is_match(sub, &jref, 1, 3) {
                        continue;
                    }
                }
                if seq5.len() > ins.len() {
                    let sub = substr_from(seq5, ins.len() as isize);
                    let jref = join_ref_int(
                        reference,
                        chr,
                        p3.saturating_sub((seq5.len() - ins.len()) as i32)
                            .saturating_sub(2),
                        p3.saturating_sub(1),
                    );
                    if !is_match(sub, &jref, -1, 3) {
                        continue;
                    }
                }
                let mut tmp = Vec::new();
                let p3_minus_p5 = p3.saturating_sub(p5);
                if ins.len() <= p3_minus_p5.max(0) as usize {
                    let span = p3_minus_p5.saturating_add(ins.len() as i32);
                    let mut rpt = 2;
                    let mut tnr = 3;
                    while ((span as f64 / tnr as f64) / ins.len() as f64) > 1.0 {
                        if span % tnr == 0 {
                            rpt += 1;
                        }
                        tnr += 1;
                    }
                    let limit = p5 as f64 + span as f64 / rpt as f64 - ins.len() as f64;
                    tmp.extend_from_slice(&join_ref_double(reference, chr, p5, limit));
                    ins_str = format!(
                        "+{}{}",
                        String::from_utf8_lossy(&tmp),
                        String::from_utf8_lossy(&ins)
                    );
                } else {
                    tmp.extend_from_slice(&join_ref_int(reference, chr, p5, p3.saturating_sub(1)));
                    if (ins.len() - tmp.len()) % 2 == 0 {
                        let tex = (ins.len() - tmp.len()) / 2;
                        let part1 = substr(&ins, 0, tex as isize);
                        let part2 = substr_from(&ins, tex as isize);
                        let mut check_concat = tmp.clone();
                        check_concat.extend_from_slice(part1);
                        if check_concat == part2 {
                            ins_str = format!("+{}", String::from_utf8_lossy(part2));
                        } else {
                            ins_str = format!(
                                "+{}{}",
                                String::from_utf8_lossy(&tmp),
                                String::from_utf8_lossy(&ins)
                            );
                        }
                    } else {
                        ins_str = format!(
                            "+{}{}",
                            String::from_utf8_lossy(&tmp),
                            String::from_utf8_lossy(&ins)
                        );
                    }
                }
                if config.verbose {
                    crate::verbose_eprintln!(
                        "Found lgins30: {} {} {} {} + {}",
                        p3,
                        p5,
                        ins.len(),
                        String::from_utf8_lossy(&tmp),
                        ins_str
                    );
                }
                bi = p5.saturating_sub(1);
            }

            if let Some(max_bp) = max_net_indel_bp {
                if lgins30_net_delta(&ins_str).is_none_or(|delta| delta > max_bp) {
                    continue;
                }
            }

            if let Some(sc3v) = soft_clips_3_end.get_mut(&p3) {
                sc3v.used = true;
            }
            if let Some(sc5v) = soft_clips_5_end.get_mut(&p5) {
                sc5v.used = true;
            }
            let is_ins = ins_str.starts_with('+');
            let is_del = ins_str.starts_with('-');

            let vref = if is_ins {
                get_variation(insertion_variants, bi, &ins_str)
            } else {
                get_variation(non_insertion_variants, bi, &ins_str)
            };
            if (p3 >= region_start_i32 && p3 <= region_end_i32.saturating_add(max_read_length))
                || (p5 >= region_start_i32.saturating_sub(max_read_length) && p5 <= region_end_i32)
            {
                vref.tile_planted = true;
            }
            vref.pstd = true;
            vref.qstd = true;
            inc_cnt(ref_coverage, bi, cnt5);

            if config.verbose {
                crate::verbose_eprintln!(" lgins30 Found: '{}' {} {} {}", ins_str, bi, bp3, bp5);
            }

            let sc3v_var = soft_clips_3_end
                .get(&p3)
                .map_or(Variation::new(), |sc| sc.variation.clone());
            let sc5v_var = soft_clips_5_end
                .get(&p5)
                .map_or(Variation::new(), |sc| sc.variation.clone());

            if is_ins {
                let ref_base = reference.get_base(chr, bi as u32);
                let mvref_mut = get_variation_maybe_mut(non_insertion_variants, bi, ref_base);
                // Mutate mvref in adj_cnt for sc3v:
                let vref = get_variation(insertion_variants, bi, &ins_str);
                crate::variations::util::adj_cnt(vref, &sc3v_var, mvref_mut);

                // Mutate for sc5v:
                let vref = get_variation(insertion_variants, bi, &ins_str);
                crate::variations::util::adj_cnt(vref, &sc5v_var, None);

                let has_bams = bams.is_some_and(|b| !b.is_empty());
                let mvref_cnt =
                    get_variation_maybe(non_insertion_variants, bi, ref_base).map_or(0, |m| m.cnt);
                let bams_slice = match bams {
                    Some(b) => b,
                    None => &[],
                };
                let vref = get_variation(insertion_variants, bi, &ins_str);
                let p3_minus_p5 = p3.saturating_sub(p5);
                if has_bams
                    && p3_minus_p5 >= 5
                    && p3_minus_p5 < max_read_length.saturating_sub(10)
                    && mvref_cnt != 0
                    && no_passing_reads(chr, p5, p3, bams_slice, config)
                    && vref.cnt > mvref_cnt.saturating_mul(2)
                {
                    let mvref_mut = get_variation_maybe_mut(non_insertion_variants, bi, ref_base);
                    if let Some(m_mut) = mvref_mut {
                        let m_clone = m_mut.clone();
                        let vref = get_variation(insertion_variants, bi, &ins_str);
                        crate::variations::util::adj_cnt(vref, &m_clone, Some(m_mut));
                    }
                }

                let vref = get_variation(insertion_variants, bi, &ins_str);
                let mut tins = BTreeMap::new();
                let mut map = rustc_hash::FxHashMap::default();
                map.insert(ins_str.clone(), vref.cnt);
                tins.insert(bi, map);
                realignins(
                    bams,
                    &tins,
                    reference,
                    chr,
                    chr_len,
                    config,
                    insertion_variants,
                    non_insertion_variants,
                    ref_coverage,
                    soft_clips_5_end,
                    soft_clips_3_end,
                    max_read_length,
                );
            } else if is_del {
                let ref_base = reference.get_base(chr, bi as u32);

                let vref = get_variation(non_insertion_variants, bi, &ins_str);
                crate::variations::util::adj_cnt(vref, &sc3v_var, None);

                let vref = get_variation(non_insertion_variants, bi, &ins_str);
                crate::variations::util::adj_cnt(vref, &sc5v_var, None);

                if let Some(mvref) = get_variation_maybe_mut(non_insertion_variants, bi, ref_base) {
                    crate::variations::util::sub_variation_from_ref(mvref, &sc3v_var, true);
                }

                let vref = get_variation(non_insertion_variants, bi, &ins_str);
                let mut tdel = BTreeMap::new();
                let mut map = rustc_hash::FxHashMap::default();
                map.insert(ins_str.clone(), vref.cnt);
                tdel.insert(bi, map);
                realigndel(
                    None,
                    &tdel,
                    reference,
                    chr,
                    chr_len,
                    config,
                    non_insertion_variants,
                    ref_coverage,
                    soft_clips_5_end,
                    soft_clips_3_end,
                    max_read_length,
                );
            } else {
                let vref = get_variation(non_insertion_variants, bi, &ins_str);
                crate::variations::util::adj_cnt(vref, &sc3v_var, None);
                let vref = get_variation(non_insertion_variants, bi, &ins_str);
                crate::variations::util::adj_cnt(vref, &sc5v_var, None);
            }
            break;
        }
    }
    if config.verbose {
        crate::verbose_eprintln!("Done: lgins30\n");
    }
}

/// Ports `VariationRealigner.realignlgins`.
pub fn realignlgins(
    bams: Option<&[String]>,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    region: &crate::regions::Region,
    config: &crate::config::Config,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    max_read_length: i32,
    svfdup: &mut Vec<Sclip>,
    svrdup: &mut Vec<Sclip>,
    splice: &mut rustc_hash::FxHashSet<String>,
) {
    realignlgins_with_split_origin(
        bams,
        reference,
        chr,
        chr_len,
        region,
        config,
        non_insertion_variants,
        insertion_variants,
        ref_coverage,
        soft_clips_5_end,
        soft_clips_3_end,
        max_read_length,
        svfdup,
        svrdup,
        splice,
        None,
        None,
        &mut Vec::new(),
    );
}

#[expect(
    clippy::too_many_arguments,
    reason = "ports VariationRealigner.realignlgins parameters plus split-tile parent bounds"
)]
fn realignlgins_with_split_origin(
    bams: Option<&[String]>,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    region: &crate::regions::Region,
    config: &crate::config::Config,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    max_read_length: i32,
    svfdup: &mut Vec<Sclip>,
    svrdup: &mut Vec<Sclip>,
    splice: &mut rustc_hash::FxHashSet<String>,
    split_parent_start: Option<crate::types::Pos1>,
    split_parent_end: Option<crate::types::Pos1>,
    piled_split_overhang_spans: &mut Vec<(i32, i32)>,
) {
    let max_read_length = config.effective_realign_window(max_read_length);
    let (adaptor_forward, adaptor_reverse) = fill_adaptor_sets(&config.adaptor);
    let (conseq_dir5, conseq_dir3) = if config.compat.adaptor_all_consensus_dirs {
        (5, 3)
    } else {
        (0, 0)
    };
    let min_reads = i32::try_from(config.min_reads).unwrap_or(i32::MAX);
    let raw_sv_min_len = i32::try_from(config.sv_min_len).unwrap_or(i32::MAX);
    let sv_min_len = if config.compat.sv_respect_min_len {
        raw_sv_min_len.min(crate::sv::MAX_EXPLICIT_SV_SEQ_BP)
    } else {
        raw_sv_min_len
    };
    let extension = 5000;
    let region_start_i32 = i32::try_from(region.start.0).unwrap_or(i32::MAX);
    let region_end_i32 = i32::try_from(region.end.0).unwrap_or(i32::MAX);
    let min_clip_pos = region_start_i32.saturating_sub(extension);
    let max_clip_pos = region_end_i32.saturating_add(extension);

    let mut tmp = Vec::new();
    for (&p, sc5v) in btree_range_inclusive(soft_clips_5_end, min_clip_pos, max_clip_pos) {
        tmp.push((p, sc5v.variation.cnt));
    }
    tmp.sort_by(|a, b| {
        let cmp_cnt = b.1.cmp(&a.1);
        if cmp_cnt != std::cmp::Ordering::Equal {
            cmp_cnt
        } else {
            a.0.cmp(&b.0)
        }
    });

    for (p, cnt) in tmp {
        if cnt < min_reads {
            break;
        }
        if soft_clips_5_end.get(&p).is_none_or(|sc| sc.used) {
            continue;
        }
        let seq = {
            let sc5v = match soft_clips_5_end.get_mut(&p) {
                Some(sc) => sc,
                None => continue,
            };
            crate::variations::util::find_conseq_sets(
                sc5v,
                conseq_dir5,
                &adaptor_forward,
                &adaptor_reverse,
                config.compat.sclip_majority_count_first,
            )
        };
        if seq.is_empty() {
            continue;
        }
        if config.verbose {
            crate::verbose_eprintln!(
                "  Working lgins: 5: {} {} cnt: {}",
                p,
                String::from_utf8_lossy(&seq),
                cnt
            );
        }
        if seq.len() < 12 {
            continue;
        }

        let tpl = find_bi(&seq, p, reference, -1, chr, chr_len);
        let mut bi = tpl.base_insert;
        let mut ins = tpl.insertion_sequence.into_bytes();
        let mut is_symbolic_dup = false;

        if bi == 0 {
            if crate::variations::util::is_low_complex_seq(&seq) {
                continue;
            }
            let match_res =
                crate::sv::find_match(&seq, reference, p, -1, 17, 1, chr, config.verbose);
            bi = match_res.base_position;
            let extra = match_res.matched_sequence;
            let bi_minus_p = i64::from(bi) - i64::from(p);
            if !(bi != 0 && bi_minus_p > 15 && bi_minus_p < 150000) {
                continue;
            }

            let out_of_region_win = if bi > region_end_i32 {
                let mut tts = bi.saturating_sub(max_read_length);
                let tte = bi.saturating_add(max_read_length);
                if tts <= region_end_i32 {
                    tts = region_end_i32.saturating_add(1);
                }
                if let Err(e) = ensure_reference_loaded(
                    reference,
                    chr,
                    tts,
                    tte,
                    max_read_length,
                    chr_len,
                    config,
                ) {
                    log::warn!("ensure_reference_loaded failed: {:?}", e);
                }
                Some((tts, tte))
            } else {
                None
            };

            if config.compat.complex_indel_and_lgins_concordance
                && !lgins_bi0_template_concordant(&seq, &extra, bi, -1, reference, chr)
            {
                continue;
            }

            if let Some((tts, tte)) = out_of_region_win {
                partial_pipeline_split_aware(
                    (split_parent_start, split_parent_end),
                    piled_split_overhang_spans,
                    bams,
                    chr,
                    tts,
                    tte,
                    reference,
                    config,
                    region,
                    non_insertion_variants,
                    insertion_variants,
                    ref_coverage,
                    soft_clips_5_end,
                    soft_clips_3_end,
                    splice,
                    max_read_length,
                );
            }

            const SVFLANK: i32 = 50;
            let make_symbolic_dup5 = if config.compat.sv_respect_min_len {
                let dup_span = bi.saturating_sub(p).saturating_add(1);
                let total_dup_len =
                    dup_span.saturating_add(extra.len().min(i32::MAX as usize) as i32);
                if total_dup_len >= sv_min_len {
                    true
                } else {
                    if let Err(e) =
                        ensure_reference_loaded(reference, chr, p, bi, 0, chr_len, config)
                    {
                        log::warn!("ensure_reference_loaded failed: {:?}", e);
                    }
                    !crate::reference::is_loaded(chr, p.max(1) as u32, bi.max(1) as u32, reference)
                }
            } else {
                bi.saturating_sub(p) > sv_min_len.saturating_add(2 * SVFLANK)
            };
            if make_symbolic_dup5 {
                let (f5_end, f3_start) = if config.compat.sv_respect_min_len {
                    (
                        p.saturating_add(SVFLANK - 1).min(bi),
                        bi.saturating_sub(SVFLANK - 1).max(p),
                    )
                } else {
                    (
                        p.saturating_add(SVFLANK - 1),
                        bi.saturating_sub(SVFLANK - 1),
                    )
                };
                let mut tmp_ins = join_ref_int(reference, chr, p, f5_end);
                let dup_str = format!(
                    "<dup{}>",
                    bi.saturating_sub(p).saturating_sub(2 * SVFLANK - 1)
                );
                tmp_ins.extend_from_slice(dup_str.as_bytes());
                let jref = join_ref_for_5_lgins(reference, chr, f3_start, bi, &seq, &extra);
                tmp_ins.extend_from_slice(&jref);
                ins = tmp_ins;
                is_symbolic_dup = true;
            } else {
                ins = join_ref_for_5_lgins(reference, chr, p, bi, &seq, &extra);
            }
            ins.extend_from_slice(&extra);

            let mut sv_lists = [&mut *svfdup, &mut *svrdup];
            let (clusters, pairs) =
                crate::sv::mark_dup_sv(p, bi, &mut sv_lists, max_read_length, config.verbose);

            //BAM-less in-memory `<dupN>` fixtures (`bams.is_none()`) cannot run `partial_pipeline`
            // at `bi` to gather mate-locus soft-clips or discordant pairs; production runs
            // (`lib.rs:1424`) always pass `Some(bam_paths)`.
            if config.compat.complex_indel_and_lgins_concordance
                && !(is_symbolic_dup && bams.is_none())
                && pairs == 0
                && clusters == 0
                && !config.amplicon_single_primer
            {
                let tol = (extra.len().min(10_000) as i32).saturating_add(LGINS_OPP_CLIP_PAD_BP);
                let has_opp_clip = btree_range_inclusive(
                    soft_clips_3_end,
                    bi.saturating_sub(tol),
                    bi.saturating_add(tol),
                )
                .any(|(_, sc)| sc.variation.cnt > 0);
                if !has_opp_clip {
                    continue;
                }
            }

            let sc5v_vars_count = soft_clips_5_end.get(&p).map_or(0, |sc| sc.variation.cnt);
            let cov_bi = ref_coverage.get(&bi).copied();
            let p_minus_1 = p.saturating_sub(1);
            let cov_p_minus_1 = ref_coverage.get(&p_minus_1).copied();

            if cov_p_minus_1.is_none()
                || cov_p_minus_1.is_some_and(|cp| cov_bi.is_some_and(|cb| cp < cb))
            {
                if let Some(c_bi) = cov_bi {
                    ref_coverage.insert(p_minus_1, c_bi);
                } else {
                    ref_coverage.insert(p_minus_1, sc5v_vars_count);
                }
            } else {
                if sc5v_vars_count > cov_p_minus_1.unwrap_or(0) {
                    inc_cnt(ref_coverage, p_minus_1, sc5v_vars_count);
                }
            }

            bi = p_minus_1;
            let sv = crate::variations::VariationMap::get_sv(non_insertion_variants, bi);
            sv.r#type = "DUP".to_string();
            sv.pairs = sv.pairs.saturating_add(pairs);
            sv.splits = sv.splits.saturating_add(cnt);
            sv.clusters = sv.clusters.saturating_add(clusters);
        }

        let plus_ins = format!("+{}", String::from_utf8_lossy(&ins));
        if config.verbose {
            crate::verbose_eprintln!(
                "  Found candidate lgins from 5: {} {} {} {}",
                bi,
                plus_ins,
                p,
                String::from_utf8_lossy(&seq)
            );
        }
        let native_5_clip =
            p >= region_start_i32.saturating_sub(max_read_length) && p <= region_end_i32;
        let iref = get_variation(insertion_variants, bi, &plus_ins);
        if native_5_clip {
            iref.tile_planted = true;
        }
        iref.pstd = true;
        iref.qstd = true;
        if is_symbolic_dup && config.compat.canonical_sv_vcf_anchoring {
            // `clintval/vartovcf#192`: `realignlgins` 5' symbolic `<dupN>` is already anchored
            // at `bi = p - 1`; mark `pre_anchored_dup` so `ToVarsBuilder` does not shift twice.
            iref.pre_anchored_dup = true;
        }

        let sc5v_var = soft_clips_5_end
            .get(&p)
            .map_or(Variation::new(), |sc| sc.variation.clone());
        let iref = get_variation(insertion_variants, bi, &plus_ins);
        crate::variations::util::adj_cnt(iref, &sc5v_var, None);

        let mut rpflag = true;
        for (i, &ch) in ins.iter().enumerate() {
            let ref_ch = i32::try_from(i)
                .ok()
                .and_then(|ii| bi.checked_add(1).and_then(|p| p.checked_add(ii)))
                .and_then(|p| u32::try_from(p).ok())
                .and_then(|pos| reference.get_base(chr, pos));
            if ref_ch != Some(ch) {
                rpflag = false;
                break;
            }
        }

        if non_insertion_variants
            .get(&bi)
            .is_some_and(|entry| entry.sv.is_none())
        {
            inc_cnt(ref_coverage, bi, sc5v_var.cnt);
        }

        let mut len = ins.len() as i32;
        if ins.contains(&b'&') {
            len -= 1;
        }
        let seq_len = soft_clips_5_end
            .get(&p)
            .map_or(0, |sc| sc.seq.keys().max().copied().unwrap_or(0))
            .saturating_add(1);

        let entries_to_process: Vec<(i32, u8, Variation)> = {
            let sc5v = soft_clips_5_end.get(&p);
            sc5v.map_or_else(Vec::new, |sc5v| {
                let mut res = Vec::new();
                for ii in len.saturating_add(1)..seq_len {
                    let Some(pii) = bi.checked_sub(ii.saturating_sub(len)) else {
                        break;
                    };
                    if let Some(map) = sc5v.seq.get(&ii) {
                        for (&tnt, tv) in map {
                            res.push((pii, tnt, tv.clone()));
                        }
                    }
                }
                res
            })
        };
        for (pii, tnt, tv) in entries_to_process {
            let mut ch_buf = [0u8; 4];
            let tnt_str: &str = (tnt as char).encode_utf8(&mut ch_buf);
            let tvr = get_variation(non_insertion_variants, pii, tnt_str);
            crate::variations::util::adj_cnt(tvr, &tv, None);
            tvr.pstd = true;
            tvr.qstd = true;
            inc_cnt(ref_coverage, pii, tv.cnt);
        }

        if let Some(sc5v) = soft_clips_5_end.get_mut(&p) {
            sc5v.used = bi.saturating_add(len) != 0;
        }

        let tins_vars_cnt = {
            let iref = get_variation(insertion_variants, bi, &plus_ins);
            iref.cnt
        };
        let mut tins = BTreeMap::new();
        let mut map = rustc_hash::FxHashMap::default();
        map.insert(plus_ins.clone(), tins_vars_cnt);
        tins.insert(bi, map);

        let newins = realignins(
            bams,
            &tins,
            reference,
            chr,
            chr_len,
            config,
            insertion_variants,
            non_insertion_variants,
            ref_coverage,
            soft_clips_5_end,
            soft_clips_3_end,
            max_read_length,
        );
        let newins = if newins.is_empty() { plus_ins } else { newins };

        if let Some(entry) = non_insertion_variants.get_mut(&bi) {
            if entry.sv.is_some() {
                let kref = get_variation(insertion_variants, bi, &newins);
                let diff = kref.cnt.saturating_sub(tins_vars_cnt);
                if let Some(sv) = entry.sv.as_mut() {
                    sv.splits = sv.splits.saturating_add(diff);
                }
            }
        }

        let ref_base = reference.get_base(chr, bi as u32);
        let mref_cloned = get_variation_maybe(non_insertion_variants, bi, ref_base).cloned();
        let has_bams = bams.is_some_and(|b| !b.is_empty());
        let bams_slice = match bams {
            Some(b) => b,
            None => &[],
        };
        if let Some(mref) = mref_cloned {
            if rpflag
                && has_bams
                && ins.len() >= 5
                && (ins.len() as i32) < max_read_length.saturating_sub(10)
                && mref.cnt != 0
                && no_passing_reads(
                    chr,
                    bi,
                    bi.saturating_add(ins.len() as i32),
                    bams_slice,
                    config,
                )
            {
                let m_cnt = mref.cnt;
                let kref = get_variation(insertion_variants, bi, &newins);
                if kref.cnt > m_cnt.saturating_mul(2) {
                    let mref_mut = get_variation_maybe_mut(non_insertion_variants, bi, ref_base);
                    if let Some(m_mut) = mref_mut {
                        let m_clone = m_mut.clone();
                        let kref = get_variation(insertion_variants, bi, &newins);
                        crate::variations::util::adj_cnt(kref, &m_clone, Some(m_mut));
                    }
                }
            }
        }
    }

    let mut tmp3 = Vec::new();
    for (&p, sc3v) in btree_range_inclusive(soft_clips_3_end, min_clip_pos, max_clip_pos) {
        tmp3.push((p, sc3v.variation.cnt));
    }
    tmp3.sort_by(|a, b| {
        let cmp_cnt = b.1.cmp(&a.1);
        if cmp_cnt != std::cmp::Ordering::Equal {
            cmp_cnt
        } else {
            a.0.cmp(&b.0)
        }
    });

    for (p, cnt) in tmp3 {
        if cnt < min_reads {
            break;
        }
        if soft_clips_3_end.get(&p).is_none_or(|sc| sc.used) {
            continue;
        }
        let seq = {
            let sc3v = match soft_clips_3_end.get_mut(&p) {
                Some(sc) => sc,
                None => continue,
            };
            crate::variations::util::find_conseq_sets(
                sc3v,
                conseq_dir3,
                &adaptor_forward,
                &adaptor_reverse,
                config.compat.sclip_majority_count_first,
            )
        };
        if seq.is_empty() {
            continue;
        }
        if config.verbose {
            crate::verbose_eprintln!(
                "  Working lgins 3: {} {} cnt: {}",
                p,
                String::from_utf8_lossy(&seq),
                cnt
            );
        }
        if seq.len() < 12 {
            continue;
        }

        let tpl = find_bi(&seq, p, reference, 1, chr, chr_len);
        let mut bi = tpl.base_insert;
        let mut ins = tpl.insertion_sequence.into_bytes();

        let orig_p = p;
        let mut p = p;
        let mut is_symbolic_dup = false;

        if bi == 0 {
            if crate::variations::util::is_low_complex_seq(&seq) {
                continue;
            }
            let match_res =
                crate::sv::find_match(&seq, reference, p, 1, 17, 1, chr, config.verbose);
            bi = match_res.base_position;
            let extra = match_res.matched_sequence;
            let p_minus_bi = i64::from(p) - i64::from(bi);
            if !(bi != 0 && p_minus_bi > 15 && p_minus_bi < 150000) {
                continue;
            }

            let out_of_region_win = if bi < region_start_i32 {
                let tts = bi.saturating_sub(max_read_length);
                let mut tte = bi.saturating_add(max_read_length);
                if tte >= region_start_i32 {
                    tte = region_start_i32.saturating_sub(1);
                }
                if let Err(e) = ensure_reference_loaded(
                    reference,
                    chr,
                    tts,
                    tte,
                    max_read_length,
                    chr_len,
                    config,
                ) {
                    log::warn!("ensure_reference_loaded failed: {:?}", e);
                }
                Some((tts, tte))
            } else {
                None
            };

            let orig_bi = bi;
            if config.compat.complex_indel_and_lgins_concordance
                && !lgins_bi0_template_concordant(&seq, &extra, orig_bi, 1, reference, chr)
            {
                continue;
            }

            if let Some((tts, tte)) = out_of_region_win {
                partial_pipeline_split_aware(
                    (split_parent_start, split_parent_end),
                    piled_split_overhang_spans,
                    bams,
                    chr,
                    tts,
                    tte,
                    reference,
                    config,
                    region,
                    non_insertion_variants,
                    insertion_variants,
                    ref_coverage,
                    soft_clips_5_end,
                    soft_clips_3_end,
                    splice,
                    max_read_length,
                );
            }

            let mut shift5: i32 = 0;
            loop {
                let ref_p_minus_1 = p
                    .checked_sub(1)
                    .and_then(|pos| u32::try_from(pos).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                let ref_bi_minus_1 = bi
                    .checked_sub(1)
                    .and_then(|pos| u32::try_from(pos).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                if ref_p_minus_1.is_some()
                    && ref_bi_minus_1.is_some()
                    && ref_p_minus_1 == ref_bi_minus_1
                {
                    let (Some(next_p), Some(next_bi)) = (p.checked_sub(1), bi.checked_sub(1))
                    else {
                        break;
                    };
                    p = next_p;
                    bi = next_bi;
                    shift5 = shift5.saturating_add(1);
                } else {
                    break;
                }
            }

            const SVFLANK: i32 = 50;
            let make_symbolic_dup3 = if config.compat.sv_respect_min_len {
                let dup_span = p.saturating_sub(bi);
                let total_dup_len =
                    dup_span.saturating_add(extra.len().min(i32::MAX as usize) as i32);
                if total_dup_len >= sv_min_len {
                    true
                } else {
                    let hi = p.saturating_sub(1);
                    if let Err(e) =
                        ensure_reference_loaded(reference, chr, bi, hi, 0, chr_len, config)
                    {
                        log::warn!("ensure_reference_loaded failed: {:?}", e);
                    }
                    !crate::reference::is_loaded(chr, bi.max(1) as u32, hi.max(1) as u32, reference)
                }
            } else {
                p.saturating_sub(bi) > sv_min_len.saturating_add(2 * SVFLANK)
            };
            if make_symbolic_dup3 {
                let p_prev = p.saturating_sub(1);
                let (f5_end, f3_start) = if config.compat.sv_respect_min_len {
                    (
                        bi.saturating_add(SVFLANK - 1).min(p_prev),
                        p.saturating_sub(SVFLANK).max(bi),
                    )
                } else {
                    (bi.saturating_add(SVFLANK - 1), p.saturating_sub(SVFLANK))
                };
                ins = join_ref_for_3_lgins(reference, chr, bi, f5_end, shift5, &seq, &extra);
                let dup_str = format!("<dup{}>", p.saturating_sub(bi).saturating_sub(2 * SVFLANK));
                ins.extend_from_slice(dup_str.as_bytes());
                let jref = join_ref_int(reference, chr, f3_start, p_prev);
                ins.extend_from_slice(&jref);
                is_symbolic_dup = true;
            } else {
                ins = join_ref_for_3_lgins(
                    reference,
                    chr,
                    bi,
                    p.saturating_sub(1),
                    shift5,
                    &seq,
                    &extra,
                );
            }
            ins.extend_from_slice(&extra);

            let mut sv_lists = [&mut *svfdup, &mut *svrdup];
            let (clusters, pairs) = crate::sv::mark_dup_sv(
                bi,
                p.saturating_sub(1),
                &mut sv_lists,
                max_read_length,
                config.verbose,
            );
            //BAM-less in-memory `<dupN>` fixtures (`bams.is_none()`) cannot run `partial_pipeline`
            // at `bi` to gather mate-locus soft-clips or discordant pairs; production runs
            // (`lib.rs:1424`) always pass `Some(bam_paths)`.
            if config.compat.complex_indel_and_lgins_concordance
                && !(is_symbolic_dup && bams.is_none())
                && pairs == 0
                && clusters == 0
                && !config.amplicon_single_primer
            {
                let tol = (extra.len().min(10_000) as i32)
                    .saturating_add(shift5)
                    .saturating_add(LGINS_OPP_CLIP_PAD_BP);
                let has_opp_clip = btree_range_inclusive(
                    soft_clips_5_end,
                    bi.saturating_sub(tol),
                    bi.saturating_add(tol),
                )
                .any(|(_, sc)| sc.variation.cnt > 0);
                if !has_opp_clip {
                    continue;
                }
            }
            bi = bi.saturating_sub(1);

            let sv = crate::variations::VariationMap::get_sv(non_insertion_variants, bi);
            sv.r#type = "DUP".to_string();
            sv.pairs = sv.pairs.saturating_add(pairs);
            sv.splits = sv.splits.saturating_add(cnt);
            sv.clusters = sv.clusters.saturating_add(clusters);

            let sc3v_vars_count = soft_clips_3_end
                .get(&orig_p)
                .map_or(0, |sc| sc.variation.cnt);
            let cov_p = ref_coverage.get(&p).copied();
            let cov_bi = ref_coverage.get(&bi).copied();
            if cov_bi.is_none() || cov_bi.is_some_and(|cb| cov_p.is_some_and(|cp| cb < cp)) {
                if let Some(c_p) = cov_p {
                    ref_coverage.insert(bi, c_p);
                } else {
                    ref_coverage.insert(bi, sc3v_vars_count);
                }
            } else {
                if sc3v_vars_count > cov_bi.unwrap_or(0) {
                    inc_cnt(ref_coverage, bi, sc3v_vars_count);
                }
            }
        }

        let plus_ins = format!("+{}", String::from_utf8_lossy(&ins));
        if config.verbose {
            crate::verbose_eprintln!(
                "  Found candidate lgins from 3: {} {} {} {}",
                bi,
                plus_ins,
                p,
                String::from_utf8_lossy(&seq)
            );
        }
        let native_3_clip =
            orig_p >= region_start_i32 && orig_p <= region_end_i32.saturating_add(max_read_length);
        let iref = get_variation(insertion_variants, bi, &plus_ins);
        if native_3_clip {
            iref.tile_planted = true;
        }
        iref.pstd = true;
        iref.qstd = true;
        if is_symbolic_dup && config.compat.canonical_sv_vcf_anchoring {
            // `clintval/vartovcf#192`: `realignlgins` 3' symbolic `<dupN>` is already anchored
            // at `bi = bi - 1`; mark `pre_anchored_dup` so `ToVarsBuilder` does not shift twice.
            iref.pre_anchored_dup = true;
        }

        let ref_base = reference.get_base(chr, bi as u32);
        let mut lref_mut = get_variation_maybe_mut(non_insertion_variants, bi, ref_base);
        let sc3v_mean_pos = soft_clips_3_end
            .get(&orig_p)
            .map_or(0.0, |sc| sc.variation.pmean);
        if p as f64 - bi as f64 > sc3v_mean_pos / (cnt as f64) {
            lref_mut = None;
        }

        let sc3v_var = soft_clips_3_end
            .get(&orig_p)
            .map_or(Variation::new(), |sc| sc.variation.clone());
        let iref = get_variation(insertion_variants, bi, &plus_ins);
        if let Some(ref_mut) = lref_mut {
            crate::variations::util::adj_cnt(iref, &sc3v_var, Some(ref_mut));
        } else {
            crate::variations::util::adj_cnt(iref, &sc3v_var, None);
        }

        let mut rpflag = true;
        for (i, &ch) in ins.iter().enumerate() {
            let ref_ch = i32::try_from(i)
                .ok()
                .and_then(|ii| bi.checked_add(1).and_then(|p| p.checked_add(ii)))
                .and_then(|p| u32::try_from(p).ok())
                .and_then(|pos| reference.get_base(chr, pos));
            if ref_ch != Some(ch) {
                rpflag = false;
                break;
            }
        }

        let mut len = ins.len() as i32;
        if ins.contains(&b'&') {
            len -= 1;
        }
        let len_seq = soft_clips_3_end
            .get(&orig_p)
            .map_or(0, |sc| sc.seq.keys().max().copied().unwrap_or(0))
            .saturating_add(1);

        let entries_to_process: Vec<(i32, u8, Variation)> = {
            let sc3v = soft_clips_3_end.get(&orig_p);
            sc3v.map_or_else(Vec::new, |sc3v| {
                let mut res = Vec::new();
                for ii in len..len_seq {
                    let Some(pii) = p.checked_add(ii.saturating_sub(len)) else {
                        break;
                    };
                    if let Some(map) = sc3v.seq.get(&ii) {
                        for (&tnt, tv) in map {
                            res.push((pii, tnt, tv.clone()));
                        }
                    }
                }
                res
            })
        };
        for (pii, tnt, tv) in entries_to_process {
            let mut ch_buf = [0u8; 4];
            let tnt_str: &str = (tnt as char).encode_utf8(&mut ch_buf);
            let tvr = get_variation(non_insertion_variants, pii, tnt_str);
            crate::variations::util::adj_cnt(tvr, &tv, None);
            tvr.pstd = true;
            tvr.qstd = true;
            inc_cnt(ref_coverage, pii, tv.cnt);
        }

        if let Some(sc3v) = soft_clips_3_end.get_mut(&orig_p) {
            sc3v.used = true;
        }

        let tins_vars_cnt = {
            let iref = get_variation(insertion_variants, bi, &plus_ins);
            iref.cnt
        };
        let mut tins = BTreeMap::new();
        let mut map = rustc_hash::FxHashMap::default();
        map.insert(plus_ins.clone(), tins_vars_cnt);
        tins.insert(bi, map);

        let newins = realignins(
            bams,
            &tins,
            reference,
            chr,
            chr_len,
            config,
            insertion_variants,
            non_insertion_variants,
            ref_coverage,
            soft_clips_5_end,
            soft_clips_3_end,
            max_read_length,
        );
        let newins = if newins.is_empty() { plus_ins } else { newins };

        if let Some(entry) = non_insertion_variants.get_mut(&bi) {
            if entry.sv.is_some() {
                let iref = get_variation(insertion_variants, bi, &newins);
                let diff = iref.cnt.saturating_sub(tins_vars_cnt);
                if let Some(sv) = entry.sv.as_mut() {
                    sv.splits = sv.splits.saturating_add(diff);
                }
            }
        }

        let mref_cloned = get_variation_maybe(non_insertion_variants, bi, ref_base).cloned();
        let has_bams = bams.is_some_and(|b| !b.is_empty());
        let bams_slice = match bams {
            Some(b) => b,
            None => &[],
        };
        if let Some(mref) = mref_cloned {
            if rpflag
                && has_bams
                && ins.len() >= 5
                && (ins.len() as i32) < max_read_length.saturating_sub(10)
                && mref.cnt != 0
                && no_passing_reads(
                    chr,
                    bi,
                    bi.saturating_add(ins.len() as i32),
                    bams_slice,
                    config,
                )
            {
                let iref = get_variation(insertion_variants, bi, &newins);
                let m_cnt = mref.cnt;
                if iref.cnt > m_cnt.saturating_mul(2) {
                    let mref_mut = get_variation_maybe_mut(non_insertion_variants, bi, ref_base);
                    if let Some(m_mut) = mref_mut {
                        let m_clone = m_mut.clone();
                        let iref = get_variation(insertion_variants, bi, &newins);
                        crate::variations::util::adj_cnt(iref, &m_clone, Some(m_mut));
                    }
                }
            }
        }
    }
}

/// Main orchestrator of local realignment.
/// Ports `VariationRealigner.realignIndels`.
pub fn realign_indels(
    bams: Option<&[String]>,
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    region: &crate::regions::Region,
    config: &crate::config::Config,
    var_data: &mut crate::variations::VariationData,
) {
    let use_new_sv_engine = config.sv_mode.is_new_engine() && !config.no_sv;

    if !config.no_sv && !use_new_sv_engine {
        crate::sv::filter_all_sv_structures_with_config(var_data, config);
    }

    if config.verbose {
        crate::verbose_eprintln!("Start local realignment...");
    }

    // 1. realigndel
    realigndel(
        bams,
        &var_data.position_to_deletion_count,
        reference,
        chr,
        chr_len,
        config,
        &mut var_data.non_insertion_variants,
        &mut var_data.ref_coverage,
        &mut var_data.soft_clips_5_end,
        &mut var_data.soft_clips_3_end,
        var_data.max_read_length,
    );

    // 2. realignins
    realignins(
        bams,
        &var_data.position_to_insertion_count,
        reference,
        chr,
        chr_len,
        config,
        &mut var_data.insertion_variants,
        &mut var_data.non_insertion_variants,
        &mut var_data.ref_coverage,
        &mut var_data.soft_clips_5_end,
        &mut var_data.soft_clips_3_end,
        var_data.max_read_length,
    );

    // When the new unified SV engine (`--sv=local|graph|full`) is active, cap
    // `realignlgdel` / `realignlgins30` to `< 30 bp` net indels (leaving `>= 30 bp`
    // and symbolic SVs solely to `sv_local`, while closing the `< 30 bp` complex/indel
    // soft-clip realignment gap such as `chr21:36879121` and `chr7:158276241`).
    let lg_max_net_indel_bp = use_new_sv_engine.then_some(29usize);
    // 3. realignlgdel
    realignlgdel_with_split_origin(
        bams,
        reference,
        chr,
        chr_len,
        region,
        config,
        &mut var_data.non_insertion_variants,
        &mut var_data.insertion_variants,
        &mut var_data.ref_coverage,
        &mut var_data.soft_clips_5_end,
        &mut var_data.soft_clips_3_end,
        var_data.max_read_length,
        &mut var_data.sv_structures.svfdel,
        &mut var_data.sv_structures.svrdel,
        &mut var_data.splice,
        var_data.split_parent_start,
        var_data.split_parent_end,
        &mut var_data.piled_split_overhang_spans,
        lg_max_net_indel_bp,
    );

    // 4. realignlgins30
    realignlgins30_with_max_net_indel(
        bams,
        reference,
        chr,
        chr_len,
        region,
        config,
        &mut var_data.non_insertion_variants,
        &mut var_data.insertion_variants,
        &mut var_data.ref_coverage,
        &mut var_data.soft_clips_5_end,
        &mut var_data.soft_clips_3_end,
        var_data.max_read_length,
        lg_max_net_indel_bp,
    );

    if !use_new_sv_engine {
        // 5. realignlgins
        realignlgins_with_split_origin(
            bams,
            reference,
            chr,
            chr_len,
            region,
            config,
            &mut var_data.non_insertion_variants,
            &mut var_data.insertion_variants,
            &mut var_data.ref_coverage,
            &mut var_data.soft_clips_5_end,
            &mut var_data.soft_clips_3_end,
            var_data.max_read_length,
            &mut var_data.sv_structures.svfdup,
            &mut var_data.sv_structures.svrdup,
            &mut var_data.splice,
            var_data.split_parent_start,
            var_data.split_parent_end,
            &mut var_data.piled_split_overhang_spans,
        );
    }

    if config.verbose {
        crate::verbose_eprintln!("Finished local realignment.");
    }
}

fn substr(seq: &[u8], mut begin: isize, len: isize) -> &[u8] {
    let s_len = isize::try_from(seq.len()).unwrap_or(isize::MAX);
    if begin < 0 {
        begin = s_len.saturating_add(begin);
    }
    if begin < 0 {
        begin = 0;
    }
    if begin >= s_len || len == 0 {
        return b"";
    }
    let Ok(start) = usize::try_from(begin) else {
        return b"";
    };

    if len > 0 {
        let end_isize = begin.saturating_add(len).min(s_len);
        let Ok(end) = usize::try_from(end_isize) else {
            return b"";
        };
        seq.get(start..end).unwrap_or(b"")
    } else {
        let end_isize = s_len.saturating_add(len);
        if end_isize <= begin {
            b""
        } else {
            let Ok(end) = usize::try_from(end_isize) else {
                return b"";
            };
            seq.get(start..end).unwrap_or(b"")
        }
    }
}

fn substr_from(seq: &[u8], idx: isize) -> &[u8] {
    let s_len = isize::try_from(seq.len()).unwrap_or(isize::MAX);
    let start_isize = if idx >= 0 {
        idx.min(s_len)
    } else {
        s_len.saturating_add(idx).max(0)
    };
    let Ok(start) = usize::try_from(start_isize) else {
        return b"";
    };
    seq.get(start..).unwrap_or(b"")
}

fn reverse(seq: &[u8]) -> Vec<u8> {
    let mut v = seq.to_vec();
    v.reverse();
    v
}

fn join_ref_int(reference: &Reference, chr: &str, from: i32, to: i32) -> Vec<u8> {
    crate::util::ref_bases(reference, chr, from, to)
}

fn join_ref_double(reference: &Reference, chr: &str, from: i32, to: f64) -> Vec<u8> {
    // The float bound iterates while (i as f64) < to; that is the inclusive
    // integer range from..=ceil(to)-1 (empty when NaN/negative).
    crate::util::ref_bases(reference, chr, from, (to.ceil() as i32).saturating_sub(1))
}

/// Ports `VariationUtils.java:207-224` (`joinRefFor5Lgins`).
fn join_ref_for_5_lgins(
    reference: &Reference,
    chr: &str,
    from: i32,
    to: i32,
    seq: &[u8],
    extra: &[u8],
) -> Vec<u8> {
    if from > to {
        return Vec::new();
    }
    let keep = seq.get(extra.len()..).unwrap_or(&[]);
    if keep.is_empty() {
        return crate::util::ref_bases(reference, chr, from, to);
    }
    let f = i128::from(from);
    let t = i128::from(to);
    let keep_len = keep.len() as i128;
    let ov_lo = f.max(t - (keep_len - 1));
    let mut sb = if f < ov_lo {
        crate::util::ref_bases(reference, chr, f as i32, (ov_lo - 1) as i32)
    } else {
        Vec::new()
    };
    let ov_count = (t - ov_lo + 1) as usize;
    if let Some(ov_slice) = keep.get(..ov_count) {
        sb.reserve(ov_slice.len());
        sb.extend(ov_slice.iter().rev().copied());
    }
    sb
}

/// Ports `VariationUtils.java:236-255` (`joinRefFor3Lgins`).
fn join_ref_for_3_lgins(
    reference: &Reference,
    chr: &str,
    from: i32,
    to: i32,
    shift5: i32,
    seq: &[u8],
    extra: &[u8],
) -> Vec<u8> {
    if from > to {
        return Vec::new();
    }
    let keep = seq.get(extra.len()..).unwrap_or(&[]);
    if keep.is_empty() {
        return crate::util::ref_bases(reference, chr, from, to);
    }
    let f = i128::from(from);
    let t = i128::from(to);
    let raw_ov_lo = f + i128::from(shift5);
    let raw_ov_hi = raw_ov_lo + (keep.len() as i128) - 1;
    let ov_lo = f.max(raw_ov_lo);
    let ov_hi = t.min(raw_ov_hi);
    if ov_lo > ov_hi {
        return crate::util::ref_bases(reference, chr, from, to);
    }
    let mut sb = if f < ov_lo {
        crate::util::ref_bases(reference, chr, f as i32, (ov_lo - 1) as i32)
    } else {
        Vec::new()
    };
    let idx_start = (ov_lo - raw_ov_lo) as usize;
    let idx_end_excl = (ov_hi - raw_ov_lo + 1) as usize;
    if let Some(ov_slice) = keep.get(idx_start..idx_end_excl) {
        sb.extend_from_slice(ov_slice);
    }
    if ov_hi < t {
        let suffix = crate::util::ref_bases(reference, chr, (ov_hi + 1) as i32, t as i32);
        sb.extend_from_slice(&suffix);
    }
    sb
}

/// Minimum soft-clip template suffix length (`keep = seq[extra.len()..]`) required for
/// `realignlgins` `bi == 0` 17-mer anchor concordance (`Switch 45`).
const LGINS_BI0_MIN_KEEP_BP: usize = 12;
/// Maximum non-`N` mismatches tolerated along `keep` in `lgins_bi0_template_concordant` (`Switch 45`).
const LGINS_BI0_MAX_MM: u32 = 3;
/// Maximum mismatch fraction (`< 15%`) tolerated along `keep` in `lgins_bi0_template_concordant` (`Switch 45`).
const LGINS_BI0_MAX_MM_FRAC: f64 = 0.15;
/// Positional microhomology/wobble pad (`15 bp`) around `bi` when scanning for opposing-strand
/// soft-clips on `pairs == 0 && clusters == 0` `bi == 0` duplication candidates (`Switch 45`).
const LGINS_OPP_CLIP_PAD_BP: i32 = 15;

fn lgins_bi0_template_concordant(
    seq: &[u8],
    extra: &[u8],
    anchor_bi: i32,
    step_dir: i32,
    reference: &Reference,
    chr: &str,
) -> bool {
    let keep = seq.get(extra.len()..).unwrap_or(&[]);
    if keep.len() < LGINS_BI0_MIN_KEEP_BP {
        return false;
    }
    let mut compared: u32 = 0;
    let mut mm: u32 = 0;
    for (k, &sb) in keep.iter().enumerate() {
        let Ok(ki) = i32::try_from(k) else {
            break;
        };
        let Some(rpos) = ki
            .checked_mul(step_dir)
            .and_then(|d| anchor_bi.checked_add(d))
            .and_then(|rp| u32::try_from(rp).ok())
        else {
            break;
        };
        if let Some(rb) = reference.get_base(chr, rpos) {
            if rb != b'N' && rb != b'n' && sb != b'N' && sb != b'n' {
                compared = compared.saturating_add(1);
                if !rb.eq_ignore_ascii_case(&sb) {
                    mm = mm.saturating_add(1);
                }
            }
        }
    }
    compared == 0
        || (mm <= LGINS_BI0_MAX_MM && (mm as f64) < LGINS_BI0_MAX_MM_FRAC * (compared as f64))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Match35 {
    pub matched_5_end: i32,
    pub matched_3_end: i32,
    pub max_matched_length: i32,
}

#[inline]
fn swar_mismatch_count_u64(a: u64, b: u64) -> i32 {
    let diff = a ^ b;
    let nz = (diff | ((diff & 0x7F7F_7F7F_7F7F_7F7F).wrapping_add(0x7F7F_7F7F_7F7F_7F7F)))
        & 0x8080_8080_8080_8080;
    (((nz >> 7).wrapping_mul(0x0101_0101_0101_0101)) >> 56) as i32
}

#[inline]
fn load_u64_le(slice: &[u8], offset: usize) -> u64 {
    let mut buf = [0u8; 8];
    if let Some(src) = slice.get(offset..offset + 8) {
        buf.copy_from_slice(src);
    }
    u64::from_le_bytes(buf)
}

/// Find overlap between 5' and 3' soft-clip consensus sequences, optionally omitting
/// VarDictJava v1.8.3's out-of-bounds `rem5 < rem3` sentinel (`CompatProfile::exact_35_overlap`).
///
/// Ports `VariationRealigner.java:2006-2042` (`#34` `PB-2`).
#[inline]
pub fn find_35_match_compat(
    seq5: &[u8],
    seq3: &[u8],
    verbose: bool,
    exact_35_overlap: bool,
) -> Match35 {
    find_35_match_inner(seq5, seq3, verbose, exact_35_overlap).0
}

fn find_35_match_inner(
    seq5: &[u8],
    seq3: &[u8],
    verbose: bool,
    exact_35_overlap: bool,
) -> (Match35, usize) {
    let long_mismatch = 2;
    let mut max_matched_length = 0;
    let mut b3 = 0;
    let mut b5 = 0;

    let len5 = seq5.len();
    let len3 = seq3.len();

    let min_len5 = if exact_35_overlap { 8 } else { 9 };
    if len5 <= min_len5 || len3 <= 9 {
        return (
            Match35 {
                matched_5_end: 0,
                matched_3_end: 0,
                max_matched_length: 0,
            },
            0,
        );
    }

    /// Maximum stack elements (`512` bytes for `rev3_stack`, `4 KiB` for `rev3_w0_stack`,
    /// covering `len3 <= 512 bp`) before falling back to heap allocation on 2 MiB rayon stacks.
    const MAX_STACK_REV3: usize = 512;

    let mut rev3_stack = [0u8; MAX_STACK_REV3];
    let mut rev3_heap = Vec::new();
    let rev3: &[u8] = if let Some(dst) = rev3_stack.get_mut(..len3) {
        for (slot, &b) in dst.iter_mut().zip(seq3.iter().rev()) {
            *slot = b;
        }
        dst
    } else {
        rev3_heap.extend(seq3.iter().rev().copied());
        &rev3_heap
    };

    // Precompute the first 8-byte word of `rev3` at each starting offset `j - 1`
    // for `j in 1..(len3 - 8)` (`num_j = len3 - 9` words; since `j <= len3 - 9`,
    // `(j - 1) + 8 <= len3 - 2 < len3` is always in bounds).
    let num_j = len3 - 9;
    let mut rev3_w0_stack = [0u64; MAX_STACK_REV3];
    let mut rev3_w0_heap = Vec::new();
    let rev3_w0: &[u64] = if let Some(dst) = rev3_w0_stack.get_mut(..num_j) {
        for (idx, slot) in dst.iter_mut().enumerate() {
            *slot = load_u64_le(rev3, idx);
        }
        dst
    } else {
        rev3_w0_heap.reserve(num_j);
        for idx in 0..num_j {
            rev3_w0_heap.push(load_u64_le(rev3, idx));
        }
        &rev3_w0_heap
    };

    let i_end = if exact_35_overlap { len5 - 8 } else { len5 - 9 };
    for i in 0..i_end {
        let rem5 = len5 - i;
        let w5_0 = load_u64_le(seq5, i);
        let mut cur_j = 0usize;
        while let Some(rel) = rev3_w0.get(cur_j..).and_then(|s| {
            s.iter()
                .position(|&w3_0| swar_mismatch_count_u64(w3_0, w5_0) <= long_mismatch)
        }) {
            let j_idx = cur_j + rel;
            cur_j = j_idx + 1;
            let mm0 = swar_mismatch_count_u64(rev3_w0.get(j_idx).copied().unwrap_or(0), w5_0);

            let j = j_idx + 1;
            let rem3 = len3 - j + 1;
            let valid_len = rem3.min(rem5);
            if exact_35_overlap {
                if (mm0 == 2 && valid_len < 21) || (mm0 == 1 && valid_len < 11) {
                    continue;
                }
            } else if (mm0 == 2 && ((rem5 < rem3 && rem5 < 31) || (rem5 >= rem3 && rem3 < 21)))
                || (mm0 == 1 && rem5 < rem3 && rem5 < 20)
            {
                continue;
            }
            let s3 = rev3.get(j_idx..(j_idx + valid_len)).unwrap_or(&[]);
            let s5 = seq5.get(i..(i + valid_len)).unwrap_or(&[]);
            let mut number_of_mismatch = mm0;
            let mut total_length = 8usize;

            while total_length + 8 <= valid_len {
                let w3 = load_u64_le(s3, total_length);
                let w5 = load_u64_le(s5, total_length);
                let chunk_mm = swar_mismatch_count_u64(w3, w5);
                if number_of_mismatch + chunk_mm <= long_mismatch {
                    number_of_mismatch += chunk_mm;
                    total_length += 8;
                } else {
                    break;
                }
            }

            if let (Some(rem_s3), Some(rem_s5)) = (s3.get(total_length..), s5.get(total_length..)) {
                for (&b3_ch, &b5_ch) in rem_s3.iter().zip(rem_s5.iter()) {
                    if b3_ch != b5_ch {
                        number_of_mismatch += 1;
                        if number_of_mismatch > long_mismatch {
                            break;
                        }
                    }
                    total_length += 1;
                }
            }
            let actual_mismatch = usize::try_from(number_of_mismatch).unwrap_or(0);
            if !exact_35_overlap && number_of_mismatch <= long_mismatch && rem5 < rem3 {
                // Legacy while-loop sentinel iteration at i + total_length == len5
                number_of_mismatch += 1;
                if number_of_mismatch <= long_mismatch {
                    total_length += 1;
                }
            }
            let score = total_length as i32 - number_of_mismatch;
            if score > max_matched_length
                && score > 8
                && (number_of_mismatch as f64) / (total_length as f64) < 0.1
                && (total_length + j >= len3 || i + total_length >= len5)
            {
                max_matched_length = score;
                b3 = j as i32;
                b5 = i as i32;
                if verbose {
                    crate::verbose_eprintln!(
                        "      Found 35 Match, seq5_len={}, seq3_len={}, total_length={}, mismatch={}, i={}, j={}",
                        len5, len3, total_length, number_of_mismatch, i, j
                    );
                }
                return (
                    Match35 {
                        matched_5_end: b5,
                        matched_3_end: b3,
                        max_matched_length,
                    },
                    actual_mismatch,
                );
            }
        }
    }
    (
        Match35 {
            matched_5_end: b5,
            matched_3_end: b3,
            max_matched_length,
        },
        0,
    )
}

/// Finds overlap between 5' and 3' soft-clip consensus sequences under default VarDictJava v1.8.3 parity.
///
/// Delegates to [`find_35_match_compat`] with `exact_35_overlap = false`.
#[inline]
pub fn find_35_match(seq5: &[u8], seq3: &[u8], verbose: bool) -> Match35 {
    find_35_match_compat(seq5, seq3, verbose, false)
}

#[cfg(test)]
mod task7_tests {
    #[test]
    fn find_35_match_matches_legacy_on_random_and_adversarial_corpus() {
        crate::variations::util::tests::run_find_35_match_diff_suite();
        crate::variations::util::tests::run_find_35_match_exact_diff_suite();
    }
}

fn inc_cnt(hash: &mut rustc_hash::FxHashMap<i32, i32>, start: i32, count: i32) {
    let entry = hash.entry(start).or_insert(0);
    *entry = entry.saturating_add(count);
}

fn inc_ref_coverage_bounded(
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    reference: &Reference,
    chr: &str,
    region: &crate::regions::Region,
    start: i32,
    end: i32,
    delta: i32,
) {
    if start >= end || delta == 0 {
        return;
    }
    const HALO: i32 = 5_000;
    const MAX_DENSE_COV_SPAN: i64 = 320_000;

    let reg_s = i32::try_from(region.start.0).unwrap_or(i32::MAX);
    let reg_e = i32::try_from(region.end.0).unwrap_or(i32::MAX);
    let mut cov_min = reg_s.saturating_sub(HALO).max(1);
    let mut cov_max = reg_e.saturating_add(HALO).max(1);
    if let Some((min_s, max_e)) = reference.loaded_span_bounds(chr) {
        let loaded_min = i32::try_from(min_s)
            .unwrap_or(i32::MAX)
            .saturating_sub(HALO)
            .max(1);
        let loaded_max = i32::try_from(max_e)
            .unwrap_or(i32::MAX)
            .saturating_add(HALO)
            .max(1);
        cov_min = cov_min.min(loaded_min);
        cov_max = cov_max.max(loaded_max);
    }

    let lo = start.max(cov_min);
    let hi_excl = if cov_max == i32::MAX {
        end
    } else {
        end.min(cov_max + 1)
    };
    if lo >= hi_excl {
        return;
    }

    if i64::from(hi_excl) - i64::from(lo) <= MAX_DENSE_COV_SPAN {
        for tp in lo..hi_excl {
            inc_cnt(ref_coverage, tp, delta);
        }
        return;
    }

    // Disjoint ultra-distant loaded windows (> 320 kbp apart under extreme `-I`):
    // restrict updates to the merged union of `[region ± HALO]` and each loaded
    // span `[lr ± HALO]` on `chr` so multi-100-Mbp unloaded gaps cannot spin/OOM.
    let mut spans: Vec<(i32, i32)> =
        Vec::with_capacity(reference.loaded_regions.len().saturating_add(1));
    let reg_hi_incl = reg_e.saturating_add(HALO);
    let reg_hi_excl = if reg_hi_incl == i32::MAX {
        hi_excl
    } else {
        (reg_hi_incl + 1).min(hi_excl)
    };
    spans.push((reg_s.saturating_sub(HALO).max(lo), reg_hi_excl));
    for lr in &reference.loaded_regions {
        if lr.chr == chr {
            let ls = i32::try_from(lr.sequence_start)
                .unwrap_or(i32::MAX)
                .saturating_sub(HALO)
                .max(lo);
            let le_incl = i32::try_from(lr.sequence_end)
                .unwrap_or(i32::MAX)
                .saturating_add(HALO);
            let le_excl = if le_incl == i32::MAX {
                hi_excl
            } else {
                (le_incl + 1).min(hi_excl)
            };
            if ls < le_excl {
                spans.push((ls, le_excl));
            }
        }
    }
    spans.retain(|&(s, e)| s < e);
    spans.sort_unstable_by_key(|&(s, _)| s);

    let mut cur_opt: Option<(i32, i32)> = None;
    for (s, e) in spans {
        match &mut cur_opt {
            Some((_cs, ce)) if s <= *ce => {
                if e > *ce {
                    *ce = e;
                }
            }
            Some((cs, ce)) => {
                for tp in *cs..*ce {
                    inc_cnt(ref_coverage, tp, delta);
                }
                *cs = s;
                *ce = e;
            }
            None => cur_opt = Some((s, e)),
        }
    }
    if let Some((cs, ce)) = cur_opt {
        for tp in cs..ce {
            inc_cnt(ref_coverage, tp, delta);
        }
    }
}

fn rm_cnt(vref: &mut crate::variations::Variation, tv: &crate::variations::Variation) {
    // ports VariationRealigner.java:2732 (rmCnt does not subtract nm)
    crate::variations::util::sub_variation_from_ref(vref, tv, false);
}

fn add_var_factor(vref: &mut crate::variations::Variation, factor_f: f64) {
    if factor_f < -1.0 {
        return;
    }
    vref.invalidate_exact_moments();
    vref.cnt = vref.cnt.saturating_add((factor_f * vref.cnt as f64) as i32);
    vref.hicnt = vref
        .hicnt
        .saturating_add((factor_f * vref.hicnt as f64) as i32);
    vref.locnt = vref
        .locnt
        .saturating_add((factor_f * vref.locnt as f64) as i32);
    vref.pmean += factor_f * vref.pmean;
    vref.qmean += factor_f * vref.qmean;
    vref.mqmean += factor_f * vref.mqmean;
    if vref.cnt <= 1 || !factor_f.is_finite() {
        vref.p_m2 = 0.0;
        vref.q_m2 = 0.0;
    } else {
        let scale = (1.0 + factor_f).max(0.0);
        vref.p_m2 = if vref.p_m2.is_finite() && vref.p_m2 > 0.0 {
            vref.p_m2 * scale
        } else {
            0.0
        };
        vref.q_m2 = if vref.q_m2.is_finite() && vref.q_m2 > 0.0 {
            vref.q_m2 * scale
        } else {
            0.0
        };
    }
    vref.nm += factor_f * vref.nm;
    vref.fwd = vref.fwd.saturating_add((factor_f * vref.fwd as f64) as i32);
    vref.rev = vref.rev.saturating_add((factor_f * vref.rev as f64) as i32);
    vref.overlap_agreed_pairs = i64::from(vref.overlap_agreed_pairs)
        .saturating_add((factor_f * f64::from(vref.overlap_agreed_pairs)) as i64)
        .clamp(0, i64::from(u32::MAX)) as u32;
    vref.f1r2 = i64::from(vref.f1r2)
        .saturating_add((factor_f * f64::from(vref.f1r2)) as i64)
        .clamp(0, i64::from(u32::MAX)) as u32;
    vref.f2r1 = i64::from(vref.f2r1)
        .saturating_add((factor_f * f64::from(vref.f2r1)) as i64)
        .clamp(0, i64::from(u32::MAX)) as u32;
    vref.duplex_cnt = i64::from(vref.duplex_cnt)
        .saturating_add((factor_f * f64::from(vref.duplex_cnt)) as i64)
        .clamp(0, i64::from(u32::MAX)) as u32;
    vref.hp1 = i64::from(vref.hp1)
        .saturating_add((factor_f * f64::from(vref.hp1)) as i64)
        .clamp(0, i64::from(u32::MAX)) as u32;
    vref.hp2 = i64::from(vref.hp2)
        .saturating_add((factor_f * f64::from(vref.hp2)) as i64)
        .clamp(0, i64::from(u32::MAX)) as u32;
    vref.ps.scale_add(factor_f);
    vref.meth_prob_sum = (vref.meth_prob_sum as i128)
        .saturating_add((factor_f * vref.meth_prob_sum as f64) as i128)
        .clamp(0, i128::from(u64::MAX)) as u64;
    vref.meth_cnt = (vref.meth_cnt as i128)
        .saturating_add((factor_f * vref.meth_cnt as f64) as i128)
        .clamp(0, i128::from(u64::MAX)) as u64;
}

fn ensure_reference_loaded(
    reference: &mut Reference,
    chr: &str,
    start: i32,
    end: i32,
    max_read_length: i32,
    chr_len: u32,
    config: &crate::config::Config,
) -> Result<(), crate::types::VardictError> {
    if crate::reference::is_loaded(chr, start.max(1) as u32, end.max(1) as u32, reference) {
        return Ok(());
    }
    let mod_region = crate::regions::Region {
        chr: chr.to_string(),
        start: Pos1(start.max(1) as u32),
        end: Pos1(end.max(1) as u32),
        gene: String::new(),
        amplicon: None,
    };
    crate::reference::get_reference_with_chr_len(
        &mod_region,
        max_read_length.max(0) as u32,
        chr_len,
        config,
        reference,
    )
}

pub(crate) fn merge_sclip(dest: &mut Sclip, src: Sclip) {
    crate::variations::util::merge_variation_accum(&mut dest.variation, &src.variation);

    // SV fields: Java's partialPipeline re-parses into the SAME live Sclip
    // entries via CigarParser.addSV/addadddisccnt (CigarParser.java:2295-2341),
    // so replicate its min/max accumulation for start/end/mstart/mend. A zero
    // source field means that entry saw no SV reads and must not clobber dest.
    if src.start != 0 && (dest.start == 0 || dest.start >= src.start) {
        dest.start = src.start;
    }
    if src.end != 0 && (dest.end == 0 || dest.end <= src.end) {
        dest.end = src.end;
    }
    if src.mstart != 0 && (dest.mstart == 0 || dest.mstart >= src.mstart) {
        dest.mstart = src.mstart;
    }
    if src.mend != 0 && (dest.mend == 0 || dest.mend <= src.mend) {
        // Java stores mateStart_ms + rlen of the triggering read; the closest
        // accumulated equivalent is the source entry's own mend.
        dest.mend = src.mend;
    }
    dest.disc = dest.disc.saturating_add(src.disc);
    for (pos, cnt) in src.soft {
        let entry = dest.soft.entry(pos).or_insert(0);
        *entry = entry.saturating_add(cnt);
    }
    dest.mates.extend(src.mates);

    for (idx, cnts) in src.nt {
        let dest_cnts = dest.nt.entry(idx).or_default();
        for (base, c) in cnts {
            let entry = dest_cnts.entry(base).or_insert(0);
            *entry = entry.saturating_add(c);
        }
    }
    for (idx, bases) in src.seq {
        let dest_bases = dest.seq.entry(idx).or_default();
        for (base, var) in bases {
            if let Some(dv) = dest_bases.get_mut(&base) {
                crate::variations::util::merge_variation_accum(dv, &var);
            } else {
                dest_bases.insert(base, var);
            }
        }
    }
    // VariationUtils.findconseq caches the consensus on the Sclip
    // (VariationUtils.java:69-71). The merged counts make both sides' caches
    // stale, so clear ours to force recomputation from the merged counts.
    dest.sequence = None;
}

fn subtract_split_seam_subspans(
    lo: i32,
    hi: i32,
    region_start_i32: i32,
    region_end_i32: i32,
    piled_split_overhang_spans: &[(i32, i32)],
) -> Vec<(i32, i32)> {
    let mut covered = piled_split_overhang_spans.to_vec();
    if region_start_i32 <= region_end_i32 {
        covered.push((region_start_i32, region_end_i32));
    }
    crate::subtract_i32_intervals(lo, hi, &covered)
}

#[allow(clippy::too_many_arguments)]
fn ensure_split_overhang_bp_piled(
    bp: i32,
    orig_start: Pos1,
    orig_end: Option<Pos1>,
    from_find_match: bool,
    piled_split_overhang_spans: &mut Vec<(i32, i32)>,
    bams: Option<&[String]>,
    chr: &str,
    chr_len: u32,
    reference: &mut Reference,
    config: &crate::config::Config,
    region: &crate::regions::Region,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    splice: &mut rustc_hash::FxHashSet<String>,
    max_read_length: i32,
) {
    let region_start_i32 = i32::try_from(region.start.0).unwrap_or(i32::MAX);
    let region_end_i32 = i32::try_from(region.end.0).unwrap_or(i32::MAX);
    if bp <= 0 || bp >= region_start_i32 {
        return;
    }
    let (min_lo, win) = if from_find_match {
        (
            1,
            if max_read_length > 0 {
                max_read_length
            } else {
                50
            },
        )
    } else {
        (
            i32::try_from(orig_start.0).unwrap_or(1).max(1),
            max_read_length.max(50),
        )
    };
    let q_lo = bp.saturating_sub(win).max(min_lo);
    let q_hi = bp
        .saturating_add(win)
        .min(region_start_i32.saturating_sub(1));
    if q_lo > q_hi {
        return;
    }
    let sub_spans = subtract_split_seam_subspans(
        q_lo,
        q_hi,
        region_start_i32,
        region_end_i32,
        piled_split_overhang_spans,
    );
    for (sub_lo, sub_hi) in sub_spans {
        let tts = sub_lo.saturating_sub(1);
        let tte = sub_hi;
        if let Err(e) =
            ensure_reference_loaded(reference, chr, tts, tte, max_read_length, chr_len, config)
        {
            log::warn!("ensure_reference_loaded failed: {:?}", e);
        }
        match partial_pipeline_inner(
            bams,
            chr,
            tts,
            tte,
            Some((sub_lo, sub_hi)),
            (Some(orig_start), orig_end),
            reference,
            config,
            region,
            non_insertion_variants,
            insertion_variants,
            ref_coverage,
            soft_clips_5_end,
            soft_clips_3_end,
            splice,
            max_read_length,
        ) {
            Ok(()) => piled_split_overhang_spans.push((sub_lo, sub_hi)),
            Err(e) => log::warn!("partial_pipeline_split_overhang failed: {:?}", e),
        }
    }
    if !piled_split_overhang_spans.is_empty() {
        *piled_split_overhang_spans =
            crate::merge_i32_intervals(std::mem::take(piled_split_overhang_spans));
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "threads live realignment maps and split-tile seam spans into partial_pipeline_inner"
)]
fn partial_pipeline_split_aware(
    split_parent_bounds: (Option<Pos1>, Option<Pos1>),
    piled_split_overhang_spans: &mut Vec<(i32, i32)>,
    bams: Option<&[String]>,
    chr: &str,
    tts: i32,
    tte: i32,
    reference: &mut Reference,
    config: &crate::config::Config,
    region: &crate::regions::Region,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    splice: &mut rustc_hash::FxHashSet<String>,
    max_read_length: i32,
) {
    let region_start_i32 = i32::try_from(region.start.0).unwrap_or(i32::MAX);
    let region_end_i32 = i32::try_from(region.end.0).unwrap_or(i32::MAX);
    let seam_split = if tts > region_end_i32 {
        split_parent_bounds
            .1
            .filter(|orig_e| region.end.0 < orig_e.0)
            .and_then(|orig_e| {
                let oe = i32::try_from(orig_e.0).unwrap_or(i32::MAX);
                (tts <= oe).then(|| {
                    let seam_lo = tts.max(1);
                    let seam_hi = tte.min(oe);
                    let outer = (tte > oe).then_some((oe.saturating_add(1), tte));
                    (seam_lo, seam_hi, outer, false)
                })
            })
    } else if tte < region_start_i32 {
        split_parent_bounds
            .0
            .filter(|orig_s| region.start.0 > orig_s.0)
            .and_then(|orig_s| {
                let os = i32::try_from(orig_s.0).unwrap_or(i32::MAX);
                (tte >= os).then(|| {
                    let seam_lo = tts.max(os).max(1);
                    let seam_hi = tte;
                    let outer = (tts < os && os > 1).then_some((tts, os.saturating_sub(1)));
                    (seam_lo, seam_hi, outer, true)
                })
            })
    } else {
        None
    };
    let Some((seam_lo, seam_hi, outer_tail, outer_first)) = seam_split else {
        if let Err(e) = partial_pipeline(
            bams,
            chr,
            tts,
            tte,
            reference,
            config,
            region,
            non_insertion_variants,
            insertion_variants,
            ref_coverage,
            soft_clips_5_end,
            soft_clips_3_end,
            splice,
            max_read_length,
        ) {
            log::warn!("partial_pipeline failed: {:?}", e);
        }
        return;
    };
    if tte < 1 || seam_lo > seam_hi {
        return;
    }
    if outer_first {
        if let Some((out_tts, out_tte)) = outer_tail {
            if let Err(e) = partial_pipeline(
                bams,
                chr,
                out_tts,
                out_tte,
                reference,
                config,
                region,
                non_insertion_variants,
                insertion_variants,
                ref_coverage,
                soft_clips_5_end,
                soft_clips_3_end,
                splice,
                max_read_length,
            ) {
                log::warn!("partial_pipeline failed: {:?}", e);
            }
        }
    }
    let sub_spans = subtract_split_seam_subspans(
        seam_lo,
        seam_hi,
        region_start_i32,
        region_end_i32,
        piled_split_overhang_spans,
    );
    for (sub_lo, sub_hi) in sub_spans {
        let sub_tts = sub_lo.saturating_sub(1);
        let sub_tte = sub_hi;
        match partial_pipeline_inner(
            bams,
            chr,
            sub_tts,
            sub_tte,
            Some((sub_lo, sub_hi)),
            split_parent_bounds,
            reference,
            config,
            region,
            non_insertion_variants,
            insertion_variants,
            ref_coverage,
            soft_clips_5_end,
            soft_clips_3_end,
            splice,
            max_read_length,
        ) {
            Ok(()) => piled_split_overhang_spans.push((sub_lo, sub_hi)),
            Err(e) => log::warn!("partial_pipeline_split_aware failed: {:?}", e),
        }
    }
    if !piled_split_overhang_spans.is_empty() {
        *piled_split_overhang_spans =
            crate::merge_i32_intervals(std::mem::take(piled_split_overhang_spans));
    }
    if !outer_first {
        if let Some((out_tts, out_tte)) = outer_tail {
            if let Err(e) = partial_pipeline(
                bams,
                chr,
                out_tts,
                out_tte,
                reference,
                config,
                region,
                non_insertion_variants,
                insertion_variants,
                ref_coverage,
                soft_clips_5_end,
                soft_clips_3_end,
                splice,
                max_read_length,
            ) {
                log::warn!("partial_pipeline failed: {:?}", e);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn partial_pipeline(
    bams: Option<&[String]>,
    chr: &str,
    tts: i32,
    tte: i32,
    reference: &mut Reference,
    config: &crate::config::Config,
    region: &crate::regions::Region,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    splice: &mut rustc_hash::FxHashSet<String>,
    max_read_length: i32,
) -> Result<(), crate::types::VardictError> {
    partial_pipeline_inner(
        bams,
        chr,
        tts,
        tte,
        None,
        (None, None),
        reference,
        config,
        region,
        non_insertion_variants,
        insertion_variants,
        ref_coverage,
        soft_clips_5_end,
        soft_clips_3_end,
        splice,
        max_read_length,
    )
}

#[allow(clippy::too_many_arguments)]
fn partial_pipeline_inner(
    bams: Option<&[String]>,
    chr: &str,
    tts: i32,
    tte: i32,
    key_bounds_1based: Option<(i32, i32)>,
    split_parent_bounds: (Option<Pos1>, Option<Pos1>),
    reference: &mut Reference,
    config: &crate::config::Config,
    region: &crate::regions::Region,
    non_insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    insertion_variants: &mut crate::javamap::JavaHashMap<i32, VariationMap>,
    ref_coverage: &mut rustc_hash::FxHashMap<i32, i32>,
    soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
    soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
    splice: &mut rustc_hash::FxHashSet<String>,
    max_read_length: i32,
) -> Result<(), crate::types::VardictError> {
    let bams = match bams {
        Some(b) => b,
        None => return Ok(()),
    };
    if bams.is_empty() {
        return Ok(());
    };

    let (start_1based, end_1based) = match key_bounds_1based {
        Some((sub_lo, sub_hi)) => (sub_lo.max(1) as u32, sub_hi.max(1) as u32),
        None => (tts.max(1) as u32, tte.max(1) as u32),
    };
    let in_bounds = |pos: i32| -> bool {
        match key_bounds_1based {
            Some((sub_lo, sub_hi)) => (sub_lo..=sub_hi).contains(&pos),
            None => true,
        }
    };
    let mut preprocessor = crate::bam::RecordPreprocessor::new();
    let pileup_region = crate::regions::Region {
        chr: chr.to_string(),
        start: Pos1(start_1based),
        end: Pos1(end_1based),
        gene: String::new(),
        amplicon: None,
    };
    // Streaming counterpart of the old query_region-Vec + pileup shape: one
    // lazy pass per BAM, BAM1-then-BAM2, through a single preprocessor into a
    // single parser. Peak memory stays flat in candidate-window depth.
    let mut parser = crate::cigar::parse::CigarParser::new_mut(
        reference,
        &pileup_region,
        config,
        true,
        0,
        0,
        max_read_length,
    );
    parser.split_parent_start = split_parent_bounds.0;
    parser.split_parent_end = split_parent_bounds.1;
    // htsjdk `SamView.queryOverlapping(chr, tts, tte)` (the Java partial pipeline) is 1-based
    // inclusive, so the 0-based query start is `tts - 1`. Key-bounds callers already pass
    // `sub_lo - 1` (0-based), so their `tts` is used as-is.
    let query_start = match key_bounds_1based {
        Some(_) => tts.max(0),
        None => tts.max(1).saturating_sub(1),
    };
    for (idx, bam) in bams.iter().enumerate() {
        preprocessor.reset_for_next_bam();
        parser.reset_for_next_bam();
        let bam_path = std::path::Path::new(bam);
        let mut feed = crate::bam::query_region_iter_with_prefilter(
            bam_path,
            chr,
            Pos0(query_start as u32),
            Pos0(tte.max(0) as u32),
            config,
            crate::bam::BamPreFilter::from_config(config),
        )?;
        let mut r = crate::bam::SamRecord::new();
        let mut any_passed = false;
        while feed.next_into(&mut r)? {
            if preprocessor.preprocess_record(&r, config) {
                any_passed = true;
                parser.parse_cigar(&r)?;
            }
        }
        if idx > 0 && !any_passed {
            break;
        }
    }

    let var_data = parser.into_variation_data_unrebalanced();
    splice.extend(var_data.splice);

    let region_start_i32 = i32::try_from(region.start.0).unwrap_or(i32::MAX);
    let region_end_i32 = i32::try_from(region.end.0).unwrap_or(i32::MAX);
    let mate_owned = |pos: i32| pos >= region_start_i32 && pos <= region_end_i32;

    for (pos, cov) in var_data.ref_coverage {
        if !in_bounds(pos) {
            continue;
        }
        let entry = ref_coverage.entry(pos).or_insert(0);
        *entry = entry.saturating_add(cov);
    }
    // ports VariationRealigner.java:1663-1671 / CigarParser.java:1922-1927: Java's
    // partialPipeline mutates the SAME live Sclip maps, so re-parsed reads
    // ACCUMULATE into existing entries. Merge by summing all counts; never
    // discard fresh counts when the position already exists.
    for (pos, sc) in var_data.soft_clips_5_end {
        if !in_bounds(pos) {
            continue;
        }
        merge_sclip(soft_clips_5_end.entry(pos).or_insert_with(Sclip::new), sc);
    }
    for (pos, sc) in var_data.soft_clips_3_end {
        if !in_bounds(pos) {
            continue;
        }
        merge_sclip(soft_clips_3_end.entry(pos).or_insert_with(Sclip::new), sc);
    }
    for (pos, var_map) in var_data.non_insertion_variants.into_entries() {
        if !in_bounds(pos) {
            continue;
        }
        let dest = non_insertion_variants.get_or_put_with(pos, VariationMap::new);
        if !mate_owned(pos) {
            dest.merge_planted = true;
        }
        for (allele, var) in var_map.map {
            if let Some(v) = dest.map.get_mut(&allele) {
                crate::variations::util::merge_variation_accum(v, &var);
            } else {
                dest.map.insert(allele, var);
            }
        }
        if let Some(sv) = var_map.sv {
            if let Some(dest_sv) = &mut dest.sv {
                dest_sv.pairs = dest_sv.pairs.saturating_add(sv.pairs);
                dest_sv.splits = dest_sv.splits.saturating_add(sv.splits);
                dest_sv.clusters = dest_sv.clusters.saturating_add(sv.clusters);
            } else {
                dest.sv = Some(sv);
            }
        }
    }
    for (pos, var_map) in var_data.insertion_variants.into_entries() {
        if !in_bounds(pos) {
            continue;
        }
        let dest = insertion_variants.get_or_put_with(pos, VariationMap::new);
        if !mate_owned(pos) {
            dest.merge_planted = true;
        }
        for (allele, var) in var_map.map {
            if let Some(v) = dest.map.get_mut(&allele) {
                crate::variations::util::merge_variation_accum(v, &var);
            } else {
                dest.map.insert(allele, var);
            }
        }
        if let Some(sv) = var_map.sv {
            if let Some(dest_sv) = &mut dest.sv {
                dest_sv.pairs = dest_sv.pairs.saturating_add(sv.pairs);
                dest_sv.splits = dest_sv.splits.saturating_add(sv.splits);
                dest_sv.clusters = dest_sv.clusters.saturating_add(sv.clusters);
            } else {
                dest.sv = Some(sv);
            }
        }
    }

    Ok(())
}

/// Adjust MNP when there are breakpoints within MNP.
/// Ports `VariationRealigner.java:277-382`.
fn format_mnp_key_into(out: &mut String, raw_buf: &mut Vec<u8>, bytes: &[u8]) {
    out.clear();
    if let (Some(&first), Some(rest)) = (bytes.first(), bytes.get(1..)) {
        if !rest.is_empty() {
            if bytes.is_ascii() {
                out.reserve(bytes.len() + 1);
                out.push(first as char);
                out.push('&');
                if let Ok(s) = std::str::from_utf8(rest) {
                    out.push_str(s);
                }
                return;
            }
            raw_buf.clear();
            raw_buf.reserve(bytes.len() + 1);
            raw_buf.push(first);
            raw_buf.push(b'&');
            raw_buf.extend_from_slice(rest);
            out.push_str(&String::from_utf8_lossy(raw_buf));
            return;
        }
    }
    if bytes.is_ascii() {
        if let Ok(s) = std::str::from_utf8(bytes) {
            out.push_str(s);
        }
    } else {
        out.push_str(&String::from_utf8_lossy(bytes));
    }
}

#[inline]
fn ctx_up_matches_mnt(ctx: &crate::variations::MnpContextKey, mnt_bytes: &[u8], k: usize) -> bool {
    if k > mnt_bytes.len() || k > usize::from(ctx.up_len) {
        return false;
    }
    for u in 0..k {
        let Some(&obs_b) = ctx.up_seq.get(u) else {
            return false;
        };
        let Some(&exp_b) = mnt_bytes.get(k - 1 - u) else {
            return false;
        };
        if !obs_b.eq_ignore_ascii_case(&exp_b) {
            return false;
        }
    }
    true
}

#[inline]
fn ctx_has_hq_up_mismatch(
    ctx: &crate::variations::MnpContextKey,
    mnt_bytes: &[u8],
    k: usize,
) -> bool {
    for u in 0..k {
        let obs_b = ctx.up_seq.get(u).copied().unwrap_or(0);
        let exp_b = mnt_bytes.get(k - 1 - u).copied().unwrap_or(0);
        let bit = 1u16.checked_shl(u as u32).unwrap_or(0);
        if !obs_b.eq_ignore_ascii_case(&exp_b) && (ctx.up_hq_mask & bit) != 0 {
            return true;
        }
    }
    false
}

pub fn adjust_mnp(
    reference: &Reference,
    chr: &str,
    _chr_len: u32,
    _region: &crate::regions::Region,
    config: &crate::config::Config,
    var_data: &mut crate::variations::VariationData,
) {
    if var_data.mnp.is_empty() {
        var_data.mnp_obs = Default::default();
        return;
    }
    let tmp = fill_and_sort_tmp(&var_data.mnp);
    if tmp.is_empty() {
        var_data.mnp_obs = Default::default();
        return;
    }
    // `AstraZeneca-NGS/VarDictJava#240`, `AstraZeneca-NGS/VarDictJava#241`,
    // `AstraZeneca-NGS/VarDict#119`, `PolinaBevad/VarDictJava@92c62cf6`:
    // `adjust_mnp` runs first in `PipelineTail::Full` (`lib.rs:754`), and `find_conseq_with`
    // permanently memoizes `Sclip.sequence = Some(...)` on the first call. Thread live
    // `AdaptorSet`s + directional `3`/`5` orientation under `adaptor_all_consensus_dirs`
    // so adapter consensuses are stripped rather than cached before `realign_indels` and `sv`.
    let (adaptor_forward, adaptor_reverse) = if config.compat.adaptor_all_consensus_dirs {
        fill_adaptor_sets(&config.adaptor)
    } else {
        (AdaptorSet::default(), AdaptorSet::default())
    };
    let (conseq_dir5, conseq_dir3) = if config.compat.adaptor_all_consensus_dirs {
        (5, 3)
    } else {
        (0, 0)
    };
    let mut left = String::new();
    let mut right = String::new();
    let mut prefix_key = String::new();
    let mut prefix_bytes = Vec::new();
    let mut raw_buf = Vec::new();
    let mut up_sub_cnts: indexmap::IndexMap<
        i32,
        indexmap::IndexMap<String, i32, crate::variations::FxBuildHasher>,
        crate::variations::FxBuildHasher,
    > = indexmap::IndexMap::default();
    let mut folded_obs = crate::variations::MnpObsSiteMap::default();

    for tpl in tmp {
        let position = tpl.position;
        let vn = tpl.description_string;

        let mut vref = {
            let vars_on_pos = match var_data.non_insertion_variants.get(&position) {
                Some(m) => m,
                None => continue,
            };
            match vars_on_pos.map.get(&vn) {
                Some(v) => v.clone(),
                None => continue,
            }
        };

        if config.verbose {
            crate::verbose_eprintln!("  AdjMnt: {} {} {}", position, vn, vref.cnt);
        }

        let mnt = vn.replacen('&', "", 1);
        let mnt_bytes = mnt.as_bytes();
        let mnt_len = mnt_bytes.len();
        up_sub_cnts.clear();
        for i in 0..mnt_len.saturating_sub(1) {
            let left_len = i + 1;
            let left_bytes = substr(
                mnt_bytes,
                0,
                isize::try_from(left_len).unwrap_or(isize::MAX),
            );
            format_mnp_key_into(&mut left, &mut raw_buf, left_bytes);

            let right_len = mnt_len - i - 1;
            let right_len_isize = isize::try_from(right_len).unwrap_or(isize::MAX);
            let right_bytes = substr(mnt_bytes, right_len_isize.saturating_neg(), right_len_isize);
            format_mnp_key_into(&mut right, &mut raw_buf, right_bytes);

            // --- LEFT CHECK ---
            let mut left_tref = None;
            {
                if let Some(vars_on_pos) = var_data.non_insertion_variants.get(&position) {
                    if let Some(tref) = vars_on_pos.map.get(&left) {
                        if tref.cnt > 0
                            && tref.cnt < vref.cnt
                            && (tref.pmean / tref.cnt as f64) <= (i + 1) as f64
                        {
                            left_tref = Some(tref.clone());
                        }
                    }
                }
            }
            if let Some(tref_clone) = left_tref {
                if config.verbose {
                    crate::verbose_eprintln!(
                        "    AdjMnt Left: {} {} Left: {} Cnt: {}",
                        position,
                        vn,
                        left,
                        tref_clone.cnt
                    );
                }
                if let Some(vars_on_pos) = var_data.non_insertion_variants.get_mut(&position) {
                    if let Some(vref_mut) = vars_on_pos.map.get_mut(&vn) {
                        crate::variations::util::adj_cnt(vref_mut, &tref_clone, None);
                        vref = vref_mut.clone();
                    }
                    vars_on_pos.map.shift_remove(&left);
                }
                if let Some(hp) = var_data.hybrid_pileup.as_deref_mut() {
                    hp.transfer_alt_key(false, position, &left, false, position, &vn);
                }
                let use_mnp_obs =
                    config.compat.mnp_exact_right_fold || config.compat.mnp_cis_haplotype_phasing;
                if use_mnp_obs {
                    let left_obs = var_data
                        .mnp_obs
                        .get_mut(&position)
                        .and_then(|pm| pm.remove(left.as_str()));
                    let mut tracked_left: i32 = 0;
                    let dst_site = var_data
                        .mnp_obs
                        .entry(position)
                        .or_default()
                        .entry(vn.clone())
                        .or_default();
                    if let Some(site_map) = left_obs {
                        for (ck, bkt_cnt) in site_map {
                            if bkt_cnt <= 0 {
                                continue;
                            }
                            tracked_left = tracked_left.saturating_add(bkt_cnt);
                            let dst_ck = if config.compat.mnp_cis_haplotype_phasing {
                                ck
                            } else {
                                crate::variations::MnpContextKey {
                                    unwalked_cov_gap: ck.unwalked_cov_gap,
                                    ..Default::default()
                                }
                            };
                            let entry = dst_site.entry(dst_ck).or_default();
                            *entry = entry.saturating_add(bkt_cnt);
                        }
                    }
                    let residual_left = tref_clone.cnt.saturating_sub(tracked_left).max(0);
                    if residual_left > 0 {
                        let dst_ck = crate::variations::MnpContextKey::default();
                        let entry = dst_site.entry(dst_ck).or_default();
                        *entry = entry.saturating_add(residual_left);
                    }
                }
            }

            // --- RIGHT CHECK ---
            let right_pos = position
                .saturating_add(i32::try_from(i).unwrap_or(i32::MAX))
                .saturating_add(1);
            let mut right_tref = None;
            {
                if let Some(right_vars) = var_data.non_insertion_variants.get(&right_pos) {
                    if let Some(tref) = right_vars.map.get(&right) {
                        if tref.cnt >= 0 && tref.cnt < vref.cnt {
                            right_tref = Some(tref.clone());
                        }
                    }
                }
            }
            if let Some(tref_clone) = right_tref {
                if config.verbose {
                    crate::verbose_eprintln!(
                        "    AdjMnt Right: {} {} Right: {} Cnt: {}",
                        position,
                        vn,
                        right,
                        tref_clone.cnt
                    );
                }
                if config.compat.mnp_cis_haplotype_phasing {
                    let right_obs = var_data
                        .mnp_obs
                        .get_mut(&right_pos)
                        .and_then(|pm| pm.remove(right.as_str()));
                    let k = i + 1;
                    let mut tracked_obs_cnt: i32 = 0;
                    let mut fold_tracked_cnt: i32 = 0;
                    let mut tracked_self_dup_cnt: u32 = 0;
                    let mut fold_self_dup_cnt: u32 = 0;
                    let mut keep_self_dup_cnt: u32 = 0;
                    let mut fold_full_duplex_cnt: u32 = 0;
                    let mut untracked_up_dup_fold_cnt: u32 = 0;
                    let mut demoted_f1r2: u32 = 0;
                    let mut demoted_f2r1: u32 = 0;
                    let mut keep_cnt: i32 = 0;
                    let mut cov_inc_cnt: i32 = 0;
                    folded_obs.clear();
                    let mut retained_obs = crate::variations::MnpObsSiteMap::default();

                    if let Some(site_map) = right_obs {
                        for (ck, bkt_cnt) in site_map {
                            if bkt_cnt <= 0 {
                                continue;
                            }
                            let bkt_u32 = bkt_cnt as u32;
                            let self_dup = ck.self_is_duplex();
                            if self_dup {
                                tracked_self_dup_cnt = tracked_self_dup_cnt.saturating_add(bkt_u32);
                            }
                            tracked_obs_cnt = tracked_obs_cnt.saturating_add(bkt_cnt);
                            let did_not_cover_pos = mnp_ctx_did_not_cover(&ck, k);
                            if did_not_cover_pos || ctx_up_matches_mnt(&ck, mnt_bytes, k) {
                                fold_tracked_cnt = fold_tracked_cnt.saturating_add(bkt_cnt);
                                let req_len = k.min(crate::variations::MNP_CTX_WINDOW);
                                let req_mask = (1u32
                                    .checked_shl(req_len as u32)
                                    .unwrap_or(0)
                                    .wrapping_sub(1))
                                    as u16;
                                let up_all_dup = !did_not_cover_pos
                                    && usize::from(ck.up_len) >= req_len
                                    && (ck.up_duplex_mask & req_mask) == req_mask;
                                let remains_duplex = if config.compat.consensus_bam_compat {
                                    if self_dup {
                                        fold_self_dup_cnt =
                                            fold_self_dup_cnt.saturating_add(bkt_u32);
                                        if up_all_dup {
                                            fold_full_duplex_cnt =
                                                fold_full_duplex_cnt.saturating_add(bkt_u32);
                                            true
                                        } else {
                                            match ck.phys_orient() {
                                                crate::variations::ReadOrientation::F1R2 => {
                                                    demoted_f1r2 =
                                                        demoted_f1r2.saturating_add(bkt_u32);
                                                }
                                                crate::variations::ReadOrientation::F2R1 => {
                                                    demoted_f2r1 =
                                                        demoted_f2r1.saturating_add(bkt_u32);
                                                }
                                                crate::variations::ReadOrientation::Unpaired
                                                | crate::variations::ReadOrientation::DuplexBalanced => {}
                                            }
                                            false
                                        }
                                    } else {
                                        if up_all_dup || did_not_cover_pos {
                                            untracked_up_dup_fold_cnt =
                                                untracked_up_dup_fold_cnt.saturating_add(bkt_u32);
                                        }
                                        false
                                    }
                                } else {
                                    self_dup
                                };
                                if did_not_cover_pos {
                                    cov_inc_cnt = cov_inc_cnt.saturating_add(bkt_cnt);
                                } else if k <= crate::variations::MNP_CTX_WINDOW
                                    && usize::from(ck.up_len) >= k
                                    && config.compat.mnp_exact_right_fold
                                {
                                    record_mnp_orphan_prefix_subs(
                                        &ck,
                                        k,
                                        bkt_cnt,
                                        right_pos,
                                        position,
                                        &vn,
                                        &mut prefix_bytes,
                                        &mut prefix_key,
                                        &mut raw_buf,
                                        &mut up_sub_cnts,
                                    );
                                }
                                let dst_ck = shift_mnp_context_key_upstream(
                                    ck,
                                    k,
                                    did_not_cover_pos,
                                    remains_duplex,
                                );
                                let entry = folded_obs.entry(dst_ck).or_default();
                                *entry = entry.saturating_add(bkt_cnt);
                            } else {
                                if self_dup {
                                    keep_self_dup_cnt = keep_self_dup_cnt.saturating_add(bkt_u32);
                                }
                                keep_cnt = keep_cnt.saturating_add(bkt_cnt);
                                retained_obs.insert(ck, bkt_cnt);
                            }
                        }
                    }

                    let residual_right = tref_clone.cnt.saturating_sub(tracked_obs_cnt).max(0);
                    let fold_cnt = fold_tracked_cnt.saturating_add(residual_right);
                    cov_inc_cnt = cov_inc_cnt.saturating_add(residual_right);

                    if !retained_obs.is_empty() {
                        var_data
                            .mnp_obs
                            .entry(right_pos)
                            .or_default()
                            .insert(right.clone(), retained_obs);
                    }
                    if !folded_obs.is_empty() || residual_right > 0 {
                        let dst_site = var_data
                            .mnp_obs
                            .entry(position)
                            .or_default()
                            .entry(vn.clone())
                            .or_default();
                        for (dst_ck, bkt_cnt) in folded_obs.drain(..) {
                            let entry = dst_site.entry(dst_ck).or_default();
                            *entry = entry.saturating_add(bkt_cnt);
                        }
                        if residual_right > 0 {
                            let dst_ck = crate::variations::MnpContextKey::default();
                            let entry = dst_site.entry(dst_ck).or_default();
                            *entry = entry.saturating_add(residual_right);
                        }
                    }

                    if keep_cnt == 0 {
                        let mut tref_fold = tref_clone.clone();
                        if config.compat.consensus_bam_compat {
                            let fold_tot_u32 = u32::try_from(tref_fold.cnt.max(0)).unwrap_or(0);
                            let untracked_dup =
                                tref_fold.duplex_cnt.saturating_sub(tracked_self_dup_cnt);
                            let residual_u32 = u32::try_from(residual_right).unwrap_or(0);
                            let untracked_keep_dup = untracked_dup
                                .min(untracked_up_dup_fold_cnt.saturating_add(residual_u32));
                            tref_fold.duplex_cnt = fold_full_duplex_cnt
                                .saturating_add(untracked_keep_dup)
                                .min(fold_tot_u32);
                            tref_fold.f1r2 = tref_fold
                                .f1r2
                                .saturating_add(demoted_f1r2)
                                .min(fold_tot_u32.saturating_sub(tref_fold.duplex_cnt));
                            tref_fold.f2r1 = tref_fold.f2r1.saturating_add(demoted_f2r1).min(
                                fold_tot_u32
                                    .saturating_sub(tref_fold.duplex_cnt)
                                    .saturating_sub(tref_fold.f1r2),
                            );
                        }
                        if let Some(vars_on_pos) =
                            var_data.non_insertion_variants.get_mut(&position)
                        {
                            if let Some(vref_mut) = vars_on_pos.map.get_mut(&vn) {
                                crate::variations::util::adj_cnt(vref_mut, &tref_fold, None);
                                vref = vref_mut.clone();
                            }
                        }
                        let eff_cov = if config.compat.mnp_exact_right_fold {
                            cov_inc_cnt
                        } else {
                            fold_cnt
                        };
                        if !config.compat.mnp_exact_right_fold || eff_cov > 0 {
                            inc_cnt(&mut var_data.ref_coverage, position, eff_cov);
                        }
                        if let Some(right_vars) =
                            var_data.non_insertion_variants.get_mut(&right_pos)
                        {
                            right_vars.map.shift_remove(&right);
                        }
                        if let Some(hp) = var_data.hybrid_pileup.as_deref_mut() {
                            hp.transfer_alt_key(false, right_pos, &right, false, position, &vn);
                        }
                    } else if fold_cnt > 0 {
                        let (mut fold_part, mut rem_part) =
                            split_variation_exact(&tref_clone, fold_cnt);
                        if config.compat.consensus_bam_compat {
                            let fold_c_u32 = u32::try_from(fold_cnt.max(0)).unwrap_or(0);
                            let rem_c_u32 = u32::try_from(rem_part.cnt.max(0)).unwrap_or(0);
                            let untracked_dup =
                                tref_clone.duplex_cnt.saturating_sub(tracked_self_dup_cnt);
                            if untracked_dup == 0 {
                                let non_dup_total = i64::from(tref_clone.cnt)
                                    .saturating_sub(i64::from(tracked_self_dup_cnt));
                                let non_dup_fold = i64::from(fold_cnt)
                                    .saturating_sub(i64::from(fold_self_dup_cnt))
                                    .max(0);
                                let (base_fold_f1, base_fold_f2) = if non_dup_total > 0 {
                                    let scale_nd = |val: u32| -> u32 {
                                        let v = i64::from(val);
                                        ((v.saturating_mul(non_dup_fold)
                                            .saturating_add(non_dup_total / 2))
                                            / non_dup_total)
                                            .clamp(0, v)
                                            as u32
                                    };
                                    let nd_fold_u32 = u32::try_from(non_dup_fold).unwrap_or(0);
                                    let f1 = scale_nd(tref_clone.f1r2).min(nd_fold_u32);
                                    let f2 = scale_nd(tref_clone.f2r1)
                                        .min(nd_fold_u32.saturating_sub(f1));
                                    (f1, f2)
                                } else {
                                    (0, 0)
                                };
                                rem_part.duplex_cnt = keep_self_dup_cnt.min(rem_c_u32);
                                rem_part.f1r2 = tref_clone
                                    .f1r2
                                    .saturating_sub(base_fold_f1)
                                    .min(rem_c_u32.saturating_sub(rem_part.duplex_cnt));
                                rem_part.f2r1 = tref_clone.f2r1.saturating_sub(base_fold_f2).min(
                                    rem_c_u32
                                        .saturating_sub(rem_part.duplex_cnt)
                                        .saturating_sub(rem_part.f1r2),
                                );
                                fold_part.duplex_cnt = fold_full_duplex_cnt.min(fold_c_u32);
                                fold_part.f1r2 = base_fold_f1
                                    .saturating_add(demoted_f1r2)
                                    .min(fold_c_u32.saturating_sub(fold_part.duplex_cnt));
                                fold_part.f2r1 = base_fold_f2.saturating_add(demoted_f2r1).min(
                                    fold_c_u32
                                        .saturating_sub(fold_part.duplex_cnt)
                                        .saturating_sub(fold_part.f1r2),
                                );
                            } else {
                                let residual_u32 = u32::try_from(residual_right).unwrap_or(0);
                                let max_dup = fold_full_duplex_cnt
                                    .saturating_add(untracked_up_dup_fold_cnt)
                                    .saturating_add(residual_u32)
                                    .min(fold_c_u32);
                                fold_part.duplex_cnt = fold_part.duplex_cnt.min(max_dup);
                                fold_part.f1r2 = fold_part
                                    .f1r2
                                    .saturating_add(demoted_f1r2)
                                    .min(fold_c_u32.saturating_sub(fold_part.duplex_cnt));
                                fold_part.f2r1 = fold_part.f2r1.saturating_add(demoted_f2r1).min(
                                    fold_c_u32
                                        .saturating_sub(fold_part.duplex_cnt)
                                        .saturating_sub(fold_part.f1r2),
                                );
                            }
                        }
                        if let Some(vars_on_pos) =
                            var_data.non_insertion_variants.get_mut(&position)
                        {
                            if let Some(vref_mut) = vars_on_pos.map.get_mut(&vn) {
                                crate::variations::util::adj_cnt(vref_mut, &fold_part, None);
                                vref = vref_mut.clone();
                            }
                        }
                        let eff_cov = if config.compat.mnp_exact_right_fold {
                            cov_inc_cnt
                        } else {
                            fold_cnt
                        };
                        if eff_cov > 0 {
                            inc_cnt(&mut var_data.ref_coverage, position, eff_cov);
                        }
                        if let Some(right_vars) =
                            var_data.non_insertion_variants.get_mut(&right_pos)
                        {
                            if rem_part.cnt == 0 {
                                right_vars.map.shift_remove(&right);
                                if let Some(hp) = var_data.hybrid_pileup.as_deref_mut() {
                                    hp.transfer_alt_key(
                                        false, right_pos, &right, false, position, &vn,
                                    );
                                }
                            } else if let Some(slot) = right_vars.map.get_mut(&right) {
                                *slot = rem_part;
                                if let Some(hp) = var_data.hybrid_pileup.as_deref_mut() {
                                    hp.split_alt_key(
                                        false,
                                        right_pos,
                                        &right,
                                        false,
                                        position,
                                        &vn,
                                        fold_cnt,
                                        tref_clone.cnt,
                                    );
                                }
                            }
                        }
                    } else if tref_clone.cnt == 0 {
                        if let Some(right_vars) =
                            var_data.non_insertion_variants.get_mut(&right_pos)
                        {
                            right_vars.map.shift_remove(&right);
                        }
                        if let Some(hp) = var_data.hybrid_pileup.as_deref_mut() {
                            hp.transfer_alt_key(false, right_pos, &right, false, position, &vn);
                        }
                    }
                } else {
                    let mut cov_inc_cnt = tref_clone.cnt;
                    let right_obs = if config.compat.mnp_exact_right_fold {
                        var_data
                            .mnp_obs
                            .get_mut(&right_pos)
                            .and_then(|pm| pm.remove(right.as_str()))
                    } else {
                        None
                    };
                    if config.compat.mnp_exact_right_fold {
                        cov_inc_cnt = 0;
                        let k = i + 1;
                        let mut tracked_obs_cnt: i32 = 0;
                        if let Some(site_map) = &right_obs {
                            for (ck, &bkt_cnt) in site_map {
                                if bkt_cnt <= 0 {
                                    continue;
                                }
                                tracked_obs_cnt = tracked_obs_cnt.saturating_add(bkt_cnt);
                                let did_not_cover_pos = mnp_ctx_did_not_cover(ck, k);
                                if did_not_cover_pos {
                                    cov_inc_cnt = cov_inc_cnt.saturating_add(bkt_cnt);
                                } else if k <= crate::variations::MNP_CTX_WINDOW
                                    && usize::from(ck.up_len) >= k
                                    && (ctx_up_matches_mnt(ck, mnt_bytes, k)
                                        || !ctx_has_hq_up_mismatch(ck, mnt_bytes, k))
                                {
                                    record_mnp_orphan_prefix_subs(
                                        ck,
                                        k,
                                        bkt_cnt,
                                        right_pos,
                                        position,
                                        &vn,
                                        &mut prefix_bytes,
                                        &mut prefix_key,
                                        &mut raw_buf,
                                        &mut up_sub_cnts,
                                    );
                                }
                            }
                        }
                        let residual_right = tref_clone.cnt.saturating_sub(tracked_obs_cnt);
                        cov_inc_cnt = cov_inc_cnt.saturating_add(residual_right);

                        let dst_site = var_data
                            .mnp_obs
                            .entry(position)
                            .or_default()
                            .entry(vn.clone())
                            .or_default();
                        if let Some(site_map) = right_obs {
                            for (ck, bkt_cnt) in site_map {
                                if bkt_cnt <= 0 {
                                    continue;
                                }
                                let did_not_cover_pos = mnp_ctx_did_not_cover(&ck, k);
                                let quant_shifted_gap = if did_not_cover_pos {
                                    0
                                } else {
                                    crate::variations::quantize_mnp_cov_gap(
                                        ck.unwalked_cov_gap.saturating_sub(k as u32),
                                    )
                                };
                                let dst_ck = crate::variations::MnpContextKey {
                                    unwalked_cov_gap: quant_shifted_gap,
                                    ..Default::default()
                                };
                                let entry = dst_site.entry(dst_ck).or_default();
                                *entry = entry.saturating_add(bkt_cnt);
                            }
                        }
                        if residual_right > 0 {
                            let dst_ck = crate::variations::MnpContextKey::default();
                            let entry = dst_site.entry(dst_ck).or_default();
                            *entry = entry.saturating_add(residual_right);
                        }
                    }
                    if let Some(vars_on_pos) = var_data.non_insertion_variants.get_mut(&position) {
                        if let Some(vref_mut) = vars_on_pos.map.get_mut(&vn) {
                            crate::variations::util::adj_cnt(vref_mut, &tref_clone, None);
                            vref = vref_mut.clone();
                        }
                    }
                    if !config.compat.mnp_exact_right_fold || cov_inc_cnt > 0 {
                        inc_cnt(&mut var_data.ref_coverage, position, cov_inc_cnt);
                    }
                    if let Some(right_vars) = var_data.non_insertion_variants.get_mut(&right_pos) {
                        right_vars.map.shift_remove(&right);
                    }
                    if let Some(hp) = var_data.hybrid_pileup.as_deref_mut() {
                        hp.transfer_alt_key(false, right_pos, &right, false, position, &vn);
                    }
                }
            }
        }
        if config.compat.mnp_exact_right_fold {
            for (sub_pos, mut sub_map) in up_sub_cnts.drain(..) {
                if let Some(pmap) = var_data.non_insertion_variants.get_mut(&sub_pos) {
                    for (sub_key, sub_cnt) in sub_map.drain(..) {
                        let drop_orphan =
                            pmap.map.get(&sub_key).is_some_and(|pv| sub_cnt >= pv.cnt);
                        if drop_orphan {
                            pmap.map.shift_remove(&sub_key);
                            if let Some(om) = var_data.mnp_obs.get_mut(&sub_pos) {
                                om.remove(sub_key.as_str());
                            }
                        }
                    }
                }
            }
        }

        let mnt_len_i32 = i32::try_from(mnt_len).unwrap_or(i32::MAX);

        // --- SOFTCLIPS3END CHECK ---
        // ports VariationRealigner.java:346-359
        let mut sc3_vars_to_add = None;
        {
            if let Some(sc3v) = var_data.soft_clips_3_end.get_mut(&position) {
                if !sc3v.used {
                    let seq = crate::variations::util::find_conseq_sets(
                        sc3v,
                        conseq_dir3,
                        &adaptor_forward,
                        &adaptor_reverse,
                        config.compat.sclip_majority_count_first,
                    );
                    let span_ok = if config.compat.adjust_mnp_sclip_min_span_support {
                        let keep = sclip_majority_prefix_len(sc3v, seq.len());
                        mnt_len > 0 && keep >= mnt_len
                    } else {
                        true
                    };
                    if span_ok && seq.starts_with(mnt_bytes) {
                        let tail_matches = match seq.get(mnt_len..) {
                            Some([]) => true,
                            Some(tail) => is_match_ref(
                                tail,
                                reference,
                                chr,
                                position.saturating_add(mnt_len_i32),
                                1,
                                3,
                            ),
                            None => false,
                        };
                        if tail_matches {
                            sc3_vars_to_add = Some(sc3v.variation.clone());
                        }
                    }
                }
            }
        }
        if let Some(sc3_vars) = sc3_vars_to_add {
            if let Some(vars_on_pos) = var_data.non_insertion_variants.get_mut(&position) {
                if let Some(vref_mut) = vars_on_pos.map.get_mut(&vn) {
                    crate::variations::util::adj_cnt(vref_mut, &sc3_vars, None);
                    vref = vref_mut.clone();
                }
            }
            inc_cnt(&mut var_data.ref_coverage, position, sc3_vars.cnt);
            if let Some(sc3v) = var_data.soft_clips_3_end.get_mut(&position) {
                sc3v.used = true;
            }
        }

        // --- SOFTCLIPS5END CHECK ---
        // ports VariationRealigner.java:360-374
        let right_pos = position.saturating_add(mnt_len_i32);
        let mut sc5_vars_to_add = None;
        {
            if let Some(sc5v) = var_data.soft_clips_5_end.get_mut(&right_pos) {
                if !sc5v.used {
                    let seq = crate::variations::util::find_conseq_sets(
                        sc5v,
                        conseq_dir5,
                        &adaptor_forward,
                        &adaptor_reverse,
                        config.compat.sclip_majority_count_first,
                    );
                    let (mut seq_rev, span_ok) = if config.compat.adjust_mnp_sclip_min_span_support
                    {
                        let keep = sclip_majority_prefix_len(sc5v, seq.len());
                        let ok = mnt_len > 0 && keep >= mnt_len;
                        (seq, ok)
                    } else {
                        let ok = !seq.is_empty() && seq.len() >= mnt_len;
                        (seq, ok)
                    };
                    if span_ok {
                        seq_rev.reverse();
                        if seq_rev.ends_with(mnt_bytes) {
                            let prefix_len = seq_rev.len().saturating_sub(mnt_len);
                            let head_matches = match seq_rev.get(..prefix_len) {
                                Some([]) => true,
                                Some(head) => is_match_ref(
                                    head,
                                    reference,
                                    chr,
                                    position.saturating_sub(1),
                                    -1,
                                    3,
                                ),
                                None => false,
                            };
                            if head_matches {
                                sc5_vars_to_add = Some(sc5v.variation.clone());
                            }
                        }
                    }
                }
            }
        }
        if let Some(sc5_vars) = sc5_vars_to_add {
            if let Some(vars_on_pos) = var_data.non_insertion_variants.get_mut(&position) {
                if let Some(vref_mut) = vars_on_pos.map.get_mut(&vn) {
                    crate::variations::util::adj_cnt(vref_mut, &sc5_vars, None);
                    vref = vref_mut.clone();
                }
            }
            inc_cnt(&mut var_data.ref_coverage, position, sc5_vars.cnt);
            if let Some(sc5v) = var_data.soft_clips_5_end.get_mut(&right_pos) {
                sc5v.used = true;
            }
        }
    }
    var_data.mnp_obs = Default::default();
}

/// Total non-negative read observations covering offset `k` of `sclip.nt`.
#[inline]
fn sclip_pos_count(sclip: &crate::variations::Sclip, pos: usize) -> i64 {
    i32::try_from(pos).ok().map_or(0, |ki| {
        sclip.nt.get(&ki).map_or(0, |bases| {
            bases.values().map(|&c| i64::from(c.max(0))).sum()
        })
    })
}

/// Longest contiguous prefix `0..=max_len` of `sclip`'s consensus supported by >= 50%
/// of reads in `sclip` (`sum(sclip.nt[k]) * 2 >= sclip.variation.cnt`, `Issue #240`, Switch #58).
///
/// Opt-in Switch `#58` (`CompatProfile::adjust_mnp_sclip_min_span_support`) guard applied to
/// `adjust_mnp` (`VariationRealigner.java:346-374`) as a span-only check and as a minority-tail
/// (`< 20%`, `pmean <= 5.0 * cnt`) fallback in `adj_snv` (`StructuralVariantsProcessor.java:1977-2027`);
/// not present in upstream VarDictJava v1.8.3.
#[inline]
fn sclip_majority_prefix_len(sclip: &crate::variations::Sclip, max_len: usize) -> usize {
    let total_cnt = sclip.variation.cnt;
    if total_cnt <= 0 {
        return 0;
    }
    let mut keep = 0usize;
    for k in 0..max_len {
        let span_cnt = sclip_pos_count(sclip, k);
        if span_cnt.saturating_mul(2) >= i64::from(total_cnt) {
            keep = k + 1;
        } else {
            break;
        }
    }
    keep
}

/// Check reference bases for `adj_snv` starting at `target_pos` in direction `dir` (`-1` for 5'-end, `+1` for 3'-end).
#[inline]
fn adj_snv_matches_ref(
    seq: &[u8],
    target_pos: i32,
    dir: i32,
    full_match: bool,
    reference: &Reference,
    chr: &str,
) -> bool {
    if full_match {
        for (k, &expected_base) in seq.iter().enumerate().skip(1) {
            let ref_base = i32::try_from(k)
                .ok()
                .and_then(|ki| {
                    if dir < 0 {
                        target_pos.checked_sub(ki)
                    } else {
                        target_pos.checked_add(ki)
                    }
                })
                .and_then(|p| u32::try_from(p).ok())
                .and_then(|pos_u32| reference.get_base(chr, pos_u32));
            if ref_base != Some(expected_base) {
                return false;
            }
        }
        true
    } else if seq.len() > 1 {
        let next_pos = if dir < 0 {
            target_pos.checked_sub(1)
        } else {
            target_pos.checked_add(1)
        };
        if let Some(p) = next_pos {
            let ref_base = u32::try_from(p)
                .ok()
                .and_then(|pos_u32| reference.get_base(chr, pos_u32));
            ref_base.is_some() && ref_base == seq.get(1).copied()
        } else {
            false
        }
    } else {
        true
    }
}

/// Evaluate whether `sc` should fold into the SNV at `target_pos` under the unmodified primary
/// check or, on miss under Switch `#58` (`Issue #246`), the `< 20%` minority-tail fallback.
#[inline]
fn adj_snv_should_fold(
    seq: &[u8],
    sc: &crate::variations::Sclip,
    target_pos: i32,
    dir: i32,
    config: &crate::config::Config,
    reference: &Reference,
    chr: &str,
) -> bool {
    let full_sclip_match = config.compat.adj_snv_full_sclip_match;
    let primary_len_ok = (!full_sclip_match || seq.len() >= 2) && seq.len() <= 5;
    if primary_len_ok && adj_snv_matches_ref(seq, target_pos, dir, full_sclip_match, reference, chr)
    {
        return true;
    }
    if !config.compat.adjust_mnp_sclip_min_span_support {
        return false;
    }
    let cnt = sc.variation.cnt;
    if cnt <= 0
        || !sc.variation.pmean.is_finite()
        || sc.variation.pmean < 0.0
        || sc.variation.pmean > 5.0 * f64::from(cnt)
    {
        return false;
    }
    let keep = sclip_majority_prefix_len(sc, seq.len());
    if !(2..=5).contains(&keep) || keep >= seq.len() {
        return false;
    }
    if sclip_pos_count(sc, keep).saturating_mul(5) >= i64::from(cnt) {
        return false;
    }
    let Some(prefix) = seq.get(..keep) else {
        return false;
    };
    adj_snv_matches_ref(prefix, target_pos, dir, true, reference, chr)
}

/// Rescue some SNVs that are softly clipped due to being at the end of the read.
/// Ports `StructuralVariantsProcessor.java:1977-2027`.
pub fn adj_snv(
    reference: &Reference,
    chr: &str,
    config: &crate::config::Config,
    var_data: &mut crate::variations::VariationData,
) {
    let (adaptor_forward, adaptor_reverse) = if config.compat.adaptor_all_consensus_dirs {
        fill_adaptor_sets(&config.adaptor)
    } else {
        (AdaptorSet::default(), AdaptorSet::default())
    };
    let (conseq_dir5, conseq_dir3) = if config.compat.adaptor_all_consensus_dirs {
        (5, 3)
    } else {
        (0, 0)
    };

    for (&position, sc5v) in &mut var_data.soft_clips_5_end {
        if sc5v.used {
            continue;
        }
        let seq = crate::variations::util::find_conseq_sets(
            sc5v,
            conseq_dir5,
            &adaptor_forward,
            &adaptor_reverse,
            config.compat.sclip_majority_count_first,
        );
        if seq.is_empty() {
            continue;
        }
        let bp_bytes = substr(&seq, 0, 1);
        let bp_lossy;
        let bp: &str = match std::str::from_utf8(bp_bytes) {
            Ok(s) => s,
            Err(_) => {
                bp_lossy = String::from_utf8_lossy(bp_bytes);
                bp_lossy.as_ref()
            }
        };

        let previous_position = position.saturating_sub(1);
        let mut should_adj = false;

        if let Some(vars_on_prev) = var_data.non_insertion_variants.get_mut(&previous_position) {
            if vars_on_prev.map.contains_key(bp) {
                should_adj =
                    adj_snv_should_fold(&seq, sc5v, previous_position, -1, config, reference, chr);
                if should_adj {
                    if let Some(vref_mut) = vars_on_prev.map.get_mut(bp) {
                        crate::variations::util::adj_cnt(vref_mut, &sc5v.variation, None);
                    }
                    inc_cnt(
                        &mut var_data.ref_coverage,
                        previous_position,
                        sc5v.variation.cnt,
                    );
                }
            }
        }
        if should_adj {
            sc5v.used = true;
        }
    }

    for (&position, sc3v) in &mut var_data.soft_clips_3_end {
        if sc3v.used {
            continue;
        }
        let seq = crate::variations::util::find_conseq_sets(
            sc3v,
            conseq_dir3,
            &adaptor_forward,
            &adaptor_reverse,
            config.compat.sclip_majority_count_first,
        );
        if seq.is_empty() {
            continue;
        }
        let bp_bytes = substr(&seq, 0, 1);
        let bp_lossy;
        let bp: &str = match std::str::from_utf8(bp_bytes) {
            Ok(s) => s,
            Err(_) => {
                bp_lossy = String::from_utf8_lossy(bp_bytes);
                bp_lossy.as_ref()
            }
        };

        let mut should_adj = false;

        if let Some(vars_on_pos) = var_data.non_insertion_variants.get_mut(&position) {
            if vars_on_pos.map.contains_key(bp) {
                should_adj = adj_snv_should_fold(&seq, sc3v, position, 1, config, reference, chr);
                if should_adj {
                    if let Some(vref_mut) = vars_on_pos.map.get_mut(bp) {
                        crate::variations::util::adj_cnt(vref_mut, &sc3v.variation, None);
                    }
                    inc_cnt(&mut var_data.ref_coverage, position, sc3v.variation.cnt);
                }
            }
        }
        if should_adj {
            sc3v.used = true;
        }
    }
}

#[inline]
fn is_atgc(b: u8) -> bool {
    matches!(b, b'A' | b'T' | b'G' | b'C')
}

#[inline]
fn is_atgnc(b: u8) -> bool {
    matches!(b, b'A' | b'T' | b'G' | b'N' | b'C')
}

fn parse_begin_minus_number(vn: &str) -> Option<&str> {
    let bytes = vn.as_bytes();
    if bytes.first().copied() != Some(b'-') {
        return None;
    }
    let mut end = 1;
    while bytes.get(end).is_some_and(u8::is_ascii_digit) {
        end += 1;
    }
    if end == 1 {
        return None;
    }
    vn.get(1..end)
}

fn parse_up_number_end(vn: &str) -> Option<&str> {
    let bytes = vn.as_bytes();
    let mut i = bytes.len();
    while i > 0 && bytes.get(i - 1).is_some_and(u8::is_ascii_digit) {
        i -= 1;
    }
    if i == bytes.len() || i == 0 || bytes.get(i - 1).copied() != Some(b'^') {
        return None;
    }
    vn.get(i..)
}

#[cfg(test)]
fn parse_minus_number_atgnc_sv_atgnc_end(vn: &str) -> Option<(&str, &str)> {
    parse_minus_number_atgnc_sv_atgnc_end_compat(vn, false)
}

fn parse_minus_number_atgnc_sv_atgnc_end_compat(vn: &str, allow_neg: bool) -> Option<(&str, &str)> {
    let bytes = vn.as_bytes();
    let mut pos = if bytes.first().copied() == Some(b'-') {
        1
    } else {
        0
    };
    let digits_start = pos;
    while bytes.get(pos).is_some_and(u8::is_ascii_digit) {
        pos += 1;
    }
    if pos == digits_start || bytes.get(pos).copied() != Some(b'^') {
        return None;
    }
    pos += 1;
    let g1_start = pos;
    while bytes.get(pos).copied().is_some_and(is_atgnc) {
        pos += 1;
    }
    if pos == g1_start || bytes.get(pos).copied() != Some(b'<') {
        return None;
    }
    let g1_end = pos;
    pos += 1;

    let tail = vn.get(pos..)?;
    let mut chars = tail.chars();
    for _ in 0..3 {
        let ch = chars.next()?;
        if ch == '\n' {
            return None;
        }
        pos += ch.len_utf8();
    }

    if allow_neg && bytes.get(pos).copied() == Some(b'-') {
        pos += 1;
    }
    let sv_digits_start = pos;
    while bytes.get(pos).is_some_and(u8::is_ascii_digit) {
        pos += 1;
    }
    if pos == sv_digits_start || bytes.get(pos).copied() != Some(b'>') {
        return None;
    }
    pos += 1;

    let g2_start = pos;
    while bytes.get(pos).copied().is_some_and(is_atgnc) {
        pos += 1;
    }
    if pos == g2_start || pos != bytes.len() {
        return None;
    }
    Some((vn.get(g1_start..g1_end)?, vn.get(g2_start..pos)?))
}

fn parse_begin_minus_number_any(vn: &str) -> Option<(&str, &str)> {
    let bytes = vn.as_bytes();
    if bytes.first().copied() != Some(b'-') {
        return None;
    }
    let mut pos = 1;
    while bytes.get(pos).is_some_and(u8::is_ascii_digit) {
        pos += 1;
    }
    if pos == 1 {
        return None;
    }
    let rest_end = bytes
        .get(pos..)
        .and_then(|s| s.iter().position(|&b| b == b'\n'))
        .map_or(bytes.len(), |off| pos + off);
    Some((vn.get(1..pos)?, vn.get(pos..rest_end)?))
}

fn parse_caret_atgnc(vn: &str) -> Option<&str> {
    let bytes = vn.as_bytes();
    let mut i = 0;
    while let Some(&b) = bytes.get(i) {
        if b == b'^' && bytes.get(i + 1).copied().is_some_and(is_atgnc) {
            let start = i + 1;
            let mut end = start + 1;
            while bytes.get(end).copied().is_some_and(is_atgnc) {
                end += 1;
            }
            return vn.get(start..end);
        }
        i += 1;
    }
    None
}

fn parse_minus_number_amp_atgcs_end(vn: &str) -> Option<&str> {
    let bytes = vn.as_bytes();
    let mut i = bytes.len();
    while i > 0 && bytes.get(i - 1).copied().is_some_and(is_atgc) {
        i -= 1;
    }
    if i == bytes.len() || i == 0 || bytes.get(i - 1).copied() != Some(b'&') {
        return None;
    }
    let amp_idx = i - 1;
    let mut d = amp_idx;
    while d > 0 && bytes.get(d - 1).is_some_and(u8::is_ascii_digit) {
        d -= 1;
    }
    if d == amp_idx || d == 0 || bytes.get(d - 1).copied() != Some(b'-') {
        return None;
    }
    vn.get(d - 1..amp_idx)
}

fn parse_begin_plus_atgc(vn: &str) -> Option<&str> {
    let bytes = vn.as_bytes();
    if bytes.first().copied() != Some(b'+') {
        return None;
    }
    let mut end = 1;
    while bytes.get(end).copied().is_some_and(is_atgc) {
        end += 1;
    }
    if end == 1 {
        return None;
    }
    vn.get(1..end)
}

#[cfg(test)]
fn parse_dup_num_atgc(vn: &str) -> Option<(&str, &str)> {
    parse_dup_num_atgc_compat(vn, false)
}

fn parse_dup_num_atgc_compat(vn: &str, allow_neg: bool) -> Option<(&str, &str)> {
    let bytes = vn.as_bytes();
    let mut i = bytes.len();
    while i > 0 && bytes.get(i - 1).copied().is_some_and(is_atgc) {
        i -= 1;
    }
    if i == bytes.len() || i == 0 || bytes.get(i - 1).copied() != Some(b'>') {
        return None;
    }
    let gt_idx = i - 1;
    let mut d = gt_idx;
    while d > 0 && bytes.get(d - 1).is_some_and(u8::is_ascii_digit) {
        d -= 1;
    }
    if d == gt_idx {
        return None;
    }
    if allow_neg && d > 0 && bytes.get(d - 1).copied() == Some(b'-') {
        d -= 1;
    }
    if d < 4 || bytes.get(d - 4..d) != Some(b"<dup") {
        return None;
    }
    Some((vn.get(d..gt_idx)?, vn.get(i..)?))
}

fn parse_amp_atgc(vn: &str) -> Option<&str> {
    let bytes = vn.as_bytes();
    let mut i = 0;
    while let Some(&b) = bytes.get(i) {
        if b == b'&' && bytes.get(i + 1).copied().is_some_and(is_atgc) {
            let start = i + 1;
            let mut end = start + 1;
            while bytes.get(end).copied().is_some_and(is_atgc) {
                end += 1;
            }
            return vn.get(start..end);
        }
        i += 1;
    }
    None
}

fn parse_hash_atgc(vn: &str) -> Option<&str> {
    let bytes = vn.as_bytes();
    let mut i = 0;
    while let Some(&b) = bytes.get(i) {
        if b == b'#' && bytes.get(i + 1).copied().is_some_and(is_atgc) {
            let start = i + 1;
            let mut end = start + 1;
            while bytes.get(end).copied().is_some_and(is_atgc) {
                end += 1;
            }
            return vn.get(start..end);
        }
        i += 1;
    }
    None
}

fn parse_atgs_amp_atgs_end(vn: &str) -> Option<&str> {
    let bytes = vn.as_bytes();
    let mut i = bytes.len();
    while i > 0 && bytes.get(i - 1).copied().is_some_and(is_atgc) {
        i -= 1;
    }
    if i == bytes.len() || i == 0 || bytes.get(i - 1).copied() != Some(b'&') {
        return None;
    }
    let amp_idx = i - 1;
    let mut d = amp_idx;
    while d > 0 && bytes.get(d - 1).copied().is_some_and(is_atgc) {
        d -= 1;
    }
    if d == amp_idx || d == 0 || bytes.get(d - 1).copied() != Some(b'+') {
        return None;
    }
    vn.get(d - 1..amp_idx)
}

fn strip_caret_digits_end(s: &str) -> &str {
    let bytes = s.as_bytes();
    let mut i = bytes.len();
    while i > 0 && bytes.get(i - 1).is_some_and(u8::is_ascii_digit) {
        i -= 1;
    }
    if i < bytes.len() && i > 0 && bytes.get(i - 1).copied() == Some(b'^') {
        s.get(..i - 1).unwrap_or(s)
    } else {
        s
    }
}

/// Sums every `\^(\d+)` deletion-length segment outside `<...>` symbolic tags in `vn`
/// (`Switch 45`, `CompatProfile::complex_indel_and_lgins_concordance`).
fn sum_caret_digits_outside_angles(vn: &str) -> i32 {
    let bytes = vn.as_bytes();
    let mut i = 0usize;
    let mut in_angles = false;
    let mut total: i32 = 0;
    while let Some(&b) = bytes.get(i) {
        if b == b'<' {
            in_angles = true;
            i += 1;
            continue;
        }
        if b == b'>' {
            in_angles = false;
            i += 1;
            continue;
        }
        if !in_angles && b == b'^' && bytes.get(i + 1).is_some_and(u8::is_ascii_digit) {
            i += 1;
            let mut val: i32 = 0;
            while let Some(&d) = bytes.get(i) {
                if d.is_ascii_digit() {
                    val = val
                        .saturating_mul(10)
                        .saturating_add(i32::from(d.saturating_sub(b'0')));
                    i += 1;
                } else {
                    break;
                }
            }
            total = total.saturating_add(val);
            continue;
        }
        i += 1;
    }
    total
}

/// Appends `s` to `dst` while stripping internal/trailing `\^\d+` deletion-length tokens
/// (outside `<...>`) as well as `^`, `&`, and `#` markers (`Switch 45`).
fn push_stripping_caret_digits_and_markers(dst: &mut String, s: &str) {
    dst.reserve(s.len());
    let bytes = s.as_bytes();
    let mut i = 0usize;
    let mut in_angles = false;
    while i < bytes.len() {
        let Some(&b) = bytes.get(i) else {
            break;
        };
        if b == b'<' {
            in_angles = true;
            dst.push('<');
            i += 1;
            continue;
        }
        if b == b'>' {
            in_angles = false;
            dst.push('>');
            i += 1;
            continue;
        }
        if !in_angles && b == b'^' {
            i += 1;
            while bytes.get(i).is_some_and(u8::is_ascii_digit) {
                i += 1;
            }
            continue;
        }
        if !in_angles && (b == b'&' || b == b'#') {
            i += 1;
            continue;
        }
        if b.is_ascii() {
            dst.push(b as char);
            i += 1;
            continue;
        }
        if let Some(sub) = s.get(i..) {
            if let Some(ch) = sub.chars().next() {
                dst.push(ch);
                i += ch.len_utf8();
                continue;
            }
        }
        i += 1;
    }
}

#[inline]
fn mnp_ctx_did_not_cover(ck: &crate::variations::MnpContextKey, k: usize) -> bool {
    if usize::from(ck.up_len) >= k && k <= crate::variations::MNP_CTX_WINDOW {
        let bit = 1u16.checked_shl((k - 1) as u32).unwrap_or(0);
        (ck.up_cov_mask & bit) == 0
    } else {
        (ck.unwalked_cov_gap as usize) < k
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "reuses caller-hoisted scratch buffers across MNP RIGHT CHECK prefix-subtraction passes"
)]
fn record_mnp_orphan_prefix_subs(
    ck: &crate::variations::MnpContextKey,
    k: usize,
    bkt_cnt: i32,
    right_pos: i32,
    position: i32,
    vn: &str,
    prefix_bytes: &mut Vec<u8>,
    prefix_key: &mut String,
    raw_buf: &mut Vec<u8>,
    up_sub_cnts: &mut indexmap::IndexMap<
        i32,
        indexmap::IndexMap<String, i32, crate::variations::FxBuildHasher>,
        crate::variations::FxBuildHasher,
    >,
) {
    for u in 0..k {
        let alen = usize::from(ck.up_anchor_len.get(u).copied().unwrap_or(0));
        if alen == 0 || alen > u + 1 {
            continue;
        }
        let bit = 1u16.checked_shl(u as u32).unwrap_or(0);
        if (ck.up_anchor_is_ref & bit) != 0 {
            continue;
        }
        let target_p = right_pos.saturating_sub(i32::try_from(u + 1).unwrap_or(i32::MAX));
        prefix_bytes.clear();
        for m in 0..alen {
            if let Some(&pb) = ck.up_seq.get(u - m) {
                prefix_bytes.push(pb);
            }
        }
        format_mnp_key_into(prefix_key, raw_buf, prefix_bytes);
        if !(target_p == position && prefix_key == vn) {
            let pos_map = up_sub_cnts.entry(target_p).or_default();
            if let Some(acc) = pos_map.get_mut(prefix_key.as_str()) {
                *acc = acc.saturating_add(bkt_cnt);
            } else {
                pos_map.insert(prefix_key.clone(), bkt_cnt);
            }
        }
    }
}

/// Shifts `ck` from `right_pos` upstream by `k` (`position = right_pos - k`) when folding a
/// cis `RIGHT CHECK` bucket into `(position, vn)` (`Switch 44`,
/// `CompatProfile::mnp_cis_haplotype_phasing`).
fn shift_mnp_context_key_upstream(
    ck: crate::variations::MnpContextKey,
    k: usize,
    did_not_cover_pos: bool,
    remains_duplex: bool,
) -> crate::variations::MnpContextKey {
    let k_u32 = u32::try_from(k).unwrap_or(u32::MAX);
    let quant_shifted_gap = if did_not_cover_pos {
        0
    } else {
        crate::variations::quantize_mnp_cov_gap(ck.unwalked_cov_gap.saturating_sub(k_u32))
    };
    let self_orient_flags = if remains_duplex {
        ck.self_orient_flags
    } else {
        0
    };
    if !did_not_cover_pos && k <= crate::variations::MNP_CTX_WINDOW && usize::from(ck.up_len) >= k {
        let new_len = usize::from(ck.up_len)
            .saturating_sub(k)
            .min(crate::variations::MNP_CTX_WINDOW);
        let mut up_seq = [0u8; crate::variations::MNP_CTX_WINDOW];
        let mut up_anchor_len = [0u8; crate::variations::MNP_CTX_WINDOW];
        for u in 0..new_len {
            if let (Some(dst), Some(&src)) = (up_seq.get_mut(u), ck.up_seq.get(u + k)) {
                *dst = src;
            }
            if let (Some(dst), Some(&src)) = (up_anchor_len.get_mut(u), ck.up_anchor_len.get(u + k))
            {
                *dst = src;
            }
        }
        crate::variations::MnpContextKey {
            unwalked_cov_gap: quant_shifted_gap,
            up_len: u8::try_from(new_len).unwrap_or(0),
            self_orient_flags,
            up_seq,
            up_hq_mask: ck.up_hq_mask.checked_shr(k_u32).unwrap_or(0),
            up_cov_mask: ck.up_cov_mask.checked_shr(k_u32).unwrap_or(0),
            up_duplex_mask: ck.up_duplex_mask.checked_shr(k_u32).unwrap_or(0),
            up_anchor_len,
            up_anchor_is_ref: ck.up_anchor_is_ref.checked_shr(k_u32).unwrap_or(0),
        }
    } else {
        crate::variations::MnpContextKey {
            unwalked_cov_gap: quant_shifted_gap,
            self_orient_flags,
            ..Default::default()
        }
    }
}

/// Splits `total` into `(fold_part, rem_part)` for `0 < fold_cnt <= total.cnt` with exact
/// remainder conservation (`fold_part + rem_part == total`) across counts, strand/HQ sums,
/// orientation/duplex counts, means, and Welford `(p_m2, q_m2)` (`Switch 44`).
fn split_variation_exact(total: &Variation, fold_cnt: i32) -> (Variation, Variation) {
    if total.cnt <= 0 {
        return (Variation::new(), Variation::new());
    }
    let total_cnt = total.cnt;
    let fold_c = fold_cnt.clamp(0, total_cnt);
    let rem_c = total_cnt.saturating_sub(fold_c);
    let n = i64::from(total_cnt);
    let f = i64::from(fold_c);
    let scale_i32 = |val: i32| -> i32 {
        let v = i64::from(val.max(0));
        ((v.saturating_mul(f).saturating_add(n / 2)) / n).clamp(0, v) as i32
    };

    let (fold_fwd, fold_rev, rem_fwd, rem_rev) =
        if total.fwd >= 0 && total.rev >= 0 && total.fwd.saturating_add(total.rev) == total_cnt {
            let lo = i64::from(fold_c.saturating_sub(total.rev).max(0));
            let hi = i64::from(total.fwd.min(fold_c));
            let ff = ((i64::from(total.fwd).saturating_mul(f).saturating_add(n / 2)) / n)
                .clamp(lo, hi) as i32;
            let fr = fold_c.saturating_sub(ff);
            (
                ff,
                fr,
                total.fwd.saturating_sub(ff),
                total.rev.saturating_sub(fr),
            )
        } else {
            let ff = scale_i32(total.fwd);
            let fr = scale_i32(total.rev);
            (
                ff,
                fr,
                total.fwd.saturating_sub(ff),
                total.rev.saturating_sub(fr),
            )
        };

    let (fold_hi, fold_lo, rem_hi, rem_lo) = if total.hicnt >= 0
        && total.locnt >= 0
        && total.hicnt.saturating_add(total.locnt) == total_cnt
    {
        let lo = i64::from(fold_c.saturating_sub(total.locnt).max(0));
        let hi = i64::from(total.hicnt.min(fold_c));
        let fh = ((i64::from(total.hicnt)
            .saturating_mul(f)
            .saturating_add(n / 2))
            / n)
            .clamp(lo, hi) as i32;
        let fl = fold_c.saturating_sub(fh);
        (
            fh,
            fl,
            total.hicnt.saturating_sub(fh),
            total.locnt.saturating_sub(fl),
        )
    } else {
        let fh = scale_i32(total.hicnt);
        let fl = scale_i32(total.locnt);
        (
            fh,
            fl,
            total.hicnt.saturating_sub(fh),
            total.locnt.saturating_sub(fl),
        )
    };

    let fold_c_u32 = fold_c.max(0) as u32;
    let scale_u32 = |val: u32| -> u32 {
        let v = i64::from(val);
        ((v.saturating_mul(f).saturating_add(n / 2)) / n).clamp(0, v) as u32
    };
    let fold_f1r2 = scale_u32(total.f1r2).min(fold_c_u32);
    let fold_f2r1 = scale_u32(total.f2r1).min(fold_c_u32.saturating_sub(fold_f1r2));
    let fold_extra = scale_i32(total.extracnt).min(fold_c);
    let fold_dup = scale_u32(total.duplex_cnt).min(fold_c_u32);
    let fold_ov = scale_u32(total.overlap_agreed_pairs).min(fold_c_u32);
    let fold_hp1 = scale_u32(total.hp1).min(fold_c_u32);
    let fold_hp2 = scale_u32(total.hp2).min(fold_c_u32.saturating_sub(fold_hp1));
    let (fold_ps, rem_ps) = total.ps.split_proportional(f, n);
    let scale_u64 = |val: u64| -> u64 {
        let v = u128::from(val);
        let f_u = u128::try_from(f.max(0)).unwrap_or(0);
        let n_u = u128::try_from(n.max(1)).unwrap_or(1);
        ((v.saturating_mul(f_u).saturating_add(n_u / 2)) / n_u).min(v) as u64
    };
    let fold_meth_cnt = scale_u64(total.meth_cnt);
    let fold_meth_sum = if fold_meth_cnt == 0 || total.meth_cnt == 0 {
        0
    } else {
        let v = u128::from(total.meth_prob_sum);
        let fc = u128::from(fold_meth_cnt);
        let tc = u128::from(total.meth_cnt);
        (((v.saturating_mul(fc).saturating_add(tc / 2)) / tc).min(v) as u64)
            .min(fold_meth_cnt.saturating_mul(255))
    };

    let total_p_m2 = if total.is_p_exact_valid() {
        Variation::exact_m2_f64(total.cnt, total.p_sum_int, total.p_sq_u128())
    } else {
        total.p_m2
    };
    let total_q_m2 = if total.is_q_exact_valid() {
        Variation::exact_m2_f64(total.cnt, total.q_sum_int, u128::from(total.q_sq_int))
    } else {
        total.q_m2
    };

    let frac = (fold_c as f64) / (total_cnt as f64);
    let fp_mean = total.pmean * frac;
    let fq_mean = total.qmean * frac;
    let fmq_mean = total.mqmean * frac;
    let fnm = total.nm * frac;
    let fp_m2 = (total_p_m2 * frac).max(0.0);
    let fq_m2 = (total_q_m2 * frac).max(0.0);

    let fold_part = Variation {
        cnt: fold_c,
        fwd: fold_fwd,
        rev: fold_rev,
        hicnt: fold_hi,
        locnt: fold_lo,
        extracnt: fold_extra,
        pmean: fp_mean,
        qmean: fq_mean,
        mqmean: fmq_mean,
        nm: fnm,
        p_m2: fp_m2,
        q_m2: fq_m2,
        pstd: total.pstd && fold_c > 1,
        qstd: total.qstd && fold_c > 1,
        pp: total.pp,
        pq: total.pq,
        pre_anchored_dup: total.pre_anchored_dup,
        tile_planted: total.tile_planted,
        weak_unpaired_split_inv: total.weak_unpaired_split_inv,
        long_unpaired_split_inv: total.long_unpaired_split_inv,
        p_int_exact: false,
        q_int_exact: false,
        overlap_agreed_pairs: fold_ov,
        f1r2: fold_f1r2,
        f2r1: fold_f2r1,
        duplex_cnt: fold_dup,
        p_exact_cnt: 0,
        q_exact_cnt: 0,
        p_sum_int: 0,
        p_sq_int: [0, 0],
        q_sum_int: 0,
        q_sq_int: 0,
        hp1: fold_hp1,
        hp2: fold_hp2,
        ps: fold_ps,
        meth_prob_sum: fold_meth_sum,
        meth_cnt: fold_meth_cnt,
    };
    let rem_meth_cnt = total.meth_cnt.saturating_sub(fold_meth_cnt);
    let rem_meth_sum = total
        .meth_prob_sum
        .saturating_sub(fold_meth_sum)
        .min(rem_meth_cnt.saturating_mul(255));
    let rem_part = Variation {
        cnt: rem_c,
        fwd: rem_fwd,
        rev: rem_rev,
        hicnt: rem_hi,
        locnt: rem_lo,
        extracnt: total.extracnt.saturating_sub(fold_extra),
        pmean: (total.pmean - fp_mean).max(0.0),
        qmean: (total.qmean - fq_mean).max(0.0),
        mqmean: (total.mqmean - fmq_mean).max(0.0),
        nm: (total.nm - fnm).max(0.0),
        p_m2: (total_p_m2 - fp_m2).max(0.0),
        q_m2: (total_q_m2 - fq_m2).max(0.0),
        pstd: total.pstd && rem_c > 1,
        qstd: total.qstd && rem_c > 1,
        pp: total.pp,
        pq: total.pq,
        pre_anchored_dup: total.pre_anchored_dup,
        tile_planted: total.tile_planted,
        weak_unpaired_split_inv: total.weak_unpaired_split_inv,
        long_unpaired_split_inv: total.long_unpaired_split_inv,
        p_int_exact: false,
        q_int_exact: false,
        overlap_agreed_pairs: total.overlap_agreed_pairs.saturating_sub(fold_ov),
        f1r2: total.f1r2.saturating_sub(fold_f1r2),
        f2r1: total.f2r1.saturating_sub(fold_f2r1),
        duplex_cnt: total.duplex_cnt.saturating_sub(fold_dup),
        p_exact_cnt: 0,
        q_exact_cnt: 0,
        p_sum_int: 0,
        p_sq_int: [0, 0],
        q_sum_int: 0,
        q_sq_int: 0,
        hp1: total.hp1.saturating_sub(fold_hp1),
        hp2: total.hp2.saturating_sub(fold_hp2),
        ps: rem_ps,
        meth_prob_sum: rem_meth_sum,
        meth_cnt: rem_meth_cnt,
    };
    (fold_part, rem_part)
}

#[cfg(test)]
fn normalize_realignins_tn_into(tn_buf: &mut String, vn: &str) {
    normalize_realignins_tn_into_compat(tn_buf, vn, false);
}

fn normalize_realignins_tn_into_compat(
    tn_buf: &mut String,
    vn: &str,
    strip_internal_caret_digits: bool,
) {
    tn_buf.clear();
    let rest = vn.strip_prefix('+').unwrap_or(vn);
    if strip_internal_caret_digits {
        push_stripping_caret_digits_and_markers(tn_buf, rest);
        return;
    }
    tn_buf.reserve(rest.len());
    for ch in rest.chars() {
        if ch != '&' && ch != '#' {
            tn_buf.push(ch);
        }
    }
    let trimmed_len = strip_caret_digits_end(tn_buf.as_str()).len();
    tn_buf.truncate(trimmed_len);
    tn_buf.retain(|ch| ch != '^');
}

#[cfg(test)]
mod tests {
    use crate::reference::LoadedRegion;
    use regex::Regex;
    use std::sync::LazyLock;

    static BEGIN_MINUS_NUMBER: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"^-(\d+)"));
    static UP_NUMBER_END: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"\^(\d+)$"));
    static MINUS_NUMBER_ATGNC_SV_ATGNC_END: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"^-?\d+\^([ATGNC]+)<...\d+>([ATGNC]+)$"));
    static BEGIN_MINUS_NUMBER_ANY: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"^-(\d+)(.*)"));
    static CARET_ATGNC: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"\^([ATGNC]+)"));
    static MINUS_NUMBER_AMP_ATGCS_END: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"(-\d+)&[ATGC]+$"));

    static BEGIN_PLUS_ATGC: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"^\+([ATGC]+)"));
    static DUP_NUM_ATGC: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"<dup(\d+)>([ATGC]+)$"));
    static AMP_ATGC: LazyLock<Regex> = LazyLock::new(|| crate::util::static_regex(r"&([ATGC]+)"));
    static HASH_ATGC: LazyLock<Regex> = LazyLock::new(|| crate::util::static_regex(r"#([ATGC]+)"));
    static ATGS_AMP_ATGS_END: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"(\+[ATGC]+)&[ATGC]+$"));
    static RE_CARET_DIGITS_END: LazyLock<Regex> =
        LazyLock::new(|| crate::util::static_regex(r"\^\d+$"));

    /// W1.2 fix round 1: merge_sclip must union the SV state (mates, soft
    /// position counts, disc, start/end/mstart/mend min/maxes) exactly like
    /// Java's shared-entry accumulation in CigarParser.addSV (2295-2341).
    #[test]
    fn test_merge_sclip_sv_field_union() {
        use super::{merge_sclip, Sclip};
        use crate::variations::Mate;

        let mate = |ms: i32, me: i32| Mate {
            mate_start: ms,
            mate_end: me,
            ..Mate::new()
        };

        let mut dest = Sclip::new();
        dest.variation.cnt = 3;
        dest.start = 100;
        dest.end = 200;
        dest.mstart = 50;
        dest.mend = 250;
        dest.disc = 1;
        dest.soft.insert(95, 2);
        dest.mates.push(mate(50, 250));
        dest.sequence = Some(b"OLD".to_vec());

        let mut src = Sclip::new();
        src.variation.cnt = 2;
        src.start = 80; // smaller -> wins
        src.end = 300; // larger -> wins
        src.mstart = 40; // smaller -> wins
        src.mend = 400; // larger -> wins
        src.disc = 4;
        src.soft.insert(95, 1); // overlapping key sums
        src.soft.insert(105, 3); // disjoint key unions
        src.mates.push(mate(40, 400));
        src.mates.push(mate(60, 260));

        merge_sclip(&mut dest, src);

        assert_eq!(dest.variation.cnt, 5);
        assert_eq!(dest.start, 80);
        assert_eq!(dest.end, 300);
        assert_eq!(dest.mstart, 40);
        assert_eq!(dest.mend, 400);
        assert_eq!(dest.disc, 5);
        assert_eq!(dest.soft.get(&95), Some(&3));
        assert_eq!(dest.soft.get(&105), Some(&3));
        assert_eq!(dest.mates.len(), 3);
        assert_eq!(dest.mates[0].mate_start, 50); // dest mates stay first
                                                  // merged counts invalidate any cached consensus
        assert!(dest.sequence.is_none());

        // A source entry with no SV data must not clobber accumulated values.
        let mut dest2 = Sclip::new();
        dest2.start = 100;
        dest2.end = 200;
        merge_sclip(&mut dest2, Sclip::new());
        assert_eq!(dest2.start, 100);
        assert_eq!(dest2.end, 200);
    }

    #[test]
    fn test_adjust_mnp() {
        let mut reference = Reference::default();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 100,
        });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 100]);

        let mut var_data = crate::variations::VariationData::default();

        // Add candidate MNP
        var_data
            .mnp
            .entry(50)
            .or_default()
            .insert("T&A".to_string(), 5);

        // Add the MNP to non_insertion_variants
        let mut mnp_var = Variation::new();
        mnp_var.cnt = 5;
        mnp_var.pmean = 250.0; // mean = 50.0
        mnp_var.hicnt = 5;
        mnp_var.fwd = 5;
        var_data
            .non_insertion_variants
            .get_or_put_with(50, crate::variations::VariationMap::new)
            .map
            .insert("T&A".to_string(), mnp_var);

        // Add Left constituent (position 50, "T")
        let mut left_var = Variation::new();
        left_var.cnt = 2;
        left_var.pmean = 2.0; // mean position = 1.0 <= i + 1 (1.0)
        left_var.hicnt = 2;
        left_var.fwd = 2;
        var_data
            .non_insertion_variants
            .get_or_put_with(50, crate::variations::VariationMap::new)
            .map
            .insert("T".to_string(), left_var);

        // Add Right constituent (position 51, "A")
        let mut right_var = Variation::new();
        right_var.cnt = 2;
        right_var.pmean = 2.0;
        right_var.hicnt = 2;
        right_var.fwd = 2;
        var_data
            .non_insertion_variants
            .get_or_put_with(51, crate::variations::VariationMap::new)
            .map
            .insert("A".to_string(), right_var);

        let config = crate::config::Config::default();
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: String::new(),
            amplicon: None,
        };

        adjust_mnp(&reference, "chr1", 100, &region, &config, &mut var_data);

        // Verify MNP count was adjusted (5 + 2 + 2 = 9)
        let updated_mnp = var_data
            .non_insertion_variants
            .get(&50)
            .unwrap()
            .map
            .get("T&A")
            .unwrap();
        assert_eq!(updated_mnp.cnt, 9);
        assert_eq!(updated_mnp.fwd, 9);

        // Verify constituents were removed
        assert!(!var_data
            .non_insertion_variants
            .get(&50)
            .unwrap()
            .map
            .contains_key("T"));
        assert!(!var_data
            .non_insertion_variants
            .get(&51)
            .unwrap()
            .map
            .contains_key("A"));
    }

    /// Build a minimal fixture: MNP "C&T" (mnt = "CT") at position 50 plus an
    /// unused 3' soft clip at the same position whose consensus is `conseq`.
    fn mnp_sclip3_fixture(conseq: Option<&[u8]>) -> (Reference, crate::variations::VariationData) {
        let mut reference = Reference::default();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 100,
        });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 100]);

        let mut var_data = crate::variations::VariationData::default();

        var_data
            .mnp
            .entry(50)
            .or_default()
            .insert("C&T".to_string(), 1);

        let mut mnp_var = Variation::new();
        mnp_var.cnt = 1;
        mnp_var.hicnt = 1;
        var_data
            .non_insertion_variants
            .get_or_put_with(50, crate::variations::VariationMap::new)
            .map
            .insert("C&T".to_string(), mnp_var);

        if let Some(seq) = conseq {
            let mut sc = Sclip::new();
            sc.variation.cnt = 2;
            sc.sequence = Some(seq.to_vec());
            var_data.soft_clips_3_end.insert(50, sc);
        }

        (reference, var_data)
    }

    fn adjust_mnp_on(var_data: &mut crate::variations::VariationData, reference: &Reference) {
        let config = crate::config::Config::default();
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: String::new(),
            amplicon: None,
        };
        adjust_mnp(reference, "chr1", 100, &region, &config, var_data);
    }

    /// Ports the marking rule of `VariationRealigner.java:346-357`: when a 3'
    /// soft clip's consensus starts with the MNP description (`mnt`) and either
    /// has no remainder or the remainder matches the reference (`ismatchref`),
    /// adjustMNP folds the clip into the variant and marks it `used`, so that
    /// realigndel skips it. Regression for DIVERGENCES.md Category 5
    /// (threeIndels chr20:62358591).
    #[test]
    fn test_adjust_mnp_marks_3p_sclip_used() {
        // Exact-length consensus ("CT" == mnt): ismatchref arm short-circuits.
        let (reference, mut var_data) = mnp_sclip3_fixture(Some(b"CT"));
        adjust_mnp_on(&mut var_data, &reference);
        let sc = var_data.soft_clips_3_end.get(&50).unwrap();
        assert!(sc.used, "exact-length matching consensus must mark used");
        let vref = var_data
            .non_insertion_variants
            .get(&50)
            .unwrap()
            .map
            .get("C&T")
            .unwrap();
        assert_eq!(vref.cnt, 3, "clip reads must be folded into the variant");

        // Longer consensus whose remainder matches reference (all 'A').
        let (reference, mut var_data) = mnp_sclip3_fixture(Some(b"CTAAAA"));
        adjust_mnp_on(&mut var_data, &reference);
        assert!(var_data.soft_clips_3_end.get(&50).unwrap().used);
        let vref = var_data
            .non_insertion_variants
            .get(&50)
            .unwrap()
            .map
            .get("C&T")
            .unwrap();
        assert_eq!(vref.cnt, 3, "remainder-match must also fold clip counts");

        // Consensus not starting with mnt must stay unused.
        let (reference, mut var_data) = mnp_sclip3_fixture(Some(b"AA"));
        adjust_mnp_on(&mut var_data, &reference);
        let sc = var_data.soft_clips_3_end.get(&50).unwrap();
        assert!(!sc.used);
        let vref = var_data
            .non_insertion_variants
            .get(&50)
            .unwrap()
            .map
            .get("C&T")
            .unwrap();
        assert_eq!(vref.cnt, 1, "no folding when consensus does not match");

        // Consensus starting with mnt but whose remainder mismatches the
        // all-'A' reference must stay unused too (ismatchref fails).
        let (reference, mut var_data) = mnp_sclip3_fixture(Some(b"CTTTTT"));
        adjust_mnp_on(&mut var_data, &reference);
        let sc = var_data.soft_clips_3_end.get(&50).unwrap();
        assert!(!sc.used, "non-matching remainder must not mark used");
        let vref = var_data
            .non_insertion_variants
            .get(&50)
            .unwrap()
            .map
            .get("C&T")
            .unwrap();
        assert_eq!(vref.cnt, 1, "no folding when remainder mismatches");
    }

    #[test]
    fn test_adj_snv() {
        let mut reference = Reference::default();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 100,
        });
        let mut ref_seq = vec![b'A'; 100];
        ref_seq[48] = b'C'; // position 49 (1-based index) is C
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);

        let mut var_data = crate::variations::VariationData::default();

        // Add soft clip 5' at position 50 (1-based index)
        let mut sc = Sclip::new();
        sc.variation.cnt = 3;
        sc.variation.fwd = 3;
        sc.sequence = Some(b"C".to_vec()); // length <= 5
        var_data.soft_clips_5_end.insert(50, sc);

        // Add SNV candidate bp ("C") at position 49 (position - 1)
        let mut snv = Variation::new();
        snv.cnt = 2;
        snv.fwd = 2;
        var_data
            .non_insertion_variants
            .get_or_put_with(49, crate::variations::VariationMap::new)
            .map
            .insert("C".to_string(), snv);

        let config = crate::config::Config::default();

        adj_snv(&reference, "chr1", &config, &mut var_data);

        // Verify count adjusted (2 + 3 = 5)
        let updated_snv = var_data
            .non_insertion_variants
            .get(&49)
            .unwrap()
            .map
            .get("C")
            .unwrap();
        assert_eq!(updated_snv.cnt, 5);

        // Verify soft clip is marked used
        assert!(var_data.soft_clips_5_end.get(&50).unwrap().used);
    }
    use super::*;

    #[test]
    fn test_ismatch() {
        assert!(is_match(b"ATGC", b"ATGC", 1, 3));
        assert!(is_match(b"ATGCATGCAT", b"ATGCATGCAC", 1, 3));
        assert!(!is_match(b"ATGCATGCAT", b"ATGCATGCCC", 1, 3));
        assert!(is_match(b"ATGC", b"CGTA", -1, 3));
        assert!(is_match(b"ATGC", b"C#G^TA", -1, 3));
    }

    #[test]
    fn test_ismatchref() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 10,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), b"ATGCATGCAT".to_vec());

        assert!(is_match_ref(b"ATG", &reference, "chr1", 1, 1, 3));
        assert!(is_match_ref(b"ATGCATGCAC", &reference, "chr1", 1, 1, 3));
        assert!(!is_match_ref(b"ATGCATGCCC", &reference, "chr1", 1, 1, 3));
        assert!(is_match_ref(b"TGC", &reference, "chr1", 8, -1, 3));
    }

    #[test]
    fn test_findbp() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        reference.reference_sequences.insert(
            "chr1".to_string(),
            b"ATGCATGCATGCATGCATGCATGCATGCAT".to_vec(),
        );

        let bp = find_bp(b"ATGCATGCAT", 1, &reference, 1, "chr1", 50, 30);
        assert_eq!(bp, 1);
    }

    #[test]
    fn test_findbi() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        reference.reference_sequences.insert(
            "chr1".to_string(),
            b"ATGCATGCATGCATGCATGCATGCATGCAT".to_vec(),
        );

        let bi = find_bi(b"AAAAAAATGCATGCATGC", 5, &reference, 1, "chr1", 30);
        assert_eq!(bi.base_insert, 4);
        assert_eq!(bi.insertion_sequence, "AAAAAA");
    }

    #[test]
    fn test_findmm() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        reference.reference_sequences.insert(
            "chr1".to_string(),
            b"ATGCATGCATGCATGCATGCATGCATGCAT".to_vec(),
        );

        let mut soft_clips_5_end = BTreeMap::new();
        let res5 = find_mm5(&reference, "chr1", 4, b"ATGG", &mut soft_clips_5_end);
        assert_eq!(res5.mismatches.len(), 1);
        assert_eq!(res5.mismatches[0].mismatch_sequence, "G");
        assert_eq!(res5.mismatches[0].mismatch_position, 4);

        let mut soft_clips_3_end = BTreeMap::new();
        let res3 = find_mm3(&reference, "chr1", 1, b"ATG", &mut soft_clips_3_end);
        assert_eq!(res3.mismatches.len(), 0);
    }

    #[test]
    fn test_realigndel() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        reference.reference_sequences.insert(
            "chr1".to_string(),
            b"AAAAAAAAATGCTTAAAAAAAAAAAAAAA".to_vec(),
        );

        let mut position_to_deletion_count = BTreeMap::new();
        let mut del_map = rustc_hash::FxHashMap::default();
        del_map.insert("-3".to_string(), 5);
        position_to_deletion_count.insert(10, del_map);

        let mut non_insertion_variants = crate::javamap::JavaHashMap::new();

        let mut map11 = VariationMap::new();
        map11.map.insert(
            "T".to_string(),
            crate::variations::Variation {
                cnt: 4,
                qmean: 100.0,
                pmean: 12.0,
                ..Default::default()
            },
        );
        non_insertion_variants.insert(11, map11);

        let mut map10 = VariationMap::new();
        map10.map.insert(
            "-3".to_string(),
            crate::variations::Variation {
                cnt: 5,
                qmean: 120.0,
                pmean: 50.0,
                ..Default::default()
            },
        );
        non_insertion_variants.insert(10, map10);

        let mut ref_coverage = rustc_hash::FxHashMap::default();
        ref_coverage.insert(10, 10);
        ref_coverage.insert(11, 10);

        let mut soft_clips_5_end = BTreeMap::new();
        let mut soft_clips_3_end = BTreeMap::new();

        let config = crate::config::Config::default();

        realigndel(
            None,
            &position_to_deletion_count,
            &reference,
            "chr1",
            30,
            &config,
            &mut non_insertion_variants,
            &mut ref_coverage,
            &mut soft_clips_5_end,
            &mut soft_clips_3_end,
            100,
        );

        // Verification:
        // Variant at 11 should be removed (since swap_remove is used and it was the only variant, entry is removed from map)
        assert!(!non_insertion_variants.contains_key(&11));

        // Variant "-3" at 10 should have its count increased from 5 to 9 (5 + 4)
        let entry10 = non_insertion_variants.get(&10).unwrap();
        let var10 = entry10.map.get("-3").unwrap();
        assert_eq!(var10.cnt, 9);
    }

    #[test]
    fn test_realignins() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        // Position 10: T, others A
        reference.reference_sequences.insert(
            "chr1".to_string(),
            b"AAAAAAAAATAAAAAAAAAAAAAAAAAAAA".to_vec(),
        );

        let mut position_to_insertion_count = BTreeMap::new();
        let mut ins_map = rustc_hash::FxHashMap::default();
        ins_map.insert("+C".to_string(), 5);
        position_to_insertion_count.insert(10, ins_map);

        let mut insertion_variants = crate::javamap::JavaHashMap::new();
        let mut map10_ins = VariationMap::new();
        map10_ins.map.insert(
            "+C".to_string(),
            crate::variations::Variation {
                cnt: 5,
                qmean: 120.0,
                pmean: 50.0,
                ..Default::default()
            },
        );
        insertion_variants.insert(10, map10_ins);

        let mut non_insertion_variants = crate::javamap::JavaHashMap::new();
        let mut map10_non = VariationMap::new();
        map10_non.map.insert(
            "C".to_string(),
            crate::variations::Variation {
                cnt: 4,
                qmean: 100.0,
                pmean: 12.0,
                ..Default::default()
            },
        );
        non_insertion_variants.insert(10, map10_non);

        let mut ref_coverage = rustc_hash::FxHashMap::default();
        ref_coverage.insert(10, 10);

        let mut soft_clips_5_end = BTreeMap::new();
        let mut soft_clips_3_end = BTreeMap::new();

        let config = crate::config::Config::default();

        realignins(
            None,
            &position_to_insertion_count,
            &reference,
            "chr1",
            30,
            &config,
            &mut insertion_variants,
            &mut non_insertion_variants,
            &mut ref_coverage,
            &mut soft_clips_5_end,
            &mut soft_clips_3_end,
            100,
        );

        // Verification:
        // Variant at 10 (mismatch "C") should be removed
        assert!(!non_insertion_variants.contains_key(&10));

        // Variant "+C" at 10 should have its count increased from 5 to 9 (5 + 4)
        let entry10 = insertion_variants.get(&10).unwrap();
        let var10 = entry10.map.get("+C").unwrap();
        assert_eq!(var10.cnt, 9);
    }

    #[test]
    fn test_lgdel() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        let mut ref_seq = vec![b'A'; 100];
        let seq = b"ACGTACGTACGTACGTA";
        ref_seq[9..26].copy_from_slice(seq);
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);
        reference.seed.insert(seq.to_vec(), vec![10]);

        let mut soft_clips_5_end = BTreeMap::new();
        let mut sc = Sclip::new();
        sc.variation.cnt = 5;
        let mut seq_rev = seq.to_vec();
        seq_rev.reverse();
        sc.sequence = Some(seq_rev);
        soft_clips_5_end.insert(50, sc);

        let mut non_insertion_variants = crate::javamap::JavaHashMap::new();
        let mut insertion_variants = crate::javamap::JavaHashMap::new();
        let mut ref_coverage = rustc_hash::FxHashMap::default();
        ref_coverage.insert(50, 10);
        let mut soft_clips_3_end = BTreeMap::new();

        let mut svfdel = Vec::new();
        let mut svrdel = Vec::new();
        let mut splice = rustc_hash::FxHashSet::default();

        let config = crate::config::Config::default();
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: String::new(),
            amplicon: None,
        };

        realignlgdel(
            None,
            &mut reference,
            "chr1",
            100,
            &region,
            &config,
            &mut non_insertion_variants,
            &mut insertion_variants,
            &mut ref_coverage,
            &mut soft_clips_5_end,
            &mut soft_clips_3_end,
            100,
            &mut svfdel,
            &mut svrdel,
            &mut splice,
        );

        // Verification:
        // Variant "-23" should be created at position 27
        let entry = non_insertion_variants.get(&27);
        assert!(entry.is_some(), "Variant map at 27 must be created");
        let var = entry.unwrap().map.get("-23");
        assert!(var.is_some(), "Deletion -23 must be created");
        assert_eq!(var.unwrap().cnt, 5);

        // Softclip 50 should be marked as used
        assert!(soft_clips_5_end.get(&50).unwrap().used);
    }

    #[test]
    fn test_lgins() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        let mut ref_seq = vec![b'A'; 100];
        let seq = b"ACGTACGTACGTACGTA";
        ref_seq[69..86].copy_from_slice(seq);
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);
        reference.seed.insert(seq.to_vec(), vec![70]);

        let mut soft_clips_5_end = BTreeMap::new();
        let mut sc = Sclip::new();
        sc.variation.cnt = 5;
        let mut seq_rev = seq.to_vec();
        seq_rev.reverse();
        sc.sequence = Some(seq_rev);
        soft_clips_5_end.insert(50, sc);

        let mut non_insertion_variants = crate::javamap::JavaHashMap::new();
        let mut insertion_variants = crate::javamap::JavaHashMap::new();
        let mut ref_coverage = rustc_hash::FxHashMap::default();
        ref_coverage.insert(50, 10);
        let mut soft_clips_3_end = BTreeMap::new();

        let mut svfdup = Vec::new();
        let mut svrdup = Vec::new();
        let mut splice = rustc_hash::FxHashSet::default();

        let config = crate::config::Config::default();
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: String::new(),
            amplicon: None,
        };

        realignlgins(
            None,
            &mut reference,
            "chr1",
            100,
            &region,
            &config,
            &mut non_insertion_variants,
            &mut insertion_variants,
            &mut ref_coverage,
            &mut soft_clips_5_end,
            &mut soft_clips_3_end,
            100,
            &mut svfdup,
            &mut svrdup,
            &mut splice,
        );

        // Verification: Softclip should be used
        assert!(soft_clips_5_end.get(&50).unwrap().used);
        assert!(
            !insertion_variants.is_empty(),
            "Insertion variants must be created"
        );
    }

    #[test]
    fn test_realigndel_softclip_ratio_uses_java_integer_division() {
        // ports VariationRealigner.java:561, 587:
        // `if (dcnt <= 2 && tv.varsCount / dcnt > 5) continue;`
        // 1. For dcnt = 2 and varsCount = 11, 11 / 2 == 5 (not > 5) -> rescued.
        // 2. For dcnt = 2 and varsCount = 12, 12 / 2 == 6 > 5 -> skipped.
        // 3. For dcnt = 0, checked_div returns None -> skipped without panic (AGENTS.md §9).
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        // 1..=9: 'A', 10..=12: 'T' (deleted -3 at p=10), 13..=30: 'C'
        let mut ref_seq = vec![b'A'; 9];
        ref_seq.extend_from_slice(b"TTT");
        ref_seq.extend_from_slice(&[b'C'; 18]);
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);
        let config = crate::config::Config::default();

        // Sub-case 1: cnt = 11, dcnt = 2 -> 11 / 2 == 5 (not > 5) -> rescued
        {
            let mut position_to_deletion_count = BTreeMap::new();
            let mut del_map = rustc_hash::FxHashMap::default();
            del_map.insert("-3".to_string(), 2);
            position_to_deletion_count.insert(10, del_map);

            let mut non_insertion_variants = crate::javamap::JavaHashMap::new();
            let mut map10 = VariationMap::new();
            map10.map.insert(
                "-3".to_string(),
                crate::variations::Variation {
                    cnt: 2,
                    qmean: 60.0,
                    pmean: 20.0,
                    ..Default::default()
                },
            );
            non_insertion_variants.insert(10, map10);

            let mut ref_coverage = rustc_hash::FxHashMap::default();
            ref_coverage.insert(10, 20);

            let mut soft_clips_5_end = BTreeMap::new();
            let mut sc5 = Sclip::new();
            sc5.variation.cnt = 11;
            sc5.sequence = Some(b"AAAAAA".to_vec());
            soft_clips_5_end.insert(13, sc5);

            let mut soft_clips_3_end = BTreeMap::new();
            let mut sc3 = Sclip::new();
            sc3.variation.cnt = 11;
            sc3.sequence = Some(b"CCCCCC".to_vec());
            soft_clips_3_end.insert(10, sc3);

            realigndel(
                None,
                &position_to_deletion_count,
                &reference,
                "chr1",
                30,
                &config,
                &mut non_insertion_variants,
                &mut ref_coverage,
                &mut soft_clips_5_end,
                &mut soft_clips_3_end,
                100,
            );

            assert!(
                soft_clips_5_end.get(&13).unwrap().used,
                "5' softclip with cnt=11, dcnt=2 has 11/2 == 5 (not > 5) and must be rescued"
            );
            assert!(
                soft_clips_3_end.get(&10).unwrap().used,
                "3' softclip with cnt=11, dcnt=2 has 11/2 == 5 (not > 5) and must be rescued"
            );
            let var10 = non_insertion_variants
                .get(&10)
                .unwrap()
                .map
                .get("-3")
                .unwrap();
            assert_eq!(var10.cnt, 2 + 11 + 11);
        }

        // Sub-case 2: cnt = 12, dcnt = 2 -> 12 / 2 == 6 > 5 -> skipped
        // Sub-case 3: cnt = 4, dcnt = 0 -> checked_div is None -> skipped without panic
        for (dcnt, clip_cnt) in [(2, 12), (0, 4)] {
            let mut position_to_deletion_count = BTreeMap::new();
            let mut del_map = rustc_hash::FxHashMap::default();
            del_map.insert("-3".to_string(), dcnt);
            position_to_deletion_count.insert(10, del_map);

            let mut non_insertion_variants = crate::javamap::JavaHashMap::new();
            let mut map10 = VariationMap::new();
            map10.map.insert(
                "-3".to_string(),
                crate::variations::Variation {
                    cnt: 2,
                    qmean: 60.0,
                    pmean: 20.0,
                    ..Default::default()
                },
            );
            non_insertion_variants.insert(10, map10);

            let mut ref_coverage = rustc_hash::FxHashMap::default();
            ref_coverage.insert(10, 20);

            let mut soft_clips_5_end = BTreeMap::new();
            let mut sc5 = Sclip::new();
            sc5.variation.cnt = clip_cnt;
            sc5.sequence = Some(b"AAAAAA".to_vec());
            soft_clips_5_end.insert(13, sc5);

            let mut soft_clips_3_end = BTreeMap::new();
            let mut sc3 = Sclip::new();
            sc3.variation.cnt = clip_cnt;
            sc3.sequence = Some(b"CCCCCC".to_vec());
            soft_clips_3_end.insert(10, sc3);

            realigndel(
                None,
                &position_to_deletion_count,
                &reference,
                "chr1",
                30,
                &config,
                &mut non_insertion_variants,
                &mut ref_coverage,
                &mut soft_clips_5_end,
                &mut soft_clips_3_end,
                100,
            );

            assert!(!soft_clips_5_end.get(&13).unwrap().used);
            assert!(!soft_clips_3_end.get(&10).unwrap().used);
            let var10 = non_insertion_variants
                .get(&10)
                .unwrap()
                .map
                .get("-3")
                .unwrap();
            assert_eq!(var10.cnt, 2);
        }
    }

    #[test]
    fn test_lgdel_dellen_zero_includes_extra_len_in_variant_key() {
        // ports VariationRealigner.java:1078-1079:
        // `dellen -= EXTRA.length();`
        // `gt = dellen == 0 ? "-" + EXTRA.length() + "^" + EXTRA : "-" + dellen + "&" + EXTRA;`
        // Reachable when `p - bp_initial == 16` (passes `p - bp > 15` at :1028),
        // `bp++` makes `dellen = p - bp = 15`, and `findMatch` returns a 15-bp
        // `EXTRA` (`ii = 15`), yielding `dellen == 0`.
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 100,
            });
        let mut ref_seq = vec![b'A'; 100];
        let seed_seq = b"ACGTACGTACGTACGTA"; // 17 bp placed at 1-based 28..=44
        ref_seq[27..44].copy_from_slice(seed_seq);
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);
        reference.seed.insert(seed_seq.to_vec(), vec![28]);

        // 5' softclip at p = 60 with cnt = 5.
        // Forward orientation (seq_vec after reverse in find_match with dir=-1):
        // 17-bp seed_seq (matching 28..=44) + 15-bp EXTRA of 'C's (mismatching 'A's at 45..=59).
        // Initial bp in find_match = 28 + 32 - 0 - 1 = 59.
        // At ii = 15: bp_mut = 59 - 15 = 44, sseq = seed_seq (matches 28..=44),
        // EXTRA = "CCCCCCCCCCCCCCC" (len 15).
        // In realignlgdel: p - bp = 60 - 44 = 16 > 15; bp++ -> 45;
        // dellen = 60 - 45 = 15; dellen -= 15 -> 0.
        let extra_15 = b"CCCCCCCCCCCCCCC";
        let mut forward_clip = seed_seq.to_vec();
        forward_clip.extend_from_slice(extra_15);
        let mut sc_seq = forward_clip;
        sc_seq.reverse(); // stored reversed in 5' Sclip

        let mut soft_clips_5_end = BTreeMap::new();
        let mut sc = Sclip::new();
        sc.variation.cnt = 5;
        sc.sequence = Some(sc_seq);
        soft_clips_5_end.insert(60, sc);

        let mut non_insertion_variants = crate::javamap::JavaHashMap::new();
        let mut insertion_variants = crate::javamap::JavaHashMap::new();
        let mut ref_coverage = rustc_hash::FxHashMap::default();
        ref_coverage.insert(60, 10);
        let mut soft_clips_3_end = BTreeMap::new();
        let mut svfdel = Vec::new();
        let mut svrdel = Vec::new();
        let mut splice = rustc_hash::FxHashSet::default();

        let mut config = crate::config::Config::default();
        config.indel_size = 5; // ensure find_bp returns 0 so find_match runs
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: String::new(),
            amplicon: None,
        };

        realignlgdel(
            None,
            &mut reference,
            "chr1",
            100,
            &region,
            &config,
            &mut non_insertion_variants,
            &mut insertion_variants,
            &mut ref_coverage,
            &mut soft_clips_5_end,
            &mut soft_clips_3_end,
            100,
            &mut svfdel,
            &mut svrdel,
            &mut splice,
        );

        let entry45 = non_insertion_variants
            .get(&45)
            .expect("variant at bp=45 must be created");
        assert!(
            entry45.map.contains_key("-15^CCCCCCCCCCCCCCC"),
            "expected Java key '-15^CCCCCCCCCCCCCCC', got keys: {:?}",
            entry45.map.keys().collect::<Vec<_>>()
        );
    }

    /// Mid-query failure must skip the whole BAM, exactly like the old
    /// `query_region`-Vec path (which failed atomically before any record
    /// from that BAM was counted). Without the counter snapshot, the
    /// spanning reads counted before the failure flip the result from true
    /// to false and change downstream deletion realignment.
    #[test]
    fn no_passing_reads_midquery_failure_skips_whole_bam() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::op::Kind;
        use noodles::sam::alignment::record::cigar::Op;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::record_buf::RecordBuf;

        fn record_buf(
            name: &str,
            start: usize,
            cigar_ops: &[(usize, Kind)],
            seq: Vec<u8>,
        ) -> RecordBuf {
            let cigar: Cigar = cigar_ops
                .iter()
                .map(|&(len, kind)| Op::new(kind, len))
                .collect();
            let quals = vec![40u8; seq.len()];
            RecordBuf::builder()
                .set_name(name)
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start).unwrap())
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(quals.into())
                .build()
        }

        fn write_indexed_bam(path: &std::path::Path, recs: &[RecordBuf]) {
            use noodles::bam::bai;
            use noodles::csi::binning_index::index::reference_sequence::{
                bin::Chunk, index::LinearIndex,
            };
            use noodles::csi::binning_index::Indexer;
            use noodles::sam::alignment::io::Write as _;
            use noodles::sam::header::record::value::{
                map::ReferenceSequence as RefSeqMap, Map as HeaderMap,
            };
            use noodles::sam::Header;
            let rs = HeaderMap::<RefSeqMap>::builder()
                .set_length(10000usize.try_into().unwrap())
                .build()
                .unwrap();
            let hd = Header::builder().add_reference_sequence("chr1", rs).build();
            let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());
            let mut w = noodles::bam::io::Writer::from(bgzf);
            w.write_alignment_header(&hd).unwrap();
            let mut indexer = Indexer::<LinearIndex>::new(14, 5).expect("valid index parameters");
            for rec in recs {
                let start = w.get_ref().virtual_position();
                w.write_alignment_record(&hd, rec).unwrap();
                let end = w.get_ref().virtual_position();
                let s = rec.alignment_start().expect("aligned record");
                let e =
                    Position::new(s.get() + rec.cigar().alignment_span()).unwrap_or(Position::MIN);
                indexer
                    .add_record(Some((0, s, e, true)), Chunk::new(start, end))
                    .map_err(std::io::Error::other)
                    .unwrap();
            }
            w.try_finish().unwrap();
            let mut bai_path = std::path::PathBuf::from(path);
            bai_path.set_extension("bam.bai");
            bai::io::Writer::new(std::fs::File::create(&bai_path).unwrap())
                .write_index(&indexer.build(1))
                .unwrap();
        }

        let dir = tempfile::TempDir::new().unwrap();
        let bam_path = dir.path().join("span.bam");
        // 3000 spanning reads (start 50, 100M) over [100,110]: ~450 KB
        // uncompressed across several BGZF blocks, so truncating at 1/2
        // keeps the header block intact while a later record read fails.
        let recs: Vec<RecordBuf> = (0..3000)
            .map(|i| {
                record_buf(
                    &format!("s{i:05}"),
                    50,
                    &[(100, Kind::Match)],
                    vec![b'A'; 100],
                )
            })
            .collect();
        write_indexed_bam(&bam_path, &recs);
        let bam = bam_path.to_string_lossy().into_owned();
        let config = crate::config::Config::default();

        // Intact: spanning reads exist -> passing reads found.
        assert!(
            !super::no_passing_reads("chr1", 100, 110, std::slice::from_ref(&bam), &config),
            "intact BAM has spanning reads"
        );

        // Truncate mid-stream (index copied over, chunks point past EOF).
        let trunc_path = dir.path().join("trunc.bam");
        std::fs::copy(&bam_path, &trunc_path).unwrap();
        std::fs::copy(
            bam_path.with_extension("bam.bai"),
            trunc_path.with_extension("bam.bai"),
        )
        .unwrap();
        {
            let len = std::fs::metadata(&trunc_path).unwrap().len();
            let f = std::fs::OpenOptions::new()
                .write(true)
                .open(&trunc_path)
                .unwrap();
            f.set_len(len / 2).unwrap();
        }
        let trunc = trunc_path.to_string_lossy().into_owned();

        // Old Vec-path premise: the truncated query fails atomically.
        assert!(
            crate::bam::query_region(
                std::path::Path::new(&trunc),
                "chr1",
                crate::types::Pos0(99),
                crate::types::Pos0(110),
                &config,
            )
            .is_err(),
            "truncated BAM must fail the Vec path"
        );

        // Fixed streaming path: the failed BAM is skipped whole, matching
        // the old atomic behavior (pre-fix this returned false from the
        // retained spanning-read prefix).
        assert!(
            super::no_passing_reads("chr1", 100, 110, &[trunc], &config),
            "mid-query failure must skip the whole BAM"
        );
    }

    #[test]
    fn test_dup_ins3_flank_substring_offset_matches_java_substr() {
        // Bug F (`VariationRealigner.java:744-746`):
        // `if (ins3.length() > Configuration.SVFLANK) { sanpseq = substr(ins3, Configuration.SVFLANK - ins3.length()); }`
        // Because `SVFLANK - ins3.length() < 0`, `Utils.substr(ins3, neg)` starts at
        // `ins3.length() + (SVFLANK - ins3.length()) == SVFLANK` (50), matching
        // `super::substr(ins3, 50 - ins3.len() as isize, None)`.
        let sv_flank = 50usize;
        let ins3 = "A".repeat(50) + &"C".repeat(35) + &"G".repeat(40);
        let java_substr = super::substr(
            ins3.as_bytes(),
            (sv_flank as isize) - (ins3.len() as isize),
            ins3.len() as isize,
        );
        assert_eq!(java_substr, &ins3.as_bytes()[sv_flank..]);

        // Also exercise `realignins` directly on a `<dup100>` variant with `ins3.len() = 55 > 50`:
        // `ins3` has 50 'A's followed by "CAAAA", so `sanpseq = ins3[50..]` starts with 'C' at
        // `p3 + 1 = 253` (where `p = 100`, `insert = "AT"`, `dup_len = 100`, `ins3.len() = 55`,
        // `inslen = 157`, `p3 = 100 + 157 - 55 + 50 = 252`). With `start_idx = 50`, `find_mm3`
        // detects the 'C' mismatch at pos 253 and `realignins` absorbs `non_insertion_variants[253]["C"]`
        // into `insertion_variants[100][vn]`.
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 500,
            });
        reference.region_sequences.push(vec![b'A'; 500]);

        let ins3_dup = format!("{}CAAAA", "A".repeat(50));
        let vn = format!("+AT<dup100>{}", ins3_dup);
        let mut pos_to_ins = std::collections::BTreeMap::new();
        let mut inner = rustc_hash::FxHashMap::default();
        inner.insert(vn.clone(), 3);
        pos_to_ins.insert(100, inner);

        let mut insertion_variants = crate::javamap::JavaHashMap::new();
        let ins_v = super::get_variation(&mut insertion_variants, 100, &vn);
        ins_v.cnt = 3;
        ins_v.qmean = 90.0;
        ins_v.pmean = 30.0;

        let mut non_insertion_variants = crate::javamap::JavaHashMap::new();
        let snv = super::get_variation(&mut non_insertion_variants, 253, "C");
        snv.cnt = 1;
        snv.qmean = 35.0;
        snv.pmean = 2.0;

        let mut ref_coverage = rustc_hash::FxHashMap::default();
        let mut sc5 = std::collections::BTreeMap::new();
        let mut sc3 = std::collections::BTreeMap::new();
        let config = crate::config::Config::default();

        super::realignins(
            None,
            &pos_to_ins,
            &reference,
            "chr1",
            500,
            &config,
            &mut insertion_variants,
            &mut non_insertion_variants,
            &mut ref_coverage,
            &mut sc5,
            &mut sc3,
            100,
        );

        let updated_cnt = insertion_variants
            .get(&100)
            .and_then(|m| m.map.get(&vn))
            .map(|v| v.cnt)
            .unwrap_or(0);
        assert_eq!(
            updated_cnt, 4,
            "realignins must absorb the 3' flank mismatch at pos 253 when sanpseq starts at offset 50"
        );
        assert!(
            !non_insertion_variants.contains_key(&253),
            "absorbed mismatch at pos 253 must be removed from non_insertion_variants"
        );
    }

    #[test]
    fn test_ensure_reference_loaded_appends_secondary_region_and_populates_seeds() {
        // Ports VariationRealigner.java:149, 250, 916, 1020:
        // When `realignlgdel` or `realignlgins` loads an out-of-window mate region,
        // Java calls `ReferenceResource.getReference(modifiedRegion, maxReadLength, ...)`
        // which appends a second `LoadedRegion` (preserving the primary region's bounds)
        // and populates `reference.seed` for the newly loaded interval.
        let dir = tempfile::tempdir().unwrap();
        let fasta_path = dir.path().join("vr_ensure_ref.fa");
        let fai_path = dir.path().join("vr_ensure_ref.fa.fai");
        let seq_line = format!("{}{}\n", "A".repeat(350), "CGTACGTACGTACGTAC".repeat(15));
        let chr_len = seq_line.trim().len();
        std::fs::write(&fasta_path, format!(">chr1\n{}", seq_line)).unwrap();
        std::fs::write(
            &fai_path,
            format!("chr1\t{}\t6\t{}\t{}\n", chr_len, chr_len, chr_len + 1),
        )
        .unwrap();

        let mut config = crate::config::Config::default();
        config.reference = fasta_path.to_string_lossy().into_owned();

        let mut reference = crate::reference::Reference::new();
        let primary_region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(100),
            gene: String::new(),
            amplicon: None,
        };
        let mut chr_lengths = std::collections::HashMap::new();
        chr_lengths.insert("chr1".to_string(), chr_len);
        crate::reference::get_reference(&primary_region, 50, &chr_lengths, &config, &mut reference)
            .unwrap();
        assert_eq!(reference.loaded_regions.len(), 1);
        let primary_bounds = (
            reference.loaded_regions[0].sequence_start,
            reference.loaded_regions[0].sequence_end,
        );

        super::ensure_reference_loaded(
            &mut reference,
            "chr1",
            400,
            450,
            50,
            chr_len as u32,
            &config,
        )
        .unwrap();

        assert_eq!(
            reference.loaded_regions.len(),
            2,
            "ensure_reference_loaded must append a secondary LoadedRegion via get_reference rather than overwriting loaded_regions[0]"
        );
        assert_eq!(
            (
                reference.loaded_regions[0].sequence_start,
                reference.loaded_regions[0].sequence_end
            ),
            primary_bounds,
            "primary LoadedRegion bounds must be preserved"
        );
    }

    #[test]
    fn realignlgins_small_max_read_length_does_not_underflow() {
        // J1: When max_read_length < 10 (e.g. 0 on pure =/X reads),
        // `(ins.len() as i32) < max_read_length - 10` must evaluate to false in signed i32
        // without wrapping `usize` in release or panicking in debug.
        use crate::config::Config;
        use crate::javamap::JavaHashMap;
        use crate::reference::{LoadedRegion, Reference};
        use crate::regions::Region;
        use crate::types::Pos1;
        use crate::variations::{Sclip, Variation, VariationMap};

        let chr = "chr1";
        let mut bases: Vec<u8> = (0..300)
            .map(|i| b"ACGT"[(i * 7 + (i / 3) * 5 + (i / 11)) % 4])
            .collect();
        // Make 101..=120 non-homopolymer repeating unit so rpflag can be true
        let motif = b"ACGTTGCAACGTTGCAACGT";
        bases[100..120].copy_from_slice(motif);
        bases[120..140].copy_from_slice(motif);

        let mut reference = Reference::new();
        reference.loaded_regions.push(LoadedRegion {
            chr: chr.to_string(),
            sequence_start: 1,
            sequence_end: 300,
        });
        reference
            .reference_sequences
            .insert(chr.to_string(), bases.clone());
        reference.region_sequences.push(bases.clone());

        let region = Region {
            chr: chr.to_string(),
            start: Pos1(1),
            end: Pos1(300),
            gene: "G".to_string(),
            amplicon: None,
        };
        let mut config = Config::default();
        config.min_reads = 1;

        for (max_rl, expected_ref_cnt) in [(30i32, 0i32), (0, 1), (5, 1), (9, 1)] {
            let mut non_ins: JavaHashMap<i32, VariationMap> = JavaHashMap::new();
            let mut ins_vars: JavaHashMap<i32, VariationMap> = JavaHashMap::new();
            let mut ref_cov = rustc_hash::FxHashMap::default();
            let mut sc5 = std::collections::BTreeMap::new();
            let mut sc3 = std::collections::BTreeMap::new();
            let mut svfdup = Vec::new();
            let mut svrdup = Vec::new();
            let mut splice = rustc_hash::FxHashSet::default();

            // Populate a 5' soft-clip at p = 101 whose consensus matches motif + diverse flanking reference
            let mut sclip = Sclip::new();
            sclip.variation.cnt = 5;
            sclip.variation.hicnt = 5;
            sclip.variation.pmean = 100.0;
            sclip.variation.qmean = 150.0;
            // 5' sclip seq is stored reversed from breakpoint p=101 going left:
            // construct a 21-bp clip where find_bi (n >= 6) finds a 6-bp insertion at bi=100
            let mut clip_seq = Vec::new();
            clip_seq.extend_from_slice(&bases[85..100]); // 15 bp diverse flank matching 86..=100
            clip_seq.extend_from_slice(&motif[..6]); // 6 bp inserted repeat matching 101..=106
            for (idx, &b) in clip_seq.iter().rev().enumerate() {
                let mut v = Variation::new();
                v.cnt = 5;
                v.hicnt = 5;
                v.qmean = 150.0;
                sclip.seq.entry(idx as i32).or_default().insert(b, v);
                *sclip
                    .nt
                    .entry(idx as i32)
                    .or_default()
                    .entry(b)
                    .or_insert(0) += 5;
            }
            sc5.insert(101, sclip);

            // Reference variant at bi=100 with cnt=1
            let mref = crate::variations::get_variation(
                &mut non_ins,
                100,
                &(bases[99] as char).to_string(),
            );
            mref.cnt = 1;
            mref.hicnt = 1;

            let dummy_bams = vec!["nonexistent.bam".to_string()];
            super::realignlgins(
                Some(&dummy_bams),
                &mut reference,
                chr,
                300,
                &region,
                &config,
                &mut non_ins,
                &mut ins_vars,
                &mut ref_cov,
                &mut sc5,
                &mut sc3,
                max_rl,
                &mut svfdup,
                &mut svrdup,
                &mut splice,
            );
            assert!(
                ins_vars
                    .get(&100)
                    .is_some_and(|m| m.map.contains_key("+ACGTTG")),
                "expected +ACGTTG insertion candidate at bi=100 for max_read_length={max_rl}"
            );
            // When max_rl=30, (ins.len() as i32) < max_rl - 10 (6 < 20) is true so mref is absorbed (cnt=0).
            // When max_rl in [0, 5, 9], signed (ins.len() as i32) < max_rl - 10 is false so mref stays 1.
            let ref_cnt = non_ins
                .get(&100)
                .and_then(|m| m.map.get(&(bases[99] as char).to_string()))
                .map(|v| v.cnt)
                .unwrap_or(0);
            assert_eq!(
                ref_cnt, expected_ref_cnt,
                "unexpected mref cnt at bi=100 for max_read_length={max_rl}"
            );
        }
    }

    #[test]
    #[expect(deprecated, reason = "verifies 1.0.x SemVer shim fill_adaptor_maps")]
    fn fill_adaptor_maps_java_seed_count() {
        // I2: VarDictLauncher.java:108 uses strict `< sequence.length()` (`i + 6 < len`),
        // and SequenceUtil.complement complements only ACGTacgt (leaving N unchanged).
        let (fwd6, rev6) = super::fill_adaptor_maps(&["ACGTAC".to_string()]);
        assert!(fwd6.is_empty());
        assert!(rev6.is_empty());

        let (fwd7, rev7) = super::fill_adaptor_maps(&["ACGNTAC".to_string()]);
        assert_eq!(fwd7.len(), 1);
        assert_eq!(fwd7.get(b"ACGNTA".as_slice()), Some(&1));
        assert_eq!(rev7.get(b"TANCGT".as_slice()), Some(&1));
    }

    #[test]
    fn partial_pipeline_merges_splice() {
        use noodles::core::Position;
        use noodles::sam::alignment::io::Write as AlignmentWrite;
        use noodles::sam::alignment::record::cigar::op::Kind;
        use noodles::sam::alignment::record::cigar::Op;
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
        use noodles::sam::alignment::record_buf::{
            Cigar, Data, QualityScores, RecordBuf, Sequence,
        };
        use std::num::NonZeroUsize;

        let dir = tempfile::tempdir().unwrap();
        let bam_path = dir.path().join("vr_partial_splice.bam");
        let header = noodles::sam::Header::builder()
            .add_reference_sequence(
                "chr1",
                noodles::sam::header::record::value::map::Map::<
                    noodles::sam::header::record::value::map::ReferenceSequence,
                >::new(NonZeroUsize::new(200).unwrap()),
            )
            .build();
        {
            use noodles::csi::binning_index::index::reference_sequence::{
                bin::Chunk, index::LinearIndex,
            };
            use noodles::csi::binning_index::Indexer;
            let file = std::fs::File::create(&bam_path).unwrap();
            let mut writer = noodles::bam::io::Writer::new(file);
            writer.write_header(&header).unwrap();
            // 10M20N10M starting at 1-based pos 10 -> splice "19-40"
            let cigar: Cigar = [
                Op::new(Kind::Match, 10),
                Op::new(Kind::Skip, 20),
                Op::new(Kind::Match, 10),
            ]
            .into_iter()
            .collect();
            let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(0i32))]
                .into_iter()
                .collect();
            let rec = RecordBuf::builder()
                .set_name("r_splice")
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(10usize).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(Sequence::from(b"AAAAAAAAAAAAAAAAAAAA".to_vec()))
                .set_quality_scores(QualityScores::from(vec![35u8; 20]))
                .set_data(data)
                .build();
            let start_vp = writer.get_ref().virtual_position();
            writer.write_alignment_record(&header, &rec).unwrap();
            let end_vp = writer.get_ref().virtual_position();
            writer.try_finish().unwrap();

            let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();
            let s = Position::try_from(10usize).unwrap();
            let e = Position::try_from(49usize).unwrap();
            indexer
                .add_record(Some((0, s, e, true)), Chunk::new(start_vp, end_vp))
                .unwrap();
            let bai_path = bam_path.with_extension("bam.bai");
            noodles::bam::bai::io::Writer::new(std::fs::File::create(&bai_path).unwrap())
                .write_index(&indexer.build(1))
                .unwrap();
        }

        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 200,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 200]);

        let config = crate::config::Config::default();
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(200),
            gene: String::new(),
            amplicon: None,
        };
        let mut non_ins = crate::javamap::JavaHashMap::new();
        let mut ins = crate::javamap::JavaHashMap::new();
        let mut ref_cov = rustc_hash::FxHashMap::default();
        let mut sc5 = BTreeMap::new();
        let mut sc3 = BTreeMap::new();
        let mut splice = rustc_hash::FxHashSet::default();
        let bams = vec![bam_path.to_string_lossy().into_owned()];

        super::partial_pipeline(
            Some(&bams),
            "chr1",
            1,
            100,
            &mut reference,
            &config,
            &region,
            &mut non_ins,
            &mut ins,
            &mut ref_cov,
            &mut sc5,
            &mut sc3,
            &mut splice,
            100,
        )
        .unwrap();

        assert!(
            splice.contains("19-39"),
            "partial_pipeline must merge parser.splice into caller's splice set, got: {:?}",
            splice
        );

        // Ports VariationRealigner.java:1058, 1270, 1661, 1826: `realign::partial_pipeline`
        // must seed `CigarParser` with `max_read_length` (120) without writing back longer
        // candidate-window read lengths (200 bp in window 1) to subsequent breakpoints (window 2).
        let seed_bam_dir = tempfile::TempDir::new().unwrap();
        let seed_bam_path = seed_bam_dir.path().join("realign_partial_seed_mrl.bam");
        let chr_len_seed = 900usize;
        let mut seed_ref_seq: Vec<u8> = b"ATGCTAGCTAG"
            .iter()
            .copied()
            .cycle()
            .take(chr_len_seed)
            .collect();
        seed_ref_seq[178] = b'T'; // pos 179 != 'C' so 20S at pos 180 does not walk back
        seed_ref_seq[498] = b'T'; // pos 499 != 'G' so 20S at pos 500 does not walk back
        let seed_17_a = b"TTCGAAGGTTCCAAGGT";
        let seed_17_b = b"CCTTGGAACCTTCGAAG";
        seed_ref_seq[219..219 + 17].copy_from_slice(seed_17_a); // 1-based 220..=236
        seed_ref_seq[519..519 + 17].copy_from_slice(seed_17_b); // 1-based 520..=536
        {
            use noodles::csi::binning_index::index::reference_sequence::{
                bin::Chunk, index::LinearIndex,
            };
            use noodles::csi::binning_index::Indexer;
            let hdr = noodles::sam::Header::builder()
                .add_reference_sequence(
                    "chr1",
                    noodles::sam::header::record::value::map::Map::<
                        noodles::sam::header::record::value::map::ReferenceSequence,
                    >::new(NonZeroUsize::new(chr_len_seed).unwrap()),
                )
                .build();
            let mut writer =
                noodles::bam::io::Writer::new(std::fs::File::create(&seed_bam_path).unwrap());
            writer.write_header(&hdr).unwrap();
            let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();

            // Window 1 (101..=340):
            //  - Read A at pos=180 (`20S25M`, 45 bp, clip >= 20) with SA at 400 (`|400-180|=220`):
            //    chimeric when seeded with `max_read_length=120` (`2*120=240 > 220`),
            //    NOT chimeric if mistakenly seeded with `0` (`2*45=90 <= 220`).
            //  - Read B at pos=200 (`200M`, 200 bp): raises `parser.max_read_length` to 200
            //    inside window 1's `partial_pipeline` (must NOT write back to caller's 120!).
            let mut seq_a = vec![b'C'; 20];
            seq_a.extend_from_slice(&seed_ref_seq[179..204]);
            let r_a = RecordBuf::builder()
                .set_name("chim_win1")
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(180usize).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60).unwrap(),
                )
                .set_cigar(
                    [Op::new(Kind::SoftClip, 20), Op::new(Kind::Match, 25)]
                        .into_iter()
                        .collect::<Cigar>(),
                )
                .set_sequence(Sequence::from(seq_a))
                .set_quality_scores(QualityScores::from(vec![35u8; 45]))
                .set_data(
                    [
                        (Tag::EDIT_DISTANCE, BufValue::from(0i32)),
                        (
                            Tag::OTHER_ALIGNMENTS,
                            BufValue::from("chr1,400,-,20S25M,60,0;"),
                        ),
                    ]
                    .into_iter()
                    .collect::<Data>(),
                )
                .build();
            let svp = writer.get_ref().virtual_position();
            writer.write_alignment_record(&hdr, &r_a).unwrap();
            let evp = writer.get_ref().virtual_position();
            indexer
                .add_record(
                    Some((
                        0,
                        Position::try_from(180usize).unwrap(),
                        Position::try_from(204usize).unwrap(),
                        true,
                    )),
                    Chunk::new(svp, evp),
                )
                .unwrap();

            let r_b = RecordBuf::builder()
                .set_name("long_200_win1")
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(200usize).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60).unwrap(),
                )
                .set_cigar([Op::new(Kind::Match, 200)].into_iter().collect::<Cigar>())
                .set_sequence(Sequence::from(seed_ref_seq[199..399].to_vec()))
                .set_quality_scores(QualityScores::from(vec![35u8; 200]))
                .set_data(
                    [(Tag::EDIT_DISTANCE, BufValue::from(0i32))]
                        .into_iter()
                        .collect::<Data>(),
                )
                .build();
            let svp = writer.get_ref().virtual_position();
            writer.write_alignment_record(&hdr, &r_b).unwrap();
            let evp = writer.get_ref().virtual_position();
            indexer
                .add_record(
                    Some((
                        0,
                        Position::try_from(200usize).unwrap(),
                        Position::try_from(399usize).unwrap(),
                        true,
                    )),
                    Chunk::new(svp, evp),
                )
                .unwrap();

            // Window 2 (400..=640):
            //  - Read C at pos=500 (`20S25M`, 45 bp, clip >= 20) with SA at 800 (`|800-500|=300`):
            //    kept when `max_read_length` stays 120 (`2*120=240 <= 300`), whereas
            //    writeback of 200 from Window 1 would drop it (`2*200=400 > 300`).
            let mut seq_c = vec![b'G'; 20];
            seq_c.extend_from_slice(&seed_ref_seq[499..524]);
            let r_c = RecordBuf::builder()
                .set_name("nonchim_win2")
                .set_flags(noodles::sam::alignment::record::Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(500usize).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60).unwrap(),
                )
                .set_cigar(
                    [Op::new(Kind::SoftClip, 20), Op::new(Kind::Match, 25)]
                        .into_iter()
                        .collect::<Cigar>(),
                )
                .set_sequence(Sequence::from(seq_c))
                .set_quality_scores(QualityScores::from(vec![35u8; 45]))
                .set_data(
                    [
                        (Tag::EDIT_DISTANCE, BufValue::from(0i32)),
                        (
                            Tag::OTHER_ALIGNMENTS,
                            BufValue::from("chr1,800,-,20S25M,60,0;"),
                        ),
                    ]
                    .into_iter()
                    .collect::<Data>(),
                )
                .build();
            let svp = writer.get_ref().virtual_position();
            writer.write_alignment_record(&hdr, &r_c).unwrap();
            let evp = writer.get_ref().virtual_position();
            indexer
                .add_record(
                    Some((
                        0,
                        Position::try_from(500usize).unwrap(),
                        Position::try_from(524usize).unwrap(),
                        true,
                    )),
                    Chunk::new(svp, evp),
                )
                .unwrap();

            writer.try_finish().unwrap();
            noodles::bam::bai::io::Writer::new(
                std::fs::File::create(seed_bam_path.with_extension("bam.bai")).unwrap(),
            )
            .write_index(&indexer.build(1))
            .unwrap();
        }

        let mut seed_ref = Reference::new();
        seed_ref
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: chr_len_seed as u32,
            });
        seed_ref.region_sequences.push(seed_ref_seq.clone());
        seed_ref
            .reference_sequences
            .insert("chr1".to_string(), seed_ref_seq);
        seed_ref.seed.insert(seed_17_a.to_vec(), vec![220]);
        seed_ref.seed.insert(seed_17_b.to_vec(), vec![520]);

        let mut sc3_seed = BTreeMap::new();
        let mut sc3_w1 = Sclip::new();
        sc3_w1.variation.cnt = 10;
        sc3_w1.sequence = Some(seed_17_a.to_vec());
        sc3_seed.insert(90, sc3_w1);
        let mut sc3_w2 = Sclip::new();
        sc3_w2.variation.cnt = 5;
        sc3_w2.sequence = Some(seed_17_b.to_vec());
        sc3_seed.insert(80, sc3_w2);

        let mut sc5_seed = BTreeMap::new();
        let mut non_ins_seed = crate::javamap::JavaHashMap::new();
        let mut ins_seed = crate::javamap::JavaHashMap::new();
        let mut cov_seed = rustc_hash::FxHashMap::default();
        let mut svfdel_seed = Vec::new();
        let mut svrdel_seed = Vec::new();
        let mut splice_seed = rustc_hash::FxHashSet::default();
        let seed_region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: String::new(),
            amplicon: None,
        };
        let seed_bams = vec![seed_bam_path.to_string_lossy().into_owned()];
        realignlgdel(
            Some(&seed_bams),
            &mut seed_ref,
            "chr1",
            chr_len_seed as u32,
            &seed_region,
            &config,
            &mut non_ins_seed,
            &mut ins_seed,
            &mut cov_seed,
            &mut sc5_seed,
            &mut sc3_seed,
            120,
            &mut svfdel_seed,
            &mut svrdel_seed,
            &mut splice_seed,
        );
        assert!(
            !sc5_seed.contains_key(&180),
            "realign::partial_pipeline must seed CigarParser with max_read_length=120 so |400-180|=220 < 240 is filtered as chimeric"
        );
        assert!(
            sc5_seed.contains_key(&500),
            "realign::partial_pipeline must not write back 200 bp from window 1 so |800-500|=300 >= 240 stays non-chimeric"
        );
    }

    #[test]
    fn find_bi_non_ascii_consensus_no_panic() {
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 60,
            });
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(60).collect();
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());

        // Build a consensus `seq` where `n = 6` has non-ASCII bytes `[0xc9, 0x80, ...]`
        // and the next 10 bases match `ref_pos = 30 - i - 1` (`dir = -1`) with 1 mismatch
        // at `i = 0` (`mm = 1`, `i = 10`, `mnt = 4 >= 3`, `ratio = 0.10 < 0.15`),
        // exercising `dir == -1` and `!extra.is_empty()` at `realign.rs:284-290`.
        let mut consensus = vec![0xc9, 0x80, b'A', b'C', b'G', b'T'];
        for i in 0..10usize {
            let ref_pos = (30 - (i as i32) - 1) as usize;
            let ref_base = ref_seq[ref_pos - 1];
            if i == 0 {
                consensus.push(if ref_base == b'A' { b'T' } else { b'A' });
            } else {
                consensus.push(ref_base);
            }
        }
        let res = super::find_bi(&consensus, 30, &reference, -1, "chr1", 60);
        assert!(
            res.insertion_sequence.contains('&'),
            "expected '&' in insertion_sequence, got: {}",
            res.insertion_sequence
        );

        // `join_ref_for_3_lgins` (`VariationUtils.java:236-255`):
        // 1) When `extra.len() >= seq.len()`, must NOT underflow `usize` and must NOT return early:
        //    the `for (int i = from; i <= to; i++)` loop falls through to `else` and emits reference bases.
        let fallback_gt =
            super::join_ref_for_3_lgins(&reference, "chr1", 11, 16, 0, b"GG", b"TTTTT");
        assert_eq!(fallback_gt, &ref_seq[10..16]);
        let fallback_eq = super::join_ref_for_3_lgins(&reference, "chr1", 11, 16, 2, b"GG", b"TT");
        assert_eq!(fallback_eq, &ref_seq[10..16]);

        // 2) When `0 < extra.len() < seq.len()` and `shift5 > 0`, emits ref for `diff < shift5`,
        //    `seq[diff - shift5 + extra.len()]` while `diff - shift5 < seq.len() - extra.len()`,
        //    and ref afterward.
        let mixed = super::join_ref_for_3_lgins(&reference, "chr1", 11, 16, 1, b"XXGGG", b"XX");
        let mut expected_mixed = vec![ref_seq[10]];
        expected_mixed.extend_from_slice(b"GGG");
        expected_mixed.extend_from_slice(&ref_seq[14..16]);
        assert_eq!(mixed, expected_mixed);

        // 3) Near-`i32::MAX` bounds (`to == i32::MAX`, `chr_len == u32::MAX`, `region.end == i32::MAX`)
        //    must not overflow `i32` loop counters or window arithmetic.
        let mut max_ref = crate::reference::Reference::new();
        max_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: (i32::MAX - 5) as u32,
            sequence_end: i32::MAX as u32,
        });
        max_ref.region_sequences.push(b"TGCAAC".to_vec());
        assert_eq!(
            super::join_ref_for_3_lgins(&max_ref, "chr1", i32::MAX - 3, i32::MAX, 0, b"G", b"TTTT",),
            b"CAAC"
        );
        assert_eq!(
            super::join_ref_for_5_lgins(&max_ref, "chr1", i32::MAX - 3, i32::MAX, b"G", b"TTTT"),
            b"CAAC"
        );

        // 4) Per-base oracle parity for `join_ref_for_5_lgins` (descending `seq[extra.len() + (to - pos)]`)
        //    and `join_ref_for_3_lgins` (ascending, including `shift5 < 0`, asymmetric `keep_len >= 3` `b"ACG"`,
        //    `from == i32::MIN`, `to == i32::MAX`, and a 2-chunk `10_000_000 bp` unloaded gap, `AR-07`).
        let oracle_5 = |r: &crate::reference::Reference,
                        c: &str,
                        from: i32,
                        to: i32,
                        seq: &[u8],
                        extra: &[u8]|
         -> Vec<u8> {
            let mut out = Vec::new();
            let keep_len = seq.len().saturating_sub(extra.len());
            if from <= to {
                for pos64 in i64::from(from)..=i64::from(to) {
                    let diff = i64::from(to) - pos64;
                    if diff >= 0 && (diff as usize) < keep_len {
                        out.push(seq[extra.len() + (diff as usize)]);
                    } else if let Ok(p32) = u32::try_from(pos64) {
                        if p32 >= 1 {
                            if let Some(b) = r.get_base(c, p32) {
                                out.push(b);
                            }
                        }
                    }
                }
            }
            out
        };
        let oracle_3 = |r: &crate::reference::Reference,
                        c: &str,
                        from: i32,
                        to: i32,
                        shift5: i32,
                        seq: &[u8],
                        extra: &[u8]|
         -> Vec<u8> {
            let mut out = Vec::new();
            let keep_len = seq.len().saturating_sub(extra.len());
            if from <= to {
                for pos64 in i64::from(from)..=i64::from(to) {
                    let idx64 = (pos64 - i64::from(from)) - i64::from(shift5);
                    if idx64 >= 0 && (idx64 as usize) < keep_len {
                        out.push(seq[extra.len() + (idx64 as usize)]);
                    } else if let Ok(p32) = u32::try_from(pos64) {
                        if p32 >= 1 {
                            if let Some(b) = r.get_base(c, p32) {
                                out.push(b);
                            }
                        }
                    }
                }
            }
            out
        };

        for &(seq, extra) in &[
            (&b"TTACG"[..], &b"TT"[..]),
            (&b"ACG"[..], &b""[..]),
            (&b"GG"[..], &b"TTTT"[..]),
        ] {
            for &from in &[-4, 0, 1, 10, 12, 16] {
                for &to in &[-2, 0, 1, 12, 16, 20] {
                    assert_eq!(
                        super::join_ref_for_5_lgins(&reference, "chr1", from, to, seq, extra),
                        oracle_5(&reference, "chr1", from, to, seq, extra),
                        "join_ref_for_5_lgins mismatch from={from} to={to}"
                    );
                    for &shift5 in &[-10, -3, -1, 0, 1, 2, 5, 25] {
                        assert_eq!(
                            super::join_ref_for_3_lgins(
                                &reference, "chr1", from, to, shift5, seq, extra
                            ),
                            oracle_3(&reference, "chr1", from, to, shift5, seq, extra),
                            "join_ref_for_3_lgins mismatch from={from} to={to} shift5={shift5}"
                        );
                    }
                }
            }
            assert_eq!(
                super::join_ref_for_5_lgins(&max_ref, "chr1", i32::MAX - 5, i32::MAX, seq, extra),
                oracle_5(&max_ref, "chr1", i32::MAX - 5, i32::MAX, seq, extra),
            );
            for &shift5 in &[-2, -1, 0, 1, 2, 6, i32::MIN, i32::MAX] {
                assert_eq!(
                    super::join_ref_for_3_lgins(
                        &max_ref,
                        "chr1",
                        i32::MAX - 5,
                        i32::MAX,
                        shift5,
                        seq,
                        extra,
                    ),
                    oracle_3(&max_ref, "chr1", i32::MAX - 5, i32::MAX, shift5, seq, extra),
                );
            }
        }

        // 2-chunk 10_000_000 bp unloaded gap + extreme [i32::MIN, i32::MAX] O(loaded_span) guard (AR-07)
        let mut gap_ref = crate::reference::Reference::new();
        let chunk_a: Vec<u8> = b"ACGTGA".iter().copied().cycle().take(50).collect();
        let chunk_b: Vec<u8> = b"TGCATC".iter().copied().cycle().take(50).collect();
        gap_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 50,
        });
        gap_ref.region_sequences.push(chunk_a.clone());
        gap_ref.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 10_000_051,
            sequence_end: 10_000_100,
        });
        gap_ref.region_sequences.push(chunk_b.clone());

        crate::reference::reset_get_base_calls();
        let t_gap = std::time::Instant::now();
        let got_gap_5 =
            super::join_ref_for_5_lgins(&gap_ref, "chr1", 1, 10_000_100, b"TTACG", b"TT");
        let got_gap_3 =
            super::join_ref_for_3_lgins(&gap_ref, "chr1", 1, 10_000_100, -1, b"TTACG", b"TT");
        let gap_elapsed = t_gap.elapsed();
        let gap_calls = crate::reference::get_base_calls();

        let mut want_gap_5 = chunk_a.clone();
        want_gap_5.extend_from_slice(&chunk_b[..47]);
        want_gap_5.extend_from_slice(b"GCA"); // descending keep="ACG": seq[4]='G', seq[3]='C', seq[2]='A'
        assert_eq!(got_gap_5, want_gap_5);

        let mut want_gap_3 = b"CG".to_vec(); // shift5=-1 on keep="ACG" at pos=1,2 -> idx=1,2 ("CG")
        want_gap_3.extend_from_slice(&chunk_a[2..]);
        want_gap_3.extend_from_slice(&chunk_b);
        assert_eq!(got_gap_3, want_gap_3);
        assert!(
            got_gap_5.capacity() <= 256 && got_gap_3.capacity() <= 256,
            "join_ref_for_{{5,3}}_lgins across 10_000_000 bp unloaded gap must reserve loaded span, got capacities ({}, {})",
            got_gap_5.capacity(),
            got_gap_3.capacity()
        );
        assert!(
            gap_calls <= 250,
            "join_ref_for_{{5,3}}_lgins across 10_000_000 bp unloaded gap must visit <= 250 bases, got {gap_calls}"
        );
        assert!(
            gap_elapsed < std::time::Duration::from_secs(10),
            "join_ref_for_{{5,3}}_lgins across 10_000_000 bp unloaded gap hung: {gap_elapsed:?}"
        );

        crate::reference::reset_get_base_calls();
        let t_minmax = std::time::Instant::now();
        let got_minmax_5 =
            super::join_ref_for_5_lgins(&gap_ref, "chr1", i32::MIN, i32::MAX, b"TTACG", b"TT");
        let got_minmax_3 =
            super::join_ref_for_3_lgins(&gap_ref, "chr1", i32::MIN, i32::MAX, -1, b"TTACG", b"TT");
        let minmax_elapsed = t_minmax.elapsed();
        let minmax_calls = crate::reference::get_base_calls();
        let mut want_minmax_5 = chunk_a.clone();
        want_minmax_5.extend_from_slice(&chunk_b);
        want_minmax_5.extend_from_slice(b"GCA");
        assert_eq!(got_minmax_5, want_minmax_5);
        let mut want_minmax_3 = b"CG".to_vec();
        want_minmax_3.extend_from_slice(&chunk_a);
        want_minmax_3.extend_from_slice(&chunk_b);
        assert_eq!(got_minmax_3, want_minmax_3);
        assert!(
            got_minmax_5.capacity() <= 256 && got_minmax_3.capacity() <= 256,
            "join_ref_for_{{5,3}}_lgins across [i32::MIN, i32::MAX] must reserve loaded span, got capacities ({}, {})",
            got_minmax_5.capacity(),
            got_minmax_3.capacity()
        );
        assert!(
            minmax_calls <= 250,
            "join_ref_for_{{5,3}}_lgins across [i32::MIN, i32::MAX] must visit <= 250 bases, got {minmax_calls}"
        );
        assert!(
            minmax_elapsed < std::time::Duration::from_secs(10),
            "join_ref_for_{{5,3}}_lgins across [i32::MIN, i32::MAX] hung: {minmax_elapsed:?}"
        );
        let _ = super::find_bi(
            b"ACGTACGTACGTACGT",
            i32::MAX - 2,
            &max_ref,
            1,
            "chr1",
            u32::MAX,
        );
        let _ = super::find_bp(
            b"ACGTACGTACGT",
            i32::MAX - 2,
            &max_ref,
            1,
            "chr1",
            50,
            u32::MAX,
        );
        let max_region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1((i32::MAX - 5) as u32),
            end: Pos1(i32::MAX as u32),
            gene: String::new(),
            amplicon: None,
        };
        let mut max_var_data = crate::variations::VariationData::default();
        max_var_data.max_read_length = 150;
        max_var_data
            .position_to_deletion_count
            .entry(i32::MAX - 2)
            .or_default()
            .insert("-10".to_string(), 5);
        max_var_data
            .position_to_insertion_count
            .entry(i32::MAX - 2)
            .or_default()
            .insert("+ACGTACGT".to_string(), 5);
        let mut sc_max = super::Sclip::new();
        sc_max.variation.cnt = 5;
        for idx in 0..14 {
            let mut nt = BTreeMap::new();
            nt.insert(b'A', 10);
            sc_max.nt.insert(idx, nt);
        }
        max_var_data
            .soft_clips_5_end
            .insert(i32::MAX - 1, sc_max.clone());
        max_var_data.soft_clips_3_end.insert(i32::MAX - 1, sc_max);
        super::realign_indels(
            None,
            &mut max_ref,
            "chr1",
            u32::MAX,
            &max_region,
            &crate::config::Config::default(),
            &mut max_var_data,
        );

        // `realignlgdel` 5'-lgdel homopolymer shift reaching `bp + dellen + n == i32::MAX`
        // must terminate cleanly (`checked_add` -> `None`) at `n == 2` instead of clamping
        // onto `i32::MAX` and looping indefinitely.
        {
            let mut lgdel_ref = crate::reference::Reference::new();
            lgdel_ref
                .loaded_regions
                .push(crate::reference::LoadedRegion {
                    chr: "chr1".to_string(),
                    sequence_start: (i32::MAX - 25) as u32,
                    sequence_end: i32::MAX as u32,
                });
            // `[i32::MAX - 25 ..= i32::MAX - 16]` = `TCAGTCAGTC` (10 bp),
            // `[i32::MAX - 15 ..= i32::MAX]` = 16 `'A'`s.
            lgdel_ref
                .region_sequences
                .push(b"TCAGTCAGTCAAAAAAAAAAAAAAAA".to_vec());

            let lgdel_region = crate::regions::Region {
                chr: "chr1".to_string(),
                start: Pos1((i32::MAX - 25) as u32),
                end: Pos1(i32::MAX as u32),
                gene: String::new(),
                amplicon: None,
            };
            let mut lgdel_sc5 = BTreeMap::new();
            let mut sc5 = super::Sclip::new();
            sc5.variation.cnt = 5;
            for (idx, &b) in b"CTGACTGACT".iter().enumerate() {
                let mut nt = BTreeMap::new();
                nt.insert(b, 10);
                sc5.nt.insert(idx as i32, nt);
            }
            lgdel_sc5.insert(i32::MAX - 1, sc5);

            let mut lgdel_sc3 = BTreeMap::new();
            let mut sc3 = super::Sclip::new();
            sc3.variation.cnt = 4;
            lgdel_sc3.insert(i32::MAX - 13, sc3);

            let mut lgdel_non_ins = crate::javamap::JavaHashMap::new();
            let mut lgdel_ins = crate::javamap::JavaHashMap::new();
            let mut lgdel_cov = rustc_hash::FxHashMap::default();
            let mut lgdel_splice = rustc_hash::FxHashSet::default();
            let mut svfdel = Vec::new();
            let mut svrdel = Vec::new();
            super::realignlgdel(
                None,
                &mut lgdel_ref,
                "chr1",
                i32::MAX as u32,
                &lgdel_region,
                &crate::config::Config::default(),
                &mut lgdel_non_ins,
                &mut lgdel_ins,
                &mut lgdel_cov,
                &mut lgdel_sc5,
                &mut lgdel_sc3,
                150,
                &mut svfdel,
                &mut svrdel,
                &mut lgdel_splice,
            );
            let called = lgdel_non_ins
                .get(&(i32::MAX - 15))
                .and_then(|vm| vm.map.get("-14"))
                .unwrap();
            assert_eq!(called.cnt, 9);

            // `find_mm5` and `find_mm3` at `i32::MAX` must not push clamped `i32::MAX`
            // into `scp` when the true soft-clip target position exceeds `i32::MAX`.
            let mut sc5_at_max = BTreeMap::new();
            sc5_at_max.insert(i32::MAX, super::Sclip::new());
            let mm5_at_max = super::find_mm5(&lgdel_ref, "chr1", i32::MAX, b"A", &mut sc5_at_max);
            assert!(mm5_at_max.scp.is_empty());
            assert!(!sc5_at_max[&i32::MAX].used);

            let mut sc3_at_max = BTreeMap::new();
            sc3_at_max.insert(i32::MAX, super::Sclip::new());
            let mm3_at_max = super::find_mm3(&lgdel_ref, "chr1", i32::MAX, b"A", &mut sc3_at_max);
            assert!(mm3_at_max.scp.is_empty());
            assert!(!sc3_at_max[&i32::MAX].used);

            // `realigndel` near `i32::MAX` with `p + dellen + extra.len() > i32::MAX`
            // but `p + dellen + extra.len() - extrains.len() <= i32::MAX`:
            // `p = i32::MAX - 14, vn = "-8^CCCCCC&TGTG"` (`dellen = 8, extrains = "CCCCCC" (6), extra = "CCCCCCTGTG" (10)`)
            // -> `start_pos_ref = (i32::MAX - 14) + 8 + 10 - 6 = i32::MAX - 2`, so `r5` starts at `i32::MAX - 3`
            // and `find_mm5` probes `sc5` at `(i32::MAX - 3) + 1 = i32::MAX - 2` (not clamped `i32::MAX - 6`).
            let mut del_counts = BTreeMap::new();
            let mut vn_map = rustc_hash::FxHashMap::default();
            vn_map.insert("-8^CCCCCC&TGTG".to_string(), 5);
            del_counts.insert(i32::MAX - 14, vn_map);
            let mut rdel_non_ins = crate::javamap::JavaHashMap::new();
            super::get_variation(&mut rdel_non_ins, i32::MAX - 14, "-8^CCCCCC&TGTG").cnt = 5;
            let mut rdel_cov = rustc_hash::FxHashMap::default();
            let mut rdel_sc5 = BTreeMap::new();
            let mut rdel_sc5_clip = super::Sclip::new();
            rdel_sc5_clip.variation.cnt = 3;
            for (idx, &b) in b"GTGTCCCCCCACTCAGTGACT".iter().enumerate() {
                let mut nt = BTreeMap::new();
                nt.insert(b, 10);
                rdel_sc5_clip.nt.insert(idx as i32, nt);
            }
            rdel_sc5.insert(i32::MAX - 2, rdel_sc5_clip);
            let mut rdel_sc3 = BTreeMap::new();
            super::realigndel(
                None,
                &del_counts,
                &lgdel_ref,
                "chr1",
                i32::MAX as u32,
                &crate::config::Config::default(),
                &mut rdel_non_ins,
                &mut rdel_cov,
                &mut rdel_sc5,
                &mut rdel_sc3,
                150,
            );
            assert!(
                rdel_sc5[&(i32::MAX - 2)].used,
                "realigndel must compute start_pos_ref in i64 without clamping before - extrains.len()"
            );
        }
    }

    #[test]
    fn strip_markers_and_mm_stack_buffers_match_with_and_without_markers() {
        // 1. strip_markers returns Borrowed when no '#'/'^' present, Owned when present.
        let clean = super::strip_markers(b"ACGTACGT");
        assert!(matches!(clean, std::borrow::Cow::Borrowed(b"ACGTACGT")));
        let stripped = super::strip_markers(b"AC#GT^AC#GT");
        assert!(matches!(stripped, std::borrow::Cow::Owned(_)));
        assert_eq!(stripped.as_ref(), b"ACGTACGT");

        // 2. is_match forward (dir = 1) and reverse (dir = -1) with and without markers.
        let ref_fwd = b"ACGTACGTAC";
        assert!(super::is_match(ref_fwd, b"ACGTACGTAC", 1, 1));
        assert!(super::is_match(ref_fwd, b"AC#GT^ACGTAC", 1, 1));
        assert!(super::is_match(ref_fwd, b"CATGCATGCA", -1, 1));
        assert!(super::is_match(ref_fwd, b"CA#TG^CATGCA", -1, 1));

        // 3. find_mm5 & find_mm3 stack buffers and marker stripping.
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        let ref_bases = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA".to_vec();
        reference.region_sequences.push(ref_bases);

        let mut sc5_plain = BTreeMap::new();
        let mut sc5_marked = BTreeMap::new();
        // 3 mismatches at 5' end (reading right-to-left from end of wupseq: 'T', 'G', 'C')
        let mm5_plain = super::find_mm5(&reference, "chr1", 10, b"AAAACGT", &mut sc5_plain);
        let mm5_marked = super::find_mm5(&reference, "chr1", 10, b"AA#AA^CG#T", &mut sc5_marked);
        assert_eq!(mm5_plain, mm5_marked);
        assert_eq!(mm5_plain.mismatches.len(), 3);
        assert_eq!(mm5_plain.mismatches[0].mismatch_sequence, "T");
        assert_eq!(mm5_plain.mismatches[1].mismatch_sequence, "GT");
        assert_eq!(mm5_plain.mismatches[2].mismatch_sequence, "CGT");

        let mut sc3_plain = BTreeMap::new();
        let mut sc3_marked = BTreeMap::new();
        // 2 matching 'A's followed by 4 mismatches ('C', 'G', 'T', 'C') at 3' end (mcnt <= 3)
        let mm3_plain = super::find_mm3(&reference, "chr1", 10, b"AACGTC", &mut sc3_plain);
        let mm3_marked = super::find_mm3(&reference, "chr1", 10, b"A#A^CG#TC", &mut sc3_marked);
        assert_eq!(mm3_plain, mm3_marked);
        assert_eq!(mm3_plain.mismatches.len(), 4);
        assert_eq!(mm3_plain.mismatches[0].mismatch_sequence, "C");
        assert_eq!(mm3_plain.mismatches[1].mismatch_sequence, "CG");
        assert_eq!(mm3_plain.mismatches[2].mismatch_sequence, "CGT");
        assert_eq!(mm3_plain.mismatches[3].mismatch_sequence, "CGTC");
    }

    #[test]
    fn adj_ins_pos_slice_homopolymer_1bp_and_dinuc_rotation() {
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 20,
            });
        // 1..=4: GGGG, 5..=9: AAAAA, 10: T, 11..=16: ACACAC, 17..=20: GGGG
        let ref_bases = b"GGGGAAAAATACACACGGGG".to_vec();
        reference.region_sequences.push(ref_bases);

        let rotate = |s: &str, split_idx: usize| -> String {
            if split_idx > 0 {
                format!(
                    "{}{}",
                    s.get(split_idx..).unwrap(),
                    s.get(..split_idx).unwrap()
                )
            } else {
                s.to_string()
            }
        };

        // 1. 1-bp homopolymer shift: bi shifts 9 -> 4 while split_idx == 0.
        let (bi_homo, split_homo) = super::adj_ins_pos_slice(9, b"A", &reference, "chr1");
        let expected_homo = super::adj_ins_pos(9, "A".to_string(), &reference, "chr1");
        assert_eq!(bi_homo, 4);
        assert_eq!(split_homo, 0);
        assert_eq!(bi_homo, expected_homo.base_insert);
        assert_eq!(rotate("A", split_homo), expected_homo.insertion_sequence);

        // 2. Dinucleotide odd-step rotation: "CA" at bi = 15 shifts 15 -> 10 with split_idx == 1 ("AC").
        let (bi_dinuc, split_dinuc) = super::adj_ins_pos_slice(15, b"CA", &reference, "chr1");
        let mut dinuc_in = String::with_capacity(16);
        dinuc_in.push_str("CA");
        let dinuc_ptr = dinuc_in.as_ptr();
        let expected_dinuc = super::adj_ins_pos(15, dinuc_in, &reference, "chr1");
        assert_eq!(bi_dinuc, 10);
        assert_eq!(split_dinuc, 1);
        assert_eq!(bi_dinuc, expected_dinuc.base_insert);
        assert_eq!(rotate("CA", split_dinuc), "AC");
        assert_eq!(rotate("CA", split_dinuc), expected_dinuc.insertion_sequence);
        assert_eq!(expected_dinuc.insertion_sequence.as_ptr(), dinuc_ptr);

        // 3. Dinucleotide full-period wrap: "AC" at bi = 16 shifts 16 -> 10 with split_idx == 0 ("AC").
        let (bi_wrap, split_wrap) = super::adj_ins_pos_slice(16, b"AC", &reference, "chr1");
        let expected_wrap = super::adj_ins_pos(16, "AC".to_string(), &reference, "chr1");
        assert_eq!(bi_wrap, 10);
        assert_eq!(split_wrap, 0);
        assert_eq!(bi_wrap, expected_wrap.base_insert);
        assert_eq!(rotate("AC", split_wrap), expected_wrap.insertion_sequence);
    }

    #[test]
    fn extreme_realign_saturating_helpers_and_u32_max_config_clamps() {
        let mut v = Variation::new();
        v.cnt = i32::MIN;
        v.hicnt = i32::MIN;
        v.locnt = i32::MIN;
        v.fwd = i32::MIN;
        v.rev = i32::MIN;
        let mut tv = Variation::new();
        tv.cnt = 10;
        tv.hicnt = 10;
        tv.locnt = 10;
        tv.fwd = 5;
        tv.rev = 5;
        super::rm_cnt(&mut v, &tv);
        assert_eq!(v.cnt, 0);
        assert_eq!(v.fwd, 0);
        assert_eq!(v.rev, 0);

        let mut vmax = Variation::new();
        vmax.cnt = i32::MAX - 5;
        vmax.hicnt = i32::MAX - 5;
        vmax.fwd = i32::MAX - 5;
        super::add_var_factor(&mut vmax, 0.5);
        assert_eq!(vmax.cnt, i32::MAX);
        assert_eq!(vmax.hicnt, i32::MAX);
        assert_eq!(vmax.fwd, i32::MAX);

        let mut dest = Sclip::new();
        dest.variation.cnt = i32::MAX - 1;
        dest.disc = i32::MAX - 1;
        let mut src = Sclip::new();
        src.variation.cnt = 10;
        src.disc = 10;
        super::merge_sclip(&mut dest, src);
        assert_eq!(dest.variation.cnt, i32::MAX);
        assert_eq!(dest.disc, i32::MAX);

        // Verify realignlgdel and realignlgins clamp u32::MAX thresholds cleanly without wrapping to -1.
        let mut reference = Reference::default();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 200,
        });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 200]);
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(200),
            gene: String::new(),
            amplicon: None,
        };
        let mut cfg = crate::config::Config::default();
        cfg.min_reads = u32::MAX;
        cfg.indel_size = u32::MAX;
        cfg.sv_min_len = u32::MAX;

        let mut sc5 = Sclip::new();
        sc5.variation.cnt = 5;
        sc5.sequence = Some(vec![b'C'; 20]);
        let mut soft5 = std::collections::BTreeMap::new();
        soft5.insert(50, sc5);
        let mut soft3 = std::collections::BTreeMap::new();
        let mut non_ins = crate::javamap::JavaHashMap::new();
        let mut ins_vars = crate::javamap::JavaHashMap::new();
        let mut ref_cov = rustc_hash::FxHashMap::default();
        let mut svfdel = Vec::new();
        let mut svrdel = Vec::new();
        let mut svfdup = Vec::new();
        let mut svrdup = Vec::new();
        let mut splice = rustc_hash::FxHashSet::default();

        super::realignlgdel(
            None,
            &mut reference,
            "chr1",
            200,
            &region,
            &cfg,
            &mut non_ins,
            &mut ins_vars,
            &mut ref_cov,
            &mut soft5,
            &mut soft3,
            100,
            &mut svfdel,
            &mut svrdel,
            &mut splice,
        );
        super::realignlgins(
            None,
            &mut reference,
            "chr1",
            200,
            &region,
            &cfg,
            &mut non_ins,
            &mut ins_vars,
            &mut ref_cov,
            &mut soft5,
            &mut soft3,
            100,
            &mut svfdup,
            &mut svrdup,
            &mut splice,
        );
        assert!(!soft5.get(&50).unwrap().used);
    }

    #[test]
    fn adj_mnt_non_utf8_left_right_and_substr_extreme_isize_do_not_panic() {
        use super::{adjust_mnp, substr, substr_from, Reference, Sclip};
        use crate::types::Pos1;
        use crate::variations::{Variation, VariationData, VariationMap};

        let mut reference = Reference::default();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 100,
        });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 100]);

        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100),
            gene: String::new(),
            amplicon: None,
        };
        let config = crate::config::Config::default();

        // Case 1: `vn` containing `"\u{FFFD}A"` (`\xEF\xBF\xBD\x41` after stripping `&`)
        // exercises `left_bytes`/`right_bytes` `&` insertion without UTF-8 boundary panic.
        let mut var_data = VariationData::new();
        let vn1 = "\u{FFFD}&A".to_string();
        var_data.mnp.entry(10).or_default().insert(vn1.clone(), 5);
        let mut vm1 = VariationMap::new();
        let mut v1 = Variation::new();
        v1.cnt = 5;
        vm1.map.insert(vn1, v1);
        var_data.non_insertion_variants.insert(10, vm1);

        // Case 2: `vn` whose lossy form matches 2 invalid UTF-8 bytes `[0xff, 0xfe]`
        // (`"\u{FFFD}\u{FFFD}AC"`, 8 UTF-8 bytes vs 4 raw bytes in `seq`) exercises
        // 3' and 5' soft-clip prefix/suffix matching without out-of-bounds slicing.
        let vn2 = "\u{FFFD}&\u{FFFD}AC".to_string();
        var_data.mnp.entry(20).or_default().insert(vn2.clone(), 5);
        let mut vm2 = VariationMap::new();
        let mut v2 = Variation::new();
        v2.cnt = 5;
        vm2.map.insert(vn2, v2);
        var_data.non_insertion_variants.insert(20, vm2);

        let mut sc3 = Sclip::new();
        sc3.variation.cnt = 3;
        sc3.sequence = Some(vec![0xff, 0xfe, b'A', b'C']);
        var_data.soft_clips_3_end.insert(20, sc3);

        let mut sc5 = Sclip::new();
        sc5.variation.cnt = 3;
        // Reversed: [0xff, 0xfe, b'A', b'C'] at the end, length 8 >= mnt.len() (8)
        sc5.sequence = Some(vec![b'C', b'A', 0xfe, 0xff, b'A', b'A', b'A', b'A']);
        var_data.soft_clips_5_end.insert(28, sc5);

        adjust_mnp(&reference, "chr1", 100, &region, &config, &mut var_data);

        // Extreme `isize` bounds on `substr` and `substr_from`.
        let seq = b"ACGTACGT";
        assert_eq!(substr(seq, 1, isize::MAX), b"CGTACGT");
        assert_eq!(substr(seq, 0, isize::MAX), b"ACGTACGT");
        assert_eq!(substr(seq, isize::MIN, 3), b"ACG");
        assert_eq!(substr(seq, -isize::MAX, 3), b"ACG");
        assert_eq!(substr(seq, isize::MAX, 3), b"");
        assert_eq!(substr(seq, 2, isize::MIN), b"");
        assert_eq!(substr(seq, 2, -isize::MAX), b"");
        assert_eq!(substr(b"", isize::MIN, isize::MAX), b"");
        assert_eq!(substr(b"", isize::MAX, isize::MIN), b"");

        assert_eq!(substr_from(seq, isize::MIN), b"ACGTACGT");
        assert_eq!(substr_from(seq, -isize::MAX), b"ACGTACGT");
        assert_eq!(substr_from(seq, isize::MAX), b"");
        assert_eq!(substr_from(seq, 3), b"TACGT");
        assert_eq!(substr_from(seq, -3), b"CGT");
        assert_eq!(substr_from(b"", isize::MIN), b"");
        assert_eq!(substr_from(b"", isize::MAX), b"");
    }

    #[test]
    fn indel_desc_byte_parsers_match_all_12_legacy_regexes() {
        use super::{
            normalize_realignins_tn_into, parse_amp_atgc, parse_atgs_amp_atgs_end,
            parse_begin_minus_number, parse_begin_minus_number_any, parse_begin_plus_atgc,
            parse_caret_atgnc, parse_dup_num_atgc, parse_hash_atgc,
            parse_minus_number_amp_atgcs_end, parse_minus_number_atgnc_sv_atgnc_end,
            parse_up_number_end, strip_caret_digits_end,
        };

        let mut cases: Vec<String> = vec![
            "-12",
            "-12^ATG<dup34>CGT",
            "-12^ATN<inv5>CGN",
            "12^ATN<inv5>CGN",
            "-12^ATG<du>5>CGT",
            "-12^ATG<1234>CGT",
            "-12^ATG<a\nb5>CGT",
            "+ATN",
            "+NAT",
            "+AT<dup5>ATN",
            "+ATN&GC",
            "+AT&GCN",
            "-5^3^ACGT",
            "-5^^ACGT",
            "+AT^1#2",
            "+AT^1&2",
            "+AT^1&",
            "+AT&GC&TT",
            "-12^ATG&GC",
            "-12&GC&TT",
            "prefix-12&GC",
            "prefix+AT&GC",
            "+AT<dup5>GC&TT",
            "+AT<dup5>GC",
            "<dup0>A",
            "<dup12>ACGT",
            "&12&ACGT",
            "#12#ACGT",
            "-",
            "+",
            "^12",
            "^^12",
            "-12^34",
            "-12\n^ATG",
            "",
        ]
        .into_iter()
        .map(String::from)
        .collect();

        let tokens = [
            "", "+", "-", "1", "12", "^", "&", "#", "<dup5>", "<inv9>", "A", "AT", "ATN", "N", "GC",
        ];
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        for _ in 0..300 {
            let mut s = String::new();
            for _ in 0..5 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let idx = ((state >> 33) as usize) % tokens.len();
                s.push_str(tokens[idx]);
            }
            cases.push(s);
        }

        let mut tn_buf = String::new();
        for vn in &cases {
            let vn = vn.as_str();

            let exp1 = BEGIN_MINUS_NUMBER
                .captures(vn)
                .and_then(|c| c.get(1).map(|m| m.as_str()));
            assert_eq!(
                parse_begin_minus_number(vn),
                exp1,
                "BEGIN_MINUS_NUMBER mismatch on {vn:?}"
            );

            let exp2 = UP_NUMBER_END
                .captures(vn)
                .and_then(|c| c.get(1).map(|m| m.as_str()));
            assert_eq!(
                parse_up_number_end(vn),
                exp2,
                "UP_NUMBER_END mismatch on {vn:?}"
            );

            let exp3 = MINUS_NUMBER_ATGNC_SV_ATGNC_END
                .captures(vn)
                .and_then(|c| Some((c.get(1)?.as_str(), c.get(2)?.as_str())));
            assert_eq!(
                parse_minus_number_atgnc_sv_atgnc_end(vn),
                exp3,
                "MINUS_NUMBER_ATGNC_SV_ATGNC_END mismatch on {vn:?}"
            );

            let exp4 = BEGIN_MINUS_NUMBER_ANY
                .captures(vn)
                .and_then(|c| Some((c.get(1)?.as_str(), c.get(2)?.as_str())));
            assert_eq!(
                parse_begin_minus_number_any(vn),
                exp4,
                "BEGIN_MINUS_NUMBER_ANY mismatch on {vn:?}"
            );

            let exp5 = CARET_ATGNC
                .captures(vn)
                .and_then(|c| c.get(1).map(|m| m.as_str()));
            assert_eq!(
                parse_caret_atgnc(vn),
                exp5,
                "CARET_ATGNC mismatch on {vn:?}"
            );

            let exp6 = MINUS_NUMBER_AMP_ATGCS_END
                .captures(vn)
                .and_then(|c| c.get(1).map(|m| m.as_str()));
            assert_eq!(
                parse_minus_number_amp_atgcs_end(vn),
                exp6,
                "MINUS_NUMBER_AMP_ATGCS_END mismatch on {vn:?}"
            );

            let exp7 = BEGIN_PLUS_ATGC
                .captures(vn)
                .and_then(|c| c.get(1).map(|m| m.as_str()));
            assert_eq!(
                parse_begin_plus_atgc(vn),
                exp7,
                "BEGIN_PLUS_ATGC mismatch on {vn:?}"
            );

            let exp8 = DUP_NUM_ATGC
                .captures(vn)
                .and_then(|c| Some((c.get(1)?.as_str(), c.get(2)?.as_str())));
            assert_eq!(
                parse_dup_num_atgc(vn),
                exp8,
                "DUP_NUM_ATGC mismatch on {vn:?}"
            );

            let exp9 = AMP_ATGC
                .captures(vn)
                .and_then(|c| c.get(1).map(|m| m.as_str()));
            assert_eq!(parse_amp_atgc(vn), exp9, "AMP_ATGC mismatch on {vn:?}");

            let exp10 = HASH_ATGC
                .captures(vn)
                .and_then(|c| c.get(1).map(|m| m.as_str()));
            assert_eq!(parse_hash_atgc(vn), exp10, "HASH_ATGC mismatch on {vn:?}");

            let exp11 = ATGS_AMP_ATGS_END
                .captures(vn)
                .and_then(|c| c.get(1).map(|m| m.as_str()));
            assert_eq!(
                parse_atgs_amp_atgs_end(vn),
                exp11,
                "ATGS_AMP_ATGS_END mismatch on {vn:?}"
            );

            let exp12 = RE_CARET_DIGITS_END.replace(vn, "");
            assert_eq!(
                strip_caret_digits_end(vn),
                exp12.as_ref(),
                "RE_CARET_DIGITS_END mismatch on {vn:?}"
            );

            let legacy_tn = vn.strip_prefix('+').unwrap_or(vn).to_string();
            let legacy_tn = legacy_tn.replace(['&', '#'], "");
            let legacy_tn = RE_CARET_DIGITS_END.replace(&legacy_tn, "").to_string();
            let legacy_tn = legacy_tn.replace('^', "");
            normalize_realignins_tn_into(&mut tn_buf, vn);
            assert_eq!(
                tn_buf, legacy_tn,
                "normalize_realignins_tn_into mismatch on {vn:?}"
            );
        }
    }

    #[test]
    fn realignlgdel_clamps_ref_coverage_updates_to_loaded_span_on_extreme_deletion() {
        let seed_17 = b"ACTGACTGCTAGCTGAC"; // 17 bp non-homopolymer seed

        // First test a 500 kbp distant mate region (fast RED failure without GiB OOM),
        // then test a 200 Mbp distant mate region with config.indel_size = u32::MAX.
        for &(distant_start, indel_sz) in &[(500_050_u32, 600_000_u32), (200_000_050_u32, u32::MAX)]
        {
            let mut reference = Reference::new();
            reference.region_sequences.push(vec![b'A'; 100]);
            reference
                .loaded_regions
                .push(crate::reference::LoadedRegion {
                    chr: "chr1".to_string(),
                    sequence_start: 1,
                    sequence_end: 100,
                });

            let mut distant_seq = vec![b'T'; 100];
            distant_seq[10..10 + seed_17.len()].copy_from_slice(seed_17);
            reference.region_sequences.push(distant_seq);
            reference
                .loaded_regions
                .push(crate::reference::LoadedRegion {
                    chr: "chr1".to_string(),
                    sequence_start: distant_start,
                    sequence_end: distant_start + 99,
                });
            reference
                .seed
                .insert(seed_17.to_vec(), vec![distant_start + 10]);

            let mut soft_clips_3_end = BTreeMap::new();
            let mut sc3 = Sclip::new();
            sc3.variation.cnt = 5;
            sc3.sequence = Some(seed_17.to_vec());
            soft_clips_3_end.insert(50, sc3);

            let mut soft_clips_5_end = BTreeMap::new();
            let mut non_insertion_variants = crate::javamap::JavaHashMap::new();
            let mut insertion_variants = crate::javamap::JavaHashMap::new();
            let mut ref_coverage = rustc_hash::FxHashMap::default();
            ref_coverage.insert(49, 10);
            let mut svfdel = Vec::new();
            let mut svrdel = Vec::new();
            let mut splice = rustc_hash::FxHashSet::default();

            let mut config = crate::config::Config::default();
            config.indel_size = indel_sz;
            let region = crate::regions::Region {
                chr: "chr1".to_string(),
                start: Pos1(1),
                end: Pos1(100),
                gene: String::new(),
                amplicon: None,
            };

            crate::reference::reset_get_base_calls();
            let t0 = std::time::Instant::now();
            realignlgdel(
                None,
                &mut reference,
                "chr1",
                250_000_000,
                &region,
                &config,
                &mut non_insertion_variants,
                &mut insertion_variants,
                &mut ref_coverage,
                &mut soft_clips_5_end,
                &mut soft_clips_3_end,
                100,
                &mut svfdel,
                &mut svrdel,
                &mut splice,
            );
            let elapsed = t0.elapsed();
            let base_calls = crate::reference::get_base_calls();

            assert!(
                ref_coverage.len() <= 15_000,
                "ref_coverage must remain clamped on distant_start={distant_start}, got {} entries",
                ref_coverage.len()
            );
            assert!(
                base_calls < 10_000,
                "realignlgdel on distant_start={distant_start}, indel_sz={indel_sz} must query < 10,000 bases, got {base_calls}"
            );
            assert!(
                elapsed < std::time::Duration::from_secs(10),
                "realignlgdel on distant_start={distant_start}, indel_sz={indel_sz} hung: {elapsed:?}"
            );
            assert!(
                ref_coverage.get(&50).copied().unwrap_or(0) >= 5,
                "in-bounds breakpoint coverage at bp=50 must still be incremented"
            );
        }
    }

    #[test]
    fn test_realignlgins30_window_slice_small_max_rl_no_panic_and_multi_thousand_cluster_parity() {
        let mut btm = BTreeMap::new();
        btm.insert(10i32, 1i32);
        btm.insert(20i32, 2i32);
        assert_eq!(btree_range_inclusive(&btm, 25, 5).count(), 0);
        assert_eq!(btree_range_mut_inclusive(&mut btm, 25, 5).count(), 0);
        assert_eq!(
            btree_range_inclusive(&btm, 10, 20)
                .map(|(&k, &v)| (k, v))
                .collect::<Vec<_>>(),
            vec![(10, 1), (20, 2)]
        );

        let ref_len = 120_000usize;
        let motif = b"ACGTACGTAGCTAGCTTGCAACGTTAGCATGC";
        let ref_seq: Vec<u8> = (0..ref_len).map(|i| motif[i % motif.len()]).collect();
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: ref_len as u32,
            });
        reference.region_sequences.push(ref_seq);
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(10_000),
            end: Pos1(90_000),
            gene: String::new(),
            amplicon: None,
        };
        let config = crate::config::Config::default();

        // 1. Zero-panic sweep across max_read_length in 0..=5 (AR-07: lo_i64 > hi_i64 for 0..=2)
        for max_rl in 0..=5 {
            let mut sc5 = BTreeMap::new();
            let mut sc3 = BTreeMap::new();
            for p in [10_010, 10_013, 10_017, 10_020] {
                let mut s5 = Sclip::new();
                s5.variation.cnt = 5;
                s5.sequence = Some(b"TTAACCGGTTAACCGG".to_vec());
                sc5.insert(p, s5);
                let mut s3 = Sclip::new();
                s3.variation.cnt = 5;
                s3.sequence = Some(b"GGCCAATTGGCCAATT".to_vec());
                sc3.insert(p - 7, s3);
            }
            let mut non_ins = crate::javamap::JavaHashMap::new();
            let mut ins = crate::javamap::JavaHashMap::new();
            let mut cov = rustc_hash::FxHashMap::default();
            realignlgins30(
                None,
                &mut reference,
                "chr1",
                ref_len as u32,
                &region,
                &config,
                &mut non_ins,
                &mut ins,
                &mut cov,
                &mut sc5,
                &mut sc3,
                max_rl,
            );
            if max_rl <= 2 {
                assert!(
                    ins.is_empty(),
                    "max_rl={max_rl} has empty [lo_i64, hi_i64] window so no lgins30 call may fire"
                );
            }
        }

        // 2. Multi-thousand cluster window-slice parity + >1024 dense window fallback
        let mut sc5_base = BTreeMap::new();
        let mut sc3_base = BTreeMap::new();
        let ins_payload = b"GCTAGCTGATCGATCGATCGATCGATCGATCGATCG"; // 36 bp non-low-complexity
                                                                   // Plant matching 3'/5' consensus pairs at 25_000 and inside a >1024 dense cluster at 60_500
        for (idx, pos) in (12_000..88_000).step_by(30).enumerate() {
            let mut s5 = Sclip::new();
            s5.variation.cnt = ((idx % 7) + 2) as i32;
            s5.sequence = Some(b"ACGTACGTACGTACGT".to_vec());
            sc5_base.insert(pos, s5);
            let mut s3 = Sclip::new();
            s3.variation.cnt = ((idx % 5) + 2) as i32;
            s3.sequence = Some(b"TGCATGCATGCATGCA".to_vec());
            sc3_base.insert(pos + 3, s3);
        }
        // Dense >1024 3' cluster around 60_000..61_200 (within 2.5*500 = 1250 of p5=61_100)
        for pos in 60_000..61_150 {
            let mut s3 = Sclip::new();
            s3.variation.cnt = 2 + (pos % 4);
            s3.sequence = Some(b"TGCATGCATGCATGCA".to_vec());
            sc3_base.insert(pos, s3);
        }
        // Matching real 36bp insertion pair at p3=25_000, p5=25_000 (seq3 = payload[..24], seq5 = reverse(payload[12..]))
        {
            let mut s3 = Sclip::new();
            s3.variation.cnt = 12;
            s3.variation.hicnt = 12;
            s3.variation.qmean = 420.0;
            s3.variation.mqmean = 720.0;
            s3.variation.pmean = 240.0;
            s3.sequence = Some(ins_payload[..24].to_vec());
            sc3_base.insert(25_000, s3);

            let mut s5 = Sclip::new();
            s5.variation.cnt = 12;
            s5.variation.hicnt = 12;
            s5.variation.qmean = 420.0;
            s5.variation.mqmean = 720.0;
            s5.variation.pmean = 240.0;
            s5.sequence = Some(reverse(&ins_payload[12..]));
            sc5_base.insert(25_000, s5);
        }
        // Out-of-window noise beyond +-5000 must be ignored via btree_range_inclusive
        for pos in [1_000, 2_000, 105_000, 110_000] {
            let mut s5 = Sclip::new();
            s5.variation.cnt = 50;
            s5.sequence = Some(reverse(&ins_payload[12..]));
            sc5_base.insert(pos, s5);
            let mut s3 = Sclip::new();
            s3.variation.cnt = 50;
            s3.sequence = Some(ins_payload[..24].to_vec());
            sc3_base.insert(pos, s3);
        }

        let mut non_ins = crate::javamap::JavaHashMap::new();
        let mut ins = crate::javamap::JavaHashMap::new();
        let mut cov = rustc_hash::FxHashMap::default();
        reset_realign_lgins30_window_stats();
        realignlgins30(
            None,
            &mut reference,
            "chr1",
            ref_len as u32,
            &region,
            &config,
            &mut non_ins,
            &mut ins,
            &mut cov,
            &mut sc5_base,
            &mut sc3_base,
            500,
        );
        assert!(
            ins.contains_key(&24_999),
            "expected large insertion anchored at p5 - 1 = 24_999"
        );
        assert!(!ins.contains_key(&999) && !ins.contains_key(&104_999));
        let (window_elems_sum, candidate_steps, dense_fallbacks) = realign_lgins30_window_stats();
        // Quadratic baseline across 2,535 in-region p5 keys x 3,647 p3 keys is > 9.24 million;
        // partition_point window slicing keeps window elements < 250k and candidate steps < 350k
        // deterministically on any host while still exercising the >1024 dense fallback!
        assert!(
            window_elems_sum > 0 && window_elems_sum < 250_000,
            "expected bounded partition_point window sum (< 250_000 vs 9.24M quadratic), got {window_elems_sum}"
        );
        assert!(
            candidate_steps > 0 && candidate_steps < 350_000,
            "expected bounded candidate probe steps (< 350_000 vs 9.24M quadratic), got {candidate_steps}"
        );
        assert!(
            dense_fallbacks > 0,
            "expected >1024 dense cluster around 60k..61.15k to exercise tmp3_sorted fallback"
        );
    }

    #[test]
    fn test_realignlgins30_preserves_sc3_conseq_side_effect_when_seq5_short() {
        let mut reference = Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 1000,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'G'; 1000]);
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(50),
            end: crate::types::Pos1(500),
            gene: String::new(),
            amplicon: None,
        };
        let config = crate::config::Config::default();
        let mut non_ins = crate::javamap::JavaHashMap::new();
        let mut ins = crate::javamap::JavaHashMap::new();
        let mut cov = rustc_hash::FxHashMap::default();
        let mut soft_clips_5_end = BTreeMap::new();
        let mut soft_clips_3_end = BTreeMap::new();

        // Direct slice check on `find_conseq_slice`:
        let (adapt_f, adapt_r) = fill_adaptor_sets(&[]);
        let mut probe_sc = Sclip::new();
        probe_sc.variation.cnt = 6;
        for (idx, &b) in b"ACGTACGT".iter().enumerate() {
            let mut nt = BTreeMap::new();
            nt.insert(b, 10);
            probe_sc.nt.insert(idx as i32, nt);
        }
        assert_eq!(
            crate::variations::util::find_conseq_slice(&mut probe_sc, 5, &adapt_f, &adapt_r, false),
            b"ACGTACGT"
        );

        // p5 = 100 has consensus len 8 <= 10 (non-low-complexity so sc5.used remains false).
        let mut sc5 = Sclip::new();
        sc5.variation.cnt = 6;
        for (idx, &b) in b"ACGTACGT".iter().enumerate() {
            let mut nt = BTreeMap::new();
            nt.insert(b, 10);
            sc5.nt.insert(idx as i32, nt);
        }
        soft_clips_5_end.insert(100, sc5);

        // p3 = 105 is 15-bp poly-A (> 12 bp), so `find_conseq_slice(sc3v, 3, ...)` MUST still
        // execute and set `soft_clips_3_end[&105].used = true` even though `seq5.len() == 8 <= 10`.
        let mut sc3 = Sclip::new();
        sc3.variation.cnt = 6;
        for idx in 0..15 {
            let mut nt = BTreeMap::new();
            nt.insert(b'A', 10);
            sc3.nt.insert(idx, nt);
        }
        soft_clips_3_end.insert(105, sc3);

        realignlgins30(
            None,
            &mut reference,
            "chr1",
            1000,
            &region,
            &config,
            &mut non_ins,
            &mut ins,
            &mut cov,
            &mut soft_clips_5_end,
            &mut soft_clips_3_end,
            150,
        );
        assert!(
            soft_clips_3_end[&105].used,
            "realignlgins30 must run find_conseq on sc3 before checking seq5.len() <= 10"
        );
        assert!(!soft_clips_5_end[&100].used);

        // Verify `find_mm5` and `find_mm3` on invalid UTF-8 bytes (`0xFF`).
        let mut mm_sc5 = BTreeMap::new();
        let res5 = find_mm5(
            &reference,
            "chr1",
            20,
            &[b'G', b'G', b'C', 0xFF],
            &mut mm_sc5,
        );
        assert_eq!(res5.mismatches.len(), 2);
        assert_eq!(res5.mismatches[0].mismatch_sequence, "\u{FFFD}");
        assert_eq!(res5.mismatches[1].mismatch_sequence, "C\u{FFFD}");

        let mut mm_sc3 = BTreeMap::new();
        let res3 = find_mm3(
            &reference,
            "chr1",
            20,
            &[0xFF, b'C', b'G', b'G'],
            &mut mm_sc3,
        );
        assert_eq!(res3.mismatches.len(), 2);
        assert_eq!(res3.mismatches[0].mismatch_sequence, "\u{FFFD}");
        assert_eq!(res3.mismatches[1].mismatch_sequence, "\u{FFFD}C");

        let mut stack_buf = crate::types::StackBuf::<16>::new();
        let mut lossy_slot = String::new();
        let mut heap_slot = String::new();
        assert_eq!(
            format_compact_mismatch_key(
                &[0xFF, b'C'],
                &mut stack_buf,
                &mut lossy_slot,
                &mut heap_slot,
            ),
            "\u{FFFD}C"
        );
        assert_eq!(
            format_compact_mismatch_key(
                &[b'C', 0xFF],
                &mut stack_buf,
                &mut lossy_slot,
                &mut heap_slot,
            ),
            "C&\u{FFFD}"
        );
    }

    mod wave4_task_2d_tests {
        use super::*;
        use std::collections::HashMap;

        const TRUSEQ_ADAPTER_3P: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
        // Outward-from-5'-junction consensus (`sclip5.nt[0..]`) for a read whose 5' soft-clip
        // ends with `reverse_complement(TRUSEQ_ADAPTER_3P)` right at the aligned boundary:
        // `seed = final_seq[0..6] = b"TCTAGC"`, `seed.reverse() = b"CGATCT" = rc(b"AGATCG")`.
        const TRUSEQ_ADAPTER_5P: &[u8] = b"TCTAGCCTTCTCGTGTGCAGACTTGAGGTCAGTG";

        fn fresh_sclip_with_nt(seq: &[u8], cnt: i32) -> Sclip {
            let mut sc = Sclip::new();
            sc.variation.cnt = cnt;
            sc.variation.hicnt = cnt;
            sc.variation.fwd = cnt / 2;
            sc.variation.rev = cnt - cnt / 2;
            sc.variation.qmean = 35.0 * (cnt as f64);
            sc.variation.mqmean = 60.0 * (cnt as f64);
            sc.variation.pmean = 25.0 * (cnt as f64);
            for (idx, &b) in seq.iter().enumerate() {
                sc.nt.insert(idx as i32, BTreeMap::from([(b, cnt)]));
            }
            assert!(sc.sequence.is_none());
            sc
        }

        fn build_patterned_ref(chr: &str, len: usize) -> (Reference, Vec<u8>) {
            let motif = b"ACGTTGCAAGCTTAGCGATCGATCCGTAAGCT";
            let seq: Vec<u8> = (0..len).map(|i| motif[i % motif.len()]).collect();
            let mut reference = Reference::new();
            reference
                .loaded_regions
                .push(crate::reference::LoadedRegion {
                    chr: chr.to_string(),
                    sequence_start: 1,
                    sequence_end: len as u32,
                });
            reference.region_sequences.push(seq.clone());
            reference
                .reference_sequences
                .insert(chr.to_string(), seq.clone());
            (reference, seq)
        }

        /// End-to-end `PipelineTail::Full` (`adjust_mnp` -> `realign_indels` ->
        /// `sv::find_all_sv_paths` -> `adj_snv`) + per-site verification of all 10 flipped
        /// `realign.rs` `find_conseq*` sites (`AstraZeneca-NGS/VarDictJava#240`,
        /// `AstraZeneca-NGS/VarDictJava#241`, `AstraZeneca-NGS/VarDict#119`,
        /// `PolinaBevad/VarDictJava@92c62cf6`).
        #[test]
        fn pipeline_tail_and_all_10_realign_sites_strip_3p_and_5p_truseq_adapters() {
            let chr = "chr1";
            let ref_len = 1_000usize;
            let region = crate::regions::Region {
                chr: chr.to_string(),
                start: Pos1(1),
                end: Pos1(ref_len as u32),
                gene: String::new(),
                amplicon: None,
            };
            let chr_lengths = HashMap::from([(chr.to_string(), ref_len)]);

            // 1. End-to-end `PipelineTail::Full` memoization proof:
            // `adjust_mnp` runs FIRST (`lib.rs:754`) on soft-clips at MNP boundaries (pos 100 3'
            // and pos 102 5'). Construct `soft_clips_3_end[100]` as `[20-bp TruSeq adapter + 15-bp
            // reference overhang at 100..=114]` (`AstraZeneca-NGS/VarDictJava#240` *BRCA2* chimera
            // pattern): if `adjust_mnp` poisons `Sclip.sequence` with `AdaptorSet::default()`,
            // `realign_indels` (`realignlgins` `find_bi`) calls a false `+20 bp` TruSeq insertion!
            let run_pipeline_tail = |compat: crate::config::CompatProfile,
                                     adaptors: Vec<String>| {
                let (mut reference, mut ref_seq) = build_patterned_ref(chr, ref_len);
                ref_seq[99] = b'A';
                ref_seq[100] = b'A';
                reference.region_sequences[0].clone_from(&ref_seq);
                reference
                    .reference_sequences
                    .insert(chr.to_string(), ref_seq.clone());

                let mut chimera_3p = TRUSEQ_ADAPTER_3P[..20].to_vec();
                chimera_3p.extend_from_slice(&ref_seq[99..114]); // 1-based 100..=114

                let mut vd = crate::variations::VariationData::default();
                vd.max_read_length = 150;
                vd.sv_structures_filtered = true;
                vd.ref_coverage.insert(99, 30);
                vd.ref_coverage.insert(100, 30);
                vd.ref_coverage.insert(102, 30);

                // Non-empty `vd.mnp` so `adjust_mnp` enters its loop and calls `find_conseq_sets`
                // on `soft_clips_3_end[100]` (`:6016`) and `soft_clips_5_end[102]` (`:6061`)!
                vd.mnp.entry(100).or_default().insert("G&T".to_string(), 8);
                let mut mnp_var = Variation::new();
                mnp_var.cnt = 8;
                mnp_var.hicnt = 8;
                mnp_var.fwd = 4;
                mnp_var.rev = 4;
                mnp_var.qmean = 280.0;
                mnp_var.mqmean = 480.0;
                mnp_var.pmean = 200.0;
                vd.non_insertion_variants
                    .get_or_put_with(100, crate::variations::VariationMap::new)
                    .map
                    .insert("G&T".to_string(), mnp_var);

                vd.soft_clips_3_end
                    .insert(100, fresh_sclip_with_nt(&chimera_3p, 6));
                vd.soft_clips_5_end
                    .insert(102, fresh_sclip_with_nt(TRUSEQ_ADAPTER_5P, 6));

                // Also place unused 5' & 3' TruSeq clips at 600 & 620 untouched until `adj_snv`
                vd.soft_clips_5_end
                    .insert(600, fresh_sclip_with_nt(&TRUSEQ_ADAPTER_5P[..6], 4));
                vd.soft_clips_3_end
                    .insert(620, fresh_sclip_with_nt(&TRUSEQ_ADAPTER_3P[..6], 4));

                let mut cfg = crate::config::Config::default();
                cfg.min_reads = 2;
                cfg.adaptor = adaptors;
                cfg.compat = compat;

                adjust_mnp(&reference, chr, ref_len as u32, &region, &cfg, &mut vd);
                realign_indels(
                    None,
                    &mut reference,
                    chr,
                    ref_len as u32,
                    &region,
                    &cfg,
                    &mut vd,
                );
                crate::sv::find_all_sv_paths(
                    &mut vd,
                    &[],
                    &mut reference,
                    chr,
                    ref_len as u32,
                    &region,
                    &cfg,
                    &chr_lengths,
                )
                .expect("find_all_sv_paths must succeed");
                adj_snv(&reference, chr, &cfg, &mut vd);
                (vd, chimera_3p)
            };

            let truseq_vec = vec![String::from_utf8_lossy(TRUSEQ_ADAPTER_3P).into_owned()];

            // Default `COMPAT_VARDICTJAVA_1_8_3`: `adjust_mnp` memoizes unscreened TruSeq consensus,
            // allowing `realignlgins` to assemble a false `+20 bp` TruSeq insertion!
            let (vd_legacy, expected_chimera_3p) =
                run_pipeline_tail(crate::config::COMPAT_VARDICTJAVA_1_8_3, truseq_vec.clone());
            assert_eq!(
                vd_legacy.soft_clips_3_end[&100].sequence.as_deref(),
                Some(expected_chimera_3p.as_slice())
            );
            assert_eq!(
                vd_legacy.soft_clips_5_end[&102].sequence.as_deref(),
                Some(TRUSEQ_ADAPTER_5P)
            );
            assert!(
                !vd_legacy.insertion_variants.is_empty(),
                "legacy COMPAT_VARDICTJAVA_1_8_3 reproduces false TruSeq adapter insertion"
            );

            // `COMPAT_OFF`: `adjust_mnp` strips both 3' and 5' TruSeq adapter consensuses to `b""`
            // on the first call, preventing memoization poisoning across `realign_indels`, `sv`, and `adj_snv`!
            let (vd_off, _) = run_pipeline_tail(crate::config::COMPAT_OFF, truseq_vec.clone());
            assert_eq!(
                vd_off.soft_clips_3_end[&100].sequence.as_deref(),
                Some(&b""[..]),
                "adjust_mnp must pass fill_adaptor_sets and dir=3 so Sclip.sequence is stripped to empty"
            );
            assert_eq!(
                vd_off.soft_clips_5_end[&102].sequence.as_deref(),
                Some(&b""[..]),
                "adjust_mnp must pass fill_adaptor_sets and dir=5 so Sclip.sequence is stripped to empty"
            );
            assert_eq!(
                vd_off.soft_clips_5_end[&600].sequence.as_deref(),
                Some(&b""[..]),
                "adj_snv must pass fill_adaptor_sets and dir=5 on soft_clips_5_end"
            );
            assert_eq!(
                vd_off.soft_clips_3_end[&620].sequence.as_deref(),
                Some(&b""[..]),
                "adj_snv must pass fill_adaptor_sets and dir=3 on soft_clips_3_end"
            );
            assert!(
                vd_off.insertion_variants.is_empty(),
                "COMPAT_OFF must suppress the false TruSeq adapter-chimera insertion"
            );

            // Negative control: empty `--adaptor` leaves non-adapter clips untouched under `COMPAT_OFF`.
            let (vd_no_adaptor, expected_no_adapt_3p) =
                run_pipeline_tail(crate::config::COMPAT_OFF, Vec::new());
            assert_eq!(
                vd_no_adaptor.soft_clips_3_end[&100].sequence.as_deref(),
                Some(expected_no_adapt_3p.as_slice())
            );
            assert_eq!(
                vd_no_adaptor.soft_clips_5_end[&102].sequence.as_deref(),
                Some(TRUSEQ_ADAPTER_5P)
            );

            // 2. Direct per-site check on remaining 6 `realign.rs` sites:
            //    `realigndel` (5' `:2207` & 3' `:2271`), `realignins` (5' `:2773` & 3' `:2831`),
            //    and `realignlgins` (5' `:4343` & 3' `:4643`).
            let mut cfg_off = crate::config::Config::default();
            cfg_off.min_reads = 2;
            cfg_off.adaptor = truseq_vec;
            cfg_off.compat = crate::config::COMPAT_OFF;

            // (a) `realigndel` 5' & 3' sites: deletion "-4" at p=200 where ref[200..=203] != ref[204..=207]
            {
                let (mut reference, mut ref_seq) = build_patterned_ref(chr, ref_len);
                ref_seq[199..203].copy_from_slice(b"AAAA"); // 1-based 200..=203
                ref_seq[203..207].copy_from_slice(b"CCCC"); // 1-based 204..=207 (`sanpseq` starts with 'C' != 'A'; `wupseq` ends with 'A' != 'C')
                reference.region_sequences[0].clone_from(&ref_seq);
                reference
                    .reference_sequences
                    .insert(chr.to_string(), ref_seq);

                let mut del_counts = BTreeMap::new();
                del_counts.insert(
                    200,
                    rustc_hash::FxHashMap::from_iter([("-4".to_string(), 5)]),
                );
                let mut non_ins = crate::javamap::JavaHashMap::new();
                get_variation(&mut non_ins, 200, "-4").cnt = 5;
                let mut ref_cov = rustc_hash::FxHashMap::default();
                let mut sc5 = BTreeMap::from([(204, fresh_sclip_with_nt(TRUSEQ_ADAPTER_5P, 4))]);
                let mut sc3 = BTreeMap::from([(200, fresh_sclip_with_nt(TRUSEQ_ADAPTER_3P, 4))]);

                realigndel(
                    None,
                    &del_counts,
                    &reference,
                    chr,
                    ref_len as u32,
                    &cfg_off,
                    &mut non_ins,
                    &mut ref_cov,
                    &mut sc5,
                    &mut sc3,
                    150,
                );
                assert_eq!(
                    sc5[&204].sequence.as_deref(),
                    Some(&b""[..]),
                    "realigndel 5' site must pass dir=5 under adaptor_all_consensus_dirs"
                );
                assert_eq!(
                    sc3[&200].sequence.as_deref(),
                    Some(&b""[..]),
                    "realigndel 3' site must pass dir=3 under adaptor_all_consensus_dirs"
                );
            }

            // (b) `realignins` 5' & 3' sites: insertion "+TTTT" at p=300 where ref[300]='G', ref[301]='C'
            {
                let (mut reference, mut ref_seq) = build_patterned_ref(chr, ref_len);
                ref_seq[299] = b'G'; // 1-based 300 != 'T' (end of wupseq) -> sc5p pushes 301
                ref_seq[300] = b'C'; // 1-based 301 != 'T' (start of sanpseq) -> sc3p pushes 301
                reference.region_sequences[0].clone_from(&ref_seq);
                reference
                    .reference_sequences
                    .insert(chr.to_string(), ref_seq);

                let mut ins_counts = BTreeMap::new();
                ins_counts.insert(
                    300,
                    rustc_hash::FxHashMap::from_iter([("+TTTT".to_string(), 5)]),
                );
                let mut ins_vars = crate::javamap::JavaHashMap::new();
                get_variation(&mut ins_vars, 300, "+TTTT").cnt = 5;
                let mut non_ins = crate::javamap::JavaHashMap::new();
                let mut ref_cov = rustc_hash::FxHashMap::default();
                let mut sc5 = BTreeMap::from([(301, fresh_sclip_with_nt(TRUSEQ_ADAPTER_5P, 4))]);
                let mut sc3 = BTreeMap::from([(301, fresh_sclip_with_nt(TRUSEQ_ADAPTER_3P, 4))]);

                realignins(
                    None,
                    &ins_counts,
                    &reference,
                    chr,
                    ref_len as u32,
                    &cfg_off,
                    &mut ins_vars,
                    &mut non_ins,
                    &mut ref_cov,
                    &mut sc5,
                    &mut sc3,
                    150,
                );
                assert_eq!(
                    sc5[&301].sequence.as_deref(),
                    Some(&b""[..]),
                    "realignins 5' site must pass dir=5 under adaptor_all_consensus_dirs"
                );
                assert_eq!(
                    sc3[&301].sequence.as_deref(),
                    Some(&b""[..]),
                    "realignins 3' site must pass dir=3 under adaptor_all_consensus_dirs"
                );
            }

            // (c) `realignlgins` 5' & 3' sites
            {
                let (mut reference, _) = build_patterned_ref(chr, ref_len);
                let mut non_ins = crate::javamap::JavaHashMap::new();
                let mut ins_vars = crate::javamap::JavaHashMap::new();
                let mut ref_cov = rustc_hash::FxHashMap::default();
                let mut sc5 = BTreeMap::from([(400, fresh_sclip_with_nt(TRUSEQ_ADAPTER_5P, 5))]);
                let mut sc3 = BTreeMap::from([(450, fresh_sclip_with_nt(TRUSEQ_ADAPTER_3P, 5))]);
                let mut svfdup = Vec::new();
                let mut svrdup = Vec::new();
                let mut splice = rustc_hash::FxHashSet::default();

                realignlgins(
                    None,
                    &mut reference,
                    chr,
                    ref_len as u32,
                    &region,
                    &cfg_off,
                    &mut non_ins,
                    &mut ins_vars,
                    &mut ref_cov,
                    &mut sc5,
                    &mut sc3,
                    150,
                    &mut svfdup,
                    &mut svrdup,
                    &mut splice,
                );
                assert_eq!(
                    sc5[&400].sequence.as_deref(),
                    Some(&b""[..]),
                    "realignlgins 5' site must pass dir=5 under adaptor_all_consensus_dirs"
                );
                assert_eq!(
                    sc3[&450].sequence.as_deref(),
                    Some(&b""[..]),
                    "realignlgins 3' site must pass dir=3 under adaptor_all_consensus_dirs"
                );
            }
        }

        /// Verifies `Variation::pre_anchored_dup` is stamped on symbolic `<dupN>` entries emitted
        /// at `bi = bp - 1` by both 5' (`:4460`) and 3' (`:4784`) `realignlgins` paths under
        /// `canonical_sv_vcf_anchoring` (`clintval/vartovcf#192`).
        #[test]
        fn realignlgins_marks_pre_anchored_dup_on_5p_and_3p_symbolic_dups() {
            let chr = "chr1";
            let ref_len = 1_200usize;
            let region = crate::regions::Region {
                chr: chr.to_string(),
                start: Pos1(1),
                end: Pos1(ref_len as u32),
                gene: String::new(),
                amplicon: None,
            };

            let run_lgins = |compat: crate::config::CompatProfile, five_prime: bool| {
                let (mut reference, mut ref_seq) = build_patterned_ref(chr, ref_len);
                // Distinct flanking bases at 299 ('G') vs 600 ('T') and 699 ('C') vs 999 ('A')
                // so homology shift stops cleanly at exact breakpoints.
                ref_seq[298] = b'G'; // 1-based 299
                ref_seq[599] = b'T'; // 1-based 600
                let anchor_581_600 = b"CGATCGTTAACCGGTTAACC"; // 20 bp at 1-based 581..=600
                ref_seq[580..600].copy_from_slice(anchor_581_600);
                let anchor_300_319 = b"TTAACCGGTTAACCGATCGT"; // 20 bp at 1-based 300..=319
                ref_seq[299..319].copy_from_slice(anchor_300_319);

                reference.region_sequences[0].clone_from(&ref_seq);
                reference
                    .reference_sequences
                    .insert(chr.to_string(), ref_seq);

                let mut sc5 = BTreeMap::new();
                let mut sc3 = BTreeMap::new();
                if five_prime {
                    // 5' clip at p = 300 matching 3' end of [300..=600] (`bi = 600`, `dir = -1`):
                    // `find_match` reverses `seq` when `dir == -1`, so `sc5` consensus is `reverse(anchor_581_600)`.
                    let mut rev_581_600 = anchor_581_600.to_vec();
                    rev_581_600.reverse();
                    reference
                        .seed
                        .insert_for_test(&anchor_581_600[3..20], vec![584]);
                    sc5.insert(300, fresh_sclip_with_nt(&rev_581_600, 6));
                } else {
                    // 3' clip at p = 601 matching 5' start of [300..=600] (`bi = 300`, `dir = 1`):
                    reference
                        .seed
                        .insert_for_test(&anchor_300_319[3..20], vec![303]);
                    sc3.insert(601, fresh_sclip_with_nt(anchor_300_319, 6));
                }

                let mut cfg = crate::config::Config::default();
                cfg.min_reads = 2;
                cfg.sv_min_len = 100;
                cfg.compat = compat;

                let mut non_ins = crate::javamap::JavaHashMap::new();
                let mut ins_vars = crate::javamap::JavaHashMap::new();
                let mut ref_cov =
                    rustc_hash::FxHashMap::from_iter([(299, 25), (300, 25), (600, 25)]);
                let mut svfdup = Vec::new();
                let mut svrdup = Vec::new();
                let mut splice = rustc_hash::FxHashSet::default();

                realignlgins(
                    None,
                    &mut reference,
                    chr,
                    ref_len as u32,
                    &region,
                    &cfg,
                    &mut non_ins,
                    &mut ins_vars,
                    &mut ref_cov,
                    &mut sc5,
                    &mut sc3,
                    150,
                    &mut svfdup,
                    &mut svrdup,
                    &mut splice,
                );
                ins_vars
            };

            for five_prime in [true, false] {
                let ins_leg = run_lgins(crate::config::COMPAT_VARDICTJAVA_1_8_3, five_prime);
                let (leg_desc, leg_var) = ins_leg
                    .get(&299)
                    .expect("realignlgins must anchor symbolic <dupN> at bi = 299")
                    .map
                    .iter()
                    .next()
                    .unwrap();
                assert!(leg_desc.contains("<dup201>"), "unexpected desc: {leg_desc}");
                assert!(
                    !leg_var.pre_anchored_dup,
                    "COMPAT_VARDICTJAVA_1_8_3 must leave pre_anchored_dup=false (five_prime={five_prime})"
                );

                let ins_off = run_lgins(crate::config::COMPAT_OFF, five_prime);
                let (off_desc, off_var) = ins_off
                    .get(&299)
                    .expect("realignlgins must anchor symbolic <dupN> at bi = 299")
                    .map
                    .iter()
                    .next()
                    .unwrap();
                assert_eq!(off_desc, leg_desc);
                assert!(
                    off_var.pre_anchored_dup,
                    "COMPAT_OFF must mark pre_anchored_dup=true on realignlgins <dupN> (five_prime={five_prime})"
                );
            }
        }

        #[test]
        fn wave5_3c_switch24_realigndel_reset_clears_extracnt_under_reconcile_strand_and_hq_sums() {
            // AstraZeneca-NGS/VarDictJava#316: realigndel's no_passing_reads ref absorption
            // at realign.rs:2400 must clear extracnt via reset_counts_compat(true) when
            // reconcile_strand_and_hq_sums is active, while keeping legacy extracnt untouched.
            use noodles::bam::{self, bai};
            use noodles::csi::binning_index::{
                index::reference_sequence::index::LinearIndex, Indexer,
            };
            use noodles::sam;
            use noodles::sam::alignment::io::Write as _;
            use std::num::NonZeroUsize;

            let tmp = tempfile::tempdir().unwrap();
            let bam_path = tmp.path().join("empty.bam");
            let hd = sam::Header::builder()
                .add_reference_sequence(
                    "chr1",
                    sam::header::record::value::Map::<
                        sam::header::record::value::map::ReferenceSequence,
                    >::new(NonZeroUsize::new(500).unwrap()),
                )
                .build();
            let mut w = bam::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
            w.write_alignment_header(&hd).unwrap();
            w.try_finish().unwrap();
            let indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();
            let mut bai_path = bam_path.clone();
            bai_path.set_extension("bam.bai");
            bai::io::Writer::new(std::fs::File::create(&bai_path).unwrap())
                .write_index(&indexer.build(1))
                .unwrap();
            let bams = vec![bam_path.to_string_lossy().into_owned()];

            let run_case = |reconcile: bool| -> Variation {
                let (reference, _) = build_patterned_ref("chr1", 500);
                let ref_ch = (reference.get_base("chr1", 100).unwrap() as char).to_string();
                let mut pos_del = BTreeMap::new();
                pos_del.insert(
                    100,
                    rustc_hash::FxHashMap::from_iter([("-10".to_string(), 10)]),
                );

                let mut non_ins = crate::javamap::JavaHashMap::new();
                let mut vm = VariationMap::new();
                let mut h = Variation::new();
                h.cnt = 2;
                h.hicnt = 2;
                h.fwd = 1;
                h.rev = 1;
                h.extracnt = 7;
                vm.map.insert(ref_ch.clone(), h);
                let mut del_v = Variation::new();
                del_v.cnt = 10;
                del_v.hicnt = 10;
                del_v.fwd = 5;
                del_v.rev = 5;
                vm.map.insert("-10".to_string(), del_v);
                non_ins.insert(100, vm);

                let mut ref_cov = rustc_hash::FxHashMap::from_iter([(100, 12)]);
                let mut sc5 = BTreeMap::new();
                let mut sc3 = BTreeMap::new();
                let cfg = crate::config::Config {
                    compat: crate::config::CompatProfile {
                        reconcile_strand_and_hq_sums: reconcile,
                        ..crate::config::COMPAT_VARDICTJAVA_1_8_3
                    },
                    ..crate::config::Config::default()
                };
                realigndel(
                    Some(&bams),
                    &pos_del,
                    &reference,
                    "chr1",
                    500,
                    &cfg,
                    &mut non_ins,
                    &mut ref_cov,
                    &mut sc5,
                    &mut sc3,
                    150,
                );
                non_ins.get(&100).unwrap().map.get(&ref_ch).unwrap().clone()
            };

            let leg_h = run_case(false);
            assert_eq!(leg_h.cnt, 0);
            assert_eq!(leg_h.extracnt, 7);

            let sw24_h = run_case(true);
            assert_eq!(sw24_h.cnt, 0);
            assert_eq!(sw24_h.extracnt, 0);
        }

        #[test]
        fn wave6_lane1_switch33_sclip_majority_count_first_rescues_realign_and_sv() {
            // 10-bp non-low-complexity soft-clip motif matching downstream reference after a 15-bp deletion:
            // At every position in 0..10, 20 reads support the true motif base (qmean = 33.0)
            // while 1 sequencing-error read has an alternate base with higher qmean = 38.0.
            let chr = "chr1";
            let ref_len = 500usize;
            let (mut base_ref, ref_seq) = build_patterned_ref(chr, ref_len);
            let region = crate::regions::Region {
                chr: chr.to_string(),
                start: Pos1(1),
                end: Pos1(ref_len as u32),
                gene: String::new(),
                amplicon: None,
            };
            // Deletion of 15 bp starting at 100 (deletes 100..=114), so 3' soft-clip at 100
            // has 10-bp consensus matching ref[115..=124] (`ref_seq[114..124]`).
            let clip_motif = &ref_seq[114..124];
            assert_eq!(clip_motif.len(), 10);
            assert!(!crate::variations::util::is_low_complex_seq(clip_motif));

            let build_noisy_sclip = |motif: &[u8]| -> Sclip {
                let mut sc = Sclip::new();
                sc.variation.cnt = 21;
                sc.variation.hicnt = 21;
                sc.variation.fwd = 11;
                sc.variation.rev = 10;
                sc.variation.qmean = 33.0 * 21.0;
                sc.variation.mqmean = 60.0 * 21.0;
                sc.variation.pmean = 25.0 * 21.0;
                for (idx, &true_b) in motif.iter().enumerate() {
                    // Pick an error base strictly greater in ASCII so it visits AFTER `true_b` in BTreeMap.
                    // `Variation.qmean` stores the accumulated Phred quality SUM (`nt * mean_qual`) matching
                    // `CigarParser` (`cigar/parse.rs:3133, 3191`): at staggered positions `4..=5`, 3 reads
                    // carry `true_b` at Q18 (`sum = 54.0`) vs 2 error reads carrying `'T'` at Q38 (`sum = 76.0`).
                    let err_b = b'T';
                    assert!(true_b < err_b);
                    if idx == 4 || idx == 5 {
                        sc.nt
                            .insert(idx as i32, BTreeMap::from([(true_b, 3), (err_b, 2)]));
                        let mut v_true = Variation::new();
                        v_true.cnt = 3;
                        v_true.qmean = 3.0 * 18.0;
                        let mut v_err = Variation::new();
                        v_err.cnt = 2;
                        v_err.qmean = 2.0 * 38.0;
                        sc.seq.insert(
                            idx as i32,
                            BTreeMap::from([(true_b, v_true), (err_b, v_err)]),
                        );
                    } else {
                        sc.nt
                            .insert(idx as i32, BTreeMap::from([(true_b, 20), (err_b, 1)]));
                        let mut v_true = Variation::new();
                        v_true.cnt = 20;
                        v_true.qmean = 20.0 * 33.0;
                        let mut v_err = Variation::new();
                        v_err.cnt = 1;
                        v_err.qmean = 1.0 * 38.0;
                        sc.seq.insert(
                            idx as i32,
                            BTreeMap::from([(true_b, v_true), (err_b, v_err)]),
                        );
                    }
                }
                sc
            };

            // Replace any 'T' in ref_seq[114..124] with 'C' so every motif base < 'T'.
            let mut clean_ref_seq = ref_seq;
            for b in &mut clean_ref_seq[114..124] {
                if *b == b'T' {
                    *b = b'C';
                }
            }
            // Ensure distinct boundary base so deletion doesn't left-shift past 100
            clean_ref_seq[98] = b'A'; // pos 99
            clean_ref_seq[113] = b'G'; // pos 114
            base_ref.region_sequences[0].clone_from(&clean_ref_seq);
            base_ref
                .reference_sequences
                .insert(chr.to_string(), clean_ref_seq.clone());
            let motif_no_t = &clean_ref_seq[114..124];

            let run_lgdel = |majority_first: bool| -> bool {
                let mut r = base_ref.clone();
                let cfg = crate::config::Config {
                    compat: crate::config::CompatProfile {
                        sclip_majority_count_first: majority_first,
                        ..crate::config::COMPAT_VARDICTJAVA_1_8_3
                    },
                    ..crate::config::Config::default()
                };
                let mut non_ins = crate::javamap::JavaHashMap::new();
                let mut ins = crate::javamap::JavaHashMap::new();
                let mut ref_cov = rustc_hash::FxHashMap::from_iter([(99, 30), (100, 30)]);
                let mut sc5 = BTreeMap::new();
                let mut sc3 = BTreeMap::from([(100, build_noisy_sclip(motif_no_t))]);
                let mut svfdel = Vec::new();
                let mut svrdel = Vec::new();
                let mut splice = rustc_hash::FxHashSet::default();

                realignlgdel(
                    None,
                    &mut r,
                    chr,
                    ref_len as u32,
                    &region,
                    &cfg,
                    &mut non_ins,
                    &mut ins,
                    &mut ref_cov,
                    &mut sc5,
                    &mut sc3,
                    150,
                    &mut svfdel,
                    &mut svrdel,
                    &mut splice,
                );
                non_ins
                    .get(&100)
                    .is_some_and(|vm| vm.map.contains_key("-15"))
            };

            assert!(
                !run_lgdel(false),
                "legacy sclip_majority_count_first=false destroys consensus via single Q38 error read"
            );
            assert!(
                run_lgdel(true),
                "sclip_majority_count_first=true must preserve 20-read majority consensus and rescue -15 deletion"
            );
        }

        #[test]
        fn wave6_lane1_switch37_adj_snv_requires_full_flank_and_min_2bp() {
            let chr = "chr1";
            let ref_len = 200usize;
            let mut ref_seq = vec![b'A'; ref_len];
            // 5' test sites:
            // Site 5A (1-bp sclip): SNV 'T' at pos 49, sclip5 at pos 50 = "T"
            // Site 5B (4-bp partial mismatch): SNV 'T' at pos 79, sclip5 at pos 80 = "TGTT"
            //   ref[78] = 'G' (matches seq[1]), ref[77] = 'C' (!= 'T'), ref[76] = 'A' (!= 'T')
            ref_seq[77] = b'G'; // 1-based 78
            ref_seq[76] = b'C'; // 1-based 77
            ref_seq[75] = b'A'; // 1-based 76
                                // Site 5C (4-bp full match): SNV 'T' at pos 109, sclip5 at pos 110 = "TGCA"
                                //   ref[108] = 'G', ref[107] = 'C', ref[106] = 'A'
            ref_seq[107] = b'G'; // 1-based 108
            ref_seq[106] = b'C'; // 1-based 107
            ref_seq[105] = b'A'; // 1-based 106

            // 3' test sites:
            // Site 3A (1-bp sclip): SNV 'T' at pos 130, sclip3 at pos 130 = "T"
            // Site 3B (4-bp partial mismatch): SNV 'T' at pos 150, sclip3 at pos 150 = "TGTT"
            //   ref[151] = 'G' (matches seq[1]), ref[152] = 'C' (!= 'T'), ref[153] = 'A' (!= 'T')
            ref_seq[150] = b'G'; // 1-based 151
            ref_seq[151] = b'C'; // 1-based 152
            ref_seq[152] = b'A'; // 1-based 153
                                 // Site 3C (4-bp full match): SNV 'T' at pos 170, sclip3 at pos 170 = "TGCA"
                                 //   ref[171] = 'G', ref[172] = 'C', ref[173] = 'A'
            ref_seq[170] = b'G'; // 1-based 171
            ref_seq[171] = b'C'; // 1-based 172
            ref_seq[172] = b'A'; // 1-based 173
                                 // Site 3D (out-of-bounds flank at contig end): SNV 'T' at pos 199, sclip3 at pos 199 = "TGCA"
                                 //   ref[200] = 'G' (matches seq[1]), pos 201..=202 out of bounds!
            ref_seq[199] = b'G'; // 1-based 200

            let mut reference = Reference::new();
            reference.loaded_regions.push(LoadedRegion {
                chr: chr.to_string(),
                sequence_start: 1,
                sequence_end: ref_len as u32,
            });
            reference.region_sequences.push(ref_seq.clone());
            reference
                .reference_sequences
                .insert(chr.to_string(), ref_seq);

            let run_case = |full_match: bool| -> crate::variations::VariationData {
                let mut vd = crate::variations::VariationData::default();
                for snv_pos in [2, 49, 79, 109, 130, 150, 170, 199] {
                    let mut snv = Variation::new();
                    snv.cnt = 2;
                    snv.fwd = 2;
                    vd.non_insertion_variants
                        .get_or_put_with(snv_pos, crate::variations::VariationMap::new)
                        .map
                        .insert("T".to_string(), snv);
                    vd.ref_coverage.insert(snv_pos, 10);
                }

                // 5' soft-clips:
                // Site 5D (out-of-bounds flank near start): SNV 'T' at pos 2, sclip5 at pos 3 = "TAAA"
                //   k=1 -> pos 1 ('A' matches), k=2 -> pos 0 (None -> out of bounds)
                vd.soft_clips_5_end
                    .insert(3, fresh_sclip_with_nt(b"TAAA", 3));
                vd.soft_clips_5_end.insert(50, fresh_sclip_with_nt(b"T", 3));
                vd.soft_clips_5_end
                    .insert(80, fresh_sclip_with_nt(b"TGTT", 3));
                vd.soft_clips_5_end
                    .insert(110, fresh_sclip_with_nt(b"TGCA", 3));

                // 3' soft-clips:
                vd.soft_clips_3_end
                    .insert(130, fresh_sclip_with_nt(b"T", 4));
                vd.soft_clips_3_end
                    .insert(150, fresh_sclip_with_nt(b"TGTT", 4));
                vd.soft_clips_3_end
                    .insert(170, fresh_sclip_with_nt(b"TGCA", 4));
                vd.soft_clips_3_end
                    .insert(199, fresh_sclip_with_nt(b"TGCA", 4));

                let cfg = crate::config::Config {
                    compat: crate::config::CompatProfile {
                        adj_snv_full_sclip_match: full_match,
                        ..crate::config::COMPAT_VARDICTJAVA_1_8_3
                    },
                    ..crate::config::Config::default()
                };
                adj_snv(&reference, chr, &cfg, &mut vd);
                vd
            };

            let snv_cnt = |vd: &crate::variations::VariationData, pos: i32| -> i32 {
                vd.non_insertion_variants
                    .get(&pos)
                    .unwrap()
                    .map
                    .get("T")
                    .unwrap()
                    .cnt
            };

            // Legacy VarDictJava v1.8.3 (`adj_snv_full_sclip_match = false`): lifts ALL 8 sites
            // because len==1 skips flanking check and len>1 checks ONLY seq[1]!
            let vd_leg = run_case(false);
            for pos in [2, 49, 79, 109] {
                assert_eq!(snv_cnt(&vd_leg, pos), 5, "legacy 5' site at {pos}");
            }
            for pos in [130, 150, 170, 199] {
                assert_eq!(snv_cnt(&vd_leg, pos), 6, "legacy 3' site at {pos}");
            }

            // Switch 37 (`adj_snv_full_sclip_match = true`): rejects 1-bp, partial-flank mismatch,
            // and out-of-bounds flank clips, while rescuing ONLY full-flank-matching 4-bp clips (109 & 170)!
            let vd_full = run_case(true);
            for rejected_5 in [2, 49, 79] {
                assert_eq!(
                    snv_cnt(&vd_full, rejected_5),
                    2,
                    "full_match must reject 5' noise clip for SNV at {rejected_5}"
                );
                assert_eq!(vd_full.ref_coverage[&rejected_5], 10);
            }
            assert!(!vd_full.soft_clips_5_end[&3].used);
            assert!(!vd_full.soft_clips_5_end[&50].used);
            assert!(!vd_full.soft_clips_5_end[&80].used);

            assert_eq!(
                snv_cnt(&vd_full, 109),
                5,
                "full_match must rescue 5' 4-bp clip whose seq[1..4] all match reference"
            );
            assert_eq!(vd_full.ref_coverage[&109], 13);
            assert!(vd_full.soft_clips_5_end[&110].used);

            for rejected_3 in [130, 150, 199] {
                assert_eq!(
                    snv_cnt(&vd_full, rejected_3),
                    2,
                    "full_match must reject 3' noise clip for SNV at {rejected_3}"
                );
                assert_eq!(vd_full.ref_coverage[&rejected_3], 10);
                assert!(!vd_full.soft_clips_3_end[&rejected_3].used);
            }
            assert_eq!(
                snv_cnt(&vd_full, 170),
                6,
                "full_match must rescue 3' 4-bp clip whose seq[1..4] all match reference"
            );
            assert_eq!(vd_full.ref_coverage[&170], 14);
            assert!(vd_full.soft_clips_3_end[&170].used);
        }

        #[test]
        fn wave6_lane1_is_match_and_is_match_ref_fastpath_matches_oracle() {
            fn is_match_oracle(seq1: &[u8], seq2: &[u8], dir: i32, mm_limit: i32) -> bool {
                let clean_seq2: Vec<u8> = seq2
                    .iter()
                    .copied()
                    .filter(|&b| b != b'#' && b != b'^')
                    .collect();
                let mut mm = 0;
                let limit = seq1.len().min(clean_seq2.len());
                for n in 0..limit {
                    let idx2 = if dir == -1 {
                        clean_seq2.len().saturating_sub(1).saturating_sub(n)
                    } else {
                        n
                    };
                    if let (Some(&base1), Some(&base2)) = (seq1.get(n), clean_seq2.get(idx2)) {
                        if base1 != base2 {
                            mm += 1;
                        }
                    }
                }
                if seq1.is_empty() {
                    return false;
                }
                mm <= mm_limit && (mm as f64) / (seq1.len() as f64) < 0.15
            }

            fn is_match_ref_oracle(
                sequence: &[u8],
                reference: &Reference,
                chr: &str,
                position: i32,
                dir: i32,
                mm_limit: i32,
            ) -> bool {
                let mut mm = 0;
                for n in 0..sequence.len() {
                    let ref_ch = match i32::try_from(n)
                        .ok()
                        .and_then(|ni| dir.checked_mul(ni))
                        .and_then(|off| position.checked_add(off))
                        .and_then(|p| u32::try_from(p).ok())
                        .and_then(|p| reference.get_base(chr, p))
                    {
                        Some(c) => c,
                        None => return false,
                    };
                    let seq_idx = if dir == -1 { sequence.len() - 1 - n } else { n };
                    let Some(&seq_ch) = sequence.get(seq_idx) else {
                        return false;
                    };
                    if seq_ch != ref_ch {
                        mm += 1;
                    }
                }
                if sequence.is_empty() {
                    return false;
                }
                mm <= mm_limit && (mm as f64) / (sequence.len() as f64) < 0.15
            }

            // 1. Verify primary-slice fast-path performs ZERO `Reference::get_base` calls
            //    on both dir = 1 and dir = -1.
            let (single_ref, single_seq) = build_patterned_ref("chr1", 100);
            crate::reference::reset_get_base_calls();
            assert!(is_match_ref(
                &single_seq[19..39],
                &single_ref,
                "chr1",
                20,
                1,
                3
            ));
            assert!(is_match_ref(
                &single_seq[19..39],
                &single_ref,
                "chr1",
                39,
                -1,
                3
            ));
            assert_eq!(
                crate::reference::get_base_calls(),
                0,
                "is_match_ref inside primary_region_slice must bypass per-base Reference::get_base"
            );

            // 2. Boundary lengths around 0.15 (`len = 0, 1, 6, 7, 13, 14, 20, 21, 26, 27, 40, 41`),
            //    `mm_limit = -1, 0, 1, 2, 3, 10`, `dir = 1, -1, 0, 2`, markers `&`, `#`, `^`.
            let motif = b"ACGTTGCAAGCTTAGCGATCGATCCGTAAGCTACGTTGCAAGCTTAGC";
            for &len in &[0usize, 1, 6, 7, 13, 14, 20, 21, 26, 27, 40, 41] {
                let seq1 = &motif[..len];
                for inj_mm in 0..=4usize {
                    let mut raw_fwd = seq1.to_vec();
                    for slot in raw_fwd.iter_mut().take(inj_mm.min(len)) {
                        *slot = b'N';
                    }
                    let mut raw_rev = raw_fwd.clone();
                    raw_rev.reverse();

                    // Build marker-decorated variants (`#`, `^` stripped; `&` NOT stripped)
                    let mut marked_fwd = Vec::new();
                    for (idx, &b) in raw_fwd.iter().enumerate() {
                        if idx == 1 {
                            marked_fwd.push(b'#');
                        }
                        if idx == 3 {
                            marked_fwd.push(b'^');
                        }
                        marked_fwd.push(b);
                    }
                    let mut amp_fwd = raw_fwd.clone();
                    if len >= 2 {
                        amp_fwd.insert(1, b'&');
                    }
                    let mut marked_rev = Vec::new();
                    for (idx, &b) in raw_rev.iter().enumerate() {
                        if idx == 1 {
                            marked_rev.push(b'^');
                        }
                        if idx == 2 {
                            marked_rev.push(b'#');
                        }
                        marked_rev.push(b);
                    }

                    for seq2 in [
                        raw_fwd.as_slice(),
                        raw_rev.as_slice(),
                        marked_fwd.as_slice(),
                        amp_fwd.as_slice(),
                        marked_rev.as_slice(),
                        &b""[..],
                        &raw_fwd[..len.saturating_sub(2)],
                    ] {
                        for &dir in &[1i32, -1, 0, 2] {
                            for &mm_limit in &[-1i32, 0, 1, 2, 3, 10] {
                                assert_eq!(
                                    is_match(seq1, seq2, dir, mm_limit),
                                    is_match_oracle(seq1, seq2, dir, mm_limit),
                                    "is_match diff at len={len}, inj_mm={inj_mm}, dir={dir}, mm_limit={mm_limit}"
                                );
                            }
                        }
                    }
                }
            }

            // 3. Multi-chunk Reference (including leading chr2 chunk, contiguous boundary chunk1->chunk2,
            //    unloaded gap chunk2->chunk3, and u32 region crossing i32::MAX!).
            let mut multi_ref = Reference::new();
            multi_ref.loaded_regions.push(LoadedRegion {
                chr: "chr2".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
            multi_ref.region_sequences.push(vec![b'G'; 30]);
            // Primary chr1 chunk: 10..=39 (30 bp)
            let chunk1: Vec<u8> = (0..30).map(|i| motif[i % motif.len()]).collect();
            multi_ref.loaded_regions.push(LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 10,
                sequence_end: 39,
            });
            multi_ref.region_sequences.push(chunk1.clone());
            // Contiguous second chr1 chunk: 40..=69 (30 bp)
            let chunk2: Vec<u8> = (30..60).map(|i| motif[i % motif.len()]).collect();
            multi_ref.loaded_regions.push(LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 40,
                sequence_end: 69,
            });
            multi_ref.region_sequences.push(chunk2.clone());
            // Disjoint third chr1 chunk after unloaded gap (70..=79 unloaded): 80..=99
            let chunk3: Vec<u8> = (0..20).map(|i| motif[(i + 5) % motif.len()]).collect();
            multi_ref.loaded_regions.push(LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 80,
                sequence_end: 99,
            });
            multi_ref.region_sequences.push(chunk3);
            // High-coordinate chunk crossing i32::MAX (`i32::MAX as u32 - 5 ..= i32::MAX as u32 + 5`)
            multi_ref.loaded_regions.push(LoadedRegion {
                chr: "chr_hi".to_string(),
                sequence_start: (i32::MAX as u32) - 5,
                sequence_end: (i32::MAX as u32) + 5,
            });
            multi_ref.region_sequences.push(vec![b'A'; 11]);

            for &len in &[0usize, 1, 7, 13, 14, 20, 21] {
                for &mm_inj in &[0usize, 1, 2, 3, 4] {
                    let mut q = vec![b'A'; len];
                    for (idx, dst) in q.iter_mut().enumerate() {
                        *dst = motif[idx % motif.len()];
                    }
                    for slot in q.iter_mut().take(mm_inj.min(len)) {
                        *slot = b'N';
                    }
                    for &pos in &[
                        i32::MIN,
                        -1,
                        0,
                        1,
                        9,
                        10,
                        15,
                        35, // crosses chunk1..chunk2 boundary
                        45, // wholly inside chunk2
                        65, // crosses into unloaded gap 70..=79
                        85, // wholly inside chunk3
                        99,
                        i32::MAX - 2,
                        i32::MAX,
                    ] {
                        for &dir in &[1i32, -1, 0, 2, -2] {
                            for &mm_limit in &[-1i32, 0, 1, 2, 3] {
                                for chr_name in ["chr1", "chr_hi", "chr_missing"] {
                                    assert_eq!(
                                        is_match_ref(&q, &multi_ref, chr_name, pos, dir, mm_limit),
                                        is_match_ref_oracle(
                                            &q, &multi_ref, chr_name, pos, dir, mm_limit
                                        ),
                                        "is_match_ref diff at chr={chr_name}, len={len}, mm_inj={mm_inj}, pos={pos}, dir={dir}, mm_limit={mm_limit}"
                                    );
                                }
                            }
                        }
                    }
                }
            }

            // 4. Seeded random differential check (5,000 random pairs + reference spans).
            const ALPH: &[u8; 8] = b"ACGTN&^#";
            let mut rng: u64 = 0x517C_C1B7_2722_0A95;
            let mut next_u64 = || -> u64 {
                rng ^= rng << 13;
                rng ^= rng >> 7;
                rng ^= rng << 17;
                rng
            };
            for case_idx in 0..5_000 {
                let len1 = (next_u64() as usize) % 45;
                let len2 = (next_u64() as usize) % 50;
                let s1: Vec<u8> = (0..len1).map(|_| ALPH[(next_u64() as usize) % 5]).collect();
                let mut s2: Vec<u8> = (0..len2).map(|_| ALPH[(next_u64() as usize) % 8]).collect();
                let dir = match next_u64() % 4 {
                    0 => 1,
                    1 => -1,
                    2 => 0,
                    _ => 2,
                };
                let mm_limit = ((next_u64() % 8) as i32) - 2;
                if case_idx % 2 == 0 && !s1.is_empty() && s2.len() >= s1.len() {
                    if dir == -1 {
                        for (idx, &b) in s1.iter().enumerate() {
                            let ridx = s2.len() - 1 - idx;
                            s2[ridx] = b;
                        }
                    } else {
                        s2[..s1.len()].copy_from_slice(&s1);
                    }
                }
                assert_eq!(
                    is_match(&s1, &s2, dir, mm_limit),
                    is_match_oracle(&s1, &s2, dir, mm_limit),
                    "random is_match diff at case {case_idx}"
                );
                let pos = ((next_u64() % 115) as i32) - 5;
                assert_eq!(
                    is_match_ref(&s1, &multi_ref, "chr1", pos, dir, mm_limit),
                    is_match_ref_oracle(&s1, &multi_ref, "chr1", pos, dir, mm_limit),
                    "random is_match_ref diff at case {case_idx}"
                );
            }

            let mut inf_v = crate::variations::Variation::new();
            inf_v.overlap_agreed_pairs = 10;
            add_var_factor(&mut inf_v, f64::INFINITY);
            assert_eq!(inf_v.overlap_agreed_pairs, u32::MAX);
        }

        #[test]
        fn pr1_lane2_f14b_realignlgins_sv_respect_min_len_cutoff_unification() {
            let chr = "chr1";
            let ref_len = 2_000usize;
            let (mut base_ref, mut ref_seq) = build_patterned_ref(chr, ref_len);
            // Make boundaries distinct so 3' left-shift stops cleanly at bi=300, p=380 (80-bp DUP)
            ref_seq[298] = b'A'; // pos 299
            ref_seq[378] = b'G'; // pos 379
            base_ref.region_sequences[0].clone_from(&ref_seq);
            base_ref
                .reference_sequences
                .insert(chr.to_string(), ref_seq.clone());
            // Index 17-mer seeds for find_match
            let seed_300 = ref_seq[299..316].to_vec(); // 1-based 300..=316
            base_ref.seed.insert(seed_300, vec![300]);

            let region = crate::regions::Region {
                chr: chr.to_string(),
                start: Pos1(1),
                end: Pos1(ref_len as u32),
                gene: String::new(),
                amplicon: None,
            };

            let run_3p_dup80 = |respect: bool, min_sv: u32| -> Vec<String> {
                let mut r = base_ref.clone();
                let cfg = crate::config::Config {
                    sv_min_len: min_sv,
                    compat: crate::config::CompatProfile {
                        sv_respect_min_len: respect,
                        ..crate::config::COMPAT_VARDICTJAVA_1_8_3
                    },
                    ..crate::config::Config::default()
                };
                let mut non_ins = crate::javamap::JavaHashMap::new();
                let mut ins = crate::javamap::JavaHashMap::new();
                let mut ref_cov = rustc_hash::FxHashMap::from_iter([(299, 30), (380, 30)]);
                let mut sc5 = BTreeMap::new();
                let mut sc3_clip = Sclip::new();
                sc3_clip.variation.cnt = 10;
                sc3_clip.variation.hicnt = 10;
                sc3_clip.variation.fwd = 5;
                sc3_clip.variation.rev = 5;
                sc3_clip.variation.qmean = 350.0;
                sc3_clip.variation.mqmean = 600.0;
                sc3_clip.variation.pmean = 200.0;
                sc3_clip.sequence = Some(ref_seq[299..319].to_vec()); // 20 bp matching pos 300..=319
                let mut sc3 = BTreeMap::from([(380, sc3_clip)]);
                let mut svfdup = Vec::new();
                let mut svrdup = Vec::new();
                let mut splice = rustc_hash::FxHashSet::default();

                realignlgins(
                    None,
                    &mut r,
                    chr,
                    ref_len as u32,
                    &region,
                    &cfg,
                    &mut non_ins,
                    &mut ins,
                    &mut ref_cov,
                    &mut sc5,
                    &mut sc3,
                    150,
                    &mut svfdup,
                    &mut svrdup,
                    &mut splice,
                );
                ins.get(&299)
                    .map(|vm| vm.map.keys().map(str::to_string).collect())
                    .unwrap_or_default()
            };

            // Under -L 50 (`sv_min_len = 50`), an 80-bp duplication (`>= 50`, `< 2 * SVFLANK = 100`)
            // stays explicit in legacy mode (`80 <= 50 + 100`) but MUST emit symbolic `<dup-20>` under Switch 27!
            let leg_keys = run_3p_dup80(false, 50);
            assert!(
                leg_keys.iter().all(|k| !k.contains("<dup")),
                "legacy --compat=vardictjava keeps 80-bp realignlgins explicit at -L 50: {leg_keys:?}"
            );
            let sw27_keys_l50 = run_3p_dup80(true, 50);
            assert!(
                sw27_keys_l50.iter().any(|k| k.contains("<dup-20>")),
                "Switch 27 must emit symbolic <dup-20> for 80-bp realignlgins at -L 50: {sw27_keys_l50:?}"
            );
            let sw27_keys_l100 = run_3p_dup80(true, 100);
            assert!(
                sw27_keys_l100
                    .iter()
                    .all(|k| !k.contains("<dup") && k.len() == 81),
                "Switch 27 must keep 80-bp realignlgins explicit at -L 100: {sw27_keys_l100:?}"
            );

            // Also verify 5' `realignlgins` -> `realignins` parses negative `<dup-20>` under -L 50
            // and recruits a 14-bp opposite-end 3' soft-clip at pos 380 (`< 17-bp` SEED_1 so ONLY
            // `realignins` can recruit it, never 3' `find_match`):
            let mut r_both = base_ref.clone();
            // Place unique 20-bp motif at 1-based 360..=379 so `find_bi` cannot match locally within 32-bp repeat:
            let uniq_360_379 = b"CCAATTGGCCAATTGGCCTT";
            let mut ref_seq_b = ref_seq.clone();
            ref_seq_b[359..379].copy_from_slice(uniq_360_379);
            r_both.region_sequences[0].clone_from(&ref_seq_b);
            r_both
                .reference_sequences
                .insert(chr.to_string(), ref_seq_b.clone());
            r_both.seed.insert(uniq_360_379[3..20].to_vec(), vec![363]); // 1-based 363..=379
            let cfg_l50 = crate::config::Config {
                sv_min_len: 50,
                compat: crate::config::CompatProfile {
                    sv_respect_min_len: true,
                    ..crate::config::COMPAT_VARDICTJAVA_1_8_3
                },
                ..crate::config::Config::default()
            };
            let mut non_ins_b = crate::javamap::JavaHashMap::new();
            let mut ins_b = crate::javamap::JavaHashMap::new();
            let mut ref_cov_b =
                rustc_hash::FxHashMap::from_iter([(299, 30), (300, 30), (379, 30), (380, 30)]);

            let mut sc5_seq = ref_seq_b[359..379].to_vec(); // 1-based 360..=379 reversed for 5' clip
            sc5_seq.reverse();
            let mut sc5_clip = Sclip::new();
            sc5_clip.variation.cnt = 8;
            sc5_clip.variation.hicnt = 8;
            sc5_clip.variation.fwd = 4;
            sc5_clip.variation.rev = 4;
            sc5_clip.variation.qmean = 280.0;
            sc5_clip.variation.mqmean = 480.0;
            sc5_clip.variation.pmean = 160.0;
            sc5_clip.sequence = Some(sc5_seq);
            let mut sc5_b = BTreeMap::from([(300, sc5_clip)]);

            let mut sc3_opp = Sclip::new();
            sc3_opp.variation.cnt = 6;
            sc3_opp.variation.hicnt = 6;
            sc3_opp.variation.fwd = 3;
            sc3_opp.variation.rev = 3;
            sc3_opp.variation.qmean = 210.0;
            sc3_opp.variation.mqmean = 360.0;
            sc3_opp.variation.pmean = 120.0;
            sc3_opp.sequence = Some(ref_seq_b[299..313].to_vec()); // 14 bp matching 1-based 300..=313
            let mut sc3_b = BTreeMap::from([(380, sc3_opp)]);

            assert_eq!(parse_dup_num_atgc_compat("+ACGT<dup-20>TGCA", false), None);
            assert_eq!(
                parse_dup_num_atgc_compat("+ACGT<dup-20>TGCA", true),
                Some(("-20", "TGCA"))
            );
            assert_eq!(parse_dup_num_atgc_compat("+ACGT<dup->TGCA", true), None);

            let mut svfdup_b = Vec::new();
            let mut svrdup_b = Vec::new();
            let mut splice_b = rustc_hash::FxHashSet::default();
            realignlgins(
                None,
                &mut r_both,
                chr,
                ref_len as u32,
                &region,
                &cfg_l50,
                &mut non_ins_b,
                &mut ins_b,
                &mut ref_cov_b,
                &mut sc5_b,
                &mut sc3_b,
                100,
                &mut svfdup_b,
                &mut svrdup_b,
                &mut splice_b,
            );
            assert!(
                sc3_b[&380].used,
                "realignins must parse <dup-20> and mark opposite-end 3' soft-clip at 380 used"
            );
            let dup_vm = ins_b.get(&299).expect("expected <dup-20> insertion at 299");
            assert_eq!(dup_vm.map.len(), 1);
            let (dup_k, dup_v) = dup_vm.map.iter().next().unwrap();
            assert!(dup_k.contains("<dup-20>"), "got {dup_k}");
            assert_eq!(
                dup_v.cnt, 14,
                "realignins must recruit 6 opposite-end 3' split reads into 8 5' split reads"
            );
            let sv_meta = non_ins_b
                .get(&299)
                .and_then(|vm| vm.sv.as_ref())
                .expect("expected DUP SV metadata at 299");
            assert_eq!(
                sv_meta.splits, 14,
                "DUP sv.splits must include recruited opposite-end 3' soft-clips (8 + 6 = 14)"
            );
        }

        #[test]
        fn realigndel_recruits_softclips_on_sub100_negative_inv_token() {
            let chr = "chr1";
            let (reference, ref_seq) = build_patterned_ref(chr, 800);
            // 80-bp inversion spanning 1-based 200..=279 under -L 50 (`-80^{50bp}<inv-20>{50bp}`):
            // `sv::find_inv_sub_paths` builds `ins5 = revcomp(ref[230..=279])` and `ins3 = revcomp(ref[200..=249])`.
            let revcomp = |slice: &[u8]| -> String {
                slice
                    .iter()
                    .rev()
                    .map(|&b| crate::util::complement(b) as char)
                    .collect()
            };
            // Ensure boundary bases mismatch `ins5[0]` and `ins3[49]` so `find_mm3` / `find_mm5` anchor at 200 and 280:
            let mut ref_seq = ref_seq;
            let mut reference = reference;
            ref_seq[199] = b'A'; // 1-based 200
            ref_seq[278] = b'A'; // 1-based 279 -> complement('A') == 'T' != ref[200] ('A') AND ins3[49] == complement(ref[200]) == 'T' != ref[279] ('A')
            reference.region_sequences[0].clone_from(&ref_seq);
            reference
                .reference_sequences
                .insert(chr.to_string(), ref_seq.clone());
            let ins5 = revcomp(&ref_seq[229..279]); // 50 bp (1-based 230..=279), starts with 'T'
            let ins3 = revcomp(&ref_seq[199..249]); // 50 bp (1-based 200..=249), ends with 'T'
            let vn = format!("-80^{ins5}<inv-20>{ins3}");

            assert_eq!(parse_minus_number_atgnc_sv_atgnc_end(&vn), None);
            assert_eq!(
                parse_minus_number_atgnc_sv_atgnc_end_compat(&vn, true),
                Some((ins5.as_str(), ins3.as_str()))
            );
            assert_eq!(
                parse_minus_number_atgnc_sv_atgnc_end_compat("-80^ACGT<inv->ACGT", true),
                None
            );

            let cfg_l50 = crate::config::Config {
                sv_min_len: 50,
                compat: crate::config::COMPAT_OFF,
                ..crate::config::Config::default()
            };
            let mut non_ins = crate::javamap::JavaHashMap::new();
            {
                let v = get_variation(&mut non_ins, 200, &vn);
                v.cnt = 6;
                v.hicnt = 6;
                v.fwd = 3;
                v.rev = 3;
                v.qmean = 210.0;
                v.mqmean = 360.0;
                v.pmean = 150.0;
            }
            let mut dels5 = BTreeMap::new();
            dels5.insert(200, rustc_hash::FxHashMap::from_iter([(vn.clone(), 6)]));
            let mut ref_cov = rustc_hash::FxHashMap::from_iter([(200, 20), (279, 20)]);

            let mk_sclip = |seq_bytes: &[u8], cnt: i32| -> Sclip {
                let mut sc = Sclip::new();
                sc.variation.cnt = cnt;
                sc.variation.hicnt = cnt;
                sc.variation.fwd = cnt / 2;
                sc.variation.rev = cnt - cnt / 2;
                sc.variation.qmean = 35.0 * (cnt as f64);
                sc.variation.mqmean = 60.0 * (cnt as f64);
                sc.variation.pmean = 25.0 * (cnt as f64);
                for (idx, &b) in seq_bytes.iter().enumerate() {
                    sc.nt.insert(idx as i32, BTreeMap::from([(b, cnt)]));
                    let mut bv = Variation::new();
                    bv.cnt = cnt;
                    bv.hicnt = cnt;
                    bv.qmean = 35.0 * (cnt as f64);
                    sc.seq.insert(idx as i32, BTreeMap::from([(b, bv)]));
                }
                sc
            };

            // 3' soft-clip at p = 200 matching `ins5` (first 15 bp of `sanpseq`):
            let sc3_clip = mk_sclip(&ins5.as_bytes()[..15], 4);
            let mut sc3 = BTreeMap::from([(200, sc3_clip)]);

            // 5' soft-clip at p + 80 = 280 (`r5_pos + 1 = 279 + 1`) matching end of `ins3` (`wupseq` reversed for 5' clip):
            let mut sc5_seq = ins3.as_bytes()[35..50].to_vec();
            sc5_seq.reverse();
            let sc5_clip = mk_sclip(&sc5_seq, 3);
            let mut sc5 = BTreeMap::from([(280, sc5_clip)]);

            realigndel(
                None,
                &dels5,
                &reference,
                chr,
                800,
                &cfg_l50,
                &mut non_ins,
                &mut ref_cov,
                &mut sc5,
                &mut sc3,
                100,
            );

            assert!(
                sc3[&200].used && sc5[&280].used,
                "realigndel must parse <inv-20> under -L 50 and recruit both 3' (pos 200) and 5' (pos 280) soft-clips"
            );
            assert_eq!(
                non_ins.get(&200).unwrap().map.get(&vn).unwrap().cnt,
                13,
                "realigndel must add 4 (3' sclip) + 3 (5' sclip) to 6 initial <inv-20> reads (total 13)"
            );
        }

        #[test]
        fn realignins_recruits_softclips_on_sub50_negative_dup_token() {
            let chr = "chr1";
            let ref_len = 800usize;
            let (mut reference, mut ref_seq) = build_patterned_ref(chr, ref_len);
            // Place unique 20-bp motif at 1-based 315..=334 so `dup_span = 35` (`300..=334`) under `-L 30`
            // emits `+{35bp}<dup-65>{35bp}` at `bi = 299` and `p3_64 = 299 + 35 = 334` (`p3_plus_1 = 335`):
            let uniq_315_334 = b"TTAACCGGTTAACCGGTTCC";
            ref_seq[314..334].copy_from_slice(uniq_315_334);
            reference.region_sequences[0].clone_from(&ref_seq);
            reference
                .reference_sequences
                .insert(chr.to_string(), ref_seq.clone());
            reference
                .seed
                .insert(uniq_315_334[3..20].to_vec(), vec![318]); // 1-based 318..=334 (17-bp SEED_1)

            let region = crate::regions::Region {
                chr: chr.to_string(),
                start: crate::types::Pos1(1),
                end: crate::types::Pos1(ref_len as u32),
                gene: String::new(),
                amplicon: None,
            };
            let cfg_l30 = crate::config::Config {
                sv_min_len: 30,
                compat: crate::config::COMPAT_OFF,
                ..crate::config::Config::default()
            };

            let mut non_ins = crate::javamap::JavaHashMap::new();
            let mut ins = crate::javamap::JavaHashMap::new();
            let mut ref_cov =
                rustc_hash::FxHashMap::from_iter([(299, 30), (300, 30), (334, 30), (335, 30)]);

            // 5' soft-clip at p = 300 with 20-bp tail of duplicated 300..=334 (`315..=334` reversed):
            let mut sc5_seq = ref_seq[314..334].to_vec();
            sc5_seq.reverse();
            let mut sc5_clip = Sclip::new();
            sc5_clip.variation.cnt = 7;
            sc5_clip.variation.hicnt = 7;
            sc5_clip.variation.fwd = 4;
            sc5_clip.variation.rev = 3;
            sc5_clip.variation.qmean = 245.0;
            sc5_clip.variation.mqmean = 420.0;
            sc5_clip.variation.pmean = 140.0;
            sc5_clip.sequence = Some(sc5_seq);
            let mut sc5 = BTreeMap::from([(300, sc5_clip)]);

            // Opposite-end 3' soft-clip at p3_plus_1 = 335 (14 bp `< 17-bp` SEED_1 matching 1-based 300..=313):
            let mut sc3_opp = Sclip::new();
            sc3_opp.variation.cnt = 5;
            sc3_opp.variation.hicnt = 5;
            sc3_opp.variation.fwd = 2;
            sc3_opp.variation.rev = 3;
            sc3_opp.variation.qmean = 175.0;
            sc3_opp.variation.mqmean = 300.0;
            sc3_opp.variation.pmean = 100.0;
            sc3_opp.sequence = Some(ref_seq[299..313].to_vec());
            let mut sc3 = BTreeMap::from([(335, sc3_opp)]);

            let mut svfdup = Vec::new();
            let mut svrdup = Vec::new();
            let mut splice = rustc_hash::FxHashSet::default();
            realignlgins(
                None,
                &mut reference,
                chr,
                ref_len as u32,
                &region,
                &cfg_l30,
                &mut non_ins,
                &mut ins,
                &mut ref_cov,
                &mut sc5,
                &mut sc3,
                45,
                &mut svfdup,
                &mut svrdup,
                &mut splice,
            );

            assert!(
                sc3[&335].used,
                "realignins must compute inslen=35 and p3_64=334 on <dup-65> (-L 30) and recruit 3' soft-clip at 335"
            );
            let dup_vm = ins.get(&299).expect("expected <dup-65> insertion at 299");
            let (dup_k, dup_v) = dup_vm.map.iter().next().unwrap();
            assert!(dup_k.contains("<dup-65>"), "got {dup_k}");
            assert_eq!(
                dup_v.cnt, 12,
                "realignins must recruit 5 opposite-end 3' split reads into 7 5' split reads (7 + 5 = 12)"
            );
            assert_eq!(
                non_ins.get(&299).unwrap().sv.as_ref().unwrap().splits,
                12,
                "DUP sv.splits must equal 7 + 5 = 12"
            );
        }

        /// Real-data provenance:
        /// `scratch/g4/seqc2/HCC1395.bam` (`SRP162370 / SRR7890879`, `GRCh38` `chr9:137069850-137070150`,
        /// MNV `chr9:137069995 GGGC->CGGT`, reads `SRR7890879.27015314` `q=[41,12,41,41]` and
        /// `SRR7890879.35296795` `q=[41,27,41,41]` splitting into orphan prefix `G->C` at `146`
        /// and suffix `C->T` at `149`).
        #[test]
        fn adjust_mnp_mnp_exact_right_fold_prevents_dp_double_count_and_prunes_orphan_prefix() {
            use crate::variations::{MnpContextKey, Variation, VariationData};

            let chr = "chr9";
            let seqc2_ref = b"GGAGAGCTACGAGGGTGCCCGGGGGCCGTCCGGAACTCACCTGCGTCCGCGCTGGAGCTCGGTTCCAGCGCCGCGCTCTGGGACCGCTCGGGCTCCGCGGGGCAGGGCGCCGCCTCAGCCGGGGCGCACAGCTGCTCCGGGCTGCGGGCGGCGGCGCTGGGACCGGCCAGAGGGGCGCGCACGCCCAGGGGCAGGGGCTTCCTCTCCAGGACCGTCCGCGGCTCGTCGGCCGGAGCGAACACCAGGCGCTGCGGCGGCGGCGGCGGCTGATCCCCGGGCCGGGCCGGGGCGCGCGTGGGGT";
            let mut reference = crate::reference::Reference::new();
            reference.loaded_regions.push(LoadedRegion {
                chr: chr.to_string(),
                sequence_start: 1,
                sequence_end: seqc2_ref.len() as u32,
            });
            reference.region_sequences.push(seqc2_ref.to_vec());
            reference
                .reference_sequences
                .insert(chr.to_string(), seqc2_ref.to_vec());

            let region = crate::regions::Region {
                chr: chr.to_string(),
                start: crate::types::Pos1(1),
                end: crate::types::Pos1(seqc2_ref.len() as u32),
                gene: String::new(),
                amplicon: None,
            };

            let build_var_data =
                |extra_indep_c_cnt: i32, truncated_t_cnt: i32, cov_gap: u32| -> VariationData {
                    let mut vd = VariationData::new();
                    vd.ref_coverage.insert(146, 13);
                    vd.mnp
                        .entry(146)
                        .or_default()
                        .insert("C&GGT".to_string(), 6);

                    let mut ref_g = Variation::new();
                    ref_g.cnt = 5;
                    ref_g.hicnt = 5;
                    ref_g.fwd = 3;
                    ref_g.rev = 2;
                    ref_g.qmean = 205.0;
                    ref_g.mqmean = 300.0;
                    ref_g.pmean = 250.0;
                    *super::get_variation(&mut vd.non_insertion_variants, 146, "G") = ref_g;

                    let mut mnp_v = Variation::new();
                    mnp_v.cnt = 6;
                    mnp_v.hicnt = 6;
                    mnp_v.fwd = 2;
                    mnp_v.rev = 4;
                    mnp_v.qmean = 246.0;
                    mnp_v.mqmean = 360.0;
                    mnp_v.pmean = 360.0;
                    *super::get_variation(&mut vd.non_insertion_variants, 146, "C&GGT") = mnp_v;

                    let mut pre_c = Variation::new();
                    pre_c.cnt = 2 + extra_indep_c_cnt;
                    pre_c.hicnt = 2 + extra_indep_c_cnt;
                    pre_c.fwd = 2 + extra_indep_c_cnt;
                    pre_c.qmean = 41.0 * f64::from(pre_c.cnt);
                    pre_c.mqmean = 60.0 * f64::from(pre_c.cnt);
                    pre_c.pmean = 55.0 * f64::from(pre_c.cnt);
                    *super::get_variation(&mut vd.non_insertion_variants, 146, "C") = pre_c;

                    let mut suf_t = Variation::new();
                    suf_t.cnt = 2 + truncated_t_cnt;
                    suf_t.hicnt = 2 + truncated_t_cnt;
                    suf_t.fwd = 2 + truncated_t_cnt;
                    suf_t.qmean = 41.0 * f64::from(suf_t.cnt);
                    suf_t.mqmean = 60.0 * f64::from(suf_t.cnt);
                    suf_t.pmean = 110.0 + f64::from(truncated_t_cnt);
                    *super::get_variation(&mut vd.non_insertion_variants, 149, "T") = suf_t;

                    let mut span_ck = MnpContextKey::default();
                    span_ck.unwalked_cov_gap = cov_gap;
                    span_ck.up_len = 3;
                    span_ck.up_seq[0] = b'G';
                    span_ck.up_seq[1] = b'G';
                    span_ck.up_seq[2] = b'C';
                    span_ck.up_hq_mask = 0b101;
                    span_ck.up_cov_mask = 0b111;
                    span_ck.up_anchor_is_ref = 0b011;
                    span_ck.up_anchor_len[0] = 1;
                    span_ck.up_anchor_len[1] = 1;
                    span_ck.up_anchor_len[2] = 1;
                    let site = vd
                        .mnp_obs
                        .entry(149)
                        .or_default()
                        .entry("T".to_string())
                        .or_default();
                    site.insert(span_ck, 2);

                    if truncated_t_cnt > 0 {
                        let mut trunc_ck = MnpContextKey::default();
                        trunc_ck.unwalked_cov_gap = 0;
                        trunc_ck.up_len = 0;
                        site.insert(trunc_ck, truncated_t_cnt);
                    }
                    vd
                };

            // 1. Default `--compat=vardictjava`: double-counts `ref_coverage[146]` (`13 -> 15`) and leaves orphan `"C"`:
            let cfg_vj = crate::config::Config {
                compat: crate::config::COMPAT_VARDICTJAVA_1_8_3,
                ..crate::config::Config::default()
            };
            let mut vd_vj = build_var_data(0, 0, 120);
            super::adjust_mnp(
                &reference,
                chr,
                seqc2_ref.len() as u32,
                &region,
                &cfg_vj,
                &mut vd_vj,
            );
            assert_eq!(vd_vj.ref_coverage.get(&146).copied(), Some(15));
            assert!(
                vd_vj
                    .non_insertion_variants
                    .get(&146)
                    .unwrap()
                    .map
                    .contains_key("C"),
                "legacy --compat=vardictjava leaves orphan cis prefix C at 146"
            );

            // 2. `--compat=off` (`mnp_exact_right_fold`, testing >255 `u32` long-read `unwalked_cov_gap = 50_000`):
            //    exact `ref_coverage[146] == 13`, prunes 100%-orphan `"C"`, and drops `mnp_obs` capacity:
            let cfg_off = crate::config::Config {
                compat: crate::config::COMPAT_OFF,
                ..crate::config::Config::default()
            };
            let mut vd_off = build_var_data(0, 0, 50_000);
            super::adjust_mnp(
                &reference,
                chr,
                seqc2_ref.len() as u32,
                &region,
                &cfg_off,
                &mut vd_off,
            );
            assert_eq!(
                vd_off.ref_coverage.get(&146).copied(),
                Some(13),
                "spanning cis/trans reads (including u32 gap > 255) must NOT double-increment ref_coverage[146]"
            );
            assert_eq!(
                vd_off
                    .non_insertion_variants
                    .get(&146)
                    .unwrap()
                    .map
                    .get("C&GGT")
                    .unwrap()
                    .cnt,
                8
            );
            assert!(
                !vd_off
                    .non_insertion_variants
                    .get(&146)
                    .unwrap()
                    .map
                    .contains_key("C"),
                "100%-orphan cis prefix C (sub_cnt=2 >= pv.cnt=2) must be pruned under mnp_exact_right_fold"
            );
            assert_eq!(
                vd_off.mnp_obs.capacity(),
                0,
                "adjust_mnp must drop mnp_obs heap capacity via Default::default()"
            );

            // 3. Co-existing independent `"C"` (`pv.cnt = 5 > sub_cnt = 2`) + 1 genuine 5'-truncated read (`gap = 0 < 3`):
            let mut vd_coexist = build_var_data(3, 1, 120);
            super::adjust_mnp(
                &reference,
                chr,
                seqc2_ref.len() as u32,
                &region,
                &cfg_off,
                &mut vd_coexist,
            );
            assert_eq!(
                vd_coexist.ref_coverage.get(&146).copied(),
                Some(14),
                "only the single 5'-truncated read (unwalked_cov_gap=0 < k=3) increments ref_coverage[146]"
            );
            assert_eq!(
                vd_coexist
                    .non_insertion_variants
                    .get(&146)
                    .unwrap()
                    .map
                    .get("C")
                    .unwrap()
                    .cnt,
                5,
                "independently-supported SNV C (pv.cnt=5 > sub_cnt=2) must remain unmutated"
            );
        }

        /// Real-data provenance:
        /// 1. `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr10.LGINS30.bam`
        ///    (`hg19.fa`, `chr10:127801200-127801600`, true `+27 bp` insertion `chr10:127801374 G -> GGAAACTCCTGAAACCCAGTGTCCTCCT`,
        ///    3'-clipped `K00172:44:H5LWLBBXX:2:2127:11718:7099` `124M26S` at `p3 = 127801487` and
        ///    5'-clipped `K00172:44:H5LWLBBXX:2:1119:21724:35936` `20S130M` at `p5 = 127801375`).
        /// 2. `scratch/g4/seqc2/HCC1395.bam` (`SRP162370 / SRR7890879`, `GRCh38` `chr9:137114200-137114700`,
        ///    false `+212 bp` TruSeq adapter chimera at `chr9:137114440`, reads `SRR7890879.29239503` and
        ///    `SRR7890879.32386638` `79S71M` at `p5 = 137114441` / `71M79S` at `p3 = 137114512`).
        /// 3. `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NA24385_chr_20_18783981_18855722.bam`
        ///    (`GRCh37.fa`, `20:18802880-18803080`, unspanned 0-mismatch 27-bp TSD overlap across `p3 - p5 = 14` with `rem5 = 27 < rem3 = 29`:
        ///    5'-clipped `ST-E00273:177:HMTTCCCXX:7:2224:9597:24620` `27S123M` at `p5 = 18802948` and
        ///    3'-clipped `ST-E00273:177:HMTTCCCXX:6:2105:12926:13967` `32S49M69S` at `p3 = 18802962`).
        #[test]
        fn realignlgins30_strict_unspanned_lgins_stitch_preserves_colo829_tp_and_rejects_seqc2_chimera(
        ) {
            use crate::variations::{Sclip, VariationMap};
            use std::collections::BTreeMap;

            let mk_sclip = |seq_5_to_3: &[u8], is_5end: bool, cnt: i32| -> Sclip {
                let mut sc = Sclip::new();
                sc.variation.cnt = cnt;
                sc.variation.fwd = cnt;
                sc.variation.hicnt = cnt;
                sc.variation.qmean = 38.0 * f64::from(cnt);
                sc.variation.mqmean = 60.0 * f64::from(cnt);
                sc.variation.pmean = 40.0 * f64::from(cnt);
                let ordered: Vec<u8> = if is_5end {
                    seq_5_to_3.iter().rev().copied().collect()
                } else {
                    seq_5_to_3.to_vec()
                };
                for (idx, &ch) in ordered.iter().enumerate() {
                    let i32_idx = idx as i32;
                    sc.nt.insert(i32_idx, BTreeMap::from([(ch, cnt)]));
                    let mut bv = crate::variations::Variation::new();
                    bv.cnt = cnt;
                    bv.hicnt = cnt;
                    bv.qmean = 38.0 * f64::from(cnt);
                    sc.seq.insert(i32_idx, BTreeMap::from([(ch, bv)]));
                }
                sc
            };

            let run_lgins30 = |chr: &str,
                               fasta: &[u8],
                               p5: i32,
                               sc5: Sclip,
                               p3: i32,
                               sc3: Sclip,
                               compat: crate::config::CompatProfile|
             -> crate::javamap::JavaHashMap<i32, VariationMap> {
                let mut reference = crate::reference::Reference::new();
                reference.loaded_regions.push(LoadedRegion {
                    chr: chr.to_string(),
                    sequence_start: 1,
                    sequence_end: fasta.len() as u32,
                });
                let upper: Vec<u8> = fasta.iter().map(|b| b.to_ascii_uppercase()).collect();
                reference.region_sequences.push(upper.clone());
                reference.reference_sequences.insert(chr.to_string(), upper);

                let region = crate::regions::Region {
                    chr: chr.to_string(),
                    start: crate::types::Pos1(1),
                    end: crate::types::Pos1(fasta.len() as u32),
                    gene: String::new(),
                    amplicon: None,
                };
                let cfg = crate::config::Config {
                    compat,
                    ..crate::config::Config::default()
                };
                let mut non_ins = crate::javamap::JavaHashMap::new();
                let mut ins_vars = crate::javamap::JavaHashMap::new();
                let mut ref_cov = rustc_hash::FxHashMap::default();
                let mut sc5_map = BTreeMap::new();
                sc5_map.insert(p5, sc5);
                let mut sc3_map = BTreeMap::new();
                sc3_map.insert(p3, sc3);

                super::realignlgins30(
                    None,
                    &mut reference,
                    chr,
                    fasta.len() as u32,
                    &region,
                    &cfg,
                    &mut non_ins,
                    &mut ins_vars,
                    &mut ref_cov,
                    &mut sc5_map,
                    &mut sc3_map,
                    150,
                );
                ins_vars
            };

            // 1. Real spanned TP (`Colo829.chr10.LGINS30.bam`, `chr10:127801200-127801600`, offset 127801200 -> 1):
            //    `p5 = 127801375 -> 176` (`20S` from `K00172:44:H5LWLBBXX:2:1119:21724:35936`: `CTGAAACCCAGTGTCCTCCT`),
            //    `p3 = 127801487 -> 288` (`26S` from `K00172:44:H5LWLBBXX:2:2127:11718:7099`: `CTGAAACCCAGTGTCTTCCTGAAACT`).
            let colo_fa = b"ACTTAACTCAAGTTAGAAAAGCAAGTTGACATTGGGGCTATAATAAATCCTCATTGCAATTCTTTCTTCATATGGGTCAGACCATTTGTATAACatttattcatcccatgctatctaccagggatgctgtttgcactaggccctgtgtagggtgctggggatacagtgtggacaggaaactcatattcctgaaacccagtgtcctcctgaaactcatattccTGAAACCCAGTGTCCTCCTGAAACCCATATTCCTGAAACCCAGTGTCTTCCTGAAACTCATATTCAGGAAACCCATATTCGGGAAATCCAGTGTCCTCCTGAAACTCATATTCTGGTGGGGCCTGGGAGAAGGTGAGCCCATGCAGAATTAACGAAAGAAAGAGAGAGTCTGTGAAAAG";
            let colo_sc5 = mk_sclip(b"CTGAAACCCAGTGTCCTCCT", true, 2);
            let colo_sc3 = mk_sclip(b"CTGAAACCCAGTGTCTTCCTGAAACT", false, 1);
            for prof in [
                crate::config::COMPAT_VARDICTJAVA_1_8_3,
                crate::config::CompatProfile::only_switch(40).unwrap(),
                crate::config::COMPAT_OFF,
            ] {
                let ins_tp = run_lgins30(
                    "chr10",
                    colo_fa,
                    176,
                    colo_sc5.clone(),
                    288,
                    colo_sc3.clone(),
                    prof,
                );
                assert!(
                    !ins_tp.is_empty(),
                    "Colo829.chr10.LGINS30.bam spanned +27bp insertion must be preserved under {prof:?}"
                );
            }

            // 2. Real unspanned TruSeq adapter chimera FP (`SEQC2 HCC1395.bam`, `chr9:137114200-137114700`, offset 137114200 -> 1):
            //    `p5 = 137114441 -> 242` (`79S` from `SRR7890879.29239503`), `p3 = 137114512 -> 313` (`79S` from `SRR7890879.29239503`).
            let seqc2_fa = b"CACGTGCCCCGCGACCCCGCCCGCGACCCCGCCCGGCACCCACGTGCTCCGCGAAGACCAGTAGAGCCCCCCGCTCGGCCGCCAGCTCCGCGACGAAGGCCGAGTTGTTGGCGAAGGCCCACACGTCGCCCTCGTTCCCAGTGTAGAAGAAGATGGGCCCCTCGCCCCGGACCCAGAACCTGTCTGTGGGGAGGGCGGATGAGGCGAGGGTGCCGGGGGGCGGCGGGACGGCGGGGGCGGCCGGGCCGGGGCCGGGGTCTCACCCGACACCAGGAAGCGCTGAGGGAAGGTCTTGTTGCCGAAGCGCTCGAAGTTGAAGTGGTCCAGACGCTGCTGGAAGAAGCGCTCCTGGAAGCCGGGGTCCGGGGCCCTGCGGGCTGTGGGGGGACGCGAACCTCAGAGGCGGGGCCGGGACCGGGGAATGGGCCGGGGGGCGCCGCCACTCACCCCCCGCCTGGAGGCCGCGCAGCCCGAGCGCCAGCAGCAGGACCGGGGCCCAGG";
            let seqc2_sc5 = mk_sclip(
                b"AAAAAATTTTTTTCAAGCAGAAGACGGCATACGAGATTGCGTGAAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
                true,
                2,
            );
            let seqc2_sc3 = mk_sclip(
                b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAAAAAAATTTTTTTAAAC",
                false,
                2,
            );
            let ins_fp_vj = run_lgins30(
                "chr9",
                seqc2_fa,
                242,
                seqc2_sc5.clone(),
                313,
                seqc2_sc3.clone(),
                crate::config::COMPAT_VARDICTJAVA_1_8_3,
            );
            assert!(
                !ins_fp_vj.is_empty(),
                "legacy --compat=vardictjava stitches unspanned SEQC2 TruSeq adapter chimera at chr9:241"
            );
            for prof in [
                crate::config::CompatProfile::only_switch(40).unwrap(),
                crate::config::COMPAT_OFF,
            ] {
                let ins_fp_off = run_lgins30(
                    "chr9",
                    seqc2_fa,
                    242,
                    seqc2_sc5.clone(),
                    313,
                    seqc2_sc3.clone(),
                    prof,
                );
                assert!(
                    ins_fp_off.is_empty(),
                    "strict_unspanned_lgins_stitch must reject unspanned SEQC2 TruSeq chimera under {prof:?}"
                );
            }

            // 3. Verbatim unspanned 0-mismatch TSD under `only_switch(40)` (`exact_35_overlap == false`, `rem5 = 27 < rem3 = 29`, `p3 - p5 = 14`):
            //    `NA24385_chr_20_18783981_18855722.bam` (`GRCh37.fa` `20:18802880-18803080`, offset 18802880 -> 1):
            //    `5'` `ST-E00273:177:HMTTCCCXX:7:2224:9597:24620` (`27S123M` at `p5 = 18802948 -> 69`, clip `TGCACAACAGTGTGGATGGATCTCAGA`) vs
            //    `3'` `ST-E00273:177:HMTTCCCXX:6:2105:12926:13967` (`32S49M69S` at `p3 = 18802962 -> 83`, clip `GCTAACAAACTTCCCCAAATGGAAAACACCCGTGTAACTGTGCACAACAGTGTGGATGGATCTCAGACA`).
            //    Java's sentinel increments both `total_length` (`27 -> 28`) and `number_of_mismatch` (`0 -> 1`,
            //    keeping `score = 28 - 1 = 27 >= 20`), yet pre-sentinel `actual_mismatch == 0`
            //    so standalone `only_switch(40)` preserves the unspanned 0-mismatch TSD (`ins.len() == 67`, `69 < 67 + 6`)!
            let na24385_fa = b"ggaccatgcagtgcacactccgctgtgtctggcgccttccattcagaattctgtgtctgagatccatccacactgttgtgcacagttactgctcgtttgttttattgctgagtggtgttccattgtatttgattgtttccagtttagggtgattttaaatagcgttgctgtgagccctcttgtatacctatgggaacagaa";
            let tsd_s5_bytes = b"TGCACAACAGTGTGGATGGATCTCAGA";
            let tsd_s3_bytes =
                b"GCTAACAAACTTCCCCAAATGGAAAACACCCGTGTAACTGTGCACAACAGTGTGGATGGATCTCAGACA";
            let tsd_sc5 = mk_sclip(tsd_s5_bytes, true, 3);
            let tsd_sc3 = mk_sclip(tsd_s3_bytes, false, 3);
            let (m35, pre_mm) = super::find_35_match_inner(
                &super::reverse(tsd_s5_bytes),
                tsd_s3_bytes,
                false,
                false,
            );
            assert_eq!(
                (m35.max_matched_length, pre_mm),
                (27, 0),
                "find_35_match_inner must return score == 27 (28 - 1 sentinel) and pre-sentinel actual_mismatch == 0 on NA24385 27S/69S clips"
            );
            let ins_tsd_only40 = run_lgins30(
                "20",
                na24385_fa,
                69,
                tsd_sc5,
                83,
                tsd_sc3,
                crate::config::CompatProfile::only_switch(40).unwrap(),
            );
            assert!(
                !ins_tsd_only40.is_empty(),
                "only_switch(40) must preserve NA24385 unspanned 0-mismatch TSD (p3 - p5 = 14, rem5 < rem3) without sentinel mismatch poisoning"
            );
        }

        /// Real-data provenance:
        /// 1. `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/NAP1L1.NegativeRRC.bam`
        ///    (`hg38.fa`: spliced read `A00250:14:H33J2DSXX:3:1348:25626:32565` `flag=83`, `19M94N130M1S`, `NM:i:6` at `chr12:76053092-76053334`;
        ///    and post-`3636N` covered fold `-k 0 -q 20 -F 0x104` at `chr12:76056121-76060170` across `76059798..76059800 CGA->TGG` from
        ///    `A00250:14:H33J2DSXX:3:2112:7211:27038` `flag=99` `38M3636N81M259N31M` `NM:i:4`,
        ///    `A00250:14:H33J2DSXX:3:2112:7337:26757` `flag=1123` `38M3636N81M259N31M` `NM:i:3`, and
        ///    `A00250:14:H33J2DSXX:3:2260:20645:17456` `flag=99` `1S41M3636N81M259N27M` `NM:i:1`).
        /// 2. `scratch/g4/seqc2/HCC1395.bam` (`SRP162370 / SRR7890879`, `GRCh38.d1.vd1.fa` `chr1:3587740-3587960`,
        ///    `-k 0 -q 28 -m 20 -F 0x104`: MNP reads `SRR7890879.23500652` `flag=99` `150M` `NM:i:3` and
        ///    `SRR7890879.23502225` `flag=1123` `150M` `NM:i:3` at `3587744` carrying `chr1:3587883..3587886 TGGC->GGGA`,
        ///    paired with deletion read `SRR7890879.13127561` `flag=83` `mapq=51` `6S41M3D103M` `NM:i:20` at `3587841`
        ///    whose `3D` skips `3587882..3587884` before `3587885 G` + `3587886 C->A`).
        /// 3. `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829.chr20.DUPDiscSV.bam`
        ///    (`hg19.fa` `chr20:47131019-47131329`, `-m 20`, `chr20:47131169 CCCA->TGCG` at local `151..=154`, 6 full HQ `TGCG` reads
        ///    `K00172:44:H5LWLBBXX:1:2224:3244:19425` `NM:i:3`, `2:1205:10277:16172` `NM:i:3`, `1:1110:16102:13113` `NM:i:3`,
        ///    `8:2126:3742:29958` `NM:i:3`, `1:2201:2189:17315` `NM:i:3`, `1:1113:7233:46873` `NM:i:3`, plus multi-offset
        ///    cis-split reads `8:2104:9567:40121` `flag=99` `NM:i:4` `q=[37,32,37,22]` `i=2` and `8:2104:9567:40121` `flag=147`
        ///    `NM:i:19` `q=[12,22,27,27]` `i=0` + `i=2`).
        #[test]
        fn cigar_parse_and_adjust_mnp_up_cov_mask_across_intron_skip_and_multi_offset_cis_split() {
            use crate::bam::SamRecord;
            use crate::cigar::parse::CigarParser;
            use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
            use std::path::Path;

            // 1a. Spliced `94N` intron skip (`NAP1L1.NegativeRRC.bam` `A00250:14:H33J2DSXX:3:1348:25626:32565`):
            let nap_fa = b"AGATCTCCACTCTCAGGAACTGCAAAATTGAGAAAAGAAATTACAATGAATAAGAAGCTAAGCAATGCTTTTTATAAAACAACCGTTAATACTCAAGCTAAAACATTATTTACCTTCAGGAGGGGCAAAAAAGTTAAAGAAAGAGTCATTGGAAACTGTTTTAGTCACAGTACGAACTGTCCCACGTCCCTTGTGTTTCTGCTTCTTCTTAATAGTTTTCAAAGTGACATTCTTTCCTTTTTT";
            let mut ref_nap = crate::reference::Reference::new();
            ref_nap.loaded_regions.push(LoadedRegion {
                chr: "chr12".to_string(),
                sequence_start: 1,
                sequence_end: nap_fa.len() as u32,
            });
            ref_nap.region_sequences.push(nap_fa.to_vec());
            ref_nap
                .reference_sequences
                .insert("chr12".to_string(), nap_fa.to_vec());
            let reg_nap = crate::regions::Region {
                chr: "chr12".to_string(),
                start: crate::types::Pos1(1),
                end: crate::types::Pos1(nap_fa.len() as u32),
                gene: String::new(),
                amplicon: None,
            };
            let cfg_off = crate::config::Config {
                compat: crate::config::COMPAT_OFF,
                ..crate::config::Config::default()
            };
            let mut parser_nap = CigarParser::new(&ref_nap, &reg_nap, &cfg_off, false, 0, 0, 150);
            let nap_rec = SamRecord {
                name: b"A00250:14:H33J2DSXX:3:1348:25626:32565".to_vec(),
                flags: 83,
                reference_name: Some("chr12".to_string()),
                alignment_start: Some(crate::types::Pos1(1)),
                alignment_end: Some(crate::types::Pos1(243)),
                mapping_quality: Some(60),
                cigar: vec![
                    (19, CigarKind::Match),
                    (94, CigarKind::Skip),
                    (130, CigarKind::Match),
                    (1, CigarKind::SoftClip),
                ],
                sequence: b"AGATCTCCACTCTAAGTAACTTCAGTAGTGGCAATATAGTTAAAGAAAGAGTCATTGGAAACTGTTTTAGTCACAGTACGAACTGTCCCACGTCCCTTGTGTTTCTGCTTCTTCTTAATAGTTTTCAAAGTGACATTCTTTCCTTTTTTG".to_vec(),
                quality_scores: b"F:,F,F,,,,FFF,F,,:F:F:,FF,FF,FF,FF,,,:FFFFFFFFFFF:FF,,FFFF,:F,FF::FFFFF,F:,,:FF,,F:FFF::FFF:FF,FFF:FFFFFFFF,:FFFFFFFF:FFFFFF::FF,FFF:F,FF:FFFF:FFFF::,".to_vec(),
                nm: Some(6),
                ..SamRecord::default()
            };
            parser_nap.parse_cigar(&nap_rec).expect("parse NAP1L1 read");
            let site_120 = parser_nap
                .mnp_obs
                .get(&120)
                .and_then(|pm| pm.get("T"))
                .expect("expected post-intron mismatch T at local 120");
            let (&nap_ck, &nap_cnt) = site_120.iter().next().expect("site_120 bucket");
            assert_eq!(nap_cnt, 1);
            assert_eq!(
                (nap_ck.up_len, nap_ck.up_cov_mask, nap_ck.unwalked_cov_gap),
                (6, 0b0011_1111, 6),
                "94N skip must reset upstream coverage so local 120 sees exactly 6 post-intron covered bases (114..=119)"
            );

            // 1b. Post-`3636N` covered fold (`did_not_cover_pos == false`, `up_len == 2 >= k == 2`, `(up_cov_mask & 0b10) != 0`)
            //     parsed 100% from verbatim `NAP1L1.NegativeRRC.bam` reads against `VarDictJava/testdata/fastas/hg38.fa`:
            let hg38_path = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../VarDictJava/testdata/fastas/hg38.fa");
            let reg_nap_mnp = crate::regions::Region {
                chr: "chr12".to_string(),
                start: crate::types::Pos1(76_056_121),
                end: crate::types::Pos1(76_060_170),
                gene: String::new(),
                amplicon: None,
            };
            let cfg_nap_vj = crate::config::Config {
                reference: hg38_path.to_string_lossy().into_owned(),
                realign: 0,
                base_qual: 20.0,
                flag_filter: 0x104,
                compat: crate::config::COMPAT_VARDICTJAVA_1_8_3,
                ..crate::config::Config::default()
            };
            let cfg_nap_sw40 = crate::config::Config {
                compat: crate::config::CompatProfile::only_switch(39).unwrap(),
                ..cfg_nap_vj.clone()
            };
            let cfg_nap_off = crate::config::Config {
                compat: crate::config::COMPAT_OFF,
                ..cfg_nap_vj.clone()
            };
            let mut ref_nap_mnp = crate::reference::Reference::new();
            crate::reference::get_reference_with_chr_len(
                &reg_nap_mnp,
                100,
                133_275_309,
                &cfg_nap_off,
                &mut ref_nap_mnp,
            )
            .expect("load hg38.fa chr12:76056121-76060170");
            let nap_mnp_recs = [
                SamRecord {
                    name: b"A00250:14:H33J2DSXX:3:2260:20645:17456".to_vec(),
                    flags: 99,
                    reference_name: Some("chr12".to_string()),
                    alignment_start: Some(crate::types::Pos1(76_056_121)),
                    alignment_end: Some(crate::types::Pos1(76_060_164)),
                    mapping_quality: Some(60),
                    cigar: vec![
                        (1, CigarKind::SoftClip),
                        (41, CigarKind::Match),
                        (3636, CigarKind::Skip),
                        (81, CigarKind::Match),
                        (259, CigarKind::Skip),
                        (27, CigarKind::Match),
                    ],
                    sequence: b"CTTTTTCTCATCTTCAATCTTGGCCTTTTCTTTCAATTCCTCCGGAATCTCATCTTCTTCATCTGGTTTCCATTCACATTCTTCTTCCGTAGGTTCATAAATTGCATTAATAATTTCAAATCGCTTATCAAATAGAGGCTGATAGAGAAC".to_vec(),
                    quality_scores: b"FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFF:FFFFFFFFFF:FFFFFFF:FFFFFFF:FF,F,F,F:FFFFFFFFF".to_vec(),
                    nm: Some(1),
                    ..SamRecord::default()
                },
                SamRecord {
                    name: b"A00250:14:H33J2DSXX:3:2112:7337:26757".to_vec(),
                    flags: 1123,
                    reference_name: Some("chr12".to_string()),
                    alignment_start: Some(crate::types::Pos1(76_056_124)),
                    alignment_end: Some(crate::types::Pos1(76_060_168)),
                    mapping_quality: Some(60),
                    cigar: vec![
                        (38, CigarKind::Match),
                        (3636, CigarKind::Skip),
                        (81, CigarKind::Match),
                        (259, CigarKind::Skip),
                        (31, CigarKind::Match),
                    ],
                    sequence: b"TTCTCATCTTCAATCTTGGCCTTTTCTTTCAATTCCTTTGGAATCTCATCTTCTTCATCTGGTTTCCATTCACATTCTTCTTCCGTAGGTTCATAAATTGCATTAATAATTTCAAATCGCTTATCAAATAGAGGCTGATAGAGAACAGCA".to_vec(),
                    quality_scores: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F:FFFFF:F,FFFFFF:FFFFFFFFFFF:FFFFFFF:FFFFFFFFFF,FFFF,F:FFF:FFFFF,:,:F:FFF:FFF:FFFFF:F,FF,FFFFFFFF,F,::FFF:F,F:FFFFF:F".to_vec(),
                    nm: Some(3),
                    ..SamRecord::default()
                },
                SamRecord {
                    name: b"A00250:14:H33J2DSXX:3:2112:7211:27038".to_vec(),
                    flags: 99,
                    reference_name: Some("chr12".to_string()),
                    alignment_start: Some(crate::types::Pos1(76_056_124)),
                    alignment_end: Some(crate::types::Pos1(76_060_168)),
                    mapping_quality: Some(60),
                    cigar: vec![
                        (38, CigarKind::Match),
                        (3636, CigarKind::Skip),
                        (81, CigarKind::Match),
                        (259, CigarKind::Skip),
                        (31, CigarKind::Match),
                    ],
                    sequence: b"TTCTCATCTTCAATCTTGGCCTTTTCTTTCAATTCCTTTGGAATCTCATCTTCTTCATCTGGTTTCCATTCACATTCTTCTTCCGTAGGTTCATAAATTGCATTAATAATTTCAAATCGCTTATCAAATATAGGCTGATAGAGAACAGCA".to_vec(),
                    quality_scores: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:FF:FFFFFFFFFFFFFFFFFFFFFFFF,FFFFF:FFFFFF:FFF,FFFFFFFFFFFFFFFFFFFFFFFFFF:F,FFF:,F:FFFFFFFFFF,:F,FF:FFF,FFFF:F::F".to_vec(),
                    nm: Some(4),
                    ..SamRecord::default()
                },
            ];
            let run_nap_mnp = |cfg: &crate::config::Config| -> crate::variations::VariationData {
                let mut p = CigarParser::new(&ref_nap_mnp, &reg_nap_mnp, cfg, false, 0, 0, 150);
                for rec in &nap_mnp_recs {
                    p.parse_cigar(rec).expect("parse NAP1L1 MNP read");
                }
                let mut vd = p.into_variation_data_unrebalanced();
                super::adjust_mnp(
                    &ref_nap_mnp,
                    "chr12",
                    80_000_000,
                    &reg_nap_mnp,
                    cfg,
                    &mut vd,
                );
                vd
            };
            let vd_nap_vj = run_nap_mnp(&cfg_nap_vj);
            let vd_nap_sw40 = run_nap_mnp(&cfg_nap_sw40);
            let vd_nap_off = run_nap_mnp(&cfg_nap_off);
            assert_eq!(
                vd_nap_sw40
                    .non_insertion_variants
                    .get(&76_059_798)
                    .unwrap()
                    .map
                    .get("T&GG")
                    .unwrap()
                    .cnt,
                3,
                "Switch 40 alone folds post-3636N 76059800 A>G read (20645:17456) into 76059798 T&GG (2 -> 3)"
            );
            assert_eq!(
                (
                    vd_nap_off
                        .non_insertion_variants
                        .get(&76_059_798)
                        .unwrap()
                        .map
                        .get("T&GG")
                        .unwrap()
                        .cnt,
                    vd_nap_off
                        .non_insertion_variants
                        .get(&76_059_800)
                        .unwrap()
                        .map
                        .get("G")
                        .unwrap()
                        .cnt,
                ),
                (2, 1),
                "under COMPAT_OFF (Switch 40 + Switch 44), trans CGG read (76059798=C REF Q37, 76059800=G ALT Q37) stays on 76059800 G while cis TGG stays at 2"
            );
            assert_eq!(
                (
                    vd_nap_vj.ref_coverage.get(&76_059_798).copied(),
                    vd_nap_sw40.ref_coverage.get(&76_059_798).copied(),
                    vd_nap_off.ref_coverage.get(&76_059_798).copied(),
                ),
                (Some(4), Some(3), Some(3)),
                "post-3636N exon starting at 76059798 (up_len=2, up_cov_mask=0b11) already covered 76059798 and must NOT double-increment ref_coverage under Switch 40 or --compat=off"
            );

            // 2. Across-gap skipped fold (`did_not_cover_pos == true`, `0 < up_len = 1 < k = 3` and `unwalked_cov_gap = 1 < 3`)
            //    from verbatim `HCC1395.bam` reads (`GRCh38.d1.vd1.fa` `chr1:3587740-3587960`, offset 3587740 -> 1):
            let hcc_gap_fa = b"CCATCGCAACACCTCCCTGCAGACTCAAAGCCTGCGCAGGCCATGGATTTCCTGAGAATGTGTTTGTCCTCCCTGGACAGCTCAGCATCCCCCAGGTAGCAAGGGGACAGGAGGGGCCAGGAGGGGACAGGAGTGGCCAGGAGTGGCCAGGAGGGGGCAGGAGTGGCCAGGAGGGGGCAGGAGAGGCCAGGAGGGGGCAGGAGGGGGCAGGAGGGGGCAGG";
            let mut ref_hcc_gap = crate::reference::Reference::new();
            ref_hcc_gap.loaded_regions.push(LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: hcc_gap_fa.len() as u32,
            });
            ref_hcc_gap.region_sequences.push(hcc_gap_fa.to_vec());
            ref_hcc_gap
                .reference_sequences
                .insert("chr1".to_string(), hcc_gap_fa.to_vec());
            // Region starts at MNP anchor local `144` (`chr1:3587883`) so `13127561`'s `3D` anchored at local `143`
            // (`3587882 < region.start`) does not add deletion coverage at `144`, leaving `ref_coverage[144] == 2` pre-fold.
            let reg_hcc_gap = crate::regions::Region {
                chr: "chr1".to_string(),
                start: crate::types::Pos1(144),
                end: crate::types::Pos1(hcc_gap_fa.len() as u32),
                gene: String::new(),
                amplicon: None,
            };
            let cfg_hcc_gap = crate::config::Config {
                realign: 0,
                base_qual: 28.0,
                max_mismatches: 20,
                flag_filter: 0x104,
                compat: crate::config::COMPAT_OFF,
                ..crate::config::Config::default()
            };
            let hcc_gap_recs = [
                SamRecord {
                    name: b"SRR7890879.23500652".to_vec(),
                    flags: 99,
                    reference_name: Some("chr1".to_string()),
                    alignment_start: Some(crate::types::Pos1(5)),
                    alignment_end: Some(crate::types::Pos1(154)),
                    mapping_quality: Some(60),
                    cigar: vec![(150, CigarKind::Match)],
                    sequence: b"CGCAACACCTCCCTGCAGACTCAAAGCCTGCGCAGGCCATGGATTTCCTGAGAATGTGTTTGTCCTCCCTGGACAGCTCAGCATCCCCCAGGTAGCAAGGGGACAGGAGGGGCCAGGAGGGGACAGGAGTGGCCAGGAGGGGACAGGAGT".to_vec(),
                    quality_scores: b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJFJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJFJJJJJJF".to_vec(),
                    nm: Some(3),
                    ..SamRecord::default()
                },
                SamRecord {
                    name: b"SRR7890879.23502225".to_vec(),
                    flags: 1123,
                    reference_name: Some("chr1".to_string()),
                    alignment_start: Some(crate::types::Pos1(5)),
                    alignment_end: Some(crate::types::Pos1(154)),
                    mapping_quality: Some(60),
                    cigar: vec![(150, CigarKind::Match)],
                    sequence: b"CGCAACACCTCCCTGCAGACTCAAAGCCTGCGCAGGCCATGGATTTCCTGAGAATGTGTTTGTCCTCCCTGGACAGCTCAGCATCCCCCAGGTAGCAAGGGGACAGGAGGGGCCAGGAGGGGACAGGAGTGGCCAGGAGGGGACAGGAGT".to_vec(),
                    quality_scores: b"AAFFFJJFFFJJJJJJJJJJJJJJ<JJFJJJJ<<FJJJJJJJJJJJJJJJ<FFFJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJAAJJJJF<77FJJJJFJFJJJJ7JJJJ7JJJJJJFJJJJJJJJFJJJJJJJJJJF".to_vec(),
                    nm: Some(3),
                    ..SamRecord::default()
                },
                SamRecord {
                    name: b"SRR7890879.13127561".to_vec(),
                    flags: 83,
                    reference_name: Some("chr1".to_string()),
                    alignment_start: Some(crate::types::Pos1(102)),
                    alignment_end: Some(crate::types::Pos1(248)),
                    mapping_quality: Some(51),
                    cigar: vec![
                        (6, CigarKind::SoftClip),
                        (41, CigarKind::Match),
                        (3, CigarKind::Deletion),
                        (103, CigarKind::Match),
                    ],
                    sequence: b"GACAGGAGGGGACAGAAGGAGACAGGAGGGGACAGGAGTGGACAGGAGACAGGAGGGGACAGGAATGGCCAAGAGGGGACAGGAGTGGCCAGGAGGGGGCAGAAGTGGCCAGGAGTGGGCAGGAGGGGGCAGGACAGGCCAGGAGGAGGC".to_vec(),
                    quality_scores: b"A7-<<A7<77-A-FAAAFAA7-7A7FAJFFAA-AFFAF-JAA-FFAA<AAAJJJJJJJJFJJJJFJJFJAJFFAJJJFJJJJJFJ<JFJFJF7JJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA".to_vec(),
                    nm: Some(20),
                    ..SamRecord::default()
                },
            ];
            let mut parser_hcc_gap =
                CigarParser::new(&ref_hcc_gap, &reg_hcc_gap, &cfg_hcc_gap, false, 0, 0, 150);
            for rec in &hcc_gap_recs {
                parser_hcc_gap
                    .parse_cigar(rec)
                    .expect("parse HCC1395 gap read");
            }
            let site_147 = parser_hcc_gap
                .mnp_obs
                .get(&147)
                .and_then(|pm| pm.get("A"))
                .expect("expected post-3D mismatch A at local 147");
            let (&gap_ck, &gap_cnt) = site_147.iter().next().expect("site_147 bucket");
            assert_eq!(
                (gap_cnt, gap_ck.up_len, gap_ck.up_cov_mask, gap_ck.unwalked_cov_gap),
                (1, 1, 0b1, 1),
                "post-3D 103M starting at 146 must record up_len=1, up_cov_mask=0b1, unwalked_cov_gap=1 at local 147"
            );
            let mut vd_hcc_gap = parser_hcc_gap.into_variation_data_unrebalanced();
            assert_eq!(vd_hcc_gap.ref_coverage.get(&144).copied(), Some(2));
            super::adjust_mnp(
                &ref_hcc_gap,
                "chr1",
                hcc_gap_fa.len() as u32,
                &reg_hcc_gap,
                &cfg_hcc_gap,
                &mut vd_hcc_gap,
            );
            assert_eq!(
                vd_hcc_gap
                    .non_insertion_variants
                    .get(&144)
                    .unwrap()
                    .map
                    .get("G&GGA")
                    .unwrap()
                    .cnt,
                3,
                "post-3D suffix A at 147 must fold into MNP G&GGA at 144 (2 -> 3)"
            );
            assert_eq!(
                vd_hcc_gap.ref_coverage.get(&144).copied(),
                Some(3),
                "across-3D fold (up_len=1 < k=3, unwalked_cov_gap=1 < 3) must increment ref_coverage[144] (2 -> 3)"
            );

            // 3. Multi-offset (`i = 0` and `i = 2`) cis splits on `Colo829.chr20.DUPDiscSV.bam` `chr20:47131169 CCCA->TGCG` (local `151..=154`):
            let colo_mnp_fa = b"GCCTAGGGCTCCAGCTGCAGAACCCACAGATGTAAACGATGGCACCGGCTCTTCCCAGGATCTCCAGCGCCACTACCCTCAAACTAAAACAGCAGCACCAGCTCCTTTCTGGTTCTCCAGTTCCATAACACTCAGGCATGAACAGCAGCACCCACTCCTCCTTCCGGCTCAAGATTCACTACCCTCAGACTAGTACAGcaaaaccggttcctccctggatctccagctaaatgactctcagactggaaaggcagcaccagctcctccgtggatctccggctccacgacactcaaaacaacacggctcctcc";
            let colo_upper: Vec<u8> = colo_mnp_fa.iter().map(|b| b.to_ascii_uppercase()).collect();
            let mut ref_colo = crate::reference::Reference::new();
            ref_colo.loaded_regions.push(LoadedRegion {
                chr: "chr20".to_string(),
                sequence_start: 1,
                sequence_end: colo_upper.len() as u32,
            });
            ref_colo.region_sequences.push(colo_upper.clone());
            ref_colo
                .reference_sequences
                .insert("chr20".to_string(), colo_upper);
            let reg_colo = crate::regions::Region {
                chr: "chr20".to_string(),
                start: crate::types::Pos1(1),
                end: crate::types::Pos1(colo_mnp_fa.len() as u32),
                gene: String::new(),
                amplicon: None,
            };
            let cfg_colo = crate::config::Config {
                max_mismatches: 20,
                compat: crate::config::COMPAT_OFF,
                ..crate::config::Config::default()
            };
            type RealMatchRead<'a> = (&'a str, u16, u32, u32, i32, &'a [u8], &'a [u8]);
            let colo_reads: [RealMatchRead<'_>; 8] = [
                ("K00172:44:H5LWLBBXX:1:2224:3244:19425", 83, 28, 150, 3, b"AGATGTAAACGATGGCACCGGCTCTTCCCAGGATCTCCAGCGCCACTACCCTCAAACTAAAACAGCAGCACCAGCTCCTTTCTGGTTCTCCAGTTCCATAACACTCAGGCATGAACAGCAGCATGCGCTCCTCCTTCCGGCTCAAGATTC", b"<JFJJJJ<FJJFJJJJJJJJJJJJJJJJJJFJAJJFJJJJJJJFFJJFJJJJJJJFJJJF<AJAFJJJJ<JJFAJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("K00172:44:H5LWLBBXX:2:1205:10277:16172", 99, 60, 150, 3, b"ATCTCCAGCGCCACTACCCTCAAACTAAAACAGCAGCACCAGCTCCTTTCTGGTTCTCCAGTTCCATAACACTCAGGCATGAACAGCAGCATGCGCTCCTCCTTCCGGCTCAAGATTCACTACCCTCAGACTAGTACAGCAAAACCGGTT", b"AAFFFJJJJJJJJJFJJJJFJJAJJFJJJJJJJJJJJFJJJJJAJJJFAJJFFFFJ<FJJFAFJFJ<JAF<FFJJJAAA<JJJJAFJJJJJ<JFJJAFJ<FJFAFJJJJFFFJJJFJFAFAFJJFFF<F<FFFFJFJJFJAF-<JA<F-)"),
                ("K00172:44:H5LWLBBXX:8:2104:9567:40121", 99, 72, 150, 4, b"ACTACCCTCAAACTAAAACAGCAGCACCAGCTCCTTTCTGGTTCTCCAGTTCCATAACACCCAGGCATGAACAGCAGCATGCGCTCCTCCTTCCGGCTCAAGATTCACTACCCTCAGACTAGTACAGCAAAACCGGTTCCTCCCTGGATC", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ<7FAF-FAF-FFF----FFJ<F7JA-77--7<-7-<7A77J7AFFAF7<JF<FFJFJJJF<<7A<AJJ7-7F<<FAA<-AJJJJJJJAFFFJJJJJJJAJFA<JFJJJJJJJFJF"),
                ("K00172:44:H5LWLBBXX:1:1110:16102:13113", 163, 113, 150, 3, b"TTCTCCAGTTCCATAACACTCAGGCATGAACAGCAGCATGCGCTCCTCCTTCCGGCTCAAGATTCACTACCCTCAGACTAGTACAGCAAAACCGGTTCCTCCCTGGATCTCCAGCTAAATGACTCTCAGACTGGAAAGGCAGCACCAGCT", b"AAFFFJJJJJJFFJFJJJJJJJJJJJJJJJJJJJJJFFFJFJJJJJJJJJJJJJFJAFFJJFJJJFJFJJJJJJJJFJJJJJJJJJJJJAFJJJJJJJJJJJJJJJJJJJJJJJJAFJJ<AJJFJJJJFJJJJAJJJJJJJJJJJJ<FJ)"),
                ("K00172:44:H5LWLBBXX:8:2104:9567:40121", 147, 117, 150, 19, b"CCAGTTCCATAACACTCAGGCATGAACAGCAGCATGCGCTCCTCCTTCCGGCTCTAGATTCTCTGCCCTCCGCCGAGTACTGCAATCTCGGTCCCTCCCTGGCTCTCCCGCTCTATGACCCTCAGACTGGAAAGGCAGCACCAGCTCCTC", b"<A7JJJFA<A-<<--<A7JJAFJJA7FFAA-<A7-7<<AJA<F)AFA)---7A---<F7-7-----7--7---7-<A--<--FA7----7------7A-7-F-JF7-7-F-F--<--7A-JJFF7JJJAFJJ-FJJJJJJJFFJJFFFAA"),
                ("K00172:44:H5LWLBBXX:8:2126:3742:29958", 83, 117, 150, 3, b"CCAGTTCCATAACACTCAGGCATGAACAGCAGCATGCGCTCCTCCTTCCGGCTCAAGATTCACTACCCTCAGACTAGTACAGCAAAACCGGTTCCTCCCTGGATCTCCAGCTAAATGACTCTCAGACTGGAAAGGCAGCACCAGCTCCTC", b"JA<JJJJJJ<7-<-<FF-JJJJJJFAJFFJ<JJJJJJJJJJJJJJJ<JJJJJJFAAF<JJFJJF-JJJJJFJJJFJJJJAJJJJJAFJJJJJJJJJJJJJJFFAJJJFFJJAJJFJF7JJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
                ("K00172:44:H5LWLBBXX:1:2201:2189:17315", 99, 128, 150, 3, b"ACACTCAGGCATGAACAGCAGCATGCGCTCCTCCTTCCGGCTCAAGATTCACTACCCTCAGACTAGTACAGCAAAACCGGTTCCTCCCTGGATCTCCAGCTAAATGACTCTCAGACTGGAAAGGCAGCACCAGCTCCTCCGTGGATCTCC", b"AAFFFJJFJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJAFJFJJJJAJFJJJJJJJJFJJ<JJFJ<FFJJJJJJJJFJJJFJFJJJJJJFJJJJJJJJJJJJJJJJJJJJJJFFFFFJJJJJAJFJJJJJJJJFJFJFJJJFJJJJJFJJ"),
                ("K00172:44:H5LWLBBXX:1:1113:7233:46873", 99, 131, 150, 3, b"CTCAGGCATGAACAGCAGCATGCGCTCCTCCTTCCGGCTCAAGATTCACTACCCTCAGACTAGTACAGCAAAACCGGTTCCTCCCTGGATCTCCAGCTAAATGACTCTCAGACTGGAAAGGCAGCACCAGCTCCTCCGTGGATCTCCGGC", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJFJ7FJJFFAFAJJJJJJJJ<A<<FJAAFFAFJJJJFJJJJJJJFJJFJF7FFFJFFJFFAJJFJFJFFJ<JJJJFJFJJJJJ<)<AJF77FAJJ"),
            ];
            let mut parser_colo =
                CigarParser::new(&ref_colo, &reg_colo, &cfg_colo, false, 0, 0, 150);
            for (qn, flg, st, mlen, nm_val, seq, qual) in colo_reads {
                let rec = SamRecord {
                    name: qn.as_bytes().to_vec(),
                    flags: flg,
                    reference_name: Some("chr20".to_string()),
                    alignment_start: Some(crate::types::Pos1(st)),
                    alignment_end: Some(crate::types::Pos1(st + mlen - 1)),
                    mapping_quality: Some(60),
                    cigar: vec![(mlen, CigarKind::Match)],
                    sequence: seq.to_vec(),
                    quality_scores: qual.to_vec(),
                    nm: Some(nm_val),
                    ..SamRecord::default()
                };
                parser_colo
                    .parse_cigar(&rec)
                    .expect("parse Colo829 MNP read");
            }
            let mut vd_colo = parser_colo.into_variation_data_unrebalanced();
            assert_eq!(vd_colo.ref_coverage.get(&151).copied(), Some(8));
            let pre_151 = &vd_colo.non_insertion_variants.get(&151).unwrap().map;
            assert!(
                pre_151.contains_key("T") && pre_151.contains_key("T&G"),
                "pre-adjust_mnp pileup must hold both multi-offset cis prefixes T and T&G at 151"
            );
            assert!(
                vd_colo.non_insertion_variants.contains_key(&152)
                    && vd_colo.non_insertion_variants.contains_key(&154),
                "pre-adjust_mnp pileup must hold multi-offset cis suffixes at 152 (i=0) and 154 (i=2)"
            );
            super::adjust_mnp(
                &ref_colo,
                "chr20",
                colo_mnp_fa.len() as u32,
                &reg_colo,
                &cfg_colo,
                &mut vd_colo,
            );
            assert_eq!(
                vd_colo.ref_coverage.get(&151).copied(),
                Some(8),
                "multi-offset (i=0 and i=2) cis splits on Colo829 chr20:47131169 must NOT inflate ref_coverage[151]"
            );
            let map_151 = &vd_colo.non_insertion_variants.get(&151).unwrap().map;
            assert!(
                map_151.contains_key("T&GCG")
                    && !map_151.contains_key("T")
                    && !map_151.contains_key("T&G"),
                "all multi-offset cis prefix partials at 151 must be pruned, got keys: {:?}",
                map_151.keys().collect::<Vec<_>>()
            );

            // 4. Hard per-site (`MAX_MNP_CTX_BUCKETS_PER_SITE = 256` with 59 reserved fallback slots)
            //    and parser-wide (`MAX_MNP_OBS_TOTAL_BUCKETS = 262_144`) cap enforcement before
            //    allocating new position/allele maps, leaving global-cap overflow to `residual_right`:
            let mut parser_cap =
                CigarParser::new(&ref_colo, &reg_colo, &cfg_colo, false, 0, 0, 150);
            parser_cap.mnp_obs_total_buckets = crate::variations::MAX_MNP_OBS_TOTAL_BUCKETS;
            let cap_rec = SamRecord {
                name: colo_reads[4].0.as_bytes().to_vec(),
                flags: colo_reads[4].1,
                reference_name: Some("chr20".to_string()),
                alignment_start: Some(crate::types::Pos1(colo_reads[4].2)),
                alignment_end: Some(crate::types::Pos1(colo_reads[4].2 + colo_reads[4].3 - 1)),
                mapping_quality: Some(60),
                cigar: vec![(colo_reads[4].3, CigarKind::Match)],
                sequence: colo_reads[4].5.to_vec(),
                quality_scores: colo_reads[4].6.to_vec(),
                nm: Some(colo_reads[4].4),
                ..SamRecord::default()
            };
            parser_cap
                .parse_cigar(&cap_rec)
                .expect("parse Colo829 read at global MNP cap");
            assert_eq!(
                parser_cap.mnp_obs_total_buckets,
                crate::variations::MAX_MNP_OBS_TOTAL_BUCKETS,
                "parser-wide cap must never be exceeded"
            );
            assert!(
                parser_cap.mnp_obs.is_empty(),
                "parser-wide cap must block allocating new position/allele maps"
            );
            let mut parser_site_cap =
                CigarParser::new(&ref_colo, &reg_colo, &cfg_colo, false, 0, 0, 150);
            {
                let mut pre_site = crate::variations::MnpObsSiteMap::default();
                for idx in 0..crate::variations::MAX_MNP_CTX_BUCKETS_PER_SITE {
                    let mut k = crate::variations::MnpContextKey {
                        up_len: 16,
                        up_hq_mask: idx as u16,
                        ..Default::default()
                    };
                    k.up_seq[0] = b'A';
                    pre_site.insert(k, 1);
                }
                parser_site_cap.mnp_obs_total_buckets = pre_site.len();
                parser_site_cap
                    .mnp_obs
                    .entry(154)
                    .or_default()
                    .insert("G".to_string(), pre_site);
            }
            parser_site_cap
                .parse_cigar(&cap_rec)
                .expect("parse verbatim Colo829 read at site MNP cap");
            let site_154_len = parser_site_cap.mnp_obs[&154]["G"].len();
            assert_eq!(
                site_154_len,
                crate::variations::MAX_MNP_CTX_BUCKETS_PER_SITE,
                "per-site bucket count {site_154_len} must never exceed MAX_MNP_CTX_BUCKETS_PER_SITE"
            );
            let total_tracked_buckets: usize = parser_site_cap
                .mnp_obs
                .values()
                .flat_map(|pm| pm.values())
                .map(|sm| sm.len())
                .sum();
            assert_eq!(
                parser_site_cap.mnp_obs_total_buckets, total_tracked_buckets,
                "mnp_obs_total_buckets must equal exact sum of site_map lengths without counting dropped site-cap overflow at 154"
            );
        }
    }

    /// Real-data provenance: verbatim `NIST GIAB HG002` `GRCh38_GIABv3` `chr20:9996000-10120000`
    /// (`hg002_ont_ul`) reference slice from `fixtures/v120/v120_real_loci.tsv.gz`.
    /// Verifies `find_bp` preserves exact VarDictJava v1.8.3 behavior (`search_cap = 400`,
    /// `maxmm - n/100`, `8 + n/10`) even when `-I 600 > 500` under default `--compat=vardictjava`
    /// and short-read `--compat=off`.
    #[test]
    fn v120_wb_fix_find_bp_default_parity_above_500_vs_long_read_mode() {
        use flate2::read::GzDecoder;
        use std::io::{BufRead, BufReader};
        use std::path::Path;

        let gz_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let file = std::fs::File::open(&gz_path).expect("open v120_real_loci.tsv.gz");
        let reader = BufReader::new(GzDecoder::new(file));
        let mut ul_seq: Option<Vec<u8>> = None;
        for line in reader.lines() {
            let line = line.expect("read line");
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.first().copied() == Some("REF") && cols.get(1).copied() == Some("hg002_ont_ul")
            {
                ul_seq = Some(cols[5].as_bytes().to_vec());
                break;
            }
        }
        let ul_seq = ul_seq.expect("hg002_ont_ul REF");
        let slice_len = 4_000usize;
        let mut ref_bp = Reference::new();
        ref_bp
            .reference_sequences
            .insert("chr20".to_string(), ul_seq[..slice_len].to_vec());
        ref_bp.loaded_regions.push(crate::reference::LoadedRegion {
            chr: "chr20".to_string(),
            sequence_start: 1,
            sequence_end: slice_len as u32,
        });

        // Segment at 1-based 1_551..=1_610 (`550 bp` downstream of 1_000, > v1.8.3's 400-bp cap):
        let target_60 = &ul_seq[1_550..1_610];
        assert_eq!(
            find_bp(target_60, 1_000, &ref_bp, 1, "chr20", 600, slice_len as u32),
            0,
            "public find_bp(..., indel_size=600) must preserve v1.8.3 search_cap=400 and return 0"
        );
        assert_eq!(
            find_bp_with_mode(
                target_60,
                1_000,
                &ref_bp,
                1,
                "chr20",
                600,
                slice_len as u32,
                false
            ),
            0
        );
        assert_eq!(
            find_bp_with_mode(
                target_60,
                1_000,
                &ref_bp,
                1,
                "chr20",
                600,
                slice_len as u32,
                true
            ),
            1_551,
            "find_bp_with_mode(..., indel_size=600, true) must activate long-read scaling and locate 1551"
        );
    }

    /// Real-data provenance:
    /// 1. `NIST GIAB HG008-T` & `HG008-N` (`GRCh38_GIABv3`):
    ///    - `chr5:82908680-82909020` (`chr5:82908839`: `hap1` `82908839 C&G` vs `hap2` `82908839 T>C`
    ///      rescued from false trans-inflated `C&G` when `82908840 A>G` read `2664:2311:18740` carries
    ///      `82908839='T'` Q37 REF),
    ///    - `chr8:75015540-75015850` (`chr8:75015695 AT>CC` MNP: 4 verbatim `151M` `CIS_HQ` reads
    ///      plus 1 verbatim `CIS_SPLIT` read `A00529:715:HM2CNDSX7:2:1312:24099:18270` vs 2 verbatim
    ///      `NM=1` trans `75015696 T>C` reads `A00593:751:HVWWFDSX7:2:1121:18023:34554` &
    ///      `A00593:751:HVWWFDSX7:2:1402:22571:29997`),
    ///    - `chr9:136792090-136792400` (`chr9:136792245 CC>TT` UV MNV: 5 `CIS_HQ` `(37,37)` reads
    ///      plus 2 `+5.0` Phred `CIS_SPLIT` `(25,37)` reads),
    ///    - `chr8:133540780-133541100` (`chr8:133540930..133540934 TAGAC->GACAT` 5-bp cis MNV chained
    ///      across `LEFT CHECK` and `RIGHT CHECK` via intermediate `(133540932, "C&AT")` and `(133540934, "T")`).
    /// 2. `Colo829.chr20.INVSV.bam` (`hg19` `chr20:47132050-47132380`, `COLO829` melanoma UV dimer
    ///    `chr20:47132214 GG>AA` / reverse-strand `CC>TT` with HQ + `+5.0` Phred cis-split reads).
    #[test]
    fn wave8_switch44_cis_mnv_phasing_rescues_hg008_trans_snvs_and_preserves_colo829_hg008_cis_mnvs(
    ) {
        use crate::bam::SamRecord;
        use crate::cigar::parse::CigarParser;
        use crate::config::{CompatProfile, Config, COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};
        use crate::regions::Region;
        use crate::types::Pos1;
        use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

        type Read151<'a> = (&'a str, u16, u32, i32, &'a [u8], &'a [u8]);
        let mk_rec = |chr: &str, r: Read151<'_>| SamRecord {
            name: r.0.as_bytes().to_vec(),
            flags: r.1,
            reference_name: Some(chr.to_string()),
            alignment_start: Some(Pos1(r.2)),
            alignment_end: Some(Pos1(r.2 + (r.4.len() as u32) - 1)),
            mapping_quality: Some(60),
            cigar: vec![(r.4.len() as u32, CigarKind::Match)],
            sequence: r.4.to_vec(),
            quality_scores: r.5.to_vec(),
            nm: Some(r.3),
            ..SamRecord::default()
        };

        // --- Part A: Verbatim HG008-T chr8:75015695 AT>CC (4 CIS_HQ + 1 CIS_SPLIT + 2 PURE_TRANS 75015696 T>C) ---
        let ref_c8_seq = b"ACTTGTGCATTCAAGTGAACATTTTTTACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGATGCATTAACTAAAATGAGTAGACAAGAAGTGCCCATATATGTCCCTCTGTTGTGTAAGCCATTTTAAAATTCCTAGAAGCGTTTGCAGCATTTTTTCCTTGTGTGGGTGTTTTTCATATTCTCTGTGTCCAAACCTCCAACCTACCTGCCTCTTC".to_vec();
        let mut ref_c8 = Reference::new();
        ref_c8.loaded_regions.push(LoadedRegion {
            chr: "chr8".to_string(),
            sequence_start: 75_015_540,
            sequence_end: 75_015_540 + (ref_c8_seq.len() as u32) - 1,
        });
        ref_c8.region_sequences.push(ref_c8_seq);
        let reg_c8 = Region {
            chr: "chr8".to_string(),
            start: Pos1(75_015_555),
            end: Pos1(75_015_800),
            gene: "HG008_C8".to_string(),
            amplicon: None,
        };

        let c8_cis_hq: [Read151<'_>; 4] = [
            ("A00593:751:HVWWFDSX7:2:2450:1841:3396", 147, 75_015_560, 2, b"ATTTTTTACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAAT", b"FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFF:FFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
            ("A00593:751:HVWWFDSX7:2:2477:10601:24831", 83, 75_015_561, 2, b"TTTTTTACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAATG", b":FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:F:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
            ("A00529:715:HM2CNDSX7:2:1312:24532:4492", 99, 75_015_569, 2, b"TGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAATGAGTAGACA", b"FFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFF,F:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFF"),
            ("A00900:594:HJVHNDSX7:1:1217:18774:1564", 99, 75_015_573, 2, b"TTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAATGAGTAGACAAGAA", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
        ];
        let c8_cis_split: Read151<'_> = (
            "A00529:715:HM2CNDSX7:2:1312:24099:18270",
            99,
            75_015_569,
            2,
            b"TGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGCCGCATTAACTAAAATGAGTAGACA",
            b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFF:FFFFFF:FFF",
        );
        let c8_pure_trans: [Read151<'_>; 2] = [
            ("A00593:751:HVWWFDSX7:2:1121:18023:34554", 99, 75_015_561, 1, b"TTTTTTACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGACGCATTAACTAAAATG", b"FFFFFFFFFFF:FFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
            ("A00593:751:HVWWFDSX7:2:1402:22571:29997", 99, 75_015_566, 1, b"TACTGCCTTGTACTTTTTTCTTGATGACTAAAAGAGGAATAATGTAGACGAAGTGTATTAGGAAATATTTGAACAATTGCAGCCCTTTTTTAGTGCTCATAATGACACGTGTCTTTTTTTCCCTTAATGACGCATTAACTAAAATGAGTAG", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF::FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:FFFFFFFFF,:FF,FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFF,"),
        ];

        let run_c8 = |compat: CompatProfile, include_cis_split: bool| {
            let cfg = Config {
                compat,
                ..Config::default()
            };
            let mut p = CigarParser::new(&ref_c8, &reg_c8, &cfg, false, 0, 0, 151);
            for &r in &c8_cis_hq {
                p.parse_cigar(&mk_rec("chr8", r)).expect("parse cis_hq");
            }
            if include_cis_split {
                p.parse_cigar(&mk_rec("chr8", c8_cis_split))
                    .expect("parse cis_split");
            }
            for &r in &c8_pure_trans {
                p.parse_cigar(&mk_rec("chr8", r)).expect("parse pure_trans");
            }
            let mut vd = p.into_variation_data_unrebalanced();
            let pre_mnp = vd.non_insertion_variants.get(&75_015_695).unwrap().map["C&C"].clone();
            let pre_right = vd.non_insertion_variants.get(&75_015_696).unwrap().map["C"].clone();
            super::adjust_mnp(&ref_c8, "chr8", 145_138_636, &reg_c8, &cfg, &mut vd);
            (vd, pre_mnp, pre_right)
        };

        // 1. Default & Switch 40 alone fold ALL right="C" reads (1 cis-split + 2 trans = 3 < 4) into C&C:
        for compat in [
            COMPAT_VARDICTJAVA_1_8_3,
            CompatProfile::only_switch(39).unwrap(),
        ] {
            let (vd_old, _, _) = run_c8(compat, true);
            assert_eq!(
                vd_old.non_insertion_variants.get(&75_015_695).unwrap().map["C&C"].cnt,
                7
            );
            assert!(
                !vd_old
                    .non_insertion_variants
                    .get(&75_015_696)
                    .is_some_and(|m| m.map.contains_key("C")),
                "without Switch 44, trans SNV at 75015696 T>C is wiped out"
            );
        }

        // 2. Switch 44 alone (`only_switch(43)`, with Switch 40 OFF!) AND `COMPAT_OFF`:
        for compat in [CompatProfile::only_switch(43).unwrap(), COMPAT_OFF] {
            // (a) Pure-trans right (`include_cis_split = false`, `fold_cnt == 0, keep_cnt == 2`):
            let (vd_pure, pre_mnp_pure, pre_right_pure) = run_c8(compat, false);
            let post_mnp_pure =
                &vd_pure.non_insertion_variants.get(&75_015_695).unwrap().map["C&C"];
            let post_right_pure =
                &vd_pure.non_insertion_variants.get(&75_015_696).unwrap().map["C"];
            assert_eq!(post_mnp_pure.cnt, pre_mnp_pure.cnt);
            assert_eq!(
                (
                    post_right_pure.cnt,
                    post_right_pure.pmean,
                    post_right_pure.qmean
                ),
                (
                    pre_right_pure.cnt,
                    pre_right_pure.pmean,
                    pre_right_pure.qmean
                ),
                "pure-trans right SNV must remain 100% untouched under Switch 44"
            );

            // (b) Mixed cis-split + trans right (`fold_cnt == 1, keep_cnt == 2`):
            // exact remainder conservation (`(post_mnp - pre_mnp) + post_right == pre_right`)!
            let (vd_mix, pre_mnp_mix, pre_right_mix) = run_c8(compat, true);
            let post_mnp_mix = &vd_mix.non_insertion_variants.get(&75_015_695).unwrap().map["C&C"];
            let post_right_mix = &vd_mix.non_insertion_variants.get(&75_015_696).unwrap().map["C"];
            assert_eq!(pre_right_mix.cnt, 3);
            assert_eq!(
                post_mnp_mix.cnt, 5,
                "Switch 44 must fold the 1 cis-split read into C&C (4 -> 5)"
            );
            assert_eq!(
                post_right_mix.cnt, 2,
                "Switch 44 must retain all 2 trans T>C reads on right_vars[75015696][\"C\"]"
            );
            let folded_pmean = post_mnp_mix.pmean - pre_mnp_mix.pmean;
            let folded_qmean = post_mnp_mix.qmean - pre_mnp_mix.qmean;
            assert!(
                (folded_pmean + post_right_mix.pmean - pre_right_mix.pmean).abs() < 1e-9
                    && (folded_qmean + post_right_mix.qmean - pre_right_mix.qmean).abs() < 1e-9,
                "exact remainder conservation must hold across pmean and qmean"
            );
            assert_eq!(
                (post_mnp_mix.fwd - pre_mnp_mix.fwd) + post_right_mix.fwd,
                pre_right_mix.fwd
            );
            assert_eq!(
                (post_mnp_mix.rev - pre_mnp_mix.rev) + post_right_mix.rev,
                pre_right_mix.rev
            );
        }

        // --- Part C: Falsification — HG008 chr9:136792245 CC>TT UV MNV preserves 100% of +5.0 Phred cis-split reads ---
        let ref_c9_seq = b"GGCTGTGGTTCTGCGTCCCTGACTCTGACATGGAGCCCCAGGTCTCGGCGGGAGCCCCACCTGAGCCCACCCACCACGTCTGTCAGGAAGTAGCCTGTGCCCGGTTCTCTTAGCCTGGGAAGCACAGAGGCCCCAGCCCTCTTCCATTTCCTGCTCCACAGTTGCAGGCTCTGTGGTCAGCTACGGGGTGACGAGAGTGGAGTCGGAGAAATGCAACAACCTCTGGCTCTTCCTGGAGACCGGGCAGCTCCCCAAAGACAGGAGCACAGGTGAGAGAGCCTGGGGGTTAGCGAGAAGTGAATGCCACCTCT".to_vec();
        let mut ref_c9 = Reference::new();
        ref_c9.loaded_regions.push(LoadedRegion {
            chr: "chr9".to_string(),
            sequence_start: 136_792_090,
            sequence_end: 136_792_090 + (ref_c9_seq.len() as u32) - 1,
        });
        ref_c9.region_sequences.push(ref_c9_seq);
        let reg_c9 = Region {
            chr: "chr9".to_string(),
            start: Pos1(136_792_100),
            end: Pos1(136_792_300),
            gene: "UV_CCTT".to_string(),
            amplicon: None,
        };
        let uv_reads: [Read151<'_>; 7] = [
            ("A00593:751:HVWWFDSX7:2:1176:14118:34053", 99, 136_792_108, 2, b"CTGACTCTGACATGGAGCCCCAGGTCTCGGCGGGAGCCCCACCTGAGCCCACCCACCACGTCTGTCAGGAAGTAGCCTGTGCCCGGTTCTCTTAGCCTGGGAAGCACAGAGGCCCCAGCCCTCTTCCATTTCCTGCTTTACAGTTGCAGGC", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFF:FFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFF"),
            ("A00593:751:HVWWFDSX7:2:2608:25997:19210", 99, 136_792_110, 2, b"GACTCTGACATGGAGCCCCAGGTCTCGGCGGGAGCCCCACCTGAGCCCACCCACCACGTCTGTCAGGAAGTAGCCTGTGCCCGGTTCTCTTAGCCTGGGAAGCACAGAGGCCCCAGCCCTCTTCCATTTCCTGCTTTACAGTTGCAGGCTC", b"FFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF,FFF::FFFFFFFFFF,FFF,FFF:FFF,FF:FFFFFFFFFF:FFFFFF::,:FFFFFFFF:F,FFFFFF:FFFFFFFFFFFFFF:FFFFFFFF:FFFFFFFFFFF:"),
            ("A00593:751:HVWWFDSX7:2:1246:2465:26146", 147, 136_792_112, 2, b"CTCTGACATGGAGCCCCAGGTCTCGGCGGGAGCCCCACCTGAGCCCACCCACCACGTCTGTCAGGAAGTAGCCTGTGCCCGGTTCTCTTAGCCTGGGAAGCACAGAGGCCCCAGCCCTCTTCCATTTCCTGCTTTACAGTTGCAGGCTCTG", b"FFF:FF::FFFFFFFFF:FF,F:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFF,FFFFF:FF:FFF,F,FFFF:FFF::F,FFFFFFFFF:FFFFFFFF:FFFFF,:FF,,FFFFF:FFFFF:FFFFFF:FFFFFFFFFFFF"),
            ("A00529:715:HM2CNDSX7:2:1446:31096:36526", 83, 136_792_114, 2, b"CTGACATGGAGCCCCAGGTCTCGGCGGGAGCCCCACCTGAGCCCACCCACCACGTCTGTCAGGAAGTAGCCTGTGCCCGGTTCTCTTAGCCTGGGAAGCACAGAGGCCCCAGCCCTCTTCCATTTCCTGCTTTACAGTTGCAGGCTCTGTG", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:FFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:,FFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFF"),
            ("A00529:715:HM2CNDSX7:2:1452:23402:12054", 83, 136_792_115, 2, b"TGACATGGAGCCCCAGGTCTCGGCGGGAGCCCCACCTGAGCCCACCCACCACGTCTGTCAGGAAGTAGCCTGTGCCCGGTTCTCTTAGCCTGGGAAGCACAGAGGCCCCAGCCCTCTTCCATTTCCTGCTTTACAGTTGCAGGCTCTGTGG", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
            ("A00593:751:HVWWFDSX7:2:1445:26196:27289", 163, 136_792_104, 2, b"GTCCCTGACTCTGACATGGAGCCCCAGGTCTCGGCGGGAGCCCCACCTGAGCCCACCCACCACGTCTGTCAGGAAGTAGCCTGTGCCCGGTTCTCTTAGCCTGGGAAGCACAGAGGCCCCAGCCCTCTTCCATTTCCTGCTTTACAGTTGC", b"FFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFF:FFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFF,FFFFFFFF:FFFFFFFFFF:F:FF:F:FFFFF:FFF,FFF,F:FFFFFFFF,FFF:FFFFF:F,:FFFFFF,:FFFFF::FF"),
            ("A00593:751:HVWWFDSX7:2:1176:14109:3818", 99, 136_792_108, 2, b"CTGACTCTGACATGGAGCCCCAGGTCTCGGCGGGAGCCCCACCTGAGCCCACCCACCACGTCTGTCAGGAAGTAGCCTGTGCCCGGTTCTCTTAGCCTGGGAAGCACAGAGGCCCCAGCCCTCTTCCATTTCCTGCTTTACAGTTGCAGGC", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F:FFFFFF,FFFFFFFFFFFFF:FFFFF:FFFF:FFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFF:FFF"),
        ];
        for compat in [CompatProfile::only_switch(43).unwrap(), COMPAT_OFF] {
            let cfg_uv = Config {
                compat,
                ..Config::default()
            };
            let mut p_uv = CigarParser::new(&ref_c9, &reg_c9, &cfg_uv, false, 0, 0, 151);
            for &r in &uv_reads {
                p_uv.parse_cigar(&mk_rec("chr9", r)).expect("parse UV read");
            }
            let mut vd_uv = p_uv.into_variation_data_unrebalanced();
            super::adjust_mnp(&ref_c9, "chr9", 138_394_717, &reg_c9, &cfg_uv, &mut vd_uv);
            assert_eq!(
                vd_uv.non_insertion_variants.get(&136_792_245).unwrap().map["T&T"].cnt,
                7,
                "Switch 44 must preserve 100% of +5.0 Phred cis-split UV CC>TT MNV reads (5 + 2 = 7)"
            );
            assert!(
                !vd_uv
                    .non_insertion_variants
                    .get(&136_792_246)
                    .is_some_and(|m| m.map.contains_key("T")),
                "cis-split right T at 136792246 must fold completely into T&T"
            );
        }

        // --- Part A2: Verbatim HG008-N chr5:82908839 trans rescue (hap1 82908839 C&G vs hap2 82908839 T>C + trans 82908840 A>G) ---
        let ref_c5_seq = b"CAGGAGGCTGGGAGAATCGCTTGAACTCAGGAGGCAGATGTTGCAGTGAGCCGAGATTGTGCCACTGCACTCCAGCCTGGGTGACAGAGCGAGACTCCATCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTATATATATATATATATATATATATATATATATATGTGTATATATATATATATATGTATATATATATATGAGCATTTTATGCCTATTCTTTGCTTTGTGATGTTTATCAGTTATGGTACCTGGCATCTAGTTACTAAATGTAGTTTGAATGAAATTAACACACATATTTGCTAGATCCTTAGTCACTGATGAAGATTAGACT".to_vec();
        let mut ref_c5 = Reference::new();
        ref_c5.loaded_regions.push(LoadedRegion {
            chr: "chr5".to_string(),
            sequence_start: 82_908_680,
            sequence_end: 82_908_680 + (ref_c5_seq.len() as u32) - 1,
        });
        ref_c5.region_sequences.push(ref_c5_seq);
        let reg_c5 = Region {
            chr: "chr5".to_string(),
            start: Pos1(82_908_800),
            end: Pos1(82_908_900),
            gene: "HG008_C5".to_string(),
            amplicon: None,
        };
        let mk_cigar_rec = |chr: &str,
                            qn: &str,
                            flg: u16,
                            pos: u32,
                            mq: u8,
                            cig: Vec<(u32, CigarKind)>,
                            nm_v: i32,
                            sq: &[u8],
                            ql: &[u8]| {
            let rspan: u32 = cig
                .iter()
                .filter(|&&(_, k)| matches!(k, CigarKind::Match | CigarKind::Deletion))
                .map(|&(l, _)| l)
                .sum();
            SamRecord {
                name: qn.as_bytes().to_vec(),
                flags: flg,
                reference_name: Some(chr.to_string()),
                alignment_start: Some(Pos1(pos)),
                alignment_end: Some(Pos1(pos + rspan - 1)),
                mapping_quality: Some(mq),
                cigar: cig,
                mate_reference_name: Some(if flg == 2193 { "chr6" } else { chr }.to_string()),
                mate_alignment_start: Some(Pos1(if flg == 2193 {
                    123_911_475
                } else if (flg & 0x10) != 0 {
                    pos.saturating_sub(300)
                } else {
                    pos.saturating_add(300)
                })),
                sequence: sq.to_vec(),
                quality_scores: ql.to_vec(),
                nm: Some(nm_v),
                ..SamRecord::default()
            }
        };
        let run_c5 = |compat: CompatProfile| {
            let cfg = Config {
                compat,
                realign: 0,
                flag_filter: 0,
                max_mismatches: 20,
                ..Config::default()
            };
            let mut p = CigarParser::new(&ref_c5, &reg_c5, &cfg, false, 0, 0, 151);
            // 3 verbatim hap1 `82908839 C&G` reads:
            for rec in [
                mk_cigar_rec("chr5", "A00733:738:HV5TMDSX7:1:1321:7084:2080", 83, 82_908_824, 60, vec![(31, CigarKind::Match), (6, CigarKind::Deletion), (120, CigarKind::Match)], 10, b"ACATATATATATATACGTATATATATATATGTATATATATATATGTATATATATATATGAGCATTTTATGCCTATTCTTTGCTTTGTGATGTTTATCAGTTATGGTACCGGGCATCTAGTTACTAAATGTAGTTTGAATGAAATTAACACA", b"FF:FFFF:FF:FF:FFFFFFFFFFFFFFFFF:FFFFFFFF:FFFFFFFFFFFFFFF,FFFFFFF::F:FFFFFFFFF::FFFFFFFFFFFFFF:FFFFFFF:FFF:FFF,FFFF:FF:FFFFFF:F:FF:FF,F:FFFFFFF,FFFFF:FF"),
                mk_cigar_rec("chr5", "A00733:738:HV5TMDSX7:1:2321:22381:26600", 163, 82_908_833, 60, vec![(22, CigarKind::Match), (6, CigarKind::Deletion), (129, CigarKind::Match)], 8, b"TATATACGTATATATATATATGTATATATATATATGTATATATATATATGAGCATTTTATGCCTATTCTTTGCTTTGTGATGTTTATCAGTTATGGTACCTGGCATCTAGTTACTAAATGTAGTTTGAATGAAATTAACACACATATTTGC", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F,FFFFF:FFFFFFFFFFFFFFFFF:FFFFF,FFFF:FFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFF:FFFFFFFF:F,FFFFFF::FFFFF,FFFFFFFFFFF:"),
                mk_cigar_rec("chr5", "A00733:738:HV5TMDSX7:1:2628:27118:3082", 147, 82_908_835, 60, vec![(20, CigarKind::Match), (6, CigarKind::Deletion), (131, CigarKind::Match)], 8, b"TATACGTATATATATATATGTATATATATATATGTATATATATATATGAGCATTTTATGCCTATTCTTTGCTTTGTGATGTTTATCAGTTATGGTACCTGGCATCTAGTTACTAAATGTAGTTTGAATGAAATTAACACACATATTTGCTA", b"FFFFFFFFFFFFFF,FFFFFFF,FFF:FFFFF:FFFFFFFFFFF::FFFFFFF::FF:FFFFFFFFFF:FFFFFFFFFFFFF:FFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
            ] {
                p.parse_cigar(&rec).expect("parse HG008-N hap1 C&G");
            }
            // 4 verbatim hap2 `82908839 T>C` reads:
            for rec in [
                mk_cigar_rec("chr5", "A00733:738:HV5TMDSX7:1:1278:10809:11537", 99, 82_908_719, 60, vec![(60, CigarKind::Match), (8, CigarKind::Deletion), (84, CigarKind::Match), (7, CigarKind::SoftClip)], 12, b"GTTGCAGTGAGCCGAGATTGTGCCACTGCACTCCAGCCTGGGTGACAGAGCGAGACTCCATCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTATATATATATATATATATATACATATATATATATATACGTATATATATATATAATTATAT", b"F,FFFFFFFFFFFF:FF,FFFFFFFFFFFF::FFFFFFFFF:FFFFFFF:FFFFF:FFF,F:F:F:FFFFFFF:FFF:FFFFFFFFFFFFFFFFF:FFFFFFFFFFFFF::,:FF::FF:F:FFF,:F:,FFF,FFF:FFF:FF,,:FF,F"),
                mk_cigar_rec("chr5", "A00733:738:HV5TMDSX7:1:1278:10809:11538", 99, 82_908_719, 60, vec![(60, CigarKind::Match), (8, CigarKind::Deletion), (84, CigarKind::Match), (7, CigarKind::SoftClip)], 12, b"GTTGCAGTGAGCCGAGATTGTGCCACTGCACTCCAGCCTGGGTGACAGAGCGAGACTCCATCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTATATATATATATATATATATACATATATATATATATACGTATATATATATATAATTATAT", b"F,FFFFFFFFFFFF:FF,FFFFFFFFFFFF::FFFFFFFFF:FFFFFFF:FFFFF:FFF,F:F:F:FFFFFFF:FFF:FFFFFFFFFFFFFFFFF:FFFFFFFFFFFFF::,:FF::FF:F:FFF,:F:,FFF,FFF:FFF:FF,,:FF,F"),
                mk_cigar_rec("chr5", "A00733:738:HV5TMDSX7:1:1278:10809:11539", 99, 82_908_719, 60, vec![(60, CigarKind::Match), (8, CigarKind::Deletion), (84, CigarKind::Match), (7, CigarKind::SoftClip)], 12, b"GTTGCAGTGAGCCGAGATTGTGCCACTGCACTCCAGCCTGGGTGACAGAGCGAGACTCCATCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTATATATATATATATATATATACATATATATATATATACGTATATATATATATAATTATAT", b"F,FFFFFFFFFFFF:FF,FFFFFFFFFFFF::FFFFFFFFF:FFFFFFF:FFFFF:FFF,F:F:F:FFFFFFF:FFF:FFFFFFFFFFFFFFFFF:FFFFFFFFFFFFF::,:FF::FF:F:FFF,:F:,FFF,FFF:FFF:FF,,:FF,F"),
                mk_cigar_rec("chr5", "A00733:738:HV5TMDSX7:1:2114:13666:12602", 99, 82_908_747, 16, vec![(31, CigarKind::Match), (8, CigarKind::Deletion), (99, CigarKind::Match), (21, CigarKind::SoftClip)], 15, b"CACTCCAGCCTGGGTGACAGAGCGAGACTCCGTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTATATATATATATATATATATACATATATATATATATACGTATATATATATATAAATATATATATATACGTATATATATATATGTATAT", b"F:FFFFFFFFFFFFFFFFFFFFFF,F,:FF:,F:,,,:::FFF:FFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFF:FFF,:FFFFFFFFFFFFFF,FFFFFFFFFFFFF,:FFFFFFFFFFFFF,F,FFF"),
            ] {
                p.parse_cigar(&rec).expect("parse HG008-N hap2 T>C");
            }
            // 2 verbatim trans `82908840 A>G` reads (`82908839='T'` Q37 REF, `82908840='G'` Q37 ALT):
            for idx in 0..2 {
                p.parse_cigar(&mk_cigar_rec(
                    "chr5",
                    &format!("A00733:738:HV5TMDSX7:1:2664:2311:1874{idx}"),
                    2193,
                    82_908_820,
                    0,
                    vec![
                        (50, CigarKind::HardClip),
                        (68, CigarKind::Match),
                        (33, CigarKind::HardClip),
                    ],
                    2,
                    b"ATATATATTTATATATATATGTATATATATATATGTGTATATATATATATATATGTATATATATATAT",
                    b"FF:F:F,F::,FF:FF,FFFFFFFFF,F,F,FFFFFFFF,:FFFFF:FFFFFFFFFFF:FFFFFF:FF",
                ))
                .expect("parse HG008-N trans 82908840 G");
            }
            let mut vd = p.into_variation_data_unrebalanced();
            let pre_g840 = vd.non_insertion_variants.get(&82_908_840).map(|m| {
                m.map
                    .iter()
                    .map(|(k, v)| (k.to_string(), v.cnt))
                    .collect::<Vec<_>>()
            });
            let pre_m839 = vd.non_insertion_variants.get(&82_908_839).map(|m| {
                m.map
                    .iter()
                    .map(|(k, v)| (k.to_string(), v.cnt))
                    .collect::<Vec<_>>()
            });
            super::adjust_mnp(&ref_c5, "chr5", 181_538_259, &reg_c5, &cfg, &mut vd);
            (vd, pre_m839, pre_g840)
        };
        let compat_hclip_no44 = CompatProfile {
            cigar_strip_outer_hard_clips: true,
            ..COMPAT_VARDICTJAVA_1_8_3
        };
        let compat_hclip_sw44 = CompatProfile {
            cigar_strip_outer_hard_clips: true,
            mnp_cis_haplotype_phasing: true,
            ..COMPAT_VARDICTJAVA_1_8_3
        };
        let (vd_c5_no44, _, _) = run_c5(compat_hclip_no44);
        let m839_no44 = &vd_c5_no44
            .non_insertion_variants
            .get(&82_908_839)
            .unwrap()
            .map;
        assert!(
            m839_no44["C&G"].cnt == 5 && m839_no44["C&G"].cnt > m839_no44["C"].cnt,
            "without Switch 44, C&G falsely folds trans 82908840 G reads (3 -> 5 > 4), overtaking hap2 chr5:82908839 T>C"
        );
        for compat in [compat_hclip_sw44, COMPAT_OFF] {
            let (vd_c5, _, _) = run_c5(compat);
            let m839 = &vd_c5.non_insertion_variants.get(&82_908_839).unwrap().map;
            assert!(
                m839["C"].cnt > m839["C&G"].cnt && m839["C"].cnt == 4 && m839["C&G"].cnt == 3,
                "Switch 44 rescues HG008 hap2 chr5:82908839 T>C (cnt={} > C&G cnt={}) by refusing trans 82908840 G fold",
                m839["C"].cnt,
                m839["C&G"].cnt
            );
            assert_eq!(
                vd_c5.non_insertion_variants.get(&82_908_840).unwrap().map["G"].cnt,
                2,
                "Switch 44 retains trans 82908840 A>G reads on right"
            );
        }

        // --- Part B: Verbatim COLO829 UV dimer (`Colo829.chr20.INVSV.bam` chr20:47132214 GG>AA / reverse-strand CC>TT) ---
        let ref_colo_uv_seq = b"CAAAATTGCTCCTCCCTGGGTCTGCAGCTCCACGACCTTCACACCAGAACAAGACCTCTCCTCCCTGGGTCGCCAGCTTCCGGACCCTCCAATTACAACAACATTGCTCCTCCCTGGTTCGGCAGCTCCACGACCCTCAAACTAGAACAAGACCTCTCCTCCCTGGGTCTCCAGCTTCCAGACCCTCGAATTACAACAAAATTGCTCCTCCATGGGTCTGCAGCTCCACGACCCTCAAACTAGAACAAGACCTCTCCTCCCTGGGTCGCCAGCTTCCTGACCCTCGAACTGCAACAAAATTGCTCCTCCCTGGTCGGCAGCTCCACGAGCC".to_vec();
        let mut ref_colo_uv = Reference::new();
        ref_colo_uv.loaded_regions.push(LoadedRegion {
            chr: "chr20".to_string(),
            sequence_start: 47_132_050,
            sequence_end: 47_132_050 + (ref_colo_uv_seq.len() as u32) - 1,
        });
        ref_colo_uv.region_sequences.push(ref_colo_uv_seq);
        let reg_colo_uv = Region {
            chr: "chr20".to_string(),
            start: Pos1(47_132_060),
            end: Pos1(47_132_360),
            gene: "COLO829_UV".to_string(),
            amplicon: None,
        };
        for compat in [CompatProfile::only_switch(43).unwrap(), COMPAT_OFF] {
            let cfg_colo = Config {
                compat,
                max_mismatches: 20,
                ..Config::default()
            };
            let mut p_colo =
                CigarParser::new(&ref_colo_uv, &reg_colo_uv, &cfg_colo, false, 0, 0, 150);
            for rec in [
                mk_cigar_rec("chr20", "K00172:44:H5LWLBBXX:1:2224:10490:20410", 99, 47_132_188, 49, vec![(149, CigarKind::Match)], 15, b"AATCTAGAACAAGACCTCTCCTCCCTAAGTCTCCAGCTTCCAGATCCTCGAATTGCAACAACCTTGCTCCTGCCTGGGTCTTCAGCTCCACAAAAATCAATCTAGAACAAGACCTCTCCTCCCTGGGTCGCCAGCTTCCTGACCCTCGA", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJFJJJJJFJFJJJJJJFAJJJJJJJJJJJJJJJFJFFFFFFJJJJJFJ7FJJJFJJJJFAJJAAJJAFJF"),
                mk_cigar_rec("chr20", "K00172:44:H5LWLBBXX:2:1223:14539:47190", 163, 47_132_189, 31, vec![(150, CigarKind::Match)], 14, b"AACTAGAACAAGACGTCCCCTCCCTAAGTCTCCAGCTTCCGGATCCTCGAATTGCAACAACGTTGCTCCTGCCTGGGTCTGCAGCTCCACGAACATCAAACTAGAACAAGACCTCTCCTCCCTGGGTCGCCAGCTTCCTGACCCTCGCAC", b"AAFFFJFFJFFJJJFAJ-AF-F<FJFFFJJFJJJFFJAFJFAFJFJ<FAJJF-FJJJJF-A7JJ7FJJFJAFJ7<<A-F-AA<FJ<FF7FF--AF-F<AAF--<<AJF-F-<F7F-AAJJJJ)A))7A-<<)<<A7FFA77FJJ)A7-))"),
                mk_cigar_rec("chr20", "K00172:44:H5LWLBBXX:8:1116:16559:28920", 163, 47_132_191, 33, vec![(149, CigarKind::Match)], 14, b"CTAGAACAAGACCTCTCCTCCCTAAGTCTCCAGCTTCCAGATCCTCGAATTGCAACAACCTTGCTCCTGCCTGGGTCTTCAGCTCCACAAAAATCAATCTAGAACAAGACCTCTCCTCCCTGGGTCGCCAGCTTCCTGACCCTCGAACT", b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJ<FJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ)AJFAJJJJJJJJ7FFJJJJ"),
                mk_cigar_rec("chr20", "K00172:44:H5LWLBBXX:2:1108:3001:16225", 163, 47_132_205, 52, vec![(150, CigarKind::Match)], 16, b"CTCCTCCCTAAGTCTCCAGCTTCCAGATCCTCGAATTGCAACAACCTTGCTTCTGCCTGGGTCTTCAGCTCCACAAAAATCAATCTAGAACAAGACCTCTCCTCCCTGGGTCGCCAGCTTCCTGACCCTCGAACTACAACAAAATTGCTC", b"AAAFFJJJJJJJJJJJJJAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJAFJAJFJJJJJFAJJJJJJJJJJFJFJ-<FJJFFJJJFFAJJAF7AFAF<FFFJJJJJFFFAF7-AFJFJFJ-AF<F-FFJFFJ---<7<"),
                mk_cigar_rec("chr20", "K00172:44:H5LWLBBXX:2:2216:24606:3618", 83, 47_132_191, 25, vec![(7, CigarKind::SoftClip), (112, CigarKind::Match), (3, CigarKind::Deletion), (31, CigarKind::Match)], 15, b"AATCAATCTAGAACAAGACCTCTCCTCCCTAAGTCTCCAGCTTCCAGATCCTCGAATTGCAACAAAATTGCTCCTCCCTGGGTCGGCAGCTCCACGACCCTCAAACGCCAACAAGACCTCTCCCTGCATCGCCAGCTTTCTGACCCTCGA", b"-FFJ<--JJJFFAFF<A7<F<JJFJFJJJFF7<FJFJFF<F<AFFA7JFJFJFJJJJJFAFFAF--JJAJFJFFJJFAAJAFJJJJJJJJJJJJJJJJJFAFJF-F-JJJJFFJJFJF7JJJJJJJJJFJJJJJJJFJJJJJFJFFFFAA"),
                // +5.0 Phred cis-split read (`q=(22, 27)` at 47132214..47132215 -> emits right `47132215 A` with `up_seq[0]=b'A'`):
                mk_cigar_rec("chr20", "K00172:44:H5LWLBBXX:8:1108:8308:29114", 163, 47_132_171, 17, vec![(4, CigarKind::SoftClip), (146, CigarKind::Match)], 16, b"GTCTGCAGCTCCACGACCCTGAAACTAGAACAAGACGTCTCCTCCCTAAGTCTCCAGCTTCCGGATCCTCAAATTGCAACAACCTTGCTCCTGCCTGGGTCCGCAGCTCCACAACCCTCAAGCTAGAACAAGACCTCTCCTCCCTGGGCC", b"AAFFFJJJJJJJJJJJJJJJ<JJJJJJJJJJJJJJJFJJJJJFJJJJ7<FJJ-JJJJJJJJJJJJ-FJJJ7JJJJ-AJJJJJJ-FJJJJJJJJJJFJJJJJ))AFJJJJJJJJJ7-)AFJJ-<FJ-FFJJAJJJJF--))-))))7)<-)"),
            ] {
                p_colo.parse_cigar(&rec).expect("parse COLO829 UV read");
            }
            let mut vd_colo = p_colo.into_variation_data_unrebalanced();
            assert_eq!(
                vd_colo.non_insertion_variants.get(&47_132_215).unwrap().map["A"].cnt,
                2,
                "pre-adjust_mnp COLO829 cis-split reads start on right 47132215 A"
            );
            super::adjust_mnp(
                &ref_colo_uv,
                "chr20",
                63_025_520,
                &reg_colo_uv,
                &cfg_colo,
                &mut vd_colo,
            );
            assert_eq!(
                vd_colo.non_insertion_variants.get(&47_132_214).unwrap().map["A&A"].cnt,
                6,
                "Switch 44 must preserve 100% of COLO829 UV dimer reads including cis-split right A (5 + 1 = 6)"
            );
            assert!(
                !vd_colo
                    .non_insertion_variants
                    .get(&47_132_215)
                    .is_some_and(|m| m.map.contains_key("A")),
                "COLO829 cis-split right A must fold completely into 47132214 A&A"
            );
        }

        // --- Part D: Chained 5-bp cis-MNV context preservation across LEFT CHECK & RIGHT CHECK (HG008-T chr8:133540930 TAGAC->GACAT) ---
        let ref_chain_seq = b"CATATATATATATAGACATATATATAGAGAGACATATATATATAGACATATATATAGAGAGACATATATATAGAGACATATATATAGAGACATATATATAGAGACATATATATAGACATATATATAGACATATATATAGACATATATATATAGACATATATAGACATATATATAGACATATATATAGACATATATATGCAGACATATATATAGACATATATATATAGACATATATATGCAGACATATATATAGACATATATAGACATATATATAGACATATATATATAGACATATATATAGACATATATATATAAACATAT".to_vec();
        let mut ref_chain = Reference::new();
        ref_chain.loaded_regions.push(LoadedRegion {
            chr: "chr8".to_string(),
            sequence_start: 133_540_780,
            sequence_end: 133_540_780 + (ref_chain_seq.len() as u32) - 1,
        });
        ref_chain.region_sequences.push(ref_chain_seq);
        let reg_chain = Region {
            chr: "chr8".to_string(),
            start: Pos1(133_540_880),
            end: Pos1(133_541_060),
            gene: "HG008_CHAIN5".to_string(),
            amplicon: None,
        };
        let cfg_chain = Config {
            compat: COMPAT_OFF,
            base_qual: 24.0,
            max_mismatches: 12,
            ..Config::default()
        };
        let mut p_chain = CigarParser::new(&ref_chain, &reg_chain, &cfg_chain, false, 0, 0, 151);
        // 5 verbatim full `133540930 G&ACAT` reads (`q=[37,37,37,37,37]`):
        for r in [
            ("A00593:751:HVWWFDSX7:2:2157:26784:32878", 83u16, 133_540_919u32, 3i32, &b"ACATATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATGCAGACATATATATAGACATATATATATAGACATATATATGCAGACATATATATAGACATATATAGACATATATATAGACATATATATATAGA"[..], &b"FFF:FF:,FFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFF:FFFFFFF:F::F:FFFFFF:FFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,FFFFFF,:,FFFFFFF,FFFFFFFFFF,FFFFF,FFF,FF,FFFFFFFF:"[..]),
            ("A00593:751:HVWWFDSX7:2:2157:26784:32879", 83, 133_540_919, 3, b"ACATATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATGCAGACATATATATAGACATATATATATAGACATATATATGCAGACATATATATAGACATATATAGACATATATATAGACATATATATATAGA", b"FFF:FF:,FFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFF:FFFFFFF:F::F:FFFFFF:FFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,FFFFFF,:,FFFFFFF,FFFFFFFFFF,FFFFF,FFF,FF,FFFFFFFF:"),
            ("A00433:815:HM22JDSX7:2:1542:8648:7451", 99, 133_540_920, 3, b"CATATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATGCAGACATATATATAGACATATATATATAGACATATATATGCAGACATATATATAGACATATATAGACATATATATAGACATATATATATAGAC", b"FFFFFFF:FFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFF:FF,FFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFF:FFFFFFFFFFFFFF:FFFFF,FFF,FFFFFFFFFFFF:FFFFFFFFFFFFFFF"),
            ("A00593:751:HVWWFDSX7:2:1241:1787:26663", 99, 133_540_920, 3, b"CATATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATGCAGACATATATATAGACATATATATATAGACATATATATGCAGACATATATATAGACATATATAGACATATATATAGACATATATATATAGAC", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFF:F:::FFFFFFFFFFF:FFFFFFFFFFFFFF:FFFF"),
            ("A00593:751:HVWWFDSX7:2:2640:19768:36292", 163, 133_540_886, 6, b"TATATATAGACATATATATATAGACATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATGCAGACATATATATAGACATATATATATAGACATATATATGCAGACATATATATAGACAT", b"F,F,FFF:FFFFFFFF,FFF:FFFFFF,FFFFFFFFFFF,F:F:FFFFFFFFF::F:,FF,FFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:,FFF:FFF:FFFFFF:FFF"),
        ] {
            p_chain.parse_cigar(&mk_rec("chr8", r)).expect("parse full G&ACAT");
        }
        // 6 verbatim intermediate `(133540932, "C&AT")` cis reads (`1178:23619:32409` `q=[11,37,25,37,37]` -> `930` `q=11<24` skipped, `932` `q=25>=24` + `934` `q=37>=24` -> `"C&AT"` with `up_seq[0..2]=[b'A',b'G']`):
        for idx in 0..6 {
            p_chain.parse_cigar(&mk_rec(
                "chr8",
                (
                    &format!("A00593:751:HVWWFDSX7:2:1178:23619:3240{idx}"),
                    99,
                    133_540_911,
                    3,
                    b"ATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATGCAGACATATATATAGACATATATATATAGACATATATATGCAGACATATATATAGACATATATAGACATATATATAGACATATA",
                    b",FF,FF:FFFFFFFFF:FF,F:FFFFFFFFF,FFF,FFF,FFFFFFFF:FF:FFF,FFFFFFFFFFFFFFFFFFFFF:F:FFFFFF:F:FFFFFF,FFFFFFFFF:FF:F:FFFF,::FFFFFFFF,FF:FFFFFFFFFFF,FFFFFFFFF",
                ),
            )).expect("parse intermediate C&AT");
        }
        let mut vd_chain = p_chain.into_variation_data_unrebalanced();
        // Parse 1 verbatim tail `(133540934, "T")` cis read (`1248:2672:17049` `q=[25,37,11,37,37]` at `base_qual=26.0` -> `"T"` with `up_seq[0..4]=[b'A',b'C',b'A',b'G']`):
        {
            let cfg_tail = Config {
                base_qual: 26.0,
                ..cfg_chain.clone()
            };
            let mut p_tail = CigarParser::new(&ref_chain, &reg_chain, &cfg_tail, false, 0, 0, 151);
            p_tail.parse_cigar(&mk_rec(
                "chr8",
                (
                    "A00433:815:HM22JDSX7:2:1248:2672:17049",
                    147,
                    133_540_885,
                    6,
                    b"ATATATATAGACATATATATATAGACATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATAGACATATATATGCAGACATATATATAGACATATATATATAGACATATATATGCAGACATATATATAGACA",
                    b"FF:FFFFFF,FFFFFFFF:FFFFFFFFFFFFFF:,,FFFFFF:F::F,FFF:FFF,:F::FFFFFFFFFFFFF,FFFFFFFFF:FFFF:,FFFFFF,:FFF:F,FFF:FFF:FFF:FFFF:FF,FFF:FFFFFF::,F:FFFFF,FFFFFF",
                ),
            )).expect("parse tail T");
            let vd_tail = p_tail.into_variation_data_unrebalanced();
            let tail_t = vd_tail
                .non_insertion_variants
                .get(&133_540_934)
                .unwrap()
                .map["T"]
                .clone();
            vd_chain
                .non_insertion_variants
                .get_or_put_with(133_540_934, VariationMap::new)
                .map
                .insert("T".to_string(), tail_t);
            for (ck, c) in &vd_tail.mnp_obs[&133_540_934]["T"] {
                *vd_chain
                    .mnp_obs
                    .entry(133_540_934)
                    .or_default()
                    .entry("T".to_string())
                    .or_default()
                    .entry(*ck)
                    .or_default() += *c;
            }
            let ck_932 = *vd_chain.mnp_obs[&133_540_932]["C&AT"]
                .keys()
                .next()
                .unwrap();
            let mut left_c = Variation::new();
            left_c.cnt = 1;
            left_c.hicnt = 1;
            left_c.fwd = 1;
            left_c.pmean = 1.0;
            left_c.qmean = 37.0;
            vd_chain
                .non_insertion_variants
                .get_mut(&133_540_932)
                .unwrap()
                .map
                .insert("C".to_string(), left_c);
            vd_chain
                .mnp_obs
                .get_mut(&133_540_932)
                .unwrap()
                .entry("C".to_string())
                .or_default()
                .insert(ck_932, 1);

            let mut left_g = Variation::new();
            left_g.cnt = 4;
            left_g.hicnt = 4;
            left_g.fwd = 4;
            left_g.pmean = 4.0;
            left_g.qmean = 148.0;
            vd_chain
                .non_insertion_variants
                .get_mut(&133_540_930)
                .unwrap()
                .map
                .insert("G".to_string(), left_g);
        }
        super::adjust_mnp(
            &ref_chain,
            "chr8",
            145_138_636,
            &reg_chain,
            &cfg_chain,
            &mut vd_chain,
        );
        assert_eq!(
            vd_chain
                .non_insertion_variants
                .get(&133_540_930)
                .unwrap()
                .map["G&ACAT"]
                .cnt,
            17,
            "chained cis-MNV must preserve MnpContextKey across LEFT CHECK (+1) and shift upstream by k across RIGHT CHECK (+1) so all 8 intermediate C&AT cis reads fold into G&ACAT (9 + 8 = 17)"
        );
        assert!(
            !vd_chain
                .non_insertion_variants
                .get(&133_540_932)
                .is_some_and(|m| m.map.contains_key("C&AT")),
            "intermediate C&AT cis reads must not be stranded as a false trans variant"
        );

        // Also verify `rem_part.cnt == 0` removes `right` from `right_vars.map` instead of
        // leaving a zero-count Variation entry when `keep_cnt > 0` and `tref.cnt <= fold_cnt`:
        let vd_rem0_in = {
            let cfg = Config {
                compat: COMPAT_OFF,
                ..Config::default()
            };
            let mut p = CigarParser::new(&ref_c8, &reg_c8, &cfg, false, 0, 0, 151);
            for &r in &c8_cis_hq {
                p.parse_cigar(&mk_rec("chr8", r)).unwrap();
            }
            p.parse_cigar(&mk_rec("chr8", c8_cis_split)).unwrap();
            p.parse_cigar(&mk_rec("chr8", c8_pure_trans[0])).unwrap();
            let mut vd = p.into_variation_data_unrebalanced();
            // Simulate an upstream downdate having reduced `tref.cnt` to `1` (`== fold_cnt`) while
            // `mnp_obs` still tracks 1 cis + 1 trans bucket (`keep_cnt = 1, fold_cnt = 1 -> rem_part.cnt = 0`):
            vd.non_insertion_variants
                .get_mut(&75_015_696)
                .unwrap()
                .map
                .get_mut("C")
                .unwrap()
                .cnt = 1;
            super::adjust_mnp(&ref_c8, "chr8", 145_138_636, &reg_c8, &cfg, &mut vd);
            vd
        };
        assert!(
            !vd_rem0_in
                .non_insertion_variants
                .get(&75_015_696)
                .is_some_and(|m| m.map.contains_key("C")),
            "rem_part.cnt == 0 must shift_remove right allele instead of leaving cnt == 0 entry"
        );
    }

    /// Real-data provenance:
    /// 1. `Colo829.chr20.DUPDiscSV.bam` (`hg19` `chr20:47131600-47132100`, `chr20:47131663 <DUP>`
    ///    with `sc5` at `47131664`, `pairs > 0`, and `sc3` empty),
    /// 2. `NIST GIAB HG008-T` (`GRCh38_GIABv3`):
    ///    - `chr3:101680550-101680950` (`66 bp` ITD at `chr3:101680713` with `sc5` at `101680714`
    ///      and `sc3` at `101680785`, `pairs == 0`),
    ///    - `chr18:78280850-78281150` (`3'` `bi == 0` tandem duplication with `sc3` at `78281043`,
    ///      `orig_bi = 78280912`, non-templated junction `extra = "GC"`, `shift5 = 1`, and opposing
    ///      `sc5` at `78280912`),
    /// 3. `NIST GIAB HG002` (`GRCh38_GIABv3`):
    ///    - `chr20:24415600-24416060` (`chr20:24415810` `24 bp` bilateral-clip TP),
    ///    - `chr20:11877400-11877660` & `chr20:21261900-21262120` (`chr20:11877503` & `chr20:21261984`
    ///      unilateral `bi==0` FPs with `pairs == 0` and opposing `sc5` empty),
    ///    - `chr20:23748750-23749100` (`chr20:23748917` low-Q-stranded `+AC` vs dominant `+AC&A`,
    ///      plus `realigndel` `\^\d+` stripping before `&` and `find_mm5` `n2 > 2` scan).
    #[test]
    fn wave8_switch45_complex_indel_caret_strip_find_mm5_n2_lowq_amp_ins_fold_and_lgins_bi0_concordance(
    ) {
        use crate::bam::SamRecord;
        use crate::cigar::parse::CigarParser;
        use crate::config::{CompatProfile, Config, COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};
        use crate::regions::Region;
        use crate::types::Pos1;
        use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

        let mk_ref = |chr: &str, start: u32, seq: &[u8]| -> Reference {
            let mut r = Reference::new();
            r.loaded_regions.push(LoadedRegion {
                chr: chr.to_string(),
                sequence_start: start,
                sequence_end: start + (seq.len() as u32) - 1,
            });
            r.region_sequences.push(seq.to_vec());
            for klen in [12usize, 17usize] {
                let mut kmers: rustc_hash::FxHashMap<&[u8], Vec<u32>> =
                    rustc_hash::FxHashMap::default();
                for (idx, win) in seq.windows(klen).enumerate() {
                    kmers.entry(win).or_default().push(start + (idx as u32));
                }
                for (k, pos_vec) in kmers {
                    r.seed.insert_for_test(k, pos_vec);
                }
            }
            r
        };

        // --- 1. Colo829_DUPDiscSV (`pairs > 0, sc3 = empty`): preserved under Switch 45 ---
        let dup_ref_seq = b"AAATTAAAACAAGATCTCTCCTCCCTGGGTCACCAGCTTCGTGACCCTCGAACTAAAACAACAATGCTCCTGCCTGGGTCTGCAGCTCCACGACCCTGAAACTAGAACAAGACCTCTCCTCCCTGGGTCACCAGCTTCCTGACCCTCGAACTACAACAAAATTGCTCCTCCCTGATCAGCAGCTCCACCAGCCTCAAACTCGAACAAGACTTCTCCTCCCCAGGTTGCCAGCTACCAGACCCTCGAATTACAACAACATTGCTCCTCCCTGGGTCTGCAGCTCCACGACCCTCAGACCAGAAGAAGACCTCTCCTCCCCTGGGTCGCCAGCTTCCTGACCCTCGAATTACAACCAAACTGCTCCTCCCTGGGTCGGCAGCTCCACGACCCTCAAACTCCAACAACACTTCTCTTCCCTGGGTTGCCAGCTACCGGACCCTTGAATTACAACAAAATTGCTCCTCCCTGGGTCTGCAGCTCCACGACCTTCACACCAGAACA";
        let mut ref_dup = mk_ref("chr20", 47_131_600, dup_ref_seq);
        let reg_dup = Region {
            chr: "chr20".to_string(),
            start: Pos1(47_131_610),
            end: Pos1(47_132_050),
            gene: "DUPDiscSV".to_string(),
            amplicon: None,
        };
        let cfg_sw45 = Config {
            compat: CompatProfile::only_switch(44).unwrap(),
            ..Config::default()
        };
        let mut p_dup = CigarParser::new(&ref_dup, &reg_dup, &cfg_sw45, false, 0, 0, 150);
        for (qn, flg, cig, mpos, tlen, nm_v, sq, ql) in [
            ("K00172:44:H5LWLBBXX:2:1104:12195:24700", 99u16, vec![(24, CigarKind::SoftClip), (125, CigarKind::Match)], 47_131_714u32, 200i32, 5i32, b"CAGACCCTCGAATGACAACCAAATTGCTCCTCCCTGGGTCTGCAGCTCCACCACCCTCAAACTAAAACAAGACCTCTCCTCCCTGGGTCACCAGCTTCCTGACCCTCGAACTACAACAAAATTGCTCCTCCCTGATCAGCAGCTCCAAC".as_slice(), b"AAFFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJFJ<JJJJFJJJJA<JJ-A<FJJJAJJJJJFF<<F7AJFAFFJJFJAJFJJJ7<A<JAFJFFAFJ7AJFFFJAFJJJJJJJJ<FJAFJAJFJJJJJFFAJJJJJJF".as_slice()),
            ("K00172:44:H5LWLBBXX:2:1204:5812:22678", 99, vec![(26, CigarKind::SoftClip), (123, CigarKind::Match)], 47_131_817, 301, 6, b"TCCAGACCCTCGAATTACAACCAAATTGCTCCTCCCTGGGTCTGCAGCTCCACCACCCTCAAACTAAAACAAGACCTCTCCTCCCCGGGTCACCAGCTTCCTGACCCTCGAACTACAACAAAATTGCTCCTCCCTGATCAGCAGCCCCA", b"AAFFFJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJ<FJJJJJFJJJJJJJJFJJJAJJJJ-FJJFFJJJJJJ-77FJFFJJF-F-FJJFFJJ<F-A-A<FAJF7FFAA7<-A<A-AF)AJJ)7)<<F<A7<F-A-<"),
            ("K00172:44:H5LWLBBXX:8:1225:15757:33229", 81, vec![(19, CigarKind::SoftClip), (131, CigarKind::Match)], 47_131_834, 39, 7, b"CCTCGAATTACAACCAAATTGCTCCTCCCTGGGTCTGCAGCTCCAACACCCTCAAACTAAAACAGGACCTCTCCTCCCGGGGTCACCAGCTTCCTGACCCTCGAACTACAACAAAATTGCTCCTCCCTGATCAGCAGCTCCACCAGCCTC", b"JJJFJJJJJJJFFJJJAJJJJAFJJFJJJJJFJJFFJJJJJJJJFAJFJJJJJJJJJJJAFFJJJJJJJJJJJFFJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
            ("K00172:44:H5LWLBBXX:2:2212:28219:6888", 81, vec![(149, CigarKind::Match)], 47_131_850, 262, 6, b"GCTCCTCCCTGGCTCTGCAGCTCCACCACCCTCAAACTAAAACAAGACCTCTCCTCCCTGGGTCACCAGCTTCCTGACCCTCGAACTACAACAAAATTGCTCCTCCCTGATCAGCAGCTCCACCAGCCTCAAACTCGAACAAGAGTTCT", b"FFFJJFJAJA)AA<JJJAFJJJJJJJJJJJFFJJFFJJJJF7JJFAAAJJJJJJJJJJJJAJJFJFJJJJJJJJJJJJFFJF-AAJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJFFFAA"),
        ] {
            let st = if qn.ends_with("6888") { 47_131_665 } else { 47_131_664 };
            let rspan: u32 = cig.iter().filter(|&&(_, k)| k == CigarKind::Match).map(|&(l, _)| l).sum();
            p_dup.parse_cigar(&SamRecord {
                name: qn.as_bytes().to_vec(),
                flags: flg,
                reference_name: Some("chr20".to_string()),
                alignment_start: Some(Pos1(st)),
                alignment_end: Some(Pos1(st + rspan - 1)),
                mapping_quality: Some(60),
                cigar: cig,
                sequence: sq.to_vec(),
                quality_scores: ql.to_vec(),
                mate_reference_name: Some("chr20".to_string()),
                mate_alignment_start: Some(Pos1(mpos)),
                template_length: tlen,
                nm: Some(nm_v),
                ..SamRecord::default()
            }).expect("parse DUPDiscSV read");
        }
        let mut vd_dup = p_dup.into_variation_data_unrebalanced();
        assert_eq!(
            super::btree_range_inclusive(&vd_dup.soft_clips_3_end, 47_131_900, 47_132_050).count(),
            0,
            "partner breakpoint window around 47131956 has zero 3' soft-clips"
        );
        let empty_bams: [String; 0] = [];
        let mut vd_dup_unanchored = vd_dup.clone();
        vd_dup_unanchored.sv_structures.svfdup.clear();
        vd_dup_unanchored.sv_structures.svrdup.clear();
        super::realignlgins(
            Some(&empty_bams),
            &mut ref_dup,
            "chr20",
            63_025_520,
            &reg_dup,
            &cfg_sw45,
            &mut vd_dup_unanchored.non_insertion_variants,
            &mut vd_dup_unanchored.insertion_variants,
            &mut vd_dup_unanchored.ref_coverage,
            &mut vd_dup_unanchored.soft_clips_5_end,
            &mut vd_dup_unanchored.soft_clips_3_end,
            150,
            &mut vd_dup_unanchored.sv_structures.svfdup,
            &mut vd_dup_unanchored.sv_structures.svrdup,
            &mut vd_dup_unanchored.splice,
        );
        assert!(
            !vd_dup_unanchored.insertion_variants.contains_key(&47_131_663),
            "un-anchored <DUP> without discordant pairs or opposing soft-clips must be rejected when BAM context is present"
        );
        super::realignlgins(
            Some(&empty_bams),
            &mut ref_dup,
            "chr20",
            63_025_520,
            &reg_dup,
            &cfg_sw45,
            &mut vd_dup.non_insertion_variants,
            &mut vd_dup.insertion_variants,
            &mut vd_dup.ref_coverage,
            &mut vd_dup.soft_clips_5_end,
            &mut vd_dup.soft_clips_3_end,
            150,
            &mut vd_dup.sv_structures.svfdup,
            &mut vd_dup.sv_structures.svrdup,
            &mut vd_dup.splice,
        );
        assert!(
            vd_dup.insertion_variants.contains_key(&47_131_663),
            "Colo829_DUPDiscSV chr20:47131663 with discordant DUP pairs > 0 and sc3=0 MUST be preserved"
        );

        // --- 2. HG008 chr3:101680713 66 bp ITD (`pairs == 0`, opposing clip at +6 / shift5=6): preserved ---
        let itd_ref_seq = b"GTGCAGTGGCACGATTTCAGCTCACTGCAGCCTTGACCTCCCTGGCTCAAGCGATCCTTCCACCTTCCACACTCCCAGCTTCCCAGCTGGGACTATATACACTCTCCACCATGCCTGGCTCACTTTTGAATGTTTTTGTAGAGATGGGGTTTCGCCATGTCACTCAGGCTGGTCTTGAACTCCTGAGCTCAAGTGATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGCGTGAGCCACTGCACCAGCAACATCCTAATACTTACAGCAATGTAACCAAAAAGTTAAGGCAATTAAGTTTTTCTAATGTGCCCTATACACCCCAGCCAAGCCAAGATAGCATCTGACCTTACCCATCTTACATTATTTTGCTTAACCTCTCTCCAACAAAGAAGTT";
        let mut ref_itd = mk_ref("chr3", 101_680_550, itd_ref_seq);
        let reg_itd = Region {
            chr: "chr3".to_string(),
            start: Pos1(101_680_600),
            end: Pos1(101_680_900),
            gene: "HG008_ITD".to_string(),
            amplicon: None,
        };
        let mut p_itd = CigarParser::new(&ref_itd, &reg_itd, &cfg_sw45, false, 0, 0, 151);
        for (qn, flg, st, cig, sq, ql) in [
            ("A00900:594:HJVHNDSX7:1:1451:5222:29136", 163u16, 101_680_714u32, vec![(36, CigarKind::SoftClip), (115, CigarKind::Match)], b"GATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGCTGGTCTTGAACTCCTGAGCTCAAGTGATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGCGTGAGCCACTGCACCAGCAACATCCTAATACTTACAGCAATGTA".as_slice(), b"FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF".as_slice()),
            ("A00433:815:HM22JDSX7:2:2268:15067:25363", 163, 101_680_714, vec![(36, CigarKind::SoftClip), (115, CigarKind::Match)], b"GATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGCTGGTCTTGAACTCCTGAGCTCAAGTGATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGCGTGAGCCACTGCACCAGCAACATCCTAATACTTACAGCAATGTA", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFF:FFFFFF::FFFFFFFFF:FFFFF:,FFF,"),
            ("A00593:751:HVWWFDSX7:2:1565:17345:31187", 83, 101_680_700, vec![(85, CigarKind::Match), (66, CigarKind::SoftClip)], b"TTCGCCATGTCACTCAGGCTGGTCTTGAACTCCTGAGCTCAAGTGATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGCTGGTCTTGAACTCCTGAGCTCAAGTGATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGC", b"FFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFF:FFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
            ("A00433:815:HM22JDSX7:2:2550:22092:25692", 163, 101_680_701, vec![(84, CigarKind::Match), (67, CigarKind::SoftClip)], b"TCGCCATGTCACTCAGGCTGGTCTTGAACTCCTGAGCTCAAGTGATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGCTGGTCTTGAACTCCTGAGCTCAAGTGATCACCTGGCTTTGGTCTTACAAATGCTGGGATTACAGGCG", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,FFFF"),
        ] {
            let rspan: u32 = cig.iter().filter(|&&(_, k)| k == CigarKind::Match).map(|&(l, _)| l).sum();
            p_itd.parse_cigar(&SamRecord {
                name: qn.as_bytes().to_vec(),
                flags: flg,
                reference_name: Some("chr3".to_string()),
                alignment_start: Some(Pos1(st)),
                alignment_end: Some(Pos1(st + rspan - 1)),
                mapping_quality: Some(60),
                cigar: cig,
                sequence: sq.to_vec(),
                quality_scores: ql.to_vec(),
                nm: Some(0),
                ..SamRecord::default()
            }).expect("parse HG008 ITD read");
        }
        let mut vd_itd = p_itd.into_variation_data_unrebalanced();
        super::realignlgins(
            None,
            &mut ref_itd,
            "chr3",
            198_295_559,
            &reg_itd,
            &cfg_sw45,
            &mut vd_itd.non_insertion_variants,
            &mut vd_itd.insertion_variants,
            &mut vd_itd.ref_coverage,
            &mut vd_itd.soft_clips_5_end,
            &mut vd_itd.soft_clips_3_end,
            151,
            &mut vd_itd.sv_structures.svfdup,
            &mut vd_itd.sv_structures.svrdup,
            &mut vd_itd.splice,
        );
        let itd_var = vd_itd
            .insertion_variants
            .get(&101_680_713)
            .and_then(|m| m.map.iter().next().map(|(_, v)| v))
            .expect("HG008 66 bp ITD at chr3:101680713 must be preserved");
        assert!(
            itd_var.cnt >= 4,
            "HG008 66 bp ITD (bi=101680779 vs sc3=101680785 and shift5=6) must preserve full split-read support, got {}",
            itd_var.cnt
        );

        // --- 3. Falsification: HG002 unilateral `bi==0` FPs (`chr20:11877503` & `chr20:21261984`) rejected under Switch 45 ---
        let fp1_ref_seq = b"TAAGTGAAAGTAATATGATGTGATAAAAATGTGGTTGTTTTATGAAGAGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACATGGAAGTTATCCTTATTGGAACAAAAGCAAAAGAGGATTTTCATTTTAATTTTTAAGTGATTTTGCACTGTTAAGGAATA";
        let reg_fp1 = Region {
            chr: "chr20".to_string(),
            start: Pos1(11_877_400),
            end: Pos1(11_877_640),
            gene: "HG002_FP1".to_string(),
            amplicon: None,
        };
        let run_fp1 = |compat: CompatProfile, single_primer: bool| {
            let mut ref_fp1 = mk_ref("chr20", 11_877_350, fp1_ref_seq);
            let cfg = Config {
                compat,
                amplicon_single_primer: single_primer,
                ..Config::default()
            };
            let mut p = CigarParser::new(&ref_fp1, &reg_fp1, &cfg, false, 0, 0, 250);
            for idx in 0..2 {
                p.parse_cigar(&SamRecord {
                    name: format!("D00360:96:H2YLYBCXX:2:1104:3246:9183{idx}").into_bytes(),
                    flags: 163,
                    reference_name: Some("chr20".to_string()),
                    alignment_start: Some(Pos1(11_877_397)),
                    alignment_end: Some(Pos1(11_877_397 + 182)),
                    mapping_quality: Some(60),
                    cigar: vec![(183, CigarKind::Match), (66, CigarKind::SoftClip)],
                    sequence: b"AGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACTTGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTA".to_vec(),
                    quality_scores: b"DDCBAHIIIIIIIGHIIGIGIIIHIIHHHIIHIHHHHIIIIIGHGIIIHHIIIIHHHIIHHHHHIEE?GHHFEFHIIIIGIGIIIIIIIIGEHIIIIIIII?GEHIEHEHHIGGIIIHHHIIIGHIFHHGIGEFHIIHIIIEHIHEHGHHIIIIIIHIGIIHHGHIFHHIIEHHEHEH?HHGHF@HHEEC?G<FHFIFIIIC?G@FHFEHHIIEE/DEE@GCE?ECHDDGEECFH@CHIE?A64GHHHF".to_vec(),
                    nm: Some(0),
                    ..SamRecord::default()
                }).expect("parse FP1");
            }
            let mut vd = p.into_variation_data_unrebalanced();
            super::realignlgins(
                None,
                &mut ref_fp1,
                "chr20",
                64_444_167,
                &reg_fp1,
                &cfg,
                &mut vd.non_insertion_variants,
                &mut vd.insertion_variants,
                &mut vd.ref_coverage,
                &mut vd.soft_clips_5_end,
                &mut vd.soft_clips_3_end,
                250,
                &mut vd.sv_structures.svfdup,
                &mut vd.sv_structures.svrdup,
                &mut vd.splice,
            );
            vd.insertion_variants.contains_key(&11_877_503)
        };
        assert!(
            run_fp1(COMPAT_VARDICTJAVA_1_8_3, false),
            "default compat reproduces HG002 chr20:11877503 bi==0 FP"
        );
        assert!(
            !run_fp1(CompatProfile::only_switch(44).unwrap(), false) && !run_fp1(COMPAT_OFF, false),
            "Switch 45 must reject un-anchored HG002 chr20:11877503 bi==0 FP (pairs=0, sc5=0)"
        );
        assert!(
            run_fp1(COMPAT_OFF, true),
            "amplicon_single_primer (-sp) must allow single-sided lgins under Switch 45"
        );

        // HG002 `chr20:24415810` `24 bp` bilateral-clip TP (`sc5` at `24415818` + `sc3` at `24415840`, `pairs=0`)
        // MUST be preserved under Switch 45:
        let tp_24415810_ref = b"TGGGAATGTCTGTCTTACATGGTTGTAGATAAGGGATGAAATAAGGCCCGGTTTCCCGTAGCGCCCCCAGGCCTATTAGGATGAGGAAGTTCCTGCCTAGTAAATTTTAGTCAGACCGGTTGTCTGCTCTCAAACCCTGTCTCCTGATAAGATATTATCAATGACAATGCATGCCCAGTGGGACATGAAACTTCATTAGCAATTTTAATTTTGCCCTGGTCCTGTGATCTCACTCTGCCCTCATTTGCCTTGTGATATTTTATTGCATTGTGAAGCATGTGATCTCTGTGATCCACACCCTATTTGTACACTCCCTCCCTTTTGAAATCCATAATAAAAACCTGCTGGCTTTGCGGCTTGGGGGGCATCACGGAACCTGCCGACATGTGATGTCTCCCCCAGACACCCAGCTTTAAAATTTATCCTTTTGTACTCTTTCCCTTTATTTCTCAGACTGGCCG";
        let mut ref_tp24 = mk_ref("chr20", 24_415_600, tp_24415810_ref);
        let reg_tp24 = Region {
            chr: "chr20".to_string(),
            start: Pos1(24_415_610),
            end: Pos1(24_416_040),
            gene: "HG002_TP24".to_string(),
            amplicon: None,
        };
        let mut p_tp24 = CigarParser::new(&ref_tp24, &reg_tp24, &cfg_sw45, false, 0, 0, 250);
        for (qn, flg, st, cig, sq, ql) in [
            ("D00360:95:H2YWMBCXX:2:1103:4330:85910", 99u16, 24_415_818u32, vec![(32, CigarKind::SoftClip), (218, CigarKind::Match)], &b"TTGCCCTGGTCCTGTGATCTCACTCTGCCCTCGTCCTGTGATCTCACTCTGCCCTCATTTGCCTTGTGATATTTTATTGCATTGTGAAGCATGTGATCTCTGTGATCCACACCCTATTTGTACACTCCCTCCCTTTTGAAATCCATAATAAAAACCTGCTGGCTTTGCGGCTTGGGGGGCATCACGGAACCTGCCGACATGTGATGTCTCCCCCAGACACCCAGCTTTAAAATTTATCCTTTTGTACTCT"[..], &b"DDDDDHIHIIIIIIIIIIIIIIIIIIHIHIIIIIIIIIIIIIHIIIIHIIIHIIIIIIIIIIIIIIIIIIHHIIIIIIHHHHIIIIHHFHHIHIIIHHIIIDGHHIHIHHHIIIIIIIIGHIIIIIIHIIHHIIIIIHIIIIIIIIHIIIGIIHHIIHIHGHIIHH@HHDHHIH=EDHHGIHHE?EHDHHIIIHHHGIIIIIGHIIIIIIIIHIIIGIIIGC@-@FHE-88@FEHIIIEHHFH-GHHH?@"[..]),
            ("HISEQ1:93:H2YHMBCXX:1:1111:2697:89370", 99, 24_415_818, vec![(28, CigarKind::SoftClip), (222, CigarKind::Match)], &b"CCTGGTCCTGTGATCTCACTCTGCCCTCGTCCTGTGATCTCACTCTGCCCTCATTTGCCTTGTGATATTTTATTGCATTGTGAAGCATGTGATCTCTGTGATCCACACCCTATTTGTACACTCCCTCCCTTTTGAAATCCATAATAAAAACCTGCTGGCTTTGCGGCTTGGGGGGCATCACGGAACCTGCCGACATGTGATGTCTCCCCCAGACACCCAGCTTTAAAATTTATCCTTTTGTACTCTTTCC"[..], &b"DDDDDIIIIHIIHGIGIIIIIIIIIIIIIHIHIIIIHIIIIIIIIIIHHIIIIIIHIIIIIIIIIIIIHIHGHGIIHHIIIIHHIIIIHIIHIIIIIHIIIGHIGIIIIIIIIIIHIHGIIHHHIIIIIHHIIIIHIIHIIIIHIIHIIHIHIIIIIHIIIHHIIHIIIIII<HHHGHGEHGC-BHHFHIIIHHHHEHIHHHEHECHHIHHHCEG@HHE-8--BFHHHHEHHFEHHIH?6B-@@@EHGEE"[..]),
            ("D00360:97:H2YVMBCXX:1:1102:6726:23151", 83, 24_415_603, vec![(237, CigarKind::Match), (13, CigarKind::SoftClip)], &b"GAATGTCTGTCTTACATGGTTGTAGATAAGGGATGAAATAAGGCCCAGTTTCCCGTAGCGCCCCCAGGCCTATTAGGATGAGGAAGTTCCTGCCTAGTAAATTTTAGTCAGACCGGTTGTCTGCTCTCAAACCCTGTCTCCTGATAAGATATTATCAATGACAATGCATGCCCAGTGGGACATGAAACTTCATTAGCAATTTTAATTTTGCCCTGGTCCTGTGATCTCACTCTGCCCTCGTCCTGTGATC"[..], &b"6IIHEHEHHHCHHHCEDHHGIIIIIIGIIIIIHIGIIIIIHIIIHIIHHHHHIIIIHIIIHHHIHIHHGEEHHEFHIIGIIIHIHIHGIIHHIIIIIIIIIIIHIIIIIIIIIIIHHIIIIIIIIIIIIHHIHIIIIIIIIIHIHIHHFIHIIIIHIIIIIIIIIIIIIIHGIIIIHHIIIIIIIIIIIIIIHHHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIHIIIIIIIDDDDD"[..]),
        ] {
            let rspan: u32 = cig.iter().filter(|&&(_, k)| k == CigarKind::Match).map(|&(l, _)| l).sum();
            p_tp24.parse_cigar(&SamRecord {
                name: qn.as_bytes().to_vec(),
                flags: flg,
                reference_name: Some("chr20".to_string()),
                alignment_start: Some(Pos1(st)),
                alignment_end: Some(Pos1(st + rspan - 1)),
                mapping_quality: Some(60),
                cigar: cig,
                sequence: sq.to_vec(),
                quality_scores: ql.to_vec(),
                nm: Some(1),
                ..SamRecord::default()
            }).expect("parse TP 24415810");
        }
        let mut vd_tp24 = p_tp24.into_variation_data_unrebalanced();
        super::realignlgins(
            None,
            &mut ref_tp24,
            "chr20",
            64_444_167,
            &reg_tp24,
            &cfg_sw45,
            &mut vd_tp24.non_insertion_variants,
            &mut vd_tp24.insertion_variants,
            &mut vd_tp24.ref_coverage,
            &mut vd_tp24.soft_clips_5_end,
            &mut vd_tp24.soft_clips_3_end,
            250,
            &mut vd_tp24.sv_structures.svfdup,
            &mut vd_tp24.sv_structures.svrdup,
            &mut vd_tp24.splice,
        );
        assert!(
            !vd_tp24.insertion_variants.is_empty(),
            "HG002 chr20:24415810 24 bp bilateral-clip TP must be preserved under Switch 45"
        );

        // --- 4. HG002 chr20:23748917: fold low-Q-stranded `+AC` into dominant `+AC&A`, strip `\^\d+` before `&`, and `find_mm5` `n2 > 2` ---
        let ins_ref_seq = b"CCACACATCCATGCACAGGCACACATGCTCCCATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACATGCACACCCCCCCATAAGTACATGAACACGTACACATCCATGCATACACGGCTCCCCACATACCCACCTGCACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTGCATCAGGAACGTACCTTCTGCAGTTCTGGCTGTTCATGGAAGGCACAGGTGTCCAAGTTGGGCTGGGACTTGGTACATATGGTGCGGCCCACCTCTACG";
        let reg_ins = Region {
            chr: "chr20".to_string(),
            start: Pos1(23_748_760),
            end: Pos1(23_749_080),
            gene: "HG002_INS".to_string(),
            amplicon: None,
        };
        let run_ins = |compat: CompatProfile| {
            let ref_ins = mk_ref("chr20", 23_748_750, ins_ref_seq);
            let cfg = Config {
                max_mismatches: 20,
                compat,
                ..Config::default()
            };
            let mut p = CigarParser::new(&ref_ins, &reg_ins, &cfg, false, 0, 0, 250);
            for (qn, flg, st, cig, nm_v, sq, ql) in [
                ("D00360:95:H2YWMBCXX:2:1212:16685:100945", 83u16, 23_748_750u32, vec![(168, CigarKind::Match), (2, CigarKind::Insertion), (80, CigarKind::Match)], 9i32, b"CCACACATCCATGCACAGGCACACATGCTCCCATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGA".as_slice(), b"HHFG6FEGHEHG@@-@@FFHEHHH@GCHHHEGB8?B-HIHHFF?GIHGHHGFFHIIHHFHGHHHGAFECGDCCHHHIIHHFEEC<EFHGHHIHEHG?HHHEE<HHHHHGC=IIHHEHIIHHEHIIHEHFHHIIIHHHHHHIHG@GIHF<HIEIIHHFHHFDIHHCEHHHHFHDGFGHGCHEIHH@EFEHGHEHGHHGHIIGIIHHGHIHIIHHIIIIIIIHHHIIHIIHIIIIIIGIIHIIIGHIDDDDD".as_slice()),
                ("D00360:94:H2YT5BCXX:2:1102:9908:48604", 147, 23_748_755, vec![(1, CigarKind::SoftClip), (163, CigarKind::Match), (2, CigarKind::Insertion), (84, CigarKind::Match)], 9, b"CCATCCATGCACAGGCACACATGCTCCCATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTG", b"-@@-G66-G?6F?-@@-@66---HEHEG66HHEIIHHCHFEEG@B?ABF6E@B@86-HHHEIHHHIHIIIIHHHHFE@C77.?HHIIIHEC/@CC@HHHIHIHHHEIHHHHCGGIIHHIIHIHHHIIIIIIHFH@FIHHGIIIHIIHHHIIHHIHFIIHHGIIHGHEHHHHHFCCHDIHEHIHHHEHHGIIHHGIIIHHIIIIIIIIIIHGIIHHGIHIGIIIIHIHIIIIIIIIIIIIGHIIIIDDDDC"),
                ("D00360:95:H2YWMBCXX:2:2208:13767:3615", 163, 23_748_768, vec![(150, CigarKind::Match), (2, CigarKind::Insertion), (98, CigarKind::Match)], 12, b"GCACACATGCTCCCATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATCTGTAGGGCAGAGGCTGACACCTACGCACCCCTCTGCAGCGCATGACTGGCCCGGGACCTGCATCAGGAACGTAC", b"DDDACIIIIIIIHIIHIIIHIFHHIIGHHFHIEHHHCHHGHF?F1<GHFIIGIIHHHGIIIEEHHGIIIECECHIFH?@HH?G?GEHHIGH<EHHIIGIHF@GGEEECGFG1<FFGHEHHII?FHHHIEHGCFGHIHHHICH?GCE?GHGHICCF=0E0EHCC@EHGG//<DFG//<F<<<</DE7@--CF.7CH.9.88BC@>,@C--6.A.8-6>,6E-6.-6A-A>++>+6--46---6-6-64F-4"),
                ("D00360:96:H2YLYBCXX:1:2116:18280:71811", 99, 23_748_782, vec![(136, CigarKind::Match), (2, CigarKind::Insertion), (112, CigarKind::Match)], 9, b"ATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTGCATCAGGAACGTACCTTCTGCAGTTCTG", b"DDDDDIIIIIIGHIIIIIIIIIIIIIIIIIIIIIIIIIIIIIFHIIIIIIHIIHIIIHHIIICHEHIHIIIHEEHGIHHHHIIIHHHIIIHIIIIGIIIIGDGHIIIIIIHHIIGIHIGHFHIHHIIHHHHIHIIIGIHGHI0<<EGHEHHHEHI0@HE0CGGHEHIGGHEE?@EHFHEGEHHGHE.CEHHIHAE?AGAF6AHEHIIH@@E?AHH<=<DHCHI.8..-6-@GH-8G@@-@-6@-88@F--"),
                ("HISEQ1:93:H2YHMBCXX:2:2104:2949:14914", 83, 23_748_841, vec![(1, CigarKind::SoftClip), (77, CigarKind::Match), (2, CigarKind::Insertion), (167, CigarKind::Match), (3, CigarKind::SoftClip)], 9, b"CCACCTACAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTGCATCAGGAACGTACCTTCTGCAGTTCTGGCTGTTCATGGAAGGCACAGGTGTCCAAGTTGGGCTGGGACTTGGTACATATGGTTCG", b"-@68-6-EEH@@5>-ID@.6-8.88...BA8.A.@G.?G?HIHHGAE?HFGHAF.F.;?A?=HCCE@D.:-CEC<</</C/DDF<</<<</GHG@DD?D<HFH@GE@EEHF?@EEHEIHIHHE@DGCHHDCIHHHFIIIHFEHEEHHEHIHHHDDHFHIIGHHHEIIIIIIHHFHGGIIGIIGHIIIHIGIIIHIIIGHHIIIIIHHGHIIHIIHHIIIIIIIIIIGIGIIIIIIIIIIIGIIHIDDDDD"),
                ("D00360:95:H2YWMBCXX:1:1212:3679:94239", 147, 23_748_850, vec![(3, CigarKind::SoftClip), (68, CigarKind::Match), (2, CigarKind::Insertion), (177, CigarKind::Match)], 9, b"CAGGCACACCCCTCCACAAGTACATGAACATGTACACATCCATGCATACATGACTCCCCACATACCCACCTACACACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTGCATCAGGAACGTACCTTCTGCAGTTCTGGCTGTTCATGGAAGGCACAGGTGTCCAAGTTGGGCTGGGACTTGGTACATATGGTTCGGCCCACC", b"6-6@@6+-6+G@-@----6--66--@-HG@.A6HHHHF@GA6?CH?EEGB.CB>6CFCHGB.@CHFEFFGBAD.HHHEHDEED<GIHHHHGC<CHGIHIHIIIGIIHEHHHHIHIIGEEHIIIHIIHHEHIIIIHIIIHCHEIIIIHHCIHHHHIIIIIIHIIIIIIIIHIIGHIGIIIIIIIIHGIIIIIHIIIIIIIIIHIIIIIIIHIIIIIIIIIGIIGIIIIIIIIIIIIIIIIIIIIIIDCDDC"),
            ] {
                let rspan: u32 = cig.iter().filter(|&&(_, k)| k == CigarKind::Match).map(|&(l, _)| l).sum();
                p.parse_cigar(&SamRecord {
                    name: qn.as_bytes().to_vec(),
                    flags: flg,
                    reference_name: Some("chr20".to_string()),
                    alignment_start: Some(Pos1(st)),
                    alignment_end: Some(Pos1(st + rspan - 1)),
                    mapping_quality: Some(60),
                    cigar: cig,
                    sequence: sq.to_vec(),
                    quality_scores: ql.to_vec(),
                    nm: Some(nm_v),
                    ..SamRecord::default()
                }).expect("parse HG002 23748917 read");
            }
            let mut vd = p.into_variation_data_unrebalanced();
            super::realignins(
                None,
                &vd.position_to_insertion_count,
                &ref_ins,
                "chr20",
                64_444_167,
                &cfg,
                &mut vd.insertion_variants,
                &mut vd.non_insertion_variants,
                &mut vd.ref_coverage,
                &mut vd.soft_clips_5_end,
                &mut vd.soft_clips_3_end,
                250,
            );
            vd
        };

        let vd_ins_def = run_ins(COMPAT_VARDICTJAVA_1_8_3);
        assert_eq!(
            vd_ins_def.insertion_variants.get(&23_748_917).unwrap().map["+AC&A"].cnt,
            4
        );
        assert_eq!(
            vd_ins_def.insertion_variants.get(&23_748_917).unwrap().map["+AC"].cnt,
            2
        );

        let vd_ins_sw = run_ins(CompatProfile::only_switch(44).unwrap());
        assert_eq!(
            vd_ins_sw.insertion_variants.get(&23_748_917).unwrap().map["+AC&A"].cnt,
            6,
            "Switch 45 must fold low-Q-stranded +AC (cnt=2, low-Q 'A' at p+1) into dominant +AC&A (4 -> 6)"
        );
        assert!(
            !vd_ins_sw
                .insertion_variants
                .get(&23_748_917)
                .unwrap()
                .map
                .contains_key("+AC"),
            "folded partial +AC must be removed from insertion_variants[23748917]"
        );

        // --- 5. `realigndel` `\^\d+` stripping before `&` + `find_mm5` `n2 > 2` scan on real HG002 chr20 slice ---
        let run_del_caret_and_n2 = |compat: CompatProfile| {
            let ref_d = mk_ref("chr20", 23_748_750, ins_ref_seq);
            let cfg = Config {
                compat,
                ..Config::default()
            };
            let mut non_ins = crate::javamap::JavaHashMap::new();
            let mut del_counts: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>> = BTreeMap::new();
            let mut ref_cov = rustc_hash::FxHashMap::default();
            let mut sc5 = BTreeMap::new();
            let mut sc3 = BTreeMap::new();

            // (a) At p = 23_748_800 (`ref[23748800..=23748806] = "ACTGGCA"`):
            // Compound deletion `vn = "-1#GG^3&T"` deletes 1 + 3 = 4 bp (`23748800..=23748803` `"ACTG"`),
            // carries `extra = "GGT"` (`#GG` + `&T`, length 3, `extrains = ""`), so `start_pos_ref = 23748807`.
            let p_del = 23_748_800i32;
            let vn_del = "-1#GG^3&T".to_string();
            let mut dv = Variation::new();
            dv.cnt = 8;
            dv.hicnt = 8;
            non_ins
                .get_or_put_with(p_del, VariationMap::new)
                .map
                .insert(vn_del.clone(), dv);
            del_counts
                .entry(p_del)
                .or_default()
                .insert(vn_del.clone(), 8);
            ref_cov.insert(p_del, 20);

            let mut sc3_seq = b"GGT".to_vec();
            sc3_seq.extend_from_slice(
                &ins_ref_seq[(23_748_807 - 23_748_750)..(23_748_825 - 23_748_750)],
            );
            let mut s3 = Sclip::new();
            s3.variation.cnt = 3;
            s3.variation.hicnt = 3;
            s3.sequence = Some(sc3_seq);
            sc3.insert(p_del, s3);

            // (b) `find_mm5_compact` `n2 > 2` secondary mismatch scan at `p_n2 = 23_748_861`:
            // `ref[23748861..=23748864] = "CATA"`. `vn_n2 = "-4^GATC"` (`dellen=4, extra="GATC", extrains="GATC"`,
            // `r5_pos = 23748864`):
            // - k=0 (`23748864`): `'C' != 'A'` (`mm_len = 1, n = 1`)
            // - k=1,2 (`23748863, 23748862`): `'T' == 'T'`, `'A' == 'A'` (`mn = 2, n = 3`)
            // - k=3 (`23748861`): `'G' != 'C'` (`misp5 = 23748861, misnt5 = "G"`)
            // - k>=4 (`<= 23748860`): `wupseq` == `ref[23748750..=23748860]` (`n2 = 111 > 2`),
            //   pruning the 1-read secondary SNV `"G"` at `misp5 = 23748861`!
            let p_n2 = 23_748_861i32;
            let vn_n2 = "-4^GATC".to_string();
            let mut dv2 = Variation::new();
            dv2.cnt = 7;
            dv2.hicnt = 7;
            let mut sec_snv = Variation::new();
            sec_snv.cnt = 1;
            sec_snv.hicnt = 1;
            let map_n2 = &mut non_ins.get_or_put_with(p_n2, VariationMap::new).map;
            map_n2.insert(vn_n2.clone(), dv2);
            map_n2.insert("G".to_string(), sec_snv);
            del_counts.entry(p_n2).or_default().insert(vn_n2, 7);
            ref_cov.insert(p_n2, 20);

            super::realigndel(
                None,
                &del_counts,
                &ref_d,
                "chr20",
                64_444_167,
                &cfg,
                &mut non_ins,
                &mut ref_cov,
                &mut sc5,
                &mut sc3,
                250,
            );
            (
                non_ins.get(&p_del).unwrap().map[&vn_del].cnt,
                non_ins.get(&p_n2).unwrap().map.contains_key("G"),
            )
        };

        assert_eq!(
            run_del_caret_and_n2(COMPAT_VARDICTJAVA_1_8_3),
            (8, true),
            "legacy realigndel leaks '3' into extra_buf and skips find_mm5 n2>2 secondary SNV pruning"
        );
        assert_eq!(
            run_del_caret_and_n2(CompatProfile::only_switch(44).unwrap()),
            (11, false),
            "Switch 45 must strip ^3 before & (sc3 8+3=11) AND prune find_mm5 n2>2 secondary SNV at misp5"
        );

        // --- 5. HG008-T chr18:78280912..78281043 3' `bi==0` duplication with non-templated `extra="GC"` & `shift5=1` ---
        let ref_c18_seq = b"TTGTTGTTTGCTCAAGAGTTATTCAGAAGCAAGTGGTTCAGTTTTCATATTTTTGTGTAGTTGTGAGAGATCTTCTTGGTGTTGATATCTATTTATACTACACTGTGTTCCAAGAGTGTGGTTGGTATGATTTAAATGTTTTTGGATGTATCGAGCCTTGCTTTATGGCTGAGCATGTGCTTGACCTTAGAGTATGTTCTGTGTGCCGATGAGAGGAATGTAAAATTCGTGGTTGTTGAGTGGAGGACTCTATAGATCTCAACTAGGTCCATTTGTTCAAGTCTTGAGTTTAAGGTTCCAC";
        let mut ref_c18 = mk_ref("chr18", 78_280_850, ref_c18_seq);
        let reg_c18 = Region {
            chr: "chr18".to_string(),
            start: Pos1(78_280_880),
            end: Pos1(78_281_100),
            gene: "HG008_C18_3P_EXTRA".to_string(),
            amplicon: None,
        };
        let mut p_c18 = CigarParser::new(&ref_c18, &reg_c18, &cfg_sw45, false, 0, 0, 151);
        for (qn, flg, st, cig, nm_v, sq, ql) in [
            ("A00593:751:HVWWFDSX7:2:1668:15854:7185", 99u16, 78_280_940u32, vec![(103, CigarKind::Match), (48, CigarKind::SoftClip)], 0i32, &b"ATTTATACTACACTGTGTTCCAAGAGTGTGGTTGGTATGATTTAAATGTTTTTGGATGTATCGAGCCTTGCTTTATGGCTGAGCATGTGCTTGACCTTAGAGTGCGTGAGAGATCTTCTTGGTATTGATATCTATTTATACTACACTGTGT"[..], &b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F:FF:FFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFF"[..]),
            ("A00593:751:HVWWFDSX7:2:2574:1036:27305", 147, 78_280_941, vec![(102, CigarKind::Match), (49, CigarKind::SoftClip)], 1, b"TTTATACTACACTGTGGTCCAAGAGTGTGGTTGGTATGATTTAAATGTTTTTGGATGTATCGAGCCTTGCTTTATGGCTGAGCATGTGCTTGACCTTAGAGTGCGTGAGAGATCTTCTTGGTATTGATATCTATTTATACTACACTGTGTT", b"F::FFFFFF:,F,:FF,F:FFFFF::FFFF,F:FF:FFFFFF,FF:FFFFFFFFFFFFF,FFFFFF,FFFF:F:FF:FFFF:F:F::,FF::F,FF,FFFFFFFFFF:FFF:FF:FF:FFFFFF:FFFFFFFF:FF:F:F,FF,F:F,F,F"),
            ("A00433:815:HM22JDSX7:2:2105:7744:31751", 147, 78_280_943, vec![(100, CigarKind::Match), (51, CigarKind::SoftClip)], 0, b"TATACTACACTGTGTTCCAAGAGTGTGGTTGGTATGATTTAAATGTTTTTGGATGTATCGAGCCTTGCTTTATGGCTGAGCATGTGCTTGACCTTAGAGTGCGTGAGAGATCTTCTTGGTATTGATATCTATTTATACTACACTGTGTTCT", b"F:FFF,:F,,:FF,,FFF:,::FFFFFF:FFFF,F:FFFF,FFF,FFFF,FFFFFFFF:FFF,:,F:FFFFF:FF:F:FFFFFFFF:FFF:FF:FFFF,FFFFF:F,FFFFFFF:FFFF,FFF:F::FF,F::FF::,F:,F:F,F::F,,"),
            // 1 opposing 5' clip at `78280912` (`cnt = 1 < min_reads = 2` so 5' loop skips, leaving 3' loop to assemble at `78281043` with bilateral anchor `cnt > 0`):
            ("A00433:815:HM22JDSX7:2:1463:15962:15295", 163, 78_280_912, vec![(47, CigarKind::SoftClip), (104, CigarKind::Match)], 1, b"TATCGAGCCTTGCTTTATGGCTGAGCATGTGCTTGACCTTAGAGTGCGTGAGAGATCTTCTTGGTATTGATATCTATTTATACTACACTGTGTTCCAAGAGTGTGGTTGGTATGATTTAAATGTTTTTGGATGTATCGAGCCTTGCTTTAT", b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF,FFFFFFF:FFFFFFFFFFFFF:FFFFFFFF:FFFFFFFFFFFFF"),
        ] {
            let rspan: u32 = cig.iter().filter(|&&(_, k)| k == CigarKind::Match).map(|&(l, _)| l).sum();
            p_c18.parse_cigar(&SamRecord {
                name: qn.as_bytes().to_vec(),
                flags: flg,
                reference_name: Some("chr18".to_string()),
                alignment_start: Some(Pos1(st)),
                alignment_end: Some(Pos1(st + rspan - 1)),
                mapping_quality: Some(60),
                cigar: cig,
                sequence: sq.to_vec(),
                quality_scores: ql.to_vec(),
                nm: Some(nm_v),
                ..SamRecord::default()
            }).expect("parse HG008 chr18 3p extra+shift5 read");
        }
        let mut vd_c18 = p_c18.into_variation_data_unrebalanced();
        super::realignlgins(
            Some(&empty_bams),
            &mut ref_c18,
            "chr18",
            80_373_285,
            &reg_c18,
            &cfg_sw45,
            &mut vd_c18.non_insertion_variants,
            &mut vd_c18.insertion_variants,
            &mut vd_c18.ref_coverage,
            &mut vd_c18.soft_clips_5_end,
            &mut vd_c18.soft_clips_3_end,
            151,
            &mut vd_c18.sv_structures.svfdup,
            &mut vd_c18.sv_structures.svrdup,
            &mut vd_c18.splice,
        );
        assert!(
            vd_c18.insertion_variants.contains_key(&78_280_910),
            "3' bi==0 tandem dup with non-templated junction extra='GC' and shift5=1 must align keep=seq[extra.len()..] against ref[orig_bi..] and be preserved"
        );
    }

    /// Real-data provenance:
    /// 1. NIST GIAB `HG002` `2x250` `chr20:19263033` observations `[(42, 37.0), (78, 39.0), (96, 38.0), (115, 39.0)]`
    ///    exercising `add_var_factor` (`svcov > tv_cnt`) and `rm_cnt` Welford `(p_m2, q_m2)` propagation,
    /// 2. NIST GIAB `HG002` `chr20:23748917` (`+AC`, `+AC&A`, trailing `+ACAC` and `A`, `C`, `G`)
    ///    verifying `IndexMap::shift_remove` preserves trailing allele insertion order,
    /// 3. NIST GIAB `HG002` `chr20:11877397..11877640` (`D00360:96:H2YLYBCXX:2:1104:3246:91830`)
    ///    verifying `realignlgins` runs `lgins_bi0_template_concordant` BEFORE `partial_pipeline` on
    ///    out-of-region `bi == 0` soft-clips so rejected candidates do not leak out-of-region pileup state.
    #[test]
    fn wave8_realign_welford_add_var_factor_rm_cnt_shift_remove_and_bi0_pre_gate() {
        use crate::config::{CompatProfile, Config};
        use crate::regions::Region;
        use crate::types::Pos1;
        use noodles::bam;
        use noodles::bam::bai;
        use noodles::bgzf::VirtualPosition;
        use noodles::core::Position;
        use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
        use noodles::csi::binning_index::index::reference_sequence::index::LinearIndex;
        use noodles::csi::binning_index::Indexer;
        use noodles::sam::alignment::io::Write as _;
        use noodles::sam::alignment::record::cigar::op::{Kind as CigarKind, Op};
        use noodles::sam::alignment::record_buf::{Cigar, QualityScores, RecordBuf, Sequence};
        use noodles::sam::header::record::value::map::ReferenceSequence;
        use noodles::sam::header::record::value::Map;
        use noodles::sam::Header;

        // --- 1. `add_var_factor` scales `(p_m2, q_m2)` by `(1.0 + factor_f)` & `rm_cnt` downdates `(p_m2, q_m2)` without subtracting `nm` ---
        let obs = [(42_i32, 37.0_f64), (78, 39.0), (96, 38.0), (115, 39.0)];
        let mut alt_del = Variation::new();
        for &(tp, q) in &obs {
            alt_del.add_cnt(false, tp, q, 60, 1.0, 22.5);
        }
        let orig_pm2 = alt_del.p_m2;
        let orig_qm2 = alt_del.q_m2;
        super::add_var_factor(&mut alt_del, 1.0);
        assert_eq!(alt_del.cnt, 8);
        assert!(
            (alt_del.p_m2 - 2.0 * orig_pm2).abs() < 1e-10
                && (alt_del.q_m2 - 2.0 * orig_qm2).abs() < 1e-10,
            "add_var_factor(1.0) must scale p_m2/q_m2 by 2.0, got ({}, {}) vs expected ({}, {})",
            alt_del.p_m2,
            alt_del.q_m2,
            2.0 * orig_pm2,
            2.0 * orig_qm2
        );
        let mut single_del = Variation::new();
        single_del.add_cnt(false, 42, 37.0, 60, 1.0, 22.5);
        single_del.p_m2 = 9.0;
        super::add_var_factor(&mut single_del, -0.5);
        assert_eq!(
            (single_del.cnt, single_del.p_m2, single_del.q_m2),
            (1, 0.0, 0.0)
        );

        let mut ref_full = Variation::new();
        for &(tp, q) in &obs {
            ref_full.add_cnt(false, tp, q, 60, 2.0, 22.5);
        }
        let mut sub_tail = Variation::new();
        for &(tp, q) in &obs[2..] {
            sub_tail.add_cnt(false, tp, q, 60, 2.0, 22.5);
        }
        let mut want_rem = Variation::new();
        for &(tp, q) in &obs[..2] {
            want_rem.add_cnt(false, tp, q, 60, 2.0, 22.5);
        }
        super::rm_cnt(&mut ref_full, &sub_tail);
        assert_eq!(ref_full.cnt, 2);
        assert!(
            (ref_full.nm - 8.0).abs() < 1e-12,
            "rm_cnt must preserve VariationRealigner.java:2732 non-nm subtraction"
        );
        assert!(
            (ref_full.p_m2 - want_rem.p_m2).abs() < 1e-10
                && (ref_full.q_m2 - want_rem.q_m2).abs() < 1e-10,
            "rm_cnt must downdate p_m2/q_m2 via chan_remove_m2: got ({}, {}) vs ({}, {})",
            ref_full.p_m2,
            ref_full.q_m2,
            want_rem.p_m2,
            want_rem.q_m2
        );

        // --- 2. `realignins` Switch 45 preserves trailing `IndexMap` order via `shift_remove` ---
        let ins_ref_seq = b"CCACACATCCATGCACAGGCACACATGCTCCCATCCACCTCCCTGCACACACTGGCACAGGTGTGTACACACGTGCACCTTTCCACATGCACACCTACATGCACACCCCCCCATAAGTACATGAACACGTACACATCCATGCATACACGGCTCCCCACATACCCACCTGCACACACACACCCTCCAAACATGTGTAGGGCAGAGGCTGACACATACGCACCCCTCTGCAGTGCATGACTGGCCCGGGACCTGCATCAGGAACGTACCTTCTGCAGTTCTGGCTGTTCATGGAAGGCACAGGTGTCCAAGTTGGGCTGGGACTTGGTACATATGGTGCGGCCCACCTCTACG";
        let mut ref_ins = Reference::new();
        ref_ins.loaded_regions.push(LoadedRegion {
            chr: "chr20".to_string(),
            sequence_start: 23_748_750,
            sequence_end: 23_748_750 + (ins_ref_seq.len() as u32) - 1,
        });
        ref_ins.region_sequences.push(ins_ref_seq.to_vec());
        let cfg_sw45 = Config {
            compat: CompatProfile::only_switch(44).unwrap(),
            ..Config::default()
        };
        let mut ins_vars = crate::javamap::JavaHashMap::new();
        let mut non_ins_vars = crate::javamap::JavaHashMap::new();
        let mut ins_cnts: BTreeMap<i32, rustc_hash::FxHashMap<String, i32>> = BTreeMap::new();
        let mut ref_cov = rustc_hash::FxHashMap::default();
        let mut sc5 = BTreeMap::new();
        let mut sc3 = BTreeMap::new();
        {
            let imap = &mut ins_vars.get_or_put_with(23_748_917, VariationMap::new).map;
            let mut v_ac = Variation::new();
            v_ac.cnt = 2;
            v_ac.locnt = 2;
            v_ac.pmean = 4.0;
            v_ac.qmean = 30.0;
            let mut v_aca = Variation::new();
            v_aca.cnt = 6;
            v_aca.hicnt = 6;
            v_aca.pmean = 180.0;
            v_aca.qmean = 222.0;
            let mut v_acac = Variation::new();
            v_acac.cnt = 3;
            v_acac.hicnt = 3;
            v_acac.pmean = 90.0;
            v_acac.qmean = 111.0;
            imap.insert("+AC".to_string(), v_ac);
            imap.insert("+AC&A".to_string(), v_aca);
            imap.insert("+ACAC".to_string(), v_acac);
            let ic = ins_cnts.entry(23_748_917).or_default();
            ic.insert("+AC".to_string(), 2);
            ic.insert("+AC&A".to_string(), 6);
            ic.insert("+ACAC".to_string(), 3);

            let nmap = &mut non_ins_vars
                .get_or_put_with(23_748_918, VariationMap::new)
                .map;
            let mut v_a = Variation::new();
            v_a.cnt = 2;
            v_a.locnt = 2;
            v_a.qmean = 20.0;
            let mut v_c = Variation::new();
            v_c.cnt = 10;
            v_c.hicnt = 10;
            let mut v_g = Variation::new();
            v_g.cnt = 4;
            v_g.hicnt = 4;
            nmap.insert("A".to_string(), v_a);
            nmap.insert("C".to_string(), v_c);
            nmap.insert("G".to_string(), v_g);
        }
        super::realignins(
            None,
            &ins_cnts,
            &ref_ins,
            "chr20",
            64_444_167,
            &cfg_sw45,
            &mut ins_vars,
            &mut non_ins_vars,
            &mut ref_cov,
            &mut sc5,
            &mut sc3,
            250,
        );
        let ins_keys: Vec<&str> = ins_vars.get(&23_748_917).unwrap().map.keys().collect();
        assert_eq!(
            ins_keys,
            vec!["+AC&A", "+ACAC"],
            "shift_remove must preserve trailing IndexMap order on insertion_variants"
        );
        let non_ins_keys: Vec<&str> = non_ins_vars.get(&23_748_918).unwrap().map.keys().collect();
        assert_eq!(
            non_ins_keys,
            vec!["C", "G"],
            "shift_remove must preserve trailing IndexMap order on non_insertion_variants"
        );

        // --- 3. Out-of-region discordant `bi == 0` clip skips `partial_pipeline` ---
        let fp1_ref_seq = b"TAAGTGAAAGTAATATGATGTGATAAAAATGTGGTTGTTTTATGAAGAGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACATGGAAGTTATCCTTATTGGAACAAAAGCAAAAGAGGATTTTCATTTTAATTTTTAAGTGATTTTGCACTGTTAAGGAATA";
        let mut ref_fp1 = Reference::new();
        ref_fp1.loaded_regions.push(LoadedRegion {
            chr: "chr20".to_string(),
            sequence_start: 11_877_350,
            sequence_end: 11_877_350 + (fp1_ref_seq.len() as u32) - 1,
        });
        ref_fp1.region_sequences.push(fp1_ref_seq.to_vec());
        for klen in [12usize, 17usize] {
            let mut kmers: rustc_hash::FxHashMap<&[u8], Vec<u32>> =
                rustc_hash::FxHashMap::default();
            for (idx, win) in fp1_ref_seq.windows(klen).enumerate() {
                kmers
                    .entry(win)
                    .or_default()
                    .push(11_877_350 + (idx as u32));
            }
            for (k, pos_vec) in kmers {
                ref_fp1.seed.insert_for_test(k, pos_vec);
            }
        }
        // Write verbatim HG002 read `D00360:96:H2YLYBCXX:2:1104:3246:91830` (`11_877_397`, `183M66S`) into temp indexed BAM:
        let tmp_dir = tempfile::TempDir::new().unwrap();
        let bam_path = tmp_dir.path().join("hg002_fp1.bam");
        {
            let rs = Map::<ReferenceSequence>::builder()
                .set_length(64_444_167usize.try_into().unwrap())
                .build()
                .unwrap();
            let hd = Header::builder()
                .add_reference_sequence("chr20", rs)
                .build();
            let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
            let mut w = bam::io::Writer::from(bgzf);
            w.write_alignment_header(&hd).unwrap();
            let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();
            let seq_bytes = b"AGTTGACACTCTGTGTCTTCATTGCTGAACTAGTAAATTATGATCTCTGAGTTTTAGCTTTCTCGTTTTAAAAATGGGGATAATGCTATCTGTTCTGTCTATTTATATGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTAAATGTATACACTTGGTTAATTTAAAAATCAAGTGAGTTAATGGGCATTATAAAAAAAGAAGCTCTGTAAACGGTGTA";
            let qual_bytes: Vec<u8> = b"DDCBAHIIIIIIIGHIIGIGIIIHIIHHHIIHIHHHHIIIIIGHGIIIHHIIIIHHHIIHHHHHIEE?GHHFEFHIIIIGIGIIIIIIIIGEHIIIIIIII?GEHIEHEHHIGGIIIHHHIIIGHIFHHGIGEFHIIHIIIEHIHEHGHHIIIIIIHIGIIHHGHIFHHIIEHHEHEH?HHGHF@HHEEC?G<FHFIFIIIC?G@FHFEHHIIEE/DEE@GCE?ECHDDGEECFH@CHIE?A64GHHHF"
                .iter()
                .map(|b| b - 33)
                .collect();
            let s_pos = Position::try_from(11_877_397usize).unwrap();
            let rec = RecordBuf::builder()
                .set_name("D00360:96:H2YLYBCXX:2:1104:3246:91830")
                .set_reference_sequence_id(0)
                .set_alignment_start(s_pos)
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60).unwrap(),
                )
                .set_cigar(Cigar::from(vec![
                    Op::new(CigarKind::Match, 183),
                    Op::new(CigarKind::SoftClip, 66),
                ]))
                .set_sequence(Sequence::from(seq_bytes.to_vec()))
                .set_quality_scores(QualityScores::from(qual_bytes))
                .build();
            let start_vp: VirtualPosition = w.get_ref().virtual_position();
            w.write_alignment_record(&hd, &rec).unwrap();
            let end_vp: VirtualPosition = w.get_ref().virtual_position();
            let e_pos = Position::try_from(11_877_397usize + 183).unwrap();
            indexer
                .add_record(Some((0, s_pos, e_pos, true)), Chunk::new(start_vp, end_vp))
                .unwrap();
            w.try_finish().unwrap();
            let mut bai_path = bam_path.clone();
            bai_path.set_extension("bam.bai");
            bai::io::Writer::new(std::fs::File::create(&bai_path).unwrap())
                .write_index(&indexer.build(1))
                .unwrap();
        }
        // Region starts at 11_877_550, while discordant 3' soft-clip at 11_877_580 seeds `bi = 11_877_504 < 11_877_550`
        // (`17 bp` match from `11877504..=11877520` followed by discordant real HG002 `11877397..11877445` tail):
        let reg_tile = Region {
            chr: "chr20".to_string(),
            start: Pos1(11_877_550),
            end: Pos1(11_877_640),
            gene: "HG002_TILE".to_string(),
            amplicon: None,
        };
        let mut disc_clip = Vec::new();
        disc_clip
            .extend_from_slice(&fp1_ref_seq[(11_877_504 - 11_877_350)..(11_877_521 - 11_877_350)]);
        disc_clip
            .extend_from_slice(&fp1_ref_seq[(11_877_397 - 11_877_350)..(11_877_446 - 11_877_350)]);
        let mut sc3_map = BTreeMap::new();
        let mut sc3_cand = Sclip::new();
        sc3_cand.variation.cnt = 3;
        sc3_cand.variation.hicnt = 3;
        sc3_cand.sequence = Some(disc_clip);
        sc3_map.insert(11_877_580, sc3_cand);
        let mut non_ins_tile = crate::javamap::JavaHashMap::new();
        let mut ins_tile = crate::javamap::JavaHashMap::new();
        let mut cov_tile = rustc_hash::FxHashMap::default();
        let mut sc5_tile = BTreeMap::new();
        let mut svfdup = Vec::new();
        let mut svrdup = Vec::new();
        let mut splice = rustc_hash::FxHashSet::default();
        let bam_str = bam_path.to_string_lossy().into_owned();
        super::realignlgins(
            Some(std::slice::from_ref(&bam_str)),
            &mut ref_fp1,
            "chr20",
            64_444_167,
            &reg_tile,
            &cfg_sw45,
            &mut non_ins_tile,
            &mut ins_tile,
            &mut cov_tile,
            &mut sc5_tile,
            &mut sc3_map,
            250,
            &mut svfdup,
            &mut svrdup,
            &mut splice,
        );
        assert!(
            !cov_tile.contains_key(&11_877_504),
            "rejected discordant bi==0 clip must skip partial_pipeline and never leak out-of-region ref_coverage at 11877504"
        );
    }

    /// Real-data provenance: Wave C `split_variation_exact` and subtraction clamping on cis-CpG
    /// probability sums (`HG002` HiFi `chr20:10020969` 5mC observation `prob=240`, `cnt=3, fold=1`).
    #[test]
    fn wavec_split_variation_exact_zero_meth_cnt_no_dangling_sum_and_subtraction_clamp() {
        let mut total = Variation::new();
        total.cnt = 3;
        total.fwd = 2;
        total.rev = 1;
        total.hicnt = 3;
        total.pmean = 90.0;
        total.qmean = 114.0;
        total.mqmean = 180.0;
        total.meth_cnt = 1;
        total.meth_prob_sum = 240;

        let (fold_part, rem_part) = super::split_variation_exact(&total, 1);
        assert_eq!(fold_part.meth_cnt, 0);
        assert_eq!(
            fold_part.meth_prob_sum, 0,
            "when fold_meth_cnt rounds to 0, fold_meth_sum must be 0 (not dangling 80)"
        );
        assert_eq!(rem_part.meth_cnt, 1);
        assert_eq!(
            rem_part.meth_prob_sum, 240,
            "rem_part must preserve full 240 probability mass when fold_meth_cnt == 0"
        );

        // Subtraction helper clamp: subtracting `meth_cnt=1, meth_prob_sum=10` from `meth_cnt=2, meth_prob_sum=500`
        // must clamp remaining `meth_prob_sum <= rem_meth_cnt * 255 = 255`!
        let mut ref_v = Variation::new();
        ref_v.cnt = 4;
        ref_v.fwd = 4;
        ref_v.hicnt = 4;
        ref_v.meth_cnt = 2;
        ref_v.meth_prob_sum = 500;
        let mut sub_v = Variation::new();
        sub_v.cnt = 2;
        sub_v.fwd = 2;
        sub_v.hicnt = 2;
        sub_v.meth_cnt = 1;
        sub_v.meth_prob_sum = 10;
        crate::variations::util::sub_variation_from_ref(&mut ref_v, &sub_v, false);
        assert_eq!(ref_v.meth_cnt, 1);
        assert!(
            ref_v.meth_prob_sum <= 255,
            "sub_variation_from_ref must clamp meth_prob_sum <= meth_cnt * 255, got {}",
            ref_v.meth_prob_sum
        );
    }

    #[test]
    fn pr3_fix7_adjust_mnp_crossover_overhang_duplex_demotion_restores_phys_orient() {
        use crate::{bam::SamRecord, cigar::parse::CigarParser, config::Config};
        use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

        let ref_seq = b"AAAAAAAAAAACGTAAAAAAAAAA".to_vec(); // len = 24; pos 12='C', 13='G', 14='T'
        let mut reference = Reference::new();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: 24,
        });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq);
        let reg = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(24),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let cfg = Config::from_preset(crate::config::WorkflowPreset::Ctdna);
        let mut parser = CigarParser::new(&reference, &reg, &cfg, false, 0, 0, 24);

        let alt_seq = b"AAAAAAAAAAAAGGAAAAAAAAAA".to_vec(); // 12: C->A, 13: G->G, 14: T->G => "A&GG"
        let qual = vec![b'I'; 24];

        // 3 classic `24M` simplex F1R2 reads (`ad = 10, bd = 0`) anchoring `"A&GG"` at pos 12
        for idx in 0..3 {
            let rec = SamRecord {
                name: format!("m_f1r2_{idx}").into_bytes(),
                flags: 99, // paired, proper, R1 fwd, mate rev -> F1R2
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(crate::types::Pos1(1)),
                alignment_end: Some(crate::types::Pos1(24)),
                mapping_quality: Some(60),
                mate_reference_name: Some("chr1".to_string()),
                mate_alignment_start: Some(crate::types::Pos1(100)),
                template_length: 120,
                cigar: vec![(24, CigarKind::Match)],
                sequence: alt_seq.clone(),
                quality_scores: qual.clone(),
                nm: Some(2),
                consensus_bases: crate::bam::ConsensusBaseScratch::from_ab_depths(
                    vec![10; 24],
                    vec![0; 24],
                ),
                ..SamRecord::default()
            };
            parser.parse_cigar(&rec).unwrap();
        }

        let mut qual_split = qual.clone();
        qual_split[11] = b'-'; // Phred 12 breaks CigarParser MNP lookahead -> emits "G" at pos 14!

        // Crossover Read 1 (`F1R2`): `up` (`qpos 11, 12`) duplex (`bd=10`), `right` (`qpos 13`) simplex (`bd=0`)
        let mut bd_r1 = vec![10u32; 24];
        bd_r1[13] = 0;
        let rec_r1 = SamRecord {
            name: b"eqx_cross_r1".to_vec(),
            flags: 99,
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(crate::types::Pos1(1)),
            alignment_end: Some(crate::types::Pos1(24)),
            mapping_quality: Some(60),
            mate_reference_name: Some("chr1".to_string()),
            mate_alignment_start: Some(crate::types::Pos1(100)),
            template_length: 120,
            cigar: vec![(24, CigarKind::Match)],
            sequence: alt_seq.clone(),
            quality_scores: qual_split.clone(),
            nm: Some(2),
            consensus_bases: crate::bam::ConsensusBaseScratch::from_ab_depths(vec![10; 24], bd_r1),
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec_r1).unwrap();

        // Crossover Read 2 (`F2R1`): `up` (`qpos 11`) simplex (`bd=0`), `right` (`qpos 13`) duplex (`bd=10`)
        let mut bd_r2 = vec![10u32; 24];
        bd_r2[11] = 0;
        let rec_r2 = SamRecord {
            name: b"eqx_cross_r2".to_vec(),
            flags: 163, // paired, proper, R2 fwd, mate rev -> F2R1
            reference_name: Some("chr1".to_string()),
            alignment_start: Some(crate::types::Pos1(1)),
            alignment_end: Some(crate::types::Pos1(24)),
            mapping_quality: Some(60),
            mate_reference_name: Some("chr1".to_string()),
            mate_alignment_start: Some(crate::types::Pos1(100)),
            template_length: 120,
            cigar: vec![(24, CigarKind::Match)],
            sequence: alt_seq,
            quality_scores: qual_split,
            nm: Some(2),
            consensus_bases: crate::bam::ConsensusBaseScratch::from_ab_depths(vec![10; 24], bd_r2),
            ..SamRecord::default()
        };
        parser.parse_cigar(&rec_r2).unwrap();

        let mut vd = parser.into_variation_data_unrebalanced();
        assert!(
            vd.non_insertion_variants
                .get(&14)
                .is_some_and(|m| m.map.get("G").is_some_and(|v| v.cnt == 2)),
            "pre-adjust_mnp pileup must hold 2 split G reads at pos 14"
        );
        super::adjust_mnp(&reference, "chr1", 24, &reg, &cfg, &mut vd);

        let merged = vd
            .non_insertion_variants
            .get(&12)
            .and_then(|m| m.map.get("A&GG"))
            .expect("merged A&GG at pos 12");
        assert_eq!(merged.cnt, 5);
        assert_eq!(
            merged.duplex_cnt, 0,
            "crossover overhangs (Read 1 up-duplex/right-simplex + Read 2 up-simplex/right-duplex) must yield duplex_cnt == 0, got {}",
            merged.duplex_cnt
        );
        assert_eq!(
            (merged.f1r2, merged.f2r1),
            (4, 1),
            "demoted right-duplex Read 2 must restore physical F2R1 so f1r2 + f2r1 == cnt (4, 1), got ({}, {})",
            merged.f1r2,
            merged.f2r1
        );
        assert_eq!(
            std::mem::size_of::<crate::variations::MnpContextKey>(),
            48,
            "MnpContextKey size must remain unchanged at 48 B"
        );
    }

    /// Task 4.1 real-data regression test (`AGENTS.md §0c`):
    /// 1. `realign::no_passing_reads` MUST keep `BamPreFilter::none()` (`SamView(bam, "0", ...)`)
    ///    so `0x400` duplicate and `MAPQ=0` real reads (`seqc2_ffpe_6983641` & `npe_tcov_140380287`)
    ///    still count as spanning reads, while `partial_pipeline_inner` uses `BamPreFilter::from_config`.
    /// 2. `find_mm5_compact` & `find_mm3_compact` 8-byte raw ASCII SWAR (`u64::from_le_bytes`)
    ///    matches scalar byte-for-byte across all 8 byte lanes, short `< 8` bp runs, multi-word
    ///    runs, `primary_region_slice` overhang fallback into secondary `LoadedRegion`s, and
    ///    16-symbol NC-IUB/IUPAC `'N'=='N'`, `'R'=='R'`, `'R'!='N'` on real *TP53* `chr17` reads
    ///    (`SRR6109255` `tp53_r248q_tumor`), with `0` `Reference::get_base` calls inside `primary_ref`.
    #[test]
    fn task41_no_passing_reads_preserves_none_prefilter_and_swar_mm5_mm3_iupac_parity() {
        use flate2::read::GzDecoder;
        use noodles::sam::alignment::io::Write as _;
        use std::io::Read as _;

        let fixture_path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let mut gz = GzDecoder::new(std::fs::File::open(fixture_path).unwrap());
        let mut raw = String::new();
        gz.read_to_string(&mut raw).unwrap();

        let mut seqc2_dup_sam: Option<String> = None;
        let mut npe_mapq0_sam: Option<String> = None;
        let mut tp53_ref: Option<(usize, String)> = None;
        let mut tp53_n_reads: Vec<Vec<u8>> = Vec::new();
        for line in raw.lines() {
            if let Some(rest) = line.strip_prefix("SAM\tseqc2_ffpe_6983641\t") {
                let fl: u16 = rest.split('\t').nth(1).unwrap().parse().unwrap();
                if (fl & 0x400) != 0 && seqc2_dup_sam.is_none() {
                    seqc2_dup_sam = Some(rest.to_string());
                }
            } else if let Some(rest) = line.strip_prefix("SAM\tnpe_tcov_140380287\t") {
                let mq: u8 = rest.split('\t').nth(4).unwrap().parse().unwrap();
                if mq == 0 && npe_mapq0_sam.is_none() {
                    npe_mapq0_sam = Some(rest.to_string());
                }
            } else if let Some(rest) = line.strip_prefix("REF\ttp53_r248q\t") {
                let parts: Vec<&str> = rest.splitn(4, '\t').collect();
                tp53_ref = Some((parts[1].parse().unwrap(), parts[3].to_string()));
            } else if let Some(rest) = line.strip_prefix("SAM\ttp53_r248q_tumor\t") {
                let seq = rest.split('\t').nth(9).unwrap().as_bytes().to_vec();
                if seq.contains(&b'N') {
                    tp53_n_reads.push(seq);
                }
            }
        }
        let dup_line = seqc2_dup_sam.expect("real SEQC2 0x400 read");
        let mq0_line = npe_mapq0_sam.expect("real MAPQ=0 read");
        let (_tp53_start1, tp53_seq_str) = tp53_ref.expect("tp53_r248q REF");
        assert!(!tp53_n_reads.is_empty());

        // --- Part A: `no_passing_reads` MUST stay `BamPreFilter::none()` (`0x400` dup & `MAPQ=0`) ---
        let dir = tempfile::tempdir().unwrap();
        let ref_bytes = tp53_seq_str.as_bytes().to_vec();
        let ref_len = ref_bytes.len();
        let write_single_read_bam = |name: &str, sam_line: &str| -> String {
            let mut cols: Vec<String> = sam_line.split('\t').take(11).map(String::from).collect();
            cols[2] = "chr17".to_string();
            cols[3] = "100".to_string();
            cols[5] = format!("{}M", cols[9].len());
            cols[6] = "*".to_string();
            cols[7] = "0".to_string();
            let sam_txt = format!(
                "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{ref_len}\n{}\n",
                cols.join("\t")
            );
            let mut rdr = noodles::sam::io::Reader::new(std::io::Cursor::new(sam_txt.as_bytes()));
            let hdr = rdr.read_header().unwrap();
            let path = dir.path().join(name);
            let mut bw = noodles::bam::io::Writer::new(std::fs::File::create(&path).unwrap());
            bw.write_header(&hdr).unwrap();
            for res in rdr.records() {
                let rec = res.unwrap();
                bw.write_alignment_record(&hdr, &rec).unwrap();
            }
            bw.try_finish().unwrap();
            let noodles::bam::Index::Bai(bai) = noodles::bam::fs::index(&path).unwrap() else {
                panic!("expected BAI");
            };
            noodles::bam::bai::fs::write(path.with_extension("bam.bai"), &bai).unwrap();
            path.to_string_lossy().into_owned()
        };

        let dup_bam = write_single_read_bam("only_0x400.bam", &dup_line);
        let mq0_bam = write_single_read_bam("only_mapq0.bam", &mq0_line);
        let cfg = crate::config::Config {
            map_qual: Some(10),
            ..crate::config::Config::default()
        };
        assert!(
            !no_passing_reads("chr17", 120, 130, std::slice::from_ref(&dup_bam), &cfg),
            "no_passing_reads must count 0x400 duplicate spanning reads via BamPreFilter::none()"
        );
        assert!(
            !no_passing_reads("chr17", 120, 130, std::slice::from_ref(&mq0_bam), &cfg),
            "no_passing_reads must count MAPQ=0 spanning reads via BamPreFilter::none()"
        );

        let mut ref_for_pp = Reference::new();
        ref_for_pp.loaded_regions.push(LoadedRegion {
            chr: "chr17".to_string(),
            sequence_start: 1,
            sequence_end: ref_len as u32,
        });
        ref_for_pp
            .reference_sequences
            .insert("chr17".to_string(), ref_bytes.clone());
        let reg17 = crate::regions::Region {
            chr: "chr17".to_string(),
            start: Pos1(1),
            end: Pos1(ref_len as u32),
            gene: "TP53".to_string(),
            amplicon: None,
        };
        crate::bam::reset_bam_feed_decode_calls();
        let bams_both = vec![dup_bam, mq0_bam];
        partial_pipeline_inner(
            Some(&bams_both),
            "chr17",
            99,
            250,
            None,
            (None, None),
            &mut ref_for_pp,
            &cfg,
            &reg17,
            &mut crate::javamap::JavaHashMap::new(),
            &mut crate::javamap::JavaHashMap::new(),
            &mut rustc_hash::FxHashMap::default(),
            &mut BTreeMap::new(),
            &mut BTreeMap::new(),
            &mut rustc_hash::FxHashSet::default(),
            150,
        )
        .unwrap();
        assert_eq!(
            crate::bam::bam_feed_decode_calls(),
            0,
            "realign::partial_pipeline_inner must pre-filter 0x400 and MAPQ=0 records undecoded"
        );

        // --- Part B: 8-byte ASCII SWAR `find_mm5_compact` & `find_mm3_compact` parity ---
        fn scalar_mm5_oracle(
            reference: &Reference,
            chr: &str,
            position: i32,
            wupseq: &[u8],
            soft_clips_5_end: &mut BTreeMap<i32, Sclip>,
            fix_n2_scan: bool,
        ) -> MismatchResult {
            let clean_seq2 = strip_markers(wupseq);
            let longmm = 3;
            let mut mismatches = CompactMismatches::default();
            let mut n = 0i32;
            let mut mn = 0i32;
            let mut mcnt = 0;
            let mut mm_buf = [0u8; 3];
            let mut mm_len = 0usize;
            let mut sc5p = CompactScp::default();
            loop {
                let seq_idx = (clean_seq2.len() as i32)
                    .saturating_sub(1)
                    .saturating_sub(n);
                let Some(&c_seq) = usize::try_from(seq_idx)
                    .ok()
                    .and_then(|i| clean_seq2.get(i))
                else {
                    break;
                };
                let Some(ref_pos) = position.checked_sub(n) else {
                    break;
                };
                if let Some(c_ref) = u32::try_from(ref_pos)
                    .ok()
                    .and_then(|p| reference.get_base(chr, p))
                {
                    if c_seq != c_ref && mcnt < longmm {
                        mm_len += 1;
                        let start = mm_buf.len() - mm_len;
                        mm_buf[start] = c_seq;
                        mismatches.push(CompactMismatch::from_slice(&mm_buf[start..], ref_pos, 5));
                        n += 1;
                        mcnt += 1;
                        continue;
                    }
                }
                break;
            }
            if let Some(p_next) = position.checked_add(1) {
                sc5p.push(p_next);
            }
            let mut misp = 0;
            let mut misnt: Option<u8> = None;
            if mm_len == 1 {
                loop {
                    let seq_idx = (clean_seq2.len() as i32)
                        .saturating_sub(1)
                        .saturating_sub(n);
                    let Some(&c_seq) = usize::try_from(seq_idx)
                        .ok()
                        .and_then(|i| clean_seq2.get(i))
                    else {
                        break;
                    };
                    let ref_ch = position
                        .checked_sub(n)
                        .and_then(|p| u32::try_from(p).ok())
                        .and_then(|p| reference.get_base(chr, p));
                    if ref_ch == Some(c_seq) {
                        n += 1;
                        if n != 0 {
                            mn += 1;
                        }
                        continue;
                    }
                    break;
                }
                if mn > 1 {
                    let mut n2 = 0i32;
                    let mut misaligned_mm = None;
                    if fix_n2_scan {
                        let mm2_seq_idx = (clean_seq2.len() as i64) - 1 - i64::from(n);
                        let mm2_pos_opt = position.checked_sub(n);
                        let mm2_base_opt = usize::try_from(mm2_seq_idx)
                            .ok()
                            .and_then(|i| clean_seq2.get(i).copied());
                        if let (Some(mp2), Some(mb2)) = (mm2_pos_opt, mm2_base_opt) {
                            loop {
                                let s_idx = (clean_seq2.len() as i64)
                                    - 1
                                    - i64::from(n)
                                    - 1
                                    - i64::from(n2);
                                let Some(&c_seq2) =
                                    usize::try_from(s_idx).ok().and_then(|i| clean_seq2.get(i))
                                else {
                                    break;
                                };
                                let ref_ch2 = position
                                    .checked_sub(n)
                                    .and_then(|p| p.checked_sub(1))
                                    .and_then(|p| p.checked_sub(n2))
                                    .and_then(|p| u32::try_from(p).ok())
                                    .and_then(|p| reference.get_base(chr, p));
                                if ref_ch2 == Some(c_seq2) {
                                    n2 += 1;
                                } else {
                                    break;
                                }
                            }
                            if n2 > 2 {
                                misaligned_mm = Some((mp2, mb2));
                            }
                        }
                    }
                    if let Some((mp2, mb2)) = misaligned_mm {
                        misp = mp2;
                        misnt = Some(mb2);
                        if let Some(tp) = position.checked_sub(n).and_then(|p| p.checked_sub(n2)) {
                            sc5p.push(tp);
                            if let Some(sc) = soft_clips_5_end.get_mut(&tp) {
                                sc.used = true;
                            }
                        }
                        mn = mn.saturating_add(n2);
                    } else if let Some(tp) = position.checked_sub(n) {
                        sc5p.push(tp);
                        if let Some(sc) = soft_clips_5_end.get_mut(&tp) {
                            sc.used = true;
                        }
                    }
                }
            }
            CompactMismatchResult {
                mismatches,
                scp: sc5p,
                nm: mn,
                misp,
                misnt,
            }
            .into_mismatch_result()
        }

        fn scalar_mm3_oracle(
            reference: &Reference,
            chr: &str,
            p: i32,
            sanpseq: &[u8],
            soft_clips_3_end: &mut BTreeMap<i32, Sclip>,
        ) -> MismatchResult {
            let clean_seq2 = strip_markers(sanpseq);
            let longmm = 3;
            let mut mismatches = CompactMismatches::default();
            let mut n = 0usize;
            let mut mn = 0i32;
            let mut mcnt = 0;
            let mut sc3p = CompactScp::default();
            let mut mm_buf = [0u8; 4];
            let mut mm_len = 0usize;
            while let Some(&c_seq) = clean_seq2.get(n) {
                let ref_ch = i32::try_from(n)
                    .ok()
                    .and_then(|ni| p.checked_add(ni))
                    .and_then(|pos| u32::try_from(pos).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                if ref_ch == Some(c_seq) {
                    n += 1;
                    continue;
                }
                break;
            }
            let tbp_opt = i32::try_from(n).ok().and_then(|ni| p.checked_add(ni));
            if let Some(tbp) = tbp_opt {
                sc3p.push(tbp);
            }
            while mcnt <= longmm {
                let (Some(&c_seq), Some(tbp)) = (clean_seq2.get(n), tbp_opt) else {
                    break;
                };
                let ref_ch = i32::try_from(n)
                    .ok()
                    .and_then(|ni| p.checked_add(ni))
                    .and_then(|pos| u32::try_from(pos).ok())
                    .and_then(|pos| reference.get_base(chr, pos));
                if let Some(c_ref) = ref_ch {
                    if c_ref != c_seq {
                        mm_buf[mm_len] = c_seq;
                        mm_len += 1;
                        mismatches.push(CompactMismatch::from_slice(&mm_buf[..mm_len], tbp, 3));
                        n += 1;
                        mcnt += 1;
                        continue;
                    }
                }
                break;
            }
            let mut misp = 0;
            let mut misnt = None;
            if mm_len == 1 {
                while let Some(&c_seq) = clean_seq2.get(n) {
                    let ref_ch = i32::try_from(n)
                        .ok()
                        .and_then(|ni| p.checked_add(ni))
                        .and_then(|pos| u32::try_from(pos).ok())
                        .and_then(|pos| reference.get_base(chr, pos));
                    if ref_ch == Some(c_seq) {
                        n += 1;
                        if n != 0 {
                            mn += 1;
                        }
                        continue;
                    }
                    break;
                }
                if mn > 1 {
                    let mut n2 = 0i32;
                    while let Some(&c_seq) = usize::try_from(n2)
                        .ok()
                        .and_then(|n2u| n.checked_add(n2u))
                        .and_then(|idx| idx.checked_add(1))
                        .and_then(|idx| clean_seq2.get(idx))
                    {
                        let ref_ch = i32::try_from(n)
                            .ok()
                            .and_then(|ni| p.checked_add(ni))
                            .and_then(|pos| pos.checked_add(1))
                            .and_then(|pos| pos.checked_add(n2))
                            .and_then(|pos| u32::try_from(pos).ok())
                            .and_then(|pos| reference.get_base(chr, pos));
                        if ref_ch == Some(c_seq) {
                            n2 += 1;
                            continue;
                        }
                        break;
                    }
                    if n2 > 2
                        && usize::try_from(n2)
                            .ok()
                            .and_then(|n2u| n.checked_add(n2u))
                            .and_then(|idx| idx.checked_add(1))
                            .is_some_and(|idx| idx < clean_seq2.len())
                    {
                        if let Some(bp) = i32::try_from(n).ok().and_then(|ni| p.checked_add(ni)) {
                            misp = bp;
                            misnt = clean_seq2.get(n).copied();
                            if let Some(tp) = bp.checked_add(n2) {
                                sc3p.push(tp);
                                if let Some(sc) = soft_clips_3_end.get_mut(&tp) {
                                    sc.used = true;
                                }
                            }
                        }
                        mn = mn.saturating_add(n2);
                    } else if let Some(tp) = i32::try_from(n).ok().and_then(|ni| p.checked_add(ni))
                    {
                        sc3p.push(tp);
                        if let Some(sc) = soft_clips_3_end.get_mut(&tp) {
                            sc.used = true;
                        }
                    }
                }
            }
            CompactMismatchResult {
                mismatches,
                scp: sc3p,
                nm: mn,
                misp,
                misnt,
            }
            .into_mismatch_result()
        }

        let flip_base = |b: u8| -> u8 {
            match b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            }
        };

        // 1. All 8 byte lanes (`0..8`) + `< 8` + multi-word (`8..=33`) inside `primary_region_slice`,
        //    asserting `0` calls to `Reference::get_base`!
        for run_len in [
            0usize, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 23, 24, 31,
        ] {
            for run2_len in [0usize, 2, 3, 7, 8, 11, 16, 19] {
                // Reverse (`find_mm5_compact`) anchored at 1-based pos 260 on real TP53 chr17 slice:
                let anchor5 = 260usize; // 1-based
                let total5 = 1 + run_len + 1 + run2_len + 1;
                let start0 = anchor5 - total5;
                let mut seq5 = ref_bytes[start0..anchor5].to_vec();
                let last = seq5.len() - 1;
                seq5[last] = flip_base(seq5[last]); // 1st mismatch -> mm_len == 1
                let stop1 = last - 1 - run_len;
                seq5[stop1] = flip_base(seq5[stop1]); // terminates `mn` at exact `run_len`
                let stop2 = stop1 - 1 - run2_len;
                seq5[stop2] = flip_base(seq5[stop2]); // terminates `n2` at exact `run2_len`

                for fix_n2 in [false, true] {
                    let mut sc_exp = BTreeMap::new();
                    let mut sc_got = BTreeMap::new();
                    for p_sc in 200..=265 {
                        sc_exp.insert(p_sc, Sclip::new());
                        sc_got.insert(p_sc, Sclip::new());
                    }
                    let exp = scalar_mm5_oracle(
                        &ref_for_pp,
                        "chr17",
                        anchor5 as i32,
                        &seq5,
                        &mut sc_exp,
                        fix_n2,
                    );
                    crate::reference::reset_get_base_calls();
                    let got = find_mm5_compact(
                        &ref_for_pp,
                        "chr17",
                        anchor5 as i32,
                        &seq5,
                        &mut sc_got,
                        fix_n2,
                    )
                    .into_mismatch_result();
                    assert_eq!(
                        crate::reference::get_base_calls(),
                        0,
                        "find_mm5_compact inside primary_region_slice must make 0 get_base calls (run={run_len}, run2={run2_len})"
                    );
                    assert_eq!(
                        (got.mismatches, got.scp, got.nm, got.misp, got.misnt),
                        (exp.mismatches, exp.scp, exp.nm, exp.misp, exp.misnt)
                    );
                    for (k, v) in &sc_exp {
                        assert_eq!(sc_got[k].used, v.used);
                    }
                }

                // Forward (`find_mm3_compact`) anchored at 1-based pos 200 on real TP53 chr17 slice:
                for pre_len in [0usize, 1, 7, 8, 9, 15, 16, 17] {
                    let p3 = 200usize; // 1-based -> 0-based 199
                    let total3 = pre_len + 1 + run_len + 1 + run2_len + 1;
                    let mut seq3 = ref_bytes[(p3 - 1)..(p3 - 1 + total3)].to_vec();
                    seq3[pre_len] = flip_base(seq3[pre_len]); // 1st mismatch -> mm_len == 1
                    let stop1_3 = pre_len + 1 + run_len;
                    seq3[stop1_3] = flip_base(seq3[stop1_3]); // terminates `mn` at exact `run_len`
                    let stop2_3 = stop1_3 + 1 + run2_len;
                    seq3[stop2_3] = flip_base(seq3[stop2_3]); // terminates `n2` at exact `run2_len`

                    let mut sc3_exp = BTreeMap::new();
                    let mut sc3_got = BTreeMap::new();
                    for p_sc in 200..=320 {
                        sc3_exp.insert(p_sc, Sclip::new());
                        sc3_got.insert(p_sc, Sclip::new());
                    }
                    let exp3 =
                        scalar_mm3_oracle(&ref_for_pp, "chr17", p3 as i32, &seq3, &mut sc3_exp);
                    crate::reference::reset_get_base_calls();
                    let got3 = find_mm3(&ref_for_pp, "chr17", p3 as i32, &seq3, &mut sc3_got);
                    assert_eq!(
                        crate::reference::get_base_calls(),
                        0,
                        "find_mm3_compact inside primary_region_slice must make 0 get_base calls (pre={pre_len}, run={run_len}, run2={run2_len})"
                    );
                    assert_eq!(
                        (got3.mismatches, got3.scp, got3.nm, got3.misp, got3.misnt),
                        (exp3.mismatches, exp3.scp, exp3.nm, exp3.misp, exp3.misnt)
                    );
                    for (k, v) in &sc3_exp {
                        assert_eq!(sc3_got[k].used, v.used);
                    }
                }
            }
        }

        // 2. Overhang fallback across `primary_region_slice` into secondary `LoadedRegion`s (5' & 3'):
        let mut split_ref = Reference::new();
        // Primary region covers 201..=300; secondary regions cover 101..=200 (5') and 301..=400 (3')!
        split_ref.loaded_regions.push(LoadedRegion {
            chr: "chr17".to_string(),
            sequence_start: 201,
            sequence_end: 300,
        });
        split_ref
            .reference_sequences
            .insert("chr17".to_string(), ref_bytes[200..300].to_vec());
        split_ref.loaded_regions.push(LoadedRegion {
            chr: "chr17".to_string(),
            sequence_start: 101,
            sequence_end: 200,
        });
        split_ref
            .region_sequences
            .push(ref_bytes[100..200].to_vec());
        split_ref.loaded_regions.push(LoadedRegion {
            chr: "chr17".to_string(),
            sequence_start: 301,
            sequence_end: 400,
        });
        split_ref
            .region_sequences
            .push(ref_bytes[300..400].to_vec());

        // 5' overhang crossing 201 -> 200 into secondary region (25 bp match crossing seam at 201):
        let mut seq5_ov = ref_bytes[185..215].to_vec(); // 1-based 186..=215
        let last_ov = seq5_ov.len() - 1;
        seq5_ov[last_ov] = flip_base(seq5_ov[last_ov]);
        seq5_ov[3] = flip_base(seq5_ov[3]);
        let exp5_ov = scalar_mm5_oracle(
            &split_ref,
            "chr17",
            215,
            &seq5_ov,
            &mut BTreeMap::new(),
            true,
        );
        let got5_ov = find_mm5_compact(
            &split_ref,
            "chr17",
            215,
            &seq5_ov,
            &mut BTreeMap::new(),
            true,
        )
        .into_mismatch_result();
        assert_eq!(
            (got5_ov.nm, got5_ov.scp, got5_ov.misp, got5_ov.misnt),
            (exp5_ov.nm, exp5_ov.scp, exp5_ov.misp, exp5_ov.misnt)
        );

        // 3' overhang crossing 300 -> 301 into secondary region:
        let mut seq3_ov = ref_bytes[289..325].to_vec(); // 1-based 290..=325
        seq3_ov[4] = flip_base(seq3_ov[4]);
        seq3_ov[28] = flip_base(seq3_ov[28]);
        let exp3_ov = scalar_mm3_oracle(&split_ref, "chr17", 290, &seq3_ov, &mut BTreeMap::new());
        let got3_ov = find_mm3(&split_ref, "chr17", 290, &seq3_ov, &mut BTreeMap::new());
        assert_eq!(
            (got3_ov.nm, got3_ov.scp, got3_ov.misp, got3_ov.misnt),
            (exp3_ov.nm, exp3_ov.scp, exp3_ov.misp, exp3_ov.misnt)
        );

        // 3. 16-symbol NC-IUB/IUPAC exact byte equality (`'N'=='N'`, `'R'=='R'`, `'R'!='N'`)
        //    on real `'N'`-bearing SRR6109255 TP53 consensus read:
        let real_n_read = &tp53_n_reads[0];
        let n_pos_in_read = real_n_read.iter().position(|&b| b == b'N').unwrap();
        let win_start = n_pos_in_read.saturating_sub(12);
        let win_end = (win_start + 28).min(real_n_read.len());
        let real_win = &real_n_read[win_start..win_end];
        let local_n = n_pos_in_read - win_start;

        // Reference has matching `'N'` at `local_n` and `'R'` at `local_n + 2`:
        let mut iupac_ref_seq = real_win.to_vec();
        if local_n + 2 < iupac_ref_seq.len() {
            iupac_ref_seq[local_n + 2] = b'R';
        }
        let mut iupac_ref = Reference::new();
        iupac_ref.loaded_regions.push(LoadedRegion {
            chr: "chr17".to_string(),
            sequence_start: 1,
            sequence_end: iupac_ref_seq.len() as u32,
        });
        iupac_ref
            .reference_sequences
            .insert("chr17".to_string(), iupac_ref_seq.clone());

        // (a) `'N' == 'N'` and `'R' == 'R'` advance SWAR match run across the 8-byte lane:
        let mut q_match_iupac = iupac_ref_seq.clone();
        q_match_iupac[0] = flip_base(q_match_iupac[0]); // single 5' mismatch at pos 1 -> mm3 scans rest!
        let exp_iupac_eq =
            scalar_mm3_oracle(&iupac_ref, "chr17", 1, &q_match_iupac, &mut BTreeMap::new());
        let got_iupac_eq = find_mm3(&iupac_ref, "chr17", 1, &q_match_iupac, &mut BTreeMap::new());
        assert_eq!(got_iupac_eq.nm, (q_match_iupac.len() - 1) as i32);
        assert_eq!(got_iupac_eq.nm, exp_iupac_eq.nm);

        // (b) `'N'` in read vs `'R'` in reference MUST mismatch (`'R' != 'N'`):
        let mut q_r_vs_n = iupac_ref_seq.clone();
        q_r_vs_n[0] = flip_base(q_r_vs_n[0]);
        if local_n + 2 < q_r_vs_n.len() {
            q_r_vs_n[local_n + 2] = b'N'; // 'N' vs 'R' in ref -> must stop at `local_n + 2`!
        }
        let exp_iupac_ne =
            scalar_mm3_oracle(&iupac_ref, "chr17", 1, &q_r_vs_n, &mut BTreeMap::new());
        let got_iupac_ne = find_mm3(&iupac_ref, "chr17", 1, &q_r_vs_n, &mut BTreeMap::new());
        assert_eq!(got_iupac_ne.nm, exp_iupac_ne.nm);
        assert_eq!(got_iupac_ne.scp, exp_iupac_ne.scp);

        // --- Part C: `partial_pipeline_split_aware` `Pos0`/`Pos1` boundary (`sub_lo == req_lo`,
        //     `tts == tte`, `Err` non-poisoning), unconditional `Some((sub_lo, sub_hi))` bounds,
        //     and `[orig_start, orig_end]` parent-BED clamping ---
        let write_tp53_read_at = |name: &str, start1: usize, len: usize| -> String {
            let mut cols: Vec<String> = mq0_line.split('\t').take(11).map(String::from).collect();
            cols[2] = "chr17".to_string();
            cols[3] = start1.to_string();
            cols[4] = "60".to_string();
            cols[5] = format!("{len}M");
            cols[6] = "*".to_string();
            cols[7] = "0".to_string();
            cols[9] = String::from_utf8(ref_bytes[(start1 - 1)..(start1 - 1 + len)].to_vec())
                .expect("ascii ref");
            cols[10] = cols[10].chars().cycle().take(len).collect();
            let sam_txt = format!(
                "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{ref_len}\n{}\n",
                cols.join("\t")
            );
            let mut rdr = noodles::sam::io::Reader::new(std::io::Cursor::new(sam_txt.as_bytes()));
            let hdr = rdr.read_header().unwrap();
            let path = dir.path().join(name);
            let mut bw = noodles::bam::io::Writer::new(std::fs::File::create(&path).unwrap());
            bw.write_header(&hdr).unwrap();
            for res in rdr.records() {
                let rec = res.unwrap();
                bw.write_alignment_record(&hdr, &rec).unwrap();
            }
            bw.try_finish().unwrap();
            let noodles::bam::Index::Bai(bai) = noodles::bam::fs::index(&path).unwrap() else {
                panic!("expected BAI");
            };
            noodles::bam::bai::fs::write(path.with_extension("bam.bai"), &bai).unwrap();
            path.to_string_lossy().into_owned()
        };

        // Read spanning 1-based `101..=200` (ending at exact `sub_lo = 200`):
        let end200_bam = write_tp53_read_at("tp53_end_at_200.bam", 101, 100);
        let tile_reg = crate::regions::Region {
            chr: "chr17".to_string(),
            start: Pos1(1),
            end: Pos1(190),
            gene: "TP53".to_string(),
            amplicon: None,
        };
        let cfg_include_n = crate::config::Config {
            include_n: true,
            ..crate::config::Config::default()
        };

        // 1) Missing BAM (`Err`) must NOT poison `piled_split_overhang_spans`:
        let mut spans_err = Vec::new();
        let missing_bam = vec![dir
            .path()
            .join("does_not_exist.bam")
            .to_string_lossy()
            .into_owned()];
        partial_pipeline_split_aware(
            (Some(Pos1(1)), Some(Pos1(300))),
            &mut spans_err,
            Some(&missing_bam),
            "chr17",
            200,
            220,
            &mut ref_for_pp,
            &cfg_include_n,
            &tile_reg,
            &mut crate::javamap::JavaHashMap::new(),
            &mut crate::javamap::JavaHashMap::new(),
            &mut rustc_hash::FxHashMap::default(),
            &mut BTreeMap::new(),
            &mut BTreeMap::new(),
            &mut rustc_hash::FxHashSet::default(),
            100,
        );
        assert!(
            spans_err.is_empty(),
            "failed partial_pipeline_inner must not poison piled_split_overhang_spans, got {spans_err:?}"
        );

        // 2) Single-point `tts == tte == 200` must query 1-based `[200, 200]` (`Pos0(199)..Pos0(200)`):
        let mut spans_pt = Vec::new();
        let mut cov_pt = rustc_hash::FxHashMap::default();
        partial_pipeline_split_aware(
            (Some(Pos1(1)), Some(Pos1(300))),
            &mut spans_pt,
            Some(std::slice::from_ref(&end200_bam)),
            "chr17",
            200,
            200,
            &mut ref_for_pp,
            &cfg_include_n,
            &tile_reg,
            &mut crate::javamap::JavaHashMap::new(),
            &mut crate::javamap::JavaHashMap::new(),
            &mut cov_pt,
            &mut BTreeMap::new(),
            &mut BTreeMap::new(),
            &mut rustc_hash::FxHashSet::default(),
            100,
        );
        assert_eq!(
            cov_pt.get(&200).copied(),
            Some(1),
            "tts == tte == 200 must cover 1-based pos 200 on read 101..=200"
        );
        assert!(
            !cov_pt.contains_key(&199) && !cov_pt.contains_key(&185),
            "first-call Some((sub_lo, sub_hi)) bounds must block include_n ref_coverage leak outside [200, 200], got {cov_pt:?}"
        );

        // 3) Call 1 (`200..=220`) followed by overlapping Call 2 (`191..=210`) + straddling `orig_end = 225`:
        let span240_bam = write_tp53_read_at("tp53_180_240.bam", 180, 61); // 1-based 180..=240
        let both_tp53 = vec![end200_bam, span240_bam];
        let mut spans_seq = Vec::new();
        let mut cov_seq = rustc_hash::FxHashMap::default();
        partial_pipeline_split_aware(
            (Some(Pos1(1)), Some(Pos1(225))),
            &mut spans_seq,
            Some(&both_tp53),
            "chr17",
            200,
            235,
            &mut ref_for_pp,
            &cfg_include_n,
            &tile_reg,
            &mut crate::javamap::JavaHashMap::new(),
            &mut crate::javamap::JavaHashMap::new(),
            &mut cov_seq,
            &mut BTreeMap::new(),
            &mut BTreeMap::new(),
            &mut rustc_hash::FxHashSet::default(),
            100,
        );
        assert_eq!(
            spans_seq,
            vec![(200, 225)],
            "piled_split_overhang_spans must clamp strictly to [orig_start, orig_end] (200..=225)"
        );
        partial_pipeline_split_aware(
            (Some(Pos1(1)), Some(Pos1(225))),
            &mut spans_seq,
            Some(&both_tp53),
            "chr17",
            191,
            210,
            &mut ref_for_pp,
            &cfg_include_n,
            &tile_reg,
            &mut crate::javamap::JavaHashMap::new(),
            &mut crate::javamap::JavaHashMap::new(),
            &mut cov_seq,
            &mut BTreeMap::new(),
            &mut BTreeMap::new(),
            &mut rustc_hash::FxHashSet::default(),
            100,
        );
        assert_eq!(spans_seq, vec![(191, 225)]);
        // At pos 200, BOTH `101..=200` and `180..=240` cover pos 200 -> exact 1x sum == 2!
        assert_eq!(
            cov_seq.get(&200).copied(),
            Some(2),
            "pos 200 must include read 101..=200 from Call 1 without skip or double-pile"
        );
        // At pos 195, BOTH reads cover 195 -> exact 1x sum == 2 (not 4 from first-call leak)!
        assert_eq!(
            cov_seq.get(&195).copied(),
            Some(2),
            "pos 195 must not be double-counted across Call 1 and Call 2"
        );
    }

    /// Finding 6: `realignlgins30` `p5 > p3` complex-deletion branch must keep Java's negative
    /// `p3 - p5` key. Ports `VariationRealigner.java:1478-1481`
    /// (`ins = (p3 - p5) + "^" + ins`, `bi = p3`): with `p3 = 100`, `p5 = 130` the reference span
    /// `joinRef(ref, 100, 129)` is 30 bp while the stitched insertion is 16 bp, so
    /// `tmp.length() > ins.length()` and the key must be `-30^...`, never `0^...`.
    #[test]
    fn lgins30_deletion_branch_keeps_negative_key() {
        let ref_len = 400usize;
        let motif = b"ACGTACGTAGCTAGCTTGCAACGTTAGCATGC";
        let ref_seq: Vec<u8> = (0..ref_len).map(|i| motif[i % motif.len()]).collect();
        let mut reference = Reference::new();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: ref_len as u32,
        });
        reference.region_sequences.push(ref_seq);
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(ref_len as u32),
            gene: String::new(),
            amplicon: None,
        };
        let config = crate::config::Config::default();

        // `find_35_match` pairs seq5 = reverse(seq3) perfectly at i = 0, j = 1
        // (score 16, matched_3_end = 1, matched_5_end = 0), so smscore = 8 and
        // ins = seq3[0..8] + reverse(seq5[0..8]) = "ACGTACGTACGTACGT" (16 bp).
        let seq3 = b"ACGTACGTACGTACGT".to_vec();
        let seq5 = reverse(&seq3);
        let mk = |seq: &[u8], cnt: i32| {
            let mut sc = Sclip::new();
            sc.variation.cnt = cnt;
            sc.sequence = Some(seq.to_vec());
            sc
        };
        let mut sc5 = BTreeMap::new();
        sc5.insert(130, mk(&seq5, 6));
        let mut sc3 = BTreeMap::new();
        sc3.insert(100, mk(&seq3, 6));

        let mut non_ins = crate::javamap::JavaHashMap::new();
        let mut ins = crate::javamap::JavaHashMap::new();
        let mut cov = rustc_hash::FxHashMap::default();
        realignlgins30(
            None,
            &mut reference,
            "chr1",
            ref_len as u32,
            &region,
            &config,
            &mut non_ins,
            &mut ins,
            &mut cov,
            &mut sc5,
            &mut sc3,
            150,
        );

        let entry = non_ins
            .get(&100)
            .expect("p5 > p3 deletion branch anchors at bi = p3 = 100");
        assert!(
            entry.map.get("-30^ACGTACGTACGTACGT").is_some(),
            "p3 - p5 must stay negative like Java: expected '-30^ACGTACGTACGTACGT', got {:?}",
            entry.map.keys().collect::<Vec<_>>()
        );
        assert!(
            entry.map.get("0^ACGTACGTACGTACGT").is_none(),
            "saturating_sub collapses the sign and must not produce '0^...'"
        );
    }

    /// Finding 7: the mate-window query must start at the 0-based coordinate of 1-based `tts`
    /// (`Pos0(tts - 1)`), matching htsjdk `SamView.queryOverlapping(chr, tts, tte)` which is
    /// 1-based inclusive. Real read `A00733:738:HV5TMDSX7:1:1264:2040:10222`
    /// (`chr1:1742907`, `151M`, `NM:i:0`) from the NIST GIAB HG008 slice ends exactly at
    /// `tts = 1743057`; querying from `Pos0(1743057)` drops it, so its base at `tts` is never piled.
    #[test]
    fn mate_window_includes_read_ending_at_tts() {
        use noodles::sam::alignment::io::Write as _;

        // Perfect-match read (NM:i:0, MD:Z:151), so the read's own bases ARE the reference
        // over its 151 bp alignment span.
        let read_seq = b"AAGGGTCAGGTGGACTAACTTGGCTAAATGAAGAATTCTGTTTCACCAAAGTACACTACAAAGTGGGCCAGGCGCAGTGGCTCATGCCTGTAATCCTAGCACTTTGGGAGGCCAAGGTGGGCGGATCACTTGAGGTCGGGAGCTCGAGACC";
        let read_start_1based = 1_742_907;
        let read_end_1based = read_start_1based + 151 - 1; // 1743057
        assert_eq!(read_seq.len(), 151);

        let dir = tempfile::tempdir().unwrap();
        let sam_txt = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1744000\n\
             A00733:738:HV5TMDSX7:1:1264:2040:10222\t163\tchr1\t{read_start_1based}\t60\t151M\t=\t1743117\t361\t{}\t{}\n",
            String::from_utf8_lossy(read_seq),
            "I".repeat(151)
        );
        let mut rdr = noodles::sam::io::Reader::new(std::io::Cursor::new(sam_txt.as_bytes()));
        let hdr = rdr.read_header().unwrap();
        let bam_path = dir.path().join("hg008_read_ending_at_tts.bam");
        let mut bw = noodles::bam::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
        bw.write_header(&hdr).unwrap();
        for res in rdr.records() {
            let rec = res.unwrap();
            bw.write_alignment_record(&hdr, &rec).unwrap();
        }
        bw.try_finish().unwrap();
        let noodles::bam::Index::Bai(bai) = noodles::bam::fs::index(&bam_path).unwrap() else {
            panic!("expected BAI");
        };
        noodles::bam::bai::fs::write(bam_path.with_extension("bam.bai"), &bai).unwrap();
        let bams = vec![bam_path.to_string_lossy().into_owned()];

        let mut reference = Reference::new();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: read_start_1based as u32,
            sequence_end: read_end_1based as u32,
        });
        reference.region_sequences.push(read_seq.to_vec());
        reference
            .reference_sequences
            .insert("chr1".to_string(), read_seq.to_vec());
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(read_start_1based as u32),
            end: Pos1(read_end_1based as u32 + 100),
            gene: String::new(),
            amplicon: None,
        };
        let config = crate::config::Config::default();
        let mut cov = rustc_hash::FxHashMap::default();
        partial_pipeline_inner(
            Some(&bams),
            "chr1",
            read_end_1based,
            read_end_1based + 43,
            None,
            (None, None),
            &mut reference,
            &config,
            &region,
            &mut crate::javamap::JavaHashMap::new(),
            &mut crate::javamap::JavaHashMap::new(),
            &mut cov,
            &mut BTreeMap::new(),
            &mut BTreeMap::new(),
            &mut rustc_hash::FxHashSet::default(),
            150,
        )
        .unwrap();
        assert!(
            cov.get(&read_end_1based).copied().unwrap_or(0) >= 1,
            "read ending exactly at 1-based tts must be queried and piled at tts, got cov[{}] = {:?}",
            read_end_1based,
            cov.get(&read_end_1based)
        );
    }

    /// Finding 20: `realignlgdel` must reset `svcov` before the 3' loop
    /// (ports `VariationRealigner.java:1201 svcov = 0;`). A 5' clip that marks an SV
    /// leaves `svcov > 0`; a weak 3' clip (`cnt == min_reads`, no SV support) must then
    /// remove a pre-existing SV entry at its breakpoint. Without the reset the stale
    /// `svcov` suppresses `VariationMap::remove_sv`.
    #[test]
    fn svcov_resets_before_3prime_phase() {
        let ref_len = 1000usize;
        // Deterministic xorshift64 reference: aperiodic so `find_bp` cannot lock onto a
        // periodic motif across the 5' clip window.
        let mut state: u64 = 0x2545_F491_4F6C_DD1D;
        let mut next_base = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize]
        };
        let ref_seq: Vec<u8> = (0..ref_len).map(|_| next_base()).collect();
        let mut reference = Reference::new();
        reference.loaded_regions.push(LoadedRegion {
            chr: "chr1".to_string(),
            sequence_start: 1,
            sequence_end: ref_len as u32,
        });
        reference.region_sequences.push(ref_seq.clone());
        reference
            .reference_sequences
            .insert("chr1".to_string(), ref_seq.clone());

        // 5' clip: find_bp fails (> indel_size away) but find_match succeeds at ref[130..150],
        // so mark_sv runs and matches the pre-seeded `svfdel` SV -> svcov > 0.
        let p5 = 300;
        let match_lo = 130usize; // 0-based offset; 1-based 131
        let seq5: Vec<u8> = ref_seq[match_lo..match_lo + 20]
            .iter()
            .rev()
            .copied()
            .collect();
        // find_match reverses the 5' consensus back to ref[130..150] and derives
        // bp = seed_start_1based + len - 1 = 131 + 20 - 1 = 150, then the caller does bp += 1.
        reference.seed.insert(
            ref_seq[match_lo..match_lo + 17].to_vec(),
            vec![match_lo as u32 + 1],
        );

        let mut sc5 = Sclip::new();
        sc5.variation.cnt = 5;
        sc5.sequence = Some(seq5);
        let mut soft_clips_5_end = BTreeMap::new();
        soft_clips_5_end.insert(p5, sc5);

        // 3' clip: exact reference match at p3 + 5 so find_bp succeeds (bp = p3 + 5) and the
        // weak clip reaches the removal check with cnt == min_reads.
        let p3: i32 = 500;
        let p3u = p3 as usize;
        let mut sc3 = Sclip::new();
        sc3.variation.cnt = 2; // == Config::default().min_reads
        sc3.sequence = Some(ref_seq[p3u + 5..p3u + 25].to_vec());
        let mut soft_clips_3_end = BTreeMap::new();
        soft_clips_3_end.insert(p3, sc3);

        // SV supporting the 5' clip's mark_sv(bp = 151, p = 300) overlap test.
        let mut sv = Sclip::new();
        sv.start = 200;
        sv.mstart = 250;
        sv.end = 280;
        sv.mend = 250;
        sv.variation.cnt = 5;
        let mut svfdel = vec![sv];
        let mut svrdel = Vec::new();

        // Pre-existing SV entry at the 3' breakpoint (bp = p3 after `bp = p`).
        let mut non_ins = crate::javamap::JavaHashMap::new();
        crate::variations::VariationMap::get_sv(&mut non_ins, p3);

        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(900),
            gene: String::new(),
            amplicon: None,
        };
        let config = crate::config::Config::default();
        realignlgdel(
            None,
            &mut reference,
            "chr1",
            ref_len as u32,
            &region,
            &config,
            &mut non_ins,
            &mut crate::javamap::JavaHashMap::new(),
            &mut rustc_hash::FxHashMap::default(),
            &mut soft_clips_5_end,
            &mut soft_clips_3_end,
            150,
            &mut svfdel,
            &mut svrdel,
            &mut rustc_hash::FxHashSet::default(),
        );
        assert!(
            svfdel[0].used,
            "5' phase must have run mark_sv and matched the SV, leaving svcov > 0"
        );
        assert!(
            non_ins.get(&p3).is_none_or(|e| e.sv.is_none()),
            "svcov must reset before the 3' loop: weak 3' clip must remove the SV entry at {p3}"
        );
    }

    /// Real-data provenance (Issue #246, Switch #58):
    /// 1) `HG002.chr20.bam` `chr20:10020969` (`GRCh38_GIABv3.fasta` `chr20:10020964-10020972 = GGATTCTTT`):
    ///    `D00360:96:H2YLYBCXX:1:1108:2120:43490` (`2x 1S248M "A"`) + `HISEQ1:93:H2YHMBCXX:1:1110:9946:2834`
    ///    (`1x 4S246M "ATTA"`, `pmean = 6 <= 5*3`) -> preserved by v1.3-first primary pass.
    /// 2) `SEQC2 HCC1395.bam` `chr12:7156875` (`GRCh38.d1.vd1.fa` `chr12:7156872-7156885 = TCCCGGAGCCCCAA`):
    ///    `SRR7890879.16926032` (`147M3S "AGC"`, discordant `'C'` vs ref `'G'` at `+2`) in a `1/3` (`33.3% >= 20%`)
    ///    tail cluster -> rejected by Switch #58 `< 20%` minority-tail gate.
    /// 3) `HG008-T.slice.bam` `chr1:173328578` (`GRCh38_GIABv3.fasta` `chr1:173328575-173328588 = AAACCCTAGATGAT`):
    ///    low-Q homopolymer clips `130M21S`, `126M25S`, `7S130M14S`, `37M114S` (`pmean = 174 > 5*4`) ->
    ///    rejected by Switch #58 `pmean <= 5.0 * cnt` gate even when `sclip.nt` shrinks to `<= 5 bp`.
    /// 4) `HG008-T.slice.bam` `chr1:215924619` (`GRCh38_GIABv3.fasta` `chr1:215924616-215924630 = TTTAAGCTTAAAGTT`):
    ///    `adjust_mnp` keeps full `seq` for `is_match_ref` (never truncating to `eff_seq`), rejecting
    ///    a discordant tail past `mnt_len = 3` (`AAG>TAA`).
    #[test]
    fn issue246_switch58_four_real_loci_regression() {
        let mk_ref = |chr: &str, start_1: u32, seq: &[u8]| -> Reference {
            let mut r = Reference::new();
            r.loaded_regions.push(LoadedRegion {
                chr: chr.to_string(),
                sequence_start: start_1,
                sequence_end: start_1 + seq.len() as u32 - 1,
            });
            r.region_sequences.push(seq.to_vec());
            r
        };
        let add_nt = |sc: &mut Sclip, pos: i32, base: u8, cnt: i32, q: f64| {
            let mut v = Variation::new();
            v.cnt = cnt;
            v.qmean = q * f64::from(cnt);
            sc.seq.entry(pos).or_default().insert(base, v);
            sc.nt.entry(pos).or_default().insert(base, cnt);
        };
        let mut cfg = crate::config::Config::default();
        cfg.compat = crate::config::COMPAT_OFF;

        // 1) HG002 chr20:10020969 C>A: 2x 1S "A" + 1x 4S "ATTA" (5'-end at 10020970)
        let ref_hg002 = mk_ref("chr20", 10_020_964, b"GGATTCTTT");
        let mut sc5 = Sclip::new();
        sc5.variation.cnt = 3;
        sc5.variation.pmean = 6.0;
        sc5.variation.qmean = 99.0;
        add_nt(&mut sc5, 0, b'A', 3, 33.0);
        add_nt(&mut sc5, 1, b'T', 1, 35.0);
        add_nt(&mut sc5, 2, b'T', 1, 35.0);
        add_nt(&mut sc5, 3, b'A', 1, 35.0);
        let mut vd1 = crate::variations::VariationData::new();
        vd1.soft_clips_5_end.insert(10_020_970, sc5);
        crate::variations::get_variation(&mut vd1.non_insertion_variants, 10_020_969, "A").cnt = 2;
        adj_snv(&ref_hg002, "chr20", &cfg, &mut vd1);
        assert!(
            vd1.soft_clips_5_end[&10_020_970].used,
            "HG002 chr20:10020969: valid v1.3 2x1S+1x4S ATTA must remain rescued"
        );

        // 2) SEQC2 chr12:7156875 C>A: 2x 2S "AG" + 1x 3S "AGC" (33.3% tail >= 20%)
        let ref_seqc2 = mk_ref("chr12", 7_156_872, b"TCCCGGAGCCCCAA");
        let mut sc3_seqc2 = Sclip::new();
        sc3_seqc2.variation.cnt = 3;
        sc3_seqc2.variation.pmean = 7.0;
        sc3_seqc2.variation.qmean = 96.0;
        add_nt(&mut sc3_seqc2, 0, b'A', 3, 32.0);
        add_nt(&mut sc3_seqc2, 1, b'G', 3, 32.0);
        add_nt(&mut sc3_seqc2, 2, b'C', 1, 32.0);
        let mut vd2 = crate::variations::VariationData::new();
        vd2.soft_clips_3_end.insert(7_156_875, sc3_seqc2);
        crate::variations::get_variation(&mut vd2.non_insertion_variants, 7_156_875, "A").cnt = 2;
        adj_snv(&ref_seqc2, "chr12", &cfg, &mut vd2);
        assert!(
            !vd2.soft_clips_3_end[&7_156_875].used,
            "SEQC2 chr12:7156875: 33.3% discordant tail must be rejected"
        );

        // 3) HG008 chr1:173328578 C>A: seq.len() = 8 > 5 misses v1.3 primary pass, passes <20% tail
        //    (1/6 = 16.7%) and keep = 3, rejected specifically by pmean = 174 > 5*6 in Switch #58 fallback.
        let ref_hg008_a = mk_ref("chr1", 173_328_575, b"AAACCCTAGATGAT");
        let mut sc3_hp = Sclip::new();
        sc3_hp.variation.cnt = 6;
        sc3_hp.variation.pmean = 174.0;
        sc3_hp.variation.qmean = 150.0;
        add_nt(&mut sc3_hp, 0, b'A', 6, 25.0);
        add_nt(&mut sc3_hp, 1, b'C', 6, 25.0);
        add_nt(&mut sc3_hp, 2, b'C', 6, 25.0);
        add_nt(&mut sc3_hp, 3, b'T', 1, 25.0);
        add_nt(&mut sc3_hp, 4, b'A', 1, 25.0);
        add_nt(&mut sc3_hp, 5, b'G', 1, 25.0);
        add_nt(&mut sc3_hp, 6, b'A', 1, 25.0);
        add_nt(&mut sc3_hp, 7, b'T', 1, 25.0);
        let mut vd3 = crate::variations::VariationData::new();
        vd3.soft_clips_3_end.insert(173_328_578, sc3_hp);
        crate::variations::get_variation(&mut vd3.non_insertion_variants, 173_328_578, "A").cnt = 2;
        adj_snv(&ref_hg008_a, "chr1", &cfg, &mut vd3);
        assert!(
            !vd3.soft_clips_3_end[&173_328_578].used,
            "HG008 chr1:173328578: low-Q long clip (seq.len=8, pmean=174 > 5*6) must be rejected by fallback"
        );

        // 5) Fallback keep = 1 < 2 rejection: 6x 1S "T" + 1x 6S "TTCTGT" (seq.len = 6 > 5 misses primary pass,
        //    pmean = 12 <= 5*7, tail = 1/7 < 20%, rejected specifically by !(2..=5).contains(&keep)).
        let ref_keep1 = mk_ref("chr9", 165, b"ATGTGTCTGTGGAGA");
        let mut sc3_k1 = Sclip::new();
        sc3_k1.variation.cnt = 7;
        sc3_k1.variation.pmean = 12.0;
        sc3_k1.variation.qmean = 210.0;
        add_nt(&mut sc3_k1, 0, b'T', 7, 30.0);
        add_nt(&mut sc3_k1, 1, b'T', 1, 30.0);
        add_nt(&mut sc3_k1, 2, b'C', 1, 30.0);
        add_nt(&mut sc3_k1, 3, b'T', 1, 30.0);
        add_nt(&mut sc3_k1, 4, b'G', 1, 30.0);
        add_nt(&mut sc3_k1, 5, b'T', 1, 30.0);
        let mut vd5 = crate::variations::VariationData::new();
        vd5.soft_clips_3_end.insert(170, sc3_k1);
        crate::variations::get_variation(&mut vd5.non_insertion_variants, 170, "T").cnt = 2;
        adj_snv(&ref_keep1, "chr9", &cfg, &mut vd5);
        assert!(
            !vd5.soft_clips_3_end[&170].used,
            "Switch #58 fallback must reject keep = 1 < 2 when seq.len() > 5"
        );

        // 6) HG002 chr20:10452734 T>C primary-pass preservation: valid seq.len = 3 <= 5 matching ref
        //    stays rescued by unmodified v1.3 primary pass even when pmean = 150 > 5*2.
        let ref_10452734 = mk_ref("chr20", 10_452_733, b"ATGCTAGG");
        let mut sc3_p = Sclip::new();
        sc3_p.variation.cnt = 2;
        sc3_p.variation.pmean = 150.0;
        sc3_p.variation.qmean = 60.0;
        add_nt(&mut sc3_p, 0, b'C', 2, 30.0);
        add_nt(&mut sc3_p, 1, b'G', 2, 30.0);
        add_nt(&mut sc3_p, 2, b'C', 2, 30.0);
        let mut vd6 = crate::variations::VariationData::new();
        vd6.soft_clips_3_end.insert(10_452_734, sc3_p);
        crate::variations::get_variation(&mut vd6.non_insertion_variants, 10_452_734, "C").cnt = 40;
        adj_snv(&ref_10452734, "chr20", &cfg, &mut vd6);
        assert!(
            vd6.soft_clips_3_end[&10_452_734].used,
            "HG002 chr20:10452734: valid v1.3 seq.len=3 matching ref must remain rescued despite pmean > 5*cnt"
        );

        // 4) HG008 chr1:215924619 AAG>TAA: adjust_mnp keeps full seq for is_match_ref
        let ref_hg008_b = mk_ref("chr1", 215_924_616, b"TTTAAGCTTAAAGTT");
        let mut sc3_mnp = Sclip::new();
        sc3_mnp.variation.cnt = 5;
        sc3_mnp.variation.pmean = 20.0;
        sc3_mnp.variation.qmean = 150.0;
        add_nt(&mut sc3_mnp, 0, b'T', 5, 30.0);
        add_nt(&mut sc3_mnp, 1, b'A', 5, 30.0);
        add_nt(&mut sc3_mnp, 2, b'A', 5, 30.0);
        add_nt(&mut sc3_mnp, 3, b'G', 1, 30.0);
        add_nt(&mut sc3_mnp, 4, b'C', 1, 30.0);
        let mut vd4 = crate::variations::VariationData::new();
        vd4.soft_clips_3_end.insert(215_924_619, sc3_mnp);
        let vn = "TAA".to_string();
        let mnp_v =
            crate::variations::get_variation(&mut vd4.non_insertion_variants, 215_924_619, &vn);
        mnp_v.cnt = 2;
        mnp_v.pmean = 40.0;
        mnp_v.qmean = 60.0;
        mnp_v.mqmean = 120.0;
        let reg = crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(215_924_600),
            end: Pos1(215_924_640),
            gene: String::new(),
            amplicon: None,
        };
        adjust_mnp(&ref_hg008_b, "chr1", 215_924_640, &reg, &cfg, &mut vd4);
        assert!(
            !vd4.soft_clips_3_end[&215_924_619].used,
            "HG008 chr1:215924619: adjust_mnp must validate full seq tail against ref"
        );

        // 7) JAK2 V617F (GRCh38 chr9:5073765-5073780 = TATGTGTCTGTGGAGA, C06-D4 SRR15461539):
        //    positive minority-tail fallback + exact pmean (5.0 * cnt) & tail (< 20%) boundaries.
        //    Uses tail=3 (>2 so `find_conseq_with` does not break at pos=3, yielding `seq.len()=6 > 5`):
        //    cnt=16 -> 3/16 = 18.75% < 20% folds; cnt=15 -> 3/15 = 20% rejects.
        let mk_jak2_fb = |cnt: i32, pmean: f64| {
            let mut sc = Sclip::new();
            sc.variation.cnt = cnt;
            sc.variation.pmean = pmean;
            sc.variation.qmean = 30.0 * f64::from(cnt);
            add_nt(&mut sc, 0, b'T', cnt, 30.0);
            add_nt(&mut sc, 1, b'T', cnt, 30.0);
            add_nt(&mut sc, 2, b'C', 3, 30.0);
            add_nt(&mut sc, 3, b'T', 3, 30.0);
            add_nt(&mut sc, 4, b'G', 3, 30.0);
            add_nt(&mut sc, 5, b'T', 3, 30.0);
            sc
        };
        let ref_jak2 = mk_ref("chr9", 165, b"TATGTGTCTGTGGAGA");
        let mut cfg_v13 = crate::config::Config::default();
        cfg_v13.compat = crate::config::COMPAT_V1_3;

        // Positive fallback: seq.len=6 > 5, keep=2, tail=3/16 < 20%, pmean=18.0 <= 80.0
        let mut vd_fb_off = crate::variations::VariationData::new();
        vd_fb_off.soft_clips_3_end.insert(170, mk_jak2_fb(16, 18.0));
        crate::variations::get_variation(&mut vd_fb_off.non_insertion_variants, 170, "T").cnt = 2;
        adj_snv(&ref_jak2, "chr9", &cfg, &mut vd_fb_off);
        assert!(
            vd_fb_off.soft_clips_3_end[&170].used,
            "Switch #58 fallback must fold keep=2, tail=3/16<20%, pmean=18<=80 under COMPAT_OFF"
        );
        let mut vd_fb_v13 = crate::variations::VariationData::new();
        vd_fb_v13.soft_clips_3_end.insert(170, mk_jak2_fb(16, 18.0));
        crate::variations::get_variation(&mut vd_fb_v13.non_insertion_variants, 170, "T").cnt = 2;
        adj_snv(&ref_jak2, "chr9", &cfg_v13, &mut vd_fb_v13);
        assert!(
            !vd_fb_v13.soft_clips_3_end[&170].used,
            "COMPAT_V1_3 must not apply Switch #58 fallback when seq.len=6 > 5"
        );

        // Exact pmean boundary: 5.0 * 16 = 80.0 folds; 80.1 rejected.
        let mut vd_pm_eq = crate::variations::VariationData::new();
        vd_pm_eq.soft_clips_3_end.insert(170, mk_jak2_fb(16, 80.0));
        crate::variations::get_variation(&mut vd_pm_eq.non_insertion_variants, 170, "T").cnt = 2;
        adj_snv(&ref_jak2, "chr9", &cfg, &mut vd_pm_eq);
        assert!(
            vd_pm_eq.soft_clips_3_end[&170].used,
            "pmean == 5.0*cnt must fold"
        );

        let mut vd_pm_hi = crate::variations::VariationData::new();
        vd_pm_hi.soft_clips_3_end.insert(170, mk_jak2_fb(16, 80.1));
        crate::variations::get_variation(&mut vd_pm_hi.non_insertion_variants, 170, "T").cnt = 2;
        adj_snv(&ref_jak2, "chr9", &cfg, &mut vd_pm_hi);
        assert!(
            !vd_pm_hi.soft_clips_3_end[&170].used,
            "pmean > 5.0*cnt must reject"
        );

        // Exact 20% tail boundary: 3/15 (tail*5 == cnt) rejected; 3/16 (tail*5 < cnt) folds.
        let mut vd_t_eq = crate::variations::VariationData::new();
        vd_t_eq.soft_clips_3_end.insert(170, mk_jak2_fb(15, 10.0));
        crate::variations::get_variation(&mut vd_t_eq.non_insertion_variants, 170, "T").cnt = 2;
        adj_snv(&ref_jak2, "chr9", &cfg, &mut vd_t_eq);
        assert!(
            !vd_t_eq.soft_clips_3_end[&170].used,
            "3/15 (20%) tail must reject"
        );
    }

    #[test]
    fn pr2b_step1a_lgins30_net_delta_parser_and_cap() {
        assert_eq!(lgins30_net_delta("+ACGT"), Some(4));
        assert_eq!(lgins30_net_delta("+AAAA&CCCCGGGG"), Some(4));
        assert_eq!(
            lgins30_net_delta("-38^AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"),
            Some(4)
        );
        assert_eq!(
            lgins30_net_delta("38^AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"),
            Some(4)
        );
        assert_eq!(lgins30_net_delta("-25"), Some(25));
        assert_eq!(lgins30_net_delta("-30"), Some(30));
        assert_eq!(lgins30_net_delta("+<ins50>"), None);
    }
}
