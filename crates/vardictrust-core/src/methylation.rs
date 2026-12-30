//! Opt-in cis-CpG epigenetic annotation (`--methylation`) over SAMtags §1.7 `MM:Z`/`ML:B:C`.
//!
//! Scans 5mC (`m` / ChEBI `27551`) and 5hmC (`h` / ChEBI `76792`) base-modification series
//! strictly on reference `CpG` dinucleotides (`CG` at `rp, rp + 1` on the forward reference
//! strand) within `±200 bp` cis on the same read, using `100%` stack-resident state (`0` per-read
//! heap allocations, `O(|SEQ| + |CIGAR| + |MM|)` time, `#![forbid(unsafe_code)]`, zero panics).

use crate::bam::SamRecord;
use crate::reference::Reference;
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

/// Maximum cis-CpG half-window (`±200 bp`, `M-DOCUMENTED-MAGIC`) around a candidate locus.
pub const CIS_CPG_WINDOW_BP: i32 = 200;

/// Extra reference margin (`2 * CIS_CPG_WINDOW_BP = 400 bp`, `M-DOCUMENTED-MAGIC`) around
/// `[region.start, region.end]` indexed per read so `±200 bp` cis queries around shifted indels
/// and SV anchors stay exact.
const REGION_CPG_HALO_BP: i32 = CIS_CPG_WINDOW_BP * 2;

/// Inline stack capacity (`1,024` reference CpGs, covering `~100 kbp` of human genomic DNA
/// without heap allocation; ultra-long reads exceeding `1,024` in-region CpGs fall back to a
/// stateless stack-only direct window scan).
pub const MAX_STACK_CPGS: usize = 1024;

/// Maximum concurrent 5mC/5hmC modification series (`C+m`, `C+h`, `G-m`, `G-h`, `N+m`, etc.)
/// tracked simultaneously on the stack (`M-DOCUMENTED-MAGIC`; `16` covers duplex + multi-mod reads).
const MAX_ACTIVE_MOD_SERIES: usize = 16;

#[derive(Clone, Copy, PartialEq, Eq)]
enum TargetBaseKind {
    /// Sequenced-strand cytosine (`C+`): forward `SEQ=='C'` (`cpg = rp`), reverse `SEQ=='G'` (`cpg = rp - 1`).
    SeqCytosine,
    /// Opposite-strand cytosine (`G-` duplex): forward `SEQ=='G'` (`cpg = rp - 1`), reverse `SEQ=='C'` (`cpg = rp`).
    OppGuanine,
    /// Sequenced-strand wildcard (`N+`): counts every base for `MM` delta advancing, recording only sequenced `C`s at ref `CpG`.
    WildcardN,
}

#[derive(Clone, Copy)]
struct ModSeriesCursor<'a> {
    kind: TargetBaseKind,
    k_mods: usize,
    mh_mask: u8,
    deltas_rem: &'a [u8],
    ml_slice: &'a [u8],
    ml_pos: usize,
    next_occ: Option<usize>,
}

#[inline]
fn pop_next_delta<'a>(rem: &mut &'a [u8]) -> Option<usize> {
    let cur = *rem;
    if cur.is_empty() {
        return None;
    }
    let mut val = 0usize;
    let mut idx = 0usize;
    while let Some(&b) = cur.get(idx) {
        if b == b',' {
            if idx == 0 || idx + 1 == cur.len() {
                return None;
            }
            *rem = cur.get(idx + 1..).unwrap_or(&[]);
            return Some(val);
        }
        if !b.is_ascii_digit() {
            return None;
        }
        val = val
            .checked_mul(10)
            .and_then(|v| v.checked_add(usize::from(b - b'0')))?;
        idx += 1;
    }
    if idx == 0 {
        return None;
    }
    *rem = &[];
    Some(val)
}

#[inline]
fn count_and_validate_deltas(mut rem: &[u8]) -> Option<usize> {
    if rem.is_empty() {
        return Some(0);
    }
    let mut count = 0usize;
    while !rem.is_empty() {
        let _ = pop_next_delta(&mut rem)?;
        count = count.checked_add(1)?;
    }
    Some(count)
}

impl<'a> ModSeriesCursor<'a> {
    const EMPTY: Self = Self {
        kind: TargetBaseKind::SeqCytosine,
        k_mods: 0,
        mh_mask: 0,
        deltas_rem: &[],
        ml_slice: &[],
        ml_pos: 0,
        next_occ: None,
    };

    #[inline]
    fn consume_at_occurrence(&mut self, cur_occ: usize) -> Option<u8> {
        if self.next_occ != Some(cur_occ) {
            return None;
        }
        let mut sum_prob = 0u8;
        for bit in 0..self.k_mods {
            if (self.mh_mask & (1u8 << bit)) != 0 {
                if let Some(&p) = self.ml_slice.get(self.ml_pos.saturating_add(bit)) {
                    sum_prob = sum_prob.saturating_add(p);
                }
            }
        }
        self.ml_pos = self.ml_pos.saturating_add(self.k_mods);
        self.next_occ = pop_next_delta(&mut self.deltas_rem)
            .and_then(|d| cur_occ.checked_add(1).and_then(|v| v.checked_add(d)));
        Some(sum_prob)
    }
}

struct ParsedModSeries<'a> {
    cursors: [ModSeriesCursor<'a>; MAX_ACTIVE_MOD_SERIES],
    len: usize,
    has_c_series: bool,
    has_c_dot: bool,
    has_g_series: bool,
    has_g_dot: bool,
    has_n_series: bool,
    has_n_dot: bool,
}

impl<'a> ParsedModSeries<'a> {
    fn parse(mm: &'a [u8], ml_opt: Option<&'a [u8]>) -> Option<Self> {
        let mut out = Self {
            cursors: [ModSeriesCursor::EMPTY; MAX_ACTIVE_MOD_SERIES],
            len: 0,
            has_c_series: false,
            has_c_dot: false,
            has_g_series: false,
            has_g_dot: false,
            has_n_series: false,
            has_n_dot: false,
        };
        if mm.is_empty() {
            return None;
        }

        let mut ml_cursor = 0usize;
        for raw_series in mm.split(|&b| b == b';') {
            if raw_series.is_empty() {
                continue;
            }
            let (hdr, deltas_tail) = match raw_series.iter().position(|&b| b == b',') {
                Some(comma_idx) => {
                    let h = raw_series.get(..comma_idx)?;
                    let t = raw_series.get(comma_idx + 1..)?;
                    if t.is_empty() {
                        return None;
                    }
                    (h, t)
                }
                None => (raw_series, &[][..]),
            };

            let &base_ch = hdr.first()?;
            let &strand_ch = hdr.get(1)?;
            if !matches!(
                base_ch,
                b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' | b'U' | b'u' | b'N' | b'n'
            ) || !matches!(strand_ch, b'+' | b'-')
            {
                return None;
            }

            let rest = hdr.get(2..)?;
            if rest.is_empty() {
                return None;
            }
            let (mods_bytes, is_dot) = match rest.last().copied() {
                Some(b'?') => (rest.get(..rest.len().saturating_sub(1))?, false),
                Some(b'.') => (rest.get(..rest.len().saturating_sub(1))?, true),
                _ => (rest, true),
            };
            if mods_bytes.is_empty() {
                return None;
            }

            let (k_mods, mh_mask) = if mods_bytes.iter().all(u8::is_ascii_digit) {
                // Numeric ChEBI code (1 ML value per position; 27551 = 5mC, 76792 = 5hmC)
                let is_5mc_or_5hmc = mods_bytes == b"27551" || mods_bytes == b"76792";
                (1usize, u8::from(is_5mc_or_5hmc))
            } else {
                if mods_bytes.len() > 8 || !mods_bytes.iter().all(u8::is_ascii_alphanumeric) {
                    return None;
                }
                let mut mask = 0u8;
                for (i, &mb) in mods_bytes.iter().enumerate() {
                    if mb == b'm' || mb == b'h' {
                        mask |= 1u8 << i;
                    }
                }
                (mods_bytes.len(), mask)
            };

            let n_deltas = count_and_validate_deltas(deltas_tail)?;
            let need_ml = n_deltas.checked_mul(k_mods)?;
            if need_ml > 0 && ml_opt.is_none() {
                return None;
            }
            let ml_full = ml_opt.unwrap_or(&[]);
            let ml_end = ml_cursor.checked_add(need_ml)?;
            let sub_ml = ml_full.get(ml_cursor..ml_end)?;
            ml_cursor = ml_end;

            if mh_mask == 0 {
                continue;
            }
            let target_kind = match (base_ch.to_ascii_uppercase(), strand_ch) {
                (b'C', b'+') => Some(TargetBaseKind::SeqCytosine),
                (b'G', b'-') => Some(TargetBaseKind::OppGuanine),
                (b'N', b'+') => Some(TargetBaseKind::WildcardN),
                _ => None,
            };
            let Some(kind) = target_kind else {
                continue;
            };
            let Some(slot) = out.cursors.get_mut(out.len) else {
                // 9th+ series: keep the 8 already parsed; `ml_cursor` has already advanced.
                continue;
            };
            let mut rem_init = deltas_tail;
            let first_occ = pop_next_delta(&mut rem_init);
            *slot = ModSeriesCursor {
                kind,
                k_mods,
                mh_mask,
                deltas_rem: rem_init,
                ml_slice: sub_ml,
                ml_pos: 0,
                next_occ: first_occ,
            };
            out.len += 1;
            match kind {
                TargetBaseKind::SeqCytosine => {
                    if !out.has_c_series {
                        out.has_c_series = true;
                        out.has_c_dot = is_dot;
                    } else {
                        out.has_c_dot &= is_dot;
                    }
                }
                TargetBaseKind::OppGuanine => {
                    if !out.has_g_series {
                        out.has_g_series = true;
                        out.has_g_dot = is_dot;
                    } else {
                        out.has_g_dot &= is_dot;
                    }
                }
                TargetBaseKind::WildcardN => {
                    if !out.has_n_series {
                        out.has_n_series = true;
                        out.has_n_dot = is_dot;
                    } else {
                        out.has_n_dot &= is_dot;
                    }
                }
            }
        }

        if let Some(ml_full) = ml_opt {
            if ml_cursor != ml_full.len() {
                return None;
            }
        }
        if out.len == 0 {
            return None;
        }
        Some(out)
    }
}

#[inline]
fn is_reference_cpg(reference: &Reference, chr: &str, cpg_pos: i32) -> bool {
    let Ok(p1) = u32::try_from(cpg_pos) else {
        return false;
    };
    let Some(p2) = p1.checked_add(1) else {
        return false;
    };
    matches!(reference.get_base(chr, p1), Some(b'C' | b'c'))
        && matches!(reference.get_base(chr, p2), Some(b'G' | b'g'))
}

#[inline]
fn validate_cigar_and_ref_span(cigar: &[(u32, CigarKind)], seq_len: usize) -> Option<i64> {
    if cigar.is_empty() || seq_len == 0 {
        return None;
    }
    let mut q_sum = 0usize;
    let mut r_sum = 0i64;
    for &(len_u32, kind) in cigar {
        let len_usize = len_u32 as usize;
        if kind.consumes_read() {
            q_sum = q_sum.checked_add(len_usize)?;
        }
        if kind.consumes_reference() {
            r_sum = r_sum.checked_add(i64::from(len_u32))?;
        }
    }
    (q_sum == seq_len).then_some(r_sum)
}

#[expect(
    clippy::too_many_arguments,
    reason = "stack-only base callback passes scalar cursors and reference window bounds without heap allocation"
)]
#[inline]
fn process_sequenced_base<F>(
    seq_byte: u8,
    rp_opt: Option<i32>,
    is_rev: bool,
    parsed: &mut ParsedModSeries<'_>,
    occ_c: &mut usize,
    occ_g: &mut usize,
    occ_n: &mut usize,
    reference: &Reference,
    chr: &str,
    win_lo: i32,
    win_hi: i32,
    on_hit: &mut F,
) where
    F: FnMut(i32, u8),
{
    let active = parsed.cursors.get_mut(..parsed.len).unwrap_or(&mut []);

    let is_seq_c = if is_rev {
        matches!(seq_byte, b'G' | b'g')
    } else {
        matches!(seq_byte, b'C' | b'c')
    };
    let is_opp_g = if is_rev {
        matches!(seq_byte, b'C' | b'c')
    } else {
        matches!(seq_byte, b'G' | b'g')
    };

    let mut c_obs = false;
    let mut c_prob = 0u8;
    if parsed.has_c_series && is_seq_c {
        let cur = *occ_c;
        for cursor in active.iter_mut() {
            if cursor.kind == TargetBaseKind::SeqCytosine {
                if let Some(p) = cursor.consume_at_occurrence(cur) {
                    c_obs = true;
                    c_prob = c_prob.saturating_add(p);
                }
            }
        }
        *occ_c = cur.saturating_add(1);
    }

    let mut g_obs = false;
    let mut g_prob = 0u8;
    if parsed.has_g_series && is_opp_g {
        let cur = *occ_g;
        for cursor in active.iter_mut() {
            if cursor.kind == TargetBaseKind::OppGuanine {
                if let Some(p) = cursor.consume_at_occurrence(cur) {
                    g_obs = true;
                    g_prob = g_prob.saturating_add(p);
                }
            }
        }
        *occ_g = cur.saturating_add(1);
    }

    let mut n_obs = false;
    let mut n_prob = 0u8;
    if parsed.has_n_series {
        let cur = *occ_n;
        for cursor in active.iter_mut() {
            if cursor.kind == TargetBaseKind::WildcardN {
                if let Some(p) = cursor.consume_at_occurrence(cur) {
                    n_obs = true;
                    n_prob = n_prob.saturating_add(p);
                }
            }
        }
        *occ_n = cur.saturating_add(1);
    }

    let Some(rp) = rp_opt else {
        return;
    };

    if (parsed.has_c_series || parsed.has_n_series) && is_seq_c {
        let cpg_pos = if is_rev { rp.saturating_sub(1) } else { rp };
        if cpg_pos >= win_lo && cpg_pos <= win_hi {
            let obs = c_obs || n_obs;
            let dot = parsed.has_c_dot || parsed.has_n_dot;
            if (obs || dot) && is_reference_cpg(reference, chr, cpg_pos) {
                let p = if obs {
                    c_prob.saturating_add(n_prob)
                } else {
                    0
                };
                on_hit(cpg_pos, p);
            }
        }
    }

    if parsed.has_g_series && is_opp_g {
        let cpg_pos = if is_rev { rp } else { rp.saturating_sub(1) };
        if cpg_pos >= win_lo
            && cpg_pos <= win_hi
            && (g_obs || parsed.has_g_dot)
            && is_reference_cpg(reference, chr, cpg_pos)
        {
            let p = if g_obs { g_prob } else { 0 };
            on_hit(cpg_pos, p);
        }
    }
}

fn walk_read_reference_cpgs<F>(
    record: &SamRecord,
    reference: &Reference,
    chr: &str,
    win_lo: i32,
    win_hi: i32,
    mut on_hit: F,
) where
    F: FnMut(i32, u8),
{
    if (record.flags & 0x4) != 0 || win_lo > win_hi {
        return;
    }
    let Some(mm_bytes) = record.mm.as_deref() else {
        return;
    };
    let Some(aln_start) = record.alignment_start else {
        return;
    };
    let Ok(start_i32) = i32::try_from(aln_start.0) else {
        return;
    };
    let seq = record.sequence.as_slice();
    let Some(ref_span) = validate_cigar_and_ref_span(&record.cigar, seq.len()) else {
        return;
    };
    let Ok(end_excl_i32) = i32::try_from(i64::from(start_i32).saturating_add(ref_span)) else {
        return;
    };
    // Fast interval skip when read's aligned span cannot touch `[win_lo, win_hi + 1]`.
    if end_excl_i32 < win_lo || start_i32 > win_hi.saturating_add(1) {
        return;
    }

    let Some(mut parsed) = ParsedModSeries::parse(mm_bytes, record.ml.as_deref()) else {
        return;
    };

    let is_rev = (record.flags & 0x10) != 0;
    let mut occ_c = 0usize;
    let mut occ_g = 0usize;
    let mut occ_n = 0usize;

    if !is_rev {
        let mut qp = 0usize;
        let mut rp = start_i32;
        for &(len_u32, kind) in &record.cigar {
            let n = len_u32 as usize;
            match kind {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    for _ in 0..n {
                        let Some(&sb) = seq.get(qp) else {
                            return;
                        };
                        process_sequenced_base(
                            sb,
                            Some(rp),
                            false,
                            &mut parsed,
                            &mut occ_c,
                            &mut occ_g,
                            &mut occ_n,
                            reference,
                            chr,
                            win_lo,
                            win_hi,
                            &mut on_hit,
                        );
                        qp += 1;
                        rp = rp.saturating_add(1);
                    }
                }
                CigarKind::Insertion | CigarKind::SoftClip => {
                    for _ in 0..n {
                        let Some(&sb) = seq.get(qp) else {
                            return;
                        };
                        process_sequenced_base(
                            sb,
                            None,
                            false,
                            &mut parsed,
                            &mut occ_c,
                            &mut occ_g,
                            &mut occ_n,
                            reference,
                            chr,
                            win_lo,
                            win_hi,
                            &mut on_hit,
                        );
                        qp += 1;
                    }
                }
                CigarKind::Deletion | CigarKind::Skip => {
                    rp = rp.saturating_add(i32::try_from(len_u32).unwrap_or(i32::MAX));
                }
                CigarKind::HardClip | CigarKind::Pad => {}
            }
        }
    } else {
        let mut qp = seq.len();
        let mut rp = end_excl_i32;
        for &(len_u32, kind) in record.cigar.iter().rev() {
            let n = len_u32 as usize;
            match kind {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    for _ in 0..n {
                        let Some(next_qp) = qp.checked_sub(1) else {
                            return;
                        };
                        qp = next_qp;
                        rp = rp.saturating_sub(1);
                        let Some(&sb) = seq.get(qp) else {
                            return;
                        };
                        process_sequenced_base(
                            sb,
                            Some(rp),
                            true,
                            &mut parsed,
                            &mut occ_c,
                            &mut occ_g,
                            &mut occ_n,
                            reference,
                            chr,
                            win_lo,
                            win_hi,
                            &mut on_hit,
                        );
                    }
                }
                CigarKind::Insertion | CigarKind::SoftClip => {
                    for _ in 0..n {
                        let Some(next_qp) = qp.checked_sub(1) else {
                            return;
                        };
                        qp = next_qp;
                        let Some(&sb) = seq.get(qp) else {
                            return;
                        };
                        process_sequenced_base(
                            sb,
                            None,
                            true,
                            &mut parsed,
                            &mut occ_c,
                            &mut occ_g,
                            &mut occ_n,
                            reference,
                            chr,
                            win_lo,
                            win_hi,
                            &mut on_hit,
                        );
                    }
                }
                CigarKind::Deletion | CigarKind::Skip => {
                    rp = rp.saturating_sub(i32::try_from(len_u32).unwrap_or(i32::MAX));
                }
                CigarKind::HardClip | CigarKind::Pad => {}
            }
        }
    }
}

/// Stack-resident per-read index of reference `CpG` 5mC+5hmC probabilities (`0..=255`).
pub struct ReadCisCpGIndex {
    positions: [i32; MAX_STACK_CPGS],
    prefix_prob_sum: [u32; MAX_STACK_CPGS + 1],
    len: usize,
    complete: bool,
    window_lo: i32,
    window_hi: i32,
}

impl std::fmt::Debug for ReadCisCpGIndex {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ReadCisCpGIndex")
            .field("len", &self.len)
            .field("complete", &self.complete)
            .field("window_lo", &self.window_lo)
            .field("window_hi", &self.window_hi)
            .field("positions", &self.positions.get(..self.len).unwrap_or(&[]))
            .finish()
    }
}

impl Default for ReadCisCpGIndex {
    fn default() -> Self {
        Self::empty()
    }
}

impl ReadCisCpGIndex {
    /// Returns an empty cis-CpG index (`0` observations).
    #[inline]
    pub const fn empty() -> Self {
        Self {
            positions: [0; MAX_STACK_CPGS],
            prefix_prob_sum: [0; MAX_STACK_CPGS + 1],
            len: 0,
            complete: true,
            window_lo: 0,
            window_hi: -1,
        }
    }

    /// Returns `true` when this read carries zero usable cis-CpG observations and needs no fallback.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.complete && self.len == 0
    }

    /// Populates `self` from `record`'s `MM:Z` and `ML:B:C` tags over reference `CpG` sites
    /// inside `[region_lo - 400, region_hi + 400]`.
    pub fn populate_from_record(
        &mut self,
        record: &SamRecord,
        reference: &Reference,
        chr: &str,
        region_lo: i32,
        region_hi: i32,
    ) {
        self.len = 0;
        self.complete = true;
        if let Some(first) = self.prefix_prob_sum.first_mut() {
            *first = 0;
        }
        let win_lo = region_lo.saturating_sub(REGION_CPG_HALO_BP).max(1);
        let win_hi = region_hi.saturating_add(REGION_CPG_HALO_BP);
        self.window_lo = win_lo;
        self.window_hi = win_hi;

        if record.mm.is_none() {
            return;
        }

        let mut probs = [0u8; MAX_STACK_CPGS];
        let mut count = 0usize;
        let mut overflowed = false;

        walk_read_reference_cpgs(record, reference, chr, win_lo, win_hi, |cpg_pos, prob| {
            if let (Some(p_slot), Some(pr_slot)) =
                (self.positions.get_mut(count), probs.get_mut(count))
            {
                *p_slot = cpg_pos;
                *pr_slot = prob;
                count += 1;
            } else {
                overflowed = true;
            }
        });

        if overflowed {
            self.len = 0;
            self.complete = false;
            return;
        }
        if count == 0 {
            return;
        }

        if (record.flags & 0x10) != 0 {
            if let (Some(pos_slice), Some(prob_slice)) =
                (self.positions.get_mut(..count), probs.get_mut(..count))
            {
                pos_slice.reverse();
                prob_slice.reverse();
            }
        }

        // Insertion-sort in case dual `C+` and `G-` series interleaved `rp` and `rp - 1` by 1 bp.
        for i in 1..count {
            let mut j = i;
            while j > 0 {
                let (Some(&prev_p), Some(&cur_p)) =
                    (self.positions.get(j - 1), self.positions.get(j))
                else {
                    break;
                };
                if prev_p <= cur_p {
                    break;
                }
                self.positions.swap(j - 1, j);
                probs.swap(j - 1, j);
                j -= 1;
            }
        }

        let mut running = 0u32;
        for i in 0..count {
            if let Some(&pr) = probs.get(i) {
                running = running.saturating_add(u32::from(pr));
            }
            if let Some(slot) = self.prefix_prob_sum.get_mut(i + 1) {
                *slot = running;
            }
        }
        self.len = count;
    }

    /// Fast stack-only query when `self.complete` covers `[pos - 200, pos + 200]` (`None` only when
    /// an ultra-long read overflowed `MAX_STACK_CPGS` or queried outside `[window_lo, window_hi]`).
    #[inline]
    pub fn query_indexed(&self, pos: i32) -> Option<(u64, u64)> {
        let q_lo = pos.saturating_sub(CIS_CPG_WINDOW_BP).max(1);
        let q_hi = pos.saturating_add(CIS_CPG_WINDOW_BP);
        if !self.complete || q_lo < self.window_lo || q_hi > self.window_hi {
            return None;
        }
        if self.len == 0 {
            return Some((0, 0));
        }
        let pos_slice = self.positions.get(..self.len)?;
        let lo_idx = pos_slice.partition_point(|&p| p < q_lo);
        let hi_idx = pos_slice.partition_point(|&p| p <= q_hi);
        if hi_idx <= lo_idx {
            return Some((0, 0));
        }
        let sum_lo = self.prefix_prob_sum.get(lo_idx).copied().unwrap_or(0);
        let sum_hi = self.prefix_prob_sum.get(hi_idx).copied().unwrap_or(sum_lo);
        Some((
            u64::from(sum_hi.saturating_sub(sum_lo)),
            (hi_idx - lo_idx) as u64,
        ))
    }

    /// Queries `(sum_prob_u64, cpg_count_u64)` within `[pos - CIS_CPG_WINDOW_BP, pos + CIS_CPG_WINDOW_BP]`.
    #[inline]
    pub fn query_cis_window(
        &self,
        pos: i32,
        record: &SamRecord,
        reference: &Reference,
        chr: &str,
    ) -> (u64, u64) {
        if let Some(hit) = self.query_indexed(pos) {
            return hit;
        }
        if record.mm.is_none() {
            return (0, 0);
        }
        let q_lo = pos.saturating_sub(CIS_CPG_WINDOW_BP).max(1);
        let q_hi = pos.saturating_add(CIS_CPG_WINDOW_BP);
        let mut sum_prob = 0u64;
        let mut cnt = 0u64;
        walk_read_reference_cpgs(record, reference, chr, q_lo, q_hi, |_cpg_pos, prob| {
            sum_prob = sum_prob.saturating_add(u64::from(prob));
            cnt = cnt.saturating_add(1);
        });
        (sum_prob, cnt)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::LoadedRegion;
    use crate::types::Pos1;
    use flate2::read::GzDecoder;
    use std::collections::HashMap;
    use std::fs::File;
    use std::io::Read as _;
    use std::path::Path;

    fn parse_cigar_ops(cigar_str: &str) -> Vec<(u32, CigarKind)> {
        let mut out = Vec::new();
        let mut num = 0u32;
        for b in cigar_str.bytes() {
            if b.is_ascii_digit() {
                num = num.saturating_mul(10).saturating_add(u32::from(b - b'0'));
            } else {
                let kind = match b {
                    b'M' => CigarKind::Match,
                    b'I' => CigarKind::Insertion,
                    b'D' => CigarKind::Deletion,
                    b'N' => CigarKind::Skip,
                    b'S' => CigarKind::SoftClip,
                    b'H' => CigarKind::HardClip,
                    b'P' => CigarKind::Pad,
                    b'=' => CigarKind::SequenceMatch,
                    b'X' => CigarKind::SequenceMismatch,
                    _ => continue,
                };
                out.push((num, kind));
                num = 0;
            }
        }
        out
    }

    fn parse_sam_line_to_record(line: &str) -> SamRecord {
        let cols: Vec<&str> = line.split('\t').collect();
        let flags: u16 = cols[1].parse().unwrap();
        let pos: u32 = cols[3].parse().unwrap();
        let mapq: u8 = cols[4].parse().unwrap();
        let cigar = parse_cigar_ops(cols[5]);
        let span: u32 = cigar
            .iter()
            .filter(|(_, k)| k.consumes_reference())
            .map(|(n, _)| *n)
            .sum();
        let mut hp = None;
        let mut ps = None;
        let mut mm = None;
        let mut ml = None;
        for aux in &cols[11..] {
            if let Some(v) = aux.strip_prefix("HP:i:") {
                if let Ok(n) = v.parse::<u8>() {
                    if n == 1 || n == 2 {
                        hp = Some(n);
                    }
                }
            } else if let Some(v) = aux.strip_prefix("PS:i:") {
                if let Ok(n) = v.parse::<u32>() {
                    if n > 0 {
                        ps = Some(n);
                    }
                }
            } else if let Some(v) = aux.strip_prefix("MM:Z:") {
                mm = Some(v.as_bytes().to_vec());
            } else if let Some(v) = aux.strip_prefix("ML:B:C,") {
                let bytes: Vec<u8> = v
                    .split(',')
                    .filter(|s| !s.is_empty())
                    .map(|s| s.parse::<u8>().unwrap())
                    .collect();
                ml = Some(bytes);
            } else if *aux == "ML:B:C" {
                ml = Some(Vec::new());
            }
        }
        SamRecord {
            name: cols[0].as_bytes().to_vec(),
            flags,
            reference_name: Some(cols[2].to_string()),
            alignment_start: Some(Pos1(pos)),
            alignment_end: Some(Pos1(pos.saturating_add(span.saturating_sub(1)))),
            mapping_quality: Some(mapq),
            cigar,
            sequence: cols[9].as_bytes().to_vec(),
            quality_scores: cols[10].as_bytes().to_vec(),
            hp,
            ps,
            mm,
            ml,
            ..SamRecord::default()
        }
    }

    type RealLociRefs = HashMap<String, (u32, u32, Vec<u8>)>;
    type RealLociSams = HashMap<String, Vec<String>>;

    fn load_real_loci() -> (RealLociRefs, RealLociSams) {
        let p =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let mut gz = GzDecoder::new(File::open(p).unwrap());
        let mut txt = String::new();
        gz.read_to_string(&mut txt).unwrap();
        let mut refs = HashMap::new();
        let mut sams: HashMap<String, Vec<String>> = HashMap::new();
        for ln in txt.lines() {
            if let Some(r) = ln.strip_prefix("REF\t") {
                let parts: Vec<&str> = r.splitn(5, '\t').collect();
                refs.insert(
                    parts[0].to_string(),
                    (
                        parts[2].parse().unwrap(),
                        parts[3].parse().unwrap(),
                        parts[4].as_bytes().to_vec(),
                    ),
                );
            } else if let Some(s) = ln.strip_prefix("SAM\t") {
                let (grp, row) = s.split_once('\t').unwrap();
                sams.entry(grp.to_string())
                    .or_default()
                    .push(row.to_string());
            }
        }
        (refs, sams)
    }

    fn make_reference(chr: &str, start1: u32, end1: u32, seq: &[u8]) -> Reference {
        let mut r = Reference::new();
        r.loaded_regions.push(LoadedRegion {
            chr: chr.to_string(),
            sequence_start: start1,
            sequence_end: end1,
        });
        r.region_sequences.push(seq.to_vec());
        r
    }

    /// Real-data provenance:
    /// - NIST GIAB `HG002` PacBio Revio HiFi CCS `hg002_hifi_asm_10020969` (`15` reads across `0x0`
    ///   forward and `0x10` reverse strands at `chr20:10020969 C>A`, `MM:Z:C+m?`),
    /// - NIST GIAB `HG008-T` ONT Dorado `?`-mode (`hg008_ont_t_dmr_qmark`, `C+h?;C+m?`) vs `HG008-N`
    ///   ONT Dorado `.`-mode (`hg008_ont_n_dmr_dot`, `C+h.;C+m.` with `> 1,400` non-CpG cytosines),
    /// - NIST GIAB `HG008-T` ONT `hg008_ont_hairpin` (`64dbed01` empty `ML:B:C`).
    #[test]
    fn task23_cis_cpg_scanner_hg002_hifi_asm_and_hg008_ont_qmark_vs_dot() {
        let (refs, sams) = load_real_loci();

        // 1. HG002 HiFi cis-ASM at chr20:10020969 (`REF` HP=2 = 1724/9 = 0.7483 vs `ALT` HP=1 = 581/6 = 0.3783)
        let (asm_s, asm_e, ref asm_seq) = refs["hg002_hifi_asm_10020969"];
        let asm_ref = make_reference("chr20", asm_s, asm_e, asm_seq);
        let mut idx = ReadCisCpGIndex::empty();
        let mut ref_sum = 0u64;
        let mut ref_cnt = 0u64;
        let mut alt_sum = 0u64;
        let mut alt_cnt = 0u64;
        for line in &sams["hg002_hifi_asm_10020969"] {
            let rec = parse_sam_line_to_record(line);
            idx.populate_from_record(&rec, &asm_ref, "chr20", 10_020_900, 10_021_050);
            let (s, c) = idx.query_cis_window(10_020_969, &rec, &asm_ref, "chr20");
            match rec.hp {
                Some(2) => {
                    ref_sum += s;
                    ref_cnt += c;
                }
                Some(1) => {
                    alt_sum += s;
                    alt_cnt += c;
                }
                _ => panic!("expected HP=1|2 on hg002_hifi_asm_10020969"),
            }
        }
        assert_eq!(
            (ref_sum, ref_cnt, alt_sum, alt_cnt),
            (1724, 9, 581, 6),
            "HG002.hifi chr20:10020969 cis-CpG sums/counts mismatch across 0x0/0x10 strands"
        );

        // 2. HG008-T (`C+h?;C+m?`) vs HG008-N (`C+h.;C+m.`) DMR at chr20:10217295
        let (dmr_s, dmr_e, ref dmr_seq) = refs["hg008_ont_meth_dmr"];
        let dmr_ref = make_reference("chr20", dmr_s, dmr_e, dmr_seq);
        let mut t_sum = 0u64;
        let mut t_cnt = 0u64;
        for line in &sams["hg008_ont_t_dmr_qmark"] {
            let rec = parse_sam_line_to_record(line);
            idx.populate_from_record(&rec, &dmr_ref, "chr20", 10_217_080, 10_217_510);
            let (s, c) = idx.query_cis_window(10_217_295, &rec, &dmr_ref, "chr20");
            t_sum += s;
            t_cnt += c;
        }
        let mut n_sum = 0u64;
        let mut n_cnt = 0u64;
        for line in &sams["hg008_ont_n_dmr_dot"] {
            let rec = parse_sam_line_to_record(line);
            idx.populate_from_record(&rec, &dmr_ref, "chr20", 10_217_080, 10_217_510);
            let (s, c) = idx.query_cis_window(10_217_295, &rec, &dmr_ref, "chr20");
            n_sum += s;
            n_cnt += c;
        }
        assert_eq!(
            (t_sum, t_cnt),
            (6891, 31),
            "HG008-T ?-mode C+h+C+m CpG sum/cnt mismatch"
        );
        assert_eq!(
            (n_sum, n_cnt),
            (3466, 32),
            "HG008-N .-mode CpG sum/cnt must ignore >1400 non-CpG cytosines while counting skipped CpGs as 0"
        );

        // 3. Hostile / missing / empty / truncated ML:B:C & malformed MM:Z safety on real reads
        let (hp_s, hp_e, ref hp_seq) = refs["hg008_ont_hairpin"];
        let hp_ref = make_reference("chr20", hp_s, hp_e, hp_seq);
        let empty_ml_rec = parse_sam_line_to_record(&sams["hg008_ont_hairpin"][0]);
        idx.populate_from_record(&empty_ml_rec, &hp_ref, "chr20", hp_s as i32, hp_e as i32);
        assert_eq!(
            idx.query_cis_window(hp_s as i32 + 500, &empty_ml_rec, &hp_ref, "chr20"),
            (0, 0)
        );

        // Missing ML when MM has non-empty deltas must safely yield (0, 0)
        let mut missing_ml = parse_sam_line_to_record(&sams["hg002_hifi_asm_10020969"][0]);
        missing_ml.ml = None;
        idx.populate_from_record(&missing_ml, &asm_ref, "chr20", 10_020_900, 10_021_050);
        assert_eq!(
            idx.query_cis_window(10_020_969, &missing_ml, &asm_ref, "chr20"),
            (0, 0)
        );

        // Truncated ML (1 byte short) must safely yield (0, 0)
        let mut trunc_ml = parse_sam_line_to_record(&sams["hg002_hifi_asm_10020969"][0]);
        trunc_ml.ml.as_mut().unwrap().pop();
        idx.populate_from_record(&trunc_ml, &asm_ref, "chr20", 10_020_900, 10_021_050);
        assert_eq!(
            idx.query_cis_window(10_020_969, &trunc_ml, &asm_ref, "chr20"),
            (0, 0)
        );

        // Preceding non-CpG modification series (`A+a?,0,1;`) must advance ML cursor before `;C+m?,...`
        let mut preceded_a = parse_sam_line_to_record(&sams["hg002_hifi_asm_10020969"][0]);
        let orig_mm = String::from_utf8(preceded_a.mm.take().unwrap()).unwrap();
        preceded_a.mm = Some(format!("A+a?,0,1;{orig_mm}").into_bytes());
        let mut new_ml = vec![200u8, 210u8];
        new_ml.extend_from_slice(preceded_a.ml.as_ref().unwrap());
        preceded_a.ml = Some(new_ml);
        idx.populate_from_record(&preceded_a, &asm_ref, "chr20", 10_020_900, 10_021_050);
        let orig_rec = parse_sam_line_to_record(&sams["hg002_hifi_asm_10020969"][0]);
        let mut orig_idx = ReadCisCpGIndex::empty();
        orig_idx.populate_from_record(&orig_rec, &asm_ref, "chr20", 10_020_900, 10_021_050);
        assert_eq!(
            idx.query_cis_window(10_020_969, &preceded_a, &asm_ref, "chr20"),
            orig_idx.query_cis_window(10_020_969, &orig_rec, &asm_ref, "chr20"),
            "preceding A+a? series must advance ML offset by exact delta count"
        );
    }

    /// Real-data provenance: Wave C malformed trailing-comma `MM:Z` (`C+m?,0,;`) and mixed `?`/`.`
    /// series (`C+m?,999;C+h.;`) on verbatim `HG002` Revio HiFi read `m84039_231005_222902_s1/76288297/ccs`
    /// (`hg002_hifi_asm_10020969` in `fixtures/v120/v120_real_loci.tsv.gz`).
    #[test]
    fn wavec_trailing_comma_and_mixed_qmark_dot_series_rejected_or_isolated() {
        let (refs, sams) = load_real_loci();
        let (asm_s, asm_e, ref asm_seq) = refs["hg002_hifi_asm_10020969"];
        let asm_ref = make_reference("chr20", asm_s, asm_e, asm_seq);
        let mut idx = ReadCisCpGIndex::empty();

        // 1. Trailing comma in `MM:Z` delta list (`C+m?,0,;`) is invalid per SAMtags §1.7 -> `(0, 0)`!
        let mut trailing_comma = parse_sam_line_to_record(&sams["hg002_hifi_asm_10020969"][0]);
        trailing_comma.mm = Some(b"C+m?,0,;".to_vec());
        trailing_comma.ml = Some(vec![220u8]);
        idx.populate_from_record(&trailing_comma, &asm_ref, "chr20", 10_007_648, 10_022_000);
        assert_eq!(
            idx.query_cis_window(10_020_969, &trailing_comma, &asm_ref, "chr20"),
            (0, 0),
            "trailing-comma MM:Z delta list must be rejected cleanly"
        );

        // 2. Mixed `C+m?;C+h.;` where `C+m?` has NO call in `[10020769..=10021169]` and `C+h.` lists 0 calls:
        //    unlisted CpGs have UNKNOWN (`?`) 5mC state, so `C+h.` must NOT fabricate `0` 5mC+5hmC observations!
        let mut mixed_qm_dot = parse_sam_line_to_record(&sams["hg002_hifi_asm_10020969"][0]);
        mixed_qm_dot.mm = Some(b"C+m?;C+h.;".to_vec());
        mixed_qm_dot.ml = Some(Vec::new());
        idx.populate_from_record(&mixed_qm_dot, &asm_ref, "chr20", 10_020_700, 10_021_200);
        assert_eq!(
            idx.query_cis_window(10_020_969, &mixed_qm_dot, &asm_ref, "chr20"),
            (0, 0),
            "mixed C+m?;C+h.; must not fabricate implicit 0 methylation when a C+ series is ?-mode"
        );
    }

    /// Real-data provenance: NIST GIAB `HG008-T` ONT Dorado `?`-mode read
    /// `9187718a-b661-42ff-8cba-142f1cbb0701` (`hg008_ont_t_dmr_qmark` in
    /// `fixtures/v120/v120_real_loci.tsv.gz`, verbatim `MM:Z:C+h?,<236 deltas>;C+m?,<236 deltas>;`
    /// with `ML:B:C` of `472` values).
    ///
    /// SAMtags §1.7 allows arbitrarily many modification series per read; the engine tracks at
    /// most `MAX_ACTIVE_MOD_SERIES` (`16`) cursors. A 17th target series must not discard the 16
    /// already-parsed series (the `ML` cursor has already advanced past it).
    #[test]
    fn ninth_series_does_not_discard_first_eight() {
        let (_refs, sams) = load_real_loci();
        let rec = parse_sam_line_to_record(&sams["hg008_ont_t_dmr_qmark"][0]);
        let real_mm = std::str::from_utf8(rec.mm.as_deref().unwrap()).unwrap();
        let real_ml = rec.ml.as_deref().unwrap();
        let first_series = real_mm.split(';').next().unwrap();
        let first_delta: usize = first_series.split(',').nth(1).unwrap().parse().unwrap();
        let per_series_ml = real_ml.len() / 2;

        // Seventeen series: the verbatim two-series tag eight times (16) plus one more real series (17th).
        let mm17 = format!("{}{first_series};", real_mm.repeat(8));
        let mut ml17 = real_ml.repeat(8);
        ml17.extend_from_slice(&real_ml[..per_series_ml]);

        let parsed = ParsedModSeries::parse(mm17.as_bytes(), Some(&ml17))
            .expect("a 17th modification series must not discard the first 16");
        assert_eq!(parsed.len, MAX_ACTIVE_MOD_SERIES);
        assert_eq!(parsed.cursors[0].next_occ, Some(first_delta));
        assert_eq!(
            parsed.cursors[MAX_ACTIVE_MOD_SERIES - 1].next_occ,
            Some(first_delta)
        );
    }
}
