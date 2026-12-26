//! Packed 192-bit DNA k-mer indexing and `FiLT3r`-style SV jump scanning.
//!
//! Provides 2-bit encoding (`k <= 95`), quality-aware rolling iteration, adaptive
//! multi-`k` ladder selection, and local reference jump clustering for structural
//! variants and internal tandem duplications (`FLT3-ITD`, `CALR`).
//!
//! # References
//! - Boudry A et al. *Frugal alignment-free identification of FLT3-internal tandem duplications
//!   with FiLT3r.* BMC Bioinformatics 23, 448 (2022). `doi:10.1186/s12859-022-04983-6`
//! - Narzisi G et al. *Genome-wide somatic variant calling using localized colored de Bruijn
//!   graphs (Lancet).* Communications Biology 1, 20 (2018). `doi:10.1038/s42003-018-0023-9`

use crate::reference::base_2bit;
use crate::types::{Pos1, VardictError};
use std::collections::BTreeMap;
use std::iter::FusedIterator;

/// Maximum supported k-mer length (`95 bp` = `190` bits across three `u64` words).
///
/// Using `95` (the largest odd `k` fitting in `3 * 64 = 192` bits) avoids even-length
/// self-reverse-complement palindromes across the adaptive ladder while leaving two spare
/// MSBs in word `0` so 2-bit rolling shifts never overflow `192` bits prior to masking.
pub const MAX_KMER_LEN: usize = 95;

/// Maximum reference window length (`1,048,576 bp` = `1 Mbp`) accepted by [`RefKmerIndex::build`].
///
/// Covers `DEFAULT_TILE_SIZE` (`100 kbp`) plus dual long-read split-tile seam halos
/// (`2 * 163,840 bp`) with generous margin while bounding per-tile `BTreeMap` memory (`§10`)
/// and rejecting accidental whole-chromosome invocations.
pub const MAX_REF_KMER_WINDOW_BP: usize = 1_048_576;

/// Default minimum raw Phred base quality (`Q >= 10`) for k-mer extraction.
///
/// # Empirical Calibration (`M0` C08-D3 AML `FLT3-ITD` & C06-D4 MPN `CALR`)
/// Clinical Illumina NovaSeq / HiSeq CRAMs in `C08-D3` use 6-level binned base quality
/// scores `{2, 14, 21, 27, 32, 36}`, where `Q = 14` accounts for `5.9%..9.4%` of all bases
/// while `Q < 10` (`Q = 2`) is `<= 0.023%`. Setting `min_base_q >= 15` shatters junction
/// k-mer spans (`SRR15006504` 69 bp bottleneck drops `42 -> 1`; `SRR15006376` 75 bp drops
/// `22 -> 0`; `126 bp` drops `3 -> 1`), whereas `DEFAULT_MIN_BASE_Q = 10` retains `Q = 14`
/// (`99.99%` of bases) while masking `Q = 2` tail errors.
pub const DEFAULT_MIN_BASE_Q: u8 = 10;

/// Adaptive multi-`k` ladder for short-read cohorts (`median_read_len <= 125`).
pub const SHORT_READ_K_LADDER: [usize; 3] = [31, 45, 55];

/// Adaptive multi-`k` ladder for `>= 126 bp` cohorts (`median_read_len > 125`).
///
/// Always retains `k = 31` as the base order because:
/// 1. Subclonal junction reads with short soft-clipped flanks (e.g. `C08-D3 SRR15006376`
///    `126 bp` ITD, `RL = 150`, bottleneck `3` at `k = 31` vs `<= 1` at `k >= 45`) vanish
///    at larger `k`; and
/// 2. Amplicon panels whose primer starts `46..63 bp` from the breakpoint (e.g. `C06-D4`
///    AmpliSeq `CALR` Type-1 `52D`, `RL = 151`) have zero `k >= 75` upstream anchor k-mers.
pub const LONG_READ_K_LADDER: [usize; 4] = [31, 55, 75, 95];

/// Selects the empirically calibrated multi-`k` assembly/scanning ladder for `median_read_len`.
///
/// - `median_read_len <= 125` -> `&[31, 45, 55]`
/// - `median_read_len > 125`  -> `&[31, 55, 75, 95]` (`k = 31` is always retained).
#[inline]
#[must_use]
pub const fn adaptive_k_ladder(median_read_len: usize) -> &'static [usize] {
    if median_read_len <= 125 {
        &SHORT_READ_K_LADDER
    } else {
        &LONG_READ_K_LADDER
    }
}

#[inline]
const fn low_bits_mask(bits: usize) -> u64 {
    if bits == 0 {
        0
    } else if bits >= 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    }
}

#[inline]
const fn kmer_mask(k: usize) -> Option<[u64; 3]> {
    if k == 0 || k > MAX_KMER_LEN {
        return None;
    }
    let total_bits = k * 2;
    let m2 = low_bits_mask(total_bits);
    let m1 = low_bits_mask(total_bits.saturating_sub(64));
    let m0 = low_bits_mask(total_bits.saturating_sub(128));
    Some([m0, m1, m2])
}

#[inline]
fn encode_acgt_base(b: u8) -> Option<u8> {
    let code = base_2bit(b.to_ascii_uppercase());
    (code < 4).then_some(code)
}

#[inline]
const fn decode_2bit_base(code: u64) -> u8 {
    match code & 3 {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
    }
}

/// Reverses the 32 2-bit base crumbs (`bits 0..2 <-> bits 62..64`) inside a `u64`.
#[inline]
const fn reverse_crumbs_u64(mut x: u64) -> u64 {
    x = ((x & 0x3333_3333_3333_3333) << 2) | ((x >> 2) & 0x3333_3333_3333_3333);
    x = ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4) | ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F);
    x.swap_bytes()
}

/// Fixed-size 192-bit 2-bit-packed DNA k-mer (`1 <= k <= 95`).
///
/// Words `[w0, w1, w2]` are stored in big-endian word order (`w0` holds bits `128..190`,
/// `w1` holds bits `64..128`, `w2` holds bits `0..64`, with the 3'-most base at `w2 & 3`
/// and all unused upper bits zeroed). Because `A=0, C=1, G=2, T=3`, the derived [`Ord`]
/// implementation matches exact lexicographical DNA order for any fixed `k`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Kmer192([u64; 3]);

impl Kmer192 {
    /// Zeroed k-mer constant (internal seed state before `k` bases are accumulated).
    pub const ZERO: Self = Self([0, 0, 0]);

    /// Returns the underlying big-endian `[w0, w1, w2]` 64-bit words.
    #[inline]
    #[must_use]
    pub const fn words(self) -> [u64; 3] {
        self.0
    }

    /// Encodes an ASCII DNA slice (`A/C/G/T`, case-insensitive) of length `1..=MAX_KMER_LEN`.
    ///
    /// Returns `None` if `seq.is_empty()`, `seq.len() > MAX_KMER_LEN`, or any byte is
    /// ambiguous/non-ACGT (such as `'N'`).
    #[inline]
    #[must_use]
    pub fn from_slice(seq: &[u8]) -> Option<Self> {
        let k = seq.len();
        if k == 0 || k > MAX_KMER_LEN {
            return None;
        }
        let mut w0 = 0u64;
        let mut w1 = 0u64;
        let mut w2 = 0u64;
        for &b in seq {
            let bits = encode_acgt_base(b)?;
            w0 = (w0 << 2) | (w1 >> 62);
            w1 = (w1 << 2) | (w2 >> 62);
            w2 = (w2 << 2) | u64::from(bits);
        }
        Some(Self([w0, w1, w2]))
    }

    /// Shifts `self` left by 2 bits, appends ASCII `base` (`A/C/G/T`, case-insensitive) at
    /// the 3' LSB, and masks to `2 * k` bits.
    ///
    /// Returns `None` if `k == 0`, `k > MAX_KMER_LEN`, or `base` is not `A/C/G/T`.
    #[inline]
    #[must_use]
    pub fn push_base(self, base: u8, k: usize) -> Option<Self> {
        let [m0, m1, m2] = kmer_mask(k)?;
        let bits = encode_acgt_base(base)?;
        Some(self.push_2bit_masked(bits, [m0, m1, m2]))
    }

    #[inline]
    const fn push_2bit_masked(self, bits: u8, mask: [u64; 3]) -> Self {
        let [w0, w1, w2] = self.0;
        let [m0, m1, m2] = mask;
        let nw0 = ((w0 << 2) | (w1 >> 62)) & m0;
        let nw1 = ((w1 << 2) | (w2 >> 62)) & m1;
        let nw2 = ((w2 << 2) | ((bits & 3) as u64)) & m2;
        Self([nw0, nw1, nw2])
    }

    /// Computes the exact Watson-Crick reverse complement of a `k`-mer in `O(1)` bit-parallel
    /// word operations, guarding all `64`-bit and `128`-bit word-boundary shifts.
    ///
    /// Returns `None` if `k == 0 || k > MAX_KMER_LEN`.
    #[inline]
    #[must_use]
    pub fn revcomp(self, k: usize) -> Option<Self> {
        let [m0, m1, m2] = kmer_mask(k)?;
        let [w0, w1, w2] = self.0;
        // Complement (`!word` because A=00 <-> T=11, C=01 <-> G=10) and reverse 32 crumbs/word.
        let r0 = reverse_crumbs_u64(!w2);
        let r1 = reverse_crumbs_u64(!w1);
        let r2 = reverse_crumbs_u64(!w0);

        // `k` is in `1..=95`, so `shift = 192 - 2 * k` is in `2..=190` (always even).
        let shift = 192 - (k * 2);
        let (out0, out1, out2) = if shift >= 128 {
            let s = shift - 128; // 0..=62 (s == 0 when k == 32)
            (0u64, 0u64, r0 >> s)
        } else if shift >= 64 {
            let s = shift - 64; // 0..=62 (s == 0 when k == 64)
            let lo = if s == 0 {
                r1
            } else {
                (r1 >> s) | (r0 << (64 - s))
            };
            (0u64, r0 >> s, lo)
        } else {
            let s = shift; // 2..=62 (k in 65..=95)
            (
                r0 >> s,
                (r1 >> s) | (r0 << (64 - s)),
                (r2 >> s) | (r1 << (64 - s)),
            )
        };
        Some(Self([out0 & m0, out1 & m1, out2 & m2]))
    }

    /// Returns `min(self, self.revcomp(k))` under lexicographical 2-bit order (`A < C < G < T`).
    ///
    /// Returns `None` if `k == 0 || k > MAX_KMER_LEN`.
    #[inline]
    #[must_use]
    pub fn canonical(self, k: usize) -> Option<Self> {
        let [m0, m1, m2] = kmer_mask(k)?;
        let [w0, w1, w2] = self.0;
        let forward = Self([w0 & m0, w1 & m1, w2 & m2]);
        let rc = forward.revcomp(k)?;
        Some(forward.min(rc))
    }

    /// Returns the 3'-most (last) ASCII base (`A/C/G/T`) of `self`.
    #[inline]
    #[must_use]
    pub const fn last_base(self) -> u8 {
        let [_, _, w2] = self.0;
        decode_2bit_base(w2)
    }

    /// Decodes a `k`-mer back into an uppercase ASCII `Vec<u8>` of length `k`.
    ///
    /// Returns `None` if `k == 0 || k > MAX_KMER_LEN`.
    #[must_use]
    pub fn to_bytes(self, k: usize) -> Option<Vec<u8>> {
        let [m0, m1, m2] = kmer_mask(k)?;
        let [s0, s1, s2] = self.0;
        let mut w0 = s0 & m0;
        let mut w1 = s1 & m1;
        let mut w2 = s2 & m2;
        let mut out = vec![b'A'; k];
        for slot in out.iter_mut().rev() {
            *slot = decode_2bit_base(w2);
            w2 = (w2 >> 2) | (w1 << 62);
            w1 = (w1 >> 2) | (w0 << 62);
            w0 >>= 2;
        }
        Some(out)
    }
}

/// Zero-allocation base-quality slice wrapper distinguishing raw numeric Phred scores
/// (`0..=93`, e.g. binary BAM/CRAM `noodles` `QualityScores`) from ASCII Phred+33 bytes
/// (`'!'..='~'`, e.g. `SamRecord::quality_scores` and SAM/FASTQ records).
///
/// An empty slice (`&[]`, representing missing `QUAL = *` in SAM/BAM/CRAM) is treated by
/// [`KmerIter::new`] and [`scan_read_kmer_jumps`] as unmasked (equivalent to `None`), whereas
/// a non-empty truncated quality slice (`0 < q.len() < seq.len()`) masks trailing bases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QualSlice<'a> {
    /// Raw numeric Phred quality scores (`0..=93`).
    Raw(&'a [u8]),
    /// ASCII Phred+33 quality bytes (`'!'..='~'`), decoded in-register via `b.saturating_sub(33)`.
    Phred33(&'a [u8]),
}

impl<'a> QualSlice<'a> {
    /// Underlying byte slice length.
    #[inline]
    #[must_use]
    pub const fn len(self) -> usize {
        match self {
            Self::Raw(q) | Self::Phred33(q) => q.len(),
        }
    }

    /// Returns `true` when the underlying slice is empty (`QUAL = *`).
    #[inline]
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.len() == 0
    }

    /// Returns the decoded raw Phred score at 0-based `idx`, or `None` if out of bounds.
    #[inline]
    #[must_use]
    pub fn phred_at(self, idx: usize) -> Option<u8> {
        match self {
            Self::Raw(q) => q.get(idx).copied(),
            Self::Phred33(q) => q.get(idx).map(|&b| b.saturating_sub(33)),
        }
    }
}

/// Rolling `O(1)`-per-base k-mer iterator yielding `(0_based_read_offset, Kmer192)`.
///
/// Base quality scores are supplied via [`QualSlice::Raw`] (`0..=93`) or [`QualSlice::Phred33`]
/// (`'!'..='~'`) with zero heap allocation; empty `&[]` (`QUAL = *`) is treated as unmasked
/// like `None`. Any non-ACGT base (such as `'N'`) or base with decoded Phred `< min_base_q`
/// resets the rolling window so no yielded `k`-mer ever spans an ambiguous or low-quality base.
#[derive(Clone, Debug)]
pub struct KmerIter<'a> {
    seq: &'a [u8],
    qual: Option<QualSlice<'a>>,
    k: usize,
    min_base_q: u8,
    mask: [u64; 3],
    pos: usize,
    valid_run: usize,
    current: Kmer192,
}

impl<'a> KmerIter<'a> {
    /// Creates a rolling `k`-mer iterator over `seq` filtering bases below `min_base_q`.
    ///
    /// Passing `Some(QualSlice::Raw(&[]))` or `Some(QualSlice::Phred33(&[]))` (`QUAL = *`) is
    /// treated as unmasked (`None`). If `k == 0`, `k > MAX_KMER_LEN`, or `seq.len() < k`, the
    /// returned iterator is empty.
    #[inline]
    #[must_use]
    pub fn new(seq: &'a [u8], qual: Option<QualSlice<'a>>, k: usize, min_base_q: u8) -> Self {
        let Some(mask) = kmer_mask(k).filter(|_| seq.len() >= k) else {
            return Self {
                seq: &[],
                qual: None,
                k: 0,
                min_base_q,
                mask: [0, 0, 0],
                pos: 0,
                valid_run: 0,
                current: Kmer192::ZERO,
            };
        };
        let normalized_qual = qual.filter(|q| !q.is_empty());
        Self {
            seq,
            qual: normalized_qual,
            k,
            min_base_q,
            mask,
            pos: 0,
            valid_run: 0,
            current: Kmer192::ZERO,
        }
    }

    /// Creates a rolling `k`-mer iterator over `seq` without base-quality filtering
    /// (for example, when indexing a reference FASTA slice).
    #[inline]
    #[must_use]
    pub fn without_qual(seq: &'a [u8], k: usize) -> Self {
        Self::new(seq, None, k, 0)
    }
}

impl Iterator for KmerIter<'_> {
    type Item = (usize, Kmer192);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while let Some(&base) = self.seq.get(self.pos) {
            let idx = self.pos;
            self.pos += 1;

            let qual_ok = match self.qual {
                None => true,
                Some(q) => q
                    .phred_at(idx)
                    .is_some_and(|score| score >= self.min_base_q),
            };
            let Some(bits) = qual_ok.then(|| encode_acgt_base(base)).flatten() else {
                self.valid_run = 0;
                self.current = Kmer192::ZERO;
                continue;
            };

            self.current = self.current.push_2bit_masked(bits, self.mask);
            self.valid_run += 1;
            if self.valid_run >= self.k {
                let start_offset = (idx + 1) - self.k;
                return Some((start_offset, self.current));
            }
        }
        None
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        if self.k == 0 {
            return (0, Some(0));
        }
        let rem_bases = self.seq.len().saturating_sub(self.pos);
        let warmup = self.k.saturating_sub(self.valid_run).saturating_sub(1);
        (0, Some(rem_bases.saturating_sub(warmup)))
    }
}

impl FusedIterator for KmerIter<'_> {}

/// Converts a SAM/FASTQ ASCII Phred+33 quality slice (`'!'..='~'`) into raw numeric Phred
/// bytes (`0..=93`) suitable for [`QualSlice::Raw`].
///
/// Prefer [`QualSlice::Phred33`] on hot read-scanning paths to avoid allocating a `Vec<u8>`.
#[inline]
#[must_use]
pub fn decode_phred33(ascii_qual: &[u8]) -> Vec<u8> {
    ascii_qual.iter().map(|&b| b.saturating_sub(33)).collect()
}

/// Orientation of a read k-mer hit relative to the forward (`+`) reference slice.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum KmerStrand {
    /// Matches the forward (`+`) reference strand.
    Forward,
    /// Matches the reverse-complement (`-`) reference strand.
    Reverse,
}

/// Forward-strand reference position entry in [`RefKmerIndex`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefKmerPos {
    /// Occurs uniquely at this 1-based forward reference start position.
    Unique(Pos1),
    /// Occurs two or more times across the indexed reference window (masked against repeat FPs).
    Ambiguous,
}

/// Strand-resolved lookup outcome against [`RefKmerIndex`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefKmerHit {
    /// Uniquely matches `(pos, strand)` with no competing direct or inverted repeat in the window.
    Unique { pos: Pos1, strand: KmerStrand },
    /// Matches a repeated or self-palindromic/inverted-repeat k-mer in the window.
    Ambiguous,
}

/// `FiLT3r`-style deterministic local reference k-mer index backed strictly by [`BTreeMap`].
///
/// Repeated forward k-mers are marked [`RefKmerPos::Ambiguous`], and [`Self::lookup_stranded`]
/// additionally treats inverted-repeat and self-palindrome collisions (where both `kmer` and
/// `kmer.revcomp(k)` exist in the reference window, such as subtelomeric inverted `Alu` pairs in
/// Issue `#234`) as [`RefKmerHit::Ambiguous`].
#[derive(Clone, Debug)]
pub struct RefKmerIndex {
    k: usize,
    ref_start: Pos1,
    ref_len: usize,
    table: BTreeMap<Kmer192, RefKmerPos>,
}

impl RefKmerIndex {
    /// Indexes all contiguous `ACGT` `k`-mers of `ref_seq` anchored at 1-based `ref_start`.
    ///
    /// # Errors
    /// Returns [`VardictError::Parse`] if:
    /// - `k == 0` or `k > MAX_KMER_LEN` (`95`);
    /// - `ref_start.0 == 0` (1-based genomic coordinates must be `>= 1`);
    /// - `ref_seq.len() > MAX_REF_KMER_WINDOW_BP` (`1,048,576 bp`); or
    /// - `ref_start.0 + (ref_seq.len() - 1)` overflows `u32`.
    pub fn build(ref_seq: &[u8], ref_start: Pos1, k: usize) -> Result<Self, VardictError> {
        if k == 0 || k > MAX_KMER_LEN {
            return Err(VardictError::Parse(format!(
                "RefKmerIndex k must be in 1..={MAX_KMER_LEN} (got {k})"
            )));
        }
        if ref_start.0 == 0 {
            return Err(VardictError::Parse(
                "RefKmerIndex ref_start must be >= 1 (got Pos1(0))".to_string(),
            ));
        }
        if ref_seq.len() > MAX_REF_KMER_WINDOW_BP {
            return Err(VardictError::Parse(format!(
                "RefKmerIndex reference window ({} bp) exceeds MAX_REF_KMER_WINDOW_BP ({MAX_REF_KMER_WINDOW_BP} bp)",
                ref_seq.len()
            )));
        }
        let end_ok = u32::try_from(ref_seq.len().saturating_sub(1))
            .ok()
            .and_then(|max_off| ref_start.0.checked_add(max_off));
        if end_ok.is_none() {
            return Err(VardictError::Parse(format!(
                "RefKmerIndex reference window end overflows u32 (ref_start={}, len={})",
                ref_start.0,
                ref_seq.len()
            )));
        }

        let mut table: BTreeMap<Kmer192, RefKmerPos> = BTreeMap::new();
        for (offset, kmer) in KmerIter::without_qual(ref_seq, k) {
            let off_u32 = u32::try_from(offset).unwrap_or(u32::MAX);
            let pos = Pos1(ref_start.0.saturating_add(off_u32));
            table
                .entry(kmer)
                .and_modify(|e| *e = RefKmerPos::Ambiguous)
                .or_insert(RefKmerPos::Unique(pos));
        }
        Ok(Self {
            k,
            ref_start,
            ref_len: ref_seq.len(),
            table,
        })
    }

    /// Indexed k-mer size (`1..=MAX_KMER_LEN`).
    #[inline]
    #[must_use]
    pub const fn k(&self) -> usize {
        self.k
    }

    /// 1-based genomic start coordinate of the indexed reference slice.
    #[inline]
    #[must_use]
    pub const fn ref_start(&self) -> Pos1 {
        self.ref_start
    }

    /// Length in base pairs of the indexed reference slice.
    #[inline]
    #[must_use]
    pub const fn ref_len(&self) -> usize {
        self.ref_len
    }

    /// Total distinct forward `k`-mers stored in the index (unique + ambiguous).
    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.table.len()
    }

    /// Returns `true` when the index contains zero valid `k`-mers.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.table.is_empty()
    }

    /// Returns the underlying ordered `BTreeMap<Kmer192, RefKmerPos>`.
    #[inline]
    #[must_use]
    pub const fn map(&self) -> &BTreeMap<Kmer192, RefKmerPos> {
        &self.table
    }

    /// Looks up `kmer` strictly on the forward (`+`) reference strand.
    #[inline]
    #[must_use]
    pub fn lookup(&self, kmer: Kmer192) -> Option<RefKmerPos> {
        self.table.get(&kmer).copied()
    }

    /// Looks up `kmer` across both `+` and `-` reference strands, marking direct repeats,
    /// palindromes, and inverted-repeat collisions as [`RefKmerHit::Ambiguous`].
    #[inline]
    #[must_use]
    pub fn lookup_stranded(&self, kmer: Kmer192) -> Option<RefKmerHit> {
        let fwd = self.table.get(&kmer).copied();
        let rev = kmer
            .revcomp(self.k)
            .and_then(|rc| self.table.get(&rc).copied());
        match (fwd, rev) {
            (Some(RefKmerPos::Unique(pos)), None) => Some(RefKmerHit::Unique {
                pos,
                strand: KmerStrand::Forward,
            }),
            (None, Some(RefKmerPos::Unique(pos))) => Some(RefKmerHit::Unique {
                pos,
                strand: KmerStrand::Reverse,
            }),
            (None, None) => None,
            _ => Some(RefKmerHit::Ambiguous),
        }
    }
}

/// Structural classification of a reference k-mer diagonal jump within a single read.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum JumpKind {
    /// Backward jump on the reference with net sequence gain (`len_delta_bp > 0`, `bp_right <= bp_left`),
    /// characteristic of `FLT3-ITD` and tandem duplications (with or without non-templated spacer bases).
    TandemDuplication,
    /// Net sequence insertion (`len_delta_bp > 0`, `bp_right > bp_left`) without duplicated reference span.
    Insertion,
    /// Forward skip on the reference with net sequence loss (`len_delta_bp < 0`), e.g. `CALR` 52 bp deletion.
    Deletion,
    /// Orientation switch (`Forward <-> Reverse`) across a fold-back or inversion breakpoint.
    Inversion,
}

/// Single-read `FiLT3r`-style k-mer coordinate jump between two maximal co-linear reference runs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct KmerJump {
    /// Event class inferred from strand transition and diagonal displacement.
    pub kind: JumpKind,
    /// Canonical 1-based reference breakpoint at the 3' end of the upstream anchor.
    pub bp_left: Pos1,
    /// Canonical 1-based reference breakpoint at the 5' start of the downstream anchor.
    pub bp_right: Pos1,
    /// Signed haplotype length delta (`> 0` duplication/insertion, `< 0` deletion; inversion span for `Inversion`).
    ///
    /// Computed as `(q_right - q_left) - (ref_right - ref_left)` on `+` reads (and the strand-symmetric
    /// dual on `-` reads), which is invariant to both microhomology overlap and non-templated spacers.
    pub len_delta_bp: i64,
    /// Signed read base separation `q_right - (q_left + k)` between flanking anchor k-mers:
    /// `> 0` = non-templated spacer length, `0` = blunt junction, `< 0` = microhomology length (`-query_gap_bp`).
    pub query_gap_bp: i64,
    /// 0-based read offset of the last k-mer in the left anchor run.
    pub left_read_offset: usize,
    /// 0-based read offset of the first k-mer in the right anchor run.
    pub right_read_offset: usize,
    /// Number of unique reference k-mers in the left co-linear anchor run.
    pub left_kmer_count: u32,
    /// Number of unique reference k-mers in the right co-linear anchor run.
    pub right_kmer_count: u32,
    /// Reference strand of the left anchor run.
    pub left_strand: KmerStrand,
    /// Reference strand of the right anchor run.
    pub right_strand: KmerStrand,
}

#[derive(Clone, Copy, Debug)]
struct AnchorRun {
    strand: KmerStrand,
    first_read_offset: usize,
    first_ref_pos: Pos1,
    last_read_offset: usize,
    last_ref_pos: Pos1,
    kmer_count: u32,
}

impl AnchorRun {
    #[inline]
    fn is_colinear_with(&self, read_offset: usize, ref_pos: Pos1, strand: KmerStrand) -> bool {
        if self.strand != strand || read_offset <= self.last_read_offset {
            return false;
        }
        match strand {
            KmerStrand::Forward => {
                (i64::from(ref_pos.0) - (read_offset as i64))
                    == (i64::from(self.last_ref_pos.0) - (self.last_read_offset as i64))
            }
            KmerStrand::Reverse => {
                (i64::from(ref_pos.0) + (read_offset as i64))
                    == (i64::from(self.last_ref_pos.0) + (self.last_read_offset as i64))
            }
        }
    }
}

#[inline]
const fn classify_same_strand_jump(bp_left: Pos1, bp_right: Pos1, len_delta_bp: i64) -> JumpKind {
    if len_delta_bp < 0 {
        JumpKind::Deletion
    } else if bp_right.0 <= bp_left.0 {
        JumpKind::TandemDuplication
    } else {
        JumpKind::Insertion
    }
}

#[inline]
fn build_jump_between_runs(left: AnchorRun, right: AnchorRun, k: usize) -> Option<KmerJump> {
    let k_u32 = u32::try_from(k).ok()?;
    let k_minus_1 = k_u32.saturating_sub(1);
    let query_gap_bp =
        (right.first_read_offset as i64) - (left.last_read_offset.saturating_add(k) as i64);
    let delta_q = (right.first_read_offset as i64) - (left.last_read_offset as i64);

    let (kind, bp_left, bp_right, len_delta_bp) = match (left.strand, right.strand) {
        (KmerStrand::Forward, KmerStrand::Forward) => {
            let delta_ref = i64::from(right.first_ref_pos.0) - i64::from(left.last_ref_pos.0);
            let len_delta_bp = delta_q - delta_ref;
            if len_delta_bp == 0 {
                return None;
            }
            let bp_left = Pos1(left.last_ref_pos.0.saturating_add(k_minus_1));
            let bp_right = right.first_ref_pos;
            (
                classify_same_strand_jump(bp_left, bp_right, len_delta_bp),
                bp_left,
                bp_right,
                len_delta_bp,
            )
        }
        (KmerStrand::Reverse, KmerStrand::Reverse) => {
            // Canonicalize a reverse-complemented read to `+`-strand genomic endpoint order so
            // forward and reverse-complement reads supporting the same variant share identical
            // `(kind, bp_left, bp_right, len_delta_bp)` keys.
            let delta_ref = i64::from(right.first_ref_pos.0) - i64::from(left.last_ref_pos.0);
            let len_delta_bp = delta_q + delta_ref;
            if len_delta_bp == 0 {
                return None;
            }
            let bp_left = Pos1(right.first_ref_pos.0.saturating_add(k_minus_1));
            let bp_right = left.last_ref_pos;
            (
                classify_same_strand_jump(bp_left, bp_right, len_delta_bp),
                bp_left,
                bp_right,
                len_delta_bp,
            )
        }
        (KmerStrand::Forward, KmerStrand::Reverse) => {
            let bp1 = Pos1(left.last_ref_pos.0.saturating_add(k_minus_1));
            let bp2 = Pos1(right.first_ref_pos.0.saturating_add(k_minus_1));
            let (bp_left, bp_right) = (bp1.min(bp2), bp1.max(bp2));
            let len_delta_bp = i64::from(bp_right.0) - i64::from(bp_left.0);
            (JumpKind::Inversion, bp_left, bp_right, len_delta_bp)
        }
        (KmerStrand::Reverse, KmerStrand::Forward) => {
            let bp1 = left.last_ref_pos;
            let bp2 = right.first_ref_pos;
            let (bp_left, bp_right) = (bp1.min(bp2), bp1.max(bp2));
            let len_delta_bp = i64::from(bp_right.0) - i64::from(bp_left.0);
            (JumpKind::Inversion, bp_left, bp_right, len_delta_bp)
        }
    };

    Some(KmerJump {
        kind,
        bp_left,
        bp_right,
        len_delta_bp,
        query_gap_bp,
        left_read_offset: left.last_read_offset,
        right_read_offset: right.first_read_offset,
        left_kmer_count: left.kmer_count,
        right_kmer_count: right.kmer_count,
        left_strand: left.strand,
        right_strand: right.strand,
    })
}

/// Scans a single read against `index`, returning any `FiLT3r`-style reference k-mer jumps.
///
/// Co-linear reads (including wildtype reads carrying isolated SNVs, MNVs, or `Q < min_base_q`
/// masked bases) perform **zero heap allocations** and return an empty `Vec`.
///
/// `qual` accepts [`QualSlice::Raw`] (`0..=93`) or [`QualSlice::Phred33`] (`'!'..='~'`) with
/// zero allocation; empty `&[]` (`QUAL = *`) is treated as unmasked like `None`.
#[must_use]
pub fn scan_read_kmer_jumps(
    seq: &[u8],
    qual: Option<QualSlice<'_>>,
    min_base_q: u8,
    index: &RefKmerIndex,
) -> Vec<KmerJump> {
    let mut first_run: Option<AnchorRun> = None;
    let mut extra_runs: Vec<AnchorRun> = Vec::new();

    for (read_offset, kmer) in KmerIter::new(seq, qual, index.k(), min_base_q) {
        let Some(RefKmerHit::Unique { pos, strand }) = index.lookup_stranded(kmer) else {
            continue;
        };

        let active = match extra_runs.last_mut() {
            Some(last) => Some(last),
            None => first_run.as_mut(),
        };
        match active {
            None => {
                first_run = Some(AnchorRun {
                    strand,
                    first_read_offset: read_offset,
                    first_ref_pos: pos,
                    last_read_offset: read_offset,
                    last_ref_pos: pos,
                    kmer_count: 1,
                });
            }
            Some(cur) if cur.is_colinear_with(read_offset, pos, strand) => {
                cur.last_read_offset = read_offset;
                cur.last_ref_pos = pos;
                cur.kmer_count = cur.kmer_count.saturating_add(1);
            }
            Some(_) => {
                extra_runs.push(AnchorRun {
                    strand,
                    first_read_offset: read_offset,
                    first_ref_pos: pos,
                    last_read_offset: read_offset,
                    last_ref_pos: pos,
                    kmer_count: 1,
                });
            }
        }
    }

    let Some(mut prev) = first_run else {
        return Vec::new();
    };
    if extra_runs.is_empty() {
        return Vec::new();
    }

    let mut jumps = Vec::with_capacity(extra_runs.len());
    for next_run in extra_runs {
        if let Some(j) = build_jump_between_runs(prev, next_run, index.k()) {
            jumps.push(j);
        }
        prev = next_run;
    }
    jumps
}

/// Deterministically aggregated multi-read k-mer jump breakpoint cluster.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct JumpCluster {
    /// Structural event kind.
    pub kind: JumpKind,
    /// Representative 1-based upstream reference breakpoint (tightest junction anchor).
    pub bp_left: Pos1,
    /// Representative 1-based downstream reference breakpoint (tightest junction anchor).
    pub bp_right: Pos1,
    /// Net haplotype length delta (`+ITD`/`+INS`, `-DEL`, or inversion span).
    pub len_delta_bp: i64,
    /// Signed `query_gap_bp` of the tightest representative anchor pair (`>0` spacer, `<0` microhomology).
    pub query_gap_bp: i64,
    /// Total supporting jump observations merged into this cluster.
    pub support_jumps: u32,
    /// Supporting jumps whose left anchor was on `KmerStrand::Forward`.
    pub fwd_jumps: u32,
    /// Supporting jumps whose left anchor was on `KmerStrand::Reverse`.
    pub rev_jumps: u32,
    /// Maximum `min(left_kmer_count, right_kmer_count)` observed across supporting jumps.
    pub max_min_flank_kmers: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct ExactJumpKey {
    kind: JumpKind,
    len_delta_bp: i64,
    bp_left: Pos1,
    bp_right: Pos1,
}

#[derive(Clone, Copy, Debug)]
struct ExactBucket {
    query_gap_bp: i64,
    support_jumps: u32,
    fwd_jumps: u32,
    rev_jumps: u32,
    max_min_flank_kmers: u32,
}

#[derive(Clone, Debug)]
struct WorkingCluster {
    cluster: JumpCluster,
    rep_support: u32,
}

/// Aggregates read-level [`KmerJump`] observations into deterministic breakpoint clusters
/// without any `HashMap` iteration.
///
/// Same-strand jumps sharing `(JumpKind, len_delta_bp)` — and [`JumpKind::Inversion`] jumps
/// regardless of anchor-backoff span delta — whose `(bp_left, bp_right)` both lie within
/// `<= max_bp_jitter` bp are merged into the tightest signed `query_gap_bp` representative
/// (tie-broken by the representative bucket's own `rep_support`), while co-occurring subclones
/// with distinct `len_delta_bp` (such as `75 bp`, `126 bp`, and `213 bp` ITDs in `SRR15006376`)
/// never collide.
#[must_use]
pub fn aggregate_jump_clusters(jumps: &[KmerJump], max_bp_jitter: u32) -> Vec<JumpCluster> {
    if jumps.is_empty() {
        return Vec::new();
    }

    // Pass 1: exact deterministic tally in `BTreeMap`.
    let mut exact: BTreeMap<ExactJumpKey, ExactBucket> = BTreeMap::new();
    for j in jumps {
        let key = ExactJumpKey {
            kind: j.kind,
            len_delta_bp: j.len_delta_bp,
            bp_left: j.bp_left,
            bp_right: j.bp_right,
        };
        let min_flank = j.left_kmer_count.min(j.right_kmer_count);
        let is_fwd = matches!(j.left_strand, KmerStrand::Forward);
        exact
            .entry(key)
            .and_modify(|b| {
                b.support_jumps = b.support_jumps.saturating_add(1);
                if is_fwd {
                    b.fwd_jumps = b.fwd_jumps.saturating_add(1);
                } else {
                    b.rev_jumps = b.rev_jumps.saturating_add(1);
                }
                if j.query_gap_bp < b.query_gap_bp {
                    b.query_gap_bp = j.query_gap_bp;
                }
                b.max_min_flank_kmers = b.max_min_flank_kmers.max(min_flank);
            })
            .or_insert(ExactBucket {
                query_gap_bp: j.query_gap_bp,
                support_jumps: 1,
                fwd_jumps: u32::from(is_fwd),
                rev_jumps: u32::from(!is_fwd),
                max_min_flank_kmers: min_flank,
            });
    }

    // Pass 2: group by `(kind, len_delta_bp)` (with `Inversion` grouped under `0` so anchor
    // backoff shifting `bp_right - bp_left` still merges within `max_bp_jitter`), preferring
    // smaller signed `query_gap_bp` then higher representative-bucket `rep_support`.
    let mut by_event: BTreeMap<(JumpKind, i64), Vec<WorkingCluster>> = BTreeMap::new();
    for (key, bucket) in exact {
        let group_delta = if key.kind == JumpKind::Inversion {
            0
        } else {
            key.len_delta_bp
        };
        let clusters = by_event.entry((key.kind, group_delta)).or_default();

        let merged_into_existing = clusters.iter_mut().find(|w| {
            w.cluster.bp_left.0.abs_diff(key.bp_left.0) <= max_bp_jitter
                && w.cluster.bp_right.0.abs_diff(key.bp_right.0) <= max_bp_jitter
        });

        if let Some(w) = merged_into_existing {
            let candidate_tighter = bucket.query_gap_bp < w.cluster.query_gap_bp
                || (bucket.query_gap_bp == w.cluster.query_gap_bp
                    && bucket.support_jumps > w.rep_support);
            if candidate_tighter {
                w.cluster.bp_left = key.bp_left;
                w.cluster.bp_right = key.bp_right;
                w.cluster.len_delta_bp = key.len_delta_bp;
                w.cluster.query_gap_bp = bucket.query_gap_bp;
                w.rep_support = bucket.support_jumps;
            }
            w.cluster.support_jumps = w.cluster.support_jumps.saturating_add(bucket.support_jumps);
            w.cluster.fwd_jumps = w.cluster.fwd_jumps.saturating_add(bucket.fwd_jumps);
            w.cluster.rev_jumps = w.cluster.rev_jumps.saturating_add(bucket.rev_jumps);
            w.cluster.max_min_flank_kmers = w
                .cluster
                .max_min_flank_kmers
                .max(bucket.max_min_flank_kmers);
        } else {
            clusters.push(WorkingCluster {
                cluster: JumpCluster {
                    kind: key.kind,
                    bp_left: key.bp_left,
                    bp_right: key.bp_right,
                    len_delta_bp: key.len_delta_bp,
                    query_gap_bp: bucket.query_gap_bp,
                    support_jumps: bucket.support_jumps,
                    fwd_jumps: bucket.fwd_jumps,
                    rev_jumps: bucket.rev_jumps,
                    max_min_flank_kmers: bucket.max_min_flank_kmers,
                },
                rep_support: bucket.support_jumps,
            });
        }
    }

    // Pass 3: deterministic coordinate-ordered emission via pre-sized `Vec` + `sort_by_key`
    // (preserving swapped-endpoint clusters that share `(min, max, kind, len_delta_bp)`).
    let total_clusters = by_event.values().map(Vec::len).sum();
    let mut ordered = Vec::with_capacity(total_clusters);
    for (_, clusters) in by_event {
        ordered.extend(clusters.into_iter().map(|w| w.cluster));
    }
    ordered.sort_by_key(|c| {
        (
            c.bp_left.min(c.bp_right),
            c.bp_left.max(c.bp_right),
            c.bp_left,
            c.bp_right,
            c.kind,
            c.len_delta_bp,
        )
    });
    ordered
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Real-data provenance:
    /// Reference slice `chr13:28033853-28034320` (`468 bp`, `GRCh38.d1.vd1.fa`, *FLT3* exons 14–15)
    /// extracted verbatim from `m0_itd_calr.json` (`task4_verbatim_real_read_test_tuples`).
    const FLT3_EX14_15_START1: Pos1 = Pos1(28_033_853);
    const FLT3_EX14_15_SEQ: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAA";

    /// Real-data provenance:
    /// Reference slice `chr19:12943650-12943938` (`289 bp`, `GRCh38.d1.vd1.fa`, *CALR* exon 9)
    /// extracted verbatim from `m0_itd_calr.json` (`C06_D4_SRR30868984_CALR_52D`).
    const CALR_EX9_START1: Pos1 = Pos1(12_943_650);
    const CALR_EX9_SEQ: &[u8] = b"TGATGTCGGGGGCGGGCAGGGCTGGCAGGGGGCAAGGCCCTGAGGTGTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGCCAAGGACGAGCTGTAGAGAGGCCTGCCTCCAGGGCTGGACT";

    #[derive(Clone, Copy)]
    struct RealReadTuple {
        qname: &'static str,
        seq: &'static [u8],
        ascii_qual: &'static [u8],
    }

    fn naive_revcomp_bytes(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b.to_ascii_uppercase() {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    #[test]
    fn adaptive_k_ladder_always_retains_k31_across_read_lengths() {
        for rl in [0, 75, 100, 101, 120, 125] {
            let ladder = adaptive_k_ladder(rl);
            assert_eq!(ladder, &[31, 45, 55], "RL={rl}");
            assert_eq!(ladder[0], 31);
        }
        for rl in [126, 150, 151, 250, 10_000] {
            let ladder = adaptive_k_ladder(rl);
            assert_eq!(ladder, &[31, 55, 75, 95], "RL={rl}");
            assert_eq!(ladder[0], 31);
        }
    }

    /// Real-data provenance:
    /// Exercises `Kmer192` round-trip (`words()`, `from_slice`, `push_base`, `revcomp`,
    /// `canonical`, `last_base`, `to_bytes`), `KmerIter` `size_hint` + `FusedIterator`, and
    /// `RefKmerIndex` bounds/cap checks (`MAX_REF_KMER_WINDOW_BP`, `Pos1(0)`, `u32` overflow, and
    /// all accessors) on subsequences of `FLT3_EX14_15_SEQ` (`chr13:28033853-28034320`, `GRCh38.d1.vd1.fa`).
    #[test]
    fn kmer192_word_boundaries_accessors_size_hint_fused_and_window_cap() {
        assert_eq!(MAX_KMER_LEN, 95);
        assert_eq!(MAX_REF_KMER_WINDOW_BP, 1_048_576);
        assert_eq!(DEFAULT_MIN_BASE_Q, 10);
        assert_eq!(Kmer192::ZERO.words(), [0, 0, 0]);

        // Reject k == 0 and k == 96 (> MAX_KMER_LEN), Pos1(0), u32 end overflow, and > MAX_REF_KMER_WINDOW_BP.
        assert!(Kmer192::from_slice(b"").is_none());
        assert!(Kmer192::from_slice(&FLT3_EX14_15_SEQ[..96]).is_none());
        let seed1 = Kmer192::from_slice(b"A").unwrap();
        assert_eq!(seed1.words(), [0, 0, 0]);
        assert!(seed1.push_base(b'C', 0).is_none());
        assert!(seed1.push_base(b'C', 96).is_none());
        assert!(seed1.revcomp(0).is_none());
        assert!(seed1.revcomp(96).is_none());
        assert!(seed1.canonical(0).is_none());
        assert!(seed1.canonical(96).is_none());
        assert!(seed1.to_bytes(0).is_none());
        assert!(seed1.to_bytes(96).is_none());

        let mut empty_iter = KmerIter::without_qual(FLT3_EX14_15_SEQ, 0);
        assert_eq!(empty_iter.size_hint(), (0, Some(0)));
        assert_eq!(empty_iter.next(), None);
        assert_eq!(empty_iter.next(), None);
        assert_eq!(KmerIter::without_qual(FLT3_EX14_15_SEQ, 96).count(), 0);
        assert_eq!(
            KmerIter::without_qual(&FLT3_EX14_15_SEQ[..10], 31).size_hint(),
            (0, Some(0))
        );

        assert!(RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 0).is_err());
        assert!(RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 96).is_err());
        assert!(RefKmerIndex::build(FLT3_EX14_15_SEQ, Pos1(0), 31).is_err());
        assert!(RefKmerIndex::build(&FLT3_EX14_15_SEQ[..10], Pos1(u32::MAX - 4), 5).is_err());
        let oversized_flt3: Vec<u8> = FLT3_EX14_15_SEQ
            .iter()
            .copied()
            .cycle()
            .take(MAX_REF_KMER_WINDOW_BP + 1)
            .collect();
        assert!(RefKmerIndex::build(&oversized_flt3, FLT3_EX14_15_START1, 31).is_err());

        // Verify RefKmerIndex accessors on both empty (< k) and populated real FLT3 slices.
        let short_idx =
            RefKmerIndex::build(&FLT3_EX14_15_SEQ[..16], FLT3_EX14_15_START1, 31).unwrap();
        assert_eq!(short_idx.k(), 31);
        assert_eq!(short_idx.ref_start(), FLT3_EX14_15_START1);
        assert_eq!(short_idx.ref_len(), 16);
        assert_eq!(short_idx.len(), 0);
        assert!(short_idx.is_empty());
        assert!(short_idx.map().is_empty());

        let flt3_idx = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 31).unwrap();
        assert_eq!(flt3_idx.k(), 31);
        assert_eq!(flt3_idx.ref_start(), FLT3_EX14_15_START1);
        assert_eq!(flt3_idx.ref_len(), FLT3_EX14_15_SEQ.len());
        assert_eq!(flt3_idx.len(), flt3_idx.map().len());
        assert!(!flt3_idx.is_empty());

        // Exhaustively verify k = 1, 31, 32, 33, 64, 65, 95 on real FLT3 exon 14-15 sequence,
        // including exact `size_hint` monotonic upper bounds and `FusedIterator` post-end behavior.
        let window = &FLT3_EX14_15_SEQ[..160];
        for k in [1usize, 31, 32, 33, 64, 65, 95] {
            let expected_total = window.len() - k + 1;
            let mut it = KmerIter::without_qual(window, k);
            assert_eq!(
                it.size_hint(),
                (0, Some(expected_total)),
                "initial size_hint k={k}"
            );
            let mut iter_kmers = Vec::new();
            while let Some(item) = it.next() {
                iter_kmers.push(item);
                let (_, upper) = it.size_hint();
                assert_eq!(
                    upper,
                    Some(expected_total - iter_kmers.len()),
                    "mid size_hint k={k}"
                );
            }
            assert_eq!(it.size_hint(), (0, Some(0)));
            assert_eq!(
                it.next(),
                None,
                "FusedIterator must stay None after exhaustion"
            );
            assert_eq!(it.next(), None);
            assert_eq!(iter_kmers.len(), expected_total, "k={k}");

            let mut rolling = Kmer192::from_slice(&window[..k]).unwrap();
            for (offset, &(iter_off, iter_kmer)) in iter_kmers.iter().enumerate() {
                assert_eq!(iter_off, offset, "k={k}");
                let slice = &window[offset..offset + k];
                let direct = Kmer192::from_slice(slice).unwrap();
                assert_eq!(
                    iter_kmer.words(),
                    direct.words(),
                    "words k={k} offset={offset}"
                );
                assert_eq!(rolling, direct, "rolling mismatch at k={k} offset={offset}");
                assert_eq!(direct.to_bytes(k).unwrap(), slice, "to_bytes k={k}");
                assert_eq!(direct.last_base(), slice[k - 1]);

                let expected_rc_bytes = naive_revcomp_bytes(slice);
                let rc = direct.revcomp(k).unwrap();
                assert_eq!(rc.to_bytes(k).unwrap(), expected_rc_bytes, "revcomp k={k}");
                assert_eq!(rc.revcomp(k).unwrap(), direct, "involution k={k}");

                let canon = direct.canonical(k).unwrap();
                assert_eq!(canon, rc.canonical(k).unwrap(), "canonical symmetry k={k}");
                let expected_canon_bytes = if slice <= expected_rc_bytes.as_slice() {
                    slice.to_vec()
                } else {
                    expected_rc_bytes
                };
                assert_eq!(
                    canon.to_bytes(k).unwrap(),
                    expected_canon_bytes,
                    "canon ord k={k}"
                );

                if let Some(&next_b) = window.get(offset + k) {
                    rolling = rolling.push_base(next_b, k).unwrap();
                }
            }
        }
    }

    /// Real-data provenance:
    /// Uses verbatim `C08-D3 SRR15006504.2540460` (`40S110M`, `69 bp` *FLT3*-ITD, Illumina
    /// 6-level binned QUAL `{2, 14, 21, 27, 32, 36}` where `'/'` = Phred `14`) from
    /// `m0_itd_calr.json` to verify:
    /// - zero-alloc `QualSlice::Phred33` vs `QualSlice::Raw` equivalence;
    /// - `QUAL = *` empty `&[]` (`Some(QualSlice::Raw(&[]))` and `Some(QualSlice::Phred33(&[]))`)
    ///   treated as unmasked identically to `None`;
    /// - type-level Phred+33 vs raw Phred safety (ASCII `'#'` = byte `35` is masked as `Q = 2`
    ///   under `QualSlice::Phred33` but kept as `Q = 35` under `QualSlice::Raw`);
    /// - truncated non-empty `0 < q.len() < seq.len()` masking trailing bases; and
    /// - `Q = 14` retention at `DEFAULT_MIN_BASE_Q = 10` vs `Q = 2` / `'N'` masking.
    #[test]
    fn kmer_iter_qual_slice_modes_star_empty_unmasked_q14_kept_and_n_masked() {
        let seq = b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG";
        let ascii_qual = b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA";
        let raw_qual = decode_phred33(ascii_qual);

        let qs_raw = QualSlice::Raw(&raw_qual);
        let qs_phred33 = QualSlice::Phred33(ascii_qual);
        assert_eq!(qs_raw.len(), seq.len());
        assert_eq!(qs_phred33.len(), seq.len());
        assert!(!qs_raw.is_empty());
        assert!((QualSlice::Raw(&[])).is_empty());
        assert!((QualSlice::Phred33(&[])).is_empty());
        assert_eq!(qs_raw.phred_at(1), Some(14));
        assert_eq!(qs_phred33.phred_at(1), Some(14));
        assert_eq!(qs_phred33.phred_at(seq.len()), None);

        // Confirm real read contains Q=14 ('/' -> 47 - 33 = 14) and zero bases < 10.
        assert!(raw_qual.contains(&14));
        assert!(raw_qual.iter().all(|&q| q >= DEFAULT_MIN_BASE_Q));

        // Zero-alloc `QualSlice::Phred33`, `QualSlice::Raw`, `None`, and empty `QUAL = *` (`&[]`)
        // must all yield the exact same 120 31-mers and exact same +69 bp ITD jump!
        let kmers_raw: Vec<_> = KmerIter::new(seq, Some(qs_raw), 31, DEFAULT_MIN_BASE_Q).collect();
        let kmers_p33: Vec<_> =
            KmerIter::new(seq, Some(qs_phred33), 31, DEFAULT_MIN_BASE_Q).collect();
        let kmers_star_raw: Vec<_> =
            KmerIter::new(seq, Some(QualSlice::Raw(&[])), 31, DEFAULT_MIN_BASE_Q).collect();
        let kmers_star_p33: Vec<_> =
            KmerIter::new(seq, Some(QualSlice::Phred33(&[])), 31, DEFAULT_MIN_BASE_Q).collect();
        assert_eq!(kmers_raw.len(), seq.len() - 31 + 1);
        assert_eq!(kmers_raw, kmers_p33);
        assert_eq!(kmers_raw, kmers_star_raw);
        assert_eq!(kmers_raw, kmers_star_p33);

        let idx = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 31).unwrap();
        let jumps_q10 = scan_read_kmer_jumps(seq, Some(qs_phred33), DEFAULT_MIN_BASE_Q, &idx);
        assert_eq!(jumps_q10.len(), 1);
        assert_eq!(jumps_q10[0].len_delta_bp, 69);
        assert_eq!(
            jumps_q10,
            scan_read_kmer_jumps(seq, Some(QualSlice::Phred33(&[])), DEFAULT_MIN_BASE_Q, &idx)
        );

        // At min_base_q = 15 (forbidden threshold), Q=14 bases shatter the 40S soft-clip anchor completely!
        let jumps_q15 = scan_read_kmer_jumps(seq, Some(qs_phred33), 15, &idx);
        assert!(
            jumps_q15.is_empty(),
            "Q>=15 shatters Illumina 6-level Q=14 junction anchor on SRR15006504.2540460"
        );

        // Verify Phred+33 vs Raw distinction on byte 35 ('#' = Phred+33 Q=2 vs Raw Q=35)
        // and verify non-empty truncated quality slice (`0 < q.len() < seq.len()`) masks tail bases.
        let wt_seq = &FLT3_EX14_15_SEQ[..120];
        let mut bytes_35_at_60 = vec![b'E'; wt_seq.len()];
        bytes_35_at_60[60] = b'#'; // ASCII 35 -> Phred+33 Q=2 (<10), Raw Q=35 (>=10)
        let p33_masked: Vec<_> = KmerIter::new(
            wt_seq,
            Some(QualSlice::Phred33(&bytes_35_at_60)),
            31,
            DEFAULT_MIN_BASE_Q,
        )
        .collect();
        let raw_unmasked: Vec<_> = KmerIter::new(
            wt_seq,
            Some(QualSlice::Raw(&bytes_35_at_60)),
            31,
            DEFAULT_MIN_BASE_Q,
        )
        .collect();
        assert_eq!(p33_masked.len(), (120 - 31 + 1) - 31);
        assert_eq!(raw_unmasked.len(), 120 - 31 + 1);
        assert!(p33_masked
            .iter()
            .all(|&(off, _)| off + 31 <= 60 || off > 60));
        assert!(scan_read_kmer_jumps(
            wt_seq,
            Some(QualSlice::Phred33(&bytes_35_at_60)),
            DEFAULT_MIN_BASE_Q,
            &idx
        )
        .is_empty());

        let truncated_p33: Vec<_> = KmerIter::new(
            wt_seq,
            Some(QualSlice::Phred33(&bytes_35_at_60[..40])),
            31,
            0,
        )
        .collect();
        assert_eq!(truncated_p33.len(), 40 - 31 + 1);

        // Ambiguous 'N' / 'n' rejected by Kmer192 and resets KmerIter cleanly.
        let mut seq_with_n = wt_seq.to_vec();
        seq_with_n[60] = b'N';
        assert!(Kmer192::from_slice(&seq_with_n[45..76]).is_none());
        let k30 = Kmer192::from_slice(&wt_seq[..31]).unwrap();
        assert!(k30.push_base(b'N', 31).is_none());
        assert!(k30.push_base(b'n', 31).is_none());
        let n_iter_kmers: Vec<_> = KmerIter::without_qual(&seq_with_n, 31).collect();
        assert_eq!(n_iter_kmers.len(), (120 - 31 + 1) - 31);
    }

    /// Real-data provenance:
    /// - Subtelomeric inverted *Alu* breakpoint slices from Issue `#234` (`P5_C12D4_FFG_IL_N_6h`,
    ///   `chr1:33944-34144` BP1 + `chr1:35266-35466` BP2, `GRCh38.d1.vd1.fa`, `m0_sink_dup.json`);
    /// - Unique even-`k` (`k = 8`) Watson-Crick self-palindrome `TCTGCAGA` occurring natively at
    ///   offset `402..410` (`chr13:28034255-28034262`) of `FLT3_EX14_15_SEQ` (`GRCh38.d1.vd1.fa`).
    #[test]
    fn ref_kmer_index_marks_direct_inverted_alu_and_even_k_palindromes_ambiguous() {
        const BP1_ALU_REF: &[u8] = b"GGTTCAAAGTCTTTGCTATTGTGAATACTGCCACAATAAACATACATGTGCATGTGTCTTTATAGTAGCACGATTTATAATCCTTTGGGTATATACCCTAAGACCTGGGACGCATTTAAAGCAGTGTGTAAAGAGACATTTATAGCACTAAATGCCCACAAGAGACCTCTGCCTGAGAACGTGGGTTTCAGCCTAAGAGTT";
        const BP2_ALU_REF: &[u8] = b"TTAATACTTACAAGAATTTGGTGGGGAAAATATTACCATCTTTCCCTTTTGTGATTGGAGAAAAATGAGGCTTTGAAGGGTTTAAGAACTTGCCCAAGGTCGGCCAGGTGCAGTGGCTCATGTCTATAATCCCAACACTTTGGGAGGCTGAGGTGGGAGGATCGCTTGAGGCCAGGAGTTCAAGACCAGCCTGAGCAACAT";
        // Verbatim clipped read at chr1:34045 (`19S84M`, K00139:400:HT3MKBBXX:6:1118:0:4288925)
        // whose 19 bp Alu clip `TGAGCCACTGCACCTGGCC` is an exact 17-mer revcomp match to BP2!
        const ALU_CLIP_17MER: &[u8] = b"TGAGCCACTGCACCTGG";

        // 1. Direct repeat in concatenated slice marks `RefKmerPos::Ambiguous`.
        let mut direct_dup_ref = BP1_ALU_REF.to_vec();
        direct_dup_ref.extend_from_slice(&BP1_ALU_REF[90..140]);
        let direct_idx = RefKmerIndex::build(&direct_dup_ref, Pos1(33_944), 17).unwrap();
        let repeated_kmer = Kmer192::from_slice(&BP1_ALU_REF[95..112]).unwrap();
        assert_eq!(
            direct_idx.lookup(repeated_kmer),
            Some(RefKmerPos::Ambiguous)
        );
        assert_eq!(
            direct_idx.lookup_stranded(repeated_kmer),
            Some(RefKmerHit::Ambiguous)
        );

        // 2. Inverted repeat: if a sequence appears `+` at BP1 and `-` (revcomp) at BP2,
        // `lookup_stranded` marks it `RefKmerHit::Ambiguous`.
        let clip_kmer = Kmer192::from_slice(ALU_CLIP_17MER).unwrap();
        let mut inv_repeat_ref = BP1_ALU_REF.to_vec();
        inv_repeat_ref.extend_from_slice(ALU_CLIP_17MER); // `+` copy
        inv_repeat_ref.extend_from_slice(BP2_ALU_REF); // contains `-` (revcomp) copy `CCAGGTGCAGTGGCTCA`
        let inv_idx = RefKmerIndex::build(&inv_repeat_ref, Pos1(33_944), 17).unwrap();
        assert_eq!(
            inv_idx.lookup_stranded(clip_kmer),
            Some(RefKmerHit::Ambiguous)
        );

        // 3. Even-`k` (`k = 8`) self-reverse-complement palindrome `TCTGCAGA` in real GRCh38 FLT3
        // (`chr13:28034255-28034262`, unique on `+` strand) MUST return `RefKmerHit::Ambiguous`
        // under `lookup_stranded` because `pal == pal.revcomp(8)`.
        let pal_slice = &FLT3_EX14_15_SEQ[402..410];
        assert_eq!(pal_slice, b"TCTGCAGA");
        let pal_kmer = Kmer192::from_slice(pal_slice).unwrap();
        assert_eq!(pal_kmer.revcomp(8), Some(pal_kmer));
        let flt3_idx8 = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 8).unwrap();
        assert_eq!(
            flt3_idx8.lookup(pal_kmer),
            Some(RefKmerPos::Unique(Pos1(28_034_255)))
        );
        assert_eq!(
            flt3_idx8.lookup_stranded(pal_kmer),
            Some(RefKmerHit::Ambiguous)
        );
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006484` `57 bp` *FLT3*-ITD (`chr13:28034126-28034182`, `0 bp` spacer,
    /// `1 bp` `'T'` microhomology at `28034125`/`28034182`, `AR = 0.016`) mutant (`6`) and
    /// wildtype (`4`) read tuples from `C08-D3_AML_ITDpos_bwa_SRR15006484.cram` (`m0_itd_calr.json`).
    #[test]
    fn real_c08_d3_srr15006484_57bp_itd_and_wt_controls() {
        const MUT_READS: [RealReadTuple; 6] = [
            RealReadTuple {
                qname: "SRR15006484.3789326",
                seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
                ascii_qual: b"EEEEEAEEEEEEEEEEEEEAAEAEEAEEEAAAEEEEEAAE<EEEEEEE<EEEEEEEEEEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006484.4704274",
                seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAG",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE/EEEEEEEEE//EEEE6EEAEE/E/EEEEE//<AEEA/EE<AEE/A6AAAEEEEEEEE<AEE",
            },
            RealReadTuple {
                qname: "SRR15006484.3273711",
                seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
                ascii_qual: b"AEA<EEEAE/EEEEEEEEE/AAEEAEEEEEEEEEEEAEAEEEEAE<EEEAEEEEEEAEAEE<EE<<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006484.4398611",
                seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
                ascii_qual: b"EEAE<<E</<<EAEEEEEEEEEA/EEE/EEE/EEEE/EAE/EE/EE/EEEEEEEEEEAE6E/EEE6/A6/EEEEE/EEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006484.4311935",
                seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGC",
                ascii_qual: b"/AAAAEEEEAEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEAEEEEEEEEEEEEEE/AEEEEA/<E////A/EEEEE//AEEEA</EE/EE<EEEEE//",
            },
            RealReadTuple {
                qname: "SRR15006484.3963661",
                seq: b"ACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGG",
                ascii_qual: b"/EEAE///EEEE<EA/EEEEE/AE/AE/A/EEEAEE/AAE/AE6A<EE</A/AEEEEEEAAEEEAAEE//EAEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEAEAAAAA",
            },
        ];
        const WT_READS: [RealReadTuple; 4] = [
            RealReadTuple {
                qname: "SRR15006484.418899",
                seq: b"GGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCAT",
                ascii_qual: b"AAAAAAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE",
            },
            RealReadTuple {
                qname: "SRR15006484.3964316",
                seq: b"CTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCA",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEEEE<AEEEAAEAAEEEEEEEEEAEAEEAEEEEA",
            },
            RealReadTuple {
                qname: "SRR15006484.2149331",
                seq: b"GGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTT",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEE",
            },
            RealReadTuple {
                qname: "SRR15006484.256584",
                seq: b"AACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAAC",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAEEAEEEEEEEEEEEEEEEEEEEA<EEEEAEEEE",
            },
        ];

        // Median read length is 120 -> short-read adaptive ladder [31, 45, 55].
        assert_eq!(adaptive_k_ladder(120), &[31, 45, 55]);
        let index = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 31).unwrap();

        let mut all_jumps = Vec::new();
        for r in &MUT_READS {
            let jumps = scan_read_kmer_jumps(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                DEFAULT_MIN_BASE_Q,
                &index,
            );
            assert_eq!(jumps.len(), 1, "expected 1 ITD jump on {}", r.qname);
            assert_eq!(jumps[0].kind, JumpKind::TandemDuplication);
            assert_eq!(jumps[0].len_delta_bp, 57);
            assert_eq!(jumps[0].bp_left, Pos1(28_034_182));
            assert_eq!(jumps[0].bp_right, Pos1(28_034_125));
            assert_eq!(jumps[0].query_gap_bp, -1); // 1 bp 'T' microhomology
            all_jumps.extend(jumps);
        }

        // Also verify reverse-complement strand invariance on a real mutant read.
        let rc_seq = naive_revcomp_bytes(MUT_READS[0].seq);
        let rc_jumps = scan_read_kmer_jumps(&rc_seq, None, DEFAULT_MIN_BASE_Q, &index);
        assert_eq!(rc_jumps.len(), 1);
        assert_eq!(rc_jumps[0].kind, JumpKind::TandemDuplication);
        assert_eq!(rc_jumps[0].len_delta_bp, 57);
        assert_eq!(rc_jumps[0].bp_left, Pos1(28_034_182));
        assert_eq!(rc_jumps[0].bp_right, Pos1(28_034_125));

        for r in &WT_READS {
            let jumps = scan_read_kmer_jumps(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                DEFAULT_MIN_BASE_Q,
                &index,
            );
            assert!(jumps.is_empty(), "WT read {} must emit 0 jumps", r.qname);
        }

        let clusters = aggregate_jump_clusters(&all_jumps, 31);
        assert_eq!(clusters.len(), 1);
        assert_eq!(clusters[0].kind, JumpKind::TandemDuplication);
        assert_eq!(clusters[0].len_delta_bp, 57);
        assert_eq!(clusters[0].support_jumps, 6);
        assert_eq!(clusters[0].fwd_jumps, 6);
        assert_eq!(clusters[0].rev_jumps, 0);
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006504` `69 bp` *FLT3*-ITD (`67 bp` ref dup `chr13:28034116-28034182`
    /// plus `2 bp` non-templated spacer `'GG'`, `AR = 0.22`) mutant (`6`) and wildtype (`4`) read
    /// tuples from `C08-D3_AML_ITDpos_bwa_SRR15006504.cram` (`m0_itd_calr.json`), including
    /// `k = 35`, `max_bp_jitter = 32` real-SNV anchor-jitter merging (`SRR15006504.1202898`),
    /// reverse-complemented `MUT_READS` (`rev_jumps`), and empty `aggregate_jump_clusters(&[], 31)`.
    #[test]
    fn real_c08_d3_srr15006504_69bp_itd_with_2bp_spacer_jitter_merge_and_wt_controls() {
        const MUT_READS: [RealReadTuple; 6] = [
            RealReadTuple {
                qname: "SRR15006504.2540460",
                seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG",
                ascii_qual: b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006504.530345",
                seq: b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATATGAGCAGCCTGTCAACTGTACCATATGTTGATGGCTTTCATAGCTAAATTGATTCAGAGATG",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA//E//E////EE////EEE<//AA/AA////<EAEE//AE///E/E/A//////E<///E/6////E/E/////A//////E///E////A///</E/E//EEA//////E",
            },
            RealReadTuple {
                qname: "SRR15006504.1202898",
                seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCAATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGACGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC",
                ascii_qual: b"E<E//A/<<<EAEE<EAAE<<AE//EA</EEAE/E<A/EEEA/EA</EAEEAA/AEEEEEE</EEA/E/AEEEEEEE/AEAEAA<EEAAE</EE/EEEEEE<EAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006504.2470170",
                seq: b"AAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATC",
                ascii_qual: b"</AEAA//EE/////<EEE//EEEA////EE<E/EE/EAE/EAEA</EEEEEEAAEE</EE/EEAEAEEAEEEEEEEAEEEEE/E<EEEEEE6EEEE/AEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006504.1640825",
                seq: b"TTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC",
                ascii_qual: b"EAA<//A<E/EEA/<6AE</EEAEEAE//EEEEEA//EAEA/EEAEEE</EAEEAEEEEEE<EEEEEEE</AEA/<<A/EEEE<E/EEAE/AAAE/EE//EEEEE<AE//EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006504.1028486",
                seq: b"TTCTTACCAAACTATAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC",
                ascii_qual: b"EEEA////E/EEE/E//EAE///EEA/EEEEEAE/EEEEEAEEA/A/<///E/EEEEA//EEEEE/AEEEE/EEAE/E/AEEEAEEEEAEEAEEEA/EA/EEEEE//EEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
        ];
        const WT_READS: [RealReadTuple; 4] = [
            RealReadTuple {
                qname: "SRR15006504.2476285",
                seq: b"TATTCATGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCA",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEE6EEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE",
            },
            RealReadTuple {
                qname: "SRR15006504.110797",
                seq: b"GAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTC",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAE<EEAEEEEEEAEEEEEEEEEEEEEEEAAAEEEEEEEEEEEE<AEEEEEEEEEEEEEAEEEEEAEEEEEE",
            },
            RealReadTuple {
                qname: "SRR15006504.15226",
                seq: b"CTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAG",
                ascii_qual: b"EEEAEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006504.1380517",
                seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCA",
                ascii_qual: b"EEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
        ];

        assert!(aggregate_jump_clusters(&[], 31).is_empty());

        let index = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 31).unwrap();
        let mut all_jumps = Vec::new();
        for r in &MUT_READS {
            let jumps = scan_read_kmer_jumps(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                DEFAULT_MIN_BASE_Q,
                &index,
            );
            assert_eq!(jumps.len(), 1, "expected 1 ITD jump on {}", r.qname);
            assert_eq!(jumps[0].kind, JumpKind::TandemDuplication);
            assert_eq!(jumps[0].len_delta_bp, 69);
            assert_eq!(jumps[0].bp_left, Pos1(28_034_182));
            assert_eq!(jumps[0].bp_right, Pos1(28_034_116));
            assert_eq!(jumps[0].query_gap_bp, 2); // 2 bp non-templated 'GG' spacer
            all_jumps.extend(jumps);
        }
        // Add reverse-complement observations of two real MUT_READS to verify `rev_jumps` tallying.
        for r in &MUT_READS[..2] {
            let rc_seq = naive_revcomp_bytes(r.seq);
            let mut rc_qual = r.ascii_qual.to_vec();
            rc_qual.reverse();
            let rc_jumps = scan_read_kmer_jumps(
                &rc_seq,
                Some(QualSlice::Phred33(&rc_qual)),
                DEFAULT_MIN_BASE_Q,
                &index,
            );
            assert_eq!(rc_jumps.len(), 1);
            assert_eq!(rc_jumps[0].left_strand, KmerStrand::Reverse);
            all_jumps.extend(rc_jumps);
        }
        for r in &WT_READS {
            assert!(scan_read_kmer_jumps(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                DEFAULT_MIN_BASE_Q,
                &index
            )
            .is_empty());
        }

        let clusters = aggregate_jump_clusters(&all_jumps, 31);
        assert_eq!(clusters.len(), 1);
        assert_eq!(clusters[0].len_delta_bp, 69);
        assert_eq!(clusters[0].query_gap_bp, 2);
        assert_eq!(clusters[0].support_jumps, 8);
        assert_eq!(clusters[0].fwd_jumps, 6);
        assert_eq!(clusters[0].rev_jumps, 2);

        // At k = 35, the real A>C base substitution in `SRR15006504.1202898` shifts its left
        // anchor from 28_034_182 to 28_034_150 (32 bp jitter, query_gap_bp = 34) while keeping
        // len_delta_bp = 69 invariant; `aggregate_jump_clusters(..., 32)` merges both into 1 cluster
        // regardless of input order (exercising both tighter-after-looser and looser-after-tighter).
        let index35 = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 35).unwrap();
        let j_snv = scan_read_kmer_jumps(
            MUT_READS[2].seq,
            Some(QualSlice::Phred33(MUT_READS[2].ascii_qual)),
            DEFAULT_MIN_BASE_Q,
            &index35,
        );
        let j_clean = scan_read_kmer_jumps(
            MUT_READS[0].seq,
            Some(QualSlice::Phred33(MUT_READS[0].ascii_qual)),
            DEFAULT_MIN_BASE_Q,
            &index35,
        );
        assert_eq!(j_snv.len(), 1);
        assert_eq!(j_clean.len(), 1);
        assert_eq!(j_snv[0].bp_left, Pos1(28_034_150));
        assert_eq!(j_snv[0].query_gap_bp, 34);
        assert_eq!(j_clean[0].bp_left, Pos1(28_034_182));
        assert_eq!(j_clean[0].query_gap_bp, 2);
        let merged35 = aggregate_jump_clusters(&[j_snv[0], j_clean[0]], 32);
        assert_eq!(merged35.len(), 1);
        assert_eq!(merged35[0].bp_left, Pos1(28_034_182));
        assert_eq!(merged35[0].query_gap_bp, 2);
        assert_eq!(merged35[0].support_jumps, 2);
    }

    /// Real-data provenance:
    /// Verbatim multi-clonal `C08-D3 SRR15006376` *FLT3*-ITD sample carrying THREE simultaneous
    /// missed ITDs (`75 bp = 72 bp dup 28034082..28034153 + 'CAT'`, `126 bp = 125 bp dup
    /// 28034055..28034179 + 'G'`, and `213 bp = 206 bp dup 28033947..28034152 + 'CGGGGGT'`) plus
    /// 4 wildtype controls from `C08-D3_AML_ITDpos_bwa_SRR15006376.cram` (`m0_itd_calr.json`).
    #[test]
    fn real_c08_d3_srr15006376_multiclonal_75_126_213bp_itds_and_wt_controls() {
        const MUT_75: [RealReadTuple; 6] = [
            RealReadTuple {
                qname: "SRR15006376.1176425",
                seq: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG",
                ascii_qual: b"A/E//EEEEE/EE//A/EAE<AE/////E///E/EEA<EA</AE<<E/E/EEEEEEEE<EAEEEE/AEEEEEEEAEEEEEEE//E//EEEEEEE/EEE/EEAAAEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006376.1441559",
                seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTAATTATCTGAGGAGACGGTCACATGTA",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEE<EEEA/EEEEAEAEEEEEAEE/AEAA//EEEE//EAEEEAE//<<EEAEEE///EAEA/<EE/EE//<EEAE/AA/<//EAE////E/EE//</EEEE//E/E/",
            },
            RealReadTuple {
                qname: "SRR15006376.1974693",
                seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCTTTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG",
                ascii_qual: b"/EEE///////EEE/EEE/</EA/E//EAA//A6/<EAEA/EEEEEEE</EAEEE//EEAE/EEEAEEE/EEEE<A/EEEAEE/EEAEEAEEEEEE/EEEEEEE/EEEEE//EEEAEEEAAEEEEEE/EEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006376.321002",
                seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTA",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA/EEEA//EEE/E6/AEAEE/E//EE///AEE<A/EEAEE/E///AEEEEEE///66A///EE/AE//AAAEE/EA///<AAA<///E<EEA/E////6A6//EA",
            },
            RealReadTuple {
                qname: "SRR15006376.920834",
                seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG",
                ascii_qual: b"//EEA//A//E/<E//E//E//AE///A/</<EAA<E/6//E/E/<E//AEEEAEE<EE/A/AAAE/<AEE//E/AEEEE//EAE//AEEE/E<E/AEAEE6/AE/EEEEEE6EEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006376.2346374",
                seq: b"AAATGCTGCAGAATCATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGTAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGA",
                ascii_qual: b"EE//<E<E/EEEE//A//A/E<A/A/E<A</EE<AA/E/AE6EE/E////EEEE//EEE/E/AEEEEEEE/EEE/EEEE</AEE/E//A//</AE//EEEE////EA/E/A/EE/EEEEEEEEEEEEEEEEE/EEAEEEEEEAEEAAAAA",
            },
        ];
        const MUT_126: [RealReadTuple; 6] = [
            RealReadTuple {
                qname: "SRR15006376.1141173",
                seq: b"CCATTTGAGAGCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG",
                ascii_qual: b"E/AEE/EEEE/E<AAE/EAEAA/EEEEEE<<E/<<AAE<EEAEEAAEAEEEA<E/EEE//EAEAE//EAE/EE6EEEEEEEEEEAEE/EE/E/EEEE//EEEEAEEEEEEEE/AEEA/EEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006376.965751_R1",
                seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEEEEEEEEEEEE<E<EEEEEAEEEEEEEEEEEAEEEEEEEEAEEEEEEE6E",
            },
            RealReadTuple {
                qname: "SRR15006376.1338164_R2",
                seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC",
                ascii_qual: b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006376.965751_R2",
                seq: b"AAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCA",
                ascii_qual: b"EEEEEEEEEEEEEEEEEEEEAEEEEEEEEE<EEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006376.1338164_R1",
                seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC",
                ascii_qual: b"AAAAAEEEEEEAEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEAEEEEEEEEEEAEAEAEEEEEEEEEAEEEE/EEEEEE",
            },
            RealReadTuple {
                qname: "SRR15006376.189522",
                seq: b"GCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCGGAAACATTTGG",
                ascii_qual: b"EEEEEEEEEEEEAEEEEEAEEEEEEAE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
        ];
        const MUT_213: [RealReadTuple; 6] = [
            RealReadTuple {
                qname: "SRR15006376.2991579",
                seq: b"CCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGA",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEEEEEEEEEEEEAEEEEEEEEEAEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEEEEEEEEEEEE<EEEAEEEEE/EAEEEAEEEEAEEEEEEEEEE",
            },
            RealReadTuple {
                qname: "SRR15006376.2284443_R1",
                seq: b"TCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGA",
                ascii_qual: b"EEEEE<EEE<EAAEEEAEEEAEEEEEEEEEE<EE<EEEEEEAEEA//EEE<AEEEEE/EEEAEEEEEAEE/EEEEEAEEEEEEEEE/EEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEA6AAA",
            },
            RealReadTuple {
                qname: "SRR15006376.2284443_R2",
                seq: b"GAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEE<EEEEEEEEEEEEEEEEEAAEEEEEEEEEAEEAEEEEEEEEEEEEEEEAEEAEEEAEEEEEEEEEEEEEEEEEEEEEEEAAEEEEEEEAEEAEAEAEAEEEEAEAEAEEEE</AEEEEEEEEEEEEE",
            },
            RealReadTuple {
                qname: "SRR15006376.2555114",
                seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE6EEE/EEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEEEEEEEEAEAEE/EEEEEEEEAAAEEEEEEEEEEEEEEEEEEEA<EAAEAEAE",
            },
            RealReadTuple {
                qname: "SRR15006376.657611",
                seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAA",
                ascii_qual: b"AAAAAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEAEEEEEEEEEEEEEEEEEE66EEAEEEEEEEEEEEEEEEEEEEEEEEEEEE//EEEEEEEEE<EEEEEEEAE<EEEEEE",
            },
            RealReadTuple {
                qname: "SRR15006376.646184",
                seq: b"CTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGCGGGGGTTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTT",
                ascii_qual: b"AAAAAEEEEEEEEEAEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEAEEEEEEEEE<EEEEAEEEEEEAEEEEAEEEEEEEEEAE<6EEEEEEEEEEEAAEEEAEAEE<EEEEE<EEEEEAAEEAAEEE",
            },
        ];
        const WT_READS: [RealReadTuple; 4] = [
            RealReadTuple {
                qname: "SRR15006376.257454",
                seq: b"TGACTGGGTTGACACCCCAATCCACTCCATTTTTAGCCTTGAAACAAGGCAAACAGTAACCATTAAAAGGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATA",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEAEEEEEE6EEEEEEEEEEEEEEEEEEEAAEEEAE",
            },
            RealReadTuple {
                qname: "SRR15006376.808214",
                seq: b"GAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTC",
                ascii_qual: b"AAAAAEEEEEEEEEEEE6EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEAEEEEEEEAEEEEEEEEEAEEEEEEEEAEEEEEEEEEEEEEEEEEAEEEE<EEEEEEEAEE<AEEE",
            },
            RealReadTuple {
                qname: "SRR15006376.986223",
                seq: b"GGGAAACTGTGCCTCCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGC",
                ascii_qual: b"A<EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
            },
            RealReadTuple {
                qname: "SRR15006376.992695",
                seq: b"CCCATTTTTGGGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTC",
                ascii_qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEA",
            },
        ];

        assert_eq!(adaptive_k_ladder(150), &[31, 55, 75, 95]);
        let index31 = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 31).unwrap();
        let mut pooled_jumps = Vec::new();

        // 1. All 6/6 75 bp ITD reads jump +75 (3 bp 'CAT' spacer).
        for r in &MUT_75 {
            let jumps = scan_read_kmer_jumps(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                DEFAULT_MIN_BASE_Q,
                &index31,
            );
            assert_eq!(jumps.len(), 1, "75bp read {}", r.qname);
            assert_eq!(jumps[0].len_delta_bp, 75);
            assert_eq!(jumps[0].bp_left, Pos1(28_034_153));
            assert_eq!(jumps[0].bp_right, Pos1(28_034_082));
            assert_eq!(jumps[0].query_gap_bp, 3);
            pooled_jumps.extend(jumps);
        }

        // 2. 126 bp ITD: `70M65S` (`SRR15006376.1141173`) directly jumps +126 at k=31, 45, 55,
        // and non-ref junction 31-mers across the 6 short-flank reads achieve bottleneck depth 3
        // at k=31 (dropping to 1 at k=55), proving empirically why k=31 MUST stay in the RL=150 ladder.
        for r in &MUT_126 {
            let jumps = scan_read_kmer_jumps(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                DEFAULT_MIN_BASE_Q,
                &index31,
            );
            if r.qname == "SRR15006376.1141173" {
                assert_eq!(jumps.len(), 1);
                assert_eq!(jumps[0].len_delta_bp, 126);
                assert_eq!(jumps[0].bp_left, Pos1(28_034_179));
                assert_eq!(jumps[0].bp_right, Pos1(28_034_055));
                assert_eq!(jumps[0].query_gap_bp, 1);
            }
            pooled_jumps.extend(jumps);
        }
        let mut nonref_counts_k31: BTreeMap<Kmer192, u32> = BTreeMap::new();
        for r in &MUT_126 {
            for (_, km) in KmerIter::new(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                31,
                DEFAULT_MIN_BASE_Q,
            ) {
                if index31.lookup_stranded(km).is_none() {
                    *nonref_counts_k31.entry(km).or_insert(0) += 1;
                }
            }
        }
        // Build exact 126 bp junction sequence (`28034149..=28034179` + 'G' + `28034055..=28034085`)
        // and confirm bottleneck non-ref k-mer support across the 6 reads is 3 at k=31 (vs 1 at k=55).
        let left30 = &FLT3_EX14_15_SEQ[(28_034_150 - 28_033_853)..(28_034_179 - 28_033_853 + 1)];
        let right30 = &FLT3_EX14_15_SEQ[(28_034_055 - 28_033_853)..(28_034_084 - 28_033_853 + 1)];
        let mut junc126 = Vec::new();
        junc126.extend_from_slice(left30);
        junc126.push(b'G');
        junc126.extend_from_slice(right30);
        let bn_k31 = KmerIter::without_qual(&junc126, 31)
            .map(|(_, km)| nonref_counts_k31.get(&km).copied().unwrap_or(0))
            .min()
            .unwrap();
        assert_eq!(bn_k31, 3);

        // 3. All 6/6 213 bp ITD reads jump +213 (7 bp 'CGGGGGT' spacer).
        for r in &MUT_213 {
            let jumps = scan_read_kmer_jumps(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                DEFAULT_MIN_BASE_Q,
                &index31,
            );
            assert_eq!(jumps.len(), 1, "213bp read {}", r.qname);
            assert_eq!(jumps[0].len_delta_bp, 213);
            assert_eq!(jumps[0].bp_left, Pos1(28_034_152));
            assert_eq!(jumps[0].bp_right, Pos1(28_033_947));
            assert_eq!(jumps[0].query_gap_bp, 7);
            pooled_jumps.extend(jumps);
        }

        for r in &WT_READS {
            assert!(scan_read_kmer_jumps(
                r.seq,
                Some(QualSlice::Phred33(r.ascii_qual)),
                DEFAULT_MIN_BASE_Q,
                &index31
            )
            .is_empty());
        }

        // Pooling all 3 subclones into `aggregate_jump_clusters` preserves all 3 distinct ITDs
        // (+75, +126, +213) without merging `28034152` (213 bp) and `28034153` (75 bp)!
        let clusters = aggregate_jump_clusters(&pooled_jumps, 31);
        assert_eq!(clusters.len(), 3);
        let deltas: Vec<(JumpKind, i64, u32)> = clusters
            .iter()
            .map(|c| (c.kind, c.len_delta_bp, c.support_jumps))
            .collect();
        assert_eq!(
            deltas,
            vec![
                (JumpKind::TandemDuplication, 213, 6),
                (JumpKind::TandemDuplication, 126, 1),
                (JumpKind::TandemDuplication, 75, 6),
            ]
        );
    }

    /// Real-data provenance:
    /// Verbatim `C06-D4 SRR30868984` *CALR* Type-1 `52 bp` deletion (`chr19:12943751-12943802`,
    /// `55M52D95M`, `7 bp` microhomology) mutant (`6`) and wildtype (`4`) AmpliSeq reads (`RL = 151`)
    /// from `C06-D4_MPN_CALRpos_SRR30868984.cram` (`m0_itd_calr.json`), including reverse-complement
    /// `MUT_52D[0]` (`KmerStrand::Reverse` `Deletion` canonicalization).
    #[test]
    fn real_c06_d4_srr30868984_calr_52d_fwd_revcomp_and_wt_controls() {
        const MUT_52D: [RealReadTuple; 6] = [
            RealReadTuple {
                qname: "SRR30868984.322329",
                seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC",
                ascii_qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            },
            RealReadTuple {
                qname: "SRR30868984.563853",
                seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC",
                ascii_qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            },
            RealReadTuple {
                qname: "SRR30868984.908487",
                seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC",
                ascii_qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            },
            RealReadTuple {
                qname: "SRR30868984.169400",
                seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC",
                ascii_qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            },
            RealReadTuple {
                qname: "SRR30868984.279745",
                seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC",
                ascii_qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=FF=FFFF",
            },
            RealReadTuple {
                qname: "SRR30868984.972623",
                seq: b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGG",
                ascii_qual: b"AFFFFFFFFFFFFFFFFFFFFFFFFFF=FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            },
        ];
        const WT_READS: [RealReadTuple; 4] = [
            RealReadTuple {
                qname: "SRR30868984.1095899",
                seq: b"ATCACCTCTGACCATCCTTCCCATTCATCCTCCAGGTCAAGTCTGGCACCATCTTTGACAACTTCCTCATCACCAACGATGAGGCATACGCTGAGGAGTTTGGCAACGAGACGTGGGGCGTAACAAAGGTGAGGCCTGGTCCTGGTCCTGA",
                ascii_qual: b"=FF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF=",
            },
            RealReadTuple {
                qname: "SRR30868984.10127",
                seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA",
                ascii_qual: b"FAFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            },
            RealReadTuple {
                qname: "SRR30868984.360116",
                seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA",
                ascii_qual: b"AAFFFFFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFF6FFFFFFFFFFFFFFAFFFFFFFFFFFFFFFFFFFFFFFF6FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFAFAFFFFFFFFFFFFFA",
            },
            RealReadTuple {
                qname: "SRR30868984.803402",
                seq: b"GCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA",
                ascii_qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            },
        ];

        assert_eq!(adaptive_k_ladder(151), &[31, 55, 75, 95]);
        // At k=31 and k=55 (present in the RL=151 ladder), all 6/6 AmpliSeq reads (55 bp 5' flank
        // + 7 bp microhomology = 62 bp left ref match) and reverse-complement `MUT_52D[0]` detect
        // the exact -52 bp deletion with identical canonical `(bp_left, bp_right)`!
        let rc0_seq = naive_revcomp_bytes(MUT_52D[0].seq);
        let mut rc0_qual = MUT_52D[0].ascii_qual.to_vec();
        rc0_qual.reverse();
        for k in [31usize, 55] {
            let index = RefKmerIndex::build(CALR_EX9_SEQ, CALR_EX9_START1, k).unwrap();
            let mut jumps_all = Vec::new();
            for r in &MUT_52D {
                let jumps = scan_read_kmer_jumps(
                    r.seq,
                    Some(QualSlice::Phred33(r.ascii_qual)),
                    DEFAULT_MIN_BASE_Q,
                    &index,
                );
                assert_eq!(jumps.len(), 1, "CALR 52D read {} at k={k}", r.qname);
                assert_eq!(jumps[0].kind, JumpKind::Deletion);
                assert_eq!(jumps[0].len_delta_bp, -52);
                jumps_all.extend(jumps);
            }
            let rc_jumps = scan_read_kmer_jumps(
                &rc0_seq,
                Some(QualSlice::Phred33(&rc0_qual)),
                DEFAULT_MIN_BASE_Q,
                &index,
            );
            assert_eq!(rc_jumps.len(), 1);
            assert_eq!(rc_jumps[0].kind, JumpKind::Deletion);
            assert_eq!(rc_jumps[0].len_delta_bp, -52);
            assert_eq!(rc_jumps[0].left_strand, KmerStrand::Reverse);
            assert_eq!(rc_jumps[0].bp_left, jumps_all[0].bp_left);
            assert_eq!(rc_jumps[0].bp_right, jumps_all[0].bp_right);
            jumps_all.extend(rc_jumps);

            for r in &WT_READS {
                assert!(scan_read_kmer_jumps(
                    r.seq,
                    Some(QualSlice::Phred33(r.ascii_qual)),
                    DEFAULT_MIN_BASE_Q,
                    &index
                )
                .is_empty());
            }
            let clusters = aggregate_jump_clusters(&jumps_all, 31);
            assert_eq!(clusters.len(), 1);
            assert_eq!(clusters[0].kind, JumpKind::Deletion);
            assert_eq!(clusters[0].len_delta_bp, -52);
            assert_eq!(clusters[0].support_jumps, 7);
            assert_eq!(clusters[0].fwd_jumps, 6);
            assert_eq!(clusters[0].rev_jumps, 1);
        }

        // At k=75 (exceeding the 62 bp AmpliSeq 5' flank), left anchor vanishes — confirming why
        // adaptive_k_ladder(151) MUST retain k=31 and k=55.
        let index75 = RefKmerIndex::build(CALR_EX9_SEQ, CALR_EX9_START1, 75).unwrap();
        assert!(scan_read_kmer_jumps(
            MUT_52D[0].seq,
            Some(QualSlice::Phred33(MUT_52D[0].ascii_qual)),
            DEFAULT_MIN_BASE_Q,
            &index75
        )
        .is_empty());
    }

    /// Real-data provenance:
    /// - Verbatim subtelomeric inverted *Alu* breakpoint slices (`chr1:33944-34144` BP1 +
    ///   `chr1:35266-35466` BP2, `GRCh38.d1.vd1.fa`) and verbatim `bp2_reads[0]`
    ///   (`K00139:400:HT3MKBBXX:1:2210:0:1909742`, `20S118M`) + revcomp + `bp2_reads[1]`
    ///   (`K00139:400:HT3MKBBXX:8:1226:0:356019`, `30S114M`, carrying real `Q = 11` bases `,` near
    ///   the junction) from `P5_C12D4_FFG_IL_N_6h` (`m0_sink_dup.json` `issue_234_inv_P5_C12D4_FFG_IL_N_6h`);
    /// - Verbatim `HG008 SV_1` (`t]p]`, `chr1:23272528-23272728` + `chr5:52747259-52747459`)
    ///   right-clipped split read `A00433:815:HM22JDSX7:2:1367:14425:29982` (`85M66S`,
    ///   `C03-D1_HG008_T_195x.cram`, `m0_bnd_ont.json`) exercising `(Forward, Reverse)` orientation.
    #[test]
    fn real_issue_234_and_hg008_sv1_inversion_jumps_and_jittered_anchor_merge() {
        const BP1_ALU_REF: &[u8] = b"GGTTCAAAGTCTTTGCTATTGTGAATACTGCCACAATAAACATACATGTGCATGTGTCTTTATAGTAGCACGATTTATAATCCTTTGGGTATATACCCTAAGACCTGGGACGCATTTAAAGCAGTGTGTAAAGAGACATTTATAGCACTAAATGCCCACAAGAGACCTCTGCCTGAGAACGTGGGTTTCAGCCTAAGAGTT";
        const BP2_ALU_REF: &[u8] = b"TTAATACTTACAAGAATTTGGTGGGGAAAATATTACCATCTTTCCCTTTTGTGATTGGAGAAAAATGAGGCTTTGAAGGGTTTAAGAACTTGCCCAAGGTCGGCCAGGTGCAGTGGCTCATGTCTATAATCCCAACACTTTGGGAGGCTGAGGTGGGAGGATCGCTTGAGGCCAGGAGTTCAAGACCAGCCTGAGCAACAT";
        const BP2_READ0_SEQ: &[u8] = b"CACTGCTTTAAATGCGTCCCAGGTCGGCCAGGTGCAGTGGCTCATGCCTATAATCCCAACACTTTGGGAGGCTAAGGTGGGAGGATCGCTTGAGGCCAGGAGTTCAAGACCAGCCTGAGCAACATAGTGAGACTTTGA";
        const BP2_READ0_QUAL: &[u8] = b"AAFFFKKFKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKFKKFKKKAFKKFAKKKKKKKFKKKKKKKKKKKKKKKKAFKKKKKKKAKKK<FAFKKKKKKKKKKKKKFKKKKF";
        const BP2_READ1_SEQ: &[u8] = b"TCTCTTTACACACTGCTTTAAATGCGTCCCAGGTCGGCCAGGTGCAGTGGCTCATGCCTATAATCCCAACACTTTGGGAGGCTAAGGTGGGAGGATCGCTTGAGGCCAGGAGTTCATGACCAGCCTGAGCAACATAGTGAGACT";
        const BP2_READ1_QUAL: &[u8] = b"AAFFFKKKKKKKKKKKKKFKKKKFFKKKKKKKKK,7AFFKKFK<,FFKKKFKKKKKKKKKKKKKKFKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKFKKKKKKFKKKKFKKKKKKKKKKKKKKKKKKKKKKKKKK";

        let mut inv_ref = Vec::with_capacity(BP1_ALU_REF.len() + 20 + BP2_ALU_REF.len());
        inv_ref.extend_from_slice(BP1_ALU_REF);
        inv_ref.extend_from_slice(&[b'N'; 20]);
        inv_ref.extend_from_slice(BP2_ALU_REF);
        let index17 = RefKmerIndex::build(&inv_ref, Pos1(33_944), 17).unwrap();

        let jumps_r0 = scan_read_kmer_jumps(
            BP2_READ0_SEQ,
            Some(QualSlice::Phred33(BP2_READ0_QUAL)),
            DEFAULT_MIN_BASE_Q,
            &index17,
        );
        assert_eq!(jumps_r0.len(), 1);
        assert_eq!(jumps_r0[0].kind, JumpKind::Inversion);
        assert_eq!(jumps_r0[0].left_strand, KmerStrand::Reverse);
        assert_eq!(jumps_r0[0].right_strand, KmerStrand::Forward);
        assert_eq!(jumps_r0[0].bp_left, Pos1(34_045));
        assert_eq!(jumps_r0[0].bp_right, Pos1(34_261));
        assert_eq!(jumps_r0[0].len_delta_bp, 216);
        assert_eq!(jumps_r0[0].query_gap_bp, -5);

        // Reverse complement of `BP2_READ0_SEQ` against `BP1_ALU_REF + N*20 + revcomp(BP2_ALU_REF)`
        // exercises `(Forward, Reverse)` orientation, AND against `inv_ref` exercises `revcomp` on
        // `bp2_reads[0]` at `k = 17`; we ALSO test verbatim `HG008 SV_1` `(Forward, Reverse)` below!
        let rc0_seq = naive_revcomp_bytes(BP2_READ0_SEQ);
        let mut rc0_qual = BP2_READ0_QUAL.to_vec();
        rc0_qual.reverse();
        let jumps_r0_rc = scan_read_kmer_jumps(
            &rc0_seq,
            Some(QualSlice::Phred33(&rc0_qual)),
            DEFAULT_MIN_BASE_Q,
            &index17,
        );
        assert_eq!(jumps_r0_rc.len(), 1);
        assert_eq!(jumps_r0_rc[0].kind, JumpKind::Inversion);

        // At min_base_q = 15, real Q=11 (',') bases in BP2_READ1 naturally back off its anchors
        // to (34_046, 34_288) with shifted len_delta_bp = 242 (vs 216) and query_gap_bp = +23.
        let jumps_jittered = scan_read_kmer_jumps(
            BP2_READ1_SEQ,
            Some(QualSlice::Phred33(BP2_READ1_QUAL)),
            15,
            &index17,
        );
        assert_eq!(jumps_jittered.len(), 1);
        assert_eq!(jumps_jittered[0].kind, JumpKind::Inversion);
        assert_eq!(jumps_jittered[0].bp_left, Pos1(34_046));
        assert_eq!(jumps_jittered[0].bp_right, Pos1(34_288));
        assert_eq!(jumps_jittered[0].len_delta_bp, 242);
        assert_eq!(jumps_jittered[0].query_gap_bp, 23);

        let clusters = aggregate_jump_clusters(&[jumps_jittered[0], jumps_r0[0]], 31);
        assert_eq!(
            clusters.len(),
            1,
            "jittered Inversion anchors within max_bp_jitter=31 must merge despite shifted len_delta_bp"
        );
        assert_eq!(clusters[0].bp_left, Pos1(34_045));
        assert_eq!(clusters[0].bp_right, Pos1(34_261));
        assert_eq!(clusters[0].len_delta_bp, 216);
        assert_eq!(clusters[0].query_gap_bp, -5);
        assert_eq!(clusters[0].support_jumps, 2);

        // Verbatim `HG008 SV_1` `t]p]` right-clipped split read (`85M66S`, `(Forward, Reverse)`):
        const SV1_BP1_REF: &[u8] = b"TGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGCTTCTTAATATATTCTGGTTATTAATTCCTTGCTATTTTGGACATCTGATCTCCAGAACTATAGGATAATAAATTTGTGTTAAGTCACTGAGTTTGTGAT";
        const SV1_BP2_REF: &[u8] = b"GCGTTAATATTTCAATACATTTTCACTATACCAATTTCCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAATGACCTTTAAAAGATACCACAAACATGAGAACATTCCTAAGTCCATGCCAGGATTTCTGAATCCAATTCTGATACGAGAAGTTTAAGAAATTTCTTGACCA";
        const SV1_SR_SEQ: &[u8] = b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA";
        const SV1_SR_QUAL: &[u8] = b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        let mut sv1_ref = Vec::with_capacity(SV1_BP1_REF.len() + 20 + SV1_BP2_REF.len());
        sv1_ref.extend_from_slice(SV1_BP1_REF);
        sv1_ref.extend_from_slice(&[b'N'; 20]);
        sv1_ref.extend_from_slice(SV1_BP2_REF);
        let sv1_idx31 = RefKmerIndex::build(&sv1_ref, Pos1(23_272_528), 31).unwrap();
        let sv1_jumps = scan_read_kmer_jumps(
            SV1_SR_SEQ,
            Some(QualSlice::Phred33(SV1_SR_QUAL)),
            DEFAULT_MIN_BASE_Q,
            &sv1_idx31,
        );
        assert_eq!(sv1_jumps.len(), 1);
        assert_eq!(sv1_jumps[0].kind, JumpKind::Inversion);
        assert_eq!(sv1_jumps[0].left_strand, KmerStrand::Forward);
        assert_eq!(sv1_jumps[0].right_strand, KmerStrand::Reverse);
    }

    /// Real-data provenance:
    /// Verbatim PacBio Revio HiFi `HG008` `SV_88` (`1,333 bp` truth insertion at `chr11:42923973`,
    /// `ref_window_seq` `chr11:42923723-42924223`, `501 bp`) and read window
    /// `m84101_240226_232018_s3/201856588/ccs` (`47M1D22M1I113M1I18M1I50M1375I250M`, `1,878 bp`)
    /// plus its reverse complement at `k = 31` from `C15-D3_HG008_Revio_HiFi_T_106x.cram`
    /// (`m0_bnd_ont.json` `hifi_hg008_sv88_ins_1333bp_fits_cap`).
    #[test]
    fn real_hifi_hg008_sv88_insertion_forward_and_revcomp_k31() {
        const SV88_REF_START1: Pos1 = Pos1(42_923_723);
        const SV88_REF_SEQ: &[u8] = b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACCTTTTGGGCCAAGACTATGGGGTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAATGCTATGTTGAATAGGAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT";
        const CCS_SEQ: &[u8] = b"GATTTTGTATCCTGAAACTTTGCTGAAGTTGTTTATCAACTGAAGGACTTTTGGGCCAAGACTATGGGGTTTTTCTAGATATAGAATCGTGTCATCTACAAATAGAGATAGTTTCACTTCCTCTCTTCGTATCTGAATGGGCTTTATTTCTTTCTCTTGCCTGATTGCTCTGGCTAGGACTTCAAATGCTATGTTGAATAGGAAATGGTGATGGCATTCGTGTCTTGACACCACTTAATTTGATCCTCCCAACATTCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCTGGATTCAGTCATTTATTCATAAAGGTTAAGATTTGTATTTGCAATTATCAAATGTAGTTAAAAATAGAGCAACAAGCATTTAAAAATAACTTTTTAAAAGCAACATAGTAAGTGGTTACATTTTGATGATCACAAATATATGCCTACATGACAATGAGAAGCCAACCACCTAATGTTGGCCAAATAAGTCCTTCTGGCCTGGCACAGCAGTTCCTGTTATCACATTGAACAGGGATTCAAAAACAGTGCTTCCCAAACAACTTGGAAGTGAGTCGAATGAGCCTAGAAAGCCATGTTAGGTGATTCAAATAGAAGTCAAGAAAAATACATGTTAAAGTGTTTGAATAAAATCATTTCAGGAAACAGAGTGGAAAAAAATAATATTTTAATATTAAGATGTTATTTTAAATATAAATGAGTACCTGTATTAATAAATTAAATATCTGTTGACATTTGAATATCTCATCTATATTTCTAAAATATATAGAGATATAAAGAATTTTCAAATTGGCCAAACATATTTTTTTGCTCTTAGTTGTCTTTTATTTAGGTATATGTGGTATATAGTATTATAAACATAATGGGGCATCACTTAAAAAGCAAAGACAAATAAATCATTCATAGCCTTTCAAAAGAAAGAAAAAAAAACACAGAGGCAGCCTGAATAGAATGGAGGAGGAGCCTGAAAAGCAACAGCCCATTTGCTGGAGCACTCATGGCAGATGAGCACGGTGTCTGGATCTCAAGCTGTCCTGGTTCCAGCATCCCTCCCAGAACTCCCCTTGGGAACACGTTTTACACAAAGACCTTGTTTTCCCAATGTTATAGGTGCCCAATTCTTAATTAAATCATCTCTCACCCACAATAGCCTGTGGAGACCAATGATGCCTGTGGAGAAAGAACACTTTGTTGTGTCATGTTTTGTTTTGAACATCCCTGAAAGTCTAAAAAGAAGGCACCTGACAATCATTGTAAACTGGAAAAGCCAGAAAGAGGAAAAAATGGGCTCTTCAGATTCTGACTCTGTGTTTCAGGCTAAAGATTTCATTTCTACCTGAGATCATAGCATTTTGGAGCAAGGGGAATTCCTAGGGATTGTCTAGGATACACTTCTGGTTCAATACAGAAAAATAGGACGATATCCCTTTACACATTTTTTACTTGTGTTCCCAATAAGAGATATTTCCTAGAAAAGCTTATCAGGCATTTTACCCAGGCTAAGTAGAACCAAAAGTTCTATTCTATTAATGTTAACATAAAGTTAAGTTTAGAGCTCTTATTCTTAAGAGACAATATGGAGGTGGTTGCCATCTAGGAAATGAAGAAATGTAACAAGAGGTTATGTATGCAGAAGAAGCTTAAAATTCTGAGGATTTTAATGTCATTGAGATAAGCAGCAGTTGTTGTCCTTACAGAGTAGAAGGTCCAAGGTCATTCTGTACTAGGCTGCTGTCCCTCTTTTTTGTTTCCCATGATGCTGTTATCAATCTAATATGTTTCCCATTCTTTCATGATACATTACCTTCTT";
        const CCS_QUAL: &[u8] = b"DD7IID+DDD7I2D+II77II7<DDDIDDID+IIDD<DI<D+<D72<+7III+ID7I<I+D<DDD2IID+DDDD<+DD<D<D<<+ID<DD+D<DD<DD<+727DDDDDDDD<II7+7DI7ID<D<DI<D<+<+DDDID2II<+IID<II<<II<D<+DD7IDDDDID<D<D7I+DD$I<I7<$+IDDD<<DDDDIDDID<7I+IDD7IDDDD7I<DDI<DDDD<DIDD<D7ID<+I2<+DDDDD7ID7I++22DDI<$DDDDDDDDDDDDDDDDDDDIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIID<22DIIIIIIIIIIIIIIIIIIIIIIIIIIID2<D7ID+D<DDD<D+77DDI<DD<II7IDI<IDD<IIDDD<IID<<I+DD+<7IIDDD+DDI2III<+DD<D+2<<<ID<D+II2IIIIDDI<+III7+IIID<2D<D+D<+7I<+7IDID<D+IID++<DDD<D<2I222222<2D+D<DDD72<IDDDDDID2D7I2ID7D22<DDDI7I27+7<D<IDD7I2D<D$I2DD7I<D7+<<D7+$+IDD7<$7<7<DDID+I<D+IIDDI<+IIII<7<DD<DI+ID$D$72D<2<2+DD27+++2<DDIDDDD7IDDD2II<+I+7DDID7IDDDDI<7IIDDDDIDD<<ID$II7++<+<D<$++DDDDD++DDDID7IIID<D<II<D7I<II<DD+<<+2$DI<+777+IDD+III<IDDDI<ID<D<+D<+DII+DDDDD+IIDDDD7D7ID<2DDI2DD+IDDI<IIDDD<DDDIDD<<+II<DIDDD<D<7D<DDDD+ID<77<+++2772DDDDDDDD+IID727DII7$D2+I7I+I+<2272+$DIID2227D<+DDD2DDD<7IIID+DDD7D777DDDD7IDD<<+DDDDDIDD+I2++7DI2+IID7+<<D<<I+IIIID<+IDDD<7IID<IID<DDI<7D2D+D<II<$DDDD7IID+IIIID2DI<D<2+7$7<DD2IDD227DD2DD7I27ID$IDD7IDD+IIDD<<I<D$2DID<IID<D7I72+2+7<DD2I<7<+<DDD<D<7IDDD<D+IDD<D<<ID<D<22ID7IDI2DDD<DD2IID2IIDD<D+D$D27<2$IIDI<7<<+III7<D<7ID+D7I2DD+III2II<IDDDI7DD7IDD2II<IDI<DIDI<I+I2+<D+<D<D<D+<2772+D+27IDDD7IDDD2D7I2D27D7IDDD2IDD+IIDDI<D<<IID+DDDDD<27D7IIID7IIIDDI<DD2IIDD+IDDD<2D+<DD<DI7I<D$ID<2<<ID<DDID72II<D$I7IIID7ID++DDDD7I$IIIIID2II<D7<I<DD+<I<DDD<D<DDDD<II<77I<D7IIDD<II<D+II+DD7IDDDDDD<D<DD<D$DD<+ID+<<I2II<7IDI777D2II22IDD+DD7IDDD<D<2D<D7I+I<<IDD<D++<DIDDD7ID<DD+<+2II+IID7+7D2D7DIID<+27DDDI2ID2D++I7<72$77+2+7DD7+DIID<DIDD<D7I<D7IIID2IID7I<D27+77+277I2IIID2I<<<DI<DDDI2DDDDIDI<DD7IIDDI2DD<IIDDDD<D<DIDDI<DI<IDD7D<2DDDD7ID$ID7IDID7I<+<DD+I7IIDDDID7ID+<DDI<<IDD7I+IDDDDDDD<DDDD<<ID<2D2III2D<DD++<D7IID72DDD<DDIDDDD+<ID<DD+DDDID<2DD7I+ID<7+7+77++27DD7I<I7ID$DDI<DDDD<DD7I<DD+DDD2IID<+D27IID+D<2DI<+<DDD<DD2D7D<<27<DDIDDD72+D2IID+D<+II<DDD2DD<DDID7IDI<DI";

        let index31 = RefKmerIndex::build(SV88_REF_SEQ, SV88_REF_START1, 31).unwrap();

        // Unfiltered (`None` qual) and quality-filtered (`QualSlice::Phred33`) both detect the
        // +2 bp upstream homopolymer indel and the +1,375 bp primary Alu insertion (`JumpKind::Insertion`).
        let unfiltered = scan_read_kmer_jumps(CCS_SEQ, None, DEFAULT_MIN_BASE_Q, &index31);
        assert!(unfiltered.iter().any(|j| {
            j.kind == JumpKind::Insertion
                && j.len_delta_bp == 2
                && j.bp_left == Pos1(42_923_907)
                && j.bp_right == Pos1(42_923_924)
        }));
        let jumps_fwd = scan_read_kmer_jumps(
            CCS_SEQ,
            Some(QualSlice::Phred33(CCS_QUAL)),
            DEFAULT_MIN_BASE_Q,
            &index31,
        );
        assert_eq!(jumps_fwd.len(), 2);
        assert!(jumps_fwd
            .iter()
            .all(|j| j.kind == JumpKind::Insertion && j.left_strand == KmerStrand::Forward));
        assert_eq!(jumps_fwd[1].len_delta_bp, 1_375);
        assert_eq!(jumps_fwd[1].bp_left, Pos1(42_923_977));
        assert_eq!(jumps_fwd[1].bp_right, Pos1(42_923_996));

        let rc_seq = naive_revcomp_bytes(CCS_SEQ);
        let mut rc_qual = CCS_QUAL.to_vec();
        rc_qual.reverse();
        let jumps_rc = scan_read_kmer_jumps(
            &rc_seq,
            Some(QualSlice::Phred33(&rc_qual)),
            DEFAULT_MIN_BASE_Q,
            &index31,
        );
        assert_eq!(jumps_rc.len(), 2);
        assert!(jumps_rc
            .iter()
            .all(|j| j.kind == JumpKind::Insertion && j.left_strand == KmerStrand::Reverse));
        assert_eq!(jumps_rc[0].len_delta_bp, 1_375);
        assert_eq!(jumps_rc[0].bp_left, Pos1(42_923_977));
        assert_eq!(jumps_rc[0].bp_right, Pos1(42_923_996));
    }

    /// Real-data provenance:
    /// Derived from `C06-D4 SRR30868984.322329` *CALR* `52D` (`chr19:12943751-12943802`,
    /// `query_gap_bp = -7` microhomology, `GRCh38.d1.vd1.fa` `CALR_EX9_SEQ` from `m0_itd_calr.json`),
    /// testing: (1) signed `query_gap_bp` preference (`-7` clean microhomology beats `0` backed-off
    /// read in both Pass 1 and Pass 2), (2) modal `rep_support` tie-break (`5` modal jumps beat two
    /// earlier `3`-jump jittered buckets summing to `6`), and (3) Pass 3 retention of
    /// swapped-endpoint `Deletion` clusters.
    #[test]
    fn aggregate_jump_clusters_signed_microhomology_modal_tiebreak_and_swapped_endpoints() {
        const CALR_MUT0_SEQ: &[u8] = b"GTGTGCTCTGCCTGCAGGCAGCAGAGAAACAAATGAAGGACAAACAGGACGAGGAGCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGAGGACAAGGAGGAAGATGAGGAGGAAGATGTCCCCGGCCAGGC";
        let index31 = RefKmerIndex::build(CALR_EX9_SEQ, CALR_EX9_START1, 31).unwrap();
        let clean = scan_read_kmer_jumps(CALR_MUT0_SEQ, None, DEFAULT_MIN_BASE_Q, &index31);
        assert_eq!(clean.len(), 1);
        let clean_j = clean[0];
        assert_eq!(clean_j.kind, JumpKind::Deletion);
        assert_eq!(clean_j.len_delta_bp, -52);
        assert_eq!(clean_j.query_gap_bp, -7);

        // Masking base 60 (Q=2) backs off the right anchor past the junction on the exact same
        // real CALR read, moving `query_gap_bp` from `-7` to `+1` (`|+1| < |-7|`)!
        let mut q_backoff7 = vec![37u8; CALR_MUT0_SEQ.len()];
        q_backoff7[60] = 2;
        let noisy = scan_read_kmer_jumps(
            CALR_MUT0_SEQ,
            Some(QualSlice::Raw(&q_backoff7)),
            DEFAULT_MIN_BASE_Q,
            &index31,
        );
        assert_eq!(noisy.len(), 1);
        let noisy_j = noisy[0];
        assert_eq!(noisy_j.len_delta_bp, -52);
        assert_eq!(noisy_j.query_gap_bp, 1);

        // 1a. Pass 2: 10 clean reads (`query_gap_bp = -7`) + 1 noisy read (`query_gap_bp = +1`)
        // MUST keep the tight `-7` microhomology breakpoint, not `+1`!
        let mut mh_pool = vec![noisy_j];
        mh_pool.extend(std::iter::repeat_n(clean_j, 10));
        let mh_clusters = aggregate_jump_clusters(&mh_pool, 15);
        assert_eq!(mh_clusters.len(), 1);
        assert_eq!(mh_clusters[0].query_gap_bp, -7);
        assert_eq!(mh_clusters[0].bp_left, clean_j.bp_left);
        assert_eq!(mh_clusters[0].bp_right, clean_j.bp_right);
        assert_eq!(mh_clusters[0].support_jumps, 11);

        // 1b. Pass 1 exact-key signed `query_gap_bp`: if two jumps share `(kind, len_delta_bp, bp_left, bp_right)`,
        // smaller signed `query_gap_bp` (`-7 < 0`) wins regardless of arrival order.
        let mut same_key_noisy = clean_j;
        same_key_noisy.query_gap_bp = 0;
        let pass1_clusters = aggregate_jump_clusters(&[same_key_noisy, clean_j], 0);
        assert_eq!(pass1_clusters.len(), 1);
        assert_eq!(pass1_clusters[0].query_gap_bp, -7);

        // 2. Modal `rep_support` tie-break on equal `query_gap_bp`: two smaller upstream buckets
        // (3 + 3 = 6 cumulative) within `max_bp_jitter = 10` must NOT block a 5-read modal bucket!
        let mut b1 = clean_j;
        b1.bp_left = Pos1(clean_j.bp_left.0 - 4);
        b1.bp_right = Pos1(clean_j.bp_right.0 - 4);
        let mut b2 = clean_j;
        b2.bp_left = Pos1(clean_j.bp_left.0 - 2);
        b2.bp_right = Pos1(clean_j.bp_right.0 - 2);
        let mut modal_pool = Vec::new();
        modal_pool.extend(std::iter::repeat_n(b1, 3));
        modal_pool.extend(std::iter::repeat_n(b2, 3));
        modal_pool.extend(std::iter::repeat_n(clean_j, 5));
        let modal_clusters = aggregate_jump_clusters(&modal_pool, 10);
        assert_eq!(modal_clusters.len(), 1);
        assert_eq!(modal_clusters[0].support_jumps, 11);
        assert_eq!(
            modal_clusters[0].bp_left, clean_j.bp_left,
            "5-read modal bucket must beat two 3-read jittered buckets"
        );
        assert_eq!(modal_clusters[0].bp_right, clean_j.bp_right);

        // 3. Pass 3 swapped-endpoint preservation: two distinct Deletion clusters sharing
        // `(min(bp_left,bp_right), max(bp_left,bp_right), Deletion, len_delta_bp)` with swapped
        // `(bp_left, bp_right)` beyond `max_bp_jitter` must BOTH survive Pass 3!
        let mut swap_a = clean_j;
        swap_a.len_delta_bp = -5;
        swap_a.bp_left = Pos1(12_943_780);
        swap_a.bp_right = Pos1(12_943_760);
        swap_a.query_gap_bp = -26;
        let mut swap_b = swap_a;
        swap_b.bp_left = Pos1(12_943_760);
        swap_b.bp_right = Pos1(12_943_780);
        swap_b.query_gap_bp = 14;
        let swapped = aggregate_jump_clusters(&[swap_a, swap_b], 10);
        assert_eq!(
            swapped.len(),
            2,
            "Pass 3 must not overwrite swapped-endpoint clusters sharing (min, max, kind, len_delta_bp)"
        );
        assert_eq!(swapped[0].bp_left, Pos1(12_943_760));
        assert_eq!(swapped[1].bp_left, Pos1(12_943_780));
    }
}
