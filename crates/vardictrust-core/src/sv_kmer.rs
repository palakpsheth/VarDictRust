//! 2-bit packed 192-bit k-mer encoding (`k <= 95`), quality-aware rolling iteration,
//! adaptive multi-`k` ladder selection, and `FiLT3r`-style reference k-mer jump scanning
//! for structural variant and internal tandem duplication (`FLT3-ITD`, `CALR`) detection.
//!
//! # References
//! - Boudry A et al. *Frugal alignment-free identification of FLT3-internal tandem duplications
//!   with FiLT3r.* BMC Bioinformatics 23, 448 (2022). `doi:10.1186/s12859-022-04983-6`
//! - Narzisi G et al. *Genome-wide somatic variant calling using localized colored de Bruijn
//!   graphs (Lancet).* Communications Biology 1, 20 (2018). `doi:10.1038/s42003-018-0023-9`

use crate::reference::{base_2bit, BASE_2BIT_LUT};
use crate::types::Pos1;
use std::collections::BTreeMap;

/// Maximum supported k-mer length (`95 bp` = `190` bits across three `u64` words).
///
/// Using `95` (the largest odd `k` fitting in `3 * 64 = 192` bits) avoids even-length
/// self-reverse-complement palindromes across the adaptive ladder while leaving two spare
/// MSBs in word `0` so 2-bit rolling shifts never overflow `192` bits prior to masking.
pub const MAX_KMER_LEN: usize = 95;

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
    let upper = b.to_ascii_uppercase();
    let code = BASE_2BIT_LUT
        .get(usize::from(upper))
        .copied()
        .unwrap_or(base_2bit(upper));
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
    pub const fn words(self) -> [u64; 3] {
        self.0
    }

    /// Encodes an ASCII DNA slice (`A/C/G/T`, case-insensitive) of length `1..=MAX_KMER_LEN`.
    ///
    /// Returns `None` if `seq.is_empty()`, `seq.len() > MAX_KMER_LEN`, or any byte is
    /// ambiguous/non-ACGT (such as `'N'`).
    #[inline]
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
    pub fn canonical(self, k: usize) -> Option<Self> {
        let [m0, m1, m2] = kmer_mask(k)?;
        let [w0, w1, w2] = self.0;
        let forward = Self([w0 & m0, w1 & m1, w2 & m2]);
        let rc = forward.revcomp(k)?;
        Some(forward.min(rc))
    }

    /// Returns the 3'-most (last) ASCII base (`A/C/G/T`) of `self`.
    #[inline]
    pub const fn last_base(self) -> u8 {
        let [_, _, w2] = self.0;
        decode_2bit_base(w2)
    }

    /// Decodes a `k`-mer back into an uppercase ASCII `Vec<u8>` of length `k`.
    ///
    /// Returns `None` if `k == 0 || k > MAX_KMER_LEN`.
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

/// Rolling `O(1)`-per-base k-mer iterator yielding `(0_based_read_offset, Kmer192)`.
///
/// # Quality Score Encoding (`raw_qual`)
/// `raw_qual` MUST contain **raw numeric Phred scores in `0..=93`** (as stored natively in
/// binary BAM/CRAM records and `noodles` `QualityScores`), **NOT** ASCII Phred+33 (`'!'..='~'`)
/// characters. Callers holding SAM/FASTQ ASCII Phred+33 quality strings must subtract `33`
/// first (see [`decode_phred33`]).
///
/// Any non-ACGT base (such as `'N'`) or base with `raw_qual < min_base_q` resets the rolling
/// window so no yielded `k`-mer ever spans an ambiguous or low-quality base.
#[derive(Clone, Debug)]
pub struct KmerIter<'a> {
    seq: &'a [u8],
    raw_qual: Option<&'a [u8]>,
    k: usize,
    min_base_q: u8,
    mask: [u64; 3],
    pos: usize,
    valid_run: usize,
    current: Kmer192,
}

impl<'a> KmerIter<'a> {
    /// Creates a rolling `k`-mer iterator over `seq` filtering bases with `raw_qual < min_base_q`.
    ///
    /// `raw_qual` expects raw numeric Phred values (`0..=93`), not ASCII Phred+33. If `k == 0`,
    /// `k > MAX_KMER_LEN`, or `seq.len() < k`, the returned iterator is empty.
    #[inline]
    pub fn new(seq: &'a [u8], raw_qual: Option<&'a [u8]>, k: usize, min_base_q: u8) -> Self {
        let Some(mask) = kmer_mask(k).filter(|_| seq.len() >= k) else {
            return Self {
                seq: &[],
                raw_qual: None,
                k: 0,
                min_base_q,
                mask: [0, 0, 0],
                pos: 0,
                valid_run: 0,
                current: Kmer192::ZERO,
            };
        };
        Self {
            seq,
            raw_qual,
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

            let qual_ok = match self.raw_qual {
                None => true,
                Some(q) => q.get(idx).copied().unwrap_or(0) >= self.min_base_q,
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
}

/// Converts a SAM/FASTQ ASCII Phred+33 quality slice (`'!'..='~'`) into raw numeric Phred
/// bytes (`0..=93`) suitable for [`KmerIter::new`].
#[inline]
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
/// additionally treats inverted-repeat collisions (where both `kmer` and `kmer.revcomp(k)` exist
/// in the reference window, such as subtelomeric inverted `Alu` pairs in Issue `#234`) as
/// [`RefKmerHit::Ambiguous`].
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
    /// Returns `None` if `k == 0`, `k > MAX_KMER_LEN`, `ref_start.0 == 0`, or the slice end
    /// overflows `u32`.
    pub fn build(ref_seq: &[u8], ref_start: Pos1, k: usize) -> Option<Self> {
        if k == 0 || k > MAX_KMER_LEN || ref_start.0 == 0 {
            return None;
        }
        let max_offset = u32::try_from(ref_seq.len().saturating_sub(1)).ok()?;
        let _ = ref_start.0.checked_add(max_offset)?;

        let mut table: BTreeMap<Kmer192, RefKmerPos> = BTreeMap::new();
        for (offset, kmer) in KmerIter::without_qual(ref_seq, k) {
            let Ok(off_u32) = u32::try_from(offset) else {
                continue;
            };
            let pos = Pos1(ref_start.0 + off_u32);
            table
                .entry(kmer)
                .and_modify(|e| *e = RefKmerPos::Ambiguous)
                .or_insert(RefKmerPos::Unique(pos));
        }
        Some(Self {
            k,
            ref_start,
            ref_len: ref_seq.len(),
            table,
        })
    }

    /// Indexed k-mer size (`1..=MAX_KMER_LEN`).
    #[inline]
    pub const fn k(&self) -> usize {
        self.k
    }

    /// 1-based genomic start coordinate of the indexed reference slice.
    #[inline]
    pub const fn ref_start(&self) -> Pos1 {
        self.ref_start
    }

    /// Length in base pairs of the indexed reference slice.
    #[inline]
    pub const fn ref_len(&self) -> usize {
        self.ref_len
    }

    /// Total distinct forward `k`-mers stored in the index (unique + ambiguous).
    #[inline]
    pub fn len(&self) -> usize {
        self.table.len()
    }

    /// Returns `true` when the index contains zero valid `k`-mers.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.table.is_empty()
    }

    /// Returns the underlying ordered `BTreeMap<Kmer192, RefKmerPos>`.
    #[inline]
    pub fn map(&self) -> &BTreeMap<Kmer192, RefKmerPos> {
        &self.table
    }

    /// Looks up `kmer` strictly on the forward (`+`) reference strand.
    #[inline]
    pub fn lookup(&self, kmer: Kmer192) -> Option<RefKmerPos> {
        self.table.get(&kmer).copied()
    }

    /// Looks up `kmer` across both `+` and `-` reference strands, marking direct repeats,
    /// palindromes, and inverted-repeat collisions as [`RefKmerHit::Ambiguous`].
    #[inline]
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
fn build_jump_between_runs(left: AnchorRun, right: AnchorRun, k: usize) -> Option<KmerJump> {
    let k_u32 = u32::try_from(k).ok()?;
    let k_minus_1 = k_u32.saturating_sub(1);
    let query_gap_bp =
        (right.first_read_offset as i64) - (left.last_read_offset.saturating_add(k) as i64);
    let delta_q = (right.first_read_offset as i64) - (left.last_read_offset as i64);

    match (left.strand, right.strand) {
        (KmerStrand::Forward, KmerStrand::Forward) => {
            let delta_ref = i64::from(right.first_ref_pos.0) - i64::from(left.last_ref_pos.0);
            let len_delta_bp = delta_q - delta_ref;
            if len_delta_bp == 0 {
                return None;
            }
            let bp_left = Pos1(left.last_ref_pos.0.saturating_add(k_minus_1));
            let bp_right = right.first_ref_pos;
            let kind = if len_delta_bp < 0 {
                JumpKind::Deletion
            } else if bp_right.0 <= bp_left.0 {
                JumpKind::TandemDuplication
            } else {
                JumpKind::Insertion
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
            let kind = if len_delta_bp < 0 {
                JumpKind::Deletion
            } else if bp_right.0 <= bp_left.0 {
                JumpKind::TandemDuplication
            } else {
                JumpKind::Insertion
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
        (KmerStrand::Forward, KmerStrand::Reverse) => {
            let bp1 = Pos1(left.last_ref_pos.0.saturating_add(k_minus_1));
            let bp2 = Pos1(right.first_ref_pos.0.saturating_add(k_minus_1));
            let (bp_left, bp_right) = (bp1.min(bp2), bp1.max(bp2));
            let len_delta_bp = i64::from(bp_right.0) - i64::from(bp_left.0);
            Some(KmerJump {
                kind: JumpKind::Inversion,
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
        (KmerStrand::Reverse, KmerStrand::Forward) => {
            let bp1 = left.last_ref_pos;
            let bp2 = right.first_ref_pos;
            let (bp_left, bp_right) = (bp1.min(bp2), bp1.max(bp2));
            let len_delta_bp = i64::from(bp_right.0) - i64::from(bp_left.0);
            Some(KmerJump {
                kind: JumpKind::Inversion,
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
    }
}

/// Scans a single read against `index`, returning any `FiLT3r`-style reference k-mer jumps.
///
/// Co-linear reads (including wildtype reads carrying isolated SNVs, MNVs, or `Q < min_base_q`
/// masked bases) perform **zero heap allocations** and return an empty `Vec`.
///
/// `raw_qual` expects raw numeric Phred scores (`0..=93`), not ASCII Phred+33.
pub fn scan_read_kmer_jumps(
    seq: &[u8],
    raw_qual: Option<&[u8]>,
    min_base_q: u8,
    index: &RefKmerIndex,
) -> Vec<KmerJump> {
    let mut first_run: Option<AnchorRun> = None;
    let mut extra_runs: Vec<AnchorRun> = Vec::new();

    for (read_offset, kmer) in KmerIter::new(seq, raw_qual, index.k(), min_base_q) {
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

/// Aggregates read-level [`KmerJump`] observations into deterministic breakpoint clusters
/// using **only** [`BTreeMap`] (zero `HashMap` iteration).
///
/// Jumps that share an identical `(JumpKind, len_delta_bp)` and whose `(bp_left, bp_right)`
/// both lie within `<= max_bp_jitter` bp (e.g. when a nearby SNV backs off one flanking k-mer
/// while keeping `len_delta_bp` invariant) are merged into the modal/tightest-gap representative,
/// while co-occurring subclones with distinct `len_delta_bp` (such as `75 bp`, `126 bp`, and
/// `213 bp` ITDs in `SRR15006376`) never collide.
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
                if j.query_gap_bp.unsigned_abs() < b.query_gap_bp.unsigned_abs() {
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

    // Pass 2: group by `(kind, len_delta_bp)` in a `BTreeMap` and merge jittered coordinates
    // within `max_bp_jitter`, preferring tighter `|query_gap_bp|` then higher support.
    let mut by_event: BTreeMap<(JumpKind, i64), Vec<JumpCluster>> = BTreeMap::new();
    for (key, bucket) in exact {
        let clusters = by_event.entry((key.kind, key.len_delta_bp)).or_default();

        let merged_into_existing = clusters.iter_mut().find(|c| {
            c.bp_left.0.abs_diff(key.bp_left.0) <= max_bp_jitter
                && c.bp_right.0.abs_diff(key.bp_right.0) <= max_bp_jitter
        });

        if let Some(c) = merged_into_existing {
            let candidate_tighter = bucket.query_gap_bp.unsigned_abs()
                < c.query_gap_bp.unsigned_abs()
                || (bucket.query_gap_bp.unsigned_abs() == c.query_gap_bp.unsigned_abs()
                    && bucket.support_jumps > c.support_jumps);
            if candidate_tighter {
                c.bp_left = key.bp_left;
                c.bp_right = key.bp_right;
                c.query_gap_bp = bucket.query_gap_bp;
            }
            c.support_jumps = c.support_jumps.saturating_add(bucket.support_jumps);
            c.fwd_jumps = c.fwd_jumps.saturating_add(bucket.fwd_jumps);
            c.rev_jumps = c.rev_jumps.saturating_add(bucket.rev_jumps);
            c.max_min_flank_kmers = c.max_min_flank_kmers.max(bucket.max_min_flank_kmers);
        } else {
            clusters.push(JumpCluster {
                kind: key.kind,
                bp_left: key.bp_left,
                bp_right: key.bp_right,
                len_delta_bp: key.len_delta_bp,
                query_gap_bp: bucket.query_gap_bp,
                support_jumps: bucket.support_jumps,
                fwd_jumps: bucket.fwd_jumps,
                rev_jumps: bucket.rev_jumps,
                max_min_flank_kmers: bucket.max_min_flank_kmers,
            });
        }
    }

    // Pass 3: deterministic coordinate-ordered emission via `BTreeMap`.
    let mut ordered: BTreeMap<(Pos1, Pos1, JumpKind, i64), JumpCluster> = BTreeMap::new();
    for (_, clusters) in by_event {
        for c in clusters {
            let low = c.bp_left.min(c.bp_right);
            let high = c.bp_left.max(c.bp_right);
            ordered.insert((low, high, c.kind, c.len_delta_bp), c);
        }
    }
    ordered.into_values().collect()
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
                b'T' => b'A',
                other => other,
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
    /// Exercises `Kmer192` round-trip, rolling `push_base`, `revcomp`, `canonical`, and
    /// lexicographical `Ord` on subsequences of `FLT3_EX14_15_SEQ` (`chr13:28033853-28034320`,
    /// `GRCh38.d1.vd1.fa`) across all word-boundary edge lengths (`k = 1, 31, 32, 33, 64, 65, 95`)
    /// plus `k = 0` and `k = 96` rejection.
    #[test]
    fn kmer192_word_boundaries_k1_k32_k64_k95_and_k96_rejected() {
        assert_eq!(MAX_KMER_LEN, 95);
        assert_eq!(DEFAULT_MIN_BASE_Q, 10);

        // Reject k == 0 and k == 96 (> MAX_KMER_LEN).
        assert!(Kmer192::from_slice(b"").is_none());
        assert!(Kmer192::from_slice(&FLT3_EX14_15_SEQ[..96]).is_none());
        let seed1 = Kmer192::from_slice(b"A").unwrap();
        assert!(seed1.push_base(b'C', 0).is_none());
        assert!(seed1.push_base(b'C', 96).is_none());
        assert!(seed1.revcomp(0).is_none());
        assert!(seed1.revcomp(96).is_none());
        assert!(seed1.canonical(0).is_none());
        assert!(seed1.canonical(96).is_none());
        assert!(seed1.to_bytes(0).is_none());
        assert!(seed1.to_bytes(96).is_none());
        assert_eq!(KmerIter::without_qual(FLT3_EX14_15_SEQ, 0).count(), 0);
        assert_eq!(KmerIter::without_qual(FLT3_EX14_15_SEQ, 96).count(), 0);
        assert!(RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 0).is_none());
        assert!(RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 96).is_none());

        // Exhaustively verify k = 1, 31, 32, 33, 64, 65, 95 on real FLT3 exon 14-15 sequence.
        let window = &FLT3_EX14_15_SEQ[..160];
        for k in [1usize, 31, 32, 33, 64, 65, 95] {
            let iter_kmers: Vec<(usize, Kmer192)> = KmerIter::without_qual(window, k).collect();
            assert_eq!(iter_kmers.len(), window.len() - k + 1, "k={k}");

            let mut rolling = Kmer192::from_slice(&window[..k]).unwrap();
            for (offset, &(iter_off, iter_kmer)) in iter_kmers.iter().enumerate() {
                assert_eq!(iter_off, offset, "k={k}");
                let slice = &window[offset..offset + k];
                let direct = Kmer192::from_slice(slice).unwrap();
                assert_eq!(iter_kmer, direct, "k={k} offset={offset}");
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
    /// `m0_itd_calr.json` to prove `Q = 14` is preserved at `DEFAULT_MIN_BASE_Q = 10` (and
    /// shattered if `min_base_q = 15`), while `Q = 2` (`'#'`) and ambiguous `'N'` bases are
    /// cleanly masked without false jumps.
    #[test]
    fn kmer_iter_keeps_q14_masks_q2_and_rejects_ambiguous_n() {
        let seq = b"CGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTGGGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATG";
        let ascii_qual = b"</AA//E/EEAEAE/<<///A<EEEAE//EAEAE/AA/A<EEAE/EEEEEEEEEEEEEEEEEEEAEE/EEEEEEEEAEEEEE/EEEEEEEEEEEEEE/E/EEEEEEEEEEEEEEEEE6EEEEE6EEAEEEEEEEEEEAEEEEEEEAAAAA";
        let raw_qual = decode_phred33(ascii_qual);

        // Confirm real read contains Q=14 ('/' -> 47 - 33 = 14) and zero bases < 10.
        assert!(raw_qual.contains(&14));
        assert!(raw_qual.iter().all(|&q| q >= DEFAULT_MIN_BASE_Q));

        // At DEFAULT_MIN_BASE_Q = 10, every 31-mer across the 150 bp read is retained (120 31-mers).
        let kmers_q10: Vec<_> =
            KmerIter::new(seq, Some(&raw_qual), 31, DEFAULT_MIN_BASE_Q).collect();
        assert_eq!(kmers_q10.len(), seq.len() - 31 + 1);

        let idx = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 31).unwrap();
        let jumps_q10 = scan_read_kmer_jumps(seq, Some(&raw_qual), DEFAULT_MIN_BASE_Q, &idx);
        assert_eq!(jumps_q10.len(), 1);
        assert_eq!(jumps_q10[0].len_delta_bp, 69);

        // At min_base_q = 15 (forbidden threshold), Q=14 bases shatter the 40S soft-clip anchor completely!
        let jumps_q15 = scan_read_kmer_jumps(seq, Some(&raw_qual), 15, &idx);
        assert!(
            jumps_q15.is_empty(),
            "Q>=15 shatters Illumina 6-level Q=14 junction anchor on SRR15006504.2540460"
        );

        // Inject a Q=2 base at index 60 of a wildtype FLT3 segment: all 31 k-mers overlapping
        // index 60 (starts 30..=60) are masked, and co-linearity produces 0 false jumps.
        let wt_seq = &FLT3_EX14_15_SEQ[..120];
        let mut q_with_q2 = vec![36u8; wt_seq.len()];
        q_with_q2[60] = 2;
        let masked_kmers: Vec<_> =
            KmerIter::new(wt_seq, Some(&q_with_q2), 31, DEFAULT_MIN_BASE_Q).collect();
        assert_eq!(masked_kmers.len(), (120 - 31 + 1) - 31);
        assert!(masked_kmers
            .iter()
            .all(|&(off, _)| off + 31 <= 60 || off > 60));
        assert!(
            scan_read_kmer_jumps(wt_seq, Some(&q_with_q2), DEFAULT_MIN_BASE_Q, &idx).is_empty()
        );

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
    /// Verbatim subtelomeric inverted *Alu* breakpoint slices from Issue `#234`
    /// (`P5_C12D4_FFG_IL_N_6h`, `chr1:33944-34144` BP1 + `chr1:35266-35466` BP2, `GRCh38.d1.vd1.fa`,
    /// `m0_sink_dup.json` `task3_issue_234_inv_forensics`), verifying that both direct repeats and
    /// inverted *Alu* repeats are marked `Ambiguous` and cannot emit false `<INV>` jumps.
    #[test]
    fn ref_kmer_index_marks_direct_and_inverted_alu_repeats_ambiguous() {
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
            let q = decode_phred33(r.ascii_qual);
            let jumps = scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index);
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
            let q = decode_phred33(r.ascii_qual);
            let jumps = scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index);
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
    /// tuples from `C08-D3_AML_ITDpos_bwa_SRR15006504.cram` (`m0_itd_calr.json`).
    #[test]
    fn real_c08_d3_srr15006504_69bp_itd_with_2bp_spacer_and_wt_controls() {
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

        let index = RefKmerIndex::build(FLT3_EX14_15_SEQ, FLT3_EX14_15_START1, 31).unwrap();
        let mut all_jumps = Vec::new();
        for r in &MUT_READS {
            let q = decode_phred33(r.ascii_qual);
            let jumps = scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index);
            assert_eq!(jumps.len(), 1, "expected 1 ITD jump on {}", r.qname);
            assert_eq!(jumps[0].kind, JumpKind::TandemDuplication);
            assert_eq!(jumps[0].len_delta_bp, 69);
            assert_eq!(jumps[0].bp_left, Pos1(28_034_182));
            assert_eq!(jumps[0].bp_right, Pos1(28_034_116));
            assert_eq!(jumps[0].query_gap_bp, 2); // 2 bp non-templated 'GG' spacer
            all_jumps.extend(jumps);
        }
        for r in &WT_READS {
            let q = decode_phred33(r.ascii_qual);
            assert!(scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index).is_empty());
        }

        let clusters = aggregate_jump_clusters(&all_jumps, 31);
        assert_eq!(clusters.len(), 1);
        assert_eq!(clusters[0].len_delta_bp, 69);
        assert_eq!(clusters[0].query_gap_bp, 2);
        assert_eq!(clusters[0].support_jumps, 6);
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
            let q = decode_phred33(r.ascii_qual);
            let jumps = scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index31);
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
            let q = decode_phred33(r.ascii_qual);
            let jumps = scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index31);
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
            let q = decode_phred33(r.ascii_qual);
            for (_, km) in KmerIter::new(r.seq, Some(&q), 31, DEFAULT_MIN_BASE_Q) {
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
            let q = decode_phred33(r.ascii_qual);
            let jumps = scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index31);
            assert_eq!(jumps.len(), 1, "213bp read {}", r.qname);
            assert_eq!(jumps[0].len_delta_bp, 213);
            assert_eq!(jumps[0].bp_left, Pos1(28_034_152));
            assert_eq!(jumps[0].bp_right, Pos1(28_033_947));
            assert_eq!(jumps[0].query_gap_bp, 7);
            pooled_jumps.extend(jumps);
        }

        for r in &WT_READS {
            let q = decode_phred33(r.ascii_qual);
            assert!(scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index31).is_empty());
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
    /// from `C06-D4_MPN_CALRpos_SRR30868984.cram` (`m0_itd_calr.json`).
    #[test]
    fn real_c06_d4_srr30868984_calr_52d_and_wt_controls() {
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
        // + 7 bp microhomology = 62 bp left ref match) detect the exact -52 bp deletion!
        for k in [31usize, 55] {
            let index = RefKmerIndex::build(CALR_EX9_SEQ, CALR_EX9_START1, k).unwrap();
            let mut jumps_all = Vec::new();
            for r in &MUT_52D {
                let q = decode_phred33(r.ascii_qual);
                let jumps = scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index);
                assert_eq!(jumps.len(), 1, "CALR 52D read {} at k={k}", r.qname);
                assert_eq!(jumps[0].kind, JumpKind::Deletion);
                assert_eq!(jumps[0].len_delta_bp, -52);
                jumps_all.extend(jumps);
            }
            for r in &WT_READS {
                let q = decode_phred33(r.ascii_qual);
                assert!(
                    scan_read_kmer_jumps(r.seq, Some(&q), DEFAULT_MIN_BASE_Q, &index).is_empty()
                );
            }
            let clusters = aggregate_jump_clusters(&jumps_all, 31);
            assert_eq!(clusters.len(), 1);
            assert_eq!(clusters[0].kind, JumpKind::Deletion);
            assert_eq!(clusters[0].len_delta_bp, -52);
            assert_eq!(clusters[0].support_jumps, 6);
        }

        // At k=75 (exceeding the 62 bp AmpliSeq 5' flank), left anchor vanishes — confirming why
        // adaptive_k_ladder(151) MUST retain k=31 and k=55.
        let index75 = RefKmerIndex::build(CALR_EX9_SEQ, CALR_EX9_START1, 75).unwrap();
        let q0 = decode_phred33(MUT_52D[0].ascii_qual);
        assert!(
            scan_read_kmer_jumps(MUT_52D[0].seq, Some(&q0), DEFAULT_MIN_BASE_Q, &index75)
                .is_empty()
        );
    }
}
