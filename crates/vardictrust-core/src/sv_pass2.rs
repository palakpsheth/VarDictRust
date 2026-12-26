//! Single-contig-pinned Pass 2 breakpoint refiner and EOF unplaced-OEA rescue (`--sv=graph|full`).
//!
//! Consumes Pass 1 [`GlobalSvGraph`] breakpoint clusters and `SvMode::Full` one-end-anchored
//! (`OEA`) `<INS>` loci without thrashing chromosome-scale reference or CRAM caches:
//! - **Wave A (`tid1` ascending) & Wave B (`tid2` ascending):** pins one reference contig at a
//!   time via [`Reference`] and `crate::bam::pin_cram_contig_for_spec`, pre-checks every
//!   `[bp_est - 600, bp_est + 600]` window against `crate::bam::cram_slice_density_in_window`
//!   and [`SinkGuardConfig::crai_sv_rescan_hard_skip_slices_1kb`] (`64`, `Issue #229`), fetches
//!   `<= 256` reads across `b1:b2` sub-BAMs/CRAMs, refines consensus soft-clip coordinates and
//!   non-templated junction insertions, and verifies oriented 2-breakpoint junction haplotypes via
//!   [`crate::sv_score::score_reads_against_haplotypes`] (`min_score_margin = 12`) with a
//!   high-MAPQ discordant-pair-only `IMPRECISE` fallback (`SV_140/SV_187`), matched-normal
//!   germline veto, and atomic paired `FILTER` / `VRBND_<n>_{1,2}` / `OFFTARGET_MATE` emission.
//! - **Bounded EOF `*` unplaced-OEA `<INS>` rescue (`SvMode::Full`):** queries unplaced unmapped
//!   mates matching [`GlobalSvGraph::unplaced_qname_hashes`] once under `UnplacedScanBudget`,
//!   pairs them by [`qname_hash`] to [`GlobalSvGraph::collect_oea_ins_loci`], reconstructs
//!   insertions via [`crate::sv_asm`], [`crate::sv_align`], and [`crate::sv_score`] (emitting
//!   explicit `Insertion` alleles up to [`MAX_CONTIG_LEN`] or `IMPRECISE` `<INS>` when
//!   `> MAX_CONTIG_LEN`), and deduplicates against `existing_local_sv_positions` within `±128 bp`.

#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

use crate::bam::{
    cram_slice_density_in_window, is_placed_oea_flags, mate_reference_is_equal,
    pin_cram_contig_for_spec, query_region_iter_with_prefilter, query_unplaced_unmapped_bounded,
    split_colon_bam_paths, BamPreFilter, SamRecord, UnplacedOeaRead, UnplacedScanBudget,
};
use crate::config::{
    validate_vcf_nonneg_float_token, validate_vcf_nonneg_i32_token, validate_vcf_pval_token,
    Config, SvMode, VcfThreshold,
};
use crate::reference::{base_2bit, ensure_overhang_reference_loaded, fetch_subsequence, Reference};
use crate::stats::FisherExact;
use crate::sv_align::{
    align_anchored_contig_to_ref, align_contig_to_ref, AlignedSvEvent, SvAlignConfig, SvEventKind,
    DEFAULT_SV_ALIGN_CONFIG, MIN_BAND_WIDTH,
};
use crate::sv_asm::{
    assemble_local_contigs, assemble_local_contigs_at_k, AsmRead, AssembledContig,
    SvAssemblerConfig, DEFAULT_SV_ASSEMBLER_CONFIG, MAX_CONTIG_LEN,
};
use crate::sv_graph::{
    normalize_bed_intervals, pos_in_bed_intervals, qname_hash, BndClusterCandidate, BndOrientation,
    GlobalSvGraph, OeaInsLocus, DEFAULT_FALLBACK_MAX_NORMAL_TLEN, MAX_MAX_NORMAL_TLEN_BP,
    MIN_DISCORDANT_INTRA_TLEN_BP, MIN_INTRA_SA_SPAN_BP, MIN_SA_CLIP_BP,
};
use crate::sv_kmer::QualSlice;
use crate::sv_score::{
    build_haplotype_pair, score_reads_against_haplotypes, score_single_read, HaplotypeSupport,
    ReadSupportClass, ScoreRead, SvScoreConfig, DEFAULT_HAPLOTYPE_FLANK_BP,
    DEFAULT_SV_SCORE_CONFIG,
};
use crate::sv_sink::{should_hard_skip_sv_rescan, SinkGuardConfig};
use crate::types::{round_half_even_compat, Pos0, Pos1, StackBuf, VardictError};
use crate::util::reverse_complement;

/// Half-width in base pairs (`600 bp`) fetched around each Pass 2 breakpoint estimate (`[bp_est - 600, bp_est + 600]`).
pub const PASS2_WINDOW_FLANK_BP: u32 = 600;

/// Maximum alignment records (`256`) decoded per sample across `b1:b2` sub-BAMs/CRAMs in one Pass 2 window.
pub const MAX_PASS2_WINDOW_READS: usize = 256;

/// Minimum strict `Alt - Ref` haplotype alignment score margin (`12`) required for precise Pass 2 verification.
pub const PASS2_MIN_SCORE_MARGIN: i32 = 12;

/// Minimum deduplicated Tumor discordant-pair count (`4`) required for DP-only `IMPRECISE` `BND` emission (`SV_140/SV_187`).
pub const MIN_IMPRECISE_DP_SUPPORT: u32 = 4;

/// Minimum per-side mean mapping quality (`20.0`) required for DP-only `IMPRECISE` `BND` emission.
pub const MIN_IMPRECISE_MEAN_MAPQ: f64 = 20.0;

/// Matched-normal same-orientation discordant-pair count (`2`) triggering germline `STATUS` veto.
pub const NORMAL_VETO_MIN_DP: u32 = 2;

/// Matched-normal exact-breakpoint split-read count (`1`) triggering germline `STATUS` veto.
pub const NORMAL_VETO_MIN_SR: u32 = 1;

/// Coordinate deduplication radius (`128 bp`) suppressing rescued `SvMode::Full` `<INS>` calls near existing `--sv=local` calls.
pub const OEA_LOCAL_SV_DEDUP_RADIUS_BP: u32 = 128;

/// Hard memory ceiling (`128 MiB`) on junction-overlapping reads retained simultaneously between Wave A and Wave B.
pub const MAX_PASS2_RETAINED_READ_BYTES: usize = 128 * 1024 * 1024;

/// Contig lookup table mapping `tid` (`u32`) to `(chrom_name, contig_length_bp)`.
pub type ContigTable = BTreeMap<u32, (String, u32)>;

/// Builds a [`ContigTable`] assigning dense `0..contigs.len()` `tid` keys to `(chrom, length_bp)` entries.
#[must_use]
pub fn contig_table_from_slice(contigs: &[(String, u32)]) -> ContigTable {
    let mut table = ContigTable::new();
    for (idx, (chrom, len)) in contigs.iter().enumerate() {
        if let Ok(tid) = u32::try_from(idx) {
            table.insert(tid, (chrom.clone(), *len));
        }
    }
    table
}

/// One refined VCFv4.2/v4.3 breakend (`BND`) record belonging to an atomic [`Pass2BndPair`].
#[derive(Clone, Debug, PartialEq)]
pub struct Pass2BndBreakend {
    /// Breakend reference contig name (`#CHROM`).
    pub chrom: String,
    /// Canonical contig ID in [`ContigTable`].
    pub tid: u32,
    /// Refined 1-based breakend coordinate (`POS`).
    pub pos: Pos1,
    /// Uppercase `ACGTN` reference anchor base at `pos` (`REF`).
    pub ref_base: u8,
    /// Formatted VCFv4.2/v4.3 breakend `ALT` string (`t[chr:pos[`, `]chr:pos]t`, `t]chr:pos]`, or `[chr:pos[t`).
    pub alt: String,
    /// Breakend VCF `ID` (`VRBND_<n>_1` or `VRBND_<n>_2`).
    pub id: String,
    /// Reciprocal partner breakend VCF `ID` (`INFO/MATEID`).
    pub mate_id: String,
    /// Shared atomic breakend event identifier (`INFO/EVENT`, `VRBND_<n>`).
    pub event_id: String,
    /// Breakend orientation from `(chrom, pos)` toward `(mate_chrom, mate_pos)`.
    pub orient: BndOrientation,
    /// Partner breakend reference contig name.
    pub mate_chrom: String,
    /// Partner breakend contig ID.
    pub mate_tid: u32,
    /// Partner breakend 1-based coordinate.
    pub mate_pos: Pos1,
    /// `true` when emitted via the discordant-pair-only `IMPRECISE` gate (`INFO/IMPRECISE`).
    pub imprecise: bool,
    /// `true` when the partner (`mate`) breakend lies outside the target BED regions (`INFO/OFFTARGET_MATE`).
    pub offtarget_mate: bool,
    /// Reconciled Tumor (or single-sample) total depth (`dp >= ref_fwd + ref_rev + vd`).
    pub dp: u32,
    /// Tumor (or single-sample) variant fragment depth (`vd == sr + sp == alt_fwd + alt_rev`).
    pub vd: u32,
    /// Tumor (or single-sample) forward-strand wildtype reference depth at `pos`.
    pub ref_fwd: u32,
    /// Tumor (or single-sample) reverse-strand wildtype reference depth at `pos`.
    pub ref_rev: u32,
    /// Tumor (or single-sample) forward-strand variant support at this breakend.
    pub alt_fwd: u32,
    /// Tumor (or single-sample) reverse-strand variant support at this breakend.
    pub alt_rev: u32,
    /// Mean Phred base quality across Tumor (or single-sample) supporting reads.
    pub mean_qual: f64,
    /// Mean mapping quality across Tumor (or single-sample) supporting reads at this breakend.
    pub mean_mapq: f64,
    /// Deduplicated Tumor (or single-sample) split-read (`SPLITREAD`) count.
    pub sr: u32,
    /// Deduplicated Tumor (or single-sample) discordant span-pair (`SPANPAIR`) count.
    pub sp: u32,
    /// Reconciled Matched Normal total depth (`0` in single-sample mode).
    pub normal_dp: u32,
    /// Matched Normal variant fragment depth (`normal_vd == normal_sr + normal_sp == normal_alt_fwd + normal_alt_rev`).
    pub normal_vd: u32,
    /// Matched Normal forward-strand wildtype reference depth at `pos`.
    pub normal_ref_fwd: u32,
    /// Matched Normal reverse-strand wildtype reference depth at `pos`.
    pub normal_ref_rev: u32,
    /// Matched Normal forward-strand variant support at this breakend.
    pub normal_alt_fwd: u32,
    /// Matched Normal reverse-strand variant support at this breakend.
    pub normal_alt_rev: u32,
    /// Mean Phred base quality across Matched Normal supporting (or local) reads.
    pub normal_mean_qual: f64,
    /// Mean mapping quality across Matched Normal supporting (or local) reads.
    pub normal_mean_mapq: f64,
    /// Deduplicated Matched Normal exact-breakpoint split-read count.
    pub normal_sr: u32,
    /// Deduplicated Matched Normal same-orientation discordant span-pair count.
    pub normal_sp: u32,
    /// Atomic pair `FILTER` string (`"PASS"` or `;`-delimited header-declared filter IDs, identical on `bp1` and `bp2`).
    pub filter: String,
    /// Somatic `STATUS` (`"StrongSomatic"`, `"LikelySomatic"`, or `"Germline"` in somatic mode; `""` in single-sample mode).
    pub status: String,
    /// Non-negative VCF `QUAL` score (`floor(log2(vd) * round(mean_qual, 1))`, `>= 0.0`).
    pub qual: f64,
}

impl Pass2BndBreakend {
    /// Tumor (or single-sample) allele frequency `vd / dp` in `0.0..=1.0` (`0.0` when `dp == 0`).
    #[inline]
    #[must_use]
    pub fn af(&self) -> f64 {
        if self.dp == 0 {
            0.0
        } else {
            (f64::from(self.vd) / f64::from(self.dp)).clamp(0.0, 1.0)
        }
    }

    /// Matched Normal allele frequency `normal_vd / normal_dp` in `0.0..=1.0` (`0.0` when `normal_dp == 0`).
    #[inline]
    #[must_use]
    pub fn normal_af(&self) -> f64 {
        if self.normal_dp == 0 {
            0.0
        } else {
            (f64::from(self.normal_vd) / f64::from(self.normal_dp)).clamp(0.0, 1.0)
        }
    }

    /// Returns `true` when `self.filter == "PASS"`.
    #[inline]
    #[must_use]
    pub fn is_pass(&self) -> bool {
        self.filter == "PASS"
    }
}

/// Atomic reciprocal pair of refined VCFv4.2/v4.3 breakends (`VRBND_<n>_1` and `VRBND_<n>_2`).
#[derive(Clone, Debug, PartialEq)]
pub struct Pass2BndPair {
    /// Canonical lower breakend (`(bp1.tid, bp1.pos) <= (bp2.tid, bp2.pos)`).
    pub bp1: Pass2BndBreakend,
    /// Reciprocal partner breakend (`bp2.orient == bp1.orient.reciprocal()`, `bp2.filter == bp1.filter`).
    pub bp2: Pass2BndBreakend,
}

/// Novel or tandem insertion rescued via `SvMode::Full` bounded EOF `*` unplaced-OEA assembly.
#[derive(Clone, Debug, PartialEq)]
pub struct Pass2RescuedIns {
    /// Target contig ID in [`ContigTable`].
    pub tid: u32,
    /// Target contig name (`#CHROM`).
    pub chrom: String,
    /// Canonical 1-based VCF anchor coordinate (`POS`).
    pub pos: Pos1,
    /// Uppercase VCF `REF` allele bytes (`1 bp` anchor when symbolic `<INS>` or pure insertion).
    pub ref_allele: Vec<u8>,
    /// Uppercase explicit `ALT` allele bytes (`<= MAX_CONTIG_LEN`) or `b"<INS>"` when `imprecise` (`> MAX_CONTIG_LEN`).
    pub alt_allele: Vec<u8>,
    /// Positive insertion length in base pairs (`INFO/SVLEN`).
    pub sv_len: i32,
    /// `true` when the novel insertion exceeds [`MAX_CONTIG_LEN`] (`4,096 bp`) and is emitted as symbolic `<INS>`.
    pub imprecise: bool,
    /// Reconciled Tumor (or single-sample) total depth (`dp >= ref_fwd + ref_rev + vd`).
    pub dp: u32,
    /// Tumor (or single-sample) variant depth (`vd == alt_fwd + alt_rev`).
    pub vd: u32,
    /// Tumor (or single-sample) forward-strand wildtype reference depth.
    pub ref_fwd: u32,
    /// Tumor (or single-sample) reverse-strand wildtype reference depth.
    pub ref_rev: u32,
    /// Tumor (or single-sample) forward-strand variant depth.
    pub alt_fwd: u32,
    /// Tumor (or single-sample) reverse-strand variant depth.
    pub alt_rev: u32,
    /// Mean Phred base quality across Tumor (or single-sample) `Alt`-supporting reads.
    pub mean_qual: f64,
    /// Mean anchor mapping quality across Tumor (or single-sample) `Alt`-supporting reads.
    pub mean_mapq: f64,
    /// Tumor (or single-sample) split/clipped `Alt` read count (`SPLITREAD`).
    pub sr: u32,
    /// Tumor (or single-sample) unplaced-OEA span-pair `Alt` read count (`SPANPAIR`).
    pub sp: u32,
    /// Reconciled Matched Normal total depth (`0` in single-sample mode).
    pub normal_dp: u32,
    /// Matched Normal variant depth (`normal_vd == normal_alt_fwd + normal_alt_rev`).
    pub normal_vd: u32,
    /// Matched Normal forward-strand wildtype reference depth.
    pub normal_ref_fwd: u32,
    /// Matched Normal reverse-strand wildtype reference depth.
    pub normal_ref_rev: u32,
    /// Matched Normal forward-strand variant depth.
    pub normal_alt_fwd: u32,
    /// Matched Normal reverse-strand variant depth.
    pub normal_alt_rev: u32,
    /// Mean Phred base quality across Matched Normal `Alt`-supporting reads.
    pub normal_mean_qual: f64,
    /// Mean anchor mapping quality across Matched Normal `Alt`-supporting reads.
    pub normal_mean_mapq: f64,
    /// Matched Normal split/clipped `Alt` read count.
    pub normal_sr: u32,
    /// Matched Normal unplaced-OEA span-pair `Alt` read count.
    pub normal_sp: u32,
    /// VCF `FILTER` string (`"PASS"` or `;`-delimited header-declared filter IDs).
    pub filter: String,
    /// Somatic `STATUS` (`"StrongSomatic"`, `"LikelySomatic"`, or `"Germline"` in somatic mode; `""` in single-sample mode).
    pub status: String,
    /// Non-negative VCF `QUAL` score (`>= 0.0`).
    pub qual: f64,
}

impl Pass2RescuedIns {
    /// Returns `true` when `self.alt_allele == b"<INS>"`.
    #[inline]
    #[must_use]
    pub fn is_symbolic_ins(&self) -> bool {
        self.alt_allele.as_slice() == b"<INS>"
    }

    /// Tumor (or single-sample) allele frequency `vd / dp` in `0.0..=1.0` (`0.0` when `dp == 0`).
    #[inline]
    #[must_use]
    pub fn af(&self) -> f64 {
        if self.dp == 0 {
            0.0
        } else {
            (f64::from(self.vd) / f64::from(self.dp)).clamp(0.0, 1.0)
        }
    }

    /// Matched Normal allele frequency `normal_vd / normal_dp` in `0.0..=1.0` (`0.0` when `normal_dp == 0`).
    #[inline]
    #[must_use]
    pub fn normal_af(&self) -> f64 {
        if self.normal_dp == 0 {
            0.0
        } else {
            (f64::from(self.normal_vd) / f64::from(self.normal_dp)).clamp(0.0, 1.0)
        }
    }

    /// Returns `true` when `self.filter == "PASS"`.
    #[inline]
    #[must_use]
    pub fn is_pass(&self) -> bool {
        self.filter == "PASS"
    }
}

/// Lightweight scalar counters summarizing a Pass 2 execution.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Pass2Summary {
    /// Number of atomic [`Pass2BndPair`] events emitted.
    pub bnd_pairs: usize,
    /// Number of `SvMode::Full` [`Pass2RescuedIns`] events emitted.
    pub rescued_ins: usize,
    /// Number of Pass 2 windows hard-skipped by the CRAI pre-decode collapsed-repeat sink guard (`Issue #229`).
    pub windows_sunk: usize,
    /// Number of Pass 2 windows decoded and refined across Wave A, Wave B, and OEA rescue.
    pub windows_refined: usize,
}

/// Complete output of Pass 2 breakpoint refinement and `SvMode::Full` EOF `*` OEA rescue.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Pass2Output {
    /// Refined atomic VCFv4.2/v4.3 `BND` pairs in canonical `(tid1, pos1, tid2, pos2, orient)` order.
    pub bnd_pairs: Vec<Pass2BndPair>,
    /// Rescued `SvMode::Full` `<INS>` / explicit insertion events in canonical `(tid, pos)` order.
    pub rescued_ins: Vec<Pass2RescuedIns>,
    /// Number of Pass 2 windows hard-skipped by the CRAI pre-decode sink guard (`Issue #229`).
    pub windows_sunk: usize,
    /// Number of Pass 2 windows decoded and refined.
    pub windows_refined: usize,
}

impl Pass2Output {
    /// Extracts scalar [`Pass2Summary`] counters from `self`.
    #[inline]
    #[must_use]
    pub fn summary(&self) -> Pass2Summary {
        Pass2Summary {
            bnd_pairs: self.bnd_pairs.len(),
            rescued_ins: self.rescued_ins.len(),
            windows_sunk: self.windows_sunk,
            windows_refined: self.windows_refined,
        }
    }
}

const SAM_FLAG_PAIRED: u16 = 0x0001;
const SAM_FLAG_PROPER_PAIR: u16 = 0x0002;
const SAM_FLAG_UNMAPPED: u16 = 0x0004;
const SAM_FLAG_MATE_UNMAPPED: u16 = 0x0008;
const SAM_FLAG_REVERSE: u16 = 0x0010;
const SAM_FLAG_MATE_REVERSE: u16 = 0x0020;
const SAM_FLAG_SECONDARY: u16 = 0x0100;
const SAM_FLAG_QCFAIL: u16 = 0x0200;
const SAM_FLAG_DUP: u16 = 0x0400;
const SAM_FLAG_SUPPLEMENTARY: u16 = 0x0800;
const REJECT_RECORD_MASK: u16 = SAM_FLAG_SECONDARY | SAM_FLAG_QCFAIL | SAM_FLAG_DUP;

const DEFAULT_MISSING_PHRED: f64 = 30.0;
const MIN_CLIP_VOTE_MAPQ: u8 = 10;
const MIN_UNCONFIRMED_SOFT_CLIP_BP: u32 = 6;
const MAX_CLIP_SEARCH_RADIUS_BP: u32 = 200;
const MAX_MICROHOM_SHIFT_BP: i32 = 24;
const MAX_JUNCTION_INS_BP: usize = 64;
const MIN_TAIL_ALIGN_BP: usize = 8;
const SHORT_TAIL_EXACT_BP: usize = 12;
const MAX_SA_SEGMENTS: usize = 8;
const MAX_SA_QUERY_OVERLAP_BP: i64 = 64;
const MAX_SA_QUERY_INSERT_GAP_BP: i64 = 512;
const BND_HAP_FLANK_BP: usize = 300;
const OEA_ASM_REF_FLANK_BP: u32 = 384;
const MAX_OEA_WINDOW_SPAN_BP: u32 = 2_400;
const FALLBACK_SHORT_CLIP_K: usize = 21;
const SYMBOLIC_LARGE_INS_SVLEN: i32 = (MAX_CONTIG_LEN as i32) + 1;

const PAIRED_DEFAULT_MIN_DEPTH: u32 = 5;
const PAIRED_DEFAULT_MIN_VD: u32 = 3;
const SINGLE_DEFAULT_MIN_DEPTH: u32 = 3;
const SINGLE_DEFAULT_MIN_VD: u32 = 2;
const DEFAULT_QMEAN_THRESHOLD: f64 = 22.5;
const SINGLE_DEFAULT_MAPQ_THRESHOLD: f64 = 10.0;
const PAIRED_DEFAULT_MAPQ_THRESHOLD: f64 = 0.0;

const PASS2_ALIGN_CONFIG: SvAlignConfig = SvAlignConfig {
    band_width: MIN_BAND_WIDTH,
    ..DEFAULT_SV_ALIGN_CONFIG
};

#[inline]
const fn normalize_vcf_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' => b'T',
        _ => b'N',
    }
}

#[inline]
const fn sanitize_mapq(raw: Option<u8>) -> u8 {
    match raw {
        Some(mq) if mq != u8::MAX => mq,
        _ => 0,
    }
}

#[inline]
fn mean_read_phred(qual_ascii: &[u8]) -> f64 {
    if qual_ascii.is_empty() {
        return DEFAULT_MISSING_PHRED;
    }
    let sum: u64 = qual_ascii
        .iter()
        .map(|&b| u64::from(b.saturating_sub(33)))
        .sum();
    (sum as f64) / (qual_ascii.len() as f64)
}

#[inline]
fn compute_vcf_qual(vd: u32, mean_qual: f64, exact_tie: bool) -> f64 {
    if vd == 0 {
        return 0.0;
    }
    let q_rounded = round_half_even_compat(mean_qual.max(0.0), 1, exact_tie).max(0.0);
    if vd == 1 {
        return q_rounded.floor().max(0.0);
    }
    ((f64::from(vd).ln() / std::f64::consts::LN_2) * q_rounded)
        .floor()
        .max(0.0)
}

#[derive(Clone, Copy)]
struct CigarGeom {
    lead_soft: u32,
    lead_total: u32,
    trail_soft: u32,
    trail_total: u32,
    q_aln: u32,
    r_aln: u32,
}

#[inline]
fn parse_cigar_ops_geom(cigar: &[(u32, CigarKind)]) -> Option<CigarGeom> {
    let mut lead_soft = 0u32;
    let mut lead_total = 0u32;
    let mut trail_soft = 0u32;
    let mut trail_total = 0u32;
    let mut in_leading = true;
    let mut q_aln = 0u32;
    let mut r_aln = 0u32;

    for &(len, kind) in cigar {
        match kind {
            CigarKind::SoftClip => {
                if in_leading {
                    lead_soft = lead_soft.saturating_add(len);
                    lead_total = lead_total.saturating_add(len);
                } else {
                    trail_soft = trail_soft.saturating_add(len);
                    trail_total = trail_total.saturating_add(len);
                }
            }
            CigarKind::HardClip => {
                if in_leading {
                    lead_total = lead_total.saturating_add(len);
                } else {
                    trail_total = trail_total.saturating_add(len);
                }
            }
            CigarKind::Pad => {}
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                in_leading = false;
                trail_soft = 0;
                trail_total = 0;
                q_aln = q_aln.saturating_add(len);
                r_aln = r_aln.saturating_add(len);
            }
            CigarKind::Insertion => {
                in_leading = false;
                trail_soft = 0;
                trail_total = 0;
                q_aln = q_aln.saturating_add(len);
            }
            CigarKind::Deletion | CigarKind::Skip => {
                in_leading = false;
                trail_soft = 0;
                trail_total = 0;
                r_aln = r_aln.saturating_add(len);
            }
        }
    }
    if r_aln == 0 || q_aln == 0 {
        return None;
    }
    Some(CigarGeom {
        lead_soft,
        lead_total,
        trail_soft,
        trail_total,
        q_aln,
        r_aln,
    })
}

#[inline]
fn parse_cigar_str_geom(cigar_str: &str) -> Option<CigarGeom> {
    if cigar_str.is_empty() || cigar_str == "*" {
        return None;
    }
    let bytes = cigar_str.as_bytes();
    let mut idx = 0usize;
    let mut lead_soft = 0u32;
    let mut lead_total = 0u32;
    let mut trail_soft = 0u32;
    let mut trail_total = 0u32;
    let mut in_leading = true;
    let mut q_aln = 0u32;
    let mut r_aln = 0u32;

    while idx < bytes.len() {
        let mut len = 0u32;
        let mut digits = 0usize;
        while let Some(&b) = bytes.get(idx) {
            if b.is_ascii_digit() {
                len = len.checked_mul(10)?.checked_add(u32::from(b - b'0'))?;
                idx += 1;
                digits += 1;
            } else {
                break;
            }
        }
        if digits == 0 {
            return None;
        }
        let &op = bytes.get(idx)?;
        idx += 1;
        match op {
            b'S' => {
                if in_leading {
                    lead_soft = lead_soft.saturating_add(len);
                    lead_total = lead_total.saturating_add(len);
                } else {
                    trail_soft = trail_soft.saturating_add(len);
                    trail_total = trail_total.saturating_add(len);
                }
            }
            b'H' => {
                if in_leading {
                    lead_total = lead_total.saturating_add(len);
                } else {
                    trail_total = trail_total.saturating_add(len);
                }
            }
            b'P' => {}
            b'M' | b'=' | b'X' => {
                in_leading = false;
                trail_soft = 0;
                trail_total = 0;
                q_aln = q_aln.saturating_add(len);
                r_aln = r_aln.saturating_add(len);
            }
            b'I' => {
                in_leading = false;
                trail_soft = 0;
                trail_total = 0;
                q_aln = q_aln.saturating_add(len);
            }
            b'D' | b'N' => {
                in_leading = false;
                trail_soft = 0;
                trail_total = 0;
                r_aln = r_aln.saturating_add(len);
            }
            _ => return None,
        }
    }
    if r_aln == 0 || q_aln == 0 {
        return None;
    }
    Some(CigarGeom {
        lead_soft,
        lead_total,
        trail_soft,
        trail_total,
        q_aln,
        r_aln,
    })
}

#[derive(Clone, Copy)]
struct SaSeg {
    tid: u32,
    r_start: u32,
    r_end: u32,
    q_start: u32,
    q_end: u32,
    lead_clip: u32,
    trail_clip: u32,
    is_rev: bool,
    mapq: u8,
    is_self: bool,
}

impl SaSeg {
    #[inline]
    const fn exit_3prime(self) -> (Pos1, bool, u32) {
        if self.is_rev {
            (Pos1(self.r_start), false, self.lead_clip)
        } else {
            (Pos1(self.r_end), true, self.trail_clip)
        }
    }

    #[inline]
    const fn entry_5prime(self) -> (Pos1, bool, u32) {
        if self.is_rev {
            (Pos1(self.r_end), true, self.trail_clip)
        } else {
            (Pos1(self.r_start), false, self.lead_clip)
        }
    }
}

#[derive(Clone, Copy)]
struct MatchedSaTransition {
    bp1: Pos1,
    bp2: Pos1,
    mq1: u8,
    mq2: u8,
}

fn match_record_sa_to_cluster(
    rec: &SamRecord,
    self_tid: u32,
    aln_start: Pos1,
    aln_end_u32: u32,
    geom: CigarGeom,
    cand: &BndClusterCandidate,
    chrom1: &str,
    chrom2: &str,
    radius: u32,
) -> Option<MatchedSaTransition> {
    let sa_str = rec.sa.as_deref().filter(|s| !s.is_empty())?;
    let rec_is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
    let rec_mapq = sanitize_mapq(rec.mapping_quality);
    let self_q_start = if rec_is_rev {
        geom.trail_total
    } else {
        geom.lead_total
    };
    let self_q_end = self_q_start.saturating_add(geom.q_aln);
    let self_seg = SaSeg {
        tid: self_tid,
        r_start: aln_start.0,
        r_end: aln_end_u32,
        q_start: self_q_start,
        q_end: self_q_end,
        lead_clip: geom.lead_total,
        trail_clip: geom.trail_total,
        is_rev: rec_is_rev,
        mapq: rec_mapq,
        is_self: true,
    };

    let mut seg_buf = [self_seg; MAX_SA_SEGMENTS];
    let mut seg_len = 1usize;

    for raw_entry in sa_str.split(';') {
        if raw_entry.is_empty() {
            continue;
        }
        if seg_len >= MAX_SA_SEGMENTS {
            break;
        }
        let mut fields = raw_entry.splitn(6, ',');
        let (Some(sa_chr), Some(pos_s), Some(strand_s), Some(cig_s), Some(mq_s), Some(_)) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        ) else {
            continue;
        };
        let sa_tid = if sa_chr == chrom1 {
            cand.tid1
        } else if sa_chr == chrom2 {
            cand.tid2
        } else {
            continue;
        };
        let sa_is_rev = match strand_s {
            "+" => false,
            "-" => true,
            _ => continue,
        };
        let Ok(sa_pos_u32) = pos_s.parse::<u32>() else {
            continue;
        };
        if sa_pos_u32 == 0 || u64::from(sa_pos_u32) > i32::MAX as u64 {
            continue;
        }
        let sa_mq = mq_s
            .parse::<u8>()
            .ok()
            .map_or(0, |m| if m == u8::MAX { 0 } else { m });
        let Some(sa_geom) = parse_cigar_str_geom(cig_s) else {
            continue;
        };
        let sa_end_u32 = sa_pos_u32
            .saturating_add(sa_geom.r_aln.saturating_sub(1))
            .min(i32::MAX as u32);
        let sa_q_start = if sa_is_rev {
            sa_geom.trail_total
        } else {
            sa_geom.lead_total
        };
        let sa_q_end = sa_q_start.saturating_add(sa_geom.q_aln);
        if let Some(slot) = seg_buf.get_mut(seg_len) {
            *slot = SaSeg {
                tid: sa_tid,
                r_start: sa_pos_u32,
                r_end: sa_end_u32,
                q_start: sa_q_start,
                q_end: sa_q_end,
                lead_clip: sa_geom.lead_total,
                trail_clip: sa_geom.trail_total,
                is_rev: sa_is_rev,
                mapq: sa_mq,
                is_self: false,
            };
            seg_len += 1;
        }
    }

    if seg_len < 2 {
        return None;
    }
    let active_segs = seg_buf.get_mut(..seg_len)?;
    active_segs
        .sort_unstable_by_key(|s| (s.q_start, s.q_end, s.tid, s.r_start, s.r_end, !s.is_self));

    for pair in active_segs.windows(2) {
        let (Some(&prev), Some(&next)) = (pair.first(), pair.get(1)) else {
            continue;
        };
        if prev.tid == next.tid
            && prev.q_start == next.q_start
            && prev.q_end == next.q_end
            && prev.r_start == next.r_start
            && prev.r_end == next.r_end
            && prev.is_rev == next.is_rev
        {
            continue;
        }
        if !prev.is_self && !next.is_self {
            continue;
        }
        let dq = i64::from(next.q_start) - i64::from(prev.q_end);
        if !(-MAX_SA_QUERY_OVERLAP_BP..=MAX_SA_QUERY_INSERT_GAP_BP).contains(&dq) {
            continue;
        }
        let (bp_prev, clip_prev_is_right, clip_prev_len) = prev.exit_3prime();
        let (bp_next, clip_next_is_right, clip_next_len) = next.entry_5prime();
        if clip_prev_len < MIN_SA_CLIP_BP || clip_next_len < MIN_SA_CLIP_BP {
            continue;
        }
        if prev.tid == next.tid && bp_prev.0.abs_diff(bp_next.0) < MIN_INTRA_SA_SPAN_BP {
            continue;
        }
        let Some(raw_orient) = BndOrientation::from_sa_clips(
            clip_prev_is_right,
            clip_next_is_right,
            prev.is_rev == next.is_rev,
        ) else {
            continue;
        };
        let (t1, p1, t2, p2, orient) =
            BndOrientation::canonical_pair_key(prev.tid, bp_prev, next.tid, bp_next, raw_orient);
        if t1 == cand.tid1
            && t2 == cand.tid2
            && orient == cand.orient
            && p1.0.abs_diff(cand.bp1_est.0) <= radius
            && p2.0.abs_diff(cand.bp2_est.0) <= radius
        {
            let swapped = t1 != prev.tid || (t1 == t2 && bp_prev != p1 && bp_next == p1);
            let (mq1, mq2) = if swapped {
                (next.mapq, prev.mapq)
            } else {
                (prev.mapq, next.mapq)
            };
            return Some(MatchedSaTransition {
                bp1: p1,
                bp2: p2,
                mq1,
                mq2,
            });
        }
    }
    None
}

fn match_record_dp_to_cluster(
    rec: &SamRecord,
    self_tid: u32,
    aln_start: Pos1,
    aln_end_u32: u32,
    cand: &BndClusterCandidate,
    chrom1: &str,
    chrom2: &str,
    radius: u32,
) -> bool {
    if (rec.flags & SAM_FLAG_SUPPLEMENTARY) != 0
        || (rec.flags & SAM_FLAG_PAIRED) == 0
        || (rec.flags & SAM_FLAG_MATE_UNMAPPED) != 0
    {
        return false;
    }
    let Some(mate_start) = rec
        .mate_alignment_start
        .filter(|p| p.0 >= 1 && u64::from(p.0) <= i32::MAX as u64)
    else {
        return false;
    };
    let mate_tid = if mate_reference_is_equal(rec) {
        self_tid
    } else {
        match rec.mate_reference_name.as_deref() {
            Some(mchr) if mchr == chrom1 => cand.tid1,
            Some(mchr) if mchr == chrom2 => cand.tid2,
            _ => return false,
        }
    };

    let rec_is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
    let mate_is_rev = (rec.flags & SAM_FLAG_MATE_REVERSE) != 0;
    if self_tid == mate_tid {
        let same_strand = rec_is_rev == mate_is_rev;
        let is_proper = (rec.flags & SAM_FLAG_PROPER_PAIR) != 0;
        let is_rf = !same_strand
            && ((rec_is_rev && !mate_is_rev && aln_start <= mate_start)
                || (!rec_is_rev && mate_is_rev && aln_start > mate_start));
        let abs_tlen = rec.template_length.unsigned_abs();
        let coord_span = aln_start.0.abs_diff(mate_start.0);
        let eff_span = abs_tlen.max(coord_span);
        let discordant_intra = same_strand
            || (!is_proper && is_rf)
            || (!is_proper && eff_span >= MIN_DISCORDANT_INTRA_TLEN_BP)
            || eff_span > MAX_MAX_NORMAL_TLEN_BP;
        if !discordant_intra {
            return false;
        }
    }

    let bp_self = if rec_is_rev {
        aln_start
    } else {
        Pos1(aln_end_u32)
    };
    let bp_mate = if mate_is_rev {
        mate_start
    } else {
        let mate_end = rec
            .mc
            .as_deref()
            .and_then(parse_cigar_str_geom)
            .map_or(mate_start.0, |g| {
                mate_start
                    .0
                    .saturating_add(g.r_aln.saturating_sub(1))
                    .min(i32::MAX as u32)
            });
        Pos1(mate_end)
    };
    let raw_orient = BndOrientation::from_dp_strands(rec_is_rev, mate_is_rev);
    let (t1, p1, t2, p2, orient) =
        BndOrientation::canonical_pair_key(self_tid, bp_self, mate_tid, bp_mate, raw_orient);
    t1 == cand.tid1
        && t2 == cand.tid2
        && orient == cand.orient
        && p1.0.abs_diff(cand.bp1_est.0) <= radius
        && p2.0.abs_diff(cand.bp2_est.0) <= radius
}

/// Checks whether ANY `:`-separated CRAM in `bam_spec` exceeds the CRAI collapsed-repeat hard-skip
/// threshold (`SinkGuardConfig::crai_sv_rescan_hard_skip_slices_1kb` = `64`) on `[win_start, win_end]`.
fn window_trips_crai_sink(
    bam_spec: &str,
    chr: &str,
    win_start: Pos1,
    win_end: Pos1,
    sink_cfg: &SinkGuardConfig,
    config: &Config,
) -> bool {
    if bam_spec.is_empty() || chr.is_empty() || win_end < win_start {
        return false;
    }
    let span_bp = win_end.0.saturating_sub(win_start.0).saturating_add(1);
    let base_window_bp = PASS2_WINDOW_FLANK_BP.saturating_mul(2).saturating_add(1);
    for raw_sub in split_colon_bam_paths(bam_spec) {
        let Some((ov_slices, _ov_bytes)) =
            cram_slice_density_in_window(Path::new(raw_sub), chr, win_start, win_end, config)
        else {
            continue;
        };
        let norm_slices = if span_bp <= base_window_bp {
            u32::try_from(ov_slices).unwrap_or(u32::MAX)
        } else {
            let scaled = (ov_slices as u128)
                .saturating_mul(u128::from(base_window_bp))
                .div_ceil(u128::from(span_bp));
            u32::try_from(scaled).unwrap_or(u32::MAX)
        };
        if should_hard_skip_sv_rescan(sink_cfg, norm_slices) {
            return true;
        }
    }
    false
}

/// Ensures `reference` holds ONLY `chr` (evicting any prior contig so at most one contig is
/// pinned in memory at once) and returns `(subseq_uppercase, actual_start_pos1)` for `[req_lo, req_hi]`.
fn load_pinned_reference_window(
    reference: &mut Reference,
    chr: &str,
    chr_len: u32,
    req_lo: u32,
    req_hi: u32,
    config: &Config,
) -> Result<Option<(Vec<u8>, Pos1)>, VardictError> {
    if chr.is_empty() || req_lo == 0 || req_hi < req_lo {
        return Ok(None);
    }
    if reference.loaded_regions.iter().any(|lr| lr.chr != chr) {
        *reference = Reference::new();
    }
    let clamped_hi = if chr_len > 0 {
        req_hi.min(chr_len)
    } else {
        req_hi
    };
    if clamped_hi < req_lo {
        return Ok(None);
    }

    if !config.reference.is_empty() {
        let _ =
            ensure_overhang_reference_loaded(chr, req_lo, clamped_hi, chr_len, config, reference)?;
    }

    if reference.loaded_regions.len() == 1 {
        if let Some((seq, seq_start)) = reference.primary_region_slice(chr) {
            if !seq.is_empty() {
                let seq_len_u32 = u32::try_from(seq.len()).unwrap_or(u32::MAX);
                let seq_end = seq_start.saturating_add(seq_len_u32.saturating_sub(1));
                if req_lo >= seq_start && clamped_hi <= seq_end {
                    let s_off = usize::try_from(req_lo - seq_start).unwrap_or(0);
                    let e_off = usize::try_from(clamped_hi - seq_start)
                        .ok()
                        .and_then(|d| d.checked_add(1))
                        .unwrap_or(0);
                    if let Some(sub) = seq.get(s_off..e_off) {
                        return Ok(Some((
                            sub.iter().map(u8::to_ascii_uppercase).collect(),
                            Pos1(req_lo),
                        )));
                    }
                }
            }
        }
    }

    let cap = usize::try_from(clamped_hi - req_lo)
        .unwrap_or(0)
        .saturating_add(1);
    let mut best_seq: Vec<u8> = Vec::new();
    let mut best_start = Pos1(req_lo);
    let mut cur_seq: Vec<u8> = Vec::with_capacity(cap.min(4_096));
    let mut cur_start = req_lo;

    for pos in req_lo..=clamped_hi {
        if let Some(base) = reference.get_base(chr, pos) {
            if cur_seq.is_empty() {
                cur_start = pos;
            }
            cur_seq.push(base.to_ascii_uppercase());
        } else if !cur_seq.is_empty() {
            if cur_seq.len() > best_seq.len() {
                best_seq = std::mem::take(&mut cur_seq);
                best_start = Pos1(cur_start);
            } else {
                cur_seq.clear();
            }
        }
    }
    if cur_seq.len() > best_seq.len() {
        best_seq = cur_seq;
        best_start = Pos1(cur_start);
    }

    if !best_seq.is_empty() {
        return Ok(Some((best_seq, best_start)));
    }

    if !config.reference.is_empty() {
        let mut fetched = fetch_subsequence(
            Path::new(&config.reference),
            chr,
            Pos1(req_lo),
            Pos1(clamped_hi),
        )?;
        for b in &mut fetched {
            b.make_ascii_uppercase();
        }
        if !fetched.is_empty() {
            return Ok(Some((fetched, Pos1(req_lo))));
        }
    }

    Ok(None)
}

#[inline]
fn ref_base_in_slice(ref_seq: &[u8], ref_start: Pos1, pos: Pos1) -> u8 {
    pos.0
        .checked_sub(ref_start.0)
        .and_then(|off| usize::try_from(off).ok())
        .and_then(|idx| ref_seq.get(idx).copied())
        .map_or(b'N', normalize_vcf_base)
}

/// Fetches up to [`MAX_PASS2_WINDOW_READS`] (`256`) valid alignment records across all `:`-separated
/// sub-BAMs/CRAMs in `bam_spec` overlapping `[win_start, win_end]`.
fn fetch_window_records_bounded(
    bam_spec: &str,
    chr: &str,
    win_start: Pos1,
    win_end: Pos1,
    include_placed_oea: bool,
    config: &Config,
) -> Result<Vec<SamRecord>, VardictError> {
    if bam_spec.is_empty() || chr.is_empty() || win_end < win_start {
        return Ok(Vec::new());
    }
    let mut records = Vec::new();
    let start0 = win_start.to_zero_based();
    let end0 = Pos0(win_end.0);

    let prefilter = BamPreFilter::from_config(config).with_allow_placed_oea(include_placed_oea);

    for raw_sub in split_colon_bam_paths(bam_spec) {
        if records.len() >= MAX_PASS2_WINDOW_READS {
            break;
        }
        let mut feed = query_region_iter_with_prefilter(
            Path::new(raw_sub),
            chr,
            start0,
            end0,
            config,
            prefilter,
        )?;
        while records.len() < MAX_PASS2_WINDOW_READS {
            let Some(item) = feed.next() else {
                break;
            };
            let rec = item?;
            if (rec.flags & REJECT_RECORD_MASK) != 0 {
                continue;
            }
            if (rec.flags & SAM_FLAG_UNMAPPED) != 0 {
                if !include_placed_oea || !is_placed_oea_flags(rec.flags) {
                    continue;
                }
            }
            if rec.sequence.is_empty() || rec.sequence.as_slice() == b"*" {
                continue;
            }
            if !rec.quality_scores.is_empty() && rec.quality_scores.len() != rec.sequence.len() {
                continue;
            }
            let Some(aln_start) = rec.alignment_start else {
                continue;
            };
            if aln_start.0 == 0 || u64::from(aln_start.0) > i32::MAX as u64 {
                continue;
            }
            records.push(rec);
        }
    }
    Ok(records)
}

#[derive(Clone, Debug)]
struct RetainedJunctionRead {
    qname_hash: u64,
    seq: Box<[u8]>,
    qual_ascii: Box<[u8]>,
    is_tumor: bool,
    is_rev: bool,
    is_supplementary: bool,
    mapq: u8,
    aln_start: Pos1,
    aln_end: Pos1,
    clip_on_expected_side: u32,
    sa_matched: bool,
}

impl RetainedJunctionRead {
    #[inline]
    fn approx_bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            .saturating_add(self.seq.len())
            .saturating_add(self.qual_ascii.len())
    }
}

#[derive(Clone, Copy, Debug)]
struct SideFragObs {
    has_sr: bool,
    has_dp: bool,
    is_rev: bool,
    mapq: u8,
    mate_is_rev: Option<bool>,
    mate_mapq: Option<u8>,
    mean_qual: f64,
}

#[derive(Clone, Debug)]
struct SideWindowEvidence {
    refined_pos: Pos1,
    ref_seq: Vec<u8>,
    ref_start: Pos1,
    consensus_tail: Vec<u8>,
    tumor_frags: BTreeMap<u64, SideFragObs>,
    normal_frags: BTreeMap<u64, SideFragObs>,
    raw_tumor_dp_at_pos: u32,
    raw_tumor_ref_fwd: u32,
    raw_tumor_ref_rev: u32,
    tumor_local_mean_qual: f64,
    tumor_local_mean_mapq: f64,
    raw_normal_dp_at_pos: u32,
    raw_normal_ref_fwd: u32,
    raw_normal_ref_rev: u32,
    normal_local_mean_qual: f64,
    normal_local_mean_mapq: f64,
    retained_reads: Vec<RetainedJunctionRead>,
}

#[inline]
fn clip_search_radius(cand: &BndClusterCandidate) -> u32 {
    if cand.tid1 == cand.tid2 && cand.bp1_est != cand.bp2_est {
        let half_span = cand.bp1_est.0.abs_diff(cand.bp2_est.0) / 2;
        half_span
            .saturating_sub(1)
            .clamp(16, MAX_CLIP_SEARCH_RADIUS_BP)
    } else {
        MAX_CLIP_SEARCH_RADIUS_BP
    }
}

/// Builds a quality-weighted consensus soft-clipped tail (`+` reference `5' -> 3'` orientation)
/// across Tumor reads soft-clipped on `clip_is_right` within `±2 bp` of `refined_pos`.
fn build_consensus_soft_clip_tail(
    records: &[SamRecord],
    geoms: &[Option<(Pos1, Pos1, CigarGeom, bool)>],
    refined_pos: Pos1,
    clip_is_right: bool,
) -> Vec<u8> {
    const MAX_TAIL_BP: usize = 256;
    // Per offset `d` moving outward from `refined_pos`: `(counts[4], qual_sums[4], sa_votes[4])`.
    let mut tallies = Vec::<([u32; 4], [u32; 4], [u32; 4])>::new();

    for (rec, meta_opt) in records.iter().zip(geoms.iter()) {
        let Some(&(aln_start, aln_end, geom, sa_matched)) = meta_opt.as_ref() else {
            continue;
        };
        if sanitize_mapq(rec.mapping_quality) < MIN_CLIP_VOTE_MAPQ && !sa_matched {
            continue;
        }
        let (clip_pos, soft_len) = if clip_is_right {
            (aln_end, geom.trail_soft)
        } else {
            (aln_start, geom.lead_soft)
        };
        if soft_len < MIN_SA_CLIP_BP || clip_pos.0.abs_diff(refined_pos.0) > 1 {
            continue;
        }
        let Ok(soft_usize) = usize::try_from(soft_len) else {
            continue;
        };
        if soft_usize == 0 || soft_usize > rec.sequence.len() {
            continue;
        }
        let tail_slice = if clip_is_right {
            let start = rec.sequence.len().saturating_sub(soft_usize);
            rec.sequence.get(start..)
        } else {
            rec.sequence.get(..soft_usize)
        };
        let Some(tail) = tail_slice else {
            continue;
        };
        let qual_slice = if rec.quality_scores.len() == rec.sequence.len() {
            if clip_is_right {
                let start = rec.quality_scores.len().saturating_sub(soft_usize);
                rec.quality_scores.get(start..)
            } else {
                rec.quality_scores.get(..soft_usize)
            }
        } else {
            None
        };

        let steps = tail.len().min(MAX_TAIL_BP);
        if tallies.len() < steps {
            tallies.resize(steps, ([0; 4], [0; 4], [0; 4]));
        }
        for d in 0..steps {
            let idx_in_tail = if clip_is_right {
                d
            } else {
                tail.len().saturating_sub(1).saturating_sub(d)
            };
            let Some(&raw_b) = tail.get(idx_in_tail) else {
                continue;
            };
            let code = base_2bit(raw_b.to_ascii_uppercase());
            if code >= 4 {
                continue;
            }
            let q = qual_slice
                .and_then(|qs| qs.get(idx_in_tail).copied())
                .map_or(30u32, |qb| u32::from(qb.saturating_sub(33)));
            if q < 10 {
                continue;
            }
            let b_idx = usize::from(code);
            if let Some((cnts, qsums, sas)) = tallies.get_mut(d) {
                if let (Some(c), Some(qs), Some(sv)) = (
                    cnts.get_mut(b_idx),
                    qsums.get_mut(b_idx),
                    sas.get_mut(b_idx),
                ) {
                    *c = c.saturating_add(1);
                    *qs = qs.saturating_add(q);
                    if sa_matched {
                        *sv = sv.saturating_add(1);
                    }
                }
            }
        }
    }

    let mut out = Vec::with_capacity(tallies.len());
    for (cnts, qsums, sas) in tallies {
        let mut best: Option<(u32, u32, u32, usize)> = None;
        for b_idx in 0..4usize {
            let c = cnts.get(b_idx).copied().unwrap_or(0);
            if c == 0 {
                continue;
            }
            let sv = sas.get(b_idx).copied().unwrap_or(0);
            let qs = qsums.get(b_idx).copied().unwrap_or(0);
            let key = (sv, c, qs);
            let replace = match best {
                None => true,
                Some((b_sv, b_c, b_qs, _)) => key > (b_sv, b_c, b_qs),
            };
            if replace {
                best = Some((sv, c, qs, b_idx));
            }
        }
        let Some((_, _, _, winner)) = best else {
            break;
        };
        let base = match winner {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            _ => b'T',
        };
        out.push(base);
    }

    if !clip_is_right {
        out.reverse();
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn analyze_side_window(
    is_side1: bool,
    cand: &BndClusterCandidate,
    chrom1: &str,
    chrom2: &str,
    ref_seq: Vec<u8>,
    ref_start: Pos1,
    tumor_records: &[SamRecord],
    normal_records: &[SamRecord],
    cluster_radius: u32,
    retained_byte_budget: &mut usize,
) -> SideWindowEvidence {
    let self_tid = if is_side1 { cand.tid1 } else { cand.tid2 };
    let bp_est = if is_side1 { cand.bp1_est } else { cand.bp2_est };
    let clip_is_right = if is_side1 {
        cand.orient.bp1_clip_is_right()
    } else {
        cand.orient.bp2_clip_is_right()
    };
    let search_rad = clip_search_radius(cand);

    let mut sa_pos_votes: BTreeMap<u32, u32> = BTreeMap::new();
    let mut soft_pos_votes: BTreeMap<u32, u32> = BTreeMap::new();
    let mut tumor_geoms: Vec<Option<(Pos1, Pos1, CigarGeom, bool)>> =
        Vec::with_capacity(tumor_records.len());
    let mut tumor_frags: BTreeMap<u64, SideFragObs> = BTreeMap::new();

    for rec in tumor_records {
        let Some(aln_start) = rec.alignment_start else {
            tumor_geoms.push(None);
            continue;
        };
        let Some(geom) = parse_cigar_ops_geom(&rec.cigar) else {
            tumor_geoms.push(None);
            continue;
        };
        let aln_end_u32 = aln_start
            .0
            .saturating_add(geom.r_aln.saturating_sub(1))
            .min(i32::MAX as u32);
        let aln_end = Pos1(aln_end_u32);
        let mq = sanitize_mapq(rec.mapping_quality);
        let rec_is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
        let rec_q = mean_read_phred(&rec.quality_scores);

        let sa_hit = match_record_sa_to_cluster(
            rec,
            self_tid,
            aln_start,
            aln_end_u32,
            geom,
            cand,
            chrom1,
            chrom2,
            cluster_radius,
        );
        let dp_hit = match_record_dp_to_cluster(
            rec,
            self_tid,
            aln_start,
            aln_end_u32,
            cand,
            chrom1,
            chrom2,
            cluster_radius,
        );

        if let Some(sa) = sa_hit {
            let sa_pos = if is_side1 { sa.bp1.0 } else { sa.bp2.0 };
            if sa_pos.abs_diff(bp_est.0) <= search_rad {
                let e = sa_pos_votes.entry(sa_pos).or_insert(0);
                *e = e.saturating_add(1);
            }
        } else if mq >= MIN_CLIP_VOTE_MAPQ {
            let (clip_pos, soft_len) = if clip_is_right {
                (aln_end_u32, geom.trail_soft)
            } else {
                (aln_start.0, geom.lead_soft)
            };
            if soft_len >= MIN_UNCONFIRMED_SOFT_CLIP_BP && clip_pos.abs_diff(bp_est.0) <= search_rad
            {
                let e = soft_pos_votes.entry(clip_pos).or_insert(0);
                *e = e.saturating_add(1);
            }
        }

        if (sa_hit.is_some() || dp_hit) && !rec.name.is_empty() {
            let qh = qname_hash(&rec.name);
            let mate_mq = sa_hit
                .map(|s| if is_side1 { s.mq2 } else { s.mq1 })
                .or_else(|| rec.mq.filter(|&m| m != u8::MAX));
            let mate_rev = ((rec.flags & SAM_FLAG_PAIRED) != 0
                && (rec.flags & SAM_FLAG_MATE_UNMAPPED) == 0)
                .then_some((rec.flags & SAM_FLAG_MATE_REVERSE) != 0);
            tumor_frags
                .entry(qh)
                .and_modify(|obs| {
                    obs.has_sr |= sa_hit.is_some();
                    obs.has_dp |= dp_hit;
                    obs.mapq = obs.mapq.max(mq);
                    if obs.mean_qual < rec_q {
                        obs.mean_qual = rec_q;
                    }
                    if let Some(mmq) = mate_mq {
                        obs.mate_mapq = Some(obs.mate_mapq.map_or(mmq, |cur| cur.max(mmq)));
                    }
                    if obs.mate_is_rev.is_none() {
                        obs.mate_is_rev = mate_rev;
                    }
                })
                .or_insert(SideFragObs {
                    has_sr: sa_hit.is_some(),
                    has_dp: dp_hit,
                    is_rev: rec_is_rev,
                    mapq: mq,
                    mate_is_rev: mate_rev,
                    mate_mapq: mate_mq,
                    mean_qual: rec_q,
                });
        }

        tumor_geoms.push(Some((aln_start, aln_end, geom, sa_hit.is_some())));
    }

    let pick_mode = |hist: &BTreeMap<u32, u32>, min_votes: u32| -> Option<Pos1> {
        let mut best: Option<(u32, u32)> = None;
        for (&pos, &cnt) in hist {
            if cnt < min_votes {
                continue;
            }
            let replace = match best {
                None => true,
                Some((_, b_cnt)) if cnt > b_cnt => true,
                Some((b_pos, b_cnt)) if cnt == b_cnt => {
                    let d_new = pos.abs_diff(bp_est.0);
                    let d_old = b_pos.abs_diff(bp_est.0);
                    if d_new != d_old {
                        d_new < d_old
                    } else if clip_is_right {
                        pos > b_pos
                    } else {
                        pos < b_pos
                    }
                }
                _ => false,
            };
            if replace {
                best = Some((pos, cnt));
            }
        }
        best.map(|(p, _)| Pos1(p.max(1)))
    };

    let refined_pos = pick_mode(&sa_pos_votes, 1)
        .or_else(|| pick_mode(&soft_pos_votes, 2))
        .unwrap_or(bp_est);

    let consensus_tail =
        build_consensus_soft_clip_tail(tumor_records, &tumor_geoms, refined_pos, clip_is_right);

    // Measure local Tumor depth, wildtype ref strand counts, local QUAL/MAPQ, and retain junction-spanning reads.
    let mut raw_tumor_dp_at_pos = 0u32;
    let mut raw_tumor_ref_fwd = 0u32;
    let mut raw_tumor_ref_rev = 0u32;
    let mut t_q_sum = 0.0f64;
    let mut t_mq_sum = 0u64;
    let mut t_local_cnt = 0u32;
    let mut seen_tumor_pileup_qnames: BTreeSet<u64> = BTreeSet::new();
    let mut retained_reads: Vec<RetainedJunctionRead> = Vec::new();

    for (rec, meta_opt) in tumor_records.iter().zip(tumor_geoms.iter()) {
        let Some(&(aln_start, aln_end, geom, sa_matched)) = meta_opt.as_ref() else {
            continue;
        };
        let is_supp = (rec.flags & SAM_FLAG_SUPPLEMENTARY) != 0;
        let rec_is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
        let mq = sanitize_mapq(rec.mapping_quality);
        let qh = qname_hash(&rec.name);

        let spans_pos = aln_start.0 <= refined_pos.0 && refined_pos.0 <= aln_end.0;
        if !is_supp && spans_pos && seen_tumor_pileup_qnames.insert(qh) {
            raw_tumor_dp_at_pos = raw_tumor_dp_at_pos.saturating_add(1);
            t_q_sum += mean_read_phred(&rec.quality_scores);
            t_mq_sum = t_mq_sum.saturating_add(u64::from(mq));
            t_local_cnt = t_local_cnt.saturating_add(1);

            let is_known_alt = tumor_frags.contains_key(&qh);
            let clips_at_bp = (clip_is_right
                && geom.trail_total >= MIN_SA_CLIP_BP
                && aln_end.0.abs_diff(refined_pos.0) <= 2)
                || (!clip_is_right
                    && geom.lead_total >= MIN_SA_CLIP_BP
                    && aln_start.0.abs_diff(refined_pos.0) <= 2);
            if !is_known_alt && !clips_at_bp {
                if rec_is_rev {
                    raw_tumor_ref_rev = raw_tumor_ref_rev.saturating_add(1);
                } else {
                    raw_tumor_ref_fwd = raw_tumor_ref_fwd.saturating_add(1);
                }
            }
        }

        let near_junction = aln_start.0 <= refined_pos.0.saturating_add(32)
            && aln_end.0.saturating_add(32) >= refined_pos.0;
        if near_junction || sa_matched {
            let clip_len = if clip_is_right {
                geom.trail_soft
            } else {
                geom.lead_soft
            };
            let cand_read = RetainedJunctionRead {
                qname_hash: qh,
                seq: rec.sequence.as_slice().into(),
                qual_ascii: rec.quality_scores.as_slice().into(),
                is_tumor: true,
                is_rev: rec_is_rev,
                is_supplementary: is_supp,
                mapq: mq,
                aln_start,
                aln_end,
                clip_on_expected_side: clip_len,
                sa_matched,
            };
            let rb = cand_read.approx_bytes();
            if retained_byte_budget.saturating_add(rb) <= MAX_PASS2_RETAINED_READ_BYTES {
                *retained_byte_budget = retained_byte_budget.saturating_add(rb);
                retained_reads.push(cand_read);
            }
        }
    }

    // Measure Matched Normal window fragments, local depth, and retain junction-spanning Normal reads.
    let mut normal_frags: BTreeMap<u64, SideFragObs> = BTreeMap::new();
    let mut raw_normal_dp_at_pos = 0u32;
    let mut raw_normal_ref_fwd = 0u32;
    let mut raw_normal_ref_rev = 0u32;
    let mut n_q_sum = 0.0f64;
    let mut n_mq_sum = 0u64;
    let mut n_local_cnt = 0u32;
    let mut seen_normal_pileup_qnames: BTreeSet<u64> = BTreeSet::new();

    for rec in normal_records {
        let Some(aln_start) = rec.alignment_start else {
            continue;
        };
        let Some(geom) = parse_cigar_ops_geom(&rec.cigar) else {
            continue;
        };
        let aln_end_u32 = aln_start
            .0
            .saturating_add(geom.r_aln.saturating_sub(1))
            .min(i32::MAX as u32);
        let aln_end = Pos1(aln_end_u32);
        let is_supp = (rec.flags & SAM_FLAG_SUPPLEMENTARY) != 0;
        let rec_is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
        let mq = sanitize_mapq(rec.mapping_quality);
        let rec_q = mean_read_phred(&rec.quality_scores);
        let qh = qname_hash(&rec.name);

        let sa_hit = match_record_sa_to_cluster(
            rec,
            self_tid,
            aln_start,
            aln_end_u32,
            geom,
            cand,
            chrom1,
            chrom2,
            cluster_radius,
        );
        let dp_hit = match_record_dp_to_cluster(
            rec,
            self_tid,
            aln_start,
            aln_end_u32,
            cand,
            chrom1,
            chrom2,
            cluster_radius,
        );

        if (sa_hit.is_some() || dp_hit) && !rec.name.is_empty() {
            let mate_mq = sa_hit
                .map(|s| if is_side1 { s.mq2 } else { s.mq1 })
                .or_else(|| rec.mq.filter(|&m| m != u8::MAX));
            let mate_rev = ((rec.flags & SAM_FLAG_PAIRED) != 0
                && (rec.flags & SAM_FLAG_MATE_UNMAPPED) == 0)
                .then_some((rec.flags & SAM_FLAG_MATE_REVERSE) != 0);
            normal_frags
                .entry(qh)
                .and_modify(|obs| {
                    obs.has_sr |= sa_hit.is_some();
                    obs.has_dp |= dp_hit;
                    obs.mapq = obs.mapq.max(mq);
                    if obs.mean_qual < rec_q {
                        obs.mean_qual = rec_q;
                    }
                    if let Some(mmq) = mate_mq {
                        obs.mate_mapq = Some(obs.mate_mapq.map_or(mmq, |cur| cur.max(mmq)));
                    }
                    if obs.mate_is_rev.is_none() {
                        obs.mate_is_rev = mate_rev;
                    }
                })
                .or_insert(SideFragObs {
                    has_sr: sa_hit.is_some(),
                    has_dp: dp_hit,
                    is_rev: rec_is_rev,
                    mapq: mq,
                    mate_is_rev: mate_rev,
                    mate_mapq: mate_mq,
                    mean_qual: rec_q,
                });
        }

        let spans_pos = aln_start.0 <= refined_pos.0 && refined_pos.0 <= aln_end.0;
        if !is_supp && spans_pos && seen_normal_pileup_qnames.insert(qh) {
            raw_normal_dp_at_pos = raw_normal_dp_at_pos.saturating_add(1);
            n_q_sum += rec_q;
            n_mq_sum = n_mq_sum.saturating_add(u64::from(mq));
            n_local_cnt = n_local_cnt.saturating_add(1);

            let is_known_alt = normal_frags.contains_key(&qh);
            if !is_known_alt {
                if rec_is_rev {
                    raw_normal_ref_rev = raw_normal_ref_rev.saturating_add(1);
                } else {
                    raw_normal_ref_fwd = raw_normal_ref_fwd.saturating_add(1);
                }
            }
        }

        let near_junction = aln_start.0 <= refined_pos.0.saturating_add(32)
            && aln_end.0.saturating_add(32) >= refined_pos.0;
        if near_junction || sa_hit.is_some() {
            let clip_len = if clip_is_right {
                geom.trail_soft
            } else {
                geom.lead_soft
            };
            let cand_read = RetainedJunctionRead {
                qname_hash: qh,
                seq: rec.sequence.as_slice().into(),
                qual_ascii: rec.quality_scores.as_slice().into(),
                is_tumor: false,
                is_rev: rec_is_rev,
                is_supplementary: is_supp,
                mapq: mq,
                aln_start,
                aln_end,
                clip_on_expected_side: clip_len,
                sa_matched: sa_hit.is_some(),
            };
            let rb = cand_read.approx_bytes();
            if retained_byte_budget.saturating_add(rb) <= MAX_PASS2_RETAINED_READ_BYTES {
                *retained_byte_budget = retained_byte_budget.saturating_add(rb);
                retained_reads.push(cand_read);
            }
        }
    }

    let tumor_local_mean_qual = if t_local_cnt > 0 {
        t_q_sum / f64::from(t_local_cnt)
    } else {
        DEFAULT_MISSING_PHRED
    };
    let tumor_local_mean_mapq = if t_local_cnt > 0 {
        (t_mq_sum as f64) / f64::from(t_local_cnt)
    } else {
        0.0
    };
    let normal_local_mean_qual = if n_local_cnt > 0 {
        n_q_sum / f64::from(n_local_cnt)
    } else {
        0.0
    };
    let normal_local_mean_mapq = if n_local_cnt > 0 {
        (n_mq_sum as f64) / f64::from(n_local_cnt)
    } else {
        0.0
    };

    SideWindowEvidence {
        refined_pos,
        ref_seq,
        ref_start,
        consensus_tail,
        tumor_frags,
        normal_frags,
        raw_tumor_dp_at_pos,
        raw_tumor_ref_fwd,
        raw_tumor_ref_rev,
        tumor_local_mean_qual,
        tumor_local_mean_mapq,
        raw_normal_dp_at_pos,
        raw_normal_ref_fwd,
        raw_normal_ref_rev,
        normal_local_mean_qual,
        normal_local_mean_mapq,
        retained_reads,
    }
}

/// Extracts the oriented mate-side reference sequence entering/exiting `mate_pos` as viewed on
/// the primary side's `+` strand, alongside whether the junction enters the `5'` start (`true`
/// when `self_clip_is_right`) or `3'` end (`false` when `!self_clip_is_right`) of that slice.
fn extract_mate_arm_for_tail_match(
    self_clip_is_right: bool,
    mate_clip_is_right: bool,
    same_strand: bool,
    mate_ref_seq: &[u8],
    mate_ref_start: Pos1,
    mate_pos: Pos1,
    max_arm_len: usize,
) -> Option<Vec<u8>> {
    let mate_idx = usize::try_from(mate_pos.0.checked_sub(mate_ref_start.0)?).ok()?;
    if mate_idx >= mate_ref_seq.len() {
        return None;
    }

    match (self_clip_is_right, mate_clip_is_right, same_strand) {
        // PlusMinus (`t[p[`): right of self (`+`) -> `mate_ref[mate_pos..]` (`+`).
        (true, false, true) => {
            let end = mate_idx.saturating_add(max_arm_len).min(mate_ref_seq.len());
            Some(mate_ref_seq.get(mate_idx..end)?.to_vec())
        }
        // MinusPlus (`]p]t`): `mate_ref[..=mate_pos]` (`+`) -> left of self (`+`).
        (false, true, true) => {
            let end_incl = mate_idx.checked_add(1)?;
            let start = end_incl.saturating_sub(max_arm_len);
            Some(mate_ref_seq.get(start..end_incl)?.to_vec())
        }
        // PlusPlus (`t]p]`): right of self (`+`) -> `revcomp(mate_ref[..=mate_pos])`.
        (true, true, false) => {
            let end_incl = mate_idx.checked_add(1)?;
            let start = end_incl.saturating_sub(max_arm_len);
            let mut arm = mate_ref_seq.get(start..end_incl)?.to_vec();
            reverse_complement(&mut arm);
            Some(arm)
        }
        // MinusMinus (`[p[t`): `revcomp(mate_ref[mate_pos..])` -> left of self (`+`).
        (false, false, false) => {
            let end = mate_idx.saturating_add(max_arm_len).min(mate_ref_seq.len());
            let mut arm = mate_ref_seq.get(mate_idx..end)?.to_vec();
            reverse_complement(&mut arm);
            Some(arm)
        }
        _ => None,
    }
}

/// Aligns `consensus_tail` (from `self` side) against `mate_ref_seq` around `mate_pos_est`,
/// resolving both microhomology coordinate shift (`mate_pos_refined`) and optional non-templated
/// junction insertion bases (`ins_seq`, oriented on `self`'s `+` strand).
fn resolve_tail_against_mate_ref(
    consensus_tail: &[u8],
    self_clip_is_right: bool,
    mate_clip_is_right: bool,
    same_strand: bool,
    mate_ref_seq: &[u8],
    mate_ref_start: Pos1,
    mate_pos_est: Pos1,
) -> Option<(Pos1, Vec<u8>)> {
    if consensus_tail.len() < MIN_TAIL_ALIGN_BP || mate_ref_seq.is_empty() {
        return None;
    }
    let max_ins = MAX_JUNCTION_INS_BP.min(consensus_tail.len().saturating_sub(MIN_TAIL_ALIGN_BP));
    let mut best: Option<(i32, i32, usize, Pos1, Vec<u8>)> = None;

    for shift in -MAX_MICROHOM_SHIFT_BP..=MAX_MICROHOM_SHIFT_BP {
        let cand_pos_i64 = i64::from(mate_pos_est.0) + i64::from(shift);
        let Ok(cand_pos_u32) = u32::try_from(cand_pos_i64) else {
            continue;
        };
        if cand_pos_u32 == 0 {
            continue;
        }
        let cand_mate_pos = Pos1(cand_pos_u32);
        let Some(mate_arm) = extract_mate_arm_for_tail_match(
            self_clip_is_right,
            mate_clip_is_right,
            same_strand,
            mate_ref_seq,
            mate_ref_start,
            cand_mate_pos,
            consensus_tail.len().saturating_add(4),
        ) else {
            continue;
        };
        if mate_arm.len() < MIN_TAIL_ALIGN_BP {
            continue;
        }

        for ins_len in 0..=max_ins {
            let rem_tail_len = consensus_tail.len().saturating_sub(ins_len);
            let cmp_len = rem_tail_len.min(mate_arm.len());
            if cmp_len < MIN_TAIL_ALIGN_BP {
                continue;
            }

            let (tail_cmp, ins_slice, arm_cmp) = if self_clip_is_right {
                let tc = consensus_tail.get(ins_len..ins_len.saturating_add(cmp_len))?;
                let ins = consensus_tail.get(..ins_len)?;
                let ac = mate_arm.get(..cmp_len)?;
                (tc, ins, ac)
            } else {
                let split_at = consensus_tail.len().checked_sub(ins_len)?;
                let tc_start = split_at.checked_sub(cmp_len)?;
                let tc = consensus_tail.get(tc_start..split_at)?;
                let ins = consensus_tail.get(split_at..)?;
                let ac_start = mate_arm.len().checked_sub(cmp_len)?;
                let ac = mate_arm.get(ac_start..)?;
                (tc, ins, ac)
            };

            let mut matches = 0usize;
            let mut mismatches = 0usize;
            for (&tb, &ab) in tail_cmp.iter().zip(arm_cmp.iter()) {
                let tu = tb.to_ascii_uppercase();
                let au = ab.to_ascii_uppercase();
                if base_2bit(tu) < 4 && base_2bit(au) < 4 {
                    if tu == au {
                        matches = matches.saturating_add(1);
                    } else {
                        mismatches = mismatches.saturating_add(1);
                    }
                }
            }

            let valid_aligned = matches.saturating_add(mismatches);
            if valid_aligned < MIN_TAIL_ALIGN_BP {
                continue;
            }
            if valid_aligned < SHORT_TAIL_EXACT_BP && mismatches > 0 {
                continue;
            }
            if matches.saturating_mul(20) < valid_aligned.saturating_mul(17) {
                continue;
            }

            let Ok(m_i32) = i32::try_from(matches) else {
                continue;
            };
            let Ok(mm_i32) = i32::try_from(mismatches) else {
                continue;
            };
            let ins_pen = if ins_len > 0 { 3 } else { 0 };
            let score = m_i32
                .saturating_mul(2)
                .saturating_sub(mm_i32.saturating_mul(4))
                .saturating_sub(ins_pen)
                .saturating_sub(shift.abs());

            let neg_abs_shift = -shift.abs();
            let neg_ins = usize::MAX.saturating_sub(ins_len);
            let replace = match &best {
                None => true,
                Some((b_sc, b_sh, b_ni, _, _)) => {
                    (score, neg_abs_shift, neg_ins) > (*b_sc, *b_sh, *b_ni)
                }
            };
            if replace {
                best = Some((
                    score,
                    neg_abs_shift,
                    neg_ins,
                    cand_mate_pos,
                    ins_slice.to_vec(),
                ));
            }
        }
    }

    best.map(|(_, _, _, pos, ins)| (pos, ins))
}

struct OrientedBndHaplotypes {
    ref1_hap: Vec<u8>,
    ref2_hap: Vec<u8>,
    alt_hap_side1: Vec<u8>,
    alt_hap_side2: Vec<u8>,
}

/// Builds `(ref1_hap, ref2_hap, alt_hap_side1, alt_hap_side2)` across `[bp1 - 300, bp1 + 300]`
/// and `[bp2 - 300, bp2 + 300]`, reverse-complementing Side 2's arm for `PlusPlus` / `MinusMinus`.
fn build_oriented_bnd_haplotypes(
    orient: BndOrientation,
    ref1_seq: &[u8],
    ref1_start: Pos1,
    bp1: Pos1,
    ref2_seq: &[u8],
    ref2_start: Pos1,
    bp2: Pos1,
    ins_side1: &[u8],
) -> Option<OrientedBndHaplotypes> {
    let idx1 = usize::try_from(bp1.0.checked_sub(ref1_start.0)?).ok()?;
    let idx2 = usize::try_from(bp2.0.checked_sub(ref2_start.0)?).ok()?;
    if idx1 >= ref1_seq.len() || idx2 >= ref2_seq.len() {
        return None;
    }

    let r1_lo = idx1.saturating_sub(BND_HAP_FLANK_BP);
    let r1_hi = idx1
        .saturating_add(BND_HAP_FLANK_BP)
        .saturating_add(1)
        .min(ref1_seq.len());
    let ref1_hap = ref1_seq.get(r1_lo..r1_hi)?.to_vec();

    let r2_lo = idx2.saturating_sub(BND_HAP_FLANK_BP);
    let r2_hi = idx2
        .saturating_add(BND_HAP_FLANK_BP)
        .saturating_add(1)
        .min(ref2_seq.len());
    let ref2_hap = ref2_seq.get(r2_lo..r2_hi)?.to_vec();

    let mut alt_hap_side1 = Vec::with_capacity(
        BND_HAP_FLANK_BP
            .saturating_mul(2)
            .saturating_add(ins_side1.len())
            .saturating_add(2),
    );
    match orient {
        BndOrientation::PlusMinus => {
            let arm1 = ref1_seq.get(r1_lo..idx1.checked_add(1)?)?;
            let arm2 = ref2_seq.get(idx2..r2_hi)?;
            alt_hap_side1.extend_from_slice(arm1);
            alt_hap_side1.extend_from_slice(ins_side1);
            alt_hap_side1.extend_from_slice(arm2);
        }
        BndOrientation::MinusPlus => {
            let arm2 = ref2_seq.get(r2_lo..idx2.checked_add(1)?)?;
            let arm1 = ref1_seq.get(idx1..r1_hi)?;
            alt_hap_side1.extend_from_slice(arm2);
            alt_hap_side1.extend_from_slice(ins_side1);
            alt_hap_side1.extend_from_slice(arm1);
        }
        BndOrientation::PlusPlus => {
            let arm1 = ref1_seq.get(r1_lo..idx1.checked_add(1)?)?;
            let mut arm2 = ref2_seq.get(r2_lo..idx2.checked_add(1)?)?.to_vec();
            reverse_complement(&mut arm2);
            alt_hap_side1.extend_from_slice(arm1);
            alt_hap_side1.extend_from_slice(ins_side1);
            alt_hap_side1.extend_from_slice(&arm2);
        }
        BndOrientation::MinusMinus => {
            let mut arm2 = ref2_seq.get(idx2..r2_hi)?.to_vec();
            reverse_complement(&mut arm2);
            let arm1 = ref1_seq.get(idx1..r1_hi)?;
            alt_hap_side1.extend_from_slice(&arm2);
            alt_hap_side1.extend_from_slice(ins_side1);
            alt_hap_side1.extend_from_slice(arm1);
        }
    }

    if alt_hap_side1.is_empty() {
        return None;
    }
    let alt_hap_side2 = if orient.sa_same_strand() {
        alt_hap_side1.clone()
    } else {
        let mut rc = alt_hap_side1.clone();
        reverse_complement(&mut rc);
        rc
    };

    Some(OrientedBndHaplotypes {
        ref1_hap,
        ref2_hap,
        alt_hap_side1,
        alt_hap_side2,
    })
}

/// Deduplicates retained reads on one side by `(is_tumor, qname_hash)` (preferring primary
/// soft-clipped records over hard-clipped supplementaries) before invoking `sv_score`.
fn select_deduped_side_reads_for_scoring(
    reads: &[RetainedJunctionRead],
    bp: Pos1,
) -> Vec<&RetainedJunctionRead> {
    let mut by_mol: BTreeMap<(bool, u64), usize> = BTreeMap::new();
    for (idx, r) in reads.iter().enumerate() {
        let overlaps_bp =
            r.aln_start.0 <= bp.0.saturating_add(16) && r.aln_end.0.saturating_add(16) >= bp.0;
        if !overlaps_bp && !r.sa_matched {
            continue;
        }
        let key = (r.is_tumor, r.qname_hash);
        match by_mol.get(&key).copied() {
            None => {
                by_mol.insert(key, idx);
            }
            Some(prev_idx) => {
                let replace = reads.get(prev_idx).is_some_and(|prev| {
                    (!r.is_supplementary, r.clip_on_expected_side, r.seq.len())
                        > (
                            !prev.is_supplementary,
                            prev.clip_on_expected_side,
                            prev.seq.len(),
                        )
                });
                if replace {
                    by_mol.insert(key, idx);
                }
            }
        }
    }
    by_mol
        .into_values()
        .filter_map(|idx| reads.get(idx))
        .collect()
}

fn to_score_reads<'a>(selected: &[&'a RetainedJunctionRead]) -> Vec<ScoreRead<'a>> {
    selected
        .iter()
        .map(|r| {
            ScoreRead::new(
                &r.seq,
                QualSlice::Phred33(&r.qual_ascii),
                r.is_tumor,
                r.is_rev,
                r.mapq,
            )
            .with_span(r.aln_start, r.aln_end)
        })
        .collect()
}

#[inline]
fn sanitize_nonneg_u32_thr(opt: Option<&VcfThreshold<i32>>, fallback: u32) -> (u32, Option<&str>) {
    match opt {
        Some(t) if t.value >= 0 => (u32::try_from(t.value).unwrap_or(fallback), t.raw.as_deref()),
        _ => (fallback, None),
    }
}

#[inline]
fn sanitize_nonneg_f64_thr(opt: Option<&VcfThreshold<f64>>, fallback: f64) -> (f64, Option<&str>) {
    match opt {
        Some(t) if t.value.is_finite() && t.value >= 0.0 => {
            (if t.value == 0.0 { 0.0 } else { t.value }, t.raw.as_deref())
        }
        _ => (fallback, None),
    }
}

#[inline]
fn resolve_af_threshold(config: &Config, is_paired: bool) -> (f64, Option<&str>) {
    let (base_val, base_raw) = if !config.af_threshold.is_finite()
        || config.af_threshold < 0.0
        || (!is_paired && config.af_threshold == 0.0 && !config.af_threshold_truthy_zero)
    {
        (0.02, None)
    } else {
        (
            if config.af_threshold == 0.0 {
                0.0
            } else {
                config.af_threshold
            },
            config.af_threshold_raw.as_deref(),
        )
    };
    if let Some(ref thr) = config.vcf_af {
        if thr.value.is_finite() && thr.value >= 0.0 {
            return (
                if thr.value == 0.0 { 0.0 } else { thr.value },
                thr.raw.as_deref(),
            );
        }
    }
    (base_val, base_raw)
}

fn write_perl_float_str(out: &mut String, x: f64) {
    if !x.is_finite() || x == 0.0 {
        out.push('0');
        return;
    }
    if x < 0.0 {
        out.push('-');
    }
    let a = x.abs();
    let mut e = StackBuf::<64>::new();
    let _ = write!(e, "{:.14e}", a);
    let e_str = e.as_str();
    let (mant, exp) = e_str.split_once(['e', 'E']).unwrap_or((e_str, "0"));
    let exp10: i32 = exp.parse().unwrap_or(0);
    if !(-4..15).contains(&exp10) {
        let mant = mant.trim_end_matches('0').trim_end_matches('.');
        let _ = write!(
            out,
            "{}e{}{:02}",
            mant,
            if exp10 < 0 { '-' } else { '+' },
            exp10.abs()
        );
    } else {
        let prec = (14 - exp10).max(0) as usize;
        let mut f = StackBuf::<64>::new();
        let _ = write!(f, "{:.*}", prec, a);
        let f_str = f.as_str();
        if f_str.contains('.') {
            let trimmed = f_str.trim_end_matches('0');
            out.push_str(trimmed.strip_suffix('.').unwrap_or(trimmed));
        } else {
            out.push_str(f_str);
        }
    }
}

fn push_int_filter_tag(tags: &mut Vec<String>, prefix: &str, val: u32, raw: Option<&str>) {
    let mut s = String::from(prefix);
    if let Some(r) = raw {
        if let Ok((norm_v, norm_r)) = validate_vcf_nonneg_i32_token(r) {
            if u32::try_from(norm_v).ok() == Some(val) {
                s.push_str(norm_r);
                tags.push(s);
                return;
            }
        }
    }
    let _ = write!(s, "{val}");
    tags.push(s);
}

fn push_float_filter_tag(tags: &mut Vec<String>, prefix: &str, val: f64, raw: Option<&str>) {
    let mut s = String::from(prefix);
    if let Some(r) = raw {
        if let Ok((norm_v, norm_r)) = validate_vcf_nonneg_float_token(r) {
            if norm_v.to_bits() == val.to_bits() {
                s.push_str(norm_r);
                tags.push(s);
                return;
            }
        }
    }
    write_perl_float_str(&mut s, val);
    tags.push(s);
}

fn format_pval_filter_tag(config: &Config) -> String {
    let pval = if !config.vcf_pval.is_finite() || config.vcf_pval < 0.0 {
        0.05
    } else if config.vcf_pval == 0.0 {
        0.0
    } else {
        config.vcf_pval
    };
    let mut out = String::from("P");
    if let Some(raw) = config.vcf_pval_raw.as_deref() {
        if let Ok((p_norm, norm_raw)) = validate_vcf_pval_token(raw) {
            if p_norm.to_bits() == pval.to_bits() {
                out.push_str(norm_raw);
                return out;
            }
        }
    }
    if pval.to_bits() == 0.05_f64.to_bits() {
        out.push_str("0.05");
    } else {
        write_perl_float_str(&mut out, pval);
    }
    out
}

#[derive(Clone, Copy)]
struct FilterInputMetrics {
    dp: u32,
    vd: u32,
    af: f64,
    mean_qual: f64,
    mean_mapq: f64,
    normal_dp: u32,
    normal_vd: u32,
    normal_af: f64,
}

fn compute_somatic_fisher_p(
    dp: u32,
    vd: u32,
    normal_dp: u32,
    normal_vd: u32,
    fisher_mle: bool,
) -> f64 {
    let t_alt = i32::try_from(vd).unwrap_or(i32::MAX);
    let t_ref = i32::try_from(dp.saturating_sub(vd)).unwrap_or(i32::MAX);
    let n_alt = i32::try_from(normal_vd).unwrap_or(i32::MAX);
    let n_ref = i32::try_from(normal_dp.saturating_sub(normal_vd)).unwrap_or(i32::MAX);
    let fe = FisherExact::new_with_mode(t_alt, t_ref, n_alt, n_ref, fisher_mle);
    fe.get_p_value_greater().min(fe.get_p_value_less())
}

/// Evaluates header-declared VarDict VCF `FILTER` tags across one or two linked loci so both
/// breakends of an atomic [`Pass2BndPair`] always carry an identical `FILTER` string.
fn compute_atomic_vcf_filter(
    m1: FilterInputMetrics,
    m2_opt: Option<FilterInputMetrics>,
    status: &str,
    is_somatic: bool,
    config: &Config,
) -> String {
    let exact_tie = config.compat.exact_binary_half_even;
    let m2 = m2_opt.unwrap_or(m1);

    let (def_depth, def_vd, def_mapq) = if is_somatic {
        (
            PAIRED_DEFAULT_MIN_DEPTH,
            PAIRED_DEFAULT_MIN_VD,
            PAIRED_DEFAULT_MAPQ_THRESHOLD,
        )
    } else {
        (
            SINGLE_DEFAULT_MIN_DEPTH,
            SINGLE_DEFAULT_MIN_VD,
            SINGLE_DEFAULT_MAPQ_THRESHOLD,
        )
    };

    let (min_depth, raw_d) = sanitize_nonneg_u32_thr(config.vcf_min_depth.as_ref(), def_depth);
    let (min_vd, raw_v) = sanitize_nonneg_u32_thr(config.vcf_min_vd.as_ref(), def_vd);
    let (eff_af, raw_f) = resolve_af_threshold(config, is_somatic);
    let (min_qmean, raw_q) =
        sanitize_nonneg_f64_thr(config.vcf_qmean.as_ref(), DEFAULT_QMEAN_THRESHOLD);
    let (min_mapq, raw_mq) = sanitize_nonneg_f64_thr(config.vcf_mapq.as_ref(), def_mapq);

    let min_pair_dp = m1.dp.min(m2.dp);
    let min_pair_vd = m1.vd.min(m2.vd);
    let af1_r = round_half_even_compat(m1.af, 4, exact_tie);
    let af2_r = round_half_even_compat(m2.af, 4, exact_tie);
    let min_pair_af = af1_r.min(af2_r);
    let q1_r = round_half_even_compat(m1.mean_qual, 1, exact_tie);
    let q2_r = round_half_even_compat(m2.mean_qual, 1, exact_tie);
    let min_pair_q = q1_r.min(q2_r);
    let mq1_r = round_half_even_compat(m1.mean_mapq, 1, exact_tie);
    let mq2_r = round_half_even_compat(m2.mean_mapq, 1, exact_tie);
    let min_pair_mq = mq1_r.min(mq2_r);

    let ptot1 = if is_somatic {
        round_half_even_compat(
            compute_somatic_fisher_p(m1.dp, m1.vd, m1.normal_dp, m1.normal_vd, config.fisher),
            5,
            exact_tie,
        )
    } else {
        0.0
    };
    let ptot2 = if is_somatic {
        round_half_even_compat(
            compute_somatic_fisher_p(m2.dp, m2.vd, m2.normal_dp, m2.normal_vd, config.fisher),
            5,
            exact_tie,
        )
    } else {
        0.0
    };
    let max_ptot = ptot1.max(ptot2);

    let hi_or_ss_exc = if is_somatic {
        status == "StrongSomatic"
            && max_ptot < 0.15
            && (af1_r * f64::from(m1.vd)) >= 0.5
            && (af2_r * f64::from(m2.vd)) >= 0.5
    } else {
        (f64::from(m1.vd) * af1_r) >= 0.5 && (f64::from(m2.vd) * af2_r) >= 0.5
    };

    let mut tags: Vec<String> = Vec::new();
    if min_pair_dp < min_depth && !hi_or_ss_exc {
        push_int_filter_tag(&mut tags, "d", min_depth, raw_d);
    }
    if min_pair_vd < min_vd && !hi_or_ss_exc {
        push_int_filter_tag(&mut tags, "v", min_vd, raw_v);
    }
    if min_pair_af < eff_af {
        push_float_filter_tag(&mut tags, "f", eff_af, raw_f);
    }
    if min_pair_q < min_qmean {
        push_float_filter_tag(&mut tags, "q", min_qmean, raw_q);
    }
    if min_pair_mq < min_mapq && (is_somatic || min_pair_af < 0.8) {
        push_float_filter_tag(&mut tags, "Q", min_mapq, raw_mq);
    }

    if is_somatic && config.vcf_paired_strict {
        let max_normal_af = round_half_even_compat(m1.normal_af.max(m2.normal_af), 4, exact_tie);
        if max_normal_af > 0.05 {
            tags.push("MAF0.05".to_string());
        }
        let eff_pval = if !config.vcf_pval.is_finite() || config.vcf_pval < 0.0 {
            0.05
        } else {
            config.vcf_pval
        };
        if max_ptot > eff_pval {
            tags.push(format_pval_filter_tag(config));
        }
    }

    if tags.is_empty() {
        "PASS".to_string()
    } else {
        tags.join(";")
    }
}

#[derive(Clone, Debug)]
struct PendingBndEvent {
    bp1_tid: u32,
    bp1_chrom: String,
    bp1_pos: Pos1,
    bp1_ref: u8,
    bp1_alt: String,
    bp1_orient: BndOrientation,
    bp1_offtarget_mate: bool,
    bp1_dp: u32,
    bp1_vd: u32,
    bp1_ref_fwd: u32,
    bp1_ref_rev: u32,
    bp1_alt_fwd: u32,
    bp1_alt_rev: u32,
    bp1_mean_qual: f64,
    bp1_mean_mapq: f64,
    bp1_sr: u32,
    bp1_sp: u32,
    bp1_normal_dp: u32,
    bp1_normal_vd: u32,
    bp1_normal_ref_fwd: u32,
    bp1_normal_ref_rev: u32,
    bp1_normal_alt_fwd: u32,
    bp1_normal_alt_rev: u32,
    bp1_normal_mean_qual: f64,
    bp1_normal_mean_mapq: f64,
    bp1_normal_sr: u32,
    bp1_normal_sp: u32,
    bp1_qual: f64,

    bp2_tid: u32,
    bp2_chrom: String,
    bp2_pos: Pos1,
    bp2_ref: u8,
    bp2_alt: String,
    bp2_orient: BndOrientation,
    bp2_offtarget_mate: bool,
    bp2_dp: u32,
    bp2_vd: u32,
    bp2_ref_fwd: u32,
    bp2_ref_rev: u32,
    bp2_alt_fwd: u32,
    bp2_alt_rev: u32,
    bp2_mean_qual: f64,
    bp2_mean_mapq: f64,
    bp2_sr: u32,
    bp2_sp: u32,
    bp2_normal_dp: u32,
    bp2_normal_vd: u32,
    bp2_normal_ref_fwd: u32,
    bp2_normal_ref_rev: u32,
    bp2_normal_alt_fwd: u32,
    bp2_normal_alt_rev: u32,
    bp2_normal_mean_qual: f64,
    bp2_normal_mean_mapq: f64,
    bp2_normal_sr: u32,
    bp2_normal_sp: u32,
    bp2_qual: f64,

    imprecise: bool,
    filter: String,
    status: String,
}

impl PendingBndEvent {
    #[inline]
    fn into_pair(self, event_num: usize) -> Pass2BndPair {
        let event_id = format!("VRBND_{event_num}");
        let id1 = format!("VRBND_{event_num}_1");
        let id2 = format!("VRBND_{event_num}_2");

        let bp1 = Pass2BndBreakend {
            chrom: self.bp1_chrom.clone(),
            tid: self.bp1_tid,
            pos: self.bp1_pos,
            ref_base: self.bp1_ref,
            alt: self.bp1_alt,
            id: id1.clone(),
            mate_id: id2.clone(),
            event_id: event_id.clone(),
            orient: self.bp1_orient,
            mate_chrom: self.bp2_chrom.clone(),
            mate_tid: self.bp2_tid,
            mate_pos: self.bp2_pos,
            imprecise: self.imprecise,
            offtarget_mate: self.bp1_offtarget_mate,
            dp: self.bp1_dp,
            vd: self.bp1_vd,
            ref_fwd: self.bp1_ref_fwd,
            ref_rev: self.bp1_ref_rev,
            alt_fwd: self.bp1_alt_fwd,
            alt_rev: self.bp1_alt_rev,
            mean_qual: self.bp1_mean_qual,
            mean_mapq: self.bp1_mean_mapq,
            sr: self.bp1_sr,
            sp: self.bp1_sp,
            normal_dp: self.bp1_normal_dp,
            normal_vd: self.bp1_normal_vd,
            normal_ref_fwd: self.bp1_normal_ref_fwd,
            normal_ref_rev: self.bp1_normal_ref_rev,
            normal_alt_fwd: self.bp1_normal_alt_fwd,
            normal_alt_rev: self.bp1_normal_alt_rev,
            normal_mean_qual: self.bp1_normal_mean_qual,
            normal_mean_mapq: self.bp1_normal_mean_mapq,
            normal_sr: self.bp1_normal_sr,
            normal_sp: self.bp1_normal_sp,
            filter: self.filter.clone(),
            status: self.status.clone(),
            qual: self.bp1_qual,
        };

        let bp2 = Pass2BndBreakend {
            chrom: self.bp2_chrom,
            tid: self.bp2_tid,
            pos: self.bp2_pos,
            ref_base: self.bp2_ref,
            alt: self.bp2_alt,
            id: id2,
            mate_id: id1,
            event_id,
            orient: self.bp2_orient,
            mate_chrom: self.bp1_chrom,
            mate_tid: self.bp1_tid,
            mate_pos: self.bp1_pos,
            imprecise: self.imprecise,
            offtarget_mate: self.bp2_offtarget_mate,
            dp: self.bp2_dp,
            vd: self.bp2_vd,
            ref_fwd: self.bp2_ref_fwd,
            ref_rev: self.bp2_ref_rev,
            alt_fwd: self.bp2_alt_fwd,
            alt_rev: self.bp2_alt_rev,
            mean_qual: self.bp2_mean_qual,
            mean_mapq: self.bp2_mean_mapq,
            sr: self.bp2_sr,
            sp: self.bp2_sp,
            normal_dp: self.bp2_normal_dp,
            normal_vd: self.bp2_normal_vd,
            normal_ref_fwd: self.bp2_normal_ref_fwd,
            normal_ref_rev: self.bp2_normal_ref_rev,
            normal_alt_fwd: self.bp2_normal_alt_fwd,
            normal_alt_rev: self.bp2_normal_alt_rev,
            normal_mean_qual: self.bp2_normal_mean_qual,
            normal_mean_mapq: self.bp2_normal_mean_mapq,
            normal_sr: self.bp2_normal_sr,
            normal_sp: self.bp2_normal_sp,
            filter: self.filter,
            status: self.status,
            qual: self.bp2_qual,
        };

        Pass2BndPair { bp1, bp2 }
    }
}

#[derive(Clone, Copy, Default)]
struct PairFragSummary {
    has_sr: bool,
    has_dp: bool,
    rev1: Option<bool>,
    rev2: Option<bool>,
    mq1: Option<u8>,
    mq2: Option<u8>,
    qual1: Option<f64>,
    qual2: Option<f64>,
}

impl PairFragSummary {
    fn observe_side1(&mut self, obs: &SideFragObs) {
        self.has_sr |= obs.has_sr;
        self.has_dp |= obs.has_dp;
        if self.rev1.is_none() {
            self.rev1 = Some(obs.is_rev);
        }
        self.mq1 = Some(self.mq1.map_or(obs.mapq, |c| c.max(obs.mapq)));
        self.qual1 = Some(self.qual1.map_or(obs.mean_qual, |c| c.max(obs.mean_qual)));
        if self.rev2.is_none() {
            self.rev2 = obs.mate_is_rev;
        }
        if let Some(mmq) = obs.mate_mapq {
            self.mq2 = Some(self.mq2.map_or(mmq, |c| c.max(mmq)));
        }
    }

    fn observe_side2(&mut self, obs: &SideFragObs) {
        self.has_sr |= obs.has_sr;
        self.has_dp |= obs.has_dp;
        if self.rev2.is_none() {
            self.rev2 = Some(obs.is_rev);
        }
        self.mq2 = Some(self.mq2.map_or(obs.mapq, |c| c.max(obs.mapq)));
        self.qual2 = Some(self.qual2.map_or(obs.mean_qual, |c| c.max(obs.mean_qual)));
        if self.rev1.is_none() {
            self.rev1 = obs.mate_is_rev;
        }
        if let Some(mmq) = obs.mate_mapq {
            self.mq1 = Some(self.mq1.map_or(mmq, |c| c.max(mmq)));
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn evaluate_and_build_bnd_event(
    cand: &BndClusterCandidate,
    chrom1: &str,
    chrom2: &str,
    side1: &SideWindowEvidence,
    side2: &SideWindowEvidence,
    normalized_bed: &BTreeMap<u32, Vec<(u32, u32)>>,
    unrestricted_bed: bool,
    is_somatic: bool,
    config: &Config,
) -> Option<PendingBndEvent> {
    let mut bp1 = side1.refined_pos;
    let mut bp2 = side2.refined_pos;
    let mut ins_side1: Vec<u8> = Vec::new();

    if !side1.consensus_tail.is_empty() {
        if let Some((refined_mate, ins)) = resolve_tail_against_mate_ref(
            &side1.consensus_tail,
            cand.orient.bp1_clip_is_right(),
            cand.orient.bp2_clip_is_right(),
            cand.orient.sa_same_strand(),
            &side2.ref_seq,
            side2.ref_start,
            bp2,
        ) {
            bp2 = refined_mate;
            ins_side1 = ins;
        }
    } else if !side2.consensus_tail.is_empty() {
        let recip = cand.orient.reciprocal();
        if let Some((refined_mate, ins2)) = resolve_tail_against_mate_ref(
            &side2.consensus_tail,
            recip.bp1_clip_is_right(),
            recip.bp2_clip_is_right(),
            recip.sa_same_strand(),
            &side1.ref_seq,
            side1.ref_start,
            bp1,
        ) {
            bp1 = refined_mate;
            ins_side1 = if cand.orient.sa_same_strand() {
                ins2
            } else {
                let mut rc = ins2;
                reverse_complement(&mut rc);
                rc
            };
        }
    }

    let score_cfg = SvScoreConfig {
        min_score_margin: PASS2_MIN_SCORE_MARGIN,
        min_alt_reads: 1,
        min_mean_mapq: 10.0,
        rescue_reverse_complement_oea: false,
        ..DEFAULT_SV_SCORE_CONFIG
    };

    let selected1 = select_deduped_side_reads_for_scoring(&side1.retained_reads, bp1);
    let selected2 = select_deduped_side_reads_for_scoring(&side2.retained_reads, bp2);
    let score_reads1 = to_score_reads(&selected1);
    let score_reads2 = to_score_reads(&selected2);

    let mut tumor_pair_frags: BTreeMap<u64, PairFragSummary> = BTreeMap::new();
    for (&qh, obs) in &side1.tumor_frags {
        tumor_pair_frags.entry(qh).or_default().observe_side1(obs);
    }
    for (&qh, obs) in &side2.tumor_frags {
        tumor_pair_frags.entry(qh).or_default().observe_side2(obs);
    }

    let mut normal_pair_frags: BTreeMap<u64, PairFragSummary> = BTreeMap::new();
    for (&qh, obs) in &side1.normal_frags {
        normal_pair_frags.entry(qh).or_default().observe_side1(obs);
    }
    for (&qh, obs) in &side2.normal_frags {
        normal_pair_frags.entry(qh).or_default().observe_side2(obs);
    }

    let mut precise_verified = false;
    let mut hap_sup1 = HaplotypeSupport::default();
    let mut hap_sup2 = HaplotypeSupport::default();

    if let Some(haps) = build_oriented_bnd_haplotypes(
        cand.orient,
        &side1.ref_seq,
        side1.ref_start,
        bp1,
        &side2.ref_seq,
        side2.ref_start,
        bp2,
        &ins_side1,
    ) {
        if let Some(s1) = score_reads_against_haplotypes(
            &haps.ref1_hap,
            &haps.alt_hap_side1,
            &score_reads1,
            &score_cfg,
        ) {
            hap_sup1 = s1;
        }
        if let Some(s2) = score_reads_against_haplotypes(
            &haps.ref2_hap,
            &haps.alt_hap_side2,
            &score_reads2,
            &score_cfg,
        ) {
            hap_sup2 = s2;
        }

        // Record every individual read passing `alt_score - ref_score >= 12` into `tumor_pair_frags` /
        // `normal_pair_frags` so split molecules with or without `SA:Z:` tags deduplicate cleanly by `qname_hash`.
        let mut verified_tumor_sr_mols: BTreeSet<u64> = BTreeSet::new();
        for (r, sr) in selected1.iter().zip(score_reads1.iter()) {
            if let Some(sc) = score_single_read(&haps.ref1_hap, &haps.alt_hap_side1, sr, &score_cfg)
            {
                if sc.class == ReadSupportClass::Alt {
                    let q_val = mean_read_phred(&r.qual_ascii);
                    if r.is_tumor {
                        verified_tumor_sr_mols.insert(r.qname_hash);
                        let entry = tumor_pair_frags.entry(r.qname_hash).or_default();
                        entry.has_sr = true;
                        entry.rev1 = Some(r.is_rev);
                        entry.mq1 = Some(entry.mq1.map_or(r.mapq, |c| c.max(r.mapq)));
                        entry.qual1 = Some(entry.qual1.map_or(q_val, |c| c.max(q_val)));
                    } else {
                        let entry = normal_pair_frags.entry(r.qname_hash).or_default();
                        entry.has_sr = true;
                        entry.rev1 = Some(r.is_rev);
                        entry.mq1 = Some(entry.mq1.map_or(r.mapq, |c| c.max(r.mapq)));
                        entry.qual1 = Some(entry.qual1.map_or(q_val, |c| c.max(q_val)));
                    }
                }
            }
        }
        for (r, sr) in selected2.iter().zip(score_reads2.iter()) {
            if let Some(sc) = score_single_read(&haps.ref2_hap, &haps.alt_hap_side2, sr, &score_cfg)
            {
                if sc.class == ReadSupportClass::Alt {
                    let q_val = mean_read_phred(&r.qual_ascii);
                    if r.is_tumor {
                        verified_tumor_sr_mols.insert(r.qname_hash);
                        let entry = tumor_pair_frags.entry(r.qname_hash).or_default();
                        entry.has_sr = true;
                        entry.rev2 = Some(r.is_rev);
                        entry.mq2 = Some(entry.mq2.map_or(r.mapq, |c| c.max(r.mapq)));
                        entry.qual2 = Some(entry.qual2.map_or(q_val, |c| c.max(q_val)));
                    } else {
                        let entry = normal_pair_frags.entry(r.qname_hash).or_default();
                        entry.has_sr = true;
                        entry.rev2 = Some(r.is_rev);
                        entry.mq2 = Some(entry.mq2.map_or(r.mapq, |c| c.max(r.mapq)));
                        entry.qual2 = Some(entry.qual2.map_or(q_val, |c| c.max(q_val)));
                    }
                }
            }
        }

        let dedup_verified_sr = u32::try_from(verified_tumor_sr_mols.len()).unwrap_or(u32::MAX);
        let dedup_dp_only = u32::try_from(
            tumor_pair_frags
                .values()
                .filter(|f| !f.has_sr && f.has_dp)
                .count(),
        )
        .unwrap_or(u32::MAX)
        .max(cand.tumor_dp);
        let side1_gate_ok = hap_sup1.alt_vd == 0
            || (hap_sup1.median_alt_margin >= f64::from(PASS2_MIN_SCORE_MARGIN)
                && hap_sup1.mean_mapq >= 10.0);
        let side2_gate_ok = hap_sup2.alt_vd == 0
            || (hap_sup2.median_alt_margin >= f64::from(PASS2_MIN_SCORE_MARGIN)
                && hap_sup2.mean_mapq >= 10.0);

        if side1_gate_ok
            && side2_gate_ok
            && (dedup_verified_sr >= 2 || (dedup_verified_sr >= 1 && dedup_dp_only >= 2))
        {
            precise_verified = true;
        }
    }

    // Aggregate deduplicated Tumor & Normal fragment counts and per-side MAPQ / QUAL / strand stats.
    let mut tumor_sr = 0u32;
    let mut tumor_sp = 0u32;
    let mut t_alt_fwd1 = 0u32;
    let mut t_alt_rev1 = 0u32;
    let mut t_alt_fwd2 = 0u32;
    let mut t_alt_rev2 = 0u32;
    let mut t_mq1_sum = 0u64;
    let mut t_mq1_cnt = 0u32;
    let mut t_mq2_sum = 0u64;
    let mut t_mq2_cnt = 0u32;
    let mut t_q1_sum = 0.0f64;
    let mut t_q1_cnt = 0u32;
    let mut t_q2_sum = 0.0f64;
    let mut t_q2_cnt = 0u32;

    for frag in tumor_pair_frags.values() {
        if precise_verified && frag.has_sr {
            tumor_sr = tumor_sr.saturating_add(1);
        } else if frag.has_dp {
            tumor_sp = tumor_sp.saturating_add(1);
        } else {
            continue;
        }
        let r1 = frag.rev1.unwrap_or(matches!(
            cand.orient,
            BndOrientation::MinusPlus | BndOrientation::MinusMinus
        ));
        if r1 {
            t_alt_rev1 = t_alt_rev1.saturating_add(1);
        } else {
            t_alt_fwd1 = t_alt_fwd1.saturating_add(1);
        }
        let r2 = frag.rev2.unwrap_or(matches!(
            cand.orient,
            BndOrientation::PlusMinus | BndOrientation::MinusMinus
        ));
        if r2 {
            t_alt_rev2 = t_alt_rev2.saturating_add(1);
        } else {
            t_alt_fwd2 = t_alt_fwd2.saturating_add(1);
        }
        if let Some(m1) = frag.mq1 {
            t_mq1_sum = t_mq1_sum.saturating_add(u64::from(m1));
            t_mq1_cnt = t_mq1_cnt.saturating_add(1);
        }
        if let Some(m2) = frag.mq2 {
            t_mq2_sum = t_mq2_sum.saturating_add(u64::from(m2));
            t_mq2_cnt = t_mq2_cnt.saturating_add(1);
        }
        if let Some(q1) = frag.qual1 {
            t_q1_sum += q1;
            t_q1_cnt = t_q1_cnt.saturating_add(1);
        }
        if let Some(q2) = frag.qual2 {
            t_q2_sum += q2;
            t_q2_cnt = t_q2_cnt.saturating_add(1);
        }
    }

    // Reconcile against Pass 1 deduplicated counts if a read lay outside the +/-600 bp sub-window.
    if !precise_verified {
        tumor_sr = 0;
        if tumor_sp < cand.tumor_dp {
            let extra = cand.tumor_dp - tumor_sp;
            tumor_sp = cand.tumor_dp;
            if matches!(
                cand.orient,
                BndOrientation::MinusPlus | BndOrientation::MinusMinus
            ) {
                t_alt_rev1 = t_alt_rev1.saturating_add(extra);
            } else {
                t_alt_fwd1 = t_alt_fwd1.saturating_add(extra);
            }
            if matches!(
                cand.orient,
                BndOrientation::PlusMinus | BndOrientation::MinusMinus
            ) {
                t_alt_rev2 = t_alt_rev2.saturating_add(extra);
            } else {
                t_alt_fwd2 = t_alt_fwd2.saturating_add(extra);
            }
        }
    } else if tumor_sp < cand.tumor_dp {
        let extra = cand.tumor_dp - tumor_sp;
        tumor_sp = cand.tumor_dp;
        if matches!(
            cand.orient,
            BndOrientation::MinusPlus | BndOrientation::MinusMinus
        ) {
            t_alt_rev1 = t_alt_rev1.saturating_add(extra);
        } else {
            t_alt_fwd1 = t_alt_fwd1.saturating_add(extra);
        }
        if matches!(
            cand.orient,
            BndOrientation::PlusMinus | BndOrientation::MinusMinus
        ) {
            t_alt_rev2 = t_alt_rev2.saturating_add(extra);
        } else {
            t_alt_fwd2 = t_alt_fwd2.saturating_add(extra);
        }
    }

    let mean_mapq1 = if t_mq1_cnt > 0 {
        (t_mq1_sum as f64) / f64::from(t_mq1_cnt)
    } else if side1.tumor_local_mean_mapq > 0.0 {
        side1.tumor_local_mean_mapq
    } else {
        cand.mean_mapq1
    };
    let mean_mapq2 = if t_mq2_cnt > 0 {
        (t_mq2_sum as f64) / f64::from(t_mq2_cnt)
    } else if side2.tumor_local_mean_mapq > 0.0 {
        side2.tumor_local_mean_mapq
    } else {
        cand.mean_mapq2
    };

    let mean_qual1 = if t_q1_cnt > 0 {
        t_q1_sum / f64::from(t_q1_cnt)
    } else if t_q2_cnt > 0 {
        t_q2_sum / f64::from(t_q2_cnt)
    } else {
        side1.tumor_local_mean_qual
    };
    let mean_qual2 = if t_q2_cnt > 0 {
        t_q2_sum / f64::from(t_q2_cnt)
    } else if t_q1_cnt > 0 {
        t_q1_sum / f64::from(t_q1_cnt)
    } else {
        side2.tumor_local_mean_qual
    };

    let mut normal_sr = 0u32;
    let mut normal_sp = 0u32;
    let mut n_alt_fwd1 = 0u32;
    let mut n_alt_rev1 = 0u32;
    let mut n_alt_fwd2 = 0u32;
    let mut n_alt_rev2 = 0u32;
    let mut n_mq1_sum = 0u64;
    let mut n_mq1_cnt = 0u32;
    let mut n_mq2_sum = 0u64;
    let mut n_mq2_cnt = 0u32;
    let mut n_q1_sum = 0.0f64;
    let mut n_q1_cnt = 0u32;
    let mut n_q2_sum = 0.0f64;
    let mut n_q2_cnt = 0u32;

    for frag in normal_pair_frags.values() {
        if frag.has_sr {
            normal_sr = normal_sr.saturating_add(1);
        } else if frag.has_dp {
            normal_sp = normal_sp.saturating_add(1);
        } else {
            continue;
        }
        let r1 = frag.rev1.unwrap_or(matches!(
            cand.orient,
            BndOrientation::MinusPlus | BndOrientation::MinusMinus
        ));
        if r1 {
            n_alt_rev1 = n_alt_rev1.saturating_add(1);
        } else {
            n_alt_fwd1 = n_alt_fwd1.saturating_add(1);
        }
        let r2 = frag.rev2.unwrap_or(matches!(
            cand.orient,
            BndOrientation::PlusMinus | BndOrientation::MinusMinus
        ));
        if r2 {
            n_alt_rev2 = n_alt_rev2.saturating_add(1);
        } else {
            n_alt_fwd2 = n_alt_fwd2.saturating_add(1);
        }
        if let Some(m1) = frag.mq1 {
            n_mq1_sum = n_mq1_sum.saturating_add(u64::from(m1));
            n_mq1_cnt = n_mq1_cnt.saturating_add(1);
        }
        if let Some(m2) = frag.mq2 {
            n_mq2_sum = n_mq2_sum.saturating_add(u64::from(m2));
            n_mq2_cnt = n_mq2_cnt.saturating_add(1);
        }
        if let Some(q1) = frag.qual1 {
            n_q1_sum += q1;
            n_q1_cnt = n_q1_cnt.saturating_add(1);
        }
        if let Some(q2) = frag.qual2 {
            n_q2_sum += q2;
            n_q2_cnt = n_q2_cnt.saturating_add(1);
        }
    }

    if normal_sr < cand.normal_sr {
        let extra = cand.normal_sr - normal_sr;
        normal_sr = cand.normal_sr;
        n_alt_fwd1 = n_alt_fwd1.saturating_add(extra);
        n_alt_fwd2 = n_alt_fwd2.saturating_add(extra);
    }
    if normal_sp < cand.normal_dp {
        let extra = cand.normal_dp - normal_sp;
        normal_sp = cand.normal_dp;
        if matches!(
            cand.orient,
            BndOrientation::MinusPlus | BndOrientation::MinusMinus
        ) {
            n_alt_rev1 = n_alt_rev1.saturating_add(extra);
        } else {
            n_alt_fwd1 = n_alt_fwd1.saturating_add(extra);
        }
        if matches!(
            cand.orient,
            BndOrientation::PlusMinus | BndOrientation::MinusMinus
        ) {
            n_alt_rev2 = n_alt_rev2.saturating_add(extra);
        } else {
            n_alt_fwd2 = n_alt_fwd2.saturating_add(extra);
        }
    }

    let imprecise = if precise_verified {
        false
    } else {
        // DP-only `IMPRECISE` gate (`SV_140/SV_187`):
        // `tumor_dp >= 4 && mean_mapq1 >= 20.0 && mean_mapq2 >= 20.0` (and `normal_dp == 0` in somatic).
        let dp_ok = tumor_sp >= MIN_IMPRECISE_DP_SUPPORT
            && mean_mapq1 >= MIN_IMPRECISE_MEAN_MAPQ
            && mean_mapq2 >= MIN_IMPRECISE_MEAN_MAPQ
            && (!is_somatic || (normal_sp == 0 && normal_sr == 0));
        if !dp_ok {
            return None;
        }
        bp1 = cand.bp1_est;
        bp2 = cand.bp2_est;
        ins_side1.clear();
        true
    };

    let (bp1_in_bed, bp2_in_bed) = if unrestricted_bed {
        (true, true)
    } else {
        (
            pos_in_bed_intervals(normalized_bed, cand.tid1, bp1),
            pos_in_bed_intervals(normalized_bed, cand.tid2, bp2),
        )
    };
    if !unrestricted_bed && !bp1_in_bed && !bp2_in_bed {
        return None;
    }

    let vd = tumor_sr.saturating_add(tumor_sp);
    if vd == 0 {
        return None;
    }
    let normal_vd = if is_somatic {
        normal_sr.saturating_add(normal_sp)
    } else {
        0
    };

    let dp1 = side1.raw_tumor_dp_at_pos.max(
        side1
            .raw_tumor_ref_fwd
            .saturating_add(side1.raw_tumor_ref_rev)
            .saturating_add(vd),
    );
    let dp2 = side2.raw_tumor_dp_at_pos.max(
        side2
            .raw_tumor_ref_fwd
            .saturating_add(side2.raw_tumor_ref_rev)
            .saturating_add(vd),
    );

    let (
        normal_ref_fwd1,
        normal_ref_rev1,
        normal_dp1,
        normal_ref_fwd2,
        normal_ref_rev2,
        normal_dp2,
    ) = if is_somatic {
        let ndp1 = side1.raw_normal_dp_at_pos.max(
            side1
                .raw_normal_ref_fwd
                .saturating_add(side1.raw_normal_ref_rev)
                .saturating_add(normal_vd),
        );
        let ndp2 = side2.raw_normal_dp_at_pos.max(
            side2
                .raw_normal_ref_fwd
                .saturating_add(side2.raw_normal_ref_rev)
                .saturating_add(normal_vd),
        );
        (
            side1.raw_normal_ref_fwd,
            side1.raw_normal_ref_rev,
            ndp1,
            side2.raw_normal_ref_fwd,
            side2.raw_normal_ref_rev,
            ndp2,
        )
    } else {
        (0, 0, 0, 0, 0, 0)
    };

    let normal_mean_mapq1 = if !is_somatic {
        0.0
    } else if n_mq1_cnt > 0 {
        (n_mq1_sum as f64) / f64::from(n_mq1_cnt)
    } else {
        side1.normal_local_mean_mapq
    };
    let normal_mean_mapq2 = if !is_somatic {
        0.0
    } else if n_mq2_cnt > 0 {
        (n_mq2_sum as f64) / f64::from(n_mq2_cnt)
    } else {
        side2.normal_local_mean_mapq
    };
    let normal_mean_qual1 = if !is_somatic {
        0.0
    } else if n_q1_cnt > 0 {
        n_q1_sum / f64::from(n_q1_cnt)
    } else {
        side1.normal_local_mean_qual
    };
    let normal_mean_qual2 = if !is_somatic {
        0.0
    } else if n_q2_cnt > 0 {
        n_q2_sum / f64::from(n_q2_cnt)
    } else {
        side2.normal_local_mean_qual
    };

    // Somatic Normal veto: `>= 2` same-orient DP or `>= 1` exact-bp SR in Normal -> `Germline`,
    // else `StrongSomatic` / `LikelySomatic`.
    let status = if !is_somatic {
        String::new()
    } else if normal_sp >= NORMAL_VETO_MIN_DP || normal_sr >= NORMAL_VETO_MIN_SR {
        "Germline".to_string()
    } else {
        let p1 = compute_somatic_fisher_p(dp1, vd, normal_dp1, normal_vd, config.fisher);
        let p2 = compute_somatic_fisher_p(dp2, vd, normal_dp2, normal_vd, config.fisher);
        let eff_pval = if config.vcf_pval.is_finite() && config.vcf_pval >= 0.0 {
            config.vcf_pval
        } else {
            0.05
        };
        if !imprecise && normal_vd == 0 && vd >= 3 && p1.max(p2) <= eff_pval {
            "StrongSomatic".to_string()
        } else {
            "LikelySomatic".to_string()
        }
    };

    let m1 = FilterInputMetrics {
        dp: dp1,
        vd,
        af: if dp1 == 0 {
            0.0
        } else {
            (f64::from(vd) / f64::from(dp1)).clamp(0.0, 1.0)
        },
        mean_qual: mean_qual1,
        mean_mapq: mean_mapq1,
        normal_dp: normal_dp1,
        normal_vd,
        normal_af: if normal_dp1 == 0 {
            0.0
        } else {
            (f64::from(normal_vd) / f64::from(normal_dp1)).clamp(0.0, 1.0)
        },
    };
    let m2 = FilterInputMetrics {
        dp: dp2,
        vd,
        af: if dp2 == 0 {
            0.0
        } else {
            (f64::from(vd) / f64::from(dp2)).clamp(0.0, 1.0)
        },
        mean_qual: mean_qual2,
        mean_mapq: mean_mapq2,
        normal_dp: normal_dp2,
        normal_vd,
        normal_af: if normal_dp2 == 0 {
            0.0
        } else {
            (f64::from(normal_vd) / f64::from(normal_dp2)).clamp(0.0, 1.0)
        },
    };
    let filter = compute_atomic_vcf_filter(m1, Some(m2), &status, is_somatic, config);

    let ref_base1 = ref_base_in_slice(&side1.ref_seq, side1.ref_start, bp1);
    let ref_base2 = ref_base_in_slice(&side2.ref_seq, side2.ref_start, bp2);
    let ins_side2 = if cand.orient.sa_same_strand() {
        ins_side1.clone()
    } else {
        let mut rc = ins_side1.clone();
        reverse_complement(&mut rc);
        rc
    };

    let recip_orient = cand.orient.reciprocal();
    let alt1 = cand
        .orient
        .format_vcf_alt_with_ins(ref_base1, &ins_side1, chrom2, bp2);
    let alt2 = recip_orient.format_vcf_alt_with_ins(ref_base2, &ins_side2, chrom1, bp1);

    let exact_tie = config.compat.exact_binary_half_even;
    let qual1 = compute_vcf_qual(vd, mean_qual1, exact_tie);
    let qual2 = compute_vcf_qual(vd, mean_qual2, exact_tie);

    // Ensure canonical ordering `(bp1_tid, bp1_pos) <= (bp2_tid, bp2_pos)` even if microhomology shifted intra-chr coords.
    let swap_pair = cand.tid1 > cand.tid2 || (cand.tid1 == cand.tid2 && bp1.0 > bp2.0);
    if !swap_pair {
        Some(PendingBndEvent {
            bp1_tid: cand.tid1,
            bp1_chrom: chrom1.to_string(),
            bp1_pos: bp1,
            bp1_ref: ref_base1,
            bp1_alt: alt1,
            bp1_orient: cand.orient,
            bp1_offtarget_mate: !bp2_in_bed,
            bp1_dp: dp1,
            bp1_vd: vd,
            bp1_ref_fwd: side1.raw_tumor_ref_fwd,
            bp1_ref_rev: side1.raw_tumor_ref_rev,
            bp1_alt_fwd: t_alt_fwd1,
            bp1_alt_rev: t_alt_rev1,
            bp1_mean_qual: mean_qual1,
            bp1_mean_mapq: mean_mapq1,
            bp1_sr: tumor_sr,
            bp1_sp: tumor_sp,
            bp1_normal_dp: normal_dp1,
            bp1_normal_vd: normal_vd,
            bp1_normal_ref_fwd: normal_ref_fwd1,
            bp1_normal_ref_rev: normal_ref_rev1,
            bp1_normal_alt_fwd: if is_somatic { n_alt_fwd1 } else { 0 },
            bp1_normal_alt_rev: if is_somatic { n_alt_rev1 } else { 0 },
            bp1_normal_mean_qual: normal_mean_qual1,
            bp1_normal_mean_mapq: normal_mean_mapq1,
            bp1_normal_sr: if is_somatic { normal_sr } else { 0 },
            bp1_normal_sp: if is_somatic { normal_sp } else { 0 },
            bp1_qual: qual1,

            bp2_tid: cand.tid2,
            bp2_chrom: chrom2.to_string(),
            bp2_pos: bp2,
            bp2_ref: ref_base2,
            bp2_alt: alt2,
            bp2_orient: recip_orient,
            bp2_offtarget_mate: !bp1_in_bed,
            bp2_dp: dp2,
            bp2_vd: vd,
            bp2_ref_fwd: side2.raw_tumor_ref_fwd,
            bp2_ref_rev: side2.raw_tumor_ref_rev,
            bp2_alt_fwd: t_alt_fwd2,
            bp2_alt_rev: t_alt_rev2,
            bp2_mean_qual: mean_qual2,
            bp2_mean_mapq: mean_mapq2,
            bp2_sr: tumor_sr,
            bp2_sp: tumor_sp,
            bp2_normal_dp: normal_dp2,
            bp2_normal_vd: normal_vd,
            bp2_normal_ref_fwd: normal_ref_fwd2,
            bp2_normal_ref_rev: normal_ref_rev2,
            bp2_normal_alt_fwd: if is_somatic { n_alt_fwd2 } else { 0 },
            bp2_normal_alt_rev: if is_somatic { n_alt_rev2 } else { 0 },
            bp2_normal_mean_qual: normal_mean_qual2,
            bp2_normal_mean_mapq: normal_mean_mapq2,
            bp2_normal_sr: if is_somatic { normal_sr } else { 0 },
            bp2_normal_sp: if is_somatic { normal_sp } else { 0 },
            bp2_qual: qual2,

            imprecise,
            filter,
            status,
        })
    } else {
        Some(PendingBndEvent {
            bp1_tid: cand.tid2,
            bp1_chrom: chrom2.to_string(),
            bp1_pos: bp2,
            bp1_ref: ref_base2,
            bp1_alt: alt2,
            bp1_orient: recip_orient,
            bp1_offtarget_mate: !bp1_in_bed,
            bp1_dp: dp2,
            bp1_vd: vd,
            bp1_ref_fwd: side2.raw_tumor_ref_fwd,
            bp1_ref_rev: side2.raw_tumor_ref_rev,
            bp1_alt_fwd: t_alt_fwd2,
            bp1_alt_rev: t_alt_rev2,
            bp1_mean_qual: mean_qual2,
            bp1_mean_mapq: mean_mapq2,
            bp1_sr: tumor_sr,
            bp1_sp: tumor_sp,
            bp1_normal_dp: normal_dp2,
            bp1_normal_vd: normal_vd,
            bp1_normal_ref_fwd: normal_ref_fwd2,
            bp1_normal_ref_rev: normal_ref_rev2,
            bp1_normal_alt_fwd: if is_somatic { n_alt_fwd2 } else { 0 },
            bp1_normal_alt_rev: if is_somatic { n_alt_rev2 } else { 0 },
            bp1_normal_mean_qual: normal_mean_qual2,
            bp1_normal_mean_mapq: normal_mean_mapq2,
            bp1_normal_sr: if is_somatic { normal_sr } else { 0 },
            bp1_normal_sp: if is_somatic { normal_sp } else { 0 },
            bp1_qual: qual2,

            bp2_tid: cand.tid1,
            bp2_chrom: chrom1.to_string(),
            bp2_pos: bp1,
            bp2_ref: ref_base1,
            bp2_alt: alt1,
            bp2_orient: cand.orient,
            bp2_offtarget_mate: !bp2_in_bed,
            bp2_dp: dp1,
            bp2_vd: vd,
            bp2_ref_fwd: side1.raw_tumor_ref_fwd,
            bp2_ref_rev: side1.raw_tumor_ref_rev,
            bp2_alt_fwd: t_alt_fwd1,
            bp2_alt_rev: t_alt_rev1,
            bp2_mean_qual: mean_qual1,
            bp2_mean_mapq: mean_mapq1,
            bp2_sr: tumor_sr,
            bp2_sp: tumor_sp,
            bp2_normal_dp: normal_dp1,
            bp2_normal_vd: normal_vd,
            bp2_normal_ref_fwd: normal_ref_fwd1,
            bp2_normal_ref_rev: normal_ref_rev1,
            bp2_normal_alt_fwd: if is_somatic { n_alt_fwd1 } else { 0 },
            bp2_normal_alt_rev: if is_somatic { n_alt_rev1 } else { 0 },
            bp2_normal_mean_qual: normal_mean_qual1,
            bp2_normal_mean_mapq: normal_mean_mapq1,
            bp2_normal_sr: if is_somatic { normal_sr } else { 0 },
            bp2_normal_sp: if is_somatic { normal_sp } else { 0 },
            bp2_qual: qual1,

            imprecise,
            filter,
            status,
        })
    }
}

fn align_assembled_contig_to_insertion(
    ref_seq: &[u8],
    ref_start: Pos1,
    contig: &AssembledContig,
) -> Option<AlignedSvEvent> {
    let ev = align_anchored_contig_to_ref(
        ref_seq,
        ref_start,
        &contig.seq,
        contig.ref_anchor_left,
        contig.ref_anchor_right,
        &PASS2_ALIGN_CONFIG,
    )
    .or_else(|| align_contig_to_ref(ref_seq, ref_start, &contig.seq, &PASS2_ALIGN_CONFIG))?;

    let is_ins_like = match ev.kind {
        SvEventKind::Insertion | SvEventKind::TandemDuplication => ev.sv_len >= 30,
        SvEventKind::Complex => ev.alt_allele.len() > ev.ref_allele.len() && ev.sv_len >= 30,
        SvEventKind::Deletion | SvEventKind::Inversion => false,
    };
    is_ins_like.then_some(ev)
}

#[derive(Clone, Copy)]
struct RescuedCandidateMeta<'a> {
    qual_ascii: &'a [u8],
    is_unplaced_oea: bool,
}

#[allow(clippy::too_many_arguments)]
fn build_rescued_ins_from_scored_haplotypes(
    tid: u32,
    chrom: &str,
    pos: Pos1,
    ref_allele: Vec<u8>,
    alt_allele: Vec<u8>,
    sv_len: i32,
    imprecise: bool,
    ref_hap: &[u8],
    alt_hap: &[u8],
    score_reads: &[ScoreRead<'_>],
    metas: &[RescuedCandidateMeta<'_>],
    raw_tumor_dp_at_pos: u32,
    raw_tumor_ref_fwd: u32,
    raw_tumor_ref_rev: u32,
    raw_normal_dp_at_pos: u32,
    raw_normal_ref_fwd: u32,
    raw_normal_ref_rev: u32,
    score_cfg: &SvScoreConfig,
    is_somatic: bool,
    config: &Config,
) -> Option<Pass2RescuedIns> {
    let support = score_reads_against_haplotypes(ref_hap, alt_hap, score_reads, score_cfg)?;
    if !support.passes_margin_gate {
        return None;
    }

    let mut sr = 0u32;
    let mut sp = 0u32;
    let mut t_q_sum = 0.0f64;
    let mut t_q_cnt = 0u32;
    let mut normal_sr = 0u32;
    let mut normal_sp = 0u32;
    let mut n_alt_fwd = 0u32;
    let mut n_alt_rev = 0u32;
    let mut n_q_sum = 0.0f64;
    let mut n_mq_sum = 0u64;
    let mut n_cnt = 0u32;

    for (read, meta) in score_reads.iter().zip(metas.iter()) {
        let Some(sc) = score_single_read(ref_hap, alt_hap, read, score_cfg) else {
            continue;
        };
        if sc.class != ReadSupportClass::Alt {
            continue;
        }
        let rq = mean_read_phred(meta.qual_ascii);
        let eff_mq = if read.is_placed_oea {
            read.mate_mapq.unwrap_or(60)
        } else {
            read.mapq
        };
        if read.is_tumor {
            if meta.is_unplaced_oea {
                sp = sp.saturating_add(1);
            } else {
                sr = sr.saturating_add(1);
            }
            t_q_sum += rq;
            t_q_cnt = t_q_cnt.saturating_add(1);
        } else if is_somatic {
            if meta.is_unplaced_oea {
                normal_sp = normal_sp.saturating_add(1);
            } else {
                normal_sr = normal_sr.saturating_add(1);
            }
            if read.is_rev {
                n_alt_rev = n_alt_rev.saturating_add(1);
            } else {
                n_alt_fwd = n_alt_fwd.saturating_add(1);
            }
            n_q_sum += rq;
            n_mq_sum = n_mq_sum.saturating_add(u64::from(eff_mq));
            n_cnt = n_cnt.saturating_add(1);
        }
    }

    let vd = support.alt_vd;
    if vd == 0 {
        return None;
    }
    if sr.saturating_add(sp) != vd {
        sr = vd.saturating_sub(sp.min(vd));
    }
    let alt_fwd = support.alt_fwd;
    let alt_rev = vd.saturating_sub(alt_fwd);
    let dp = raw_tumor_dp_at_pos.max(
        raw_tumor_ref_fwd
            .saturating_add(raw_tumor_ref_rev)
            .saturating_add(vd),
    );
    let mean_qual = if t_q_cnt > 0 {
        t_q_sum / f64::from(t_q_cnt)
    } else {
        DEFAULT_MISSING_PHRED
    };
    let mean_mapq = support.mean_mapq;

    let normal_vd = if is_somatic {
        n_alt_fwd.saturating_add(n_alt_rev)
    } else {
        0
    };
    let normal_dp = if is_somatic {
        raw_normal_dp_at_pos.max(
            raw_normal_ref_fwd
                .saturating_add(raw_normal_ref_rev)
                .saturating_add(normal_vd),
        )
    } else {
        0
    };
    let normal_mean_qual = if is_somatic && n_cnt > 0 {
        n_q_sum / f64::from(n_cnt)
    } else {
        0.0
    };
    let normal_mean_mapq = if is_somatic && n_cnt > 0 {
        (n_mq_sum as f64) / f64::from(n_cnt)
    } else {
        0.0
    };

    let status = if !is_somatic {
        String::new()
    } else if normal_sp >= NORMAL_VETO_MIN_DP || normal_sr >= NORMAL_VETO_MIN_SR {
        "Germline".to_string()
    } else {
        let ptot = compute_somatic_fisher_p(dp, vd, normal_dp, normal_vd, config.fisher);
        let eff_pval = if config.vcf_pval.is_finite() && config.vcf_pval >= 0.0 {
            config.vcf_pval
        } else {
            0.05
        };
        if !imprecise && normal_vd == 0 && vd >= 3 && ptot <= eff_pval {
            "StrongSomatic".to_string()
        } else {
            "LikelySomatic".to_string()
        }
    };

    let fm = FilterInputMetrics {
        dp,
        vd,
        af: if dp == 0 {
            0.0
        } else {
            (f64::from(vd) / f64::from(dp)).clamp(0.0, 1.0)
        },
        mean_qual,
        mean_mapq,
        normal_dp,
        normal_vd,
        normal_af: if normal_dp == 0 {
            0.0
        } else {
            (f64::from(normal_vd) / f64::from(normal_dp)).clamp(0.0, 1.0)
        },
    };
    let filter = compute_atomic_vcf_filter(fm, None, &status, is_somatic, config);
    let qual = compute_vcf_qual(vd, mean_qual, config.compat.exact_binary_half_even);

    let (final_ref, final_alt, final_len, final_imprecise) =
        if imprecise || alt_allele.len() > MAX_CONTIG_LEN || (sv_len as usize) > MAX_CONTIG_LEN {
            let anchor = ref_allele.first().copied().map_or(b'N', normalize_vcf_base);
            (
                vec![anchor],
                b"<INS>".to_vec(),
                sv_len.max(SYMBOLIC_LARGE_INS_SVLEN),
                true,
            )
        } else {
            (ref_allele, alt_allele, sv_len, false)
        };

    Some(Pass2RescuedIns {
        tid,
        chrom: chrom.to_string(),
        pos,
        ref_allele: final_ref,
        alt_allele: final_alt,
        sv_len: final_len,
        imprecise: final_imprecise,
        dp,
        vd,
        ref_fwd: raw_tumor_ref_fwd,
        ref_rev: raw_tumor_ref_rev,
        alt_fwd,
        alt_rev,
        mean_qual,
        mean_mapq,
        sr,
        sp,
        normal_dp,
        normal_vd,
        normal_ref_fwd: if is_somatic { raw_normal_ref_fwd } else { 0 },
        normal_ref_rev: if is_somatic { raw_normal_ref_rev } else { 0 },
        normal_alt_fwd: if is_somatic { n_alt_fwd } else { 0 },
        normal_alt_rev: if is_somatic { n_alt_rev } else { 0 },
        normal_mean_qual,
        normal_mean_mapq,
        normal_sr: if is_somatic { normal_sr } else { 0 },
        normal_sp: if is_somatic { normal_sp } else { 0 },
        filter,
        status,
        qual,
    })
}

#[inline]
fn index_unplaced_by_qname(reads: Vec<UnplacedOeaRead>) -> BTreeMap<u64, Vec<UnplacedOeaRead>> {
    let mut map: BTreeMap<u64, Vec<UnplacedOeaRead>> = BTreeMap::new();
    for r in reads {
        map.entry(r.qname_hash).or_default().push(r);
    }
    map
}

#[inline]
fn is_near_existing_sv_pos(
    existing: Option<&Vec<Pos1>>,
    emitted: &[Pass2RescuedIns],
    tid: u32,
    pos: Pos1,
) -> bool {
    if existing.is_some_and(|ps| {
        ps.iter()
            .any(|p| p.0.abs_diff(pos.0) <= OEA_LOCAL_SV_DEDUP_RADIUS_BP)
    }) {
        return true;
    }
    emitted
        .iter()
        .any(|ins| ins.tid == tid && ins.pos.0.abs_diff(pos.0) <= OEA_LOCAL_SV_DEDUP_RADIUS_BP)
}

#[allow(clippy::too_many_arguments)]
fn rescue_eof_unplaced_oea_insertions(
    graph: &GlobalSvGraph,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    is_somatic: bool,
    contigs: &ContigTable,
    normalized_bed: &BTreeMap<u32, Vec<(u32, u32)>>,
    unrestricted_bed: bool,
    existing_local_sv_positions: &BTreeMap<u32, Vec<Pos1>>,
    reference: &mut Reference,
    sink_cfg: &SinkGuardConfig,
    config: &Config,
    windows_sunk: &mut usize,
    windows_refined: &mut usize,
) -> Result<Vec<Pass2RescuedIns>, VardictError> {
    if config.sv_mode != SvMode::Full || config.no_sv {
        return Ok(Vec::new());
    }
    let needed_hashes = graph.unplaced_qname_hashes();
    if needed_hashes.is_empty() {
        return Ok(Vec::new());
    }
    let loci = graph.collect_oea_ins_loci();
    if loci.is_empty() {
        return Ok(Vec::new());
    }

    let mut loci_by_tid: BTreeMap<u32, Vec<OeaInsLocus>> = BTreeMap::new();
    for locus in loci {
        if !contigs.contains_key(&locus.tid) {
            continue;
        }
        if !unrestricted_bed && !pos_in_bed_intervals(normalized_bed, locus.tid, locus.pos_est) {
            continue;
        }
        loci_by_tid.entry(locus.tid).or_default().push(locus);
    }
    if loci_by_tid.is_empty() {
        return Ok(Vec::new());
    }

    let budget = UnplacedScanBudget::default();
    let tumor_unplaced =
        query_unplaced_unmapped_bounded(tumor_bam_spec, needed_hashes, &budget, config)?;
    if tumor_unplaced.is_empty() {
        return Ok(Vec::new());
    }
    let tumor_unplaced_map = index_unplaced_by_qname(tumor_unplaced);

    let normal_unplaced_map = if is_somatic && !normal_bam_spec.is_empty() {
        let normal_unplaced =
            query_unplaced_unmapped_bounded(normal_bam_spec, needed_hashes, &budget, config)?;
        index_unplaced_by_qname(normal_unplaced)
    } else {
        BTreeMap::new()
    };

    let asm_cfg: SvAssemblerConfig = DEFAULT_SV_ASSEMBLER_CONFIG;
    let score_cfg = SvScoreConfig {
        min_score_margin: PASS2_MIN_SCORE_MARGIN,
        min_alt_reads: 2,
        min_mean_mapq: 10.0,
        rescue_reverse_complement_oea: true,
        ..DEFAULT_SV_SCORE_CONFIG
    };

    let mut rescued: Vec<Pass2RescuedIns> = Vec::new();

    for (tid, tid_loci) in loci_by_tid {
        let Some((chrom, chr_len)) = contigs.get(&tid) else {
            continue;
        };
        if reference.loaded_regions.iter().any(|lr| lr.chr != *chrom) {
            *reference = Reference::new();
        }
        let _pin_t = pin_cram_contig_for_spec(tumor_bam_spec, chrom, config);
        let _pin_n = (is_somatic && !normal_bam_spec.is_empty())
            .then(|| pin_cram_contig_for_spec(normal_bam_spec, chrom, config));

        for locus in tid_loci {
            let raw_lo = locus
                .window_start
                .0
                .min(locus.pos_est.0)
                .saturating_sub(PASS2_WINDOW_FLANK_BP)
                .max(1);
            let unclamped_hi = locus
                .window_end
                .0
                .max(locus.pos_est.0)
                .saturating_add(PASS2_WINDOW_FLANK_BP);
            let mut win_lo = raw_lo;
            let mut win_hi = if *chr_len > 0 {
                unclamped_hi.min(*chr_len).max(win_lo)
            } else {
                unclamped_hi.max(win_lo)
            };
            if win_hi.saturating_sub(win_lo) > MAX_OEA_WINDOW_SPAN_BP {
                let half = MAX_OEA_WINDOW_SPAN_BP / 2;
                win_lo = locus.pos_est.0.saturating_sub(half).max(1);
                win_hi = win_lo.saturating_add(MAX_OEA_WINDOW_SPAN_BP);
                if *chr_len > 0 {
                    win_hi = win_hi.min(*chr_len).max(win_lo);
                }
            }
            let win_start = Pos1(win_lo);
            let win_end = Pos1(win_hi);

            if window_trips_crai_sink(tumor_bam_spec, chrom, win_start, win_end, sink_cfg, config)
                || (is_somatic
                    && !normal_bam_spec.is_empty()
                    && window_trips_crai_sink(
                        normal_bam_spec,
                        chrom,
                        win_start,
                        win_end,
                        sink_cfg,
                        config,
                    ))
            {
                *windows_sunk = windows_sunk.saturating_add(1);
                continue;
            }

            let ref_lo = locus.pos_est.0.saturating_sub(OEA_ASM_REF_FLANK_BP).max(1);
            let ref_hi = locus.pos_est.0.saturating_add(OEA_ASM_REF_FLANK_BP);
            let Some((ref_seq, ref_start)) =
                load_pinned_reference_window(reference, chrom, *chr_len, ref_lo, ref_hi, config)?
            else {
                continue;
            };

            let tumor_records = fetch_window_records_bounded(
                tumor_bam_spec,
                chrom,
                win_start,
                win_end,
                true,
                config,
            )?;
            let normal_records = if is_somatic && !normal_bam_spec.is_empty() {
                fetch_window_records_bounded(
                    normal_bam_spec,
                    chrom,
                    win_start,
                    win_end,
                    true,
                    config,
                )?
            } else {
                Vec::new()
            };
            *windows_refined = windows_refined.saturating_add(1);

            // Pair OEA anchors in `[win_start, win_end]` with their EOF `*` unplaced mates.
            let mut paired_tumor_unplaced: Vec<(&UnplacedOeaRead, u8)> = Vec::new();
            let mut seen_t_unplaced: BTreeSet<(u64, u16)> = BTreeSet::new();
            for rec in &tumor_records {
                if (rec.flags & SAM_FLAG_UNMAPPED) != 0
                    || (rec.flags & SAM_FLAG_PAIRED) == 0
                    || (rec.flags & SAM_FLAG_MATE_UNMAPPED) == 0
                    || rec.name.is_empty()
                {
                    continue;
                }
                let qh = qname_hash(&rec.name);
                let anchor_mq = sanitize_mapq(rec.mapping_quality);
                let anchor_mate_bits = rec.flags & 0x00C0;
                if let Some(mates) = tumor_unplaced_map.get(&qh) {
                    for u in mates {
                        let u_bits = u.flags & 0x00C0;
                        if anchor_mate_bits != 0 && u_bits != 0 && u_bits == anchor_mate_bits {
                            continue;
                        }
                        if seen_t_unplaced.insert((u.qname_hash, u_bits)) {
                            paired_tumor_unplaced.push((u, anchor_mq));
                        }
                    }
                }
            }
            if paired_tumor_unplaced.is_empty() {
                continue;
            }

            let mut paired_normal_unplaced: Vec<(&UnplacedOeaRead, u8)> = Vec::new();
            let mut seen_n_unplaced: BTreeSet<(u64, u16)> = BTreeSet::new();
            for rec in &normal_records {
                if (rec.flags & SAM_FLAG_UNMAPPED) != 0
                    || (rec.flags & SAM_FLAG_PAIRED) == 0
                    || (rec.flags & SAM_FLAG_MATE_UNMAPPED) == 0
                    || rec.name.is_empty()
                {
                    continue;
                }
                let qh = qname_hash(&rec.name);
                let anchor_mq = sanitize_mapq(rec.mapping_quality);
                let anchor_mate_bits = rec.flags & 0x00C0;
                if let Some(mates) = normal_unplaced_map.get(&qh) {
                    for u in mates {
                        let u_bits = u.flags & 0x00C0;
                        if anchor_mate_bits != 0 && u_bits != 0 && u_bits == anchor_mate_bits {
                            continue;
                        }
                        if seen_n_unplaced.insert((u.qname_hash, u_bits)) {
                            paired_normal_unplaced.push((u, anchor_mq));
                        }
                    }
                }
            }

            let mut asm_reads: Vec<AsmRead<'_>> = Vec::with_capacity(
                tumor_records
                    .len()
                    .saturating_add(normal_records.len())
                    .saturating_add(paired_tumor_unplaced.len())
                    .saturating_add(paired_normal_unplaced.len()),
            );
            let mut score_reads: Vec<ScoreRead<'_>> = Vec::with_capacity(asm_reads.capacity());
            let mut metas: Vec<RescuedCandidateMeta<'_>> = Vec::with_capacity(asm_reads.capacity());

            for rec in &tumor_records {
                let is_oea = (rec.flags & SAM_FLAG_UNMAPPED) != 0;
                let mq = if is_oea {
                    0
                } else {
                    sanitize_mapq(rec.mapping_quality)
                };
                let is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
                asm_reads.push(AsmRead::new(
                    &rec.sequence,
                    QualSlice::Phred33(&rec.quality_scores),
                    true,
                    is_oea,
                ));
                let mut sr = ScoreRead::tumor(
                    &rec.sequence,
                    QualSlice::Phred33(&rec.quality_scores),
                    is_rev,
                    mq,
                );
                if is_oea {
                    sr = sr.with_placed_oea(true, rec.mq.filter(|&m| m != u8::MAX));
                }
                score_reads.push(sr);
                metas.push(RescuedCandidateMeta {
                    qual_ascii: &rec.quality_scores,
                    is_unplaced_oea: false,
                });
            }
            for &(u, anchor_mq) in &paired_tumor_unplaced {
                asm_reads.push(AsmRead::tumor_oea(&u.seq, QualSlice::Phred33(&u.qual)));
                score_reads.push(
                    ScoreRead::tumor(
                        &u.seq,
                        QualSlice::Phred33(&u.qual),
                        (u.flags & SAM_FLAG_REVERSE) != 0,
                        0,
                    )
                    .with_placed_oea(true, Some(anchor_mq)),
                );
                metas.push(RescuedCandidateMeta {
                    qual_ascii: &u.qual,
                    is_unplaced_oea: true,
                });
            }
            for rec in &normal_records {
                let is_oea = (rec.flags & SAM_FLAG_UNMAPPED) != 0;
                let mq = if is_oea {
                    0
                } else {
                    sanitize_mapq(rec.mapping_quality)
                };
                let is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
                asm_reads.push(AsmRead::new(
                    &rec.sequence,
                    QualSlice::Phred33(&rec.quality_scores),
                    false,
                    is_oea,
                ));
                let mut sr = ScoreRead::normal(
                    &rec.sequence,
                    QualSlice::Phred33(&rec.quality_scores),
                    is_rev,
                    mq,
                );
                if is_oea {
                    sr = sr.with_placed_oea(true, rec.mq.filter(|&m| m != u8::MAX));
                }
                score_reads.push(sr);
                metas.push(RescuedCandidateMeta {
                    qual_ascii: &rec.quality_scores,
                    is_unplaced_oea: false,
                });
            }
            for &(u, anchor_mq) in &paired_normal_unplaced {
                asm_reads.push(AsmRead::normal_oea(&u.seq, QualSlice::Phred33(&u.qual)));
                score_reads.push(
                    ScoreRead::normal(
                        &u.seq,
                        QualSlice::Phred33(&u.qual),
                        (u.flags & SAM_FLAG_REVERSE) != 0,
                        0,
                    )
                    .with_placed_oea(true, Some(anchor_mq)),
                );
                metas.push(RescuedCandidateMeta {
                    qual_ascii: &u.qual,
                    is_unplaced_oea: true,
                });
            }

            let compute_local_depth = |records: &[SamRecord],
                                       target_pos: Pos1|
             -> (u32, u32, u32) {
                let mut dp_cnt = 0u32;
                let mut rf = 0u32;
                let mut rr = 0u32;
                let mut seen_q: BTreeSet<u64> = BTreeSet::new();
                for rec in records {
                    if (rec.flags & (SAM_FLAG_UNMAPPED | SAM_FLAG_SUPPLEMENTARY)) != 0 {
                        continue;
                    }
                    let Some(s) = rec.alignment_start else {
                        continue;
                    };
                    let Some(g) = parse_cigar_ops_geom(&rec.cigar) else {
                        continue;
                    };
                    let e = s.0.saturating_add(g.r_aln.saturating_sub(1));
                    if s.0 <= target_pos.0
                        && target_pos.0 <= e
                        && seen_q.insert(qname_hash(&rec.name))
                    {
                        dp_cnt = dp_cnt.saturating_add(1);
                        let clipped_near = (g.lead_total >= MIN_SA_CLIP_BP
                            && s.0.abs_diff(target_pos.0) <= 4)
                            || (g.trail_total >= MIN_SA_CLIP_BP && e.abs_diff(target_pos.0) <= 4);
                        if !clipped_near {
                            if (rec.flags & SAM_FLAG_REVERSE) != 0 {
                                rr = rr.saturating_add(1);
                            } else {
                                rf = rf.saturating_add(1);
                            }
                        }
                    }
                }
                (dp_cnt, rf, rr)
            };

            let mut contigs_out =
                assemble_local_contigs(&ref_seq, ref_start, &asm_reads, &asm_cfg)?;
            if contigs_out.is_empty() {
                contigs_out = assemble_local_contigs_at_k(
                    &ref_seq,
                    ref_start,
                    &asm_reads,
                    FALLBACK_SHORT_CLIP_K,
                    &asm_cfg,
                )?;
            }

            let mut best_rescued: Option<(u32, i32, Pass2RescuedIns)> = None;
            for contig in &contigs_out {
                let Some(ev) = align_assembled_contig_to_insertion(&ref_seq, ref_start, contig)
                else {
                    continue;
                };
                if !unrestricted_bed && !pos_in_bed_intervals(normalized_bed, tid, ev.pos) {
                    continue;
                }
                if is_near_existing_sv_pos(
                    existing_local_sv_positions.get(&tid),
                    &rescued,
                    tid,
                    ev.pos,
                ) {
                    continue;
                }
                let Some((ref_hap, alt_hap)) = build_haplotype_pair(
                    &ref_seq,
                    ref_start,
                    ev.pos,
                    &ev.ref_allele,
                    &ev.alt_allele,
                    DEFAULT_HAPLOTYPE_FLANK_BP,
                ) else {
                    continue;
                };
                let (t_dp, t_rf, t_rr) = compute_local_depth(&tumor_records, ev.pos);
                let (n_dp, n_rf, n_rr) = compute_local_depth(&normal_records, ev.pos);
                let Some(cand_ins) = build_rescued_ins_from_scored_haplotypes(
                    tid,
                    chrom,
                    ev.pos,
                    ev.ref_allele,
                    ev.alt_allele,
                    ev.sv_len,
                    false,
                    &ref_hap,
                    &alt_hap,
                    &score_reads,
                    &metas,
                    t_dp,
                    t_rf,
                    t_rr,
                    n_dp,
                    n_rf,
                    n_rr,
                    &score_cfg,
                    is_somatic,
                    config,
                ) else {
                    continue;
                };
                let key = (cand_ins.vd, cand_ins.sv_len);
                let replace = match &best_rescued {
                    None => true,
                    Some((b_vd, b_len, _)) => key > (*b_vd, *b_len),
                };
                if replace {
                    best_rescued = Some((cand_ins.vd, cand_ins.sv_len, cand_ins));
                }
            }

            if let Some((_, _, winner)) = best_rescued {
                rescued.push(winner);
                continue;
            }

            // Fallback for unbridged large novel insertions (`> MAX_CONTIG_LEN` = `4,096 bp`):
            // Requires bilateral convergent OEA support (`locus.is_bilateral`, `max_mapq >= 20`)
            // and either a haplotype-verified novel breakend overhang OR `>= 4` paired unplaced
            // novel mates that demonstrably fail to align to `ref_seq` (`< 50%` match ceiling).
            if locus.is_bilateral
                && locus.max_mapq >= 20
                && !is_near_existing_sv_pos(
                    existing_local_sv_positions.get(&tid),
                    &rescued,
                    tid,
                    locus.pos_est,
                )
            {
                let mut novel_unplaced_mates = 0u32;
                let mut u_q_sum = 0.0f64;
                let mut u_mq_sum = 0u64;
                let mut u_fwd = 0u32;
                let mut u_rev = 0u32;

                for &(u, anchor_mq) in &paired_tumor_unplaced {
                    if anchor_mq < 20 || u.seq.len() < 30 {
                        continue;
                    }
                    let probe_sr = ScoreRead::tumor(
                        &u.seq,
                        QualSlice::Phred33(&u.qual),
                        (u.flags & SAM_FLAG_REVERSE) != 0,
                        0,
                    )
                    .with_placed_oea(true, Some(anchor_mq));
                    let max_possible = i64::try_from(u.seq.len())
                        .unwrap_or(0)
                        .saturating_mul(i64::from(score_cfg.scoring.match_score));
                    let ref_only = score_single_read(&ref_seq, &ref_seq, &probe_sr, &score_cfg)
                        .map_or(0, |s| s.ref_score);
                    if max_possible > 0 && i64::from(ref_only).saturating_mul(2) < max_possible {
                        novel_unplaced_mates = novel_unplaced_mates.saturating_add(1);
                        u_q_sum += mean_read_phred(&u.qual);
                        u_mq_sum = u_mq_sum.saturating_add(u64::from(anchor_mq));
                        if (u.flags & SAM_FLAG_REVERSE) != 0 {
                            u_rev = u_rev.saturating_add(1);
                        } else {
                            u_fwd = u_fwd.saturating_add(1);
                        }
                    }
                }

                if novel_unplaced_mates >= MIN_IMPRECISE_DP_SUPPORT {
                    let mut normal_novel_mates = 0u32;
                    let mut n_fwd = 0u32;
                    let mut n_rev = 0u32;
                    let mut n_q_sum = 0.0f64;
                    let mut n_mq_sum = 0u64;
                    for &(u, anchor_mq) in &paired_normal_unplaced {
                        if u.seq.len() < 30 {
                            continue;
                        }
                        let probe_sr = ScoreRead::normal(
                            &u.seq,
                            QualSlice::Phred33(&u.qual),
                            (u.flags & SAM_FLAG_REVERSE) != 0,
                            0,
                        )
                        .with_placed_oea(true, Some(anchor_mq));
                        let max_possible = i64::try_from(u.seq.len())
                            .unwrap_or(0)
                            .saturating_mul(i64::from(score_cfg.scoring.match_score));
                        let ref_only = score_single_read(&ref_seq, &ref_seq, &probe_sr, &score_cfg)
                            .map_or(0, |s| s.ref_score);
                        if max_possible > 0 && i64::from(ref_only).saturating_mul(2) < max_possible
                        {
                            normal_novel_mates = normal_novel_mates.saturating_add(1);
                            n_q_sum += mean_read_phred(&u.qual);
                            n_mq_sum = n_mq_sum.saturating_add(u64::from(anchor_mq));
                            if (u.flags & SAM_FLAG_REVERSE) != 0 {
                                n_rev = n_rev.saturating_add(1);
                            } else {
                                n_fwd = n_fwd.saturating_add(1);
                            }
                        }
                    }

                    let (t_dp_raw, t_rf, t_rr) = compute_local_depth(&tumor_records, locus.pos_est);
                    let (n_dp_raw, n_rf, n_rr) =
                        compute_local_depth(&normal_records, locus.pos_est);
                    let vd = novel_unplaced_mates;
                    let dp = t_dp_raw.max(t_rf.saturating_add(t_rr).saturating_add(vd));
                    let mean_qual = u_q_sum / f64::from(vd);
                    let mean_mapq = (u_mq_sum as f64) / f64::from(vd);
                    let normal_vd = if is_somatic { normal_novel_mates } else { 0 };
                    let normal_dp = if is_somatic {
                        n_dp_raw.max(n_rf.saturating_add(n_rr).saturating_add(normal_vd))
                    } else {
                        0
                    };
                    let normal_mean_qual = if is_somatic && normal_vd > 0 {
                        n_q_sum / f64::from(normal_vd)
                    } else {
                        0.0
                    };
                    let normal_mean_mapq = if is_somatic && normal_vd > 0 {
                        (n_mq_sum as f64) / f64::from(normal_vd)
                    } else {
                        0.0
                    };

                    let status = if !is_somatic {
                        String::new()
                    } else if normal_vd >= NORMAL_VETO_MIN_DP
                        || locus.normal_total_count() >= NORMAL_VETO_MIN_DP
                    {
                        "Germline".to_string()
                    } else {
                        "LikelySomatic".to_string()
                    };
                    let fm = FilterInputMetrics {
                        dp,
                        vd,
                        af: if dp == 0 {
                            0.0
                        } else {
                            (f64::from(vd) / f64::from(dp)).clamp(0.0, 1.0)
                        },
                        mean_qual,
                        mean_mapq,
                        normal_dp,
                        normal_vd,
                        normal_af: if normal_dp == 0 {
                            0.0
                        } else {
                            (f64::from(normal_vd) / f64::from(normal_dp)).clamp(0.0, 1.0)
                        },
                    };
                    let filter = compute_atomic_vcf_filter(fm, None, &status, is_somatic, config);
                    let qual =
                        compute_vcf_qual(vd, mean_qual, config.compat.exact_binary_half_even);
                    let anchor = ref_base_in_slice(&ref_seq, ref_start, locus.pos_est);

                    rescued.push(Pass2RescuedIns {
                        tid,
                        chrom: chrom.clone(),
                        pos: locus.pos_est,
                        ref_allele: vec![anchor],
                        alt_allele: b"<INS>".to_vec(),
                        sv_len: SYMBOLIC_LARGE_INS_SVLEN,
                        imprecise: true,
                        dp,
                        vd,
                        ref_fwd: t_rf,
                        ref_rev: t_rr,
                        alt_fwd: u_fwd,
                        alt_rev: u_rev,
                        mean_qual,
                        mean_mapq,
                        sr: 0,
                        sp: vd,
                        normal_dp,
                        normal_vd,
                        normal_ref_fwd: if is_somatic { n_rf } else { 0 },
                        normal_ref_rev: if is_somatic { n_rr } else { 0 },
                        normal_alt_fwd: if is_somatic { n_fwd } else { 0 },
                        normal_alt_rev: if is_somatic { n_rev } else { 0 },
                        normal_mean_qual,
                        normal_mean_mapq,
                        normal_sr: 0,
                        normal_sp: normal_vd,
                        filter,
                        status,
                        qual,
                    });
                }
            }
        }
    }

    rescued.sort_by_key(|r| (r.tid, r.pos));
    Ok(rescued)
}

#[allow(clippy::too_many_arguments)]
fn run_pass2_impl(
    graph: &GlobalSvGraph,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    is_somatic: bool,
    contigs: &ContigTable,
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<Pos1>>,
    reference: &mut Reference,
    config: &Config,
) -> Result<Pass2Output, VardictError> {
    if config.no_sv || !config.sv_mode.is_graph_enabled() {
        return Ok(Pass2Output::default());
    }

    let unrestricted_bed = bed_intervals.is_empty();
    let normalized_bed: BTreeMap<u32, Vec<(u32, u32)>> = if unrestricted_bed {
        BTreeMap::new()
    } else {
        bed_intervals
            .iter()
            .map(|(&tid, ivs)| (tid, normalize_bed_intervals(ivs)))
            .collect()
    };

    let candidates = graph.finalize_clusters(&normalized_bed);
    let cluster_radius = if graph.tlen_hist().total_observations() == 0 {
        DEFAULT_FALLBACK_MAX_NORMAL_TLEN
    } else {
        graph.cluster_radius()
    };
    let sink_cfg = SinkGuardConfig::default();

    let mut windows_sunk = 0usize;
    let mut windows_refined = 0usize;
    let mut retained_byte_budget = 0usize;

    // Group candidates for Wave A by `tid1` ascending (pinning contig `tid1` once per group).
    let mut wave_a_by_tid1: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (idx, cand) in candidates.iter().enumerate() {
        if !unrestricted_bed && !cand.bp1_in_bed && !cand.bp2_in_bed {
            continue;
        }
        if contigs.contains_key(&cand.tid1) && contigs.contains_key(&cand.tid2) {
            wave_a_by_tid1.entry(cand.tid1).or_default().push(idx);
        }
    }

    let mut side1_evidence: Vec<Option<SideWindowEvidence>> = vec![None; candidates.len()];

    for (tid1, indices) in wave_a_by_tid1 {
        let Some((chrom1, chr1_len)) = contigs.get(&tid1) else {
            continue;
        };
        if reference.loaded_regions.iter().any(|lr| lr.chr != *chrom1) {
            *reference = Reference::new();
        }
        let _pin_t = pin_cram_contig_for_spec(tumor_bam_spec, chrom1, config);
        let _pin_n = (is_somatic && !normal_bam_spec.is_empty())
            .then(|| pin_cram_contig_for_spec(normal_bam_spec, chrom1, config));

        for idx in indices {
            let Some(cand) = candidates.get(idx) else {
                continue;
            };
            let Some((chrom2, _)) = contigs.get(&cand.tid2) else {
                continue;
            };
            let win_lo = cand.bp1_est.0.saturating_sub(PASS2_WINDOW_FLANK_BP).max(1);
            let unclamped_hi = cand.bp1_est.0.saturating_add(PASS2_WINDOW_FLANK_BP);
            let win_hi = if *chr1_len > 0 {
                unclamped_hi.min(*chr1_len).max(win_lo)
            } else {
                unclamped_hi.max(win_lo)
            };
            let win_start = Pos1(win_lo);
            let win_end = Pos1(win_hi);

            if window_trips_crai_sink(
                tumor_bam_spec,
                chrom1,
                win_start,
                win_end,
                &sink_cfg,
                config,
            ) || (is_somatic
                && !normal_bam_spec.is_empty()
                && window_trips_crai_sink(
                    normal_bam_spec,
                    chrom1,
                    win_start,
                    win_end,
                    &sink_cfg,
                    config,
                ))
            {
                windows_sunk = windows_sunk.saturating_add(1);
                continue;
            }

            let Some((ref_seq, ref_start)) =
                load_pinned_reference_window(reference, chrom1, *chr1_len, win_lo, win_hi, config)?
            else {
                continue;
            };

            let tumor_records = fetch_window_records_bounded(
                tumor_bam_spec,
                chrom1,
                win_start,
                win_end,
                false,
                config,
            )?;
            let normal_records = if is_somatic && !normal_bam_spec.is_empty() {
                fetch_window_records_bounded(
                    normal_bam_spec,
                    chrom1,
                    win_start,
                    win_end,
                    false,
                    config,
                )?
            } else {
                Vec::new()
            };
            windows_refined = windows_refined.saturating_add(1);

            let ev1 = analyze_side_window(
                true,
                cand,
                chrom1,
                chrom2,
                ref_seq,
                ref_start,
                &tumor_records,
                &normal_records,
                cluster_radius,
                &mut retained_byte_budget,
            );
            if let Some(slot) = side1_evidence.get_mut(idx) {
                *slot = Some(ev1);
            }
        }
    }

    // Group surviving candidates for Wave B by `tid2` ascending (pinning contig `tid2` once per group).
    let mut wave_b_by_tid2: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (idx, cand) in candidates.iter().enumerate() {
        if side1_evidence.get(idx).and_then(Option::as_ref).is_some() {
            wave_b_by_tid2.entry(cand.tid2).or_default().push(idx);
        }
    }

    let mut deduped_events: BTreeMap<(u32, Pos1, u32, Pos1, u8), PendingBndEvent> = BTreeMap::new();

    for (tid2, indices) in wave_b_by_tid2 {
        let Some((chrom2, chr2_len)) = contigs.get(&tid2) else {
            continue;
        };
        if reference.loaded_regions.iter().any(|lr| lr.chr != *chrom2) {
            *reference = Reference::new();
        }
        let _pin_t = pin_cram_contig_for_spec(tumor_bam_spec, chrom2, config);
        let _pin_n = (is_somatic && !normal_bam_spec.is_empty())
            .then(|| pin_cram_contig_for_spec(normal_bam_spec, chrom2, config));

        for idx in indices {
            let Some(cand) = candidates.get(idx) else {
                continue;
            };
            let Some((chrom1, _)) = contigs.get(&cand.tid1) else {
                continue;
            };
            let Some(ev1) = side1_evidence.get_mut(idx).and_then(Option::take) else {
                continue;
            };
            for r in &ev1.retained_reads {
                retained_byte_budget = retained_byte_budget.saturating_sub(r.approx_bytes());
            }

            let win_lo = cand.bp2_est.0.saturating_sub(PASS2_WINDOW_FLANK_BP).max(1);
            let unclamped_hi = cand.bp2_est.0.saturating_add(PASS2_WINDOW_FLANK_BP);
            let win_hi = if *chr2_len > 0 {
                unclamped_hi.min(*chr2_len).max(win_lo)
            } else {
                unclamped_hi.max(win_lo)
            };
            let win_start = Pos1(win_lo);
            let win_end = Pos1(win_hi);

            if window_trips_crai_sink(
                tumor_bam_spec,
                chrom2,
                win_start,
                win_end,
                &sink_cfg,
                config,
            ) || (is_somatic
                && !normal_bam_spec.is_empty()
                && window_trips_crai_sink(
                    normal_bam_spec,
                    chrom2,
                    win_start,
                    win_end,
                    &sink_cfg,
                    config,
                ))
            {
                windows_sunk = windows_sunk.saturating_add(1);
                continue;
            }

            let Some((ref_seq2, ref_start2)) =
                load_pinned_reference_window(reference, chrom2, *chr2_len, win_lo, win_hi, config)?
            else {
                continue;
            };

            let tumor_records2 = fetch_window_records_bounded(
                tumor_bam_spec,
                chrom2,
                win_start,
                win_end,
                false,
                config,
            )?;
            let normal_records2 = if is_somatic && !normal_bam_spec.is_empty() {
                fetch_window_records_bounded(
                    normal_bam_spec,
                    chrom2,
                    win_start,
                    win_end,
                    false,
                    config,
                )?
            } else {
                Vec::new()
            };
            windows_refined = windows_refined.saturating_add(1);

            let mut local_side2_budget = 0usize;
            let ev2 = analyze_side_window(
                false,
                cand,
                chrom1,
                chrom2,
                ref_seq2,
                ref_start2,
                &tumor_records2,
                &normal_records2,
                cluster_radius,
                &mut local_side2_budget,
            );

            if let Some(pending) = evaluate_and_build_bnd_event(
                cand,
                chrom1,
                chrom2,
                &ev1,
                &ev2,
                &normalized_bed,
                unrestricted_bed,
                is_somatic,
                config,
            ) {
                let key = (
                    pending.bp1_tid,
                    pending.bp1_pos,
                    pending.bp2_tid,
                    pending.bp2_pos,
                    pending.bp1_orient.orient_bits(),
                );
                match deduped_events.get(&key) {
                    None => {
                        deduped_events.insert(key, pending);
                    }
                    Some(existing) => {
                        let better = (!pending.imprecise, pending.bp1_vd, pending.bp1_sr)
                            > (!existing.imprecise, existing.bp1_vd, existing.bp1_sr);
                        if better {
                            deduped_events.insert(key, pending);
                        }
                    }
                }
            }
        }
    }

    let bnd_pairs: Vec<Pass2BndPair> = deduped_events
        .into_values()
        .enumerate()
        .map(|(i, ev)| ev.into_pair(i.saturating_add(1)))
        .collect();

    let rescued_ins = rescue_eof_unplaced_oea_insertions(
        graph,
        tumor_bam_spec,
        normal_bam_spec,
        is_somatic,
        contigs,
        &normalized_bed,
        unrestricted_bed,
        existing_local_sv_positions,
        reference,
        &sink_cfg,
        config,
        &mut windows_sunk,
        &mut windows_refined,
    )?;

    if !config.reference.is_empty() {
        *reference = Reference::new();
    }

    Ok(Pass2Output {
        bnd_pairs,
        rescued_ins,
        windows_sunk,
        windows_refined,
    })
}

/// Runs single-sample Pass 2 single-contig-pinned Wave A + Wave B `BND` refinement and
/// (when `config.sv_mode == SvMode::Full`) bounded EOF `*` unplaced-OEA `<INS>` rescue.
///
/// # Errors
/// Returns [`VardictError`] if alignment, CRAM/BAM index, or reference FASTA I/O fails.
pub fn run_pass2_single(
    graph: &GlobalSvGraph,
    bam_spec: &str,
    contigs: &ContigTable,
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<Pos1>>,
    reference: &mut Reference,
    config: &Config,
) -> Result<Pass2Output, VardictError> {
    run_pass2_impl(
        graph,
        bam_spec,
        "",
        false,
        contigs,
        bed_intervals,
        existing_local_sv_positions,
        reference,
        config,
    )
}

/// Runs paired Tumor+Normal somatic Pass 2 single-contig-pinned Wave A + Wave B `BND` refinement
/// (with matched-normal germline veto and atomic paired `FILTER`) and (when
/// `config.sv_mode == SvMode::Full`) bounded EOF `*` unplaced-OEA `<INS>` rescue.
///
/// # Errors
/// Returns [`VardictError`] if alignment, CRAM/BAM index, or reference FASTA I/O fails.
#[allow(clippy::too_many_arguments)]
pub fn run_pass2_somatic(
    graph: &GlobalSvGraph,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    contigs: &ContigTable,
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<Pos1>>,
    reference: &mut Reference,
    config: &Config,
) -> Result<Pass2Output, VardictError> {
    run_pass2_impl(
        graph,
        tumor_bam_spec,
        normal_bam_spec,
        true,
        contigs,
        bed_intervals,
        existing_local_sv_positions,
        reference,
        config,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::ConsensusBaseScratch;
    use crate::config::COMPAT_OFF;
    use crate::sv_graph::TileSvSketch;
    use noodles::core::Position;
    use noodles::sam::alignment::io::Write as _;
    use noodles::sam::alignment::record::cigar::Op as CigarOp;
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record::{Flags, MappingQuality};
    use noodles::sam::alignment::record_buf::data::field::Value as AuxValue;
    use noodles::sam::alignment::record_buf::{Cigar, Data, QualityScores, RecordBuf, Sequence};
    use noodles::sam::header::record::value::{
        map::ReferenceSequence as RefSeqMap, Map as HeaderMap,
    };

    // Verbatim GIABv3 reference slices from `scratch/m0/m0_bnd_ont.json` (`HG008-T/N` training cohort):
    const HG008_SV1_CHR1_201: &[u8] = b"TGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGCTTCTTAATATATTCTGGTTATTAATTCCTTGCTATTTTGGACATCTGATCTCCAGAACTATAGGATAATAAATTTGTGTTAAGTCACTGAGTTTGTGAT";
    const HG008_SV1_CHR5_201: &[u8] = b"GCGTTAATATTTCAATACATTTTCACTATACCAATTTCCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAATGACCTTTAAAAGATACCACAAACATGAGAACATTCCTAAGTCCATGCCAGGATTTCTGAATCCAATTCTGATACGAGAAGTTTAAGAAATTTCTTGACCA";
    const HG008_SV8_CHR2_BP1_201: &[u8] = b"TCCATGATTAATGAGGATACCCTAATCCAGTAGTTTCCTGTTACTCAGTTGGCTTGAGAAGACTTAGCTCAAGAGCAGCTAAAATGAAGATATTTGACTCCATTTTGGGAGATTCTGACTTCATGTACCTCTGGTGGCACCTTAAAATCTCTGTCATAACAAGCTTCCTACTTATTTCTGATATTCTCCCATGTTTGAATT";
    const HG008_SV8_CHR2_BP2_201: &[u8] = b"GGCCTTCCAACTCTTCTGCAATCTCCTTGGCCTCTATTAGACCTTTCCACTTCACAGAGTCAATACCTGTTTTCAGGGGCAGAAAATCCATGTTTGAGGCTTGTAAGAGACAGAAAAAAAAAAAACAGTGTTTTGCCACACACTCTCCATAGCACACATTACCTCTAGTCACCAAAACGTATGCGGTATGATTTTCCCTCA";
    const HG008_SV26_CHR3_201: &[u8] = b"TGTTATTCTGTCCTCTTTACAGGTTAATGGGGATTACAGATTGAAACTACGCACGTGTTTTTGTGTTTCCATTTTCAGGTTGCTTTCCTGAGGTGGTACTTAACCTCCAATTAGAGAATGCCGCCACTAGGTGGCGGGGTGGTGACTTGGTTCCAAGAGGCTACAGTTGGTGGGACCAAGAAAGGGAGGGTTATGGGTCCC";
    const HG008_SV26_CHR11_201: &[u8] = b"AGTAGAGACAGAGTTTCTCCATGTTGGTCAGGCTAGTCTCAAACTCCTGACCTCAGGTGATCCACCTGCCTTGGCCTCCCAAAATGCTGGGATTACAGGCATGAGCCGCCGCACCTGGCCTCAAAAGTTTAATTGTAACGTGTCTTGGTGTGACTCCTTCTCTCTCTTAATTTTAATATTTAATTTAATTTTATTTATTTA";
    const HG008_SV54_CHR6_201: &[u8] = b"CTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACTGCTCCTAGCCAGAGATCATACTTTTCTGAACCTCCAAAAGGAACATGTGGTCTGACAAAAGGATGTTTTCTAGTTTATGAATGTATTTAGATGAAAACTCTTATTAAGGTATAAAAACTTAATCATAATTAGTTGTACATTTAATGAATCTGCTTTAAGGAAAGTG";
    const HG008_SV54_CHR11_201: &[u8] = b"CCATCTCAGCTCACTGCCACCTCTGCCTCCTGGGTGCAAGTGATTCTTGTGCCTCAGCCTCCCCAGTAGCTGGGATTATAGGCGTGTGCCATCATGTCTGGCTAATTTTTGTATTTTTAGTAGAGACAGGGTTTCATCGTGTTGTCCAGGCTGGTCTCAAACTCTTGGCCTCAAGTTATCTGCCCGCCTTGGCCTCCTAAA";
    const HG008_SV136_CHR18_201: &[u8] = b"GGTTTGGCTAGCTGTGGTTGGTCAAGAGTAAAAGTGAGATTTGACTACTAATCTGAAAATAAACATCCTCATATAGGCCAGGTGCAGTGGCTCACGCCTATAATCCCAGCACTTTGGGAGACTGAGGCGGGCAGTCGCTTGAGGTCAGGAGTTCAAGACCAGCCTGGCCAATATGGCGAAACCCCATCTCTACTAAAAATA";
    const HG008_SV136_CHR20_201: &[u8] = b"TGGCTCTGCTTTCCACTTGTGGCTACAAACGCCCTGCTCAGGCCGGCGGCAGGCACCATGGCAGGGCGGCTGAAGCAGGTGCCAGGACGTGCCTGGCCCAGAGTCTCCTGTGAAGTAGGGGCTGACTTTCCACACTGCCCACTTCCCAGCAGCTCCTGAGGAGCAATGGCATCTTGGGAGAGGCTGGGGAGCCGCCTGGAA";

    // Verbatim GIABv3 `chr19` reference slices for DP-only `SV_140 / SV_187` (`chr19:11196040-11196390` & `chr19:11218759-11219159`):
    const HG008_SV140_CHR19_BP1_351: &[u8] = b"TAATACTAACATCAACTCTTTTTTTTTTTTTTTTCTGAGACGGAGTTTTGCTCTTGTCGCCCAGGCTGGAGTGCAATGGCGCGATCTCAGCTCACGGCAACCTCTGCCTCCCAGGTTCAAGCGATTCTCCTGCCTCAGCCTCCTGAGTAGCTGGGATTACAGGCACCTGCCACCACGCCTAGCTAATTCTGTATTTTTAGTAGAGATGGTGTTTCTCCATGTTGGTCAGGCTGGTCTCGAACTCCTGACCTCAGGTGATCCGCCCGCCTTGGCCTCCCAAAGTGCTGGGATTACAGGCATGAGCCACTGCACCCAGCCTAACATCAACTCTTTTAATTGTCATGACAATTC";
    const HG008_SV187_CHR19_BP2_401: &[u8] = b"ACTATAGCATCAATCAGCACTTATATGGTATCTCCTATGTGCCAGATGCTGTTCTAAGGACTTTAAAAATATTCACTCTTTCAAATCATAGGAGCTCAAGAAAAAAAAAAAATCACTTTTTTTTTTTTTTTTTTTTTTGAGGCGGAGTCTCACTCTGTTGCCCAGGCTGGAGTGCAGTAGAATGATCCTGGCTCACCACAACCTCCGCCTCCCAGGTTCTAGTGATTCTCCTGCCTCAGCCTCCCAAGTAGCTGGGACTGCAGGTGCGTGCCACCATGCCTGGCTAATTTTTGTATTTTTAGTAGAGATGGGGTTTCACTATGTTGGCCAGGCTGGTCTTGAACTCCTGACCTCATGATCTGCCCGCCTCGGCCTCCCAAAGTGCTGAGATTACAGGCATG";

    // Verbatim `GRCh38.d1.vd1.fa` `chr13:28033853-28034320` (`468 bp`, *FLT3* exon 14) from `scratch/m0/m0_itd_calr.json`:
    const FLT3_CHR13_REF_468: &[u8] = b"GCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAA";

    #[derive(Clone)]
    struct TestReadSpec {
        qname: &'static str,
        flags: u16,
        rname: Option<&'static str>,
        pos1: Option<u32>,
        mapq: Option<u8>,
        cigar: &'static str,
        rnext: Option<&'static str>,
        pnext1: Option<u32>,
        tlen: i32,
        seq: &'static [u8],
        qual: &'static [u8],
        sa: Option<String>,
        mc: Option<&'static str>,
        mq: Option<u8>,
    }

    fn parse_cigar_vec(cigar_str: &str) -> Vec<(u32, CigarKind)> {
        if cigar_str.is_empty() || cigar_str == "*" {
            return Vec::new();
        }
        let mut out = Vec::new();
        let bytes = cigar_str.as_bytes();
        let mut idx = 0usize;
        while idx < bytes.len() {
            let start = idx;
            while idx < bytes.len() && bytes[idx].is_ascii_digit() {
                idx += 1;
            }
            let len: u32 = cigar_str[start..idx].parse().unwrap();
            let kind = match bytes[idx] {
                b'M' => CigarKind::Match,
                b'=' => CigarKind::SequenceMatch,
                b'X' => CigarKind::SequenceMismatch,
                b'I' => CigarKind::Insertion,
                b'D' => CigarKind::Deletion,
                b'N' => CigarKind::Skip,
                b'S' => CigarKind::SoftClip,
                b'H' => CigarKind::HardClip,
                b'P' => CigarKind::Pad,
                other => panic!("unexpected CIGAR op {other}"),
            };
            idx += 1;
            out.push((len, kind));
        }
        out
    }

    impl TestReadSpec {
        fn to_sam_record(&self) -> SamRecord {
            let cigar = parse_cigar_vec(self.cigar);
            let aln_end = match (self.pos1, parse_cigar_ops_geom(&cigar)) {
                (Some(s), Some(g)) => Some(Pos1(s + g.r_aln - 1)),
                (Some(s), None) => Some(Pos1(s)),
                (None, _) => None,
            };
            SamRecord {
                name: self.qname.as_bytes().to_vec(),
                flags: self.flags,
                reference_name: self.rname.map(str::to_string),
                alignment_start: self.pos1.map(Pos1),
                alignment_end: aln_end,
                mapping_quality: self.mapq,
                cigar,
                sequence: self.seq.to_vec(),
                quality_scores: self.qual.to_vec(),
                mate_reference_name: self.rnext.map(str::to_string),
                mate_alignment_start: self.pnext1.map(Pos1),
                template_length: self.tlen,
                nm: Some(0),
                sa: self.sa.clone(),
                mc: self.mc.map(str::to_string),
                mq: self.mq,
                consensus_depth: None,
                duplex_both_strands: false,
                consensus_mol_id: None,
                consensus_bases: ConsensusBaseScratch::default(),
                hp: None,
                ps: None,
                mm: None,
                ml: None,
            }
        }

        fn to_record_buf(&self, ref_id_map: &BTreeMap<&str, usize>, cram_mode: bool) -> RecordBuf {
            let cigar_ops: Vec<CigarOp> = parse_cigar_vec(self.cigar)
                .into_iter()
                .map(|(l, k)| CigarOp::new(k, l as usize))
                .collect();
            let raw_q: Vec<u8> = if self.qual.is_empty() {
                if cram_mode && !self.seq.is_empty() {
                    vec![0xff; self.seq.len()]
                } else {
                    Vec::new()
                }
            } else {
                self.qual.iter().map(|&b| b.saturating_sub(33)).collect()
            };

            let mut data_fields: Vec<(Tag, AuxValue)> = Vec::new();
            if let Some(ref sa_s) = self.sa {
                data_fields.push((
                    Tag::OTHER_ALIGNMENTS,
                    AuxValue::String(sa_s.as_str().into()),
                ));
            }
            if let Some(mc_s) = self.mc {
                data_fields.push((Tag::MATE_CIGAR, AuxValue::String(mc_s.into())));
            }
            if let Some(mq_v) = self.mq {
                data_fields.push((Tag::MATE_MAPPING_QUALITY, AuxValue::UInt8(mq_v)));
            }

            let mut builder = RecordBuf::builder()
                .set_name(self.qname)
                .set_flags(Flags::from(self.flags))
                .set_cigar(Cigar::from(cigar_ops))
                .set_template_length(self.tlen)
                .set_data(Data::from_iter(data_fields));

            if let Some(rn) = self.rname {
                let rid = *ref_id_map.get(rn).expect("known ref name");
                builder = builder.set_reference_sequence_id(rid);
            }
            if let Some(p) = self.pos1 {
                builder = builder.set_alignment_start(Position::new(p as usize).unwrap());
            }
            if let Some(mq) = self.mapq {
                if let Some(m) = MappingQuality::new(mq) {
                    builder = builder.set_mapping_quality(m);
                }
            }
            if let Some(mrn) = self.rnext {
                let mrid = if mrn == "=" {
                    *ref_id_map.get(self.rname.unwrap()).unwrap()
                } else {
                    *ref_id_map.get(mrn).expect("known mate ref")
                };
                builder = builder.set_mate_reference_sequence_id(mrid);
            }
            if let Some(mp) = self.pnext1 {
                builder = builder.set_mate_alignment_start(Position::new(mp as usize).unwrap());
            }
            if !self.seq.is_empty() {
                builder = builder.set_sequence(Sequence::from(self.seq.to_vec()));
            }
            if !raw_q.is_empty() {
                builder = builder.set_quality_scores(QualityScores::from(raw_q));
            }
            builder.build()
        }
    }

    fn write_fasta_and_fai(fasta_path: &Path, contigs: &[(&str, &[u8])]) {
        let mut fa_bytes: Vec<u8> = Vec::new();
        let mut fai_text = String::new();
        for &(name, seq) in contigs {
            fa_bytes.push(b'>');
            fa_bytes.extend_from_slice(name.as_bytes());
            fa_bytes.push(b'\n');
            let offset = fa_bytes.len();
            fa_bytes.extend_from_slice(seq);
            fa_bytes.push(b'\n');
            let _ = writeln!(
                fai_text,
                "{name}\t{len}\t{offset}\t{len}\t{lw}",
                len = seq.len(),
                lw = seq.len() + 1
            );
        }
        std::fs::write(fasta_path, &fa_bytes).unwrap();
        let mut fai_os = fasta_path.as_os_str().to_os_string();
        fai_os.push(".fai");
        std::fs::write(Path::new(&fai_os), fai_text).unwrap();
    }

    fn build_sam_header(
        contigs: &[(&str, &[u8])],
    ) -> (noodles::sam::Header, BTreeMap<&'static str, usize>) {
        let coord_hd = HeaderMap::<noodles::sam::header::record::value::map::Header>::builder()
            .insert(
                noodles::sam::header::record::value::map::header::tag::SORT_ORDER,
                "coordinate",
            )
            .build()
            .unwrap();
        let mut hb = noodles::sam::Header::builder().set_header(coord_hd);
        for &(name, seq) in contigs {
            hb = hb.add_reference_sequence(
                name,
                HeaderMap::<RefSeqMap>::builder()
                    .set_length(std::num::NonZeroUsize::new(seq.len()).unwrap())
                    .build()
                    .unwrap(),
            );
        }
        (hb.build(), BTreeMap::new())
    }

    fn write_indexed_bam(
        bam_path: &Path,
        contigs: &[(&'static str, &[u8])],
        mut specs: Vec<TestReadSpec>,
    ) {
        let (header, _) = build_sam_header(contigs);
        let ref_id_map: BTreeMap<&'static str, usize> = contigs
            .iter()
            .enumerate()
            .map(|(i, &(n, _))| (n, i))
            .collect();
        specs.sort_by_key(|s| {
            (
                s.rname.map_or(usize::MAX, |rn| ref_id_map[rn]),
                s.pos1.unwrap_or(u32::MAX),
            )
        });

        let mut writer = noodles::bam::io::Writer::new(std::fs::File::create(bam_path).unwrap());
        writer.write_alignment_header(&header).unwrap();
        for spec in &specs {
            let rec = spec.to_record_buf(&ref_id_map, false);
            writer.write_alignment_record(&header, &rec).unwrap();
        }
        writer.try_finish().unwrap();
        let noodles::bam::Index::Bai(bai) = noodles::bam::fs::index(bam_path).unwrap() else {
            panic!("expected BAI");
        };
        let mut bai_os = bam_path.as_os_str().to_os_string();
        bai_os.push(".bai");
        noodles::bam::bai::fs::write(Path::new(&bai_os), &bai).unwrap();
    }

    fn write_indexed_cram(
        cram_path: &Path,
        fasta_path: &Path,
        contigs: &[(&'static str, &[u8])],
        mut specs: Vec<TestReadSpec>,
    ) -> noodles::cram::crai::Index {
        let (header, _) = build_sam_header(contigs);
        let ref_id_map: BTreeMap<&'static str, usize> = contigs
            .iter()
            .enumerate()
            .map(|(i, &(n, _))| (n, i))
            .collect();
        specs.sort_by_key(|s| {
            (
                s.rname.map_or(usize::MAX, |rn| ref_id_map[rn]),
                s.pos1.unwrap_or(u32::MAX),
            )
        });

        let mut fai_os = fasta_path.as_os_str().to_os_string();
        fai_os.push(".fai");
        let fasta_reader = noodles::fasta::io::IndexedReader::new(
            std::io::BufReader::new(std::fs::File::open(fasta_path).unwrap()),
            noodles::fasta::fai::fs::read(Path::new(&fai_os)).unwrap(),
        );
        let repo = noodles::fasta::Repository::new(
            noodles::fasta::repository::adapters::IndexedReader::new(fasta_reader),
        );
        let mut cw = noodles::cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repo)
            .build_from_path(cram_path)
            .unwrap();
        cw.write_alignment_header(&header).unwrap();
        for spec in &specs {
            let rec = spec.to_record_buf(&ref_id_map, true);
            cw.write_alignment_record(&header, &rec).unwrap();
        }
        cw.try_finish(&header).unwrap();
        // `noodles::cram::fs::index` passes `fasta::Repository::default()` when decoding
        // multi-reference slices; extract container offset + slice landmarks directly from the
        // written single-slice test container (`bam.rs` multi-ref `.crai` convention).
        let mut crai: noodles::cram::crai::Index = Vec::new();
        if !specs.is_empty() {
            let mut rdr = noodles::cram::io::Reader::new(std::fs::File::open(cram_path).unwrap());
            let _ = rdr.read_header().unwrap();
            let c0_pos = rdr.position().unwrap();
            let mut cont = noodles::cram::io::reader::Container::default();
            let c0_len = rdr.read_container(&mut cont).unwrap();
            assert_eq!(
                cont.header().landmarks().len(),
                1,
                "test CRAM expected single-slice container"
            );
            let c0_lm = cont.header().landmarks()[0] as u64;
            let c0_slen = (c0_len as u64) - c0_lm;

            let mut ranges: BTreeMap<Option<usize>, Option<(u32, u32)>> = BTreeMap::new();
            for spec in &specs {
                let rid = spec.rname.map(|rn| ref_id_map[rn]);
                let entry = ranges.entry(rid).or_insert(None);
                if rid.is_some() {
                    let s = spec.pos1.unwrap_or(1);
                    let r_aln = parse_cigar_str_geom(spec.cigar).map_or(1, |g| g.r_aln.max(1));
                    let e = s.saturating_add(r_aln.saturating_sub(1));
                    *entry = Some(match *entry {
                        Some((cur_s, cur_e)) => (cur_s.min(s), cur_e.max(e)),
                        None => (s, e),
                    });
                }
            }
            for (rid, span_opt) in ranges {
                let (aln_start, aln_span) = match (rid, span_opt) {
                    (Some(_), Some((s, e))) => (
                        Position::new(s as usize),
                        (e.saturating_sub(s) + 1) as usize,
                    ),
                    _ => (None, 0),
                };
                crai.push(noodles::cram::crai::Record::new(
                    rid, aln_start, aln_span, c0_pos, c0_lm, c0_slen,
                ));
            }
        }
        let mut crai_os = cram_path.as_os_str().to_os_string();
        crai_os.push(".crai");
        noodles::cram::crai::fs::write(Path::new(&crai_os), &crai).unwrap();
        crai
    }

    /// Real-data provenance (`scratch/m0/m0_bnd_ont.json`):
    /// Exercises ALL 4 VCFv4.2/v4.3 `HG008` `BND` orientations end-to-end through `GlobalSvGraph`
    /// -> single-contig-pinned Wave A + Wave B (`run_pass2_single` & `run_pass2_somatic`), across
    /// `b1:b2` multi-file BAM/CRAM specs:
    /// 1. `PlusPlus` (`t]p]`): `SV_1` <-> `SV_171` (`chr1 G]chr5:...]` <-> `chr5 T]chr1:...]`)
    /// 2. `PlusMinus` (`t[p[`) + `MinusPlus` (`]p]t`): `SV_26` <-> `SV_93` (`TT[chr11:...[` <-> `]chr3:...]TA`, 1-bp `T` non-templated insertion!)
    ///    and `SV_54` <-> `SV_177` (`T[chr11:...[` <-> `]chr6:...]G`, blunt), PLUS standalone canonical `MinusPlus` (`SV_93` & `SV_177` as `bp1` when `chr11` has `tid = 0`).
    /// 3. `MinusMinus` (`[p[t`): intra-chromosomal `SV_8` <-> `SV_195` (`[chr2:...[ATGAGGC` <-> `[chr2:...[CCTCATT`, 6-bp RC non-templated insertion!)
    ///    and inter-chromosomal `SV_136` (`[chr20:...[T` <-> `[chr18:...[G`, 1-bp `SA` microhomology refined from `100 -> 101`!).
    #[test]
    fn hg008_all_four_bnd_orientations_refine_precisely_across_waves_and_multi_bams() {
        let dir = tempfile::tempdir().unwrap();

        // Build compact real-sequence contigs from verbatim GIABv3 reference slices:
        // - `chr1`: `SV_1` (`201 bp`, bp1 at offset 101 = `G`)
        // - `chr2`: `SV_8` (`bp1_201` + `bp2_201` concatenated = `402 bp`: bp1 at `101 = C`, bp2 at `302 = T`)
        // - `chr3`: `SV_26` (`201 bp`, bp1 at `101 = T`)
        // - `chr5`: `SV_1` mate `SV_171` (`201 bp`, bp2 at `101 = T`)
        // - `chr6`: `SV_54` (`201 bp`, bp1 at `101 = T`)
        // - `chr11`: `SV_93` (`201 bp`, bp at `101 = A`) + `SV_177` (`201 bp` at offset `201`, bp at `302 = G`) -> `402 bp`
        // - `chr18`: `SV_136` (`201 bp`, bp1 at `101 = T`)
        // - `chr20`: `SV_136` mate (`201 bp`, `SA` at `100 = A`, refined `bp2` at `101 = G`)
        let chr2_seq = [HG008_SV8_CHR2_BP1_201, HG008_SV8_CHR2_BP2_201].concat();
        let chr11_seq = [HG008_SV26_CHR11_201, HG008_SV54_CHR11_201].concat();
        let contigs_raw: &[(&'static str, &[u8])] = &[
            ("chr1", HG008_SV1_CHR1_201),
            ("chr2", &chr2_seq),
            ("chr3", HG008_SV26_CHR3_201),
            ("chr5", HG008_SV1_CHR5_201),
            ("chr6", HG008_SV54_CHR6_201),
            ("chr11", &chr11_seq),
            ("chr18", HG008_SV136_CHR18_201),
            ("chr20", HG008_SV136_CHR20_201),
        ];

        let fasta_path = dir.path().join("hg008_all4.fa");
        write_fasta_and_fai(&fasta_path, contigs_raw);

        let contig_vec: Vec<(String, u32)> = contigs_raw
            .iter()
            .map(|&(n, s)| (n.to_string(), s.len() as u32))
            .collect();
        let contig_table = contig_table_from_slice(&contig_vec);
        let tid_of = |name: &str| -> Option<u32> {
            contig_vec
                .iter()
                .position(|(n, _)| n == name)
                .map(|i| i as u32)
        };

        // Verbatim `HG008` split + discordant + wildtype reads mapped onto their exact local offsets:
        let tumor_part1 = vec![
            // --- SV_1 (`PlusPlus` `t]p]`: chr1:101 G <-> chr5:101 T) ---
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:1367:14425:29982",
                flags: 147,
                rname: Some("chr1"),
                pos1: Some(17),
                mapq: Some(60),
                cigar: "85M66S",
                rnext: Some("chr1"),
                pnext1: Some(1),
                tlen: -101,
                seq: b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
                qual: b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                sa: Some("chr5,36,+,66M85S,60,0;".to_string()),
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:1367:14425:29982",
                flags: 2179,
                rname: Some("chr5"),
                pos1: Some(36),
                mapq: Some(60),
                cigar: "66M85H",
                rnext: Some("chr1"),
                pnext1: Some(1),
                tlen: 0,
                seq: b"TTCCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAAT",
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F",
                sa: Some("chr1,17,-,85M66S,60,0;".to_string()),
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00900:594:HJVHNDSX7:1:1106:20491:3474",
                flags: 129,
                rname: Some("chr1"),
                pos1: Some(15),
                mapq: Some(60),
                cigar: "87M64S",
                rnext: Some("chr5"),
                pnext1: Some(1),
                tlen: 0,
                seq: b"ACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGG",
                qual: b"FFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:F:FF:FFFF:FFF:F,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFF:F,FFF:F:FF:FFF:F",
                sa: Some("chr5,38,-,64M87S,60,0;".to_string()),
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00900:594:HJVHNDSX7:1:1106:20491:3474",
                flags: 2193,
                rname: Some("chr5"),
                pos1: Some(38),
                mapq: Some(60),
                cigar: "64M87H",
                rnext: Some("chr5"),
                pnext1: Some(1),
                tlen: -101,
                seq: b"CCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAAT",
                qual: b"F:FFF:FF:F:FFF,F:FFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFF,",
                sa: Some("chr1,15,+,87M64S,60,0;".to_string()),
                mc: Some("151M"),
                mq: None,
            },
            // Verbatim HG008-N wildtype spanning reads on chr1 & chr5 (adds RD depth):
            TestReadSpec {
                qname: "A00733:738:HV5TMDSX7:1:2627:26286:13260",
                flags: 99,
                rname: Some("chr1"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: "137M",
                rnext: Some("="),
                pnext1: Some(1),
                tlen: 137,
                seq: &HG008_SV1_CHR1_201[0..137],
                qual: &b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:FFFF"[0..137],
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "A00733:738:HV5TMDSX7:1:2644:13657:35039",
                flags: 99,
                rname: Some("chr5"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: "137M",
                rnext: Some("="),
                pnext1: Some(1),
                tlen: 137,
                seq: &HG008_SV1_CHR5_201[0..137],
                qual: &b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:F:FFFFFFF"[0..137],
                sa: None,
                mc: None,
                mq: None,
            },
            // --- SV_8 (`MinusMinus` `[p[t`: intra-chr2:101 C <-> chr2:302 T, 6-bp `ATGAGG` / `CCTCAT` ins) ---
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:1568:13792:25755",
                flags: 113,
                rname: Some("chr2"),
                pos1: Some(101),
                mapq: Some(60),
                cigar: "77S74M",
                rnext: Some("chr2"),
                pnext1: Some(310),
                tlen: 280,
                seq: b"TGACTAGAGGTAATGTGTGCTATGGAGAGTGTGTGGCAAAACACTGTTTTTTTTTTTTCTGTCTCTTACAAATGAGGCATTTTGGGAGATTCTGACTTCATGTACCTCTGGTGGCACCTTAAAATCTCTGTCATAACAAGCTTCCTACTTA",
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFF,FFF,FFF:FFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                sa: Some("chr2,302,+,80S71M,60,0;".to_string()),
                mc: Some("90M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:1568:13792:25755",
                flags: 2145,
                rname: Some("chr2"),
                pos1: Some(302),
                mapq: Some(60),
                cigar: "80H71M",
                rnext: Some("chr2"),
                pnext1: Some(310),
                tlen: 200,
                seq: b"TTGTAAGAGACAGAAAAAAAAAAAACAGTGTTTTGCCACACACTCTCCATAGCACACATTACCTCTAGTCA",
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFF:FFF,FFF,FFFFFFFFFFFFFFFFFFFFFFFFFFF",
                sa: Some("chr2,101,-,77S74M,60,0;".to_string()),
                mc: Some("90M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:2424:18801:36777",
                flags: 163,
                rname: Some("chr2"),
                pos1: Some(101),
                mapq: Some(60),
                cigar: "76S75M",
                rnext: Some("chr2"),
                pnext1: Some(150),
                tlen: 120,
                seq: b"GACTAGAGGTAATGTGTGCTATGGAGAGTGTGTGGCAAAACACTGTTTTTTTTTTTTCTTTCTCTTACAAATGAGGCATTTTGGGAGATTCTGACTTCATGTACCTCTGGTGGCACCTTAAAATCTCTGTCATAACAAGCTTCCTACTTAT",
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF,F,F,:,FFF,FFFF,F:F:FFFFF::FFFFFF,F,FFFFFF:,FFF:F:F,FF,F:FFFFFFFFFF,::F,F,FFFF,FF,:F,:,FFFF,FF",
                sa: Some("chr2,302,-,81S70M,60,1;".to_string()),
                mc: Some("90M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:2424:18801:36777",
                flags: 2227,
                rname: Some("chr2"),
                pos1: Some(302),
                mapq: Some(60),
                cigar: "81H70M",
                rnext: Some("chr2"),
                pnext1: Some(150),
                tlen: -120,
                seq: b"TTGTAAGAGAAAGAAAAAAAAAAAACAGTGTTTTGCCACACACTCTCCATAGCACACATTACCTCTAGTC",
                qual: b"FF,FFF,:,F,F,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                sa: Some("chr2,101,+,76S75M,60,0;".to_string()),
                mc: Some("90M"),
                mq: None,
            },
        ];

        // Put the other 3 events in a SECOND sub-CRAM/BAM so `b1:b2` multi-file Pass 2 fetching is verified!
        let tumor_part2 = vec![
            // --- SV_26 <-> SV_93 (`PlusMinus` `t[p[` <-> `MinusPlus` `]p]t`: chr3:101 T <-> chr11:101 A, 1-bp `T` ins) ---
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:2303:10447:36276",
                flags: 97,
                rname: Some("chr3"),
                pos1: Some(27),
                mapq: Some(60),
                cigar: "75M76S",
                rnext: Some("chr11"),
                pnext1: Some(115),
                tlen: 0,
                seq: b"ATGGGGATTACAGATTGAAACTACGCACGTGTTTTTGTGTTTCCATTTTCAGGTTGCTTTCCTGAGGTGGTACTTTATGAGCCGCCGCACCTGGCCTCAAAAGTTTAATTGTAACGTGTCTTGGTGTGACTCCTTCTCTCTCTTAATTTTA",
                qual: b"F:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFF,FFFF",
                sa: Some("chr11,101,+,76S75M,60,0;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
            // Reciprocal SV_93 primary split read anchored on `chr11:101` (`76S75M`):
            TestReadSpec {
                qname: "A00529:715:HM2CNDSX7:2:1137:9046:3787",
                flags: 145,
                rname: Some("chr11"),
                pos1: Some(101),
                mapq: Some(60),
                cigar: "76S75M",
                rnext: Some("chr3"),
                pnext1: Some(1),
                tlen: 0,
                seq: b"ATGGGGATTACAGATTGAAACTACTCACGTGTTTTTGTGTTTCCATTTTCAGGTTGCTTTCCTGAGGTGGTACTTTATGAGCCGCCGCACCTGGCCTCAAAAGTTTAATTGTAACGTGTCTTGGTGTGACTCCTTCTCTCTCTTAATTTTA",
                qual: b",FF:FFFFFFFFFFFFFFF:F:FF,F,,FFFFFFFFFFFFFF:FFFF:FFFF:,FFFFFF,FF:FFFFF:FFFFF:FFFF,FFFFFFFF,FFFFFFFFFFFF:FFFFFFFFF:F:FFFF,FFFFFFFFFFF,FFFFFFFFFFFFF:FF:FF",
                sa: Some("chr3,27,-,75M76S,60,1;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00529:715:HM2CNDSX7:2:1156:15040:37027",
                flags: 83,
                rname: Some("chr3"),
                pos1: Some(24),
                mapq: Some(60),
                cigar: "78M73S",
                rnext: Some("chr3"),
                pnext1: Some(1),
                tlen: -101,
                seq: b"TTAATGGGGATTACAGATTGAAACTACGCACGTGTTTTTGTGTTTCCATTTTCAGGTTGCTTTCCTGAGGTGGTACTTTATGAGCCGCCGCACCTGGCCTCAAAAGTTTAATTGTAACGTGTCTTGGTGTGACTCCTTCTCTCTCTTAATT",
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                sa: Some("chr11,101,-,79S72M,60,0;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
            // --- SV_54 <-> SV_177 (`PlusMinus` `t[p[` <-> `MinusPlus` `]p]t`: chr6:101 T <-> chr11:302 G, blunt) ---
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:2656:12744:11569",
                flags: 163,
                rname: Some("chr11"),
                pos1: Some(302),
                mapq: Some(60),
                cigar: "67S84M",
                rnext: Some("chr11"),
                pnext1: Some(310),
                tlen: 80,
                seq: b"TGCTCCTAGCCAGAGATCATACTTTTCTGAACCTCCAAAAGGAACATGTGGTCTGACAAAAGGATGTGCTAATCTTTGTATTTTTAGTAGAGACAGGGTTTCATCGTGTTGTCCAGGCTGGTCTCAAACTCTTGGCCTCAAGTTATCTGCC",
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFF:FF:FFFFFFFFFFFFFFFF:FFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFF,:FFFFFFFFFFFFFFFFFF::FFFF,FFF:FFFFFFF:FF,FFFFFFFF",
                sa: Some("chr6,35,+,67M84S,60,0;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:2520:2501:11898",
                flags: 145,
                rname: Some("chr11"),
                pos1: Some(302),
                mapq: Some(60),
                cigar: "66S85M",
                rnext: Some("chr6"),
                pnext1: Some(1),
                tlen: 0,
                seq: b"GCTCCTAGCCAGAGATCATACTTTTCTGAACCTCCAAAAGGAACATGTGGTCTGACAAAAGGATGTGCTAATTTTTGTATTTTTAGTAGAGACAGGGTTTCATCGTGTTGTCCAGGCTGGTCTCAAACTCTTGGCCTCAAGTTATCTGCCC",
                qual: b"FFFFF:FFFFFFFF,FFFFFFF,::FF:F,::F,F,,,,FFF:FF:F:FFFF:FFF:F,F:F:FFFF:F,FFFFFFF:FFFFFFFFF,:FFFF:FFF:FFFFFFFFFFFFFF:FFFFFFFFFFF:FFFFFFFFFFFFF:FFFFFFFFFFFF",
                sa: Some("chr6,36,-,66M85S,60,0;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:1668:21287:34569",
                flags: 97,
                rname: Some("chr6"),
                pos1: Some(26),
                mapq: Some(60),
                cigar: "76M75S",
                rnext: Some("chr11"),
                pnext1: Some(310),
                tlen: 0,
                seq: b"GTGAGCCACTGCTCCTAGCCAGAGATCATACTTTTCTGAACCTCCAAAAGGAACATGTGGTCTGACAAAAGGATGTGCTAATTTTTGTATTTTTAGTAGAGACAGGGTTTCATCGTGTTGTCCAGGCTGGTCTCAAACTCTTGGCCTCAAG",
                qual: b"FF:FFFFFFFFFFFFFFFF:FFFFFFFFFF:FFFFFF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFF::FFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFF::FFFFFFFFFFFFFFFFF:FFFFFF",
                sa: Some("chr11,302,+,76S75M,47,0;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
            // --- SV_136 (`MinusMinus` `[p[t`: chr18:101 T <-> chr20:101 G, where `SA` reports `chr20:100` due to 1-bp microhomology!) ---
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:2456:8449:1814",
                flags: 177,
                rname: Some("chr18"),
                pos1: Some(101),
                mapq: Some(60),
                cigar: "47S95M",
                rnext: Some("chr20"),
                pnext1: Some(115),
                tlen: 0,
                seq: &b"GGGAAGTGGGCAGTGTGGAAAGTCAGCCCCTACTTCACAGGAGACTCTAATCCCAGCACTTTGGGAGACTGAGGCGGGCAGTCGCTTGAGGTCAGGAGTTCAAGACCAGCCTGGCCAATATGGCGAAACCCCATCTCTACTAAAAATACAA"[0..142],
                qual: &b"FFFFF:FFF:FFFFFFF:F:FFFFFFFFFFF,FFF:F:FFFFFFF:FFFFFFFFF:FFFFFFFFFFFFFFFFFFF,FF:FFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF"[0..142],
                sa: Some("chr20,100,+,94S48M,60,0;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:2456:8449:1814",
                flags: 2209,
                rname: Some("chr20"),
                pos1: Some(100),
                mapq: Some(60),
                cigar: "94H48M",
                rnext: Some("chr20"),
                pnext1: Some(115),
                tlen: 80,
                seq: b"AGAGTCTCCTGTGAAGTAGGGGCTGACTTTCCACACTGCCCACTTCCC",
                qual: b"FF:FFFFFFF:F:FFF,FFFFFFFFFFF:F:FFFFFFF:FFF:FFFFF",
                sa: Some("chr18,101,-,47S95M,60,0;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:2578:16170:18787",
                flags: 99,
                rname: Some("chr18"),
                pos1: Some(101),
                mapq: Some(60),
                cigar: "43S95M",
                rnext: Some("chr18"),
                pnext1: Some(110),
                tlen: 100,
                seq: &b"AGTGGGCAGTGTGGAAAGTCAGCCCCTACTTCACAGGAGACTCTAATCCCAGCACTTTGGGAGACTGAGGCGGGCAGTCGCTTGAGGTCAGGAGTTCAAGACCAGCCTGGCCAATATGGCGAAACCCCATCTCTACTAAAAATACAAAAAT"[0..138],
                qual: &b"FF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:FF:F:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFF,FFFFFFFFF,FFF:"[0..138],
                sa: Some("chr20,100,-,94S44M,60,0;".to_string()),
                mc: Some("80M"),
                mq: None,
            },
        ];

        // Normal BAM contains only clean spanning wildtype `HG008-N` reads (`0` split/discordant reads).
        let normal_wt = vec![
            TestReadSpec {
                qname: "A00733:738:HV5TMDSX7:1:1531:5041:17268",
                flags: 163,
                rname: Some("chr1"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(1),
                tlen: 151,
                seq: &HG008_SV1_CHR1_201[0..151],
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFF:,FF:FFFF:FFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "A00733:738:HV5TMDSX7:1:2603:3694:27117",
                flags: 99,
                rname: Some("chr5"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(1),
                tlen: 151,
                seq: &HG008_SV1_CHR5_201[0..151],
                qual: b"FF,,FFFFFFF::F:FFFFF:,FFFFF:F:,FF:FFFFFFFFFFFFFFF,FFF,F:FFFFFFF,F:F:FFFFF,FFFF:,,FF:FF:F:FFF:FFFF,F,FFFF:FFFFF:FFFFFFF,FFFF:FFFFF:FFFFFFF,:FFFFF,F:FF:F",
                sa: None,
                mc: None,
                mq: None,
            },
        ];

        let t_bam1 = dir.path().join("t_part1.bam");
        let t_cram2 = dir.path().join("t_part2.cram");
        let n_bam = dir.path().join("normal.bam");
        write_indexed_bam(&t_bam1, contigs_raw, tumor_part1.clone());
        let _ = write_indexed_cram(&t_cram2, &fasta_path, contigs_raw, tumor_part2.clone());
        write_indexed_bam(&n_bam, contigs_raw, normal_wt);

        // Ingest all Tumor records into `GlobalSvGraph` across contigs:
        let mut graph = GlobalSvGraph::new();
        for (tid_idx, &(cname, cseq)) in contigs_raw.iter().enumerate() {
            let mut sk = TileSvSketch::new(tid_idx as u32, Pos1(1), Pos1(cseq.len() as u32));
            for spec in tumor_part1.iter().chain(tumor_part2.iter()) {
                if spec.rname == Some(cname) {
                    sk.observe_record(&spec.to_sam_record(), true, false, false, tid_of);
                }
            }
            graph.merge_tile_sketch(sk);
        }

        let tumor_spec = format!("{}:{}", t_bam1.display(), t_cram2.display());
        let cfg = Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };

        let mut ref_cache = Reference::new();
        let single_out = run_pass2_single(
            &graph,
            &tumor_spec,
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(single_out.windows_sunk, 0);
        assert_eq!(single_out.windows_refined, 10);
        assert_eq!(single_out.bnd_pairs.len(), 5);
        assert_eq!(single_out.summary().bnd_pairs, 5);

        // Verify all 5 refined pairs:
        // 1. SV_1 (`PlusPlus` `t]p]`): chr1:101 G]chr5:101] <-> chr5:101 T]chr1:101]
        let p_sv1 = &single_out.bnd_pairs[0];
        assert_eq!(
            (p_sv1.bp1.chrom.as_str(), p_sv1.bp1.pos),
            ("chr1", Pos1(101))
        );
        assert_eq!(
            (p_sv1.bp2.chrom.as_str(), p_sv1.bp2.pos),
            ("chr5", Pos1(101))
        );
        assert_eq!(p_sv1.bp1.orient, BndOrientation::PlusPlus);
        assert_eq!(p_sv1.bp2.orient, BndOrientation::PlusPlus);
        assert_eq!(p_sv1.bp1.alt, "G]chr5:101]");
        assert_eq!(p_sv1.bp2.alt, "T]chr1:101]");
        assert_eq!(p_sv1.bp1.id, "VRBND_1_1");
        assert_eq!(p_sv1.bp1.mate_id, "VRBND_1_2");
        assert_eq!(p_sv1.bp1.event_id, "VRBND_1");
        assert_eq!(p_sv1.bp2.id, "VRBND_1_2");
        assert_eq!(p_sv1.bp2.mate_id, "VRBND_1_1");
        assert!(!p_sv1.bp1.imprecise);
        assert!(p_sv1.bp1.is_pass() && p_sv1.bp2.is_pass());

        // 2. SV_8 <-> SV_195 (`MinusMinus` `[p[t`, 6-bp RC insertion `ATGAGG` <-> `CCTCAT`):
        let p_sv8 = &single_out.bnd_pairs[1];
        assert_eq!(
            (p_sv8.bp1.chrom.as_str(), p_sv8.bp1.pos),
            ("chr2", Pos1(101))
        );
        assert_eq!(
            (p_sv8.bp2.chrom.as_str(), p_sv8.bp2.pos),
            ("chr2", Pos1(302))
        );
        assert_eq!(p_sv8.bp1.orient, BndOrientation::MinusMinus);
        assert_eq!(p_sv8.bp2.orient, BndOrientation::MinusMinus);
        assert_eq!(p_sv8.bp1.alt, "[chr2:302[ATGAGGC");
        assert_eq!(p_sv8.bp2.alt, "[chr2:101[CCTCATT");
        assert!(!p_sv8.bp1.imprecise);

        // 3. SV_26 <-> SV_93 (`PlusMinus` `t[p[` <-> `MinusPlus` `]p]t`, 1-bp `T` insertion):
        let p_sv26 = &single_out.bnd_pairs[2];
        assert_eq!(p_sv26.bp1.orient, BndOrientation::PlusMinus);
        assert_eq!(p_sv26.bp2.orient, BndOrientation::MinusPlus);
        assert_eq!(p_sv26.bp1.alt, "TT[chr11:101[");
        assert_eq!(p_sv26.bp2.alt, "]chr3:101]TA");

        // 4. SV_54 <-> SV_177 (`PlusMinus` `t[p[` <-> `MinusPlus` `]p]t`, blunt):
        let p_sv54 = &single_out.bnd_pairs[3];
        assert_eq!(p_sv54.bp1.orient, BndOrientation::PlusMinus);
        assert_eq!(p_sv54.bp2.orient, BndOrientation::MinusPlus);
        assert_eq!(p_sv54.bp1.alt, "T[chr11:302[");
        assert_eq!(p_sv54.bp2.alt, "]chr6:101]G");

        // 5. SV_136 (`MinusMinus` `[p[t`, 1-bp microhomology refined on `chr20` from `100 -> 101`!):
        let p_sv136 = &single_out.bnd_pairs[4];
        assert_eq!(
            (p_sv136.bp1.chrom.as_str(), p_sv136.bp1.pos),
            ("chr18", Pos1(101))
        );
        assert_eq!(
            (p_sv136.bp2.chrom.as_str(), p_sv136.bp2.pos),
            ("chr20", Pos1(101))
        );
        assert_eq!(p_sv136.bp1.alt, "[chr20:101[T");
        assert_eq!(p_sv136.bp2.alt, "[chr18:101[G");

        // Also verify standalone canonical `MinusPlus` (`]p]t`) as `bp1` by ordering `chr11` (`tid=0`) < `chr3` (`tid=1`) < `chr6` (`tid=2`):
        let mp_contigs: &[(&'static str, &[u8])] = &[
            ("chr11", &chr11_seq),
            ("chr3", HG008_SV26_CHR3_201),
            ("chr6", HG008_SV54_CHR6_201),
        ];
        let mp_fa = dir.path().join("hg008_mp_first.fa");
        let mp_bam = dir.path().join("hg008_mp_first.bam");
        write_fasta_and_fai(&mp_fa, mp_contigs);
        let mp_reads: Vec<TestReadSpec> = tumor_part2
            .into_iter()
            .filter(|r| matches!(r.rname, Some("chr11" | "chr3" | "chr6")))
            .collect();
        write_indexed_bam(&mp_bam, mp_contigs, mp_reads.clone());
        let mp_table = contig_table_from_slice(&[
            ("chr11".to_string(), chr11_seq.len() as u32),
            ("chr3".to_string(), HG008_SV26_CHR3_201.len() as u32),
            ("chr6".to_string(), HG008_SV54_CHR6_201.len() as u32),
        ]);
        let mp_tid = |c: &str| match c {
            "chr11" => Some(0),
            "chr3" => Some(1),
            "chr6" => Some(2),
            _ => None,
        };
        let mut mp_graph = GlobalSvGraph::new();
        for (tid, &(cn, cs)) in mp_contigs.iter().enumerate() {
            let mut sk = TileSvSketch::new(tid as u32, Pos1(1), Pos1(cs.len() as u32));
            for r in &mp_reads {
                if r.rname == Some(cn) {
                    sk.observe_record(&r.to_sam_record(), true, false, false, mp_tid);
                }
            }
            mp_graph.merge_tile_sketch(sk);
        }
        let mp_cfg = Config {
            reference: mp_fa.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mp_out = run_pass2_single(
            &mp_graph,
            mp_bam.to_str().unwrap(),
            &mp_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &mp_cfg,
        )
        .unwrap();
        assert_eq!(mp_out.bnd_pairs.len(), 2);
        // `SV_93` as `bp1` (`MinusPlus` `]p]t`):
        assert_eq!(mp_out.bnd_pairs[0].bp1.orient, BndOrientation::MinusPlus);
        assert_eq!(mp_out.bnd_pairs[0].bp1.alt, "]chr3:101]TA");
        assert_eq!(mp_out.bnd_pairs[0].bp2.alt, "TT[chr11:101[");
        // `SV_177` as `bp1` (`MinusPlus` `]p]t`):
        assert_eq!(mp_out.bnd_pairs[1].bp1.orient, BndOrientation::MinusPlus);
        assert_eq!(mp_out.bnd_pairs[1].bp1.alt, "]chr6:101]G");
        assert_eq!(mp_out.bnd_pairs[1].bp2.alt, "T[chr11:302[");

        // Run somatic Pass 2 against clean `HG008-N` BAM and verify sample accounting invariants + `STATUS`:
        let som_out = run_pass2_somatic(
            &graph,
            &tumor_spec,
            n_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(som_out.bnd_pairs.len(), 5);
        for pair in &som_out.bnd_pairs {
            assert_eq!(pair.bp1.filter, pair.bp2.filter);
            assert_eq!(pair.bp1.status, pair.bp2.status);
            assert!(
                matches!(pair.bp1.status.as_str(), "StrongSomatic" | "LikelySomatic"),
                "unexpected somatic status {}",
                pair.bp1.status
            );
            for b in [&pair.bp1, &pair.bp2] {
                assert_eq!(b.alt_fwd + b.alt_rev, b.vd);
                assert!(b.dp >= b.ref_fwd + b.ref_rev + b.vd);
                assert_eq!(b.normal_alt_fwd + b.normal_alt_rev, b.normal_vd);
                assert!(b.normal_dp >= b.normal_ref_fwd + b.normal_ref_rev + b.normal_vd);
                assert!(b.qual >= 0.0);
                assert!(b.af() > 0.0 && b.af() <= 1.0);
                assert_eq!(b.normal_af(), 0.0);
            }
        }
    }

    /// Real-data provenance (`scratch/m0/m0_bnd_ont.json` & `C03-D1_HG008_T_195x.cram`):
    /// Verifies the discordant-pair-only `IMPRECISE` gate on verbatim `HG008` `SV_140 / SV_187`
    /// (`chr19:11196190 ]chr19:11219009]C` <-> `chr19:11219009 G[chr19:11196190[`, `11 bp` Alu-Alu
    /// tandem duplication with `0` `SA:Z:` split reads):
    /// 1. `4` high-MAPQ (`51..60`) DP pairs + `0` Normal DP -> emitted with `imprecise == true`, `STATUS = LikelySomatic`;
    /// 2. Only `3` DP pairs (`< 4`) -> rejected;
    /// 3. Low Side 2 MAPQ (`< 20.0`, as in `SV_205` `MAPQ = 3`) -> rejected;
    /// 4. `>= 1` Normal DP in somatic mode (`normal_dp > 0`) -> DP-only `IMPRECISE` rejected.
    #[test]
    fn hg008_sv140_sv187_dp_only_imprecise_gate_and_mapq_normal_rejections() {
        let dir = tempfile::tempdir().unwrap();
        // Build a 2-segment `chr19` contig placing `HG008_SV140_CHR19_BP1_351` (`1..=351`, `11196040..=11196390`)
        // separated by real `HG008_SV1_CHR1_201` spacer (`10x` = `2,010 bp`) from `HG008_SV187_CHR19_BP2_401`
        // (`2,362..=2,762`, `11218759..=11219159`), so intra-chromosomal span is `> 2,200 bp` (`> cluster_radius`)!
        let mut chr19_seq = Vec::new();
        chr19_seq.extend_from_slice(HG008_SV140_CHR19_BP1_351); // 1..=351 (11196040 + off)
        for _ in 0..10 {
            chr19_seq.extend_from_slice(HG008_SV1_CHR1_201); // 2,010 bp real GIABv3 spacer
        }
        let bp2_base_off = chr19_seq.len() as u32; // 2,361 (pos 2,362 == 11218759)
        chr19_seq.extend_from_slice(HG008_SV187_CHR19_BP2_401);

        let map_bp1 = |gpos: u32| -> u32 { gpos - 11_196_040 + 1 };
        let map_bp2 = |gpos: u32| -> u32 { bp2_base_off + (gpos - 11_218_759) + 1 };

        let contigs_raw: &[(&'static str, &[u8])] = &[("chr19", &chr19_seq)];
        let fa_path = dir.path().join("hg008_sv140.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table =
            contig_table_from_slice(&[("chr19".to_string(), chr19_seq.len() as u32)]);

        // 4 verbatim `151M` discordant `-+` (`MinusPlus`) read pairs from `C03-D1_HG008_T_195x.cram`:
        let four_dp_pairs: Vec<(TestReadSpec, TestReadSpec)> = vec![
            (
                TestReadSpec {
                    qname: "A00529:715:HM2CNDSX7:2:1169:8793:17722",
                    flags: 145,
                    rname: Some("chr19"),
                    pos1: Some(map_bp1(11_196_165)),
                    mapq: Some(51),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp2(11_218_772)),
                    tlen: 2300,
                    seq: b"TCTCCTGCCTCAGCCTCCCAAGTAGCTGGGATTACAGGCACCTGCCACCACGCCTAGCTAATTCTGTATTTTTAGTAGAGATGGTGTTTCTCCATGTTGGTCAGGCTGGTCTCGAACTCCTGACCTCAGGTGATCCGCCCGCCTTGGCCTC",
                    qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                    sa: None,
                    mc: Some("151M"),
                    mq: None,
                },
                TestReadSpec {
                    qname: "A00529:715:HM2CNDSX7:2:1169:8793:17722",
                    flags: 97,
                    rname: Some("chr19"),
                    pos1: Some(map_bp2(11_218_772)),
                    mapq: Some(60),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp1(11_196_165)),
                    tlen: -2300,
                    seq: b"TCAGCACTTATATGGTATCTCCTATGTGCCAGATGCTGTTCTAAGGACTTTAAAAATATTCACTCTTTCAAATCATAGGAGCTCAAGAAAAAAAAAAAATCACTTTTTTTTTTTTTTTTTTTTTTGAGGCGGTGTCTAACTCTGTTGCCCA",
                    qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFF,F:FFFFFFFFFFFFFFFFFFFFFFF:,F:FF,:FFF,:,FFFFFFFF:FF",
                    sa: None,
                    mc: Some("151M"),
                    mq: None,
                },
            ),
            (
                TestReadSpec {
                    qname: "A00433:815:HM22JDSX7:2:1550:30870:22044",
                    flags: 145,
                    rname: Some("chr19"),
                    pos1: Some(map_bp1(11_196_186)),
                    mapq: Some(60),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp2(11_218_825)),
                    tlen: 2350,
                    seq: b"GTAGCTGGGATTACAGGCACCTGCCACCACGCCTAGCTAATTCTGTATTTTTAGTAGAGATGGTGTTTCTCCATGTTGGTCAGGCTGGTCTCGAACTCCTGACCTCAGGTGATCCGCCCGCCTTGGCCTCCCAAAGTGCTGGGATTACAGG",
                    qual: b"FF:FFF:F:FFF:FFF::FFFFF:FFF:FFF,FFFFFFFFFFFFFFFFFFFFFFF:FF,F:FFF,,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF:F,F:FFFFFFFFFFFFFFFFF:F:FFFFFFFFFF,FFFFFFFFFFFFFFFF",
                    sa: None,
                    mc: Some("151M"),
                    mq: None,
                },
                TestReadSpec {
                    qname: "A00433:815:HM22JDSX7:2:1550:30870:22044",
                    flags: 97,
                    rname: Some("chr19"),
                    pos1: Some(map_bp2(11_218_825)),
                    mapq: Some(60),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp1(11_196_186)),
                    tlen: -2350,
                    seq: b"AAATATTCACTCTTTCAAATCATAGTAGCTCAAGAAAAAAAAAAAATCACTTTTTTTTTTTTTTTTTTTTTTGATGCGGAGTCTCACTCTGTTGCCCAGGCTTGAGTTCAGTAGAATTATAATGGCTCACAACAACCTCCGCCAACCAGGT",
                    qual: b"FFFFF,,:F:FFFF,FFFF,,FFF,,F,F,FFF,FFFFFFFFFFFFF:F:FFFFFFFFFFFFFF:FFF:FFF,F,F:F,F,,,:FF:F:,,,:,FF,F:,F,,,FFF,F,F,F,FFF,FFF,F,,:,FFF,F,FF:F:,:,:F,,FFF,,:",
                    sa: None,
                    mc: Some("151M"),
                    mq: None,
                },
            ),
            (
                TestReadSpec {
                    qname: "A00433:815:HM22JDSX7:2:2168:20410:25942",
                    flags: 81,
                    rname: Some("chr19"),
                    pos1: Some(map_bp1(11_196_188)),
                    mapq: Some(60),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp2(11_218_759)),
                    tlen: 2290,
                    seq: b"AGCTGGGATTACAGGCACCTGCCACCACGCCTAGCTAATTCTGTATTTTTAGTAGAGATGGTGTTTCTCCATGTTGTTCAGGCTGGTCTCGAACTCCTGACCTCAGGTGATCCGCCCGCCTTGGCCTCCCAAAGTGCTGGGATTACAGGCT",
                    qual: b"FF,,FFFFF::FF,FFFFF,:FFF:::,,FFFFFFFFF:::FFFFFFFFFF:FFFFFFFF:FFFFFFFFFF,FFF:,FFF:FFFFFF:FFFF:FFF:FFF,,F:F,FFFFF::F,::,FF:FFFF,FFFFFFFFFF,FFF,F:FF,,FF:,",
                    sa: None,
                    mc: Some("151M"),
                    mq: None,
                },
                TestReadSpec {
                    qname: "A00433:815:HM22JDSX7:2:2168:20410:25942",
                    flags: 161,
                    rname: Some("chr19"),
                    pos1: Some(map_bp2(11_218_759)),
                    mapq: Some(60),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp1(11_196_188)),
                    tlen: -2290,
                    seq: b"ACTATAGCATCAATCAGCACTTATATGGTATCTCATATGTGCCAGATGCTGTTCTAAGGACTTTAAAAATATTCACTCTTTCAAATCATAGGAGCTCAAGAAAAAAAAAAAATCACTTTTTTTTTTTTTTTTTGTTTTGAGGCGTAGTATC",
                    qual: b"FFFF::FFFFFFFFF,FF:F:FFFFFFFF:FF,,F,FF,FF,FF,FFF:FF::,FFFFF::FF:FFFFFFFFF::FFFFFFFFFFF,FFFFFFFFFF,FF,:FF:,FFF,:FFF,FF:::FF:FFFF,:,FF:F,:,,FF,,F,,,,,,F,",
                    sa: None,
                    mc: Some("151M"),
                    mq: None,
                },
            ),
            (
                TestReadSpec {
                    qname: "A00433:815:HM22JDSX7:2:1645:1208:16924",
                    flags: 145,
                    rname: Some("chr19"),
                    pos1: Some(map_bp1(11_196_193)),
                    mapq: Some(60),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp2(11_218_892)),
                    tlen: 2420,
                    seq: b"GGATTACAGGCACCTGCCACCACGCCTAGCTAATTCTGTATTTTTAGTAGAGATGGTGTTTCTCCATGTTGGTCAGGCTGGTCTCGAACTCCTGACCTCAGGTGATCCGCCCGCCTTGGCCTCCCAAAGTGCTGGGATTACAGGCATGAGC",
                    qual: b"FF::,FF:,FFFFFFFFFFFF:FFFF,:FFFF:FFFFFF,F,,:FFFF:FFF::FFFFFFFFFFFFFFFFFF:FFFFF:FFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF:FFFFFFF,FFF:",
                    sa: None,
                    mc: Some("124M"),
                    mq: None,
                },
                TestReadSpec {
                    qname: "A00433:815:HM22JDSX7:2:1645:1208:16924",
                    flags: 97,
                    rname: Some("chr19"),
                    pos1: Some(map_bp2(11_218_892)),
                    mapq: Some(60),
                    cigar: "124M",
                    rnext: Some("="),
                    pnext1: Some(map_bp1(11_196_193)),
                    tlen: -2420,
                    seq: &b"TTTTTGAGGCGGAGTCTCACTCTGTTGCCCAGGCTGGAGTGCAGTAGAATGATCCTGGCTCACCACAACCTCCGCCTCCCAGGTTCTAGTGATTCTCCTGCCTCAGCCTCCCAAGTAGCTGGGATTACAGGCACCTGCCACCACGCCTAGC"[0..124],
                    qual: &b"FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFF:"[0..124],
                    sa: None,
                    mc: Some("151M"),
                    mq: None,
                },
            ),
        ];

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut ref_cache = Reference::new();

        // 1. 4 DP pairs + clean Normal -> emitted as `imprecise == true`:
        let all_four: Vec<TestReadSpec> = four_dp_pairs
            .iter()
            .flat_map(|(a, b)| [a.clone(), b.clone()])
            .collect();
        let t4_bam = dir.path().join("t4.bam");
        let n_empty_bam = dir.path().join("n_empty.bam");
        write_indexed_bam(&t4_bam, contigs_raw, all_four.clone());
        write_indexed_bam(&n_empty_bam, contigs_raw, Vec::new());

        let mut g4 = GlobalSvGraph::new();
        let mut sk4 = TileSvSketch::new(0, Pos1(1), Pos1(chr19_seq.len() as u32));
        for r in &all_four {
            sk4.observe_record(&r.to_sam_record(), true, false, false, |_| Some(0));
        }
        g4.merge_tile_sketch(sk4);

        let out4 = run_pass2_somatic(
            &g4,
            t4_bam.to_str().unwrap(),
            n_empty_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(out4.bnd_pairs.len(), 1);
        let p = &out4.bnd_pairs[0];
        assert!(p.bp1.imprecise && p.bp2.imprecise);
        assert_eq!(p.bp1.orient, BndOrientation::MinusPlus);
        assert_eq!(p.bp2.orient, BndOrientation::PlusMinus);
        assert_eq!(p.bp1.sr, 0);
        assert_eq!(p.bp1.sp, 4);
        assert_eq!(p.bp1.vd, 4);
        assert_eq!(p.bp1.status, "LikelySomatic");

        // 2. Only 3 DP pairs (`< 4`, admitted by Pass 1 `tumor_dp >= 3`!) -> rejected in Pass 2!
        let only_three: Vec<TestReadSpec> = four_dp_pairs[..3]
            .iter()
            .flat_map(|(a, b)| [a.clone(), b.clone()])
            .collect();
        let t3_bam = dir.path().join("t3.bam");
        write_indexed_bam(&t3_bam, contigs_raw, only_three.clone());
        let mut g3 = GlobalSvGraph::new();
        let mut sk3 = TileSvSketch::new(0, Pos1(1), Pos1(chr19_seq.len() as u32));
        for r in &only_three {
            sk3.observe_record(&r.to_sam_record(), true, false, false, |_| Some(0));
        }
        g3.merge_tile_sketch(sk3);
        assert_eq!(g3.finalize_clusters(&BTreeMap::new()).len(), 1);
        let out3 = run_pass2_somatic(
            &g3,
            t3_bam.to_str().unwrap(),
            n_empty_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert!(
            out3.bnd_pairs.is_empty(),
            "DP=3 must fail tumor_dp >= 4 IMPRECISE gate"
        );

        // 3. Off-BED Side 2 with `MAPQ = 3` (`< 20.0`, as in `SV_205`) -> Pass 1 admits via Side 1 MAPQ, Pass 2 rejects!
        let mut low_mq2_specs = all_four.clone();
        for s in &mut low_mq2_specs {
            if s.pos1.unwrap() > 1_000 {
                s.mapq = Some(3);
            }
        }
        let t_low_mq2_bam = dir.path().join("t_low_mq2.bam");
        write_indexed_bam(&t_low_mq2_bam, contigs_raw, low_mq2_specs.clone());
        let mut bed_bp1_only = BTreeMap::new();
        bed_bp1_only.insert(0u32, vec![(1, 500)]);
        let mut g_low = GlobalSvGraph::new();
        let mut sk_low = TileSvSketch::new(0, Pos1(1), Pos1(500));
        for r in &low_mq2_specs {
            sk_low.observe_record(&r.to_sam_record(), true, false, false, |_| Some(0));
        }
        g_low.merge_tile_sketch(sk_low);
        assert_eq!(g_low.finalize_clusters(&bed_bp1_only).len(), 1);
        let out_low = run_pass2_somatic(
            &g_low,
            t_low_mq2_bam.to_str().unwrap(),
            n_empty_bam.to_str().unwrap(),
            &contig_table,
            &bed_bp1_only,
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert!(
            out_low.bnd_pairs.is_empty(),
            "off-BED mate MAPQ=3 (< 20.0) must be rejected by Pass 2 DP-only gate"
        );

        // 4. `normal_dp == 1` in somatic mode rejects DP-only `IMPRECISE`:
        let one_normal_dp = vec![four_dp_pairs[0].0.clone(), four_dp_pairs[0].1.clone()];
        let n_one_bam = dir.path().join("n_one.bam");
        write_indexed_bam(&n_one_bam, contigs_raw, one_normal_dp);
        let out_n1 = run_pass2_somatic(
            &g4,
            t4_bam.to_str().unwrap(),
            n_one_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert!(out_n1.bnd_pairs.is_empty());
    }

    /// Real-data provenance (`scratch/m0/m0_bnd_ont.json`, `HG008 SV_1` `chr1 <-> chr5`):
    /// Verifies:
    /// 1. Matched-normal germline veto (`>= 2` same-orient DP OR `>= 1` exact-bp SR -> `STATUS = Germline`,
    ///    whereas `1` Normal DP + `0` Normal SR remains `LikelySomatic`);
    /// 2. Atomic pair `FILTER` invariance (`bp1.filter == bp2.filter`) when `bp2` fails `Q` / `q` / `d`
    ///    thresholds while `bp1` alone passes, plus `--paired-strict` `MAF0.05` / `P0.05` tagging;
    /// 3. `OFFTARGET_MATE` (`bp1.offtarget_mate == !bp2_in_bed`, `bp2.offtarget_mate == !bp1_in_bed`);
    /// 4. `Issue #229` CRAI pre-decode collapsed-repeat sink guard (`>= 64` overlapping CRAI slices ->
    ///    `windows_sunk == 1`, zero `BND` emitted without decoding CRAM containers).
    #[test]
    fn somatic_normal_veto_atomic_pair_filter_offtarget_mate_and_issue_229_crai_sink_skip() {
        let dir = tempfile::tempdir().unwrap();
        let contigs_raw: &[(&'static str, &[u8])] =
            &[("chr1", HG008_SV1_CHR1_201), ("chr5", HG008_SV1_CHR5_201)];
        let fa_path = dir.path().join("hg008_sv1.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table = contig_table_from_slice(&[
            ("chr1".to_string(), HG008_SV1_CHR1_201.len() as u32),
            ("chr5".to_string(), HG008_SV1_CHR5_201.len() as u32),
        ]);
        let tid_of = |c: &str| match c {
            "chr1" => Some(0),
            "chr5" => Some(1),
            _ => None,
        };

        let sr1 = TestReadSpec {
            qname: "A00433:815:HM22JDSX7:2:1367:14425:29982",
            flags: 147,
            rname: Some("chr1"),
            pos1: Some(17),
            mapq: Some(60),
            cigar: "85M66S",
            rnext: Some("chr1"),
            pnext1: Some(1),
            tlen: -101,
            seq: b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
            qual: b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            sa: Some("chr5,36,+,66M85S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        let sr2 = TestReadSpec {
            qname: "A00900:594:HJVHNDSX7:1:1106:20491:3474",
            flags: 129,
            rname: Some("chr1"),
            pos1: Some(15),
            mapq: Some(60),
            cigar: "87M64S",
            rnext: Some("chr5"),
            pnext1: Some(1),
            tlen: 0,
            seq: b"ACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGG",
            qual: b"FFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:F:FF:FFFF:FFF:F,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFF:F,FFF:F:FF:FFF:F",
            sa: Some("chr5,38,-,64M87S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        let dp1_c1 = TestReadSpec {
            qname: "A00593:751:HVWWFDSX7:2:1352:30743:27461",
            flags: 65,
            rname: Some("chr1"),
            pos1: Some(1),
            mapq: Some(60),
            cigar: "101M13S",
            rnext: Some("chr5"),
            pnext1: Some(1),
            tlen: 0,
            seq: &b"CTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT"[37..151],
            qual: &b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"[37..151],
            sa: None,
            mc: Some("100M"),
            mq: None,
        };
        let dp2_c1 = TestReadSpec {
            qname: "A00433:815:HM22JDSX7:2:2443:14172:1611",
            flags: 65,
            rname: Some("chr1"),
            pos1: Some(1),
            mapq: Some(60),
            cigar: "100M",
            rnext: Some("chr5"),
            pnext1: Some(1),
            tlen: 0,
            seq: &HG008_SV1_CHR1_201[0..100],
            qual: &b"FFFFFFFFFFFFFFFF:FF:FFFF:FFFFFFF:F:FFF,,F,FF,F:F:FF,FFFFFF:FF:,FFFFFFF,FFF:FFFFFFFFFFFFFFFFF:,FFF::FFFFFFF,,:FFFFF,FFFF:FFFF:FFF:F,,FFF:F:FFFFFF,FFFFFF"[0..100],
            sa: None,
            mc: Some("100M"),
            mq: None,
        };

        let mut wt_reads = Vec::new();
        for idx in 0..4u8 {
            wt_reads.push(TestReadSpec {
                qname: Box::leak(format!("HG008_WT_C1_{idx}").into_boxed_str()),
                flags: 99,
                rname: Some("chr1"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(1),
                tlen: 151,
                seq: &HG008_SV1_CHR1_201[0..151],
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFF:,FF:FFFF:FFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF",
                sa: None,
                mc: None,
                mq: None,
            });
            wt_reads.push(TestReadSpec {
                qname: Box::leak(format!("HG008_WT_C5_{idx}").into_boxed_str()),
                flags: 99,
                rname: Some("chr5"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(1),
                tlen: 151,
                seq: &HG008_SV1_CHR5_201[0..151],
                qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:F:FFFFFFF",
                sa: None,
                mc: None,
                mq: None,
            });
        }

        let mut tumor_all = vec![sr1.clone(), sr2.clone(), dp1_c1.clone(), dp2_c1.clone()];
        tumor_all.extend(wt_reads.clone());
        let t_cram = dir.path().join("tumor.cram");
        let base_crai = write_indexed_cram(&t_cram, &fa_path, contigs_raw, tumor_all.clone());

        let mut graph = GlobalSvGraph::new();
        for (tid, &(cn, cs)) in contigs_raw.iter().enumerate() {
            let mut sk = TileSvSketch::new(tid as u32, Pos1(1), Pos1(cs.len() as u32));
            for r in &tumor_all {
                if r.rname == Some(cn) {
                    sk.observe_record(&r.to_sam_record(), true, false, false, tid_of);
                }
            }
            graph.merge_tile_sketch(sk);
        }

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut ref_cache = Reference::new();

        // 1A. Normal has `1` same-orient DP + `0` SR -> NOT vetoed (`LikelySomatic`)!
        let mut n_1dp = wt_reads.clone();
        n_1dp.push(dp2_c1.clone());
        let n_1dp_bam = dir.path().join("n_1dp.bam");
        write_indexed_bam(&n_1dp_bam, contigs_raw, n_1dp);
        let out_1dp = run_pass2_somatic(
            &graph,
            t_cram.to_str().unwrap(),
            n_1dp_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(out_1dp.bnd_pairs[0].bp1.status, "LikelySomatic");
        assert_eq!(out_1dp.bnd_pairs[0].bp1.normal_sp, 1);
        assert_eq!(out_1dp.bnd_pairs[0].bp1.normal_sr, 0);

        // 1B. Normal has `2` same-orient DPs -> vetoed to `Germline`!
        let mut n_2dp = wt_reads.clone();
        n_2dp.push(dp1_c1.clone());
        n_2dp.push(dp2_c1.clone());
        let n_2dp_bam = dir.path().join("n_2dp.bam");
        write_indexed_bam(&n_2dp_bam, contigs_raw, n_2dp);
        let out_2dp = run_pass2_somatic(
            &graph,
            t_cram.to_str().unwrap(),
            n_2dp_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(out_2dp.bnd_pairs[0].bp1.status, "Germline");
        assert_eq!(out_2dp.bnd_pairs[0].bp2.status, "Germline");

        // 1C. Normal has `1` exact-bp SR (even off-target!) + `OFFTARGET_MATE` + `--paired-strict` atomic `FILTER`:
        let mut n_1sr = wt_reads.clone();
        n_1sr.push(sr1.clone());
        let n_1sr_bam = dir.path().join("n_1sr.bam");
        write_indexed_bam(&n_1sr_bam, contigs_raw, n_1sr);

        let mut bed_chr1_only = BTreeMap::new();
        bed_chr1_only.insert(0u32, vec![(1, 201)]);
        let strict_cfg = Config {
            vcf_paired_strict: true,
            vcf_mapq: Some(VcfThreshold::new(50.0)),
            ..cfg.clone()
        };
        let out_1sr = run_pass2_somatic(
            &graph,
            t_cram.to_str().unwrap(),
            n_1sr_bam.to_str().unwrap(),
            &contig_table,
            &bed_chr1_only,
            &BTreeMap::new(),
            &mut ref_cache,
            &strict_cfg,
        )
        .unwrap();
        let pair_1sr = &out_1sr.bnd_pairs[0];
        assert_eq!(pair_1sr.bp1.status, "Germline");
        assert_eq!(pair_1sr.bp1.normal_sr, 1);
        // `chr1` is in BED, `chr5` is outside BED -> `bp1` (`chr1`) flags `offtarget_mate = true`, `bp2` (`chr5`) flags `false`!
        assert!(pair_1sr.bp1.offtarget_mate);
        assert!(!pair_1sr.bp2.offtarget_mate);
        assert_eq!(pair_1sr.bp1.filter, pair_1sr.bp2.filter);
        assert!(
            pair_1sr.bp1.filter.contains("MAF0.05") && pair_1sr.bp1.filter.contains("P0.05"),
            "expected MAF0.05 and P0.05 on --paired-strict germline veto, got {}",
            pair_1sr.bp1.filter
        );

        // 2. Atomic pair `FILTER` when `bp1` passes `d15` (`dp = 16`) & `Q45` (`MAPQ = 60`) locally
        //    while `bp2` fails BOTH `d15` (`dp = 9 < 15`) & `Q45` (`MAPQ = 25 < 45`):
        let mut sr1_low_bp2 = sr1.clone();
        sr1_low_bp2.sa = Some("chr5,36,+,66M85S,25,0;".to_string());
        let mut sr2_low_bp2 = sr2.clone();
        sr2_low_bp2.sa = Some("chr5,38,-,64M87S,25,0;".to_string());
        let mut asym_reads = vec![sr1_low_bp2, sr2_low_bp2];
        for idx in 0..14u32 {
            let mut wt_c1 = wt_reads[0].clone();
            wt_c1.qname = Box::leak(format!("HG008_ASYM_WT_C1_{idx}").into_boxed_str());
            asym_reads.push(wt_c1);
        }
        for idx in 0..7u32 {
            let mut wt_c5 = wt_reads[1].clone();
            wt_c5.qname = Box::leak(format!("HG008_ASYM_WT_C5_{idx}").into_boxed_str());
            asym_reads.push(wt_c5);
        }
        let asym_bam = dir.path().join("asym.bam");
        write_indexed_bam(&asym_bam, contigs_raw, asym_reads.clone());
        let mut asym_g = GlobalSvGraph::new();
        for (tid, &(cn, cs)) in contigs_raw.iter().enumerate() {
            let mut asym_sk = TileSvSketch::new(tid as u32, Pos1(1), Pos1(cs.len() as u32));
            for r in &asym_reads {
                if r.rname == Some(cn) {
                    asym_sk.observe_record(&r.to_sam_record(), true, false, false, tid_of);
                }
            }
            asym_g.merge_tile_sketch(asym_sk);
        }
        let q45_cfg = Config {
            vcf_mapq: Some(VcfThreshold::with_raw(45.0, "45".to_string())),
            vcf_min_depth: Some(VcfThreshold::new(15)),
            ..cfg.clone()
        };
        let asym_out = run_pass2_single(
            &asym_g,
            asym_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &q45_cfg,
        )
        .unwrap();
        let asym_p = &asym_out.bnd_pairs[0];
        assert!(asym_p.bp1.dp >= 15 && asym_p.bp1.mean_mapq >= 55.0);
        assert!(asym_p.bp2.dp < 15 && asym_p.bp2.mean_mapq <= 30.0);
        assert_eq!(asym_p.bp1.filter, asym_p.bp2.filter);
        assert!(
            asym_p.bp1.filter.contains("d15") && asym_p.bp1.filter.contains("Q45"),
            "atomic pair filter must propagate worst-side d15 & Q45 to both breakends, got {}",
            asym_p.bp1.filter
        );

        // 3. `Issue #229` CRAI pre-decode sink skip (`>= 64` overlapping CRAI slices on `chr5`):
        let sunk_cram = dir.path().join("sunk_229.cram");
        std::fs::copy(&t_cram, &sunk_cram).unwrap();
        let mut dense_crai = base_crai.clone();
        let ref_crai = &base_crai[0];
        for step in 0..64u32 {
            dense_crai.push(noodles::cram::crai::Record::new(
                Some(1), // chr5 (Wave B!)
                Position::new((1 + (step % 50)) as usize),
                120,
                ref_crai.offset(),
                ref_crai.landmark(),
                ref_crai.slice_length(),
            ));
        }
        let mut sunk_crai_os = sunk_cram.as_os_str().to_os_string();
        sunk_crai_os.push(".crai");
        noodles::cram::crai::fs::write(Path::new(&sunk_crai_os), &dense_crai).unwrap();

        let sunk_out = run_pass2_single(
            &graph,
            sunk_cram.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(sunk_out.windows_sunk, 1);
        assert!(
            sunk_out.bnd_pairs.is_empty(),
            "CRAI >= 64 slices/1kbp (#229) must hard-skip window before decoding"
        );
    }

    /// Real-data provenance (`scratch/m0/m0_itd_calr.json` & `scratch/m0/m0_bnd_ont.json`):
    /// Verifies `SvMode::Full` bounded EOF `*` unplaced-OEA `<INS>` rescue on verbatim `C08-D3`
    /// `SRR15006376` *FLT3* (`chr13:28033853-28034320`) reads across multi-ref CRAM & BAM:
    /// 1. `SvMode::Graph` leaves `rescued_ins` empty;
    /// 2. `SvMode::Full` scans EOF `*` unplaced mates via `query_unplaced_unmapped_bounded`, pairs
    ///    them by `qname_hash` to `OeaInsLocus`, and assembles/scores the exact `+75 bp` *FLT3*-ITD
    ///    explicit insertion (`sv_len == 75`, `imprecise == false`, `is_symbolic_ins() == false`);
    /// 3. Deduplicates against `existing_local_sv_positions` within `±128 bp` (suppressing at `+128`,
    ///    preserving at `+129`);
    /// 4. Emits `IMPRECISE` `<INS>` (`sv_len > MAX_CONTIG_LEN`, `alt_allele == b"<INS>"`) when a
    ///    convergent bilateral OEA locus pairs with `>= 4` verbatim `SRR15006376` EOF `*` novel
    ///    mates (`SRR15006376.65` R1/R2 & `SRR15006376.545` R1/R2) that cannot bridge within `MAX_CONTIG_LEN`.
    #[test]
    fn sv_mode_full_eof_star_unplaced_oea_rescues_srr15006376_explicit_75bp_and_large_symbolic_ins()
    {
        let dir = tempfile::tempdir().unwrap();
        let contigs_raw: &[(&'static str, &[u8])] = &[("chr13", FLT3_CHR13_REF_468)];
        let fa_path = dir.path().join("flt3_chr13.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table =
            contig_table_from_slice(&[("chr13".to_string(), FLT3_CHR13_REF_468.len() as u32)]);
        let map_p = |gpos: u32| -> u32 { gpos - 28_033_853 + 1 };

        // Verbatim `SRR15006376` `+75 bp` *FLT3*-ITD OEA anchors (`RNEXT = None` -> unplaced EOF `*` mates!)
        // + verbatim `mm2sr` & `bwa` unmapped/ITD mate sequences from `C08-D3 SRR15006376`:
        let flt3_75bp_specs = vec![
            // Upstream `+` OEA anchors (`flag = 73` = `0x1 | 0x8 | 0x40`, `RNEXT = *`):
            TestReadSpec {
                qname: "SRR15006376.1172037",
                flags: 73,
                rname: Some("chr13"),
                pos1: Some(map_p(28_033_973)),
                mapq: Some(60),
                cigar: "150M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"CCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCA",
                qual: b"AAAAAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEAEEEEE/EEEEEEE6EEEAE/EEEEEEEAEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAE<EAEE/EEEAEE6E6AEEEEEE<E</",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006376.1300912",
                flags: 73,
                rname: Some("chr13"),
                pos1: Some(map_p(28_033_994)),
                mapq: Some(60),
                cigar: "150M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"GCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAACCTCCCATTTGAGATCATATTCATATTCTATGAAATCA",
                qual: b"AAAAAEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEE/<EEEEEEEEEEEAEEEEEEE<EAEEEEEEEEEEAEEEAEEEEAEEEEAEEE/AE/EAEAEEEEAAE/AAEEAE/AAA<6//E/EEEE</",
                sa: None,
                mc: None,
                mq: None,
            },
            // Downstream `-` OEA anchors (`flag = 89` = `0x1 | 0x8 | 0x10 | 0x40`, `RNEXT = *`):
            TestReadSpec {
                qname: "SRR15006376.1338164",
                flags: 89,
                rname: Some("chr13"),
                pos1: Some(map_p(28_034_158)),
                mapq: Some(60),
                cigar: "14S101M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"GGAGCCGGTCACCGGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTAC",
                qual: b"AE<AEAAAEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006376.321002",
                flags: 89,
                rname: Some("chr13"),
                pos1: Some(map_p(28_034_157)),
                mapq: Some(60),
                cigar: "47S102M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTA",
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA/EEEA//EEE/E6/AEAEE/E//EE///AEE<A/EEAEE/E///AEEEEEE///66A///EE/AE//AAAEE/EA///<AAA<///E<EEA/E////6A6//EA",
                sa: None,
                mc: None,
                mq: None,
            },
            // Wildtype spanning background read:
            TestReadSpec {
                qname: "SRR15006376.992695",
                flags: 163,
                rname: Some("chr13"),
                pos1: Some(map_p(28_034_020)),
                mapq: Some(60),
                cigar: "150M",
                rnext: Some("="),
                pnext1: Some(map_p(28_034_020)),
                tlen: 150,
                seq: &FLT3_CHR13_REF_468[(map_p(28_034_020) as usize - 1)..(map_p(28_034_020) as usize - 1 + 150)],
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEAA",
                sa: None,
                mc: None,
                mq: None,
            },
            // EOF `*` unplaced unmapped (`rname: None`, `flag = 141` = `0x1 | 0x4 | 0x8 | 0x80`) `75 bp` ITD-junction mates!
            TestReadSpec {
                qname: "SRR15006376.1172037",
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                // Verbatim `-`-strand raw OEA mate from `mm2sr_SRR15006376` (tests `-`-strand OEA auto-orientation in `sv_asm` & `sv_score`!):
                seq: b"CTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGATGACTTCTACGTTGAGTTCAGAGAATATGAATATGATATCAAATTGGCTTTTACAAGAGAAATTTTAGAGTTTGGTATGAAGTGAATGTGCAAAATGGTTCTGGAGGATTTG",
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/E6E//A/<//AEEE///E/E//E///E//E//EE////E/AE////E///AA/EAE/E//E//////AEE<//EE///////A<<///////A//E//E//A//6////EE/",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006376.1300912",
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"TTTCCAAGAGAAAATTTAGAGTTTGATGACTTCTACGTTGATTTCAGATAATATGAATATGATATCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATTGAATGTGACAAATGTTTCAGCAGCATTTCTTTTCCATTGGA",
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEE6E6EAEEAEEE/EE6A/EAAEEE/E6EEE/EEAEEEE//E//EEAEEE/AE/E/EEEEE/EEA//AAE/E/EE</AE/////<//A/<AEE///E<EEAE//EA///E/EEEEEEA<<AAE<EAA",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006376.1338164",
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG",
                qual: b"A/E//EEEEE/EE//A/EAE<AE/////E///E/EEA<EA</AE<<E/E/EEEEEEEE<EAEEEE/AEEEEEEEAEEEEEEE//E//EEEEEEE/EEE/EEAAAEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006376.321002",
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"TAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG",
                qual: b"//EEA//A//E/<E//E//E//AE///A/</<EAA<E/6//E/E/<E//AEEEAEE<EE/A/AAAE/<AEE//E/AEEEE//EAE//AEEE/E<E/AEAEE6/AE/EEEEEE6EEEEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAAAA",
                sa: None,
                mc: None,
                mq: None,
            },
        ];

        let flt3_cram = dir.path().join("srr15006376_75bp.cram");
        let _ = write_indexed_cram(&flt3_cram, &fa_path, contigs_raw, flt3_75bp_specs.clone());

        let mut graph = GlobalSvGraph::new();
        let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(FLT3_CHR13_REF_468.len() as u32));
        for spec in &flt3_75bp_specs {
            if spec.rname.is_some() {
                sk.observe_record(&spec.to_sam_record(), true, true, false, |_| Some(0));
            }
        }
        graph.merge_tile_sketch(sk);
        assert_eq!(graph.unplaced_qname_hashes().len(), 4);

        let mut ref_cache = Reference::new();

        // 1. `SvMode::Graph` must NOT trigger EOF `*` OEA rescue:
        let graph_cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let out_graph = run_pass2_single(
            &graph,
            flt3_cram.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &graph_cfg,
        )
        .unwrap();
        assert!(out_graph.rescued_ins.is_empty());

        // 2. `SvMode::Full` rescues the exact `+75 bp` explicit insertion:
        let full_cfg = Config {
            sv_mode: SvMode::Full,
            ..graph_cfg
        };
        let out_full = run_pass2_single(
            &graph,
            flt3_cram.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert_eq!(out_full.rescued_ins.len(), 1);
        let ins = &out_full.rescued_ins[0];
        assert!(!ins.imprecise);
        assert!(!ins.is_symbolic_ins());
        assert_eq!(ins.sv_len, 75);
        assert_eq!(ins.ref_allele.len(), 1);
        assert_eq!(ins.alt_allele.len(), 76);
        assert!(ins.sp >= 2);
        assert_eq!(ins.alt_fwd + ins.alt_rev, ins.vd);
        assert!(ins.dp >= ins.ref_fwd + ins.ref_rev + ins.vd);
        assert!(ins.is_pass());

        // 3. `±128 bp` deduplication against `existing_local_sv_positions`:
        let mut near_128 = BTreeMap::new();
        near_128.insert(0u32, vec![Pos1(ins.pos.0 + OEA_LOCAL_SV_DEDUP_RADIUS_BP)]);
        let out_deduped = run_pass2_single(
            &graph,
            flt3_cram.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &near_128,
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert!(out_deduped.rescued_ins.is_empty());

        let mut far_129 = BTreeMap::new();
        far_129.insert(
            0u32,
            vec![Pos1(ins.pos.0 + OEA_LOCAL_SV_DEDUP_RADIUS_BP + 1)],
        );
        let out_kept = run_pass2_single(
            &graph,
            flt3_cram.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &far_129,
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert_eq!(out_kept.rescued_ins.len(), 1);

        // 4. Unbridged large novel insertion (`> MAX_CONTIG_LEN` = `4,096 bp`) -> `IMPRECISE` `<INS>`!
        // Uses 4 convergent bilateral *FLT3* OEA anchors paired with 4 verbatim `SRR15006376.65` &
        // `SRR15006376.545` EOF `*` novel sequences from `m0_bnd_ont.json`:
        let novel_specs = vec![
            TestReadSpec {
                qname: "SRR15006376.65",
                flags: 73,
                rname: Some("chr13"),
                pos1: Some(map_p(28_033_973)),
                mapq: Some(60),
                cigar: "150M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"CCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCA",
                qual: b"AAAAAEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEAEEEEE/EEEEEEE6EEEAE/EEEEEEEAEEEEEEEEEEEEEEEEE<EEEEEEEEEEEAAE<EAEE/EEEAEE6E6AEEEEEE<E</",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006376.545",
                flags: 73,
                rname: Some("chr13"),
                pos1: Some(map_p(28_033_994)),
                mapq: Some(60),
                cigar: "150M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"GCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAACCTCCCATTTGAGATCATATTCATATTCTATGAAATCA",
                qual: b"AAAAAEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE/EEEEEE/<EEEEEEEEEEEAEEEEEEE<EAEEEEEEEEEEAEEEAEEEEAEEEEAEEE/AE/EAEAEEEEAAE/AAEEAE/AAA<6//E/EEEE</",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006414.2391",
                flags: 89,
                rname: Some("chr13"),
                pos1: Some(map_p(28_034_150)),
                mapq: Some(60),
                cigar: "150M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: &FLT3_CHR13_REF_468[(map_p(28_034_150) as usize - 1)..(map_p(28_034_150) as usize - 1 + 150)],
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEAA",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006414.5274",
                flags: 89,
                rname: Some("chr13"),
                pos1: Some(map_p(28_034_160)),
                mapq: Some(60),
                cigar: "150M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: &FLT3_CHR13_REF_468[(map_p(28_034_160) as usize - 1)..(map_p(28_034_160) as usize - 1 + 150)],
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEAA",
                sa: None,
                mc: None,
                mq: None,
            },
            // Verbatim `m0_bnd_ont.json` EOF `*` unplaced reads (`flag = 141`):
            TestReadSpec {
                qname: "SRR15006376.65",
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"GCCAAATATTTATTTGTAAATTTACAGTTCATGGGTATTAGAATCATATTAATATATAAATCTACCAAAAAATTATGTAGTATTTTAAAATTAACAATGTGTGGTATCATCTTATATAAAGTCTTTGGCAATCTATGCTTTTATCAAATA",
                qual: b"AAAAAE6/EAEE/66/EE/EEEE66E/EEE/E/EEEEE6AEE/EAE/E6AE/E/EE/66EE6E6EE/EE//E/EE/EEA/<///EAA/EAE/A<EEEE/E/EE/AEEAEEEE</E/EE/AEEEEAAEE//EE/A/EE6A/<E/EEE//E/",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006376.545",
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"CAAAGAAGAGGAGGCTCTGTTTTGCAGATAAAATGTTGCAAGAATGGAATTCCACCTAGGACCCTAGGAGCAGAATTAGCTCTGGCACGTAACGCACCAGCTCAAAAGTCTCAGAGGAGCATTGTGGGGATCTGTCGACAAAGCCTCCAG",
                qual: b"6///AAEEA/EE6666<E/E/E6/E/////EEEE/E///A//E//E/AEE//<EE6E/E////6AAE//A///A//E///E/E/////A/E/6/////EE/AE/</A/<<E<EAE//EE//A/E/////AE/E//A</A</A<///</</",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006414.2391",
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"CATATATAGCCAACAACAAAGAAAAAGAAAAAGCACACATGCGTACGCCCATACAGCACATCTTACCTACAGAGAAAAAGGTACAAATAACACAAGTCTCGTCATGACAACTACCACCAGCACCACCCAACTCTAACTCTCGTAAACCCA",
                qual: b"A6A6A66E////A//EEE/E//E//EE/E/E///AAAA/E////E//<////EEA6E/E//E///AE</E//A6///E///EEEE//<<///<//E/A<<///<//<EEEE//6/6/EEE/A<A//E//A<//E//6/66//////E<A/",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006414.5274",
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: b"GCCTCAGCAGATGGCTTCACCGCGCTCATGATCGCATGCTGAAGAGGGTTCGTCATGGAGACGGGCATCAGCGAGGAAGAGAGGCTCGCGACCGCAGTCATACAGTCTCAAGAAAACTTCTAAGCAAAGCTCAACAGATCTCTAGATTTA",
                qual: b"/6AAA///E66EE/A///E///<EE/<EE/EE////A/EEE//EEE///////E/AE//<E/E///EE///</A//EE6E///A//E//<////A//A6/E////A/E////A/A/A/E/EA//E/EEE//E//<///<////<////A/",
                sa: None,
                mc: None,
                mq: None,
            },
        ];
        let novel_bam = dir.path().join("novel_large_ins.bam");
        write_indexed_bam(&novel_bam, contigs_raw, novel_specs.clone());
        let mut novel_graph = GlobalSvGraph::new();
        let mut novel_sk = TileSvSketch::new(0, Pos1(1), Pos1(FLT3_CHR13_REF_468.len() as u32));
        for spec in &novel_specs {
            if spec.rname.is_some() {
                novel_sk.observe_record(&spec.to_sam_record(), true, true, false, |_| Some(0));
            }
        }
        novel_graph.merge_tile_sketch(novel_sk);

        let novel_out = run_pass2_single(
            &novel_graph,
            novel_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert_eq!(novel_out.rescued_ins.len(), 1);
        let sym_ins = &novel_out.rescued_ins[0];
        assert!(sym_ins.imprecise);
        assert!(sym_ins.is_symbolic_ins());
        assert_eq!(sym_ins.alt_allele, b"<INS>");
        assert_eq!(sym_ins.ref_allele.len(), 1);
        assert!(sym_ins.sv_len > MAX_CONTIG_LEN as i32);
        assert_eq!(sym_ins.vd, 4);
    }
}
