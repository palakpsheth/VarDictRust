//! Single-contig-pinned Pass 2 breakpoint refiner and EOF unplaced-OEA rescue (`--sv=graph|full`).
//!
//! Consumes Pass 1 [`GlobalSvGraph`] breakpoint clusters and `SvMode::Full` one-end-anchored
//! (`OEA`) `<INS>` loci without thrashing chromosome-scale reference or CRAM caches:
//! - **Wave A (`tid1` ascending) & Wave B (`tid2` ascending):** pins one reference contig at a
//!   time via [`Reference`] and `crate::bam::pin_cram_contig_for_spec`, pre-checks every
//!   `[bp_est - 600, bp_est + 600]` window against `crate::bam::cram_slice_density_in_window`
//!   and [`SinkGuardConfig::crai_sv_rescan_hard_skip_slices_1kb`] (`64`, `Issue #229`), streams up
//!   to [`MAX_PASS2_SCAN_READS`] (`16,384`) reads across `b1:b2` sub-BAMs/CRAMs (with a focused
//!   fallback window if truncated before `bp_est + 16`, retaining `<= 256` priority junction reads
//!   per sample/side), refines consensus soft-clip coordinates and non-templated junction insertions,
//!   and verifies oriented 2-breakpoint junction haplotypes via
//!   [`crate::sv_score::score_reads_against_haplotypes`] (`min_score_margin = 12`) with a
//!   high-MAPQ discordant-pair-only `IMPRECISE` fallback (`SV_140/SV_187`), matched-normal
//!   germline veto, and atomic paired `FILTER` / `VRBND_<n>_{1,2}` / `OFFTARGET_MATE` emission.
//! - **Bounded EOF `*` unplaced-OEA `<INS>` rescue (`SvMode::Full`):** queries unplaced unmapped
//!   mates matching `GlobalSvGraph::unplaced_qname_hashes` once under `UnplacedScanBudget`,
//!   pairs them by [`qname_hash`] to [`GlobalSvGraph::collect_oea_ins_loci`], reconstructs
//!   insertions via [`crate::sv_asm`], [`crate::sv_align`], and [`crate::sv_score`] (emitting
//!   explicit `Insertion` alleles up to [`MAX_CONTIG_LEN`] or `IMPRECISE` `<INS>` when
//!   `> MAX_CONTIG_LEN`), and deduplicates against `existing_local_sv_positions` within `±128 bp`.

#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use rayon::prelude::*;

use crate::bam::{
    cram_slice_density_in_window, is_placed_oea_flags_with_dup, mate_reference_is_equal,
    pin_cram_contig_for_spec, query_region_iter_with_prefilter,
    query_unplaced_unmapped_bounded_for_side_with_telemetry, split_colon_bam_paths, BamPreFilter,
    SamRecord, UnplacedOeaRead, UnplacedScanBudget,
};
use crate::config::{
    validate_vcf_nonneg_float_token, validate_vcf_nonneg_i32_token, validate_vcf_pval_token,
    Config, SvMode, VcfThreshold,
};
use crate::counters::{SvCapCategory, SvCapTelemetry};
use crate::reference::{
    base_2bit, ensure_overhang_reference_loaded, fetch_subsequence, resolve_contig_len,
    resolve_fasta_fai_path, Reference,
};
use crate::stats::FisherExact;
use crate::sv_align::{
    acgt_upper_or_zero, align_anchored_contig_to_ref_with_caps, align_contig_to_ref_with_caps,
    AlignedSvEvent, SvAlignConfig, SvEventKind, DEFAULT_SV_ALIGN_CONFIG, MIN_BAND_WIDTH,
};
use crate::sv_asm::{
    assemble_local_contigs_at_k_with_caps, assemble_local_contigs_with_caps, AsmRead,
    AssembledContig, SvAssemblerConfig, DEFAULT_SV_ASSEMBLER_CONFIG, MAX_CONTIG_LEN,
};
use crate::sv_graph::{
    dynamic_pass2_window_flank_bp, is_discordant_intra_pair, normalize_bed_intervals, qname_hash,
    sorted_disjoint_contains, sorted_disjoint_overlaps, BndClusterCandidate, BndOrientation,
    GlobalSvGraph, OeaInsLocus, DEFAULT_FALLBACK_MAX_NORMAL_TLEN, MIN_ASYM_ANCHOR_MEAN_MAPQ,
    MIN_INTRA_SA_SPAN_BP, MIN_SA_CLIP_BP,
};
use crate::sv_kmer::QualSlice;
use crate::sv_local::{is_unspanned_ref_homopolymer_expansion, SHORT_READ_DEFAULT_MIN_MEAN_MAPQ};
#[cfg(test)]
use crate::sv_score::score_single_read;
use crate::sv_score::{
    build_haplotype_pair, score_event_reads_detailed_cached_with_caps,
    score_reads_against_haplotypes_detailed_with_caps, score_single_read_with_caps,
    HaplotypeSupport, ReadSupportClass, ScoreRead, SvScoreConfig, DEFAULT_HAPLOTYPE_FLANK_BP,
    DEFAULT_SV_SCORE_CONFIG,
};
use crate::sv_sink::{should_hard_skip_sv_rescan, SinkGuardConfig};
use crate::types::{round_half_even_compat, Pos0, Pos1, StackBuf, VardictError};
use crate::util::{
    ends_with_ascii_ci, find_ascii_ci_subslice, reverse_complement, rfind_ascii_ci_subslice,
    starts_with_ascii_ci, MULTI_PLATFORM_ADAPTER_CORES,
};

/// Half-width in base pairs (`600 bp`) fetched around each Pass 2 breakpoint estimate (`[bp_est - 600, bp_est + 600]`).
pub const PASS2_WINDOW_FLANK_BP: u32 = 600;

/// Maximum junction-relevant alignment records (`256`) retained per sample across `b1:b2`
/// sub-BAMs/CRAMs in one Pass 2 window (`<= 128` Tier 1 split/clip + `<= 128` Tier 2 spanning).
pub const MAX_PASS2_WINDOW_READS: usize = 256;

/// Maximum alignment records (`16,384`) streamed per Pass 2 window scan (and per focused fallback
/// scan) across `b1:b2` sub-BAMs/CRAMs before dropping non-retained reads.
pub const MAX_PASS2_SCAN_READS: usize = 16_384;

/// Minimum strict `Alt - Ref` haplotype alignment score margin (`12`) required for precise Pass 2 verification.
pub const PASS2_MIN_SCORE_MARGIN: i32 = 12;

/// Minimum deduplicated Tumor discordant-pair count (`4`) required for bidirectional DP-only
/// `IMPRECISE` `BND` emission and bilateral unbridged OEA `<INS>` rescue.
pub const MIN_IMPRECISE_DP_SUPPORT: u32 = 4;

/// Minimum deduplicated Tumor discordant pairs (`5`) for single-strand DP-only `IMPRECISE` `BND`s.
///
/// Required when `!precise_verified` and either breakend has single-strand variant support
/// (`alt_fwd == 0 || alt_rev == 0`), rejecting `VD <= 4` (`tumor_sp <= 4`) unmarked PCR and
/// optical duplicate chimeras (`C08-D3 SRR15006427`, `HG008 4D` / `4A` / `all36 VRBND_6/14/25`).
pub const MIN_SINGLE_STRAND_IMPRECISE_DP_SUPPORT: u32 = 5;

/// Minimum per-side mean mapping quality (`20.0`) required for DP-only `IMPRECISE` `BND` emission.
pub const MIN_IMPRECISE_MEAN_MAPQ: f64 = 20.0;

/// Minimum intra-chromosomal breakpoint separation (`500 bp`) required for discordant-pair-only
/// (`!precise_verified`) same-strand (`PlusPlus` / `MinusMinus`) `IMPRECISE` `BND` emission.
pub const MIN_IMPRECISE_INTRA_SAME_STRAND_SPAN_BP: u32 = 500;

/// Matched-normal same-orientation discordant-pair count (`2`) triggering germline `STATUS` veto.
pub const NORMAL_VETO_MIN_DP: u32 = 2;

/// Matched-normal exact-breakpoint split-read count (`1`) triggering germline `STATUS` veto.
pub const NORMAL_VETO_MIN_SR: u32 = 1;

/// Coordinate deduplication radius (`128 bp`) suppressing rescued `SvMode::Full` `<INS>` calls
/// and short (`<= MAX_LOCAL_COLLINEAR_BND_DEDUP_SPAN_BP`) collinear Pass 2 `BND` pairs near
/// existing `PASS` `--sv=local` calls.
pub const OEA_LOCAL_SV_DEDUP_RADIUS_BP: u32 = 128;

/// Maximum intra-chromosomal breakpoint span (`4,096 bp`) for suppressing collinear
/// (`PlusMinus` / `MinusPlus`) Pass 2 `BND` pairs duplicated by an existing `PASS` Pass 1 local
/// SV using `span_tol = OEA_LOCAL_SV_DEDUP_RADIUS_BP.max(span / 5)` (and requiring matching span).
pub const MAX_LOCAL_COLLINEAR_BND_DEDUP_SPAN_BP: u32 = 4_096;

/// Hard memory ceiling (`128 MiB`) on junction-overlapping reads retained simultaneously between Wave A and Wave B.
pub const MAX_PASS2_RETAINED_READ_BYTES: usize = 128 * 1024 * 1024;

/// Contig lookup table mapping `tid` (`u32`) to `(chrom_name, contig_length_bp)`.
pub type ContigTable = BTreeMap<u32, (String, u32)>;

/// Coarse structural category of a Pass 1 `--sv=local` or `>= 30 bp` indel call used to suppress
/// duplicate collinear Pass 2 `BND` pairs and `SvMode::Full` rescued `<INS>` alleles.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LocalSvKind {
    /// Deletion-like Pass 1 call (`<DEL>`, `SVTYPE=DEL`, explicit `>= 30 bp` deletion, or net-shrinking complex SV).
    DelLike,
    /// Insertion or tandem-duplication Pass 1 call (`<INS>`, `<DUP>`, `SVTYPE=INS|DUP`, explicit `>= 30 bp` insertion, or net-expanding complex SV).
    InsDupLike,
    /// Local inversion Pass 1 call (`<INV>`, `SVTYPE=INV`, or equal-length `>= 30 bp` inversion).
    Inv,
}

/// Metadata recorded directly on Pass 1 local SV / `>= 30 bp` indel insertion for Pass 2 deduplication.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExistingLocalSv {
    /// 1-based VCF anchor coordinate (`POS`).
    pub pos: Pos1,
    /// 1-based inclusive reference end coordinate (`INFO/END`, or `pos + ref_len - 1`).
    pub end_pos: Pos1,
    /// Non-negative event length in base pairs (`|SVLEN|`, or `|alt_len - ref_len|`).
    pub sv_len_abs: u32,
    /// Coarse structural category (`DelLike`, `InsDupLike`, or `Inv`).
    pub kind: LocalSvKind,
    /// `true` when the Pass 1 VCF record carries `FILTER == "PASS"`.
    pub is_pass: bool,
    /// `true` in paired somatic mode when `INFO/STATUS` is somatic (`*Somatic`); `false` for `Germline` or single-sample calls.
    pub is_somatic_status: bool,
}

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
    /// Per-platform Tumor/single-sample supporting and local site counts (`Some` when `config.hybrid_active()`).
    pub plat_stats: Option<Box<crate::hybrid::PlatformCounts>>,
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
    /// Optional RepeatMasker donor class label propagated onto `INFO/SV_RMSK` (`--sv-rmsk`, `#241`).
    pub rmsk_class: Option<String>,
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
const REJECT_RECORD_MASK: u16 = SAM_FLAG_SECONDARY | SAM_FLAG_QCFAIL;

const DEFAULT_MISSING_PHRED: f64 = crate::sv::SAM_MISSING_QUAL_FALLBACK_PHRED_F64;
const MIN_CLIP_VOTE_MAPQ: u8 = 10;
const MIN_UNCONFIRMED_SOFT_CLIP_BP: u32 = 6;
const MAX_CLIP_SEARCH_RADIUS_BP: u32 = 200;
const MAX_MICROHOM_SHIFT_BP: i32 = 24;
const NORMAL_EXACT_SR_TOL_BP: u32 = (MAX_MICROHOM_SHIFT_BP as u32) + 8;
const BTREE_ENTRY_OVERHEAD_BYTES: usize = 32;
const MAX_JUNCTION_INS_BP: usize = 64;
const MIN_TAIL_ALIGN_BP: usize = 8;
const SHORT_TAIL_EXACT_BP: usize = 12;
/// Fixed reference span (`1,201 bp` = `2 * 600 + 1`) used to normalize CRAI sink slice density
/// independently of any dynamic long-insert Pass 2 flank (`F6`).
const CRAI_SINK_REF_SPAN_BP: u32 = PASS2_WINDOW_FLANK_BP.saturating_mul(2).saturating_add(1);

/// Computes maximum OEA Pass 2 window span ensuring `>= 2 * flank_bp + 1,200 bp` headroom.
#[inline]
const fn dynamic_max_oea_window_span_bp(flank_bp: u32) -> u32 {
    let min_span = flank_bp.saturating_mul(2).saturating_add(1_200);
    if min_span > MAX_OEA_WINDOW_SPAN_BP {
        min_span
    } else {
        MAX_OEA_WINDOW_SPAN_BP
    }
}
const MAX_SA_QUERY_OVERLAP_BP: i64 = 64;
const MAX_SA_QUERY_INSERT_GAP_BP: i64 = 512;
/// Reference flank (`300 bp`) extracted on each side of a candidate `BND` breakpoint for SW verification.
const BND_HAP_FLANK_BP: usize = 300;
/// Half-window (`488 bp`) around `q_bp` retained when slicing `> 976 bp` long reads (`C15-D3` HiFi).
const BND_RETAINED_READ_HALF_WINDOW_BP: usize = 488;
/// Maximum sliced junction-read length (`976 bp <= sv_score::MAX_READ_LEN`) passed to Pass 2 SW scoring.
const BND_RETAINED_READ_MAX_LEN_BP: usize = BND_RETAINED_READ_HALF_WINDOW_BP * 2;
/// Minimum non-low-complexity aligned bases (`12 bp`) required on both `arm1` and `arm2` beyond `ins_side1`.
const MIN_TWO_ARM_ALIGNED_BP: usize = 12;
/// Breakend reference arm window (`64 bp`) inspected for homopolymer/dinucleotide sink rejection (`chr2:32916277`).
const LOW_COMPLEXITY_ARM_CHECK_BP: usize = 64;
/// Maximum internal `SA:Z:` donor-hop span (`2,000 bp`) classified as a transduced mobile-element hop (`SV_80`).
const MAX_MEI_TRANSDUCTION_HOP_BP: u32 = crate::sv::MAX_MEI_TRANSDUCTION_HOP_BP;
/// Maximum target-site duplication return distance (`50 bp`) for 3-hop `chrA -> chrD -> chrA` MEI `SA:Z:` chains.
const MAX_MEI_TSD_RETURN_SPAN_BP: u32 = crate::sv::MAX_MEI_TSD_RETURN_SPAN_BP;
/// Maximum precise target-site duplication separation (`25 bp`) when collapsing bilateral MEI shadow `BND`s.
const MAX_MEI_FOCAL_TSD_BP: u32 = 25;
/// Maximum target separation (`64 bp`) when an `IMPRECISE` `BND` participates in focal MEI TSD clustering.
const MAX_MEI_IMPRECISE_FOCAL_TSD_BP: u32 = 64;
/// Minimum donor span (`100 bp`, below SINE/Alu monomers) required for `M-TSD` templated MEI collapse.
const MIN_MEI_DONOR_SPAN_BP: u32 = crate::sv::MIN_MEI_DONOR_SPAN_BP;
/// Maximum donor span (`10,000 bp`, above full-length L1Hs + 3' transduction) allowed for `M-TSD` MEI collapse.
const MAX_MEI_DONOR_SPAN_BP: u32 = crate::sv::MAX_MEI_DONOR_SPAN_BP;
/// Guard padding (`250 bp`) around intra-contig rearrangement `BND`s blocking false MEI collapse on chromoplexy shards.
const MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP: u32 = crate::sv::MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP;
/// Maximum intra-contig `BND` span (`50,000 bp`) indexed as a local chromoplexy shard (`SV_26/27` vs `166.6 Mb` `SV_28`).
const MAX_LOCAL_REARRANGED_SHARD_SPAN_BP: u32 = 50_000;
/// Anchor coordinate tolerance (`5 bp`) for suppressing `sp == 0` multi-chr repeat shadows beside a `sp > 0` `BND`.
const DP_SHADOW_ANCHOR_RADIUS_BP: u32 = 5;
/// Anchor coordinate tolerance (`25 bp`) for suppressing subordinate `min_MQ < 10` paralogous repeat shadows.
const SUBORDINATE_SHADOW_ANCHOR_RADIUS_BP: u32 = 25;
/// Minimum discordant-pair Tumor fragments (`3`) required when `min(mq1, mq2) < 10.0` on paired-end libraries.
const MIN_PE_LOW_MQ_TUMOR_DP_MOLS: u32 = 3;
/// Partner mean-MAPQ threshold (`10.0`) below which multi-mapping repeat-partner shadow rules apply.
const LOW_PARTNER_MAPQ_THRESHOLD: f64 = 10.0;
/// Minimum partner mean-MAPQ (`1.5`) required for a somatic `BND` to dominate lower-MAPQ (`0.0`) repeat shadows.
const MIN_DOMINANT_SOMATIC_PARTNER_MAPQ: f64 = 1.5;
/// Maximum downstream mate-overhang search span (`500 bp`) for DP-only soft-clip tail breakpoint resolution (`SV_203`).
const MAX_DP_ONLY_TAIL_OVERHANG_BP: i32 = 500;
/// Minimum aligned clip-tail length (`25 bp`) required for wide (`<= 500 bp`) DP-overhang mate resolution.
const MIN_DP_ONLY_TAIL_ALIGN_BP: usize = 25;
/// Maximum read length (`4,096 bp`) eligible for short-insert paired-end 3' adapter read-through filtering.
const MAX_SHORT_INSERT_READ_LEN_BP: usize = 4_096;
/// Minimum internal CIGAR `I`/`D` length (`15 bp`) exempting SV-bearing reads from short-insert adapter filtering.
const SHORT_INSERT_MIN_INTERNAL_INDEL_BP: u32 = 15;
/// Minimum pre-adapter genomic clip prefix (`25 bp`) preserved by 3' distal adapter trimming (`sanitize_consensus_tail_for_adapters`).
const MIN_PRE_ADAPTER_GENOMIC_TAIL_BP: usize = 25;
/// Sentinel contig TID (`u32::MAX`) keeping off-FASTA intermediate `SA:Z:` hops separate without bridging neighbors.
const UNMATCHED_SA_TID_SENTINEL: u32 = u32::MAX;
/// SAM flag bit (`0x0040`) marking Read 1 in paired-end sequencing.
const SAM_FLAG_READ1: u16 = 0x0040;
/// SAM flag bit (`0x0080`) marking Read 2 in paired-end sequencing.
const SAM_FLAG_READ2: u16 = 0x0080;
/// Lower 2 bits (`0b0011`) of `SideFragObs::read_dir_mask` storing directional diversity (`R1`/`R2` or SE `+`/`-`).
const DIR_MASK_BITS: u8 = 0b0011;
/// Marker bit (`0b0100`) on `SideFragObs::read_dir_mask` indicating true paired-end `R1` xor `R2` encoding.
const DIR_MASK_PE_R12: u8 = 0b0100;

const OEA_ASM_REF_FLANK_BP: u32 = crate::sv::ASM_REF_FLANK_BP;
const MAX_OEA_WINDOW_SPAN_BP: u32 = 2_400;
const FALLBACK_SHORT_CLIP_K: usize = 21;
const SYMBOLIC_LARGE_INS_SVLEN: i32 = (MAX_CONTIG_LEN as i32) + 1;
const MAX_PASS2_TIER1_READS: usize = MAX_PASS2_WINDOW_READS / 2;
const MAX_PASS2_TIER2_READS: usize = MAX_PASS2_WINDOW_READS - MAX_PASS2_TIER1_READS;
const MAX_PASS2_FRAGS_PER_SIDE: usize = 4_096;
const OEA_FALLBACK_RADIUS_BP: u32 = 64;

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
fn count_acgt_bases(seq: &[u8]) -> usize {
    seq.iter()
        .filter(|&&b| matches!(b, b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't'))
        .count()
}

/// Returns `true` when the active `ACGT` bases of `seq` exhibit low sequence complexity:
/// - `>= 75%` single-base homopolymer (`top1 / total >= 0.75`),
/// - `>= 85%` two-base composition (`(top1 + top2) / total >= 0.85`), or
/// - Shannon entropy `< 1.0` bits/bp.
#[inline]
fn is_low_complexity_acgt(seq: &[u8]) -> bool {
    let mut counts = [0usize; 4];
    for &b in seq {
        let idx = match b {
            b'A' | b'a' => 0usize,
            b'C' | b'c' => 1usize,
            b'G' | b'g' => 2usize,
            b'T' | b't' => 3usize,
            _ => continue,
        };
        if let Some(c) = counts.get_mut(idx) {
            *c = c.saturating_add(1);
        }
    }
    let total = counts.iter().copied().sum::<usize>();
    if total == 0 {
        return true;
    }
    counts.sort_unstable();
    let top1 = counts.get(3).copied().unwrap_or(0);
    let top2 = counts.get(2).copied().unwrap_or(0);
    if top1.saturating_mul(4) >= total.saturating_mul(3) {
        return true;
    }
    if top1.saturating_add(top2).saturating_mul(20) >= total.saturating_mul(17) {
        return true;
    }
    let total_f = total as f64;
    let mut entropy = 0.0f64;
    for &c in &counts {
        if c > 0 {
            let p = (c as f64) / total_f;
            entropy -= p * p.log2();
        }
    }
    entropy < 1.0 - 1e-12
}

/// Identifies `>= 10 bp` pure poly-A or poly-T (`>= 75%` `A` or `>= 75%` `T`) retrotransposon
/// 3'-tail sequences (excluding poly-G/poly-C two-color dark-cycle sequencing artifacts).
#[inline]
fn is_poly_a_or_t_tail(seq: &[u8]) -> bool {
    let mut c_a = 0usize;
    let mut c_t = 0usize;
    let mut total = 0usize;
    for &b in seq {
        match b {
            b'A' | b'a' => {
                c_a = c_a.saturating_add(1);
                total = total.saturating_add(1);
            }
            b'T' | b't' => {
                c_t = c_t.saturating_add(1);
                total = total.saturating_add(1);
            }
            b'C' | b'c' | b'G' | b'g' => {
                total = total.saturating_add(1);
            }
            _ => {}
        }
    }
    total >= 10
        && (c_a.saturating_mul(4) >= total.saturating_mul(3)
            || c_t.saturating_mul(4) >= total.saturating_mul(3))
}

/// Layer 1 platform-agnostic paired-end short-insert adapter read-through check matching
/// `sv_local::is_short_insert_adapter_readthrough` (`0 < |TLEN| < seq.len()`, `|POS - PNEXT| <= 4`,
/// `|r_aln - |TLEN|| <= 4`, 3'-only clip `>= 6 bp`, no `SA:Z:`, no internal `I`/`D >= 15 bp`).
fn is_short_insert_adapter_readthrough_bnd(
    record: &SamRecord,
    aln_start: Pos1,
    geom: CigarGeom,
) -> bool {
    if record.sequence.is_empty()
        || record.sequence.len() > MAX_SHORT_INSERT_READ_LEN_BP
        || record.sequence.as_slice() == b"*"
    {
        return false;
    }
    if (record.flags & 0x0003) != 0x0003 || (record.flags & 0x080C) != 0 {
        return false;
    }
    let is_rev = (record.flags & SAM_FLAG_REVERSE) != 0;
    let mate_is_rev = (record.flags & SAM_FLAG_MATE_REVERSE) != 0;
    if is_rev == mate_is_rev {
        return false;
    }
    if record
        .reference_name
        .as_deref()
        .is_some_and(|r| r.is_empty() || r == "*")
        || !mate_reference_is_equal(record)
    {
        return false;
    }
    if record.sa.as_deref().is_some_and(|s| !s.is_empty()) {
        return false;
    }
    let Ok(seq_len_u32) = u32::try_from(record.sequence.len()) else {
        return false;
    };
    let tlen_abs = record.template_length.unsigned_abs();
    if tlen_abs == 0 || tlen_abs >= seq_len_u32 {
        return false;
    }
    let Some(mate_start) = record.mate_alignment_start else {
        return false;
    };
    if aln_start.0 == 0 || mate_start.0 == 0 || aln_start.0.abs_diff(mate_start.0) > 4 {
        return false;
    }
    if geom.r_aln == 0 || geom.r_aln.abs_diff(tlen_abs) > 4 {
        return false;
    }
    for &(op_len, kind) in &record.cigar {
        if matches!(kind, CigarKind::Insertion | CigarKind::Deletion)
            && op_len >= SHORT_INSERT_MIN_INTERNAL_INDEL_BP
        {
            return false;
        }
    }
    (!is_rev
        && geom.trail_total >= MIN_UNCONFIRMED_SOFT_CLIP_BP
        && geom.lead_total < MIN_UNCONFIRMED_SOFT_CLIP_BP)
        || (is_rev
            && geom.lead_total >= MIN_UNCONFIRMED_SOFT_CLIP_BP
            && geom.trail_total < MIN_UNCONFIRMED_SOFT_CLIP_BP)
}

/// Checks Layer 2 (16 universal multi-platform `>= 16 bp` cores, fwd + revcomp) and Layer 3
/// (`config.adaptor`, fwd + revcomp; substring if `len >= 12`, else exact tail-prefix match)
/// against a BND `consensus_tail`.
///
/// Returns `None` if an adapter motif begins within `< 25 bp` of the breakpoint, or `Some(clean)`
/// with any far-distal (`>= 25 bp` post-breakpoint) 3' adapter tip trimmed off.
fn sanitize_consensus_tail_for_adapters(
    tail: &[u8],
    clip_is_right: bool,
    config: &Config,
) -> Option<Vec<u8>> {
    if tail.is_empty() {
        return Some(Vec::new());
    }
    let mut min_bp_dist: Option<usize> = None;
    let mut observe_dist = |d: usize| {
        min_bp_dist = Some(min_bp_dist.map_or(d, |cur| cur.min(d)));
    };
    let mut check_motif = |motif_upper: &[u8], substring_mode: bool| {
        if motif_upper.is_empty() {
            return;
        }
        if substring_mode {
            if clip_is_right {
                if let Some(pos) = find_ascii_ci_subslice(tail, motif_upper) {
                    observe_dist(pos);
                }
            } else if let Some(pos) = rfind_ascii_ci_subslice(tail, motif_upper) {
                let end = pos.saturating_add(motif_upper.len());
                observe_dist(tail.len().saturating_sub(end));
            }
        } else if clip_is_right {
            if starts_with_ascii_ci(tail, motif_upper) {
                observe_dist(0);
            }
        } else if ends_with_ascii_ci(tail, motif_upper) || starts_with_ascii_ci(tail, motif_upper) {
            observe_dist(0);
        }
    };

    for &core in MULTI_PLATFORM_ADAPTER_CORES {
        check_motif(core, true);
        let mut rc = core.to_vec();
        reverse_complement(&mut rc);
        check_motif(&rc, true);
    }
    for raw_ad in &config.adaptor {
        let trimmed = raw_ad.trim();
        if trimmed.is_empty() {
            continue;
        }
        let ad_upper: Vec<u8> = trimmed.bytes().map(|b| b.to_ascii_uppercase()).collect();
        let sub_mode = ad_upper.len() >= 12;
        check_motif(&ad_upper, sub_mode);
        let mut rc = ad_upper;
        reverse_complement(&mut rc);
        check_motif(&rc, sub_mode);
    }

    if let Some(dist) = min_bp_dist {
        if dist < MIN_PRE_ADAPTER_GENOMIC_TAIL_BP {
            return None;
        }
        if clip_is_right {
            return tail.get(..dist).map(<[u8]>::to_vec);
        }
        let start = tail.len().saturating_sub(dist);
        return tail.get(start..).map(<[u8]>::to_vec);
    }
    Some(tail.to_vec())
}

/// Checks Layer 2 and Layer 3 adapter motifs (fwd + revcomp) against non-templated `ins_side1`.
fn ins_matches_any_adapter(ins: &[u8], config: &Config) -> bool {
    if ins.is_empty() {
        return false;
    }
    for &core in MULTI_PLATFORM_ADAPTER_CORES {
        if find_ascii_ci_subslice(ins, core).is_some() {
            return true;
        }
        let mut rc = core.to_vec();
        reverse_complement(&mut rc);
        if find_ascii_ci_subslice(ins, &rc).is_some() {
            return true;
        }
    }
    for raw_ad in &config.adaptor {
        let trimmed = raw_ad.trim();
        if trimmed.is_empty() {
            continue;
        }
        let ad_upper: Vec<u8> = trimmed.bytes().map(|b| b.to_ascii_uppercase()).collect();
        let mut rc = ad_upper.clone();
        reverse_complement(&mut rc);
        if ad_upper.len() >= 12 {
            if find_ascii_ci_subslice(ins, &ad_upper).is_some()
                || find_ascii_ci_subslice(ins, &rc).is_some()
            {
                return true;
            }
        } else if starts_with_ascii_ci(ins, &ad_upper)
            || starts_with_ascii_ci(ins, &rc)
            || ends_with_ascii_ci(ins, &ad_upper)
            || ends_with_ascii_ci(ins, &rc)
        {
            return true;
        }
    }
    false
}

/// Projects a 1-based reference coordinate `target_pos` onto a `0..=seq_len` query offset
/// along `cigar` (in `O(|cigar|)`) for slicing long Tier-2 / unclipped spanning reads.
fn project_ref_pos_to_query_offset(
    cigar: &[(u32, CigarKind)],
    aln_start: Pos1,
    target_pos: Pos1,
    seq_len: usize,
) -> usize {
    let mut cur_ref = aln_start.0;
    let mut cur_q = 0usize;
    let mut seen_aligned = false;

    for &(op_len, kind) in cigar {
        let op_usize = usize::try_from(op_len).unwrap_or(0);
        match kind {
            CigarKind::HardClip | CigarKind::Pad => {}
            CigarKind::SoftClip => {
                if !seen_aligned {
                    cur_q = cur_q.saturating_add(op_usize);
                } else {
                    break;
                }
            }
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                seen_aligned = true;
                if target_pos.0 < cur_ref.saturating_add(op_len) {
                    let delta = usize::try_from(target_pos.0.saturating_sub(cur_ref)).unwrap_or(0);
                    return cur_q.saturating_add(delta).min(seq_len);
                }
                cur_ref = cur_ref.saturating_add(op_len);
                cur_q = cur_q.saturating_add(op_usize);
            }
            CigarKind::Insertion => {
                seen_aligned = true;
                if target_pos.0 <= cur_ref {
                    return cur_q.min(seq_len);
                }
                cur_q = cur_q.saturating_add(op_usize);
            }
            CigarKind::Deletion | CigarKind::Skip => {
                seen_aligned = true;
                if target_pos.0 < cur_ref.saturating_add(op_len) {
                    return cur_q.min(seq_len);
                }
                cur_ref = cur_ref.saturating_add(op_len);
            }
        }
    }
    cur_q.min(seq_len)
}

/// Slices long-read `seq` / `qual` (`> 976 bp`) to `±488 bp` around the query breakpoint `q_bp`
/// so `RetainedJunctionRead` fits strictly within `sv_score::read_fits_score_caps` (`<= 976 bp`)
/// while preserving `>= 256 bp` (`MAX_TAIL_BP`) of expected-side soft-clip bases for consensus voting.
fn slice_retained_junction_read_window(
    seq: Vec<u8>,
    qual: Vec<u8>,
    cigar: &[(u32, CigarKind)],
    aln_start: Pos1,
    bp_est: Pos1,
    clip_is_right: bool,
    expected_soft: u32,
    is_tier1: bool,
) -> (Box<[u8]>, Box<[u8]>, u32) {
    let seq_len = seq.len();
    if seq_len <= BND_RETAINED_READ_MAX_LEN_BP {
        let out_clip = if is_tier1 { expected_soft } else { 0 };
        return (seq.into_boxed_slice(), qual.into_boxed_slice(), out_clip);
    }

    let has_soft_bp = is_tier1 && expected_soft >= MIN_SA_CLIP_BP;
    let q_bp = if has_soft_bp {
        let soft_usize = usize::try_from(expected_soft).unwrap_or(0).min(seq_len);
        if clip_is_right {
            seq_len.saturating_sub(soft_usize)
        } else {
            soft_usize
        }
    } else {
        project_ref_pos_to_query_offset(cigar, aln_start, bp_est, seq_len)
    };

    let q_lo = q_bp.saturating_sub(BND_RETAINED_READ_HALF_WINDOW_BP);
    let q_hi = q_bp
        .saturating_add(BND_RETAINED_READ_HALF_WINDOW_BP)
        .min(seq_len);
    let new_clip = if has_soft_bp {
        if clip_is_right {
            u32::try_from(q_hi.saturating_sub(q_bp)).unwrap_or(0)
        } else {
            u32::try_from(q_bp.saturating_sub(q_lo)).unwrap_or(0)
        }
    } else {
        0
    };

    let sliced_seq = seq
        .get(q_lo..q_hi)
        .map_or_else(|| Box::from([]), |s| s.to_vec().into_boxed_slice());
    let sliced_qual = if qual.len() == seq_len {
        qual.get(q_lo..q_hi)
            .map_or_else(|| Box::from([]), |q| q.to_vec().into_boxed_slice())
    } else {
        Box::from([])
    };
    (sliced_seq, sliced_qual, new_clip)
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
    mut sa_seg_drops: Option<&mut u64>,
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

    let max_segs = crate::sv::max_sa_segments_for_read(rec.sequence.len());
    let mut seg_buf = Vec::with_capacity(16);
    seg_buf.push(self_seg);

    for raw_entry in sa_str.split(';') {
        if raw_entry.is_empty() {
            continue;
        }
        if seg_buf.len() >= max_segs {
            if let Some(d) = sa_seg_drops.as_deref_mut() {
                *d = d.saturating_add(1);
            }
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
            UNMATCHED_SA_TID_SENTINEL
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
        seg_buf.push(SaSeg {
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
        });
    }

    if seg_buf.len() < 2 {
        return None;
    }
    let active_segs = seg_buf.as_mut_slice();
    active_segs
        .sort_unstable_by_key(|s| (s.q_start, s.q_end, s.tid, s.r_start, s.r_end, !s.is_self));

    // Deduplicate any self-echoed SA segment identical to `self_seg`.
    let mut write_idx = 0usize;
    for read_idx in 1..active_segs.len() {
        let Some(&cur) = active_segs.get(read_idx) else {
            continue;
        };
        let same = active_segs.get(write_idx).is_some_and(|prev| {
            prev.tid == cur.tid
                && prev.q_start == cur.q_start
                && prev.q_end == cur.q_end
                && prev.r_start == cur.r_start
                && prev.r_end == cur.r_end
                && prev.is_rev == cur.is_rev
        });
        if same {
            if let Some(prev) = active_segs.get_mut(write_idx) {
                prev.is_self |= cur.is_self;
                prev.mapq = prev.mapq.max(cur.mapq);
            }
        } else {
            write_idx += 1;
            if let Some(dst) = active_segs.get_mut(write_idx) {
                *dst = cur;
            }
        }
    }
    let dedup_len = write_idx + 1;
    if dedup_len < 2 {
        return None;
    }
    let segments = active_segs.get(..dedup_len)?;

    // Suppress internal transduced-MEI 3-hop `chrA -> chrSrc(<= 2 kbp) -> chrA` transitions.
    let mut suppressed_internal_hop = Vec::new();
    if segments.len() >= 3 {
        suppressed_internal_hop.resize(segments.len(), false);
        for mid_idx in 1..segments.len().saturating_sub(1) {
            let (Some(&s_left), Some(&s_mid), Some(&s_right)) = (
                segments.get(mid_idx.saturating_sub(1)),
                segments.get(mid_idx),
                segments.get(mid_idx.saturating_add(1)),
            ) else {
                continue;
            };
            if s_left.tid == UNMATCHED_SA_TID_SENTINEL
                || s_left.tid != s_right.tid
                || s_left.is_rev != s_right.is_rev
            {
                continue;
            }
            let dq_in = i64::from(s_mid.q_start) - i64::from(s_left.q_end);
            let dq_out = i64::from(s_right.q_start) - i64::from(s_mid.q_end);
            if !(-MAX_SA_QUERY_OVERLAP_BP..=MAX_SA_QUERY_INSERT_GAP_BP).contains(&dq_in)
                || !(-MAX_SA_QUERY_OVERLAP_BP..=MAX_SA_QUERY_INSERT_GAP_BP).contains(&dq_out)
            {
                continue;
            }
            let mid_r_span = s_mid.r_end.saturating_sub(s_mid.r_start).saturating_add(1);
            let mid_q_span = s_mid.q_end.saturating_sub(s_mid.q_start);
            if mid_r_span > MAX_MEI_TRANSDUCTION_HOP_BP || mid_q_span > MAX_MEI_TRANSDUCTION_HOP_BP
            {
                continue;
            }
            let (bp_left, _, _) = s_left.exit_3prime();
            let (bp_right, _, _) = s_right.entry_5prime();
            if bp_left.0.abs_diff(bp_right.0) > MAX_MEI_TSD_RETURN_SPAN_BP {
                continue;
            }
            if s_mid.tid == s_left.tid
                && s_mid.r_start.abs_diff(bp_left.0) <= MAX_MEI_TRANSDUCTION_HOP_BP
            {
                continue;
            }
            if let Some(slot) = suppressed_internal_hop.get_mut(mid_idx) {
                *slot = true;
            }
        }
    }

    for (pair_idx, pair) in segments.windows(2).enumerate() {
        if suppressed_internal_hop
            .get(pair_idx)
            .copied()
            .unwrap_or(false)
            || suppressed_internal_hop
                .get(pair_idx.saturating_add(1))
                .copied()
                .unwrap_or(false)
        {
            continue;
        }
        let (Some(&prev), Some(&next)) = (pair.first(), pair.get(1)) else {
            continue;
        };
        if prev.tid == UNMATCHED_SA_TID_SENTINEL || next.tid == UNMATCHED_SA_TID_SENTINEL {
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
    max_normal_tlen: u32,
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
        let is_proper = (rec.flags & SAM_FLAG_PROPER_PAIR) != 0;
        let abs_tlen = rec.template_length.unsigned_abs();
        if !is_discordant_intra_pair(
            is_proper,
            rec_is_rev,
            mate_is_rev,
            aln_start,
            Pos1(aln_end_u32),
            mate_start,
            abs_tlen,
            Some(max_normal_tlen),
        ) {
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
    if self_tid == mate_tid
        && (bp_self == bp_mate
            || (rec_is_rev == mate_is_rev && bp_self.0.abs_diff(bp_mate.0) < MIN_INTRA_SA_SPAN_BP))
    {
        return false;
    }
    let raw_orient = BndOrientation::from_dp_strands(rec_is_rev, mate_is_rev);
    let (t1, p1, t2, p2, orient) =
        BndOrientation::canonical_pair_key(self_tid, bp_self, mate_tid, bp_mate, raw_orient);
    t1 == cand.tid1
        && t2 == cand.tid2
        && orient == cand.orient
        && p1.0.abs_diff(cand.bp1_est.0) <= radius
        && p2.0.abs_diff(cand.bp2_est.0) <= radius
}

/// Checks whether a single CRAM path exceeds the CRAI collapsed-repeat hard-skip
/// threshold (`SinkGuardConfig::crai_sv_rescan_hard_skip_slices_1kb` = `64`) on `[win_start, win_end]`.
pub(crate) fn single_bam_trips_crai_sink(
    single_bam: &Path,
    chr: &str,
    win_start: Pos1,
    win_end: Pos1,
    sink_cfg: &SinkGuardConfig,
    config: &Config,
) -> bool {
    if chr.is_empty() || win_end < win_start {
        return false;
    }
    let Some((ov_slices, _ov_bytes)) =
        cram_slice_density_in_window(single_bam, chr, win_start, win_end, config)
    else {
        return false;
    };
    let span_bp = win_end.0.saturating_sub(win_start.0).saturating_add(1);
    let base_window_bp = CRAI_SINK_REF_SPAN_BP;
    let norm_slices = if span_bp <= base_window_bp {
        u32::try_from(ov_slices).unwrap_or(u32::MAX)
    } else {
        let scaled = (ov_slices as u128)
            .saturating_mul(u128::from(base_window_bp))
            .div_ceil(u128::from(span_bp));
        u32::try_from(scaled).unwrap_or(u32::MAX)
    };
    should_hard_skip_sv_rescan(sink_cfg, norm_slices)
}

/// Minimum spanning reference depth (`4`) activating unbridged OEA `4,097` phasing-collapse
/// and single-sample low-AF filters (preserves homozygous `ref_depth == 0` novel insertions).
const MIN_UNBRIDGED_OEA_REF_DEPTH: u32 = 4;
/// Minimum unrounded mean base quality (`26.0`) required on ref-covered unbridged OEA `4,097`
/// fallback calls (`2.0` Phred below `HG002` het TP `chr9:79122682` `mean_qual = 27.9787`;
/// cuts `95.15%` of Illumina SBS post-poly-A phasing-collapse FPs at `0/9` TP loss).
const MIN_UNBRIDGED_OEA_REF_COVERED_MEAN_QUAL: f64 = 26.0;
/// Minimum allele fraction (`0.15`) for low-VD (`< 6`) ref-covered single-sample unbridged OEA calls.
const MIN_SINGLE_UNBRIDGED_OEA_AF: f64 = 0.15;
/// Variant-depth ceiling (`6`) below which `af < 0.15` single-sample ref-covered unbridged OEA calls are rejected.
const MIN_SINGLE_UNBRIDGED_OEA_LOW_AF_VD: u32 = 6;
/// Maximum split-read count (`4`) subject to the low-SR single-sample PE `MAPQ` guard.
const MIN_SINGLE_PE_LOW_SR_MAX_SR: u32 = 4;
/// Aligner-safe minimum partner mean `MAPQ` (`35.0`) when `sr <= 4` on single-sample PE `PASS` BNDs
/// (preserves `HG002` `SR=15` `VRBND_8245`, BWA-MEM `C03-D1`, Onso `C11-D1`, and Bowtie2 `MQ <= 42`).
const MIN_SINGLE_PE_LOW_SR_MAPQ: f64 = 35.0;
/// Aligner-safe minimum partner mean `MAPQ` (`40.0`) when `sr <= 1` on single-sample PE `PASS` BNDs.
const MIN_SINGLE_PE_VERY_LOW_SR_MAPQ: f64 = 40.0;
/// Minimum discordant span-pair count (`6`) for `sr == 0` single-sample PE `PASS` BNDs.
const MIN_SINGLE_PE_DP_ONLY_SP: u32 = 6;
/// Number of LRU slots retained inside each worker's [`Pass2WindowCache`].
const PASS2_WIN_CACHE_SLOTS: usize = 4;
/// Downstream read-ahead padding (`8,192 bp`) used when filling non-truncated [`Pass2WindowCache`] slabs.
const PASS2_WIN_CACHE_SLAB_PAD_BP: u32 = 8_192;
/// Total decoded-read cache budget (`32 MiB`) divided across Pass 2 worker threads (capped at
/// `8 MiB` per worker; disabled when `< 1 MiB` per worker above `32` threads).
const PASS2_WIN_CACHE_TOTAL_BYTES: usize = 32 * 1024 * 1024;
/// Minimum per-worker [`Pass2WindowCache`] byte cap (`1 MiB`).
const PASS2_WIN_CACHE_MIN_BYTES: usize = 1024 * 1024;
/// Maximum per-worker [`Pass2WindowCache`] byte cap (`8 MiB`).
const PASS2_WIN_CACHE_MAX_BYTES: usize = 8 * 1024 * 1024;
/// Minimum `max_retained_bytes` (`4 MiB`) enabling multi-item Wave A chunking.
const PASS2_MULTI_ITEM_MIN_RETAINED_BYTES: usize = 4 * 1024 * 1024;
/// Maximum bounded chunk width (`32`) dispatched per intra-contig parallel Pass 2 wave.
const PASS2_MAX_PARALLEL_CHUNK_LEN: usize = 32;
/// Spatial separation (`2 * OEA_ASM_REF_FLANK_BP + OEA_LOCAL_SV_DEDUP_RADIUS_BP = 896 bp`)
/// partitioning `tid_loci` into independent OEA rescue components for deterministic parallelism.
const OEA_COMPONENT_GAP_BP: u32 = OEA_ASM_REF_FLANK_BP
    .saturating_mul(2)
    .saturating_add(OEA_LOCAL_SV_DEDUP_RADIUS_BP);

/// Checks whether ANY non-empty path in `bam_paths` (without `:` re-joining, so filenames
/// containing `:` remain safe) trips the index collapsed-repeat sink guard: `.cram` dispatches to
/// [`single_bam_trips_crai_sink`] and `.bam` dispatches to [`crate::bam::bam_window_trips_pass2_sink`].
pub(crate) fn bam_paths_trip_index_sink(
    bam_paths: &[String],
    chr: &str,
    win_start: Pos1,
    win_end: Pos1,
    sink_cfg: &SinkGuardConfig,
    config: &Config,
) -> bool {
    if bam_paths.is_empty() || chr.is_empty() || win_end < win_start {
        return false;
    }
    bam_paths
        .iter()
        .filter(|s| !s.is_empty())
        .any(|single_bam| {
            let path = Path::new(single_bam.as_str());
            if crate::bam::is_cram_path(path) {
                single_bam_trips_crai_sink(path, chr, win_start, win_end, sink_cfg, config)
            } else {
                crate::bam::bam_window_trips_pass2_sink(
                    path, chr, win_start, win_end, sink_cfg, config,
                )
            }
        })
}

/// Checks whether ANY `:`-separated CRAM/BAM in `bam_spec` trips the Pass 2 sink guard:
/// dispatches `.cram` to [`single_bam_trips_crai_sink`] (shared with Pass 1) and `.bam` to
/// [`crate::bam::bam_window_trips_pass2_sink`] (Pass-2-only leaf-bin compressed bytes + cached
/// `MAPQ <= 5` / satellite `MAPQ < 40` probe).
pub(crate) fn window_trips_index_sink(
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
    split_colon_bam_paths(bam_spec).into_iter().any(|raw_sub| {
        let path = Path::new(raw_sub);
        if crate::bam::is_cram_path(path) {
            single_bam_trips_crai_sink(path, chr, win_start, win_end, sink_cfg, config)
        } else {
            crate::bam::bam_window_trips_pass2_sink(path, chr, win_start, win_end, sink_cfg, config)
        }
    })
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
        let in_mem = reference.loaded_regions.iter().any(|lr| lr.chr == chr)
            || reference.reference_sequences.contains_key(chr);
        if !in_mem
            && resolve_fasta_fai_path(Path::new(&config.reference)).exists()
            && resolve_contig_len(chr, 0, config) == 0
        {
            return Ok(None);
        }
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

#[inline]
fn validate_pass2_streamed_record(
    rec: &SamRecord,
    include_placed_oea: bool,
    reject_dup: bool,
) -> Option<Pos1> {
    let reject_mask = if reject_dup {
        REJECT_RECORD_MASK | SAM_FLAG_DUP
    } else {
        REJECT_RECORD_MASK
    };
    if (rec.flags & reject_mask) != 0 {
        return None;
    }
    if (rec.flags & SAM_FLAG_UNMAPPED) != 0 {
        if !include_placed_oea || !is_placed_oea_flags_with_dup(rec.flags, reject_dup) {
            return None;
        }
    }
    if rec.sequence.is_empty() || rec.sequence.as_slice() == b"*" {
        return None;
    }
    if !rec.quality_scores.is_empty() && rec.quality_scores.len() != rec.sequence.len() {
        return None;
    }
    let aln_start = rec.alignment_start?;
    if aln_start.0 == 0 || u64::from(aln_start.0) > i32::MAX as u64 {
        return None;
    }
    Some(aln_start)
}

/// Streams up to `scan_cap` ([`MAX_PASS2_SCAN_READS`] = `16,384`) valid alignment records
/// partitioned evenly across all `:`-separated sub-BAMs/CRAMs in `bam_spec` overlapping
/// `[win_start, win_end]`, dropping non-retained records immediately.
///
/// If a sub-BAM truncates at its per-sub-BAM `sub_cap` before reaching
/// `last_aln_start >= anchor_pos + 16`, executes ONE focused fallback query on that sub-BAM over
/// `[anchor_pos - fallback_radius, anchor_pos + fallback_radius]` (clamped to
/// `[win_start, win_end]`, up to `sub_cap` new records), lazily materializing `seen_records` to
/// deduplicate already-visited records by `(qname_hash, flags, aln_start)`.
#[inline]
fn pass2_side_paths<'a>(config: &'a Config, is_bam2: bool, bam_spec: &'a str) -> Vec<&'a str> {
    let tagged = if is_bam2 {
        &config.hybrid_bam2_inputs
    } else {
        &config.hybrid_bam1_inputs
    };
    if !tagged.is_empty() {
        tagged.iter().map(|t| t.path.as_str()).collect()
    } else {
        split_colon_bam_paths(bam_spec)
    }
}

#[inline]
fn resolve_pass2_platform_binding(
    is_bam2: bool,
    sub_idx: usize,
    config: &Config,
) -> Option<crate::hybrid::BamPlatformBinding> {
    if !config.hybrid_active() {
        return None;
    }
    config
        .hybrid_plan
        .as_ref()?
        .binding(is_bam2, sub_idx)
        .cloned()
}

#[allow(clippy::too_many_arguments)]
fn stream_window_records_with_fallback(
    bam_spec: &str,
    is_bam2: bool,
    chr: &str,
    win_start: Pos1,
    win_end: Pos1,
    anchor_pos: Pos1,
    fallback_radius: u32,
    include_placed_oea: bool,
    scan_cap: usize,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
    mut on_record: impl FnMut(SamRecord, Pos1, u64),
) -> Result<bool, VardictError> {
    if bam_spec.is_empty() || chr.is_empty() || win_end < win_start || scan_cap == 0 {
        return Ok(false);
    }
    let sub_paths = pass2_side_paths(config, is_bam2, bam_spec);
    if sub_paths.is_empty() {
        return Ok(false);
    }
    let reject_dup = (config.flag_filter & u32::from(SAM_FLAG_DUP)) != 0;
    let prefilter = BamPreFilter::from_config(config).with_allow_placed_oea(include_placed_oea);
    let anchor_reach = anchor_pos.0.saturating_add(16);
    let fb_lo = anchor_pos
        .0
        .saturating_sub(fallback_radius)
        .max(win_start.0);
    let fb_hi = anchor_pos.0.saturating_add(fallback_radius).min(win_end.0);

    let num_subs = sub_paths.len();
    let base_sub_cap = scan_cap / num_subs;
    let rem_sub_cap = scan_cap % num_subs;
    let mut sub_keys: Vec<(u64, u16, u32)> = Vec::new();
    let mut any_scan_truncated = false;
    let mut sa_tag_drops = 0u64;

    for (sub_idx, raw_sub) in sub_paths.into_iter().enumerate() {
        let sub_cap = base_sub_cap
            .saturating_add(usize::from(sub_idx < rem_sub_cap))
            .max(1);
        sub_keys.clear();
        let mut sub_scanned = 0usize;
        let mut sub_last_aln_start = 0u32;
        let mut sub_need_fallback = false;

        let mut feed = query_region_iter_with_prefilter(
            Path::new(raw_sub),
            chr,
            win_start.to_zero_based(),
            Pos0(win_end.0),
            config,
            prefilter,
        )?;
        let plat_binding = resolve_pass2_platform_binding(is_bam2, sub_idx, config);
        feed.set_platform_binding(plat_binding.clone());
        let mut rec_buf = SamRecord::new();
        while feed.next_into(&mut rec_buf)? {
            if config.hybrid_active() && rec_buf.platform == Some(crate::hybrid::PlatformTag::Rna) {
                continue;
            }
            let rec_sa_dropped = feed.last_sa_tag_dropped();
            let Some(aln_start) =
                validate_pass2_streamed_record(&rec_buf, include_placed_oea, reject_dup)
            else {
                continue;
            };
            if sub_scanned >= sub_cap {
                any_scan_truncated = true;
                if sub_last_aln_start < anchor_reach && fb_lo <= fb_hi {
                    sub_need_fallback = true;
                }
                break;
            }
            if rec_sa_dropped {
                sa_tag_drops = sa_tag_drops.saturating_add(1);
            }
            sub_scanned = sub_scanned.saturating_add(1);
            sub_last_aln_start = sub_last_aln_start.max(aln_start.0);
            let qh = qname_hash(&rec_buf.name);
            sub_keys.push((qh, rec_buf.flags, aln_start.0));
            on_record(std::mem::take(&mut rec_buf), aln_start, qh);
        }

        if sub_need_fallback && fb_lo <= fb_hi {
            let mut seen_records: BTreeSet<(u64, u16, u32)> = sub_keys.drain(..).collect();
            let fb_start0 = Pos1(fb_lo).to_zero_based();
            let fb_end0 = Pos0(fb_hi);
            let mut fb_scanned = 0usize;
            let mut fb_feed = query_region_iter_with_prefilter(
                Path::new(raw_sub),
                chr,
                fb_start0,
                fb_end0,
                config,
                prefilter,
            )?;
            fb_feed.set_platform_binding(plat_binding);
            while fb_feed.next_into(&mut rec_buf)? {
                if config.hybrid_active()
                    && rec_buf.platform == Some(crate::hybrid::PlatformTag::Rna)
                {
                    continue;
                }
                let rec_sa_dropped = fb_feed.last_sa_tag_dropped();
                let Some(aln_start) =
                    validate_pass2_streamed_record(&rec_buf, include_placed_oea, reject_dup)
                else {
                    continue;
                };
                if fb_scanned >= sub_cap {
                    any_scan_truncated = true;
                    break;
                }
                let qh = qname_hash(&rec_buf.name);
                if !seen_records.insert((qh, rec_buf.flags, aln_start.0)) {
                    continue;
                }
                if rec_sa_dropped {
                    sa_tag_drops = sa_tag_drops.saturating_add(1);
                }
                fb_scanned = fb_scanned.saturating_add(1);
                on_record(std::mem::take(&mut rec_buf), aln_start, qh);
            }
        }
    }

    if sa_tag_drops > 0 {
        if let Some(tel) = sv_caps {
            let loc = format!("{chr}:{}-{}", win_start.0, win_end.0);
            tel.record(
                SvCapCategory::BamAuxTagOrOeaCapped,
                sa_tag_drops,
                Some(&loc),
            );
        }
    }

    Ok(any_scan_truncated)
}

#[derive(Clone)]
struct CachedPass2Record {
    rec: SamRecord,
    aln_start: Pos1,
    aln_end: Pos1,
    qh: u64,
    sa_tag_dropped: bool,
}

#[derive(Clone)]
struct Pass2WindowCacheEntry {
    bam_spec: String,
    is_bam2: bool,
    chr: String,
    include_placed_oea: bool,
    span_start: Pos1,
    span_end: Pos1,
    records: Vec<CachedPass2Record>,
    approx_bytes: usize,
}

/// Per-worker bounded LRU slab cache reusing non-truncated decoded BAM/CRAM spans across
/// overlapping Pass 2 windows (dropped cleanly at each contig boundary).
struct Pass2WindowCache {
    enabled: bool,
    max_bytes: usize,
    total_bytes: usize,
    entries: Vec<Pass2WindowCacheEntry>,
}

impl Pass2WindowCache {
    fn new(effective_threads: usize, max_retained_bytes: usize) -> Self {
        let per_worker = PASS2_WIN_CACHE_TOTAL_BYTES / effective_threads.max(1);
        let max_bytes = per_worker.min(PASS2_WIN_CACHE_MAX_BYTES);
        let enabled = max_retained_bytes >= PASS2_WIN_CACHE_MIN_BYTES
            && per_worker >= PASS2_WIN_CACHE_MIN_BYTES;
        Self {
            enabled,
            max_bytes,
            total_bytes: 0,
            entries: Vec::new(),
        }
    }

    fn approx_record_bytes(rec: &SamRecord) -> usize {
        std::mem::size_of::<CachedPass2Record>()
            .saturating_add(rec.name.capacity())
            .saturating_add(rec.sequence.capacity())
            .saturating_add(rec.quality_scores.capacity())
            .saturating_add(
                rec.cigar
                    .capacity()
                    .saturating_mul(std::mem::size_of::<(u32, CigarKind)>()),
            )
            .saturating_add(rec.reference_name.as_ref().map_or(0, String::capacity))
            .saturating_add(rec.mate_reference_name.as_ref().map_or(0, String::capacity))
            .saturating_add(rec.sa.as_ref().map_or(0, String::capacity))
            .saturating_add(rec.mc.as_ref().map_or(0, String::capacity))
            .saturating_add(rec.mm.as_ref().map_or(0, Vec::capacity))
            .saturating_add(rec.ml.as_ref().map_or(0, Vec::capacity))
            .saturating_add(rec.consensus_bases.approx_heap_bytes())
    }

    fn find_covering_idx(
        &mut self,
        bam_spec: &str,
        is_bam2: bool,
        chr: &str,
        include_placed_oea: bool,
        win_start: Pos1,
        win_end: Pos1,
    ) -> Option<usize> {
        let pos = self.entries.iter().position(|e| {
            e.bam_spec == bam_spec
                && e.is_bam2 == is_bam2
                && e.chr == chr
                && e.include_placed_oea == include_placed_oea
                && win_start >= e.span_start
                && win_end <= e.span_end
        })?;
        // Promote hit to MRU tail without reallocating records.
        let last = self.entries.len().saturating_sub(1);
        if pos != last {
            let entry = self.entries.remove(pos);
            self.entries.push(entry);
        }
        Some(self.entries.len().saturating_sub(1))
    }

    fn insert(&mut self, entry: Pass2WindowCacheEntry) {
        if !self.enabled || entry.approx_bytes > self.max_bytes {
            return;
        }
        while !self.entries.is_empty()
            && (self.entries.len() >= PASS2_WIN_CACHE_SLOTS
                || self.total_bytes.saturating_add(entry.approx_bytes) > self.max_bytes)
        {
            let evicted = self.entries.remove(0);
            self.total_bytes = self.total_bytes.saturating_sub(evicted.approx_bytes);
        }
        self.total_bytes = self.total_bytes.saturating_add(entry.approx_bytes);
        self.entries.push(entry);
    }
}

#[inline]
fn record_aln_end_for_cache(rec: &SamRecord, aln_start: Pos1) -> Pos1 {
    if (rec.flags & SAM_FLAG_UNMAPPED) != 0 {
        return aln_start;
    }
    if let Some(geom) = parse_cigar_ops_geom(&rec.cigar) {
        Pos1(
            aln_start
                .0
                .saturating_add(geom.r_aln.saturating_sub(1))
                .min(i32::MAX as u32),
        )
    } else {
        rec.alignment_end.unwrap_or(aln_start).max(aln_start)
    }
}

#[allow(clippy::too_many_arguments)]
fn stream_window_records_cached(
    bam_spec: &str,
    is_bam2: bool,
    chr: &str,
    chr_len: u32,
    win_start: Pos1,
    win_end: Pos1,
    anchor_pos: Pos1,
    fallback_radius: u32,
    include_placed_oea: bool,
    scan_cap: usize,
    sink_cfg: &SinkGuardConfig,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
    cache_opt: Option<&mut Pass2WindowCache>,
    mut on_record: impl FnMut(SamRecord, Pos1, u64),
) -> Result<bool, VardictError> {
    let Some(cache) = cache_opt.filter(|c| c.enabled && scan_cap == MAX_PASS2_SCAN_READS) else {
        return stream_window_records_with_fallback(
            bam_spec,
            is_bam2,
            chr,
            win_start,
            win_end,
            anchor_pos,
            fallback_radius,
            include_placed_oea,
            scan_cap,
            config,
            sv_caps,
            on_record,
        );
    };
    if bam_spec.is_empty() || chr.is_empty() || win_end < win_start {
        return Ok(false);
    }

    let replay_entry = |entry: &Pass2WindowCacheEntry,
                        on_rec: &mut dyn FnMut(SamRecord, Pos1, u64)| {
        let mut sa_tag_drops = 0u64;
        for cr in &entry.records {
            if cr.aln_start <= win_end && cr.aln_end >= win_start {
                if cr.sa_tag_dropped {
                    sa_tag_drops = sa_tag_drops.saturating_add(1);
                }
                on_rec(cr.rec.clone(), cr.aln_start, cr.qh);
            }
        }
        if sa_tag_drops > 0 {
            if let Some(tel) = sv_caps {
                let loc = format!("{chr}:{}-{}", win_start.0, win_end.0);
                tel.record(
                    SvCapCategory::BamAuxTagOrOeaCapped,
                    sa_tag_drops,
                    Some(&loc),
                );
            }
        }
    };

    if let Some(idx) = cache.find_covering_idx(
        bam_spec,
        is_bam2,
        chr,
        include_placed_oea,
        win_start,
        win_end,
    ) {
        if let Some(entry) = cache.entries.get(idx) {
            replay_entry(entry, &mut on_record);
            return Ok(false);
        }
    }

    let raw_slab_end = win_end
        .0
        .saturating_add(PASS2_WIN_CACHE_SLAB_PAD_BP)
        .min(i32::MAX as u32);
    let slab_end_u32 = if chr_len > 0 {
        raw_slab_end.min(chr_len).max(win_end.0)
    } else {
        raw_slab_end.max(win_end.0)
    };
    let slab_end = Pos1(slab_end_u32);
    let sub_paths = pass2_side_paths(config, is_bam2, bam_spec);
    if !sub_paths.is_empty()
        && !window_trips_index_sink(bam_spec, chr, win_start, slab_end, sink_cfg, config)
    {
        let reject_dup = (config.flag_filter & u32::from(SAM_FLAG_DUP)) != 0;
        let prefilter = BamPreFilter::from_config(config).with_allow_placed_oea(include_placed_oea);
        let num_subs = sub_paths.len();
        let base_sub_cap = scan_cap / num_subs;
        let rem_sub_cap = scan_cap % num_subs;
        let mut slab_records: Vec<CachedPass2Record> = Vec::new();
        let mut slab_bytes = std::mem::size_of::<Pass2WindowCacheEntry>()
            .saturating_add(bam_spec.len())
            .saturating_add(chr.len());
        let mut fill_ok = true;
        let mut rec_buf = SamRecord::new();

        'fill: for (sub_idx, raw_sub) in sub_paths.into_iter().enumerate() {
            let sub_cap = base_sub_cap
                .saturating_add(usize::from(sub_idx < rem_sub_cap))
                .max(1);
            let Ok(mut feed) = query_region_iter_with_prefilter(
                Path::new(raw_sub),
                chr,
                win_start.to_zero_based(),
                Pos0(slab_end.0),
                config,
                prefilter,
            ) else {
                fill_ok = false;
                break 'fill;
            };
            feed.set_platform_binding(resolve_pass2_platform_binding(is_bam2, sub_idx, config));
            let mut sub_scanned = 0usize;
            loop {
                match feed.next_into(&mut rec_buf) {
                    Ok(true) => {}
                    Ok(false) => break,
                    Err(_) => {
                        fill_ok = false;
                        break 'fill;
                    }
                }
                if config.hybrid_active()
                    && rec_buf.platform == Some(crate::hybrid::PlatformTag::Rna)
                {
                    continue;
                }
                let sa_tag_dropped = feed.last_sa_tag_dropped();
                let Some(aln_start) =
                    validate_pass2_streamed_record(&rec_buf, include_placed_oea, reject_dup)
                else {
                    continue;
                };
                if sub_scanned >= sub_cap {
                    fill_ok = false;
                    break 'fill;
                }
                let approx_bytes = Pass2WindowCache::approx_record_bytes(&rec_buf);
                let next_bytes = slab_bytes.saturating_add(approx_bytes);
                if next_bytes > cache.max_bytes {
                    fill_ok = false;
                    break 'fill;
                }
                sub_scanned = sub_scanned.saturating_add(1);
                slab_bytes = next_bytes;
                let aln_end = record_aln_end_for_cache(&rec_buf, aln_start);
                let qh = qname_hash(&rec_buf.name);
                slab_records.push(CachedPass2Record {
                    rec: std::mem::take(&mut rec_buf),
                    aln_start,
                    aln_end,
                    qh,
                    sa_tag_dropped,
                });
            }
        }

        if fill_ok {
            let mut entry_bytes = slab_bytes;
            let extra_cap_bytes = slab_records
                .capacity()
                .saturating_sub(slab_records.len())
                .saturating_mul(std::mem::size_of::<CachedPass2Record>());
            entry_bytes = entry_bytes.saturating_add(extra_cap_bytes);
            if entry_bytes > cache.max_bytes {
                slab_records.shrink_to_fit();
                entry_bytes = slab_bytes.saturating_add(
                    slab_records
                        .capacity()
                        .saturating_sub(slab_records.len())
                        .saturating_mul(std::mem::size_of::<CachedPass2Record>()),
                );
            }
            let entry = Pass2WindowCacheEntry {
                bam_spec: bam_spec.to_string(),
                is_bam2,
                chr: chr.to_string(),
                include_placed_oea,
                span_start: win_start,
                span_end: slab_end,
                records: slab_records,
                approx_bytes: entry_bytes,
            };
            if entry.approx_bytes <= cache.max_bytes {
                replay_entry(&entry, &mut on_record);
                cache.insert(entry);
                return Ok(false);
            }
        }
    }

    stream_window_records_with_fallback(
        bam_spec,
        is_bam2,
        chr,
        win_start,
        win_end,
        anchor_pos,
        fallback_radius,
        include_placed_oea,
        scan_cap,
        config,
        sv_caps,
        on_record,
    )
}

/// Checks whether a new item with priority `key` enters a bounded priority buffer `buf` of
/// capacity `cap`, returning:
/// - `None` if `buf` is full and all existing items have priority `>= key` (zero allocation!),
/// - `Some(None)` if `buf.len() < cap` (append), or
/// - `Some(Some(idx))` if `buf[idx]` holds the lowest-priority item (`< key`) to overwrite.
#[inline]
fn slot_for_bounded_priority<K: Ord, V>(
    buf: &[(usize, K, V)],
    cap: usize,
    key: &K,
) -> Option<Option<usize>> {
    if cap == 0 {
        return None;
    }
    if buf.len() < cap {
        return Some(None);
    }
    let mut worst_idx = 0usize;
    for (idx, (_, k, _)) in buf.iter().enumerate().skip(1) {
        let replace_worst = match (buf.get(worst_idx), buf.get(idx)) {
            (Some((w_seq, w_k, _)), Some((c_seq, _, _))) => k < w_k || (k == w_k && c_seq > w_seq),
            _ => false,
        };
        if replace_worst {
            worst_idx = idx;
        }
    }
    if buf.get(worst_idx).is_some_and(|(_, w_k, _)| key > w_k) {
        Some(Some(worst_idx))
    } else {
        None
    }
}

#[derive(Clone, Copy, Debug)]
struct CompactPileupObs {
    qname_hash: u64,
    aln_start: u32,
    aln_end: u32,
    lead_total: u16,
    trail_total: u16,
    mean_qual: f64,
    mapq: u8,
    is_rev: bool,
    platform: Option<crate::hybrid::PlatformTag>,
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
    read_dir_mask: u8,
    mapq: u8,
    mate_is_rev: Option<bool>,
    mate_mapq: Option<u8>,
    mean_qual: f64,
    platform: Option<crate::hybrid::PlatformTag>,
}

#[derive(Clone, Debug)]
struct SideWindowEvidence {
    refined_pos: Pos1,
    ref_seq: Vec<u8>,
    ref_start: Pos1,
    consensus_tail: Vec<u8>,
    tumor_frags: BTreeMap<u64, SideFragObs>,
    normal_frags: BTreeMap<u64, SideFragObs>,
    tumor_pileup_obs: Vec<CompactPileupObs>,
    normal_pileup_obs: Vec<CompactPileupObs>,
    retained_reads: Vec<RetainedJunctionRead>,
}

impl SideWindowEvidence {
    #[inline]
    fn metadata_approx_bytes(
        ref_seq_cap: usize,
        tail_cap: usize,
        tumor_frags_len: usize,
        normal_frags_len: usize,
        tumor_pileup_cap: usize,
        normal_pileup_cap: usize,
    ) -> usize {
        let frag_entry_bytes =
            std::mem::size_of::<(u64, SideFragObs)>().saturating_add(BTREE_ENTRY_OVERHEAD_BYTES);
        std::mem::size_of::<Self>()
            .saturating_add(ref_seq_cap)
            .saturating_add(tail_cap)
            .saturating_add(tumor_frags_len.saturating_mul(frag_entry_bytes))
            .saturating_add(normal_frags_len.saturating_mul(frag_entry_bytes))
            .saturating_add(
                tumor_pileup_cap.saturating_mul(std::mem::size_of::<CompactPileupObs>()),
            )
            .saturating_add(
                normal_pileup_cap.saturating_mul(std::mem::size_of::<CompactPileupObs>()),
            )
    }

    #[inline]
    fn approx_bytes(&self) -> usize {
        let base = Self::metadata_approx_bytes(
            self.ref_seq.capacity(),
            self.consensus_tail.capacity(),
            self.tumor_frags.len(),
            self.normal_frags.len(),
            self.tumor_pileup_obs.capacity(),
            self.normal_pileup_obs.capacity(),
        );
        let read_bytes: usize = self
            .retained_reads
            .iter()
            .map(RetainedJunctionRead::approx_bytes)
            .sum();
        let slack_vec_bytes = self
            .retained_reads
            .capacity()
            .saturating_sub(self.retained_reads.len())
            .saturating_mul(std::mem::size_of::<RetainedJunctionRead>());
        base.saturating_add(read_bytes)
            .saturating_add(slack_vec_bytes)
    }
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
/// across retained Tumor reads soft-clipped on `clip_is_right` within `±1 bp` of `refined_pos`,
/// shifting each read's start offset by `clip_pos - refined_pos` so `±1 bp` clips align in phase.
#[cfg(test)]
fn build_consensus_soft_clip_tail(
    retained: &[RetainedJunctionRead],
    refined_pos: Pos1,
    clip_is_right: bool,
) -> Vec<u8> {
    build_consensus_soft_clip_tail_with_mq(retained, refined_pos, clip_is_right, false)
}

fn build_consensus_soft_clip_tail_with_mq(
    retained: &[RetainedJunctionRead],
    refined_pos: Pos1,
    clip_is_right: bool,
    allow_low_mq_partner: bool,
) -> Vec<u8> {
    const MAX_TAIL_BP: usize = 256;
    // Per offset `d` moving outward from `refined_pos`: `(counts[4], qual_sums[4], sa_votes[4])`.
    let mut tallies = Vec::<([u32; 4], [u32; 4], [u32; 4])>::new();

    for r in retained {
        if !r.is_tumor {
            continue;
        }
        if r.mapq < MIN_CLIP_VOTE_MAPQ && !r.sa_matched && !allow_low_mq_partner {
            continue;
        }
        let clip_pos = if clip_is_right {
            r.aln_end
        } else {
            r.aln_start
        };
        let soft_len = r.clip_on_expected_side;
        if soft_len < MIN_SA_CLIP_BP || clip_pos.0.abs_diff(refined_pos.0) > 1 {
            continue;
        }
        let Ok(soft_usize) = usize::try_from(soft_len) else {
            continue;
        };
        if soft_usize == 0 || soft_usize > r.seq.len() {
            continue;
        }
        let has_qual = r.qual_ascii.len() == r.seq.len();
        let delta = i64::from(clip_pos.0) - i64::from(refined_pos.0);

        let steps = if clip_is_right {
            let tail_start = r.seq.len().saturating_sub(soft_usize);
            let Ok(tail_start_i64) = i64::try_from(tail_start) else {
                continue;
            };
            let start_idx_i64 = tail_start_i64.saturating_sub(delta);
            let Ok(start_idx) = usize::try_from(start_idx_i64) else {
                continue;
            };
            r.seq.len().saturating_sub(start_idx).min(MAX_TAIL_BP)
        } else {
            let Ok(soft_i64) = i64::try_from(soft_usize) else {
                continue;
            };
            let start_idx_i64 = soft_i64.saturating_sub(1).saturating_sub(delta);
            if start_idx_i64 < 0 {
                continue;
            }
            let Ok(avail) = usize::try_from(start_idx_i64.saturating_add(1)) else {
                continue;
            };
            avail.min(r.seq.len()).min(MAX_TAIL_BP)
        };
        if steps == 0 {
            continue;
        }
        if tallies.len() < steps {
            tallies.resize(steps, ([0; 4], [0; 4], [0; 4]));
        }
        let tail_start = r.seq.len().saturating_sub(soft_usize);
        for d in 0..steps {
            let Ok(d_i64) = i64::try_from(d) else {
                continue;
            };
            let idx_i64 = if clip_is_right {
                let Ok(ts_i64) = i64::try_from(tail_start) else {
                    continue;
                };
                ts_i64.saturating_add(d_i64).saturating_sub(delta)
            } else {
                let Ok(soft_i64) = i64::try_from(soft_usize) else {
                    continue;
                };
                soft_i64
                    .saturating_sub(1)
                    .saturating_sub(d_i64)
                    .saturating_sub(delta)
            };
            let Ok(idx_in_read) = usize::try_from(idx_i64) else {
                continue;
            };
            let Some(&raw_b) = r.seq.get(idx_in_read) else {
                continue;
            };
            let code = base_2bit(raw_b.to_ascii_uppercase());
            if code >= 4 {
                continue;
            }
            let q = if has_qual {
                r.qual_ascii
                    .get(idx_in_read)
                    .map_or(30u32, |&qb| u32::from(qb.saturating_sub(33)))
            } else {
                30u32
            };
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
                    if r.sa_matched {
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

type BndTier1Rank = (bool, bool, bool, bool, u32, u32, u8);
type BndTier2Rank = (bool, bool, u32, u8);

struct StreamedBndSampleSide {
    sa_pos_votes: BTreeMap<u32, u32>,
    soft_pos_votes: BTreeMap<u32, u32>,
    frags: BTreeMap<u64, SideFragObs>,
    pileup_obs: Vec<CompactPileupObs>,
    tier1: Vec<(usize, BndTier1Rank, RetainedJunctionRead)>,
    tier2: Vec<(usize, BndTier2Rank, RetainedJunctionRead)>,
    observed_paired_reads: bool,
    scan_truncated: bool,
    window_reads_capped: bool,
}

fn stream_bnd_side_sample(
    bam_spec: &str,
    chr: &str,
    chr_len: u32,
    win_start: Pos1,
    win_end: Pos1,
    is_tumor: bool,
    is_side1: bool,
    cand: &BndClusterCandidate,
    chrom1: &str,
    chrom2: &str,
    cluster_radius: u32,
    max_normal_tlen: u32,
    scan_cap: usize,
    sink_cfg: &SinkGuardConfig,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
    cache_opt: Option<&mut Pass2WindowCache>,
) -> Result<StreamedBndSampleSide, VardictError> {
    let self_tid = if is_side1 { cand.tid1 } else { cand.tid2 };
    let bp_est = if is_side1 { cand.bp1_est } else { cand.bp2_est };
    let clip_is_right = if is_side1 {
        cand.orient.bp1_clip_is_right()
    } else {
        cand.orient.bp2_clip_is_right()
    };
    let search_rad = clip_search_radius(cand);
    let pileup_rad = search_rad.saturating_add(MAX_MICROHOM_SHIFT_BP as u32);
    let pileup_lo = bp_est.0.saturating_sub(pileup_rad);
    let pileup_hi = bp_est.0.saturating_add(pileup_rad);
    let pileup_obs_cap = scan_cap.saturating_mul(2);
    let span_lo = bp_est.0.saturating_sub(16).max(win_start.0);
    let span_hi = bp_est.0.saturating_add(16).min(win_end.0);

    let mut sa_pos_votes: BTreeMap<u32, u32> = BTreeMap::new();
    let mut soft_pos_votes: BTreeMap<u32, u32> = BTreeMap::new();
    let mut frags: BTreeMap<u64, SideFragObs> = BTreeMap::new();
    let mut pileup_obs: Vec<CompactPileupObs> = Vec::new();
    let mut tier1: Vec<(usize, BndTier1Rank, RetainedJunctionRead)> = Vec::new();
    let mut tier2: Vec<(usize, BndTier2Rank, RetainedJunctionRead)> = Vec::new();
    let mut arrival_seq = 0usize;
    let mut observed_paired_reads = false;
    let mut window_reads_capped = false;
    let mut sa_seg_drops = 0u64;

    let scan_truncated = stream_window_records_cached(
        bam_spec,
        !is_tumor,
        chr,
        chr_len,
        win_start,
        win_end,
        bp_est,
        search_rad,
        false,
        scan_cap,
        sink_cfg,
        config,
        sv_caps,
        cache_opt,
        |rec, aln_start, qh| {
            let Some(geom) = parse_cigar_ops_geom(&rec.cigar) else {
                return;
            };
            if (rec.flags & SAM_FLAG_PAIRED) != 0 {
                observed_paired_reads = true;
            }
            arrival_seq = arrival_seq.saturating_add(1);
            let cur_seq = arrival_seq;
            let aln_end_u32 = aln_start
                .0
                .saturating_add(geom.r_aln.saturating_sub(1))
                .min(i32::MAX as u32);
            let aln_end = Pos1(aln_end_u32);
            let is_supp = (rec.flags & SAM_FLAG_SUPPLEMENTARY) != 0;
            let rec_is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
            let mq = sanitize_mapq(rec.mapping_quality);
            let rec_q = mean_read_phred(&rec.quality_scores);

            let sa_hit = match_record_sa_to_cluster(
                &rec,
                self_tid,
                aln_start,
                aln_end_u32,
                geom,
                cand,
                chrom1,
                chrom2,
                cluster_radius,
                Some(&mut sa_seg_drops),
            );
            let dp_hit = match_record_dp_to_cluster(
                &rec,
                self_tid,
                aln_start,
                aln_end_u32,
                cand,
                chrom1,
                chrom2,
                cluster_radius,
                max_normal_tlen,
            );

            let adapter_readthrough = !dp_hit
                && sa_hit.is_none()
                && is_short_insert_adapter_readthrough_bnd(&rec, aln_start, geom);

            if is_tumor {
                if let Some(sa) = sa_hit {
                    let sa_pos = if is_side1 { sa.bp1.0 } else { sa.bp2.0 };
                    if sa_pos.abs_diff(bp_est.0) <= search_rad {
                        let e = sa_pos_votes.entry(sa_pos).or_insert(0);
                        *e = e.saturating_add(1);
                    }
                } else if !adapter_readthrough && mq >= MIN_CLIP_VOTE_MAPQ {
                    let (clip_pos, soft_len) = if clip_is_right {
                        (aln_end_u32, geom.trail_soft)
                    } else {
                        (aln_start.0, geom.lead_soft)
                    };
                    if soft_len >= MIN_UNCONFIRMED_SOFT_CLIP_BP
                        && clip_pos.abs_diff(bp_est.0) <= search_rad
                    {
                        let e = soft_pos_votes.entry(clip_pos).or_insert(0);
                        *e = e.saturating_add(1);
                    }
                }
            }

            let sa_is_sr = if is_tumor {
                sa_hit.is_some()
            } else {
                sa_hit.is_some_and(|sa| {
                    sa.bp1.0.abs_diff(cand.bp1_est.0) <= NORMAL_EXACT_SR_TOL_BP
                        && sa.bp2.0.abs_diff(cand.bp2_est.0) <= NORMAL_EXACT_SR_TOL_BP
                })
            };

            if (sa_is_sr || dp_hit) && !rec.name.is_empty() {
                let has_r1 = (rec.flags & SAM_FLAG_READ1) != 0;
                let has_r2 = (rec.flags & SAM_FLAG_READ2) != 0;
                let read_dir_mask = if has_r1 != has_r2 {
                    DIR_MASK_PE_R12 | u8::from(has_r1) | (u8::from(has_r2) << 1)
                } else if rec_is_rev {
                    0b10
                } else {
                    0b01
                };
                let mate_mq = sa_hit
                    .filter(|_| sa_is_sr)
                    .map(|s| if is_side1 { s.mq2 } else { s.mq1 })
                    .or_else(|| rec.mq.filter(|&m| m != u8::MAX));
                let mate_rev = ((rec.flags & SAM_FLAG_PAIRED) != 0
                    && (rec.flags & SAM_FLAG_MATE_UNMAPPED) == 0)
                    .then_some((rec.flags & SAM_FLAG_MATE_REVERSE) != 0);
                if let Some(obs) = frags.get_mut(&qh) {
                    obs.has_sr |= sa_is_sr;
                    obs.has_dp |= dp_hit;
                    obs.read_dir_mask |= read_dir_mask;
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
                } else {
                    let can_insert = if frags.len() < MAX_PASS2_FRAGS_PER_SIDE {
                        true
                    } else {
                        window_reads_capped = true;
                        if sa_is_sr {
                            if let Some(evict_qh) =
                                frags.iter().find_map(|(&k, v)| (!v.has_sr).then_some(k))
                            {
                                frags.remove(&evict_qh);
                                true
                            } else {
                                false
                            }
                        } else {
                            false
                        }
                    };
                    if can_insert {
                        frags.insert(
                            qh,
                            SideFragObs {
                                has_sr: sa_is_sr,
                                has_dp: dp_hit,
                                is_rev: rec_is_rev,
                                read_dir_mask,
                                mapq: mq,
                                mate_is_rev: mate_rev,
                                mate_mapq: mate_mq,
                                mean_qual: rec_q,
                                platform: rec.platform,
                            },
                        );
                    }
                }
            }

            if !is_supp && aln_end_u32 >= pileup_lo && aln_start.0 <= pileup_hi {
                if pileup_obs.len() < pileup_obs_cap {
                    pileup_obs.push(CompactPileupObs {
                        qname_hash: qh,
                        aln_start: aln_start.0,
                        aln_end: aln_end_u32,
                        lead_total: u16::try_from(geom.lead_total).unwrap_or(u16::MAX),
                        trail_total: u16::try_from(geom.trail_total).unwrap_or(u16::MAX),
                        mean_qual: rec_q,
                        mapq: mq,
                        is_rev: rec_is_rev,
                        platform: rec.platform,
                    });
                } else {
                    window_reads_capped = true;
                }
            }

            let (clip_pos, expected_soft) = if clip_is_right {
                (aln_end_u32, geom.trail_soft)
            } else {
                (aln_start.0, geom.lead_soft)
            };
            let sa_matched = sa_hit.is_some();
            let is_tier1 = sa_matched
                || (!adapter_readthrough
                    && expected_soft >= MIN_SA_CLIP_BP
                    && clip_pos.abs_diff(bp_est.0) <= search_rad.saturating_add(1));

            if is_tier1 {
                let rank: BndTier1Rank = (
                    sa_matched,
                    !is_supp && expected_soft >= MIN_SA_CLIP_BP,
                    mq >= MIN_CLIP_VOTE_MAPQ,
                    expected_soft >= MIN_UNCONFIRMED_SOFT_CLIP_BP,
                    u32::MAX.saturating_sub(clip_pos.abs_diff(bp_est.0)),
                    expected_soft,
                    mq,
                );
                let slot_res = slot_for_bounded_priority(&tier1, MAX_PASS2_TIER1_READS, &rank);
                if matches!(slot_res, None | Some(Some(_))) {
                    window_reads_capped = true;
                }
                if let Some(slot_opt) = slot_res {
                    let (sliced_seq, sliced_qual, retained_clip) =
                        slice_retained_junction_read_window(
                            rec.sequence,
                            rec.quality_scores,
                            &rec.cigar,
                            aln_start,
                            bp_est,
                            clip_is_right,
                            expected_soft,
                            true,
                        );
                    let retained = RetainedJunctionRead {
                        qname_hash: qh,
                        seq: sliced_seq,
                        qual_ascii: sliced_qual,
                        is_tumor,
                        is_rev: rec_is_rev,
                        is_supplementary: is_supp,
                        mapq: mq,
                        aln_start,
                        aln_end,
                        clip_on_expected_side: retained_clip,
                        sa_matched,
                    };
                    match slot_opt {
                        None => tier1.push((cur_seq, rank, retained)),
                        Some(idx) => {
                            if let Some(dst) = tier1.get_mut(idx) {
                                *dst = (cur_seq, rank, retained);
                            }
                        }
                    }
                }
            } else if !is_supp
                && geom.lead_total < MIN_SA_CLIP_BP
                && geom.trail_total < MIN_SA_CLIP_BP
            {
                let spans_pm16 = aln_start.0 <= span_lo && aln_end_u32 >= span_hi;
                let spans_bp = aln_start.0 <= bp_est.0 && bp_est.0 <= aln_end_u32;
                if spans_pm16 || spans_bp {
                    let mid = u32::try_from((u64::from(aln_start.0) + u64::from(aln_end_u32)) / 2)
                        .unwrap_or(aln_start.0);
                    let rank: BndTier2Rank = (
                        spans_pm16,
                        mq >= MIN_CLIP_VOTE_MAPQ,
                        u32::MAX.saturating_sub(mid.abs_diff(bp_est.0)),
                        mq,
                    );
                    match slot_for_bounded_priority(&tier2, MAX_PASS2_TIER2_READS, &rank) {
                        None => {
                            window_reads_capped = true;
                        }
                        Some(slot_opt) => {
                            let (sliced_seq, sliced_qual, _) = slice_retained_junction_read_window(
                                rec.sequence,
                                rec.quality_scores,
                                &rec.cigar,
                                aln_start,
                                bp_est,
                                clip_is_right,
                                0,
                                false,
                            );
                            let retained = RetainedJunctionRead {
                                qname_hash: qh,
                                seq: sliced_seq,
                                qual_ascii: sliced_qual,
                                is_tumor,
                                is_rev: rec_is_rev,
                                is_supplementary: false,
                                mapq: mq,
                                aln_start,
                                aln_end,
                                clip_on_expected_side: 0,
                                sa_matched: false,
                            };
                            match slot_opt {
                                None => tier2.push((cur_seq, rank, retained)),
                                Some(idx) => {
                                    window_reads_capped = true;
                                    if let Some(dst) = tier2.get_mut(idx) {
                                        *dst = (cur_seq, rank, retained);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        },
    )?;

    if sa_seg_drops > 0 {
        if let Some(tel) = sv_caps {
            let loc = format!("{chr}:{}-{}", win_start.0, win_end.0);
            tel.record(
                SvCapCategory::BamAuxTagOrOeaCapped,
                sa_seg_drops,
                Some(&loc),
            );
        }
    }

    Ok(StreamedBndSampleSide {
        sa_pos_votes,
        soft_pos_votes,
        frags,
        pileup_obs,
        tier1,
        tier2,
        observed_paired_reads,
        scan_truncated,
        window_reads_capped,
    })
}

fn summarize_pileup_at_pos(
    pileup_obs: &[CompactPileupObs],
    frags: &BTreeMap<u64, SideFragObs>,
    extra_alt_qnames: Option<&BTreeMap<u64, PairFragSummary>>,
    include_sr_from_extra: bool,
    refined_pos: Pos1,
    clip_is_right: bool,
    empty_qual_default: f64,
) -> (u32, u32, u32, f64, f64) {
    let mut raw_dp = 0u32;
    let mut raw_ref_fwd = 0u32;
    let mut raw_ref_rev = 0u32;
    let mut q_sum = 0.0f64;
    let mut mq_sum = 0u64;
    let mut local_cnt = 0u32;
    let mut seen_qnames: BTreeSet<u64> = BTreeSet::new();

    for obs in pileup_obs {
        if obs.aln_start <= refined_pos.0
            && refined_pos.0 <= obs.aln_end
            && seen_qnames.insert(obs.qname_hash)
        {
            raw_dp = raw_dp.saturating_add(1);
            q_sum += obs.mean_qual;
            mq_sum = mq_sum.saturating_add(u64::from(obs.mapq));
            local_cnt = local_cnt.saturating_add(1);

            let is_known_alt = frags.contains_key(&obs.qname_hash)
                || extra_alt_qnames
                    .and_then(|m| m.get(&obs.qname_hash))
                    .is_some_and(|f| f.has_dp || (include_sr_from_extra && f.has_sr));
            let clips_at_bp = (clip_is_right
                && u32::from(obs.trail_total) >= MIN_SA_CLIP_BP
                && obs.aln_end.abs_diff(refined_pos.0) <= 2)
                || (!clip_is_right
                    && u32::from(obs.lead_total) >= MIN_SA_CLIP_BP
                    && obs.aln_start.abs_diff(refined_pos.0) <= 2);
            if !is_known_alt && !clips_at_bp {
                if obs.is_rev {
                    raw_ref_rev = raw_ref_rev.saturating_add(1);
                } else {
                    raw_ref_fwd = raw_ref_fwd.saturating_add(1);
                }
            }
        }
    }

    let local_mean_qual = if local_cnt > 0 {
        q_sum / f64::from(local_cnt)
    } else {
        empty_qual_default
    };
    let local_mean_mapq = if local_cnt > 0 {
        (mq_sum as f64) / f64::from(local_cnt)
    } else {
        0.0
    };
    (
        raw_dp,
        raw_ref_fwd,
        raw_ref_rev,
        local_mean_qual,
        local_mean_mapq,
    )
}

#[cfg(test)]
fn stream_and_analyze_side_window(
    is_side1: bool,
    cand: &BndClusterCandidate,
    chrom1: &str,
    chrom2: &str,
    win_start: Pos1,
    win_end: Pos1,
    ref_seq: Vec<u8>,
    ref_start: Pos1,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    is_somatic: bool,
    cluster_radius: u32,
    max_normal_tlen: u32,
    scan_cap: usize,
    max_window_bytes: usize,
    config: &Config,
) -> Result<SideWindowEvidence, VardictError> {
    stream_and_analyze_side_window_with_caps(
        is_side1,
        cand,
        chrom1,
        chrom2,
        0,
        win_start,
        win_end,
        ref_seq,
        ref_start,
        tumor_bam_spec,
        normal_bam_spec,
        is_somatic,
        cluster_radius,
        max_normal_tlen,
        scan_cap,
        max_window_bytes,
        &SinkGuardConfig::default(),
        config,
        None,
        None,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn stream_and_analyze_side_window_with_caps(
    is_side1: bool,
    cand: &BndClusterCandidate,
    chrom1: &str,
    chrom2: &str,
    self_chr_len: u32,
    win_start: Pos1,
    win_end: Pos1,
    mut ref_seq: Vec<u8>,
    ref_start: Pos1,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    is_somatic: bool,
    cluster_radius: u32,
    max_normal_tlen: u32,
    scan_cap: usize,
    max_window_bytes: usize,
    sink_cfg: &SinkGuardConfig,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
    observed_paired_out: Option<&mut bool>,
    mut cache_opt: Option<&mut Pass2WindowCache>,
) -> Result<SideWindowEvidence, VardictError> {
    let self_chr = if is_side1 { chrom1 } else { chrom2 };
    let bp_est = if is_side1 { cand.bp1_est } else { cand.bp2_est };
    let clip_is_right = if is_side1 {
        cand.orient.bp1_clip_is_right()
    } else {
        cand.orient.bp2_clip_is_right()
    };

    let tumor_scan = stream_bnd_side_sample(
        tumor_bam_spec,
        self_chr,
        self_chr_len,
        win_start,
        win_end,
        true,
        is_side1,
        cand,
        chrom1,
        chrom2,
        cluster_radius,
        max_normal_tlen,
        scan_cap,
        sink_cfg,
        config,
        sv_caps,
        cache_opt.as_deref_mut(),
    )?;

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

    let refined_pos = pick_mode(&tumor_scan.sa_pos_votes, 1)
        .or_else(|| pick_mode(&tumor_scan.soft_pos_votes, 2))
        .unwrap_or(bp_est);

    let keep_lo = refined_pos.0.saturating_sub(MAX_MICROHOM_SHIFT_BP as u32);
    let keep_hi = refined_pos.0.saturating_add(MAX_MICROHOM_SHIFT_BP as u32);
    let keep_pileup_obs = |obs: &CompactPileupObs| -> bool {
        (obs.aln_start <= keep_hi && obs.aln_end >= keep_lo)
            || (obs.aln_start <= bp_est.0 && bp_est.0 <= obs.aln_end)
    };
    let mut tumor_pileup_obs: Vec<CompactPileupObs> = tumor_scan
        .pileup_obs
        .into_iter()
        .filter(keep_pileup_obs)
        .collect();

    let mut ordered_t1 = tumor_scan.tier1;
    ordered_t1.sort_unstable_by_key(|(seq, _, _)| *seq);
    let mut ordered_t2 = tumor_scan.tier2;
    ordered_t2.sort_unstable_by_key(|(seq, _, _)| *seq);

    let mut tumor_selected: Vec<(usize, RetainedJunctionRead)> =
        Vec::with_capacity(ordered_t1.len().saturating_add(ordered_t2.len()));
    for (seq, _, r) in ordered_t1 {
        tumor_selected.push((seq, r));
    }
    for (seq, _, r) in ordered_t2 {
        tumor_selected.push((seq, r));
    }
    tumor_selected.sort_unstable_by_key(|(seq, _)| *seq);

    // Compute consensus soft-clip tail across all Tier-1 Tumor reads before global Wave A byte-budget filtering.
    let partner_mq = if is_side1 {
        cand.mean_mapq2
    } else {
        cand.mean_mapq1
    };
    let allow_low_mq_partner = is_somatic
        && cand.normal_sr == 0
        && cand.normal_dp == 0
        && partner_mq >= MIN_IMPRECISE_MEAN_MAPQ;
    let tumor_only_reads: Vec<RetainedJunctionRead> =
        tumor_selected.into_iter().map(|(_, r)| r).collect();
    let mut consensus_tail = build_consensus_soft_clip_tail_with_mq(
        &tumor_only_reads,
        refined_pos,
        clip_is_right,
        allow_low_mq_partner,
    );

    let mut any_scan_truncated = tumor_scan.scan_truncated;
    let mut any_window_reads_capped = tumor_scan.window_reads_capped;
    let mut any_paired = tumor_scan.observed_paired_reads;

    let (normal_frags, mut normal_pileup_obs, normal_t1, normal_t2) =
        if is_somatic && !normal_bam_spec.is_empty() {
            let normal_scan = stream_bnd_side_sample(
                normal_bam_spec,
                self_chr,
                self_chr_len,
                win_start,
                win_end,
                false,
                is_side1,
                cand,
                chrom1,
                chrom2,
                cluster_radius,
                max_normal_tlen,
                scan_cap,
                sink_cfg,
                config,
                sv_caps,
                cache_opt,
            )?;
            any_scan_truncated |= normal_scan.scan_truncated;
            any_window_reads_capped |= normal_scan.window_reads_capped;
            any_paired |= normal_scan.observed_paired_reads;
            let n_obs: Vec<CompactPileupObs> = normal_scan
                .pileup_obs
                .into_iter()
                .filter(keep_pileup_obs)
                .collect();
            let mut n_t1 = normal_scan.tier1;
            n_t1.sort_unstable_by_key(|(seq, _, _)| *seq);
            let mut n_t2 = normal_scan.tier2;
            n_t2.sort_unstable_by_key(|(seq, _, _)| *seq);
            (normal_scan.frags, n_obs, n_t1, n_t2)
        } else {
            (BTreeMap::new(), Vec::new(), Vec::new(), Vec::new())
        };

    ref_seq.shrink_to_fit();
    consensus_tail.shrink_to_fit();
    let tumor_frags = tumor_scan.frags;
    let raw_meta_bytes = SideWindowEvidence::metadata_approx_bytes(
        ref_seq.capacity(),
        consensus_tail.capacity(),
        tumor_frags.len(),
        normal_frags.len(),
        tumor_pileup_obs.len(),
        normal_pileup_obs.len(),
    );
    if raw_meta_bytes > max_window_bytes {
        if tumor_pileup_obs.len() > MAX_PASS2_WINDOW_READS
            || normal_pileup_obs.len() > MAX_PASS2_WINDOW_READS
        {
            any_window_reads_capped = true;
        }
        tumor_pileup_obs.truncate(MAX_PASS2_WINDOW_READS);
        normal_pileup_obs.truncate(MAX_PASS2_WINDOW_READS);
    }
    tumor_pileup_obs.shrink_to_fit();
    normal_pileup_obs.shrink_to_fit();

    let mut base_meta_bytes = SideWindowEvidence::metadata_approx_bytes(
        ref_seq.capacity(),
        consensus_tail.capacity(),
        tumor_frags.len(),
        normal_frags.len(),
        tumor_pileup_obs.capacity(),
        normal_pileup_obs.capacity(),
    );
    if base_meta_bytes > max_window_bytes {
        let fixed_bytes = SideWindowEvidence::metadata_approx_bytes(
            ref_seq.capacity(),
            consensus_tail.capacity(),
            tumor_frags.len(),
            normal_frags.len(),
            0,
            0,
        );
        let obs_size = std::mem::size_of::<CompactPileupObs>().max(1);
        let avail_obs = max_window_bytes.saturating_sub(fixed_bytes) / obs_size;
        let t_cap = if normal_pileup_obs.is_empty() {
            avail_obs
        } else {
            avail_obs / 2
        };
        let n_cap = avail_obs.saturating_sub(t_cap.min(tumor_pileup_obs.len()));
        if tumor_pileup_obs.len() > t_cap || normal_pileup_obs.len() > n_cap {
            any_window_reads_capped = true;
        }
        tumor_pileup_obs.truncate(t_cap);
        normal_pileup_obs.truncate(n_cap);
        tumor_pileup_obs.shrink_to_fit();
        normal_pileup_obs.shrink_to_fit();
        base_meta_bytes = SideWindowEvidence::metadata_approx_bytes(
            ref_seq.capacity(),
            consensus_tail.capacity(),
            tumor_frags.len(),
            normal_frags.len(),
            tumor_pileup_obs.capacity(),
            normal_pileup_obs.capacity(),
        );
    }

    let mut window_bytes = base_meta_bytes;
    let mut retained_reads: Vec<RetainedJunctionRead> = Vec::new();
    // Admit Tier-1 (`sa_matched` / expected-side clipped) Tumor reads into single-window byte budget before Tier-2 spanners.
    let mut deferred_t2: Vec<RetainedJunctionRead> = Vec::new();
    for r in tumor_only_reads {
        if r.sa_matched || r.clip_on_expected_side >= MIN_SA_CLIP_BP {
            let rb = r.approx_bytes();
            if window_bytes.saturating_add(rb) <= max_window_bytes {
                window_bytes = window_bytes.saturating_add(rb);
                retained_reads.push(r);
            } else {
                any_window_reads_capped = true;
            }
        } else {
            deferred_t2.push(r);
        }
    }
    for r in deferred_t2 {
        let rb = r.approx_bytes();
        if window_bytes.saturating_add(rb) <= max_window_bytes {
            window_bytes = window_bytes.saturating_add(rb);
            retained_reads.push(r);
        } else {
            any_window_reads_capped = true;
        }
    }
    for (_, _, r) in normal_t1 {
        let rb = r.approx_bytes();
        if window_bytes.saturating_add(rb) <= max_window_bytes {
            window_bytes = window_bytes.saturating_add(rb);
            retained_reads.push(r);
        } else {
            any_window_reads_capped = true;
        }
    }
    for (_, _, r) in normal_t2 {
        let rb = r.approx_bytes();
        if window_bytes.saturating_add(rb) <= max_window_bytes {
            window_bytes = window_bytes.saturating_add(rb);
            retained_reads.push(r);
        } else {
            any_window_reads_capped = true;
        }
    }
    retained_reads.shrink_to_fit();

    if any_scan_truncated || any_window_reads_capped {
        if let Some(tel) = sv_caps {
            let loc = format!("{self_chr}:{}-{}", win_start.0, win_end.0);
            if any_scan_truncated {
                tel.record(SvCapCategory::Pass2ScanTruncatedWindows, 1, Some(&loc));
            }
            if any_window_reads_capped {
                tel.record(SvCapCategory::Pass2WindowReadsCappedWindows, 1, Some(&loc));
            }
        }
    }

    if let Some(paired_flag) = observed_paired_out {
        *paired_flag |= any_paired;
    }

    Ok(SideWindowEvidence {
        refined_pos,
        ref_seq,
        ref_start,
        consensus_tail,
        tumor_frags,
        normal_frags,
        tumor_pileup_obs,
        normal_pileup_obs,
        retained_reads,
    })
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
#[cfg(test)]
fn resolve_tail_against_mate_ref(
    consensus_tail: &[u8],
    self_clip_is_right: bool,
    mate_clip_is_right: bool,
    same_strand: bool,
    mate_ref_seq: &[u8],
    mate_ref_start: Pos1,
    mate_pos_est: Pos1,
) -> Option<(Pos1, Vec<u8>)> {
    resolve_tail_against_mate_ref_ext(
        consensus_tail,
        self_clip_is_right,
        mate_clip_is_right,
        same_strand,
        mate_ref_seq,
        mate_ref_start,
        mate_pos_est,
        false,
    )
}

fn resolve_tail_against_mate_ref_ext(
    consensus_tail: &[u8],
    self_clip_is_right: bool,
    mate_clip_is_right: bool,
    same_strand: bool,
    mate_ref_seq: &[u8],
    mate_ref_start: Pos1,
    mate_pos_est: Pos1,
    allow_dp_overhang: bool,
) -> Option<(Pos1, Vec<u8>)> {
    if consensus_tail.len() < MIN_TAIL_ALIGN_BP || mate_ref_seq.is_empty() {
        return None;
    }
    if consensus_tail.len() >= SHORT_TAIL_EXACT_BP && is_low_complexity_acgt(consensus_tail) {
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

            if cmp_len >= SHORT_TAIL_EXACT_BP
                && (is_low_complexity_acgt(tail_cmp) || is_low_complexity_acgt(arm_cmp))
            {
                continue;
            }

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

    if best.is_none() && allow_dp_overhang && consensus_tail.len() >= MIN_DP_ONLY_TAIL_ALIGN_BP {
        let shift_range = if mate_clip_is_right {
            (MAX_MICROHOM_SHIFT_BP + 1)..=MAX_DP_ONLY_TAIL_OVERHANG_BP
        } else {
            (-MAX_DP_ONLY_TAIL_OVERHANG_BP)..=(-MAX_MICROHOM_SHIFT_BP - 1)
        };
        let max_dp_ins = 8usize.min(
            consensus_tail
                .len()
                .saturating_sub(MIN_DP_ONLY_TAIL_ALIGN_BP),
        );
        for shift in shift_range {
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
            if mate_arm.len() < MIN_DP_ONLY_TAIL_ALIGN_BP {
                continue;
            }
            for ins_len in 0..=max_dp_ins {
                let rem_tail_len = consensus_tail.len().saturating_sub(ins_len);
                let cmp_len = rem_tail_len.min(mate_arm.len());
                if cmp_len < MIN_DP_ONLY_TAIL_ALIGN_BP {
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
                if is_low_complexity_acgt(tail_cmp) || is_low_complexity_acgt(arm_cmp) {
                    continue;
                }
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
                if valid_aligned < MIN_DP_ONLY_TAIL_ALIGN_BP
                    || matches.saturating_mul(10) < valid_aligned.saturating_mul(9)
                {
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
                    .saturating_sub(ins_pen);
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
    }

    best.map(|(_, _, _, pos, ins)| (pos, ins))
}

struct OrientedBndHaplotypes {
    ref1_hap: Vec<u8>,
    ref2_hap: Vec<u8>,
    alt_hap_side1: Vec<u8>,
    alt_hap_side2: Vec<u8>,
    side1_left_arm_len: usize,
    side2_left_arm_len: usize,
    ins_len: usize,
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
    let (side1_left_arm_len, side1_right_arm_len) = match orient {
        BndOrientation::PlusMinus => {
            let arm1 = ref1_seq.get(r1_lo..idx1.checked_add(1)?)?;
            let arm2 = ref2_seq.get(idx2..r2_hi)?;
            alt_hap_side1.extend_from_slice(arm1);
            alt_hap_side1.extend_from_slice(ins_side1);
            alt_hap_side1.extend_from_slice(arm2);
            (arm1.len(), arm2.len())
        }
        BndOrientation::MinusPlus => {
            let arm2 = ref2_seq.get(r2_lo..idx2.checked_add(1)?)?;
            let arm1 = ref1_seq.get(idx1..r1_hi)?;
            alt_hap_side1.extend_from_slice(arm2);
            alt_hap_side1.extend_from_slice(ins_side1);
            alt_hap_side1.extend_from_slice(arm1);
            (arm2.len(), arm1.len())
        }
        BndOrientation::PlusPlus => {
            let arm1 = ref1_seq.get(r1_lo..idx1.checked_add(1)?)?;
            let mut arm2 = ref2_seq.get(r2_lo..idx2.checked_add(1)?)?.to_vec();
            reverse_complement(&mut arm2);
            alt_hap_side1.extend_from_slice(arm1);
            alt_hap_side1.extend_from_slice(ins_side1);
            alt_hap_side1.extend_from_slice(&arm2);
            (arm1.len(), arm2.len())
        }
        BndOrientation::MinusMinus => {
            let mut arm2 = ref2_seq.get(idx2..r2_hi)?.to_vec();
            reverse_complement(&mut arm2);
            let arm1 = ref1_seq.get(idx1..r1_hi)?;
            alt_hap_side1.extend_from_slice(&arm2);
            alt_hap_side1.extend_from_slice(ins_side1);
            alt_hap_side1.extend_from_slice(arm1);
            (arm2.len(), arm1.len())
        }
    };

    if alt_hap_side1.is_empty() {
        return None;
    }
    let (alt_hap_side2, side2_left_arm_len) = if orient.sa_same_strand() {
        (alt_hap_side1.clone(), side1_left_arm_len)
    } else {
        let mut rc = alt_hap_side1.clone();
        reverse_complement(&mut rc);
        (rc, side1_right_arm_len)
    };

    Some(OrientedBndHaplotypes {
        ref1_hap,
        ref2_hap,
        alt_hap_side1,
        alt_hap_side2,
        side1_left_arm_len,
        side2_left_arm_len,
        ins_len: ins_side1.len(),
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

fn to_score_reads<'a>(
    selected: &[&'a RetainedJunctionRead],
    clip_is_right: bool,
) -> Vec<ScoreRead<'a>> {
    selected
        .iter()
        .map(|r| {
            let (seq_slice, qual_slice) = if r.seq.len() <= BND_RETAINED_READ_MAX_LEN_BP {
                (r.seq.as_ref(), r.qual_ascii.as_ref())
            } else {
                let seq_len = r.seq.len();
                let q_bp = if r.clip_on_expected_side >= MIN_SA_CLIP_BP {
                    let soft_usize = usize::try_from(r.clip_on_expected_side)
                        .unwrap_or(0)
                        .min(seq_len);
                    if clip_is_right {
                        seq_len.saturating_sub(soft_usize)
                    } else {
                        soft_usize
                    }
                } else {
                    seq_len / 2
                };
                let q_lo = q_bp.saturating_sub(BND_RETAINED_READ_HALF_WINDOW_BP);
                let q_hi = q_bp
                    .saturating_add(BND_RETAINED_READ_HALF_WINDOW_BP)
                    .min(seq_len);
                let s = r.seq.get(q_lo..q_hi).unwrap_or(&[]);
                let q = if r.qual_ascii.len() == seq_len {
                    r.qual_ascii.get(q_lo..q_hi).unwrap_or(&[])
                } else {
                    &[]
                };
                (s, q)
            };
            ScoreRead::new(
                seq_slice,
                QualSlice::Phred33(qual_slice),
                r.is_tumor,
                r.is_rev,
                r.mapq,
            )
            .with_span(r.aln_start, r.aln_end)
        })
        .collect()
}

#[derive(Clone, Copy, Default)]
struct BndDpOrigin {
    h0: u16,
    q0: u16,
    q_left: u16,
    q_right: u16,
}

/// Reusable rolling Gotoh DP scratch buffers for [`read_crosses_both_bnd_arms`], eliminating
/// 9 per-read `Vec` allocations inside Pass 2 breakend verification loops (`M-MEM-REUSE`).
#[derive(Default)]
struct BndCrossScratch {
    active_q: Vec<u8>,
    prev_h: Vec<i32>,
    curr_h: Vec<i32>,
    prev_orig: Vec<BndDpOrigin>,
    curr_orig: Vec<BndDpOrigin>,
    f1: Vec<i32>,
    f1_orig: Vec<BndDpOrigin>,
    f2: Vec<i32>,
    f2_orig: Vec<BndDpOrigin>,
}

/// Verifies via two-piece convex-affine local SW origin/junction tracking + single-arm truncation
/// margins that an `Alt`-classified read genuinely aligns `>= 12 bp` of non-low-complexity bases
/// across BOTH `arm1` and `arm2` beyond `ins_side1` (eliminating `ins_side1`-only adapter/poly-A
/// promotion and single-arm homopolymer sink hits).
fn read_crosses_both_bnd_arms(
    alt_hap: &[u8],
    left_arm_len: usize,
    ins_len: usize,
    sr: &ScoreRead<'_>,
    full_alt_score: i32,
    score_cfg: &SvScoreConfig,
    scratch: &mut BndCrossScratch,
    sv_caps: Option<&SvCapTelemetry>,
    locus: Option<&str>,
) -> bool {
    let right_start = left_arm_len.saturating_add(ins_len);
    if left_arm_len < MIN_TWO_ARM_ALIGNED_BP
        || right_start.saturating_add(MIN_TWO_ARM_ALIGNED_BP) > alt_hap.len()
        || sr.seq.len() < MIN_TWO_ARM_ALIGNED_BP.saturating_mul(2)
    {
        return false;
    }

    // 1. Score-margin check against single-arm + `ins_side1` truncations (`[L | I]` vs `[I | R]`
    //    in one symmetric pair evaluation without re-scoring `ref_hap`):
    let (Some(li_hap), Some(ir_hap)) = (alt_hap.get(..right_start), alt_hap.get(left_arm_len..))
    else {
        return false;
    };
    let Some(arm_res) = score_single_read_with_caps(li_hap, ir_hap, sr, score_cfg, sv_caps, locus)
    else {
        return false;
    };
    if full_alt_score.saturating_sub(arm_res.ref_score) < PASS2_MIN_SCORE_MARGIN
        || full_alt_score.saturating_sub(arm_res.alt_score) < PASS2_MIN_SCORE_MARGIN
    {
        return false;
    }

    // 2. Exact 2-row rolling Gotoh DP tracking `(h0, q0, q_at_left_end, q_at_right_start)`:
    let m = sr.seq.len();
    let h = alt_hap.len();
    let (Ok(_), Ok(_)) = (u16::try_from(h), u16::try_from(m)) else {
        return false;
    };
    let BndCrossScratch {
        active_q,
        prev_h,
        curr_h,
        prev_orig,
        curr_orig,
        f1,
        f1_orig,
        f2,
        f2_orig,
    } = scratch;

    active_q.clear();
    active_q.reserve(m);
    let qual_bytes: Option<(&[u8], bool)> = match sr.qual {
        QualSlice::Raw(q) if !q.is_empty() => Some((q, false)),
        QualSlice::Phred33(q) if !q.is_empty() => Some((q, true)),
        _ => None,
    };
    for (idx, &b) in sr.seq.iter().enumerate() {
        let keep = match qual_bytes {
            None => true,
            Some((q_slice, is_phred33)) => q_slice.get(idx).is_some_and(|&qb| {
                let phred = if is_phred33 {
                    qb.saturating_sub(33)
                } else {
                    qb
                };
                phred >= score_cfg.min_base_q
            }),
        };
        active_q.push(if keep { acgt_upper_or_zero(b) } else { 0 });
    }

    let match_sc = score_cfg.scoring.match_score;
    let mismatch_pen = score_cfg.scoring.mismatch_penalty;
    let o1 = score_cfg.scoring.gap_open1;
    let e1 = score_cfg.scoring.gap_extend1;
    let o2 = score_cfg.scoring.gap_open2;
    let e2 = score_cfg.scoring.gap_extend2;
    let oe1 = o1.saturating_add(e1);
    let oe2 = o2.saturating_add(e2);
    let neg_inf = i32::MIN / 4;

    let cols = m.saturating_add(1);
    prev_h.clear();
    prev_h.resize(cols, 0);
    curr_h.clear();
    curr_h.resize(cols, 0);
    prev_orig.clear();
    prev_orig.resize(cols, BndDpOrigin::default());
    curr_orig.clear();
    curr_orig.resize(cols, BndDpOrigin::default());
    for (j, slot) in prev_orig.iter_mut().enumerate() {
        let ju = u16::try_from(j).unwrap_or(0);
        *slot = BndDpOrigin {
            h0: 0,
            q0: ju,
            q_left: ju,
            q_right: ju,
        };
    }
    f1.clear();
    f1.resize(cols, neg_inf);
    f1_orig.clear();
    f1_orig.resize(cols, BndDpOrigin::default());
    f2.clear();
    f2.resize(cols, neg_inf);
    f2_orig.clear();
    f2_orig.resize(cols, BndDpOrigin::default());

    let mut best_crossing: Option<(i32, usize, usize, BndDpOrigin)> = None;
    let mut best_any_score = 0i32;

    for (row_idx, &raw_hb) in alt_hap.iter().enumerate() {
        let i = row_idx.saturating_add(1);
        let iu = u16::try_from(i).unwrap_or(0);
        let hb = acgt_upper_or_zero(raw_hb);

        if let (Some(ch0), Some(co0)) = (curr_h.get_mut(0), curr_orig.get_mut(0)) {
            *ch0 = 0;
            *co0 = BndDpOrigin {
                h0: iu,
                q0: 0,
                q_left: 0,
                q_right: 0,
            };
        }

        let mut e1_sc = neg_inf;
        let mut e1_or = BndDpOrigin::default();
        let mut e2_sc = neg_inf;
        let mut e2_or = BndDpOrigin::default();

        for (col_idx, &qb) in active_q.iter().enumerate() {
            let j = col_idx.saturating_add(1);
            let ju = u16::try_from(j).unwrap_or(0);

            let prev_diag_h = prev_h.get(col_idx).copied().unwrap_or(0);
            let prev_diag_or = prev_orig.get(col_idx).copied().unwrap_or_default();
            let sub = if hb == 0 || qb == 0 {
                0
            } else if hb == qb {
                match_sc
            } else {
                -mismatch_pen
            };
            let diag_sc = prev_diag_h.saturating_add(sub);

            let up_h = prev_h.get(j).copied().unwrap_or(0);
            let up_or = prev_orig.get(j).copied().unwrap_or_default();
            if let (Some(f1_cell), Some(f1_o)) = (f1.get_mut(j), f1_orig.get_mut(j)) {
                let open = up_h.saturating_sub(oe1);
                let ext = f1_cell.saturating_sub(e1);
                if open >= ext {
                    *f1_cell = open;
                    *f1_o = up_or;
                } else {
                    *f1_cell = ext;
                }
            }
            if let (Some(f2_cell), Some(f2_o)) = (f2.get_mut(j), f2_orig.get_mut(j)) {
                let open = up_h.saturating_sub(oe2);
                let ext = f2_cell.saturating_sub(e2);
                if open >= ext {
                    *f2_cell = open;
                    *f2_o = up_or;
                } else {
                    *f2_cell = ext;
                }
            }

            let left_h = curr_h.get(col_idx).copied().unwrap_or(0);
            let left_or = curr_orig.get(col_idx).copied().unwrap_or_default();
            let open_e1 = left_h.saturating_sub(oe1);
            let ext_e1 = e1_sc.saturating_sub(e1);
            if open_e1 >= ext_e1 {
                e1_sc = open_e1;
                e1_or = left_or;
            } else {
                e1_sc = ext_e1;
            }
            let open_e2 = left_h.saturating_sub(oe2);
            let ext_e2 = e2_sc.saturating_sub(e2);
            if open_e2 >= ext_e2 {
                e2_sc = open_e2;
                e2_or = left_or;
            } else {
                e2_sc = ext_e2;
            }

            let mut win_sc = 0i32;
            let mut win_or = BndDpOrigin {
                h0: iu,
                q0: ju,
                q_left: ju,
                q_right: ju,
            };
            if diag_sc > win_sc {
                win_sc = diag_sc;
                win_or = prev_diag_or;
            }
            let cur_f1 = f1.get(j).copied().unwrap_or(neg_inf);
            if cur_f1 > win_sc {
                win_sc = cur_f1;
                win_or = f1_orig.get(j).copied().unwrap_or_default();
            }
            let cur_f2 = f2.get(j).copied().unwrap_or(neg_inf);
            if cur_f2 > win_sc {
                win_sc = cur_f2;
                win_or = f2_orig.get(j).copied().unwrap_or_default();
            }
            if e1_sc > win_sc {
                win_sc = e1_sc;
                win_or = e1_or;
            }
            if e2_sc > win_sc {
                win_sc = e2_sc;
                win_or = e2_or;
            }

            if i == left_arm_len {
                win_or.q_left = ju;
                if let Some(f1_o) = f1_orig.get_mut(j) {
                    f1_o.q_left = ju;
                }
                if let Some(f2_o) = f2_orig.get_mut(j) {
                    f2_o.q_left = ju;
                }
            }
            if i == right_start {
                win_or.q_right = ju;
                if let Some(f1_o) = f1_orig.get_mut(j) {
                    f1_o.q_right = ju;
                }
                if let Some(f2_o) = f2_orig.get_mut(j) {
                    f2_o.q_right = ju;
                }
            }

            if let (Some(ch), Some(co)) = (curr_h.get_mut(j), curr_orig.get_mut(j)) {
                *ch = win_sc;
                *co = win_or;
            }

            if win_sc > best_any_score {
                best_any_score = win_sc;
            }
            if usize::from(win_or.h0) < left_arm_len && i > right_start {
                let replace = match best_crossing {
                    None => win_sc > 0,
                    Some((b_sc, _, _, _)) => win_sc > b_sc,
                };
                if replace {
                    best_crossing = Some((win_sc, i, j, win_or));
                }
            }
        }

        std::mem::swap(prev_h, curr_h);
        std::mem::swap(prev_orig, curr_orig);
    }

    let Some((cross_sc, end_h, end_q, orig)) = best_crossing else {
        return false;
    };
    if cross_sc.saturating_add(PASS2_MIN_SCORE_MARGIN) < best_any_score {
        return false;
    }

    let start_h = usize::from(orig.h0);
    let start_q = usize::from(orig.q0);
    let q_left_end = usize::from(orig.q_left);
    let q_right_start = usize::from(orig.q_right);
    if start_h >= left_arm_len
        || end_h <= right_start
        || q_left_end < start_q
        || q_right_start > end_q
    {
        return false;
    }

    let (Some(h_left), Some(h_right), Some(q_left), Some(q_right)) = (
        alt_hap.get(start_h..left_arm_len),
        alt_hap.get(right_start..end_h),
        active_q.get(start_q..q_left_end),
        active_q.get(q_right_start..end_q),
    ) else {
        return false;
    };

    if count_acgt_bases(h_left) < MIN_TWO_ARM_ALIGNED_BP
        || count_acgt_bases(q_left) < MIN_TWO_ARM_ALIGNED_BP
        || count_acgt_bases(h_right) < MIN_TWO_ARM_ALIGNED_BP
        || count_acgt_bases(q_right) < MIN_TWO_ARM_ALIGNED_BP
    {
        return false;
    }

    !is_low_complexity_acgt(h_left)
        && !is_low_complexity_acgt(q_left)
        && !is_low_complexity_acgt(h_right)
        && !is_low_complexity_acgt(q_right)
}

fn recompute_verified_haplotype_support(
    margins: &mut [i32],
    mq_sum: u64,
    alt_fwd: u32,
    alt_rev: u32,
    normal_alt_vd: u32,
    base_sup: HaplotypeSupport,
    score_cfg: &SvScoreConfig,
) -> HaplotypeSupport {
    let alt_vd = alt_fwd.saturating_add(alt_rev);
    let mean_mapq = if alt_vd > 0 {
        (mq_sum as f64) / f64::from(alt_vd)
    } else {
        0.0
    };
    margins.sort_unstable();
    let median_alt_margin = if margins.is_empty() {
        0.0
    } else {
        let mid = margins.len() / 2;
        if margins.len() % 2 == 1 {
            f64::from(margins.get(mid).copied().unwrap_or(0))
        } else {
            let a = f64::from(margins.get(mid.saturating_sub(1)).copied().unwrap_or(0));
            let b = f64::from(margins.get(mid).copied().unwrap_or(0));
            0.5 * (a + b)
        }
    };
    let mut out = base_sup;
    out.alt_vd = alt_vd;
    out.alt_fwd = alt_fwd;
    out.alt_rev = alt_rev;
    out.normal_alt_vd = normal_alt_vd;
    out.mean_mapq = mean_mapq;
    out.median_alt_margin = median_alt_margin;
    out.passes_margin_gate = alt_vd >= score_cfg.min_alt_reads
        && median_alt_margin >= f64::from(score_cfg.min_score_margin)
        && mean_mapq >= score_cfg.min_mean_mapq;
    out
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

/// Extracts the primary parent chromosome prefix of an `_alt` or `_fix` haplotype patch contig
/// (e.g. `"chr6_KI270800v1_alt" -> Some("chr6")`, `"6_GL000250v2_alt" -> Some("6")`,
/// `"chr19_KV575255v1_fix" -> Some("chr19")`), returning `None` for primary chromosomes,
/// decoys, random/unplaced (`chrUn_*` / `Un_*`), and HLA contigs.
#[inline]
#[must_use]
pub(crate) fn alt_parent_contig(name: &str) -> Option<&str> {
    let base = name
        .strip_suffix("_alt")
        .or_else(|| name.strip_suffix("_fix"))?;
    let parent = base.split('_').next()?;
    if parent.is_empty() || parent == "chrUn" || parent == "Un" {
        return None;
    }
    Some(parent)
}

/// Returns `true` when `chrom1` and `chrom2` link a primary chromosome to its own `_alt`/`_fix`
/// haplotype patch or link two distinct `_alt`/`_fix` patches of the same parent chromosome.
#[inline]
#[must_use]
pub(crate) fn is_same_parent_alt_haplotype_pair(chrom1: &str, chrom2: &str) -> bool {
    if chrom1 == chrom2 {
        return false;
    }
    let p1 = alt_parent_contig(chrom1);
    let p2 = alt_parent_contig(chrom2);
    p1 == Some(chrom2) || p2 == Some(chrom1) || matches!((p1, p2), (Some(a), Some(b)) if a == b)
}

/// Returns `true` when `name` is an alternate, fix, decoy, random, unplaced (`chrUn_` / `Un_`), or
/// `HLA-` contig (`_alt` / `_decoy` / `_random` / `_fix` / `chrUn_` / `Un_` / `HLA-`).
#[inline]
#[must_use]
pub(crate) fn is_alt_or_decoy_contig(name: &str) -> bool {
    name.ends_with("_alt")
        || name.ends_with("_decoy")
        || name.ends_with("_random")
        || name.ends_with("_fix")
        || name.starts_with("chrUn_")
        || name.starts_with("Un_")
        || name.starts_with("HLA-")
}

#[derive(Clone, Copy, Default)]
struct BndFilterContext {
    span_pair: u32,
    single_sample_strand_bias: bool,
    asym_anchor_mapq_waiver: bool,
    alt_haplotype: bool,
    alt_contig: bool,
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
    compute_atomic_vcf_filter_with_bnd_ctx(m1, m2_opt, status, is_somatic, None, config)
}

fn compute_atomic_vcf_filter_with_bnd_ctx(
    m1: FilterInputMetrics,
    m2_opt: Option<FilterInputMetrics>,
    status: &str,
    is_somatic: bool,
    bnd_ctx: Option<BndFilterContext>,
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

    let block_low_dp_bnd_waiver =
        bnd_ctx.is_some_and(|ctx| min_pair_dp < min_depth && min_pair_vd < 5 && ctx.span_pair == 0);
    let hi_or_ss_exc = if block_low_dp_bnd_waiver {
        false
    } else if is_somatic {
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
    let eff_pair_mq = if bnd_ctx.is_some_and(|ctx| ctx.asym_anchor_mapq_waiver) {
        mq1_r.max(mq2_r)
    } else {
        min_pair_mq
    };
    if eff_pair_mq < min_mapq && (is_somatic || min_pair_af < 0.8) {
        push_float_filter_tag(&mut tags, "Q", min_mapq, raw_mq);
    }
    if !is_somatic && bnd_ctx.is_some_and(|ctx| ctx.single_sample_strand_bias) {
        tags.push("Bias".to_string());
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
    if let Some(ctx) = bnd_ctx {
        if ctx.alt_haplotype {
            tags.push("AltHaplotype".to_string());
        } else if ctx.alt_contig {
            tags.push("AltContig".to_string());
        }
    }

    if tags.is_empty() {
        "PASS".to_string()
    } else {
        tags.join(";")
    }
}

#[derive(Clone, Debug)]
struct PendingBndSide {
    tid: u32,
    chrom: String,
    pos: Pos1,
    ref_base: u8,
    alt: String,
    orient: BndOrientation,
    offtarget_mate: bool,
    dp: u32,
    vd: u32,
    ref_fwd: u32,
    ref_rev: u32,
    alt_fwd: u32,
    alt_rev: u32,
    mean_qual: f64,
    mean_mapq: f64,
    sr: u32,
    sp: u32,
    normal_dp: u32,
    normal_vd: u32,
    normal_ref_fwd: u32,
    normal_ref_rev: u32,
    normal_alt_fwd: u32,
    normal_alt_rev: u32,
    normal_mean_qual: f64,
    normal_mean_mapq: f64,
    normal_sr: u32,
    normal_sp: u32,
    qual: f64,
    plat_stats: Option<Box<crate::hybrid::PlatformCounts>>,
}

impl PendingBndSide {
    #[inline]
    fn into_breakend(
        self,
        id: String,
        mate_id: String,
        event_id: String,
        mate_chrom: String,
        mate_tid: u32,
        mate_pos: Pos1,
        imprecise: bool,
        filter: String,
        status: String,
    ) -> Pass2BndBreakend {
        Pass2BndBreakend {
            chrom: self.chrom,
            tid: self.tid,
            pos: self.pos,
            ref_base: self.ref_base,
            alt: self.alt,
            id,
            mate_id,
            event_id,
            orient: self.orient,
            mate_chrom,
            mate_tid,
            mate_pos,
            imprecise,
            offtarget_mate: self.offtarget_mate,
            dp: self.dp,
            vd: self.vd,
            ref_fwd: self.ref_fwd,
            ref_rev: self.ref_rev,
            alt_fwd: self.alt_fwd,
            alt_rev: self.alt_rev,
            mean_qual: self.mean_qual,
            mean_mapq: self.mean_mapq,
            sr: self.sr,
            sp: self.sp,
            normal_dp: self.normal_dp,
            normal_vd: self.normal_vd,
            normal_ref_fwd: self.normal_ref_fwd,
            normal_ref_rev: self.normal_ref_rev,
            normal_alt_fwd: self.normal_alt_fwd,
            normal_alt_rev: self.normal_alt_rev,
            normal_mean_qual: self.normal_mean_qual,
            normal_mean_mapq: self.normal_mean_mapq,
            normal_sr: self.normal_sr,
            normal_sp: self.normal_sp,
            filter,
            status,
            qual: self.qual,
            plat_stats: self.plat_stats,
        }
    }
}

#[derive(Clone, Debug)]
struct PendingBndEvent {
    bp1: PendingBndSide,
    bp2: PendingBndSide,
    imprecise: bool,
    tumor_dp_mols: u32,
    filter: String,
    status: String,
}

impl PendingBndEvent {
    #[inline]
    fn into_pair(self, event_num: usize) -> Pass2BndPair {
        let event_id = format!("VRBND_{event_num}");
        let id1 = format!("VRBND_{event_num}_1");
        let id2 = format!("VRBND_{event_num}_2");
        let chrom1 = self.bp1.chrom.clone();
        let tid1 = self.bp1.tid;
        let pos1 = self.bp1.pos;
        let chrom2 = self.bp2.chrom.clone();
        let tid2 = self.bp2.tid;
        let pos2 = self.bp2.pos;

        let bp1 = self.bp1.into_breakend(
            id1.clone(),
            id2.clone(),
            event_id.clone(),
            chrom2,
            tid2,
            pos2,
            self.imprecise,
            self.filter.clone(),
            self.status.clone(),
        );
        let bp2 = self.bp2.into_breakend(
            id2,
            id1,
            event_id,
            chrom1,
            tid1,
            pos1,
            self.imprecise,
            self.filter,
            self.status,
        );

        Pass2BndPair { bp1, bp2 }
    }
}

#[derive(Clone, Copy, Default)]
struct PairFragSummary {
    has_sr: bool,
    has_dp: bool,
    rev1: Option<bool>,
    rev2: Option<bool>,
    dir1: u8,
    dir2: u8,
    mq1: Option<u8>,
    mq2: Option<u8>,
    qual1: Option<f64>,
    qual2: Option<f64>,
}

impl PairFragSummary {
    fn observe_side1(&mut self, obs: &SideFragObs) {
        self.has_sr |= obs.has_sr;
        self.has_dp |= obs.has_dp;
        let dir = obs.read_dir_mask & DIR_MASK_BITS;
        self.dir1 |= dir;
        if obs.has_dp && !obs.has_sr && (obs.read_dir_mask & DIR_MASK_PE_R12) != 0 {
            if (dir & 0b01) != 0 {
                self.dir2 |= 0b10;
            }
            if (dir & 0b10) != 0 {
                self.dir2 |= 0b01;
            }
        }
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
        let dir = obs.read_dir_mask & DIR_MASK_BITS;
        self.dir2 |= dir;
        if obs.has_dp && !obs.has_sr && (obs.read_dir_mask & DIR_MASK_PE_R12) != 0 {
            if (dir & 0b01) != 0 {
                self.dir1 |= 0b10;
            }
            if (dir & 0b10) != 0 {
                self.dir1 |= 0b01;
            }
        }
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct SomaticPolyATsdMark {
    tid: u32,
    pos: Pos1,
    clip_is_right: bool,
}

fn count_local_expected_clips(
    pileup_obs: &[CompactPileupObs],
    pos: Pos1,
    clip_is_right: bool,
) -> u32 {
    let mut seen = BTreeSet::new();
    for obs in pileup_obs {
        let hit = if clip_is_right {
            obs.aln_end.abs_diff(pos.0) <= 3 && u32::from(obs.trail_total) >= MIN_SA_CLIP_BP
        } else {
            obs.aln_start.abs_diff(pos.0) <= 3 && u32::from(obs.lead_total) >= MIN_SA_CLIP_BP
        };
        if hit {
            seen.insert(obs.qname_hash);
        }
    }
    u32::try_from(seen.len()).unwrap_or(u32::MAX)
}

fn record_somatic_polya_tsd_marks_if_applicable(
    cand: &BndClusterCandidate,
    side1: &SideWindowEvidence,
    side2: &SideWindowEvidence,
    is_somatic: bool,
    marks: &mut BTreeSet<SomaticPolyATsdMark>,
) {
    if !is_somatic || cand.tid1 == cand.tid2 {
        return;
    }
    let c1_right = cand.orient.bp1_clip_is_right();
    let c2_right = cand.orient.bp2_clip_is_right();
    if is_poly_a_or_t_tail(&side1.consensus_tail)
        && count_local_expected_clips(&side1.tumor_pileup_obs, side1.refined_pos, c1_right) >= 3
        && count_local_expected_clips(&side1.normal_pileup_obs, side1.refined_pos, c1_right) == 0
    {
        marks.insert(SomaticPolyATsdMark {
            tid: cand.tid1,
            pos: side1.refined_pos,
            clip_is_right: c1_right,
        });
    }
    if is_poly_a_or_t_tail(&side2.consensus_tail)
        && count_local_expected_clips(&side2.tumor_pileup_obs, side2.refined_pos, c2_right) >= 3
        && count_local_expected_clips(&side2.normal_pileup_obs, side2.refined_pos, c2_right) == 0
    {
        marks.insert(SomaticPolyATsdMark {
            tid: cand.tid2,
            pos: side2.refined_pos,
            clip_is_right: c2_right,
        });
    }
}

fn compute_single_sample_bnd_sbf(
    ref_fwd: u32,
    ref_rev: u32,
    alt_fwd: u32,
    alt_rev: u32,
    fisher_mle: bool,
) -> f64 {
    let rf = i32::try_from(ref_fwd).unwrap_or(i32::MAX);
    let rr = i32::try_from(ref_rev).unwrap_or(i32::MAX);
    let af = i32::try_from(alt_fwd).unwrap_or(i32::MAX);
    let ar = i32::try_from(alt_rev).unwrap_or(i32::MAX);
    FisherExact::new_with_mode(rf, rr, af, ar, fisher_mle).get_p_value()
}

#[cfg(test)]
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
    let mut dummy_marks = BTreeSet::new();
    evaluate_and_build_bnd_event_with_marks(
        cand,
        chrom1,
        chrom2,
        side1,
        side2,
        normalized_bed,
        unrestricted_bed,
        is_somatic,
        config,
        &mut dummy_marks,
        None,
    )
}

fn evaluate_and_build_bnd_event_with_marks(
    cand: &BndClusterCandidate,
    chrom1: &str,
    chrom2: &str,
    side1: &SideWindowEvidence,
    side2: &SideWindowEvidence,
    normalized_bed: &BTreeMap<u32, Vec<(u32, u32)>>,
    unrestricted_bed: bool,
    is_somatic: bool,
    config: &Config,
    polya_marks: &mut BTreeSet<SomaticPolyATsdMark>,
    sv_caps: Option<&SvCapTelemetry>,
) -> Option<PendingBndEvent> {
    let c1_right = cand.orient.bp1_clip_is_right();
    let c2_right = cand.orient.bp2_clip_is_right();

    record_somatic_polya_tsd_marks_if_applicable(cand, side1, side2, is_somatic, polya_marks);

    // Layer 2 & Layer 3 multi-platform + `config.adaptor` check on `consensus_tail`:
    let mut clean_tail1 =
        sanitize_consensus_tail_for_adapters(&side1.consensus_tail, c1_right, config)?;
    let mut clean_tail2 =
        sanitize_consensus_tail_for_adapters(&side2.consensus_tail, c2_right, config)?;

    // Low-complexity consensus tail suppression (`>= 75%` 1-base, `>= 85%` 2-base, or entropy `< 1.0` bits/bp):
    // Clear low-complexity tails so they cannot promote split-only homopolymer/poly-A chimeras to `PRECISE`,
    // while allowing high-MAPQ discordant-pair clusters (`SV_17`, `SV_88`, `SV_100`, `SV_105`) to reach
    // the DP-only `IMPRECISE` gate and post-BND `M-TSD` MEI collapse.
    if clean_tail1.len() >= SHORT_TAIL_EXACT_BP && is_low_complexity_acgt(&clean_tail1) {
        clean_tail1.clear();
    }
    if clean_tail2.len() >= SHORT_TAIL_EXACT_BP && is_low_complexity_acgt(&clean_tail2) {
        clean_tail2.clear();
    }

    let mut bp1 = side1.refined_pos;
    let mut bp2 = side2.refined_pos;
    let mut ins_side1: Vec<u8> = Vec::new();
    let mut tail_resolved = false;
    let allow_dp_overhang = cand.tumor_sr == 0 && cand.tumor_dp > 0;

    if !clean_tail1.is_empty() {
        if let Some((refined_mate, ins)) = resolve_tail_against_mate_ref_ext(
            &clean_tail1,
            c1_right,
            c2_right,
            cand.orient.sa_same_strand(),
            &side2.ref_seq,
            side2.ref_start,
            bp2,
            allow_dp_overhang,
        ) {
            bp2 = refined_mate;
            ins_side1 = ins;
            tail_resolved = true;
        }
    }
    if !tail_resolved && !clean_tail2.is_empty() {
        let recip = cand.orient.reciprocal();
        if let Some((refined_mate, ins2)) = resolve_tail_against_mate_ref_ext(
            &clean_tail2,
            recip.bp1_clip_is_right(),
            recip.bp2_clip_is_right(),
            recip.sa_same_strand(),
            &side1.ref_seq,
            side1.ref_start,
            bp1,
            allow_dp_overhang,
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

    if ins_matches_any_adapter(&ins_side1, config) {
        return None;
    }

    // Reject candidate junctions whose retained `arm1` or `arm2` reference flank (`64 bp`) is a
    // low-complexity homopolymer/dinucleotide sink (e.g. Wroclaw `chr2:32.92M` / `chr5:126.85M` poly-G sinks).
    let arm1_check = extract_mate_arm_for_tail_match(
        !c1_right,
        c1_right,
        true,
        &side1.ref_seq,
        side1.ref_start,
        bp1,
        LOW_COMPLEXITY_ARM_CHECK_BP,
    );
    let arm2_check = extract_mate_arm_for_tail_match(
        c1_right,
        c2_right,
        cand.orient.sa_same_strand(),
        &side2.ref_seq,
        side2.ref_start,
        bp2,
        LOW_COMPLEXITY_ARM_CHECK_BP,
    );
    if arm1_check
        .as_deref()
        .is_some_and(|a| a.len() >= SHORT_TAIL_EXACT_BP && is_low_complexity_acgt(a))
        || arm2_check
            .as_deref()
            .is_some_and(|a| a.len() >= SHORT_TAIL_EXACT_BP && is_low_complexity_acgt(a))
    {
        return None;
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
    let score_reads1 = to_score_reads(&selected1, c1_right);
    let score_reads2 = to_score_reads(&selected2, c2_right);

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
    let mut rejected_unverified_tumor_sr = 0u32;
    let hap_sup1;
    let hap_sup2;

    if !(cand.tid1 == cand.tid2 && bp1 == bp2) {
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
            let mut base_sup1 = HaplotypeSupport::default();
            let mut base_sup2 = HaplotypeSupport::default();
            let mut detailed1 = Vec::new();
            let mut detailed2 = Vec::new();
            let loc1 = sv_caps.map(|_| format!("{chrom1}:{}", bp1.0));
            let loc2 = sv_caps.map(|_| format!("{chrom2}:{}", bp2.0));
            if let Some((s1, d1)) = score_reads_against_haplotypes_detailed_with_caps(
                &haps.ref1_hap,
                &haps.alt_hap_side1,
                &score_reads1,
                &score_cfg,
                sv_caps,
                loc1.as_deref(),
            ) {
                base_sup1 = s1;
                detailed1 = d1;
            }
            if let Some((s2, d2)) = score_reads_against_haplotypes_detailed_with_caps(
                &haps.ref2_hap,
                &haps.alt_hap_side2,
                &score_reads2,
                &score_cfg,
                sv_caps,
                loc2.as_deref(),
            ) {
                base_sup2 = s2;
                detailed2 = d2;
            }

            // Record every individual read passing `alt_score - ref_score >= 12` AND aligning
            // `>= 12 bp` of non-low-complexity bases across BOTH `arm1` and `arm2` beyond `ins_side1`.
            let mut bnd_cross_scratch = BndCrossScratch::default();
            let mut verified_tumor_sr_mols: BTreeSet<u64> = BTreeSet::new();
            let mut rejected_tumor_sr_mols: BTreeSet<u64> = BTreeSet::new();
            let mut verified_normal_sr_mols: BTreeSet<u64> = BTreeSet::new();
            let mut v1_margins = Vec::new();
            let mut v1_mq_sum = 0u64;
            let mut v1_fwd = 0u32;
            let mut v1_rev = 0u32;
            let mut v1_norm = 0u32;

            for ((&r, sr), sc_opt) in selected1
                .iter()
                .zip(score_reads1.iter())
                .zip(detailed1.iter())
            {
                let Some((sc, _)) = sc_opt else {
                    continue;
                };
                if sc.class == ReadSupportClass::Alt
                    && read_crosses_both_bnd_arms(
                        &haps.alt_hap_side1,
                        haps.side1_left_arm_len,
                        haps.ins_len,
                        sr,
                        sc.alt_score,
                        &score_cfg,
                        &mut bnd_cross_scratch,
                        sv_caps,
                        loc1.as_deref(),
                    )
                {
                    let q_val = mean_read_phred(&r.qual_ascii);
                    if r.is_tumor {
                        verified_tumor_sr_mols.insert(r.qname_hash);
                        v1_margins.push(sc.alt_margin);
                        v1_mq_sum = v1_mq_sum.saturating_add(u64::from(r.mapq));
                        if r.is_rev {
                            v1_rev = v1_rev.saturating_add(1);
                        } else {
                            v1_fwd = v1_fwd.saturating_add(1);
                        }
                        let entry = tumor_pair_frags.entry(r.qname_hash).or_default();
                        entry.has_sr = true;
                        if let Some(obs) = side1.tumor_frags.get(&r.qname_hash) {
                            entry.dir1 |= obs.read_dir_mask & DIR_MASK_BITS;
                        }
                        entry.rev1 = Some(r.is_rev);
                        entry.mq1 = Some(entry.mq1.map_or(r.mapq, |c| c.max(r.mapq)));
                        entry.qual1 = Some(entry.qual1.map_or(q_val, |c| c.max(q_val)));
                    } else {
                        verified_normal_sr_mols.insert(r.qname_hash);
                        v1_norm = v1_norm.saturating_add(1);
                        let entry = normal_pair_frags.entry(r.qname_hash).or_default();
                        entry.has_sr = true;
                        if let Some(obs) = side1.normal_frags.get(&r.qname_hash) {
                            entry.dir1 |= obs.read_dir_mask & DIR_MASK_BITS;
                        }
                        entry.rev1 = Some(r.is_rev);
                        entry.mq1 = Some(entry.mq1.map_or(r.mapq, |c| c.max(r.mapq)));
                        entry.qual1 = Some(entry.qual1.map_or(q_val, |c| c.max(q_val)));
                    }
                } else if sc.class == ReadSupportClass::Alt {
                    // Drop unverified Pass-1/SA SR flags that failed 2-arm crossing unless another arm verified the molecule.
                    if r.is_tumor {
                        rejected_tumor_sr_mols.insert(r.qname_hash);
                        if !verified_tumor_sr_mols.contains(&r.qname_hash) {
                            if let Some(entry) = tumor_pair_frags.get_mut(&r.qname_hash) {
                                entry.has_sr = false;
                            }
                        }
                    } else if !verified_normal_sr_mols.contains(&r.qname_hash) {
                        if let Some(entry) = normal_pair_frags.get_mut(&r.qname_hash) {
                            entry.has_sr = false;
                        }
                    }
                }
            }
            hap_sup1 = recompute_verified_haplotype_support(
                &mut v1_margins,
                v1_mq_sum,
                v1_fwd,
                v1_rev,
                v1_norm,
                base_sup1,
                &score_cfg,
            );

            let mut v2_margins = Vec::new();
            let mut v2_mq_sum = 0u64;
            let mut v2_fwd = 0u32;
            let mut v2_rev = 0u32;
            let mut v2_norm = 0u32;

            for ((&r, sr), sc_opt) in selected2
                .iter()
                .zip(score_reads2.iter())
                .zip(detailed2.iter())
            {
                let Some((sc, _)) = sc_opt else {
                    continue;
                };
                if sc.class == ReadSupportClass::Alt
                    && read_crosses_both_bnd_arms(
                        &haps.alt_hap_side2,
                        haps.side2_left_arm_len,
                        haps.ins_len,
                        sr,
                        sc.alt_score,
                        &score_cfg,
                        &mut bnd_cross_scratch,
                        sv_caps,
                        loc2.as_deref(),
                    )
                {
                    let q_val = mean_read_phred(&r.qual_ascii);
                    if r.is_tumor {
                        verified_tumor_sr_mols.insert(r.qname_hash);
                        v2_margins.push(sc.alt_margin);
                        v2_mq_sum = v2_mq_sum.saturating_add(u64::from(r.mapq));
                        if r.is_rev {
                            v2_rev = v2_rev.saturating_add(1);
                        } else {
                            v2_fwd = v2_fwd.saturating_add(1);
                        }
                        let entry = tumor_pair_frags.entry(r.qname_hash).or_default();
                        entry.has_sr = true;
                        if let Some(obs) = side2.tumor_frags.get(&r.qname_hash) {
                            entry.dir2 |= obs.read_dir_mask & DIR_MASK_BITS;
                        }
                        entry.rev2 = Some(r.is_rev);
                        entry.mq2 = Some(entry.mq2.map_or(r.mapq, |c| c.max(r.mapq)));
                        entry.qual2 = Some(entry.qual2.map_or(q_val, |c| c.max(q_val)));
                    } else {
                        verified_normal_sr_mols.insert(r.qname_hash);
                        v2_norm = v2_norm.saturating_add(1);
                        let entry = normal_pair_frags.entry(r.qname_hash).or_default();
                        entry.has_sr = true;
                        if let Some(obs) = side2.normal_frags.get(&r.qname_hash) {
                            entry.dir2 |= obs.read_dir_mask & DIR_MASK_BITS;
                        }
                        entry.rev2 = Some(r.is_rev);
                        entry.mq2 = Some(entry.mq2.map_or(r.mapq, |c| c.max(r.mapq)));
                        entry.qual2 = Some(entry.qual2.map_or(q_val, |c| c.max(q_val)));
                    }
                } else if sc.class == ReadSupportClass::Alt {
                    if r.is_tumor {
                        rejected_tumor_sr_mols.insert(r.qname_hash);
                        if !verified_tumor_sr_mols.contains(&r.qname_hash) {
                            if let Some(entry) = tumor_pair_frags.get_mut(&r.qname_hash) {
                                entry.has_sr = false;
                            }
                        }
                    } else if !verified_normal_sr_mols.contains(&r.qname_hash) {
                        if let Some(entry) = normal_pair_frags.get_mut(&r.qname_hash) {
                            entry.has_sr = false;
                        }
                    }
                }
            }
            rejected_unverified_tumor_sr = u32::try_from(
                rejected_tumor_sr_mols
                    .difference(&verified_tumor_sr_mols)
                    .count(),
            )
            .unwrap_or(u32::MAX);
            hap_sup2 = recompute_verified_haplotype_support(
                &mut v2_margins,
                v2_mq_sum,
                v2_fwd,
                v2_rev,
                v2_norm,
                base_sup2,
                &score_cfg,
            );

            let dedup_verified_sr = u32::try_from(verified_tumor_sr_mols.len()).unwrap_or(u32::MAX);
            let dedup_dp_only = u32::try_from(
                tumor_pair_frags
                    .values()
                    .filter(|f| !f.has_sr && f.has_dp)
                    .count(),
            )
            .unwrap_or(u32::MAX)
            .max(cand.tumor_dp);
            let margins_ok = (hap_sup1.alt_vd == 0
                || hap_sup1.median_alt_margin >= f64::from(PASS2_MIN_SCORE_MARGIN))
                && (hap_sup2.alt_vd == 0
                    || hap_sup2.median_alt_margin >= f64::from(PASS2_MIN_SCORE_MARGIN));
            let bilateral_precise_mq_ok = (hap_sup1.alt_vd == 0 || hap_sup1.mean_mapq >= 10.0)
                && (hap_sup2.alt_vd == 0 || hap_sup2.mean_mapq >= 10.0);

            let mut obs_mq1_sum = 0u64;
            let mut obs_mq1_cnt = 0u32;
            let mut obs_mq1_ge30 = 0u32;
            let mut obs_mq2_sum = 0u64;
            let mut obs_mq2_cnt = 0u32;
            let mut obs_mq2_ge30 = 0u32;
            for f in tumor_pair_frags.values() {
                if f.has_sr || f.has_dp {
                    if let Some(m1) = f.mq1 {
                        obs_mq1_sum = obs_mq1_sum.saturating_add(u64::from(m1));
                        obs_mq1_cnt = obs_mq1_cnt.saturating_add(1);
                        if f64::from(m1) >= MIN_ASYM_ANCHOR_MEAN_MAPQ {
                            obs_mq1_ge30 = obs_mq1_ge30.saturating_add(1);
                        }
                    }
                    if let Some(m2) = f.mq2 {
                        obs_mq2_sum = obs_mq2_sum.saturating_add(u64::from(m2));
                        obs_mq2_cnt = obs_mq2_cnt.saturating_add(1);
                        if f64::from(m2) >= MIN_ASYM_ANCHOR_MEAN_MAPQ {
                            obs_mq2_ge30 = obs_mq2_ge30.saturating_add(1);
                        }
                    }
                }
            }
            let eff_mq1 = if obs_mq1_cnt > 0 {
                (obs_mq1_sum as f64) / f64::from(obs_mq1_cnt)
            } else {
                hap_sup1.mean_mapq.max(cand.mean_mapq1)
            };
            let eff_mq2 = if obs_mq2_cnt > 0 {
                (obs_mq2_sum as f64) / f64::from(obs_mq2_cnt)
            } else {
                hap_sup2.mean_mapq.max(cand.mean_mapq2)
            };
            let normal_clean = cand.normal_sr == 0
                && cand.normal_dp == 0
                && !normal_pair_frags.values().any(|f| f.has_sr || f.has_dp);
            let anchor_mq30_ok = eff_mq1.max(eff_mq2) >= MIN_ASYM_ANCHOR_MEAN_MAPQ
                || (eff_mq1 >= MIN_IMPRECISE_MEAN_MAPQ && obs_mq1_ge30 >= 2)
                || (eff_mq2 >= MIN_IMPRECISE_MEAN_MAPQ && obs_mq2_ge30 >= 2);
            let asym_precise_ok = is_somatic
                && normal_clean
                && anchor_mq30_ok
                && (dedup_verified_sr >= 2 || (dedup_verified_sr >= 1 && dedup_dp_only >= 3));

            if margins_ok
                && ((bilateral_precise_mq_ok
                    && (dedup_verified_sr >= 2 || (dedup_verified_sr >= 1 && dedup_dp_only >= 2)))
                    || asym_precise_ok)
            {
                precise_verified = true;
            }
        }
    }

    if !precise_verified {
        bp1 = cand.bp1_est;
        bp2 = cand.bp2_est;
        ins_side1.clear();
    }
    if cand.tid1 == cand.tid2 && bp1 == bp2 {
        return None;
    }

    let in_norm_bed = |tid: u32, pos: Pos1| -> bool {
        normalized_bed
            .get(&tid)
            .is_some_and(|ivs| sorted_disjoint_contains(ivs, pos))
    };
    let (bp1_in_bed, bp2_in_bed) = if unrestricted_bed {
        (true, true)
    } else {
        (in_norm_bed(cand.tid1, bp1), in_norm_bed(cand.tid2, bp2))
    };
    if !unrestricted_bed && !bp1_in_bed && !bp2_in_bed {
        return None;
    }

    let (
        mut raw_tumor_dp1,
        mut raw_tumor_ref_fwd1,
        mut raw_tumor_ref_rev1,
        tumor_local_mean_qual1,
        tumor_local_mean_mapq1,
    ) = summarize_pileup_at_pos(
        &side1.tumor_pileup_obs,
        &side1.tumor_frags,
        Some(&tumor_pair_frags),
        precise_verified,
        bp1,
        cand.orient.bp1_clip_is_right(),
        DEFAULT_MISSING_PHRED,
    );
    let (
        mut raw_tumor_dp2,
        mut raw_tumor_ref_fwd2,
        mut raw_tumor_ref_rev2,
        tumor_local_mean_qual2,
        tumor_local_mean_mapq2,
    ) = summarize_pileup_at_pos(
        &side2.tumor_pileup_obs,
        &side2.tumor_frags,
        Some(&tumor_pair_frags),
        precise_verified,
        bp2,
        cand.orient.bp2_clip_is_right(),
        DEFAULT_MISSING_PHRED,
    );

    // Aggregate deduplicated Tumor & Normal fragment counts and per-side MAPQ / QUAL / strand stats.
    let mut tumor_sr = 0u32;
    let mut tumor_sp = 0u32;
    let mut t_alt_fwd1 = 0u32;
    let mut t_alt_rev1 = 0u32;
    let mut t_alt_fwd2 = 0u32;
    let mut t_alt_rev2 = 0u32;
    let mut t_dir1 = 0u8;
    let mut t_dir2 = 0u8;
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
        t_dir1 |= frag.dir1;
        t_dir2 |= frag.dir2;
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

    // Reconcile against Pass 1 deduplicated counts if a read lay outside the +/-600 bp sub-window,
    // without double-counting Pass 1 DP molecules promoted to SR in Pass 2 (`vd == tumor_sr + tumor_sp`).
    let add_orient_strand_counts = |orient: BndOrientation,
                                    extra: u32,
                                    fwd1: &mut u32,
                                    rev1: &mut u32,
                                    fwd2: &mut u32,
                                    rev2: &mut u32| {
        if matches!(
            orient,
            BndOrientation::MinusPlus | BndOrientation::MinusMinus
        ) {
            *rev1 = rev1.saturating_add(extra);
        } else {
            *fwd1 = fwd1.saturating_add(extra);
        }
        if matches!(
            orient,
            BndOrientation::PlusMinus | BndOrientation::MinusMinus
        ) {
            *rev2 = rev2.saturating_add(extra);
        } else {
            *fwd2 = fwd2.saturating_add(extra);
        }
    };

    if !precise_verified {
        tumor_sr = 0;
        if tumor_sp < cand.tumor_dp {
            let extra = cand.tumor_dp - tumor_sp;
            tumor_sp = cand.tumor_dp;
            add_orient_strand_counts(
                cand.orient,
                extra,
                &mut t_alt_fwd1,
                &mut t_alt_rev1,
                &mut t_alt_fwd2,
                &mut t_alt_rev2,
            );
        }
    } else {
        let eff_cand_tumor_sr = cand.tumor_sr.saturating_sub(rejected_unverified_tumor_sr);
        let pass2_total = tumor_sr.saturating_add(tumor_sp);
        let pass1_total = eff_cand_tumor_sr.saturating_add(cand.tumor_dp);
        if pass2_total < pass1_total {
            let missing = pass1_total - pass2_total;
            let extra_sr = eff_cand_tumor_sr.saturating_sub(tumor_sr).min(missing);
            let extra_sp = missing - extra_sr;
            tumor_sr = tumor_sr.saturating_add(extra_sr);
            tumor_sp = tumor_sp.saturating_add(extra_sp);
            add_orient_strand_counts(
                cand.orient,
                missing,
                &mut t_alt_fwd1,
                &mut t_alt_rev1,
                &mut t_alt_fwd2,
                &mut t_alt_rev2,
            );
        }
    }

    let mean_mapq1 = if t_mq1_cnt > 0 {
        (t_mq1_sum as f64) / f64::from(t_mq1_cnt)
    } else if tumor_local_mean_mapq1 > 0.0 {
        tumor_local_mean_mapq1
    } else {
        cand.mean_mapq1
    };
    let mean_mapq2 = if t_mq2_cnt > 0 {
        (t_mq2_sum as f64) / f64::from(t_mq2_cnt)
    } else if tumor_local_mean_mapq2 > 0.0 {
        tumor_local_mean_mapq2
    } else {
        cand.mean_mapq2
    };

    let mean_qual1 = if t_q1_cnt > 0 {
        t_q1_sum / f64::from(t_q1_cnt)
    } else if t_q2_cnt > 0 {
        t_q2_sum / f64::from(t_q2_cnt)
    } else {
        tumor_local_mean_qual1
    };
    let mean_qual2 = if t_q2_cnt > 0 {
        t_q2_sum / f64::from(t_q2_cnt)
    } else if t_q1_cnt > 0 {
        t_q1_sum / f64::from(t_q1_cnt)
    } else {
        tumor_local_mean_qual2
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

    // Reconcile distant Pass-1 Normal discordant pairs into `normal_sp` only (never back-filling
    // wide-radius Pass-1 `cand.normal_sr` that failed exact-breakpoint and haplotype verification).
    let pass2_normal_total = normal_sr.saturating_add(normal_sp);
    if cand.normal_dp > pass2_normal_total {
        let missing_sp = cand.normal_dp - pass2_normal_total;
        normal_sp = normal_sp.saturating_add(missing_sp);
        add_orient_strand_counts(
            cand.orient,
            missing_sp,
            &mut n_alt_fwd1,
            &mut n_alt_rev1,
            &mut n_alt_fwd2,
            &mut n_alt_rev2,
        );
    }

    let imprecise = if precise_verified {
        false
    } else {
        // DP-only `IMPRECISE` gate (`SV_140/SV_187`):
        // Requires `tumor_sp >= 5` when single-strand (`alt_fwd == 0 || alt_rev == 0` on either
        // breakend, rejecting `VD <= 4` unmarked PCR / optical duplicate chimeras) or `>= 4` when
        // bidirectional, `mean_mapq1 >= 20.0 && mean_mapq2 >= 20.0`, `normal_dp == 0` in somatic
        // mode, and `>= 500 bp` span for intra-chromosomal same-strand (`++`/`--`) clusters.
        let single_strand =
            t_alt_fwd1 == 0 || t_alt_rev1 == 0 || t_alt_fwd2 == 0 || t_alt_rev2 == 0;
        let min_dp_support = if single_strand {
            MIN_SINGLE_STRAND_IMPRECISE_DP_SUPPORT
        } else {
            MIN_IMPRECISE_DP_SUPPORT
        };
        let same_strand_span_ok = cand.tid1 != cand.tid2
            || !matches!(
                cand.orient,
                BndOrientation::PlusPlus | BndOrientation::MinusMinus
            )
            || bp2.0.abs_diff(bp1.0) >= MIN_IMPRECISE_INTRA_SAME_STRAND_SPAN_BP;
        let asym_anchor_imprecise = is_somatic
            && normal_sp == 0
            && normal_sr == 0
            && cand.normal_sr == 0
            && cand.normal_dp == 0
            && mean_mapq1.max(mean_mapq2) >= MIN_ASYM_ANCHOR_MEAN_MAPQ
            && mean_mapq1.min(mean_mapq2) < MIN_IMPRECISE_MEAN_MAPQ;
        let anchor_dir = if mean_mapq1 >= mean_mapq2 {
            t_dir1
        } else {
            t_dir2
        };
        let bidir_anchor = (anchor_dir & 0b11) == 0b11 || !single_strand;
        let mq_and_dp_ok = (tumor_sp >= min_dp_support
            && mean_mapq1 >= MIN_IMPRECISE_MEAN_MAPQ
            && mean_mapq2 >= MIN_IMPRECISE_MEAN_MAPQ)
            || (asym_anchor_imprecise && bidir_anchor && tumor_sp >= min_dp_support);
        let dp_ok = mq_and_dp_ok
            && same_strand_span_ok
            && (!is_somatic || (normal_sp == 0 && normal_sr == 0));
        if !dp_ok {
            return None;
        }
        true
    };

    let vd = tumor_sr.saturating_add(tumor_sp);
    if vd == 0 {
        return None;
    }
    let normal_vd = if is_somatic {
        normal_sr.saturating_add(normal_sp)
    } else {
        0
    };

    // Primer-trimmed intra-amplicon concatemer boundary depth reconciliation (`SRR15461543` `CSF3R`):
    // When <= 4 split-only reads sit 1-4 bp outside primer-trimmed wildtype amplicon boundaries
    // (`raw_ref == 0`, >= 10x inward depth cliff within 4 bp), evaluate depth against the adjacent
    // retained-arm amplicon body rather than artificially treating `VD/VD = 100%` AF.
    if !is_somatic
        && cand.tid1 == cand.tid2
        && bp2.0.abs_diff(bp1.0) <= 500
        && tumor_sp == 0
        && vd < 5
    {
        if raw_tumor_ref_fwd1.saturating_add(raw_tumor_ref_rev1) == 0 {
            let mut best_inw1 = (raw_tumor_dp1, raw_tumor_ref_fwd1, raw_tumor_ref_rev1);
            for step in [4u32, 16u32] {
                let inw_bp1 = if cand.orient.bp1_clip_is_right() {
                    Pos1(bp1.0.saturating_sub(step).max(1))
                } else {
                    Pos1(bp1.0.saturating_add(step))
                };
                let (inw_dp1, inw_rf1, inw_rr1, _, _) = summarize_pileup_at_pos(
                    &side1.tumor_pileup_obs,
                    &side1.tumor_frags,
                    Some(&tumor_pair_frags),
                    precise_verified,
                    inw_bp1,
                    cand.orient.bp1_clip_is_right(),
                    DEFAULT_MISSING_PHRED,
                );
                if inw_dp1 > best_inw1.0 {
                    best_inw1 = (inw_dp1, inw_rf1, inw_rr1);
                }
            }
            if best_inw1.0 >= raw_tumor_dp1.max(1).saturating_mul(10) {
                raw_tumor_dp1 = best_inw1.0;
                raw_tumor_ref_fwd1 = best_inw1.1;
                raw_tumor_ref_rev1 = best_inw1.2;
            }
        }
        if raw_tumor_ref_fwd2.saturating_add(raw_tumor_ref_rev2) == 0 {
            let mut best_inw2 = (raw_tumor_dp2, raw_tumor_ref_fwd2, raw_tumor_ref_rev2);
            for step in [4u32, 16u32] {
                let inw_bp2 = if cand.orient.bp2_clip_is_right() {
                    Pos1(bp2.0.saturating_sub(step).max(1))
                } else {
                    Pos1(bp2.0.saturating_add(step))
                };
                let (inw_dp2, inw_rf2, inw_rr2, _, _) = summarize_pileup_at_pos(
                    &side2.tumor_pileup_obs,
                    &side2.tumor_frags,
                    Some(&tumor_pair_frags),
                    precise_verified,
                    inw_bp2,
                    cand.orient.bp2_clip_is_right(),
                    DEFAULT_MISSING_PHRED,
                );
                if inw_dp2 > best_inw2.0 {
                    best_inw2 = (inw_dp2, inw_rf2, inw_rr2);
                }
            }
            if best_inw2.0 >= raw_tumor_dp2.max(1).saturating_mul(10) {
                raw_tumor_dp2 = best_inw2.0;
                raw_tumor_ref_fwd2 = best_inw2.1;
                raw_tumor_ref_rev2 = best_inw2.2;
            }
        }
    }

    let dp1 = raw_tumor_dp1.max(
        raw_tumor_ref_fwd1
            .saturating_add(raw_tumor_ref_rev1)
            .saturating_add(vd),
    );
    let dp2 = raw_tumor_dp2.max(
        raw_tumor_ref_fwd2
            .saturating_add(raw_tumor_ref_rev2)
            .saturating_add(vd),
    );

    let (
        normal_ref_fwd1,
        normal_ref_rev1,
        normal_dp1,
        normal_local_mean_qual1,
        normal_local_mean_mapq1,
        normal_ref_fwd2,
        normal_ref_rev2,
        normal_dp2,
        normal_local_mean_qual2,
        normal_local_mean_mapq2,
    ) = if is_somatic {
        let (raw_ndp1, nrf1, nrr1, nq1, nmq1) = summarize_pileup_at_pos(
            &side1.normal_pileup_obs,
            &side1.normal_frags,
            Some(&normal_pair_frags),
            true,
            bp1,
            cand.orient.bp1_clip_is_right(),
            0.0,
        );
        let (raw_ndp2, nrf2, nrr2, nq2, nmq2) = summarize_pileup_at_pos(
            &side2.normal_pileup_obs,
            &side2.normal_frags,
            Some(&normal_pair_frags),
            true,
            bp2,
            cand.orient.bp2_clip_is_right(),
            0.0,
        );
        let ndp1 = raw_ndp1.max(nrf1.saturating_add(nrr1).saturating_add(normal_vd));
        let ndp2 = raw_ndp2.max(nrf2.saturating_add(nrr2).saturating_add(normal_vd));
        (nrf1, nrr1, ndp1, nq1, nmq1, nrf2, nrr2, ndp2, nq2, nmq2)
    } else {
        (0, 0, 0, 0.0, 0.0, 0, 0, 0, 0.0, 0.0)
    };

    let normal_mean_mapq1 = if !is_somatic {
        0.0
    } else if n_mq1_cnt > 0 {
        (n_mq1_sum as f64) / f64::from(n_mq1_cnt)
    } else {
        normal_local_mean_mapq1
    };
    let normal_mean_mapq2 = if !is_somatic {
        0.0
    } else if n_mq2_cnt > 0 {
        (n_mq2_sum as f64) / f64::from(n_mq2_cnt)
    } else {
        normal_local_mean_mapq2
    };
    let normal_mean_qual1 = if !is_somatic {
        0.0
    } else if n_q1_cnt > 0 {
        n_q1_sum / f64::from(n_q1_cnt)
    } else {
        normal_local_mean_qual1
    };
    let normal_mean_qual2 = if !is_somatic {
        0.0
    } else if n_q2_cnt > 0 {
        n_q2_sum / f64::from(n_q2_cnt)
    } else {
        normal_local_mean_qual2
    };

    // Somatic Normal veto: `>= 2` same-orient DP or `>= 1` exact-bp SR in Normal -> `Germline`,
    // except single-molecule Tumor-in-Normal (`TiN`) override (`SV_82`) -> `LikelySomatic`.
    let status = if !is_somatic {
        String::new()
    } else if normal_sp >= NORMAL_VETO_MIN_DP || normal_sr >= NORMAL_VETO_MIN_SR {
        let allow_tin_override = !imprecise
            && normal_sr == 1
            && normal_sp == 0
            && vd >= 10
            && dp1 > 0
            && dp2 > 0
            && normal_dp1 > 0
            && normal_dp2 > 0
            && {
                let t_af1 = (f64::from(vd) / f64::from(dp1)).clamp(0.0, 1.0);
                let t_af2 = (f64::from(vd) / f64::from(dp2)).clamp(0.0, 1.0);
                let n_af1 = (f64::from(normal_vd) / f64::from(normal_dp1)).clamp(0.0, 1.0);
                let n_af2 = (f64::from(normal_vd) / f64::from(normal_dp2)).clamp(0.0, 1.0);
                let min_tumor_af = t_af1.min(t_af2);
                let min_normal_af = n_af1.min(n_af2);
                let max_normal_af = n_af1.max(n_af2);
                let p1 = compute_somatic_fisher_p(dp1, vd, normal_dp1, normal_vd, config.fisher);
                let p2 = compute_somatic_fisher_p(dp2, vd, normal_dp2, normal_vd, config.fisher);
                min_normal_af <= 0.03 && min_tumor_af >= 5.0 * max_normal_af && p1.max(p2) <= 0.001
            };
        if allow_tin_override {
            "LikelySomatic".to_string()
        } else {
            "Germline".to_string()
        }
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
    let single_sample_strand_bias = !is_somatic
        && vd >= 10
        && tumor_sp == 0
        && ((t_alt_fwd1.min(t_alt_rev1) == 0
            && compute_single_sample_bnd_sbf(
                raw_tumor_ref_fwd1,
                raw_tumor_ref_rev1,
                t_alt_fwd1,
                t_alt_rev1,
                config.fisher,
            ) < 0.01)
            || (t_alt_fwd2.min(t_alt_rev2) == 0
                && compute_single_sample_bnd_sbf(
                    raw_tumor_ref_fwd2,
                    raw_tumor_ref_rev2,
                    t_alt_fwd2,
                    t_alt_rev2,
                    config.fisher,
                ) < 0.01));
    let t_ge30_1 = tumor_pair_frags
        .values()
        .filter(|f| {
            ((precise_verified && f.has_sr) || f.has_dp)
                && f.mq1
                    .is_some_and(|m| f64::from(m) >= MIN_ASYM_ANCHOR_MEAN_MAPQ)
        })
        .count();
    let t_ge30_2 = tumor_pair_frags
        .values()
        .filter(|f| {
            ((precise_verified && f.has_sr) || f.has_dp)
                && f.mq2
                    .is_some_and(|m| f64::from(m) >= MIN_ASYM_ANCHOR_MEAN_MAPQ)
        })
        .count();
    let asym_anchor_mapq_waiver = is_somatic
        && normal_vd == 0
        && cand.normal_sr == 0
        && cand.normal_dp == 0
        && (mean_mapq1.max(mean_mapq2) >= MIN_ASYM_ANCHOR_MEAN_MAPQ
            || (mean_mapq1 >= MIN_IMPRECISE_MEAN_MAPQ && t_ge30_1 >= 2)
            || (mean_mapq2 >= MIN_IMPRECISE_MEAN_MAPQ && t_ge30_2 >= 2));
    let is_explicitly_targeted = |tid: u32| -> bool {
        !unrestricted_bed && normalized_bed.get(&tid).is_some_and(|ivs| !ivs.is_empty())
    };
    let any_alt_side_targeted = (is_alt_or_decoy_contig(chrom1)
        && is_explicitly_targeted(cand.tid1))
        || (is_alt_or_decoy_contig(chrom2) && is_explicitly_targeted(cand.tid2));
    let alt_haplotype = !any_alt_side_targeted && is_same_parent_alt_haplotype_pair(chrom1, chrom2);
    let is_untargeted_alt_or_decoy = |tid: u32, chrom: &str| -> bool {
        !is_explicitly_targeted(tid) && is_alt_or_decoy_contig(chrom)
    };
    let alt_contig = !alt_haplotype
        && (is_untargeted_alt_or_decoy(cand.tid1, chrom1)
            || is_untargeted_alt_or_decoy(cand.tid2, chrom2));
    let filter = compute_atomic_vcf_filter_with_bnd_ctx(
        m1,
        Some(m2),
        &status,
        is_somatic,
        Some(BndFilterContext {
            span_pair: tumor_sp,
            single_sample_strand_bias,
            asym_anchor_mapq_waiver,
            alt_haplotype,
            alt_contig,
        }),
        config,
    );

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

    let build_bnd_plat_stats =
        |primary: &SideWindowEvidence, secondary: &SideWindowEvidence, bp_pos: Pos1| {
            if !config.hybrid_active() {
                return None;
            }
            let mut pc = crate::hybrid::PlatformCounts::default();
            for (&qh, frag) in &tumor_pair_frags {
                if !((precise_verified && frag.has_sr) || frag.has_dp) {
                    continue;
                }
                let obs_opt = primary
                    .tumor_frags
                    .get(&qh)
                    .or_else(|| secondary.tumor_frags.get(&qh));
                if let Some(obs) = obs_opt {
                    if let Some(tag) = obs.platform {
                        let idx = tag.idx();
                        if let Some(v) = pc.vd.get_mut(idx) {
                            *v = v.saturating_add(1);
                        }
                        if let Some(m) = pc.alt_mq_sum.get_mut(idx) {
                            *m = m.saturating_add(u64::from(obs.mapq));
                        }
                    }
                }
            }
            for pobs in &primary.tumor_pileup_obs {
                if pobs.aln_start <= bp_pos.0 && bp_pos.0 <= pobs.aln_end {
                    if let Some(tag) = pobs.platform {
                        let idx = tag.idx();
                        if let Some(d) = pc.dp.get_mut(idx) {
                            *d = d.saturating_add(1);
                        }
                        if let Some(m) = pc.site_mq_sum.get_mut(idx) {
                            *m = m.saturating_add(u64::from(pobs.mapq));
                        }
                    }
                }
            }
            for p in 0..crate::hybrid::PLATFORM_TAG_COUNT {
                if let (Some(dp_p), Some(&vd_p)) = (pc.dp.get_mut(p), pc.vd.get(p)) {
                    if *dp_p < vd_p {
                        *dp_p = vd_p;
                    }
                }
            }
            Some(Box::new(pc))
        };
    let plat_stats1 = build_bnd_plat_stats(side1, side2, bp1);
    let plat_stats2 = build_bnd_plat_stats(side2, side1, bp2);

    let mut s1 = PendingBndSide {
        tid: cand.tid1,
        chrom: chrom1.to_string(),
        pos: bp1,
        ref_base: ref_base1,
        alt: alt1,
        orient: cand.orient,
        offtarget_mate: !bp2_in_bed,
        dp: dp1,
        vd,
        ref_fwd: raw_tumor_ref_fwd1,
        ref_rev: raw_tumor_ref_rev1,
        alt_fwd: t_alt_fwd1,
        alt_rev: t_alt_rev1,
        mean_qual: mean_qual1,
        mean_mapq: mean_mapq1,
        sr: tumor_sr,
        sp: tumor_sp,
        normal_dp: normal_dp1,
        normal_vd,
        normal_ref_fwd: normal_ref_fwd1,
        normal_ref_rev: normal_ref_rev1,
        normal_alt_fwd: if is_somatic { n_alt_fwd1 } else { 0 },
        normal_alt_rev: if is_somatic { n_alt_rev1 } else { 0 },
        normal_mean_qual: normal_mean_qual1,
        normal_mean_mapq: normal_mean_mapq1,
        normal_sr: if is_somatic { normal_sr } else { 0 },
        normal_sp: if is_somatic { normal_sp } else { 0 },
        qual: qual1,
        plat_stats: plat_stats1,
    };
    let mut s2 = PendingBndSide {
        tid: cand.tid2,
        chrom: chrom2.to_string(),
        pos: bp2,
        ref_base: ref_base2,
        alt: alt2,
        orient: recip_orient,
        offtarget_mate: !bp1_in_bed,
        dp: dp2,
        vd,
        ref_fwd: raw_tumor_ref_fwd2,
        ref_rev: raw_tumor_ref_rev2,
        alt_fwd: t_alt_fwd2,
        alt_rev: t_alt_rev2,
        mean_qual: mean_qual2,
        mean_mapq: mean_mapq2,
        sr: tumor_sr,
        sp: tumor_sp,
        normal_dp: normal_dp2,
        normal_vd,
        normal_ref_fwd: normal_ref_fwd2,
        normal_ref_rev: normal_ref_rev2,
        normal_alt_fwd: if is_somatic { n_alt_fwd2 } else { 0 },
        normal_alt_rev: if is_somatic { n_alt_rev2 } else { 0 },
        normal_mean_qual: normal_mean_qual2,
        normal_mean_mapq: normal_mean_mapq2,
        normal_sr: if is_somatic { normal_sr } else { 0 },
        normal_sp: if is_somatic { normal_sp } else { 0 },
        qual: qual2,
        plat_stats: plat_stats2,
    };

    let raw_tumor_dp_mols =
        u32::try_from(tumor_pair_frags.values().filter(|f| f.has_dp).count()).unwrap_or(u32::MAX);
    let tumor_dp_mols = raw_tumor_dp_mols.max(cand.tumor_dp).max(tumor_sp);

    // Ensure canonical ordering `(bp1.tid, bp1.pos) <= (bp2.tid, bp2.pos)` even if microhomology shifted intra-chr coords.
    if (s1.tid, s1.pos.0) > (s2.tid, s2.pos.0) {
        std::mem::swap(&mut s1, &mut s2);
    }

    Some(PendingBndEvent {
        bp1: s1,
        bp2: s2,
        imprecise,
        tumor_dp_mols,
        filter,
        status,
    })
}

fn align_assembled_contig_to_insertion(
    ref_seq: &[u8],
    ref_start: Pos1,
    contig: &AssembledContig,
    sv_caps: Option<&SvCapTelemetry>,
    locus: Option<&str>,
) -> Option<AlignedSvEvent> {
    let ev = align_anchored_contig_to_ref_with_caps(
        ref_seq,
        ref_start,
        &contig.seq,
        contig.ref_anchor_left,
        contig.ref_anchor_right,
        &PASS2_ALIGN_CONFIG,
        sv_caps,
        locus,
    )
    .or_else(|| {
        align_contig_to_ref_with_caps(
            ref_seq,
            ref_start,
            &contig.seq,
            &PASS2_ALIGN_CONFIG,
            sv_caps,
            locus,
        )
    })?;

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

#[cfg(test)]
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
    sv_caps: Option<&SvCapTelemetry>,
) -> Option<Pass2RescuedIns> {
    build_rescued_ins_inner(
        tid,
        chrom,
        pos,
        ref_allele,
        alt_allele,
        sv_len,
        imprecise,
        ref_hap,
        alt_hap,
        None,
        score_reads,
        metas,
        raw_tumor_dp_at_pos,
        raw_tumor_ref_fwd,
        raw_tumor_ref_rev,
        raw_normal_dp_at_pos,
        raw_normal_ref_fwd,
        raw_normal_ref_rev,
        score_cfg,
        is_somatic,
        config,
        sv_caps,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal Pass 2 rescued-insertion builder shares scoring, depth, and optional event-level breakpoint verification"
)]
fn build_rescued_ins_inner(
    tid: u32,
    chrom: &str,
    pos: Pos1,
    ref_allele: Vec<u8>,
    alt_allele: Vec<u8>,
    sv_len: i32,
    imprecise: bool,
    ref_hap: &[u8],
    alt_hap: &[u8],
    event_ctx: Option<(&AlignedSvEvent, &[u8], Pos1)>,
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
    sv_caps: Option<&SvCapTelemetry>,
) -> Option<Pass2RescuedIns> {
    let loc = sv_caps.map(|_| format!("{chrom}:{}", pos.0));
    let (support, detailed_scores) = if let Some((ev, ref_seq, ref_start)) = event_ctx {
        score_event_reads_detailed_cached_with_caps(
            ref_seq,
            ref_start,
            ev,
            score_reads,
            score_cfg,
            None,
            sv_caps,
            loc.as_deref(),
        )?
    } else {
        score_reads_against_haplotypes_detailed_with_caps(
            ref_hap,
            alt_hap,
            score_reads,
            score_cfg,
            sv_caps,
            loc.as_deref(),
        )?
    };
    if !support.passes_margin_gate {
        return None;
    }
    if let Some((ev, ref_seq, ref_start)) = event_ctx {
        if is_unspanned_ref_homopolymer_expansion(
            ev,
            ref_seq,
            ref_start,
            score_reads
                .iter()
                .zip(detailed_scores.iter())
                .filter_map(|(r, so)| {
                    (!r.is_placed_oea
                        && matches!(so, Some((sc, _)) if sc.class == ReadSupportClass::Alt))
                    .then_some(r.seq)
                }),
        ) {
            return None;
        }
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

    for ((read, meta), sc_opt) in score_reads
        .iter()
        .zip(metas.iter())
        .zip(detailed_scores.iter())
    {
        let Some((sc, _)) = sc_opt else {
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
    if event_ctx.is_some() && sp < 2 {
        return None;
    }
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

    let sv_len_exceeds_max = usize::try_from(sv_len).is_ok_and(|l| l > MAX_CONTIG_LEN);
    let (final_ref, final_alt, final_len, final_imprecise) =
        if imprecise || alt_allele.len() > MAX_CONTIG_LEN || sv_len_exceeds_max {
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
        if !final_imprecise && normal_vd == 0 && vd >= 3 && ptot <= eff_pval {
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
        rmsk_class: None,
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

#[derive(Clone, Copy)]
struct CompactOeaPileupObs {
    qname_hash: u64,
    aln_start: u32,
    aln_end: u32,
    lead_total: u16,
    trail_total: u16,
    is_rev: bool,
}

type OeaRetainRank = (u8, u8, u8, u32, u8);

struct StreamedOeaSampleWindow {
    retained_records: Vec<SamRecord>,
    pileup_obs: Vec<CompactOeaPileupObs>,
    scan_truncated: bool,
    window_reads_capped: bool,
}

#[cfg(test)]
fn stream_oea_window_sample(
    bam_spec: &str,
    chr: &str,
    win_start: Pos1,
    win_end: Pos1,
    pos_est: Pos1,
    ref_lo: u32,
    ref_hi: u32,
    unplaced_map: &BTreeMap<u64, Vec<UnplacedOeaRead>>,
    scan_cap: usize,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
) -> Result<StreamedOeaSampleWindow, VardictError> {
    let sink_cfg = SinkGuardConfig::default();
    stream_oea_window_sample_cached(
        bam_spec,
        false,
        chr,
        0,
        win_start,
        win_end,
        pos_est,
        ref_lo,
        ref_hi,
        unplaced_map,
        scan_cap,
        &sink_cfg,
        config,
        sv_caps,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn stream_oea_window_sample_cached(
    bam_spec: &str,
    is_bam2: bool,
    chr: &str,
    chr_len: u32,
    win_start: Pos1,
    win_end: Pos1,
    pos_est: Pos1,
    ref_lo: u32,
    ref_hi: u32,
    unplaced_map: &BTreeMap<u64, Vec<UnplacedOeaRead>>,
    scan_cap: usize,
    sink_cfg: &SinkGuardConfig,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
    cache_opt: Option<&mut Pass2WindowCache>,
) -> Result<StreamedOeaSampleWindow, VardictError> {
    let span_lo = pos_est.0.saturating_sub(16).max(win_start.0);
    let span_hi = pos_est.0.saturating_add(16).min(win_end.0);
    let span_near_lo = pos_est.0.saturating_sub(OEA_FALLBACK_RADIUS_BP);
    let span_near_hi = pos_est.0.saturating_add(OEA_FALLBACK_RADIUS_BP);
    let pileup_obs_cap = scan_cap.saturating_mul(2);

    let mut prio_buf: Vec<(usize, OeaRetainRank, SamRecord)> = Vec::new();
    let mut pileup_obs: Vec<CompactOeaPileupObs> = Vec::new();
    let mut arrival_seq = 0usize;
    let mut window_reads_capped = false;

    let scan_truncated = stream_window_records_cached(
        bam_spec,
        is_bam2,
        chr,
        chr_len,
        win_start,
        win_end,
        pos_est,
        OEA_FALLBACK_RADIUS_BP,
        true,
        scan_cap,
        sink_cfg,
        config,
        sv_caps,
        cache_opt,
        |rec, aln_start, qh| {
            arrival_seq = arrival_seq.saturating_add(1);
            let cur_seq = arrival_seq;
            let is_unmapped = (rec.flags & SAM_FLAG_UNMAPPED) != 0;
            let is_supp = (rec.flags & SAM_FLAG_SUPPLEMENTARY) != 0;
            let is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;

            if is_unmapped {
                // Placed OEA mate (`0x4`, `!0x8`): Tier 2 priority (`OEA 0x8 -> placed OEA 0x4 -> clipped -> spanning`).
                let anchor_mq = rec.mq.filter(|&m| m != u8::MAX).unwrap_or(0);
                let rank: OeaRetainRank = (
                    2u8,
                    0u8,
                    0u8,
                    u32::MAX.saturating_sub(aln_start.0.abs_diff(pos_est.0)),
                    anchor_mq,
                );
                let slot_res = slot_for_bounded_priority(&prio_buf, MAX_PASS2_WINDOW_READS, &rank);
                match slot_res {
                    None => {
                        window_reads_capped = true;
                    }
                    Some(None) => prio_buf.push((cur_seq, rank, rec)),
                    Some(Some(idx)) => {
                        if prio_buf
                            .get(idx)
                            .is_some_and(|(_, ev_rank, _)| ev_rank.0 >= 1)
                        {
                            window_reads_capped = true;
                        }
                        if let Some(dst) = prio_buf.get_mut(idx) {
                            *dst = (cur_seq, rank, rec);
                        }
                    }
                }
                return;
            }

            let Some(geom) = parse_cigar_ops_geom(&rec.cigar) else {
                return;
            };
            let aln_end_u32 = aln_start
                .0
                .saturating_add(geom.r_aln.saturating_sub(1))
                .min(i32::MAX as u32);
            let mq = sanitize_mapq(rec.mapping_quality);

            if !is_supp && aln_end_u32 >= ref_lo && aln_start.0 <= ref_hi {
                if pileup_obs.len() < pileup_obs_cap {
                    pileup_obs.push(CompactOeaPileupObs {
                        qname_hash: qh,
                        aln_start: aln_start.0,
                        aln_end: aln_end_u32,
                        lead_total: u16::try_from(geom.lead_total).unwrap_or(u16::MAX),
                        trail_total: u16::try_from(geom.trail_total).unwrap_or(u16::MAX),
                        is_rev,
                    });
                } else {
                    window_reads_capped = true;
                }
            }

            let is_oea_anchor =
                (rec.flags & SAM_FLAG_PAIRED) != 0 && (rec.flags & SAM_FLAG_MATE_UNMAPPED) != 0;
            let max_soft = geom.lead_soft.max(geom.trail_soft);
            let rank_opt: Option<OeaRetainRank> = if is_oea_anchor {
                // Tier 3 (highest): `OEA 0x8` anchor (preferring EOF-paired mates and inward clips).
                let inner_pos = if is_rev { aln_start.0 } else { aln_end_u32 };
                let has_eof_mate = !rec.name.is_empty() && unplaced_map.contains_key(&qh);
                Some((
                    3u8,
                    u8::from(has_eof_mate),
                    u8::from(max_soft >= MIN_SA_CLIP_BP),
                    u32::MAX.saturating_sub(inner_pos.abs_diff(pos_est.0)),
                    mq,
                ))
            } else if max_soft >= MIN_SA_CLIP_BP {
                let d_lead = if geom.lead_soft >= MIN_SA_CLIP_BP {
                    aln_start.0.abs_diff(pos_est.0)
                } else {
                    u32::MAX
                };
                let d_trail = if geom.trail_soft >= MIN_SA_CLIP_BP {
                    aln_end_u32.abs_diff(pos_est.0)
                } else {
                    u32::MAX
                };
                let clip_dist = d_lead.min(d_trail);
                if clip_dist <= OEA_ASM_REF_FLANK_BP {
                    // Tier 1: soft-clipped mapped read near `pos_est`.
                    Some((
                        1u8,
                        u8::from(mq >= MIN_CLIP_VOTE_MAPQ),
                        u8::from(!is_supp),
                        u32::MAX.saturating_sub(clip_dist),
                        mq,
                    ))
                } else {
                    None
                }
            } else if !is_supp && aln_end_u32 >= span_near_lo && aln_start.0 <= span_near_hi {
                // Tier 0: non-clipped primary spanning `[pos_est - 16, pos_est + 16]` / `pos_est ± 64`.
                let spans_pm16 = aln_start.0 <= span_lo && aln_end_u32 >= span_hi;
                let spans_pos = aln_start.0 <= pos_est.0 && pos_est.0 <= aln_end_u32;
                let mid = u32::try_from((u64::from(aln_start.0) + u64::from(aln_end_u32)) / 2)
                    .unwrap_or(aln_start.0);
                Some((
                    0u8,
                    u8::from(spans_pm16),
                    u8::from(spans_pos),
                    u32::MAX.saturating_sub(mid.abs_diff(pos_est.0)),
                    mq,
                ))
            } else {
                None
            };

            if let Some(rank) = rank_opt {
                let slot_res = slot_for_bounded_priority(&prio_buf, MAX_PASS2_WINDOW_READS, &rank);
                match slot_res {
                    None => {
                        if rank.0 >= 1 {
                            window_reads_capped = true;
                        }
                    }
                    Some(None) => prio_buf.push((cur_seq, rank, rec)),
                    Some(Some(idx)) => {
                        if rank.0 >= 1
                            && prio_buf
                                .get(idx)
                                .is_some_and(|(_, ev_rank, _)| ev_rank.0 >= 1)
                        {
                            window_reads_capped = true;
                        }
                        if let Some(dst) = prio_buf.get_mut(idx) {
                            *dst = (cur_seq, rank, rec);
                        }
                    }
                }
            }
        },
    )?;

    prio_buf.sort_unstable_by_key(|(seq, _, _)| *seq);
    let retained_records = prio_buf.into_iter().map(|(_, _, rec)| rec).collect();
    Ok(StreamedOeaSampleWindow {
        retained_records,
        pileup_obs,
        scan_truncated,
        window_reads_capped,
    })
}

fn summarize_oea_local_depth(
    pileup_obs: &[CompactOeaPileupObs],
    target_pos: Pos1,
) -> (u32, u32, u32) {
    let mut dp_cnt = 0u32;
    let mut rf = 0u32;
    let mut rr = 0u32;
    let mut seen_q: BTreeSet<u64> = BTreeSet::new();
    for obs in pileup_obs {
        if obs.aln_start <= target_pos.0
            && target_pos.0 <= obs.aln_end
            && seen_q.insert(obs.qname_hash)
        {
            dp_cnt = dp_cnt.saturating_add(1);
            let clipped_near = (u32::from(obs.lead_total) >= MIN_SA_CLIP_BP
                && obs.aln_start.abs_diff(target_pos.0) <= 4)
                || (u32::from(obs.trail_total) >= MIN_SA_CLIP_BP
                    && obs.aln_end.abs_diff(target_pos.0) <= 4);
            if !clipped_near {
                if obs.is_rev {
                    rr = rr.saturating_add(1);
                } else {
                    rf = rf.saturating_add(1);
                }
            }
        }
    }
    (dp_cnt, rf, rr)
}

#[inline]
fn is_near_existing_sv_pos(
    existing: Option<&Vec<ExistingLocalSv>>,
    emitted: &[Pass2RescuedIns],
    tid: u32,
    pos: Pos1,
) -> bool {
    if existing.is_some_and(|svs| {
        svs.iter().any(|sv| {
            sv.is_pass
                && sv.kind == LocalSvKind::InsDupLike
                && sv.pos.0.abs_diff(pos.0) <= OEA_LOCAL_SV_DEDUP_RADIUS_BP
        })
    }) {
        return true;
    }
    emitted
        .iter()
        .any(|ins| ins.tid == tid && ins.pos.0.abs_diff(pos.0) <= OEA_LOCAL_SV_DEDUP_RADIUS_BP)
}

#[inline]
fn count_active_acgt_bases(seq: &[u8], qual_ascii: &[u8], min_base_q: u8) -> usize {
    if qual_ascii.is_empty() {
        seq.iter()
            .filter(|&&b| base_2bit(b.to_ascii_uppercase()) < 4)
            .count()
    } else {
        seq.iter()
            .zip(qual_ascii.iter())
            .filter(|(&b, &qb)| {
                base_2bit(b.to_ascii_uppercase()) < 4 && qb.saturating_sub(33) >= min_base_q
            })
            .count()
    }
}

fn is_verified_novel_oea_seq(
    seq: &[u8],
    qual: &[u8],
    is_rev: bool,
    anchor_mq: u8,
    is_tumor: bool,
    ref_seq: &[u8],
    score_cfg: &SvScoreConfig,
    sv_caps: Option<&SvCapTelemetry>,
    locus: Option<&str>,
) -> bool {
    let active_bases = count_active_acgt_bases(seq, qual, score_cfg.min_base_q);
    if active_bases < 30 {
        return false;
    }
    let max_possible = i64::try_from(active_bases)
        .unwrap_or(0)
        .saturating_mul(i64::from(score_cfg.scoring.match_score));
    if max_possible <= 0 {
        return false;
    }
    let probe_sr = ScoreRead::new(seq, QualSlice::Phred33(qual), is_tumor, is_rev, 0)
        .with_placed_oea(true, Some(anchor_mq));
    let Some(scored) =
        score_single_read_with_caps(ref_seq, ref_seq, &probe_sr, score_cfg, sv_caps, locus)
    else {
        return false;
    };
    i64::from(scored.ref_score).saturating_mul(2) < max_possible
}

fn is_verified_novel_unplaced_mate(
    u: &UnplacedOeaRead,
    anchor_mq: u8,
    is_tumor: bool,
    ref_seq: &[u8],
    score_cfg: &SvScoreConfig,
    sv_caps: Option<&SvCapTelemetry>,
    locus: Option<&str>,
) -> bool {
    is_verified_novel_oea_seq(
        &u.seq,
        &u.qual,
        (u.flags & SAM_FLAG_REVERSE) != 0,
        anchor_mq,
        is_tumor,
        ref_seq,
        score_cfg,
        sv_caps,
        locus,
    )
}

#[inline]
fn has_reference_contig(
    chrom: &str,
    reference: &Reference,
    fasta_contigs: Option<&BTreeSet<String>>,
) -> bool {
    reference.loaded_regions.iter().any(|lr| lr.chr == chrom)
        || reference.reference_sequences.contains_key(chrom)
        || fasta_contigs.is_none_or(|s| s.contains(chrom))
}

fn scan_one_unplaced_eof(
    bam_spec: &str,
    is_bam2: bool,
    needed_hashes: &rustc_hash::FxHashSet<u64>,
    budget: &UnplacedScanBudget,
    config: &Config,
) -> Result<(Vec<UnplacedOeaRead>, bool, u64), VardictError> {
    query_unplaced_unmapped_bounded_for_side_with_telemetry(
        bam_spec,
        is_bam2,
        needed_hashes,
        budget,
        config,
    )
}

#[allow(clippy::too_many_arguments)]
fn rescue_eof_unplaced_oea_insertions(
    graph: &GlobalSvGraph,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    is_somatic: bool,
    contigs: &ContigTable,
    fasta_contigs: Option<&BTreeSet<String>>,
    normalized_bed: &BTreeMap<u32, Vec<(u32, u32)>>,
    unrestricted_bed: bool,
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    mut rescued: Vec<Pass2RescuedIns>,
    reference: &mut Reference,
    sink_cfg: &SinkGuardConfig,
    pool: Option<&rayon::ThreadPool>,
    effective_threads: usize,
    max_retained_bytes: usize,
    config: &Config,
    windows_sunk: &mut usize,
    windows_refined: &mut usize,
    sv_caps: Option<&SvCapTelemetry>,
) -> Result<Vec<Pass2RescuedIns>, VardictError> {
    if config.sv_mode != SvMode::Full || config.no_sv {
        return Ok(rescued);
    }
    let mut dropped_oea_loci_examples: BTreeSet<String> = BTreeSet::new();
    let (loci, dropped_oea_loci) = graph.collect_oea_ins_loci_with_caps(|tid, lo, hi| {
        if sv_caps.is_some() {
            if let Some((cname, _)) = contigs.get(&tid) {
                let loc = format!("{cname}:{}-{}", lo.0, hi.0);
                if dropped_oea_loci_examples.len() < crate::counters::MAX_SV_CAP_EXAMPLE_LOCI {
                    dropped_oea_loci_examples.insert(loc);
                } else if dropped_oea_loci_examples
                    .last()
                    .is_some_and(|max_cur| loc < *max_cur)
                {
                    dropped_oea_loci_examples.pop_last();
                    dropped_oea_loci_examples.insert(loc);
                }
            }
        }
    });
    if dropped_oea_loci > 0 {
        if let Some(tel) = sv_caps {
            tel.record_loci(
                SvCapCategory::Pass2ClustersCapped,
                dropped_oea_loci,
                dropped_oea_loci_examples.iter().map(String::as_str),
            );
        }
    }
    if loci.is_empty() {
        rescued.sort_by_key(|r| (r.tid, r.pos));
        return Ok(rescued);
    }

    let mut loci_by_tid: BTreeMap<u32, Vec<OeaInsLocus>> = BTreeMap::new();
    for locus in loci {
        if !contigs.contains_key(&locus.tid) {
            continue;
        }
        let iv_lo = Pos1(locus.window_start.0.min(locus.pos_est.0));
        let iv_hi = Pos1(locus.window_end.0.max(locus.pos_est.0));
        if !unrestricted_bed
            && !normalized_bed
                .get(&locus.tid)
                .is_some_and(|ivs| sorted_disjoint_overlaps(ivs, iv_lo, iv_hi))
        {
            continue;
        }
        loci_by_tid.entry(locus.tid).or_default().push(locus);
    }
    if loci_by_tid.is_empty() {
        rescued.sort_by_key(|r| (r.tid, r.pos));
        return Ok(rescued);
    }

    let needed_hashes = graph.unplaced_qname_hashes();
    let max_normal_tlen = graph.max_normal_tlen();
    let oea_flank_bp = dynamic_pass2_window_flank_bp(max_normal_tlen);
    let max_oea_span_bp = dynamic_max_oea_window_span_bp(oea_flank_bp);
    let budget = UnplacedScanBudget::for_max_read_len(graph.max_read_len());
    let need_normal_scan = !needed_hashes.is_empty() && is_somatic && !normal_bam_spec.is_empty();

    let (tumor_scan_res, normal_scan_res) = if needed_hashes.is_empty() {
        (Ok((Vec::new(), false, 0)), Ok((Vec::new(), false, 0)))
    } else if need_normal_scan {
        if let Some(tp) = pool {
            tp.join(
                || scan_one_unplaced_eof(tumor_bam_spec, false, needed_hashes, &budget, config),
                || scan_one_unplaced_eof(normal_bam_spec, true, needed_hashes, &budget, config),
            )
        } else {
            (
                scan_one_unplaced_eof(tumor_bam_spec, false, needed_hashes, &budget, config),
                scan_one_unplaced_eof(normal_bam_spec, true, needed_hashes, &budget, config),
            )
        }
    } else {
        (
            scan_one_unplaced_eof(tumor_bam_spec, false, needed_hashes, &budget, config),
            Ok((Vec::new(), false, 0)),
        )
    };

    let (tumor_unplaced, tumor_eof_truncated, tumor_oversized) = tumor_scan_res?;
    if let Some(tel) = sv_caps {
        if tumor_eof_truncated {
            tel.record(
                SvCapCategory::Pass2ScanTruncatedWindows,
                1,
                Some("tumor:unplaced_eof"),
            );
        }
        if tumor_oversized > 0 {
            tel.record(
                SvCapCategory::BamAuxTagOrOeaCapped,
                tumor_oversized,
                Some("tumor:unplaced_eof"),
            );
        }
    }
    let tumor_unplaced_map = if tumor_unplaced.is_empty() {
        BTreeMap::new()
    } else {
        index_unplaced_by_qname(tumor_unplaced)
    };

    let (normal_unplaced, normal_eof_truncated, normal_oversized) = normal_scan_res?;
    if let Some(tel) = sv_caps {
        if normal_eof_truncated {
            tel.record(
                SvCapCategory::Pass2ScanTruncatedWindows,
                1,
                Some("normal:unplaced_eof"),
            );
        }
        if normal_oversized > 0 {
            tel.record(
                SvCapCategory::BamAuxTagOrOeaCapped,
                normal_oversized,
                Some("normal:unplaced_eof"),
            );
        }
    }
    let normal_unplaced_map = if normal_unplaced.is_empty() {
        BTreeMap::new()
    } else {
        index_unplaced_by_qname(normal_unplaced)
    };

    let asm_cfg: SvAssemblerConfig = DEFAULT_SV_ASSEMBLER_CONFIG;
    let eff_min_mapq = config
        .map_qual
        .map_or(SHORT_READ_DEFAULT_MIN_MEAN_MAPQ, f64::from)
        .max(config.out_mapq)
        .clamp(0.0, 255.0);
    let score_cfg = SvScoreConfig {
        min_score_margin: PASS2_MIN_SCORE_MARGIN,
        min_alt_reads: 2,
        min_mean_mapq: eff_min_mapq,
        rescue_reverse_complement_oea: true,
        ..DEFAULT_SV_SCORE_CONFIG
    };
    let chunk_cap = (effective_threads.saturating_mul(2)).clamp(1, PASS2_MAX_PARALLEL_CHUNK_LEN);

    struct PreparedOeaLocus {
        locus: OeaInsLocus,
        win_start: Pos1,
        win_end: Pos1,
        ref_lo: u32,
        ref_hi: u32,
        ref_seq: Vec<u8>,
        ref_start: Pos1,
    }

    for (tid, mut tid_loci) in loci_by_tid {
        let Some((chrom, chr_len)) = contigs.get(&tid) else {
            continue;
        };
        if !has_reference_contig(chrom, reference, fasta_contigs) {
            if let Some(tel) = sv_caps {
                tel.record(
                    SvCapCategory::Pass2OffFastaPartnersSkipped,
                    u64::try_from(tid_loci.len()).unwrap_or(u64::MAX).max(1),
                    Some(chrom.as_str()),
                );
            }
            continue;
        }
        if reference.loaded_regions.iter().any(|lr| lr.chr != *chrom) {
            *reference = Reference::new();
        }
        let _pin_t = pin_cram_contig_for_spec(tumor_bam_spec, chrom, config);
        let _pin_n = (is_somatic && !normal_bam_spec.is_empty())
            .then(|| pin_cram_contig_for_spec(normal_bam_spec, chrom, config));

        tid_loci.sort_by_key(|l| (l.pos_est, l.window_start, l.window_end));
        let initial_mei_for_tid: Vec<Pass2RescuedIns> =
            rescued.iter().filter(|r| r.tid == tid).cloned().collect();

        // Partition `tid_loci` into spatially independent connected components separated by
        // `> 2 * OEA_ASM_REF_FLANK_BP + OEA_LOCAL_SV_DEDUP_RADIUS_BP` so parallel workers never
        // share `is_near_existing_sv_pos(&rescued)` state and match `-th 1` bit-for-bit.
        let mut components: Vec<Vec<OeaInsLocus>> = Vec::new();
        for locus in tid_loci {
            let attach = components
                .last()
                .and_then(|comp| comp.last())
                .is_some_and(|prev| {
                    locus.pos_est.0.saturating_sub(prev.pos_est.0) <= OEA_COMPONENT_GAP_BP
                });
            if attach {
                if let Some(last) = components.last_mut() {
                    last.push(locus);
                }
            } else {
                components.push(vec![locus]);
            }
        }

        let eval_component = |prepared: Vec<PreparedOeaLocus>,
                              cache: &mut Pass2WindowCache|
         -> Result<(Vec<Pass2RescuedIns>, usize), VardictError> {
            let mut comp_rescued: Vec<Pass2RescuedIns> = Vec::new();
            let mut comp_refined = 0usize;
            for item in prepared {
                let locus = item.locus;
                let win_start = item.win_start;
                let win_end = item.win_end;
                let ref_lo = item.ref_lo;
                let ref_hi = item.ref_hi;
                let ref_seq = item.ref_seq;
                let ref_start = item.ref_start;

                let tumor_scan = stream_oea_window_sample_cached(
                    tumor_bam_spec,
                    false,
                    chrom,
                    *chr_len,
                    win_start,
                    win_end,
                    locus.pos_est,
                    ref_lo,
                    ref_hi,
                    &tumor_unplaced_map,
                    MAX_PASS2_SCAN_READS,
                    sink_cfg,
                    config,
                    sv_caps,
                    Some(cache),
                )?;
                let normal_scan = if is_somatic && !normal_bam_spec.is_empty() {
                    stream_oea_window_sample_cached(
                        normal_bam_spec,
                        true,
                        chrom,
                        *chr_len,
                        win_start,
                        win_end,
                        locus.pos_est,
                        ref_lo,
                        ref_hi,
                        &normal_unplaced_map,
                        MAX_PASS2_SCAN_READS,
                        sink_cfg,
                        config,
                        sv_caps,
                        Some(cache),
                    )?
                } else {
                    StreamedOeaSampleWindow {
                        retained_records: Vec::new(),
                        pileup_obs: Vec::new(),
                        scan_truncated: false,
                        window_reads_capped: false,
                    }
                };
                if tumor_scan.scan_truncated
                    || normal_scan.scan_truncated
                    || tumor_scan.window_reads_capped
                    || normal_scan.window_reads_capped
                {
                    if let Some(tel) = sv_caps {
                        let loc = format!("{chrom}:{}-{}", win_start.0, win_end.0);
                        if tumor_scan.scan_truncated || normal_scan.scan_truncated {
                            tel.record(SvCapCategory::Pass2ScanTruncatedWindows, 1, Some(&loc));
                        }
                        if tumor_scan.window_reads_capped || normal_scan.window_reads_capped {
                            tel.record(SvCapCategory::Pass2WindowReadsCappedWindows, 1, Some(&loc));
                        }
                    }
                }
                let tumor_records = tumor_scan.retained_records;
                let normal_records = normal_scan.retained_records;
                comp_refined = comp_refined.saturating_add(1);

                let mut tumor_anchor_info_by_qh: BTreeMap<u64, (u8, bool)> = BTreeMap::new();
                let mut paired_tumor_unplaced: Vec<(&UnplacedOeaRead, u8, bool)> = Vec::new();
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
                    let anchor_is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
                    tumor_anchor_info_by_qh
                        .entry(qh)
                        .and_modify(|entry| {
                            if anchor_mq >= entry.0 {
                                *entry = (anchor_mq, anchor_is_rev);
                            }
                        })
                        .or_insert((anchor_mq, anchor_is_rev));
                    let anchor_mate_bits = rec.flags & 0x00C0;
                    if let Some(mates) = tumor_unplaced_map.get(&qh) {
                        for u in mates {
                            let u_bits = u.flags & 0x00C0;
                            if anchor_mate_bits != 0 && u_bits != 0 && u_bits == anchor_mate_bits {
                                continue;
                            }
                            if seen_t_unplaced.insert((u.qname_hash, u_bits)) {
                                paired_tumor_unplaced.push((u, anchor_mq, anchor_is_rev));
                            }
                        }
                    }
                }
                let placed_tumor_oea_cnt = tumor_records
                    .iter()
                    .filter(|rec| (rec.flags & SAM_FLAG_UNMAPPED) != 0)
                    .count();
                if paired_tumor_unplaced
                    .len()
                    .saturating_add(placed_tumor_oea_cnt)
                    < 2
                {
                    continue;
                }

                let mut normal_anchor_info_by_qh: BTreeMap<u64, (u8, bool)> = BTreeMap::new();
                let mut paired_normal_unplaced: Vec<(&UnplacedOeaRead, u8, bool)> = Vec::new();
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
                    let anchor_is_rev = (rec.flags & SAM_FLAG_REVERSE) != 0;
                    normal_anchor_info_by_qh
                        .entry(qh)
                        .and_modify(|entry| {
                            if anchor_mq >= entry.0 {
                                *entry = (anchor_mq, anchor_is_rev);
                            }
                        })
                        .or_insert((anchor_mq, anchor_is_rev));
                    let anchor_mate_bits = rec.flags & 0x00C0;
                    if let Some(mates) = normal_unplaced_map.get(&qh) {
                        for u in mates {
                            let u_bits = u.flags & 0x00C0;
                            if anchor_mate_bits != 0 && u_bits != 0 && u_bits == anchor_mate_bits {
                                continue;
                            }
                            if seen_n_unplaced.insert((u.qname_hash, u_bits)) {
                                paired_normal_unplaced.push((u, anchor_mq, anchor_is_rev));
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
                let mut metas: Vec<RescuedCandidateMeta<'_>> =
                    Vec::with_capacity(asm_reads.capacity());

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
                        let eff_anchor_mq = rec.mq.filter(|&m| m != u8::MAX).or_else(|| {
                            (!rec.name.is_empty())
                                .then(|| {
                                    tumor_anchor_info_by_qh
                                        .get(&qname_hash(&rec.name))
                                        .map(|&(m, _)| m)
                                })
                                .flatten()
                        });
                        sr = sr.with_placed_oea(true, eff_anchor_mq);
                    } else if let Some(s) = rec.alignment_start {
                        let e = rec.alignment_end.unwrap_or(s);
                        sr = sr.with_span(s, e);
                    }
                    score_reads.push(sr);
                    metas.push(RescuedCandidateMeta {
                        qual_ascii: &rec.quality_scores,
                        is_unplaced_oea: is_oea,
                    });
                }
                for &(u, anchor_mq, _) in &paired_tumor_unplaced {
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
                        let eff_anchor_mq = rec.mq.filter(|&m| m != u8::MAX).or_else(|| {
                            (!rec.name.is_empty())
                                .then(|| {
                                    normal_anchor_info_by_qh
                                        .get(&qname_hash(&rec.name))
                                        .map(|&(m, _)| m)
                                })
                                .flatten()
                        });
                        sr = sr.with_placed_oea(true, eff_anchor_mq);
                    } else if let Some(s) = rec.alignment_start {
                        let e = rec.alignment_end.unwrap_or(s);
                        sr = sr.with_span(s, e);
                    }
                    score_reads.push(sr);
                    metas.push(RescuedCandidateMeta {
                        qual_ascii: &rec.quality_scores,
                        is_unplaced_oea: is_oea,
                    });
                }
                for &(u, anchor_mq, _) in &paired_normal_unplaced {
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

                let (mut contigs_out, mut asm_caps) =
                    assemble_local_contigs_with_caps(&ref_seq, ref_start, &asm_reads, &asm_cfg)?;
                if contigs_out.is_empty() {
                    let (k_contigs, k_caps) = assemble_local_contigs_at_k_with_caps(
                        &ref_seq,
                        ref_start,
                        &asm_reads,
                        FALLBACK_SHORT_CLIP_K,
                        &asm_cfg,
                    )?;
                    contigs_out = k_contigs;
                    asm_caps.merge(k_caps);
                }
                if asm_caps.any() {
                    if let Some(tel) = sv_caps {
                        let loc = format!("{chrom}:{}-{}", win_start.0, win_end.0);
                        if asm_caps.graph_kmers_capped {
                            tel.record(SvCapCategory::AsmGraphKmersCappedWindows, 1, Some(&loc));
                        }
                        if asm_caps.search_truncated {
                            tel.record(SvCapCategory::AsmSearchTruncatedWindows, 1, Some(&loc));
                        }
                        if asm_caps.candidate_paths_capped {
                            tel.record(
                                SvCapCategory::AsmCandidatePathsCappedWindows,
                                1,
                                Some(&loc),
                            );
                        }
                    }
                }

                let mut best_rescued: Option<(u32, i32, Pass2RescuedIns)> = None;
                let oea_loc = sv_caps.map(|_| format!("{chrom}:{}-{}", win_start.0, win_end.0));
                for contig in &contigs_out {
                    let Some(ev) = align_assembled_contig_to_insertion(
                        &ref_seq,
                        ref_start,
                        contig,
                        sv_caps,
                        oea_loc.as_deref(),
                    ) else {
                        continue;
                    };
                    if !unrestricted_bed
                        && !normalized_bed
                            .get(&tid)
                            .is_some_and(|ivs| sorted_disjoint_contains(ivs, ev.pos))
                    {
                        continue;
                    }
                    if is_near_existing_sv_pos(
                        existing_local_sv_positions.get(&tid),
                        &initial_mei_for_tid,
                        tid,
                        ev.pos,
                    ) || is_near_existing_sv_pos(None, &comp_rescued, tid, ev.pos)
                    {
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
                    let (t_dp, t_rf, t_rr) =
                        summarize_oea_local_depth(&tumor_scan.pileup_obs, ev.pos);
                    let (n_dp, n_rf, n_rr) =
                        summarize_oea_local_depth(&normal_scan.pileup_obs, ev.pos);
                    let Some(cand_ins) = build_rescued_ins_inner(
                        tid,
                        chrom,
                        ev.pos,
                        ev.ref_allele.clone(),
                        ev.alt_allele.clone(),
                        ev.sv_len,
                        false,
                        &ref_hap,
                        &alt_hap,
                        Some((&ev, &ref_seq, ref_start)),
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
                        sv_caps,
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
                    comp_rescued.push(winner);
                    continue;
                }

                // Fallback for unbridged large novel insertions (`> MAX_CONTIG_LEN` = `4,096 bp`).
                if locus.is_bilateral
                    && locus.max_mapq >= 20
                    && (unrestricted_bed
                        || normalized_bed
                            .get(&tid)
                            .is_some_and(|ivs| sorted_disjoint_contains(ivs, locus.pos_est)))
                    && !is_near_existing_sv_pos(
                        existing_local_sv_positions.get(&tid),
                        &initial_mei_for_tid,
                        tid,
                        locus.pos_est,
                    )
                    && !is_near_existing_sv_pos(None, &comp_rescued, tid, locus.pos_est)
                {
                    let mut novel_unplaced_mates = 0u32;
                    let mut u_q_sum = 0.0f64;
                    let mut u_mq_sum = 0u64;
                    let mut u_fwd = 0u32;
                    let mut u_rev = 0u32;

                    let mut seen_t_novel: BTreeSet<(u64, u16)> = BTreeSet::new();
                    for &(u, anchor_mq, anchor_is_rev) in &paired_tumor_unplaced {
                        if anchor_mq < 20
                            || !seen_t_novel.insert((u.qname_hash, u.flags & 0x00C0))
                            || !is_verified_novel_unplaced_mate(
                                u,
                                anchor_mq,
                                true,
                                &ref_seq,
                                &score_cfg,
                                sv_caps,
                                oea_loc.as_deref(),
                            )
                        {
                            continue;
                        }
                        novel_unplaced_mates = novel_unplaced_mates.saturating_add(1);
                        u_q_sum += mean_read_phred(&u.qual);
                        u_mq_sum = u_mq_sum.saturating_add(u64::from(anchor_mq));
                        if anchor_is_rev {
                            u_rev = u_rev.saturating_add(1);
                        } else {
                            u_fwd = u_fwd.saturating_add(1);
                        }
                    }
                    for rec in &tumor_records {
                        if (rec.flags & SAM_FLAG_UNMAPPED) == 0 || rec.name.is_empty() {
                            continue;
                        }
                        let qh = qname_hash(&rec.name);
                        if !seen_t_novel.insert((qh, rec.flags & 0x00C0)) {
                            continue;
                        }
                        let anchor_info = tumor_anchor_info_by_qh.get(&qh).copied();
                        let anchor_mq = rec
                            .mq
                            .filter(|&m| m != u8::MAX)
                            .or_else(|| anchor_info.map(|(m, _)| m))
                            .unwrap_or(0);
                        let anchor_is_rev =
                            anchor_info.map_or((rec.flags & 0x0020) != 0, |(_, r)| r);
                        if anchor_mq < 20
                            || !is_verified_novel_oea_seq(
                                &rec.sequence,
                                &rec.quality_scores,
                                (rec.flags & SAM_FLAG_REVERSE) != 0,
                                anchor_mq,
                                true,
                                &ref_seq,
                                &score_cfg,
                                sv_caps,
                                oea_loc.as_deref(),
                            )
                        {
                            continue;
                        }
                        novel_unplaced_mates = novel_unplaced_mates.saturating_add(1);
                        u_q_sum += mean_read_phred(&rec.quality_scores);
                        u_mq_sum = u_mq_sum.saturating_add(u64::from(anchor_mq));
                        if anchor_is_rev {
                            u_rev = u_rev.saturating_add(1);
                        } else {
                            u_fwd = u_fwd.saturating_add(1);
                        }
                    }

                    if novel_unplaced_mates >= MIN_IMPRECISE_DP_SUPPORT && u_fwd >= 2 && u_rev >= 2
                    {
                        let mut normal_novel_mates = 0u32;
                        let mut n_fwd = 0u32;
                        let mut n_rev = 0u32;
                        let mut n_q_sum = 0.0f64;
                        let mut n_mq_sum = 0u64;
                        let mut seen_n_novel: BTreeSet<(u64, u16)> = BTreeSet::new();
                        for &(u, anchor_mq, anchor_is_rev) in &paired_normal_unplaced {
                            if !seen_n_novel.insert((u.qname_hash, u.flags & 0x00C0))
                                || !is_verified_novel_unplaced_mate(
                                    u,
                                    anchor_mq,
                                    false,
                                    &ref_seq,
                                    &score_cfg,
                                    sv_caps,
                                    oea_loc.as_deref(),
                                )
                            {
                                continue;
                            }
                            normal_novel_mates = normal_novel_mates.saturating_add(1);
                            n_q_sum += mean_read_phred(&u.qual);
                            n_mq_sum = n_mq_sum.saturating_add(u64::from(anchor_mq));
                            if anchor_is_rev {
                                n_rev = n_rev.saturating_add(1);
                            } else {
                                n_fwd = n_fwd.saturating_add(1);
                            }
                        }
                        for rec in &normal_records {
                            if (rec.flags & SAM_FLAG_UNMAPPED) == 0 || rec.name.is_empty() {
                                continue;
                            }
                            let qh = qname_hash(&rec.name);
                            if !seen_n_novel.insert((qh, rec.flags & 0x00C0)) {
                                continue;
                            }
                            let anchor_info = normal_anchor_info_by_qh.get(&qh).copied();
                            let Some(anchor_mq) = rec
                                .mq
                                .filter(|&m| m != u8::MAX)
                                .or_else(|| anchor_info.map(|(m, _)| m))
                            else {
                                continue;
                            };
                            let anchor_is_rev =
                                anchor_info.map_or((rec.flags & 0x0020) != 0, |(_, r)| r);
                            if !is_verified_novel_oea_seq(
                                &rec.sequence,
                                &rec.quality_scores,
                                (rec.flags & SAM_FLAG_REVERSE) != 0,
                                anchor_mq,
                                false,
                                &ref_seq,
                                &score_cfg,
                                sv_caps,
                                oea_loc.as_deref(),
                            ) {
                                continue;
                            }
                            normal_novel_mates = normal_novel_mates.saturating_add(1);
                            n_q_sum += mean_read_phred(&rec.quality_scores);
                            n_mq_sum = n_mq_sum.saturating_add(u64::from(anchor_mq));
                            if anchor_is_rev {
                                n_rev = n_rev.saturating_add(1);
                            } else {
                                n_fwd = n_fwd.saturating_add(1);
                            }
                        }

                        let (t_dp_raw, t_rf, t_rr) =
                            summarize_oea_local_depth(&tumor_scan.pileup_obs, locus.pos_est);
                        let (n_dp_raw, n_rf, n_rr) =
                            summarize_oea_local_depth(&normal_scan.pileup_obs, locus.pos_est);
                        let vd = novel_unplaced_mates;
                        let dp = t_dp_raw.max(t_rf.saturating_add(t_rr).saturating_add(vd));
                        let mean_qual = u_q_sum / f64::from(vd);
                        let ref_depth = t_rf.saturating_add(t_rr);
                        let af = if dp == 0 {
                            0.0
                        } else {
                            (f64::from(vd) / f64::from(dp)).clamp(0.0, 1.0)
                        };
                        if reject_unbridged_oea_candidate(ref_depth, mean_qual, af, vd, is_somatic)
                        {
                            continue;
                        }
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
                            af,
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
                        let filter =
                            compute_atomic_vcf_filter(fm, None, &status, is_somatic, config);
                        let qual =
                            compute_vcf_qual(vd, mean_qual, config.compat.exact_binary_half_even);
                        let anchor = ref_base_in_slice(&ref_seq, ref_start, locus.pos_est);

                        comp_rescued.push(Pass2RescuedIns {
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
                            rmsk_class: None,
                        });
                    }
                }
            }
            Ok((comp_rescued, comp_refined))
        };

        let mut comp_iter = components.into_iter();
        loop {
            let mut prepared_chunk: Vec<Vec<PreparedOeaLocus>> = Vec::new();
            for _ in 0..chunk_cap {
                let Some(comp) = comp_iter.next() else {
                    break;
                };
                let mut prepared_comp: Vec<PreparedOeaLocus> = Vec::with_capacity(comp.len());
                for locus in comp {
                    let raw_lo = locus
                        .window_start
                        .0
                        .min(locus.pos_est.0)
                        .saturating_sub(oea_flank_bp)
                        .max(1);
                    let unclamped_hi = locus
                        .window_end
                        .0
                        .max(locus.pos_est.0)
                        .saturating_add(oea_flank_bp);
                    let mut win_lo = raw_lo;
                    let mut win_hi = if *chr_len > 0 {
                        unclamped_hi.min(*chr_len).max(win_lo)
                    } else {
                        unclamped_hi.max(win_lo)
                    };
                    if win_hi.saturating_sub(win_lo) > max_oea_span_bp {
                        if let Some(tel) = sv_caps {
                            let loc = format!("{chrom}:{win_lo}-{win_hi}");
                            tel.record(SvCapCategory::Pass2WindowReadsCappedWindows, 1, Some(&loc));
                        }
                        let half = max_oea_span_bp / 2;
                        win_lo = locus.pos_est.0.saturating_sub(half).max(1);
                        win_hi = win_lo.saturating_add(max_oea_span_bp);
                        if *chr_len > 0 {
                            win_hi = win_hi.min(*chr_len).max(win_lo);
                        }
                    }
                    let win_start = Pos1(win_lo);
                    let win_end = Pos1(win_hi);

                    if window_trips_index_sink(
                        tumor_bam_spec,
                        chrom,
                        win_start,
                        win_end,
                        sink_cfg,
                        config,
                    ) || (is_somatic
                        && !normal_bam_spec.is_empty()
                        && window_trips_index_sink(
                            normal_bam_spec,
                            chrom,
                            win_start,
                            win_end,
                            sink_cfg,
                            config,
                        ))
                    {
                        *windows_sunk = windows_sunk.saturating_add(1);
                        if let Some(tel) = sv_caps {
                            let loc = format!("{chrom}:{}-{}", win_start.0, win_end.0);
                            tel.record(SvCapCategory::SinkGuardPass2Windows, 1, Some(&loc));
                        }
                        continue;
                    }

                    let ref_lo = locus.pos_est.0.saturating_sub(OEA_ASM_REF_FLANK_BP).max(1);
                    let ref_hi = locus.pos_est.0.saturating_add(OEA_ASM_REF_FLANK_BP);
                    let Some((ref_seq, ref_start)) = load_pinned_reference_window(
                        reference, chrom, *chr_len, ref_lo, ref_hi, config,
                    )?
                    else {
                        continue;
                    };
                    prepared_comp.push(PreparedOeaLocus {
                        locus,
                        win_start,
                        win_end,
                        ref_lo,
                        ref_hi,
                        ref_seq,
                        ref_start,
                    });
                }
                if !prepared_comp.is_empty() {
                    prepared_chunk.push(prepared_comp);
                }
            }
            if prepared_chunk.is_empty() {
                break;
            }
            let results: Vec<Result<(Vec<Pass2RescuedIns>, usize), VardictError>> =
                if let (Some(tp), true) = (pool, prepared_chunk.len() > 1) {
                    tp.install(|| {
                        prepared_chunk
                            .into_par_iter()
                            .map_init(
                                || Pass2WindowCache::new(effective_threads, max_retained_bytes),
                                |cache, comp| eval_component(comp, cache),
                            )
                            .collect()
                    })
                } else {
                    let mut cache = Pass2WindowCache::new(effective_threads, max_retained_bytes);
                    prepared_chunk
                        .into_iter()
                        .map(|comp| eval_component(comp, &mut cache))
                        .collect()
                };
            for res in results {
                let (comp_rescued, comp_refined) = res?;
                *windows_refined = windows_refined.saturating_add(comp_refined);
                rescued.extend(comp_rescued);
            }
        }
    }

    rescued.sort_by_key(|r| (r.tid, r.pos));
    Ok(rescued)
}

#[inline]
fn is_suppressed_by_local_sv(
    ev: &PendingBndEvent,
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    is_somatic: bool,
) -> bool {
    if ev.bp1.tid != ev.bp2.tid {
        return false;
    }
    if !matches!(
        ev.bp1.orient,
        BndOrientation::PlusMinus | BndOrientation::MinusPlus
    ) {
        return false;
    }
    let span = ev.bp2.pos.0.saturating_sub(ev.bp1.pos.0);
    if span > MAX_LOCAL_COLLINEAR_BND_DEDUP_SPAN_BP {
        return false;
    }
    let Some(locals) = existing_local_sv_positions.get(&ev.bp1.tid) else {
        return false;
    };
    locals.iter().any(|local| {
        if !(local.is_pass || ev.filter != "PASS") {
            return false;
        }
        if is_somatic && !local.is_somatic_status && ev.status != "Germline" {
            return false;
        }
        let span_tol = OEA_LOCAL_SV_DEDUP_RADIUS_BP.max(span / 5);
        match (ev.bp1.orient, local.kind) {
            (BndOrientation::PlusMinus, LocalSvKind::DelLike) => {
                local.pos.0.abs_diff(ev.bp1.pos.0) <= span_tol
                    && local.end_pos.0.abs_diff(ev.bp2.pos.0) <= span_tol
                    && local.sv_len_abs.abs_diff(span) <= span_tol
            }
            (BndOrientation::MinusPlus, LocalSvKind::InsDupLike) => {
                let lo = ev.bp1.pos.0.saturating_sub(OEA_LOCAL_SV_DEDUP_RADIUS_BP);
                let hi = ev.bp2.pos.0.saturating_add(OEA_LOCAL_SV_DEDUP_RADIUS_BP);
                local.pos.0 >= lo
                    && local.pos.0 <= hi
                    && local.sv_len_abs.abs_diff(span) <= span_tol
            }
            _ => false,
        }
    })
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Pass2BatchStats {
    wave_b_flushes: usize,
    peak_retained_bytes: usize,
}

struct WaveBFlushCtx<'a> {
    candidates: &'a [BndClusterCandidate],
    tumor_bam_spec: &'a str,
    normal_bam_spec: &'a str,
    is_somatic: bool,
    contigs: &'a ContigTable,
    fasta_contigs: Option<&'a BTreeSet<String>>,
    normalized_bed: &'a BTreeMap<u32, Vec<(u32, u32)>>,
    unrestricted_bed: bool,
    existing_local_sv_positions: &'a BTreeMap<u32, Vec<ExistingLocalSv>>,
    cluster_radius: u32,
    max_normal_tlen: u32,
    max_window_bytes: usize,
    sink_cfg: &'a SinkGuardConfig,
    config: &'a Config,
}

type DedupedBndEventsMap = BTreeMap<(u32, Pos1, u32, Pos1, u8), (usize, PendingBndEvent)>;

#[derive(Clone, Copy)]
struct TargetBndProj {
    ev_idx: usize,
    target_is_bp1: bool,
    target_pos: Pos1,
    clip_is_right: bool,
    donor_tid: u32,
    donor_pos: Pos1,
    donor_clip_is_right: bool,
    vd: u32,
    imprecise: bool,
}

fn suppress_dp_zero_multichr_shadow_bnds(events: &mut Vec<PendingBndEvent>) {
    let mut dp_anchors: BTreeMap<u32, Vec<(u32, bool, u32)>> = BTreeMap::new();
    for ev in events.iter() {
        if ev.bp1.tid == ev.bp2.tid || ev.bp1.sp == 0 {
            continue;
        }
        dp_anchors.entry(ev.bp1.tid).or_default().push((
            ev.bp1.pos.0,
            ev.bp1.orient.bp1_clip_is_right(),
            ev.bp2.tid,
        ));
        dp_anchors.entry(ev.bp2.tid).or_default().push((
            ev.bp2.pos.0,
            ev.bp2.orient.bp1_clip_is_right(),
            ev.bp1.tid,
        ));
    }
    if dp_anchors.is_empty() {
        return;
    }

    events.retain(|ev| {
        if ev.bp1.tid == ev.bp2.tid || ev.bp1.sp > 0 {
            return true;
        }
        let side1_shadowed = dp_anchors.get(&ev.bp1.tid).is_some_and(|list| {
            let c1 = ev.bp1.orient.bp1_clip_is_right();
            list.iter().any(|&(p, cr, partner_tid)| {
                cr == c1
                    && partner_tid != ev.bp2.tid
                    && ev.bp1.pos.0.abs_diff(p) <= DP_SHADOW_ANCHOR_RADIUS_BP
            })
        });
        let side2_shadowed = dp_anchors.get(&ev.bp2.tid).is_some_and(|list| {
            let c2 = ev.bp2.orient.bp1_clip_is_right();
            list.iter().any(|&(p, cr, partner_tid)| {
                cr == c2
                    && partner_tid != ev.bp1.tid
                    && ev.bp2.pos.0.abs_diff(p) <= DP_SHADOW_ANCHOR_RADIUS_BP
            })
        });
        !(side1_shadowed || side2_shadowed)
    });
}

/// Suppresses subordinate `min_MQ < 10` somatic asymmetric shadow BNDs when their high-MAPQ
/// (`>= 10`) anchor (`±25 bp`) already carries either:
/// 1. `>= 1` `Germline` inter-chromosomal BND (e.g. germline polymorphic retrotransposon/repeat
///    at the same TSD whose alternative `MQ = 0` paralogous copy lacked normal reads), or
/// 2. `>= 1` higher-MAPQ (`other_partner_mq >= 1.5 && other_partner_mq > partner_mq + 0.5`)
///    discordant-pair-supported (`other.tumor_dp_mols > 0`) somatic BND on the same anchor clip
///    side (preserving opposite-clip reciprocal balanced inversion breakends).
fn suppress_subordinate_low_mq_shadow_bnds(events: &mut Vec<PendingBndEvent>, is_somatic: bool) {
    if !is_somatic || events.len() < 2 {
        return;
    }

    #[derive(Clone, Copy)]
    struct DominantSomaticAnchor {
        pos: u32,
        clip_is_right: bool,
        partner_mq: f64,
        is_pass: bool,
        ev_idx: usize,
    }

    let mut germline_inter_anchors: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    let mut dominant_somatic_anchors: BTreeMap<u32, Vec<DominantSomaticAnchor>> = BTreeMap::new();

    for (idx, ev) in events.iter().enumerate() {
        if ev.status == "Germline" && ev.bp1.tid != ev.bp2.tid {
            germline_inter_anchors
                .entry(ev.bp1.tid)
                .or_default()
                .push(ev.bp1.pos.0);
            germline_inter_anchors
                .entry(ev.bp2.tid)
                .or_default()
                .push(ev.bp2.pos.0);
            continue;
        }
        if matches!(ev.status.as_str(), "StrongSomatic" | "LikelySomatic") && ev.tumor_dp_mols > 0 {
            let is_pass = ev.filter == "PASS";
            if ev.bp1.mean_mapq >= LOW_PARTNER_MAPQ_THRESHOLD
                && ev.bp2.mean_mapq >= MIN_DOMINANT_SOMATIC_PARTNER_MAPQ
            {
                dominant_somatic_anchors
                    .entry(ev.bp1.tid)
                    .or_default()
                    .push(DominantSomaticAnchor {
                        pos: ev.bp1.pos.0,
                        clip_is_right: ev.bp1.orient.bp1_clip_is_right(),
                        partner_mq: ev.bp2.mean_mapq,
                        is_pass,
                        ev_idx: idx,
                    });
            }
            if ev.bp2.mean_mapq >= LOW_PARTNER_MAPQ_THRESHOLD
                && ev.bp1.mean_mapq >= MIN_DOMINANT_SOMATIC_PARTNER_MAPQ
            {
                dominant_somatic_anchors
                    .entry(ev.bp2.tid)
                    .or_default()
                    .push(DominantSomaticAnchor {
                        pos: ev.bp2.pos.0,
                        clip_is_right: ev.bp2.orient.bp1_clip_is_right(),
                        partner_mq: ev.bp1.mean_mapq,
                        is_pass,
                        ev_idx: idx,
                    });
            }
        }
    }

    if germline_inter_anchors.is_empty() && dominant_somatic_anchors.is_empty() {
        return;
    }

    let mut cur_idx = 0usize;
    events.retain(|ev| {
        let ev_idx = cur_idx;
        cur_idx = cur_idx.saturating_add(1);
        if !matches!(ev.status.as_str(), "StrongSomatic" | "LikelySomatic") {
            return true;
        }
        let min_mq = ev.bp1.mean_mapq.min(ev.bp2.mean_mapq);
        let max_mq = ev.bp1.mean_mapq.max(ev.bp2.mean_mapq);
        if min_mq >= LOW_PARTNER_MAPQ_THRESHOLD || max_mq < LOW_PARTNER_MAPQ_THRESHOLD {
            return true;
        }
        let (anchor_tid, anchor_pos, anchor_clip_right, partner_mq) =
            if ev.bp1.mean_mapq >= ev.bp2.mean_mapq {
                (
                    ev.bp1.tid,
                    ev.bp1.pos.0,
                    ev.bp1.orient.bp1_clip_is_right(),
                    ev.bp2.mean_mapq,
                )
            } else {
                (
                    ev.bp2.tid,
                    ev.bp2.pos.0,
                    ev.bp2.orient.bp1_clip_is_right(),
                    ev.bp1.mean_mapq,
                )
            };

        let shadowed_by_germline =
            germline_inter_anchors
                .get(&anchor_tid)
                .is_some_and(|positions| {
                    positions
                        .iter()
                        .any(|&gp| gp.abs_diff(anchor_pos) <= SUBORDINATE_SHADOW_ANCHOR_RADIUS_BP)
                });
        if shadowed_by_germline {
            return false;
        }

        let self_is_pass = ev.filter == "PASS";
        let shadowed_by_dominant_somatic =
            dominant_somatic_anchors
                .get(&anchor_tid)
                .is_some_and(|doms| {
                    doms.iter().any(|dom| {
                        dom.ev_idx != ev_idx
                            && dom.clip_is_right == anchor_clip_right
                            && (dom.is_pass || !self_is_pass)
                            && dom.pos.abs_diff(anchor_pos) <= SUBORDINATE_SHADOW_ANCHOR_RADIUS_BP
                            && dom.partner_mq > partner_mq + 0.5
                    })
                });
        !shadowed_by_dominant_somatic
    });
}

/// Requires `>= 3` discordant-pair-supported Tumor fragments (`tumor_dp_mols >= 3`) whenever
/// `min(mq1, mq2) < 10.0` on paired-end libraries (`has_paired_reads`), preserving single-end
/// long-read / Ultima `SA:Z:` breakends (`!has_paired_reads`) untouched.
fn suppress_pe_low_mq_low_dp_bnds(events: &mut Vec<PendingBndEvent>, has_paired_reads: bool) {
    if !has_paired_reads {
        return;
    }
    events.retain(|ev| {
        let min_mq = ev.bp1.mean_mapq.min(ev.bp2.mean_mapq);
        min_mq >= LOW_PARTNER_MAPQ_THRESHOLD || ev.tumor_dp_mols >= MIN_PE_LOW_MQ_TUMOR_DP_MOLS
    });
}

/// Returns `true` when an unbridged `4,097` OEA insertion candidate should be rejected as a
/// ref-covered low-quality phasing-collapse artifact or single-sample low-AF/low-VD FP.
#[inline]
fn reject_unbridged_oea_candidate(
    ref_depth: u32,
    mean_qual: f64,
    af: f64,
    vd: u32,
    is_somatic: bool,
) -> bool {
    let phasing_collapse_fp = ref_depth >= MIN_UNBRIDGED_OEA_REF_DEPTH
        && (!mean_qual.is_finite() || mean_qual < MIN_UNBRIDGED_OEA_REF_COVERED_MEAN_QUAL);
    let single_low_af_fp = !is_somatic
        && ref_depth >= MIN_UNBRIDGED_OEA_REF_DEPTH
        && af < MIN_SINGLE_UNBRIDGED_OEA_AF
        && vd < MIN_SINGLE_UNBRIDGED_OEA_LOW_AF_VD;
    phasing_collapse_fp || single_low_af_fp
}

/// Aligner-safe single-sample paired-end `PASS` `BND` precision filter (strictly after
/// `collapse_templated_mei_shadow_bnds`, preserving somatic calls, single-end/long-read
/// libraries, non-`PASS` records, BWA-MEM `C03-D1`, Onso `C11-D1`, and Bowtie2 `MQ <= 42`).
fn suppress_single_sample_pe_low_conf_bnds(
    events: &mut Vec<PendingBndEvent>,
    is_somatic: bool,
    has_paired_reads: bool,
) {
    if is_somatic || !has_paired_reads {
        return;
    }
    events.retain(|ev| {
        if ev.filter != "PASS" {
            return true;
        }
        if !ev.bp1.mean_mapq.is_finite() || !ev.bp2.mean_mapq.is_finite() {
            return false;
        }
        let min_mq = ev.bp1.mean_mapq.min(ev.bp2.mean_mapq);
        let sr = ev.bp1.sr.max(ev.bp2.sr);
        let sp = ev.bp1.sp.max(ev.bp2.sp);
        let low_sr_low_mq = sr <= MIN_SINGLE_PE_LOW_SR_MAX_SR && min_mq < MIN_SINGLE_PE_LOW_SR_MAPQ;
        let very_low_sr_low_mq = sr <= 1 && min_mq < MIN_SINGLE_PE_VERY_LOW_SR_MAPQ;
        let weak_dp_only = sr == 0 && sp < MIN_SINGLE_PE_DP_ONLY_SP;
        !(low_sr_low_mq || very_low_sr_low_mq || weak_dp_only)
    });
}

fn collapse_templated_mei_shadow_bnds(
    graph: &GlobalSvGraph,
    events: &mut Vec<PendingBndEvent>,
    polya_marks: &BTreeSet<SomaticPolyATsdMark>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    normalized_bed: &BTreeMap<u32, Vec<(u32, u32)>>,
    unrestricted_bed: bool,
    is_somatic: bool,
    contigs: &ContigTable,
    sv_tracks: Option<&crate::sv_tracks::SvTracks>,
    config: &Config,
) -> Vec<Pass2RescuedIns> {
    if config.sv_mode != SvMode::Full || config.no_sv {
        return Vec::new();
    }

    // 1. Suppress 1-sided `sp == 0` inter-chr repeat shadow BNDs anchored within +/-25 bp of an
    //    already-called PASS local `<INS>`/`DUP` (`sv_len_abs >= 50`).
    events.retain(|ev| {
        if ev.bp1.tid == ev.bp2.tid || ev.bp1.sp > 0 {
            return true;
        }
        let shadowed_on = |side: &PendingBndSide| -> bool {
            existing_local_sv_positions
                .get(&side.tid)
                .is_some_and(|locals| {
                    locals.iter().any(|loc| {
                        loc.is_pass
                            && loc.kind == LocalSvKind::InsDupLike
                            && loc.sv_len_abs >= 50
                            && (!is_somatic || loc.is_somatic_status || ev.status == "Germline")
                            && loc.pos.0.abs_diff(side.pos.0) <= OEA_LOCAL_SV_DEDUP_RADIUS_BP
                    })
                })
        };
        !(shadowed_on(&ev.bp1) || shadowed_on(&ev.bp2))
    });

    // Index local intra-chromosomal rearrangement BND positions (`<= 50 kb`) per contig to guard
    // rearranged chromoplexy shards (`SV_26/27/91`) without letting `> 50 kb` dispersed same-contig
    // L1Hs shadows (`SV_28` `166.6 Mb` on `chr4`) block `M-FAN` collapse.
    let mut intra_chr_bp_by_tid: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    let mut all_bp_by_tid: BTreeMap<u32, Vec<(u32, usize)>> = BTreeMap::new();
    for (idx, ev) in events.iter().enumerate() {
        all_bp_by_tid
            .entry(ev.bp1.tid)
            .or_default()
            .push((ev.bp1.pos.0, idx));
        all_bp_by_tid
            .entry(ev.bp2.tid)
            .or_default()
            .push((ev.bp2.pos.0, idx));
        if ev.bp1.tid == ev.bp2.tid
            && ev.bp2.pos.0.abs_diff(ev.bp1.pos.0) <= MAX_LOCAL_REARRANGED_SHARD_SPAN_BP
        {
            let entry = intra_chr_bp_by_tid.entry(ev.bp1.tid).or_default();
            entry.push(ev.bp1.pos.0);
            entry.push(ev.bp2.pos.0);
        }
    }

    let in_bed = |tid: u32, pos: Pos1| -> bool {
        unrestricted_bed
            || normalized_bed
                .get(&tid)
                .is_some_and(|ivs| sorted_disjoint_contains(ivs, pos))
    };

    let mut projs_by_tid: BTreeMap<u32, Vec<TargetBndProj>> = BTreeMap::new();
    for (ev_idx, ev) in events.iter().enumerate() {
        if ev.bp1.tid == ev.bp2.tid || ev.filter != "PASS" {
            continue;
        }
        if is_somatic && !matches!(ev.status.as_str(), "StrongSomatic" | "LikelySomatic") {
            continue;
        }
        if in_bed(ev.bp1.tid, ev.bp1.pos) {
            projs_by_tid
                .entry(ev.bp1.tid)
                .or_default()
                .push(TargetBndProj {
                    ev_idx,
                    target_is_bp1: true,
                    target_pos: ev.bp1.pos,
                    clip_is_right: ev.bp1.orient.bp1_clip_is_right(),
                    donor_tid: ev.bp2.tid,
                    donor_pos: ev.bp2.pos,
                    donor_clip_is_right: ev.bp2.orient.bp1_clip_is_right(),
                    vd: ev.bp1.vd,
                    imprecise: ev.imprecise,
                });
        }
        if in_bed(ev.bp2.tid, ev.bp2.pos) {
            projs_by_tid
                .entry(ev.bp2.tid)
                .or_default()
                .push(TargetBndProj {
                    ev_idx,
                    target_is_bp1: false,
                    target_pos: ev.bp2.pos,
                    clip_is_right: ev.bp2.orient.bp1_clip_is_right(),
                    donor_tid: ev.bp1.tid,
                    donor_pos: ev.bp1.pos,
                    donor_clip_is_right: ev.bp1.orient.bp1_clip_is_right(),
                    vd: ev.bp2.vd,
                    imprecise: ev.imprecise,
                });
        }
    }

    let mut suppressed_ev_indices: BTreeSet<usize> = BTreeSet::new();
    let mut mei_rescued: Vec<Pass2RescuedIns> = Vec::new();

    for (target_tid, mut projs) in projs_by_tid {
        projs.sort_by_key(|p| (p.target_pos.0, p.ev_idx));
        let mut start_i = 0usize;
        while let Some(&first_p) = projs.get(start_i) {
            let mut end_i = start_i.saturating_add(1);
            let mut cluster_hi = first_p.target_pos.0;
            let mut first_precise_pos = (!first_p.imprecise).then_some(first_p.target_pos.0);
            while let Some(&next_p) = projs.get(end_i) {
                let within_window = if !next_p.imprecise {
                    match first_precise_pos {
                        Some(p0) => next_p.target_pos.0.saturating_sub(p0) <= MAX_MEI_FOCAL_TSD_BP,
                        None => {
                            next_p.target_pos.0.saturating_sub(first_p.target_pos.0)
                                <= MAX_MEI_IMPRECISE_FOCAL_TSD_BP
                        }
                    }
                } else {
                    let ref_anchor = first_precise_pos.unwrap_or(first_p.target_pos.0);
                    next_p.target_pos.0.saturating_sub(ref_anchor) <= MAX_MEI_IMPRECISE_FOCAL_TSD_BP
                };
                if within_window {
                    if !next_p.imprecise && first_precise_pos.is_none() {
                        first_precise_pos = Some(next_p.target_pos.0);
                    }
                    cluster_hi = cluster_hi.max(next_p.target_pos.0);
                    end_i = end_i.saturating_add(1);
                } else {
                    break;
                }
            }

            let Some(window) = projs.get(start_i..end_i) else {
                break;
            };
            let active: Vec<TargetBndProj> = window
                .iter()
                .copied()
                .filter(|p| !suppressed_ev_indices.contains(&p.ev_idx))
                .collect();
            if active.is_empty() {
                start_i = end_i;
                continue;
            }
            let precise_lo = active
                .iter()
                .filter(|p| !p.imprecise)
                .map(|p| p.target_pos.0)
                .min()
                .unwrap_or(first_p.target_pos.0);
            let precise_hi = active
                .iter()
                .filter(|p| !p.imprecise)
                .map(|p| p.target_pos.0)
                .max()
                .unwrap_or(cluster_hi);

            // Do not collapse chromosomal-breakage / chromoplexy breakends (`SV_26/27/91`) where
            // `target_tid` itself carries an intra-chromosomal rearrangement BND within +/-250 bp.
            let target_rearranged = intra_chr_bp_by_tid.get(&target_tid).is_some_and(|bps| {
                let guard_lo = first_p
                    .target_pos
                    .0
                    .saturating_sub(MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP);
                let guard_hi = cluster_hi.saturating_add(MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP);
                bps.iter().any(|&bp| bp >= guard_lo && bp <= guard_hi)
            });
            if target_rearranged {
                start_i = end_i;
                continue;
            }

            let has_right = active.iter().any(|p| p.clip_is_right);
            let has_left = active.iter().any(|p| !p.clip_is_right);

            let pair_within_focal_tol = |a: &TargetBndProj, b: &TargetBndProj| -> bool {
                let tol = if !a.imprecise && !b.imprecise {
                    MAX_MEI_FOCAL_TSD_BP
                } else {
                    MAX_MEI_IMPRECISE_FOCAL_TSD_BP
                };
                a.target_pos.0.abs_diff(b.target_pos.0) <= tol
            };

            // Rule M-TSD: opposing `L` + `R` within pairwise focal TSD tolerance on `chrT`, same
            // donor `chrD` with `100 <= |d1 - d2| <= 10,000`, inward donor clip geometry
            // (`!d_lo.donor_clip_is_right && d_hi.donor_clip_is_right`, preserving outward
            // reciprocal translocations with a `chrD` bridge deletion), and no intra-`chrD`
            // rearrangement BND in `[d_lo - 250, d_hi + 250]`.
            let mut m_tsd_svlen: Option<i32> = None;
            if has_right && has_left {
                for pr in active.iter().filter(|p| p.clip_is_right) {
                    for pl in active.iter().filter(|p| !p.clip_is_right) {
                        if pr.ev_idx == pl.ev_idx
                            || pr.donor_tid != pl.donor_tid
                            || pr.donor_pos == pl.donor_pos
                            || !pair_within_focal_tol(pr, pl)
                        {
                            continue;
                        }
                        let (d_lo_proj, d_hi_proj) = if pr.donor_pos.0 < pl.donor_pos.0 {
                            (pr, pl)
                        } else {
                            (pl, pr)
                        };
                        if d_lo_proj.donor_clip_is_right || !d_hi_proj.donor_clip_is_right {
                            continue;
                        }
                        let d_lo = d_lo_proj.donor_pos.0;
                        let d_hi = d_hi_proj.donor_pos.0;
                        let d_span = d_hi.saturating_sub(d_lo);
                        if !(MIN_MEI_DONOR_SPAN_BP..=MAX_MEI_DONOR_SPAN_BP).contains(&d_span) {
                            continue;
                        }
                        let donor_rearranged =
                            intra_chr_bp_by_tid.get(&pr.donor_tid).is_some_and(|bps| {
                                let guard_lo =
                                    d_lo.saturating_sub(MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP);
                                let guard_hi =
                                    d_hi.saturating_add(MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP);
                                bps.iter().any(|&bp| bp >= guard_lo && bp <= guard_hi)
                            });
                        if donor_rearranged {
                            continue;
                        }
                        let span_i32 = i32::try_from(d_span).unwrap_or(SYMBOLIC_LARGE_INS_SVLEN);
                        m_tsd_svlen = Some(m_tsd_svlen.map_or(span_i32, |cur| cur.max(span_i32)));
                    }
                }
            }

            // Rule M-FAN: >= 3 distinct inter-chr PASS BNDs within pairwise focal TSD tolerance with both `L` and `R` clips.
            let m_fan = has_right
                && has_left
                && active.iter().filter(|p| p.clip_is_right).any(|pr| {
                    active.iter().filter(|p| !p.clip_is_right).any(|pl| {
                        pr.ev_idx != pl.ev_idx
                            && pair_within_focal_tol(pr, pl)
                            && active
                                .iter()
                                .filter(|q| {
                                    pair_within_focal_tol(q, pr) && pair_within_focal_tol(q, pl)
                                })
                                .map(|q| q.ev_idx)
                                .collect::<BTreeSet<usize>>()
                                .len()
                                >= 3
                    })
                });

            // Rule M-POLYA: somatic 1-sided BND + opposing local somatic poly-A/T TSD clip cluster within <= 25 bp.
            let m_polya = is_somatic
                && has_right != has_left
                && active.iter().any(|p| {
                    let donor_isolated = all_bp_by_tid.get(&p.donor_tid).is_none_or(|bps| {
                        !bps.iter().any(|&(bp, other_idx)| {
                            other_idx != p.ev_idx
                                && bp.abs_diff(p.donor_pos.0)
                                    <= MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP
                        })
                    });
                    donor_isolated
                        && polya_marks.iter().any(|m| {
                            m.tid == target_tid
                                && m.clip_is_right != p.clip_is_right
                                && m.pos.0.abs_diff(p.target_pos.0) <= MAX_MEI_FOCAL_TSD_BP
                        })
                });

            // Rule M-RMSK (`#241`): active iff `--sv-rmsk` is supplied; opposing `L` + `R` inter-chr
            // PASS BNDs within pairwise focal TSD tolerance where both donors lie on **distinct**
            // chromosomes overlapping `--sv-rmsk` with the **same** canonical retrotransposon
            // class (`LINE`/`SINE`/`LTR`, never `"Repeat"`/`Simple_repeat`/`Satellite`/`DNA`) and
            // neither donor has a nearby intra-chromosomal rearrangement BND. Requiring distinct
            // donor chromosomes prevents falsely collapsing unbalanced translocations with a
            // same-contig `15-50 kbp` donor deletion into `<INS>`.
            let is_retrotransposon_class = |cls: &str| -> bool {
                matches!(cls, "LINE" | "SINE" | "LTR")
                    || cls.starts_with("LINE/")
                    || cls.starts_with("SINE/")
                    || cls.starts_with("LTR/")
            };
            let donor_rmsk_for = |p: &TargetBndProj| -> Option<&str> {
                let tracks = sv_tracks.filter(|t| t.has_rmsk())?;
                let (donor_chr, _) = contigs.get(&p.donor_tid)?;
                tracks.rmsk_class_at(donor_chr, p.donor_pos.0, p.donor_pos.0)
            };
            let donor_has_intra_rearrangement = |tid: u32, pos: u32| -> bool {
                intra_chr_bp_by_tid.get(&tid).is_some_and(|bps| {
                    let guard_lo = pos.saturating_sub(MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP);
                    let guard_hi = pos.saturating_add(MEI_DONOR_INTRA_REARRANGEMENT_PAD_BP);
                    bps.iter().any(|&bp| bp >= guard_lo && bp <= guard_hi)
                })
            };
            let mut m_rmsk_pair: Option<(TargetBndProj, TargetBndProj, String)> = None;
            if has_right && has_left && sv_tracks.is_some_and(crate::sv_tracks::SvTracks::has_rmsk)
            {
                'rmsk_search: for pr in active.iter().filter(|p| p.clip_is_right) {
                    let Some(r_cls) = donor_rmsk_for(pr).filter(|c| is_retrotransposon_class(c))
                    else {
                        continue;
                    };
                    if donor_has_intra_rearrangement(pr.donor_tid, pr.donor_pos.0) {
                        continue;
                    }
                    for pl in active.iter().filter(|p| !p.clip_is_right) {
                        if pr.ev_idx == pl.ev_idx
                            || pr.donor_tid == pl.donor_tid
                            || !pair_within_focal_tol(pr, pl)
                        {
                            continue;
                        }
                        if donor_rmsk_for(pl) != Some(r_cls)
                            || donor_has_intra_rearrangement(pl.donor_tid, pl.donor_pos.0)
                        {
                            continue;
                        }
                        m_rmsk_pair = Some((*pr, *pl, r_cls.to_string()));
                        break 'rmsk_search;
                    }
                }
            }

            if m_tsd_svlen.is_some() || m_fan || m_polya || m_rmsk_pair.is_some() {
                let sv_len = m_tsd_svlen
                    .or_else(|| {
                        graph.estimate_mei_donor_span(
                            target_tid,
                            precise_lo,
                            precise_hi,
                            &intra_chr_bp_by_tid,
                            is_somatic,
                        )
                    })
                    .unwrap_or(0);
                let only_m_rmsk = m_tsd_svlen.is_none() && !m_fan && !m_polya;
                let anchor_proj = if only_m_rmsk {
                    m_rmsk_pair
                        .as_ref()
                        .map(|(pr, pl, _)| {
                            [pr, pl]
                                .into_iter()
                                .min_by_key(|p| {
                                    (p.imprecise, p.target_pos.0, std::cmp::Reverse(p.vd))
                                })
                                .copied()
                        })
                        .unwrap_or(None)
                } else {
                    active
                        .iter()
                        .min_by_key(|p| (p.imprecise, p.target_pos.0, std::cmp::Reverse(p.vd)))
                        .copied()
                };

                if let Some(ap) = anchor_proj {
                    let best_right = if only_m_rmsk {
                        m_rmsk_pair.as_ref().map(|(pr, _, _)| *pr)
                    } else {
                        active
                            .iter()
                            .filter(|p| p.clip_is_right && pair_within_focal_tol(p, &ap))
                            .max_by_key(|p| p.vd)
                            .copied()
                    };
                    let best_left = if only_m_rmsk {
                        m_rmsk_pair.as_ref().map(|(_, pl, _)| *pl)
                    } else {
                        active
                            .iter()
                            .filter(|p| !p.clip_is_right && pair_within_focal_tol(p, &ap))
                            .max_by_key(|p| p.vd)
                            .copied()
                    };
                    if let Some(anchor_ev) = events.get(ap.ev_idx) {
                        let anchor_side = if ap.target_is_bp1 {
                            &anchor_ev.bp1
                        } else {
                            &anchor_ev.bp2
                        };
                        let mut vd = 0u32;
                        let mut sr = 0u32;
                        let mut sp = 0u32;
                        let mut alt_fwd = 0u32;
                        let mut alt_rev = 0u32;
                        let mut ref_fwd = anchor_side.ref_fwd;
                        let mut ref_rev = anchor_side.ref_rev;
                        let mut max_dp = anchor_side.dp;
                        let mut q_weighted = 0.0f64;
                        let mut mq_weighted = 0.0f64;
                        let mut normal_vd = 0u32;
                        let mut normal_sr = 0u32;
                        let mut normal_sp = 0u32;
                        let mut normal_alt_fwd = 0u32;
                        let mut normal_alt_rev = 0u32;
                        let mut normal_ref_fwd = anchor_side.normal_ref_fwd;
                        let mut normal_ref_rev = anchor_side.normal_ref_rev;
                        let mut max_normal_dp = anchor_side.normal_dp;
                        let mut nq_weighted = 0.0f64;
                        let mut nmq_weighted = 0.0f64;
                        let mut any_strong_somatic = false;

                        for rep_opt in [best_right, best_left] {
                            let Some(rep) = rep_opt else {
                                continue;
                            };
                            let Some(rep_ev) = events.get(rep.ev_idx) else {
                                continue;
                            };
                            if rep_ev.status == "StrongSomatic" {
                                any_strong_somatic = true;
                            }
                            let s = if rep.target_is_bp1 {
                                &rep_ev.bp1
                            } else {
                                &rep_ev.bp2
                            };
                            vd = vd.saturating_add(s.vd);
                            sr = sr.saturating_add(s.sr);
                            sp = sp.saturating_add(s.sp);
                            alt_fwd = alt_fwd.saturating_add(s.alt_fwd);
                            alt_rev = alt_rev.saturating_add(s.alt_rev);
                            ref_fwd = ref_fwd.max(s.ref_fwd);
                            ref_rev = ref_rev.max(s.ref_rev);
                            max_dp = max_dp.max(s.dp);
                            q_weighted += s.mean_qual * f64::from(s.vd);
                            mq_weighted += s.mean_mapq * f64::from(s.vd);
                            normal_vd = normal_vd.saturating_add(s.normal_vd);
                            normal_sr = normal_sr.saturating_add(s.normal_sr);
                            normal_sp = normal_sp.saturating_add(s.normal_sp);
                            normal_alt_fwd = normal_alt_fwd.saturating_add(s.normal_alt_fwd);
                            normal_alt_rev = normal_alt_rev.saturating_add(s.normal_alt_rev);
                            normal_ref_fwd = normal_ref_fwd.max(s.normal_ref_fwd);
                            normal_ref_rev = normal_ref_rev.max(s.normal_ref_rev);
                            max_normal_dp = max_normal_dp.max(s.normal_dp);
                            nq_weighted += s.normal_mean_qual * f64::from(s.normal_vd);
                            nmq_weighted += s.normal_mean_mapq * f64::from(s.normal_vd);
                        }

                        if vd > 0 {
                            let dp = max_dp.max(ref_fwd.saturating_add(ref_rev).saturating_add(vd));
                            let normal_dp = if is_somatic {
                                max_normal_dp.max(
                                    normal_ref_fwd
                                        .saturating_add(normal_ref_rev)
                                        .saturating_add(normal_vd),
                                )
                            } else {
                                0
                            };
                            let mean_qual = q_weighted / f64::from(vd);
                            let mean_mapq = mq_weighted / f64::from(vd);
                            let normal_mean_qual = if is_somatic && normal_vd > 0 {
                                nq_weighted / f64::from(normal_vd)
                            } else {
                                0.0
                            };
                            let normal_mean_mapq = if is_somatic && normal_vd > 0 {
                                nmq_weighted / f64::from(normal_vd)
                            } else {
                                0.0
                            };
                            let status = if !is_somatic {
                                String::new()
                            } else if any_strong_somatic {
                                "StrongSomatic".to_string()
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
                            let filter =
                                compute_atomic_vcf_filter(fm, None, &status, is_somatic, config);
                            let qual = compute_vcf_qual(
                                vd,
                                mean_qual,
                                config.compat.exact_binary_half_even,
                            );

                            if !is_near_existing_sv_pos(
                                existing_local_sv_positions.get(&target_tid),
                                &mei_rescued,
                                target_tid,
                                anchor_side.pos,
                            ) {
                                let rmsk_class =
                                    m_rmsk_pair.as_ref().map(|(_, _, cls)| cls.clone()).or_else(
                                        || {
                                            [best_right, best_left].into_iter().flatten().find_map(
                                                |p| donor_rmsk_for(&p).map(str::to_string),
                                            )
                                        },
                                    );
                                mei_rescued.push(Pass2RescuedIns {
                                    tid: target_tid,
                                    chrom: anchor_side.chrom.clone(),
                                    pos: anchor_side.pos,
                                    ref_allele: vec![anchor_side.ref_base],
                                    alt_allele: b"<INS>".to_vec(),
                                    sv_len,
                                    imprecise: true,
                                    dp,
                                    vd,
                                    ref_fwd,
                                    ref_rev,
                                    alt_fwd,
                                    alt_rev,
                                    mean_qual,
                                    mean_mapq,
                                    sr,
                                    sp,
                                    normal_dp,
                                    normal_vd,
                                    normal_ref_fwd: if is_somatic { normal_ref_fwd } else { 0 },
                                    normal_ref_rev: if is_somatic { normal_ref_rev } else { 0 },
                                    normal_alt_fwd: if is_somatic { normal_alt_fwd } else { 0 },
                                    normal_alt_rev: if is_somatic { normal_alt_rev } else { 0 },
                                    normal_mean_qual,
                                    normal_mean_mapq,
                                    normal_sr: if is_somatic { normal_sr } else { 0 },
                                    normal_sp: if is_somatic { normal_sp } else { 0 },
                                    filter,
                                    status,
                                    qual,
                                    rmsk_class,
                                });
                            }
                        }

                        // Suppress all dispersed shadow BNDs (inter-chr or `> 50 kb` same-contig L1 copy)
                        // anchored within +/-25 bp of this collapsed MEI TSD (plus `IMPRECISE`
                        // `min_MQ < 10` DP-only flank shadows within +/-64 bp).
                        let sup_lo = precise_lo.saturating_sub(MAX_MEI_FOCAL_TSD_BP);
                        let sup_hi = precise_hi.saturating_add(MAX_MEI_FOCAL_TSD_BP);
                        let imp_sup_lo = first_p
                            .target_pos
                            .0
                            .min(precise_lo)
                            .saturating_sub(MAX_MEI_IMPRECISE_FOCAL_TSD_BP);
                        let imp_sup_hi = cluster_hi
                            .max(precise_hi)
                            .saturating_add(MAX_MEI_IMPRECISE_FOCAL_TSD_BP);
                        for (e_idx, ev) in events.iter().enumerate() {
                            let is_dispersed_shadow_cand = ev.bp1.tid != ev.bp2.tid
                                || ev.bp2.pos.0.abs_diff(ev.bp1.pos.0)
                                    > MAX_LOCAL_REARRANGED_SHARD_SPAN_BP;
                            if !is_dispersed_shadow_cand {
                                continue;
                            }
                            let in_core = (ev.bp1.tid == target_tid
                                && ev.bp1.pos.0 >= sup_lo
                                && ev.bp1.pos.0 <= sup_hi)
                                || (ev.bp2.tid == target_tid
                                    && ev.bp2.pos.0 >= sup_lo
                                    && ev.bp2.pos.0 <= sup_hi);
                            let in_imprecise_flank = ev.imprecise
                                && ev.bp1.mean_mapq.min(ev.bp2.mean_mapq)
                                    < LOW_PARTNER_MAPQ_THRESHOLD
                                && ((ev.bp1.tid == target_tid
                                    && ev.bp1.pos.0 >= imp_sup_lo
                                    && ev.bp1.pos.0 <= imp_sup_hi)
                                    || (ev.bp2.tid == target_tid
                                        && ev.bp2.pos.0 >= imp_sup_lo
                                        && ev.bp2.pos.0 <= imp_sup_hi));
                            if in_core || in_imprecise_flank {
                                suppressed_ev_indices.insert(e_idx);
                            }
                        }
                    }
                }
                start_i = end_i;
                continue;
            }
            start_i = start_i.saturating_add(1);
        }
    }

    if !suppressed_ev_indices.is_empty() {
        let mut cur_idx = 0usize;
        events.retain(|_| {
            let keep = !suppressed_ev_indices.contains(&cur_idx);
            cur_idx = cur_idx.saturating_add(1);
            keep
        });
    }
    mei_rescued
}

#[allow(clippy::too_many_arguments)]
fn flush_wave_b_batch(
    pending_batch: &mut Vec<(usize, SideWindowEvidence)>,
    retained_byte_budget: &mut usize,
    reference: &mut Reference,
    ctx: &WaveBFlushCtx<'_>,
    pool: Option<&rayon::ThreadPool>,
    effective_threads: usize,
    windows_sunk: &mut usize,
    windows_refined: &mut usize,
    deduped_events: &mut DedupedBndEventsMap,
    polya_marks: &mut BTreeSet<SomaticPolyATsdMark>,
    any_window_paired_reads: &mut bool,
    sv_caps: Option<&SvCapTelemetry>,
) -> Result<(), VardictError> {
    if pending_batch.is_empty() {
        *retained_byte_budget = 0;
        return Ok(());
    }
    // Group surviving Wave A evidence by `tid2` ascending (pinning contig `tid2` once per group).
    let mut wave_b_by_tid2: BTreeMap<u32, Vec<(usize, SideWindowEvidence)>> = BTreeMap::new();
    for (idx, ev1) in pending_batch.drain(..) {
        *retained_byte_budget = retained_byte_budget.saturating_sub(ev1.approx_bytes());
        if let Some(cand) = ctx.candidates.get(idx) {
            wave_b_by_tid2
                .entry(cand.tid2)
                .or_default()
                .push((idx, ev1));
        }
    }
    *retained_byte_budget = 0;

    let chunk_cap = (effective_threads.saturating_mul(2)).clamp(1, PASS2_MAX_PARALLEL_CHUNK_LEN);
    struct PreparedWaveBItem {
        idx: usize,
        ev1: SideWindowEvidence,
        win_start: Pos1,
        win_end: Pos1,
        ref_seq2: Vec<u8>,
        ref_start2: Pos1,
    }
    type WaveBResult = Result<
        (
            usize,
            Option<PendingBndEvent>,
            BTreeSet<SomaticPolyATsdMark>,
            bool,
        ),
        VardictError,
    >;

    for (tid2, items) in wave_b_by_tid2 {
        let Some((chrom2, chr2_len)) = ctx.contigs.get(&tid2) else {
            continue;
        };
        if !has_reference_contig(chrom2, reference, ctx.fasta_contigs) {
            if let Some(tel) = sv_caps {
                tel.record(
                    SvCapCategory::Pass2OffFastaPartnersSkipped,
                    u64::try_from(items.len()).unwrap_or(u64::MAX).max(1),
                    Some(chrom2.as_str()),
                );
            }
            continue;
        }
        if reference.loaded_regions.iter().any(|lr| lr.chr != *chrom2) {
            *reference = Reference::new();
        }
        let _pin_t = pin_cram_contig_for_spec(ctx.tumor_bam_spec, chrom2, ctx.config);
        let _pin_n = (ctx.is_somatic && !ctx.normal_bam_spec.is_empty())
            .then(|| pin_cram_contig_for_spec(ctx.normal_bam_spec, chrom2, ctx.config));

        let eval_wave_b = |item: PreparedWaveBItem, cache: &mut Pass2WindowCache| -> WaveBResult {
            let Some(cand) = ctx.candidates.get(item.idx) else {
                return Ok((item.idx, None, BTreeSet::new(), false));
            };
            let Some((chrom1, _)) = ctx.contigs.get(&cand.tid1) else {
                return Ok((item.idx, None, BTreeSet::new(), false));
            };
            let mut local_paired = false;
            let ev2 = stream_and_analyze_side_window_with_caps(
                false,
                cand,
                chrom1,
                chrom2,
                *chr2_len,
                item.win_start,
                item.win_end,
                item.ref_seq2,
                item.ref_start2,
                ctx.tumor_bam_spec,
                ctx.normal_bam_spec,
                ctx.is_somatic,
                ctx.cluster_radius,
                ctx.max_normal_tlen,
                MAX_PASS2_SCAN_READS,
                ctx.max_window_bytes,
                ctx.sink_cfg,
                ctx.config,
                sv_caps,
                Some(&mut local_paired),
                Some(cache),
            )?;
            let mut local_marks = BTreeSet::new();
            let pending = evaluate_and_build_bnd_event_with_marks(
                cand,
                chrom1,
                chrom2,
                &item.ev1,
                &ev2,
                ctx.normalized_bed,
                ctx.unrestricted_bed,
                ctx.is_somatic,
                ctx.config,
                &mut local_marks,
                sv_caps,
            );
            Ok((item.idx, pending, local_marks, local_paired))
        };

        let mut iter = items.into_iter();
        loop {
            let mut chunk: Vec<PreparedWaveBItem> = Vec::with_capacity(chunk_cap);
            for _ in 0..chunk_cap {
                let Some((idx, ev1)) = iter.next() else {
                    break;
                };
                let Some(cand) = ctx.candidates.get(idx) else {
                    continue;
                };
                if !ctx.contigs.contains_key(&cand.tid1) {
                    continue;
                }
                let flank_bp = dynamic_pass2_window_flank_bp(ctx.max_normal_tlen);
                let win_lo = cand.bp2_est.0.saturating_sub(flank_bp).max(1);
                let unclamped_hi = cand.bp2_est.0.saturating_add(flank_bp);
                let win_hi = if *chr2_len > 0 {
                    unclamped_hi.min(*chr2_len).max(win_lo)
                } else {
                    unclamped_hi.max(win_lo)
                };
                let win_start = Pos1(win_lo);
                let win_end = Pos1(win_hi);

                if window_trips_index_sink(
                    ctx.tumor_bam_spec,
                    chrom2,
                    win_start,
                    win_end,
                    ctx.sink_cfg,
                    ctx.config,
                ) || (ctx.is_somatic
                    && !ctx.normal_bam_spec.is_empty()
                    && window_trips_index_sink(
                        ctx.normal_bam_spec,
                        chrom2,
                        win_start,
                        win_end,
                        ctx.sink_cfg,
                        ctx.config,
                    ))
                {
                    *windows_sunk = windows_sunk.saturating_add(1);
                    if let Some(tel) = sv_caps {
                        let loc = format!("{chrom2}:{}-{}", win_start.0, win_end.0);
                        tel.record(SvCapCategory::SinkGuardPass2Windows, 1, Some(&loc));
                    }
                    continue;
                }

                let Some((ref_seq2, ref_start2)) = load_pinned_reference_window(
                    reference, chrom2, *chr2_len, win_lo, win_hi, ctx.config,
                )?
                else {
                    continue;
                };
                chunk.push(PreparedWaveBItem {
                    idx,
                    ev1,
                    win_start,
                    win_end,
                    ref_seq2,
                    ref_start2,
                });
            }
            if chunk.is_empty() {
                break;
            }
            let results: Vec<WaveBResult> = if let (Some(tp), true) = (pool, chunk.len() > 1) {
                tp.install(|| {
                    chunk
                        .into_par_iter()
                        .map_init(
                            || Pass2WindowCache::new(effective_threads, ctx.max_window_bytes),
                            |cache, item| eval_wave_b(item, cache),
                        )
                        .collect()
                })
            } else {
                let mut cache = Pass2WindowCache::new(effective_threads, ctx.max_window_bytes);
                chunk
                    .into_iter()
                    .map(|item| eval_wave_b(item, &mut cache))
                    .collect()
            };
            for res in results {
                let (idx, pending_opt, local_marks, local_paired) = res?;
                *windows_refined = windows_refined.saturating_add(1);
                *any_window_paired_reads |= local_paired;
                polya_marks.extend(local_marks);
                let Some(pending) = pending_opt else {
                    continue;
                };
                if is_suppressed_by_local_sv(
                    &pending,
                    ctx.existing_local_sv_positions,
                    ctx.is_somatic,
                ) {
                    continue;
                }
                let key = (
                    pending.bp1.tid,
                    pending.bp1.pos,
                    pending.bp2.tid,
                    pending.bp2.pos,
                    pending.bp1.orient.orient_bits(),
                );
                let rank = (
                    !pending.imprecise,
                    pending.bp1.vd,
                    pending.bp1.sr,
                    std::cmp::Reverse(idx),
                );
                let replace = match deduped_events.get(&key) {
                    None => true,
                    Some((existing_idx, existing)) => {
                        rank > (
                            !existing.imprecise,
                            existing.bp1.vd,
                            existing.bp1.sr,
                            std::cmp::Reverse(*existing_idx),
                        )
                    }
                };
                if replace {
                    deduped_events.insert(key, (idx, pending));
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
fn run_pass2_internal(
    graph: &GlobalSvGraph,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    is_somatic: bool,
    contigs: &ContigTable,
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    reference: &mut Reference,
    max_retained_bytes: usize,
    config: &Config,
) -> Result<(Pass2Output, Pass2BatchStats), VardictError> {
    run_pass2_internal_with_caps(
        graph,
        tumor_bam_spec,
        normal_bam_spec,
        is_somatic,
        contigs,
        bed_intervals,
        existing_local_sv_positions,
        reference,
        max_retained_bytes,
        config,
        None,
    )
}

fn run_pass2_internal_with_caps(
    graph: &GlobalSvGraph,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    is_somatic: bool,
    contigs: &ContigTable,
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    reference: &mut Reference,
    max_retained_bytes: usize,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
) -> Result<(Pass2Output, Pass2BatchStats), VardictError> {
    if config.no_sv || !config.sv_mode.is_graph_enabled() {
        return Ok((Pass2Output::default(), Pass2BatchStats::default()));
    }

    let fasta_contigs: Option<BTreeSet<String>> = if !config.reference.is_empty() {
        let fai_contigs = crate::output::vcf::load_contigs_from_fai_checked(&config.reference)?;
        (!fai_contigs.is_empty()).then(|| fai_contigs.into_iter().map(|(n, _)| n).collect())
    } else {
        None
    };

    let unrestricted_bed = bed_intervals.is_empty();
    let normalized_bed: BTreeMap<u32, Vec<(u32, u32)>> = if unrestricted_bed {
        BTreeMap::new()
    } else {
        bed_intervals
            .iter()
            .map(|(&tid, ivs)| (tid, normalize_bed_intervals(ivs)))
            .collect()
    };

    let mut dropped_bnd_examples: BTreeSet<String> = BTreeSet::new();
    let (candidates, dropped_bnd_clusters) =
        graph.finalize_clusters_with_mode_and_caps(&normalized_bed, is_somatic, |tid, lo, hi| {
            if sv_caps.is_some() {
                if let Some((cname, _)) = contigs.get(&tid) {
                    let loc = format!("{cname}:{}-{}", lo.0, hi.0);
                    if dropped_bnd_examples.len() < crate::counters::MAX_SV_CAP_EXAMPLE_LOCI {
                        dropped_bnd_examples.insert(loc);
                    } else if dropped_bnd_examples
                        .last()
                        .is_some_and(|max_cur| loc < *max_cur)
                    {
                        dropped_bnd_examples.pop_last();
                        dropped_bnd_examples.insert(loc);
                    }
                }
            }
        });
    if dropped_bnd_clusters > 0 {
        if let Some(tel) = sv_caps {
            tel.record_loci(
                SvCapCategory::Pass2ClustersCapped,
                dropped_bnd_clusters,
                dropped_bnd_examples.iter().map(String::as_str),
            );
        }
    }
    let max_normal_tlen = graph.max_normal_tlen();
    let cluster_radius = if graph.tlen_hist().total_observations() == 0 {
        DEFAULT_FALLBACK_MAX_NORMAL_TLEN
    } else {
        graph.cluster_radius()
    };
    let sink_cfg = SinkGuardConfig::default();

    let mut windows_sunk = 0usize;
    let mut windows_refined = 0usize;
    let mut retained_byte_budget = 0usize;
    let mut stats = Pass2BatchStats::default();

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

    let flush_ctx = WaveBFlushCtx {
        candidates: &candidates,
        tumor_bam_spec,
        normal_bam_spec,
        is_somatic,
        contigs,
        fasta_contigs: fasta_contigs.as_ref(),
        normalized_bed: &normalized_bed,
        unrestricted_bed,
        existing_local_sv_positions,
        cluster_radius,
        max_normal_tlen,
        max_window_bytes: max_retained_bytes,
        sink_cfg: &sink_cfg,
        config,
    };

    let effective_threads = config.threads.max(1);
    let worker_stack = crate::runner::worker_thread_stack_bytes_for_bam(tumor_bam_spec).max(
        crate::runner::worker_thread_stack_bytes_for_bam(normal_bam_spec),
    );
    let mut pool: Option<rayon::ThreadPool> = None;
    let mut pool_build_failed = false;
    fn ensure_pass2_pool<'a>(
        pool: &'a mut Option<rayon::ThreadPool>,
        failed: &mut bool,
        threads: usize,
        stack: usize,
    ) -> Option<&'a rayon::ThreadPool> {
        if threads <= 1 || *failed {
            return None;
        }
        if pool.is_none() {
            match rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .stack_size(stack)
                .build()
            {
                Ok(built) => *pool = Some(built),
                Err(e) => {
                    let msg = format!(
                        "vardictrust: warning: Pass 2 rayon pool build failed ({e}); continuing sequentially\n"
                    );
                    let mut stderr = std::io::stderr().lock();
                    let _ = std::io::Write::write_all(&mut stderr, msg.as_bytes())
                        .and_then(|()| std::io::Write::flush(&mut stderr));
                    *failed = true;
                    return None;
                }
            }
        }
        pool.as_ref()
    }

    let base_chunk =
        if effective_threads <= 1 || max_retained_bytes < PASS2_MULTI_ITEM_MIN_RETAINED_BYTES {
            1
        } else {
            (effective_threads.saturating_mul(2)).clamp(1, PASS2_MAX_PARALLEL_CHUNK_LEN)
        };

    struct PreparedWaveAItem {
        idx: usize,
        win1_start: Pos1,
        win1_end: Pos1,
        ref_seq: Vec<u8>,
        ref_start: Pos1,
    }

    let mut pending_batch: Vec<(usize, SideWindowEvidence)> = Vec::new();
    let mut deduped_events: DedupedBndEventsMap = BTreeMap::new();
    let mut polya_marks: BTreeSet<SomaticPolyATsdMark> = BTreeSet::new();
    let mut any_window_paired_reads = false;

    for (tid1, indices) in wave_a_by_tid1 {
        let Some((chrom1, chr1_len)) = contigs.get(&tid1) else {
            continue;
        };
        if !has_reference_contig(chrom1, reference, fasta_contigs.as_ref()) {
            if let Some(tel) = sv_caps {
                tel.record(
                    SvCapCategory::Pass2OffFastaPartnersSkipped,
                    u64::try_from(indices.len()).unwrap_or(u64::MAX).max(1),
                    Some(chrom1.as_str()),
                );
            }
            continue;
        }
        let mut active_pins = None;
        let mut iter = indices.into_iter();
        let trips_sink = |chrom: &str, w_start: Pos1, w_end: Pos1| {
            window_trips_index_sink(tumor_bam_spec, chrom, w_start, w_end, &sink_cfg, config)
                || (is_somatic
                    && !normal_bam_spec.is_empty()
                    && window_trips_index_sink(
                        normal_bam_spec,
                        chrom,
                        w_start,
                        w_end,
                        &sink_cfg,
                        config,
                    ))
        };

        loop {
            // Pre-check off-FASTA and Side-1/Side-2 sinks BEFORE pinning `chrom1`.
            let mut surviving_meta: Vec<(usize, Pos1, Pos1)> = Vec::with_capacity(base_chunk);
            let mut exhausted = false;
            while surviving_meta.len() < base_chunk {
                let Some(idx) = iter.next() else {
                    exhausted = true;
                    break;
                };
                let Some(cand) = candidates.get(idx) else {
                    continue;
                };
                let Some((chrom2, chr2_len)) = contigs.get(&cand.tid2) else {
                    continue;
                };
                if !has_reference_contig(chrom2, reference, fasta_contigs.as_ref()) {
                    if let Some(tel) = sv_caps {
                        tel.record(
                            SvCapCategory::Pass2OffFastaPartnersSkipped,
                            1,
                            Some(chrom2.as_str()),
                        );
                    }
                    continue;
                }

                let flank_bp = dynamic_pass2_window_flank_bp(max_normal_tlen);
                let win1_lo = cand.bp1_est.0.saturating_sub(flank_bp).max(1);
                let unclamped1_hi = cand.bp1_est.0.saturating_add(flank_bp);
                let win1_hi = if *chr1_len > 0 {
                    unclamped1_hi.min(*chr1_len).max(win1_lo)
                } else {
                    unclamped1_hi.max(win1_lo)
                };
                let win1_start = Pos1(win1_lo);
                let win1_end = Pos1(win1_hi);

                let win2_lo = cand.bp2_est.0.saturating_sub(flank_bp).max(1);
                let unclamped2_hi = cand.bp2_est.0.saturating_add(flank_bp);
                let win2_hi = if *chr2_len > 0 {
                    unclamped2_hi.min(*chr2_len).max(win2_lo)
                } else {
                    unclamped2_hi.max(win2_lo)
                };
                let win2_start = Pos1(win2_lo);
                let win2_end = Pos1(win2_hi);

                let win1_sunk = trips_sink(chrom1, win1_start, win1_end);
                if win1_sunk || trips_sink(chrom2, win2_start, win2_end) {
                    windows_sunk = windows_sunk.saturating_add(1);
                    if let Some(tel) = sv_caps {
                        let loc = if win1_sunk {
                            format!("{chrom1}:{}-{}", win1_start.0, win1_end.0)
                        } else {
                            format!("{chrom2}:{}-{}", win2_start.0, win2_end.0)
                        };
                        tel.record(SvCapCategory::SinkGuardPass2Windows, 1, Some(&loc));
                    }
                    continue;
                }
                surviving_meta.push((idx, win1_start, win1_end));
            }
            if surviving_meta.is_empty() {
                if exhausted {
                    break;
                }
                continue;
            }

            // Flush `pending_batch` when remaining headroom drops below `max(max_retained/4, 4 MiB)`
            // so a multi-item Wave A chunk fits cleanly without thrashing Wave B contig batching.
            let chunk_headroom = (max_retained_bytes / 4).max(PASS2_MULTI_ITEM_MIN_RETAINED_BYTES);
            if base_chunk > 1
                && !pending_batch.is_empty()
                && max_retained_bytes.saturating_sub(retained_byte_budget) < chunk_headroom
            {
                active_pins = None;
                flush_wave_b_batch(
                    &mut pending_batch,
                    &mut retained_byte_budget,
                    reference,
                    &flush_ctx,
                    ensure_pass2_pool(
                        &mut pool,
                        &mut pool_build_failed,
                        effective_threads,
                        worker_stack,
                    ),
                    effective_threads,
                    &mut windows_sunk,
                    &mut windows_refined,
                    &mut deduped_events,
                    &mut polya_marks,
                    &mut any_window_paired_reads,
                    sv_caps,
                )?;
                stats.wave_b_flushes = stats.wave_b_flushes.saturating_add(1);
            }

            if active_pins.is_none() {
                if reference.loaded_regions.iter().any(|lr| lr.chr != *chrom1) {
                    *reference = Reference::new();
                }
                let pt = pin_cram_contig_for_spec(tumor_bam_spec, chrom1, config);
                let pn = (is_somatic && !normal_bam_spec.is_empty())
                    .then(|| pin_cram_contig_for_spec(normal_bam_spec, chrom1, config));
                active_pins = Some((pt, pn));
            }

            let mut chunk: Vec<PreparedWaveAItem> = Vec::with_capacity(surviving_meta.len());
            for (idx, win1_start, win1_end) in surviving_meta {
                let Some((ref_seq, ref_start)) = load_pinned_reference_window(
                    reference,
                    chrom1,
                    *chr1_len,
                    win1_start.0,
                    win1_end.0,
                    config,
                )?
                else {
                    continue;
                };
                chunk.push(PreparedWaveAItem {
                    idx,
                    win1_start,
                    win1_end,
                    ref_seq,
                    ref_start,
                });
            }
            if chunk.is_empty() {
                if exhausted {
                    break;
                }
                continue;
            }

            let eval_wave_a =
                |item: PreparedWaveAItem,
                 cache: &mut Pass2WindowCache|
                 -> Result<(usize, SideWindowEvidence, bool), VardictError> {
                    let cand = candidates.get(item.idx).ok_or_else(|| {
                        VardictError::Io(std::io::Error::other("missing Wave A candidate"))
                    })?;
                    let (chrom2, _) = contigs.get(&cand.tid2).ok_or_else(|| {
                        VardictError::Io(std::io::Error::other("missing Wave A mate contig"))
                    })?;
                    let mut local_paired = false;
                    let ev1 = stream_and_analyze_side_window_with_caps(
                        true,
                        cand,
                        chrom1,
                        chrom2,
                        *chr1_len,
                        item.win1_start,
                        item.win1_end,
                        item.ref_seq,
                        item.ref_start,
                        tumor_bam_spec,
                        normal_bam_spec,
                        is_somatic,
                        cluster_radius,
                        max_normal_tlen,
                        MAX_PASS2_SCAN_READS,
                        max_retained_bytes,
                        &sink_cfg,
                        config,
                        sv_caps,
                        Some(&mut local_paired),
                        Some(cache),
                    )?;
                    Ok((item.idx, ev1, local_paired))
                };

            let results: Vec<Result<(usize, SideWindowEvidence, bool), VardictError>> =
                if chunk.len() > 1 {
                    if let Some(tp) = ensure_pass2_pool(
                        &mut pool,
                        &mut pool_build_failed,
                        effective_threads,
                        worker_stack,
                    ) {
                        tp.install(|| {
                            chunk
                                .into_par_iter()
                                .map_init(
                                    || Pass2WindowCache::new(effective_threads, max_retained_bytes),
                                    |cache, item| eval_wave_a(item, cache),
                                )
                                .collect()
                        })
                    } else {
                        let mut cache =
                            Pass2WindowCache::new(effective_threads, max_retained_bytes);
                        chunk
                            .into_iter()
                            .map(|item| eval_wave_a(item, &mut cache))
                            .collect()
                    }
                } else {
                    let mut cache = Pass2WindowCache::new(effective_threads, max_retained_bytes);
                    chunk
                        .into_iter()
                        .map(|item| eval_wave_a(item, &mut cache))
                        .collect()
                };

            if results.len() > 1 {
                let mut chunk_bytes = 0usize;
                for (_, ev1, _) in results.iter().flatten() {
                    chunk_bytes = chunk_bytes.saturating_add(ev1.approx_bytes());
                }
                stats.peak_retained_bytes = stats
                    .peak_retained_bytes
                    .max(retained_byte_budget.saturating_add(chunk_bytes));
            }

            for res in results {
                let (idx, ev1, local_paired) = res?;
                windows_refined = windows_refined.saturating_add(1);
                any_window_paired_reads |= local_paired;
                let ev1_bytes = ev1.approx_bytes();
                if !pending_batch.is_empty()
                    && retained_byte_budget.saturating_add(ev1_bytes) > max_retained_bytes
                {
                    active_pins = None;
                    flush_wave_b_batch(
                        &mut pending_batch,
                        &mut retained_byte_budget,
                        reference,
                        &flush_ctx,
                        ensure_pass2_pool(
                            &mut pool,
                            &mut pool_build_failed,
                            effective_threads,
                            worker_stack,
                        ),
                        effective_threads,
                        &mut windows_sunk,
                        &mut windows_refined,
                        &mut deduped_events,
                        &mut polya_marks,
                        &mut any_window_paired_reads,
                        sv_caps,
                    )?;
                    stats.wave_b_flushes = stats.wave_b_flushes.saturating_add(1);
                }
                retained_byte_budget = retained_byte_budget.saturating_add(ev1_bytes);
                stats.peak_retained_bytes = stats.peak_retained_bytes.max(retained_byte_budget);
                pending_batch.push((idx, ev1));
            }
            if exhausted {
                break;
            }
        }
    }

    if !pending_batch.is_empty() {
        flush_wave_b_batch(
            &mut pending_batch,
            &mut retained_byte_budget,
            reference,
            &flush_ctx,
            ensure_pass2_pool(
                &mut pool,
                &mut pool_build_failed,
                effective_threads,
                worker_stack,
            ),
            effective_threads,
            &mut windows_sunk,
            &mut windows_refined,
            &mut deduped_events,
            &mut polya_marks,
            &mut any_window_paired_reads,
            sv_caps,
        )?;
        stats.wave_b_flushes = stats.wave_b_flushes.saturating_add(1);
    }

    let has_paired_reads = graph.has_paired_reads() || any_window_paired_reads;
    let mut accepted_events: Vec<PendingBndEvent> =
        deduped_events.into_values().map(|(_, ev)| ev).collect();
    suppress_dp_zero_multichr_shadow_bnds(&mut accepted_events);
    let mei_rescued = collapse_templated_mei_shadow_bnds(
        graph,
        &mut accepted_events,
        &polya_marks,
        existing_local_sv_positions,
        &normalized_bed,
        unrestricted_bed,
        is_somatic,
        contigs,
        config.sv_tracks.as_deref(),
        config,
    );
    suppress_subordinate_low_mq_shadow_bnds(&mut accepted_events, is_somatic);
    suppress_pe_low_mq_low_dp_bnds(&mut accepted_events, has_paired_reads);
    suppress_single_sample_pe_low_conf_bnds(&mut accepted_events, is_somatic, has_paired_reads);

    let bnd_pairs: Vec<Pass2BndPair> = accepted_events
        .into_iter()
        .enumerate()
        .map(|(i, ev)| ev.into_pair(i.saturating_add(1)))
        .collect();

    let rescued_ins = rescue_eof_unplaced_oea_insertions(
        graph,
        tumor_bam_spec,
        normal_bam_spec,
        is_somatic,
        contigs,
        fasta_contigs.as_ref(),
        &normalized_bed,
        unrestricted_bed,
        existing_local_sv_positions,
        mei_rescued,
        reference,
        &sink_cfg,
        ensure_pass2_pool(
            &mut pool,
            &mut pool_build_failed,
            effective_threads,
            worker_stack,
        ),
        effective_threads,
        max_retained_bytes,
        config,
        &mut windows_sunk,
        &mut windows_refined,
        sv_caps,
    )?;

    if !config.reference.is_empty() {
        *reference = Reference::new();
    }

    Ok((
        Pass2Output {
            bnd_pairs,
            rescued_ins,
            windows_sunk,
            windows_refined,
        },
        stats,
    ))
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
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    reference: &mut Reference,
    config: &Config,
) -> Result<Pass2Output, VardictError> {
    run_pass2_single_with_caps(
        graph,
        bam_spec,
        contigs,
        bed_intervals,
        existing_local_sv_positions,
        reference,
        config,
        None,
    )
}

/// Crate-internal counterpart to [`run_pass2_single`] recording Pass 2 cap telemetry.
pub(crate) fn run_pass2_single_with_caps(
    graph: &GlobalSvGraph,
    bam_spec: &str,
    contigs: &ContigTable,
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    reference: &mut Reference,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
) -> Result<Pass2Output, VardictError> {
    run_pass2_internal_with_caps(
        graph,
        bam_spec,
        "",
        false,
        contigs,
        bed_intervals,
        existing_local_sv_positions,
        reference,
        MAX_PASS2_RETAINED_READ_BYTES,
        config,
        sv_caps,
    )
    .map(|(out, _)| out)
}

/// Runs paired Tumor+Normal somatic Pass 2 single-contig-pinned Wave A + Wave B `BND` refinement
/// (with matched-normal germline veto and atomic paired `FILTER`) and (when
/// `config.sv_mode == SvMode::Full`) bounded EOF `*` unplaced-OEA `<INS>` rescue.
///
/// # Errors
/// Returns [`VardictError`] if alignment, CRAM/BAM index, or reference FASTA I/O fails.
pub fn run_pass2_somatic(
    graph: &GlobalSvGraph,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    contigs: &ContigTable,
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    reference: &mut Reference,
    config: &Config,
) -> Result<Pass2Output, VardictError> {
    run_pass2_somatic_with_caps(
        graph,
        tumor_bam_spec,
        normal_bam_spec,
        contigs,
        bed_intervals,
        existing_local_sv_positions,
        reference,
        config,
        None,
    )
}

/// Crate-internal counterpart to [`run_pass2_somatic`] recording Pass 2 cap telemetry.
pub(crate) fn run_pass2_somatic_with_caps(
    graph: &GlobalSvGraph,
    tumor_bam_spec: &str,
    normal_bam_spec: &str,
    contigs: &ContigTable,
    bed_intervals: &BTreeMap<u32, Vec<(u32, u32)>>,
    existing_local_sv_positions: &BTreeMap<u32, Vec<ExistingLocalSv>>,
    reference: &mut Reference,
    config: &Config,
    sv_caps: Option<&SvCapTelemetry>,
) -> Result<Pass2Output, VardictError> {
    run_pass2_internal_with_caps(
        graph,
        tumor_bam_spec,
        normal_bam_spec,
        true,
        contigs,
        bed_intervals,
        existing_local_sv_positions,
        reference,
        MAX_PASS2_RETAINED_READ_BYTES,
        config,
        sv_caps,
    )
    .map(|(out, _)| out)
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
                platform: None,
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
    /// tandem duplication excerpted with `0` `SA:Z:` split reads):
    /// 1. `5` high-MAPQ (`51..60`) single-strand DP pairs + `0` Normal DP -> emitted with `imprecise == true`, `STATUS = LikelySomatic`;
    /// 2. `4` single-strand DP pairs (`<= 4`) and `3` DP pairs -> rejected;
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

        // 5 verbatim `151M`/`124M` discordant `-+` (`MinusPlus`) read pairs from `C03-D1_HG008_T_195x.cram`:
        let five_dp_pairs: Vec<(TestReadSpec, TestReadSpec)> = vec![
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
            (
                TestReadSpec {
                    qname: "A00433:815:HM22JDSX7:2:1172:10348:16626",
                    flags: 81,
                    rname: Some("chr19"),
                    pos1: Some(map_bp1(11_196_219)),
                    mapq: Some(60),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp2(11_218_862)),
                    tlen: 2436,
                    seq: b"TAGCTAATTCTGTATTTTTAGTAGAGATGGTGTTTCTCCATGTTGGTCAGGCTGGTCTCGAACTCCTGACCTCAGGTGATCCGCCCGCCTTGGCCTCCCAAAGTGCTGGGATTACAGGCATGAGCCACTGCACCCAGCCTAACATCAACTC",
                    qual: b"FFF:FFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                    sa: None,
                    mc: Some("151M"),
                    mq: None,
                },
                TestReadSpec {
                    qname: "A00433:815:HM22JDSX7:2:1172:10348:16626",
                    flags: 161,
                    rname: Some("chr19"),
                    pos1: Some(map_bp2(11_218_862)),
                    mapq: Some(60),
                    cigar: "151M",
                    rnext: Some("="),
                    pnext1: Some(map_bp1(11_196_219)),
                    tlen: -2436,
                    seq: b"AAAAAAAAATCACTTTTTTTTTTTTTTTTTTTTTTGAGGCGGAGTCTCACTCTGTTGCCCAGGCTGGAGTGCAGTAGAATGATCCTGGCTCACCACAACATCCGCCTCCCAGGTTCGAGTGATTCACCTGCCTAAGCCACCCAAGTAGCTG",
                    qual: b"FFFFFFFF,FFF,FFFFFFFFFFFFFFFFFFFFFF,FF:FFF:,F,,:F,,,F,FFF:FF:,F,,,:,FFFF,FF,:FFFFF:F,,F,F:F,F,FFFFF,FFFFFF:,:,,FFF::,:FFF:FF:,F,FFF,F,:,FF,:FF:,:,F,F:F",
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

        // 1. 5 DP pairs + clean Normal -> emitted as `imprecise == true`:
        let all_five: Vec<TestReadSpec> = five_dp_pairs
            .iter()
            .flat_map(|(a, b)| [a.clone(), b.clone()])
            .collect();
        let t5_bam = dir.path().join("t5.bam");
        let n_empty_bam = dir.path().join("n_empty.bam");
        write_indexed_bam(&t5_bam, contigs_raw, all_five.clone());
        write_indexed_bam(&n_empty_bam, contigs_raw, Vec::new());

        let mut g5 = GlobalSvGraph::new();
        let mut sk5 = TileSvSketch::new(0, Pos1(1), Pos1(chr19_seq.len() as u32));
        for r in &all_five {
            sk5.observe_record(&r.to_sam_record(), true, false, false, |_| Some(0));
        }
        g5.merge_tile_sketch(sk5);

        let out5 = run_pass2_somatic(
            &g5,
            t5_bam.to_str().unwrap(),
            n_empty_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(out5.bnd_pairs.len(), 1);
        let p = &out5.bnd_pairs[0];
        assert!(p.bp1.imprecise && p.bp2.imprecise);
        assert_eq!(p.bp1.orient, BndOrientation::MinusPlus);
        assert_eq!(p.bp2.orient, BndOrientation::PlusMinus);
        assert_eq!(p.bp1.sr, 0);
        assert_eq!(p.bp1.sp, 5);
        assert_eq!(p.bp1.vd, 5);
        assert_eq!(p.bp1.status, "LikelySomatic");

        // 2a. Only 4 single-strand DP pairs (`<= 4`, admitted by Pass 1) -> rejected by single-strand `IMPRECISE` gate!
        let only_four: Vec<TestReadSpec> = five_dp_pairs[..4]
            .iter()
            .flat_map(|(a, b)| [a.clone(), b.clone()])
            .collect();
        let t4_bam = dir.path().join("t4.bam");
        write_indexed_bam(&t4_bam, contigs_raw, only_four.clone());
        let mut g4 = GlobalSvGraph::new();
        let mut sk4 = TileSvSketch::new(0, Pos1(1), Pos1(chr19_seq.len() as u32));
        for r in &only_four {
            sk4.observe_record(&r.to_sam_record(), true, false, false, |_| Some(0));
        }
        g4.merge_tile_sketch(sk4);
        assert_eq!(g4.finalize_clusters(&BTreeMap::new()).len(), 1);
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
        assert!(
            out4.bnd_pairs.is_empty(),
            "single-strand DP=4 must fail MIN_SINGLE_STRAND_IMPRECISE_DP_SUPPORT=5 gate"
        );

        // 2b. Only 3 DP pairs (`< 4`, admitted by Pass 1 `tumor_dp >= 3`!) -> rejected in Pass 2!
        let only_three: Vec<TestReadSpec> = five_dp_pairs[..3]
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

        // 3a. Asymmetric somatic anchor-repeat (`mq1 = 60 >= 30, mq2 = 3, N = 0, bidir R1+R2` as in `SV_205`) -> rescued:
        let mut low_mq2_specs = all_five.clone();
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
        assert_eq!(
            out_low.bnd_pairs.len(),
            1,
            "somatic anchor MAPQ=60 (>=30), repeat partner MAPQ=3, N=0, bidir R1+R2 must be rescued as PASS"
        );
        assert_eq!(out_low.bnd_pairs[0].bp1.filter, "PASS");

        // 3b. Single-sample or sub-30 anchor MAPQ (`mq1 = 22 < 30, mq2 = 3`) -> rejected by Pass 2 DP-only gate:
        let out_low_single = run_pass2_single(
            &g_low,
            t_low_mq2_bam.to_str().unwrap(),
            &contig_table,
            &bed_bp1_only,
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert!(
            out_low_single.bnd_pairs.is_empty(),
            "single-sample mode must still reject off-BED mate MAPQ=3 (< 20.0)"
        );
        let mut sub30_specs = low_mq2_specs;
        for s in &mut sub30_specs {
            if s.pos1.unwrap() <= 1_000 {
                s.mapq = Some(22);
            }
        }
        let t_sub30_bam = dir.path().join("t_sub30.bam");
        write_indexed_bam(&t_sub30_bam, contigs_raw, sub30_specs.clone());
        let mut g_sub30 = GlobalSvGraph::new();
        let mut sk_sub30 = TileSvSketch::new(0, Pos1(1), Pos1(500));
        for r in &sub30_specs {
            sk_sub30.observe_record(&r.to_sam_record(), true, false, false, |_| Some(0));
        }
        g_sub30.merge_tile_sketch(sk_sub30);
        let out_sub30 = run_pass2_somatic(
            &g_sub30,
            t_sub30_bam.to_str().unwrap(),
            n_empty_bam.to_str().unwrap(),
            &contig_table,
            &bed_bp1_only,
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert!(
            out_sub30.bnd_pairs.is_empty(),
            "somatic max(mq1, mq2) = 22 (< 30.0) must be rejected"
        );

        // 4. `normal_dp == 1` in somatic mode rejects DP-only `IMPRECISE`:
        let one_normal_dp = vec![five_dp_pairs[0].0.clone(), five_dp_pairs[0].1.clone()];
        let n_one_bam = dir.path().join("n_one.bam");
        write_indexed_bam(&n_one_bam, contigs_raw, one_normal_dp);
        let out_n1 = run_pass2_somatic(
            &g5,
            t5_bam.to_str().unwrap(),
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

        // 3. `±128 bp` deduplication against `existing_local_sv_positions` (`is_pass && InsDupLike`):
        let mk_existing_ins = |p: u32, kind: LocalSvKind, is_pass: bool| ExistingLocalSv {
            pos: Pos1(p),
            end_pos: Pos1(p),
            sv_len_abs: 75,
            kind,
            is_pass,
            is_somatic_status: false,
        };
        let mut near_128 = BTreeMap::new();
        near_128.insert(
            0u32,
            vec![mk_existing_ins(
                ins.pos.0 + OEA_LOCAL_SV_DEDUP_RADIUS_BP,
                LocalSvKind::InsDupLike,
                true,
            )],
        );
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

        // Non-`PASS` or `DelLike`/`Inv` local SVs at the exact same position must NOT suppress rescued `<INS>`:
        let mut near_non_ins_or_filtered = BTreeMap::new();
        near_non_ins_or_filtered.insert(
            0u32,
            vec![
                mk_existing_ins(ins.pos.0, LocalSvKind::InsDupLike, false),
                mk_existing_ins(ins.pos.0, LocalSvKind::DelLike, true),
                mk_existing_ins(ins.pos.0, LocalSvKind::Inv, true),
            ],
        );
        let out_not_shadowed = run_pass2_single(
            &graph,
            flt3_cram.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &near_non_ins_or_filtered,
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert_eq!(out_not_shadowed.rescued_ins.len(), 1);

        let mut far_129 = BTreeMap::new();
        far_129.insert(
            0u32,
            vec![mk_existing_ins(
                ins.pos.0 + OEA_LOCAL_SV_DEDUP_RADIUS_BP + 1,
                LocalSvKind::InsDupLike,
                true,
            )],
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
        let ins_pos = out_kept.rescued_ins[0].pos;
        assert_eq!(out_kept.rescued_ins.len(), 1);

        // Exon-edge BED `[1, ins_pos.0 + 4]` containing assembled `ev.pos` while excluding
        // `locus.pos_est` (in the flanking downstream intron) still rescues the `+75 bp` ITD via
        // `[window_start, window_end]` overlap pre-filtering:
        let locus_0 = graph.collect_oea_ins_loci()[0];
        let exon_hi = locus_0.window_start.0.max(ins_pos.0) + 4;
        assert!(
            locus_0.pos_est.0 > exon_hi,
            "expected locus_0.pos_est {:?} > exon_hi ({exon_hi})",
            locus_0.pos_est,
        );
        let mut exon_edge_bed = BTreeMap::new();
        exon_edge_bed.insert(0u32, vec![(1, exon_hi)]);
        let out_exon_edge = run_pass2_single(
            &graph,
            flt3_cram.to_str().unwrap(),
            &contig_table,
            &exon_edge_bed,
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert_eq!(out_exon_edge.rescued_ins.len(), 1);
        assert_eq!(out_exon_edge.rescued_ins[0].pos, ins_pos);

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

    /// Real-data provenance (`scratch/m0/m0_bnd_ont.json` `HG008 SV_1` & `C08-D3` `SRR15006370` WT):
    /// Verifies zero-starvation Pass 2 streaming (`MAX_PASS2_SCAN_READS = 16,384` + focused fallback
    /// `[bp_est - search_rad, bp_est + search_rad]` when truncated before `bp_est + 16`):
    /// 1. With `450` upstream reads (`> 256` old head cap) before `bp_est = 905` plus `180x` spanning
    ///    depth in Tumor & Normal, `HG008 SV_1` refines precisely (`imprecise == false`, `StrongSomatic`,
    ///    `normal_dp == 180`), and a `101M13S` DP->SR promoted molecule is NOT double-counted (`vd == sr + sp == 4`);
    /// 2. When `scan_cap = 300` truncates the primary scan inside the `450` upstream reads (`last_aln_start < bp_est + 16`),
    ///    the focused fallback scan recovers `refined_pos == Pos1(905)`, all split reads, and all `180` spanning reads;
    /// 3. At `2,600x` amplicon depth (`450` upstream + `2,598` spanning wildtype + `2`-read chimera,
    ///    true `AF = 2 / 2600 = 0.00077 < 0.01`), `FILTER` is stamped `"f0.01"` instead of starving to `DP=2;AF=1;PASS`.
    #[test]
    fn deep_window_zero_starvation_2600x_f001_chimera_filter_fallback_and_dp_to_sr_reconciliation()
    {
        let dir = tempfile::tempdir().unwrap();

        // Build `1,005 bp` real-sequence contigs (`804 bp` distinct GIABv3 prefix + `201 bp` SV_1 slice, `bp = 905`):
        let chr1_ext = [
            HG008_SV26_CHR3_201,
            HG008_SV8_CHR2_BP1_201,
            HG008_SV54_CHR6_201,
            HG008_SV136_CHR18_201,
            HG008_SV1_CHR1_201,
        ]
        .concat();
        let chr5_ext = [
            HG008_SV26_CHR11_201,
            HG008_SV8_CHR2_BP2_201,
            HG008_SV54_CHR11_201,
            HG008_SV136_CHR20_201,
            HG008_SV1_CHR5_201,
        ]
        .concat();
        let contigs_raw: &[(&'static str, &[u8])] = &[("chr1", &chr1_ext), ("chr5", &chr5_ext)];
        let fa_path = dir.path().join("hg008_deep.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table = contig_table_from_slice(&[
            ("chr1".to_string(), chr1_ext.len() as u32),
            ("chr5".to_string(), chr5_ext.len() as u32),
        ]);
        let tid_of = |c: &str| match c {
            "chr1" => Some(0),
            "chr5" => Some(1),
            _ => None,
        };

        let qual_151: &'static [u8] = b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFF:,FF:FFFF:FFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF";

        let sr1 = TestReadSpec {
            qname: "A00433:815:HM22JDSX7:2:1367:14425:29982",
            flags: 147,
            rname: Some("chr1"),
            pos1: Some(821),
            mapq: Some(60),
            cigar: "85M66S",
            rnext: Some("chr1"),
            pnext1: Some(805),
            tlen: -101,
            seq: b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
            qual: b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            sa: Some("chr5,840,+,66M85S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        let sr1_supp = TestReadSpec {
            qname: "A00433:815:HM22JDSX7:2:1367:14425:29982",
            flags: 2179,
            rname: Some("chr5"),
            pos1: Some(840),
            mapq: Some(60),
            cigar: "66M85H",
            rnext: Some("chr1"),
            pnext1: Some(805),
            tlen: 0,
            seq: b"TTCCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAAT",
            qual: b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F",
            sa: Some("chr1,821,-,85M66S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        let sr2 = TestReadSpec {
            qname: "A00900:594:HJVHNDSX7:1:1106:20491:3474",
            flags: 129,
            rname: Some("chr1"),
            pos1: Some(819),
            mapq: Some(60),
            cigar: "87M64S",
            rnext: Some("chr5"),
            pnext1: Some(805),
            tlen: 0,
            seq: b"ACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGG",
            qual: b"FFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:F:FF:FFFF:FFF:F,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFF:F,FFF:F:FF:FFF:F",
            sa: Some("chr5,842,-,64M87S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        let sr2_supp = TestReadSpec {
            qname: "A00900:594:HJVHNDSX7:1:1106:20491:3474",
            flags: 2193,
            rname: Some("chr5"),
            pos1: Some(842),
            mapq: Some(60),
            cigar: "64M87H",
            rnext: Some("chr5"),
            pnext1: Some(805),
            tlen: -101,
            seq: b"CCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAAT",
            qual: b"F:FFF:FF:F:FFF,F:FFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFF,",
            sa: Some("chr1,819,+,87M64S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        // Verbatim SV_1 discordant pair WITH a 13-bp junction soft-clip (`101M13S`) and NO `SA:Z:` tag
        // (counted as `DP` in Pass 1, promoted to `SR` by haplotype scoring in Pass 2!):
        let dp_promoted_r1 = TestReadSpec {
            qname: "A00593:751:HVWWFDSX7:2:1352:30743:27461",
            flags: 65,
            rname: Some("chr1"),
            pos1: Some(805),
            mapq: Some(60),
            cigar: "101M13S",
            rnext: Some("chr5"),
            pnext1: Some(805),
            tlen: 0,
            seq: &b"CTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTAT"[37..151],
            qual: &b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"[37..151],
            sa: None,
            mc: Some("100M"),
            mq: Some(60),
        };
        let dp_pure_r1 = TestReadSpec {
            qname: "A00433:815:HM22JDSX7:2:2443:14172:1611",
            flags: 65,
            rname: Some("chr1"),
            pos1: Some(805),
            mapq: Some(60),
            cigar: "100M",
            rnext: Some("chr5"),
            pnext1: Some(805),
            tlen: 0,
            seq: &HG008_SV1_CHR1_201[0..100],
            qual: &qual_151[0..100],
            sa: None,
            mc: Some("100M"),
            mq: Some(60),
        };

        let mut upstream_450: Vec<TestReadSpec> = Vec::with_capacity(900);
        for idx in 0..450u32 {
            let up_pos = 305 + (idx % 140);
            let s1: &'static [u8] = Box::leak(
                chr1_ext[(up_pos as usize - 1)..(up_pos as usize - 1 + 151)]
                    .to_vec()
                    .into_boxed_slice(),
            );
            let s5: &'static [u8] = Box::leak(
                chr5_ext[(up_pos as usize - 1)..(up_pos as usize - 1 + 151)]
                    .to_vec()
                    .into_boxed_slice(),
            );
            upstream_450.push(TestReadSpec {
                qname: Box::leak(format!("UP_CHR1_{idx}").into_boxed_str()),
                flags: 99,
                rname: Some("chr1"),
                pos1: Some(up_pos),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(up_pos),
                tlen: 151,
                seq: s1,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
            upstream_450.push(TestReadSpec {
                qname: Box::leak(format!("UP_CHR5_{idx}").into_boxed_str()),
                flags: 99,
                rname: Some("chr5"),
                pos1: Some(up_pos),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(up_pos),
                tlen: 151,
                seq: s5,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
        }

        let span_c1_seq: &'static [u8] =
            Box::leak(HG008_SV1_CHR1_201[0..151].to_vec().into_boxed_slice());
        let span_c5_seq: &'static [u8] =
            Box::leak(HG008_SV1_CHR5_201[0..151].to_vec().into_boxed_slice());

        // 1. Somatic `180x` spanning + `450` upstream reads + DP->SR promotion reconciliation:
        let mut tumor_180 = upstream_450.clone();
        let mut extra_srs = Vec::new();
        for extra_idx in 0..3u8 {
            let mut s = sr1.clone();
            s.qname = Box::leak(format!("SV1_EXTRA_SR_{extra_idx}").into_boxed_str());
            extra_srs.push(s);
        }
        tumor_180.extend([
            sr1.clone(),
            sr1_supp.clone(),
            sr2.clone(),
            sr2_supp.clone(),
            dp_promoted_r1,
            dp_pure_r1,
        ]);
        tumor_180.extend(extra_srs);
        let mut normal_180 = upstream_450.clone();
        for idx in 0..180u32 {
            let flags = if idx % 2 == 0 { 99 } else { 147 };
            tumor_180.push(TestReadSpec {
                qname: Box::leak(format!("T_SPAN_C1_{idx}").into_boxed_str()),
                flags,
                rname: Some("chr1"),
                pos1: Some(805),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(805),
                tlen: 151,
                seq: span_c1_seq,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
            tumor_180.push(TestReadSpec {
                qname: Box::leak(format!("T_SPAN_C5_{idx}").into_boxed_str()),
                flags,
                rname: Some("chr5"),
                pos1: Some(805),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(805),
                tlen: 151,
                seq: span_c5_seq,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
            normal_180.push(TestReadSpec {
                qname: Box::leak(format!("N_SPAN_C1_{idx}").into_boxed_str()),
                flags,
                rname: Some("chr1"),
                pos1: Some(805),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(805),
                tlen: 151,
                seq: span_c1_seq,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
            normal_180.push(TestReadSpec {
                qname: Box::leak(format!("N_SPAN_C5_{idx}").into_boxed_str()),
                flags,
                rname: Some("chr5"),
                pos1: Some(805),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(805),
                tlen: 151,
                seq: span_c5_seq,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
        }

        let t180_bam = dir.path().join("t_deep180.bam");
        let n180_bam = dir.path().join("n_deep180.bam");
        write_indexed_bam(&t180_bam, contigs_raw, tumor_180.clone());
        write_indexed_bam(&n180_bam, contigs_raw, normal_180);

        let mut g180 = GlobalSvGraph::new();
        for (tid, &(cn, cs)) in contigs_raw.iter().enumerate() {
            let mut sk = TileSvSketch::new(tid as u32, Pos1(1), Pos1(cs.len() as u32));
            for r in &tumor_180 {
                if r.rname == Some(cn) {
                    sk.observe_record(&r.to_sam_record(), true, false, false, tid_of);
                }
            }
            g180.merge_tile_sketch(sk);
        }
        let cands_180 = g180.finalize_clusters(&BTreeMap::new());
        assert_eq!(cands_180.len(), 1);
        assert_eq!(cands_180[0].tumor_sr, 5);
        assert_eq!(cands_180[0].tumor_dp, 2);

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            af_threshold: 0.01,
            af_threshold_raw: Some("0.01".to_string()),
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut ref_cache = Reference::new();
        let som_out = run_pass2_somatic(
            &g180,
            t180_bam.to_str().unwrap(),
            n180_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(som_out.bnd_pairs.len(), 1);
        let p = &som_out.bnd_pairs[0];
        assert!(!p.bp1.imprecise && !p.bp2.imprecise);
        // `dp_promoted_r1` (`101M13S`) promoted from DP -> SR: `sr == 6, sp == 1, vd == 7` (NO double count!):
        assert_eq!(p.bp1.sr, 6);
        assert_eq!(p.bp1.sp, 1);
        assert_eq!(p.bp1.vd, 7);
        assert_eq!(p.bp1.alt_fwd + p.bp1.alt_rev, p.bp1.vd);
        assert_eq!(p.bp1.ref_fwd + p.bp1.ref_rev, 180);
        assert!(p.bp1.dp >= 187);
        assert_eq!(p.bp1.normal_dp, 180);
        assert_eq!(p.bp1.normal_vd, 0);
        assert_eq!(p.bp1.status, "StrongSomatic");
        assert!(p.bp1.is_pass());

        // 2. Directly exercise focused fallback query when `scan_cap = 300` truncates inside the 450
        //    upstream reads (`last_aln_start < 905 + 16`):
        let fb_ev1 = stream_and_analyze_side_window(
            true,
            &cands_180[0],
            "chr1",
            "chr5",
            Pos1(305),
            Pos1(1_005),
            chr1_ext[304..].to_vec(),
            Pos1(305),
            t180_bam.to_str().unwrap(),
            n180_bam.to_str().unwrap(),
            true,
            1_000,
            1_000,
            300,
            MAX_PASS2_RETAINED_READ_BYTES,
            &cfg,
        )
        .unwrap();
        assert_eq!(fb_ev1.refined_pos, Pos1(905));
        assert!(fb_ev1.approx_bytes() <= MAX_PASS2_RETAINED_READ_BYTES);
        let (_, fb_t_rf, fb_t_rr, _, _) = summarize_pileup_at_pos(
            &fb_ev1.tumor_pileup_obs,
            &fb_ev1.tumor_frags,
            None,
            true,
            fb_ev1.refined_pos,
            true,
            DEFAULT_MISSING_PHRED,
        );
        let (fb_n_dp, _, _, _, _) = summarize_pileup_at_pos(
            &fb_ev1.normal_pileup_obs,
            &fb_ev1.normal_frags,
            None,
            true,
            fb_ev1.refined_pos,
            true,
            0.0,
        );
        assert_eq!(fb_t_rf + fb_t_rr, 180);
        assert_eq!(fb_n_dp, 180);
        assert!(fb_ev1.retained_reads.len() <= MAX_PASS2_WINDOW_READS * 2);
        assert!(fb_ev1.retained_reads.iter().any(|r| r.sa_matched));

        // 3. `2,600x` amplicon (`450` upstream + `2,598` spanning wildtype + `2`-read chimera -> `DP = 2,600`, `VD = 2`):
        //    True `AF = 2 / 2600 = 0.00077 < 0.01` -> MUST be filtered with `"f0.01"`!
        let mut chimera_2600 = upstream_450;
        chimera_2600.extend([sr1, sr1_supp, sr2, sr2_supp]);
        for idx in 0..2_598u32 {
            let flags = if idx % 2 == 0 { 99 } else { 147 };
            chimera_2600.push(TestReadSpec {
                qname: Box::leak(format!("WT2600_C1_{idx}").into_boxed_str()),
                flags,
                rname: Some("chr1"),
                pos1: Some(805),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(805),
                tlen: 151,
                seq: span_c1_seq,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
            chimera_2600.push(TestReadSpec {
                qname: Box::leak(format!("WT2600_C5_{idx}").into_boxed_str()),
                flags,
                rname: Some("chr5"),
                pos1: Some(805),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(805),
                tlen: 151,
                seq: span_c5_seq,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
        }
        let c2600_bam = dir.path().join("chimera_2600x.bam");
        write_indexed_bam(&c2600_bam, contigs_raw, chimera_2600.clone());
        let mut g2600 = GlobalSvGraph::new();
        for (tid, &(cn, cs)) in contigs_raw.iter().enumerate() {
            let mut sk = TileSvSketch::new(tid as u32, Pos1(1), Pos1(cs.len() as u32));
            for r in &[
                &chimera_2600[900],
                &chimera_2600[901],
                &chimera_2600[902],
                &chimera_2600[903],
            ] {
                if r.rname == Some(cn) {
                    sk.observe_record(&r.to_sam_record(), true, false, false, tid_of);
                }
            }
            g2600.merge_tile_sketch(sk);
        }
        let out_2600 = run_pass2_single(
            &g2600,
            c2600_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(out_2600.bnd_pairs.len(), 1);
        let p2600 = &out_2600.bnd_pairs[0];
        assert_eq!(p2600.bp1.vd, 2);
        assert_eq!(p2600.bp1.dp, 2_600);
        assert_eq!(p2600.bp2.dp, 2_600);
        assert_eq!(p2600.bp1.filter, "f0.01");
        assert_eq!(p2600.bp2.filter, "f0.01");
        assert!(!p2600.bp1.is_pass());
    }

    /// Real-data provenance (`HG008` GIABv3 contigs & `C12-D3` long-insert geometry):
    /// Exercises `sv_pass2` internal helpers and edge branches:
    /// - `match_record_dp_to_cluster` long-insert `max_normal_tlen` intra-chr `PlusMinus` filtering & RF overlap rejection;
    /// - `extract_mate_arm_for_tail_match` across all 4 orientations + invalid/out-of-bounds guards;
    /// - `resolve_tail_against_mate_ref` microhomology shift & non-templated junction insertion (`L` & `R`);
    /// - `evaluate_and_build_bnd_event` Side-2-only RC tail resolution, intra-chr canonical `swap_pair`, and Pass-1 distant-edge reconciliation;
    /// - `write_perl_float_str` scientific notation & `compute_atomic_vcf_filter` strict somatic `MAF0.05`/`P0.05`/`P1e-05`/`Q`/`q`/`d`/`v`/`f`.
    #[test]
    fn c12_d3_pass2_dp_matching_tail_resolution_swap_pair_and_vcf_filter_branches() {
        // 1. `write_perl_float_str` formatting across 0, NaN, negative, fixed-point, and scientific notation:
        let fmt_pf = |v: f64| -> String {
            let mut s = String::new();
            write_perl_float_str(&mut s, v);
            s
        };
        assert_eq!(fmt_pf(0.0), "0");
        assert_eq!(fmt_pf(f64::NAN), "0");
        assert_eq!(fmt_pf(-0.25), "-0.25");
        assert_eq!(fmt_pf(12.0), "12");
        assert_eq!(fmt_pf(0.0125), "0.0125");
        assert_eq!(fmt_pf(1e-6), "1e-06");
        assert_eq!(fmt_pf(2.5e-5), "2.5e-05");
        assert_eq!(fmt_pf(1.5e16), "1.5e+16");

        // 2. `compute_atomic_vcf_filter` strict somatic (`MAF0.05`, `P0.05`, custom `P1e-05`, `Q`, `q`, `d`, `v`, `f`)
        //    and single-sample `af >= 0.8` `Q` exemption + `resolve_af_threshold` branches:
        let mut strict_cfg = Config {
            vcf_paired_strict: true,
            vcf_min_depth: Some(VcfThreshold::with_raw(10, "10".to_string())),
            vcf_min_vd: Some(VcfThreshold::with_raw(4, "4".to_string())),
            vcf_af: Some(VcfThreshold::with_raw(0.05, "0.05".to_string())),
            vcf_qmean: Some(VcfThreshold::with_raw(25.0, "25".to_string())),
            vcf_mapq: Some(VcfThreshold::with_raw(30.0, "30".to_string())),
            vcf_pval: 0.05,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let weak_somatic = FilterInputMetrics {
            dp: 6,
            vd: 2,
            af: 0.02,
            mean_qual: 18.0,
            mean_mapq: 15.0,
            normal_dp: 20,
            normal_vd: 4,
            normal_af: 0.20,
        };
        let filt_somatic =
            compute_atomic_vcf_filter(weak_somatic, None, "Germline", true, &strict_cfg);
        assert_eq!(filt_somatic, "d10;v4;f0.05;q25;Q30;MAF0.05;P0.05");

        strict_cfg.vcf_pval = 1e-5;
        strict_cfg.vcf_pval_raw = None;
        let filt_sci_p =
            compute_atomic_vcf_filter(weak_somatic, None, "LikelySomatic", true, &strict_cfg);
        assert!(filt_sci_p.ends_with(";P1e-05"), "got {filt_sci_p}");

        strict_cfg.vcf_pval_raw = Some("1e-05".to_string());
        let filt_raw_p =
            compute_atomic_vcf_filter(weak_somatic, None, "LikelySomatic", true, &strict_cfg);
        assert!(filt_raw_p.ends_with(";P1e-05"), "got {filt_raw_p}");

        // Single-sample high-AF (`af = 0.90 >= 0.8`) exempts `Q` (`MAPQ < min_mapq`) while `af = 0.50` triggers `Q`:
        let single_cfg = Config {
            af_threshold: -1.0, // fallback `0.02`
            vcf_mapq: Some(VcfThreshold::new(20.0)),
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let hi_af_low_mq = FilterInputMetrics {
            dp: 10,
            vd: 9,
            af: 0.90,
            mean_qual: 30.0,
            mean_mapq: 5.0,
            normal_dp: 0,
            normal_vd: 0,
            normal_af: 0.0,
        };
        assert_eq!(
            compute_atomic_vcf_filter(hi_af_low_mq, None, "", false, &single_cfg),
            "PASS"
        );
        let mid_af_low_mq = FilterInputMetrics {
            vd: 5,
            af: 0.50,
            ..hi_af_low_mq
        };
        assert_eq!(
            compute_atomic_vcf_filter(mid_af_low_mq, None, "", false, &single_cfg),
            "Q20"
        );

        // 3. `match_record_dp_to_cluster` with `C12-D3` long-insert `max_normal_tlen = 3_800`:
        let cand_pm = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(10_150),
            tid2: 0,
            bp2_est: Pos1(12_600),
            orient: BndOrientation::PlusMinus,
            tumor_sr: 2,
            tumor_dp: 0,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let base_rec = TestReadSpec {
            qname: "C12D3_DP_TEST",
            flags: 97, // paired (1) + mate_rev (32) + R1 (64) -> `+-` FR
            rname: Some("chr21"),
            pos1: Some(10_000),
            mapq: Some(60),
            cigar: "151M",
            rnext: Some("="),
            pnext1: Some(12_550),
            tlen: 2_700,
            seq: &HG008_SV1_CHR1_201[0..151],
            qual: &b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"[0..151],
            sa: None,
            mc: Some("151M"),
            mq: Some(60),
        }
        .to_sam_record();
        // `abs_tlen = 2_700 < max_normal_tlen (3_800)` -> REJECTED by `is_discordant_intra_pair`!
        assert!(!match_record_dp_to_cluster(
            &base_rec,
            0,
            Pos1(10_000),
            10_150,
            &cand_pm,
            "chr21",
            "chr21",
            1_000,
            3_800,
        ));
        // When `max_normal_tlen = 2_600`: outer `abs_tlen = 2_700 >= 2_600` (even though inner gap
        // `p2 - p1 = 12_550 - 10_150 = 2_400 < 2_600`!) -> ACCEPTED!
        assert!(match_record_dp_to_cluster(
            &base_rec,
            0,
            Pos1(10_000),
            10_150,
            &cand_pm,
            "chr21",
            "chr21",
            1_000,
            2_600,
        ));
        // Under short-insert `max_normal_tlen = 1_000`, `abs_tlen = 2_700 >= 1_000` -> ACCEPTED!
        assert!(match_record_dp_to_cluster(
            &base_rec,
            0,
            Pos1(10_000),
            10_150,
            &cand_pm,
            "chr21",
            "chr21",
            1_000,
            1_000,
        ));
        // Unpaired / supplementary / unknown mate contig rejected:
        let mut supp_rec = base_rec.clone();
        supp_rec.flags |= SAM_FLAG_SUPPLEMENTARY;
        assert!(!match_record_dp_to_cluster(
            &supp_rec,
            0,
            Pos1(10_000),
            10_150,
            &cand_pm,
            "chr21",
            "chr21",
            1_000,
            1_000,
        ));
        let mut unk_mate = base_rec;
        unk_mate.mate_reference_name = Some("chrUn".to_string());
        assert!(!match_record_dp_to_cluster(
            &unk_mate,
            0,
            Pos1(10_000),
            10_150,
            &cand_pm,
            "chr21",
            "chr21",
            1_000,
            1_000,
        ));

        // 4. `extract_mate_arm_for_tail_match` across all 4 orientations + invalid/out-of-bounds,
        //    and `resolve_tail_against_mate_ref` microhomology shift + non-templated junction insertions:
        let mate_ref = HG008_SV26_CHR11_201;
        // Out-of-bounds & invalid orientation triple:
        assert_eq!(
            extract_mate_arm_for_tail_match(true, false, true, mate_ref, Pos1(10), Pos1(5), 24),
            None
        );
        assert_eq!(
            extract_mate_arm_for_tail_match(true, false, true, mate_ref, Pos1(1), Pos1(500), 24),
            None
        );
        assert_eq!(
            extract_mate_arm_for_tail_match(true, true, true, mate_ref, Pos1(1), Pos1(101), 24),
            None
        );

        // `PlusMinus` (`R -> L`, same): `mate_ref[100..124]`
        let arm_pm =
            extract_mate_arm_for_tail_match(true, false, true, mate_ref, Pos1(1), Pos1(101), 24)
                .unwrap();
        assert_eq!(arm_pm, &mate_ref[100..124]);
        let mut tail_pm = b"TT".to_vec();
        tail_pm.extend_from_slice(&arm_pm);
        let (res_pm_pos, res_pm_ins) = resolve_tail_against_mate_ref(
            &tail_pm,
            true,
            false,
            true,
            mate_ref,
            Pos1(1),
            Pos1(104), // shifted by +3 bp -> resolved back to `101` with `"TT"` insertion!
        )
        .unwrap();
        assert_eq!(res_pm_pos, Pos1(101));
        assert_eq!(res_pm_ins, b"TT");

        // `MinusPlus` (`L -> R`, same): `mate_ref[77..101]`
        let arm_mp =
            extract_mate_arm_for_tail_match(false, true, true, mate_ref, Pos1(1), Pos1(101), 24)
                .unwrap();
        assert_eq!(arm_mp, &mate_ref[77..101]);
        let mut tail_mp = arm_mp.clone();
        tail_mp.extend_from_slice(b"GA");
        let (res_mp_pos, res_mp_ins) = resolve_tail_against_mate_ref(
            &tail_mp,
            false,
            true,
            true,
            mate_ref,
            Pos1(1),
            Pos1(99), // shifted by -2 bp -> resolved back to `101` with `"GA"` insertion!
        )
        .unwrap();
        assert_eq!(res_mp_pos, Pos1(101));
        assert_eq!(res_mp_ins, b"GA");

        // `PlusPlus` (`R -> R`, opp): `revcomp(mate_ref[..=101])`
        let arm_pp =
            extract_mate_arm_for_tail_match(true, true, false, mate_ref, Pos1(1), Pos1(101), 24)
                .unwrap();
        let mut exp_pp = mate_ref[77..101].to_vec();
        reverse_complement(&mut exp_pp);
        assert_eq!(arm_pp, exp_pp);

        // `MinusMinus` (`L -> L`, opp): `revcomp(mate_ref[100..124])`
        let arm_mm =
            extract_mate_arm_for_tail_match(false, false, false, mate_ref, Pos1(1), Pos1(101), 24)
                .unwrap();
        let mut exp_mm = mate_ref[100..124].to_vec();
        reverse_complement(&mut exp_mm);
        assert_eq!(arm_mm, exp_mm);

        // Short tail `< 8 bp` and `10 bp` tail with mismatch rejected:
        assert_eq!(
            resolve_tail_against_mate_ref(
                &arm_pm[..6],
                true,
                false,
                true,
                mate_ref,
                Pos1(1),
                Pos1(101)
            ),
            None
        );
        let mut ten_mm = arm_pm[..10].to_vec();
        ten_mm[4] = if ten_mm[4] == b'A' { b'C' } else { b'A' };
        assert_eq!(
            resolve_tail_against_mate_ref(&ten_mm, true, false, true, mate_ref, Pos1(1), Pos1(101),),
            None
        );

        // 5. `evaluate_and_build_bnd_event` Side-2-only RC tail resolution + intra-chr `swap_pair`
        //    (`bp1 > bp2` after refinement) + distant Pass-1 support reconciliation:
        let intra_seq = [HG008_SV8_CHR2_BP1_201, HG008_SV8_CHR2_BP2_201].concat();
        let mut side2_tail = extract_mate_arm_for_tail_match(
            false,
            false,
            false,
            &intra_seq,
            Pos1(1),
            Pos1(280),
            22,
        )
        .unwrap();
        side2_tail.extend_from_slice(b"CA"); // 2-bp ins on Side 2 (`MinusMinus`) -> RC `"TG"` on Side 1!

        let cand_swap = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(260),
            tid2: 0,
            bp2_est: Pos1(270),
            orient: BndOrientation::MinusMinus,
            tumor_sr: 3,
            tumor_dp: 5,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 58.0,
            mean_mapq2: 59.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let mut t_frags = BTreeMap::new();
        for qh in 1..=4u64 {
            t_frags.insert(
                qh,
                SideFragObs {
                    has_sr: false,
                    has_dp: true,
                    is_rev: true,
                    read_dir_mask: 0b01,
                    mapq: 60,
                    mate_is_rev: Some(true),
                    mate_mapq: Some(60),
                    mean_qual: 36.0,
                    platform: None,
                },
            );
        }
        let mk_wt_pileup =
            |pos: u32, n_fwd: u32, n_rev: u32, q_base: u64| -> Vec<CompactPileupObs> {
                let mut v = Vec::with_capacity((n_fwd + n_rev) as usize);
                for i in 0..n_fwd {
                    v.push(CompactPileupObs {
                        qname_hash: q_base + u64::from(i),
                        aln_start: pos.saturating_sub(50).max(1),
                        aln_end: pos + 50,
                        lead_total: 0,
                        trail_total: 0,
                        mean_qual: 35.0,
                        mapq: 60,
                        is_rev: false,
                        platform: None,
                    });
                }
                for i in 0..n_rev {
                    v.push(CompactPileupObs {
                        qname_hash: q_base + 10_000 + u64::from(i),
                        aln_start: pos.saturating_sub(50).max(1),
                        aln_end: pos + 50,
                        lead_total: 0,
                        trail_total: 0,
                        mean_qual: 35.0,
                        mapq: 60,
                        is_rev: true,
                        platform: None,
                    });
                }
                v
            };
        // `side1` refines `bp1` to `280` (with empty `consensus_tail`), while `side2` has `refined_pos = 270`
        // (`< 280` -> triggers canonical `swap_pair`!) and non-empty `side2_tail`!
        let ev_s1 = SideWindowEvidence {
            refined_pos: Pos1(280),
            ref_seq: intra_seq.clone(),
            ref_start: Pos1(1),
            consensus_tail: Vec::new(),
            tumor_frags: t_frags.clone(),
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: mk_wt_pileup(280, 18, 18, 50_000),
            normal_pileup_obs: mk_wt_pileup(280, 15, 15, 60_000),
            retained_reads: Vec::new(),
        };
        // Also test precise swap_pair by providing 2 chimeric `RetainedJunctionRead`s matching `280 <-> 270`:
        let haps_swap = build_oriented_bnd_haplotypes(
            BndOrientation::MinusMinus,
            &intra_seq,
            Pos1(1),
            Pos1(280),
            &intra_seq,
            Pos1(1),
            Pos1(270),
            b"TG",
        )
        .unwrap();
        let mid_idx = haps_swap.alt_hap_side1.len() / 2;
        let chim_seq = haps_swap.alt_hap_side1[mid_idx.saturating_sub(60)..(mid_idx + 60)].to_vec();
        let chim_qual = vec![b'F'; chim_seq.len()];
        let mut ev_s1_precise = ev_s1;
        for qh in [101u64, 102u64] {
            ev_s1_precise.retained_reads.push(RetainedJunctionRead {
                qname_hash: qh,
                seq: chim_seq.clone().into_boxed_slice(),
                qual_ascii: chim_qual.clone().into_boxed_slice(),
                is_tumor: true,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(280),
                aln_end: Pos1(340),
                clip_on_expected_side: 60,
                sa_matched: true,
            });
        }
        let ev_s2 = SideWindowEvidence {
            refined_pos: Pos1(270),
            ref_seq: intra_seq,
            ref_start: Pos1(1),
            consensus_tail: side2_tail,
            tumor_frags: t_frags,
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: mk_wt_pileup(270, 16, 16, 70_000),
            normal_pileup_obs: mk_wt_pileup(270, 14, 14, 80_000),
            retained_reads: Vec::new(),
        };
        let swapped = evaluate_and_build_bnd_event(
            &cand_swap,
            "chr2",
            "chr2",
            &ev_s1_precise,
            &ev_s2,
            &BTreeMap::new(),
            true,
            true,
            &Config {
                sv_mode: SvMode::Graph,
                compat: COMPAT_OFF,
                ..Config::default()
            },
        )
        .expect("precise intra-chr swapped BND event");
        assert!(
            swapped.bp1.pos <= swapped.bp2.pos,
            "swap_pair must enforce canonical bp1.pos <= bp2.pos: {:?} vs {:?}",
            swapped.bp1.pos,
            swapped.bp2.pos
        );
        // Pass 1 had `tumor_sr = 3, tumor_dp = 5` (`total = 8`), Pass 2 window saw `2` SR + `4` DP = `6`
        // -> reconciled cleanly to `vd == 8 == sr + sp`:
        assert_eq!(swapped.bp1.vd, 8);
        assert_eq!(swapped.bp1.sr + swapped.bp1.sp, 8);
        let pair_swapped = swapped.into_pair(7);
        assert_eq!(pair_swapped.bp1.id, "VRBND_7_1");
        assert_eq!(pair_swapped.bp2.id, "VRBND_7_2");

        // Zero-depth edge helpers & `no_sv` early return:
        let mut zero_bp = pair_swapped.bp1.clone();
        zero_bp.dp = 0;
        zero_bp.normal_dp = 0;
        assert_eq!(zero_bp.af(), 0.0);
        assert_eq!(zero_bp.normal_af(), 0.0);
        assert_eq!(compute_vcf_qual(0, 30.0, true), 0.0);
        assert_eq!(compute_vcf_qual(1, 30.4, true), 30.0);
        assert!(parse_cigar_str_geom("*").is_none());
        assert!(parse_cigar_str_geom("10S5H").is_none());
        assert_eq!(
            parse_cigar_str_geom("5H6S40=2I3D4X10N2P7S3H").map(|g| (
                g.lead_soft,
                g.lead_total,
                g.trail_soft,
                g.trail_total,
                g.q_aln,
                g.r_aln
            )),
            Some((6, 11, 7, 10, 46, 57))
        );
        let mut empty_ref = Reference::new();
        let disabled_out = run_pass2_single(
            &GlobalSvGraph::new(),
            "",
            &BTreeMap::new(),
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut empty_ref,
            &Config {
                no_sv: true,
                sv_mode: SvMode::Full,
                ..Config::default()
            },
        )
        .unwrap();
        assert_eq!(disabled_out.summary(), Pass2Summary::default());
    }

    /// Real-data provenance (`scratch/m0/m0_itd_calr.json` & `scratch/m0/m0_bnd_ont.json`, `C08-D3 SRR15006376`):
    /// Verifies `SvMode::Full` OEA `<INS>` streaming + `pos_est ± 64` fallback + 4-tier priority retention
    /// (`OEA 0x8` -> placed `OEA 0x4` -> clipped -> spanning) under `> 400` upstream reads, plus somatic
    /// matched-normal germline veto on BOTH explicit (`+75 bp` *FLT3*-ITD) and `> 4,096 bp` symbolic `<INS>`.
    #[test]
    fn sv_mode_full_oea_deep_streaming_priority_fallback_and_somatic_germline_veto() {
        let dir = tempfile::tempdir().unwrap();
        // Prepend `804 bp` of distinct real GIABv3 contigs before `FLT3_CHR13_REF_468` (`1,272 bp` total)
        // so `450` upstream wildtype reads sit at `490..630` completely upstream of `pos_est ~ 1,106`:
        let chr13_ext = [
            HG008_SV26_CHR3_201,
            HG008_SV8_CHR2_BP1_201,
            HG008_SV54_CHR6_201,
            HG008_SV136_CHR18_201,
            FLT3_CHR13_REF_468,
        ]
        .concat();
        let contigs_raw: &[(&'static str, &[u8])] = &[("chr13", &chr13_ext)];
        let fa_path = dir.path().join("flt3_deep_somatic.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table =
            contig_table_from_slice(&[("chr13".to_string(), chr13_ext.len() as u32)]);
        let map_p = |gpos: u32| -> u32 { 804 + (gpos - 28_033_853) + 1 };

        let qual_150: &'static [u8] = b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEAA";
        let mut upstream_and_wt: Vec<TestReadSpec> = Vec::with_capacity(550);
        for idx in 0..450u32 {
            let up_pos = 490 + (idx % 120);
            let s: &'static [u8] = Box::leak(
                chr13_ext[(up_pos as usize - 1)..(up_pos as usize - 1 + 150)]
                    .to_vec()
                    .into_boxed_slice(),
            );
            upstream_and_wt.push(TestReadSpec {
                qname: Box::leak(format!("FLT3_UP_{idx}").into_boxed_str()),
                flags: 99,
                rname: Some("chr13"),
                pos1: Some(up_pos),
                mapq: Some(60),
                cigar: "150M",
                rnext: Some("="),
                pnext1: Some(up_pos),
                tlen: 150,
                seq: s,
                qual: qual_150,
                sa: None,
                mc: None,
                mq: None,
            });
        }
        let span_pos = map_p(28_034_020);
        let span_seq: &'static [u8] = Box::leak(
            chr13_ext[(span_pos as usize - 1)..(span_pos as usize - 1 + 150)]
                .to_vec()
                .into_boxed_slice(),
        );
        for idx in 0..80u32 {
            upstream_and_wt.push(TestReadSpec {
                qname: Box::leak(format!("FLT3_SPAN_WT_{idx}").into_boxed_str()),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                rname: Some("chr13"),
                pos1: Some(span_pos),
                mapq: Some(60),
                cigar: "150M",
                rnext: Some("="),
                pnext1: Some(span_pos),
                tlen: 150,
                seq: span_seq,
                qual: qual_150,
                sa: None,
                mc: None,
                mq: None,
            });
        }

        let itd_variant_specs = vec![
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
            // Placed unmapped OEA mate (`flag = 133` = `0x1 | 0x4 | 0x80`, `!0x8`) at anchor coordinate (`Tier 2: placed OEA 0x4`):
            TestReadSpec {
                qname: "SRR15006376.PLACED_OEA",
                flags: 133,
                rname: Some("chr13"),
                pos1: Some(map_p(28_034_140)),
                mapq: Some(0),
                cigar: "*",
                rnext: Some("="),
                pnext1: Some(map_p(28_034_140)),
                tlen: 0,
                seq: b"AAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAG",
                qual: b"A/E//EEEEE/EE//A/EAE<AE/////E///E/EEA<EA</AE<<E/E/EEEEEEEE<EAEEEE/AEEEEEEEAEEEEEEE//E//EEEEEEE/EEE/EEAAAEEEEEEAEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
                sa: None,
                mc: None,
                mq: Some(60),
            },
            // Non-OEA soft-clipped mapped read (`Tier 1: clipped`):
            TestReadSpec {
                qname: "SRR15006376.CLIPPED_PRIMARY",
                flags: 163,
                rname: Some("chr13"),
                pos1: Some(map_p(28_034_157)),
                mapq: Some(60),
                cigar: "47S102M",
                rnext: Some("="),
                pnext1: Some(map_p(28_034_157)),
                tlen: 102,
                seq: b"CCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTCATCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTA",
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEA/EEEA//EEE/E6/AEAEE/E//EE///AEE<A/EEAEE/E///AEEEEEE///66A///EE/AE//AAAEE/EA///<AAA<///E<EEA/E////6A6//EA",
                sa: None,
                mc: None,
                mq: None,
            },
            // EOF `*` unplaced ITD mates (`flag = 141`):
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

        let mut tumor_deep = upstream_and_wt.clone();
        tumor_deep.extend(itd_variant_specs.clone());
        let t_bam = dir.path().join("t_flt3_deep.bam");
        let n_wt_bam = dir.path().join("n_flt3_wt.bam");
        let n_germ_bam = dir.path().join("n_flt3_germ.bam");
        write_indexed_bam(&t_bam, contigs_raw, tumor_deep.clone());
        write_indexed_bam(&n_wt_bam, contigs_raw, upstream_and_wt);
        write_indexed_bam(&n_germ_bam, contigs_raw, tumor_deep.clone());

        let mut graph = GlobalSvGraph::new();
        let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(chr13_ext.len() as u32));
        for r in &tumor_deep {
            if r.rname.is_some() {
                sk.observe_record(&r.to_sam_record(), true, true, false, |_| Some(0));
            }
        }
        graph.merge_tile_sketch(sk);
        let loci = graph.collect_oea_ins_loci();
        assert_eq!(loci.len(), 1);

        let full_cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Full,
            vcf_paired_strict: true,
            compat: COMPAT_OFF,
            ..Config::default()
        };

        // 1. Directly exercise `stream_oea_window_sample` with `scan_cap = 300` (`< 450` upstream reads)
        //    so `pos_est ± 64` fallback fires and retains all 4 priority classes (`OEA 0x8`, placed `OEA 0x4`, `clipped`, `spanning`):
        let oea_fb = stream_oea_window_sample(
            t_bam.to_str().unwrap(),
            "chr13",
            Pos1(490),
            Pos1(chr13_ext.len() as u32),
            loci[0].pos_est,
            loci[0].pos_est.0.saturating_sub(OEA_ASM_REF_FLANK_BP),
            loci[0].pos_est.0.saturating_add(OEA_ASM_REF_FLANK_BP),
            &BTreeMap::new(),
            300,
            &full_cfg,
            None,
        )
        .unwrap();
        assert!(oea_fb.retained_records.len() <= MAX_PASS2_WINDOW_READS);
        assert!(oea_fb
            .retained_records
            .iter()
            .any(|r| r.name == b"SRR15006376.1172037"));
        assert!(oea_fb
            .retained_records
            .iter()
            .any(|r| r.name == b"SRR15006376.PLACED_OEA"));
        assert!(oea_fb
            .retained_records
            .iter()
            .any(|r| r.name == b"SRR15006376.CLIPPED_PRIMARY"));

        // 2. Somatic `SvMode::Full` against clean Normal -> `StrongSomatic` `+75 bp` explicit insertion:
        let mut ref_cache = Reference::new();
        let som_clean = run_pass2_somatic(
            &graph,
            t_bam.to_str().unwrap(),
            n_wt_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert_eq!(som_clean.rescued_ins.len(), 1);
        let ins_somatic = &som_clean.rescued_ins[0];
        assert_eq!(ins_somatic.sv_len, 75);
        assert!(!ins_somatic.imprecise);
        assert_eq!(ins_somatic.status, "StrongSomatic");
        assert!(ins_somatic.dp >= 85);
        assert_eq!(ins_somatic.normal_dp, 80);
        assert_eq!(ins_somatic.normal_vd, 0);
        assert_eq!(ins_somatic.normal_af(), 0.0);
        assert!(ins_somatic.af() > 0.0);
        assert!(ins_somatic.is_pass());

        // 3. Somatic `SvMode::Full` against germline Normal -> `STATUS = Germline`, filtered by `MAF0.05;P0.05`:
        let som_germ = run_pass2_somatic(
            &graph,
            t_bam.to_str().unwrap(),
            n_germ_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert_eq!(som_germ.rescued_ins.len(), 1);
        let ins_germ = &som_germ.rescued_ins[0];
        assert_eq!(ins_germ.status, "Germline");
        assert!(ins_germ.normal_vd >= 2);
        assert!(ins_germ.normal_af() > 0.0);
        assert!(
            ins_germ.filter.contains("MAF0.05") && ins_germ.filter.contains("P0.05"),
            "expected MAF0.05 and P0.05 on --paired-strict germline OEA <INS>, got {}",
            ins_germ.filter
        );
    }

    /// Real-data provenance:
    /// - `C06-D4_MPN_CALRpos_SRR30868984.cram` (*CALR* Type-1 `-52 bp` deletion at
    ///   `chr19:12943751..12943803`, microhomology-shifted `PlusMinus` BND `chr19:12943752..12943806`),
    /// - `C08-D3_AML_ITDpos` (*FLT3* exon 14 `+57 bp` `SRR15006484`, `+75 bp` `SRR15006376`,
    ///   `+126 bp` `SRR15006376`, and `+213 bp` `<DUP>` `SRR15006376` on `chr13:28033946..28034182`),
    /// - `NIST GIAB HG008-T/N` (`SV_8` `279 bp` `<INV>` `chr2:80401505..80401784` and `SV_1`
    ///   inter-chromosomal `chr1:23272628 <-> chr5:52747359` from `scratch/m0/m0_bnd_ont.json`).
    #[test]
    fn collinear_local_sv_dedup_suppresses_short_collinear_only() {
        let mk_side = |tid: u32, pos: u32, orient: BndOrientation| PendingBndSide {
            tid,
            chrom: match tid {
                0 => "chr19".to_string(),
                1 => "chr13".to_string(),
                2 => "chr2".to_string(),
                3 => "chr1".to_string(),
                _ => "chr5".to_string(),
            },
            pos: Pos1(pos),
            ref_base: b'G',
            alt: String::new(),
            orient,
            offtarget_mate: false,
            dp: 40,
            vd: 10,
            ref_fwd: 15,
            ref_rev: 15,
            alt_fwd: 5,
            alt_rev: 5,
            mean_qual: 35.0,
            mean_mapq: 60.0,
            sr: 6,
            sp: 4,
            normal_dp: 30,
            normal_vd: 0,
            normal_ref_fwd: 15,
            normal_ref_rev: 15,
            normal_alt_fwd: 0,
            normal_alt_rev: 0,
            normal_mean_qual: 0.0,
            normal_mean_mapq: 0.0,
            normal_sr: 0,
            normal_sp: 0,
            qual: 100.0,
            plat_stats: None,
        };
        let mk_pending = |bp1_tid: u32,
                          bp1_pos: u32,
                          bp2_tid: u32,
                          bp2_pos: u32,
                          orient: BndOrientation,
                          filter: &str,
                          status: &str| {
            PendingBndEvent {
                bp1: mk_side(bp1_tid, bp1_pos, orient),
                bp2: mk_side(bp2_tid, bp2_pos, orient.reciprocal()),
                imprecise: false,
                tumor_dp_mols: 2,
                filter: filter.to_string(),
                status: status.to_string(),
            }
        };

        // 1. `C06-D4 CALR` Type-1 `-52 bp` deletion (`chr19:12943751..12943803`, `DelLike`):
        let calr_52d = ExistingLocalSv {
            pos: Pos1(12_943_751),
            end_pos: Pos1(12_943_803),
            sv_len_abs: 52,
            kind: LocalSvKind::DelLike,
            is_pass: true,
            is_somatic_status: true,
        };
        let mut calr_map: BTreeMap<u32, Vec<ExistingLocalSv>> = BTreeMap::new();
        calr_map.insert(0, vec![calr_52d]);

        let ev_calr_pm = mk_pending(
            0,
            12_943_752,
            0,
            12_943_806,
            BndOrientation::PlusMinus,
            "PASS",
            "StrongSomatic",
        );
        assert!(is_suppressed_by_local_sv(&ev_calr_pm, &calr_map, false));
        assert!(is_suppressed_by_local_sv(&ev_calr_pm, &calr_map, true));

        // Wrong orientation (`MinusPlus`, `PlusPlus`, `MinusMinus`) against `DelLike` -> NOT suppressed:
        for wrong_orient in [
            BndOrientation::MinusPlus,
            BndOrientation::PlusPlus,
            BndOrientation::MinusMinus,
        ] {
            let ev_wrong = mk_pending(
                0,
                12_943_752,
                0,
                12_943_806,
                wrong_orient,
                "PASS",
                "StrongSomatic",
            );
            assert!(!is_suppressed_by_local_sv(&ev_wrong, &calr_map, true));
        }

        // `32 bp` local deletion (`chr19:12943751..12943783`) near `bp1` of an unrelated `870 bp`
        // `PlusMinus` deletion BND (`chr19:12943831..12944701`, `bp2` is `918 bp` away!) -> NOT suppressed!
        let mut short_del_map: BTreeMap<u32, Vec<ExistingLocalSv>> = BTreeMap::new();
        short_del_map.insert(
            0,
            vec![ExistingLocalSv {
                pos: Pos1(12_943_751),
                end_pos: Pos1(12_943_783),
                sv_len_abs: 32,
                kind: LocalSvKind::DelLike,
                is_pass: true,
                is_somatic_status: true,
            }],
        );
        let ev_870_del = mk_pending(
            0,
            12_943_831,
            0,
            12_944_701,
            BndOrientation::PlusMinus,
            "PASS",
            "StrongSomatic",
        );
        assert!(!is_suppressed_by_local_sv(
            &ev_870_del,
            &short_del_map,
            true
        ));
        assert!(!is_suppressed_by_local_sv(
            &ev_870_del,
            &short_del_map,
            false
        ));

        // 2. `C08-D3 FLT3` `+57..213 bp` ITDs (`InsDupLike`) vs `MinusPlus` tandem-dup BNDs:
        for (local_pos, local_end, sv_len_abs, bp1, bp2) in [
            (
                28_034_125u32,
                28_034_125u32,
                57u32,
                28_034_126u32,
                28_034_182u32,
            ),
            (28_034_081, 28_034_081, 75, 28_034_082, 28_034_153),
            (28_034_054, 28_034_054, 126, 28_034_055, 28_034_179),
            (28_033_946, 28_034_159, 213, 28_033_947, 28_034_152),
        ] {
            let mut flt3_map = BTreeMap::new();
            flt3_map.insert(
                1u32,
                vec![ExistingLocalSv {
                    pos: Pos1(local_pos),
                    end_pos: Pos1(local_end),
                    sv_len_abs,
                    kind: LocalSvKind::InsDupLike,
                    is_pass: true,
                    is_somatic_status: true,
                }],
            );
            let ev_itd_mp = mk_pending(
                1,
                bp1,
                1,
                bp2,
                BndOrientation::MinusPlus,
                "PASS",
                "StrongSomatic",
            );
            assert!(
                is_suppressed_by_local_sv(&ev_itd_mp, &flt3_map, true),
                "expected FLT3 +{sv_len_abs} bp ITD to suppress duplicate MinusPlus BND"
            );
            let ev_itd_pm = mk_pending(
                1,
                bp1,
                1,
                bp2,
                BndOrientation::PlusMinus,
                "PASS",
                "StrongSomatic",
            );
            assert!(!is_suppressed_by_local_sv(&ev_itd_pm, &flt3_map, true));
        }

        // `32 bp` local insertion (`chr13:28034081`) near an `870 bp` `MinusPlus` BND
        // (`chr13:28034100..28034970`, `|32 - 870| = 838 > 128`) -> NOT suppressed!
        let mut short_ins_map = BTreeMap::new();
        short_ins_map.insert(
            1u32,
            vec![ExistingLocalSv {
                pos: Pos1(28_034_081),
                end_pos: Pos1(28_034_081),
                sv_len_abs: 32,
                kind: LocalSvKind::InsDupLike,
                is_pass: true,
                is_somatic_status: true,
            }],
        );
        let ev_870_dup = mk_pending(
            1,
            28_034_100,
            1,
            28_034_970,
            BndOrientation::MinusPlus,
            "PASS",
            "StrongSomatic",
        );
        assert!(!is_suppressed_by_local_sv(
            &ev_870_dup,
            &short_ins_map,
            true
        ));

        // 3. `HG008 SV_8` `279 bp` `<INV>` (`chr2:80401505..80401784`, `LocalSvKind::Inv`) NEVER
        //    suppresses `PlusMinus`, `MinusPlus`, `PlusPlus`, or `MinusMinus` BNDs:
        let mut inv_map = BTreeMap::new();
        inv_map.insert(
            2u32,
            vec![ExistingLocalSv {
                pos: Pos1(80_401_505),
                end_pos: Pos1(80_401_784),
                sv_len_abs: 279,
                kind: LocalSvKind::Inv,
                is_pass: true,
                is_somatic_status: true,
            }],
        );
        for orient in [
            BndOrientation::PlusMinus,
            BndOrientation::MinusPlus,
            BndOrientation::PlusPlus,
            BndOrientation::MinusMinus,
        ] {
            let ev_at_inv = mk_pending(
                2,
                80_401_505,
                2,
                80_401_784,
                orient,
                "PASS",
                "StrongSomatic",
            );
            assert!(!is_suppressed_by_local_sv(&ev_at_inv, &inv_map, false));
            assert!(!is_suppressed_by_local_sv(&ev_at_inv, &inv_map, true));
        }

        // 4. Germline-vs-Somatic & `FILTER` tier monotonicity:
        //    - `PASS` `STATUS=Germline` (`is_somatic_status = false`) local deletion does NOT
        //      suppress a `StrongSomatic` or `LikelySomatic` tumor BND, but DOES suppress `Germline`;
        //    - Under `-M` (`--paired-strict`), a `FILTER=MAF0.05;P0.05` (`is_pass = false`) `Germline`
        //      local deletion suppresses the duplicate `FILTER=MAF0.05;P0.05` `Germline` BND while
        //      NEVER suppressing a `FILTER=PASS` BND.
        let mut germ_pass_map = BTreeMap::new();
        germ_pass_map.insert(
            0u32,
            vec![ExistingLocalSv {
                is_somatic_status: false,
                ..calr_52d
            }],
        );
        assert!(
            !is_suppressed_by_local_sv(&ev_calr_pm, &germ_pass_map, true),
            "Germline Pass-1 SV must not shadow StrongSomatic Pass-2 BND"
        );
        let ev_calr_likely = mk_pending(
            0,
            12_943_752,
            0,
            12_943_806,
            BndOrientation::PlusMinus,
            "PASS",
            "LikelySomatic",
        );
        assert!(!is_suppressed_by_local_sv(
            &ev_calr_likely,
            &germ_pass_map,
            true
        ));
        let ev_calr_germ_pass = mk_pending(
            0,
            12_943_752,
            0,
            12_943_806,
            BndOrientation::PlusMinus,
            "PASS",
            "Germline",
        );
        assert!(is_suppressed_by_local_sv(
            &ev_calr_germ_pass,
            &germ_pass_map,
            true
        ));

        let mut germ_strict_map = BTreeMap::new();
        germ_strict_map.insert(
            0u32,
            vec![ExistingLocalSv {
                is_pass: false,
                is_somatic_status: false,
                ..calr_52d
            }],
        );
        let ev_calr_germ_strict = mk_pending(
            0,
            12_943_752,
            0,
            12_943_806,
            BndOrientation::PlusMinus,
            "MAF0.05;P0.05",
            "Germline",
        );
        assert!(is_suppressed_by_local_sv(
            &ev_calr_germ_strict,
            &germ_strict_map,
            true
        ));
        assert!(!is_suppressed_by_local_sv(
            &ev_calr_germ_pass,
            &germ_strict_map,
            true
        ));

        // 5. `> MAX_LOCAL_COLLINEAR_BND_DEDUP_SPAN_BP` (`4,096 bp`) intra-chr & `HG008 SV_1`
        // inter-chr (`chr1:23272628 <-> chr5:52747359`) never suppressed; `1,393 bp` collinear
        // `<DUP>` (`chr19:54964248..54965641` vs `1,239 bp`) IS suppressed:
        let mut long_and_inter_map = BTreeMap::new();
        long_and_inter_map.insert(
            3u32,
            vec![ExistingLocalSv {
                pos: Pos1(23_272_628),
                end_pos: Pos1(23_276_725),
                sv_len_abs: 4_097,
                kind: LocalSvKind::DelLike,
                is_pass: true,
                is_somatic_status: true,
            }],
        );
        let ev_4097 = mk_pending(
            3,
            23_272_628,
            3,
            23_276_725,
            BndOrientation::PlusMinus,
            "PASS",
            "StrongSomatic",
        );
        assert!(!is_suppressed_by_local_sv(
            &ev_4097,
            &long_and_inter_map,
            true
        ));
        let mut dup_1239_map = BTreeMap::new();
        dup_1239_map.insert(
            18u32,
            vec![ExistingLocalSv {
                pos: Pos1(54_964_361),
                end_pos: Pos1(54_965_600),
                sv_len_abs: 1_239,
                kind: LocalSvKind::InsDupLike,
                is_pass: true,
                is_somatic_status: false,
            }],
        );
        let ev_dup_1393 = mk_pending(
            18,
            54_964_248,
            18,
            54_965_641,
            BndOrientation::MinusPlus,
            "PASS",
            "",
        );
        assert!(is_suppressed_by_local_sv(
            &ev_dup_1393,
            &dup_1239_map,
            false
        ));
        let ev_sv1_inter = mk_pending(
            3,
            23_272_628,
            4,
            52_747_359,
            BndOrientation::PlusMinus,
            "PASS",
            "StrongSomatic",
        );
        assert!(!is_suppressed_by_local_sv(
            &ev_sv1_inter,
            &long_and_inter_map,
            true
        ));
        // Distinct 4,000 bp `PlusMinus` BND must not be suppressed by a 2,600 bp local DEL
        // whose breakends fall within `span_tol` (800 bp) but whose length differs by 1,400 bp.
        let del_2600_map = BTreeMap::from([(
            18u32,
            vec![ExistingLocalSv {
                pos: Pos1(10_700),
                end_pos: Pos1(13_300),
                sv_len_abs: 2_600,
                kind: LocalSvKind::DelLike,
                is_pass: true,
                is_somatic_status: false,
            }],
        )]);
        let ev_del_4000 = mk_pending(
            18,
            10_000,
            18,
            14_000,
            BndOrientation::PlusMinus,
            "PASS",
            "",
        );
        assert!(!is_suppressed_by_local_sv(
            &ev_del_4000,
            &del_2600_map,
            false
        ));
    }

    /// Real-data provenance:
    /// Verbatim `NIST GIAB HG008` `SV_26` (`chr3` + `chr11`, `1 bp` `"T"` junction insertion) and
    /// `SV_8` (`chr2` `MinusMinus` `201 bp` slice) from `scratch/m0/m0_bnd_ont.json`.
    ///
    /// Verifies:
    /// 1. `build_consensus_soft_clip_tail` phase-aligns `±1 bp` staggered soft-clips (`refined_pos - 1`,
    ///    `refined_pos`, `refined_pos + 1`) on BOTH right-clipped (`clip_is_right = true`) and
    ///    left-clipped (`clip_is_right = false`) breakends without 1-bp shift corruption;
    /// 2. `evaluate_and_build_bnd_event` falls back to `side2.consensus_tail` when `side1.consensus_tail`
    ///    is non-empty (`6 bp < MIN_TAIL_ALIGN_BP = 8`) and returns `None`, recovering the non-templated
    ///    junction insertion and microhomology coordinate shift;
    /// 3. `match_record_dp_to_cluster` and `evaluate_and_build_bnd_event` reject zero-span
    ///    intra-chromosomal self-breakends (`tid1 == tid2 && bp1 == bp2`).
    #[test]
    fn consensus_soft_clip_tail_aligns_pm1_offsets_side2_fallback_and_zero_span_guard() {
        let qual_150: &[u8] =
            &b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"[..150];

        // 1A. Right-clipped (`clip_is_right = true`) staggered at `99`, `100` (`refined_pos`), `101`:
        //     Full chimeric molecule on `+` strand: `HG008_SV26_CHR3_201[0..100]` (`pos 1..=100`)
        //     followed by `b'T'` + `HG008_SV26_CHR11_201[100..135]` (`36 bp` true tail after `pos 100`).
        let mut true_tail_r = vec![b'T'];
        true_tail_r.extend_from_slice(&HG008_SV26_CHR11_201[100..135]);
        let mut mol_r = HG008_SV26_CHR3_201[50..100].to_vec(); // 50 bp aligned `51..=100`
        mol_r.extend_from_slice(&true_tail_r); // + 36 bp tail = 86 bp total
        let q_r = &qual_150[..mol_r.len()];

        // Read A (`aln_end = 99`, `delta = -1`): `49M37S` (`tail[0]` is `mol_r[49]` at `pos 100`, `tail[1..]` is `true_tail_r`!)
        // Read B (`aln_end = 100`, `delta = 0`): `50M36S` (`tail[0..]` is `true_tail_r`)
        // Read C (`aln_end = 101`, `delta = +1`): `51M35S` (`mol_r[50]` aligned at `101` is `true_tail_r[0]`, `tail[0..]` is `true_tail_r[1..]`)
        let retained_r = vec![
            RetainedJunctionRead {
                qname_hash: 1,
                seq: mol_r.clone().into_boxed_slice(),
                qual_ascii: q_r.to_vec().into_boxed_slice(),
                is_tumor: true,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(51),
                aln_end: Pos1(99),
                clip_on_expected_side: 37,
                sa_matched: false,
            },
            RetainedJunctionRead {
                qname_hash: 2,
                seq: mol_r.clone().into_boxed_slice(),
                qual_ascii: q_r.to_vec().into_boxed_slice(),
                is_tumor: true,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(51),
                aln_end: Pos1(100),
                clip_on_expected_side: 36,
                sa_matched: false,
            },
            RetainedJunctionRead {
                qname_hash: 3,
                seq: mol_r.into_boxed_slice(),
                qual_ascii: q_r.to_vec().into_boxed_slice(),
                is_tumor: true,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(51),
                aln_end: Pos1(101),
                clip_on_expected_side: 35,
                sa_matched: false,
            },
        ];
        // Even using ONLY the two `±1 bp` shifted reads (`aln_end = 99` and `aln_end = 101`),
        // consensus tail must equal `true_tail_r` byte-for-byte!
        let only_shifted_r = vec![retained_r[0].clone(), retained_r[2].clone()];
        assert_eq!(
            build_consensus_soft_clip_tail(&only_shifted_r, Pos1(100), true),
            true_tail_r
        );
        assert_eq!(
            build_consensus_soft_clip_tail(&retained_r, Pos1(100), true),
            true_tail_r
        );

        // 1B. Left-clipped (`clip_is_right = false`) staggered at `100`, `101` (`refined_pos`), `102`:
        //     Full chimeric molecule on `+` strand: `true_tail_l` (`34 bp`: `HG008_SV26_CHR3_201[68..101]` + `b'T'`,
        //     ending at 1-based `chr3:101` + non-templated `'T'`) followed by `HG008_SV26_CHR11_201[100..150]` (`101..=150`).
        let mut true_tail_l = HG008_SV26_CHR3_201[68..101].to_vec();
        true_tail_l.push(b'T');
        let mut mol_l = true_tail_l.clone();
        mol_l.extend_from_slice(&HG008_SV26_CHR11_201[100..150]);
        let q_l = &qual_150[..mol_l.len()];

        // Read A (`aln_start = 100`, `delta = -1`): `33S51M` (`mol_l[33]` aligned at `100` is `true_tail_l[33]`)
        // Read C (`aln_start = 102`, `delta = +1`): `35S49M` (`mol_l[34]` clipped at `101` is anchor base, `mol_l[..34]` is `true_tail_l`)
        let only_shifted_l = vec![
            RetainedJunctionRead {
                qname_hash: 11,
                seq: mol_l.clone().into_boxed_slice(),
                qual_ascii: q_l.to_vec().into_boxed_slice(),
                is_tumor: true,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(100),
                aln_end: Pos1(150),
                clip_on_expected_side: 33,
                sa_matched: false,
            },
            RetainedJunctionRead {
                qname_hash: 12,
                seq: mol_l.into_boxed_slice(),
                qual_ascii: q_l.to_vec().into_boxed_slice(),
                is_tumor: true,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(102),
                aln_end: Pos1(150),
                clip_on_expected_side: 35,
                sa_matched: false,
            },
        ];
        assert_eq!(
            build_consensus_soft_clip_tail(&only_shifted_l, Pos1(101), false),
            true_tail_l
        );

        // 2. Side 2 tail fallback when Side 1 has a `6 bp` (`< 8 bp`) non-empty `consensus_tail`:
        //    `HG008 SV_26` (`PlusMinus`, `chr3:100` est -> refined to `101` via Side 2's `34 bp` tail + `"T"` ins!):
        let cand_sv26 = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(100),
            tid2: 1,
            bp2_est: Pos1(101),
            orient: BndOrientation::PlusMinus,
            tumor_sr: 2,
            tumor_dp: 2,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let haps_sv26 = build_oriented_bnd_haplotypes(
            BndOrientation::PlusMinus,
            HG008_SV26_CHR3_201,
            Pos1(1),
            Pos1(101),
            HG008_SV26_CHR11_201,
            Pos1(1),
            Pos1(101),
            b"T",
        )
        .unwrap();
        let mid26 = haps_sv26.alt_hap_side2.len() / 2;
        let chim26 = haps_sv26.alt_hap_side2[(mid26 - 55)..(mid26 + 55)].to_vec();
        let chim26_q = qual_150[..chim26.len()].to_vec();

        let side1_short_clip = SideWindowEvidence {
            refined_pos: Pos1(100), // 1 bp off true `101`
            ref_seq: HG008_SV26_CHR3_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: true_tail_r[..6].to_vec(), // 6 bp non-empty (< MIN_TAIL_ALIGN_BP = 8) -> returns `None`!
            tumor_frags: BTreeMap::new(),
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: Vec::new(),
            normal_pileup_obs: Vec::new(),
            retained_reads: Vec::new(),
        };
        let side2_full_clip = SideWindowEvidence {
            refined_pos: Pos1(101),
            ref_seq: HG008_SV26_CHR11_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: true_tail_l, // 34 bp Side 2 tail (`chr3[68..101] + 'T'`) -> refines `bp1 = 101`, `ins = "T"`!
            tumor_frags: BTreeMap::new(),
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: Vec::new(),
            normal_pileup_obs: Vec::new(),
            retained_reads: vec![
                RetainedJunctionRead {
                    qname_hash: 201,
                    seq: chim26.clone().into_boxed_slice(),
                    qual_ascii: chim26_q.clone().into_boxed_slice(),
                    is_tumor: true,
                    is_rev: false,
                    is_supplementary: false,
                    mapq: 60,
                    aln_start: Pos1(101),
                    aln_end: Pos1(155),
                    clip_on_expected_side: 55,
                    sa_matched: true,
                },
                RetainedJunctionRead {
                    qname_hash: 202,
                    seq: chim26.into_boxed_slice(),
                    qual_ascii: chim26_q.into_boxed_slice(),
                    is_tumor: true,
                    is_rev: true,
                    is_supplementary: false,
                    mapq: 60,
                    aln_start: Pos1(101),
                    aln_end: Pos1(155),
                    clip_on_expected_side: 55,
                    sa_matched: true,
                },
            ],
        };
        let cfg_graph = Config {
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let resolved_ev = evaluate_and_build_bnd_event(
            &cand_sv26,
            "chr3",
            "chr11",
            &side1_short_clip,
            &side2_full_clip,
            &BTreeMap::new(),
            true,
            false,
            &cfg_graph,
        )
        .expect("Side 2 tail fallback must recover junction insertion when Side 1 tail < 8 bp");
        assert_eq!(resolved_ev.bp1.pos, Pos1(101));
        assert_eq!(resolved_ev.bp2.pos, Pos1(101));
        assert_eq!(resolved_ev.bp1.alt, "TT[chr11:101[");

        // 3. Zero-span intra-chromosomal self-breakend (`tid1 == tid2 && bp1 == bp2`) rejection:
        let cand_zero_pp = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(120),
            tid2: 0,
            bp2_est: Pos1(120),
            orient: BndOrientation::PlusPlus,
            tumor_sr: 0,
            tumor_dp: 6,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let dp_zero_rec = TestReadSpec {
            qname: "ZERO_SPAN_FF_DP",
            flags: 65, // paired + R1 (`++` FF, `bp_self = 120`, `bp_mate = 120`)
            rname: Some("chr2"),
            pos1: Some(21),
            mapq: Some(60),
            cigar: "100M",
            rnext: Some("="),
            pnext1: Some(21),
            tlen: 0,
            seq: &HG008_SV8_CHR2_BP1_201[20..120],
            qual: &qual_150[..100],
            sa: None,
            mc: Some("100M"),
            mq: Some(60),
        }
        .to_sam_record();
        assert!(
            !match_record_dp_to_cluster(
                &dp_zero_rec,
                0,
                Pos1(21),
                120,
                &cand_zero_pp,
                "chr2",
                "chr2",
                500,
                1_000,
            ),
            "zero-span intra-chromosomal DP self-edge must be rejected"
        );

        let mut six_dp_frags = BTreeMap::new();
        for qh in 1..=6u64 {
            six_dp_frags.insert(
                qh,
                SideFragObs {
                    has_sr: false,
                    has_dp: true,
                    is_rev: false,
                    read_dir_mask: 0b01,
                    mapq: 60,
                    mate_is_rev: Some(false),
                    mate_mapq: Some(60),
                    mean_qual: 36.0,
                    platform: None,
                },
            );
        }
        let zero_side = SideWindowEvidence {
            refined_pos: Pos1(120),
            ref_seq: HG008_SV8_CHR2_BP1_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: Vec::new(),
            tumor_frags: six_dp_frags,
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: Vec::new(),
            normal_pileup_obs: Vec::new(),
            retained_reads: Vec::new(),
        };
        assert!(
            evaluate_and_build_bnd_event(
                &cand_zero_pp,
                "chr2",
                "chr2",
                &zero_side,
                &zero_side,
                &BTreeMap::new(),
                true,
                false,
                &cfg_graph,
            )
            .is_none(),
            "zero-span intra-chromosomal BND (tid1 == tid2 && bp1 == bp2) must never emit"
        );
    }

    /// Real-data provenance:
    /// Verbatim `NIST GIAB HG008` `SV_1` (`chr1` + `chr5` slices from `scratch/m0/m0_bnd_ont.json`)
    /// and `C08-D3 SRR15006376` *FLT3* exon 14 reference (`FLT3_CHR13_REF_468`).
    ///
    /// Verifies:
    /// 1. `pileup_obs` `2 * scan_cap` capacity retains breakpoint-spanning fallback reads even when
    ///    upstream reads inside `[pileup_lo, pileup_hi]` completely fill `1 * scan_cap` during the
    ///    truncated primary scan, AND `b1:b2` per-sub-BAM `scan_cap` budgeting prevents a deep `b1`
    ///    from starving `b2`, AND Wave B releases `100%` of `SideWindowEvidence::approx_bytes()`;
    /// 2. Somatic `!is_tumor` wide-radius (`450 bp` from `(bp1, bp2)`) noisy `SA:Z:` read in Normal
    ///    does NOT trigger `normal_sr >= 1` germline veto (and `cand.normal_sr` is not back-filled),
    ///    whereas `cand.normal_dp` reconciles strictly into `normal_sp`;
    /// 3. `build_rescued_ins_from_scored_haplotypes` computes `final_imprecise` (when `sv_len > 4,096`)
    ///    before `status`, emitting `"LikelySomatic"` rather than `"StrongSomatic"`.
    #[test]
    fn deep_fallback_pileup_2x_cap_sub_bam_fairness_normal_wide_sa_guard_and_imprecise_status() {
        let dir = tempfile::tempdir().unwrap();
        let chr1_ext = [
            HG008_SV26_CHR3_201,
            HG008_SV8_CHR2_BP1_201,
            HG008_SV54_CHR6_201,
            HG008_SV136_CHR18_201,
            HG008_SV1_CHR1_201,
        ]
        .concat();
        let chr5_ext = [
            HG008_SV26_CHR11_201,
            HG008_SV8_CHR2_BP2_201,
            HG008_SV54_CHR11_201,
            HG008_SV136_CHR20_201,
            HG008_SV1_CHR5_201,
        ]
        .concat();
        let contigs_raw: &[(&'static str, &[u8])] = &[("chr1", &chr1_ext), ("chr5", &chr5_ext)];
        let fa_path = dir.path().join("hg008_pileup2x.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let qual_151: &'static [u8] = b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFF:,FF:FFFF:FFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FF";

        // 1. Place `150` upstream reads at `pos = 715..729` (`aln_end = 865..879`, inside
        //    `pileup_lo = 905 - 224 = 681` so ALL `120` reads of the truncated `scan_cap = 120`
        //    main scan enter `pileup_obs`!) into `b1.bam`, and place the `SV_1` split reads +
        //    breakpoint-spanning (`pos = 805..955`) wildtype reads into `b2.bam` (`20`) and
        //    `b1.bam` (`40`):
        let mut b1_reads: Vec<TestReadSpec> = Vec::new();
        for idx in 0..150u32 {
            let up_pos = 715 + (idx % 15);
            let s1: &'static [u8] = Box::leak(
                chr1_ext[(up_pos as usize - 1)..(up_pos as usize - 1 + 151)]
                    .to_vec()
                    .into_boxed_slice(),
            );
            b1_reads.push(TestReadSpec {
                qname: Box::leak(format!("B1_IN_PILEUP_UP_{idx}").into_boxed_str()),
                flags: 99,
                rname: Some("chr1"),
                pos1: Some(up_pos),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(up_pos),
                tlen: 151,
                seq: s1,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
        }
        let span_c1_seq: &'static [u8] =
            Box::leak(HG008_SV1_CHR1_201[0..151].to_vec().into_boxed_slice());
        for idx in 0..40u32 {
            b1_reads.push(TestReadSpec {
                qname: Box::leak(format!("B1_BP_SPAN_{idx}").into_boxed_str()),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                rname: Some("chr1"),
                pos1: Some(805),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(805),
                tlen: 151,
                seq: span_c1_seq,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
        }

        let sr1 = TestReadSpec {
            qname: "SV1_B2_SR1",
            flags: 147,
            rname: Some("chr1"),
            pos1: Some(821),
            mapq: Some(60),
            cigar: "85M66S",
            rnext: Some("chr1"),
            pnext1: Some(805),
            tlen: -101,
            seq: b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
            qual: qual_151,
            sa: Some("chr5,840,+,66M85S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        let mut b2_reads: Vec<TestReadSpec> = vec![sr1];
        for idx in 0..20u32 {
            b2_reads.push(TestReadSpec {
                qname: Box::leak(format!("B2_BP_SPAN_{idx}").into_boxed_str()),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                rname: Some("chr1"),
                pos1: Some(805),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(805),
                tlen: 151,
                seq: span_c1_seq,
                qual: qual_151,
                sa: None,
                mc: None,
                mq: None,
            });
        }

        let b1_path = dir.path().join("sub_b1.bam");
        let b2_path = dir.path().join("sub_b2.bam");
        write_indexed_bam(&b1_path, contigs_raw, b1_reads.clone());
        write_indexed_bam(&b2_path, contigs_raw, b2_reads);

        let cand = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(905),
            tid2: 1,
            bp2_est: Pos1(905),
            orient: BndOrientation::PlusPlus,
            tumor_sr: 3,
            tumor_dp: 0,
            normal_sr: 1, // wide-radius Pass-1 Normal SA hit (must NOT back-fill into `normal_sr`!)
            normal_dp: 1, // distant Pass-1 Normal DP pair (reconciles into `normal_sp` only!)
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };

        // Single-BAM (`b1_path`, `scan_cap = 120`): main scan fills `120` upstream `pileup_obs`,
        // fallback adds `40` breakpoint-spanning reads (`160 > 120`, proving `2 * scan_cap` cap!):
        let single_sub_scan = stream_bnd_side_sample(
            b1_path.to_str().unwrap(),
            "chr1",
            0,
            Pos1(305),
            Pos1(1_005),
            true,
            true,
            &cand,
            "chr1",
            "chr5",
            1_000,
            1_000,
            120,
            &SinkGuardConfig::default(),
            &cfg,
            None,
            None,
        )
        .unwrap();
        let (b1_dp, b1_rf, b1_rr, _, _) = summarize_pileup_at_pos(
            &single_sub_scan.pileup_obs,
            &single_sub_scan.frags,
            None,
            true,
            Pos1(905),
            true,
            DEFAULT_MISSING_PHRED,
        );
        assert_eq!(b1_dp, 40);
        assert_eq!(b1_rf + b1_rr, 40);

        // Multi-sub-BAM (`b1:b2`, `scan_cap = 200` -> `100` per sub-BAM): `b1` (`190` reads total,
        // `150` upstream + `40` spanning) truncates at `100` upstream reads and falls back to
        // recover its remaining `50` upstream + `40` spanning reads (`90 <= 100`), while `b2` gets
        // its own `100` budget and delivers both `SV1_B2_SR1` and all `20` `b2` spanning reads
        // (`total = 60` WT)!
        let colon_spec = format!("{}:{}", b1_path.display(), b2_path.display());
        let ev_multi = stream_and_analyze_side_window(
            true,
            &cand,
            "chr1",
            "chr5",
            Pos1(305),
            Pos1(1_005),
            chr1_ext[304..].to_vec(),
            Pos1(305),
            &colon_spec,
            "",
            false,
            1_000,
            1_000,
            200,
            MAX_PASS2_RETAINED_READ_BYTES,
            &cfg,
        )
        .unwrap();
        assert_eq!(ev_multi.refined_pos, Pos1(905));
        assert!(ev_multi.tumor_frags.values().any(|f| f.has_sr));
        let (_, multi_rf, multi_rr, _, _) = summarize_pileup_at_pos(
            &ev_multi.tumor_pileup_obs,
            &ev_multi.tumor_frags,
            None,
            true,
            Pos1(905),
            true,
            DEFAULT_MISSING_PHRED,
        );
        assert_eq!(multi_rf + multi_rr, 60);
        assert!(ev_multi.approx_bytes() <= MAX_PASS2_RETAINED_READ_BYTES);

        // 2. Somatic `!is_tumor` wide-radius (`450 bp` from `(905, 905)`, i.e. `(455, 455)`) noisy
        //    Normal `SA:Z:` read inside `cluster_radius = 1_000`: must NOT set `has_sr`!
        let noisy_n_seq: &'static [u8] =
            Box::leak(chr1_ext[370..(370 + 151)].to_vec().into_boxed_slice());
        let noisy_n_sa = TestReadSpec {
            qname: "NOISY_NORMAL_FLANK_SA",
            flags: 99,
            rname: Some("chr1"),
            pos1: Some(371),
            mapq: Some(60),
            cigar: "85M66S",
            rnext: Some("="),
            pnext1: Some(371),
            tlen: 151,
            seq: noisy_n_seq,
            qual: qual_151,
            sa: Some("chr5,390,-,66M85S,60,0;".to_string()), // `bp1 = 455, bp2 = 455` (`450 bp` from `905`!)
            mc: None,
            mq: None,
        };
        let n_noisy_bam = dir.path().join("n_noisy_sa.bam");
        write_indexed_bam(&n_noisy_bam, contigs_raw, vec![noisy_n_sa]);
        let n_scan = stream_bnd_side_sample(
            n_noisy_bam.to_str().unwrap(),
            "chr1",
            0,
            Pos1(305),
            Pos1(1_005),
            false,
            true,
            &cand,
            "chr1",
            "chr5",
            1_000,
            1_000,
            500,
            &SinkGuardConfig::default(),
            &cfg,
            None,
            None,
        )
        .unwrap();
        assert!(
            !n_scan.frags.values().any(|f| f.has_sr),
            "wide-radius (450 bp) Normal SA hit must not set exact-breakpoint has_sr"
        );

        // Verify `evaluate_and_build_bnd_event` reconciles `cand.normal_dp = 1` into `normal_sp = 1`
        // only while ignoring unverified `cand.normal_sr = 1` (`normal_sr == 0`, `LikelySomatic` not `Germline`):
        let haps_sv1 = build_oriented_bnd_haplotypes(
            BndOrientation::PlusPlus,
            &chr1_ext,
            Pos1(1),
            Pos1(905),
            &chr5_ext,
            Pos1(1),
            Pos1(905),
            b"",
        )
        .unwrap();
        let mid1 = haps_sv1.alt_hap_side1.len() / 2;
        let chim1 = haps_sv1.alt_hap_side1[(mid1 - 60)..(mid1 + 60)].to_vec();
        let chim1_q = qual_151[..chim1.len()].to_vec();
        let mut ev_t1 = ev_multi;
        for qh in [901u64, 902, 903] {
            ev_t1.retained_reads.push(RetainedJunctionRead {
                qname_hash: qh,
                seq: chim1.clone().into_boxed_slice(),
                qual_ascii: chim1_q.clone().into_boxed_slice(),
                is_tumor: true,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(846),
                aln_end: Pos1(905),
                clip_on_expected_side: 60,
                sa_matched: true,
            });
        }
        let ev_t2 = SideWindowEvidence {
            refined_pos: Pos1(905),
            ref_seq: chr5_ext[304..].to_vec(),
            ref_start: Pos1(305),
            consensus_tail: Vec::new(),
            tumor_frags: BTreeMap::new(),
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: Vec::new(),
            normal_pileup_obs: Vec::new(),
            retained_reads: Vec::new(),
        };
        let built_som = evaluate_and_build_bnd_event(
            &cand,
            "chr1",
            "chr5",
            &ev_t1,
            &ev_t2,
            &BTreeMap::new(),
            true,
            true,
            &cfg,
        )
        .expect("somatic BND event");
        assert_eq!(built_som.bp1.normal_sr, 0);
        assert_eq!(built_som.bp1.normal_sp, 1);
        assert_eq!(built_som.status, "LikelySomatic");

        // 3. `build_rescued_ins_from_scored_haplotypes` with `imprecise = false` and
        //    `sv_len = 5_000 > MAX_CONTIG_LEN` promotes `final_imprecise = true` BEFORE `status`
        //    (emitting `"LikelySomatic"`, never `"StrongSomatic"`):
        let ins_seq = &FLT3_CHR13_REF_468[150..210];
        let (r_hap, a_hap) = build_haplotype_pair(
            FLT3_CHR13_REF_468,
            Pos1(1),
            Pos1(230),
            &FLT3_CHR13_REF_468[229..230],
            &[&FLT3_CHR13_REF_468[229..230], ins_seq].concat(),
            120,
        )
        .unwrap();
        let a_mid = a_hap.len() / 2;
        let a_read_seq = &a_hap[(a_mid - 65)..(a_mid + 65)];
        let a_read_q = &qual_151[..a_read_seq.len()];
        let srs: Vec<ScoreRead<'_>> = (0..4)
            .map(|i| ScoreRead::tumor(a_read_seq, QualSlice::Phred33(a_read_q), i % 2 == 1, 60))
            .collect();
        let metas: Vec<RescuedCandidateMeta<'_>> = (0..4)
            .map(|_| RescuedCandidateMeta {
                qual_ascii: a_read_q,
                is_unplaced_oea: false,
            })
            .collect();
        let score_cfg = SvScoreConfig {
            min_score_margin: PASS2_MIN_SCORE_MARGIN,
            min_alt_reads: 2,
            min_mean_mapq: 10.0,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let promoted_sym = build_rescued_ins_from_scored_haplotypes(
            0,
            "chr13",
            Pos1(230),
            FLT3_CHR13_REF_468[229..230].to_vec(),
            [&FLT3_CHR13_REF_468[229..230], ins_seq].concat(),
            5_000,
            false,
            &r_hap,
            &a_hap,
            &srs,
            &metas,
            30,
            13,
            13,
            30,
            15,
            15,
            &score_cfg,
            true,
            &cfg,
            None,
        )
        .expect("rescued large symbolic <INS>");
        assert!(promoted_sym.imprecise);
        assert!(promoted_sym.is_symbolic_ins());
        assert_eq!(promoted_sym.status, "LikelySomatic");
    }

    /// Real-data provenance:
    /// Verbatim `C08-D3 SRR15006376` *FLT3* exon 14 reference (`FLT3_CHR13_REF_468`), bilateral OEA
    /// anchors, `+75 bp` ITD unplaced mates (`SRR15006376.1172037`, `SRR15006376.1300912`,
    /// `SRR15006376.1338164`, `SRR15006376.321002`), and `SRR15006376.65` / `SRR15006376.545`
    /// unbridged novel sequences (`scratch/m0/m0_itd_calr.json` & `scratch/m0/m0_bnd_ont.json`).
    ///
    /// Verifies:
    /// 1. Unbridged `> 4,096 bp` `<INS>` fallback rejects `>= 4` `N`-masked or low-Phred (`Q = 2 < 10`)
    ///    unplaced mates (`0` false-positive `<INS>` calls);
    /// 2. Exon-edge `OeaInsLocus` BED overlap pre-filter retains assembled `ev.pos` inside the exon
    ///    even when one OEA anchor shifts `locus.pos_est` a few bp into the flanking intron, while
    ///    still rejecting unbridged fallback calls whose `locus.pos_est` lies outside the BED exon.
    #[test]
    fn unbridged_oea_ins_fallback_rejects_all_n_and_low_q_mates_and_prefilters_exon_edge() {
        let dir = tempfile::tempdir().unwrap();
        let contigs_raw: &[(&'static str, &[u8])] = &[("chr13", FLT3_CHR13_REF_468)];
        let fa_path = dir.path().join("flt3_oea_guard.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table =
            contig_table_from_slice(&[("chr13".to_string(), FLT3_CHR13_REF_468.len() as u32)]);
        let map_p = |grch38_pos: u32| -> u32 { grch38_pos - 28_033_853 + 1 };

        let bilateral_anchors = vec![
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
                seq: &FLT3_CHR13_REF_468
                    [(map_p(28_033_973) as usize - 1)..(map_p(28_033_973) as usize - 1 + 150)],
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
                seq: &FLT3_CHR13_REF_468
                    [(map_p(28_033_994) as usize - 1)..(map_p(28_033_994) as usize - 1 + 150)],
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
                seq: &FLT3_CHR13_REF_468
                    [(map_p(28_034_150) as usize - 1)..(map_p(28_034_150) as usize - 1 + 150)],
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEAA",
                sa: None,
                mc: None,
                mq: None,
            },
            TestReadSpec {
                qname: "SRR15006414.8812",
                flags: 89,
                rname: Some("chr13"),
                pos1: Some(map_p(28_034_160)),
                mapq: Some(60),
                cigar: "150M",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: &FLT3_CHR13_REF_468
                    [(map_p(28_034_160) as usize - 1)..(map_p(28_034_160) as usize - 1 + 150)],
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEAEEEEEEEEEAEAEEEEEEEEEEEEEAEE<EEEEEEEEEEEAEEEE<EEEEEEAEEEEAEEEEEE6EEAA",
                sa: None,
                mc: None,
                mq: None,
            },
        ];

        let mut graph = GlobalSvGraph::new();
        let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(FLT3_CHR13_REF_468.len() as u32));
        for spec in &bilateral_anchors {
            sk.observe_record(&spec.to_sam_record(), true, true, false, |_| Some(0));
        }
        graph.merge_tile_sketch(sk);
        let loci = graph.collect_oea_ins_loci();
        assert_eq!(loci.len(), 1);
        assert!(loci[0].is_bilateral);

        // 1A. All-`N` unplaced mates (`active_bases == 0 < 30`) -> MUST NOT trigger `<INS>` fallback!
        let n_masked_100: &[u8] = &[b'N'; 100];
        let hi_q_100: &[u8] = &[b'F'; 100];
        let low_q2_150: &[u8] = &[b'#'; 150]; // Phred `Q = 2 < min_base_q (10)`!
        let novel_seq_150: &[u8] = &HG008_SV136_CHR20_201[0..150]; // Verbatim `chr20` DNA unrelated to `chr13`

        let mut all_n_specs = bilateral_anchors.clone();
        let mut low_q_specs = bilateral_anchors;
        for qn in [
            "SRR15006376.65",
            "SRR15006376.545",
            "SRR15006414.2391",
            "SRR15006414.8812",
        ] {
            all_n_specs.push(TestReadSpec {
                qname: qn,
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: n_masked_100,
                qual: hi_q_100,
                sa: None,
                mc: None,
                mq: None,
            });
            low_q_specs.push(TestReadSpec {
                qname: qn,
                flags: 141,
                rname: None,
                pos1: None,
                mapq: None,
                cigar: "*",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: novel_seq_150,
                qual: low_q2_150,
                sa: None,
                mc: None,
                mq: None,
            });
        }
        let all_n_bam = dir.path().join("oea_all_n.bam");
        let low_q_bam = dir.path().join("oea_low_q.bam");
        let valid_novel_bam = dir.path().join("oea_valid_novel.bam");
        write_indexed_bam(&all_n_bam, contigs_raw, all_n_specs);
        write_indexed_bam(&low_q_bam, contigs_raw, low_q_specs.clone());

        let mut valid_novel_specs = low_q_specs;
        for spec in &mut valid_novel_specs[4..] {
            spec.qual = &[b'F'; 150];
        }
        write_indexed_bam(&valid_novel_bam, contigs_raw, valid_novel_specs);

        let full_cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut ref_cache = Reference::new();
        let out_all_n = run_pass2_single(
            &graph,
            all_n_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert!(
            out_all_n.rescued_ins.is_empty(),
            "all-N unplaced mates must never trigger unbridged <INS> fallback"
        );

        let out_low_q = run_pass2_single(
            &graph,
            low_q_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert!(
            out_low_q.rescued_ins.is_empty(),
            "low-Q (Q=2 < min_base_q=10) unplaced mates must never trigger unbridged <INS> fallback"
        );

        // Positive control (`Q = 37 >= 10` on the same 4 novel mates):
        // - Unrestricted BED -> rescued as `IMPRECISE` `<INS>` at `loci[0].pos_est`;
        // - Exon-edge BED `[pos_est + 5, 468]` (overlapping `[window_start, window_end]` while
        //   excluding `pos_est`) -> unbridged fallback rejected because `pos_est` is outside BED!
        let out_valid = run_pass2_single(
            &graph,
            valid_novel_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert_eq!(out_valid.rescued_ins.len(), 1);
        assert!(out_valid.rescued_ins[0].is_symbolic_ins());

        let mut exon_excluding_pos_est = BTreeMap::new();
        exon_excluding_pos_est.insert(0u32, vec![(loci[0].pos_est.0 + 5, 468)]);
        let out_outside_exon = run_pass2_single(
            &graph,
            valid_novel_bam.to_str().unwrap(),
            &contig_table,
            &exon_excluding_pos_est,
            &BTreeMap::new(),
            &mut ref_cache,
            &full_cfg,
        )
        .unwrap();
        assert!(
            out_outside_exon.rescued_ins.is_empty(),
            "unbridged fallback must enforce exact BED containment at locus.pos_est"
        );
    }

    /// Real-data provenance:
    /// Verbatim `HG008 SV_8 / SV_195` (`HG008_SV8_CHR2_BP1_201` + `HG008_SV8_CHR2_BP2_201`,
    /// `MinusMinus` `[p[t` inversion with `SA:Z:` split reads from `C03-D1_HG008_T_195x.cram`) and
    /// `HG008 SV_140 / SV_187` (`HG008_SV140_CHR19_BP1_351` + `HG008_SV1_CHR1_201` +
    /// `HG008_SV187_CHR19_BP2_401`, `MinusPlus` DP-only Alu-Alu tandem duplication).
    ///
    /// Verifies Fix A in Pass 2:
    /// 1. `< 50 bp` (`35 bp`) intra-chr same-strand (`--` and `++`) DP pairs are rejected by
    ///    [`match_record_dp_to_cluster`];
    /// 2. `65 bp` (`< MIN_IMPRECISE_INTRA_SAME_STRAND_SPAN_BP = 500 bp`) intra-chr same-strand
    ///    (`MinusMinus` and `PlusPlus`) DP-only (`4` high-MAPQ DP pairs, `0` SR) clusters are
    ///    rejected in `!precise_verified` `dp_ok`, whereas `>= 500 bp` (`550 bp`) same-strand
    ///    DP-only clusters pass as `IMPRECISE`;
    /// 3. `HG008 SV_8 / SV_195` (`201 bp < 500 bp` local intra-chr `MinusMinus` verified precisely
    ///    by `2` SR + `1` DP) and `HG008 SV_140 / SV_187` (`MinusPlus` DP-only) both pass.
    #[test]
    fn sub_50bp_same_strand_dp_and_65bp_imprecise_rejected_while_hg008_sv8_sv195_and_sv140_sv187_pass(
    ) {
        assert_eq!(MIN_IMPRECISE_INTRA_SAME_STRAND_SPAN_BP, 500);

        let dir = tempfile::tempdir().unwrap();
        // Build `chr2` (`804 bp` = `2x` `(BP1_201 + BP2_201)`) so both `65 bp`, `201 bp` (`SV_8/195`),
        // and `550 bp` intra-chromosomal spans fit cleanly on real GIABv3 `chr2` DNA:
        let chr2_seq: &'static [u8] = Box::leak(
            [
                HG008_SV8_CHR2_BP1_201,
                HG008_SV8_CHR2_BP2_201,
                HG008_SV8_CHR2_BP1_201,
                HG008_SV8_CHR2_BP2_201,
            ]
            .concat()
            .into_boxed_slice(),
        );
        let mut chr19_seq = Vec::new();
        chr19_seq.extend_from_slice(HG008_SV140_CHR19_BP1_351);
        for _ in 0..10 {
            chr19_seq.extend_from_slice(HG008_SV1_CHR1_201);
        }
        let bp2_base_off = chr19_seq.len() as u32;
        chr19_seq.extend_from_slice(HG008_SV187_CHR19_BP2_401);

        let contigs_raw: &[(&'static str, &[u8])] = &[("chr2", chr2_seq), ("chr19", &chr19_seq)];
        let fa_path = dir.path().join("fix_a_pass2.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table = contig_table_from_slice(&[
            ("chr2".to_string(), chr2_seq.len() as u32),
            ("chr19".to_string(), chr19_seq.len() as u32),
        ]);

        // 1. Direct `match_record_dp_to_cluster` `< 50 bp` (`35 bp`) intra-chr same-strand rejection:
        let cand_mm_short = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(101),
            tid2: 0,
            bp2_est: Pos1(136),
            orient: BndOrientation::MinusMinus,
            tumor_sr: 0,
            tumor_dp: 4,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let dp_rev_35 = TestReadSpec {
            qname: "HG008:SV8:DP_35BP",
            flags: 113,
            rname: Some("chr2"),
            pos1: Some(101),
            mapq: Some(60),
            cigar: "100M",
            rnext: Some("="),
            pnext1: Some(136),
            tlen: 35,
            seq: &HG008_SV8_CHR2_BP1_201[100..200],
            qual: &[b'F'; 100],
            sa: None,
            mc: Some("100M"),
            mq: Some(60),
        };
        assert!(
            !match_record_dp_to_cluster(
                &dp_rev_35.to_sam_record(),
                0,
                Pos1(101),
                200,
                &cand_mm_short,
                "chr2",
                "chr2",
                500,
                1_000,
            ),
            "< 50 bp (35 bp) intra-chr `--` DP read must be rejected in Pass 2 cluster matching"
        );

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let n_empty_bam = dir.path().join("n_empty.bam");
        write_indexed_bam(&n_empty_bam, contigs_raw, Vec::new());

        // 2. `65 bp` (`101 <-> 166`, `< 500 bp`) intra-chr `MinusMinus` & `PlusPlus` DP-only (`5` DP pairs, `0` SR):
        //    Pass 1 admits (`65 >= 50`), Pass 2 `!precise_verified` `dp_ok` REJECTS (`65 < 500`, even at `sp = 5`)!
        let mut dp65_specs = Vec::new();
        for i in 0..5u32 {
            let p1 = 101 + i;
            let p2 = 166 + i;
            let qn_mm = format!("HG008:CHR2:MM65:{i}");
            let qn_pp = format!("HG008:CHR2:PP65:{i}");
            for (qn, fl1, fl2) in [
                (
                    Box::leak(qn_mm.into_boxed_str()) as &'static str,
                    113u16,
                    177u16,
                ),
                (
                    Box::leak(qn_pp.into_boxed_str()) as &'static str,
                    65u16,
                    129u16,
                ),
            ] {
                dp65_specs.push(TestReadSpec {
                    qname: qn,
                    flags: fl1,
                    rname: Some("chr2"),
                    pos1: Some(p1),
                    mapq: Some(60),
                    cigar: "90M",
                    rnext: Some("="),
                    pnext1: Some(p2),
                    tlen: 65,
                    seq: &chr2_seq[(p1 as usize - 1)..(p1 as usize - 1 + 90)],
                    qual: &[b'F'; 90],
                    sa: None,
                    mc: Some("90M"),
                    mq: Some(60),
                });
                dp65_specs.push(TestReadSpec {
                    qname: qn,
                    flags: fl2,
                    rname: Some("chr2"),
                    pos1: Some(p2),
                    mapq: Some(60),
                    cigar: "90M",
                    rnext: Some("="),
                    pnext1: Some(p1),
                    tlen: -65,
                    seq: &chr2_seq[(p2 as usize - 1)..(p2 as usize - 1 + 90)],
                    qual: &[b'F'; 90],
                    sa: None,
                    mc: Some("90M"),
                    mq: Some(60),
                });
            }
        }
        let dp65_bam = dir.path().join("dp65.bam");
        write_indexed_bam(&dp65_bam, contigs_raw, dp65_specs.clone());
        let mut g_dp65 = GlobalSvGraph::new();
        let mut sk_dp65 = TileSvSketch::new(0, Pos1(1), Pos1(chr2_seq.len() as u32));
        for r in &dp65_specs {
            sk_dp65.observe_record(&r.to_sam_record(), true, false, false, |_| Some(0));
        }
        g_dp65.merge_tile_sketch(sk_dp65);
        assert_eq!(
            g_dp65.finalize_clusters(&BTreeMap::new()).len(),
            2,
            "65 bp >= 50 bp DP clusters must enter Pass 2 so SR-backed inversions remain eligible"
        );
        let mut ref_cache = Reference::new();
        let out_dp65 = run_pass2_somatic(
            &g_dp65,
            dp65_bam.to_str().unwrap(),
            n_empty_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert!(
            out_dp65.bnd_pairs.is_empty(),
            "65 bp (< 500 bp) DP-only intra-chr ++/-- IMPRECISE clusters must be rejected"
        );

        // 3. `550 bp` (`101 <-> 651 >= 500 bp`) intra-chr `MinusMinus` DP-only + verbatim `HG008 SV_8 / SV_195`
        //    (`101 <-> 302`, `201 bp < 500 bp` SR-verified precise `MinusMinus`) + verbatim `HG008 SV_140 / SV_187`
        //    (`chr19` `MinusPlus` DP-only `4` pairs): ALL THREE MUST PASS!
        let map_bp1 = |gpos: u32| -> u32 { gpos - 11_196_040 + 1 };
        let map_bp2 = |gpos: u32| -> u32 { bp2_base_off + (gpos - 11_218_759) + 1 };
        let mut combined_specs = vec![
            // Verbatim `HG008 SV_8 / SV_195` (`chr2:101 <-> chr2:302`, `2` SR molecules + `1` DP):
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
                seq: b"TTGTAAGAAACAGAAAAAAAAAAAACAGTGTTTTGCCACACACTCTCCATAGCACACATTACCTCTAGTC",
                qual: b",FFF,:,FF,F,F,::,FFFFFFFFFF:F,FF,F:FFF,:FFFFFF,F,FFFFFF::FFFFF:F:F,FFF",
                sa: Some("chr2,101,+,76S75M,60,1;".to_string()),
                mc: Some("90M"),
                mq: None,
            },
            // Verbatim `HG008 SV_140 / SV_187` (`4` high-MAPQ `MinusPlus` DP pairs on `chr19`):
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
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:1172:10348:16626",
                flags: 81,
                rname: Some("chr19"),
                pos1: Some(map_bp1(11_196_219)),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(map_bp2(11_218_862)),
                tlen: 2436,
                seq: b"TAGCTAATTCTGTATTTTTAGTAGAGATGGTGTTTCTCCATGTTGGTCAGGCTGGTCTCGAACTCCTGACCTCAGGTGATCCGCCCGCCTTGGCCTCCCAAAGTGCTGGGATTACAGGCATGAGCCACTGCACCCAGCCTAACATCAACTC",
                qual: b"FFF:FFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00433:815:HM22JDSX7:2:1172:10348:16626",
                flags: 161,
                rname: Some("chr19"),
                pos1: Some(map_bp2(11_218_862)),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("="),
                pnext1: Some(map_bp1(11_196_219)),
                tlen: -2436,
                seq: b"AAAAAAAAATCACTTTTTTTTTTTTTTTTTTTTTTGAGGCGGAGTCTCACTCTGTTGCCCAGGCTGGAGTGCAGTAGAATGATCCTGGCTCACCACAACATCCGCCTCCCAGGTTCGAGTGATTCACCTGCCTAAGCCACCCAAGTAGCTG",
                qual: b"FFFFFFFF,FFF,FFFFFFFFFFFFFFFFFFFFFF,FF:FFF:,F,,:F,,,F,FFF:FF:,F,,,:,FFFF,FF,:FFFFF:F,,F,F:F,F,FFFFF,FFFFFF:,:,,FFF::,:FFF:FF:,F,FFF,F,:,FF,:FF:,:,F,F:F",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
        ];
        // Add `550 bp` (`150 <-> 700 >= 500 bp`) intra-chr `PlusPlus` DP-only (`5` pairs) on `chr2`:
        for i in 0..5u32 {
            let p1 = 60 + i; // `aln_end = p1 + 89 = 149..152`
            let p2 = 610 + i; // `mate_end = p2 + 89 = 699..702` (`span = 550 >= 500`!)
            let qn: &'static str = Box::leak(format!("HG008:CHR2:PP550:{i}").into_boxed_str());
            combined_specs.push(TestReadSpec {
                qname: qn,
                flags: 65,
                rname: Some("chr2"),
                pos1: Some(p1),
                mapq: Some(60),
                cigar: "90M",
                rnext: Some("="),
                pnext1: Some(p2),
                tlen: 550,
                seq: &chr2_seq[(p1 as usize - 1)..(p1 as usize - 1 + 90)],
                qual: &[b'F'; 90],
                sa: None,
                mc: Some("90M"),
                mq: Some(60),
            });
            combined_specs.push(TestReadSpec {
                qname: qn,
                flags: 129,
                rname: Some("chr2"),
                pos1: Some(p2),
                mapq: Some(60),
                cigar: "90M",
                rnext: Some("="),
                pnext1: Some(p1),
                tlen: -550,
                seq: &chr2_seq[(p2 as usize - 1)..(p2 as usize - 1 + 90)],
                qual: &[b'F'; 90],
                sa: None,
                mc: Some("90M"),
                mq: Some(60),
            });
        }

        let pos_bam = dir.path().join("pos_controls.bam");
        write_indexed_bam(&pos_bam, contigs_raw, combined_specs.clone());
        let mut g_pos = GlobalSvGraph::new();
        for (tid, cname, clen) in [
            (0u32, "chr2", chr2_seq.len() as u32),
            (1u32, "chr19", chr19_seq.len() as u32),
        ] {
            let mut sk = TileSvSketch::new(tid, Pos1(1), Pos1(clen));
            for r in &combined_specs {
                if r.rname == Some(cname) {
                    sk.observe_record(&r.to_sam_record(), true, false, false, |n| match n {
                        "chr2" => Some(0),
                        "chr19" => Some(1),
                        _ => None,
                    });
                }
            }
            g_pos.merge_tile_sketch(sk);
        }
        let out_pos = run_pass2_somatic(
            &g_pos,
            pos_bam.to_str().unwrap(),
            n_empty_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(out_pos.bnd_pairs.len(), 3);
        // 1. Verbatim `SV_8 / SV_195` (`chr2:101 <-> chr2:302`, `imprecise == false`):
        assert_eq!(out_pos.bnd_pairs[0].bp1.alt, "[chr2:302[ATGAGGC");
        assert_eq!(out_pos.bnd_pairs[0].bp2.alt, "[chr2:101[CCTCATT");
        assert!(!out_pos.bnd_pairs[0].bp1.imprecise);
        // 2. `550 bp >= 500 bp` intra-chr `PlusPlus` DP-only (`imprecise == true`):
        assert_eq!(out_pos.bnd_pairs[1].bp1.orient, BndOrientation::PlusPlus);
        assert!(out_pos.bnd_pairs[1].bp1.imprecise);
        // 3. Verbatim `SV_140 / SV_187` (`chr19`, `MinusPlus` DP-only `imprecise == true`):
        assert_eq!(out_pos.bnd_pairs[2].bp1.chrom, "chr19");
        assert_eq!(out_pos.bnd_pairs[2].bp1.orient, BndOrientation::MinusPlus);
        assert!(out_pos.bnd_pairs[2].bp1.imprecise);
    }

    /// Real-data provenance:
    /// Verbatim `HG008` `SV_1` (`chr1 <-> chr5`), `SV_8 / SV_195` (`chr2 <-> chr2`),
    /// `SV_26 / SV_93` (`chr3 <-> chr11`), and `SV_136` (`chr18 <-> chr20`) reference slices and
    /// split/spanning reads (`scratch/m0/m0_bnd_ont.json`) across `BAM + CRAM` inputs.
    ///
    /// Verifies Copilot 5064591183:
    /// 1. Parameterized [`run_pass2_internal`] with a tiny `max_retained_bytes` budget forces
    ///    `>= 2` Wave A -> Wave B batch flushes (including mid-`tid1` CRAM pin drop & re-pin across
    ///    multiple `chr1` clusters), bounds `peak_retained_bytes <= max_retained_bytes`, and
    ///    produces **exact `Pass2Output` parity** vs `MAX_PASS2_RETAINED_READ_BYTES` (`128 MiB`),
    ///    including deterministic `(!imprecise, vd, sr, Reverse(idx))` tie-breaking across batches;
    /// 2. Single-window [`stream_and_analyze_side_window`] caps `base_meta_bytes + retained_reads <= max_window_bytes`,
    ///    prioritizing Tier-1 junction reads ahead of Tier-2 spanners.
    #[test]
    fn tiny_max_retained_bytes_forces_multiple_wave_b_flushes_bounds_peak_and_matches_128_mib() {
        let dir = tempfile::tempdir().unwrap();
        // `chr1` holds TWO `SV_1` segments separated by `2,010 bp` real GIABv3 spacer so `tid1 = 0`
        // has 2 distinct Wave A clusters (`bp1 = 101` and `bp1 = 2,312`), exercising mid-`tid1`
        // CRAM pin drop & re-pin when `max_retained_bytes` flushes between them!
        let mut chr1_two = Vec::new();
        chr1_two.extend_from_slice(HG008_SV1_CHR1_201);
        for _ in 0..10 {
            chr1_two.extend_from_slice(HG008_SV26_CHR3_201);
        }
        let c1_second_off = chr1_two.len() as u32; // 2,211 (second `SV_1` block starts at `2,212`, bp at `2,312`)
        chr1_two.extend_from_slice(HG008_SV1_CHR1_201);

        let chr2_seq = [HG008_SV8_CHR2_BP1_201, HG008_SV8_CHR2_BP2_201].concat();
        let contigs_raw: &[(&'static str, &[u8])] = &[
            ("chr1", &chr1_two),
            ("chr2", &chr2_seq),
            ("chr3", HG008_SV26_CHR3_201),
            ("chr5", HG008_SV1_CHR5_201),
            ("chr11", HG008_SV26_CHR11_201),
            ("chr18", HG008_SV136_CHR18_201),
            ("chr20", HG008_SV136_CHR20_201),
        ];
        let fa_path = dir.path().join("hg008_wave_flush.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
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

        let reads = vec![
            // Cluster 1 on `chr1` (`tid1 = 0`, `bp1 = 101 -> chr5:101`):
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
            // Cluster 2 ALSO on `chr1` (`tid1 = 0`, `bp1 = 2,312 -> chr5:101`, forcing mid-`chr1` CRAM flush!):
            TestReadSpec {
                qname: "HG008:SV1_SECOND:SR1",
                flags: 147,
                rname: Some("chr1"),
                pos1: Some(c1_second_off + 17),
                mapq: Some(60),
                cigar: "85M66S",
                rnext: Some("chr1"),
                pnext1: Some(c1_second_off + 1),
                tlen: -101,
                seq: b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
                qual: b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                sa: Some("chr5,36,+,66M85S,60,0;".to_string()),
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "HG008:SV1_SECOND:SR2",
                flags: 129,
                rname: Some("chr1"),
                pos1: Some(c1_second_off + 15),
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
            // Cluster 3 (`SV_8 / SV_195` on `chr2:101 <-> chr2:302`):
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
            // Cluster 4 (`SV_26 / SV_93` on `chr3:101 <-> chr11:101`):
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
            // Cluster 5 (`SV_136` on `chr18:101 <-> chr20:101`):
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

        // Write as CRAM so mid-`tid1` Wave B flushes directly exercise CRAM contig pin drop & re-pin!
        let tumor_cram = dir.path().join("tumor_wave_flush.cram");
        let _ = write_indexed_cram(&tumor_cram, &fa_path, contigs_raw, reads.clone());
        let normal_cram = dir.path().join("normal_wave_flush.cram");
        let _ = write_indexed_cram(&normal_cram, &fa_path, contigs_raw, Vec::new());

        let mut graph = GlobalSvGraph::new();
        for (tid_idx, &(cname, cseq)) in contigs_raw.iter().enumerate() {
            let mut sk = TileSvSketch::new(tid_idx as u32, Pos1(1), Pos1(cseq.len() as u32));
            for spec in &reads {
                if spec.rname == Some(cname) {
                    sk.observe_record(&spec.to_sam_record(), true, false, false, tid_of);
                }
            }
            graph.merge_tile_sketch(sk);
        }
        let cands = graph.finalize_clusters(&BTreeMap::new());
        assert_eq!(cands.len(), 5);

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };

        // 1. Baseline `128 MiB` run (`1` Wave B flush at end of Wave A):
        let mut ref_128m = Reference::new();
        let (out_128m, stats_128m) = run_pass2_internal(
            &graph,
            tumor_cram.to_str().unwrap(),
            normal_cram.to_str().unwrap(),
            true,
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_128m,
            MAX_PASS2_RETAINED_READ_BYTES,
            &cfg,
        )
        .unwrap();
        assert_eq!(out_128m.bnd_pairs.len(), 5);
        assert_eq!(stats_128m.wave_b_flushes, 1);

        // Measure the single largest `ev1` window (~3-5 KiB) so `tiny_max_bytes` fits any `1` window
        // without truncating reads while `2` windows exceed `tiny_max_bytes` (forcing `5` Wave B flushes!):
        let mut max_single_ev1_bytes = 0usize;
        for cand in &cands {
            let (c1, l1) = contig_table.get(&cand.tid1).unwrap();
            let (c2, _) = contig_table.get(&cand.tid2).unwrap();
            let lo = cand.bp1_est.0.saturating_sub(PASS2_WINDOW_FLANK_BP).max(1);
            let hi = cand
                .bp1_est
                .0
                .saturating_add(PASS2_WINDOW_FLANK_BP)
                .min(*l1)
                .max(lo);
            let mut rtmp = Reference::new();
            let (rseq, rstart) = load_pinned_reference_window(&mut rtmp, c1, *l1, lo, hi, &cfg)
                .unwrap()
                .unwrap();
            let ev = stream_and_analyze_side_window(
                true,
                cand,
                c1,
                c2,
                Pos1(lo),
                Pos1(hi),
                rseq,
                rstart,
                tumor_cram.to_str().unwrap(),
                normal_cram.to_str().unwrap(),
                true,
                1_000,
                1_000,
                MAX_PASS2_SCAN_READS,
                MAX_PASS2_RETAINED_READ_BYTES,
                &cfg,
            )
            .unwrap();
            max_single_ev1_bytes = max_single_ev1_bytes.max(ev.approx_bytes());
        }
        let tiny_max_bytes = max_single_ev1_bytes + 64;
        assert!(
            tiny_max_bytes < stats_128m.peak_retained_bytes,
            "tiny_max_bytes ({tiny_max_bytes}) must be well below unbatched peak ({})",
            stats_128m.peak_retained_bytes
        );

        let mut ref_tiny = Reference::new();
        let (out_tiny, stats_tiny) = run_pass2_internal(
            &graph,
            tumor_cram.to_str().unwrap(),
            normal_cram.to_str().unwrap(),
            true,
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_tiny,
            tiny_max_bytes,
            &cfg,
        )
        .unwrap();
        assert!(
            stats_tiny.wave_b_flushes >= 2,
            "expected >= 2 Wave B flushes under tiny budget, got {}",
            stats_tiny.wave_b_flushes
        );
        assert!(
            stats_tiny.peak_retained_bytes <= tiny_max_bytes,
            "peak_retained_bytes ({}) exceeded tiny_max_bytes ({tiny_max_bytes})",
            stats_tiny.peak_retained_bytes
        );
        assert_eq!(
            out_tiny, out_128m,
            "tiny max_retained_bytes batched Wave A/B output must match 128 MiB byte-for-byte"
        );

        // 2. Single-window cap (`base_meta_bytes + retained_reads <= max_window_bytes`) in
        //    `stream_and_analyze_side_window` when `max_window_bytes` allows only 1 retained read:
        let mut rtmp = Reference::new();
        let (rseq1, rstart1) =
            load_pinned_reference_window(&mut rtmp, "chr1", chr1_two.len() as u32, 1, 650, &cfg)
                .unwrap()
                .unwrap();
        let one_read_cap =
            SideWindowEvidence::metadata_approx_bytes(rseq1.len(), 80, 2, 0, 4, 0) + 420;
        let ev_capped = stream_and_analyze_side_window(
            true,
            &cands[0],
            "chr1",
            "chr5",
            Pos1(1),
            Pos1(650),
            rseq1,
            rstart1,
            tumor_cram.to_str().unwrap(),
            "",
            false,
            1_000,
            1_000,
            MAX_PASS2_SCAN_READS,
            one_read_cap,
            &cfg,
        )
        .unwrap();
        assert!(
            ev_capped.approx_bytes() <= one_read_cap,
            "single window approx_bytes ({}) must respect max_window_bytes ({one_read_cap})",
            ev_capped.approx_bytes()
        );
        assert_eq!(ev_capped.retained_reads.len(), 1);
        assert!(
            ev_capped.retained_reads[0].sa_matched,
            "Tier-1 SA junction read must be retained first under tight single-window byte cap"
        );
    }

    /// Real-data provenance (`scratch/m0/m0_bnd_ont.json`, `HG008 SV_1` `chr1 <-> chr5`):
    /// Verifies Wave A pre-checks `window_trips_crai_sink` on BOTH Side 1 (`chrom1`) AND Side 2
    /// (`chrom2`) before pinning/loading/decoding `chrom1`:
    /// 1. Single-sample: clean `chr1` + CRAI-sunk `chr5` (`>= 64` overlapping slices) ->
    ///    `windows_sunk == 1`, `windows_refined == 0`, `wave_b_flushes == 0`, `peak_retained_bytes == 0`;
    /// 2. Somatic: clean Tumor `chr1` & `chr5` + CRAI-sunk Normal `chr5` ->
    ///    `windows_sunk == 1`, `windows_refined == 0`, `wave_b_flushes == 0`, `peak_retained_bytes == 0`;
    /// 3. Baseline control: clean Tumor & Normal CRAMs refine both windows (`windows_refined == 2`,
    ///    `windows_sunk == 0`, `bnd_pairs.len() == 1`).
    #[test]
    fn wave_a_prechecks_side2_crai_sink_before_pinning_or_decoding_chrom1() {
        let dir = tempfile::tempdir().unwrap();
        let contigs_raw: &[(&'static str, &[u8])] =
            &[("chr1", HG008_SV1_CHR1_201), ("chr5", HG008_SV1_CHR5_201)];
        let fa_path = dir.path().join("hg008_sv1_side2_sink.fa");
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
        let mut wt_reads = Vec::new();
        for idx in 0..4u8 {
            wt_reads.push(TestReadSpec {
                qname: Box::leak(format!("HG008_S2SINK_WT_C1_{idx}").into_boxed_str()),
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
                qname: Box::leak(format!("HG008_S2SINK_WT_C5_{idx}").into_boxed_str()),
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

        let mut tumor_reads = vec![sr1, sr2];
        tumor_reads.extend(wt_reads.clone());

        let clean_tumor_cram = dir.path().join("tumor_clean.cram");
        let base_t_crai = write_indexed_cram(
            &clean_tumor_cram,
            &fa_path,
            contigs_raw,
            tumor_reads.clone(),
        );
        let clean_normal_cram = dir.path().join("normal_clean.cram");
        let base_n_crai = write_indexed_cram(&clean_normal_cram, &fa_path, contigs_raw, wt_reads);

        let mut graph = GlobalSvGraph::new();
        for (tid, &(cn, cs)) in contigs_raw.iter().enumerate() {
            let mut sk = TileSvSketch::new(tid as u32, Pos1(1), Pos1(cs.len() as u32));
            for r in &tumor_reads {
                if r.rname == Some(cn) {
                    sk.observe_record(&r.to_sam_record(), true, false, false, tid_of);
                }
            }
            graph.merge_tile_sketch(sk);
        }
        assert_eq!(graph.finalize_clusters(&BTreeMap::new()).len(), 1);

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Graph,
            compat: COMPAT_OFF,
            ..Config::default()
        };

        let make_side2_sunk_copy =
            |src_cram: &Path, dst_name: &str, base_crai: &[noodles::cram::crai::Record]| {
                let dst = dir.path().join(dst_name);
                std::fs::copy(src_cram, &dst).unwrap();
                let mut dense = base_crai.to_vec();
                let ref_rec = &base_crai[0];
                for step in 0..64u32 {
                    dense.push(noodles::cram::crai::Record::new(
                        Some(1), // chr5 (Side 2!)
                        Position::new((1 + (step % 50)) as usize),
                        120,
                        ref_rec.offset(),
                        ref_rec.landmark(),
                        ref_rec.slice_length(),
                    ));
                }
                let mut crai_os = dst.as_os_str().to_os_string();
                crai_os.push(".crai");
                noodles::cram::crai::fs::write(Path::new(&crai_os), &dense).unwrap();
                dst
            };

        // 1. Single-sample: Side 1 (`chr1`) clean, Side 2 (`chr5`) CRAI-sunk in Tumor:
        let sunk_tumor_cram =
            make_side2_sunk_copy(&clean_tumor_cram, "tumor_side2_sunk.cram", &base_t_crai);
        let mut ref_cache = Reference::new();
        let (out_single, stats_single) = run_pass2_internal(
            &graph,
            sunk_tumor_cram.to_str().unwrap(),
            "",
            false,
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            MAX_PASS2_RETAINED_READ_BYTES,
            &cfg,
        )
        .unwrap();
        assert_eq!(out_single.windows_sunk, 1);
        assert_eq!(
            out_single.windows_refined, 0,
            "Wave A must skip Side 1 (chr1) without pinning/decoding when Side 2 (chr5) is a CRAI sink"
        );
        assert!(out_single.bnd_pairs.is_empty());
        assert_eq!(stats_single.wave_b_flushes, 0);
        assert_eq!(stats_single.peak_retained_bytes, 0);

        // 2. Somatic: Tumor clean on both sides, Side 2 (`chr5`) CRAI-sunk in Matched Normal:
        let sunk_normal_cram =
            make_side2_sunk_copy(&clean_normal_cram, "normal_side2_sunk.cram", &base_n_crai);
        let (out_somatic, stats_somatic) = run_pass2_internal(
            &graph,
            clean_tumor_cram.to_str().unwrap(),
            sunk_normal_cram.to_str().unwrap(),
            true,
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            MAX_PASS2_RETAINED_READ_BYTES,
            &cfg,
        )
        .unwrap();
        assert_eq!(out_somatic.windows_sunk, 1);
        assert_eq!(
            out_somatic.windows_refined, 0,
            "Somatic Wave A must skip Side 1 (chr1) when Normal Side 2 (chr5) is a CRAI sink"
        );
        assert!(out_somatic.bnd_pairs.is_empty());
        assert_eq!(stats_somatic.wave_b_flushes, 0);
        assert_eq!(stats_somatic.peak_retained_bytes, 0);

        // 3. Baseline control: both Tumor and Normal clean -> refines both sides (`2`) and calls SV_1:
        let (out_clean, stats_clean) = run_pass2_internal(
            &graph,
            clean_tumor_cram.to_str().unwrap(),
            clean_normal_cram.to_str().unwrap(),
            true,
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            MAX_PASS2_RETAINED_READ_BYTES,
            &cfg,
        )
        .unwrap();
        assert_eq!(out_clean.windows_sunk, 0);
        assert_eq!(out_clean.windows_refined, 2);
        assert_eq!(out_clean.bnd_pairs.len(), 1);
        assert_eq!(stats_clean.wave_b_flushes, 1);
    }

    /// Real-data provenance (`AGENTS.md §0c`):
    /// - `C08-D3_AML_WT_bwa_SRR15006427.cram` + `GRCh38.d1.vd1.fa` (`chr13:28022780-28023030` &
    ///   `chr13:28024750-28025050`): `4` verbatim unmarked PCR-duplicate discordant pairs
    ///   (`SRR15006427.{466879,895335,2488445,3281060}`, `40M <-> 100M19S/100M20S`) that previously
    ///   emitted `2/2` WT `PASS` `IMPRECISE` `VD=4` single-strand (`ALD=0,4` / `4,0`) false-positive
    ///   `BND`s at `-f 0.005`;
    /// - `C03-D1_HG008_T_195x.cram` + `GRCh38_GIABv3.fasta` (`chr1:214258380-214258580` &
    ///   `chr21:25990340-25990540`): `4` verbatim NovaSeq pad-hopping optical-duplicate `151M`
    ///   `MinusMinus` discordant pairs (`A00593:751:HVWWFDSX7:2:1435:*`) from `HG008 4D` negative
    ///   control `VRBND_7` (`chr1:214258409 [chr21:25990368[C`, `PASS` `LikelySomatic` `IMPRECISE`
    ///   `VD=4` `ALD=0,4`).
    ///
    /// Verifies:
    /// 1. Single-sample `SRR15006427` WT `VD=4` single-strand `IMPRECISE` cluster (admitted by Pass 1)
    ///    is rejected in Pass 2 (`0` `BND`s emitted at `-f 0.005`);
    /// 2. Somatic `HG008 4D` `VRBND_7` `VD=4` single-strand `IMPRECISE` cluster (admitted by Pass 1)
    ///    is rejected in Pass 2 (`0` `BND`s emitted);
    /// 3. Direct [`evaluate_and_build_bnd_event`] boundary check on the real `HG008 4D` `chr1`/`chr21`
    ///    reference slices rejects single-strand `VD=4`, accepts bidirectional (`ALD=2,2` on both
    ///    breakends) `VD=4`, and accepts single-strand `VD=5`.
    #[test]
    fn single_strand_vd4_imprecise_bnd_fps_srr15006427_wt_and_hg008_4d_neg_ctrl_rejected() {
        const SRR6427_CHR13_28022780_251: &[u8] = b"GGAAAGGCAGTTCAAAAAGAGTGCAAAATTGGGGTAGAGACATGGTTCACGGCAGGCTCCAGGGCCTTACCAACGAATGGATCTGGGGTTAGCAACAGAGGAGGCAGTGAGCCTGCAGGACTGCTGCCAGCCCACAGCACGCAGGGTGAGAATTAGACAAAGACACTCAGGGTGGCTGGCTCGGTTTCAGCCTCCTCTCATCCCCTGGGTTGAATGCCCACATGCAGGGCACAACCTGAACAGCCGTTCTG";
        const SRR6427_CHR13_28024750_301: &[u8] = b"TTAGCAAATTTTAAAATGCTTTTGTGTTTACACACTTTTAAAAAATAGCTAACATAAAACTTTTGCATTCATTTCCATTTTAAAGTGCTACTACTTAGAATAAAATATTACCTTCAGAGTGAAATGAATTCCCATGAAGCCCTGAGATTTGATCCGAGTCCGGGTGTATCTGAACTTCTCTTGAACCAGGCATGCTATTAAAAAATTTTGTTTTTTCATTATTTACATTATTCTTCTCAGCAGACATTTTATTTTAAAAATGTAATTCATCAAATAAATGGATTCCAGTTATAAATTGACT";
        const HG008_4D_CHR1_214258380_201: &[u8] = b"GTGGTGGGAAAATATGTTCTGGAGCTTGCCTACATTTAGTTAACCAGTTATTCAGTTAACCAGCTATAACAGTTACCCAGTTATAAGAGTGTTAAAACGGGTCTGAGACTAAAATTCAAAACTTACTAATACATTCACCACAGGGACTTATTTGCAGTTGAGTAAACTCCTCATTTTCAACAGTTATTTTTATTTTATGAA";
        const HG008_4D_CHR21_25990340_201: &[u8] = b"TGCTGGCATTATTTTTTTATTAACATCTATTCTCTATTCAGCACATCACACTAAAACTTAAAAGCAACCTCAAGTTTGAATCTAAAAAATATATGTGAAGCAATAGCAATAACTGGCGTCCAGAATGGGTTAACCTTAGGTTATTGTTTTTTGTCAATTTGTCAGAAGCTATTCTTGACTTCGTTAATGGAGGCACATAAA";

        let dir = tempfile::tempdir().unwrap();

        // --- 1. Single-sample `C08-D3 wt_bwa SRR15006427` WT `VD=4` single-strand `IMPRECISE` FP ---
        let mut chr13_seq = Vec::new();
        chr13_seq.extend_from_slice(SRR6427_CHR13_28022780_251);
        for _ in 0..8 {
            chr13_seq.extend_from_slice(SRR6427_CHR13_28022780_251); // 2,008 bp real GRCh38.d1.vd1 spacer
        }
        let seg2_off = chr13_seq.len() as u32; // 2,259
        chr13_seq.extend_from_slice(SRR6427_CHR13_28024750_301);

        let map_s1 = |gpos: u32| -> u32 { gpos - 28_022_780 + 1 };
        let map_s2 = |gpos: u32| -> u32 { seg2_off + (gpos - 28_024_750) + 1 };

        let c13_contigs_raw: &[(&'static str, &[u8])] = &[("chr13", &chr13_seq)];
        let c13_fa = dir.path().join("srr15006427_chr13.fa");
        write_fasta_and_fai(&c13_fa, c13_contigs_raw);
        let c13_table = contig_table_from_slice(&[("chr13".to_string(), chr13_seq.len() as u32)]);

        let p1_6427 = map_s1(28_022_882);
        let p2_6427 = map_s2(28_024_839);
        let mut srr6427_reads = vec![
            TestReadSpec {
                qname: "SRR15006427.466879",
                flags: 145,
                rname: Some("chr13"),
                pos1: Some(p1_6427),
                mapq: Some(49),
                cigar: "40M",
                rnext: Some("="),
                pnext1: Some(p2_6427),
                tlen: 2346,
                seq: b"GGCAGTGAGCCTTCAGGACTTCTGCCAGCCCACAGCACGC",
                qual: b"//////</A6/E/A/////A6AEE66EE/////AA/A/AA",
                sa: None,
                mc: Some("100M19S"),
                mq: Some(60),
            },
            TestReadSpec {
                qname: "SRR15006427.895335",
                flags: 145,
                rname: Some("chr13"),
                pos1: Some(p1_6427),
                mapq: Some(60),
                cigar: "40M",
                rnext: Some("="),
                pnext1: Some(p2_6427),
                tlen: 2346,
                seq: b"GGCAGTGAGCCTGCAGGACTGCTGCCAGCCCACAGCACGC",
                qual: b"<EEEEEEEEEEEEEEAEEEAEEEEEEEEEEE/EE6AAAAA",
                sa: None,
                mc: Some("100M20S"),
                mq: Some(60),
            },
            TestReadSpec {
                qname: "SRR15006427.2488445",
                flags: 145,
                rname: Some("chr13"),
                pos1: Some(p1_6427),
                mapq: Some(60),
                cigar: "40M",
                rnext: Some("="),
                pnext1: Some(p2_6427),
                tlen: 2346,
                seq: b"GGCAGTGAGCCTGCAGGACTGCTGCCAGCCCACAGCACGC",
                qual: b"EEEEE/EEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
                sa: None,
                mc: Some("100M20S"),
                mq: Some(60),
            },
            TestReadSpec {
                qname: "SRR15006427.3281060",
                flags: 145,
                rname: Some("chr13"),
                pos1: Some(p1_6427),
                mapq: Some(60),
                cigar: "40M",
                rnext: Some("="),
                pnext1: Some(p2_6427),
                tlen: 2346,
                seq: b"GGCAGTGAGCCTGCAGGACTGCTGCCAGCCCACAGCACGC",
                qual: b"EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAAAAA",
                sa: None,
                mc: Some("100M20S"),
                mq: Some(60),
            },
            TestReadSpec {
                qname: "SRR15006427.466879",
                flags: 97,
                rname: Some("chr13"),
                pos1: Some(p2_6427),
                mapq: Some(60),
                cigar: "100M19S",
                rnext: Some("="),
                pnext1: Some(p1_6427),
                tlen: -2346,
                seq: b"ACTACTTAGAATAAAATATTACCTTCAGAGTGAAATGAATTCCCATGAAGCCCTGAGATTTGATCCGAGTCCGGGTGTATCTGAACTTCTCTTGAACCAGAGACTTGTGATAAATATAC",
                qual: b"AAAAAEEE6AE6AAEEEEEEEEA/EEE/A6E/AE/EAEE/EAE/EEE/E/EE//<A/EE/E6EEE//6/6//EE/<<EEA/AE</</E///EEEEAA/E<A/AA//<A///<EA/////",
                sa: None,
                mc: Some("40M"),
                mq: Some(49),
            },
            TestReadSpec {
                qname: "SRR15006427.895335",
                flags: 97,
                rname: Some("chr13"),
                pos1: Some(p2_6427),
                mapq: Some(60),
                cigar: "100M20S",
                rnext: Some("="),
                pnext1: Some(p1_6427),
                tlen: -2346,
                seq: b"ACTACTTAGAATAAAATATTACCTTCAGAGTGAAATGAATTCCCATGAAGCCCTGAGATTTGATCCGAGTCCGGGTGTATCTGAACTTCTCTTGAACCAGAGACTTGTGATCAAGAGACA",
                qual: b"AAAAAEEEEEEEEEEEEEEEEEAEEEEEEEEEE6EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE<EEEEE/EEEEEEEEEEEEAEEEAEEEEEE/AEEEEEEEE<AE6/<<EEAEA/EE",
                sa: None,
                mc: Some("40M"),
                mq: Some(60),
            },
            TestReadSpec {
                qname: "SRR15006427.2488445",
                flags: 97,
                rname: Some("chr13"),
                pos1: Some(p2_6427),
                mapq: Some(60),
                cigar: "100M20S",
                rnext: Some("="),
                pnext1: Some(p1_6427),
                tlen: -2346,
                seq: b"ACTACTTAGAATAAAATATTACCTTCAGAGTGAAATGAATTCCCATGAAGCCCTGAGATTTGATCCGAGTCCGGGTGTATCTGAACTTCTCTTGAACCAGAGACTTGTGATCAAGAGACA",
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE//EEEEEEEEEAEE//E6EE/E/E/E",
                sa: None,
                mc: Some("40M"),
                mq: Some(60),
            },
            TestReadSpec {
                qname: "SRR15006427.3281060",
                flags: 97,
                rname: Some("chr13"),
                pos1: Some(p2_6427),
                mapq: Some(60),
                cigar: "100M20S",
                rnext: Some("="),
                pnext1: Some(p1_6427),
                tlen: -2346,
                seq: b"ACTACTTAGAATAAAATATTACCTTCAGAGTGAAATGAATTCCCATGAAGCCCTGAGATTTGATCCGAGTCCGGGTGTATCTGAACTTCTCTTGAACCAGAGACTTGTGATCAAGAGACA",
                qual: b"AAAAAEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEAEAEEEEAEEEEEEEEEEEEEEEEEEEEEEEAEEEEEEEEA<EE//E/EE/A/E6<",
                sa: None,
                mc: Some("40M"),
                mq: Some(60),
            },
        ];
        // Add real spanning wildtype `120M` reads across `p2_6427 + 99` (`28,024,938`):
        let wt_p2 = map_s2(28_024_870);
        let wt_seq = &SRR6427_CHR13_28024750_301[120..240];
        for idx in 0..8u32 {
            srr6427_reads.push(TestReadSpec {
                qname: Box::leak(format!("SRR15006427.WT.{idx}").into_boxed_str()),
                flags: if idx % 2 == 0 { 99 } else { 147 },
                rname: Some("chr13"),
                pos1: Some(wt_p2),
                mapq: Some(60),
                cigar: "120M",
                rnext: Some("="),
                pnext1: Some(wt_p2),
                tlen: 120,
                seq: wt_seq,
                qual: &[b'E'; 120],
                sa: None,
                mc: Some("120M"),
                mq: Some(60),
            });
        }

        let srr6427_bam = dir.path().join("srr15006427_wt.bam");
        write_indexed_bam(&srr6427_bam, c13_contigs_raw, srr6427_reads.clone());
        let mut g_6427 = GlobalSvGraph::new();
        let mut sk_6427 = TileSvSketch::new(0, Pos1(1), Pos1(chr13_seq.len() as u32));
        for r in &srr6427_reads {
            sk_6427.observe_record(&r.to_sam_record(), true, false, false, |_| Some(0));
        }
        g_6427.merge_tile_sketch(sk_6427);
        assert_eq!(
            g_6427.finalize_clusters(&BTreeMap::new()).len(),
            1,
            "Pass 1 admits the 4-pair SRR15006427 MinusPlus DP cluster"
        );

        let cfg_6427 = Config {
            reference: c13_fa.to_string_lossy().into_owned(),
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            freq: 0.005,
            af_threshold: 0.005,
            ..Config::default()
        };
        let mut ref_6427 = Reference::new();
        let out_6427 = run_pass2_single(
            &g_6427,
            srr6427_bam.to_str().unwrap(),
            &c13_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_6427,
            &cfg_6427,
        )
        .unwrap();
        assert!(
            out_6427.bnd_pairs.is_empty(),
            "SRR15006427 WT f=0.005 VD=4 single-strand IMPRECISE BND FP must be rejected"
        );

        // --- 2. Somatic `HG008 4D C03-D1` neg-ctrl `VRBND_7` (`chr1 <-> chr21`) `VD=4` single-strand FP ---
        let hg008_4d_contigs: &[(&'static str, &[u8])] = &[
            ("chr1", HG008_4D_CHR1_214258380_201),
            ("chr21", HG008_4D_CHR21_25990340_201),
        ];
        let hg008_4d_fa = dir.path().join("hg008_4d_vrbnd7.fa");
        write_fasta_and_fai(&hg008_4d_fa, hg008_4d_contigs);
        let hg008_4d_table = contig_table_from_slice(&[
            ("chr1".to_string(), HG008_4D_CHR1_214258380_201.len() as u32),
            (
                "chr21".to_string(),
                HG008_4D_CHR21_25990340_201.len() as u32,
            ),
        ]);
        let pos_c1 = 214_258_409u32 - 214_258_380 + 1; // 30
        let pos_c21 = 25_990_368u32 - 25_990_340 + 1; // 29

        let vrbnd7_reads = vec![
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:1435:4408:35368",
                flags: 177,
                rname: Some("chr1"),
                pos1: Some(pos_c1),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("chr21"),
                pnext1: Some(pos_c21),
                tlen: 0,
                seq: b"CTACATTTAGTGACCCAGTTATTCAGTGAACCAGCTATAACAGTTACCCAGTTATAAGAGTGTTACAACGGGTCTGAGACTAAAATTCAAAACTGACTAATACATTCACCCCAGGGACGTATTTGCAGTTGAGTAAACTCCTCATTTTCAA",
                qual: b"FFFFFF::FF:FF,F:FF:FFFFFF:F,FFFFFFFFFFFFFFF,F,:FFF:F:F:FFF:FFFFFF,F,FFF:FF:FFFFFFFFF,,,:FFF::F,F,FF,FF:FFFF:FF,FF::FFF,,FFFFFFFF:FF:FFFF,FFFF,FFFFFF:::",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:1435:4381:35477",
                flags: 177,
                rname: Some("chr1"),
                pos1: Some(pos_c1),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("chr21"),
                pnext1: Some(pos_c21),
                tlen: 0,
                seq: b"CTACATTTAGTTAACCAGTTATTCAGTTAACCAGCTATAACAGTTACCCAGTTATAAGAGTGTTAAAACGGGTCTGAGACTAAAATTCAAAACTTACTAATACATTCACCACAGGGACTTATTTGCAGTTGAGTAAACTCCTCATTTTCAA",
                qual: b"FFFF::FFFF:FFFFFFFFFFFFFF:FFF:FFFFFFFF:FFFFFFFF:,,FFFFFFF:FFF::FFFFFFFF,FFFFFFF:F::FFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFF,FFFFFFFFFFFFFFFF:FFF:FFF,FFF,FF,FFF",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:1435:4399:35477",
                flags: 177,
                rname: Some("chr1"),
                pos1: Some(pos_c1),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("chr21"),
                pnext1: Some(pos_c21),
                tlen: 0,
                seq: b"CTACATTTAGTTAACCAGTTATTCAGTTAACCAGCTATAACAGTTACCCATTTATAAGAGTGTTAAAACGGGTCTGAGACTAAAATTCAAAACTTACTAATACATTCACCACAGGGACTTATTTGCAGTTGAGTAAACTCCTCATTTTCAA",
                qual: b",FFFFFFFFF,FFFFFFFFFFFFFFFFFFFF,FF:,FF:FFF,:FFFFFF,FF,FF,,FFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FF:F:FFFFFFFF,FFFFF:FFFFFFFFFFFFFFFFF:FFFFFFFFFFFFF:,:FFFFFFF:F",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:1435:4734:35775",
                flags: 177,
                rname: Some("chr1"),
                pos1: Some(pos_c1),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("chr21"),
                pnext1: Some(pos_c21),
                tlen: 0,
                seq: b"CTACATTTAGTTAACCAGTTATTCAGTTAACCAGCTATAACAGTGACCCAGTTATAAGAGTGTTAAAACGGGTCTGAGACTAAAATTCAAAACTTACTAATACATTCACCACAGGGACTTATTTGCAGTTGAGTAAACTCCTCATTTTCAA",
                qual: b":FFFF,:FFFF,FFF:FFF:FFFFFF,FFFFFF,FFFF,FFFFF,:FFF:F:F,:FFFFFFF:F:F:FFFFF:FFFFFFFFFF:FF,FFF:FFF,FF:FF,,:FFFFFF:FFF,FF:FFFF:F:FFFFFFFF:FFFF:FFFFF,FFF:,FF",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:1435:4408:35368",
                flags: 113,
                rname: Some("chr21"),
                pos1: Some(pos_c21),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("chr1"),
                pnext1: Some(pos_c1),
                tlen: 0,
                seq: b"ATTCTCTATTCAGCACATCACACTAAAACTTAAAAGCAACCTCAAGTTTGAATCTAAAAAATATATGTGAAGCAATAGCAATAACTGGCGTCCAGAATGGGTTAACCTTAGGTTATTGTTTTTTGTCAATTTGTCAGAAGCTATTCTTGAC",
                qual: b":FFFFFF::FF,FF:F:FFFF,FF:F,FFFFFFFFFFFFFFFFF,F,FFFFFFFF:F:FFFFFFFFFFFF,FFFFFFFF,FFFFF:FFFFFFFFFF::FFFFFFFFF,FFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:1435:4381:35477",
                flags: 113,
                rname: Some("chr21"),
                pos1: Some(pos_c21),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("chr1"),
                pnext1: Some(pos_c1),
                tlen: 0,
                seq: b"ATTCTCTATTCAGCACATCACACTAAAACTTAAAAGCAACCTCAAGTTTGAATCTAAAAAATATATGTGAAGCAATAGCAATAACTGGCGTCCAGAATGGGTTAACCTTAGGTTATTGTTTTTTGTCAATTTGTCAGAAGCTATTCTTGAC",
                qual: b"F:FFFFFF,FFF:FF:FF:FFFFFFF:FFF:FF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFF:FFFFFF:FFF:FFFFFFFFFFFFFFFFFFFF:,FFFFFFFFF,FFFFFFFFFFFF:F",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:1435:4399:35477",
                flags: 113,
                rname: Some("chr21"),
                pos1: Some(pos_c21),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("chr1"),
                pnext1: Some(pos_c1),
                tlen: 0,
                seq: b"ATTCTCTATTCAGCACATCACACTAAAACTTAAAAGCAACCTCAAGTTTGAATCTAAAAAATATATGTGAAGCAATAGCAATAACTGGCGTCCAGAATGGGTTAACCTTAGGTTATTGTTTTTTGTCAATTTGTCAGAAGCTATTCTTGAC",
                qual: b"F,FFFFFFFFFF:FFFFFFFFFFFF,FFFFFFF,F:F:FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFFFFFFF:FFFF:FFFFFFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFF",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
            TestReadSpec {
                qname: "A00593:751:HVWWFDSX7:2:1435:4734:35775",
                flags: 113,
                rname: Some("chr21"),
                pos1: Some(pos_c21),
                mapq: Some(60),
                cigar: "151M",
                rnext: Some("chr1"),
                pnext1: Some(pos_c1),
                tlen: 0,
                seq: b"ATTCTCTATTCAGCACATCACACTAAAACTTAAAAGCAACCTCAAGTTTGAATCTAAAAAATATATGTGAAGCAATAGCAATAACTGGCGTCCAGAATGGGTTAACCTTAGGTTATTGTTTTTTGTCAATTTGTCAGAAGCTATTCTTGAC",
                qual: b":F:FFFFF:,FF,FFFF,F:FFF:FF::F,FFFF,FFF:FFFFFFF,FFFFFFFFF:FFFFFFFFFF,FFFFFF:FFFFF:FFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFF:FFFFF,FFFFFFFFFF:FFFFF",
                sa: None,
                mc: Some("151M"),
                mq: None,
            },
        ];

        let t_4d_bam = dir.path().join("hg008_4d_t.bam");
        let n_4d_bam = dir.path().join("hg008_4d_n.bam");
        write_indexed_bam(&t_4d_bam, hg008_4d_contigs, vrbnd7_reads.clone());
        write_indexed_bam(&n_4d_bam, hg008_4d_contigs, Vec::new());

        let tid_of_4d = |name: &str| match name {
            "chr1" => Some(0),
            "chr21" => Some(1),
            _ => None,
        };
        let mut g_4d = GlobalSvGraph::new();
        for (tid, cname) in [(0u32, "chr1"), (1u32, "chr21")] {
            let mut sk = TileSvSketch::new(tid, Pos1(1), Pos1(201));
            for r in &vrbnd7_reads {
                if r.rname == Some(cname) {
                    sk.observe_record(&r.to_sam_record(), true, false, false, tid_of_4d);
                }
            }
            g_4d.merge_tile_sketch(sk);
        }
        assert_eq!(
            g_4d.finalize_clusters(&BTreeMap::new()).len(),
            1,
            "Pass 1 admits the 4-pair HG008 4D VRBND_7 MinusMinus cluster"
        );

        let cfg_4d = Config {
            reference: hg008_4d_fa.to_string_lossy().into_owned(),
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut ref_4d = Reference::new();
        let out_4d = run_pass2_somatic(
            &g_4d,
            t_4d_bam.to_str().unwrap(),
            n_4d_bam.to_str().unwrap(),
            &hg008_4d_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_4d,
            &cfg_4d,
        )
        .unwrap();
        assert!(
            out_4d.bnd_pairs.is_empty(),
            "HG008 4D neg-ctrl VD=4 single-strand IMPRECISE BND FP must be rejected"
        );

        // --- 3. Direct `evaluate_and_build_bnd_event` boundary matrix on real `HG008 4D` slices ---
        let make_side =
            |pos: Pos1, ref_seq: &[u8], frags: BTreeMap<u64, SideFragObs>| SideWindowEvidence {
                refined_pos: pos,
                ref_seq: ref_seq.to_vec(),
                ref_start: Pos1(1),
                consensus_tail: Vec::new(),
                tumor_frags: frags,
                normal_frags: BTreeMap::new(),
                tumor_pileup_obs: Vec::new(),
                normal_pileup_obs: Vec::new(),
                retained_reads: Vec::new(),
            };
        let cand_4d = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(pos_c1),
            tid2: 1,
            bp2_est: Pos1(pos_c21),
            orient: BndOrientation::MinusMinus,
            tumor_sr: 0,
            tumor_dp: 4,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };

        // 3a. 4 single-strand DP molecules (`ALD = 0,4`) -> rejected (`None`):
        let mut ss4_frags1 = BTreeMap::new();
        let mut ss4_frags2 = BTreeMap::new();
        for qh in 1..=4u64 {
            ss4_frags1.insert(
                qh,
                SideFragObs {
                    has_sr: false,
                    has_dp: true,
                    is_rev: true,
                    read_dir_mask: 0b01,
                    mapq: 60,
                    mate_is_rev: Some(true),
                    mate_mapq: Some(60),
                    mean_qual: 36.0,
                    platform: None,
                },
            );
            ss4_frags2.insert(
                qh,
                SideFragObs {
                    has_sr: false,
                    has_dp: true,
                    is_rev: true,
                    read_dir_mask: 0b10,
                    mapq: 60,
                    mate_is_rev: Some(true),
                    mate_mapq: Some(60),
                    mean_qual: 36.0,
                    platform: None,
                },
            );
        }
        assert!(evaluate_and_build_bnd_event(
            &cand_4d,
            "chr1",
            "chr21",
            &make_side(
                Pos1(pos_c1),
                HG008_4D_CHR1_214258380_201,
                ss4_frags1.clone()
            ),
            &make_side(
                Pos1(pos_c21),
                HG008_4D_CHR21_25990340_201,
                ss4_frags2.clone()
            ),
            &BTreeMap::new(),
            true,
            true,
            &cfg_4d,
        )
        .is_none());

        // 3b. 4 bidirectional DP molecules (`ALD = 2,2` on both breakends) -> accepted (`vd == 4`):
        let mut bidir4_frags1 = ss4_frags1.clone();
        let mut bidir4_frags2 = ss4_frags2.clone();
        for qh in [1u64, 2u64] {
            if let Some(f1) = bidir4_frags1.get_mut(&qh) {
                f1.is_rev = false;
                f1.mate_is_rev = Some(false);
            }
            if let Some(f2) = bidir4_frags2.get_mut(&qh) {
                f2.is_rev = false;
                f2.mate_is_rev = Some(false);
            }
        }
        let ev_bidir4 = evaluate_and_build_bnd_event(
            &cand_4d,
            "chr1",
            "chr21",
            &make_side(Pos1(pos_c1), HG008_4D_CHR1_214258380_201, bidir4_frags1),
            &make_side(Pos1(pos_c21), HG008_4D_CHR21_25990340_201, bidir4_frags2),
            &BTreeMap::new(),
            true,
            true,
            &cfg_4d,
        )
        .expect("bidirectional 4-DP IMPRECISE cluster must remain accepted");
        assert!(ev_bidir4.imprecise);
        assert_eq!(ev_bidir4.bp1.vd, 4);
        assert_eq!(ev_bidir4.bp1.alt_fwd, 2);
        assert_eq!(ev_bidir4.bp1.alt_rev, 2);

        // 3c. 5 single-strand DP molecules (`ALD = 0,5`) -> accepted (`vd == 5`):
        let mut ss5_frags1 = ss4_frags1;
        let mut ss5_frags2 = ss4_frags2;
        ss5_frags1.insert(
            5,
            SideFragObs {
                has_sr: false,
                has_dp: true,
                is_rev: true,
                read_dir_mask: 0b01,
                mapq: 60,
                mate_is_rev: Some(true),
                mate_mapq: Some(60),
                mean_qual: 36.0,
                platform: None,
            },
        );
        ss5_frags2.insert(
            5,
            SideFragObs {
                has_sr: false,
                has_dp: true,
                is_rev: true,
                read_dir_mask: 0b10,
                mapq: 60,
                mate_is_rev: Some(true),
                mate_mapq: Some(60),
                mean_qual: 36.0,
                platform: None,
            },
        );
        let mut cand_5dp = cand_4d;
        cand_5dp.tumor_dp = 5;
        let ev_ss5 = evaluate_and_build_bnd_event(
            &cand_5dp,
            "chr1",
            "chr21",
            &make_side(Pos1(pos_c1), HG008_4D_CHR1_214258380_201, ss5_frags1),
            &make_side(Pos1(pos_c21), HG008_4D_CHR21_25990340_201, ss5_frags2),
            &BTreeMap::new(),
            true,
            true,
            &cfg_4d,
        )
        .expect("5-DP single-strand IMPRECISE cluster must pass MIN_SINGLE_STRAND_IMPRECISE_DP_SUPPORT=5");
        assert!(ev_ss5.imprecise);
        assert_eq!(ev_ss5.bp1.vd, 5);
        assert_eq!(ev_ss5.bp1.alt_fwd, 0);
        assert_eq!(ev_ss5.bp1.alt_rev, 5);
    }

    /// Real-data provenance (`C15-D3_HG008_Revio_HiFi_T_106x.cram` `HG008 SV_1`
    /// `chr1:23,272,628 G]chr5:52,747,359]`, verbatim `GRCh38_GIABv3.fasta`
    /// `chr1:23,263,629-23,282,627` & `chr5:52,737,360-52,757,358`):
    /// Verifies `19 kbp` PacBio Revio HiFi split reads (`> sv_score::MAX_READ_LEN = 8,192`) and
    /// `19 kbp` unclipped Tier-2 spanning WT reads on `HG008 SV_1` (`chr1 <-> chr5`, `++`) are
    /// sliced to `<= 976 bp` (`±488 bp` around `q_bp`) with `clip_on_expected_side >= 256`,
    /// passing `sv_score` and emitting `PASS StrongSomatic` `PRECISE` BND, while 3-hop
    /// `chr1 -> chr5(320 bp <= 2 kb) -> chr1 (<= 50 bp TSD)` transduced-MEI `SA:Z:` chains are
    /// suppressed in both `sv_graph` and `match_record_sa_to_cluster`.
    #[test]
    fn fix1_hifi_19kb_long_read_slicing_and_3hop_mei_shadow_suppression() {
        // Verbatim `GRCh38_GIABv3.fasta` slices centered on `HG008 SV_1` (`chr1:23,272,628` & `chr5:52,747,359`):
        const SV1_CHR1_1201: &[u8] = b"TCCCAGGTTCAACTGATTCTCCTGCCTCAGCCTCCCAAGTAGCTGGGACTACAGGCGTATGCCACCACGCCTGGCTAATTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTTAGCCAGGATGGTCTCGCTCTCCGGACCTCGTGATCCGCCCCTCTCAGCCTCCCAAAGTGCTGGGATTACAGGCATGAGCCACTGCGCCCAGTCTTGATTTCCTTTCTTTTGGGCATATACCTAGCAGTGAGACTGCTGGATCATATGGTAGCTGTATTTTTAGTTTTTTGAAGAACCTCCAAACTGTTCTTCATAGTGGTCGTACTAATTTATATTTCCACCAAGAGTGCGTGAGGTTTCCCTTTCTCCACATCCTCACCAGCACAAGTTATTCCCTGTCTTTTGGATAAAAGCCATTTTAACTGGGGTGAGATGATATCTCCTAGTAGTTTTGATTTGCATTTCTCTGATGGTCAGTGATGTTGAGCACCTTTTCGTGTATCTGTTGGCCATTTGTACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGCTTCTTAATATATTCTGGTTATTAATTCCTTGCTATTTTGGACATCTGATCTCCAGAACTATAGGATAATAAATTTGTGTTAAGTCACTGAGTTTGTGATAATTTATGACAGCAGCAATAGGAAATTAATACACCCCTTGTGATAAAAAAAATCTTGAAAAATGATGTTTCTGATCACAAAATAAGGCTGGTCTTATTAGGTCTGACCTGATTATATACATAGGTGCAACAAGAACATTAATTTATCACACAGACCTTAAAAATTTGCTGGAAATGGGCCAGGCACGGTGGCTCACGCCTGTAATCCCAGCATTTTCGGAGGCTGAGGCAGGTGAATCACCTGACGTCAGAAGACCAACCTGGCCAACGTGGCAAAACCCTGTCTCTATATAAATACAAAAATTAGCCAGGCGTGGTGGCAGGTGCCTGTAATCCCAGCTACTTGGGAGGCTGAGGCAGGAGAATTTCTTGGACCTGGGAGGCGGAGGTTGCAGTGAGCCGAGATCGCACCACCACACTCCAGCATGGGCGACACAGTCAGACCCCATCTCAAAAAAAAAAAAAAAAAAAGATGGTGGCCAGACGCTGTGGCTCAAGCCT";
        const SV1_CHR5_1201: &[u8] = b"AAAGTCACCCTGCAAAGAAGTTATTTTATTTCACAATAGTTCAACATAGTTGCAGTGCTCCTAGTTTGGAATTTATATCAGAACCAGTGTTCGAGGAGTGACTCTCATCCTACAAAGTACTTAAATAGGCCAGAAGTGTCACATTACTTTGCTTTCTTTAAATTTAATTAAATCTAACAGAATACTTACCAACATGGGCTTGTATGACAACCAATATTAGTTATTTCTGGAGGGTTCTTTCACAGTATTCTCTAATACTAATACTGACCACAAGAACATGTAGATCTTGGAAATGTTATATAGGAAAAATATGCACAGGAATCTTCGCAAAGAGTGGGATTATAAATACTCAAAACCCACTCACCACATATGTGCTGTGAAACAACCCCTCCTTCTGCTGTCAGAGAACAAACTAAAAGCTCTCCTAAGACAAAAGAACCAAAAGAGCCTGGATACTCTTTAGAAACTGGAAAGGAAAAGATAACCTTAGAACTAAGCATGCGTTAATATTTCAATACATTTTCACTATACCAATTTCCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAATGACCTTTAAAAGATACCACAAACATGAGAACATTCCTAAGTCCATGCCAGGATTTCTGAATCCAATTCTGATACGAGAAGTTTAAGAAATTTCTTGACCAATAGAGGTGTCATTCATCATTGAATTTAAGTCTCAAGAGTGATTTTGTGAAATGATGGTTGTTGATTAAAGAAAAAGTTGCTTTAAAGTACTGGATGTTGTCATGAATTACTTATGAATGACTTGAATCTTTTTGATTATAAATAAAATTCATTTTCCTATCTCCTGACTTCTACCAGGAACTTCCTTTTCCTTTCACCATTTTTTTCGATCAACCCCTCAATGCCTGCCCCTCTCCTACTACTACTTCTAGATATCAGGTCTGATGATAGCAACCATTCCCAGAACAGGCAGCAGCAGGTTCTGAAGTTGGAGATGTGGACCATGGTAAAGAGAAAATAGCACAAGAGAAACTACAAAACATCGTTGAAAGTAATTAAAGACGACCTAAAAAATAGAAATAATTCTTTGTTAATGGATTGGAAGACTTTATTTTACTAAGATGGCAATATTCCCCAAATTGATCTACAAAATCAATGCAATCCTTATCAAAATTCCAAC";
        const SV1_CHR1_UP_8399: &[u8] = b"ACAGTAGAGGGAGTTGGGATGGATTGTTCAGCTCTTTGCATTACAAATGTATCCTGGGTGACAGAGAGGGTGTCCTGCAGTTGCTCCCATGCTCCCTGACTCTCTTCTCTCTTCTCATTGTTGTCTCTCTTTAGGCCAGCCCTGTCCAATGCAAAGGCGAGCCCTGGTTCCATGGGTGAGGAAGGGATCTCTGGGTGCTTCCAGGCTGAACCTCTAGTCTGGTAAACATCTGAAAGCAAACACTCCTCTCCCATGAGAATTGGTCTCCTGGAGAGCATGCCTTTCTGAGTGACAAGTTAGTATTCTTCTGTTACCCTGATTTGTATCCTATTTGCTGTTAGATAGCTCTGGTCTTATTATGCAAAAGGTGCCTTTCCCCCGTCTTGCCCTGAATTGTATTACAAAGCTTCCTCAAATTAGGAAACATTAAAAGGTGCCCAGCTCAGCCCAAGCTTCTCCCCTCATCTTGGAGGAGGAAAGGGGAGCTGTTTCAGTTTATGCTGCCATATAAAGGGCTGTTGTTTGTTTAAGTTGCTGTATTCCATCCCTGGCACTGTCTCCAAGCATGATACTATGACGAAGCTTGTTTTTGTTTTGTTTTGTTTTGTTTTTTACAGCTCTTTTCTCTTTTCCTTCCTTCCTTCCTTTTTTTTTTTTTTTTTAACGAGGTCTTGCTTCATTGCTCAGGCTGGAGTGCAGTGGCATGATTATGGCAGCCTCAACCTCCAGGATCAAGTGGTCCTCCTACCTCAGCCTCCCAAGTAGCTGGGACCACAGACATAGGCTACCACGCCCAATTAATTGAAAAAATTTTTTTCAGCCTGGCCAACATGGTGAAACCCCATCTCTACCAAAAAGCACAAAAATTAGCCAGGCATGGTGGCAAGTGCCTGTAGTCCAAGTTACTCAGGAGGCTGAGGCAGGAGAATCGCTTGAACCTGGGAGGCAAAAGTTGCAGTGAGCTGAGATCACGCCACTGCCCTCCAGCCTAGGCGACAGACTGAGACCCTGTCTCAAAAAAATAAATAAAAATTTTATTTATTTATTTATTTATTTATTTTTTGTAGAGATTGGATCTCACTATGTTGTTCAGGCTGGTCTCGAATTCCTGGGCTCAAGCTATCCTCCTGCTTTGGCTTCTCAAAGTGTTAGGATTATAGGCGTGAGCCTCCGGGCCTGGCCTGATGAAGCTTCTTATTTAATTTTTGCTGCACTTAGGATGAATGAAGTGTGGAACCCTGAAAGACTGATTTAGGGAAAATCTATACACCCTGCCCCTAGCAGGTGTCTCTCTGCAGGTGATGGCTGAGGAATGCCGAAAACATGAAAGCCATGCCCTCCTTCCCCTCAAGGGGAGCTTGCAGATGAATTAGGGAAGGAGAGCTTGTGACAGATTTGGTAACACCTCTCTGACTTCTACCAACAGGTGCAAATTAACCTAATTCCCAAGCCACTATCAAAGTAACATCAAGGTGAAAATAATATACTTGGCCTAGGTGGTGAAGTGGTAGCAGTGATACTTCCTTGATCTGCACGTTTGGACTTGCCCATGTGGGGAGTTATCCAAATTATCCAAAAAAACTGAATCTTAACCCATCTTAACCCATTCTTTAAGACAATTTTCTTGATTTTTAATTAATTTTTTTTTAGATGGGGTCTTGCTCTGTTGCCCAAGCTGGGGTGCAGTGGCACAATCTCCGCTCACTGCAGGCTCCGCCTCCTGGGTTCAAGTGATTCTCCTGCCTCAGCCTCCTGAGTAGCTGGGATTACAGGTGCACATCACCACGCCTGGCTAATTTTTGTATTTTTAGTAGAGATGGGGTTTCACCATGTTAGCCAGGCTGGTCTCGAACTCTTGACTTCAAGTGATCCACCTGCTTTGGCCTCTCAAATGCTGGGATTACAAAGCATGAGCCACCACACCCAGCCCAATTTTTATTTTAGATGGAAGTCTTTCTTAAAAGGTTCATGTGCCGCAGCTCTACTGGAAAAGGAAGACGCTGAGTATGCAGTGAAAATCTCTAGACTTTCATCCTGTAAGCTAAGAATCAAAAGTCCCAAATTAAAATCCTAATTTTGCTCTCAAGACAATGCAATTGTTGAGTCCAGGAGTTCTGAGCTGTAGCATACTATGCCAGAATCCTCAGATGGGTTTCGCTATGTTGGCCAGGTTGGTCTCAAACTCCTGGCCTCAAGCAATCTGCCTGCCTCGGTCTCCCAAAGTGCTGGGATTATAGGCATGAGCCACCGCACCCGGCCTGTTGTTTTTGAGACAGGGTCTTGTTCTGTTGCCCAGGCTGGCGTGCAGTGGCACTATCATGGCTCACTGTAGCCTCAGCCCCCTGGGCTCAAGTGATTCTCCTGCCTCAGCCTCTTCAGTAGAAATTTTTTTTTAATTTTAATTTTTTTTGGTCTTGCTCTGTTGCTCAGGCTGGAGTGCAGTGGCGCAATCTCAGCTCACTGCGAGCTCCGCCTCCCGGGTTCACGCCATTCTCCTGCCTCAGCCTCCTGAGCAGCTGGGACTACAGCCGCCCACAACCACACCTGGCTAATTTTTTGTATTTTTAGTAGAGATGGGGTTTCACCATGTTAGCCAGGAGGGTCTCGATCTCCTGACCTCGTGATCTGCCCGCCTCGGCCTCCCAAAGTGCTGGGATTACAGGCATGAGCCACTGCACCCAGCCGAGTAGAAATTTTTTGTCTTGGCCTAAGCAGCAATGAGAAACCATGAGTCTATGATGGCAGAGGTACAGGGTCTTAGACTATGAGATTCAGAAGGCATCGTCAGGACTGTCTAAAACATTCTCTTCTCCCCATCTTTCACATCTTTTGAAATGAAGGCCCAGAAAGGGGCCCAGATGGATTGGGATTCATGAATCTTCAAGCATACACATTTTGGACTGCCCTCTTTAAAGAATGCAAAGTTACCAATACAGAATTAGGTACAGGGCCTTAAGCAGCCCATGCAAATGAGGGCTTGGGTTACAAGCTCACCCTTCTGATGGGGGAATGAATGGGATCTATTTTGGAAAAGAGTGAGCATGGGGCCTGGGGAACGTGTGAAAGGGGATGCCCATCCTCCAATTTGTACCTACTATAAGACAGAACAAACAGAGGAACATAAAGCCGGGGTGCTTTTTAGAGACCACAGAGATTAGAAGGGCTTCTGAGTGGCAAAGAATGATTGAGGTTATAGGACAGTGTAAGGATTTAGGGGATCAGTGACAAAGCTCCCATTTTTGATCCCCTTTCCAGCAAAAGTGATCCAGAATCTGAATGGAAAGGAATCTGGAGATCATCTAGTCCCAACTCCTATATAACACAGTTCGTCTTCAGTATTACCCAAAATGTGTATAGTCTGTGCTTGAACACCGTGTGTCACAGAGAATTCACTGACTCACATCACTCCTCGCCATTGTGCATCAGCTTCAGATATTAAAACGCCTTCCCTTGAACCAAACTGATCTTCTGGCAACTTCCACCAGCTGGGGTAAGTTTGGACTTTTGGGGCCATGGTTAAGTCAATTCCCTTTTCCCCATGGCAATACTTCATCAATAAACTATGGGTTTTTTGCTTTTTTGTTCTTGTTGTTTTTGAGACAGGGTCTCACTCTGCCGCCCAGGCTGGAGTGCAGTGGCACAATCTCGGCTTACTGCAGCCTCTGCCTCCCAGGCTCAGGTGATCCTCCCACCTCAGCCTCAGTCCCAGTAGCTGGGACTACAGGCGTGCACCACCATGCCTGTTAGTTTTTGAATTTTTGGTGGAGATGAGGTTTCACCATGTTGCCCATGGCTGGTCTTGAACTCCTGGACTCAAGCAATCTGCTTGCCTCGGCCTTCCAAAGTGCTGGGATTACAGGTGTTAGCCACTGCGCCTGGCCTAATAAAATAAACTATGTTCTATTAGTGCCTGCTTCCTGGGGATACTGTGAGGACTAAATGAGGACCTGCCCATAGTGAGGACTCAGGAAATGTTCGCAATGATTACATAATTTGAATAGCATTCATGGGCTCCATCAACCCTGGCTAGTTGCTACCCCCTGGTAATAATAACAGCGAATATTTATTGAAGGCTTACTGAGAGGCCTTGTACCAACTCTCCTCTATGTAGTCCTCAAAACAACTCTGTAATTTGGATTATGCCCACAGAGAAGATACATCACTTGTCCAAGATGACATTATGGCAAAACTAAGGCAGGAACTGGGCTGTTTGATTCCAAGCCCATGTACTTTGCCTCATCTTTTTTTTTTTTTTTTTTGTAAGCGATAGGGGTCTCACTCTGTGGTCCAGCCTGGGGTCTAGTGTTGCAATCACAGTTCATTGTATCCTCGAACTCCTGGGTTCAAGGGATCCTCCTTCCTTAGCCTCGCAAGTAGCTGGGAATGCAGACGTGCATCACCATGCCAGGCTAATTCTTTTTTTTTTTTTTTTGGTAGCGATGGGGTCTCCTTATGTTGCCCAGACTCGTCTTGAACTCCTGGCCTCAAGCAATCCACCTGCCTTGGCCTCCCAAAGTGCTGGGATTACAGGTGTGAGCCACTGTGCCTGACCTGCCTCATCTTTAAAAAAAGTTTTAAAATTAATTTTAAATTTAAAAAAATTGCCTCATATTTTGTGCACTCAAGTCTCAGACTATTGCCACTCACCTCTGGGCAGGTTCCAATGGGAAGCGCTCTTCTGTGCGACTCCTCGTGCAGGTCCTTGGGTCCTGGTGTTGGCCACCATAACAGGCCATAGCAGAATGATTTCTGTGGTATCCCTGGGAGCTTTGGCAATTTCAGAGCCAAAGGAGATGCCAGACTGCCTGGCTCCAAAGGGGCCGAGACTGGGTCTCAACTGTCTTTCCTCATTGGATAGCCTACATTAAAGGATCATTTTCAAAAAAGAGTAAAATCACGATTCTCATTGGGATATTAAAAAAACACATGTTAAAGATTTTATTTATTCTTTTTTTAAATTATTTATTTATTTTTTTGAGATGGAGTTTTGCTCTTGTTGCCCAGGCTGGAGTACAGTGGCCCAGTCTCAGCTCACTGCAACCTCTGCCTCCTGGGTTCAAGCGATTCTCATGCCTCAGCCTCCCGAGTAGCTGGGATTACAGGCATGCGCCACCATGCCTGGCTAATTTTTTGTATTTTTAGTAGAGACAGGGTTTCCCCATGTTGGCCAGGCTGATCCGCCCACCTTGGCCTCCCAAAGTGCTGGAATTACAGGCTTGAGCCACCGAGCCCAACCCCTAATTCATTATTAATGAGGGAGCCAGTAAGCTGTTACAACCAGTTCACAGGAGAATTCAAAGAACAGACACATTTTTTGATCAAAAATATTCACATAAATGTGCAAATGGAAGCAAAATTGGCTTCTTCCGCAGTCAGGGAGAGAAGTTAATGTAACCTCTGCTAGACAGAATTTGCACGTCAATAGACAGGAATTATTTTACCTTGCTATGAGGTTTTTTACAATTTATAGAGTTGTGAAATAGCTCAAAAGCAATGAGAGGCTAGAATCAGATAACCTGGAAGGGTGTGTGCTAGACCAGGGATCAGCAAACTTTTACTGTAAAGGGCCAGATAGTAGATATTTTGTGGACCATATAATTTTTGTTTGAACTATTTAATTCTGTCCTTGTACTATAAAACAACCACAGATAATACATAAACACATGAGCATGGCTGTATTCCAATAAAACTTTATTTGTCGACACTGAAATTTGAATTTTATACCTTTTTTTTTTTTTTTTTTGAGACAGAGTCTCACTCTGTCGCCCAGGCTGGAGTGCAGTGGTGCCATCTTGGCTCACTGCAAGCTCTGCCTCCTGGGTACACGCCATTCTCCTGCCTCAGCCTCCCAAGTAGCTCGGACTACACGCGCCCGCCACCACGCCCAGCTAATTTCTTTTTTTGTATTTTTAGTAGAGATGGGGTTTCACCATGTTAGCCAGGATGGTCTCGATCTCCTGACCTCGTGATCTGCCTGCCTCAGCCTCCCAAAGTGCTGGGATTACAGGCGTGAGCCACCGCGCCCAGCCTGAATTTTATACAATTTTTACATCACACAATATTGTTGTTCTAATTTTCTTAAGCATTTAAAAATGTAAAATCCATTCATAGGATGAATACAAAAACACGTGGCTGCTGGATTTACCCCATAGGAAGCAGTTTGCCAACTACTGCTCTAGACAATGCAATTTTCCCTTAAAGCACAAATTTTCCCTAGACTCTATGGTAGGCAGAATAATGATTCCCTAAAGATGCCTATATCTTTTTTTTTTTTTTAAGCAAAGTCTCGCTTTGTCGCCCAGGCTGGAGTGCAGTGGCGCAATCTTGGCTCACTGCAACCTCCGCCTCCTGGGTTCAAGTGATTCTCCTCCTTAGCCTCTGGAGTAGCTGGGATTACAGGCACACGCCACCAAGCCTGGCTAATTTTTGTTTCACCATGTTGGCCAGGCTGGTCGGAAACTCCTGACCTGAAGTGATCCGCCCGCCTTGGCCTCCCAAAGTGCTGGGATTACAGCCGTGAGCCACCGCACCTGGCCAAAGATGCCTGTATCTTAACCCTGGAATCTGTGAATATGTTATTAGGTTGGTGCAAAAGTAATTGCAATTTCTGCAATTAAAAATAAAGGGGGAGGGGCAAAAACCGAAATTACTTTTGCACCAACCTAGTACGTTACATGGCAGGAGATAATTCAAGTTGTTCACCAGATGACCTTGAGATGAGGTGTTACCCTGGGTGGAATGAGCCAAATGTAATCCAAAGGGTGCTTAAATGGGAAAGAGGGAGGCTTAGCAGTCAGAACAGAGAGATGGATAGAATCATGAGAAAGACTTGACTATCTATTGCTGGCTTGGAAGTTGGAAGGGGACCATGAGCCAAGGAATGCAGGACACCTCTAGAAGCTGGAAACGACAAGGAAATGGCCTCTCCCCTGGAGCCTCTGGAAGGAAAATCCTTCTGACACCTTGATTTTAGCCCAGGGAGAGCCATTTTGGGCTTTTTAATTTTTTATTTATTATTTTTTTGAGACGGAGCCTCACTCTGTCACCCAGGCTGCAGTGCAGTGGCACAATCTGGATTCACTGCAACCTCCGCCTCCCAGGTTTAAGCAATTCTCTCCTCAGCCTCCCCAACAGGTGGGATTACAGGCACGTGTCACCACGCCCGGCTAATTTTTTGTATTTTTAGTAGAGATGGGGTTTCATTATCTTGGCCAGGCTGGTCTTGAACTCCTGACCTTGTGATCCACCAGCCTCGACCTCCCAAAGTGCTGGGATTACAGGTGTAAGCCACCATGCCCGGCCCCCCCTTTTTTTTTTGAACTTAAAAAATTTTTTGTGGGTACCTAGTAGGTATATATATTTACAGTGTACATGAAATATTTCAATACAGACATATGGAGCATAATAATGACATCAGGGTGGGCCAGGCATGGTGGTTCACACCTGTAATCTCAGCACTTTGGGAAGCTGCGGTGGGTGAATCATCTGAGATCAGGAGTTCAAGACCAGCCTGACAAACATGGTGACACCCCAACTCTACTAAAAATACAAAAATTAGCCGGGTGTGGTGGTGTGCGCCTGTAGTCCCAGCTACTTGGGAGGCTGAGGCAGGAGAATCACTTGAACCCGGGAGGCAGAGGTTGCAGTGAGCCGAGATCGGCCCATTGCACCCCAGTCTGGGCAAGAAGAGCAAAATTCCGCCTCAATAATAATAATAATAACACCAGGGTAAATGGGGTATCCAATATCTCAAGCATTTGTCCTTTCTTTGTATTACAAACAATCCAATTATTATCTTTCAATTATTATTTTTTCTTTCTTTCTTGTTATATCCACCTGAATTTAAATCTTTCAGTTATTTTTAAATGTACAATAAATTATTGTTGGCTGTAGTCACCCTGTTGTGTTGTCAAATACTAGATCTTATTCATTCTAACTACATTTTTATACCCATTTACCATCCCCATTTATCATCCTCCCCATTACCCTTCCCAGCCTCTGGGAGTTCAATTAATTTTTTTTAGCTCCCAGAAATAAATAATAACATGTGAAGTTTGTTTTTCTGTGCCTGGCTTCTATCACTTAACATAATGACCTCCAGTTCCATCCCTGTTGTTGTAAATGACAGGATCTCATTCTTTTTATGGACAAATAGTACTTCATTGTGTGTATGTACCATACTTTATTTATCCATTCATCTGTTGATGGACACTTAGGTTGCTTCTAAATCTTGGCTACTGTGGATAGTGCTAACATGGAAGTATAGCTACCTCTTTGATATATTGATTTCCTTTCTTTTCTTTTCTTTTTCTTTTTCTTTTTTTTTTTTGAGACAGAGTCGCGCTGTGTCTCCAGGCTGGAGTGCAGTGGCTCGATCTCAGCTCACTGCAACCTCCGCC";
        const SV1_CHR1_DN_9399: &[u8] = b"GTAATCCCAACACTTTGGAAGGCCGAGGCAGGTGTATCACGAGGTCAGGAGTTTGAGACCAGCCTGGCCAATATGGTGAAACCCCATCTCTACTAAAAATACAAAAATTAGCCGGGTGTGGTGGCTCATGCCTGTAATCTCAGCTACTCGGGAGGCTGAGGCAGGAGAAGAGCTTGAACCCAGGAGGCGGAGGTTGCAGCAAGTTGAGATCACACCACTGCACTCCGGCCTGGGCAACAGAGCAAGACTCTGTCTTAAAAAAAAAAAAAAATTGCTGGAAATTTTCAGAAGGAATCTCAGACTGGACTTTACGTTTTGCTGAATTCCTGTTTACTTGAGCAAATATCTAAGATTTGGGCGCCTGCCAAGAAGTGGCCTTCCTTACTCATCTGTAAGCTGTGCCCCAGGACCATTTTTCTGAGAGGGCTTTGAAAGTGCTGGCTCCATGAAAGCCAAATGTGTTTCCTCAGAAAGACTGGTCATACTTGATTAAATAAGCAACATTTTCAAATATGACAAGGCAAGGCCTTGGTTGCAAAGCCAATTTTTCCAATTATAGTCTGGTGAAAAGGACATTTATAACAAACCTATGCAAATAACTATACTGCCATTCAGCAAAGACCCAGTAAGAGTTTCTGGAAGAGGAGGAGGAGATGGGCCTATGAGAATGAGATATTTTTATTTTTACTTACATATTCATTTTTTAGACACAGAGTGTTGATTCTGTCATCCAGGCTGGAGTGCAGTGGCGTAATCATAGCTCACTATAACCTCGAACTGGGCTCAGGCAATCCTCCTGCCTCAGCCTCCCGAGTAGCTAGGACTACAGGCACATACCATTACATCCATCTAATTTTCAAAAAATTTTTGTAGAGACGAAGTTTTGCTATGTTGCCGGGTGGTCTCAAACTCCTGGACTCAAGCAACCCTCCTGCTTCAGCCTCCCAAAGTGCTGGGATTACAGGCTTGAGCCACCGCGCCCAGCCTGGAATGAAATATTTTAAAATGGTATCTTAGGCTGACATTTTGATTTTATGATTAGCCATCATTTCTCCCACTACCTTCATGCATTGCCCCGCCCTCAGCTCCAGGGCTGAAACAACTCAGCAGCTCAAGCAGCATTTTTCCTTCTTTTTTCTAATAAGGATACGCCTATCCTCATTCCTTACACTGAAATTCACTGCTGAGTGGCTGTGCTATTTTTCTTGTTATTTTAACACATTTCAGTATATAGGGTGTTTTTGTTATTGAAAATTGCCCAAAGTGATTTTCCTACTAGTTATTTCTACCTTCCAGTAACCTAAATTCTACCTTTTCAATTTGGACCCATTACCTCTTTGAAAACCCAACTTGGAGACTATATGGTTCATGTAAACTTGTTTTTGAGGCAAAGGGATGACCAGAAATCTAGGACAATTGGCATCAAAATAATTAACAATAGCAATGGATTACAAACCACAGAATAAAATACAAGTCCATGAGTCCATACTGACATAAGTGAATGGGGAGAAGGGAAAGCTCTTCCTTACAGTAGATTGACAGCTAATAAATACAAAAGGAATGATGTTAAAACCAGTAGGTGCAAGTTTAATGAGGAACATAGTCTCAAAGAATATCCTCACTAATTGGCCGGGTGTGGTGACTCACGCCTGGAATCCCAGCACTTTGGAAGGCCGAGTCGGACAGATCACTTGAGGCCAAGAGTTCGAGACCAGCCTGGGCAGCATAGCAAAACCCCATCTCTACTGAGGCGGCAGGATTGCTTGAACCTTCGAGGCAGAGGTTGCAGTGAGCTGAGATGGGGCCTCTGCACTCCAGCCTGGAGGACAGAGCCAGACTCCATCTCAAAACAAAGAAACAAACAAAAACACAAAGAAAGGCTGAAAGATGATTTCAGATTAAAGGAGACTAAGAGCAGTGTATGATCCTGACTTCGATGCAAGATTGGGAAAAAATTGCTATAAATGACATTACTGGGACAGTGGATGAAATTTGAAAATGGGCAATGAGCTGGATGTGGTGGCTCACACCTGTAATCCCAACACTTTCAGAGGCTAAGGTGGGCAGATCGCTTGAGGCCAGGAGATCAAAACCAGCCTGGGCAACAAAGTGAGATGGCATCTCTACATAAAATTAAAAATTTGCTGGGCGTGGAGGCGCGTGCCTGAGGTCCCAGCTACTTGGGGGGCTGAGGTGGGAGGATCGTTTGAGCCCAAGAGGTGGAGGCTGCAGTGATCTATGATCACCCCACTGCACTCCAGCCTGGGCAATAGAGCAAGACCAGGAAAGAAAATGGGCTATGGGAGGTTGTGCCATTGCACTCCAGCTTGGGCAACAAGAGTGAAACTGTCTCAAAAAAAAACAAAAAACAAAAAGGTGGGGGGGCTATGGATTAGATAATTCTATTGTATCAATGTTCGATTTTCTGATATTGACAACTGTAAGATAACGTCCTCACTTTTAAAAGACACACTTGAAATATTTATGGGTACAGGTACACAATGTTTCCAATTTACTCAGAAGTTTTAGGAACACACAAGCACATGCACACACACACACACACACACACACAGAGGAAATGATAAATAATGTAGACAATTGGTGAATCTGGGTAGAGGGTATAGGAAGTTCCTTGTATCATTCTTGCAACTTTTCCATAAGTTTGAAATTATATAAAAATAAATTATAACAAAAATGGTTGACCAGAAACTTTTTTTTTTTTTTAGACAGAGTCTTGCTCTGTCACCCAGGCTGGAGTGCAGTGGCACGATCTCTGCTCACTGCAAGCTCTGCCTCCCGGGTTCATGCCATTCTCCTGCCTCAGCCTCCCGAGTAGCTGGGACCACAGGCACCTGCCACCACGCCCGGCTAATTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCGTGTTAGCCAGGATGGTCTGGATCTCCTGACCTCGTGATCCGCCCTCCTCAGCCTCCCAAAGTGCTGGGATTACAAGCTTGAGCCACTGTGCCCGGCCAACCAGAAACTTTTAATTTCACCCCACAGTGCTAAAAATATTCCTAAACTATGAGTCTACTTTCTTGGTTTGGTAAACACTCTCTAAGAAACATAACCGTAGCTCTCTGAAATAATTAAGAAATTCTTCAAGATCCTAAATCTTCAATAACCATTTATGCATGATGAGAAAAAGTTAGTAAATTTAATTTTCCATATAACCAAAACTTATTCCTTTAAGTCATTCTTTTAGCAAGTGTGTGGGAAACTTCTATGTACCAGATACACTCTAGGTGTTGATCCCTGCACTTGTGGAGTTTATATCTAGCAGAGAGAGAGAGACAACAATAAATGTAATTAATAAGTAAATTATATACTGTAGGATAAAAAATGATAAGTGCTGGAGAAGCAGCAGAGCAGATGATGATAAGTGCAAGGGCAAGGGAGGTCGGGCTGGGCTGCAATCTCAAATAGGGCCTTCTTGTGGAGAAGGCCTTTGAGTATAGGCTTGGAGGTGAGGGAGTGAGCTGTGCAGATACTCTGCCTAAAGGCTCTCCAGGCAGAGGGAACAGCCAGTGCAGAGACCCTGGGGTAGAAGTTGCCCAGAGTTTCAAGGAGCAGTAAGGAAGCCACTGTGGCTACAGTGAAGTGAAAAAGTAATATTTTAGCTCAAAATCCTCCACTGCCTTCCCATTTGTCTCAAAAATCCTCGCAGCAGGTTTTAAGGTCCTACAGACCTGATTTCACTACCTTTCTGATTTCACCTCTTACTTCTCTTTTAAGTTCATAAACATTTTTATTTATTAATATTGGAACAAAAATATCTTTTAAAAAATGCATTATTGGCTGGGTACGGTGGCTCACGCCTGTAATCCAGCACTTTGGGAGGCCGAGGTGGGCAGATCACCTGAGGTCAGGAGTTTGAGACCAGCCTGGCCAACATGGTGAAACCCTGTCTCTACTAAAAATACAAAAATTAGCTGGTCGTGGTGGTGCATGCCTGTGGTCCCAGCTACTCAGGAGGCTGAGGCATGAGAATTGCTTGAACCTGGGAGACGGAGGTTGCAGTGAGCCAAGATCGCGCCACTGCACTCCAGCCTGGACAACAAAGCGAGACTCCATCTCAAAAAAAAAAAAAAAACAGTCTCACTATGTTGCTCAGGCTGAAGGGCAATGGCTATTCAGAGGCATGAACATTGCACACTACAGCCTCAAGCTCCCAGGCTCAAGCAATCCTTCTGCCTCAGCTTCCAAGTGCCACTGGTGTGCATGACCACACCTGGCTTTAGTTGAGCAAGTACTGAGCACCTTACATATGTTAAAACATACTACAATTCATCCTGGTGTAGATATTAAACTCCCTTTTAGAAAAATGTATGCATAGTGAATGATATATTTACATTTAGGTCAAAATGCTTCTGAAGAAATCACTATAGAGTATTAAAGTGTATCAGGAATCATAAATAGGTATTACTAAGTTTGCATGTCAAAGGTCAGCTTTATACACTTAATAGGAAAGTAGCCTCAAATTCATCCTAAGTTTTGGCAGCCAGCCTCCAAGGTGGCCCTGATGATTCTCACTTCATGGTATTCTAGCCCTGGGTAGTCTCCTCCCATACTGAAGAGGGTTGACCTGTGTGGTCAATGAGATACTGTGGAAATGGAGTCTTCCTATTCACTTTGTGGGGGAAGCCAGCTACATGAGAATATTCAGTATATGCAGAAGTCCACTTGCCTAGGAAGTGAGGTGTAGTCATGCACGTGAGCCACCTTGAAAGCAAATCCTGCAACCCTAGTCAAGCCTTCAGATTACTTTTTAAAAAAAAAAAAAAAAAGACATGGTCTTCCTCTGTCACCCAGGCTGGAATGCAGTGGCACAACCACAGCTCACTGAAGCCTCAACCTGTCGATCTGCTGGGCTCAAGCAGTCCTCCCACCTCAGCCTCCCGAGCAGCTGGGACTACAAGTGTGTGCCACCATGCCTGGCTAATTTTTAAATTTTTTTGTAGAGACGAGGTCTCACTATTGTTGCCCAGGCTGGTCTTGAACTCCTGAGCTCAAGCGATTCTCCTACCTTGGCCTCCCAAAGTGCTGGGATTACAGGTGTTAGCCACCGCACCCAGCCTGCAACCTCTTAAGAGTCAGAATCACTCAGCTAAGTGACTCTTGGATTCTTCACCCAGAGTAATTGTAGAGGATAATAAATGTTTGTTTTAAGCTGCTAAGTTTTAGGGGGGTAATTTGTTATGCAACAACAGGTAATGCATAGAAACCTGTCCAATATAACTCATGGAAATTTTGTCTTGCCATTTCATCTATTGGGATGGGAAAAGATTGAAGGACTCTTAATTGTGAACAGTCAAAAGGTTGAAAATGTTATAAGAAGTTGCTTTAAAGAGCAGCTCATAAATCAATCTTTGTAGGAAAGCTGACAATTTCCAACTATGGGGTACAGAAGTTGGGCCTTGGAGTATACTAGGTAATTCATTTTCTTAAAACTGAGGACCAGACCAGGTACTCTGTACCTCCAGTAAAGATCAATGATCACAAGGGAGAGTCACACAGGAACTAATGGAAGAAAAGGAACCCAAACTCAGACTCCTGCTGCTCCCCTCTCATTACTCGTCACATGCTTAGTTTTTTAGACCATTTCTGCCAAAGTAAACAACAGTAAATAACAGCCCAACTTACCTTTACATCTGTATTTCCTACTCCTTTTATTTCAGGCACCCATGAGTCAAACCAAACAGAACCAACCACCAGTCAAGAAAATTACGCCTTCTTAAAAACTAATCTATACCTCCTACCACACACACAATGTGATTTTTCATACAAATCACATTGTATTACACTTCAAACATCTCACTTGAGTTCTAATTATGAAGGCAGGGTCATGTTTTATGTTTTTGTGTACCTGAGGCTTAACACAGCACCTCTAGGCATATTTCAGTAAATACAGCTGGTATACGTCGTGCCATTTGACTTCTGTATTTTAGTTCCTTCTGCTTTATCATCTTAGAACACACCCTTCTCATATACCTCTGTATCTAAAATCCTGGCTTACTTCAAGTATCATCCCAAAGAAATATTCTAATTTCTACTACCACCTACCCCCATTGTCATCCTACCTCATATAAAACAGAAGTAATCCCTACCTCATCTGAACCCCCACAGAATCTAGATCTCCTACATTAAATCTTAGTTGAATGAATTAAGAGATTGAGTTCAGGACTCGTCTCCTGGAAGTCTTCCTTGAATCTGCCCTCCTTTGCTCTATCCCAACATGCACTACAATGTATTAAATCATTTGTGTGCATGCTCCACCAGCATACCCTTCCTTCTCTGATGGCACCTAGAAAGGATCAACATGCTTTCAGGACACTATCAAAAACAGTGTTACCACACTGACAGTATGGCCATTCTCATCTTAGAAATGCCTCTTTCAACTAAAAATGAATATTCTTTCTTTTTTAGATAGCAGATATATCAATTTACATGAAGAGTTCGAAGGCTAGAACAATAAGCCCAGGTACATTAAGACTAATGGTAGAAAATCGGAGGTACCAAGGCCCTATGAAAACCAAAACCACCCCACCTTCTTTGCTGCTGGCCAGATTTTGGCAGCTGAACTCAGTTAAAGTTCATGTTCCTGTTTTCTTGATAGATGTCAAAATGTAATCTAGAGCCTGCTATTCAGTATCACCTGGATGCTTGTCAGGAATGCACTCTCAAATGGTCCAGCCACCTTAGAAAATAGTTTCCCGGTTCTTTAAAATGTTAGTTACCATATGACCCAATAATTCCACTCCTAGGTATATTCCCAACAGAAATGAAAACATACTTTCACACAAAATCTTGTACATAAATGTTCATAGCTGTATTATTCATAATAGCCAAAAAATGGAAACTGATGCAGGGACACAGAAAACGTGCTATAGCCATACAATGGAGTATTATTCAGCCACAAAAAGGAATGAAGTACTGATACATGCTACAACATCGATGAACCTTGAACACTAAGTGAAAGACGCCAGGTACAGAAGTCTATAAAACGTTATGAAATGTCCAGAAGATATAAATTAAGGCAGAAAGTGGATTAACAGTTGCCAGATGCTGGTGGAGGGGAAAAGGGTGGAAGGGAGAGGGGGATGGGGAGTGATAGGTACAAGGTTTCTTTTTCAGCACGGTGAAAATGTCCTGAAATTAGAATGGTGATAGTGGAACAACTCTACATGCTAAAAAACAGTTAATTGGACAGTTTTAAAGAGTGAATTTTATGGTATGTGAAATATATTTCAAACTACTTTTAAAAAAAGAGAAAATAAATTCAAATTCTCCAGGTTGACCCCAGACCTACTAAATCAAAATCTGCATTTTAACAAGATCCCTGGTGATTCCCATACACACTGAAGTTTGAGAAACAGTGATTTAAAAGATACATGGTCAAAATTGTTCCTCTGGTTAATCTCATTCACAGAATAGTTAACTTGATTTCACTAGGGTGAATTTTTTCTGCCACAATTGCTTGCTATACAATTAAATGCTCATATTGATTCTACAACTTCTGGTTTTTCCCTCAAAAATTTGCAAAGTTTTAGTACTGGTTGGAACCTGCACCGAACTAGGAGCAAAGCCTTGGCACTTTTTCTTTTTTCTATTGAGACAGGGTCTCGCTTTGTCGCCCAGGCTGGAGTGCAGTGGCTTGTTCTCAGCTCACTGCAGCGTTGACCTCCCAGGATCAAGTGACCCTCCCACCTCTCAGCCTCCCAAGTAGCTGGGGTGAGAGGTGCACAACATCAGGCCCAGTTAACTTTCTGTCTTTTTAGTAGAGATGGGGTTTTGCCACGTTGACCAGGCTGGTCTCGAACTCCTTAGCTCAAGCAATCCTCCTGCCTGAGGCCTCCCAAAGTGCTAGGATTATAGGTGTGTGCCACCACATCCGGCACACATGTATTTTTTAATCCTCAACAGTACTGGGTATATAGAAGATGCTGTCACTTTAATTAAACCACCAGTTTTGAAGGGAGTGGCAATAACATACGTAAAGTGAACAAAGAAGGTAGAGAATCTAATGGGAAATAAGACAAAAAAAACTCACTCACTTCAGAAAAGTTTATTAAAGGTAAAATCAGATTTACAGAGTATAAAACAATAAGGGATAGAGGTGAAGAGGTTTCAAACAAACTATGAGTACAATAGAAAGTAAATTACCTACCTGGGGTTCTCACAGCACTTTTTCTTTACTTCTGCACAAAGCCTAATGTGTTTTTTAAAAAATCCTTGGAAAAGTCTCAGCAGTCATATATTCTCATGATTTAGCAGTTAAACAAAATGTCCACAATCCACAAAGAAAGAGGGGTGGACCTAAGTGACAGGGTACTAAACATATATACTATGATAAGCTCTGCTTCCTCTGTTCCAGTTCTTTAAATTTTGTGTCTGTGTTTTTTGGGGAAACGGTTATCATGCAAAATGACTGTCTTGGAAGCAGGAGTTGAGGAAAGGAAATTCTGGGCTCTCTAAAAAGCCTTCTTGCCTCCTTGGTGCAGTAAGCAGCATGTCTTGTAAAAAGCCTAACTTCTACCAGACTTATAACCATATTATGCAATTGGTACTTTTTTAACTAAGCAAATTTTATAAAGAATTTGAAACGTTTTGTGGGTACTTATAGCCAGGTACTGCACATAAATATCACACTCAAATTAAGAGTGCAGGCTCTGCAATCAGCCTGTATGGGTTCAAATATTGATCCCAGATCACAGTTATGCAAACTTAGGCCAAGTTACTTAATTTTTCTGCCTTCCTTTAACAATAAGCTTTAGTATTAGTACATACCTCAGAGAACAGTTATGAGAATTAAAAAAATATACGTAGTTTAAAACAGTACCTGGCACACACGAGTATTTAGTGTAGATGCACACAGAGCTTCTTTCATATAGAATGTGTCATATTCAGATTTACACACTAGTTATTAGTGTTAATGGGAAAATGGAATTAGCCTCATTTTATTAGATTTTGATTCCCTAAACTACAATTCTATCTGTATCATGTCAATAAAAATGAACTCCTTGAGCACATGAACTATATGCTAGTCTACCTTTGTATACTCCAGGATGGCGGAATGTGTCTTTTTACCACATGAGGTGATGCCATTAGTATATTCCAGGGCCTGGCACGACATCTATTACATGGGTGTGTAATAAATGTGGAATAATTTATTTCTGGTAATTTATGGATTATCTACAAAACCAATATAAGTGGATGTTATTAGAGACCTTTAAAAACCTATAATTTTACTCATATTTGCTGCAAATAAGAGTAATGCAAATGTAATGCTGAATGGAACTTTTGAGGCATTAAAGATTTTTTTCCTATATAGTGAGGAATAAAACTAAGACTTGATTGAAATAACTTTTT";
        const SV1_CHR5_UP_9399: &[u8] = b"GTTTTACTGACTTAAAAGGAACTTGTAATAAAAAGCCCCTTTTCAATGGGGGCCTCTGTGTGTTACTTTGTTCCCTTCATCACTGTTAAGGTATATTATTTGGCCTCAGGTTAATCTACCTTTTTAGAGACCAAAAATGACTTTCTTTACACTCTGCTGTGTTTTTTCAATTATGGGATCTTACAGTTTTCGTGTTAGCTCTCCATGTTGTACTGAATGCTCAATGACAGATATTTTCTATAAAATAAAATATAAAATATTACTAGACTAATTAGGTCTTTGTTTTGCTGTGGTCATGATGGCCTATCCAGACATTTCATTCTTGGTTTAATATCAGATGTGTTAACGCATTTCTTTTGTTGTTATTGAAACAGTGGATCACATTCAACACTTTTGGGAGAATCTGAGGTTTATATTTATATGATAATTTTGCATGTTACTTAACATCACTCTTCATTTTTCTTATGTCCTATCCGTGGTAGCTGCAGCAAGTGTTTAGCCTAGATTTTCTGAGATAGTCCTAATATTAAATATTTTTCTCTTATTTTCAGACTCTTTATTACAGTGTCAAGACAGGGATGGCAAATTTTTCTTTGGAAAATAAAATTACAAAGTCAATACATGCCTTAGAAATGACTGACCTAATTTGAGCATTTCTGGGGCAACCTTCTTCTTACTTCTTCTCCCATTCTTGGGCTCTGTTAGGATGCCGACTTGTAGAGGTTGGCATTGACCTTAATGCTCAAGGCCTTGGGAAGCTCTTGATCTGTAAATAACATCATCTGTTTCCTGCCTCTGCAAGAGGAGATTTTCTGCTGAATAGACTGTGCCTTGGTTTCAAGGCTCTCTTATCTCTTGGACAAGTGTCTGCTGCTGCTCTCCTGGTAATTTTTCTAACTGTGACCTGGAATTGAACTCTGGTTTTCATCTTTTCTCTTCTTCCTCTTACTCAGCCACAGCCTCCTGGTTTACATCATCAGGGATTTTTCCATCTCCATTACTCTGGCCCTTCTGGTTCAAGCTTTTAGCCTTAAAAACCAATAGCATCCTGACTTGTGACTCAGCTCAACCCCATCACCTGCTTTCAAATTCTCCTCCATATTAACTCCCACCTACAGACTTTCTCATGCTCTCTCTCACTACACAAAACCCATTTCCTTCCTTATATTTTCTGTTCCAATCTTTGGTTTTCTCTTCTCTGCCACTGCATCTATGTTTCTCAGATGAATTTCAGACCATTGAAGCTACAAGTAACAGAAGCAGAGATCTACTCAGAAATTAGCATTTAAAAAGAAATATATGTAATCCTGAGAAAAATGTTGATATTGAACTTTGAGAGTTCAGCTTCAAAAGATGAGTGCTACACATTAATATATTTAGCTTTTTTTCATACACAAACCAGTTTGTTTTAATTTATTCATTAGTGAAAAGAAATACCAAGGTAGTAAAAAGGCTTGTAAAGTTAATTATTCAACTGACTTGAGAGCTTTTCTAAAACCAAATTTTGCAGGCAATTTGATCTGAATACCAAGCTTGTTTGAACATATGGCCCAGTCTCAAAAAAATACACATATCATAGCCAAGAGCCTCATATGTTTTTAAACTATTAAGTGTTAGATAAACTTATTAGCCATCAATAATAACCCAGGTAGTTTCCAGCTTTTCTAATTGTGAGTACTTTCCTATGTGCATATATTGCTTATTTTATACCTTTTTATTCCCCAACAATATCTAGCCTGACCTGTAGTTCATGACAAAAACACTAATGTCAACTCCCCTTATTTCACATACCAACATGGTTTTTCAGTAGCTGTCCGTCAAAACACAAGGTGATTGTATAATAAAGATGCTATTTCCAATGAGATAAACCACTTATATCAATAAGGAAGCAAATTGCACTCAAATTAATGAAGAAAAGAAATCAATCACCTGGCCTTTTTAGTAGTCTGCAGACTATATTGGTTTCATTTGAAATATATGTTTTTGGGCTAGGGCTTTCTCTGGAAGGCTAGAGCTTTGAGGAGTTACCAATATGGTAGTTGAAGTCATGGGGTTAGATGATATTTCCAAGAGATACTCATTGTTTGGCATTAAAAGAAAAGTCAGTGTTTCGTTGGTAGGAGATAAATTTAAAACAGGTAGGATCTTTTGTAATCTCCCAAAGTCACATTACTTTATCCTAACTGAGGTCAACTCTTGAAGTTGAAATGTCTGTCTCTATGTGCAGGCCTCTGCACACACACAAGTGCACACATACTTATGCAAGTGTACATGTGTGCACAAATACACACACACATTACATCAATCATTTGAATTACTTATACACATAAAAAAGTATGGCATATTTATATAAGACTGTTGAGCAGAGAGGCAAAGTCAAGCCCTCATAAATATGGGTAGAGAAGGGTAAGCATTTGTTGAAATCCCTGTGGTAATCATGGTTGAAATGCGGGATAACAGAAGAACCCAAAATAAATAGCCTTAAATATTATGAATCTTTTTATATGCTGTGTGGATACCAAACACACACACACACACAAACACAACACAAACACACACACACACACACACACACACACACAAAGGCTCCACAACTGCGTTCTTAGCTGAACATAGATGTTTAATGGTCTTAGCCCCTAGTAAAATTGTAATATGGCTAAAATGCATCCCTGGCACTTCAGAAATACAGAGCTGAAAGTACCTAGCAGTCATTTAACCTAAATATTAATTTTACAGATAAGAAAACTAACAATCAATATGATGAAATGATATCTCAAATCTCACACAGACCATTGCTTCCTCAATCCATGCGACATTTTCCTCTTGATGACAGGAAGCAGCTGTCTTTTGGGATTTTCCCTAGGGCAAAAGCCACATCTGATTTATATATGTTCCTCTACCCCAGAGTGTTGGCTAATTTTAAAGTCCACACTTAGTTTTTGTAATGGAAAAATGCCAGCACTTTACATTTTCCTCATGGGTGTAACAGTAGCTGCCACTCATTGAGCATTAAATTGGCCAGGCCTCGTGCTAGGCACTTGATTCATTGTGTCTCATTTCATCCTTACAATAATCTTGTATATTGGATATTGTATTGTAATTTTATAAATAAGGACAATGAAGCTGAAAAAATAGAGATTATGCCTCAGACAGTATACTAGAAAGGTGATAAAATCAAGATGTAAACCCAAGTCCATCTGATTACTAAGGCTTTTCTGTGCTTCTTTCATCACTGGATTCTATTACCAGGGACCAGGGATAAAAGAAGAGCAACAGAGGGCACCCAAACAGAATCACCTCTGTAGAGTGCTCAGAAGAAACACTGTAGAAGCTCTCCTGACACAGCTACGTGGCCGGCCAGCTCTTATTTAGGAGAATGGTAGGTAATGCTGTTCCAGCACTTAGAAACACATGCTTGATGGAAAGGAGTGGGGAGACACTCCAACAAAGTCTCTCATGATATCACTGGGTTCAGTTTTACCAGAGCAGACTTCAGTGCCTGCCTACATCAAATTGACTGGTAGAACAAAATATCCTGCTACAAAATTCTAATAATTCTGAAAAAGAATAGATACCAATTTGGGATATTGCCTAATTGAAATTATTTACATATCTGAATTTAAGTATCAAACCTAATCCAGCATGGGTTTTTTTTGTAATAAATTCTCAAACTCCCAAATATTAGGAAATATTATCCACAAATTGTTGGGGACAGCTGGAAAGTAAACATTTTGGGCTTTAGCAATTTCTTTGGCATGTCCTTTCAGGAGCCTTAAGAAATGGATTGCACCTTGATAAATAAGAGGTAAATTTCACACGGAATCTGAAAAGTAACGAAGAGTAGGTGGGATCAGATCCAAGGAATTATTTGGTAGGAGTTATGGATTTCAGTTTGCCAATATGTAAAATATACCTCAGAATGTGGCCAAGGAAAAAGATAATGTTTGTCCCTCAACCTTTCCACTGAAGATCAAGAATCCAAATCCCTGTGAGAACATCATGCCAGCTGACATGCTAGATTCTGTCACTCCTTGGCTTAAAACCCTTCAGTAGTTACTCATGGTTCTTAGAATAAAATCTAAACTGTTACGTATGGATTTATGGCTCTCCCTTATTGTCTCTTCTTCTTTATTTTCAGCCACACCACTTATTCTACTCTCCAGTCATAGTTTCTTTCCTCTCCAGTTTCTGTCTCTTCTTCAAGCCTTATCTTACAATATTCCTTCTTGCTGGGACATTCTCTGCTGCAACGCTCTCCTGCCCTCCATATTCCTTCCATTACCCACACAGCCACTCCTGGCTGGTAAGCCCCATTCATCCTCCAGTTTGCACTTGGACACCACTTTTTGCAGAAGCTCTTCCCTGACTCCCCGGGTCTGGATTAAGTGCCTCCCTGTGAGGCCCTCACTTCCCTCTGTAATTATCATAGTTCACTATAACTTCTTGTTATATGGTTTCTTTTGCCAGTTAGACTGTAAGTTCCAAAATGGCAAAGACATGCTGCCAATTAGCAAATATTTTTCATGTTCACTCTATGCTAGACATTTGGGATACTGTGGCACACTAAATATAAAGTGTGCCCAACATTGCGTCTTAAAATGAGGCTTTTCCTCCCAGATGTGGTGCATTTATGATAGAAGACATGCCTAGGGATACCATGGACCTTTTTGTTCCATGCATATACATGAGGCAGGGCAATTTCTAGAGGATGGAATCACATTCTCCTGGAAGGTAGAATTAGGGTGCAACCATTGGAAATTGCCTCTGCCTGGGCTAGATAAGGCGGTGCCAAGGGTAAAATAACTTTGGTGGATTTTTGAAGTACTATGTGTCAAACCCTATGCTGAAAACAAGAAAGAGATTATTCTTGAACTGAAGCCAACATGTCTCAAAATACTCTGAGCACGAATCTTAGTGGTCTTTATGGTGACAGTGTTTGATAGTACTAACCCATTATAAGATTACTTTCCTGTATGTACTTCCTGCTAATTTATTTAACAAAAATCCTGATATGTGATATACCTGCCAAGCAATTAACGAGATTAGAAATGAAGTAGTCCAGGAATATAAACTGCAGAAGAAAGCAATTTTCACCCCAAAAGTTTACATTTGGCTGAAAAGCCACAATTTAGACCCCATCTCACTGGTCTAATAACACCTGAACTAAAGGAGGCATTTCATTTAATTATCCAAACATATTGGCATGTAAATTCAGGCTATCAGTAAAAATGAAGCGAGATGATGAACTCATCCCTTAGGACTCGTGATTTTGAACAGCTTTTCTCTTTTTAGGATAATTTGTGCTGCTTTATCATCTCAGAAAATCTTTCATTTGTCATGGATGAACTGAGATAAGGGAAGTTATTGCCACCTGGGTGCCTCTCTAATTTTCTAGTATAACAATTGGTATATATTCACCCAGTGAGCAGATTATACAATTTTACCTCTTTCCCTCAATCTAAGGGCCACTGGGAAAATGGAAAAAGTTGAGAGAAAGGGAGAGACAGGCAGAGAGAAGGTAAAAAAAAAAAAAACCCAAAAGAGTAGAATTTTATATTAGATGTTTGACATGAGATTTAATGAGTCTACCTCTGTGGTGGCTTTGTGAGAGACATCTGTTAGTCTTAAGTCCAGAAGAGATAAATTTATTATTATTAAGAGGAATTTGGGGCCTCTGAACATACATGTTAACTTCTTTTTCTTTATTAAATTACTTTAAAATTATAATGTAGAAAAAGTGGTATTGATACTGCAAAGTAGATATAGGACTGGTTACTGACTGAATAGAGCAAAGGAAGTGACTGCTGAAGTCTCCACAGGGGAAAGGCACCAAAGACCGTGAGTCATTTCCCTCTGCAGAAGCCTTGAGGGTCTCAGGGTTTAGGGCCACTAGAGATCAGGATAAGCAAGGCCCTGGGAAGGCACTTAGCTAAAAATAGAGTGATTATTCAAAGTCTGCATTATAAACTGAGGTCTTTTCAAAAAGGCAATGATTAACTCTAGGAAAAGCCAAAAGTTGTCTGAGAAATAAACTTGGAAAAGCGATGGATGTTATTTATGTAACCATAACCATGCTAACATGCTTGTTTAAAGAGAATGTGTGGTAGAGCTATGCTGGGAGGCTGAAGAAAAGGCAAGTCGGGGTGTGGTGATGGCAAGGGAATGCTGAGAAGCGCAACATTTTTCAATGACTACCAAAGGAAGCTAGTAAATCATACATAATCGTGACATATGAAGACATATCAGTAATATTATCTATAAATGTGGAGGAAATAGGGTGAAAAAGTTGAAGAGTTGAAAATGGTTGCTCTGGGGCCTAAGGCTGGAGCATTGGGTAGAGTGGGTAGGAGAAGGGACCACTGCTTTCTAACAGGGCACTTTTATCTCTATCTGATTTCTTAAACTCTGTACATGTATAAAAACAAAAACGTTTTTAATAATTAAAAAGAAGAGAAGTGGGTGGCTTAGGTTGCTGGAGTAGTGGGGATATTAGCCTGGAAGAAATTTTTGATCCCATACCTTTTATTCATTAGCTTTATATACTCAGAATTTCAGGATCTTCTGTGTCAGTAAGTAGGTGATACATACTCAAGCCTGAATTGGTTCATCACTAAAGTAATCATAGCAGTTTGCAGCAAAGAGAAGACAGCACAAAAATTCAAGCCACAAAAGGTTGCACTGTGACTCTTCTGTAAACCTCAACCCAGTGTCAGACGGCTGTTTTTTCCTTTCTTACTGCTATATTTTCAGTGCTAGCACAGTGGCTGACTCACATGGGTGCCTCAGAAGTAGTTGACAAAAATGCACAGAGATTACAGAAATGTTAGTTAAGAAAAGATTGATGAATTAATTGGCATGGATTGGGAGGAAGGAAGTTCTAAGGAAGACTCAACTTGCAAAAGGCCAAATATAACTGGGAGCTAGGCCAAATTTTATCCCTTTTAAGGAATCAAAACCAAGGTTAAGCCAGGGTCAAACCACTAATAAAGGAAAATGAGAACAAAATAAGTTCAAACTGGTATATCTGTGAATTTAATTTGCTTGCTAAGCACGTTGTGTATGAAGTGGGTGGAGTTTGTGAACTGAGGGTGTTCCGTATCTCATATATAGTCCATATCTCATATACATTATTCTAGTTGATATTTCAAAATATAGAAAAATGACAAAGTTTTCATCATTCAACTTATTTGGATGGTCAAGAAAATATAGAGACTATGTGATAAGTGACATAATCAATCAAGTTCAAAATATAATTTTGAAAAAAAGAAGTGGTCTTCTGTCTAACTAGGAATACAAATTTTATGTTTAACAGCATGCATTGTTTACTAGGTCTGCCTTAAAAAGTACCGCACACTGGTTGGCTTAAACAACAGAAATGTATTGCCCTGAAGGTTTGAAGTCTATATTAGTCCAATTTCATACTGCTATGAAGAAATACCCGAGACTGGGTAATTTATCAAGAAAAATAGGTTTAATAGACTTACAGTTCCACGTAACTGGGGAGGCCTCACAATCATGGTGGAAGGCGAAGGAGGAGCAAAGTCACTATCACAAGAACAGCACAGGAGAAACCCACCCCCGTGATTCAATTACCTCCCACTGGGTCCCTTCCACAACACATGGGGATTATGGAGCTACAATTCAAGATGAGATTTGGATGGGGACACAGCCAAACCACATCAAAGTCCAAGATCAAGGTGTTGGCAGGTTTGGTTCCTCCTGAGGTTTCTGAGAAAGAATCTGTTCCATGCCTCTCCCCTAGCATCTAGTGGCTTGCCAGAAATCTTTGGCATTCCTTGACTTATAGATGCATCACCCCATCTCTGCCTTGATGTGCACATGGTATTCTTCATGTGTGCATTTATGTATCTAAATTTCCCTTTTTGTAAGGACACTAGTCATATTGAATTAGGGGCCTACCCTAGTGTATTAGTCAGGGTTCTCTAGAGGGACAAAACTCTCTCTCTATATATATATATGGGGAGTTTATTAAGTATTAACTTACATGATCACAAGGTCCCACAATAGGCCATCTGCAAGCTGAGGAGCAAGGAGAGCCAGTCTGAGTCCCAAAACTGAAGAACTTGGAGTCCAGTGTTCAAGGACAGGAAGCATCCAGCATGGGAGATAGATGTAGGCTGGGAAGCTAGGCCAGTCTCGTCTTTTCACACTTTTTTCTACCTGTTTTATATTCTAGCCATGCTGGTAGCTGATTAGCTTGTGCCCACACAGGTTAAGGGTGGGTCTGCCTTTCTCAGCACACTGACTCAAATGTTAATCTCCTTGGCCACACCCTCATAGACACACCCAGGATCAATACTTTGCATACTTCAATCCAATCAAGTTGACATTCAGTATTAACCATTACACCTAGTCTACTATGACCTCATCATAATGAATTACATCTTCAGTGATGTTATATCCAAATAAGCTCACATTCTGAGGTACTGGGGTTAGGACTTCAACCTATAAATTTGAGGAGATACCCACTATAATGAAGAAATCATGTAGTCTAGGTTTTCTAAAACAATAATCTTAGAGATAGACAGACTATCCAAAAGGGTAGATGACTGGATAAATGGAAGTGTCTGATTCTGATTGTTAGGCTGGGTCCAGCCCAGAAGATGATGATGATGTGTGTCCTTGGGAACAAAAACTAGTAGAGTAAGTGTCTCTTATCTGGAAACAGCACTAACAGCCAGGTGAAAAAAATGCAAAATATTTGAATAAAATGAATTGGGAAAGGAATAAGGTCCAACAGCAGAGGATCCAACTGCAGATCACAAAATCAAGGAGAGCCTACAGCTGAGACACAAGACAAAATGAAAAAGCTAAAGAACTGAAGAGCTGGTGAAATGAAAACAGAATACCGAAGACTGAGCACAGAAATCAGAGAGCTATGGGGAAATACCTTAGTTCAAGCTATAACCTGCTATCATCCTTTGCATGTCTGTGGCAAGCGGTGTGAGCAGATTAGGTATATTTAAAAGTCCAGAACCAAGAAGCATAATAATTATTTTTCTGTCCAACCATAAGACTCATAATTTTCATATCAATGTGATATTTGAAGAACTTAATATCAAATTGCATCTGAAGTTAATTTTTCCCTTGAGTAATAAAAGCAACTTAGAGAGAATCATAATTTGTATGCTTTGTGCCCCAGAAAACCTCTGTGTGGCTACAAGTAGCAGGAAGCCAGACCTAACAGAGTTATGATCCTTGTCTCCAATGTCCCTCAAATTGCACCACAGTCTAAACGGCATGTACTTCTGACCCCACATGAATATCAAGTTATTACAAACTTATGTGACTTTAATGACCTTTCAAAGATAATGCAAACATGAGAACATTCCTAAGTACATGCCATGAAAACTTATATCCAAATGGATGTTGCACTTC";
        const SV1_CHR5_DN_9399: &[u8] = b"TACTTTCTTGTTCAGAAATGAACAAGCTGATCCTAAAATTCATATGGAAAGACAAGAAATTCTAAATAGAAAAACCAATCTTGGAAAAGAAAAACACAATGGGAGAAATTTTGAGAAGTTTCCTGATTTCTAAACTTGCTACAAAGCTACAGCAATCAAGACAGTGAGTGTGGTCATGGCATAAGGACATTATATAGACCAATGGAATACAATTGAGTGTTCAGAAAAAAACCCATACATTTGTGACCAGTTAATTTTCAACAAGAGTTCCAAGACCGTTCAATGAGGGAATAATAGTCTTTCTAACAAATAGTGCCAGGAGAAGTAGATATCCACATTCAAAAGAACAAAGTTGGACCTCTACTTACACAAAAACTAACTCAAAATGAATCACAAACCTAAATGTAAGAGCTAAAACTATAAAATTCTTAGAACAATACATAGTTGTAAATCTGCATGGACTTGGATTAGCAGTTTCTTAGATATGACACTAAAAGCCCCAAAACCAAAGATAAGTACATAAATTTGTCTTCATCAAAATTGGAAACTTTTGTGCTGCAATGAACACTATCAATAAAGTTAAAAGTTCTCAGGATGGAAGAAAATATTTGCAAATCATATATCTGAGAAGGATCTGGCATCTCCAATATGTAAAGAATTATTATAACTCAACAATAAAGAGACAAATAACCCAATTAAAAATGGGCAAAGCATTTCAACAGACATTTCTCCAAAGAAGATATAGAAGTGACCAATAAGTACATGAAAAGATACTCGTCTTTATTAGTCATCAGGAAAATGCAAATCAAAACCACAATGAGATAGTCTTTCACACCCACTAGGATAGCATCAAAACAGAAAATAACAAGTATTGGTGAGGATGTGGAGAAACTGGAGTCCTTATGCATGCTTGTATAAATGTAAAATTGTACAGACCCTTTAGAAAACAGTCTGGCAGTTTTTCCAAATGTTAAAGACATATTTGCCATTTAACACAGGGTCCCACTCTTATGTATGTACTCAAGAAAATTAAAAACATATTTTCACAGAAAAACATGTGCATAAACGTTCATGGCAGCATTGCTCACTACAGCCAAAAAGGAGAAACAACCCAAATGTCCATCAACTGATGAATGGATAAACAAGGTGTGGTATAACCAAACAATGTAATATTATTCAGCCATAAAAAGGAATAAAGTACTGTTTCATGCTACAGCATGGAGGAATCTTAAAAGCATTACACTAAACAAATGAAGTCAGACGCAGAAAGCCACATATTGTATAATATCACTTACATGGAAATTCCAAAATAGAAAAATCCATAAAGAAAATAGGTTAGTGGTTGCCAAAAGAGATGAGAGAAGGGGAAAATTAGGACTGGCTGCTGAAGGATAAGTGATGTTTTTGGAGTAGAATGGAAATTAGTGTTTGGAACTGGATAGAAAGATAGCAGCACAATATAGTGAACATACTAATAACTACTAGATTGTGTACTTTAAAATTATGAACTTATGATGTGAATTATATCTCAATTTAAAAAAAGAAGTAACAGTTCATTTTGTGCTCCTGCATCATAGTTATTTGCCTACATTTTAAACAATAAAATAGAAGTCATGTTGTCCATAGGACCTACATAAGAGTTACTGAAAAAAAGTTCCTATATGAGCCTGAGCCAGGTGGCTACAATGATACCTATCTGGGTGCCCAAAGACCAAATGTGGAGGAAAGAGGATATCACACTTAGTATAAATAATATAAGGAATATAAATGGAATTCAGGCACTATGTGTGTCACCCACACATGCTTTGAAATATGACCAAGAGTTGCTCTTTTGAGTTTCCCTGGGCTACTGGCTGTCTCTTTCCCTGCACCCAGTGGTTTAGATAGATGTGCATATTAAAGAGCAGCTAATTCAACTCAAGCAAAGAACAAAAGAGATTTCATGCTTAAACTTCAAAATTAACATGAGAGCAATTCTAGGAATCTGTCTCTCTACCAAACAACATCAAGAGACTAATAAGACAGAACAACTTTACTGGCTTTTACCCACACAGTTATAGACAAACTGAGAGAGAGGTACAGAGGGGTTTTGAAAACAGAATTTAGGGAGCCATAGATTGCAAAGTGCTGCCCCTTCCCATTTTTCTCTATTGCCTTTTACCGTATTTTCTCATACAATTTGGCAATGGTTTGGGCCTCTCTTAGGGAAGATTCCTCAGAAACAGACTCTGAGATGAAAATTTGCTGCAGGAATTTTACAGGTAAACACCCACGGATTAACCTCTGTGGTGATGGAGGAGGCAGGTAAGGATGAGGTGAGTTGTGGTAAACACACATGGATTAACCTCCGTGGTGACGGAGGAGGCAGGTAAGGATGAGGTGAGCTACAGTGCAGTGCAAGATAGGCTTTGGCCAGTCCCAGGAGAGTCAGATGGCCTAGGGGGAAGGGGCTGTGGCTTTATATGTCCACACCAACCTGCCGTTACTCATGAGTGAGCAACTTTGGGTTGAAGGTAATTTTTGGAGAGCAACTCAGTTAACGGCCATAAGCCACCTAAATTTCTACCAGCTGGGAGAATGAGCTCTGTCATCCTGAGGGGAACCTGGATAACGAGCTACAGGATCCACCACAGAGGTGTCTATATACCAGAAAAAAATGGATATCTCATTCGCAAGTTGAATTGTGTTATAGAGCAGTGTCTGTGGAACACAGAAAAGGCCTAATTATATTTGATAGGATGTTATTGTAGTCTCCTTTCTCCATTTTTTTGTGGACCAAACATTGGCATTGTGGGGAGACCTGGGTTTCCTAAAAGCTGAGAGAAAGTTGTAAGTAGAGCCCCCTTGGTGGGAGAGCAAAGGAATGGGGTGAATCCATTCCCTATATGAGTCTGAGCCAGGTGGCTACAATGATGCTTATCTGGGTGCCCAAAGACCATCAAAAAAAGCAACAGGACAGACCAGTATGAATTCCCAGGGTTCGAGGACTGCGGCAACCAGACCCATAAGGAAAGGAAATGAGGAAAACCCACATGAATCCCCATTCTCACTGACATGCTCCTCAAACCCCTCAAGAATGCACACTCTGCTCCTCTCCTCTCTTACTAAACTTGTTGCAAGAAAATAGTGTATCTGAGGCTCTCTGGGAGTTTTAAGTCAGAATTTATTAGGTTGATGCAAAAGTAATTGTGGCTCTTGCCATTTTAAAATGACAAACCTAATAAAAGGGAGGAAGGATCCAGGAATTATTAACATGAACTAATAAAATGATAATAGCAGAATTTGACTTAATATTTACCTATGAGTAACTGATTATAAATAGAGTGACTGAAATGGAGTTCCTGGAATGGCCTGTCTACATATTAGAAGAAATTTAGTTTTTCTGCTGCCAAGTGGGGATGAGGGATTGCCCAATAGGAGCATGATTATATATGTATGTGTGTGATTGTGTGTGTGTGTGTGTGTGTGTGTTCAGCTTTAGGTTTCTACATACCTGAGGTGTACTTGATGTGTGTCTGGTCATTTATATCTGCTGCATCCAATGTGGTCCTTACGAATTCCTTCTATGCAGAAAGGAAAATGAAGACATAAAAAAATTTTCCCTTTGTCAAAATGGCTAGTAAGTGACAGAACTATGATTCAAACCAAGTCTGTCTAACTCAAAAGTGTTTCAACTATTCTAAGGTACCTTTTTGGGAGTTTATTGACATCTTAAGCTGTCCAAGTATCTTAGTCATTTGTGCTGCTATAACAAAATATCACAGACTAGGTAATTTATAAATTAATAGAATTGGTTTTCACAGTTTTGAAGGCTGAAAAGTCCAAGATCAAGGCCCCAGCAAATTTGGTGTCTGGTGACGGCTGCGCTCTCTGCTTCCAAGATGGCGCCTTGTTGCTGCATCCTCCAGAACGGACGAATGCTGTGTCCTCATATGGCAAAAGGTGGAAAGGCAAAGGGGACAAACTCTCTCTGTCAAGTCCTTTAATAAGGGCACCTAAATCCCATTCAATCACTTCATAAAGGCCACACCTCTTCATACTATTGCATTGGGTATTAAGTTTCAACATGCAATTTGAAGAGAACAAAAACATTCAAACCATAGCACCAGGTAAAAATAAATACAAAGGATAAGAAAGGGTCAGAGGACCTCTGGGCCACCTCTAAATCTTACAGAGACCTCTCAGGACATCCCAGGACCAGGACTTTGTGTGAGACATGTAAAAATGGACCATGCACAGTTAGCCTGCTTGTGGCTGCTACAGGTTCCAGCTCTGGGCTATGAGTCTTGTGAGGCAGCTGCCTAGAGAAGCATTCAACAGAAGATCACTAGGAAGGAAGAATGAATCAAAACCCAAAGCACAATTTCTATCTTTGGCCAAGTTTAGTAAAGGAAGAGGGTGGGGTGGAAATATATGGAAATAATTTTGGTTTTGTAAAGACCATTTTTAATGTACTTAATTTCATATAAAGAAATGAACTAATAACTATGTATCATCCATTCTCTGGTCATTTTTGTTATAACCTTTAAAAATATACAAAATCAAAAAATCATAAAAGACTGATTTAACATTGCCATATCATTTTCTTCTTTATTTCAGAAATGTTTGATCTAGTTGTTTGGCTATTTTTGCTCTCCTCATGACAGTATTTATTTCATCAAGCAGTTGTTCATCACTTTCCATTCTCTGAAAGGCAGTAGTGTATTCTGGGCTCTTGTGCTCTGACCTTTCAAATAGTTTATAATTAAGCTAGTTAATGCTGTTCCCTATTTTCCAGCCTCAAAGTTAGCAAGCAACTGCTAGACTAGTCTCTGACCTATAAGAAAGAATGTGAAAAAGCTTATAATTATTACAGAATTGTCCTCTTTTGCAAAGCAACTAGACGCAGAACTTCTTGTTCTAGAGAAAGTAAATACTAGAATAAAAAATTCTCTGTAAAATTCTGTACGATTTATGATTAAAGTTATACTTTAACTCAATCAGAAAACATTTTGTCATTTATCATTTTCAATATATGCCCACTATGTGCCAGATACTCTGCTCAAGACAGAGATTTGGAATGAATAAGGACCTCAAAGTTTAGGGGTAGAGAAAGACATATAAACAAATAAATTTAAATTCATTTTGATAATCGTAACAACAGAACCATGCACATAATACCGGAGGAGGGGCTGCTTAATTCTGAAGAATGTCAACAATATCCCCACAAGGTCACATTTTGTAATTATAGGATTGCATGGCACTTTGACTATCATGACAGCACTGGTCACAGGGGCATCCCTCCATTTACCCATAGATTATCCGATTAATGCCTATCTCCTCCATTAATAAATAAGTTTCATTTGGGCATGAAGCATGTTTGTTGTTGCTCGCTATTAAATGCTCAACACCCAGGATAATGTGTACAAAAGTCTTTCAATTAATGTATCTTAAACATTGTCGACTATATGTAGGAAACATATCCTTAAAGGAATACATCCGGATACCTGACTTAGCTGTTGGAAGAGTTAGGAGTTTCTCATGAGAACAAGGCAAAAAGAGGAGGACATTGCAGGCAAGGGGTAGAGGCAGTATGTGCAAAGAGGTGGAGGCATGTGTGCTTGGTGCTGGGTGTAAGATGGGGTTTGAAGGTGAGTGTGATAGGGAGTGAAAGAAGGAGTGTGCAGAATATGAGAAATGTCATACTAAGGAATTACAGCTTTTATCTCACAGGTGTGTGATGGGGAGTCAGTAAAGCATTATATGCAAGTGACAAGCATAACTAGACTTTCCTTGAAATGTTAGAAGGACTAGTTTTTTGCAGTGCTCTGGTCATTAGGTTTTTTTTGTTTGCAAGTAACAGAAGCTCACTCAAGTTATACAAATAAGGGAGGTTTATTATAAGAATAAGCATGACAGTCGGGAGGGGTAATATTAACAACCAAAGAGAAAATACGGAGAAAAATTGGATGTCTTCTTTGACTTGGCAAGAGAAGTTACATTGATGGGAGCAGACCCCTGATTATAAGTAGAAGTCTTAATTGATGGGAAAGAAATGGAGATACTGCAAATAGACTACTTTTTCAAGAAGCTTGAAAAAAGAGAAGGAGGCTTCTGGGCCAACAGGATGCTGAGAATGTATGCTTCAAGAAACCTTCTTCCTAACACAGCAATGAATGATAAAATGTTAAACACACACACACATGCACACACACACACACCACACACCACAGCTGGACTCAAATATAAGACAAATATCTACATGGGTGAGAAACAGAACAGAAACAGAGTGGTGAATCAAAGCTGAAGTCACAATTTTCTAAGTTACGTAGTTGTGGCAAAGCACTAAGCAATGGTAGCTCAAAGGTCAATAATAGTAGTCCTCTCATAATTGGGGAGACTTGAGCTTCACTTGCTGCTGAAATCTGGTGAGCTGCCTCCCCTTGCAAAAGGAAGTAGGAAGAATGTAATGTCTATTAAACGTTATTAAATGTAGCTGAATAGAGCTAAGGGCACATAGAAATTGTGGGTCCAAGGAGTCACCGAGGAAAACAACCACAATTTCATTCTCTAAAACTGAATCAAGCTGCGTTCAAGCTGCAGCCTAGATTTCTCATATTCCTCACTGCTCCATAGGGCTGCTAACTCCAAACTGTGATGATAAAACCTAGTCCTGTATTGGAGACTAAAAGTGTACAGAGGCAACCACAAAATGCCTAGACCAGGAAGAGTGAGCAGCATGGGAACCGGGCAGAGGAGGGTGTGTGTGTGTGTCTGTGTGTGTGTGCGTGTGTGTGTGTGTGTGTAGAGTGAGAGAGAAAGAGAGAGAGAATATTCAAAGTAAACCAGCATACAAAAATTTTAAAACATATGTAGAAAATACAGTCAACAAAATCAACAATCAAGCTAATGAAGTTTTCTATATGATATGTATTTCGAAGAAGAGTTTGGCAAAGACTTAAAAATGTTGAGGTTGTCAAAGAGATAACAGAAAATATAGCTATTTAAATAGAATACAAAATTATTGAATAAAAGTAAACATGAACACAGCAAGAACAGAAATGACAGATGATAGATAGATAGATAAATAGATATGCTAATTAGAAATTTTGGAAAGAAAAAAAACTGTCAATGAATTTGAAAATGCAATAGATGAGAAATTTTCTGACAAAATAAAGCCCAAGAATAAATTAATGAGCTGGAACATAGAACTGAAGAATTCTAGCATGAAAAGACAAAGAGGTAAATAGGAAAATATTGTTAAGAAGCCAGATTGAGAGTCTCCAACATTTACAAAATAGGAGTTCTTGAAGGAAAAAAAGTAATAGTGAAGATGTAACCTTTAAGGAAATGATTATTGAGAAGTTTTTATAATTACAGAAGGACTAAATTTTCAGCTTCAGAGGGAGGCAAAGAAACAAGGCTACTAAATAAAAAATAAATCTCTGCAAGAATACATTATAAAAATCATGAAGATATGATCTCAAAAGTTAGCAGAGGAAAAAGAATGATTACTTATGGATAATGACAGTAAATTTAACAGGATATTATTTATTAGCAAAATGGAGGCCAGAAGAAAATAGGTAAAAGTAGGCAAGGGAAAATCAATGCCGAACTATAATTTTATACCCAGTCTAAAAATCATTCAAAACTAAAATATCTTTAGATATTTTCACATATACAAAGTCTACATACACACGCACACACATACATAATCCACTCAGTCACACTCATATACACTCACACATACAGATACACTTATGCTCACATTCACACACACACACACACACACACACACACAGTTCTTATTTAAGATGTGCTTTAGTTGGTGGACAAGTGAATCTGGAAGAAGAAATATAAAACAATGATAAAATATGTTAATTGGCTATTGATTATGAAAAATAATTTCTAAAGTTTAAAATAATGTTTAAATTTCGGCAGGGCCCGGTGGCTCATGGCTATAATACCAGCACTCTGGGAGGCCCAGTGGGTGGATCACCTGAGGTCAGGAGTTTGAGACCAGCCTGACCAATGTGGAGAAAGCCCGTCTCTACTAAAAATACAAAATTAGATGGGCATGGTCGTGAATGCCTGTAATCCCAGCTTCTCAGGAGGCTGAGGCAGGAGAATAGCTTGAACCCAGGAGTCGGAGGTTGCAGTGAGCCAAAATCGCACCATTGCACTCCAGCCTGGGCAACAAGAGCTAGACTCTGTCTCAAAAAATAAAAATAAAAATAAATAATGTTTAAACTTCAATAAAAACATAAAATTGAAATTTCAAACAACAGTAATGAAGTGACGGGGTGGAAGGTTATTCACTGGGTAAGTAAACCCTGACAGCTCTTATCATAGTTGAGAGAAGAGAGAATTACTGCACTGGACAGCGATAAATTTTTTAGATGGTTTTATATTTTATTATGCATATCCAAGTGTAGATAGTAAAAGAAAAAAAAATCAATCATGAAGCAGAAGAGATTTTGCTGAGATAAACCATTATCCCTGATCAGCAAGTTTTCTCCAGGTGGATACAAGTTTTCTCAAGGACAAAGTAGAGGTTGGTTGATCTTAGAGAAATAGGGGGCTATTCGGGCAGGGTGACAATTAGATGTTTCTTTTAAAAGATAGCAAGCTTCAAGGAAGTGAATTTCTGTCTTCACCAGTGAAGATACCCTTTGAAGTTGGCCTTAGAGCACTGTGATTGACACTGGATGTTTTTGCAATAGTTGCTACCATAGGGTGCTGGAGTGGAATTTTCATAGGGTTTCTTTAGGAAAAGGGAATTTCCCAACTCAGGGATAGGGCTTTCAAGCTCTCCCTGCCCAGAGTTCACAGCTTGAGGTGAGCTCTTGGGTTTTCCCTCAAAGCCATGCATCAGGGCCTGGGTCTGTCCTTGGAACACCAGGTCAGACTGAATCAATAACTCCCGTCACACTAAGACACAACTCTGTTGTTTCCTCCCATTCTCTTGGAAATCCATTTTTTCAGTGGAGAGAATCAGGCCAAAATGGGTCTTTCTATAGAGCTCCCACCCCCAGACTCTCACAGTAACTGTCATTTATTTATCTTACTGGAGCCTACCCTCCATGGTGCCGGGGTAACATTCTGTCCCTGTCTATGCTGTGATTGGGGGTCATATAGAATGCTACAGAGGAGAGAAAAAGCTGAAGCAGTATTTTGAGCCCTCCCTGATGACACTGCTGACCCCAGCTGGTTCCAGGCACTGCTGCAGGGGGACATAGAACACTTTGAGGAAAGCATTTTAAAGTACATGGCTCTGTGAGGCACAGGGTCCCTGCTTGCTCAGGTCTAAGGCCAGTACTGTGCAATGAGGAAAATGCTACGTAAATGTTCAGGAATGAATTTGACCCCATTTCTCAATTCTGGCTGGGTTGAATGGCCATAGGGCTTAGGACTTAGGTT";

        let dir = tempfile::tempdir().unwrap();
        let chr1_seq = SV1_CHR1_1201.to_vec();
        let chr5_seq = SV1_CHR5_1201.to_vec();
        let bp1 = 601usize; // 1-based (`chr1:23,272,628 == 'G'`)
        let bp2 = 601usize; // 1-based (`chr5:52,747,359 == 'G'`)

        let contigs_raw: &[(&'static str, &[u8])] = &[("chr1", &chr1_seq), ("chr5", &chr5_seq)];
        let fa_path = dir.path().join("hifi_sv1.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table = contig_table_from_slice(&[
            ("chr1".to_string(), chr1_seq.len() as u32),
            ("chr5".to_string(), chr5_seq.len() as u32),
        ]);

        // Build the verbatim `19,000 bp` (`> 8,192 bp`) chimeric `++` (`G]chr5:601]`) `SV_1` HiFi read:
        let filler_up: &[u8] = SV1_CHR1_UP_8399;
        let mut rc_chr5_up = SV1_CHR5_UP_9399.to_vec();
        reverse_complement(&mut rc_chr5_up);
        let mut hifi_split_fwd = Vec::with_capacity(19_000);
        hifi_split_fwd.extend_from_slice(filler_up); // 8,399S leading soft-clip (`chr1:23,263,629-23,272,027`)
        hifi_split_fwd.extend_from_slice(&chr1_seq[..bp1]); // 601M on chr1:1..=601 (`q_bp = 9,000`)
        let mut rc_chr5_left = chr5_seq[..bp2].to_vec();
        reverse_complement(&mut rc_chr5_left);
        hifi_split_fwd.extend_from_slice(&rc_chr5_left); // 601 bp partner arm on chr5 `-`
        hifi_split_fwd.extend_from_slice(&rc_chr5_up); // 9,399 bp trailing chr5 `-` arm (`total = 19,000 bp`)
        assert_eq!(hifi_split_fwd.len(), 19_000);

        let hifi_split_fwd: &'static [u8] = Box::leak(hifi_split_fwd.into_boxed_slice());
        // On `chr5` supplementary (`flags = 2064`, `-` strand), SEQ in BAM is `rc(hifi_split_fwd)`:
        // `[0..9399)` = `9399S`, `[9399..10000)` = `601M` (`chr5:1..=601`), `[10000..19000)` = `9000S` (`trail_soft = 9000`!).
        let mut hifi_split_rev_chr5_vec = hifi_split_fwd.to_vec();
        reverse_complement(&mut hifi_split_rev_chr5_vec);
        let hifi_split_rev_chr5: &'static [u8] =
            Box::leak(hifi_split_rev_chr5_vec.into_boxed_slice());
        let hifi_qual: &'static [u8] = Box::leak(vec![b'~'; 19_000].into_boxed_slice());

        // Direct unit check on `slice_retained_junction_read_window`:
        let sliced = slice_retained_junction_read_window(
            hifi_split_fwd.to_vec(),
            hifi_qual.to_vec(),
            &parse_cigar_vec("8399S601M10000S"),
            Pos1(1),
            Pos1(bp1 as u32),
            true,
            10_000,
            true,
        );
        assert_eq!(sliced.0.len(), BND_RETAINED_READ_MAX_LEN_BP);
        assert!(
            sliced.2 >= 256,
            "clip_on_expected_side={} must stay >= 256",
            sliced.2
        );

        // Also build `19,000 bp` unclipped Tier-2 WT reads spanning `chr1:1..=1201` (`8399S1201M9400S`):
        let mut hifi_wt_chr1_vec = Vec::with_capacity(19_000);
        hifi_wt_chr1_vec.extend_from_slice(filler_up);
        hifi_wt_chr1_vec.extend_from_slice(&chr1_seq); // 1,201M across bp1=601
        hifi_wt_chr1_vec.extend_from_slice(SV1_CHR1_DN_9399);
        let wt_qual: &'static [u8] =
            Box::leak(vec![b'~'; hifi_wt_chr1_vec.len()].into_boxed_slice());
        let wt_cigar = format!("8399S1201M{}S", hifi_wt_chr1_vec.len() - 8399 - 1201);
        let hifi_wt_chr1: &'static [u8] = Box::leak(hifi_wt_chr1_vec.into_boxed_slice());

        let mut tumor_reads = Vec::new();
        for idx in 0..4u32 {
            let qn: &'static str =
                Box::leak(format!("m84101_240226_232018_s3/{}/ccs", 90000 + idx).into_boxed_str());
            tumor_reads.push(TestReadSpec {
                qname: qn,
                flags: if idx % 2 == 0 { 0 } else { 2048 },
                rname: Some("chr1"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: "8399S601M10000S",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: hifi_split_fwd,
                qual: hifi_qual,
                sa: Some("chr5,1,-,9399S601M9000S,60,0;".to_string()),
                mc: None,
                mq: None,
            });
            tumor_reads.push(TestReadSpec {
                qname: qn,
                flags: if idx % 2 == 0 { 2064 } else { 16 },
                rname: Some("chr5"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: "9399S601M9000S",
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: hifi_split_rev_chr5,
                qual: hifi_qual,
                sa: Some("chr1,1,+,8399S601M10000S,60,0;".to_string()),
                mc: None,
                mq: None,
            });
        }
        // Add 6 `19 kb` Tumor WT + 20 `19 kb` Normal WT spanning reads on both `chr1` and `chr5` (so `4/10` vs `0/20` has Fisher `p = 0.0077 <= 0.05` -> `StrongSomatic`):
        let mut hifi_wt_chr5_vec = Vec::with_capacity(hifi_wt_chr1.len());
        hifi_wt_chr5_vec.extend_from_slice(&SV1_CHR5_UP_9399[1_000..]);
        hifi_wt_chr5_vec.extend_from_slice(&chr5_seq);
        hifi_wt_chr5_vec.extend_from_slice(SV1_CHR5_DN_9399);
        let leaked_c5: &'static [u8] = Box::leak(hifi_wt_chr5_vec.into_boxed_slice());
        let wt_cigar_leaked: &'static str = Box::leak(wt_cigar.into_boxed_str());
        let mut normal_reads = Vec::new();
        for idx in 0..6u32 {
            for (rname, seq_ref) in [("chr1", hifi_wt_chr1), ("chr5", leaked_c5)] {
                let qn_t: &'static str =
                    Box::leak(format!("m84101_wt_t_{rname}_{idx}/ccs").into_boxed_str());
                tumor_reads.push(TestReadSpec {
                    qname: qn_t,
                    flags: if idx % 2 == 0 { 0 } else { 16 },
                    rname: Some(rname),
                    pos1: Some(1),
                    mapq: Some(60),
                    cigar: wt_cigar_leaked,
                    rnext: None,
                    pnext1: None,
                    tlen: 0,
                    seq: seq_ref,
                    qual: wt_qual,
                    sa: None,
                    mc: None,
                    mq: None,
                });
            }
        }
        for idx in 0..20u32 {
            for (rname, seq_ref) in [("chr1", hifi_wt_chr1), ("chr5", leaked_c5)] {
                let qn_n: &'static str =
                    Box::leak(format!("m84101_wt_n_{rname}_{idx}/ccs").into_boxed_str());
                normal_reads.push(TestReadSpec {
                    qname: qn_n,
                    flags: if idx % 2 == 0 { 0 } else { 16 },
                    rname: Some(rname),
                    pos1: Some(1),
                    mapq: Some(60),
                    cigar: wt_cigar_leaked,
                    rnext: None,
                    pnext1: None,
                    tlen: 0,
                    seq: seq_ref,
                    qual: wt_qual,
                    sa: None,
                    mc: None,
                    mq: None,
                });
            }
        }
        // 3-hop `chr1:1..=250 -> chr5:200..=520 (321 bp <= 2 kb) -> chr1:242..=1201 (9 bp <= 50 bp TSD)` MEI shadow reads:
        let mei_cigar: &'static str =
            Box::leak(format!("250M{}S", hifi_wt_chr1.len() - 250).into_boxed_str());
        for idx in 0..4u32 {
            let qn_mei: &'static str =
                Box::leak(format!("m84101_mei_3hop_{idx}/ccs").into_boxed_str());
            tumor_reads.push(TestReadSpec {
                qname: qn_mei,
                flags: 0,
                rname: Some("chr1"),
                pos1: Some(1),
                mapq: Some(60),
                cigar: mei_cigar,
                rnext: None,
                pnext1: None,
                tlen: 0,
                seq: hifi_wt_chr1,
                qual: wt_qual,
                sa: Some(
                    "chr5,200,+,250S321M18428S,60,1;chr1,242,+,571S960M17468S,60,2;".to_string(),
                ),
                mc: None,
                mq: None,
            });
        }

        let t_bam = dir.path().join("hifi_t.bam");
        let n_bam = dir.path().join("hifi_n.bam");
        write_indexed_bam(&t_bam, contigs_raw, tumor_reads.clone());
        write_indexed_bam(&n_bam, contigs_raw, normal_reads);

        let mut graph = GlobalSvGraph::new();
        let mut sk1 = TileSvSketch::new(0, Pos1(1), Pos1(chr1_seq.len() as u32));
        let mut sk5 = TileSvSketch::new(1, Pos1(1), Pos1(chr5_seq.len() as u32));
        let tid_lookup = |name: &str| match name {
            "chr1" => Some(0u32),
            "chr5" => Some(1u32),
            _ => None,
        };
        for r in &tumor_reads {
            if r.rname == Some("chr1") {
                sk1.observe_record(&r.to_sam_record(), true, false, false, tid_lookup);
            } else {
                sk5.observe_record(&r.to_sam_record(), true, false, false, tid_lookup);
            }
        }
        graph.merge_tile_sketch(sk1);
        graph.merge_tile_sketch(sk5);
        let cands = graph.finalize_clusters(&BTreeMap::new());
        assert_eq!(
            cands.len(),
            1,
            "only SV_1 must cluster; 3-hop MEI shadow must be suppressed"
        );

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut ref_cache = Reference::new();
        let out = run_pass2_somatic(
            &graph,
            t_bam.to_str().unwrap(),
            n_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            out.bnd_pairs.len(),
            1,
            "19 kbp HiFi SV_1 BND must be rescued"
        );
        let b1 = &out.bnd_pairs[0].bp1;
        assert!(!b1.imprecise, "19 kbp HiFi SV_1 BND must verify as PRECISE");
        assert_eq!(b1.filter, "PASS");
        assert_eq!(b1.status, "StrongSomatic");
        assert_eq!(b1.pos, Pos1(bp1 as u32));
        assert_eq!(b1.mate_pos, Pos1(bp2 as u32));
        assert_eq!(b1.sr, 4);
        assert!(
            b1.dp >= 10,
            "19 kbp Tier-2 WT reads must be retained in depth accounting"
        );
    }

    /// Real-data provenance (`C03-D1_HG008_T_195x.cram` `SV_79` & `C11-D1_HG008_Onso_T_136x.cram` `SV_82`,
    /// verbatim `GRCh38_GIABv3.fasta` `HG008_SV54_CHR6_201` / `HG008_SV54_CHR11_201`):
    /// 1. Verifies the 2-arm Gotoh junction guard (`read_crosses_both_bnd_arms`) requires `>= 12 bp`
    ///    non-low-complexity alignment on BOTH `arm1` and `arm2` beyond `ins_side1`, preventing
    ///    germline Alu poly-A + `AAAAAGTAGGTG` Normal reads (`SV_79`) and 1-arm adapter clips from
    ///    setting `has_sr = true`.
    /// 2. Verifies the Tumor-in-Normal (`TiN`) `LikelySomatic` override (`SV_82`: `T=34/114, N=1/38`,
    ///    `normal_sr=1, normal_sp=0, normal_af<=0.03, tumor_af>=5*normal_af, vd>=10, fisher_p<=0.001`)
    ///    and its boundary rejections (`normal_sr=2`, `normal_sp=1`, `normal_af>0.03`, `vd<10`).
    #[test]
    fn fix2_two_arm_sw_guard_sv79_polya_and_sv82_tin_override() {
        // 1. `SV_79`-style `PlusMinus` (`N + AAAAAGTAGGTG [ mate [`) 2-arm SW guard:
        let ins_sv79 = b"AAAAAGTAGGTG";
        let haps = build_oriented_bnd_haplotypes(
            BndOrientation::PlusMinus,
            HG008_SV54_CHR6_201,
            Pos1(1),
            Pos1(101),
            HG008_SV54_CHR11_201,
            Pos1(1),
            Pos1(101),
            ins_sv79,
        )
        .expect("must build SV_79-like haplotypes");
        let score_cfg = SvScoreConfig {
            min_score_margin: PASS2_MIN_SCORE_MARGIN,
            min_alt_reads: 1,
            min_mean_mapq: 10.0,
            ..DEFAULT_SV_SCORE_CONFIG
        };
        let mut cross_scratch = BndCrossScratch::default();

        // True 2-arm somatic junction read (`60 bp` arm1 + `12 bp` ins + `60 bp` arm2):
        let mut true_2arm = Vec::new();
        true_2arm.extend_from_slice(&HG008_SV54_CHR6_201[41..101]);
        true_2arm.extend_from_slice(ins_sv79);
        true_2arm.extend_from_slice(&HG008_SV54_CHR11_201[100..160]);
        let q_true = vec![b'F'; true_2arm.len()];
        let sr_true = ScoreRead::tumor(&true_2arm, QualSlice::Phred33(&q_true), false, 60);
        let sc_true =
            score_single_read(&haps.ref1_hap, &haps.alt_hap_side1, &sr_true, &score_cfg).unwrap();
        assert!(
            read_crosses_both_bnd_arms(
                &haps.alt_hap_side1,
                haps.side1_left_arm_len,
                ins_sv79.len(),
                &sr_true,
                sc_true.alt_score,
                &score_cfg,
                &mut cross_scratch,
                None,
                None,
            ),
            "genuine 2-arm junction read must pass read_crosses_both_bnd_arms"
        );

        // Germline 1-arm + `ins_side1` + poly-A expansion read (`SV_79` Normal read: `90 bp` arm1 + `AAAAAGTAGGTG` + `A{35}`):
        let mut norm_1arm_polya = Vec::new();
        norm_1arm_polya.extend_from_slice(&HG008_SV54_CHR6_201[11..101]);
        norm_1arm_polya.extend_from_slice(ins_sv79);
        norm_1arm_polya.extend_from_slice(b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA");
        let q_polya = vec![b'F'; norm_1arm_polya.len()];
        let sr_polya = ScoreRead::normal(&norm_1arm_polya, QualSlice::Phred33(&q_polya), false, 60);
        let sc_polya =
            score_single_read(&haps.ref1_hap, &haps.alt_hap_side1, &sr_polya, &score_cfg).unwrap();
        assert!(
            !read_crosses_both_bnd_arms(
                &haps.alt_hap_side1,
                haps.side1_left_arm_len,
                ins_sv79.len(),
                &sr_polya,
                sc_polya.alt_score,
                &score_cfg,
                &mut cross_scratch,
                None,
                None,
            ),
            "SV_79 1-arm + ins_side1 + poly-A germline Normal read must NOT count as 2-arm SR"
        );

        // 1-arm + Illumina TruSeq adapter tail (`90 bp` arm1 + `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`):
        let mut one_arm_adapter = Vec::new();
        one_arm_adapter.extend_from_slice(&HG008_SV54_CHR6_201[11..101]);
        one_arm_adapter.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC");
        let q_adp = vec![b'F'; one_arm_adapter.len()];
        let sr_adp = ScoreRead::tumor(&one_arm_adapter, QualSlice::Phred33(&q_adp), false, 60);
        let sc_adp =
            score_single_read(&haps.ref1_hap, &haps.alt_hap_side1, &sr_adp, &score_cfg).unwrap();
        assert!(
            !read_crosses_both_bnd_arms(
                &haps.alt_hap_side1,
                haps.side1_left_arm_len,
                ins_sv79.len(),
                &sr_adp,
                sc_adp.alt_score,
                &score_cfg,
                &mut cross_scratch,
                None,
                None,
            ),
            "1-arm + adapter soft-clip read must fail read_crosses_both_bnd_arms"
        );

        // 2. End-to-end `evaluate_and_build_bnd_event` on `SV_79` (Normal has 5 1-arm poly-A reads -> `normal_sr = 0`, `StrongSomatic`)
        //    and `SV_82` (Normal has 1 genuine 2-arm TiN molecule `1/38` vs Tumor `34/114` -> `LikelySomatic` override!):
        let mk_wt = |n_wt: u32, pos: u32| -> Vec<CompactPileupObs> {
            (0..n_wt)
                .map(|i| CompactPileupObs {
                    qname_hash: 100_000 + u64::from(i),
                    aln_start: pos.saturating_sub(40).max(1),
                    aln_end: pos + 40,
                    lead_total: 0,
                    trail_total: 0,
                    is_rev: i % 2 == 1,
                    platform: None,
                    mapq: 60,
                    mean_qual: 36.0,
                })
                .collect()
        };
        let mk_sr_obs = |is_rev: bool| SideFragObs {
            has_sr: true,
            has_dp: false,
            is_rev,
            read_dir_mask: 0b01,
            mapq: 60,
            mate_is_rev: Some(false),
            mate_mapq: Some(60),
            mean_qual: 36.0,
            platform: None,
        };

        let mut t_frags_34 = BTreeMap::new();
        let mut t_ret1 = Vec::new();
        for qh in 1..=34u64 {
            t_frags_34.insert(qh, mk_sr_obs(qh % 2 == 1));
            t_ret1.push(RetainedJunctionRead {
                qname_hash: qh,
                is_tumor: true,
                is_rev: qh % 2 == 1,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(42),
                aln_end: Pos1(101),
                clip_on_expected_side: 72,
                sa_matched: true,
                seq: true_2arm.clone().into_boxed_slice(),
                qual_ascii: vec![b'F'; true_2arm.len()].into_boxed_slice(),
            });
        }
        // `SV_79`: 5 1-arm poly-A Normal reads in `normal_frags` + `retained_reads` -> vetoed to `has_sr = false`!
        let mut n_frags_polya = BTreeMap::new();
        let mut ret_sv79 = t_ret1.clone();
        for qh in 501..=505u64 {
            n_frags_polya.insert(qh, mk_sr_obs(false));
            ret_sv79.push(RetainedJunctionRead {
                qname_hash: qh,
                is_tumor: false,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(12),
                aln_end: Pos1(101),
                clip_on_expected_side: 47,
                sa_matched: false,
                seq: norm_1arm_polya.clone().into_boxed_slice(),
                qual_ascii: vec![b'F'; norm_1arm_polya.len()].into_boxed_slice(),
            });
        }
        let mut tail_sv79 = ins_sv79.to_vec();
        tail_sv79.extend_from_slice(&HG008_SV54_CHR11_201[100..150]);
        let cand_sv79 = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(101),
            tid2: 1,
            bp2_est: Pos1(101),
            orient: BndOrientation::PlusMinus,
            tumor_sr: 34,
            tumor_dp: 0,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let cfg = Config {
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let side1_sv79 = SideWindowEvidence {
            refined_pos: Pos1(101),
            ref_seq: HG008_SV54_CHR6_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: tail_sv79.clone(),
            tumor_frags: t_frags_34.clone(),
            normal_frags: n_frags_polya,
            tumor_pileup_obs: mk_wt(80, 101),
            normal_pileup_obs: mk_wt(37, 101),
            retained_reads: ret_sv79,
        };
        let side2_clean = SideWindowEvidence {
            refined_pos: Pos1(101),
            ref_seq: HG008_SV54_CHR11_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: Vec::new(),
            tumor_frags: t_frags_34.clone(),
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: mk_wt(51, 101),
            normal_pileup_obs: mk_wt(56, 101),
            retained_reads: Vec::new(),
        };
        let ev_sv79 = evaluate_and_build_bnd_event(
            &cand_sv79,
            "chr10",
            "chr10_b",
            &side1_sv79,
            &side2_clean,
            &BTreeMap::new(),
            true,
            true,
            &cfg,
        )
        .expect("SV_79 must emit BND");
        assert_eq!(
            ev_sv79.bp1.normal_sr, 0,
            "1-arm poly-A Normal reads must be cleared to 0"
        );
        assert_eq!(ev_sv79.status, "StrongSomatic");
        assert_eq!(ev_sv79.filter, "PASS");

        // `SV_82`: 1 genuine 2-arm TiN molecule in Normal (`T = 34/114 & 34/85, N = 1/38 & 1/57`):
        let mut n_frags_tin1 = BTreeMap::new();
        n_frags_tin1.insert(901, mk_sr_obs(false));
        let mut ret_tin1 = t_ret1.clone();
        ret_tin1.push(RetainedJunctionRead {
            qname_hash: 901,
            is_tumor: false,
            is_rev: false,
            is_supplementary: false,
            mapq: 60,
            aln_start: Pos1(42),
            aln_end: Pos1(101),
            clip_on_expected_side: 72,
            sa_matched: true,
            seq: true_2arm.clone().into_boxed_slice(),
            qual_ascii: vec![b'F'; true_2arm.len()].into_boxed_slice(),
        });
        let side1_tin1 = SideWindowEvidence {
            normal_frags: n_frags_tin1,
            retained_reads: ret_tin1,
            ..side1_sv79.clone()
        };
        let ev_sv82 = evaluate_and_build_bnd_event(
            &cand_sv79,
            "chr10",
            "chr10_b",
            &side1_tin1,
            &side2_clean,
            &BTreeMap::new(),
            true,
            true,
            &cfg,
        )
        .expect("SV_82 must emit BND");
        assert_eq!(ev_sv82.bp1.normal_sr, 1);
        assert_eq!(
            ev_sv82.status, "LikelySomatic",
            "SV_82 TiN 1/38 vs 34/114 must override to LikelySomatic"
        );
        assert_eq!(ev_sv82.filter, "PASS");

        // Rejections: (a) `normal_sr == 2` -> `Germline`; (b) `normal_af = 1/20 = 0.05 > 0.03` -> `Germline`:
        let mut side1_tin2 = side1_tin1.clone();
        side1_tin2.normal_frags.insert(902, mk_sr_obs(true));
        side1_tin2.retained_reads.push(RetainedJunctionRead {
            qname_hash: 902,
            is_tumor: false,
            is_rev: true,
            is_supplementary: false,
            mapq: 60,
            aln_start: Pos1(42),
            aln_end: Pos1(101),
            clip_on_expected_side: 72,
            sa_matched: true,
            seq: true_2arm.into_boxed_slice(),
            qual_ascii: vec![b'F'; 132].into_boxed_slice(),
        });
        let ev_tin2 = evaluate_and_build_bnd_event(
            &cand_sv79,
            "chr10",
            "chr10_b",
            &side1_tin2,
            &side2_clean,
            &BTreeMap::new(),
            true,
            true,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            ev_tin2.status, "Germline",
            "normal_sr == 2 must stay Germline"
        );

        let mut side1_high_naf = side1_tin1;
        side1_high_naf.normal_pileup_obs = mk_wt(19, 101); // normal_dp1 = 20 -> normal_af = 0.05 > 0.03
        let mut side2_high_naf = side2_clean;
        side2_high_naf.normal_pileup_obs = mk_wt(19, 101); // normal_dp2 = 20 -> normal_af = 0.05 > 0.03
        let ev_high_naf = evaluate_and_build_bnd_event(
            &cand_sv79,
            "chr10",
            "chr10_b",
            &side1_high_naf,
            &side2_high_naf,
            &BTreeMap::new(),
            true,
            true,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            ev_high_naf.status, "Germline",
            "normal_af > 0.03 must stay Germline"
        );
    }

    /// Fix 3 + Board `#203` (`C06-D4` `PRJNA754686` & Wroclaw MPN panels):
    /// 1. Layer 1: `is_short_insert_adapter_readthrough_bnd` detects proper FR short-insert
    ///    adapter read-throughs (`0 < |tlen| < L`, `|pos - pnext| <= 4`, `|r_aln - |tlen|| <= 4`,
    ///    no `SA:Z:`, no `>= 15 bp` indel, 3'-only clip `>= 6`) while preserving `SA:Z:` splits,
    ///    discordant pairs, 5' clips, and internal indels.
    /// 2. Layer 2: All 6 multi-platform sequencing adapter families (Illumina/AVITI/Ultima,
    ///    MGI/DNBSEQ, PacBio Onso SBB, PacBio HiFi SMRTbell, ONT LSK/Rapid, Ion Torrent) are
    ///    rejected in BOTH forward and reverse-complement on `consensus_tail` / `ins_side1`,
    ///    while `>= 25 bp` genomic prefix before a distal 3' adapter tip is cleanly trimmed.
    /// 3. Layer 3: User-supplied `config.adaptor` (`>= 12 bp` substring & `< 12 bp` prefix, fwd + rc).
    /// 4. Low-complexity tail / `chr2:32916277` poly-G arm rejection, single-sample BND `Bias`
    ///    (`vd >= 10 && min_strand == 0 && sbf < 0.01 && span_pair == 0`), and `hi_or_ss_exc`
    ///    waiver block (`dp < min_depth && vd < 5 && span_pair == 0`) + `CSF3R` concatemer depth cliff.
    ///
    /// Real-data provenance (`C06-D4` `PRJNA754686 SRR15461538` *JAK2* `chr9:5,073,700-5,073,800`
    /// short-insert TruSeq read-through and Wroclaw `chr2:32,916,177-32,916,377` poly-G locus on
    /// `GRCh38_GIABv3.fasta`).
    #[test]
    fn fix3_and_msg203_three_layer_multiplatform_adapter_low_complexity_bias_and_waiver() {
        const SRR15461538_JAK2_READTHROUGH_151: &[u8] = b"TTTCTTTGAAGCAGCAAGTATGATGAGCAAGCTTTCTCACAAGCATTTGGTTTTAAATTATGGAGTATGTGTCTGTGGAGACGAGAGTAAGTAAAACTACAAGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATG";
        const GRCH38_CHR2_32916277_POLYG_201: &[u8] = b"TCCTTCCGGCGGGCGTACTTGCGGGCGGGCGGGGCTGCGGGGGGGCGTGGGTAGGGGGGGGGGGTGGGGGGGGGGCGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGAGGGAGGGGGGGGTGAGAGGGGGGGGGGGGGGGGGGGGGGGGGG";
        // --- 1. Layer 1: Short-insert PE adapter read-through geometry (`PRJNA754686 SRR15461538`) ---
        let rt_fwd = TestReadSpec {
            qname: "SRR15461538.91204",
            flags: 99, // paired (1) + proper (2) + mate_rev (32) + R1 (64)
            rname: Some("chr9"),
            pos1: Some(5_073_700),
            mapq: Some(60),
            cigar: "101M50S",
            rnext: Some("="),
            pnext1: Some(5_073_700),
            tlen: 101,
            seq: SRR15461538_JAK2_READTHROUGH_151,
            qual: &[b'F'; 151],
            sa: None,
            mc: Some("50S101M"),
            mq: Some(60),
        };
        let geom_fwd = parse_cigar_ops_geom(&rt_fwd.to_sam_record().cigar).unwrap();
        assert!(is_short_insert_adapter_readthrough_bnd(
            &rt_fwd.to_sam_record(),
            Pos1(5_073_700),
            geom_fwd,
        ));

        let rt_rev = TestReadSpec {
            flags: 147, // paired (1) + proper (2) + rev (16) + R2 (128), mate_fwd
            cigar: "50S101M",
            tlen: -101,
            ..rt_fwd.clone()
        };
        let geom_rev = parse_cigar_ops_geom(&rt_rev.to_sam_record().cigar).unwrap();
        assert!(is_short_insert_adapter_readthrough_bnd(
            &rt_rev.to_sam_record(),
            Pos1(5_073_700),
            geom_rev,
        ));

        // Negative Layer-1 checks: `SA:Z:` split read, discordant `tlen = 650`, 5'-clipped `+` read, or `20I` indel:
        let mut with_sa = rt_fwd.clone();
        with_sa.sa = Some("chr1,100000,+,101S50M,60,0;".to_string());
        assert!(!is_short_insert_adapter_readthrough_bnd(
            &with_sa.to_sam_record(),
            Pos1(5_073_700),
            geom_fwd,
        ));
        let mut wide_tlen = rt_fwd.clone();
        wide_tlen.tlen = 650;
        assert!(!is_short_insert_adapter_readthrough_bnd(
            &wide_tlen.to_sam_record(),
            Pos1(5_073_700),
            geom_fwd,
        ));
        let wrong_5p_clip = TestReadSpec {
            cigar: "50S101M", // 5'-clip on `+` read is NOT 3' read-through!
            ..rt_fwd.clone()
        };
        let geom_5p = parse_cigar_ops_geom(&wrong_5p_clip.to_sam_record().cigar).unwrap();
        assert!(!is_short_insert_adapter_readthrough_bnd(
            &wrong_5p_clip.to_sam_record(),
            Pos1(5_073_700),
            geom_5p,
        ));
        let internal_ins = TestReadSpec {
            cigar: "50M20I31M50S",
            ..rt_fwd
        };
        let geom_ins = parse_cigar_ops_geom(&internal_ins.to_sam_record().cigar).unwrap();
        assert!(!is_short_insert_adapter_readthrough_bnd(
            &internal_ins.to_sam_record(),
            Pos1(5_073_700),
            geom_ins,
        ));

        // --- 2. Layer 2: Multi-platform universal adapter cores (all 6 platform families, fwd + revcomp) ---
        let base_cfg = Config::default();
        let platform_motifs: &[(&str, &[u8])] = &[
            (
                "Illumina/AVITI/Ultima TruSeq",
                b"AGATCGGAAGAGCACACGTCTGAACTCC",
            ),
            ("Illumina Nextera", b"CTGTCTCTTATACACATCTCCGAGCCC"),
            ("MGI/DNBSEQ", b"AAGTCGGAGGCCAAGCGGTCTTAGG"),
            ("PacBio Onso SBB", b"ATCGATTCGTGCTCGATGCCGATC"),
            ("PacBio HiFi SMRTbell", b"ATCTCTCTCAACAACAACAACGGAGG"),
            ("ONT LSK/Rapid", b"ACTTCGTTCAGTTACGTATTGCTA"),
            ("Ion Torrent P1/A", b"CCATCTCATCCCTGCGTGTCTCCG"),
        ];
        for (label, motif) in platform_motifs {
            let mut rc_motif = motif.to_vec();
            reverse_complement(&mut rc_motif);
            assert!(
                sanitize_consensus_tail_for_adapters(motif, true, &base_cfg).is_none(),
                "{label} forward tail must be rejected"
            );
            assert!(
                sanitize_consensus_tail_for_adapters(&rc_motif, false, &base_cfg).is_none(),
                "{label} revcomp left-clip tail must be rejected"
            );
            assert!(
                ins_matches_any_adapter(motif, &base_cfg),
                "{label} forward ins_side1 must be rejected"
            );
            assert!(
                ins_matches_any_adapter(&rc_motif, &base_cfg),
                "{label} revcomp ins_side1 must be rejected"
            );
        }
        // Genuine `35 bp` (`>= 25 bp`) translocation partner sequence followed by distal 3' TruSeq tip -> trimmed cleanly, NOT dropped!
        let mut genuine_with_distal_tip = HG008_SV1_CHR5_201[100..135].to_vec();
        genuine_with_distal_tip.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCC");
        let trimmed =
            sanitize_consensus_tail_for_adapters(&genuine_with_distal_tip, true, &base_cfg).expect(
                "genuine >=25bp genomic tail with distal adapter tip must be trimmed, not dropped",
            );
        assert_eq!(trimmed, &HG008_SV1_CHR5_201[100..135]);

        // --- 3. Layer 3: User-supplied `config.adaptor` (`>= 12 bp` substring & `< 12 bp` prefix, fwd + rc) ---
        let mut custom_cfg = Config::default();
        custom_cfg.adaptor = vec![
            "GTCAGTCAGTCA".to_string(), // 12 bp substring
            "TGCATGCA".to_string(),     // 8 bp exact tail prefix
        ];
        let mut rc_custom12 = b"GTCAGTCAGTCA".to_vec();
        reverse_complement(&mut rc_custom12);
        let mut tail_with_custom12 = b"ACGT".to_vec();
        tail_with_custom12.extend_from_slice(&rc_custom12);
        assert!(
            sanitize_consensus_tail_for_adapters(&tail_with_custom12, true, &custom_cfg).is_none()
        );
        assert!(ins_matches_any_adapter(&tail_with_custom12, &custom_cfg));
        assert!(
            sanitize_consensus_tail_for_adapters(b"TGCATGCAAACCGGTT", true, &custom_cfg).is_none(),
            "<12bp config.adaptor exact prefix must be rejected"
        );

        // --- 4. Low-complexity tail / Wroclaw `chr2:32916277` poly-G arm rejection ---
        assert!(is_low_complexity_acgt(b"GGGGGGGGGGGGGGGCGGGG"));
        assert!(is_low_complexity_acgt(b"GTGTGTGTGTGTGTGTGTGT"));
        assert!(!is_low_complexity_acgt(&HG008_SV1_CHR1_201[50..114]));

        let poly_g_ref = GRCH38_CHR2_32916277_POLYG_201.to_vec();
        let mut dp_frags = BTreeMap::new();
        for qh in 1..=6u64 {
            dp_frags.insert(
                qh,
                SideFragObs {
                    has_sr: false,
                    has_dp: true,
                    is_rev: qh % 2 == 0,
                    read_dir_mask: if qh % 2 == 0 { 0b01 } else { 0b10 },
                    mapq: 60,
                    mate_is_rev: Some(qh % 2 == 1),
                    mate_mapq: Some(60),
                    mean_qual: 36.0,
                    platform: None,
                },
            );
        }
        let cand_polyg = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(101),
            tid2: 1,
            bp2_est: Pos1(101),
            orient: BndOrientation::PlusMinus,
            tumor_sr: 0,
            tumor_dp: 6,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let side_clean = SideWindowEvidence {
            refined_pos: Pos1(101),
            ref_seq: HG008_SV1_CHR1_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: Vec::new(),
            tumor_frags: dp_frags.clone(),
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: Vec::new(),
            normal_pileup_obs: Vec::new(),
            retained_reads: Vec::new(),
        };
        let side_polyg = SideWindowEvidence {
            ref_seq: poly_g_ref,
            ..side_clean.clone()
        };
        assert!(
            evaluate_and_build_bnd_event(
                &cand_polyg,
                "chr1",
                "chr2",
                &side_clean,
                &side_polyg,
                &BTreeMap::new(),
                true,
                false,
                &base_cfg,
            )
            .is_none(),
            "Wroclaw chr2:32916277 poly-G sink IMPRECISE BND must be rejected"
        );

        // --- 5. Single-sample BND `Bias` & `hi_or_ss_exc` waiver block + `CSF3R` concatemer depth cliff ---
        let mut cfg_d8 = Config {
            vcf_min_depth: Some(8.into()),
            vcf_min_vd: Some(4.into()),
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let low_m = FilterInputMetrics {
            dp: 3,
            vd: 3,
            af: 1.0,
            mean_qual: 36.0,
            mean_mapq: 60.0,
            normal_dp: 0,
            normal_vd: 0,
            normal_af: 0.0,
        };
        let filt_blocked = compute_atomic_vcf_filter_with_bnd_ctx(
            low_m,
            Some(low_m),
            "",
            false,
            Some(BndFilterContext {
                span_pair: 0,
                single_sample_strand_bias: false,
                asym_anchor_mapq_waiver: false,
                ..BndFilterContext::default()
            }),
            &cfg_d8,
        );
        assert_eq!(
            filt_blocked, "d8;v4",
            "BND with dp=3<8, vd=3<5, span_pair=0 must NOT receive hi_or_ss_exc waiver"
        );

        cfg_d8.vcf_min_depth = Some(3.into());
        cfg_d8.vcf_min_vd = Some(2.into());
        let bias_m = FilterInputMetrics {
            dp: 100,
            vd: 15,
            af: 0.15,
            mean_qual: 36.0,
            mean_mapq: 60.0,
            normal_dp: 0,
            normal_vd: 0,
            normal_af: 0.0,
        };
        let sbf = compute_single_sample_bnd_sbf(45, 40, 15, 0, false);
        assert!(sbf < 0.01);
        let filt_bias = compute_atomic_vcf_filter_with_bnd_ctx(
            bias_m,
            Some(bias_m),
            "",
            false,
            Some(BndFilterContext {
                span_pair: 0,
                single_sample_strand_bias: true,
                asym_anchor_mapq_waiver: false,
                ..BndFilterContext::default()
            }),
            &cfg_d8,
        );
        assert_eq!(filt_bias, "Bias");
    }

    /// Real-data provenance (`C03-D1_HG008_T_195x.cram` `SV_203` / `SV_205`
    /// `chr18:28,482,566 ]chrX:95,810,797]G`, verbatim `GRCh38_GIABv3.fasta`
    /// `chrX:95,810,376-95,810,975` where offset `Pos1(422)` is `chrX:95,810,797`):
    /// Verifies DP-only soft-clip overhang resolution (`25..=500 bp` downstream when `cand.tumor_sr == 0 && cand.tumor_dp > 0`,
    /// refining `SV_203` `chr18:28482566 ]chrX:95810797]G` across its `302 bp` mate overhang with `FILTER = PASS`)
    /// and `suppress_dp_zero_multichr_shadow_bnds` (suppressing `sp == 0` L1 multi-chr shadow splits
    /// at the same `(tid, pos, clip_is_right)` while preserving the `sp > 0` translocation).
    #[test]
    fn fix4_sv203_asym_dp_overhang_tail_refinement_and_dp_zero_l1_shadow_suppression() {
        const HG008_SV203_CHRX_600: &[u8] = b"TGGGTCAAATGGTATTTCTAGTTCTAGATCCCTGAGGAATCGCCACACTGACTTCCACAATGGTTGAACTAGTTTACAGTCCCACCAACAGTGTAAAAGTGTTCCTATTTCTCCACATCCTCTCCAGCACCTGTTGTTTCCTGACTTTTTAATGATTACCATTCTAACTGGTGTGAGATGATATCTCATAGTGGTTTTGATTTGCATTTCTCTGATGGCCAGTGATGATGAGCATTTCTTCATGTGTTTTTTGGCTGCATAAATGTCTTCTTTTGAGAAGTGTCTGTTCATGTCCTTCGCCCACTTTTTGATGGGGTTGTTTGTTTTTTTCTTGTAAATTTGTTTGAGTTCATTGTAGATTCTGGATATTAGCCCTTTGTCAGATGAGTAGGTTGCAAAAATTTTCTCCCATGTTGTAGGTTGCCTGTTCACTCTGATGGTAGTTTCTTTTGCTGTGCAGAAGCTCTTTAGTTTAATTAGATCCCATTTGTCAATTTTGGCTTTTGTTGCCATTGCTTTTGGTGTTTTGGACATGAAGTCCTTGCCCACGCCTATGTCCTGAATGGTAATGCCTAGGTTTTCTTCTAGGGTTTTTATGGT";
        let chrx_600 = HG008_SV203_CHRX_600;

        // `SV_203` is `MinusPlus`: `chr18` (`bp1 = 101`, left-clipped `bp1_clip_is_right = false`),
        // `chrX` (`bp2 = 422`, right-clipped `bp2_clip_is_right = true`, `same_strand = true`).
        // Left-clip tail on `chr18` equals `chrX[362..422]` (`60 bp` leading up to `Pos1(422)`):
        let tail_60 = chrx_600[362..422].to_vec();
        assert!(
            resolve_tail_against_mate_ref_ext(
                &tail_60,
                false,
                true,
                true,
                chrx_600,
                Pos1(1),
                Pos1(120),
                false,
            )
            .is_none(),
            "standard +-24 bp window cannot bridge 302 bp DP mate overhang"
        );
        let (refined_bp2, ins) = resolve_tail_against_mate_ref_ext(
            &tail_60,
            false,
            true,
            true,
            chrx_600,
            Pos1(1),
            Pos1(120),
            true,
        )
        .expect("DP-overhang mode must resolve exact chrX breakpoint 302 bp downstream");
        assert_eq!(refined_bp2, Pos1(422));
        assert!(ins.is_empty());

        // Verify `suppress_dp_zero_multichr_shadow_bnds` keeps the `sp = 4` `chr18 <-> chrX` event
        // while suppressing `sp = 0` L1 multi-chr shadows at `(chr18, Pos1(101), MinusPlus)`:
        let mk_side = |tid: u32, chr: &str, pos: u32, orient: BndOrientation, sp: u32, sr: u32| {
            PendingBndSide {
                tid,
                chrom: chr.to_string(),
                pos: Pos1(pos),
                ref_base: b'G',
                alt: "G".to_string(),
                orient,
                offtarget_mate: false,
                dp: 50,
                vd: sr + sp,
                ref_fwd: 20,
                ref_rev: 20,
                alt_fwd: (sr + sp) / 2,
                alt_rev: (sr + sp) - (sr + sp) / 2,
                mean_qual: 36.0,
                mean_mapq: if tid == 17 { 60.0 } else { 3.0 },
                sr,
                sp,
                normal_dp: 40,
                normal_vd: 0,
                normal_ref_fwd: 20,
                normal_ref_rev: 20,
                normal_alt_fwd: 0,
                normal_alt_rev: 0,
                normal_mean_qual: 0.0,
                normal_mean_mapq: 0.0,
                normal_sr: 0,
                normal_sp: 0,
                qual: 120.0,
                plat_stats: None,
            }
        };
        let mut events = vec![
            PendingBndEvent {
                bp1: mk_side(17, "chr18", 28_482_566, BndOrientation::MinusPlus, 4, 12),
                bp2: mk_side(22, "chrX", 95_810_797, BndOrientation::PlusMinus, 4, 12),
                imprecise: false,
                tumor_dp_mols: 4,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(0, "chr1", 114_400_120, BndOrientation::PlusMinus, 0, 8),
                bp2: mk_side(17, "chr18", 28_482_566, BndOrientation::MinusPlus, 0, 8),
                imprecise: false,
                tumor_dp_mols: 0,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(7, "chr8", 72_100_400, BndOrientation::PlusMinus, 0, 6),
                bp2: mk_side(17, "chr18", 28_482_567, BndOrientation::MinusPlus, 0, 6),
                imprecise: false,
                tumor_dp_mols: 0,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
        ];
        suppress_dp_zero_multichr_shadow_bnds(&mut events);
        assert_eq!(events.len(), 1);
        assert_eq!(events[0].bp1.chrom, "chr18");
        assert_eq!(events[0].bp2.chrom, "chrX");
    }

    /// Real-data provenance (`C08-D3` *FLT3* verbatim `GRCh38.d1.vd1.fa` `chr13:28,033,801-28,034,400`,
    /// `HG008 SV_28` verbatim `100 bp` somatic L1Hs insertion sequence, and `HG008` `SV_80`/`SV_26`/
    /// `SV_27`/`SV_28`/`SV_74` breakend coordinates):
    /// 1. Placed-OEA (`0x4`, `RNEXT = "="`, `unplaced_qname_hashes().is_empty() == true`, no `MQ:i:` tag)
    ///    unblocks `rescue_eof_unplaced_oea_insertions`, inherits anchor `MAPQ = 60` while rejecting
    ///    orphan unknown-anchor `0x4` Tumor/Normal reads (`P1-7`), and emits `PASS` `<INS>`.
    /// 2. `collapse_templated_mei_shadow_bnds`:
    ///    - `M-TSD` (`SV_80`/`SV_88`/`SV_17`): collapses inward opposing `L`+`R` TSD BNDs (`<= 25 bp` on `chrT`,
    ///      `100..=10,000 bp` on intact donor `chrD`) into `PASS StrongSomatic` `<INS>` (`SVLEN = donor_span`),
    ///      while preserving `SV_26/SV_27` rearranged-donor chromoplexy AND outward balanced reciprocal
    ///      translocations `t(chr9; chr22)` with a `100..=10,000 bp` `chr22` bridge deletion (`P0-1`)!
    ///    - `M-FAN` (`SV_28`/`SV_30`): collapses `>= 3` multi-donor somatic `PASS` BNDs with `L`+`R` TSD into `<INS>`.
    ///    - `M-POLYA` (`SV_74`/`SV_31`): collapses 1-sided somatic `PASS` BND + opposing `SomaticPolyATsdMark` into `<INS>`.
    #[test]
    fn fix5_placed_oea_rescue_and_post_bnd_mei_tsd_fan_polya_collapse() {
        const FLT3_CHR13_600: &[u8] = b"GGATGGAAAAGAGAAGAAGGCATGGGTGGGAAACTGTGCCTCCCATTTTTGTGCATCTTTGTTGCTGTCCTTCCACTATACTGTACCTTTCAGCATTTTGACGGCAACCTGGATTGAGACTCCTGTTTTGCTAATTCCATAAGCTGTTGCGTTCATCACTTTTCCAAAAGCACCTGATCCTAGTACCTTCCCTGCAAAGACAAATGGTGAGTACGTGCATTTTAAAGATTTTCCAATGGAAAAGAAATGCTGCAGAAACATTTGGCACATTCCATTCTTACCAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGTACCATCTGTAGCTGGCTTTCATACCTAAATTGCTTCAGAGATGAAATGATGAGTCAGTTAGGAATAGGCAGTTCTGCAGATAGAGGAAAGAATAATGAATTTTTACCTTTGCTTTTACCTTTTTGTACTTGTGACAAATTAGCAGGGTTAAAACGACAATGAAGAGGAGACAAACACCAATTGTTGCATAGAATGAGATGTTGTCTTGGATGAAAGGG";
        const HG008_SV28_L1HS_100: &[u8] = b"GCACATTGTGCAGGTTAGTTACATATGTATACATGTGCCATGCTGGTGCACTGCACCCACTAATGTGTCATCTAGCATTAGGTATATCTCCCAATGCTAT";
        let dir = tempfile::tempdir().unwrap();

        // --- 1. Placed-OEA (`0x4`, `RNEXT="="`, zero EOF `*` reads) symbolic `<INS>` rescue ---
        let chr13_ref: &'static [u8] = FLT3_CHR13_600;
        let novel_mate: &'static [u8] = HG008_SV28_L1HS_100;
        let qual_100: &'static [u8] = Box::leak(vec![b'F'; 100].into_boxed_slice());

        let contigs_raw: &[(&'static str, &[u8])] = &[("chr13", chr13_ref)];
        let fa_path = dir.path().join("placed_oea.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let contig_table =
            contig_table_from_slice(&[("chr13".to_string(), chr13_ref.len() as u32)]);

        let mut tumor_reads = Vec::new();
        // 3 upstream `+` OEA anchors (`201..=300`, `90M10S`) + 3 placed `0x4` mates (`RNEXT="="`, `mq: None`!):
        for idx in 0..3u32 {
            let qn: &'static str = Box::leak(format!("PLACED_OEA_FWD_{idx}").into_boxed_str());
            let mut a_seq = chr13_ref[200..290].to_vec();
            a_seq.extend_from_slice(&novel_mate[..10]);
            let leaked_a: &'static [u8] = Box::leak(a_seq.into_boxed_slice());
            tumor_reads.push(TestReadSpec {
                qname: qn,
                flags: 73, // paired (1) + mate_unmapped (8) + R1 (64)
                rname: Some("chr13"),
                pos1: Some(201),
                mapq: Some(60),
                cigar: "90M10S",
                rnext: Some("="),
                pnext1: Some(201),
                tlen: 0,
                seq: leaked_a,
                qual: qual_100,
                sa: None,
                mc: None,
                mq: None,
            });
            tumor_reads.push(TestReadSpec {
                qname: qn,
                flags: 133, // paired (1) + unmapped (4) + R2 (128), placed at `chr13:201`!
                rname: Some("chr13"),
                pos1: Some(201),
                mapq: Some(0),
                cigar: "*",
                rnext: Some("="),
                pnext1: Some(201),
                tlen: 0,
                seq: novel_mate,
                qual: qual_100,
                sa: None,
                mc: None,
                mq: None, // Explicitly omit `MQ:i:` to verify anchor MAPQ inheritance!
            });
        }
        // 3 downstream `-` OEA anchors (`292..=391`, `10S90M`) + 3 placed `0x4` mates (`RNEXT="="`):
        for idx in 0..3u32 {
            let qn: &'static str = Box::leak(format!("PLACED_OEA_REV_{idx}").into_boxed_str());
            let mut a_seq = novel_mate[90..100].to_vec();
            a_seq.extend_from_slice(&chr13_ref[291..381]);
            let leaked_a: &'static [u8] = Box::leak(a_seq.into_boxed_slice());
            tumor_reads.push(TestReadSpec {
                qname: qn,
                flags: 89, // paired (1) + mate_unmapped (8) + rev (16) + R1 (64)
                rname: Some("chr13"),
                pos1: Some(292),
                mapq: Some(60),
                cigar: "10S90M",
                rnext: Some("="),
                pnext1: Some(292),
                tlen: 0,
                seq: leaked_a,
                qual: qual_100,
                sa: None,
                mc: None,
                mq: None,
            });
            tumor_reads.push(TestReadSpec {
                qname: qn,
                flags: 149, // paired (1) + unmapped (4) + rev (16) + R2 (128)
                rname: Some("chr13"),
                pos1: Some(292),
                mapq: Some(0),
                cigar: "*",
                rnext: Some("="),
                pnext1: Some(292),
                tlen: 0,
                seq: novel_mate,
                qual: qual_100,
                sa: None,
                mc: None,
                mq: None,
            });
        }
        // Add 10 WT spanning reads in Tumor and Normal:
        let mut wt_reads = Vec::new();
        for idx in 0..10u32 {
            let qn: &'static str = Box::leak(format!("PLACED_WT_{idx}").into_boxed_str());
            let r = TestReadSpec {
                qname: qn,
                flags: if idx % 2 == 0 { 99 } else { 147 },
                rname: Some("chr13"),
                pos1: Some(240),
                mapq: Some(60),
                cigar: "100M",
                rnext: Some("="),
                pnext1: Some(240),
                tlen: 100,
                seq: &chr13_ref[239..339],
                qual: qual_100,
                sa: None,
                mc: Some("100M"),
                mq: Some(60),
            };
            tumor_reads.push(r.clone());
            wt_reads.push(r);
        }
        // P1-7: Unknown-anchor placed `0x4` reads (missing `MQ` and no mapped anchor in window)
        // must default to `anchor_mq = 0` (Tumor) and be skipped (Normal), neither inflating `vd`
        // nor fabricating a Normal germline veto:
        tumor_reads.push(TestReadSpec {
            qname: "ORPHAN_UNMAPPED_T",
            flags: 133,
            rname: Some("chr13"),
            pos1: Some(250),
            mapq: Some(0),
            cigar: "*",
            rnext: Some("="),
            pnext1: Some(250),
            tlen: 0,
            seq: novel_mate,
            qual: qual_100,
            sa: None,
            mc: None,
            mq: None,
        });
        for idx in 0..4u32 {
            let qn_o: &'static str = Box::leak(format!("ORPHAN_UNMAPPED_N_{idx}").into_boxed_str());
            wt_reads.push(TestReadSpec {
                qname: qn_o,
                flags: 133,
                rname: Some("chr13"),
                pos1: Some(250),
                mapq: Some(0),
                cigar: "*",
                rnext: Some("="),
                pnext1: Some(250),
                tlen: 0,
                seq: novel_mate,
                qual: qual_100,
                sa: None,
                mc: None,
                mq: None,
            });
        }
        tumor_reads.sort_by_key(|r| (r.pos1.unwrap_or(u32::MAX), r.flags));
        wt_reads.sort_by_key(|r| (r.pos1.unwrap_or(u32::MAX), r.flags));

        let t_bam = dir.path().join("placed_t.bam");
        let n_bam = dir.path().join("placed_n.bam");
        write_indexed_bam(&t_bam, contigs_raw, tumor_reads.clone());
        write_indexed_bam(&n_bam, contigs_raw, wt_reads);

        let mut graph = GlobalSvGraph::new();
        let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(600));
        for r in &tumor_reads {
            sk.observe_record(&r.to_sam_record(), true, true, false, |_| Some(0));
        }
        graph.merge_tile_sketch(sk);
        assert!(
            graph.unplaced_qname_hashes().is_empty(),
            "all OEA mates are placed (RNEXT='='), so unplaced_qname_hashes MUST be empty"
        );
        assert_eq!(graph.collect_oea_ins_loci().len(), 1);

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mut ref_cache = Reference::new();
        let out_oea = run_pass2_somatic(
            &graph,
            t_bam.to_str().unwrap(),
            n_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_cache,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            out_oea.rescued_ins.len(),
            1,
            "placed 0x4 OEA mates must rescue <INS> even when unplaced_qname_hashes is empty"
        );
        assert_eq!(out_oea.rescued_ins[0].filter, "PASS");
        assert_eq!(out_oea.rescued_ins[0].alt_allele, b"<INS>");
        assert_eq!(out_oea.rescued_ins[0].vd, 6);

        // --- 2. Post-BND MEI collapse (`M-TSD`, `SV_26/27` rearranged-donor guard, `M-FAN`, `M-POLYA`) ---
        let mk_bnd_side =
            |tid: u32, chr: &str, pos: u32, orient: BndOrientation, vd: u32| PendingBndSide {
                tid,
                chrom: chr.to_string(),
                pos: Pos1(pos),
                ref_base: b'A',
                alt: "A".to_string(),
                orient,
                offtarget_mate: false,
                dp: 90,
                vd,
                ref_fwd: 30,
                ref_rev: 30,
                alt_fwd: vd / 2,
                alt_rev: vd - vd / 2,
                mean_qual: 37.0,
                mean_mapq: 60.0,
                sr: vd,
                sp: 0,
                normal_dp: 80,
                normal_vd: 0,
                normal_ref_fwd: 40,
                normal_ref_rev: 40,
                normal_alt_fwd: 0,
                normal_alt_rev: 0,
                normal_mean_qual: 0.0,
                normal_mean_mapq: 0.0,
                normal_sr: 0,
                normal_sp: 0,
                qual: 140.0,
                plat_stats: None,
            };
        let mk_ev = |s1: PendingBndSide, s2: PendingBndSide| {
            let dp_mols = s1.sp.max(s2.sp);
            PendingBndEvent {
                bp1: s1,
                bp2: s2,
                imprecise: false,
                tumor_dp_mols: dp_mols,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            }
        };

        let mut bnd_events = vec![
            // (a) `SV_80` M-TSD: `chr10:25515230 (R-clip) -> chr14:58754053` and `chr10:25515241 (L-clip) -> chr14:58754380` (`327 bp`):
            mk_ev(
                mk_bnd_side(9, "chr10", 25_515_230, BndOrientation::PlusMinus, 28),
                mk_bnd_side(13, "chr14", 58_754_053, BndOrientation::MinusPlus, 28),
            ),
            mk_ev(
                mk_bnd_side(9, "chr10", 25_515_241, BndOrientation::MinusPlus, 31),
                mk_bnd_side(13, "chr14", 58_754_380, BndOrientation::PlusMinus, 31),
            ),
            // (b) `SV_26/SV_27` rearranged-donor chromoplexy (`chr3:192188390..396 <-> chr11:68232231..68233078` + intra-`chr11` INV `68232232 <-> 68233057`):
            mk_ev(
                mk_bnd_side(2, "chr3", 192_188_390, BndOrientation::PlusMinus, 40),
                mk_bnd_side(10, "chr11", 68_233_078, BndOrientation::MinusPlus, 40),
            ),
            mk_ev(
                mk_bnd_side(2, "chr3", 192_188_396, BndOrientation::MinusPlus, 42),
                mk_bnd_side(10, "chr11", 68_232_231, BndOrientation::PlusMinus, 42),
            ),
            mk_ev(
                mk_bnd_side(10, "chr11", 68_232_232, BndOrientation::PlusPlus, 35),
                mk_bnd_side(10, "chr11", 68_233_057, BndOrientation::PlusPlus, 35),
            ),
            // (c) `SV_28` M-FAN: 3 multi-donor BNDs (`chr1`, `chr5`, `chr12`) + 1 dispersed `166.6 Mb`
            // same-contig L1Hs shadow (`chr4:14331602 <-> chr4:180956211`) across `15 bp` TSD on `chr4:14331587..14331602`:
            mk_ev(
                mk_bnd_side(0, "chr1", 90_100_000, BndOrientation::MinusPlus, 15),
                mk_bnd_side(3, "chr4", 14_331_587, BndOrientation::PlusMinus, 15),
            ),
            mk_ev(
                mk_bnd_side(3, "chr4", 14_331_602, BndOrientation::MinusPlus, 18),
                mk_bnd_side(4, "chr5", 120_200_000, BndOrientation::PlusMinus, 18),
            ),
            mk_ev(
                mk_bnd_side(3, "chr4", 14_331_601, BndOrientation::MinusPlus, 12),
                mk_bnd_side(11, "chr12", 44_300_000, BndOrientation::PlusMinus, 12),
            ),
            mk_ev(
                mk_bnd_side(3, "chr4", 14_331_602, BndOrientation::MinusPlus, 9),
                mk_bnd_side(3, "chr4", 180_956_211, BndOrientation::PlusMinus, 9),
            ),
            // (d) `SV_74` M-POLYA: 1-sided `R`-clip BND on `chr8:107947966 -> chr22:28670100`:
            mk_ev(
                mk_bnd_side(7, "chr8", 107_947_966, BndOrientation::PlusMinus, 24),
                mk_bnd_side(21, "chr22", 28_670_100, BndOrientation::MinusPlus, 24),
            ),
            // (e) P0-1 NEGATIVE CONTROL: Outward balanced reciprocal translocation `t(chr9; chr22)`
            // with `12 bp <= 25 bp` focal gap on `chr9` and a `350 bp` (`100..=10,000 bp`) bridge
            // deletion `[23,290,100..23,290,450]` on intact `chr22` (`d_lo` R-clipped `PlusMinus`,
            // `d_hi` L-clipped `MinusPlus`). BOTH reciprocal BNDs MUST survive without MEI collapse!
            mk_ev(
                mk_bnd_side(8, "chr9", 130_854_000, BndOrientation::PlusMinus, 33),
                mk_bnd_side(21, "chr22", 23_290_450, BndOrientation::MinusPlus, 33),
            ),
            mk_ev(
                mk_bnd_side(8, "chr9", 130_854_012, BndOrientation::MinusPlus, 35),
                mk_bnd_side(21, "chr22", 23_290_100, BndOrientation::PlusMinus, 35),
            ),
        ];
        let mut polya_marks = BTreeSet::new();
        polya_marks.insert(SomaticPolyATsdMark {
            tid: 7,
            pos: Pos1(107_947_981),
            clip_is_right: false, // Opposing `L`-clip poly-A/T within `15 bp` of `107_947_966`!
        });

        let empty_graph = GlobalSvGraph::new();
        let mei_ins = collapse_templated_mei_shadow_bnds(
            &empty_graph,
            &mut bnd_events,
            &polya_marks,
            &BTreeMap::new(),
            &BTreeMap::new(),
            true,
            true,
            &ContigTable::new(),
            None,
            &cfg,
        );

        // `SV_80` (M-TSD, `sv_len = 327`), `SV_28` (M-FAN, unknown donor span -> `sv_len = 0`),
        // and `SV_74` (M-POLYA, unknown donor span -> `sv_len = 0`) collapsed -> 3 `<INS>`:
        assert_eq!(
            mei_ins.len(),
            3,
            "expected 3 collapsed MEI <INS> events (M-TSD, M-FAN, M-POLYA)"
        );
        let ins_chr10 = mei_ins
            .iter()
            .find(|i| i.chrom == "chr10")
            .expect("SV_80 M-TSD <INS>");
        assert_eq!(ins_chr10.pos, Pos1(25_515_230));
        assert_eq!(ins_chr10.sv_len, 327);
        assert_eq!(ins_chr10.status, "StrongSomatic");
        assert_eq!(ins_chr10.filter, "PASS");

        let ins_chr4 = mei_ins
            .iter()
            .find(|i| i.chrom == "chr4")
            .expect("SV_28 M-FAN <INS>");
        assert_eq!(ins_chr4.pos, Pos1(14_331_587));
        assert_eq!(ins_chr4.sv_len, 0);
        assert_eq!(ins_chr4.status, "StrongSomatic");

        let ins_chr8 = mei_ins
            .iter()
            .find(|i| i.chrom == "chr8")
            .expect("SV_74 M-POLYA <INS>");
        assert_eq!(ins_chr8.pos, Pos1(107_947_966));
        assert_eq!(ins_chr8.sv_len, 0);
        assert_eq!(ins_chr8.status, "StrongSomatic");

        // Meanwhile `SV_26`, `SV_27`, `SV_91` (3 chromoplexy BNDs) AND BOTH outward balanced
        // reciprocal-translocation `t(chr9; chr22)` BNDs (`P0-1`) MUST survive untouched (`3 + 2 = 5`),
        // with zero fabricated `<INS>` on `chr9`, while all 7 MEI shadow BNDs are suppressed!
        assert!(
            mei_ins.iter().all(|i| i.chrom != "chr9" && i.chrom != "chr22"),
            "outward reciprocal translocation t(chr9; chr22) must never be fabricated into an MEI <INS>"
        );
        assert_eq!(
            bnd_events.len(),
            5,
            "all 3 SV_26/27/91 chromoplexy BNDs + both outward t(chr9; chr22) reciprocal BNDs must survive"
        );
        assert_eq!(
            bnd_events.iter().filter(|e| e.bp1.chrom == "chr9").count(),
            2,
            "both outward reciprocal translocation BNDs on chr9<->chr22 must survive M-TSD"
        );
        assert!(bnd_events
            .iter()
            .all(|e| matches!(e.bp1.chrom.as_str(), "chr3" | "chr11" | "chr9")));
    }

    /// Real-data provenance (`GRCh38.d1.vd1.fa` primary, `_alt`, `_fix`, `_random`, `_decoy`,
    /// `chrUn_` / `Un_`, and `HLA-*` contig catalog on `C11-D2_HG008_Ultima_T_157x.stripped.cram`).
    #[test]
    fn alt_contig_and_alt_haplotype_classification_and_bed_target_exemption() {
        assert_eq!(alt_parent_contig("chr6_KI270800v1_alt"), Some("chr6"));
        assert_eq!(alt_parent_contig("6_GL000250v2_alt"), Some("6"));
        assert_eq!(alt_parent_contig("chr19_KV575255v1_fix"), Some("chr19"));
        assert_eq!(alt_parent_contig("chrUn_KI270442v1"), None);
        assert_eq!(alt_parent_contig("Un_GL000220_alt"), None);
        assert_eq!(alt_parent_contig("chr6"), None);
        assert_eq!(alt_parent_contig("HLA-A*01:01:01:01"), None);

        assert!(is_same_parent_alt_haplotype_pair(
            "chr6",
            "chr6_KI270800v1_alt"
        ));
        assert!(is_same_parent_alt_haplotype_pair(
            "chr6_GL000251v2_alt",
            "chr6_KI270800v1_alt"
        ));
        assert!(!is_same_parent_alt_haplotype_pair(
            "chr6_KI270800v1_alt",
            "chr6_KI270800v1_alt"
        ));
        assert!(!is_same_parent_alt_haplotype_pair(
            "chr1",
            "chr6_KI270800v1_alt"
        ));

        assert!(is_alt_or_decoy_contig("chr6_KI270800v1_alt"));
        assert!(is_alt_or_decoy_contig("chr19_KV575255v1_fix"));
        assert!(is_alt_or_decoy_contig("chr14_GL000009v2_random"));
        assert!(is_alt_or_decoy_contig("chrUn_JTFH01000001v1_decoy"));
        assert!(is_alt_or_decoy_contig("chrUn_KI270442v1"));
        assert!(is_alt_or_decoy_contig("Un_GL000220v1"));
        assert!(is_alt_or_decoy_contig("HLA-DRB1*15:01:01:01"));
        assert!(!is_alt_or_decoy_contig("chr6"));
        assert!(!is_alt_or_decoy_contig("chrM"));

        let cfg = Config {
            compat: COMPAT_OFF,
            sv_mode: SvMode::Full,
            ..Config::default()
        };
        let clean_m = FilterInputMetrics {
            dp: 60,
            vd: 15,
            af: 0.25,
            mean_qual: 36.0,
            mean_mapq: 58.0,
            normal_dp: 55,
            normal_vd: 0,
            normal_af: 0.0,
        };

        // 1. Primary <-> own `_alt` patch -> `AltHaplotype`:
        let flt_hap = compute_atomic_vcf_filter_with_bnd_ctx(
            clean_m,
            Some(clean_m),
            "StrongSomatic",
            true,
            Some(BndFilterContext {
                span_pair: 8,
                alt_haplotype: true,
                alt_contig: false,
                ..BndFilterContext::default()
            }),
            &cfg,
        );
        assert_eq!(flt_hap, "AltHaplotype");

        // 2. Primary <-> untargeted `_alt`/`_decoy`/`HLA-` -> `AltContig`:
        let flt_ctg = compute_atomic_vcf_filter_with_bnd_ctx(
            clean_m,
            Some(clean_m),
            "StrongSomatic",
            true,
            Some(BndFilterContext {
                span_pair: 8,
                alt_haplotype: false,
                alt_contig: true,
                ..BndFilterContext::default()
            }),
            &cfg,
        );
        assert_eq!(flt_ctg, "AltContig");

        // 3. Explicitly BED-targeted `HLA-A*01:01:01:01` (`tid = 4`) is exempt from `AltContig` -> `PASS`!
        let mut bed = BTreeMap::new();
        bed.insert(0u32, vec![(1, 50_000)]);
        bed.insert(4u32, vec![(1, 3_500)]); // `HLA-A*01:01:01:01` explicitly targeted
        let is_untargeted_alt = |tid: u32, chrom: &str| -> bool {
            let explicitly_targeted = bed.get(&tid).is_some_and(|ivs| !ivs.is_empty());
            !explicitly_targeted && is_alt_or_decoy_contig(chrom)
        };
        assert!(
            !is_untargeted_alt(4, "HLA-A*01:01:01:01"),
            "BED-targeted HLA contig must never be tagged AltContig"
        );
        assert!(
            is_untargeted_alt(5, "chrUn_KI270442v1"),
            "untargeted chrUn contig must be tagged AltContig"
        );

        // 4. End-to-end `evaluate_and_build_bnd_event` on `chr6` (`tid = 0`) <-> `chr6_KI270800v1_alt` (`tid = 6`):
        //    - Filtered as `AltHaplotype` when unrestricted or when ONLY primary `chr6` (`tid = 0`) is targeted;
        //    - Exempt (`PASS`, neither `AltHaplotype` nor `AltContig`) when `chr6_KI270800v1_alt` (`tid = 6`) is explicitly targeted in BED/`-R`.
        let mut frags1 = BTreeMap::new();
        let mut frags2 = BTreeMap::new();
        for qh in 1..=6u64 {
            let rev = qh > 3;
            frags1.insert(
                qh,
                SideFragObs {
                    has_sr: false,
                    has_dp: true,
                    is_rev: rev,
                    read_dir_mask: 0b01,
                    mapq: 60,
                    mate_is_rev: Some(rev),
                    mate_mapq: Some(60),
                    mean_qual: 36.0,
                    platform: None,
                },
            );
            frags2.insert(
                qh,
                SideFragObs {
                    has_sr: false,
                    has_dp: true,
                    is_rev: rev,
                    read_dir_mask: 0b10,
                    mapq: 60,
                    mate_is_rev: Some(rev),
                    mate_mapq: Some(60),
                    mean_qual: 36.0,
                    platform: None,
                },
            );
        }
        let side_chr6 = SideWindowEvidence {
            refined_pos: Pos1(101),
            ref_seq: HG008_SV54_CHR6_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: Vec::new(),
            tumor_frags: frags1,
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: Vec::new(),
            normal_pileup_obs: Vec::new(),
            retained_reads: Vec::new(),
        };
        let side_alt = SideWindowEvidence {
            refined_pos: Pos1(101),
            ref_seq: HG008_SV54_CHR11_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: Vec::new(),
            tumor_frags: frags2,
            normal_frags: BTreeMap::new(),
            tumor_pileup_obs: Vec::new(),
            normal_pileup_obs: Vec::new(),
            retained_reads: Vec::new(),
        };
        let cand_chr6_alt = BndClusterCandidate {
            tid1: 0,
            bp1_est: Pos1(101),
            tid2: 6,
            bp2_est: Pos1(101),
            orient: BndOrientation::MinusMinus,
            tumor_sr: 0,
            tumor_dp: 6,
            normal_sr: 0,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };

        let mut bed_only_chr6 = BTreeMap::new();
        bed_only_chr6.insert(0u32, vec![(1, 50_000)]);
        let ev_only_chr6 = evaluate_and_build_bnd_event(
            &cand_chr6_alt,
            "chr6",
            "chr6_KI270800v1_alt",
            &side_chr6,
            &side_alt,
            &bed_only_chr6,
            false,
            false,
            &cfg,
        )
        .expect("chr6 <-> chr6_KI270800v1_alt event must build when chr6 is in BED");
        assert_eq!(
            ev_only_chr6.filter, "AltHaplotype",
            "chr6 <-> chr6_KI270800v1_alt must be tagged AltHaplotype when only primary chr6 is targeted"
        );

        let mut bed_with_alt = bed_only_chr6;
        bed_with_alt.insert(6u32, vec![(1, 50_000)]);
        let ev_alt_targeted = evaluate_and_build_bnd_event(
            &cand_chr6_alt,
            "chr6",
            "chr6_KI270800v1_alt",
            &side_chr6,
            &side_alt,
            &bed_with_alt,
            false,
            false,
            &cfg,
        )
        .expect("chr6 <-> chr6_KI270800v1_alt event must build when _alt is in BED");
        assert_eq!(
            ev_alt_targeted.filter, "PASS",
            "explicitly BED-targeted chr6_KI270800v1_alt must be exempt from AltHaplotype and AltContig"
        );

        let ev_unrestricted = evaluate_and_build_bnd_event(
            &cand_chr6_alt,
            "chr6",
            "chr6_KI270800v1_alt",
            &side_chr6,
            &side_alt,
            &bed_with_alt,
            true,
            false,
            &cfg,
        )
        .expect("unrestricted run must build chr6 <-> chr6_KI270800v1_alt event");
        assert_eq!(ev_unrestricted.filter, "AltHaplotype");
    }

    /// Real-data provenance (`C03-D1_HG008_T_195x.cram` `SV_203` / `SV_57` paired-end repeat-partner
    /// breakends and `C11-D2_HG008_Ultima_T_157x.stripped.cram` single-end `SA:Z:` breakends).
    #[test]
    fn pe_low_mq_dp_gate_and_subordinate_shadow_suppression_preserve_se_and_balanced_inv() {
        let mk_side =
            |tid: u32, chrom: &str, pos: u32, orient: BndOrientation, mq: f64, sr: u32, sp: u32| {
                PendingBndSide {
                    tid,
                    chrom: chrom.to_string(),
                    pos: Pos1(pos),
                    ref_base: b'G',
                    alt: format!("G[{chrom}:{pos}["),
                    orient,
                    offtarget_mate: false,
                    dp: 60,
                    vd: sr + sp,
                    ref_fwd: 22,
                    ref_rev: 22,
                    alt_fwd: (sr + sp).div_ceil(2),
                    alt_rev: (sr + sp) / 2,
                    mean_qual: 36.0,
                    mean_mapq: mq,
                    sr,
                    sp,
                    normal_dp: 50,
                    normal_vd: 0,
                    normal_ref_fwd: 25,
                    normal_ref_rev: 25,
                    normal_alt_fwd: 0,
                    normal_alt_rev: 0,
                    normal_mean_qual: 0.0,
                    normal_mean_mapq: 0.0,
                    normal_sr: 0,
                    normal_sp: 0,
                    qual: 120.0,
                    plat_stats: None,
                }
            };

        // 1. Subordinate `min_MQ < 10` shadow suppression:
        // - `chr21:25880077` `Germline` inter-chr BND suppresses `chr21:25880080` `MQ=0` somatic shadow (`VRBND_11`),
        // - `SV_203` (`chr18:28482566` `L`-clip, `partner_mq = 2.0`, `dp_mols = 4`) suppresses same-clip `MQ=0` shadow `VRBND_84`,
        // - Balanced inversion `SV_57/58` (`chr7:35959031` `R`-clip `partner_mq = 4.0` vs `chr7:35959033` `L`-clip `partner_mq = 45.0`)
        //   has OPPOSITE clip sides, so both reciprocal arms survive!
        let mut events = vec![
            // Germline inter-chr anchor at `chr21:25880077`:
            PendingBndEvent {
                bp1: mk_side(
                    20,
                    "chr21",
                    25_880_077,
                    BndOrientation::PlusMinus,
                    60.0,
                    8,
                    6,
                ),
                bp2: mk_side(3, "chr4", 90_100_000, BndOrientation::MinusPlus, 12.0, 8, 6),
                imprecise: false,
                tumor_dp_mols: 8,
                filter: "PASS".to_string(),
                status: "Germline".to_string(),
            },
            // Subordinate `MQ=0` somatic shadow at `chr21:25880080` (`±3 bp <= 25 bp`), even with `dp_mols = 5`:
            PendingBndEvent {
                bp1: mk_side(
                    20,
                    "chr21",
                    25_880_080,
                    BndOrientation::MinusPlus,
                    60.0,
                    6,
                    5,
                ),
                bp2: mk_side(
                    10,
                    "chr11",
                    50_200_000,
                    BndOrientation::PlusMinus,
                    0.0,
                    6,
                    5,
                ),
                imprecise: false,
                tumor_dp_mols: 5,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // `SV_203` (`chr18:28482566` `L`-clip -> `chrX:95810797`, `partner_mq = 2.0`, `dp_mols = 4`):
            PendingBndEvent {
                bp1: mk_side(
                    17,
                    "chr18",
                    28_482_566,
                    BndOrientation::MinusPlus,
                    58.0,
                    31,
                    2,
                ),
                bp2: mk_side(
                    22,
                    "chrX",
                    95_810_797,
                    BndOrientation::PlusMinus,
                    2.0,
                    31,
                    2,
                ),
                imprecise: false,
                tumor_dp_mols: 4,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // Subordinate `VRBND_84` (`chr18:28482566` same `L`-clip -> `chr2`, `partner_mq = 0.0`, `dp_mols = 4`):
            PendingBndEvent {
                bp1: mk_side(1, "chr2", 131_000_000, BndOrientation::PlusMinus, 0.0, 5, 4),
                bp2: mk_side(
                    17,
                    "chr18",
                    28_482_566,
                    BndOrientation::MinusPlus,
                    58.0,
                    5,
                    4,
                ),
                imprecise: false,
                tumor_dp_mols: 4,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // Balanced inversion arm 1 (`chr7:361420` `mq=4.0` <-> `chr7:35959031` `R`-clip `mq=44.0`, `dp_mols = 13`):
            PendingBndEvent {
                bp1: mk_side(6, "chr7", 361_420, BndOrientation::PlusPlus, 4.0, 13, 2),
                bp2: mk_side(6, "chr7", 35_959_031, BndOrientation::PlusPlus, 44.0, 13, 2),
                imprecise: false,
                tumor_dp_mols: 13,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // Balanced inversion arm 2 (`chr7:361422` `mq=38.0` <-> `chr7:35959033` `L`-clip `mq=45.0`, `dp_mols = 14`):
            PendingBndEvent {
                bp1: mk_side(6, "chr7", 361_422, BndOrientation::MinusMinus, 38.0, 14, 4),
                bp2: mk_side(
                    6,
                    "chr7",
                    35_959_033,
                    BndOrientation::MinusMinus,
                    45.0,
                    14,
                    4,
                ),
                imprecise: false,
                tumor_dp_mols: 14,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // Low-MQ (`min_mq = 0.0`) somatic shadow with `tumor_dp_mols = 2 < 3`:
            PendingBndEvent {
                bp1: mk_side(4, "chr5", 10_000_000, BndOrientation::PlusMinus, 60.0, 8, 2),
                bp2: mk_side(8, "chr9", 40_000_000, BndOrientation::MinusPlus, 0.0, 8, 2),
                imprecise: false,
                tumor_dp_mols: 2,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
        ];

        suppress_subordinate_low_mq_shadow_bnds(&mut events, true);
        assert_eq!(
            events.len(),
            5,
            "VRBND_11 (germline-shadowed) and VRBND_84 (SV_203-shadowed) must be suppressed while SV_203 and both SV_57/58 inversion arms survive"
        );

        // Single-end (`has_paired_reads = false`, e.g. HiFi/ONT/Ultima) preserves `min_mq < 10` `SA:Z:` breakends:
        let mut se_copy = events.clone();
        suppress_pe_low_mq_low_dp_bnds(&mut se_copy, false);
        assert_eq!(se_copy.len(), 5);

        // Paired-end (`has_paired_reads = true`) drops the `min_mq = 0.0, tumor_dp_mols = 2 < 3` shadow while keeping `SV_203` (`dp_mols = 4`) and `SV_57` (`dp_mols = 13`):
        suppress_pe_low_mq_low_dp_bnds(&mut events, true);
        assert_eq!(events.len(), 4);
        assert!(events
            .iter()
            .any(|e| e.bp1.chrom == "chr18" && e.bp2.chrom == "chrX"));
        assert_eq!(
            events.iter().filter(|e| e.bp1.chrom == "chr7").count(),
            2,
            "both balanced inversion arms on chr7 must survive"
        );
    }

    /// Real-data provenance (`C11-D2_HG008_Ultima_T_157x.stripped.cram` off-FASTA
    /// `chr6_KI270800v1_alt` partner against `GRCh38_GIABv3.fasta` `HG008_SV1_CHR1_201`):
    /// Verifies Pass 2 skips off-FASTA partner contigs without failing and records the missing
    /// partner contig name in `SvCapCategory::Pass2OffFastaPartnersSkipped`.
    #[test]
    fn off_fasta_contig_guard_in_pass2_skips_cleanly_and_records_sv_cap() {
        let tmp = tempfile::tempdir().expect("tempdir");
        let fa_path = tmp.path().join("no_alt.fa");
        write_fasta_and_fai(&fa_path, &[("chr1", HG008_SV1_CHR1_201)]);

        let cfg = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            compat: COMPAT_OFF,
            sv_mode: SvMode::Full,
            ..Config::default()
        };
        let contigs = contig_table_from_slice(&[
            ("chr1".to_string(), HG008_SV1_CHR1_201.len() as u32),
            ("chr6_KI270800v1_alt".to_string(), 175_055),
        ]);

        // Seed a Pass 1 cluster linking `chr1` (`tid=0`) to off-FASTA `chr6_KI270800v1_alt` (`tid=1`):
        let mut sk = TileSvSketch::new(0, Pos1(1), Pos1(HG008_SV1_CHR1_201.len() as u32));
        let seq = &HG008_SV1_CHR1_201[9..69];
        let qual = [b'I'; 60];
        for i in 0..4u32 {
            let rec = SamRecord {
                name: format!("012839_12-UGAv3-21-{}", 1_317_408_230 + i).into_bytes(),
                flags: 97,
                reference_name: Some("chr1".to_string()),
                alignment_start: Some(Pos1(10)),
                mapping_quality: Some(60),
                cigar: vec![(60, CigarKind::Match)],
                mate_reference_name: Some("chr6_KI270800v1_alt".to_string()),
                mate_alignment_start: Some(Pos1(1_000 + i * 10)),
                template_length: 0,
                sequence: seq.to_vec(),
                quality_scores: qual.to_vec(),
                alignment_end: Some(Pos1(69)),
                nm: Some(0),
                sa: Some("chr6_KI270800v1_alt,1000,+,30S30M,60,0;".to_string()),
                mc: Some("60M".to_string()),
                mq: Some(60),
                consensus_depth: None,
                duplex_both_strands: false,
                consensus_mol_id: None,
                consensus_bases: ConsensusBaseScratch::default(),
                hp: None,
                ps: None,
                mm: None,
                ml: None,
                platform: None,
            };
            sk.observe_record(&rec, true, false, false, |c| match c {
                "chr1" => Some(0),
                "chr6_KI270800v1_alt" => Some(1),
                _ => None,
            });
        }
        let mut graph = GlobalSvGraph::new();
        graph.merge_tile_sketch(sk);
        assert_eq!(graph.finalize_clusters(&BTreeMap::new()).len(), 1);

        let tel = SvCapTelemetry::new();
        let mut ref_obj = Reference::new();
        let out = run_pass2_single_with_caps(
            &graph,
            "",
            &contigs,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut ref_obj,
            &cfg,
            Some(&tel),
        )
        .expect("off-FASTA partner contig in Pass 2 must skip cleanly without Err");
        assert!(out.bnd_pairs.is_empty());
        assert_eq!(
            tel.count(SvCapCategory::Pass2OffFastaPartnersSkipped),
            1,
            "Pass 2 defense-in-depth must record Pass2OffFastaPartnersSkipped"
        );
        assert_eq!(
            tel.example_loci_for(SvCapCategory::Pass2OffFastaPartnersSkipped),
            vec!["chr6_KI270800v1_alt".to_string()]
        );
    }

    /// Real-data provenance (`C03-D1_HG008_T_195x.cram` `SV_54` / `SV_79` verbatim
    /// `GRCh38_GIABv3.fasta` `HG008_SV54_CHR6_201` & `HG008_SV54_CHR11_201`):
    /// Verifies `P1-7` symmetric `verified_normal_sr_mols` / `verified_tumor_sr_mols` accounting:
    /// 1. When Normal molecules pass 2-arm crossing on Side 1 (`verified_normal_sr_mols`) while a
    ///    Side-2 segment of the same `qname_hash` scores `Alt` (1-arm + `ins_side1`) and fails
    ///    2-arm crossing, `normal_pair_frags[qh].has_sr` stays `true` (`normal_sr == 2 -> Germline`).
    /// 2. Rejected 1-arm Tumor `SA:Z:` reads drop `has_sr = false` and are subtracted from
    ///    `cand.tumor_sr`, preventing `tumor_sr`/`vd` inflation (`vd == 3`, not `6`).
    #[test]
    fn verified_normal_sr_survives_side2_failed_arm_and_rejected_tumor_sr_drops_cleanly() {
        let ins_12 = b"AAAAAGTAGGTG";
        let mut true_2arm = Vec::new();
        true_2arm.extend_from_slice(&HG008_SV54_CHR6_201[41..101]);
        true_2arm.extend_from_slice(ins_12);
        true_2arm.extend_from_slice(&HG008_SV54_CHR11_201[100..160]);

        // 1-arm + `ins_12` + TruSeq adapter read that scores `Alt` against `ref` (`+12 * match`)
        // on Side 1 / Side 2 (`ins_12` matches `[I]`) but FAILS `read_crosses_both_bnd_arms`:
        let mut t_1arm_adp = Vec::new();
        t_1arm_adp.extend_from_slice(&HG008_SV54_CHR6_201[11..101]);
        t_1arm_adp.extend_from_slice(ins_12);
        t_1arm_adp.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC");

        let mut n_side2_1arm = Vec::new();
        n_side2_1arm.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC");
        n_side2_1arm.extend_from_slice(ins_12);
        n_side2_1arm.extend_from_slice(&HG008_SV54_CHR11_201[100..190]);

        let mk_sr_obs = |is_rev: bool| SideFragObs {
            has_sr: true,
            has_dp: false,
            is_rev,
            read_dir_mask: if is_rev { 0b10 } else { 0b01 },
            mapq: 60,
            mate_is_rev: Some(false),
            mate_mapq: Some(60),
            mean_qual: 36.0,
            platform: None,
        };
        let mk_wt = |n_wt: u32, base_qh: u64| -> Vec<CompactPileupObs> {
            (0..n_wt)
                .map(|i| CompactPileupObs {
                    qname_hash: base_qh + u64::from(i),
                    aln_start: 50,
                    aln_end: 150,
                    lead_total: 0,
                    trail_total: 0,
                    mean_qual: 36.0,
                    mapq: 60,
                    is_rev: i % 2 == 1,
                    platform: None,
                })
                .collect()
        };

        let mut t_frags1 = BTreeMap::new();
        let mut n_frags1 = BTreeMap::new();
        let mut n_frags2 = BTreeMap::new();
        let mut ret1 = Vec::new();
        let mut ret2 = Vec::new();

        // 3 genuine 2-arm Tumor SR molecules (`qh = 1..=3`) + 3 rejected 1-arm Tumor SA molecules (`qh = 11..=13`):
        for qh in 1..=3u64 {
            t_frags1.insert(qh, mk_sr_obs(qh % 2 == 0));
            ret1.push(RetainedJunctionRead {
                qname_hash: qh,
                is_tumor: true,
                is_rev: qh % 2 == 0,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(42),
                aln_end: Pos1(101),
                clip_on_expected_side: 72,
                sa_matched: true,
                seq: true_2arm.clone().into_boxed_slice(),
                qual_ascii: vec![b'F'; true_2arm.len()].into_boxed_slice(),
            });
        }
        for qh in 11..=13u64 {
            t_frags1.insert(qh, mk_sr_obs(false));
            ret1.push(RetainedJunctionRead {
                qname_hash: qh,
                is_tumor: true,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(12),
                aln_end: Pos1(101),
                clip_on_expected_side: 46,
                sa_matched: true,
                seq: t_1arm_adp.clone().into_boxed_slice(),
                qual_ascii: vec![b'F'; t_1arm_adp.len()].into_boxed_slice(),
            });
        }

        // 2 Normal molecules (`qh = 21, 22`) that PASS 2-arm crossing on Side 1, while their
        // Side-2 mate/SA segment (`n_side2_1arm`) scores `Alt` and FAILS 2-arm crossing on Side 2:
        for qh in [21u64, 22u64] {
            n_frags1.insert(qh, mk_sr_obs(false));
            n_frags2.insert(qh, mk_sr_obs(true));
            ret1.push(RetainedJunctionRead {
                qname_hash: qh,
                is_tumor: false,
                is_rev: false,
                is_supplementary: false,
                mapq: 60,
                aln_start: Pos1(42),
                aln_end: Pos1(101),
                clip_on_expected_side: 72,
                sa_matched: true,
                seq: true_2arm.clone().into_boxed_slice(),
                qual_ascii: vec![b'F'; true_2arm.len()].into_boxed_slice(),
            });
            ret2.push(RetainedJunctionRead {
                qname_hash: qh,
                is_tumor: false,
                is_rev: true,
                is_supplementary: true,
                mapq: 60,
                aln_start: Pos1(101),
                aln_end: Pos1(190),
                clip_on_expected_side: 46,
                sa_matched: true,
                seq: n_side2_1arm.clone().into_boxed_slice(),
                qual_ascii: vec![b'F'; n_side2_1arm.len()].into_boxed_slice(),
            });
        }

        let mut consensus_tail = ins_12.to_vec();
        consensus_tail.extend_from_slice(&HG008_SV54_CHR11_201[100..160]);
        let side1 = SideWindowEvidence {
            refined_pos: Pos1(101),
            ref_seq: HG008_SV54_CHR6_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail,
            tumor_frags: t_frags1,
            normal_frags: n_frags1,
            tumor_pileup_obs: mk_wt(30, 10_000),
            normal_pileup_obs: mk_wt(30, 20_000),
            retained_reads: ret1,
        };
        let side2 = SideWindowEvidence {
            refined_pos: Pos1(101),
            ref_seq: HG008_SV54_CHR11_201.to_vec(),
            ref_start: Pos1(1),
            consensus_tail: Vec::new(),
            tumor_frags: BTreeMap::new(),
            normal_frags: n_frags2,
            tumor_pileup_obs: mk_wt(30, 30_000),
            normal_pileup_obs: mk_wt(30, 40_000),
            retained_reads: ret2,
        };
        let cand = BndClusterCandidate {
            tid1: 5,
            bp1_est: Pos1(101),
            tid2: 10,
            bp2_est: Pos1(101),
            orient: BndOrientation::PlusMinus,
            tumor_sr: 6, // 3 genuine + 3 rejected 1-arm SA molecules from Pass 1!
            tumor_dp: 0,
            normal_sr: 2,
            normal_dp: 0,
            mean_mapq1: 60.0,
            mean_mapq2: 60.0,
            bp1_in_bed: true,
            bp2_in_bed: true,
        };
        let cfg = Config {
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let ev = evaluate_and_build_bnd_event(
            &cand,
            "chr6",
            "chr11",
            &side1,
            &side2,
            &BTreeMap::new(),
            true,
            true,
            &cfg,
        )
        .expect("verified 2-arm BND event must build");
        assert_eq!(
            ev.bp1.normal_sr, 2,
            "Side-2 failed Normal segment must not clobber Side-1 verified Normal SR veto"
        );
        assert_eq!(ev.status, "Germline");
        assert_eq!(
            ev.bp1.sr, 3,
            "rejected 1-arm Tumor SA reads must drop has_sr and must not resurrect via cand.tumor_sr"
        );
        assert_eq!(ev.bp1.vd, 3);
    }

    /// Real-data provenance (`C03-D1_HG008_T_195x.cram` `SV_99` `chr12:7,380,776` `216 bp` `INS:ME`
    /// against verbatim `GRCh38_GIABv3.fasta` `chr12:7,380,750`=`T`, `chr12:7,380,776`=`G`,
    /// `chr12:7,380,830`=`T`, and `chr22:28,670,110..28,670,285`=`A..T` `175 bp` inward donor span):
    /// Verifies `collapse_templated_mei_shadow_bnds` anchors focal windowing on `first_precise_pos`
    /// rather than an upstream `IMPRECISE` flank shadow (`P - 26` + `P + 54` = `80 bp > 64 bp` total,
    /// each `<= 64 bp` from `P`), recovering `VD=22 (14,8), SPLITREAD=6, SPANPAIR=16, SVLEN=175`,
    /// scoping `best_right`/`best_left` strictly to `pair_within_focal_tol(p, &ap)`, and rejecting
    /// unpaired `84 bp` `IMPRECISE`-`IMPRECISE` shadows.
    #[test]
    fn m_tsd_recovers_sv99_across_upstream_imprecise_shadow_and_rejects_84bp_imprecise_pairs() {
        let cfg = Config {
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let mk_side = |tid: u32,
                       chr: &str,
                       pos: u32,
                       ref_base: u8,
                       orient: BndOrientation,
                       dp: u32,
                       ref_fwd: u32,
                       ref_rev: u32,
                       alt_fwd: u32,
                       alt_rev: u32,
                       sr: u32,
                       sp: u32,
                       mq: f64,
                       ndp: u32,
                       nref_fwd: u32,
                       nref_rev: u32| PendingBndSide {
            tid,
            chrom: chr.to_string(),
            pos: Pos1(pos),
            ref_base,
            alt: String::from_utf8(vec![ref_base]).expect("ASCII base"),
            orient,
            offtarget_mate: false,
            dp,
            vd: alt_fwd + alt_rev,
            ref_fwd,
            ref_rev,
            alt_fwd,
            alt_rev,
            mean_qual: 33.0,
            mean_mapq: mq,
            sr,
            sp,
            normal_dp: ndp,
            normal_vd: 0,
            normal_ref_fwd: nref_fwd,
            normal_ref_rev: nref_rev,
            normal_alt_fwd: 0,
            normal_alt_rev: 0,
            normal_mean_qual: 0.0,
            normal_mean_mapq: 0.0,
            normal_sr: 0,
            normal_sp: 0,
            qual: 147.0,
            plat_stats: None,
        };

        let mut events = vec![
            // 1. `C03-D1 SV_99` (`chr12`, `tid = 11`):
            // (a) Upstream `IMPRECISE` flank shadow at `P - 26 = 7,380,750` (`GRCh38` base `T`, `VD = 4`, low-MQ partner):
            PendingBndEvent {
                bp1: mk_side(
                    11,
                    "chr12",
                    7_380_750,
                    b'T',
                    BndOrientation::PlusMinus,
                    118,
                    46,
                    55,
                    4,
                    0,
                    0,
                    4,
                    57.0,
                    185,
                    85,
                    100,
                ),
                bp2: mk_side(
                    22,
                    "chrX",
                    95_810_797,
                    b'G',
                    BndOrientation::MinusPlus,
                    60,
                    28,
                    28,
                    4,
                    0,
                    0,
                    4,
                    2.0,
                    60,
                    30,
                    30,
                ),
                imprecise: true,
                tumor_dp_mols: 4,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // (b) `PRECISE` `R`-clip anchor at `P = 7,380,776` (`GRCh38` base `G`, `VD = 14 (14,0)`, `SR = 6`, `SP = 8`, `DP = 120`)
            //     -> inward `chr22:28,670,110` (`GRCh38` base `A`, `MinusPlus` = L-clipped `d_lo`):
            PendingBndEvent {
                bp1: mk_side(
                    11,
                    "chr12",
                    7_380_776,
                    b'G',
                    BndOrientation::PlusMinus,
                    120,
                    47,
                    56,
                    14,
                    0,
                    6,
                    8,
                    57.0,
                    185,
                    85,
                    100,
                ),
                bp2: mk_side(
                    21,
                    "chr22",
                    28_670_110,
                    b'A',
                    BndOrientation::MinusPlus,
                    90,
                    38,
                    38,
                    14,
                    0,
                    6,
                    8,
                    4.0,
                    90,
                    45,
                    45,
                ),
                imprecise: false,
                tumor_dp_mols: 8,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // (c) Downstream `IMPRECISE` `L`-clip partner at `P + 54 = 7,380,830` (`GRCh38` base `T`, `VD = 8 (0,8)`, `SR = 0`, `SP = 8`)
            //     -> inward `chr22:28,670,285` (`GRCh38` base `T`, `PlusMinus` = R-clipped `d_hi`, `175 bp` span):
            PendingBndEvent {
                bp1: mk_side(
                    11,
                    "chr12",
                    7_380_830,
                    b'T',
                    BndOrientation::MinusPlus,
                    158,
                    82,
                    68,
                    0,
                    8,
                    0,
                    8,
                    60.0,
                    203,
                    103,
                    100,
                ),
                bp2: mk_side(
                    21,
                    "chr22",
                    28_670_285,
                    b'T',
                    BndOrientation::PlusMinus,
                    90,
                    41,
                    41,
                    0,
                    8,
                    0,
                    8,
                    4.0,
                    90,
                    45,
                    45,
                ),
                imprecise: true,
                tumor_dp_mols: 8,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // 2. NEGATIVE CONTROL A: Standalone `84 bp` `IMPRECISE`-`IMPRECISE` pair on `chr18`
            //    (`28,482,500` and `28,482,584`, inward `175 bp` `chr22` span, `84 > 64 bp`) -> MUST NOT collapse!
            PendingBndEvent {
                bp1: mk_side(
                    17,
                    "chr18",
                    28_482_500,
                    b'G',
                    BndOrientation::PlusMinus,
                    100,
                    45,
                    45,
                    10,
                    0,
                    0,
                    10,
                    58.0,
                    100,
                    50,
                    50,
                ),
                bp2: mk_side(
                    21,
                    "chr22",
                    28_670_115,
                    b'A',
                    BndOrientation::MinusPlus,
                    90,
                    40,
                    40,
                    10,
                    0,
                    0,
                    10,
                    35.0,
                    90,
                    45,
                    45,
                ),
                imprecise: true,
                tumor_dp_mols: 10,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(
                    17,
                    "chr18",
                    28_482_584,
                    b'C',
                    BndOrientation::MinusPlus,
                    100,
                    46,
                    46,
                    0,
                    8,
                    0,
                    8,
                    58.0,
                    100,
                    50,
                    50,
                ),
                bp2: mk_side(
                    21,
                    "chr22",
                    28_670_290,
                    b'T',
                    BndOrientation::PlusMinus,
                    90,
                    41,
                    41,
                    0,
                    8,
                    0,
                    8,
                    35.0,
                    90,
                    45,
                    45,
                ),
                imprecise: true,
                tumor_dp_mols: 8,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // 3. NEGATIVE CONTROL B: `84 bp` `IMPRECISE`-`IMPRECISE` pair on `chr20` (`10,000,000` and `10,000,084`)
            //    bridged into the same window by an unrelated middle `PRECISE` BND at `10,000,030` (`chr6`) -> MUST NOT collapse!
            PendingBndEvent {
                bp1: mk_side(
                    19,
                    "chr20",
                    10_000_000,
                    b'T',
                    BndOrientation::PlusMinus,
                    100,
                    45,
                    45,
                    9,
                    0,
                    0,
                    9,
                    59.0,
                    100,
                    50,
                    50,
                ),
                bp2: mk_side(
                    21,
                    "chr22",
                    28_670_120,
                    b'G',
                    BndOrientation::MinusPlus,
                    90,
                    40,
                    40,
                    9,
                    0,
                    0,
                    9,
                    35.0,
                    90,
                    45,
                    45,
                ),
                imprecise: true,
                tumor_dp_mols: 9,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(
                    5,
                    "chr6",
                    31_000_100,
                    b'C',
                    BndOrientation::MinusPlus,
                    100,
                    44,
                    44,
                    12,
                    0,
                    12,
                    0,
                    60.0,
                    100,
                    50,
                    50,
                ),
                bp2: mk_side(
                    19,
                    "chr20",
                    10_000_030,
                    b'G',
                    BndOrientation::PlusMinus,
                    100,
                    44,
                    44,
                    12,
                    0,
                    12,
                    0,
                    60.0,
                    100,
                    50,
                    50,
                ),
                imprecise: false,
                tumor_dp_mols: 0,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(
                    19,
                    "chr20",
                    10_000_084,
                    b'A',
                    BndOrientation::MinusPlus,
                    100,
                    45,
                    45,
                    0,
                    9,
                    0,
                    9,
                    59.0,
                    100,
                    50,
                    50,
                ),
                bp2: mk_side(
                    21,
                    "chr22",
                    28_670_295,
                    b'A',
                    BndOrientation::PlusMinus,
                    90,
                    40,
                    40,
                    0,
                    9,
                    0,
                    9,
                    35.0,
                    90,
                    45,
                    45,
                ),
                imprecise: true,
                tumor_dp_mols: 9,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            // 4. `best_right`/`best_left` `pair_within_focal_tol(p, &ap)` guard (`chr14`, `tid = 13`):
            //    `chr1:90,100,000 <-> chr14:58,754,053` (`PRECISE`) is collapsed on `chr1` (`tid = 0`, via 3-arm M-FAN)
            //    before `chr14` runs; on `chr14`, `58,754,053` bridges `58,754,000` (`IMPRECISE` `L`-clip `VD=50`)
            //    with the true `M-TSD` pair `58,754,068` (`PRECISE` `R`-clip `VD=11`) + `58,754,078` (`PRECISE` `L`-clip `VD=13`).
            //    `58,754,000` is `68 bp > 64 bp` from `ap = 58,754,068` and MUST NOT inflate `best_left`!
            PendingBndEvent {
                bp1: mk_side(
                    0,
                    "chr1",
                    90_100_000,
                    b'A',
                    BndOrientation::PlusMinus,
                    90,
                    38,
                    38,
                    14,
                    0,
                    14,
                    0,
                    60.0,
                    90,
                    45,
                    45,
                ),
                bp2: mk_side(
                    13,
                    "chr14",
                    58_754_053,
                    b'G',
                    BndOrientation::MinusPlus,
                    90,
                    38,
                    38,
                    14,
                    0,
                    14,
                    0,
                    60.0,
                    90,
                    45,
                    45,
                ),
                imprecise: false,
                tumor_dp_mols: 0,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(
                    0,
                    "chr1",
                    90_100_006,
                    b'T',
                    BndOrientation::MinusPlus,
                    90,
                    38,
                    38,
                    0,
                    12,
                    12,
                    0,
                    60.0,
                    90,
                    45,
                    45,
                ),
                bp2: mk_side(
                    1,
                    "chr2",
                    50_000_100,
                    b'C',
                    BndOrientation::PlusMinus,
                    90,
                    38,
                    38,
                    0,
                    12,
                    12,
                    0,
                    5.0,
                    90,
                    45,
                    45,
                ),
                imprecise: false,
                tumor_dp_mols: 0,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(
                    0,
                    "chr1",
                    90_100_010,
                    b'G',
                    BndOrientation::MinusPlus,
                    90,
                    38,
                    38,
                    0,
                    10,
                    10,
                    0,
                    60.0,
                    90,
                    45,
                    45,
                ),
                bp2: mk_side(
                    2,
                    "chr3",
                    60_000_100,
                    b'A',
                    BndOrientation::PlusMinus,
                    90,
                    38,
                    38,
                    0,
                    10,
                    10,
                    0,
                    5.0,
                    90,
                    45,
                    45,
                ),
                imprecise: false,
                tumor_dp_mols: 0,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(
                    4,
                    "chr5",
                    120_200_000,
                    b'C',
                    BndOrientation::PlusMinus,
                    100,
                    25,
                    25,
                    0,
                    50,
                    0,
                    50,
                    40.0,
                    90,
                    45,
                    45,
                ),
                bp2: mk_side(
                    13,
                    "chr14",
                    58_754_000,
                    b'T',
                    BndOrientation::MinusPlus,
                    100,
                    25,
                    25,
                    0,
                    50,
                    0,
                    50,
                    60.0,
                    90,
                    45,
                    45,
                ),
                imprecise: true,
                tumor_dp_mols: 50,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(
                    13,
                    "chr14",
                    58_754_068,
                    b'C',
                    BndOrientation::PlusMinus,
                    90,
                    35,
                    35,
                    11,
                    0,
                    11,
                    0,
                    60.0,
                    90,
                    45,
                    45,
                ),
                bp2: mk_side(
                    15,
                    "chr16",
                    10_000_100,
                    b'A',
                    BndOrientation::MinusPlus,
                    90,
                    35,
                    35,
                    11,
                    0,
                    11,
                    0,
                    5.0,
                    90,
                    45,
                    45,
                ),
                imprecise: false,
                tumor_dp_mols: 0,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
            PendingBndEvent {
                bp1: mk_side(
                    13,
                    "chr14",
                    58_754_078,
                    b'A',
                    BndOrientation::MinusPlus,
                    90,
                    35,
                    35,
                    0,
                    13,
                    13,
                    0,
                    60.0,
                    90,
                    45,
                    45,
                ),
                bp2: mk_side(
                    15,
                    "chr16",
                    10_000_275,
                    b'T',
                    BndOrientation::PlusMinus,
                    90,
                    35,
                    35,
                    0,
                    13,
                    13,
                    0,
                    5.0,
                    90,
                    45,
                    45,
                ),
                imprecise: false,
                tumor_dp_mols: 0,
                filter: "PASS".to_string(),
                status: "StrongSomatic".to_string(),
            },
        ];

        let mut polya_marks = BTreeSet::new();
        polya_marks.insert(SomaticPolyATsdMark {
            tid: 0,
            pos: Pos1(90_100_010),
            clip_is_right: false,
        });

        let empty_graph = GlobalSvGraph::new();
        let mei_ins = collapse_templated_mei_shadow_bnds(
            &empty_graph,
            &mut events,
            &polya_marks,
            &BTreeMap::new(),
            &BTreeMap::new(),
            true,
            true,
            &ContigTable::new(),
            None,
            &cfg,
        );

        // `SV_99` on `chr12:7,380,776` MUST recover full `VD=22 (14,8), SR=6, SP=16, SVLEN=175, DP=172`:
        let sv99 = mei_ins
            .iter()
            .find(|i| i.chrom == "chr12")
            .expect("SV_99 chr12:7380776 M-TSD <INS>");
        assert_eq!(sv99.pos, Pos1(7_380_776));
        assert_eq!(sv99.ref_allele, b"G");
        assert_eq!(sv99.alt_allele, b"<INS>");
        assert_eq!(sv99.vd, 22);
        assert_eq!((sv99.alt_fwd, sv99.alt_rev), (14, 8));
        assert_eq!(sv99.sr, 6);
        assert_eq!(sv99.sp, 16);
        assert_eq!(sv99.sv_len, 175);
        assert_eq!(sv99.dp, 172);
        assert_eq!(sv99.normal_dp, 203);
        assert_eq!(sv99.status, "StrongSomatic");
        assert_eq!(sv99.filter, "PASS");
        assert!(
            events
                .iter()
                .all(|e| e.bp1.chrom != "chr12" && e.bp2.chrom != "chr12"),
            "all 3 SV_99 shadow BNDs (P-26, P, P+54) must be suppressed"
        );

        // `chr14:58,754,068` MUST aggregate only `11 + 13 = 24` (excluding `68 bp`-distant `58,754,000` `VD=50`):
        let chr14_ins = mei_ins
            .iter()
            .find(|i| i.chrom == "chr14")
            .expect("chr14:58754068 M-TSD <INS>");
        assert_eq!(chr14_ins.pos, Pos1(58_754_068));
        assert_eq!(chr14_ins.vd, 24);
        assert_eq!(chr14_ins.sv_len, 175);

        // Neither `chr18` nor `chr20` `84 bp` `IMPRECISE`-`IMPRECISE` shadows may collapse into `<INS>`:
        assert!(
            mei_ins
                .iter()
                .all(|i| i.chrom != "chr18" && i.chrom != "chr20"),
            "unpaired 84 bp IMPRECISE-IMPRECISE shadows must never collapse into <INS>"
        );
        assert_eq!(
            events.iter().filter(|e| e.bp1.chrom == "chr18").count(),
            2,
            "both standalone 84 bp IMPRECISE BNDs on chr18 must survive"
        );
        assert_eq!(
            events
                .iter()
                .filter(|e| e.bp1.chrom == "chr20" || e.bp2.chrom == "chr20")
                .count(),
            3,
            "all 3 chr20 BNDs (84 bp IMPRECISE pair + unrelated middle PRECISE BND) must survive"
        );
    }

    #[test]
    fn dynamic_pass2_flank_scales_for_long_inserts_while_crai_sink_span_stays_pinned_1201() {
        assert_eq!(CRAI_SINK_REF_SPAN_BP, 1_201);
        assert_eq!(dynamic_pass2_window_flank_bp(500), 600);
        assert_eq!(dynamic_pass2_window_flank_bp(1_000), 600);
        assert_eq!(dynamic_pass2_window_flank_bp(1_200), 600);
        assert_eq!(dynamic_pass2_window_flank_bp(2_000), 1_000);
        assert_eq!(dynamic_pass2_window_flank_bp(10_000), 1_500);

        assert_eq!(dynamic_max_oea_window_span_bp(600), 2_400);
        assert_eq!(dynamic_max_oea_window_span_bp(1_500), 4_200);
    }

    /// Real-data provenance (`AGENTS.md §0c`):
    /// - `HG002.GRCh38.2x250.bam` + `GRCh38_GIABv3.fasta`:
    ///   - FP `chr1:1134010` (`QUAL=23.9, VD=10, RD=43, AF=0.1887`, post-Alu-poly-A phasing collapse)
    ///   - Het TP `chr9:79122682` (`unrounded mean_qual=27.9787, VD=6, RD=29, AF=0.1714`)
    ///   - `VRBND_20` (`chr1:3643808`, `SR=0, SP=7, MQ=70`)
    ///   - `VRBND_8245` (`chr5:99504185`, `SR=15, MQ=25.4/70.0`)
    /// - `C03-D1_HG008_T_195x.cram`: `VRBND_46` (`SR=50, SP=17`) and `VRBND_91` (`SR=30, SP=1`).
    #[test]
    fn pr5_pillar3_oea_and_single_sample_pe_bnd_filters_and_window_cache_determinism() {
        // 1. Pillar 3b single-sample PE PASS BND boundary matrix:
        let mk_bnd = |id: &str, mq1: f64, mq2: f64, sr: u32, sp: u32, filter: &str| {
            let side = |chrom: &str, tid: u32, pos: u32, mq: f64| PendingBndSide {
                tid,
                chrom: chrom.to_string(),
                pos: Pos1(pos),
                ref_base: b'C',
                alt: "C[chr1:3644205[".to_string(),
                orient: BndOrientation::PlusMinus,
                offtarget_mate: false,
                dp: 30,
                vd: sr + sp,
                ref_fwd: 10,
                ref_rev: 10,
                alt_fwd: sr + sp,
                alt_rev: 0,
                mean_qual: 35.0,
                mean_mapq: mq,
                sr,
                sp,
                normal_dp: 0,
                normal_vd: 0,
                normal_ref_fwd: 0,
                normal_ref_rev: 0,
                normal_alt_fwd: 0,
                normal_alt_rev: 0,
                normal_mean_qual: 0.0,
                normal_mean_mapq: 0.0,
                normal_sr: 0,
                normal_sp: 0,
                qual: 35.0,
                plat_stats: None,
            };
            PendingBndEvent {
                bp1: side("chr1", 0, 3_643_808, mq1),
                bp2: side(id, 0, 3_644_205, mq2),
                imprecise: sr == 0,
                tumor_dp_mols: sp,
                filter: filter.to_string(),
                status: String::new(),
            }
        };
        let mut events = vec![
            mk_bnd("drop_sr4_mq34", 34.9, 70.0, 4, 2, "PASS"),
            mk_bnd("keep_sr4_mq35", 35.0, 60.0, 4, 2, "PASS"),
            mk_bnd("drop_sr1_mq39", 39.9, 60.0, 1, 5, "PASS"),
            mk_bnd("keep_sr1_mq40", 40.0, 60.0, 1, 5, "PASS"),
            mk_bnd("drop_sr0_sp5", 70.0, 70.0, 0, 5, "PASS"),
            mk_bnd("keep_vrbnd20_sr0_sp7", 70.0, 70.0, 0, 7, "PASS"),
            mk_bnd("keep_vrbnd8245_sr15_mq25", 25.4, 70.0, 15, 0, "PASS"),
            mk_bnd("keep_non_pass", 20.0, 70.0, 0, 3, "Q30"),
            mk_bnd("drop_nan_mq", f64::NAN, 70.0, 2, 0, "PASS"),
        ];
        // Somatic & single-end exemptions preserve all 9 events.
        let mut somatic_copy = events.clone();
        suppress_single_sample_pe_low_conf_bnds(&mut somatic_copy, true, true);
        assert_eq!(somatic_copy.len(), 9);
        let mut se_copy = events.clone();
        suppress_single_sample_pe_low_conf_bnds(&mut se_copy, false, false);
        assert_eq!(se_copy.len(), 9);

        suppress_single_sample_pe_low_conf_bnds(&mut events, false, true);
        let kept: Vec<&str> = events.iter().map(|e| e.bp2.chrom.as_str()).collect();
        assert_eq!(
            kept,
            vec![
                "keep_sr4_mq35",
                "keep_sr1_mq40",
                "keep_vrbnd20_sr0_sp7",
                "keep_vrbnd8245_sr15_mq25",
                "keep_non_pass",
            ]
        );

        // 2. Pillar 3a OEA 4,097 phasing-collapse / low-AF threshold checks (via production helper):
        assert!(reject_unbridged_oea_candidate(
            43,
            23.9,
            10.0 / 53.0,
            10,
            false
        )); // HG002 FP chr1:1134010
        assert!(!reject_unbridged_oea_candidate(
            29,
            27.9787,
            6.0 / 35.0,
            6,
            false
        )); // HG002 het TP chr9:79122682
        assert!(!reject_unbridged_oea_candidate(0, 24.1, 1.0, 5, false)); // HG002 hom TP chr8:21043489
        assert!(reject_unbridged_oea_candidate(40, 31.0, 0.10, 5, false)); // single low-AF low-VD
        assert!(!reject_unbridged_oea_candidate(40, 31.0, 0.10, 5, true)); // somatic exempt from single low-AF
        assert!(reject_unbridged_oea_candidate(10, f64::NAN, 0.5, 6, false)); // NaN qual rejected

        // 3. `Pass2WindowCache` + `-th 1 == -th 4` byte-identical Wave A/B on real HG008 reads:
        let dir = tempfile::tempdir().unwrap();
        let contigs_raw: &[(&'static str, &[u8])] =
            &[("chr1", HG008_SV1_CHR1_201), ("chr5", HG008_SV1_CHR5_201)];
        let fa_path = dir.path().join("hg008_par.fa");
        write_fasta_and_fai(&fa_path, contigs_raw);
        let t_bam = dir.path().join("hg008_par_t.bam");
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
        let sr3 = TestReadSpec {
            qname: "A00433:815:HM22JDSX7:2:1367:14425:29983",
            flags: 129,
            rname: Some("chr1"),
            pos1: Some(100),
            mapq: Some(60),
            cigar: "66S85M",
            rnext: Some("chr5"),
            pnext1: Some(36),
            tlen: 0,
            seq: b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA",
            qual: b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            sa: Some("chr5,36,+,66M85S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        let sr4 = TestReadSpec {
            qname: "A00900:594:HJVHNDSX7:1:1106:20491:3475",
            flags: 129,
            rname: Some("chr1"),
            pos1: Some(100),
            mapq: Some(60),
            cigar: "66S85M",
            rnext: Some("chr5"),
            pnext1: Some(36),
            tlen: 0,
            seq: b"ACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGG",
            qual: b"FFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:F:FF:FFFF:FFF:F,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFF:F,FFF:F:FF:FFF:F",
            sa: Some("chr5,36,+,66M85S,60,0;".to_string()),
            mc: Some("151M"),
            mq: None,
        };
        let tumor_reads = vec![sr1, sr2, sr3, sr4];
        write_indexed_bam(&t_bam, contigs_raw, tumor_reads.clone());
        let n_bam = dir.path().join("hg008_par_n.bam");
        write_indexed_bam(&n_bam, contigs_raw, Vec::new());

        let contig_table = contig_table_from_slice(&[
            ("chr1".to_string(), HG008_SV1_CHR1_201.len() as u32),
            ("chr5".to_string(), HG008_SV1_CHR5_201.len() as u32),
        ]);
        let tid_of = |c: &str| match c {
            "chr1" => Some(0),
            "chr5" => Some(1),
            _ => None,
        };
        let mut graph = GlobalSvGraph::new();
        for (tid, &(cn, cs)) in contigs_raw.iter().enumerate() {
            let mut sk = TileSvSketch::new(tid as u32, Pos1(1), Pos1(cs.len() as u32));
            for r in &tumor_reads {
                if r.rname == Some(cn) {
                    sk.observe_record(&r.to_sam_record(), true, false, false, tid_of);
                }
            }
            graph.merge_tile_sketch(sk);
        }

        // `Pass2WindowCache` with `chr_len == 0` guard + LRU hit + `include_placed_oea` key separation:
        let sink_cfg = SinkGuardConfig::default();
        let cfg1 = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            threads: 1,
            ..Config::default()
        };
        let mut cache = Pass2WindowCache::new(4, MAX_PASS2_RETAINED_READ_BYTES);
        let mut c1 = 0usize;
        let _ = stream_window_records_cached(
            t_bam.to_str().unwrap(),
            false,
            "chr1",
            0, // chr_len == 0 must not collapse slab_end to 0!
            Pos1(1),
            Pos1(201),
            Pos1(101),
            64,
            false,
            MAX_PASS2_SCAN_READS,
            &sink_cfg,
            &cfg1,
            None,
            Some(&mut cache),
            |_, _, _| c1 += 1,
        )
        .unwrap();
        assert_eq!(c1, 4);
        assert_eq!(cache.entries.len(), 1);
        let mut c2 = 0usize;
        let _ = stream_window_records_cached(
            t_bam.to_str().unwrap(),
            false,
            "chr1",
            0,
            Pos1(1),
            Pos1(201),
            Pos1(101),
            64,
            false,
            MAX_PASS2_SCAN_READS,
            &sink_cfg,
            &cfg1,
            None,
            Some(&mut cache),
            |_, _, _| c2 += 1,
        )
        .unwrap();
        assert_eq!(c2, 4);
        // Different `include_placed_oea` creates distinct cache key!
        let mut c3 = 0usize;
        let _ = stream_window_records_cached(
            t_bam.to_str().unwrap(),
            false,
            "chr1",
            0,
            Pos1(1),
            Pos1(201),
            Pos1(101),
            64,
            true,
            MAX_PASS2_SCAN_READS,
            &sink_cfg,
            &cfg1,
            None,
            Some(&mut cache),
            |_, _, _| c3 += 1,
        )
        .unwrap();
        assert_eq!(c3, 4);
        assert_eq!(cache.entries.len(), 2);

        // Pass 1 `single_bam_trips_crai_sink` stays CRAM-only (returns `false` for `.bam`).
        assert!(!single_bam_trips_crai_sink(
            &t_bam,
            "chr1",
            Pos1(1),
            Pos1(201),
            &sink_cfg,
            &cfg1
        ));

        assert!(
            graph
                .finalize_clusters_with_mode(&BTreeMap::new(), true)
                .len()
                >= 2,
            "expected >= 2 distinct candidates on tid1->tid2 so -th 4 executes chunk.len() > 1"
        );
        let cfg4 = Config {
            threads: 4,
            ..cfg1.clone()
        };
        let mut r1 = Reference::new();
        let mut r4 = Reference::new();
        let out1 = run_pass2_somatic(
            &graph,
            t_bam.to_str().unwrap(),
            n_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut r1,
            &cfg1,
        )
        .unwrap();
        let out4 = run_pass2_somatic(
            &graph,
            t_bam.to_str().unwrap(),
            n_bam.to_str().unwrap(),
            &contig_table,
            &BTreeMap::new(),
            &BTreeMap::new(),
            &mut r4,
            &cfg4,
        )
        .unwrap();
        assert_eq!(
            out1, out4,
            "-th 1 and -th 4 Pass 2 output must be identical"
        );
    }

    #[test]
    fn gap_b_validate_pass2_streamed_record_respects_reject_dup() {
        let mut mapped_dup = SamRecord::new();
        mapped_dup.flags = 99 | SAM_FLAG_DUP;
        mapped_dup.alignment_start = Some(Pos1(100));
        mapped_dup.sequence = b"ACGTACGTAC".to_vec();
        mapped_dup.quality_scores = vec![30; 10];
        assert_eq!(
            validate_pass2_streamed_record(&mapped_dup, false, true),
            None
        );
        assert_eq!(
            validate_pass2_streamed_record(&mapped_dup, false, false),
            Some(Pos1(100))
        );

        let mut oea_dup = mapped_dup;
        oea_dup.flags = 0x0001 | 0x0004 | 0x0040 | SAM_FLAG_DUP;
        assert_eq!(validate_pass2_streamed_record(&oea_dup, true, true), None);
        assert_eq!(
            validate_pass2_streamed_record(&oea_dup, true, false),
            Some(Pos1(100))
        );
        assert_eq!(validate_pass2_streamed_record(&oea_dup, false, false), None);
    }

    /// Real-data provenance: interval-geometry & Rule `M-RMSK` unit test modeled on `GRCh38`
    /// RepeatMasker retrotransposon classes (`LINE`/`LINE/L1`/`SINE/Alu`) and `HG008` inter-chr
    /// MEI shadow vs reciprocal-translocation geometry (note: empirical `--sv=full` activation
    /// across `HG002`/`HG008` dev slices showed zero `M-RMSK` collapses; full WGS check runs in
    /// Phase 4 certification).
    #[test]
    fn rule_m_rmsk_collapses_dispersed_same_class_and_preserves_reciprocal_and_cross_family() {
        let dir = tempfile::tempdir().unwrap();
        let line_bed = dir.path().join("GRCh38_ucsc_rmsk_LINE.bed");
        let sine_bed = dir.path().join("GRCh38_ucsc_rmsk_SINE.bed");
        std::fs::write(&line_bed, "chr4\t4900\t6000\nchr12\t1900\t3000\n").unwrap();
        std::fs::write(&sine_bed, "chr12\t8900\t9900\n").unwrap();

        let tracks = crate::sv_tracks::SvTracks::load(
            None,
            None,
            &[
                line_bed.to_str().unwrap().to_string(),
                sine_bed.to_str().unwrap().to_string(),
            ],
            None,
            true,
        )
        .unwrap();

        let mut contigs = ContigTable::new();
        contigs.insert(0, ("chr10".to_string(), 100_000));
        contigs.insert(1, ("chr4".to_string(), 100_000));
        contigs.insert(2, ("chr12".to_string(), 100_000));

        let mk_side = |tid: u32, chr: &str, pos: u32, orient: BndOrientation| PendingBndSide {
            tid,
            chrom: chr.to_string(),
            pos: Pos1(pos),
            ref_base: b'A',
            alt: "A".to_string(),
            orient,
            offtarget_mate: false,
            dp: 60,
            vd: 8,
            ref_fwd: 26,
            ref_rev: 26,
            alt_fwd: 4,
            alt_rev: 4,
            mean_qual: 36.0,
            mean_mapq: 60.0,
            sr: 8,
            sp: 0,
            normal_dp: 50,
            normal_vd: 0,
            normal_ref_fwd: 25,
            normal_ref_rev: 25,
            normal_alt_fwd: 0,
            normal_alt_rev: 0,
            normal_mean_qual: 0.0,
            normal_mean_mapq: 0.0,
            normal_sr: 0,
            normal_sp: 0,
            qual: 120.0,
            plat_stats: None,
        };
        let mk_ev = |s1: PendingBndSide, s2: PendingBndSide| PendingBndEvent {
            bp1: s1,
            bp2: s2,
            imprecise: false,
            tumor_dp_mols: 0,
            filter: "PASS".to_string(),
            status: "StrongSomatic".to_string(),
        };
        let cfg = Config {
            sv_mode: SvMode::Full,
            compat: COMPAT_OFF,
            ..Config::default()
        };
        let empty_graph = GlobalSvGraph::new();
        let empty_polya = BTreeSet::new();

        // 1. Dispersed same-class LINE donors on chr4 and chr12 -> collapse to <INS> with rmsk_class="LINE".
        let mut dispersed = vec![
            mk_ev(
                mk_side(0, "chr10", 50_000, BndOrientation::PlusPlus),
                mk_side(1, "chr4", 5_000, BndOrientation::PlusPlus),
            ),
            mk_ev(
                mk_side(0, "chr10", 50_005, BndOrientation::MinusMinus),
                mk_side(2, "chr12", 2_000, BndOrientation::MinusMinus),
            ),
        ];
        let ins = collapse_templated_mei_shadow_bnds(
            &empty_graph,
            &mut dispersed,
            &empty_polya,
            &BTreeMap::new(),
            &BTreeMap::new(),
            true,
            true,
            &contigs,
            Some(&tracks),
            &cfg,
        );
        assert_eq!(ins.len(), 1);
        assert_eq!(ins[0].rmsk_class.as_deref(), Some("LINE"));
        assert!(dispersed.is_empty());

        // 2. Balanced reciprocal translocation (same donor chr4:5000 / 5001 inside LINE) -> preserved as BNDs.
        let mut reciprocal = vec![
            mk_ev(
                mk_side(0, "chr10", 50_000, BndOrientation::PlusPlus),
                mk_side(1, "chr4", 5_000, BndOrientation::PlusPlus),
            ),
            mk_ev(
                mk_side(0, "chr10", 50_001, BndOrientation::MinusMinus),
                mk_side(1, "chr4", 5_001, BndOrientation::MinusMinus),
            ),
        ];
        let ins_recip = collapse_templated_mei_shadow_bnds(
            &empty_graph,
            &mut reciprocal,
            &empty_polya,
            &BTreeMap::new(),
            &BTreeMap::new(),
            true,
            true,
            &contigs,
            Some(&tracks),
            &cfg,
        );
        assert!(
            ins_recip.is_empty(),
            "reciprocal translocation must NOT collapse"
        );
        assert_eq!(reciprocal.len(), 2);

        // 3. Cross-family donors (chr4 LINE + chr12 SINE) -> preserved as BNDs.
        let mut cross_fam = vec![
            mk_ev(
                mk_side(0, "chr10", 50_000, BndOrientation::PlusPlus),
                mk_side(1, "chr4", 5_000, BndOrientation::PlusPlus),
            ),
            mk_ev(
                mk_side(0, "chr10", 50_005, BndOrientation::MinusMinus),
                mk_side(2, "chr12", 9_000, BndOrientation::MinusMinus),
            ),
        ];
        let ins_cross = collapse_templated_mei_shadow_bnds(
            &empty_graph,
            &mut cross_fam,
            &empty_polya,
            &BTreeMap::new(),
            &BTreeMap::new(),
            true,
            true,
            &contigs,
            Some(&tracks),
            &cfg,
        );
        assert!(
            ins_cross.is_empty(),
            "cross-family LINE+SINE must NOT collapse"
        );
        assert_eq!(cross_fam.len(), 2);

        // 4. Same-chr 20 kbp donor deletion inside LINE -> preserved as BNDs (unbalanced translocation guard).
        let same_chr_bed = dir.path().join("rmsk_LINE_samechr.bed");
        std::fs::write(&same_chr_bed, "chr4\t4900\t6000\nchr4\t24900\t26000\n").unwrap();
        let sc_tracks = crate::sv_tracks::SvTracks::load(
            None,
            None,
            &[same_chr_bed.to_str().unwrap().to_string()],
            None,
            true,
        )
        .unwrap();
        let mut same_chr_del = vec![
            mk_ev(
                mk_side(0, "chr10", 50_000, BndOrientation::PlusPlus),
                mk_side(1, "chr4", 5_000, BndOrientation::PlusPlus),
            ),
            mk_ev(
                mk_side(0, "chr10", 50_005, BndOrientation::MinusMinus),
                mk_side(1, "chr4", 25_000, BndOrientation::MinusMinus),
            ),
        ];
        assert!(collapse_templated_mei_shadow_bnds(
            &empty_graph,
            &mut same_chr_del,
            &empty_polya,
            &BTreeMap::new(),
            &BTreeMap::new(),
            true,
            true,
            &contigs,
            Some(&sc_tracks),
            &cfg,
        )
        .is_empty());

        // 5. Intra-chromosomal rearrangement near one donor blocks M-RMSK collapse.
        let mut donor_rearr = vec![
            mk_ev(
                mk_side(0, "chr10", 50_000, BndOrientation::PlusPlus),
                mk_side(1, "chr4", 5_000, BndOrientation::PlusPlus),
            ),
            mk_ev(
                mk_side(0, "chr10", 50_005, BndOrientation::MinusMinus),
                mk_side(2, "chr12", 2_000, BndOrientation::MinusMinus),
            ),
            mk_ev(
                mk_side(1, "chr4", 5_100, BndOrientation::PlusMinus),
                mk_side(1, "chr4", 9_100, BndOrientation::MinusPlus),
            ),
        ];
        assert!(collapse_templated_mei_shadow_bnds(
            &empty_graph,
            &mut donor_rearr,
            &empty_polya,
            &BTreeMap::new(),
            &BTreeMap::new(),
            true,
            true,
            &contigs,
            Some(&tracks),
            &cfg,
        )
        .is_empty());

        // 6. Non-retrotransposon / fallback "Repeat" class never triggers M-RMSK.
        let rep_bed = dir.path().join("custom_unknown.bed");
        std::fs::write(&rep_bed, "chr4\t4900\t6000\nchr12\t1900\t3000\n").unwrap();
        let rep_tracks = crate::sv_tracks::SvTracks::load(
            None,
            None,
            &[rep_bed.to_str().unwrap().to_string()],
            None,
            true,
        )
        .unwrap();
        let mut repeat_ev = vec![
            mk_ev(
                mk_side(0, "chr10", 50_000, BndOrientation::PlusPlus),
                mk_side(1, "chr4", 5_000, BndOrientation::PlusPlus),
            ),
            mk_ev(
                mk_side(0, "chr10", 50_005, BndOrientation::MinusMinus),
                mk_side(2, "chr12", 2_000, BndOrientation::MinusMinus),
            ),
        ];
        assert!(collapse_templated_mei_shadow_bnds(
            &empty_graph,
            &mut repeat_ev,
            &empty_polya,
            &BTreeMap::new(),
            &BTreeMap::new(),
            true,
            true,
            &contigs,
            Some(&rep_tracks),
            &cfg,
        )
        .is_empty());
    }
}
