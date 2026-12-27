//! VarDictRust core variant-calling engine library.
//!
//! Consolidates the three-stage VarDictJava v1.8.3 (`0886261`) + R (`teststrandbias.R` /
//! `testsomatic.R`) + Perl (`var2vcf_valid.pl` / `var2vcf_paired.pl`, submodule `009e017`)
//! somatic and germline NGS variant-calling pipeline into a single, bounded-memory Rust engine
//! supporting Simple (single-sample), Paired Somatic, Amplicon, and RNA-seq Splicing modes.
//! The binary crate (`vardictrust`) provides the CLI front-end over [`config::Config`].
//!
//! # Compatibility & Modes
//! - **Default parity (`--compat=vardictjava`):** [`config::COMPAT_VARDICTJAVA_1_8_3`]
//!   ([`config::CompatTarget::VardictJava183`]) reproduces VarDictJava v1.8.3 + `var2vcf_*.pl`
//!   intermediate `.var` and `VCFv4.2` output across valid inputs.
//! - **Opt-in corrections (`--compat=off` / `--compat=v1.1|v1.2|v1.3`):** [`config::COMPAT_OFF`]
//!   ([`config::CompatTarget::Off`]) enables all 57 [`config::CompatProfile`] accuracy switches while
//!   [`config::COMPAT_V1_3`] ([`config::CompatTarget::V1_3`]) pins `1..=57` (with immutable pins
//!   [`config::COMPAT_V1_1`] `1..=32` and [`config::COMPAT_V1_2`] `1..=53`),
//!   bounded-scale (`tile_span_100k`), `VD <= DP` reconciliation, coordinate-sorted `.var` order, exact realignment
//!   overlap/`dlen` matching, symbolic SV (`<DUP>`, `<INV>`, `<DEL>`, `BND` VCFv4.2/v4.3 interop), `=`/`X` (`--eqx`) CIGAR,
//!   UMI consensus BAM (`consensus_bam_compat` & `consensus_n_exempt_with_include_n`), Wave-8 (`Issue #160`),
//!   `Issues #188`/`#190` (`complex_non_conflicting_ref_depth`, `pileup_left_align_sort_and_seam`), and `Issue #199`
//!   (`cigar_rescue_anchored_dual_sclip`, `cigar_mnv_no_plus5_qcliff`, `somatic_is_noise_indel_strong`) calling/statistical
//!   fixes, and stamp `##VarDictRustCompat={v1.1|v1.2|v1.3|off}`
//!   in the VCF header; full 18/18 `var2vcf` post-filtering (including multi-allelic emission via
//!   [`config::Config::vcf_all_alleles`] / `--vcf-all-alleles`) works under both profiles.
//!
//! # Safety
//! This crate forbids unsafe code: `#![forbid(unsafe_code)]`.
//!
//! # Reference
//! Validated against VarDictJava v1.8.3 (commit `0886261`; Perl/R submodule `009e017`).

#![forbid(unsafe_code)]
#![cfg_attr(
    not(test),
    deny(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::unreachable,
        clippy::todo,
        clippy::unimplemented,
        clippy::dbg_macro,
        clippy::print_stdout,
        clippy::print_stderr,
        clippy::string_slice,
        clippy::indexing_slicing,
    )
)]
#![allow(
    clippy::too_many_arguments,
    clippy::unwrap_or_default,
    clippy::needless_lifetimes,
    clippy::assign_op_pattern,
    clippy::field_reassign_with_default,
    clippy::int_plus_one,
    clippy::unnecessary_cast,
    clippy::let_and_return,
    clippy::len_zero,
    clippy::collapsible_if
)]

pub mod bam;
pub mod cigar;
pub(crate) mod complex_ref;
pub mod config;
pub mod counters;
pub mod hotspot;
pub mod hotspot_builtin;
pub mod javamap;
pub mod methylation;
pub mod noise;
pub mod orientation;
pub mod output;
pub mod postprocess;
pub mod realign;
pub mod reference;
pub mod regions;
pub mod runner;
pub mod stats;
pub mod sv;
pub mod sv_align;
pub mod sv_asm;
pub mod sv_collect;
pub mod sv_graph;
pub mod sv_kmer;
pub mod sv_local;
pub mod sv_pass2;
pub mod sv_poa;
pub mod sv_score;
pub mod sv_sink;
pub mod tovars;
pub mod types;
pub mod util;
pub mod variations;

use std::collections::HashMap;
use std::path::Path;
use types::VardictError;

/// Default region tile size (`100 kbp`) for bounded-memory WGS tiling of multi-megabase intervals.
pub const DEFAULT_TILE_SIZE: u32 = 100_000;

/// Maximum untiled BED interval span (`1 Mbp`) in default `--compat=vardictjava` / `--compat=v1.1`
/// mode: when `--tile-size` is not explicitly specified, regions up to `1 Mbp` execute as a single
/// untiled interval like VarDictJava, while regions exceeding `1 Mbp` (such as `-R chr1:1-10000000`
/// or whole-chromosome sweeps) are tiled into `DEFAULT_TILE_SIZE` (`100 kbp`) windows to preserve
/// `<1.5 GiB` bounded WGS memory.
pub const DEFAULT_UNTILED_SPAN_MAX: u32 = 1_000_000;

/// Maximum untiled BED interval span (`100 kbp`) when `Switch 50`
/// ([`crate::config::CompatProfile::tile_span_100k`]) is active (`--compat=v1.2` / `--compat=off`),
/// partitioning multi-hundred-kilobase windows (`> 100 kbp`) into `DEFAULT_TILE_SIZE` (`100 kbp`)
/// tiles with dynamic SV/read-aware overlap halos ([`crate::config::Config::tile_halo_bp`]).
pub const COMPAT_UNTILED_SPAN_MAX: u32 = 100_000;

/// Maximum `--tile-size` (`500 Mbp`, above human `chr1` `~249 Mbp`) before `u32` wrap guard.
pub const MAX_TILE_SIZE: u32 = 500_000_000;

/// Sliding boundary-retention window (`200 kbp` = 2 default `100 kbp` tiles) for
/// cross-tile `.var` intermediate deduplication (`AGENTS.md §10`). Non-SV entries
/// with `anchor_pos < tile.start - SPLIT_VAR_RETENTION_WINDOW_BP` are safely evicted
/// as tiles advance monotonically, keeping deduplication continuously active across
/// whole-chromosome split runs without an arbitrary row-count cutoff.
const SPLIT_VAR_RETENTION_WINDOW_BP: i32 = 200_000;

/// Bounded upstream FASTA chunk size (`16,384 bp`, `M-DOCUMENTED-MAGIC`) fetched on demand
/// by [`ensure_left_align_ref_chunks`] when a `Switch 35` (`canonical_vcf_complex_left_align`)
/// repeat tract extends 5' past the currently loaded [`crate::reference::Reference`] span.
const LEFT_ALIGN_UPSTREAM_CHUNK_BP: u32 = 16_384;

/// Extra halo (`64 bp >= SEED_1 (17) + VAR_FLANK_SEQ_BP (20)`) passed to
/// [`crate::reference::get_reference`] when loading [`LEFT_ALIGN_UPSTREAM_CHUNK_BP`] chunks so
/// [`crate::reference::Reference::get_base`] (which trims trailing `SEED_1 = 17` k-mer lookahead
/// bytes when `sequence_end < chr_len`) exposes every requested coordinate contiguously through
/// `pos` plus 20-bp `LSEQ`/`RSEQ` flanks.
const LEFT_ALIGN_CHUNK_EXT_BP: u32 = 64;

fn ensure_left_align_ref_chunks<'a, I>(
    reference: &mut crate::reference::Reference,
    chr: &str,
    aligned_maps: I,
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
) -> Result<(), VardictError>
where
    I: IntoIterator<Item = &'a crate::javamap::JavaHashMap<i32, crate::variations::Vars>>,
{
    if !crate::variations::canonical_left_align_enabled(config) || config.reference.is_empty() {
        return Ok(());
    }
    let chr_len_usize = chromosomes_lengths.get(chr).copied().unwrap_or(0);
    let chr_len_u32 = u32::try_from(chr_len_usize).unwrap_or(u32::MAX);
    let chr_len_i32 = chr_len_usize.min(i32::MAX as usize) as i32;
    let mut ref_b: std::collections::VecDeque<u8> = std::collections::VecDeque::new();
    let mut alt_b: std::collections::VecDeque<u8> = std::collections::VecDeque::new();

    for m in aligned_maps {
        for (_, vars) in m.iter() {
            for v in &vars.variants {
                if v.null_record
                    || v.ref_allele.is_empty()
                    || v.var_allele.is_empty()
                    || v.var_allele == "."
                    || v.var_allele.contains('<')
                    || v.ref_allele.len() == v.var_allele.len()
                    || v.start_pos < 1
                    || !v.ref_allele.is_ascii()
                    || !v.var_allele.is_ascii()
                {
                    continue;
                }
                let ref_init_bytes = v.ref_allele.as_bytes();
                let alt_init_bytes = v.var_allele.as_bytes();
                if ref_init_bytes.last() != alt_init_bytes.last()
                    && (ref_init_bytes.len() == 1
                        || alt_init_bytes.len() == 1
                        || ref_init_bytes.first() != alt_init_bytes.first())
                {
                    continue;
                }

                ref_b.clear();
                ref_b.extend(ref_init_bytes.iter().copied());
                alt_b.clear();
                alt_b.extend(alt_init_bytes.iter().copied());
                let init_start = v.start_pos;
                let mut pos = init_start;

                while let (Some(&r_last), Some(&a_last)) = (ref_b.back(), alt_b.back()) {
                    if r_last != a_last {
                        break;
                    }
                    if ref_b.len() == 1 || alt_b.len() == 1 {
                        if pos <= 1 {
                            break;
                        }
                        let prev_pos = pos - 1;
                        if chr_len_i32 > 0 && prev_pos > chr_len_i32 {
                            break;
                        }
                        let Ok(prev_u32) = u32::try_from(prev_pos) else {
                            break;
                        };
                        if reference.get_base(chr, prev_u32).is_none() {
                            let chunk_lo =
                                prev_u32.saturating_sub(LEFT_ALIGN_UPSTREAM_CHUNK_BP).max(1);
                            let raw_hi = u32::try_from(pos).unwrap_or(prev_u32).max(chunk_lo);
                            let chunk_hi = if chr_len_u32 > 0 {
                                raw_hi.min(chr_len_u32).max(chunk_lo)
                            } else {
                                raw_hi
                            };
                            let ext_reg = crate::regions::Region {
                                chr: chr.to_string(),
                                start: crate::types::Pos1(chunk_lo),
                                end: crate::types::Pos1(chunk_hi),
                                gene: String::new(),
                                amplicon: None,
                            };
                            crate::reference::get_reference(
                                &ext_reg,
                                config.max_region_len.max(LEFT_ALIGN_CHUNK_EXT_BP),
                                chromosomes_lengths,
                                config,
                                reference,
                            )?;
                        }
                        let Some(raw) = reference.get_base(chr, prev_u32) else {
                            break;
                        };
                        let Some(b_prev) = crate::variations::normalize_fasta_anchor_byte(raw)
                        else {
                            break;
                        };
                        ref_b.pop_back();
                        alt_b.pop_back();
                        ref_b.push_front(b_prev);
                        alt_b.push_front(b_prev);
                        pos -= 1;
                    } else {
                        ref_b.pop_back();
                        alt_b.pop_back();
                    }
                }

                while ref_b.len() > 1 && alt_b.len() > 1 && ref_b.front() == alt_b.front() {
                    ref_b.pop_front();
                    alt_b.pop_front();
                    pos = pos.saturating_add(1);
                }

                if pos != init_start {
                    let chunk_ext = config.max_region_len.max(LEFT_ALIGN_CHUNK_EXT_BP);
                    if pos > 1 {
                        let l_lo = u32::try_from(pos.saturating_sub(20).max(1)).unwrap_or(1);
                        let l_hi = u32::try_from(pos.saturating_sub(1).max(1)).unwrap_or(l_lo);
                        if l_lo <= l_hi
                            && (chr_len_u32 == 0 || l_hi <= chr_len_u32)
                            && (l_lo..=l_hi).any(|p| reference.get_base(chr, p).is_none())
                        {
                            let ext_reg = crate::regions::Region {
                                chr: chr.to_string(),
                                start: crate::types::Pos1(l_lo),
                                end: crate::types::Pos1(l_hi),
                                gene: String::new(),
                                amplicon: None,
                            };
                            crate::reference::get_reference(
                                &ext_reg,
                                chunk_ext,
                                chromosomes_lengths,
                                config,
                                reference,
                            )?;
                        }
                    }
                    let new_end = pos
                        .saturating_add(i32::try_from(ref_b.len().saturating_sub(1)).unwrap_or(0));
                    let r_lo_i32 = new_end.saturating_add(1);
                    let r_hi_i32 = new_end.saturating_add(20);
                    if r_lo_i32 >= 1 {
                        let r_lo = u32::try_from(r_lo_i32).unwrap_or(1);
                        let raw_r_hi = u32::try_from(r_hi_i32).unwrap_or(r_lo);
                        let r_hi = if chr_len_u32 > 0 {
                            raw_r_hi.min(chr_len_u32)
                        } else {
                            raw_r_hi
                        };
                        if r_lo <= r_hi
                            && (r_lo..=r_hi).any(|p| reference.get_base(chr, p).is_none())
                        {
                            let ext_reg = crate::regions::Region {
                                chr: chr.to_string(),
                                start: crate::types::Pos1(r_lo),
                                end: crate::types::Pos1(r_hi),
                                gene: String::new(),
                                amplicon: None,
                            };
                            crate::reference::get_reference(
                                &ext_reg,
                                chunk_ext,
                                chromosomes_lengths,
                                config,
                                reference,
                            )?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// Merge 1-based closed genomic intervals `(lo, hi)`, clamping `lo >= 1` and discarding
/// degenerate intervals (`hi < 1` or `lo > hi`), into sorted disjoint non-adjacent ranges.
pub(crate) fn merge_i32_intervals(mut ranges: Vec<(i32, i32)>) -> Vec<(i32, i32)> {
    ranges.retain(|&(lo, hi)| hi >= 1 && lo <= hi);
    for (lo, _) in &mut ranges {
        if *lo < 1 {
            *lo = 1;
        }
    }
    ranges.sort_unstable();
    let mut merged: Vec<(i32, i32)> = Vec::with_capacity(ranges.len());
    for (lo, hi) in ranges {
        if let Some(last) = merged.last_mut() {
            if lo <= last.1.saturating_add(1) {
                last.1 = last.1.max(hi);
                continue;
            }
        }
        merged.push((lo, hi));
    }
    merged
}

/// Subtract 1-based closed intervals `covered` from `[lo, hi]`, returning sorted disjoint
/// unpiled 1-based sub-intervals (`sub_lo >= 1 && sub_lo <= sub_hi`).
pub(crate) fn subtract_i32_intervals(lo: i32, hi: i32, covered: &[(i32, i32)]) -> Vec<(i32, i32)> {
    let lo = lo.max(1);
    if lo > hi {
        return Vec::new();
    }
    let merged = merge_i32_intervals(covered.to_vec());
    let mut out = Vec::new();
    let mut cur = lo;
    for (s, e) in merged {
        if e < cur {
            continue;
        }
        if s > hi {
            break;
        }
        if s > cur {
            out.push((cur, s.saturating_sub(1).min(hi)));
        }
        if e >= hi {
            return out;
        }
        cur = e.saturating_add(1);
    }
    if cur <= hi {
        out.push((cur, hi));
    }
    out
}

/// Binary-search whether 1-based coordinate `pos` (`pos >= 1`) lies inside `merged`
/// (as produced by [`merge_i32_intervals`]).
#[inline]
pub(crate) fn interval_set_contains(merged: &[(i32, i32)], pos: i32) -> bool {
    if pos < 1 || merged.is_empty() {
        return false;
    }
    let idx = merged.partition_point(|&(lo, _)| lo <= pos);
    let Some(cand_idx) = idx.checked_sub(1) else {
        return false;
    };
    merged
        .get(cand_idx)
        .is_some_and(|&(lo, hi)| lo <= pos && pos <= hi)
}

/// Check whether `v` falls inside `merged` 1-based closed target intervals under
/// `CompatProfile::strict_region_bounds` (`AstraZeneca-NGS/VarDictJava#369`), also
/// retaining 1-bp-upstream-anchored symbolic SVs (`<DUP>`, `<INV>`, `<DEL>`) starting at
/// `bp == ins_lo` (`start_pos == bp - 1`) when `canonical_sv_anchoring` is active
/// (`AstraZeneca-NGS/VarDictJava#398`, `clintval/vartovcf#192`).
#[inline]
pub(crate) fn variant_within_strict_bounds(
    merged: &[(i32, i32)],
    v: &crate::variations::Variant,
    canonical_sv_anchoring: bool,
) -> bool {
    interval_set_contains(merged, v.start_pos)
        || (canonical_sv_anchoring
            && v.var_allele.starts_with('<')
            && v.end_pos > v.start_pos
            && v.start_pos >= 1
            && interval_set_contains(merged, v.start_pos.saturating_add(1)))
}

/// 1-based closed `[(i32, i32)]` bounds for a single region under
/// `CompatProfile::strict_region_bounds` (`AstraZeneca-NGS/VarDictJava#369`), shared by
/// Simple and Somatic post-processing.
#[inline]
pub(crate) fn region_bounds_i32(region: &crate::regions::Region) -> [(i32, i32); 1] {
    [(
        i32::try_from(region.start.0.max(1)).unwrap_or(i32::MAX),
        i32::try_from(region.end.0).unwrap_or(i32::MAX),
    )]
}

type StrictChrIntervals = Option<std::sync::Arc<HashMap<String, Vec<(i32, i32)>>>>;

fn build_strict_chr_target_intervals(
    regions: &[Vec<crate::regions::Region>],
) -> HashMap<String, Vec<(i32, i32)>> {
    let mut raw: HashMap<String, Vec<(i32, i32)>> = HashMap::new();
    for seg in regions {
        for reg in seg {
            let range = crate::postprocess::amplicon::region_target_range_i32(reg);
            raw.entry(reg.chr.clone()).or_default().push(range);
        }
    }
    raw.into_iter()
        .map(|(chr, ranges)| (chr, merge_i32_intervals(ranges)))
        .collect()
}

/// Stable cross-tile variant identity for `.var` and `--vcf-all-alleles` deduplication
/// (independent of tile-local depth, AF, status, SV counts, or debug measurements).
#[derive(Debug, Default, Clone, PartialEq, Eq, Hash)]
struct SplitVarIdentity {
    origin_pos: i32,
    start_pos: i32,
    end_pos: i32,
    ref_allele: String,
    var_allele: String,
    null_record: bool,
    /// `0` = primary row, `1` = `-p` shifted-singleton null companion (`postprocess/simple.rs:103`),
    /// `2` = `-p` shifted-singleton pos-0 companion (`postprocess/simple.rs:104-107`).
    companion_kind: u8,
}

#[derive(Debug, Clone)]
struct SplitVarRow<P = String> {
    id: SplitVarIdentity,
    is_sv: bool,
    payload: P,
}

impl<P> SplitVarRow<P> {
    #[inline]
    fn anchor_pos(&self) -> i32 {
        self.id.origin_pos
    }

    #[inline]
    fn retention_pos(&self) -> i32 {
        self.id.origin_pos.min(self.id.start_pos)
    }

    #[inline]
    fn approx_heap_bytes_with<F>(&self, payload_bytes: F) -> usize
    where
        F: FnOnce(&P) -> usize,
    {
        self.id
            .ref_allele
            .capacity()
            .saturating_add(self.id.var_allele.capacity())
            .saturating_add(payload_bytes(&self.payload))
    }
}

impl SplitVarRow<String> {
    #[inline]
    fn approx_heap_bytes(&self) -> usize {
        self.approx_heap_bytes_with(String::capacity)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub(crate) enum SvTag {
    Del = 1,
    Dup = 2,
    Inv = 3,
    Ins = 4,
    Fus = 5,
    Other = 6,
    Bnd = 7,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct BndBucketMeta {
    pub(crate) mate_tid: u32,
    pub(crate) mate_pos: u32,
    pub(crate) orient_bits: u8,
    pub(crate) event_id: std::sync::Arc<str>,
    pub(crate) is_mate2: bool,
}

#[inline]
pub(crate) fn sv_tag_from_alt(var_allele: &str) -> Option<SvTag> {
    if !var_allele.starts_with('<') || !var_allele.ends_with('>') {
        return crate::output::vcf::is_bnd_alt(var_allele).then_some(SvTag::Bnd);
    }
    let bytes = var_allele.as_bytes();
    if var_allele.eq_ignore_ascii_case("<DEL>") {
        Some(SvTag::Del)
    } else if var_allele.eq_ignore_ascii_case("<DUP>")
        || bytes
            .get(1..4)
            .is_some_and(|p| p.eq_ignore_ascii_case(b"dup"))
    {
        Some(SvTag::Dup)
    } else if var_allele.eq_ignore_ascii_case("<INV>") {
        Some(SvTag::Inv)
    } else if var_allele.eq_ignore_ascii_case("<INS>") {
        Some(SvTag::Ins)
    } else if var_allele.eq_ignore_ascii_case("<FUS>")
        || bytes
            .get(1..4)
            .is_some_and(|p| p.eq_ignore_ascii_case(b"fus"))
    {
        Some(SvTag::Fus)
    } else {
        Some(SvTag::Other)
    }
}

pub(crate) type SingleAlleleSvSubKey = (i32, SvTag, Option<BndBucketMeta>);
pub(crate) type SingleAlleleBucketKey = (i32, Option<SingleAlleleSvSubKey>);

#[inline]
pub(crate) fn single_allele_sv_bucket(
    end_pos: i32,
    var_allele: &str,
    multi_sv_enabled: bool,
) -> Option<SingleAlleleSvSubKey> {
    if !multi_sv_enabled {
        return None;
    }
    sv_tag_from_alt(var_allele).map(|tag| (end_pos, tag, None))
}

#[inline]
pub(crate) fn single_allele_bucket_key(
    start_pos: i32,
    end_pos: i32,
    var_allele: &str,
    multi_sv_enabled: bool,
) -> SingleAlleleBucketKey {
    (
        start_pos,
        single_allele_sv_bucket(end_pos, var_allele, multi_sv_enabled),
    )
}

#[inline]
pub(crate) fn single_allele_bucket_key_for_variant(
    v: &crate::variations::Variant,
    multi_sv_enabled: bool,
) -> SingleAlleleBucketKey {
    single_allele_bucket_key(
        v.start_pos,
        v.symbolic_sv_discriminant(),
        &v.var_allele,
        multi_sv_enabled,
    )
}

/// Global top-1-per-bucket VCF row selection shared by Simple and Amplicon modes
/// (ports `var2vcf_valid.pl:41,129-137`): bucket rows by the RAW `.var` start column
/// (plus the symbolic-SV discriminant when `multi_sv` is active), keep the highest
/// rounded AF per bucket (ties keep the first row in stream order), and emit buckets
/// in ascending key order. `prefer_nonref_zero` lets a zero-AF non-reference row with
/// coverage displace a zero-AF reference row (`pileup_preserve_shifted_ref`).
pub(crate) fn select_vcf_rows<T, K: Ord>(
    items: impl IntoIterator<Item = T>,
    exact_binary_half_even: bool,
    prefer_nonref_zero: bool,
    variant_of: impl Fn(&T) -> &crate::variations::Variant,
    bucket_key_of: impl Fn(&T) -> K,
) -> Vec<T> {
    let mut buckets: std::collections::BTreeMap<K, T> = std::collections::BTreeMap::new();
    for item in items {
        let key = bucket_key_of(&item);
        let (v_af, v_cov, v_nonref) = {
            let v = variant_of(&item);
            (
                crate::types::round_half_even_compat(v.frequency, 4, exact_binary_half_even),
                v.pos_coverage,
                v.ref_allele != v.var_allele,
            )
        };
        match buckets.entry(key) {
            std::collections::btree_map::Entry::Vacant(e) => {
                e.insert(item);
            }
            std::collections::btree_map::Entry::Occupied(mut e) => {
                let cur = variant_of(e.get());
                let cur_af =
                    crate::types::round_half_even_compat(cur.frequency, 4, exact_binary_half_even);
                let nonref_beats_zero_ref = prefer_nonref_zero
                    && v_af == 0.0
                    && cur_af == 0.0
                    && v_cov > 0
                    && v_nonref
                    && cur.pos_coverage == 0
                    && cur.ref_allele == cur.var_allele;
                if v_af > cur_af || nonref_beats_zero_ref {
                    e.insert(item);
                }
            }
        }
    }
    buckets.into_values().collect()
}

#[inline]
fn single_allele_sv_meta_opt(
    sv_disc: i32,
    var_allele: &str,
    multi_sv_enabled: bool,
) -> Option<Box<AllAllelesMeta>> {
    if !multi_sv_enabled || sv_tag_from_alt(var_allele).is_none() {
        return None;
    }
    Some(AllAllelesMeta::boxed(sv_disc, "", var_allele, 0))
}

#[inline]
fn single_allele_sv_meta_opt_for_variant(
    v: &crate::variations::Variant,
    multi_sv_enabled: bool,
) -> Option<Box<AllAllelesMeta>> {
    single_allele_sv_meta_opt(
        v.symbolic_sv_discriminant(),
        &v.var_allele,
        multi_sv_enabled,
    )
}

#[inline]
fn tile_owns_pos(
    pos: i32,
    tile_start: crate::types::Pos1,
    tile_end: crate::types::Pos1,
    original_start: crate::types::Pos1,
    original_end: crate::types::Pos1,
) -> bool {
    (tile_start == original_start || pos >= tile_start.0 as i32)
        && (tile_end == original_end || pos <= tile_end.0 as i32)
}

#[inline]
fn unowned_halo_v2_is_noise(
    uv: &crate::variations::Variant,
    o_dp: i32,
    config: &config::Config,
) -> bool {
    let uv_rd = i64::from(uv.ref_fwd_cov) + i64::from(uv.ref_rev_cov);
    if uv_rd > 0 || o_dp <= 0 {
        return false;
    }
    let branch1 =
        (uv.mean_quality < 4.5 || (uv.mean_quality < 12.0 && !uv.qstd)) && uv.pos_coverage <= 3;
    let branch2 = uv.mean_quality < config.base_qual
        && uv.pos_coverage <= 1
        && (uv.pos_coverage as f64) / (o_dp.max(uv.pos_coverage) as f64) < 2.0 * config.lofreq;
    branch1 || branch2
}

fn dedup_simple_seam_owned_vec(
    config: &config::Config,
    items: Vec<(bool, i32, crate::variations::Variant)>,
) -> Vec<(i32, crate::variations::Variant)> {
    if items.is_empty() {
        return Vec::new();
    }
    if config.pileup_sort_enabled() && !config.compat.pileup_left_align_sort_and_seam {
        // `--pileup-sort` is order-only: holdback combines rows from many tiles into one
        // batch, so keep every owned row and drop an unowned row only when an owned row
        // with the same allele identity exists (default per-tile flushes keep the rest).
        let keep_flags: Vec<bool> = {
            let mut owned_keys: rustc_hash::FxHashSet<(i32, i32, i32, &str, &str)> =
                rustc_hash::FxHashSet::default();
            for (owned, orig, v) in &items {
                if *owned {
                    let sv_end = if v.var_allele.starts_with('<') {
                        v.symbolic_sv_discriminant()
                    } else {
                        0
                    };
                    // Pos-0 companions differ only by origin, so the origin is part of
                    // their identity; ordinary alleles keep the origin slot at 0.
                    let origin_key = if v.is_pos0_pileup_companion() {
                        v.effective_sort_pos(*orig)
                    } else {
                        0
                    };
                    owned_keys.insert((
                        origin_key,
                        v.start_pos,
                        sv_end,
                        v.ref_allele.as_str(),
                        v.var_allele.as_str(),
                    ));
                }
            }
            let mut seen_unowned: rustc_hash::FxHashSet<(i32, i32, i32, &str, &str)> =
                rustc_hash::FxHashSet::default();
            items
                .iter()
                .map(|(owned, orig, v)| {
                    if *owned {
                        return true;
                    }
                    let sv_end = if v.var_allele.starts_with('<') {
                        v.symbolic_sv_discriminant()
                    } else {
                        0
                    };
                    let origin_key = if v.is_pos0_pileup_companion() {
                        v.effective_sort_pos(*orig)
                    } else {
                        0
                    };
                    let key = (
                        origin_key,
                        v.start_pos,
                        sv_end,
                        v.ref_allele.as_str(),
                        v.var_allele.as_str(),
                    );
                    !owned_keys.contains(&key) && seen_unowned.insert(key)
                })
                .collect()
        };
        let mut out: Vec<(i32, crate::variations::Variant)> = items
            .into_iter()
            .zip(keep_flags)
            .filter_map(|((_, orig, v), keep)| keep.then_some((orig, v)))
            .collect();
        out.sort_by_key(|&(orig, ref v)| v.effective_sort_pos(orig));
        return out;
    }
    let mut keep_flags = vec![true; items.len()];
    for (idx, (owned, _, v)) in items.iter().enumerate() {
        if !*owned && v.bypasses_post_norm_dedup(config.pileup) {
            if let Some(slot) = keep_flags.get_mut(idx) {
                *slot = false;
            }
        }
    }
    if items.len() > 1 && items.iter().any(|(owned, _, _)| !*owned) {
        let mut owned_index: rustc_hash::FxHashMap<(i32, i32, &str, &str), Vec<usize>> =
            rustc_hash::FxHashMap::default();
        for (o_idx, (o_owned, _, o_var)) in items.iter().enumerate() {
            if !*o_owned || o_var.bypasses_post_norm_dedup(config.pileup) {
                continue;
            }
            let o_sv_end = if o_var.var_allele.starts_with('<') {
                o_var.symbolic_sv_discriminant()
            } else {
                0
            };
            owned_index
                .entry((
                    o_var.start_pos,
                    o_sv_end,
                    o_var.ref_allele.as_str(),
                    o_var.var_allele.as_str(),
                ))
                .or_default()
                .push(o_idx);
        }
        if !owned_index.is_empty() {
            for (idx, (owned, _, cand)) in items.iter().enumerate() {
                if *owned || cand.bypasses_post_norm_dedup(config.pileup) {
                    continue;
                }
                let cand_sv_end = if cand.var_allele.starts_with('<') {
                    cand.symbolic_sv_discriminant()
                } else {
                    0
                };
                let key = (
                    cand.start_pos,
                    cand_sv_end,
                    cand.ref_allele.as_str(),
                    cand.var_allele.as_str(),
                );
                let beaten_or_tied_by_owned = owned_index.get(&key).is_some_and(|indices| {
                    indices.iter().any(|&o_idx| {
                        items.get(o_idx).is_some_and(|(_, _, o_var)| {
                            !crate::variations::post_norm_candidate_beats(cand, o_var)
                        })
                    })
                });
                if beaten_or_tied_by_owned {
                    if let Some(slot) = keep_flags.get_mut(idx) {
                        *slot = false;
                    }
                }
            }
        }
    }
    let mut owned_out = Vec::with_capacity(items.len());
    let mut unowned_out = Vec::new();
    for (i, (owned, orig, v)) in items.into_iter().enumerate() {
        if !keep_flags.get(i).copied().unwrap_or(true) {
            continue;
        }
        if owned {
            owned_out.push((orig, v));
        } else {
            unowned_out.push((orig, v));
        }
    }
    owned_out.extend(unowned_out);
    let mut out = owned_out;
    crate::variations::dedup_post_norm_vec(&mut out, |(_, v)| {
        (!v.bypasses_post_norm_dedup(config.pileup)).then_some((0u8, v, v))
    });
    if config.compat.coordinate_sorted_vars || config.pileup_sort_enabled() {
        out.sort_by_key(|&(orig, ref v)| v.effective_sort_pos(orig));
    }
    out
}

#[inline]
fn apply_normal_sa_vetoes_tagged(
    items: &mut [(i32, crate::postprocess::somatic::SomaticVariant)],
    vetoes: &[crate::sv::NormalSaVeto],
    config: &config::Config,
) {
    if vetoes.is_empty() {
        return;
    }
    for (_, sv_mut) in items {
        crate::sv::apply_normal_sa_somatic_vetoes(std::slice::from_mut(sv_mut), vetoes, config);
    }
}

fn finalize_somatic_seam_owned_vec(
    config: &config::Config,
    splice: &rustc_hash::FxHashSet<String>,
    items: Vec<(bool, i32, crate::postprocess::somatic::SomaticVariant)>,
    vetoes: &[crate::sv::NormalSaVeto],
) -> Vec<(i32, crate::postprocess::somatic::SomaticVariant)> {
    if items.is_empty() {
        return Vec::new();
    }
    let mut keep_flags = vec![true; items.len()];
    for (idx, (owned, _, u_sv)) in items.iter().enumerate() {
        if !*owned && u_sv.variant1.bypasses_post_norm_dedup(config.pileup) {
            if let Some(slot) = keep_flags.get_mut(idx) {
                *slot = false;
            }
        }
    }
    if items.len() > 1 && items.iter().any(|(owned, _, _)| !*owned) {
        let mut owned_index: rustc_hash::FxHashMap<(i32, i32, &str, &str), Vec<usize>> =
            rustc_hash::FxHashMap::default();
        for (o_idx, (o_owned, _, o_sv)) in items.iter().enumerate() {
            if !*o_owned || o_sv.variant1.bypasses_post_norm_dedup(config.pileup) {
                continue;
            }
            let o_sv_end = if o_sv.variant1.var_allele.starts_with('<') {
                o_sv.variant1.symbolic_sv_discriminant()
            } else {
                0
            };
            owned_index
                .entry((
                    o_sv.variant1.start_pos,
                    o_sv_end,
                    o_sv.variant1.ref_allele.as_str(),
                    o_sv.variant1.var_allele.as_str(),
                ))
                .or_default()
                .push(o_idx);
        }
        if !owned_index.is_empty() {
            for (idx, (owned, _, u_sv)) in items.iter().enumerate() {
                if *owned || u_sv.variant1.bypasses_post_norm_dedup(config.pileup) {
                    continue;
                }
                let u_sv_end = if u_sv.variant1.var_allele.starts_with('<') {
                    u_sv.variant1.symbolic_sv_discriminant()
                } else {
                    0
                };
                let key = (
                    u_sv.variant1.start_pos,
                    u_sv_end,
                    u_sv.variant1.ref_allele.as_str(),
                    u_sv.variant1.var_allele.as_str(),
                );
                let u_v2 = u_sv.variant2.as_ref().filter(|v| v.pos_coverage > 0);
                let beaten_or_tied_by_owned = owned_index.get(&key).is_some_and(|indices| {
                    indices.iter().any(|&o_idx| {
                        let Some((_, _, o_sv)) = items.get(o_idx) else {
                            return false;
                        };
                        let t_covered = u_sv.variant1.pos_coverage <= 0
                            || (o_sv.variant1.pos_coverage > 0
                                && !crate::variations::post_norm_candidate_beats(
                                    &u_sv.variant1,
                                    &o_sv.variant1,
                                ));
                        let o_v2 = o_sv.variant2.as_ref().filter(|v| v.pos_coverage > 0);
                        let n_covered = match (u_v2, o_v2) {
                            (None, _) => true,
                            (Some(uv), Some(ov)) => {
                                !crate::variations::post_norm_candidate_beats(uv, ov)
                            }
                            (Some(uv), None) => {
                                let o_dp =
                                    o_sv.variant2.as_ref().map_or(0, |v| v.total_pos_cov).max(
                                        o_sv.v2_ref_variant.as_ref().map_or(0, |v| v.total_pos_cov),
                                    );
                                unowned_halo_v2_is_noise(uv, o_dp, config)
                            }
                        };
                        t_covered && n_covered
                    })
                });
                if beaten_or_tied_by_owned {
                    if let Some(slot) = keep_flags.get_mut(idx) {
                        *slot = false;
                    }
                }
            }
        }
    }
    let mut owned_out = Vec::with_capacity(items.len());
    let mut unowned_out = Vec::new();
    for (i, (owned, orig, sv)) in items.into_iter().enumerate() {
        if !keep_flags.get(i).copied().unwrap_or(true) {
            continue;
        }
        if owned {
            owned_out.push((orig, sv));
        } else {
            unowned_out.push((orig, sv));
        }
    }
    owned_out.extend(unowned_out);
    let mut out = owned_out;
    crate::postprocess::somatic::finalize_somatic_post_passes_tagged(config, splice, &mut out);
    apply_normal_sa_vetoes_tagged(&mut out, vetoes, config);
    if config.compat.coordinate_sorted_vars {
        out.sort_by_key(|&(orig, ref sv)| sv.variant1.effective_sort_pos(orig));
    }
    out
}

/// Builds `SplitVarIdentity` entries for a `simple_post_process` variant list,
/// tagging `-p` shifted-singleton companion triples (`[null_record_at_pos, pos0_default, vref]`)
/// with their originating pileup `position` and shifted allele so distinct shifted
/// singletons preserve their position-0 companion rows while cross-tile copies of
/// the same originating record deduplicate together.
fn build_simple_split_var_identities(
    variants: &[crate::variations::Variant],
    is_split_tile: bool,
) -> Vec<SplitVarIdentity> {
    if !is_split_tile {
        return vec![SplitVarIdentity::default(); variants.len()];
    }
    let mut out = Vec::with_capacity(variants.len());
    let mut idx = 0;
    while idx < variants.len() {
        if let (Some(v0), Some(v1), Some(v2)) = (
            variants.get(idx),
            variants.get(idx + 1),
            variants.get(idx + 2),
        ) {
            if v0.null_record && v1.start_pos == 0 && v1.end_pos == 0 && !v1.null_record {
                let origin_pos = v0.start_pos;
                let s_pos = v2.start_pos;
                let e_pos = v2.symbolic_sv_discriminant();
                let r_all = &v2.ref_allele;
                let v_all = &v2.var_allele;
                for kind in [1u8, 2u8, 0u8] {
                    out.push(SplitVarIdentity {
                        origin_pos,
                        start_pos: s_pos,
                        end_pos: e_pos,
                        ref_allele: r_all.clone(),
                        var_allele: v_all.clone(),
                        null_record: kind == 1,
                        companion_kind: kind,
                    });
                }
                idx += 3;
                continue;
            }
        }
        if let Some(v) = variants.get(idx) {
            out.push(SplitVarIdentity {
                origin_pos: v.start_pos,
                start_pos: v.start_pos,
                end_pos: v.symbolic_sv_discriminant(),
                ref_allele: v.ref_allele.clone(),
                var_allele: v.var_allele.clone(),
                null_record: v.null_record,
                companion_kind: 0,
            });
        }
        idx += 1;
    }
    out
}

fn build_simple_seam_split_var_identities(
    variants: &[(i32, crate::variations::Variant)],
) -> Vec<SplitVarIdentity> {
    if !variants.iter().any(|(_, v)| v.is_pos0_pileup_companion()) {
        return variants
            .iter()
            .map(|(origin_pos, v)| SplitVarIdentity {
                origin_pos: *origin_pos,
                start_pos: v.start_pos,
                end_pos: v.symbolic_sv_discriminant(),
                ref_allele: v.ref_allele.clone(),
                var_allele: v.var_allele.clone(),
                null_record: v.null_record,
                companion_kind: 0,
            })
            .collect();
    }

    let mut pos0_origins: rustc_hash::FxHashMap<i32, Option<usize>> =
        rustc_hash::FxHashMap::default();
    for (origin_pos, v) in variants {
        if v.is_pos0_pileup_companion() {
            pos0_origins.entry(*origin_pos).or_insert(None);
        }
    }
    for (idx, (origin_pos, v)) in variants.iter().enumerate() {
        if !v.null_record && !v.is_pos0_pileup_companion() {
            if let Some(slot) = pos0_origins.get_mut(origin_pos) {
                if slot.is_none() {
                    *slot = Some(idx);
                }
            }
        }
    }

    let mut out = Vec::with_capacity(variants.len());
    let mut idx = 0;
    while idx < variants.len() {
        if let (Some((o0, v0)), Some((o1, v1)), Some((o2, v2))) = (
            variants.get(idx),
            variants.get(idx + 1),
            variants.get(idx + 2),
        ) {
            if o0 == o1
                && o1 == o2
                && v0.null_record
                && v1.is_pos0_pileup_companion()
                && !v2.null_record
                && !v2.is_pos0_pileup_companion()
            {
                let origin_pos = *o0;
                let s_pos = v2.start_pos;
                let e_pos = v2.symbolic_sv_discriminant();
                for kind in [1u8, 2u8, 0u8] {
                    out.push(SplitVarIdentity {
                        origin_pos,
                        start_pos: s_pos,
                        end_pos: e_pos,
                        ref_allele: v2.ref_allele.clone(),
                        var_allele: v2.var_allele.clone(),
                        null_record: kind == 1,
                        companion_kind: kind,
                    });
                }
                idx += 3;
                continue;
            }
        }
        if let Some((origin_pos, v)) = variants.get(idx) {
            if let Some(&v2_idx_opt) = pos0_origins.get(origin_pos) {
                let (s_pos, e_pos, r_all, v_all) = match v2_idx_opt.and_then(|vi| variants.get(vi))
                {
                    Some((_, v2)) => (
                        v2.start_pos,
                        v2.symbolic_sv_discriminant(),
                        v2.ref_allele.clone(),
                        v2.var_allele.clone(),
                    ),
                    None => (*origin_pos, 0, String::new(), String::new()),
                };
                if v.null_record {
                    out.push(SplitVarIdentity {
                        origin_pos: *origin_pos,
                        start_pos: s_pos,
                        end_pos: e_pos,
                        ref_allele: r_all,
                        var_allele: v_all,
                        null_record: true,
                        companion_kind: 1,
                    });
                    idx += 1;
                    continue;
                } else if v.is_pos0_pileup_companion() {
                    out.push(SplitVarIdentity {
                        origin_pos: *origin_pos,
                        start_pos: s_pos,
                        end_pos: e_pos,
                        ref_allele: r_all,
                        var_allele: v_all,
                        null_record: false,
                        companion_kind: 2,
                    });
                    idx += 1;
                    continue;
                }
            }
            out.push(SplitVarIdentity {
                origin_pos: *origin_pos,
                start_pos: v.start_pos,
                end_pos: v.symbolic_sv_discriminant(),
                ref_allele: v.ref_allele.clone(),
                var_allele: v.var_allele.clone(),
                null_record: v.null_record,
                companion_kind: 0,
            });
        }
        idx += 1;
    }
    out
}

/// Cross-tile `.var` and `--vcf-all-alleles` deduplicator using stable variant identity,
/// tile ownership (`tile.start..=tile.end`), within-tile multiplicity preservation,
/// and a sliding boundary-retention window (`SPLIT_VAR_RETENTION_WINDOW_BP`).
struct SplitVarDeduper<P = String> {
    emitted_by_pos: std::collections::BTreeMap<i32, Vec<SplitVarIdentity>>,
    emitted_sv: rustc_hash::FxHashSet<SplitVarIdentity>,
    pending_forward: Vec<SplitVarRow<P>>,
}

impl<P> Default for SplitVarDeduper<P> {
    fn default() -> Self {
        Self {
            emitted_by_pos: std::collections::BTreeMap::new(),
            emitted_sv: rustc_hash::FxHashSet::default(),
            pending_forward: Vec::new(),
        }
    }
}

impl<P> SplitVarDeduper<P> {
    fn is_emitted(&self, row: &SplitVarRow<P>) -> bool {
        if row.is_sv && self.emitted_sv.contains(&row.id) {
            return true;
        }
        self.emitted_by_pos
            .get(&row.retention_pos())
            .is_some_and(|ids| ids.contains(&row.id))
    }

    fn record_emitted(&mut self, retention_pos: i32, is_sv: bool, id: SplitVarIdentity) {
        if is_sv {
            self.emitted_sv.insert(id.clone());
        }
        let entry = self.emitted_by_pos.entry(retention_pos).or_default();
        if !entry.contains(&id) {
            entry.push(id);
        }
    }

    fn flush_all_pending<F>(&mut self, mut emit: F) -> Result<(), VardictError>
    where
        F: FnMut(P) -> Result<(), VardictError>,
    {
        let pending = std::mem::take(&mut self.pending_forward);
        for p in pending {
            if !self.is_emitted(&p) {
                let ret_pos = p.retention_pos();
                let is_sv = p.is_sv;
                let id = p.id;
                emit(p.payload)?;
                self.record_emitted(ret_pos, is_sv, id);
            }
        }
        Ok(())
    }

    fn flush_before_unsplit_tile<F>(&mut self, emit: F) -> Result<(), VardictError>
    where
        F: FnMut(P) -> Result<(), VardictError>,
    {
        self.flush_all_pending(emit)?;
        self.emitted_by_pos.clear();
        self.emitted_sv.clear();
        Ok(())
    }

    fn accept_tile<F>(
        &mut self,
        rows: Vec<SplitVarRow<P>>,
        is_split_tile: bool,
        tile_start: crate::types::Pos1,
        tile_end: crate::types::Pos1,
        original_start: crate::types::Pos1,
        original_end: crate::types::Pos1,
        mut emit: F,
    ) -> Result<(), VardictError>
    where
        F: FnMut(P) -> Result<(), VardictError>,
    {
        if !is_split_tile {
            self.flush_before_unsplit_tile(&mut emit)?;
            for row in rows {
                emit(row.payload)?;
            }
            return Ok(());
        }

        if tile_start == original_start {
            self.flush_all_pending(&mut emit)?;
            self.emitted_by_pos.clear();
            self.emitted_sv.clear();
        } else {
            let min_ret = rows
                .iter()
                .map(SplitVarRow::retention_pos)
                .min()
                .unwrap_or(tile_start.0 as i32)
                .min(tile_start.0 as i32);
            let cutoff = min_ret.saturating_sub(SPLIT_VAR_RETENTION_WINDOW_BP);
            self.emitted_by_pos = self.emitted_by_pos.split_off(&cutoff);
        }

        let is_last_split_tile = tile_end == original_end;

        if !self.pending_forward.is_empty() {
            let old_pending = std::mem::take(&mut self.pending_forward);
            for p in old_pending {
                if is_last_split_tile || p.anchor_pos() <= tile_end.0 as i32 {
                    let owned_by_current = rows.iter().any(|r| {
                        r.id == p.id && (r.anchor_pos() <= tile_end.0 as i32 || is_last_split_tile)
                    });
                    if !owned_by_current && !self.is_emitted(&p) {
                        let ret_pos = p.retention_pos();
                        let is_sv = p.is_sv;
                        let id = p.id;
                        emit(p.payload)?;
                        self.record_emitted(ret_pos, is_sv, id);
                    }
                } else {
                    self.pending_forward.push(p);
                }
            }
        }

        let mut newly_emitted: Vec<(i32, bool, SplitVarIdentity)> = Vec::new();
        let mut newly_pending: Vec<SplitVarRow<P>> = Vec::new();
        for row in rows {
            if self.is_emitted(&row) {
                continue;
            }
            if !is_last_split_tile && row.anchor_pos() > tile_end.0 as i32 {
                self.pending_forward.retain(|p| p.id != row.id);
                newly_pending.push(row);
            } else {
                let ret_pos = row.retention_pos();
                let is_sv = row.is_sv;
                let id = row.id;
                emit(row.payload)?;
                newly_emitted.push((ret_pos, is_sv, id));
            }
        }
        self.pending_forward.extend(newly_pending);
        for (ret_pos, is_sv, id) in newly_emitted {
            self.record_emitted(ret_pos, is_sv, id);
        }

        if is_last_split_tile {
            self.flush_all_pending(&mut emit)?;
        }

        Ok(())
    }
}

const MAX_TOTAL_TILES: usize = 10_000_000;

fn validate_total_tiles_ceiling(
    flat_regions: &[crate::regions::Region],
    config_tile_size: Option<u32>,
    tile_span_100k: bool,
) -> Result<(), VardictError> {
    let mut total_tiles: usize = 0;
    for reg in flat_regions {
        if reg.start.0 > reg.end.0 {
            continue;
        }
        let ts = u64::from(effective_tile_size(reg, config_tile_size, tile_span_100k).max(1));
        let count_u64 = (u64::from(reg.end.0) - u64::from(reg.start.0)) / ts + 1;
        total_tiles = usize::try_from(count_u64)
            .ok()
            .and_then(|c| total_tiles.checked_add(c))
            .filter(|&sum| sum <= MAX_TOTAL_TILES)
            .ok_or_else(|| {
                VardictError::Parse(format!(
                    "Tiled region count exceeds maximum allowed ceiling of {MAX_TOTAL_TILES}"
                ))
            })?;
    }
    Ok(())
}

#[inline]
fn effective_tile_size(
    reg: &crate::regions::Region,
    config_tile_size: Option<u32>,
    tile_span_100k: bool,
) -> u32 {
    if let Some(ts) = config_tile_size {
        ts
    } else {
        let untiled_max = if tile_span_100k {
            COMPAT_UNTILED_SPAN_MAX
        } else {
            DEFAULT_UNTILED_SPAN_MAX
        };
        let span = reg.end.0.saturating_sub(reg.start.0).saturating_add(1);
        if span <= untiled_max {
            span.max(1)
        } else {
            DEFAULT_TILE_SIZE
        }
    }
}

/// Post-pileup chain selection for [`run_pipeline_on_records`], mirroring the
/// mode-specific pipelines in VarDictJava's SimpleMode/SomaticMode.
enum PipelineTail {
    /// Splice mode: stop after the pileup (SimpleMode.java returns early).
    Stop,
    /// Full post-pileup pipeline (AbstractMode.java:44-56, VariationRealigner.java:73-90):
    /// adjust_mnp unconditionally, realign_indels under `-k 1`, then find_all_sv + adj_snv.
    Full,
}

/// Splits a colon-delimited BAM specification into non-empty file paths,
/// returning `Err(VardictError::Parse(empty_err))` when no path is present.
/// Preserves single-BAM paths whose directory or filename contains `:` (`AR-17`).
fn parse_colon_bams(spec: &str, empty_err: &str) -> Result<Vec<String>, VardictError> {
    let parts = crate::bam::split_colon_bam_paths(spec);
    if parts.is_empty() {
        return Err(VardictError::Parse(empty_err.to_string()));
    }
    Ok(parts.into_iter().map(str::to_string).collect())
}

/// Per-region pipeline shared by simple, amplicon and somatic modes: query the
/// BAM(s), preprocess the records, optionally load the reference, pile up,
/// then run the post-pileup chain selected by `tail`.
///
/// Multiple `bam_paths` are queried in order and merged before a single
/// preprocessing pass (the somatic combineAnalysis shape).
#[allow(clippy::too_many_arguments)]
fn run_pipeline_on_records(
    bam_paths: &[String],
    chr: &str,
    query_start: crate::types::Pos0,
    query_end: crate::types::Pos0,
    ref_region: Option<&crate::regions::Region>,
    reference: &mut crate::reference::Reference,
    pileup_region: &crate::regions::Region,
    tail: PipelineTail,
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    seed_max_read_length: i32,
    initial_splice: Option<rustc_hash::FxHashSet<String>>,
) -> Result<crate::variations::VariationData, VardictError> {
    run_pipeline_on_records_ext(
        bam_paths,
        chr,
        query_start,
        query_end,
        ref_region,
        reference,
        pileup_region,
        tail,
        config,
        chromosomes_lengths,
        seed_max_read_length,
        initial_splice,
        &[],
        None,
        None,
        None,
        None,
        None,
    )
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct MaxRlStep {
    bam_idx: usize,
    read_start: u32,
    same_start_overlap_before: usize,
    new_max: i32,
}

#[inline]
fn record_read_end(r: &crate::bam::SamRecord, read_start: i32) -> i32 {
    let mut read_end = read_start;
    use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
    for &(len, op) in &r.cigar {
        if matches!(
            op,
            CigarKind::Match
                | CigarKind::Deletion
                | CigarKind::Skip
                | CigarKind::SequenceMatch
                | CigarKind::SequenceMismatch
        ) {
            read_end = read_end.saturating_add(i32::try_from(len).unwrap_or(i32::MAX));
        }
    }
    read_end
}

#[inline]
pub(crate) fn record_overlaps_region(
    r: &crate::bam::SamRecord,
    reg_start: u32,
    reg_end: u32,
) -> bool {
    let read_start = r.alignment_start.map(|p| p.0 as i32).unwrap_or(0);
    let read_end = record_read_end(r, read_start);
    read_start <= reg_end as i32 && read_end > reg_start as i32
}

struct TileSvSketchCollector<'a> {
    sketch: &'a mut crate::sv_graph::TileSvSketch,
    spans: &'a [(u32, crate::types::Pos1, crate::types::Pos1)],
    name_to_tid: &'a indexmap::IndexMap<String, u32>,
}

/// Per-invocation `--sv=local|graph|full` orchestration mode for
/// [`run_pipeline_on_records_ext_with_sa`].
enum LocalSvPipelineMode<'a> {
    /// Single-sample / amplicon / `combineAnalysis` pass: when `config.sv_mode.is_new_engine() && !config.no_sv`,
    /// allocates a tile-local [`crate::sv_local::LocalSvContext`], streams records as
    /// [`crate::sv_collect::SampleColor::Tumor`], and runs [`crate::sv_local::run_local_sv_single`]
    /// in [`PipelineTail::Full`].
    AutoSingle,
    /// Single-sample `--sv=graph|full` tile pass: runs [`Self::AutoSingle`] while also observing
    /// owned records into `sketch`.
    AutoSingleWithSketch { sketch: TileSvSketchCollector<'a> },
    /// Paired somatic pass (Pass 1 Tumor or Pass 2 Normal): streams records into the caller-owned
    /// `ctx` with `color` (plus optional `--sv=graph|full` tile `sketch`) and defers SV
    /// assembly/scoring to [`crate::sv_local::run_local_sv_somatic`] after Pass 2 completes.
    SomaticDeferred {
        ctx: &'a mut crate::sv_local::LocalSvContext,
        color: crate::sv_collect::SampleColor,
        sketch: Option<TileSvSketchCollector<'a>>,
    },
}

/// Snaps split-tile SV collector bounds outward to the parent region's `1,024 bp`
/// ([`crate::sv_collect::DEFAULT_WINDOW_SIZE_BP`]) window grid padded by
/// [`crate::sv_collect::DEFAULT_WINDOW_HALO_BP`] (`128 bp`) so every active window has
/// identical genomic core and capture coordinates under tiled and untiled runs (`Tiled == Untiled`).
#[inline]
fn align_local_sv_tile_bounds(
    raw_start: crate::types::Pos1,
    raw_end: crate::types::Pos1,
    parent_original_start: Option<crate::types::Pos1>,
    parent_original_end: Option<crate::types::Pos1>,
) -> (crate::types::Pos1, crate::types::Pos1) {
    let ws = crate::sv_collect::DEFAULT_WINDOW_SIZE_BP;
    let halo = crate::sv_collect::DEFAULT_WINDOW_HALO_BP;
    let max_wins = crate::sv_collect::MAX_LOGICAL_WINDOWS;

    let unpadded_start = match parent_original_start {
        Some(orig_s) if raw_start.0 > orig_s.0 => {
            let k = (raw_start.0 - orig_s.0) / ws;
            crate::types::Pos1(orig_s.0.saturating_add(k.saturating_mul(ws)))
        }
        Some(orig_s) => orig_s,
        None => raw_start,
    };
    let unpadded_end = match (parent_original_start, parent_original_end) {
        (Some(orig_s), Some(orig_e)) if raw_end.0 >= orig_s.0 && raw_end.0 < orig_e.0 => {
            let k = (raw_end.0 - orig_s.0) / ws;
            let win_hi = orig_s
                .0
                .saturating_add(k.saturating_add(1).saturating_mul(ws))
                .saturating_sub(1);
            crate::types::Pos1(win_hi.min(orig_e.0))
        }
        (_, Some(orig_e)) => crate::types::Pos1(raw_end.0.min(orig_e.0)),
        _ => raw_end,
    };

    let mut sv_start = unpadded_start;
    let mut sv_end = crate::types::Pos1(unpadded_end.0.max(sv_start.0));

    // Pad `sv_start` outward by `DEFAULT_WINDOW_HALO_BP` (`128 bp`) snapped onto the parent
    // `1,024 bp` grid (preserving exact `core_start = tile_start + w * 1,024` grid alignment).
    if let Some(orig_s) = parent_original_start {
        if sv_start.0 > orig_s.0 {
            let padded_lo = sv_start.0.saturating_sub(halo);
            let cand_start = if padded_lo > orig_s.0 {
                let k_pad = (padded_lo - orig_s.0) / ws;
                crate::types::Pos1(orig_s.0.saturating_add(k_pad.saturating_mul(ws)))
            } else {
                orig_s
            };
            let cand_wins = ((sv_end.0 - cand_start.0) / ws).saturating_add(1);
            if cand_wins <= max_wins {
                sv_start = cand_start;
            }
        }
    }

    // Pad `sv_end` outward by `DEFAULT_WINDOW_HALO_BP` (`128 bp`) clamped to `orig_e`.
    if let (Some(_), Some(orig_e)) = (parent_original_start, parent_original_end) {
        if sv_end.0 < orig_e.0 {
            let cand_end = crate::types::Pos1(sv_end.0.saturating_add(halo).min(orig_e.0));
            let cand_wins = ((cand_end.0 - sv_start.0) / ws).saturating_add(1);
            if cand_wins <= max_wins {
                sv_end = cand_end;
            }
        }
    }

    (sv_start, crate::types::Pos1(sv_end.0.max(sv_start.0)))
}

/// Feeds a non-secondary, non-QC-fail mapped read (`(flags & 0x0304) == 0`) that was skipped
/// before [`crate::sv_local::observe_record_for_local_sv`] directly into `ctx.sink_tracker`
/// so `-Q` and `-t` filters never blind the collapsed-repeat sink guard (`Issue #229`).
#[inline]
fn observe_rejected_mapped_for_local_sv_sink(
    ctx: &mut crate::sv_local::LocalSvContext,
    record: &crate::bam::SamRecord,
) {
    if (record.flags & 0x0304) != 0 {
        return;
    }
    if record.reference_name.as_deref() != Some(ctx.collector.chr()) {
        return;
    }
    let Some(pos) = record.alignment_start else {
        return;
    };
    if pos.0 == 0 || u64::from(pos.0) > i32::MAX as u64 {
        return;
    }
    if record.sequence.is_empty() || record.sequence.as_slice() == b"*" {
        return;
    }
    let raw_mapq = record.mapping_quality.unwrap_or(255);
    let _ = ctx.sink_tracker.observe_read(pos, raw_mapq);
}

/// Evaluates amplicon segment ownership (`parse_cigar_with_amp_case_ext` / segment bounds)
/// before admitting `record` into `LocalSvCollector` when `config.amplicon.is_some()`.
#[inline]
fn record_passes_amplicon_sv_gate(
    record: &crate::bam::SamRecord,
    region: &crate::regions::Region,
    amp_params: Option<(i32, f64)>,
    config: &config::Config,
) -> bool {
    let Some((distance_to_amplicon, overlap_fraction)) = amp_params else {
        return true;
    };
    if (record.flags & 0x0004) != 0 {
        return record
            .alignment_start
            .is_some_and(|p| p.0 >= region.start.0 && p.0 <= region.end.0);
    }
    if record.cigar.is_empty() {
        return false;
    }
    let is_mate_ref_equal = crate::bam::mate_reference_is_equal(record);
    !crate::cigar::parse::parse_cigar_with_amp_case_ext(
        &record.cigar,
        record,
        is_mate_ref_equal,
        region,
        distance_to_amplicon,
        overlap_fraction,
        config.compat.eqx_cigar_read_length,
        config.amplicon_single_primer,
    )
}

#[inline]
fn active_local_sv_ctx<'a, 'b>(
    owned: &'a mut Option<crate::sv_local::LocalSvContext>,
    external: &'a mut Option<&'b mut crate::sv_local::LocalSvContext>,
) -> Option<&'a mut crate::sv_local::LocalSvContext>
where
    'b: 'a,
{
    if let Some(ctx) = owned.as_mut() {
        Some(ctx)
    } else {
        external.as_deref_mut()
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal pipeline wrapper forwarding per-tile pre-scan state"
)]
fn run_pipeline_on_records_ext(
    bam_paths: &[String],
    chr: &str,
    query_start: crate::types::Pos0,
    query_end: crate::types::Pos0,
    ref_region: Option<&crate::regions::Region>,
    reference: &mut crate::reference::Reference,
    pileup_region: &crate::regions::Region,
    tail: PipelineTail,
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    seed_max_read_length: i32,
    initial_splice: Option<rustc_hash::FxHashSet<String>>,
    max_rl_steps: &[MaxRlStep],
    post_pileup_max_read_length: Option<i32>,
    parent_original_start: Option<crate::types::Pos1>,
    parent_original_end: Option<crate::types::Pos1>,
    parent_active_bam_limit: Option<usize>,
    parent_live_read_counts: Option<(u64, u64)>,
) -> Result<crate::variations::VariationData, VardictError> {
    run_pipeline_on_records_ext_with_sa(
        bam_paths,
        chr,
        query_start,
        query_end,
        ref_region,
        reference,
        pileup_region,
        tail,
        config,
        chromosomes_lengths,
        seed_max_read_length,
        initial_splice,
        max_rl_steps,
        post_pileup_max_read_length,
        parent_original_start,
        parent_original_end,
        parent_active_bam_limit,
        parent_live_read_counts,
        None,
        LocalSvPipelineMode::AutoSingle,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal pipeline implementation threading SA:Z split-read candidates and LocalSvContext"
)]
fn run_pipeline_on_records_ext_with_sa(
    bam_paths: &[String],
    chr: &str,
    query_start: crate::types::Pos0,
    query_end: crate::types::Pos0,
    ref_region: Option<&crate::regions::Region>,
    reference: &mut crate::reference::Reference,
    pileup_region: &crate::regions::Region,
    tail: PipelineTail,
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    seed_max_read_length: i32,
    initial_splice: Option<rustc_hash::FxHashSet<String>>,
    max_rl_steps: &[MaxRlStep],
    post_pileup_max_read_length: Option<i32>,
    parent_original_start: Option<crate::types::Pos1>,
    parent_original_end: Option<crate::types::Pos1>,
    parent_active_bam_limit: Option<usize>,
    parent_live_read_counts: Option<(u64, u64)>,
    out_sa_candidates: Option<&mut Vec<crate::sv::SaSvCandidate>>,
    local_sv_mode: LocalSvPipelineMode<'_>,
) -> Result<crate::variations::VariationData, VardictError> {
    // Task 4 (streaming feed): one lazy pass per BAM, BAM1-then-BAM2, through
    // a single sequential preprocessor into a single CigarParser. Records are
    // dropped promptly after parsing, so peak memory stays flat in depth —
    // the old `raw_records` Vec held the whole tile. Note: `CigarParser.java:78`
    // calls `initFromScope(scope)` BEFORE the `processor.nextRecord()` loop, so
    // `totalReads` and `duplicateReads` remain 0 at finalization (G2 parity).
    // `?` propagates I/O errors with the same Err semantics as the Vec path;
    // nothing is skipped or unwrapped.
    let local_sv_active = config.sv_mode.is_new_engine() && !config.no_sv;
    let mapped_prefilter = crate::bam::BamPreFilter::from_config(config);
    let (prefilter, hydrator_prefilter) = if local_sv_active {
        let raw_mapped = mapped_prefilter.without_min_mapq();
        (raw_mapped.with_allow_placed_oea(true), raw_mapped)
    } else {
        (mapped_prefilter, mapped_prefilter)
    };
    let amp_sv_params = config
        .amplicon
        .as_deref()
        .map(crate::cigar::parse::parse_amp_param);
    let mut owned_local_sv_ctx: Option<crate::sv_local::LocalSvContext> = None;
    let mut ext_local_sv_ctx: Option<&mut crate::sv_local::LocalSvContext> = None;
    let mut sketch_collector: Option<TileSvSketchCollector<'_>> = None;
    let mut sv_color = crate::sv_collect::SampleColor::Tumor;
    let (sv_start, sv_end) = if local_sv_active {
        match local_sv_mode {
            LocalSvPipelineMode::AutoSingle => {
                let (raw_s, raw_e) =
                    ref_region.map_or((pileup_region.start, pileup_region.end), |rr| {
                        (
                            crate::types::Pos1(rr.start.0.min(pileup_region.start.0)),
                            crate::types::Pos1(rr.end.0.max(pileup_region.end.0)),
                        )
                    });
                let (s, e) = align_local_sv_tile_bounds(
                    raw_s,
                    raw_e,
                    parent_original_start,
                    parent_original_end,
                );
                owned_local_sv_ctx =
                    Some(crate::sv_local::new_local_sv_context(chr, s, e, config)?);
                (s, e)
            }
            LocalSvPipelineMode::AutoSingleWithSketch { sketch } => {
                let (raw_s, raw_e) =
                    ref_region.map_or((pileup_region.start, pileup_region.end), |rr| {
                        (
                            crate::types::Pos1(rr.start.0.min(pileup_region.start.0)),
                            crate::types::Pos1(rr.end.0.max(pileup_region.end.0)),
                        )
                    });
                let (s, e) = align_local_sv_tile_bounds(
                    raw_s,
                    raw_e,
                    parent_original_start,
                    parent_original_end,
                );
                owned_local_sv_ctx =
                    Some(crate::sv_local::new_local_sv_context(chr, s, e, config)?);
                sketch_collector = Some(sketch);
                (s, e)
            }
            LocalSvPipelineMode::SomaticDeferred { ctx, color, sketch } => {
                let bounds = (ctx.collector.tile_start(), ctx.collector.tile_end());
                ext_local_sv_ctx = Some(ctx);
                sv_color = color;
                sketch_collector = sketch;
                bounds
            }
        }
    } else {
        (pileup_region.start, pileup_region.end)
    };
    let main_q_start_1 = query_start.to_one_based().0;
    let main_q_end_1 = query_end.0;

    let mut feeds = Vec::with_capacity(bam_paths.len());
    for path in bam_paths {
        feeds.push(crate::bam::query_region_iter_with_prefilter(
            Path::new(path),
            chr,
            query_start,
            query_end,
            config,
            prefilter,
        )?);
    }

    if let Some(ref_region) = ref_region {
        crate::reference::get_reference(
            ref_region,
            config.max_region_len,
            chromosomes_lengths,
            config,
            reference,
        )?;
    }

    let mut preprocessor = crate::bam::RecordPreprocessor::new();
    let mut parser = crate::cigar::parse::CigarParser::new_mut(
        reference,
        pileup_region,
        config,
        false,
        0,
        0,
        seed_max_read_length,
    );
    parser.set_chr_len(
        u32::try_from(chromosomes_lengths.get(chr).copied().unwrap_or(0)).unwrap_or(u32::MAX),
    );
    parser.split_parent_start = parent_original_start;
    parser.split_parent_end = parent_original_end;
    if let Some(seed_splice) = initial_splice {
        parser.splice = seed_splice;
    }
    let mut step_cursor = 0usize;
    for (idx, mut feed) in feeds
        .into_iter()
        .enumerate()
        .take(parent_active_bam_limit.unwrap_or(usize::MAX))
    {
        preprocessor.reset_for_next_bam();
        parser.reset_for_next_bam();
        while let Some(step) = max_rl_steps.get(step_cursor) {
            if step.bam_idx < idx {
                parser.max_read_length = parser.max_read_length.max(step.new_max);
                step_cursor += 1;
            } else {
                break;
            }
        }
        // Reused record buffer: zero per-read allocation after warmup (the
        // retained-churn slope that OOMs deep tiles).
        let mut r = crate::bam::SamRecord::new();
        let mut any_passed = false;
        let mut cur_pos: Option<u32> = None;
        let mut same_start_ov_idx = 0usize;

        if local_sv_active && sv_start.0 < main_q_start_1 {
            if let Some(bam_path) = bam_paths.get(idx) {
                let left_q_start = sv_start.to_zero_based();
                let left_q_end = crate::types::Pos0(main_q_start_1.saturating_sub(1));
                if left_q_start.0 < left_q_end.0 {
                    let mut left_preproc = crate::bam::RecordPreprocessor::new();
                    let mut left_dedup_hydrator = crate::complex_ref::PreWindowDedupHydrator::new();
                    let mut r_left = crate::bam::SamRecord::new();
                    let mut left_feed = crate::bam::query_region_iter_with_prefilter(
                        Path::new(bam_path),
                        chr,
                        left_q_start,
                        left_q_end,
                        config,
                        prefilter,
                    )?;
                    let handle_left_record =
                        |rec: &crate::bam::SamRecord,
                         left_preproc: &mut crate::bam::RecordPreprocessor,
                         owned_sv: &mut Option<crate::sv_local::LocalSvContext>,
                         ext_sv: &mut Option<&mut crate::sv_local::LocalSvContext>|
                         -> Result<(), VardictError> {
                            if (rec.flags & 0x0004) != 0 {
                                if rec
                                    .alignment_start
                                    .is_some_and(|p| p.0 >= sv_start.0 && p.0 < main_q_start_1)
                                    && record_passes_amplicon_sv_gate(
                                        rec,
                                        pileup_region,
                                        amp_sv_params,
                                        config,
                                    )
                                {
                                    if let Some(sv_ctx) = active_local_sv_ctx(owned_sv, ext_sv) {
                                        crate::sv_local::observe_record_for_local_sv(
                                            sv_ctx, rec, sv_color, config,
                                        );
                                    }
                                }
                                return Ok(());
                            }
                            let passed = left_preproc.preprocess_record(rec, config);
                            let in_left_only = rec
                                .alignment_end
                                .is_some_and(|e| e.0 >= sv_start.0 && e.0 < main_q_start_1);
                            if in_left_only {
                                if let Some(sv_ctx) = active_local_sv_ctx(owned_sv, ext_sv) {
                                    if passed
                                        && record_passes_amplicon_sv_gate(
                                            rec,
                                            pileup_region,
                                            amp_sv_params,
                                            config,
                                        )
                                    {
                                        crate::sv_local::observe_record_for_local_sv(
                                            sv_ctx, rec, sv_color, config,
                                        );
                                    } else {
                                        observe_rejected_mapped_for_local_sv_sink(sv_ctx, rec);
                                    }
                                }
                            }
                            Ok(())
                        };
                    while left_feed.next_into(&mut r_left)? {
                        if (r_left.flags & 0x0004) != 0 {
                            handle_left_record(
                                &r_left,
                                &mut left_preproc,
                                &mut owned_local_sv_ctx,
                                &mut ext_local_sv_ctx,
                            )?;
                        } else {
                            let handled_ext = left_dedup_hydrator.maybe_hydrate_record(
                                &r_left,
                                parent_original_start.map(|p| p.0),
                                sv_start.0,
                                Some(bam_path.as_str()),
                                chr,
                                config,
                                hydrator_prefilter,
                                |ext_rec| {
                                    handle_left_record(
                                        ext_rec,
                                        &mut left_preproc,
                                        &mut owned_local_sv_ctx,
                                        &mut ext_local_sv_ctx,
                                    )
                                },
                            )?;
                            if !handled_ext {
                                handle_left_record(
                                    &r_left,
                                    &mut left_preproc,
                                    &mut owned_local_sv_ctx,
                                    &mut ext_local_sv_ctx,
                                )?;
                            }
                        }
                    }
                }
            }
        }

        let mut handle_record = |r: &crate::bam::SamRecord,
                                 preprocessor: &mut crate::bam::RecordPreprocessor,
                                 parser: &mut crate::cigar::parse::CigarParser<'_>,
                                 any_passed: &mut bool,
                                 owned_sv: &mut Option<crate::sv_local::LocalSvContext>,
                                 ext_sv: &mut Option<&mut crate::sv_local::LocalSvContext>|
         -> Result<(), VardictError> {
            if local_sv_active && (r.flags & 0x0004) != 0 {
                if record_passes_amplicon_sv_gate(r, pileup_region, amp_sv_params, config) {
                    if let Some(sv_ctx) = active_local_sv_ctx(owned_sv, ext_sv) {
                        crate::sv_local::observe_record_for_local_sv(sv_ctx, r, sv_color, config);
                    }
                }
                return Ok(());
            }
            let passes_min_mapq = config
                .map_qual
                .is_none_or(|min_mq| u32::from(r.mapping_quality.unwrap_or(255)) >= min_mq);
            if passes_min_mapq
                && !max_rl_steps.is_empty()
                && record_overlaps_region(r, pileup_region.start.0, pileup_region.end.0)
            {
                let r_start = r.alignment_start.map(|p| p.0).unwrap_or(0);
                if cur_pos != Some(r_start) {
                    cur_pos = Some(r_start);
                    same_start_ov_idx = 0;
                }
                while let Some(step) = max_rl_steps.get(step_cursor) {
                    if (
                        step.bam_idx,
                        step.read_start,
                        step.same_start_overlap_before,
                    ) <= (idx, r_start, same_start_ov_idx)
                    {
                        parser.max_read_length = parser.max_read_length.max(step.new_max);
                        step_cursor += 1;
                    } else {
                        break;
                    }
                }
                same_start_ov_idx += 1;
            }
            let in_main_sv_domain = r.alignment_end.is_none_or(|e| e.0 >= main_q_start_1);
            if preprocessor.preprocess_record(r, config) {
                *any_passed = true;
                if local_sv_active && in_main_sv_domain {
                    if let Some(sv_ctx) = active_local_sv_ctx(owned_sv, ext_sv) {
                        if record_passes_amplicon_sv_gate(r, pileup_region, amp_sv_params, config) {
                            crate::sv_local::observe_record_for_local_sv(
                                sv_ctx, r, sv_color, config,
                            );
                            if let Some(ref mut sk_col) = sketch_collector {
                                if let Some(aln_start) = r.alignment_start {
                                    if sk_col.spans.iter().any(|&(prev_end, lo, hi)| {
                                        crate::sv_graph::record_in_owned_span(r, prev_end, lo, hi)
                                    }) {
                                        let sink_tripped =
                                            sv_ctx.sink_tracker.check_pos(aln_start).is_some();
                                        let is_tumor =
                                            sv_color == crate::sv_collect::SampleColor::Tumor;
                                        let record_full_oea =
                                            config.sv_mode == crate::config::SvMode::Full;
                                        let name_map = sk_col.name_to_tid;
                                        sk_col.sketch.observe_record(
                                            r,
                                            is_tumor,
                                            record_full_oea,
                                            sink_tripped,
                                            |name| name_map.get(name).copied(),
                                        );
                                    }
                                }
                            }
                        } else {
                            observe_rejected_mapped_for_local_sv_sink(sv_ctx, r);
                        }
                    }
                }
                parser.parse_cigar(r)?;
            } else if local_sv_active && in_main_sv_domain {
                if let Some(sv_ctx) = active_local_sv_ctx(owned_sv, ext_sv) {
                    observe_rejected_mapped_for_local_sv_sink(sv_ctx, r);
                }
            }
            Ok(())
        };

        if config.is_long_read_preset() && !config.no_sv {
            if let (Some(orig_start), Some(bam_path)) = (parent_original_start, bam_paths.get(idx))
            {
                if pileup_region.start.0 > orig_start.0 {
                    let look_lo_1 = crate::types::Pos1(
                        pileup_region
                            .start
                            .0
                            .saturating_sub(crate::sv::SA_SPLIT_TILE_LEFT_LOOKBACK_BP)
                            .max(orig_start.0),
                    );
                    let look_q_start = look_lo_1.to_zero_based();
                    let look_q_end = pileup_region.start.to_zero_based();
                    if look_q_start.0 < look_q_end.0 {
                        let mut look_preproc = crate::bam::RecordPreprocessor::new();
                        let mut r_look = crate::bam::SamRecord::new();
                        let mut look_feed = crate::bam::query_region_iter_with_prefilter(
                            Path::new(bam_path),
                            chr,
                            look_q_start,
                            look_q_end,
                            config,
                            mapped_prefilter,
                        )?;
                        while look_feed.next_into(&mut r_look)? {
                            if look_preproc.preprocess_record(&r_look, config) {
                                parser.collect_pre_seam_sa_record(&r_look);
                            }
                        }
                    }
                }
            }
        }

        if feed.next_into(&mut r)? {
            // Issue F Part C (`> 1 Mbp` tile boundary `-t` / `dedup` continuity):
            // share `PreWindowDedupHydrator` with `complex_ref.rs` so same-start duplicate
            // groups crossing `pileup_region.start > orig_start` are replayed identically.
            let mut dedup_hydrator = crate::complex_ref::PreWindowDedupHydrator::new();
            loop {
                // When local SV is active, placed OEA (`0x0004`) short-circuits directly into
                // `sv_local` BEFORE `PreWindowDedupHydrator`, `max_rl_steps`, `preprocess_record`,
                // and `parse_cigar`, leaving mapped pileup, depth, and duplicate statistics untouched.
                if local_sv_active && (r.flags & 0x0004) != 0 {
                    if record_passes_amplicon_sv_gate(&r, pileup_region, amp_sv_params, config) {
                        if let Some(sv_ctx) =
                            active_local_sv_ctx(&mut owned_local_sv_ctx, &mut ext_local_sv_ctx)
                        {
                            crate::sv_local::observe_record_for_local_sv(
                                sv_ctx, &r, sv_color, config,
                            );
                        }
                    }
                } else {
                    let main_dedup_orig_start = parent_original_start.map(|p| p.0).or_else(|| {
                        (local_sv_active && sv_start.0 < main_q_start_1).then_some(sv_start.0)
                    });
                    let handled_via_ext = dedup_hydrator.maybe_hydrate_record(
                        &r,
                        main_dedup_orig_start,
                        pileup_region.start.0,
                        bam_paths.get(idx).map(String::as_str),
                        chr,
                        config,
                        hydrator_prefilter,
                        |ext_rec| {
                            handle_record(
                                ext_rec,
                                &mut preprocessor,
                                &mut parser,
                                &mut any_passed,
                                &mut owned_local_sv_ctx,
                                &mut ext_local_sv_ctx,
                            )
                        },
                    )?;
                    if !handled_via_ext {
                        handle_record(
                            &r,
                            &mut preprocessor,
                            &mut parser,
                            &mut any_passed,
                            &mut owned_local_sv_ctx,
                            &mut ext_local_sv_ctx,
                        )?;
                    }
                }
                if !feed.next_into(&mut r)? {
                    break;
                }
            }
        }

        if local_sv_active && sv_end.0 > main_q_end_1 {
            if let Some(bam_path) = bam_paths.get(idx) {
                let right_q_start =
                    crate::types::Pos1(main_q_end_1.saturating_add(1)).to_zero_based();
                let right_q_end = crate::types::Pos0(sv_end.0);
                if right_q_start.0 < right_q_end.0 {
                    let mut right_preproc = crate::bam::RecordPreprocessor::new();
                    if config.dedup {
                        right_preproc.first_matching_position =
                            preprocessor.first_matching_position;
                        right_preproc
                            .duplicates
                            .clone_from(&preprocessor.duplicates);
                    }
                    let mut r_right = crate::bam::SamRecord::new();
                    let mut right_feed = crate::bam::query_region_iter_with_prefilter(
                        Path::new(bam_path),
                        chr,
                        right_q_start,
                        right_q_end,
                        config,
                        prefilter,
                    )?;
                    while right_feed.next_into(&mut r_right)? {
                        if r_right.alignment_start.is_some_and(|s| s.0 <= main_q_end_1) {
                            continue;
                        }
                        if (r_right.flags & 0x0004) != 0 {
                            if record_passes_amplicon_sv_gate(
                                &r_right,
                                pileup_region,
                                amp_sv_params,
                                config,
                            ) {
                                if let Some(sv_ctx) = active_local_sv_ctx(
                                    &mut owned_local_sv_ctx,
                                    &mut ext_local_sv_ctx,
                                ) {
                                    crate::sv_local::observe_record_for_local_sv(
                                        sv_ctx, &r_right, sv_color, config,
                                    );
                                }
                            }
                        } else {
                            let passed = right_preproc.preprocess_record(&r_right, config);
                            if let Some(sv_ctx) =
                                active_local_sv_ctx(&mut owned_local_sv_ctx, &mut ext_local_sv_ctx)
                            {
                                if passed
                                    && record_passes_amplicon_sv_gate(
                                        &r_right,
                                        pileup_region,
                                        amp_sv_params,
                                        config,
                                    )
                                {
                                    crate::sv_local::observe_record_for_local_sv(
                                        sv_ctx, &r_right, sv_color, config,
                                    );
                                } else {
                                    observe_rejected_mapped_for_local_sv_sink(sv_ctx, &r_right);
                                }
                            }
                        }
                    }
                }
            }
        }

        // Ports RecordPreprocessor.java:57-64 (`if (record == null)` advances at most one reader).
        // On split tiles (`parent_active_bam_limit.is_some()`), the parent-region pre-scan has
        // already computed the active reader limit across the full parent region (`AR-9`).
        if parent_active_bam_limit.is_none() && idx > 0 && !any_passed {
            break;
        }
    }
    if let (Some(sv_ctx), Some(sk_col)) = (owned_local_sv_ctx.as_ref(), sketch_collector.as_mut()) {
        sk_col
            .sketch
            .prune_sunk_bins(|pos| sv_ctx.sink_tracker.check_pos(pos).is_some());
    }
    if config.compat.live_duprate {
        if let Some((parent_total, parent_dup)) = parent_live_read_counts {
            parser.set_live_read_counts(parent_total, parent_dup);
        } else {
            parser.set_live_read_counts(preprocessor.total_reads, preprocessor.duplicate_reads);
        }
    }
    let (mut sa_candidates, _sa_seen_votes) = parser.take_sa_state();
    let mut var_data = parser.into_variation_data_unrebalanced();
    var_data.split_parent_end = parent_original_end;
    if let Some(post_max) = post_pileup_max_read_length {
        var_data.max_read_length = var_data.max_read_length.max(post_max);
    }
    let chr_len = u32::try_from(*chromosomes_lengths.get(chr).unwrap_or(&0)).unwrap_or(u32::MAX);

    match tail {
        PipelineTail::Stop => {}
        PipelineTail::Full => {
            crate::realign::adjust_mnp(
                reference,
                chr,
                chr_len,
                pileup_region,
                config,
                &mut var_data,
            );
            if config.realign == 1 {
                crate::realign::realign_indels(
                    Some(bam_paths),
                    reference,
                    chr,
                    chr_len,
                    pileup_region,
                    config,
                    &mut var_data,
                );
            }
            if local_sv_active {
                if config.is_long_read_preset() {
                    crate::sv::plant_sa_split_candidates(
                        &mut var_data,
                        &mut sa_candidates,
                        reference,
                        chr,
                        chr_len,
                        config,
                    )?;
                }
                if let Some(ref sv_ctx) = owned_local_sv_ctx {
                    crate::sv_local::run_local_sv_single(
                        sv_ctx,
                        &mut var_data,
                        reference,
                        chr,
                        chr_len,
                        config,
                    )?;
                }
            } else {
                crate::sv::find_all_sv_paths_with_sa(
                    &mut var_data,
                    &mut sa_candidates,
                    bam_paths,
                    reference,
                    chr,
                    chr_len,
                    pileup_region,
                    config,
                    chromosomes_lengths,
                )?;
            }
            crate::realign::adj_snv(reference, chr, config, &mut var_data);
        }
    }
    if let Some(dst) = out_sa_candidates {
        *dst = sa_candidates;
    }
    var_data.finalize_overlap_strand_rebalance();
    Ok(var_data)
}

type MultiTileKey = (String, u32, u32, u32, u32);

#[inline]
fn multi_tile_key(t: &crate::regions::Tile) -> MultiTileKey {
    (
        t.chr.clone(),
        t.original_start.0,
        t.original_end.0,
        t.start.0,
        t.end.0,
    )
}

/// Disjoint `alignment_start` band width (`250,000 bp`) for parallel multi-tile `maxReadLength` pre-scanning (`AR-01`).
const PRESCAN_BAND_BP: u32 = 250_000;
/// Per-band candidate payload cap (`4 MiB`); exceeding this falls back to zero-retention sequential band replay (`AR-03`).
const MAX_BAND_CANDIDATE_BYTES: usize = 4 * 1024 * 1024;
/// Sliding parent-region FASTA fetch window (`128 KiB`) used when a band candidate requires `CigarModifier` reference context.
const REF_SCAN_WINDOW_BP: u32 = 128 * 1024;
/// Streaming FASTA chunk size (`64 KiB`) when scanning unindexed parent-region bases for a `12 bp` seed (`AR-05`).
const SEED_SCAN_CHUNK_BP: u32 = 64 * 1024;
/// Maximum memoized `12 bp` seed multiplicity entries (`65,536`) before clearing the per-region cache.
const MAX_SEED12_MEMO_ENTRIES: usize = 65_536;
/// Maximum non-`ACGT` `12 bp` seed entries (`262,144`) retained in the `LazySeed12Index` side-map before falling back to chunked scan (`AR-05`).
const MAX_NON_ACGT_SEED12_ENTRIES: usize = 262_144;

#[derive(Clone, Copy, Debug)]
struct LoadedIntervalMeta {
    sequence_start: u32,
    sequence_end: u32,
    stored_end: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Seed12Multiplicity {
    Absent,
    Unique(u32),
    Multiple,
}

struct LazySeed12Index {
    indexed_intervals_len: usize,
    acgt_counts: Vec<u8>,
    non_acgt: rustc_hash::FxHashMap<[u8; 12], Seed12Multiplicity>,
    non_acgt_complete: bool,
}

#[inline]
fn acgt_bits(b: u8) -> Option<u32> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[inline]
fn encode_acgt12(kmer: &[u8; 12]) -> Option<usize> {
    let mut code = 0u32;
    for &b in kmer {
        code = (code << 2) | acgt_bits(b)?;
    }
    Some(code as usize)
}

/// Bounded-memory reference + 12-mer seed scanner for multi-tile `max_read_length` pre-scan.
/// Preserves the exact unpadded parent-region seed scope of an untiled run while keeping
/// at most a `128 KiB` sliding reference window, `64 KiB` seed-scan chunk, and (only on the
/// 2nd+ parent-wide miss) a lazy `4 MiB` 2-bit `ACGT` + `'N'` side-map 12-mer index (`AR-05`).
struct BoundedParentRefScanner {
    chr: String,
    chr_len: u32,
    total_ext: u32,
    reg_start: u32,
    reg_end: u32,
    is_long_read: bool,
    fasta_path: std::path::PathBuf,
    loaded_intervals: Vec<LoadedIntervalMeta>,
    window_interval_idx: Option<usize>,
    window_start: u32,
    window_end: u32,
    window_last_indexed: u32,
    window_bases: std::sync::Arc<[u8]>,
    seed12_memo: rustc_hash::FxHashMap<[u8; 12], (usize, Seed12Multiplicity)>,
    parent_misses: u32,
    seed12_index: Option<LazySeed12Index>,
}

impl BoundedParentRefScanner {
    fn new(
        reg: &crate::regions::Region,
        chromosomes_lengths: &HashMap<String, usize>,
        config: &config::Config,
    ) -> Self {
        let fallback_len = u32::try_from(chromosomes_lengths.get(&reg.chr).copied().unwrap_or(0))
            .unwrap_or(u32::MAX);
        let chr_len = crate::reference::resolve_contig_len(&reg.chr, fallback_len, config);
        let total_ext = (config.extension.max(0) as u32).saturating_add(config.max_region_len);
        Self {
            chr: reg.chr.clone(),
            chr_len,
            total_ext,
            reg_start: reg.start.0,
            reg_end: reg.end.0,
            is_long_read: config.is_long_read_preset(),
            fasta_path: std::path::PathBuf::from(&config.reference),
            loaded_intervals: Vec::new(),
            window_interval_idx: None,
            window_start: 0,
            window_end: 0,
            window_last_indexed: 0,
            window_bases: std::sync::Arc::from(&b""[..]),
            seed12_memo: rustc_hash::FxHashMap::default(),
            parent_misses: 0,
            seed12_index: None,
        }
    }

    /// Releases per-region transient caches (`4 MiB` `LazySeed12Index`, `seed12_memo`, and
    /// `128 KiB` `window_bases`) once a region's final band finishes for a BAM while keeping
    /// `loaded_intervals` metadata intact for subsequent colon-joined BAMs.
    fn evict_transient_caches(&mut self) {
        self.seed12_index = None;
        self.parent_misses = 0;
        self.seed12_memo.clear();
        self.seed12_memo.shrink_to_fit();
        self.window_interval_idx = None;
        self.window_start = 0;
        self.window_end = 0;
        self.window_last_indexed = 0;
        self.window_bases = std::sync::Arc::from(&b""[..]);
    }

    #[cfg(test)]
    fn has_transient_caches(&self) -> bool {
        self.seed12_index.is_some() || !self.seed12_memo.is_empty() || !self.window_bases.is_empty()
    }

    #[inline]
    fn last_indexed_pos(&self, iv: &LoadedIntervalMeta) -> u32 {
        if self.chr_len == iv.sequence_end {
            iv.sequence_end.saturating_sub(16)
        } else {
            iv.stored_end
        }
    }

    fn ensure_interval_loaded(&mut self, start_val: u32, end_val: u32) {
        let sequence_start = start_val.saturating_sub(self.total_ext).max(1);
        let end_ext = end_val.saturating_add(self.total_ext);
        let sequence_end = if self.chr_len > 0 && end_ext > self.chr_len {
            self.chr_len
        } else {
            end_ext
        };
        if self
            .loaded_intervals
            .iter()
            .any(|iv| sequence_start >= iv.sequence_start && sequence_end <= iv.sequence_end)
        {
            return;
        }
        let stored_end = if self.chr_len == sequence_end {
            sequence_end
        } else if sequence_end.saturating_sub(sequence_start) >= 17 {
            sequence_end - 17
        } else {
            sequence_start.saturating_sub(1)
        };
        self.loaded_intervals.push(LoadedIntervalMeta {
            sequence_start,
            sequence_end,
            stored_end,
        });
    }

    fn ensure_long_read_overhang_intervals_loaded(&mut self, need_start: u32, need_end: u32) {
        if !self.is_long_read || self.chr_len == 0 || need_end == 0 {
            return;
        }
        let req_lo = need_start.max(1).min(self.chr_len);
        let req_hi = need_end.max(req_lo).min(self.chr_len);

        let mut exposed: Vec<(u32, u32)> = self
            .loaded_intervals
            .iter()
            .filter(|iv| iv.stored_end >= iv.sequence_start)
            .map(|iv| (iv.sequence_start, iv.stored_end))
            .collect();
        exposed.sort_unstable_by_key(|&(s, _)| s);
        let mut merged: Vec<(u32, u32)> = Vec::with_capacity(exposed.len());
        for (s, e) in exposed {
            if let Some(last) = merged.last_mut() {
                if s <= last.1.saturating_add(1) {
                    last.1 = last.1.max(e);
                    continue;
                }
            }
            merged.push((s, e));
        }
        if merged.iter().any(|&(s, e)| req_lo >= s && req_hi <= e) {
            return;
        }

        let mut gaps: Vec<(u32, u32)> = Vec::with_capacity(merged.len().saturating_add(1));
        if merged.is_empty() {
            gaps.push((1, self.chr_len));
        } else {
            if let Some(&(first_s, _)) = merged.first() {
                if first_s > 1 {
                    gaps.push((1, first_s - 1));
                }
            }
            for pair in merged.windows(2) {
                if let [(_, prev_e), (next_s, _)] = *pair {
                    if prev_e.saturating_add(1) < next_s {
                        gaps.push((prev_e + 1, next_s - 1));
                    }
                }
            }
            if let Some(&(_, last_e)) = merged.last() {
                if last_e < self.chr_len {
                    gaps.push((last_e + 1, self.chr_len));
                }
            }
        }

        for (bound_lo, bound_hi) in gaps {
            let Some((chunk_lo, chunk_hi)) = crate::reference::quantize_overhang_span(
                bound_lo,
                bound_hi,
                req_lo,
                req_hi,
                self.chr_len,
            ) else {
                continue;
            };

            let sequence_end = chunk_hi.saturating_add(17).min(self.chr_len);
            let stored_end = if sequence_end == self.chr_len {
                sequence_end
            } else {
                chunk_hi
            };
            self.loaded_intervals.push(LoadedIntervalMeta {
                sequence_start: chunk_lo,
                sequence_end,
                stored_end,
            });
        }
    }

    fn slice_for_read(
        &mut self,
        read_start: i32,
        span_end: i32,
        ext_start_i32: i32,
        ext_end_i32: i32,
    ) -> Result<(std::sync::Arc<[u8]>, i32), VardictError> {
        if self.loaded_intervals.is_empty() {
            self.ensure_interval_loaded(self.reg_start, self.reg_end);
        }
        if self.is_long_read && !self.fasta_path.as_os_str().is_empty() {
            let need_lo = u32::try_from(ext_start_i32.min(read_start).max(1))
                .unwrap_or(1)
                .saturating_sub(16)
                .max(1);
            let need_hi = u32::try_from(ext_end_i32.max(span_end).max(1))
                .unwrap_or(1)
                .saturating_add(16);
            self.ensure_long_read_overhang_intervals_loaded(need_lo, need_hi);
        }

        let candidates = || {
            self.loaded_intervals.iter().enumerate().map(|(idx, iv)| {
                let lr_start = iv.sequence_start as i32;
                let lr_end = iv.stored_end.saturating_add(1) as i32;
                (idx, *iv, lr_start, lr_end)
            })
        };
        let single_hit = candidates()
            .find(|&(_, _, lr_start, lr_end)| ext_start_i32 >= lr_start && ext_end_i32 <= lr_end);
        let (iv_idx, bound_lo, bound_hi, last_indexed) = if let Some((idx, iv, _, _)) = single_hit {
            if iv.stored_end < iv.sequence_start {
                return Ok((std::sync::Arc::from(&b""[..]), iv.sequence_start as i32));
            }
            (
                idx,
                iv.sequence_start,
                iv.stored_end,
                self.last_indexed_pos(&iv),
            )
        } else if self.is_long_read && self.loaded_intervals.len() > 1 {
            let mut exposed: Vec<(u32, u32)> = self
                .loaded_intervals
                .iter()
                .filter(|iv| iv.stored_end >= iv.sequence_start)
                .map(|iv| (iv.sequence_start, iv.stored_end))
                .collect();
            exposed.sort_unstable_by_key(|&(s, _)| s);
            let mut merged: Vec<(u32, u32)> = Vec::with_capacity(exposed.len());
            for (s, e) in exposed {
                if let Some(last) = merged.last_mut() {
                    if s <= last.1.saturating_add(1) {
                        last.1 = last.1.max(e);
                        continue;
                    }
                }
                merged.push((s, e));
            }
            let r_lo = u32::try_from(read_start.max(1)).unwrap_or(1);
            let r_hi = u32::try_from(span_end.max(read_start).max(1)).unwrap_or(1);
            let Some(&(c_lo, c_hi)) = merged
                .iter()
                .find(|&&(s, e)| s <= r_hi && e >= r_lo)
                .or_else(|| merged.first())
            else {
                return Ok((std::sync::Arc::from(&b""[..]), 1));
            };
            let c_last_idx = if c_hi == self.chr_len {
                c_hi.saturating_sub(16)
            } else {
                c_hi
            };
            (usize::MAX, c_lo, c_hi, c_last_idx)
        } else {
            let chosen = candidates()
                .find(|&(_, _, lr_start, lr_end)| read_start >= lr_start && span_end <= lr_end)
                .or_else(|| {
                    candidates().find(|&(_, _, lr_start, lr_end)| {
                        span_end > lr_start && read_start < lr_end
                    })
                })
                .or_else(|| candidates().next());
            let Some((idx, iv, _, _)) = chosen else {
                return Ok((std::sync::Arc::from(&b""[..]), 1));
            };
            if iv.stored_end < iv.sequence_start {
                return Ok((std::sync::Arc::from(&b""[..]), iv.sequence_start as i32));
            }
            (
                idx,
                iv.sequence_start,
                iv.stored_end,
                self.last_indexed_pos(&iv),
            )
        };

        let req_start =
            (ext_start_i32.saturating_sub(self.total_ext as i32)).max(bound_lo as i32) as u32;
        let req_end =
            (ext_end_i32.saturating_add(self.total_ext as i32)).min(bound_hi as i32) as u32;
        let req_end = req_end.max(req_start).min(bound_hi);

        if self.window_interval_idx != Some(iv_idx)
            || req_start < self.window_start
            || req_end > self.window_end
        {
            let w_start = req_start.saturating_sub(4096).max(bound_lo);
            let w_end = w_start
                .saturating_add(REF_SCAN_WINDOW_BP - 1)
                .max(req_end.saturating_add(4096))
                .min(bound_hi);
            let mut bases = crate::reference::fetch_subsequence(
                &self.fasta_path,
                &self.chr,
                crate::types::Pos1(w_start),
                crate::types::Pos1(w_end),
            )?;
            for b in &mut bases {
                b.make_ascii_uppercase();
            }
            self.window_interval_idx = Some(iv_idx);
            self.window_start = w_start;
            self.window_end = w_end;
            self.window_last_indexed = last_indexed;
            self.window_bases = std::sync::Arc::from(bases);
        }

        Ok((
            std::sync::Arc::clone(&self.window_bases),
            self.window_start as i32,
        ))
    }

    fn memoize_seed12(&mut self, seed12: [u8; 12], n_intervals: usize, mult: Seed12Multiplicity) {
        if self.seed12_memo.len() >= MAX_SEED12_MEMO_ENTRIES {
            self.seed12_memo.clear();
        }
        self.seed12_memo.insert(seed12, (n_intervals, mult));
    }

    fn scan_intervals_for_seed12(
        &self,
        seed12: &[u8; 12],
    ) -> Result<Seed12Multiplicity, VardictError> {
        let mut mult = Seed12Multiplicity::Absent;
        'intervals: for (iv_idx, &iv) in self.loaded_intervals.iter().enumerate() {
            let last_indexed_pos = self.last_indexed_pos(&iv);
            if last_indexed_pos < iv.sequence_start {
                continue;
            }
            let prev_slice = self.loaded_intervals.get(..iv_idx).unwrap_or(&[]);
            let mut chunk_start = iv.sequence_start;
            while chunk_start <= last_indexed_pos {
                let chunk_last_pos = chunk_start
                    .saturating_add(SEED_SCAN_CHUNK_BP - 1)
                    .min(last_indexed_pos);
                let fetch_end = chunk_last_pos.saturating_add(11).min(iv.sequence_end);
                let mut chunk_bases = crate::reference::fetch_subsequence(
                    &self.fasta_path,
                    &self.chr,
                    crate::types::Pos1(chunk_start),
                    crate::types::Pos1(fetch_end),
                )?;
                for b in &mut chunk_bases {
                    b.make_ascii_uppercase();
                }
                let n_pos = (chunk_last_pos - chunk_start + 1) as usize;
                for i in 0..n_pos {
                    let Some(kmer) = chunk_bases.get(i..i + 12) else {
                        break;
                    };
                    if kmer != seed12 {
                        continue;
                    }
                    let pos = chunk_start + i as u32;
                    if prev_slice
                        .iter()
                        .any(|prev| pos >= prev.sequence_start && pos <= prev.stored_end)
                    {
                        continue;
                    }
                    mult = match mult {
                        Seed12Multiplicity::Absent => Seed12Multiplicity::Unique(pos),
                        Seed12Multiplicity::Unique(_) | Seed12Multiplicity::Multiple => {
                            Seed12Multiplicity::Multiple
                        }
                    };
                    if mult == Seed12Multiplicity::Multiple {
                        break 'intervals;
                    }
                }
                if chunk_last_pos == last_indexed_pos {
                    break;
                }
                chunk_start = chunk_last_pos + 1;
            }
        }
        Ok(mult)
    }

    fn ensure_seed12_indexed(&mut self) -> Result<(), VardictError> {
        if self.seed12_index.is_none() {
            self.seed12_index = Some(LazySeed12Index {
                indexed_intervals_len: 0,
                acgt_counts: vec![0u8; 4 * 1024 * 1024],
                non_acgt: rustc_hash::FxHashMap::default(),
                non_acgt_complete: true,
            });
        }
        let total_ivs = self.loaded_intervals.len();
        let start_iv = self
            .seed12_index
            .as_ref()
            .map_or(0, |idx| idx.indexed_intervals_len);
        for iv_idx in start_iv..total_ivs {
            let Some(&iv) = self.loaded_intervals.get(iv_idx) else {
                break;
            };
            let last_indexed_pos = self.last_indexed_pos(&iv);
            if last_indexed_pos >= iv.sequence_start {
                let mut chunk_start = iv.sequence_start;
                while chunk_start <= last_indexed_pos {
                    let chunk_last_pos = chunk_start
                        .saturating_add(SEED_SCAN_CHUNK_BP - 1)
                        .min(last_indexed_pos);
                    let fetch_end = chunk_last_pos.saturating_add(11).min(iv.sequence_end);
                    let mut chunk_bases = crate::reference::fetch_subsequence(
                        &self.fasta_path,
                        &self.chr,
                        crate::types::Pos1(chunk_start),
                        crate::types::Pos1(fetch_end),
                    )?;
                    for b in &mut chunk_bases {
                        b.make_ascii_uppercase();
                    }
                    let n_pos = (chunk_last_pos - chunk_start + 1) as usize;
                    let prev_slice = self.loaded_intervals.get(..iv_idx).unwrap_or(&[]);
                    let mut rolling_code = 0u32;
                    let mut valid_run = 0u32;
                    for (bi, &b) in chunk_bases.iter().enumerate() {
                        if let Some(bits) = acgt_bits(b) {
                            rolling_code = ((rolling_code << 2) | bits) & 0xFF_FFFF;
                            valid_run = valid_run.saturating_add(1);
                        } else {
                            valid_run = 0;
                        }
                        if bi < 11 {
                            continue;
                        }
                        let i = bi - 11;
                        if i >= n_pos {
                            break;
                        }
                        let pos = chunk_start + i as u32;
                        if prev_slice
                            .iter()
                            .any(|prev| pos >= prev.sequence_start && pos <= prev.stored_end)
                        {
                            continue;
                        }
                        if let Some(idx_mut) = self.seed12_index.as_mut() {
                            if valid_run >= 12 {
                                let code = rolling_code as usize;
                                let shift = (code & 3) << 1;
                                if let Some(slot) = idx_mut.acgt_counts.get_mut(code >> 2) {
                                    let cur = (*slot >> shift) & 0b11;
                                    if cur < 2 {
                                        *slot = (*slot & !(0b11 << shift)) | ((cur + 1) << shift);
                                    }
                                }
                            } else if let Some(kmer_slice) = chunk_bases.get(i..i + 12) {
                                if let Ok(kmer) = <[u8; 12]>::try_from(kmer_slice) {
                                    if let Some(cur) = idx_mut.non_acgt.get_mut(&kmer) {
                                        *cur = match *cur {
                                            Seed12Multiplicity::Absent => {
                                                Seed12Multiplicity::Unique(pos)
                                            }
                                            Seed12Multiplicity::Unique(_)
                                            | Seed12Multiplicity::Multiple => {
                                                Seed12Multiplicity::Multiple
                                            }
                                        };
                                    } else if idx_mut.non_acgt.len() < MAX_NON_ACGT_SEED12_ENTRIES {
                                        idx_mut
                                            .non_acgt
                                            .insert(kmer, Seed12Multiplicity::Unique(pos));
                                    } else {
                                        idx_mut.non_acgt_complete = false;
                                    }
                                }
                            }
                        }
                    }
                    if chunk_last_pos == last_indexed_pos {
                        break;
                    }
                    chunk_start = chunk_last_pos + 1;
                }
            }
            if let Some(idx_mut) = self.seed12_index.as_mut() {
                idx_mut.indexed_intervals_len = iv_idx + 1;
            }
        }
        Ok(())
    }

    fn locate_unique_in_local_band(
        &self,
        seed12: &[u8; 12],
        local_lo: u32,
        band_hi: u32,
    ) -> Result<Option<u32>, VardictError> {
        if self.window_interval_idx.is_some()
            && local_lo >= self.window_start
            && band_hi.saturating_add(11) <= self.window_end
        {
            let eff_hi = band_hi.min(self.window_last_indexed);
            if local_lo <= eff_hi {
                let start_off = (local_lo - self.window_start) as usize;
                let end_off = (eff_hi - self.window_start) as usize + 12;
                if let Some(sub) = self.window_bases.get(start_off..end_off) {
                    for (off, w) in sub.windows(12).enumerate() {
                        if w == seed12 {
                            return Ok(Some(local_lo + off as u32));
                        }
                    }
                }
            }
            return Ok(None);
        }
        for (iv_idx, &iv) in self.loaded_intervals.iter().enumerate() {
            let last_indexed_pos = self.last_indexed_pos(&iv);
            let scan_lo = local_lo.max(iv.sequence_start);
            let scan_hi = band_hi.min(last_indexed_pos);
            if scan_lo > scan_hi {
                continue;
            }
            let prev_slice = self.loaded_intervals.get(..iv_idx).unwrap_or(&[]);
            let mut chunk_start = scan_lo;
            while chunk_start <= scan_hi {
                let chunk_last_pos = chunk_start
                    .saturating_add(SEED_SCAN_CHUNK_BP - 1)
                    .min(scan_hi);
                let fetch_end = chunk_last_pos.saturating_add(11).min(iv.sequence_end);
                let mut chunk_bases = crate::reference::fetch_subsequence(
                    &self.fasta_path,
                    &self.chr,
                    crate::types::Pos1(chunk_start),
                    crate::types::Pos1(fetch_end),
                )?;
                for b in &mut chunk_bases {
                    b.make_ascii_uppercase();
                }
                let n_pos = (chunk_last_pos - chunk_start + 1) as usize;
                for i in 0..n_pos {
                    let Some(kmer) = chunk_bases.get(i..i + 12) else {
                        break;
                    };
                    if kmer == seed12 {
                        let pos = chunk_start + i as u32;
                        if !prev_slice
                            .iter()
                            .any(|prev| pos >= prev.sequence_start && pos <= prev.stored_end)
                        {
                            return Ok(Some(pos));
                        }
                    }
                }
                if chunk_last_pos == scan_hi {
                    break;
                }
                chunk_start = chunk_last_pos + 1;
            }
        }
        Ok(None)
    }

    fn unique_seed12_pos(
        &mut self,
        rc_seed: &[u8],
        read_start: i32,
        span_end: i32,
        qlen: i32,
        cur_max: i32,
    ) -> Result<Option<u32>, VardictError> {
        let Ok(seed12) = <[u8; 12]>::try_from(rc_seed) else {
            return Ok(None);
        };
        let n_intervals = self.loaded_intervals.len();
        if let Some(&(cached_n, mult)) = self.seed12_memo.get(&seed12) {
            if cached_n == n_intervals || mult == Seed12Multiplicity::Multiple {
                return Ok(match mult {
                    Seed12Multiplicity::Unique(p) => Some(p),
                    Seed12Multiplicity::Absent | Seed12Multiplicity::Multiple => None,
                });
            }
        }

        // Fast local necessary-condition check: CigarModifier only uses a unique seed position
        // when `(this.position - ref_pos).abs() < 2 * max_read_length`, where `this.position`
        // lies in `[read_start - qlen, span_end]`.
        let local_lo = read_start
            .saturating_sub(qlen)
            .saturating_sub(cur_max.saturating_mul(2))
            .max(1) as u32;
        let band_hi = span_end.saturating_add(cur_max.saturating_mul(2)).max(1) as u32;
        if self.window_interval_idx.is_some()
            && local_lo >= self.window_start
            && band_hi.saturating_add(11) <= self.window_end
        {
            let max_end_off = self
                .window_last_indexed
                .saturating_sub(self.window_start)
                .saturating_add(12) as usize;
            let win_slice = self
                .window_bases
                .get(..max_end_off.min(self.window_bases.len()))
                .unwrap_or(&self.window_bases);
            let mut local_hits = 0u32;
            for w in win_slice.windows(12) {
                if w == seed12 {
                    local_hits += 1;
                    if local_hits >= 2 {
                        break;
                    }
                }
            }
            if local_hits == 0 {
                return Ok(None);
            }
            if local_hits >= 2 {
                self.memoize_seed12(seed12, n_intervals, Seed12Multiplicity::Multiple);
                return Ok(None);
            }
        }

        self.parent_misses = self.parent_misses.saturating_add(1);
        if self.parent_misses == 1 {
            let mult = self.scan_intervals_for_seed12(&seed12)?;
            self.memoize_seed12(seed12, n_intervals, mult);
            return Ok(match mult {
                Seed12Multiplicity::Unique(p) => Some(p),
                Seed12Multiplicity::Absent | Seed12Multiplicity::Multiple => None,
            });
        }

        self.ensure_seed12_indexed()?;
        if let Some(code) = encode_acgt12(&seed12) {
            let cnt = self
                .seed12_index
                .as_ref()
                .and_then(|idx| idx.acgt_counts.get(code >> 2))
                .map_or(0, |&slot| (slot >> ((code & 3) << 1)) & 0b11);
            return match cnt {
                0 => {
                    self.memoize_seed12(seed12, n_intervals, Seed12Multiplicity::Absent);
                    Ok(None)
                }
                1 => {
                    if let Some(pos) =
                        self.locate_unique_in_local_band(&seed12, local_lo, band_hi)?
                    {
                        self.memoize_seed12(seed12, n_intervals, Seed12Multiplicity::Unique(pos));
                        Ok(Some(pos))
                    } else {
                        Ok(None)
                    }
                }
                _ => {
                    self.memoize_seed12(seed12, n_intervals, Seed12Multiplicity::Multiple);
                    Ok(None)
                }
            };
        }

        let non_acgt_lookup = self.seed12_index.as_ref().and_then(|idx| {
            idx.non_acgt_complete.then(|| {
                idx.non_acgt
                    .get(&seed12)
                    .copied()
                    .unwrap_or(Seed12Multiplicity::Absent)
            })
        });
        let mult = match non_acgt_lookup {
            Some(m) => m,
            None => self.scan_intervals_for_seed12(&seed12)?,
        };
        self.memoize_seed12(seed12, n_intervals, mult);
        Ok(match mult {
            Seed12Multiplicity::Unique(p) => Some(p),
            Seed12Multiplicity::Absent | Seed12Multiplicity::Multiple => None,
        })
    }
}

#[inline]
fn trim_outer_hard_clip_pad_slice(
    mut ops: &[(u32, noodles::sam::alignment::record::cigar::op::Kind)],
) -> &[(u32, noodles::sam::alignment::record::cigar::op::Kind)] {
    use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
    while let Some((&(len, kind), rest)) = ops.split_first() {
        if len > 0 && matches!(kind, CigarKind::HardClip | CigarKind::Pad) {
            ops = rest;
        } else {
            break;
        }
    }
    while let Some((&(len, kind), rest)) = ops.split_last() {
        if len > 0 && matches!(kind, CigarKind::HardClip | CigarKind::Pad) {
            ops = rest;
        } else {
            break;
        }
    }
    ops
}

#[expect(
    clippy::too_many_arguments,
    reason = "pre-scan candidate replay borrows split mutable buffers and tile step state"
)]
fn replay_prescan_candidate(
    bam_idx: usize,
    total_bams: usize,
    r_start_u32: u32,
    read_end: i32,
    insertion_deletion_length: u32,
    exempt_consensus_n: bool,
    orig_cigar: &[(u32, noodles::sam::alignment::record::cigar::op::Kind)],
    sequence: &mut Vec<u8>,
    quality_scores: &mut Vec<u8>,
    same_start_prefix: &[i32],
    reg_tiles: &[crate::regions::Tile],
    steps_per_tile: &mut [Vec<MaxRlStep>],
    cur_max: &mut i32,
    scanner: &mut BoundedParentRefScanner,
    cigar_elements: &mut Vec<(u32, noodles::sam::alignment::record::cigar::op::Kind)>,
    cigar_str: &mut String,
    config: &config::Config,
) -> Result<(), VardictError> {
    let include_eqx = config.compat.eqx_cigar_read_length;
    let strip_outer_hp = config.compat.cigar_strip_outer_hard_clips;
    let effective_orig = if strip_outer_hp {
        trim_outer_hard_clip_pad_slice(orig_cigar)
    } else {
        orig_cigar
    };
    let read_start = r_start_u32 as i32;
    cigar_elements.clear();
    cigar_elements.extend_from_slice(effective_orig);
    if include_eqx {
        crate::cigar::parse::coalesce_eqx_into_match(cigar_elements);
    }

    if config.realign == 1 {
        let qlen = sequence.len() as i32;
        let span_end = read_end.max(read_start.saturating_add(qlen));
        let ext_start_i32 = read_start.saturating_sub(qlen);
        let ext_end_i32 = span_end.saturating_add(qlen);
        let (ref_slice_arc, ref_start) =
            scanner.slice_for_read(read_start, span_end, ext_start_i32, ext_end_i32)?;
        cigar_str.clear();
        crate::bam::push_cigar_string(cigar_str, cigar_elements);
        let max_snap = *cur_max;
        let eff_max_snap = config.effective_realign_window(max_snap);
        let mut seed_err: Option<VardictError> = None;
        let mut seed_lookup = |rc_seed: &[u8]| -> Option<u32> {
            match scanner.unique_seed12_pos(rc_seed, read_start, span_end, qlen, eff_max_snap) {
                Ok(pos) => pos,
                Err(e) => {
                    if seed_err.is_none() {
                        seed_err = Some(e);
                    }
                    None
                }
            }
        };
        let modifier = crate::cigar::modify::CigarModifier::with_seed_fn(
            read_start,
            std::mem::take(cigar_str),
            std::mem::take(sequence),
            std::mem::take(quality_scores),
            &ref_slice_arc,
            ref_start,
            &mut seed_lookup,
            insertion_deletion_length as i32,
            max_snap,
            config,
        )
        .with_exempt_query_n(exempt_consensus_n);
        let mod_res = modifier.modify_cigar();
        if let Some(e) = seed_err {
            return Err(e);
        }
        match mod_res {
            Ok(modified) => {
                if crate::cigar::parse_cigar_into(&modified.cigar, cigar_elements).is_none() {
                    cigar_elements.clear();
                    cigar_elements.extend_from_slice(effective_orig);
                    if include_eqx {
                        crate::cigar::parse::coalesce_eqx_into_match(cigar_elements);
                    }
                }
                *cigar_str = modified.cigar;
                *sequence = modified.query_seq;
                *quality_scores = modified.query_qual;
            }
            Err(_) => return Ok(()),
        }
    }

    if crate::cigar::parse::should_drop_bilateral_soft_clip(config, cigar_elements) {
        return Ok(());
    }

    let read_len_match_ins =
        crate::cigar::parse::get_match_insertion_length_compat(cigar_elements, include_eqx);
    if config.minmatch != 0 && read_len_match_ins < config.minmatch {
        return Ok(());
    }
    let total_length_including_soft_clipped =
        crate::cigar::parse::get_soft_clipped_length_compat(cigar_elements, include_eqx);
    if total_length_including_soft_clipped > (*cur_max).max(0) as u32 {
        *cur_max = total_length_including_soft_clipped as i32;
        for (tile, steps) in reg_tiles.iter().zip(steps_per_tile.iter_mut()) {
            let (eff_start, eff_end) = if config.splice {
                (tile.halo_start.0, tile.halo_end.0)
            } else {
                (tile.start.0, tile.end.0)
            };
            if r_start_u32 <= eff_end || bam_idx + 1 < total_bams {
                let prev_ov = same_start_prefix
                    .iter()
                    .filter(|&&e| e > eff_start as i32)
                    .count();
                let self_ov = usize::from(read_end > eff_start as i32);
                steps.push(MaxRlStep {
                    bam_idx,
                    read_start: r_start_u32,
                    same_start_overlap_before: prev_ov + self_ov,
                    new_max: *cur_max,
                });
            }
        }
    }
    Ok(())
}

#[expect(
    clippy::too_many_arguments,
    reason = "sequential band fallback threads band bounds and reusable scratch buffers"
)]
fn stream_band_sequential(
    bam_path: &str,
    bam_idx: usize,
    total_bams: usize,
    reg: &crate::regions::Region,
    reg_tiles: &[crate::regions::Tile],
    band_idx: usize,
    band_lo: u32,
    band_hi: u32,
    steps_per_tile: &mut [Vec<MaxRlStep>],
    cur_max: &mut i32,
    scanner: &mut BoundedParentRefScanner,
    cigar_elements: &mut Vec<(u32, noodles::sam::alignment::record::cigar::op::Kind)>,
    cigar_str: &mut String,
    config: &config::Config,
) -> Result<(bool, u64, u64), VardictError> {
    let query_start = if band_idx == 0 {
        reg.start.to_zero_based()
    } else {
        crate::types::Pos1(band_lo).to_zero_based()
    };
    let query_end = crate::types::Pos0(band_hi);
    let mut feed = crate::bam::query_region_iter_with_prefilter(
        Path::new(bam_path),
        &reg.chr,
        query_start,
        query_end,
        config,
        crate::bam::BamPreFilter::from_config(config),
    )?;
    let mut preprocessor = crate::bam::RecordPreprocessor::new();
    let mut r = crate::bam::SamRecord::new();
    let mut any_passed = false;
    let mut cur_pos: Option<u32> = None;
    let mut same_start_ends: Vec<i32> = Vec::new();
    while feed.next_into(&mut r)? {
        let r_start_u32 = r.alignment_start.map(|p| p.0).unwrap_or(0);
        if band_idx > 0 && r_start_u32 < band_lo {
            continue;
        }
        if r_start_u32 > band_hi {
            break;
        }
        let read_start = r_start_u32 as i32;
        let read_end = record_read_end(&r, read_start);
        let overlaps_reg = read_start <= reg.end.0 as i32 && read_end > reg.start.0 as i32;
        if cur_pos != Some(r_start_u32) {
            cur_pos = Some(r_start_u32);
            same_start_ends.clear();
        }
        let mut preprocessed = false;
        if config.dedup || (bam_idx > 0 && !any_passed) {
            if !preprocessor.preprocess_record(&r, config) {
                if overlaps_reg {
                    same_start_ends.push(read_end);
                }
                continue;
            }
            any_passed = true;
            preprocessed = true;
        }
        if crate::cigar::parse::get_soft_clipped_length_compat(
            &r.cigar,
            config.compat.eqx_cigar_read_length,
        ) <= (*cur_max).max(0) as u32
        {
            if overlaps_reg {
                same_start_ends.push(read_end);
            }
            continue;
        }
        if !preprocessed && !preprocessor.preprocess_record(&r, config) {
            if overlaps_reg {
                same_start_ends.push(read_end);
            }
            continue;
        }
        any_passed = true;
        if !overlaps_reg {
            continue;
        }
        let exempt_consensus_n = config.exempt_consensus_n(r.consensus_depth.is_some());
        let insertion_deletion_length =
            crate::cigar::parse::get_insertion_deletion_length(&r.cigar);
        if let Some(nm_val) = r.nm {
            let mut total_mismatches =
                nm_val.saturating_sub(i32::try_from(insertion_deletion_length).unwrap_or(i32::MAX));
            if exempt_consensus_n && total_mismatches > 0 {
                total_mismatches = total_mismatches
                    .saturating_sub(crate::cigar::parse::count_aligned_query_ns(
                        &r.cigar,
                        &r.sequence,
                        total_mismatches,
                    ))
                    .max(0);
            }
            let eff_max_mm = config.effective_max_mismatches(
                u32::try_from(read_end.saturating_sub(read_start).max(0)).unwrap_or(0),
            );
            if total_mismatches > i32::try_from(eff_max_mm).unwrap_or(i32::MAX) {
                same_start_ends.push(read_end);
                continue;
            }
        } else if r.cigar.is_empty() || (r.flags & 0x4) != 0 {
            same_start_ends.push(read_end);
            continue;
        }
        replay_prescan_candidate(
            bam_idx,
            total_bams,
            r_start_u32,
            read_end,
            insertion_deletion_length,
            exempt_consensus_n,
            &r.cigar,
            &mut r.sequence,
            &mut r.quality_scores,
            &same_start_ends,
            reg_tiles,
            steps_per_tile,
            cur_max,
            scanner,
            cigar_elements,
            cigar_str,
            config,
        )?;
        same_start_ends.push(read_end);
    }
    let (tot, dup) = if config.dedup {
        (preprocessor.total_reads, preprocessor.duplicate_reads)
    } else {
        (0, 0)
    };
    Ok((any_passed, tot, dup))
}

#[derive(Debug)]
struct BandCandidate {
    group_idx: u32,
    prefix_len: usize,
    read_start: u32,
    read_end: i32,
    insertion_deletion_length: u32,
    exempt_consensus_n: bool,
    cigar: Vec<(u32, noodles::sam::alignment::record::cigar::op::Kind)>,
    sequence: Vec<u8>,
    quality_scores: Vec<u8>,
}

impl BandCandidate {
    #[inline]
    fn approx_heap_bytes(&self) -> usize {
        self.cigar
            .capacity()
            .saturating_mul(std::mem::size_of::<(
                u32,
                noodles::sam::alignment::record::cigar::op::Kind,
            )>())
            .saturating_add(self.sequence.capacity())
            .saturating_add(self.quality_scores.capacity())
    }
}

enum BandScan {
    Candidates {
        any_passed: bool,
        total_reads: u64,
        duplicate_reads: u64,
        groups: Vec<Vec<i32>>,
        candidates: Vec<BandCandidate>,
    },
    FallbackSequential,
}

impl BandScan {
    fn approx_heap_bytes(&self) -> usize {
        match self {
            Self::Candidates {
                groups, candidates, ..
            } => {
                let groups_bytes = groups
                    .capacity()
                    .saturating_mul(std::mem::size_of::<Vec<i32>>())
                    .saturating_add(
                        groups
                            .iter()
                            .map(|g| g.capacity().saturating_mul(std::mem::size_of::<i32>()))
                            .fold(0usize, usize::saturating_add),
                    );
                let cands_bytes = candidates
                    .capacity()
                    .saturating_mul(std::mem::size_of::<BandCandidate>())
                    .saturating_add(
                        candidates
                            .iter()
                            .map(BandCandidate::approx_heap_bytes)
                            .fold(0usize, usize::saturating_add),
                    );
                groups_bytes.saturating_add(cands_bytes)
            }
            Self::FallbackSequential => 0,
        }
    }
}

fn flush_candidate_group(
    cur_same_start_ends: &mut Vec<i32>,
    cur_group_max_prefix: usize,
    g_idx: u32,
    groups: &mut [Vec<i32>],
    candidate_bytes: &mut usize,
    max_band_candidate_bytes: usize,
) -> bool {
    cur_same_start_ends.truncate(cur_group_max_prefix);
    cur_same_start_ends.shrink_to_fit();
    let grp_bytes = std::mem::size_of::<Vec<i32>>().saturating_add(
        cur_same_start_ends
            .capacity()
            .saturating_mul(std::mem::size_of::<i32>()),
    );
    *candidate_bytes = candidate_bytes.saturating_add(grp_bytes);
    if *candidate_bytes > max_band_candidate_bytes {
        return false;
    }
    if let Some(slot) = groups.get_mut(g_idx as usize) {
        *slot = std::mem::take(cur_same_start_ends);
    }
    true
}

#[expect(
    clippy::too_many_arguments,
    reason = "parallel band worker takes explicit BAM, region, band bounds, and seed parameters"
)]
fn scan_band_candidates(
    bam_path: &str,
    bam_idx: usize,
    reg: &crate::regions::Region,
    band_idx: usize,
    band_lo: u32,
    band_hi: u32,
    seed_max_read_length: i32,
    max_band_candidate_bytes: usize,
    config: &config::Config,
) -> Result<BandScan, VardictError> {
    use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

    let query_start = if band_idx == 0 {
        reg.start.to_zero_based()
    } else {
        crate::types::Pos1(band_lo).to_zero_based()
    };
    let query_end = crate::types::Pos0(band_hi);
    let mut feed = crate::bam::query_region_iter_with_prefilter(
        Path::new(bam_path),
        &reg.chr,
        query_start,
        query_end,
        config,
        crate::bam::BamPreFilter::from_config(config),
    )?;

    let mut preprocessor = crate::bam::RecordPreprocessor::new();
    let mut r = crate::bam::SamRecord::new();
    let mut local_min_max = seed_max_read_length.max(0) as u32;
    let mut band_any_passed = false;
    let mut cur_pos: Option<u32> = None;
    let mut cur_same_start_ends: Vec<i32> = Vec::new();
    let mut cur_group_idx: Option<u32> = None;
    let mut cur_group_max_prefix: usize = 0;
    let mut groups: Vec<Vec<i32>> = Vec::new();
    let mut candidates: Vec<BandCandidate> = Vec::new();
    let mut candidate_bytes: usize = 0;

    let push_same_start_end =
        |ends: &mut Vec<i32>, read_end: i32, candidate_bytes: usize| -> bool {
            let next_ends_bytes = ends
                .capacity()
                .max(ends.len().saturating_add(1))
                .saturating_mul(std::mem::size_of::<i32>());
            if candidate_bytes.saturating_add(next_ends_bytes) > max_band_candidate_bytes {
                return false;
            }
            ends.push(read_end);
            let cap_bytes = ends.capacity().saturating_mul(std::mem::size_of::<i32>());
            candidate_bytes.saturating_add(cap_bytes) <= max_band_candidate_bytes
        };

    while feed.next_into(&mut r)? {
        let r_start_u32 = r.alignment_start.map(|p| p.0).unwrap_or(0);
        if band_idx > 0 && r_start_u32 < band_lo {
            continue;
        }
        if r_start_u32 > band_hi {
            break;
        }
        let read_start = r_start_u32 as i32;
        let read_end = record_read_end(&r, read_start);
        let overlaps_reg = read_start <= reg.end.0 as i32 && read_end > reg.start.0 as i32;

        if cur_pos != Some(r_start_u32) {
            if let Some(g_idx) = cur_group_idx.take() {
                if !flush_candidate_group(
                    &mut cur_same_start_ends,
                    cur_group_max_prefix,
                    g_idx,
                    &mut groups,
                    &mut candidate_bytes,
                    max_band_candidate_bytes,
                ) {
                    return Ok(BandScan::FallbackSequential);
                }
            } else {
                cur_same_start_ends.clear();
            }
            cur_pos = Some(r_start_u32);
            cur_group_max_prefix = 0;
        }

        let mut preprocessed = false;
        if config.dedup || (bam_idx > 0 && !band_any_passed) {
            if !preprocessor.preprocess_record(&r, config) {
                if overlaps_reg
                    && !push_same_start_end(&mut cur_same_start_ends, read_end, candidate_bytes)
                {
                    return Ok(BandScan::FallbackSequential);
                }
                continue;
            }
            band_any_passed = true;
            preprocessed = true;
        }
        let include_eqx = config.compat.eqx_cigar_read_length;
        let soft_clipped_len =
            crate::cigar::parse::get_soft_clipped_length_compat(&r.cigar, include_eqx);
        if soft_clipped_len <= local_min_max {
            if overlaps_reg
                && !push_same_start_end(&mut cur_same_start_ends, read_end, candidate_bytes)
            {
                return Ok(BandScan::FallbackSequential);
            }
            continue;
        }
        if !preprocessed && !preprocessor.preprocess_record(&r, config) {
            if overlaps_reg
                && !push_same_start_end(&mut cur_same_start_ends, read_end, candidate_bytes)
            {
                return Ok(BandScan::FallbackSequential);
            }
            continue;
        }
        band_any_passed = true;

        if !overlaps_reg {
            continue;
        }

        let exempt_consensus_n = config.exempt_consensus_n(r.consensus_depth.is_some());
        let insertion_deletion_length =
            crate::cigar::parse::get_insertion_deletion_length(&r.cigar);
        if let Some(nm_val) = r.nm {
            let mut total_mismatches =
                nm_val.saturating_sub(i32::try_from(insertion_deletion_length).unwrap_or(i32::MAX));
            if exempt_consensus_n && total_mismatches > 0 {
                total_mismatches = total_mismatches
                    .saturating_sub(crate::cigar::parse::count_aligned_query_ns(
                        &r.cigar,
                        &r.sequence,
                        total_mismatches,
                    ))
                    .max(0);
            }
            let eff_max_mm = config.effective_max_mismatches(
                u32::try_from(read_end.saturating_sub(read_start).max(0)).unwrap_or(0),
            );
            if total_mismatches > i32::try_from(eff_max_mm).unwrap_or(i32::MAX) {
                if !push_same_start_end(&mut cur_same_start_ends, read_end, candidate_bytes) {
                    return Ok(BandScan::FallbackSequential);
                }
                continue;
            }
        } else if r.cigar.is_empty() || (r.flags & 0x4) != 0 {
            if !push_same_start_end(&mut cur_same_start_ends, read_end, candidate_bytes) {
                return Ok(BandScan::FallbackSequential);
            }
            continue;
        }

        let g_idx = match cur_group_idx {
            Some(idx) => idx,
            None => {
                let idx = u32::try_from(groups.len()).unwrap_or(u32::MAX);
                if idx == u32::MAX {
                    return Ok(BandScan::FallbackSequential);
                }
                groups.push(Vec::new());
                cur_group_idx = Some(idx);
                idx
            }
        };
        let prefix_len = cur_same_start_ends.len();
        cur_group_max_prefix = cur_group_max_prefix.max(prefix_len);

        let cand_cost = std::mem::size_of::<BandCandidate>()
            .saturating_add(
                r.cigar
                    .len()
                    .saturating_mul(std::mem::size_of::<(u32, CigarKind)>()),
            )
            .saturating_add(if config.realign == 1 {
                r.sequence.len().saturating_add(r.quality_scores.len())
            } else {
                0
            });
        let live_grp_bytes = cur_same_start_ends
            .capacity()
            .saturating_mul(std::mem::size_of::<i32>());
        candidate_bytes = candidate_bytes.saturating_add(cand_cost);
        if candidate_bytes.saturating_add(live_grp_bytes) > max_band_candidate_bytes {
            return Ok(BandScan::FallbackSequential);
        }

        let pure_match_len = match r.cigar.as_slice() {
            &[(len, CigarKind::Match)] => Some(len),
            ops if include_eqx
                && !ops.is_empty()
                && ops.iter().all(|&(_, op)| {
                    matches!(
                        op,
                        CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch
                    )
                }) =>
            {
                Some(
                    ops.iter()
                        .fold(0u32, |acc, &(len, _)| acc.saturating_add(len)),
                )
            }
            _ => None,
        };
        if let Some(len) = pure_match_len {
            if i32::try_from(len).is_ok_and(|m| m > 0) {
                let guaranteed_noop = (config.realign == 0
                    && len > 0
                    && (config.minmatch == 0 || len >= config.minmatch))
                    || (len > 6
                        && (config.minmatch == 0 || len.saturating_sub(6) >= config.minmatch));
                if guaranteed_noop && len > local_min_max {
                    local_min_max = len;
                }
            }
        }

        candidates.push(BandCandidate {
            group_idx: g_idx,
            prefix_len,
            read_start: r_start_u32,
            read_end,
            insertion_deletion_length,
            exempt_consensus_n,
            cigar: r.cigar.clone(),
            sequence: if config.realign == 1 {
                std::mem::take(&mut r.sequence)
            } else {
                Vec::new()
            },
            quality_scores: if config.realign == 1 {
                std::mem::take(&mut r.quality_scores)
            } else {
                Vec::new()
            },
        });

        if !push_same_start_end(&mut cur_same_start_ends, read_end, candidate_bytes) {
            return Ok(BandScan::FallbackSequential);
        }
    }

    if let Some(g_idx) = cur_group_idx.take() {
        if !flush_candidate_group(
            &mut cur_same_start_ends,
            cur_group_max_prefix,
            g_idx,
            &mut groups,
            &mut candidate_bytes,
            max_band_candidate_bytes,
        ) {
            return Ok(BandScan::FallbackSequential);
        }
    }

    let (total_reads, duplicate_reads) = if config.dedup {
        (preprocessor.total_reads, preprocessor.duplicate_reads)
    } else {
        (0, 0)
    };
    Ok(BandScan::Candidates {
        any_passed: band_any_passed,
        total_reads,
        duplicate_reads,
        groups,
        candidates,
    })
}

fn build_region_bands(reg: &crate::regions::Region, band_bp: u32) -> Vec<(u32, u32)> {
    let step = band_bp.max(1);
    let mut bands = Vec::new();
    let mut lo = reg.start.0;
    while lo <= reg.end.0 {
        let hi = lo.saturating_add(step - 1).min(reg.end.0);
        bands.push((lo, hi));
        if hi == reg.end.0 {
            break;
        }
        lo = hi + 1;
    }
    bands
}

type MultiTilePrescanOut = (Vec<Vec<MaxRlStep>>, i32, usize, u64, u64);

#[cfg(test)]
thread_local! {
    static PRESCAN_PEAK_CACHED_SCANNERS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static PRESCAN_FINAL_CACHED_SCANNERS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
fn reset_prescan_scanner_cache_metrics() {
    PRESCAN_PEAK_CACHED_SCANNERS.with(|c| c.set(0));
    PRESCAN_FINAL_CACHED_SCANNERS.with(|c| c.set(0));
}

#[cfg(test)]
fn prescan_scanner_cache_metrics() -> (usize, usize) {
    (
        PRESCAN_PEAK_CACHED_SCANNERS.with(std::cell::Cell::get),
        PRESCAN_FINAL_CACHED_SCANNERS.with(std::cell::Cell::get),
    )
}

#[derive(Clone, Copy)]
struct PrescanBandTask {
    m_pos: usize,
    reg_idx: usize,
    band_idx: usize,
    num_bands: usize,
    band_lo: u32,
    band_hi: u32,
    seed_rl: i32,
}

/// Flattened single-pool `250 kbp` band pre-scanner across all multi-tile regions (`AR-01`..`AR-05`).
/// Spawns at most one `run_parallel_batched_for_bam` pool per BAM index (0 pools when
/// `config.threads <= 1` or `total_bands <= 1`) with zero nested Rayon pools (`AR-04`).
#[expect(
    clippy::too_many_arguments,
    reason = "multi-region band scheduler coordinates BAM list, flat regions, tiles, and tuning caps"
)]
fn scan_multi_regions_max_read_lengths(
    bam_spec_for_stack: &str,
    bam_paths: &[String],
    flat_regions: &[crate::regions::Region],
    reg_tiles_list: &[Vec<crate::regions::Tile>],
    multi_idxs: &[usize],
    initial_max_per_multi: &[i32],
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    band_bp: u32,
    max_band_candidate_bytes: usize,
) -> Result<Vec<MultiTilePrescanOut>, VardictError> {
    if multi_idxs.is_empty() {
        return Ok(Vec::new());
    }
    let bands_per_multi: Vec<Vec<(u32, u32)>> = multi_idxs
        .iter()
        .map(|&idx| {
            flat_regions
                .get(idx)
                .map_or_else(Vec::new, |reg| build_region_bands(reg, band_bp))
        })
        .collect();
    let total_bands: usize = bands_per_multi.iter().map(Vec::len).sum();

    if config.threads <= 1 || total_bands <= 1 || bam_paths.is_empty() {
        return crate::runner::run_with_worker_stack_for_bam(
            bam_spec_for_stack,
            || -> Result<Vec<MultiTilePrescanOut>, VardictError> {
                let mut results = Vec::with_capacity(multi_idxs.len());
                for (m_pos, &reg_idx) in multi_idxs.iter().enumerate() {
                    let reg = flat_regions.get(reg_idx).ok_or_else(|| {
                        VardictError::Parse(format!("Invalid region index {reg_idx}"))
                    })?;
                    let reg_tiles = reg_tiles_list.get(reg_idx).ok_or_else(|| {
                        VardictError::Parse(format!("Invalid region tiles index {reg_idx}"))
                    })?;
                    let init_rl = initial_max_per_multi.get(m_pos).copied().unwrap_or(0);
                    results.push(scan_multi_tile_max_read_lengths(
                        bam_paths,
                        reg,
                        reg_tiles,
                        config,
                        chromosomes_lengths,
                        init_rl,
                    )?);
                }
                Ok(results)
            },
        );
    }

    // Preserve upfront multi-BAM metadata/contig validation parity with sequential pre-scan.
    if bam_paths.len() > 1 {
        for &reg_idx in multi_idxs {
            if let Some(reg) = flat_regions.get(reg_idx) {
                let qs = reg.start.to_zero_based();
                let qe = crate::types::Pos0(reg.end.0);
                for path in bam_paths {
                    let _ =
                        crate::bam::query_region_iter(Path::new(path), &reg.chr, qs, qe, config)?;
                }
            }
        }
    }

    struct MultiRegState {
        steps_per_tile: Vec<Vec<MaxRlStep>>,
        cur_max: i32,
        scanner: BoundedParentRefScanner,
        active: bool,
        bam_any_passed: bool,
        active_bams: usize,
        total_reads: u64,
        duplicate_reads: u64,
    }

    let mut states: Vec<MultiRegState> = Vec::with_capacity(multi_idxs.len());
    for (m_pos, &reg_idx) in multi_idxs.iter().enumerate() {
        let reg = flat_regions
            .get(reg_idx)
            .ok_or_else(|| VardictError::Parse(format!("Invalid region index {reg_idx}")))?;
        let reg_tiles = reg_tiles_list
            .get(reg_idx)
            .ok_or_else(|| VardictError::Parse(format!("Invalid region tiles index {reg_idx}")))?;
        let init_rl = initial_max_per_multi.get(m_pos).copied().unwrap_or(0);
        states.push(MultiRegState {
            steps_per_tile: vec![Vec::new(); reg_tiles.len()],
            cur_max: init_rl,
            scanner: BoundedParentRefScanner::new(reg, chromosomes_lengths, config),
            active: !reg_tiles.is_empty(),
            bam_any_passed: false,
            active_bams: 0,
            total_reads: 0,
            duplicate_reads: 0,
        });
    }

    let multi_regs: std::sync::Arc<[regions::Region]> = multi_idxs
        .iter()
        .filter_map(|&i| flat_regions.get(i).cloned())
        .collect();
    let total_bams = bam_paths.len();
    let mut cigar_elements = Vec::new();
    let mut cigar_str = String::new();

    for (bam_idx, bam_path) in bam_paths.iter().enumerate() {
        let mut batches: Vec<Vec<PrescanBandTask>> = Vec::new();
        for (m_pos, &reg_idx) in multi_idxs.iter().enumerate() {
            let Some(st) = states.get_mut(m_pos) else {
                continue;
            };
            if !st.active {
                continue;
            }
            st.active_bams = bam_idx + 1;
            st.bam_any_passed = false;
            let seed_rl = st.cur_max;
            if let Some(bands) = bands_per_multi.get(m_pos) {
                let num_bands = bands.len();
                for (band_idx, &(band_lo, band_hi)) in bands.iter().enumerate() {
                    batches.push(vec![PrescanBandTask {
                        m_pos,
                        reg_idx,
                        band_idx,
                        num_bands,
                        band_lo,
                        band_hi,
                        seed_rl,
                    }]);
                }
            }
        }
        if batches.is_empty() {
            break;
        }
        let eff_threads = config.threads.min(batches.len());
        let bam_path_owned = bam_path.clone();
        let multi_regs_for_worker = std::sync::Arc::clone(&multi_regs);
        let cfg_for_worker = config.clone();

        crate::runner::run_parallel_batched_for_bam_weighted(
            bam_spec_for_stack,
            batches,
            eff_threads,
            move |task| {
                let reg = multi_regs_for_worker.get(task.m_pos).ok_or_else(|| {
                    VardictError::Parse(format!("Invalid multi-tile region index {}", task.m_pos))
                })?;
                let scan = scan_band_candidates(
                    &bam_path_owned,
                    bam_idx,
                    reg,
                    task.band_idx,
                    task.band_lo,
                    task.band_hi,
                    task.seed_rl,
                    max_band_candidate_bytes,
                    &cfg_for_worker,
                )?;
                Ok((task, scan))
            },
            |(task, scan)| {
                let PrescanBandTask {
                    m_pos,
                    reg_idx,
                    band_idx,
                    num_bands,
                    band_lo,
                    band_hi,
                    ..
                } = task;
                {
                    let (Some(reg), Some(reg_tiles), Some(st)) = (
                        flat_regions.get(reg_idx),
                        reg_tiles_list.get(reg_idx),
                        states.get_mut(m_pos),
                    ) else {
                        return Ok(());
                    };
                    match scan {
                        BandScan::Candidates {
                            any_passed,
                            total_reads,
                            duplicate_reads,
                            groups,
                            candidates,
                        } => {
                            st.bam_any_passed |= any_passed;
                            st.total_reads = st.total_reads.saturating_add(total_reads);
                            st.duplicate_reads = st.duplicate_reads.saturating_add(duplicate_reads);
                            for mut cand in candidates {
                                if crate::cigar::parse::get_soft_clipped_length_compat(
                                    &cand.cigar,
                                    config.compat.eqx_cigar_read_length,
                                ) <= st.cur_max.max(0) as u32
                                {
                                    continue;
                                }
                                let prefix_slice = groups
                                    .get(cand.group_idx as usize)
                                    .and_then(|g| g.get(..cand.prefix_len))
                                    .unwrap_or(&[]);
                                replay_prescan_candidate(
                                    bam_idx,
                                    total_bams,
                                    cand.read_start,
                                    cand.read_end,
                                    cand.insertion_deletion_length,
                                    cand.exempt_consensus_n,
                                    &cand.cigar,
                                    &mut cand.sequence,
                                    &mut cand.quality_scores,
                                    prefix_slice,
                                    reg_tiles,
                                    &mut st.steps_per_tile,
                                    &mut st.cur_max,
                                    &mut st.scanner,
                                    &mut cigar_elements,
                                    &mut cigar_str,
                                    config,
                                )?;
                            }
                        }
                        BandScan::FallbackSequential => {
                            let (seq_passed, seq_tot, seq_dup) =
                                crate::runner::run_with_worker_stack_for_bam(
                                    bam_spec_for_stack,
                                    || {
                                        stream_band_sequential(
                                            bam_path,
                                            bam_idx,
                                            total_bams,
                                            reg,
                                            reg_tiles,
                                            band_idx,
                                            band_lo,
                                            band_hi,
                                            &mut st.steps_per_tile,
                                            &mut st.cur_max,
                                            &mut st.scanner,
                                            &mut cigar_elements,
                                            &mut cigar_str,
                                            config,
                                        )
                                    },
                                )?;
                            st.bam_any_passed |= seq_passed;
                            st.total_reads = st.total_reads.saturating_add(seq_tot);
                            st.duplicate_reads = st.duplicate_reads.saturating_add(seq_dup);
                        }
                    }
                }
                #[cfg(test)]
                {
                    let live = states
                        .iter()
                        .filter(|s| s.scanner.has_transient_caches())
                        .count();
                    PRESCAN_PEAK_CACHED_SCANNERS.with(|c| c.set(c.get().max(live)));
                }
                if band_idx + 1 >= num_bands {
                    if let Some(st) = states.get_mut(m_pos) {
                        st.scanner.evict_transient_caches();
                    }
                }
                Ok(())
            },
            |(_, scan)| scan.approx_heap_bytes(),
        )?;

        #[cfg(test)]
        {
            let retained = states
                .iter()
                .filter(|s| s.scanner.has_transient_caches())
                .count();
            PRESCAN_FINAL_CACHED_SCANNERS.with(|c| c.set(c.get().max(retained)));
        }

        if bam_idx > 0 {
            for st in &mut states {
                if st.active && !st.bam_any_passed {
                    st.active = false;
                }
            }
        }
    }

    Ok(states
        .into_iter()
        .map(|st| {
            (
                st.steps_per_tile,
                st.cur_max,
                st.active_bams,
                st.total_reads,
                st.duplicate_reads,
            )
        })
        .collect())
}

/// Issue F Part C: For a multi-tile parent region (`reg_tiles.len() > 1`), scan the parent
/// region in BAM order to compute:
/// 1. `steps_per_tile[i]`: the exact BAM-ordered `MaxRlStep` trajectory for `reg_tiles[i]`, so
///    every overlapping read on `reg_tiles[i]` observes the exact same `max_read_length` as in an
///    untiled parent-region run.
/// 2. `final_max_rl`: the final `max_read_length` at the end of the parent region's pileup, used by
///    the post-pileup tail (`adjust_mnp`, `realign_indels`, `find_all_sv`, `adj_snv`) and to seed
///    BAM2 in Somatic mode (`SomaticMode.java:104-122`).
/// 3. `active_bam_limit`: count of colon-separated BAM readers visited across the full parent
///    region before `RecordPreprocessor.java:57-64` (`idx > 0 && !any_passed`) stops (`AR-9`).
/// 4. `(total_reads, duplicate_reads)`: exact parent-region `RecordPreprocessor` counts when `-t` is set (`AR-5`).
fn scan_multi_tile_max_read_lengths(
    bam_paths: &[String],
    reg: &crate::regions::Region,
    reg_tiles: &[crate::regions::Tile],
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    initial_max_rl: i32,
) -> Result<MultiTilePrescanOut, VardictError> {
    let mut steps_per_tile = vec![Vec::new(); reg_tiles.len()];
    if reg_tiles.is_empty() {
        return Ok((steps_per_tile, initial_max_rl, 0, 0, 0));
    }
    let mut cur_max = initial_max_rl;
    let query_start = reg.start.to_zero_based();
    let query_end = crate::types::Pos0(reg.end.0);

    let prefilter = crate::bam::BamPreFilter::from_config(config);
    let mut feeds = Vec::with_capacity(bam_paths.len());
    for path in bam_paths {
        feeds.push(crate::bam::query_region_iter_with_prefilter(
            Path::new(path),
            &reg.chr,
            query_start,
            query_end,
            config,
            prefilter,
        )?);
    }

    let mut preprocessor = crate::bam::RecordPreprocessor::new();
    let mut cigar_elements = Vec::new();
    let mut cigar_str = String::new();
    let mut scanner = BoundedParentRefScanner::new(reg, chromosomes_lengths, config);
    let total_bams = bam_paths.len();
    let mut active_bam_limit = 0usize;

    for (idx, mut feed) in feeds.into_iter().enumerate() {
        active_bam_limit = idx + 1;
        preprocessor.reset_for_next_bam();
        let mut r = crate::bam::SamRecord::new();
        let mut any_passed = false;
        let mut cur_pos: Option<u32> = None;
        let mut same_start_ends: Vec<i32> = Vec::new();
        while feed.next_into(&mut r)? {
            let r_start_u32 = r.alignment_start.map(|p| p.0).unwrap_or(0);
            let read_start = r_start_u32 as i32;
            let read_end = record_read_end(&r, read_start);
            if cur_pos != Some(r_start_u32) {
                cur_pos = Some(r_start_u32);
                same_start_ends.clear();
            }

            let mut preprocessed = false;
            if config.dedup || (idx > 0 && !any_passed) {
                if !preprocessor.preprocess_record(&r, config) {
                    if read_start <= reg.end.0 as i32 && read_end > reg.start.0 as i32 {
                        same_start_ends.push(read_end);
                    }
                    continue;
                }
                any_passed = true;
                preprocessed = true;
            }
            if crate::cigar::parse::get_soft_clipped_length_compat(
                &r.cigar,
                config.compat.eqx_cigar_read_length,
            ) <= cur_max.max(0) as u32
            {
                if read_start <= reg.end.0 as i32 && read_end > reg.start.0 as i32 {
                    same_start_ends.push(read_end);
                }
                continue;
            }
            if !preprocessed && !preprocessor.preprocess_record(&r, config) {
                if read_start <= reg.end.0 as i32 && read_end > reg.start.0 as i32 {
                    same_start_ends.push(read_end);
                }
                continue;
            }
            any_passed = true;

            if read_start > reg.end.0 as i32 || read_end <= reg.start.0 as i32 {
                continue;
            }

            let exempt_consensus_n = config.exempt_consensus_n(r.consensus_depth.is_some());
            let insertion_deletion_length =
                crate::cigar::parse::get_insertion_deletion_length(&r.cigar);
            if let Some(nm_val) = r.nm {
                let mut total_mismatches = nm_val
                    .saturating_sub(i32::try_from(insertion_deletion_length).unwrap_or(i32::MAX));
                if exempt_consensus_n && total_mismatches > 0 {
                    total_mismatches = total_mismatches
                        .saturating_sub(crate::cigar::parse::count_aligned_query_ns(
                            &r.cigar,
                            &r.sequence,
                            total_mismatches,
                        ))
                        .max(0);
                }
                let eff_max_mm = config.effective_max_mismatches(
                    u32::try_from(read_end.saturating_sub(read_start).max(0)).unwrap_or(0),
                );
                if total_mismatches > i32::try_from(eff_max_mm).unwrap_or(i32::MAX) {
                    same_start_ends.push(read_end);
                    continue;
                }
            } else if r.cigar.is_empty() || (r.flags & 0x4) != 0 {
                same_start_ends.push(read_end);
                continue;
            }

            replay_prescan_candidate(
                idx,
                total_bams,
                r_start_u32,
                read_end,
                insertion_deletion_length,
                exempt_consensus_n,
                &r.cigar,
                &mut r.sequence,
                &mut r.quality_scores,
                &same_start_ends,
                reg_tiles,
                &mut steps_per_tile,
                &mut cur_max,
                &mut scanner,
                &mut cigar_elements,
                &mut cigar_str,
                config,
            )?;
            same_start_ends.push(read_end);
        }
        if idx > 0 && !any_passed {
            break;
        }
    }

    let (tot, dup) = if config.dedup {
        (preprocessor.total_reads, preprocessor.duplicate_reads)
    } else {
        (0, 0)
    };
    Ok((steps_per_tile, cur_max, active_bam_limit, tot, dup))
}

const DEFAULT_VCF_SPILL_BYTES: usize = 8 * 1024 * 1024; // 8 MiB

fn write_spill_u8<W: std::io::Write>(w: &mut W, v: u8) -> std::io::Result<()> {
    w.write_all(&[v])
}

fn write_spill_i32<W: std::io::Write>(w: &mut W, v: i32) -> std::io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_spill_u32<W: std::io::Write>(w: &mut W, v: u32) -> std::io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_spill_u64<W: std::io::Write>(w: &mut W, v: u64) -> std::io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_spill_f64<W: std::io::Write>(w: &mut W, v: f64) -> std::io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_spill_str<W: std::io::Write>(w: &mut W, s: &str) -> std::io::Result<()> {
    let len = s.len() as u64;
    w.write_all(&len.to_le_bytes())?;
    w.write_all(s.as_bytes())
}

fn read_spill_i32_opt<R: std::io::Read>(r: &mut R) -> std::io::Result<Option<i32>> {
    let mut buf = [0u8; 4];
    let mut read = 0usize;
    while read < 4 {
        match r.read(buf.get_mut(read..).unwrap_or(&mut []))? {
            0 if read == 0 => return Ok(None),
            0 => {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::UnexpectedEof,
                    "truncated spill record",
                ));
            }
            n => read += n,
        }
    }
    Ok(Some(i32::from_le_bytes(buf)))
}

fn read_spill_i32<R: std::io::Read>(r: &mut R) -> std::io::Result<i32> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(i32::from_le_bytes(buf))
}

fn read_spill_u32<R: std::io::Read>(r: &mut R) -> std::io::Result<u32> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(u32::from_le_bytes(buf))
}

fn read_spill_u64<R: std::io::Read>(r: &mut R) -> std::io::Result<u64> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf)?;
    Ok(u64::from_le_bytes(buf))
}

fn read_spill_f64<R: std::io::Read>(r: &mut R) -> std::io::Result<f64> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf)?;
    Ok(f64::from_le_bytes(buf))
}

fn read_spill_u8<R: std::io::Read>(r: &mut R) -> std::io::Result<u8> {
    let mut buf = [0u8; 1];
    r.read_exact(&mut buf)?;
    Ok(buf[0])
}

fn read_spill_bool<R: std::io::Read>(r: &mut R) -> std::io::Result<bool> {
    match read_spill_u8(r)? {
        0 => Ok(false),
        1 => Ok(true),
        b => Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("corrupt spill boolean byte {b:#x}"),
        )),
    }
}

const MAX_SPILL_STR_BYTES: usize = 256 * 1024 * 1024;
const SPILL_STR_STACK_FAST_BYTES: usize = 4096;

fn read_spill_str<R: std::io::Read>(r: &mut R) -> std::io::Result<String> {
    use std::io::Read as _;
    let mut len_buf = [0u8; 8];
    r.read_exact(&mut len_buf)?;
    let raw_len = u64::from_le_bytes(len_buf);
    let len = usize::try_from(raw_len)
        .ok()
        .filter(|&n| n <= MAX_SPILL_STR_BYTES)
        .ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("spill string length {raw_len} exceeds bound"),
            )
        })?;
    if len == 0 {
        return Ok(String::new());
    }
    if len <= SPILL_STR_STACK_FAST_BYTES {
        let mut stack_buf = [0u8; SPILL_STR_STACK_FAST_BYTES];
        let dst = stack_buf.get_mut(..len).ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "spill string stack slice out of bounds",
            )
        })?;
        r.read_exact(dst)?;
        let s = std::str::from_utf8(dst)
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
        return Ok(s.to_owned());
    }
    let mut bytes = Vec::with_capacity(SPILL_STR_STACK_FAST_BYTES);
    r.take(raw_len).read_to_end(&mut bytes)?;
    if bytes.len() != len {
        return Err(std::io::Error::new(
            std::io::ErrorKind::UnexpectedEof,
            "truncated spill string",
        ));
    }
    String::from_utf8(bytes).map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))
}

#[inline]
fn canonical_af_4dp(af: f64, exact_binary_half_even: bool) -> f64 {
    let r = crate::types::round_half_even_compat(af, 4, exact_binary_half_even);
    if !r.is_finite() || r == 0.0 {
        0.0
    } else {
        r
    }
}

#[inline]
fn normalize_af_value(af: f64) -> f64 {
    if !af.is_finite() || af == 0.0 {
        0.0
    } else {
        af
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct AllAllelesIdentity {
    end_pos: i32,
    ref_allele: Box<str>,
    var_allele: Box<str>,
    bnd: Option<BndBucketMeta>,
}

impl AllAllelesIdentity {
    #[inline]
    fn new(end_pos: i32, ref_allele: &str, var_allele: &str) -> std::sync::Arc<Self> {
        std::sync::Arc::new(Self {
            end_pos,
            ref_allele: ref_allele.into(),
            var_allele: var_allele.into(),
            bnd: None,
        })
    }

    #[inline]
    fn from_owned(end_pos: i32, ref_allele: String, var_allele: String) -> std::sync::Arc<Self> {
        std::sync::Arc::new(Self {
            end_pos,
            ref_allele: ref_allele.into_boxed_str(),
            var_allele: var_allele.into_boxed_str(),
            bnd: None,
        })
    }

    #[inline]
    fn with_bnd(
        end_pos: i32,
        ref_allele: &str,
        var_allele: &str,
        bnd: BndBucketMeta,
    ) -> std::sync::Arc<Self> {
        std::sync::Arc::new(Self {
            end_pos,
            ref_allele: ref_allele.into(),
            var_allele: var_allele.into(),
            bnd: Some(bnd),
        })
    }

    #[inline]
    fn from_owned_with_bnd(
        end_pos: i32,
        ref_allele: String,
        var_allele: String,
        bnd: Option<BndBucketMeta>,
    ) -> std::sync::Arc<Self> {
        std::sync::Arc::new(Self {
            end_pos,
            ref_allele: ref_allele.into_boxed_str(),
            var_allele: var_allele.into_boxed_str(),
            bnd,
        })
    }

    #[inline]
    fn approx_heap_bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            .saturating_add(self.ref_allele.len())
            .saturating_add(self.var_allele.len())
            .saturating_add(self.bnd.as_ref().map_or(0, |b| b.event_id.len()))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct AllAllelesMeta {
    id: std::sync::Arc<AllAllelesIdentity>,
    seq: u64,
}

impl AllAllelesMeta {
    #[inline]
    fn boxed(end_pos: i32, ref_allele: &str, var_allele: &str, seq: u64) -> Box<Self> {
        Box::new(Self {
            id: AllAllelesIdentity::new(end_pos, ref_allele, var_allele),
            seq,
        })
    }

    #[inline]
    fn boxed_with_bnd(
        end_pos: i32,
        ref_allele: &str,
        var_allele: &str,
        bnd: BndBucketMeta,
        seq: u64,
    ) -> Box<Self> {
        Box::new(Self {
            id: AllAllelesIdentity::with_bnd(end_pos, ref_allele, var_allele, bnd),
            seq,
        })
    }

    #[inline]
    fn from_owned_boxed(
        end_pos: i32,
        ref_allele: String,
        var_allele: String,
        seq: u64,
    ) -> Box<Self> {
        Box::new(Self {
            id: AllAllelesIdentity::from_owned(end_pos, ref_allele, var_allele),
            seq,
        })
    }

    #[inline]
    fn approx_heap_bytes(&self) -> usize {
        std::mem::size_of::<Self>().saturating_add(self.id.approx_heap_bytes())
    }
}

fn write_all_alleles_meta<W: std::io::Write>(
    w: &mut W,
    meta: Option<&AllAllelesMeta>,
) -> std::io::Result<()> {
    match meta {
        None => write_spill_u8(w, 0),
        Some(m) => {
            write_spill_u8(w, 1)?;
            write_spill_i32(w, m.id.end_pos)?;
            write_spill_str(w, &m.id.ref_allele)?;
            write_spill_str(w, &m.id.var_allele)?;
            write_spill_u64(w, m.seq)?;
            match m.id.bnd {
                None => write_spill_u8(w, 0),
                Some(ref bnd) => {
                    write_spill_u8(w, 1)?;
                    write_spill_u32(w, bnd.mate_tid)?;
                    write_spill_u32(w, bnd.mate_pos)?;
                    write_spill_u8(w, bnd.orient_bits)?;
                    write_spill_str(w, &bnd.event_id)?;
                    write_spill_u8(w, u8::from(bnd.is_mate2))
                }
            }
        }
    }
}

fn read_all_alleles_meta<R: std::io::Read>(
    r: &mut R,
) -> std::io::Result<Option<Box<AllAllelesMeta>>> {
    if !read_spill_bool(r)? {
        return Ok(None);
    }
    let end_pos = read_spill_i32(r)?;
    let ref_allele = read_spill_str(r)?;
    let var_allele = read_spill_str(r)?;
    let seq = read_spill_u64(r)?;
    let bnd = if read_spill_bool(r)? {
        let mate_tid = read_spill_u32(r)?;
        let mate_pos = read_spill_u32(r)?;
        let orient_bits = read_spill_u8(r)?;
        if crate::sv_graph::BndOrientation::from_orient_bits(orient_bits).is_none() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("corrupt spill BndOrientation bits {orient_bits:#x}"),
            ));
        }
        let event_id = read_spill_str(r)?;
        let is_mate2 = read_spill_bool(r)?;
        Some(BndBucketMeta {
            mate_tid,
            mate_pos,
            orient_bits,
            event_id: std::sync::Arc::from(event_id),
            is_mate2,
        })
    } else {
        None
    };
    Ok(Some(Box::new(AllAllelesMeta {
        id: AllAllelesIdentity::from_owned_with_bnd(end_pos, ref_allele, var_allele, bnd),
        seq,
    })))
}

trait SpillableCandidate: Sized {
    fn start_pos(&self) -> i32;
    fn af_4dp(&self) -> f64;
    fn normalize_af(&mut self);
    fn all_alleles_meta(&self) -> Option<&AllAllelesMeta>;
    fn all_alleles_seq(&self) -> u64 {
        self.all_alleles_meta().map_or(0, |m| m.seq)
    }
    fn set_all_alleles_seq(&mut self, seq: u64);
    fn single_allele_key(&self, multi_sv: bool) -> SingleAlleleBucketKey {
        let sp = self.start_pos();
        let sv_bkt = if multi_sv {
            self.all_alleles_meta().and_then(|m| {
                if let Some(ref bnd) = m.id.bnd {
                    Some((m.id.end_pos, SvTag::Bnd, Some(bnd.clone())))
                } else {
                    sv_tag_from_alt(&m.id.var_allele).map(|tag| (m.id.end_pos, tag, None))
                }
            })
        } else {
            None
        };
        (sp, sv_bkt)
    }
    fn is_dot_alt_ref(&self) -> bool;
    fn pass1_local_sv(&self) -> Option<crate::sv_pass2::ExistingLocalSv> {
        None
    }
    fn approx_heap_bytes(&self) -> usize;
    fn write_to<W: std::io::Write>(&self, w: &mut W) -> std::io::Result<()>;
    fn read_from<R: std::io::Read>(r: &mut R) -> std::io::Result<Option<Self>>;
}

#[derive(Clone, Debug)]
struct RawVcfCandidate {
    start_pos: i32,
    af_4dp: f64,
    event: crate::output::vcf::SingleVcfEvent,
    all_alleles: Option<Box<AllAllelesMeta>>,
}

impl SpillableCandidate for RawVcfCandidate {
    #[inline]
    fn start_pos(&self) -> i32 {
        self.start_pos
    }

    #[inline]
    fn af_4dp(&self) -> f64 {
        self.af_4dp
    }

    #[inline]
    fn normalize_af(&mut self) {
        self.af_4dp = normalize_af_value(self.af_4dp);
    }

    #[inline]
    fn all_alleles_meta(&self) -> Option<&AllAllelesMeta> {
        self.all_alleles.as_deref()
    }

    #[inline]
    fn set_all_alleles_seq(&mut self, seq: u64) {
        match self.all_alleles.as_mut() {
            Some(m) => m.seq = seq,
            None => {
                self.all_alleles = Some(AllAllelesMeta::boxed(self.start_pos, "", "", seq));
            }
        }
    }

    #[inline]
    fn is_dot_alt_ref(&self) -> bool {
        match &self.event {
            crate::output::vcf::SingleVcfEvent::Record(rec) => {
                rec.as_str().split('\t').nth(4) == Some(".")
            }
            _ => false,
        }
    }

    #[inline]
    fn pass1_local_sv(&self) -> Option<crate::sv_pass2::ExistingLocalSv> {
        match &self.event {
            crate::output::vcf::SingleVcfEvent::Record(rec) if !rec.type_snv => {
                vcf_line_existing_local_sv(rec.as_str())
            }
            _ => None,
        }
    }

    #[inline]
    fn approx_heap_bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            .saturating_add(match &self.event {
                crate::output::vcf::SingleVcfEvent::Record(rec) => rec.capacity(),
                _ => 0,
            })
            .saturating_add(
                self.all_alleles
                    .as_ref()
                    .map_or(0, |m| m.approx_heap_bytes()),
            )
    }

    fn write_to<W: std::io::Write>(&self, w: &mut W) -> std::io::Result<()> {
        write_spill_i32(w, self.start_pos)?;
        write_spill_f64(w, self.af_4dp)?;
        match &self.event {
            crate::output::vcf::SingleVcfEvent::Skip => write_spill_u8(w, 0)?,
            crate::output::vcf::SingleVcfEvent::AmpBiasSnvClusterProbe { start } => {
                write_spill_u8(w, 1)?;
                write_spill_i32(w, *start)?;
            }
            crate::output::vcf::SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start,
            } => {
                write_spill_u8(w, 2)?;
                match cluster_probe_start {
                    None => write_spill_u8(w, 0)?,
                    Some(start) => {
                        write_spill_u8(w, 1)?;
                        write_spill_i32(w, *start)?;
                    }
                }
            }
            crate::output::vcf::SingleVcfEvent::Record(rec) => {
                let (filter_start, filter_end) = rec.filter_offsets();
                write_spill_u8(w, 3)?;
                write_spill_str(w, rec.as_str())?;
                write_spill_u64(w, filter_start as u64)?;
                write_spill_u64(w, filter_end as u64)?;
                write_spill_i32(w, rec.start)?;
                write_spill_u8(w, u8::from(rec.type_snv))?;
                write_spill_u8(w, u8::from(rec.pre_cluster_non_amp_empty))?;
                write_spill_u8(w, u8::from(rec.has_ampbias))?;
                write_spill_u8(w, u8::from(rec.is_hotspot()))?;
                write_spill_u8(w, u8::from(rec.has_duplex()))?;
            }
        }
        write_all_alleles_meta(w, self.all_alleles.as_deref())
    }

    fn read_from<R: std::io::Read>(r: &mut R) -> std::io::Result<Option<Self>> {
        let Some(start_pos) = read_spill_i32_opt(r)? else {
            return Ok(None);
        };
        let af_4dp = read_spill_f64(r)?;
        let event = match read_spill_u8(r)? {
            0 => crate::output::vcf::SingleVcfEvent::Skip,
            1 => {
                let start = read_spill_i32(r)?;
                crate::output::vcf::SingleVcfEvent::AmpBiasSnvClusterProbe { start }
            }
            2 => {
                let cluster_probe_start = if read_spill_bool(r)? {
                    Some(read_spill_i32(r)?)
                } else {
                    None
                };
                crate::output::vcf::SingleVcfEvent::SvSplitreadFlush {
                    cluster_probe_start,
                }
            }
            3 => {
                let line = read_spill_str(r)?;
                let filter_start = usize::try_from(read_spill_u64(r)?)
                    .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
                let filter_end = usize::try_from(read_spill_u64(r)?)
                    .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
                let start = read_spill_i32(r)?;
                let type_snv = read_spill_bool(r)?;
                let pre_cluster_non_amp_empty = read_spill_bool(r)?;
                let has_ampbias = read_spill_bool(r)?;
                let is_hotspot = read_spill_bool(r)?;
                let has_duplex = read_spill_bool(r)?;
                let rec = crate::output::vcf::SingleVcfRecord::from_parts_checked(
                    line,
                    filter_start,
                    filter_end,
                    start,
                    type_snv,
                    pre_cluster_non_amp_empty,
                    has_ampbias,
                )
                .map(|rec| rec.with_hotspot_duplex(is_hotspot, has_duplex))
                .ok_or_else(|| {
                    std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        "corrupt SingleVcfRecord filter span in spill file",
                    )
                })?;
                crate::output::vcf::SingleVcfEvent::Record(rec)
            }
            tag => {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!("unknown SingleVcfEvent tag {tag:#x} in spill file"),
                ));
            }
        };
        let all_alleles = read_all_alleles_meta(r)?;
        Ok(Some(Self {
            start_pos,
            af_4dp,
            event,
            all_alleles,
        }))
    }
}

#[derive(Clone, Debug)]
struct SomaticVcfCandidate {
    start_pos: i32,
    af_4dp: f64,
    record: Option<crate::output::vcf::PairedVcfRecord>,
    all_alleles: Option<Box<AllAllelesMeta>>,
}

impl SpillableCandidate for SomaticVcfCandidate {
    #[inline]
    fn start_pos(&self) -> i32 {
        self.start_pos
    }

    #[inline]
    fn af_4dp(&self) -> f64 {
        self.af_4dp
    }

    #[inline]
    fn normalize_af(&mut self) {
        self.af_4dp = normalize_af_value(self.af_4dp);
    }

    #[inline]
    fn all_alleles_meta(&self) -> Option<&AllAllelesMeta> {
        self.all_alleles.as_deref()
    }

    #[inline]
    fn set_all_alleles_seq(&mut self, seq: u64) {
        match self.all_alleles.as_mut() {
            Some(m) => m.seq = seq,
            None => {
                self.all_alleles = Some(AllAllelesMeta::boxed(self.start_pos, "", "", seq));
            }
        }
    }

    #[inline]
    fn is_dot_alt_ref(&self) -> bool {
        self.record.as_ref().is_some_and(|rec| {
            let mut cols = rec.as_str().split('\t');
            let ref_col = cols.nth(3);
            let alt_col = cols.next();
            alt_col == Some(".") || (ref_col.is_some() && ref_col == alt_col)
        })
    }

    #[inline]
    fn pass1_local_sv(&self) -> Option<crate::sv_pass2::ExistingLocalSv> {
        match self.record.as_ref() {
            Some(rec) if !rec.type_snv => vcf_line_existing_local_sv(rec.as_str()),
            _ => None,
        }
    }

    #[inline]
    fn approx_heap_bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            .saturating_add(self.record.as_ref().map_or(0, |rec| rec.capacity()))
            .saturating_add(
                self.all_alleles
                    .as_ref()
                    .map_or(0, |m| m.approx_heap_bytes()),
            )
    }

    fn write_to<W: std::io::Write>(&self, w: &mut W) -> std::io::Result<()> {
        write_spill_i32(w, self.start_pos)?;
        write_spill_f64(w, self.af_4dp)?;
        match &self.record {
            None => write_spill_u8(w, 0)?,
            Some(rec) => {
                let (filter_start, filter_end) = rec.filter_offsets();
                write_spill_u8(w, 1)?;
                write_spill_str(w, rec.as_str())?;
                write_spill_u64(w, filter_start as u64)?;
                write_spill_u64(w, filter_end as u64)?;
                write_spill_i32(w, rec.start)?;
                write_spill_u8(w, u8::from(rec.type_snv))?;
                write_spill_u8(w, u8::from(rec.status_somatic))?;
                write_spill_u8(w, u8::from(rec.is_hotspot))?;
                write_spill_u8(w, u8::from(rec.has_duplex))?;
            }
        }
        write_all_alleles_meta(w, self.all_alleles.as_deref())
    }

    fn read_from<R: std::io::Read>(r: &mut R) -> std::io::Result<Option<Self>> {
        let Some(start_pos) = read_spill_i32_opt(r)? else {
            return Ok(None);
        };
        let af_4dp = read_spill_f64(r)?;
        let has_rec = read_spill_bool(r)?;
        let record = if has_rec {
            let line = read_spill_str(r)?;
            let filter_start = usize::try_from(read_spill_u64(r)?)
                .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
            let filter_end = usize::try_from(read_spill_u64(r)?)
                .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
            let start = read_spill_i32(r)?;
            let type_snv = read_spill_bool(r)?;
            let status_somatic = read_spill_bool(r)?;
            let is_hotspot = read_spill_bool(r)?;
            let has_duplex = read_spill_bool(r)?;
            let rec = crate::output::vcf::PairedVcfRecord::from_parts_checked(
                line,
                filter_start,
                filter_end,
                start,
                type_snv,
                status_somatic,
            )
            .map(|rec| rec.with_hotspot_duplex(is_hotspot, has_duplex))
            .ok_or_else(|| {
                std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    "corrupt PairedVcfRecord filter span in spill file",
                )
            })?;
            Some(rec)
        } else {
            None
        };
        let all_alleles = read_all_alleles_meta(r)?;
        Ok(Some(Self {
            start_pos,
            af_4dp,
            record,
            all_alleles,
        }))
    }
}

fn random_tmp_nonce(seq: u64) -> u64 {
    use std::hash::{BuildHasher as _, Hasher as _};
    let mut hasher = std::collections::hash_map::RandomState::new().build_hasher();
    hasher.write_u32(std::process::id());
    hasher.write_u64(seq);
    hasher.finish()
}

struct SpillTempDir {
    path: std::path::PathBuf,
}

impl SpillTempDir {
    fn new() -> std::io::Result<Self> {
        Self::new_in(&std::env::temp_dir())
    }

    fn new_with_preferred(preferred_parent: Option<&Path>) -> std::io::Result<Self> {
        if let Some(parent) = preferred_parent {
            if let Ok(dir) = Self::new_in(parent) {
                return Ok(dir);
            }
        }
        Self::new()
    }

    fn new_in(base: &Path) -> std::io::Result<Self> {
        static NEXT_DIR_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let pid = std::process::id();
        let mut builder = std::fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt as _;
            builder.mode(0o700);
        }
        for _ in 0..1024 {
            let id = NEXT_DIR_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let nonce = random_tmp_nonce(id);
            let candidate = base.join(format!("vardictrust_vcf_spill_{pid}_{id}_{nonce:016x}"));
            match builder.create(&candidate) {
                Ok(()) => return Ok(Self { path: candidate }),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            }
        }
        Err(std::io::Error::new(
            std::io::ErrorKind::AlreadyExists,
            "failed to allocate unique VCF spill directory",
        ))
    }

    fn path(&self) -> &std::path::Path {
        &self.path
    }
}

fn create_private_spill_file(path: &std::path::Path) -> std::io::Result<std::fs::File> {
    let mut opts = std::fs::OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.mode(0o600);
    }
    opts.open(path)
}

impl Drop for SpillTempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
    }
}

const MAX_SPILL_MERGE_FANIN: usize = 64;

enum RunSource<T> {
    File(std::io::BufReader<std::fs::File>),
    Mem(std::collections::btree_map::IntoValues<SingleAlleleBucketKey, T>),
    MemVec(std::vec::IntoIter<T>),
}

impl<T: SpillableCandidate> RunSource<T> {
    fn next_item(&mut self) -> Result<Option<T>, VardictError> {
        match self {
            Self::File(r) => T::read_from(r).map_err(VardictError::Io),
            Self::Mem(it) => Ok(it.next()),
            Self::MemVec(it) => Ok(it.next()),
        }
    }
}

#[inline]
fn cmp_all_alleles_emit_order<V: SpillableCandidate>(a: &V, b: &V) -> std::cmp::Ordering {
    a.start_pos()
        .cmp(&b.start_pos())
        .then_with(|| b.af_4dp().total_cmp(&a.af_4dp()))
        .then_with(|| a.all_alleles_seq().cmp(&b.all_alleles_seq()))
}

#[derive(Clone, Copy, Debug)]
struct AllAllelesHeapKey {
    start_pos: i32,
    af_4dp: f64,
    seq: u64,
    run_idx: usize,
}

impl PartialEq for AllAllelesHeapKey {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == std::cmp::Ordering::Equal
    }
}

impl Eq for AllAllelesHeapKey {}

impl PartialOrd for AllAllelesHeapKey {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for AllAllelesHeapKey {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        other
            .start_pos
            .cmp(&self.start_pos)
            .then_with(|| self.af_4dp.total_cmp(&other.af_4dp))
            .then_with(|| other.seq.cmp(&self.seq))
            .then_with(|| other.run_idx.cmp(&self.run_idx))
    }
}

fn merge_run_sources_all_alleles<V, F>(
    mut sources: Vec<RunSource<V>>,
    mut on_winner: F,
) -> Result<(), VardictError>
where
    V: SpillableCandidate,
    F: FnMut(V) -> Result<(), VardictError>,
{
    let mut heads: Vec<Option<V>> = Vec::with_capacity(sources.len());
    let mut heap: std::collections::BinaryHeap<AllAllelesHeapKey> =
        std::collections::BinaryHeap::new();
    for (run_idx, src) in sources.iter_mut().enumerate() {
        let mut first = src.next_item()?;
        if let Some(ref mut item) = first {
            item.normalize_af();
            heap.push(AllAllelesHeapKey {
                start_pos: item.start_pos(),
                af_4dp: item.af_4dp(),
                seq: item.all_alleles_seq(),
                run_idx,
            });
        }
        heads.push(first);
    }

    let mut cur_pos: Option<i32> = None;
    let mut seen_at_pos: rustc_hash::FxHashSet<std::sync::Arc<AllAllelesIdentity>> =
        rustc_hash::FxHashSet::default();

    while let Some(top_key) = heap.pop() {
        let run_idx = top_key.run_idx;
        let Some(cand) = heads.get_mut(run_idx).and_then(Option::take) else {
            continue;
        };
        if let Some(src) = sources.get_mut(run_idx) {
            if let Some(mut next_item) = src.next_item()? {
                next_item.normalize_af();
                let nk = AllAllelesHeapKey {
                    start_pos: next_item.start_pos(),
                    af_4dp: next_item.af_4dp(),
                    seq: next_item.all_alleles_seq(),
                    run_idx,
                };
                if let Some(slot) = heads.get_mut(run_idx) {
                    *slot = Some(next_item);
                }
                heap.push(nk);
            }
        }

        let pos = cand.start_pos();
        if cur_pos != Some(pos) {
            seen_at_pos.clear();
            cur_pos = Some(pos);
        }
        let seen_key = match cand.all_alleles_meta() {
            Some(m) => std::sync::Arc::clone(&m.id),
            None => AllAllelesIdentity::new(pos, "", ""),
        };
        if !seen_at_pos.insert(seen_key) {
            continue;
        }
        on_winner(cand)?;
    }
    Ok(())
}

fn merge_run_sources<V, F>(
    mut sources: Vec<RunSource<V>>,
    multi_sv_buckets: bool,
    prefer_nonref_zero: bool,
    mut on_winner: F,
) -> Result<(), VardictError>
where
    V: SpillableCandidate,
    F: FnMut(V) -> Result<(), VardictError>,
{
    let mut heads: Vec<Option<V>> = Vec::with_capacity(sources.len());
    let mut heap: std::collections::BinaryHeap<std::cmp::Reverse<(SingleAlleleBucketKey, usize)>> =
        std::collections::BinaryHeap::new();
    for (run_idx, src) in sources.iter_mut().enumerate() {
        let first = src.next_item()?;
        if let Some(ref item) = first {
            heap.push(std::cmp::Reverse((
                item.single_allele_key(multi_sv_buckets),
                run_idx,
            )));
        }
        heads.push(first);
    }

    while let Some(std::cmp::Reverse((bkey, run_idx))) = heap.pop() {
        let Some(mut winner) = heads.get_mut(run_idx).and_then(Option::take) else {
            continue;
        };
        if let Some(src) = sources.get_mut(run_idx) {
            if let Some(next_item) = src.next_item()? {
                let next_key = next_item.single_allele_key(multi_sv_buckets);
                if let Some(slot) = heads.get_mut(run_idx) {
                    *slot = Some(next_item);
                }
                heap.push(std::cmp::Reverse((next_key, run_idx)));
            }
        }
        while let Some(&std::cmp::Reverse((ref next_key, next_run_idx))) = heap.peek() {
            if *next_key != bkey {
                break;
            }
            heap.pop();
            if let Some(contender) = heads.get_mut(next_run_idx).and_then(Option::take) {
                let beats = contender.af_4dp() > winner.af_4dp()
                    || (prefer_nonref_zero
                        && contender.af_4dp() == 0.0
                        && winner.af_4dp() == 0.0
                        && !contender.is_dot_alt_ref()
                        && winner.is_dot_alt_ref());
                if beats {
                    winner = contender;
                }
            }
            if let Some(src) = sources.get_mut(next_run_idx) {
                if let Some(next_item) = src.next_item()? {
                    let nk = next_item.single_allele_key(multi_sv_buckets);
                    if let Some(slot) = heads.get_mut(next_run_idx) {
                        *slot = Some(next_item);
                    }
                    heap.push(std::cmp::Reverse((nk, next_run_idx)));
                }
            }
        }
        on_winner(winner)?;
    }
    Ok(())
}

fn resolve_preferred_spill_parent(output_path: Option<&str>) -> Option<std::path::PathBuf> {
    let out_str = output_path.filter(|&p| p != "-")?;
    let out = Path::new(out_str);
    if is_special_stream_or_fd_alias(out) {
        return None;
    }
    let parent = match out.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };
    Some(parent.to_path_buf())
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct AllAllelesKey {
    start_pos: i32,
    id: std::sync::Arc<AllAllelesIdentity>,
}

/// Bounded-memory per-chromosome VCF candidate accumulator (`AGENTS.md §10`).
/// Keeps up to `max_bytes` of per-chromosome sorted `BTreeMap<i32, V>` (default `$ALL = 1`)
/// or associative `FxHashMap<AllAllelesKey, V>` (`--vcf-all-alleles`) entries in RAM,
/// spilling sorted runs to a temporary directory when exceeded and k-way merging runs
/// on final chromosome emission.
struct SpillableVcfAccumulator<V: SpillableCandidate> {
    in_memory: indexmap::IndexMap<String, std::collections::BTreeMap<SingleAlleleBucketKey, V>>,
    in_memory_all_alleles: indexmap::IndexMap<String, rustc_hash::FxHashMap<AllAllelesKey, V>>,
    spilled_runs: indexmap::IndexMap<String, Vec<std::path::PathBuf>>,
    current_bytes: usize,
    max_bytes: usize,
    max_records: Option<usize>,
    max_fanin: usize,
    vcf_all_alleles: bool,
    multi_sv_buckets: bool,
    prefer_nonref_zero: bool,
    preserve_mixed_sex_contigs: bool,
    next_seq: u64,
    preferred_spill_parent: Option<std::path::PathBuf>,
    temp_dir: Option<SpillTempDir>,
    next_spill_id: usize,
}

thread_local! {
    static TEST_VCF_MAX_MEM_RECORDS_OVERRIDE: std::cell::Cell<Option<usize>> =
        const { std::cell::Cell::new(None) };
}

/// Execute `f` while forcing [`SpillableVcfAccumulator`] on the current thread to spill
/// to disk whenever in-memory candidate count reaches `max_mem_records` (`Spill == Unspilled` testing).
#[doc(hidden)]
pub fn with_test_vcf_max_mem_records<T>(max_mem_records: usize, f: impl FnOnce() -> T) -> T {
    struct ResetGuard(Option<usize>);
    impl Drop for ResetGuard {
        fn drop(&mut self) {
            TEST_VCF_MAX_MEM_RECORDS_OVERRIDE.with(|c| c.set(self.0));
        }
    }
    let prev = TEST_VCF_MAX_MEM_RECORDS_OVERRIDE.with(|c| {
        let old = c.get();
        c.set(Some(max_mem_records));
        old
    });
    let _guard = ResetGuard(prev);
    f()
}

#[cfg(test)]
thread_local! {
    static TEST_VCF_SPILL_BYTES_OVERRIDE: std::cell::Cell<Option<usize>> =
        const { std::cell::Cell::new(None) };
    static TEST_LAST_VCF_SPILL_DIR: std::cell::RefCell<Option<std::path::PathBuf>> =
        const { std::cell::RefCell::new(None) };
}

impl<V: SpillableCandidate> SpillableVcfAccumulator<V> {
    fn from_config(config: &config::Config) -> Self {
        #[cfg(test)]
        let max_bytes = TEST_VCF_SPILL_BYTES_OVERRIDE
            .with(std::cell::Cell::get)
            .unwrap_or(DEFAULT_VCF_SPILL_BYTES);
        #[cfg(not(test))]
        let max_bytes = DEFAULT_VCF_SPILL_BYTES;

        let mut acc = Self::with_max_bytes(max_bytes);
        acc.max_records = TEST_VCF_MAX_MEM_RECORDS_OVERRIDE.with(std::cell::Cell::get);
        acc.vcf_all_alleles = config.vcf_all_alleles;
        acc.multi_sv_buckets = !config.vcf_all_alleles
            && (config.compat.canonical_sv_vcf_anchoring
                || config.compat.standard_dup_symbolic_alt
                || config.sv_mode.is_graph_enabled());
        acc.prefer_nonref_zero = config.pileup && config.compat.pileup_preserve_shifted_ref;
        acc.preserve_mixed_sex_contigs = config.compat.preserve_mixed_sex_contigs;
        acc.preferred_spill_parent = resolve_preferred_spill_parent(config.output_path.as_deref());
        acc
    }

    fn with_max_bytes(max_bytes: usize) -> Self {
        Self::with_limits(max_bytes, MAX_SPILL_MERGE_FANIN)
    }

    fn with_limits(max_bytes: usize, max_fanin: usize) -> Self {
        Self {
            in_memory: indexmap::IndexMap::new(),
            in_memory_all_alleles: indexmap::IndexMap::new(),
            spilled_runs: indexmap::IndexMap::new(),
            current_bytes: 0,
            max_bytes,
            max_records: None,
            max_fanin: max_fanin.max(2),
            vcf_all_alleles: false,
            multi_sv_buckets: false,
            prefer_nonref_zero: false,
            preserve_mixed_sex_contigs: false,
            next_seq: 0,
            preferred_spill_parent: None,
            temp_dir: None,
            next_spill_id: 0,
        }
    }

    fn collect_final_local_svs(
        &mut self,
        name_to_tid: &indexmap::IndexMap<String, u32>,
        pass_only: bool,
    ) -> Result<std::collections::BTreeMap<u32, Vec<crate::sv_pass2::ExistingLocalSv>>, VardictError>
    where
        V: Clone,
    {
        let mut out: std::collections::BTreeMap<u32, Vec<crate::sv_pass2::ExistingLocalSv>> =
            std::collections::BTreeMap::new();
        self.visit_winners(|chr, cand| {
            if let Some(sv) = cand.pass1_local_sv() {
                if !pass_only || sv.is_pass {
                    if let Some(&tid) = name_to_tid.get(chr) {
                        out.entry(tid).or_default().push(sv);
                    }
                }
            }
            Ok(())
        })?;
        Ok(out)
    }

    fn insert(&mut self, chr: &str, mut cand: V) -> Result<(), VardictError> {
        if self.vcf_all_alleles {
            let seq = self.next_seq;
            self.next_seq = self.next_seq.saturating_add(1);
            cand.normalize_af();
            cand.set_all_alleles_seq(seq);
            let key = match cand.all_alleles_meta() {
                Some(m) => AllAllelesKey {
                    start_pos: cand.start_pos(),
                    id: std::sync::Arc::clone(&m.id),
                },
                None => AllAllelesKey {
                    start_pos: cand.start_pos(),
                    id: AllAllelesIdentity::new(cand.start_pos(), "", ""),
                },
            };
            let chr_map = if let Some(m) = self.in_memory_all_alleles.get_mut(chr) {
                m
            } else {
                if !self.spilled_runs.contains_key(chr) {
                    self.spilled_runs.insert(chr.to_string(), Vec::new());
                }
                self.in_memory_all_alleles
                    .entry(chr.to_string())
                    .or_default()
            };
            match chr_map.entry(key) {
                std::collections::hash_map::Entry::Vacant(e) => {
                    let key_bytes = std::mem::size_of::<AllAllelesKey>().saturating_add(32);
                    let new_bytes = cand.approx_heap_bytes().saturating_add(key_bytes);
                    self.current_bytes = self.current_bytes.saturating_add(new_bytes);
                    e.insert(cand);
                }
                std::collections::hash_map::Entry::Occupied(mut e) => {
                    let cand_beats = cand
                        .af_4dp()
                        .total_cmp(&e.get().af_4dp())
                        .then_with(|| e.get().all_alleles_seq().cmp(&cand.all_alleles_seq()))
                        == std::cmp::Ordering::Greater;
                    if cand_beats {
                        let new_bytes = cand.approx_heap_bytes();
                        let old_bytes = e.get().approx_heap_bytes();
                        self.current_bytes = self
                            .current_bytes
                            .saturating_sub(old_bytes)
                            .saturating_add(new_bytes);
                        e.insert(cand);
                    }
                }
            }
            let over_rec_limit = self.max_records.is_some_and(|lim| {
                self.in_memory_all_alleles
                    .values()
                    .map(rustc_hash::FxHashMap::len)
                    .sum::<usize>()
                    >= lim
            });
            if self.current_bytes >= self.max_bytes || over_rec_limit {
                self.spill_to_disk()?;
            }
            return Ok(());
        }

        let bkey = cand.single_allele_key(self.multi_sv_buckets);
        let prefer_nonref_zero = self.prefer_nonref_zero;
        let chr_map = if let Some(m) = self.in_memory.get_mut(chr) {
            m
        } else {
            if !self.spilled_runs.contains_key(chr) {
                self.spilled_runs.insert(chr.to_string(), Vec::new());
            }
            self.in_memory.entry(chr.to_string()).or_default()
        };
        match chr_map.entry(bkey) {
            std::collections::btree_map::Entry::Vacant(e) => {
                let new_bytes = cand.approx_heap_bytes().saturating_add(32);
                self.current_bytes = self.current_bytes.saturating_add(new_bytes);
                e.insert(cand);
            }
            std::collections::btree_map::Entry::Occupied(mut e) => {
                let beats = cand.af_4dp() > e.get().af_4dp()
                    || (prefer_nonref_zero
                        && cand.af_4dp() == 0.0
                        && e.get().af_4dp() == 0.0
                        && !cand.is_dot_alt_ref()
                        && e.get().is_dot_alt_ref());
                if beats {
                    let new_bytes = cand.approx_heap_bytes().saturating_add(32);
                    let old_bytes = e.get().approx_heap_bytes().saturating_add(32);
                    self.current_bytes = self
                        .current_bytes
                        .saturating_sub(old_bytes)
                        .saturating_add(new_bytes);
                    e.insert(cand);
                }
            }
        }
        let over_rec_limit = self.max_records.is_some_and(|lim| {
            self.in_memory
                .values()
                .map(std::collections::BTreeMap::len)
                .sum::<usize>()
                >= lim
        });
        if self.current_bytes >= self.max_bytes || over_rec_limit {
            self.spill_to_disk()?;
        }
        Ok(())
    }

    fn ensure_spill_dir<'a>(
        temp_dir: &'a mut Option<SpillTempDir>,
        preferred_parent: Option<&Path>,
        record_test_dir: bool,
    ) -> Result<&'a Path, VardictError> {
        #[cfg(not(test))]
        let _ = record_test_dir;
        let dir = match temp_dir {
            Some(d) => d,
            None => {
                let d =
                    SpillTempDir::new_with_preferred(preferred_parent).map_err(VardictError::Io)?;
                #[cfg(test)]
                if record_test_dir {
                    assert!(d.path().is_dir(), "spill directory must exist when created");
                    TEST_LAST_VCF_SPILL_DIR
                        .with(|slot| *slot.borrow_mut() = Some(d.path().to_path_buf()));
                }
                temp_dir.insert(d)
            }
        };
        Ok(dir.path())
    }

    // Multi-pass bounded fan-in merge so open file descriptors never exceed `max_fanin`.
    // Merging contiguous chronological chunks preserves first-seen AF tie-breaking.
    fn compact_spilled_runs<M>(
        &mut self,
        mut run_paths: Vec<std::path::PathBuf>,
        max_fanin: usize,
        mut merge_fn: M,
    ) -> Result<Vec<std::path::PathBuf>, VardictError>
    where
        M: FnMut(
            Vec<RunSource<V>>,
            &mut std::io::BufWriter<std::fs::File>,
        ) -> Result<(), VardictError>,
    {
        while run_paths.len() > max_fanin {
            let mut next_gen = Vec::with_capacity(run_paths.len().div_ceil(max_fanin));
            for chunk in run_paths.chunks(max_fanin) {
                if let [single] = chunk {
                    next_gen.push(single.clone());
                    continue;
                }
                let dir_path = Self::ensure_spill_dir(
                    &mut self.temp_dir,
                    self.preferred_spill_parent.as_deref(),
                    false,
                )?;
                let out_path = dir_path.join(format!("vcf_spill_{}.bin", self.next_spill_id));
                self.next_spill_id += 1;
                let mut chunk_sources: Vec<RunSource<V>> = Vec::with_capacity(chunk.len());
                for p in chunk {
                    let f = std::fs::File::open(p).map_err(VardictError::Io)?;
                    chunk_sources.push(RunSource::File(std::io::BufReader::with_capacity(
                        BUFFER_CAPACITY,
                        f,
                    )));
                }
                let out_file = create_private_spill_file(&out_path).map_err(VardictError::Io)?;
                let mut writer = std::io::BufWriter::with_capacity(BUFFER_CAPACITY, out_file);
                merge_fn(chunk_sources, &mut writer)?;
                use std::io::Write as _;
                writer.flush().map_err(VardictError::Io)?;
                for p in chunk {
                    let _ = std::fs::remove_file(p);
                }
                next_gen.push(out_path);
            }
            run_paths = next_gen;
        }
        Ok(run_paths)
    }

    fn spill_to_disk(&mut self) -> Result<(), VardictError> {
        if self.vcf_all_alleles {
            if self.in_memory_all_alleles.is_empty() {
                self.current_bytes = 0;
                return Ok(());
            }
            let dir_path = Self::ensure_spill_dir(
                &mut self.temp_dir,
                self.preferred_spill_parent.as_deref(),
                true,
            )?;
            for (chr, map) in self.in_memory_all_alleles.drain(..) {
                if map.is_empty() {
                    continue;
                }
                let mut sorted: Vec<V> = map.into_values().collect();
                sorted.sort_unstable_by(cmp_all_alleles_emit_order);
                let path = dir_path.join(format!("vcf_spill_{}.bin", self.next_spill_id));
                self.next_spill_id += 1;
                let file = create_private_spill_file(&path).map_err(VardictError::Io)?;
                let mut writer = std::io::BufWriter::with_capacity(BUFFER_CAPACITY, file);
                for cand in sorted {
                    cand.write_to(&mut writer).map_err(VardictError::Io)?;
                }
                use std::io::Write as _;
                writer.flush().map_err(VardictError::Io)?;
                self.spilled_runs.entry(chr).or_default().push(path);
            }
            self.current_bytes = 0;
            return Ok(());
        }

        if self.in_memory.is_empty() {
            self.current_bytes = 0;
            return Ok(());
        }
        let dir_path = Self::ensure_spill_dir(
            &mut self.temp_dir,
            self.preferred_spill_parent.as_deref(),
            true,
        )?;
        for (chr, btree) in self.in_memory.drain(..) {
            if btree.is_empty() {
                continue;
            }
            let path = dir_path.join(format!("vcf_spill_{}.bin", self.next_spill_id));
            self.next_spill_id += 1;
            let file = create_private_spill_file(&path).map_err(VardictError::Io)?;
            let mut writer = std::io::BufWriter::with_capacity(BUFFER_CAPACITY, file);
            for (_, cand) in btree {
                cand.write_to(&mut writer).map_err(VardictError::Io)?;
            }
            use std::io::Write as _;
            writer.flush().map_err(VardictError::Io)?;
            self.spilled_runs.entry(chr).or_default().push(path);
        }
        self.current_bytes = 0;
        Ok(())
    }

    fn visit_winners<F>(&mut self, mut on_chr_winner: F) -> Result<(), VardictError>
    where
        V: Clone,
        F: FnMut(&str, &V) -> Result<(), VardictError>,
    {
        if self.spilled_runs.is_empty()
            && self.in_memory.is_empty()
            && self.in_memory_all_alleles.is_empty()
        {
            return Ok(());
        }
        let max_fanin = self.max_fanin.max(2);
        let chr_keys: Vec<String> = self.spilled_runs.keys().cloned().collect();
        for chr in crate::output::vcf::reorder_chromosomes_with_compat(
            &chr_keys,
            self.preserve_mixed_sex_contigs,
        ) {
            let has_spilled = self
                .spilled_runs
                .get(&chr)
                .is_some_and(|paths| !paths.is_empty());
            if self.vcf_all_alleles {
                if !has_spilled {
                    if let Some(mem_map) = self.in_memory_all_alleles.get(&chr) {
                        let mut refs: Vec<&V> = mem_map.values().collect();
                        refs.sort_unstable_by(|a, b| cmp_all_alleles_emit_order(*a, *b));
                        for cand in refs {
                            on_chr_winner(&chr, cand)?;
                        }
                    }
                    continue;
                }
                let mut run_paths = self
                    .spilled_runs
                    .get_mut(&chr)
                    .map(std::mem::take)
                    .unwrap_or_default();
                run_paths =
                    self.compact_spilled_runs(run_paths, max_fanin, |chunk_sources, writer| {
                        merge_run_sources_all_alleles(chunk_sources, |winner: V| {
                            winner.write_to(writer).map_err(VardictError::Io)
                        })
                    })?;
                if let Some(slot) = self.spilled_runs.get_mut(&chr) {
                    *slot = run_paths.clone();
                } else {
                    self.spilled_runs.insert(chr.clone(), run_paths.clone());
                }
                let mut sources: Vec<RunSource<V>> = Vec::with_capacity(run_paths.len() + 1);
                for p in &run_paths {
                    let f = std::fs::File::open(p).map_err(VardictError::Io)?;
                    sources.push(RunSource::File(std::io::BufReader::with_capacity(
                        BUFFER_CAPACITY,
                        f,
                    )));
                }
                if let Some(mem_map) = self.in_memory_all_alleles.get(&chr) {
                    if !mem_map.is_empty() {
                        let mut mem_sorted: Vec<V> = mem_map.values().cloned().collect();
                        mem_sorted.sort_unstable_by(cmp_all_alleles_emit_order);
                        sources.push(RunSource::MemVec(mem_sorted.into_iter()));
                    }
                }
                merge_run_sources_all_alleles(sources, |winner| on_chr_winner(&chr, &winner))?;
                continue;
            }

            if !has_spilled {
                if let Some(mem_map) = self.in_memory.get(&chr) {
                    for cand in mem_map.values() {
                        on_chr_winner(&chr, cand)?;
                    }
                }
                continue;
            }
            let multi_sv_buckets = self.multi_sv_buckets;
            let prefer_nonref_zero = self.prefer_nonref_zero;
            let mut run_paths = self
                .spilled_runs
                .get_mut(&chr)
                .map(std::mem::take)
                .unwrap_or_default();
            run_paths =
                self.compact_spilled_runs(run_paths, max_fanin, |chunk_sources, writer| {
                    merge_run_sources(
                        chunk_sources,
                        multi_sv_buckets,
                        prefer_nonref_zero,
                        |winner: V| winner.write_to(writer).map_err(VardictError::Io),
                    )
                })?;
            if let Some(slot) = self.spilled_runs.get_mut(&chr) {
                *slot = run_paths.clone();
            } else {
                self.spilled_runs.insert(chr.clone(), run_paths.clone());
            }
            let mut sources: Vec<RunSource<V>> = Vec::with_capacity(run_paths.len() + 1);
            for p in &run_paths {
                let f = std::fs::File::open(p).map_err(VardictError::Io)?;
                sources.push(RunSource::File(std::io::BufReader::with_capacity(
                    BUFFER_CAPACITY,
                    f,
                )));
            }
            if let Some(mem_map) = self.in_memory.get(&chr) {
                if !mem_map.is_empty() {
                    let cloned_btree: std::collections::BTreeMap<SingleAlleleBucketKey, V> =
                        mem_map
                            .iter()
                            .map(|(k, v)| (k.clone(), v.clone()))
                            .collect();
                    sources.push(RunSource::Mem(cloned_btree.into_values()));
                }
            }
            merge_run_sources(sources, multi_sv_buckets, prefer_nonref_zero, |winner| {
                on_chr_winner(&chr, &winner)
            })?;
        }
        Ok(())
    }

    fn emit_all<F>(mut self, mut on_chr_winner: F) -> Result<(), VardictError>
    where
        F: FnMut(&str, V) -> Result<(), VardictError>,
    {
        if self.spilled_runs.is_empty()
            && self.in_memory.is_empty()
            && self.in_memory_all_alleles.is_empty()
        {
            return Ok(());
        }
        let max_fanin = self.max_fanin.max(2);
        let chr_keys: Vec<String> = self.spilled_runs.keys().cloned().collect();
        for chr in crate::output::vcf::reorder_chromosomes_with_compat(
            &chr_keys,
            self.preserve_mixed_sex_contigs,
        ) {
            if self.vcf_all_alleles {
                let mem_map = self
                    .in_memory_all_alleles
                    .swap_remove(&chr)
                    .unwrap_or_default();
                let mut mem_sorted: Vec<V> = mem_map.into_values().collect();
                mem_sorted.sort_unstable_by(cmp_all_alleles_emit_order);
                let mut run_paths = self.spilled_runs.swap_remove(&chr).unwrap_or_default();
                if run_paths.is_empty() {
                    for cand in mem_sorted {
                        on_chr_winner(&chr, cand)?;
                    }
                    continue;
                }

                run_paths =
                    self.compact_spilled_runs(run_paths, max_fanin, |chunk_sources, writer| {
                        merge_run_sources_all_alleles(chunk_sources, |winner: V| {
                            winner.write_to(writer).map_err(VardictError::Io)
                        })
                    })?;

                let mut sources: Vec<RunSource<V>> = Vec::with_capacity(run_paths.len() + 1);
                for p in &run_paths {
                    let f = std::fs::File::open(p).map_err(VardictError::Io)?;
                    sources.push(RunSource::File(std::io::BufReader::with_capacity(
                        BUFFER_CAPACITY,
                        f,
                    )));
                }
                if !mem_sorted.is_empty() {
                    sources.push(RunSource::MemVec(mem_sorted.into_iter()));
                }
                merge_run_sources_all_alleles(sources, |winner| on_chr_winner(&chr, winner))?;
                for p in &run_paths {
                    let _ = std::fs::remove_file(p);
                }
                continue;
            }

            let mem_map = self.in_memory.swap_remove(&chr).unwrap_or_default();
            let mut run_paths = self.spilled_runs.swap_remove(&chr).unwrap_or_default();
            if run_paths.is_empty() {
                for (_, cand) in mem_map {
                    on_chr_winner(&chr, cand)?;
                }
                continue;
            }

            let multi_sv_buckets = self.multi_sv_buckets;
            let prefer_nonref_zero = self.prefer_nonref_zero;
            run_paths =
                self.compact_spilled_runs(run_paths, max_fanin, |chunk_sources, writer| {
                    merge_run_sources(
                        chunk_sources,
                        multi_sv_buckets,
                        prefer_nonref_zero,
                        |winner: V| winner.write_to(writer).map_err(VardictError::Io),
                    )
                })?;

            let mut sources: Vec<RunSource<V>> = Vec::with_capacity(run_paths.len() + 1);
            for p in &run_paths {
                let f = std::fs::File::open(p).map_err(VardictError::Io)?;
                sources.push(RunSource::File(std::io::BufReader::with_capacity(
                    BUFFER_CAPACITY,
                    f,
                )));
            }
            if !mem_map.is_empty() {
                sources.push(RunSource::Mem(mem_map.into_values()));
            }
            merge_run_sources(sources, multi_sv_buckets, prefer_nonref_zero, |winner| {
                on_chr_winner(&chr, winner)
            })?;
            for p in &run_paths {
                let _ = std::fs::remove_file(p);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
fn emit_single_vcf_accumulator<W: std::io::Write>(
    vcf_acc: SpillableVcfAccumulator<RawVcfCandidate>,
    config: &config::Config,
    writer: &mut W,
) -> Result<(), VardictError> {
    emit_single_vcf_accumulator_with_contigs(vcf_acc, None, config, writer)
}

fn emit_single_vcf_accumulator_with_contigs<W: std::io::Write>(
    mut vcf_acc: SpillableVcfAccumulator<RawVcfCandidate>,
    vcf_contigs: Option<&[(String, Option<u64>)]>,
    config: &config::Config,
    writer: &mut W,
) -> Result<(), VardictError> {
    let learned_state = if let Some(config::OrientationBiasConfig {
        mode: crate::orientation::OrientationBiasMode::Learned { max_fdr },
        ..
    }) = config.active_orientation_bias()
    {
        let mut agg = crate::orientation::SampleOrientationAggregator::new();
        vcf_acc.visit_winners(|_chr, cand| {
            if let crate::output::vcf::SingleVcfEvent::Record(ref rec) = cand.event {
                rec.observe_learned_orientation(&mut agg);
            }
            Ok(())
        })?;
        Some((agg.fit(), max_fdr))
    } else {
        None
    };

    if let Some(contigs) = vcf_contigs {
        crate::output::vcf::print_vcf_header_with_contigs_and_prior(
            writer,
            config,
            contigs,
            learned_state.as_ref().map(|(p, _)| p),
        )
        .map_err(VardictError::Io)?;
    }

    let exact_tie = config.compat.exact_binary_half_even;
    let mut cur_chr: Option<String> = None;
    let mut streamer = crate::output::vcf::SingleRecordStreamer::from_config(config);
    vcf_acc.emit_all(|chr, mut cand| {
        if cur_chr.as_deref() != Some(chr) {
            if cur_chr.is_some() {
                let prev = std::mem::replace(
                    &mut streamer,
                    crate::output::vcf::SingleRecordStreamer::from_config(config),
                );
                prev.finish(|line| writeln!(writer, "{line}"))
                    .map_err(VardictError::Io)?;
            }
            cur_chr = Some(chr.to_string());
        }
        if let Some((ref prior, max_fdr)) = learned_state {
            if let crate::output::vcf::SingleVcfEvent::Record(ref mut rec) = cand.event {
                rec.patch_learned_orientation_bias(prior, max_fdr, exact_tie);
            }
        }
        streamer
            .push_event(cand.event, |line| writeln!(writer, "{line}"))
            .map_err(VardictError::Io)
    })?;
    if cur_chr.is_some() {
        streamer
            .finish(|line| writeln!(writer, "{line}"))
            .map_err(VardictError::Io)?;
    }
    Ok(())
}

/// Output destination wrapper around buffered stdout, stderr, plain file, or multithreaded BGZF.
/// Uses unlocked BufWriter to eliminate mutex contention with worker diagnostics
/// while reducing syscall overhead by ~1000x for deep WGS output.
pub enum OutputDestination {
    Stdout(std::io::BufWriter<std::io::Stdout>),
    Stderr(std::io::BufWriter<std::io::Stderr>),
    File(std::io::BufWriter<std::fs::File>),
    Bgzf(Box<noodles::bgzf::io::MultithreadedWriter<std::fs::File>>),
}

impl std::fmt::Debug for OutputDestination {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Stdout(_) => f.debug_tuple("Stdout").finish_non_exhaustive(),
            Self::Stderr(_) => f.debug_tuple("Stderr").finish_non_exhaustive(),
            Self::File(_) => f.debug_tuple("File").finish_non_exhaustive(),
            Self::Bgzf(_) => f.debug_tuple("Bgzf").finish_non_exhaustive(),
        }
    }
}

impl std::io::Write for OutputDestination {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            Self::Stdout(w) => w.write(buf),
            Self::Stderr(w) => w.write(buf),
            Self::File(w) => w.write(buf),
            Self::Bgzf(w) => w.write(buf),
        }
    }

    #[inline]
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Self::Stdout(w) => w.flush(),
            Self::Stderr(w) => w.flush(),
            Self::File(w) => w.flush(),
            Self::Bgzf(w) => w.flush(),
        }
    }
}

const BUFFER_CAPACITY: usize = 64 * 1024; // 64 KB

fn sync_file_ignoring_special(file: &std::fs::File) -> Result<(), VardictError> {
    // POSIX/Darwin ENOTTY (25): returned by macOS F_FULLFSYNC / fsync on character devices
    // when accessed via an fd alias or race.
    #[cfg(unix)]
    const UNIX_ENOTTY: i32 = 25;

    if !file.metadata().is_ok_and(|m| m.is_file()) {
        return Ok(());
    }
    match file.sync_all() {
        Ok(()) => Ok(()),
        Err(err)
            if matches!(
                err.kind(),
                std::io::ErrorKind::InvalidInput
                    | std::io::ErrorKind::NotSeekable
                    | std::io::ErrorKind::Unsupported
            ) =>
        {
            Ok(())
        }
        #[cfg(unix)]
        Err(err) if err.raw_os_error() == Some(UNIX_ENOTTY) => Ok(()),
        Err(err) => Err(VardictError::Io(err)),
    }
}

static NEXT_TMP_FILE_SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);

fn append_os_suffix(path: &Path, suffix: &str) -> std::path::PathBuf {
    let mut s = path.as_os_str().to_os_string();
    s.push(suffix);
    std::path::PathBuf::from(s)
}

fn atomic_tmp_path(target: &Path) -> std::path::PathBuf {
    let seq = NEXT_TMP_FILE_SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let pid = std::process::id();
    let nonce = random_tmp_nonce(seq);
    append_os_suffix(target, &format!(".tmp.{pid}.{seq}.{nonce:016x}"))
}

fn open_atomic_tmp_file(target: &Path) -> std::io::Result<(std::fs::File, std::path::PathBuf)> {
    for _ in 0..64 {
        let tmp_path = atomic_tmp_path(target);
        match std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&tmp_path)
        {
            Ok(file) => return Ok((file, tmp_path)),
            Err(err) if err.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(err) => return Err(err),
        }
    }
    Err(std::io::Error::new(
        std::io::ErrorKind::AlreadyExists,
        format!(
            "failed to allocate unique temporary staging file for '{}'",
            target.display()
        ),
    ))
}

#[cfg(unix)]
const UNIX_O_NOFOLLOW: i32 = {
    #[cfg(target_os = "linux")]
    {
        #[cfg(any(
            target_arch = "arm",
            target_arch = "aarch64",
            target_arch = "powerpc",
            target_arch = "powerpc64",
            target_arch = "m68k"
        ))]
        {
            0x8000
        }
        #[cfg(any(
            target_arch = "x86",
            target_arch = "x86_64",
            target_arch = "riscv32",
            target_arch = "riscv64",
            target_arch = "s390x",
            target_arch = "loongarch64",
            target_arch = "mips",
            target_arch = "mips64",
            target_arch = "mips32r6",
            target_arch = "mips64r6",
            target_arch = "sparc",
            target_arch = "sparc64"
        ))]
        {
            0x20000
        }
        #[cfg(not(any(
            target_arch = "arm",
            target_arch = "aarch64",
            target_arch = "powerpc",
            target_arch = "powerpc64",
            target_arch = "m68k",
            target_arch = "x86",
            target_arch = "x86_64",
            target_arch = "riscv32",
            target_arch = "riscv64",
            target_arch = "s390x",
            target_arch = "loongarch64",
            target_arch = "mips",
            target_arch = "mips64",
            target_arch = "mips32r6",
            target_arch = "mips64r6",
            target_arch = "sparc",
            target_arch = "sparc64"
        )))]
        {
            compile_error!("UNIX_O_NOFOLLOW is not defined for this Linux target_arch")
        }
    }
    #[cfg(target_os = "android")]
    {
        #[cfg(any(target_arch = "arm", target_arch = "aarch64"))]
        {
            0x8000
        }
        #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "riscv64"))]
        {
            0x20000
        }
        #[cfg(not(any(
            target_arch = "arm",
            target_arch = "aarch64",
            target_arch = "x86",
            target_arch = "x86_64",
            target_arch = "riscv64"
        )))]
        {
            compile_error!("UNIX_O_NOFOLLOW is not defined for this Android target_arch")
        }
    }
    #[cfg(any(
        target_os = "macos",
        target_os = "ios",
        target_os = "tvos",
        target_os = "watchos",
        target_os = "visionos",
        target_os = "freebsd",
        target_os = "dragonfly",
        target_os = "netbsd",
        target_os = "openbsd"
    ))]
    {
        0x0100
    }
    #[cfg(any(target_os = "solaris", target_os = "illumos", target_os = "emscripten"))]
    {
        0x20000
    }
    #[cfg(target_os = "aix")]
    {
        0x0100_0000
    }
    #[cfg(target_os = "haiku")]
    {
        0x0008_0000
    }
    #[cfg(any(target_os = "cygwin", target_os = "hurd"))]
    {
        0x0010_0000
    }
    #[cfg(not(any(
        target_os = "linux",
        target_os = "android",
        target_os = "macos",
        target_os = "ios",
        target_os = "tvos",
        target_os = "watchos",
        target_os = "visionos",
        target_os = "freebsd",
        target_os = "dragonfly",
        target_os = "netbsd",
        target_os = "openbsd",
        target_os = "solaris",
        target_os = "illumos",
        target_os = "emscripten",
        target_os = "aix",
        target_os = "haiku",
        target_os = "cygwin",
        target_os = "hurd"
    )))]
    {
        compile_error!("UNIX_O_NOFOLLOW is not defined for this Unix target_os")
    }
};

fn open_existing_regular_nofollow(path: &Path) -> std::io::Result<std::fs::File> {
    let mut opts = std::fs::OpenOptions::new();
    opts.write(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.custom_flags(UNIX_O_NOFOLLOW);
    }
    let file = opts.open(path)?;
    if !file.metadata()?.is_file() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            format!("target '{}' is not a regular file", path.display()),
        ));
    }
    Ok(file)
}

fn tbi_output_path(vcf_gz_path: &Path) -> std::path::PathBuf {
    append_os_suffix(vcf_gz_path, ".tbi")
}

fn csi_output_path(vcf_gz_path: &Path) -> std::path::PathBuf {
    append_os_suffix(vcf_gz_path, ".csi")
}

fn is_readonly_parent_fallback_eligible(target: &Path, err: &std::io::Error) -> bool {
    !is_special_stream_or_fd_alias(target)
        && matches!(
            err.kind(),
            std::io::ErrorKind::PermissionDenied | std::io::ErrorKind::ReadOnlyFilesystem
        )
        && std::fs::symlink_metadata(target)
            .is_ok_and(|m| m.is_file() || m.file_type().is_symlink())
}

fn preflight_readonly_index_plan(plan: &OutputIndexPlan) -> std::io::Result<()> {
    let idx_file = open_existing_regular_nofollow(&plan.primary_path).map_err(|e| {
        std::io::Error::new(
            e.kind(),
            format!(
                "cannot write {} index '{}' in read-only parent directory: {e}",
                plan.flag,
                plan.primary_path.display()
            ),
        )
    })?;

    if plan.alt_path.exists() || std::fs::symlink_metadata(&plan.alt_path).is_ok() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            format!(
                "cannot remove stale {} index '{}' in read-only parent directory",
                plan.alt_flag,
                plan.alt_path.display()
            ),
        ));
    }
    *plan.preflight_dst.borrow_mut() = Some(idx_file);
    Ok(())
}

fn is_directory_target(path: &Path) -> bool {
    path.is_dir() || std::fs::symlink_metadata(path).is_ok_and(|m| m.is_dir())
}

fn directory_target_io_error(label: &str, path: &Path) -> std::io::Error {
    std::io::Error::new(
        std::io::ErrorKind::IsADirectory,
        format!("{label} '{}' is a directory", path.display()),
    )
}

/// Maximum bytes moved per write when committing a staged output.
const STAGED_COPY_CHUNK_BYTES: usize = 1024 * 1024;

/// Streams a staged output into its destination in bounded chunks.
///
/// The caller is responsible for validating the source before the destination
/// is truncated (see `StagedFileTarget::commit`).
fn copy_staged(src: &mut impl std::io::Read, dst: &mut impl std::io::Write) -> std::io::Result<()> {
    let mut buf = vec![0u8; STAGED_COPY_CHUNK_BYTES];
    loop {
        let read = std::io::Read::read(src, &mut buf)?;
        if read == 0 {
            return Ok(());
        }
        let chunk = buf.get(..read).ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "staged copy read exceeded its buffer",
            )
        })?;
        std::io::Write::write_all(dst, chunk)?;
    }
}

/// Pinned destination adapter that truncates the file lazily on the first
/// write, so the staged source is validated before old output is lost.
struct TruncateOnFirstWrite<'a> {
    file: &'a mut std::fs::File,
    truncated: bool,
}

impl TruncateOnFirstWrite<'_> {
    fn truncate(&mut self) -> std::io::Result<()> {
        if !self.truncated {
            self.file.set_len(0)?;
            std::io::Seek::seek(self.file, std::io::SeekFrom::Start(0))?;
            self.truncated = true;
        }
        Ok(())
    }
}

impl std::io::Write for TruncateOnFirstWrite<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.truncate()?;
        std::io::Write::write(self.file, buf)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        std::io::Write::flush(self.file)
    }
}

enum StagedFileTarget {
    AtomicTmp {
        final_path: std::path::PathBuf,
        tmp_path: std::path::PathBuf,
        committed: bool,
    },
    DirectTempStaged {
        _scratch_dir: SpillTempDir,
        scratch_path: std::path::PathBuf,
        dst_file: std::fs::File,
    },
    Direct,
}

impl StagedFileTarget {
    fn open(target: &Path) -> std::io::Result<(std::fs::File, Self)> {
        Self::open_with_index_preflight(target, None)
    }

    fn from_pinned_dst_file(dst_file: std::fs::File) -> std::io::Result<(std::fs::File, Self)> {
        Self::from_pinned_dst_file_in(dst_file, &std::env::temp_dir())
    }

    fn from_pinned_dst_file_in(
        dst_file: std::fs::File,
        tmp_base: &Path,
    ) -> std::io::Result<(std::fs::File, Self)> {
        let scratch_dir = SpillTempDir::new_in(tmp_base)?;
        let scratch_path = scratch_dir.path().join("staged_output.bin");
        let file = create_private_spill_file(&scratch_path)?;
        Ok((
            file,
            Self::DirectTempStaged {
                _scratch_dir: scratch_dir,
                scratch_path,
                dst_file,
            },
        ))
    }

    fn open_with_index_preflight(
        target: &Path,
        index_plan: Option<&OutputIndexPlan>,
    ) -> std::io::Result<(std::fs::File, Self)> {
        if is_directory_target(target) {
            return Err(directory_target_io_error("output target", target));
        }
        if is_special_stream_or_fd_alias(target) {
            let file = open_special_or_fd_alias_for_write(target)?;
            return Ok((file, Self::Direct));
        }
        match open_atomic_tmp_file(target) {
            Ok((file, tmp_path)) => Ok((
                file,
                Self::AtomicTmp {
                    final_path: target.to_path_buf(),
                    tmp_path,
                    committed: false,
                },
            )),
            Err(err) if is_readonly_parent_fallback_eligible(target, &err) => {
                // Open and pin the existing regular destination file handle via O_NOFOLLOW
                // WITHOUT `.truncate(true)` so pre-existing target bytes are untouched before
                // commit() and mid-run pathname symlink swaps cannot redirect writes (`AR-9`).
                let dst_file = open_existing_regular_nofollow(target)?;

                if let Some(plan) = index_plan {
                    preflight_readonly_index_plan(plan)?;
                } else if let Some(sidecars) = unindexed_bgzf_stale_sidecars(Some(target), None) {
                    for (flag, sidecar) in sidecars {
                        if sidecar.exists() || std::fs::symlink_metadata(&sidecar).is_ok() {
                            return Err(std::io::Error::new(
                                std::io::ErrorKind::PermissionDenied,
                                format!(
                                    "cannot remove stale {flag} index '{}' in read-only parent directory",
                                    sidecar.display()
                                ),
                            ));
                        }
                    }
                }

                Self::from_pinned_dst_file(dst_file)
            }
            Err(err) => Err(err),
        }
    }

    fn readable_path<'a>(&'a self, final_path: &'a Path) -> &'a Path {
        match self {
            Self::AtomicTmp { tmp_path, .. } => tmp_path.as_path(),
            Self::DirectTempStaged { scratch_path, .. } => scratch_path.as_path(),
            Self::Direct => final_path,
        }
    }

    fn commit(mut self) -> std::io::Result<()> {
        match &mut self {
            Self::AtomicTmp {
                final_path,
                tmp_path,
                committed,
            } => {
                std::fs::rename(&*tmp_path, &*final_path)?;
                *committed = true;
            }
            Self::DirectTempStaged {
                scratch_path,
                dst_file,
                ..
            } => {
                let mut src = std::fs::File::open(&*scratch_path)?;
                // First pass: prove the staged bytes are readable to EOF before
                // the destination is touched, so a failed read cannot destroy
                // the old output (the file is seekable, so the second pass is
                // served from the page cache).
                std::io::copy(&mut src, &mut std::io::sink())?;
                std::io::Seek::seek(&mut src, std::io::SeekFrom::Start(0))?;
                let mut dst = TruncateOnFirstWrite {
                    file: dst_file,
                    truncated: false,
                };
                copy_staged(&mut src, &mut dst)?;
                // Truncate even when the staged output is empty (no write happened).
                dst.truncate()?;
                std::io::Write::flush(&mut dst)?;
                // ponytail: a mid-write I/O error (e.g. ENOSPC) after truncation
                // can still lose the old output: the pinned FD is write-only for
                // O_NOFOLLOW safety, so the previous bytes cannot be read back
                // for a restore.
                sync_file_ignoring_special(dst.file).map_err(|e| match e {
                    VardictError::Io(io_e) => io_e,
                    other => std::io::Error::other(other.to_string()),
                })?;
            }
            Self::Direct => {}
        }
        Ok(())
    }
}

impl Drop for StagedFileTarget {
    fn drop(&mut self) {
        if let Self::AtomicTmp {
            tmp_path,
            committed,
            ..
        } = self
        {
            if !*committed {
                let _ = std::fs::remove_file(tmp_path);
            }
        }
    }
}

/// Creates the persistent buffered output writer according to `--DP` / `--defaultPrinter`.
/// Defaults to stdout; routes to stderr when `--DP ERR` is passed and `-i` (`--splice`) is off
/// (ports CmdParser.java:171-177 and CigarParser.java:105).
pub fn create_output_writer(config: &config::Config) -> OutputDestination {
    if config.debug_print.as_deref() == Some("ERR") && !config.splice {
        OutputDestination::Stderr(std::io::BufWriter::with_capacity(
            BUFFER_CAPACITY,
            std::io::stderr(),
        ))
    } else {
        OutputDestination::Stdout(std::io::BufWriter::with_capacity(
            BUFFER_CAPACITY,
            std::io::stdout(),
        ))
    }
}

/// Backwards-compatible alias for existing call sites.
#[deprecated(
    since = "1.0.10",
    note = "use create_output_writer; removal planned for 2.0"
)]
pub fn get_output_writer(config: &config::Config) -> OutputDestination {
    create_output_writer(config)
}

fn is_bgzf_output_path(path: &Path) -> bool {
    path.extension()
        .and_then(|ext| ext.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz") || ext.eq_ignore_ascii_case("bgz"))
}

fn open_output_writer_with_plan(
    config: &config::Config,
    index_plan: Option<&OutputIndexPlan>,
) -> Result<(OutputDestination, Option<StagedFileTarget>), VardictError> {
    match config.output_path.as_deref() {
        None => Ok((create_output_writer(config), None)),
        Some("-") => Ok((
            OutputDestination::Stdout(std::io::BufWriter::with_capacity(
                BUFFER_CAPACITY,
                std::io::stdout(),
            )),
            None,
        )),
        Some(path_str) => {
            let target = Path::new(path_str);
            let (file, staged) = StagedFileTarget::open_with_index_preflight(target, index_plan)
                .map_err(VardictError::Io)?;
            if is_bgzf_output_path(target) {
                let worker_count = std::num::NonZeroUsize::new(config.threads.clamp(1, 4))
                    .unwrap_or(std::num::NonZeroUsize::MIN);
                Ok((
                    OutputDestination::Bgzf(Box::new(
                        noodles::bgzf::io::MultithreadedWriter::with_worker_count(
                            worker_count,
                            file,
                        ),
                    )),
                    Some(staged),
                ))
            } else {
                Ok((
                    OutputDestination::File(std::io::BufWriter::with_capacity(
                        BUFFER_CAPACITY,
                        file,
                    )),
                    Some(staged),
                ))
            }
        }
    }
}

/// Internal writer abstraction that preserves `run_with_writer`'s complete-stream contract
/// on injected writers while routing `--DP ERR` column headers to `stdout` when invoked via
/// the CLI [`OutputDestination`].
trait EngineWriter: std::io::Write + Sized {
    fn emit_column_header(&mut self, config: &config::Config) -> Result<(), VardictError> {
        crate::output::table::print_header(self, config).map_err(VardictError::Io)
    }

    fn finish_output(mut self) -> Result<(), VardictError> {
        self.flush().map_err(VardictError::Io)
    }
}

impl EngineWriter for OutputDestination {
    fn emit_column_header(&mut self, config: &config::Config) -> Result<(), VardictError> {
        match self {
            Self::Stdout(_) | Self::File(_) | Self::Bgzf(_) => {
                crate::output::table::print_header(self, config).map_err(VardictError::Io)
            }
            Self::Stderr(_) => {
                // SimpleMode/SomaticMode/AmpliconMode/SplicingMode printHeader() always writes
                // the header line to System.out even when `--DP ERR` routes variant rows to System.err.
                let mut stdout = std::io::stdout();
                crate::output::table::print_header(&mut stdout, config)
                    .map_err(VardictError::Io)?;
                std::io::Write::flush(&mut stdout).map_err(VardictError::Io)
            }
        }
    }

    fn finish_output(self) -> Result<(), VardictError> {
        use std::io::Write as _;
        match self {
            Self::Stdout(mut w) => w.flush().map_err(VardictError::Io),
            Self::Stderr(mut w) => w.flush().map_err(VardictError::Io),
            Self::File(mut w) => {
                w.flush().map_err(VardictError::Io)?;
                sync_file_ignoring_special(w.get_ref())
            }
            Self::Bgzf(w) => {
                let file = w.finish().map_err(VardictError::Io)?;
                sync_file_ignoring_special(&file)
            }
        }
    }
}

struct InjectedWriter<W>(W);

impl<W: std::io::Write> std::io::Write for InjectedWriter<W> {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.write(buf)
    }

    #[inline]
    fn flush(&mut self) -> std::io::Result<()> {
        self.0.flush()
    }
}

impl<W: std::io::Write> EngineWriter for InjectedWriter<W> {
    fn emit_column_header(&mut self, config: &config::Config) -> Result<(), VardictError> {
        // `-h` describes the intermediate `.var` columns. For VCF output the CLI's
        // `--DP ERR` path prints it to stdout (Java's `System.out`) while variant rows go to
        // stderr; an injected writer has a single stream, so never interleave the non-VCF
        // header into the VCF.
        if config.emit_intermediate || config.splice {
            crate::output::table::print_header(self, config).map_err(VardictError::Io)
        } else {
            Ok(())
        }
    }
}

const TABIX_MAX_COORD_BP: usize = 536_870_912;
const CSI_MIN_SHIFT: u8 = 14;
const CSI_DEPTH: u8 = 6;
const CSI_DEPTH6_MAX_COORD_BP: u64 = 1u64 << 32;

fn scan_bgzf_vcf_index_records<F>(vcf_gz_path: &Path, mut on_record: F) -> Result<(), VardictError>
where
    F: FnMut(
        &str,
        usize,
        usize,
        noodles::core::Position,
        noodles::core::Position,
        noodles::csi::binning_index::index::reference_sequence::bin::Chunk,
    ) -> Result<(), VardictError>,
{
    let mut reader =
        noodles::bgzf::io::Reader::new(std::fs::File::open(vcf_gz_path).map_err(VardictError::Io)?);
    let mut seen_chroms: rustc_hash::FxHashSet<String> = rustc_hash::FxHashSet::default();
    let mut cur_chrom: Option<(String, usize)> = None;
    let mut line = String::new();
    loop {
        let start_vp = reader.virtual_position();
        let bytes_read =
            std::io::BufRead::read_line(&mut reader, &mut line).map_err(VardictError::Io)?;
        if bytes_read == 0 {
            break;
        }
        let end_vp = reader.virtual_position();
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        let mut fields = trimmed.split('\t');
        let chrom = fields.next().ok_or_else(|| {
            VardictError::Parse("missing VCF CHROM column while indexing".to_string())
        })?;
        if chrom.is_empty() {
            return Err(VardictError::Parse(
                "empty VCF CHROM column while indexing".to_string(),
            ));
        }
        let pos_str = fields.next().ok_or_else(|| {
            VardictError::Parse("missing VCF POS column while indexing".to_string())
        })?;
        let _id = fields.next().ok_or_else(|| {
            VardictError::Parse("missing VCF ID column while indexing".to_string())
        })?;
        let ref_allele = fields.next().ok_or_else(|| {
            VardictError::Parse("missing VCF REF column while indexing".to_string())
        })?;
        let _alt = fields.next();
        let _qual = fields.next();
        let _filter = fields.next();
        let info_opt = fields.next();
        let pos_usize = pos_str.parse::<usize>().map_err(|e| {
            VardictError::Parse(format!("invalid VCF POS '{pos_str}' while indexing: {e}"))
        })?;
        let start_pos = noodles::core::Position::new(pos_usize).ok_or_else(|| {
            VardictError::Parse(format!(
                "VCF POS must be >= 1 while indexing, got {pos_usize}"
            ))
        })?;
        match cur_chrom.as_mut() {
            Some((prev_chr, prev_pos)) if prev_chr == chrom => {
                if pos_usize < *prev_pos {
                    return Err(VardictError::Parse(format!(
                        "unsorted VCF POS while indexing on '{chrom}': {pos_usize} < previous POS {prev_pos}"
                    )));
                }
                *prev_pos = pos_usize;
            }
            _ => {
                if seen_chroms.contains(chrom) {
                    return Err(VardictError::Parse(format!(
                        "non-contiguous VCF CHROM block while indexing: contig '{chrom}' revisited out of order"
                    )));
                }
                if let Some((prev_chr, _)) = cur_chrom.replace((chrom.to_string(), pos_usize)) {
                    seen_chroms.insert(prev_chr);
                }
            }
        }
        let mut info_end: Option<usize> = None;
        if let Some(info) = info_opt.filter(|s| !s.is_empty() && *s != ".") {
            for kv in info.split(';') {
                if let Some(raw_end) = kv.strip_prefix("END=") {
                    if raw_end.is_empty() || !raw_end.bytes().all(|b| b.is_ascii_digit()) {
                        return Err(VardictError::Parse(format!(
                            "invalid VCF INFO/END='{raw_end}' on '{chrom}:{pos_usize}' while indexing"
                        )));
                    }
                    let parsed_end = raw_end.parse::<usize>().map_err(|e| {
                        VardictError::Parse(format!(
                            "overflowing VCF INFO/END='{raw_end}' on '{chrom}:{pos_usize}' while indexing: {e}"
                        ))
                    })?;
                    if parsed_end == 0 {
                        return Err(VardictError::Parse(format!(
                            "VCF INFO/END must be >= 1 on '{chrom}:{pos_usize}' while indexing, got 0"
                        )));
                    }
                    if parsed_end < pos_usize {
                        return Err(VardictError::Parse(format!(
                            "VCF INFO/END ({parsed_end}) < POS ({pos_usize}) on '{chrom}' while indexing"
                        )));
                    }
                    if info_end.is_some() {
                        return Err(VardictError::Parse(format!(
                            "duplicate VCF INFO/END tag on '{chrom}:{pos_usize}' while indexing"
                        )));
                    }
                    info_end = Some(parsed_end);
                }
            }
        }
        let end_usize = match info_end {
            Some(end_val) => end_val,
            None => pos_usize
                .checked_add(ref_allele.len().saturating_sub(1))
                .ok_or_else(|| {
                    VardictError::Parse(format!(
                        "VCF REF span overflows coordinate on '{chrom}:{pos_usize}' while indexing"
                    ))
                })?,
        };
        if (end_usize as u64) > CSI_DEPTH6_MAX_COORD_BP {
            return Err(VardictError::Parse(format!(
                "VCF END coordinate {end_usize} on '{chrom}:{pos_usize}' exceeds CSI depth-6 ceiling ({CSI_DEPTH6_MAX_COORD_BP})"
            )));
        }
        let end_pos = noodles::core::Position::new(end_usize)
            .ok_or_else(|| VardictError::Parse(format!("invalid VCF END {end_usize}")))?;
        let chunk = noodles::csi::binning_index::index::reference_sequence::bin::Chunk::new(
            start_vp, end_vp,
        );
        on_record(chrom, pos_usize, end_usize, start_pos, end_pos, chunk)?;
        line.clear();
    }
    Ok(())
}

fn stage_index_file<F>(
    index_path: &Path,
    preflight_dst: Option<std::fs::File>,
    write_fn: F,
) -> Result<StagedFileTarget, VardictError>
where
    F: FnOnce(std::fs::File) -> std::io::Result<std::fs::File>,
{
    let (file, staged) = match preflight_dst {
        Some(dst_file) => {
            StagedFileTarget::from_pinned_dst_file(dst_file).map_err(VardictError::Io)?
        }
        None => StagedFileTarget::open(index_path).map_err(VardictError::Io)?,
    };
    let inner_file = write_fn(file).map_err(VardictError::Io)?;
    sync_file_ignoring_special(&inner_file)?;
    drop(inner_file);
    Ok(staged)
}

fn stage_vcf_tabix_index_inner(
    readable_vcf: &Path,
    tbi_path: &Path,
    preflight_dst: Option<std::fs::File>,
) -> Result<StagedFileTarget, VardictError> {
    let mut indexer = noodles::tabix::index::Indexer::default();
    indexer.set_header(noodles::csi::binning_index::index::header::Builder::vcf().build());

    scan_bgzf_vcf_index_records(
        readable_vcf,
        |chrom, pos_usize, end_usize, start_pos, end_pos, chunk| {
            if end_usize > TABIX_MAX_COORD_BP {
                return Err(VardictError::Parse(format!(
                    "Tabix (.tbi) index cannot represent coordinates > 536,870,912 bp (saw {chrom}:{pos_usize}-{end_usize}); re-run with --csi instead of --tbi"
                )));
            }
            indexer
                .add_record(chrom, start_pos, end_pos, chunk)
                .map_err(|e| {
                    VardictError::Io(std::io::Error::new(std::io::ErrorKind::InvalidData, e))
                })
        },
    )?;

    let index = indexer.build();
    stage_index_file(tbi_path, preflight_dst, |file| {
        let mut tbi_writer = noodles::tabix::io::Writer::new(file);
        tbi_writer.write_index(&index)?;
        tbi_writer.into_inner().finish()
    })
}

fn stage_vcf_tabix_index_with_preflight(
    readable_vcf: &Path,
    final_vcf: &Path,
    preflight_dst: Option<std::fs::File>,
) -> Result<StagedFileTarget, VardictError> {
    let tbi_path = tbi_output_path(final_vcf);
    if preflight_dst.is_none() && paths_collide(final_vcf, &tbi_path) {
        return Err(VardictError::Parse(format!(
            "--output '{}' and its Tabix index '{}' must not point to the same file",
            final_vcf.display(),
            tbi_path.display()
        )));
    }
    stage_vcf_tabix_index_inner(readable_vcf, &tbi_path, preflight_dst)
}

#[cfg(test)]
fn stage_vcf_tabix_index(
    readable_vcf: &Path,
    final_vcf: &Path,
) -> Result<StagedFileTarget, VardictError> {
    stage_vcf_tabix_index_with_preflight(readable_vcf, final_vcf, None)
}

#[inline]
fn csi_first_window(bin_id: usize, depth: u8) -> usize {
    let first_leaf_bin = 1usize
        .checked_shl(3 * u32::from(depth))
        .map_or(usize::MAX, |n| (n - 1) / 7);
    let mut b = bin_id;
    while b < first_leaf_bin {
        b = b.saturating_mul(8).saturating_add(1);
    }
    b.saturating_sub(first_leaf_bin)
}

/// Stages a CSIv1 depth-6 (`.csi`, `min_shift = 14, depth = 6`) index by first building a
/// `LinearIndex` and mapping each populated bin's `loffset` to its leftmost `16,384 bp` leaf
/// window (`clintval/vartovcf#161`), preventing `noodles`'s `BinnedIndex::update` from omitting
/// root bin `0` or advancing leaf-bin `loffset` past earlier multi-bin spanning SVs.
fn stage_vcf_csi_index_inner(
    readable_vcf: &Path,
    csi_path: &Path,
    preflight_dst: Option<std::fs::File>,
) -> Result<StagedFileTarget, VardictError> {
    use noodles::csi::binning_index::{
        index::reference_sequence::{
            index::{BinnedIndex, LinearIndex},
            ReferenceSequence,
        },
        BinningIndex as _, Indexer, ReferenceSequence as _,
    };

    let mut indexer = Indexer::<LinearIndex>::new(CSI_MIN_SHIFT, CSI_DEPTH).ok_or_else(|| {
        VardictError::Parse(format!(
            "invalid CSI binning parameters ({CSI_MIN_SHIFT}, {CSI_DEPTH})"
        ))
    })?;
    let mut names = noodles::csi::binning_index::index::header::ReferenceSequenceNames::new();

    scan_bgzf_vcf_index_records(
        readable_vcf,
        |chrom, _pos_usize, _end_usize, start_pos, end_pos, chunk| {
            let (ref_id, _) = names.insert_full(chrom.as_bytes().into());
            indexer
                .add_record(Some((ref_id, start_pos, end_pos, true)), chunk)
                .map_err(|e| {
                    VardictError::Io(std::io::Error::new(std::io::ErrorKind::InvalidData, e))
                })
        },
    )?;

    let contig_count = names.len();
    let header = noodles::csi::binning_index::index::header::Builder::vcf()
        .set_reference_sequence_names(names)
        .build();
    let linear = indexer.set_header(header).build(contig_count);
    let reference_sequences = linear
        .reference_sequences()
        .iter()
        .map(|rs| {
            let windows = rs.index();
            let first_nz = windows
                .iter()
                .copied()
                .enumerate()
                .find(|&(_, vp)| vp != Default::default());
            let binned = BinnedIndex::from_iter(rs.bins().keys().map(|&bin_id| {
                let w_idx = csi_first_window(bin_id, linear.depth());
                let raw = windows.get(w_idx).copied().unwrap_or_default();
                let loffset = match first_nz {
                    Some((first_nz_idx, first_nonzero))
                        if w_idx <= first_nz_idx && raw == Default::default() =>
                    {
                        first_nonzero
                    }
                    _ => raw,
                };
                (bin_id, loffset)
            }));
            ReferenceSequence::new(rs.bins().clone(), binned, rs.metadata().cloned())
        })
        .collect();
    let mut builder = noodles::csi::Index::builder()
        .set_min_shift(CSI_MIN_SHIFT)
        .set_depth(CSI_DEPTH)
        .set_reference_sequences(reference_sequences);
    if let Some(hdr) = linear.header().cloned() {
        builder = builder.set_header(hdr);
    }
    if let Some(unmapped) = linear.unplaced_unmapped_record_count() {
        builder = builder.set_unplaced_unmapped_record_count(unmapped);
    }
    let index = builder.build();
    stage_index_file(csi_path, preflight_dst, |file| {
        let mut csi_writer = noodles::csi::io::Writer::new(file);
        csi_writer.write_index(&index)?;
        csi_writer.into_inner().finish()
    })
}

fn stage_vcf_csi_index_with_preflight(
    readable_vcf: &Path,
    final_vcf: &Path,
    preflight_dst: Option<std::fs::File>,
) -> Result<StagedFileTarget, VardictError> {
    let csi_path = csi_output_path(final_vcf);
    if preflight_dst.is_none() && paths_collide(final_vcf, &csi_path) {
        return Err(VardictError::Parse(format!(
            "--output '{}' and its CSI index '{}' must not point to the same file",
            final_vcf.display(),
            csi_path.display()
        )));
    }
    stage_vcf_csi_index_inner(readable_vcf, &csi_path, preflight_dst)
}

#[cfg(test)]
fn stage_vcf_csi_index(
    readable_vcf: &Path,
    final_vcf: &Path,
) -> Result<StagedFileTarget, VardictError> {
    stage_vcf_csi_index_with_preflight(readable_vcf, final_vcf, None)
}

/// Writes a single line to the output handle, propagating I/O errors (including BrokenPipe)
/// so parallel execution terminates promptly without spinning.
pub fn write_output_line<W: std::io::Write>(
    handle: &mut W,
    line: &str,
) -> Result<(), VardictError> {
    writeln!(handle, "{}", line).map_err(VardictError::Io)
}

/// Calling mode resolved from CLI flags and BED auto-detection (`VarDictLauncher.java:46-66`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CallingMode {
    Splicing,
    Amplicon,
    Somatic,
    Simple,
}

impl CallingMode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Splicing => "Splicing",
            Self::Amplicon => "Amplicon",
            Self::Somatic => "Somatic",
            Self::Simple => "Simple",
        }
    }
}

#[derive(Default)]
struct RunTelemetryCounters {
    regions_count: std::sync::atomic::AtomicUsize,
    tiles_count: std::sync::atomic::AtomicUsize,
}

fn read_peak_rss_kb() -> u64 {
    let Ok(status) = std::fs::read_to_string("/proc/self/status") else {
        return 0;
    };
    let parse_kb = |prefix: &str| -> Option<u64> {
        status.lines().find_map(|line| {
            let rest = line.strip_prefix(prefix)?;
            rest.split_whitespace().next()?.parse::<u64>().ok()
        })
    };
    parse_kb("VmHWM:")
        .or_else(|| parse_kb("VmRSS:"))
        .unwrap_or(0)
}

/// Ports `VarDictLauncher.start` (`VarDictLauncher.java:46-66`) mode precedence:
/// 1. `SplicingMode` (`-i`)
/// 2. `-R` region flag or non-amplicon -> `SomaticMode` (paired) or `SimpleMode` (single)
/// 3. `AmpliconMode` (`-a` or 8-col amplicon BED auto-detect)
pub fn resolve_mode(
    splice: bool,
    has_region: bool,
    amplicon_effective: bool,
    paired: bool,
) -> CallingMode {
    if splice {
        CallingMode::Splicing
    } else if has_region || !amplicon_effective {
        if paired {
            CallingMode::Somatic
        } else {
            CallingMode::Simple
        }
    } else {
        CallingMode::Amplicon
    }
}

/// Resolves effective [`config::Config`], [`CallingMode`], and optional preloaded BED lines
/// matching `VarDictLauncher.initResources` and `VarDictLauncher.start`
fn is_regular_seekable_bed(bed_path: &str) -> bool {
    let p = Path::new(bed_path);
    !targets_os_fd_alias(p) && std::fs::metadata(p).is_ok_and(|m| m.is_file())
}

/// Resolves the effective configuration (`amplicon`, `zero_based`, `zero_based_defined`, `sample`)
/// and calling mode without mutating the caller's `Config`. Streams regular BED files in `O(1)`
/// memory and buffers non-regular BED streams (FIFOs/pipes/`/dev/fd/N`) in a single pass (`AR-4`).
fn resolve_effective_config(
    config: &config::Config,
) -> Result<(config::Config, CallingMode, Option<Vec<String>>), VardictError> {
    let mut effective = config.clone();
    if let Some(ts) = effective.tile_size {
        if ts == 0 || ts > MAX_TILE_SIZE {
            return Err(VardictError::Parse(format!(
                "--tile-size must be between 1 and {MAX_TILE_SIZE} (got {ts})"
            )));
        }
        if effective.sv_mode.is_new_engine() && !effective.no_sv {
            let tile_halo_bp = effective.tile_halo_bp();
            let max_sv_tile_size = crate::sv_collect::MAX_LOGICAL_WINDOWS
                .saturating_mul(crate::sv_collect::DEFAULT_WINDOW_SIZE_BP)
                .saturating_sub(tile_halo_bp.saturating_mul(2))
                .saturating_sub(crate::sv_collect::DEFAULT_WINDOW_SIZE_BP);
            if ts > max_sv_tile_size {
                return Err(VardictError::Parse(format!(
                    "--tile-size must be between 1 and {max_sv_tile_size} when --sv={} is active (got {ts}; limited by {} logical windows of {} bp with {} bp tile halo)",
                    effective.sv_mode,
                    crate::sv_collect::MAX_LOGICAL_WINDOWS,
                    crate::sv_collect::DEFAULT_WINDOW_SIZE_BP,
                    tile_halo_bp,
                )));
            }
        }
    }
    if effective
        .reference
        .as_bytes()
        .iter()
        .any(|&b| b < 0x20 || b == 0x7F)
    {
        return Err(VardictError::Parse(
            "reference FASTA path (-G) must not contain ASCII control characters".to_string(),
        ));
    }
    if let Some(ref raw) = effective.sample_regexp {
        crate::config::validate_sample_regexp(raw).map_err(VardictError::Parse)?;
    }
    if let Some(ref raw) = effective.amplicon {
        if crate::config::parse_amplicon_param(raw).is_none() {
            return Err(VardictError::Parse(format!(
                "invalid -a/--amplicon value '{raw}': expected DISTANCE:OVERLAP (e.g. 10:0.95)"
            )));
        }
    }
    effective.validate_vcf_thresholds()?;
    if effective.hotspot.is_some() && effective.hotspot_catalog.is_none() {
        effective.hotspot_catalog =
            crate::hotspot::HotspotCatalog::from_config(&effective)?.map(std::sync::Arc::new);
    }
    let paired = effective.bam.contains('|');
    let has_region = effective.region.is_some();
    let mut preloaded_bed_lines: Option<Vec<String>> = None;

    if effective.preset.is_some()
        && effective.compat.target == crate::config::CompatTarget::VardictJava183
    {
        return Err(VardictError::Parse(
            "Conflicting configuration: --preset requires --compat=v1.1|v1.2|v1.3|off and cannot be combined with --parity or --compat=vardictjava"
                .to_string(),
        ));
    }
    if effective.preset == Some(crate::config::WorkflowPreset::Amplicon) && has_region {
        return Err(VardictError::Parse(
            "--preset amplicon requires an 8-column amplicon BED file and cannot be combined with -R / --region"
                .to_string(),
        ));
    }
    if effective.preset == Some(crate::config::WorkflowPreset::Amplicon) && effective.splice {
        return Err(VardictError::Parse(
            "--preset amplicon cannot be combined with -i / --splice".to_string(),
        ));
    }
    if has_region && effective.preset.is_some() && !effective.zero_based_defined {
        effective.zero_based = false;
    }

    if has_region {
        effective.amplicon = None;
    } else if effective.amplicon.is_none() && effective.preset.is_none() {
        if let Some(ref bed_path) = effective.bed {
            let is_amplicon = if is_regular_seekable_bed(bed_path) {
                crate::regions::detect_amplicon_bed(bed_path, &effective.delimiter)?
            } else {
                let lines = crate::regions::read_bed_lines(bed_path)?;
                let detected =
                    crate::regions::detect_amplicon_bed_from_lines(&lines, &effective.delimiter)?;
                preloaded_bed_lines = Some(lines);
                detected
            };
            if is_amplicon {
                effective.amplicon = Some("10:0.95".to_string());
                if !effective.zero_based_defined {
                    effective.zero_based = true;
                    effective.zero_based_defined = true;
                }
            }
            effective.validate_sv_mode()?;
        }
    }

    if effective.amplicon_single_primer && effective.amplicon.is_none() {
        let msg = if effective.preset.is_some() && !has_region {
            "--amplicon-single-primer (-sp) with --preset wgs|wes|ctdna|hifi|ont requires explicit -a (or use --preset amplicon)"
        } else {
            "--amplicon-single-primer (-sp) requires amplicon mode (-a or an 8-column amplicon BED)"
        };
        return Err(VardictError::Parse(msg.to_string()));
    }

    let mode = resolve_mode(
        effective.splice,
        has_region,
        effective.amplicon.is_some(),
        paired,
    );

    if effective.sv_mode.is_graph_enabled()
        && (mode == CallingMode::Amplicon
            || effective.amplicon.is_some()
            || effective.emit_intermediate)
    {
        return Err(VardictError::Unsupported(format!(
            "--sv={} is not supported in amplicon mode (-a, --preset amplicon, or an 8-column amplicon BED) or with --emit-intermediate (use --sv=local)",
            effective.sv_mode
        )));
    }

    if effective.pileup_sort {
        if !effective.pileup {
            return Err(VardictError::Parse(
                "--pileup-sort requires -p/--pileup".to_string(),
            ));
        }
        if !effective.emit_intermediate {
            return Err(VardictError::Parse(
                "--pileup-sort requires --emit-intermediate".to_string(),
            ));
        }
        if mode != CallingMode::Simple {
            return Err(VardictError::Unsupported(format!(
                "--pileup-sort is only supported in Simple pileup mode (single BAM, no -a/-sp, no -i/--splice); resolved mode: {}",
                mode.as_str()
            )));
        }
    }

    let paired_somatic_amp =
        paired && mode == CallingMode::Amplicon && effective.compat.paired_somatic_amplicon;

    if effective.sample_regexp.is_some()
        || (has_region && paired && (effective.emit_intermediate || effective.splice))
        || paired_somatic_amp
    {
        let keep_sample = effective.sample_explicit
            || (paired_somatic_amp
                && effective.sample_regexp.is_none()
                && effective.sample != "SAMPLE");
        effective.sample = crate::config::resolve_sample_names(
            &effective.bam,
            keep_sample.then_some(effective.sample.as_str()),
            effective.sample_regexp.as_deref(),
            has_region,
            effective.emit_intermediate || effective.splice,
        );
    }

    if mode == CallingMode::Amplicon
        && paired
        && !effective.compat.paired_somatic_amplicon
        && !effective.emit_intermediate
    {
        return Err(VardictError::Unsupported(
            "Paired BAM (-b tumor|normal) with amplicon mode (-a) is not supported in VCF mode (#378) under default --compat=vardictjava; pass --compat=off or --preset amplicon, or use --emit-intermediate (.var) or single-sample BAM"
                .to_string(),
        ));
    }

    if paired
        && (mode == CallingMode::Splicing
            || (mode == CallingMode::Amplicon && !effective.compat.paired_somatic_amplicon))
    {
        if let Some(first_bam_spec) = effective.bam.split('|').next() {
            effective.bam = first_bam_spec.to_string();
        }
    }

    if effective
        .sample
        .as_bytes()
        .iter()
        .any(|&b| b < 0x20 || b == 0x7F)
    {
        return Err(VardictError::Parse(
            "sample name (-N) contains invalid ASCII control characters".to_string(),
        ));
    }

    validate_index_flags(&effective)?;

    // `-h` describes the intermediate `.var` columns only. It must never be
    // interleaved into the VCF stream (the oracle pipeline's R/Perl stages
    // choke on or drop that line), so suppress it for VCF output unless the
    // header goes to stdout while `--DP ERR` routes the VCF itself to stderr
    // (VarDictJava prints the header to System.out in that case).
    let vcf_output = !effective.emit_intermediate && !effective.splice;
    let header_goes_to_stdout =
        effective.output_path.is_none() && effective.debug_print.as_deref() == Some("ERR");
    if vcf_output && !header_goes_to_stdout {
        effective.column_header = false;
    }

    Ok((effective, mode, preloaded_bed_lines))
}

fn validate_index_flags(config: &config::Config) -> Result<(), VardictError> {
    if config.index_output && config.index_csi {
        return Err(VardictError::Parse(
            "--tbi/--index and --csi cannot be used together; choose --tbi (<= 512 Mbp) or --csi (up to 4.29 Gbp)"
                .to_string(),
        ));
    }
    if config.index_output || config.index_csi {
        let flag_label = if config.index_output {
            "--tbi/--index"
        } else {
            "--csi"
        };
        let Some(out_path) = config.output_path.as_deref() else {
            return Err(VardictError::Parse(format!(
                "{flag_label} requires --output <PATH> ending in .vcf.gz or .bgz"
            )));
        };
        let out_path_ref = Path::new(out_path);
        if out_path == "-" || is_special_stream_or_fd_alias(out_path_ref) {
            return Err(VardictError::Parse(
                "--tbi/--csi requires a regular seekable --output file".to_string(),
            ));
        }
        if !is_bgzf_output_path(out_path_ref) {
            return Err(VardictError::Parse(format!(
                "{flag_label} requires --output <PATH> ending in .vcf.gz or .bgz"
            )));
        }
        if config.emit_intermediate || config.splice || config.column_header {
            return Err(VardictError::Parse(format!(
                "{flag_label} is only supported for VCF output (cannot be combined with --emit-intermediate, -i/--splice, or -h/--header)"
            )));
        }
    }
    Ok(())
}

fn resolve_target_path(path: &Path) -> Option<std::path::PathBuf> {
    if let Ok(canon) = std::fs::canonicalize(path) {
        return Some(canon);
    }
    let mut cur = path.to_path_buf();
    for _ in 0..40 {
        match std::fs::read_link(&cur) {
            Ok(target) => {
                cur = if target.is_absolute() {
                    target
                } else {
                    cur.parent()
                        .filter(|p| !p.as_os_str().is_empty())
                        .unwrap_or_else(|| Path::new("."))
                        .join(target)
                };
                if let Ok(canon) = std::fs::canonicalize(&cur) {
                    return Some(canon);
                }
            }
            Err(_) => break,
        }
    }
    normalize_parent_preserving_leaf(&cur)
}

fn normalize_parent_preserving_leaf(p: &Path) -> Option<std::path::PathBuf> {
    let file_name = p.file_name()?;
    let parent = p
        .parent()
        .filter(|par| !par.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let canon_parent = std::fs::canonicalize(parent).ok()?;
    Some(canon_parent.join(file_name))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum OsFdAliasKind {
    SelfStdout,
    SelfStderr,
    SelfOtherFd(u32),
    OtherFd,
}

fn is_ascii_digits_nonempty(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}

fn classify_self_fd_str(n: &str) -> OsFdAliasKind {
    match n {
        "1" => OsFdAliasKind::SelfStdout,
        "2" => OsFdAliasKind::SelfStderr,
        _ => match n.parse::<u32>() {
            Ok(fd) => OsFdAliasKind::SelfOtherFd(fd),
            Err(_) => OsFdAliasKind::OtherFd,
        },
    }
}

fn classify_os_fd_alias_path(path: &Path) -> Option<OsFdAliasKind> {
    use std::path::Component;

    let mut rooted = false;
    let mut parts: Vec<&str> = Vec::new();
    for comp in path.components() {
        match comp {
            Component::Prefix(_) => return None,
            Component::RootDir => {
                rooted = true;
                parts.clear();
            }
            Component::CurDir => {}
            Component::ParentDir => {
                if !rooted {
                    return None;
                }
                let _ = parts.pop();
            }
            Component::Normal(os) => {
                parts.push(os.to_str()?);
            }
        }
    }
    if !rooted {
        return None;
    }
    match parts.as_slice() {
        ["dev", "stdout"] => Some(OsFdAliasKind::SelfStdout),
        ["dev", "stderr"] => Some(OsFdAliasKind::SelfStderr),
        ["dev", "stdin"] => Some(OsFdAliasKind::OtherFd),
        ["dev", "fd", n] if is_ascii_digits_nonempty(n) => Some(classify_self_fd_str(n)),
        ["proc", pid_seg, "fd", n]
            if is_ascii_digits_nonempty(n)
                && (*pid_seg == "self"
                    || *pid_seg == "thread-self"
                    || is_ascii_digits_nonempty(pid_seg)) =>
        {
            let is_self = *pid_seg == "self"
                || *pid_seg == "thread-self"
                || pid_seg.parse::<u32>().ok() == Some(std::process::id());
            if is_self {
                Some(classify_self_fd_str(n))
            } else {
                Some(OsFdAliasKind::OtherFd)
            }
        }
        _ => None,
    }
}

fn is_os_fd_alias_path(path: &Path) -> bool {
    classify_os_fd_alias_path(path).is_some()
}

fn classify_target_os_fd_alias(path: &Path) -> Option<OsFdAliasKind> {
    if let Some(kind) = classify_os_fd_alias_path(path) {
        return Some(kind);
    }
    let mut cur = path.to_path_buf();
    if let Some(norm) = normalize_parent_preserving_leaf(&cur) {
        cur = norm;
        if let Some(kind) = classify_os_fd_alias_path(&cur) {
            return Some(kind);
        }
    }
    for _ in 0..40 {
        let target = std::fs::read_link(&cur).ok()?;
        cur = if target.is_absolute() {
            target
        } else {
            cur.parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
                .join(target)
        };
        if let Some(kind) = classify_os_fd_alias_path(&cur) {
            return Some(kind);
        }
        if let Some(norm) = normalize_parent_preserving_leaf(&cur) {
            cur = norm;
            if let Some(kind) = classify_os_fd_alias_path(&cur) {
                return Some(kind);
            }
        }
    }
    None
}

fn targets_os_fd_alias(path: &Path) -> bool {
    is_os_fd_alias_path(path) || classify_target_os_fd_alias(path).is_some()
}

fn is_special_stream_or_fd_alias(path: &Path) -> bool {
    if targets_os_fd_alias(path) {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileTypeExt as _;
        if let Ok(m) = std::fs::metadata(path) {
            let ft = m.file_type();
            return ft.is_char_device() || ft.is_fifo() || ft.is_socket();
        }
    }
    #[cfg(not(unix))]
    let _ = path;
    false
}

#[cfg(target_os = "linux")]
fn inspect_linux_self_fdinfo(fd: u32) -> (bool, u64) {
    // Linux `O_APPEND` bit in octal `flags:` of `/proc/self/fdinfo/<fd>`:
    // `0o0010` on Alpha/MIPS/PA-RISC/SPARC, `0o2000` on all other Linux architectures.
    #[cfg(any(
        target_arch = "mips",
        target_arch = "mips64",
        target_arch = "sparc",
        target_arch = "sparc64"
    ))]
    const LINUX_O_APPEND: u64 = 0o0010;
    #[cfg(not(any(
        target_arch = "mips",
        target_arch = "mips64",
        target_arch = "sparc",
        target_arch = "sparc64"
    )))]
    const LINUX_O_APPEND: u64 = 0o2000;

    let Ok(info) = std::fs::read_to_string(format!("/proc/self/fdinfo/{fd}")) else {
        return (false, 0);
    };
    let mut is_append = false;
    let mut pos = 0u64;
    for line in info.lines() {
        if let Some(rest) = line.strip_prefix("flags:") {
            if let Ok(flags) = u64::from_str_radix(rest.trim(), 8) {
                is_append = (flags & LINUX_O_APPEND) != 0;
            }
        } else if let Some(rest) = line.strip_prefix("pos:") {
            if let Ok(parsed_pos) = rest.trim().parse::<u64>() {
                pos = parsed_pos;
            }
        }
    }
    (is_append, pos)
}

fn open_special_or_fd_alias_for_write(target: &Path) -> std::io::Result<std::fs::File> {
    #[cfg(unix)]
    {
        match classify_target_os_fd_alias(target) {
            Some(OsFdAliasKind::SelfStdout) => std::os::fd::AsFd::as_fd(&std::io::stdout())
                .try_clone_to_owned()
                .map(std::fs::File::from),
            Some(OsFdAliasKind::SelfStderr) => std::os::fd::AsFd::as_fd(&std::io::stderr())
                .try_clone_to_owned()
                .map(std::fs::File::from),
            Some(OsFdAliasKind::SelfOtherFd(fd)) => {
                #[cfg(target_os = "linux")]
                {
                    let (is_append, pos) = inspect_linux_self_fdinfo(fd);
                    if is_append {
                        std::fs::OpenOptions::new().append(true).open(target)
                    } else {
                        let mut file = std::fs::OpenOptions::new().write(true).open(target)?;
                        if pos > 0 && file.metadata().is_ok_and(|m| m.is_file()) {
                            let _ = std::io::Seek::seek(&mut file, std::io::SeekFrom::Start(pos));
                        }
                        Ok(file)
                    }
                }
                #[cfg(not(target_os = "linux"))]
                {
                    let _ = fd;
                    std::fs::OpenOptions::new().write(true).open(target)
                }
            }
            Some(OsFdAliasKind::OtherFd) | None => {
                std::fs::OpenOptions::new().write(true).open(target)
            }
        }
    }
    #[cfg(not(unix))]
    {
        std::fs::OpenOptions::new().write(true).open(target)
    }
}

#[cfg(unix)]
fn is_dev_null_metadata(m: &std::fs::Metadata) -> bool {
    use std::os::unix::fs::{FileTypeExt as _, MetadataExt as _};
    if !m.file_type().is_char_device() {
        return false;
    }
    let Ok(dn) = std::fs::metadata("/dev/null") else {
        return false;
    };
    dn.file_type().is_char_device()
        && ((m.dev() == dn.dev() && m.ino() == dn.ino()) || m.rdev() == dn.rdev())
}

fn check_pair_collision(a: &Path, b: &Path) -> Option<bool> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt as _;
        let ma = std::fs::metadata(a).ok();
        if ma.as_ref().is_some_and(is_dev_null_metadata) {
            return Some(false);
        }
        let mb = std::fs::metadata(b).ok();
        if mb.as_ref().is_some_and(is_dev_null_metadata) {
            return Some(false);
        }
        if a == b {
            return Some(true);
        }
        if let (Some(ma), Some(mb)) = (ma, mb) {
            if ma.dev() == mb.dev() && ma.ino() == mb.ino() {
                return Some(true);
            }
        }
        None
    }
    #[cfg(not(unix))]
    {
        if a == b {
            Some(true)
        } else {
            None
        }
    }
}

fn paths_collide(a: &Path, b: &Path) -> bool {
    if let Some(decision) = check_pair_collision(a, b) {
        return decision;
    }
    if let (Some(ra), Some(rb)) = (resolve_target_path(a), resolve_target_path(b)) {
        if let Some(decision) = check_pair_collision(&ra, &rb) {
            return decision;
        }
    }
    false
}

fn push_alignment_and_companion_paths(inputs: &mut Vec<std::path::PathBuf>, bam_path: &Path) {
    inputs.push(bam_path.to_path_buf());
    inputs.push(append_os_suffix(bam_path, ".bai"));
    inputs.push(append_os_suffix(bam_path, ".csi"));
    inputs.push(append_os_suffix(bam_path, ".crai"));
    if bam_path.extension().is_some() {
        inputs.push(bam_path.with_extension("bai"));
        inputs.push(bam_path.with_extension("csi"));
        inputs.push(bam_path.with_extension("crai"));
    }
}

fn collect_protected_input_paths(config: &config::Config) -> Vec<std::path::PathBuf> {
    let mut inputs = Vec::new();
    if !config.reference.is_empty() {
        let ref_path = Path::new(&config.reference);
        inputs.push(ref_path.to_path_buf());
        inputs.push(append_os_suffix(ref_path, ".fai"));
        inputs.push(append_os_suffix(ref_path, ".gzi"));
        inputs.push(crate::reference::resolve_fasta_fai_path(ref_path));
        inputs.push(crate::reference::resolve_fasta_gzi_path(ref_path));
        if let Ok(canon_ref) = std::fs::canonicalize(ref_path) {
            if canon_ref != ref_path {
                inputs.push(append_os_suffix(&canon_ref, ".fai"));
                inputs.push(crate::reference::resolve_fasta_fai_path(&canon_ref));
                inputs.push(crate::reference::resolve_fasta_gzi_path(&canon_ref));
            }
        }
    }
    if config.region.is_none() {
        if let Some(ref bed_str) = config.bed {
            if !bed_str.is_empty() {
                inputs.push(std::path::PathBuf::from(bed_str));
            }
        }
    }
    if let Some(ref hs) = config.hotspot {
        if let crate::hotspot::HotspotSource::File(ref hs_path) = hs.source {
            if !hs_path.as_os_str().is_empty() {
                inputs.push(hs_path.clone());
                if let Ok(canon_hs) = std::fs::canonicalize(hs_path) {
                    if canon_hs != *hs_path {
                        inputs.push(canon_hs);
                    }
                }
            }
        }
    }
    for bam_spec in config.bam.split('|') {
        if let Ok(bams) = parse_colon_bams(bam_spec, "") {
            for bam_str in bams {
                let bam_path = Path::new(&bam_str);
                push_alignment_and_companion_paths(&mut inputs, bam_path);
                if let Ok(canon_bam) = std::fs::canonicalize(bam_path) {
                    if canon_bam != bam_path {
                        push_alignment_and_companion_paths(&mut inputs, &canon_bam);
                    }
                }
            }
        }
    }
    inputs
}

struct OutputIndexPlan {
    flag: &'static str,
    primary_path: std::path::PathBuf,
    alt_flag: &'static str,
    alt_path: std::path::PathBuf,
    preflight_dst: std::cell::RefCell<Option<std::fs::File>>,
}

fn output_index_plan(config: &config::Config) -> Option<OutputIndexPlan> {
    let out_str = config.output_path.as_deref().filter(|&p| p != "-")?;
    let out = Path::new(out_str);
    if config.index_output {
        Some(OutputIndexPlan {
            flag: "--tbi",
            primary_path: tbi_output_path(out),
            alt_flag: "--csi",
            alt_path: csi_output_path(out),
            preflight_dst: std::cell::RefCell::new(None),
        })
    } else if config.index_csi {
        Some(OutputIndexPlan {
            flag: "--csi",
            primary_path: csi_output_path(out),
            alt_flag: "--tbi",
            alt_path: tbi_output_path(out),
            preflight_dst: std::cell::RefCell::new(None),
        })
    } else {
        None
    }
}

fn remove_stale_index_sidecar(alt_path: &Path) -> Result<(), VardictError> {
    match std::fs::symlink_metadata(alt_path) {
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(err) => return Err(VardictError::Io(err)),
        Ok(_) => {}
    }
    match std::fs::remove_file(alt_path) {
        Ok(()) => Ok(()),
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(err) => Err(VardictError::Io(err)),
    }
}

#[cfg(unix)]
fn check_active_default_fd_collisions(
    stream_label: &str,
    fd_meta: &std::fs::Metadata,
    protected_inputs: &[std::path::PathBuf],
    stats_opt: Option<&Path>,
) -> Result<(), VardictError> {
    use std::os::unix::fs::MetadataExt as _;

    if is_dev_null_metadata(fd_meta) {
        return Ok(());
    }
    if let Some(stats) = stats_opt {
        if let Ok(st_meta) = std::fs::metadata(stats) {
            if !is_dev_null_metadata(&st_meta)
                && fd_meta.dev() == st_meta.dev()
                && fd_meta.ino() == st_meta.ino()
            {
                return Err(VardictError::Parse(format!(
                    "{stream_label} and --stats-json '{}' must not point to the same file",
                    stats.display()
                )));
            }
        }
    }
    for input in protected_inputs {
        if let Ok(in_meta) = std::fs::metadata(input) {
            if !is_dev_null_metadata(&in_meta)
                && fd_meta.dev() == in_meta.dev()
                && fd_meta.ino() == in_meta.ino()
            {
                return Err(VardictError::Parse(format!(
                    "{stream_label} must not point to the same file as input '{}'",
                    input.display()
                )));
            }
        }
    }
    Ok(())
}

fn unindexed_bgzf_stale_sidecars(
    out_opt: Option<&Path>,
    index_plan: Option<&OutputIndexPlan>,
) -> Option<[(&'static str, std::path::PathBuf); 2]> {
    let out = out_opt?;
    if index_plan.is_some() || !is_bgzf_output_path(out) || is_special_stream_or_fd_alias(out) {
        return None;
    }
    Some([
        ("--tbi", tbi_output_path(out)),
        ("--csi", csi_output_path(out)),
    ])
}

fn validate_io_paths(config: &config::Config) -> Result<(), VardictError> {
    validate_index_flags(config)?;
    if config.stats_json_path.as_deref() == Some("-") {
        return Err(VardictError::Parse(
            "--stats-json '-' (stdout) is not supported; pass a file path or /dev/null".to_string(),
        ));
    }
    let out_opt = config
        .output_path
        .as_deref()
        .filter(|&p| p != "-")
        .map(Path::new);
    let index_plan = output_index_plan(config);
    let unindexed_sidecars = unindexed_bgzf_stale_sidecars(out_opt, index_plan.as_ref());
    let stats_opt = config.stats_json_path.as_deref().map(Path::new);

    if let Some(out) = out_opt {
        if let Some(ref plan) = index_plan {
            if paths_collide(out, &plan.primary_path) {
                return Err(VardictError::Parse(format!(
                    "--output '{}' and its {} index '{}' must not point to the same file",
                    out.display(),
                    plan.flag,
                    plan.primary_path.display()
                )));
            }
            if paths_collide(out, &plan.alt_path) {
                return Err(VardictError::Parse(format!(
                    "--output '{}' and its alternate {} index sidecar '{}' must not point to the same file",
                    out.display(),
                    plan.alt_flag,
                    plan.alt_path.display()
                )));
            }
            if paths_collide(&plan.primary_path, &plan.alt_path) {
                return Err(VardictError::Parse(format!(
                    "--output {} index '{}' and alternate {} index sidecar '{}' must not point to the same file",
                    plan.flag,
                    plan.primary_path.display(),
                    plan.alt_flag,
                    plan.alt_path.display()
                )));
            }
        }
        if let Some(ref sidecars) = unindexed_sidecars {
            for (flag, sidecar) in sidecars {
                if paths_collide(out, sidecar) {
                    return Err(VardictError::Parse(format!(
                        "--output '{}' and its {} index sidecar '{}' must not point to the same file",
                        out.display(),
                        flag,
                        sidecar.display()
                    )));
                }
            }
        }
        if let Some(stats) = stats_opt {
            if paths_collide(out, stats) {
                return Err(VardictError::Parse(
                    "--output and --stats-json must not point to the same file".to_string(),
                ));
            }
            if let Some(ref plan) = index_plan {
                if paths_collide(&plan.primary_path, stats) {
                    return Err(VardictError::Parse(format!(
                        "--output {} index '{}' and --stats-json '{}' must not point to the same file",
                        plan.flag,
                        plan.primary_path.display(),
                        stats.display()
                    )));
                }
                if paths_collide(&plan.alt_path, stats) {
                    return Err(VardictError::Parse(format!(
                        "--output alternate {} index sidecar '{}' and --stats-json '{}' must not point to the same file",
                        plan.alt_flag,
                        plan.alt_path.display(),
                        stats.display()
                    )));
                }
            }
            if let Some(ref sidecars) = unindexed_sidecars {
                for (flag, sidecar) in sidecars {
                    if paths_collide(sidecar, stats) {
                        return Err(VardictError::Parse(format!(
                            "--output {} index sidecar '{}' and --stats-json '{}' must not point to the same file",
                            flag,
                            sidecar.display(),
                            stats.display()
                        )));
                    }
                }
            }
        }
    }

    let protected_inputs = collect_protected_input_paths(config);
    if out_opt.is_some() || index_plan.is_some() || stats_opt.is_some() {
        for input in &protected_inputs {
            if let Some(out) = out_opt {
                if paths_collide(out, input) {
                    return Err(VardictError::Parse(format!(
                        "--output '{}' must not point to the same file as input '{}'",
                        out.display(),
                        input.display()
                    )));
                }
            }
            if let Some(ref plan) = index_plan {
                if paths_collide(&plan.primary_path, input) {
                    return Err(VardictError::Parse(format!(
                        "--output {} index '{}' must not point to the same file as input '{}'",
                        plan.flag,
                        plan.primary_path.display(),
                        input.display()
                    )));
                }
                if paths_collide(&plan.alt_path, input) {
                    return Err(VardictError::Parse(format!(
                        "--output alternate {} index sidecar '{}' must not point to the same file as input '{}'",
                        plan.alt_flag,
                        plan.alt_path.display(),
                        input.display()
                    )));
                }
            }
            if let Some(ref sidecars) = unindexed_sidecars {
                for (flag, sidecar) in sidecars {
                    if paths_collide(sidecar, input) {
                        return Err(VardictError::Parse(format!(
                            "--output {} index sidecar '{}' must not point to the same file as input '{}'",
                            flag,
                            sidecar.display(),
                            input.display()
                        )));
                    }
                }
            }
            if let Some(stats) = stats_opt {
                if paths_collide(stats, input) {
                    return Err(VardictError::Parse(format!(
                        "--stats-json '{}' must not point to the same file as input '{}'",
                        stats.display(),
                        input.display()
                    )));
                }
            }
        }
    }

    #[cfg(unix)]
    {
        let uses_default_stderr = config.output_path.is_none()
            && config.debug_print.as_deref() == Some("ERR")
            && !config.splice;
        let uses_default_stdout = match config.output_path.as_deref() {
            Some("-") => true,
            Some(_) => false,
            None => !uses_default_stderr || config.column_header,
        };
        if uses_default_stdout {
            if let Ok(stdout_meta) = std::os::fd::AsFd::as_fd(&std::io::stdout())
                .try_clone_to_owned()
                .and_then(|fd| std::fs::File::from(fd).metadata())
            {
                let label = if config.output_path.as_deref() == Some("-") {
                    "--output '-' (stdout)"
                } else {
                    "stdout"
                };
                check_active_default_fd_collisions(
                    label,
                    &stdout_meta,
                    &protected_inputs,
                    stats_opt,
                )?;
            }
        }
        if uses_default_stderr {
            if let Ok(stderr_meta) = std::os::fd::AsFd::as_fd(&std::io::stderr())
                .try_clone_to_owned()
                .and_then(|fd| std::fs::File::from(fd).metadata())
            {
                check_active_default_fd_collisions(
                    "stderr (--DP ERR)",
                    &stderr_meta,
                    &protected_inputs,
                    stats_opt,
                )?;
            }
        }
    }

    if let Some(out) = out_opt {
        if is_directory_target(out) {
            return Err(VardictError::Io(directory_target_io_error("--output", out)));
        }
    }
    if let Some(ref plan) = index_plan {
        if is_directory_target(&plan.primary_path) {
            return Err(VardictError::Io(directory_target_io_error(
                plan.flag,
                &plan.primary_path,
            )));
        }
        if is_directory_target(&plan.alt_path) {
            return Err(VardictError::Io(directory_target_io_error(
                plan.alt_flag,
                &plan.alt_path,
            )));
        }
    }
    if let Some(ref sidecars) = unindexed_sidecars {
        for (flag, sidecar) in sidecars {
            if is_directory_target(sidecar) {
                return Err(VardictError::Io(directory_target_io_error(flag, sidecar)));
            }
        }
    }
    if let Some(stats) = stats_opt {
        if is_directory_target(stats) {
            return Err(map_stats_io_err(
                &stats.to_string_lossy(),
                directory_target_io_error("--stats-json", stats),
            ));
        }
    }
    Ok(())
}

fn map_stats_io_err(stats_path: &str, err: std::io::Error) -> VardictError {
    if err.kind() == std::io::ErrorKind::BrokenPipe {
        VardictError::Io(std::io::Error::other(format!(
            "failed to write --stats-json '{stats_path}': {err}"
        )))
    } else {
        VardictError::Io(err)
    }
}

enum PendingStatsJson {
    Staged {
        stats_label: String,
        file: std::fs::File,
        staged: StagedFileTarget,
    },
    DirectPinned {
        stats_label: String,
        dst_file: std::fs::File,
    },
    DirectStream {
        stats_label: String,
        final_path: std::path::PathBuf,
    },
}

impl PendingStatsJson {
    fn open(stats_path: &str) -> Result<Self, VardictError> {
        if stats_path == "-" {
            return Err(VardictError::Parse(
                "--stats-json '-' (stdout) is not supported; pass a file path or /dev/null"
                    .to_string(),
            ));
        }
        let target = Path::new(stats_path);
        if is_directory_target(target) {
            return Err(map_stats_io_err(
                stats_path,
                directory_target_io_error("--stats-json", target),
            ));
        }
        if is_special_stream_or_fd_alias(target) {
            return Ok(Self::DirectStream {
                stats_label: stats_path.to_string(),
                final_path: target.to_path_buf(),
            });
        }
        match open_atomic_tmp_file(target) {
            Ok((file, tmp_path)) => Ok(Self::Staged {
                stats_label: stats_path.to_string(),
                file,
                staged: StagedFileTarget::AtomicTmp {
                    final_path: target.to_path_buf(),
                    tmp_path,
                    committed: false,
                },
            }),
            Err(err) if is_readonly_parent_fallback_eligible(target, &err) => {
                let dst_file = open_existing_regular_nofollow(target)
                    .map_err(|e| map_stats_io_err(stats_path, e))?;
                Ok(Self::DirectPinned {
                    stats_label: stats_path.to_string(),
                    dst_file,
                })
            }
            Err(err) => Err(map_stats_io_err(stats_path, err)),
        }
    }

    fn commit(self, json: &[u8]) -> Result<(), VardictError> {
        use std::io::Write as _;
        match self {
            Self::Staged {
                stats_label,
                mut file,
                staged,
            } => {
                file.write_all(json)
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                file.flush()
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                sync_file_ignoring_special(&file).map_err(|e| match e {
                    VardictError::Io(io_e) => map_stats_io_err(&stats_label, io_e),
                    other => other,
                })?;
                drop(file);
                staged
                    .commit()
                    .map_err(|e| map_stats_io_err(&stats_label, e))
            }
            Self::DirectPinned {
                stats_label,
                mut dst_file,
            } => {
                dst_file
                    .set_len(0)
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                std::io::Seek::seek(&mut dst_file, std::io::SeekFrom::Start(0))
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                dst_file
                    .write_all(json)
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                dst_file
                    .flush()
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                sync_file_ignoring_special(&dst_file).map_err(|e| match e {
                    VardictError::Io(io_e) => map_stats_io_err(&stats_label, io_e),
                    other => other,
                })
            }
            Self::DirectStream {
                stats_label,
                final_path,
            } => {
                let mut file = open_special_or_fd_alias_for_write(&final_path)
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                file.write_all(json)
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                file.flush()
                    .map_err(|e| map_stats_io_err(&stats_label, e))?;
                sync_file_ignoring_special(&file).map_err(|e| match e {
                    VardictError::Io(io_e) => map_stats_io_err(&stats_label, io_e),
                    other => other,
                })
            }
        }
    }
}

/// Main entry point for the engine. Called by the CLI binary.
///
/// Takes a fully-resolved configuration and runs the variant-calling pipeline.
pub fn run(config: &config::Config) -> Result<(), VardictError> {
    struct BamCacheGuard;
    impl Drop for BamCacheGuard {
        fn drop(&mut self) {
            crate::bam::clear_bam_caches();
        }
    }
    crate::bam::clear_bam_caches();
    let _bam_cache_guard = BamCacheGuard;

    crate::runner::run_with_worker_stack_for_bam(&config.bam, || {
        let started = std::time::Instant::now();
        validate_io_paths(config)?;
        let (effective, mode, preloaded_bed_lines) = resolve_effective_config(config)?;
        let pending_stats = if let Some(ref stats_path) = effective.stats_json_path {
            Some(PendingStatsJson::open(stats_path)?)
        } else {
            None
        };
        let index_plan = output_index_plan(&effective);
        let (writer, staged_out) = open_output_writer_with_plan(&effective, index_plan.as_ref())?;
        let telemetry = RunTelemetryCounters::default();
        let engine_res = run_with_engine_writer_and_telemetry(
            &effective,
            mode,
            preloaded_bed_lines,
            writer,
            Some(&telemetry),
        );

        let emit_stats = |pending: PendingStatsJson| -> Result<(), VardictError> {
            let elapsed_ms = started.elapsed().as_millis();
            let peak_rss_kb = read_peak_rss_kb();
            let regions_count = telemetry
                .regions_count
                .load(std::sync::atomic::Ordering::Relaxed);
            let tiles_count = telemetry
                .tiles_count
                .load(std::sync::atomic::Ordering::Relaxed);
            let exceptions_caught = effective
                .exception_counter
                .load(std::sync::atomic::Ordering::Relaxed);
            let json = format!(
                "{{\n  \"mode\": \"{}\",\n  \"threads\": {},\n  \"regions_count\": {},\n  \"tiles_count\": {},\n  \"elapsed_ms\": {},\n  \"peak_rss_kb\": {},\n  \"exceptions_caught\": {}\n}}\n",
                mode.as_str(),
                effective.threads,
                regions_count,
                tiles_count,
                elapsed_ms,
                peak_rss_kb,
                exceptions_caught,
            );
            pending.commit(json.as_bytes())
        };

        match engine_res {
            Ok(()) => {
                let staged_idx = if let Some(ref plan) = index_plan {
                    if let Some(out_path) = effective.output_path.as_deref().filter(|&p| p != "-") {
                        let final_vcf = Path::new(out_path);
                        let readable_vcf = match staged_out.as_ref() {
                            Some(staged) => staged.readable_path(final_vcf),
                            None => final_vcf,
                        };
                        let preflight_dst = plan.preflight_dst.borrow_mut().take();
                        if effective.index_output {
                            Some(stage_vcf_tabix_index_with_preflight(
                                readable_vcf,
                                final_vcf,
                                preflight_dst,
                            )?)
                        } else {
                            Some(stage_vcf_csi_index_with_preflight(
                                readable_vcf,
                                final_vcf,
                                preflight_dst,
                            )?)
                        }
                    } else {
                        None
                    }
                } else {
                    None
                };
                if let Some(staged) = staged_out {
                    staged.commit().map_err(VardictError::Io)?;
                }
                if let Some(staged_idx) = staged_idx {
                    staged_idx.commit().map_err(VardictError::Io)?;
                }
                if let Some(ref plan) = index_plan {
                    remove_stale_index_sidecar(&plan.alt_path)?;
                } else if let Some(sidecars) = unindexed_bgzf_stale_sidecars(
                    effective
                        .output_path
                        .as_deref()
                        .filter(|&p| p != "-")
                        .map(Path::new),
                    None,
                ) {
                    for (_, sidecar) in sidecars {
                        remove_stale_index_sidecar(&sidecar)?;
                    }
                }
                if let Some(pending) = pending_stats {
                    emit_stats(pending)?;
                }
                Ok(())
            }
            Err(err) => {
                drop(staged_out);
                if matches!(effective.output_path.as_deref(), None | Some("-"))
                    && err.is_broken_pipe()
                {
                    if let Some(pending) = pending_stats {
                        emit_stats(pending)?;
                    }
                }
                Err(err)
            }
        }
    })
}

/// Runs the variant-calling pipeline writing all output to `writer` without clearing
/// process-wide BAM/CRAM/FASTA caches before/after the call.
pub fn run_with_writer<W: std::io::Write>(
    config: &config::Config,
    writer: W,
) -> Result<(), VardictError> {
    let (effective, mode, preloaded_bed_lines) = resolve_effective_config(config)?;
    run_with_engine_writer_and_telemetry(
        &effective,
        mode,
        preloaded_bed_lines,
        InjectedWriter(writer),
        None,
    )
}

fn run_with_engine_writer_and_telemetry<W: EngineWriter>(
    config: &config::Config,
    mode: CallingMode,
    preloaded_bed_lines: Option<Vec<String>>,
    mut writer: W,
    telemetry: Option<&RunTelemetryCounters>,
) -> Result<(), VardictError> {
    match run_with_writer_inner(config, mode, preloaded_bed_lines, &mut writer, telemetry) {
        Ok(()) => writer.finish_output(),
        Err(e) => {
            let _ = writer.flush();
            Err(e)
        }
    }
}

struct PreparedTileSeed {
    bam1_steps: Vec<MaxRlStep>,
    bam1_final: i32,
    bam1_active_bams: usize,
    bam1_read_counts: (u64, u64),
    bam2_steps: Vec<MaxRlStep>,
    bam2_final: i32,
    bam2_active_bams: usize,
    bam2_read_counts: (u64, u64),
}

fn parse_target_regions(
    config: &config::Config,
    preloaded_bed_lines: Option<Vec<String>>,
    chromosomes_lengths: &HashMap<String, usize>,
) -> Result<Vec<Vec<crate::regions::Region>>, VardictError> {
    if let Some(ref r_str) = config.region {
        drop(preloaded_bed_lines);
        crate::regions::parse_region_flag(r_str, config, chromosomes_lengths)
    } else if let Some(ref bed_path) = config.bed {
        let zero_based = config.zero_based_defined.then_some(config.zero_based);
        match preloaded_bed_lines {
            Some(bed_lines) => crate::regions::parse_bed_from_lines(
                &bed_lines,
                config,
                chromosomes_lengths,
                zero_based,
            ),
            None => crate::regions::parse_bed(bed_path, config, chromosomes_lengths, zero_based),
        }
    } else {
        Err(VardictError::Parse(
            "Either region (-R) or BED file must be specified".to_string(),
        ))
    }
}

#[derive(Clone, Debug)]
struct TileSketchPlan {
    tile_tid: u32,
    prev_covered_end: u32,
    min_pos: crate::types::Pos1,
    max_pos: crate::types::Pos1,
    spans: Box<[(u32, crate::types::Pos1, crate::types::Pos1)]>,
}

fn read_ordered_header_contigs(path: &Path) -> Result<Vec<(String, u64)>, VardictError> {
    let is_cram = path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"));
    let header = if is_cram {
        let mut reader = noodles::cram::io::reader::Builder::default()
            .build_from_path(path)
            .map_err(VardictError::Io)?;
        reader.read_header().map_err(VardictError::Io)?
    } else {
        let mut reader = noodles::bam::io::reader::Builder
            .build_from_path(path)
            .map_err(VardictError::Io)?;
        reader.read_header().map_err(VardictError::Io)?
    };
    let ref_seqs = header.reference_sequences();
    let mut out = Vec::with_capacity(ref_seqs.len());
    for (name, ref_seq) in ref_seqs.iter() {
        out.push((
            String::from_utf8_lossy(name).into_owned(),
            ref_seq.length().get() as u64,
        ));
    }
    Ok(out)
}

struct GraphSvRunPlan {
    contigs: crate::sv_pass2::ContigTable,
    name_to_tid: std::sync::Arc<indexmap::IndexMap<String, u32>>,
    bed_intervals: std::collections::BTreeMap<u32, Vec<(u32, u32)>>,
}

impl GraphSvRunPlan {
    fn build(
        vcf_contigs: Option<&[(String, Option<u64>)]>,
        bam_lists: &[&[String]],
        regions: &[Vec<crate::regions::Region>],
        config: &config::Config,
    ) -> Result<Self, VardictError> {
        let mut all_bam_lengths: std::collections::BTreeMap<String, u64> =
            std::collections::BTreeMap::new();
        for &list in bam_lists {
            for bam_path in list {
                for (name, len_u64) in read_ordered_header_contigs(Path::new(bam_path))? {
                    let entry = all_bam_lengths.entry(name).or_insert(0);
                    *entry = (*entry).max(len_u64);
                }
            }
        }

        let mut contigs = crate::sv_pass2::ContigTable::new();
        let mut name_to_tid: indexmap::IndexMap<String, u32> = indexmap::IndexMap::new();
        if let Some(vc) = vcf_contigs {
            for (name, opt_len) in vc {
                if name_to_tid.contains_key(name) {
                    continue;
                }
                let len_u64 = opt_len
                    .or_else(|| all_bam_lengths.get(name).copied())
                    .unwrap_or(0);
                let len_u32 = u32::try_from(len_u64).unwrap_or(u32::MAX);
                if let Ok(tid) = u32::try_from(contigs.len()) {
                    contigs.insert(tid, (name.clone(), len_u32));
                    name_to_tid.insert(name.clone(), tid);
                }
            }
        }
        let extra_raw: Vec<String> = all_bam_lengths
            .keys()
            .filter(|k| !name_to_tid.contains_key(k.as_str()))
            .cloned()
            .collect();
        for name in crate::output::vcf::reorder_chromosomes_with_compat(
            &extra_raw,
            config.compat.preserve_mixed_sex_contigs,
        ) {
            let len_u64 = all_bam_lengths.get(&name).copied().unwrap_or(0);
            let len_u32 = u32::try_from(len_u64).unwrap_or(u32::MAX);
            if let Ok(tid) = u32::try_from(contigs.len()) {
                contigs.insert(tid, (name.clone(), len_u32));
                name_to_tid.insert(name, tid);
            }
        }

        let mut raw_bed: std::collections::BTreeMap<u32, Vec<(u32, u32)>> =
            std::collections::BTreeMap::new();
        for seg in regions {
            for reg in seg {
                if let Some(&tid) = name_to_tid.get(&reg.chr) {
                    let (lo_i, hi_i) = crate::postprocess::amplicon::region_target_range_i32(reg);
                    let lo = u32::try_from(lo_i.max(1)).unwrap_or(1);
                    let hi = u32::try_from(hi_i.max(1)).unwrap_or(lo).max(lo);
                    raw_bed.entry(tid).or_default().push((lo, hi));
                }
            }
        }
        let bed_intervals = raw_bed
            .into_iter()
            .map(|(tid, ivs)| (tid, crate::sv_graph::normalize_bed_intervals(&ivs)))
            .collect();

        Ok(Self {
            contigs,
            name_to_tid: std::sync::Arc::new(name_to_tid),
            bed_intervals,
        })
    }
}

fn claim_uncovered_tile_spans(
    covered: &mut std::collections::BTreeMap<u32, u32>,
    tile_start: crate::types::Pos1,
    tile_end: crate::types::Pos1,
) -> Vec<(crate::types::Pos1, crate::types::Pos1)> {
    let lo = tile_start.0.max(1);
    let hi = tile_end.0.max(lo);

    let mut merge_lo = lo;
    let mut merge_hi = hi;
    let mut to_remove: Vec<u32> = Vec::new();
    let mut uncovered: Vec<(crate::types::Pos1, crate::types::Pos1)> = Vec::new();
    let mut cur = lo;
    let mut covered_past_hi = false;

    let start_probe = match covered.range(..=lo).next_back() {
        Some((&p_lo, &p_hi)) if p_hi.saturating_add(1) >= lo => p_lo,
        _ => lo,
    };

    for (&c_lo, &c_hi) in covered.range(start_probe..=hi.saturating_add(1)) {
        if c_hi.saturating_add(1) < lo || c_lo > hi.saturating_add(1) {
            continue;
        }
        merge_lo = merge_lo.min(c_lo);
        merge_hi = merge_hi.max(c_hi);
        to_remove.push(c_lo);

        if !covered_past_hi && c_hi >= cur && c_lo <= hi {
            if c_lo > cur {
                uncovered.push((crate::types::Pos1(cur), crate::types::Pos1(c_lo - 1)));
            }
            if c_hi >= hi {
                covered_past_hi = true;
            } else {
                cur = c_hi + 1;
            }
        }
    }

    if !covered_past_hi && cur <= hi {
        uncovered.push((crate::types::Pos1(cur), crate::types::Pos1(hi)));
    }

    if to_remove.len() == 1 && to_remove.first() == Some(&merge_lo) {
        covered.insert(merge_lo, merge_hi);
    } else {
        for k in to_remove {
            covered.remove(&k);
        }
        covered.insert(merge_lo, merge_hi);
    }

    uncovered
}

#[inline]
fn prev_covered_end_before(
    cov: &std::collections::BTreeMap<u32, u32>,
    lo: crate::types::Pos1,
) -> u32 {
    if lo.0 <= 1 {
        return 0;
    }
    if let Some((&c_lo, &c_hi)) = cov.range(..=lo.0).next_back() {
        if c_lo < lo.0 && c_hi >= lo.0 - 1 {
            return lo.0 - 1;
        }
    }
    cov.range(..lo.0)
        .next_back()
        .map_or(0, |(_, &prev_hi)| prev_hi)
}

fn attach_tile_sketch_plans(
    tile_batches: Vec<Vec<crate::regions::Tile>>,
    plan_opt: Option<&GraphSvRunPlan>,
) -> Vec<Vec<(crate::regions::Tile, Option<TileSketchPlan>)>> {
    let Some(plan) = plan_opt else {
        return tile_batches
            .into_iter()
            .map(|batch| batch.into_iter().map(|t| (t, None)).collect())
            .collect();
    };
    let mut covered_by_chr: std::collections::BTreeMap<
        String,
        std::collections::BTreeMap<u32, u32>,
    > = std::collections::BTreeMap::new();
    type ClaimedTileEntry = (
        crate::regions::Tile,
        Option<(u32, Vec<(crate::types::Pos1, crate::types::Pos1)>)>,
    );
    let claimed_batches: Vec<Vec<ClaimedTileEntry>> = tile_batches
        .into_iter()
        .map(|batch| {
            batch
                .into_iter()
                .map(|t| {
                    let claimed = plan.name_to_tid.get(&t.chr).and_then(|&tile_tid| {
                        let cov = covered_by_chr.entry(t.chr.clone()).or_default();
                        let spans = claim_uncovered_tile_spans(cov, t.start, t.end);
                        (!spans.is_empty()).then_some((tile_tid, spans))
                    });
                    (t, claimed)
                })
                .collect()
        })
        .collect();

    claimed_batches
        .into_iter()
        .map(|batch| {
            batch
                .into_iter()
                .map(|(t, claimed)| {
                    let sk_plan = claimed.and_then(|(tile_tid, raw_spans)| {
                        let cov = covered_by_chr.get(&t.chr)?;
                        let spans_with_prev: Vec<(u32, crate::types::Pos1, crate::types::Pos1)> =
                            raw_spans
                                .into_iter()
                                .map(|(lo, hi)| (prev_covered_end_before(cov, lo), lo, hi))
                                .collect();
                        let &(prev_covered_end, min_pos, _) = spans_with_prev.first()?;
                        let max_pos = spans_with_prev.last()?.2;
                        Some(TileSketchPlan {
                            tile_tid,
                            prev_covered_end,
                            min_pos,
                            max_pos,
                            spans: spans_with_prev.into_boxed_slice(),
                        })
                    });
                    (t, sk_plan)
                })
                .collect()
        })
        .collect()
}

fn vcf_line_existing_local_sv(line: &str) -> Option<crate::sv_pass2::ExistingLocalSv> {
    let mut cols = line.split('\t');
    let _chrom = cols.next()?;
    let pos_str = cols.next()?;
    let _id = cols.next()?;
    let ref_col = cols.next()?;
    let alt_col = cols.next()?;
    let _qual = cols.next()?;
    let flt = cols.next()?;
    let info_col = cols.next()?;

    let pos_u32 = pos_str.parse::<u32>().ok().filter(|&p| p >= 1)?;
    if alt_col.is_empty() || alt_col == "." || crate::output::vcf::is_bnd_alt(alt_col) {
        return None;
    }

    let is_symbolic = alt_col.starts_with('<') && alt_col.ends_with('>');
    let len_diff = ref_col.len().abs_diff(alt_col.len());
    let is_large_equal_complex = !is_symbolic && ref_col.len() >= 30 && alt_col.len() >= 30;

    let mut svtype: Option<&str> = None;
    let mut end_opt: Option<u32> = None;
    let mut svlen_opt: Option<i64> = None;
    let mut status_opt: Option<&str> = None;
    let mut type_opt: Option<&str> = None;

    for tok in info_col.split(';') {
        if let Some(st) = tok.strip_prefix("SVTYPE=") {
            svtype = Some(st);
        } else if let Some(es) = tok.strip_prefix("END=") {
            end_opt = es.parse::<u32>().ok().filter(|&e| e >= 1);
        } else if let Some(sl) = tok.strip_prefix("SVLEN=") {
            svlen_opt = sl.parse::<i64>().ok();
        } else if let Some(st) = tok.strip_prefix("STATUS=") {
            status_opt = Some(st);
        } else if let Some(ty) = tok.strip_prefix("TYPE=") {
            type_opt = Some(ty);
        }
    }

    if !is_symbolic && svtype.is_none() && len_diff < 30 && !is_large_equal_complex {
        return None;
    }
    if svtype.is_some_and(|s| s.eq_ignore_ascii_case("BND")) {
        return None;
    }

    let sym_inner = alt_col
        .strip_prefix('<')
        .and_then(|s| s.strip_suffix('>'))
        .unwrap_or("");
    let sym_bytes = sym_inner.as_bytes();
    let kind = if (is_symbolic
        && (sym_inner.eq_ignore_ascii_case("INV")
            || sym_bytes
                .get(..3)
                .is_some_and(|p| p.eq_ignore_ascii_case(b"INV"))))
        || svtype.is_some_and(|s| {
            s.eq_ignore_ascii_case("INV")
                || s.as_bytes()
                    .get(..3)
                    .is_some_and(|p| p.eq_ignore_ascii_case(b"INV"))
        })
        || type_opt == Some("Inversion")
    {
        crate::sv_pass2::LocalSvKind::Inv
    } else if is_symbolic {
        if sym_inner.eq_ignore_ascii_case("DEL")
            || sym_bytes
                .get(..3)
                .is_some_and(|p| p.eq_ignore_ascii_case(b"DEL"))
        {
            crate::sv_pass2::LocalSvKind::DelLike
        } else {
            crate::sv_pass2::LocalSvKind::InsDupLike
        }
    } else if let Some(st) = svtype {
        let st_bytes = st.as_bytes();
        if st.eq_ignore_ascii_case("DEL")
            || st_bytes
                .get(..3)
                .is_some_and(|p| p.eq_ignore_ascii_case(b"DEL"))
        {
            crate::sv_pass2::LocalSvKind::DelLike
        } else if st.eq_ignore_ascii_case("INS")
            || st.eq_ignore_ascii_case("DUP")
            || st_bytes
                .get(..3)
                .is_some_and(|p| p.eq_ignore_ascii_case(b"DUP"))
        {
            crate::sv_pass2::LocalSvKind::InsDupLike
        } else if alt_col.len() < ref_col.len() {
            crate::sv_pass2::LocalSvKind::DelLike
        } else if alt_col.len() > ref_col.len() {
            crate::sv_pass2::LocalSvKind::InsDupLike
        } else {
            crate::sv_pass2::LocalSvKind::Inv
        }
    } else if alt_col.len() < ref_col.len() {
        crate::sv_pass2::LocalSvKind::DelLike
    } else if alt_col.len() > ref_col.len() {
        crate::sv_pass2::LocalSvKind::InsDupLike
    } else {
        crate::sv_pass2::LocalSvKind::Inv
    };

    let sv_len_abs = if let Some(sl) = svlen_opt {
        u32::try_from(sl.unsigned_abs()).unwrap_or(u32::MAX)
    } else if let Some(e) = end_opt {
        e.saturating_sub(pos_u32)
    } else if !is_symbolic {
        let diff_u32 = u32::try_from(len_diff).unwrap_or(u32::MAX);
        if diff_u32 > 0 {
            diff_u32
        } else {
            u32::try_from(ref_col.len()).unwrap_or(u32::MAX)
        }
    } else {
        0
    };

    let end_u32 = if let Some(e) = end_opt {
        e.max(pos_u32)
    } else if !is_symbolic {
        let ref_span = u32::try_from(ref_col.len().saturating_sub(1)).unwrap_or(0);
        pos_u32.saturating_add(ref_span)
    } else if kind == crate::sv_pass2::LocalSvKind::DelLike
        || kind == crate::sv_pass2::LocalSvKind::Inv
    {
        pos_u32.saturating_add(sv_len_abs)
    } else {
        pos_u32
    };

    Some(crate::sv_pass2::ExistingLocalSv {
        pos: crate::types::Pos1(pos_u32),
        end_pos: crate::types::Pos1(end_u32),
        sv_len_abs,
        kind,
        is_pass: flt == "PASS",
        is_somatic_status: status_opt.is_some_and(|st| st.contains("Somatic")),
    })
}

fn ensure_pass2_partner_contigs_in_header(
    vcf_contigs: &mut Vec<(String, Option<u64>)>,
    plan: &GraphSvRunPlan,
    pass2_out: &crate::sv_pass2::Pass2Output,
    config: &config::Config,
) {
    let mut existing: rustc_hash::FxHashSet<String> =
        vcf_contigs.iter().map(|(c, _)| c.clone()).collect();
    let mut missing_raw: Vec<String> = Vec::new();
    for pair in &pass2_out.bnd_pairs {
        if config.vcf_pass_only && !pair.bp1.is_pass() {
            continue;
        }
        for cname in [
            pair.bp1.chrom.as_str(),
            pair.bp1.mate_chrom.as_str(),
            pair.bp2.chrom.as_str(),
            pair.bp2.mate_chrom.as_str(),
        ] {
            if !cname.is_empty()
                && crate::reference::is_valid_contig_name_bytes(cname.as_bytes())
                && existing.insert(cname.to_string())
            {
                missing_raw.push(cname.to_string());
            }
        }
    }
    for ins in &pass2_out.rescued_ins {
        if config.vcf_pass_only && !ins.is_pass() {
            continue;
        }
        let cname = ins.chrom.as_str();
        if !cname.is_empty()
            && crate::reference::is_valid_contig_name_bytes(cname.as_bytes())
            && existing.insert(cname.to_string())
        {
            missing_raw.push(cname.to_string());
        }
    }
    if missing_raw.is_empty() {
        return;
    }
    for cname in crate::output::vcf::reorder_chromosomes_with_compat(
        &missing_raw,
        config.compat.preserve_mixed_sex_contigs,
    ) {
        let opt_len = plan
            .name_to_tid
            .get(&cname)
            .and_then(|tid| plan.contigs.get(tid))
            .and_then(|&(_, len)| (len > 0).then_some(u64::from(len)));
        vcf_contigs.push((cname, opt_len));
    }
}

fn variant_from_pass2_sample(
    pos_i32: i32,
    ref_str: &str,
    alt_str: &str,
    is_symbolic: bool,
    sv_len: i32,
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
) -> crate::variations::Variant {
    let mut v = crate::variations::Variant::new();
    let dp_i = i32::try_from(dp).unwrap_or(i32::MAX);
    let vd_i = i32::try_from(vd).unwrap_or(i32::MAX);
    let rf_i = i32::try_from(ref_fwd).unwrap_or(i32::MAX);
    let rr_i = i32::try_from(ref_rev).unwrap_or(i32::MAX);
    let af_raw = i32::try_from(alt_fwd).unwrap_or(i32::MAX);
    let ar_raw = i32::try_from(alt_rev).unwrap_or(i32::MAX);
    let (af_i, ar_i) = if i64::from(af_raw) + i64::from(ar_raw) == i64::from(vd_i) {
        (af_raw, ar_raw)
    } else if af_raw == 0 && ar_raw == 0 {
        (vd_i, 0)
    } else {
        let clamped_f = af_raw.min(vd_i);
        (clamped_f, vd_i.saturating_sub(clamped_f))
    };
    let min_dp =
        (i64::from(rf_i) + i64::from(rr_i) + i64::from(vd_i)).min(i64::from(i32::MAX)) as i32;
    let eff_dp = dp_i.max(min_dp);
    let freq = if eff_dp > 0 {
        (f64::from(vd_i) / f64::from(eff_dp)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let ref_bias = if rf_i <= 0 && rr_i <= 0 {
        '0'
    } else if rf_i > 0 && rr_i > 0 {
        '2'
    } else {
        '1'
    };
    let alt_bias = if af_i <= 0 && ar_i <= 0 {
        '0'
    } else if af_i > 0 && ar_i > 0 {
        '2'
    } else {
        '1'
    };

    v.start_pos = pos_i32;
    v.end_pos = if is_symbolic {
        pos_i32
    } else {
        pos_i32.saturating_add(i32::try_from(ref_str.len().saturating_sub(1)).unwrap_or(0))
    };
    v.ref_allele = ref_str.to_string();
    v.var_allele = alt_str.to_string();
    v.var_type = v.var_type();
    v.total_pos_cov = eff_dp;
    v.pos_coverage = vd_i;
    v.ref_fwd_cov = rf_i;
    v.ref_rev_cov = rr_i;
    v.fwd = af_i;
    v.rev = ar_i;
    v.bias = format!("{ref_bias};{alt_bias}");
    v.frequency = freq;
    v.hi_freq = freq;
    v.hicnt = vd_i;
    v.hicov = eff_dp;
    v.mean_position = if vd_i > 0 { 25.0 } else { 0.0 };
    v.pstd = vd_i >= 2;
    v.mean_quality = if mean_qual.is_finite() && mean_qual > 0.0 {
        mean_qual
    } else {
        0.0
    };
    v.qstd = vd_i >= 2;
    v.mean_mapping_quality = if mean_mapq.is_finite() && mean_mapq > 0.0 {
        mean_mapq
    } else {
        0.0
    };
    v.hq_lq_ratio = if vd_i > 0 { f64::from(vd_i) * 2.0 } else { 0.0 };
    v.left_seq = "0".to_string();
    v.right_seq = "0".to_string();
    if is_symbolic {
        v.genotype = Some(format!("<INS{}>", sv_len.max(1)));
    }
    v.sv = format!("{sr}-{sp}-1");
    v
}

fn patch_vcf_line_filter_and_imprecise(
    line: &str,
    desired_filter: &str,
    imprecise: bool,
) -> Option<(String, usize, usize)> {
    let flt = if desired_filter.is_empty() || desired_filter.bytes().any(|b| b <= 0x20 || b == 0x7F)
    {
        "PASS"
    } else {
        desired_filter
    };

    let mut tabs = 0usize;
    let mut filter_start = 0usize;
    let mut orig_filter_end = 0usize;
    let mut info_end = 0usize;
    for (idx, b) in line.bytes().enumerate() {
        if b == b'\t' {
            tabs += 1;
            if tabs == 6 {
                filter_start = idx + 1;
            } else if tabs == 7 {
                orig_filter_end = idx;
            } else if tabs == 8 {
                info_end = idx;
                break;
            }
        }
    }
    if tabs < 8 || filter_start >= orig_filter_end || orig_filter_end >= info_end {
        return None;
    }

    let prefix = line.get(..filter_start)?;
    let info_with_leading_tab = line.get(orig_filter_end..info_end)?;
    let suffix_from_fmt_tab = line.get(info_end..)?;

    let mut out = String::with_capacity(line.len().saturating_add(flt.len()).saturating_add(16));
    out.push_str(prefix);
    out.push_str(flt);
    let new_filter_end = out.len();

    if imprecise && !info_with_leading_tab.contains(";IMPRECISE") {
        if let Some(split_off) = info_with_leading_tab.find(";SPLITREAD=") {
            out.push_str(info_with_leading_tab.get(..split_off)?);
            out.push_str(";IMPRECISE");
            out.push_str(info_with_leading_tab.get(split_off..)?);
        } else {
            out.push_str(info_with_leading_tab);
            out.push_str(";IMPRECISE");
        }
    } else {
        out.push_str(info_with_leading_tab);
    }
    out.push_str(suffix_from_fmt_tab);

    Some((out, filter_start, new_filter_end))
}

fn insert_pass2_single_into_vcf_acc(
    pass2_out: &crate::sv_pass2::Pass2Output,
    vcf_acc: &mut SpillableVcfAccumulator<RawVcfCandidate>,
    config: &config::Config,
) -> Result<(), VardictError> {
    let exact_tie = config.compat.exact_binary_half_even;
    let multi_sv = !config.vcf_all_alleles
        && (config.compat.canonical_sv_vcf_anchoring
            || config.compat.standard_dup_symbolic_alt
            || config.sv_mode.is_graph_enabled());
    let mut scratch = String::with_capacity(512);

    // 1. Atomic reciprocal `BND` pairs (`OFFTARGET_MATE` partner breakends are explicitly exempt
    //    from `strict_region_bounds` so `MATEID` pairs never orphan).
    for pair in &pass2_out.bnd_pairs {
        for (bp_idx, bp) in [&pair.bp1, &pair.bp2].into_iter().enumerate() {
            let inp = crate::output::vcf::BndVcfFormatInput {
                chrom: &bp.chrom,
                pos: bp.pos,
                id: &bp.id,
                ref_base: bp.ref_base,
                alt: &bp.alt,
                mate_id: &bp.mate_id,
                event_id: &bp.event_id,
                imprecise: bp.imprecise,
                offtarget_mate: bp.offtarget_mate,
                filter: &bp.filter,
                qual: bp.qual,
                dp: bp.dp,
                vd: bp.vd,
                ref_fwd: bp.ref_fwd,
                ref_rev: bp.ref_rev,
                alt_fwd: bp.alt_fwd,
                alt_rev: bp.alt_rev,
                mean_qual: bp.mean_qual,
                mean_mapq: bp.mean_mapq,
                sr: bp.sr,
                sp: bp.sp,
            };
            let event = crate::output::vcf::build_single_bnd_vcf_event(&mut scratch, &inp, config);
            if matches!(event, crate::output::vcf::SingleVcfEvent::Skip) {
                continue;
            }
            let start_pos = i32::try_from(bp.pos.0.max(1)).unwrap_or(i32::MAX);
            let af_4dp = if config.vcf_all_alleles {
                canonical_af_4dp(bp.af(), exact_tie)
            } else {
                crate::types::round_half_even_compat(bp.af(), 4, exact_tie)
            };
            let ref_byte = [bp.ref_base.to_ascii_uppercase()];
            let ref_s = std::str::from_utf8(&ref_byte).unwrap_or("N");
            let bnd_meta = BndBucketMeta {
                mate_tid: bp.mate_tid,
                mate_pos: bp.mate_pos.0,
                orient_bits: bp.orient.orient_bits(),
                event_id: std::sync::Arc::from(bp.event_id.as_str()),
                is_mate2: bp_idx == 1,
            };
            let all_alleles = Some(AllAllelesMeta::boxed_with_bnd(
                start_pos, ref_s, &bp.alt, bnd_meta, 0,
            ));
            vcf_acc.insert(
                &bp.chrom,
                RawVcfCandidate {
                    start_pos,
                    af_4dp,
                    event,
                    all_alleles,
                },
            )?;
        }
    }

    // 2. Rescued `SvMode::Full` EOF `*` unplaced-OEA insertions (`<INS>` or explicit `Insertion`).
    for ins in &pass2_out.rescued_ins {
        if config.vcf_pass_only && !ins.is_pass() {
            continue;
        }
        let pos_i32 = i32::try_from(ins.pos.0.max(1)).unwrap_or(i32::MAX);
        let ref_str = String::from_utf8_lossy(&ins.ref_allele).to_ascii_uppercase();
        let is_sym = ins.is_symbolic_ins();
        let alt_str = if is_sym {
            "<INS>".to_string()
        } else {
            String::from_utf8_lossy(&ins.alt_allele).to_ascii_uppercase()
        };
        let v = variant_from_pass2_sample(
            pos_i32,
            &ref_str,
            &alt_str,
            is_sym,
            ins.sv_len,
            ins.dp,
            ins.vd,
            ins.ref_fwd,
            ins.ref_rev,
            ins.alt_fwd,
            ins.alt_rev,
            ins.mean_qual,
            ins.mean_mapq,
            ins.sr,
            ins.sp,
        );
        let fisher = crate::stats::FisherExact::new_with_mode(
            v.ref_fwd_cov,
            v.ref_rev_cov,
            v.fwd,
            v.rev,
            config.fisher,
        );
        let sbf = fisher.get_p_value();
        let oddratio_buf = fisher.odds_ratio_buf();
        let reg = crate::regions::Region {
            chr: ins.chrom.clone(),
            start: ins.pos,
            end: ins.pos,
            gene: ins.chrom.clone(),
            amplicon: None,
        };
        let filters: Vec<String> = if ins.is_pass() || ins.filter.is_empty() {
            Vec::new()
        } else {
            vec![ins.filter.clone()]
        };
        crate::output::vcf::format_vcf_record_into(
            &mut scratch,
            &v,
            &reg,
            config,
            &filters,
            sbf,
            oddratio_buf.as_str(),
            None,
        );
        let Some((patched_line, fs, fe)) =
            patch_vcf_line_filter_and_imprecise(&scratch, &ins.filter, ins.imprecise)
        else {
            continue;
        };
        let Some(rec) = crate::output::vcf::SingleVcfRecord::from_parts_checked(
            patched_line,
            fs,
            fe,
            pos_i32,
            false,
            ins.is_pass(),
            false,
        ) else {
            continue;
        };
        let af_4dp = if config.vcf_all_alleles {
            canonical_af_4dp(v.frequency, exact_tie)
        } else {
            crate::types::round_half_even_compat(v.frequency, 4, exact_tie)
        };
        let sv_disc = v.symbolic_sv_discriminant();
        let all_alleles = if config.vcf_all_alleles {
            Some(AllAllelesMeta::from_owned_boxed(
                sv_disc,
                v.ref_allele,
                v.var_allele,
                0,
            ))
        } else {
            single_allele_sv_meta_opt(sv_disc, &v.var_allele, multi_sv)
        };
        vcf_acc.insert(
            &ins.chrom,
            RawVcfCandidate {
                start_pos: pos_i32,
                af_4dp,
                event: crate::output::vcf::SingleVcfEvent::Record(rec),
                all_alleles,
            },
        )?;
    }
    Ok(())
}

fn insert_pass2_somatic_into_vcf_acc(
    pass2_out: &crate::sv_pass2::Pass2Output,
    vcf_acc: &mut SpillableVcfAccumulator<SomaticVcfCandidate>,
    config: &config::Config,
) -> Result<(), VardictError> {
    let exact_tie = config.compat.exact_binary_half_even;
    let multi_sv = !config.vcf_all_alleles
        && (config.compat.canonical_sv_vcf_anchoring
            || config.compat.standard_dup_symbolic_alt
            || config.sv_mode.is_graph_enabled());
    let mut scratch = String::with_capacity(512);

    // 1. Atomic reciprocal somatic `BND` pairs (exempt from `strict_region_bounds`).
    for pair in &pass2_out.bnd_pairs {
        for (bp_idx, bp) in [&pair.bp1, &pair.bp2].into_iter().enumerate() {
            if config.vcf_pass_only && !bp.is_pass() {
                continue;
            }
            let som_inp = crate::output::vcf::SomaticBndVcfFormatInput {
                tumor: crate::output::vcf::BndVcfFormatInput {
                    chrom: &bp.chrom,
                    pos: bp.pos,
                    id: &bp.id,
                    ref_base: bp.ref_base,
                    alt: &bp.alt,
                    mate_id: &bp.mate_id,
                    event_id: &bp.event_id,
                    imprecise: bp.imprecise,
                    offtarget_mate: bp.offtarget_mate,
                    filter: &bp.filter,
                    qual: bp.qual,
                    dp: bp.dp,
                    vd: bp.vd,
                    ref_fwd: bp.ref_fwd,
                    ref_rev: bp.ref_rev,
                    alt_fwd: bp.alt_fwd,
                    alt_rev: bp.alt_rev,
                    mean_qual: bp.mean_qual,
                    mean_mapq: bp.mean_mapq,
                    sr: bp.sr,
                    sp: bp.sp,
                },
                status: &bp.status,
                normal_dp: bp.normal_dp,
                normal_vd: bp.normal_vd,
                normal_ref_fwd: bp.normal_ref_fwd,
                normal_ref_rev: bp.normal_ref_rev,
                normal_alt_fwd: bp.normal_alt_fwd,
                normal_alt_rev: bp.normal_alt_rev,
                normal_mean_qual: bp.normal_mean_qual,
                normal_mean_mapq: bp.normal_mean_mapq,
            };
            let rec =
                crate::output::vcf::build_somatic_bnd_vcf_event(&mut scratch, &som_inp, config);
            let start_pos = i32::try_from(bp.pos.0.max(1)).unwrap_or(i32::MAX);
            let af_4dp = if config.vcf_all_alleles {
                canonical_af_4dp(bp.af(), exact_tie)
            } else {
                crate::types::round_half_even_compat(bp.af(), 4, exact_tie)
            };
            let ref_byte = [bp.ref_base.to_ascii_uppercase()];
            let ref_s = std::str::from_utf8(&ref_byte).unwrap_or("N");
            let bnd_meta = BndBucketMeta {
                mate_tid: bp.mate_tid,
                mate_pos: bp.mate_pos.0,
                orient_bits: bp.orient.orient_bits(),
                event_id: std::sync::Arc::from(bp.event_id.as_str()),
                is_mate2: bp_idx == 1,
            };
            let all_alleles = Some(AllAllelesMeta::boxed_with_bnd(
                start_pos, ref_s, &bp.alt, bnd_meta, 0,
            ));
            vcf_acc.insert(
                &bp.chrom,
                SomaticVcfCandidate {
                    start_pos,
                    af_4dp,
                    record: Some(rec),
                    all_alleles,
                },
            )?;
        }
    }

    // 2. Rescued `SvMode::Full` EOF `*` unplaced-OEA somatic insertions.
    for ins in &pass2_out.rescued_ins {
        if config.vcf_pass_only && !ins.is_pass() {
            continue;
        }
        let pos_i32 = i32::try_from(ins.pos.0.max(1)).unwrap_or(i32::MAX);
        let ref_str = String::from_utf8_lossy(&ins.ref_allele).to_ascii_uppercase();
        let is_sym = ins.is_symbolic_ins();
        let alt_str = if is_sym {
            "<INS>".to_string()
        } else {
            String::from_utf8_lossy(&ins.alt_allele).to_ascii_uppercase()
        };
        let v1 = variant_from_pass2_sample(
            pos_i32,
            &ref_str,
            &alt_str,
            is_sym,
            ins.sv_len,
            ins.dp,
            ins.vd,
            ins.ref_fwd,
            ins.ref_rev,
            ins.alt_fwd,
            ins.alt_rev,
            ins.mean_qual,
            ins.mean_mapq,
            ins.sr,
            ins.sp,
        );
        let v2 = variant_from_pass2_sample(
            pos_i32,
            &ref_str,
            &alt_str,
            is_sym,
            ins.sv_len,
            ins.normal_dp,
            ins.normal_vd,
            ins.normal_ref_fwd,
            ins.normal_ref_rev,
            ins.normal_alt_fwd,
            ins.normal_alt_rev,
            ins.normal_mean_qual,
            ins.normal_mean_mapq,
            ins.normal_sr,
            ins.normal_sp,
        );
        let status = if ins.status.is_empty() {
            "StrongSomatic".to_string()
        } else {
            ins.status.clone()
        };
        let status_somatic = status.contains("Somatic");
        let sv = crate::postprocess::somatic::SomaticVariant {
            variant1: v1,
            variant2: Some(v2),
            status,
            sv1: format!("{}-{}-1", ins.sr, ins.sp),
            sv2: format!("{}-{}-1", ins.normal_sr, ins.normal_sp),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let raw_rec = crate::output::vcf::format_paired_vcf_record(&sv, &ins.chrom, config);
        let Some((patched_line, fs, fe)) =
            patch_vcf_line_filter_and_imprecise(raw_rec.as_str(), &ins.filter, ins.imprecise)
        else {
            continue;
        };
        let Some(rec) = crate::output::vcf::PairedVcfRecord::from_parts_checked(
            patched_line,
            fs,
            fe,
            pos_i32,
            false,
            status_somatic,
        ) else {
            continue;
        };
        let af_4dp = if config.vcf_all_alleles {
            canonical_af_4dp(sv.variant1.frequency, exact_tie)
        } else {
            crate::types::round_half_even_compat(sv.variant1.frequency, 4, exact_tie)
        };
        let sv_disc = sv.variant1.symbolic_sv_discriminant();
        let all_alleles = if config.vcf_all_alleles {
            Some(AllAllelesMeta::from_owned_boxed(
                sv_disc,
                sv.variant1.ref_allele,
                sv.variant1.var_allele,
                0,
            ))
        } else {
            single_allele_sv_meta_opt(sv_disc, &sv.variant1.var_allele, multi_sv)
        };
        vcf_acc.insert(
            &ins.chrom,
            SomaticVcfCandidate {
                start_pos: pos_i32,
                af_4dp,
                record: Some(rec),
                all_alleles,
            },
        )?;
    }
    Ok(())
}

type PreparedTilesAndSeeds = (
    Vec<Vec<crate::regions::Tile>>,
    HashMap<MultiTileKey, PreparedTileSeed>,
);

/// Shared zero-clone tile construction and flattened single-pool `250 kbp` band `maxReadLength`
/// pre-scan for `Simple`/`Splicing` (`bam2_bams == None`) and `Somatic` (`bam2_bams == Some(...)`).
fn prepare_tiles_and_prescan(
    config: &config::Config,
    bam1_bams: &[String],
    bam2_bams: Option<&[String]>,
    chromosomes_lengths: &HashMap<String, usize>,
    regions: Vec<Vec<crate::regions::Region>>,
    telemetry: Option<&RunTelemetryCounters>,
) -> Result<PreparedTilesAndSeeds, VardictError> {
    let flat_regions: Vec<crate::regions::Region> = regions.into_iter().flatten().collect();
    let tile_span_100k = config.compat.tile_span_100k;
    validate_total_tiles_ceiling(&flat_regions, config.tile_size, tile_span_100k)?;
    let tile_size = config.tile_size.unwrap_or(DEFAULT_TILE_SIZE);
    let halo = config.tile_halo_bp();
    let reg_tiles_list: Vec<Vec<crate::regions::Tile>> = flat_regions
        .iter()
        .map(|reg| {
            crate::regions::tile(
                reg,
                effective_tile_size(reg, config.tile_size, tile_span_100k),
                halo,
            )
        })
        .collect();
    let multi_idxs: Vec<usize> = reg_tiles_list
        .iter()
        .enumerate()
        .filter_map(|(i, rt)| (rt.len() > 1).then_some(i))
        .collect();

    let mut multi_tile_seeds: HashMap<MultiTileKey, PreparedTileSeed> = HashMap::new();
    if !multi_idxs.is_empty() {
        let init_zeros = vec![0i32; multi_idxs.len()];
        let bam1_scanned = scan_multi_regions_max_read_lengths(
            &config.bam,
            bam1_bams,
            &flat_regions,
            &reg_tiles_list,
            &multi_idxs,
            &init_zeros,
            config,
            chromosomes_lengths,
            PRESCAN_BAND_BP,
            MAX_BAND_CANDIDATE_BYTES,
        )?;
        if let Some(bam2_list) = bam2_bams {
            let bam1_finals: Vec<i32> = bam1_scanned.iter().map(|&(_, f, _, _, _)| f).collect();
            let bam2_scanned = scan_multi_regions_max_read_lengths(
                &config.bam,
                bam2_list,
                &flat_regions,
                &reg_tiles_list,
                &multi_idxs,
                &bam1_finals,
                config,
                chromosomes_lengths,
                PRESCAN_BAND_BP,
                MAX_BAND_CANDIDATE_BYTES,
            )?;
            for (
                (&idx, (bam1_steps, bam1_final, bam1_active_bams, bam1_tot, bam1_dup)),
                (bam2_steps, bam2_final, bam2_active_bams, bam2_tot, bam2_dup),
            ) in multi_idxs.iter().zip(bam1_scanned).zip(bam2_scanned)
            {
                if let Some(reg_tiles) = reg_tiles_list.get(idx) {
                    for ((t, s1), s2) in reg_tiles.iter().zip(bam1_steps).zip(bam2_steps) {
                        multi_tile_seeds.insert(
                            multi_tile_key(t),
                            PreparedTileSeed {
                                bam1_steps: s1,
                                bam1_final,
                                bam1_active_bams,
                                bam1_read_counts: (bam1_tot, bam1_dup),
                                bam2_steps: s2,
                                bam2_final,
                                bam2_active_bams,
                                bam2_read_counts: (bam2_tot, bam2_dup),
                            },
                        );
                    }
                }
            }
        } else {
            for (&idx, (bam1_steps, bam1_final, bam1_active_bams, bam1_tot, bam1_dup)) in
                multi_idxs.iter().zip(bam1_scanned)
            {
                if let Some(reg_tiles) = reg_tiles_list.get(idx) {
                    for (t, s1) in reg_tiles.iter().zip(bam1_steps) {
                        multi_tile_seeds.insert(
                            multi_tile_key(t),
                            PreparedTileSeed {
                                bam1_steps: s1,
                                bam1_final,
                                bam1_active_bams,
                                bam1_read_counts: (bam1_tot, bam1_dup),
                                bam2_steps: Vec::new(),
                                bam2_final: 0,
                                bam2_active_bams: 0,
                                bam2_read_counts: (0, 0),
                            },
                        );
                    }
                }
            }
        }
    }

    let total_tiles_len: usize = reg_tiles_list.iter().map(Vec::len).sum();
    let mut tiles = Vec::with_capacity(total_tiles_len);
    for reg_tiles in reg_tiles_list {
        tiles.extend(reg_tiles);
    }
    if let Some(tel) = telemetry {
        tel.regions_count
            .store(flat_regions.len(), std::sync::atomic::Ordering::Relaxed);
        tel.tiles_count
            .store(tiles.len(), std::sync::atomic::Ordering::Relaxed);
    }
    let tile_batches = crate::regions::batch_tiles(
        tiles,
        tile_size.min(crate::regions::MAX_UNSPLIT_BATCH_BP),
        crate::regions::DEFAULT_MAX_BATCH_TILES,
        config.threads,
    );
    Ok((tile_batches, multi_tile_seeds))
}

fn run_with_writer_inner<W: EngineWriter>(
    config: &config::Config,
    mode: CallingMode,
    preloaded_bed_lines: Option<Vec<String>>,
    mut writer: &mut W,
    telemetry: Option<&RunTelemetryCounters>,
) -> Result<(), VardictError> {
    log::info!("VarDictRust engine starting");

    if mode == CallingMode::Somatic {
        return run_somatic(config, preloaded_bed_lines, writer, telemetry);
    }
    if mode == CallingMode::Amplicon
        && config.bam.contains('|')
        && config.compat.paired_somatic_amplicon
    {
        return run_somatic_amplicon(config, preloaded_bed_lines, writer, telemetry);
    }

    let first_bam_spec = config
        .bam
        .split('|')
        .next()
        .ok_or_else(|| VardictError::Parse("No BAM files specified".to_string()))?;
    let bam_list = parse_colon_bams(first_bam_spec, "No BAM files specified")?;
    let first_bam = bam_list
        .first()
        .map(|s| s.as_str())
        .ok_or_else(|| VardictError::Parse("No BAM files specified".to_string()))?;

    // Read reference lengths from cached BAM/CRAM header
    let chromosomes_lengths = crate::bam::read_reference_lengths(Path::new(first_bam), config)?;

    let regions = parse_target_regions(config, preloaded_bed_lines, &chromosomes_lengths)?;

    // Amplicon mode: process per-amplicon and combine via amplicon post-process
    if mode == CallingMode::Amplicon {
        return run_amplicon(config, &chromosomes_lengths, regions, writer, telemetry);
    }

    let strict_chr_bounds: StrictChrIntervals =
        if config.compat.strict_region_bounds && !config.splice {
            Some(std::sync::Arc::new(build_strict_chr_target_intervals(
                &regions,
            )))
        } else {
            None
        };

    // Prevalidate VCF header & contigs before tile execution so malformed `.fai`
    // fails fast, but defer writing VCF header bytes until all tiles succeed so
    // mid-run BAM/CRAM errors never leave a valid-looking empty VCF on stdout.
    let mut vcf_contigs = if !config.emit_intermediate && !config.splice {
        Some(
            crate::output::vcf::prevalidate_vcf_header_contigs(config, &chromosomes_lengths)
                .map_err(VardictError::Io)?,
        )
    } else {
        if config.column_header {
            writer.emit_column_header(config)?;
        }
        None
    };

    let graph_sv_plan = if config.sv_mode.is_graph_enabled() && !config.no_sv {
        Some(GraphSvRunPlan::build(
            vcf_contigs.as_deref(),
            &[bam_list.as_slice()],
            &regions,
            config,
        )?)
    } else {
        None
    };
    let graph_name_to_tid_worker = graph_sv_plan
        .as_ref()
        .map(|p| std::sync::Arc::clone(&p.name_to_tid));

    let (raw_tile_batches, multi_tile_seeds) = prepare_tiles_and_prescan(
        config,
        &bam_list,
        None,
        &chromosomes_lengths,
        regions,
        telemetry,
    )?;
    let tile_batches = attach_tile_sketch_plans(raw_tile_batches, graph_sv_plan.as_ref());

    let config_clone = config.clone();
    let chromosomes_lengths_clone = chromosomes_lengths.clone();
    let strict_chr_bounds_clone = strict_chr_bounds;

    enum SimpleTileOutput {
        UnSplitVarBlock(String),
        Lines {
            rows: Vec<SplitVarRow>,
            is_split_tile: bool,
            tile_start: crate::types::Pos1,
            tile_end: crate::types::Pos1,
            original_start: crate::types::Pos1,
            original_end: crate::types::Pos1,
        },
        Vcf {
            chr: String,
            records: Vec<RawVcfCandidate>,
        },
        SplitVcf {
            chr: String,
            rows: Vec<SplitVarRow<Option<RawVcfCandidate>>>,
            is_split_tile: bool,
            tile_start: crate::types::Pos1,
            tile_end: crate::types::Pos1,
            original_start: crate::types::Pos1,
            original_end: crate::types::Pos1,
        },
        SeamSplit {
            region: crate::regions::Region,
            variants: Vec<(i32, crate::variations::Variant)>,
            tile_start: crate::types::Pos1,
            tile_end: crate::types::Pos1,
            original_start: crate::types::Pos1,
            original_end: crate::types::Pos1,
        },
    }

    impl SimpleTileOutput {
        fn approx_heap_bytes(&self) -> usize {
            match self {
                Self::UnSplitVarBlock(block) => block.capacity(),
                Self::Lines { rows, .. } => rows
                    .capacity()
                    .saturating_mul(std::mem::size_of::<SplitVarRow>())
                    .saturating_add(
                        rows.iter()
                            .map(SplitVarRow::approx_heap_bytes)
                            .fold(0usize, usize::saturating_add),
                    ),
                Self::Vcf { chr, records } => chr
                    .capacity()
                    .saturating_add(
                        records
                            .capacity()
                            .saturating_sub(records.len())
                            .saturating_mul(std::mem::size_of::<RawVcfCandidate>()),
                    )
                    .saturating_add(
                        records
                            .iter()
                            .map(SpillableCandidate::approx_heap_bytes)
                            .fold(0usize, usize::saturating_add),
                    ),
                Self::SplitVcf { chr, rows, .. } => {
                    chr.capacity()
                        .saturating_add(rows.capacity().saturating_mul(std::mem::size_of::<
                            SplitVarRow<Option<RawVcfCandidate>>,
                        >()))
                        .saturating_add(
                            rows.iter()
                                .map(|r| {
                                    r.approx_heap_bytes_with(|opt| {
                                        opt.as_ref()
                                            .map_or(0, SpillableCandidate::approx_heap_bytes)
                                    })
                                })
                                .fold(0usize, usize::saturating_add),
                        )
                }
                Self::SeamSplit {
                    region, variants, ..
                } => {
                    region
                        .chr
                        .capacity()
                        .saturating_add(region.gene.capacity())
                        .saturating_add(variants.capacity().saturating_mul(std::mem::size_of::<(
                            i32,
                            crate::variations::Variant,
                        )>(
                        )))
                        .saturating_add(
                            variants
                                .iter()
                                .map(|(_, v)| v.approx_heap_bytes())
                                .fold(0usize, usize::saturating_add),
                        )
                }
            }
        }
    }

    let pileup_left_align_ok = !config.pileup || config.compat.pileup_left_align_sort_and_seam;
    // shortcut: --pileup-sort reuses Switch 53's 32,768 bp (163,840 long-read) seam halo.
    // Without left-alignment the only backward displacement is the deletion P-1 anchor, so
    // this is conservative; held rows are bounded by reads in the window. Derive a smaller
    // halo only if RSS evidence demands it.
    let seam_reconcile_simple = !config.splice
        && ((pileup_left_align_ok && crate::variations::canonical_left_align_enabled(config))
            || config.pileup_sort_enabled());
    let mut vcf_acc: SpillableVcfAccumulator<RawVcfCandidate> =
        SpillableVcfAccumulator::from_config(config);
    let mut split_var_deduper: SplitVarDeduper<String> = SplitVarDeduper::default();
    let mut vcf_tile_deduper: SplitVarDeduper<Option<RawVcfCandidate>> = SplitVarDeduper::default();
    let mut cur_vcf_dedup_chr: Option<String> = None;
    type SimpleSeamState = (
        crate::regions::Region,
        Vec<(bool, i32, crate::variations::Variant)>,
        crate::types::Pos1,
    );
    let mut simple_seam: Option<SimpleSeamState> = None;

    let emit_simple_seam_batch =
        |region: &crate::regions::Region,
         variants: Vec<(i32, crate::variations::Variant)>,
         tile_start: crate::types::Pos1,
         tile_end: crate::types::Pos1,
         original_start: crate::types::Pos1,
         original_end: crate::types::Pos1,
         writer: &mut W,
         split_var_deduper: &mut SplitVarDeduper<String>,
         vcf_tile_deduper: &mut SplitVarDeduper<Option<RawVcfCandidate>>,
         cur_vcf_dedup_chr: &mut Option<String>,
         vcf_acc: &mut SpillableVcfAccumulator<RawVcfCandidate>|
         -> Result<(), VardictError> {
            let exact_tie = config.compat.exact_binary_half_even;
            let multi_sv = !config.vcf_all_alleles
                && (config.compat.canonical_sv_vcf_anchoring
                    || config.compat.standard_dup_symbolic_alt);
            if config.emit_intermediate {
                let mut rows = Vec::with_capacity(variants.len());
                let ids = build_simple_seam_split_var_identities(&variants);
                for ((_, v), id) in variants.into_iter().zip(ids) {
                    let mut line = String::new();
                    crate::output::table::simple_row_into_with_compat(
                        &mut line,
                        &v,
                        region,
                        &config.sample,
                        &v.sv,
                        config.fisher,
                        &config.compat,
                    );
                    if config.crispr_cutting_site.unwrap_or(0) != 0 {
                        line.push('\t');
                        crate::util::push_i32(&mut line, v.crispr);
                    }
                    if config.debug {
                        line.push('\t');
                        line.push_str(&v.debug);
                    }
                    let is_sv = !v.sv.is_empty() || v.var_allele.contains('<');
                    rows.push(SplitVarRow {
                        id,
                        is_sv,
                        payload: line,
                    });
                }
                split_var_deduper.accept_tile(
                    rows,
                    true,
                    tile_start,
                    tile_end,
                    original_start,
                    original_end,
                    |line| write_output_line(writer, &line),
                )
            } else {
                let mut scratch = String::with_capacity(512);
                let ids = build_simple_seam_split_var_identities(&variants);
                let mut rows = Vec::with_capacity(variants.len());
                for ((_, v), id) in variants.into_iter().zip(ids) {
                    let is_sv = !v.sv.is_empty() || v.var_allele.contains('<');
                    let payload = if config.vcf_all_alleles
                        && crate::output::vcf::perl_row_skipped(&v.ref_allele)
                    {
                        None
                    } else {
                        let start_pos = v.start_pos;
                        let af_4dp = if config.vcf_all_alleles {
                            canonical_af_4dp(v.frequency, exact_tie)
                        } else {
                            crate::types::round_half_even_compat(v.frequency, 4, exact_tie)
                        };
                        let event = crate::output::vcf::build_single_vcf_event(
                            &mut scratch,
                            &v,
                            region,
                            config,
                            None,
                        );
                        let sv_disc = v.symbolic_sv_discriminant();
                        let all_alleles = if config.vcf_all_alleles {
                            Some(AllAllelesMeta::from_owned_boxed(
                                sv_disc,
                                v.ref_allele,
                                v.var_allele,
                                0,
                            ))
                        } else {
                            single_allele_sv_meta_opt(sv_disc, &v.var_allele, multi_sv)
                        };
                        Some(RawVcfCandidate {
                            start_pos,
                            af_4dp,
                            event,
                            all_alleles,
                        })
                    };
                    rows.push(SplitVarRow { id, is_sv, payload });
                }
                if cur_vcf_dedup_chr.as_deref() != Some(region.chr.as_str()) {
                    if let Some(prev_chr) = cur_vcf_dedup_chr.take() {
                        vcf_tile_deduper.flush_before_unsplit_tile(|maybe_cand| {
                            if let Some(cand) = maybe_cand {
                                vcf_acc.insert(&prev_chr, cand)?;
                            }
                            Ok(())
                        })?;
                    }
                    *cur_vcf_dedup_chr = Some(region.chr.clone());
                }
                vcf_tile_deduper.accept_tile(
                    rows,
                    true,
                    tile_start,
                    tile_end,
                    original_start,
                    original_end,
                    |maybe_cand| {
                        if let Some(cand) = maybe_cand {
                            vcf_acc.insert(&region.chr, cand)?;
                        }
                        Ok(())
                    },
                )
            }
        };

    let mut global_sv_graph = graph_sv_plan
        .is_some()
        .then(crate::sv_graph::GlobalSvGraph::new);

    // Process tiles in parallel, print variants in deterministic index order
    crate::runner::run_parallel_batched_for_bam_weighted(
        &config.bam,
        tile_batches,
        config.threads,
        move |(tile, sketch_plan)| -> Result<
            (SimpleTileOutput, Option<crate::sv_graph::TileSvSketch>),
            VardictError,
        > {
            let _region_guard =
                crate::runner::enter_worker_region(&tile.chr, tile.start.0, tile.end.0);
            let _cram_contig_pin =
                crate::bam::pin_cram_contig_for_spec(&config_clone.bam, &tile.chr, &config_clone);
            let bed_region = crate::regions::Region {
                chr: tile.chr.clone(),
                start: tile.halo_start,
                end: tile.halo_end,
                gene: tile.gene.clone(),
                amplicon: tile.amplicon.clone(),
            };

            let region_for_pileup = crate::regions::Region {
                chr: tile.chr.clone(),
                start: tile.start,
                end: tile.end,
                gene: tile.gene.clone(),
                amplicon: tile.amplicon.clone(),
            };

            let mut reference = crate::reference::Reference::new();
            // Splice pileup runs halo-wide (bed_region) so the owning tile
            // counts junctions anchored at its last active base, then emits
            // owned-only (single-ownership, no cross-tile state).
            let pileup_region = if config_clone.splice {
                &bed_region
            } else {
                &region_for_pileup
            };
            let is_split_tile = tile.start != tile.original_start || tile.end != tile.original_end;
            let parent_orig_start = is_split_tile.then_some(tile.original_start);
            let parent_orig_end = is_split_tile.then_some(tile.original_end);
            let (steps_slice, post_max_rl, parent_active_bams, parent_read_counts) =
                if is_split_tile && !multi_tile_seeds.is_empty() {
                    if let Some(seed) = multi_tile_seeds.get(&multi_tile_key(&tile)) {
                        (
                            seed.bam1_steps.as_slice(),
                            Some(seed.bam1_final),
                            Some(seed.bam1_active_bams),
                            Some(seed.bam1_read_counts),
                        )
                    } else {
                        (&[] as &[MaxRlStep], None, None, None)
                    }
                } else {
                    (&[] as &[MaxRlStep], None, None, None)
                };
            let mut tile_sketch = sketch_plan.as_ref().map(|p| {
                crate::sv_graph::TileSvSketch::new(p.tile_tid, p.min_pos, p.max_pos)
                    .with_prev_covered_end(p.prev_covered_end)
            });
            let var_data = match (
                tile_sketch.as_mut(),
                sketch_plan.as_ref(),
                graph_name_to_tid_worker.as_deref(),
            ) {
                (Some(sk), Some(p), Some(name_map)) => run_pipeline_on_records_ext_with_sa(
                    &bam_list,
                    &tile.chr,
                    pileup_region.start.to_zero_based(),
                    crate::types::Pos0(pileup_region.end.0),
                    Some(&bed_region),
                    &mut reference,
                    pileup_region,
                    if config_clone.splice {
                        PipelineTail::Stop
                    } else {
                        PipelineTail::Full
                    },
                    &config_clone,
                    &chromosomes_lengths_clone,
                    0,
                    None,
                    steps_slice,
                    post_max_rl,
                    parent_orig_start,
                    parent_orig_end,
                    parent_active_bams,
                    parent_read_counts,
                    None,
                    LocalSvPipelineMode::AutoSingleWithSketch {
                        sketch: TileSvSketchCollector {
                            sketch: sk,
                            spans: &p.spans,
                            name_to_tid: name_map,
                        },
                    },
                )?,
                _ => run_pipeline_on_records_ext(
                    &bam_list,
                    &tile.chr,
                    pileup_region.start.to_zero_based(),
                    crate::types::Pos0(pileup_region.end.0),
                    Some(&bed_region),
                    &mut reference,
                    pileup_region,
                    if config_clone.splice {
                        PipelineTail::Stop
                    } else {
                        PipelineTail::Full
                    },
                    &config_clone,
                    &chromosomes_lengths_clone,
                    0,
                    None,
                    steps_slice,
                    post_max_rl,
                    parent_orig_start,
                    parent_orig_end,
                    parent_active_bams,
                    parent_read_counts,
                )?,
            };

            if config_clone.splice {
                let mut rows = Vec::new();
                let mut introns: Vec<&String> = var_data.splice_count.keys().collect();
                introns.sort();
                for intron in introns {
                    if !tile_owns_splice_key(&tile, tile.original_start, tile.original_end, intron)
                    {
                        continue;
                    }
                    let count = var_data.splice_count.get(intron).map(|a| a[0]).unwrap_or(0);
                    rows.push(SplitVarRow {
                        id: SplitVarIdentity::default(),
                        is_sv: false,
                        payload: format!(
                            "{}\t{}\t{}\t{}",
                            config_clone.sample, tile.chr, intron, count
                        ),
                    });
                }
                return Ok((
                    SimpleTileOutput::Lines {
                        rows,
                        is_split_tile: false,
                        tile_start: tile.start,
                        tile_end: tile.end,
                        original_start: tile.original_start,
                        original_end: tile.original_end,
                    },
                    tile_sketch,
                ));
            }

            let builder_region = crate::regions::Region {
                chr: tile.chr,
                start: tile.original_start,
                end: tile.original_end,
                gene: tile.gene,
                amplicon: tile.amplicon,
            };

            let builder = crate::tovars::ToVarsBuilder::new(
                &reference,
                &builder_region,
                &chromosomes_lengths_clone,
                &config_clone,
            );
            let mut aligned_variants = if !config_clone.bam.contains('|')
                && !config_clone.pileup
                && !config_clone.debug
                && config_clone.amplicon.is_none()
            {
                builder.build_aligned_variants_pruned(
                    &var_data,
                    crate::tovars::RefSiteMode::DropAll,
                    &|_| true,
                )
            } else {
                builder.build_aligned_variants(&var_data)
            };
            let chr_strict_slice = strict_chr_bounds_clone
                .as_ref()
                .map(|m| m.get(&builder_region.chr).map_or(&[][..], Vec::as_slice));
            let chr_len_i32 = chromosomes_lengths_clone
                .get(&builder_region.chr)
                .map_or(0, |&len| len.min(i32::MAX as usize) as i32);
            if crate::variations::canonical_left_align_enabled(&config_clone) {
                ensure_left_align_ref_chunks(
                    &mut reference,
                    &builder_region.chr,
                    [&aligned_variants],
                    &config_clone,
                    &chromosomes_lengths_clone,
                )?;
            }
            if config_clone.compat.complex_non_conflicting_ref_depth {
                crate::complex_ref::refresh_complex_ref_depths(
                    &bam_list,
                    &builder_region.chr,
                    &builder_region,
                    None,
                    &mut reference,
                    &mut aligned_variants,
                    &[],
                    var_data.max_read_length,
                    parent_active_bams,
                    &config_clone,
                    &chromosomes_lengths_clone,
                )?;
            }
            if seam_reconcile_simple && is_split_tile {
                let variants =
                    crate::postprocess::simple::simple_post_process_seam_owned_with_bounds_and_ref(
                        &config_clone,
                        &builder_region,
                        aligned_variants,
                        &var_data.splice,
                        chr_strict_slice,
                        Some((&reference, chr_len_i32)),
                    );
                return Ok((
                    SimpleTileOutput::SeamSplit {
                        region: builder_region,
                        variants,
                        tile_start: tile.start,
                        tile_end: tile.end,
                        original_start: tile.original_start,
                        original_end: tile.original_end,
                    },
                    tile_sketch,
                ));
            }
            let variants = if is_split_tile
                && !config_clone.emit_intermediate
                && !config_clone.vcf_all_alleles
            {
                crate::postprocess::simple::simple_post_process_owned_unbucketed_with_bounds_and_ref(
                    &config_clone,
                    &builder_region,
                    aligned_variants,
                    &var_data.splice,
                    chr_strict_slice,
                    Some((&reference, chr_len_i32)),
                )
            } else {
                crate::postprocess::simple::simple_post_process_owned_with_bounds_and_ref(
                    &config_clone,
                    &builder_region,
                    aligned_variants,
                    &var_data.splice,
                    chr_strict_slice,
                    Some((&reference, chr_len_i32)),
                )
            };

            let multi_sv = !config_clone.vcf_all_alleles
                && (config_clone.compat.canonical_sv_vcf_anchoring
                    || config_clone.compat.standard_dup_symbolic_alt);
            if config_clone.emit_intermediate {
                if !is_split_tile {
                    let mut block = String::with_capacity(variants.len().saturating_mul(256));
                    for v in variants {
                        crate::output::table::simple_row_append_with_compat(
                            &mut block,
                            &v,
                            &builder_region,
                            &config_clone.sample,
                            &v.sv,
                            config_clone.fisher,
                            &config_clone.compat,
                        );
                        if config_clone.crispr_cutting_site.unwrap_or(0) != 0 {
                            block.push('\t');
                            crate::util::push_i32(&mut block, v.crispr);
                        }
                        // ports SimpleOutputVariant.java:116-117 (DEBUG appended after crispr)
                        if config_clone.debug {
                            block.push('\t');
                            block.push_str(&v.debug);
                        }
                        block.push('\n');
                    }
                    Ok((SimpleTileOutput::UnSplitVarBlock(block), tile_sketch))
                } else {
                    let mut rows = Vec::with_capacity(variants.len());
                    let ids = build_simple_split_var_identities(&variants, is_split_tile);
                    for (v, id) in variants.into_iter().zip(ids) {
                        let mut line = String::new();
                        crate::output::table::simple_row_into_with_compat(
                            &mut line,
                            &v,
                            &builder_region,
                            &config_clone.sample,
                            &v.sv,
                            config_clone.fisher,
                            &config_clone.compat,
                        );
                        if config_clone.crispr_cutting_site.unwrap_or(0) != 0 {
                            line.push('\t');
                            crate::util::push_i32(&mut line, v.crispr);
                        }
                        // ports SimpleOutputVariant.java:116-117 (DEBUG appended after crispr)
                        if config_clone.debug {
                            line.push('\t');
                            line.push_str(&v.debug);
                        }
                        let is_sv = !v.sv.is_empty() || v.var_allele.contains('<');
                        rows.push(SplitVarRow {
                            id,
                            is_sv,
                            payload: line,
                        });
                    }
                    Ok((
                        SimpleTileOutput::Lines {
                            rows,
                            is_split_tile,
                            tile_start: tile.start,
                            tile_end: tile.end,
                            original_start: tile.original_start,
                            original_end: tile.original_end,
                        },
                        tile_sketch,
                    ))
                }
            } else if is_split_tile {
                let exact_tie = config_clone.compat.exact_binary_half_even;
                let mut scratch = String::with_capacity(512);
                let ids = build_simple_split_var_identities(&variants, true);
                let mut rows = Vec::with_capacity(variants.len());
                for (v, id) in variants.into_iter().zip(ids) {
                    let is_sv = !v.sv.is_empty() || v.var_allele.contains('<');
                    let payload = if config_clone.vcf_all_alleles
                        && crate::output::vcf::perl_row_skipped(&v.ref_allele)
                    {
                        None
                    } else {
                        let start_pos = v.start_pos;
                        let af_4dp = if config_clone.vcf_all_alleles {
                            canonical_af_4dp(v.frequency, exact_tie)
                        } else {
                            crate::types::round_half_even_compat(v.frequency, 4, exact_tie)
                        };
                        let event = crate::output::vcf::build_single_vcf_event(
                            &mut scratch,
                            &v,
                            &builder_region,
                            &config_clone,
                            None,
                        );
                        let sv_disc = v.symbolic_sv_discriminant();
                        let all_alleles = if config_clone.vcf_all_alleles {
                            Some(AllAllelesMeta::from_owned_boxed(
                                sv_disc,
                                v.ref_allele,
                                v.var_allele,
                                0,
                            ))
                        } else {
                            single_allele_sv_meta_opt(sv_disc, &v.var_allele, multi_sv)
                        };
                        Some(RawVcfCandidate {
                            start_pos,
                            af_4dp,
                            event,
                            all_alleles,
                        })
                    };
                    rows.push(SplitVarRow { id, is_sv, payload });
                }
                Ok((
                    SimpleTileOutput::SplitVcf {
                        chr: builder_region.chr,
                        rows,
                        is_split_tile: true,
                        tile_start: tile.start,
                        tile_end: tile.end,
                        original_start: tile.original_start,
                        original_end: tile.original_end,
                    },
                    tile_sketch,
                ))
            } else {
                let exact_tie = config_clone.compat.exact_binary_half_even;
                let mut scratch = String::with_capacity(512);
                let mut records = Vec::with_capacity(variants.len());
                for v in variants {
                    if config_clone.vcf_all_alleles
                        && crate::output::vcf::perl_row_skipped(&v.ref_allele)
                    {
                        continue;
                    }
                    let start_pos = v.start_pos;
                    let af_4dp = if config_clone.vcf_all_alleles {
                        canonical_af_4dp(v.frequency, exact_tie)
                    } else {
                        crate::types::round_half_even_compat(v.frequency, 4, exact_tie)
                    };
                    let event = crate::output::vcf::build_single_vcf_event(
                        &mut scratch,
                        &v,
                        &builder_region,
                        &config_clone,
                        None,
                    );
                    let sv_disc = v.symbolic_sv_discriminant();
                    let all_alleles = if config_clone.vcf_all_alleles {
                        Some(AllAllelesMeta::from_owned_boxed(
                            sv_disc,
                            v.ref_allele,
                            v.var_allele,
                            0,
                        ))
                    } else {
                        single_allele_sv_meta_opt(sv_disc, &v.var_allele, multi_sv)
                    };
                    records.push(RawVcfCandidate {
                        start_pos,
                        af_4dp,
                        event,
                        all_alleles,
                    });
                }
                Ok((
                    SimpleTileOutput::Vcf {
                        chr: builder_region.chr,
                        records,
                    },
                    tile_sketch,
                ))
            }
        },
        |(output, maybe_sketch)| {
            if let (Some(ref mut graph), Some(sketch)) = (&mut global_sv_graph, maybe_sketch) {
                graph.merge_tile_sketch(sketch);
            }
            if !matches!(output, SimpleTileOutput::SeamSplit { .. }) {
                if let Some((prev_reg, prev_held, prev_ts)) = simple_seam.take() {
                    let flushed = dedup_simple_seam_owned_vec(config, prev_held);
                    emit_simple_seam_batch(
                        &prev_reg,
                        flushed,
                        prev_ts,
                        prev_reg.end,
                        prev_reg.start,
                        prev_reg.end,
                        writer,
                        &mut split_var_deduper,
                        &mut vcf_tile_deduper,
                        &mut cur_vcf_dedup_chr,
                        &mut vcf_acc,
                    )?;
                }
            }
            match output {
                SimpleTileOutput::SeamSplit {
                    region,
                    variants,
                    tile_start,
                    tile_end,
                    original_start,
                    original_end,
                } => {
                    if tile_start == original_start
                        || simple_seam.as_ref().is_some_and(|(pr, _, _)| pr != &region)
                    {
                        if let Some((prev_reg, prev_held, prev_ts)) = simple_seam.take() {
                            let flushed = dedup_simple_seam_owned_vec(config, prev_held);
                            emit_simple_seam_batch(
                                &prev_reg,
                                flushed,
                                prev_ts,
                                prev_reg.end,
                                prev_reg.start,
                                prev_reg.end,
                                writer,
                                &mut split_var_deduper,
                                &mut vcf_tile_deduper,
                                &mut cur_vcf_dedup_chr,
                                &mut vcf_acc,
                            )?;
                        }
                    }
                    let tagged_tile = variants.into_iter().map(|(origin_pos, v)| {
                        let owned = tile_owns_pos(
                            origin_pos,
                            tile_start,
                            tile_end,
                            original_start,
                            original_end,
                        );
                        (owned, origin_pos, v)
                    });
                    let combined = match simple_seam.take() {
                        Some((_, mut held, _)) => {
                            held.extend(tagged_tile);
                            held
                        }
                        None => tagged_tile.collect(),
                    };
                    if tile_end == original_end {
                        let ready_vars = dedup_simple_seam_owned_vec(config, combined);
                        emit_simple_seam_batch(
                            &region,
                            ready_vars,
                            tile_start,
                            tile_end,
                            original_start,
                            original_end,
                            writer,
                            &mut split_var_deduper,
                            &mut vcf_tile_deduper,
                            &mut cur_vcf_dedup_chr,
                            &mut vcf_acc,
                        )?;
                    } else {
                        let raw_hold_from =
                            (tile_end.0 as i32).saturating_sub(config.seam_halo_bp());
                        let hold_from = combined
                            .iter()
                            .filter(|item| {
                                let eff_pos = item.2.effective_sort_pos(item.1);
                                item.1 >= raw_hold_from || eff_pos >= raw_hold_from
                            })
                            .map(|item| item.2.effective_sort_pos(item.1))
                            .min()
                            .map_or(raw_hold_from, |min_s| raw_hold_from.min(min_s));
                        let mut ready = Vec::with_capacity(combined.len());
                        let mut next_held = Vec::new();
                        for item in combined {
                            if item.2.effective_sort_pos(item.1) >= hold_from {
                                next_held.push(item);
                            } else {
                                ready.push(item);
                            }
                        }
                        let ready_vars = dedup_simple_seam_owned_vec(config, ready);
                        emit_simple_seam_batch(
                            &region,
                            ready_vars,
                            tile_start,
                            tile_end,
                            original_start,
                            original_end,
                            writer,
                            &mut split_var_deduper,
                            &mut vcf_tile_deduper,
                            &mut cur_vcf_dedup_chr,
                            &mut vcf_acc,
                        )?;
                        simple_seam = Some((region, next_held, tile_start));
                    }
                }
                SimpleTileOutput::UnSplitVarBlock(block) => {
                    split_var_deduper
                        .flush_before_unsplit_tile(|line| write_output_line(&mut writer, &line))?;
                    if !block.is_empty() {
                        std::io::Write::write_all(&mut writer, block.as_bytes())
                            .map_err(VardictError::Io)?;
                    }
                }
                SimpleTileOutput::Lines {
                    rows,
                    is_split_tile,
                    tile_start,
                    tile_end,
                    original_start,
                    original_end,
                } => {
                    split_var_deduper.accept_tile(
                        rows,
                        is_split_tile,
                        tile_start,
                        tile_end,
                        original_start,
                        original_end,
                        |line| write_output_line(&mut writer, &line),
                    )?;
                }
                SimpleTileOutput::Vcf { chr, records } => {
                    if let Some(prev_chr) = cur_vcf_dedup_chr.take() {
                        vcf_tile_deduper.flush_before_unsplit_tile(|maybe_cand| {
                            if let Some(cand) = maybe_cand {
                                vcf_acc.insert(&prev_chr, cand)?;
                            }
                            Ok(())
                        })?;
                    }
                    for r in records {
                        vcf_acc.insert(&chr, r)?;
                    }
                }
                SimpleTileOutput::SplitVcf {
                    chr,
                    rows,
                    is_split_tile,
                    tile_start,
                    tile_end,
                    original_start,
                    original_end,
                } => {
                    if cur_vcf_dedup_chr.as_deref() != Some(chr.as_str()) {
                        if let Some(prev_chr) = cur_vcf_dedup_chr.take() {
                            vcf_tile_deduper.flush_before_unsplit_tile(|maybe_cand| {
                                if let Some(cand) = maybe_cand {
                                    vcf_acc.insert(&prev_chr, cand)?;
                                }
                                Ok(())
                            })?;
                        }
                        cur_vcf_dedup_chr = Some(chr.clone());
                    }
                    vcf_tile_deduper.accept_tile(
                        rows,
                        is_split_tile,
                        tile_start,
                        tile_end,
                        original_start,
                        original_end,
                        |maybe_cand| {
                            if let Some(cand) = maybe_cand {
                                vcf_acc.insert(&chr, cand)?;
                            }
                            Ok(())
                        },
                    )?;
                }
            }
            Ok(())
        },
        |(out, sk): &(SimpleTileOutput, Option<crate::sv_graph::TileSvSketch>)| {
            out.approx_heap_bytes().saturating_add(
                sk.as_ref()
                    .map_or(0, crate::sv_graph::TileSvSketch::approx_bytes),
            )
        },
    )?;
    if let Some((prev_reg, prev_held, prev_ts)) = simple_seam.take() {
        let flushed = dedup_simple_seam_owned_vec(config, prev_held);
        emit_simple_seam_batch(
            &prev_reg,
            flushed,
            prev_ts,
            prev_reg.end,
            prev_reg.start,
            prev_reg.end,
            writer,
            &mut split_var_deduper,
            &mut vcf_tile_deduper,
            &mut cur_vcf_dedup_chr,
            &mut vcf_acc,
        )?;
    }
    split_var_deduper.flush_all_pending(|line| write_output_line(&mut writer, &line))?;
    if let Some(last_chr) = cur_vcf_dedup_chr.take() {
        vcf_tile_deduper.flush_all_pending(|maybe_cand| {
            if let Some(cand) = maybe_cand {
                vcf_acc.insert(&last_chr, cand)?;
            }
            Ok(())
        })?;
    }

    if let (Some(plan), Some(graph)) = (graph_sv_plan.as_ref(), global_sv_graph.as_ref()) {
        if !plan.bed_intervals.is_empty() {
            let existing_local_sv_positions =
                vcf_acc.collect_final_local_svs(&plan.name_to_tid, config.vcf_pass_only)?;
            let mut pass2_ref = crate::reference::Reference::new();
            let pass2_out = crate::sv_pass2::run_pass2_single(
                graph,
                first_bam_spec,
                &plan.contigs,
                &plan.bed_intervals,
                &existing_local_sv_positions,
                &mut pass2_ref,
                config,
            )?;
            if let Some(ref mut contigs_hdr) = vcf_contigs {
                ensure_pass2_partner_contigs_in_header(contigs_hdr, plan, &pass2_out, config);
            }
            insert_pass2_single_into_vcf_acc(&pass2_out, &mut vcf_acc, config)?;
        }
    }

    if vcf_contigs.is_some() && config.column_header {
        writer.emit_column_header(config)?;
    }

    emit_single_vcf_accumulator_with_contigs(vcf_acc, vcf_contigs.as_deref(), config, &mut writer)?;
    writer.flush().map_err(VardictError::Io)?;

    Ok(())
}

type AmpliconRegionResult = (
    crate::javamap::JavaHashMap<i32, crate::variations::Vars>,
    rustc_hash::FxHashSet<String>,
    i32,
);

/// Process a single amplicon region through the full pipeline, returning the
/// aligned variants map, accumulated splice set, and observed `maxReadLength`
/// (`AmpliconMode.java:79, 98`, `MHH-Bioinformatics-Hematology/vardictcpp#1`).
/// The pileup runs over the amplicon region (start..end);
/// the ToVarsBuilder calls variants over the insert region.
fn process_amplicon_region(
    bam: &str,
    region: &crate::regions::Region,
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    seed_max_read_length: i32,
    seed_splice: rustc_hash::FxHashSet<String>,
) -> Result<AmpliconRegionResult, VardictError> {
    let bam_list = parse_colon_bams(bam, "No BAM files specified")?;
    process_amplicon_region_bams(
        &bam_list,
        region,
        config,
        chromosomes_lengths,
        seed_max_read_length,
        seed_splice,
    )
}

fn process_amplicon_region_bams(
    bam_list: &[String],
    region: &crate::regions::Region,
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    seed_max_read_length: i32,
    seed_splice: rustc_hash::FxHashSet<String>,
) -> Result<AmpliconRegionResult, VardictError> {
    // Ports AmpliconMode.java:61, 98 + SamView.java:20-21: query exact [region.start, region.end]
    // without a 500 bp halo so multi-BAM reader cutoffs and `-t` dedup match VarDictJava.
    let mut reference = crate::reference::Reference::new();
    let var_data = run_pipeline_on_records(
        bam_list,
        &region.chr,
        region.start.to_zero_based(),
        crate::types::Pos0(region.end.0),
        Some(region),
        &mut reference,
        region,
        PipelineTail::Full,
        config,
        chromosomes_lengths,
        seed_max_read_length,
        Some(seed_splice),
    )?;

    // Variant calling over the insert region (amplicon insert bounds)
    let builder_region = if let Some(ref amp) = region.amplicon {
        crate::regions::Region {
            chr: region.chr.clone(),
            start: amp.insert_start,
            end: amp.insert_end,
            gene: region.gene.clone(),
            amplicon: region.amplicon.clone(),
        }
    } else {
        region.clone()
    };

    let builder =
        crate::tovars::ToVarsBuilder::new(&reference, &builder_region, chromosomes_lengths, config);
    let mut aligned = builder.build_aligned_variants(&var_data);
    if config.compat.complex_non_conflicting_ref_depth {
        if crate::variations::canonical_left_align_enabled(config) {
            ensure_left_align_ref_chunks(
                &mut reference,
                &builder_region.chr,
                [&aligned],
                config,
                chromosomes_lengths,
            )?;
        }
        crate::complex_ref::refresh_complex_ref_depths(
            bam_list,
            &builder_region.chr,
            &builder_region,
            Some(region),
            &mut reference,
            &mut aligned,
            &[],
            var_data.max_read_length,
            None,
            config,
            chromosomes_lengths,
        )?;
    }
    Ok((aligned, var_data.splice, var_data.max_read_length))
}

/// Covering amplicons at one position: `(amplicon_number, region)` for every
/// segment entry whose insert interval contains `position`, in segment order.
///
/// Interval-overlap form of the per-base expansion in AmpliconMode.java:57-60
/// (`for p in insertStart..insertEnd`): identical `(position → list)` entries
/// without materializing one map entry per base (audit-amplicon-expand).
///
/// Single-query O(A) scan kept for isolated lookups and as the test oracle;
/// the hot paths (`amplicon_position_stream`, non-`-p` `run_amplicon`) sweep
/// via `AmpliconCoverSweep` instead.
#[cfg(test)]
pub(crate) fn amplicons_covering_position(
    segment: &[crate::regions::Region],
    position: i32,
) -> Vec<(usize, crate::regions::Region)> {
    segment
        .iter()
        .enumerate()
        .filter(|(_, region)| {
            region.amplicon.as_ref().is_some_and(|amp| {
                position >= amp.insert_start.0 as i32 && position <= amp.insert_end.0 as i32
            })
        })
        .map(|(amplicon_number, region)| (amplicon_number, region.clone()))
        .collect()
}

#[cfg(test)]
std::thread_local! {
    static TEST_BAM1_LIVE_AT_BAM2_START: std::cell::Cell<Option<usize>> =
        const { std::cell::Cell::new(None) };
    static TEST_CRAM_TH1_PROBE_SLOT: std::cell::RefCell<Option<std::sync::Arc<std::sync::atomic::AtomicBool>>> =
        const { std::cell::RefCell::new(None) };
}

fn load_amplicon_segment_postprocess_ref(
    segment: &[crate::regions::Region],
    vars_per_amplicon: &[crate::javamap::JavaHashMap<i32, crate::variations::Vars>],
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
) -> Result<Option<(crate::reference::Reference, i32)>, VardictError> {
    if !crate::variations::canonical_left_align_enabled(config) || config.reference.is_empty() {
        return Ok(None);
    }
    let has_unequal_allele = vars_per_amplicon.iter().any(|vm| {
        vm.iter().any(|(_, vars)| {
            vars.variants
                .iter()
                .any(|v| v.ref_allele.len() != v.var_allele.len() && !v.var_allele.contains('<'))
        })
    });
    if !has_unequal_allele {
        return Ok(None);
    }
    let Some(first) = segment.first() else {
        return Ok(None);
    };
    let min_start = segment
        .iter()
        .map(|r| r.start.0)
        .min()
        .unwrap_or(first.start.0)
        .max(1);
    let max_end = segment
        .iter()
        .map(|r| r.end.0)
        .max()
        .unwrap_or(min_start)
        .max(min_start);
    let span_reg = crate::regions::Region {
        chr: first.chr.clone(),
        start: crate::types::Pos1(min_start),
        end: crate::types::Pos1(max_end),
        gene: first.gene.clone(),
        amplicon: None,
    };
    let mut reference = crate::reference::Reference::new();
    crate::reference::get_reference(
        &span_reg,
        config.max_region_len.max(LEFT_ALIGN_CHUNK_EXT_BP),
        chromosomes_lengths,
        config,
        &mut reference,
    )?;
    ensure_left_align_ref_chunks(
        &mut reference,
        &first.chr,
        vars_per_amplicon,
        config,
        chromosomes_lengths,
    )?;
    let chr_len = chromosomes_lengths
        .get(&first.chr)
        .map_or(0, |&len| len.min(i32::MAX as usize) as i32);
    Ok(Some((reference, chr_len)))
}

/// Amplicon mode: process each amplicon region separately, then combine via
/// amplicon post-processing. Ports AmpliconMode.java.
fn run_amplicon<W: EngineWriter>(
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    segments: Vec<Vec<crate::regions::Region>>,
    writer: &mut W,
    telemetry: Option<&RunTelemetryCounters>,
) -> Result<(), VardictError> {
    let first_bam = config
        .bam
        .split('|')
        .next()
        .ok_or_else(|| VardictError::Parse("No BAM files specified".to_string()))?;

    let vcf_contigs = if !config.emit_intermediate {
        Some(
            crate::output::vcf::prevalidate_vcf_header_contigs(config, chromosomes_lengths)
                .map_err(VardictError::Io)?,
        )
    } else {
        // -h/--header column line (AmpliconMode.java:39, 135-146).
        if config.column_header {
            writer.emit_column_header(config)?;
        }
        None
    };

    let mut vcf_acc: SpillableVcfAccumulator<RawVcfCandidate> =
        SpillableVcfAccumulator::from_config(config);

    type AmpliconVarsList = Vec<crate::javamap::JavaHashMap<i32, crate::variations::Vars>>;

    enum AmpliconSegmentOutput {
        UnSplitVarBlock(String),
        Vcf {
            chr: String,
            records: Vec<RawVcfCandidate>,
        },
        Pileup {
            segment: Vec<crate::regions::Region>,
            vars_per_amplicon: AmpliconVarsList,
            splice: rustc_hash::FxHashSet<String>,
        },
    }

    impl AmpliconSegmentOutput {
        fn approx_heap_bytes(&self) -> usize {
            match self {
                Self::UnSplitVarBlock(block) => block.capacity(),
                Self::Vcf { chr, records } => chr
                    .capacity()
                    .saturating_add(
                        records
                            .capacity()
                            .saturating_sub(records.len())
                            .saturating_mul(std::mem::size_of::<RawVcfCandidate>()),
                    )
                    .saturating_add(
                        records
                            .iter()
                            .map(SpillableCandidate::approx_heap_bytes)
                            .fold(0usize, usize::saturating_add),
                    ),
                Self::Pileup {
                    segment,
                    vars_per_amplicon,
                    splice,
                } => {
                    let seg_bytes = segment
                        .capacity()
                        .saturating_mul(std::mem::size_of::<crate::regions::Region>())
                        .saturating_add(
                            segment
                                .iter()
                                .map(|r| r.chr.capacity().saturating_add(r.gene.capacity()))
                                .fold(0usize, usize::saturating_add),
                        );
                    let vars_bytes = vars_per_amplicon
                        .capacity()
                        .saturating_mul(std::mem::size_of::<
                            crate::javamap::JavaHashMap<i32, crate::variations::Vars>,
                        >())
                        .saturating_add(
                            vars_per_amplicon
                                .iter()
                                .map(crate::javamap::JavaHashMap::approx_heap_bytes)
                                .fold(0usize, usize::saturating_add),
                        );
                    let splice_bytes = splice
                        .capacity()
                        .saturating_mul(std::mem::size_of::<String>())
                        .saturating_add(
                            splice
                                .iter()
                                .map(String::capacity)
                                .fold(0usize, usize::saturating_add),
                        );
                    seg_bytes
                        .saturating_add(vars_bytes)
                        .saturating_add(splice_bytes)
                }
            }
        }
    }

    let segments: Vec<Vec<crate::regions::Region>> =
        segments.into_iter().filter(|s| !s.is_empty()).collect();
    let strict_chr_intervals: StrictChrIntervals = config
        .compat
        .strict_region_bounds
        .then(|| std::sync::Arc::new(build_strict_chr_target_intervals(&segments)));
    let strict_chr_intervals_worker = strict_chr_intervals.clone();
    if let Some(tel) = telemetry {
        let total_regions: usize = segments.iter().map(Vec::len).sum();
        tel.regions_count
            .store(total_regions, std::sync::atomic::Ordering::Relaxed);
        tel.tiles_count
            .store(segments.len(), std::sync::atomic::Ordering::Relaxed);
    }
    let first_bam_owned = first_bam.to_string();
    let config_clone = config.clone();
    let chromosomes_lengths_clone = chromosomes_lengths.clone();

    // H5: Process independent amplicon segments in parallel via `run_parallel_for_bam_weighted`,
    // streaming results into the consumer in exact BED segment order.
    crate::runner::run_parallel_for_bam_weighted(
        &config.bam,
        segments,
        config.threads,
        move |segment| -> Result<AmpliconSegmentOutput, VardictError> {
            // §9: let-else merges the empty guard with the last() unwrap.
            let Some(current_region) = segment.last() else {
                return Ok(AmpliconSegmentOutput::UnSplitVarBlock(String::new()));
            };
            let run_segment_regions = || {
                let mut vars_per_amplicon: AmpliconVarsList = Vec::with_capacity(segment.len());
                let mut splice = rustc_hash::FxHashSet::default();
                for region in segment.iter() {
                    let _region_guard = crate::runner::enter_worker_region(
                        &region.chr,
                        region.start.0,
                        region.end.0,
                    );
                    let (aligned, next_splice, _max_rl) = process_amplicon_region(
                        &first_bam_owned,
                        region,
                        &config_clone,
                        &chromosomes_lengths_clone,
                        0,
                        std::mem::take(&mut splice),
                    )?;
                    vars_per_amplicon.push(aligned);
                    splice = next_splice;
                }
                Ok::<_, VardictError>((vars_per_amplicon, splice))
            };

            let (vars_per_amplicon, splice) = if config_clone.threads <= 1 {
                crate::runner::run_with_worker_stack_for_bam(
                    &config_clone.bam,
                    run_segment_regions,
                )?
            } else {
                run_segment_regions()?
            };
            let _post_guard = crate::runner::enter_worker_region(
                &current_region.chr,
                current_region.start.0,
                current_region.end.0,
            );

            if config_clone.pileup {
                return Ok(AmpliconSegmentOutput::Pileup {
                    segment,
                    vars_per_amplicon,
                    splice,
                });
            }

            // Bounded-memory (audit-amplicon-expand): visit only positions with
            // variant data and resolve covering amplicons with one ascending
            // sweep (audit-amplicon-sweep). Positions absent from every vars
            // map `continue` without output (AmpliconPostProcessModule.java:129-131),
            // so skipping them is output-identical while bounding the map by
            // data, not interval size.
            let mut positions: std::collections::BTreeSet<i32> = std::collections::BTreeSet::new();
            for vars in &vars_per_amplicon {
                positions.extend(vars.keys().copied());
            }
            // BTreeSet iterates ascending: satisfies the sweep precondition,
            // and each covering list comes out in segment order via cached Arc
            // without materializing an intermediate BTreeMap<i32, Vec<_>>.
            let strict_chr_bounds = strict_chr_intervals_worker
                .as_ref()
                .and_then(|m| m.get(&current_region.chr));
            let seg_post_ref = load_amplicon_segment_postprocess_ref(
                &segment,
                &vars_per_amplicon,
                &config_clone,
                &chromosomes_lengths_clone,
            )?;
            let mut sweep = crate::postprocess::amplicon::AmpliconCoverSweep::new(&segment);
            let mut results = Vec::new();
            crate::postprocess::amplicon::amplicon_post_process_streaming_with_ref(
                &config_clone,
                current_region,
                &vars_per_amplicon,
                positions.into_iter().filter_map(|p| {
                    let cov = sweep.covering_arc_at(p);
                    (!cov.is_empty()).then_some((p, cov))
                }),
                &splice,
                seg_post_ref.as_ref().map(|(r, len)| (r, *len)),
                &mut |av| {
                    if let Some(b) = strict_chr_bounds {
                        if !variant_within_strict_bounds(
                            b,
                            &av.variant,
                            config_clone.compat.canonical_sv_vcf_anchoring,
                        ) {
                            return Ok(());
                        }
                    }
                    results.push(av);
                    Ok(())
                },
            )?;
            let exact_tie = config_clone.compat.exact_binary_half_even;
            let multi_sv = !config_clone.vcf_all_alleles
                && (config_clone.compat.canonical_sv_vcf_anchoring
                    || config_clone.compat.standard_dup_symbolic_alt);
            if !config_clone.emit_intermediate && !config_clone.vcf_all_alleles {
                results = crate::postprocess::amplicon::amplicon_select_vcf_rows_for_config(
                    results,
                    &config_clone,
                );
            }

            if config_clone.emit_intermediate {
                let mut block = String::with_capacity(results.len().saturating_mul(256));
                for av in results {
                    crate::output::table::amplicon_row_append_with_compat(
                        &mut block,
                        &av,
                        current_region,
                        &config_clone.sample,
                        config_clone.debug,
                        config_clone.fisher,
                        &config_clone.compat,
                    );
                    block.push('\n');
                }
                Ok(AmpliconSegmentOutput::UnSplitVarBlock(block))
            } else {
                let mut scratch = String::with_capacity(512);
                let mut records = Vec::with_capacity(results.len());
                for av in results {
                    if config_clone.vcf_all_alleles
                        && crate::output::vcf::perl_row_skipped(&av.variant.ref_allele)
                    {
                        continue;
                    }
                    let start_pos = av.variant.start_pos;
                    let af_4dp = if config_clone.vcf_all_alleles {
                        canonical_af_4dp(av.variant.frequency, exact_tie)
                    } else {
                        crate::types::round_half_even_compat(av.variant.frequency, 4, exact_tie)
                    };
                    let event = crate::output::vcf::build_single_vcf_event(
                        &mut scratch,
                        &av.variant,
                        current_region,
                        &config_clone,
                        Some((av.gdamp, av.tlamp, av.ncamp, av.ampflag)),
                    );
                    let sv_disc = av.variant.symbolic_sv_discriminant();
                    let all_alleles = if config_clone.vcf_all_alleles {
                        Some(AllAllelesMeta::from_owned_boxed(
                            sv_disc,
                            av.variant.ref_allele,
                            av.variant.var_allele,
                            0,
                        ))
                    } else {
                        single_allele_sv_meta_opt(sv_disc, &av.variant.var_allele, multi_sv)
                    };
                    records.push(RawVcfCandidate {
                        start_pos,
                        af_4dp,
                        event,
                        all_alleles,
                    });
                }
                Ok(AmpliconSegmentOutput::Vcf {
                    chr: current_region.chr.clone(),
                    records,
                })
            }
        },
        |output| {
            match output {
                AmpliconSegmentOutput::UnSplitVarBlock(block) => {
                    if !block.is_empty() {
                        std::io::Write::write_all(writer, block.as_bytes())
                            .map_err(VardictError::Io)?;
                    }
                }
                AmpliconSegmentOutput::Vcf { chr, records } => {
                    for r in records {
                        vcf_acc.insert(&chr, r)?;
                    }
                }
                AmpliconSegmentOutput::Pileup {
                    segment,
                    vars_per_amplicon,
                    splice,
                } => {
                    let Some(current_region) = segment.last() else {
                        return Ok(());
                    };
                    let strict_chr_bounds = strict_chr_intervals
                        .as_ref()
                        .and_then(|m| m.get(&current_region.chr));
                    // Position → covering-amplicon pairs (AmpliconMode.java:57-60).
                    //
                    // -p emits a (null/ref) row at EVERY insert position, even with zero
                    // coverage in all amplicons, so visiting every insert position is
                    // load-bearing here — but the per-base map is streamed, never
                    // materialized (audit-amplicon-expand): the lazy union iterator yields
                    // exactly the positions (and segment-ordered covering lists) the old
                    // per-base BTreeMap held, in the same ascending order.
                    let seg_post_ref = load_amplicon_segment_postprocess_ref(
                        &segment,
                        &vars_per_amplicon,
                        config,
                        chromosomes_lengths,
                    )?;
                    let exact_tie = config.compat.exact_binary_half_even;
                    let multi_sv = !config.vcf_all_alleles
                        && (config.compat.canonical_sv_vcf_anchoring
                            || config.compat.standard_dup_symbolic_alt);
                    if config.emit_intermediate {
                        let mut row_buf = String::new();
                        crate::postprocess::amplicon::amplicon_post_process_streaming_with_ref(
                            config,
                            current_region,
                            &vars_per_amplicon,
                            crate::postprocess::amplicon::amplicon_position_ref_stream(&segment),
                            &splice,
                            seg_post_ref.as_ref().map(|(r, len)| (r, *len)),
                            &mut |av| {
                                if let Some(b) = strict_chr_bounds {
                                    if !variant_within_strict_bounds(
                                        b,
                                        &av.variant,
                                        config.compat.canonical_sv_vcf_anchoring,
                                    ) {
                                        return Ok(());
                                    }
                                }
                                crate::output::table::amplicon_row_into_with_compat(
                                    &mut row_buf,
                                    &av,
                                    current_region,
                                    &config.sample,
                                    config.debug,
                                    config.fisher,
                                    &config.compat,
                                );
                                write_output_line(writer, &row_buf)
                            },
                        )?;
                    } else {
                        let mut scratch = String::with_capacity(512);
                        crate::postprocess::amplicon::amplicon_post_process_streaming_with_ref(
                            config,
                            current_region,
                            &vars_per_amplicon,
                            crate::postprocess::amplicon::amplicon_position_ref_stream(&segment),
                            &splice,
                            seg_post_ref.as_ref().map(|(r, len)| (r, *len)),
                            &mut |av| {
                                if let Some(b) = strict_chr_bounds {
                                    if !variant_within_strict_bounds(
                                        b,
                                        &av.variant,
                                        config.compat.canonical_sv_vcf_anchoring,
                                    ) {
                                        return Ok(());
                                    }
                                }
                                if config.vcf_all_alleles
                                    && crate::output::vcf::perl_row_skipped(&av.variant.ref_allele)
                                {
                                    return Ok(());
                                }
                                let start_pos = av.variant.start_pos;
                                let af_4dp = if config.vcf_all_alleles {
                                    canonical_af_4dp(av.variant.frequency, exact_tie)
                                } else {
                                    crate::types::round_half_even_compat(
                                        av.variant.frequency,
                                        4,
                                        exact_tie,
                                    )
                                };
                                let event = crate::output::vcf::build_single_vcf_event(
                                    &mut scratch,
                                    &av.variant,
                                    current_region,
                                    config,
                                    Some((av.gdamp, av.tlamp, av.ncamp, av.ampflag)),
                                );
                                let sv_disc = av.variant.symbolic_sv_discriminant();
                                let all_alleles = if config.vcf_all_alleles {
                                    Some(AllAllelesMeta::from_owned_boxed(
                                        sv_disc,
                                        av.variant.ref_allele,
                                        av.variant.var_allele,
                                        0,
                                    ))
                                } else {
                                    single_allele_sv_meta_opt(
                                        sv_disc,
                                        &av.variant.var_allele,
                                        multi_sv,
                                    )
                                };
                                vcf_acc.insert(
                                    &current_region.chr,
                                    RawVcfCandidate {
                                        start_pos,
                                        af_4dp,
                                        event,
                                        all_alleles,
                                    },
                                )
                            },
                        )?;
                    }
                }
            }
            Ok(())
        },
        AmpliconSegmentOutput::approx_heap_bytes,
    )?;

    if vcf_contigs.is_some() && config.column_header {
        writer.emit_column_header(config)?;
    }

    emit_single_vcf_accumulator_with_contigs(vcf_acc, vcf_contigs.as_deref(), config, writer)?;

    writer.flush().map_err(VardictError::Io)?;

    Ok(())
}

/// Somatic (paired) mode: process tumor BAM, then normal BAM, then compare.
/// Ports SomaticMode.java's processBothBamsInPipeline.
fn run_somatic<W: EngineWriter>(
    config: &config::Config,
    preloaded_bed_lines: Option<Vec<String>>,
    writer: &mut W,
    telemetry: Option<&RunTelemetryCounters>,
) -> Result<(), VardictError> {
    let mut parts = config.bam.split('|');
    let (Some(bam1_spec), Some(bam2_spec), None) = (parts.next(), parts.next(), parts.next())
    else {
        return Err(VardictError::Parse(
            "Somatic mode requires exactly two BAM files separated by '|'".to_string(),
        ));
    };
    let bam1_bams = parse_colon_bams(bam1_spec, "No tumor BAM file specified")?;
    let bam2_bams = parse_colon_bams(bam2_spec, "No normal BAM file specified")?;
    let first_bam1 = bam1_bams
        .first()
        .ok_or_else(|| VardictError::Parse("No tumor BAM file specified".to_string()))?;

    // Read reference lengths from cached BAM/CRAM header
    let chromosomes_lengths = crate::bam::read_reference_lengths(Path::new(first_bam1), config)?;

    let regions = parse_target_regions(config, preloaded_bed_lines, &chromosomes_lengths)?;
    let strict_chr_bounds: StrictChrIntervals = if config.compat.strict_region_bounds {
        Some(std::sync::Arc::new(build_strict_chr_target_intervals(
            &regions,
        )))
    } else {
        None
    };

    let mut vcf_contigs = if !config.emit_intermediate {
        Some(
            crate::output::vcf::prevalidate_vcf_header_contigs(config, &chromosomes_lengths)
                .map_err(VardictError::Io)?,
        )
    } else {
        // -h/--header column line (SomaticMode.java:35, 134-150).
        if config.column_header {
            writer.emit_column_header(config)?;
        }
        None
    };

    let graph_sv_plan = if config.sv_mode.is_graph_enabled() && !config.no_sv {
        Some(GraphSvRunPlan::build(
            vcf_contigs.as_deref(),
            &[bam1_bams.as_slice(), bam2_bams.as_slice()],
            &regions,
            config,
        )?)
    } else {
        None
    };
    let graph_name_to_tid_worker = graph_sv_plan
        .as_ref()
        .map(|p| std::sync::Arc::clone(&p.name_to_tid));

    let (raw_tile_batches, multi_tile_seeds) = prepare_tiles_and_prescan(
        config,
        &bam1_bams,
        Some(&bam2_bams),
        &chromosomes_lengths,
        regions,
        telemetry,
    )?;
    let tile_batches = attach_tile_sketch_plans(raw_tile_batches, graph_sv_plan.as_ref());

    let config_clone = config.clone();
    let chromosomes_lengths_clone = chromosomes_lengths.clone();
    let bam1_bams_for_combine = bam1_bams.clone();
    let bam2_bams_for_combine = bam2_bams.clone();
    let strict_chr_bounds_clone = strict_chr_bounds;

    enum SomaticTileOutput {
        UnSplitVarBlock(String),
        Lines {
            rows: Vec<SplitVarRow>,
            is_split_tile: bool,
            tile_start: crate::types::Pos1,
            tile_end: crate::types::Pos1,
            original_start: crate::types::Pos1,
            original_end: crate::types::Pos1,
        },
        Vcf {
            chr: String,
            candidates: Vec<SomaticVcfCandidate>,
        },
        SplitVcf {
            chr: String,
            rows: Vec<SplitVarRow<Option<SomaticVcfCandidate>>>,
            is_split_tile: bool,
            tile_start: crate::types::Pos1,
            tile_end: crate::types::Pos1,
            original_start: crate::types::Pos1,
            original_end: crate::types::Pos1,
        },
        SeamSplit {
            region: crate::regions::Region,
            somatic_variants: Vec<(i32, crate::postprocess::somatic::SomaticVariant)>,
            splice: rustc_hash::FxHashSet<String>,
            normal_sa_vetoes: Vec<crate::sv::NormalSaVeto>,
            tile_start: crate::types::Pos1,
            tile_end: crate::types::Pos1,
            original_start: crate::types::Pos1,
            original_end: crate::types::Pos1,
        },
    }

    impl SomaticTileOutput {
        fn approx_heap_bytes(&self) -> usize {
            match self {
                Self::UnSplitVarBlock(block) => block.capacity(),
                Self::Lines { rows, .. } => rows
                    .capacity()
                    .saturating_mul(std::mem::size_of::<SplitVarRow>())
                    .saturating_add(
                        rows.iter()
                            .map(SplitVarRow::approx_heap_bytes)
                            .fold(0usize, usize::saturating_add),
                    ),
                Self::Vcf { chr, candidates } => chr
                    .capacity()
                    .saturating_add(
                        candidates
                            .capacity()
                            .saturating_sub(candidates.len())
                            .saturating_mul(std::mem::size_of::<SomaticVcfCandidate>()),
                    )
                    .saturating_add(
                        candidates
                            .iter()
                            .map(SpillableCandidate::approx_heap_bytes)
                            .fold(0usize, usize::saturating_add),
                    ),
                Self::SplitVcf { chr, rows, .. } => chr
                    .capacity()
                    .saturating_add(rows.capacity().saturating_mul(std::mem::size_of::<
                        SplitVarRow<Option<SomaticVcfCandidate>>,
                    >()))
                    .saturating_add(
                        rows.iter()
                            .map(|r| {
                                r.approx_heap_bytes_with(|opt| {
                                    opt.as_ref()
                                        .map_or(0, SpillableCandidate::approx_heap_bytes)
                                })
                            })
                            .fold(0usize, usize::saturating_add),
                    ),
                Self::SeamSplit {
                    region,
                    somatic_variants,
                    splice,
                    normal_sa_vetoes,
                    ..
                } => region
                    .chr
                    .capacity()
                    .saturating_add(region.gene.capacity())
                    .saturating_add(somatic_variants.capacity().saturating_mul(
                        std::mem::size_of::<(i32, crate::postprocess::somatic::SomaticVariant)>(),
                    ))
                    .saturating_add(
                        somatic_variants
                            .iter()
                            .map(|(_, sv)| sv.approx_heap_bytes())
                            .fold(0usize, usize::saturating_add),
                    )
                    .saturating_add(
                        splice
                            .capacity()
                            .saturating_mul(std::mem::size_of::<String>()),
                    )
                    .saturating_add(
                        splice
                            .iter()
                            .map(String::capacity)
                            .fold(0usize, usize::saturating_add),
                    )
                    .saturating_add(
                        normal_sa_vetoes
                            .capacity()
                            .saturating_mul(std::mem::size_of::<crate::sv::NormalSaVeto>()),
                    ),
            }
        }
    }

    let pileup_left_align_ok = !config.pileup || config.compat.pileup_left_align_sort_and_seam;
    let seam_reconcile_somatic = pileup_left_align_ok
        && (crate::variations::canonical_left_align_enabled(config)
            || config.compat.somatic_reconcile_split_alleles);
    let mut vcf_acc: SpillableVcfAccumulator<SomaticVcfCandidate> =
        SpillableVcfAccumulator::from_config(config);
    let mut split_var_deduper: SplitVarDeduper<String> = SplitVarDeduper::default();
    let mut vcf_tile_deduper: SplitVarDeduper<Option<SomaticVcfCandidate>> =
        SplitVarDeduper::default();
    let mut cur_vcf_dedup_chr: Option<String> = None;
    type SomaticSeamState = (
        crate::regions::Region,
        Vec<(bool, i32, crate::postprocess::somatic::SomaticVariant)>,
        rustc_hash::FxHashSet<String>,
        Vec<crate::sv::NormalSaVeto>,
        crate::types::Pos1,
    );
    let mut somatic_seam: Option<SomaticSeamState> = None;

    let emit_somatic_seam_batch = |region: &crate::regions::Region,
                                   somatic_variants: Vec<(
        i32,
        crate::postprocess::somatic::SomaticVariant,
    )>,
                                   tile_start: crate::types::Pos1,
                                   tile_end: crate::types::Pos1,
                                   original_start: crate::types::Pos1,
                                   original_end: crate::types::Pos1,
                                   writer: &mut W,
                                   split_var_deduper: &mut SplitVarDeduper<String>,
                                   vcf_tile_deduper: &mut SplitVarDeduper<
        Option<SomaticVcfCandidate>,
    >,
                                   cur_vcf_dedup_chr: &mut Option<String>,
                                   vcf_acc: &mut SpillableVcfAccumulator<SomaticVcfCandidate>|
     -> Result<(), VardictError> {
        let exact_tie = config.compat.exact_binary_half_even;
        let multi_sv = !config.vcf_all_alleles
            && (config.compat.canonical_sv_vcf_anchoring
                || config.compat.standard_dup_symbolic_alt);
        if config.emit_intermediate {
            let mut rows = Vec::with_capacity(somatic_variants.len());
            for (origin_pos, sv) in somatic_variants {
                let mut line = String::new();
                crate::output::table::somatic_row_into_with_compat(
                    &mut line,
                    &sv.variant1,
                    sv.variant2.as_ref(),
                    region,
                    &config.sample,
                    &sv.status,
                    &sv.sv1,
                    &sv.sv2,
                    sv.end_is_variant2,
                    config.fisher,
                    &config.compat,
                );
                if config.debug {
                    line.push('\t');
                    line.push_str(&sv.variant1.debug);
                }
                let id = SplitVarIdentity {
                    origin_pos,
                    start_pos: sv.variant1.start_pos,
                    end_pos: sv.variant1.symbolic_sv_discriminant(),
                    ref_allele: sv.variant1.ref_allele.clone(),
                    var_allele: sv.variant1.var_allele.clone(),
                    null_record: sv.variant1.null_record,
                    companion_kind: 0,
                };
                let is_sv = !sv.sv1.is_empty()
                    || !sv.sv2.is_empty()
                    || sv.variant1.var_allele.contains('<');
                rows.push(SplitVarRow {
                    id,
                    is_sv,
                    payload: line,
                });
            }
            split_var_deduper.accept_tile(
                rows,
                true,
                tile_start,
                tile_end,
                original_start,
                original_end,
                |line| write_output_line(writer, &line),
            )
        } else {
            let mut rows = Vec::with_capacity(somatic_variants.len());
            for (origin_pos, sv) in somatic_variants {
                let sv_disc = sv.variant1.symbolic_sv_discriminant();
                let id = SplitVarIdentity {
                    origin_pos,
                    start_pos: sv.variant1.start_pos,
                    end_pos: sv_disc,
                    ref_allele: sv.variant1.ref_allele.clone(),
                    var_allele: sv.variant1.var_allele.clone(),
                    null_record: sv.variant1.null_record,
                    companion_kind: 0,
                };
                let is_sv = !sv.sv1.is_empty()
                    || !sv.sv2.is_empty()
                    || sv.variant1.var_allele.contains('<');
                let skipped = crate::output::vcf::perl_row_skipped(&sv.variant1.ref_allele);
                let payload = if config.vcf_all_alleles && skipped {
                    None
                } else {
                    let start_pos = sv.variant1.start_pos;
                    let af_4dp = if config.vcf_all_alleles {
                        canonical_af_4dp(sv.variant1.frequency, exact_tie)
                    } else {
                        crate::types::round_half_even_compat(sv.variant1.frequency, 4, exact_tie)
                    };
                    let record = if skipped {
                        None
                    } else {
                        Some(crate::output::vcf::format_paired_vcf_record(
                            &sv,
                            &region.chr,
                            config,
                        ))
                    };
                    let all_alleles = if config.vcf_all_alleles {
                        Some(AllAllelesMeta::from_owned_boxed(
                            sv_disc,
                            sv.variant1.ref_allele,
                            sv.variant1.var_allele,
                            0,
                        ))
                    } else {
                        single_allele_sv_meta_opt(sv_disc, &sv.variant1.var_allele, multi_sv)
                    };
                    Some(SomaticVcfCandidate {
                        start_pos,
                        af_4dp,
                        record,
                        all_alleles,
                    })
                };
                rows.push(SplitVarRow { id, is_sv, payload });
            }
            if cur_vcf_dedup_chr.as_deref() != Some(region.chr.as_str()) {
                if let Some(prev_chr) = cur_vcf_dedup_chr.take() {
                    vcf_tile_deduper.flush_before_unsplit_tile(|maybe_cand| {
                        if let Some(cand) = maybe_cand {
                            vcf_acc.insert(&prev_chr, cand)?;
                        }
                        Ok(())
                    })?;
                }
                *cur_vcf_dedup_chr = Some(region.chr.clone());
            }
            vcf_tile_deduper.accept_tile(
                rows,
                true,
                tile_start,
                tile_end,
                original_start,
                original_end,
                |maybe_cand| {
                    if let Some(cand) = maybe_cand {
                        vcf_acc.insert(&region.chr, cand)?;
                    }
                    Ok(())
                },
            )
        }
    };

    let mut global_sv_graph = graph_sv_plan
        .is_some()
        .then(crate::sv_graph::GlobalSvGraph::new);

    // Process tiles: run both BAMs through pipeline, then somatic postprocess
    crate::runner::run_parallel_batched_for_bam_weighted(
        &config.bam,
        tile_batches,
        config.threads,
        move |(tile, sketch_plan)| -> Result<
            (SomaticTileOutput, Option<crate::sv_graph::TileSvSketch>),
            VardictError,
        > {
            let _region_guard =
                crate::runner::enter_worker_region(&tile.chr, tile.start.0, tile.end.0);
            let _cram_contig_pin =
                crate::bam::pin_cram_contig_for_spec(&config_clone.bam, &tile.chr, &config_clone);
            // Process BAM1 (tumor)
            let bed_region = crate::regions::Region {
                chr: tile.chr.clone(),
                start: tile.halo_start,
                end: tile.halo_end,
                gene: tile.gene.clone(),
                amplicon: tile.amplicon.clone(),
            };
            let region_for_pileup = crate::regions::Region {
                chr: tile.chr.clone(),
                start: tile.start,
                end: tile.end,
                gene: tile.gene.clone(),
                amplicon: tile.amplicon.clone(),
            };

            let is_split_tile = tile.start != tile.original_start || tile.end != tile.original_end;
            let (
                steps1,
                post1,
                active1,
                counts1,
                steps2,
                post2,
                active2,
                counts2,
                parent_orig_start,
            ) = if is_split_tile && !multi_tile_seeds.is_empty() {
                if let Some(seed) = multi_tile_seeds.get(&multi_tile_key(&tile)) {
                    (
                        seed.bam1_steps.as_slice(),
                        Some(seed.bam1_final),
                        Some(seed.bam1_active_bams),
                        Some(seed.bam1_read_counts),
                        seed.bam2_steps.as_slice(),
                        Some(seed.bam2_final),
                        Some(seed.bam2_active_bams),
                        Some(seed.bam2_read_counts),
                        Some(tile.original_start),
                    )
                } else {
                    (
                        &[] as &[MaxRlStep],
                        None,
                        None,
                        None,
                        &[] as &[MaxRlStep],
                        None,
                        None,
                        None,
                        Some(tile.original_start),
                    )
                }
            } else {
                (
                    &[] as &[MaxRlStep],
                    None,
                    None,
                    None,
                    &[] as &[MaxRlStep],
                    None,
                    None,
                    None,
                    is_split_tile.then_some(tile.original_start),
                )
            };
            let parent_orig_end = is_split_tile.then_some(tile.original_end);

            let mut local_sv_ctx = if config_clone.sv_mode.is_new_engine() && !config_clone.no_sv {
                let (sv_start, sv_end) = align_local_sv_tile_bounds(
                    bed_region.start,
                    bed_region.end,
                    parent_orig_start,
                    parent_orig_end,
                );
                Some(crate::sv_local::new_local_sv_context(
                    &tile.chr,
                    sv_start,
                    sv_end,
                    &config_clone,
                )?)
            } else {
                None
            };

            let mut tile_sketch = sketch_plan.as_ref().map(|p| {
                crate::sv_graph::TileSvSketch::new(p.tile_tid, p.min_pos, p.max_pos)
                    .with_prev_covered_end(p.prev_covered_end)
            });

            let mut reference = crate::reference::Reference::new();
            let mut var_data1 = run_pipeline_on_records_ext_with_sa(
                &bam1_bams,
                &tile.chr,
                region_for_pileup.start.to_zero_based(),
                crate::types::Pos0(region_for_pileup.end.0),
                Some(&bed_region),
                &mut reference,
                &region_for_pileup,
                PipelineTail::Full,
                &config_clone,
                &chromosomes_lengths_clone,
                0,
                None,
                steps1,
                post1,
                parent_orig_start,
                parent_orig_end,
                active1,
                counts1,
                None,
                match local_sv_ctx.as_mut() {
                    Some(sv_ctx) => LocalSvPipelineMode::SomaticDeferred {
                        ctx: sv_ctx,
                        color: crate::sv_collect::SampleColor::Tumor,
                        sketch: match (
                            tile_sketch.as_mut(),
                            sketch_plan.as_ref(),
                            graph_name_to_tid_worker.as_deref(),
                        ) {
                            (Some(sk), Some(p), Some(name_map)) => Some(TileSvSketchCollector {
                                sketch: sk,
                                spans: &p.spans,
                                name_to_tid: name_map,
                            }),
                            _ => None,
                        },
                    },
                    None => LocalSvPipelineMode::AutoSingle,
                },
            )?;

            let max_read_length_bam1 = var_data1.max_read_length;

            // Inter-pass trim (ports SomaticMode.java:111-113, AbstractMode.java:44-56):
            // in VarDictJava, ToVarsBuilder for BAM1 runs inside pipeline(initialScope1)
            // and .join()s before BAM2 starts, observing only the initial region reference
            // load plus BAM1's own SV mate loads (never preloading unqueried deletion spans,
            // which would alter rightSeq/RSEQ when a realignlgdel deletion end exceeds
            // region.end + reference_extension). Build aligned1 now and drop pass-1's
            // pileup maps before pass 2 runs so the full VariationData is freed early.
            let builder_region = crate::regions::Region {
                chr: tile.chr,
                start: tile.original_start,
                end: tile.original_end,
                gene: tile.gene,
                amplicon: tile.amplicon,
            };
            let use_compact_somatic_ref_mode =
                !config_clone.pileup && !config_clone.debug && config_clone.amplicon.is_none();
            let mut ref_sites1: rustc_hash::FxHashMap<i32, crate::tovars::CompactRefSite> =
                rustc_hash::FxHashMap::default();
            let mut aligned1 = {
                let builder1 = crate::tovars::ToVarsBuilder::new(
                    &reference,
                    &builder_region,
                    &chromosomes_lengths_clone,
                    &config_clone,
                );
                if use_compact_somatic_ref_mode {
                    builder1.build_aligned_variants_with_ref_mode(
                        &var_data1,
                        crate::tovars::RefSiteMode::CompactOut(&mut ref_sites1),
                    )
                } else {
                    builder1.build_aligned_variants(&var_data1)
                }
            };
            let splice1 = std::mem::take(&mut var_data1.splice);
            drop(var_data1);
            // Process BAM2 (normal), seeded with BAM1's maxReadLength and shared
            // `splice` set (`SomaticMode.java:104-122`); the reference loaded above
            // is reused (no second get_reference).
            let seed_bam2 = post1.map_or(max_read_length_bam1, |f1| f1.max(max_read_length_bam1));
            let post_bam2 = post2.map(|f2| f2.max(max_read_length_bam1));
            let mut bam2_sa_candidates: Vec<crate::sv::SaSvCandidate> = Vec::new();
            let mut var_data2 = run_pipeline_on_records_ext_with_sa(
                &bam2_bams,
                &builder_region.chr,
                region_for_pileup.start.to_zero_based(),
                crate::types::Pos0(region_for_pileup.end.0),
                None,
                &mut reference,
                &region_for_pileup,
                PipelineTail::Full,
                &config_clone,
                &chromosomes_lengths_clone,
                seed_bam2,
                Some(splice1),
                steps2,
                post_bam2,
                parent_orig_start,
                parent_orig_end,
                active2,
                counts2,
                config_clone
                    .is_long_read_preset()
                    .then_some(&mut bam2_sa_candidates),
                match local_sv_ctx.as_mut() {
                    Some(sv_ctx) => LocalSvPipelineMode::SomaticDeferred {
                        ctx: sv_ctx,
                        color: crate::sv_collect::SampleColor::Normal,
                        sketch: match (
                            tile_sketch.as_mut(),
                            sketch_plan.as_ref(),
                            graph_name_to_tid_worker.as_deref(),
                        ) {
                            (Some(sk), Some(p), Some(name_map)) => Some(TileSvSketchCollector {
                                sketch: sk,
                                spans: &p.spans,
                                name_to_tid: name_map,
                            }),
                            _ => None,
                        },
                    },
                    None => LocalSvPipelineMode::AutoSingle,
                },
            )?;

            // Use max of both BAMs' maxReadLength (SomaticPostProcessModule.java:64)
            let combined_max_rl = max_read_length_bam1.max(var_data2.max_read_length);
            let splice = std::mem::take(&mut var_data2.splice);
            let normal_sa_vetoes = if config_clone.is_long_read_preset() {
                crate::sv::build_normal_sa_vetoes(&bam2_sa_candidates, &var_data2, &config_clone)
            } else {
                Vec::new()
            };
            drop(bam2_sa_candidates);

            if let Some(sv_ctx) = local_sv_ctx.take() {
                if let Some(sk) = tile_sketch.as_mut() {
                    sk.prune_sunk_bins(|pos| sv_ctx.sink_tracker.check_pos(pos).is_some());
                }
                crate::sv_local::run_local_sv_somatic(
                    &sv_ctx,
                    &ref_sites1,
                    &mut aligned1,
                    &mut var_data2,
                    &mut reference,
                    &builder_region,
                    &chromosomes_lengths_clone,
                    &config_clone,
                )?;
            }

            // Build aligned variants for BAM2 (aligned1 already built above).
            let builder2 = crate::tovars::ToVarsBuilder::new(
                &reference,
                &builder_region,
                &chromosomes_lengths_clone,
                &config_clone,
            );
            let mut aligned2 = if use_compact_somatic_ref_mode {
                let aligned2 = builder2.build_aligned_variants_pruned(
                    &var_data2,
                    crate::tovars::RefSiteMode::KeepWhere(&|p| {
                        aligned1.get(&p).is_some_and(|v1| !v1.variants.is_empty())
                    }),
                    &|p| aligned1.get(&p).is_none_or(|v1| v1.variants.is_empty()),
                );
                for (&pos, v2) in aligned2.iter() {
                    if !v2.variants.is_empty() && !aligned1.contains_key(&pos) {
                        if let Some(site) = ref_sites1.get(&pos) {
                            aligned1.insert(pos, builder2.hydrate_compact_ref_site(pos, site));
                        }
                    }
                }
                drop(ref_sites1);
                aligned2
            } else {
                drop(ref_sites1);
                builder2.build_aligned_variants(&var_data2)
            };
            // Inter-pass trim (cont.): var_data2 is fully consumed here;
            // drop its maps before postprocess.
            drop(var_data2);

            // On split tiles, when one sample plants an SV or backward-overhang indel at a
            // coordinate outside `region_for_pileup` where the counterpart sample had only
            // wild-type (or local non-SV) reads, hydrate the counterpart `Vars` at that locus
            // so `somatic_post_process` sees real counterpart coverage instead of `None` (`DP=0`).
            if is_split_tile {
                let t_start = i32::try_from(region_for_pileup.start.0).unwrap_or(i32::MAX);
                let t_end = i32::try_from(region_for_pileup.end.0).unwrap_or(i32::MAX);
                let chr_len_i32 = chromosomes_lengths_clone
                    .get(&builder_region.chr)
                    .copied()
                    .and_then(|n| i32::try_from(n).ok())
                    .filter(|&n| n > 0)
                    .unwrap_or(i32::MAX);
                let reconcile_split = config_clone.compat.somatic_reconcile_split_alleles;
                let do_left_align = crate::variations::canonical_left_align_enabled(&config_clone);
                let refresh_vt = config_clone.compat.recompute_vartype_after_adj_complex;
                let indel_only_shift3 = config_clone.compat.indel_only_shift3;
                let filter_counterpart_vars = |mut vars_p: crate::variations::Vars,
                                               trig_vars: &crate::variations::Vars,
                                               ref_ref: &crate::reference::Reference|
                 -> crate::variations::Vars {
                    if vars_p.variants.is_empty() {
                        return vars_p;
                    }
                    let first_orig = vars_p.variants.first().cloned();
                    let ref_ctx = Some((ref_ref, builder_region.chr.as_str(), chr_len_i32));
                    let trig_norms: Vec<Option<crate::variations::Variant>> = if reconcile_split {
                        trig_vars
                            .variants
                            .iter()
                            .map(|tv| {
                                (!tv.var_allele.contains('<')).then(|| {
                                    let mut tn = tv.clone();
                                    tn.var_type = tn.var_type();
                                    tn.normalize_postprocess(
                                        ref_ctx,
                                        do_left_align,
                                        refresh_vt,
                                        indel_only_shift3,
                                    );
                                    tn
                                })
                            })
                            .collect()
                    } else {
                        Vec::new()
                    };
                    vars_p.variants.retain(|cand| {
                        let mut cand_norm: Option<crate::variations::Variant> = None;
                        trig_vars.variants.iter().enumerate().any(|(idx, tv)| {
                            if cand.description == tv.description
                                || (!cand.var_allele.contains('<')
                                    && !tv.var_allele.contains('<')
                                    && cand.start_pos == tv.start_pos
                                    && cand.end_pos == tv.end_pos
                                    && cand.ref_allele == tv.ref_allele
                                    && cand.var_allele == tv.var_allele)
                            {
                                return true;
                            }
                            if !reconcile_split
                                || cand.var_allele.contains('<')
                                || tv.var_allele.contains('<')
                            {
                                return false;
                            }
                            let Some(Some(tn)) = trig_norms.get(idx) else {
                                return false;
                            };
                            let cn = cand_norm.get_or_insert_with(|| {
                                let mut c = cand.clone();
                                c.var_type = c.var_type();
                                c.normalize_postprocess(
                                    ref_ctx,
                                    do_left_align,
                                    refresh_vt,
                                    indel_only_shift3,
                                );
                                c
                            });
                            cn.start_pos == tn.start_pos
                                && cn.ref_allele == tn.ref_allele
                                && cn.var_allele == tn.var_allele
                        })
                    });
                    if !vars_p.var_desc_to_variant.is_empty() {
                        let kept = &vars_p.variants;
                        vars_p
                            .var_desc_to_variant
                            .retain(|desc, _| kept.iter().any(|v| &v.description == desc));
                    }
                    if vars_p.variants.is_empty() {
                        vars_p.sv.clear();
                        if let Some(first) = first_orig {
                            let mut ph = crate::variations::Variant::new();
                            ph.ref_allele = first.ref_allele.clone();
                            ph.var_allele = first.ref_allele;
                            ph.total_pos_cov = first.total_pos_cov;
                            ph.ref_fwd_cov = first.ref_fwd_cov;
                            ph.ref_rev_cov = first.ref_rev_cov;
                            ph.genotype = first.genotype;
                            ph.hicnt = -1;
                            vars_p.variants.push(ph);
                        }
                    }
                    vars_p
                };
                let missing_in_2: Vec<i32> = aligned1
                    .iter()
                    .filter_map(|(&p, v1)| {
                        ((p < t_start || p > t_end)
                            && !v1.variants.is_empty()
                            && !aligned2.contains_key(&p))
                        .then_some(p)
                    })
                    .collect();
                let missing_in_1: Vec<i32> = aligned2
                    .iter()
                    .filter_map(|(&p, v2)| {
                        ((p < t_start || p > t_end)
                            && !v2.variants.is_empty()
                            && !aligned1.contains_key(&p))
                        .then_some(p)
                    })
                    .collect();
                let win = combined_max_rl.max(50);
                for pos in missing_in_2 {
                    let q_lo = pos.saturating_sub(win).clamp(1, chr_len_i32);
                    let q_hi = pos.saturating_add(win).clamp(q_lo, chr_len_i32);
                    let sub_reg = crate::regions::Region {
                        chr: builder_region.chr.clone(),
                        start: crate::types::Pos1(q_lo as u32),
                        end: crate::types::Pos1(q_hi as u32),
                        gene: builder_region.gene.clone(),
                        amplicon: builder_region.amplicon.clone(),
                    };
                    let vd_sub = run_pipeline_on_records(
                        &bam2_bams,
                        &builder_region.chr,
                        sub_reg.start.to_zero_based(),
                        crate::types::Pos0(sub_reg.end.0),
                        Some(&sub_reg),
                        &mut reference,
                        &sub_reg,
                        PipelineTail::Full,
                        &config_clone,
                        &chromosomes_lengths_clone,
                        seed_bam2,
                        Some(splice.clone()),
                    )?;
                    let sub_builder = crate::tovars::ToVarsBuilder::new(
                        &reference,
                        &sub_reg,
                        &chromosomes_lengths_clone,
                        &config_clone,
                    );
                    if let (Some(vars_p), Some(trig_v1)) = (
                        sub_builder.build_vars_at_position_with_ref_mode(
                            &vd_sub,
                            pos,
                            crate::tovars::RefSiteMode::KeepAll,
                        ),
                        aligned1.get(&pos),
                    ) {
                        aligned2.insert(pos, filter_counterpart_vars(vars_p, trig_v1, &reference));
                    }
                }
                for pos in missing_in_1 {
                    let q_lo = pos.saturating_sub(win).clamp(1, chr_len_i32);
                    let q_hi = pos.saturating_add(win).clamp(q_lo, chr_len_i32);
                    let sub_reg = crate::regions::Region {
                        chr: builder_region.chr.clone(),
                        start: crate::types::Pos1(q_lo as u32),
                        end: crate::types::Pos1(q_hi as u32),
                        gene: builder_region.gene.clone(),
                        amplicon: builder_region.amplicon.clone(),
                    };
                    let vd_sub = run_pipeline_on_records(
                        &bam1_bams,
                        &builder_region.chr,
                        sub_reg.start.to_zero_based(),
                        crate::types::Pos0(sub_reg.end.0),
                        Some(&sub_reg),
                        &mut reference,
                        &sub_reg,
                        PipelineTail::Full,
                        &config_clone,
                        &chromosomes_lengths_clone,
                        0,
                        None,
                    )?;
                    let sub_builder = crate::tovars::ToVarsBuilder::new(
                        &reference,
                        &sub_reg,
                        &chromosomes_lengths_clone,
                        &config_clone,
                    );
                    if let (Some(vars_p), Some(trig_v2)) = (
                        sub_builder.build_vars_at_position_with_ref_mode(
                            &vd_sub,
                            pos,
                            crate::tovars::RefSiteMode::KeepAll,
                        ),
                        aligned2.get(&pos),
                    ) {
                        aligned1.insert(pos, filter_counterpart_vars(vars_p, trig_v2, &reference));
                    }
                }
            }

            // Run somatic postprocess with combineAnalysis pipeline callback
            let mut bams_for_combine =
                Vec::with_capacity(bam1_bams_for_combine.len() + bam2_bams_for_combine.len());
            bams_for_combine.extend(bam1_bams_for_combine.iter().cloned());
            bams_for_combine.extend(bam2_bams_for_combine.iter().cloned());
            let config_for_combine = config_clone.clone();
            let chr_lens_for_combine = chromosomes_lengths_clone.clone();
            let parent_builder_region = builder_region.clone();
            let pipeline_fn =
                |combine_region: &crate::regions::Region,
                 splice_set: &mut rustc_hash::FxHashSet<String>,
                 max_rl: &mut i32,
                 target_pos: i32|
                 -> Result<Option<crate::variations::Vars>, VardictError> {
                    // Query reads from both BAMs over the combine region; the
                    // merged record set goes through one preprocessing pass.
                    // Ports SomaticPostProcessModule.java:399 (`Reference ref = referenceResource.getReference(region)`):
                    // start with a fresh Reference so `run_pipeline_on_records` loads
                    // `combine_region` (`reference.seed` and `referenceSequences` bounds
                    // scoped to `combine_region`, not the outer tile).
                    let mut pipeline_ref = crate::reference::Reference::new();
                    let mut var_data = run_pipeline_on_records(
                        &bams_for_combine,
                        &combine_region.chr,
                        crate::types::Pos0(combine_region.start.0.saturating_sub(1)),
                        crate::types::Pos0(combine_region.end.0),
                        Some(combine_region),
                        &mut pipeline_ref,
                        combine_region,
                        PipelineTail::Full,
                        &config_for_combine,
                        &chr_lens_for_combine,
                        *max_rl,
                        Some(splice_set.clone()),
                    )?;
                    *splice_set = std::mem::take(&mut var_data.splice);
                    *max_rl = (*max_rl).max(var_data.max_read_length);

                    // ToVarsBuilder (single-position finalization at target_pos)
                    let builder = crate::tovars::ToVarsBuilder::new(
                        &pipeline_ref,
                        combine_region,
                        &chr_lens_for_combine,
                        &config_for_combine,
                    );
                    let vars_opt = if use_compact_somatic_ref_mode {
                        builder.build_vars_at_position_with_ref_mode(
                            &var_data,
                            target_pos,
                            crate::tovars::RefSiteMode::DropAll,
                        )
                    } else {
                        builder.build_vars_at_position(&var_data, target_pos)
                    };
                    if config_for_combine.compat.complex_non_conflicting_ref_depth {
                        if let Some(vars_at_pos) = vars_opt {
                            let mut single_map = crate::javamap::JavaHashMap::new();
                            single_map.insert(target_pos, vars_at_pos);
                            if crate::variations::canonical_left_align_enabled(&config_for_combine)
                            {
                                ensure_left_align_ref_chunks(
                                    &mut pipeline_ref,
                                    &combine_region.chr,
                                    [&single_map],
                                    &config_for_combine,
                                    &chr_lens_for_combine,
                                )?;
                            }
                            crate::complex_ref::refresh_complex_ref_depths(
                                &bams_for_combine,
                                &combine_region.chr,
                                &parent_builder_region,
                                None,
                                &mut pipeline_ref,
                                &mut single_map,
                                &[],
                                *max_rl,
                                None,
                                &config_for_combine,
                                &chr_lens_for_combine,
                            )?;
                            return Ok(single_map.remove(&target_pos));
                        }
                    }
                    Ok(vars_opt)
                };

            let chr_strict_slice = strict_chr_bounds_clone
                .as_ref()
                .map(|m| m.get(&builder_region.chr).map_or(&[][..], Vec::as_slice));
            let chr_len_i32 = chromosomes_lengths_clone
                .get(&builder_region.chr)
                .map_or(0, |&len| len.min(i32::MAX as usize) as i32);
            if crate::variations::canonical_left_align_enabled(&config_clone) {
                ensure_left_align_ref_chunks(
                    &mut reference,
                    &builder_region.chr,
                    [&aligned1, &aligned2],
                    &config_clone,
                    &chromosomes_lengths_clone,
                )?;
            }
            if config_clone.compat.complex_non_conflicting_ref_depth {
                crate::complex_ref::ensure_complex_repeat_ref_bounds(
                    &mut reference,
                    &builder_region.chr,
                    [&aligned1, &aligned2],
                    &config_clone,
                    &chromosomes_lengths_clone,
                )?;
                let ref_ctx_sw52 = Some((&reference, builder_region.chr.as_str(), chr_len_i32));
                let spans_from_1 = crate::complex_ref::collect_counterpart_complex_spans(
                    &aligned1,
                    ref_ctx_sw52,
                    &config_clone,
                );
                let spans_from_2 = crate::complex_ref::collect_counterpart_complex_spans(
                    &aligned2,
                    ref_ctx_sw52,
                    &config_clone,
                );
                crate::complex_ref::refresh_complex_ref_depths(
                    &bam1_bams,
                    &builder_region.chr,
                    &builder_region,
                    None,
                    &mut reference,
                    &mut aligned1,
                    &spans_from_2,
                    max_read_length_bam1,
                    active1,
                    &config_clone,
                    &chromosomes_lengths_clone,
                )?;
                crate::complex_ref::refresh_complex_ref_depths(
                    &bam2_bams,
                    &builder_region.chr,
                    &builder_region,
                    None,
                    &mut reference,
                    &mut aligned2,
                    &spans_from_1,
                    combined_max_rl,
                    active2,
                    &config_clone,
                    &chromosomes_lengths_clone,
                )?;
            }
            let exact_tie = config_clone.compat.exact_binary_half_even;
            if seam_reconcile_somatic && is_split_tile {
                let mut somatic_variants =
                    crate::postprocess::somatic::somatic_post_process_owned_unfinalized_with_bounds_and_ref(
                        &config_clone,
                        &builder_region,
                        aligned1,
                        aligned2,
                        &splice,
                        Some(&pipeline_fn),
                        combined_max_rl,
                        chr_strict_slice,
                        Some((&reference, chr_len_i32)),
                    );
                apply_normal_sa_vetoes_tagged(
                    &mut somatic_variants,
                    &normal_sa_vetoes,
                    &config_clone,
                );
                return Ok((
                    SomaticTileOutput::SeamSplit {
                        region: builder_region,
                        somatic_variants,
                        splice,
                        normal_sa_vetoes,
                        tile_start: tile.start,
                        tile_end: tile.end,
                        original_start: tile.original_start,
                        original_end: tile.original_end,
                    },
                    tile_sketch,
                ));
            }
            let mut somatic_variants =
                crate::postprocess::somatic::somatic_post_process_owned_with_bounds_and_ref(
                    &config_clone,
                    &builder_region,
                    aligned1,
                    aligned2,
                    &splice,
                    Some(&pipeline_fn),
                    combined_max_rl,
                    chr_strict_slice,
                    Some((&reference, chr_len_i32)),
                );
            crate::sv::apply_normal_sa_somatic_vetoes(
                &mut somatic_variants,
                &normal_sa_vetoes,
                &config_clone,
            );

            // Output 55-column format (or 61-column with --fisher), or the
            // paired VCF (var2vcf_paired.pl) when not in intermediate mode.
            let multi_sv = !config_clone.vcf_all_alleles
                && (config_clone.compat.canonical_sv_vcf_anchoring
                    || config_clone.compat.standard_dup_symbolic_alt);
            if config_clone.emit_intermediate {
                if !is_split_tile {
                    let block = format_unsplit_somatic_var_block(
                        &somatic_variants,
                        &builder_region,
                        &config_clone,
                    );
                    Ok((SomaticTileOutput::UnSplitVarBlock(block), tile_sketch))
                } else {
                    let mut rows = Vec::with_capacity(somatic_variants.len());
                    for sv in somatic_variants {
                        let mut line = String::new();
                        crate::output::table::somatic_row_into_with_compat(
                            &mut line,
                            &sv.variant1,
                            sv.variant2.as_ref(),
                            &builder_region,
                            &config_clone.sample,
                            &sv.status,
                            &sv.sv1,
                            &sv.sv2,
                            sv.end_is_variant2,
                            config_clone.fisher,
                            &config_clone.compat,
                        );
                        // ports SomaticOutputVariant.java:80, 193-194 (DEBUG = beginVariant.DEBUG)
                        if config_clone.debug {
                            line.push('\t');
                            line.push_str(&sv.variant1.debug);
                        }
                        let id = SplitVarIdentity {
                            origin_pos: sv.variant1.start_pos,
                            start_pos: sv.variant1.start_pos,
                            end_pos: sv.variant1.symbolic_sv_discriminant(),
                            ref_allele: sv.variant1.ref_allele.clone(),
                            var_allele: sv.variant1.var_allele.clone(),
                            null_record: sv.variant1.null_record,
                            companion_kind: 0,
                        };
                        let is_sv = !sv.sv1.is_empty()
                            || !sv.sv2.is_empty()
                            || sv.variant1.var_allele.contains('<');
                        rows.push(SplitVarRow {
                            id,
                            is_sv,
                            payload: line,
                        });
                    }
                    Ok((
                        SomaticTileOutput::Lines {
                            rows,
                            is_split_tile,
                            tile_start: tile.start,
                            tile_end: tile.end,
                            original_start: tile.original_start,
                            original_end: tile.original_end,
                        },
                        tile_sketch,
                    ))
                }
            } else if is_split_tile {
                let mut rows = Vec::with_capacity(somatic_variants.len());
                for sv in somatic_variants {
                    let sv_disc = sv.variant1.symbolic_sv_discriminant();
                    let id = SplitVarIdentity {
                        origin_pos: sv.variant1.start_pos,
                        start_pos: sv.variant1.start_pos,
                        end_pos: sv_disc,
                        ref_allele: sv.variant1.ref_allele.clone(),
                        var_allele: sv.variant1.var_allele.clone(),
                        null_record: sv.variant1.null_record,
                        companion_kind: 0,
                    };
                    let is_sv = !sv.sv1.is_empty()
                        || !sv.sv2.is_empty()
                        || sv.variant1.var_allele.contains('<');
                    let skipped = crate::output::vcf::perl_row_skipped(&sv.variant1.ref_allele);
                    let payload = if config_clone.vcf_all_alleles && skipped {
                        None
                    } else {
                        let start_pos = sv.variant1.start_pos;
                        let af_4dp = if config_clone.vcf_all_alleles {
                            canonical_af_4dp(sv.variant1.frequency, exact_tie)
                        } else {
                            crate::types::round_half_even_compat(
                                sv.variant1.frequency,
                                4,
                                exact_tie,
                            )
                        };
                        let record = if skipped {
                            None
                        } else {
                            Some(crate::output::vcf::format_paired_vcf_record(
                                &sv,
                                &builder_region.chr,
                                &config_clone,
                            ))
                        };
                        let all_alleles = if config_clone.vcf_all_alleles {
                            Some(AllAllelesMeta::from_owned_boxed(
                                sv_disc,
                                sv.variant1.ref_allele,
                                sv.variant1.var_allele,
                                0,
                            ))
                        } else {
                            single_allele_sv_meta_opt(sv_disc, &sv.variant1.var_allele, multi_sv)
                        };
                        Some(SomaticVcfCandidate {
                            start_pos,
                            af_4dp,
                            record,
                            all_alleles,
                        })
                    };
                    rows.push(SplitVarRow { id, is_sv, payload });
                }
                Ok((
                    SomaticTileOutput::SplitVcf {
                        chr: builder_region.chr,
                        rows,
                        is_split_tile: true,
                        tile_start: tile.start,
                        tile_end: tile.end,
                        original_start: tile.original_start,
                        original_end: tile.original_end,
                    },
                    tile_sketch,
                ))
            } else {
                let candidates = build_unsplit_somatic_vcf_candidates(
                    somatic_variants,
                    &builder_region.chr,
                    &config_clone,
                );
                Ok((
                    SomaticTileOutput::Vcf {
                        chr: builder_region.chr,
                        candidates,
                    },
                    tile_sketch,
                ))
            }
        },
        |(output, maybe_sketch)| {
            if let (Some(ref mut graph), Some(sketch)) = (&mut global_sv_graph, maybe_sketch) {
                graph.merge_tile_sketch(sketch);
            }
            if !matches!(output, SomaticTileOutput::SeamSplit { .. }) {
                if let Some((prev_reg, prev_held, prev_sp, prev_vetoes, prev_ts)) =
                    somatic_seam.take()
                {
                    let flushed =
                        finalize_somatic_seam_owned_vec(config, &prev_sp, prev_held, &prev_vetoes);
                    emit_somatic_seam_batch(
                        &prev_reg,
                        flushed,
                        prev_ts,
                        prev_reg.end,
                        prev_reg.start,
                        prev_reg.end,
                        writer,
                        &mut split_var_deduper,
                        &mut vcf_tile_deduper,
                        &mut cur_vcf_dedup_chr,
                        &mut vcf_acc,
                    )?;
                }
            }
            match output {
                SomaticTileOutput::SeamSplit {
                    region,
                    somatic_variants,
                    splice,
                    normal_sa_vetoes,
                    tile_start,
                    tile_end,
                    original_start,
                    original_end,
                } => {
                    if tile_start == original_start
                        || somatic_seam
                            .as_ref()
                            .is_some_and(|(pr, _, _, _, _)| pr != &region)
                    {
                        if let Some((prev_reg, prev_held, prev_sp, prev_vetoes, prev_ts)) =
                            somatic_seam.take()
                        {
                            let flushed = finalize_somatic_seam_owned_vec(
                                config,
                                &prev_sp,
                                prev_held,
                                &prev_vetoes,
                            );
                            emit_somatic_seam_batch(
                                &prev_reg,
                                flushed,
                                prev_ts,
                                prev_reg.end,
                                prev_reg.start,
                                prev_reg.end,
                                writer,
                                &mut split_var_deduper,
                                &mut vcf_tile_deduper,
                                &mut cur_vcf_dedup_chr,
                                &mut vcf_acc,
                            )?;
                        }
                    }
                    let tagged_tile = somatic_variants.into_iter().map(|(origin_pos, sv)| {
                        let owned = tile_owns_pos(
                            origin_pos,
                            tile_start,
                            tile_end,
                            original_start,
                            original_end,
                        );
                        (owned, origin_pos, sv)
                    });
                    let (combined, prev_splice, mut merged_vetoes) = match somatic_seam.take() {
                        Some((_, mut held, prev_sp, mut prev_vt, _)) => {
                            held.extend(tagged_tile);
                            for v in normal_sa_vetoes {
                                if !prev_vt.contains(&v) {
                                    prev_vt.push(v);
                                }
                            }
                            (held, prev_sp, prev_vt)
                        }
                        None => (
                            tagged_tile.collect(),
                            rustc_hash::FxHashSet::default(),
                            normal_sa_vetoes,
                        ),
                    };
                    let mut merged_splice = if prev_splice.is_empty() {
                        splice
                    } else if splice.is_empty() {
                        prev_splice
                    } else {
                        let mut m = prev_splice;
                        m.extend(splice);
                        m
                    };
                    if tile_end == original_end {
                        let finalized = finalize_somatic_seam_owned_vec(
                            config,
                            &merged_splice,
                            combined,
                            &merged_vetoes,
                        );
                        emit_somatic_seam_batch(
                            &region,
                            finalized,
                            tile_start,
                            tile_end,
                            original_start,
                            original_end,
                            writer,
                            &mut split_var_deduper,
                            &mut vcf_tile_deduper,
                            &mut cur_vcf_dedup_chr,
                            &mut vcf_acc,
                        )?;
                    } else {
                        let raw_hold_from =
                            (tile_end.0 as i32).saturating_sub(config.seam_halo_bp());
                        let hold_from = combined
                            .iter()
                            .filter(|item| {
                                let eff_pos = item.2.variant1.effective_sort_pos(item.1);
                                item.1 >= raw_hold_from || eff_pos >= raw_hold_from
                            })
                            .map(|item| item.2.variant1.effective_sort_pos(item.1))
                            .min()
                            .map_or(raw_hold_from, |min_s| raw_hold_from.min(min_s));
                        let mut ready = Vec::with_capacity(combined.len());
                        let mut next_held = Vec::new();
                        for item in combined {
                            if item.2.variant1.effective_sort_pos(item.1) >= hold_from {
                                next_held.push(item);
                            } else {
                                ready.push(item);
                            }
                        }
                        let finalized_ready = finalize_somatic_seam_owned_vec(
                            config,
                            &merged_splice,
                            ready,
                            &merged_vetoes,
                        );
                        emit_somatic_seam_batch(
                            &region,
                            finalized_ready,
                            tile_start,
                            tile_end,
                            original_start,
                            original_end,
                            writer,
                            &mut split_var_deduper,
                            &mut vcf_tile_deduper,
                            &mut cur_vcf_dedup_chr,
                            &mut vcf_acc,
                        )?;
                        if next_held.is_empty() {
                            merged_splice.clear();
                            merged_vetoes.clear();
                        } else {
                            let hold_from_i64 = i64::from(hold_from);
                            merged_splice.retain(|entry| {
                                entry
                                    .rsplit_once('-')
                                    .and_then(|(_, hi)| hi.parse::<i64>().ok())
                                    .is_none_or(|hi| hi >= hold_from_i64)
                            });
                            merged_vetoes.retain(|v| {
                                i64::from(v.vcf_pos) + i64::from(crate::sv::SA_CLUSTER_TOL_BP)
                                    >= hold_from_i64
                            });
                        }
                        somatic_seam =
                            Some((region, next_held, merged_splice, merged_vetoes, tile_start));
                    }
                }
                SomaticTileOutput::UnSplitVarBlock(block) => {
                    split_var_deduper
                        .flush_before_unsplit_tile(|line| write_output_line(writer, &line))?;
                    if !block.is_empty() {
                        std::io::Write::write_all(writer, block.as_bytes())
                            .map_err(VardictError::Io)?;
                    }
                }
                SomaticTileOutput::Lines {
                    rows,
                    is_split_tile,
                    tile_start,
                    tile_end,
                    original_start,
                    original_end,
                } => {
                    split_var_deduper.accept_tile(
                        rows,
                        is_split_tile,
                        tile_start,
                        tile_end,
                        original_start,
                        original_end,
                        |line| write_output_line(writer, &line),
                    )?;
                }
                SomaticTileOutput::Vcf { chr, candidates } => {
                    if let Some(prev_chr) = cur_vcf_dedup_chr.take() {
                        vcf_tile_deduper.flush_before_unsplit_tile(|maybe_cand| {
                            if let Some(cand) = maybe_cand {
                                vcf_acc.insert(&prev_chr, cand)?;
                            }
                            Ok(())
                        })?;
                    }
                    for cand in candidates {
                        vcf_acc.insert(&chr, cand)?;
                    }
                }
                SomaticTileOutput::SplitVcf {
                    chr,
                    rows,
                    is_split_tile,
                    tile_start,
                    tile_end,
                    original_start,
                    original_end,
                } => {
                    if cur_vcf_dedup_chr.as_deref() != Some(chr.as_str()) {
                        if let Some(prev_chr) = cur_vcf_dedup_chr.take() {
                            vcf_tile_deduper.flush_before_unsplit_tile(|maybe_cand| {
                                if let Some(cand) = maybe_cand {
                                    vcf_acc.insert(&prev_chr, cand)?;
                                }
                                Ok(())
                            })?;
                        }
                        cur_vcf_dedup_chr = Some(chr.clone());
                    }
                    vcf_tile_deduper.accept_tile(
                        rows,
                        is_split_tile,
                        tile_start,
                        tile_end,
                        original_start,
                        original_end,
                        |maybe_cand| {
                            if let Some(cand) = maybe_cand {
                                vcf_acc.insert(&chr, cand)?;
                            }
                            Ok(())
                        },
                    )?;
                }
            }
            Ok(())
        },
        |(out, sk): &(SomaticTileOutput, Option<crate::sv_graph::TileSvSketch>)| {
            out.approx_heap_bytes().saturating_add(
                sk.as_ref()
                    .map_or(0, crate::sv_graph::TileSvSketch::approx_bytes),
            )
        },
    )?;
    if let Some((prev_reg, prev_held, prev_sp, prev_vetoes, prev_ts)) = somatic_seam.take() {
        let flushed = finalize_somatic_seam_owned_vec(config, &prev_sp, prev_held, &prev_vetoes);
        emit_somatic_seam_batch(
            &prev_reg,
            flushed,
            prev_ts,
            prev_reg.end,
            prev_reg.start,
            prev_reg.end,
            writer,
            &mut split_var_deduper,
            &mut vcf_tile_deduper,
            &mut cur_vcf_dedup_chr,
            &mut vcf_acc,
        )?;
    }
    split_var_deduper.flush_all_pending(|line| write_output_line(writer, &line))?;
    if let Some(last_chr) = cur_vcf_dedup_chr.take() {
        vcf_tile_deduper.flush_all_pending(|maybe_cand| {
            if let Some(cand) = maybe_cand {
                vcf_acc.insert(&last_chr, cand)?;
            }
            Ok(())
        })?;
    }

    if let (Some(plan), Some(graph)) = (graph_sv_plan.as_ref(), global_sv_graph.as_ref()) {
        if !plan.bed_intervals.is_empty() {
            let existing_local_sv_positions =
                vcf_acc.collect_final_local_svs(&plan.name_to_tid, config.vcf_pass_only)?;
            let mut pass2_ref = crate::reference::Reference::new();
            let pass2_out = crate::sv_pass2::run_pass2_somatic(
                graph,
                bam1_spec,
                bam2_spec,
                &plan.contigs,
                &plan.bed_intervals,
                &existing_local_sv_positions,
                &mut pass2_ref,
                config,
            )?;
            if let Some(ref mut contigs_hdr) = vcf_contigs {
                ensure_pass2_partner_contigs_in_header(contigs_hdr, plan, &pass2_out, config);
            }
            insert_pass2_somatic_into_vcf_acc(&pass2_out, &mut vcf_acc, config)?;
        }
    }

    emit_paired_vcf_accumulator(vcf_acc, vcf_contigs.as_deref(), config, writer)
}

fn format_unsplit_somatic_var_block(
    somatic_variants: &[crate::postprocess::somatic::SomaticVariant],
    region: &crate::regions::Region,
    config: &config::Config,
) -> String {
    let mut block = String::with_capacity(somatic_variants.len().saturating_mul(384));
    for sv in somatic_variants {
        crate::output::table::somatic_row_append_with_compat(
            &mut block,
            &sv.variant1,
            sv.variant2.as_ref(),
            region,
            &config.sample,
            &sv.status,
            &sv.sv1,
            &sv.sv2,
            sv.end_is_variant2,
            config.fisher,
            &config.compat,
        );
        // ports SomaticOutputVariant.java:80, 193-194 (DEBUG = beginVariant.DEBUG)
        if config.debug {
            block.push('\t');
            block.push_str(&sv.variant1.debug);
        }
        block.push('\n');
    }
    block
}

fn build_unsplit_somatic_vcf_candidates(
    somatic_variants: Vec<crate::postprocess::somatic::SomaticVariant>,
    chr: &str,
    config: &config::Config,
) -> Vec<SomaticVcfCandidate> {
    let exact_tie = config.compat.exact_binary_half_even;
    if config.vcf_all_alleles {
        let mut candidates = Vec::with_capacity(somatic_variants.len());
        for sv in somatic_variants {
            if crate::output::vcf::perl_row_skipped(&sv.variant1.ref_allele) {
                continue;
            }
            let start_pos = sv.variant1.start_pos;
            let af_4dp = canonical_af_4dp(sv.variant1.frequency, exact_tie);
            let record = Some(crate::output::vcf::format_paired_vcf_record(
                &sv, chr, config,
            ));
            let sv_disc = sv.variant1.symbolic_sv_discriminant();
            let all_alleles = Some(AllAllelesMeta::from_owned_boxed(
                sv_disc,
                sv.variant1.ref_allele,
                sv.variant1.var_allele,
                0,
            ));
            candidates.push(SomaticVcfCandidate {
                start_pos,
                af_4dp,
                record,
                all_alleles,
            });
        }
        candidates
    } else {
        // Paired VCF mode: ports var2vcf_paired.pl:41,128-129,136 —
        // bucket rows by the raw .var start column ($hash{$chr}->{$a[3]}),
        // AF-contest per bucket (:128-129, top row only without -A), then
        // the `next unless ($ref)` guard on each SELECTED row.
        // Under `--compat=off` / `--preset` (`F-05`), symbolic SVs additionally sub-key
        // by `(end_pos, SvTag)`.
        let multi_sv =
            config.compat.canonical_sv_vcf_anchoring || config.compat.standard_dup_symbolic_alt;
        let prefer_nonref_zero = config.pileup && config.compat.pileup_preserve_shifted_ref;
        select_vcf_rows(
            somatic_variants,
            exact_tie,
            prefer_nonref_zero,
            |sv| &sv.variant1,
            |sv| single_allele_bucket_key_for_variant(&sv.variant1, multi_sv),
        )
        .into_iter()
        .map(|sv| {
            let start_pos = sv.variant1.start_pos;
            let af_4dp = crate::types::round_half_even_compat(sv.variant1.frequency, 4, exact_tie);
            let all_alleles = single_allele_sv_meta_opt_for_variant(&sv.variant1, multi_sv);
            let record = if crate::output::vcf::perl_row_skipped(&sv.variant1.ref_allele) {
                None
            } else {
                Some(crate::output::vcf::format_paired_vcf_record(
                    &sv, chr, config,
                ))
            };
            SomaticVcfCandidate {
                start_pos,
                af_4dp,
                record,
                all_alleles,
            }
        })
        .collect()
    }
}

fn emit_paired_vcf_accumulator<W: EngineWriter>(
    mut vcf_acc: SpillableVcfAccumulator<SomaticVcfCandidate>,
    vcf_contigs: Option<&[(String, Option<u64>)]>,
    config: &config::Config,
    writer: &mut W,
) -> Result<(), VardictError> {
    let learned_state = if let Some(config::OrientationBiasConfig {
        mode: crate::orientation::OrientationBiasMode::Learned { max_fdr },
        ..
    }) = config.active_orientation_bias()
    {
        let mut agg = crate::orientation::SampleOrientationAggregator::new();
        vcf_acc.visit_winners(|_chr, cand| {
            if let Some(ref rec) = cand.record {
                rec.observe_learned_orientation(&mut agg);
            }
            Ok(())
        })?;
        Some((agg.fit(), max_fdr))
    } else {
        None
    };

    if let Some(contigs) = vcf_contigs {
        if config.column_header {
            writer.emit_column_header(config)?;
        }
        crate::output::vcf::print_paired_vcf_header_with_contigs_and_prior(
            writer,
            config,
            contigs,
            learned_state.as_ref().map(|(p, _)| p),
        )
        .map_err(VardictError::Io)?;
    }

    let exact_tie = config.compat.exact_binary_half_even;
    let mut cur_chr: Option<String> = None;
    let mut streamer = crate::output::vcf::PairedRecordStreamer::from_config(config);
    vcf_acc.emit_all(|chr, cand| {
        if cur_chr.as_deref() != Some(chr) {
            if cur_chr.is_some() {
                let prev = std::mem::replace(
                    &mut streamer,
                    crate::output::vcf::PairedRecordStreamer::from_config(config),
                );
                prev.finish(|line| write_output_line(writer, line))?;
            }
            cur_chr = Some(chr.to_string());
        }
        if let Some(mut rec) = cand.record {
            if let Some((ref prior, max_fdr)) = learned_state {
                rec.patch_learned_orientation_bias(prior, max_fdr, exact_tie);
            }
            streamer.push(rec, |line| write_output_line(writer, line))?;
        }
        Ok(())
    })?;
    if cur_chr.is_some() {
        streamer.finish(|line| write_output_line(writer, line))?;
    }

    writer.flush().map_err(VardictError::Io)?;
    Ok(())
}

/// Compute paired somatic amplicon calls for one overlapping amplicon `segment`
/// (`AstraZeneca-NGS/VarDictJava#378`, `AstraZeneca-NGS/VarDictJava#155`,
/// `AstraZeneca-NGS/VarDict#109`, `MHH-Bioinformatics-Hematology/vardictcpp#1`,
/// `palakpsheth/VarDictRust#95`).
///
/// Aggregates and drops `BAM1`'s per-amplicon maps before starting `BAM2`, seeds
/// `BAM2` per amplicon with `BAM1`'s `maxReadLength`, runs an amplicon-aware
/// `PositionPipelineFn` for `combineAnalysis`, and attaches `tumor_amplicon` and
/// `normal_amplicon` [`crate::config::AmpliconConcordance`].
fn compute_somatic_amplicon_segment_variants(
    segment: &[crate::regions::Region],
    bam1_bams: &[String],
    bam2_bams: &[String],
    config: &config::Config,
    chromosomes_lengths: &HashMap<String, usize>,
    strict_chr_bounds: Option<&[(i32, i32)]>,
) -> Result<
    (
        crate::regions::Region,
        Vec<crate::postprocess::somatic::SomaticVariant>,
    ),
    VardictError,
> {
    let Some(last_region) = segment.last() else {
        return Ok((
            crate::regions::Region {
                chr: String::new(),
                start: crate::types::Pos1(1),
                end: crate::types::Pos1(1),
                gene: String::new(),
                amplicon: None,
            },
            Vec::new(),
        ));
    };

    let _cram_contig_pin =
        crate::bam::pin_cram_contig_for_spec(&config.bam, &last_region.chr, config);

    #[cfg(test)]
    std::thread_local! {
        static LIVE_BAM1_VARS_LISTS: std::cell::Cell<usize> =
            const { std::cell::Cell::new(0) };
    }
    #[cfg(test)]
    struct Bam1VarsGuard;
    #[cfg(test)]
    impl Drop for Bam1VarsGuard {
        fn drop(&mut self) {
            LIVE_BAM1_VARS_LISTS.with(|c| c.set(c.get().saturating_sub(1)));
        }
    }

    let mut max_rl_per_amplicon: Vec<i32> = Vec::with_capacity(segment.len());
    let mut combined_max_rl: i32 = 0;
    let local_sv_somatic_amp = config.sv_mode.is_new_engine() && !config.no_sv;

    let (aligned1, tumor_concordance, aligned2, normal_concordance, splice, mut seg_post_ref) =
        if local_sv_somatic_amp {
            let mut per_amp_bam1 = Vec::with_capacity(segment.len());
            let mut splice = rustc_hash::FxHashSet::default();
            for region in segment {
                let _region_guard =
                    crate::runner::enter_worker_region(&region.chr, region.start.0, region.end.0);
                let mut sv_ctx = crate::sv_local::new_local_sv_context(
                    &region.chr,
                    region.start,
                    region.end,
                    config,
                )?;
                let mut reference = crate::reference::Reference::new();
                let mut var_data1 = run_pipeline_on_records_ext_with_sa(
                    bam1_bams,
                    &region.chr,
                    region.start.to_zero_based(),
                    crate::types::Pos0(region.end.0),
                    Some(region),
                    &mut reference,
                    region,
                    PipelineTail::Full,
                    config,
                    chromosomes_lengths,
                    0,
                    Some(std::mem::take(&mut splice)),
                    &[],
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    LocalSvPipelineMode::SomaticDeferred {
                        ctx: &mut sv_ctx,
                        color: crate::sv_collect::SampleColor::Tumor,
                        sketch: None,
                    },
                )?;
                let builder_region = if let Some(ref amp) = region.amplicon {
                    crate::regions::Region {
                        chr: region.chr.clone(),
                        start: amp.insert_start,
                        end: amp.insert_end,
                        gene: region.gene.clone(),
                        amplicon: region.amplicon.clone(),
                    }
                } else {
                    region.clone()
                };
                let aligned1_amp = crate::tovars::ToVarsBuilder::new(
                    &reference,
                    &builder_region,
                    chromosomes_lengths,
                    config,
                )
                .build_aligned_variants(&var_data1);
                let max_rl = var_data1.max_read_length;
                max_rl_per_amplicon.push(max_rl);
                combined_max_rl = combined_max_rl.max(max_rl);
                splice = std::mem::take(&mut var_data1.splice);
                drop(var_data1);
                per_amp_bam1.push((aligned1_amp, reference, sv_ctx));
            }

            let empty_ref_sites: rustc_hash::FxHashMap<i32, crate::tovars::CompactRefSite> =
                rustc_hash::FxHashMap::default();
            let mut vars_per_amplicon_bam1 = Vec::with_capacity(segment.len());
            let mut vars_per_amplicon_bam2 = Vec::with_capacity(segment.len());
            for (idx, (region, (mut aligned1_amp, mut reference, mut sv_ctx))) in
                segment.iter().zip(per_amp_bam1).enumerate()
            {
                let _region_guard =
                    crate::runner::enter_worker_region(&region.chr, region.start.0, region.end.0);
                let seed_rl = max_rl_per_amplicon.get(idx).copied().unwrap_or(0);
                let mut var_data2 = run_pipeline_on_records_ext_with_sa(
                    bam2_bams,
                    &region.chr,
                    region.start.to_zero_based(),
                    crate::types::Pos0(region.end.0),
                    None,
                    &mut reference,
                    region,
                    PipelineTail::Full,
                    config,
                    chromosomes_lengths,
                    seed_rl,
                    Some(std::mem::take(&mut splice)),
                    &[],
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    LocalSvPipelineMode::SomaticDeferred {
                        ctx: &mut sv_ctx,
                        color: crate::sv_collect::SampleColor::Normal,
                        sketch: None,
                    },
                )?;
                let max_rl2 = var_data2.max_read_length;
                combined_max_rl = combined_max_rl.max(max_rl2);
                splice = std::mem::take(&mut var_data2.splice);
                let builder_region = if let Some(ref amp) = region.amplicon {
                    crate::regions::Region {
                        chr: region.chr.clone(),
                        start: amp.insert_start,
                        end: amp.insert_end,
                        gene: region.gene.clone(),
                        amplicon: region.amplicon.clone(),
                    }
                } else {
                    region.clone()
                };
                crate::sv_local::run_local_sv_somatic(
                    &sv_ctx,
                    &empty_ref_sites,
                    &mut aligned1_amp,
                    &mut var_data2,
                    &mut reference,
                    &builder_region,
                    chromosomes_lengths,
                    config,
                )?;
                drop(sv_ctx);

                let mut aligned2_amp = crate::tovars::ToVarsBuilder::new(
                    &reference,
                    &builder_region,
                    chromosomes_lengths,
                    config,
                )
                .build_aligned_variants(&var_data2);
                drop(var_data2);

                if config.compat.complex_non_conflicting_ref_depth {
                    if crate::variations::canonical_left_align_enabled(config) {
                        ensure_left_align_ref_chunks(
                            &mut reference,
                            &builder_region.chr,
                            [&aligned1_amp, &aligned2_amp],
                            config,
                            chromosomes_lengths,
                        )?;
                    }
                    crate::complex_ref::refresh_complex_ref_depths(
                        bam1_bams,
                        &builder_region.chr,
                        &builder_region,
                        Some(region),
                        &mut reference,
                        &mut aligned1_amp,
                        &[],
                        seed_rl,
                        None,
                        config,
                        chromosomes_lengths,
                    )?;
                    crate::complex_ref::refresh_complex_ref_depths(
                        bam2_bams,
                        &builder_region.chr,
                        &builder_region,
                        Some(region),
                        &mut reference,
                        &mut aligned2_amp,
                        &[],
                        max_rl2,
                        None,
                        config,
                        chromosomes_lengths,
                    )?;
                }
                vars_per_amplicon_bam1.push(aligned1_amp);
                vars_per_amplicon_bam2.push(aligned2_amp);
            }

            let mut seg_post_ref = load_amplicon_segment_postprocess_ref(
                segment,
                &vars_per_amplicon_bam1,
                config,
                chromosomes_lengths,
            )?;
            if let Some((ref mut r, _)) = seg_post_ref {
                ensure_left_align_ref_chunks(
                    r,
                    &last_region.chr,
                    &vars_per_amplicon_bam2,
                    config,
                    chromosomes_lengths,
                )?;
            } else {
                seg_post_ref = load_amplicon_segment_postprocess_ref(
                    segment,
                    &vars_per_amplicon_bam2,
                    config,
                    chromosomes_lengths,
                )?;
            }
            let (agg1, conc1) =
                crate::postprocess::amplicon::aggregate_sample_amplicon_vars_with_ref(
                    config,
                    segment,
                    vars_per_amplicon_bam1,
                    &splice,
                    seg_post_ref.as_ref().map(|(r, len)| (r, *len)),
                );
            let (agg2, conc2) =
                crate::postprocess::amplicon::aggregate_sample_amplicon_vars_with_ref(
                    config,
                    segment,
                    vars_per_amplicon_bam2,
                    &splice,
                    seg_post_ref.as_ref().map(|(r, len)| (r, *len)),
                );
            (agg1, conc1, agg2, conc2, splice, seg_post_ref)
        } else {
            // 1. Run BAM1 (tumor) per amplicon (seed_max_read_length = 0), aggregate, and
            //    drop `vars_per_amplicon_bam1` immediately before starting BAM2!
            let (aligned1, tumor_concordance, splice1, mut seg_post_ref) = {
                #[cfg(test)]
                let _bam1_guard = {
                    LIVE_BAM1_VARS_LISTS.with(|c| c.set(c.get().saturating_add(1)));
                    Bam1VarsGuard
                };
                let mut vars_per_amplicon_bam1 = Vec::with_capacity(segment.len());
                let mut splice = rustc_hash::FxHashSet::default();
                for region in segment {
                    let _region_guard = crate::runner::enter_worker_region(
                        &region.chr,
                        region.start.0,
                        region.end.0,
                    );
                    let (aligned, next_splice, max_rl) = process_amplicon_region_bams(
                        bam1_bams,
                        region,
                        config,
                        chromosomes_lengths,
                        0,
                        std::mem::take(&mut splice),
                    )?;
                    max_rl_per_amplicon.push(max_rl);
                    combined_max_rl = combined_max_rl.max(max_rl);
                    vars_per_amplicon_bam1.push(aligned);
                    splice = next_splice;
                }
                let seg_post_ref = load_amplicon_segment_postprocess_ref(
                    segment,
                    &vars_per_amplicon_bam1,
                    config,
                    chromosomes_lengths,
                )?;
                let (agg1, conc1) =
                    crate::postprocess::amplicon::aggregate_sample_amplicon_vars_with_ref(
                        config,
                        segment,
                        vars_per_amplicon_bam1,
                        &splice,
                        seg_post_ref.as_ref().map(|(r, len)| (r, *len)),
                    );
                (agg1, conc1, splice, seg_post_ref)
            };

            #[cfg(test)]
            if config.threads <= 1 {
                TEST_BAM1_LIVE_AT_BAM2_START
                    .with(|c| c.set(Some(LIVE_BAM1_VARS_LISTS.with(|l| l.get()))));
            }

            // 2. Run BAM2 (normal) per amplicon seeded with BAM1's `max_rl_per_amplicon[i]`
            //    (`AGENTS.md §8`, `MHH-Bioinformatics-Hematology/vardictcpp#1`), aggregate,
            //    and drop `vars_per_amplicon_bam2` immediately!
            let (aligned2, normal_concordance, splice) = {
                let mut vars_per_amplicon_bam2 = Vec::with_capacity(segment.len());
                let mut splice = splice1;
                for (idx, region) in segment.iter().enumerate() {
                    let _region_guard = crate::runner::enter_worker_region(
                        &region.chr,
                        region.start.0,
                        region.end.0,
                    );
                    let seed_rl = max_rl_per_amplicon.get(idx).copied().unwrap_or(0);
                    let (aligned, next_splice, max_rl) = process_amplicon_region_bams(
                        bam2_bams,
                        region,
                        config,
                        chromosomes_lengths,
                        seed_rl,
                        std::mem::take(&mut splice),
                    )?;
                    combined_max_rl = combined_max_rl.max(max_rl);
                    vars_per_amplicon_bam2.push(aligned);
                    splice = next_splice;
                }
                if let Some((ref mut r, _)) = seg_post_ref {
                    ensure_left_align_ref_chunks(
                        r,
                        &last_region.chr,
                        &vars_per_amplicon_bam2,
                        config,
                        chromosomes_lengths,
                    )?;
                } else {
                    seg_post_ref = load_amplicon_segment_postprocess_ref(
                        segment,
                        &vars_per_amplicon_bam2,
                        config,
                        chromosomes_lengths,
                    )?;
                }
                let (agg2, conc2) =
                    crate::postprocess::amplicon::aggregate_sample_amplicon_vars_with_ref(
                        config,
                        segment,
                        vars_per_amplicon_bam2,
                        &splice,
                        seg_post_ref.as_ref().map(|(r, len)| (r, *len)),
                    );
                (agg2, conc2, splice)
            };
            (
                aligned1,
                tumor_concordance,
                aligned2,
                normal_concordance,
                splice,
                seg_post_ref,
            )
        };

    // 3. Build segment-bounding `Region` (`min(insert_start)..=max(insert_end)`) and
    //    amplicon-aware `PositionPipelineFn` for `combineAnalysis`.
    let mut min_ins = i32::MAX;
    let mut max_ins = 1i32;
    for reg in segment {
        let (lo, hi) = crate::postprocess::amplicon::region_target_range_i32(reg);
        if lo < min_ins {
            min_ins = lo;
        }
        if hi > max_ins {
            max_ins = hi;
        }
    }
    if min_ins > max_ins {
        min_ins = i32::try_from(last_region.start.0.max(1)).unwrap_or(1);
        max_ins = i32::try_from(last_region.end.0.max(1)).unwrap_or(min_ins);
    }
    let segment_region = crate::regions::Region {
        chr: last_region.chr.clone(),
        start: crate::types::Pos1(u32::try_from(min_ins.max(1)).unwrap_or(1)),
        end: crate::types::Pos1(u32::try_from(max_ins.max(1)).unwrap_or(1)),
        gene: last_region.gene.clone(),
        amplicon: None,
    };

    let _post_guard = crate::runner::enter_worker_region(
        &segment_region.chr,
        segment_region.start.0,
        segment_region.end.0,
    );

    let mut bams_for_combine = Vec::with_capacity(bam1_bams.len() + bam2_bams.len());
    bams_for_combine.extend(bam1_bams.iter().cloned());
    bams_for_combine.extend(bam2_bams.iter().cloned());

    let pipeline_fn = |_combine_region: &crate::regions::Region,
                       splice_set: &mut rustc_hash::FxHashSet<String>,
                       max_rl: &mut i32,
                       target_pos: i32|
     -> Result<Option<crate::variations::Vars>, VardictError> {
        let mut covering_regs: Vec<crate::regions::Region> = Vec::new();
        let mut vars_per_cov: Vec<crate::javamap::JavaHashMap<i32, crate::variations::Vars>> =
            Vec::new();
        for amp_reg in segment {
            let (ins_lo, ins_hi) = crate::postprocess::amplicon::region_target_range_i32(amp_reg);
            if target_pos < ins_lo || target_pos > ins_hi {
                continue;
            }
            let mut pipeline_ref = crate::reference::Reference::new();
            let mut var_data = run_pipeline_on_records(
                &bams_for_combine,
                &amp_reg.chr,
                amp_reg.start.to_zero_based(),
                crate::types::Pos0(amp_reg.end.0),
                Some(amp_reg),
                &mut pipeline_ref,
                amp_reg,
                PipelineTail::Full,
                config,
                chromosomes_lengths,
                *max_rl,
                Some(splice_set.clone()),
            )?;
            *splice_set = std::mem::take(&mut var_data.splice);
            *max_rl = (*max_rl).max(var_data.max_read_length);

            let builder_reg = if let Some(ref amp) = amp_reg.amplicon {
                crate::regions::Region {
                    chr: amp_reg.chr.clone(),
                    start: amp.insert_start,
                    end: amp.insert_end,
                    gene: amp_reg.gene.clone(),
                    amplicon: amp_reg.amplicon.clone(),
                }
            } else {
                amp_reg.clone()
            };
            let builder = crate::tovars::ToVarsBuilder::new(
                &pipeline_ref,
                &builder_reg,
                chromosomes_lengths,
                config,
            );
            let mut m = crate::javamap::JavaHashMap::new();
            if let Some(vars_at_pos) = builder.build_vars_at_position(&var_data, target_pos) {
                m.insert(target_pos, vars_at_pos);
                if config.compat.complex_non_conflicting_ref_depth {
                    if crate::variations::canonical_left_align_enabled(config) {
                        ensure_left_align_ref_chunks(
                            &mut pipeline_ref,
                            &builder_reg.chr,
                            [&m],
                            config,
                            chromosomes_lengths,
                        )?;
                    }
                    crate::complex_ref::refresh_complex_ref_depths(
                        &bams_for_combine,
                        &builder_reg.chr,
                        &builder_reg,
                        Some(amp_reg),
                        &mut pipeline_ref,
                        &mut m,
                        &[],
                        *max_rl,
                        None,
                        config,
                        chromosomes_lengths,
                    )?;
                }
            }
            covering_regs.push(amp_reg.clone());
            vars_per_cov.push(m);
        }
        if covering_regs.is_empty() {
            return Ok(None);
        }
        let (mut agg_map, _) = crate::postprocess::amplicon::aggregate_sample_amplicon_vars(
            config,
            &covering_regs,
            vars_per_cov,
            splice_set,
        );
        Ok(agg_map.remove(&target_pos))
    };

    let mut aligned1 = aligned1;
    let mut aligned2 = aligned2;
    if config.compat.complex_non_conflicting_ref_depth {
        let chr_len_i32 = chromosomes_lengths
            .get(&segment_region.chr)
            .map_or(0, |&len| len.min(i32::MAX as usize) as i32);
        let mut amp_ref = match seg_post_ref.as_mut() {
            Some((r, _)) => std::mem::take(r),
            None => crate::reference::Reference::new(),
        };
        crate::complex_ref::ensure_complex_repeat_ref_bounds(
            &mut amp_ref,
            &segment_region.chr,
            [&aligned1, &aligned2],
            config,
            chromosomes_lengths,
        )?;
        let ref_ctx_amp = (!config.reference.is_empty()).then_some((
            &amp_ref,
            segment_region.chr.as_str(),
            chr_len_i32,
        ));
        let spans_from_1 =
            crate::complex_ref::collect_counterpart_complex_spans(&aligned1, ref_ctx_amp, config);
        let spans_from_2 =
            crate::complex_ref::collect_counterpart_complex_spans(&aligned2, ref_ctx_amp, config);
        if !spans_from_1.is_empty() || !spans_from_2.is_empty() {
            let refresh_amplicon_counterpart =
                |bams: &[String],
                 amp_reg: &crate::regions::Region,
                 ins_lo: i32,
                 ins_hi: i32,
                 counterpart_spans: &[(i32, crate::variations::ComplexConflictSpan)],
                 dst_aligned: &mut crate::javamap::JavaHashMap<i32, crate::variations::Vars>,
                 seed_rl: i32,
                 amp_ref: &mut crate::reference::Reference|
                 -> Result<(), VardictError> {
                    let sub: Vec<_> = counterpart_spans
                        .iter()
                        .copied()
                        .filter(|&(p, _)| {
                            p >= ins_lo && p <= ins_hi && dst_aligned.contains_key(&p)
                        })
                        .collect();
                    if sub.is_empty() {
                        return Ok(());
                    }
                    let mut tmp = crate::javamap::JavaHashMap::new();
                    for &(p, _) in &sub {
                        if !tmp.contains_key(&p) {
                            tmp.insert(p, crate::variations::Vars::new());
                        }
                    }
                    crate::complex_ref::refresh_complex_ref_depths(
                        bams,
                        &amp_reg.chr,
                        amp_reg,
                        Some(amp_reg),
                        amp_ref,
                        &mut tmp,
                        &sub,
                        seed_rl,
                        None,
                        config,
                        chromosomes_lengths,
                    )?;
                    for (p, tmp_vars) in tmp.into_iter() {
                        if let Some(dst) = dst_aligned.get_mut(&p) {
                            for crate::variations::ComplexSpanRefEntry(sp, st) in
                                tmp_vars.complex_span_ref
                            {
                                let new_rd = st.fwd.max(0).saturating_add(st.rev.max(0));
                                match dst.complex_span_ref.iter_mut().find(
                                    |crate::variations::ComplexSpanRefEntry(s, _)| {
                                        *s == sp || s.same_canonical_geometry(sp)
                                    },
                                ) {
                                    Some(crate::variations::ComplexSpanRefEntry(_, cur)) => {
                                        let cur_rd = cur.fwd.max(0).saturating_add(cur.rev.max(0));
                                        if new_rd > cur_rd {
                                            *cur = st;
                                        }
                                    }
                                    None => dst
                                        .complex_span_ref
                                        .push(crate::variations::ComplexSpanRefEntry(sp, st)),
                                }
                            }
                        }
                    }
                    Ok(())
                };
            for (idx, amp_reg) in segment.iter().enumerate() {
                let (ins_lo, ins_hi) =
                    crate::postprocess::amplicon::region_target_range_i32(amp_reg);
                let seed_rl = max_rl_per_amplicon
                    .get(idx)
                    .copied()
                    .unwrap_or(combined_max_rl);
                refresh_amplicon_counterpart(
                    bam1_bams,
                    amp_reg,
                    ins_lo,
                    ins_hi,
                    &spans_from_2,
                    &mut aligned1,
                    seed_rl,
                    &mut amp_ref,
                )?;
                refresh_amplicon_counterpart(
                    bam2_bams,
                    amp_reg,
                    ins_lo,
                    ins_hi,
                    &spans_from_1,
                    &mut aligned2,
                    combined_max_rl,
                    &mut amp_ref,
                )?;
            }
        }
        if !amp_ref.loaded_regions.is_empty() || seg_post_ref.is_some() {
            seg_post_ref = Some((amp_ref, chr_len_i32));
        }
    }

    // 4. Run somatic post-processing with merged `insert_start..=insert_end` bounds.
    let mut somatic_variants =
        crate::postprocess::somatic::somatic_post_process_owned_with_bounds_and_ref(
            config,
            &segment_region,
            aligned1,
            aligned2,
            &splice,
            Some(&pipeline_fn),
            combined_max_rl,
            strict_chr_bounds,
            seg_post_ref.as_ref().map(|(r, len)| (r, *len)),
        );
    if config.compat.suppress_pileup_sentinels {
        somatic_variants.retain(|sv| !sv.variant1.null_record);
    }

    // 5. Attach per-sample `AmpliconConcordance` (`tumor_amplicon` & `normal_amplicon`).
    for sv in &mut somatic_variants {
        sv.tumor_amplicon = Some(tumor_concordance.resolve_variant(&sv.variant1, segment));
        sv.normal_amplicon = Some(normal_concordance.resolve_variant(&sv.variant1, segment));
    }

    Ok((segment_region, somatic_variants))
}

/// Bounded-RSS paired tumor/normal somatic amplicon mode (`-b "tumor|normal" -a`
/// under `--compat=off` / `CompatProfile::paired_somatic_amplicon`,
/// `AstraZeneca-NGS/VarDictJava#378`, `AstraZeneca-NGS/VarDictJava#155`,
/// `AstraZeneca-NGS/VarDict#109`, `MHH-Bioinformatics-Hematology/vardictcpp#1`,
/// `palakpsheth/VarDictRust#95`).
fn run_somatic_amplicon<W: EngineWriter>(
    config: &config::Config,
    preloaded_bed_lines: Option<Vec<String>>,
    writer: &mut W,
    telemetry: Option<&RunTelemetryCounters>,
) -> Result<(), VardictError> {
    let mut parts = config.bam.split('|');
    let (Some(bam1_spec), Some(bam2_spec), None) = (parts.next(), parts.next(), parts.next())
    else {
        return Err(VardictError::Parse(
            "Somatic mode requires exactly two BAM files separated by '|'".to_string(),
        ));
    };
    let bam1_bams = parse_colon_bams(bam1_spec, "No tumor BAM file specified")?;
    let bam2_bams = parse_colon_bams(bam2_spec, "No normal BAM file specified")?;
    let first_bam1 = bam1_bams
        .first()
        .ok_or_else(|| VardictError::Parse("No tumor BAM file specified".to_string()))?;

    // Fail-fast header & index validation across all tumor and normal BAMs/CRAMs
    // (`AstraZeneca-NGS/VarDictJava#187`), wrapped on the worker stack when `-th 1`.
    let validate_all_bams = || -> Result<HashMap<String, usize>, VardictError> {
        let chr_lens = crate::bam::read_reference_lengths(Path::new(first_bam1), config)?;
        for extra_t in bam1_bams.iter().skip(1) {
            let _ = crate::bam::read_reference_lengths(Path::new(extra_t), config)?;
        }
        for norm_b in &bam2_bams {
            let _ = crate::bam::read_reference_lengths(Path::new(norm_b), config)?;
        }
        Ok(chr_lens)
    };
    let chromosomes_lengths = if config.threads <= 1 {
        crate::runner::run_with_worker_stack_for_bam(&config.bam, validate_all_bams)?
    } else {
        validate_all_bams()?
    };

    let segments = parse_target_regions(config, preloaded_bed_lines, &chromosomes_lengths)?;
    let segments: Vec<Vec<crate::regions::Region>> =
        segments.into_iter().filter(|s| !s.is_empty()).collect();

    let strict_chr_intervals: StrictChrIntervals = config
        .compat
        .strict_region_bounds
        .then(|| std::sync::Arc::new(build_strict_chr_target_intervals(&segments)));
    if let Some(tel) = telemetry {
        let total_regions: usize = segments.iter().map(Vec::len).sum();
        tel.regions_count
            .store(total_regions, std::sync::atomic::Ordering::Relaxed);
        tel.tiles_count
            .store(segments.len(), std::sync::atomic::Ordering::Relaxed);
    }

    let vcf_contigs = if !config.emit_intermediate {
        Some(
            crate::output::vcf::prevalidate_vcf_header_contigs(config, &chromosomes_lengths)
                .map_err(VardictError::Io)?,
        )
    } else {
        if config.column_header {
            writer.emit_column_header(config)?;
        }
        None
    };

    enum SomaticAmpliconSegmentOutput {
        VarBlock(String),
        Vcf {
            chr: String,
            candidates: Vec<SomaticVcfCandidate>,
        },
    }

    impl SomaticAmpliconSegmentOutput {
        fn approx_heap_bytes(&self) -> usize {
            match self {
                Self::VarBlock(block) => block.capacity(),
                Self::Vcf { chr, candidates } => chr
                    .capacity()
                    .saturating_add(
                        candidates
                            .capacity()
                            .saturating_sub(candidates.len())
                            .saturating_mul(std::mem::size_of::<SomaticVcfCandidate>()),
                    )
                    .saturating_add(
                        candidates
                            .iter()
                            .map(SpillableCandidate::approx_heap_bytes)
                            .fold(0usize, usize::saturating_add),
                    ),
            }
        }
    }

    let mut vcf_acc: SpillableVcfAccumulator<SomaticVcfCandidate> =
        SpillableVcfAccumulator::from_config(config);
    let config_clone = config.clone();
    let chromosomes_lengths_clone = chromosomes_lengths.clone();
    let strict_chr_worker = strict_chr_intervals;
    #[cfg(test)]
    let cram_probe_slot = TEST_CRAM_TH1_PROBE_SLOT.with(|s| s.borrow().clone());

    crate::runner::run_parallel_for_bam_weighted(
        &config.bam,
        segments,
        config.threads,
        move |segment| -> Result<SomaticAmpliconSegmentOutput, VardictError> {
            if segment.is_empty() {
                return Ok(SomaticAmpliconSegmentOutput::VarBlock(String::new()));
            }
            let run_seg = || -> Result<SomaticAmpliconSegmentOutput, VardictError> {
                #[cfg(test)]
                if config_clone.threads <= 1 && crate::runner::bam_spec_has_cram(&config_clone.bam)
                {
                    if let Some(ref probe) = cram_probe_slot {
                        let outer_tid = std::thread::current().id();
                        let inner_tid =
                            crate::runner::run_with_worker_stack_for_bam("probe.cram", || {
                                Ok(std::thread::current().id())
                            })?;
                        probe.store(outer_tid == inner_tid, std::sync::atomic::Ordering::SeqCst);
                    }
                }

                let chr_name = segment.last().map_or("", |r| r.chr.as_str());
                let chr_strict_slice = strict_chr_worker
                    .as_ref()
                    .map(|m| m.get(chr_name).map_or(&[][..], Vec::as_slice));
                let (segment_region, somatic_variants) = compute_somatic_amplicon_segment_variants(
                    &segment,
                    &bam1_bams,
                    &bam2_bams,
                    &config_clone,
                    &chromosomes_lengths_clone,
                    chr_strict_slice,
                )?;
                if config_clone.emit_intermediate {
                    let block = format_unsplit_somatic_var_block(
                        &somatic_variants,
                        &segment_region,
                        &config_clone,
                    );
                    Ok(SomaticAmpliconSegmentOutput::VarBlock(block))
                } else {
                    let candidates = build_unsplit_somatic_vcf_candidates(
                        somatic_variants,
                        &segment_region.chr,
                        &config_clone,
                    );
                    Ok(SomaticAmpliconSegmentOutput::Vcf {
                        chr: segment_region.chr,
                        candidates,
                    })
                }
            };
            if config_clone.threads <= 1 {
                crate::runner::run_with_worker_stack_for_bam(&config_clone.bam, run_seg)
            } else {
                run_seg()
            }
        },
        |output| {
            match output {
                SomaticAmpliconSegmentOutput::VarBlock(block) => {
                    if !block.is_empty() {
                        std::io::Write::write_all(writer, block.as_bytes())
                            .map_err(VardictError::Io)?;
                    }
                }
                SomaticAmpliconSegmentOutput::Vcf { chr, candidates } => {
                    for cand in candidates {
                        vcf_acc.insert(&chr, cand)?;
                    }
                }
            }
            Ok(())
        },
        SomaticAmpliconSegmentOutput::approx_heap_bytes,
    )?;

    emit_paired_vcf_accumulator(vcf_acc, vcf_contigs.as_deref(), config, writer)
}

/// Paired-VCF row selection: bucket by tumor-variant start (var2vcf_paired.pl
/// `$hash{$chr}->{$a[3]}`), keep the highest-AF row per position (`$ALL = 1`
/// without -A; replace-only-if-strictly-greater keeps first-seen ties like the
/// stable mergesort at :128, comparing the 4dp `.var` table AF `$d->[14]`),
/// THEN drop Perl-falsy REF rows (:136 `next unless ($ref)` runs on each
/// selected row inside the $ALL loop — an empty-ref winner means NOTHING is
/// emitted for that position).
#[cfg(test)]
fn select_paired_rows(
    somatic_variants: Vec<crate::postprocess::somatic::SomaticVariant>,
) -> Vec<crate::postprocess::somatic::SomaticVariant> {
    select_paired_rows_compat(somatic_variants, false)
}

#[cfg(test)]
fn select_paired_rows_compat(
    somatic_variants: Vec<crate::postprocess::somatic::SomaticVariant>,
    exact_binary_half_even: bool,
) -> Vec<crate::postprocess::somatic::SomaticVariant> {
    let mut buckets: std::collections::BTreeMap<i32, crate::postprocess::somatic::SomaticVariant> =
        std::collections::BTreeMap::new();
    for sv in somatic_variants {
        match buckets.entry(sv.variant1.start_pos) {
            std::collections::btree_map::Entry::Vacant(e) => {
                e.insert(sv);
            }
            std::collections::btree_map::Entry::Occupied(mut e) => {
                let sv_af = crate::types::round_half_even_compat(
                    sv.variant1.frequency,
                    4,
                    exact_binary_half_even,
                );
                let cur_af = crate::types::round_half_even_compat(
                    e.get().variant1.frequency,
                    4,
                    exact_binary_half_even,
                );
                if sv_af > cur_af {
                    e.insert(sv);
                }
            }
        }
    }
    buckets
        .into_values()
        .filter(|sv| !crate::output::vcf::perl_row_skipped(&sv.variant1.ref_allele))
        .collect()
}

/// ports CigarParser.java:1289-1301
///
/// Single-owner rule for a splice junction key (`A-B`, where `A` is the last
/// pre-`N` reference base): the tile whose active interval contains `A` owns
/// the junction; edge-clamped anchors outside the region go to the first
/// (resp. last) tile. Ownership is over the anchor `A` — aligners never emit
/// a leading `N`, so a junction always has one.
fn tile_owns_splice_key(
    tile: &crate::regions::Tile,
    reg_start: crate::types::Pos1,
    reg_end: crate::types::Pos1,
    key: &str,
) -> bool {
    // Fail-open: keys are internally generated so an unparseable key is
    // unreachable; emit rather than silently drop.
    let Some(anchor) = key.split_once('-').and_then(|(a, _)| a.parse::<u32>().ok()) else {
        return true;
    };
    if tile.start.0 <= anchor && anchor <= tile.end.0 {
        return true;
    }
    if anchor < reg_start.0 && tile.start == reg_start {
        return true;
    }
    if anchor > reg_end.0 && tile.end == reg_end {
        return true;
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variations::Variant;

    fn sv(pos: i32, freq: f64, ref_allele: &str) -> crate::postprocess::somatic::SomaticVariant {
        let mut v = Variant::new();
        v.start_pos = pos;
        v.frequency = freq;
        v.ref_allele = ref_allele.to_string();
        crate::postprocess::somatic::SomaticVariant {
            variant1: v,
            variant2: None,
            status: String::new(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        }
    }

    #[test]
    fn test_empty_ref_winner_suppresses_position() {
        // ports var2vcf_paired.pl:128-136 — the empty-REF row has the higher AF,
        // so it wins the bucket contest and `next unless ($ref)` then drops it:
        // NOTHING is emitted for that position (the real-allele runner-up must
        // NOT surface, unlike a pre-bucket guard placement).
        let rows = vec![sv(100, 0.5, ""), sv(100, 0.3, "A")];
        assert!(select_paired_rows(rows).is_empty());

        // Real-allele winner still passes through.
        let rows = vec![sv(100, 0.5, "G"), sv(100, 0.3, "A")];
        assert_eq!(select_paired_rows(rows).len(), 1);

        // Perl-falsy "0" REF is dropped too.
        let rows = vec![sv(200, 0.9, "0")];
        assert!(select_paired_rows(rows).is_empty());

        // 4dp .var table AF ties preserve the first-seen row (var2vcf_paired.pl:128
        // sorts `$d->[14]` after 4dp rounding; e.g., combineAnalysis unrounded
        // 2/324 = 0.0061728395... vs ToVarsBuilder 0.0062 both format as 0.0062).
        let rows = vec![
            sv(300, 2.0 / 324.0, "TAGAGAGTCCCAG"),
            sv(300, 0.0062, "TAGAGAG"),
        ];
        let selected = select_paired_rows(rows);
        assert_eq!(selected.len(), 1);
        assert_eq!(selected[0].variant1.ref_allele, "TAGAGAGTCCCAG");
    }

    #[test]
    fn amplicon_covering_position_matches_expansion_and_scales() {
        use crate::regions::{AmpliconInfo, Region};
        use crate::types::Pos1;

        fn amp_region(chr: &str, start: u32, end: u32, is: u32, ie: u32) -> Region {
            Region {
                chr: chr.to_string(),
                start: Pos1(start),
                end: Pos1(end),
                gene: String::new(),
                amplicon: Some(AmpliconInfo {
                    insert_start: Pos1(is),
                    insert_end: Pos1(ie),
                }),
            }
        }

        // Synthetic overlapping intervals plus one region without amplicon info.
        let segment = vec![
            amp_region("chr1", 90, 210, 100, 200),
            amp_region("chr1", 140, 260, 150, 250),
            Region {
                chr: "chr1".to_string(),
                start: Pos1(300),
                end: Pos1(400),
                gene: String::new(),
                amplicon: None,
            },
        ];

        // Old logic: per-base expansion (AmpliconMode.java:57-60).
        let mut expanded: std::collections::BTreeMap<i32, Vec<usize>> =
            std::collections::BTreeMap::new();
        for (n, region) in segment.iter().enumerate() {
            if let Some(ref amp) = region.amplicon {
                for p in amp.insert_start.0 as i32..=amp.insert_end.0 as i32 {
                    expanded.entry(p).or_default().push(n);
                }
            }
        }
        // New logic agrees at every expanded position, in the same order.
        for (p, want) in &expanded {
            let got: Vec<usize> = amplicons_covering_position(&segment, *p)
                .iter()
                .map(|(n, _)| *n)
                .collect();
            assert_eq!(&got, want, "covering set differs at {p}");
        }
        // ...and reports empty outside all intervals.
        assert!(amplicons_covering_position(&segment, 99).is_empty());
        assert!(amplicons_covering_position(&segment, 251).is_empty());

        // 250 Mbp insert interval: overlap tests answer in milliseconds with no
        // per-base allocation (the old expansion would materialize 250M entries).
        let huge = vec![amp_region("chr1", 1, 250_000_000, 1, 250_000_000)];
        let t0 = std::time::Instant::now();
        assert_eq!(amplicons_covering_position(&huge, 1).len(), 1);
        assert_eq!(amplicons_covering_position(&huge, 125_000_000).len(), 1);
        assert_eq!(amplicons_covering_position(&huge, 250_000_000).len(), 1);
        assert!(amplicons_covering_position(&huge, 250_000_001).is_empty());
        assert!(
            t0.elapsed() < std::time::Duration::from_secs(5),
            "250 Mbp overlap test took too long"
        );
    }

    fn t(start: u32, end: u32) -> crate::regions::Tile {
        crate::regions::Tile {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(start),
            end: crate::types::Pos1(end),
            gene: String::new(),
            halo_start: crate::types::Pos1(start),
            halo_end: crate::types::Pos1(end),
            amplicon: None,
            original_start: crate::types::Pos1(start),
            original_end: crate::types::Pos1(end),
        }
    }

    fn p(v: u32) -> crate::types::Pos1 {
        crate::types::Pos1(v)
    }

    #[test]
    fn splice_key_owned_by_exactly_one_tile() {
        // tiles [100,399] and [400,699] of region [100,699]; junction "399-450"
        assert!(tile_owns_splice_key(
            &t(100, 399),
            p(100),
            p(699),
            "399-450"
        ));
        assert!(!tile_owns_splice_key(
            &t(400, 699),
            p(100),
            p(699),
            "399-450"
        ));
        // boundary: anchor 400 belongs to tile 2 only
        assert!(!tile_owns_splice_key(
            &t(100, 399),
            p(100),
            p(699),
            "400-450"
        ));
        assert!(tile_owns_splice_key(
            &t(400, 699),
            p(100),
            p(699),
            "400-450"
        ));
        // edge clamp: Java counts A = reg_start - 1; first tile owns it
        assert!(tile_owns_splice_key(&t(100, 399), p(100), p(699), "99-150"));
        assert!(!tile_owns_splice_key(
            &t(400, 699),
            p(100),
            p(699),
            "99-150"
        ));
        // fail-open: unparseable key is emitted (never silently dropped)
        assert!(tile_owns_splice_key(&t(100, 399), p(100), p(699), "junk"));
    }

    // --- Task 2 (red): pileup-level splice tile-emission tests ---
    //
    // Per-tile spec mirror of the `run_simple` splice branch plus the Task-1
    // ownership gate: pile up each tile's halo-queried records (via
    // `run_pipeline_on_records`, exactly as production does) and emit one
    // `sample\tchr\tjunction\tcount` line per junction OWNED by the tile.
    // Task 3 implements `tile_owns_splice_key` and applies this same gate in
    // production; these tests must green with no test edits.

    use noodles::sam::alignment::record_buf::RecordBuf;

    fn splice_test_config() -> crate::config::Config {
        let mut config = crate::config::Config::default();
        config.realign = 0;
        config.splice = true;
        config
    }

    fn splice_test_reference() -> crate::reference::Reference {
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 1000,
            });
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 1000]);
        reference
    }

    fn splice_test_chr_lens() -> std::collections::HashMap<String, usize> {
        [("chr1".to_string(), 1000usize)].into_iter().collect()
    }

    fn test_record_buf(
        name: &str,
        start: usize,
        cigar_ops: &[(usize, noodles::sam::alignment::record::cigar::op::Kind)],
        seq: Vec<u8>,
    ) -> RecordBuf {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::Op;
        use noodles::sam::alignment::record_buf::Cigar;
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

    /// Mirror of `crates/vardictrust-core/tests/common::indexed_bam`: writes `path`
    /// plus its `.bam.bai` index.
    fn write_test_bam(path: &std::path::Path, chr: &str, len: usize, recs: &[RecordBuf]) {
        use noodles::bam::bai;
        use noodles::core::Position;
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
            .set_length(len.try_into().unwrap())
            .build()
            .unwrap();
        let hd = Header::builder().add_reference_sequence(chr, rs).build();
        let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());
        let mut w = noodles::bam::io::Writer::from(bgzf);
        w.write_alignment_header(&hd).unwrap();
        let mut indexer = Indexer::<LinearIndex>::new(14, 5).expect("valid index parameters");
        for rec in recs {
            let start = w.get_ref().virtual_position();
            w.write_alignment_record(&hd, rec).unwrap();
            let end = w.get_ref().virtual_position();
            let s = rec.alignment_start().expect("aligned record");
            let e = Position::new(s.get() + rec.cigar().alignment_span().saturating_sub(1).max(1))
                .unwrap_or(Position::MIN);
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

    /// Desired per-tile splice emission: one line per OWNED junction, in sorted
    /// key order, mirroring the `run_simple` splice-branch line format.
    fn gated_splice_lines(
        tile: &crate::regions::Tile,
        region_start: crate::types::Pos1,
        region_end: crate::types::Pos1,
        sample: &str,
        splice_count: &rustc_hash::FxHashMap<String, [i32; 1]>,
    ) -> Vec<String> {
        let mut introns: Vec<&String> = splice_count.keys().collect();
        introns.sort();
        let mut lines = Vec::new();
        for intron in introns {
            if !tile_owns_splice_key(tile, region_start, region_end, intron) {
                continue;
            }
            let count = splice_count.get(intron).map(|a| a[0]).unwrap_or(0);
            lines.push(format!("{}\t{}\t{}\t{}", sample, tile.chr, intron, count));
        }
        lines
    }

    fn pileup_tile(
        bam: &str,
        tile: &crate::regions::Tile,
        reference: &mut crate::reference::Reference,
        config: &crate::config::Config,
        chr_lens: &std::collections::HashMap<String, usize>,
    ) -> crate::variations::VariationData {
        // Pile up over the HALO bounds, not the active bounds: a junction
        // anchored in the tile's active region is recorded when the CIGAR loop
        // reaches its N op, which sits one base past the anchor (`start` after
        // the pre-N match block). Active-region pileup `break`s at
        // `start > region.end` before reaching an N whose anchor is the tile's
        // last base, so the owning tile would never count its own junction.
        // Halo-wide pileup counts every candidate; the ownership gate in
        // `gated_splice_lines` restores single emission.
        let pileup_region = crate::regions::Region {
            chr: tile.chr.clone(),
            start: tile.halo_start,
            end: tile.halo_end,
            gene: tile.gene.clone(),
            amplicon: None,
        };
        let owned = bam.to_string();
        run_pipeline_on_records(
            std::slice::from_ref(&owned),
            &tile.chr,
            tile.halo_start.to_zero_based(),
            crate::types::Pos0(tile.halo_end.0),
            None,
            reference,
            &pileup_region,
            PipelineTail::Stop,
            config,
            chr_lens,
            0,
            None,
        )
        .unwrap()
    }

    #[test]
    fn splice_tile_emission_halo_junction_emitted_once_with_full_count() {
        use noodles::sam::alignment::record::cigar::op::Kind;
        // Region chr1:[100,699], tiles of 300 + halo 50:
        //   tile 1 active [100,399] halo [100,449];
        //   tile 2 active [400,699] halo [350,699].
        // One spliced read at 390 (10M 50N 10M): junction "399-449" anchors in
        // tile 1 (399) while the body spans 390..459, so tile 2 counts a
        // junction anchored outside its active region, visible to it only
        // through its halo-queried read. Desired: exactly one line (from the
        // owning tile 1) with the whole-region count.
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(100),
            end: crate::types::Pos1(699),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let tiles = crate::regions::tile(&region, 300, 50);
        assert_eq!(tiles.len(), 2);
        assert_eq!(tiles[0].halo_start, crate::types::Pos1(100));
        assert_eq!(tiles[0].halo_end, crate::types::Pos1(449));
        assert_eq!(tiles[1].halo_start, crate::types::Pos1(350));
        assert_eq!(tiles[1].halo_end, crate::types::Pos1(699));

        let dir = tempfile::TempDir::new().unwrap();
        let bam_path = dir.path().join("splice.bam");
        write_test_bam(
            &bam_path,
            "chr1",
            1000,
            &[test_record_buf(
                "spliced1",
                390,
                &[(10, Kind::Match), (50, Kind::Skip), (10, Kind::Match)],
                vec![b'A'; 20],
            )],
        );
        let bam = bam_path.to_string_lossy().into_owned();
        let paths = [bam.clone()];

        let config = splice_test_config();
        let mut reference = splice_test_reference();
        let chr_lens = splice_test_chr_lens();

        // Whole-region pileup pins the expected count (oracle cross-check).
        let whole = run_pipeline_on_records(
            &paths,
            "chr1",
            crate::types::Pos1(100).to_zero_based(),
            crate::types::Pos0(699),
            None,
            &mut reference,
            &region,
            PipelineTail::Stop,
            &config,
            &chr_lens,
            0,
            None,
        )
        .unwrap();
        let whole_count = whole.splice_count.get("399-449").map(|a| a[0]).unwrap_or(0);
        assert_eq!(whole_count, 1, "oracle: whole-region junction count");

        let mut all_lines = Vec::new();
        let mut per_tile_counts = Vec::new();
        for tile in &tiles {
            let var_data = pileup_tile(&bam, tile, &mut reference, &config, &chr_lens);
            // Premise: the halo overlap makes the read visible to BOTH tiles'
            // pileups, so without the ownership gate the junction would be
            // emitted twice (unowned duplicate).
            per_tile_counts.push(var_data.splice_count.get("399-449").map(|a| a[0]));
            all_lines.extend(gated_splice_lines(
                tile,
                crate::types::Pos1(100),
                crate::types::Pos1(699),
                &config.sample,
                &var_data.splice_count,
            ));
        }

        // Java-blessed expected splice line (sample\tchr\tjunction\tcount).
        assert_eq!(
            per_tile_counts,
            vec![Some(1), Some(1)],
            "halo overlap: both tiles count the junction (duplicates without the gate)"
        );
        assert_eq!(all_lines, vec!["SAMPLE\tchr1\t399-449\t1".to_string()]);
    }

    #[test]
    fn splice_tile_emission_empty_tile_zero_lines() {
        use noodles::sam::alignment::record::cigar::op::Kind;
        // Tile chr1:[400,699] halo [400,699] over a BAM with reads but NO
        // spliced (N-op) reads: pileup yields an empty splice_count, so
        // emission must produce zero lines without panicking on the empty map.
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(400),
            end: crate::types::Pos1(699),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let tiles = crate::regions::tile(&region, 300, 50);
        assert_eq!(tiles.len(), 1);

        let dir = tempfile::TempDir::new().unwrap();
        let bam_path = dir.path().join("nosplice.bam");
        write_test_bam(
            &bam_path,
            "chr1",
            1000,
            &[
                test_record_buf("plain1", 500, &[(50, Kind::Match)], vec![b'A'; 50]),
                test_record_buf("plain2", 560, &[(50, Kind::Match)], vec![b'A'; 50]),
            ],
        );
        let bam = bam_path.to_string_lossy().into_owned();

        let config = splice_test_config();
        let mut reference = splice_test_reference();
        let chr_lens = splice_test_chr_lens();

        let var_data = pileup_tile(&bam, &tiles[0], &mut reference, &config, &chr_lens);
        assert!(
            var_data.splice_count.is_empty(),
            "no N-op reads so splice_count must be empty"
        );
        let lines = gated_splice_lines(
            &tiles[0],
            crate::types::Pos1(400),
            crate::types::Pos1(699),
            &config.sample,
            &var_data.splice_count,
        );
        assert!(
            lines.is_empty(),
            "empty splice_count must emit zero lines, got: {:?}",
            lines
        );
    }

    #[test]
    fn g3_mate_window_merge_emits_out_of_tile_key_from_both_tiles() {
        use noodles::sam::alignment::record::cigar::op::Kind;
        // Task 6 (G3, sibling audit rows 16/46-47): mate-window
        // `partial_pipeline` merges (realign.rs:4012-4063,
        // sv.rs:3464-3478) plant out-of-active-range keys that pass the
        // whole-region builder gate, so the merging tile emits rows owned
        // by another tile -> duplicates in intermediate tables (#1,#3)
        // and somatic VCF (#4).
        //
        // Region chr1:[100,699], tiles of 300 + halo 50:
        //   tile 1 active [100,399]; tile 2 active [400,699].
        // SNV reads at q=200 are owned by tile 1. Tile 2's mate-window
        // merge over [150,250] (the realign.rs:1959-1971 /
        // sv.rs:1374-1383 call shape for a mate breakpoint near 200)
        // plants key 200 in tile 2's maps; the whole-region builder gate
        // (lib.rs:440-446, tovars.rs:116-121) then emits 200 from BOTH
        // tiles while the whole-region run emits it once.
        // RED while G3 is unaddressed: tile 2 emits the tile-1-owned key.
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(100),
            end: crate::types::Pos1(699),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let tiles = crate::regions::tile(&region, 300, 50);
        assert_eq!(tiles.len(), 2);

        let dir = tempfile::TempDir::new().unwrap();
        let bam_path = dir.path().join("g3.bam");
        // 3 reads, 20M at 191 (1-based), alt C at position 200 (ref A).
        let mut seq = vec![b'A'; 20];
        seq[9] = b'C';
        write_test_bam(
            &bam_path,
            "chr1",
            1000,
            &[
                test_record_buf("snv1", 191, &[(20, Kind::Match)], seq.clone()),
                test_record_buf("snv2", 191, &[(20, Kind::Match)], seq.clone()),
                test_record_buf("snv3", 191, &[(20, Kind::Match)], seq.clone()),
            ],
        );
        let bam = bam_path.to_string_lossy().into_owned();
        let paths = [bam.clone()];

        let config = crate::config::Config::default();
        let chr_lens = splice_test_chr_lens();

        // Per-tile pileup over the halo window with the ACTIVE region (the
        // production shape).
        let pileup_active = |tile: &crate::regions::Tile,
                             reference: &mut crate::reference::Reference|
         -> crate::variations::VariationData {
            let pileup_region = crate::regions::Region {
                chr: tile.chr.clone(),
                start: tile.start,
                end: tile.end,
                gene: tile.gene.clone(),
                amplicon: None,
            };
            run_pipeline_on_records(
                &paths,
                &tile.chr,
                tile.halo_start.to_zero_based(),
                crate::types::Pos0(tile.halo_end.0),
                None,
                reference,
                &pileup_region,
                PipelineTail::Stop,
                &config,
                &chr_lens,
                0,
                None,
            )
            .unwrap()
        };

        // Emission through the production whole-region builder gate
        // (lib.rs:440-460): builder_region spans the whole BED region.
        let emit = |var_data: &crate::variations::VariationData,
                    reference: &crate::reference::Reference|
         -> Vec<i32> {
            let builder = crate::tovars::ToVarsBuilder::new(reference, &region, &chr_lens, &config);
            let aligned = builder.build_aligned_variants(var_data);
            crate::postprocess::simple::simple_post_process(
                &config,
                &region,
                &aligned,
                &var_data.splice,
            )
            .iter()
            .map(|v| v.start_pos)
            .collect()
        };

        // Tile 1 (owner of q=200).
        let mut ref1 = splice_test_reference();
        let var1 = pileup_active(&tiles[0], &mut ref1);
        assert!(
            var1.non_insertion_variants.contains_key(&200),
            "owner tile 1 must pile up key 200"
        );

        // Tile 2 (merger): its own window holds no reads; the SV/mate path
        // merges the mate window covering q=200 into its maps.
        let mut ref2 = splice_test_reference();
        let mut var2 = pileup_active(&tiles[1], &mut ref2);
        assert!(
            !var2.non_insertion_variants.contains_key(&200),
            "merging tile 2 must not pile up key 200 on its own"
        );
        crate::sv::partial_pipeline(
            &bam_path, &mut var2, &mut ref2, "chr1", 150, 250, &config, &chr_lens,
        )
        .unwrap();
        assert!(
            var2.non_insertion_variants.contains_key(&200),
            "G3 mechanism: mate-window merge planted out-of-active key 200 in tile 2's maps"
        );

        // Whole-region oracle: single pileup + single emission.
        let mut refw = splice_test_reference();
        let varw = run_pipeline_on_records(
            &paths,
            "chr1",
            crate::types::Pos1(100).to_zero_based(),
            crate::types::Pos0(699),
            None,
            &mut refw,
            &region,
            PipelineTail::Stop,
            &config,
            &chr_lens,
            0,
            None,
        )
        .unwrap();

        let mut pos1 = emit(&var1, &ref1);
        let mut pos2 = emit(&var2, &ref2);
        let mut posw = emit(&varw, &refw);
        pos1.sort();
        pos2.sort();
        posw.sort();

        assert_eq!(
            posw.iter().filter(|p| **p == 200).count(),
            1,
            "oracle: whole-region run emits 200 exactly once, got {:?}",
            posw
        );
        assert!(
            !pos2.contains(&200),
            "G3 REPRO: merging tile 2 emits tile-1-owned position 200 \
             (tiled: {pos1:?} + {pos2:?}, whole: {posw:?})",
        );
    }

    #[test]
    fn g3_merge_planted_requires_absence_from_both_maps() {
        use noodles::sam::alignment::record::cigar::op::Kind;
        // Thread 3: `merge_planted` attribution is per position but novelty
        // was checked per map, so a native non-insertion entry at `k` plus a
        // mate-window merge adding the FIRST insertion at `k` marked the
        // whole position planted — and the ToVarsBuilder ownership gate then
        // dropped the native entry too at out-of-owning-range positions
        // (native SV outside the active interval is by design: realignlgdel
        // scans soft-clips up to 5000bp beyond the pileup region while the
        // SV gate keeps out-of-region SV rows). A position is planted only
        // when absent from BOTH maps pre-merge.
        let region = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(100),
            end: crate::types::Pos1(699),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let tiles = crate::regions::tile(&region, 300, 50);
        assert_eq!(tiles.len(), 2);

        let dir = tempfile::TempDir::new().unwrap();
        let bam_path = dir.path().join("g3_planted.bam");
        // Insertion reads at 191 (1-based): 10M + 3I + 10M. The mate window
        // [150,250] covers them; tile 2's halo does not.
        let mut seq = vec![b'A'; 10];
        seq.extend_from_slice(b"TTT");
        seq.extend_from_slice(&[b'A'; 10]);
        write_test_bam(
            &bam_path,
            "chr1",
            1000,
            &[
                test_record_buf(
                    "ins1",
                    191,
                    &[(10, Kind::Match), (3, Kind::Insertion), (10, Kind::Match)],
                    seq.clone(),
                ),
                test_record_buf(
                    "ins2",
                    191,
                    &[(10, Kind::Match), (3, Kind::Insertion), (10, Kind::Match)],
                    seq.clone(),
                ),
                test_record_buf(
                    "ins3",
                    191,
                    &[(10, Kind::Match), (3, Kind::Insertion), (10, Kind::Match)],
                    seq.clone(),
                ),
            ],
        );

        let config = crate::config::Config::default();
        let chr_lens = splice_test_chr_lens();
        let merge = |var_data: &mut crate::variations::VariationData,
                     reference: &mut crate::reference::Reference| {
            crate::sv::partial_pipeline(
                &bam_path, var_data, reference, "chr1", 150, 250, &config, &chr_lens,
            )
            .unwrap();
        };

        // Phase 1 (discovery): empty maps -> every merged key is planted.
        let mut ref1 = splice_test_reference();
        let mut var1 = crate::variations::VariationData::new();
        merge(&mut var1, &mut ref1);
        let ins_keys: Vec<i32> = var1.insertion_variants.keys().copied().collect();
        assert!(
            !ins_keys.is_empty(),
            "mate-window merge must plant insertion keys, got non_ins={:?} ins={:?}",
            var1.non_insertion_variants.keys().collect::<Vec<_>>(),
            ins_keys,
        );
        for k in var1
            .non_insertion_variants
            .keys()
            .chain(var1.insertion_variants.keys())
        {
            assert!(
                var1.merge_planted.contains(k),
                "truly-new key {k} must be planted"
            );
        }
        let target = ins_keys[0];

        // Phase 2 (bug scenario): native non-insertion entry at the insertion
        // key (stands in for an SV-path native entry outside the active
        // interval) + mate merge adding the first insertion there.
        let mut ref2 = splice_test_reference();
        let mut var2 = crate::variations::VariationData::new();
        let mut vm = crate::variations::VariationMap::new();
        let mut v = crate::variations::Variation::new();
        v.cnt = 3;
        v.fwd = 2;
        v.rev = 1;
        vm.map.insert("C".to_string(), v);
        var2.non_insertion_variants.insert(target, vm);
        var2.ref_coverage.insert(target, 10);
        merge(&mut var2, &mut ref2);
        assert!(
            var2.insertion_variants.contains_key(&target),
            "mate merge must add the first insertion at {target}"
        );
        assert!(
            !var2.merge_planted.contains(&target),
            "native position {target} must not be planted by a first-insertion merge"
        );

        // Phase 3 (gate): with the owning range excluding the native
        // position, the builder still emits it (pre-fix it was dropped).
        var2.owning_range = Some((tiles[1].start, tiles[1].end));
        let builder = crate::tovars::ToVarsBuilder::new(&ref2, &region, &chr_lens, &config);
        let aligned = builder.build_aligned_variants(&var2);
        assert!(
            aligned.contains_key(&target),
            "native position {target} outside the owning range must survive the builder gate"
        );
    }

    #[test]
    fn test_effective_tile_size_untiled_up_to_1mbp_and_100kbp_above_1mbp() {
        let reg_980k = crate::regions::Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(10_020_001),
            end: crate::types::Pos1(11_000_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        assert_eq!(effective_tile_size(&reg_980k, None, false), 980_000);
        assert_eq!(
            crate::regions::tile(&reg_980k, effective_tile_size(&reg_980k, None, false), 500).len(),
            1
        );
        // Under Switch 50 (`tile_span_100k = true`), 980 kbp (> 100 kbp) tiles into 10 windows:
        assert_eq!(
            effective_tile_size(&reg_980k, None, true),
            DEFAULT_TILE_SIZE
        );
        assert_eq!(
            crate::regions::tile(&reg_980k, effective_tile_size(&reg_980k, None, true), 1_500)
                .len(),
            10
        );

        let reg_100k = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(COMPAT_UNTILED_SPAN_MAX),
            gene: "G".to_string(),
            amplicon: None,
        };
        assert_eq!(effective_tile_size(&reg_100k, None, true), 100_000);
        assert_eq!(
            crate::regions::tile(&reg_100k, effective_tile_size(&reg_100k, None, true), 1_500)
                .len(),
            1
        );

        let reg_100k_plus1 = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(COMPAT_UNTILED_SPAN_MAX + 1),
            gene: "G".to_string(),
            amplicon: None,
        };
        assert_eq!(effective_tile_size(&reg_100k_plus1, None, false), 100_001);
        assert_eq!(
            effective_tile_size(&reg_100k_plus1, None, true),
            DEFAULT_TILE_SIZE
        );
        assert_eq!(
            crate::regions::tile(
                &reg_100k_plus1,
                effective_tile_size(&reg_100k_plus1, None, true),
                1_500
            )
            .len(),
            2
        );

        let reg_1m = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(1_000_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        assert_eq!(effective_tile_size(&reg_1m, None, false), 1_000_000);
        assert_eq!(
            crate::regions::tile(&reg_1m, effective_tile_size(&reg_1m, None, false), 500).len(),
            1
        );
        assert_eq!(effective_tile_size(&reg_1m, None, true), DEFAULT_TILE_SIZE);
        assert_eq!(
            crate::regions::tile(&reg_1m, effective_tile_size(&reg_1m, None, true), 1_500).len(),
            10
        );

        let reg_10m = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(10_000_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        assert_eq!(
            effective_tile_size(&reg_10m, None, false),
            DEFAULT_TILE_SIZE
        );
        assert_eq!(
            crate::regions::tile(&reg_10m, effective_tile_size(&reg_10m, None, false), 500).len(),
            100
        );

        // Explicit --tile-size always overrides auto heuristic in both modes.
        assert_eq!(effective_tile_size(&reg_980k, Some(50_000), false), 50_000);
        assert_eq!(effective_tile_size(&reg_980k, Some(50_000), true), 50_000);
        assert_eq!(
            effective_tile_size(&reg_10m, Some(2_000_000), false),
            2_000_000
        );
        assert_eq!(
            effective_tile_size(&reg_10m, Some(2_000_000), true),
            2_000_000
        );
    }

    #[test]
    fn write_output_line_propagates_broken_pipe_error() {
        struct BrokenPipeWriter;
        impl std::io::Write for BrokenPipeWriter {
            fn write(&mut self, _buf: &[u8]) -> std::io::Result<usize> {
                Err(std::io::Error::new(
                    std::io::ErrorKind::BrokenPipe,
                    "broken pipe",
                ))
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }

        let mut writer = BrokenPipeWriter;
        let err = write_output_line(&mut writer, "chr1\t100").unwrap_err();
        match err {
            VardictError::Io(e) => assert_eq!(e.kind(), std::io::ErrorKind::BrokenPipe),
            other => panic!("expected VardictError::Io(BrokenPipe), got {other:?}"),
        }

        let mut cfg = crate::config::Config::default();
        assert!(matches!(
            create_output_writer(&cfg),
            OutputDestination::Stdout(_)
        ));
        cfg.debug_print = Some("ERR".to_string());
        assert!(matches!(
            create_output_writer(&cfg),
            OutputDestination::Stderr(_)
        ));
    }

    #[test]
    fn somatic_rejects_empty_normal_bam_spec() {
        for bam_spec in ["tumor.bam|", "tumor.bam|::"] {
            let cfg = crate::config::Config {
                bam: bam_spec.to_string(),
                region: Some("chr1:1-100".to_string()),
                ..Default::default()
            };
            let mut out = Vec::new();
            let err = run_with_writer(&cfg, &mut out).unwrap_err();
            match err {
                VardictError::Parse(msg) => {
                    assert!(
                        msg.contains("No normal BAM file specified"),
                        "expected 'No normal BAM file specified' for {bam_spec:?}, got {msg:?}"
                    );
                }
                other => panic!("expected VardictError::Parse for {bam_spec:?}, got {other:?}"),
            }
        }

        let simple_cfg = crate::config::Config {
            bam: "::".to_string(),
            region: Some("chr1:1-100".to_string()),
            ..Default::default()
        };
        let mut out = Vec::new();
        let err = run_with_writer(&simple_cfg, &mut out).unwrap_err();
        match err {
            VardictError::Parse(msg) => {
                assert!(
                    msg.contains("No BAM files specified"),
                    "expected 'No BAM files specified', got {msg:?}"
                );
            }
            other => panic!("expected VardictError::Parse, got {other:?}"),
        }
    }

    #[test]
    fn somatic_bam2_sv_pipeline_inherits_bam1_splice_set() {
        // SomaticMode.java:104-122 passes the same mutable `Set<String> splice` instance
        // into both `initialScope1` and `initialScope2`, so splice junctions discovered in
        // BAM1 suppress < 250 kbp discordant-pair deletions during BAM2's
        // `StructuralVariantsProcessor.findDELdisc` (`sv.rs:2396`).
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let fasta_path = dir.path().join("ref.fa");
        let fai_path = dir.path().join("ref.fa.fai");
        let ref_bases = "A".repeat(2000);
        std::fs::write(&fasta_path, format!(">chr1\n{ref_bases}\n")).unwrap();
        std::fs::write(&fai_path, "chr1\t2000\t6\t2000\t2001\n").unwrap();

        let tumor_bam = dir.path().join("tumor.bam");
        let normal_bam = dir.path().join("normal.bam");

        let spliced_cigar: Cigar = [
            Op::new(Kind::Match, 10),
            Op::new(Kind::Skip, 50),
            Op::new(Kind::Match, 10),
        ]
        .into_iter()
        .collect();
        let spliced_read = RecordBuf::builder()
            .set_name("t_splice")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(50usize).unwrap())
            .set_mapping_quality(noodles::sam::alignment::record::MappingQuality::new(60).unwrap())
            .set_cigar(spliced_cigar)
            .set_sequence(vec![b'A'; 20].into())
            .set_quality_scores(vec![40u8; 20].into())
            .build();
        write_test_bam(&tumor_bam, "chr1", 2000, &[spliced_read]);

        let mut normal_reads = Vec::new();
        for i in 0..7usize {
            let cigar: Cigar = [Op::new(Kind::Match, 20)].into_iter().collect();
            let rec = RecordBuf::builder()
                .set_name(format!("n_disc_{i}"))
                .set_flags(Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(200 + i).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(cigar)
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(Position::try_from(1500usize).unwrap())
                .set_template_length(1320)
                .set_sequence(vec![b'A'; 20].into())
                .set_quality_scores(vec![40u8; 20].into())
                .build();
            normal_reads.push(rec);
        }
        write_test_bam(&normal_bam, "chr1", 2000, &normal_reads);

        let cfg = crate::config::Config {
            bam: format!(
                "{}|{}",
                tumor_bam.to_string_lossy(),
                normal_bam.to_string_lossy()
            ),
            reference: fasta_path.to_string_lossy().into_owned(),
            region: Some("chr1:1-900".to_string()),
            emit_intermediate: true,
            min_reads: 2,
            freq: 0.01,
            ..Default::default()
        };
        let mut out = Vec::new();
        run_with_writer(&cfg, &mut out).unwrap();
        let output = String::from_utf8(out).unwrap();
        assert!(
            !output.contains("<DEL>"),
            "BAM2 < 250 kbp discordant DEL must be suppressed when BAM1 observed a splice junction, got:\n{output}"
        );
    }

    fn vcf_record_keys(vcf_text: &str) -> Vec<String> {
        vcf_text
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .map(|l| {
                let cols: Vec<&str> = l.split('\t').collect();
                format!("{}:{}:{}:{}", cols[0], cols[1], cols[3], cols[4])
            })
            .collect()
    }

    #[test]
    fn test_issue_f_whole_stream_vcf_accumulation_and_reorder() {
        let workspace_root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .and_then(|p| p.parent())
            .expect("workspace root");
        let micro_ref = workspace_root
            .join("fixtures/micro/micro.ref.fa")
            .to_string_lossy()
            .into_owned();
        let micro_bam = workspace_root
            .join("fixtures/micro/micro.bam")
            .to_string_lossy()
            .into_owned();
        let som_bam = format!("{micro_bam}|{micro_bam}");

        let dir = tempfile::TempDir::new().unwrap();
        let interleaved_bed = dir.path().join("interleaved.bed");
        std::fs::write(
            &interleaved_bed,
            "chr1\t40\t260\tG1\nchr2\t40\t260\tG2\nchr1\t50\t250\tG3\n",
        )
        .unwrap();
        let grouped_bed = dir.path().join("grouped.bed");
        std::fs::write(
            &grouped_bed,
            "chr1\t40\t260\tG1\nchr1\t50\t250\tG3\nchr2\t40\t260\tG2\n",
        )
        .unwrap();
        let chr21_bed = dir.path().join("chr21.bed");
        std::fs::write(&chr21_bed, "chr2\t40\t260\tG2\nchr1\t40\t260\tG1\n").unwrap();

        let run_cfg = |bam: &str, bed: &std::path::Path, emit_intermediate: bool| -> String {
            let cfg = crate::config::Config {
                reference: micro_ref.clone(),
                bam: bam.to_string(),
                sample: "S".to_string(),
                bed: Some(bed.to_string_lossy().into_owned()),
                col_chr: 0,
                col_start: 1,
                col_end: 2,
                col_seg_start: 1,
                col_seg_end: 2,
                col_gene: Some(3),
                column_for_chromosome: Some(0),
                zero_based: true,
                fisher: true,
                emit_intermediate,
                threads: 1,
                ..Default::default()
            };
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out).unwrap()
        };

        let want = vec!["chr1:101:T:A".to_string(), "chr2:150:GCGG:G".to_string()];

        for (name, bed) in [
            ("interleaved", &interleaved_bed),
            ("grouped", &grouped_bed),
            ("chr21", &chr21_bed),
        ] {
            let simple_vcf = run_cfg(&micro_bam, bed, false);
            assert_eq!(
                vcf_record_keys(&simple_vcf),
                want,
                "simple VCF {name} must deduplicate per (chr, start) and emit in perl reorder() order"
            );
            let som_vcf = run_cfg(&som_bam, bed, false);
            assert_eq!(
                vcf_record_keys(&som_vcf),
                want,
                "somatic VCF {name} must deduplicate per (chr, start) and emit in perl reorder() order"
            );
        }

        // Intermediate .var mode must preserve BED stream order without deduplication
        let interleaved_var = run_cfg(&micro_bam, &interleaved_bed, true);
        let var_chrs: Vec<&str> = interleaved_var
            .lines()
            .filter_map(|l| l.split('\t').nth(2))
            .collect();
        assert_eq!(
            var_chrs,
            vec!["chr1", "chr2", "chr1"],
            ".var output must remain in BED region order"
        );

        // Amplicon mode: nested/disjoint segments on chr1 plus chr2 listed before chr1
        let amp_bed = dir.path().join("amp_nested_2chr.bed");
        std::fs::write(
            &amp_bed,
            concat!(
                "chr2\t40\t260\tG2\t0\t+\t50\t250\n",
                "chr1\t40\t260\tA\t0\t+\t79\t125\n",
                "chr1\t70\t100\tB\t0\t+\t81\t90\n",
                "chr1\t84\t130\tC\t0\t+\t94\t120\n",
            ),
        )
        .unwrap();
        let amp_cfg = crate::config::Config {
            reference: micro_ref.clone(),
            bam: micro_bam.clone(),
            sample: "S".to_string(),
            bed: Some(amp_bed.to_string_lossy().into_owned()),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_gene: Some(3),
            col_seg_start: 6,
            col_seg_end: 7,
            amplicon: Some("200:0.1".to_string()),
            zero_based: true,
            fisher: true,
            emit_intermediate: false,
            threads: 1,
            ..Default::default()
        };
        let mut amp_out = Vec::new();
        run_with_writer(&amp_cfg, &mut amp_out).unwrap();
        let amp_vcf = String::from_utf8(amp_out).unwrap();
        assert_eq!(
            vcf_record_keys(&amp_vcf),
            want,
            "amplicon VCF must deduplicate across nested segments and order chr1 before chr2"
        );
    }

    #[test]
    fn test_issue_f_part_c_multi_megabase_tile_continuity() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let ref_len = 1_300_000usize;
        // Build deterministic non-homopolymer reference so realignment k-mers are unambiguous
        let motif = b"ACGTACGTAGCTAGCTTGCAACGT";
        let mut ref_bytes = Vec::with_capacity(ref_len);
        for i in 0..ref_len {
            ref_bytes.push(motif[i % motif.len()]);
        }
        // Anchor at 50,000 (1-based) = 'T'
        ref_bytes[49_999] = b'T';
        // At 100,020 (1-based) = 'T'
        ref_bytes[100_019] = b'T';

        let fasta_path = dir.path().join("ref.fa");
        let fai_path = dir.path().join("ref.fa.fai");
        let ref_str = String::from_utf8(ref_bytes.clone()).unwrap();
        std::fs::write(&fasta_path, format!(">chr1\n{ref_str}\n")).unwrap();
        std::fs::write(
            &fai_path,
            format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
        )
        .unwrap();

        let mk_read = |name: &str,
                       start_1based: usize,
                       flags: Flags,
                       cigar_ops: &[(usize, Kind)],
                       seq: Vec<u8>|
         -> RecordBuf {
            let cigar: Cigar = cigar_ops
                .iter()
                .map(|&(len, kind)| Op::new(kind, len))
                .collect();
            let quals = vec![40u8; seq.len()];
            RecordBuf::builder()
                .set_name(name)
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1based).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(quals.into())
                .build()
        };

        // 1. del_short / del_long BAMs:
        //    - 20 reads (10 fwd, 10 rev) with 50M 92D 50M starting at 49,951 (deletion at 50,001..50,092)
        //    - 10 reads (5 fwd, 5 rev) with 100M starting at 49,960 (ending at 50,059 inside the deletion)
        //    - del_long adds one 250M read at 749,900 (Tile 8)
        let mut del_short_reads = Vec::new();
        for i in 0..20usize {
            let flags = if i % 2 == 0 {
                Flags::empty()
            } else {
                Flags::REVERSE_COMPLEMENTED
            };
            let mut seq = Vec::with_capacity(100);
            seq.extend_from_slice(&ref_bytes[49_950..50_000]);
            seq.extend_from_slice(&ref_bytes[50_092..50_142]);
            del_short_reads.push(mk_read(
                &format!("del_{i}"),
                49_951,
                flags,
                &[(50, Kind::Match), (92, Kind::Deletion), (50, Kind::Match)],
                seq,
            ));
        }
        for i in 0..10usize {
            let flags = if i % 2 == 0 {
                Flags::empty()
            } else {
                Flags::REVERSE_COMPLEMENTED
            };
            let seq = ref_bytes[49_959..50_059].to_vec();
            del_short_reads.push(mk_read(
                &format!("ref_{i}"),
                49_960,
                flags,
                &[(100, Kind::Match)],
                seq,
            ));
        }
        del_short_reads.sort_by_key(|r| r.alignment_start().unwrap().get());

        let mut del_long_reads = del_short_reads.clone();
        del_long_reads.push(mk_read(
            "long_250",
            749_900,
            Flags::empty(),
            &[(250, Kind::Match)],
            ref_bytes[749_899..750_149].to_vec(),
        ));

        let del_short_bam = dir.path().join("del_short.bam");
        let del_long_bam = dir.path().join("del_long.bam");
        write_test_bam(&del_short_bam, "chr1", ref_len, &del_short_reads);
        write_test_bam(&del_long_bam, "chr1", ref_len, &del_long_reads);

        // Simple mode del_long: tiled (default 100kb on 1.2Mbp) must equal untiled (250Mbp)
        let run_simple_var =
            |bam: &std::path::Path, tile_size: Option<u32>, dedup: bool| -> String {
                let cfg = crate::config::Config {
                    reference: fasta_path.to_string_lossy().into_owned(),
                    bam: bam.to_string_lossy().into_owned(),
                    sample: "S".to_string(),
                    region: Some("chr1:1-1200000".to_string()),
                    emit_intermediate: true,
                    dedup,
                    tile_size,
                    threads: 2,
                    ..Default::default()
                };
                let mut out = Vec::new();
                run_with_writer(&cfg, &mut out).unwrap();
                String::from_utf8(out).unwrap()
            };

        let del_long_untiled = run_simple_var(&del_long_bam, Some(250_000_000), false);
        let del_long_tiled = run_simple_var(&del_long_bam, None, false);
        assert!(
            del_long_untiled.contains("\t-92/-92\t1.0000\t"),
            "untiled del_long must realign to hom -92/-92 AF=1.0000, got:\n{del_long_untiled}"
        );
        assert_eq!(
            del_long_tiled, del_long_untiled,
            "tiled del_long must match untiled del_long (Tile 1 realigndel sees Tile 8 max_read_length=250)"
        );

        // Control: del_short (max_read_length=100 everywhere) stays A/-92 AF=0.6667
        let del_short_tiled = run_simple_var(&del_short_bam, None, false);
        assert!(
            del_short_tiled.contains("\tA/-92\t0.6667\t"),
            "del_short control must remain het A/-92 AF=0.6667, got:\n{del_short_tiled}"
        );

        // Somatic mode del_long|del_short: BAM1 (del_long) finishes parent region with max_read_length=250
        // and seeds BAM2 (del_short), so tiled somatic must match untiled somatic!
        let run_som_var = |tile_size: Option<u32>| -> String {
            let cfg = crate::config::Config {
                reference: fasta_path.to_string_lossy().into_owned(),
                bam: format!(
                    "{}|{}",
                    del_long_bam.to_string_lossy(),
                    del_short_bam.to_string_lossy()
                ),
                sample: "T|N".to_string(),
                region: Some("chr1:1-1200000".to_string()),
                emit_intermediate: true,
                tile_size,
                threads: 2,
                ..Default::default()
            };
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out).unwrap()
        };
        let som_untiled = run_som_var(Some(250_000_000));
        let som_tiled = run_som_var(None);
        assert_eq!(
            som_tiled, som_untiled,
            "tiled somatic del_long|del_short must match untiled (BAM2 seeded with BAM1 region-final max_read_length=250)"
        );

        // 2. bound BAM (-t duplicate across tile boundary 100,000 -> 100,001):
        //    - Read A at 99,950 (50M, ends at 99,999 in Tile 1)
        //    - Read B at 99,950 (100M, spans 99,950..100,049 into Tile 2, carrying alt 'A' at 100,020)
        //    - 5 ref 'T' reads + 5 alt 'A' reads of 100M starting at 100,001..100,010
        let mut bound_reads = Vec::new();
        bound_reads.push(mk_read(
            "read_A",
            99_950,
            Flags::empty(),
            &[(50, Kind::Match)],
            ref_bytes[99_949..99_999].to_vec(),
        ));
        let mut seq_b = ref_bytes[99_949..100_049].to_vec();
        seq_b[100_019 - 99_949] = b'A';
        bound_reads.push(mk_read(
            "read_B_dup",
            99_950,
            Flags::empty(),
            &[(100, Kind::Match)],
            seq_b,
        ));
        for i in 0..5usize {
            let start = 100_001 + i;
            let seq_ref = ref_bytes[start - 1..start - 1 + 100].to_vec();
            bound_reads.push(mk_read(
                &format!("b_ref_{i}"),
                start,
                Flags::empty(),
                &[(100, Kind::Match)],
                seq_ref,
            ));
            let alt_start = 100_006 + i;
            let mut seq_alt = ref_bytes[alt_start - 1..alt_start - 1 + 100].to_vec();
            seq_alt[100_020 - alt_start] = b'A';
            bound_reads.push(mk_read(
                &format!("b_alt_{i}"),
                alt_start,
                Flags::empty(),
                &[(100, Kind::Match)],
                seq_alt,
            ));
        }
        bound_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        let bound_bam = dir.path().join("bound.bam");
        write_test_bam(&bound_bam, "chr1", ref_len, &bound_reads);

        let bound_untiled = run_simple_var(&bound_bam, Some(250_000_000), true);
        let bound_tiled = run_simple_var(&bound_bam, None, true);
        assert!(
            bound_untiled.contains("\t100020\t100020\tT\tA\t10\t5\t5\t0\t5\t0\tT/A\t0.5000\t"),
            "untiled bound with -t must have DP=10 VD=5 AF=0.5000, got:\n{bound_untiled}"
        );
        assert_eq!(
            bound_tiled, bound_untiled,
            "tiled bound with -t must drop Read B at 99,950 as duplicate of Read A and match untiled"
        );

        // 3. BAM-order MaxRlStep trajectory when Read A (99,900: 150M, overlaps Tile 2 at 100,001)
        //    precedes Read B (99,901: 90M 310S, ends at 99,991 <= 100,001):
        //    Read A must NOT see Read B's 400bp max_read_length when parsed on Tile 2, whereas a
        //    subsequent Read C (100,010: 100M) on Tile 2 MUST see 400bp.
        let order_reads = vec![
            mk_read(
                "read_A_overlap",
                99_900,
                Flags::empty(),
                &[(150, Kind::Match)],
                ref_bytes[99_899..100_049].to_vec(),
            ),
            mk_read(
                "read_B_non_overlap_400",
                99_901,
                Flags::empty(),
                &[(90, Kind::Match), (310, Kind::SoftClip)],
                ref_bytes[99_900..100_300].to_vec(),
            ),
            mk_read(
                "read_C_after",
                100_010,
                Flags::empty(),
                &[(100, Kind::Match)],
                ref_bytes[100_009..100_109].to_vec(),
            ),
        ];
        let order_bam = dir.path().join("order.bam");
        write_test_bam(&order_bam, "chr1", ref_len, &order_reads);
        let parent_reg = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(1_200_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        let parent_tiles = crate::regions::tile(&parent_reg, 100_000, 500);
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr1".to_string(), ref_len);
        let order_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: order_bam.to_string_lossy().into_owned(),
            sample: "S".to_string(),
            ..Default::default()
        };
        let (steps_per_tile, final_max, active_bams, ..) = scan_multi_tile_max_read_lengths(
            &[order_bam.to_string_lossy().into_owned()],
            &parent_reg,
            &parent_tiles,
            &order_cfg,
            &chr_lens,
            0,
        )
        .unwrap();
        assert_eq!(final_max, 400);
        assert_eq!(active_bams, 1);
        let tile2_steps = &steps_per_tile[1];
        assert_eq!(tile2_steps.len(), 2);
        // Step 0 is from Read A at 99,900 (same_start_overlap_before = 1, so it applies AFTER Read A)
        assert_eq!(tile2_steps[0].read_start, 99_900);
        assert_eq!(tile2_steps[0].same_start_overlap_before, 1);
        assert_eq!(tile2_steps[0].new_max, 150);
        // Step 1 is from Read B at 99,901 (applies before Read C at 100,010, NOT before Read A at 99,900)
        assert_eq!(tile2_steps[1].read_start, 99_901);
        assert_eq!(tile2_steps[1].same_start_overlap_before, 0);
        assert_eq!(tile2_steps[1].new_max, 400);
    }

    fn mk_test_single_vcf_rec(
        chr: &str,
        pos: i32,
        ref_a: &str,
        alt_a: &str,
        filter: &str,
        info: &str,
        type_snv: bool,
        pre_cluster_non_amp_empty: bool,
        has_ampbias: bool,
    ) -> crate::output::vcf::SingleVcfRecord {
        let prefix = format!("{chr}\t{pos}\t.\t{ref_a}\t{alt_a}\t35\t");
        let filter_start = prefix.len();
        let filter_end = filter_start + filter.len();
        let line = format!("{prefix}{filter}\t{info}\tGT\t0/1");
        crate::output::vcf::SingleVcfRecord::from_parts_checked(
            line,
            filter_start,
            filter_end,
            pos,
            type_snv,
            pre_cluster_non_amp_empty,
            has_ampbias,
        )
        .expect("valid 9-tab SingleVcfRecord")
    }

    #[test]
    fn test_spillable_vcf_accumulator_k_way_merge_and_tie_break() {
        let mut acc: SpillableVcfAccumulator<RawVcfCandidate> =
            SpillableVcfAccumulator::with_limits(80, 2);

        // Insert chr2 first, then chr1 across multiple spill boundaries (with max_fanin=2
        // so chr1's >=3 spill runs exercise multi-pass intermediate merging).
        acc.insert(
            "chr2",
            RawVcfCandidate {
                start_pos: 500,
                af_4dp: 0.2500,
                event: crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                    "chr2", 500, "A", "G", "PASS", "first_25", true, true, false,
                )),
                all_alleles: None,
            },
        )
        .unwrap();
        acc.insert(
            "chr1",
            RawVcfCandidate {
                start_pos: 100,
                af_4dp: 0.5000,
                event: crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                    "chr1", 100, "C", "T", "PASS", "first_50", true, true, false,
                )),
                all_alleles: None,
            },
        )
        .unwrap();
        // Equal AF at chr1:100 in a later spill run must NOT overwrite first_50
        acc.insert(
            "chr1",
            RawVcfCandidate {
                start_pos: 100,
                af_4dp: 0.5000,
                event: crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                    "chr1",
                    100,
                    "C",
                    "A",
                    "PASS",
                    "second_tie_50",
                    true,
                    true,
                    false,
                )),
                all_alleles: None,
            },
        )
        .unwrap();
        // Third spill run on chr1 with equal AF at 100 so > max_fanin(2) runs merge in passes
        acc.insert(
            "chr1",
            RawVcfCandidate {
                start_pos: 100,
                af_4dp: 0.5000,
                event: crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                    "chr1",
                    100,
                    "C",
                    "G",
                    "PASS",
                    "third_tie_50",
                    true,
                    true,
                    false,
                )),
                all_alleles: None,
            },
        )
        .unwrap();
        // Higher AF at chr2:500 in a later spill run MUST overwrite first_25
        acc.insert(
            "chr2",
            RawVcfCandidate {
                start_pos: 500,
                af_4dp: 0.7500,
                event: crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                    "chr2", 500, "A", "T", "PASS", "later_75", true, true, false,
                )),
                all_alleles: None,
            },
        )
        .unwrap();
        acc.insert(
            "chr1",
            RawVcfCandidate {
                start_pos: 50,
                af_4dp: 0.3000,
                event: crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                    "chr1",
                    50,
                    "G",
                    "C",
                    "PASS",
                    "early_pos",
                    true,
                    true,
                    false,
                )),
                all_alleles: None,
            },
        )
        .unwrap();

        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let dir = acc.temp_dir.as_ref().expect("spill temp_dir must exist");
            let mode = std::fs::metadata(dir.path()).unwrap().permissions().mode() & 0o777;
            assert_eq!(mode, 0o700, "spill temp_dir must be owner-only (0o700)");
        }

        assert!(
            acc.spilled_runs.get("chr1").map_or(0, Vec::len) >= 3,
            "expected >= 3 disk spill runs on chr1 to exercise max_fanin=2 intermediate merge"
        );

        let mut emitted = Vec::new();
        acc.emit_all(|_chr, cand| {
            if let crate::output::vcf::SingleVcfEvent::Record(rec) = cand.event {
                emitted.push(rec.as_str().to_string());
            }
            Ok(())
        })
        .unwrap();

        assert_eq!(
            emitted,
            vec![
                "chr1\t50\t.\tG\tC\t35\tPASS\tearly_pos\tGT\t0/1".to_string(),
                "chr1\t100\t.\tC\tT\t35\tPASS\tfirst_50\tGT\t0/1".to_string(),
                "chr2\t500\t.\tA\tT\t35\tPASS\tlater_75\tGT\t0/1".to_string(),
            ]
        );

        check_somatic_candidate_spill_and_winner_suppression();

        // Verify exact `current_bytes` accounting across in-memory `Entry::Occupied` transitions:
        // initial `Record`, equal/lower-AF no-op, `Record -> Skip` shrinkage, and `Skip -> Record` growth.
        let mut mem_acc: SpillableVcfAccumulator<RawVcfCandidate> =
            SpillableVcfAccumulator::with_limits(64 * 1024, 8);
        let skip_unit_bytes = std::mem::size_of::<RawVcfCandidate>() + 32;
        let rec1 = mk_test_single_vcf_rec(
            "chr1",
            300,
            "A",
            "G",
            "PASS",
            "long_info_payload_initial_record",
            true,
            true,
            false,
        );
        let rec1_cap = rec1.capacity();
        mem_acc
            .insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 300,
                    af_4dp: 0.4000,
                    event: crate::output::vcf::SingleVcfEvent::Record(rec1),
                    all_alleles: None,
                },
            )
            .unwrap();
        assert_eq!(mem_acc.current_bytes, skip_unit_bytes + rec1_cap);

        // Equal AF and lower AF are no-ops on `current_bytes`
        for noop_af in [0.4000, 0.2000] {
            mem_acc
                .insert(
                    "chr1",
                    RawVcfCandidate {
                        start_pos: 300,
                        af_4dp: noop_af,
                        event: crate::output::vcf::SingleVcfEvent::Skip,
                        all_alleles: None,
                    },
                )
                .unwrap();
            assert_eq!(mem_acc.current_bytes, skip_unit_bytes + rec1_cap);
        }

        // Higher-AF `Skip` shrinks `current_bytes` by `rec1_cap`
        mem_acc
            .insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 300,
                    af_4dp: 0.6000,
                    event: crate::output::vcf::SingleVcfEvent::Skip,
                    all_alleles: None,
                },
            )
            .unwrap();
        assert_eq!(mem_acc.current_bytes, skip_unit_bytes);

        // Even-higher-AF `Record` grows `current_bytes` by `rec2_cap`
        let rec2 = mk_test_single_vcf_rec(
            "chr1",
            300,
            "A",
            "T",
            "PASS",
            "even_longer_info_payload_replacement_record_after_skip",
            true,
            true,
            false,
        );
        let rec2_cap = rec2.capacity();
        mem_acc
            .insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 300,
                    af_4dp: 0.9000,
                    event: crate::output::vcf::SingleVcfEvent::Record(rec2),
                    all_alleles: None,
                },
            )
            .unwrap();
        assert_eq!(mem_acc.current_bytes, skip_unit_bytes + rec2_cap);
    }

    fn check_somatic_candidate_spill_and_winner_suppression() {
        // 1. Position-winner suppression when highest-AF winner is `SingleVcfEvent::Skip`
        //    (`var2vcf_valid.pl:135-205` — `--pass-only` and `--min-splitreads` run AFTER `$tmp[0]`)
        let mut raw_acc: SpillableVcfAccumulator<RawVcfCandidate> =
            SpillableVcfAccumulator::with_limits(50, 2);
        raw_acc
            .insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 200,
                    af_4dp: 0.8000,
                    event: crate::output::vcf::SingleVcfEvent::Skip,
                    all_alleles: None,
                },
            )
            .unwrap();
        raw_acc
            .insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 200,
                    af_4dp: 0.3000,
                    event: crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                        "chr1",
                        200,
                        "A",
                        "G",
                        "PASS",
                        "lower_af_pass",
                        true,
                        true,
                        false,
                    )),
                    all_alleles: None,
                },
            )
            .unwrap();
        raw_acc
            .insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 250,
                    af_4dp: 0.2000,
                    event: crate::output::vcf::SingleVcfEvent::Skip,
                    all_alleles: None,
                },
            )
            .unwrap();
        raw_acc
            .insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 250,
                    af_4dp: 0.9000,
                    event: crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                        "chr1",
                        250,
                        "C",
                        "T",
                        "PASS",
                        "higher_af_pass",
                        true,
                        true,
                        false,
                    )),
                    all_alleles: None,
                },
            )
            .unwrap();
        let mut raw_emitted = Vec::new();
        raw_acc
            .emit_all(|_chr, cand| {
                if let crate::output::vcf::SingleVcfEvent::Record(rec) = cand.event {
                    raw_emitted.push(rec.as_str().to_string());
                }
                Ok(())
            })
            .unwrap();
        assert_eq!(
            raw_emitted,
            vec!["chr1\t250\t.\tC\tT\t35\tPASS\thigher_af_pass\tGT\t0/1".to_string()],
            "filtered higher-AF Skip tombstone at 200 must suppress lower-AF PASS candidate across spill runs"
        );

        // 2. Single-buffer `SomaticVcfCandidate` u64-offset spill round-trip + k-way merge
        let cfg = crate::config::Config::default();
        let mk_som = |pos: i32, af: f64, alt: &str| -> SomaticVcfCandidate {
            let mut v = crate::variations::Variant::new();
            v.ref_allele = "A".to_string();
            v.var_allele = alt.to_string();
            v.start_pos = pos;
            v.end_pos = pos;
            v.total_pos_cov = 50;
            v.pos_coverage = (50.0 * af).round() as i32;
            v.ref_fwd_cov = 20;
            v.ref_rev_cov = 20;
            v.fwd = 5;
            v.rev = 5;
            v.frequency = af;
            v.mean_position = 25.0;
            v.pstd = true;
            v.mean_quality = 35.0;
            v.qstd = true;
            v.mean_mapping_quality = 60.0;
            v.hq_lq_ratio = 2.0;
            v.var_type = "SNV".to_string();
            let sv = crate::postprocess::somatic::SomaticVariant {
                variant1: v,
                variant2: None,
                status: "StrongSomatic".to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: false,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            };
            SomaticVcfCandidate {
                start_pos: pos,
                af_4dp: crate::types::round_half_even(af, 4),
                record: Some(crate::output::vcf::format_paired_vcf_record(
                    &sv, "chr1", &cfg,
                )),
                all_alleles: None,
            }
        };

        let mut som_acc: SpillableVcfAccumulator<SomaticVcfCandidate> =
            SpillableVcfAccumulator::with_limits(128, 2);
        som_acc.insert("chr1", mk_som(100, 0.40, "G")).unwrap();
        som_acc.insert("chr1", mk_som(100, 0.70, "T")).unwrap();
        som_acc
            .insert(
                "chr1",
                SomaticVcfCandidate {
                    start_pos: 150,
                    af_4dp: 0.9000,
                    record: None,
                    all_alleles: None,
                },
            )
            .unwrap();
        som_acc.insert("chr1", mk_som(150, 0.30, "C")).unwrap();

        let mut som_lines = Vec::new();
        som_acc
            .emit_all(|_chr, cand| {
                if let Some(rec) = cand.record {
                    assert_eq!(rec.filter_str(), "PASS");
                    som_lines.push(rec.as_str().to_string());
                }
                Ok(())
            })
            .unwrap();
        assert_eq!(som_lines.len(), 1);
        assert!(som_lines[0].starts_with("chr1\t100\t.\tA\tT\t"));

        // 3. Corrupt `u64` filter spans, oversized/truncated string lengths, and corrupt boolean bytes
        //    in `SomaticVcfCandidate::read_from` / `RawVcfCandidate::read_from` fail cleanly with zero panic
        for (bad_start, bad_end) in [(10u64, 5u64), (0u64, 9999u64), (u64::MAX, u64::MAX)] {
            let mut corrupt = Vec::new();
            write_spill_i32(&mut corrupt, 100).unwrap();
            write_spill_f64(&mut corrupt, 0.5).unwrap();
            write_spill_u8(&mut corrupt, 1).unwrap();
            write_spill_str(
                &mut corrupt,
                "chr1\t100\t.\tA\tG\t35\tPASS\tSTATUS=Somatic\tGT\t0/1\t0/0",
            )
            .unwrap();
            write_spill_u64(&mut corrupt, bad_start).unwrap();
            write_spill_u64(&mut corrupt, bad_end).unwrap();
            write_spill_i32(&mut corrupt, 100).unwrap();
            write_spill_u8(&mut corrupt, 1).unwrap();
            write_spill_u8(&mut corrupt, 1).unwrap();
            write_spill_u8(&mut corrupt, 0).unwrap();
            write_spill_u8(&mut corrupt, 0).unwrap();
            write_spill_u8(&mut corrupt, 0).unwrap();
            let err = SomaticVcfCandidate::read_from(&mut corrupt.as_slice())
                .expect_err("corrupt filter span must fail SomaticVcfCandidate::read_from");
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        }

        for bad_bool_slot in 0..4 {
            let mut corrupt = Vec::new();
            let valid_som_line = "chr1\t100\t.\tA\tG\t35\tPASS\tSTATUS=Somatic\tGT\t0/1\t0/0";
            let fs = 18u64;
            let fe = 22u64;
            write_spill_i32(&mut corrupt, 100).unwrap();
            write_spill_f64(&mut corrupt, 0.5).unwrap();
            write_spill_u8(&mut corrupt, 1).unwrap();
            write_spill_str(&mut corrupt, valid_som_line).unwrap();
            write_spill_u64(&mut corrupt, fs).unwrap();
            write_spill_u64(&mut corrupt, fe).unwrap();
            write_spill_i32(&mut corrupt, 100).unwrap();
            for slot in 0..4 {
                write_spill_u8(&mut corrupt, if slot == bad_bool_slot { 2 } else { 1 }).unwrap();
            }
            let err = SomaticVcfCandidate::read_from(&mut corrupt.as_slice())
                .expect_err("corrupt boolean byte in SomaticVcfCandidate must fail");
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        }

        for (bad_len, expected_kind) in [
            (u64::MAX, std::io::ErrorKind::InvalidData),
            (1u64 << 40, std::io::ErrorKind::InvalidData),
            (1024u64 * 1024, std::io::ErrorKind::UnexpectedEof),
        ] {
            let mut corrupt_len = Vec::new();
            write_spill_i32(&mut corrupt_len, 100).unwrap();
            write_spill_f64(&mut corrupt_len, 0.5).unwrap();
            write_spill_u8(&mut corrupt_len, 1).unwrap();
            write_spill_u64(&mut corrupt_len, bad_len).unwrap();
            let err = SomaticVcfCandidate::read_from(&mut corrupt_len.as_slice())
                .expect_err("corrupt/truncated spill string length must fail without panic");
            assert_eq!(err.kind(), expected_kind);

            let mut corrupt_raw_len = Vec::new();
            write_spill_i32(&mut corrupt_raw_len, 100).unwrap();
            write_spill_f64(&mut corrupt_raw_len, 0.5).unwrap();
            write_spill_u8(&mut corrupt_raw_len, 3).unwrap();
            write_spill_u64(&mut corrupt_raw_len, bad_len).unwrap();
            let raw_err = RawVcfCandidate::read_from(&mut corrupt_raw_len.as_slice()).expect_err(
                "corrupt/truncated spill string length must fail RawVcfCandidate::read_from",
            );
            assert_eq!(raw_err.kind(), expected_kind);
        }

        let mut bad_bool = Vec::new();
        write_spill_i32(&mut bad_bool, 100).unwrap();
        write_spill_f64(&mut bad_bool, 0.5).unwrap();
        write_spill_u8(&mut bad_bool, 2).unwrap();
        assert_eq!(
            SomaticVcfCandidate::read_from(&mut bad_bool.as_slice())
                .expect_err("corrupt boolean byte must fail")
                .kind(),
            std::io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn test_raw_vcf_candidate_spill_roundtrip_all_variants_and_corrupt_rejection() {
        use crate::output::vcf::{SingleVcfEvent, SingleVcfRecord};

        let rec_pass_snv =
            mk_test_single_vcf_rec("chr1", 120, "A", "G", "PASS", "DP=50", true, true, false);
        let rec_amp_indel = mk_test_single_vcf_rec(
            "chr1",
            180,
            "AC",
            "A",
            "q22.5;AMPBIAS",
            "DP=40",
            false,
            false,
            true,
        );

        let items = [
            RawVcfCandidate {
                start_pos: 100,
                af_4dp: 0.8500,
                event: SingleVcfEvent::Skip,
                all_alleles: None,
            },
            RawVcfCandidate {
                start_pos: 110,
                af_4dp: 0.4500,
                event: SingleVcfEvent::AmpBiasSnvClusterProbe { start: 110 },
                all_alleles: None,
            },
            RawVcfCandidate {
                start_pos: 115,
                af_4dp: 0.6000,
                event: SingleVcfEvent::SvSplitreadFlush {
                    cluster_probe_start: Some(115),
                },
                all_alleles: None,
            },
            RawVcfCandidate {
                start_pos: 120,
                af_4dp: 0.5000,
                event: SingleVcfEvent::Record(rec_pass_snv),
                all_alleles: None,
            },
            RawVcfCandidate {
                start_pos: 180,
                af_4dp: 0.3500,
                event: SingleVcfEvent::Record(rec_amp_indel),
                all_alleles: None,
            },
        ];

        assert_eq!(
            items[0].approx_heap_bytes(),
            std::mem::size_of::<RawVcfCandidate>()
        );
        assert_eq!(
            items[1].approx_heap_bytes(),
            std::mem::size_of::<RawVcfCandidate>()
        );
        assert_eq!(
            items[2].approx_heap_bytes(),
            std::mem::size_of::<RawVcfCandidate>()
        );
        let SingleVcfEvent::Record(ref stored_rec) = items[3].event else {
            panic!("expected Record");
        };
        assert_eq!(
            items[3].approx_heap_bytes(),
            std::mem::size_of::<RawVcfCandidate>() + stored_rec.capacity()
        );

        let mut buf = Vec::new();
        for item in &items {
            item.write_to(&mut buf).unwrap();
        }
        let mut slice = buf.as_slice();
        for expected in &items {
            let decoded = RawVcfCandidate::read_from(&mut slice)
                .unwrap()
                .expect("expected decoded RawVcfCandidate");
            assert_eq!(decoded.start_pos, expected.start_pos);
            assert_eq!(decoded.af_4dp.to_bits(), expected.af_4dp.to_bits());
            assert_eq!(decoded.event, expected.event);
        }
        assert!(RawVcfCandidate::read_from(&mut slice).unwrap().is_none());

        // Reject unknown event tags (> 3)
        for bad_tag in [4u8, 7u8, 255u8] {
            let mut bad = Vec::new();
            write_spill_i32(&mut bad, 100).unwrap();
            write_spill_f64(&mut bad, 0.5).unwrap();
            write_spill_u8(&mut bad, bad_tag).unwrap();
            let err = RawVcfCandidate::read_from(&mut bad.as_slice())
                .expect_err("unknown SingleVcfEvent tag must fail");
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        }

        // Reject corrupt SingleVcfRecord filter spans and malformed 9-tab invariants
        let valid_line = "chr1\t120\t.\tA\tG\t35\tPASS\tDP=50\tGT\t0/1";
        let valid_fs = "chr1\t120\t.\tA\tG\t35\t".len() as u64;
        let valid_fe = valid_fs + 4;
        for (line, fs, fe) in [
            (valid_line, 25u64, 18u64),
            (valid_line, 0u64, 9999u64),
            (valid_line, u64::MAX, u64::MAX),
            (valid_line, valid_fs, valid_fs), // empty filter
            (valid_line, 5u64, 6u64),         // wrong column (< 6 preceding tabs)
            (
                "chr1\t120\t.\tA\tG\t35\tPASS\tDP=50\tGT",
                valid_fs,
                valid_fe,
            ), // 8 tabs instead of 9
            (
                "chr1\t120\t.\tA\tG\t35\tPASS\tDP=50\tGT\t0/1\textra",
                valid_fs,
                valid_fe,
            ), // 10 tabs instead of 9
            (
                "chr1\t120\t.\tA\tG\t35\tPA\nSS\tDP=50\tGT\t0/1",
                valid_fs,
                valid_fs + 5,
            ), // embedded newline
        ] {
            let mut corrupt = Vec::new();
            write_spill_i32(&mut corrupt, 120).unwrap();
            write_spill_f64(&mut corrupt, 0.5).unwrap();
            write_spill_u8(&mut corrupt, 3).unwrap();
            write_spill_str(&mut corrupt, line).unwrap();
            write_spill_u64(&mut corrupt, fs).unwrap();
            write_spill_u64(&mut corrupt, fe).unwrap();
            write_spill_i32(&mut corrupt, 120).unwrap();
            write_spill_u8(&mut corrupt, 1).unwrap();
            write_spill_u8(&mut corrupt, 1).unwrap();
            write_spill_u8(&mut corrupt, 0).unwrap();
            write_spill_u8(&mut corrupt, 0).unwrap();
            write_spill_u8(&mut corrupt, 0).unwrap();
            assert!(SingleVcfRecord::from_parts_checked(
                line.to_string(),
                usize::try_from(fs).unwrap_or(usize::MAX),
                usize::try_from(fe).unwrap_or(usize::MAX),
                120,
                true,
                true,
                false,
            )
            .is_none());
            let err = RawVcfCandidate::read_from(&mut corrupt.as_slice()).expect_err(
                "corrupt SingleVcfRecord span/line must fail RawVcfCandidate::read_from",
            );
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        }

        // Reject corrupt boolean bytes inside tag 3 (Record)
        for bad_bool_slot in 0..5 {
            let mut corrupt = Vec::new();
            write_spill_i32(&mut corrupt, 120).unwrap();
            write_spill_f64(&mut corrupt, 0.5).unwrap();
            write_spill_u8(&mut corrupt, 3).unwrap();
            write_spill_str(&mut corrupt, valid_line).unwrap();
            write_spill_u64(&mut corrupt, valid_fs).unwrap();
            write_spill_u64(&mut corrupt, valid_fe).unwrap();
            write_spill_i32(&mut corrupt, 120).unwrap();
            for slot in 0..5 {
                write_spill_u8(&mut corrupt, if slot == bad_bool_slot { 2 } else { 1 }).unwrap();
            }
            let err = RawVcfCandidate::read_from(&mut corrupt.as_slice())
                .expect_err("corrupt boolean byte in Record must fail");
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        }
    }

    #[test]
    fn test_forced_disk_spill_single_and_somatic_cluster_e2e() {
        use crate::output::vcf::SingleVcfEvent;
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
        use noodles::sam::alignment::record_buf::{Cigar, Data};
        use noodles::sam::alignment::RecordBuf;

        // Part 1: Direct low-budget SpillableVcfAccumulator + emit_single_vcf_accumulator
        // verifying all 4 SingleVcfEvent variants across disk spills and chromosome resets.
        {
            let mut acc: SpillableVcfAccumulator<RawVcfCandidate> =
                SpillableVcfAccumulator::with_limits(64, 2);
            // chr1:30 PASS SNV + chr1:36 AmpBiasSnvClusterProbe (clusters 30 to Cluster10bp; suppressed under pass_only!)
            acc.insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 30,
                    af_4dp: 0.5000,
                    event: SingleVcfEvent::Record(mk_test_single_vcf_rec(
                        "chr1", 30, "A", "G", "PASS", "DP=40", true, true, false,
                    )),
                    all_alleles: None,
                },
            )
            .unwrap();
            acc.insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 36,
                    af_4dp: 0.5000,
                    event: SingleVcfEvent::AmpBiasSnvClusterProbe { start: 36 },
                    all_alleles: None,
                },
            )
            .unwrap();
            // chr1:60 PASS SNV -> chr1:62 SvSplitreadFlush (flushes 60 as PASS!) -> chr1:65 PASS SNV (gets Cluster10bp against pvs=60!)
            acc.insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 60,
                    af_4dp: 0.5000,
                    event: SingleVcfEvent::Record(mk_test_single_vcf_rec(
                        "chr1", 60, "C", "T", "PASS", "DP=40", true, true, false,
                    )),
                    all_alleles: None,
                },
            )
            .unwrap();
            acc.insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 62,
                    af_4dp: 0.4000,
                    event: SingleVcfEvent::SvSplitreadFlush {
                        cluster_probe_start: None,
                    },
                    all_alleles: None,
                },
            )
            .unwrap();
            acc.insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 65,
                    af_4dp: 0.5000,
                    event: SingleVcfEvent::Record(mk_test_single_vcf_rec(
                        "chr1", 65, "G", "A", "PASS", "DP=40", true, true, false,
                    )),
                    all_alleles: None,
                },
            )
            .unwrap();
            // chr1:90 Skip tombstone at higher AF shadows lower-AF PASS SNV from overlapping tile
            acc.insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 90,
                    af_4dp: 0.3000,
                    event: SingleVcfEvent::Record(mk_test_single_vcf_rec(
                        "chr1", 90, "T", "C", "PASS", "DP=40", true, true, false,
                    )),
                    all_alleles: None,
                },
            )
            .unwrap();
            acc.insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 90,
                    af_4dp: 0.8000,
                    event: SingleVcfEvent::Skip,
                    all_alleles: None,
                },
            )
            .unwrap();
            // chr1:200 PASS SNV and chr2:203 PASS SNV — chromosome reset prevents cross-chr clustering
            acc.insert(
                "chr1",
                RawVcfCandidate {
                    start_pos: 200,
                    af_4dp: 0.5000,
                    event: SingleVcfEvent::Record(mk_test_single_vcf_rec(
                        "chr1", 200, "A", "C", "PASS", "DP=40", true, true, false,
                    )),
                    all_alleles: None,
                },
            )
            .unwrap();
            acc.insert(
                "chr2",
                RawVcfCandidate {
                    start_pos: 203,
                    af_4dp: 0.5000,
                    event: SingleVcfEvent::Record(mk_test_single_vcf_rec(
                        "chr2", 203, "G", "T", "PASS", "DP=40", true, true, false,
                    )),
                    all_alleles: None,
                },
            )
            .unwrap();

            assert!(
                acc.spilled_runs.get("chr1").map_or(0, Vec::len) >= 3,
                "expected disk spills on chr1"
            );

            let cfg = crate::config::Config {
                vcf_cluster_dist: Some(crate::config::VcfThreshold::new(10)),
                vcf_pass_only: true,
                ..Default::default()
            };
            let mut out = Vec::new();
            emit_single_vcf_accumulator(acc, &cfg, &mut out).unwrap();
            let text = String::from_utf8(out).unwrap();
            let keys: Vec<&str> = text
                .lines()
                .map(|l| {
                    let mut cols = l.split('\t');
                    let chr = cols.next().unwrap();
                    let pos = cols.next().unwrap();
                    let _ = (cols.next(), cols.next(), cols.next(), cols.next());
                    let filt = cols.next().unwrap();
                    assert_eq!(filt, "PASS");
                    match (chr, pos) {
                        ("chr1", "60") => "chr1:60",
                        ("chr1", "200") => "chr1:200",
                        ("chr2", "203") => "chr2:203",
                        other => panic!("unexpected emitted record: {other:?} in {l}"),
                    }
                })
                .collect();
            assert_eq!(keys, vec!["chr1:60", "chr1:200", "chr2:203"]);
        }

        // Part 2: Live `run_with_writer` across multi-tile boundary (tile_size = 50) with
        // forced disk spill (`TEST_VCF_SPILL_BYTES_OVERRIDE = Some(1)`) in Simple and Somatic modes.
        let dir = tempfile::TempDir::new().unwrap();
        let ref_len = 200usize;
        let motif = b"ACGTACGTAGCTAGCTTGCAACGT";
        let mut ref_bytes = Vec::with_capacity(ref_len);
        for i in 0..ref_len {
            ref_bytes.push(motif[i % motif.len()]);
        }
        ref_bytes[47] = b'A'; // pos 48 (Tile 1: 1..=50)
        ref_bytes[53] = b'C'; // pos 54 (Tile 2: 51..=100; 54 - 48 = 6 < 10)
        ref_bytes[139] = b'G'; // pos 140 (Tile 3: 101..=150; unclustered PASS)
        let fasta_path = dir.path().join("ref.fa");
        let fai_path = dir.path().join("ref.fa.fai");
        std::fs::write(
            &fasta_path,
            format!(">chr1\n{}\n", String::from_utf8(ref_bytes.clone()).unwrap()),
        )
        .unwrap();
        std::fs::write(&fai_path, format!("chr1\t{ref_len}\t6\t{ref_len}\t201\n")).unwrap();

        let mk_read = |name: &str, start_1: usize, seq: &[u8], rev: bool, nm: i32| -> RecordBuf {
            let flags = if rev {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let cigar: Cigar = [Op::new(Kind::Match, seq.len())].into_iter().collect();
            let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(nm))]
                .into_iter()
                .collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.to_vec().into())
                .set_quality_scores(vec![38u8; seq.len()].into())
                .set_data(data)
                .build()
        };

        let mut tumor_reads = Vec::new();
        let mut normal_reads = Vec::new();
        // Spanning 35..=74 (covers 48 and 54 across tile boundary 50|51)
        for idx in 0..20usize {
            let start_1 = 30 + (idx % 6); // vary start/position so pstd=1
            let mut seq = ref_bytes[(start_1 - 1)..(start_1 - 1 + 40)].to_vec();
            let rev = idx % 2 == 1;
            normal_reads.push(mk_read(&format!("n1_{idx}"), start_1, &seq, rev, 0));
            if idx < 10 {
                seq[48 - start_1] = b'T';
                seq[54 - start_1] = b'T';
                tumor_reads.push(mk_read(&format!("t1_alt_{idx}"), start_1, &seq, rev, 2));
            } else {
                tumor_reads.push(mk_read(&format!("t1_ref_{idx}"), start_1, &seq, rev, 0));
            }
        }
        // Spanning 125..=165 (covers unclustered pos 140)
        for idx in 0..20usize {
            let start_1 = 120 + (idx % 6);
            let mut seq = ref_bytes[(start_1 - 1)..(start_1 - 1 + 40)].to_vec();
            let rev = idx % 2 == 1;
            normal_reads.push(mk_read(&format!("n2_{idx}"), start_1, &seq, rev, 0));
            if idx < 10 {
                seq[140 - start_1] = b'T';
                tumor_reads.push(mk_read(&format!("t2_alt_{idx}"), start_1, &seq, rev, 1));
            } else {
                tumor_reads.push(mk_read(&format!("t2_ref_{idx}"), start_1, &seq, rev, 0));
            }
        }
        tumor_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        normal_reads.sort_by_key(|r| r.alignment_start().unwrap().get());

        let tumor_bam = dir.path().join("tumor.bam");
        let normal_bam = dir.path().join("normal.bam");
        write_test_bam(&tumor_bam, "chr1", ref_len, &tumor_reads);
        write_test_bam(&normal_bam, "chr1", ref_len, &normal_reads);

        struct ResetSpillGuard;
        impl Drop for ResetSpillGuard {
            fn drop(&mut self) {
                TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(None));
            }
        }
        let _guard = ResetSpillGuard;
        // 1-byte limit forces EVERY candidate (including Skip, AmpBiasSnvClusterProbe,
        // and SvSplitreadFlush) to spill to disk runs and merge via BinaryHeap.
        TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(Some(1)));

        // Simple mode: multi-tile + forced disk spill tags 48 & 54 with Cluster010bp (raw token), keeps 140 PASS
        let simple_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: tumor_bam.to_string_lossy().into_owned(),
            region: Some("chr1:1-180".to_string()),
            tile_size: Some(50),
            vcf_cluster_dist: Some(crate::config::VcfThreshold::with_raw(10, "010".to_string())),
            threads: 1,
            ..Default::default()
        };
        let mut simple_buf = Vec::new();
        run_with_writer(&simple_cfg, &mut simple_buf).unwrap();
        let simple_vcf = String::from_utf8(simple_buf).unwrap();
        assert!(simple_vcf.contains(
            r#"##FILTER=<ID=Cluster010bp,Description="Two variants are within 010 bp">"#
        ));
        let simple_filts: Vec<(String, String)> = simple_vcf
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let cols: Vec<&str> = l.split('\t').collect();
                (cols[1].to_string(), cols[6].to_string())
            })
            .collect();
        assert_eq!(
            simple_filts,
            vec![
                ("48".to_string(), "Cluster010bp".to_string()),
                ("54".to_string(), "Cluster010bp".to_string()),
                ("140".to_string(), "PASS".to_string()),
            ]
        );

        let mut simple_pass_cfg = simple_cfg.clone();
        simple_pass_cfg.vcf_pass_only = true;
        let mut simple_pass_buf = Vec::new();
        run_with_writer(&simple_pass_cfg, &mut simple_pass_buf).unwrap();
        let simple_pass_positions: Vec<String> = String::from_utf8(simple_pass_buf)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').nth(1).unwrap().to_string())
            .collect();
        assert_eq!(simple_pass_positions, vec!["140".to_string()]);

        // Amplicon mode + forced disk spill: AmpBiasSnvClusterProbe at 54 suppresses 48 under --pass-only
        let mut amp_reads = Vec::new();
        // Amplicon 1 (20..=70, len 51): supports SNVs at 48 and 54
        for idx in 0..10usize {
            let mut seq = ref_bytes[19..70].to_vec();
            let rev = idx % 2 == 1;
            if idx < 5 {
                seq[48 - 20] = b'T';
                seq[54 - 20] = b'T';
                amp_reads.push(mk_read(&format!("amp1_alt_{idx}"), 20, &seq, rev, 2));
            } else {
                amp_reads.push(mk_read(&format!("amp1_ref_{idx}"), 20, &seq, rev, 0));
            }
        }
        // Amplicon 2 (35..=85, len 51): supports SNV ONLY at 48 -> 54 has GDAMP=1;TLAMP=2 (AMPBIAS)
        for idx in 0..10usize {
            let mut seq = ref_bytes[34..85].to_vec();
            let rev = idx % 2 == 1;
            if idx < 5 {
                seq[48 - 35] = b'T';
                amp_reads.push(mk_read(&format!("amp2_alt_{idx}"), 35, &seq, rev, 1));
            } else {
                amp_reads.push(mk_read(&format!("amp2_ref_{idx}"), 35, &seq, rev, 0));
            }
        }
        // Amplicon 3 (120..=170, len 51): unclustered PASS SNV at 140
        for idx in 0..10usize {
            let mut seq = ref_bytes[119..170].to_vec();
            let rev = idx % 2 == 1;
            if idx < 5 {
                seq[140 - 120] = b'T';
                amp_reads.push(mk_read(&format!("amp3_alt_{idx}"), 120, &seq, rev, 1));
            } else {
                amp_reads.push(mk_read(&format!("amp3_ref_{idx}"), 120, &seq, rev, 0));
            }
        }
        amp_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        let amp_bam = dir.path().join("amp_spill.bam");
        write_test_bam(&amp_bam, "chr1", ref_len, &amp_reads);
        let amp_bed = dir.path().join("amp_spill.bed");
        std::fs::write(
            &amp_bed,
            "chr1\t19\t70\tG1\t0\t+\t30\t65\nchr1\t34\t85\tG1\t0\t+\t40\t75\nchr1\t119\t170\tG2\t0\t+\t125\t160\n",
        )
        .unwrap();
        let amp_pass_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: amp_bam.to_string_lossy().into_owned(),
            bed: Some(amp_bed.to_string_lossy().into_owned()),
            amplicon: Some("10:0.95".to_string()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 6,
            col_seg_end: 7,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            vcf_cluster_dist: Some(crate::config::VcfThreshold::new(10)),
            vcf_pass_only: true,
            threads: 1,
            ..Default::default()
        };
        let mut amp_pass_buf = Vec::new();
        run_with_writer(&amp_pass_cfg, &mut amp_pass_buf).unwrap();
        let amp_pass_positions: Vec<String> = String::from_utf8(amp_pass_buf)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').nth(1).unwrap().to_string())
            .collect();
        assert_eq!(amp_pass_positions, vec!["140".to_string()]);

        // SV splitread flush + forced disk spill across tiles: <DEL> at 51 (splitreads=0 < 1)
        // flushes pending SNV 48 as PASS before clustered SNV 56 arrives.
        let mut sv_reads = Vec::new();
        for idx in 0..20usize {
            let start_1 = 30 + (idx % 6);
            let rev = idx % 2 == 1;
            let flags = if rev {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            if idx < 8 {
                let mut seq = ref_bytes[(start_1 - 1)..(start_1 - 1 + 40)].to_vec();
                seq[48 - start_1] = b'T';
                seq[56 - start_1] = b'A';
                sv_reads.push(mk_read(&format!("sv_snv_{idx}"), start_1, &seq, rev, 2));
            } else if idx < 13 {
                // 2bp deletion of 52..=53 -> anchor at pos 51, becomes <DEL> under sv_min_len=2
                let left_len = 51 - start_1 + 1;
                let right_len = 40 - left_len;
                let mut seq = Vec::with_capacity(40);
                seq.extend_from_slice(&ref_bytes[(start_1 - 1)..51]);
                seq.extend_from_slice(&ref_bytes[53..(53 + right_len)]);
                let cigar: Cigar = [
                    Op::new(Kind::Match, left_len),
                    Op::new(Kind::Deletion, 2),
                    Op::new(Kind::Match, right_len),
                ]
                .into_iter()
                .collect();
                let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(2i32))]
                    .into_iter()
                    .collect();
                sv_reads.push(
                    RecordBuf::builder()
                        .set_name(format!("sv_del_{idx}"))
                        .set_flags(flags)
                        .set_reference_sequence_id(0)
                        .set_alignment_start(Position::try_from(start_1).unwrap())
                        .set_mapping_quality(
                            noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                        )
                        .set_cigar(cigar)
                        .set_sequence(seq.into())
                        .set_quality_scores(vec![38u8; 40].into())
                        .set_data(data)
                        .build(),
                );
            } else {
                let seq = ref_bytes[(start_1 - 1)..(start_1 - 1 + 40)].to_vec();
                sv_reads.push(mk_read(&format!("sv_ref_{idx}"), start_1, &seq, rev, 0));
            }
        }
        sv_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        let sv_bam = dir.path().join("sv_spill.bam");
        write_test_bam(&sv_bam, "chr1", ref_len, &sv_reads);
        let sv_flush_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: sv_bam.to_string_lossy().into_owned(),
            region: Some("chr1:1-100".to_string()),
            tile_size: Some(50),
            sv_min_len: 2,
            vcf_min_splitreads: 1,
            vcf_cluster_dist: Some(crate::config::VcfThreshold::new(10)),
            vcf_pass_only: true,
            threads: 1,
            ..Default::default()
        };
        let mut sv_flush_buf = Vec::new();
        run_with_writer(&sv_flush_cfg, &mut sv_flush_buf).unwrap();
        let sv_flush_positions: Vec<String> = String::from_utf8(sv_flush_buf)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').nth(1).unwrap().to_string())
            .collect();
        assert_eq!(sv_flush_positions, vec!["48".to_string()]);

        // Paired somatic mode: multi-tile + forced disk spill tags StrongSomatic SNVs 48 & 54 with Cluster010bp
        let somatic_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: format!(
                "{}|{}",
                tumor_bam.to_string_lossy(),
                normal_bam.to_string_lossy()
            ),
            region: Some("chr1:1-180".to_string()),
            tile_size: Some(50),
            vcf_cluster_dist: Some(crate::config::VcfThreshold::with_raw(10, "010".to_string())),
            threads: 1,
            ..Default::default()
        };
        let mut som_buf = Vec::new();
        run_with_writer(&somatic_cfg, &mut som_buf).unwrap();
        let som_vcf = String::from_utf8(som_buf).unwrap();
        assert!(som_vcf.contains(
            r#"##FILTER=<ID=Cluster010bp,Description="Two somatic variants are within 010 bp">"#
        ));
        let som_filts: Vec<(String, String)> = som_vcf
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let cols: Vec<&str> = l.split('\t').collect();
                (cols[1].to_string(), cols[6].to_string())
            })
            .collect();
        assert_eq!(
            som_filts,
            vec![
                ("48".to_string(), "Cluster010bp".to_string()),
                ("54".to_string(), "Cluster010bp".to_string()),
                ("140".to_string(), "PASS".to_string()),
            ]
        );
    }

    #[test]
    fn resolve_mode_truth_table() {
        // 16-row truth table over (splice, has_region, amplicon_effective, paired)
        for splice in [false, true] {
            for has_region in [false, true] {
                for amp in [false, true] {
                    for paired in [false, true] {
                        let expected = if splice {
                            CallingMode::Splicing
                        } else if has_region || !amp {
                            if paired {
                                CallingMode::Somatic
                            } else {
                                CallingMode::Simple
                            }
                        } else {
                            CallingMode::Amplicon
                        };
                        assert_eq!(
                            resolve_mode(splice, has_region, amp, paired),
                            expected,
                            "mismatch for (splice={splice}, has_region={has_region}, amp={amp}, paired={paired})"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn process_amplicon_region_seed_chain() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
        use noodles::sam::alignment::record_buf::{Cigar, Data};
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let fasta_path = dir.path().join("ref.fa");
        let fai_path = dir.path().join("ref.fa.fai");
        let ref_bases = "A".repeat(400);
        std::fs::write(&fasta_path, format!(">chr1\n{ref_bases}\n")).unwrap();
        std::fs::write(&fai_path, "chr1\t400\t6\t400\t401\n").unwrap();

        let bam_path = dir.path().join("amp.bam");
        let spliced_cigar: Cigar = [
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
            .set_name("r_amp_splice")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(10usize).unwrap())
            .set_mapping_quality(noodles::sam::alignment::record::MappingQuality::new(60).unwrap())
            .set_cigar(spliced_cigar)
            .set_sequence(vec![b'A'; 20].into())
            .set_quality_scores(vec![40u8; 20].into())
            .set_data(data)
            .build();
        write_test_bam(&bam_path, "chr1", 400, &[rec]);

        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 400usize);
        let cfg = crate::config::Config {
            bam: bam_path.to_string_lossy().into_owned(),
            reference: fasta_path.to_string_lossy().into_owned(),
            amplicon: Some("100:0.1".to_string()),
            emit_intermediate: true,
            ..Default::default()
        };
        let reg1 = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(10),
            end: crate::types::Pos1(49),
            gene: "G".to_string(),
            amplicon: Some(crate::regions::AmpliconInfo {
                insert_start: crate::types::Pos1(12),
                insert_end: crate::types::Pos1(47),
            }),
        };
        let reg2 = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(150),
            end: crate::types::Pos1(250),
            gene: "G".to_string(),
            amplicon: Some(crate::regions::AmpliconInfo {
                insert_start: crate::types::Pos1(160),
                insert_end: crate::types::Pos1(240),
            }),
        };

        let (_, splice1, _) = process_amplicon_region(
            &cfg.bam,
            &reg1,
            &cfg,
            &chr_lengths,
            0,
            rustc_hash::FxHashSet::default(),
        )
        .unwrap();
        assert!(splice1.contains("19-39"));

        let (_, splice2, _) =
            process_amplicon_region(&cfg.bam, &reg2, &cfg, &chr_lengths, 0, splice1).unwrap();
        assert!(
            splice2.contains("19-39"),
            "second amplicon segment in cluster must preserve splice junctions from first segment"
        );
    }

    #[test]
    fn pileup_sort_validation_uses_resolved_mode_and_flags() {
        use crate::types::VardictError;
        let micro_ref = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../fixtures/micro/micro.ref.fa"
        );
        let micro_bam = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../fixtures/micro/micro.bam"
        );
        let base = crate::config::Config {
            reference: micro_ref.to_string(),
            bam: micro_bam.to_string(),
            region: Some("chr1:1-50".to_string()),
            pileup: true,
            emit_intermediate: true,
            pileup_sort: true,
            ..Default::default()
        };
        let (_, mode, _) = resolve_effective_config(&base).expect("Simple pileup is valid");
        assert_eq!(mode, CallingMode::Simple);

        let err = resolve_effective_config(&crate::config::Config {
            pileup: false,
            ..base.clone()
        })
        .unwrap_err();
        assert!(
            matches!(err, VardictError::Parse(ref m) if m.contains("--pileup-sort requires -p"))
        );

        let err = resolve_effective_config(&crate::config::Config {
            emit_intermediate: false,
            ..base.clone()
        })
        .unwrap_err();
        assert!(
            matches!(err, VardictError::Parse(ref m) if m.contains("--pileup-sort requires --emit-intermediate"))
        );

        let err = resolve_effective_config(&crate::config::Config {
            splice: true,
            ..base.clone()
        })
        .unwrap_err();
        assert!(matches!(err, VardictError::Unsupported(ref m) if m.contains("--pileup-sort")));

        let paired = format!("{micro_bam}|{micro_bam}");
        let err = resolve_effective_config(&crate::config::Config {
            bam: paired,
            ..base.clone()
        })
        .unwrap_err();
        assert!(matches!(err, VardictError::Unsupported(ref m) if m.contains("--pileup-sort")));

        // 8-column amplicon BED auto-detected at :6243 must be seen by the check.
        let dir = tempfile::TempDir::new().unwrap();
        let amp8 = dir.path().join("amp8.bed");
        std::fs::write(&amp8, "chr1\t100\t200\tG1\t0\t+\t120\t180\n").unwrap();
        let err = resolve_effective_config(&crate::config::Config {
            region: None,
            bed: Some(amp8.to_string_lossy().into_owned()),
            ..base.clone()
        })
        .unwrap_err();
        assert!(matches!(err, VardictError::Unsupported(ref m) if m.contains("--pileup-sort")));

        // -a + -R resolves to Simple (amplicon cleared at :6230): must NOT be rejected.
        let (_, mode, _) = resolve_effective_config(&crate::config::Config {
            amplicon: Some("10:0.95".to_string()),
            ..base.clone()
        })
        .expect("-a with -R is Simple mode");
        assert_eq!(mode, CallingMode::Simple);
    }

    #[test]
    fn resolve_effective_config_allows_sv_local_and_rejects_graph_and_full() {
        use crate::config::{SvMode, COMPAT_OFF, COMPAT_V1_3};

        let dir = tempfile::TempDir::new().unwrap();
        let amp8_bed = dir.path().join("amp8.bed");
        std::fs::write(
            &amp8_bed,
            "chr7\t55259400\t55259600\tEGFR\t0\t+\t55259420\t55259580\n",
        )
        .unwrap();

        let base_local = crate::config::Config {
            reference: "hg19.fa".to_string(),
            bam: "L861Q.bam".to_string(),
            region: Some("chr7:55259400-55259600".to_string()),
            compat: COMPAT_OFF,
            sv_mode: SvMode::Local,
            ..Default::default()
        };

        // 1. SvMode::Local passes resolve_effective_config across Simple, Somatic,
        //    8-column auto-detected Amplicon, explicit -a Amplicon, and --emit-intermediate.
        let (eff_simple, mode_simple, _) =
            resolve_effective_config(&base_local).expect("Simple --sv=local must resolve");
        assert_eq!(mode_simple, CallingMode::Simple);
        assert_eq!(eff_simple.sv_mode, SvMode::Local);

        let (eff_somatic, mode_somatic, _) = resolve_effective_config(&crate::config::Config {
            bam: "tumor.bam|normal.bam".to_string(),
            ..base_local.clone()
        })
        .expect("Somatic --sv=local must resolve");
        assert_eq!(mode_somatic, CallingMode::Somatic);
        assert_eq!(eff_somatic.sv_mode, SvMode::Local);

        let (eff_amp8, mode_amp8, _) = resolve_effective_config(&crate::config::Config {
            region: None,
            bed: Some(amp8_bed.to_string_lossy().into_owned()),
            ..base_local.clone()
        })
        .expect("8-column amplicon BED --sv=local must resolve");
        assert_eq!(mode_amp8, CallingMode::Amplicon);
        assert_eq!(eff_amp8.sv_mode, SvMode::Local);

        let (eff_inter, mode_inter, _) = resolve_effective_config(&crate::config::Config {
            emit_intermediate: true,
            ..base_local.clone()
        })
        .expect("--emit-intermediate --sv=local must resolve");
        assert_eq!(mode_inter, CallingMode::Simple);
        assert!(eff_inter.emit_intermediate);
        assert_eq!(eff_inter.sv_mode, SvMode::Local);

        // 2. SvMode::Graph and SvMode::Full now resolve in Simple & Somatic VCF modes, while
        //    8-column amplicon BED and --emit-intermediate still fail fast cleanly.
        for (mode, label) in [(SvMode::Graph, "graph"), (SvMode::Full, "full")] {
            let (eff_s, m_s, _) = resolve_effective_config(&crate::config::Config {
                sv_mode: mode,
                ..base_local.clone()
            })
            .expect("Simple VCF --sv=graph|full must resolve");
            assert_eq!(m_s, CallingMode::Simple);
            assert_eq!(eff_s.sv_mode, mode);

            let (eff_som, m_som, _) = resolve_effective_config(&crate::config::Config {
                sv_mode: mode,
                bam: "tumor.bam|normal.bam".to_string(),
                ..base_local.clone()
            })
            .expect("Somatic VCF --sv=graph|full must resolve");
            assert_eq!(m_som, CallingMode::Somatic);
            assert_eq!(eff_som.sv_mode, mode);

            for (bad_cfg, exp_sub) in [
                (
                    crate::config::Config {
                        region: None,
                        bed: Some(amp8_bed.to_string_lossy().into_owned()),
                        sv_mode: mode,
                        ..base_local.clone()
                    },
                    "not supported in amplicon mode",
                ),
                (
                    crate::config::Config {
                        emit_intermediate: true,
                        sv_mode: mode,
                        ..base_local.clone()
                    },
                    "--emit-intermediate",
                ),
            ] {
                let err = resolve_effective_config(&bad_cfg)
                    .expect_err(&format!("--sv={label} invalid mode must fail fast"));
                match err {
                    VardictError::Unsupported(msg) => {
                        assert!(
                            msg.contains(&format!("--sv={label}")) && msg.contains(exp_sub),
                            "expected '{exp_sub}' for --sv={label}, got: {msg}"
                        );
                    }
                    other => {
                        panic!("expected VardictError::Unsupported for --sv={label}, got {other:?}")
                    }
                }
            }
        }

        // 3. Specific compatibility guard still fires on SvMode::Local when compat != COMPAT_OFF.
        let err_v13 = resolve_effective_config(&crate::config::Config {
            compat: COMPAT_V1_3,
            ..base_local.clone()
        })
        .expect_err("compat=v1.3 + --sv=local must fail");
        assert!(
            matches!(err_v13, VardictError::Unsupported(ref m) if m.contains("requires --compat=off"))
        );

        // 4. align_local_sv_tile_bounds snaps split-tile bounds outward to parent 1024-bp grid
        //    padded by DEFAULT_WINDOW_HALO_BP (128 bp) while preserving parent grid alignment.
        assert_eq!(
            align_local_sv_tile_bounds(
                crate::types::Pos1(97_001),
                crate::types::Pos1(200_000),
                Some(crate::types::Pos1(1)),
                Some(crate::types::Pos1(200_000)),
            ),
            (crate::types::Pos1(95_233), crate::types::Pos1(200_000))
        );
        assert_eq!(
            align_local_sv_tile_bounds(
                crate::types::Pos1(1),
                crate::types::Pos1(103_000),
                Some(crate::types::Pos1(1)),
                Some(crate::types::Pos1(200_000)),
            ),
            (crate::types::Pos1(1), crate::types::Pos1(103_552))
        );

        // 5. resolve_effective_config rejects --tile-size exceeding MAX_LOGICAL_WINDOWS capacity
        //    upfront when sv_mode.is_new_engine() (while leaving Legacy/Off untouched up to MAX_TILE_SIZE).
        let max_local_ts = crate::sv_collect::MAX_LOGICAL_WINDOWS
            * crate::sv_collect::DEFAULT_WINDOW_SIZE_BP
            - 2 * base_local.tile_halo_bp()
            - crate::sv_collect::DEFAULT_WINDOW_SIZE_BP;
        assert!(
            resolve_effective_config(&crate::config::Config {
                tile_size: Some(max_local_ts),
                ..base_local.clone()
            })
            .is_ok(),
            "exact max_local_ts ({max_local_ts}) must resolve"
        );
        let err_ts = resolve_effective_config(&crate::config::Config {
            tile_size: Some(max_local_ts + 1),
            ..base_local.clone()
        })
        .expect_err("max_local_ts + 1 must fail in resolve_effective_config");
        assert!(matches!(err_ts, VardictError::Parse(ref m) if m.contains("--tile-size")));

        assert!(
            resolve_effective_config(&crate::config::Config {
                sv_mode: SvMode::Off,
                tile_size: Some(50_000_000),
                ..base_local
            })
            .is_ok(),
            "--sv=off must keep accepting --tile-size up to MAX_TILE_SIZE"
        );
    }

    #[test]
    fn resolve_effective_config_splicing_amplicon_and_zero_based() {
        let dir = tempfile::TempDir::new().unwrap();
        let amp8_bed = dir.path().join("amp8.bed");
        std::fs::write(&amp8_bed, "chr1\t100\t200\tG1\t0\t+\t120\t180\n").unwrap();
        let amp9_bed = dir.path().join("amp9.bed");
        std::fs::write(&amp9_bed, "chr1\t100\t200\tG1\t0\t+\t120\t180\textra\n").unwrap();

        // 1. Splicing mode with -R and paired BAM resolves sample to first sample even without --emit-intermediate
        let splice_cfg = crate::config::Config {
            bam: "tumor.bam|normal.bam".to_string(),
            sample: "TUMOR|NORMAL".to_string(),
            sample_explicit: true,
            region: Some("chr1:100-200".to_string()),
            splice: true,
            emit_intermediate: false,
            ..Default::default()
        };
        let (eff_splice, mode_splice, pre_splice) = resolve_effective_config(&splice_cfg).unwrap();
        assert_eq!(mode_splice, CallingMode::Splicing);
        assert_eq!(eff_splice.sample, "TUMOR");
        assert_eq!(eff_splice.bam, "tumor.bam");
        assert!(pre_splice.is_none());

        // 2. Explicit -a on a 9-column BED preserves amplicon parameters without pre-reading BED
        let amp9_cfg = crate::config::Config {
            bam: "a.bam".to_string(),
            bed: Some(amp9_bed.to_string_lossy().into_owned()),
            amplicon: Some("15:0.90".to_string()),
            ..Default::default()
        };
        let (eff_amp9, mode_amp9, pre_amp9) = resolve_effective_config(&amp9_cfg).unwrap();
        assert_eq!(mode_amp9, CallingMode::Amplicon);
        assert_eq!(eff_amp9.amplicon.as_deref(), Some("15:0.90"));
        assert!(pre_amp9.is_none());

        // 2b. Malformed -a is rejected by the engine itself (not only by the CLI), so direct
        //     `vardictrust_core::run` callers never silently fall back to 10:0.95.
        for bad in ["abc", "", "10", "10:", " 10:0.5"] {
            let bad_cfg = crate::config::Config {
                bam: "a.bam".to_string(),
                amplicon: Some(bad.to_string()),
                ..Default::default()
            };
            assert!(
                matches!(
                    resolve_effective_config(&bad_cfg),
                    Err(crate::types::VardictError::Parse(_))
                ),
                "-a {bad:?} must fail with VardictError::Parse"
            );
        }

        // 3. 8-column amplicon BED auto-detects even when -c 1 (column_for_chromosome) is set,
        //    preserves explicit -z 0 (`zero_based_defined = true, zero_based = false`), streams
        //    regular seekable files without `Vec<String>` slurp (`WF-4`: `pre_amp8_z0.is_none()`),
        //    and single-pass buffers non-regular pipe/FD streams (`Some(len == 1)`).
        let amp8_z0_cfg = crate::config::Config {
            bam: "a.bam".to_string(),
            bed: Some(amp8_bed.to_string_lossy().into_owned()),
            column_for_chromosome: Some(0),
            zero_based: false,
            zero_based_defined: true,
            ..Default::default()
        };
        let (eff_amp8_z0, mode_amp8_z0, pre_amp8_z0) =
            resolve_effective_config(&amp8_z0_cfg).unwrap();
        assert_eq!(mode_amp8_z0, CallingMode::Amplicon);
        assert_eq!(eff_amp8_z0.amplicon.as_deref(), Some("10:0.95"));
        assert!(
            pre_amp8_z0.is_none(),
            "regular BED file must stream in O(1) line memory without preloading Vec<String>"
        );
        assert!(
            !eff_amp8_z0.zero_based,
            "explicit -z 0 must not be overwritten by amplicon auto-detect"
        );
        #[cfg(target_os = "linux")]
        {
            use std::io::Write as _;
            use std::os::fd::AsRawFd as _;
            let (pipe_r, mut pipe_w) = std::io::pipe().unwrap();
            pipe_w
                .write_all(&std::fs::read(&amp8_bed).unwrap())
                .unwrap();
            drop(pipe_w);
            let fifo_cfg = crate::config::Config {
                bam: "a.bam".to_string(),
                bed: Some(format!("/proc/self/fd/{}", pipe_r.as_raw_fd())),
                ..Default::default()
            };
            let (eff_fifo, mode_fifo, pre_fifo) = resolve_effective_config(&fifo_cfg).unwrap();
            assert_eq!(mode_fifo, CallingMode::Amplicon);
            assert_eq!(eff_fifo.amplicon.as_deref(), Some("10:0.95"));
            assert_eq!(
                pre_fifo.as_ref().map(Vec::len),
                Some(1),
                "non-regular pipe/FD BED stream must be preloaded in a single pass"
            );
            drop(pipe_r);
        }

        assert!(is_os_fd_alias_path(Path::new("/dev/stdout")));
        assert!(is_os_fd_alias_path(Path::new("/dev/stderr")));
        assert!(is_os_fd_alias_path(Path::new("/dev/fd/3")));
        assert!(is_os_fd_alias_path(Path::new("/proc/self/fd/2")));
        assert!(!is_os_fd_alias_path(Path::new("/dev/null")));
        #[cfg(unix)]
        {
            let sym_stdout = dir.path().join("sym_stdout.vcf");
            std::os::unix::fs::symlink("/dev/stdout", &sym_stdout).unwrap();
            assert!(targets_os_fd_alias(&sym_stdout));
            assert_eq!(
                classify_target_os_fd_alias(&sym_stdout),
                Some(OsFdAliasKind::SelfStdout)
            );
        }

        check_resolve_effective_config_vcf_flag_guards();
    }

    fn check_resolve_effective_config_vcf_flag_guards() {
        for bad_pval in [f64::NAN, -0.01, f64::INFINITY, f64::NEG_INFINITY] {
            let cfg = crate::config::Config {
                bam: "a.bam".to_string(),
                region: Some("chr1:1-10".to_string()),
                vcf_pval: bad_pval,
                ..Default::default()
            };
            let err = resolve_effective_config(&cfg)
                .expect_err(&format!("expected Parse error for vcf_pval={bad_pval}"));
            assert!(matches!(err, VardictError::Parse(_)));
        }

        let neg_split_cfg = crate::config::Config {
            bam: "a.bam".to_string(),
            region: Some("chr1:1-10".to_string()),
            vcf_min_splitreads: -1,
            ..Default::default()
        };
        let split_err = resolve_effective_config(&neg_split_cfg)
            .expect_err("expected Parse error for vcf_min_splitreads = -1");
        assert!(matches!(split_err, VardictError::Parse(_)));

        let neg_zero_cfg = crate::config::Config {
            bam: "a.bam".to_string(),
            region: Some("chr1:1-10".to_string()),
            vcf_pval: -0.0,
            vcf_pval_raw: Some("-0.0".to_string()),
            vcf_min_splitreads: 0,
            ..Default::default()
        };
        let (eff_zero, _, _) = resolve_effective_config(&neg_zero_cfg).unwrap();
        assert_eq!(eff_zero.vcf_pval, 0.0);
        assert!(eff_zero.vcf_pval.is_sign_positive());
        assert_eq!(eff_zero.vcf_pval_raw.as_deref(), Some("0.0"));
        assert_eq!(eff_zero.vcf_min_splitreads, 0);

        // Programmatic `vcf_pval_raw` syntax, header-injection, underflow, and bit-agreement guards
        for (pval, bad_raw) in [
            (0.05, "0.01"),        // disagrees with vcf_pval = 0.05
            (0.05, "0.05\n##bad"), // header injection / invalid float
            (0.05, " 0.05"),       // untrimmed leading whitespace
            (0.05, "0.05\n"),      // untrimmed trailing newline
            (0.0, ""),             // empty
            (0.0, "-"),            // lone sign
            (0.0, "-1e-400"),      // negative non-zero mantissa underflowing to -0.0
            (0.05, "NaN"),         // non-finite raw
            (0.05, "inf"),         // infinite raw
        ] {
            let bad_raw_cfg = crate::config::Config {
                bam: "a.bam".to_string(),
                region: Some("chr1:1-10".to_string()),
                vcf_pval: pval,
                vcf_pval_raw: Some(bad_raw.to_string()),
                ..Default::default()
            };
            let raw_err = resolve_effective_config(&bad_raw_cfg).expect_err(&format!(
                "expected Parse error for (vcf_pval={pval}, vcf_pval_raw={bad_raw:?})"
            ));
            assert!(matches!(raw_err, VardictError::Parse(_)));
        }

        // Valid matching `vcf_pval = 1e-5` + `vcf_pval_raw = Some("1e-5")` succeeds and preserves raw
        let sci_cfg = crate::config::Config {
            bam: "a.bam".to_string(),
            region: Some("chr1:1-10".to_string()),
            vcf_pval: 1e-5,
            vcf_pval_raw: Some("1e-5".to_string()),
            ..Default::default()
        };
        let (eff_sci, _, _) = resolve_effective_config(&sci_cfg).unwrap();
        assert_eq!(eff_sci.vcf_pval.to_bits(), 1e-5_f64.to_bits());
        assert_eq!(eff_sci.vcf_pval_raw.as_deref(), Some("1e-5"));

        // Programmatic `validate_vcf_thresholds` guard for all new `vcf_*` override fields
        for mut bad_vcf_cfg in [
            crate::config::Config {
                vcf_af: Some(crate::config::VcfThreshold::new(-0.01)),
                ..sci_cfg.clone()
            },
            crate::config::Config {
                vcf_min_depth: Some(crate::config::VcfThreshold::new(-1)),
                ..sci_cfg.clone()
            },
            crate::config::Config {
                vcf_cluster_dist: Some(crate::config::VcfThreshold::new(-2)),
                ..sci_cfg.clone()
            },
            crate::config::Config {
                vcf_min_vd: Some(crate::config::VcfThreshold::with_raw(2, "99".to_string())),
                ..sci_cfg.clone()
            },
            crate::config::Config {
                vcf_gt_freq: Some(1.01),
                ..sci_cfg.clone()
            },
        ] {
            bad_vcf_cfg.vcf_pval_raw = None;
            assert!(matches!(
                resolve_effective_config(&bad_vcf_cfg).unwrap_err(),
                VardictError::Parse(_)
            ));
        }
    }

    #[test]
    fn test_split_var_deduper_ownership_multiplicity_and_retention_window() {
        let mk_row = |pos: i32, r: &str, v: &str, line: &str| SplitVarRow {
            id: SplitVarIdentity {
                origin_pos: pos,
                start_pos: pos,
                end_pos: pos,
                ref_allele: r.to_string(),
                var_allele: v.to_string(),
                null_record: false,
                companion_kind: 0,
            },
            is_sv: false,
            payload: line.to_string(),
        };

        let mut deduper: SplitVarDeduper<String> = SplitVarDeduper::default();
        let mut emitted = Vec::new();

        // 1) Cross-tile ownership resolution when tile-local depth/AF/status/debug differ:
        //    Parent region [1, 200_000] split into Tile 1 [1, 100_000] and Tile 2 [100_001, 200_000].
        //    - Pos 99_995 A>G is owned by Tile 1; Tile 2 also produces a lookbehind copy with
        //      different depth/AF ("dp=12" vs "dp=50") -> Tile 1's owned copy wins.
        //    - Pos 99_995 A>T (distinct allele at same position) in Tile 1 is also preserved.
        //    - Pos 100_005 C>T is owned by Tile 2; Tile 1 produces a lookahead copy ("dp=8")
        //      and Tile 2 produces its owned copy ("dp=60") -> Tile 2's owned copy wins.
        //    - Pos 100_010 G>A is produced ONLY by Tile 1 (e.g. shifted variant) -> flushed
        //      when Tile 2 arrives without it, so it is never lost.
        deduper
            .accept_tile(
                vec![
                    mk_row(99_995, "A", "G", "pos99995_A_G_owner_tile1_dp50"),
                    mk_row(99_995, "A", "T", "pos99995_A_T_owner_tile1_dp40"),
                    mk_row(100_005, "C", "T", "pos100005_C_T_nonowner_tile1_dp8"),
                    mk_row(100_010, "G", "A", "pos100010_G_A_only_tile1_dp30"),
                ],
                true,
                p(1),
                p(100_000),
                p(1),
                p(200_000),
                |l| {
                    emitted.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();

        deduper
            .accept_tile(
                vec![
                    mk_row(99_995, "A", "G", "pos99995_A_G_nonowner_tile2_dp12"),
                    mk_row(100_005, "C", "T", "pos100005_C_T_owner_tile2_dp60"),
                ],
                true,
                p(100_001),
                p(200_000),
                p(1),
                p(200_000),
                |l| {
                    emitted.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();

        assert_eq!(
            emitted,
            vec![
                "pos99995_A_G_owner_tile1_dp50",
                "pos99995_A_T_owner_tile1_dp40",
                "pos100010_G_A_only_tile1_dp30",
                "pos100005_C_T_owner_tile2_dp60",
            ]
        );

        // 2) Within-tile multiplicity and `-p` shifted-singleton position-0 companion rows:
        //    Two shifted singletons without `ref_variant` in the same tile (at pos 100 and pos 200)
        //    each emit [null_record(pos), Variant::new()(0..0), shifted_vref]. Both pos-0 companion
        //    rows must be preserved within the tile, and a third shifted singleton at pos 150_000
        //    in Tile 2 must also preserve its pos-0 companion row, while a cross-tile repeat of
        //    the pos 100 shifted singleton in Tile 2 is suppressed as a unit.
        let mk_shifted_triple = |origin: i32, shifted: i32, r: &str, v: &str| {
            let mut n = crate::variations::Variant::new();
            n.start_pos = origin;
            n.end_pos = origin;
            n.null_record = true;
            let z = crate::variations::Variant::new();
            let mut s = crate::variations::Variant::new();
            s.start_pos = shifted;
            s.end_pos = shifted;
            s.ref_allele = r.to_string();
            s.var_allele = v.to_string();
            vec![n, z, s]
        };

        let mut tile1_vars = mk_shifted_triple(100, 102, "A", "C");
        tile1_vars.extend(mk_shifted_triple(200, 203, "G", "T"));
        let tile1_ids = build_simple_split_var_identities(&tile1_vars, true);
        assert_eq!(tile1_ids.len(), 6);
        assert_ne!(
            tile1_ids[1], tile1_ids[4],
            "distinct shifted singletons must have distinct pos-0 companion identities"
        );
        let tile1_rows: Vec<SplitVarRow> = tile1_ids
            .into_iter()
            .enumerate()
            .map(|(i, id)| SplitVarRow {
                id,
                is_sv: false,
                payload: format!("t1_row_{i}"),
            })
            .collect();

        // Tile 2 repeats the (100 -> 102 A>C) triple from Tile 1, plus a new (150_000 -> 150_002 C>A) triple.
        let mut tile2_vars = mk_shifted_triple(100, 102, "A", "C");
        tile2_vars.extend(mk_shifted_triple(150_000, 150_002, "C", "A"));
        let tile2_ids = build_simple_split_var_identities(&tile2_vars, true);
        let tile2_rows: Vec<SplitVarRow> = tile2_ids
            .into_iter()
            .enumerate()
            .map(|(i, id)| SplitVarRow {
                id,
                is_sv: false,
                payload: format!("t2_row_{i}"),
            })
            .collect();

        emitted.clear();
        deduper
            .accept_tile(tile1_rows, true, p(1), p(100_000), p(1), p(200_000), |l| {
                emitted.push(l.to_string());
                Ok(())
            })
            .unwrap();
        deduper
            .accept_tile(
                tile2_rows,
                true,
                p(100_001),
                p(200_000),
                p(1),
                p(200_000),
                |l| {
                    emitted.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(
            emitted,
            vec![
                "t1_row_0", "t1_row_1", "t1_row_2", "t1_row_3", "t1_row_4", "t1_row_5", "t2_row_3",
                "t2_row_4", "t2_row_5",
            ]
        );

        // 3) Sliding boundary-retention window stays active past 262,144 rows while evicting
        //    obsolete positions < tile_start - SPLIT_VAR_RETENTION_WINDOW_BP.
        let mut big_deduper: SplitVarDeduper<String> = SplitVarDeduper::default();
        let tile1_big: Vec<SplitVarRow> = (1..=100_000)
            .flat_map(|pos| {
                [
                    mk_row(pos, "A", "C", "ac"),
                    mk_row(pos, "A", "G", "ag"),
                    mk_row(pos, "A", "T", "at"),
                ]
            })
            .collect();
        assert_eq!(tile1_big.len(), 300_000); // > 262,144 rows in Tile 1 alone
        let mut count = 0usize;
        big_deduper
            .accept_tile(tile1_big, true, p(1), p(100_000), p(1), p(500_000), |_| {
                count += 1;
                Ok(())
            })
            .unwrap();
        assert_eq!(count, 300_000);

        // Tile 2 [100_001, 200_000] repeats pos 100_000 (the 300,000th row, well past 262,144):
        // deduplication must still suppress it!
        let mut tile2_emitted = Vec::new();
        big_deduper
            .accept_tile(
                vec![
                    mk_row(100_000, "A", "T", "dup_past_262k"),
                    mk_row(100_001, "C", "G", "new_in_tile2"),
                ],
                true,
                p(100_001),
                p(200_000),
                p(1),
                p(500_000),
                |l| {
                    tile2_emitted.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(tile2_emitted, vec!["new_in_tile2"]);

        // Tile 5 [400_001, 500_000] advances tile_start to 400_001, so cutoff = 200_001
        // evicts all Tile 1 positions (1..=100_000) from `emitted_by_pos`.
        big_deduper
            .accept_tile(
                vec![mk_row(400_001, "G", "A", "tile5_row")],
                true,
                p(400_001),
                p(500_000),
                p(1),
                p(500_000),
                |_| Ok(()),
            )
            .unwrap();
        assert!(
            !big_deduper.emitted_by_pos.contains_key(&100_000),
            "positions below tile_start - SPLIT_VAR_RETENTION_WINDOW_BP must be evicted"
        );

        // 4) flush_before_unsplit_tile flushes pending forward rows from a preceding split tile
        //    and clears retention sets before raw UnSplitVarBlock emission.
        let mut flush_deduper: SplitVarDeduper<String> = SplitVarDeduper::default();
        let mut flushed_lines = Vec::new();
        flush_deduper
            .accept_tile(
                vec![mk_row(100_005, "C", "T", "pending_before_unsplit")],
                true,
                p(1),
                p(100_000),
                p(1),
                p(200_000),
                |l| {
                    flushed_lines.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();
        assert!(flushed_lines.is_empty());
        flush_deduper
            .flush_before_unsplit_tile(|l| {
                flushed_lines.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(flushed_lines, vec!["pending_before_unsplit"]);
        assert!(flush_deduper.emitted_by_pos.is_empty());
        assert!(flush_deduper.emitted_sv.is_empty());
    }

    #[test]
    fn test_write_vcf_tabix_index_honors_info_end_for_symbolic_sv() {
        use noodles::csi::BinningIndex as _;
        use std::io::Write as _;

        let dir = tempfile::TempDir::new().unwrap();
        let vcf_gz = dir.path().join("sv.vcf.gz");
        let tbi_path = dir.path().join("sv.vcf.gz.tbi");
        {
            let file = std::fs::File::create(&vcf_gz).unwrap();
            let mut writer = noodles::bgzf::io::Writer::new(file);
            writer
                .write_all(
                    b"##fileformat=VCFv4.3\n\
                      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n\
                      chr1\t1000\t.\tA\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=50000\tGT\t0/1\n",
                )
                .unwrap();
            writer.finish().unwrap();
        }
        stage_vcf_tabix_index(&vcf_gz, &vcf_gz)
            .unwrap()
            .commit()
            .unwrap();
        let index = noodles::tabix::fs::read(&tbi_path).unwrap();
        let start = noodles::core::Position::new(30000).unwrap();
        let end = noodles::core::Position::new(30100).unwrap();
        let chunks = index.query(0, (start..=end).into()).unwrap();
        assert!(
            !chunks.is_empty(),
            "symbolic SV at POS=1000 with INFO/END=50000 must overlap query [30000, 30100]"
        );
    }

    #[test]
    fn test_paths_collide_input_guards_and_dev_null() {
        let dir = tempfile::TempDir::new().unwrap();
        let ref_fa = dir.path().join("ref.fa");
        let ref_fai = dir.path().join("ref.fa.fai");
        std::fs::write(
            &ref_fa,
            b">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
        )
        .unwrap();
        std::fs::write(&ref_fai, b"chr1\t60\t6\t60\t61\n").unwrap();

        let tumor_bam = dir.path().join("tumor.bam");
        let normal_bam = dir.path().join("normal.bam");
        let rec = test_record_buf(
            "r1",
            10,
            &[(10, noodles::sam::alignment::record::cigar::op::Kind::Match)],
            b"ACGTACGTAC".to_vec(),
        );
        write_test_bam(&tumor_bam, "chr1", 60, std::slice::from_ref(&rec));
        write_test_bam(&normal_bam, "chr1", 60, std::slice::from_ref(&rec));
        let tumor_bai = dir.path().join("tumor.bam.bai");
        let normal_bai = dir.path().join("normal.bam.bai");
        let tumor_csi = dir.path().join("tumor.bam.csi");
        std::fs::write(&tumor_csi, b"CSI_SENTINEL").unwrap();

        let extra_cram = dir.path().join("extra.cram");
        let extra_crai = dir.path().join("extra.cram.crai");
        std::fs::write(&extra_cram, b"CRAM_SENTINEL").unwrap();
        std::fs::write(&extra_crai, b"CRAI_SENTINEL").unwrap();

        let bed_file = dir.path().join("targets.bed");
        std::fs::write(&bed_file, b"chr1\t1\t50\tGENE1\n").unwrap();

        let protected = [
            &ref_fa,
            &ref_fai,
            &bed_file,
            &tumor_bam,
            &normal_bam,
            &tumor_bai,
            &normal_bai,
            &tumor_csi,
            &extra_cram,
            &extra_crai,
        ];
        let snapshots: Vec<Vec<u8>> = protected
            .iter()
            .map(|p| std::fs::read(p).unwrap())
            .collect();

        let base_cfg = crate::config::Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: format!(
                "{}:{}|{}",
                tumor_bam.display(),
                extra_cram.display(),
                normal_bam.display()
            ),
            bed: Some(bed_file.to_string_lossy().into_owned()),
            column_for_chromosome: Some(0),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            splice: true, // exercises raw config.bam retaining normal.bam even under -i
            threads: 1,
            ..Default::default()
        };

        for target in protected {
            // 1. --output colliding directly with protected input/index
            let mut out_cfg = base_cfg.clone();
            out_cfg.output_path = Some(target.to_string_lossy().into_owned());
            let err = crate::run(&out_cfg).expect_err(&format!(
                "--output colliding with {} must fail",
                target.display()
            ));
            assert!(
                matches!(err, VardictError::Parse(_)),
                "expected Parse error for --output {}, got {err:?}",
                target.display()
            );

            // 2. --stats-json colliding directly with protected input/index
            let mut stats_cfg = base_cfg.clone();
            stats_cfg.stats_json_path = Some(target.to_string_lossy().into_owned());
            let err = crate::run(&stats_cfg).expect_err(&format!(
                "--stats-json colliding with {} must fail",
                target.display()
            ));
            assert!(
                matches!(err, VardictError::Parse(_)),
                "expected Parse error for --stats-json {}, got {err:?}",
                target.display()
            );

            // 3. --tbi output colliding via symlink with protected input/index
            #[cfg(unix)]
            {
                let safe_vcf_gz = dir.path().join("tbi_guard_check.vcf.gz");
                let safe_tbi = dir.path().join("tbi_guard_check.vcf.gz.tbi");
                let _ = std::fs::remove_file(&safe_tbi);
                std::os::unix::fs::symlink(target, &safe_tbi).unwrap();
                let mut tbi_cfg = base_cfg.clone();
                tbi_cfg.splice = false;
                tbi_cfg.output_path = Some(safe_vcf_gz.to_string_lossy().into_owned());
                tbi_cfg.index_output = true;
                let err = crate::run(&tbi_cfg).expect_err(&format!(
                    "--tbi colliding with {} must fail",
                    target.display()
                ));
                assert!(
                    matches!(err, VardictError::Parse(_)),
                    "expected Parse error for --tbi {}, got {err:?}",
                    target.display()
                );
                assert!(
                    !safe_vcf_gz.exists(),
                    "--tbi collision check must reject before creating {}",
                    safe_vcf_gz.display()
                );
                let _ = std::fs::remove_file(&safe_tbi);
            }
        }

        // Verify zero bytes were truncated or mutated on any input/companion file
        for (i, p) in protected.iter().enumerate() {
            assert_eq!(
                &std::fs::read(p).unwrap(),
                &snapshots[i],
                "protected file {} was truncated or modified!",
                p.display()
            );
        }

        // Verify --tbi error message no longer mislabels -E as --emit-intermediate
        let mut bad_tbi_inter = base_cfg.clone();
        bad_tbi_inter.splice = false;
        bad_tbi_inter.emit_intermediate = true;
        bad_tbi_inter.index_output = true;
        bad_tbi_inter.output_path =
            Some(dir.path().join("ok.vcf.gz").to_string_lossy().into_owned());
        let msg = crate::run(&bad_tbi_inter).unwrap_err().to_string();
        assert!(msg.contains("--emit-intermediate"));
        assert!(!msg.contains("-E/--emit-intermediate"));

        // Verify --output /dev/null --stats-json /dev/null succeeds on Unix
        #[cfg(unix)]
        {
            let dev_null_cfg = crate::config::Config {
                reference: ref_fa.to_string_lossy().into_owned(),
                bam: tumor_bam.to_string_lossy().into_owned(),
                region: Some("chr1:1-50".to_string()),
                output_path: Some("/dev/null".to_string()),
                stats_json_path: Some("/dev/null".to_string()),
                threads: 1,
                ..Default::default()
            };
            crate::run(&dev_null_cfg)
                .expect("--output /dev/null --stats-json /dev/null must succeed on Unix");
        }
    }

    #[test]
    fn test_paths_collide_bgzf_residue_and_atomic_tmp_guards() {
        let dir = tempfile::TempDir::new().unwrap();
        let ref_fa = dir.path().join("ref.fa");
        let ref_fai = dir.path().join("ref.fa.fai");
        std::fs::write(
            &ref_fa,
            b">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
        )
        .unwrap();
        std::fs::write(&ref_fai, b"chr1\t60\t6\t60\t61\n").unwrap();

        let bam = dir.path().join("sample.bam");
        let rec = test_record_buf(
            "r1",
            10,
            &[(10, noodles::sam::alignment::record::cigar::op::Kind::Match)],
            b"ACGTACGTAC".to_vec(),
        );
        write_test_bam(&bam, "chr1", 60, std::slice::from_ref(&rec));

        // 1. Malformed region (-R chr1:bad) fails before writing any bytes:
        //    - newly created BGZF --output must be unlinked (no 28-byte BGZF_EOF residue)
        //    - pre-existing --stats-json must remain intact with no .tmp.* left behind
        let residue_vcf_gz = dir.path().join("residue.vcf.gz");
        let existing_stats = dir.path().join("existing_stats.json");
        std::fs::write(&existing_stats, b"{\"preserved\":true}\n").unwrap();

        let bad_cfg = crate::config::Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            bam: bam.to_string_lossy().into_owned(),
            region: Some("chr1:bad".to_string()),
            output_path: Some(residue_vcf_gz.to_string_lossy().into_owned()),
            stats_json_path: Some(existing_stats.to_string_lossy().into_owned()),
            threads: 1,
            ..Default::default()
        };
        assert!(crate::run(&bad_cfg).is_err());
        assert!(
            !residue_vcf_gz.exists(),
            "failed run with 0 output bytes must unlink newly created BGZF residue"
        );
        assert_eq!(
            std::fs::read(&existing_stats).unwrap(),
            b"{\"preserved\":true}\n",
            "failed run must not truncate pre-existing --stats-json"
        );

        // 2. Pre-existing --output file is preserved byte-for-byte (neither unlinked nor truncated
        //    into a 28-byte BGZF EOF block) on early error, and dangling symlinks leave zero residue.
        let preexisting_out = dir.path().join("preexisting.vcf.gz");
        std::fs::write(&preexisting_out, b"old").unwrap();
        let mut pre_cfg = bad_cfg.clone();
        pre_cfg.output_path = Some(preexisting_out.to_string_lossy().into_owned());
        pre_cfg.stats_json_path = None;
        assert!(crate::run(&pre_cfg).is_err());
        assert_eq!(
            std::fs::read(&preexisting_out).unwrap(),
            b"old",
            "pre-existing --output file must remain byte-for-byte intact on error"
        );

        #[cfg(unix)]
        {
            let dangling_target = dir.path().join("dangling_target.vcf.gz");
            let dangling_link = dir.path().join("dangling_link.vcf.gz");
            std::os::unix::fs::symlink(&dangling_target, &dangling_link).unwrap();
            let mut sym_cfg = bad_cfg.clone();
            sym_cfg.output_path = Some(dangling_link.to_string_lossy().into_owned());
            sym_cfg.stats_json_path = None;
            assert!(crate::run(&sym_cfg).is_err());
            assert!(
                !dangling_target.exists(),
                "failed run on dangling symlink must not create target residue"
            );
            assert!(
                dangling_link.symlink_metadata().is_ok(),
                "dangling symlink itself must not be removed on failed run"
            );
        }

        // Public OutputDestination implements Debug (M-PUBLIC-DEBUG), and VardictError::is_broken_pipe works.
        let dbg_str = format!(
            "{:?}",
            create_output_writer(&crate::config::Config::default())
        );
        assert!(
            dbg_str.starts_with("Stdout"),
            "unexpected Debug output: {dbg_str}"
        );
        assert!(
            VardictError::Io(std::io::Error::from(std::io::ErrorKind::BrokenPipe)).is_broken_pipe()
        );
        assert!(!VardictError::Parse("bad".to_string()).is_broken_pipe());
        let jm: crate::javamap::JavaHashMap<i32, i32> = Default::default();
        assert!(!format!("{:?}", jm.iter()).is_empty());
        let cached_bgzf = crate::bam::CachedBgzfReader::new(std::fs::File::open(&bam).unwrap(), 42);
        assert!(format!("{cached_bgzf:?}").contains("CachedBgzfReader"));

        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let ro_dir = dir.path().join("readonly_bind_dir");
            std::fs::create_dir(&ro_dir).unwrap();
            let ro_out = ro_dir.join("mounted.vcf.gz");
            let ro_tbi = ro_dir.join("mounted.vcf.gz.tbi");
            let ro_stats = ro_dir.join("mounted_stats.json");
            std::fs::write(&ro_out, b"seed").unwrap();
            std::fs::write(&ro_stats, b"seed_stats").unwrap();
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o555)).unwrap();

            let ro_enforced = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(ro_dir.join("probe_nonroot"))
                .is_err();
            if ro_enforced {
                // Missing pre-created .tbi inside 0555 dir must fail preflight without truncating ro_out.
                let missing_tbi_cfg = crate::config::Config {
                    reference: ref_fa.to_string_lossy().into_owned(),
                    bam: bam.to_string_lossy().into_owned(),
                    region: Some("chr1:1-50".to_string()),
                    output_path: Some(ro_out.to_string_lossy().into_owned()),
                    index_output: true,
                    stats_json_path: Some(ro_stats.to_string_lossy().into_owned()),
                    threads: 1,
                    ..Default::default()
                };
                assert!(crate::run(&missing_tbi_cfg).is_err());
                assert_eq!(
                    std::fs::read(&ro_out).unwrap(),
                    b"seed",
                    "missing companion .tbi in read-only parent must not truncate existing output"
                );
                assert_eq!(std::fs::read(&ro_stats).unwrap(), b"seed_stats");
            }

            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755)).unwrap();
            std::fs::write(&ro_tbi, b"seed_tbi").unwrap();
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o555)).unwrap();

            if ro_enforced {
                // Mid-run / region-parse failure with pre-created .tbi must also leave ro_out untouched.
                let bad_region_cfg = crate::config::Config {
                    reference: ref_fa.to_string_lossy().into_owned(),
                    bam: bam.to_string_lossy().into_owned(),
                    region: Some("chr1:bad".to_string()),
                    output_path: Some(ro_out.to_string_lossy().into_owned()),
                    index_output: true,
                    stats_json_path: Some(ro_stats.to_string_lossy().into_owned()),
                    threads: 1,
                    ..Default::default()
                };
                assert!(crate::run(&bad_region_cfg).is_err());
                assert_eq!(
                    std::fs::read(&ro_out).unwrap(),
                    b"seed",
                    "failed run in read-only parent must not truncate existing output"
                );
                assert_eq!(std::fs::read(&ro_tbi).unwrap(), b"seed_tbi");
                assert_eq!(std::fs::read(&ro_stats).unwrap(), b"seed_stats");
            }

            let ro_cfg = crate::config::Config {
                reference: ref_fa.to_string_lossy().into_owned(),
                bam: bam.to_string_lossy().into_owned(),
                region: Some("chr1:1-50".to_string()),
                output_path: Some(ro_out.to_string_lossy().into_owned()),
                index_output: true,
                stats_json_path: Some(ro_stats.to_string_lossy().into_owned()),
                threads: 1,
                ..Default::default()
            };
            let ro_res = crate::run(&ro_cfg);
            let stats_after = std::fs::read_to_string(&ro_stats).unwrap_or_default();
            let tbi_len = std::fs::metadata(&ro_tbi).map(|m| m.len()).unwrap_or(0);
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755)).unwrap();
            ro_res.expect(
                "writable bind-mounted files inside read-only parent directory must succeed via direct fallback",
            );
            assert!(stats_after.contains("\"mode\": \"Simple\""));
            assert!(
                tbi_len > 8,
                "expected valid Tabix index in ro_tbi, len={tbi_len}"
            );
        }

        // 3. stage_vcf_tabix_index uses atomic tmp path and never unlinks existing .tbi on error
        let corrupt_vcf_gz = dir.path().join("corrupt.vcf.gz");
        let existing_tbi = dir.path().join("corrupt.vcf.gz.tbi");
        {
            use std::io::Write as _;
            let mut bgzf_w =
                noodles::bgzf::io::Writer::new(std::fs::File::create(&corrupt_vcf_gz).unwrap());
            bgzf_w.write_all(b"chr1\tNOT_A_POS\t.\tA\tG\n").unwrap();
            bgzf_w.finish().unwrap();
        }
        std::fs::write(&existing_tbi, b"KEEP_EXISTING_TBI").unwrap();
        assert!(stage_vcf_tabix_index(&corrupt_vcf_gz, &corrupt_vcf_gz).is_err());
        assert_eq!(
            std::fs::read(&existing_tbi).unwrap(),
            b"KEEP_EXISTING_TBI",
            "failed stage_vcf_tabix_index must preserve existing .tbi"
        );

        let dir_idx_vcf = dir.path().join("dir_idx.vcf.gz");
        {
            use std::io::Write as _;
            let mut bgzf_w =
                noodles::bgzf::io::Writer::new(std::fs::File::create(&dir_idx_vcf).unwrap());
            bgzf_w
                .write_all(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                .unwrap();
            bgzf_w.finish().unwrap();
        }
        let dir_tbi_target = dir.path().join("dir_idx.vcf.gz.tbi");
        let dir_csi_target = dir.path().join("dir_idx.vcf.gz.csi");
        std::fs::create_dir(&dir_tbi_target).unwrap();
        std::fs::create_dir(&dir_csi_target).unwrap();
        assert!(stage_vcf_tabix_index(&dir_idx_vcf, &dir_idx_vcf).is_err());
        assert!(stage_vcf_csi_index(&dir_idx_vcf, &dir_idx_vcf).is_err());
        assert!(dir_tbi_target.is_dir() && dir_csi_target.is_dir());

        let leftover_tmps: Vec<_> = std::fs::read_dir(dir.path())
            .unwrap()
            .filter_map(|e| e.ok())
            .filter(|e| e.file_name().to_string_lossy().contains(".tmp."))
            .collect();
        assert!(
            leftover_tmps.is_empty(),
            "no .tmp.<pid>.<seq> files may remain after errors: {leftover_tmps:?}"
        );

        // 4. Stats BrokenPipe maps to ErrorKind::Other (raw_os_error == None) on Linux
        #[cfg(target_os = "linux")]
        {
            use std::os::fd::AsRawFd as _;
            let (reader, writer) = std::io::pipe().unwrap();
            drop(reader); // close read end so writing stats triggers EPIPE (BrokenPipe)
            let stats_fd_path = format!("/proc/self/fd/{}", writer.as_raw_fd());
            let pipe_cfg = crate::config::Config {
                reference: ref_fa.to_string_lossy().into_owned(),
                bam: bam.to_string_lossy().into_owned(),
                region: Some("chr1:1-50".to_string()),
                output_path: Some("/dev/null".to_string()),
                stats_json_path: Some(stats_fd_path),
                threads: 1,
                ..Default::default()
            };
            let err = crate::run(&pipe_cfg).expect_err("stats write to closed pipe must fail");
            match err {
                VardictError::Io(io_err) => {
                    assert_eq!(io_err.kind(), std::io::ErrorKind::Other);
                    assert!(
                        io_err.raw_os_error().is_none(),
                        "raw_os_error must be None so main.rs does not mask stats EPIPE as exit 0"
                    );
                }
                other => panic!("expected VardictError::Io(Other), got {other:?}"),
            }
            drop(writer);
        }

        // 5. record_read_end saturates instead of overflowing i32
        let mut big_rec = crate::bam::SamRecord::new();
        big_rec.cigar = vec![(
            u32::MAX,
            noodles::sam::alignment::record::cigar::op::Kind::Match,
        )];
        assert_eq!(record_read_end(&big_rec, i32::MAX - 10), i32::MAX);
    }

    #[test]
    fn batch12_config_hygiene_tile_ceiling_colon_bams_and_nofollow_fd_staging() {
        let dir = tempfile::tempdir().unwrap();
        let micro_ref = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../fixtures/micro/micro.ref.fa"
        );
        let micro_bam = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../fixtures/micro/micro.bam"
        );

        // 1. resolve_effective_config validates tile_size, reference, and sample (preserving ';' and '=')
        let base_cfg = crate::config::Config {
            reference: micro_ref.to_string(),
            bam: micro_bam.to_string(),
            region: Some("chr1:1-50".to_string()),
            ..Default::default()
        };
        assert!(resolve_effective_config(&crate::config::Config {
            tile_size: Some(0),
            ..base_cfg.clone()
        })
        .is_err());
        assert!(resolve_effective_config(&crate::config::Config {
            tile_size: Some(MAX_TILE_SIZE + 1),
            ..base_cfg.clone()
        })
        .is_err());
        assert!(resolve_effective_config(&crate::config::Config {
            reference: "bad\nref.fa".to_string(),
            ..base_cfg.clone()
        })
        .is_err());
        assert!(resolve_effective_config(&crate::config::Config {
            sample: "bad\tsample".to_string(),
            sample_explicit: true,
            ..base_cfg.clone()
        })
        .is_err());
        assert!(resolve_effective_config(&crate::config::Config {
            sample: "bad\x7fsample".to_string(),
            sample_explicit: true,
            ..base_cfg.clone()
        })
        .is_err());
        // AGENTS.md §5 parity: ',', '>', ';', and '=' in sample MUST remain allowed in --compat=vardictjava (percent-encoded in INFO/SAMPLE under --compat=off, #116)!
        assert!(resolve_effective_config(&crate::config::Config {
            sample: "patient1,rep2>armA".to_string(),
            sample_explicit: true,
            ..base_cfg.clone()
        })
        .is_ok());
        assert!(resolve_effective_config(&crate::config::Config {
            sample: "S1;K=V".to_string(),
            sample_explicit: true,
            ..base_cfg.clone()
        })
        .is_ok());

        // 2. MAX_TOTAL_TILES ceiling rejects > 10_000_000 tiles upfront before allocating reg_tiles_list
        let mut sink = Vec::new();
        let over_tiles_res = crate::run_with_writer(
            &crate::config::Config {
                region: Some("chr1:1-10000001".to_string()),
                tile_size: Some(1),
                ..base_cfg.clone()
            },
            &mut sink,
        );
        assert!(
            matches!(over_tiles_res, Err(VardictError::Parse(_))),
            "exceeding MAX_TOTAL_TILES must return VardictError::Parse, got {over_tiles_res:?}"
        );

        // 3. parse_colon_bams keeps colon-containing single-BAM paths unsplit (both existing & missing)
        let existing_colon_bam = dir.path().join("chr17:100-200.bam");
        std::fs::write(&existing_colon_bam, b"").unwrap();
        assert_eq!(
            parse_colon_bams(&existing_colon_bam.to_string_lossy(), "empty").unwrap(),
            vec![existing_colon_bam.to_string_lossy().into_owned()]
        );
        let missing_colon_bam = dir.path().join("missing_chr17:100-200.bam");
        assert_eq!(
            parse_colon_bams(&missing_colon_bam.to_string_lossy(), "empty").unwrap(),
            vec![missing_colon_bam.to_string_lossy().into_owned()]
        );
        assert_eq!(
            parse_colon_bams("cohort_a.bam:cohort_b.bam", "empty").unwrap(),
            vec!["cohort_a.bam".to_string(), "cohort_b.bam".to_string()]
        );
        assert!(parse_colon_bams(":::", "empty").is_err());

        // 4. O_NOFOLLOW symlink rejection AND FD-pinned symlink-swap immunity on read-only parent
        //    for DirectTempStaged (--output), --tbi, and PendingStatsJson (--stats-json),
        //    plus /dev/null --stats-json continuing to succeed.
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;

            let victim = dir.path().join("victim.txt");
            std::fs::write(&victim, b"DO_NOT_OVERWRITE").unwrap();

            let ro_dir = dir.path().join("ro_symlink_test");
            std::fs::create_dir(&ro_dir).unwrap();
            let sym_out = ro_dir.join("out.vcf.gz");
            let sym_tbi = ro_dir.join("out.vcf.gz.tbi");
            let sym_stats = ro_dir.join("stats.json");
            std::os::unix::fs::symlink(&victim, &sym_out).unwrap();
            std::os::unix::fs::symlink(&victim, &sym_tbi).unwrap();
            std::os::unix::fs::symlink(&victim, &sym_stats).unwrap();

            let real_vcf_in_ro = ro_dir.join("real_out.vcf.gz");
            let sym_real_tbi = ro_dir.join("real_out.vcf.gz.tbi");
            std::fs::write(&real_vcf_in_ro, b"ORIG_VCF").unwrap();
            std::os::unix::fs::symlink(&victim, &sym_real_tbi).unwrap();

            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o555)).unwrap();

            // 4a. Symlink --output in read-only parent must be rejected by O_NOFOLLOW
            assert!(
                StagedFileTarget::open(&sym_out).is_err(),
                "symlink --output in read-only parent must be rejected"
            );
            // 4b. Symlink --tbi sidecar in read-only parent must be rejected by preflight O_NOFOLLOW
            let tbi_plan = output_index_plan(&crate::config::Config {
                output_path: Some(real_vcf_in_ro.to_string_lossy().into_owned()),
                index_output: true,
                ..base_cfg.clone()
            });
            assert!(
                StagedFileTarget::open_with_index_preflight(&real_vcf_in_ro, tbi_plan.as_ref())
                    .is_err(),
                "symlink --tbi in read-only parent must be rejected"
            );
            // 4c. Symlink --stats-json in read-only parent must be rejected by O_NOFOLLOW
            assert!(
                PendingStatsJson::open(&sym_stats.to_string_lossy()).is_err(),
                "symlink --stats-json in read-only parent must be rejected"
            );
            assert_eq!(std::fs::read(&victim).unwrap(), b"DO_NOT_OVERWRITE");

            // 4c-bis. When SpillTempDir creation fails (e.g. read-only $TMPDIR), from_pinned_dst_file
            //         propagates Err WITHOUT truncating pre-existing target bytes (`AR-9`).
            let ro_tmp = dir.path().join("ro_tmpdir");
            std::fs::create_dir(&ro_tmp).unwrap();
            std::fs::set_permissions(&ro_tmp, std::fs::Permissions::from_mode(0o555)).unwrap();
            let pinned_dst = open_existing_regular_nofollow(&real_vcf_in_ro).unwrap();
            let tmp_fail = StagedFileTarget::from_pinned_dst_file_in(pinned_dst, &ro_tmp);
            std::fs::set_permissions(&ro_tmp, std::fs::Permissions::from_mode(0o755)).unwrap();
            assert!(
                tmp_fail.is_err(),
                "from_pinned_dst_file_in must fail when scratch directory cannot be created"
            );
            assert_eq!(
                std::fs::read(&real_vcf_in_ro).unwrap(),
                b"ORIG_VCF",
                "from_pinned_dst_file must NEVER truncate pre-existing target bytes when SpillTempDir fails"
            );

            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755)).unwrap();

            // 4d. Mid-run symlink swap AFTER open() in read-only parent must NOT touch victim
            //     because commit() writes to the FD pinned at open() time with zero pathname re-opens
            //     across --output (DirectTempStaged), --tbi (preflight_dst), and --stats-json (DirectPinned)!
            let swap_dir = dir.path().join("ro_swap_test");
            std::fs::create_dir(&swap_dir).unwrap();
            let swap_out = swap_dir.join("swap.vcf.gz");
            let swap_tbi = swap_dir.join("swap.vcf.gz.tbi");
            let swap_stats = swap_dir.join("swap_stats.json");
            std::fs::write(&swap_out, b"OLD_OUT").unwrap();
            std::fs::write(&swap_tbi, b"OLD_TBI").unwrap();
            std::fs::write(&swap_stats, b"OLD_STATS").unwrap();
            std::fs::set_permissions(&swap_dir, std::fs::Permissions::from_mode(0o555)).unwrap();

            let swap_plan = output_index_plan(&crate::config::Config {
                output_path: Some(swap_out.to_string_lossy().into_owned()),
                index_output: true,
                ..base_cfg.clone()
            })
            .unwrap();
            let (out_writer_f, staged_swap_out) =
                StagedFileTarget::open_with_index_preflight(&swap_out, Some(&swap_plan)).unwrap();
            let pending_swap_stats = PendingStatsJson::open(&swap_stats.to_string_lossy()).unwrap();

            // Simulate mid-run attacker replacing all 3 pathname entries with symlinks to `victim`
            std::fs::set_permissions(&swap_dir, std::fs::Permissions::from_mode(0o755)).unwrap();
            std::fs::remove_file(&swap_out).unwrap();
            std::fs::remove_file(&swap_tbi).unwrap();
            std::fs::remove_file(&swap_stats).unwrap();
            std::os::unix::fs::symlink(&victim, &swap_out).unwrap();
            std::os::unix::fs::symlink(&victim, &swap_tbi).unwrap();
            std::os::unix::fs::symlink(&victim, &swap_stats).unwrap();
            std::fs::set_permissions(&swap_dir, std::fs::Permissions::from_mode(0o555)).unwrap();

            let mut bgzf_w = noodles::bgzf::io::Writer::new(out_writer_f);
            std::io::Write::write_all(
                &mut bgzf_w,
                b"##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tG\t30\tPASS\t.\n",
            )
            .unwrap();
            bgzf_w.finish().unwrap();

            let readable_vcf = staged_swap_out.readable_path(&swap_out).to_path_buf();
            let staged_swap_tbi = stage_vcf_tabix_index_with_preflight(
                &readable_vcf,
                &swap_out,
                swap_plan.preflight_dst.borrow_mut().take(),
            )
            .unwrap();
            staged_swap_out.commit().unwrap();
            staged_swap_tbi.commit().unwrap();
            pending_swap_stats.commit(b"{\"ok\":true}\n").unwrap();

            assert_eq!(
                std::fs::read(&victim).unwrap(),
                b"DO_NOT_OVERWRITE",
                "mid-run symlink swap must never overwrite symlink target when commit uses pinned FD"
            );
            std::fs::set_permissions(&swap_dir, std::fs::Permissions::from_mode(0o755)).unwrap();

            // 4e. /dev/null --stats-json continues to work cleanly
            let devnull_cfg = crate::config::Config {
                output_path: Some("/dev/null".to_string()),
                stats_json_path: Some("/dev/null".to_string()),
                threads: 1,
                ..base_cfg
            };
            crate::run(&devnull_cfg).expect("/dev/null --stats-json must succeed");
        }
    }

    #[test]
    fn spillable_vcf_accumulator_prefers_output_parent_and_falls_back_cleanly() {
        assert_eq!(resolve_preferred_spill_parent(None), None);
        assert_eq!(resolve_preferred_spill_parent(Some("-")), None);
        assert_eq!(
            resolve_preferred_spill_parent(Some("out.vcf")),
            Some(std::path::PathBuf::from("."))
        );

        let dir = tempfile::tempdir().unwrap();
        let micro_ref = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../fixtures/micro/micro.ref.fa"
        );
        let micro_bam = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../fixtures/micro/micro.bam"
        );

        let base_cfg = crate::config::Config {
            reference: micro_ref.to_string(),
            bam: micro_bam.to_string(),
            region: Some("chr1:40-260".to_string()),
            tile_size: Some(60),
            threads: 1,
            ..Default::default()
        };

        let mut unspilled_vcf = Vec::new();
        crate::run_with_writer(&base_cfg, &mut unspilled_vcf).unwrap();
        assert!(!unspilled_vcf.is_empty());

        struct ResetSpillGuard;
        impl Drop for ResetSpillGuard {
            fn drop(&mut self) {
                TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(None));
                TEST_LAST_VCF_SPILL_DIR.with(|slot| *slot.borrow_mut() = None);
            }
        }
        let _guard = ResetSpillGuard;
        TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(Some(1)));

        // 1. --output <tempdir>/sub/out.vcf -> spill directory created inside <tempdir>/sub and cleaned up on drop
        let sub_dir = dir.path().join("sub");
        std::fs::create_dir(&sub_dir).unwrap();
        let sub_out = sub_dir.join("out.vcf");
        TEST_LAST_VCF_SPILL_DIR.with(|slot| *slot.borrow_mut() = None);
        let mut spilled_buf = Vec::new();
        crate::run_with_writer(
            &crate::config::Config {
                output_path: Some(sub_out.to_string_lossy().into_owned()),
                ..base_cfg.clone()
            },
            &mut spilled_buf,
        )
        .expect("spilled run_with_writer with output_path parent must succeed");
        let recorded_sub_spill = TEST_LAST_VCF_SPILL_DIR
            .with(|slot| slot.borrow().clone())
            .expect("TEST_VCF_SPILL_BYTES_OVERRIDE=1 must trigger disk spill");
        assert_eq!(
            recorded_sub_spill.parent(),
            Some(sub_dir.as_path()),
            "VCF spill directory must be placed inside --output parent directory"
        );
        assert!(
            !recorded_sub_spill.exists(),
            "VCF spill directory must be cleaned up on drop"
        );
        assert_eq!(
            spilled_buf, unspilled_vcf,
            "spilled VCF output must match unspilled VCF byte-for-byte"
        );
        crate::run(&crate::config::Config {
            output_path: Some(sub_out.to_string_lossy().into_owned()),
            ..base_cfg.clone()
        })
        .expect("end-to-end run to writable output parent must succeed");
        assert_eq!(std::fs::read(&sub_out).unwrap(), unspilled_vcf);

        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;

            // 2a. --output /dev/null -> never spills into /dev; falls back to std::env::temp_dir()
            TEST_LAST_VCF_SPILL_DIR.with(|slot| *slot.borrow_mut() = None);
            let mut devnull_buf = Vec::new();
            crate::run_with_writer(
                &crate::config::Config {
                    output_path: Some("/dev/null".to_string()),
                    ..base_cfg.clone()
                },
                &mut devnull_buf,
            )
            .expect("spilled run with /dev/null output_path must succeed via temp_dir fallback");
            let devnull_spill = TEST_LAST_VCF_SPILL_DIR
                .with(|slot| slot.borrow().clone())
                .expect("expected disk spill on /dev/null run");
            assert_eq!(
                devnull_spill.parent(),
                Some(std::env::temp_dir().as_path()),
                "/dev/null --output must spill to std::env::temp_dir(), never /dev"
            );
            assert!(!devnull_spill.exists());

            // 2b. 0o555 read-only parent directory (non-root) -> SpillTempDir::new_in fails and falls back cleanly to std::env::temp_dir()
            let ro_dir = dir.path().join("ro_spill_parent_0555");
            std::fs::create_dir(&ro_dir).unwrap();
            let ro_out = ro_dir.join("out.vcf");
            std::fs::write(&ro_out, b"OLD_OUT").unwrap();
            std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o555)).unwrap();

            let non_root_enforced = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(ro_dir.join("probe"))
                .is_err();

            if non_root_enforced {
                TEST_LAST_VCF_SPILL_DIR.with(|slot| *slot.borrow_mut() = None);
                let mut ro_buf = Vec::new();
                let ro_res = crate::run_with_writer(
                    &crate::config::Config {
                        output_path: Some(ro_out.to_string_lossy().into_owned()),
                        ..base_cfg.clone()
                    },
                    &mut ro_buf,
                );
                let ro_spill = TEST_LAST_VCF_SPILL_DIR.with(|slot| slot.borrow().clone());
                let ro_e2e_res = crate::run(&crate::config::Config {
                    output_path: Some(ro_out.to_string_lossy().into_owned()),
                    ..base_cfg
                });
                let ro_bytes = std::fs::read(&ro_out).unwrap();
                std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755)).unwrap();

                ro_res.expect("0555 read-only parent must fall back to std::env::temp_dir()");
                ro_e2e_res.expect("0555 end-to-end run must succeed");
                let ro_spill_path = ro_spill.expect("expected disk spill on 0555 run");
                assert_eq!(
                    ro_spill_path.parent(),
                    Some(std::env::temp_dir().as_path()),
                    "0555 read-only parent must fall back to std::env::temp_dir()"
                );
                assert!(!ro_spill_path.exists());
                assert_eq!(ro_buf, unspilled_vcf);
                assert_eq!(ro_bytes, unspilled_vcf);
            } else {
                let _ = std::fs::remove_file(ro_dir.join("probe"));
                std::fs::set_permissions(&ro_dir, std::fs::Permissions::from_mode(0o755)).unwrap();
            }
        }
    }

    #[test]
    fn column_header_is_suppressed_for_vcf_output() {
        let micro_ref = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../fixtures/micro/micro.ref.fa"
        );
        let micro_bam = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../fixtures/micro/micro.bam"
        );
        let base_cfg = crate::config::Config {
            reference: micro_ref.to_string(),
            bam: micro_bam.to_string(),
            region: Some("chr1:40-260".to_string()),
            threads: 1,
            ..Default::default()
        };

        // Oracle pipeline (`vardict-java -h | teststrandbias.R | var2vcf_valid.pl`):
        // the `.var` column header is never part of the VCF (R chokes on it), so `-h`
        // must be a no-op for VCF output instead of corrupting the stream.
        let mut vcf_with_h = Vec::new();
        crate::run_with_writer(
            &crate::config::Config {
                column_header: true,
                ..base_cfg.clone()
            },
            &mut vcf_with_h,
        )
        .expect("-h must not fail VCF output");
        let with_h = String::from_utf8(vcf_with_h).unwrap();
        assert!(
            with_h.starts_with("##fileformat=VCF"),
            "-h must not prepend the .var column header to the VCF stream, got:\n{with_h}"
        );
        assert!(
            !with_h.lines().any(|line| line.starts_with("Sample\t")),
            "-h must not inject the .var column header into the VCF stream, got:\n{with_h}"
        );
        assert!(
            with_h.lines().any(|line| line.starts_with("#CHROM\tPOS\t")),
            "VCF column line required"
        );

        let mut vcf_without_h = Vec::new();
        crate::run_with_writer(&base_cfg, &mut vcf_without_h).unwrap();
        assert_eq!(
            with_h,
            String::from_utf8(vcf_without_h).unwrap(),
            "-h must be a no-op for VCF output"
        );

        // `--DP ERR` keeps `-h` enabled because the CLI prints the header to stdout while the
        // VCF goes to stderr; an injected writer has one stream, so the header must stay out.
        let mut vcf_with_h_err = Vec::new();
        crate::run_with_writer(
            &crate::config::Config {
                column_header: true,
                debug_print: Some("ERR".to_string()),
                ..base_cfg.clone()
            },
            &mut vcf_with_h_err,
        )
        .expect("-h --DP ERR must not fail VCF output");
        let with_h_err = String::from_utf8(vcf_with_h_err).unwrap();
        assert!(
            with_h_err.starts_with("##fileformat=VCF"),
            "-h --DP ERR must not prepend the .var column header to the VCF stream, got:\n{with_h_err}"
        );

        // `-h` still prints the column header for intermediate `.var` output.
        let mut var_with_h = Vec::new();
        crate::run_with_writer(
            &crate::config::Config {
                column_header: true,
                emit_intermediate: true,
                ..base_cfg
            },
            &mut var_with_h,
        )
        .unwrap();
        let var = String::from_utf8(var_with_h).unwrap();
        assert!(
            var.starts_with("Sample\t"),
            "-h must still print the .var column header for intermediate output, got:\n{var}"
        );
    }

    #[test]
    fn failed_direct_temp_commit_preserves_old_output() {
        // Destination that accepts at most `budget` bytes and fails any chunk that
        // would exceed it BEFORE writing a byte of that chunk (a failed `write`
        // commits nothing, like a syscall returning -1).
        struct FaultyDst {
            content: Vec<u8>,
            pos: usize,
            budget: usize,
        }

        impl std::io::Write for FaultyDst {
            fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
                if buf.len() > self.budget {
                    return Err(std::io::Error::other("injected write failure"));
                }
                self.budget -= buf.len();
                if self.pos + buf.len() > self.content.len() {
                    self.content.resize(self.pos + buf.len(), 0);
                }
                self.content[self.pos..self.pos + buf.len()].copy_from_slice(buf);
                self.pos += buf.len();
                Ok(buf.len())
            }

            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }

        // The destination fails the whole chunk before committing any byte, so
        // the old destination content must survive the propagated error.
        let new_content = vec![b'N'; 20 * 1024];
        let old_content = vec![b'O'; 1024];

        let mut dst = FaultyDst {
            content: old_content.clone(),
            pos: 0,
            budget: 10 * 1024,
        };
        let err = copy_staged(&mut std::io::Cursor::new(&new_content), &mut dst)
            .expect_err("write failure must propagate");
        assert_eq!(err.kind(), std::io::ErrorKind::Other);
        assert_eq!(
            dst.content, old_content,
            "a failed copy must leave the old destination intact"
        );

        let mut dst = FaultyDst {
            content: old_content,
            pos: 0,
            budget: usize::MAX,
        };
        copy_staged(&mut std::io::Cursor::new(&new_content), &mut dst).unwrap();
        assert_eq!(
            dst.content, new_content,
            "a successful copy must replace the old destination"
        );
    }

    #[test]
    fn truncate_on_first_write_defers_truncation_until_a_write() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("pinned.out");
        std::fs::write(&path, b"OLD-CONTENT").unwrap();
        let mut file = std::fs::OpenOptions::new().write(true).open(&path).unwrap();

        let mut dst = TruncateOnFirstWrite {
            file: &mut file,
            truncated: false,
        };
        assert_eq!(
            std::fs::read(&path).unwrap(),
            b"OLD-CONTENT",
            "the adapter must not truncate before the first write"
        );
        std::io::Write::write_all(&mut dst, b"NEW").unwrap();
        assert!(dst.truncated);
        assert_eq!(
            std::fs::read(&path).unwrap(),
            b"NEW",
            "the first write must truncate and replace the old destination"
        );
    }

    #[test]
    fn test_multi_band_prescan_and_lazy_seed12_index_parity() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let ref_len = 220_000usize;
        let motif = b"ACGTACGTAGCTAGCTTGCAACGTTAGCATGC";
        let mut ref_bytes: Vec<u8> = (0..ref_len).map(|i| motif[i % motif.len()]).collect();
        // Plant repeated 12-mer at 1-based 100 and 190_000
        ref_bytes[99..111].copy_from_slice(b"CCCGGGTTTAAA");
        ref_bytes[189_999..190_011].copy_from_slice(b"CCCGGGTTTAAA");
        // Plant unique N-bearing 12-mer at 1-based 150_000 and unique ACGT 12-mer at 150_050
        ref_bytes[149_999..150_011].copy_from_slice(b"ACGTNACGTACG");
        ref_bytes[150_049..150_061].copy_from_slice(b"TTTGGGCCCAAA");

        let fasta_path = dir.path().join("band_ref.fa");
        let fai_path = dir.path().join("band_ref.fa.fai");
        std::fs::write(
            &fasta_path,
            format!(">chr1\n{}\n", String::from_utf8(ref_bytes.clone()).unwrap()),
        )
        .unwrap();
        std::fs::write(
            &fai_path,
            format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
        )
        .unwrap();
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr1".to_string(), ref_len);

        let mk = |name: &str,
                  start_1: usize,
                  flags: Flags,
                  cigar_ops: &[(usize, Kind)],
                  seq: Vec<u8>|
         -> RecordBuf {
            let cigar: Cigar = cigar_ops
                .iter()
                .map(|&(len, kind)| Op::new(kind, len))
                .collect();
            let quals = vec![40u8; seq.len()];
            RecordBuf::builder()
                .set_name(name)
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(quals.into())
                .build()
        };

        // Scenario A: AR-01 (L <= 6 and L - 6 < minmatch under realign == 1) + AR-02 (-t dedup at band boundary)
        let reg_small = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(50),
            end: crate::types::Pos1(450),
            gene: "G".to_string(),
            amplicon: None,
        };
        let tiles_small = crate::regions::tile(&reg_small, 120, 20);
        let mut s_a_reads = Vec::new();
        // Left-straddling read starting < reg_small.start (at 40, 25M -> ends 64 > 50)
        s_a_reads.push(mk(
            "left_straddle_25m",
            40,
            Flags::empty(),
            &[(25, Kind::Match)],
            ref_bytes[39..64].to_vec(),
        ));
        // Band 0 (50..=149): at 149 (band boundary), primary 30M + longer 60M duplicate (dropped under -t!)
        s_a_reads.push(mk(
            "b0_primary_30m",
            149,
            Flags::empty(),
            &[(30, Kind::Match)],
            ref_bytes[148..178].to_vec(),
        ));
        s_a_reads.push(mk(
            "b0_dup_60m",
            149,
            Flags::empty(),
            &[(60, Kind::Match)],
            ref_bytes[148..208].to_vec(),
        ));
        // Band 1 (150..=249): at 150 (start of Band 1, must NOT collide with 149's dedup set!)
        // Put a 36M read whose 3' + 5' 3bp mismatches clip 36M -> 3S30M3S (fails minmatch=32!),
        // followed by a valid 34M exact-match read (passes minmatch=32 -> max becomes 34, NOT 36!).
        let mut bad_36 = ref_bytes[149..185].to_vec();
        for i in [0, 1, 2, 33, 34, 35] {
            bad_36[i] = if bad_36[i] == b'A' { b'C' } else { b'A' };
        }
        s_a_reads.push(mk(
            "b1_clipped_below_minmatch_36m",
            150,
            Flags::empty(),
            &[(36, Kind::Match)],
            bad_36,
        ));
        s_a_reads.push(mk(
            "b1_valid_34m",
            160,
            Flags::empty(),
            &[(34, Kind::Match)],
            ref_bytes[159..193].to_vec(),
        ));
        s_a_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        let bam_a = dir.path().join("scen_a.bam");
        write_test_bam(&bam_a, "chr1", ref_len, &s_a_reads);

        let cfg_a = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: bam_a.to_string_lossy().into_owned(),
            sample: "S".to_string(),
            dedup: true,
            minmatch: 32,
            threads: 4,
            ..Default::default()
        };
        let bam_a_paths = vec![bam_a.to_string_lossy().into_owned()];
        let seq_a = scan_multi_tile_max_read_lengths(
            &bam_a_paths,
            &reg_small,
            &tiles_small,
            &cfg_a,
            &chr_lens,
            0,
        )
        .unwrap();
        let par_a = scan_multi_regions_max_read_lengths(
            &cfg_a.bam,
            &bam_a_paths,
            std::slice::from_ref(&reg_small),
            std::slice::from_ref(&tiles_small),
            &[0],
            &[0],
            &cfg_a,
            &chr_lens,
            100,
            MAX_BAND_CANDIDATE_BYTES,
        )
        .unwrap();
        assert_eq!(
            seq_a.1, 34,
            "36M clipped to 30M (< minmatch=32) and 60M -t dup must be skipped, leaving 34"
        );
        assert_eq!(&par_a[0], &seq_a);

        // Also check L <= 6 (all-mismatch 3M -> 0M3S -> JavaThrows) with minmatch = 0
        let mut s_short6 = vec![
            mk(
                "bad_3m",
                60,
                Flags::empty(),
                &[(3, Kind::Match)],
                vec![b'N'; 3],
            ),
            mk(
                "ok_2m",
                70,
                Flags::empty(),
                &[(2, Kind::Match)],
                ref_bytes[69..71].to_vec(),
            ),
        ];
        s_short6.sort_by_key(|r| r.alignment_start().unwrap().get());
        let bam_s6 = dir.path().join("scen_s6.bam");
        write_test_bam(&bam_s6, "chr1", ref_len, &s_short6);
        let cfg_s6 = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: bam_s6.to_string_lossy().into_owned(),
            sample: "S".to_string(),
            minmatch: 0,
            threads: 4,
            ..Default::default()
        };
        let bam_s6_paths = vec![bam_s6.to_string_lossy().into_owned()];
        let seq_s6 = scan_multi_tile_max_read_lengths(
            &bam_s6_paths,
            &reg_small,
            &tiles_small,
            &cfg_s6,
            &chr_lens,
            0,
        )
        .unwrap();
        let par_s6 = scan_multi_regions_max_read_lengths(
            &cfg_s6.bam,
            &bam_s6_paths,
            std::slice::from_ref(&reg_small),
            std::slice::from_ref(&tiles_small),
            &[0],
            &[0],
            &cfg_s6,
            &chr_lens,
            100,
            MAX_BAND_CANDIDATE_BYTES,
        )
        .unwrap();
        assert_eq!(
            seq_s6.1, 2,
            "all-mismatch 3M must fail with JavaThrows (0M3S), leaving 2M"
        );
        assert_eq!(&par_s6[0], &seq_s6);

        // Scenario B: AR-03 FallbackSequential (tiny max_band_candidate_bytes = 64 on soft-clipped reads)
        // + AR-02 colon-joined multi-BAM a.bam:b.bam:c.bam
        let mut sc_reads = Vec::new();
        for idx in 0..6usize {
            let pos = 160 + idx * 5;
            let mlen = 25 + idx * 2;
            let mut seq = ref_bytes[pos - 1..pos - 1 + mlen].to_vec();
            seq.extend_from_slice(b"TTTTTTTT");
            sc_reads.push(mk(
                &format!("sc_{idx}"),
                pos,
                Flags::empty(),
                &[(mlen, Kind::Match), (8, Kind::SoftClip)],
                seq,
            ));
        }
        let bam_sc = dir.path().join("scen_sc.bam");
        write_test_bam(&bam_sc, "chr1", ref_len, &sc_reads);
        let bam_b_short = dir.path().join("scen_b_short.bam");
        write_test_bam(
            &bam_b_short,
            "chr1",
            ref_len,
            &[mk(
                "b_short_20m",
                360,
                Flags::empty(),
                &[(20, Kind::Match)],
                ref_bytes[359..379].to_vec(),
            )],
        );
        let bam_b_empty = dir.path().join("scen_b_empty.bam");
        write_test_bam(&bam_b_empty, "chr1", ref_len, &[]);
        let bam_c_long = dir.path().join("scen_c_long.bam");
        write_test_bam(
            &bam_c_long,
            "chr1",
            ref_len,
            &[mk(
                "c_long_80m",
                260,
                Flags::empty(),
                &[(80, Kind::Match)],
                ref_bytes[259..339].to_vec(),
            )],
        );

        for multi_paths in [
            vec![
                bam_sc.to_string_lossy().into_owned(),
                bam_b_short.to_string_lossy().into_owned(),
                bam_c_long.to_string_lossy().into_owned(),
            ],
            vec![
                bam_sc.to_string_lossy().into_owned(),
                bam_b_empty.to_string_lossy().into_owned(),
                bam_c_long.to_string_lossy().into_owned(),
            ],
        ] {
            let cfg_m = crate::config::Config {
                reference: fasta_path.to_string_lossy().into_owned(),
                bam: multi_paths.join(":"),
                sample: "S".to_string(),
                threads: 4,
                ..Default::default()
            };
            let seq_m = scan_multi_tile_max_read_lengths(
                &multi_paths,
                &reg_small,
                &tiles_small,
                &cfg_m,
                &chr_lens,
                0,
            )
            .unwrap();
            let par_m = scan_multi_regions_max_read_lengths(
                &cfg_m.bam,
                &multi_paths,
                std::slice::from_ref(&reg_small),
                std::slice::from_ref(&tiles_small),
                &[0],
                &[0],
                &cfg_m,
                &chr_lens,
                100,
                64, // forces BandScan::FallbackSequential on soft-clipped Band 1!
            )
            .unwrap();
            assert_eq!(&par_m[0], &seq_m);
        }

        // Scenario B2: Retained Vec<i32> capacity + shrink_to_fit() accounting at both mid-band
        // and terminal group flushes in scan_band_candidates.
        let mut cap_reads = Vec::new();
        for (idx, pos) in [160usize, 165, 170, 175].into_iter().enumerate() {
            let mlen = 25 + idx * 2;
            let mut seq = ref_bytes[pos - 1..pos - 1 + mlen].to_vec();
            seq.extend_from_slice(b"TTTTTTTT");
            // Candidate comes FIRST at `pos` (prefix_len == 0), followed by 12 short 20M reads.
            cap_reads.push(mk(
                &format!("cap_cand_{idx}"),
                pos,
                Flags::empty(),
                &[(mlen, Kind::Match), (8, Kind::SoftClip)],
                seq,
            ));
            let short_count = if idx < 3 { 12usize } else { 0usize };
            for s_idx in 0..short_count {
                cap_reads.push(mk(
                    &format!("cap_short_{idx}_{s_idx}"),
                    pos,
                    Flags::empty(),
                    &[(20, Kind::Match)],
                    ref_bytes[pos - 1..pos - 1 + 20].to_vec(),
                ));
            }
        }
        let bam_cap = dir.path().join("scen_cap.bam");
        write_test_bam(&bam_cap, "chr1", ref_len, &cap_reads);
        let cfg_cap = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: bam_cap.to_string_lossy().into_owned(),
            sample: "S".to_string(),
            realign: 0,
            threads: 2,
            ..Default::default()
        };
        let bam_cap_str = bam_cap.to_string_lossy().into_owned();
        match scan_band_candidates(
            &bam_cap_str,
            0,
            &reg_small,
            1,
            101,
            200,
            20,
            4_096,
            &cfg_cap,
        )
        .unwrap()
        {
            BandScan::Candidates {
                groups, candidates, ..
            } => {
                assert_eq!(candidates.len(), 4);
                assert_eq!(groups.len(), 4);
                for (gi, g) in groups.iter().enumerate() {
                    assert_eq!(
                        g.capacity(),
                        0,
                        "group {gi} with cur_group_max_prefix == 0 must shrink_to_fit() trailing short-read capacity"
                    );
                }
            }
            BandScan::FallbackSequential => panic!("expected Candidates at 4096-byte cap"),
        }
        // 4 candidates with realign=0 cost 4 * (size_of::<BandCandidate>() + 2*8) bytes;
        // set tight_cap = 4 * cand_cost + 3 * size_of::<Vec<i32>>() + 20 so mid-band flushes 0..3
        // and the 4th candidate's initial Vec<i32> push (cap=4 -> 16 bytes) fit, while the 4th
        // (terminal) group flush (+24 bytes > +20) triggers FallbackSequential!
        let single_cand_cost = std::mem::size_of::<BandCandidate>()
            + 2 * std::mem::size_of::<(u32, noodles::sam::alignment::record::cigar::op::Kind)>();
        let tight_cap = 4 * single_cand_cost + 3 * std::mem::size_of::<Vec<i32>>() + 20;
        assert!(
            matches!(
                scan_band_candidates(
                    &bam_cap_str,
                    0,
                    &reg_small,
                    1,
                    101,
                    200,
                    20,
                    tight_cap,
                    &cfg_cap
                )
                .unwrap(),
                BandScan::FallbackSequential
            ),
            "terminal group flush must charge Vec<i32> + retained capacity and trigger FallbackSequential"
        );

        // Scenario C: AR-05 Lazy 2-bit ACGT + 'N' side-map 12-mer index across >128 KiB parent region
        // Construct chimeric 3' soft-clipped reads so parent_misses >= 2 exercises LazySeed12Index!
        let rc12 = |kmer: &[u8; 12]| -> Vec<u8> {
            let mut v = kmer.to_vec();
            crate::util::reverse_complement(&mut v);
            v
        };
        let reg_wide = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(200_000),
            gene: "G".to_string(),
            amplicon: None,
        };
        let tiles_wide = crate::regions::tile(&reg_wide, 50_000, 500);
        // Seed cur_max = 100_000 with an ultra-long read at pos 10 so 2 * cur_max = 200_000 > 128 KiB,
        // forcing BoundedParentRefScanner::unique_seed12_pos past the 128 KiB window fast path!
        //Wait: let's instead put a 70_000M read at pos 10 (2 * 70_000 = 140_000 > 131_072!) AND chimeric reads of 70_010 bp?
        // Even simpler: at pos 149_950, cur_max = 40, window_bases covers [145_814..=200_000], and a seed with local_hits == 1
        // ALWAYS triggers a parent-wide check in BoundedParentRefScanner!
        // Yes! Look at L912-932: local_hits == 0 or >= 2 returns early, while local_hits == 1 MUST scan parent-wide!
        let mut seed_reads = Vec::new();
        seed_reads.push(mk(
            "seed_init_30m",
            100,
            Flags::empty(),
            &[(30, Kind::Match)],
            ref_bytes[99..129].to_vec(),
        ));
        // Miss #1 (parent_misses == 1): repeated 12-mer CCCGGGTTTAAA (1 hit in local window around 190_000, 2nd hit at 100!) -> NOT stripped (stays 35+14=49)
        let mut r_rep = ref_bytes[189_949..189_984].to_vec();
        r_rep.extend_from_slice(&rc12(b"CCCGGGTTTAAA"));
        r_rep.extend_from_slice(b"GG");
        seed_reads.push(mk(
            "chim_rep_49",
            189_950,
            Flags::empty(),
            &[(35, Kind::Match), (14, Kind::SoftClip)],
            r_rep,
        ));
        // Miss #2 (parent_misses == 2 -> builds LazySeed12Index!): unique N-bearing 12-mer ACGTNACGTACG at 150_000 -> stripped from 40+14=54 down to 40!
        let mut r_n12 = ref_bytes[149_959..149_999].to_vec();
        r_n12.extend_from_slice(&rc12(b"ACGTNACGTACG"));
        r_n12.extend_from_slice(b"GG");
        seed_reads.push(mk(
            "chim_unique_n_54_stripped_to_40",
            149_960,
            Flags::empty(),
            &[(40, Kind::Match), (14, Kind::SoftClip)],
            r_n12,
        ));
        // Miss #3 (parent_misses == 3 -> queries built LazySeed12Index!): unique ACGT 12-mer TTTGGGCCCAAA at 150_050 -> stripped from 42+14=56 down to 42!
        let mut r_acgt12 = ref_bytes[150_009..150_051].to_vec();
        r_acgt12.extend_from_slice(&rc12(b"TTTGGGCCCAAA"));
        r_acgt12.extend_from_slice(b"GG");
        seed_reads.push(mk(
            "chim_unique_acgt_56_stripped_to_42",
            150_010,
            Flags::empty(),
            &[(42, Kind::Match), (14, Kind::SoftClip)],
            r_acgt12,
        ));
        seed_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        let bam_seed = dir.path().join("scen_seed.bam");
        write_test_bam(&bam_seed, "chr1", ref_len, &seed_reads);
        let cfg_seed = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: bam_seed.to_string_lossy().into_owned(),
            sample: "S".to_string(),
            threads: 4,
            ..Default::default()
        };
        let bam_seed_paths = vec![bam_seed.to_string_lossy().into_owned()];
        let seq_seed = scan_multi_tile_max_read_lengths(
            &bam_seed_paths,
            &reg_wide,
            &tiles_wide,
            &cfg_seed,
            &chr_lens,
            0,
        )
        .unwrap();
        let par_seed = scan_multi_regions_max_read_lengths(
            &cfg_seed.bam,
            &bam_seed_paths,
            std::slice::from_ref(&reg_wide),
            std::slice::from_ref(&tiles_wide),
            &[0],
            &[0],
            &cfg_seed,
            &chr_lens,
            50_000,
            MAX_BAND_CANDIDATE_BYTES,
        )
        .unwrap();
        assert_eq!(
            seq_seed.1, 49,
            "unique N-12mer (54->40) and unique ACGT-12mer (56->42) must strip 3' clip while repeated 12mer stays 49"
        );
        assert_eq!(&par_seed[0], &seq_seed);

        // Two-region multi-band run: each region's scanner must evict its 4 MiB LazySeed12Index,
        // memo, and window_bases immediately after its final band for each BAM!
        reset_prescan_scanner_cache_metrics();
        let two_regs = [reg_wide.clone(), reg_wide.clone()];
        let two_tiles = [tiles_wide.clone(), tiles_wide.clone()];
        let par_two = scan_multi_regions_max_read_lengths(
            &cfg_seed.bam,
            &bam_seed_paths,
            &two_regs,
            &two_tiles,
            &[0, 1],
            &[0, 0],
            &cfg_seed,
            &chr_lens,
            50_000,
            MAX_BAND_CANDIDATE_BYTES,
        )
        .unwrap();
        assert_eq!(&par_two[0], &seq_seed);
        assert_eq!(&par_two[1], &seq_seed);
        let (peak_cached, final_cached) = prescan_scanner_cache_metrics();
        assert!(
            peak_cached <= 1,
            "at most 1 region scanner may hold transient caches concurrently, got {peak_cached}"
        );
        assert_eq!(
            final_cached, 0,
            "all region scanners must evict transient caches after their final band"
        );

        // Direct AR-05 invariant check on BoundedParentRefScanner:
        // 1st parent miss keeps seed12_index == None; 2nd parent miss lazily populates seed12_index.
        let mut direct_scanner = BoundedParentRefScanner::new(&reg_wide, &chr_lens, &cfg_seed);
        let _ = direct_scanner
            .slice_for_read(189_950, 190_000, 189_900, 190_050)
            .unwrap();
        assert_eq!(
            direct_scanner
                .unique_seed12_pos(b"CCCGGGTTTAAA", 189_950, 190_000, 50, 50)
                .unwrap(),
            None
        );
        assert_eq!(direct_scanner.parent_misses, 1);
        assert!(
            direct_scanner.seed12_index.is_none(),
            "1st parent miss must NOT allocate 4 MiB seed12_index"
        );
        let _ = direct_scanner
            .slice_for_read(149_960, 150_020, 149_910, 150_070)
            .unwrap();
        assert_eq!(
            direct_scanner
                .unique_seed12_pos(b"ACGTNACGTACG", 149_960, 150_020, 54, 50)
                .unwrap(),
            Some(150_000)
        );
        assert_eq!(direct_scanner.parent_misses, 2);
        assert!(
            direct_scanner.seed12_index.is_some(),
            "2nd parent miss MUST lazily populate seed12_index"
        );
        assert_eq!(
            direct_scanner
                .unique_seed12_pos(b"TTTGGGCCCAAA", 150_010, 150_070, 56, 50)
                .unwrap(),
            Some(150_050)
        );
        let saved_intervals_len = direct_scanner.loaded_intervals.len();
        assert!(saved_intervals_len > 0);
        direct_scanner.evict_transient_caches();
        assert!(direct_scanner.seed12_index.is_none());
        assert_eq!(direct_scanner.parent_misses, 0);
        assert_eq!(direct_scanner.seed12_memo.capacity(), 0);
        assert!(direct_scanner.window_bases.is_empty());
        assert!(direct_scanner.window_interval_idx.is_none());
        assert_eq!(
            direct_scanner.loaded_intervals.len(),
            saved_intervals_len,
            "loaded_intervals metadata must remain intact for subsequent colon-joined BAMs"
        );
        assert_eq!(
            direct_scanner
                .unique_seed12_pos(b"TTTGGGCCCAAA", 150_010, 150_070, 56, 50)
                .unwrap(),
            Some(150_050)
        );
    }

    #[test]
    fn test_vcf_all_alleles_end_to_end_spill_tiling_and_compat_off_bounds() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
        use noodles::sam::alignment::record_buf::{Cigar, Data};
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let ref_len = 300usize;
        let motif = b"ACGTAGCTTGCAACGTACGTAGCT";
        let mut ref_bytes: Vec<u8> = (0..ref_len).map(|i| motif[i % motif.len()]).collect();
        ref_bytes[99] = b'A'; // 1-based pos 100

        let fasta_path = dir.path().join("all_alleles_ref.fa");
        let fai_path = dir.path().join("all_alleles_ref.fa.fai");
        std::fs::write(
            &fasta_path,
            format!(">chr1\n{}\n", String::from_utf8(ref_bytes.clone()).unwrap()),
        )
        .unwrap();
        std::fs::write(
            &fai_path,
            format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
        )
        .unwrap();

        let mk_read = |name: &str, start_1: usize, seq: &[u8], rev: bool, nm: i32| -> RecordBuf {
            let flags = if rev {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            let cigar: Cigar = [Op::new(Kind::Match, seq.len())].into_iter().collect();
            let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(nm))]
                .into_iter()
                .collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.to_vec().into())
                .set_quality_scores(vec![38u8; seq.len()].into())
                .set_data(data)
                .build()
        };

        // Construct 20 reads across chr1:100:
        //   9 reads -> 'G' (AF = 0.4500)
        //   4 reads -> 'C' (AF = 0.2000, first-seen tie)
        //   4 reads -> 'T' (AF = 0.2000, second-seen tie)
        //   3 reads -> 'A' (REF)
        let mut tumor_reads = Vec::new();
        let mut normal_reads = Vec::new();
        for idx in 0..20usize {
            let start_1 = 80 + (idx % 6);
            let mut seq = ref_bytes[(start_1 - 1)..(start_1 - 1 + 45)].to_vec();
            let rev = idx % 2 == 1;
            normal_reads.push(mk_read(&format!("norm_{idx}"), start_1, &seq, rev, 0));
            let alt_base = if idx < 9 {
                Some(b'G')
            } else if idx < 13 {
                Some(b'C')
            } else if idx < 17 {
                Some(b'T')
            } else {
                None
            };
            if let Some(b) = alt_base {
                seq[100 - start_1] = b;
                tumor_reads.push(mk_read(&format!("tum_{idx}"), start_1, &seq, rev, 1));
            } else {
                tumor_reads.push(mk_read(&format!("tum_ref_{idx}"), start_1, &seq, rev, 0));
            }
        }
        tumor_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        normal_reads.sort_by_key(|r| r.alignment_start().unwrap().get());

        let tumor_bam = dir.path().join("tum.bam");
        let normal_bam = dir.path().join("norm.bam");
        write_test_bam(&tumor_bam, "chr1", ref_len, &tumor_reads);
        write_test_bam(&normal_bam, "chr1", ref_len, &normal_reads);

        // Simple mode: vcf_all_alleles = false emits 1 allele ("G"); vcf_all_alleles = true emits 3 ("G", "C", "T")
        // across both untiled and split-tiled + disk-spilled runs!
        let simple_base = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: tumor_bam.to_string_lossy().into_owned(),
            region: Some("chr1:50-200".to_string()),
            threads: 1,
            ..Default::default()
        };
        let mut buf_single = Vec::new();
        run_with_writer(&simple_base, &mut buf_single).unwrap();
        let single_alts: Vec<String> = String::from_utf8(buf_single)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').nth(4).unwrap().to_string())
            .collect();
        assert_eq!(single_alts, vec!["G".to_string()]);

        let mut simple_all_untiled = simple_base.clone();
        simple_all_untiled.vcf_all_alleles = true;
        let mut buf_all_untiled = Vec::new();
        run_with_writer(&simple_all_untiled, &mut buf_all_untiled).unwrap();
        let all_alts: Vec<String> = String::from_utf8(buf_all_untiled.clone())
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').nth(4).unwrap().to_string())
            .collect();
        assert_eq!(
            all_alts,
            vec!["G".to_string(), "C".to_string(), "T".to_string()]
        );

        // Split-tile + forced disk spill must match untiled byte-for-byte!
        struct ResetSpillGuard;
        impl Drop for ResetSpillGuard {
            fn drop(&mut self) {
                TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(None));
            }
        }
        let _guard = ResetSpillGuard;
        TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(Some(1)));

        let mut simple_all_tiled = simple_all_untiled.clone();
        simple_all_tiled.tile_size = Some(40);
        let mut buf_all_tiled = Vec::new();
        run_with_writer(&simple_all_tiled, &mut buf_all_tiled).unwrap();
        assert_eq!(
            String::from_utf8(buf_all_tiled).unwrap(),
            String::from_utf8(buf_all_untiled).unwrap()
        );

        // Somatic mode: vcf_all_alleles = true untiled vs split-tiled + forced disk spill
        TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(None));
        let som_untiled_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: format!("{}|{}", tumor_bam.display(), normal_bam.display()),
            region: Some("chr1:50-200".to_string()),
            vcf_all_alleles: true,
            threads: 1,
            ..Default::default()
        };
        let mut som_untiled_buf = Vec::new();
        run_with_writer(&som_untiled_cfg, &mut som_untiled_buf).unwrap();
        let som_alts: Vec<String> = String::from_utf8(som_untiled_buf.clone())
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').nth(4).unwrap().to_string())
            .collect();
        assert_eq!(
            som_alts,
            vec!["G".to_string(), "C".to_string(), "T".to_string()]
        );

        TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(Some(1)));
        let mut som_tiled_cfg = som_untiled_cfg.clone();
        som_tiled_cfg.tile_size = Some(40);
        let mut som_tiled_buf = Vec::new();
        run_with_writer(&som_tiled_cfg, &mut som_tiled_buf).unwrap();
        assert_eq!(
            String::from_utf8(som_tiled_buf).unwrap(),
            String::from_utf8(som_untiled_buf).unwrap()
        );
        TEST_VCF_SPILL_BYTES_OVERRIDE.with(|c| c.set(None));

        // Amplicon mode: vcf_all_alleles = true emits all 3 alleles ("G", "C", "T") at chr1:100
        let amp_bed = dir.path().join("amp_all.bed");
        std::fs::write(&amp_bed, "chr1\t79\t130\tG1\t0\t+\t85\t120\n").unwrap();
        let amp_all_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: tumor_bam.to_string_lossy().into_owned(),
            bed: Some(amp_bed.to_string_lossy().into_owned()),
            amplicon: Some("10:0.95".to_string()),
            zero_based: true,
            zero_based_defined: true,
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 6,
            col_seg_end: 7,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            vcf_all_alleles: true,
            threads: 1,
            ..Default::default()
        };
        let mut amp_all_buf = Vec::new();
        run_with_writer(&amp_all_cfg, &mut amp_all_buf).unwrap();
        let amp_alts: Vec<String> = String::from_utf8(amp_all_buf)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').nth(4).unwrap().to_string())
            .collect();
        assert_eq!(
            amp_alts,
            vec!["G".to_string(), "C".to_string(), "T".to_string()]
        );
    }

    #[test]
    fn test_spillable_all_alleles_associative_merge_deduper_bounds_and_live_duprate_prescan() {
        use crate::output::vcf::SingleVcfEvent;
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        // 1. Direct SpillableVcfAccumulator with vcf_all_alleles = true:
        //    Compare forced multi-pass disk spill (`with_limits(128, 2)`) against unspilled (`usize::MAX`):
        //    - Multi-allelic ordering `(start_pos ASC, af_4dp DESC, seq ASC)`
        //    - `%seen` deduplication on `(start_pos, end_pos, ref, alt)` keeping highest-AF / earliest-seq
        //    - `-0.0`, `NaN`, and `+0.0` AF canonicalization (tie-breaking strictly by `seq ASC`)
        //    - `SingleVcfEvent::{Skip, AmpBiasSnvClusterProbe, SvSplitreadFlush}` `%seen` fidelity!
        let mk_all_cand = |pos: i32,
                           end: i32,
                           r: &str,
                           a: &str,
                           af: f64,
                           info: &str,
                           ev_kind: u8|
         -> RawVcfCandidate {
            let event = match ev_kind {
                0 => SingleVcfEvent::Record(mk_test_single_vcf_rec(
                    "chr1", pos, r, a, "PASS", info, true, true, false,
                )),
                1 => SingleVcfEvent::Skip,
                2 => SingleVcfEvent::AmpBiasSnvClusterProbe { start: pos },
                _ => SingleVcfEvent::SvSplitreadFlush {
                    cluster_probe_start: Some(pos),
                },
            };
            RawVcfCandidate {
                start_pos: pos,
                af_4dp: af,
                event,
                all_alleles: Some(AllAllelesMeta::boxed(end, r, a, 0)),
            }
        };

        let feed = vec![
            // Locus 100: multi-allelic + %seen duplicates across spill files
            mk_all_cand(100, 100, "A", "T", 0.2000, "tie_first_T", 0),
            mk_all_cand(100, 100, "A", "G", 0.2500, "old_lower_G", 0),
            mk_all_cand(100, 100, "A", "C", 0.2000, "tie_second_C", 0),
            mk_all_cand(100, 100, "A", "G", 0.4500, "winner_higher_G", 0),
            mk_all_cand(100, 100, "A", "G", 0.4500, "dup_later_tie_G", 0),
            // Distinct end_pos (e.g. different symbolic DEL span) at same start_pos=100 is NOT suppressed by %seen!
            mk_all_cand(100, 150, "A", "<DEL>", 0.3000, "del_150", 0),
            mk_all_cand(100, 180, "A", "<DEL>", 0.3000, "del_180", 0),
            // Locus 120: higher-AF Skip (e.g. failed --pass-only) suppresses lower-AF PASS of SAME allele via %seen,
            // WITHOUT suppressing a distinct allele at 120!
            mk_all_cand(120, 120, "C", "G", 0.3000, "pass_lower_CG", 0),
            mk_all_cand(120, 120, "C", "G", 0.7000, "skip_higher_CG", 1),
            mk_all_cand(120, 120, "C", "A", 0.2500, "distinct_CA_survives", 0),
            // Locus 140 & 144: AmpBiasSnvClusterProbe and SvSplitreadFlush roundtrip + %seen dedup
            mk_all_cand(140, 140, "G", "T", 0.5000, "snv_140", 0),
            mk_all_cand(144, 144, "T", "A", 0.6000, "probe_144", 2),
            mk_all_cand(144, 144, "T", "A", 0.2000, "shadowed_by_probe_144", 0),
            mk_all_cand(160, 160, "A", "C", 0.5000, "snv_160", 0),
            mk_all_cand(162, 190, "C", "<DEL>", 0.4000, "sv_flush_162", 3),
            // Locus 200: -0.0, NaN, and +0.0 AF canonicalization -> preserve strict seq ASC order!
            mk_all_cand(200, 200, "A", "C", -0.0, "zero_neg_first", 0),
            mk_all_cand(200, 200, "A", "G", f64::NAN, "zero_nan_second", 0),
            mk_all_cand(200, 200, "A", "T", 0.0, "zero_pos_third", 0),
        ];

        let run_acc = |max_bytes: usize, max_fanin: usize| -> (usize, String) {
            let mut acc: SpillableVcfAccumulator<RawVcfCandidate> =
                SpillableVcfAccumulator::with_limits(max_bytes, max_fanin);
            acc.vcf_all_alleles = true;
            for item in feed.clone() {
                acc.insert("chr1", item).unwrap();
            }
            let spills = acc.spilled_runs.get("chr1").map_or(0, Vec::len);
            let cfg = crate::config::Config {
                vcf_all_alleles: true,
                vcf_cluster_dist: Some(crate::config::VcfThreshold::new(10)),
                ..Default::default()
            };
            let mut out = Vec::new();
            emit_single_vcf_accumulator(acc, &cfg, &mut out).unwrap();
            (spills, String::from_utf8(out).unwrap())
        };

        let (unspilled_runs, unspilled_text) = run_acc(usize::MAX, 64);
        assert_eq!(unspilled_runs, 0);
        let (spilled_runs, spilled_text) = run_acc(128, 2);
        assert!(
            spilled_runs >= 5,
            "expected >= 5 spill runs to force multi-pass max_fanin=2 merge, got {spilled_runs}"
        );
        assert_eq!(
            spilled_text, unspilled_text,
            "multi-pass spilled accumulator must match unspilled accumulator byte-for-byte"
        );

        let info_tags: Vec<&str> = unspilled_text
            .lines()
            .map(|l| l.split('\t').nth(7).unwrap())
            .collect();
        assert_eq!(
            info_tags,
            vec![
                "winner_higher_G",
                "del_150",
                "del_180",
                "tie_first_T",
                "tie_second_C",
                "distinct_CA_survives",
                "snv_140",
                "snv_160",
                "zero_neg_first",
                "zero_nan_second",
                "zero_pos_third",
            ]
        );
        // Verify probe_144 clustered snv_140 to Cluster10bp!
        let snv_140_line = unspilled_text
            .lines()
            .find(|l| l.contains("snv_140"))
            .unwrap();
        assert_eq!(snv_140_line.split('\t').nth(6).unwrap(), "Cluster10bp");

        // Reject corrupt `all_alleles` boolean tag (byte 2) cleanly with InvalidData
        let mut bad_aa = Vec::new();
        write_spill_i32(&mut bad_aa, 100).unwrap();
        write_spill_f64(&mut bad_aa, 0.5).unwrap();
        write_spill_u8(&mut bad_aa, 0).unwrap(); // SingleVcfEvent::Skip
        write_spill_u8(&mut bad_aa, 2).unwrap(); // invalid all_alleles bool byte
        assert_eq!(
            RawVcfCandidate::read_from(&mut bad_aa.as_slice())
                .unwrap_err()
                .kind(),
            std::io::ErrorKind::InvalidData
        );

        // 2. SplitVarDeduper<RawVcfCandidate> cross-tile boundary ownership for:
        //    - left-anchored deletion at `tile2.start - 1` (`100_000`) called only by Tile 2 `[100_001, 200_000]`
        //    - right-shifted `-3` indel at `100_004 > tile1.end` (`100_000`) called by both Tile 1 and Tile 2
        //      (Tile 2's owned copy wins) vs called only by Tile 1 (`100_008`, flushed when Tile 2 arrives)!
        let mk_cand_row = |pos: i32, end: i32, r: &str, a: &str, tag: &str| SplitVarRow {
            id: SplitVarIdentity {
                origin_pos: pos,
                start_pos: pos,
                end_pos: end,
                ref_allele: r.to_string(),
                var_allele: a.to_string(),
                null_record: false,
                companion_kind: 0,
            },
            is_sv: false,
            payload: mk_all_cand(pos, end, r, a, 0.4000, tag, 0),
        };
        let mut vcf_dedup: SplitVarDeduper<RawVcfCandidate> = SplitVarDeduper::default();
        let mut owned_tags = Vec::new();
        vcf_dedup
            .accept_tile(
                vec![
                    mk_cand_row(100_004, 100_004, "G", "GTT", "tile1_halo_100004"),
                    mk_cand_row(100_008, 100_008, "T", "TAA", "tile1_only_shifted_100008"),
                ],
                true,
                p(1),
                p(100_000),
                p(1),
                p(200_000),
                |c| {
                    if let SingleVcfEvent::Record(rec) = c.event {
                        owned_tags.push(rec.as_str().split('\t').nth(7).unwrap().to_string());
                    }
                    Ok(())
                },
            )
            .unwrap();
        assert!(owned_tags.is_empty());
        vcf_dedup
            .accept_tile(
                vec![
                    mk_cand_row(
                        100_000,
                        100_001,
                        "CA",
                        "C",
                        "tile2_left_anchored_del_100000",
                    ),
                    mk_cand_row(100_004, 100_004, "G", "GTT", "tile2_owner_100004"),
                ],
                true,
                p(100_001),
                p(200_000),
                p(1),
                p(200_000),
                |c| {
                    if let SingleVcfEvent::Record(rec) = c.event {
                        owned_tags.push(rec.as_str().split('\t').nth(7).unwrap().to_string());
                    }
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(
            owned_tags,
            vec![
                "tile1_only_shifted_100008",
                "tile2_left_anchored_del_100000",
                "tile2_owner_100004",
            ]
        );

        // 3. Multi-interval overlapping BED `[100, 200]` + `[180, 300]` interval_set_contains & merge_i32_intervals
        let merged = merge_i32_intervals(vec![(180, 300), (100, 200), (0, 5), (400, 350)]);
        assert_eq!(merged, vec![(1, 5), (100, 300)]);
        assert!(!interval_set_contains(&merged, 0));
        assert!(!interval_set_contains(&merged, -1));
        assert!(interval_set_contains(&merged, 1));
        assert!(interval_set_contains(&merged, 5));
        assert!(!interval_set_contains(&merged, 99));
        assert!(interval_set_contains(&merged, 205));
        assert!(!interval_set_contains(&merged, 301));

        // 4. Parent-prescan `live_duprate` parity across multi-tile region + colon-joined BAMs (`-t`):
        //    Verify `scan_multi_tile_max_read_lengths`, `scan_multi_regions_max_read_lengths`
        //    (both `BandScan::Candidates` and `BandScan::FallbackSequential`), and `PreparedTileSeed`
        //    compute exact parent-region `(total_reads, duplicate_reads)` matching untiled `RecordPreprocessor`!
        let dir = tempfile::TempDir::new().unwrap();
        let ref_len = 1_000usize;
        let ref_bytes = vec![b'A'; ref_len];
        let fasta_path = dir.path().join("dup_ref.fa");
        let fai_path = dir.path().join("dup_ref.fa.fai");
        std::fs::write(
            &fasta_path,
            format!(">chr1\n{}\n", String::from_utf8(ref_bytes.clone()).unwrap()),
        )
        .unwrap();
        std::fs::write(
            &fai_path,
            format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
        )
        .unwrap();
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr1".to_string(), ref_len);

        let mk_unpaired = |name: &str, start_1: usize, len: usize, sc: usize| -> RecordBuf {
            let mut ops = vec![Op::new(Kind::Match, len)];
            if sc > 0 {
                ops.push(Op::new(Kind::SoftClip, sc));
            }
            let cigar: Cigar = ops.into_iter().collect();
            let total_len = len + sc;
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(vec![b'A'; total_len].into())
                .set_quality_scores(vec![38u8; total_len].into())
                .build()
        };

        // Unpaired reads have mate_alignment_start = 0 (< 10), so identical alignment_start
        // in the same BAM triggers RecordPreprocessor duplicate_reads under `-t` (`dedup = true`)!
        let bam1_reads = vec![
            mk_unpaired("b1_r1", 120, 40, 0),
            mk_unpaired("b1_r1_dup1", 120, 40, 6),
            mk_unpaired("b1_r1_dup2", 120, 45, 0),
            mk_unpaired("b1_r2", 310, 50, 8),
            mk_unpaired("b1_r3", 520, 40, 0),
            mk_unpaired("b1_r3_dup1", 520, 40, 0),
        ];
        let bam2_reads = vec![
            mk_unpaired("b2_r1", 210, 35, 0),
            mk_unpaired("b2_r1_dup1", 210, 35, 0),
            mk_unpaired("b2_r2", 610, 45, 10),
        ];
        let bam_p1 = dir.path().join("dup_p1.bam");
        let bam_p2 = dir.path().join("dup_p2.bam");
        write_test_bam(&bam_p1, "chr1", ref_len, &bam1_reads);
        write_test_bam(&bam_p2, "chr1", ref_len, &bam2_reads);

        let colon_paths = vec![
            bam_p1.to_string_lossy().into_owned(),
            bam_p2.to_string_lossy().into_owned(),
        ];
        let dup_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: colon_paths.join(":"),
            dedup: true,
            compat: crate::config::COMPAT_OFF,
            tile_size: Some(200),
            threads: 4,
            ..Default::default()
        };
        let parent_reg = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(100),
            end: crate::types::Pos1(700),
            gene: "G".to_string(),
            amplicon: None,
        };
        let reg_tiles = crate::regions::tile(&parent_reg, 200, 50);
        assert_eq!(reg_tiles.len(), 4);

        // Ground-truth untiled RecordPreprocessor counts across colon-joined BAMs
        let mut untiled_pre = crate::bam::RecordPreprocessor::new();
        for bp in &colon_paths {
            untiled_pre.reset_for_next_bam();
            let mut feed = crate::bam::query_region_iter(
                Path::new(bp),
                "chr1",
                parent_reg.start.to_zero_based(),
                crate::types::Pos0(parent_reg.end.0),
                &dup_cfg,
            )
            .unwrap();
            let mut rec = crate::bam::SamRecord::new();
            while feed.next_into(&mut rec).unwrap() {
                let _ = untiled_pre.preprocess_record(&rec, &dup_cfg);
            }
        }
        let want_counts = (untiled_pre.total_reads, untiled_pre.duplicate_reads);
        assert_eq!(want_counts, (9, 4));

        let seq_scan = scan_multi_tile_max_read_lengths(
            &colon_paths,
            &parent_reg,
            &reg_tiles,
            &dup_cfg,
            &chr_lens,
            0,
        )
        .unwrap();
        assert_eq!((seq_scan.3, seq_scan.4), want_counts);

        // Parallel multi-band Candidates path (band_bp = 150 -> 5 bands)
        let par_cands = scan_multi_regions_max_read_lengths(
            &dup_cfg.bam,
            &colon_paths,
            std::slice::from_ref(&parent_reg),
            std::slice::from_ref(&reg_tiles),
            &[0],
            &[0],
            &dup_cfg,
            &chr_lens,
            150,
            MAX_BAND_CANDIDATE_BYTES,
        )
        .unwrap();
        assert_eq!((par_cands[0].3, par_cands[0].4), want_counts);

        // Parallel multi-band FallbackSequential path (max_band_candidate_bytes = 32)
        let par_fallback = scan_multi_regions_max_read_lengths(
            &dup_cfg.bam,
            &colon_paths,
            std::slice::from_ref(&parent_reg),
            std::slice::from_ref(&reg_tiles),
            &[0],
            &[0],
            &dup_cfg,
            &chr_lens,
            150,
            32,
        )
        .unwrap();
        assert_eq!((par_fallback[0].3, par_fallback[0].4), want_counts);

        // Verify prepare_tiles_and_prescan populates identical bam1_read_counts on every split tile!
        let (_, seeds) = prepare_tiles_and_prescan(
            &dup_cfg,
            &colon_paths,
            None,
            &chr_lens,
            vec![vec![parent_reg]],
            None,
        )
        .unwrap();
        assert_eq!(seeds.len(), 4);
        for seed in seeds.values() {
            assert_eq!(seed.bam1_read_counts, want_counts);
        }
    }

    #[test]
    fn test_prescan_eqx_band_fast_path_and_replay_coalescing_and_5e5_ties() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let ref_len = 1_200usize;
        let ref_bytes = vec![b'A'; ref_len];
        let fasta_path = dir.path().join("eqx_ref.fa");
        let fai_path = dir.path().join("eqx_ref.fa.fai");
        std::fs::write(
            &fasta_path,
            format!(">chr1\n{}\n", String::from_utf8(ref_bytes).unwrap()),
        )
        .unwrap();
        std::fs::write(
            &fai_path,
            format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
        )
        .unwrap();
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr1".to_string(), ref_len);

        let mk_eqx_read =
            |name: &str, start_1: usize, ops: Vec<Op>, mismatch_idx: Option<usize>| -> RecordBuf {
                let qlen: usize = ops
                    .iter()
                    .filter(|op| {
                        matches!(
                            op.kind(),
                            Kind::Match
                                | Kind::SequenceMatch
                                | Kind::SequenceMismatch
                                | Kind::Insertion
                                | Kind::SoftClip
                        )
                    })
                    .map(|op| op.len())
                    .sum();
                let mut seq = vec![b'A'; qlen];
                if let Some(mi) = mismatch_idx {
                    seq[mi] = b'C';
                }
                let cigar: Cigar = ops.into_iter().collect();
                RecordBuf::builder()
                    .set_name(name)
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(start_1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![40u8; qlen].into())
                    .build()
            };

        // 1. `scan_band_candidates` pure `M/=/X` fast-path on `150=` and `74=1X75=`:
        //    60 reads of `150=` in band 0 and 60 reads of `74=1X75=` in band 1 with a tight
        //    `max_band_candidate_bytes = 2048` (holds 1 initial 150 bp candidate, would hit
        //    `FallbackSequential` if `local_min_max` were not raised to 150!).
        let mut eqx_reads = Vec::new();
        for i in 0..60usize {
            eqx_reads.push(mk_eqx_read(
                &format!("eq150_{i}"),
                100 + i,
                vec![Op::new(Kind::SequenceMatch, 150)],
                None,
            ));
        }
        for i in 0..60usize {
            eqx_reads.push(mk_eqx_read(
                &format!("eqx150_{i}"),
                500 + i,
                vec![
                    Op::new(Kind::SequenceMatch, 74),
                    Op::new(Kind::SequenceMismatch, 1),
                    Op::new(Kind::SequenceMatch, 75),
                ],
                Some(74),
            ));
        }
        let eqx_bam = dir.path().join("eqx_band.bam");
        write_test_bam(&eqx_bam, "chr1", ref_len, &eqx_reads);

        let eqx_reg = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(100),
            end: crate::types::Pos1(900),
            gene: "G".to_string(),
            amplicon: None,
        };
        let eqx_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: eqx_bam.to_string_lossy().into_owned(),
            realign: 1,
            minmatch: 100,
            compat: crate::config::COMPAT_OFF,
            ..Default::default()
        };
        let scan_b0 =
            scan_band_candidates(&eqx_cfg.bam, 0, &eqx_reg, 0, 100, 400, 0, 2_048, &eqx_cfg)
                .unwrap();
        match scan_b0 {
            BandScan::Candidates { candidates, .. } => {
                assert_eq!(
                    candidates.len(),
                    1,
                    "150= fast-path must raise local_min_max=150 on first read and skip remaining 59"
                );
            }
            BandScan::FallbackSequential => {
                panic!("expected BandScan::Candidates on 150= band under COMPAT_OFF, got FallbackSequential");
            }
        }

        let scan_b1 =
            scan_band_candidates(&eqx_cfg.bam, 0, &eqx_reg, 1, 401, 900, 0, 2_048, &eqx_cfg)
                .unwrap();
        match scan_b1 {
            BandScan::Candidates { candidates, .. } => {
                assert_eq!(
                    candidates.len(),
                    1,
                    "74=1X75= fast-path must raise local_min_max=150 on first read and skip remaining 59"
                );
            }
            BandScan::FallbackSequential => {
                panic!("expected BandScan::Candidates on 74=1X75= band under COMPAT_OFF, got FallbackSequential");
            }
        }

        // 2. `replay_prescan_candidate` coalesces `15S125=10X` BEFORE `CigarModifier` identically to `CigarParser`!
        let mut sclip_seq = vec![b'A'; 150];
        for b in &mut sclip_seq[..15] {
            *b = b'T';
        }
        for b in &mut sclip_seq[140..150] {
            *b = b'G';
        }
        let orig_cigar = vec![
            (15, Kind::SoftClip),
            (125, Kind::SequenceMatch),
            (10, Kind::SequenceMismatch),
        ];
        let tiles = crate::regions::tile(&eqx_reg, 300, 50);
        let mut steps_per_tile = vec![Vec::new(); tiles.len()];
        let mut cur_max = 0i32;
        let mut scanner = BoundedParentRefScanner::new(&eqx_reg, &chr_lens, &eqx_cfg);
        let mut cigar_elements = Vec::new();
        let mut cigar_str = String::new();
        let mut replay_seq = sclip_seq.clone();
        let mut replay_qual = vec![40u8; 150];

        let mut replay_cfg = eqx_cfg.clone();
        replay_cfg.minmatch = 130;
        replay_prescan_candidate(
            0,
            1,
            120,
            255,
            0,
            false,
            &orig_cigar,
            &mut replay_seq,
            &mut replay_qual,
            &[],
            &tiles,
            &mut steps_per_tile,
            &mut cur_max,
            &mut scanner,
            &mut cigar_elements,
            &mut cigar_str,
            &replay_cfg,
        )
        .unwrap();
        assert_eq!(
            cur_max, 150,
            "replay_prescan_candidate must coalesce 15S125=10X before CigarModifier and record max_read_length = 150"
        );
        assert!(!steps_per_tile[0].is_empty());

        // Verify end-to-end sequential + parallel multi-band prescan agree on eqx_bam (max_rl = 150)
        let bams = vec![eqx_cfg.bam.clone()];
        let seq_eqx =
            scan_multi_tile_max_read_lengths(&bams, &eqx_reg, &tiles, &eqx_cfg, &chr_lens, 0)
                .unwrap();
        assert_eq!(seq_eqx.1, 150);
        let mut par_eqx_cfg = eqx_cfg.clone();
        par_eqx_cfg.threads = 4;
        let par_eqx = scan_multi_regions_max_read_lengths(
            &par_eqx_cfg.bam,
            &bams,
            std::slice::from_ref(&eqx_reg),
            std::slice::from_ref(&tiles),
            &[0],
            &[0],
            &par_eqx_cfg,
            &chr_lens,
            300,
            2_048,
        )
        .unwrap();
        assert_eq!(par_eqx[0].0, seq_eqx.0);
        assert_eq!(par_eqx[0].1, 150);

        // 3. `canonical_af_4dp` and `select_paired_rows_compat` on `5e-5` underflow tie
        let tie_4dp = f64::from_bits(0x3f0a_36e2_eb1c_432d);
        assert_eq!(canonical_af_4dp(tie_4dp, false), 0.0);
        assert_eq!(canonical_af_4dp(tie_4dp, true), 0.0001);
        let paired_vj =
            select_paired_rows_compat(vec![sv(100, 0.0, "A"), sv(100, tie_4dp, "C")], false);
        assert_eq!(paired_vj[0].variant1.ref_allele, "A");
        let paired_off =
            select_paired_rows_compat(vec![sv(100, 0.0, "A"), sv(100, tie_4dp, "C")], true);
        assert_eq!(paired_off[0].variant1.ref_allele, "C");
    }

    #[test]
    fn test_paired_somatic_amplicon_end_to_end_rss_drop_primer_masking_and_cram_stack() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind, Op};
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
        use noodles::sam::alignment::record_buf::{Cigar, Data};
        use noodles::sam::alignment::RecordBuf;
        use noodles::sam::header::record::value::{
            map::ReferenceSequence as RefSeqMap, Map as HeaderMap,
        };
        use noodles::sam::Header;

        let dir = tempfile::TempDir::new().unwrap();
        let fasta_path = dir.path().join("ref.fa");
        let fai_path = dir.path().join("ref.fa.fai");
        // Non-homopolymer reference so MSI=1 everywhere
        let ref_bases = "ACGTTGCA".repeat(60); // 480 bp
        std::fs::write(&fasta_path, format!(">chr1\n{ref_bases}\n")).unwrap();
        std::fs::write(&fai_path, "chr1\t480\t6\t480\t481\n").unwrap();
        let ref_bytes = ref_bases.as_bytes();

        let mk_read = |name: &str, start_1b: usize, len: usize, muts: &[(usize, u8)], rev: bool| {
            let mut seq = ref_bytes[(start_1b - 1)..(start_1b - 1 + len)].to_vec();
            let mut nm = 0i32;
            for &(pos_1b, alt_b) in muts {
                if pos_1b >= start_1b && pos_1b < start_1b + len {
                    let idx = pos_1b - start_1b;
                    if seq[idx] != alt_b {
                        seq[idx] = alt_b;
                        nm += 1;
                    }
                }
            }
            let cigar: Cigar = [Op::new(Kind::Match, len)].into_iter().collect();
            let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(nm))]
                .into_iter()
                .collect();
            let flags = if rev {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            RecordBuf::builder()
                .set_name(name)
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1b).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![38u8; len].into())
                .set_data(data)
                .build()
        };

        // Two overlapping amplicons in an 8-column 0-based amplicon BED:
        // Amp0: 1-based region 101..=200 (0-based 100..200), insert 111..=190 (0-based 110..190)
        // Amp1: 1-based region 131..=230 (0-based 130..230), insert 141..=220 (0-based 140..220)
        // Overlap insert: 141..=190!
        // Variants planted (avoiding reads ending at identical pos via varied read lengths 98..100 within dist=10):
        // - Pos 155 (ref 'T'): StrongSomatic T>C in Tumor (Amp0 + Amp1), wildtype in Normal (Amp0 low-cov 4x vs Amp1 high-cov 40x -> Normal DP must be 40, NOT 4!)
        // - Pos 165 (ref 'A'): Germline A>G in BOTH Tumor and Normal (Amp0 + Amp1)
        // - Pos 175 (ref 'G'): StrongLOH G>T in Normal ONLY (Amp0 + Amp1), wildtype in Tumor
        // - Pos 105 (in Amp0 5' primer 101..110): Tumor primer artifact -> MUST BE SUPPRESSED!
        // - Pos 225 (in Amp1 3' primer 221..230): Normal primer artifact -> MUST BE SUPPRESSED!
        let amp_bed = dir.path().join("panel.bed");
        std::fs::write(
            &amp_bed,
            "chr1\t100\t200\tEGFR\t0\t+\t110\t190\nchr1\t130\t230\tEGFR\t0\t+\t140\t220\n",
        )
        .unwrap();

        let mut tumor_reads = Vec::new();
        let mut normal_reads = Vec::new();

        // Tumor Amp0 (101..=200, 20 reads: 8 alt at 155 + 105 primer mut, 8 alt at 165, 4 wt)
        for i in 0..20usize {
            let start = 101 + (i % 3);
            let len = 100 - (i % 3); // ends at 200
            let rev = i % 2 == 1;
            let mut muts = Vec::new();
            if i < 8 {
                muts.push((105, b'A'));
                muts.push((155, b'C'));
            } else if i < 16 {
                muts.push((165, b'G'));
            }
            tumor_reads.push(mk_read(&format!("t_a0_{i}"), start, len, &muts, rev));
        }
        // Tumor Amp1 (131..=230, 20 reads: 8 alt at 155, 8 alt at 165, 4 wt)
        for i in 0..20usize {
            let start = 131 + (i % 3);
            let len = 100 - (i % 3);
            let rev = i % 2 == 1;
            let mut muts = Vec::new();
            if i < 8 {
                muts.push((155, b'C'));
            } else if i < 16 {
                muts.push((165, b'G'));
            }
            tumor_reads.push(mk_read(&format!("t_a1_{i}"), start, len, &muts, rev));
        }

        // Normal Amp0 (101..=200, LOW depth = 6 reads: 3 alt at 165, 3 alt at 175, 0 alt at 155 -> cov=6 at 155!)
        for i in 0..6usize {
            let start = 101 + (i % 3);
            let len = 100 - (i % 3);
            let rev = i % 2 == 1;
            let mut muts = Vec::new();
            if i < 3 {
                muts.push((165, b'G'));
            } else {
                muts.push((175, b'T'));
            }
            normal_reads.push(mk_read(&format!("n_a0_{i}"), start, len, &muts, rev));
        }
        // Normal Amp1 (131..=230, HIGH depth = 40 reads: 16 alt at 165, 16 alt at 175 + 225 primer mut, 8 wt -> cov=40 at 155!)
        for i in 0..40usize {
            let start = 131 + (i % 3);
            let len = 100 - (i % 3);
            let rev = i % 2 == 1;
            let mut muts = Vec::new();
            if i < 16 {
                muts.push((165, b'G'));
            } else if i < 32 {
                muts.push((175, b'T'));
                muts.push((225, b'A'));
            }
            normal_reads.push(mk_read(&format!("n_a1_{i}"), start, len, &muts, rev));
        }

        tumor_reads.sort_by_key(|r| r.alignment_start().unwrap());
        normal_reads.sort_by_key(|r| r.alignment_start().unwrap());

        let tumor_bam = dir.path().join("tumor_amp.bam");
        let normal_bam = dir.path().join("normal_amp.bam");
        write_test_bam(&tumor_bam, "chr1", 480, &tumor_reads);
        write_test_bam(&normal_bam, "chr1", 480, &normal_reads);

        // 1. Default COMPAT_VARDICTJAVA_1_8_3 rejects VCF (AstraZeneca-NGS/VarDictJava#378)!
        let base_paired_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: format!("{}|{}", tumor_bam.display(), normal_bam.display()),
            bed: Some(amp_bed.to_string_lossy().into_owned()),
            threads: 1,
            ..Default::default()
        };
        let mut vj_vcf = Vec::new();
        let vj_err = run_with_writer(&base_paired_cfg, &mut vj_vcf)
            .expect_err("default compat must reject paired amplicon VCF");
        match vj_err {
            VardictError::Unsupported(msg) => {
                assert!(
                    msg.contains(
                        "Paired BAM (-b tumor|normal) with amplicon mode (-a) is not supported in VCF mode"
                    ),
                    "must preserve AstraZeneca-NGS/VarDictJava#378 Unsupported message: {msg}"
                );
            }
            other => panic!("expected Unsupported, got {other:?}"),
        }

        // 2. COMPAT_OFF VCF mode: runs bounded-RSS paired somatic amplicon calling!
        let mut off_vcf_cfg = base_paired_cfg.clone();
        off_vcf_cfg.compat = crate::config::COMPAT_OFF;
        let mut vcf_buf = Vec::new();
        run_with_writer(&off_vcf_cfg, &mut vcf_buf).expect("paired somatic amplicon VCF");
        let vcf_str = String::from_utf8(vcf_buf).unwrap();
        assert!(vcf_str.contains("##VarDictRustCompat=off\n"));
        assert!(
            vcf_str.contains(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor_amp\tnormal_amp\n"
            ),
            "paired sample names must be resolved in VCF header, got:\n{vcf_str}"
        );
        let data_lines: Vec<&str> = vcf_str.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(
            data_lines.len(),
            3,
            "expected exactly 3 somatic amplicon calls (155 StrongSomatic, 165 Germline, 175 StrongLOH; primer 105 & 225 masked), got:\n{vcf_str}"
        );
        assert!(data_lines[0].starts_with("chr1\t155\t.\t"));
        assert!(data_lines[0].contains("STATUS=StrongSomatic"));
        // Normal column (last col) must reflect highest-cov normal ref_variant (DP=40, NOT 6!)
        let cols_155: Vec<&str> = data_lines[0].split('\t').collect();
        assert!(
            cols_155[10].starts_with("0/0:40:0:"),
            "normal FORMAT column at 155 must use highest-cov in-insert ref_variant (DP=40), got: {}",
            cols_155[10]
        );
        assert!(data_lines[1].starts_with("chr1\t165\t.\t"));
        assert!(data_lines[1].contains("STATUS=Germline"));
        assert!(data_lines[2].starts_with("chr1\t175\t.\t"));
        assert!(data_lines[2].contains("STATUS=StrongLOH"));

        // 3. COMPAT_OFF `.var` intermediate mode (`-h` + 55/61 columns):
        for (fisher, expected_cols) in [(false, 55usize), (true, 61usize)] {
            let mut var_cfg = off_vcf_cfg.clone();
            var_cfg.emit_intermediate = true;
            var_cfg.column_header = true;
            var_cfg.fisher = fisher;
            let mut var_buf = Vec::new();
            run_with_writer(&var_cfg, &mut var_buf).expect("paired somatic amplicon .var");
            let var_str = String::from_utf8(var_buf).unwrap();
            let mut lines = var_str.lines();
            let hdr = lines.next().expect("header line");
            assert_eq!(hdr.split('\t').count(), 55);
            assert!(hdr.ends_with("VarLabel\tVarType\tDuprate1\tSV_info1\tDuprate2\tSV_info2"));
            let rows: Vec<&str> = lines.collect();
            assert_eq!(rows.len(), 3);
            for r in rows {
                assert_eq!(r.split('\t').count(), expected_cols);
            }
        }

        // 4. Verify `BAM1` per-amplicon maps are dropped (`0` live lists) BEFORE `BAM2` begins,
        //    and check exact `sv.tumor_amplicon` / `sv.normal_amplicon` concordance across
        //    `StrongSomatic` (155), `Germline` (165), and `StrongLOH` (175)!
        let (eff_off_cfg, _, pre_bed) = resolve_effective_config(&off_vcf_cfg).unwrap();
        let chr_lens = crate::bam::read_reference_lengths(&tumor_bam, &eff_off_cfg).unwrap();
        let parsed_segs = parse_target_regions(&eff_off_cfg, pre_bed, &chr_lens).unwrap();
        let strict_map = build_strict_chr_target_intervals(&parsed_segs);
        let (_, seg_svs) = compute_somatic_amplicon_segment_variants(
            &parsed_segs[0],
            &[tumor_bam.to_string_lossy().into_owned()],
            &[normal_bam.to_string_lossy().into_owned()],
            &eff_off_cfg,
            &chr_lens,
            strict_map.get("chr1").map(Vec::as_slice),
        )
        .unwrap();
        let live_at_bam2 = TEST_BAM1_LIVE_AT_BAM2_START.with(|c| c.get());
        assert_eq!(
            live_at_bam2,
            Some(0),
            "vars_per_amplicon for BAM1 must be dropped before BAM2 execution starts"
        );
        assert_eq!(seg_svs.len(), 3);
        // 155 StrongSomatic: tumor 2/2, normal 0/2
        assert_eq!(seg_svs[0].status, "StrongSomatic");
        assert_eq!(
            seg_svs[0].tumor_amplicon,
            Some(crate::config::AmpliconConcordance {
                gdamp: 2,
                tlamp: 2,
                ncamp: 0,
                ampflag: false,
            })
        );
        assert_eq!(
            seg_svs[0].normal_amplicon,
            Some(crate::config::AmpliconConcordance {
                gdamp: 0,
                tlamp: 2,
                ncamp: 0,
                ampflag: false,
            })
        );
        // 165 Germline: tumor 2/2, normal 2/2
        assert_eq!(seg_svs[1].status, "Germline");
        assert_eq!(
            seg_svs[1].tumor_amplicon,
            Some(crate::config::AmpliconConcordance {
                gdamp: 2,
                tlamp: 2,
                ncamp: 0,
                ampflag: false,
            })
        );
        assert_eq!(
            seg_svs[1].normal_amplicon,
            Some(crate::config::AmpliconConcordance {
                gdamp: 2,
                tlamp: 2,
                ncamp: 0,
                ampflag: false,
            })
        );
        // 175 StrongLOH: tumor 0/2, normal 2/2
        assert_eq!(seg_svs[2].status, "StrongLOH");
        assert_eq!(
            seg_svs[2].tumor_amplicon,
            Some(crate::config::AmpliconConcordance {
                gdamp: 0,
                tlamp: 2,
                ncamp: 0,
                ampflag: false,
            })
        );
        assert_eq!(
            seg_svs[2].normal_amplicon,
            Some(crate::config::AmpliconConcordance {
                gdamp: 2,
                tlamp: 2,
                ncamp: 0,
                ampflag: false,
            })
        );

        // 5. Verify 64 MiB CRAM worker stack on `-th 1` when invoked from a 2 MiB caller thread!
        let write_cram_with_reads = |cram_path: &Path, reads: &[RecordBuf]| {
            let rs = HeaderMap::<RefSeqMap>::builder()
                .set_length(480usize.try_into().unwrap())
                .build()
                .unwrap();
            let header = Header::builder().add_reference_sequence("chr1", rs).build();
            let fasta_reader = noodles::fasta::io::IndexedReader::new(
                std::io::BufReader::new(std::fs::File::open(&fasta_path).unwrap()),
                noodles::fasta::fai::fs::read(&fai_path).unwrap(),
            );
            let repo = noodles::fasta::Repository::new(
                noodles::fasta::repository::adapters::IndexedReader::new(fasta_reader),
            );
            let mut writer = noodles::cram::io::writer::Builder::default()
                .set_reference_sequence_repository(repo)
                .build_from_path(cram_path)
                .unwrap();
            noodles::sam::alignment::io::Write::write_alignment_header(&mut writer, &header)
                .unwrap();
            for rec in reads {
                noodles::sam::alignment::io::Write::write_alignment_record(
                    &mut writer,
                    &header,
                    rec,
                )
                .unwrap();
            }
            writer.try_finish(&header).unwrap();
            let crai = noodles::cram::fs::index(cram_path).unwrap();
            noodles::cram::crai::fs::write(cram_path.with_extension("cram.crai"), &crai).unwrap();
        };
        let tumor_cram = dir.path().join("tumor_amp.cram");
        let normal_cram = dir.path().join("normal_amp.cram");
        write_cram_with_reads(&tumor_cram, &tumor_reads);
        write_cram_with_reads(&normal_cram, &normal_reads);

        let cram_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: format!("{}|{}", tumor_cram.display(), normal_cram.display()),
            sample: "T_CRAM|N_CRAM".to_string(),
            sample_explicit: true,
            bed: Some(amp_bed.to_string_lossy().into_owned()),
            threads: 1,
            compat: crate::config::COMPAT_OFF,
            ..Default::default()
        };
        let cram_vcf = std::thread::Builder::new()
            .stack_size(2 * 1024 * 1024)
            .spawn(move || {
                let probe = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
                TEST_CRAM_TH1_PROBE_SLOT
                    .with(|s| *s.borrow_mut() = Some(std::sync::Arc::clone(&probe)));
                let mut out = Vec::new();
                run_with_writer(&cram_cfg, &mut out).expect("cram -th 1 paired somatic amplicon");
                TEST_CRAM_TH1_PROBE_SLOT.with(|s| *s.borrow_mut() = None);
                let on_64mb = probe.load(std::sync::atomic::Ordering::SeqCst);
                (String::from_utf8(out).unwrap(), on_64mb)
            })
            .unwrap()
            .join()
            .unwrap();
        assert!(
            cram_vcf.1,
            "-th 1 paired somatic amplicon on .cram must execute inside a 64 MiB worker stack"
        );
        assert_eq!(
            cram_vcf.0.lines().filter(|l| !l.starts_with('#')).count(),
            3
        );

        // 6. Verify amplicon-aware `PositionPipelineFn` (`combineAnalysis`):
        //    A 3-read 12-bp deletion (`44M12D44M`, `-12`, `pos_coverage = 3 < min_reads + 3`)
        //    in Tumor triggers `combineAnalysis`. Off-amplicon Normal reads carrying the same
        //    12-bp deletion (`start = 61`, `|61 - 101| = 40 > dist = 10`) MUST be filtered out
        //    during `combineAnalysis` so the deletion stays `StrongSomatic` (not `Germline`)!
        let mk_del12_read =
            |name: &str, start_1b: usize, pre_m: usize, post_m: usize, rev: bool| {
                let mut seq = Vec::with_capacity(pre_m + post_m);
                seq.extend_from_slice(&ref_bytes[(start_1b - 1)..(start_1b - 1 + pre_m)]);
                seq.extend_from_slice(
                    &ref_bytes[(start_1b - 1 + pre_m + 12)..(start_1b - 1 + pre_m + 12 + post_m)],
                );
                let cigar: Cigar = [
                    Op::new(Kind::Match, pre_m),
                    Op::new(Kind::Deletion, 12),
                    Op::new(Kind::Match, post_m),
                ]
                .into_iter()
                .collect();
                let data: Data = [(Tag::EDIT_DISTANCE, BufValue::from(12i32))]
                    .into_iter()
                    .collect();
                let flags = if rev {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                };
                let qlen = seq.len();
                RecordBuf::builder()
                    .set_name(name)
                    .set_flags(flags)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(start_1b).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::new(60).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![38u8; qlen].into())
                    .set_data(data)
                    .build()
            };
        let mut t_comb_reads = Vec::new();
        // 3 in-amplicon deletion reads spanning 101..=200 (44M + 12D at 145..=156 + 44M = 100 bp ref span)
        t_comb_reads.push(mk_del12_read("td0", 101, 44, 44, false));
        t_comb_reads.push(mk_del12_read("td1", 102, 43, 44, true));
        t_comb_reads.push(mk_del12_read("td2", 103, 42, 44, false));
        for i in 0..17usize {
            t_comb_reads.push(mk_read(
                &format!("tw_{i}"),
                101 + (i % 3),
                100 - (i % 3),
                &[],
                i % 2 == 1,
            ));
        }
        t_comb_reads.sort_by_key(|r| r.alignment_start().unwrap());

        let mut n_comb_reads = Vec::new();
        // 3 OFF-amplicon deletion reads starting at 61..63 (`|61 - 101| = 40 > 10`) spanning 145..=156!
        n_comb_reads.push(mk_del12_read("nd_off0", 61, 84, 30, false));
        n_comb_reads.push(mk_del12_read("nd_off1", 62, 83, 30, true));
        n_comb_reads.push(mk_del12_read("nd_off2", 63, 82, 30, false));
        for i in 0..20usize {
            n_comb_reads.push(mk_read(
                &format!("nw_{i}"),
                101 + (i % 3),
                100 - (i % 3),
                &[],
                i % 2 == 1,
            ));
        }
        n_comb_reads.sort_by_key(|r| r.alignment_start().unwrap());

        let single_amp_bed = dir.path().join("single_amp.bed");
        std::fs::write(&single_amp_bed, "chr1\t100\t200\tEGFR\t0\t+\t110\t190\n").unwrap();
        let t_comb_bam = dir.path().join("t_comb.bam");
        let n_comb_bam = dir.path().join("n_comb.bam");
        write_test_bam(&t_comb_bam, "chr1", 480, &t_comb_reads);
        write_test_bam(&n_comb_bam, "chr1", 480, &n_comb_reads);

        let comb_cfg = crate::config::Config {
            reference: fasta_path.to_string_lossy().into_owned(),
            bam: format!("{}|{}", t_comb_bam.display(), n_comb_bam.display()),
            bed: Some(single_amp_bed.to_string_lossy().into_owned()),
            threads: 1,
            compat: crate::config::COMPAT_OFF,
            ..Default::default()
        };
        let mut comb_vcf = Vec::new();
        run_with_writer(&comb_cfg, &mut comb_vcf).expect("combineAnalysis paired amplicon");
        let comb_vcf_str = String::from_utf8(comb_vcf).unwrap();
        let comb_lines: Vec<&str> = comb_vcf_str
            .lines()
            .filter(|l| !l.starts_with('#'))
            .collect();
        assert_eq!(
            comb_lines.len(),
            1,
            "expected 1 deletion call, got:\n{comb_vcf_str}"
        );
        assert!(
            comb_lines[0].contains("STATUS=StrongSomatic"),
            "off-amplicon normal reads must NOT contaminate combineAnalysis into Germline, got:\n{}",
            comb_lines[0]
        );
    }

    fn write_raw_bgzf_vcf(path: &Path, body: &[u8]) {
        use std::io::Write as _;
        let file = std::fs::File::create(path).unwrap();
        let mut writer = noodles::bgzf::io::Writer::new(file);
        writer.write_all(body).unwrap();
        writer.finish().unwrap();
    }

    #[test]
    fn csi_spanning_sv_returned_across_leaf_bins() {
        use noodles::csi::BinningIndex as _;

        let dir = tempfile::TempDir::new().unwrap();
        // 1. Spanning <DEL> at chr1:130000-135000 crosses 131,072 (level-4 bin 585), while
        //    chr1:133020 SNV sits in leaf bin 37457 whose direct level-5 parent 4682 is empty
        //    (clintval/vartovcf#161).
        let vcf_gz = dir.path().join("spanning_sv.vcf.gz");
        let csi_path = dir.path().join("spanning_sv.vcf.gz.csi");
        write_raw_bgzf_vcf(
            &vcf_gz,
            b"##fileformat=VCFv4.2\n\
              ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
              ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n\
              ##ALT=<ID=DEL,Description=\"Deletion\">\n\
              #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n\
              chr1\t130000\t.\tA\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=135000\tGT\t0/1\n\
              chr1\t133020\t.\tC\tG\t100\tPASS\t.\tGT\t0/1\n",
        );
        stage_vcf_csi_index(&vcf_gz, &vcf_gz)
            .unwrap()
            .commit()
            .unwrap();
        let index = noodles::csi::io::Reader::new(std::fs::File::open(&csi_path).unwrap())
            .read_index()
            .unwrap();
        assert_eq!(index.min_shift(), 14);
        assert_eq!(index.depth(), 6);

        let s1 = noodles::core::Position::new(133_000).unwrap();
        let e1 = noodles::core::Position::new(133_100).unwrap();
        let chunks = index.query(0, (s1..=e1).into()).unwrap();
        assert!(!chunks.is_empty());
        let mut bgzf_r = noodles::bgzf::io::Reader::new(std::fs::File::open(&vcf_gz).unwrap());
        let mut hits: Vec<usize> = Vec::new();
        for ch in chunks {
            bgzf_r.seek(ch.start()).unwrap();
            while bgzf_r.virtual_position() < ch.end() {
                let mut ln = String::new();
                if std::io::BufRead::read_line(&mut bgzf_r, &mut ln).unwrap() == 0 {
                    break;
                }
                if !ln.starts_with('#') {
                    let pos: usize = ln.split('\t').nth(1).unwrap().parse().unwrap();
                    hits.push(pos);
                }
            }
        }
        assert_eq!(
            hits,
            vec![130_000, 133_020],
            "CSI query in leaf bin 37457 must return both spanning <DEL> (130000..135000) and SNV (133020)"
        );

        // 2. Root-bin (bin 0) 20 Mbp spanning SV + downstream SNV at 15 Mbp
        let root_vcf_gz = dir.path().join("root_sv.vcf.gz");
        let root_csi_path = dir.path().join("root_sv.vcf.gz.csi");
        write_raw_bgzf_vcf(
            &root_vcf_gz,
            b"##fileformat=VCFv4.2\n\
              ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
              ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n\
              ##ALT=<ID=DEL,Description=\"Deletion\">\n\
              #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n\
              chr1\t1000\t.\tA\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=20000000\tGT\t0/1\n\
              chr1\t15000000\t.\tG\tT\t100\tPASS\t.\tGT\t0/1\n",
        );
        stage_vcf_csi_index(&root_vcf_gz, &root_vcf_gz)
            .unwrap()
            .commit()
            .unwrap();
        let root_index =
            noodles::csi::io::Reader::new(std::fs::File::open(&root_csi_path).unwrap())
                .read_index()
                .unwrap();
        let s2 = noodles::core::Position::new(14_999_990).unwrap();
        let e2 = noodles::core::Position::new(15_000_010).unwrap();
        let root_chunks = root_index.query(0, (s2..=e2).into()).unwrap();
        let mut root_bgzf =
            noodles::bgzf::io::Reader::new(std::fs::File::open(&root_vcf_gz).unwrap());
        let mut root_hits: Vec<usize> = Vec::new();
        for ch in root_chunks {
            root_bgzf.seek(ch.start()).unwrap();
            while root_bgzf.virtual_position() < ch.end() {
                let mut ln = String::new();
                if std::io::BufRead::read_line(&mut root_bgzf, &mut ln).unwrap() == 0 {
                    break;
                }
                if !ln.starts_with('#') {
                    let pos: usize = ln.split('\t').nth(1).unwrap().parse().unwrap();
                    root_hits.push(pos);
                }
            }
        }
        assert_eq!(
            root_hits,
            vec![1_000, 15_000_000],
            "root-bin 0 spanning <DEL> must be returned when querying leaf bin at 15 Mbp"
        );
    }

    #[test]
    fn csi_empty_header_only_vcf_gz() {
        use noodles::csi::BinningIndex as _;

        let dir = tempfile::TempDir::new().unwrap();
        let vcf_gz = dir.path().join("empty_hdr.vcf.gz");
        let csi_path = dir.path().join("empty_hdr.vcf.gz.csi");
        write_raw_bgzf_vcf(
            &vcf_gz,
            b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        stage_vcf_csi_index(&vcf_gz, &vcf_gz)
            .unwrap()
            .commit()
            .unwrap();
        let index = noodles::csi::io::Reader::new(std::fs::File::open(&csi_path).unwrap())
            .read_index()
            .unwrap();
        assert_eq!(index.min_shift(), 14);
        assert_eq!(
            index.depth(),
            6,
            "header-only .csi must override noodles builder default depth=5 to depth=6"
        );
        let hdr = index.header().unwrap();
        assert_eq!(
            hdr.format(),
            noodles::csi::binning_index::index::header::Format::Vcf
        );
        assert!(hdr.reference_sequence_names().is_empty());
        assert!(index.reference_sequences().is_empty());
    }

    #[test]
    fn csi_above_512mbp_spanning_sv() {
        use noodles::csi::BinningIndex as _;

        let dir = tempfile::TempDir::new().unwrap();
        let vcf_gz = dir.path().join("above_512m_sv.vcf.gz");
        let csi_path = dir.path().join("above_512m_sv.vcf.gz.csi");
        write_raw_bgzf_vcf(
            &vcf_gz,
            b"##fileformat=VCFv4.2\n\
              ##contig=<ID=chr_large,length=4294967296>\n\
              ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
              ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n\
              ##ALT=<ID=DEL,Description=\"Deletion\">\n\
              #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n\
              chr_large\t600046000\t.\tA\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=600051000\tGT\t0/1\n\
              chr_large\t600049020\t.\tC\tT\t100\tPASS\t.\tGT\t0/1\n\
              chr_large\t4294967200\t.\tG\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=4294967296\tGT\t0/1\n",
        );
        stage_vcf_csi_index(&vcf_gz, &vcf_gz)
            .unwrap()
            .commit()
            .unwrap();
        let index = noodles::csi::io::Reader::new(std::fs::File::open(&csi_path).unwrap())
            .read_index()
            .unwrap();
        assert_eq!(index.min_shift(), 14);
        assert_eq!(index.depth(), 6);

        let s = noodles::core::Position::new(600_049_000).unwrap();
        let e = noodles::core::Position::new(600_049_100).unwrap();
        let chunks = index.query(0, (s..=e).into()).unwrap();
        assert!(!chunks.is_empty());
        let mut bgzf_r = noodles::bgzf::io::Reader::new(std::fs::File::open(&vcf_gz).unwrap());
        bgzf_r.seek(chunks[0].start()).unwrap();
        let mut first_line = String::new();
        std::io::BufRead::read_line(&mut bgzf_r, &mut first_line).unwrap();
        assert!(
            first_line.starts_with("chr_large\t600046000\t"),
            "CSI >512 Mbp query at 600049000..600049100 must seek back to spanning <DEL> at 600046000, got: {first_line}"
        );
    }

    #[test]
    fn index_rejects_unsorted_pos_split_contigs_and_bad_end() {
        let dir = tempfile::TempDir::new().unwrap();
        let bad_cases: &[(&str, &[u8])] = &[
            (
                "unsorted_pos",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t200\t.\tA\tG\t30\tPASS\t.\n\
                  chr1\t199\t.\tC\tT\t30\tPASS\t.\n",
            ),
            (
                "revisited_contig",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t100\t.\tA\tG\t30\tPASS\t.\n\
                  chr2\t50\t.\tC\tT\t30\tPASS\t.\n\
                  chr1\t300\t.\tG\tA\t30\tPASS\t.\n",
            ),
            (
                "end_non_numeric",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1000\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=50_000_invalid;END=50000\n",
            ),
            (
                "end_empty",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1000\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=\n",
            ),
            (
                "end_plus_sign",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1000\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=+5000\n",
            ),
            (
                "end_zero",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=0\n",
            ),
            (
                "end_negative",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1000\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=-10\n",
            ),
            (
                "end_overflow",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1000\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=99999999999999999999999999999\n",
            ),
            (
                "end_lt_start",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1000\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=999\n",
            ),
            (
                "end_duplicate",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1000\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=2000;END=5000\n",
            ),
            (
                "end_above_csi_depth6_ceiling",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t1000\t.\tA\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=4294967297\n",
            ),
            (
                "pos_above_csi_depth6_ceiling",
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                  chr1\t4294967297\t.\tA\tG\t30\tPASS\t.\n",
            ),
        ];

        for &(label, payload) in bad_cases {
            let vcf_gz = dir.path().join(format!("{label}.vcf.gz"));
            write_raw_bgzf_vcf(&vcf_gz, payload);

            let csi_err = stage_vcf_csi_index(&vcf_gz, &vcf_gz).err();
            assert!(
                matches!(csi_err, Some(VardictError::Parse(_))),
                "CSI indexer case '{label}' must fail with VardictError::Parse, got: {csi_err:?}"
            );
            let tbi_err = stage_vcf_tabix_index(&vcf_gz, &vcf_gz).err();
            assert!(
                matches!(tbi_err, Some(VardictError::Parse(_))),
                "Tabix indexer case '{label}' must fail with VardictError::Parse, got: {tbi_err:?}"
            );
        }
    }

    #[test]
    fn csi_and_prescan_outer_hard_clip_pad_trim() {
        use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

        let dir = tempfile::TempDir::new().unwrap();
        let ref_fa = dir.path().join("prescan_hp.fa");
        let ref_fai = dir.path().join("prescan_hp.fa.fai");
        let bases = [b'A', b'C', b'G', b'T'];
        let mut seed = 0x3410_0103_2026_1125u64;
        let ref_seq: Vec<u8> = (0..500usize)
            .map(|i| {
                seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                bases[(((seed >> 33) as usize) ^ (i / 7)) & 3]
            })
            .collect();
        let mut fa_bytes = b">chr1\n".to_vec();
        fa_bytes.extend_from_slice(&ref_seq);
        fa_bytes.push(b'\n');
        std::fs::write(&ref_fa, &fa_bytes).unwrap();
        std::fs::write(&ref_fai, "chr1\t500\t6\t500\t501\n").unwrap();

        let reg = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(500),
            gene: "G".to_string(),
            amplicon: None,
        };
        let tiles = vec![crate::regions::Tile {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(250),
            halo_start: crate::types::Pos1(1),
            halo_end: crate::types::Pos1(350),
            gene: "G".to_string(),
            original_start: crate::types::Pos1(1),
            original_end: crate::types::Pos1(500),
            amplicon: None,
        }];
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr1".to_string(), 500usize);

        // 1. `25H15S150M12S30P` (well-anchored `150/177 >= 50%`) & `25H60S40M60S30P` (un-anchored `40/160 < 50%`) under `-k 0`:
        //    - default (`cigar_strip_outer_hard_clips = false`): outer `25H`/`30P` hide `S...S`
        //      from the double-soft-clip drop check, advancing `cur_max` to `177` / `160`.
        //    - `--compat=v1.1|v1.2` (`cigar_strip_outer_hard_clips = true`, `cigar_rescue_anchored_dual_sclip = false`):
        //      outer `25H`/`30P` (`len > 0`) are trimmed (`AstraZeneca-NGS/VarDictJava#341`, `AstraZeneca-NGS/VarDictJava#103`),
        //      exposing both `S...S` reads to the pre-Switch-54 double-soft-clip filter (`cur_max` stays `100`).
        //    - `--compat=v1.3|off` (`Switch 22` + `Switch 54` `cigar_rescue_anchored_dual_sclip = true`):
        //      well-anchored `15S150M12S` (`150 >= 25` & `2*150 >= 177`) is rescued (`cur_max = 177`),
        //      while un-anchored `60S40M60S` (`2*40 < 160`) is still trimmed & dropped (`cur_max = 100`).
        let hp_soft_cigar = [
            (25, CigarKind::HardClip),
            (15, CigarKind::SoftClip),
            (150, CigarKind::Match),
            (12, CigarKind::SoftClip),
            (30, CigarKind::Pad),
        ];
        let hp_unanchored_soft_cigar = [
            (25, CigarKind::HardClip),
            (60, CigarKind::SoftClip),
            (40, CigarKind::Match),
            (60, CigarKind::SoftClip),
            (30, CigarKind::Pad),
        ];
        for (cigar_case, exp_table) in [
            (
                &hp_soft_cigar[..],
                [
                    (crate::config::COMPAT_VARDICTJAVA_1_8_3, 177),
                    (crate::config::COMPAT_V1_1, 100),
                    (crate::config::COMPAT_V1_2, 100),
                    (crate::config::COMPAT_V1_3, 177),
                    (crate::config::COMPAT_OFF, 177),
                ],
            ),
            (
                &hp_unanchored_soft_cigar[..],
                [
                    (crate::config::COMPAT_VARDICTJAVA_1_8_3, 160),
                    (crate::config::COMPAT_V1_1, 100),
                    (crate::config::COMPAT_V1_2, 100),
                    (crate::config::COMPAT_V1_3, 100),
                    (crate::config::COMPAT_OFF, 100),
                ],
            ),
        ] {
            for (compat, expected_max) in exp_table {
                let cfg = crate::config::Config {
                    reference: ref_fa.to_string_lossy().into_owned(),
                    realign: 0,
                    compat,
                    ..Default::default()
                };
                let mut scanner = BoundedParentRefScanner::new(&reg, &chr_lens, &cfg);
                let mut steps = vec![Vec::new()];
                let mut cur_max = 100i32;
                let mut seq = Vec::new();
                let mut qual = Vec::new();
                let mut elems = Vec::new();
                let mut cstr = String::new();
                replay_prescan_candidate(
                    0,
                    1,
                    50,
                    200,
                    0,
                    false,
                    cigar_case,
                    &mut seq,
                    &mut qual,
                    &[],
                    &tiles,
                    &mut steps,
                    &mut cur_max,
                    &mut scanner,
                    &mut elems,
                    &mut cstr,
                    &cfg,
                )
                .unwrap();
                assert_eq!(cur_max, expected_max, "compat={:?}", compat.target);
            }
        }

        // 2. Zero-length `0H` (`len == 0`) must NOT be stripped under `COMPAT_OFF` (`realign = 1`),
        //    so `CigarModifier` rejects `0H140M` as `JavaThrows` and `cur_max` stays `100`, while
        //    positive-length `25H140M10P` trims to `140M` before `CigarModifier` (`lib.rs:1449`)
        //    and advances `cur_max` to `140`.
        let cfg_off_k1 = crate::config::Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            realign: 1,
            compat: crate::config::COMPAT_OFF,
            ..Default::default()
        };
        let mut scanner = BoundedParentRefScanner::new(&reg, &chr_lens, &cfg_off_k1);
        let mut steps = vec![Vec::new()];
        let mut cur_max = 100i32;
        let mut elems = Vec::new();
        let mut cstr = String::new();

        let zero_h_cigar = [(0, CigarKind::HardClip), (140, CigarKind::Match)];
        let mut z_seq = ref_seq[49..189].to_vec();
        let mut z_qual = vec![40u8; 140];
        replay_prescan_candidate(
            0,
            1,
            50,
            190,
            0,
            false,
            &zero_h_cigar,
            &mut z_seq,
            &mut z_qual,
            &[],
            &tiles,
            &mut steps,
            &mut cur_max,
            &mut scanner,
            &mut elems,
            &mut cstr,
            &cfg_off_k1,
        )
        .unwrap();
        assert_eq!(
            cur_max, 100,
            "0-length 0H must not be trimmed so CigarModifier skips malformed read"
        );

        let pos_hp_cigar = [
            (25, CigarKind::HardClip),
            (140, CigarKind::Match),
            (10, CigarKind::Pad),
        ];
        let mut p_seq = ref_seq[49..189].to_vec();
        let mut p_qual = vec![40u8; 140];
        replay_prescan_candidate(
            0,
            1,
            50,
            190,
            0,
            false,
            &pos_hp_cigar,
            &mut p_seq,
            &mut p_qual,
            &[],
            &tiles,
            &mut steps,
            &mut cur_max,
            &mut scanner,
            &mut elems,
            &mut cstr,
            &cfg_off_k1,
        )
        .unwrap();
        assert_eq!(
            cur_max, 140,
            "outer 25H/10P must be trimmed before CigarModifier under COMPAT_OFF"
        );

        // 3. Switch 54 + Switch 22 `Tiled == Untiled` post-`CigarModifier` pad invariance:
        //    When `CigarModifier` (`realign == 1`) strips a leading `1D` from `1D5P60S40M60S` or a
        //    chimeric leading `15S` from `15S5P60S40M60S`, it yields `"5P60S40M60S"`. Neither
        //    `CigarParser::parse_cigar` nor `complex_ref::gate_and_realign_record` re-strips outer
        //    `H`/`P` post-`CigarModifier`, so `replay_prescan_candidate` MUST ALSO keep `"5P60S40M60S"`
        //    (`cur_max` advances from `100` to `160`) and preserve `Tiled == Untiled` byte-for-byte!
        let rc_nt = |b: u8| -> u8 {
            match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            }
        };
        let rc_slice = |s: &[u8]| -> Vec<u8> { s.iter().rev().map(|&b| rc_nt(b)).collect() };

        for compat in [crate::config::COMPAT_V1_3, crate::config::COMPAT_OFF] {
            let cfg_p = crate::config::Config {
                reference: ref_fa.to_string_lossy().into_owned(),
                realign: 1,
                compat,
                ..Default::default()
            };
            // (a) `1D5P60S40M60S` at 1-based `pos = 40` (`40M` matches `ref_seq[40..80]` after `1D` at `40`):
            let d_pad_cigar = [
                (1, CigarKind::Deletion),
                (5, CigarKind::Pad),
                (60, CigarKind::SoftClip),
                (40, CigarKind::Match),
                (60, CigarKind::SoftClip),
            ];
            let mut d_pad_seq = Vec::with_capacity(160);
            d_pad_seq.extend(std::iter::repeat_n(b'A', 60));
            d_pad_seq.extend_from_slice(&ref_seq[40..80]);
            d_pad_seq.extend(std::iter::repeat_n(b'C', 60));
            let mut d_pad_qual = vec![37u8; 160];
            let mut cur_max_d = 100i32;
            replay_prescan_candidate(
                0,
                1,
                40,
                81,
                1,
                false,
                &d_pad_cigar,
                &mut d_pad_seq.clone(),
                &mut d_pad_qual,
                &[],
                &tiles,
                &mut [Vec::new()],
                &mut cur_max_d,
                &mut BoundedParentRefScanner::new(&reg, &chr_lens, &cfg_p),
                &mut Vec::new(),
                &mut String::new(),
                &cfg_p,
            )
            .unwrap();
            assert_eq!(
                cur_max_d, 160,
                "1D5P60S40M60S must not be double-stripped post-CigarModifier in prescan ({:?})",
                compat.target
            );

            // (b) Chimeric `15S5P60S40M60S` at 1-based `pos = 50` (`15S` ends with reverse-complement
            //     of unique 12-mer `ref_seq[79..91]` within `max_read_length = 100`, stripping `15S` -> `5P60S40M60S`):
            let s_pad_cigar = [
                (15, CigarKind::SoftClip),
                (5, CigarKind::Pad),
                (60, CigarKind::SoftClip),
                (40, CigarKind::Match),
                (60, CigarKind::SoftClip),
            ];
            let mut s_pad_seq = Vec::with_capacity(175);
            s_pad_seq.extend_from_slice(b"TTT");
            s_pad_seq.extend_from_slice(&rc_slice(&ref_seq[79..91]));
            s_pad_seq.extend(std::iter::repeat_n(b'A', 60));
            s_pad_seq.extend_from_slice(&ref_seq[49..89]);
            s_pad_seq.extend(std::iter::repeat_n(b'C', 60));
            let mut s_pad_qual = vec![37u8; 175];
            let mut cur_max_s = 100i32;
            replay_prescan_candidate(
                0,
                1,
                50,
                90,
                0,
                false,
                &s_pad_cigar,
                &mut s_pad_seq.clone(),
                &mut s_pad_qual,
                &[],
                &tiles,
                &mut [Vec::new()],
                &mut cur_max_s,
                &mut BoundedParentRefScanner::new(&reg, &chr_lens, &cfg_p),
                &mut Vec::new(),
                &mut String::new(),
                &cfg_p,
            )
            .unwrap();
            assert_eq!(
                cur_max_s, 160,
                "chimeric 15S5P60S40M60S must not be double-stripped post-CigarModifier in prescan ({:?})",
                compat.target
            );

            // (c) End-to-end multi-tile (`tile_size = 150`) vs untiled (`tile_size = 1_000_000`) BAM run:
            //     Tile 1 `[1, 150]` carries `1D5P60S40M60S` + chimeric `15S5P60S40M60S` (`max_read_length -> 160`),
            //     and Tile 2 `[151, 500]` carries 4 `15S85M` reads at `pos = 210` whose `15S` carries an SNV at `pos = 200`
            //     plus reverse-complement of `ref_seq[344..356]` (`|345 - 210| = 135`: chimeric when `max_read_length == 160`,
            //     NOT chimeric if prescan falsely left `max_read_length == 100`!).
            use noodles::core::Position;
            use noodles::sam::alignment::record::cigar::Op;
            use noodles::sam::alignment::record::Flags;
            use noodles::sam::alignment::record_buf::Cigar;
            use noodles::sam::alignment::RecordBuf;

            let mk_rec =
                |name: &str, s1: usize, ops: &[(u32, CigarKind)], seq_b: Vec<u8>| -> RecordBuf {
                    let qlen = seq_b.len();
                    let cigar: Cigar = ops.iter().map(|&(l, k)| Op::new(k, l as usize)).collect();
                    RecordBuf::builder()
                        .set_name(name)
                        .set_flags(Flags::empty())
                        .set_reference_sequence_id(0)
                        .set_alignment_start(Position::try_from(s1).unwrap())
                        .set_mapping_quality(
                            noodles::sam::alignment::record::MappingQuality::try_from(60u8)
                                .unwrap(),
                        )
                        .set_cigar(cigar)
                        .set_sequence(seq_b.into())
                        .set_quality_scores(vec![37u8; qlen].into())
                        .build()
                };
            let mut e2e_reads = Vec::new();
            for i in 0..8usize {
                let s1 = 20 + i * 5;
                e2e_reads.push(mk_rec(
                    &format!("t1_wt_{i}"),
                    s1,
                    &[(100, CigarKind::Match)],
                    ref_seq[s1 - 1..s1 - 1 + 100].to_vec(),
                ));
                let s2 = 180 + i * 4;
                e2e_reads.push(mk_rec(
                    &format!("t2_wt_{i}"),
                    s2,
                    &[(100, CigarKind::Match)],
                    ref_seq[s2 - 1..s2 - 1 + 100].to_vec(),
                ));
            }
            e2e_reads.push(mk_rec("t1_dpad", 40, &d_pad_cigar, d_pad_seq));
            e2e_reads.push(mk_rec("t1_spad", 50, &s_pad_cigar, s_pad_seq));
            for i in 0..4usize {
                // At `pos = 210` (`15S85M`), `15S` starts with 3 rescueable bases (with 1 mismatch at `pos = 200`)
                // and ends with 12-bp reverse-complement of `ref_seq[344..356]` (`seed_pos = 345`, `345 - 210 = 135`
                // inside `max_read_length = 160` but outside `100`!), plus an in-Match SNV at `pos = 240`:
                let mut t2_seq = Vec::with_capacity(100);
                let mut pre3 = ref_seq[194..197].to_vec();
                pre3[0] = if pre3[0] == b'A' { b'C' } else { b'A' };
                t2_seq.extend_from_slice(&pre3);
                t2_seq.extend_from_slice(&rc_slice(&ref_seq[344..356]));
                let mut m85 = ref_seq[209..294].to_vec();
                m85[240 - 210] = if m85[240 - 210] == b'A' { b'G' } else { b'A' };
                t2_seq.extend_from_slice(&m85);
                e2e_reads.push(mk_rec(
                    &format!("t2_chim_{i}"),
                    210,
                    &[(15, CigarKind::SoftClip), (85, CigarKind::Match)],
                    t2_seq,
                ));
            }
            e2e_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
            let e2e_bam = dir
                .path()
                .join(format!("sw54_sw22_pad_{}.bam", compat.target));
            write_test_bam(&e2e_bam, "chr1", ref_seq.len(), &e2e_reads);

            for emit_interm in [false, true] {
                let run_e2e = |ts: u32| -> String {
                    let cfg = crate::config::Config {
                        bam: e2e_bam.to_string_lossy().into_owned(),
                        reference: ref_fa.to_string_lossy().into_owned(),
                        region: Some("chr1:1-490".to_string()),
                        tile_size: Some(ts),
                        emit_intermediate: emit_interm,
                        realign: 1,
                        min_reads: 2,
                        freq: 0.01,
                        af_threshold: 0.01,
                        threads: 2,
                        compat,
                        ..Default::default()
                    };
                    let mut out = Vec::new();
                    run_with_writer(&cfg, &mut out).unwrap();
                    String::from_utf8(out)
                        .unwrap()
                        .lines()
                        .filter(|l| !l.starts_with('#'))
                        .collect::<Vec<_>>()
                        .join("\n")
                };
                let tiled_out = run_e2e(150);
                let untiled_out = run_e2e(1_000_000);
                assert!(
                    !untiled_out.is_empty(),
                    "expected variant output on sw54_sw22_pad BAM"
                );
                assert_eq!(
                    tiled_out, untiled_out,
                    "Switch 54 + Switch 22 Tiled (150bp) must equal Untiled (emit_interm={emit_interm}, compat={:?})",
                    compat.target
                );
            }
        }

        // 4. `u64` overflow protection in `should_drop_bilateral_soft_clip`:
        //    A hostile CIGAR with `aligned_mx = 2_200_000_000 >= 2^31` and `total_len_mis = 4_500_000_099 > 2 * aligned_mx`
        //    (`< 50%` anchored!) MUST still be dropped (`true`), never falsely rescued via `u32::saturating_mul(2) == u32::MAX`.
        assert!(
            crate::cigar::parse::should_drop_bilateral_soft_clip(
                &cfg_off_k1,
                &[
                    (99, CigarKind::SoftClip),
                    (2_200_000_000, CigarKind::Match),
                    (2_300_000_000, CigarKind::SoftClip),
                ],
            ),
            "< 50% hostile >= 2^31 CIGAR must be dropped without u32 overflow saturation"
        );
        assert!(
            !crate::cigar::parse::should_drop_bilateral_soft_clip(
                &cfg_off_k1,
                &[
                    (99, CigarKind::SoftClip),
                    (2_300_000_000, CigarKind::Match),
                    (2_200_000_000, CigarKind::SoftClip),
                ],
            ),
            ">= 50% >= 2^31 CIGAR must be rescued cleanly via u64 accumulation"
        );
    }

    #[test]
    fn test_load_amplicon_segment_postprocess_ref_skips_fasta_on_snv_only_segments() {
        let seg = vec![crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(100),
            end: crate::types::Pos1(200),
            gene: "AMP1".to_string(),
            amplicon: Some(crate::regions::AmpliconInfo {
                insert_start: crate::types::Pos1(115),
                insert_end: crate::types::Pos1(185),
            }),
        }];
        let mut cfg = config::Config {
            // Deliberately non-existent FASTA path: if `load_amplicon_segment_postprocess_ref`
            // opens the FASTA file, `SharedFastaMeta` would hit disk I/O; we also check
            // against a real temp FASTA with `reset_get_base_calls` / `Some` on indels.
            reference: "/nonexistent_dir_wave6/missing_ref.fa".to_string(),
            compat: config::COMPAT_OFF,
            ..config::Config::default()
        };
        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr1".to_string(), 500usize);

        // 1. Empty segment map -> returns `Ok(None)` immediately without touching disk
        let empty_maps = vec![crate::javamap::JavaHashMap::new()];
        assert!(
            load_amplicon_segment_postprocess_ref(&seg, &empty_maps, &cfg, &chr_lens)
                .unwrap()
                .is_none()
        );

        // 2. SNV / equal-length MNV-only segment -> returns `Ok(None)` without opening FASTA
        let mut snv_map = crate::javamap::JavaHashMap::new();
        let mut vars_snv = crate::variations::Vars::new();
        let mut snv = crate::variations::Variant::new();
        snv.start_pos = 140;
        snv.end_pos = 140;
        snv.ref_allele = "A".to_string();
        snv.var_allele = "G".to_string();
        vars_snv.variants.push(snv);
        let mut mnv = crate::variations::Variant::new();
        mnv.start_pos = 150;
        mnv.end_pos = 151;
        mnv.ref_allele = "AC".to_string();
        mnv.var_allele = "TG".to_string();
        vars_snv.variants.push(mnv);
        snv_map.insert(140, vars_snv);
        let snv_maps = vec![snv_map];
        assert!(
            load_amplicon_segment_postprocess_ref(&seg, &snv_maps, &cfg, &chr_lens)
                .unwrap()
                .is_none()
        );

        // 3. F-10(2): Indel candidate on missing FASTA -> must propagate Err instead of silently returning None!
        let mut indel_map = crate::javamap::JavaHashMap::new();
        let mut vars_indel = crate::variations::Vars::new();
        let mut del = crate::variations::Variant::new();
        del.start_pos = 140;
        del.end_pos = 142;
        del.ref_allele = "ACG".to_string();
        del.var_allele = "A".to_string();
        vars_indel.variants.push(del);
        indel_map.insert(141, vars_indel);
        let indel_maps = vec![indel_map];
        assert!(
            load_amplicon_segment_postprocess_ref(&seg, &indel_maps, &cfg, &chr_lens).is_err(),
            "F-10(2): missing FASTA on an indel amplicon segment must propagate Err"
        );

        // 4. Indel candidate on valid FASTA -> loads reference cleanly (`Ok(Some)`)
        let dir = tempfile::tempdir().expect("tempdir");
        let fa = dir.path().join("amp.fa");
        let fai = dir.path().join("amp.fa.fai");
        let seq = b"ACGT".repeat(125); // 500 bp
        std::fs::write(
            &fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap()),
        )
        .unwrap();
        std::fs::write(&fai, "chr1\t500\t6\t500\t501\n").unwrap();
        cfg.reference = fa.to_string_lossy().into_owned();
        assert!(
            load_amplicon_segment_postprocess_ref(&seg, &snv_maps, &cfg, &chr_lens)
                .unwrap()
                .is_none(),
            "even with a valid FASTA on disk, SNV/MNV-only segments must skip FASTA loading"
        );

        let loaded =
            load_amplicon_segment_postprocess_ref(&seg, &indel_maps, &cfg, &chr_lens).unwrap();
        assert!(
            loaded.is_some(),
            "segment containing an unequal-length allele must load segment FASTA for Switch 35"
        );
    }

    #[test]
    fn lane1_s01_csi_leading_zero_linear_window_backfill() {
        let dir = tempfile::TempDir::new().unwrap();
        let vcf_gz = dir.path().join("acrocentric_chr13.vcf.gz");
        let csi_path = dir.path().join("acrocentric_chr13.vcf.gz.csi");
        // Acrocentric chr13 + large 600 Mb contig: [1..16_000_000) is completely empty
        // (windows[0..976] == VirtualPosition::default()), while spanning <DEL>s populate
        // Level-1 bin 1 (crossing 16_777_216 / 67_108_864) and root bin 0 (crossing 536_870_912)!
        write_raw_bgzf_vcf(
            &vcf_gz,
            b"##fileformat=VCFv4.2\n\
              ##contig=<ID=chr13,length=114364328>\n\
              ##contig=<ID=chrLarge,length=600000000>\n\
              ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
              ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n\
              ##ALT=<ID=DEL,Description=\"Deletion\">\n\
              #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n\
              chr13\t16050000\t.\tA\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=68000000\tGT\t0/1\n\
              chr13\t68100000\t.\tC\tT\t100\tPASS\t.\tGT\t0/1\n\
              chrLarge\t16050000\t.\tA\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=540000000\tGT\t0/1\n",
        );
        stage_vcf_csi_index(&vcf_gz, &vcf_gz)
            .unwrap()
            .commit()
            .unwrap();
        let index = noodles::csi::io::Reader::new(std::fs::File::open(&csi_path).unwrap())
            .read_index()
            .unwrap();
        let rs_chr13 = &index.reference_sequences()[0];
        assert!(
            rs_chr13.index().contains_key(&1),
            "Level-1 bin 1 must be populated on chr13"
        );
        for (&bin_id, &loffset) in rs_chr13.index() {
            assert_ne!(
                loffset,
                noodles::bgzf::VirtualPosition::default(),
                "S-01: chr13 bin {bin_id} loffset on acrocentric contig must backfill to first_nonzero VirtualPosition"
            );
        }
        let rs_large = &index.reference_sequences()[1];
        let root_loffset = rs_large
            .index()
            .get(&0)
            .copied()
            .expect("root bin 0 must exist on >536 Mb contig");
        assert_ne!(
            root_loffset,
            noodles::bgzf::VirtualPosition::default(),
            "S-01: root bin 0 loffset must backfill to first_nonzero VirtualPosition, not 0"
        );
    }

    #[test]
    fn lane1_f07_f10_f01_prescan_flanks_and_split_deduper() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind as CigarKind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let ref_fa = dir.path().join("lane1_ref.fa");
        let ref_fai = dir.path().join("lane1_ref.fa.fai");
        let mut ref_seq = Vec::with_capacity(2000);
        for i in 0..2000usize {
            ref_seq.push(b"ACGT"[(i * 7 + i / 11) & 3]);
        }
        // Homopolymer repeat at 401..=440 so an indel at 440 rolls left to 400
        ref_seq[399] = b'C'; // pos 400
        for b in &mut ref_seq[400..440] {
            *b = b'A';
        }
        ref_seq[440] = b'G'; // pos 441
        std::fs::write(
            &ref_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        std::fs::write(&ref_fai, "chr1\t2000\t6\t2000\t2001\n").unwrap();

        let mut chr_lens = HashMap::new();
        chr_lens.insert("chr1".to_string(), 2000usize);

        // 1. F-07(1): BoundedParentRefScanner::slice_for_read must NOT load extra ext_start..ext_end interval
        let reg_f07 = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(200),
            end: crate::types::Pos1(600),
            gene: "G".to_string(),
            amplicon: None,
        };
        let cfg_f07 = crate::config::Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            max_region_len: 100,
            extension: 0,
            ..Default::default()
        };
        let mut scanner = BoundedParentRefScanner::new(&reg_f07, &chr_lens, &cfg_f07);
        let _ = scanner.slice_for_read(580, 680, 500, 1500).unwrap();
        assert_eq!(
            scanner.loaded_intervals.len(),
            1,
            "F-07: BoundedParentRefScanner::slice_for_read must only load parent self.reg_start..self.reg_end"
        );

        // 2. F-07(2): Prescan skips r.nm.is_none() reads with unmapped flag (0x4)
        let bam_f07 = dir.path().join("lane1_unmapped_nm_none.bam");
        let mapped_rec = {
            let cigar: Cigar = [Op::new(CigarKind::Match, 80)].into_iter().collect();
            RecordBuf::builder()
                .set_name("mapped_80m")
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(250usize).unwrap())
                .set_cigar(cigar)
                .set_sequence(ref_seq[249..329].to_vec().into())
                .set_quality_scores(vec![35u8; 80].into())
                .build()
        };
        let unmapped_200m = {
            let cigar: Cigar = [Op::new(CigarKind::Match, 200)].into_iter().collect();
            RecordBuf::builder()
                .set_name("unmapped_200m_no_nm")
                .set_flags(Flags::UNMAPPED)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(260usize).unwrap())
                .set_cigar(cigar)
                .set_sequence(ref_seq[259..459].to_vec().into())
                .set_quality_scores(vec![35u8; 200].into())
                .build()
        };
        write_test_bam(&bam_f07, "chr1", 2000, &[mapped_rec, unmapped_200m]);
        let tiles_f07 = crate::regions::tile(&reg_f07, 100, 50);
        let bam_paths = vec![bam_f07.to_string_lossy().into_owned()];
        let mut cfg_scan = cfg_f07.clone();
        cfg_scan.bam = bam_f07.to_string_lossy().into_owned();
        cfg_scan.flag_filter = 0; // allow 0x4 past BAM filter to reach CigarParser / prescan gate
        let (_, final_max, _, _, _) = scan_multi_tile_max_read_lengths(
            &bam_paths, &reg_f07, &tiles_f07, &cfg_scan, &chr_lens, 0,
        )
        .unwrap();
        assert_eq!(
            final_max, 80,
            "F-07: unmapped (0x4) read with nm=None must NOT advance prescan max_read_length to 200"
        );

        // 3. F-10(3): ensure_left_align_ref_chunks fills interior gap in 20-bp 5' flank AND 20-bp 3' flank
        let mut ref_gap = crate::reference::Reference::new();
        // Pre-load ONLY 375..=382 (so l_lo = 380 IS loaded, while 383..=399 is UNLOADED!) and 435..=460
        let r_left_stub = crate::regions::Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(375),
            end: crate::types::Pos1(382),
            gene: String::new(),
            amplicon: None,
        };
        let mut cfg_zero_ext = crate::config::Config {
            reference: ref_fa.to_string_lossy().into_owned(),
            max_region_len: 17, // stored_end = 382 + 17 - 17 = 382 -> 383..=399 unloaded!
            compat: crate::config::COMPAT_OFF,
            ..Default::default()
        };
        crate::reference::get_reference(&r_left_stub, 17, &chr_lens, &cfg_zero_ext, &mut ref_gap)
            .unwrap();
        assert!(ref_gap.get_base("chr1", 380).is_some());
        assert!(ref_gap.get_base("chr1", 395).is_none());
        assert!(ref_gap.get_base("chr1", 415).is_none());

        let mut map_la = crate::javamap::JavaHashMap::new();
        let mut vars_438 = crate::variations::Vars::new();
        let mut v_del = crate::variations::Variant::new();
        v_del.start_pos = 438;
        v_del.end_pos = 440;
        v_del.ref_allele = "AAA".to_string();
        v_del.var_allele = "A".to_string();
        vars_438.variants.push(v_del);
        map_la.insert(439, vars_438);
        cfg_zero_ext.max_region_len = 1200;
        ensure_left_align_ref_chunks(&mut ref_gap, "chr1", [&map_la], &cfg_zero_ext, &chr_lens)
            .unwrap();
        for p_chk in 380..=422u32 {
            assert!(
                ref_gap.get_base("chr1", p_chk).is_some(),
                "F-10: ensure_left_align_ref_chunks must load both 5' interior flank and 3' flank base {p_chk}"
            );
        }

        // 4. F-01(3): SplitVarDeduper evicts using origin_pos.min(start_pos) so upstream-shifted variants stay protected
        let mut deduper: SplitVarDeduper<String> = SplitVarDeduper::default();
        let upstream_row = SplitVarRow {
            id: SplitVarIdentity {
                origin_pos: 210_000,
                start_pos: 180_000,
                end_pos: 180_002,
                ref_allele: "CAT".to_string(),
                var_allele: "C".to_string(),
                null_record: false,
                companion_kind: 1,
            },
            is_sv: false,
            payload: "first_emit".to_string(),
        };
        let mut emitted = Vec::new();
        deduper
            .accept_tile(
                vec![upstream_row.clone()],
                true,
                p(200_001),
                p(300_000),
                p(1),
                p(500_000),
                |s| {
                    emitted.push(s);
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(emitted.len(), 1);
        // At tile_start = 385_000, start_pos = 180_000 is < 385_000 - 200_000 (185_000) ONLY if unprotected;
        // with min_row_pos / origin_pos.min(start_pos) retention, re-presenting upstream_row MUST still be suppressed!
        deduper
            .accept_tile(
                vec![upstream_row],
                true,
                p(385_000),
                p(500_000),
                p(1),
                p(500_000),
                |s| {
                    emitted.push(s);
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(
            emitted.len(),
            1,
            "F-01(3): upstream-shifted SplitVarRow must not be prematurely evicted and re-emitted"
        );
    }

    #[test]
    fn lane1_f01_f03_f04_f05_f10_end_to_end_tiling_seam_somatic_and_pileup() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind as CigarKind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let ref_fa = dir.path().join("e2e_ref.fa");
        let ref_fai = dir.path().join("e2e_ref.fa.fai");
        let mut ref_seq = Vec::with_capacity(2000);
        for i in 0..2000usize {
            ref_seq.push(b"ACGT"[((i * 13) ^ (i / 7)) & 3]);
        }
        // Homopolymer repeat at 501..=545 so a deletion at 544 rolls left to 500 across -p chunk boundary
        ref_seq[499] = b'C'; // pos 500
        for b in &mut ref_seq[500..545] {
            *b = b'A';
        }
        ref_seq[545] = b'G'; // pos 546
        std::fs::write(
            &ref_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        std::fs::write(&ref_fai, "chr1\t2000\t6\t2000\t2001\n").unwrap();

        // Subtest 1a (F-01.1): 3-tile somatic & simple (`chr1:1-600`, `--tile-size 200`)
        // Homopolymer `200..=220 = 'A'` (`199 = 'G'`, `221 = 'C'`, `read_pos = 0.0`):
        // - Tile 1 `[1, 200]` (OWNED at `start_pos = 199`): 8 Tumor `1D` reads (`150..=198`, `1D` at `200`? `145..=199` with `1D` at `200`) + 14 Tumor WT reads (`145..=199`, `RD_T = 14`),
        //   plus 1 Normal `Q = 18` (`12 <= 18 < 22.5`) `1D` read + 24 Normal WT reads (`RD_N = 24`, `freq = 1/25 = 0.04 < 2*lofreq` -> `is_noise` -> `LikelySomatic`, `VD_N = 0, DP_N = 24`)!
        // - Tile 2 `[201, 400]` (UNOWNED after `Switch 35` rolls `205 -> 199`): 8 Tumor `1D` reads starting at `205` (`RD_T = 0`, tied `VD_T = 8, QUAL_T = 35`)
        //   plus 1 Normal `Q = 18` `1D` read starting at `205` (`RD_N = 0, VD_N = 1, freq = 1.0`, escaping `Variant::is_noise` in Tile 2!).
        ref_seq[197] = b'G'; // 1-based 198
        for b in &mut ref_seq[198..220] {
            *b = b'A'; // 1-based 199..=220
        }
        ref_seq[220] = b'C'; // 1-based 221
        ref_seq[479] = b'A'; // 1-based 480 in Tile 3 [401, 600]
        std::fs::write(
            &ref_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();

        let tumor_bam = dir.path().join("somatic_3tile_t.bam");
        let normal_bam = dir.path().join("somatic_3tile_n.bam");
        let mk_1d_read =
            |name: &str, start_1: usize, del_1: usize, total_qlen: usize, q: u8| -> RecordBuf {
                let pre_len = del_1 - start_1;
                let post_len = total_qlen - pre_len;
                let mut seq = Vec::with_capacity(total_qlen);
                seq.extend_from_slice(&ref_seq[(start_1 - 1)..(del_1 - 1)]);
                seq.extend_from_slice(&ref_seq[del_1..(del_1 + post_len)]);
                let cigar: Cigar = [
                    Op::new(CigarKind::Match, pre_len),
                    Op::new(CigarKind::Deletion, 1),
                    Op::new(CigarKind::Match, post_len),
                ]
                .into_iter()
                .collect();
                RecordBuf::builder()
                    .set_name(name)
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(start_1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![q; total_qlen].into())
                    .build()
            };
        let mk_ref_read = |name: &str, start_1: usize, len: usize, q: u8| -> RecordBuf {
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(ref_seq[(start_1 - 1)..(start_1 - 1 + len)].to_vec().into())
                .set_quality_scores(vec![q; len].into())
                .build()
        };
        let mk_snv_read =
            |name: &str, start_1: usize, len: usize, snv_1: usize, alt: u8, q: u8| -> RecordBuf {
                let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
                let mut seq = ref_seq[(start_1 - 1)..(start_1 - 1 + len)].to_vec();
                seq[snv_1 - start_1] = alt;
                RecordBuf::builder()
                    .set_name(name)
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(start_1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![q; len].into())
                    .build()
            };

        let mut t_reads = Vec::new();
        for i in 0..8usize {
            // Tile 1 [1, 200] ONLY (`135..=200`, `1D` at `200`, ends at `200`!)
            let s1 = 135 + (i % 4);
            let qlen = 200 - s1; // pre = 200 - s1 - 0? No: covers s1..=199 (`200 - s1` bases) + 1D(200) -> ends at 200? Give 1M at 201? Wait: if it ends at 201 it overlaps Tile 2!
                                 // Instead put `del_1 = 199` (`198 = 'G'`, `199..=220 = 'A'`!) so `pre` covers `s1..=198`, `1D(199)`, `1M(200)` -> alignment_end == 200 <= 200!!
            let _ = qlen;
            t_reads.push(mk_1d_read(&format!("t1_own_{i}"), s1, 199, 200 - s1, 35));
            // Tile 2 [201, 400] ONLY (`start_1 = 205 >= 201`, `del_1 = 207`, `RD_T = 0`, rolls `206 -> 198` unowned!)
            t_reads.push(mk_1d_read(
                &format!("t2_halo_{i}"),
                205 + (i % 2),
                207,
                45,
                35,
            ));
        }
        for i in 0..14usize {
            // Reference reads in Tile 1 [1, 200] ONLY (`145..=200`, ending at 200!)
            t_reads.push(mk_ref_read(&format!("t_ref_t1_{i}"), 145, 56, 35));
        }
        for i in 0..6usize {
            t_reads.push(mk_snv_read(
                &format!("t_t3_snv_{i}"),
                450 + i,
                70,
                480,
                b'G',
                35,
            ));
        }
        for i in 0..14usize {
            t_reads.push(mk_ref_read(&format!("t_t3_ref_{i}"), 450 + (i % 5), 70, 35));
        }
        t_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_test_bam(&tumor_bam, "chr1", 2000, &t_reads);

        let mut n_reads = Vec::new();
        // Tile 1 [1, 200] ONLY (`142..=200`, `1D` at `199`, `1M` at `200`): `Q = 18` + `24` WT reads (`freq = 1/25 = 0.04 < 2*lofreq` -> `is_noise` -> `LikelySomatic`, `VD_N = 0`!)
        n_reads.push(mk_1d_read("n1_noise_q18", 142, 199, 58, 18));
        for i in 0..24usize {
            n_reads.push(mk_ref_read(&format!("n_ref_t1_{i}"), 145, 56, 35));
        }
        // Tile 2 [201, 400] ONLY: `Q = 18` with `RD_N = 0` (`freq = 1.0`, escaping `Variant::is_noise` in Tile 2!)
        n_reads.push(mk_1d_read("n2_halo_noise_q18", 205, 207, 45, 18));
        for i in 0..20usize {
            n_reads.push(mk_ref_read(&format!("n_t3_ref_{i}"), 450 + (i % 5), 70, 35));
        }
        n_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_test_bam(&normal_bam, "chr1", 2000, &n_reads);

        let run_som = |tile_sz: u32| -> String {
            let mut cfg = crate::config::Config {
                bam: format!("{}|{}", tumor_bam.display(), normal_bam.display()),
                reference: ref_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat: crate::config::COMPAT_OFF,
                tile_size: Some(tile_sz),
                realign: 0,
                read_pos: 0.0,
                threads: 1,
                ..Default::default()
            };
            cfg.freq = 0.01;
            cfg.min_reads = 2;
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        let som_untiled = run_som(500_000);
        let som_tiled = run_som(200);
        assert_eq!(
            som_tiled, som_untiled,
            "F-01.1 (direction 1): owned Tile 2 call at origin_pos=207 rolling left via Switch 35 to start_pos=198 must keep som_tiled == som_untiled"
        );

        let run_simp_f011 = |tile_sz: u32| -> String {
            let mut cfg = crate::config::Config {
                bam: tumor_bam.to_string_lossy().into_owned(),
                reference: ref_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat: crate::config::COMPAT_OFF,
                tile_size: Some(tile_sz),
                realign: 0,
                read_pos: 0.0,
                freq: 0.01,
                min_reads: 2,
                threads: 1,
                ..Default::default()
            };
            cfg.af_threshold = 0.01;
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        let simp_untiled = run_simp_f011(500_000);
        let simp_tiled = run_simp_f011(200);
        assert_eq!(
            simp_tiled, simp_untiled,
            "F-01.1 simple (direction 1): tiled vs untiled must match byte-for-byte"
        );

        // Subtest 1a-ii (`F-01.1` direction 2 + `realign: 1` spanning seam overhang):
        // Construct a PRNG non-repeating reference with `164 = 'T'` and `165..=335 = 57 x "AAG"` (`171` bp):
        // - With `realign: 1, indel_size: 200, sv_min_len: 500`, `mk_span_204` reads (`168..=380`, deleting `204..=335`)
        //   are piled up by Tile 2 `[201, 400]` at `origin_pos = 204 in [201, 400]` (`owned = true`, `VD_T = 6, RD_T = 14`,
        //   Normal `Q = 18` + `24` WT reads -> `LikelySomatic 0/0:24:0`) and roll 5'-left via `Switch 35` across seam `200`
        //   to `start_pos = 164 <= 200`, matching untiled byte-for-byte in both somatic and simple modes.
        let mut prng = 0x9E37_79B9_7F4A_7C15u64;
        let mut halo_ref = Vec::with_capacity(2000);
        for _ in 0..2000usize {
            prng ^= prng << 13;
            prng ^= prng >> 7;
            prng ^= prng << 17;
            halo_ref.push(b"ACGT"[(prng & 3) as usize]);
        }
        halo_ref[163] = b'T'; // 1-based 164
        for k in 0..57usize {
            let base0 = 164 + 3 * k; // 1-based 165..=335
            halo_ref[base0] = b'A';
            halo_ref[base0 + 1] = b'A';
            halo_ref[base0 + 2] = b'G';
        }
        halo_ref[479] = b'A';
        let halo_fa = dir.path().join("halo_realign.fa");
        let halo_fai = dir.path().join("halo_realign.fa.fai");
        std::fs::write(
            &halo_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&halo_ref).unwrap()),
        )
        .unwrap();
        std::fs::write(&halo_fai, "chr1\t2000\t6\t2000\t2001\n").unwrap();

        let halo_t_bam = dir.path().join("halo_realign_t.bam");
        let halo_n_bam = dir.path().join("halo_realign_n.bam");
        let mk_halo_ref_read = |name: &str, start_1: usize, len: usize, q: u8| -> RecordBuf {
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(halo_ref[(start_1 - 1)..(start_1 - 1 + len)].to_vec().into())
                .set_quality_scores(vec![q; len].into())
                .build()
        };

        let mk_span_204 = |name: &str, start_1: usize, q: u8| -> RecordBuf {
            let pre = 204 - start_1; // covers start_1..=203
            let post = 45; // covers 336..=380
            let mut seq = Vec::with_capacity(pre + post);
            seq.extend_from_slice(&halo_ref[(start_1 - 1)..203]);
            seq.extend_from_slice(&halo_ref[335..(335 + post)]);
            let cigar: Cigar = [
                Op::new(CigarKind::Match, pre),
                Op::new(CigarKind::Deletion, 132),
                Op::new(CigarKind::Match, post),
            ]
            .into_iter()
            .collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![q; pre + post].into())
                .build()
        };
        let mut ht_reads = Vec::new();
        for i in 0..6usize {
            ht_reads.push(mk_span_204(&format!("ht_span_{i}"), 168 + i, 35));
        }
        for i in 0..14usize {
            ht_reads.push(mk_halo_ref_read(&format!("ht_wt_{i}"), 201, 60, 35));
        }
        ht_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_test_bam(&halo_t_bam, "chr1", 2000, &ht_reads);

        let mut hn_reads = Vec::new();
        hn_reads.push(mk_span_204("hn_q18", 170, 18));
        for i in 0..24usize {
            hn_reads.push(mk_halo_ref_read(&format!("hn_wt_{i}"), 201, 60, 35));
        }
        hn_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_test_bam(&halo_n_bam, "chr1", 2000, &hn_reads);

        let run_halo_som = |tile_sz: u32| -> String {
            let mut cfg = crate::config::Config {
                bam: format!("{}|{}", halo_t_bam.display(), halo_n_bam.display()),
                reference: halo_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat: crate::config::COMPAT_OFF,
                tile_size: Some(tile_sz),
                realign: 1,
                indel_size: 200,
                sv_min_len: 500,
                nmfreq: 0.01,
                freq: 0.01,
                min_reads: 2,
                threads: 1,
                ..Default::default()
            };
            cfg.af_threshold = 0.01;
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert_eq!(
            run_halo_som(200),
            run_halo_som(500_000),
            "F-01.1 realign=1 somatic: Tile 2 call at origin_pos=204 rolling left to start_pos=164 must match untiled"
        );
        let run_halo_simp = |tile_sz: u32| -> String {
            let mut cfg = crate::config::Config {
                bam: halo_t_bam.to_string_lossy().into_owned(),
                reference: halo_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat: crate::config::COMPAT_OFF,
                tile_size: Some(tile_sz),
                realign: 1,
                indel_size: 200,
                sv_min_len: 500,
                nmfreq: 0.01,
                freq: 0.01,
                min_reads: 2,
                threads: 1,
                ..Default::default()
            };
            cfg.af_threshold = 0.01;
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert_eq!(
            run_halo_simp(200),
            run_halo_simp(500_000),
            "F-01.1 realign=1 simple: Tile 2 call at origin_pos=204 rolling left to start_pos=164 must match untiled"
        );
    }

    #[test]
    fn lane1_fix_r1_f01_2_three_tile_somatic_next_held_single_post_pass() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind as CigarKind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        let dir = tempfile::TempDir::new().unwrap();
        let ref_fa = dir.path().join("e2e_ref2.fa");
        let ref_fai = dir.path().join("e2e_ref2.fa.fai");
        let mut ref_seq = Vec::with_capacity(2000);
        for i in 0..2000usize {
            ref_seq.push(b"ACGT"[((i * 13) ^ (i / 7)) & 3]);
        }
        ref_seq[479] = b'A';
        ref_seq[499] = b'C'; // pos 500
        for b in &mut ref_seq[500..545] {
            *b = b'A';
        }
        ref_seq[545] = b'G'; // pos 546
        std::fs::write(
            &ref_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        std::fs::write(&ref_fai, "chr1\t2000\t6\t2000\t2001\n").unwrap();
        let mk_snv_read =
            |name: &str, start_1: usize, len: usize, snv_1: usize, alt: u8, q: u8| -> RecordBuf {
                let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
                let mut seq = ref_seq[(start_1 - 1)..(start_1 - 1 + len)].to_vec();
                seq[snv_1 - start_1] = alt;
                RecordBuf::builder()
                    .set_name(name)
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(start_1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![q; len].into())
                    .build()
            };

        // Subtest 1b (F-01.2): 3-tile somatic (`chr1:1-600`, `--tile-size 200` vs `--tile-size 500000`)
        // carrying `StrongSomatic (VD_T=6)` + `StrongLOH (VD_N=2, Q_N=11, !qstd, AF_N=0.02 -> is_noise!)`
        // from Tile 1 `[1, 200]` merged with higher-`VD_T` `StrongSomatic (VD_T=10)` from Tile 2 `[201, 400]`
        // across Tile 3 `[401, 600]`: `finalize_somatic_post_passes` MUST run once so `LikelySomatic` (`VD_T=10`)
        // is preserved rather than overwritten to `StrongSomatic`!
        let mut ref_f012 = ref_seq.clone();
        ref_f012[139] = b'C'; // 1-based 140
        for b in &mut ref_f012[140..225] {
            *b = b'A'; // 1-based 141..=225 homopolymer spanning Tile 1 [1,200] & Tile 2 [201,400]
        }
        ref_f012[225] = b'G'; // 1-based 226
        let f012_fa = dir.path().join("f012_ref.fa");
        let f012_fai = dir.path().join("f012_ref.fa.fai");
        std::fs::write(
            &f012_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_f012).unwrap()),
        )
        .unwrap();
        std::fs::write(&f012_fai, "chr1\t2000\t6\t2000\t2001\n").unwrap();

        let mk_f012_1d =
            |name: &str, start_1: usize, del_1: usize, total_qlen: usize, q: u8| -> RecordBuf {
                let pre = del_1 - start_1;
                let post = total_qlen - pre;
                let mut seq = Vec::with_capacity(total_qlen);
                seq.extend_from_slice(&ref_f012[(start_1 - 1)..(del_1 - 1)]);
                seq.extend_from_slice(&ref_f012[del_1..(del_1 + post)]);
                let cigar: Cigar = [
                    Op::new(CigarKind::Match, pre),
                    Op::new(CigarKind::Deletion, 1),
                    Op::new(CigarKind::Match, post),
                ]
                .into_iter()
                .collect();
                RecordBuf::builder()
                    .set_name(name)
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(start_1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![q; total_qlen].into())
                    .build()
            };
        let mk_f012_ref = |name: &str, start_1: usize, len: usize, q: u8| -> RecordBuf {
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start_1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(ref_f012[(start_1 - 1)..(start_1 - 1 + len)].to_vec().into())
                .set_quality_scores(vec![q; len].into())
                .build()
        };

        let f012_t_bam = dir.path().join("f012_t.bam");
        let f012_n_bam = dir.path().join("f012_n.bam");
        let mut f012_t_reads = Vec::new();
        // Tile 1 [1, 200] ONLY (starts at 155 -> `CigarParser` stops at 156, separate from Normal's 141!):
        // 6 Tumor `1D` reads (`StrongSomatic`, VD_T=6 -> Switch 35 rolls 155 -> 140)
        for i in 0..6usize {
            f012_t_reads.push(mk_f012_1d(
                &format!("t1_1d_{i}"),
                155 + (i % 2),
                165,
                42,
                35,
            ));
        }
        for i in 0..20usize {
            f012_t_reads.push(mk_f012_ref(&format!("t1_ref_{i}"), 105, 94, 35));
        }
        // Tile 2 [201, 400] ONLY (starts >= 205): 10 Tumor `1D` reads (`StrongSomatic`, VD_T=10 -> rolls 205 -> 140)
        for i in 0..10usize {
            f012_t_reads.push(mk_f012_1d(
                &format!("t2_1d_{i}"),
                205 + (i % 2),
                215,
                48,
                35,
            ));
        }
        for i in 0..20usize {
            f012_t_reads.push(mk_f012_ref(&format!("t2_ref_{i}"), 201, 55, 35));
        }
        // Tile 3 [401, 600]: active somatic SNV at 480
        for i in 0..6usize {
            f012_t_reads.push(mk_snv_read(
                &format!("t3_snv_{i}"),
                450 + i,
                60,
                480,
                b'G',
                35,
            ));
        }
        for i in 0..14usize {
            f012_t_reads.push(mk_f012_ref(&format!("t3_ref_{i}"), 450, 60, 35));
        }
        f012_t_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_test_bam(&f012_t_bam, "chr1", 2000, &f012_t_reads);

        let mut f012_n_reads = Vec::new();
        // Tile 1 [1, 200] ONLY: 2 Normal `1D` reads starting at 105..107 (`CigarParser` shifts to 141 -> `140: "CA" -> "C"`)
        // with uniform Q=11 (`base_qual = 5.0` so `11 >= base_qual + 5.0` counts in `hicnt`, while `11 < 12 && !qstd`
        // triggers `Variant::is_noise` during Switch 36!) + 98 WT reads (`AF_N = 2/100 = 0.02 < lofreq 0.025`)
        // -> `StrongLOH` before Switch 36, `LikelySomatic` after Switch 36!
        f012_n_reads.push(mk_f012_1d("n1_loh_noise_0", 105, 145, 85, 11));
        f012_n_reads.push(mk_f012_1d("n1_loh_noise_1", 107, 145, 85, 11));
        for i in 0..18usize {
            f012_n_reads.push(mk_f012_ref(&format!("n1_ref_{i}"), 105, 94, 35));
        }
        for i in 0..30usize {
            f012_n_reads.push(mk_f012_ref(&format!("n2_ref_{i}"), 201, 55, 35));
        }
        for i in 0..20usize {
            f012_n_reads.push(mk_f012_ref(&format!("n3_ref_{i}"), 450, 60, 35));
        }
        f012_n_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_test_bam(&f012_n_bam, "chr1", 2000, &f012_n_reads);

        let run_f012 = |compat: crate::config::CompatProfile, tile_sz: u32| -> String {
            let mut cfg = crate::config::Config {
                bam: format!("{}|{}", f012_t_bam.display(), f012_n_bam.display()),
                reference: f012_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat,
                tile_size: Some(tile_sz),
                realign: 0,
                read_pos: 0.0,
                base_qual: 5.0,
                lofreq: 0.15,
                mfreq: 0.01,
                freq: 0.01,
                min_reads: 2,
                threads: 1,
                ..Default::default()
            };
            cfg.af_threshold = 0.01;
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        // Under frozen `COMPAT_V1_2` (`Switch 56 = false`), non-vacuously guards single-pass `next_held`
        // (`LikelySomatic` preserved across 3-tile split rather than double-pass promoting to `StrongSomatic`);
        // under `COMPAT_V1_3` / `COMPAT_OFF` (`Switch 56` `somatic_is_noise_indel_strong = true`), verifies
        // `is_noise`-zeroed normal deletion promotes to `StrongSomatic` identically across untiled and 3-tile runs.
        for (compat, exp_status) in [
            (crate::config::COMPAT_V1_2, "STATUS=LikelySomatic"),
            (crate::config::COMPAT_V1_3, "STATUS=StrongSomatic"),
            (crate::config::COMPAT_OFF, "STATUS=StrongSomatic"),
        ] {
            let f012_untiled = run_f012(compat, 500_000);
            assert!(
                f012_untiled.contains("chr1\t140\t.\tCA\tC\t")
                    && f012_untiled.contains(exp_status)
                    && f012_untiled.contains(";VD=10;"),
                "F-01.2 untiled ({:?}) must emit {exp_status} with VD=10 at pos 140, got:\n{f012_untiled}",
                compat.target
            );
            let f012_tiled = run_f012(compat, 200);
            assert_eq!(
                f012_tiled, f012_untiled,
                "F-01.2 ({:?}): 3-tile somatic next_held must run finalize_somatic_post_passes once and match untiled ({exp_status})",
                compat.target
            );
        }

        // Subtest 1c (F-04): NON-VACUOUS split-tile single-allele VCF (`!vcf_all_alleles`, `realign: 1`, `indel_size: 200`)
        // using a PRNG non-repeating reference and soft-clipped split reads across `181..=330` (`150` bp > `sv_min_len = 50`):
        // - In Tile 1 `[1, 200]`: 10 SNV `A -> G` reads at `180` (`AF = 10/17 = 0.5882`), 4 WT reads, and
        //   3 left-split `35M 35S` reads (`146..=180`, `35S = ref_f04[330..365]`) realigning to `<DEL>` at `POS = 180` (`AF = 3/17 = 0.1765`).
        // - In Tile 2 `[201, 400]`: 6 right-split `35S 50M` reads (`331..=380`, `35S = ref_f04[145..180]`) realign via
        //   `realignlgdel` (`find_bp` returns `bp = 181 < 201` without `partial_pipeline`!) to an UNOWNED `<DEL>` at
        //   `POS = 180` with `VD = 6, RD = 0, DP = 6, AF = 1.00 > 0.5882`!
        let mut f04_prng = 0xD1B5_4A32_D192_ED03u64;
        let mut ref_f04 = Vec::with_capacity(2000);
        for _ in 0..2000usize {
            f04_prng ^= f04_prng << 13;
            f04_prng ^= f04_prng >> 7;
            f04_prng ^= f04_prng << 17;
            ref_f04.push(b"ACGT"[(f04_prng & 3) as usize]);
        }
        ref_f04[179] = b'A'; // 1-based 180
                             // Ensure 180 != 330 so `find_bp` does not shift `bp = 181` to `180`!
        ref_f04[329] = b'C'; // 1-based 330 ('C' != 'A' at 180)
                             // Ensure 181 != 331 so `realignlgdel` does not shift right!
        ref_f04[180] = b'T'; // 1-based 181
        ref_f04[330] = b'G'; // 1-based 331 ('G' != 'T')
        let f04_fa = dir.path().join("f04_ref.fa");
        let f04_fai = dir.path().join("f04_ref.fa.fai");
        std::fs::write(
            &f04_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_f04).unwrap()),
        )
        .unwrap();
        std::fs::write(&f04_fai, "chr1\t2000\t6\t2000\t2001\n").unwrap();

        let f04_t_bam = dir.path().join("f04_t.bam");
        let mut f04_reads = Vec::new();
        // 8 SNV reads (`A -> G` at 180) ending at 195 -> in Tile 1 [1, 200] ONLY (`AF_SNV = 8/20 = 0.4000`)
        for i in 0..8usize {
            let s1 = 140 + (i % 4);
            let len = 55;
            let mut seq = ref_f04[(s1 - 1)..(s1 - 1 + len)].to_vec();
            seq[180 - s1] = b'G';
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            f04_reads.push(
                RecordBuf::builder()
                    .set_name(format!("f04_snv_{i}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(s1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![35u8; len].into())
                    .build(),
            );
        }
        // 9 WT reads ending at 195 -> in Tile 1 [1, 200] ONLY (`8 + 9 + 3 = 20` total depth at 180;
        // in untiled `[1, 600]`, 150-bp deletion at `bp = 181` has `VD = 9, DP = 26 -> AF = 0.3462 < 0.4000`!)
        for i in 0..9usize {
            let s1 = 140 + (i % 4);
            let len = 55;
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            f04_reads.push(
                RecordBuf::builder()
                    .set_name(format!("f04_wt_{i}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(s1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(ref_f04[(s1 - 1)..(s1 - 1 + len)].to_vec().into())
                    .set_quality_scores(vec![35u8; len].into())
                    .build(),
            );
        }
        // 3 left-split `35M 35S` reads (`146..=180`, `35S = ref_f04[330..365]`, i.e., 1-based `331..=365`) -> in Tile 1 [1, 200] ONLY!
        for i in 0..3usize {
            let s1 = 146;
            let m_len = 35; // covers 146..=180
            let s_len = 35; // 1-based 331..=365
            let mut seq = Vec::with_capacity(m_len + s_len);
            seq.extend_from_slice(&ref_f04[(s1 - 1)..180]);
            seq.extend_from_slice(&ref_f04[330..(330 + s_len)]);
            let cigar: Cigar = [
                Op::new(CigarKind::Match, m_len),
                Op::new(CigarKind::SoftClip, s_len),
            ]
            .into_iter()
            .collect();
            f04_reads.push(
                RecordBuf::builder()
                    .set_name(format!("f04_lsplit_{i}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(s1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![35u8; m_len + s_len].into())
                    .build(),
            );
        }
        // 6 right-split `35S 50M` reads (`331..=380`, `35S = ref_f04[145..180]`, i.e., 1-based `146..=180`) -> in Tile 2 [201, 400] ONLY!
        let mut f04_t2_only_reads = Vec::new();
        for i in 0..6usize {
            let s1 = 331;
            let s_len = 35;
            let m_len = 50;
            let mut seq = Vec::with_capacity(s_len + m_len);
            seq.extend_from_slice(&ref_f04[145..180]);
            seq.extend_from_slice(&ref_f04[330..(330 + m_len)]);
            let cigar: Cigar = [
                Op::new(CigarKind::SoftClip, s_len),
                Op::new(CigarKind::Match, m_len),
            ]
            .into_iter()
            .collect();
            let rec = RecordBuf::builder()
                .set_name(format!("f04_rsplit_{i}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(s1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![35u8; s_len + m_len].into())
                .build();
            f04_t2_only_reads.push(rec.clone());
            f04_reads.push(rec);
        }
        f04_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_test_bam(&f04_t_bam, "chr1", 2000, &f04_reads);
        let f04_t2_only_bam = dir.path().join("f04_t2_only.bam");
        write_test_bam(&f04_t2_only_bam, "chr1", 2000, &f04_t2_only_reads);

        // Non-vacuity proof: when Tile 1 `[1, 200]` has 0 reads (`f04_t2_only_bam`), Tile 2 `[201, 400]`
        // genuinely emits the unowned realigned 150-bp deletion anchored at `POS = 180` with `AF = 0.5 > 0.4` (`HIAF = 1.0000`)!
        {
            let cfg_t2_only = crate::config::Config {
                bam: f04_t2_only_bam.to_string_lossy().into_owned(),
                reference: f04_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat: crate::config::COMPAT_VARDICTJAVA_1_8_3,
                vcf_all_alleles: false,
                realign: 1,
                indel_size: 200,
                sv_min_len: 500,
                freq: 0.01,
                min_reads: 2,
                tile_size: Some(200),
                threads: 1,
                ..Default::default()
            };
            let mut t2_out = Vec::new();
            run_with_writer(&cfg_t2_only, &mut t2_out).unwrap();
            let t2_vcf = String::from_utf8(t2_out).unwrap();
            let t2_body: Vec<&str> = t2_vcf.lines().filter(|l| !l.starts_with('#')).collect();
            assert!(
                t2_body.iter().any(|l| l.starts_with("chr1\t180\t.\t")
                    && l.contains("\tA\t")
                    && l.contains(";AF=0.5;")
                    && l.contains(";HIAF=1.0000;")),
                "F-04 non-vacuity check: Tile 2 [201, 400] MUST genuinely emit unowned AF=0.5 (> SNV AF=0.4) 150-bp deletion at pos 180, got:\n{t2_vcf}"
            );
        }

        let run_f04_simple = |tile_sz: u32| -> String {
            let cfg = crate::config::Config {
                bam: f04_t_bam.to_string_lossy().into_owned(),
                reference: f04_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat: crate::config::COMPAT_VARDICTJAVA_1_8_3,
                vcf_all_alleles: false,
                realign: 1,
                indel_size: 200,
                sv_min_len: 500,
                freq: 0.01,
                min_reads: 2,
                tile_size: Some(tile_sz),
                threads: 1,
                ..Default::default()
            };
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        let f04_simp_untiled = run_f04_simple(500_000);
        assert!(
            f04_simp_untiled.starts_with("chr1\t180\t.\tA\tG\t"),
            "F-04 simple untiled oracle must pick owned SNV A->G at pos 180, got:\n{f04_simp_untiled}"
        );
        assert_eq!(
            run_f04_simple(200),
            f04_simp_untiled,
            "F-04 simple: Tile 2 unowned AF=1.0 spanning deletion must not clobber Tile 1 owned SNV at pos 180"
        );

        let run_f04_somatic = |tile_sz: u32| -> String {
            let cfg = crate::config::Config {
                bam: format!("{}|{}", f04_t_bam.display(), f012_n_bam.display()),
                reference: f04_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat: crate::config::COMPAT_VARDICTJAVA_1_8_3,
                vcf_all_alleles: false,
                realign: 1,
                indel_size: 200,
                sv_min_len: 500,
                freq: 0.01,
                min_reads: 2,
                tile_size: Some(tile_sz),
                threads: 1,
                ..Default::default()
            };
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        let f04_som_untiled = run_f04_somatic(500_000);
        assert!(
            f04_som_untiled.starts_with("chr1\t180\t.\tA\tG\t"),
            "F-04 somatic untiled oracle must pick owned SNV A->G at pos 180, got:\n{f04_som_untiled}"
        );
        assert_eq!(
            run_f04_somatic(200),
            f04_som_untiled,
            "F-04 somatic: Tile 2 unowned AF=1.0 spanning deletion must not clobber Tile 1 owned SNV at pos 180"
        );

        // Subtest 1d (Ponytail #2 + Re-Review #1): right-split-only medium deletion (`150 bp <= indel_size = 200`)
        // with 100-bp reads straddling the `200 | 201` split-tile boundary:
        // - `0` `lsplit` reads in Tile 1 `[1, 200]`,
        // - `8` 100-bp SNV (`A -> G` at `180`, `140..=239`) + `9` 100-bp WT reads (`140..=239`) straddling `200 | 201` (`RD = 17` at `181`),
        // - `6` `rsplit` reads (`35S 50M` at `331..=380`) in Tile 2 `[201, 400]`.
        // Skipping seam-straddling reads via `record_overlaps_region` drops all 17 reads (`RD = 0, AF = 0.5000`),
        // clobbering Tile 1's `AF = 8/17 = 0.4706` SNV in single-allele VCF and emitting wrong `RD = 0` in `-A` and `.var`.
        let f04_ro_bam = dir.path().join("f04_right_only.bam");
        let mut f04_ro_reads: Vec<RecordBuf> = Vec::new();
        for i in 0..8usize {
            let s1 = 140 + (i % 4);
            let len = 100;
            let mut seq = ref_f04[(s1 - 1)..(s1 - 1 + len)].to_vec();
            seq[180 - s1] = b'G';
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            f04_ro_reads.push(
                RecordBuf::builder()
                    .set_name(format!("f04_ro_snv_{i}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(s1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![35u8; len].into())
                    .build(),
            );
        }
        for i in 0..9usize {
            let s1 = 140 + (i % 4);
            let len = 100;
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            f04_ro_reads.push(
                RecordBuf::builder()
                    .set_name(format!("f04_ro_wt_{i}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(s1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(ref_f04[(s1 - 1)..(s1 - 1 + len)].to_vec().into())
                    .set_quality_scores(vec![35u8; len].into())
                    .build(),
            );
        }
        f04_ro_reads.extend(f04_t2_only_reads.iter().cloned());
        f04_ro_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        write_test_bam(&f04_ro_bam, "chr1", 2000, &f04_ro_reads);

        let run_f04_ro = |bam_spec: String,
                          tile_sz: u32,
                          indel_sz: u32,
                          all_alleles: bool,
                          out_vcf: bool|
         -> String {
            let cfg = crate::config::Config {
                bam: bam_spec,
                reference: f04_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-600".to_string()),
                compat: crate::config::COMPAT_VARDICTJAVA_1_8_3,
                vcf_all_alleles: all_alleles,
                emit_intermediate: !out_vcf,
                realign: 1,
                indel_size: indel_sz,
                sv_min_len: 500,
                freq: 0.01,
                min_reads: 2,
                tile_size: Some(tile_sz),
                threads: 1,
                ..Default::default()
            };
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        let ro_simple_bam = f04_ro_bam.to_string_lossy().into_owned();
        let ro_somatic_bam = format!("{}|{}", f04_ro_bam.display(), f012_n_bam.display());
        for (mode_label, bam_spec) in [("simple", ro_simple_bam), ("somatic", ro_somatic_bam)] {
            for indel_sz in [200u32, 50u32] {
                // 1) Single-allele VCF (`!vcf_all_alleles`): SNV `A -> G` (`AF = 0.4706`) beats DEL (`AF = 0.2609`)
                let u_single = run_f04_ro(bam_spec.clone(), 500_000, indel_sz, false, true);
                let t_single = run_f04_ro(bam_spec.clone(), 200, indel_sz, false, true);
                assert!(
                    u_single.starts_with("chr1\t180\t.\tA\tG\t"),
                    "Subtest 1d ({mode_label} indel_size={indel_sz} single-allele untiled): expected SNV A->G at 180, got:\n{u_single}"
                );
                assert_eq!(
                    t_single, u_single,
                    "Subtest 1d ({mode_label} indel_size={indel_sz} single-allele VCF): Tiled must match Untiled"
                );
                // 2) `--vcf-all-alleles` VCF: both SNV and 150-bp DEL emitted with exact RD=17, DP=23, AF=0.2609
                let u_all = run_f04_ro(bam_spec.clone(), 500_000, indel_sz, true, true);
                let t_all = run_f04_ro(bam_spec.clone(), 200, indel_sz, true, true);
                assert!(
                    u_all.contains(";HIAF=0.2609;") || u_all.contains(":0.2609:"),
                    "Subtest 1d ({mode_label} indel_size={indel_sz} -A untiled): expected DEL HIAF=0.2609 (6/23 with RD=17), got:\n{u_all}"
                );
                assert_eq!(
                    t_all, u_all,
                    "Subtest 1d ({mode_label} indel_size={indel_sz} --vcf-all-alleles VCF): Tiled must match Untiled"
                );
                // 3) Intermediate `.var`: exact parity
                let u_var = run_f04_ro(bam_spec.clone(), 500_000, indel_sz, false, false);
                let t_var = run_f04_ro(bam_spec.clone(), 200, indel_sz, false, false);
                assert_eq!(
                    t_var, u_var,
                    "Subtest 1d ({mode_label} indel_size={indel_sz} .var): Tiled must match Untiled"
                );
            }
        }

        // Subtest 1e (Re-Review #3): 3'-clip loop in `realignlgdel` (`p = 203 >= 201` in Tile 2)
        // where repeat left-alignment shifts `bp` from `204` left to `199 < 201`, plus 100-bp
        // straddling WT reads (`150..=249` across `200 | 201`):
        {
            let mut ref_1e = ref_f04.clone();
            // Make 1-based `199..=203` match `349..=353` (`5 bp` repeat) while `198 != 348`:
            ref_1e[197] = b'A';
            ref_1e[347] = b'C';
            for off in 0..5usize {
                ref_1e[198 + off] = b'T';
                ref_1e[348 + off] = b'T';
            }
            let fa_1e = dir.path().join("f04_1e.fa");
            let fai_1e = dir.path().join("f04_1e.fa.fai");
            std::fs::write(
                &fa_1e,
                format!(">chr1\n{}\n", std::str::from_utf8(&ref_1e).unwrap()),
            )
            .unwrap();
            std::fs::write(&fai_1e, "chr1\t2000\t6\t2000\t2001\n").unwrap();

            let bam_1e = dir.path().join("f04_1e.bam");
            let mut reads_1e: Vec<RecordBuf> = Vec::new();
            // 12 100-bp WT reads `150..=249` straddling `200 | 201`:
            for i in 0..12usize {
                let s1 = 150 + (i / 3);
                let len = 100;
                let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
                reads_1e.push(
                    RecordBuf::builder()
                        .set_name(format!("r1e_wt_{i}"))
                        .set_flags(Flags::empty())
                        .set_reference_sequence_id(0)
                        .set_alignment_start(Position::try_from(s1).unwrap())
                        .set_mapping_quality(
                            noodles::sam::alignment::record::MappingQuality::try_from(60u8)
                                .unwrap(),
                        )
                        .set_cigar(cigar)
                        .set_sequence(ref_1e[(s1 - 1)..(s1 - 1 + len)].to_vec().into())
                        .set_quality_scores(vec![35u8; len].into())
                        .build(),
                );
            }
            // 6 `50M 35S` reads starting at `154` (`154..=203` -> `soft_clips_3_end` at `p = 203 >= 201` in Tile 2!
            // Wait: `154..=203` overlaps BOTH Tile 1 and Tile 2, so in Tile 2 `p = 203 >= 201` is inside Tile 2 `[201, 400]`
            // and `soft_clips_3_end[203]` shifts `bp` from `204` left to `199 < 201`!):
            for i in 0..6usize {
                let s1 = 154;
                let m_len = 50; // 154..=203 (`p = 203` in Tile 2 `[201, 400]`)
                let s_len = 35; // 1-based `354..=388` (`150 bp` deletion)
                let mut seq = Vec::with_capacity(m_len + s_len);
                seq.extend_from_slice(&ref_1e[(s1 - 1)..(s1 - 1 + m_len)]);
                seq.extend_from_slice(&ref_1e[353..(353 + s_len)]);
                let cigar: Cigar = [
                    Op::new(CigarKind::Match, m_len),
                    Op::new(CigarKind::SoftClip, s_len),
                ]
                .into_iter()
                .collect();
                reads_1e.push(
                    RecordBuf::builder()
                        .set_name(format!("r1e_sc3_{i}"))
                        .set_flags(Flags::empty())
                        .set_reference_sequence_id(0)
                        .set_alignment_start(Position::try_from(s1).unwrap())
                        .set_mapping_quality(
                            noodles::sam::alignment::record::MappingQuality::try_from(60u8)
                                .unwrap(),
                        )
                        .set_cigar(cigar)
                        .set_sequence(seq.into())
                        .set_quality_scores(vec![35u8; m_len + s_len].into())
                        .build(),
                );
            }
            reads_1e.sort_by_key(|r| r.alignment_start().unwrap().get());
            write_test_bam(&bam_1e, "chr1", 2000, &reads_1e);

            let run_1e = |tile_sz: u32, out_vcf: bool| -> String {
                let cfg = crate::config::Config {
                    bam: bam_1e.to_string_lossy().into_owned(),
                    reference: fa_1e.to_string_lossy().into_owned(),
                    region: Some("chr1:1-600".to_string()),
                    compat: crate::config::COMPAT_OFF,
                    emit_intermediate: !out_vcf,
                    realign: 1,
                    indel_size: 200,
                    sv_min_len: 500,
                    freq: 0.01,
                    min_reads: 2,
                    tile_size: Some(tile_sz),
                    threads: 1,
                    ..Default::default()
                };
                let mut out = Vec::new();
                run_with_writer(&cfg, &mut out).unwrap();
                String::from_utf8(out)
                    .unwrap()
                    .lines()
                    .filter(|l| !l.starts_with('#'))
                    .collect::<Vec<_>>()
                    .join("\n")
            };
            assert_eq!(
                run_1e(200, true),
                run_1e(500_000, true),
                "Subtest 1e (3'-clip repeat-shifted bp < region_start VCF): Tiled must match Untiled"
            );
            assert_eq!(
                run_1e(200, false),
                run_1e(500_000, false),
                "Subtest 1e (3'-clip repeat-shifted bp < region_start .var): Tiled must match Untiled"
            );
        }

        // Subtest 2 (F-10(1) & F-03): `-p --compat=off` left-aligns deletion across unloaded 5' FASTA chunk
        // using a 2-exon BED (`chr1:495-505` and `chr1:540-550`), AND paired `-p --compat=off` VCF emits `ALT=.`!
        let mut p_reads = Vec::new();
        for i in 0..8usize {
            let start_1 = 520 + (i % 4);
            let pre_len = 543 - start_1;
            let post_len = 60 - pre_len;
            let mut seq = Vec::new();
            seq.extend_from_slice(&ref_seq[(start_1 - 1)..(start_1 - 1 + pre_len)]);
            seq.extend_from_slice(&ref_seq[544..(544 + post_len)]);
            let cigar: Cigar = [
                Op::new(CigarKind::Match, pre_len),
                Op::new(CigarKind::Deletion, 2),
                Op::new(CigarKind::Match, post_len),
            ]
            .into_iter()
            .collect();
            p_reads.push(
                RecordBuf::builder()
                    .set_name(format!("p_del_{i}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(start_1).unwrap())
                    .set_mapping_quality(
                        noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                    )
                    .set_cigar(cigar)
                    .set_sequence(seq.into())
                    .set_quality_scores(vec![35u8; 60].into())
                    .build(),
            );
        }
        p_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        let p_bam = dir.path().join("pileup_la.bam");
        write_test_bam(&p_bam, "chr1", 2000, &p_reads);

        let bed_2exon = dir.path().join("two_exons.bed");
        // 1-based start/end columns with zero_based = false (`-z 0`): [495..505] and [540..550]
        std::fs::write(&bed_2exon, "chr1\t495\t505\tG1\nchr1\t540\t550\tG1\n").unwrap();

        let cfg_p_la = crate::config::Config {
            bam: p_bam.to_string_lossy().into_owned(),
            reference: ref_fa.to_string_lossy().into_owned(),
            bed: Some(bed_2exon.to_string_lossy().into_owned()),
            col_chr: 0,
            col_start: 1,
            col_end: 2,
            col_seg_start: 1,
            col_seg_end: 2,
            col_gene: Some(3),
            column_for_chromosome: Some(0),
            zero_based: false,
            zero_based_defined: true,
            pileup: true,
            max_region_len: 17,
            compat: crate::config::COMPAT_OFF,
            threads: 1,
            ..Default::default()
        };
        let mut p_out = Vec::new();
        run_with_writer(&cfg_p_la, &mut p_out).unwrap();
        let p_vcf = String::from_utf8(p_out).unwrap();
        assert!(
            p_vcf.lines().any(|l| l.starts_with("chr1\t500\t.\tCAA\tC\t")),
            "F-10(1): -p --compat=off must run ensure_left_align_ref_chunks and roll homopolymer deletion to pos 500, got:\n{p_vcf}"
        );
        assert!(
            p_vcf.lines().any(|l| l.starts_with("chr1\t543\t.\tA\t.\t")),
            "F-03: -p --compat=off must preserve shifted reference pileup row at 543 with ALT=., got:\n{p_vcf}"
        );

        // Paired `-p --compat=off` VCF: preserved shifted reference row at 543 must also emit canonical `ALT=.`!
        let mut cfg_p_paired = cfg_p_la.clone();
        cfg_p_paired.bam = format!("{}|{}", p_bam.display(), f012_n_bam.display());
        let mut p_paired_out = Vec::new();
        run_with_writer(&cfg_p_paired, &mut p_paired_out).unwrap();
        let p_paired_vcf = String::from_utf8(p_paired_out).unwrap();
        assert!(
            p_paired_vcf
                .lines()
                .any(|l| l.starts_with("chr1\t500\t.\tCAA\tC\t")),
            "F-10(1) somatic -p: homopolymer deletion must roll to pos 500, got:\n{p_paired_vcf}"
        );
        assert!(
            p_paired_vcf
                .lines()
                .any(|l| l.starts_with("chr1\t543\t.\tA\t.\t")),
            "F-03 somatic -p: preserved shifted reference row at 543 must emit canonical ALT=., got:\n{p_paired_vcf}"
        );

        // Subtest 3 (F-05): Single-allele (`vcf_all_alleles = false`, `multi_sv_buckets = true`)
        // SpillableVcfAccumulator multi-pass disk spill (`with_limits(128, 2)`) vs unspilled (`usize::MAX`)!
        let mk_sv_single_cand =
            |pos: i32, end: i32, r: &str, a: &str, af: f64, info: &str| -> RawVcfCandidate {
                let event = crate::output::vcf::SingleVcfEvent::Record(mk_test_single_vcf_rec(
                    "chr1", pos, r, a, "PASS", info, false, true, false,
                ));
                RawVcfCandidate {
                    start_pos: pos,
                    af_4dp: af,
                    event,
                    all_alleles: single_allele_sv_meta_opt(end, a, true),
                }
            };
        let sv_feed = vec![
            mk_sv_single_cand(999, 999, "A", "T", 0.2000, "snv_loser_T"),
            mk_sv_single_cand(999, 1100, "A", "<DUP>", 0.2500, "dup_1100_low"),
            mk_sv_single_cand(999, 1250, "A", "<DUP>", 0.4500, "dup_1250_win"),
            mk_sv_single_cand(999, 999, "A", "G", 0.3500, "snv_winner_G"),
            mk_sv_single_cand(999, 1100, "A", "<INV>", 0.3000, "inv_1100_win"),
            mk_sv_single_cand(999, 1100, "A", "<DUP>", 0.4000, "dup_1100_win"),
            mk_sv_single_cand(1050, 1200, "C", "<DEL>", 0.5000, "del_1050_1200"),
            mk_sv_single_cand(1050, 1400, "C", "<DEL>", 0.3000, "del_1050_1400"),
        ];
        let run_sv_acc = |max_bytes: usize, max_fanin: usize| -> (usize, Vec<String>) {
            let mut acc: SpillableVcfAccumulator<RawVcfCandidate> =
                SpillableVcfAccumulator::with_limits(max_bytes, max_fanin);
            acc.multi_sv_buckets = true;
            for c in sv_feed.clone() {
                acc.insert("chr1", c).unwrap();
            }
            let spills = acc.spilled_runs.get("chr1").map_or(0, Vec::len);
            let cfg = crate::config::Config {
                compat: crate::config::COMPAT_OFF,
                ..Default::default()
            };
            let mut out = Vec::new();
            emit_single_vcf_accumulator(acc, &cfg, &mut out).unwrap();
            let infos = String::from_utf8(out)
                .unwrap()
                .lines()
                .map(|l| l.split('\t').nth(7).unwrap().to_string())
                .collect();
            (spills, infos)
        };
        let (unspilled_n, unspilled_infos) = run_sv_acc(usize::MAX, 64);
        assert_eq!(unspilled_n, 0);
        let (spilled_n, spilled_infos) = run_sv_acc(128, 2);
        assert!(
            spilled_n >= 4,
            "expected >= 4 spill runs for multi-pass single-allele SV merge, got {spilled_n}"
        );
        assert_eq!(spilled_infos, unspilled_infos);
        assert_eq!(
            unspilled_infos,
            vec![
                "snv_winner_G",
                "dup_1100_win",
                "inv_1100_win",
                "dup_1250_win",
                "del_1050_1200",
                "del_1050_1400",
            ]
        );
    }

    #[test]
    fn lane1_fix_r1_seam_owned_partition_and_switch36_tie() {
        let mk_seam_var =
            |pos: i32, r: &str, a: &str, vd: i32, rd: i32, q: f64| -> crate::variations::Variant {
                let mut v = crate::variations::Variant::new();
                v.start_pos = pos;
                v.end_pos = pos + (r.len() as i32).saturating_sub(1);
                v.ref_allele = r.to_string();
                v.var_allele = a.to_string();
                v.var_type = v.var_type();
                v.pos_coverage = vd;
                v.fwd = vd / 2;
                v.rev = vd - v.fwd;
                v.ref_fwd_cov = rd / 2;
                v.ref_rev_cov = rd - v.ref_fwd_cov;
                v.total_pos_cov = vd + rd;
                v.frequency = if v.total_pos_cov > 0 {
                    vd as f64 / v.total_pos_cov as f64
                } else {
                    0.0
                };
                v.hicnt = vd;
                v.hicov = vd + rd;
                v.hi_freq = v.frequency;
                v.mean_quality = q;
                v.mean_mapping_quality = 60.0;
                v.mean_position = 25.0;
                v.hq_lq_ratio = 20.0;
                v.pstd = true;
                v.qstd = true;
                v
            };
        let cfg_seam_off = crate::config::Config {
            compat: crate::config::COMPAT_OFF,
            freq: 0.01,
            min_reads: 2,
            ..Default::default()
        };
        let simple_seam_out = dedup_simple_seam_owned_vec(
            &cfg_seam_off,
            vec![
                (true, 220, mk_seam_var(220, "C", "T", 8, 12, 35.0)),
                (false, 190, mk_seam_var(190, "G", "A", 10, 10, 35.0)),
                (false, 204, mk_seam_var(164, "TAAG", "T", 8, 0, 35.0)),
                (true, 204, mk_seam_var(164, "TAAG", "T", 8, 14, 35.0)),
            ],
        );
        let simple_pos_rd: Vec<(i32, i32, i32)> = simple_seam_out
            .iter()
            .map(|(orig, v)| (*orig, v.start_pos, v.ref_fwd_cov + v.ref_rev_cov))
            .collect();
        assert_eq!(
            simple_pos_rd,
            vec![(204, 164, 14), (190, 190, 10), (220, 220, 12)],
            "dedup_simple_seam_owned_vec must keep owned RD=14 at start_pos=164 (origin_pos=204) and restore ascending coordinate_sorted_vars order"
        );
        // Verify Direction 2 of `tile_owns_pos(origin_pos, ...)`: `origin_pos = 204 > 200` rolling left via
        // `Switch 35` to `start_pos = 164 <= 200` MUST be `owned = false` in Tile 1 `[1, 200]` and `owned = true`
        // in Tile 2 `[201, 400]`!
        assert!(
            !tile_owns_pos(
                204,
                crate::types::Pos1(1),
                crate::types::Pos1(200),
                crate::types::Pos1(1),
                crate::types::Pos1(600),
            ),
            "origin_pos=204 in Tile 1 [1, 200] must be unowned even when Switch 35 rolls start_pos to 164 <= 200"
        );
        assert!(
            tile_owns_pos(
                204,
                crate::types::Pos1(201),
                crate::types::Pos1(400),
                crate::types::Pos1(1),
                crate::types::Pos1(600),
            ),
            "origin_pos=204 in Tile 2 [201, 400] must be owned even when Switch 35 rolls start_pos to 164 <= 200"
        );

        let empty_sp = rustc_hash::FxHashSet::default();
        let u_som = crate::postprocess::somatic::SomaticVariant {
            variant1: mk_seam_var(164, "TAAG", "T", 8, 0, 35.0),
            variant2: Some(mk_seam_var(164, "TAAG", "T", 4, 16, 35.0)),
            status: "Germline".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: true,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let o_som = crate::postprocess::somatic::SomaticVariant {
            variant1: mk_seam_var(164, "TAAG", "T", 8, 14, 35.0),
            variant2: Some(mk_seam_var(164, "T", "T", 0, 20, 35.0)),
            status: "StrongSomatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let u_upstream = crate::postprocess::somatic::SomaticVariant {
            variant1: mk_seam_var(185, "G", "T", 9, 11, 35.0),
            variant2: Some(mk_seam_var(185, "G", "G", 0, 20, 35.0)),
            status: "StrongSomatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let som_seam_out = finalize_somatic_seam_owned_vec(
            &cfg_seam_off,
            &empty_sp,
            vec![
                (false, 204, u_som),
                (true, 204, o_som),
                (false, 185, u_upstream),
            ],
            &[],
        );
        let som_summary: Vec<(i32, i32, i32, i32, &str)> = som_seam_out
            .iter()
            .map(|(orig, sv)| {
                (
                    *orig,
                    sv.variant1.start_pos,
                    sv.variant1.ref_fwd_cov + sv.variant1.ref_rev_cov,
                    sv.variant2.as_ref().map_or(0, |v| v.pos_coverage),
                    sv.status.as_str(),
                )
            })
            .collect();
        assert_eq!(
            som_summary,
            vec![
                (204, 164, 14, 4, "Germline"),
                (185, 185, 11, 0, "StrongSomatic"),
            ],
            "finalize_somatic_seam_owned_vec must partition owned ahead of unowned so Switch 36 selects owned RD_T=14 on (VD, QUAL) tie and restores coordinate order"
        );

        // Branch 1 of `Variant::is_noise` (`(qual < 4.5 || (qual < 12.0 && !qstd)) && pos_coverage <= 3`)
        // on an unowned zero-`RD_N` halo copy (`pos_coverage = 2 <= 3, qual = 11.0, qstd = false`) MUST
        // also be dropped (`n_covered = true`) rather than merged over an owned `LikelySomatic`:
        let mut u_branch1_v2 = mk_seam_var(164, "TAAG", "T", 2, 0, 11.0);
        u_branch1_v2.qstd = false;
        let u_branch1 = crate::postprocess::somatic::SomaticVariant {
            variant1: mk_seam_var(164, "TAAG", "T", 8, 0, 35.0),
            variant2: Some(u_branch1_v2),
            status: "StrongLOH".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: true,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let o_likely = crate::postprocess::somatic::SomaticVariant {
            variant1: mk_seam_var(164, "TAAG", "T", 8, 14, 35.0),
            variant2: Some(mk_seam_var(164, "TAAG", "T", 0, 24, 11.0)),
            status: "LikelySomatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: true,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let mut cfg_b1 = cfg_seam_off.clone();
        cfg_b1.base_qual = 5.0; // `11.0 >= base_qual` so Branch 2 is false; only Branch 1 catches it!
        let b1_out = finalize_somatic_seam_owned_vec(
            &cfg_b1,
            &empty_sp,
            vec![(false, 204, u_branch1), (true, 204, o_likely)],
            &[],
        );
        assert_eq!(b1_out.len(), 1);
        assert_eq!(b1_out[0].0, 204);
        assert_eq!(b1_out[0].1.status, "LikelySomatic");
        assert_eq!(
            b1_out[0].1.variant2.as_ref().map_or(-1, |v| v.pos_coverage),
            0
        );
    }

    #[test]
    fn pileup_sort_seam_finalizer_matches_issue211_multiset_contract() {
        let mk = |pos: i32| -> crate::variations::Variant {
            let mut v = crate::variations::Variant::new();
            v.start_pos = pos;
            v.end_pos = pos;
            v.ref_allele = "A".to_string();
            v.var_allele = "T".to_string();
            v.pos_coverage = 4;
            v.mean_quality = 30.0;
            v
        };
        let pos0_companion = || {
            let mut v = mk(0);
            v.end_pos = 0; // is_pos0_pileup_companion: !null_record && start == end == 0
            v
        };
        let cfg = crate::config::Config {
            pileup: true,
            pileup_sort: true,
            ..Default::default()
        };
        let items = vec![
            (true, 200, mk(210)),
            (true, 100, mk(100)),
            (false, 150, pos0_companion()),
            (false, 100, mk(100)), // unowned duplicate of the owned row above
            (true, 50, mk(50)),
        ];
        let out = dedup_simple_seam_owned_vec(&cfg, items);
        // #211 multiset contract: the unowned duplicate is removed because an owned twin
        // exists and every owned row survives; the unowned pos-0 companion has no owned twin,
        // so it is kept at its origin position. This differs from the Switch 53 branch, which
        // drops bypass rows unconditionally; the dense NA24385 40 kb slice verifies 0/0
        // multiset equality with default output for this rule.
        assert_eq!(
            out.len(),
            4,
            "sort-only drops only unowned rows with an owned twin"
        );
        let starts: Vec<i32> = out
            .iter()
            .map(|&(orig, ref v)| v.effective_sort_pos(orig))
            .collect();
        assert_eq!(
            starts,
            vec![50, 100, 150, 210],
            "seam rows must be ordered: {starts:?}"
        );

        // (a) Pos-0 companions are identified by origin: an owned companion at origin 100
        // must not suppress an unrelated unowned companion at origin 200.
        let distinct_origin = vec![
            (true, 100, pos0_companion()),
            (false, 200, pos0_companion()),
        ];
        let out = dedup_simple_seam_owned_vec(&cfg, distinct_origin);
        let origins: Vec<i32> = out.iter().map(|&(orig, _)| orig).collect();
        assert_eq!(
            origins,
            vec![100, 200],
            "companions at different origins are distinct rows: {origins:?}"
        );

        // (b) Same origin: the unowned companion duplicates the owned one and is suppressed.
        let same_origin = vec![
            (true, 100, pos0_companion()),
            (false, 100, pos0_companion()),
        ];
        let out = dedup_simple_seam_owned_vec(&cfg, same_origin);
        assert_eq!(
            out.len(),
            1,
            "an unowned companion at an owned origin is suppressed"
        );
        assert_eq!(out[0].0, 100);

        // Two identical unowned copies with no owned twin: keep only the first. Ceiling:
        // carry duplicates and genuine multiplicity are indistinguishable without per-tile
        // provenance; collapsing the repeat is what keeps the dense-slice multiset 0/0.
        let dup_unowned = vec![(false, 10, mk(10)), (false, 10, mk(10))];
        assert_eq!(
            dedup_simple_seam_owned_vec(&cfg, dup_unowned).len(),
            1,
            "repeat unowned copies are deduped like SplitVarDeduper"
        );
    }

    #[test]
    fn lane1_fix_r3_hold_from_straddle_sort_and_switch36_germline() {
        use noodles::core::Position;
        use noodles::sam::alignment::record::cigar::{op::Kind as CigarKind, Op};
        use noodles::sam::alignment::record::Flags;
        use noodles::sam::alignment::record_buf::Cigar;
        use noodles::sam::alignment::RecordBuf;

        // When `tile_size = 40_000 > SPLIT_TILE_SEAM_HALO_BP (32_768)`, Tile 1 `[1, 40_000]` has
        // `raw_hold_from = 40_000 - 32_768 = 7_232 > 1`.
        // Place `6 x "CTGATG"` (`MSI = 6 < 8`) across `7_215..=7_250` (`7_214 = 'A'`, `7_251 = 'A'`), straddling `7_232`:
        // - Tumor `6D` reads spanning `7_245..=7_250` have `origin_pos = 7_245 >= 7_232` and roll 5'-left
        //   via `Switch 35` to `start_pos = 7_214` (`StrongSomatic` before `Switch 36`).
        // - Normal `6D` reads ending inside the repeat at `7_229 < 7_232` have `origin_pos <= 7_229 < 7_232`
        //   and ALSO roll 5'-left via `Switch 35` to `start_pos = 7_214` (`StrongLOH` before `Switch 36`).
        // - An SNV `G -> T` at `7_220` (`MSI <= 5`) has `origin_pos = 7_220 < 7_232` and `start_pos = 7_220 < 7_232`.
        // - Active Tile 2 `[40_001, 80_000]` has an SNV at `50_000`.
        // Both Simple and Somatic modes (in both `.var` and VCF) MUST keep `tiled (40_000) == untiled (500_000)`:
        // strict ascending `coordinate_sorted_vars` order `[7_214, 7_220, 50_000]` and reconciled `STATUS=Germline`!
        let dir = tempfile::TempDir::new().unwrap();
        let ref_len = 80_200usize;
        let mut prng = 0x517C_C1B7_2722_0A95u64;
        let mut ref_seq = Vec::with_capacity(ref_len);
        for _ in 0..ref_len {
            prng ^= prng << 13;
            prng ^= prng >> 7;
            prng ^= prng << 17;
            ref_seq.push(b"ACGT"[(prng & 3) as usize]);
        }
        ref_seq[7_213] = b'A'; // 1-based 7_214
        for k in 0..6usize {
            let b0 = 7_214 + 6 * k; // 1-based 7_215..=7_250
            ref_seq[b0..b0 + 6].copy_from_slice(b"CTGATG");
        }
        ref_seq[7_250] = b'A'; // 1-based 7_251 (breaks CTGATG repeat cleanly; 7_220 is 'G')
        ref_seq[49_999] = b'C'; // 1-based 50_000 ('C' -> 'A' in Tile 2)

        let ref_fa = dir.path().join("r3_hold.fa");
        let ref_fai = dir.path().join("r3_hold.fa.fai");
        std::fs::write(
            &ref_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        std::fs::write(
            &ref_fai,
            format!("chr1\t{ref_len}\t6\t{ref_len}\t{}\n", ref_len + 1),
        )
        .unwrap();

        let mk_ref = |name: &str, s1: usize, len: usize| -> RecordBuf {
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(s1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(ref_seq[(s1 - 1)..(s1 - 1 + len)].to_vec().into())
                .set_quality_scores(vec![35u8; len].into())
                .build()
        };
        let mk_snv = |name: &str, s1: usize, len: usize, pos1: usize, alt: u8| -> RecordBuf {
            let cigar: Cigar = [Op::new(CigarKind::Match, len)].into_iter().collect();
            let mut seq = ref_seq[(s1 - 1)..(s1 - 1 + len)].to_vec();
            seq[pos1 - s1] = alt;
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(s1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![35u8; len].into())
                .build()
        };
        let mk_6d = |name: &str, s1: usize, del_s1: usize, post_len: usize| -> RecordBuf {
            let pre_len = del_s1 - s1;
            let mut seq = Vec::with_capacity(pre_len + post_len);
            seq.extend_from_slice(&ref_seq[(s1 - 1)..(del_s1 - 1)]);
            seq.extend_from_slice(&ref_seq[(del_s1 + 5)..(del_s1 + 5 + post_len)]);
            let cigar: Cigar = [
                Op::new(CigarKind::Match, pre_len),
                Op::new(CigarKind::Deletion, 6),
                Op::new(CigarKind::Match, post_len),
            ]
            .into_iter()
            .collect();
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(s1).unwrap())
                .set_mapping_quality(
                    noodles::sam::alignment::record::MappingQuality::try_from(60u8).unwrap(),
                )
                .set_cigar(cigar)
                .set_sequence(seq.into())
                .set_quality_scores(vec![35u8; pre_len + post_len].into())
                .build()
        };

        let mut t_reads = Vec::new();
        for i in 0..8usize {
            // Starts at `7_233 + (i % 3) >= 7_232` -> `origin_pos` strictly `>= 7_233 > 7_232`,
            // while `Switch 35` rolls 5'-left on FASTA across `7_215..=7_250` to `start_pos = 7_214 < 7_232`!
            t_reads.push(mk_6d(&format!("t_6d_{i}"), 7_233 + (i % 3), 7_245, 35));
            // SNV `G -> T` at `7_220 < 7_232`
            t_reads.push(mk_snv(
                &format!("t_snv_{i}"),
                7_185 + (i % 4),
                55,
                7_220,
                b'T',
            ));
            // Active Tile 2 SNV `C -> A` at `50_000`
            t_reads.push(mk_snv(
                &format!("t_t2_{i}"),
                49_975 + (i % 4),
                55,
                50_000,
                b'A',
            ));
        }
        for i in 0..12usize {
            t_reads.push(mk_ref(&format!("t_wt1_{i}"), 7_185 + (i % 4), 95));
            t_reads.push(mk_ref(&format!("t_wt2_{i}"), 49_975 + (i % 4), 55));
        }
        t_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        let t_bam = dir.path().join("r3_t.bam");
        write_test_bam(&t_bam, "chr1", ref_len, &t_reads);

        let mut n_reads = Vec::new();
        for i in 0..8usize {
            // Entire alignment `[7_174..=7_230]` is `< 7_232` -> `origin_pos` strictly `<= 7_230 < 7_232`,
            // and `Switch 35` rolls 5'-left to the same `start_pos = 7_214`!
            n_reads.push(mk_6d(&format!("n_6d_{i}"), 7_174 + (i % 4), 7_215, 10));
        }
        for i in 0..16usize {
            n_reads.push(mk_ref(&format!("n_wt1_{i}"), 7_170 + (i % 4), 105));
            n_reads.push(mk_ref(&format!("n_wt2_{i}"), 49_975 + (i % 4), 55));
        }
        n_reads.sort_by_key(|r| r.alignment_start().unwrap().get());
        let n_bam = dir.path().join("r3_n.bam");
        write_test_bam(&n_bam, "chr1", ref_len, &n_reads);

        let run_case = |bam_spec: String, emit_interm: bool, tile_sz: u32| -> String {
            let mut cfg = crate::config::Config {
                bam: bam_spec,
                reference: ref_fa.to_string_lossy().into_owned(),
                region: Some("chr1:1-80000".to_string()),
                compat: crate::config::COMPAT_OFF,
                emit_intermediate: emit_interm,
                tile_size: Some(tile_sz),
                realign: 0,
                read_pos: 0.0,
                freq: 0.01,
                min_reads: 2,
                threads: 1,
                ..Default::default()
            };
            cfg.af_threshold = 0.01;
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };

        let simp_bam = t_bam.to_string_lossy().into_owned();
        let som_bam = format!("{}|{}", t_bam.display(), n_bam.display());

        // 1. Simple `.var` (`coordinate_sorted_vars` order `[7_214, 7_220, 50_000]`) & Simple VCF
        let simp_var_untiled = run_case(simp_bam.clone(), true, 500_000);
        assert!(
            simp_var_untiled
                .lines()
                .next()
                .is_some_and(|l| l.contains("\t7214\t7220\tACTGATG\tA\t")),
            "Simple untiled .var must emit left-aligned 7214 ahead of 7220 under coordinate_sorted_vars, got:\n{simp_var_untiled}"
        );
        let simp_var_tiled = run_case(simp_bam.clone(), true, 40_000);
        assert_eq!(
            simp_var_tiled, simp_var_untiled,
            "Simple .var at tile_size=40000 must preserve strict coordinate_sorted_vars order across raw_hold_from=7232"
        );
        assert_eq!(
            run_case(simp_bam, false, 40_000),
            run_case(t_bam.to_string_lossy().into_owned(), false, 500_000),
            "Simple VCF at tile_size=40000 must match untiled"
        );

        // 2. Somatic VCF & Somatic `.var` (`STATUS=Germline` at `7_214`, never split into `StrongSomatic`)
        let som_vcf_untiled = run_case(som_bam.clone(), false, 500_000);
        assert!(
            som_vcf_untiled
                .lines()
                .any(|l| l.starts_with("chr1\t7214\t.\tACTGATG\tA\t") && l.contains("STATUS=Germline;")),
            "Untiled somatic VCF must reconcile split 6D allele at 7214 to STATUS=Germline, got:\n{som_vcf_untiled}"
        );
        let som_vcf_tiled = run_case(som_bam.clone(), false, 40_000);
        assert_eq!(
            som_vcf_tiled, som_vcf_untiled,
            "Somatic VCF at tile_size=40000 must keep co-normalized 7214 candidates together for Switch 36 (STATUS=Germline)"
        );
        let som_var_untiled = run_case(som_bam.clone(), true, 500_000);
        let som_var_tiled = run_case(som_bam, true, 40_000);
        assert_eq!(
            som_var_tiled, som_var_untiled,
            "Somatic .var at tile_size=40000 must match untiled sort order and STATUS=Germline"
        );

        // 3. Non-vacuity check on Tile 1 `[1, 40_000]`: `raw_hold_from = 40_000 - seam_halo_bp (32_768) = 7_232`,
        //    `hold_from = min(7_232, 7_214) = 7_214 > 1`, so an upstream Tile-1 call at `pos = 1_000 < 7_214`
        //    MUST be flushed immediately in `ready` (`!ready.is_empty()`) before Tile 2 runs!
        {
            let mut t_nonvac = t_reads.clone();
            for i in 0..8usize {
                t_nonvac.push(mk_snv(
                    &format!("t_early_{i}"),
                    975 + (i % 4),
                    55,
                    1_000,
                    if ref_seq[999] == b'A' { b'T' } else { b'A' },
                ));
            }
            for i in 0..12usize {
                t_nonvac.push(mk_ref(&format!("t_wt0_{i}"), 975 + (i % 4), 55));
            }
            t_nonvac.sort_by_key(|r| r.alignment_start().unwrap().get());
            let cfg_check = crate::config::Config {
                compat: crate::config::COMPAT_OFF,
                tile_size: Some(40_000),
                ..Default::default()
            };
            let raw_hold_from_t1 = 40_000i32.saturating_sub(cfg_check.seam_halo_bp());
            assert_eq!(
                raw_hold_from_t1, 7_232,
                "short-read seam halo must be 32_768 so Tile 1 raw_hold_from == 7_232 (non-vacuous ready partition)"
            );
            let early_bam = dir.path().join("r3_early.bam");
            write_test_bam(&early_bam, "chr1", ref_len, &t_nonvac);
            assert_eq!(
                run_case(early_bam.to_string_lossy().into_owned(), false, 40_000),
                run_case(early_bam.to_string_lossy().into_owned(), false, 500_000),
                "non-empty ready flush on Tile 1 (pos 1000 < hold_from 7214) must match untiled"
            );
        }
    }

    /// Real-data provenance: ENA `PRJNA412416` `SRR6109255` (`PF1` *TP53* R248Q duplex reads in
    /// `fixtures/v120/v120_real_loci.tsv.gz` `tp53_r248q_tumor` + `tp53_r248q`).
    /// Verifies unsorted / out-of-order pre-tile halo reads (`[P1, P2, P1]`) under `-t` (`dedup: true`)
    /// never re-open `ext_feed` (which would double-count earlier reads at `P1`) and never drop
    /// the trailing `P1` read (`Tiled == Untiled`).
    #[test]
    fn v120_wb_fix_unsorted_ext_feed_halo_reads_never_double_count_or_drop() {
        use flate2::read::GzDecoder;
        use noodles::csi::binning_index::index::reference_sequence::{
            bin::Chunk, index::LinearIndex,
        };
        use noodles::csi::binning_index::Indexer;
        use noodles::sam::alignment::io::Write as _;
        use std::io::{BufRead, BufReader};

        let gz_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let file = std::fs::File::open(&gz_path).expect("open v120_real_loci.tsv.gz");
        let reader = BufReader::new(GzDecoder::new(file));
        let mut ref_seq: Option<String> = None;
        let mut ref_start_1: u32 = 0;
        let mut sams: Vec<String> = Vec::new();
        for line in reader.lines() {
            let line = line.expect("read line");
            if let Some(rest) = line.strip_prefix("REF\ttp53_r248q\t") {
                let cols: Vec<&str> = rest.split('\t').collect();
                ref_start_1 = cols[1].parse().unwrap();
                ref_seq = Some(cols[3].to_string());
            } else if let Some(rest) = line.strip_prefix("SAM\ttp53_r248q_tumor\t") {
                sams.push(rest.to_string());
            }
        }
        let ref_seq = ref_seq.expect("tp53_r248q REF");
        let ref_len = ref_seq.len();
        let offset = ref_start_1 - 1;

        // Pick a real WT read (`p1_wt`) and a real ALT `G>A` read (`p1_alt`) sharing `P1 < 250`,
        // interleaved around a real `P2 > P1` read (`[WT@P1, ALT@P2, ALT@P1]`):
        // Under the pre-fix bug, Read 3 (`ALT@P1`) re-opened `ext_feed` from `P1`, re-fed `WT@P1`
        // a second time, hit `P2 > P1` and broke out — dropping `ALT@P1` (`VD=1` instead of `VD=2`)!
        let mut norm_sams: Vec<(u32, Vec<String>)> = sams
            .iter()
            .map(|raw| {
                let mut cols: Vec<String> = raw.split('\t').map(String::from).collect();
                let pos_local = cols[3].parse::<u32>().unwrap() - offset;
                let pnext_local = (cols[7].parse::<u32>().unwrap().saturating_sub(offset))
                    .clamp(1, ref_len as u32);
                cols[3] = pos_local.to_string();
                cols[7] = pnext_local.to_string();
                cols.retain(|c| !c.starts_with("RG:Z:") && !c.starts_with("MI:Z:"));
                (pos_local, cols)
            })
            .filter(|(p, c)| {
                let m_len = c[5]
                    .strip_suffix('M')
                    .and_then(|s| s.parse::<u32>().ok())
                    .unwrap_or(0);
                *p < 245 && *p + m_len > 325
            })
            .collect();
        norm_sams.sort_by_key(|(p, _)| *p);
        let base_at_319 =
            |p: u32, cols: &[String]| -> u8 { cols[9].as_bytes()[(319 - p) as usize] };
        let (wt_orig_p, mut wt_cols) = norm_sams
            .iter()
            .find(|(p, c)| base_at_319(*p, c) == b'G')
            .expect("real WT G read spanning 319 in tp53_r248q_tumor")
            .clone();
        let (alt_orig_p, mut alt_cols) = norm_sams
            .iter()
            .find(|(p, c)| base_at_319(*p, c) == b'A')
            .expect("real ALT A read spanning 319 in tp53_r248q_tumor")
            .clone();
        // Align both `wt_cols` and `alt_cols` to `p1_val = max(wt_orig_p, alt_orig_p)` by 5'-clipping the earlier start cleanly:
        let p1_val = wt_orig_p.max(alt_orig_p);
        let trim_to_start = |orig_p: u32, cols: &mut Vec<String>, target_p: u32| {
            let trim = (target_p - orig_p) as usize;
            if trim > 0 {
                cols[3] = target_p.to_string();
                let m: usize = cols[5].strip_suffix('M').unwrap().parse().unwrap();
                cols[5] = format!("{}M", m - trim);
                cols[9] = cols[9][trim..].to_string();
                cols[10] = cols[10][trim..].to_string();
            }
        };
        trim_to_start(wt_orig_p, &mut wt_cols, p1_val);
        trim_to_start(alt_orig_p, &mut alt_cols, p1_val);
        // Ensure distinct mate positions so `-t` treats both `P1` reads as distinct molecules:
        if wt_cols[7] == alt_cols[7] {
            alt_cols[7] = (alt_cols[7].parse::<u32>().unwrap() + 19)
                .min(ref_len as u32)
                .to_string();
        }
        let p2_cols = norm_sams
            .iter()
            .find(|(p, c)| *p > p1_val && base_at_319(*p, c) == b'A')
            .map(|(_, c)| c.clone())
            .unwrap_or_else(|| {
                let mut c = alt_cols.clone();
                c[0] = format!("{}_p2", c[0]);
                trim_to_start(p1_val, &mut c, p1_val + 5);
                c
            });
        let p1_rec0 = wt_cols.join("\t");
        let p2_line = p2_cols.join("\t");
        let p1_rec1 = alt_cols.join("\t");
        let ordered_unsorted = [&p1_rec0, &p2_line, &p1_rec1];

        let dir = tempfile::tempdir().unwrap();
        let ref_fa = dir.path().join("unsorted_halo.fa");
        let ref_fai = dir.path().join("unsorted_halo.fa.fai");
        std::fs::write(&ref_fa, format!(">chr17\n{ref_seq}\n")).unwrap();
        std::fs::write(
            &ref_fai,
            format!("chr17\t{ref_len}\t7\t{ref_len}\t{}\n", ref_len + 1),
        )
        .unwrap();

        let mut sam_txt = format!("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr17\tLN:{ref_len}\n");
        for ln in ordered_unsorted {
            sam_txt.push_str(ln);
            sam_txt.push('\n');
        }
        let mut sam_reader =
            noodles::sam::io::Reader::new(std::io::Cursor::new(sam_txt.as_bytes()));
        let header = sam_reader.read_header().unwrap();
        let bam_path = dir.path().join("unsorted_halo.bam");
        let bgzf = noodles::bgzf::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
        let mut bw = noodles::bam::io::Writer::from(bgzf);
        bw.write_alignment_header(&header).unwrap();
        let mut indexer = Indexer::<LinearIndex>::new(14, 5).unwrap();
        let mut rec = noodles::sam::Record::default();
        let first_vp = bw.get_ref().virtual_position();
        let mut min_s = usize::MAX;
        let mut max_e = 1usize;
        while sam_reader.read_record(&mut rec).unwrap() > 0 {
            let rb = noodles::sam::alignment::RecordBuf::try_from_alignment_record(&header, &rec)
                .unwrap();
            bw.write_alignment_record(&header, &rb).unwrap();
            let s = rb.alignment_start().unwrap().get();
            let e = s + rb.cigar().alignment_span() - 1;
            min_s = min_s.min(s);
            max_e = max_e.max(e);
        }
        let last_vp = bw.get_ref().virtual_position();
        indexer
            .add_record(
                Some((
                    0,
                    noodles::core::Position::new(min_s).unwrap(),
                    noodles::core::Position::new(max_e).unwrap(),
                    true,
                )),
                Chunk::new(first_vp, last_vp),
            )
            .unwrap();
        bw.try_finish().unwrap();
        noodles::bam::bai::fs::write(bam_path.with_extension("bam.bai"), &indexer.build(1))
            .unwrap();

        let run_vcf = |tile_sz: Option<u32>| -> String {
            let mut cfg = crate::config::Config {
                bam: bam_path.to_string_lossy().into_owned(),
                reference: ref_fa.to_string_lossy().into_owned(),
                region: Some("chr17:100-450".to_string()),
                compat: crate::config::COMPAT_OFF,
                dedup: true,
                min_reads: 1,
                freq: 0.01,
                tile_size: tile_sz,
                threads: 1,
                ..Default::default()
            };
            cfg.af_threshold = 0.01;
            let mut out = Vec::new();
            run_with_writer(&cfg, &mut out).unwrap();
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };

        let untiled = run_vcf(None);
        let tiled = run_vcf(Some(150)); // Tile 1: 100..=249, Tile 2: 250..=399 (variant 319 in Tile 2; reads start < 250!)
        assert!(
            untiled.contains("chr17\t319\t.\tG\tA\t") && untiled.contains(";DP=3;"),
            "untiled must observe exact 3 reads at chr17:319 G>A, got:\n{untiled}"
        );
        assert_eq!(
            tiled, untiled,
            "unsorted [P1, P2, P1] pre-tile halo under -t (dedup=true) must match untiled without double-counting P1"
        );
    }

    /// Real-data provenance: NIST GIAB `HG002` PromethION `ONT-UL` `GRCh38_GIABv3` `chr20:9996000-10120000`
    /// (`124,001 bp` in `fixtures/v120/v120_real_loci.tsv.gz` `hg002_ont_ul`).
    /// Verifies `BoundedParentRefScanner` lazily appends quantized `65,536 bp` overhang intervals
    /// and indexes their 12-mers when `config.is_long_read_preset()` is active while keeping
    /// short-read `loaded_intervals` strictly bounded to the single parent interval.
    #[test]
    fn v120_wb_fix_bounded_parent_ref_scanner_long_read_overhang_chunks_and_seed12() {
        use flate2::read::GzDecoder;
        use std::io::{BufRead, BufReader};

        let gz_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let file = std::fs::File::open(&gz_path).expect("open v120_real_loci.tsv.gz");
        let reader = BufReader::new(GzDecoder::new(file));
        let mut ul_seq: Option<String> = None;
        for line in reader.lines() {
            let line = line.expect("read line");
            if let Some(rest) = line.strip_prefix("REF\thg002_ont_ul\t") {
                let cols: Vec<&str> = rest.split('\t').collect();
                ul_seq = Some(cols[3].to_string());
                break;
            }
        }
        let ul_seq = ul_seq.expect("hg002_ont_ul REF");
        let chr_len = ul_seq.len();

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("ul_scanner.fa");
        let fai_path = dir.path().join("ul_scanner.fa.fai");
        std::fs::write(&fa_path, format!(">chr20\n{ul_seq}\n")).unwrap();
        std::fs::write(
            &fai_path,
            format!("chr20\t{chr_len}\t7\t{chr_len}\t{}\n", chr_len + 1),
        )
        .unwrap();

        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr20".to_string(), chr_len);
        let reg = crate::regions::Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(1_000),
            end: crate::types::Pos1(10_000),
            gene: "UL_SCAN".to_string(),
            amplicon: None,
        };

        let mut short_cfg = crate::config::Config::default();
        short_cfg.reference = fa_path.to_string_lossy().into_owned();
        let mut short_scanner = BoundedParentRefScanner::new(&reg, &chr_lengths, &short_cfg);
        assert!(!short_scanner.is_long_read);
        short_scanner
            .slice_for_read(5_000, 95_000, 4_900, 95_100)
            .unwrap();
        assert_eq!(short_scanner.loaded_intervals.len(), 1);

        let mut lr_cfg = crate::config::Config::from_preset(crate::config::WorkflowPreset::Ont);
        lr_cfg.reference = fa_path.to_string_lossy().into_owned();
        let mut lr_scanner = BoundedParentRefScanner::new(&reg, &chr_lengths, &lr_cfg);
        assert!(lr_scanner.is_long_read);
        let (win_arc, win_start) = lr_scanner
            .slice_for_read(5_000, 95_000, 4_900, 95_100)
            .unwrap();
        assert!(
            lr_scanner.loaded_intervals.len() >= 2,
            "long-read scanner must append quantized >=65,536-bp overhang chunks: {:?}",
            lr_scanner.loaded_intervals
        );
        assert!(win_start <= 4_900 && (win_start as usize + win_arc.len() - 1) >= 95_000);
        // Verify 12-mer indexing covers overhang chunk coordinates > 50,000:
        lr_scanner.ensure_seed12_indexed().unwrap();
        assert_eq!(
            lr_scanner
                .seed12_index
                .as_ref()
                .unwrap()
                .indexed_intervals_len,
            lr_scanner.loaded_intervals.len()
        );
    }
}

#[cfg(test)]
mod shared_helper_tests {
    use super::*;
    use crate::types::Pos1;
    use crate::variations::Variant;

    fn region(start: u32, end: u32) -> crate::regions::Region {
        crate::regions::Region {
            chr: "chr1".to_string(),
            start: Pos1(start),
            end: Pos1(end),
            gene: "T".to_string(),
            amplicon: None,
        }
    }

    #[test]
    fn region_bounds_i32_clamps_start_and_saturates_end() {
        assert_eq!(region_bounds_i32(&region(100, 200)), [(100, 200)]);
        assert_eq!(region_bounds_i32(&region(0, 200)), [(1, 200)]);
        assert_eq!(region_bounds_i32(&region(1, u32::MAX)), [(1, i32::MAX)]);
    }

    fn variant(start: i32, end: i32, r: &str, a: &str, af: f64, cov: i32) -> Variant {
        let mut v = Variant::new();
        v.start_pos = start;
        v.end_pos = end;
        v.ref_allele = r.to_string();
        v.var_allele = a.to_string();
        v.frequency = af;
        v.pos_coverage = cov;
        v
    }

    #[test]
    fn select_vcf_rows_top_af_per_bucket_stream_order_and_nonref_zero() {
        let rows = vec![
            (10, variant(10, 10, "A", "G", 0.10, 10)),
            (10, variant(10, 10, "A", "T", 0.20, 10)),
            (10, variant(10, 10, "A", "C", 0.20, 10)),
            (20, variant(20, 20, "C", "G", 0.05, 5)),
            (30, variant(30, 30, "G", "G", 0.0, 0)),
            (30, variant(30, 30, "G", "T", 0.0, 7)),
        ];
        let select = |prefer_nonref_zero: bool| {
            select_vcf_rows(
                rows.clone(),
                false,
                prefer_nonref_zero,
                |(_, v)| v,
                |(_, v)| single_allele_bucket_key_for_variant(v, false),
            )
        };

        // One row per raw start, ascending; AF ties keep the first stream row.
        let selected = select(false);
        let summary: Vec<(i32, String, f64)> = selected
            .iter()
            .map(|(pos, v)| (*pos, v.var_allele.clone(), v.frequency))
            .collect();
        assert_eq!(
            summary,
            vec![
                (10, "T".to_string(), 0.20),
                (20, "G".to_string(), 0.05),
                (30, "G".to_string(), 0.0),
            ]
        );

        // `prefer_nonref_zero` swaps the zero-AF reference row for the covered non-ref row.
        let preferred = select(true);
        assert_eq!(preferred.len(), 3);
        assert_eq!(preferred[2].1.var_allele, "T");
        assert_eq!(preferred[0].1.var_allele, "T");
    }

    #[test]
    fn select_vcf_rows_symbolic_sv_subkey_only_when_multi_sv() {
        let rows = vec![
            variant(10, 10, "A", "G", 0.30, 10),
            variant(10, 900, "A", "<DEL>", 0.10, 4),
        ];
        let selected = |multi_sv: bool| {
            select_vcf_rows(
                rows.clone(),
                false,
                false,
                |v| v,
                |v| single_allele_bucket_key_for_variant(v, multi_sv),
            )
        };
        // v1.8.3 buckets by raw start only: the higher-AF SNV displaces the SV.
        let collapsed = selected(false);
        assert_eq!(collapsed.len(), 1);
        assert_eq!(collapsed[0].var_allele, "G");
        // Multi-SV sub-keying keeps both distinct symbolic rows.
        let split = selected(true);
        assert_eq!(split.len(), 2);
        assert_eq!(split[0].var_allele, "G");
        assert_eq!(split[1].var_allele, "<DEL>");
    }

    #[test]
    fn select_vcf_rows_exact_binary_half_even_breaks_four_dp_tie() {
        // 5e-5 formats as 0.0000 under the v1.8.3 DecimalFormat emulation but rounds to
        // 0.0001 when the exact IEEE-754 binary value is used: the flag decides the tie.
        let rows = vec![
            variant(40, 40, "A", "G", 0.0, 5),
            variant(40, 40, "A", "T", 5e-5, 5),
        ];
        let select = |exact: bool| {
            select_vcf_rows(
                rows.clone(),
                exact,
                false,
                |v| v,
                |v| single_allele_bucket_key_for_variant(v, false),
            )
        };
        assert_eq!(select(false)[0].var_allele, "G");
        assert_eq!(select(true)[0].var_allele, "T");
    }

    #[test]
    fn select_vcf_rows_generic_over_wrapped_row() {
        struct Row {
            payload: &'static str,
            v: Variant,
        }
        let rows = vec![
            Row {
                payload: "first",
                v: variant(5, 5, "A", "G", 0.1, 3),
            },
            Row {
                payload: "second",
                v: variant(5, 5, "A", "T", 0.4, 3),
            },
            Row {
                payload: "third",
                v: variant(7, 7, "C", "G", 0.2, 3),
            },
        ];
        let selected = select_vcf_rows(
            rows,
            false,
            false,
            |r| &r.v,
            |r| single_allele_bucket_key_for_variant(&r.v, false),
        );
        assert_eq!(selected.len(), 2);
        assert_eq!(selected[0].payload, "second");
        assert_eq!(selected[1].payload, "third");
    }

    /// Real-data provenance:
    /// Verbatim `NIST GIAB HG008-T/N` breakend coordinates and alleles from
    /// `scratch/m0/m0_bnd_ont.json`: `SV_1` (`chr1:23272628` `G]chr5:52747359]`), `SV_26`/`SV_93`
    /// (`chr3:60261982` `T[chr11:106635327[` / `]chr3:60261982]TA`), and `SV_136`
    /// (`chr18:63149579` `[chr20:63587770[T`).
    ///
    /// Verifies `SvTag::Bnd = 7`, binary spill serialization of `BndBucketMeta` (including
    /// `is_mate2`), same-`POS` dual opposite-orientation (`t[p[` + `]p]t` to the same `mate_tid`)
    /// preservation, and self-reciprocal (`is_mate2 = false` vs `true`) collision isolation on
    /// BOTH `RawVcfCandidate` and `SomaticVcfCandidate` (`--vcf-all-alleles` OFF & ON,
    /// `Spilled == Unspilled`).
    #[test]
    fn spillable_vcf_accumulator_bnd_tag7_codec_roundtrip_and_spilled_eq_unspilled() {
        assert_eq!(SvTag::Bnd as u8, 7);
        assert_eq!(sv_tag_from_alt("G]chr5:52747359]"), Some(SvTag::Bnd));
        assert_eq!(sv_tag_from_alt("T[chr11:106635327["), Some(SvTag::Bnd));
        assert_eq!(sv_tag_from_alt("]chr3:60261982]TA"), Some(SvTag::Bnd));
        assert_eq!(sv_tag_from_alt("[chr20:63587770[T"), Some(SvTag::Bnd));

        let sv1_pos: i32 = 23_272_628;

        let mk_bnd_single = |pos: i32,
                             id: &str,
                             mate_id: &str,
                             ref_a: &str,
                             alt_a: &str,
                             af: f64,
                             mate_tid: u32,
                             mate_pos: u32,
                             orient_bits: u8,
                             event_id: &str,
                             is_mate2: bool|
         -> RawVcfCandidate {
            let prefix = format!("chr1\t{pos}\t{id}\t{ref_a}\t{alt_a}\t40\t");
            let filter_start = prefix.len();
            let filter_end = filter_start + 4;
            let line = format!(
                "{prefix}PASS\tTYPE=BND;SVTYPE=BND;MATEID={mate_id};EVENT={event_id}\tGT\t0/1"
            );
            let rec = crate::output::vcf::SingleVcfRecord::from_parts_checked(
                line,
                filter_start,
                filter_end,
                pos,
                false,
                true,
                false,
            )
            .expect("valid BND SingleVcfRecord");
            let bnd_meta = BndBucketMeta {
                mate_tid,
                mate_pos,
                orient_bits,
                event_id: std::sync::Arc::from(event_id),
                is_mate2,
            };
            RawVcfCandidate {
                start_pos: pos,
                af_4dp: af,
                event: crate::output::vcf::SingleVcfEvent::Record(rec),
                all_alleles: Some(AllAllelesMeta::boxed_with_bnd(
                    pos, ref_a, alt_a, bnd_meta, 0,
                )),
            }
        };

        let mk_bnd_somatic = |pos: i32,
                              id: &str,
                              mate_id: &str,
                              ref_a: &str,
                              alt_a: &str,
                              af: f64,
                              mate_tid: u32,
                              mate_pos: u32,
                              orient_bits: u8,
                              event_id: &str,
                              is_mate2: bool|
         -> SomaticVcfCandidate {
            let prefix = format!("chr1\t{pos}\t{id}\t{ref_a}\t{alt_a}\t40\t");
            let filter_start = prefix.len();
            let filter_end = filter_start + 4;
            let line = format!(
                "{prefix}PASS\tSTATUS=StrongSomatic;TYPE=BND;SVTYPE=BND;MATEID={mate_id};EVENT={event_id}\tGT\t0/1\t0/0"
            );
            let rec = crate::output::vcf::PairedVcfRecord::from_parts_checked(
                line,
                filter_start,
                filter_end,
                pos,
                false,
                true,
            )
            .expect("valid BND PairedVcfRecord");
            let bnd_meta = BndBucketMeta {
                mate_tid,
                mate_pos,
                orient_bits,
                event_id: std::sync::Arc::from(event_id),
                is_mate2,
            };
            SomaticVcfCandidate {
                start_pos: pos,
                af_4dp: af,
                record: Some(rec),
                all_alleles: Some(AllAllelesMeta::boxed_with_bnd(
                    pos, ref_a, alt_a, bnd_meta, 0,
                )),
            }
        };

        let mk_plain_single = |chr: &str, pos: i32, r: &str, a: &str, info: &str, is_snv: bool| {
            let prefix = format!("{chr}\t{pos}\t.\t{r}\t{a}\t35\t");
            let fs = prefix.len();
            let fe = fs + 4;
            let line = format!("{prefix}PASS\t{info}\tGT\t0/1");
            crate::output::vcf::SingleVcfRecord::from_parts_checked(
                line, fs, fe, pos, is_snv, true, false,
            )
            .expect("valid test SingleVcfRecord")
        };

        let mk_plain_somatic = |chr: &str, pos: i32, r: &str, a: &str, info: &str, is_snv: bool| {
            let prefix = format!("{chr}\t{pos}\t.\t{r}\t{a}\t35\t");
            let fs = prefix.len();
            let fe = fs + 4;
            let line = format!("{prefix}PASS\tSTATUS=StrongSomatic;{info}\tGT\t0/1\t0/0");
            crate::output::vcf::PairedVcfRecord::from_parts_checked(line, fs, fe, pos, is_snv, true)
                .expect("valid test PairedVcfRecord")
        };

        // Co-located at `chr1:23272628` (`HG008 SV_1` anchor):
        // - SNV `G>A` + symbolic `<DUP>` (`END=23273128`)
        // - Dual opposite-orientation BNDs (`t[p[` `orient_bits=0` + `]p]t` `orient_bits=1`) to the
        //   SAME `mate_tid = 4` (`chr5:52747359` & `chr5:52747359`, identical `POS` & `mate_pos`!)
        // - `SV_136` `[chr20:63587770[G` (`orient_bits=3`, `mate_tid=19`)
        // - Self-reciprocal `PlusPlus` (`orient_bits=2`) pair (`VRBND_4_1` `is_mate2=false` and
        //   `VRBND_4_2` `is_mate2=true`) sharing identical `(pos, mate_tid, mate_pos, orient_bits, event_id)`!
        let single_feed = vec![
            mk_bnd_single(
                sv1_pos,
                "VRBND_3_1",
                "VRBND_3_2",
                "G",
                "[chr20:63587770[G",
                0.3500,
                19,
                63_587_770,
                3,
                "VRBND_3",
                false,
            ),
            RawVcfCandidate {
                start_pos: sv1_pos,
                af_4dp: 0.5000,
                event: crate::output::vcf::SingleVcfEvent::Record(mk_plain_single(
                    "chr1", sv1_pos, "G", "A", "TYPE=SNV", true,
                )),
                all_alleles: None,
            },
            RawVcfCandidate {
                start_pos: sv1_pos,
                af_4dp: 0.4200,
                event: crate::output::vcf::SingleVcfEvent::Record(mk_plain_single(
                    "chr1",
                    sv1_pos,
                    "G",
                    "<DUP>",
                    "SVTYPE=DUP;END=23273128;SVLEN=500",
                    false,
                )),
                all_alleles: single_allele_sv_meta_opt(23_273_128, "<DUP>", true),
            },
            mk_bnd_single(
                sv1_pos,
                "VRBND_1_1",
                "VRBND_1_2",
                "G",
                "G[chr5:52747359[",
                0.4500,
                4,
                52_747_359,
                0,
                "VRBND_1",
                false,
            ),
            mk_bnd_single(
                sv1_pos,
                "VRBND_2_1",
                "VRBND_2_2",
                "G",
                "]chr5:52747359]G",
                0.2800,
                4,
                52_747_359,
                1,
                "VRBND_2",
                false,
            ),
            mk_bnd_single(
                sv1_pos,
                "VRBND_4_1",
                "VRBND_4_2",
                "G",
                "G]chr1:23272628]",
                0.3100,
                0,
                23_272_628,
                2,
                "VRBND_4",
                false,
            ),
            mk_bnd_single(
                sv1_pos,
                "VRBND_4_2",
                "VRBND_4_1",
                "G",
                "G]chr1:23272628]",
                0.3100,
                0,
                23_272_628,
                2,
                "VRBND_4",
                true,
            ),
        ];

        let somatic_feed = vec![
            mk_bnd_somatic(
                sv1_pos,
                "VRBND_3_1",
                "VRBND_3_2",
                "G",
                "[chr20:63587770[G",
                0.3500,
                19,
                63_587_770,
                3,
                "VRBND_3",
                false,
            ),
            SomaticVcfCandidate {
                start_pos: sv1_pos,
                af_4dp: 0.5000,
                record: Some(mk_plain_somatic(
                    "chr1", sv1_pos, "G", "A", "TYPE=SNV", true,
                )),
                all_alleles: None,
            },
            SomaticVcfCandidate {
                start_pos: sv1_pos,
                af_4dp: 0.4200,
                record: Some(mk_plain_somatic(
                    "chr1",
                    sv1_pos,
                    "G",
                    "<DUP>",
                    "SVTYPE=DUP;END=23273128;SVLEN=500",
                    false,
                )),
                all_alleles: single_allele_sv_meta_opt(23_273_128, "<DUP>", true),
            },
            mk_bnd_somatic(
                sv1_pos,
                "VRBND_1_1",
                "VRBND_1_2",
                "G",
                "G[chr5:52747359[",
                0.4500,
                4,
                52_747_359,
                0,
                "VRBND_1",
                false,
            ),
            mk_bnd_somatic(
                sv1_pos,
                "VRBND_2_1",
                "VRBND_2_2",
                "G",
                "]chr5:52747359]G",
                0.2800,
                4,
                52_747_359,
                1,
                "VRBND_2",
                false,
            ),
            mk_bnd_somatic(
                sv1_pos,
                "VRBND_4_1",
                "VRBND_4_2",
                "G",
                "G]chr1:23272628]",
                0.3100,
                0,
                23_272_628,
                2,
                "VRBND_4",
                false,
            ),
            mk_bnd_somatic(
                sv1_pos,
                "VRBND_4_2",
                "VRBND_4_1",
                "G",
                "G]chr1:23272628]",
                0.3100,
                0,
                23_272_628,
                2,
                "VRBND_4",
                true,
            ),
        ];

        for all_alleles_mode in [false, true] {
            // 1. `RawVcfCandidate`:
            let run_single = |max_bytes: usize, max_fanin: usize| -> (usize, Vec<String>) {
                let mut acc: SpillableVcfAccumulator<RawVcfCandidate> =
                    SpillableVcfAccumulator::with_limits(max_bytes, max_fanin);
                acc.vcf_all_alleles = all_alleles_mode;
                acc.multi_sv_buckets = !all_alleles_mode;
                for mut c in single_feed.clone() {
                    if all_alleles_mode && c.all_alleles.is_none() {
                        c.all_alleles = Some(AllAllelesMeta::boxed(sv1_pos, "G", "A", 0));
                    }
                    acc.insert("chr1", c).unwrap();
                }
                let spills = acc.spilled_runs.get("chr1").map_or(0, Vec::len);
                let mut lines = Vec::new();
                acc.emit_all(|_chr, cand| {
                    if let crate::output::vcf::SingleVcfEvent::Record(rec) = cand.event {
                        lines.push(rec.as_str().to_string());
                    }
                    Ok(())
                })
                .unwrap();
                (spills, lines)
            };

            let (unspilled_runs, unspilled_lines) = run_single(usize::MAX, 64);
            assert_eq!(unspilled_runs, 0);
            assert_eq!(unspilled_lines.len(), 7);
            for expected_id in [
                "VRBND_1_1",
                "VRBND_2_1",
                "VRBND_3_1",
                "VRBND_4_1",
                "VRBND_4_2",
            ] {
                assert!(
                    unspilled_lines
                        .iter()
                        .any(|l| l.split('\t').nth(2) == Some(expected_id)),
                    "missing {expected_id} in RawVcfCandidate output (all_alleles={all_alleles_mode})"
                );
            }
            let (spilled_runs, spilled_lines) = run_single(64, 2);
            assert!(
                spilled_runs >= 3,
                "expected >= 3 disk spill runs (single, all_alleles={all_alleles_mode}), got {spilled_runs}"
            );
            assert_eq!(
                spilled_lines, unspilled_lines,
                "Spilled == Unspilled failed for RawVcfCandidate BND tag 7 (all_alleles={all_alleles_mode})"
            );

            // 2. `SomaticVcfCandidate`:
            let run_somatic = |max_bytes: usize, max_fanin: usize| -> (usize, Vec<String>) {
                let mut acc: SpillableVcfAccumulator<SomaticVcfCandidate> =
                    SpillableVcfAccumulator::with_limits(max_bytes, max_fanin);
                acc.vcf_all_alleles = all_alleles_mode;
                acc.multi_sv_buckets = !all_alleles_mode;
                for mut c in somatic_feed.clone() {
                    if all_alleles_mode && c.all_alleles.is_none() {
                        c.all_alleles = Some(AllAllelesMeta::boxed(sv1_pos, "G", "A", 0));
                    }
                    acc.insert("chr1", c).unwrap();
                }
                let spills = acc.spilled_runs.get("chr1").map_or(0, Vec::len);
                let mut lines = Vec::new();
                acc.emit_all(|_chr, cand| {
                    if let Some(rec) = cand.record {
                        lines.push(rec.as_str().to_string());
                    }
                    Ok(())
                })
                .unwrap();
                (spills, lines)
            };

            let (som_unspilled_runs, som_unspilled_lines) = run_somatic(usize::MAX, 64);
            assert_eq!(som_unspilled_runs, 0);
            assert_eq!(som_unspilled_lines.len(), 7);
            for expected_id in [
                "VRBND_1_1",
                "VRBND_2_1",
                "VRBND_3_1",
                "VRBND_4_1",
                "VRBND_4_2",
            ] {
                assert!(
                    som_unspilled_lines
                        .iter()
                        .any(|l| l.split('\t').nth(2) == Some(expected_id)),
                    "missing {expected_id} in SomaticVcfCandidate output (all_alleles={all_alleles_mode})"
                );
            }
            let (som_spilled_runs, som_spilled_lines) = run_somatic(64, 2);
            assert!(
                som_spilled_runs >= 3,
                "expected >= 3 disk spill runs (somatic, all_alleles={all_alleles_mode}), got {som_spilled_runs}"
            );
            assert_eq!(
                som_spilled_lines, som_unspilled_lines,
                "Spilled == Unspilled failed for SomaticVcfCandidate BND tag 7 (all_alleles={all_alleles_mode})"
            );
        }

        // Corrupt `orient_bits` (> 3) and corrupt `is_mate2` (> 1) in spill stream must fail with InvalidData.
        let mut raw_bytes = Vec::new();
        single_feed[0].write_to(&mut raw_bytes).unwrap();
        let is_mate2_idx = raw_bytes.len() - 1;
        assert_eq!(raw_bytes[is_mate2_idx], 0);
        let orient_idx = raw_bytes.len() - (8 + "VRBND_3".len() + 2);
        assert_eq!(raw_bytes[orient_idx], 3);

        let mut bad_orient = raw_bytes.clone();
        bad_orient[orient_idx] = 9;
        let err_orient =
            RawVcfCandidate::read_from(&mut std::io::Cursor::new(bad_orient)).unwrap_err();
        assert_eq!(err_orient.kind(), std::io::ErrorKind::InvalidData);

        let mut bad_mate2 = raw_bytes;
        bad_mate2[is_mate2_idx] = 2;
        let err_mate2 =
            RawVcfCandidate::read_from(&mut std::io::Cursor::new(bad_mate2)).unwrap_err();
        assert_eq!(err_mate2.kind(), std::io::ErrorKind::InvalidData);
    }

    /// Real-data provenance:
    /// - `C06-D4_MPN_CALRpos_SRR30868984.cram` (`GRCh38.d1.vd1.fa` `chr19:12943650-12943938`
    ///   *CALR* exon 9): verbatim `52 bp` Type-1 deletion at `chr19:12943751` (`53 bp` REF
    ///   `GCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA` -> `G`), `29 bp` sub-slice, and
    ///   Type-2 `+5 bp` `TTGTC` insertion (`chr19:12943845` `A > ATTGTC`);
    /// - `C08-D3_AML_ITDpos` (`GRCh38.d1.vd1.fa` `chr13:28033853-28034320` *FLT3* exon 14):
    ///   verbatim `75 bp` ITD (`SRR15006376`, `chr13:28034081`), `57 bp` ITD (`SRR15006484`,
    ///   `chr13:28034125`), `213 bp` symbolic `<DUP>` (`chr13:28033946..28034159`), and
    ///   `SRR15006418` `-3 bp` `chr13:28034137 GAAA > G`;
    /// - `NIST GIAB HG008-T/N` (`scratch/m0/m0_bnd_ont.json`): `SV_8` `<INV>`
    ///   (`chr2:80401505..80401784`) and `SV_1`/`SV_26`/`SV_93`/`SV_8` `BND` alleles.
    #[test]
    fn vcf_line_local_sv_pos_recognizes_pass_local_svs_only() {
        use crate::sv_pass2::{ExistingLocalSv, LocalSvKind};

        // Verbatim `GRCh38.d1.vd1.fa` *CALR* exon 9 deletion alleles (`chr19:12943751`):
        const CALR_52D_REF_53: &str = "GCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA";
        const CALR_30D_REF_31: &str = "GCAGAGGACAAGGAGGATGATGAGGACAAAG";
        const CALR_29D_REF_30: &str = "GCAGAGGACAAGGAGGATGATGAGGACAAA";
        // Verbatim `C08-D3` *FLT3* exon 14 `57 bp` (`SRR15006484`) & `75 bp` (`SRR15006376`) ITD ALT alleles:
        const FLT3_57_ITD_ALT_58: &str =
            "TTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGT";
        const FLT3_75_ITD_ALT_76: &str =
            "GCATAAACTCTAAATTTTCTCTTGGAAACTCCCATTTGAGATCATATTCATATTCTCTGAAATCAACGTAGAAGTA";

        let mk_line = |chr: &str, pos: u32, ref_a: &str, alt_a: &str, flt: &str, info: &str| {
            format!("{chr}\t{pos}\t.\t{ref_a}\t{alt_a}\t40\t{flt}\t{info}\tGT\t0/1")
        };

        // 1. Verbatim `CALR -52 bp` & `-30 bp` deletions -> `DelLike` with exact `end_pos` & `sv_len_abs`:
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr19",
                12_943_751,
                CALR_52D_REF_53,
                "G",
                "PASS",
                "STATUS=StrongSomatic;TYPE=Deletion"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(12_943_751),
                end_pos: Pos1(12_943_803),
                sv_len_abs: 52,
                kind: LocalSvKind::DelLike,
                is_pass: true,
                is_somatic_status: true,
            })
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr19",
                12_943_751,
                CALR_30D_REF_31,
                "G",
                "PASS",
                "TYPE=Deletion"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(12_943_751),
                end_pos: Pos1(12_943_781),
                sv_len_abs: 30,
                kind: LocalSvKind::DelLike,
                is_pass: true,
                is_somatic_status: false,
            })
        );

        // 2. Verbatim `FLT3 +57 bp` & `+75 bp` explicit insertions -> `InsDupLike`:
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr13",
                28_034_125,
                "T",
                FLT3_57_ITD_ALT_58,
                "PASS",
                "STATUS=StrongSomatic;TYPE=Insertion"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(28_034_125),
                end_pos: Pos1(28_034_125),
                sv_len_abs: 57,
                kind: LocalSvKind::InsDupLike,
                is_pass: true,
                is_somatic_status: true,
            })
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr13",
                28_034_081,
                "G",
                FLT3_75_ITD_ALT_76,
                "PASS",
                "STATUS=Germline;TYPE=Insertion"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(28_034_081),
                end_pos: Pos1(28_034_081),
                sv_len_abs: 75,
                kind: LocalSvKind::InsDupLike,
                is_pass: true,
                is_somatic_status: false,
            })
        );

        // 3. Symbolic `<DEL>`, `FLT3 +213 bp <DUP>`, `HG008 SV_8 <INV>`, and `SVTYPE=` records:
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr19",
                12_943_751,
                "G",
                "<DEL>",
                "PASS",
                "SVTYPE=DEL;END=12943803;SVLEN=-52"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(12_943_751),
                end_pos: Pos1(12_943_803),
                sv_len_abs: 52,
                kind: LocalSvKind::DelLike,
                is_pass: true,
                is_somatic_status: false,
            })
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr13",
                28_033_946,
                "C",
                "<DUP>",
                "PASS",
                "STATUS=LikelySomatic;SVTYPE=DUP;END=28034159;SVLEN=213"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(28_033_946),
                end_pos: Pos1(28_034_159),
                sv_len_abs: 213,
                kind: LocalSvKind::InsDupLike,
                is_pass: true,
                is_somatic_status: true,
            })
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr2",
                80_401_505,
                "C",
                "<INV>",
                "PASS",
                "SVTYPE=INV;END=80401784;SVLEN=279"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(80_401_505),
                end_pos: Pos1(80_401_784),
                sv_len_abs: 279,
                kind: LocalSvKind::Inv,
                is_pass: true,
                is_somatic_status: false,
            })
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr13",
                28_034_137,
                "GAAA",
                "G",
                "PASS",
                "SAMPLE=C08_D3;SVTYPE=DEL;SVLEN=-3"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(28_034_137),
                end_pos: Pos1(28_034_140),
                sv_len_abs: 3,
                kind: LocalSvKind::DelLike,
                is_pass: true,
                is_somatic_status: false,
            })
        );

        // 4. Non-`PASS` Pass-1 calls (`f0.01`, `MAF0.05;P0.05`, `.`) record `is_pass == false`
        //    so they never shadow `PASS` Pass-2 calls while still deduplicating non-`PASS` `-M` germline BNDs:
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr19",
                12_943_751,
                CALR_52D_REF_53,
                "G",
                "MAF0.05;P0.05",
                "STATUS=Germline;TYPE=Deletion"
            )),
            Some(ExistingLocalSv {
                pos: Pos1(12_943_751),
                end_pos: Pos1(12_943_803),
                sv_len_abs: 52,
                kind: LocalSvKind::DelLike,
                is_pass: false,
                is_somatic_status: false,
            })
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr13",
                28_034_081,
                "G",
                FLT3_75_ITD_ALT_76,
                ".",
                "TYPE=Insertion"
            ))
            .map(|s| s.is_pass),
            Some(false)
        );

        // 5. `< 30 bp` indels (`CALR 29 bp` sub-slice, `CALR +5 bp TTGTC`, `FLT3 -3 bp` without SVTYPE) & SNVs -> `None`:
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr19",
                12_943_751,
                CALR_29D_REF_30,
                "G",
                "PASS",
                "TYPE=Deletion"
            )),
            None
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr19",
                12_943_845,
                "A",
                "ATTGTC",
                "PASS",
                "TYPE=Insertion"
            )),
            None
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr13",
                28_034_137,
                "GAAA",
                "G",
                "PASS",
                "TYPE=Deletion"
            )),
            None
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line("chr1", 23_272_628, "G", "A", "PASS", "TYPE=SNV")),
            None
        );

        // 6. Verbatim `HG008` BND records across all 4 bracketed orientations -> `None`:
        for (chr, pos, ref_b, bnd_alt) in [
            ("chr3", 60_261_982, "T", "T[chr11:106635327["),
            ("chr1", 23_272_628, "G", "G]chr5:52747359]"),
            ("chr2", 80_401_505, "C", "[chr2:80401784[ATGAGGC"),
            ("chr11", 106_635_327, "C", "]chr3:60261982]C"),
        ] {
            assert_eq!(
                vcf_line_existing_local_sv(&mk_line(
                    chr,
                    pos,
                    ref_b,
                    bnd_alt,
                    "PASS",
                    "TYPE=BND;SVTYPE=BND;MATEID=VRBND_1_2;EVENT=VRBND_1"
                )),
                None,
                "expected BND alt {bnd_alt} to return None"
            );
        }

        // Monomorphic "." ALT and zero pos -> `None`:
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line(
                "chr19",
                12_943_751,
                "G",
                ".",
                "PASS",
                "SVTYPE=DEL"
            )),
            None
        );
        assert_eq!(
            vcf_line_existing_local_sv(&mk_line("chr19", 0, "G", "<DEL>", "PASS", "SVTYPE=DEL")),
            None
        );

        // 7. `claim_uncovered_tile_spans` `BTreeMap<u32, u32>` disjoint non-adjacent interval map
        //    matches sorted/unsorted/overlapping/adjacent/bridging spans on `GRCh38` *CALR*/*FLT3* exons:
        let mut cov = std::collections::BTreeMap::new();
        assert_eq!(
            claim_uncovered_tile_spans(&mut cov, Pos1(12_943_650), Pos1(12_943_750)),
            vec![(Pos1(12_943_650), Pos1(12_943_750))]
        );
        assert_eq!(
            claim_uncovered_tile_spans(&mut cov, Pos1(12_943_850), Pos1(12_943_938)),
            vec![(Pos1(12_943_850), Pos1(12_943_938))]
        );
        assert_eq!(cov.len(), 2);
        // Contiguous middle span `[12943751, 12943849]` fills exact `±1` gap and coalesces into 1 entry:
        assert_eq!(
            claim_uncovered_tile_spans(&mut cov, Pos1(12_943_751), Pos1(12_943_849)),
            vec![(Pos1(12_943_751), Pos1(12_943_849))]
        );
        assert_eq!(cov.len(), 1);
        assert_eq!(cov.get(&12_943_650), Some(&12_943_938));
        // Fully covered sub-span returns empty:
        assert!(
            claim_uncovered_tile_spans(&mut cov, Pos1(12_943_700), Pos1(12_943_800)).is_empty()
        );
        // Wide bridging span `[12943600, 12944000]` claims only the uncovered flanks:
        assert_eq!(
            claim_uncovered_tile_spans(&mut cov, Pos1(12_943_600), Pos1(12_944_000)),
            vec![
                (Pos1(12_943_600), Pos1(12_943_649)),
                (Pos1(12_943_939), Pos1(12_944_000)),
            ]
        );
        assert_eq!(cov.len(), 1);
        assert_eq!(cov.get(&12_943_600), Some(&12_944_000));
    }

    /// Real-data provenance:
    /// Verbatim `NIST GIAB HG008-T/N` `SV_1` (`C03-D1_HG008_T_195x.cram`, `scratch/m0/m0_bnd_ont.json`)
    /// `chr1` (`15..=101` `87M64S`, `17..=101` `85M66S`, plus spanning/proper-pair `R1` alignments)
    /// and `chr5` (`36..=101` `66M85H`, `38..=101` `64M87H`) breakend records.
    ///
    /// Verifies Copilot 5064591156 end-to-end through two-pass [`attach_tile_sketch_plans`],
    /// [`crate::sv_graph::record_in_owned_span`], and [`crate::sv_graph::TileSvSketch`]:
    /// 1. Target starting at `Pos1(101)` (`chr1:101-201`) assigns `prev_covered_end == 0` and
    ///    captures both upstream-starting `SV_1` split reads `15..=101` and `17..=101`;
    /// 2. Split, gapped, overlapping, bridging, and out-of-order BED tiles enforce strict
    ///    single-owner acceptance (`owner_count == 1` for every BED-overlapping read) and exact
    ///    `Tiled == Untiled` cluster & `TlenHistogram` equivalence.
    #[test]
    fn two_pass_attach_tile_sketch_plans_hg008_sv1_target_101_and_bed_topologies_tiled_eq_untiled()
    {
        const SR17_SEQ: &[u8] = b"AACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGGAA";
        const SR17_QUAL: &[u8] = b"FFFF,FFF:FF:FFFFFFFFFFFFFFFFF,FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFF:FFFFFFFF:FFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
        const SR15_SEQ: &[u8] = b"ACAACTTCTTTTCAGAAATGTCTACTCAGATCTTTTGTCCATTTTTAAATTGGATTATTAGATTTTTTTCCTATTGAGTTGTCTGAGATTACAATCTTATTAAAAGAAGTAAAGTATAATTTATTGAGGTTACTTTCTTAATGGTAGTTGG";
        const SR15_QUAL: &[u8] = b"FFFFF:FFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFF:F:FF:FFFF:FFF:F,FFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFF:F,FFF:F:FF:FFF:F";
        const SUPP36_SEQ: &[u8] =
            b"TTCCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAAT";
        const SUPP36_QUAL: &[u8] =
            b"FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF:F";
        const SUPP38_SEQ: &[u8] =
            b"CCAACTACCATTAAGAAAGTAACCTCAATAAATTATACTTTACTTCTTTTAATAAGATTGTAAT";
        const SUPP38_QUAL: &[u8] =
            b"F:FFF:FF:F:FFF,F:FFFFFFFFFF:FFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFFFFF,";

        use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;

        let mk_rec = |qname: &str,
                      flags: u16,
                      chr: &str,
                      start: u32,
                      end: u32,
                      cigar: Vec<(u32, CigarKind)>,
                      rnext: &str,
                      pnext: u32,
                      tlen: i32,
                      seq: &[u8],
                      qual: &[u8],
                      sa: Option<&str>| {
            crate::bam::SamRecord {
                name: qname.as_bytes().to_vec(),
                flags,
                reference_name: Some(chr.to_string()),
                alignment_start: Some(Pos1(start)),
                alignment_end: Some(Pos1(end)),
                mapping_quality: Some(60),
                cigar,
                mate_reference_name: Some(rnext.to_string()),
                mate_alignment_start: Some(Pos1(pnext)),
                template_length: tlen,
                sequence: seq.to_vec(),
                quality_scores: qual.to_vec(),
                sa: sa.map(str::to_string),
                mc: Some("151M".to_string()),
                mq: Some(60),
                ..crate::bam::SamRecord::default()
            }
        };

        let reads = vec![
            mk_rec(
                "A00433:815:HM22JDSX7:2:1367:14425:29982",
                147,
                "chr1",
                17,
                101,
                vec![(85, CigarKind::Match), (66, CigarKind::SoftClip)],
                "chr1",
                1,
                -101,
                SR17_SEQ,
                SR17_QUAL,
                Some("chr5,36,+,66M85S,60,0;"),
            ),
            mk_rec(
                "A00900:594:HJVHNDSX7:1:1106:20491:3474",
                129,
                "chr1",
                15,
                101,
                vec![(87, CigarKind::Match), (64, CigarKind::SoftClip)],
                "chr5",
                1,
                0,
                SR15_SEQ,
                SR15_QUAL,
                Some("chr5,38,-,64M87S,60,0;"),
            ),
            mk_rec(
                "A00433:815:HM22JDSX7:2:1367:14425:29982",
                2179,
                "chr5",
                36,
                101,
                vec![(66, CigarKind::Match), (85, CigarKind::HardClip)],
                "chr1",
                1,
                0,
                SUPP36_SEQ,
                SUPP36_QUAL,
                Some("chr1,17,-,85M66S,60,0;"),
            ),
            mk_rec(
                "A00900:594:HJVHNDSX7:1:1106:20491:3474",
                2193,
                "chr5",
                38,
                101,
                vec![(64, CigarKind::Match), (87, CigarKind::HardClip)],
                "chr5",
                1,
                -101,
                SUPP38_SEQ,
                SUPP38_QUAL,
                Some("chr1,15,+,87M64S,60,0;"),
            ),
            // Spanning proper-pair R1 reads across seams (`5..=155`, `45..=195`, `110..=200`):
            mk_rec(
                "HG008:PROPER_R1_5_155",
                99,
                "chr1",
                5,
                155,
                vec![(151, CigarKind::Match)],
                "=",
                180,
                326,
                SR17_SEQ,
                SR17_QUAL,
                None,
            ),
            mk_rec(
                "HG008:PROPER_R1_45_195",
                99,
                "chr1",
                45,
                195,
                vec![(151, CigarKind::Match)],
                "=",
                200,
                306,
                SR15_SEQ,
                SR15_QUAL,
                None,
            ),
            mk_rec(
                "HG008:PROPER_R1_110_200",
                99,
                "chr1",
                110,
                200,
                vec![(91, CigarKind::Match)],
                "=",
                201,
                242,
                &SR17_SEQ[..91],
                &SR17_QUAL[..91],
                None,
            ),
        ];

        let mut name_to_tid = indexmap::IndexMap::new();
        name_to_tid.insert("chr1".to_string(), 0u32);
        name_to_tid.insert("chr5".to_string(), 1u32);
        let plan = GraphSvRunPlan {
            contigs: crate::sv_pass2::contig_table_from_slice(&[
                ("chr1".to_string(), 201),
                ("chr5".to_string(), 201),
            ]),
            name_to_tid: std::sync::Arc::new(name_to_tid),
            bed_intervals: std::collections::BTreeMap::new(),
        };

        let mk_tile = |chr: &str, lo: u32, hi: u32| crate::regions::Tile {
            chr: chr.to_string(),
            start: Pos1(lo),
            end: Pos1(hi),
            gene: "SV1".to_string(),
            halo_start: Pos1(1),
            halo_end: Pos1(201),
            amplicon: None,
            original_start: Pos1(lo),
            original_end: Pos1(hi),
        };

        let eval_tiles = |tiles: Vec<(&str, u32, u32)>,
                          expect_chr1_union: &[(u32, u32)]|
         -> crate::sv_graph::GlobalSvGraph {
            let batches = vec![tiles
                .into_iter()
                .map(|(c, lo, hi)| mk_tile(c, lo, hi))
                .collect()];
            let planned = attach_tile_sketch_plans(batches, Some(&plan));

            // Verify EVERY `chr1` read overlapping `expect_chr1_union` is claimed by EXACTLY 1 tile:
            for rec in &reads {
                if rec.reference_name.as_deref() != Some("chr1") {
                    continue;
                }
                let rs = rec.alignment_start.unwrap().0;
                let re = rec.alignment_end.unwrap().0;
                let overlaps_union = expect_chr1_union
                    .iter()
                    .any(|&(ulo, uhi)| rs <= uhi && re >= ulo);
                let mut owners = 0usize;
                for (t, sk_plan_opt) in &planned[0] {
                    if t.chr != "chr1" {
                        continue;
                    }
                    // Simulate BAM index overlap query `[t.start, t.end]`:
                    if rs <= t.end.0 && re >= t.start.0 {
                        if let Some(p) = sk_plan_opt {
                            if p.spans.iter().any(|&(prev_end, lo, hi)| {
                                crate::sv_graph::record_in_owned_span(rec, prev_end, lo, hi)
                            }) {
                                owners += 1;
                            }
                        }
                    }
                }
                assert_eq!(
                    owners,
                    usize::from(overlaps_union),
                    "read {} ({rs}..={re}) must have exact single owner ({}) across tiles",
                    String::from_utf8_lossy(&rec.name),
                    usize::from(overlaps_union)
                );
            }

            let mut graph = crate::sv_graph::GlobalSvGraph::new();
            for (t, sk_plan_opt) in &planned[0] {
                let Some(p) = sk_plan_opt else {
                    continue;
                };
                let mut sk = crate::sv_graph::TileSvSketch::new(p.tile_tid, p.min_pos, p.max_pos)
                    .with_prev_covered_end(p.prev_covered_end);
                for rec in &reads {
                    if rec.reference_name.as_deref() != Some(t.chr.as_str()) {
                        continue;
                    }
                    let rs = rec.alignment_start.unwrap().0;
                    let re = rec.alignment_end.unwrap().0;
                    if rs <= t.end.0
                        && re >= t.start.0
                        && p.spans.iter().any(|&(prev_end, lo, hi)| {
                            crate::sv_graph::record_in_owned_span(rec, prev_end, lo, hi)
                        })
                    {
                        sk.observe_record(rec, true, false, false, |name| {
                            plan.name_to_tid.get(name).copied()
                        });
                    }
                }
                graph.merge_tile_sketch(sk);
            }
            graph
        };

        // 1. 1-sided target starting right at `101` (`chr1:101-201`, off-BED `chr5`) captures `15..101` & `17..101`:
        let g_target_101 = eval_tiles(vec![("chr1", 101, 201)], &[(101, 201)]);
        let cands_101 = g_target_101.finalize_clusters(&std::collections::BTreeMap::new());
        assert_eq!(cands_101.len(), 1);
        assert_eq!(cands_101[0].tumor_sr, 2);
        assert_eq!(cands_101[0].bp1_est, Pos1(101));

        // 2. Full `[1..201]` coverage across Untiled, Split, Overlapping, Bridging, and Out-of-order BEDs -> `Tiled == Untiled`:
        let g_untiled = eval_tiles(vec![("chr1", 1, 201), ("chr5", 1, 201)], &[(1, 201)]);
        let base_cands = g_untiled.finalize_clusters(&std::collections::BTreeMap::new());
        assert_eq!(base_cands.len(), 1);
        assert_eq!(base_cands[0].tumor_sr, 2);

        for (label, topo) in [
            (
                "split",
                vec![
                    ("chr1", 1, 16),
                    ("chr1", 17, 100),
                    ("chr1", 101, 201),
                    ("chr5", 1, 37),
                    ("chr5", 38, 201),
                ],
            ),
            (
                "overlapping",
                vec![
                    ("chr1", 1, 120),
                    ("chr1", 80, 201),
                    ("chr5", 1, 110),
                    ("chr5", 35, 201),
                ],
            ),
            (
                "out_of_order_adjacent",
                vec![
                    ("chr5", 101, 201),
                    ("chr1", 101, 201),
                    ("chr1", 1, 100),
                    ("chr5", 1, 100),
                ],
            ),
            (
                "out_of_order_overlapping_and_bridging",
                vec![
                    ("chr1", 60, 140),
                    ("chr1", 130, 201),
                    ("chr1", 1, 201),
                    ("chr5", 101, 201),
                    ("chr5", 1, 120),
                ],
            ),
        ] {
            let g_topo = eval_tiles(topo, &[(1, 201)]);
            assert_eq!(
                g_topo.tlen_hist(),
                g_untiled.tlen_hist(),
                "{label} TlenHistogram"
            );
            assert_eq!(
                g_topo.finalize_clusters(&std::collections::BTreeMap::new()),
                base_cands,
                "{label} Tiled == Untiled clusters"
            );
        }

        // 3. Gapped BEDs (`[10..40]` + `[101..201]`): in-order == out-of-order == split-gapped:
        let g_gap_in = eval_tiles(
            vec![("chr1", 10, 40), ("chr1", 101, 201), ("chr5", 101, 201)],
            &[(10, 40), (101, 201)],
        );
        let g_gap_out = eval_tiles(
            vec![("chr1", 101, 201), ("chr1", 10, 40), ("chr5", 101, 201)],
            &[(10, 40), (101, 201)],
        );
        let g_gap_split = eval_tiles(
            vec![
                ("chr1", 101, 150),
                ("chr1", 26, 40),
                ("chr1", 151, 201),
                ("chr1", 10, 25),
                ("chr5", 101, 201),
            ],
            &[(10, 40), (101, 201)],
        );
        assert_eq!(g_gap_in.tlen_hist(), g_gap_out.tlen_hist());
        assert_eq!(g_gap_in.tlen_hist(), g_gap_split.tlen_hist());
        let gap_cands = g_gap_in.finalize_clusters(&std::collections::BTreeMap::new());
        assert_eq!(gap_cands.len(), 1);
        assert_eq!(
            g_gap_out.finalize_clusters(&std::collections::BTreeMap::new()),
            gap_cands
        );
        assert_eq!(
            g_gap_split.finalize_clusters(&std::collections::BTreeMap::new()),
            gap_cands
        );
    }

    /// Real-data provenance:
    /// Verbatim `C06-D4 SRR30868984` *CALR* exon 9 `52 bp` deletion (`chr19:12943751`, `53 bp` REF
    /// -> `G`) and `30 bp` sub-slice, plus `C08-D3 SRR15006484` *FLT3* exon 14 `57 bp` ITD
    /// (`chr13:28034125` `T` -> `58 bp` ALT) from `scratch/m0/m0_itd_calr.json`.
    ///
    /// Verifies Copilot 5064591166 (`SpillableVcfAccumulator::collect_final_local_svs` via
    /// `visit_winners`):
    /// 1. A Pass-1 local SV (`CALR -52 bp`, `AF = 0.1200`) displaced by a higher-AF co-located
    ///    winner (`SNV` `G > A` at `AF = 0.5500` in default single-allele mode, or higher-AF
    ///    duplicate-key record in `--vcf-all-alleles` mode) is **absent** from
    ///    `collect_final_local_svs`;
    /// 2. Undisplaced `FLT3 +57 bp` ITD and `pass_only` filtering behave identically across
    ///    `Spilled == Unspilled` on BOTH `RawVcfCandidate` and `SomaticVcfCandidate`, without
    ///    disturbing subsequent `emit_all`.
    #[test]
    fn collect_final_local_svs_excludes_displaced_svs_and_matches_spilled_eq_unspilled() {
        use crate::sv_pass2::{ExistingLocalSv, LocalSvKind};

        const CALR_52D_REF_53: &str = "GCAGAGGACAAGGAGGATGATGAGGACAAAGATGAGGATGAGGAGGATGAGGA";
        const CALR_30D_REF_31: &str = "GCAGAGGACAAGGAGGATGATGAGGACAAAG";
        const FLT3_57_ITD_ALT_58: &str =
            "TTCATATTCTCTGAAATCAACGTAGAAGTACTCATTATCTGAGGAGCCGGTCACCTGT";

        let mut name_to_tid = indexmap::IndexMap::new();
        name_to_tid.insert("chr13".to_string(), 0u32);
        name_to_tid.insert("chr19".to_string(), 1u32);

        let mk_single = |chr: &str,
                         pos: i32,
                         r: &str,
                         a: &str,
                         flt: &str,
                         info: &str,
                         is_snv: bool,
                         af: f64,
                         with_meta: bool|
         -> RawVcfCandidate {
            let prefix = format!("{chr}\t{pos}\t.\t{r}\t{a}\t40\t");
            let fs = prefix.len();
            let fe = fs + flt.len();
            let line = format!("{prefix}{flt}\t{info}\tGT\t0/1");
            let rec = crate::output::vcf::SingleVcfRecord::from_parts_checked(
                line, fs, fe, pos, is_snv, true, false,
            )
            .expect("valid SingleVcfRecord");
            let end_pos = pos + i32::try_from(r.len().saturating_sub(1)).unwrap_or(0);
            RawVcfCandidate {
                start_pos: pos,
                af_4dp: af,
                event: crate::output::vcf::SingleVcfEvent::Record(rec),
                all_alleles: with_meta.then(|| AllAllelesMeta::boxed(end_pos, r, a, 0)),
            }
        };

        let mk_somatic = |chr: &str,
                          pos: i32,
                          r: &str,
                          a: &str,
                          flt: &str,
                          info: &str,
                          is_snv: bool,
                          is_som: bool,
                          af: f64,
                          with_meta: bool|
         -> SomaticVcfCandidate {
            let prefix = format!("{chr}\t{pos}\t.\t{r}\t{a}\t40\t");
            let fs = prefix.len();
            let fe = fs + flt.len();
            let line = format!("{prefix}{flt}\t{info}\tGT\t0/1\t0/0");
            let rec = crate::output::vcf::PairedVcfRecord::from_parts_checked(
                line, fs, fe, pos, is_snv, is_som,
            )
            .expect("valid PairedVcfRecord");
            let end_pos = pos + i32::try_from(r.len().saturating_sub(1)).unwrap_or(0);
            SomaticVcfCandidate {
                start_pos: pos,
                af_4dp: af,
                record: Some(rec),
                all_alleles: with_meta.then(|| AllAllelesMeta::boxed(end_pos, r, a, 0)),
            }
        };

        // 1. Default single-allele mode (`!vcf_all_alleles`, `multi_sv_buckets = true`):
        //    - `chr19:12943751`: `CALR -52 bp` (`AF = 0.1200`, `PASS`) inserted FIRST, then displaced
        //      by co-located `SNV` `G > A` (`AF = 0.5500`, `PASS`) -> MUST BE ABSENT!
        //    - `chr19:12943760`: non-`PASS` `CALR -30 bp` (`FILTER = f0.01`, `AF = 0.0800`) ->
        //      present when `pass_only == false`, absent when `pass_only == true`!
        //    - `chr13:28034125`: undisplaced `FLT3 +57 bp` ITD (`AF = 0.3400`, `PASS`) -> PRESENT!
        for pass_only in [false, true] {
            let run_single_mode = |force_spill: bool| {
                let mut acc: SpillableVcfAccumulator<RawVcfCandidate> =
                    SpillableVcfAccumulator::with_limits(
                        if force_spill { 64 } else { usize::MAX },
                        2,
                    );
                acc.multi_sv_buckets = true;
                acc.insert(
                    "chr19",
                    mk_single(
                        "chr19",
                        12_943_751,
                        CALR_52D_REF_53,
                        "G",
                        "PASS",
                        "TYPE=Deletion",
                        false,
                        0.1200,
                        false,
                    ),
                )
                .unwrap();
                acc.insert(
                    "chr19",
                    mk_single(
                        "chr19", 12_943_751, "G", "A", "PASS", "TYPE=SNV", true, 0.5500, false,
                    ),
                )
                .unwrap();
                acc.insert(
                    "chr19",
                    mk_single(
                        "chr19",
                        12_943_760,
                        CALR_30D_REF_31,
                        "G",
                        "f0.01",
                        "TYPE=Deletion",
                        false,
                        0.0800,
                        false,
                    ),
                )
                .unwrap();
                acc.insert(
                    "chr13",
                    mk_single(
                        "chr13",
                        28_034_125,
                        "T",
                        FLT3_57_ITD_ALT_58,
                        "PASS",
                        "TYPE=Insertion",
                        false,
                        0.3400,
                        false,
                    ),
                )
                .unwrap();
                if force_spill {
                    assert!(
                        acc.spilled_runs.get("chr19").map_or(0, Vec::len) >= 2,
                        "displaced SV and displacing SNV must span separate disk spill runs"
                    );
                }
                let finals = acc
                    .collect_final_local_svs(&name_to_tid, pass_only)
                    .unwrap();
                let mut emitted = Vec::new();
                acc.emit_all(|_chr, cand| {
                    if let crate::output::vcf::SingleVcfEvent::Record(rec) = cand.event {
                        emitted.push(rec.as_str().to_string());
                    }
                    Ok(())
                })
                .unwrap();
                (finals, emitted)
            };

            let (unspilled_svs, unspilled_emit) = run_single_mode(false);
            let (spilled_svs, spilled_emit) = run_single_mode(true);
            assert_eq!(spilled_svs, unspilled_svs, "Spilled == Unspilled local SVs");
            assert_eq!(spilled_emit, unspilled_emit, "Spilled == Unspilled VCF");
            assert_eq!(
                unspilled_svs.get(&0),
                Some(&vec![ExistingLocalSv {
                    pos: Pos1(28_034_125),
                    end_pos: Pos1(28_034_125),
                    sv_len_abs: 57,
                    kind: LocalSvKind::InsDupLike,
                    is_pass: true,
                    is_somatic_status: false,
                }])
            );
            // Displaced `chr19:12943751` `CALR -52 bp` MUST be absent!
            let chr19_svs = unspilled_svs.get(&1).cloned().unwrap_or_default();
            assert!(
                !chr19_svs.iter().any(|s| s.pos == Pos1(12_943_751)),
                "displaced CALR -52 bp SV at 12943751 must be absent from collect_final_local_svs"
            );
            assert_eq!(chr19_svs.len(), usize::from(!pass_only));

            // Paired somatic (`SomaticVcfCandidate`) check:
            let run_somatic_mode = |force_spill: bool| {
                let mut acc: SpillableVcfAccumulator<SomaticVcfCandidate> =
                    SpillableVcfAccumulator::with_limits(
                        if force_spill { 64 } else { usize::MAX },
                        2,
                    );
                acc.multi_sv_buckets = true;
                acc.insert(
                    "chr19",
                    mk_somatic(
                        "chr19",
                        12_943_751,
                        CALR_52D_REF_53,
                        "G",
                        "PASS",
                        "STATUS=StrongSomatic;TYPE=Deletion",
                        false,
                        true,
                        0.1200,
                        false,
                    ),
                )
                .unwrap();
                acc.insert(
                    "chr19",
                    mk_somatic(
                        "chr19",
                        12_943_751,
                        "G",
                        "A",
                        "PASS",
                        "STATUS=StrongSomatic;TYPE=SNV",
                        true,
                        true,
                        0.5500,
                        false,
                    ),
                )
                .unwrap();
                acc.insert(
                    "chr13",
                    mk_somatic(
                        "chr13",
                        28_034_125,
                        "T",
                        FLT3_57_ITD_ALT_58,
                        "PASS",
                        "STATUS=StrongSomatic;TYPE=Insertion",
                        false,
                        true,
                        0.3400,
                        false,
                    ),
                )
                .unwrap();
                if force_spill {
                    assert!(acc.spilled_runs.get("chr19").map_or(0, Vec::len) >= 2);
                }
                acc.collect_final_local_svs(&name_to_tid, pass_only)
                    .unwrap()
            };
            let som_unspilled = run_somatic_mode(false);
            let som_spilled = run_somatic_mode(true);
            assert_eq!(som_spilled, som_unspilled);
            assert!(!som_unspilled.contains_key(&1));
            assert_eq!(som_unspilled.get(&0).map(Vec::len), Some(1));
        }

        // 2. `--vcf-all-alleles` mode (`vcf_all_alleles = true`): duplicate `AllAllelesKey` where a
        //    `PASS` `CALR -52 bp` (`AF = 0.1200`) is displaced by a higher-AF non-`PASS` duplicate
        //    (`AF = 0.4500`, `FILTER = P0.05`) -> under `pass_only = true`, the displaced `PASS` copy
        //    is absent (`Spilled == Unspilled`)!
        let run_all_alleles = |force_spill: bool| {
            let mut acc: SpillableVcfAccumulator<RawVcfCandidate> =
                SpillableVcfAccumulator::with_limits(if force_spill { 64 } else { usize::MAX }, 2);
            acc.vcf_all_alleles = true;
            acc.insert(
                "chr19",
                mk_single(
                    "chr19",
                    12_943_751,
                    CALR_52D_REF_53,
                    "G",
                    "PASS",
                    "TYPE=Deletion",
                    false,
                    0.1200,
                    true,
                ),
            )
            .unwrap();
            acc.insert(
                "chr19",
                mk_single(
                    "chr19",
                    12_943_751,
                    CALR_52D_REF_53,
                    "G",
                    "P0.05",
                    "TYPE=Deletion",
                    false,
                    0.4500,
                    true,
                ),
            )
            .unwrap();
            if force_spill {
                assert!(acc.spilled_runs.get("chr19").map_or(0, Vec::len) >= 2);
            }
            (
                acc.collect_final_local_svs(&name_to_tid, true).unwrap(),
                acc.collect_final_local_svs(&name_to_tid, false).unwrap(),
            )
        };
        let (aa_pass_unspilled, aa_all_unspilled) = run_all_alleles(false);
        let (aa_pass_spilled, aa_all_spilled) = run_all_alleles(true);
        assert_eq!(aa_pass_spilled, aa_pass_unspilled);
        assert_eq!(aa_all_spilled, aa_all_unspilled);
        assert!(
            !aa_pass_unspilled.contains_key(&1),
            "displaced PASS copy must not survive under pass_only=true"
        );
        assert_eq!(
            aa_all_unspilled
                .get(&1)
                .and_then(|v| v.first())
                .map(|s| s.is_pass),
            Some(false)
        );
    }
}
