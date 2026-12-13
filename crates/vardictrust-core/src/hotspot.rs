//! Somatic hotspot catalog (`--hotspot[=<FILE|builtin|builtin-solid|builtin-heme>[:MIN_AF:MIN_VD]]`), `.fai` 24-contig
//! assembly auto-detection, FASTA `REF` verification, and `Policy B` duplex-aware rescue (`Task 3.1`).
//!
//! Reuses the static dual-assembly (`GRCh38` + `GRCh37`) curated catalog in [`crate::hotspot_builtin`]
//! and supports custom `BED`, `TSV`, `VCF`, and `.vcf.gz` hotspot catalogs.

#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Cursor, Read};
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;
use rustc_hash::FxHashMap;

use crate::config::Config;
use crate::hotspot_builtin::{
    canonical_chrom_id, hotspots_for, lookup_builtin_by_id, BuiltinAssembly, GRCH37_CONTIG_LENGTHS,
    GRCH38_CONTIG_LENGTHS, LINEAGE_ALL_MASK, LINEAGE_HEME, LINEAGE_SOLID,
};
use crate::reference::{fetch_subsequence, read_validated_fai_index, resolve_fasta_fai_path};
use crate::types::{Pos1, VardictError};
use crate::variations::Variant;

/// Default minimum allele frequency (`0.05%`) under `--hotspot` (`Policy B`).
pub const DEFAULT_HOTSPOT_MIN_AF: f64 = 0.0005;

/// Default minimum variant depth (`1`) on per-base duplex-confirmed (`duplex_cnt >= 1`) hotspot alleles (`Policy B`).
pub const DEFAULT_HOTSPOT_DUPLEX_MIN_VD: i32 = 1;

/// Default minimum variant depth (`2`) on standard/simplex (`duplex_cnt == 0`) hotspot alleles (`Policy B`).
pub const DEFAULT_HOTSPOT_SIMPLEX_MIN_VD: i32 = 2;

/// Minimum number of distinct canonical nuclear contigs (`1..=24`, i.e. `>= 13/24` majority)
/// that must match `GRCh38` or `GRCh37` lengths in `.fai` (with `0` mismatches) for `--hotspot=builtin`.
pub const MIN_VERIFIED_NUCLEAR_CONTIGS: u32 = 13;

/// Maximum entries accepted from a custom hotspot file (`O(1)` memory ceiling against hostile inputs).
const MAX_CUSTOM_HOTSPOT_ENTRIES: usize = 262_144;

/// Maximum uncompressed bytes accepted from a custom hotspot file (`64 MiB`).
pub const MAX_HOTSPOT_BYTES: u64 = 64 * 1024 * 1024;

/// Maximum raw lines (including blank and `#` header/comment lines) accepted from a custom hotspot file.
const MAX_HOTSPOT_RAW_LINES: usize = 524_288;

/// Maximum bytes accepted per line in a custom hotspot file (`64 KiB`).
const MAX_HOTSPOT_LINE_BYTES: usize = 65_536;

/// Maximum locus interval span (`1,024 bp`) accepted for 3-column BED hotspot intervals.
const MAX_LOCUS_BED_SPAN_BP: u32 = 1_024;

/// Maximum allele window slack (`36 bp`) around a hotspot coordinate checked by `overlaps_position_window`.
const HOTSPOT_WINDOW_SLACK_BP: u32 = 36;

/// Source of somatic hotspot definitions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HotspotSource {
    /// Built-in 6-source dual-assembly (`GRCh38` / `GRCh37`) pan-cancer somatic hotspot catalog.
    Builtin,
    /// Built-in solid-tumor somatic hotspot catalog (`LINEAGE_SOLID`, excluding hematologic/CHIP-only loci).
    BuiltinSolid,
    /// Built-in hematologic/myeloid somatic hotspot catalog (`LINEAGE_HEME`).
    BuiltinHeme,
    /// User-supplied `BED`, `TSV`, `VCF`, or `.vcf.gz` hotspot file.
    File(PathBuf),
}

/// Configuration for `--hotspot[=<FILE|builtin|builtin-solid|builtin-heme>[:MIN_AF:MIN_VD]]` (`Policy B`).
#[derive(Debug, Clone, PartialEq)]
pub struct HotspotConfig {
    /// Built-in or custom file hotspot source.
    pub source: HotspotSource,
    /// Minimum allele frequency threshold at hotspot sites (default: `0.0005`).
    pub min_af: f64,
    /// Optional explicit `:MIN_VD` override (`None` uses `Policy B`: `1` iff `duplex_cnt >= 1` else `2`).
    pub min_vd_override: Option<i32>,
}

impl Default for HotspotConfig {
    #[inline]
    fn default() -> Self {
        Self::builtin()
    }
}

impl HotspotConfig {
    /// Construct the default built-in pan-cancer `Policy B` hotspot configuration (`min_af = 0.0005`, duplex-gated `min_vd`).
    #[inline]
    pub const fn builtin() -> Self {
        Self {
            source: HotspotSource::Builtin,
            min_af: DEFAULT_HOTSPOT_MIN_AF,
            min_vd_override: None,
        }
    }

    /// Construct the built-in solid-tumor (`CHIP`-safe) `Policy B` hotspot configuration (`--hotspot=builtin-solid`).
    #[inline]
    pub const fn builtin_solid() -> Self {
        Self {
            source: HotspotSource::BuiltinSolid,
            min_af: DEFAULT_HOTSPOT_MIN_AF,
            min_vd_override: None,
        }
    }

    /// Construct the built-in hematologic/myeloid `Policy B` hotspot configuration (`--hotspot=builtin-heme`).
    #[inline]
    pub const fn builtin_heme() -> Self {
        Self {
            source: HotspotSource::BuiltinHeme,
            min_af: DEFAULT_HOTSPOT_MIN_AF,
            min_vd_override: None,
        }
    }

    /// Resolve effective minimum `VD` (`hicnt` / `pos_coverage`) under `Policy B`:
    /// returns `min_vd_override` when explicitly configured via `:MIN_AF:MIN_VD`, otherwise
    /// `1` **iff per-base `duplex_cnt >= 1`**, else `2`.
    #[inline]
    pub const fn effective_min_vd(&self, duplex_cnt: u32) -> i32 {
        match self.min_vd_override {
            Some(v) => v,
            None => {
                if duplex_cnt >= 1 {
                    DEFAULT_HOTSPOT_DUPLEX_MIN_VD
                } else {
                    DEFAULT_HOTSPOT_SIMPLEX_MIN_VD
                }
            }
        }
    }
}

fn parse_af_and_vd_pair(af_str: &str, vd_str: &str, raw: &str) -> Result<(f64, i32), VardictError> {
    let min_af = af_str.parse::<f64>().map_err(|_| {
        VardictError::Parse(format!(
            "Invalid --hotspot MIN_AF '{af_str}' in '{raw}': expected finite float in (0.0, 1.0]"
        ))
    })?;
    if !min_af.is_finite() || min_af <= 0.0 || min_af > 1.0 {
        return Err(VardictError::Parse(format!(
            "Invalid --hotspot MIN_AF '{af_str}' in '{raw}': must satisfy 0.0 < MIN_AF <= 1.0"
        )));
    }
    let min_vd = vd_str.parse::<i32>().map_err(|_| {
        VardictError::Parse(format!(
            "Invalid --hotspot MIN_VD '{vd_str}' in '{raw}': expected integer >= 1"
        ))
    })?;
    if min_vd < 1 {
        return Err(VardictError::Parse(format!(
            "Invalid --hotspot MIN_VD '{vd_str}' in '{raw}': must be >= 1"
        )));
    }
    Ok((min_af, min_vd))
}

#[inline]
fn is_windows_drive_path(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() >= 3
        && b.first().is_some_and(u8::is_ascii_alphabetic)
        && b.get(1) == Some(&b':')
        && matches!(b.get(2), Some(b'\\' | b'/'))
}

#[inline]
fn parse_builtin_keyword(tok: &str) -> Option<(HotspotSource, &'static str)> {
    if tok.eq_ignore_ascii_case("builtin") {
        Some((HotspotSource::Builtin, "builtin"))
    } else if tok.eq_ignore_ascii_case("builtin-solid") {
        Some((HotspotSource::BuiltinSolid, "builtin-solid"))
    } else if tok.eq_ignore_ascii_case("builtin-heme") {
        Some((HotspotSource::BuiltinHeme, "builtin-heme"))
    } else {
        None
    }
}

/// Parse `--hotspot[=<FILE|builtin|builtin-solid|builtin-heme>[:MIN_AF:MIN_VD]]`.
///
/// - `""` / `"builtin"` -> `Ok(Some(HotspotConfig::builtin()))`
/// - `"builtin-solid"` -> `Ok(Some(HotspotConfig::builtin_solid()))`
/// - `"builtin-heme"` -> `Ok(Some(HotspotConfig::builtin_heme()))`
/// - `"off"` / `"none"` / `"false"` -> `Ok(None)`
/// - `"builtin[-solid|-heme]:0.001:2"` or `"hotspots.vcf.gz:0.0005:1"` -> explicit `(min_af, min_vd)` override.
pub fn parse_hotspot_spec(raw: &str) -> Result<Option<HotspotConfig>, VardictError> {
    let s = raw.trim();
    if s.eq_ignore_ascii_case("off")
        || s.eq_ignore_ascii_case("none")
        || s.eq_ignore_ascii_case("false")
    {
        return Ok(None);
    }
    if s.is_empty() {
        return Ok(Some(HotspotConfig::builtin()));
    }
    if let Some((source, _)) = parse_builtin_keyword(s) {
        return Ok(Some(HotspotConfig {
            source,
            min_af: DEFAULT_HOTSPOT_MIN_AF,
            min_vd_override: None,
        }));
    }
    if let Some((head_kw, rest)) = s.split_once(':') {
        if let Some((source, canon_kw)) = parse_builtin_keyword(head_kw) {
            let Some((af_s, vd_s)) = rest.split_once(':') else {
                return Err(VardictError::Parse(format!(
                    "Invalid --hotspot spec '{raw}': expected {canon_kw}[:MIN_AF:MIN_VD]"
                )));
            };
            if vd_s.contains(':') {
                return Err(VardictError::Parse(format!(
                    "Invalid --hotspot spec '{raw}': expected at most 2 threshold fields (:MIN_AF:MIN_VD)"
                )));
            }
            let (min_af, min_vd) = parse_af_and_vd_pair(af_s, vd_s, raw)?;
            return Ok(Some(HotspotConfig {
                source,
                min_af,
                min_vd_override: Some(min_vd),
            }));
        }
    }

    // Check if the literal path exists as-is (e.g. a filename containing ':').
    if !s.contains(':') || is_windows_drive_path(s) && s.get(2..).is_some_and(|r| !r.contains(':'))
    {
        return Ok(Some(HotspotConfig {
            source: HotspotSource::File(PathBuf::from(s)),
            min_af: DEFAULT_HOTSPOT_MIN_AF,
            min_vd_override: None,
        }));
    }

    let mut rsplit = s.rsplitn(3, ':');
    let last = rsplit.next().unwrap_or("");
    let mid = rsplit.next();
    let head = rsplit.next();
    match (head, mid) {
        (Some(path_part), Some(af_part)) if !path_part.is_empty() => {
            let (min_af, min_vd) = parse_af_and_vd_pair(af_part, last, raw)?;
            Ok(Some(HotspotConfig {
                source: HotspotSource::File(PathBuf::from(path_part)),
                min_af,
                min_vd_override: Some(min_vd),
            }))
        }
        _ => {
            if Path::new(s).exists() {
                Ok(Some(HotspotConfig {
                    source: HotspotSource::File(PathBuf::from(s)),
                    min_af: DEFAULT_HOTSPOT_MIN_AF,
                    min_vd_override: None,
                }))
            } else {
                Err(VardictError::Parse(format!(
                    "Invalid --hotspot spec '{raw}': expected <FILE|builtin|builtin-solid|builtin-heme>[:MIN_AF:MIN_VD]"
                )))
            }
        }
    }
}

/// Auto-detect `GRCh38` vs `GRCh37` from `.fai` contig names and lengths (`13/13` verified nuclear
/// contigs minimum, `0` conflicting or mismatched nuclear contigs; rejects `mm10`, non-human,
/// chimeric, and truncated `< 13`-contig `.fai` files).
pub fn detect_builtin_assembly_from_lengths<'a, I>(
    contigs: I,
) -> Result<BuiltinAssembly, VardictError>
where
    I: IntoIterator<Item = (&'a str, u64)>,
{
    let mut mask38 = 0u32;
    let mut mask37 = 0u32;
    for (name, len) in contigs {
        let Some(cid) = canonical_chrom_id(name) else {
            continue;
        };
        if !(1..=24).contains(&cid) {
            // Mitochondrial contig (`chrM`/`MT` = 16,569 in both GRCh38 and b37, 16,571 in UCSC hg19):
            // validate known human MT lengths if present, without counting as a nuclear discriminator.
            if len != 16_569 && len != 16_571 {
                return Err(VardictError::Parse(format!(
                    "--hotspot=builtin rejected reference contig '{name}' (length {len} != 16569/16571); supply --hotspot=<FILE> for non-human or partial references"
                )));
            }
            continue;
        }
        let idx = usize::from(cid - 1);
        let exp38 = GRCH38_CONTIG_LENGTHS
            .get(idx)
            .map_or(0, |&(_, l)| u64::from(l));
        let exp37 = GRCH37_CONTIG_LENGTHS
            .get(idx)
            .map_or(0, |&(_, l)| u64::from(l));
        if len == exp38 {
            mask38 |= 1u32 << cid;
        } else if len == exp37 {
            mask37 |= 1u32 << cid;
        } else {
            return Err(VardictError::Parse(format!(
                "--hotspot=builtin rejected reference contig '{name}' with length {len} (expected GRCh38={exp38} or GRCh37={exp37}); supply --hotspot=<FILE> for non-human (e.g. mm10) or sliced references"
            )));
        }
    }

    if mask38 != 0 && mask37 != 0 {
        return Err(VardictError::Parse(
            "--hotspot=builtin rejected conflicting .fai mixing GRCh38 and GRCh37 contig lengths"
                .to_string(),
        ));
    }
    let n38 = mask38.count_ones();
    let n37 = mask37.count_ones();
    if n38 >= MIN_VERIFIED_NUCLEAR_CONTIGS {
        Ok(BuiltinAssembly::Grch38)
    } else if n37 >= MIN_VERIFIED_NUCLEAR_CONTIGS {
        Ok(BuiltinAssembly::Grch37)
    } else {
        let seen = n38.max(n37);
        Err(VardictError::Parse(format!(
            "--hotspot=builtin requires at least {MIN_VERIFIED_NUCLEAR_CONTIGS} verified human nuclear contigs in .fai (found {seen}); supply --hotspot=<FILE> for partial/sliced FASTA references"
        )))
    }
}

/// Custom normalized allele entry `(pos1, ref_upper, alt_upper)` sorted per contig.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct CustomHotspotAllele {
    pub pos: u32,
    pub ref_allele: String,
    pub alt_allele: String,
}

/// Parsed custom hotspot records prior to or following FASTA verification.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CustomHotspotTable {
    /// Exact contig-name -> sorted deduplicated `(pos1, ref, alt)` alleles.
    pub alleles_by_chr: FxHashMap<String, Vec<CustomHotspotAllele>>,
    /// Canonical human `chrom_id` (`1..=25`) -> sorted deduplicated `(pos1, ref, alt)` alleles
    /// so `chr17` and `17` interoperate cleanly when unambiguous.
    pub alleles_by_cid: FxHashMap<u8, Vec<CustomHotspotAllele>>,
    /// Exact contig-name -> sorted merged 1-based closed `[start1, end1]` intervals (3-col BED).
    pub intervals_by_chr: FxHashMap<String, Vec<(u32, u32)>>,
    /// Canonical human `chrom_id` (`1..=25`) -> sorted merged 1-based closed `[start1, end1]`.
    pub intervals_by_cid: FxHashMap<u8, Vec<(u32, u32)>>,
}

impl CustomHotspotTable {
    fn finalize(&mut self) {
        for list in self.alleles_by_chr.values_mut() {
            list.sort_unstable();
            list.dedup();
        }
        for list in self.alleles_by_cid.values_mut() {
            list.sort_unstable();
            list.dedup();
        }
        for ivs in self.intervals_by_chr.values_mut() {
            merge_intervals_in_place(ivs);
        }
        for ivs in self.intervals_by_cid.values_mut() {
            merge_intervals_in_place(ivs);
        }
    }

    pub fn is_empty(&self) -> bool {
        self.alleles_by_chr.is_empty() && self.intervals_by_chr.is_empty()
    }
}

fn merge_intervals_in_place(ivs: &mut Vec<(u32, u32)>) {
    if ivs.len() <= 1 {
        return;
    }
    ivs.sort_unstable_by_key(|&(s, e)| (s, e));
    let mut write = 0usize;
    for read in 1..ivs.len() {
        let Some(&cur) = ivs.get(read) else {
            continue;
        };
        let Some(prev) = ivs.get_mut(write) else {
            continue;
        };
        if cur.0 <= prev.1.saturating_add(1) {
            if cur.1 > prev.1 {
                prev.1 = cur.1;
            }
        } else {
            write += 1;
            if let Some(dst) = ivs.get_mut(write) {
                *dst = cur;
            }
        }
    }
    ivs.truncate(write + 1);
}

/// Active somatic hotspot catalog shared across worker threads via `Arc<HotspotCatalog>`.
#[derive(Debug, Clone)]
pub enum HotspotCatalog {
    /// Zero-allocation static dual-assembly pan-cancer catalog (`GRCh38` or `GRCh37`).
    Builtin(BuiltinAssembly),
    /// Zero-allocation static dual-assembly solid-tumor catalog (`LINEAGE_SOLID`, excluding CHIP/myeloid-only loci).
    BuiltinSolid(BuiltinAssembly),
    /// Zero-allocation static dual-assembly hematologic/myeloid catalog (`LINEAGE_HEME`).
    BuiltinHeme(BuiltinAssembly),
    /// Custom `BED` / `TSV` / `VCF` / `.vcf.gz` hotspot catalog.
    Custom(CustomHotspotTable),
}

#[inline]
fn is_acgt_bytes(b: &[u8]) -> bool {
    !b.is_empty()
        && b.iter()
            .all(|&c| matches!(c, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
}

/// Parsimoniously 5' left-align `(pos1, ref_b, alt_b)` (`Tan et al., Bioinformatics 2015`,
/// `doi:10.1093/bioinformatics/btv112`) given an upstream reference slice covering `[win_start1 ..= pos1 + ref_b.len() - 1]`.
pub fn left_align_cpra_with_window(
    mut pos1: u32,
    ref_in: &[u8],
    alt_in: &[u8],
    win_start1: u32,
    win_seq: &[u8],
) -> (u32, String, String) {
    let mut r: Vec<u8> = ref_in.iter().map(u8::to_ascii_uppercase).collect();
    let mut a: Vec<u8> = alt_in.iter().map(u8::to_ascii_uppercase).collect();

    if r.len() == a.len() {
        // Trim shared outer bases on multi-base MNVs only down to >= 1 bp.
        while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
            r.pop();
            a.pop();
        }
        let mut lead = 0usize;
        while r.len().saturating_sub(lead) > 1
            && a.len().saturating_sub(lead) > 1
            && r.get(lead) == a.get(lead)
        {
            lead += 1;
        }
        if lead > 0 {
            r.drain(..lead);
            a.drain(..lead);
            pos1 = pos1.saturating_add(u32::try_from(lead).unwrap_or(u32::MAX));
        }
        return (
            pos1,
            String::from_utf8_lossy(&r).into_owned(),
            String::from_utf8_lossy(&a).into_owned(),
        );
    }

    loop {
        while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
            r.pop();
            a.pop();
        }
        let can_shift_left =
            pos1 > win_start1 && (r.is_empty() || a.is_empty() || r.last() == a.last());
        if !can_shift_left {
            break;
        }
        let prev_pos = pos1 - 1;
        let Some(off) = prev_pos
            .checked_sub(win_start1)
            .and_then(|d| usize::try_from(d).ok())
        else {
            break;
        };
        let Some(&prev_b) = win_seq.get(off) else {
            break;
        };
        let up_b = prev_b.to_ascii_uppercase();
        if !matches!(up_b, b'A' | b'C' | b'G' | b'T') {
            break;
        }
        if !r.is_empty() && !a.is_empty() && r.last() == a.last() {
            r.pop();
            a.pop();
        }
        r.insert(0, up_b);
        a.insert(0, up_b);
        pos1 = prev_pos;
    }

    while r.len() > 1 && a.len() > 1 && r.first() == a.first() {
        r.remove(0);
        a.remove(0);
        pos1 = pos1.saturating_add(1);
    }

    (
        pos1,
        String::from_utf8_lossy(&r).into_owned(),
        String::from_utf8_lossy(&a).into_owned(),
    )
}

/// Upstream window start for a 5' left-alignment retry: the span is measured from `pos1`.
/// Halving an absolute window coordinate instead would fetch half the chromosome for a
/// variant at a large position.
#[inline]
fn upstream_window_start(pos1: u32, span: u32) -> u32 {
    pos1.saturating_sub(span).max(1)
}

/// Fully 5' left-align `(pos1, ref_in, alt_in)` against a reference accessor: the upstream window
/// doubles until the repeat boundary (or the contig start) is reached, so an indel represented
/// anywhere inside a repeat longer than the initial 64 bp window normalizes to the same CPRA as
/// its shifted counterparts (`Tan et al., Bioinformatics 2015`, `doi:10.1093/bioinformatics/btv112`).
///
/// `floor` is the leftmost hotspot entry position on the chromosome: a match can never normalize
/// left of it, so doubling stops once the window reaches it (the returned partial normalization
/// then simply fails the catalog lookup). This keeps the costly window doubling off variants that
/// sit far from any hotspot.
///
/// Returns `None` when the reference is not available far enough upstream to cover the window.
fn left_align_cpra_fully<F>(
    pos1: u32,
    ref_in: &[u8],
    alt_in: &[u8],
    floor: u32,
    mut base_at: F,
) -> Option<(u32, String, String)>
where
    F: FnMut(u32) -> Option<u8>,
{
    let mut span = 64u32;
    loop {
        let win_start = upstream_window_start(pos1, span);
        let mut win = Vec::with_capacity(pos1.saturating_sub(win_start) as usize + 1);
        for p in win_start..=pos1 {
            win.push(base_at(p)?);
        }
        let (lp, lr, la) = left_align_cpra_with_window(pos1, ref_in, alt_in, win_start, &win);
        if lp > win_start || win_start == 1 || win_start <= floor {
            return Some((lp, lr, la));
        }
        span = span.saturating_mul(2);
    }
}

#[derive(Debug)]
enum RawHotspotEntry {
    Allele {
        chrom: String,
        pos1: u32,
        ref_allele: String,
        alt_allele: String,
    },
    Interval {
        chrom: String,
        start1: u32,
        end1: u32,
    },
}

fn push_allele_entries(
    out: &mut Vec<RawHotspotEntry>,
    chrom: &str,
    pos1: u32,
    ref_raw: &str,
    alt_list_raw: &str,
    line_no: usize,
) -> Result<(), VardictError> {
    if pos1 < 1 {
        return Err(VardictError::Parse(format!(
            "Hotspot line {line_no}: invalid 1-based position {pos1}"
        )));
    }
    if !is_acgt_bytes(ref_raw.as_bytes()) {
        return Err(VardictError::Parse(format!(
            "Hotspot line {line_no}: invalid non-ACGT REF allele '{ref_raw}'"
        )));
    }
    let ref_up = ref_raw.to_ascii_uppercase();
    for alt_tok in alt_list_raw.split(',') {
        if alt_tok.is_empty() || alt_tok == "." || alt_tok == "*" || alt_tok.starts_with('<') {
            continue;
        }
        if !is_acgt_bytes(alt_tok.as_bytes()) {
            return Err(VardictError::Parse(format!(
                "Hotspot line {line_no}: invalid non-ACGT ALT allele '{alt_tok}'"
            )));
        }
        let alt_up = alt_tok.to_ascii_uppercase();
        if alt_up == ref_up {
            continue;
        }
        if out.len() >= MAX_CUSTOM_HOTSPOT_ENTRIES {
            return Err(VardictError::Parse(format!(
                "Custom hotspot file exceeds maximum supported entries ({MAX_CUSTOM_HOTSPOT_ENTRIES})"
            )));
        }
        out.push(RawHotspotEntry::Allele {
            chrom: chrom.to_string(),
            pos1,
            ref_allele: ref_up.clone(),
            alt_allele: alt_up,
        });
    }
    Ok(())
}

fn parse_raw_hotspot_lines<R: BufRead>(
    mut reader: R,
    max_bytes: u64,
) -> Result<Vec<RawHotspotEntry>, VardictError> {
    let mut entries = Vec::new();
    let mut line_buf = String::new();
    let mut line_no = 0usize;
    let mut total_bytes = 0u64;
    let mut saw_vcf_header = false;
    let mut first_data_line = true;

    loop {
        line_buf.clear();
        let n = reader
            .by_ref()
            .take((MAX_HOTSPOT_LINE_BYTES + 2) as u64)
            .read_line(&mut line_buf)
            .map_err(VardictError::Io)?;
        if n == 0 {
            break;
        }
        total_bytes = total_bytes.saturating_add(n as u64);
        if total_bytes > max_bytes {
            return Err(VardictError::Parse(format!(
                "Custom hotspot input exceeds maximum allowed uncompressed size ({max_bytes} bytes)"
            )));
        }
        line_no = line_no.saturating_add(1);
        if line_no > MAX_HOTSPOT_RAW_LINES {
            return Err(VardictError::Parse(format!(
                "Custom hotspot input exceeds maximum raw line count ({MAX_HOTSPOT_RAW_LINES} lines)"
            )));
        }
        if line_buf.len() > MAX_HOTSPOT_LINE_BYTES {
            return Err(VardictError::Parse(format!(
                "Hotspot line {line_no} exceeds maximum length ({MAX_HOTSPOT_LINE_BYTES} bytes)"
            )));
        }
        let trimmed = line_buf.trim_end_matches(&['\r', '\n'][..]).trim();
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with('#') {
            if trimmed.starts_with("##fileformat=VCF") || trimmed.starts_with("#CHROM\t") {
                saw_vcf_header = true;
            }
            continue;
        }
        if trimmed.starts_with("track ") || trimmed.starts_with("browser ") {
            continue;
        }

        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 3 {
            return Err(VardictError::Parse(format!(
                "Hotspot line {line_no}: expected at least 3 tab-separated columns"
            )));
        }
        let chrom = cols.first().copied().unwrap_or("");
        if chrom.is_empty() || !crate::reference::is_valid_contig_name_bytes(chrom.as_bytes()) {
            return Err(VardictError::Parse(format!(
                "Hotspot line {line_no}: invalid contig name"
            )));
        }
        let c1 = cols.get(1).copied().unwrap_or("");
        let c2 = cols.get(2).copied().unwrap_or("");

        // Skip optional unprefixed TSV/BED header line (`CHROM\tPOS\tREF\tALT` or `chrom\tstart\tend`)
        // on the first non-comment/non-track data line (a leading comment must not defeat it).
        if first_data_line {
            first_data_line = false;
            if (chrom.eq_ignore_ascii_case("chrom")
                || chrom.eq_ignore_ascii_case("chr")
                || chrom.eq_ignore_ascii_case("chromosome"))
                && c1.parse::<u32>().is_err()
            {
                continue;
            }
        }

        // 1. VCF row (`##fileformat=VCF`/`#CHROM` header seen, or >= 8 cols with allele REF/ALT
        // that are not an 8+-column BED row: `+`/`-` strand at col 6 or numeric thickStart/thickEnd
        // at cols 7-8). The ID column may be numeric, so it never decides the format.
        let c3 = cols.get(3).copied().unwrap_or("");
        let c4 = cols.get(4).copied().unwrap_or("");
        let bed8_columns = matches!(cols.get(5).copied(), Some("+") | Some("-"))
            || (cols.get(6).is_some_and(|c| c.parse::<u32>().is_ok())
                && cols.get(7).is_some_and(|c| c.parse::<u32>().is_ok()));
        if saw_vcf_header
            || (cols.len() >= 8
                && !bed8_columns
                && is_acgt_bytes(c3.as_bytes())
                && (c4 == "."
                    || c4.split(',').all(|a| {
                        a == "." || a == "*" || a.starts_with('<') || is_acgt_bytes(a.as_bytes())
                    })))
        {
            if cols.len() < 5 {
                return Err(VardictError::Parse(format!(
                    "Hotspot VCF line {line_no}: expected >= 5 columns"
                )));
            }
            let pos1 = c1.parse::<u32>().map_err(|_| {
                VardictError::Parse(format!("Hotspot VCF line {line_no}: invalid POS '{c1}'"))
            })?;
            let ref_col = cols.get(3).copied().unwrap_or("");
            let alt_col = cols.get(4).copied().unwrap_or("");
            push_allele_entries(&mut entries, chrom, pos1, ref_col, alt_col, line_no)?;
            continue;
        }

        // 2. BED row (`col[1]` = 0-based start, `col[2]` = end, both unsigned integers).
        if let (Ok(start0), Ok(end)) = (c1.parse::<u32>(), c2.parse::<u32>()) {
            if start0 >= end {
                return Err(VardictError::Parse(format!(
                    "Hotspot BED line {line_no}: start ({start0}) must be < end ({end})"
                )));
            }
            let pos1 = start0.saturating_add(1);
            if cols.len() >= 5 {
                let c3 = cols.get(3).copied().unwrap_or("");
                let c4 = cols.get(4).copied().unwrap_or("");
                if is_acgt_bytes(c3.as_bytes())
                    && c4.split(',').all(|a| is_acgt_bytes(a.as_bytes()))
                {
                    push_allele_entries(&mut entries, chrom, pos1, c3, c4, line_no)?;
                    continue;
                }
            }
            if let Some(c3) = cols.get(3).copied() {
                if let Some((r_part, a_part)) = c3.split_once('>') {
                    if is_acgt_bytes(r_part.as_bytes())
                        && a_part.split(',').all(|a| is_acgt_bytes(a.as_bytes()))
                    {
                        push_allele_entries(&mut entries, chrom, pos1, r_part, a_part, line_no)?;
                        continue;
                    }
                }
            }
            let span = end - start0;
            if span > MAX_LOCUS_BED_SPAN_BP {
                return Err(VardictError::Parse(format!(
                    "Hotspot BED line {line_no}: locus interval {chrom}:{start0}-{end} ({span} bp) exceeds {MAX_LOCUS_BED_SPAN_BP} bp hotspot limit"
                )));
            }
            if entries.len() >= MAX_CUSTOM_HOTSPOT_ENTRIES {
                return Err(VardictError::Parse(format!(
                    "Custom hotspot file exceeds maximum supported entries ({MAX_CUSTOM_HOTSPOT_ENTRIES})"
                )));
            }
            entries.push(RawHotspotEntry::Interval {
                chrom: chrom.to_string(),
                start1: pos1,
                end1: end,
            });
            continue;
        }

        // 3. 4+-column TSV (`CHROM\tPOS\tREF\tALT`).
        if cols.len() >= 4 {
            let pos1 = c1.parse::<u32>().map_err(|_| {
                VardictError::Parse(format!(
                    "Hotspot TSV line {line_no}: invalid 1-based POS '{c1}'"
                ))
            })?;
            let c3 = cols.get(3).copied().unwrap_or("");
            push_allele_entries(&mut entries, chrom, pos1, c2, c3, line_no)?;
            continue;
        }

        return Err(VardictError::Parse(format!(
            "Hotspot line {line_no}: unrecognized format (expected VCF, BED, or CHROM POS REF ALT TSV)"
        )));
    }

    Ok(entries)
}

/// Parse custom hotspot bytes (`BED`, `TSV`, `VCF`, or gzip-compressed `.vcf.gz` / `.tsv.gz` / `.bed.gz`)
/// without requiring an external FASTA file (used by fuzzers and unit tests; `load_from_config`
/// additionally performs `.fai` + FASTA `REF` verification and 5' left-alignment).
pub fn parse_hotspot_bytes(bytes: &[u8]) -> Result<CustomHotspotTable, VardictError> {
    parse_hotspot_bytes_with_limit(bytes, MAX_HOTSPOT_BYTES)
}

fn parse_hotspot_bytes_with_limit(
    bytes: &[u8],
    max_bytes: u64,
) -> Result<CustomHotspotTable, VardictError> {
    let cap = max_bytes.saturating_add(1);
    let raw_entries =
        if bytes.len() >= 2 && bytes.first() == Some(&0x1f) && bytes.get(1) == Some(&0x8b) {
            let gz = MultiGzDecoder::new(Cursor::new(bytes)).take(cap);
            parse_raw_hotspot_lines(BufReader::new(gz), max_bytes)?
        } else {
            parse_raw_hotspot_lines(Cursor::new(bytes).take(cap), max_bytes)?
        };
    build_custom_table(raw_entries, None)
}

type FastaVerifyCtx<'a> = (
    &'a Path,
    &'a HashMap<String, u64>,
    &'a HashMap<u8, (String, u64)>,
);

fn build_custom_table(
    raw_entries: Vec<RawHotspotEntry>,
    fasta_ctx: Option<FastaVerifyCtx<'_>>,
) -> Result<CustomHotspotTable, VardictError> {
    let mut table = CustomHotspotTable::default();
    for entry in raw_entries {
        match entry {
            RawHotspotEntry::Allele {
                chrom,
                mut pos1,
                mut ref_allele,
                mut alt_allele,
            } => {
                if let Some((fasta_path, fai_lens, fai_by_cid)) = fasta_ctx {
                    let resolved =
                        fai_lens
                            .get(&chrom)
                            .map(|&l| (chrom.as_str(), l))
                            .or_else(|| {
                                canonical_chrom_id(&chrom).and_then(|cid| {
                                    fai_by_cid.get(&cid).map(|(n, l)| (n.as_str(), *l))
                                })
                            });
                    if let Some((fasta_chr, chr_len)) = resolved {
                        let ref_end = u64::from(pos1)
                            .saturating_add(ref_allele.len() as u64)
                            .saturating_sub(1);
                        if ref_end > chr_len {
                            return Err(VardictError::Parse(format!(
                                "Hotspot allele {chrom}:{pos1} {ref_allele}>{alt_allele} extends past contig end ({chr_len})"
                            )));
                        }
                        let win_end = u32::try_from(ref_end).map_err(|_| {
                            VardictError::Parse(format!(
                                "Hotspot allele {chrom}:{pos1} end coordinate {ref_end} exceeds u32::MAX"
                            ))
                        })?;
                        let mut span = 64u32;
                        let mut win_start = upstream_window_start(pos1, span);
                        loop {
                            let win_bytes = fetch_subsequence(
                                fasta_path,
                                fasta_chr,
                                Pos1(win_start),
                                Pos1(win_end),
                            )?;
                            let ref_off = (pos1 - win_start) as usize;
                            let expected_slice = win_bytes
                                .get(ref_off..ref_off + ref_allele.len())
                                .unwrap_or(&[]);
                            if !expected_slice.eq_ignore_ascii_case(ref_allele.as_bytes()) {
                                return Err(VardictError::Parse(format!(
                                    "Hotspot allele {chrom}:{pos1} REF '{ref_allele}' mismatches reference FASTA '{}'",
                                    String::from_utf8_lossy(expected_slice)
                                )));
                            }
                            let (lp, lr, la) = left_align_cpra_with_window(
                                pos1,
                                ref_allele.as_bytes(),
                                alt_allele.as_bytes(),
                                win_start,
                                &win_bytes,
                            );
                            if lp > win_start || win_start == 1 {
                                pos1 = lp;
                                ref_allele = lr;
                                alt_allele = la;
                                break;
                            }
                            // Clipped by the window: double the span measured from `pos1` and
                            // re-align against more upstream reference until the real repeat
                            // boundary (or contig start) is hit.
                            span = span.saturating_mul(2);
                            win_start = upstream_window_start(pos1, span);
                        }
                    }
                }
                let item = CustomHotspotAllele {
                    pos: pos1,
                    ref_allele,
                    alt_allele,
                };
                if let Some(cid) = canonical_chrom_id(&chrom) {
                    table
                        .alleles_by_cid
                        .entry(cid)
                        .or_default()
                        .push(item.clone());
                }
                table.alleles_by_chr.entry(chrom).or_default().push(item);
            }
            RawHotspotEntry::Interval {
                chrom,
                start1,
                end1,
            } => {
                if let Some((_, fai_lens, fai_by_cid)) = fasta_ctx {
                    let resolved = fai_lens.get(&chrom).copied().or_else(|| {
                        canonical_chrom_id(&chrom)
                            .and_then(|cid| fai_by_cid.get(&cid).map(|(_, l)| *l))
                    });
                    if let Some(chr_len) = resolved {
                        if u64::from(end1) > chr_len {
                            return Err(VardictError::Parse(format!(
                                "Hotspot BED interval {chrom}:{}-{end1} extends past contig end ({chr_len})",
                                start1 - 1
                            )));
                        }
                    }
                }
                if let Some(cid) = canonical_chrom_id(&chrom) {
                    table
                        .intervals_by_cid
                        .entry(cid)
                        .or_default()
                        .push((start1, end1));
                }
                table
                    .intervals_by_chr
                    .entry(chrom)
                    .or_default()
                    .push((start1, end1));
            }
        }
    }
    table.finalize();
    Ok(table)
}

fn verify_builtin_fasta_refs(
    assembly: BuiltinAssembly,
    fasta_path: &Path,
    fai_by_cid: &HashMap<u8, (String, u64)>,
) -> Result<(), VardictError> {
    let table = hotspots_for(assembly);
    let mut checked = 0usize;
    let mut last_cid = 0u8;
    for entry in table {
        if entry.chrom == last_cid {
            continue;
        }
        let Some((chr_name, chr_len)) = fai_by_cid.get(&entry.chrom) else {
            continue;
        };
        let end = u64::from(entry.pos)
            .saturating_add(entry.ref_allele.len() as u64)
            .saturating_sub(1);
        if end > *chr_len {
            return Err(VardictError::Parse(format!(
                "--hotspot=builtin {assembly:?} allele {}:{}{} extends past contig length {chr_len}",
                chr_name, entry.pos, entry.ref_allele
            )));
        }
        let end_u32 = u32::try_from(end).map_err(|_| {
            VardictError::Parse(format!(
                "--hotspot=builtin {assembly:?} end coordinate {end} exceeds u32::MAX"
            ))
        })?;
        let seq = fetch_subsequence(fasta_path, chr_name, Pos1(entry.pos), Pos1(end_u32))?;
        if !seq.eq_ignore_ascii_case(entry.ref_allele.as_bytes()) {
            return Err(VardictError::Parse(format!(
                "--hotspot=builtin {assembly:?} FASTA REF mismatch at {}:{} (expected '{}', FASTA has '{}')",
                chr_name,
                entry.pos,
                entry.ref_allele,
                String::from_utf8_lossy(&seq)
            )));
        }
        last_cid = entry.chrom;
        checked += 1;
        if checked >= 8 {
            break;
        }
    }
    Ok(())
}

impl HotspotCatalog {
    #[inline]
    const fn builtin_lineage_mask(&self) -> u8 {
        match self {
            Self::Builtin(_) => LINEAGE_ALL_MASK,
            Self::BuiltinSolid(_) => LINEAGE_SOLID,
            Self::BuiltinHeme(_) => LINEAGE_HEME,
            Self::Custom(_) => 0,
        }
    }

    /// Load and validate [`HotspotCatalog`] against `config.reference` (`.fai` + FASTA `REF` verification).
    pub fn from_config(config: &Config) -> Result<Option<Self>, VardictError> {
        let Some(ref hs_cfg) = config.hotspot else {
            return Ok(None);
        };
        if config.reference.is_empty() {
            return Err(VardictError::Parse(
                "--hotspot requires a reference FASTA (-G)".to_string(),
            ));
        }
        let fasta_path = Path::new(&config.reference);
        let fai_path = resolve_fasta_fai_path(fasta_path);
        let fai_index = read_validated_fai_index(&fai_path)?;

        let mut fai_ordered: Vec<(&str, u64)> = Vec::with_capacity(fai_index.as_ref().len());
        let mut fai_lens: HashMap<String, u64> = HashMap::with_capacity(fai_index.as_ref().len());
        let mut fai_by_cid: HashMap<u8, (String, u64)> = HashMap::new();
        for rec in fai_index.as_ref() {
            let Ok(name_str) = std::str::from_utf8(rec.name()) else {
                continue;
            };
            let len = rec.length();
            fai_ordered.push((name_str, len));
            fai_lens.insert(name_str.to_string(), len);
            if let Some(cid) = canonical_chrom_id(name_str) {
                fai_by_cid
                    .entry(cid)
                    .or_insert_with(|| (name_str.to_string(), len));
            }
        }

        match &hs_cfg.source {
            HotspotSource::Builtin | HotspotSource::BuiltinSolid | HotspotSource::BuiltinHeme => {
                let assembly = detect_builtin_assembly_from_lengths(fai_ordered)?;
                verify_builtin_fasta_refs(assembly, fasta_path, &fai_by_cid)?;
                let cat = match &hs_cfg.source {
                    HotspotSource::BuiltinSolid => Self::BuiltinSolid(assembly),
                    HotspotSource::BuiltinHeme => Self::BuiltinHeme(assembly),
                    _ => Self::Builtin(assembly),
                };
                Ok(Some(cat))
            }
            HotspotSource::File(path) => {
                let file = File::open(path).map_err(|e| {
                    VardictError::Parse(format!(
                        "Failed to open --hotspot file '{}': {e}",
                        path.display()
                    ))
                })?;
                let mut buf_reader = BufReader::new(file);
                let mut magic = [0u8; 2];
                let n_peek = buf_reader.fill_buf().map_err(VardictError::Io)?;
                let is_gz = path.extension().is_some_and(|ext| {
                    ext.eq_ignore_ascii_case("gz") || ext.eq_ignore_ascii_case("bgz")
                }) || (n_peek.len() >= 2 && {
                    magic.copy_from_slice(n_peek.get(..2).unwrap_or(&[0, 0]));
                    magic == [0x1f, 0x8b]
                });
                let cap = MAX_HOTSPOT_BYTES.saturating_add(1);
                let raw_entries = if is_gz {
                    let gz = MultiGzDecoder::new(buf_reader).take(cap);
                    parse_raw_hotspot_lines(BufReader::new(gz), MAX_HOTSPOT_BYTES)?
                } else {
                    parse_raw_hotspot_lines(buf_reader.take(cap), MAX_HOTSPOT_BYTES)?
                };
                let table =
                    build_custom_table(raw_entries, Some((fasta_path, &fai_lens, &fai_by_cid)))?;
                Ok(Some(Self::Custom(table)))
            }
        }
    }

    /// Fast `O(log N)` zero-allocation check whether `pos1` lies within `HOTSPOT_WINDOW_SLACK_BP`
    /// of any hotspot entry on `chr` (used by `ToVarsBuilder` to retain low-AF / `VD=1` hotspot sites).
    #[inline]
    pub fn overlaps_position_window(&self, chr: &str, pos1: i32) -> bool {
        let Ok(pos_u) = u32::try_from(pos1) else {
            return false;
        };
        let lo = pos_u.saturating_sub(HOTSPOT_WINDOW_SLACK_BP);
        let hi = pos_u.saturating_add(HOTSPOT_WINDOW_SLACK_BP);
        match self {
            Self::Builtin(assembly)
            | Self::BuiltinSolid(assembly)
            | Self::BuiltinHeme(assembly) => {
                let lineage_mask = self.builtin_lineage_mask();
                let Some(cid) = canonical_chrom_id(chr) else {
                    return false;
                };
                let table = hotspots_for(*assembly);
                let idx = table.partition_point(|e| (e.chrom, e.pos) < (cid, lo));
                table
                    .get(idx..)
                    .unwrap_or(&[])
                    .iter()
                    .take_while(|e| e.chrom == cid && e.pos <= hi)
                    .any(|e| (e.source_mask & lineage_mask) != 0)
            }
            Self::Custom(custom) => {
                let check_alleles = |list: &[CustomHotspotAllele]| -> bool {
                    let idx = list.partition_point(|e| e.pos < lo);
                    list.get(idx).is_some_and(|e| e.pos <= hi)
                };
                let check_ivs = |ivs: &[(u32, u32)]| -> bool {
                    let idx = ivs.partition_point(|&(_, end1)| end1 < lo);
                    ivs.get(idx).is_some_and(|&(start1, _)| start1 <= hi)
                };
                if custom
                    .alleles_by_chr
                    .get(chr)
                    .is_some_and(|l| check_alleles(l))
                    || custom
                        .intervals_by_chr
                        .get(chr)
                        .is_some_and(|l| check_ivs(l))
                {
                    return true;
                }
                if let Some(cid) = canonical_chrom_id(chr) {
                    if custom
                        .alleles_by_cid
                        .get(&cid)
                        .is_some_and(|l| check_alleles(l))
                        || custom
                            .intervals_by_cid
                            .get(&cid)
                            .is_some_and(|l| check_ivs(l))
                    {
                        return true;
                    }
                }
                false
            }
        }
    }

    /// Leftmost hotspot position relevant to `chr` (allele position or interval start), if any.
    ///
    /// Used as the `floor` for full 5' left-alignment: a normalized CPRA can never sit left of
    /// it, so alignment need not double its window past this point. Deliberately ignores the
    /// lineage mask (a smaller floor only prunes less, never hides a match).
    fn leftmost_entry_pos(&self, chr: &str) -> Option<u32> {
        match self {
            Self::Builtin(assembly)
            | Self::BuiltinSolid(assembly)
            | Self::BuiltinHeme(assembly) => {
                let cid = canonical_chrom_id(chr)?;
                let table = hotspots_for(*assembly);
                let idx = table.partition_point(|e| e.chrom < cid);
                table.get(idx).filter(|e| e.chrom == cid).map(|e| e.pos)
            }
            Self::Custom(custom) => {
                let mut min_pos: Option<u32> = None;
                let mut consider = |p: Option<u32>| {
                    if let Some(p) = p {
                        min_pos = Some(min_pos.map_or(p, |m| m.min(p)));
                    }
                };
                let allele_min = |list: &[CustomHotspotAllele]| list.first().map(|e| e.pos);
                let interval_min = |ivs: &[(u32, u32)]| ivs.first().map(|&(start1, _)| start1);
                consider(custom.alleles_by_chr.get(chr).and_then(|l| allele_min(l)));
                consider(
                    custom
                        .intervals_by_chr
                        .get(chr)
                        .and_then(|l| interval_min(l)),
                );
                if let Some(cid) = canonical_chrom_id(chr) {
                    consider(custom.alleles_by_cid.get(&cid).and_then(|l| allele_min(l)));
                    consider(
                        custom
                            .intervals_by_cid
                            .get(&cid)
                            .and_then(|l| interval_min(l)),
                    );
                }
                min_pos
            }
        }
    }

    /// Exact `O(log N)` CPRA / locus-interval lookup for normalized `(chr, pos1, ref_allele, alt_allele)`.
    #[inline]
    pub fn matches_cpra(&self, chr: &str, pos1: i32, ref_allele: &str, alt_allele: &str) -> bool {
        let Ok(pos_u) = u32::try_from(pos1) else {
            return false;
        };
        if ref_allele.is_empty()
            || alt_allele.is_empty()
            || alt_allele == "."
            || ref_allele.eq_ignore_ascii_case(alt_allele)
            || alt_allele.starts_with('<')
        {
            return false;
        }
        let mut r_stack = [0u8; 32];
        let mut a_stack = [0u8; 32];
        let r_owned: Option<String>;
        let a_owned: Option<String>;
        let r_up: &str = if ref_allele.bytes().all(|b| b.is_ascii_uppercase()) {
            ref_allele
        } else if ref_allele.len() <= r_stack.len() && ref_allele.is_ascii() {
            for (dst, src) in r_stack.iter_mut().zip(ref_allele.bytes()) {
                *dst = src.to_ascii_uppercase();
            }
            std::str::from_utf8(r_stack.get(..ref_allele.len()).unwrap_or(&[]))
                .unwrap_or(ref_allele)
        } else {
            r_owned = Some(ref_allele.to_ascii_uppercase());
            r_owned.as_deref().unwrap_or(ref_allele)
        };
        let a_up: &str = if alt_allele.bytes().all(|b| b.is_ascii_uppercase()) {
            alt_allele
        } else if alt_allele.len() <= a_stack.len() && alt_allele.is_ascii() {
            for (dst, src) in a_stack.iter_mut().zip(alt_allele.bytes()) {
                *dst = src.to_ascii_uppercase();
            }
            std::str::from_utf8(a_stack.get(..alt_allele.len()).unwrap_or(&[]))
                .unwrap_or(alt_allele)
        } else {
            a_owned = Some(alt_allele.to_ascii_uppercase());
            a_owned.as_deref().unwrap_or(alt_allele)
        };

        match self {
            Self::Builtin(assembly)
            | Self::BuiltinSolid(assembly)
            | Self::BuiltinHeme(assembly) => {
                let lineage_mask = self.builtin_lineage_mask();
                let Some(cid) = canonical_chrom_id(chr) else {
                    return false;
                };
                lookup_builtin_by_id(*assembly, cid, pos_u, r_up, a_up)
                    .is_some_and(|e| (e.source_mask & lineage_mask) != 0)
            }
            Self::Custom(custom) => {
                let search_alleles = |list: &[CustomHotspotAllele]| -> bool {
                    list.binary_search_by(|e| {
                        e.pos
                            .cmp(&pos_u)
                            .then_with(|| e.ref_allele.as_str().cmp(r_up))
                            .then_with(|| e.alt_allele.as_str().cmp(a_up))
                    })
                    .is_ok()
                };
                let search_ivs = |ivs: &[(u32, u32)]| -> bool {
                    let idx = ivs.partition_point(|&(_, end1)| end1 < pos_u);
                    ivs.get(idx)
                        .is_some_and(|&(start1, end1)| start1 <= pos_u && pos_u <= end1)
                };
                if custom
                    .alleles_by_chr
                    .get(chr)
                    .is_some_and(|l| search_alleles(l))
                    || custom
                        .intervals_by_chr
                        .get(chr)
                        .is_some_and(|l| search_ivs(l))
                {
                    return true;
                }
                if let Some(cid) = canonical_chrom_id(chr) {
                    if custom
                        .alleles_by_cid
                        .get(&cid)
                        .is_some_and(|l| search_alleles(l))
                        || custom
                            .intervals_by_cid
                            .get(&cid)
                            .is_some_and(|l| search_ivs(l))
                    {
                        return true;
                    }
                }
                false
            }
        }
    }

    /// Match a [`Variant`] against the hotspot catalog, checking raw `(start_pos, ref_allele, var_allele)`
    /// first (`O(log N)`, `0` allocs) and falling back to full 5' left-alignment on multi-bp variants
    /// so pre-`Switch 35` variants and shifted representations inside repeats longer than the
    /// 64 bp window in `ToVarsBuilder` / `is_good_var` match cleanly.
    pub fn matches_variant(
        &self,
        chr: &str,
        variant: &Variant,
        reference: Option<&crate::reference::Reference>,
    ) -> bool {
        if variant.null_record
            || variant.ref_allele.is_empty()
            || variant.var_allele.is_empty()
            || variant.var_allele == "."
            || variant.ref_allele.eq_ignore_ascii_case(&variant.var_allele)
            || variant.var_allele.starts_with('<')
        {
            return false;
        }
        if self.matches_cpra(
            chr,
            variant.start_pos,
            &variant.ref_allele,
            &variant.var_allele,
        ) {
            return true;
        }
        if (variant.ref_allele.len() > 1 || variant.var_allele.len() > 1)
            && (reference.is_some() || self.overlaps_position_window(chr, variant.start_pos))
        {
            if let Ok(pos_u) = u32::try_from(variant.start_pos) {
                // Cheap distance pre-check: normalization can only move right by trimming a
                // shared prefix, at most `min(ref, alt) - 1` (equal-length MNVs and
                // unequal-length alleles alike), so with no entry within reach nothing can match.
                let lead_max = variant
                    .ref_allele
                    .len()
                    .min(variant.var_allele.len())
                    .saturating_sub(1);
                let max_lp = pos_u.saturating_add(u32::try_from(lead_max).unwrap_or(u32::MAX));
                let Some(floor) = self
                    .leftmost_entry_pos(chr)
                    .filter(|&floor| floor <= max_lp)
                else {
                    return false;
                };
                if let Some(r) = reference {
                    // Normalize fully against the real repeat boundary: a hotspot entry may sit
                    // at the far left of a repeat much longer than the 64 bp window. Doubling
                    // stops at `floor`, the leftmost entry, so far-away variants stay cheap.
                    if let Some((lp, lr, la)) = left_align_cpra_fully(
                        pos_u,
                        variant.ref_allele.as_bytes(),
                        variant.var_allele.as_bytes(),
                        floor,
                        |p| r.get_base(chr, p),
                    ) {
                        return i32::try_from(lp)
                            .is_ok_and(|lp_i32| self.matches_cpra(chr, lp_i32, &lr, &la));
                    }
                }
                // No reference (or it does not cover the upstream window): use `left_seq`.
                let left_b = variant.left_seq.as_bytes();
                let left_len_u32 = u32::try_from(left_b.len()).unwrap_or(u32::MAX);
                let w_start = pos_u.saturating_sub(left_len_u32);
                if w_start >= 1 {
                    let mut win = Vec::with_capacity(left_b.len() + variant.ref_allele.len());
                    win.extend_from_slice(left_b);
                    win.extend_from_slice(variant.ref_allele.as_bytes());
                    let (lp, lr, la) = left_align_cpra_with_window(
                        pos_u,
                        variant.ref_allele.as_bytes(),
                        variant.var_allele.as_bytes(),
                        w_start,
                        &win,
                    );
                    return i32::try_from(lp)
                        .is_ok_and(|lp_i32| self.matches_cpra(chr, lp_i32, &lr, &la));
                }
            }
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hotspot_builtin::{chrom_id_to_b37, chrom_id_to_ucsc};
    use std::io::Write as _;

    /// Real-data provenance: canonical human contig lengths from `GRCh38.d1.vd1.fa.fai` and
    /// `human_g1k_v37.fasta.fai` (`hotspot_builtin.rs`) vs mouse `mm10` (`GRCm38` `chr1 = 195,471,971`)
    /// and `< 13`-contig truncated `.fai` slices, plus `tp53_r248q` FASTA slice from
    /// `fixtures/v120/v120_real_loci.tsv.gz`.
    #[test]
    fn task31_fai_assembly_autodetect_and_custom_formats() {
        // 1. Full 25-contig GRCh38 (chr-prefixed) & 13-contig subset -> Grch38
        let grch38_full: Vec<(String, u64)> = GRCH38_CONTIG_LENGTHS
            .iter()
            .map(|&(cid, len)| (chrom_id_to_ucsc(cid).unwrap().to_string(), u64::from(len)))
            .collect();
        assert_eq!(
            detect_builtin_assembly_from_lengths(grch38_full.iter().map(|(k, v)| (k.as_str(), *v)))
                .unwrap(),
            BuiltinAssembly::Grch38
        );
        assert_eq!(
            detect_builtin_assembly_from_lengths(
                grch38_full.iter().take(13).map(|(k, v)| (k.as_str(), *v))
            )
            .unwrap(),
            BuiltinAssembly::Grch38
        );

        // 2. Full 25-contig GRCh37 (bare b37 names) -> Grch37
        let grch37_full: Vec<(String, u64)> = GRCH37_CONTIG_LENGTHS
            .iter()
            .map(|&(cid, len)| (chrom_id_to_b37(cid).unwrap().to_string(), u64::from(len)))
            .collect();
        assert_eq!(
            detect_builtin_assembly_from_lengths(grch37_full.iter().map(|(k, v)| (k.as_str(), *v)))
                .unwrap(),
            BuiltinAssembly::Grch37
        );

        // 3. Truncated `< 13`-contig `.fai` (12 contigs) -> Err(Parse)
        assert!(detect_builtin_assembly_from_lengths(
            grch38_full.iter().take(12).map(|(k, v)| (k.as_str(), *v))
        )
        .is_err());

        // 4. Mouse `mm10` (`chr1 = 195_471_971`, `chr2 = 182_113_224`, ...) -> Err(Parse)
        let mm10 = [("chr1", 195_471_971u64), ("chr2", 182_113_224u64)];
        assert!(detect_builtin_assembly_from_lengths(mm10).is_err());

        // 5. Conflicting GRCh38 + GRCh37 lengths -> Err(Parse)
        let mut chimeric = grch38_full[..13].to_vec();
        chimeric.push(("chr14".to_string(), 107_349_540)); // GRCh37 chr14
        assert!(detect_builtin_assembly_from_lengths(
            chimeric.iter().map(|(k, v)| (k.as_str(), *v))
        )
        .is_err());

        // 6. `parse_hotspot_spec` & `Policy B` `effective_min_vd`
        let hs_def = parse_hotspot_spec("builtin").unwrap().unwrap();
        assert_eq!(hs_def.min_af, 0.0005);
        assert_eq!(hs_def.effective_min_vd(0), 2);
        assert_eq!(hs_def.effective_min_vd(1), 1);
        assert_eq!(hs_def.effective_min_vd(5), 1);
        assert!(parse_hotspot_spec("off").unwrap().is_none());
        let hs_ovr = parse_hotspot_spec("builtin:0.001:3").unwrap().unwrap();
        assert_eq!((hs_ovr.min_af, hs_ovr.effective_min_vd(1)), (0.001, 3));
        assert!(parse_hotspot_spec("builtin:0:1").is_err());
        assert!(parse_hotspot_spec("builtin:0.01:0").is_err());

        // Issue #198: `builtin-solid` and `builtin-heme` spec parsing & lineage catalog partitioning
        let hs_solid = parse_hotspot_spec("builtin-solid").unwrap().unwrap();
        assert_eq!(hs_solid, HotspotConfig::builtin_solid());
        let hs_heme = parse_hotspot_spec("builtin-heme").unwrap().unwrap();
        assert_eq!(hs_heme, HotspotConfig::builtin_heme());
        let hs_solid_ovr = parse_hotspot_spec("builtin-solid:0.001:2")
            .unwrap()
            .unwrap();
        assert_eq!(
            hs_solid_ovr,
            HotspotConfig {
                source: HotspotSource::BuiltinSolid,
                min_af: 0.001,
                min_vd_override: Some(2),
            }
        );
        let hs_heme_ovr = parse_hotspot_spec("BUILTIN-HEME:0.002:3").unwrap().unwrap();
        assert_eq!(
            hs_heme_ovr,
            HotspotConfig {
                source: HotspotSource::BuiltinHeme,
                min_af: 0.002,
                min_vd_override: Some(3),
            }
        );
        for bad_lin in [
            "builtin-solid:0.001",
            "builtin-heme:0.001",
            "builtin-solid:bad:1",
            "builtin-heme:0.01:0",
            "builtin-solid:0.001:2:9",
        ] {
            assert!(
                parse_hotspot_spec(bad_lin).is_err(),
                "expected Err on {bad_lin}"
            );
        }

        for (asm, solid_only, heme_only, shared, mixed_solid_windows) in [
            (
                BuiltinAssembly::Grch38,
                &[
                    ("chr7", 55_191_822i32, "T", "G"),
                    ("chr3", 179_234_297, "A", "G"),
                    ("chr17", 39_724_728, "A", "AGCATACGTGATG"),
                ][..],
                &[
                    ("chr2", 25_234_373i32, "C", "T"),
                    ("chr9", 5_073_770, "G", "T"),
                    ("chr20", 32_434_638, "A", "AG"),
                    ("chr2", 197_402_110, "T", "C"),
                    ("chr9", 130_872_896, "C", "T"),
                    ("chr18", 63_318_365, "C", "A"),
                    ("chr5", 150_054_082, "T", "A"),
                    ("chr19", 17_837_200, "G", "A"),
                    ("chr19", 17_838_329, "C", "A"),
                ][..],
                &[
                    ("chr17", 7_674_220i32, "C", "T"),
                    ("chr12", 25_245_350, "C", "T"),
                    ("chr7", 140_753_336, "A", "T"),
                    ("chr1", 64_846_664, "C", "A"),
                ][..],
                &[("chr7", 140_753_308i32), ("chr4", 54_728_014)][..],
            ),
            (
                BuiltinAssembly::Grch37,
                &[
                    ("7", 55_259_515i32, "T", "G"),
                    ("3", 178_952_085, "A", "G"),
                    ("17", 37_880_981, "A", "AGCATACGTGATG"),
                ][..],
                &[
                    ("2", 25_457_242i32, "C", "T"),
                    ("9", 5_073_770, "G", "T"),
                    ("20", 31_022_441, "A", "AG"),
                    ("2", 198_266_834, "T", "C"),
                    ("9", 133_748_283, "C", "T"),
                    ("18", 60_985_598, "C", "A"),
                    ("5", 149_433_645, "T", "A"),
                    ("19", 17_948_009, "G", "A"),
                    ("19", 17_949_138, "C", "A"),
                ][..],
                &[
                    ("17", 7_577_538i32, "C", "T"),
                    ("12", 25_398_284, "C", "T"),
                    ("7", 140_453_136, "A", "T"),
                    ("1", 65_312_347, "C", "A"),
                ][..],
                &[("7", 140_453_108i32), ("4", 55_594_180)][..],
            ),
        ] {
            let cat_all = HotspotCatalog::Builtin(asm);
            let cat_solid = HotspotCatalog::BuiltinSolid(asm);
            let cat_heme = HotspotCatalog::BuiltinHeme(asm);
            for &(ch, pos, r, a) in solid_only {
                assert!(cat_all.matches_cpra(ch, pos, r, a));
                assert!(cat_solid.matches_cpra(ch, pos, r, a));
                assert!(cat_solid.overlaps_position_window(ch, pos));
                assert!(!cat_heme.matches_cpra(ch, pos, r, a));
                assert!(!cat_heme.overlaps_position_window(ch, pos));
            }
            for &(ch, pos, r, a) in heme_only {
                assert!(cat_all.matches_cpra(ch, pos, r, a));
                assert!(!cat_solid.matches_cpra(ch, pos, r, a));
                assert!(!cat_solid.overlaps_position_window(ch, pos));
                assert!(cat_heme.matches_cpra(ch, pos, r, a));
                assert!(cat_heme.overlaps_position_window(ch, pos));
                let cid = crate::hotspot_builtin::canonical_chrom_id(ch).unwrap();
                let mask = crate::hotspot_builtin::lookup_builtin_by_id(
                    asm,
                    cid,
                    u32::try_from(pos).unwrap(),
                    r,
                    a,
                )
                .unwrap()
                .source_mask;
                assert_eq!(
                    mask & crate::hotspot_builtin::LINEAGE_ALL_MASK,
                    crate::hotspot_builtin::LINEAGE_HEME,
                    "expected heme-only 0x80 lineage bits on {ch}:{pos} {r}>{a}, got {mask:#x}"
                );
            }
            for &(ch, pos, r, a) in shared {
                assert!(cat_all.matches_cpra(ch, pos, r, a));
                assert!(cat_solid.matches_cpra(ch, pos, r, a));
                assert!(cat_heme.matches_cpra(ch, pos, r, a));
                let cid = crate::hotspot_builtin::canonical_chrom_id(ch).unwrap();
                let mask = crate::hotspot_builtin::lookup_builtin_by_id(
                    asm,
                    cid,
                    u32::try_from(pos).unwrap(),
                    r,
                    a,
                )
                .unwrap()
                .source_mask;
                assert_eq!(
                    mask & crate::hotspot_builtin::LINEAGE_ALL_MASK,
                    crate::hotspot_builtin::LINEAGE_ALL_MASK,
                    "expected shared 0xC0 lineage bits on {ch}:{pos} {r}>{a}, got {mask:#x}"
                );
            }
            // Mixed-lineage `±36 bp` windows where a heme-only CHIP allele (`0xA0`) precedes a
            // shared solid+heme allele (`0xC2`/`0xC4`) inside `[pos - 36, pos + 36]`:
            for &(ch, pos) in mixed_solid_windows {
                assert!(
                    cat_solid.overlaps_position_window(ch, pos),
                    "mixed-lineage window must find solid-matching entry past leading heme-only allele at {ch}:{pos}"
                );
                assert!(cat_heme.overlaps_position_window(ch, pos));
            }
        }

        // 7. Custom VCF.GZ, TSV, and BED parsing + FASTA `REF` verification on real `tp53_r248q` FASTA
        let gz_path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/v120/v120_real_loci.tsv.gz");
        let gz = flate2::read::GzDecoder::new(File::open(&gz_path).unwrap());
        let mut tp53_seq = String::new();
        for line in BufReader::new(gz).lines().map_while(Result::ok) {
            if let Some(rest) = line.strip_prefix("REF\ttp53_r248q\t") {
                tp53_seq = rest.split('\t').nth(3).unwrap().to_string();
                break;
            }
        }
        assert!(!tp53_seq.is_empty());
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("tp53.fa");
        let fai_path = dir.path().join("tp53.fa.fai");
        std::fs::write(&fa_path, format!(">chr17\n{tp53_seq}\n")).unwrap();
        std::fs::write(
            &fai_path,
            format!(
                "chr17\t{}\t7\t{}\t{}\n",
                tp53_seq.len(),
                tp53_seq.len(),
                tp53_seq.len() + 1
            ),
        )
        .unwrap();

        let ref_b10 = tp53_seq.as_bytes()[9] as char;
        let alt_b10 = if ref_b10 == 'C' { 'T' } else { 'C' };
        let vcf_gz_path = dir.path().join("hs.vcf.gz");
        {
            let mut enc = flate2::write::GzEncoder::new(
                File::create(&vcf_gz_path).unwrap(),
                flate2::Compression::default(),
            );
            writeln!(
                enc,
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr17\t10\t.\t{ref_b10}\t{alt_b10}\t.\tPASS\t."
            )
            .unwrap();
            enc.finish().unwrap();
        }
        let cfg_ok = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            hotspot: Some(HotspotConfig {
                source: HotspotSource::File(vcf_gz_path),
                min_af: 0.0005,
                min_vd_override: None,
            }),
            ..Config::default()
        };
        let cat = HotspotCatalog::from_config(&cfg_ok).unwrap().unwrap();
        assert!(cat.matches_cpra("chr17", 10, &ref_b10.to_string(), &alt_b10.to_string()));
        assert!(!cat.matches_cpra("chr17", 10, &ref_b10.to_string(), "A") || alt_b10 == 'A');

        // Wrong FASTA REF in custom TSV must fail fast!
        let bad_tsv = dir.path().join("bad.tsv");
        let wrong_ref = if ref_b10 == 'G' { 'A' } else { 'G' };
        std::fs::write(&bad_tsv, format!("chr17\t10\t{wrong_ref}\tT\n")).unwrap();
        let cfg_bad = Config {
            reference: fa_path.to_string_lossy().into_owned(),
            hotspot: Some(HotspotConfig {
                source: HotspotSource::File(bad_tsv),
                min_af: 0.0005,
                min_vd_override: None,
            }),
            ..Config::default()
        };
        assert!(HotspotCatalog::from_config(&cfg_bad).is_err());

        // BED (3-col locus & 5-col allele) roundtrip
        let bed_bytes = format!("chr17\t9\t10\t{ref_b10}\t{alt_b10}\nchr17\t20\t25\tTP53_CODON\n");
        let parsed_bed = parse_hotspot_bytes(bed_bytes.as_bytes()).unwrap();
        let cat_bed = HotspotCatalog::Custom(parsed_bed);
        assert!(cat_bed.matches_cpra("chr17", 10, &ref_b10.to_string(), &alt_b10.to_string()));
        assert!(cat_bed.matches_cpra("chr17", 21, "A", "G"));
        assert!(!cat_bed.matches_cpra("chr17", 30, "A", "G"));
    }

    #[test]
    fn pr3_fixes_bed8_cross_prefix_fai_gz_cap_and_case_insensitive_ref_alt() {
        // HIGH #2: Headerless >= 8-col allele BED and locus BED8 with ACGT gene name (`CAT`)
        // must keep 0-based `start0 -> start0 + 1` coordinates instead of misparsing as 1-based VCF.
        let bed8_txt = concat!(
            "chr17\t7674219\t7674220\tC\tT\t+\t7674219\t7674220\n",
            "chr11\t34460400\t34460410\tCAT\t0\t+\t34460400\t34460410\n",
        );
        let cat_bed8 = HotspotCatalog::Custom(parse_hotspot_bytes(bed8_txt.as_bytes()).unwrap());
        assert!(
            cat_bed8.matches_cpra("chr17", 7_674_220, "C", "T"),
            "headerless 8-col allele BED must map start0=7674219 to pos1=7674220"
        );
        assert!(
            !cat_bed8.matches_cpra("chr17", 7_674_219, "C", "T"),
            "headerless 8-col allele BED must NOT treat start0=7674219 as 1-based VCF POS"
        );
        assert!(
            cat_bed8.matches_cpra("chr11", 34_460_401, "G", "A")
                && !cat_bed8.matches_cpra("chr11", 34_460_400, "G", "A"),
            "headerless BED8 with gene symbol CAT must parse as 0-based locus interval [34460401, 34460410]"
        );

        // MED #10: Case-insensitive `ref_allele == alt_allele` rejection on locus intervals
        assert!(
            !cat_bed8.matches_cpra("chr11", 34_460_405, "a", "A")
                && !cat_bed8.matches_cpra("chr11", 34_460_405, "C", "c"),
            "matches_cpra must reject case-differing identical alleles ('a' vs 'A') on locus intervals"
        );
        let mut nonvar = Variant::new();
        nonvar.start_pos = 34_460_405;
        nonvar.end_pos = 34_460_405;
        nonvar.ref_allele = "a".to_string();
        nonvar.var_allele = "A".to_string();
        assert!(
            !cat_bed8.matches_variant("chr11", &nonvar, None),
            "matches_variant must reject case-differing identical alleles ('a' vs 'A')"
        );

        // HIGH #3: Cross-prefix `chr17` hotspot file against bare `17` FASTA must enforce FASTA REF
        // check, contig-end bounds, and 5' left-alignment!
        let dir = tempfile::tempdir().unwrap();
        let b37_fa = dir.path().join("b37_17.fa");
        let b37_fai = dir.path().join("b37_17.fa.fai");
        let seq17 = "ACGTACGTACAAAAAAAAAATGCATGCATG"; // len = 30; homopolymer A x 10 at 11..=20
        std::fs::write(&b37_fa, format!(">17\n{seq17}\n")).unwrap();
        std::fs::write(
            &b37_fai,
            format!(
                "17\t{}\t4\t{}\t{}\n",
                seq17.len(),
                seq17.len(),
                seq17.len() + 1
            ),
        )
        .unwrap();

        let wrong_ref_chr17 = dir.path().join("wrong_chr17.tsv");
        std::fs::write(&wrong_ref_chr17, "chr17\t15\tG\tT\n").unwrap();
        let cfg_wrong_cross = Config {
            reference: b37_fa.to_string_lossy().into_owned(),
            hotspot: Some(HotspotConfig {
                source: HotspotSource::File(wrong_ref_chr17),
                min_af: 0.0005,
                min_vd_override: None,
            }),
            ..Config::default()
        };
        assert!(
            HotspotCatalog::from_config(&cfg_wrong_cross).is_err(),
            "cross-prefix chr17 hotspot on bare 17 FASTA must fail REF check when REF mismatches"
        );

        let past_end_chr17 = dir.path().join("past_end_chr17.bed");
        std::fs::write(&past_end_chr17, "chr17\t25\t40\tTP53\n").unwrap();
        let cfg_past_end = Config {
            reference: b37_fa.to_string_lossy().into_owned(),
            hotspot: Some(HotspotConfig {
                source: HotspotSource::File(past_end_chr17),
                min_af: 0.0005,
                min_vd_override: None,
            }),
            ..Config::default()
        };
        assert!(
            HotspotCatalog::from_config(&cfg_past_end).is_err(),
            "cross-prefix chr17 BED interval extending past bare 17 contig end must fail fast"
        );

        // Right-aligned 1-bp deletion at chr17:19 `AA -> A` on homopolymer 11..=20 must 5' left-align
        // against bare `17` FASTA to `10:CA -> C`!
        let right_indel_chr17 = dir.path().join("right_indel_chr17.tsv");
        std::fs::write(&right_indel_chr17, "chr17\t19\tAA\tA\n").unwrap();
        let cfg_la_cross = Config {
            reference: b37_fa.to_string_lossy().into_owned(),
            hotspot: Some(HotspotConfig {
                source: HotspotSource::File(right_indel_chr17),
                min_af: 0.0005,
                min_vd_override: None,
            }),
            ..Config::default()
        };
        let cat_la = HotspotCatalog::from_config(&cfg_la_cross).unwrap().unwrap();
        assert!(
            cat_la.matches_cpra("17", 10, "CA", "C") && cat_la.matches_cpra("chr17", 10, "CA", "C"),
            "right-aligned chr17 indel must 5' left-align against bare 17 FASTA to pos 10 CA>C"
        );

        // HIGH #4: Overflowing gzipped `\n` / `#` stream must return `VardictError::Parse`
        let mut gz_bomb = Vec::new();
        {
            let mut enc = flate2::write::GzEncoder::new(&mut gz_bomb, flate2::Compression::fast());
            let chunk = b"#\n\n".repeat(4096);
            for _ in 0..70 {
                enc.write_all(&chunk).unwrap(); // 70 * 8,192 = 573,440 lines
            }
            enc.finish().unwrap();
        }
        assert!(
            matches!(parse_hotspot_bytes(&gz_bomb), Err(VardictError::Parse(_))),
            "overflowing gzipped comment/blank hotspot stream must return VardictError::Parse"
        );
        // Byte-cap overflow via `.take(max_bytes + 1)` on gzipped `#` comment stream
        assert!(
            matches!(
                parse_hotspot_bytes_with_limit(&gz_bomb, 1024),
                Err(VardictError::Parse(_))
            ),
            "exceeding max_bytes on MultiGzDecoder must return VardictError::Parse"
        );
    }

    /// Real GRCh38 `chr20:13675100-13675400` window (`GRCh38_GIABv3.fasta`) around the HG002
    /// `chr20` repeat indel `chr20:13675223 GAGAA>G` (`HG002.chr20.bam`): a `GAA` tandem repeat
    /// whose equivalent right-shifted representation is `chr20:13675295 AAGAG>G` (72 bp apart).
    const HG002_CHR20_GAA_WINDOW_START: u32 = 13_675_100;
    const HG002_CHR20_GAA_WINDOW: &str = "GTGAGCAAAGACCGCACCACTGCACTCCAGCCTGGGCGACAAGAGCAAAATTCCATCTCGGAAAAAAAAAAAAAGAAAAAGAAAAGAAAGGAAGACAGAGAGAGAAAGACAGAAGGAAGGAAGGAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAAAGAGAAAGAAAGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAGGAAAGAAAGAAAGAGAAAGAAAGAAAGAAA";

    fn hg002_chr20_gaa_reference() -> crate::reference::Reference {
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr20".to_string(),
                sequence_start: HG002_CHR20_GAA_WINDOW_START,
                sequence_end: HG002_CHR20_GAA_WINDOW_START
                    + u32::try_from(HG002_CHR20_GAA_WINDOW.len()).unwrap()
                    - 1,
            });
        reference
            .region_sequences
            .push(HG002_CHR20_GAA_WINDOW.as_bytes().to_vec());
        reference.reference_sequences.insert(
            "chr20".to_string(),
            HG002_CHR20_GAA_WINDOW.as_bytes().to_vec(),
        );
        reference
    }

    fn variant_at(pos1: i32, ref_a: &str, alt: &str) -> Variant {
        let mut v = Variant::new();
        v.start_pos = pos1;
        v.end_pos = pos1 + i32::try_from(ref_a.len()).unwrap() - 1;
        v.ref_allele = ref_a.to_string();
        v.var_allele = alt.to_string();
        v
    }

    /// Finding 21: in a repeat longer than the 64 bp left-alignment window, the two equivalent
    /// representations of one HG002 `chr20` indel must normalize to the same hotspot CPRA.
    #[test]
    fn hotspot_indel_in_long_repeat_matches_shifted_representation() {
        let cat =
            HotspotCatalog::Custom(parse_hotspot_bytes(b"chr20\t13675223\tGAGAA\tG\n").unwrap());
        let reference = hg002_chr20_gaa_reference();
        assert!(
            cat.matches_variant(
                "chr20",
                &variant_at(13_675_295, "AAGAG", "G"),
                Some(&reference)
            ),
            "right-shifted GAA repeat indel must 5' left-align to the catalog's 13675223 GAGAA>G"
        );
        assert!(
            cat.matches_variant(
                "chr20",
                &variant_at(13_675_223, "GAGAA", "G"),
                Some(&reference)
            ),
            "the left-normalized representation must keep matching"
        );
    }

    /// MNV prefix trimming can move the normalized position right, so the distance
    /// pre-check must still allow an entry up to `pos + min(ref, alt) - 1`.
    #[test]
    fn mnv_matches_entry_after_prefix_trim_to_the_right() {
        let cat = HotspotCatalog::Custom(parse_hotspot_bytes(b"chr1\t101\tC\tG\n").unwrap());
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr1".to_string(),
                sequence_start: 1,
                sequence_end: 200,
            });
        reference.region_sequences.push(vec![b'A'; 200]);
        reference
            .reference_sequences
            .insert("chr1".to_string(), vec![b'A'; 200]);
        assert!(
            cat.matches_variant("chr1", &variant_at(100, "AC", "AG"), Some(&reference)),
            "MNV AC>AG at 100 trims to C>G at 101 and must match the catalog entry there"
        );
    }

    /// Unequal-length alleles also move right when a shared prefix is trimmed, so the
    /// distance pre-check must allow that displacement too.
    #[test]
    fn indel_matches_entry_after_prefix_trim_to_the_right() {
        let cat =
            HotspotCatalog::Custom(parse_hotspot_bytes(b"chr20\t13675223\tGAGAA\tG\n").unwrap());
        let reference = hg002_chr20_gaa_reference();
        assert!(
            cat.matches_variant(
                "chr20",
                &variant_at(13_675_222, "GGAGAA", "GG"),
                Some(&reference)
            ),
            "GGAGAA>GG at 13675222 trims to GAGAA>G at 13675223 and must match the catalog entry"
        );
    }

    /// The upstream retry window doubles the span measured from `pos1`; halving the
    /// absolute start instead would fetch half the chromosome at a large position.
    #[test]
    fn upstream_retry_window_doubles_span_from_pos() {
        let pos1 = 13_675_295;
        assert_eq!(upstream_window_start(pos1, 64), 13_675_231);
        assert_eq!(upstream_window_start(pos1, 128), 13_675_167);
    }

    /// Finding 22: a headerless VCF row with a numeric ID must not be parsed as BED.
    #[test]
    fn headerless_vcf_row_with_numeric_id_is_vcf_not_bed() {
        let cat = HotspotCatalog::Custom(
            parse_hotspot_bytes(b"chr17\t7674220\t123\tC\tT\t60\tPASS\t.\n").unwrap(),
        );
        assert!(
            cat.matches_cpra("chr17", 7_674_220, "C", "T"),
            "numeric-ID headerless VCF row must parse at 1-based POS 7674220 C>T"
        );
        assert!(!cat.matches_cpra("chr17", 7_674_221, "C", "T"));
    }

    /// Finding 24: the optional unprefixed header is skipped on the first data line, even after
    /// leading `#` comments.
    #[test]
    fn unprefixed_header_after_comment_is_skipped() {
        assert!(parse_hotspot_bytes(b"# c\nchrom\tstart\tend\nchr1\t100\t200\n").is_ok());
        assert!(parse_hotspot_bytes(b"# c\nCHROM\tPOS\tREF\tALT\nchr1\t100\tA\tT\n").is_ok());
    }
}
