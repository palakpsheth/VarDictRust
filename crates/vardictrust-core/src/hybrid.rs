//! Native multi-platform / hybrid calling support (`Issue #261`, `Switch #66`).
//!
//! Provides:
//! - Canonical [`PlatformTag`] / [`PlatformClass`] classification for sequencing platforms
//!   (`ilmn`, `aviti`, `bgiseq`, `ion`, `ultima`, `hifi`, `ont`, `rna`).
//! - Colon-safe `tag=path` BAM/CRAM specification parsing ([`parse_tagged_bam_spec`]),
//!   preserving `AR-17` paths containing literal colons.
//! - `@RG PL:` + `@PG` header auto-detection ([`detect_platform_from_header`]), including
//!   mixed-`@RG` intra-BAM lookup maps keyed by read group ID.
//! - Resolved [`HybridPlan`] (active strictly under `CompatProfile::hybrid_multi_platform`).
//! - Per-platform `(VD, DP, alt_mq_sum, site_mq_sum)` accumulation ([`PlatformCounts`]) and
//!   `INFO/PLAT_SUP` / `INFO/PLAT_VAF` formatting.
//! - SNV/indel + RNA-Seq + SV platform arbitration ([`evaluate_hybrid_arbitration`]).

use std::path::Path;
use std::sync::Arc;

use rustc_hash::FxHashMap;

use crate::config::Config;
use crate::types::round_half_even_compat;

/// Total number of distinct [`PlatformTag`] variants (`0..PLATFORM_TAG_COUNT`).
pub const PLATFORM_TAG_COUNT: usize = 8;

/// Sequencing platform / assay modality tag for native multi-platform calling (`Switch #66`).
#[repr(u8)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PlatformTag {
    /// Illumina short-read DNA (`PL:ILLUMINA`).
    Ilmn = 0,
    /// Element Biosciences AVITI short-read DNA (`PL:AVITI` / `ELEMENT`).
    Aviti = 1,
    /// BGI/MGI/Complete Genomics DNBSEQ short-read DNA (`PL:COMPLETE` / `DNBSEQ` / `BGI`).
    Bgiseq = 2,
    /// Ion Torrent short-read DNA (`PL:IONTORRENT`).
    Ion = 3,
    /// Ultima Genomics UG100 flow-based single-end DNA (`PL:ULTIMA`).
    Ultima = 4,
    /// PacBio HiFi CCS long-read DNA (`PL:PACBIO`).
    Hifi = 5,
    /// Oxford Nanopore long-read DNA (`PL:NANOPORE` / `ONT`).
    Ont = 6,
    /// Spliced RNA-Seq / transcriptome (`@PG` STAR/HISAT2/`minimap2 -x splice` or `rna=` override).
    Rna = 7,
}

/// Canonical ordered table of all [`PlatformTag`] variants.
pub const ALL_PLATFORM_TAGS: [PlatformTag; PLATFORM_TAG_COUNT] = [
    PlatformTag::Ilmn,
    PlatformTag::Aviti,
    PlatformTag::Bgiseq,
    PlatformTag::Ion,
    PlatformTag::Ultima,
    PlatformTag::Hifi,
    PlatformTag::Ont,
    PlatformTag::Rna,
];

/// Broad arbitration class grouping compatible sequencing chemistries.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PlatformClass {
    /// Short-read clonal DNA chemistries (`Ilmn`, `Aviti`, `Bgiseq`, `Ion`).
    ShortReadDna,
    /// Flow-based single-end DNA chemistry (`Ultima`).
    Ultima,
    /// High-accuracy long-read DNA (`Hifi`).
    Hifi,
    /// Single-molecule nanopore long-read DNA (`Ont`).
    Ont,
    /// Transcriptome / RNA-Seq (`Rna`).
    Rna,
}

impl PlatformTag {
    /// Canonical lowercase CLI / VCF token.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Ilmn => "ilmn",
            Self::Aviti => "aviti",
            Self::Bgiseq => "bgiseq",
            Self::Ion => "ion",
            Self::Ultima => "ultima",
            Self::Hifi => "hifi",
            Self::Ont => "ont",
            Self::Rna => "rna",
        }
    }

    /// Array index in `[0, PLATFORM_TAG_COUNT)`.
    #[inline]
    pub const fn idx(self) -> usize {
        self as usize
    }

    /// Broad arbitration class for this platform tag.
    #[inline]
    pub const fn class(self) -> PlatformClass {
        match self {
            Self::Ilmn | Self::Aviti | Self::Bgiseq | Self::Ion => PlatformClass::ShortReadDna,
            Self::Ultima => PlatformClass::Ultima,
            Self::Hifi => PlatformClass::Hifi,
            Self::Ont => PlatformClass::Ont,
            Self::Rna => PlatformClass::Rna,
        }
    }

    /// True for short-read DNA platforms (`Ilmn`, `Aviti`, `Bgiseq`, `Ion`).
    #[inline]
    pub const fn is_short_read_dna(self) -> bool {
        matches!(self.class(), PlatformClass::ShortReadDna)
    }

    /// True for long-read DNA platforms (`Hifi`, `Ont`).
    #[inline]
    pub const fn is_long_read(self) -> bool {
        matches!(self, Self::Hifi | Self::Ont)
    }

    /// True for any genomic DNA platform (everything except [`Self::Rna`]).
    #[inline]
    pub const fn is_dna(self) -> bool {
        !matches!(self, Self::Rna)
    }

    /// True for transcriptome / RNA-Seq inputs.
    #[inline]
    pub const fn is_rna(self) -> bool {
        matches!(self, Self::Rna)
    }
}

/// Parse an explicit CLI platform token or `@RG PL:` value (case-insensitive).
pub fn parse_platform_tag(raw: &str) -> Option<PlatformTag> {
    let norm = raw.trim().to_ascii_lowercase();
    match norm.as_str() {
        "ilmn" | "illumina" | "sr" | "short" | "shortread" => Some(PlatformTag::Ilmn),
        "aviti" | "element" => Some(PlatformTag::Aviti),
        "bgiseq" | "bgi" | "mgi" | "dnbseq" | "complete" => Some(PlatformTag::Bgiseq),
        "ion" | "iontorrent" | "pgm" => Some(PlatformTag::Ion),
        "ultima" | "ug" | "ug100" => Some(PlatformTag::Ultima),
        "hifi" | "pacbio" | "pb" | "ccs" | "revio" => Some(PlatformTag::Hifi),
        "ont" | "nanopore" | "oxford_nanopore" | "oxford-nanopore" | "promethion" | "minion"
        | "gridion" | "dorado" | "guppy" => Some(PlatformTag::Ont),
        "rna" | "rnaseq" | "rna-seq" | "mrna" | "cdna" | "transcriptome" => Some(PlatformTag::Rna),
        _ => None,
    }
}

/// One parsed BAM/CRAM entry from a colon-delimited `-b` spec or repeatable `--input`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TaggedBamPath {
    /// Explicit `tag=` override supplied by the user, if any.
    pub tag: Option<PlatformTag>,
    /// Filesystem path to the BAM or CRAM file (with any recognized `tag=` prefix removed).
    pub path: String,
}

#[inline]
fn has_bam_or_cram_extension_ci(seg: &str) -> bool {
    Path::new(seg)
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("bam") || e.eq_ignore_ascii_case("cram"))
}

#[inline]
fn split_known_tag_prefix(seg: &str) -> Option<(PlatformTag, &str)> {
    if Path::new(seg).exists() {
        return None;
    }
    let (prefix, rest) = seg.split_once('=')?;
    if rest.is_empty() {
        return None;
    }
    let tag = parse_platform_tag(prefix)?;
    Some((tag, rest))
}

#[inline]
fn keep_unsplit_colon_path(spec: &str, raw_parts: &[&str]) -> bool {
    if Path::new(spec).exists() {
        return true;
    }
    if raw_parts.iter().any(|s| s.is_empty()) {
        return false;
    }
    let left_len = raw_parts.len().saturating_sub(1);
    let Some(left_parts) = raw_parts.get(..left_len) else {
        return false;
    };
    !left_parts.is_empty()
        && left_parts.iter().all(|seg| {
            let candidate = split_known_tag_prefix(seg).map_or(*seg, |(_, p)| p);
            !has_bam_or_cram_extension_ci(candidate) && !Path::new(candidate).exists()
        })
}

/// Parse one single `--input` value into a [`TaggedBamPath`] without splitting on `:`.
///
/// Preserves literal colons inside single-file paths (`AR-17`). Rejects empty paths after a
/// recognized `tag=` prefix (e.g. `ilmn=`) and rejects unknown ASCII identifier tags
/// (e.g. `illm=a.bam`) when the raw string does not exist as a literal file on disk.
pub fn parse_single_tagged_input(raw: &str) -> Result<TaggedBamPath, crate::types::VardictError> {
    let s = raw.trim();
    if s.is_empty() {
        return Err(crate::types::VardictError::Parse(
            "Invalid --input: empty path".to_string(),
        ));
    }
    if Path::new(s).exists() {
        return Ok(TaggedBamPath {
            tag: None,
            path: s.to_string(),
        });
    }
    if let Some((prefix, rest)) = s.split_once('=') {
        if let Some(tag) = parse_platform_tag(prefix) {
            let r = rest.trim();
            if r.is_empty() {
                return Err(crate::types::VardictError::Parse(format!(
                    "Invalid --input '{s}': missing path after platform tag '{prefix}='"
                )));
            }
            return Ok(TaggedBamPath {
                tag: Some(tag),
                path: r.to_string(),
            });
        }
        let looks_like_tag = !prefix.is_empty()
            && !prefix.contains('/')
            && !prefix.contains('\\')
            && !prefix.contains('.')
            && prefix
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-');
        if looks_like_tag {
            return Err(crate::types::VardictError::Parse(format!(
                "Invalid --input '{s}': unknown platform tag '{prefix}'"
            )));
        }
    }
    Ok(TaggedBamPath {
        tag: None,
        path: s.to_string(),
    })
}

fn split_tagged_bam_spec_slices(spec: &str) -> Vec<(Option<PlatformTag>, &str)> {
    if spec.is_empty() {
        return Vec::new();
    }
    if spec.contains(':') {
        if let Some((tag, rest)) = split_known_tag_prefix(spec) {
            let rest_parts: Vec<&str> = rest.split(':').collect();
            if keep_unsplit_colon_path(rest, &rest_parts) {
                return vec![(Some(tag), rest)];
            }
        }
    }
    let raw_parts: Vec<&str> = spec.split(':').collect();
    let non_empty: Vec<&str> = raw_parts
        .iter()
        .copied()
        .filter(|s| !s.is_empty())
        .collect();
    if non_empty.is_empty() {
        return Vec::new();
    }
    if spec.contains(':') && keep_unsplit_colon_path(spec, &raw_parts) {
        return vec![(None, spec)];
    }
    non_empty
        .into_iter()
        .map(|seg| match split_known_tag_prefix(seg) {
            Some((tag, rest)) => (Some(tag), rest),
            None => (None, seg),
        })
        .collect()
}

/// Splits a colon-delimited BAM/CRAM specification into [`TaggedBamPath`] entries.
///
/// Preserves single-file paths containing `:` (`AR-17`) both with and without an explicit
/// `tag=` prefix (e.g. `ilmn=/dir:1/sample.bam`). A `tag=` prefix is stripped only when the
/// raw segment does not exist on disk as a literal path, `tag` matches [`parse_platform_tag`],
/// and the remainder is non-empty.
pub fn parse_tagged_bam_spec(spec: &str) -> Vec<TaggedBamPath> {
    split_tagged_bam_spec_slices(spec)
        .into_iter()
        .map(|(tag, path)| TaggedBamPath {
            tag,
            path: path.to_string(),
        })
        .collect()
}

/// Splits a colon-delimited BAM/CRAM specification into filesystem path slices (stripping any
/// recognized `tag=` prefixes while preserving `AR-17` literal colons inside single-file paths).
pub(crate) fn split_colon_bam_path_slices(spec: &str) -> Vec<&str> {
    split_tagged_bam_spec_slices(spec)
        .into_iter()
        .map(|(_, path)| path)
        .collect()
}

/// Returns `true` if either `|`-separated side of `bam_spec` includes an explicit `tag=` prefix.
pub fn spec_has_explicit_platform_tags(bam_spec: &str) -> bool {
    bam_spec
        .split('|')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .flat_map(parse_tagged_bam_spec)
        .any(|entry| entry.tag.is_some())
}

#[inline]
fn token_matches_rna_aligner(tok: &str) -> bool {
    let lc = tok.trim().to_ascii_lowercase();
    matches!(
        lc.as_str(),
        "star" | "hisat2" | "tophat" | "tophat2" | "gsnap" | "subread-align"
    )
}

#[inline]
fn cl_has_flag_value(cl_lc: &str, flag: &str, value: &str) -> bool {
    let mut iter = cl_lc.split_whitespace();
    while let Some(tok) = iter.next() {
        if tok == flag {
            if let Some(next) = iter.next() {
                if next == value {
                    return true;
                }
            }
        } else if let Some(rest) = tok.strip_prefix(flag) {
            if rest == value || rest.strip_prefix('=') == Some(value) {
                return true;
            }
        }
    }
    false
}

#[inline]
fn is_pg_rna_aligner(pn: Option<&str>, id: &str, cl: &str) -> bool {
    if pn.is_some_and(token_matches_rna_aligner) || token_matches_rna_aligner(id) {
        return true;
    }
    let id_base = id.split('.').next().unwrap_or(id);
    if token_matches_rna_aligner(id_base) {
        return true;
    }
    let is_mm2 = pn.is_some_and(|p| p.eq_ignore_ascii_case("minimap2"))
        || id_base.eq_ignore_ascii_case("minimap2");
    if is_mm2 {
        let cl_lc = cl.to_ascii_lowercase();
        if cl_has_flag_value(&cl_lc, "-x", "splice")
            || cl_has_flag_value(&cl_lc, "-ax", "splice")
            || cl_has_flag_value(&cl_lc, "-x", "splice:hq")
            || cl_has_flag_value(&cl_lc, "-ax", "splice:hq")
        {
            return true;
        }
    }
    false
}

#[inline]
fn classify_pg_dna_aligner(pn: Option<&str>, id: &str, cl: &str) -> Option<PlatformTag> {
    let id_base = id.split('.').next().unwrap_or(id).to_ascii_lowercase();
    let pn_lc = pn.map(|p| p.trim().to_ascii_lowercase());
    let name = pn_lc.as_deref().unwrap_or(id_base.as_str());
    match name {
        "pbmm2" | "ccs" => return Some(PlatformTag::Hifi),
        "dorado" | "guppy" => return Some(PlatformTag::Ont),
        "novoalign" | "bwa" | "bwa-mem2" | "bowtie" | "bowtie2" | "dragmap" | "dragen"
        | "sentieon" => return Some(PlatformTag::Ilmn),
        "minimap2" => {
            let cl_lc = cl.to_ascii_lowercase();
            if cl_has_flag_value(&cl_lc, "-x", "map-hifi")
                || cl_has_flag_value(&cl_lc, "-ax", "map-hifi")
                || cl_has_flag_value(&cl_lc, "-x", "lr:hq")
                || cl_has_flag_value(&cl_lc, "-ax", "lr:hq")
            {
                return Some(PlatformTag::Hifi);
            }
            if cl_has_flag_value(&cl_lc, "-x", "map-ont")
                || cl_has_flag_value(&cl_lc, "-ax", "map-ont")
            {
                return Some(PlatformTag::Ont);
            }
        }
        _ => {}
    }
    match id_base.as_str() {
        "pbmm2" | "ccs" => Some(PlatformTag::Hifi),
        "dorado" | "guppy" => Some(PlatformTag::Ont),
        "novoalign" | "bwa" | "bwa-mem2" | "bowtie" | "bowtie2" | "dragmap" | "dragen"
        | "sentieon" => Some(PlatformTag::Ilmn),
        _ => None,
    }
}

/// Optional per-read-group platform lookup map for mixed-`@RG` single BAM/CRAM inputs.
pub type RgPlatformMap = FxHashMap<Vec<u8>, PlatformTag>;

/// Detect sequencing platform from a SAM/BAM/CRAM header (`@PG` RNA aligners, then `@RG PL:`,
/// then `@PG` DNA aligner fallback).
///
/// Returns `(fixed_tag, per_rg_map)`:
/// - `(Some(tag), None)` when the entire file resolves cleanly to a single platform.
/// - `(None, Some(map))` when `@RG` records carry `>= 2` distinct platforms in the same file.
/// - `(None, None)` when neither `@RG PL:` nor `@PG` provides a recognized platform.
pub fn detect_platform_from_header(
    header: &noodles::sam::Header,
) -> (Option<PlatformTag>, Option<RgPlatformMap>) {
    use noodles::sam::header::record::value::map::program::tag as pg_tag;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

    // 1. Unambiguous RNA aligners in @PG take precedence (STAR/HISAT2 BAMs often omit @RG PL:).
    for (id, pg) in header.programs().as_ref() {
        let fields = pg.other_fields();
        let pn = fields
            .get(&pg_tag::NAME)
            .map(|v| String::from_utf8_lossy(v.as_ref()));
        let cl = fields
            .get(&pg_tag::COMMAND_LINE)
            .map(|v| String::from_utf8_lossy(v.as_ref()));
        let id_str = String::from_utf8_lossy(id.as_ref());
        if is_pg_rna_aligner(pn.as_deref(), id_str.as_ref(), cl.as_deref().unwrap_or("")) {
            return (Some(PlatformTag::Rna), None);
        }
    }

    // 2. Scan @RG PL: tags across all read groups.
    let mut rg_map: RgPlatformMap = FxHashMap::default();
    let mut distinct: Vec<PlatformTag> = Vec::new();
    for (id, rg) in header.read_groups() {
        if let Some(pl_bytes) = rg.other_fields().get(&rg_tag::PLATFORM) {
            let pl_str = String::from_utf8_lossy(pl_bytes.as_ref());
            if let Some(tag) = parse_platform_tag(pl_str.as_ref()) {
                let id_bytes: &[u8] = id.as_ref();
                rg_map.insert(id_bytes.to_vec(), tag);
                if !distinct.contains(&tag) {
                    distinct.push(tag);
                }
            }
        }
    }
    if distinct.len() == 1 {
        return (distinct.first().copied(), None);
    }
    if distinct.len() >= 2 {
        return (None, Some(rg_map));
    }

    // 3. Fallback to @PG DNA aligner heuristic when @RG PL: is absent.
    for (id, pg) in header.programs().as_ref() {
        let fields = pg.other_fields();
        let pn = fields
            .get(&pg_tag::NAME)
            .map(|v| String::from_utf8_lossy(v.as_ref()));
        let cl = fields
            .get(&pg_tag::COMMAND_LINE)
            .map(|v| String::from_utf8_lossy(v.as_ref()));
        let id_str = String::from_utf8_lossy(id.as_ref());
        if let Some(tag) =
            classify_pg_dna_aligner(pn.as_deref(), id_str.as_ref(), cl.as_deref().unwrap_or(""))
        {
            return (Some(tag), None);
        }
    }

    (None, None)
}

/// Per-BAM resolved platform routing descriptor stored inside [`HybridPlan`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BamPlatformBinding {
    /// Fixed tag applied to every read in this BAM/CRAM (zero-cost fast path).
    pub fixed_tag: Option<PlatformTag>,
    /// Per-`RG:Z:` lookup map when a single BAM/CRAM contains mixed `@RG PL:` platforms.
    pub rg_map: Option<Arc<RgPlatformMap>>,
}

/// Resolved multi-platform execution plan for one engine invocation (`Switch #66`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HybridPlan {
    /// True iff hybrid multi-platform tracking, headers, and arbitration are active.
    pub active: bool,
    /// Distinct active platforms sorted canonically by [`PlatformTag`] discriminant.
    pub active_platforms: Vec<PlatformTag>,
    pub has_short_read_dna: bool,
    pub has_ultima: bool,
    pub has_hifi: bool,
    pub has_ont: bool,
    pub has_long_read: bool,
    pub has_rna: bool,
    pub has_dna: bool,
    /// Per-BAM bindings for BAM1 (single-sample input or somatic tumor).
    pub bam1_bindings: Vec<BamPlatformBinding>,
    /// Per-BAM bindings for BAM2 (somatic normal).
    pub bam2_bindings: Vec<BamPlatformBinding>,
}

impl HybridPlan {
    /// Format the `##VarDictRustHybrid=platforms=...` VCF header value.
    pub fn format_header_platforms(&self) -> String {
        let mut out = String::with_capacity(self.active_platforms.len().saturating_mul(7));
        for (i, tag) in self.active_platforms.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(tag.as_str());
        }
        out
    }

    /// Return the binding for `bam_idx` on side 1 (`is_bam2 == false`) or side 2 (`true`).
    #[inline]
    pub fn binding(&self, is_bam2: bool, bam_idx: usize) -> Option<&BamPlatformBinding> {
        if is_bam2 {
            self.bam2_bindings.get(bam_idx)
        } else {
            self.bam1_bindings.get(bam_idx)
        }
    }
}

/// Detected header result for one input BAM/CRAM.
pub type HeaderPlatformDetect = (Option<PlatformTag>, Option<RgPlatformMap>);

/// Build a [`HybridPlan`] from explicit `tag=` inputs and header auto-detection results.
///
/// Rules:
/// - Returns inactive [`HybridPlan::default`] when `!compat_enabled`.
/// - Explicit `tag=` overrides header auto-detection per file.
/// - When any file resolves to a non-`Ilmn` platform and another file resolved to `None`
///   (no `@RG PL:` or `@PG` heuristic), the unresolved file falls back to [`PlatformTag::Ilmn`].
/// - If all files remain `None`, returns inactive (preserving legacy untagged `-b a:b` pooling).
/// - Activates iff `active_platforms.len() >= 2 || explicit_tags_used`.
pub fn resolve_hybrid_plan(
    bam1_tagged: &[TaggedBamPath],
    bam2_tagged: &[TaggedBamPath],
    bam1_detected: &[HeaderPlatformDetect],
    bam2_detected: &[HeaderPlatformDetect],
    compat_enabled: bool,
) -> HybridPlan {
    if !compat_enabled {
        return HybridPlan::default();
    }

    let explicit_tags_used = bam1_tagged
        .iter()
        .chain(bam2_tagged.iter())
        .any(|t| t.tag.is_some());

    let bind_side = |tagged: &[TaggedBamPath], detected: &[HeaderPlatformDetect]| {
        tagged
            .iter()
            .enumerate()
            .map(|(i, entry)| {
                if let Some(explicit) = entry.tag {
                    BamPlatformBinding {
                        fixed_tag: Some(explicit),
                        rg_map: None,
                    }
                } else if let Some((det_tag, det_map)) = detected.get(i) {
                    BamPlatformBinding {
                        fixed_tag: *det_tag,
                        rg_map: det_map.clone().map(Arc::new),
                    }
                } else {
                    BamPlatformBinding::default()
                }
            })
            .collect::<Vec<_>>()
    };

    let mut bam1_bindings = bind_side(bam1_tagged, bam1_detected);
    let mut bam2_bindings = bind_side(bam2_tagged, bam2_detected);

    let mut has_non_ilmn = false;
    let mut any_resolved = false;
    for b in bam1_bindings.iter().chain(bam2_bindings.iter()) {
        if let Some(tag) = b.fixed_tag {
            any_resolved = true;
            if tag != PlatformTag::Ilmn {
                has_non_ilmn = true;
            }
        } else if let Some(ref map) = b.rg_map {
            if !map.is_empty() {
                any_resolved = true;
            }
            if map.values().any(|&t| t != PlatformTag::Ilmn) {
                has_non_ilmn = true;
            }
        }
    }

    if !any_resolved {
        return HybridPlan::default();
    }

    if has_non_ilmn || explicit_tags_used {
        for b in bam1_bindings.iter_mut().chain(bam2_bindings.iter_mut()) {
            if b.fixed_tag.is_none() && b.rg_map.is_none() {
                b.fixed_tag = Some(PlatformTag::Ilmn);
            }
        }
    }

    let mut seen = [false; PLATFORM_TAG_COUNT];
    for b in bam1_bindings.iter().chain(bam2_bindings.iter()) {
        if let Some(tag) = b.fixed_tag {
            if let Some(slot) = seen.get_mut(tag.idx()) {
                *slot = true;
            }
        }
        if let Some(ref map) = b.rg_map {
            for &tag in map.values() {
                if let Some(slot) = seen.get_mut(tag.idx()) {
                    *slot = true;
                }
            }
        }
    }

    let mut active_platforms = Vec::new();
    for tag in ALL_PLATFORM_TAGS {
        if seen.get(tag.idx()).copied().unwrap_or(false) {
            active_platforms.push(tag);
        }
    }

    let has_short_read_dna = active_platforms.iter().any(|t| t.is_short_read_dna());
    let has_ultima = active_platforms.contains(&PlatformTag::Ultima);
    let has_hifi = active_platforms.contains(&PlatformTag::Hifi);
    let has_ont = active_platforms.contains(&PlatformTag::Ont);
    let has_long_read = has_hifi || has_ont;
    let has_rna = active_platforms.contains(&PlatformTag::Rna);
    let has_dna = active_platforms.iter().any(|t| t.is_dna());

    let active = active_platforms.len() >= 2 || explicit_tags_used;
    if !active {
        return HybridPlan::default();
    }

    HybridPlan {
        active,
        active_platforms,
        has_short_read_dna,
        has_ultima,
        has_hifi,
        has_ont,
        has_long_read,
        has_rna,
        has_dna,
        bam1_bindings,
        bam2_bindings,
    }
}

/// Per-platform variant and site depth/MAPQ counts carried on [`crate::variations::Variant`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PlatformCounts {
    /// Variant-supporting read counts per [`PlatformTag`].
    pub vd: [u32; PLATFORM_TAG_COUNT],
    /// Total site depth per [`PlatformTag`] (clamped `>= vd[p]`).
    pub dp: [u32; PLATFORM_TAG_COUNT],
    /// Wildtype reference-base supporting read counts per [`PlatformTag`] (populated in `tovars.rs`).
    pub ref_vd: [u32; PLATFORM_TAG_COUNT],
    /// True once `ref_vd` was looked up from `HybridPileupTable` (distinguishes true `0` WT from unpopulated).
    pub ref_vd_populated: bool,
    /// Sum of `MAPQ` across variant-supporting reads per [`PlatformTag`].
    pub alt_mq_sum: [u64; PLATFORM_TAG_COUNT],
    /// Sum of `MAPQ` across all site-covering reads per [`PlatformTag`].
    pub site_mq_sum: [u64; PLATFORM_TAG_COUNT],
}

impl PlatformCounts {
    /// Construct from optional `Variation::plat_vd` and site `plat_ref_coverage` arrays,
    /// clamping `dp[p] >= vd[p]`.
    #[inline]
    pub fn from_parts(
        alt: Option<&([u32; PLATFORM_TAG_COUNT], [u64; PLATFORM_TAG_COUNT])>,
        site: Option<&([u32; PLATFORM_TAG_COUNT], [u64; PLATFORM_TAG_COUNT])>,
    ) -> Self {
        let (vd, alt_mq_sum) = match alt {
            Some((v, m)) => (*v, *m),
            None => ([0; PLATFORM_TAG_COUNT], [0; PLATFORM_TAG_COUNT]),
        };
        let (mut dp, site_mq_sum) = match site {
            Some((d, m)) => (*d, *m),
            None => ([0; PLATFORM_TAG_COUNT], [0; PLATFORM_TAG_COUNT]),
        };
        for p in 0..PLATFORM_TAG_COUNT {
            if let (Some(dp_p), Some(&vd_p)) = (dp.get_mut(p), vd.get(p)) {
                if *dp_p < vd_p {
                    *dp_p = vd_p;
                }
            }
        }
        Self {
            vd,
            dp,
            ref_vd: [0; PLATFORM_TAG_COUNT],
            ref_vd_populated: false,
            alt_mq_sum,
            site_mq_sum,
        }
    }

    /// Scale variant-supporting platform counts (`vd` and `alt_mq_sum`) by `num / den`
    /// when a planted SV allele is down-scaled to avoid double-counting pileup reads.
    #[inline]
    pub fn scale_vd(&self, num: u32, den: u32) -> Self {
        if den == 0 || num >= den {
            return self.clone();
        }
        let ratio = f64::from(num) / f64::from(den);
        let mut out = self.clone();
        for p in 0..PLATFORM_TAG_COUNT {
            if let Some(v) = out.vd.get_mut(p) {
                *v = (f64::from(*v) * ratio).round().max(0.0) as u32;
            }
            if let Some(m) = out.alt_mq_sum.get_mut(p) {
                *m = ((*m as f64) * ratio).round().max(0.0) as u64;
            }
            if let (Some(dp_p), Some(&vd_p)) = (out.dp.get_mut(p), out.vd.get(p)) {
                if *dp_p < vd_p {
                    *dp_p = vd_p;
                }
            }
        }
        out
    }

    /// Merge another candidate's variant-supporting platform counts into `self` (e.g. DBG -> POA SV).
    #[inline]
    pub fn merge_vd_from(&mut self, other: &Self) {
        for p in 0..PLATFORM_TAG_COUNT {
            if let (Some(d), Some(&s)) = (self.vd.get_mut(p), other.vd.get(p)) {
                *d = d.saturating_add(s);
            }
            if let (Some(d), Some(&s)) = (self.alt_mq_sum.get_mut(p), other.alt_mq_sum.get(p)) {
                *d = d.saturating_add(s);
            }
            if let (Some(dp_p), Some(&vd_p)) = (self.dp.get_mut(p), self.vd.get(p)) {
                if *dp_p < vd_p {
                    *dp_p = vd_p;
                }
            }
        }
    }

    #[inline]
    pub fn vd_of(&self, tag: PlatformTag) -> u32 {
        self.vd.get(tag.idx()).copied().unwrap_or(0)
    }

    #[inline]
    pub fn dp_of(&self, tag: PlatformTag) -> u32 {
        self.dp.get(tag.idx()).copied().unwrap_or(0)
    }

    #[inline]
    pub fn hifi_vd(&self) -> u32 {
        self.vd_of(PlatformTag::Hifi)
    }

    #[inline]
    pub fn hifi_dp(&self) -> u32 {
        self.dp_of(PlatformTag::Hifi)
    }

    #[inline]
    pub fn hifi_vaf(&self) -> f64 {
        let dp = self.hifi_dp();
        if dp == 0 {
            0.0
        } else {
            f64::from(self.hifi_vd()) / f64::from(dp)
        }
    }

    #[inline]
    pub fn sr_wt_vd(&self) -> u32 {
        ALL_PLATFORM_TAGS
            .iter()
            .filter(|t| t.is_short_read_dna())
            .fold(0u32, |acc, &t| {
                acc.saturating_add(self.ref_vd.get(t.idx()).copied().unwrap_or(0))
            })
    }

    #[inline]
    pub fn ont_vd(&self) -> u32 {
        self.vd_of(PlatformTag::Ont)
    }

    #[inline]
    pub fn ont_dp(&self) -> u32 {
        self.dp_of(PlatformTag::Ont)
    }

    #[inline]
    pub fn ont_vaf(&self) -> f64 {
        let dp = self.ont_dp();
        if dp == 0 {
            0.0
        } else {
            f64::from(self.ont_vd()) / f64::from(dp)
        }
    }

    #[inline]
    pub fn ultima_vd(&self) -> u32 {
        self.vd_of(PlatformTag::Ultima)
    }

    #[inline]
    pub fn sr_vd(&self) -> u32 {
        ALL_PLATFORM_TAGS
            .iter()
            .filter(|t| t.is_short_read_dna())
            .fold(0u32, |acc, &t| acc.saturating_add(self.vd_of(t)))
    }

    #[inline]
    pub fn sr_dp(&self) -> u32 {
        ALL_PLATFORM_TAGS
            .iter()
            .filter(|t| t.is_short_read_dna())
            .fold(0u32, |acc, &t| acc.saturating_add(self.dp_of(t)))
    }

    #[inline]
    pub fn sr_vaf(&self) -> f64 {
        let dp = self.sr_dp();
        if dp == 0 {
            0.0
        } else {
            f64::from(self.sr_vd()) / f64::from(dp)
        }
    }

    #[inline]
    pub fn sr_mean_site_mq(&self) -> f64 {
        let dp = self.sr_dp();
        if dp == 0 {
            return 0.0;
        }
        let mq_sum = ALL_PLATFORM_TAGS
            .iter()
            .filter(|t| t.is_short_read_dna())
            .fold(0u64, |acc, &t| {
                acc.saturating_add(self.site_mq_sum.get(t.idx()).copied().unwrap_or(0))
            });
        (mq_sum as f64) / f64::from(dp)
    }

    #[inline]
    pub fn lr_vd(&self) -> u32 {
        self.hifi_vd().saturating_add(self.ont_vd())
    }

    #[inline]
    pub fn lr_dp(&self) -> u32 {
        self.dp_of(PlatformTag::Hifi)
            .saturating_add(self.dp_of(PlatformTag::Ont))
    }

    #[inline]
    pub fn lr_mean_alt_mq(&self) -> f64 {
        let vd = self.lr_vd();
        if vd == 0 {
            return 0.0;
        }
        let mq_sum = self
            .alt_mq_sum
            .get(PlatformTag::Hifi.idx())
            .copied()
            .unwrap_or(0)
            .saturating_add(
                self.alt_mq_sum
                    .get(PlatformTag::Ont.idx())
                    .copied()
                    .unwrap_or(0),
            );
        (mq_sum as f64) / f64::from(vd)
    }

    #[inline]
    pub fn dna_vd(&self) -> u32 {
        ALL_PLATFORM_TAGS
            .iter()
            .filter(|t| t.is_dna())
            .fold(0u32, |acc, &t| acc.saturating_add(self.vd_of(t)))
    }

    #[inline]
    pub fn dna_dp(&self) -> u32 {
        ALL_PLATFORM_TAGS
            .iter()
            .filter(|t| t.is_dna())
            .fold(0u32, |acc, &t| acc.saturating_add(self.dp_of(t)))
    }

    #[inline]
    pub fn dna_vaf(&self) -> f64 {
        let dp = self.dna_dp();
        if dp == 0 {
            0.0
        } else {
            f64::from(self.dna_vd()) / f64::from(dp)
        }
    }

    #[inline]
    pub fn rna_vd(&self) -> u32 {
        self.vd_of(PlatformTag::Rna)
    }

    #[inline]
    pub fn rna_dp(&self) -> u32 {
        self.dp_of(PlatformTag::Rna)
    }

    #[inline]
    pub fn rna_vaf(&self) -> f64 {
        let dp = self.rna_dp();
        if dp == 0 {
            0.0
        } else {
            f64::from(self.rna_vd()) / f64::from(dp)
        }
    }

    /// Format `INFO/PLAT_SUP` (`ilmn:12/40,hifi:15/35`).
    pub fn format_plat_sup(&self, active: &[PlatformTag], out: &mut String) {
        for (i, &tag) in active.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(tag.as_str());
            out.push(':');
            crate::util::push_u32(out, self.vd_of(tag));
            out.push('/');
            crate::util::push_u32(out, self.dp_of(tag));
        }
    }

    /// Format `INFO/PLAT_VAF` (`ilmn:0.3,hifi:0.4286`, `.` when `dp == 0`).
    pub fn format_plat_vaf(&self, active: &[PlatformTag], exact_tie: bool, out: &mut String) {
        for (i, &tag) in active.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(tag.as_str());
            out.push(':');
            let dp = self.dp_of(tag);
            if dp == 0 {
                out.push('.');
            } else {
                let vaf = f64::from(self.vd_of(tag)) / f64::from(dp);
                let r = round_half_even_compat(vaf, 4, exact_tie);
                crate::output::table::push_stripped_compat(out, r, 4, exact_tie);
            }
        }
    }
}

/// Per-platform `(count, mapq_sum)` bucket stored in [`HybridPileupTable`].
pub type PlatformBucket = ([u32; PLATFORM_TAG_COUNT], [u64; PLATFORM_TAG_COUNT]);

/// Sidecar pileup accumulator allocated strictly when `config.hybrid_active()` (`Switch #66`).
///
/// Keeping per-platform depth/VD/MAPQ counts out of `Variation` preserves its `208`-byte
/// layout invariant on all single-platform and frozen-tier runs.
/// Maximum buffered deletion coverage spans before flushing (matches `cigar/parse.rs`).
const MAX_PENDING_HYBRID_DEL_SPANS: usize = 8192;

#[derive(Clone, Debug, Default)]
pub struct HybridPileupTable {
    /// Per-position total site coverage and MAPQ sum by platform.
    pub ref_cov: FxHashMap<i32, PlatformBucket>,
    /// Per-position -> per-desc non-insertion ALT read counts and MAPQ sum (zero-alloc lookups).
    pub non_ins_vd: FxHashMap<i32, FxHashMap<String, PlatformBucket>>,
    /// Per-position -> per-desc insertion ALT read counts and MAPQ sum (zero-alloc lookups).
    pub ins_vd: FxHashMap<i32, FxHashMap<String, PlatformBucket>>,
    /// Deferred long-deletion reference-coverage spans `(lo, hi_incl, tag, mapq)`.
    pending_del_spans: Vec<(i32, i32, PlatformTag, u8)>,
}

impl HybridPileupTable {
    /// Add `count` reference-covering observations at 1-based `pos` for `tag`.
    #[inline]
    pub fn record_ref(&mut self, pos: i32, tag: PlatformTag, mapq: u8, count: u32) {
        if count == 0 {
            return;
        }
        let bucket = self
            .ref_cov
            .entry(pos)
            .or_insert_with(|| ([0; PLATFORM_TAG_COUNT], [0; PLATFORM_TAG_COUNT]));
        let idx = tag.idx();
        if let Some(c) = bucket.0.get_mut(idx) {
            *c = c.saturating_add(count);
        }
        if let Some(m) = bucket.1.get_mut(idx) {
            *m = m.saturating_add(u64::from(mapq).saturating_mul(u64::from(count)));
        }
    }

    /// Defer a long deletion reference-coverage span `[lo, hi_incl]` until [`Self::flush_del_spans`].
    #[inline]
    pub fn record_del_span(&mut self, lo: i32, hi_incl: i32, tag: PlatformTag, mapq: u8) {
        if lo <= hi_incl {
            self.pending_del_spans.push((lo, hi_incl, tag, mapq));
            if self.pending_del_spans.len() >= MAX_PENDING_HYBRID_DEL_SPANS {
                self.flush_del_spans();
            }
        }
    }

    /// Flush all deferred deletion spans via an `i64` coordinate-compressed sweep per platform.
    pub fn flush_del_spans(&mut self) {
        if self.pending_del_spans.is_empty() {
            return;
        }
        let mut by_plat: [Vec<(i64, i64, i64)>; PLATFORM_TAG_COUNT] = Default::default();
        for (lo, hi_incl, tag, mapq) in self.pending_del_spans.drain(..) {
            if lo <= hi_incl {
                if let Some(ev) = by_plat.get_mut(tag.idx()) {
                    let mq = i64::from(mapq);
                    ev.push((i64::from(lo), 1, mq));
                    ev.push((i64::from(hi_incl) + 1, -1, -mq));
                }
            }
        }
        for (p_idx, events) in by_plat.iter_mut().enumerate() {
            if events.is_empty() {
                continue;
            }
            let Some(&tag) = ALL_PLATFORM_TAGS.get(p_idx) else {
                continue;
            };
            events.sort_unstable_by_key(|&(x, _, _)| x);
            let mut run_cnt = 0i64;
            let mut run_mq = 0i64;
            let mut idx = 0usize;
            let mut prev_x: Option<i64> = None;
            while let Some(&(x, _, _)) = events.get(idx) {
                if let Some(px) = prev_x {
                    if run_cnt > 0 && px < x {
                        let cnt_u32 = u32::try_from(run_cnt).unwrap_or(u32::MAX);
                        let mq_u64 = u64::try_from(run_mq.max(0)).unwrap_or(u64::MAX);
                        for pos in px..x {
                            let bucket = self.ref_cov.entry(pos as i32).or_insert_with(|| {
                                ([0; PLATFORM_TAG_COUNT], [0; PLATFORM_TAG_COUNT])
                            });
                            if let Some(c) = bucket.0.get_mut(tag.idx()) {
                                *c = c.saturating_add(cnt_u32);
                            }
                            if let Some(m) = bucket.1.get_mut(tag.idx()) {
                                *m = m.saturating_add(mq_u64);
                            }
                        }
                    }
                }
                let mut net_cnt = 0i64;
                let mut net_mq = 0i64;
                while let Some(&(ex, dc, dm)) = events.get(idx) {
                    if ex != x {
                        break;
                    }
                    net_cnt = net_cnt.saturating_add(dc);
                    net_mq = net_mq.saturating_add(dm);
                    idx += 1;
                }
                run_cnt = run_cnt.saturating_add(net_cnt);
                run_mq = run_mq.saturating_add(net_mq);
                prev_x = Some(x);
            }
        }
    }

    /// Record one ALT-supporting read observation at `(is_ins, pos, desc)`.
    #[inline]
    pub fn record_alt(&mut self, is_ins: bool, pos: i32, desc: &str, tag: PlatformTag, mapq: u8) {
        let pos_map = if is_ins {
            self.ins_vd.entry(pos).or_default()
        } else {
            self.non_ins_vd.entry(pos).or_default()
        };
        let idx = tag.idx();
        if let Some(bucket) = pos_map.get_mut(desc) {
            if let Some(c) = bucket.0.get_mut(idx) {
                *c = c.saturating_add(1);
            }
            if let Some(m) = bucket.1.get_mut(idx) {
                *m = m.saturating_add(u64::from(mapq));
            }
            return;
        }
        let mut bucket: PlatformBucket = ([0; PLATFORM_TAG_COUNT], [0; PLATFORM_TAG_COUNT]);
        if let Some(c) = bucket.0.get_mut(idx) {
            *c = 1;
        }
        if let Some(m) = bucket.1.get_mut(idx) {
            *m = u64::from(mapq);
        }
        pos_map.insert(desc.to_string(), bucket);
    }

    /// Transfer (merge and remove) an ALT bucket when realignment merges or shifts keys.
    pub fn transfer_alt_key(
        &mut self,
        src_is_ins: bool,
        src_pos: i32,
        src_desc: &str,
        dst_is_ins: bool,
        dst_pos: i32,
        dst_desc: &str,
    ) {
        if src_is_ins == dst_is_ins && src_pos == dst_pos && src_desc == dst_desc {
            return;
        }
        let removed = {
            let src_outer = if src_is_ins {
                &mut self.ins_vd
            } else {
                &mut self.non_ins_vd
            };
            let Some(pm) = src_outer.get_mut(&src_pos) else {
                return;
            };
            let b = pm.remove(src_desc);
            if pm.is_empty() {
                src_outer.remove(&src_pos);
            }
            b
        };
        let Some((sc, sm)) = removed else {
            return;
        };
        let dst_outer = if dst_is_ins {
            &mut self.ins_vd
        } else {
            &mut self.non_ins_vd
        };
        let dst_pm = dst_outer.entry(dst_pos).or_default();
        if let Some(dst) = dst_pm.get_mut(dst_desc) {
            for p in 0..PLATFORM_TAG_COUNT {
                if let (Some(d), Some(&s)) = (dst.0.get_mut(p), sc.get(p)) {
                    *d = d.saturating_add(s);
                }
                if let (Some(d), Some(&s)) = (dst.1.get_mut(p), sm.get(p)) {
                    *d = d.saturating_add(s);
                }
            }
        } else {
            dst_pm.insert(dst_desc.to_string(), (sc, sm));
        }
    }

    /// Split a fraction (`numer / denom`) of an ALT bucket from source to destination when
    /// realignment partially folds a flanking SNV into an MNP while keeping a residual count.
    #[allow(clippy::too_many_arguments)]
    pub fn split_alt_key(
        &mut self,
        src_is_ins: bool,
        src_pos: i32,
        src_desc: &str,
        dst_is_ins: bool,
        dst_pos: i32,
        dst_desc: &str,
        numer: i32,
        denom: i32,
    ) {
        if numer <= 0 || denom <= 0 {
            return;
        }
        if numer >= denom {
            self.transfer_alt_key(src_is_ins, src_pos, src_desc, dst_is_ins, dst_pos, dst_desc);
            return;
        }
        if src_is_ins == dst_is_ins && src_pos == dst_pos && src_desc == dst_desc {
            return;
        }
        let mut moved_vd = [0u32; PLATFORM_TAG_COUNT];
        let mut moved_mq = [0u64; PLATFORM_TAG_COUNT];
        {
            let src_outer = if src_is_ins {
                &mut self.ins_vd
            } else {
                &mut self.non_ins_vd
            };
            let Some(pm) = src_outer.get_mut(&src_pos) else {
                return;
            };
            let Some((sc, sm)) = pm.get_mut(src_desc) else {
                return;
            };
            let scale = f64::from(numer) / f64::from(denom);
            let mut rem_sum = 0u32;
            for p in 0..PLATFORM_TAG_COUNT {
                let Some(sv) = sc.get_mut(p) else {
                    continue;
                };
                if *sv == 0 {
                    continue;
                }
                let mv = ((f64::from(*sv) * scale).round() as u32).min(*sv);
                let orig = *sv;
                *sv = orig.saturating_sub(mv);
                rem_sum = rem_sum.saturating_add(*sv);
                if let Some(dv) = moved_vd.get_mut(p) {
                    *dv = mv;
                }
                if let (Some(sm_p), Some(dm_p)) = (sm.get_mut(p), moved_mq.get_mut(p)) {
                    let mmq = ((*sm_p as f64) * (f64::from(mv) / f64::from(orig))).round() as u64;
                    let mmq = mmq.min(*sm_p);
                    *sm_p = sm_p.saturating_sub(mmq);
                    *dm_p = mmq;
                }
            }
            if rem_sum == 0 {
                pm.remove(src_desc);
                if pm.is_empty() {
                    src_outer.remove(&src_pos);
                }
            }
        }
        if moved_vd.iter().all(|&c| c == 0) {
            return;
        }
        let dst_outer = if dst_is_ins {
            &mut self.ins_vd
        } else {
            &mut self.non_ins_vd
        };
        let dst = dst_outer
            .entry(dst_pos)
            .or_default()
            .entry(dst_desc.to_string())
            .or_insert(([0u32; PLATFORM_TAG_COUNT], [0u64; PLATFORM_TAG_COUNT]));
        for p in 0..PLATFORM_TAG_COUNT {
            if let (Some(d), Some(&s)) = (dst.0.get_mut(p), moved_vd.get(p)) {
                *d = d.saturating_add(s);
            }
            if let (Some(d), Some(&s)) = (dst.1.get_mut(p), moved_mq.get(p)) {
                *d = d.saturating_add(s);
            }
        }
    }

    /// Merge pre-accumulated [`PlatformCounts`] ALT counts into `(is_ins, pos, desc)`.
    pub fn merge_alt_counts(
        &mut self,
        is_ins: bool,
        pos: i32,
        desc: &str,
        counts: &PlatformCounts,
    ) {
        if counts.vd.iter().all(|&c| c == 0) {
            return;
        }
        let dst_pm = if is_ins {
            self.ins_vd.entry(pos).or_default()
        } else {
            self.non_ins_vd.entry(pos).or_default()
        };
        let bucket = if let Some(existing) = dst_pm.get_mut(desc) {
            existing
        } else {
            dst_pm
                .entry(desc.to_string())
                .or_insert_with(|| ([0; PLATFORM_TAG_COUNT], [0; PLATFORM_TAG_COUNT]))
        };
        for p in 0..PLATFORM_TAG_COUNT {
            if let (Some(d), Some(&s)) = (bucket.0.get_mut(p), counts.vd.get(p)) {
                *d = d.saturating_add(s);
            }
            if let (Some(d), Some(&s)) = (bucket.1.get_mut(p), counts.alt_mq_sum.get(p)) {
                *d = d.saturating_add(s);
            }
        }
    }

    /// Merge entries within `[lo, hi]` from another [`HybridPileupTable`] into `self`.
    pub fn merge_from_in_range(&mut self, other: &Self, lo: i32, hi: i32) {
        for (&pos, (oc, om)) in &other.ref_cov {
            if !(lo..=hi).contains(&pos) {
                continue;
            }
            let dst = self
                .ref_cov
                .entry(pos)
                .or_insert_with(|| ([0; PLATFORM_TAG_COUNT], [0; PLATFORM_TAG_COUNT]));
            for p in 0..PLATFORM_TAG_COUNT {
                if let (Some(d), Some(&s)) = (dst.0.get_mut(p), oc.get(p)) {
                    *d = d.saturating_add(s);
                }
                if let (Some(d), Some(&s)) = (dst.1.get_mut(p), om.get(p)) {
                    *d = d.saturating_add(s);
                }
            }
        }
        for (dst_outer, src_outer) in [
            (&mut self.non_ins_vd, &other.non_ins_vd),
            (&mut self.ins_vd, &other.ins_vd),
        ] {
            for (&pos, src_pm) in src_outer {
                if !(lo..=hi).contains(&pos) {
                    continue;
                }
                let dst_pm = dst_outer.entry(pos).or_default();
                for (desc, (oc, om)) in src_pm {
                    let dst = dst_pm
                        .entry(desc.clone())
                        .or_insert_with(|| ([0; PLATFORM_TAG_COUNT], [0; PLATFORM_TAG_COUNT]));
                    for p in 0..PLATFORM_TAG_COUNT {
                        if let (Some(d), Some(&s)) = (dst.0.get_mut(p), oc.get(p)) {
                            *d = d.saturating_add(s);
                        }
                        if let (Some(d), Some(&s)) = (dst.1.get_mut(p), om.get(p)) {
                            *d = d.saturating_add(s);
                        }
                    }
                }
            }
        }
    }

    /// Lookup `(ALT, SITE)` [`PlatformCounts`] at `(is_ins, pos, desc)` (clamping `dp >= vd`).
    #[inline]
    pub fn lookup_counts(&self, is_ins: bool, pos: i32, desc: &str) -> PlatformCounts {
        let alt_outer = if is_ins {
            &self.ins_vd
        } else {
            &self.non_ins_vd
        };
        let alt = alt_outer.get(&pos).and_then(|pm| pm.get(desc));
        let site = self.ref_cov.get(&pos);
        PlatformCounts::from_parts(alt, site)
    }
}

/// Arbitration outcome emitted by [`evaluate_hybrid_arbitration`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HybridArbitrationResult {
    /// Emit `FILTER=PlatformDiscordance` (Rule A homopolymer SR veto or Rule B ONT-only veto).
    pub filter_platform_discordance: bool,
    /// Emit `FILTER=RnaOnly` (Rule C RNA-only or A-to-I RNA-editing call).
    pub filter_rna_only: bool,
    /// Short reads corroborate homopolymer/STR variant strongly enough to exempt `PolymerNoise`.
    pub exempt_polymer_noise: bool,
    /// Short reads corroborate homopolymer/STR variant strongly enough to exempt `HapBias`.
    pub exempt_hap_bias: bool,
    /// Suppress default `NM5.25` filter when long reads support the variant and `--vcf-max-nm` is unset.
    pub suppress_nm_filter: bool,
    /// Suppress `pSTD` filter when `>= 3` long reads support the variant.
    pub suppress_pstd_filter: bool,
    /// Optional replacement MAPQ (long-read ALT mean MAPQ when `lr_vd >= 3` and `>= eff_mapq`).
    pub effective_mapq_override: Option<f64>,
    /// Optional replacement AF (`pooled_af.max(dna_vaf)` when RNA depth dilutes a DNA allele).
    pub effective_af_override: Option<f64>,
    /// Optional replacement AF used strictly for `FORMAT/GT` calling so noisy ONT/HiFi reads
    /// cannot dilute homozygous `1/1` short-read/HiFi variants below `1 - gt_freq`.
    pub effective_gt_af_override: Option<f64>,
    /// True when RNA corroborates a DNA-supported allele (`dna_vd >= 1 && rna_vd >= 2 && rna_vaf >= eff_freq`).
    pub rna_corroborates_vd: bool,
}

/// Empirically validated hybrid arbitration thresholds (validated against non-holdout
/// `HG002` `chr20:10-11.5M` `ilmn+hifi`, `ilmn+ont`, `ilmn+rna`, and `HG008` `v06_sv_chr20`).
const GT_LOCK_MIN_DP: u32 = 15;
const GT_LOCK_MIN_SR_MQ: f64 = 20.0;
const RULE_A_MIN_SR_DP: u32 = 10;
const RULE_A_MIN_SR_MQ: f64 = 20.0;
const RULE_A_MIN_WT_VD: u32 = 10;
const RULE_A_VETO_MAX_SR_VAF: f64 = 0.03;
const RULE_A_CONFIRM_MIN_SR_VD: u32 = 3;
const RULE_A_CONFIRM_MIN_SR_VAF: f64 = 0.15;
const RULE_A_CONFIRM_MIN_SR_MQ: f64 = 25.0;
const RULE_B_ONT_VETO_MIN_SR_DP: u32 = 15;
const RULE_B_ONT_VETO_MIN_SR_MQ: f64 = 30.0;
/// Maximum short-read ALT count (`<= 2` noise reads) for Rule B ONT-lifted indel veto.
const RULE_B_ONT_LIFT_MAX_SR_VD: u32 = 2;
/// Minimum ONT ALT count (`>= 3`) so single-read low-depth ONT spikes do not trigger Rule B lift veto.
const RULE_B_ONT_LIFT_MIN_ONT_VD: u32 = 3;
/// Short-read VAF ceiling (`< 0.035`) below default `wgs` `-f 0.05` (validated `0 TP / 20 FP` on HG002 `ilmn+ont`).
const RULE_B_ONT_LIFT_MAX_SR_VAF: f64 = 0.035;
/// Required ONT/SR VAF ratio (`>= 4.0x`) mirroring Rule C's RNA-lift ratio.
const RULE_B_ONT_LIFT_RATIO: f64 = 4.0;
/// Denominator floor (`0.005`) preventing tiny `sr_vaf` values from waiving the minimum ONT VAF (`>= 0.02`).
const RULE_B_ONT_LIFT_MIN_SR_VAF_FLOOR: f64 = 0.005;
const RULE_C_EDITING_MIN_DNA_DP: u32 = 20;
const RULE_C_EDITING_MAX_DNA_VAF: f64 = 0.05;
const RULE_C_SUBTHR_MIN_DNA_DP: u32 = 30;
const RULE_C_RNA_LIFT_RATIO: f64 = 4.0;

/// Evaluate hybrid SNV/indel + RNA-Seq arbitration rules (`Rules A–C`, `Issue #261`).
///
/// Empirically validated against matched non-holdout `HG002` `chr20:10-11.5M` `ilmn+hifi`,
/// `ilmn+ont`, and `ilmn+rna` `rtg vcfeval` plus `HG008` `hifi+ont` `v06_sv_chr20` (`Truvari`).
/// - **Rule A (short-read lead on homopolymer/STR):** active when `sr_dp >= 10 && sr_mean_site_mq >= 20.0`
///   and pure repeat indel has `own_msi >= 3.0` (`msint == 1`) or `>= 4.0` (`msint > 1`), requiring
///   confirmed wildtype short-read coverage (`wt >= 10 && wt * 2 >= sr_dp`) when `ref_vd_populated`.
/// - **Rule B (long-read lead on low-MAPQ / ONT-only veto):** `lr_vd > 0` suppresses unset default
///   `NM5.25`; `lr_vd >= 3` suppresses `pSTD` and lifts effective MAPQ when `lr_mean_alt_mq >= eff_mapq`.
///   ONT-only calls with `sr_dp >= 15 && sr_mean_site_mq >= 30.0 && !is_hotspot` get `PlatformDiscordance`,
///   as do concrete indels lifted onto `<= 2` sub-threshold SR noise reads (`sr_vaf < eff_freq && sr_vaf < 0.035`,
///   confirmed wildtype SR, `ont_vaf >= 4.0 * max(sr_vaf, 0.005)`, validated `0 TP / 20 FP` on HG002 `ilmn+ont`).
/// - **Rule C (DNA+RNA expressed-allele support):** `dna_vd == 0 && rna_vd > 0`, canonical A-to-I editing,
///   or sub-threshold DNA lifted `>= 4x` by RNA triggers `RnaOnly`.
pub fn evaluate_hybrid_arbitration(
    plan: &HybridPlan,
    stats: &PlatformCounts,
    ref_allele: &str,
    var_allele: &str,
    msi: f64,
    msint: i32,
    own_msi: Option<(f64, i32)>,
    pooled_af: f64,
    eff_freq: f64,
    eff_mapq: f64,
    gt_freq: f64,
    is_hotspot: bool,
    config: &Config,
) -> HybridArbitrationResult {
    let mut res = HybridArbitrationResult::default();
    if !plan.active {
        return res;
    }

    let sr_vd = stats.sr_vd();
    let sr_dp = stats.sr_dp();
    let sr_vaf = stats.sr_vaf();
    let sr_mq = stats.sr_mean_site_mq();
    let lr_vd = stats.lr_vd();
    let hifi_vd = stats.hifi_vd();
    let ont_vd = stats.ont_vd();

    // Prevent noisy ONT/HiFi reads from diluting homozygous `1/1` SR/HiFi calls below `1 - gt_freq`.
    if plan.has_short_read_dna
        && (plan.has_ont || plan.has_hifi)
        && sr_dp >= GT_LOCK_MIN_DP
        && sr_mq >= GT_LOCK_MIN_SR_MQ
        && 1.0 - sr_vaf < gt_freq
    {
        res.effective_gt_af_override = Some(sr_vaf);
    } else if !plan.has_short_read_dna
        && plan.has_hifi
        && plan.has_ont
        && stats.hifi_dp() >= GT_LOCK_MIN_DP
        && 1.0 - stats.hifi_vaf() < gt_freq
    {
        res.effective_gt_af_override = Some(stats.hifi_vaf());
    }

    let sr_truly_wt = if stats.ref_vd_populated {
        let wt = stats.sr_wt_vd();
        wt >= RULE_A_MIN_WT_VD && wt.saturating_mul(2) >= sr_dp
    } else {
        true
    };

    // Rule A: Short reads lead on homopolymer / tandem-repeat indels (only when SR actually
    // confirms wildtype reference rather than carrying a co-located/shifted representation).
    if plan.has_short_read_dna && (plan.has_long_read || plan.has_ultima) {
        let (eff_msi, eff_msint) = own_msi.unwrap_or((msi, msint));
        let repeat_min = if eff_msint == 1 { 3.0 } else { 4.0 };
        if eff_msi.is_finite()
            && eff_msi >= repeat_min
            && crate::noise::classify_pure_repeat_indel_strict(ref_allele, var_allele, eff_msint)
            && sr_dp >= RULE_A_MIN_SR_DP
            && sr_mq >= RULE_A_MIN_SR_MQ
        {
            if sr_truly_wt
                && (sr_vd == 0 || (sr_vd <= 1 && sr_vaf < RULE_A_VETO_MAX_SR_VAF))
                && !(is_hotspot && sr_vd >= 1)
            {
                res.filter_platform_discordance = true;
            } else if sr_vd >= RULE_A_CONFIRM_MIN_SR_VD
                && sr_vaf >= RULE_A_CONFIRM_MIN_SR_VAF
                && sr_mq >= RULE_A_CONFIRM_MIN_SR_MQ
            {
                res.exempt_polymer_noise = true;
                res.exempt_hap_bias = true;
            }
        }
    }

    // Rule B: Long reads lead on low-MAPQ / NM / pSTD, and short reads veto clean ONT-only or
    // ONT-lifted sub-threshold SR concrete indel noise calls.
    if plan.has_long_read && lr_vd > 0 {
        res.suppress_nm_filter = config.vcf_max_nm.is_none();
        if lr_vd >= 3 {
            res.suppress_pstd_filter = true;
            let lr_alt_mq = stats.lr_mean_alt_mq();
            if lr_alt_mq >= eff_mapq {
                res.effective_mapq_override = Some(lr_alt_mq);
            }
        }
    }
    let is_concrete_indel = !ref_allele.is_empty()
        && !var_allele.is_empty()
        && !ref_allele.starts_with('<')
        && !var_allele.starts_with('<')
        && !var_allele.contains(['[', ']'])
        && ref_allele.len() != var_allele.len();
    let ont_vaf = stats.ont_vaf();
    let ont_lifted_subthreshold_sr_indel = is_concrete_indel
        && stats.ref_vd_populated
        && sr_truly_wt
        && ont_vd >= RULE_B_ONT_LIFT_MIN_ONT_VD
        && sr_vd <= RULE_B_ONT_LIFT_MAX_SR_VD
        && sr_vaf < eff_freq
        && sr_vaf < RULE_B_ONT_LIFT_MAX_SR_VAF
        && ont_vaf >= RULE_B_ONT_LIFT_RATIO * sr_vaf.max(RULE_B_ONT_LIFT_MIN_SR_VAF_FLOOR);
    if plan.has_short_read_dna
        && ont_vd > 0
        && (sr_vd == 0 || ont_lifted_subthreshold_sr_indel)
        && hifi_vd == 0
        && sr_dp >= RULE_B_ONT_VETO_MIN_SR_DP
        && sr_mq >= RULE_B_ONT_VETO_MIN_SR_MQ
        && !is_hotspot
    {
        res.filter_platform_discordance = true;
    }

    // Rule C: DNA+RNA expressed-allele support with RNA-only / A-to-I editing / sub-threshold guards.
    if plan.has_rna && plan.has_dna {
        let dna_vd = stats.dna_vd();
        let dna_dp = stats.dna_dp();
        let dna_vaf = stats.dna_vaf();
        let rna_vd = stats.rna_vd();
        let rna_vaf = stats.rna_vaf();
        let rna_only_call = dna_vd == 0 && rna_vd > 0;
        let a_to_i_editing = !is_hotspot
            && dna_vd == 1
            && dna_dp >= RULE_C_EDITING_MIN_DNA_DP
            && dna_vaf < RULE_C_EDITING_MAX_DNA_VAF
            && rna_vaf >= RULE_C_RNA_LIFT_RATIO * dna_vaf
            && ((ref_allele.eq_ignore_ascii_case("A") && var_allele.eq_ignore_ascii_case("G"))
                || (ref_allele.eq_ignore_ascii_case("T") && var_allele.eq_ignore_ascii_case("C")));
        let rna_lifted_subthreshold_dna = !is_hotspot
            && dna_dp >= RULE_C_SUBTHR_MIN_DNA_DP
            && dna_vaf < eff_freq
            && rna_vaf >= RULE_C_RNA_LIFT_RATIO * dna_vaf;
        if rna_only_call || a_to_i_editing || rna_lifted_subthreshold_dna {
            res.filter_rna_only = true;
        }
        if dna_dp > 0 && pooled_af.is_finite() {
            res.effective_af_override = Some(pooled_af.max(dna_vaf));
        }
        if !res.filter_rna_only && dna_vd >= 1 && rna_vd >= 2 && rna_vaf >= eff_freq {
            res.rna_corroborates_vd = true;
        }
    }

    res
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::COMPAT_OFF;
    use noodles::sam::header::record::value::map::program::tag as pg_tag;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use noodles::sam::header::record::value::map::{Program, ReadGroup};
    use noodles::sam::header::record::value::Map;
    use tempfile::TempDir;

    fn mk_header(
        rgs: &[(&str, &str)],
        pgs: &[(&str, Option<&str>, Option<&str>)],
    ) -> noodles::sam::Header {
        let mut hdr = noodles::sam::Header::builder();
        for &(id, pl) in rgs {
            let mut rg = Map::<ReadGroup>::default();
            if !pl.is_empty() {
                rg.other_fields_mut().insert(rg_tag::PLATFORM, pl.into());
            }
            hdr = hdr.add_read_group(id, rg);
        }
        for &(id, pn, cl) in pgs {
            let mut pg = Map::<Program>::default();
            if let Some(p) = pn {
                pg.other_fields_mut().insert(pg_tag::NAME, p.into());
            }
            if let Some(c) = cl {
                pg.other_fields_mut().insert(pg_tag::COMMAND_LINE, c.into());
            }
            hdr = hdr.add_program(id, pg);
        }
        hdr.build()
    }

    #[test]
    fn parse_platform_tags_and_colon_safe_specs() {
        for (raw, expected) in [
            ("ilmn", PlatformTag::Ilmn),
            ("ILLUMINA", PlatformTag::Ilmn),
            ("aviti", PlatformTag::Aviti),
            ("Element", PlatformTag::Aviti),
            ("COMPLETE", PlatformTag::Bgiseq),
            ("dnbseq", PlatformTag::Bgiseq),
            ("iontorrent", PlatformTag::Ion),
            ("ULTIMA", PlatformTag::Ultima),
            ("PACBIO", PlatformTag::Hifi),
            ("revio", PlatformTag::Hifi),
            ("nanopore", PlatformTag::Ont),
            ("oxford-nanopore", PlatformTag::Ont),
            ("RNA-seq", PlatformTag::Rna),
            ("mrna", PlatformTag::Rna),
        ] {
            assert_eq!(parse_platform_tag(raw), Some(expected), "raw={raw}");
        }
        assert_eq!(parse_platform_tag("unknown"), None);

        let parsed = parse_tagged_bam_spec("ilmn=a.cram:ont=b.bam:plain.bam");
        assert_eq!(
            parsed,
            vec![
                TaggedBamPath {
                    tag: Some(PlatformTag::Ilmn),
                    path: "a.cram".to_string(),
                },
                TaggedBamPath {
                    tag: Some(PlatformTag::Ont),
                    path: "b.bam".to_string(),
                },
                TaggedBamPath {
                    tag: None,
                    path: "plain.bam".to_string(),
                },
            ]
        );

        // AR-17: colon in directory name preserved both with and without tag= prefix.
        assert_eq!(
            parse_tagged_bam_spec("/mnt/run:01/sample.bam"),
            vec![TaggedBamPath {
                tag: None,
                path: "/mnt/run:01/sample.bam".to_string(),
            }]
        );
        assert_eq!(
            parse_tagged_bam_spec("hifi=/mnt/run:01/sample.cram"),
            vec![TaggedBamPath {
                tag: Some(PlatformTag::Hifi),
                path: "/mnt/run:01/sample.cram".to_string(),
            }]
        );

        // Literal file named `ilmn=a.bam` on disk must NOT be stripped.
        let dir = TempDir::new().unwrap();
        let lit = dir.path().join("ilmn=a.bam");
        std::fs::write(&lit, b"").unwrap();
        let lit_str = lit.to_string_lossy().into_owned();
        assert_eq!(
            parse_tagged_bam_spec(&lit_str),
            vec![TaggedBamPath {
                tag: None,
                path: lit_str,
            }]
        );
        assert!(spec_has_explicit_platform_tags("ilmn=t.bam|ont=n.bam"));
        assert!(!spec_has_explicit_platform_tags("t.bam|n.bam"));
    }

    #[test]
    fn header_auto_detect_and_plan_resolution() {
        assert_eq!(
            detect_platform_from_header(&mk_header(&[("rg1", "Illumina")], &[])).0,
            Some(PlatformTag::Ilmn)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(&[("rg1", "AVITI")], &[])).0,
            Some(PlatformTag::Aviti)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(&[("rg1", "COMPLETE")], &[])).0,
            Some(PlatformTag::Bgiseq)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(&[("rg1", "ULTIMA")], &[])).0,
            Some(PlatformTag::Ultima)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(&[("rg1", "PACBIO")], &[])).0,
            Some(PlatformTag::Hifi)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(&[("rg1", "nanopore")], &[])).0,
            Some(PlatformTag::Ont)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(
                &[("rg1", "")],
                &[("STAR", Some("STAR"), Some("STAR --twopassMode Basic"))],
            ))
            .0,
            Some(PlatformTag::Rna)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(
                &[],
                &[(
                    "mm2",
                    Some("minimap2"),
                    Some("minimap2 -ax splice ref.fa fq")
                )],
            ))
            .0,
            Some(PlatformTag::Rna)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(
                &[],
                &[(
                    "mm2",
                    Some("minimap2"),
                    Some("minimap2 -ax map-hifi ref.fa fq")
                )],
            ))
            .0,
            Some(PlatformTag::Hifi)
        );
        assert_eq!(
            detect_platform_from_header(&mk_header(
                &[],
                &[("novo", Some("novoalign"), Some("novoalign -d ref.ndx"))],
            ))
            .0,
            Some(PlatformTag::Ilmn)
        );

        // Mixed @RG PL: in one BAM produces per-RG lookup map.
        let (fixed, rg_map) =
            detect_platform_from_header(&mk_header(&[("r1", "ILLUMINA"), ("r2", "PACBIO")], &[]));
        assert_eq!(fixed, None);
        let map = rg_map.expect("mixed RG map");
        assert_eq!(map.get(b"r1".as_slice()), Some(&PlatformTag::Ilmn));
        assert_eq!(map.get(b"r2".as_slice()), Some(&PlatformTag::Hifi));

        // Same-platform untagged inputs remain inactive; unresolved paired with HiFi falls back to Ilmn.
        let b1 = parse_tagged_bam_spec("a.bam:b.bam");
        assert!(!resolve_hybrid_plan(&b1, &[], &[(None, None), (None, None)], &[], true,).active);
        assert!(
            !resolve_hybrid_plan(
                &b1,
                &[],
                &[
                    (Some(PlatformTag::Ilmn), None),
                    (Some(PlatformTag::Ilmn), None)
                ],
                &[],
                true,
            )
            .active
        );
        let plan = resolve_hybrid_plan(
            &b1,
            &[],
            &[(None, None), (Some(PlatformTag::Hifi), None)],
            &[],
            true,
        );
        assert!(plan.active);
        assert_eq!(
            plan.active_platforms,
            vec![PlatformTag::Ilmn, PlatformTag::Hifi]
        );
        assert_eq!(plan.bam1_bindings[0].fixed_tag, Some(PlatformTag::Ilmn));
        assert_eq!(plan.bam1_bindings[1].fixed_tag, Some(PlatformTag::Hifi));
        // Compat disabled always returns inactive plan.
        assert!(
            !resolve_hybrid_plan(
                &b1,
                &[],
                &[(None, None), (Some(PlatformTag::Hifi), None)],
                &[],
                false,
            )
            .active
        );
        // Unresolved sibling paired with explicit ilmn= defaults to Ilmn cleanly.
        let b1_sib = parse_tagged_bam_spec("a.bam:ilmn=b.bam");
        let plan_sib = resolve_hybrid_plan(&b1_sib, &[], &[(None, None), (None, None)], &[], true);
        assert_eq!(plan_sib.bam1_bindings[0].fixed_tag, Some(PlatformTag::Ilmn));
        assert_eq!(plan_sib.bam1_bindings[1].fixed_tag, Some(PlatformTag::Ilmn));
    }

    #[test]
    fn arbitration_rules_and_formatting_contract() {
        let mut cfg = Config::default();
        cfg.compat = COMPAT_OFF;
        let plan_ih = resolve_hybrid_plan(
            &parse_tagged_bam_spec("ilmn=a.bam:hifi=b.bam"),
            &[],
            &[],
            &[],
            true,
        );

        // Rule A: SR vetoes HiFi homopolymer artifact.
        let mut st_veto = PlatformCounts::default();
        st_veto.dp[PlatformTag::Ilmn.idx()] = 30;
        st_veto.site_mq_sum[PlatformTag::Ilmn.idx()] = 30 * 60;
        st_veto.vd[PlatformTag::Hifi.idx()] = 12;
        st_veto.dp[PlatformTag::Hifi.idx()] = 35;
        st_veto.alt_mq_sum[PlatformTag::Hifi.idx()] = 12 * 60;
        let r_veto = evaluate_hybrid_arbitration(
            &plan_ih,
            &st_veto,
            "AT",
            "A",
            5.0,
            1,
            Some((5.0, 1)),
            0.18,
            0.05,
            20.0,
            0.2,
            false,
            &cfg,
        );
        assert!(r_veto.filter_platform_discordance);
        assert!(!r_veto.exempt_polymer_noise);

        // Rule A: Representation split (`ref_vd_populated = true` with `sr_wt == 0`) must NOT veto.
        let mut st_split = st_veto.clone();
        st_split.ref_vd_populated = true;
        let r_split = evaluate_hybrid_arbitration(
            &plan_ih,
            &st_split,
            "AT",
            "A",
            5.0,
            1,
            Some((5.0, 1)),
            0.33,
            0.05,
            20.0,
            0.2,
            false,
            &cfg,
        );
        assert!(!r_split.filter_platform_discordance);

        // Rule A: Confirmed wildtype SR (`sr_wt = 28/30`) MUST veto.
        let mut st_wt = st_veto.clone();
        st_wt.ref_vd[PlatformTag::Ilmn.idx()] = 28;
        st_wt.ref_vd_populated = true;
        let r_wt = evaluate_hybrid_arbitration(
            &plan_ih,
            &st_wt,
            "AT",
            "A",
            5.0,
            1,
            Some((5.0, 1)),
            0.18,
            0.05,
            20.0,
            0.2,
            false,
            &cfg,
        );
        assert!(r_wt.filter_platform_discordance);

        // Rule A: SR confirms real homopolymer indel -> exempts PolymerNoise & HapBias.
        let mut st_conf = st_veto.clone();
        st_conf.vd[PlatformTag::Ilmn.idx()] = 14;
        let r_conf = evaluate_hybrid_arbitration(
            &plan_ih,
            &st_conf,
            "AT",
            "A",
            5.0,
            1,
            Some((5.0, 1)),
            0.40,
            0.05,
            20.0,
            0.2,
            false,
            &cfg,
        );
        assert!(!r_conf.filter_platform_discordance);
        assert!(r_conf.exempt_polymer_noise);
        assert!(r_conf.exempt_hap_bias);
        assert!(r_conf.suppress_nm_filter);
        assert!(r_conf.suppress_pstd_filter);
        assert_eq!(r_conf.effective_mapq_override, Some(60.0));

        // Rule B: ONT-only veto when clean SR disagrees.
        let plan_io = resolve_hybrid_plan(
            &parse_tagged_bam_spec("ilmn=a.bam:ont=b.bam"),
            &[],
            &[],
            &[],
            true,
        );
        let mut st_ont = PlatformCounts::default();
        st_ont.dp[PlatformTag::Ilmn.idx()] = 25;
        st_ont.site_mq_sum[PlatformTag::Ilmn.idx()] = 25 * 55;
        st_ont.vd[PlatformTag::Ont.idx()] = 8;
        st_ont.dp[PlatformTag::Ont.idx()] = 20;
        let r_ont = evaluate_hybrid_arbitration(
            &plan_io, &st_ont, "C", "G", 1.0, 1, None, 0.18, 0.05, 20.0, 0.2, false, &cfg,
        );
        assert!(r_ont.filter_platform_discordance);

        // Rule B (real-data provenance: HG002 `chr20:10018781 TG>T`, `ilmn:2/107`, `ont:5/51`,
        // `mq=60`, `wt=105`, `eff_freq=0.05`): ONT-lifted sub-threshold SR concrete indel noise.
        let mut st_ont_lift = PlatformCounts::default();
        st_ont_lift.vd[PlatformTag::Ilmn.idx()] = 2;
        st_ont_lift.dp[PlatformTag::Ilmn.idx()] = 107;
        st_ont_lift.ref_vd[PlatformTag::Ilmn.idx()] = 105;
        st_ont_lift.ref_vd_populated = true;
        st_ont_lift.site_mq_sum[PlatformTag::Ilmn.idx()] = 107 * 60;
        st_ont_lift.vd[PlatformTag::Ont.idx()] = 5;
        st_ont_lift.dp[PlatformTag::Ont.idx()] = 51;
        let eval_lift = |st: &PlatformCounts, r: &str, a: &str, ef: f64, hs: bool| {
            evaluate_hybrid_arbitration(
                &plan_io, st, r, a, 3.0, 1, None, 0.0563, ef, 20.0, 0.2, hs, &cfg,
            )
            .filter_platform_discordance
        };
        assert!(eval_lift(&st_ont_lift, "TG", "T", 0.05, false));
        // Negative & boundary guards: eff_freq <= sr_vaf, sr_vaf == 0.035, SNV, symbolic SV, BND,
        // hotspot, HiFi support, non-WT SR, unpopulated ref_vd, and low ont_vd (1 < 3).
        assert!(!eval_lift(&st_ont_lift, "TG", "T", 0.01, false));
        assert!(!eval_lift(&st_ont_lift, "TG", "T", 2.0 / 107.0, false));
        let mut st_sr_edge = st_ont_lift.clone();
        st_sr_edge.vd[PlatformTag::Ilmn.idx()] = 7;
        st_sr_edge.dp[PlatformTag::Ilmn.idx()] = 200;
        st_sr_edge.ref_vd[PlatformTag::Ilmn.idx()] = 193;
        st_sr_edge.site_mq_sum[PlatformTag::Ilmn.idx()] = 200 * 60;
        assert!(!eval_lift(&st_sr_edge, "TG", "T", 0.05, false));
        assert!(!eval_lift(&st_ont_lift, "A", "T", 0.05, false));
        assert!(!eval_lift(&st_ont_lift, "T", "<DEL>", 0.05, false));
        assert!(!eval_lift(&st_ont_lift, "T", "T[chr2:100[", 0.05, false));
        assert!(!eval_lift(&st_ont_lift, "TG", "T", 0.05, true));
        let mut st_with_hifi = st_ont_lift.clone();
        st_with_hifi.vd[PlatformTag::Hifi.idx()] = 2;
        st_with_hifi.dp[PlatformTag::Hifi.idx()] = 20;
        assert!(!eval_lift(&st_with_hifi, "TG", "T", 0.05, false));
        let mut st_non_wt = st_ont_lift.clone();
        st_non_wt.ref_vd[PlatformTag::Ilmn.idx()] = 20;
        assert!(!eval_lift(&st_non_wt, "TG", "T", 0.05, false));
        let mut st_unpop = st_ont_lift.clone();
        st_unpop.ref_vd_populated = false;
        assert!(!eval_lift(&st_unpop, "TG", "T", 0.05, false));
        let mut st_low_ont = st_ont_lift.clone();
        st_low_ont.vd[PlatformTag::Ont.idx()] = 1;
        st_low_ont.dp[PlatformTag::Ont.idx()] = 4;
        assert!(!eval_lift(&st_low_ont, "TG", "T", 0.05, false));

        // Homozygous 1/1 SR variant diluted by noisy ONT keeps effective_gt_af_override = Some(sr_vaf).
        let mut st_hom = PlatformCounts::default();
        st_hom.vd[PlatformTag::Ilmn.idx()] = 90;
        st_hom.dp[PlatformTag::Ilmn.idx()] = 95;
        st_hom.site_mq_sum[PlatformTag::Ilmn.idx()] = 95 * 60;
        st_hom.vd[PlatformTag::Ont.idx()] = 10;
        st_hom.dp[PlatformTag::Ont.idx()] = 45;
        let r_hom = evaluate_hybrid_arbitration(
            &plan_io, &st_hom, "G", "A", 1.0, 1, None, 0.7143, 0.05, 20.0, 0.2, false, &cfg,
        );
        assert_eq!(r_hom.effective_gt_af_override, Some(90.0 / 95.0));

        // Rule C: DNA+RNA editing guard + sub-threshold DNA lift guard + NMD dilution protection.
        let plan_ir = resolve_hybrid_plan(
            &parse_tagged_bam_spec("ilmn=a.bam:rna=b.bam"),
            &[],
            &[],
            &[],
            true,
        );
        let mut st_edit = PlatformCounts::default();
        st_edit.vd[PlatformTag::Ilmn.idx()] = 1;
        st_edit.dp[PlatformTag::Ilmn.idx()] = 40;
        st_edit.vd[PlatformTag::Rna.idx()] = 25;
        st_edit.dp[PlatformTag::Rna.idx()] = 50;
        let r_edit = evaluate_hybrid_arbitration(
            &plan_ir, &st_edit, "A", "G", 1.0, 1, None, 0.29, 0.05, 20.0, 0.2, false, &cfg,
        );
        assert!(r_edit.filter_rna_only);

        let mut st_lift = PlatformCounts::default();
        st_lift.vd[PlatformTag::Ilmn.idx()] = 4;
        st_lift.dp[PlatformTag::Ilmn.idx()] = 88;
        st_lift.vd[PlatformTag::Rna.idx()] = 3;
        st_lift.dp[PlatformTag::Rna.idx()] = 12;
        let r_lift = evaluate_hybrid_arbitration(
            &plan_ir,
            &st_lift,
            "CT",
            "C",
            12.0,
            1,
            Some((12.0, 1)),
            0.07,
            0.05,
            20.0,
            0.2,
            false,
            &cfg,
        );
        assert!(r_lift.filter_rna_only);

        let mut st_shallow = PlatformCounts::default();
        st_shallow.vd[PlatformTag::Ilmn.idx()] = 1;
        st_shallow.dp[PlatformTag::Ilmn.idx()] = 10;
        st_shallow.vd[PlatformTag::Rna.idx()] = 5;
        st_shallow.dp[PlatformTag::Rna.idx()] = 20;
        let r_shallow = evaluate_hybrid_arbitration(
            &plan_ir,
            &st_shallow,
            "C",
            "T",
            1.0,
            1,
            None,
            0.20,
            0.05,
            20.0,
            0.2,
            false,
            &cfg,
        );
        assert!(!r_shallow.filter_rna_only);

        let mut st_nmd = PlatformCounts::default();
        st_nmd.vd[PlatformTag::Ilmn.idx()] = 10;
        st_nmd.dp[PlatformTag::Ilmn.idx()] = 20;
        st_nmd.vd[PlatformTag::Rna.idx()] = 0;
        st_nmd.dp[PlatformTag::Rna.idx()] = 100;
        let r_nmd = evaluate_hybrid_arbitration(
            &plan_ir, &st_nmd, "G", "T", 1.0, 1, None, 0.0833, 0.05, 20.0, 0.2, false, &cfg,
        );
        assert!(!r_nmd.filter_rna_only);
        assert_eq!(r_nmd.effective_af_override, Some(0.5));

        let mut sup = String::new();
        let mut vaf = String::new();
        st_conf.format_plat_sup(&plan_ih.active_platforms, &mut sup);
        st_conf.format_plat_vaf(&plan_ih.active_platforms, true, &mut vaf);
        assert_eq!(sup, "ilmn:14/30,hifi:12/35");
        assert_eq!(vaf, "ilmn:0.4667,hifi:0.3429");
    }

    #[test]
    fn single_untagged_rna_stays_inactive_while_paired_or_explicit_activates() {
        let single_star = parse_tagged_bam_spec("star.bam");
        assert!(
            !resolve_hybrid_plan(
                &single_star,
                &[],
                &[(Some(PlatformTag::Rna), None)],
                &[],
                true
            )
            .active,
            "single untagged STAR RNA BAM must not falsely activate hybrid mode"
        );

        let ilmn_star = parse_tagged_bam_spec("ilmn.bam:star.bam");
        let plan_pair = resolve_hybrid_plan(
            &ilmn_star,
            &[],
            &[(None, None), (Some(PlatformTag::Rna), None)],
            &[],
            true,
        );
        assert!(plan_pair.active);
        assert_eq!(
            plan_pair.active_platforms,
            vec![PlatformTag::Ilmn, PlatformTag::Rna]
        );
        assert_eq!(
            plan_pair.bam1_bindings[0].fixed_tag,
            Some(PlatformTag::Ilmn)
        );
        assert_eq!(plan_pair.bam1_bindings[1].fixed_tag, Some(PlatformTag::Rna));

        let explicit_rna = parse_tagged_bam_spec("rna=star.bam");
        let plan_exp = resolve_hybrid_plan(&explicit_rna, &[], &[], &[], true);
        assert!(plan_exp.active);
        assert_eq!(plan_exp.active_platforms, vec![PlatformTag::Rna]);
    }

    #[test]
    fn hybrid_pileup_table_accumulates_flushes_and_transfers() {
        let mut tbl = HybridPileupTable::default();
        tbl.record_ref(100, PlatformTag::Ilmn, 60, 1);
        tbl.record_del_span(100, 102, PlatformTag::Hifi, 50);
        tbl.flush_del_spans();
        // Idempotent second flush.
        tbl.flush_del_spans();
        tbl.record_alt(false, 100, "A", PlatformTag::Ilmn, 60);
        tbl.record_alt(false, 100, "A", PlatformTag::Hifi, 50);
        tbl.transfer_alt_key(false, 100, "A", false, 98, "-1A");
        let old = tbl.lookup_counts(false, 100, "A");
        assert_eq!(old.vd_of(PlatformTag::Ilmn), 0);
        let moved = tbl.lookup_counts(false, 98, "-1A");
        assert_eq!(moved.vd_of(PlatformTag::Ilmn), 1);
        assert_eq!(moved.vd_of(PlatformTag::Hifi), 1);
        assert_eq!(moved.alt_mq_sum[PlatformTag::Hifi.idx()], 50);
        let pos100_dp = tbl.lookup_counts(false, 100, "G");
        assert_eq!(pos100_dp.dp_of(PlatformTag::Ilmn), 1);
        assert_eq!(pos100_dp.dp_of(PlatformTag::Hifi), 1);
        let pos102 = tbl.lookup_counts(false, 102, "A");
        assert_eq!(pos102.dp_of(PlatformTag::Hifi), 1);
        assert_eq!(pos102.vd_of(PlatformTag::Hifi), 0);
        // Partial split moves proportional VD and MAPQ sum while keeping residual bucket intact.
        for _ in 0..4 {
            tbl.record_alt(false, 200, "T", PlatformTag::Ilmn, 60);
        }
        for _ in 0..2 {
            tbl.record_alt(false, 200, "T", PlatformTag::Hifi, 50);
        }
        tbl.split_alt_key(false, 200, "T", false, 199, "C&T", 3, 6);
        let rem = tbl.lookup_counts(false, 200, "T");
        let dst = tbl.lookup_counts(false, 199, "C&T");
        assert_eq!(rem.vd_of(PlatformTag::Ilmn), 2);
        assert_eq!(dst.vd_of(PlatformTag::Ilmn), 2);
        assert_eq!(rem.vd_of(PlatformTag::Hifi), 1);
        assert_eq!(dst.vd_of(PlatformTag::Hifi), 1);
        assert_eq!(dst.alt_mq_sum[PlatformTag::Hifi.idx()], 50);
    }
}
