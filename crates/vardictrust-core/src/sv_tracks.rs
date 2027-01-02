//! Opt-in external annotation and track support for unified `--sv=local|graph|full` (`#241`).
//!
//! All three tracks (`--sv-tandem-repeats`, `--sv-blacklist`, `--sv-rmsk`) are strictly optional
//! and require `--sv=local|graph|full` under `--compat=off`. Static short-read mappability is
//! **never** used as a hard SV filter (see `#241`: hard-filtering `LowMap` removes 25/174 `HG008`
//! truth SVs while eliminating 0% of negative-control FPs); `--sv-blacklist` applies a transparent
//! soft `FILTER=Blacklist` tag recorded at final emission in `--stats-json` `"sv_caps"`
//! (`sv_blacklist_filtered`).

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;

use crate::types::VardictError;

/// Maximum inclusive tandem-repeat interval span (10,000 bp) allowed to widen breakpoint clustering
/// so giant centromeric or satellite repeat blocks cannot merge unrelated SV loci.
pub const MAX_TRF_CLUSTER_SPAN_BP: u32 = 10_000;

/// Maximum uncompressed byte budget read from any single SV track file, and shared aggregate budget
/// across repeatable `--sv-rmsk` inputs (512 MiB).
pub const MAX_SV_TRACK_FILE_BYTES: u64 = 512 * 1024 * 1024;

/// Maximum byte length allowed for any single BED line (1 MiB) so newline-free blobs fail fast.
const MAX_SV_TRACK_LINE_BYTES: usize = 1024 * 1024;

/// Maximum sanitized length (bytes) for an interned `INFO/SV_RMSK` repeat class label.
const MAX_RMSK_LABEL_BYTES: usize = 64;

/// UTF-8 byte-order mark stripped from the start of line 1 if present.
const UTF8_BOM: [u8; 3] = [0xEF, 0xBB, 0xBF];

/// Gzip header magic bytes.
const GZIP_MAGIC: [u8; 2] = [0x1F, 0x8B];

/// VCF header line for `INFO/SV_TRF` (`--sv-tandem-repeats`).
pub const SV_TRF_INFO_HEADER: &str = r#"##INFO=<ID=SV_TRF,Number=0,Type=Flag,Description="SV breakpoint overlaps user-supplied --sv-tandem-repeats interval">"#;

/// VCF header line for `INFO/SV_RMSK` (`--sv-rmsk`).
pub const SV_RMSK_INFO_HEADER: &str = r#"##INFO=<ID=SV_RMSK,Number=1,Type=String,Description="RepeatMasker class overlapping SV breakpoint or MEI donor locus (--sv-rmsk)">"#;

/// VCF header line for soft `FILTER=Blacklist` (`--sv-blacklist`).
pub const SV_BLACKLIST_FILTER_HEADER: &str = r#"##FILTER=<ID=Blacklist,Description="SV breakpoint overlaps user-supplied --sv-blacklist interval">"#;

/// Immutable, `Send + Sync` per-run container of opt-in SV annotation and repeat tracks.
///
/// Coordinates are stored as 1-based inclusive `[start1, end1]` intervals converted once at load
/// time from standard 0-based half-open BED `[start0, end0)`.
#[derive(Debug, Default)]
pub struct SvTracks {
    has_tandem_repeats: bool,
    has_blacklist: bool,
    has_rmsk: bool,
    tandem_repeats: BTreeMap<String, Vec<(u32, u32)>>,
    blacklist: BTreeMap<String, Vec<(u32, u32)>>,
    rmsk: BTreeMap<String, RmskChrTrack>,
    rmsk_labels: Vec<String>,
}

#[derive(Debug, Default)]
struct RmskChrTrack {
    intervals: Vec<(u32, u32, u16)>,
    /// Prefix maximum of 1-based inclusive `end1` (`prefix_max_end[i] = max_{j<=i} intervals[j].1`)
    /// guaranteeing exact early exit even when a contig contains a giant satellite block.
    prefix_max_end: Vec<u32>,
}

fn open_track_reader(path: &Path, remaining_bytes: u64) -> Result<Box<dyn BufRead>, VardictError> {
    // Stat before opening: `std::fs::metadata` follows read-only symlinks (common in
    // Nextflow/Snakemake/HPC staging) without blocking on writerless FIFOs.
    let pre_meta = std::fs::metadata(path).map_err(|e| {
        VardictError::Io(std::io::Error::new(
            e.kind(),
            format!("failed to stat SV track '{}': {e}", path.display()),
        ))
    })?;
    if !pre_meta.is_file() {
        return Err(VardictError::Parse(format!(
            "SV track '{}' is not a regular file",
            path.display()
        )));
    }
    let file = File::open(path).map_err(|e| {
        VardictError::Io(std::io::Error::new(
            e.kind(),
            format!("failed to open SV track '{}': {e}", path.display()),
        ))
    })?;
    // Re-check opened fd metadata to catch non-FIFO swaps (e.g. directory/device) after stat.
    let fd_meta = file.metadata().map_err(VardictError::Io)?;
    if !fd_meta.is_file() {
        return Err(VardictError::Parse(format!(
            "SV track '{}' is not a regular file",
            path.display()
        )));
    }

    let mut buf_reader = BufReader::with_capacity(128 * 1024, file);
    let peek = buf_reader.fill_buf().map_err(|e| {
        VardictError::Io(std::io::Error::new(
            e.kind(),
            format!("failed reading SV track '{}': {e}", path.display()),
        ))
    })?;
    let is_gz = peek.get(..2) == Some(&GZIP_MAGIC);
    let cap = remaining_bytes.saturating_add(1);
    if is_gz {
        Ok(Box::new(BufReader::with_capacity(
            128 * 1024,
            MultiGzDecoder::new(buf_reader).take(cap),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(
            128 * 1024,
            buf_reader.take(cap),
        )))
    }
}

/// Read one newline-delimited BED line capped at [`MAX_SV_TRACK_LINE_BYTES`] so newline-free
/// oversized payloads fail fast without buffering `MAX_SV_TRACK_FILE_BYTES`.
fn read_bed_line_capped(
    mut reader: &mut dyn BufRead,
    line: &mut Vec<u8>,
    path: &Path,
    line_no: usize,
) -> Result<usize, VardictError> {
    line.clear();
    let cap = MAX_SV_TRACK_LINE_BYTES.saturating_add(1);
    let n = std::io::Read::take(&mut reader, cap as u64)
        .read_until(b'\n', line)
        .map_err(VardictError::Io)?;
    if n > MAX_SV_TRACK_LINE_BYTES {
        return Err(VardictError::Parse(format!(
            "SV track '{}' line {line_no}: exceeds {MAX_SV_TRACK_LINE_BYTES}-byte line limit",
            path.display()
        )));
    }
    Ok(n)
}

/// Infer a RepeatMasker class fallback from delimited filename tokens when column 4 is absent.
///
/// Token matching prevents unanchored substring collisions (e.g. `germline_SINE.bed` or
/// `baseline_SINE.bed` matching `"line"`, or `interval_DNA.bed` matching `"ltr"`).
fn infer_rmsk_label_from_path(path: &Path) -> &'static str {
    let stem = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let tokens: Vec<&str> = stem
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|t| !t.is_empty())
        .collect();
    let has = |needle: &str| tokens.contains(&needle);
    if has("line") || has("l1") || has("l1hs") {
        "LINE"
    } else if has("sine") || has("alu") {
        "SINE"
    } else if has("ltr") || has("erv") {
        "LTR"
    } else if has("satellite") || has("sat") {
        "Satellite"
    } else if has("simplerepeat")
        || has("trf")
        || tokens.windows(2).any(|w| w == ["simple", "repeat"])
    {
        "Simple_repeat"
    } else if has("dna") {
        "DNA"
    } else {
        "Repeat"
    }
}

/// Sanitize a RepeatMasker class label to VCF INFO-safe characters (`[A-Za-z0-9_./:-]`, <= 64 B).
fn sanitize_rmsk_label(raw: &str) -> String {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "." {
        return "Repeat".to_string();
    }
    let mut out = String::with_capacity(trimmed.len().min(MAX_RMSK_LABEL_BYTES));
    for b in trimmed.bytes() {
        if out.len() >= MAX_RMSK_LABEL_BYTES {
            break;
        }
        let c = if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'/' | b':' | b'-') {
            b as char
        } else {
            '_'
        };
        out.push(c);
    }
    if out.is_empty() {
        "Repeat".to_string()
    } else {
        out
    }
}

fn coalesce_intervals(map: &mut BTreeMap<String, Vec<(u32, u32)>>) {
    for intervals in map.values_mut() {
        if intervals.len() > 1 {
            intervals.sort_unstable();
            let mut write_idx = 0usize;
            for read_idx in 1..intervals.len() {
                let Some(&(s, e)) = intervals.get(read_idx) else {
                    break;
                };
                let merge = intervals
                    .get(write_idx)
                    .is_some_and(|&(_, cur_e)| s <= cur_e.saturating_add(1));
                if merge {
                    if let Some(slot) = intervals.get_mut(write_idx) {
                        slot.1 = slot.1.max(e);
                    }
                } else {
                    write_idx += 1;
                    if let Some(slot) = intervals.get_mut(write_idx) {
                        *slot = (s, e);
                    }
                }
            }
            intervals.truncate(write_idx + 1);
        }
        intervals.shrink_to_fit();
    }
}

/// Remap interned label IDs to lexicographically sorted order so `--sv-rmsk` CLI argument order
/// never alters `INFO/SV_RMSK` or Rule `M-RMSK` tie-breaking.
fn canonicalize_rmsk_label_order(
    raw: &mut BTreeMap<String, Vec<(u32, u32, u16)>>,
    labels: Vec<String>,
) -> Vec<String> {
    if labels.len() <= 1 {
        return labels;
    }
    let mut perm: Vec<usize> = (0..labels.len()).collect();
    perm.sort_by(|&a, &b| labels.get(a).cmp(&labels.get(b)));
    let mut remap = vec![0u16; labels.len()];
    let mut sorted_labels = Vec::with_capacity(labels.len());
    for (new_id, &old_id) in perm.iter().enumerate() {
        if let Some(slot) = remap.get_mut(old_id) {
            *slot = u16::try_from(new_id).unwrap_or(0);
        }
        if let Some(lbl) = labels.get(old_id) {
            sorted_labels.push(lbl.clone());
        }
    }
    for intervals in raw.values_mut() {
        for &mut (_, _, ref mut lbl) in intervals.iter_mut() {
            if let Some(&mapped) = remap.get(usize::from(*lbl)) {
                *lbl = mapped;
            }
        }
    }
    sorted_labels
}

fn coalesce_rmsk_intervals(
    map: BTreeMap<String, Vec<(u32, u32, u16)>>,
) -> BTreeMap<String, RmskChrTrack> {
    let mut out = BTreeMap::new();
    for (chr, mut intervals) in map {
        if intervals.len() > 1 {
            intervals.sort_unstable();
            let mut write_idx = 0usize;
            for read_idx in 1..intervals.len() {
                let Some(&(s, e, lbl)) = intervals.get(read_idx) else {
                    break;
                };
                let merge = intervals
                    .get(write_idx)
                    .is_some_and(|&(_, cur_e, cur_lbl)| {
                        lbl == cur_lbl && s <= cur_e.saturating_add(1)
                    });
                if merge {
                    if let Some(slot) = intervals.get_mut(write_idx) {
                        slot.1 = slot.1.max(e);
                    }
                } else {
                    write_idx += 1;
                    if let Some(slot) = intervals.get_mut(write_idx) {
                        *slot = (s, e, lbl);
                    }
                }
            }
            intervals.truncate(write_idx + 1);
        }
        intervals.shrink_to_fit();
        let mut prefix_max_end = Vec::with_capacity(intervals.len());
        let mut cur_max = 0u32;
        for &(_, e, _) in &intervals {
            cur_max = cur_max.max(e);
            prefix_max_end.push(cur_max);
        }
        out.insert(
            chr,
            RmskChrTrack {
                intervals,
                prefix_max_end,
            },
        );
    }
    out
}

#[inline]
fn trim_bed_line_bytes(raw: &[u8]) -> &[u8] {
    let mut end = raw.len();
    while end > 0 && matches!(raw.get(end - 1), Some(b'\n' | b'\r')) {
        end -= 1;
    }
    raw.get(..end).unwrap_or(raw)
}

#[inline]
fn is_ignorable_bed_line(line: &[u8]) -> bool {
    line.is_empty()
        || line.iter().all(u8::is_ascii_whitespace)
        || line.starts_with(b"#")
        || line.starts_with(b"track ")
        || line == b"track"
        || line.starts_with(b"browser ")
        || line == b"browser"
}

#[inline]
fn parse_u32_ascii(bytes: &[u8]) -> Option<u32> {
    if bytes.is_empty() {
        return None;
    }
    let mut acc: u32 = 0;
    for &b in bytes {
        if !b.is_ascii_digit() {
            return None;
        }
        acc = acc.checked_mul(10)?.checked_add(u32::from(b - b'0'))?;
    }
    Some(acc)
}

#[inline]
fn split_first_bed_col(line: &[u8]) -> (&[u8], &[u8], bool) {
    if let Some(pos) = line.iter().position(|&b| b == b'\t') {
        let chr = line.get(..pos).unwrap_or(&[]);
        let rest = line.get(pos + 1..).unwrap_or(&[]);
        (chr, rest, true)
    } else if let Some(pos) = line.iter().position(u8::is_ascii_whitespace) {
        let chr = line.get(..pos).unwrap_or(&[]);
        let rest = line.get(pos + 1..).unwrap_or(&[]);
        (chr, rest, false)
    } else {
        (line, &[], false)
    }
}

type ParsedBedInterval<'a> = (&'a str, u32, u32, Option<&'a [u8]>);

fn parse_bed_interval_bytes<'a>(
    raw_line: &'a [u8],
    target_chrs: Option<&BTreeSet<String>>,
    path: &Path,
    line_no: usize,
) -> Result<Option<ParsedBedInterval<'a>>, VardictError> {
    let mut trimmed = trim_bed_line_bytes(raw_line);
    if line_no == 1 && trimmed.starts_with(&UTF8_BOM) {
        trimmed = trimmed.get(UTF8_BOM.len()..).unwrap_or(trimmed);
    }
    if is_ignorable_bed_line(trimmed) {
        return Ok(None);
    }
    let (chr_bytes, rest, is_tab) = split_first_bed_col(trimmed);
    if chr_bytes.is_empty() {
        return Err(VardictError::Parse(format!(
            "SV track '{}' line {line_no}: empty contig name",
            path.display()
        )));
    }
    // Validate UTF-8 uniformly before target-contig filtering so malformed inputs behave
    // identically across single-region and graph runs.
    let chr = std::str::from_utf8(chr_bytes).map_err(|_| {
        VardictError::Parse(format!(
            "SV track '{}' line {line_no}: contig name is not valid UTF-8",
            path.display()
        ))
    })?;
    if target_chrs.is_some_and(|set| !set.contains(chr)) {
        return Ok(None);
    }
    let (s_tok, e_tok, lbl_tok) = if is_tab {
        let mut cols = rest.split(|&b| b == b'\t');
        match (cols.next(), cols.next(), cols.next()) {
            (Some(s), Some(e), l) => (s, e, l),
            _ => {
                return Err(VardictError::Parse(format!(
                    "SV track '{}' line {line_no}: expected at least 3 BED columns",
                    path.display()
                )));
            }
        }
    } else {
        let mut ws = rest
            .split(u8::is_ascii_whitespace)
            .filter(|tok| !tok.is_empty());
        match (ws.next(), ws.next(), ws.next()) {
            (Some(s), Some(e), l) => (s, e, l),
            _ => {
                return Err(VardictError::Parse(format!(
                    "SV track '{}' line {line_no}: expected at least 3 BED columns",
                    path.display()
                )));
            }
        }
    };
    let start0 = parse_u32_ascii(s_tok).ok_or_else(|| {
        VardictError::Parse(format!(
            "SV track '{}' line {line_no}: invalid start coordinate '{}'",
            path.display(),
            String::from_utf8_lossy(s_tok)
        ))
    })?;
    let end0 = parse_u32_ascii(e_tok).ok_or_else(|| {
        VardictError::Parse(format!(
            "SV track '{}' line {line_no}: invalid end coordinate '{}'",
            path.display(),
            String::from_utf8_lossy(e_tok)
        ))
    })?;
    if start0 > end0 {
        return Err(VardictError::Parse(format!(
            "SV track '{}' line {line_no}: start ({start0}) > end ({end0})",
            path.display()
        )));
    }
    if start0 == end0 {
        return Ok(None);
    }
    Ok(Some((chr, start0.saturating_add(1), end0, lbl_tok)))
}

fn load_simple_bed(
    path: &Path,
    target_chrs: Option<&BTreeSet<String>>,
) -> Result<BTreeMap<String, Vec<(u32, u32)>>, VardictError> {
    let mut reader = open_track_reader(path, MAX_SV_TRACK_FILE_BYTES)?;
    let mut out: BTreeMap<String, Vec<(u32, u32)>> = BTreeMap::new();
    let mut line = Vec::with_capacity(256);
    let mut total_bytes = 0u64;
    let mut line_no = 0usize;
    loop {
        line_no = line_no.saturating_add(1);
        let n = read_bed_line_capped(&mut *reader, &mut line, path, line_no)?;
        if n == 0 {
            break;
        }
        total_bytes = total_bytes.saturating_add(n as u64);
        if total_bytes > MAX_SV_TRACK_FILE_BYTES {
            return Err(VardictError::Parse(format!(
                "SV track '{}' exceeds {MAX_SV_TRACK_FILE_BYTES}-byte uncompressed limit",
                path.display()
            )));
        }
        let Some((chr, start1, end1, _)) =
            parse_bed_interval_bytes(&line, target_chrs, path, line_no)?
        else {
            continue;
        };
        if let Some(bucket) = out.get_mut(chr) {
            bucket.push((start1, end1));
        } else {
            out.entry(chr.to_string()).or_default().push((start1, end1));
        }
    }
    coalesce_intervals(&mut out);
    Ok(out)
}

fn intern_label(
    labels: &mut Vec<String>,
    index: &mut BTreeMap<String, u16>,
    raw: &str,
) -> Result<u16, VardictError> {
    if let Some(&id) = index.get(raw) {
        return Ok(id);
    }
    let id = u16::try_from(labels.len()).map_err(|_| {
        VardictError::Parse(format!(
            "SV RepeatMasker track exceeds {} distinct class labels",
            usize::from(u16::MAX).saturating_add(1)
        ))
    })?;
    labels.push(raw.to_string());
    index.insert(raw.to_string(), id);
    Ok(id)
}

fn load_rmsk_beds(
    paths: &[String],
    target_chrs: Option<&BTreeSet<String>>,
) -> Result<(BTreeMap<String, RmskChrTrack>, Vec<String>), VardictError> {
    let mut raw: BTreeMap<String, Vec<(u32, u32, u16)>> = BTreeMap::new();
    let mut labels: Vec<String> = Vec::new();
    let mut label_idx: BTreeMap<String, u16> = BTreeMap::new();
    let mut line = Vec::with_capacity(256);
    // Shared aggregate uncompressed byte budget across all repeatable `--sv-rmsk` flags.
    let mut aggregate_bytes = 0u64;

    for raw_path in paths {
        let path = Path::new(raw_path);
        let default_label = infer_rmsk_label_from_path(path);
        let default_id = intern_label(&mut labels, &mut label_idx, default_label)?;
        let remaining = MAX_SV_TRACK_FILE_BYTES.saturating_sub(aggregate_bytes);
        let mut reader = open_track_reader(path, remaining)?;
        let mut line_no = 0usize;
        loop {
            line_no = line_no.saturating_add(1);
            let n = read_bed_line_capped(&mut *reader, &mut line, path, line_no)?;
            if n == 0 {
                break;
            }
            aggregate_bytes = aggregate_bytes.saturating_add(n as u64);
            if aggregate_bytes > MAX_SV_TRACK_FILE_BYTES {
                return Err(VardictError::Parse(format!(
                    "SV RepeatMasker tracks exceed {MAX_SV_TRACK_FILE_BYTES}-byte aggregate uncompressed limit (at '{}')",
                    path.display()
                )));
            }
            let Some((chr, start1, end1, lbl_opt)) =
                parse_bed_interval_bytes(&line, target_chrs, path, line_no)?
            else {
                continue;
            };
            let lbl_id = match lbl_opt.map(trim_bed_line_bytes) {
                Some(raw_lbl_bytes)
                    if !raw_lbl_bytes.is_empty()
                        && !raw_lbl_bytes.iter().all(u8::is_ascii_whitespace)
                        && raw_lbl_bytes != b"." =>
                {
                    let raw_lbl = String::from_utf8_lossy(raw_lbl_bytes);
                    let clean = sanitize_rmsk_label(&raw_lbl);
                    intern_label(&mut labels, &mut label_idx, &clean)?
                }
                _ => default_id,
            };
            if let Some(bucket) = raw.get_mut(chr) {
                bucket.push((start1, end1, lbl_id));
            } else {
                raw.entry(chr.to_string())
                    .or_default()
                    .push((start1, end1, lbl_id));
            }
        }
    }
    let sorted_labels = canonicalize_rmsk_label_order(&mut raw, labels);
    Ok((coalesce_rmsk_intervals(raw), sorted_labels))
}

#[inline]
fn point_overlaps_interval(intervals: &[(u32, u32)], pos1: u32) -> bool {
    if pos1 == 0 || intervals.is_empty() {
        return false;
    }
    let idx = intervals.partition_point(|&(s, _)| s <= pos1);
    if idx == 0 {
        return false;
    }
    intervals
        .get(idx - 1)
        .is_some_and(|&(s, e)| pos1 >= s && pos1 <= e)
}

/// Returns `true` iff both 1-based positions `pos_a` and `pos_b` fall inside the exact same
/// coalesced tandem-repeat interval `[s, e]` whose inclusive base count `e - s + 1` is at most
/// [`MAX_TRF_CLUSTER_SPAN_BP`] (`10,000 bp`).
#[inline]
pub fn same_trf_cluster_interval(trf: &[(u32, u32)], pos_a: u32, pos_b: u32) -> bool {
    if pos_a == 0 || pos_b == 0 || trf.is_empty() {
        return false;
    }
    let idx = trf.partition_point(|&(s, _)| s <= pos_a);
    if idx == 0 {
        return false;
    }
    trf.get(idx - 1).is_some_and(|&(s, e)| {
        e.saturating_sub(s) < MAX_TRF_CLUSTER_SPAN_BP
            && pos_a >= s
            && pos_a <= e
            && pos_b >= s
            && pos_b <= e
    })
}

/// Expand a 1-based inclusive tile capture window `[lo, hi]` to include the full outer span of any
/// coalesced TRF interval of inclusive width `<= MAX_TRF_CLUSTER_SPAN_BP` that overlaps `[lo, hi]`,
/// preserving `Tiled == Untiled` cluster membership across tile seams.
#[inline]
pub fn expand_capture_bounds_for_trf(trf: &[(u32, u32)], lo: u32, hi: u32) -> (u32, u32) {
    if trf.is_empty() || lo == 0 || hi < lo {
        return (lo, hi);
    }
    let mut out_lo = lo;
    let mut out_hi = hi;
    // Leftmost interval overlapping `lo` (if any).
    let left_idx = trf.partition_point(|&(s, _)| s <= lo);
    if left_idx > 0 {
        if let Some(&(s, e)) = trf.get(left_idx - 1) {
            if e >= lo && e.saturating_sub(s) < MAX_TRF_CLUSTER_SPAN_BP {
                out_lo = out_lo.min(s);
                out_hi = out_hi.max(e);
            }
        }
    }
    // Rightmost interval overlapping `hi` (if any).
    let right_idx = trf.partition_point(|&(s, _)| s <= hi);
    if right_idx > 0 {
        if let Some(&(s, e)) = trf.get(right_idx - 1) {
            if e >= hi && e.saturating_sub(s) < MAX_TRF_CLUSTER_SPAN_BP {
                out_lo = out_lo.min(s);
                out_hi = out_hi.max(e);
            }
        }
    }
    (out_lo, out_hi)
}

impl SvTracks {
    /// Stream-load any configured opt-in SV annotation tracks once per engine run.
    ///
    /// When `graph_enabled` is `true`, all three tracks load all contigs so Pass 2 checks both
    /// anchor and off-target mate breakends (and MEI donor loci) consistently; otherwise each
    /// track filters to `target_chrs` when supplied.
    ///
    /// # Errors
    /// Returns [`VardictError::Io`] or [`VardictError::Parse`] on missing, non-regular,
    /// symlink-loop, oversized, or malformed BED inputs.
    pub fn load(
        trf_path: Option<&str>,
        blacklist_path: Option<&str>,
        rmsk_paths: &[String],
        target_chrs: Option<&BTreeSet<String>>,
        graph_enabled: bool,
    ) -> Result<Self, VardictError> {
        let filt = if graph_enabled { None } else { target_chrs };
        let tandem_repeats = match trf_path {
            Some(p) => load_simple_bed(Path::new(p), filt)?,
            None => BTreeMap::new(),
        };
        let blacklist = match blacklist_path {
            Some(p) => load_simple_bed(Path::new(p), filt)?,
            None => BTreeMap::new(),
        };
        let (rmsk, rmsk_labels) = if rmsk_paths.is_empty() {
            (BTreeMap::new(), Vec::new())
        } else {
            load_rmsk_beds(rmsk_paths, filt)?
        };
        Ok(Self {
            has_tandem_repeats: trf_path.is_some(),
            has_blacklist: blacklist_path.is_some(),
            has_rmsk: !rmsk_paths.is_empty(),
            tandem_repeats,
            blacklist,
            rmsk,
            rmsk_labels,
        })
    }

    #[inline]
    pub fn has_tandem_repeats(&self) -> bool {
        self.has_tandem_repeats
    }

    #[inline]
    pub fn has_blacklist(&self) -> bool {
        self.has_blacklist
    }

    #[inline]
    pub fn has_rmsk(&self) -> bool {
        self.has_rmsk
    }

    #[inline]
    pub fn trf_intervals_for_chr(&self, chr: &str) -> Option<&[(u32, u32)]> {
        self.tandem_repeats.get(chr).map(Vec::as_slice)
    }

    /// Returns `true` if either breakpoint (`pos1` or `end1`) overlaps `--sv-tandem-repeats`.
    #[inline]
    pub fn overlaps_trf(&self, chr: &str, pos1: u32, end1: u32) -> bool {
        self.tandem_repeats.get(chr).is_some_and(|arr| {
            point_overlaps_interval(arr, pos1)
                || (end1 != pos1 && point_overlaps_interval(arr, end1))
        })
    }

    /// Returns `true` if either breakpoint (`pos1` or `end1`) overlaps `--sv-blacklist`.
    #[inline]
    pub fn overlaps_blacklist(&self, chr: &str, pos1: u32, end1: u32) -> bool {
        self.blacklist.get(chr).is_some_and(|arr| {
            point_overlaps_interval(arr, pos1)
                || (end1 != pos1 && point_overlaps_interval(arr, end1))
        })
    }

    /// Returns the deterministic first RepeatMasker class label overlapping `pos1` or `end1`.
    #[inline]
    pub fn rmsk_class_at(&self, chr: &str, pos1: u32, end1: u32) -> Option<&str> {
        let track = self.rmsk.get(chr)?;
        self.point_rmsk_class(track, pos1).or_else(|| {
            if end1 != pos1 {
                self.point_rmsk_class(track, end1)
            } else {
                None
            }
        })
    }

    fn point_rmsk_class(&self, track: &RmskChrTrack, pos1: u32) -> Option<&str> {
        if pos1 == 0 || track.intervals.is_empty() {
            return None;
        }
        let hi = track.intervals.partition_point(|&(s, _, _)| s <= pos1);
        if hi == 0 {
            return None;
        }
        let mut best: Option<usize> = None;
        let mut idx = hi;
        while idx > 0 {
            idx -= 1;
            if track.prefix_max_end.get(idx).is_some_and(|&m| m < pos1) {
                break;
            }
            let Some(&(s, e, _)) = track.intervals.get(idx) else {
                break;
            };
            if pos1 >= s && pos1 <= e {
                best = Some(idx);
            }
        }
        let found = best?;
        let &(_, _, lbl_id) = track.intervals.get(found)?;
        self.rmsk_labels
            .get(usize::from(lbl_id))
            .map(String::as_str)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    /// Real-data provenance: interval coordinates mirror GRCh38 UCSC ENCODE blacklist v2
    /// (`chr10:38481300-38596500`), UCSC RepeatMasker LINE (`chr1:11504-11675`), and GIAB v3.6
    /// tandem-repeat BED formatting (pure interval-geometry and BED parser tests; zero DNA).
    #[test]
    fn loads_plain_and_gzip_tracks_coalesces_and_sanitizes() {
        let dir = tempfile::tempdir().unwrap();
        let trf_path = dir.path().join("trf.bed");
        std::fs::write(
            &trf_path,
            "\u{feff}# header\n   \ntrack name=trf\nchr21\t15000000\t15000500\nchr21\t15000500\t15001000\nchr21\t20000000\t20020000\nchr10\t38481300\t38481400\nchr5\t0\t10000\nchr5\t10010\t20011\n",
        )
        .unwrap();

        let blk_path = dir.path().join("encode_blacklist.bed.gz");
        {
            let f = File::create(&blk_path).unwrap();
            let mut gz = GzEncoder::new(f, Compression::fast());
            gz.write_all(b"chr10\t38481300\t38596500\tHigh Signal Region\n")
                .unwrap();
            gz.finish().unwrap();
        }

        let rmsk_bed3 = dir.path().join("GRCh38_ucsc_rmsk_LINE.bed.gz");
        {
            let f = File::create(&rmsk_bed3).unwrap();
            let mut gz = GzEncoder::new(f, Compression::fast());
            gz.write_all(b"chr1\t11504\t11675\nchr1\t20000\t20500\t\nchr1\t21000\t21500\t.\n")
                .unwrap();
            gz.finish().unwrap();
        }

        let rmsk_bed4 = dir.path().join("custom_rmsk.bed");
        std::fs::write(&rmsk_bed4, "chr2\t100\t200\tSINE/Alu;bad=val\n").unwrap();

        let mut target = BTreeSet::new();
        target.insert("chr21".to_string());
        let tracks = SvTracks::load(
            Some(trf_path.to_str().unwrap()),
            Some(blk_path.to_str().unwrap()),
            &[
                rmsk_bed3.to_str().unwrap().to_string(),
                rmsk_bed4.to_str().unwrap().to_string(),
            ],
            Some(&target),
            true,
        )
        .unwrap();

        assert!(tracks.has_tandem_repeats());
        assert!(tracks.has_blacklist());
        assert!(tracks.has_rmsk());

        // Coalesced [15000001..=15001000] + [20000001..=20020000] (20 kb > 10 kb cap).
        let chr21_trf = tracks.trf_intervals_for_chr("chr21").unwrap();
        assert_eq!(
            chr21_trf,
            &[(15_000_001, 15_001_000), (20_000_001, 20_020_000)]
        );
        assert!(tracks.overlaps_trf("chr21", 15_000_001, 15_000_001));
        assert!(!tracks.overlaps_trf("chr21", 15_000_000, 15_000_000));
        assert!(same_trf_cluster_interval(chr21_trf, 15_000_100, 15_000_900));
        assert!(!same_trf_cluster_interval(
            chr21_trf, 20_000_100, 20_000_500
        ));
        assert_eq!(
            expand_capture_bounds_for_trf(chr21_trf, 15_000_500, 15_002_000),
            (15_000_001, 15_002_000)
        );
        assert_eq!(
            expand_capture_bounds_for_trf(chr21_trf, 20_005_000, 20_010_000),
            (20_005_000, 20_010_000)
        );

        // Exact 10,000 bp inclusive boundary: [1..=10000] allowed, [10011..=20011] (10,001 bp) rejected.
        let chr5_trf = tracks.trf_intervals_for_chr("chr5").unwrap();
        assert!(same_trf_cluster_interval(chr5_trf, 1, 10_000));
        assert!(!same_trf_cluster_interval(chr5_trf, 10_011, 20_011));

        // graph_enabled=true retained non-target TRF, blacklist & rmsk contigs.
        assert!(tracks.overlaps_trf("chr10", 38_481_301, 38_481_301));
        assert!(tracks.overlaps_blacklist("chr10", 38_481_301, 38_481_301));
        assert_eq!(tracks.rmsk_class_at("chr1", 11_505, 11_505), Some("LINE"));
        // Empty and "." BED4 col-4 cells fall back to filename-inferred LINE.
        assert_eq!(tracks.rmsk_class_at("chr1", 20_100, 20_100), Some("LINE"));
        assert_eq!(tracks.rmsk_class_at("chr1", 21_100, 21_100), Some("LINE"));
        assert_eq!(
            tracks.rmsk_class_at("chr2", 101, 101),
            Some("SINE/Alu_bad_val")
        );

        // Invalid BED / missing file fail fast.
        let bad = dir.path().join("bad.bed");
        std::fs::write(&bad, "chr1\t200\t100\n").unwrap();
        assert!(SvTracks::load(Some(bad.to_str().unwrap()), None, &[], None, false).is_err());
        assert!(SvTracks::load(
            Some(dir.path().join("missing.bed").to_str().unwrap()),
            None,
            &[],
            None,
            false
        )
        .is_err());
    }

    #[test]
    fn rmsk_filename_inference_flag_order_and_nested_overlap_prefix_max_end() {
        assert_eq!(
            infer_rmsk_label_from_path(Path::new("germline_SINE.bed")),
            "SINE"
        );
        assert_eq!(
            infer_rmsk_label_from_path(Path::new("baseline_SINE.bed")),
            "SINE"
        );
        assert_eq!(
            infer_rmsk_label_from_path(Path::new("pipeline_Alu.bed.gz")),
            "SINE"
        );
        assert_eq!(
            infer_rmsk_label_from_path(Path::new("interval_DNA.bed")),
            "DNA"
        );
        assert_eq!(
            infer_rmsk_label_from_path(Path::new("saturation_LINE.bed")),
            "LINE"
        );
        assert_eq!(
            infer_rmsk_label_from_path(Path::new("simple_repeat.bed")),
            "Simple_repeat"
        );

        let dir = tempfile::tempdir().unwrap();
        let line_bed = dir.path().join("rmsk_LINE.bed");
        let sine_bed = dir.path().join("rmsk_SINE.bed");
        // Wide LINE [1..=5000000] wraps narrow SINE [2500000..=2500100]; nested lookup at 2500050
        // must still discover LINE (earlier start), and at 3000000 must still hit LINE via prefix_max_end.
        std::fs::write(&line_bed, "chr1\t0\t5000000\n").unwrap();
        std::fs::write(&sine_bed, "chr1\t2499999\t2500100\n").unwrap();
        let a = SvTracks::load(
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
        let b = SvTracks::load(
            None,
            None,
            &[
                sine_bed.to_str().unwrap().to_string(),
                line_bed.to_str().unwrap().to_string(),
            ],
            None,
            true,
        )
        .unwrap();
        assert_eq!(a.rmsk_class_at("chr1", 2_500_050, 2_500_050), Some("LINE"));
        assert_eq!(b.rmsk_class_at("chr1", 2_500_050, 2_500_050), Some("LINE"));
        assert_eq!(a.rmsk_class_at("chr1", 3_000_000, 3_000_000), Some("LINE"));
        assert_eq!(b.rmsk_class_at("chr1", 3_000_000, 3_000_000), Some("LINE"));
    }

    #[cfg(unix)]
    #[test]
    fn follows_symlink_track_and_rejects_directory_and_fifo() {
        let dir = tempfile::tempdir().unwrap();
        let real = dir.path().join("real.bed");
        let link = dir.path().join("link.bed");
        let fifo = dir.path().join("pipe.bed");
        std::fs::write(&real, "chr1\t10\t20\n").unwrap();
        std::os::unix::fs::symlink(&real, &link).unwrap();
        let tracks = SvTracks::load(Some(link.to_str().unwrap()), None, &[], None, false).unwrap();
        assert!(tracks.overlaps_trf("chr1", 11, 20));
        assert!(
            SvTracks::load(Some(dir.path().to_str().unwrap()), None, &[], None, false).is_err()
        );

        // Creating a writerless FIFO must fail fast without blocking inside open().
        let mk = std::process::Command::new("mkfifo")
            .arg(&fifo)
            .status()
            .expect("mkfifo");
        assert!(mk.success());
        assert!(SvTracks::load(Some(fifo.to_str().unwrap()), None, &[], None, false).is_err());
    }
}
