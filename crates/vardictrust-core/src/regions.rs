//! BED region parsing and region tiling logic.
//!
//! Ports Region.java and RegionBuilder.java.

use crate::config::Config;
use crate::types::{Pos1, VardictError};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// Information for amplicon-based variant calling.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AmpliconInfo {
    pub insert_start: Pos1,
    pub insert_end: Pos1,
}

/// Represents a genomic region parsed from BED or command line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    pub chr: String,
    pub start: Pos1,
    pub end: Pos1,
    pub gene: String,
    pub amplicon: Option<AmpliconInfo>,
}

/// Represents a tiled sub-interval of a Region with active boundaries and surrounding overlap halo.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Tile {
    pub chr: String,
    pub start: Pos1,
    pub end: Pos1,
    pub gene: String,
    pub halo_start: Pos1,
    pub halo_end: Pos1,
    pub amplicon: Option<AmpliconInfo>,
    pub original_start: Pos1,
    pub original_end: Pos1,
}

/// Helper struct for BED row column indexes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BedRowFormat {
    pub chr_column: usize,
    pub start_column: usize,
    pub end_column: usize,
    pub thick_start_column: usize,
    pub thick_end_column: usize,
    pub gene_column: usize,
}

/// Custom format used when 4-column BED file is auto-detected.
/// Note: VarDictJava has a known bug/design where it sets thick_start to column 3 (gene),
/// thick_end to column 1 (start), and gene_column to column 2 (end). We emulate this exactly!
pub const CUSTOM_BED_ROW_FORMAT: BedRowFormat = BedRowFormat {
    chr_column: 0,
    start_column: 1,
    end_column: 2,
    thick_start_column: 3,
    thick_end_column: 1,
    gene_column: 2,
};

/// Format used for amplicon BED files.
pub const AMP_BED_ROW_FORMAT: BedRowFormat = BedRowFormat {
    chr_column: 0,
    start_column: 1,
    end_column: 2,
    thick_start_column: 6,
    thick_end_column: 7,
    gene_column: 3,
};

/// Resolves the 0-based BED gene column (`col_gene`) for CLI and preset configurations (`AR-20`).
///
/// Non-amplicon workflow presets (`Wgs | Somatic | Wes | Ctdna | Hifi | Ont | Ultima`) seed standard 4-column BED
/// `col_gene = Some(3)` (1-based column 4, with graceful 3-column fallback to `chr` in
/// [`parse_bed_from_reader`]). When custom coordinate flags switch away from standard BED columns
/// `(0, 1, 2)` or assign column 4 (`index 3`) to a segment bound without an explicit `-g` flag,
/// this helper falls back to `Configuration.java`'s 13-column UCSC `refGene` default (`Some(12)`).
pub fn resolve_preset_col_gene(
    preset: Option<crate::config::WorkflowPreset>,
    explicit_col_gene_1based: Option<usize>,
    resolved_coords_0based: (usize, usize, usize),
    resolved_col_seg_start: usize,
    resolved_col_seg_end: usize,
    base_col_gene: Option<usize>,
) -> Option<usize> {
    use crate::config::WorkflowPreset;

    match explicit_col_gene_1based {
        Some(g) => (g > 0).then(|| g.saturating_sub(1)),
        None if matches!(
            preset,
            Some(
                WorkflowPreset::Wgs
                    | WorkflowPreset::Somatic
                    | WorkflowPreset::Wes
                    | WorkflowPreset::Ctdna
                    | WorkflowPreset::Hifi
                    | WorkflowPreset::Ont
                    | WorkflowPreset::Ultima
            )
        ) && (resolved_coords_0based != (0, 1, 2)
            || resolved_col_seg_start == 3
            || resolved_col_seg_end == 3) =>
        {
            Config::default().col_gene
        }
        None => base_col_gene,
    }
}

/// Corrects chromosome name according to active chromosomes in the BAM header.
pub fn correct_chromosome(chromosomes_lengths: &HashMap<String, usize>, chr: &str) -> String {
    if chromosomes_lengths.contains_key(chr) {
        chr.to_string()
    } else if let Some(stripped) = chr.strip_prefix("chr") {
        stripped.to_string()
    } else {
        format!("chr{}", chr)
    }
}

/// Tils a Region into overlapping windows (with a surrounding halo context).
pub fn tile(region: &Region, tile_size: u32, halo: u32) -> Vec<Tile> {
    let tile_size = tile_size.max(1);
    let mut tiles = Vec::new();
    let reg_start = region.start.0;
    let reg_end = region.end.0;

    let mut curr_start = reg_start;
    while curr_start <= reg_end {
        // Subtract first: tile_size >= 1 so this never underflows, and the
        // terminal tile reaches reg_end (saturating add-then-sub would stall
        // one base short at u32::MAX and spin forever).
        let mut curr_end = curr_start.saturating_add(tile_size.saturating_sub(1));
        if curr_end > reg_end {
            curr_end = reg_end;
        }

        let mut halo_start_val = if curr_start > halo {
            curr_start - halo
        } else {
            1
        };
        if halo_start_val < reg_start {
            halo_start_val = reg_start;
        }

        let mut halo_end_val = curr_end.saturating_add(halo);
        if halo_end_val > reg_end {
            halo_end_val = reg_end;
        }

        tiles.push(Tile {
            chr: region.chr.clone(),
            start: Pos1(curr_start),
            end: Pos1(curr_end),
            gene: region.gene.clone(),
            halo_start: Pos1(halo_start_val),
            halo_end: Pos1(halo_end_val),
            amplicon: region.amplicon.clone(),
            original_start: region.start,
            original_end: region.end,
        });

        if curr_end >= reg_end {
            break;
        }

        curr_start = curr_start.saturating_add(tile_size);
    }

    tiles
}

/// Maximum genomic span (`32,768 bp` = half a `64 KiB` BGZF block, `M-DOCUMENTED-MAGIC`)
/// across which consecutive unsplit BED tiles on the same chromosome may be merged into
/// one worker batch (`AR-19`). Preserves per-worker BGZF block locality on adjacent exons
/// while preventing distant high-depth exons from fusing into non-stealable batches.
pub const MAX_UNSPLIT_BATCH_BP: u32 = 32_768;

/// Default maximum number of adjacent unsplit tiles per worker batch (`4`, `M-DOCUMENTED-MAGIC`),
/// balancing task/channel amortization on large exome/AML panels against Rayon work-stealing
/// granularity on skewed exons (`AR-19`).
pub const DEFAULT_MAX_BATCH_TILES: usize = 4;

/// Groups consecutive small tiles on the same chromosome into coarse-grained
/// batches (`EBO-3`) so high-region-count Exome BEDs (~300k exons) amortize
/// Rayon/Condvar/channel scheduling and preserve per-thread BGZF block locality (`M-THROUGHPUT`).
///
/// Invariants:
/// - Effective batch size is capped at `(tiles.len() / (num_threads.max(1) * 4)).clamp(1, max_batch_tiles)`
///   so small BEDs (`tiles.len() <= num_threads * 4`) never merge tiles and
///   always keep all worker threads busy.
/// - Split sub-tiles of a large region (`tile.start != tile.original_start || tile.end != tile.original_end`),
///   tiles whose cumulative base count exceeds `target_batch_bp`, or tiles whose genomic span
///   from the batch's first tile (`tile.halo_end - first.halo_start + 1`) exceeds `target_batch_bp`
///   are never merged (`AR-19`).
/// - Batches never cross chromosome boundaries (`curr.chr != prev.chr`).
pub fn batch_tiles(
    tiles: Vec<Tile>,
    target_batch_bp: u32,
    max_batch_tiles: usize,
    num_threads: usize,
) -> Vec<Vec<Tile>> {
    if tiles.is_empty() {
        return Vec::new();
    }
    let min_batches = num_threads.max(1).saturating_mul(4);
    let effective_max = (tiles.len() / min_batches).clamp(1, max_batch_tiles.max(1));
    if effective_max == 1 {
        return tiles.into_iter().map(|t| vec![t]).collect();
    }

    let mut batches: Vec<Vec<Tile>> = Vec::with_capacity(tiles.len() / effective_max + 1);
    let mut current_batch: Vec<Tile> = Vec::with_capacity(effective_max);
    let mut current_bp: u32 = 0;
    let mut batch_first_start: u32 = 0;

    for t in tiles {
        let tile_bp = t
            .halo_end
            .0
            .saturating_sub(t.halo_start.0)
            .saturating_add(1);
        let is_split_tile = t.start != t.original_start || t.end != t.original_end;

        let can_append = !current_batch.is_empty()
            && !is_split_tile
            && current_batch.len() < effective_max
            && current_bp.saturating_add(tile_bp) <= target_batch_bp
            && t.halo_end.0 >= batch_first_start
            && t.halo_end
                .0
                .saturating_sub(batch_first_start)
                .saturating_add(1)
                <= target_batch_bp
            && current_batch.last().is_some_and(|prev| {
                prev.chr == t.chr
                    && prev.start == prev.original_start
                    && prev.end == prev.original_end
            });

        if can_append {
            current_bp = current_bp.saturating_add(tile_bp);
            current_batch.push(t);
        } else {
            if !current_batch.is_empty() {
                batches.push(std::mem::replace(
                    &mut current_batch,
                    Vec::with_capacity(effective_max),
                ));
            }
            current_bp = tile_bp;
            batch_first_start = t.halo_start.0;
            current_batch.push(t);
        }
    }

    if !current_batch.is_empty() {
        batches.push(current_batch);
    }

    batches
}

/// Helper to parse a non-negative `i32`-bounded coordinate from string with comma removal.
///
/// Ports `RegionBuilder.java` (`Integer.parseInt(s.replaceAll(",", ""))`): rejects values
/// above `i32::MAX` (`2_147_483_647`) instead of silently wrapping to negative `i32`.
pub fn parse_int_with_commas(s: &str) -> Result<u32, VardictError> {
    let trimmed = s.trim();
    let clean: std::borrow::Cow<'_, str> = if !trimmed.contains(',') {
        std::borrow::Cow::Borrowed(trimmed)
    } else {
        std::borrow::Cow::Owned(trimmed.replace(',', ""))
    };
    let v = clean
        .trim()
        .parse::<u32>()
        .map_err(|e| VardictError::Parse(format!("invalid integer '{}': {}", s, e)))?;
    if v > i32::MAX as u32 {
        return Err(VardictError::Parse(format!(
            "invalid integer '{}': exceeds 2147483647",
            s
        )));
    }
    Ok(v)
}

thread_local! {
    static JAVA_SPLIT_REGEX_CACHE: std::cell::RefCell<Option<(String, regex::Regex)>> =
        const { std::cell::RefCell::new(None) };
}

/// Ports `String.split(delimiter)` (`java.lang.String.split(regex, 0)`):
/// splits `line` by regex `delim` and discards trailing empty segments when `parts.len() > 1`.
pub fn java_split<'a>(line: &'a str, delim: &str) -> Result<Vec<&'a str>, VardictError> {
    let mut parts: Vec<&'a str> = if delim == "\t" || delim == r"\t" {
        line.split('\t').collect()
    } else if delim.len() == 1
        && !delim.starts_with([
            '.', '$', '^', '{', '[', '(', '|', ')', '*', '+', '?', '\\', '}', ']',
        ])
    {
        line.split(delim).collect()
    } else {
        JAVA_SPLIT_REGEX_CACHE.with(|cell| {
            let mut cache = cell.borrow_mut();
            let needs_compile = match cache.as_ref() {
                Some((cached_delim, _)) => cached_delim != delim,
                None => true,
            };
            if needs_compile {
                let compiled = regex::RegexBuilder::new(delim)
                    .unicode(false)
                    .size_limit(1 << 20)
                    .dfa_size_limit(1 << 20)
                    .build()
                    .map_err(|e| {
                        VardictError::Parse(format!("invalid delimiter regex '{delim}': {e}"))
                    })?;
                *cache = Some((delim.to_string(), compiled));
            }
            match cache.as_ref() {
                Some((_, re)) => Ok(re.split(line).collect()),
                None => Err(VardictError::Other(
                    "regex cache empty after compile".to_string(),
                )),
            }
        })?
    };
    if parts.len() > 1 {
        while parts.last().is_some_and(|s| s.is_empty()) {
            parts.pop();
        }
    }
    Ok(parts)
}

/// Maximum allowed uncompressed BED byte volume (`512 MiB`).
pub const MAX_BED_BYTES: u64 = 512 * 1024 * 1024;
/// Maximum allowed total parsed `Region` entries across a BED input (`10_000_000`).
pub const MAX_TOTAL_REGIONS: usize = 10_000_000;

fn validate_region_chr_and_gene(chr: &str, gene: &str) -> Result<(), VardictError> {
    if chr.is_empty()
        || chr
            .bytes()
            .any(|b| b <= 0x20 || b == 0x7F || matches!(b, b',' | b'>'))
    {
        return Err(VardictError::Parse(format!(
            "Invalid region chromosome name '{chr}': must not be empty or contain whitespace, ASCII control bytes, ',', or '>'"
        )));
    }
    if gene.bytes().any(|b| b < 0x20 || b == 0x7F) {
        return Err(VardictError::Parse(
            "Invalid region gene name: must not contain ASCII control characters or tabs"
                .to_string(),
        ));
    }
    Ok(())
}
const BED_GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

#[inline]
fn normalize_bed_line(line: &str, is_first_line: bool) -> &str {
    let without_bom = if is_first_line {
        line.strip_prefix('\u{feff}').unwrap_or(line)
    } else {
        line
    };
    let without_lf = without_bom.strip_suffix('\n').unwrap_or(without_bom);
    without_lf.trim_end_matches('\r')
}

#[derive(Debug)]
struct PrefixedRead<R> {
    prefix: [u8; 2],
    pos: u8,
    len: u8,
    inner: R,
}

impl<R: Read> Read for PrefixedRead<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let pos = usize::from(self.pos);
        let len = usize::from(self.len);
        if pos < len {
            let rem = self.prefix.get(pos..len).unwrap_or(&[]);
            let n = rem.len().min(buf.len());
            if let (Some(dst), Some(src)) = (buf.get_mut(..n), rem.get(..n)) {
                dst.copy_from_slice(src);
            }
            self.pos = self.pos.saturating_add(n as u8);
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

enum BedReaderInner<R> {
    Plain(BufReader<std::io::Take<PrefixedRead<R>>>),
    Gz(Box<BufReader<std::io::Take<flate2::read::MultiGzDecoder<PrefixedRead<R>>>>>),
}

impl<R: Read> Read for BedReaderInner<R> {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        match self {
            Self::Plain(r) => r.read(buf),
            Self::Gz(r) => r.read(buf),
        }
    }
}

impl<R: Read> BufRead for BedReaderInner<R> {
    #[inline]
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        match self {
            Self::Plain(r) => r.fill_buf(),
            Self::Gz(r) => r.fill_buf(),
        }
    }

    #[inline]
    fn consume(&mut self, amt: usize) {
        match self {
            Self::Plain(r) => r.consume(amt),
            Self::Gz(r) => r.consume(amt),
        }
    }
}

/// Concrete streaming BED reader supporting plain text, `.bed.gz`, and multi-member `.bed.bgz`
/// without seeking (compatible with pipes/FIFOs) and capping uncompressed bytes at
/// `MAX_BED_BYTES + 1`.
pub struct BedReader {
    inner: BedReaderInner<File>,
}

impl std::fmt::Debug for BedReader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let encoding = match &self.inner {
            BedReaderInner::Plain(_) => "plain",
            BedReaderInner::Gz(_) => "gzip",
        };
        f.debug_struct("BedReader")
            .field("encoding", &encoding)
            .finish_non_exhaustive()
    }
}

impl Read for BedReader {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        self.inner.read(buf)
    }
}

impl BufRead for BedReader {
    #[inline]
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        self.inner.fill_buf()
    }

    #[inline]
    fn consume(&mut self, amt: usize) {
        self.inner.consume(amt);
    }
}

fn open_bed_reader_from_read<R: Read>(
    mut source: R,
    max_bytes: u64,
) -> Result<BedReaderInner<R>, VardictError> {
    let mut magic = [0u8; 2];
    let mut n = 0usize;
    while let Some(dst) = magic.get_mut(n..) {
        if dst.is_empty() {
            break;
        }
        match source.read(dst) {
            Ok(0) => break,
            Ok(k) => n = n.saturating_add(k),
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(VardictError::Io(e)),
        }
    }

    let prefixed = PrefixedRead {
        prefix: magic,
        pos: 0,
        len: n as u8,
        inner: source,
    };
    let cap = max_bytes.saturating_add(1);
    if n == 2 && magic == BED_GZIP_MAGIC {
        Ok(BedReaderInner::Gz(Box::new(BufReader::new(
            flate2::read::MultiGzDecoder::new(prefixed).take(cap),
        ))))
    } else {
        Ok(BedReaderInner::Plain(BufReader::new(prefixed.take(cap))))
    }
}

/// Opens a BED input path (plain text, `.bed.gz`, or multi-member `.bed.bgz`) as a concrete
/// [`BedReader`], loop-probing up to 2 magic bytes without seeking so pipes/FIFOs work.
///
/// `BedReader` caps uncompressed bytes read at `MAX_BED_BYTES + 1`; higher-level BED parsers
/// ([`read_bed_lines`], [`parse_bed_from_reader`], and [`detect_amplicon_bed_from_reader`])
/// convert inputs exceeding `MAX_BED_BYTES` into [`VardictError::Parse`].
pub fn open_bed_reader<P: AsRef<Path>>(path: P) -> Result<BedReader, VardictError> {
    let file = File::open(path)?;
    Ok(BedReader {
        inner: open_bed_reader_from_read(file, MAX_BED_BYTES)?,
    })
}

trait BedLineSource {
    fn next_normalized_line(&mut self) -> Result<Option<&str>, VardictError>;
}

struct ReaderBedLines<R> {
    reader: R,
    raw_buf: Vec<u8>,
    max_bytes: u64,
    total_bytes: u64,
    line_idx: usize,
}

impl<R: BufRead> ReaderBedLines<R> {
    fn new(reader: R, max_bytes: u64) -> Self {
        Self {
            reader,
            raw_buf: Vec::new(),
            max_bytes,
            total_bytes: 0,
            line_idx: 0,
        }
    }
}

impl<R: BufRead> BedLineSource for ReaderBedLines<R> {
    fn next_normalized_line(&mut self) -> Result<Option<&str>, VardictError> {
        self.raw_buf.clear();
        let remaining_budget = self
            .max_bytes
            .saturating_add(1)
            .saturating_sub(self.total_bytes);
        let mut bytes_read = 0u64;
        loop {
            let rem = remaining_budget.saturating_sub(bytes_read);
            if rem == 0 {
                break;
            }
            let available = match self.reader.fill_buf() {
                Ok(buf) => buf,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(VardictError::Io(e)),
            };
            if available.is_empty() {
                break;
            }
            let cap = usize::try_from(rem)
                .unwrap_or(usize::MAX)
                .min(available.len());
            let window = available.get(..cap).unwrap_or(available);
            // BufferedReader.readLine semantics: `\n`, `\r\n`, or a lone `\r` terminate a line.
            if let Some(term_idx) = window.iter().position(|&b| b == b'\n' || b == b'\r') {
                let is_cr = window.get(term_idx) == Some(&b'\r');
                let mut take_len = term_idx.saturating_add(1);
                if is_cr && window.get(term_idx.saturating_add(1)) == Some(&b'\n') {
                    take_len = take_len.saturating_add(1);
                }
                let cr_at_window_end = is_cr && term_idx.saturating_add(1) == window.len();
                if let Some(slice) = window.get(..take_len) {
                    self.raw_buf.extend_from_slice(slice);
                }
                self.reader.consume(take_len);
                bytes_read = bytes_read.saturating_add(take_len as u64);
                // A CRLF split across fill_buf chunks must stay one separator, not an empty line.
                if cr_at_window_end && rem > bytes_read {
                    loop {
                        match self.reader.fill_buf() {
                            Ok(next) => {
                                if next.first() == Some(&b'\n') {
                                    self.reader.consume(1);
                                    bytes_read = bytes_read.saturating_add(1);
                                }
                                break;
                            }
                            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                            Err(e) => return Err(VardictError::Io(e)),
                        }
                    }
                }
                break;
            }
            self.raw_buf.extend_from_slice(window);
            let consumed = window.len();
            self.reader.consume(consumed);
            bytes_read = bytes_read.saturating_add(consumed as u64);
        }
        if bytes_read == 0 {
            return Ok(None);
        }
        self.total_bytes = self.total_bytes.saturating_add(bytes_read);
        if self.total_bytes > self.max_bytes {
            return Err(VardictError::Parse(format!(
                "BED input exceeds maximum allowed uncompressed size ({} bytes)",
                self.max_bytes
            )));
        }
        let line_str = std::str::from_utf8(&self.raw_buf).map_err(|_| {
            VardictError::Io(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "stream did not contain valid UTF-8",
            ))
        })?;
        let is_first = self.line_idx == 0;
        self.line_idx = self.line_idx.saturating_add(1);
        Ok(Some(normalize_bed_line(line_str, is_first)))
    }
}

struct SliceBedLines<'a> {
    lines: &'a [String],
    idx: usize,
}

impl<'a> SliceBedLines<'a> {
    fn new(lines: &'a [String]) -> Self {
        Self { lines, idx: 0 }
    }
}

impl<'a> BedLineSource for SliceBedLines<'a> {
    fn next_normalized_line(&mut self) -> Result<Option<&str>, VardictError> {
        let Some(line) = self.lines.get(self.idx) else {
            return Ok(None);
        };
        let is_first = self.idx == 0;
        self.idx = self.idx.saturating_add(1);
        Ok(Some(normalize_bed_line(line, is_first)))
    }
}

fn read_bed_lines_with_limit<R: BufRead>(
    reader: R,
    max_bytes: u64,
) -> Result<Vec<String>, VardictError> {
    let mut src = ReaderBedLines::new(reader, max_bytes);
    let mut out = Vec::new();
    while let Some(line) = src.next_normalized_line()? {
        out.push(line.to_owned());
    }
    Ok(out)
}

/// Reads all BED lines from `path` (plain, `.bed.gz`, or `.bed.bgz`) in a single pass with
/// bounded uncompressed byte accounting, line-0 UTF-8 BOM stripping, and trailing `\r` removal.
pub fn read_bed_lines<P: AsRef<Path>>(path: P) -> Result<Vec<String>, VardictError> {
    let reader = open_bed_reader(path)?;
    read_bed_lines_with_limit(reader, MAX_BED_BYTES)
}

fn detect_amplicon_bed_from_source<S: BedLineSource>(
    source: &mut S,
    delimiter: &str,
) -> Result<bool, VardictError> {
    while let Some(line) = source.next_normalized_line()? {
        if line.starts_with('#') || line.starts_with("browser") || line.starts_with("track") {
            continue;
        }
        let a = java_split(line, delimiter)?;
        if let [_, a1, a2, _, _, _, a6, a7] = a.as_slice() {
            if let (Ok(s1), Ok(e1), Ok(s2), Ok(e2)) = (
                parse_int_with_commas(a1),
                parse_int_with_commas(a2),
                parse_int_with_commas(a6),
                parse_int_with_commas(a7),
            ) {
                if s2 >= s1 && e2 <= e1 {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Ports `VarDictLauncher.java:139-176`: scans non-header (`#`, `browser`, `track`) lines of a
/// BED reader and returns `true` iff any line has 8 columns with integer columns `1, 2, 6, 7`
/// satisfying `a[6] >= a[1]` and `a[7] <= a[2]`.
pub fn detect_amplicon_bed_from_reader<R: BufRead>(
    reader: R,
    delimiter: &str,
) -> Result<bool, VardictError> {
    let mut source = ReaderBedLines::new(reader, MAX_BED_BYTES);
    detect_amplicon_bed_from_source(&mut source, delimiter)
}

/// Pre-buffered single-pass counterpart to [`detect_amplicon_bed_from_reader`].
pub fn detect_amplicon_bed_from_lines(
    lines: &[String],
    delimiter: &str,
) -> Result<bool, VardictError> {
    let mut source = SliceBedLines::new(lines);
    detect_amplicon_bed_from_source(&mut source, delimiter)
}

/// File-path wrapper around [`detect_amplicon_bed_from_reader`].
pub fn detect_amplicon_bed<P: AsRef<Path>>(path: P, delimiter: &str) -> Result<bool, VardictError> {
    let reader = open_bed_reader(path)?;
    detect_amplicon_bed_from_reader(reader, delimiter)
}

fn parse_non_amp_bed_from_source<S: BedLineSource>(
    source: &mut S,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
) -> Result<Vec<Vec<Region>>, VardictError> {
    parse_non_amp_bed_from_source_with_limit(
        source,
        config,
        chromosomes_lengths,
        zero_based_override,
        MAX_TOTAL_REGIONS,
    )
}

fn parse_non_amp_bed_from_source_with_limit<S: BedLineSource>(
    source: &mut S,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
    max_regions: usize,
) -> Result<Vec<Vec<Region>>, VardictError> {
    let effective_override =
        zero_based_override.or_else(|| config.zero_based_defined.then_some(config.zero_based));
    // RegionBuilder.java:42-55: the 4-column auto-detect mutates `isZeroBased`/`format` for the
    // whole file, so both persist across lines.
    let mut is_zero_based = effective_override.unwrap_or(config.zero_based);
    let mut format = BedRowFormat {
        chr_column: config.col_chr,
        start_column: config.col_start,
        end_column: config.col_end,
        thick_start_column: config.col_seg_start,
        thick_end_column: config.col_seg_end,
        gene_column: config.col_gene.unwrap_or(usize::MAX),
    };

    let mut segs = Vec::new();
    let mut total_regions = 0usize;

    while let Some(line) = source.next_normalized_line()? {
        if line.trim().is_empty()
            || line.starts_with('#')
            || line.starts_with("browser")
            || line.starts_with("track")
        {
            continue;
        }

        let cols = java_split(line, &config.delimiter)?;

        // Auto-detect 4-column BED format (RegionBuilder.java:48-62)
        if let (None, [_, c1, c2, _]) = (config.column_for_chromosome, cols.as_slice()) {
            let a1 = parse_int_with_commas(c1)?;
            let a2 = parse_int_with_commas(c2)?;
            if a1 <= a2 {
                format = CUSTOM_BED_ROW_FORMAT;
                if effective_override.is_none() {
                    is_zero_based = true;
                }
            }
        }

        let (
            Some(&chr_col),
            Some(&start_col),
            Some(&end_col),
            Some(&thick_start_col),
            Some(&thick_end_col),
        ) = (
            cols.get(format.chr_column),
            cols.get(format.start_column),
            cols.get(format.end_column),
            cols.get(format.thick_start_column),
            cols.get(format.thick_end_column),
        )
        else {
            return Err(VardictError::Parse(format!(
                "Region line has {} columns, expected at least {} (for 3-, 5-, or 6-column non-amplicon BED files, pass -c 1 -S 2 -E 3 -z for standard 0-based BED or -c 1 -S 2 -E 3 for 1-based regions)",
                cols.len(),
                format.thick_end_column.saturating_add(1)
            )));
        };

        let chr = correct_chromosome(chromosomes_lengths, chr_col);
        let cds_start = parse_int_with_commas(start_col)?;
        let cds_end = parse_int_with_commas(end_col)?;

        let gene = match cols.get(format.gene_column) {
            Some(&g) => g.to_string(),
            None => chr.clone(),
        };
        validate_region_chr_and_gene(&chr, &gene)?;

        let mut thick_regions = Vec::new();

        for (ts_str, te_str) in thick_start_col.split(',').zip(thick_end_col.split(',')) {
            if ts_str.trim().is_empty() || te_str.trim().is_empty() {
                continue;
            }

            let thick_start_val = parse_int_with_commas(ts_str)?;
            let thick_end_val = parse_int_with_commas(te_str)?;

            if cds_start > thick_end_val {
                continue;
            }
            if cds_end > thick_end_val {
                break;
            }

            let mut thick_start = thick_start_val as i32;
            let mut thick_end = thick_end_val as i32;

            if thick_start < cds_start as i32 {
                thick_start = cds_start as i32;
            }
            if thick_end > cds_end as i32 {
                thick_end = cds_end as i32;
            }

            thick_start = thick_start.saturating_sub(config.extension);
            thick_end = thick_end.saturating_add(config.extension);

            if is_zero_based && thick_start < thick_end {
                thick_start = thick_start.saturating_add(1);
            }

            if thick_start > thick_end {
                continue;
            }

            if total_regions >= max_regions {
                return Err(VardictError::Parse(format!(
                    "BED input exceeds maximum allowed region count of {max_regions}"
                )));
            }
            total_regions += 1;

            let final_start = std::cmp::max(1, thick_start) as u32;
            let final_end = std::cmp::max(1, thick_end) as u32;

            thick_regions.push(Region {
                chr: chr.clone(),
                start: Pos1(final_start),
                end: Pos1(final_end),
                gene: gene.clone(),
                amplicon: None,
            });
        }
        segs.push(thick_regions);
    }

    Ok(segs)
}

/// Parses BED file in non-amplicon mode.
pub fn parse_non_amp_bed_from_reader<R: BufRead>(
    reader: R,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
) -> Result<Vec<Vec<Region>>, VardictError> {
    let mut source = ReaderBedLines::new(reader, MAX_BED_BYTES);
    parse_non_amp_bed_from_source(
        &mut source,
        config,
        chromosomes_lengths,
        zero_based_override,
    )
}

fn parse_amp_bed_from_source<S: BedLineSource>(
    source: &mut S,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
) -> Result<Vec<Vec<Region>>, VardictError> {
    parse_amp_bed_from_source_with_limit(
        source,
        config,
        chromosomes_lengths,
        zero_based_override,
        MAX_TOTAL_REGIONS,
    )
}

fn parse_amp_bed_from_source_with_limit<S: BedLineSource>(
    source: &mut S,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
    max_regions: usize,
) -> Result<Vec<Vec<Region>>, VardictError> {
    let is_zero_based = config.zero_based;
    let mut tsegs: indexmap::IndexMap<String, Vec<Region>> = indexmap::IndexMap::new();
    let mut total_regions = 0usize;

    while let Some(line) = source.next_normalized_line()? {
        if line.trim().is_empty()
            || line.starts_with('#')
            || line.starts_with("browser")
            || line.starts_with("track")
        {
            continue;
        }

        let cols = java_split(line, &config.delimiter)?;

        let (
            Some(&chr_col),
            Some(&start_col),
            Some(&end_col),
            Some(&gene_col),
            Some(&thick_start_col),
            Some(&thick_end_col),
        ) = (
            cols.get(AMP_BED_ROW_FORMAT.chr_column),
            cols.get(AMP_BED_ROW_FORMAT.start_column),
            cols.get(AMP_BED_ROW_FORMAT.end_column),
            cols.get(AMP_BED_ROW_FORMAT.gene_column),
            cols.get(AMP_BED_ROW_FORMAT.thick_start_column),
            cols.get(AMP_BED_ROW_FORMAT.thick_end_column),
        )
        else {
            return Err(VardictError::Parse(format!(
                "Amplicon BED line has fewer than 8 columns (got {}): '{}'",
                cols.len(),
                line.trim()
            )));
        };

        let chr = correct_chromosome(chromosomes_lengths, chr_col);
        let mut start = parse_int_with_commas(start_col)? as i32;
        let end = parse_int_with_commas(end_col)? as i32;
        let gene = gene_col.to_string();
        validate_region_chr_and_gene(&chr, &gene)?;
        if total_regions >= max_regions {
            return Err(VardictError::Parse(format!(
                "Amplicon BED input exceeds maximum allowed region count of {max_regions}"
            )));
        }
        total_regions += 1;
        let mut insert_start = parse_int_with_commas(thick_start_col)? as i32;
        let insert_end = parse_int_with_commas(thick_end_col)? as i32;

        let active_zero_based = zero_based_override.unwrap_or(is_zero_based);

        if active_zero_based && start < end {
            start = start.saturating_add(1);
            insert_start = insert_start.saturating_add(1);
        }

        let final_start = std::cmp::max(1, start) as u32;
        let final_end = std::cmp::max(1, end) as u32;
        let final_insert_start = std::cmp::max(1, insert_start) as u32;
        let final_insert_end = std::cmp::max(1, insert_end) as u32;

        let reg = Region {
            chr: chr.clone(),
            start: Pos1(final_start),
            end: Pos1(final_end),
            gene,
            amplicon: Some(AmpliconInfo {
                insert_start: Pos1(final_insert_start),
                insert_end: Pos1(final_insert_end),
            }),
        };

        tsegs.entry(chr).or_default().push(reg);
    }

    let mut segs = Vec::new();
    if tsegs.is_empty() {
        return Ok(segs);
    }

    let mut current_regions = Vec::new();
    let mut previous_chr = String::new();
    let mut previous_end: i32 = -1;

    let keys: Vec<String> = tsegs.keys().cloned().collect();
    for chr_key in crate::javamap::java_hashmap_key_order(&keys) {
        let Some(chr_regions) = tsegs.swap_remove(chr_key) else {
            continue;
        };
        // Parser invariant: every region pushed above carries amplicon info.
        // §9: propagate as an internal error instead of unwrapping; the
        // sort key is extracted once so the stable order is unchanged.
        let mut keyed = chr_regions
            .into_iter()
            .map(|r| {
                let amp = r.amplicon.as_ref().ok_or_else(|| {
                    VardictError::Other(format!(
                        "internal error: amplicon region {}:{} lacks amplicon info",
                        r.chr, r.start.0
                    ))
                })?;
                Ok((amp.insert_start.0 as i32, amp.insert_end.0 as i32, r))
            })
            .collect::<Result<Vec<_>, VardictError>>()?;

        // Stable sort by insert_start ascending
        keyed.sort_by_key(|(insert_start, _, _)| *insert_start);

        for (insert_start, insert_end, region) in keyed {
            if previous_end != -1 && (region.chr != previous_chr || insert_start > previous_end) {
                segs.push(current_regions);
                current_regions = Vec::new();
            }

            previous_chr = region.chr.clone();
            previous_end = insert_end;
            current_regions.push(region);
        }
    }

    if !current_regions.is_empty() {
        segs.push(current_regions);
    }

    Ok(segs)
}

/// Parses BED file in amplicon mode.
pub fn parse_amp_bed_from_reader<R: BufRead>(
    reader: R,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
) -> Result<Vec<Vec<Region>>, VardictError> {
    let mut source = ReaderBedLines::new(reader, MAX_BED_BYTES);
    parse_amp_bed_from_source(
        &mut source,
        config,
        chromosomes_lengths,
        zero_based_override,
    )
}

/// Parses BED file from reader.
pub fn parse_bed_from_reader<R: BufRead>(
    reader: R,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
) -> Result<Vec<Vec<Region>>, VardictError> {
    if config.amplicon.is_some() {
        parse_amp_bed_from_reader(reader, config, chromosomes_lengths, zero_based_override)
    } else {
        parse_non_amp_bed_from_reader(reader, config, chromosomes_lengths, zero_based_override)
    }
}

/// Pre-buffered single-pass counterpart to [`parse_bed_from_reader`].
pub fn parse_bed_from_lines(
    lines: &[String],
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
) -> Result<Vec<Vec<Region>>, VardictError> {
    let mut source = SliceBedLines::new(lines);
    if config.amplicon.is_some() {
        parse_amp_bed_from_source(
            &mut source,
            config,
            chromosomes_lengths,
            zero_based_override,
        )
    } else {
        parse_non_amp_bed_from_source(
            &mut source,
            config,
            chromosomes_lengths,
            zero_based_override,
        )
    }
}

/// Parses BED file from path.
pub fn parse_bed<P: AsRef<Path>>(
    path: P,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
    zero_based_override: Option<bool>,
) -> Result<Vec<Vec<Region>>, VardictError> {
    let reader = open_bed_reader(path)?;
    parse_bed_from_reader(reader, config, chromosomes_lengths, zero_based_override)
}

fn chromosome_in_header(chromosomes_lengths: &HashMap<String, usize>, chr: &str) -> bool {
    if chromosomes_lengths.contains_key(chr) {
        return true;
    }
    if let Some(stripped) = chr.strip_prefix("chr") {
        chromosomes_lengths.contains_key(stripped)
    } else {
        let mut toggled = String::with_capacity(3 + chr.len());
        toggled.push_str("chr");
        toggled.push_str(chr);
        chromosomes_lengths.contains_key(&toggled)
    }
}

fn is_numeric_coord_token(s: &str) -> bool {
    let mut parts = s.split('-');
    let Some(p1) = parts.next() else {
        return false;
    };
    let is_digits_or_commas = |p: &str| {
        let t = p.trim();
        !t.is_empty()
            && t.bytes().all(|b| b.is_ascii_digit() || b == b',')
            && t.bytes().any(|b| b.is_ascii_digit())
    };
    if !is_digits_or_commas(p1) {
        return false;
    }
    match parts.next() {
        None => true,
        Some(p2) => is_digits_or_commas(p2) && parts.next().is_none(),
    }
}

fn parse_coord_segment(range_str: &str) -> Result<(i32, i32), VardictError> {
    let mut parts = range_str.split('-');
    let Some(start_str) = parts.next() else {
        return Err(VardictError::Parse(format!(
            "Invalid coordinate range '{}'",
            range_str
        )));
    };
    let start = parse_int_with_commas(start_str)? as i32;
    let end = match parts.next() {
        None => start,
        Some(end_str) => {
            if parts.next().is_some() {
                return Err(VardictError::Parse(format!(
                    "Invalid coordinate range '{}'",
                    range_str
                )));
            }
            parse_int_with_commas(end_str)? as i32
        }
    };
    Ok((start, end))
}

fn finalize_single_region(
    chr: String,
    mut start: i32,
    end: i32,
    gene: String,
    config: &Config,
) -> Result<Vec<Vec<Region>>, VardictError> {
    validate_region_chr_and_gene(&chr, &gene)?;
    start = start.saturating_sub(config.extension);
    let end = end.saturating_add(config.extension);

    let active_zero_based = if config.preset.is_some() && !config.zero_based_defined {
        false
    } else {
        config.zero_based
    };
    if active_zero_based && start < end {
        start = start.saturating_add(1);
    }

    if start > end {
        start = end;
    }

    let final_start = std::cmp::max(1, start) as u32;
    let final_end = std::cmp::max(1, end) as u32;

    Ok(vec![vec![Region {
        chr,
        start: Pos1(final_start),
        end: Pos1(final_end),
        gene,
        amplicon: None,
    }]])
}

/// Parses a region string (from option -R) into a single nested Region.
pub fn parse_region_flag(
    region_str: &str,
    config: &Config,
    chromosomes_lengths: &HashMap<String, usize>,
) -> Result<Vec<Vec<Region>>, VardictError> {
    let missing_coords = || {
        VardictError::Parse(format!(
            "Invalid region format (missing coordinates): '{}'",
            region_str
        ))
    };

    let Some((first_colon, _)) = region_str.match_indices(':').next() else {
        return Err(missing_coords());
    };
    let (Some(first_seg), Some(after_first)) = (
        region_str.get(..first_colon),
        region_str.get(first_colon + 1..),
    ) else {
        return Err(missing_coords());
    };

    let (range_str, third_seg) = if let Some(second_colon_rel) = after_first.find(':') {
        if !chromosomes_lengths.is_empty() {
            let max_chr_len = chromosomes_lengths
                .keys()
                .map(|k| k.len().saturating_add(3))
                .max()
                .unwrap_or(0);
            let scan_prefix = (max_chr_len.saturating_add(1)..=max_chr_len.saturating_add(4))
                .find_map(|end| region_str.get(..end))
                .unwrap_or(region_str);
            for (byte_idx, _) in scan_prefix.match_indices(':').rev() {
                if byte_idx <= first_colon {
                    break;
                }
                if byte_idx > max_chr_len {
                    continue;
                }
                let Some(candidate) = region_str.get(..byte_idx) else {
                    continue;
                };
                if chromosome_in_header(chromosomes_lengths, candidate) {
                    let Some(rest) = region_str.get(byte_idx + 1..) else {
                        continue;
                    };
                    let (coord_opt, tail_opt) = match rest.find(':') {
                        Some(next_colon) => (rest.get(..next_colon), rest.get(next_colon + 1..)),
                        None => (Some(rest), None),
                    };
                    let Some(coord_str) = coord_opt else {
                        continue;
                    };
                    let (start, end) = parse_coord_segment(coord_str)?;
                    let chr = correct_chromosome(chromosomes_lengths, candidate);
                    let gene = match tail_opt {
                        Some(tail) => tail.to_string(),
                        None => chr.clone(),
                    };
                    return finalize_single_region(chr, start, end, gene, config);
                }
            }
        } else {
            let mut rev_colons = region_str.match_indices(':').rev();
            if let (Some((last_colon, _)), Some((prev_colon, _))) =
                (rev_colons.next(), rev_colons.next())
            {
                if let (Some(seg_last), Some(seg_prev)) = (
                    region_str.get(last_colon + 1..),
                    region_str.get(prev_colon + 1..last_colon),
                ) {
                    let is_three_segs = prev_colon == first_colon;
                    let mut last_coord_err: Option<VardictError> = None;

                    let skip_last = !seg_last.contains('-')
                        && (seg_prev.contains('-') || is_three_segs)
                        && parse_coord_segment(seg_prev).is_ok();
                    if !skip_last {
                        match parse_coord_segment(seg_last) {
                            Ok((start, end)) => {
                                if let Some(prefix) = region_str.get(..last_colon) {
                                    let chr = prefix.to_string();
                                    let gene = chr.clone();
                                    return finalize_single_region(chr, start, end, gene, config);
                                }
                            }
                            Err(err) => {
                                if is_numeric_coord_token(seg_last) {
                                    return Err(err);
                                }
                                last_coord_err = Some(err);
                            }
                        }
                    }

                    match parse_coord_segment(seg_prev) {
                        Ok((start, end)) => {
                            if let Some(prefix) = region_str.get(..prev_colon) {
                                let chr = if is_three_segs {
                                    correct_chromosome(chromosomes_lengths, first_seg)
                                } else {
                                    prefix.to_string()
                                };
                                let gene = seg_last.to_string();
                                return finalize_single_region(chr, start, end, gene, config);
                            }
                        }
                        Err(err) => {
                            if is_numeric_coord_token(seg_prev) {
                                return Err(err);
                            }
                            last_coord_err = Some(err);
                        }
                    }

                    if let Some(err) = last_coord_err {
                        return Err(err);
                    }
                }
            }
        }

        let (Some(second_seg), Some(after_second)) = (
            after_first.get(..second_colon_rel),
            after_first.get(second_colon_rel + 1..),
        ) else {
            return Err(missing_coords());
        };
        let third = match after_second.find(':') {
            Some(third_colon_rel) => after_second.get(..third_colon_rel),
            None => Some(after_second),
        };
        (second_seg, third)
    } else {
        (after_first, None)
    };

    let chr = correct_chromosome(chromosomes_lengths, first_seg);
    let gene = match third_seg {
        Some(g) => g.to_string(),
        None => chr.clone(),
    };

    let mut range_parts = range_str.split('-');
    let Some(start_str) = range_parts.next() else {
        return Err(missing_coords());
    };
    let start = parse_int_with_commas(start_str)? as i32;
    let end = match range_parts.next() {
        Some(end_str) => parse_int_with_commas(end_str)? as i32,
        None => start,
    };

    finalize_single_region(chr, start, end, gene, config)
}

#[cfg(test)]
#[allow(clippy::field_reassign_with_default)]
mod tests {
    use super::*;

    #[test]
    fn test_correct_chromosome() {
        let mut map = HashMap::new();
        map.insert("chr1".to_string(), 1000);
        map.insert("2".to_string(), 2000);

        assert_eq!(correct_chromosome(&map, "chr1"), "chr1");
        assert_eq!(correct_chromosome(&map, "1"), "chr1");
        assert_eq!(correct_chromosome(&map, "2"), "2");
        assert_eq!(correct_chromosome(&map, "chr2"), "2");
        assert_eq!(correct_chromosome(&map, "chr3"), "3");
    }

    #[test]
    fn test_non_amp_to_regions_raws_1() {
        let mut config = Config::default();
        config.col_chr = 0;
        config.col_start = 1;
        config.col_end = 2;
        config.col_seg_start = 1;
        config.col_seg_end = 2;
        config.col_gene = Some(3);
        config.zero_based = true;
        config.column_for_chromosome = Some(0);
        config.extension = 0;
        config.delimiter = "\t".to_string();

        let raws = "\
Y\t59023460\t59028460\tY_59023460_1
Y\t59028310\t59033310\tY_59028310_2
Y\t59033160\t59038160\tY_59033160_3
";
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("Y".to_string(), 100000000);

        let parsed =
            parse_bed_from_reader(raws.as_bytes(), &config, &chr_lengths, Some(true)).unwrap();

        assert_eq!(parsed.len(), 3);
        assert_eq!(
            parsed[0][0],
            Region {
                chr: "Y".to_string(),
                start: Pos1(59023461),
                end: Pos1(59028460),
                gene: "Y_59023460_1".to_string(),
                amplicon: None
            }
        );
        assert_eq!(
            parsed[1][0],
            Region {
                chr: "Y".to_string(),
                start: Pos1(59028311),
                end: Pos1(59033310),
                gene: "Y_59028310_2".to_string(),
                amplicon: None
            }
        );
    }

    #[test]
    fn test_non_amp_to_regions_raws_2() {
        let mut config = Config::default();
        config.col_chr = 0;
        config.col_start = 1;
        config.col_end = 2;
        config.col_seg_start = 1;
        config.col_seg_end = 2;
        config.col_gene = Some(3);
        config.zero_based = true;
        config.column_for_chromosome = None;
        config.extension = 0;
        config.delimiter = "\t".to_string();

        let raws = "\
Y\t59023460\t59028460\t59028460
";
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("Y".to_string(), 100000000);

        let parsed =
            parse_bed_from_reader(raws.as_bytes(), &config, &chr_lengths, Some(true)).unwrap();

        assert_eq!(parsed.len(), 1);
        assert!(parsed[0].is_empty());
    }

    #[test]
    fn test_amp() {
        // Replicates amp test case in RegionBuilderTest.java
        let mut config = Config::default();
        config.amplicon = Some("10:0.95".to_string());
        config.delimiter = "\t".to_string();
        config.zero_based = true;

        let raws = "\
Y\t59023460\t59028460\tY_59023460_1\t0\t.\t59023460\t59028460
Y\t59028310\t59033310\tY_59028310_2\t0\t.\t59028310\t59033310
Y\t59033160\t59038160\tY_59033160_3\t0\t.\t59033160\t59038160
Y\t59038010\t59043010\tY_59038010_4\t0\t.\t59038010\t59043010
Y\t59042860\t59047860\tY_59042860_5\t0\t.\t59042860\t59047860
";
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("Y".to_string(), 100000000);

        let parsed =
            parse_bed_from_reader(raws.as_bytes(), &config, &chr_lengths, Some(true)).unwrap();

        // 5 overlapping amplicons are grouped into 1 cohort list
        assert_eq!(parsed.len(), 1);
        assert_eq!(parsed[0].len(), 5);

        assert_eq!(
            parsed[0][0],
            Region {
                chr: "Y".to_string(),
                start: Pos1(59023461),
                end: Pos1(59028460),
                gene: "Y_59023460_1".to_string(),
                amplicon: Some(AmpliconInfo {
                    insert_start: Pos1(59023461),
                    insert_end: Pos1(59028460),
                }),
            }
        );
        assert_eq!(
            parsed[0][4],
            Region {
                chr: "Y".to_string(),
                start: Pos1(59042861),
                end: Pos1(59047860),
                gene: "Y_59042860_5".to_string(),
                amplicon: Some(AmpliconInfo {
                    insert_start: Pos1(59042861),
                    insert_end: Pos1(59047860),
                }),
            }
        );
    }

    #[test]
    fn test_single_region_flag() {
        // Replicates singleRegion test case in RegionBuilderTest.java
        let mut config = Config::default();
        config.zero_based = true;
        config.extension = 0;

        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("Y".to_string(), 100000000);

        let parsed =
            parse_region_flag("Y:59023460-59028460:Y_59023460_1", &config, &chr_lengths).unwrap();
        assert_eq!(parsed.len(), 1);
        assert_eq!(parsed[0].len(), 1);
        assert_eq!(
            parsed[0][0],
            Region {
                chr: "Y".to_string(),
                start: Pos1(59023461),
                end: Pos1(59028460),
                gene: "Y_59023460_1".to_string(),
                amplicon: None,
            }
        );
    }

    #[test]
    fn test_tiling_covers_and_overlaps() {
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(1000),
            gene: "GENE".to_string(),
            amplicon: None,
        };

        let tiles = tile(&region, 300, 50);

        // Expecting 4 tiles: 100-399, 400-699, 700-999, 1000-1000
        assert_eq!(tiles.len(), 4);

        assert_eq!(tiles[0].start, Pos1(100));
        assert_eq!(tiles[0].end, Pos1(399));
        assert_eq!(tiles[0].halo_start, Pos1(100)); // capped at reg_start (100)
        assert_eq!(tiles[0].halo_end, Pos1(449)); // 399 + 50

        assert_eq!(tiles[1].start, Pos1(400));
        assert_eq!(tiles[1].end, Pos1(699));
        assert_eq!(tiles[1].halo_start, Pos1(350)); // 400 - 50
        assert_eq!(tiles[1].halo_end, Pos1(749)); // 699 + 50

        assert_eq!(tiles[2].start, Pos1(700));
        assert_eq!(tiles[2].end, Pos1(999));
        assert_eq!(tiles[2].halo_start, Pos1(650)); // 700 - 50
        assert_eq!(tiles[2].halo_end, Pos1(1000)); // capped at reg_end (1000)

        assert_eq!(tiles[3].start, Pos1(1000));
        assert_eq!(tiles[3].end, Pos1(1000));
        assert_eq!(tiles[3].halo_start, Pos1(950)); // 1000 - 50
        assert_eq!(tiles[3].halo_end, Pos1(1000)); // capped at reg_end (1000)

        // Check active union covers the entire 100..1000 region
        let mut curr_expected = 100;
        for t in &tiles {
            assert_eq!(t.start.0, curr_expected);
            curr_expected = t.end.0 + 1;
        }
        assert_eq!(curr_expected, 1001); // Covers up to 1000

        // Check neighboring overlap is 2 * halo (except boundary-limited ones)
        // Tile 0 and 1: tile 1 halo_start is 350, tile 0 halo_end is 449. Overlap is 350..449 (len = 100)
        let overlap_len = tiles[0].halo_end.0 - tiles[1].halo_start.0 + 1;
        assert_eq!(overlap_len, 100);
    }

    #[test]
    fn test_tile_at_u32_max_terminates() {
        // One-base region at the u32 ceiling must yield exactly one tile and
        // terminate (saturating add-then-sub stalls one base short and spins).
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(u32::MAX),
            end: Pos1(u32::MAX),
            gene: "GENE".to_string(),
            amplicon: None,
        };
        let tiles = tile(&region, 1, 50);
        assert_eq!(tiles.len(), 1);
        assert_eq!(tiles[0].start, Pos1(u32::MAX));
        assert_eq!(tiles[0].end, Pos1(u32::MAX));
    }

    #[test]
    fn test_batch_tiles_preserves_wgs_and_small_beds_while_batching_exome() {
        // 1. Small BED (20 tiles on 8 threads <= 8 * 4 = 32): effective max is 1 (no batching)
        let small_tiles: Vec<Tile> = (0..20u32)
            .map(|i| Tile {
                chr: "chr1".to_string(),
                start: Pos1(i * 1000 + 1),
                end: Pos1(i * 1000 + 200),
                gene: "G".to_string(),
                halo_start: Pos1(i * 1000 + 1),
                halo_end: Pos1(i * 1000 + 200),
                amplicon: None,
                original_start: Pos1(i * 1000 + 1),
                original_end: Pos1(i * 1000 + 200),
            })
            .collect();
        let small_batches = batch_tiles(small_tiles, 100_000, 16, 8);
        assert_eq!(small_batches.len(), 20);
        assert!(small_batches.iter().all(|b| b.len() == 1));

        // 2. Large WGS 100 kbp tiles (1000 tiles): each tile span is 100,000 bp, so each stays batch size 1
        let wgs_region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(100_000_000),
            gene: "WGS".to_string(),
            amplicon: None,
        };
        let wgs_tiles = tile(&wgs_region, 100_000, 500);
        assert_eq!(wgs_tiles.len(), 1000);
        let wgs_batches = batch_tiles(wgs_tiles, 100_000, 16, 8);
        assert_eq!(wgs_batches.len(), 1000);
        assert!(wgs_batches.iter().all(|b| b.len() == 1));

        // 3. Exome BED (320 exons of 200 bp across chr1 and chr2 on 4 threads):
        // effective_max = (320 / 16).clamp(1, 16) = 16; batches break on chromosome change.
        let mut exome_tiles = Vec::with_capacity(320);
        for i in 0..320u32 {
            let chr = if i < 165 { "chr1" } else { "chr2" };
            let start = (i % 165) * 500 + 1;
            let end = start + 199;
            exome_tiles.push(Tile {
                chr: chr.to_string(),
                start: Pos1(start),
                end: Pos1(end),
                gene: format!("G{i}"),
                halo_start: Pos1(start),
                halo_end: Pos1(end),
                amplicon: None,
                original_start: Pos1(start),
                original_end: Pos1(end),
            });
        }
        let exome_batches = batch_tiles(exome_tiles.clone(), 100_000, 16, 4);
        // 165 tiles on chr1 -> 10 batches of 16 + 1 batch of 5 = 11 batches
        // 155 tiles on chr2 -> 9 batches of 16 + 1 batch of 11 = 10 batches
        assert_eq!(exome_batches.len(), 21);
        assert_eq!(exome_batches[10].len(), 5);
        assert!(exome_batches[10].iter().all(|t| t.chr == "chr1"));
        assert!(exome_batches[11].iter().all(|t| t.chr == "chr2"));
        let flattened: Vec<String> = exome_batches
            .into_iter()
            .flatten()
            .map(|t| t.gene)
            .collect();
        let expected: Vec<String> = exome_tiles.into_iter().map(|t| t.gene).collect();
        assert_eq!(flattened, expected);
    }

    #[test]
    fn test_batch_tiles_enforces_genomic_span_from_first_tile() {
        const TARGET_BP: u32 = MAX_UNSPLIT_BATCH_BP;
        const MAX_BATCH: usize = DEFAULT_MAX_BATCH_TILES;

        // 1. Distant small exons (> 32,768 bp apart): each exon is only 200 bp, so
        //    cumulative exon length would be 800 bp <= 32,768 bp, but genomic span from
        //    batch_first_start exceeds 32,768 bp -> never merged into one batch.
        let distant_tiles: Vec<Tile> = (0..64u32)
            .map(|i| {
                let start = i * 40_000 + 1;
                let end = start + 199;
                Tile {
                    chr: "chr1".to_string(),
                    start: Pos1(start),
                    end: Pos1(end),
                    gene: format!("DIST_{i}"),
                    halo_start: Pos1(start),
                    halo_end: Pos1(end),
                    amplicon: None,
                    original_start: Pos1(start),
                    original_end: Pos1(end),
                }
            })
            .collect();
        let distant_batches = batch_tiles(distant_tiles, TARGET_BP, MAX_BATCH, 4);
        assert_eq!(
            distant_batches.len(),
            64,
            "distant exons > 32,768 bp apart must never merge into a single batch"
        );
        assert!(distant_batches.iter().all(|b| b.len() == 1));

        // 2. Adjacent exons within 32,768 bp span: 64 exons spaced 1,000 bp apart
        //    batch up to max_batch_tiles = 4 (16 batches of 4).
        let close_tiles: Vec<Tile> = (0..64u32)
            .map(|i| {
                let start = i * 1_000 + 1;
                let end = start + 199;
                Tile {
                    chr: "chr1".to_string(),
                    start: Pos1(start),
                    end: Pos1(end),
                    gene: format!("CLOSE_{i}"),
                    halo_start: Pos1(start),
                    halo_end: Pos1(end),
                    amplicon: None,
                    original_start: Pos1(start),
                    original_end: Pos1(end),
                }
            })
            .collect();
        let close_batches = batch_tiles(close_tiles, TARGET_BP, MAX_BATCH, 4);
        assert_eq!(close_batches.len(), 16);
        assert!(close_batches.iter().all(|b| b.len() == 4));

        // 3. Exact 32,768 bp boundary from batch_first_start:
        //    tile 0 at 1..200, tile 1 at 32,569..32,768 (span = 32,768 -> merges),
        //    tile 2 at 32,769..32,968 (span = 32,968 > 32,768 -> starts new batch).
        let mut boundary_tiles = vec![
            Tile {
                chr: "chr1".to_string(),
                start: Pos1(1),
                end: Pos1(200),
                gene: "B0".to_string(),
                halo_start: Pos1(1),
                halo_end: Pos1(200),
                amplicon: None,
                original_start: Pos1(1),
                original_end: Pos1(200),
            },
            Tile {
                chr: "chr1".to_string(),
                start: Pos1(32_569),
                end: Pos1(32_768),
                gene: "B1".to_string(),
                halo_start: Pos1(32_569),
                halo_end: Pos1(32_768),
                amplicon: None,
                original_start: Pos1(32_569),
                original_end: Pos1(32_768),
            },
            Tile {
                chr: "chr1".to_string(),
                start: Pos1(32_769),
                end: Pos1(32_968),
                gene: "B2".to_string(),
                halo_start: Pos1(32_769),
                halo_end: Pos1(32_968),
                amplicon: None,
                original_start: Pos1(32_769),
                original_end: Pos1(32_968),
            },
        ];
        for i in 3..64u32 {
            let start = 100_000 + i * 50_000;
            let end = start + 199;
            boundary_tiles.push(Tile {
                chr: "chr1".to_string(),
                start: Pos1(start),
                end: Pos1(end),
                gene: format!("B{i}"),
                halo_start: Pos1(start),
                halo_end: Pos1(end),
                amplicon: None,
                original_start: Pos1(start),
                original_end: Pos1(end),
            });
        }
        let boundary_batches = batch_tiles(boundary_tiles, TARGET_BP, MAX_BATCH, 4);
        assert_eq!(boundary_batches[0].len(), 2);
        assert_eq!(boundary_batches[0][0].gene, "B0");
        assert_eq!(boundary_batches[0][1].gene, "B1");
        assert_eq!(boundary_batches[1].len(), 1);
        assert_eq!(boundary_batches[1][0].gene, "B2");
    }

    /// Task 4 pin: tile active intervals partition the region with no gap
    /// and no overlap (each base owned by exactly one tile, so boundary
    /// variants can never duplicate or drop), halos extend `halo` each side
    /// clamped to the region, and split sub-tiles are never merged by
    /// batching (never merge split sub-tiles across halo).
    #[test]
    fn tile_boundary_partition_dedup_pin() {
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(1),
            end: Pos1(1_000_000),
            gene: "WGS".to_string(),
            amplicon: None,
        };
        let halo = 500u32;
        let tiles = tile(&region, 100_000, halo);
        assert_eq!(tiles.len(), 10);

        // Active intervals: exact partition, single ownership per base.
        assert_eq!(tiles[0].start, Pos1(1));
        assert_eq!(tiles[tiles.len() - 1].end, Pos1(1_000_000));
        for pair in tiles.windows(2) {
            assert_eq!(
                pair[0].end.0 + 1,
                pair[1].start.0,
                "adjacent active intervals must abut exactly"
            );
            // Interior halos overlap by exactly 2 * halo.
            assert_eq!(
                pair[0].halo_end.0 - pair[1].halo_start.0 + 1,
                2 * halo,
                "adjacent halos must overlap by exactly 2 * halo"
            );
        }

        // Halo clamping at region bounds.
        assert_eq!(tiles[0].halo_start, Pos1(1));
        assert_eq!(tiles[0].halo_end, Pos1(100_000 + halo));
        let last = tiles.len() - 1;
        assert_eq!(tiles[last].halo_start, Pos1(900_001 - halo));
        assert_eq!(tiles[last].halo_end, Pos1(1_000_000));
        // Interior tile halos extend exactly `halo` each side.
        assert_eq!(tiles[1].halo_start, Pos1(100_001 - halo));
        assert_eq!(tiles[1].halo_end, Pos1(200_000 + halo));

        // Split sub-tiles of one region are never merged across the halo.
        let batches = batch_tiles(tiles.clone(), 100_000, 16, 8);
        assert_eq!(batches.len(), 10);
        assert!(batches.iter().all(|b| b.len() == 1));
        let flattened: Vec<(u32, u32)> = batches
            .into_iter()
            .flatten()
            .map(|t| (t.start.0, t.end.0))
            .collect();
        let expected: Vec<(u32, u32)> = tiles.iter().map(|t| (t.start.0, t.end.0)).collect();
        assert_eq!(flattened, expected);
    }

    #[test]
    fn detect_amplicon_bed_truth_table() {
        // 8-col valid amplicon (thick inside outer) -> true
        assert!(detect_amplicon_bed_from_reader(
            "chr1\t100\t200\tGENE\t0\t+\t120\t180\n".as_bytes(),
            "\t"
        )
        .unwrap());
        // Header lines skipped before first data line -> true
        assert!(detect_amplicon_bed_from_reader(
            "#comment\nbrowser pos\ntrack name=foo\nchr1\t100\t200\tGENE\t0\t+\t120\t180\n"
                .as_bytes(),
            "\t"
        )
        .unwrap());
        // 8-col where thick extends outside outer (s2 < s1 or e2 > e1) -> false
        assert!(!detect_amplicon_bed_from_reader(
            "chr1\t100\t200\tGENE\t0\t+\t90\t180\n".as_bytes(),
            "\t"
        )
        .unwrap());
        // 8-col non-numeric col 6 -> false
        assert!(!detect_amplicon_bed_from_reader(
            "chr1\t100\t200\tGENE\t0\t+\tfoo\t180\n".as_bytes(),
            "\t"
        )
        .unwrap());
        // 4-col standard BED -> false
        assert!(
            !detect_amplicon_bed_from_reader("chr1\t100\t200\tGENE\n".as_bytes(), "\t").unwrap()
        );
        // 9-col row followed by a valid 8-col amplicon row -> true (scans all rows)
        assert!(detect_amplicon_bed_from_reader(
            "chr1\t100\t200\tGENE\t0\t+\t120\t180\textra\nchr1\t300\t400\tGENE2\t0\t+\t320\t380\n"
                .as_bytes(),
            "\t"
        )
        .unwrap());
    }

    #[test]
    fn bed_reader_java_semantics() {
        let mut chrs = HashMap::new();
        chrs.insert("chr1".to_string(), 10000usize);
        let cfg = Config::default();

        // 1a. 4-col auto-detect (c4.bed: RegionBuilder.java:16, 48-68) uses CUSTOM_BED_ROW_FORMAT
        //     where gene_column = 2 ("101"), thick_start_column = 3 ("5"), thick_end_column = 1 ("101").
        let c4_bed = "chr1\t101\t101\t5\n";
        let c4_segs =
            parse_non_amp_bed_from_reader(c4_bed.as_bytes(), &cfg, &chrs, Some(false)).unwrap();
        assert_eq!(c4_segs.len(), 1);
        assert_eq!(c4_segs[0].len(), 1);
        assert_eq!(c4_segs[0][0].gene, "101");
        assert_eq!(c4_segs[0][0].start, Pos1(101));
        assert_eq!(c4_segs[0][0].end, Pos1(101));

        // 1b. Explicit column flags (-c 1 -S 2 -E 3 -g 4): preserves trailing space in gene name,
        //     strips trailing empty tabs via java_split, and skips browser/track header lines.
        let mut trail_cfg = Config::default();
        trail_cfg.column_for_chromosome = Some(0);
        trail_cfg.col_chr = 0;
        trail_cfg.col_start = 1;
        trail_cfg.col_end = 2;
        trail_cfg.col_seg_start = 1;
        trail_cfg.col_seg_end = 2;
        trail_cfg.col_gene = Some(3);
        trail_cfg.zero_based = true;
        let bed = "browser position chr1:1-1000\ntrack name=test\nchr1\t100\t200\tGENE \t\t\n";
        let segs = parse_non_amp_bed_from_reader(bed.as_bytes(), &trail_cfg, &chrs, None).unwrap();
        assert_eq!(segs.len(), 1);
        assert_eq!(segs[0].len(), 1);
        assert_eq!(segs[0][0].gene, "GENE ");
        assert_eq!(segs[0][0].start, Pos1(101));
        assert_eq!(segs[0][0].end, Pos1(200));

        // 2. Regex delimiter `\s+` splits runs of whitespace
        let mut regex_cfg = trail_cfg.clone();
        regex_cfg.delimiter = r"\s+".to_string();
        let ws_bed = "chr1   100   200   TP53\n";
        let ws_segs =
            parse_non_amp_bed_from_reader(ws_bed.as_bytes(), &regex_cfg, &chrs, None).unwrap();
        assert_eq!(ws_segs[0][0].gene, "TP53");

        // 3. Inverted region (start > end under 1-based) is skipped rather than clamped
        let mut inv_cfg = Config::default();
        inv_cfg.column_for_chromosome = Some(0);
        inv_cfg.col_chr = 0;
        inv_cfg.col_start = 1;
        inv_cfg.col_end = 2;
        inv_cfg.col_seg_start = 1;
        inv_cfg.col_seg_end = 2;
        inv_cfg.zero_based = false;
        let inv_bed = "chr1\t200\t100\tGENE\n";
        let inv_segs =
            parse_non_amp_bed_from_reader(inv_bed.as_bytes(), &inv_cfg, &chrs, Some(false))
                .unwrap();
        assert_eq!(inv_segs.len(), 1);
        assert!(inv_segs[0].is_empty(), "inverted region must be skipped");

        // 4. 4-col BED with non-numeric col 1/2 errors loudly (RegionBuilderTest.testIncorrectRegions)
        let bad_4col = "chr1\tbad\t200\tGENE\n";
        assert!(parse_non_amp_bed_from_reader(bad_4col.as_bytes(), &cfg, &chrs, None).is_err());
    }

    #[test]
    fn bed_4col_format_state_persists_across_lines() {
        // RegionBuilder.java:44-55 mutates `format`/`isZeroBased` once for the whole file, so a
        // later 5-column row keeps CUSTOM_BED_ROW_FORMAT after a 4-column row.
        let mut cfg = Config::default();
        cfg.delimiter = "\t".to_string();
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 1_000_000);
        let lines = vec![
            "chr1\t100\t200\t5".to_string(),
            "chr1\t100\t200\t5\textra".to_string(),
        ];
        let regs = parse_bed_from_lines(&lines, &cfg, &chr_lengths, None)
            .expect("Java accepts this mixed-width BED");
        assert_eq!(regs.len(), 2);
    }

    #[test]
    fn bed_reader_splits_on_lone_cr() {
        // BufferedReader.readLine terminates on a lone CR as well as LF / CRLF.
        let mut cfg = Config::default();
        cfg.delimiter = "\t".to_string();
        cfg.col_chr = 0;
        cfg.col_start = 1;
        cfg.col_end = 2;
        cfg.col_seg_start = 1;
        cfg.col_seg_end = 2;
        cfg.col_gene = Some(3);
        cfg.column_for_chromosome = Some(0);
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 1_000_000);
        let raw = b"chr1\t100\t200\tG\rchr1\t300\t400\tG\r";
        let regs =
            parse_bed_from_reader(std::io::Cursor::new(raw), &cfg, &chr_lengths, None).unwrap();
        assert_eq!(regs.len(), 2);
        assert_eq!(regs[0][0].start, Pos1(100));
        assert_eq!(regs[1][0].start, Pos1(300));
    }

    #[test]
    fn bed_reader_crlf_across_chunk_boundary_is_one_line() {
        // A fill_buf chunk boundary between CR and LF must not yield an empty line.
        let raw = b"chr1\t100\t200\tG\r\nchr1\t300\t400\tG\r\n";
        let reader = std::io::BufReader::with_capacity(1, std::io::Cursor::new(raw.as_slice()));
        let lines = read_bed_lines_with_limit(reader, MAX_BED_BYTES).unwrap();
        assert_eq!(lines, vec!["chr1\t100\t200\tG", "chr1\t300\t400\tG"]);
    }

    #[test]
    fn parse_int_with_commas_i32_bound() {
        assert_eq!(parse_int_with_commas("2147483647").unwrap(), 2_147_483_647);
        assert_eq!(
            parse_int_with_commas("2,147,483,647").unwrap(),
            2_147_483_647
        );
        for invalid in ["2147483648", "2,147,483,648", "4,294,967,295", "-5"] {
            assert!(
                parse_int_with_commas(invalid).is_err(),
                "expected Err for '{invalid}'"
            );
        }
    }

    #[test]
    fn parse_region_flag_rejects_wrapping_coords() {
        let mut config = Config::default();
        config.zero_based = false;
        config.extension = 0;
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 1000);

        for invalid in [
            "chr1:2147483648-2147483700",
            "chr1:2147483600-2147483700",
            "chr1:1-3000000000",
        ] {
            let err = parse_region_flag(invalid, &config, &chr_lengths)
                .expect_err("coordinate > i32::MAX must fail");
            assert!(
                err.to_string().contains("invalid integer"),
                "unexpected error: {err}"
            );
        }

        let max_ok =
            parse_region_flag("chr1:2147483647-2147483647", &config, &chr_lengths).unwrap();
        assert_eq!(max_ok[0][0].start, Pos1(2_147_483_647));
        assert_eq!(max_ok[0][0].end, Pos1(2_147_483_647));
    }

    #[test]
    fn bed_rejects_coordinates_above_i32_max() {
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 1000);

        // 3-column BED
        let mut cfg3 = Config::default();
        cfg3.col_chr = 0;
        cfg3.col_start = 1;
        cfg3.col_end = 2;
        cfg3.col_seg_start = 1;
        cfg3.col_seg_end = 2;
        cfg3.delimiter = "\t".to_string();
        assert!(parse_bed_from_reader(
            "chr1\t2147483648\t2147483700\n".as_bytes(),
            &cfg3,
            &chr_lengths,
            Some(true),
        )
        .is_err());

        // 4-column BED
        let mut cfg4 = Config::default();
        cfg4.delimiter = "\t".to_string();
        assert!(parse_bed_from_reader(
            "chr1\t100\t2147483648\tg1\n".as_bytes(),
            &cfg4,
            &chr_lengths,
            Some(true),
        )
        .is_err());

        // 8-column non-amplicon BED with cdsStart / thickEnd = 3,000,000,000
        let mut cfg8 = Config::default();
        cfg8.col_chr = 0;
        cfg8.col_start = 1;
        cfg8.col_end = 2;
        cfg8.col_seg_start = 6;
        cfg8.col_seg_end = 7;
        cfg8.col_gene = Some(3);
        cfg8.delimiter = "\t".to_string();
        assert!(parse_bed_from_reader(
            "chr1\t3000000000\t3000000100\tg1\t0\t.\t100\t200\n".as_bytes(),
            &cfg8,
            &chr_lengths,
            Some(true),
        )
        .is_err());
        assert!(parse_bed_from_reader(
            "chr1\t100\t200\tg1\t0\t.\t100\t3000000000\n".as_bytes(),
            &cfg8,
            &chr_lengths,
            Some(true),
        )
        .is_err());

        // Amplicon BED with insert_start = 2147483648
        let mut cfg_amp = Config::default();
        cfg_amp.amplicon = Some("10:0.95".to_string());
        cfg_amp.delimiter = "\t".to_string();
        assert!(parse_bed_from_reader(
            "chr1\t100\t200\tg1\t0\t.\t2147483648\t200\n".as_bytes(),
            &cfg_amp,
            &chr_lengths,
            Some(true),
        )
        .is_err());
    }

    #[test]
    fn extension_overflow_saturates_and_amplicon_z_wraps() {
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 1000);

        // -x 2147483647 -R chr1:1000-2000 saturates at Pos1(1) / Pos1(i32::MAX as u32) instead of wrapping.
        let mut cfg = Config::default();
        cfg.extension = i32::MAX;
        cfg.zero_based = false;
        let parsed = parse_region_flag("chr1:1000-2000", &cfg, &chr_lengths).unwrap();
        assert_eq!(parsed[0][0].start, Pos1(1));
        assert_eq!(parsed[0][0].end, Pos1(i32::MAX as u32));

        // Non-amplicon BED with -x 2147483647 also saturates at Pos1(1) / Pos1(i32::MAX as u32).
        let mut cfg_bed = Config::default();
        cfg_bed.col_chr = 0;
        cfg_bed.col_start = 1;
        cfg_bed.col_end = 2;
        cfg_bed.col_seg_start = 1;
        cfg_bed.col_seg_end = 2;
        cfg_bed.col_gene = Some(3);
        cfg_bed.column_for_chromosome = Some(0);
        cfg_bed.extension = i32::MAX;
        cfg_bed.delimiter = "\t".to_string();
        let bed_parsed = parse_non_amp_bed_from_reader(
            "chr1\t1000\t2000\tg1\n".as_bytes(),
            &cfg_bed,
            &chr_lengths,
            Some(true),
        )
        .unwrap();
        assert_eq!(bed_parsed[0][0].start, Pos1(1));
        assert_eq!(bed_parsed[0][0].end, Pos1(i32::MAX as u32));

        // Non-amplicon 13-column refGene row with col_gene = None (-g 0) disables gene lookup
        // (falling back to chr) rather than reading default column 13 (index 12).
        let mut cfg_no_gene = Config::default();
        cfg_no_gene.col_gene = None;
        cfg_no_gene.delimiter = "\t".to_string();
        let refgene_13 = "bin\tNM_1\tchr1\t+\t90\t210\t100\t200\t1\t100,\t200,\t0\tTP53\n";
        let no_gene_parsed =
            parse_non_amp_bed_from_reader(refgene_13.as_bytes(), &cfg_no_gene, &chr_lengths, None)
                .unwrap();
        assert_eq!(no_gene_parsed[0][0].gene, "chr1");

        // Amplicon row with insert_start = 2147483647 under -z saturates insert_start + 1 without wrapping.
        let mut cfg_amp = Config::default();
        cfg_amp.amplicon = Some("10:0.95".to_string());
        cfg_amp.delimiter = "\t".to_string();
        cfg_amp.zero_based = true;
        let amp_parsed = parse_bed_from_reader(
            "chr1\t100\t200\tg1\t0\t.\t2147483647\t200\n".as_bytes(),
            &cfg_amp,
            &chr_lengths,
            Some(true),
        )
        .unwrap();
        let amp = amp_parsed[0][0].amplicon.as_ref().unwrap();
        assert_eq!(amp.insert_start, Pos1(i32::MAX as u32));
        assert_eq!(amp.insert_end, Pos1(200));
    }

    #[test]
    fn undersized_5_and_6_column_bed_error_includes_column_flag_hint() {
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 1000);
        let cfg = Config::default();

        for (ncols, line) in [
            (5usize, "chr1\t100\t200\tGENE\t0\n"),
            (6usize, "chr1\t100\t200\tGENE\t0\t+\n"),
        ] {
            let err = parse_non_amp_bed_from_reader(line.as_bytes(), &cfg, &chr_lengths, None)
                .expect_err("5- and 6-column BED without -c/-S/-E must fail");
            let msg = err.to_string();
            assert!(
                msg.contains(&format!(
                    "Region line has {ncols} columns, expected at least"
                )),
                "unexpected error message for {ncols}-col BED: {msg}"
            );
            assert!(
                msg.contains("pass -c 1 -S 2 -E 3 -z for standard 0-based BED"),
                "expected column + -z flag hint in {ncols}-col BED error: {msg}"
            );
        }
    }

    #[test]
    fn parse_region_flag_supports_hla_colon_contigs() {
        let mut config = Config::default();
        config.zero_based = false;
        config.extension = 0;

        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("HLA-A*01:01:01:01".to_string(), 3503);
        chr_lengths.insert("HLA-A*01:01".to_string(), 3503);

        // 1. Exact HLA contig without trailing gene (longest prefix wins over shorter prefix)
        let r1 = parse_region_flag("HLA-A*01:01:01:01:100-200", &config, &chr_lengths).unwrap();
        assert_eq!(
            r1[0][0],
            Region {
                chr: "HLA-A*01:01:01:01".to_string(),
                start: Pos1(100),
                end: Pos1(200),
                gene: "HLA-A*01:01:01:01".to_string(),
                amplicon: None,
            }
        );

        // 2. Exact HLA contig with trailing :HLA-A gene and comma-formatted coordinates
        let r2 =
            parse_region_flag("HLA-A*01:01:01:01:100-200:HLA-A", &config, &chr_lengths).unwrap();
        assert_eq!(
            r2[0][0],
            Region {
                chr: "HLA-A*01:01:01:01".to_string(),
                start: Pos1(100),
                end: Pos1(200),
                gene: "HLA-A".to_string(),
                amplicon: None,
            }
        );
        let r2_commas =
            parse_region_flag("HLA-A*01:01:01:01:1,000-2,000:HLA-A", &config, &chr_lengths)
                .unwrap();
        assert_eq!(r2_commas[0][0].start, Pos1(1_000));
        assert_eq!(r2_commas[0][0].end, Pos1(2_000));
        assert_eq!(r2_commas[0][0].gene, "HLA-A");

        // 3. Single-base coordinate HLA-A*01:01:01:01:150
        let r3 = parse_region_flag("HLA-A*01:01:01:01:150", &config, &chr_lengths).unwrap();
        assert_eq!(
            r3[0][0],
            Region {
                chr: "HLA-A*01:01:01:01".to_string(),
                start: Pos1(150),
                end: Pos1(150),
                gene: "HLA-A*01:01:01:01".to_string(),
                amplicon: None,
            }
        );

        // 4. Empty chromosomes_lengths fallback (preserves colon-bearing contig without "chr" prefix)
        let empty = HashMap::new();
        let r_empty = parse_region_flag("HLA-A*01:01:01:01:100-200", &config, &empty).unwrap();
        assert_eq!(r_empty[0][0].chr, "HLA-A*01:01:01:01");
        assert_eq!(r_empty[0][0].start, Pos1(100));
        assert_eq!(r_empty[0][0].end, Pos1(200));
        assert_eq!(r_empty[0][0].gene, "HLA-A*01:01:01:01");

        let r_empty_gene =
            parse_region_flag("HLA-A*01:01:01:01:100-200:HLA-A", &config, &empty).unwrap();
        assert_eq!(r_empty_gene[0][0].chr, "HLA-A*01:01:01:01");
        assert_eq!(r_empty_gene[0][0].start, Pos1(100));
        assert_eq!(r_empty_gene[0][0].end, Pos1(200));
        assert_eq!(r_empty_gene[0][0].gene, "HLA-A");

        // 5. chr-toggled HLA lookup in both directions
        let mut chr_prefixed_header = HashMap::new();
        chr_prefixed_header.insert("chrHLA-A*01:01:01:01".to_string(), 3503);
        let toggled_add = parse_region_flag(
            "HLA-A*01:01:01:01:100-200:HLA-A",
            &config,
            &chr_prefixed_header,
        )
        .unwrap();
        assert_eq!(toggled_add[0][0].chr, "chrHLA-A*01:01:01:01");
        assert_eq!(toggled_add[0][0].gene, "HLA-A");

        let toggled_strip =
            parse_region_flag("chrHLA-A*01:01:01:01:100-200:HLA-A", &config, &chr_lengths).unwrap();
        assert_eq!(toggled_strip[0][0].chr, "HLA-A*01:01:01:01");
        assert_eq!(toggled_strip[0][0].gene, "HLA-A");

        // 6. Out-of-range coordinate on HLA contig errors rather than misparsing allele digits
        assert!(parse_region_flag(
            "HLA-A*01:01:01:01:2147483648-2147483700",
            &config,
            &chr_lengths
        )
        .is_err());
        assert!(
            parse_region_flag("HLA-A*01:01:01:01:2147483648-2147483700", &config, &empty).is_err()
        );

        // 7. All-numeric Entrez gene IDs without header and colon-bearing gene names with header
        let r_entrez_chr = parse_region_flag("chr1:100-200:7157", &config, &empty).unwrap();
        assert_eq!(r_entrez_chr[0][0].chr, "1");
        assert_eq!(r_entrez_chr[0][0].start, Pos1(100));
        assert_eq!(r_entrez_chr[0][0].end, Pos1(200));
        assert_eq!(r_entrez_chr[0][0].gene, "7157");

        let r_entrez_num_chr = parse_region_flag("1:100-200:7157", &config, &empty).unwrap();
        assert_eq!(r_entrez_num_chr[0][0].chr, "chr1");
        assert_eq!(r_entrez_num_chr[0][0].start, Pos1(100));
        assert_eq!(r_entrez_num_chr[0][0].end, Pos1(200));
        assert_eq!(r_entrez_num_chr[0][0].gene, "7157");

        let r_entrez_hla =
            parse_region_flag("HLA-A*01:01:01:01:100-200:3105", &config, &empty).unwrap();
        assert_eq!(r_entrez_hla[0][0].chr, "HLA-A*01:01:01:01");
        assert_eq!(r_entrez_hla[0][0].start, Pos1(100));
        assert_eq!(r_entrez_hla[0][0].end, Pos1(200));
        assert_eq!(r_entrez_hla[0][0].gene, "3105");

        let r_colon_gene = parse_region_flag(
            "HLA-A*01:01:01:01:100-200:HLA-A*01:01",
            &config,
            &chr_lengths,
        )
        .unwrap();
        assert_eq!(r_colon_gene[0][0].chr, "HLA-A*01:01:01:01");
        assert_eq!(r_colon_gene[0][0].start, Pos1(100));
        assert_eq!(r_colon_gene[0][0].end, Pos1(200));
        assert_eq!(r_colon_gene[0][0].gene, "HLA-A*01:01");

        // 8. Precedence when BOTH `chr1` AND colon-bearing `chr1:100` / `chr1:alt` exist in header
        let mut mixed_chr_header = HashMap::new();
        mixed_chr_header.insert("chr1".to_string(), 10_000);
        mixed_chr_header.insert("chr1:100".to_string(), 5_000);
        mixed_chr_header.insert("chr1:alt".to_string(), 5_000);

        let r_chr1_100 = parse_region_flag("chr1:100:100-200", &config, &mixed_chr_header).unwrap();
        assert_eq!(r_chr1_100[0][0].chr, "chr1:100");
        assert_eq!(r_chr1_100[0][0].start, Pos1(100));
        assert_eq!(r_chr1_100[0][0].end, Pos1(200));
        assert_eq!(r_chr1_100[0][0].gene, "chr1:100");

        let r_chr1_alt =
            parse_region_flag("chr1:alt:100-200:MYGENE", &config, &mixed_chr_header).unwrap();
        assert_eq!(r_chr1_alt[0][0].chr, "chr1:alt");
        assert_eq!(r_chr1_alt[0][0].start, Pos1(100));
        assert_eq!(r_chr1_alt[0][0].end, Pos1(200));
        assert_eq!(r_chr1_alt[0][0].gene, "MYGENE");

        assert!(parse_region_flag("chr1:alt", &config, &mixed_chr_header).is_err());

        // 9. Longest known contig prefix fails immediately on invalid coordinates (no fallback to shorter `HLA-A*01:01` pos 1)
        assert!(parse_region_flag("HLA-A*01:01:01:01:typo", &config, &chr_lengths).is_err());

        // 10. Single-position 3-field `chr:position:gene` with numeric `<gene>` and empty header, plus HLA single-base
        let r_single_entrez_chr = parse_region_flag("chr1:100:7157", &config, &empty).unwrap();
        assert_eq!(r_single_entrez_chr[0][0].chr, "1");
        assert_eq!(r_single_entrez_chr[0][0].start, Pos1(100));
        assert_eq!(r_single_entrez_chr[0][0].end, Pos1(100));
        assert_eq!(r_single_entrez_chr[0][0].gene, "7157");

        let r_single_entrez_num = parse_region_flag("1:100:7157", &config, &empty).unwrap();
        assert_eq!(r_single_entrez_num[0][0].chr, "chr1");
        assert_eq!(r_single_entrez_num[0][0].start, Pos1(100));
        assert_eq!(r_single_entrez_num[0][0].end, Pos1(100));
        assert_eq!(r_single_entrez_num[0][0].gene, "7157");

        let r_empty_hla_single =
            parse_region_flag("HLA-A*01:01:01:01:150", &config, &empty).unwrap();
        assert_eq!(r_empty_hla_single[0][0].chr, "HLA-A*01:01:01:01");
        assert_eq!(r_empty_hla_single[0][0].start, Pos1(150));
        assert_eq!(r_empty_hla_single[0][0].end, Pos1(150));
        assert_eq!(r_empty_hla_single[0][0].gene, "HLA-A*01:01:01:01");

        // 11. Pathological 32,768-colon inputs reject/resolve without quadratic prefix joining,
        //     including multi-byte UTF-8 near the `max_chr_len` scan boundary.
        let many_colons = ":".repeat(32_768);
        let t0 = std::time::Instant::now();
        assert!(parse_region_flag(&many_colons, &config, &chr_lengths).is_err());
        assert!(parse_region_flag(&many_colons, &config, &empty).is_err());
        let hla_long_tail = format!("HLA-A*01:01:01:01:100-200:{many_colons}");
        let r_long_tail = parse_region_flag(&hla_long_tail, &config, &chr_lengths).unwrap();
        assert_eq!(r_long_tail[0][0].chr, "HLA-A*01:01:01:01");
        assert_eq!(r_long_tail[0][0].start, Pos1(100));
        assert_eq!(r_long_tail[0][0].end, Pos1(200));
        assert_eq!(r_long_tail[0][0].gene.len(), 32_768);
        let elapsed = t0.elapsed();
        assert!(
            elapsed < std::time::Duration::from_millis(500),
            "32,768-colon parse_region_flag regression took {elapsed:?} (expected < 500ms)"
        );

        let utf8_boundary =
            parse_region_flag("HLA-A*01:01:100-200:µµµ:tail", &config, &chr_lengths).unwrap();
        assert_eq!(utf8_boundary[0][0].chr, "HLA-A*01:01");
        assert_eq!(utf8_boundary[0][0].start, Pos1(100));
        assert_eq!(utf8_boundary[0][0].end, Pos1(200));
        assert_eq!(utf8_boundary[0][0].gene, "µµµ:tail");
    }

    #[test]
    fn compressed_bed_gz_bgz_short_pipe_bom_and_double_cr() {
        use std::io::Write as _;

        let dir = tempfile::tempdir().unwrap();
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 10_000);
        chr_lengths.insert("chr2".to_string(), 10_000);

        let non_amp_text = b"#header\nchr1\t100\t200\tTP53\nchr2\t300\t450\tBRCA1\n";
        let amp_text =
            b"chr1\t100\t300\tAMP1\t0\t+\t120\t280\nchr1\t250\t450\tAMP2\t0\t+\t270\t430\n";

        let plain_bed = dir.path().join("panel.bed");
        let gz_bed = dir.path().join("panel.bed.gz");
        let bgz_bed = dir.path().join("panel.bed.bgz");
        std::fs::write(&plain_bed, non_amp_text).unwrap();
        {
            let mut gz = flate2::write::GzEncoder::new(
                File::create(&gz_bed).unwrap(),
                flate2::Compression::default(),
            );
            gz.write_all(non_amp_text).unwrap();
            gz.finish().unwrap();
        }
        {
            let mut bgz = noodles_bgzf::io::Writer::new(File::create(&bgz_bed).unwrap());
            bgz.write_all(&non_amp_text[..20]).unwrap();
            bgz.flush().unwrap();
            bgz.write_all(&non_amp_text[20..]).unwrap();
            bgz.finish().unwrap();
        }

        let mut cfg = Config::default();
        cfg.col_chr = 0;
        cfg.col_start = 1;
        cfg.col_end = 2;
        cfg.col_seg_start = 1;
        cfg.col_seg_end = 2;
        cfg.col_gene = Some(3);
        cfg.zero_based = true;
        cfg.column_for_chromosome = Some(0);
        let expected_non_amp = parse_bed(&plain_bed, &cfg, &chr_lengths, None).unwrap();
        assert!(!detect_amplicon_bed(&plain_bed, "\t").unwrap());

        for compressed in [&gz_bed, &bgz_bed] {
            assert_eq!(
                parse_bed(compressed, &cfg, &chr_lengths, None).unwrap(),
                expected_non_amp
            );
            assert!(!detect_amplicon_bed(compressed, "\t").unwrap());
            let lines = read_bed_lines(compressed).unwrap();
            assert!(!detect_amplicon_bed_from_lines(&lines, "\t").unwrap());
            assert_eq!(
                parse_bed_from_lines(&lines, &cfg, &chr_lengths, None).unwrap(),
                expected_non_amp
            );
        }

        // Amplicon .bed.gz and .bed.bgz single-pass equivalence
        let plain_amp = dir.path().join("amp.bed");
        let gz_amp = dir.path().join("amp.bed.gz");
        let bgz_amp = dir.path().join("amp.bed.bgz");
        std::fs::write(&plain_amp, amp_text).unwrap();
        {
            let mut gz = flate2::write::GzEncoder::new(
                File::create(&gz_amp).unwrap(),
                flate2::Compression::default(),
            );
            gz.write_all(amp_text).unwrap();
            gz.finish().unwrap();
        }
        {
            let mut bgz = noodles_bgzf::io::Writer::new(File::create(&bgz_amp).unwrap());
            bgz.write_all(amp_text).unwrap();
            bgz.finish().unwrap();
        }
        let mut amp_cfg = Config::default();
        amp_cfg.amplicon = Some("10:0.95".to_string());
        let expected_amp = parse_bed(&plain_amp, &amp_cfg, &chr_lengths, None).unwrap();
        for compressed in [&gz_amp, &bgz_amp] {
            let lines = read_bed_lines(compressed).unwrap();
            assert!(detect_amplicon_bed_from_lines(&lines, "\t").unwrap());
            assert_eq!(
                parse_bed_from_lines(&lines, &amp_cfg, &chr_lengths, None).unwrap(),
                expected_amp
            );
        }

        // Tiny < 2-byte BED ("") and 1-byte BED ("\n") do not fail magic-byte probing
        let tiny_bed = dir.path().join("tiny.bed");
        std::fs::write(&tiny_bed, b"\n").unwrap();
        assert!(parse_bed(&tiny_bed, &cfg, &chr_lengths, None)
            .unwrap()
            .is_empty());

        // UTF-8 BOM on line 0 (`#comment`) + double `\r\r\n` line ending (`AR-4`)
        let bom_cr_input = "\u{feff}#comment\nchr1\t10\t20\tTP53\r\r\n";
        let bom_bed = dir.path().join("bom_cr.bed");
        let bom_bed_gz = dir.path().join("bom_cr.bed.gz");
        std::fs::write(&bom_bed, bom_cr_input.as_bytes()).unwrap();
        {
            let mut gz = flate2::write::GzEncoder::new(
                File::create(&bom_bed_gz).unwrap(),
                flate2::Compression::default(),
            );
            gz.write_all(bom_cr_input.as_bytes()).unwrap();
            gz.finish().unwrap();
        }

        for p in [&bom_bed, &bom_bed_gz] {
            let parsed = parse_bed(p, &cfg, &chr_lengths, None).unwrap();
            assert_eq!(parsed.len(), 1);
            assert_eq!(parsed[0].len(), 1);
            assert_eq!(parsed[0][0].chr, "chr1");
            assert_eq!(parsed[0][0].gene, "TP53");

            let lines = read_bed_lines(p).unwrap();
            assert!(!detect_amplicon_bed_from_lines(&lines, "\t").unwrap());
            let from_lines = parse_bed_from_lines(&lines, &cfg, &chr_lengths, None).unwrap();
            assert_eq!(from_lines, parsed);
        }

        // Direct un-normalized slice passed to *_from_lines also normalizes line-0 BOM and \r
        let raw_slice = vec![
            "\u{feff}#comment\r".to_string(),
            "chr1\t10\t20\tTP53\r\r".to_string(),
        ];
        assert!(!detect_amplicon_bed_from_lines(&raw_slice, "\t").unwrap());
        let from_raw = parse_bed_from_lines(&raw_slice, &cfg, &chr_lengths, None).unwrap();
        assert_eq!(from_raw[0][0].chr, "chr1");
        assert_eq!(from_raw[0][0].gene, "TP53");

        // Short-pipe 1-byte-at-a-time reader still detects gzip magic [0x1f, 0x8b]
        struct OneByteReader(std::io::Cursor<Vec<u8>>);
        impl Read for OneByteReader {
            fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
                if buf.is_empty() {
                    return Ok(0);
                }
                self.0.read(&mut buf[..1])
            }
        }
        let gz_bytes = std::fs::read(&gz_bed).unwrap();
        let short_pipe_reader = open_bed_reader_from_read(
            OneByteReader(std::io::Cursor::new(gz_bytes.clone())),
            MAX_BED_BYTES,
        )
        .unwrap();
        assert_eq!(
            parse_bed_from_reader(short_pipe_reader, &cfg, &chr_lengths, None).unwrap(),
            expected_non_amp
        );

        // Bounded decompression: exceeding max_bytes returns VardictError::Parse
        let capped_reader = open_bed_reader_from_read(std::io::Cursor::new(gz_bytes), 16).unwrap();
        assert!(matches!(
            read_bed_lines_with_limit(capped_reader, 16),
            Err(VardictError::Parse(_))
        ));

        fn _assert_send<T: Send + std::fmt::Debug>() {}
        _assert_send::<BedReader>();
        let bed_reader = open_bed_reader(&gz_bed).unwrap();
        let dbg = format!("{bed_reader:?}");
        assert!(
            dbg.contains("BedReader") && dbg.contains("gzip"),
            "dbg={dbg}"
        );
    }

    #[test]
    fn batch12_region_control_bytes_and_java_split_regex_limits() {
        let mut cfg = Config::default();
        cfg.zero_based = true;
        cfg.col_chr = 0;
        cfg.col_start = 1;
        cfg.col_end = 2;
        cfg.col_seg_start = 1;
        cfg.col_seg_end = 2;
        cfg.col_gene = Some(3);
        cfg.column_for_chromosome = Some(0);
        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr1".to_string(), 100_000);

        // Control/whitespace bytes in chr or control bytes in gene must be rejected
        assert!(
            parse_region_flag("chr 1:10-20", &cfg, &chr_lengths).is_err(),
            "whitespace in region chr must be rejected"
        );
        assert!(
            parse_region_flag("chr1:10-20:GENE\tINJECT", &cfg, &chr_lengths).is_err(),
            "tab in region gene must be rejected"
        );
        assert!(
            parse_bed_from_reader(
                "chr1\t10\t20\tTP\x0053\n".as_bytes(),
                &cfg,
                &chr_lengths,
                None
            )
            .is_err(),
            "NUL byte in non-amp BED gene must be rejected"
        );
        let mut amp_cfg = cfg.clone();
        amp_cfg.amplicon = Some("10:0.95".to_string());
        assert!(
            parse_bed_from_reader(
                "chr1\t10\t20\tTP\x7f53\t0\t.\t10\t20\n".as_bytes(),
                &amp_cfg,
                &chr_lengths,
                None
            )
            .is_err(),
            "DEL byte in amplicon BED gene must be rejected"
        );

        // Oversized delimiter regex exceeding 1 MiB compiled NFA must fail cleanly via VardictError::Parse
        let huge_delim = "(?:[a-zA-Z0-9]{1000}){100}";
        match java_split("a b c", huge_delim) {
            Err(VardictError::Parse(msg)) => {
                assert!(
                    msg.contains("exceeds size limit") || msg.contains("invalid delimiter regex"),
                    "unexpected error message: {msg}"
                );
            }
            other => panic!("oversized regex delimiter must be rejected by RegexBuilder size_limit, got {other:?}"),
        }
        // Valid custom regex delimiters still work and switch cleanly across cached calls,
        // keeping ASCII-only Java Pattern semantics (U+00A0 NBSP is NOT split by \s+).
        assert_eq!(
            java_split("chr1\t100\t200\tBRCA1\u{00a0}exon11", r"\s+").unwrap(),
            vec!["chr1", "100", "200", "BRCA1\u{00a0}exon11"]
        );
        assert_eq!(
            java_split("chr1   10  20", " +").unwrap(),
            vec!["chr1", "10", "20"]
        );
        assert_eq!(
            java_split("chr1;;10;;20;;", ";+").unwrap(),
            vec!["chr1", "10", "20"]
        );

        // MAX_TOTAL_REGIONS enforcement across non-amp and amplicon BED parsers
        assert_eq!(MAX_TOTAL_REGIONS, 10_000_000);
        let three_lines = [
            "chr1\t10\t20\tG1".to_string(),
            "chr1\t30\t40\tG2".to_string(),
            "chr1\t50\t60\tG3".to_string(),
        ];
        let mut src_ok = SliceBedLines::new(&three_lines);
        assert!(
            parse_non_amp_bed_from_source_with_limit(&mut src_ok, &cfg, &chr_lengths, None, 3)
                .is_ok()
        );
        let mut src_over = SliceBedLines::new(&three_lines);
        assert!(parse_non_amp_bed_from_source_with_limit(
            &mut src_over,
            &cfg,
            &chr_lengths,
            None,
            2
        )
        .is_err());
        let three_amp = [
            "chr1\t10\t20\tG1\t0\t.\t10\t20".to_string(),
            "chr1\t30\t40\tG2\t0\t.\t30\t40".to_string(),
            "chr1\t50\t60\tG3\t0\t.\t50\t60".to_string(),
        ];
        let mut amp_src_over = SliceBedLines::new(&three_amp);
        assert!(parse_amp_bed_from_source_with_limit(
            &mut amp_src_over,
            &amp_cfg,
            &chr_lengths,
            None,
            2
        )
        .is_err());
    }

    /// Real-data provenance: NIST GIAB HG002 GRCh38_GIABv3 chr20:10005600-10005800 target interval.
    #[test]
    fn preset_hifi_and_ont_bed_column_and_gene_resolution() {
        use crate::config::WorkflowPreset;

        let mut chr_lengths = HashMap::new();
        chr_lengths.insert("chr20".to_string(), 64_444_167);

        for preset in [
            WorkflowPreset::Hifi,
            WorkflowPreset::Ont,
            WorkflowPreset::Ultima,
        ] {
            let cfg = Config::from_preset(preset);
            assert_eq!(cfg.col_gene, Some(3));
            assert_eq!(cfg.column_for_chromosome, Some(0));
            assert!(cfg.zero_based);

            // Standard (0, 1, 2) BED columns keep col_gene = Some(3); custom columns fall back to Some(12).
            assert_eq!(
                resolve_preset_col_gene(Some(preset), None, (0, 1, 2), 1, 2, cfg.col_gene),
                Some(3)
            );
            assert_eq!(
                resolve_preset_col_gene(Some(preset), None, (1, 2, 3), 2, 3, cfg.col_gene),
                Some(12)
            );
            assert_eq!(
                resolve_preset_col_gene(Some(preset), None, (0, 1, 2), 3, 4, cfg.col_gene),
                Some(12)
            );
            assert_eq!(
                resolve_preset_col_gene(Some(preset), Some(5), (1, 2, 3), 2, 3, cfg.col_gene),
                Some(4)
            );
            assert_eq!(
                resolve_preset_col_gene(Some(preset), Some(0), (0, 1, 2), 1, 2, cfg.col_gene),
                None
            );

            // 4-column BED preserves col 4 gene name (including apostrophes) with 0-based -> 1-based conversion.
            let bed4 = parse_bed_from_reader(
                "chr20\t10005600\t10005800\t3'_UTR\n".as_bytes(),
                &cfg,
                &chr_lengths,
                None,
            )
            .unwrap();
            assert_eq!(bed4.len(), 1);
            assert_eq!(bed4[0][0].chr, "chr20");
            assert_eq!(bed4[0][0].start, Pos1(10005601));
            assert_eq!(bed4[0][0].end, Pos1(10005800));
            assert_eq!(bed4[0][0].gene, "3'_UTR");
            assert!(bed4[0][0].amplicon.is_none());

            // 3-column BED gracefully falls back to chromosome name when col 4 is absent.
            let bed3 = parse_bed_from_reader(
                "chr20\t10005600\t10005800\n".as_bytes(),
                &cfg,
                &chr_lengths,
                None,
            )
            .unwrap();
            assert_eq!(bed3.len(), 1);
            assert_eq!(bed3[0][0].start, Pos1(10005601));
            assert_eq!(bed3[0][0].end, Pos1(10005800));
            assert_eq!(bed3[0][0].gene, "chr20");

            // 8-column UCSC BED stays in non-amplicon SimpleMode under --preset hifi|ont.
            let bed8 = parse_bed_from_reader(
                "chr20\t10005600\t10005800\tGENE1\t0\t+\t10005610\t10005790\n".as_bytes(),
                &cfg,
                &chr_lengths,
                None,
            )
            .unwrap();
            assert_eq!(bed8.len(), 1);
            assert_eq!(bed8[0][0].gene, "GENE1");
            assert!(bed8[0][0].amplicon.is_none());
        }
    }
}
