//! VCF format output serialization and var2vcf_valid filtering.
//! Ports var2vcf_valid.pl.

use crate::config::Config;
use crate::output::table::{
    clean_nonneg_sd, push_java_rounded_compat, push_keep_compat, push_stripped_compat,
    push_vcf_rounded,
};
use crate::regions::Region;
use crate::variations::Variant;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{self, Write};

pub(crate) fn append_filter_keeping_ampbias_last(cur: &str, tag: &str) -> String {
    if cur.is_empty() || cur == "PASS" || cur == "." {
        return tag.to_string();
    }
    if cur.split(';').any(|tok| tok == tag) {
        return cur.to_string();
    }
    if cur == "AMPBIAS" {
        return format!("{tag};AMPBIAS");
    }
    if let Some(prefix) = cur.strip_suffix(";AMPBIAS") {
        return format!("{prefix};{tag};AMPBIAS");
    }
    format!("{cur};{tag}")
}

fn append_pre_vcf_drop_keeping_ampbias_last(cur: &str) -> String {
    append_filter_keeping_ampbias_last(cur, "PreVcfDrop")
}

#[derive(Clone, Copy)]
struct SvTrackLocus<'a> {
    chr: &'a str,
    pos1: u32,
    end1: u32,
    mate_loc: Option<(&'a str, u32)>,
    ref_a: &'a str,
    alt_a: &'a str,
}

#[inline]
fn is_sv_track_eligible_allele(config: &Config, ref_a: &str, alt_a: &str) -> bool {
    if alt_a.starts_with('<') || alt_a.contains('[') || alt_a.contains(']') {
        return true;
    }
    if !config.sv_mode.is_new_engine() || alt_a == "." {
        return false;
    }
    let min_explicit_len = if config.effective_long_read_mode() {
        30
    } else {
        50.min(usize::try_from(config.sv_min_len).unwrap_or(50))
    };
    ref_a.len().abs_diff(alt_a.len()) >= min_explicit_len
}

#[inline]
fn sv_end_pos1(pos1: i32, ref_a: &str, alt_a: &str, raw_end: i32) -> u32 {
    let p1 = u32::try_from(pos1.max(1)).unwrap_or(1);
    if alt_a.starts_with('<') && alt_a != "<INS>" && raw_end > 0 {
        return u32::try_from(raw_end).unwrap_or(p1).max(p1);
    }
    if alt_a.contains('[') || alt_a.contains(']') || alt_a == "<INS>" {
        return p1;
    }
    p1.saturating_add(u32::try_from(ref_a.len().saturating_sub(1)).unwrap_or(0))
}

fn sv_blacklist_hit(config: &Config, locus: SvTrackLocus<'_>) -> bool {
    let Some(tracks) = config.sv_tracks.as_deref() else {
        return false;
    };
    if !tracks.has_blacklist() || !is_sv_track_eligible_allele(config, locus.ref_a, locus.alt_a) {
        return false;
    }
    tracks.overlaps_blacklist(locus.chr, locus.pos1, locus.end1)
        || locus
            .mate_loc
            .is_some_and(|(mc, mp)| tracks.overlaps_blacklist(mc, mp, mp))
}

fn append_sv_track_info(buf: &mut String, config: &Config, locus: SvTrackLocus<'_>) {
    let Some(tracks) = config.sv_tracks.as_deref() else {
        return;
    };
    if !is_sv_track_eligible_allele(config, locus.ref_a, locus.alt_a) {
        return;
    }
    if tracks.has_tandem_repeats()
        && (tracks.overlaps_trf(locus.chr, locus.pos1, locus.end1)
            || locus
                .mate_loc
                .is_some_and(|(mc, mp)| tracks.overlaps_trf(mc, mp, mp)))
    {
        buf.push_str(";SV_TRF");
    }
    if tracks.has_rmsk() {
        let cls = tracks
            .rmsk_class_at(locus.chr, locus.pos1, locus.end1)
            .or_else(|| {
                locus
                    .mate_loc
                    .and_then(|(mc, mp)| tracks.rmsk_class_at(mc, mp, mp))
            });
        if let Some(lbl) = cls {
            buf.push_str(";SV_RMSK=");
            buf.push_str(lbl);
        }
    }
}

fn validate_vcf_header_inputs(config: &Config) -> io::Result<()> {
    if config.preset.is_some()
        && config.compat.target == crate::config::CompatTarget::VardictJava183
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--preset cannot be combined with CompatTarget::VardictJava183",
        ));
    }
    if config
        .reference
        .as_bytes()
        .iter()
        .any(|&b| b < 0x20 || b == 0x7F)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "reference FASTA path (-G) must not contain ASCII control characters",
        ));
    }
    if config
        .sample
        .as_bytes()
        .iter()
        .any(|&b| b < 0x20 || b == 0x7F)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "sample name (-N) contains invalid ASCII control characters",
        ));
    }
    Ok(())
}

pub(crate) fn load_contigs_from_fai_checked(
    reference_path: &str,
) -> io::Result<Vec<(String, Option<u64>)>> {
    if reference_path.is_empty() {
        return Ok(Vec::new());
    }
    let fai_path = crate::reference::resolve_fasta_fai_path(std::path::Path::new(reference_path));
    let buf = match crate::reference::read_fai_bytes_bounded(&fai_path) {
        Ok(b) => b,
        Err(crate::types::VardictError::Io(e)) if e.kind() == io::ErrorKind::NotFound => {
            if std::fs::symlink_metadata(&fai_path).is_ok() {
                return Err(e);
            }
            return Ok(Vec::new());
        }
        Err(crate::types::VardictError::Io(e)) => return Err(e),
        Err(other) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                other.to_string(),
            ))
        }
    };

    let mut non_comment_lines: Vec<&[u8]> = Vec::new();
    for raw_line in buf.split(|&b| b == b'\n') {
        let line = raw_line.strip_suffix(b"\r").unwrap_or(raw_line);
        let trimmed = line.trim_ascii();
        if trimmed.is_empty() || trimmed.starts_with(b"#") {
            continue;
        }
        non_comment_lines.push(line);
    }
    if non_comment_lines.is_empty() {
        return Ok(Vec::new());
    }

    let has_five_col_line = non_comment_lines.iter().any(|line| {
        line.split(|&b| b.is_ascii_whitespace())
            .filter(|tok| !tok.is_empty())
            .count()
            >= 5
    });

    if has_five_col_line {
        let index =
            crate::reference::parse_validated_fai_bytes(&buf, &fai_path).map_err(|e| match e {
                crate::types::VardictError::Io(io_err) => io_err,
                other => io::Error::new(io::ErrorKind::InvalidData, other.to_string()),
            })?;
        let mut contigs = Vec::with_capacity(index.as_ref().len());
        for rec in index.as_ref() {
            let name = String::from_utf8_lossy(rec.name()).into_owned();
            contigs.push((name, Some(rec.length())));
        }
        return Ok(contigs);
    }

    let mut contigs = Vec::with_capacity(non_comment_lines.len());
    let mut seen_names: std::collections::HashSet<&[u8]> =
        std::collections::HashSet::with_capacity(non_comment_lines.len());
    for line in non_comment_lines {
        let mut parts = line
            .split(|&b| b.is_ascii_whitespace())
            .filter(|tok| !tok.is_empty());
        let Some(name_bytes) = parts.next() else {
            continue;
        };
        if !crate::reference::is_valid_contig_name_bytes(name_bytes) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Invalid contig name '{}' in FASTA index '{}'",
                    crate::util::SanitizedBytes(name_bytes),
                    fai_path.display()
                ),
            ));
        }
        if !seen_names.insert(name_bytes) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Duplicate contig name '{}' in FASTA index '{}'",
                    crate::util::SanitizedBytes(name_bytes),
                    fai_path.display()
                ),
            ));
        }
        let Some(len_bytes) = parts.next() else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Missing contig length for '{}' in FASTA index '{}'",
                    crate::util::SanitizedBytes(name_bytes),
                    fai_path.display()
                ),
            ));
        };
        let len = std::str::from_utf8(len_bytes)
            .ok()
            .and_then(|s| s.parse::<u64>().ok())
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "Invalid contig length for '{}' in FASTA index '{}'",
                        crate::util::SanitizedBytes(name_bytes),
                        fai_path.display()
                    ),
                )
            })?;
        contigs.push((String::from_utf8_lossy(name_bytes).into_owned(), Some(len)));
    }
    Ok(contigs)
}

fn load_contigs_checked(
    reference_path: &str,
    bam_chrom_lengths: &HashMap<String, usize>,
) -> io::Result<Vec<(String, Option<u64>)>> {
    let fai_contigs = load_contigs_from_fai_checked(reference_path)?;
    if !fai_contigs.is_empty() {
        return Ok(fai_contigs);
    }

    // Fallback: use BAM chromosomes lengths, sorted in standard chromosome order.
    let mut contigs: Vec<(String, Option<u64>)> = Vec::with_capacity(bam_chrom_lengths.len());
    for (k, &v) in bam_chrom_lengths {
        if !crate::reference::is_valid_contig_name_bytes(k.as_bytes()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Invalid contig name '{}' in BAM/CRAM header",
                    crate::util::SanitizedBytes(k.as_bytes())
                ),
            ));
        }
        contigs.push((k.clone(), Some(v as u64)));
    }
    contigs.sort_by(|a, b| chrom_compare(&a.0, &b.0));
    Ok(contigs)
}

/// Load contig lengths from reference .fai index, falling back to BAM header.
/// Ports print_contigs / print_reference logic and fixes issue #320.
#[deprecated(
    since = "1.4.0",
    note = "contig lengths are resolved internally by the VCF writer via load_contigs_checked; removal planned for 2.0"
)]
pub fn load_contigs(
    reference_path: &str,
    bam_chrom_lengths: &HashMap<String, usize>,
) -> Vec<(String, usize)> {
    match load_contigs_checked(reference_path, bam_chrom_lengths) {
        Ok(contigs) => contigs
            .into_iter()
            .filter_map(|(name, len)| usize::try_from(len?).ok().map(|l| (name, l)))
            .collect(),
        Err(_) => Vec::new(),
    }
}

/// Standard chromosome ordering for `##contig` fallback headers.
fn chrom_compare(a: &str, b: &str) -> std::cmp::Ordering {
    let clean_a = a.strip_prefix("chr").unwrap_or(a);
    let clean_b = b.strip_prefix("chr").unwrap_or(b);

    let a_is_num = !clean_a.is_empty() && clean_a.bytes().all(|b| b.is_ascii_digit());
    let b_is_num = !clean_b.is_empty() && clean_b.bytes().all(|b| b.is_ascii_digit());

    match (a_is_num, b_is_num) {
        (true, true) => {
            let val_a: u32 = clean_a.parse().unwrap_or(0);
            let val_b: u32 = clean_b.parse().unwrap_or(0);
            val_a.cmp(&val_b)
        }
        (true, false) => std::cmp::Ordering::Less,
        (false, true) => std::cmp::Ordering::Greater,
        (false, false) => {
            let rank = |s: &str| -> u32 {
                match s {
                    "X" => 1,
                    "Y" => 2,
                    "M" | "MT" => 3,
                    _ => 4,
                }
            };
            let rank_a = rank(clean_a);
            let rank_b = rank(clean_b);
            if rank_a != rank_b {
                rank_a.cmp(&rank_b)
            } else {
                clean_a.cmp(clean_b)
            }
        }
    }
    .then_with(|| a.cmp(b))
}

/// Ports `var2vcf_valid.pl:254-288` and `var2vcf_paired.pl:260-294` (`sub reorder`).
/// Delegates to [`reorder_chromosomes_with_compat`] with `preserve_mixed = false`.
pub fn perl_reorder_chromosomes<S: AsRef<str>>(chrs: &[S]) -> Vec<String> {
    reorder_chromosomes_with_compat(chrs, false)
}

/// Chromosome ordering helper parameterized by `preserve_mixed`:
/// - Deduplicates input chromosomes preserving first-seen order (`unique_chrs`).
/// - `@chrn`: chromosomes containing at least one ASCII digit (`\d`) and NO `'_'`,
///   paired with their digits-only string (`$t =~ s/\D//g`), stable-sorted ascending
///   by exact non-negative integer value of the digits string (without `u64` overflow).
/// - `@nonchrn`: chromosomes without digits or containing `'_'`, excluding
///   `"X"`, `"chrX"`, `"Y"`, `"chrY"`, `"MT"`, `"chrM"` (note `"M"` is NOT excluded).
/// - When `!preserve_mixed` (`COMPAT_VARDICTJAVA_1_8_3`): appends sex and mitochondrial
///   chromosomes via Perl's `if ... elsif` chain (`X` else `chrX`, `Y` else `chrY`,
///   `MT` else `chrM`), replicating upstream v1.8.3's drop when both unprefixed and
///   `chr`-prefixed names are present.
/// - When `preserve_mixed` (`COMPAT_OFF`): appends all present sex and mitochondrial
///   chromosomes via independent `if` checks in canonical order
///   (`X`, `chrX`, `Y`, `chrY`, `MT`, `chrM`) so zero chromosomes are dropped.
/// - Followed by `@nonchrn` in first-seen order.
pub fn reorder_chromosomes_with_compat<S: AsRef<str>>(
    chrs: &[S],
    preserve_mixed: bool,
) -> Vec<String> {
    let mut seen = std::collections::HashSet::with_capacity(chrs.len());
    let mut unique_chrs = Vec::with_capacity(chrs.len());
    for c in chrs {
        let s = c.as_ref();
        if seen.insert(s) {
            unique_chrs.push(s);
        }
    }

    let mut chrn: Vec<(String, &str)> = Vec::new();
    let mut nonchrn: Vec<&str> = Vec::new();
    for &c in &unique_chrs {
        if c.bytes().any(|b| b.is_ascii_digit()) && !c.contains('_') {
            let digits: String = c.chars().filter(|ch| ch.is_ascii_digit()).collect();
            chrn.push((digits, c));
        } else if !matches!(c, "X" | "chrX" | "Y" | "chrY" | "MT" | "chrM") {
            nonchrn.push(c);
        }
    }

    chrn.sort_by(|(da, _), (db, _)| {
        let na = da.trim_start_matches('0');
        let nb = db.trim_start_matches('0');
        na.len().cmp(&nb.len()).then_with(|| na.cmp(nb))
    });

    let mut order: Vec<String> = chrn.into_iter().map(|(_, c)| c.to_string()).collect();
    if preserve_mixed {
        if seen.contains("X") {
            order.push("X".to_string());
        }
        if seen.contains("chrX") {
            order.push("chrX".to_string());
        }
        if seen.contains("Y") {
            order.push("Y".to_string());
        }
        if seen.contains("chrY") {
            order.push("chrY".to_string());
        }
        if seen.contains("MT") {
            order.push("MT".to_string());
        }
        if seen.contains("chrM") {
            order.push("chrM".to_string());
        }
    } else {
        if seen.contains("X") {
            order.push("X".to_string());
        } else if seen.contains("chrX") {
            order.push("chrX".to_string());
        }
        if seen.contains("Y") {
            order.push("Y".to_string());
        } else if seen.contains("chrY") {
            order.push("chrY".to_string());
        }
        if seen.contains("MT") {
            order.push("MT".to_string());
        } else if seen.contains("chrM") {
            order.push("chrM".to_string());
        }
    }
    for c in nonchrn {
        order.push(c.to_string());
    }
    order
}

/// Effective VCF post-filter allele-frequency threshold and optional raw CLI token
/// (`AstraZeneca-NGS/VarDict@009e017` `var2vcf_valid.pl:21,99,159`,
/// `var2vcf_paired.pl:21,85,165`; `MHH-Bioinformatics-Hematology/vardictcpp#4`).
///
/// - Explicit `--vcf-af` (`config.vcf_af`) always overrides `-f` (`config.af_threshold` /
///   `config.af_threshold_raw`), falling back to the `-f` threshold if `vcf_af.value` is
///   negative or non-finite.
/// - Single-sample (`is_paired == false`, `var2vcf_valid.pl:21` `my $Freq = $opt_f ? $opt_f : 0.02;`):
///   bare `-f 0` (`af_threshold == 0.0 && !af_threshold_truthy_zero`) is falsy in Perl and
///   maps to `0.02` (`"0.02"`), whereas truthy zero (`-f 0.0` / `-f -0`) or positive `-f`
///   (`0.050`, `1e-5`, `.01`, or `-f 0.001 -p` pileup) preserves `config.af_threshold` and
///   `config.af_threshold_raw`.
/// - Paired (`is_paired == true`, `var2vcf_paired.pl:21` `my $FREQ = defined($opt_f) ? $opt_f : 0.02;`):
///   `-f 0` (`raw == Some("0")`) keeps `0.0` and `"0"` (`f0`), and `-f 0.0` keeps `"0.0"` (`f0.0`).
#[derive(Clone, Copy)]
struct ResolvedAfThreshold<'a> {
    value: f64,
    raw: Option<&'a str>,
    fallback: f64,
}

impl<'a> ResolvedAfThreshold<'a> {
    #[inline]
    fn from_config(config: &'a Config, is_paired: bool) -> Self {
        let (base_val, base_raw) = if !config.af_threshold.is_finite()
            || config.af_threshold < 0.0
            || (!is_paired && config.af_threshold == 0.0 && !config.af_threshold_truthy_zero)
        {
            (0.02, None)
        } else {
            let v = if config.af_threshold == 0.0 {
                0.0
            } else {
                config.af_threshold
            };
            (v, config.af_threshold_raw.as_deref())
        };

        if let Some(ref thr) = config.vcf_af {
            if thr.value.is_finite() && thr.value >= 0.0 {
                let v = if thr.value == 0.0 { 0.0 } else { thr.value };
                return Self {
                    value: v,
                    raw: thr.raw.as_deref(),
                    fallback: base_val,
                };
            }
        }
        Self {
            value: base_val,
            raw: base_raw,
            fallback: base_val,
        }
    }
}

/// Effective SNV cluster distance `$opt_c` (`var2vcf_valid.pl:29`, `var2vcf_paired.pl:31`),
/// defaulting to `0` when `--vcf-cluster-dist` is unset.
#[inline]
pub fn effective_vcf_cluster_dist(config: &Config) -> i32 {
    config
        .vcf_cluster_dist
        .as_ref()
        .map_or(0, |t| t.value.max(0))
}

#[inline]
fn sanitize_nonneg_i32(val: i32, fallback: i32) -> i32 {
    if val < 0 {
        fallback
    } else {
        val
    }
}

#[inline]
fn effective_gt_freq(config: &Config) -> f64 {
    match config.vcf_gt_freq {
        Some(v) if v.is_finite() && (0.0..=1.0).contains(&v) => {
            if v == 0.0 {
                0.0
            } else {
                v
            }
        }
        _ => 0.2,
    }
}

#[inline]
fn sanitize_nonneg_f64(val: f64, fallback: f64) -> f64 {
    if !val.is_finite() || val < 0.0 {
        fallback
    } else if val == 0.0 {
        0.0
    } else {
        val
    }
}

/// Perl's default numeric stringification when interpolating an NV into a
/// string: C `%.15g` semantics (15 significant digits, trailing zeros and dot
/// trimmed; `%e` form with a signed >=2-digit exponent outside `[1e-4, 1e15)`),
/// written directly to `out` using stack buffers (`StackBuf<64>`).
fn write_perl_num_str<W: std::fmt::Write>(out: &mut W, x: f64) {
    if x.is_nan() {
        let _ = out.write_str("NaN");
        return;
    }
    if x.is_infinite() {
        let _ = out.write_str(if x < 0.0 { "-Inf" } else { "Inf" });
        return;
    }
    let neg = x < 0.0;
    let a = x.abs();
    if a == 0.0 {
        let _ = out.write_str("0");
        return;
    }
    if neg {
        let _ = out.write_char('-');
    }
    let p = 15i32;
    let mut e = crate::types::StackBuf::<64>::new();
    let _ = write!(e, "{:.*e}", (p - 1) as usize, a);
    let e_str = e.as_str();
    let (mant, exp) = e_str.split_once(['e', 'E']).unwrap_or((e_str, "0"));
    let exp10: i32 = exp.parse().unwrap_or(0);
    if exp10 < -4 || exp10 >= p {
        let mant = mant.trim_end_matches('0').trim_end_matches('.');
        let _ = write!(
            out,
            "{}e{}{:02}",
            mant,
            if exp10 < 0 { '-' } else { '+' },
            exp10.abs()
        );
    } else {
        let prec = (p - 1 - exp10).max(0) as usize;
        let mut f = crate::types::StackBuf::<64>::new();
        let _ = write!(f, "{:.*}", prec, a);
        let f_str = f.as_str();
        if f_str.contains('.') {
            let trimmed = f_str.trim_end_matches('0');
            let _ = out.write_str(trimmed.strip_suffix('.').unwrap_or(trimmed));
        } else {
            let _ = out.write_str(f_str);
        }
    }
}

/// Writes a sanitized float threshold label (`<= 64` ASCII bytes) into `out`:
/// re-validates `raw` via [`crate::config::validate_vcf_nonneg_float_token`] and
/// `to_bits()` agreement so direct library `&Config` callers cannot inject newlines,
/// tabs, or unbounded strings into VCF headers/filters, falling back to `write_perl_num_str`.
fn write_float_threshold_label_raw<W: std::fmt::Write>(
    out: &mut W,
    value: f64,
    raw: Option<&str>,
    fallback: f64,
) {
    let val = sanitize_nonneg_f64(value, fallback);
    if let Some(raw) = raw {
        if let Ok((norm_val, norm_raw)) = crate::config::validate_vcf_nonneg_float_token(raw) {
            if norm_val.to_bits() == val.to_bits() {
                let _ = out.write_str(norm_raw);
                return;
            }
        }
    }
    write_perl_num_str(out, val);
}

#[inline]
fn write_vcf_threshold_label<W: std::fmt::Write>(
    out: &mut W,
    thr: &crate::config::VcfThreshold<f64>,
    fallback: f64,
) {
    write_float_threshold_label_raw(out, thr.value, thr.raw.as_deref(), fallback);
}

#[inline]
fn header_float_label<'a>(
    opt: Option<&'a crate::config::VcfThreshold<f64>>,
    default_str: &'static str,
    default_num: f64,
    scratch: &'a mut crate::types::StackBuf<64>,
) -> &'a str {
    match opt {
        None => default_str,
        Some(thr) => {
            *scratch = crate::types::StackBuf::<64>::new();
            write_vcf_threshold_label(scratch, thr, default_num);
            scratch.as_str()
        }
    }
}

/// Writes a sanitized `VcfThreshold<i32>` label (`<= 64` ASCII bytes) into `out`:
/// re-validates `thr.raw` via [`crate::config::validate_vcf_nonneg_i32_token`] and
/// numeric agreement so direct library `&Config` callers cannot inject newlines,
/// tabs, or unbounded strings into VCF headers/filters, falling back to decimal `{val}`.
fn write_vcf_int_threshold_label<W: std::fmt::Write>(
    out: &mut W,
    thr: &crate::config::VcfThreshold<i32>,
    fallback: i32,
) {
    let val = sanitize_nonneg_i32(thr.value, fallback);
    if let Some(raw) = thr.raw.as_deref() {
        if let Ok((norm_val, norm_raw)) = crate::config::validate_vcf_nonneg_i32_token(raw) {
            if norm_val == val {
                let _ = out.write_str(norm_raw);
                return;
            }
        }
    }
    let _ = write!(out, "{val}");
}

#[inline]
fn header_int_label<'a>(
    opt: Option<&'a crate::config::VcfThreshold<i32>>,
    default_str: &'static str,
    default_num: i32,
    scratch: &'a mut crate::types::StackBuf<64>,
) -> &'a str {
    match opt {
        None => default_str,
        Some(thr) => {
            *scratch = crate::types::StackBuf::<64>::new();
            write_vcf_int_threshold_label(scratch, thr, default_num);
            scratch.as_str()
        }
    }
}

pub(crate) fn prevalidate_vcf_header_contigs(
    config: &Config,
    bam_chrom_lengths: &HashMap<String, usize>,
) -> io::Result<Vec<(String, Option<u64>)>> {
    validate_vcf_header_inputs(config)?;
    load_contigs_checked(&config.reference, bam_chrom_lengths)
}

/// Print VCF 4.2 compliant header populated with contigs.
pub fn print_vcf_header<W: Write>(
    w: &mut W,
    config: &Config,
    bam_chrom_lengths: &HashMap<String, usize>,
) -> io::Result<()> {
    let contigs = prevalidate_vcf_header_contigs(config, bam_chrom_lengths)?;
    print_vcf_header_with_contigs(w, config, &contigs)
}

/// Shared VCF 4.2 preamble (`##fileformat`, `##source`, `##reference`, `.fai` `##contig=` lines,
/// and the common leading `##INFO` block) emitted in identical line order by both
/// `var2vcf_valid.pl` (Simple/Amplicon) and `var2vcf_paired.pl` (Somatic).
fn write_common_vcf_header_prefix<W: Write>(
    w: &mut W,
    config: &Config,
    contigs: &[(String, Option<u64>)],
    orientation_prior: Option<&crate::orientation::LearnedOrientationPriors>,
) -> io::Result<()> {
    const COMMON_INFO_PREFIX: &[&str] = &[
        r#"##INFO=<ID=SAMPLE,Number=1,Type=String,Description="Sample name (with whitespace translated to underscores)">"#,
        r#"##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant Type: SNV Insertion Deletion Complex">"#,
        r#"##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">"#,
        r#"##INFO=<ID=END,Number=1,Type=Integer,Description="Chr End Position">"#,
        r#"##INFO=<ID=VD,Number=1,Type=Integer,Description="Variant Depth">"#,
        r#"##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">"#,
    ];

    writeln!(w, "##fileformat=VCFv4.2")?;
    writeln!(w, "##source=VarDict_v1.8.2")?;
    if config.compat != crate::config::COMPAT_VARDICTJAVA_1_8_3 {
        let compat_label = if config.compat == crate::config::COMPAT_V1_1 {
            "v1.1"
        } else if config.compat == crate::config::COMPAT_V1_2 {
            "v1.2"
        } else if config.compat == crate::config::COMPAT_V1_3 {
            "v1.3"
        } else {
            "off"
        };
        writeln!(w, "##VarDictRustCompat={compat_label}")?;
        if let Some(preset) = config.preset {
            writeln!(w, "##VarDictRustPreset={preset}")?;
        }
    }
    if let Some(prior) = orientation_prior {
        writeln!(w, "##VarDictRustOrientationPrior={prior}")?;
    }
    if let Some(sv_label) = config.sv_mode.header_label() {
        writeln!(w, "##VarDictRustSv=mode={sv_label}")?;
    }
    writeln!(w, "##reference={}", config.reference)?;

    for (name, len) in contigs {
        match *len {
            Some(l) => writeln!(w, "##contig=<ID={},length={}>", name, l)?,
            None => writeln!(w, "##contig=<ID={}>", name)?,
        }
    }
    for line in COMMON_INFO_PREFIX {
        writeln!(w, "{line}")?;
    }
    Ok(())
}

fn write_common_vcf_filter_prefix<W: Write>(
    w: &mut W,
    qmean: &str,
    map_qual: &str,
    pmean: &str,
    sn: &str,
) -> io::Result<()> {
    writeln!(
        w,
        r#"##FILTER=<ID=q{qmean},Description="Mean Base Quality Below {qmean}">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=Q{map_qual},Description="Mean Mapping Quality Below {map_qual}">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=p{pmean},Description="Mean Position in Reads Less than {pmean}">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=SN{sn},Description="Signal to Noise Less than {sn}">"#
    )?;
    writeln!(w, r#"##FILTER=<ID=Bias,Description="Strand Bias">"#)?;
    writeln!(
        w,
        r#"##FILTER=<ID=pSTD,Description="Position in Reads has STD of 0">"#
    )
}

fn write_common_vcf_depth_af_filters<W: Write>(
    w: &mut W,
    config: &Config,
    min_depth: &str,
    min_vd: &str,
    is_paired: bool,
) -> io::Result<()> {
    writeln!(
        w,
        r#"##FILTER=<ID=d{min_depth},Description="Total Depth < {min_depth}">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=v{min_vd},Description="Var Depth < {min_vd}">"#
    )?;
    let af_thr = ResolvedAfThreshold::from_config(config, is_paired);
    let mut s_af = crate::types::StackBuf::<64>::new();
    write_float_threshold_label_raw(&mut s_af, af_thr.value, af_thr.raw, af_thr.fallback);
    let af_lbl = s_af.as_str();
    writeln!(
        w,
        r#"##FILTER=<ID=f{af_lbl},Description="Allele frequency < {af_lbl}">"#
    )
}

const AMPLICON_INFO_HEADERS: &[&str] = &[
    r#"##INFO=<ID=GDAMP,Number=1,Type=Integer,Description="No. of amplicons supporting variant">"#,
    r#"##INFO=<ID=TLAMP,Number=1,Type=Integer,Description="Total of amplicons covering variant">"#,
    r#"##INFO=<ID=NCAMP,Number=1,Type=Integer,Description="No. of amplicons don't work">"#,
    r#"##INFO=<ID=AMPFLAG,Number=1,Type=Integer,Description="Top variant in amplicons don't match">"#,
];

const AMPLICON_FILTER_HEADER: &str =
    r#"##FILTER=<ID=AMPBIAS,Description="Indicate the variant has amplicon bias.">"#;

const ORIENTATION_BIAS_INFO_HEADERS: &[&str] = &[
    r#"##INFO=<ID=OBP,Number=1,Type=Float,Description="Fisher's exact test p-value for F1R2/F2R1 read-pair orientation bias">"#,
    r#"##INFO=<ID=SOB,Number=1,Type=Float,Description="Symmetric read-pair orientation bias score |F1R2-F2R1|/(F1R2+F2R1) for ALT allele">"#,
];

const ORIENTATION_BIAS_FORMAT_HEADERS: &[&str] = &[
    r#"##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="Count of F1R2 (forward R1 / reverse R2) read pairs supporting REF and ALT alleles">"#,
    r#"##FORMAT=<ID=F2R1,Number=R,Type=Integer,Description="Count of F2R1 (reverse R1 / forward R2) read pairs supporting REF and ALT alleles">"#,
];

const HAPLOTYPE_INFO_HEADERS: &[&str] = &[
    r#"##INFO=<ID=HAP,Number=2,Type=Integer,Description="Phased ALT read counts on haplotype 1 and haplotype 2 (HP:i:1,HP:i:2)">"#,
    r#"##INFO=<ID=HPS,Number=1,Type=Integer,Description="Dominant phase set identifier (PS:i)">"#,
];

const HAP_BIAS_FILTER_HEADER: &str = r#"##FILTER=<ID=HapBias,Description="Unphased homopolymer/repeat indel artifact contradicting local HP:i haplotype structure">"#;
const HYBRID_INFO_HEADERS: [&str; 2] = [
    r#"##INFO=<ID=PLAT_SUP,Number=.,Type=String,Description="Per-platform supporting read depth and total site depth (tag:vd/dp,...)">"#,
    r#"##INFO=<ID=PLAT_VAF,Number=.,Type=String,Description="Per-platform variant allele fraction (tag:vaf,...)">"#,
];
const HYBRID_FILTER_HEADERS: [&str; 2] = [
    r#"##FILTER=<ID=PlatformDiscordance,Description="Variant contradicted by higher-accuracy sequencing platform in hybrid mode">"#,
    r#"##FILTER=<ID=RnaOnly,Description="Variant supported exclusively or disproportionately by RNA-Seq reads (possible RNA editing or artifact)">"#,
];

#[inline]
fn append_hybrid_info(
    buf: &mut String,
    config: &Config,
    plat_stats: Option<&crate::hybrid::PlatformCounts>,
    exact_tie: bool,
) {
    if !config.hybrid_active() {
        return;
    }
    let (Some(ref plan), Some(stats)) = (&config.hybrid_plan, plat_stats) else {
        return;
    };
    if plan.active_platforms.is_empty() {
        return;
    }
    buf.push_str(";PLAT_SUP=");
    stats.format_plat_sup(&plan.active_platforms, buf);
    buf.push_str(";PLAT_VAF=");
    stats.format_plat_vaf(&plan.active_platforms, exact_tie, buf);
}

#[inline]
fn write_hybrid_header_tag<W: Write>(w: &mut W, config: &Config) -> io::Result<()> {
    if let Some(ref plan) = config.hybrid_plan {
        if plan.active {
            writeln!(
                w,
                "##VarDictRustHybrid=platforms={}",
                plan.format_header_platforms()
            )?;
        }
    }
    Ok(())
}

const DMETH_INFO_HEADER: &str = r#"##INFO=<ID=DMETH,Number=1,Type=Float,Description="Allele-specific cis-CpG methylation difference (ALT - REF) within 200 bp">"#;

const METH_FORMAT_HEADER: &str = r#"##FORMAT=<ID=METH,Number=R,Type=Float,Description="Mean 5mC+5hmC cis-CpG methylation fraction within 200 bp for REF and ALT alleles">"#;

const PS_FORMAT_HEADER: &str =
    r#"##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set identifier">"#;

const ERRP_INFO_HEADER: &str = r#"##INFO=<ID=ERRP,Number=1,Type=Float,Description="Beta-Binomial upper-tail p-value for repeat-unit polymer stutter error">"#;

const HOTSPOT_INFO_HEADER: &str = r#"##INFO=<ID=HOTSPOT,Number=0,Type=Flag,Description="Variant matches curated somatic hotspot allele">"#;

fn format_ob_header_threshold(
    val: f64,
    default_val: f64,
    default_str: &'static str,
) -> std::borrow::Cow<'static, str> {
    if val.to_bits() == default_val.to_bits() {
        return std::borrow::Cow::Borrowed(default_str);
    }
    if val == 0.0 {
        return std::borrow::Cow::Borrowed("0");
    }
    if val == 1.0 {
        return std::borrow::Cow::Borrowed("1");
    }
    let dec = format!("{val:.10}");
    let trimmed = dec.trim_end_matches('0').trim_end_matches('.');
    if trimmed == "0" || trimmed == "-0" {
        return std::borrow::Cow::Owned(format!("{val:e}"));
    }
    let s = format!("{val}");
    if s.contains(['e', 'E']) {
        std::borrow::Cow::Owned(trimmed.to_string())
    } else {
        std::borrow::Cow::Owned(s)
    }
}

const ORIENTATION_BIAS_LEARNED_OBP_HEADER: &str = r#"##INFO=<ID=OBP,Number=1,Type=Float,Description="Posterior biological-origin probability under NetAsym 12-channel MAP EM orientation-bias model">"#;

fn write_orientation_bias_info_headers<W: Write>(
    w: &mut W,
    ob: crate::config::OrientationBiasConfig,
) -> io::Result<()> {
    if ob.is_learned() {
        writeln!(w, "{ORIENTATION_BIAS_LEARNED_OBP_HEADER}")?;
        if let Some(sob_hdr) = ORIENTATION_BIAS_INFO_HEADERS.get(1) {
            writeln!(w, "{sob_hdr}")?;
        }
    } else {
        for line in ORIENTATION_BIAS_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    Ok(())
}

fn write_orientation_bias_filter_header<W: Write>(
    w: &mut W,
    ob: crate::config::OrientationBiasConfig,
) -> io::Result<()> {
    if let crate::orientation::OrientationBiasMode::Learned { max_fdr } = ob.mode {
        let max_fdr_s = format_ob_header_threshold(
            max_fdr,
            crate::orientation::DEFAULT_LEARNED_MAX_FDR,
            "0.05",
        );
        return writeln!(
            w,
            "##FILTER=<ID=OrientationBias,Description=\"Sample-adaptive NetAsym 12-channel MAP EM read-pair orientation artifact (OBP < {max_fdr_s})\">"
        );
    }
    let max_af = format_ob_header_threshold(ob.max_af, 0.10, "0.10");
    let min_sob = format_ob_header_threshold(ob.min_sob, 0.80, "0.80");
    let max_obp = format_ob_header_threshold(ob.max_obp, 0.01, "0.01");
    writeln!(
        w,
        "##FILTER=<ID=OrientationBias,Description=\"F1R2/F2R1 read-pair orientation artifact (AF < {max_af}, SOB >= {min_sob}, OBP < {max_obp})\">"
    )
}

fn write_polymer_noise_filter_header<W: Write>(
    w: &mut W,
    nm: crate::noise::NoiseModelConfig,
) -> io::Result<()> {
    let max_errp = format_ob_header_threshold(nm.max_errp, 0.005, "0.005");
    writeln!(
        w,
        "##FILTER=<ID=PolymerNoise,Description=\"Repeat-unit polymer stutter artifact (ERRP >= {max_errp})\">"
    )
}

const SVTYPE_INFO_HEADER: &str =
    r#"##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type: INV DUP DEL INS FUS">"#;
const SVTYPE_INFO_HEADER_GRAPH: &str =
    r#"##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type: INV DUP DEL INS FUS BND">"#;
const GRAPH_BND_INFO_HEADERS: &[&str] = &[
    r#"##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of mate breakend">"#,
    r#"##INFO=<ID=EVENT,Number=1,Type=String,Description="ID of event associated to breakend">"#,
    r#"##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">"#,
    r#"##INFO=<ID=OFFTARGET_MATE,Number=0,Type=Flag,Description="Mate breakend lies outside target BED regions">"#,
];
const GRAPH_BND_FILTER_HEADERS: &[&str] = &[
    r#"##FILTER=<ID=AltHaplotype,Description="Breakend links primary contig to its own alternate/fix haplotype patch">"#,
    r#"##FILTER=<ID=AltContig,Description="Breakend partner maps to an untargeted alternate, decoy, unplaced, or HLA contig">"#,
];
const SVLEN_INFO_HEADER_LEGACY: &str =
    r#"##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="The length of SV in bp">"#;
const SVLEN_INFO_HEADER_INTEROP: &str =
    r#"##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="The length of SV in bp">"#;

const PAIRED_SV_SUPPORT_INFO_HEADERS: &[&str] = &[
    r#"##INFO=<ID=SPLITREAD,Number=1,Type=Integer,Description="No. of split reads supporting SV">"#,
    r#"##INFO=<ID=SPANPAIR,Number=1,Type=Integer,Description="No. of pairs supporting SV">"#,
];

const CANONICAL_SV_ALT_HEADERS: &[&str] = &[
    r#"##ALT=<ID=DEL,Description="Deletion">"#,
    r#"##ALT=<ID=DUP,Description="Duplication">"#,
    r#"##ALT=<ID=INV,Description="Inversion">"#,
];
const INS_SV_ALT_HEADER: &str = r#"##ALT=<ID=INS,Description="Insertion">"#;

const COMMON_FORMAT_PREFIX_4: &[&str] = &[
    r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"#,
    r#"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total Depth">"#,
    r#"##FORMAT=<ID=VD,Number=1,Type=Integer,Description="Variant Depth">"#,
    r#"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">"#,
];

pub(crate) fn print_vcf_header_with_contigs<W: Write>(
    w: &mut W,
    config: &Config,
    contigs: &[(String, Option<u64>)],
) -> io::Result<()> {
    let neutral = crate::orientation::LearnedOrientationPriors::neutral();
    let default_prior = config.has_learned_orientation_bias().then_some(&neutral);
    print_vcf_header_with_contigs_and_prior(w, config, contigs, default_prior)
}

pub(crate) fn print_vcf_header_with_contigs_and_prior<W: Write>(
    w: &mut W,
    config: &Config,
    contigs: &[(String, Option<u64>)],
    orientation_prior: Option<&crate::orientation::LearnedOrientationPriors>,
) -> io::Result<()> {
    const SINGLE_INFO_PREFIX_TAIL: &[&str] = &[
        r#"##INFO=<ID=BIAS,Number=1,Type=String,Description="Strand Bias Info">"#,
        r#"##INFO=<ID=REFBIAS,Number=1,Type=String,Description="Reference depth by strand">"#,
        r#"##INFO=<ID=VARBIAS,Number=1,Type=String,Description="Variant depth by strand">"#,
        r#"##INFO=<ID=PMEAN,Number=1,Type=Float,Description="The mean distance to the nearest 5 or 3 prime read end (whichever is closer) in all reads that support the variant call">"#,
        r#"##INFO=<ID=PSTD,Number=1,Type=Float,Description="Position STD in reads">"#,
        r#"##INFO=<ID=QUAL,Number=1,Type=Float,Description="Mean quality score in reads">"#,
        r#"##INFO=<ID=QSTD,Number=1,Type=Float,Description="Quality score STD in reads">"#,
        r#"##INFO=<ID=SBF,Number=1,Type=Float,Description="Strand Bias Fisher p-value">"#,
        r#"##INFO=<ID=ODDRATIO,Number=1,Type=Float,Description="Strand Bias Odds ratio">"#,
        r#"##INFO=<ID=MQ,Number=1,Type=Float,Description="Mean Mapping Quality">"#,
        r#"##INFO=<ID=SN,Number=1,Type=Float,Description="Signal to noise">"#,
        r#"##INFO=<ID=HIAF,Number=1,Type=Float,Description="Allele frequency using only high quality bases">"#,
        r#"##INFO=<ID=ADJAF,Number=1,Type=Float,Description="Adjusted AF for indels due to local realignment">"#,
        r#"##INFO=<ID=SHIFT3,Number=1,Type=Integer,Description="No. of bases to be shifted to 3 prime for deletions due to alternative alignment">"#,
        r#"##INFO=<ID=MSI,Number=1,Type=Float,Description="MicroSatellite. > 1 indicates MSI">"#,
        r#"##INFO=<ID=MSILEN,Number=1,Type=Float,Description="MicroSatellite unit length in bp">"#,
        r#"##INFO=<ID=NM,Number=1,Type=Float,Description="Mean mismatches in reads">"#,
        r#"##INFO=<ID=LSEQ,Number=1,Type=String,Description="5' flanking seq">"#,
        r#"##INFO=<ID=RSEQ,Number=1,Type=String,Description="3' flanking seq">"#,
    ];
    const SINGLE_INFO_SV_TAIL: &[&str] = &[
        r#"##INFO=<ID=HICNT,Number=1,Type=Integer,Description="High quality variant reads">"#,
        r#"##INFO=<ID=HICOV,Number=1,Type=Integer,Description="High quality total reads">"#,
        r#"##INFO=<ID=SPLITREAD,Number=1,Type=Integer,Description="No. of split reads supporting SV">"#,
        r#"##INFO=<ID=SPANPAIR,Number=1,Type=Integer,Description="No. of pairs supporting SV">"#,
    ];
    const SINGLE_FORMAT_TAIL: &[&str] = &[
        r#"##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">"#,
        r#"##FORMAT=<ID=RD,Number=2,Type=Integer,Description="Reference forward, reverse reads">"#,
        r#"##FORMAT=<ID=ALD,Number=2,Type=Integer,Description="Variant forward, reverse reads">"#,
    ];

    write_common_vcf_header_prefix(w, config, contigs, orientation_prior)?;
    for line in SINGLE_INFO_PREFIX_TAIL
        .iter()
        .chain(AMPLICON_INFO_HEADERS)
        .chain(SINGLE_INFO_SV_TAIL)
    {
        writeln!(w, "{line}")?;
    }
    writeln!(
        w,
        "{}",
        if config.sv_mode.is_graph_enabled() {
            SVTYPE_INFO_HEADER_GRAPH
        } else {
            SVTYPE_INFO_HEADER
        }
    )?;
    writeln!(
        w,
        "{}",
        if config.compat.sv_downstream_vcf_interop {
            SVLEN_INFO_HEADER_INTEROP
        } else {
            SVLEN_INFO_HEADER_LEGACY
        }
    )?;
    if config.sv_mode.is_graph_enabled() {
        for line in GRAPH_BND_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.sv_tandem_repeats.is_some()
        || config
            .sv_tracks
            .as_deref()
            .is_some_and(crate::sv_tracks::SvTracks::has_tandem_repeats)
    {
        writeln!(w, "{}", crate::sv_tracks::SV_TRF_INFO_HEADER)?;
    }
    if !config.sv_rmsk.is_empty()
        || config
            .sv_tracks
            .as_deref()
            .is_some_and(crate::sv_tracks::SvTracks::has_rmsk)
    {
        writeln!(w, "{}", crate::sv_tracks::SV_RMSK_INFO_HEADER)?;
    }
    writeln!(
        w,
        r#"##INFO=<ID=DUPRATE,Number=1,Type=Float,Description="Duplication rate in fraction">"#
    )?;
    if let Some(ob) = config.active_orientation_bias() {
        write_orientation_bias_info_headers(w, ob)?;
    }
    if config.effective_long_read_mode() {
        for line in HAPLOTYPE_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.hybrid_active() {
        write_hybrid_header_tag(w, config)?;
        for line in HYBRID_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.methylation {
        writeln!(w, "{DMETH_INFO_HEADER}")?;
    }
    if config.noise_model.is_some() {
        writeln!(w, "{ERRP_INFO_HEADER}")?;
    }
    if config.hotspot.is_some() {
        writeln!(w, "{HOTSPOT_INFO_HEADER}")?;
    }

    let mut s_q = crate::types::StackBuf::<64>::new();
    let mut s_mapq = crate::types::StackBuf::<64>::new();
    let mut s_p = crate::types::StackBuf::<64>::new();
    let mut s_sn = crate::types::StackBuf::<64>::new();
    let mut s_d = crate::types::StackBuf::<64>::new();
    let mut s_v = crate::types::StackBuf::<64>::new();
    let mut s_msi = crate::types::StackBuf::<64>::new();
    let mut s_c = crate::types::StackBuf::<64>::new();

    let qmean = header_float_label(config.vcf_qmean.as_ref(), "22.5", 22.5, &mut s_q);
    let map_qual_val = header_float_label(config.vcf_mapq.as_ref(), "10", 10.0, &mut s_mapq);
    let pmean_val = header_float_label(config.vcf_pmean.as_ref(), "8", 8.0, &mut s_p);
    let sn_val = header_float_label(config.vcf_sn.as_ref(), "1.5", 1.5, &mut s_sn);
    let total_depth = header_int_label(config.vcf_min_depth.as_ref(), "3", 3, &mut s_d);
    let var_depth = header_int_label(config.vcf_min_vd.as_ref(), "2", 2, &mut s_v);
    let opt_i = header_float_label(config.vcf_msi.as_ref(), "12", 12.0, &mut s_msi);
    let opt_c = header_int_label(config.vcf_cluster_dist.as_ref(), "0", 0, &mut s_c);

    write_common_vcf_filter_prefix(w, qmean, map_qual_val, pmean_val, sn_val)?;
    write_common_vcf_depth_af_filters(w, config, total_depth, var_depth, false)?;
    writeln!(w, "##FILTER=<ID=MSI{},Description=\"Variant in MSI region with {} non-monomer MSI or 13 monomer MSI\">", opt_i, opt_i)?;
    if !config.effective_long_read_mode() || config.vcf_max_nm.is_some() {
        let mut s_nm = crate::types::StackBuf::<64>::new();
        let opt_m = header_float_label(config.vcf_max_nm.as_ref(), "5.25", 5.25, &mut s_nm);
        writeln!(w, "##FILTER=<ID=NM{},Description=\"Mean mismatches in reads >= {}, thus likely false positive\">", opt_m, opt_m)?;
    }
    writeln!(w, "##FILTER=<ID=InGap,Description=\"The variant is in the deletion gap, thus likely false positive\">")?;
    writeln!(
        w,
        "##FILTER=<ID=InIns,Description=\"The variant is adjacent to an insertion variant\">"
    )?;
    writeln!(
        w,
        "##FILTER=<ID=Cluster{}bp,Description=\"Two variants are within {} bp\">",
        opt_c, opt_c
    )?;
    writeln!(
        w,
        "##FILTER=<ID=LongMSI,Description=\"The somatic variant is flanked by long A/T (>=14)\">"
    )?;
    writeln!(w, "{AMPLICON_FILTER_HEADER}")?;
    if let Some(ob) = config.active_orientation_bias() {
        if ob.filter_enabled() {
            write_orientation_bias_filter_header(w, ob)?;
        }
    }
    if config.effective_long_read_mode() {
        writeln!(w, "{HAP_BIAS_FILTER_HEADER}")?;
    }
    if config.hybrid_active() {
        for line in HYBRID_FILTER_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if let Some(nm) = config.noise_model {
        if !nm.annotate_only {
            write_polymer_noise_filter_header(w, nm)?;
        }
    }
    if config.sv_mode.is_graph_enabled() {
        for line in GRAPH_BND_FILTER_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.sv_blacklist.is_some()
        || config
            .sv_tracks
            .as_deref()
            .is_some_and(crate::sv_tracks::SvTracks::has_blacklist)
    {
        writeln!(w, "{}", crate::sv_tracks::SV_BLACKLIST_FILTER_HEADER)?;
    }
    if config.pre_vcf_drop_enabled() {
        writeln!(w, "{}", crate::pre_vcf_audit::PRE_VCF_DROP_FILTER_HEADER)?;
    }

    for line in COMMON_FORMAT_PREFIX_4.iter().chain(SINGLE_FORMAT_TAIL) {
        writeln!(w, "{line}")?;
    }
    if config.active_orientation_bias().is_some() {
        for line in ORIENTATION_BIAS_FORMAT_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.methylation {
        writeln!(w, "{METH_FORMAT_HEADER}")?;
    }
    if config.effective_long_read_mode() {
        writeln!(w, "{PS_FORMAT_HEADER}")?;
    }
    if config.compat.canonical_sv_vcf_anchoring || config.compat.sv_downstream_vcf_interop {
        for line in CANONICAL_SV_ALT_HEADERS {
            writeln!(w, "{line}")?;
        }
        if config.compat.sv_downstream_vcf_interop {
            writeln!(w, "{INS_SV_ALT_HEADER}")?;
        }
    }

    // Ports var2vcf_valid.pl:44, 116 — `#CHROM` prints `$sample` (preserving ASCII spaces),
    // while `INFO/SAMPLE` uses `$sample_nowhitespace`; replace non-space Unicode whitespace
    // (`\u{0085}`, `\u{2028}`, `\u{2029}`, etc.) with `'_'` so line separators cannot split `#CHROM`.
    let sample_hdr = config
        .sample
        .replace(|c: char| c != ' ' && c.is_whitespace(), "_");
    writeln!(
        w,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}",
        sample_hdr
    )?;

    Ok(())
}

/// Ports var2vcf_valid.pl:141 / var2vcf_paired.pl:136 — `next unless ($ref)`:
/// a .var row whose REF-allele cell is falsy in Perl (empty, or the literal
/// "0") is skipped and never becomes a VCF record. Reachable via the -p pileup
/// null records (SimplePostProcessModule.java:73-82), which print empty
/// ref/allele cells to the .var table.
pub fn perl_row_skipped(ref_allele: &str) -> bool {
    ref_allele.is_empty() || ref_allele == "0"
}

#[derive(Clone, Copy)]
enum FilterTag<'a> {
    Text(&'a str),
}

struct VcfFloatTagScratch {
    slots: [crate::types::StackBuf<80>; 8],
    int_slots: [crate::types::StackBuf<80>; 3],
}

impl VcfFloatTagScratch {
    #[inline]
    fn new() -> Self {
        Self {
            slots: std::array::from_fn(|_| crate::types::StackBuf::<80>::new()),
            int_slots: std::array::from_fn(|_| crate::types::StackBuf::<80>::new()),
        }
    }
}

#[inline]
fn format_float_filter_tag<'a>(
    slot: &'a mut crate::types::StackBuf<80>,
    prefix: &str,
    thr: &crate::config::VcfThreshold<f64>,
    fallback: f64,
) -> FilterTag<'a> {
    *slot = crate::types::StackBuf::<80>::new();
    let _ = slot.write_str(prefix);
    write_vcf_threshold_label(slot, thr, fallback);
    FilterTag::Text(slot.as_str())
}

#[inline]
fn format_resolved_af_filter_tag<'a>(
    slot: &'a mut crate::types::StackBuf<80>,
    af_thr: ResolvedAfThreshold<'_>,
) -> FilterTag<'a> {
    *slot = crate::types::StackBuf::<80>::new();
    let _ = slot.write_str("f");
    write_float_threshold_label_raw(slot, af_thr.value, af_thr.raw, af_thr.fallback);
    FilterTag::Text(slot.as_str())
}

#[inline]
fn format_int_threshold_filter_tag<'a>(
    slot: &'a mut crate::types::StackBuf<80>,
    prefix: &str,
    thr: &crate::config::VcfThreshold<i32>,
    fallback: i32,
    suffix: &str,
) -> FilterTag<'a> {
    *slot = crate::types::StackBuf::<80>::new();
    let _ = slot.write_str(prefix);
    write_vcf_int_threshold_label(slot, thr, fallback);
    let _ = slot.write_str(suffix);
    FilterTag::Text(slot.as_str())
}

const STACK_FILTER_LIST_CAP: usize = 32;
const _: () = assert!(STACK_FILTER_LIST_CAP >= 24);

struct StackFilterList<'a> {
    tags: [FilterTag<'a>; STACK_FILTER_LIST_CAP],
    len: usize,
    overflow: Vec<FilterTag<'a>>,
}

impl<'a> StackFilterList<'a> {
    #[inline]
    const fn new() -> Self {
        Self {
            tags: [FilterTag::Text(""); STACK_FILTER_LIST_CAP],
            len: 0,
            overflow: Vec::new(),
        }
    }

    #[inline]
    fn push(&mut self, tag: FilterTag<'a>) {
        if let Some(slot) = self.tags.get_mut(self.len) {
            *slot = tag;
            self.len += 1;
        } else {
            self.overflow.push(tag);
        }
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.len == 0 && self.overflow.is_empty()
    }

    #[inline]
    fn retain(&mut self, mut pred: impl FnMut(&FilterTag<'a>) -> bool) {
        let mut write = 0usize;
        for read in 0..self.len {
            if let Some(&tag) = self.tags.get(read) {
                if pred(&tag) {
                    if let Some(dst) = self.tags.get_mut(write) {
                        *dst = tag;
                    }
                    write += 1;
                }
            }
        }
        self.len = write;
        self.overflow.retain(pred);
    }

    #[inline]
    fn write_vcf_filter_field(&self, buf: &mut String) {
        if self.is_empty() {
            buf.push_str("PASS");
            return;
        }
        let mut wrote = false;
        for tag in self.tags.get(..self.len).unwrap_or(&[]) {
            if wrote {
                buf.push(';');
            }
            let FilterTag::Text(s) = *tag;
            buf.push_str(s);
            wrote = true;
        }
        for tag in &self.overflow {
            if wrote {
                buf.push(';');
            }
            let FilterTag::Text(s) = *tag;
            buf.push_str(s);
            wrote = true;
        }
    }

    fn to_vec_strings(&self) -> Vec<String> {
        let mut out = Vec::with_capacity(self.len.saturating_add(self.overflow.len()));
        for tag in self
            .tags
            .get(..self.len)
            .unwrap_or(&[])
            .iter()
            .chain(self.overflow.iter())
        {
            let FilterTag::Text(s) = *tag;
            out.push(s.to_string());
        }
        out
    }
}

/// Extract `<INV{len}>` or `<INS{len}>` / `+{len}` from `Variant.genotype` (`"{genotype1}/{genotype2}"`).
#[inline]
fn parse_genotype_inv_len_str(genotype: &str) -> Option<i64> {
    let candidate = genotype.rsplit_once('/').map_or(genotype, |(_, g2)| g2);
    if let Some(rest) = candidate
        .strip_prefix("<INV")
        .or_else(|| candidate.strip_prefix("<inv"))
        .or_else(|| candidate.strip_prefix("<INS"))
        .or_else(|| candidate.strip_prefix("<ins"))
    {
        if let Some(digits) = rest.strip_suffix('>') {
            if !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()) {
                return digits.parse::<i64>().ok();
            }
        }
    } else if let Some(digits) = candidate.strip_prefix('+') {
        if !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()) {
            return digits.parse::<i64>().ok();
        }
    }
    None
}

/// Extract symbolic SV token `DEL` / `DUP` / `INV` / `INS` from `<TYPE>` (excluding `<R,R>`).
#[inline]
fn symbolic_sv_type_token(alt: &str) -> Option<&str> {
    let inner = alt.strip_prefix('<')?.strip_suffix('>')?;
    if inner.is_empty() || inner == "R,R" {
        return None;
    }
    inner
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
        .then_some(inner)
}

/// Returns `true` when `alt` is a valid VCFv4.2/v4.3 breakend (`BND`) bracket replacement
/// allele (`t[chr:pos[`, `]chr:pos]t`, `t]chr:pos]`, or `[chr:pos[t`) with a non-empty DNA
/// flank `t` (`A`/`C`/`G`/`T`/`N`, case-insensitive), a non-empty valid contig name `chr`,
/// and a positive 1-based integer coordinate `pos` (`>= 1`).
#[inline]
pub(crate) fn is_bnd_alt(alt: &str) -> bool {
    let (t, p) = match (
        alt.starts_with('['),
        alt.ends_with('['),
        alt.starts_with(']'),
        alt.ends_with(']'),
    ) {
        (true, false, false, false) => {
            let Some(rest) = alt.strip_prefix('[') else {
                return false;
            };
            let Some((p, t)) = rest.split_once('[') else {
                return false;
            };
            (t, p)
        }
        (false, true, false, false) => {
            let Some(rest) = alt.strip_suffix('[') else {
                return false;
            };
            let Some((t, p)) = rest.split_once('[') else {
                return false;
            };
            (t, p)
        }
        (false, false, true, false) => {
            let Some(rest) = alt.strip_prefix(']') else {
                return false;
            };
            let Some((p, t)) = rest.split_once(']') else {
                return false;
            };
            (t, p)
        }
        (false, false, false, true) => {
            let Some(rest) = alt.strip_suffix(']') else {
                return false;
            };
            let Some((t, p)) = rest.split_once(']') else {
                return false;
            };
            (t, p)
        }
        _ => return false,
    };

    if t.is_empty()
        || !t.bytes().all(|b| {
            matches!(
                b,
                b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n'
            )
        })
    {
        return false;
    }
    let Some((chr, pos_str)) = p.rsplit_once(':') else {
        return false;
    };
    if !crate::reference::is_valid_contig_name_bytes(chr.as_bytes())
        || matches!(chr.as_bytes().first(), Some(b'*' | b'='))
        || chr.bytes().any(|b| matches!(b, b';' | b'[' | b']' | b'<'))
    {
        return false;
    }
    !pos_str.is_empty()
        && !pos_str.starts_with('0')
        && pos_str.bytes().all(|b| b.is_ascii_digit())
        && pos_str.parse::<u64>().is_ok_and(|pos| pos > 0)
}

/// Signed/canonical `SVLEN` under `CompatProfile::canonical_sv_vcf_anchoring`
/// (`clintval/vartovcf#107`, `clintval/vartovcf#192`, `AstraZeneca-NGS/VarDictJava#398`, VCFv4.2 §5.4):
/// - `<DEL>` with `end_pos > start_pos`: negative `-(end_pos - start_pos)`.
/// - `<INV>`: omits `var2vcf_valid.pl`'s `+1` when `start_pos` was shifted (`end_pos - start_pos == inv_len`),
///   preserving `inv_len` when unshifted at `POS = 1` or unloaded/`'N'` `bp - 1`.
/// - `<INS>`: positive `ins_len` (`end_pos == start_pos && svlen > 0`).
/// - `<DUP>` / other symbolic SVs: `end_pos - start_pos`.
#[inline]
fn compute_canonical_svlen(
    start_pos: i32,
    end_pos: i32,
    var_allele: &str,
    inv_len_hint: Option<i64>,
) -> i64 {
    let span = i64::from(end_pos) - i64::from(start_pos);
    if var_allele == "<DEL>" {
        if end_pos > start_pos {
            -span
        } else {
            span
        }
    } else if var_allele == "<INS>" {
        match inv_len_hint {
            Some(ins_len) if ins_len > 0 => ins_len,
            _ if span > 0 => span,
            _ => 1,
        }
    } else if var_allele.contains("INV") {
        match inv_len_hint {
            Some(inv_len) if span + 1 == inv_len => inv_len,
            Some(_) => span,
            None if start_pos == 1 && end_pos >= start_pos => span + 1,
            None => span,
        }
    } else {
        span
    }
}

/// Parse `(splitreads, spanpairs)` from the non-amplicon `.var` SV string
/// (`var2vcf_valid.pl:198`: `($splitreads, $spanpairs, $cluster) = (split(/-/, $tamp)) if (defined($tamp) && $tamp =~ /-/)`).
#[inline]
pub(crate) fn parse_sv_counts(sv: &str) -> (i32, i32) {
    if !sv.contains('-') {
        return (0, 0);
    }
    let mut parts = sv.split('-');
    let splitreads = parts
        .next()
        .and_then(|p| p.parse::<i32>().ok())
        .unwrap_or(0);
    let spanpairs = parts
        .next()
        .and_then(|p| p.parse::<i32>().ok())
        .unwrap_or(0);
    (splitreads, spanpairs)
}

#[inline]
fn sv_dropped_by_splitreads(
    variant: &Variant,
    config: &Config,
    amp: Option<(i32, i32, i32, bool)>,
) -> bool {
    if amp.is_some() || !variant.var_allele.contains('<') {
        return false;
    }
    let (splitreads, spanpairs) = parse_sv_counts(&variant.sv);
    let explicit = config.vcf_min_splitreads_explicit || config.vcf_min_splitreads != 1;
    if config.compat.preserve_discordant_svs && !explicit {
        splitreads < 1 && spanpairs < 1
    } else {
        splitreads < config.vcf_min_splitreads
    }
}

struct ValidThresholds<'a> {
    min_depth: i32,
    min_vd: i32,
    af_thr: ResolvedAfThreshold<'a>,
    freq: f64,
    pmean: f64,
    qmean: f64,
    mapq: f64,
    sn: f64,
    max_nm: Option<f64>,
    msi: f64,
    gt_freq: f64,
    opt_c: i32,
}

impl<'a> ValidThresholds<'a> {
    #[inline]
    fn from_config(config: &'a Config) -> Self {
        let af_thr = ResolvedAfThreshold::from_config(config, false);
        Self {
            min_depth: config
                .vcf_min_depth
                .as_ref()
                .map_or(3, |t| sanitize_nonneg_i32(t.value, 3)),
            min_vd: config
                .vcf_min_vd
                .as_ref()
                .map_or(2, |t| sanitize_nonneg_i32(t.value, 2)),
            af_thr,
            freq: af_thr.value,
            pmean: config
                .vcf_pmean
                .as_ref()
                .map_or(8.0, |t| sanitize_nonneg_f64(t.value, 8.0)),
            qmean: config
                .vcf_qmean
                .as_ref()
                .map_or(22.5, |t| sanitize_nonneg_f64(t.value, 22.5)),
            mapq: config
                .vcf_mapq
                .as_ref()
                .map_or(10.0, |t| sanitize_nonneg_f64(t.value, 10.0)),
            sn: config
                .vcf_sn
                .as_ref()
                .map_or(1.5, |t| sanitize_nonneg_f64(t.value, 1.5)),
            max_nm: match config.vcf_max_nm.as_ref() {
                Some(t) => Some(sanitize_nonneg_f64(t.value, 5.25)),
                None if config.effective_long_read_mode() => None,
                None => Some(5.25),
            },
            msi: config
                .vcf_msi
                .as_ref()
                .map_or(12.0, |t| sanitize_nonneg_f64(t.value, 12.0)),
            gt_freq: effective_gt_freq(config),
            opt_c: effective_vcf_cluster_dist(config),
        }
    }
}

/// Monomer homopolymer repeat-unit count window (`8.0..=12.0`) targeted by `Switch 46` `MSI12` stutter filtering.
const STUTTER_MONOMER_MSI_RANGE: std::ops::RangeInclusive<f64> = 8.0..=12.0;
/// Maximum rounded allele frequency (`< 0.01`) for non-duplex monomer stutter filtering (`Switch 46`).
const STUTTER_MONOMER_MAX_AF: f64 = 0.01;

#[inline]
#[allow(clippy::too_many_arguments)]
fn sw46_monomer_stutter_msi12(
    config: &Config,
    msint: i32,
    msi_rounded: f64,
    af_rounded: f64,
    ref_allele: &str,
    var_allele: &str,
    duplex_cnt: u32,
    is_hotspot_active: bool,
) -> bool {
    if is_hotspot_active {
        return false;
    }
    let ref_len = ref_allele.len();
    let var_len = var_allele.len();
    config.compat.spliced_overhang_and_homopolymer_filter
        && msint == 1
        && STUTTER_MONOMER_MSI_RANGE.contains(&msi_rounded)
        && af_rounded < STUTTER_MONOMER_MAX_AF
        && duplex_cnt == 0
        && ref_len.abs_diff(var_len) == 1
        && ref_len.min(var_len) == 1
        && (var_allele.starts_with(ref_allele) || ref_allele.starts_with(var_allele))
}

#[inline]
fn has_non_fisher_valid_filter(
    variant: &Variant,
    config: &Config,
    thr: &ValidThresholds<'_>,
    amp: Option<(i32, i32, i32, bool)>,
) -> bool {
    let mut unused_nm = None;
    has_non_fisher_valid_filter_with_nm(variant, config, thr, amp, &mut unused_nm)
}

#[inline]
fn compute_hi_check(hicnt: i32, hiaf: f64, af: f64, bounded_by_af: bool) -> bool {
    if bounded_by_af {
        if hicnt <= 0 || !hiaf.is_finite() || !af.is_finite() {
            return false;
        }
        (f64::from(hicnt) * hiaf.min(af).max(0.0)) >= 0.5
    } else {
        (f64::from(hicnt) * hiaf) >= 0.5
    }
}

fn has_non_fisher_valid_filter_with_nm(
    variant: &Variant,
    config: &Config,
    thr: &ValidThresholds<'_>,
    amp: Option<(i32, i32, i32, bool)>,
    cached_nm: &mut Option<crate::noise::PolymerNoiseMetrics>,
) -> bool {
    let exact_tie = config.compat.exact_binary_half_even;
    let dp = variant.total_pos_cov;
    let hicnt = variant.hicnt;
    let af = crate::types::round_half_even_compat(variant.frequency, 4, exact_tie);
    let pmean = crate::types::round_half_even_compat(variant.mean_position, 1, exact_tie);
    let qmean = crate::types::round_half_even_compat(variant.mean_quality, 1, exact_tie);
    let mapq = crate::types::round_half_even_compat(variant.mean_mapping_quality, 1, exact_tie);
    let nm = crate::types::round_half_even_compat(variant.nm, 1, exact_tie).max(0.0);
    let hiaf = crate::types::round_half_even_compat(variant.hi_freq, 4, exact_tie);
    let sn = crate::types::round_half_even_compat(variant.hq_lq_ratio, 3, exact_tie);
    let msi = crate::types::round_half_even_compat(variant.msi, 3, exact_tie);
    let hi_check = compute_hi_check(hicnt, hiaf, af, config.compat.hi_check_bounded_by_af);

    let hs_opt = config.hotspot.as_ref().filter(|_| variant.is_hotspot);
    let eff_min_vd = match hs_opt {
        Some(hs) => hs.effective_min_vd(variant.duplex_cnt).min(thr.min_vd),
        None => thr.min_vd,
    };
    let eff_freq = match hs_opt {
        Some(hs) => hs.min_af.min(thr.freq),
        None => thr.freq,
    };
    let hs_exempt_pstd = hs_opt.is_some() && variant.pos_coverage == 1 && eff_min_vd == 1;
    let arb = if config.hybrid_active()
        && variant.var_allele != "."
        && !variant.ref_allele.eq_ignore_ascii_case(&variant.var_allele)
    {
        match (config.hybrid_plan.as_deref(), variant.plat_stats.as_deref()) {
            (Some(plan), Some(stats)) if plan.active => crate::hybrid::evaluate_hybrid_arbitration(
                plan,
                stats,
                &variant.ref_allele,
                &variant.var_allele,
                msi,
                variant.msint,
                variant.own_msi,
                af,
                eff_freq,
                thr.mapq,
                thr.gt_freq,
                hs_opt.is_some(),
                config,
            ),
            _ => crate::hybrid::HybridArbitrationResult::default(),
        }
    } else {
        crate::hybrid::HybridArbitrationResult::default()
    };
    let eff_af = arb.effective_af_override.unwrap_or(af);
    let eff_mapq = arb.effective_mapq_override.unwrap_or(mapq);

    if (dp < thr.min_depth || (hicnt < eff_min_vd && !arb.rna_corroborates_vd)) && !hi_check {
        return true;
    }
    if eff_af < eff_freq
        || pmean < thr.pmean
        || (config.vcf_pstd_filter
            && !variant.pstd
            && !hs_exempt_pstd
            && !arb.suppress_pstd_filter
            && amp.is_none()
            && eff_af < 0.35)
        || qmean < thr.qmean
        || (eff_mapq < thr.mapq && eff_af < 0.8)
        || sn < thr.sn
        || (!arb.suppress_nm_filter && thr.max_nm.is_some_and(|max_nm| nm > max_nm))
    {
        return true;
    }
    if arb.filter_platform_discordance || arb.filter_rna_only {
        return true;
    }

    let len_diff = variant.ref_allele.len().abs_diff(variant.var_allele.len());
    if usize::try_from(variant.msint).ok() == Some(len_diff) {
        let long_msi_c1 = hiaf <= 0.275
            && msi >= 13.0
            && (!config.compat.insertion_hicov_and_local_amp_dp || variant.msint == 1);
        let sw46_msi12 = sw46_monomer_stutter_msi12(
            config,
            variant.msint,
            msi,
            af,
            &variant.ref_allele,
            &variant.var_allele,
            variant.duplex_cnt,
            hs_opt.is_some(),
        );
        if (msi > thr.msi && variant.msint > 1 && af < 0.2)
            || (msi >= 13.0 && variant.msint == 1 && af <= 0.275)
            || sw46_msi12
            || long_msi_c1
            || (hiaf <= 0.2 && msi >= 8.0 && variant.msint > 1)
        {
            return true;
        }
    }
    if orientation_bias_fires(variant, config) {
        return true;
    }
    let alt_is_dot = single_alt_is_dot(variant, config);
    if !arb.exempt_hap_bias && hap_bias_fires(variant, variant.msi, config, alt_is_dot) {
        return true;
    }
    if !arb.exempt_polymer_noise && config.noise_model.is_some_and(|nm| !nm.annotate_only) {
        let nm_metrics = crate::noise::evaluate_polymer_noise(variant, config, alt_is_dot);
        *cached_nm = Some(nm_metrics);
        if nm_metrics.fires {
            return true;
        }
    }
    false
}

#[inline]
fn hap_bias_fires(variant: &Variant, msi_raw: f64, config: &Config, alt_is_dot: bool) -> bool {
    let (min_rh, max_af, max_hp_af) = match config.preset {
        Some(crate::config::WorkflowPreset::Hifi) => (3i32, 0.35f64, 0.40f64),
        Some(crate::config::WorkflowPreset::Ont) => (5i32, 0.30f64, 0.30f64),
        _ => return false,
    };
    if alt_is_dot
        || variant.var_allele == "."
        || symbolic_sv_type_token(&variant.var_allele).is_some()
        || variant.var_type == "SNV"
        || variant.var_type.is_empty()
    {
        return false;
    }
    let exact_tie = config.compat.exact_binary_half_even;
    let ah1 = variant.alt_hp1.max(0);
    let ah2 = variant.alt_hp2.max(0);
    let rh1 = variant.ref_hp1.max(0);
    let rh2 = variant.ref_hp2.max(0);
    let af = crate::types::round_half_even_compat(variant.frequency, 4, exact_tie);
    let msi = crate::types::round_half_even_compat(msi_raw, 3, exact_tie);
    variant.dom_ps >= 0.85
        && ah1 >= 2
        && ah2 >= 2
        && rh1 >= min_rh
        && rh2 >= min_rh
        && af < max_af
        && msi >= 5.0
        && (f64::from(ah1) / f64::from(ah1.saturating_add(rh1))) < max_hp_af
        && (f64::from(ah2) / f64::from(ah2.saturating_add(rh2))) < max_hp_af
}

#[inline]
fn resolve_long_read_gt_and_ps(
    variant: &Variant,
    base_gt: &'static str,
    alt: &str,
    alt_is_dot: bool,
    config: &Config,
) -> (&'static str, Option<u32>) {
    let sr_hom_lock = base_gt == "1/1"
        && config.hybrid_active()
        && variant.plat_stats.as_deref().is_some_and(|st| {
            st.sr_dp() >= 15
                && st.sr_mean_site_mq() >= 20.0
                && 1.0 - st.sr_vaf() < effective_gt_freq(config)
        });
    if config.effective_long_read_mode()
        && config.vcf_gt_freq.is_none()
        && !alt_is_dot
        && alt != "."
        && base_gt != "0/0"
        && symbolic_sv_type_token(alt).is_none()
        && variant.dom_ps >= 0.85
    {
        let ah1 = variant.alt_hp1.max(0);
        let ah2 = variant.alt_hp2.max(0);
        let rh1 = variant.ref_hp1.max(0);
        let rh2 = variant.ref_hp2.max(0);
        let phased_dp = ah1
            .saturating_add(ah2)
            .saturating_add(rh1)
            .saturating_add(rh2);
        if phased_dp >= 8 {
            let af = crate::types::round_half_even_compat(
                variant.frequency,
                4,
                config.compat.exact_binary_half_even,
            );
            let ps = (variant.hps > 0).then_some(variant.hps);
            if sr_hom_lock {
                return (if ps.is_some() { "1|1" } else { "1/1" }, ps);
            }
            if ah1 >= 3
                && ah2 >= 3
                && ah1 >= rh1.saturating_mul(2)
                && ah2 >= rh2.saturating_mul(2)
                && af >= 0.55
            {
                return (if ps.is_some() { "1|1" } else { "1/1" }, ps);
            } else if ah1 >= 3 && ah2 <= 1 && rh2 >= 3 {
                return (if ps.is_some() { "1|0" } else { "0/1" }, ps);
            } else if ah2 >= 3 && ah1 <= 1 && rh1 >= 3 {
                return (if ps.is_some() { "0|1" } else { "0/1" }, ps);
            }
        }
    }
    (base_gt, None)
}

#[inline]
fn push_sample_ps_field(buf: &mut String, ps: Option<u32>) {
    buf.push(':');
    if let Some(hps) = ps {
        crate::util::push_i64(buf, i64::from(hps));
    } else {
        buf.push('.');
    }
}

#[inline]
fn push_haplotype_info(buf: &mut String, v: &Variant) {
    let ah1 = v.alt_hp1.max(0);
    let ah2 = v.alt_hp2.max(0);
    let rh1 = v.ref_hp1.max(0);
    let rh2 = v.ref_hp2.max(0);
    if ah1 > 0 || ah2 > 0 || rh1 > 0 || rh2 > 0 {
        buf.push_str(";HAP=");
        crate::util::push_i32(buf, ah1);
        buf.push(',');
        crate::util::push_i32(buf, ah2);
    }
    if v.hps > 0 {
        buf.push_str(";HPS=");
        let _ = write!(buf, "{}", v.hps);
    }
}

#[inline]
fn mean_meth_fraction(sum: u64, cnt: u64) -> Option<f64> {
    if cnt == 0 {
        None
    } else {
        Some(((sum as f64) / ((cnt as f64) * 256.0)).clamp(0.0, 1.0))
    }
}

#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "passes scalar REF/ALT cis-CpG sums and counts without intermediate tuple allocation"
)]
fn push_dmeth_info(
    buf: &mut String,
    ref_sum: u64,
    ref_cnt: u64,
    ref_reads_pos: bool,
    alt_sum: u64,
    alt_cnt: u64,
    alt_reads_pos: bool,
    exact_tie: bool,
) {
    if !ref_reads_pos || !alt_reads_pos {
        return;
    }
    let (Some(ref_f), Some(alt_f)) = (
        mean_meth_fraction(ref_sum, ref_cnt),
        mean_meth_fraction(alt_sum, alt_cnt),
    ) else {
        return;
    };
    let mut dmeth = crate::types::round_half_even_compat(alt_f - ref_f, 4, exact_tie);
    if dmeth == 0.0 {
        dmeth = 0.0;
    }
    buf.push_str(";DMETH=");
    push_stripped_compat(buf, dmeth, 4, exact_tie);
}

#[inline]
fn push_sample_meth_field(buf: &mut String, v: &Variant, emit_vd_ad: bool, exact_tie: bool) {
    buf.push(':');
    let rd = i64::from(v.ref_fwd_cov) + i64::from(v.ref_rev_cov);
    match (rd > 0)
        .then(|| mean_meth_fraction(v.ref_meth_sum, v.ref_meth_cnt))
        .flatten()
    {
        Some(rf) => {
            let r = crate::types::round_half_even_compat(rf, 4, exact_tie);
            push_stripped_compat(buf, if r == 0.0 { 0.0 } else { r }, 4, exact_tie);
        }
        None => buf.push('.'),
    }
    if emit_vd_ad {
        buf.push(',');
        match (v.pos_coverage > 0)
            .then(|| mean_meth_fraction(v.alt_meth_sum, v.alt_meth_cnt))
            .flatten()
        {
            Some(af) => {
                let r = crate::types::round_half_even_compat(af, 4, exact_tie);
                push_stripped_compat(buf, if r == 0.0 { 0.0 } else { r }, 4, exact_tie);
            }
            None => buf.push('.'),
        }
    }
}

#[derive(Clone, Copy)]
struct OrientationBiasMetrics {
    sob_r: f64,
    obp_r: f64,
    fires: bool,
}

#[inline]
fn fisher_two_tailed_p(ref_f1r2: u32, ref_f2r1: u32, alt_f1r2: u32, alt_f2r1: u32) -> f64 {
    let rf1 = i32::try_from(ref_f1r2).unwrap_or(i32::MAX);
    let rf2 = i32::try_from(ref_f2r1).unwrap_or(i32::MAX);
    let af1 = i32::try_from(alt_f1r2).unwrap_or(i32::MAX);
    let af2 = i32::try_from(alt_f2r1).unwrap_or(i32::MAX);
    crate::stats::FisherExact::new(rf1, rf2, af1, af2).get_p_value()
}

#[inline]
fn single_alt_is_dot(v: &Variant, config: &Config) -> bool {
    let dot_alt_compat = config.compat.strict_vcf_ad_number_r
        || config.compat.omit_nonsv_vcf_end
        || config.compat.canonical_vcf_gt;
    v.ref_allele == v.var_allele || (dot_alt_compat && v.var_allele == ".")
}

/// Minimum ALT read-pair support in the minor orientation (`min(af1, af2)`) required to
/// consider a curated `--hotspot` call for non-extreme `OrientationBias` exemption
/// (Issue #233; rejects unilateral FFPE/deamination artifacts such as `0/5` or `1/N`).
const HOTSPOT_OB_MIN_MINOR_ORIENT: u32 = 2;

/// Strict upper bound on 4dp-rounded `SOB = |af1 - af2| / (af1 + af2)` for `--hotspot`
/// `OrientationBias` exemption (`sob_r < 0.80`; extreme `SOB >= 0.80` artifacts remain filtered).
const HOTSPOT_OB_MAX_SOB: f64 = 0.80;

/// Exact rational strict upper bound `7 / 2` (`3.5`) on the reference-normalized symmetric
/// orientation odds ratio `max((af1 / rf1) / (af2 / rf2), (af2 / rf2) / (af1 / rf1))` for
/// `--hotspot` `OrientationBias` exemption (`a.max(b) * 2 < a.min(b) * 7`, avoiding IEEE-754
/// triple-division drift at exact `OR == 3.5`; preserves true hotspots such as `C07-D1`
/// *PIK3CA* E545K `OR=2.75` while keeping ref-skewed FPs such as `C06-D2` `OR=3.80`/`7.10`
/// filtered as `OrientationBias`).
const HOTSPOT_OB_MAX_SYM_OR_NUM: u128 = 7;
const HOTSPOT_OB_MAX_SYM_OR_DEN: u128 = 2;

/// Clamp signed ref/alt orientation counts to non-negative `u32` and compute 4dp-rounded `SOB`
/// (returning `None` when total alt orientation support is zero).
#[inline]
fn clamped_ob_counts_and_sob(
    v: &Variant,
    exact_binary_half_even: bool,
) -> Option<(u32, u32, u32, u32, f64)> {
    let rf1 = u32::try_from(v.ref_f1r2.max(0)).unwrap_or(0);
    let rf2 = u32::try_from(v.ref_f2r1.max(0)).unwrap_or(0);
    let af1 = u32::try_from(v.f1r2.max(0)).unwrap_or(0);
    let af2 = u32::try_from(v.f2r1.max(0)).unwrap_or(0);
    let alt_tot = u64::from(af1) + u64::from(af2);
    if alt_tot == 0 {
        return None;
    }
    let sob_raw = (af1.abs_diff(af2) as f64) / (alt_tot as f64);
    let sob_r = crate::types::round_half_even_compat(sob_raw, 4, exact_binary_half_even);
    Some((rf1, rf2, af1, af2, sob_r))
}

/// Core `--hotspot` `OrientationBias` exemption check given a precomputed 4dp-rounded `sob_r`.
#[inline]
fn hotspot_exempt_from_orientation_bias_with_sob(
    active_hotspot: bool,
    rf1: u32,
    rf2: u32,
    af1: u32,
    af2: u32,
    sob_r: f64,
) -> bool {
    if !active_hotspot || af1.min(af2) < HOTSPOT_OB_MIN_MINOR_ORIENT || rf1 == 0 || rf2 == 0 {
        return false;
    }
    if sob_r.partial_cmp(&HOTSPOT_OB_MAX_SOB) != Some(std::cmp::Ordering::Less) {
        return false;
    }
    let a = u128::from(af1) * u128::from(rf2);
    let b = u128::from(af2) * u128::from(rf1);
    a.max(b).saturating_mul(HOTSPOT_OB_MAX_SYM_OR_DEN)
        < a.min(b).saturating_mul(HOTSPOT_OB_MAX_SYM_OR_NUM)
}

/// Returns `true` when an active curated `--hotspot` call exhibits only moderate,
/// bilateral, reference-normalized orientation skew and should be exempted from
/// `FILTER=OrientationBias` while still emitting `INFO/OBP`, `INFO/SOB`, and `FORMAT/F1R2,F2R1`.
#[inline]
fn hotspot_exempt_from_orientation_bias(
    active_hotspot: bool,
    rf1: u32,
    rf2: u32,
    af1: u32,
    af2: u32,
    exact_binary_half_even: bool,
) -> bool {
    if !active_hotspot || af1.min(af2) < HOTSPOT_OB_MIN_MINOR_ORIENT || rf1 == 0 || rf2 == 0 {
        return false;
    }
    let alt_tot = u64::from(af1) + u64::from(af2);
    let sob_r = crate::types::round_half_even_compat(
        (af1.abs_diff(af2) as f64) / (alt_tot as f64),
        4,
        exact_binary_half_even,
    );
    hotspot_exempt_from_orientation_bias_with_sob(true, rf1, rf2, af1, af2, sob_r)
}

#[inline]
fn evaluate_orientation_bias(v: &Variant, config: &Config) -> OrientationBiasMetrics {
    if single_alt_is_dot(v, config) {
        return OrientationBiasMetrics {
            sob_r: 0.0,
            obp_r: 1.0,
            fires: false,
        };
    }
    let exact = config.compat.exact_binary_half_even;
    let Some((rf1, rf2, af1, af2, sob_r)) = clamped_ob_counts_and_sob(v, exact) else {
        return OrientationBiasMetrics {
            sob_r: 0.0,
            obp_r: 1.0,
            fires: false,
        };
    };
    if config.has_learned_orientation_bias() {
        return OrientationBiasMetrics {
            sob_r,
            obp_r: 1.0,
            fires: false,
        };
    }
    let obp_raw = fisher_two_tailed_p(rf1, rf2, af1, af2);
    let af_r = crate::types::round_half_even_compat(v.frequency, 4, exact);
    let obp_r = crate::types::round_half_even_compat(obp_raw, 5, exact);
    let fires = config.active_orientation_bias().is_some_and(|ob| {
        matches!(ob.mode, crate::orientation::OrientationBiasMode::Fixed)
            && af_r < ob.max_af
            && sob_r >= ob.min_sob
            && obp_r < ob.max_obp
            && !hotspot_exempt_from_orientation_bias_with_sob(
                config.hotspot.is_some() && v.is_hotspot,
                rf1,
                rf2,
                af1,
                af2,
                sob_r,
            )
    });
    OrientationBiasMetrics {
        sob_r,
        obp_r,
        fires,
    }
}

#[inline]
fn orientation_bias_fires(v: &Variant, config: &Config) -> bool {
    let Some(ob) = config.active_orientation_bias() else {
        return false;
    };
    if !matches!(ob.mode, crate::orientation::OrientationBiasMode::Fixed)
        || single_alt_is_dot(v, config)
    {
        return false;
    }
    let exact = config.compat.exact_binary_half_even;
    let af_r = crate::types::round_half_even_compat(v.frequency, 4, exact);
    if af_r.partial_cmp(&ob.max_af) != Some(std::cmp::Ordering::Less) {
        return false;
    }
    let Some((rf1, rf2, af1, af2, sob_r)) = clamped_ob_counts_and_sob(v, exact) else {
        return false;
    };
    if matches!(
        sob_r.partial_cmp(&ob.min_sob),
        None | Some(std::cmp::Ordering::Less)
    ) {
        return false;
    }
    if hotspot_exempt_from_orientation_bias_with_sob(
        config.hotspot.is_some() && v.is_hotspot,
        rf1,
        rf2,
        af1,
        af2,
        sob_r,
    ) {
        return false;
    }
    let obp_raw = fisher_two_tailed_p(rf1, rf2, af1, af2);
    let obp_r = crate::types::round_half_even_compat(obp_raw, 5, exact);
    obp_r < ob.max_obp
}

#[inline]
fn bias_non_fisher_precond(
    variant: &Variant,
    config: &Config,
    exact_binary_half_even: bool,
) -> bool {
    if variant.is_hotspot && config.hotspot.is_some() && variant.pos_coverage <= 3 {
        return false;
    }
    let hiaf = crate::types::round_half_even_compat(variant.hi_freq, 4, exact_binary_half_even);
    hiaf < 0.25
        && variant.bias == "2;1"
        && (i64::from(variant.end_pos) - i64::from(variant.start_pos)) < 100
}

#[inline]
fn bias_fires_with_fisher(sbf: f64, oddratio_str: &str, exact_binary_half_even: bool) -> bool {
    let sbf_r = crate::types::round_half_even_compat(sbf, 5, exact_binary_half_even);
    if sbf_r >= 0.01 {
        return false;
    }
    let transformed_or = if oddratio_str == "Inf" {
        0.0
    } else {
        let raw_or = oddratio_str.parse::<f64>().unwrap_or(0.0);
        if raw_or < 1.0 && raw_or > 0.0 {
            1.0 / raw_or
        } else {
            raw_or
        }
    };
    transformed_or > 5.0 || transformed_or == 0.0
}

#[inline]
fn compute_ampbias(amp: Option<(i32, i32, i32, bool)>) -> bool {
    amp.is_some_and(|(gdamp, tlamp, ncamp, ampflag)| {
        i64::from(gdamp) < i64::from(tlamp) - i64::from(ncamp) || ampflag
    })
}

/// Collect `var2vcf_valid.pl` filter tags into `filters` backed by `tag_scratch`.
/// When `pvs` is `Some(pvs_val)`, evaluates the standalone `Cluster{opt_c}bp` check
/// (`var2vcf_valid.pl:132,181` — without any `pvs > 0` guard); when `None`, omits
/// `Cluster` so [`SingleRecordStreamer`] can evaluate it on the chromosome-sorted stream.
/// Returns `(pre_cluster_non_amp_empty, has_ampbias)`.
#[allow(clippy::too_many_arguments)]
fn collect_valid_filters_into<'a>(
    filters: &mut StackFilterList<'a>,
    tag_scratch: &'a mut VcfFloatTagScratch,
    variant: &Variant,
    config: &Config,
    thr: &ValidThresholds<'_>,
    pvs: Option<i32>,
    amp: Option<(i32, i32, i32, bool)>,
    sbf: f64,
    oddratio_str: &str,
    precomputed_ob: Option<OrientationBiasMetrics>,
    precomputed_nm: Option<crate::noise::PolymerNoiseMetrics>,
) -> (bool, bool) {
    let [s_f, s_p, s_q, s_mapq, s_sn, s_nm, s_msi, _s_pval] = &mut tag_scratch.slots;
    let [s_d, s_v, s_cluster] = &mut tag_scratch.int_slots;

    let exact_tie = config.compat.exact_binary_half_even;
    let dp = variant.total_pos_cov;
    let hicnt = variant.hicnt;
    let af = crate::types::round_half_even_compat(variant.frequency, 4, exact_tie);
    let pmean = crate::types::round_half_even_compat(variant.mean_position, 1, exact_tie);
    let qmean = crate::types::round_half_even_compat(variant.mean_quality, 1, exact_tie);
    let mapq = crate::types::round_half_even_compat(variant.mean_mapping_quality, 1, exact_tie);
    let nm = crate::types::round_half_even_compat(variant.nm, 1, exact_tie).max(0.0);
    let hiaf = crate::types::round_half_even_compat(variant.hi_freq, 4, exact_tie);
    let sn = crate::types::round_half_even_compat(variant.hq_lq_ratio, 3, exact_tie);
    let msi = crate::types::round_half_even_compat(variant.msi, 3, exact_tie);
    let hi_check = compute_hi_check(hicnt, hiaf, af, config.compat.hi_check_bounded_by_af);

    let hs_opt = config.hotspot.as_ref().filter(|_| variant.is_hotspot);
    let eff_min_vd = match hs_opt {
        Some(hs) => hs.effective_min_vd(variant.duplex_cnt).min(thr.min_vd),
        None => thr.min_vd,
    };
    let eff_freq = match hs_opt {
        Some(hs) => hs.min_af.min(thr.freq),
        None => thr.freq,
    };
    let hs_exempt_pstd = hs_opt.is_some() && variant.pos_coverage == 1 && eff_min_vd == 1;
    let arb = if config.hybrid_active()
        && variant.var_allele != "."
        && !variant.ref_allele.eq_ignore_ascii_case(&variant.var_allele)
    {
        match (config.hybrid_plan.as_deref(), variant.plat_stats.as_deref()) {
            (Some(plan), Some(stats)) if plan.active => crate::hybrid::evaluate_hybrid_arbitration(
                plan,
                stats,
                &variant.ref_allele,
                &variant.var_allele,
                msi,
                variant.msint,
                variant.own_msi,
                af,
                eff_freq,
                thr.mapq,
                thr.gt_freq,
                hs_opt.is_some(),
                config,
            ),
            _ => crate::hybrid::HybridArbitrationResult::default(),
        }
    } else {
        crate::hybrid::HybridArbitrationResult::default()
    };
    let eff_af = arb.effective_af_override.unwrap_or(af);
    let eff_mapq = arb.effective_mapq_override.unwrap_or(mapq);

    if dp < thr.min_depth && !hi_check {
        let tag = match config.vcf_min_depth.as_ref() {
            Some(t) => format_int_threshold_filter_tag(s_d, "d", t, 3, ""),
            None => FilterTag::Text("d3"),
        };
        filters.push(tag);
    }

    if hicnt < eff_min_vd && !hi_check && !arb.rna_corroborates_vd {
        let tag = match config.vcf_min_vd.as_ref() {
            Some(t) => format_int_threshold_filter_tag(s_v, "v", t, 2, ""),
            None => FilterTag::Text("v2"),
        };
        filters.push(tag);
    }

    if eff_af < eff_freq {
        filters.push(format_resolved_af_filter_tag(s_f, thr.af_thr));
    }

    if pmean < thr.pmean {
        let tag = match config.vcf_pmean.as_ref() {
            Some(t) => format_float_filter_tag(s_p, "p", t, 8.0),
            None => FilterTag::Text("p8"),
        };
        filters.push(tag);
    }

    if config.vcf_pstd_filter
        && !variant.pstd
        && !hs_exempt_pstd
        && !arb.suppress_pstd_filter
        && amp.is_none()
        && eff_af < 0.35
    {
        filters.push(FilterTag::Text("pSTD"));
    }

    if qmean < thr.qmean {
        let tag = match config.vcf_qmean.as_ref() {
            Some(t) => format_float_filter_tag(s_q, "q", t, 22.5),
            None => FilterTag::Text("q22.5"),
        };
        filters.push(tag);
    }

    if eff_mapq < thr.mapq && eff_af < 0.8 {
        let tag = match config.vcf_mapq.as_ref() {
            Some(t) => format_float_filter_tag(s_mapq, "Q", t, 10.0),
            None => FilterTag::Text("Q10"),
        };
        filters.push(tag);
    }

    if sn < thr.sn {
        let tag = match config.vcf_sn.as_ref() {
            Some(t) => format_float_filter_tag(s_sn, "SN", t, 1.5),
            None => FilterTag::Text("SN1.5"),
        };
        filters.push(tag);
    }

    if !arb.suppress_nm_filter && thr.max_nm.is_some_and(|max_nm| nm > max_nm) {
        let tag = match config.vcf_max_nm.as_ref() {
            Some(t) => format_float_filter_tag(s_nm, "NM", t, 5.25),
            None => FilterTag::Text("NM5.25"),
        };
        filters.push(tag);
    }

    let len_diff = variant.ref_allele.len().abs_diff(variant.var_allele.len());
    let len_matches_msint = usize::try_from(variant.msint).ok() == Some(len_diff);
    let msi_check1 = msi > thr.msi && variant.msint > 1 && af < 0.2 && len_matches_msint;
    let msi_check2 = msi >= 13.0 && variant.msint == 1 && af <= 0.275 && len_matches_msint;
    let msi_check3 = len_matches_msint
        && sw46_monomer_stutter_msi12(
            config,
            variant.msint,
            msi,
            af,
            &variant.ref_allele,
            &variant.var_allele,
            variant.duplex_cnt,
            hs_opt.is_some(),
        );
    if msi_check1 || msi_check2 || msi_check3 {
        let tag = match config.vcf_msi.as_ref() {
            Some(t) => format_float_filter_tag(s_msi, "MSI", t, 12.0),
            None => FilterTag::Text("MSI12"),
        };
        filters.push(tag);
    }

    if bias_non_fisher_precond(variant, config, exact_tie)
        && bias_fires_with_fisher(sbf, oddratio_str, exact_tie)
    {
        filters.push(FilterTag::Text("Bias"));
    }

    let long_msi_c1 = hiaf <= 0.275
        && msi >= 13.0
        && (!config.compat.insertion_hicov_and_local_amp_dp || variant.msint == 1);
    if len_matches_msint && (long_msi_c1 || (hiaf <= 0.2 && msi >= 8.0 && variant.msint > 1)) {
        filters.push(FilterTag::Text("LongMSI"));
    }

    let ob_fires = match precomputed_ob {
        Some(ob) => ob.fires,
        None => {
            config.active_orientation_bias().is_some()
                && evaluate_orientation_bias(variant, config).fires
        }
    };
    if ob_fires {
        filters.push(FilterTag::Text("OrientationBias"));
    }
    let alt_is_dot = single_alt_is_dot(variant, config);
    if !arb.exempt_hap_bias && hap_bias_fires(variant, variant.msi, config, alt_is_dot) {
        filters.push(FilterTag::Text("HapBias"));
    }
    let nm_fires = match precomputed_nm {
        Some(nm) => nm.fires,
        None => {
            config.noise_model.is_some_and(|nm| !nm.annotate_only)
                && crate::noise::evaluate_polymer_noise(variant, config, alt_is_dot).fires
        }
    };
    if !arb.exempt_polymer_noise && nm_fires {
        filters.push(FilterTag::Text("PolymerNoise"));
    }
    if arb.filter_platform_discordance {
        filters.push(FilterTag::Text("PlatformDiscordance"));
    }
    if arb.filter_rna_only {
        filters.push(FilterTag::Text("RnaOnly"));
    }

    let pre_cluster_non_amp_empty = filters.is_empty();

    if let Some(pvs_val) = pvs {
        if variant.var_type == "SNV"
            && pre_cluster_non_amp_empty
            && i64::from(variant.start_pos) - i64::from(pvs_val) < i64::from(thr.opt_c)
        {
            let tag = match config.vcf_cluster_dist.as_ref() {
                Some(t) => format_int_threshold_filter_tag(s_cluster, "Cluster", t, 0, "bp"),
                None => FilterTag::Text("Cluster0bp"),
            };
            filters.push(tag);
        }
    }

    let has_ampbias = compute_ampbias(amp);
    if has_ampbias {
        filters.push(FilterTag::Text("AMPBIAS"));
    }

    (pre_cluster_non_amp_empty, has_ampbias)
}

/// Run var2vcf_valid.pl filter checks on a finalized Variant.
/// Ports var2vcf_valid.pl filter logic (T098-T104).
pub fn filter_variant(
    variant: &Variant,
    config: &Config,
    pvs: i32,
    // Amplicon columns 37-40 of the 40-col table (GDAMP, TLAMP, NCAMP, AMPFLAG);
    // None = simple mode ($isamp false, var2vcf_valid.pl:145).
    amp: Option<(i32, i32, i32, bool)>,
    sbf: f64,
    oddratio_str: &str,
) -> Vec<String> {
    let thr = ValidThresholds::from_config(config);
    let mut tag_scratch = VcfFloatTagScratch::new();
    let mut filters = StackFilterList::new();
    collect_valid_filters_into(
        &mut filters,
        &mut tag_scratch,
        variant,
        config,
        &thr,
        Some(pvs),
        amp,
        sbf,
        oddratio_str,
        None,
        None,
    );
    filters.to_vec_strings()
}

/// Java's RAW table cell for hifreq (trailing zeros kept): ports
/// SimpleOutputVariant.java:127-129 / :211 — `hifreq == 0 ? "0" :
/// new DecimalFormat("0.0000").format(hifreq)` — NOT getRoundedValueToPrint.
/// The cell survives to Perl verbatim: teststrandbias.R's 22-entry colClasses
/// (:14) is recycled over the input columns, landing "character" on input col 23
/// (hifreq), so R echoes it unchanged and var2vcf_valid.pl:24/:236 interpolates
/// it as-is into `HIAF=`. (The PAIRED writer must stay stripped: testsomatic.R's
/// 48-entry pattern leaves hiaf1/hiaf2 numeric, so R re-formats them.)
#[cfg(test)]
fn hiaf_cell(hi_freq: f64) -> String {
    if hi_freq == 0.0 {
        "0".to_string()
    } else {
        format!("{:.4}", crate::types::round_half_even(hi_freq, 4))
    }
}

#[cfg(test)]
fn perl_num_str(x: f64) -> String {
    let mut out = String::new();
    write_perl_num_str(&mut out, x);
    out
}

#[inline]
fn push_vcf_info_sample(buf: &mut String, raw_sample: &str, sanitize: bool) {
    if !sanitize {
        for c in raw_sample.chars() {
            buf.push(if c.is_whitespace() { '_' } else { c });
        }
        return;
    }
    if raw_sample.is_empty() {
        buf.push('-');
        return;
    }
    if raw_sample == "-" {
        buf.push_str("%2D");
        return;
    }
    if raw_sample == "." {
        buf.push_str("%2E");
        return;
    }
    for c in raw_sample.chars() {
        match c {
            '%' => buf.push_str("%25"),
            ';' => buf.push_str("%3B"),
            '=' => buf.push_str("%3D"),
            ',' => buf.push_str("%2C"),
            c if c.is_whitespace() || c.is_control() => {
                let mut u8_buf = [0u8; 4];
                for &b in c.encode_utf8(&mut u8_buf).as_bytes() {
                    let _ = std::fmt::Write::write_fmt(buf, format_args!("%{b:02X}"));
                }
            }
            other => buf.push(other),
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn format_vcf_record_with_filter<F: FnOnce(&mut String)>(
    buf: &mut String,
    variant: &Variant,
    region: &Region,
    config: &Config,
    freq_threshold: f64,
    gt_freq: f64,
    sbf: f64,
    oddratio_str: &str,
    // Amplicon columns 37-40 (GDAMP, TLAMP, NCAMP, AMPFLAG); None = simple mode.
    amp: Option<(i32, i32, i32, bool)>,
    precomputed_ob: Option<OrientationBiasMetrics>,
    precomputed_nm: Option<crate::noise::PolymerNoiseMetrics>,
    apply_sv_blacklist: bool,
    write_filter: F,
) -> (usize, usize) {
    buf.clear();
    // Golden single-sample VCF p50 is 398 B, max 551 B: 512 covers the common
    // record, long alleles regrow once.
    buf.reserve(512);
    let var_type = if variant.var_type.is_empty() {
        "REF"
    } else {
        variant.var_type.as_str()
    };

    let exact_tie = config.compat.exact_binary_half_even;
    // ref==alt (-p pileup reference calls) and (under Wave-5 VCF schema switches)
    // explicit "." var_allele become ALT ".", GT "0/0".
    let alt_is_dot = single_alt_is_dot(variant, config);
    let mut gt = if alt_is_dot {
        "0/0"
    } else {
        let af_raw = crate::types::round_half_even_compat(variant.frequency, 4, exact_tie);
        let af_unrounded = sanitize_nonneg_f64(variant.frequency, 0.0);
        let af = if config.hybrid_active() {
            match (config.hybrid_plan.as_deref(), variant.plat_stats.as_deref()) {
                (Some(plan), Some(stats)) if plan.active => {
                    let hs_opt = config.hotspot.as_ref().filter(|_| variant.is_hotspot);
                    let eff_freq = match hs_opt {
                        Some(hs) => hs.min_af.min(freq_threshold),
                        None => freq_threshold,
                    };
                    let eff_mq = config
                        .vcf_mapq
                        .as_ref()
                        .map_or(10.0, |t| sanitize_nonneg_f64(t.value, 10.0));
                    let msi = crate::types::round_half_even_compat(variant.msi, 3, exact_tie);
                    let gt_arb = crate::hybrid::evaluate_hybrid_arbitration(
                        plan,
                        stats,
                        &variant.ref_allele,
                        &variant.var_allele,
                        msi,
                        variant.msint,
                        variant.own_msi,
                        af_unrounded,
                        eff_freq,
                        eff_mq,
                        gt_freq,
                        hs_opt.is_some(),
                        config,
                    );
                    gt_arb
                        .effective_gt_af_override
                        .or(gt_arb.effective_af_override)
                        .unwrap_or(af_raw)
                }
                _ => af_raw,
            }
        } else {
            af_raw
        };
        if 1.0 - af < gt_freq {
            "1/1"
        } else if af >= 0.5 {
            "1/0"
        } else if af >= freq_threshold {
            "0/1"
        } else {
            "0/0"
        }
    };
    if config.compat.canonical_vcf_gt
        && (gt == "1/0" || (!alt_is_dot && gt == "0/0" && variant.pos_coverage > 0))
    {
        // Switch 32 (`clintval/vartovcf#99`, `clintval/vartovcf#54`,
        // `AstraZeneca-NGS/VarDictJava#344`, `AstraZeneca-NGS/VarDict#186`):
        // canonicalize unphased `1/0 -> 0/1` and promote concrete non-dot `0/0`
        // carriers (`vd > 0`) to `0/1`.
        gt = "0/1";
    }
    let (gt, ps) =
        resolve_long_read_gt_and_ps(variant, gt, &variant.var_allele, alt_is_dot, config);

    let qual_val = if variant.pos_coverage <= 1 {
        0
    } else {
        // ports var2vcf_valid.pl:190 `int(log($vd)/log(2) * $qual)` — mirrored
        // literally as ln/LN_2 so the computation is bit-exact against Perl's
        // log/log2 division form (f64::log2 can differ by 1 ulp). $qual is
        // table col 19, printed by Java at HALF_EVEN 1dp (SimpleOutputVariant.java:155
        // getRoundedValueToPrint("0.0", …) / :206 DecimalFormat("0.0")), so the
        // multiplicand is the table-rounded value, not the raw mean.
        // Switch 23 (`bcbio/bcbio-nextgen#1704`): clamp `q.max(0.0)` and `QUAL >= 0`.
        let q = crate::types::round_half_even_compat(variant.mean_quality, 1, exact_tie);
        let q = if config.compat.nonnegative_subtracted_means {
            q.max(0.0)
        } else {
            q
        };
        let raw_qual = ((variant.pos_coverage as f64).ln() / std::f64::consts::LN_2 * q) as i32;
        if config.compat.nonnegative_subtracted_means {
            raw_qual.max(0)
        } else {
            raw_qual
        }
    };

    buf.push_str(&region.chr);
    buf.push('\t');
    crate::util::push_i32(buf, variant.start_pos);
    buf.push_str("\t.\t");
    buf.push_str(&variant.ref_allele);
    buf.push('\t');
    if alt_is_dot {
        buf.push_str(".\t");
    } else {
        buf.push_str(&variant.var_allele);
        buf.push('\t');
    }
    crate::util::push_i32(buf, qual_val);
    buf.push('\t');
    let sv_pos1 = u32::try_from(variant.start_pos.max(1)).unwrap_or(1);
    let sv_end1 = sv_end_pos1(
        variant.start_pos,
        &variant.ref_allele,
        &variant.var_allele,
        variant.end_pos,
    );
    let sv_locus = SvTrackLocus {
        chr: &region.chr,
        pos1: sv_pos1,
        end1: sv_end1,
        mate_loc: None,
        ref_a: &variant.ref_allele,
        alt_a: &variant.var_allele,
    };
    let sv_blk_hit = apply_sv_blacklist && !alt_is_dot && sv_blacklist_hit(config, sv_locus);
    let filter_start = buf.len();
    if sv_blk_hit {
        let mut flt_tmp = String::with_capacity(32);
        write_filter(&mut flt_tmp);
        buf.push_str(&append_filter_keeping_ampbias_last(&flt_tmp, "Blacklist"));
    } else {
        write_filter(buf);
    }
    let filter_end = buf.len();
    buf.push('\t');

    // INFO (field order mirrors var2vcf_valid.pl:236; values contain no
    // spaces so the perl post-strip is a no-op here).
    buf.push_str("SAMPLE=");
    push_vcf_info_sample(buf, &config.sample, config.compat.sanitize_sample_info);
    buf.push_str(";TYPE=");
    buf.push_str(var_type);
    buf.push_str(";DP=");
    crate::util::push_i32(buf, variant.total_pos_cov);
    // Switch 31 (`clintval/vartovcf#105`): `omit_nonsv_vcf_end` takes precedence
    // over `!config.omit_end_tag` (including `-R` runs where `omit_end_tag == false`
    // unless `-E`/`--no-end` was passed), retaining `;END=` strictly on symbolic SVs.
    let is_symbolic_sv = !alt_is_dot && symbolic_sv_type_token(&variant.var_allele).is_some();
    let emit_end_tag = if config.compat.omit_nonsv_vcf_end {
        is_symbolic_sv && !config.vcf_no_end_explicit
    } else if config.compat.canonical_sv_vcf_anchoring && is_symbolic_sv {
        !config.vcf_no_end_explicit
    } else {
        !config.omit_end_tag
    };
    if emit_end_tag {
        buf.push_str(";END=");
        crate::util::push_i32(buf, variant.end_pos);
    }
    buf.push_str(";VD=");
    crate::util::push_i32(buf, variant.pos_coverage);
    buf.push_str(";AF=");
    push_vcf_rounded(buf, config.fisher, variant.frequency, 4, exact_tie);
    buf.push_str(";BIAS=");
    for c in variant.bias.chars() {
        buf.push(if c == ';' { ':' } else { c });
    }
    buf.push_str(";REFBIAS=");
    crate::util::push_i32(buf, variant.ref_fwd_cov);
    buf.push(':');
    crate::util::push_i32(buf, variant.ref_rev_cov);
    buf.push_str(";VARBIAS=");
    crate::util::push_i32(buf, variant.fwd);
    buf.push(':');
    crate::util::push_i32(buf, variant.rev);
    buf.push_str(";PMEAN=");
    push_vcf_rounded(buf, config.fisher, variant.mean_position, 1, exact_tie);
    if config.compat.continuous_pstd_qstd {
        buf.push_str(";PSTD=");
        push_vcf_rounded(
            buf,
            config.fisher,
            clean_nonneg_sd(variant.pstd_sd),
            1,
            exact_tie,
        );
    } else {
        buf.push_str(if variant.pstd { ";PSTD=1" } else { ";PSTD=0" });
    }
    buf.push_str(";QUAL=");
    push_vcf_rounded(buf, config.fisher, variant.mean_quality, 1, exact_tie);
    if config.compat.continuous_pstd_qstd {
        buf.push_str(";QSTD=");
        push_vcf_rounded(
            buf,
            config.fisher,
            clean_nonneg_sd(variant.qstd_sd),
            1,
            exact_tie,
        );
    } else {
        buf.push_str(if variant.qstd { ";QSTD=1" } else { ";QSTD=0" });
    }
    buf.push_str(";SBF=");
    push_vcf_rounded(buf, config.fisher, sbf, 5, exact_tie);
    // ports var2vcf_valid.pl:147-151 + :236 interpolation: "Inf" → 0; a value in
    // (0,1) is replaced by its reciprocal and stringified with Perl's default
    // numeric format (%.15g); any other table string passes through unchanged.
    buf.push_str(";ODDRATIO=");
    if oddratio_str == "Inf" {
        buf.push('0');
    } else {
        match oddratio_str.parse::<f64>() {
            Ok(x) if x < 1.0 && x > 0.0 => write_perl_num_str(buf, 1.0 / x),
            _ => buf.push_str(oddratio_str),
        }
    }
    buf.push_str(";MQ=");
    push_vcf_rounded(
        buf,
        config.fisher,
        variant.mean_mapping_quality,
        1,
        exact_tie,
    );
    buf.push_str(";SN=");
    push_vcf_rounded(buf, config.fisher, variant.hq_lq_ratio, 3, exact_tie);
    // Java's RAW table cell for hifreq (trailing zeros kept): ports
    // SimpleOutputVariant.java:127-129 / :211 — `hifreq == 0 ? "0" :
    // new DecimalFormat("0.0000").format(hifreq)` — NOT getRoundedValueToPrint.
    // (The PAIRED writer stays stripped: testsomatic.R's 48-entry pattern
    // leaves hiaf1/hiaf2 numeric, so R re-formats them.)
    buf.push_str(";HIAF=");
    push_keep_compat(buf, variant.hi_freq, 4, exact_tie);
    buf.push_str(";ADJAF=");
    push_vcf_rounded(buf, config.fisher, variant.extra_freq, 4, exact_tie);
    buf.push_str(";SHIFT3=");
    crate::util::push_i32(buf, variant.shift3);
    buf.push_str(";MSI=");
    push_vcf_rounded(buf, config.fisher, variant.msi, 3, exact_tie);
    buf.push_str(";MSILEN=");
    crate::util::push_i32(buf, variant.msint);
    buf.push_str(";NM=");
    if variant.nm > 0.0 {
        push_keep_compat(buf, variant.nm, 1, exact_tie);
    } else {
        buf.push('0');
    }
    buf.push_str(";HICNT=");
    crate::util::push_i32(buf, variant.hicnt);
    buf.push_str(";HICOV=");
    crate::util::push_i32(buf, variant.hicov);
    buf.push_str(";LSEQ=");
    if variant.left_seq.is_empty() {
        buf.push('0');
    } else {
        buf.push_str(&variant.left_seq);
    }
    buf.push_str(";RSEQ=");
    if variant.right_seq.is_empty() {
        buf.push('0');
    } else {
        buf.push_str(&variant.right_seq);
    }
    // After RSEQ: amplicon mode emits the GDAMP/TLAMP/NCAMP/AMPFLAG tags (:233),
    // simple mode DUPRATE (its col 37 is Duprate) — never both.
    if let Some((gdamp, tlamp, ncamp, ampflag)) = amp {
        buf.push_str(";GDAMP=");
        crate::util::push_i32(buf, gdamp);
        buf.push_str(";TLAMP=");
        crate::util::push_i32(buf, tlamp);
        buf.push_str(";NCAMP=");
        crate::util::push_i32(buf, ncamp);
        buf.push_str(if ampflag { ";AMPFLAG=1" } else { ";AMPFLAG=0" });
    } else {
        // DUPRATE cell format differs by pipeline: with --fisher Perl consumes the
        // 38-col table directly — getRoundedValueToPrint("0.00", duprate)
        // (SimpleOutputVariant.java:175). Without --fisher the 36-col cell is
        // DecimalFormat("0.0")-based (SimpleOutputVariant.java:223) and R echoes it
        // numeric-stripped (teststrandbias.R colClasses leaves input col 35
        // numeric), i.e. a 1dp value.
        buf.push_str(";DUPRATE=");
        if config.fisher {
            push_java_rounded_compat(buf, variant.duprate, 2, exact_tie);
        } else {
            push_stripped_compat(buf, variant.duprate, 1, exact_tie);
        }
        if matches!(config.crispr_cutting_site, Some(n) if n != 0) {
            buf.push_str(";CRISPR=");
            crate::util::push_i32(buf, variant.crispr);
        }
    }

    let is_amp = amp.is_some();
    if !is_amp {
        // ports var2vcf_valid.pl:197-212 — the SV block runs only when !$isamp
        let (splitreads, spanpairs) = parse_sv_counts(&variant.sv);

        if !alt_is_dot && variant.var_allele.contains('<') {
            // ports var2vcf_valid.pl:199,206-210 — `$alt =~ /</` (including
            // `AstraZeneca-NGS/VarDictJava#342` mid-allele `<dup-N>` when `--min-splitreads 0`);
            // under `canonical_sv_vcf_anchoring` (`clintval/vartovcf#107`), `<DEL>` negates
            // `SVLEN` and shifted `<INV>` omits `+1` (`SVLEN == END - POS`).
            let inv_hint = variant
                .genotype
                .as_deref()
                .and_then(parse_genotype_inv_len_str);
            let omit_unknown_ins_svlen = config.sv_mode.is_new_engine()
                && variant.var_allele == "<INS>"
                && inv_hint.is_none()
                && variant.end_pos <= variant.start_pos;
            let svlen = if config.compat.canonical_sv_vcf_anchoring || variant.var_allele == "<INS>"
            {
                compute_canonical_svlen(
                    variant.start_pos,
                    variant.end_pos,
                    &variant.var_allele,
                    inv_hint,
                )
            } else {
                let mut len = i64::from(variant.end_pos) - i64::from(variant.start_pos);
                if variant.var_allele.contains("INV") {
                    len += 1;
                }
                len
            };
            buf.push_str(";SVTYPE=");
            for c in variant.var_allele.chars() {
                if c != '<' && c != '>' {
                    buf.push(c);
                }
            }
            if !omit_unknown_ins_svlen {
                buf.push_str(";SVLEN=");
                crate::util::push_i64(buf, svlen);
            }
        }
        buf.push_str(";SPLITREAD=");
        crate::util::push_i32(buf, splitreads);
        buf.push_str(";SPANPAIR=");
        crate::util::push_i32(buf, spanpairs);
    } else if config.compat.canonical_sv_vcf_anchoring && !alt_is_dot {
        if let Some(svtype) = symbolic_sv_type_token(&variant.var_allele) {
            let inv_hint = variant
                .genotype
                .as_deref()
                .and_then(parse_genotype_inv_len_str);
            let omit_unknown_ins_svlen = config.sv_mode.is_new_engine()
                && variant.var_allele == "<INS>"
                && inv_hint.is_none()
                && variant.end_pos <= variant.start_pos;
            let svlen = compute_canonical_svlen(
                variant.start_pos,
                variant.end_pos,
                &variant.var_allele,
                inv_hint,
            );
            buf.push_str(";SVTYPE=");
            buf.push_str(svtype);
            if !omit_unknown_ins_svlen {
                buf.push_str(";SVLEN=");
                crate::util::push_i64(buf, svlen);
            }
        }
    }

    let has_ob = config.active_orientation_bias().is_some();
    if has_ob {
        let ob = precomputed_ob.unwrap_or_else(|| evaluate_orientation_bias(variant, config));
        buf.push_str(";OBP=");
        push_stripped_compat(buf, ob.obp_r, 5, exact_tie);
        buf.push_str(";SOB=");
        push_stripped_compat(buf, ob.sob_r, 4, exact_tie);
    }
    if config.effective_long_read_mode() && !alt_is_dot {
        push_haplotype_info(buf, variant);
    }
    let rd = i64::from(variant.ref_fwd_cov) + i64::from(variant.ref_rev_cov);
    let vd = variant.pos_coverage;
    if config.methylation && !alt_is_dot {
        push_dmeth_info(
            buf,
            variant.ref_meth_sum,
            variant.ref_meth_cnt,
            rd > 0,
            variant.alt_meth_sum,
            variant.alt_meth_cnt,
            vd > 0,
            exact_tie,
        );
    }
    if config.noise_model.is_some() {
        let nm = precomputed_nm
            .unwrap_or_else(|| crate::noise::evaluate_polymer_noise(variant, config, alt_is_dot));
        buf.push_str(";ERRP=");
        push_stripped_compat(buf, nm.errp_r, 6, exact_tie);
    }
    if config.hotspot.is_some() && !alt_is_dot && variant.is_hotspot {
        buf.push_str(";HOTSPOT");
    }
    if !alt_is_dot {
        append_hybrid_info(buf, config, variant.plat_stats.as_deref(), exact_tie);
        append_sv_track_info(buf, config, sv_locus);
    }

    // FORMAT + sample columns (ports var2vcf_valid.pl:240-241).
    let emit_ps = config.effective_long_read_mode();
    buf.push_str("\tGT:DP:VD:AD:AF:RD:ALD");
    if has_ob {
        buf.push_str(":F1R2:F2R1");
    }
    if config.methylation {
        buf.push_str(":METH");
    }
    if emit_ps {
        buf.push_str(":PS");
    }
    buf.push('\t');
    buf.push_str(gt);
    buf.push(':');
    crate::util::push_i32(buf, variant.total_pos_cov);
    buf.push(':');
    crate::util::push_i32(buf, variant.pos_coverage);
    buf.push(':');
    crate::util::push_i64(buf, rd);
    // Switch 30 (`clintval/vartovcf#101`, `AstraZeneca-NGS/VarDict#75`,
    // `AstraZeneca-NGS/VarDict#76`, `EBIvariation/vcf-validator#99`):
    // emit `,vd` iff `!alt_is_dot` so `FORMAT/AD` obeys `Number=R`.
    let emit_vd_ad = if config.compat.strict_vcf_ad_number_r {
        !alt_is_dot
    } else {
        vd != 0
    };
    if emit_vd_ad {
        buf.push(',');
        crate::util::push_i32(buf, vd);
    }
    buf.push(':');
    push_vcf_rounded(buf, config.fisher, variant.frequency, 4, exact_tie);
    buf.push(':');
    crate::util::push_i32(buf, variant.ref_fwd_cov);
    buf.push(',');
    crate::util::push_i32(buf, variant.ref_rev_cov);
    buf.push(':');
    crate::util::push_i32(buf, variant.fwd);
    buf.push(',');
    crate::util::push_i32(buf, variant.rev);
    if has_ob {
        buf.push(':');
        crate::util::push_i32(buf, variant.ref_f1r2.max(0));
        if emit_vd_ad {
            buf.push(',');
            crate::util::push_i32(buf, variant.f1r2.max(0));
        }
        buf.push(':');
        crate::util::push_i32(buf, variant.ref_f2r1.max(0));
        if emit_vd_ad {
            buf.push(',');
            crate::util::push_i32(buf, variant.f2r1.max(0));
        }
    }
    if config.methylation {
        push_sample_meth_field(buf, variant, emit_vd_ad, exact_tie);
    }
    if emit_ps {
        push_sample_ps_field(buf, ps);
    }
    (filter_start, filter_end)
}

/// Format a rescued single-sample/amplicon `is_good_var` drop as a `FILTER=PreVcfDrop` VCF line (`Issue #185`, `Switch #67`).
pub(crate) fn format_rescued_single_audit_line(
    variant: &Variant,
    region: &Region,
    config: &Config,
    amp: Option<(i32, i32, i32, bool)>,
    learned_state: Option<&(crate::orientation::LearnedOrientationPriors, f64)>,
) -> String {
    if perl_row_skipped(&variant.ref_allele) || config.vcf_pass_only {
        return String::new();
    }
    let thr = ValidThresholds::from_config(config);
    let fisher = crate::stats::FisherExact::new_with_mode(
        variant.ref_fwd_cov,
        variant.ref_rev_cov,
        variant.fwd,
        variant.rev,
        config.fisher,
    );
    let sbf = fisher.get_p_value();
    let oddratio_str = fisher.odds_ratio_buf();
    let pre_ob = config
        .active_orientation_bias()
        .map(|_| evaluate_orientation_bias(variant, config));
    let pre_nm = config.noise_model.map(|_| {
        crate::noise::evaluate_polymer_noise(variant, config, single_alt_is_dot(variant, config))
    });
    let mut tag_scratch = VcfFloatTagScratch::new();
    let mut filters = StackFilterList::new();
    let (pre_cluster_non_amp_empty, has_ampbias) = collect_valid_filters_into(
        &mut filters,
        &mut tag_scratch,
        variant,
        config,
        &thr,
        None,
        amp,
        sbf,
        oddratio_str.as_str(),
        pre_ob,
        pre_nm,
    );
    let mut scratch = String::with_capacity(256);
    let (filter_start, filter_end) = format_vcf_record_with_filter(
        &mut scratch,
        variant,
        region,
        config,
        thr.freq,
        thr.gt_freq,
        sbf,
        oddratio_str.as_str(),
        amp,
        pre_ob,
        pre_nm,
        false,
        |out| filters.write_vcf_filter_field(out),
    );
    let type_snv = variant.var_type == "SNV";
    let mut rec = SingleVcfRecord {
        line: scratch,
        filter_start,
        filter_end,
        start: variant.start_pos,
        type_snv,
        pre_cluster_non_amp_empty,
        has_ampbias,
        flags: pack_single_rec_flags(variant.is_hotspot, variant.duplex_cnt >= 1),
    };
    if let Some(&(ref prior, max_fdr)) = learned_state {
        rec.patch_learned_orientation_bias(prior, max_fdr, config.compat.exact_binary_half_even);
    }
    rec.into_pre_vcf_drop_line()
}

/// Format a rescued paired tumor/normal `is_good_var` drop as a `FILTER=PreVcfDrop` VCF line (`Issue #185`, `Switch #67`).
pub(crate) fn format_rescued_paired_audit_line(
    sv: &crate::postprocess::somatic::SomaticVariant,
    chr: &str,
    config: &Config,
    learned_state: Option<&(crate::orientation::LearnedOrientationPriors, f64)>,
) -> String {
    if perl_row_skipped(&sv.variant1.ref_allele) || config.vcf_pass_only {
        return String::new();
    }
    let mut rec = format_paired_vcf_record_inner(sv, chr, config, false);
    if let Some(&(ref prior, max_fdr)) = learned_state {
        rec.patch_learned_orientation_bias(prior, max_fdr, config.compat.exact_binary_half_even);
    }
    rec.into_pre_vcf_drop_line()
}

/// Write a variant call as a VCF record line into `buf` (cleared first).
/// Byte-identical to [`format_vcf_record`]; the caller's buffer is reused
/// across rows (one reserve, `clear()` per variant) instead of one temp
/// `String` per INFO field plus a final `format!`.
/// Ports VCF serialization (T105).
#[allow(clippy::too_many_arguments)]
pub fn format_vcf_record_into(
    buf: &mut String,
    variant: &Variant,
    region: &Region,
    config: &Config,
    filters: &[String],
    sbf: f64,
    oddratio_str: &str,
    // Amplicon columns 37-40 (GDAMP, TLAMP, NCAMP, AMPFLAG); None = simple mode.
    amp: Option<(i32, i32, i32, bool)>,
) {
    let freq_threshold = ResolvedAfThreshold::from_config(config, false).value;
    let gt_freq = effective_gt_freq(config);
    let _ = format_vcf_record_with_filter(
        buf,
        variant,
        region,
        config,
        freq_threshold,
        gt_freq,
        sbf,
        oddratio_str,
        amp,
        None,
        None,
        true,
        |out| {
            if filters.is_empty() {
                out.push_str("PASS");
            } else {
                for (i, f) in filters.iter().enumerate() {
                    if i > 0 {
                        out.push(';');
                    }
                    out.push_str(f);
                }
            }
        },
    );
}

/// Format a variant call to a VCF record line.
/// Ports VCF serialization (T105).
pub fn format_vcf_record(
    variant: &Variant,
    region: &Region,
    config: &Config,
    filters: &[String],
    sbf: f64,
    oddratio_str: &str,
    // Amplicon columns 37-40 (GDAMP, TLAMP, NCAMP, AMPFLAG); None = simple mode.
    amp: Option<(i32, i32, i32, bool)>,
) -> String {
    let mut buf = String::new();
    format_vcf_record_into(
        &mut buf,
        variant,
        region,
        config,
        filters,
        sbf,
        oddratio_str,
        amp,
    );
    buf
}

/// Filter and write a single-sample/amplicon VCF record line into `buf` without
/// allocating an intermediate `Vec<String>` for FILTER tags.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn format_filtered_vcf_record_into(
    buf: &mut String,
    variant: &Variant,
    region: &Region,
    config: &Config,
    pvs: i32,
    sbf: f64,
    oddratio_str: &str,
    // Amplicon columns 37-40 (GDAMP, TLAMP, NCAMP, AMPFLAG); None = simple mode.
    amp: Option<(i32, i32, i32, bool)>,
) {
    let pre_ob = config
        .active_orientation_bias()
        .map(|_| evaluate_orientation_bias(variant, config));
    let pre_nm = config.noise_model.map(|_| {
        crate::noise::evaluate_polymer_noise(variant, config, single_alt_is_dot(variant, config))
    });
    let thr = ValidThresholds::from_config(config);
    let mut tag_scratch = VcfFloatTagScratch::new();
    let mut filters = StackFilterList::new();
    collect_valid_filters_into(
        &mut filters,
        &mut tag_scratch,
        variant,
        config,
        &thr,
        Some(pvs),
        amp,
        sbf,
        oddratio_str,
        pre_ob,
        pre_nm,
    );
    let _ = format_vcf_record_with_filter(
        buf,
        variant,
        region,
        config,
        thr.freq,
        thr.gt_freq,
        sbf,
        oddratio_str,
        amp,
        pre_ob,
        pre_nm,
        true,
        |out| filters.write_vcf_filter_field(out),
    );
}

/// Filter and conditionally write a single-sample/amplicon VCF record line into `buf`.
///
/// When `config.vcf_pass_only` (`--pass-only`, `var2vcf_valid.pl:187`) is enabled and
/// any filter fires (`!filters.is_empty()`), clears `buf` and returns `false` without
/// formatting the record body.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn try_format_filtered_vcf_record_into(
    buf: &mut String,
    variant: &Variant,
    region: &Region,
    config: &Config,
    pvs: i32,
    sbf: f64,
    oddratio_str: &str,
    // Amplicon columns 37-40 (GDAMP, TLAMP, NCAMP, AMPFLAG); None = simple mode.
    amp: Option<(i32, i32, i32, bool)>,
) -> bool {
    let pre_ob = config
        .active_orientation_bias()
        .map(|_| evaluate_orientation_bias(variant, config));
    let pre_nm = config.noise_model.map(|_| {
        crate::noise::evaluate_polymer_noise(variant, config, single_alt_is_dot(variant, config))
    });
    let thr = ValidThresholds::from_config(config);
    let mut tag_scratch = VcfFloatTagScratch::new();
    let mut filters = StackFilterList::new();
    collect_valid_filters_into(
        &mut filters,
        &mut tag_scratch,
        variant,
        config,
        &thr,
        Some(pvs),
        amp,
        sbf,
        oddratio_str,
        pre_ob,
        pre_nm,
    );
    if config.vcf_pass_only && !filters.is_empty() {
        buf.clear();
        return false;
    }
    let (filter_start, filter_end) = format_vcf_record_with_filter(
        buf,
        variant,
        region,
        config,
        thr.freq,
        thr.gt_freq,
        sbf,
        oddratio_str,
        amp,
        pre_ob,
        pre_nm,
        true,
        |out| filters.write_vcf_filter_field(out),
    );
    if config.vcf_pass_only && buf.get(filter_start..filter_end) != Some("PASS") {
        buf.clear();
        return false;
    }
    true
}

#[inline]
fn is_valid_vcf_filter_span(
    line: &str,
    filter_start: usize,
    filter_end: usize,
    expected_tabs: usize,
) -> bool {
    let Some(filt) = line.get(filter_start..filter_end) else {
        return false;
    };
    let Some(prev_idx) = filter_start.checked_sub(1) else {
        return false;
    };
    let Some(prefix) = line.get(..filter_start) else {
        return false;
    };
    !filt.is_empty()
        && !line.bytes().any(|b| matches!(b, b'\r' | b'\n'))
        && !filt.as_bytes().contains(&b'\t')
        && line.as_bytes().get(prev_idx) == Some(&b'\t')
        && line.as_bytes().get(filter_end) == Some(&b'\t')
        && prefix.bytes().filter(|&b| b == b'\t').count() == 6
        && line.bytes().filter(|&b| b == b'\t').count() == expected_tabs
}

#[inline]
fn replace_vcf_filter_span(
    line: &mut String,
    filter_start: usize,
    filter_end: &mut usize,
    new_filter: &str,
) {
    if line.get(filter_start..*filter_end).is_some() {
        line.replace_range(filter_start..*filter_end, new_filter);
        *filter_end = filter_start.saturating_add(new_filter.len());
    }
}

#[inline]
fn parse_r_pair_u32(tok: &str) -> Option<(u32, u32)> {
    match tok.split_once(',') {
        Some((r_s, a_s)) => Some((r_s.parse().ok()?, a_s.parse().ok()?)),
        None => Some((tok.parse().ok()?, 0)),
    }
}

#[inline]
fn extract_vcf_line_snv_orientation(
    line: &str,
    filter_start: usize,
    filter_end: usize,
) -> Option<(u8, u8, u32, u32, u32, u32)> {
    let prefix = line.get(..filter_start)?;
    let mut pcols = prefix.split('\t');
    let ref_col = pcols.nth(3)?;
    let alt_col = pcols.next()?;
    if ref_col.len() != 1 || alt_col.len() != 1 || ref_col == alt_col || alt_col == "." {
        return None;
    }
    let rb = *ref_col.as_bytes().first()?;
    let ab = *alt_col.as_bytes().first()?;
    crate::orientation::channel_index(rb, ab)?;

    let after_filter = line.get(filter_end.checked_add(1)?..)?;
    let (_info_col, fmt_and_samples) = after_filter.split_once('\t')?;
    let (fmt_col, samples_rest) = fmt_and_samples.split_once('\t')?;
    let tumor_col = samples_rest.split('\t').next()?;
    let mut r_it = tumor_col.rsplit(':');
    let fmt_col = match fmt_col.strip_suffix(":PS") {
        Some(stripped) => {
            let _ps = r_it.next()?;
            stripped
        }
        None => fmt_col,
    };
    if fmt_col.ends_with(":F1R2:F2R1:METH") {
        let _meth = r_it.next()?;
    } else if !fmt_col.ends_with(":F1R2:F2R1") {
        return None;
    }
    let f2_tok = r_it.next()?;
    let f1_tok = r_it.next()?;
    let (rf1, af1) = parse_r_pair_u32(f1_tok)?;
    let (rf2, af2) = parse_r_pair_u32(f2_tok)?;
    Some((rb, ab, rf1, rf2, af1, af2))
}

#[inline]
fn patch_vcf_line_info_obp(
    line: &mut String,
    filter_end: usize,
    obp_r: f64,
    exact_binary_half_even: bool,
) {
    let Some(info_start) = filter_end.checked_add(1) else {
        return;
    };
    let Some(after_filter) = line.get(info_start..) else {
        return;
    };
    let info_len = after_filter.find('\t').unwrap_or(after_filter.len());
    let Some(info_col) = after_filter.get(..info_len) else {
        return;
    };
    let Some(rel_obp) = info_col.rfind(";OBP=") else {
        return;
    };
    let val_rel_start = rel_obp + 5;
    let Some(after_obp) = info_col.get(val_rel_start..) else {
        return;
    };
    if !after_obp.contains(";SOB=") {
        return;
    }
    let Some(semi_off) = after_obp.find(';') else {
        return;
    };
    let val_start = info_start + val_rel_start;
    let val_end = val_start + semi_off;
    let mut new_val = String::with_capacity(12);
    push_stripped_compat(&mut new_val, obp_r, 5, exact_binary_half_even);
    if line.get(val_start..val_end) != Some(new_val.as_str()) {
        line.replace_range(val_start..val_end, new_val.as_str());
    }
}

const SINGLE_REC_FLAG_HOTSPOT: u8 = 1 << 0;
const SINGLE_REC_FLAG_DUPLEX: u8 = 1 << 1;

#[inline]
const fn pack_single_rec_flags(is_hotspot: bool, has_duplex: bool) -> u8 {
    let mut flags = 0u8;
    if is_hotspot {
        flags |= SINGLE_REC_FLAG_HOTSPOT;
    }
    if has_duplex {
        flags |= SINGLE_REC_FLAG_DUPLEX;
    }
    flags
}

/// One formatted single-sample / amplicon VCF record awaiting delayed emission
/// (`CHROM\tPOS\t.\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE`, 9 tabs).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SingleVcfRecord {
    line: String,
    filter_start: usize,
    filter_end: usize,
    pub start: i32,
    pub type_snv: bool,
    pub pre_cluster_non_amp_empty: bool,
    pub has_ampbias: bool,
    flags: u8,
}

impl SingleVcfRecord {
    #[inline]
    pub fn as_str(&self) -> &str {
        &self.line
    }

    #[inline]
    pub const fn is_hotspot(&self) -> bool {
        (self.flags & SINGLE_REC_FLAG_HOTSPOT) != 0
    }

    #[inline]
    pub const fn has_duplex(&self) -> bool {
        (self.flags & SINGLE_REC_FLAG_DUPLEX) != 0
    }

    #[inline]
    pub fn filter_str(&self) -> &str {
        self.line
            .get(self.filter_start..self.filter_end)
            .unwrap_or("")
    }

    #[inline]
    pub fn filter_offsets(&self) -> (usize, usize) {
        (self.filter_start, self.filter_end)
    }

    #[inline]
    pub fn capacity(&self) -> usize {
        self.line.capacity()
    }

    #[inline]
    pub fn is_pass(&self) -> bool {
        self.filter_str() == "PASS"
    }

    #[inline]
    pub fn is_snv(&self) -> bool {
        self.type_snv
    }

    #[inline]
    pub fn pre_cluster_empty(&self) -> bool {
        self.pre_cluster_non_amp_empty
    }

    #[inline]
    pub(crate) fn set_cluster_filter(&mut self, cluster_tag: &str) {
        replace_vcf_filter_span(
            &mut self.line,
            self.filter_start,
            &mut self.filter_end,
            cluster_tag,
        );
    }

    pub(crate) fn into_pre_vcf_drop_line(mut self) -> String {
        let next_flt = append_pre_vcf_drop_keeping_ampbias_last(self.filter_str());
        replace_vcf_filter_span(
            &mut self.line,
            self.filter_start,
            &mut self.filter_end,
            &next_flt,
        );
        self.line
    }

    #[inline]
    pub fn from_parts_checked(
        line: String,
        filter_start: usize,
        filter_end: usize,
        start: i32,
        type_snv: bool,
        pre_cluster_non_amp_empty: bool,
        has_ampbias: bool,
    ) -> Option<Self> {
        if !is_valid_vcf_filter_span(&line, filter_start, filter_end, 9) {
            return None;
        }
        Some(Self {
            line,
            filter_start,
            filter_end,
            start,
            type_snv,
            pre_cluster_non_amp_empty,
            has_ampbias,
            flags: 0,
        })
    }

    #[inline]
    pub(crate) fn with_hotspot_duplex(mut self, is_hotspot: bool, has_duplex: bool) -> Self {
        self.flags = pack_single_rec_flags(is_hotspot, has_duplex);
        self
    }

    #[inline]
    pub(crate) fn observe_learned_orientation(
        &self,
        agg: &mut crate::orientation::SampleOrientationAggregator,
    ) {
        if let Some((rb, ab, rf1, rf2, af1, af2)) =
            extract_vcf_line_snv_orientation(&self.line, self.filter_start, self.filter_end)
        {
            agg.observe_snv(rb, ab, rf1, rf2, af1, af2, self.has_duplex());
        }
    }

    pub(crate) fn patch_learned_orientation_bias(
        &mut self,
        priors: &crate::orientation::LearnedOrientationPriors,
        max_fdr: f64,
        exact_binary_half_even: bool,
    ) {
        let Some((rb, ab, rf1, rf2, af1, af2)) =
            extract_vcf_line_snv_orientation(&self.line, self.filter_start, self.filter_end)
        else {
            return;
        };
        let r_arr = [rb];
        let a_arr = [ab];
        let (Ok(ref_s), Ok(alt_s)) = (std::str::from_utf8(&r_arr), std::str::from_utf8(&a_arr))
        else {
            return;
        };
        let (obp_r, fires) = crate::orientation::evaluate_learned_obp(
            priors,
            ref_s,
            alt_s,
            rf1,
            rf2,
            af1,
            af2,
            self.has_duplex(),
            max_fdr,
            exact_binary_half_even,
        );
        patch_vcf_line_info_obp(
            &mut self.line,
            self.filter_end,
            obp_r,
            exact_binary_half_even,
        );
        if fires
            && !hotspot_exempt_from_orientation_bias(
                self.is_hotspot(),
                rf1,
                rf2,
                af1,
                af2,
                exact_binary_half_even,
            )
        {
            self.pre_cluster_non_amp_empty = false;
            let cur_flt = self.filter_str();
            if !cur_flt.split(';').any(|f| f == "OrientationBias") {
                let updated = if cur_flt == "PASS" {
                    "OrientationBias".to_string()
                } else if cur_flt == "AMPBIAS" {
                    "OrientationBias;AMPBIAS".to_string()
                } else if let Some(prefix) = cur_flt.strip_suffix(";AMPBIAS") {
                    format!("{prefix};OrientationBias;AMPBIAS")
                } else {
                    format!("{cur_flt};OrientationBias")
                };
                replace_vcf_filter_span(
                    &mut self.line,
                    self.filter_start,
                    &mut self.filter_end,
                    &updated,
                );
            }
        }
    }
}

/// Worker-produced single-sample / amplicon VCF stream event consumed by
/// [`SingleRecordStreamer`] in chromosome-sorted order (`var2vcf_valid.pl:132, 181-205, 236-244`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SingleVcfEvent {
    Skip,
    AmpBiasSnvClusterProbe { start: i32 },
    SvSplitreadFlush { cluster_probe_start: Option<i32> },
    Record(SingleVcfRecord),
}

/// Build a [`SingleVcfEvent`] on a worker thread without evaluating `Cluster{opt_c}bp`
/// (which [`SingleRecordStreamer`] evaluates on the chromosome-sorted stream) and
/// skipping `FisherExact` + `uniroot` MLE under `config.vcf_pass_only` whenever any
/// non-Fisher filter already disqualifies the call.
pub fn build_single_vcf_event(
    scratch: &mut String,
    variant: &Variant,
    region: &Region,
    config: &Config,
    amp: Option<(i32, i32, i32, bool)>,
) -> SingleVcfEvent {
    if perl_row_skipped(&variant.ref_allele) {
        scratch.clear();
        return SingleVcfEvent::Skip;
    }

    let exact_tie = config.compat.exact_binary_half_even;
    let thr = ValidThresholds::from_config(config);
    let var_type = if variant.var_type.is_empty() {
        "REF"
    } else {
        variant.var_type.as_str()
    };
    let type_snv = var_type == "SNV";
    let is_dropped_sv = sv_dropped_by_splitreads(variant, config, amp);

    if config.vcf_pass_only && !config.has_learned_orientation_bias() {
        let mut cached_nm = None;
        if has_non_fisher_valid_filter_with_nm(variant, config, &thr, amp, &mut cached_nm) {
            scratch.clear();
            return SingleVcfEvent::Skip;
        }
        let has_ampbias = compute_ampbias(amp);
        if has_ampbias {
            if thr.opt_c <= 0 || !type_snv {
                scratch.clear();
                return SingleVcfEvent::Skip;
            }
            if bias_non_fisher_precond(variant, config, exact_tie) {
                let fisher = crate::stats::FisherExact::new_with_mode(
                    variant.ref_fwd_cov,
                    variant.ref_rev_cov,
                    variant.fwd,
                    variant.rev,
                    config.fisher,
                );
                let sbf = fisher.get_p_value();
                let oddratio_str = fisher.odds_ratio_buf();
                if bias_fires_with_fisher(sbf, oddratio_str.as_str(), exact_tie) {
                    scratch.clear();
                    return SingleVcfEvent::Skip;
                }
            }
            scratch.clear();
            return SingleVcfEvent::AmpBiasSnvClusterProbe {
                start: variant.start_pos,
            };
        }
        if is_dropped_sv {
            if bias_non_fisher_precond(variant, config, exact_tie) {
                let fisher = crate::stats::FisherExact::new_with_mode(
                    variant.ref_fwd_cov,
                    variant.ref_rev_cov,
                    variant.fwd,
                    variant.rev,
                    config.fisher,
                );
                let sbf = fisher.get_p_value();
                let oddratio_str = fisher.odds_ratio_buf();
                if bias_fires_with_fisher(sbf, oddratio_str.as_str(), exact_tie) {
                    scratch.clear();
                    return SingleVcfEvent::Skip;
                }
            }
            scratch.clear();
            return SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start: type_snv.then_some(variant.start_pos),
            };
        }

        let fisher = crate::stats::FisherExact::new_with_mode(
            variant.ref_fwd_cov,
            variant.ref_rev_cov,
            variant.fwd,
            variant.rev,
            config.fisher,
        );
        let sbf = fisher.get_p_value();
        let oddratio_str = fisher.odds_ratio_buf();
        if bias_non_fisher_precond(variant, config, exact_tie)
            && bias_fires_with_fisher(sbf, oddratio_str.as_str(), exact_tie)
        {
            scratch.clear();
            return SingleVcfEvent::Skip;
        }
        let (filter_start, filter_end) = format_vcf_record_with_filter(
            scratch,
            variant,
            region,
            config,
            thr.freq,
            thr.gt_freq,
            sbf,
            oddratio_str.as_str(),
            amp,
            None,
            cached_nm,
            true,
            |out| out.push_str("PASS"),
        );
        if scratch.get(filter_start..filter_end) != Some("PASS") {
            scratch.clear();
            return SingleVcfEvent::Skip;
        }
        let line = String::from(scratch.as_str());
        return SingleVcfEvent::Record(SingleVcfRecord {
            line,
            filter_start,
            filter_end,
            start: variant.start_pos,
            type_snv,
            pre_cluster_non_amp_empty: true,
            has_ampbias: false,
            flags: pack_single_rec_flags(
                config.hotspot.is_some() && variant.is_hotspot,
                variant.duplex_cnt >= 1,
            ),
        });
    }

    // `!config.vcf_pass_only`
    if is_dropped_sv {
        let cluster_probe_start =
            if type_snv && !has_non_fisher_valid_filter(variant, config, &thr, amp) {
                let bias_fires = if bias_non_fisher_precond(variant, config, exact_tie) {
                    let fisher = crate::stats::FisherExact::new_with_mode(
                        variant.ref_fwd_cov,
                        variant.ref_rev_cov,
                        variant.fwd,
                        variant.rev,
                        config.fisher,
                    );
                    let sbf = fisher.get_p_value();
                    let oddratio_str = fisher.odds_ratio_buf();
                    bias_fires_with_fisher(sbf, oddratio_str.as_str(), exact_tie)
                } else {
                    false
                };
                (!bias_fires).then_some(variant.start_pos)
            } else {
                None
            };
        scratch.clear();
        return SingleVcfEvent::SvSplitreadFlush {
            cluster_probe_start,
        };
    }

    let fisher = crate::stats::FisherExact::new_with_mode(
        variant.ref_fwd_cov,
        variant.ref_rev_cov,
        variant.fwd,
        variant.rev,
        config.fisher,
    );
    let sbf = fisher.get_p_value();
    let oddratio_str = fisher.odds_ratio_buf();
    let pre_ob = config
        .active_orientation_bias()
        .map(|_| evaluate_orientation_bias(variant, config));
    let pre_nm = config.noise_model.map(|_| {
        crate::noise::evaluate_polymer_noise(variant, config, single_alt_is_dot(variant, config))
    });
    let mut tag_scratch = VcfFloatTagScratch::new();
    let mut filters = StackFilterList::new();
    let (pre_cluster_non_amp_empty, has_ampbias) = collect_valid_filters_into(
        &mut filters,
        &mut tag_scratch,
        variant,
        config,
        &thr,
        None,
        amp,
        sbf,
        oddratio_str.as_str(),
        pre_ob,
        pre_nm,
    );

    let (filter_start, filter_end) = format_vcf_record_with_filter(
        scratch,
        variant,
        region,
        config,
        thr.freq,
        thr.gt_freq,
        sbf,
        oddratio_str.as_str(),
        amp,
        pre_ob,
        pre_nm,
        true,
        |out| filters.write_vcf_filter_field(out),
    );
    let blacklisted = scratch
        .get(filter_start..filter_end)
        .is_some_and(|f| f.split(';').any(|t| t == "Blacklist"));
    let line = String::from(scratch.as_str());
    SingleVcfEvent::Record(SingleVcfRecord {
        line,
        filter_start,
        filter_end,
        start: variant.start_pos,
        type_snv,
        pre_cluster_non_amp_empty: pre_cluster_non_amp_empty && !blacklisted,
        has_ampbias,
        flags: pack_single_rec_flags(
            config.hotspot.is_some() && variant.is_hotspot,
            variant.duplex_cnt >= 1,
        ),
    })
}

#[inline]
fn format_cluster_tag_from_int(opt_c: i32) -> crate::types::StackBuf<80> {
    let mut buf = crate::types::StackBuf::<80>::new();
    let _ = write!(buf, "Cluster{}bp", opt_c.max(0));
    buf
}

#[inline]
fn format_cluster_tag_from_config(config: &Config) -> crate::types::StackBuf<80> {
    let mut buf = crate::types::StackBuf::<80>::new();
    match config.vcf_cluster_dist.as_ref() {
        Some(thr) => {
            let _ = buf.write_str("Cluster");
            write_vcf_int_threshold_label(&mut buf, thr, 0);
            let _ = buf.write_str("bp");
        }
        None => {
            let _ = buf.write_str("Cluster0bp");
        }
    }
    buf
}

#[inline]
fn vcf_line_has_symbolic_sv_alt(line: &str) -> bool {
    line.split('\t')
        .nth(4)
        .is_some_and(|alt| symbolic_sv_type_token(alt).is_some() || is_bnd_alt(alt))
}

/// Streaming delayed-print state machine for single-sample / amplicon VCF records
/// (`var2vcf_valid.pl:132, 181-205, 239, 242-244`).
#[derive(Debug)]
pub struct SingleRecordStreamer {
    pending: Option<SingleVcfRecord>,
    deferred_svs: Vec<SingleVcfRecord>,
    pvs: i32,
    opt_c: i32,
    pass_only: bool,
    guard_symbolic_sv: bool,
    cluster_tag: crate::types::StackBuf<80>,
}

impl SingleVcfRecord {
    #[inline]
    fn is_symbolic_sv(&self) -> bool {
        vcf_line_has_symbolic_sv_alt(&self.line)
    }

    #[inline]
    fn is_concrete_snv(&self) -> bool {
        self.type_snv && !self.is_symbolic_sv()
    }
}

impl SingleRecordStreamer {
    pub fn new(opt_c: i32) -> Self {
        Self::with_pass_only(opt_c, false)
    }

    pub fn with_pass_only(opt_c: i32, pass_only: bool) -> Self {
        Self {
            pending: None,
            deferred_svs: Vec::new(),
            pvs: 0,
            opt_c,
            pass_only,
            guard_symbolic_sv: false,
            cluster_tag: format_cluster_tag_from_int(opt_c),
        }
    }

    pub fn from_config(config: &Config) -> Self {
        Self {
            pending: None,
            deferred_svs: Vec::new(),
            pvs: 0,
            opt_c: effective_vcf_cluster_dist(config),
            pass_only: config.vcf_pass_only,
            guard_symbolic_sv: config.compat.canonical_sv_vcf_anchoring
                || config.compat.standard_dup_symbolic_alt
                || config.sv_mode.is_graph_enabled(),
            cluster_tag: format_cluster_tag_from_config(config),
        }
    }

    fn flush_pending_and_deferred<F>(&mut self, emit: &mut F) -> io::Result<()>
    where
        F: FnMut(&str) -> io::Result<()>,
    {
        if let Some(prev) = self.pending.take() {
            if !self.pass_only || prev.is_pass() {
                emit(prev.as_str())?;
            }
        }
        for sv in self.deferred_svs.drain(..) {
            if !self.pass_only || sv.is_pass() {
                emit(sv.as_str())?;
            }
        }
        Ok(())
    }

    pub fn push_event<F>(&mut self, event: SingleVcfEvent, mut emit: F) -> io::Result<()>
    where
        F: FnMut(&str) -> io::Result<()>,
    {
        match event {
            SingleVcfEvent::Skip => Ok(()),
            SingleVcfEvent::AmpBiasSnvClusterProbe { start } => {
                if i64::from(start) - i64::from(self.pvs) < i64::from(self.opt_c) {
                    if let Some(prev) = self.pending.as_mut() {
                        if !self.guard_symbolic_sv || prev.is_concrete_snv() {
                            prev.set_cluster_filter(self.cluster_tag.as_str());
                        }
                    }
                    if self.guard_symbolic_sv
                        && self.pass_only
                        && self.pending.as_ref().is_some_and(|p| !p.is_pass())
                    {
                        self.flush_pending_and_deferred(&mut emit)?;
                    }
                }
                Ok(())
            }
            SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start,
            } => {
                if let Some(start) = cluster_probe_start {
                    if i64::from(start) - i64::from(self.pvs) < i64::from(self.opt_c) {
                        if let Some(prev) = self.pending.as_mut() {
                            if !self.guard_symbolic_sv || prev.is_concrete_snv() {
                                prev.set_cluster_filter(self.cluster_tag.as_str());
                            }
                        }
                        if self.pass_only {
                            if self.guard_symbolic_sv
                                && self.pending.as_ref().is_some_and(|p| !p.is_pass())
                            {
                                self.flush_pending_and_deferred(&mut emit)?;
                            }
                            return Ok(());
                        }
                    }
                }
                let hold_snv = self.guard_symbolic_sv
                    && self.opt_c > 0
                    && self
                        .pending
                        .as_ref()
                        .is_some_and(SingleVcfRecord::is_concrete_snv);
                if !hold_snv {
                    self.flush_pending_and_deferred(&mut emit)?;
                }
                Ok(())
            }
            SingleVcfEvent::Record(mut cur) => {
                if self.guard_symbolic_sv && cur.is_symbolic_sv() {
                    if self.pass_only && !cur.is_pass() {
                        return Ok(());
                    }
                    let hold_pending_snv = self.opt_c > 0
                        && self
                            .pending
                            .as_ref()
                            .is_some_and(SingleVcfRecord::is_concrete_snv)
                        && i64::from(cur.start) - i64::from(self.pvs) < i64::from(self.opt_c);
                    if hold_pending_snv {
                        self.deferred_svs.push(cur);
                    } else {
                        self.flush_pending_and_deferred(&mut emit)?;
                        emit(cur.as_str())?;
                    }
                    return Ok(());
                }
                let cur_is_snv = if self.guard_symbolic_sv {
                    cur.is_concrete_snv()
                } else {
                    cur.is_snv()
                };
                if cur_is_snv
                    && cur.pre_cluster_empty()
                    && i64::from(cur.start) - i64::from(self.pvs) < i64::from(self.opt_c)
                {
                    if let Some(prev) = self.pending.as_mut() {
                        if !self.guard_symbolic_sv || prev.is_concrete_snv() {
                            prev.set_cluster_filter(self.cluster_tag.as_str());
                        }
                    }
                    if cur.has_ampbias {
                        let mut cur_tag = crate::types::StackBuf::<96>::new();
                        let _ = cur_tag.write_str(self.cluster_tag.as_str());
                        let _ = cur_tag.write_str(";AMPBIAS");
                        cur.set_cluster_filter(cur_tag.as_str());
                    } else {
                        cur.set_cluster_filter(self.cluster_tag.as_str());
                    }
                }
                if self.pass_only && !cur.is_pass() {
                    if self.guard_symbolic_sv && self.pending.as_ref().is_some_and(|p| !p.is_pass())
                    {
                        self.flush_pending_and_deferred(&mut emit)?;
                    }
                    return Ok(());
                }
                self.flush_pending_and_deferred(&mut emit)?;
                if cur_is_snv && cur.is_pass() {
                    self.pvs = cur.start;
                }
                self.pending = Some(cur);
                Ok(())
            }
        }
    }

    pub fn finish<F>(mut self, mut emit: F) -> io::Result<()>
    where
        F: FnMut(&str) -> io::Result<()>,
    {
        self.flush_pending_and_deferred(&mut emit)
    }
}

// ---- var2vcf_paired.pl port (somatic/paired VCF, W4.5c) ----

/// Paired-writer defaults (var2vcf_paired.pl:19-31).
const PAIRED_MIN_DEPTH: i32 = 5;
const PAIRED_VAR_DEPTH: i32 = 3;
const PAIRED_QMEAN: f64 = 22.5;
const PAIRED_MQMEAN: f64 = 0.0;
const PAIRED_PMEAN: f64 = 8.0;
const PAIRED_SN: f64 = 1.5;
const PAIRED_OPT_I: f64 = 12.0;
const PAIRED_OPT_M: f64 = 5.25;

#[inline]
fn effective_paired_pval_num(config: &Config) -> f64 {
    if !config.vcf_pval.is_finite() || config.vcf_pval < 0.0 {
        0.05
    } else if config.vcf_pval == 0.0 {
        0.0
    } else {
        config.vcf_pval
    }
}

/// Format `$PVAL` (`<= 64` ASCII bytes) for `var2vcf_paired.pl:27,86,200` onto the stack:
/// uses `config.vcf_pval_raw` verbatim when valid and consistent with `config.vcf_pval`,
/// else `write_perl_num_str(out, eff_pval)`.
fn write_vcf_pval_label<W: std::fmt::Write>(out: &mut W, config: &Config) {
    let pval = effective_paired_pval_num(config);
    if let Some(raw) = config.vcf_pval_raw.as_deref() {
        if let Ok((p_norm, norm_raw)) = crate::config::validate_vcf_pval_token(raw) {
            if p_norm.to_bits() == pval.to_bits() {
                let _ = out.write_str(norm_raw);
                return;
            }
        }
    }
    if pval.to_bits() == 0.05_f64.to_bits() {
        let _ = out.write_str("0.05");
    } else {
        write_perl_num_str(out, pval);
    }
}

/// Paired VCF header. Ports var2vcf_paired.pl:51-115 (INFO :60-75,
/// FILTER :76-93, FORMAT :94-112, two-sample #CHROM :115 with `-N` split
/// :45-48 and whitespace→underscore :49).
pub fn print_paired_vcf_header<W: Write>(
    w: &mut W,
    config: &Config,
    bam_chrom_lengths: &HashMap<String, usize>,
) -> io::Result<()> {
    let contigs = prevalidate_vcf_header_contigs(config, bam_chrom_lengths)?;
    print_paired_vcf_header_with_contigs(w, config, &contigs)
}

pub(crate) fn print_paired_vcf_header_with_contigs<W: Write>(
    w: &mut W,
    config: &Config,
    contigs: &[(String, Option<u64>)],
) -> io::Result<()> {
    let neutral = crate::orientation::LearnedOrientationPriors::neutral();
    let default_prior = config.has_learned_orientation_bias().then_some(&neutral);
    print_paired_vcf_header_with_contigs_and_prior(w, config, contigs, default_prior)
}

pub(crate) fn print_paired_vcf_header_with_contigs_and_prior<W: Write>(
    w: &mut W,
    config: &Config,
    contigs: &[(String, Option<u64>)],
    orientation_prior: Option<&crate::orientation::LearnedOrientationPriors>,
) -> io::Result<()> {
    const PAIRED_INFO_TAIL: &[&str] = &[
        r#"##INFO=<ID=SHIFT3,Number=1,Type=Integer,Description="No. of bases to be shifted to 3 prime for deletions due to alternative alignment">"#,
        r#"##INFO=<ID=MSI,Number=1,Type=Float,Description="MicroSatellite. > 1 indicates MSI">"#,
        r#"##INFO=<ID=MSILEN,Number=1,Type=Float,Description="MSI unit repeat length in bp">"#,
        r#"##INFO=<ID=SSF,Number=1,Type=Float,Description="P-value">"#,
        r#"##INFO=<ID=SOR,Number=1,Type=Float,Description="Odds ratio">"#,
        r#"##INFO=<ID=LSEQ,Number=1,Type=String,Description="5' flanking seq">"#,
        r#"##INFO=<ID=RSEQ,Number=1,Type=String,Description="3' flanking seq">"#,
        r#"##INFO=<ID=STATUS,Number=1,Type=String,Description="Somatic or germline status">"#,
        r#"##INFO=<ID=P0.01Likely,Number=0,Type=Flag,Description="Likely candidate but p-value > 0.01/5**vd2 (means the evidence in tumor sample might be weak, e.g. small diff in AF)">"#,
        r#"##INFO=<ID=InDelLikely,Number=0,Type=Flag,Description="Likely indels more than 2bp are not considered somatic (weak evidence of presence in normal samples)">"#,
    ];
    const PAIRED_FORMAT_TAIL: &[&str] = &[
        r#"##FORMAT=<ID=ALD,Number=2,Type=Integer,Description="Variant forward, reverse reads">"#,
        r#"##FORMAT=<ID=RD,Number=2,Type=Integer,Description="Reference forward, reverse reads">"#,
        r#"##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">"#,
        r#"##FORMAT=<ID=ADJAF,Number=1,Type=Float,Description="Adjusted AF for indels due to local realignment">"#,
        r#"##FORMAT=<ID=BIAS,Number=2,Type=String,Description="Strand Bias Info">"#,
        r#"##FORMAT=<ID=PMEAN,Number=1,Type=Float,Description="The mean distance to the nearest 5 or 3 prime read end (whichever is closer) in all reads that support the variant call">"#,
        r#"##FORMAT=<ID=PSTD,Number=1,Type=Float,Description="Position STD in reads">"#,
        r#"##FORMAT=<ID=QUAL,Number=1,Type=Float,Description="Mean quality score in reads">"#,
        r#"##FORMAT=<ID=QSTD,Number=1,Type=Float,Description="Quality score STD in reads">"#,
        r#"##FORMAT=<ID=SBF,Number=1,Type=Float,Description="Strand Bias Fisher p-value">"#,
        r#"##FORMAT=<ID=ODDRATIO,Number=1,Type=Float,Description="Strand Bias Odds ratio">"#,
        r#"##FORMAT=<ID=MQ,Number=1,Type=Integer,Description="Mean Mapping Quality">"#,
        r#"##FORMAT=<ID=SN,Number=1,Type=Float,Description="Signal to noise">"#,
        r#"##FORMAT=<ID=HIAF,Number=1,Type=Float,Description="Allele frequency using only high quality bases">"#,
        r#"##FORMAT=<ID=NM,Number=1,Type=Float,Description="Mean mismatches in reads">"#,
    ];

    let paired_amp_hdr = config.compat.paired_somatic_amplicon
        && config.amplicon.is_some()
        && config.region.is_none();

    write_common_vcf_header_prefix(w, config, contigs, orientation_prior)?;
    for line in PAIRED_INFO_TAIL {
        writeln!(w, "{line}")?;
    }
    if paired_amp_hdr {
        for line in AMPLICON_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if (config.compat.sv_downstream_vcf_interop || config.sv_mode.is_graph_enabled())
        && !paired_amp_hdr
    {
        for line in PAIRED_SV_SUPPORT_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.compat.canonical_sv_vcf_anchoring
        || config.compat.sv_downstream_vcf_interop
        || config.sv_mode.is_graph_enabled()
    {
        // Note: `##INFO=<ID=END,...>` is already emitted by `write_common_vcf_header_prefix`.
        writeln!(
            w,
            "{}",
            if config.sv_mode.is_graph_enabled() {
                SVTYPE_INFO_HEADER_GRAPH
            } else {
                SVTYPE_INFO_HEADER
            }
        )?;
        writeln!(
            w,
            "{}",
            if config.compat.sv_downstream_vcf_interop {
                SVLEN_INFO_HEADER_INTEROP
            } else {
                SVLEN_INFO_HEADER_LEGACY
            }
        )?;
    }
    if config.sv_mode.is_graph_enabled() {
        for line in GRAPH_BND_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.sv_tandem_repeats.is_some()
        || config
            .sv_tracks
            .as_deref()
            .is_some_and(crate::sv_tracks::SvTracks::has_tandem_repeats)
    {
        writeln!(w, "{}", crate::sv_tracks::SV_TRF_INFO_HEADER)?;
    }
    if !config.sv_rmsk.is_empty()
        || config
            .sv_tracks
            .as_deref()
            .is_some_and(crate::sv_tracks::SvTracks::has_rmsk)
    {
        writeln!(w, "{}", crate::sv_tracks::SV_RMSK_INFO_HEADER)?;
    }
    if let Some(ob) = config.active_orientation_bias() {
        write_orientation_bias_info_headers(w, ob)?;
    }
    if config.effective_long_read_mode() {
        for line in HAPLOTYPE_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.hybrid_active() {
        write_hybrid_header_tag(w, config)?;
        for line in HYBRID_INFO_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.methylation {
        writeln!(w, "{DMETH_INFO_HEADER}")?;
    }
    if config.noise_model.is_some() {
        writeln!(w, "{ERRP_INFO_HEADER}")?;
    }
    if config.hotspot.is_some() {
        writeln!(w, "{HOTSPOT_INFO_HEADER}")?;
    }

    // ports var2vcf_paired.pl:76-93 (zero heap String allocations)
    let mut s_q = crate::types::StackBuf::<64>::new();
    let mut s_mapq = crate::types::StackBuf::<64>::new();
    let mut s_p = crate::types::StackBuf::<64>::new();
    let mut s_sn = crate::types::StackBuf::<64>::new();
    let mut s_d = crate::types::StackBuf::<64>::new();
    let mut s_v = crate::types::StackBuf::<64>::new();
    let mut s_msi = crate::types::StackBuf::<64>::new();
    let mut s_c = crate::types::StackBuf::<64>::new();
    let mut s_pval = crate::types::StackBuf::<64>::new();

    let qmean = header_float_label(config.vcf_qmean.as_ref(), "22.5", PAIRED_QMEAN, &mut s_q);
    let mqmean = header_float_label(config.vcf_mapq.as_ref(), "0", PAIRED_MQMEAN, &mut s_mapq);
    let pmean = header_float_label(config.vcf_pmean.as_ref(), "8", PAIRED_PMEAN, &mut s_p);
    let sn = header_float_label(config.vcf_sn.as_ref(), "1.5", PAIRED_SN, &mut s_sn);
    let min_depth = header_int_label(
        config.vcf_min_depth.as_ref(),
        "5",
        PAIRED_MIN_DEPTH,
        &mut s_d,
    );
    let min_vd = header_int_label(config.vcf_min_vd.as_ref(), "3", PAIRED_VAR_DEPTH, &mut s_v);
    let opt_i = header_float_label(config.vcf_msi.as_ref(), "12", PAIRED_OPT_I, &mut s_msi);
    let opt_c = header_int_label(config.vcf_cluster_dist.as_ref(), "0", 0, &mut s_c);
    write_vcf_pval_label(&mut s_pval, config);
    let pval_lbl = s_pval.as_str();

    write_common_vcf_filter_prefix(w, qmean, mqmean, pmean, sn)?;
    writeln!(
        w,
        r#"##FILTER=<ID=MAF0.05,Description="Matched sample has AF > 0.05, thus not somatic">"#
    )?;
    write_common_vcf_depth_af_filters(w, config, min_depth, min_vd, true)?;
    writeln!(
        w,
        r#"##FILTER=<ID=P{pval_lbl},Description="Not significant with p-value > {pval_lbl}">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=DIFF0.2,Description="Non-somatic or LOH and allele frequency difference < 0.2">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=MSI{opt_i},Description="Variant in MSI region with {opt_i} non-monomer MSI or 12 monomer MSI">"#
    )?;
    if !config.effective_long_read_mode() || config.vcf_max_nm.is_some() {
        let mut s_nm = crate::types::StackBuf::<64>::new();
        let opt_m = header_float_label(config.vcf_max_nm.as_ref(), "5.25", PAIRED_OPT_M, &mut s_nm);
        writeln!(
            w,
            r#"##FILTER=<ID=NM{opt_m},Description="Mean mismatches in reads >= {opt_m}, thus likely false positive">"#
        )?;
    }
    writeln!(
        w,
        r#"##FILTER=<ID=InGap,Description="The somatic variant is in the deletion gap, thus likely false positive">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=InIns,Description="The somatic variant is adjacent to an insertion variant">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=Cluster{opt_c}bp,Description="Two somatic variants are within {opt_c} bp">"#
    )?;
    writeln!(
        w,
        r#"##FILTER=<ID=LongAT,Description="The somatic variant is flanked by long A/T (>=14)">"#
    )?;
    if paired_amp_hdr {
        writeln!(w, "{AMPLICON_FILTER_HEADER}")?;
    }
    if let Some(ob) = config.active_orientation_bias() {
        if ob.filter_enabled() {
            write_orientation_bias_filter_header(w, ob)?;
        }
    }
    if config.effective_long_read_mode() {
        writeln!(w, "{HAP_BIAS_FILTER_HEADER}")?;
    }
    if config.hybrid_active() {
        for line in HYBRID_FILTER_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if let Some(nm) = config.noise_model {
        if !nm.annotate_only {
            write_polymer_noise_filter_header(w, nm)?;
        }
    }
    if config.sv_mode.is_graph_enabled() {
        for line in GRAPH_BND_FILTER_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.sv_blacklist.is_some()
        || config
            .sv_tracks
            .as_deref()
            .is_some_and(crate::sv_tracks::SvTracks::has_blacklist)
    {
        writeln!(w, "{}", crate::sv_tracks::SV_BLACKLIST_FILTER_HEADER)?;
    }
    if config.pre_vcf_drop_enabled() {
        writeln!(w, "{}", crate::pre_vcf_audit::PRE_VCF_DROP_FILTER_HEADER)?;
    }

    // ports var2vcf_paired.pl:94-112
    for line in COMMON_FORMAT_PREFIX_4.iter().chain(PAIRED_FORMAT_TAIL) {
        writeln!(w, "{line}")?;
    }
    if config.active_orientation_bias().is_some() {
        for line in ORIENTATION_BIAS_FORMAT_HEADERS {
            writeln!(w, "{line}")?;
        }
    }
    if config.methylation {
        writeln!(w, "{METH_FORMAT_HEADER}")?;
    }
    if config.effective_long_read_mode() {
        writeln!(w, "{PS_FORMAT_HEADER}")?;
    }
    if config.compat.canonical_sv_vcf_anchoring || config.compat.sv_downstream_vcf_interop {
        for line in CANONICAL_SV_ALT_HEADERS {
            writeln!(w, "{line}")?;
        }
        if config.compat.sv_downstream_vcf_interop {
            writeln!(w, "{INS_SV_ALT_HEADER}")?;
        }
    }

    // ports var2vcf_paired.pl:43-49,115 — sample names; Perl `split` keeps only the
    // first two fields and drops trailing empties, so `-N A|B|C` names `A` and `B`.
    let mut sample_fields = config.sample.split('|');
    let sample = sample_fields.next().unwrap_or_default();
    let samplem = match sample_fields.next() {
        Some(m) if !m.is_empty() => m.to_string(),
        _ => format!("{sample}-match"),
    };
    let sample_hdr = sample.replace(|c: char| c != ' ' && c.is_whitespace(), "_");
    let samplem_hdr = samplem.replace(|c: char| c != ' ' && c.is_whitespace(), "_");
    writeln!(
        w,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\t{}",
        sample_hdr, samplem_hdr
    )?;

    Ok(())
}

/// One formatted paired record awaiting the delayed print.
///
/// Stores the entire VCF row (`CHROM\tPOS\t.\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL`)
/// in a single contiguous [`String`] with byte offsets `[filter_start..filter_end]`
/// pointing to the `FILTER` column.
#[derive(Debug, Clone)]
pub struct PairedVcfRecord {
    line: String,
    filter_start: usize,
    filter_end: usize,
    /// Raw start (for the Cluster rule :229 and pvs tracking :245).
    pub(crate) start: i32,
    pub(crate) type_snv: bool,
    /// Whether STATUS matches /Somatic/ (Cluster-rule precondition).
    pub(crate) status_somatic: bool,
    pub is_hotspot: bool,
    pub has_duplex: bool,
}

impl PairedVcfRecord {
    /// Full tab-delimited paired VCF line (without trailing newline).
    #[inline]
    pub fn as_str(&self) -> &str {
        &self.line
    }

    /// `FILTER` column slice (`"PASS"` or `;`-joined filter tags).
    #[inline]
    pub fn filter_str(&self) -> &str {
        self.line
            .get(self.filter_start..self.filter_end)
            .unwrap_or("")
    }

    /// Returns `true` when the `FILTER` column equals `"PASS"`.
    #[inline]
    pub fn is_pass(&self) -> bool {
        self.filter_str() == "PASS"
    }

    #[inline]
    pub(crate) fn capacity(&self) -> usize {
        self.line.capacity()
    }

    #[inline]
    pub(crate) fn filter_offsets(&self) -> (usize, usize) {
        (self.filter_start, self.filter_end)
    }

    #[inline]
    pub(crate) fn set_cluster_filter(&mut self, cluster_tag: &str) {
        replace_vcf_filter_span(
            &mut self.line,
            self.filter_start,
            &mut self.filter_end,
            cluster_tag,
        );
    }

    pub(crate) fn into_pre_vcf_drop_line(mut self) -> String {
        let next_flt = append_pre_vcf_drop_keeping_ampbias_last(self.filter_str());
        replace_vcf_filter_span(
            &mut self.line,
            self.filter_start,
            &mut self.filter_end,
            &next_flt,
        );
        self.line
    }

    #[inline]
    pub(crate) fn from_parts_checked(
        line: String,
        filter_start: usize,
        filter_end: usize,
        start: i32,
        type_snv: bool,
        status_somatic: bool,
    ) -> Option<Self> {
        if !is_valid_vcf_filter_span(&line, filter_start, filter_end, 10) {
            return None;
        }
        Some(Self {
            line,
            filter_start,
            filter_end,
            start,
            type_snv,
            status_somatic,
            is_hotspot: false,
            has_duplex: false,
        })
    }

    #[inline]
    pub(crate) fn with_hotspot_duplex(mut self, is_hotspot: bool, has_duplex: bool) -> Self {
        self.is_hotspot = is_hotspot;
        self.has_duplex = has_duplex;
        self
    }

    #[inline]
    pub(crate) fn observe_learned_orientation(
        &self,
        agg: &mut crate::orientation::SampleOrientationAggregator,
    ) {
        if let Some((rb, ab, rf1, rf2, af1, af2)) =
            extract_vcf_line_snv_orientation(&self.line, self.filter_start, self.filter_end)
        {
            agg.observe_snv(rb, ab, rf1, rf2, af1, af2, self.has_duplex);
        }
    }

    pub(crate) fn patch_learned_orientation_bias(
        &mut self,
        priors: &crate::orientation::LearnedOrientationPriors,
        max_fdr: f64,
        exact_binary_half_even: bool,
    ) {
        let Some((rb, ab, rf1, rf2, af1, af2)) =
            extract_vcf_line_snv_orientation(&self.line, self.filter_start, self.filter_end)
        else {
            return;
        };
        let r_arr = [rb];
        let a_arr = [ab];
        let (Ok(ref_s), Ok(alt_s)) = (std::str::from_utf8(&r_arr), std::str::from_utf8(&a_arr))
        else {
            return;
        };
        let (obp_r, fires) = crate::orientation::evaluate_learned_obp(
            priors,
            ref_s,
            alt_s,
            rf1,
            rf2,
            af1,
            af2,
            self.has_duplex,
            max_fdr,
            exact_binary_half_even,
        );
        patch_vcf_line_info_obp(
            &mut self.line,
            self.filter_end,
            obp_r,
            exact_binary_half_even,
        );
        if fires
            && self.status_somatic
            && !hotspot_exempt_from_orientation_bias(
                self.is_hotspot,
                rf1,
                rf2,
                af1,
                af2,
                exact_binary_half_even,
            )
        {
            let cur_flt = self.filter_str();
            if !cur_flt.split(';').any(|f| f == "OrientationBias") {
                let updated = if cur_flt == "PASS" {
                    "OrientationBias".to_string()
                } else {
                    format!("{cur_flt};OrientationBias")
                };
                replace_vcf_filter_span(
                    &mut self.line,
                    self.filter_start,
                    &mut self.filter_end,
                    &updated,
                );
            }
        }
    }
}

/// Perl numification of non-numeric strings ("NA" → 0, with warning).
fn perl_num(s: &str) -> f64 {
    s.parse().unwrap_or(0.0)
}

/// Odds-ratio transform for per-sample fields. Ports var2vcf_paired.pl:146-155:
/// "Inf" → 0; (0,1) → sprintf("%.2f", 1/x). Returns (string, numeric-after-format);
/// the numeric form feeds the Bias comparisons (:175/:186).
fn paired_or_transform(raw: &str) -> (crate::types::StackBuf<32>, f64) {
    let mut s = crate::types::StackBuf::<32>::new();
    if raw == "Inf" {
        let _ = s.write_str("0");
        return (s, 0.0);
    }
    let x = perl_num(raw);
    if x < 1.0 && x > 0.0 {
        let _ = write!(s, "{:.2}", crate::types::round_half_even(1.0 / x, 2));
        let v = s.as_str().parse::<f64>().unwrap_or(0.0);
        (s, v)
    } else {
        let _ = s.write_str(raw);
        (s, x)
    }
}

/// BIAS field transform. Ports var2vcf_paired.pl:222-225: ";" → ","; bare "0" → "0,0".
#[inline]
fn push_paired_bias(buf: &mut String, bias: &str) {
    if bias == "0" {
        buf.push_str("0,0");
    } else {
        for c in bias.chars() {
            buf.push(if c == ';' { ',' } else { c });
        }
    }
}

/// GT formula shared by both samples. Ports var2vcf_paired.pl:220-221.
fn paired_gt(af: f64, freq: f64, gt_freq: f64) -> &'static str {
    if 1.0 - af < gt_freq {
        "1/1"
    } else if af >= 0.5 {
        "1/0"
    } else if af >= freq {
        "0/1"
    } else {
        "0/0"
    }
}

/// Record QUAL column. Ports var2vcf_paired.pl:228 —
/// `int(log($vd1)/log(2) * $qual1)` on the sample chosen by `$vd1 > $vd2`
/// (ties take the normal side), where qual1/qual2 are the table cells printed
/// at HALF_EVEN 1dp — pass the already-rounded values. Perl lacks a zero guard;
/// both-zero cannot occur for emitted records (placeholders always keep one
/// real side), guarded to 0.
/// Under Switch 23 (`bcbio/bcbio-nextgen#1704`), clamps `q.max(0.0)` and `QUAL >= 0`.
fn paired_qual_col(vd1: i32, qual1: f64, vd2: i32, qual2: f64, nonnegative_means: bool) -> i32 {
    let (vd, q) = if vd1 > vd2 {
        (vd1, qual1)
    } else {
        (vd2, qual2)
    };
    if vd <= 0 {
        0
    } else {
        let q = if nonnegative_means { q.max(0.0) } else { q };
        let raw_qual = ((vd as f64).ln() / std::f64::consts::LN_2 * q) as i32;
        if nonnegative_means {
            raw_qual.max(0)
        } else {
            raw_qual
        }
    }
}

#[derive(Clone, Copy)]
struct PairedSampleFmtOpts {
    fisher: bool,
    exact_binary_half_even: bool,
    continuous_pstd_qstd: bool,
    emit_vd_ad: bool,
    orientation_bias: bool,
    methylation: bool,
    emit_ps: bool,
}

/// Append one per-sample FORMAT column directly into `buf` without clearing it.
/// Ports var2vcf_paired.pl:240-241.
fn push_paired_sample_field(
    buf: &mut String,
    v: &crate::variations::Variant,
    gt: &str,
    sbf: f64,
    oddratio: &(impl std::ops::Deref<Target = str>, f64),
    ps: Option<u32>,
    opts: PairedSampleFmtOpts,
) {
    let exact_binary_half_even = opts.exact_binary_half_even;
    let fisher = opts.fisher;
    let mq = crate::types::round_half_even_compat(
        crate::types::round_half_even_compat(v.mean_mapping_quality, 1, exact_binary_half_even),
        0,
        exact_binary_half_even,
    );
    buf.push_str(gt);
    buf.push(':');
    crate::util::push_i32(buf, v.total_pos_cov);
    buf.push(':');
    crate::util::push_i32(buf, v.pos_coverage);
    buf.push(':');
    crate::util::push_i32(buf, v.fwd);
    buf.push(',');
    crate::util::push_i32(buf, v.rev);
    buf.push(':');
    crate::util::push_i32(buf, v.ref_fwd_cov);
    buf.push(',');
    crate::util::push_i32(buf, v.ref_rev_cov);
    buf.push(':');
    crate::util::push_i64(buf, i64::from(v.ref_fwd_cov) + i64::from(v.ref_rev_cov));
    if opts.emit_vd_ad {
        buf.push(',');
        crate::util::push_i32(buf, v.pos_coverage);
    }
    buf.push(':');
    push_vcf_rounded(buf, fisher, v.frequency, 4, exact_binary_half_even);
    buf.push(':');
    push_paired_bias(buf, &v.bias);
    buf.push(':');
    push_vcf_rounded(buf, fisher, v.mean_position, 1, exact_binary_half_even);
    buf.push(':');
    if opts.continuous_pstd_qstd {
        push_vcf_rounded(
            buf,
            fisher,
            clean_nonneg_sd(v.pstd_sd),
            1,
            exact_binary_half_even,
        );
    } else {
        buf.push(if v.pstd { '1' } else { '0' });
    }
    buf.push(':');
    push_vcf_rounded(buf, fisher, v.mean_quality, 1, exact_binary_half_even);
    buf.push(':');
    if opts.continuous_pstd_qstd {
        push_vcf_rounded(
            buf,
            fisher,
            clean_nonneg_sd(v.qstd_sd),
            1,
            exact_binary_half_even,
        );
    } else {
        buf.push(if v.qstd { '1' } else { '0' });
    }
    buf.push(':');
    push_vcf_rounded(buf, fisher, sbf, 5, exact_binary_half_even);
    buf.push(':');
    buf.push_str(&oddratio.0);
    buf.push(':');
    let _ = write!(buf, "{:.0}", mq);
    buf.push(':');
    push_vcf_rounded(buf, fisher, v.hq_lq_ratio, 3, exact_binary_half_even);
    buf.push(':');
    push_vcf_rounded(buf, fisher, v.hi_freq, 4, exact_binary_half_even);
    buf.push(':');
    push_vcf_rounded(buf, fisher, v.extra_freq, 4, exact_binary_half_even);
    buf.push(':');
    if v.nm > 0.0 {
        push_vcf_rounded(buf, fisher, v.nm, 1, exact_binary_half_even);
    } else {
        buf.push('0');
    }
    if opts.orientation_bias {
        buf.push(':');
        crate::util::push_i32(buf, v.ref_f1r2.max(0));
        if opts.emit_vd_ad {
            buf.push(',');
            crate::util::push_i32(buf, v.f1r2.max(0));
        }
        buf.push(':');
        crate::util::push_i32(buf, v.ref_f2r1.max(0));
        if opts.emit_vd_ad {
            buf.push(',');
            crate::util::push_i32(buf, v.f2r1.max(0));
        }
    }
    if opts.methylation {
        push_sample_meth_field(buf, v, opts.emit_vd_ad, exact_binary_half_even);
    }
    if opts.emit_ps {
        push_sample_ps_field(buf, ps);
    }
}

/// Per-sample FORMAT string, written into `buf` (cleared first).
/// Ports var2vcf_paired.pl:240-241.
#[cfg(test)]
fn paired_sample_field_into(
    buf: &mut String,
    v: &crate::variations::Variant,
    gt: &str,
    sbf: f64,
    oddratio: &(impl std::ops::Deref<Target = str>, f64),
    fisher: bool,
) {
    buf.clear();
    // 192 B covers the 21-field sample column at typical widths; longer
    // alleles regrow once and the capacity is retained across rows.
    buf.reserve(192);
    push_paired_sample_field(
        buf,
        v,
        gt,
        sbf,
        oddratio,
        None,
        PairedSampleFmtOpts {
            fisher,
            exact_binary_half_even: false,
            continuous_pstd_qstd: false,
            emit_vd_ad: true,
            orientation_bias: false,
            methylation: false,
            emit_ps: false,
        },
    );
}

static ZERO_VARIANT: std::sync::OnceLock<crate::variations::Variant> = std::sync::OnceLock::new();

/// Format one somatic variant into a paired VCF record.
/// Ports var2vcf_paired.pl:127-242 field-by-field. The delayed-print /
/// Cluster state machine lives in `finish_paired_records`.
pub fn format_paired_vcf_record(
    sv: &crate::postprocess::somatic::SomaticVariant,
    chr: &str,
    config: &Config,
) -> PairedVcfRecord {
    format_paired_vcf_record_inner(sv, chr, config, true)
}

fn format_paired_vcf_record_inner(
    sv: &crate::postprocess::somatic::SomaticVariant,
    chr: &str,
    config: &Config,
    apply_sv_blacklist: bool,
) -> PairedVcfRecord {
    let v1 = &sv.variant1;
    let v2 = sv
        .variant2
        .as_ref()
        .unwrap_or_else(|| ZERO_VARIANT.get_or_init(crate::variations::Variant::new));

    // Fisher values exactly as somatic_61 computes them (matches the oracle's
    // testsomatic.R / --fisher columns; degenerate all-zero tables give p=1/OR=0
    // in both R and our FisherExact — verified empirically in vardict-oracle).
    let fisher1 = crate::stats::FisherExact::new_with_mode(
        v1.ref_fwd_cov,
        v1.ref_rev_cov,
        v1.fwd,
        v1.rev,
        config.fisher,
    );
    let p1 = fisher1.get_p_value();
    let or1 = paired_or_transform(&fisher1.odds_ratio_buf());

    let fisher2 = crate::stats::FisherExact::new_with_mode(
        v2.ref_fwd_cov,
        v2.ref_rev_cov,
        v2.fwd,
        v2.rev,
        config.fisher,
    );
    let p2 = fisher2.get_p_value();
    let or2 = paired_or_transform(&fisher2.odds_ratio_buf());

    let tref = (i64::from(v1.total_pos_cov) - i64::from(v1.pos_coverage))
        .clamp(0, i64::from(i32::MAX)) as i32;
    let rref = (i64::from(v2.total_pos_cov) - i64::from(v2.pos_coverage))
        .clamp(0, i64::from(i32::MAX)) as i32;
    let fisher_total = crate::stats::FisherExact::new_with_mode(
        v1.pos_coverage,
        tref,
        v2.pos_coverage,
        rref,
        config.fisher,
    );
    // min(greater, less), mirroring testsomatic.R's alternative selection (:31-43).
    let ptot = fisher_total
        .get_p_value_greater()
        .min(fisher_total.get_p_value_less());
    // Total oddratio: Inf→0 only, no reciprocal (:143-145).
    let otot_raw = fisher_total.odds_ratio_buf();
    let sor_str: &str = if otot_raw.as_str() == "Inf" {
        "0"
    } else {
        otot_raw.as_str()
    };

    // Filter comparisons run against table-rounded values: the oracle pipeline
    // formats through the .var table before Perl numifies, so compare at table
    // precision.
    let exact_tie = config.compat.exact_binary_half_even;
    let dp1 = v1.total_pos_cov;
    let vd1 = v1.pos_coverage;
    let dp2 = v2.total_pos_cov;
    let vd2 = v2.pos_coverage;
    let af1 = crate::types::round_half_even_compat(v1.frequency, 4, exact_tie);
    let af2 = crate::types::round_half_even_compat(v2.frequency, 4, exact_tie);
    let qual1 = crate::types::round_half_even_compat(v1.mean_quality, 1, exact_tie);
    let qual2 = crate::types::round_half_even_compat(v2.mean_quality, 1, exact_tie);

    let var_type: &str = if v1.var_type.is_empty() {
        "REF" // :139
    } else {
        &v1.var_type
    };
    let status = &sv.status;

    // endVariant supplies shift3/msi/msint/lseq/rseq (= table columns 48-52).
    let end_var = if sv.end_is_variant2 {
        sv.variant2.as_ref().unwrap_or(v1)
    } else {
        v1
    };

    let active_amp = if config.compat.paired_somatic_amplicon {
        if sv.end_is_variant2 && sv.tumor_amplicon.is_none_or(|t| t.gdamp == 0) {
            sv.normal_amplicon.or(sv.tumor_amplicon)
        } else {
            sv.tumor_amplicon.or(sv.normal_amplicon)
        }
    } else {
        None
    };
    let amp_tuple = active_amp.map(|a| (a.gdamp, a.tlamp, a.ncamp, a.ampflag));

    let eff_min_depth = config.vcf_min_depth.as_ref().map_or(PAIRED_MIN_DEPTH, |t| {
        sanitize_nonneg_i32(t.value, PAIRED_MIN_DEPTH)
    });
    let eff_min_vd = config.vcf_min_vd.as_ref().map_or(PAIRED_VAR_DEPTH, |t| {
        sanitize_nonneg_i32(t.value, PAIRED_VAR_DEPTH)
    });
    let eff_af_thr = ResolvedAfThreshold::from_config(config, true);
    let eff_freq = eff_af_thr.value;
    let eff_pmean = config
        .vcf_pmean
        .as_ref()
        .map_or(PAIRED_PMEAN, |t| sanitize_nonneg_f64(t.value, PAIRED_PMEAN));
    let eff_qmean = config
        .vcf_qmean
        .as_ref()
        .map_or(PAIRED_QMEAN, |t| sanitize_nonneg_f64(t.value, PAIRED_QMEAN));
    let eff_mapq = config.vcf_mapq.as_ref().map_or(PAIRED_MQMEAN, |t| {
        sanitize_nonneg_f64(t.value, PAIRED_MQMEAN)
    });
    let eff_sn = config
        .vcf_sn
        .as_ref()
        .map_or(PAIRED_SN, |t| sanitize_nonneg_f64(t.value, PAIRED_SN));
    let eff_nm: Option<f64> = match config.vcf_max_nm.as_ref() {
        Some(t) => Some(sanitize_nonneg_f64(t.value, PAIRED_OPT_M)),
        None if config.effective_long_read_mode() => None,
        None => Some(PAIRED_OPT_M),
    };
    let eff_msi = config
        .vcf_msi
        .as_ref()
        .map_or(PAIRED_OPT_I, |t| sanitize_nonneg_f64(t.value, PAIRED_OPT_I));
    let eff_gt_freq = effective_gt_freq(config);
    // Issue #220: `var2vcf_paired.pl:168` has no `-P` pSTD opt-out. Under Switch 57
    // honor the unified `--no-pstd-filter` / preset seed for the tumor tag; frozen
    // profiles keep the unconditional upstream behavior. The `normal_clean` pSTD term
    // is deliberately left upstream because it also gates the PolymerNoise context.
    let paired_pstd_gate = !config.compat.paired_pstd_respects_vcf_filter || config.vcf_pstd_filter;

    // Normal depth & quality filters (:162-163, :177-183); Q gate dead at MQMEAN=0,
    // kept for fidelity. Without -M (`!config.vcf_paired_strict`), a fully clean NORMAL
    // (`normal_clean == true`) unconditionally overrides any non-PASS FILTER to "PASS"
    // (:217-219), so check `normal_clean` first and short-circuit all tumor/Bias/MSI
    // filter evaluation. With -M (`config.vcf_paired_strict`), germline rescue is disabled.
    let normal_clean = !config.vcf_paired_strict
        && !(dp2 < eff_min_depth
            || vd2 < eff_min_vd
            || af2 < eff_freq
            || crate::types::round_half_even_compat(v2.mean_position, 1, exact_tie) < eff_pmean
            || (amp_tuple.is_none() && !v2.pstd && vd2 < eff_min_depth)
            || qual2 < eff_qmean
            || crate::types::round_half_even_compat(v2.mean_mapping_quality, 1, exact_tie)
                < eff_mapq
            || crate::types::round_half_even_compat(v2.hq_lq_ratio, 3, exact_tie) < eff_sn
            || eff_nm.is_some_and(|max_nm| {
                crate::types::round_half_even_compat(
                    if v2.nm > 0.0 { v2.nm } else { 0.0 },
                    1,
                    exact_tie,
                ) >= max_nm
            }));

    let dot_alt_compat = config.compat.strict_vcf_ad_number_r
        || config.compat.omit_nonsv_vcf_end
        || config.compat.canonical_vcf_gt;
    let v1_var_allele: &str = if config.pileup
        && config.compat.pileup_preserve_shifted_ref
        && dot_alt_compat
        && !v1.ref_allele.is_empty()
        && v1.ref_allele == v1.var_allele
        && v1.pos_coverage == 0
    {
        "."
    } else {
        &v1.var_allele
    };
    let alt_is_dot = dot_alt_compat && v1_var_allele == ".";

    let paired_arb = if config.hybrid_active() && !alt_is_dot && vd1 > 0 {
        match (config.hybrid_plan.as_deref(), v1.plat_stats.as_deref()) {
            (Some(plan), Some(stats)) if plan.active => {
                let hs_opt = config.hotspot.as_ref().filter(|_| v1.is_hotspot);
                let eff_freq_v1 = match hs_opt {
                    Some(hs) => hs.min_af.min(eff_freq),
                    None => eff_freq,
                };
                Some(crate::hybrid::evaluate_hybrid_arbitration(
                    plan,
                    stats,
                    &v1.ref_allele,
                    v1_var_allele,
                    crate::types::round_half_even_compat(end_var.msi, 3, exact_tie),
                    end_var.msint,
                    end_var.own_msi,
                    sanitize_nonneg_f64(v1.frequency, 0.0),
                    eff_freq_v1,
                    eff_mapq,
                    eff_gt_freq,
                    hs_opt.is_some(),
                    config,
                ))
            }
            _ => None,
        }
    } else {
        None
    };
    let mut p_likely = false;
    let mut indel_likely = false;
    let mut tag_scratch = VcfFloatTagScratch::new();
    let mut filters = StackFilterList::new();
    if !normal_clean {
        let [s_f, s_p, s_q, s_mapq, s_sn, s_nm, s_msi, s_pval] = &mut tag_scratch.slots;
        let [s_d, s_v, _s_cluster] = &mut tag_scratch.int_slots;
        let pmean1 = crate::types::round_half_even_compat(v1.mean_position, 1, exact_tie);
        let mapq1 = crate::types::round_half_even_compat(v1.mean_mapping_quality, 1, exact_tie);
        let sn1 = crate::types::round_half_even_compat(v1.hq_lq_ratio, 3, exact_tie);
        let nm1 = crate::types::round_half_even_compat(
            if v1.nm > 0.0 { v1.nm } else { 0.0 },
            1,
            exact_tie,
        );
        // Perl sees R's round-5 strings from testsomatic.R:31-47, numified before
        // the P:156/:175/:186/:189 threshold checks — compare at table precision.
        let ptot_r = crate::types::round_half_even_compat(ptot, 5, exact_tie);
        let p1_r = crate::types::round_half_even_compat(p1, 5, exact_tie);
        let p2_r = crate::types::round_half_even_compat(p2, 5, exact_tie);

        let mut has_bias = false;
        let mut has_msi = false;
        let hs_opt = config.hotspot.as_ref().filter(|_| v1.is_hotspot);
        let eff_min_vd_v1 = match hs_opt {
            Some(hs) => hs.effective_min_vd(v1.duplex_cnt).min(eff_min_vd),
            None => eff_min_vd,
        };
        let eff_freq_v1 = match hs_opt {
            Some(hs) => hs.min_af.min(eff_freq),
            None => eff_freq,
        };
        let hs_exempt_pstd_v1 = hs_opt.is_some() && vd1 == 1 && eff_min_vd_v1 == 1;
        let paired_arb = paired_arb.unwrap_or_default();
        let eff_af1 = paired_arb.effective_af_override.unwrap_or(af1);
        let eff_mapq1 = paired_arb.effective_mapq_override.unwrap_or(mapq1);

        // Tumor depth filters with StrongSomatic exception (:156-161).
        let ss_exception =
            status == "StrongSomatic" && ptot_r < 0.15 && eff_af1 * vd1 as f64 >= 0.5;
        if dp1 < eff_min_depth && !ss_exception {
            let tag = match config.vcf_min_depth.as_ref() {
                Some(t) => format_int_threshold_filter_tag(s_d, "d", t, PAIRED_MIN_DEPTH, ""),
                None => FilterTag::Text("d5"),
            };
            filters.push(tag);
        }
        if vd1 < eff_min_vd_v1 && !ss_exception && !paired_arb.rna_corroborates_vd {
            let tag = match config.vcf_min_vd.as_ref() {
                Some(t) => format_int_threshold_filter_tag(s_v, "v", t, PAIRED_VAR_DEPTH, ""),
                None => FilterTag::Text("v3"),
            };
            filters.push(tag);
        }

        // Tumor quality filters (:165-175).
        if eff_af1 < eff_freq_v1 {
            filters.push(format_resolved_af_filter_tag(s_f, eff_af_thr));
        }
        if pmean1 < eff_pmean {
            if let Some(ref p_thr) = config.vcf_pmean {
                filters.push(format_float_filter_tag(s_p, "p", p_thr, PAIRED_PMEAN));
            } else {
                filters.push(FilterTag::Text("p8"));
            }
        }
        if paired_pstd_gate
            && amp_tuple.is_none()
            && !v1.pstd
            && !hs_exempt_pstd_v1
            && !paired_arb.suppress_pstd_filter
            && vd1 < eff_min_depth
        {
            filters.push(FilterTag::Text("pSTD"));
        }
        if qual1 < eff_qmean {
            if let Some(ref q_thr) = config.vcf_qmean {
                filters.push(format_float_filter_tag(s_q, "q", q_thr, PAIRED_QMEAN));
            } else {
                filters.push(FilterTag::Text("q22.5"));
            }
        }
        let mapq_low = eff_mapq1 < eff_mapq;
        let mapq_snv_low = eff_mapq1 < 10.0 && var_type == "SNV";
        if mapq_low || mapq_snv_low {
            let q_tag = if let Some(ref mq_thr) = config.vcf_mapq {
                format_float_filter_tag(s_mapq, "Q", mq_thr, PAIRED_MQMEAN)
            } else {
                FilterTag::Text("Q0")
            };
            if mapq_low {
                filters.push(q_tag);
            }
            if mapq_snv_low
                && (!mapq_low
                    || config.compat.target == crate::config::CompatTarget::VardictJava183)
            {
                filters.push(q_tag);
            }
        }
        if sn1 < eff_sn {
            if let Some(ref sn_thr) = config.vcf_sn {
                filters.push(format_float_filter_tag(s_sn, "SN", sn_thr, PAIRED_SN));
            } else {
                filters.push(FilterTag::Text("SN1.5"));
            }
        }
        if !paired_arb.suppress_nm_filter && eff_nm.is_some_and(|max_nm| nm1 >= max_nm) {
            if let Some(ref nm_thr) = config.vcf_max_nm {
                filters.push(format_float_filter_tag(s_nm, "NM", nm_thr, PAIRED_OPT_M));
            } else {
                filters.push(FilterTag::Text("NM5.25"));
            }
        }
        if v1.bias == "2;1"
            && !(hs_opt.is_some() && vd1 <= 3)
            && p1_r < 0.01
            && (or1.1 > 5.0 || or1.1 == 0.0)
            && i64::from(v1.end_pos) - i64::from(v1.start_pos) < 100
        {
            filters.push(FilterTag::Text("Bias"));
            has_bias = true;
        }

        // Normal-side Bias appended to the MAIN list when not already present (:185-186).
        if !has_bias
            && v2.bias == "2;1"
            && p2_r < 0.01
            && (or2.1 > 5.0 || or2.1 == 0.0)
            && i64::from(v1.end_pos) - i64::from(v1.start_pos) < 100
        {
            filters.push(FilterTag::Text("Bias"));
        }

        // MSI gates (:188-194).
        let msilen = end_var.msint as f64;
        let msi = crate::types::round_half_even_compat(end_var.msi, 3, exact_tie);
        let mut push_msi = false;
        if (msi > eff_msi && msilen > 1.0) || (msi > 12.0 && msilen == 1.0) {
            if !(status == "StrongSomatic" && ptot_r < 0.0005) {
                push_msi = true;
                has_msi = true;
            }
        }
        let len_diff = v1.ref_allele.len().abs_diff(v1_var_allele.len());
        if usize::try_from(end_var.msint).ok() == Some(len_diff) && !has_msi {
            if (msi > eff_msi && msilen > 1.0 && af1 < 0.35 && af2 < 0.35)
                || (msi > 12.0 && msilen == 1.0 && af1 < 0.35 && af2 < 0.35)
                || (status.contains("Somatic")
                    && sw46_monomer_stutter_msi12(
                        config,
                        end_var.msint,
                        msi,
                        af1,
                        &v1.ref_allele,
                        v1_var_allele,
                        v1.duplex_cnt,
                        hs_opt.is_some(),
                    ))
            {
                push_msi = true;
            }
        }
        if push_msi {
            let msi_tag = if let Some(ref msi_thr) = config.vcf_msi {
                format_float_filter_tag(s_msi, "MSI", msi_thr, PAIRED_OPT_I)
            } else {
                FilterTag::Text("MSI12")
            };
            filters.push(msi_tag);
        }

        // Paired strict `-M` (`--paired-strict`, var2vcf_paired.pl:198-206).
        if config.vcf_paired_strict {
            let eff_pval = effective_paired_pval_num(config);
            if ptot_r > eff_pval {
                let ss_pval_exc = (status == "StrongSomatic"
                    && ((ptot_r < 0.25 && af1 > 0.1)
                        || (ptot_r < 0.5 && af1 > 0.20)
                        || (ptot_r < 0.15 && af1 > 0.05)))
                    || (hs_opt.is_some() && vd2 == 0);
                if !ss_pval_exc {
                    *s_pval = crate::types::StackBuf::<80>::new();
                    let _ = s_pval.write_str("P");
                    write_vcf_pval_label(s_pval, config);
                    filters.push(FilterTag::Text(s_pval.as_str()));
                }
            } else if status.contains("LikelySomatic") && ptot_r > 0.05 / 5.0_f64.powi(vd2.max(0)) {
                p_likely = true;
            } else if status.contains("Likely")
                && var_type != "SNV"
                && !(v1.ref_allele.len() <= 2 && v1_var_allele.len() <= 2)
                && (!config.compat.sv_downstream_vcf_interop
                    || symbolic_sv_type_token(v1_var_allele).is_none())
            {
                indel_likely = true;
            }
        }
    }
    // Paired somatic amplicon concordance (`AstraZeneca-NGS/VarDictJava#378`,
    // `var2vcf_valid.pl:185`): evaluate `AMPBIAS` outside `if !normal_clean` so
    // shared single-amplicon PCR artifacts are never promoted to `PASS`.
    if compute_ampbias(amp_tuple) {
        filters.push(FilterTag::Text("AMPBIAS"));
    }
    let has_ob = config.active_orientation_bias().is_some();
    let paired_ob = if has_ob {
        let ob = if alt_is_dot {
            OrientationBiasMetrics {
                sob_r: 0.0,
                obp_r: 1.0,
                fires: false,
            }
        } else {
            evaluate_orientation_bias(v1, config)
        };
        if !alt_is_dot && status.contains("Somatic") && ob.fires {
            filters.push(FilterTag::Text("OrientationBias"));
        }
        Some(ob)
    } else {
        None
    };
    if !alt_is_dot
        && status.contains("Somatic")
        && vd2 <= 0
        && hap_bias_fires(v1, end_var.msi, config, alt_is_dot)
    {
        filters.push(FilterTag::Text("HapBias"));
    }
    let paired_nm = if config.noise_model.is_some() {
        let nm = crate::noise::evaluate_paired_polymer_noise(
            v1,
            v2,
            end_var,
            v1_var_allele,
            status,
            normal_clean,
            alt_is_dot,
            config,
        );
        if nm.fires {
            filters.push(FilterTag::Text("PolymerNoise"));
        }
        Some(nm)
    } else {
        None
    };
    if let Some(arb) = paired_arb.as_ref() {
        if arb.exempt_hap_bias {
            filters.retain(|t| !matches!(t, FilterTag::Text("HapBias")));
        }
        if arb.exempt_polymer_noise {
            filters.retain(|t| !matches!(t, FilterTag::Text("PolymerNoise")));
        }
        if arb.filter_platform_discordance {
            filters.push(FilterTag::Text("PlatformDiscordance"));
        }
        if arb.filter_rna_only {
            filters.push(FilterTag::Text("RnaOnly"));
        }
    }

    let (mut gt, mut gtm) = if alt_is_dot {
        ("0/0", "0/0")
    } else {
        let af1_for_gt = paired_arb
            .as_ref()
            .and_then(|a| a.effective_gt_af_override.or(a.effective_af_override))
            .unwrap_or(af1);
        (
            paired_gt(af1_for_gt, eff_freq, eff_gt_freq),
            paired_gt(af2, eff_freq, eff_gt_freq),
        )
    };
    if config.compat.canonical_vcf_gt && !alt_is_dot {
        if gt == "1/0" {
            gt = "0/1";
        }
        if gtm == "1/0" {
            gtm = "0/1";
        }
        if gt == "0/0" && gtm == "0/0" && (vd1 > 0 || vd2 > 0) {
            if status.ends_with("Somatic") && vd1 > 0 {
                gt = "0/1";
            } else if (status.ends_with("LOH") || status == "Deletion") && vd2 > 0 {
                gtm = "0/1";
            } else if (status == "Germline" || status == "AFDiff") && vd1 > 0 && vd2 > 0 {
                gt = "0/1";
                gtm = "0/1";
            } else if vd1 > 0 && vd2 <= 0 {
                gt = "0/1";
            } else if vd2 > 0 && vd1 <= 0 {
                gtm = "0/1";
            } else if af1 >= af2 && vd1 > 0 {
                gt = "0/1";
            } else {
                gtm = "0/1";
            }
        }
    }
    let (gt, ps1) = resolve_long_read_gt_and_ps(v1, gt, v1_var_allele, alt_is_dot, config);
    let (gtm, ps2) = resolve_long_read_gt_and_ps(v2, gtm, v1_var_allele, alt_is_dot, config);

    let qual_col = paired_qual_col(
        vd1,
        qual1,
        vd2,
        qual2,
        config.compat.nonnegative_subtracted_means,
    );

    let sample_tumor = config.sample.split('|').next().unwrap_or(&config.sample);

    // Single contiguous allocation for the entire paired VCF record (`896 B` covers
    // common rows without regrowth).
    let mut line = String::with_capacity(896);
    line.push_str(chr);
    line.push('\t');
    crate::util::push_i32(&mut line, v1.start_pos);
    line.push_str("\t.\t");
    line.push_str(&v1.ref_allele);
    line.push('\t');
    line.push_str(v1_var_allele);
    line.push('\t');
    crate::util::push_i32(&mut line, qual_col);
    line.push('\t');

    let sv_pos1 = u32::try_from(v1.start_pos.max(1)).unwrap_or(1);
    let sv_end1 = sv_end_pos1(v1.start_pos, &v1.ref_allele, v1_var_allele, v1.end_pos);
    let sv_locus = SvTrackLocus {
        chr,
        pos1: sv_pos1,
        end1: sv_end1,
        mate_loc: None,
        ref_a: &v1.ref_allele,
        alt_a: v1_var_allele,
    };
    let sv_blk_hit = apply_sv_blacklist && !alt_is_dot && sv_blacklist_hit(config, sv_locus);
    let filter_start = line.len();
    if sv_blk_hit {
        let mut flt_tmp = String::with_capacity(32);
        filters.write_vcf_filter_field(&mut flt_tmp);
        line.push_str(&append_filter_keeping_ampbias_last(&flt_tmp, "Blacklist"));
    } else {
        filters.write_vcf_filter_field(&mut line);
    }
    let filter_end = line.len();
    line.push('\t');

    // INFO (:237-239). No END tag and no SV tags in the paired writer.
    line.push_str("STATUS=");
    line.push_str(status);
    line.push_str(";SAMPLE=");
    push_vcf_info_sample(&mut line, sample_tumor, config.compat.sanitize_sample_info);
    line.push_str(";TYPE=");
    line.push_str(var_type);
    line.push_str(";DP=");
    crate::util::push_i32(&mut line, dp1);
    line.push_str(";VD=");
    crate::util::push_i32(&mut line, vd1);
    line.push_str(";AF=");
    push_vcf_rounded(&mut line, config.fisher, v1.frequency, 4, exact_tie);
    line.push_str(";SHIFT3=");
    crate::util::push_i32(&mut line, end_var.shift3);
    line.push_str(";MSI=");
    push_keep_compat(&mut line, end_var.msi, 3, exact_tie);
    line.push_str(";MSILEN=");
    crate::util::push_i32(&mut line, end_var.msint);
    line.push_str(";SSF=");
    push_vcf_rounded(&mut line, config.fisher, ptot, 5, exact_tie);
    line.push_str(";SOR=");
    line.push_str(sor_str);
    line.push_str(";LSEQ=");
    if end_var.left_seq.is_empty() {
        line.push('0');
    } else {
        line.push_str(&end_var.left_seq);
    }
    line.push_str(";RSEQ=");
    if end_var.right_seq.is_empty() {
        line.push('0');
    } else {
        line.push_str(&end_var.right_seq);
    }
    if let Some(amp) = active_amp {
        line.push_str(";GDAMP=");
        crate::util::push_i32(&mut line, amp.gdamp);
        line.push_str(";TLAMP=");
        crate::util::push_i32(&mut line, amp.tlamp);
        line.push_str(";NCAMP=");
        crate::util::push_i32(&mut line, amp.ncamp);
        line.push_str(if amp.ampflag {
            ";AMPFLAG=1"
        } else {
            ";AMPFLAG=0"
        });
    }
    if !alt_is_dot
        && (config.compat.canonical_sv_vcf_anchoring || config.compat.sv_downstream_vcf_interop)
    {
        if let Some(svtype) = symbolic_sv_type_token(v1_var_allele) {
            if config.compat.canonical_sv_vcf_anchoring {
                let inv_hint = v1
                    .genotype
                    .as_deref()
                    .and_then(parse_genotype_inv_len_str)
                    .or_else(|| {
                        end_var
                            .genotype
                            .as_deref()
                            .and_then(parse_genotype_inv_len_str)
                    });
                let omit_unknown_ins_svlen = config.sv_mode.is_new_engine()
                    && v1_var_allele == "<INS>"
                    && inv_hint.is_none()
                    && v1.end_pos <= v1.start_pos;
                let svlen =
                    compute_canonical_svlen(v1.start_pos, v1.end_pos, v1_var_allele, inv_hint);
                if !config.vcf_no_end_explicit {
                    line.push_str(";END=");
                    crate::util::push_i32(&mut line, v1.end_pos);
                }
                line.push_str(";SVTYPE=");
                line.push_str(svtype);
                if !omit_unknown_ins_svlen {
                    line.push_str(";SVLEN=");
                    crate::util::push_i64(&mut line, svlen);
                }
            }
            if config.compat.sv_downstream_vcf_interop && active_amp.is_none() {
                let raw_sv1 = if !sv.sv1.is_empty() {
                    sv.sv1.as_str()
                } else {
                    v1.sv.as_str()
                };
                let (sr1, sp1) = parse_sv_counts(raw_sv1);
                line.push_str(";SPLITREAD=");
                crate::util::push_i32(&mut line, sr1);
                line.push_str(";SPANPAIR=");
                crate::util::push_i32(&mut line, sp1);
            }
        }
    }
    if p_likely {
        line.push_str(";P0.01Likely");
    }
    if indel_likely {
        line.push_str(";InDelLikely");
    }
    if let Some(ob) = paired_ob {
        line.push_str(";OBP=");
        push_stripped_compat(&mut line, ob.obp_r, 5, exact_tie);
        line.push_str(";SOB=");
        push_stripped_compat(&mut line, ob.sob_r, 4, exact_tie);
    }
    if config.effective_long_read_mode() && !alt_is_dot {
        let hap_carrier = if vd1 > 0 { v1 } else { end_var };
        push_haplotype_info(&mut line, hap_carrier);
    }
    if config.methylation && !alt_is_dot {
        let rd1 = i64::from(v1.ref_fwd_cov) + i64::from(v1.ref_rev_cov);
        let rd2 = i64::from(v2.ref_fwd_cov) + i64::from(v2.ref_rev_cov);
        let (ref_msum, ref_mcnt, ref_pos) = if rd1 > 0 && v1.ref_meth_cnt > 0 {
            (v1.ref_meth_sum, v1.ref_meth_cnt, true)
        } else if rd2 > 0 && v2.ref_meth_cnt > 0 {
            (v2.ref_meth_sum, v2.ref_meth_cnt, true)
        } else {
            (0, 0, false)
        };
        let (alt_msum, alt_mcnt, alt_pos) = if vd1 > 0 && v1.alt_meth_cnt > 0 {
            (v1.alt_meth_sum, v1.alt_meth_cnt, true)
        } else if vd2 > 0 && v2.alt_meth_cnt > 0 {
            (v2.alt_meth_sum, v2.alt_meth_cnt, true)
        } else {
            (0, 0, false)
        };
        push_dmeth_info(
            &mut line, ref_msum, ref_mcnt, ref_pos, alt_msum, alt_mcnt, alt_pos, exact_tie,
        );
    }
    if let Some(nm) = paired_nm {
        line.push_str(";ERRP=");
        push_stripped_compat(&mut line, nm.errp_r, 6, exact_tie);
    }
    if config.hotspot.is_some() && !alt_is_dot && v1.is_hotspot {
        line.push_str(";HOTSPOT");
    }
    let hybrid_stats = if vd1 > 0 {
        v1.plat_stats.as_deref()
    } else {
        None
    };
    append_hybrid_info(&mut line, config, hybrid_stats, exact_tie);
    if !alt_is_dot {
        append_sv_track_info(&mut line, config, sv_locus);
    }

    let emit_ps = config.effective_long_read_mode();
    line.push_str(
        "\tGT:DP:VD:ALD:RD:AD:AF:BIAS:PMEAN:PSTD:QUAL:QSTD:SBF:ODDRATIO:MQ:SN:HIAF:ADJAF:NM",
    );
    if has_ob {
        line.push_str(":F1R2:F2R1");
    }
    if config.methylation {
        line.push_str(":METH");
    }
    if emit_ps {
        line.push_str(":PS");
    }
    line.push('\t');
    let sample_opts = PairedSampleFmtOpts {
        fisher: config.fisher,
        exact_binary_half_even: exact_tie,
        continuous_pstd_qstd: config.compat.continuous_pstd_qstd,
        emit_vd_ad: !(config.compat.strict_vcf_ad_number_r && alt_is_dot),
        orientation_bias: has_ob,
        methylation: config.methylation,
        emit_ps,
    };
    push_paired_sample_field(&mut line, v1, gt, p1, &or1, ps1, sample_opts);
    line.push('\t');
    push_paired_sample_field(&mut line, v2, gtm, p2, &or2, ps2, sample_opts);

    PairedVcfRecord {
        line,
        filter_start,
        filter_end,
        start: v1.start_pos,
        type_snv: var_type == "SNV",
        status_somatic: status.contains("Somatic"),
        is_hotspot: config.hotspot.is_some() && v1.is_hotspot,
        has_duplex: v1.duplex_cnt >= 1,
    }
}

impl PairedVcfRecord {
    #[inline]
    fn is_symbolic_sv(&self) -> bool {
        vcf_line_has_symbolic_sv_alt(&self.line)
    }

    #[inline]
    fn is_concrete_snv(&self) -> bool {
        self.type_snv && !self.is_symbolic_sv()
    }
}

/// Streaming delayed-print state machine for paired VCF records (`var2vcf_paired.pl:126,229-250`).
/// Retains at most 1 lookbehind record (`pending`) per chromosome so whole-chromosome
/// emission uses `O(1)` memory.
#[derive(Debug)]
pub struct PairedRecordStreamer {
    pending: Option<PairedVcfRecord>,
    deferred_svs: Vec<PairedVcfRecord>,
    pvs: i32,
    opt_c: i32,
    pass_only: bool,
    guard_symbolic_sv: bool,
    cluster_tag: crate::types::StackBuf<80>,
}

impl PairedRecordStreamer {
    pub fn new(opt_c: i32) -> Self {
        Self::with_pass_only(opt_c, false)
    }

    pub fn with_pass_only(opt_c: i32, pass_only: bool) -> Self {
        Self {
            pending: None,
            deferred_svs: Vec::new(),
            pvs: 0,
            opt_c,
            pass_only,
            guard_symbolic_sv: false,
            cluster_tag: format_cluster_tag_from_int(opt_c),
        }
    }

    pub fn from_config(config: &Config) -> Self {
        Self {
            pending: None,
            deferred_svs: Vec::new(),
            pvs: 0,
            opt_c: effective_vcf_cluster_dist(config),
            pass_only: config.vcf_pass_only,
            guard_symbolic_sv: config.compat.canonical_sv_vcf_anchoring
                || config.compat.standard_dup_symbolic_alt
                || config.sv_mode.is_graph_enabled(),
            cluster_tag: format_cluster_tag_from_config(config),
        }
    }

    fn flush_pending_and_deferred<E>(
        &mut self,
        emit: &mut impl FnMut(&str) -> Result<(), E>,
    ) -> Result<(), E> {
        if let Some(prev) = self.pending.take() {
            if !self.pass_only || prev.is_pass() {
                emit(prev.as_str())?;
            }
        }
        for sv in self.deferred_svs.drain(..) {
            if !self.pass_only || sv.is_pass() {
                emit(sv.as_str())?;
            }
        }
        Ok(())
    }

    pub fn push<E>(
        &mut self,
        mut cur: PairedVcfRecord,
        mut emit: impl FnMut(&str) -> Result<(), E>,
    ) -> Result<(), E> {
        if self.guard_symbolic_sv && cur.is_symbolic_sv() {
            if self.pass_only && !cur.is_pass() {
                return Ok(());
            }
            let hold_pending = self.opt_c > 0
                && self.pending.as_ref().is_some_and(|prev| {
                    prev.is_pass() && prev.status_somatic && prev.is_concrete_snv()
                })
                && i64::from(cur.start) - i64::from(self.pvs) < i64::from(self.opt_c);
            if hold_pending {
                self.deferred_svs.push(cur);
            } else {
                self.flush_pending_and_deferred(&mut emit)?;
                emit(cur.as_str())?;
            }
            return Ok(());
        }
        let cur_is_snv = if self.guard_symbolic_sv {
            cur.is_concrete_snv()
        } else {
            cur.type_snv
        };
        if let Some(prev) = self.pending.as_mut() {
            let prev_is_snv = if self.guard_symbolic_sv {
                prev.is_concrete_snv()
            } else {
                prev.type_snv
            };
            if prev.is_pass()
                && prev.status_somatic
                && prev_is_snv
                && cur.is_pass()
                && cur.status_somatic
                && cur_is_snv
                && i64::from(cur.start) - i64::from(self.pvs) < i64::from(self.opt_c)
            {
                prev.set_cluster_filter(self.cluster_tag.as_str());
                cur.set_cluster_filter(self.cluster_tag.as_str());
            }
        }
        self.flush_pending_and_deferred(&mut emit)?;
        if cur_is_snv && cur.is_pass() {
            self.pvs = cur.start; // :245
        }
        self.pending = Some(cur);
        Ok(())
    }

    pub fn finish<E>(mut self, mut emit: impl FnMut(&str) -> Result<(), E>) -> Result<(), E> {
        self.flush_pending_and_deferred(&mut emit)
    }
}

/// Delayed-print state machine with optional `-S` (`--pass-only`) post-Cluster suppression
/// (`var2vcf_paired.pl:126,229-236,243-245,248-250`).
pub fn finish_paired_records_with_pass_only(
    records: Vec<PairedVcfRecord>,
    opt_c: i32,
    pass_only: bool,
) -> Vec<String> {
    let mut out = Vec::with_capacity(records.len());
    let mut streamer = PairedRecordStreamer::with_pass_only(opt_c, pass_only);
    for cur in records {
        let _ = streamer.push(cur, |line| -> Result<(), std::convert::Infallible> {
            out.push(line.to_string());
            Ok(())
        });
    }
    let _ = streamer.finish(|line| -> Result<(), std::convert::Infallible> {
        out.push(line.to_string());
        Ok(())
    });
    out
}

/// Delayed-print state machine without `-S` (`--pass-only`) suppression.
pub fn finish_paired_records(records: Vec<PairedVcfRecord>, opt_c: i32) -> Vec<String> {
    finish_paired_records_with_pass_only(records, opt_c, false)
}

/// Per-breakend single-sample VCF serialization payload for `SVTYPE=BND` records
/// (`--sv=graph|full`, VCFv4.2/v4.3 §5.4).
#[derive(Clone, Debug)]
pub(crate) struct BndVcfFormatInput<'a> {
    /// Breakend chromosome / contig name (`CHROM`).
    pub chrom: &'a str,
    /// 1-based breakend reference position (`POS`).
    pub pos: crate::types::Pos1,
    /// Breakend record identifier (`ID`, e.g. `"VRBND_1_1"` or `"VRBND_1_2"`).
    pub id: &'a str,
    /// 1-bp FASTA reference base at `(chrom, pos)` (`REF`).
    pub ref_base: u8,
    /// VCFv4.2/v4.3 breakend bracket allele (`ALT`: `t[p[`, `]p]t`, `t]p]`, or `[p[t`).
    pub alt: &'a str,
    /// Reciprocal mate breakend identifier (`INFO/MATEID`, e.g. `"VRBND_1_2"` or `"VRBND_1_1"`).
    pub mate_id: &'a str,
    /// Shared structural variant event identifier (`INFO/EVENT`, e.g. `"VRBND_1"`).
    pub event_id: &'a str,
    /// Whether the breakend lacks base-resolved split-read refinement (`INFO/IMPRECISE`).
    pub imprecise: bool,
    /// Whether the reciprocal mate breakend lies outside target BED regions (`INFO/OFFTARGET_MATE`).
    pub offtarget_mate: bool,
    /// Reciprocal mate contig name (used for `#241` SV track overlap checks).
    pub mate_chrom: &'a str,
    /// Reciprocal mate 1-based position (used for `#241` SV track overlap checks).
    pub mate_pos: crate::types::Pos1,
    /// Atomic pair `FILTER` string (`"PASS"` or `;`-joined filter tags).
    pub filter: &'a str,
    /// Record Phred-scaled `QUAL` score (clamped to `>= 0`).
    pub qual: f64,
    /// Local total depth (`DP`).
    pub dp: u32,
    /// Variant supporting fragment depth (`VD`).
    pub vd: u32,
    /// Forward-strand reference read count (`REFBIAS` / `RD` fwd).
    pub ref_fwd: u32,
    /// Reverse-strand reference read count (`REFBIAS` / `RD` rev).
    pub ref_rev: u32,
    /// Forward-strand variant read count (`VARBIAS` / `ALD` fwd).
    pub alt_fwd: u32,
    /// Reverse-strand variant read count (`VARBIAS` / `ALD` rev).
    pub alt_rev: u32,
    /// Mean base Phred quality across variant-supporting reads (`QUAL` INFO/FORMAT).
    pub mean_qual: f64,
    /// Mean mapping quality across variant-supporting reads (`MQ` INFO/FORMAT).
    pub mean_mapq: f64,
    /// Supporting split-read count (`INFO/SPLITREAD`).
    pub sr: u32,
    /// Supporting discordant spanning-pair count (`INFO/SPANPAIR`).
    pub sp: u32,
    /// Optional per-platform supporting/site counts (`INFO/PLAT_SUP`, `INFO/PLAT_VAF`).
    pub plat_stats: Option<&'a crate::hybrid::PlatformCounts>,
}

/// Per-breakend paired tumor/normal somatic VCF serialization payload for `SVTYPE=BND` records
/// (`--sv=graph|full`, VCFv4.2/v4.3 §5.4).
#[derive(Clone, Debug)]
pub(crate) struct SomaticBndVcfFormatInput<'a> {
    /// Tumor breakend coordinates, identifiers, flags, atomic pair `FILTER`, `QUAL`, and tumor counts.
    pub tumor: BndVcfFormatInput<'a>,
    /// Atomic pair somatic classification (`INFO/STATUS`, e.g. `"StrongSomatic"`, `"LikelySomatic"`, `"Germline"`).
    pub status: &'a str,
    /// Matched-normal local total depth (`DP`).
    pub normal_dp: u32,
    /// Matched-normal variant supporting fragment depth (`VD`).
    pub normal_vd: u32,
    /// Matched-normal forward-strand reference read count (`RD` fwd).
    pub normal_ref_fwd: u32,
    /// Matched-normal reverse-strand reference read count (`RD` rev).
    pub normal_ref_rev: u32,
    /// Matched-normal forward-strand variant read count (`ALD` fwd).
    pub normal_alt_fwd: u32,
    /// Matched-normal reverse-strand variant read count (`ALD` rev).
    pub normal_alt_rev: u32,
    /// Matched-normal mean base Phred quality (`FORMAT/QUAL`).
    pub normal_mean_qual: f64,
    /// Matched-normal mean mapping quality (`FORMAT/MQ`).
    pub normal_mean_mapq: f64,
}

#[inline]
const fn normalize_bnd_ref_base(b: u8) -> char {
    match b {
        b'A' | b'a' => 'A',
        b'C' | b'c' => 'C',
        b'G' | b'g' => 'G',
        b'T' | b't' => 'T',
        _ => 'N',
    }
}

#[inline]
fn sanitize_bnd_col_token<'a>(raw: &'a str, fallback: &'static str) -> &'a str {
    if raw.is_empty() || raw.bytes().any(|b| b <= 0x20 || b == 0x7F) {
        fallback
    } else {
        raw
    }
}

#[inline]
fn sanitize_bnd_info_val<'a>(raw: &'a str, fallback: &'static str) -> &'a str {
    if raw.is_empty()
        || raw
            .bytes()
            .any(|b| b <= 0x20 || b == 0x7F || matches!(b, b';' | b'='))
    {
        fallback
    } else {
        raw
    }
}

#[inline]
const fn bnd_strand_flag(fwd: i32, rev: i32) -> char {
    if fwd <= 0 && rev <= 0 {
        '0'
    } else if fwd > 0 && rev > 0 {
        '2'
    } else {
        '1'
    }
}

#[inline]
fn reconcile_bnd_sample_counts(
    raw_dp: u32,
    raw_vd: u32,
    raw_rf: u32,
    raw_rr: u32,
    raw_af: u32,
    raw_ar: u32,
) -> (i32, i32, i32, i32, i32, i32) {
    let vd = i32::try_from(raw_vd).unwrap_or(i32::MAX);
    let rf = i32::try_from(raw_rf).unwrap_or(i32::MAX);
    let rr = i32::try_from(raw_rr).unwrap_or(i32::MAX);
    let af_raw = i32::try_from(raw_af).unwrap_or(i32::MAX);
    let ar_raw = i32::try_from(raw_ar).unwrap_or(i32::MAX);
    let (af, ar) = if i64::from(af_raw) + i64::from(ar_raw) == i64::from(vd) {
        (af_raw, ar_raw)
    } else if af_raw == 0 && ar_raw == 0 {
        (vd, 0)
    } else {
        let clamped_f = af_raw.min(vd);
        (clamped_f, vd.saturating_sub(clamped_f))
    };
    let rd = i64::from(rf) + i64::from(rr);
    let min_dp = (rd + i64::from(vd)).min(i64::from(i32::MAX)) as i32;
    let dp = i32::try_from(raw_dp).unwrap_or(i32::MAX).max(min_dp);
    (dp, vd, rf, rr, af, ar)
}

#[inline]
fn sanitize_bnd_qual_col(qual: f64) -> i32 {
    if qual.is_finite() && qual > 0.0 {
        qual.min(f64::from(i32::MAX)) as i32
    } else {
        0
    }
}

/// Format a single-sample breakend (`SVTYPE=BND`) into `buf` and return a [`SingleVcfEvent`]
/// ready for [`SingleRecordStreamer`] / `SpillableVcfAccumulator` without `INFO/END` or
/// `INFO/SVLEN`, bypassing `Switch 35` left-alignment and `Switch 52`, and keeping `type_snv: false`
/// so co-located concrete SNVs never collide or lose `Cluster{c}bp` evaluation.
pub(crate) fn build_single_bnd_vcf_event(
    buf: &mut String,
    input: &BndVcfFormatInput<'_>,
    config: &Config,
) -> SingleVcfEvent {
    let base_filter_tok = sanitize_bnd_col_token(input.filter, "PASS");
    let chrom_tok = sanitize_bnd_col_token(input.chrom, "unknown");
    let id_tok = sanitize_bnd_col_token(input.id, ".");
    let alt_tok = sanitize_bnd_col_token(input.alt, ".");
    let mate_id_tok = sanitize_bnd_info_val(input.mate_id, ".");
    let event_id_tok = sanitize_bnd_info_val(input.event_id, ".");
    let ref_char = normalize_bnd_ref_base(input.ref_base);
    let ref_byte = [ref_char as u8];
    let ref_s = std::str::from_utf8(&ref_byte).unwrap_or("N");
    let mate_loc = (!input.mate_chrom.is_empty() && input.mate_pos.0 > 0)
        .then_some((input.mate_chrom, input.mate_pos.0));
    let bnd_pos1 = input.pos.0.max(1);
    let sv_locus = SvTrackLocus {
        chr: chrom_tok,
        pos1: bnd_pos1,
        end1: bnd_pos1,
        mate_loc,
        ref_a: ref_s,
        alt_a: alt_tok,
    };
    let blk_hit = sv_blacklist_hit(config, sv_locus);
    let merged_flt: String;
    let filter_tok = if blk_hit {
        merged_flt = append_filter_keeping_ampbias_last(base_filter_tok, "Blacklist");
        merged_flt.as_str()
    } else {
        base_filter_tok
    };
    if config.vcf_pass_only && filter_tok != "PASS" {
        buf.clear();
        return SingleVcfEvent::Skip;
    }

    let exact_tie = config.compat.exact_binary_half_even;
    let start_i32 = i32::try_from(bnd_pos1).unwrap_or(i32::MAX);
    let qual_col = sanitize_bnd_qual_col(input.qual);

    let (dp, vd, rf, rr, af_cnt, ar_cnt) = reconcile_bnd_sample_counts(
        input.dp,
        input.vd,
        input.ref_fwd,
        input.ref_rev,
        input.alt_fwd,
        input.alt_rev,
    );
    let rd = i64::from(rf) + i64::from(rr);
    let af = if dp > 0 {
        f64::from(vd) / f64::from(dp)
    } else {
        0.0
    };
    let clean_qual = sanitize_nonneg_f64(input.mean_qual, 0.0);
    let clean_mapq = sanitize_nonneg_f64(input.mean_mapq, 0.0);
    let sr = i32::try_from(input.sr).unwrap_or(i32::MAX);
    let sp = i32::try_from(input.sp).unwrap_or(i32::MAX);

    let fisher = crate::stats::FisherExact::new_with_mode(rf, rr, af_cnt, ar_cnt, config.fisher);
    let sbf = fisher.get_p_value();
    let oddratio_buf = fisher.odds_ratio_buf();
    let oddratio_str = oddratio_buf.as_str();

    let freq_threshold = ResolvedAfThreshold::from_config(config, false).value;
    let gt_freq = effective_gt_freq(config);
    let alt_is_dot = alt_tok == ".";
    let mut gt = if alt_is_dot {
        "0/0"
    } else {
        let af_r = crate::types::round_half_even_compat(af, 4, exact_tie);
        if 1.0 - af_r < gt_freq {
            "1/1"
        } else if af_r >= 0.5 {
            "1/0"
        } else if af_r >= freq_threshold {
            "0/1"
        } else {
            "0/0"
        }
    };
    if config.compat.canonical_vcf_gt && (gt == "1/0" || (!alt_is_dot && gt == "0/0" && vd > 0)) {
        gt = "0/1";
    }

    buf.clear();
    buf.reserve(512);
    buf.push_str(chrom_tok);
    buf.push('\t');
    crate::util::push_i32(buf, start_i32);
    buf.push('\t');
    buf.push_str(id_tok);
    buf.push('\t');
    buf.push(ref_char);
    buf.push('\t');
    buf.push_str(alt_tok);
    buf.push('\t');
    crate::util::push_i32(buf, qual_col);
    buf.push('\t');
    let filter_start = buf.len();
    buf.push_str(filter_tok);
    let filter_end = buf.len();
    buf.push('\t');

    // INFO: omits END and SVLEN; emits SVTYPE=BND;MATEID=...;EVENT=... (+ IMPRECISE / OFFTARGET_MATE).
    buf.push_str("SAMPLE=");
    push_vcf_info_sample(buf, &config.sample, config.compat.sanitize_sample_info);
    buf.push_str(";TYPE=BND;DP=");
    crate::util::push_i32(buf, dp);
    buf.push_str(";VD=");
    crate::util::push_i32(buf, vd);
    buf.push_str(";AF=");
    push_vcf_rounded(buf, config.fisher, af, 4, exact_tie);
    buf.push_str(";BIAS=");
    buf.push(bnd_strand_flag(rf, rr));
    buf.push(':');
    buf.push(bnd_strand_flag(af_cnt, ar_cnt));
    buf.push_str(";REFBIAS=");
    crate::util::push_i32(buf, rf);
    buf.push(':');
    crate::util::push_i32(buf, rr);
    buf.push_str(";VARBIAS=");
    crate::util::push_i32(buf, af_cnt);
    buf.push(':');
    crate::util::push_i32(buf, ar_cnt);
    buf.push_str(";PMEAN=0;PSTD=0;QUAL=");
    push_vcf_rounded(buf, config.fisher, clean_qual, 1, exact_tie);
    buf.push_str(";QSTD=0;SBF=");
    push_vcf_rounded(buf, config.fisher, sbf, 5, exact_tie);
    buf.push_str(";ODDRATIO=");
    if oddratio_str == "Inf" {
        buf.push('0');
    } else {
        match oddratio_str.parse::<f64>() {
            Ok(x) if x < 1.0 && x > 0.0 => write_perl_num_str(buf, 1.0 / x),
            _ => buf.push_str(oddratio_str),
        }
    }
    buf.push_str(";MQ=");
    push_vcf_rounded(buf, config.fisher, clean_mapq, 1, exact_tie);
    buf.push_str(";SN=0;HIAF=");
    push_keep_compat(buf, af, 4, exact_tie);
    buf.push_str(";ADJAF=0;SHIFT3=0;MSI=0;MSILEN=0;NM=0;HICNT=");
    crate::util::push_i32(buf, vd);
    buf.push_str(";HICOV=");
    crate::util::push_i32(buf, dp);
    buf.push_str(";LSEQ=0;RSEQ=0;DUPRATE=0;SVTYPE=BND;MATEID=");
    buf.push_str(mate_id_tok);
    buf.push_str(";EVENT=");
    buf.push_str(event_id_tok);
    if input.imprecise {
        buf.push_str(";IMPRECISE");
    }
    if input.offtarget_mate {
        buf.push_str(";OFFTARGET_MATE");
    }
    buf.push_str(";SPLITREAD=");
    crate::util::push_i32(buf, sr);
    buf.push_str(";SPANPAIR=");
    crate::util::push_i32(buf, sp);

    let has_ob = config.active_orientation_bias().is_some();
    if has_ob {
        buf.push_str(";OBP=1;SOB=0");
    }
    if config.noise_model.is_some() {
        buf.push_str(";ERRP=0");
    }
    append_hybrid_info(buf, config, input.plat_stats, exact_tie);
    append_sv_track_info(buf, config, sv_locus);

    let emit_ps = config.effective_long_read_mode();
    buf.push_str("\tGT:DP:VD:AD:AF:RD:ALD");
    if has_ob {
        buf.push_str(":F1R2:F2R1");
    }
    if config.methylation {
        buf.push_str(":METH");
    }
    if emit_ps {
        buf.push_str(":PS");
    }
    buf.push('\t');
    buf.push_str(gt);
    buf.push(':');
    crate::util::push_i32(buf, dp);
    buf.push(':');
    crate::util::push_i32(buf, vd);
    buf.push(':');
    crate::util::push_i64(buf, rd);
    let emit_vd_ad = if config.compat.strict_vcf_ad_number_r {
        !alt_is_dot
    } else {
        vd != 0
    };
    if emit_vd_ad {
        buf.push(',');
        crate::util::push_i32(buf, vd);
    }
    buf.push(':');
    push_vcf_rounded(buf, config.fisher, af, 4, exact_tie);
    buf.push(':');
    crate::util::push_i32(buf, rf);
    buf.push(',');
    crate::util::push_i32(buf, rr);
    buf.push(':');
    crate::util::push_i32(buf, af_cnt);
    buf.push(',');
    crate::util::push_i32(buf, ar_cnt);
    if has_ob {
        if emit_vd_ad {
            buf.push_str(":0,0:0,0");
        } else {
            buf.push_str(":0:0");
        }
    }
    if config.methylation {
        if emit_vd_ad {
            buf.push_str(":.,.");
        } else {
            buf.push_str(":.");
        }
    }
    if emit_ps {
        buf.push_str(":.");
    }

    SingleVcfEvent::Record(SingleVcfRecord {
        line: String::from(buf.as_str()),
        filter_start,
        filter_end,
        start: start_i32,
        type_snv: false,
        pre_cluster_non_amp_empty: filter_tok == "PASS",
        has_ampbias: false,
        flags: 0,
    })
}

#[expect(
    clippy::too_many_arguments,
    reason = "writes scalar paired BND sample fields directly without allocating a temporary Variant"
)]
fn push_bnd_paired_sample_field(
    buf: &mut String,
    gt: &str,
    dp: i32,
    vd: i32,
    rf: i32,
    rr: i32,
    af_cnt: i32,
    ar_cnt: i32,
    af: f64,
    mean_qual: f64,
    mean_mapq: f64,
    sbf: f64,
    oddratio_str: &str,
    opts: PairedSampleFmtOpts,
) {
    let exact_tie = opts.exact_binary_half_even;
    let fisher = opts.fisher;
    let mq = crate::types::round_half_even_compat(
        crate::types::round_half_even_compat(mean_mapq, 1, exact_tie),
        0,
        exact_tie,
    );
    buf.push_str(gt);
    buf.push(':');
    crate::util::push_i32(buf, dp);
    buf.push(':');
    crate::util::push_i32(buf, vd);
    buf.push(':');
    crate::util::push_i32(buf, af_cnt);
    buf.push(',');
    crate::util::push_i32(buf, ar_cnt);
    buf.push(':');
    crate::util::push_i32(buf, rf);
    buf.push(',');
    crate::util::push_i32(buf, rr);
    buf.push(':');
    crate::util::push_i64(buf, i64::from(rf) + i64::from(rr));
    if opts.emit_vd_ad {
        buf.push(',');
        crate::util::push_i32(buf, vd);
    }
    buf.push(':');
    push_vcf_rounded(buf, fisher, af, 4, exact_tie);
    buf.push(':');
    buf.push(bnd_strand_flag(rf, rr));
    buf.push(',');
    buf.push(bnd_strand_flag(af_cnt, ar_cnt));
    buf.push_str(":0:0:");
    push_vcf_rounded(buf, fisher, mean_qual, 1, exact_tie);
    buf.push_str(":0:");
    push_vcf_rounded(buf, fisher, sbf, 5, exact_tie);
    buf.push(':');
    buf.push_str(oddratio_str);
    buf.push(':');
    let _ = write!(buf, "{mq:.0}");
    buf.push_str(":0:");
    push_vcf_rounded(buf, fisher, af, 4, exact_tie);
    buf.push_str(":0:0");
    if opts.orientation_bias {
        if opts.emit_vd_ad {
            buf.push_str(":0,0:0,0");
        } else {
            buf.push_str(":0:0");
        }
    }
    if opts.methylation {
        if opts.emit_vd_ad {
            buf.push_str(":.,.");
        } else {
            buf.push_str(":.");
        }
    }
    if opts.emit_ps {
        buf.push_str(":.");
    }
}

/// Format a paired tumor/normal somatic breakend (`SVTYPE=BND`) into `buf` and return a
/// [`PairedVcfRecord`] carrying atomic pair `FILTER` and `STATUS`, omitting `INFO/END` and
/// `INFO/SVLEN`, bypassing `Switch 35` left-alignment and `Switch 52`, and keeping
/// `type_snv: false` so [`PairedRecordStreamer`] emits without colliding with concrete SNVs.
pub(crate) fn build_somatic_bnd_vcf_event(
    buf: &mut String,
    input: &SomaticBndVcfFormatInput<'_>,
    config: &Config,
) -> PairedVcfRecord {
    let t = &input.tumor;
    let exact_tie = config.compat.exact_binary_half_even;
    let start_i32 = i32::try_from(t.pos.0.max(1)).unwrap_or(i32::MAX);
    let chrom_tok = sanitize_bnd_col_token(t.chrom, "unknown");
    let id_tok = sanitize_bnd_col_token(t.id, ".");
    let alt_tok = sanitize_bnd_col_token(t.alt, ".");
    let filter_tok = sanitize_bnd_col_token(t.filter, "PASS");
    let status_tok = sanitize_bnd_info_val(input.status, "StrongSomatic");
    let mate_id_tok = sanitize_bnd_info_val(t.mate_id, ".");
    let event_id_tok = sanitize_bnd_info_val(t.event_id, ".");
    let ref_char = normalize_bnd_ref_base(t.ref_base);
    let qual_col = sanitize_bnd_qual_col(t.qual);

    let (dp1, vd1, rf1, rr1, af1_cnt, ar1_cnt) =
        reconcile_bnd_sample_counts(t.dp, t.vd, t.ref_fwd, t.ref_rev, t.alt_fwd, t.alt_rev);
    let (dp2, vd2, rf2, rr2, af2_cnt, ar2_cnt) = reconcile_bnd_sample_counts(
        input.normal_dp,
        input.normal_vd,
        input.normal_ref_fwd,
        input.normal_ref_rev,
        input.normal_alt_fwd,
        input.normal_alt_rev,
    );
    let af1 = if dp1 > 0 {
        f64::from(vd1) / f64::from(dp1)
    } else {
        0.0
    };
    let af2 = if dp2 > 0 {
        f64::from(vd2) / f64::from(dp2)
    } else {
        0.0
    };
    let clean_qual1 = sanitize_nonneg_f64(t.mean_qual, 0.0);
    let clean_mapq1 = sanitize_nonneg_f64(t.mean_mapq, 0.0);
    let clean_qual2 = sanitize_nonneg_f64(input.normal_mean_qual, 0.0);
    let clean_mapq2 = sanitize_nonneg_f64(input.normal_mean_mapq, 0.0);
    let sr1 = i32::try_from(t.sr).unwrap_or(i32::MAX);
    let sp1 = i32::try_from(t.sp).unwrap_or(i32::MAX);

    let fisher1 =
        crate::stats::FisherExact::new_with_mode(rf1, rr1, af1_cnt, ar1_cnt, config.fisher);
    let p1 = fisher1.get_p_value();
    let or1 = paired_or_transform(&fisher1.odds_ratio_buf());

    let fisher2 =
        crate::stats::FisherExact::new_with_mode(rf2, rr2, af2_cnt, ar2_cnt, config.fisher);
    let p2 = fisher2.get_p_value();
    let or2 = paired_or_transform(&fisher2.odds_ratio_buf());

    let tref = dp1.saturating_sub(vd1).max(0);
    let rref = dp2.saturating_sub(vd2).max(0);
    let fisher_total =
        crate::stats::FisherExact::new_with_mode(vd1, tref, vd2, rref, config.fisher);
    let ptot = fisher_total
        .get_p_value_greater()
        .min(fisher_total.get_p_value_less());
    let otot_raw = fisher_total.odds_ratio_buf();
    let sor_str: &str = if otot_raw.as_str() == "Inf" {
        "0"
    } else {
        otot_raw.as_str()
    };

    let eff_freq = ResolvedAfThreshold::from_config(config, true).value;
    let eff_gt_freq = effective_gt_freq(config);
    let af1_r = crate::types::round_half_even_compat(af1, 4, exact_tie);
    let af2_r = crate::types::round_half_even_compat(af2, 4, exact_tie);
    let alt_is_dot = alt_tok == ".";
    let (mut gt, mut gtm) = if alt_is_dot {
        ("0/0", "0/0")
    } else {
        (
            paired_gt(af1_r, eff_freq, eff_gt_freq),
            paired_gt(af2_r, eff_freq, eff_gt_freq),
        )
    };
    if config.compat.canonical_vcf_gt && !alt_is_dot {
        if gt == "1/0" {
            gt = "0/1";
        }
        if gtm == "1/0" {
            gtm = "0/1";
        }
        if gt == "0/0" && gtm == "0/0" && (vd1 > 0 || vd2 > 0) {
            if status_tok.ends_with("Somatic") && vd1 > 0 {
                gt = "0/1";
            } else if (status_tok.ends_with("LOH") || status_tok == "Deletion") && vd2 > 0 {
                gtm = "0/1";
            } else if (status_tok == "Germline" || status_tok == "AFDiff") && vd1 > 0 && vd2 > 0 {
                gt = "0/1";
                gtm = "0/1";
            } else if vd1 > 0 && vd2 <= 0 {
                gt = "0/1";
            } else if vd2 > 0 && vd1 <= 0 {
                gtm = "0/1";
            } else if af1_r >= af2_r && vd1 > 0 {
                gt = "0/1";
            } else {
                gtm = "0/1";
            }
        }
    }

    let sample_tumor = config.sample.split('|').next().unwrap_or(&config.sample);
    let paired_amp_hdr = config.compat.paired_somatic_amplicon
        && config.amplicon.is_some()
        && config.region.is_none();

    buf.clear();
    buf.reserve(896);
    buf.push_str(chrom_tok);
    buf.push('\t');
    crate::util::push_i32(buf, start_i32);
    buf.push('\t');
    buf.push_str(id_tok);
    buf.push('\t');
    buf.push(ref_char);
    buf.push('\t');
    buf.push_str(alt_tok);
    buf.push('\t');
    crate::util::push_i32(buf, qual_col);
    buf.push('\t');
    let ref_byte = [ref_char as u8];
    let ref_s = std::str::from_utf8(&ref_byte).unwrap_or("N");
    let mate_loc =
        (!t.mate_chrom.is_empty() && t.mate_pos.0 > 0).then_some((t.mate_chrom, t.mate_pos.0));
    let bnd_pos1 = t.pos.0.max(1);
    let sv_locus = SvTrackLocus {
        chr: chrom_tok,
        pos1: bnd_pos1,
        end1: bnd_pos1,
        mate_loc,
        ref_a: ref_s,
        alt_a: alt_tok,
    };
    let blk_hit = sv_blacklist_hit(config, sv_locus);
    let filter_start = buf.len();
    if blk_hit {
        buf.push_str(&append_filter_keeping_ampbias_last(filter_tok, "Blacklist"));
    } else {
        buf.push_str(filter_tok);
    }
    let filter_end = buf.len();
    buf.push('\t');

    // INFO: omits END and SVLEN; carries atomic pair STATUS + SVTYPE=BND;MATEID=...;EVENT=...
    buf.push_str("STATUS=");
    buf.push_str(status_tok);
    buf.push_str(";SAMPLE=");
    push_vcf_info_sample(buf, sample_tumor, config.compat.sanitize_sample_info);
    buf.push_str(";TYPE=BND;DP=");
    crate::util::push_i32(buf, dp1);
    buf.push_str(";VD=");
    crate::util::push_i32(buf, vd1);
    buf.push_str(";AF=");
    push_vcf_rounded(buf, config.fisher, af1, 4, exact_tie);
    buf.push_str(";SHIFT3=0;MSI=");
    push_keep_compat(buf, 0.0, 3, exact_tie);
    buf.push_str(";MSILEN=0;SSF=");
    push_vcf_rounded(buf, config.fisher, ptot, 5, exact_tie);
    buf.push_str(";SOR=");
    buf.push_str(sor_str);
    buf.push_str(";LSEQ=0;RSEQ=0;SVTYPE=BND;MATEID=");
    buf.push_str(mate_id_tok);
    buf.push_str(";EVENT=");
    buf.push_str(event_id_tok);
    if t.imprecise {
        buf.push_str(";IMPRECISE");
    }
    if t.offtarget_mate {
        buf.push_str(";OFFTARGET_MATE");
    }
    if (config.compat.sv_downstream_vcf_interop || config.sv_mode.is_graph_enabled())
        && !paired_amp_hdr
    {
        buf.push_str(";SPLITREAD=");
        crate::util::push_i32(buf, sr1);
        buf.push_str(";SPANPAIR=");
        crate::util::push_i32(buf, sp1);
    }
    let has_ob = config.active_orientation_bias().is_some();
    if has_ob {
        buf.push_str(";OBP=1;SOB=0");
    }
    if config.noise_model.is_some() {
        buf.push_str(";ERRP=0");
    }
    append_hybrid_info(buf, config, input.tumor.plat_stats, exact_tie);
    append_sv_track_info(buf, config, sv_locus);

    let emit_ps = config.effective_long_read_mode();
    buf.push_str(
        "\tGT:DP:VD:ALD:RD:AD:AF:BIAS:PMEAN:PSTD:QUAL:QSTD:SBF:ODDRATIO:MQ:SN:HIAF:ADJAF:NM",
    );
    if has_ob {
        buf.push_str(":F1R2:F2R1");
    }
    if config.methylation {
        buf.push_str(":METH");
    }
    if emit_ps {
        buf.push_str(":PS");
    }
    buf.push('\t');
    let sample_opts = PairedSampleFmtOpts {
        fisher: config.fisher,
        exact_binary_half_even: exact_tie,
        continuous_pstd_qstd: config.compat.continuous_pstd_qstd,
        emit_vd_ad: !(config.compat.strict_vcf_ad_number_r && alt_is_dot),
        orientation_bias: has_ob,
        methylation: config.methylation,
        emit_ps,
    };
    push_bnd_paired_sample_field(
        buf,
        gt,
        dp1,
        vd1,
        rf1,
        rr1,
        af1_cnt,
        ar1_cnt,
        af1,
        clean_qual1,
        clean_mapq1,
        p1,
        or1.0.as_str(),
        sample_opts,
    );
    buf.push('\t');
    push_bnd_paired_sample_field(
        buf,
        gtm,
        dp2,
        vd2,
        rf2,
        rr2,
        af2_cnt,
        ar2_cnt,
        af2,
        clean_qual2,
        clean_mapq2,
        p2,
        or2.0.as_str(),
        sample_opts,
    );

    PairedVcfRecord {
        line: String::from(buf.as_str()),
        filter_start,
        filter_end,
        start: start_i32,
        type_snv: false,
        status_somatic: status_tok.contains("Somatic"),
        is_hotspot: false,
        has_duplex: false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_chrom_compare() {
        assert_eq!(chrom_compare("chr1", "chr2"), std::cmp::Ordering::Less);
        assert_eq!(chrom_compare("chr10", "chr2"), std::cmp::Ordering::Greater);
        assert_eq!(chrom_compare("chrX", "chrY"), std::cmp::Ordering::Less);
        assert_eq!(chrom_compare("chrY", "chrM"), std::cmp::Ordering::Less);
    }

    #[test]
    fn test_perl_row_skipped_empty_ref() {
        // ports var2vcf_valid.pl:141 — `next unless ($ref)` drops the -p null
        // records (empty REF cell) and Perl-falsy "0"; real alleles survive.
        assert!(perl_row_skipped(""));
        assert!(perl_row_skipped("0"));
        assert!(!perl_row_skipped("G"));
        assert!(!perl_row_skipped("ACGT"));
    }

    #[test]
    fn test_header() {
        let config = Config::default();
        let mut lengths = HashMap::new();
        lengths.insert("chr1".to_string(), 1000000);
        lengths.insert("chr2".to_string(), 2000000);
        let mut buf = Vec::new();
        print_vcf_header(&mut buf, &config, &lengths).unwrap();
        let header = String::from_utf8(buf).unwrap();
        assert!(header.contains("##fileformat=VCFv4.2"));
        assert!(header.contains("##source=VarDict_v1.8.2"));
        assert!(header.contains("##contig=<ID=chr1,length=1000000>"));
        assert!(header.contains("##contig=<ID=chr2,length=2000000>"));
        assert!(header.contains("##INFO=<ID=SAMPLE"));
        assert!(header.contains("##INFO=<ID=PMEAN,Number=1,Type=Float,Description=\"The mean distance to the nearest 5 or 3 prime read end (whichever is closer) in all reads that support the variant call\">"));
        assert!(header.contains("##FILTER=<ID=q22.5"));
        assert!(header.contains("##FORMAT=<ID=GT"));
    }

    #[test]
    fn test_contig_lengths_come_from_fai_not_bam_header() {
        // issue #320: when the reference .fai exists, ##contig lengths come from
        // it — never from the BAM header or hardcoded defaults.
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("ref.fa");
        std::fs::write(&fa, ">chrFAI\nA\n").unwrap();
        // Distinctive .fai length vs a conflicting BAM-header length.
        // (Trailing cols are not realistic for this single-line fasta; the
        // loader reads only the name/length columns.)
        std::fs::write(fa.with_extension("fa.fai"), "chrFAI\t987654321\t6\t1\t2\n").unwrap();
        let mut config = Config::default();
        config.reference = fa.to_string_lossy().into_owned();
        let mut bam_lengths = HashMap::new();
        bam_lengths.insert("chrFAI".to_string(), 111);
        let mut buf = Vec::new();
        print_vcf_header(&mut buf, &config, &bam_lengths).unwrap();
        let header = String::from_utf8(buf).unwrap();
        assert!(header.contains("##contig=<ID=chrFAI,length=987654321>"));
        assert!(!header.contains("length=111"));
    }

    #[test]
    fn test_record() {
        let mut variant = Variant::new();
        variant.ref_allele = "A".to_string();
        variant.var_allele = "G".to_string();
        variant.start_pos = 100;
        variant.end_pos = 100;
        variant.total_pos_cov = 100;
        variant.pos_coverage = 10;
        variant.ref_fwd_cov = 40;
        variant.ref_rev_cov = 50;
        variant.fwd = 4;
        variant.rev = 6;
        variant.frequency = 0.1;
        variant.mean_position = 20.0;
        variant.pstd = true;
        variant.mean_quality = 30.0;
        variant.qstd = true;
        variant.mean_mapping_quality = 60.0;
        variant.hq_lq_ratio = 2.0;
        variant.hi_freq = 0.1;
        variant.msi = 0.5;
        variant.msint = 1;
        variant.nm = 1.0;
        variant.hicnt = 10;
        variant.hicov = 100;
        variant.left_seq = "ACGT".to_string();
        variant.right_seq = "TGCA".to_string();
        variant.var_type = "SNV".to_string();
        variant.bias = "2;2".to_string();

        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        let config = Config::default();
        let filters = filter_variant(&variant, &config, 0, None, 1.0, "1.5");
        let rec = format_vcf_record(&variant, &region, &config, &filters, 1.0, "1.5", None);
        assert!(rec.contains("chr1\t100\t.\tA\tG"));
        assert!(rec.contains("SAMPLE=SAMPLE"));
    }

    #[test]
    fn format_vcf_record_into_matches_one_shot_and_clears() {
        // Task 6 pin (behavior only): the reused-buffer writer is byte-equal
        // to the one-shot fn, `clear()`s per row, and keeps the -p survivor
        // path (ref==alt → ALT ".", GT 0/0) plus the amp GDAMP path.
        let config = Config::default();
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut survivor = amplicon_passing_variant();
        survivor.var_type = String::new();
        survivor.var_allele = survivor.ref_allele.clone();
        let filters = filter_variant(&survivor, &config, 0, None, 1.0, "1.5");
        let rec = format_vcf_record(&survivor, &region, &config, &filters, 1.0, "1.5", None);
        let mut buf = String::new();
        format_vcf_record_into(
            &mut buf, &survivor, &region, &config, &filters, 1.0, "1.5", None,
        );
        assert_eq!(buf, rec);
        assert!(buf.contains("\t0/0:"), "GT 0/0: {buf}");

        // Reuse the same buffer for a longer SNV record: exact match means
        // no tail leakage from the previous row and no elided row.
        let mut snv = amplicon_passing_variant();
        snv.left_seq = "ACGTACGTACGTACGTACGT".to_string();
        snv.right_seq = "TGCATGCATGCATGCATGCA".to_string();
        let filters2 = filter_variant(&snv, &config, 0, None, 1.0, "1.5");
        let rec2 = format_vcf_record(&snv, &region, &config, &filters2, 1.0, "1.5", None);
        format_vcf_record_into(
            &mut buf, &snv, &region, &config, &filters2, 1.0, "1.5", None,
        );
        assert_eq!(buf, rec2);

        // Amplicon path: GDAMP tags, no DUPRATE/SPLITREAD.
        let amp = Some((4, 4, 0, false));
        let filters3 = filter_variant(&snv, &config, 0, amp, 1.0, "1.5");
        let rec3 = format_vcf_record(&snv, &region, &config, &filters3, 1.0, "1.5", amp);
        format_vcf_record_into(&mut buf, &snv, &region, &config, &filters3, 1.0, "1.5", amp);
        assert_eq!(buf, rec3);
        assert!(buf.contains("GDAMP=4;TLAMP=4;NCAMP=0;AMPFLAG=0"));
    }

    #[test]
    fn test_filters() {
        let config = Config::default();

        // 1. Total depth filter (d3)
        let mut variant = Variant::new();
        variant.ref_allele = "A".to_string();
        variant.var_allele = "G".to_string();
        variant.total_pos_cov = 2; // dp < 3
        variant.hicnt = 1;
        variant.hi_freq = 0.1; // hicnt * hiaf = 0.1 < 0.5
        let filters = filter_variant(&variant, &config, 0, None, 1.0, "1.5");
        assert!(filters.contains(&"d3".to_string()));

        // 2. Frequency filter tag uses config.af_threshold (= var2vcf_valid.pl's
        //    $Freq from -f, default 0.02; harness runs pass it explicitly).
        let mut variant = Variant::new();
        variant.ref_allele = "A".to_string();
        variant.var_allele = "G".to_string();
        variant.total_pos_cov = 100;
        variant.hicnt = 10;
        variant.hi_freq = 0.1;
        variant.frequency = 0.005; // af < 0.01 (default af_threshold)
        let filters = filter_variant(&variant, &config, 0, None, 1.0, "1.5");
        assert!(filters.contains(&"f0.01".to_string()));

        // With -f 0.001 the same AF stays above threshold: annotated never,
        // matching perl :159 (`push @filters,"f$Freq" if $af < $Freq`).
        let mut loose = config.clone();
        loose.af_threshold = 0.001;
        let filters = filter_variant(&variant, &loose, 0, None, 1.0, "1.5");
        assert!(!filters.iter().any(|f| f.starts_with('f')));

        // And a sub-threshold AF gets the exact -f value in the tag.
        variant.frequency = 0.0005;
        let filters = filter_variant(&variant, &loose, 0, None, 1.0, "1.5");
        assert!(filters.contains(&"f0.001".to_string()));
    }

    // ---- amplicon writer deltas (var2vcf_valid.pl $isamp branches) — W4.5d ----

    fn amplicon_passing_variant() -> Variant {
        // Passes every filter: dp>=3, hicnt>=2, af high, pmean>=8, pstd set,
        // qual>=22.5, mapq>=10, sn>=1.5, nm<5.25.
        let mut v = Variant::new();
        v.ref_allele = "A".to_string();
        v.var_allele = "G".to_string();
        v.start_pos = 100;
        v.end_pos = 100;
        v.total_pos_cov = 50;
        v.pos_coverage = 30;
        v.hicnt = 30;
        v.hicov = 50;
        v.ref_fwd_cov = 5;
        v.ref_rev_cov = 15;
        v.fwd = 10;
        v.rev = 20;
        v.frequency = 0.6;
        v.pstd = true;
        v.mean_position = 20.0;
        v.mean_quality = 35.0;
        v.mean_mapping_quality = 60.0;
        v.hq_lq_ratio = 2.0;
        v.nm = 1.0;
        v.var_type = "SNV".to_string();
        v
    }

    #[test]
    fn test_amp_record_has_gdamp_tags_and_no_sv_or_duprate() {
        let config = Config::default();
        let variant = amplicon_passing_variant();
        let region = Region {
            chr: "11".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let amp = Some((4, 4, 0, false));
        let filters = filter_variant(&variant, &config, 0, amp, 1.0, "1.5");
        assert_eq!(filters, Vec::<String>::new());
        let rec = format_vcf_record(&variant, &region, &config, &filters, 1.0, "1.5", amp);
        assert!(rec.contains("GDAMP=4;TLAMP=4;NCAMP=0;AMPFLAG=0"));
        assert!(!rec.contains("DUPRATE"));
        assert!(!rec.contains("SPLITREAD"));
        assert!(!rec.contains("SPANPAIR"));
    }

    #[test]
    fn test_amp_bias_filter_rules() {
        // ports var2vcf_valid.pl:185 — AMPBIAS iff gamp < tamp-ncamp || ampflag.
        let config = Config::default();
        let variant = amplicon_passing_variant();

        // gamp(2) < tamp(4) - ncamp(1) → AMPBIAS.
        let filters = filter_variant(&variant, &config, 0, Some((2, 4, 1, false)), 1.0, "1.5");
        assert!(filters.contains(&"AMPBIAS".to_string()));

        // gamp(3) == tamp(4) - ncamp(1), no flag → clean.
        let filters = filter_variant(&variant, &config, 0, Some((3, 4, 1, false)), 1.0, "1.5");
        assert!(!filters.contains(&"AMPBIAS".to_string()));

        // Counts equal but ampflag set → AMPBIAS (perl truthy $ampflag).
        let filters = filter_variant(&variant, &config, 0, Some((4, 4, 0, true)), 1.0, "1.5");
        assert!(filters.contains(&"AMPBIAS".to_string()));
    }

    #[test]
    fn test_amp_pstd_suppressed() {
        // ports var2vcf_valid.pl:161 — pSTD filter skipped when $isamp.
        let config = Config::default();
        let mut variant = amplicon_passing_variant();
        variant.pstd = false;
        variant.frequency = 0.1;

        let filters = filter_variant(&variant, &config, 0, Some((1, 1, 0, false)), 1.0, "1.5");
        assert!(!filters.contains(&"pSTD".to_string()));

        let filters = filter_variant(&variant, &config, 0, None, 1.0, "1.5");
        assert!(filters.contains(&"pSTD".to_string()));
    }

    #[test]
    fn test_amp_ref_row_alt_dot_gt_00_single_ad() {
        // ports var2vcf_valid.pl:216-231 — ref==alt rows (-p pileup reference
        // calls) become ALT=".", GT=0/0 with single-value AD in ANY mode; the
        // MRE11a slice emits these.
        let config = Config::default();
        let mut variant = amplicon_passing_variant();
        variant.var_type = String::new(); // → TYPE=REF (:144)
        variant.var_allele = variant.ref_allele.clone(); // ref==alt row (-p)
        let region = Region {
            chr: "11".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let amp = Some((1, 1, 0, false));
        let filters = filter_variant(&variant, &config, 0, amp, 1.0, "1.5");
        let rec = format_vcf_record(&variant, &region, &config, &filters, 1.0, "1.5", amp);
        let fields: Vec<&str> = rec.split('\t').collect();
        assert_eq!(fields[4], "."); // ALT
        let info = fields[7];
        assert!(info.starts_with("SAMPLE=SAMPLE;TYPE=REF;"));
        let sample_col = fields[9];
        let vals: Vec<&str> = sample_col.split(':').collect();
        assert_eq!(vals[0], "0/0"); // GT
                                    // AD = "rd,vd" whenever $vd ne "0" (perl :229) — REF rows still carry
                                    // their variant-depth column; single-value AD only when vd == 0.
        assert_eq!(vals[3], "20,30");

        let mut zero_vd = amplicon_passing_variant();
        zero_vd.ref_allele = "C".to_string();
        zero_vd.var_allele = "C".to_string();
        zero_vd.var_type = String::new();
        zero_vd.pos_coverage = 0;
        let rec0 = format_vcf_record(&zero_vd, &region, &config, &filters, 1.0, "1.5", amp);
        let vals0: Vec<&str> = rec0.split('\t').nth(9).unwrap().split(':').collect();
        assert_eq!(vals0[3], "20"); // rd only (:228)
    }

    #[test]
    fn test_simple_mode_still_emits_sv_and_duprate() {
        // Guard: None keeps the W4.5a simple behavior byte-for-byte.
        let config = Config::default();
        let mut variant = amplicon_passing_variant();
        variant.var_allele = "<DUP130>".to_string();
        variant.end_pos = 140; // SVLEN = end - start (perl :206)
        variant.sv = "3-4".to_string();
        variant.duprate = 0.25;
        let region = Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let filters = filter_variant(&variant, &config, 0, None, 1.0, "1.5");
        let rec = format_vcf_record(&variant, &region, &config, &filters, 1.0, "1.5", None);
        assert!(rec.contains("SVTYPE=DUP130;SVLEN=40"));
        assert!(rec.contains("SPLITREAD=3;SPANPAIR=4"));
        // P2: default (no-fisher) DUPRATE is the 1dp 36-col cell — HALF_EVEN
        // (0.25 → 0.2); the 2dp form is the --fisher path (SimpleOutputVariant
        // .java:223 vs :175). See test_duprate_pipeline_formats.
        assert!(rec.contains("DUPRATE=0.2"));
        assert!(!rec.contains("GDAMP"));
    }

    // ---- var2vcf_paired.pl port tests (W4.5c) ----

    fn somatic_sv(
        v1: crate::variations::Variant,
        v2: Option<crate::variations::Variant>,
        status: &str,
    ) -> crate::postprocess::somatic::SomaticVariant {
        crate::postprocess::somatic::SomaticVariant {
            variant1: v1,
            variant2: v2,
            status: status.to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        }
    }

    fn clean_normal() -> crate::variations::Variant {
        // Passes every normal-side gate: dp>=5, vd>=3, af>=0.01, pmean>=8,
        // pstd set, qual>=22.5, sn>=1.5, nm<5.25, bias != 2;1.
        let mut v = crate::variations::Variant::new();
        v.ref_allele = "A".to_string();
        v.var_allele = "G".to_string();
        v.total_pos_cov = 50;
        v.pos_coverage = 10;
        v.ref_fwd_cov = 20;
        v.ref_rev_cov = 20;
        v.fwd = 5;
        v.rev = 5;
        v.frequency = 0.2;
        v.mean_position = 30.0;
        v.pstd = true;
        v.mean_quality = 35.0;
        v.qstd = true;
        v.mean_mapping_quality = 60.0;
        v.hq_lq_ratio = 2.0;
        v.hi_freq = 0.2;
        v.bias = "0;0".to_string();
        v
    }

    #[test]
    fn test_paired_header_two_samples() {
        let mut config = Config::default();
        config.sample = "SAMPLE".to_string();
        config.af_threshold = 0.02;
        let lengths = HashMap::new();
        let mut buf = Vec::new();
        print_paired_vcf_header(&mut buf, &config, &lengths).unwrap();
        let h = String::from_utf8(buf).unwrap();
        // two-sample #CHROM with -match suffix (:43-49,115)
        assert!(h.contains(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\tSAMPLE-match"
        ));
        // paired-specific INFO/FILTER lines (:69-75,:82-87)
        assert!(h.contains("##INFO=<ID=STATUS"));
        assert!(h.contains("##INFO=<ID=SSF"));
        assert!(h.contains(r#"##FILTER=<ID=MAF0.05"#));
        assert!(h.contains(r#"##FILTER=<ID=P0.05"#));
        assert!(h.contains(r#"##FILTER=<ID=DIFF0.2"#));
        assert!(h.contains(r#"##FILTER=<ID=d5,"#));
        assert!(h.contains(r#"##FILTER=<ID=v3,"#));
        // MQ header uses default MQMEAN=0 (:24)
        assert!(h.contains(r#"##FILTER=<ID=Q0,"#));
        // FORMAT block carries the 19 paired keys incl ADJAF/BIAS (:94-112)
        assert!(h.contains(r#"##FORMAT=<ID=ADJAF"#));
        assert!(h.contains(r#"##FORMAT=<ID=ODDRATIO"#));
    }

    #[test]
    fn paired_header_takes_only_first_two_sample_fields() {
        let lengths = HashMap::new();

        // ports var2vcf_paired.pl:46 — `($sample, $samplem) = split(/\|/, $opt_N)`
        let mut config = Config::default();
        config.sample = "TUMOR|NORMAL|extra".to_string();
        let mut buf = Vec::new();
        print_paired_vcf_header(&mut buf, &config, &lengths).unwrap();
        let h = String::from_utf8(buf).unwrap();
        assert!(
            h.ends_with("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n"),
            "{h}"
        );

        // Perl `split` drops trailing empty fields, so `TUMOR|` falls back to `TUMOR-match`
        // (var2vcf_paired.pl:46-47).
        config.sample = "TUMOR|".to_string();
        let mut buf = Vec::new();
        print_paired_vcf_header(&mut buf, &config, &lengths).unwrap();
        let h = String::from_utf8(buf).unwrap();
        assert!(
            h.ends_with(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tTUMOR-match\n"
            ),
            "{h}"
        );
    }

    #[test]
    fn test_paired_germline_passthrough_and_status_annotation() {
        let config = Config::default(); // freq 0.01
                                        // Tumor fails q22.5 only; normal is clean → germline passthrough (:217-219).
        let mut tumor = clean_normal();
        tumor.var_type = "SNV".to_string();
        tumor.start_pos = 100;
        tumor.end_pos = 100;
        tumor.mean_quality = 10.0;
        let rec = format_paired_vcf_record(
            &somatic_sv(tumor.clone(), Some(clean_normal()), "Germline"),
            "chr1",
            &config,
        );
        assert_eq!(rec.filter_str(), "PASS");
        let full = finish_paired_records(vec![rec], 0);
        let line = &full[0];
        assert!(line.contains("\tPASS\tSTATUS=Germline;SAMPLE=SAMPLE;TYPE=SNV;DP=50;VD=10;AF="));
        // BIAS comma-form (:222-225) and GT from af=0.2 → 0/1 (:220)
        assert!(line.contains(":40,10:0.2:0,0:"), "BIAS field: {}", line);
        assert!(line.contains("0/1:50:10:"), "tumor sample field: {}", line);

        // Same tumor but normal ALSO filtered (low depth) → filters stand.
        let mut bad_normal = clean_normal();
        bad_normal.total_pos_cov = 3; // < d5 → filters2 non-empty
        let rec2 = format_paired_vcf_record(
            &somatic_sv(tumor, Some(bad_normal), "Germline"),
            "chr1",
            &config,
        );
        assert_eq!(rec2.filter_str(), "q22.5");
    }

    #[test]
    fn test_paired_strongsomatic_depth_exception() {
        let config = Config::default();
        // Tumor dp1=4 < d5 and low qual; deep normal without variant makes the
        // total one-sided p tiny → StrongSomatic suppresses d5/v3 (:156-161),
        // leaving only q22.5. Normal vd2=0<3 keeps filters2 non-empty so the
        // germline passthrough cannot mask the result.
        let mut tumor = crate::variations::Variant::new();
        tumor.ref_allele = "C".to_string();
        tumor.var_allele = "T".to_string();
        tumor.total_pos_cov = 4;
        tumor.pos_coverage = 4;
        tumor.ref_fwd_cov = 0;
        tumor.ref_rev_cov = 0;
        tumor.fwd = 4;
        tumor.rev = 0;
        tumor.frequency = 1.0; // af*vd = 4 >= 0.5
        tumor.mean_position = 30.0;
        tumor.pstd = true;
        tumor.mean_quality = 10.0; // → q22.5
        tumor.qstd = true;
        tumor.mean_mapping_quality = 60.0;
        tumor.hq_lq_ratio = 2.0;
        tumor.var_type = "SNV".to_string();
        let mut normal = crate::variations::Variant::new();
        normal.total_pos_cov = 200;
        normal.pos_coverage = 0;
        normal.pstd = true;

        let rec = format_paired_vcf_record(
            &somatic_sv(tumor.clone(), Some(normal.clone()), "StrongSomatic"),
            "chr1",
            &config,
        );
        assert_eq!(rec.filter_str(), "q22.5", "d5/v3 suppressed, q22.5 stands");

        // Control: any other status keeps the depth filters (order :156→:169).
        let rec2 = format_paired_vcf_record(
            &somatic_sv(tumor, Some(normal), "Germline"),
            "chr1",
            &config,
        );
        assert_eq!(rec2.filter_str(), "d5;q22.5");
    }

    #[test]
    fn test_paired_ss_exception_compares_round5_ptot() {
        // Boundary: true total-Fisher p = 0.1499968 (<0.15 raw) but testsomatic.R
        // writes round(p,5) = 0.15 into the table and perl numifies "0.15", so
        // 0.15 < 0.15 is FALSE and the StrongSomatic depth exception must be
        // DENIED (d5 stands). Total table (refFwd=3, refRev=0, altFwd=210,
        // altRev=187); flips if the comparison ever sees unrounded p-values.
        let config = Config::default();
        let mut tumor = crate::variations::Variant::new();
        tumor.ref_allele = "C".to_string();
        tumor.var_allele = "T".to_string();
        tumor.total_pos_cov = 3; // dp1 < 5
        tumor.pos_coverage = 3; // vd1 = 3, tref = 0
        tumor.frequency = 1.0; // af*vd = 3 >= 0.5
        tumor.mean_position = 30.0;
        tumor.pstd = true;
        tumor.mean_quality = 10.0; // q22.5 remains visible when d5/v3 suppressed
        tumor.qstd = true;
        tumor.mean_mapping_quality = 60.0;
        tumor.hq_lq_ratio = 2.0;
        tumor.var_type = "SNV".to_string(); // SNV+mapq<10 pushes Q0
        let mut normal = clean_normal();
        normal.total_pos_cov = 397; // vd2=210 + rref=187
        normal.pos_coverage = 210;
        normal.mean_quality = 10.0; // keeps filters2 non-empty (no passthrough)

        let rec = format_paired_vcf_record(
            &somatic_sv(tumor.clone(), Some(normal.clone()), "StrongSomatic"),
            "chr1",
            &config,
        );
        assert!(
            rec.filter_str().contains("d5"),
            "round-5 ptot=0.15 must NOT grant the exception: {}",
            rec.filter_str()
        );

        // Control: clearly significant p (deep clean normal) still grants it.
        let mut deep = clean_normal();
        deep.total_pos_cov = 300;
        deep.pos_coverage = 0;
        deep.mean_quality = 10.0; // keeps filters2 non-empty (no passthrough)
        let rec2 = format_paired_vcf_record(
            &somatic_sv(tumor, Some(deep), "StrongSomatic"),
            "chr1",
            &config,
        );
        assert_eq!(
            rec2.filter_str(),
            "q22.5",
            "tiny p grants d5/v3 suppression"
        );
    }

    #[test]
    fn test_paired_gt_thresholds_and_bias_zero_form() {
        let config = Config::default();
        let mut tumor = clean_normal();
        tumor.frequency = 0.9; // 1-af < GTFREQ → 1/1
        tumor.bias = "0".to_string(); // bare zero → "0,0" (:224-225)
        let rec = format_paired_vcf_record(
            &somatic_sv(tumor, Some(clean_normal()), "Somatic"),
            "chr1",
            &config,
        );
        assert!(
            rec.as_str().contains("1/1:"),
            "gt 1/1 expected: {}",
            rec.as_str()
        );
        assert!(
            rec.as_str().contains(":0,0:"),
            "bias 0→0,0: {}",
            rec.as_str()
        );
    }

    #[test]
    fn test_finish_paired_records_delays_and_flushes_in_order() {
        let config = Config::default();
        let mk = |start: i32| {
            let mut t = clean_normal();
            t.start_pos = start;
            t.end_pos = start;
            t.var_type = "SNV".to_string();
            format_paired_vcf_record(&somatic_sv(t, None, "Somatic"), "chr1", &config)
        };
        // Two records: first must be buffered until the second arrives, final
        // flush emits both in order (:233-236,248-250). With c=0 no Cluster tag.
        let lines = finish_paired_records(vec![mk(200), mk(300)], 0);
        assert_eq!(lines.len(), 2);
        assert!(lines[0].starts_with("chr1\t200\t."));
        assert!(lines[1].starts_with("chr1\t300\t."));
        assert!(!lines.iter().any(|l| l.contains("Cluster")));
    }

    // ---- P2 byte-exactness pass (writer formatting family) ----

    /// Shared record with the four divergence inputs set.
    fn p2_variant() -> Variant {
        let mut v = amplicon_passing_variant();
        v.pos_coverage = 4; // vd=4 → log2 = 2 exactly
        v.mean_quality = 35.47; // table-rounded 35.5
        v.hi_freq = 1.0;
        v.duprate = 0.126;
        v
    }

    fn info_field<'a>(record: &'a str, tag: &str) -> &'a str {
        let info: Vec<&str> = record.split('\t').nth(7).unwrap().split(';').collect();
        info.iter()
            .find(|p| p.starts_with(tag))
            .unwrap_or_else(|| panic!("tag {} missing in {}", tag, record))
    }

    #[test]
    fn test_qual_uses_table_rounded_qual() {
        // ports var2vcf_valid.pl:190 — multiplicand is the HALF_EVEN 1dp table
        // cell: int(2 * 35.5) = 71, where the raw mean gives int(2 * 35.47) = 70.
        let config = Config::default();
        let region = Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "T".to_string(),
            amplicon: None,
        };
        let rec = format_vcf_record(&p2_variant(), &region, &config, &[], 1.0, "0", None);
        assert_eq!(rec.split('\t').nth(5).unwrap(), "71");
        // `($vd le 1)` string-compare → QUAL 0 for vd ≤ 1.
        let mut v1 = p2_variant();
        v1.pos_coverage = 1;
        let rec1 = format_vcf_record(&v1, &region, &config, &[], 1.0, "0", None);
        assert_eq!(rec1.split('\t').nth(5).unwrap(), "0");
    }

    #[test]
    fn test_paired_qual_uses_table_rounded_qual() {
        // ports var2vcf_paired.pl:228 — vd1 > vd2 picks side 1 with its ROUNDED
        // qual: int(2 * 35.5) = 71 (raw mean would print 70).
        let config = Config::default();
        let mut t = clean_normal();
        t.pos_coverage = 4;
        t.mean_quality = 35.47;
        let mut n = clean_normal();
        n.pos_coverage = 3;
        let sv = crate::postprocess::somatic::SomaticVariant {
            variant1: t,
            variant2: Some(n),
            status: "Somatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let pr = format_paired_vcf_record(&sv, "chr1", &config);
        assert_eq!(pr.as_str().split('\t').nth(5).unwrap(), "71");
    }

    #[test]
    fn test_paired_sample_field_into_clears_and_is_deterministic() {
        // Reuse-contract pin: `_into` clears any previous content (no
        // bleed-through between the tumor/normal columns or across rows)
        // and is deterministic for the same inputs.
        let v = clean_normal();
        let oddratio = ("0.5".to_string(), 0.5);
        let mut buf = String::new();
        buf.push_str("LONGER-PREVIOUS-ROW-CONTENT-THAT-MUST-VANISH");
        paired_sample_field_into(&mut buf, &v, "0/1", 0.5, &oddratio, false);
        let first = buf.clone();
        assert!(first.starts_with("0/1:"), "gt leads: {first}");
        assert!(
            !first.contains("VANISH"),
            "previous content cleared: {first}"
        );
        paired_sample_field_into(&mut buf, &v, "0/1", 0.5, &oddratio, false);
        assert_eq!(buf, first, "same inputs, same bytes");
        // Different genotype takes a different path through the same buffer.
        paired_sample_field_into(&mut buf, &v, "1/1", 0.5, &oddratio, false);
        assert!(buf.starts_with("1/1:"), "gt leads: {buf}");
        assert_ne!(buf, first);
    }

    #[test]
    fn test_hiaf_raw_table_cell_format() {
        // Simple writer HIAF must be Java's RAW DecimalFormat("0.0000") cell
        // (zeros kept — R echoes it verbatim via recycled colClasses):
        // oracle bytes e.g. HIAF=1.0000 / HIAF=0.0610.
        let config = Config::default();
        let region = Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "T".to_string(),
            amplicon: None,
        };
        let rec = format_vcf_record(&p2_variant(), &region, &config, &[], 1.0, "0", None);
        assert_eq!(info_field(&rec, "HIAF="), "HIAF=1.0000");
        let mut v = p2_variant();
        v.hi_freq = 0.061;
        let rec = format_vcf_record(&v, &region, &config, &[], 1.0, "0", None);
        assert_eq!(info_field(&rec, "HIAF="), "HIAF=0.0610");
        let mut z = p2_variant();
        z.hi_freq = 0.0;
        let rec = format_vcf_record(&z, &region, &config, &[], 1.0, "0", None);
        assert_eq!(info_field(&rec, "HIAF="), "HIAF=0");
    }

    #[test]
    fn test_oddratio_reciprocal_perl_stringification() {
        // ports var2vcf_valid.pl:147-151/:236 — reciprocal in (0,1) is
        // stringified like Perl's default NV interpolation (%.15g), everything
        // else passes the table string through. Expected values verified with
        // `perl -e 'printf "%.15g", 1/x'`; the first two are live oracle forms.
        assert_eq!(perl_num_str(0.54193_f64.recip()), "1.84525676747919");
        assert_eq!(perl_num_str(0.0992_f64.recip()), "10.0806451612903");
        assert_eq!(perl_num_str(4.0), "4"); // trailing zeros/dot trimmed
        assert_eq!(perl_num_str(-2.5), "-2.5");

        let config = Config::default();
        let region = Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "T".to_string(),
            amplicon: None,
        };
        let rec = format_vcf_record(&p2_variant(), &region, &config, &[], 1.0, "0.54193", None);
        assert_eq!(info_field(&rec, "ODDRATIO="), "ODDRATIO=1.84525676747919");
        // ≥1 passthrough keeps the exact table string; Inf → 0 (:147-148).
        let rec = format_vcf_record(&p2_variant(), &region, &config, &[], 1.0, "1.67216", None);
        assert_eq!(info_field(&rec, "ODDRATIO="), "ODDRATIO=1.67216");
        let rec = format_vcf_record(&p2_variant(), &region, &config, &[], 1.0, "Inf", None);
        assert_eq!(info_field(&rec, "ODDRATIO="), "ODDRATIO=0");
    }

    #[test]
    fn test_duprate_pipeline_formats() {
        // Without --fisher the oracle's DUPRATE is the 36-col cell
        // (DecimalFormat("0.0"), SimpleOutputVariant.java:223) echoed stripped by
        // R → 1dp; with --fisher Perl consumes the 38-col cell directly
        // (getRoundedValueToPrint("0.00"), :175) → 2dp.
        let mut config = Config::default();
        config.fisher = false;
        let region = Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "T".to_string(),
            amplicon: None,
        };
        let rec = format_vcf_record(&p2_variant(), &region, &config, &[], 1.0, "0", None);
        assert_eq!(info_field(&rec, "DUPRATE="), "DUPRATE=0.1");
        config.fisher = true;
        let rec = format_vcf_record(&p2_variant(), &region, &config, &[], 1.0, "0", None);
        assert_eq!(info_field(&rec, "DUPRATE="), "DUPRATE=0.13");
    }

    #[test]
    fn test_var2vcf_valid_zero_af_threshold_falls_back_to_0_02() {
        // Bug D (`var2vcf_valid.pl:21` `my $Freq = $opt_f ? $opt_f : 0.02;`):
        // when `-f 0` (`af_threshold == 0.0`) is passed in single-sample mode,
        // Perl treats `0` as falsy and uses `0.02` for the header `##FILTER=<ID=f0.02>`,
        // the `f0.02` filter check, and the `GT` `0/1 vs 0/0` threshold.
        let mut config = Config::default();
        config.af_threshold = 0.0;
        let mut header_buf = Vec::new();
        print_vcf_header(&mut header_buf, &config, &HashMap::new()).unwrap();
        let header_str = String::from_utf8(header_buf).unwrap();
        assert!(
            header_str.contains("##FILTER=<ID=f0.02,Description=\"Allele frequency < 0.02\">"),
            "var2vcf_valid header with -f 0 must emit f0.02"
        );

        let mut low_af_var = p2_variant();
        low_af_var.frequency = 0.01;
        let filters = filter_variant(&low_af_var, &config, 0, None, 1.0, "1.0");
        assert!(
            filters.contains(&"f0.02".to_string()),
            "variant with AF=0.01 under -f 0 must receive f0.02 filter"
        );
        let region = Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(110),
            gene: "T".to_string(),
            amplicon: None,
        };
        let rec = format_vcf_record(&low_af_var, &region, &config, &filters, 1.0, "1.0", None);
        let sample_col = rec.split('\t').nth(9).unwrap();
        assert!(
            sample_col.starts_with("0/0:"),
            "variant with AF=0.01 < 0.02 under -f 0 must have GT=0/0, got {sample_col}"
        );

        // Conversely, `-f 0.0` is a truthy string in Perl (`"0.0"`), so
        // `af_threshold_truthy_zero = true` preserves `0.0` instead of `0.02`.
        config.af_threshold_truthy_zero = true;
        let filters_truthy = filter_variant(&low_af_var, &config, 0, None, 1.0, "1.0");
        assert!(
            !filters_truthy.iter().any(|f| f.starts_with('f')),
            "variant with AF=0.01 under truthy -f 0.0 must not receive f0.02 filter"
        );
        let rec_truthy = format_vcf_record(
            &low_af_var,
            &region,
            &config,
            &filters_truthy,
            1.0,
            "1.0",
            None,
        );
        let sample_col_truthy = rec_truthy.split('\t').nth(9).unwrap();
        assert!(
            sample_col_truthy.starts_with("0/1:"),
            "variant with AF=0.01 >= 0.0 under truthy -f 0.0 must have GT=0/1, got {sample_col_truthy}"
        );
    }

    #[test]
    fn paired_vcf_uses_half_even_rounding() {
        // Verify paired_or_transform, hiaf_cell, and nm_str use round_half_even
        let inf_or = paired_or_transform("Inf");
        assert_eq!((inf_or.0.as_str(), inf_or.1), ("0", 0.0));
        // 1.0 / 0.8 = 1.25 -> "1.25", 1.25
        let rec_or = paired_or_transform("0.8");
        assert_eq!((rec_or.0.as_str(), rec_or.1), ("1.25", 1.25));
        assert_eq!(hiaf_cell(0.125), "0.1250");

        let config = Config::default();
        let mut t = clean_normal();
        t.mean_mapping_quality = 42.5; // half-even 0dp -> 42
        t.nm = 1.25; // half-even 1dp -> 1.2
        t.msi = 2.125; // half-even 3dp -> 2.125
        let sv = somatic_sv(t.clone(), Some(clean_normal()), "Somatic");
        let rec = format_paired_vcf_record(&sv, "chr1", &config);
        assert!(rec.as_str().contains("MSI=2.125;"), "{}", rec.as_str());
        assert!(rec.as_str().contains(":42:"), "{}", rec.as_str());

        // Two-stage .var (1dp) -> var2vcf_paired.pl sprintf("%.0f") (0dp) rounding:
        // 32.53846 -> 32.5 in .var -> 32 in paired VCF FORMAT:MQ (not 33).
        let mut t_two_stage = clean_normal();
        t_two_stage.mean_mapping_quality = 423.0 / 13.0;
        let sv_two_stage = somatic_sv(t_two_stage, Some(clean_normal()), "Somatic");
        let rec_two_stage = format_paired_vcf_record(&sv_two_stage, "chr1", &config);
        assert!(
            rec_two_stage.as_str().contains(":32:"),
            "{}",
            rec_two_stage.as_str()
        );

        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(200),
            gene: "T".to_string(),
            amplicon: None,
        };
        let single = format_vcf_record(&t, &region, &config, &[], 1.0, "1.0", None);
        assert!(single.contains("NM=1.2;"), "{single}");

        // CRISPR INFO tag when crispr_cutting_site is set (var2vcf_valid.pl:310)
        let mut crispr_cfg = Config::default();
        crispr_cfg.crispr_cutting_site = Some(50);
        let mut t_crispr = clean_normal();
        t_crispr.crispr = 3;
        let single_crispr =
            format_vcf_record(&t_crispr, &region, &crispr_cfg, &[], 1.0, "1.0", None);
        assert!(
            single_crispr.contains(";CRISPR=3;"),
            "expected ;CRISPR=3; in INFO column, got: {single_crispr}"
        );

        // --fisher VCF preserves Java getRoundedValueToPrint trailing '.' on fractional
        // values that round to integers (e.g., SN=2.0001 -> "SN=2." with --fisher vs "SN=2" without).
        let mut t_sn = clean_normal();
        t_sn.hq_lq_ratio = 2.0001;
        let mut fisher_cfg = Config::default();
        fisher_cfg.fisher = true;
        let vcf_no_fisher = format_vcf_record(&t_sn, &region, &config, &[], 1.0, "1.0", None);
        let vcf_fisher = format_vcf_record(&t_sn, &region, &fisher_cfg, &[], 1.0, "1.0", None);
        assert!(
            vcf_no_fisher.contains(";SN=2;"),
            "expected ;SN=2; without --fisher, got: {vcf_no_fisher}"
        );
        assert!(
            vcf_fisher.contains(";SN=2.;"),
            "expected ;SN=2.; with --fisher, got: {vcf_fisher}"
        );

        // omit_end_tag (-E / --no-end, ports var2vcf_valid.pl -E): omits ;END= uniformly on
        // single-sample SNVs and <DEL> SVs while keeping ;SVTYPE=DEL;SVLEN=... on SVs.
        let mut with_end_cfg = Config::default();
        with_end_cfg.omit_end_tag = false;
        let mut no_end_cfg = Config::default();
        no_end_cfg.omit_end_tag = true;
        let snv_var = amplicon_passing_variant();
        let snv_with_end =
            format_vcf_record(&snv_var, &region, &with_end_cfg, &[], 1.0, "1.0", None);
        let snv_no_end = format_vcf_record(&snv_var, &region, &no_end_cfg, &[], 1.0, "1.0", None);
        assert!(
            snv_with_end.contains(";END=100;"),
            "expected ;END=100; when omit_end_tag=false, got: {snv_with_end}"
        );
        assert!(
            !snv_no_end.contains(";END="),
            "expected ;END= omitted when omit_end_tag=true, got: {snv_no_end}"
        );

        let mut del_sv = amplicon_passing_variant();
        del_sv.var_allele = "<DEL>".to_string();
        del_sv.var_type = "Deletion".to_string();
        del_sv.start_pos = 100;
        del_sv.end_pos = 1500;
        del_sv.sv = "5-2-1".to_string();
        let sv_with_end = format_vcf_record(&del_sv, &region, &with_end_cfg, &[], 1.0, "1.0", None);
        let sv_no_end = format_vcf_record(&del_sv, &region, &no_end_cfg, &[], 1.0, "1.0", None);
        assert!(
            sv_with_end.contains(";END=1500;")
                && sv_with_end.contains(";SVTYPE=DEL;SVLEN=1400;"),
            "expected ;END=1500; and ;SVTYPE=DEL;SVLEN=1400; when omit_end_tag=false, got: {sv_with_end}"
        );
        assert!(
            !sv_no_end.contains(";END=") && sv_no_end.contains(";SVTYPE=DEL;SVLEN=1400;"),
            "expected ;END= omitted while keeping ;SVTYPE=DEL;SVLEN=1400; when omit_end_tag=true, got: {sv_no_end}"
        );
    }

    #[test]
    fn test_perl_reorder_chromosomes_matches_var2vcf_sub_reorder() {
        // 1. hg19 lexicographic input: GL000192.1 has digits 1921 and no '_', so it enters
        //    @chrn after chr10 (10) and before chrX; chrUn_gl000211 has '_' so it stays in @nonchrn.
        let hg19 = [
            "chr1",
            "chr10",
            "chr2",
            "chrX",
            "chrY",
            "chrM",
            "GL000192.1",
            "chrUn_gl000211",
        ];
        assert_eq!(
            perl_reorder_chromosomes(&hg19),
            vec![
                "chr1",
                "chr2",
                "chr10",
                "GL000192.1",
                "chrX",
                "chrY",
                "chrM",
                "chrUn_gl000211"
            ]
        );

        // 2. b37 input: hs37d5 (375) and GL000220.1 (2201) precede X/Y/MT; NC_007605 has '_' so tail.
        let b37 = [
            "1",
            "10",
            "2",
            "X",
            "Y",
            "MT",
            "GL000220.1",
            "hs37d5",
            "NC_007605",
        ];
        assert_eq!(
            perl_reorder_chromosomes(&b37),
            vec![
                "1",
                "2",
                "10",
                "hs37d5",
                "GL000220.1",
                "X",
                "Y",
                "MT",
                "NC_007605"
            ]
        );

        // 3. Upstream Perl elsif drop: when both X and chrX (or Y/chrY, MT/chrM) exist,
        //    chrX/chrY/chrM are dropped; 'M' is not skipped by theelsif block and stays in @nonchrn;
        //    ties in @chrn ('chr1' vs '1') preserve first-seen order.
        let drop_case = ["X", "chrX", "chr1", "1", "Y", "chrY", "MT", "chrM", "M"];
        assert_eq!(
            perl_reorder_chromosomes(&drop_case),
            vec!["chr1", "1", "X", "Y", "MT", "M"]
        );

        // 4. 25-digit chromosome name: exact arbitrary-length digit comparison without u64 overflow.
        let huge_digits = ["chr9999999999999999999999999", "chr10", "chr2"];
        assert_eq!(
            perl_reorder_chromosomes(&huge_digits),
            vec!["chr2", "chr10", "chr9999999999999999999999999"]
        );
    }

    #[test]
    fn test_paired_normal_clean_boolean_and_static_filter_tags() {
        let config = Config::default();

        // 1. Both tumor and normal pass filters -> PASS
        let mut clean_tumor = clean_normal();
        clean_tumor.var_type = "SNV".to_string();
        let rec_both_clean = format_paired_vcf_record(
            &somatic_sv(clean_tumor.clone(), Some(clean_normal()), "Somatic"),
            "chr1",
            &config,
        );
        assert_eq!(rec_both_clean.filter_str(), "PASS");

        // 2. Tumor clean (filters.is_empty()), normal fails (!normal_clean) -> PASS (no -M)
        let mut dirty_normal = clean_normal();
        dirty_normal.pos_coverage = 1; // vd2 < 3 -> !normal_clean
        let rec_tumor_clean_normal_dirty = format_paired_vcf_record(
            &somatic_sv(clean_tumor, Some(dirty_normal.clone()), "Somatic"),
            "chr1",
            &config,
        );
        assert_eq!(rec_tumor_clean_normal_dirty.filter_str(), "PASS");

        // 3. Tumor fails d5, v3, Q0 and normal fails (!normal_clean) -> emits d5;v3;Q0
        let mut low_tumor = clean_normal();
        low_tumor.var_type = "SNV".to_string();
        low_tumor.total_pos_cov = 4; // < d5
        low_tumor.pos_coverage = 2; // < v3
        low_tumor.pstd = true;
        low_tumor.mean_mapping_quality = 5.0; // SNV with mapq < 10 -> Q0
        let rec_both_dirty = format_paired_vcf_record(
            &somatic_sv(low_tumor.clone(), Some(dirty_normal), "Germline"),
            "chr1",
            &config,
        );
        assert_eq!(rec_both_dirty.filter_str(), "d5;v3;Q0");

        // 4. Same failing tumor with a clean normal (normal_clean = true) -> germline passthrough PASS
        let rec_passthrough = format_paired_vcf_record(
            &somatic_sv(low_tumor, Some(clean_normal()), "Germline"),
            "chr1",
            &config,
        );
        assert_eq!(rec_passthrough.filter_str(), "PASS");
    }

    #[test]
    fn format_filtered_vcf_record_into_matches_filter_variant_plus_format_vcf_record_into() {
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(90),
            end: crate::types::Pos1(150),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut config = Config::default();
        config.af_threshold = 0.025;

        // 1. PASS variant
        let pass_var = amplicon_passing_variant();
        let expected_pass_filters = filter_variant(&pass_var, &config, 0, None, 1.0, "1.5");
        assert!(expected_pass_filters.is_empty());
        let mut expected_buf = String::new();
        format_vcf_record_into(
            &mut expected_buf,
            &pass_var,
            &region,
            &config,
            &expected_pass_filters,
            1.0,
            "1.5",
            None,
        );
        let mut actual_buf = String::new();
        format_filtered_vcf_record_into(
            &mut actual_buf,
            &pass_var,
            &region,
            &config,
            0,
            1.0,
            "1.5",
            None,
        );
        assert_eq!(actual_buf, expected_buf);
        assert_eq!(actual_buf.split('\t').nth(6), Some("PASS"));

        // 2. Multi-tag ;-joined filters including f{min_af}
        let mut multi_var = Variant::new();
        multi_var.ref_allele = "AT".to_string();
        multi_var.var_allele = "A".to_string();
        multi_var.start_pos = 100;
        multi_var.end_pos = 101;
        multi_var.total_pos_cov = 2; // d3
        multi_var.pos_coverage = 1;
        multi_var.hicnt = 1; // v2 (1 * 0.01 < 0.5)
        multi_var.hicov = 2;
        multi_var.hi_freq = 0.01;
        multi_var.frequency = 0.01; // f0.025
        multi_var.mean_position = 4.0; // p8
        multi_var.pstd = false; // pSTD
        multi_var.mean_quality = 15.0; // q22.5
        multi_var.mean_mapping_quality = 5.0; // Q10
        multi_var.hq_lq_ratio = 1.0; // SN1.5
        multi_var.nm = 6.0; // NM5.25
        multi_var.msi = 13.5; // MSI12 + LongMSI
        multi_var.msint = 1;
        multi_var.bias = "2;1".to_string(); // Bias
        multi_var.var_type = "Deletion".to_string();

        let expected_multi_filters = filter_variant(&multi_var, &config, 0, None, 0.001, "6.0");
        assert_eq!(
            expected_multi_filters.join(";"),
            "d3;v2;f0.025;p8;pSTD;q22.5;Q10;SN1.5;NM5.25;MSI12;Bias;LongMSI"
        );
        format_vcf_record_into(
            &mut expected_buf,
            &multi_var,
            &region,
            &config,
            &expected_multi_filters,
            0.001,
            "6.0",
            None,
        );
        format_filtered_vcf_record_into(
            &mut actual_buf,
            &multi_var,
            &region,
            &config,
            0,
            0.001,
            "6.0",
            None,
        );
        assert_eq!(actual_buf, expected_buf);

        // 3. Cluster0bp + AMPBIAS ordering (Cluster0bp requires filters.is_empty() before AMPBIAS)
        let amp_bias = Some((1, 3, 0, true));
        let expected_cluster_amp = filter_variant(&pass_var, &config, 105, amp_bias, 1.0, "1.5");
        assert_eq!(expected_cluster_amp, vec!["Cluster0bp", "AMPBIAS"]);
        format_vcf_record_into(
            &mut expected_buf,
            &pass_var,
            &region,
            &config,
            &expected_cluster_amp,
            1.0,
            "1.5",
            amp_bias,
        );
        format_filtered_vcf_record_into(
            &mut actual_buf,
            &pass_var,
            &region,
            &config,
            105,
            1.0,
            "1.5",
            amp_bias,
        );
        assert_eq!(actual_buf, expected_buf);
        assert_eq!(actual_buf.split('\t').nth(6), Some("Cluster0bp;AMPBIAS"));

        // When an earlier filter fires, Cluster0bp is suppressed while AMPBIAS still appends
        let mut low_af_snv = pass_var.clone();
        low_af_snv.frequency = 0.01;
        let expected_no_cluster = filter_variant(&low_af_snv, &config, 105, amp_bias, 1.0, "1.5");
        assert_eq!(expected_no_cluster, vec!["f0.025", "AMPBIAS"]);
        format_vcf_record_into(
            &mut expected_buf,
            &low_af_snv,
            &region,
            &config,
            &expected_no_cluster,
            1.0,
            "1.5",
            amp_bias,
        );
        format_filtered_vcf_record_into(
            &mut actual_buf,
            &low_af_snv,
            &region,
            &config,
            105,
            1.0,
            "1.5",
            amp_bias,
        );
        assert_eq!(actual_buf, expected_buf);

        check_valid_pstd_and_pass_only_semantics(&region);
    }

    fn check_valid_pstd_and_pass_only_semantics(region: &Region) {
        // 1. parse_sv_counts (`var2vcf_valid.pl:198`: `defined($tamp) && $tamp =~ /-/`)
        assert_eq!(parse_sv_counts(""), (0, 0));
        assert_eq!(parse_sv_counts("0"), (0, 0));
        assert_eq!(parse_sv_counts("5"), (0, 0));
        assert_eq!(parse_sv_counts("0-9-1"), (0, 9));
        assert_eq!(parse_sv_counts("5-2-1"), (5, 2));
        assert_eq!(parse_sv_counts("3-4"), (3, 4));

        // 2. `--no-pstd-filter` (`config.vcf_pstd_filter = false`, `var2vcf_valid.pl:30,161`)
        let mut pstd_var = amplicon_passing_variant();
        pstd_var.pstd = false;
        pstd_var.frequency = 0.10; // < 0.35 -> triggers pSTD by default in non-amplicon mode

        let default_cfg = Config::default();
        assert_eq!(
            filter_variant(&pstd_var, &default_cfg, 0, None, 1.0, "1.5"),
            vec!["pSTD"]
        );

        let mut no_pstd_cfg = Config::default();
        no_pstd_cfg.vcf_pstd_filter = false;
        assert!(
            filter_variant(&pstd_var, &no_pstd_cfg, 0, None, 1.0, "1.5").is_empty(),
            "vcf_pstd_filter=false must suppress pSTD in non-amplicon mode"
        );

        // 3. `try_format_filtered_vcf_record_into` with `config.vcf_pass_only` (`var2vcf_valid.pl:187`)
        let mut pass_only_cfg = Config::default();
        pass_only_cfg.vcf_pass_only = true;
        let mut buf = "STALE-CONTENT".to_string();
        let emitted_filtered = try_format_filtered_vcf_record_into(
            &mut buf,
            &pstd_var,
            region,
            &pass_only_cfg,
            0,
            1.0,
            "1.5",
            None,
        );
        assert!(!emitted_filtered, "non-PASS variant must be suppressed");
        assert!(
            buf.is_empty(),
            "suppressed call must clear destination buffer"
        );

        // Amplicon AMPBIAS non-PASS variant is also suppressed under `vcf_pass_only = true`
        let pass_var = amplicon_passing_variant();
        buf.push_str("STALE");
        let emitted_amp_filtered = try_format_filtered_vcf_record_into(
            &mut buf,
            &pass_var,
            region,
            &pass_only_cfg,
            0,
            1.0,
            "1.5",
            Some((1, 4, 0, true)),
        );
        assert!(!emitted_amp_filtered);
        assert!(buf.is_empty());

        // Combining `vcf_pstd_filter = false` + `vcf_pass_only = true` promotes `pstd_var` to PASS
        let mut pass_no_pstd_cfg = pass_only_cfg.clone();
        pass_no_pstd_cfg.vcf_pstd_filter = false;
        let emitted_pass = try_format_filtered_vcf_record_into(
            &mut buf,
            &pstd_var,
            region,
            &pass_no_pstd_cfg,
            0,
            1.0,
            "1.5",
            None,
        );
        assert!(emitted_pass);
        assert_eq!(buf.split('\t').nth(6), Some("PASS"));

        // 4. Mid-allele `<dup-N>` (`#342` family, `var2vcf_valid.pl:199` `$alt =~ /</`):
        //    when `--min-splitreads 0` admits a mid-allele `<dup-12>` variant (`splitreads = 0`),
        //    `format_vcf_record_with_filter` must emit `;SVTYPE=...dup-12...;SVLEN=...` stripping `<`/`>`.
        let mut mid_dup_var = amplicon_passing_variant();
        mid_dup_var.start_pos = 100;
        mid_dup_var.end_pos = 112;
        mid_dup_var.ref_allele = "A".to_string();
        mid_dup_var.var_allele = "ACGT<dup-12>TTAA".to_string();
        mid_dup_var.sv = "0-0-0".to_string();
        let mid_dup_line =
            format_vcf_record(&mid_dup_var, region, &default_cfg, &[], 1.0, "1.5", None);
        assert!(
            mid_dup_line.contains(";SVTYPE=ACGTdup-12TTAA;SVLEN=12;SPLITREAD=0;SPANPAIR=0"),
            "mid-allele <dup-12> must emit SVTYPE/SVLEN matching Perl `$alt =~ /</`: {mid_dup_line}"
        );
    }

    #[test]
    fn format_paired_vcf_record_normal_clean_pass_override_and_multi_filter_parity() {
        let mut config = Config::default();
        config.af_threshold = 0.02;

        // Build tumor failing all tumor gates + tumor Bias + MSI12 (both gate 1 and gate 2)
        let mut tumor = Variant::new();
        tumor.ref_allele = "ATG".to_string();
        tumor.var_allele = "A".to_string(); // len_diff = 2 == msint
        tumor.start_pos = 100;
        tumor.end_pos = 102;
        tumor.total_pos_cov = 4; // d5
        tumor.pos_coverage = 2; // v3
        tumor.ref_fwd_cov = 20;
        tumor.ref_rev_cov = 0;
        tumor.fwd = 0;
        tumor.rev = 2; // p1 < 0.01, OR = Inf -> 0.0 => Bias
        tumor.frequency = 0.01; // f0.02 and < 0.35
        tumor.mean_position = 4.0; // p8
        tumor.pstd = false; // pSTD (vd1 < 5)
        tumor.mean_quality = 15.0; // q22.5
        tumor.mean_mapping_quality = 5.0; // Q0 when SNV
        tumor.hq_lq_ratio = 1.0; // SN1.5
        tumor.nm = 6.0; // NM5.25
        tumor.bias = "2;1".to_string();
        tumor.msi = 15.0; // > 12.0 with msint = 2 => MSI12
        tumor.msint = 2;
        tumor.var_type = "SNV".to_string();

        // Normal passes all normal_clean checks (dp>=5, vd>=3, af>=0.02, pmean>=8, pstd,
        // qual>=22.5, mapq>=0, sn>=1.5, nm<5.25) while ALSO triggering normal-side Bias!
        let mut clean_norm_with_bias = clean_normal();
        clean_norm_with_bias.total_pos_cov = 40;
        clean_norm_with_bias.pos_coverage = 10;
        clean_norm_with_bias.ref_fwd_cov = 30;
        clean_norm_with_bias.ref_rev_cov = 0;
        clean_norm_with_bias.fwd = 0;
        clean_norm_with_bias.rev = 10; // p2 < 0.01, OR = Inf -> 0.0
        clean_norm_with_bias.frequency = 0.25; // >= 0.02 and < 0.35
        clean_norm_with_bias.bias = "2;1".to_string();

        // 1. normal_clean = true overrides tumor filters + Bias + MSI12 to PASS
        let rec_override = format_paired_vcf_record(
            &somatic_sv(
                tumor.clone(),
                Some(clean_norm_with_bias.clone()),
                "Germline",
            ),
            "chr1",
            &config,
        );
        assert_eq!(rec_override.filter_str(), "PASS");

        // 2. normal_clean = false preserves exact ;-joined order without duplicate Bias or MSI12
        let mut dirty_norm_with_bias = clean_norm_with_bias;
        dirty_norm_with_bias.nm = 6.0; // >= 5.25 -> normal_clean = false
        let rec_multi = format_paired_vcf_record(
            &somatic_sv(tumor, Some(dirty_norm_with_bias.clone()), "Germline"),
            "chr1",
            &config,
        );
        assert_eq!(
            rec_multi.filter_str(),
            "d5;v3;f0.02;p8;pSTD;q22.5;Q0;SN1.5;NM5.25;Bias;MSI12"
        );

        // 3. normal-only Bias + MSI gate 2 only (StrongSomatic with tiny ptot suppresses MSI gate 1)
        let mut clean_tumor_msi2 = clean_normal();
        clean_tumor_msi2.ref_allele = "ATG".to_string();
        clean_tumor_msi2.var_allele = "A".to_string(); // len_diff = 2 == msint
        clean_tumor_msi2.start_pos = 100;
        clean_tumor_msi2.end_pos = 102;
        clean_tumor_msi2.total_pos_cov = 100;
        clean_tumor_msi2.pos_coverage = 30;
        clean_tumor_msi2.frequency = 0.30; // < 0.35
        clean_tumor_msi2.msi = 15.0;
        clean_tumor_msi2.msint = 2;
        clean_tumor_msi2.var_type = "Deletion".to_string();

        let mut deep_dirty_norm_bias = dirty_dirty_normal_for_ss(&dirty_norm_with_bias);
        deep_dirty_norm_bias.frequency = 0.01; // < 0.02 (normal_clean = false) and < 0.35 (MSI gate 2)
        let rec_norm_bias_msi2 = format_paired_vcf_record(
            &somatic_sv(
                clean_tumor_msi2,
                Some(deep_dirty_norm_bias),
                "StrongSomatic",
            ),
            "chr1",
            &config,
        );
        assert_eq!(rec_norm_bias_msi2.filter_str(), "Bias;MSI12");

        // 4. Switch 57 (`paired_pstd_respects_vcf_filter`): `--compat=v1.3|off`
        //    honors `vcf_pstd_filter=false` for the paired tumor pSTD tag. The
        //    immutable pins (VJ/V1_1/V1_2) keep upstream
        //    `var2vcf_paired.pl:168` unconditional behavior.
        use crate::config::{
            CompatProfile, VcfThreshold, WorkflowPreset, COMPAT_OFF, COMPAT_V1_1, COMPAT_V1_2,
            COMPAT_V1_3, COMPAT_VARDICTJAVA_1_8_3,
        };
        let mut pstd_tumor = clean_normal();
        pstd_tumor.var_type = "SNV".to_string();
        pstd_tumor.pstd = false; // PSTD == 0
        pstd_tumor.pos_coverage = 4; // VD=4: < 10 explicit depth, >= preset min_vd
        let mut dirty_normal = clean_normal();
        dirty_normal.pos_coverage = 0; // VD2=0 keeps normal_clean false
        let pstd_sv = somatic_sv(pstd_tumor, Some(dirty_normal), "Somatic");
        let mk_pstd_cfg = |compat: CompatProfile, filter: bool| {
            let mut c = Config::default();
            c.vcf_min_depth = Some(VcfThreshold::new(10));
            c.vcf_pstd_filter = filter;
            c.compat = compat;
            c
        };
        let has_pstd = |rec: &PairedVcfRecord| rec.filter_str().split(';').any(|f| f == "pSTD");
        for compat in [COMPAT_VARDICTJAVA_1_8_3, COMPAT_V1_1, COMPAT_V1_2] {
            assert!(
                has_pstd(&format_paired_vcf_record(
                    &pstd_sv,
                    "chr1",
                    &mk_pstd_cfg(compat, false)
                )),
                "pinned profile {compat:?} must keep upstream paired pSTD"
            );
        }
        assert_eq!(
            format_paired_vcf_record(&pstd_sv, "chr1", &mk_pstd_cfg(COMPAT_OFF, false))
                .filter_str(),
            "PASS",
            "Switch 57 + vcf_pstd_filter=false must suppress paired tumor pSTD"
        );
        assert!(
            has_pstd(&format_paired_vcf_record(
                &pstd_sv,
                "chr1",
                &mk_pstd_cfg(COMPAT_OFF, true)
            )),
            "vcf_pstd_filter=true must keep pSTD under Switch 57"
        );
        assert!(
            !has_pstd(&format_paired_vcf_record(
                &pstd_sv,
                "chr1",
                &mk_pstd_cfg(COMPAT_V1_3, false)
            )),
            "--compat=v1.3 tracks the v1.3 series latest and must honor --no-pstd-filter"
        );
        // Preset seeds: hifi/ont resolve to COMPAT_OFF and set the filter off.
        let hifi = Config::from_preset(WorkflowPreset::Hifi);
        assert!(!hifi.vcf_pstd_filter);
        assert!(
            !has_pstd(&format_paired_vcf_record(&pstd_sv, "chr1", &hifi)),
            "--preset hifi must suppress paired pSTD"
        );
        let mut hifi_v12 = hifi.clone();
        hifi_v12.compat = COMPAT_V1_2;
        assert!(
            has_pstd(&format_paired_vcf_record(&pstd_sv, "chr1", &hifi_v12)),
            "--preset hifi + --compat=v1.2 keeps the frozen upstream pSTD"
        );

        // 5. Switch 57 deliberately does NOT gate the normal-side pSTD term:
        //    `normal_clean` stays false (preserving the PolymerNoise context), so
        //    a tumor q22.5 is not overridden to PASS.
        let mut dirty_pstd_normal = clean_normal();
        dirty_pstd_normal.pstd = false;
        dirty_pstd_normal.pos_coverage = 4; // >= min_vd 3 but < min_depth 10 -> only the pSTD term
        let mut low_q_tumor = clean_normal();
        low_q_tumor.mean_quality = 10.0; // q22.5
        assert_eq!(
            format_paired_vcf_record(
                &somatic_sv(low_q_tumor, Some(dirty_pstd_normal), "Somatic"),
                "chr1",
                &mk_pstd_cfg(COMPAT_OFF, false),
            )
            .filter_str(),
            "q22.5",
            "normal-side pSTD remains upstream under Switch 57"
        );

        check_paired_strict_and_pval_semantics();
    }

    fn check_paired_strict_and_pval_semantics() {
        let lengths = HashMap::new();

        // 1. Header `##FILTER=<ID=P$PVAL,...>` formatting (`var2vcf_paired.pl:27,86`)
        let render_hdr = |cfg: &Config| -> String {
            let mut b = Vec::new();
            print_paired_vcf_header(&mut b, cfg, &lengths).unwrap();
            String::from_utf8(b).unwrap()
        };
        assert!(render_hdr(&Config::default())
            .contains(r#"##FILTER=<ID=P0.05,Description="Not significant with p-value > 0.05">"#));

        let mut raw_sci_cfg = Config::default();
        raw_sci_cfg.vcf_pval = 1e-5;
        raw_sci_cfg.vcf_pval_raw = Some("1e-5".to_string());
        assert!(render_hdr(&raw_sci_cfg)
            .contains(r#"##FILTER=<ID=P1e-5,Description="Not significant with p-value > 1e-5">"#));

        let mut raw_trailing_cfg = Config::default();
        raw_trailing_cfg.vcf_pval = 0.05;
        raw_trailing_cfg.vcf_pval_raw = Some("0.050".to_string());
        assert!(render_hdr(&raw_trailing_cfg).contains(
            r#"##FILTER=<ID=P0.050,Description="Not significant with p-value > 0.050">"#
        ));

        let mut prog_sci_cfg = Config::default();
        prog_sci_cfg.vcf_pval = 1e-5;
        prog_sci_cfg.vcf_pval_raw = None;
        assert!(render_hdr(&prog_sci_cfg).contains(
            r#"##FILTER=<ID=P1e-05,Description="Not significant with p-value > 1e-05">"#
        ));

        // 2. Germline rescue disabled under `vcf_paired_strict = true` (`var2vcf_paired.pl:217-219`)
        let mut low_qual_tumor = clean_normal();
        low_qual_tumor.var_type = "SNV".to_string();
        low_qual_tumor.mean_quality = 12.0; // < q22.5; equal tumor/normal counts -> ptot = 1.0 > 0.05
        let germline_sv = somatic_sv(low_qual_tumor, Some(clean_normal()), "Germline");
        assert_eq!(
            format_paired_vcf_record(&germline_sv, "chr1", &Config::default()).filter_str(),
            "PASS"
        );
        let mut strict_cfg = Config::default();
        strict_cfg.vcf_paired_strict = true;
        let strict_germline = format_paired_vcf_record(&germline_sv, "chr1", &strict_cfg);
        assert_eq!(strict_germline.filter_str(), "q22.5;P0.05");

        // Verbatim `P1e-5` vs programmatic `P1e-05` in record FILTER under `vcf_paired_strict = true`
        raw_sci_cfg.vcf_paired_strict = true;
        prog_sci_cfg.vcf_paired_strict = true;
        assert_eq!(
            format_paired_vcf_record(&germline_sv, "chr1", &raw_sci_cfg).filter_str(),
            "q22.5;P1e-5"
        );
        assert_eq!(
            format_paired_vcf_record(&germline_sv, "chr1", &prog_sci_cfg).filter_str(),
            "q22.5;P1e-05"
        );

        // 3. StrongSomatic `P$PVAL` exceptions (`var2vcf_paired.pl:199-200`):
        //    (ptot < 0.25 && af1 > 0.1) || (ptot < 0.5 && af1 > 0.20) || (ptot < 0.15 && af1 > 0.05)
        // Construct counts giving moderate ptot in (0.05, 0.45):
        // tumor: dp=20, vd=6 (tref=14, af1=0.30); normal: dp=20, vd=3 (rref=17) -> Fisher one-sided p ~ 0.22
        let mut ss_tumor = clean_normal();
        ss_tumor.var_type = "SNV".to_string();
        ss_tumor.total_pos_cov = 20;
        ss_tumor.pos_coverage = 6;
        ss_tumor.ref_fwd_cov = 7;
        ss_tumor.ref_rev_cov = 7;
        ss_tumor.fwd = 3;
        ss_tumor.rev = 3;
        ss_tumor.frequency = 0.30; // af1 > 0.20 satisfies `(ptot < 0.5 && af1 > 0.20)`
        let mut ss_normal = clean_normal();
        ss_normal.total_pos_cov = 20;
        ss_normal.pos_coverage = 3;
        ss_normal.ref_fwd_cov = 9;
        ss_normal.ref_rev_cov = 8;
        ss_normal.fwd = 2;
        ss_normal.rev = 1;
        ss_normal.frequency = 0.15;

        let ss_exc_rec = format_paired_vcf_record(
            &somatic_sv(ss_tumor.clone(), Some(ss_normal.clone()), "StrongSomatic"),
            "chr1",
            &strict_cfg,
        );
        assert_eq!(
            ss_exc_rec.filter_str(),
            "PASS",
            "StrongSomatic with ptot<0.5 and af1>0.20 must suppress P0.05: {}",
            ss_exc_rec.as_str()
        );
        assert!(!ss_exc_rec.as_str().contains(";P0.01Likely"));
        assert!(!ss_exc_rec.as_str().contains(";InDelLikely"));

        // Same counts with LikelySomatic do NOT get the StrongSomatic exception -> P0.05 (and NOT P0.01Likely!)
        let ls_no_exc = format_paired_vcf_record(
            &somatic_sv(ss_tumor, Some(ss_normal), "LikelySomatic"),
            "chr1",
            &strict_cfg,
        );
        assert_eq!(ls_no_exc.filter_str(), "P0.05");
        assert!(
            !ls_no_exc.as_str().contains(";P0.01Likely"),
            "ptot > PVAL enters `if` branch so `elsif` P0.01Likely must not fire"
        );

        // 4. `;P0.01Likely` (`var2vcf_paired.pl:201-202, 239`):
        //    `status =~ /LikelySomatic/ && ptot > 0.05 / 5**vd2` when `ptot <= PVAL`.
        //    tumor: dp=40, vd=12 (tref=28); normal: dp=40, vd=2 (rref=38) -> ptot ~ 0.0033 <= 0.05,
        //    while 0.05 / 5^2 = 0.002 < 0.0033 -> sets `;P0.01Likely` right after `RSEQ=...`.
        let mut ls_tumor = clean_normal();
        ls_tumor.var_type = "SNV".to_string();
        ls_tumor.total_pos_cov = 40;
        ls_tumor.pos_coverage = 12;
        ls_tumor.ref_fwd_cov = 14;
        ls_tumor.ref_rev_cov = 14;
        ls_tumor.fwd = 6;
        ls_tumor.rev = 6;
        ls_tumor.frequency = 0.30;
        ls_tumor.right_seq = "ACGT".to_string();
        let mut ls_norm = clean_normal();
        ls_norm.total_pos_cov = 40;
        ls_norm.pos_coverage = 2;
        ls_norm.ref_fwd_cov = 19;
        ls_norm.ref_rev_cov = 19;
        ls_norm.fwd = 1;
        ls_norm.rev = 1;
        ls_norm.frequency = 0.05;

        let p_likely_rec = format_paired_vcf_record(
            &somatic_sv(ls_tumor.clone(), Some(ls_norm), "LikelySomatic"),
            "chr1",
            &strict_cfg,
        );
        assert_eq!(p_likely_rec.filter_str(), "PASS");
        assert!(
            p_likely_rec
                .as_str()
                .contains(";RSEQ=ACGT;P0.01Likely\tGT:"),
            "expected ;P0.01Likely immediately after RSEQ before FORMAT: {}",
            p_likely_rec.as_str()
        );

        // Ultra-deep `vd2 = 10_000`: `5.0_f64.powi(10_000)` saturates cleanly to `+inf`
        // (`0.05 / +inf == 0.0`), never panicking. With `vcf_pval = 1.0`, `ptot_r > 0.0` sets `;P0.01Likely`.
        let mut deep_pval_cfg = strict_cfg.clone();
        deep_pval_cfg.vcf_pval = 1.0;
        let mut ultra_norm = clean_normal();
        ultra_norm.total_pos_cov = 20_000;
        ultra_norm.pos_coverage = 10_000;
        let ultra_rec = format_paired_vcf_record(
            &somatic_sv(ls_tumor, Some(ultra_norm), "LikelySomatic"),
            "chr1",
            &deep_pval_cfg,
        );
        assert!(ultra_rec.as_str().contains(";P0.01Likely\tGT:"));

        // 5. `;InDelLikely` (`var2vcf_paired.pl:203-205, 239`):
        //    `status =~ /Likely/ && type ne "SNV"` unless `length(ref) <= 2 && length(alt) <= 2`.
        let mut indel_tumor = clean_normal();
        indel_tumor.ref_allele = "ACGT".to_string(); // len 4 > 2
        indel_tumor.var_allele = "A".to_string();
        indel_tumor.var_type = "Deletion".to_string();
        indel_tumor.total_pos_cov = 100;
        indel_tumor.pos_coverage = 40;
        indel_tumor.frequency = 0.40;
        indel_tumor.right_seq = "TTAA".to_string();
        let mut clean_zero_norm = clean_normal();
        clean_zero_norm.total_pos_cov = 100;
        clean_zero_norm.pos_coverage = 0; // ptot tiny (0.0 after 5dp) <= 0.05/5^0 = 0.05
        clean_zero_norm.frequency = 0.0;

        let indel_likely_rec = format_paired_vcf_record(
            &somatic_sv(
                indel_tumor.clone(),
                Some(clean_zero_norm.clone()),
                "LikelyLOH",
            ),
            "chr1",
            &strict_cfg,
        );
        assert_eq!(indel_likely_rec.filter_str(), "PASS");
        assert!(
            indel_likely_rec
                .as_str()
                .contains(";RSEQ=TTAA;InDelLikely\tGT:"),
            "expected ;InDelLikely immediately after RSEQ: {}",
            indel_likely_rec.as_str()
        );

        // Short indel (`ref.len() <= 2 && alt.len() <= 2`) must NOT set `;InDelLikely`
        indel_tumor.ref_allele = "AC".to_string();
        indel_tumor.var_allele = "A".to_string();
        let short_indel_rec = format_paired_vcf_record(
            &somatic_sv(indel_tumor, Some(clean_zero_norm), "LikelyLOH"),
            "chr1",
            &strict_cfg,
        );
        assert!(!short_indel_rec.as_str().contains(";InDelLikely"));
    }

    fn dirty_dirty_normal_for_ss(base: &Variant) -> Variant {
        let mut v = base.clone();
        v.total_pos_cov = 200;
        v.pos_coverage = 1; // ptot vs (30, 70) is < 0.0005
        v.ref_fwd_cov = 190;
        v.ref_rev_cov = 0;
        v.fwd = 0;
        v.rev = 9;
        v
    }

    #[test]
    fn paired_streamer_cluster_tag_and_zero_variant_bias() {
        let mut config = Config::default();

        // 1. ZERO_VARIANT singleton & normal = None "0;0" BIAS preservation
        let z1 = ZERO_VARIANT.get_or_init(crate::variations::Variant::new);
        let z2 = ZERO_VARIANT.get_or_init(crate::variations::Variant::new);
        assert!(std::ptr::eq(z1, z2), "ZERO_VARIANT must initialize once");
        assert_eq!(z1.bias, "0");

        let mut explicit_zero = crate::variations::Variant::new();
        explicit_zero.bias = "0;0".to_string();

        for fisher in [false, true] {
            config.fisher = fisher;
            let mut t = clean_normal();
            t.start_pos = 100;
            t.end_pos = 100;
            t.var_type = "SNV".to_string();

            let rec_none = format_paired_vcf_record(
                &somatic_sv(t.clone(), None, "StrongSomatic"),
                "chr1",
                &config,
            );
            let rec_zero_bias = format_paired_vcf_record(
                &somatic_sv(t, Some(explicit_zero.clone()), "StrongSomatic"),
                "chr1",
                &config,
            );
            assert_eq!(rec_none.as_str(), rec_zero_bias.as_str());
            assert_eq!(rec_none.filter_str(), rec_zero_bias.filter_str());
            assert_eq!(rec_none.filter_offsets(), rec_zero_bias.filter_offsets());

            let normal_sample = rec_none
                .as_str()
                .rsplit('\t')
                .next()
                .expect("normal sample column");
            assert_eq!(
                normal_sample.split(':').nth(7),
                Some("0,0"),
                "normal=None must preserve 0;0 -> 0,0 BIAS in FORMAT: {normal_sample}"
            );
        }

        // 2. PairedRecordStreamer Cluster{opt_c}bp formatting in prev.filter and cur.filter
        config.fisher = false;
        let mk = |start: i32, status: &str| {
            let mut t = clean_normal();
            t.start_pos = start;
            t.end_pos = start;
            t.var_type = "SNV".to_string();
            format_paired_vcf_record(&somatic_sv(t, None, status), "chr1", &config)
        };

        let mut pair_lines = Vec::new();
        let mut streamer10 = PairedRecordStreamer::new(10);
        streamer10
            .push(mk(100, "StrongSomatic"), |l| -> Result<(), ()> {
                pair_lines.push(l.to_string());
                Ok(())
            })
            .unwrap();
        streamer10
            .push(mk(106, "LikelySomatic"), |l| -> Result<(), ()> {
                pair_lines.push(l.to_string());
                Ok(())
            })
            .unwrap();
        streamer10
            .finish(|l| -> Result<(), ()> {
                pair_lines.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(pair_lines.len(), 2);
        assert_eq!(pair_lines[0].split('\t').nth(6), Some("Cluster10bp"));
        assert_eq!(pair_lines[1].split('\t').nth(6), Some("Cluster10bp"));

        let lines15 = finish_paired_records(
            vec![
                mk(100, "StrongSomatic"),
                mk(110, "StrongSomatic"),
                mk(120, "StrongSomatic"),
                mk(125, "Germline"),
            ],
            15,
        );
        let filters15: Vec<&str> = lines15
            .iter()
            .map(|l| l.split('\t').nth(6).unwrap())
            .collect();
        assert_eq!(
            filters15,
            vec!["Cluster15bp", "Cluster15bp", "PASS", "PASS"]
        );

        check_single_buffer_paired_record_and_cluster_rewrite();
    }

    fn check_single_buffer_paired_record_and_cluster_rewrite() {
        #[cfg(target_pointer_width = "64")]
        {
            assert_eq!(std::mem::size_of::<PairedVcfRecord>(), 48);
            assert_eq!(std::mem::size_of::<FilterTag<'_>>(), 16);
        }

        let cfg = Config::default();
        let mut t = clean_normal();
        t.start_pos = 100;
        t.end_pos = 100;
        t.var_type = "SNV".to_string();
        let mut rec = format_paired_vcf_record(&somatic_sv(t, None, "StrongSomatic"), "chr1", &cfg);
        assert!(rec.is_pass());
        assert_eq!(rec.filter_str(), "PASS");
        let (fs0, fe0) = rec.filter_offsets();
        assert_eq!(&rec.as_str()[fs0..fe0], "PASS");

        // Length-changing FILTER rewrite ("PASS" 4B -> "Cluster10bp" 11B) preserves prefix & rest
        let before_suffix = rec.as_str()[fe0..].to_string();
        let before_prefix = rec.as_str()[..fs0].to_string();
        rec.set_cluster_filter("Cluster10bp");
        assert!(!rec.is_pass());
        assert_eq!(rec.filter_str(), "Cluster10bp");
        let (fs1, fe1) = rec.filter_offsets();
        assert_eq!((fs1, fe1), (fs0, fs0 + 11));
        assert_eq!(
            rec.as_str(),
            format!("{before_prefix}Cluster10bp{before_suffix}")
        );

        // `from_parts_checked` rejects inverted, out-of-bounds, and mid-UTF8 spans
        let valid_line = rec.as_str().to_string();
        assert!(
            PairedVcfRecord::from_parts_checked(valid_line.clone(), fs1, fe1, 100, true, true)
                .is_some()
        );
        assert!(
            PairedVcfRecord::from_parts_checked(valid_line.clone(), fe1, fs1, 100, true, true)
                .is_none(),
            "inverted span must be rejected"
        );
        assert!(
            PairedVcfRecord::from_parts_checked(
                valid_line.clone(),
                fs1,
                valid_line.len() + 1,
                100,
                true,
                true,
            )
            .is_none(),
            "out-of-bounds span must be rejected"
        );
        let utf8_line = "chr1\t100\t.\tA\tG\t35\tµPASS\tSTATUS=Somatic\tGT\t0/1\t0/0".to_string();
        let mu_pos = utf8_line.find('µ').unwrap();
        assert_eq!('µ'.len_utf8(), 2);
        assert!(
            PairedVcfRecord::from_parts_checked(
                utf8_line.clone(),
                mu_pos,
                mu_pos + 1,
                100,
                true,
                true,
            )
            .is_none(),
            "mid-UTF8 end offset must be rejected"
        );
        assert!(
            PairedVcfRecord::from_parts_checked(
                utf8_line,
                mu_pos + 1,
                mu_pos + 6,
                100,
                true,
                true,
            )
            .is_none(),
            "mid-UTF8 start offset must be rejected"
        );
        // Column-aligned non-empty FILTER span checks (VCF column 7 = index 6, 10 tabs, no \r/\n)
        assert!(
            PairedVcfRecord::from_parts_checked(valid_line.clone(), 0, 4, 100, true, true)
                .is_none(),
            "CHROM column (0..4) must be rejected as FILTER span"
        );
        assert!(
            PairedVcfRecord::from_parts_checked(valid_line.clone(), fs1, fs1, 100, true, true)
                .is_none(),
            "empty FILTER span must be rejected"
        );
        assert!(
            PairedVcfRecord::from_parts_checked(valid_line.clone(), fs1, fe1 - 1, 100, true, true)
                .is_none(),
            "truncated FILTER span without trailing tab must be rejected"
        );
        assert!(
            PairedVcfRecord::from_parts_checked(valid_line.clone(), 5, 8, 100, true, true)
                .is_none(),
            "POS column (col 2, 1 tab before) must be rejected as FILTER span"
        );
        let tab_in_filter_end = valid_line[fe1 + 1..]
            .find('\t')
            .map(|rel| fe1 + 1 + rel)
            .unwrap();
        assert!(
            PairedVcfRecord::from_parts_checked(
                valid_line.clone(),
                fs1,
                tab_in_filter_end,
                100,
                true,
                true,
            )
            .is_none(),
            "span crossing tab into INFO column must be rejected"
        );
        assert!(
            PairedVcfRecord::from_parts_checked(
                "chr1\t100\t.\tA\tG\t35\tPASS\tSTATUS=Somatic".to_string(),
                18,
                22,
                100,
                true,
                true,
            )
            .is_none(),
            "8-column line (< 10 tabs) must be rejected"
        );
        assert!(
            PairedVcfRecord::from_parts_checked(
                format!("{valid_line}\textra"),
                fs1,
                fe1,
                100,
                true,
                true,
            )
            .is_none(),
            "12-column line (> 10 tabs) must be rejected"
        );
        assert!(
            PairedVcfRecord::from_parts_checked(
                format!("{valid_line}\n"),
                fs1,
                fe1,
                100,
                true,
                true,
            )
            .is_none(),
            "line containing trailing newline must be rejected"
        );

        // Direct library-API sanitization (`vcf_pval_raw` injection / NaN `vcf_pval`) &
        // extreme `i32` bounds in `filter_variant` / `format_paired_vcf_record`
        let mut bad_lib_cfg = Config::default();
        bad_lib_cfg.vcf_paired_strict = true;
        bad_lib_cfg.vcf_pval = f64::NAN;
        bad_lib_cfg.vcf_pval_raw = Some("0.01\n##evil".to_string());
        let mut hdr_buf = Vec::new();
        print_paired_vcf_header(&mut hdr_buf, &bad_lib_cfg, &HashMap::new()).unwrap();
        let hdr_str = String::from_utf8(hdr_buf).unwrap();
        assert!(hdr_str.contains("##FILTER=<ID=P0.05,"));
        assert!(!hdr_str.contains("##evil"));

        let mut extreme = clean_normal();
        extreme.start_pos = 0;
        extreme.end_pos = i32::MAX;
        extreme.total_pos_cov = 10;
        extreme.pos_coverage = i32::MIN;
        extreme.ref_fwd_cov = i32::MAX;
        extreme.ref_rev_cov = i32::MAX;
        extreme.msint = i32::MIN;
        extreme.bias = "2;1".to_string();
        extreme.var_allele = "<INV>".to_string();
        let _ = filter_variant(
            &extreme,
            &Config::default(),
            i32::MAX,
            Some((0, i32::MAX, i32::MIN, false)),
            0.0,
            "Inf",
        );
        let mut sv_zero_cfg = Config::default();
        sv_zero_cfg.vcf_min_splitreads = 0;
        let mut vcf_out = String::new();
        let ext_region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(100),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        format_filtered_vcf_record_into(
            &mut vcf_out,
            &extreme,
            &ext_region,
            &sv_zero_cfg,
            i32::MAX,
            0.0,
            "Inf",
            None,
        );
        assert!(vcf_out.contains(";SVTYPE=INV;SVLEN=2147483648;"));
        let san_rec = format_paired_vcf_record(
            &somatic_sv(extreme.clone(), Some(extreme), "Germline"),
            "chr1",
            &bad_lib_cfg,
        );
        assert!(san_rec.capacity() >= san_rec.as_str().len());
        assert!(!san_rec.as_str().contains('\n'));
        assert_eq!(san_rec.as_str().bytes().filter(|&b| b == b'\t').count(), 10);

        // `PairedRecordStreamer::with_pass_only(10, true)` suppresses clustered SNVs after
        // `Cluster10bp` mutation while keeping unclustered PASS records (`var2vcf_paired.pl:229-236, 249`)
        let mk_pos = |start: i32, qual: f64| {
            let mut v = clean_normal();
            v.start_pos = start;
            v.end_pos = start;
            v.mean_quality = qual;
            v.var_type = "SNV".to_string();
            format_paired_vcf_record(&somatic_sv(v, None, "StrongSomatic"), "chr1", &cfg)
        };
        let pass_only_lines = finish_paired_records_with_pass_only(
            vec![
                mk_pos(100, 35.0), // clustered with 106 -> Cluster10bp -> suppressed by pass_only
                mk_pos(106, 35.0), // clustered with 100 -> Cluster10bp -> suppressed by pass_only
                mk_pos(150, 10.0), // q22.5 -> suppressed by pass_only
                mk_pos(200, 35.0), // unclustered PASS -> emitted!
            ],
            10,
            true,
        );
        assert_eq!(pass_only_lines.len(), 1);
        assert!(pass_only_lines[0].starts_with("chr1\t200\t."));
        assert_eq!(pass_only_lines[0].split('\t').nth(6), Some("PASS"));
    }

    #[test]
    fn single_and_paired_vcf_headers_respect_all_11_overrides_and_sanitize_raw() {
        use crate::config::VcfThreshold;

        let lengths = HashMap::new();
        let render_single = |cfg: &Config| -> String {
            let mut b = Vec::new();
            print_vcf_header(&mut b, cfg, &lengths).unwrap();
            String::from_utf8(b).unwrap()
        };
        let render_paired = |cfg: &Config| -> String {
            let mut b = Vec::new();
            print_paired_vcf_header(&mut b, cfg, &lengths).unwrap();
            String::from_utf8(b).unwrap()
        };

        // 1. Default (`None`) headers preserve exact upstream text & effective_vcf_cluster_dist = 0
        let def = Config::default();
        assert_eq!(effective_vcf_cluster_dist(&def), 0);
        let sh0 = render_single(&def);
        let ph0 = render_paired(&def);
        assert!(sh0.contains(r#"##FILTER=<ID=Q10,Description="Mean Mapping Quality Below 10">"#));
        assert!(ph0.contains(r#"##FILTER=<ID=Q0,Description="Mean Mapping Quality Below 0">"#));
        assert!(
            sh0.contains(r#"##FILTER=<ID=Cluster0bp,Description="Two variants are within 0 bp">"#)
        );
        assert!(ph0.contains(
            r#"##FILTER=<ID=Cluster0bp,Description="Two somatic variants are within 0 bp">"#
        ));

        // 2. Fractional, zero, raw-token, and programmatic overrides across single & paired headers
        let mut custom = Config::default();
        custom.vcf_qmean = Some(VcfThreshold::new(20.0)); // programmatic -> "20"
        custom.vcf_mapq = Some(VcfThreshold::with_raw(0.0, "0".to_string()));
        custom.vcf_pmean = Some(VcfThreshold::with_raw(7.5, "7.5".to_string()));
        custom.vcf_sn = Some(VcfThreshold::with_raw(2.25, "2.25".to_string()));
        custom.vcf_min_depth = Some(VcfThreshold::new(0));
        custom.vcf_min_vd = Some(VcfThreshold::new(0));
        custom.vcf_af = Some(VcfThreshold::with_raw(0.05, "0.050".to_string()));
        custom.vcf_msi = Some(VcfThreshold::with_raw(10.5, "10.5".to_string()));
        custom.vcf_max_nm = Some(VcfThreshold::with_raw(4.5, "4.5".to_string()));
        custom.vcf_cluster_dist = Some(VcfThreshold::new(15));
        assert_eq!(effective_vcf_cluster_dist(&custom), 15);

        let sh = render_single(&custom);
        let ph = render_paired(&custom);
        for h in [&sh, &ph] {
            assert!(h.contains(r#"##FILTER=<ID=q20,Description="Mean Base Quality Below 20">"#));
            assert!(h.contains(r#"##FILTER=<ID=Q0,Description="Mean Mapping Quality Below 0">"#));
            assert!(h.contains(
                r#"##FILTER=<ID=p7.5,Description="Mean Position in Reads Less than 7.5">"#
            ));
            assert!(
                h.contains(r#"##FILTER=<ID=SN2.25,Description="Signal to Noise Less than 2.25">"#)
            );
            assert!(h.contains(r#"##FILTER=<ID=d0,Description="Total Depth < 0">"#));
            assert!(h.contains(r#"##FILTER=<ID=v0,Description="Var Depth < 0">"#));
            assert!(h.contains(r#"##FILTER=<ID=f0.050,Description="Allele frequency < 0.050">"#));
            assert!(h.contains(
                r#"##FILTER=<ID=NM4.5,Description="Mean mismatches in reads >= 4.5, thus likely false positive">"#
            ));
        }
        // Monomer MSI number stays fixed at 13 in single vs 12 in paired; Cluster text differs
        assert!(sh.contains(
            r#"##FILTER=<ID=MSI10.5,Description="Variant in MSI region with 10.5 non-monomer MSI or 13 monomer MSI">"#
        ));
        assert!(ph.contains(
            r#"##FILTER=<ID=MSI10.5,Description="Variant in MSI region with 10.5 non-monomer MSI or 12 monomer MSI">"#
        ));
        assert!(
            sh.contains(r#"##FILTER=<ID=Cluster15bp,Description="Two variants are within 15 bp">"#)
        );
        assert!(ph.contains(
            r#"##FILTER=<ID=Cluster15bp,Description="Two somatic variants are within 15 bp">"#
        ));

        // 2b. Leading-zero / `+`-prefixed integer tokens (`03`, `+02`, `010`) preserved verbatim
        let mut raw_ints = Config::default();
        raw_ints.vcf_min_depth = Some(VcfThreshold::with_raw(3, "03".to_string()));
        raw_ints.vcf_min_vd = Some(VcfThreshold::with_raw(2, "+02".to_string()));
        raw_ints.vcf_cluster_dist = Some(VcfThreshold::with_raw(10, "010".to_string()));
        let sh_raw = render_single(&raw_ints);
        let ph_raw = render_paired(&raw_ints);
        for h in [&sh_raw, &ph_raw] {
            assert!(h.contains(r#"##FILTER=<ID=d03,Description="Total Depth < 03">"#));
            assert!(h.contains(r#"##FILTER=<ID=v+02,Description="Var Depth < +02">"#));
        }
        assert!(sh_raw.contains(
            r#"##FILTER=<ID=Cluster010bp,Description="Two variants are within 010 bp">"#
        ));
        assert!(ph_raw.contains(
            r#"##FILTER=<ID=Cluster010bp,Description="Two somatic variants are within 010 bp">"#
        ));

        // Explicit `vcf_af = Some(0)` uses `0` even in single-sample mode (`defined()` semantics)
        let mut zero_af = Config::default();
        zero_af.vcf_af = Some(VcfThreshold::with_raw(0.0, "0".to_string()));
        assert!(render_single(&zero_af)
            .contains(r#"##FILTER=<ID=f0,Description="Allele frequency < 0">"#));

        // 3. Direct library `&Config` injection / overlong / mismatched `raw` sanitization
        let mut evil = Config::default();
        evil.vcf_qmean = Some(VcfThreshold::with_raw(
            20.0,
            "20.0\n##evil\tcol".to_string(),
        ));
        evil.vcf_mapq = Some(VcfThreshold::with_raw(12.0, "9".repeat(80)));
        evil.vcf_pmean = Some(VcfThreshold::with_raw(7.5, "99.0".to_string())); // bit mismatch
        evil.vcf_sn = Some(VcfThreshold::new(f64::NAN));
        evil.vcf_min_depth = Some(VcfThreshold::with_raw(3, "03\n##evil".to_string()));
        evil.vcf_min_vd = Some(VcfThreshold::with_raw(2, "99".to_string())); // value mismatch
        evil.vcf_cluster_dist = Some(VcfThreshold::new(-10));
        assert_eq!(effective_vcf_cluster_dist(&evil), 0);

        for h in [render_single(&evil), render_paired(&evil)] {
            assert!(!h.contains("##evil"));
            assert!(!h.contains(&"9".repeat(80)));
            assert!(h.contains("##FILTER=<ID=q20,"));
            assert!(h.contains("##FILTER=<ID=Q12,"));
            assert!(h.contains("##FILTER=<ID=p7.5,"));
            assert!(h.contains("##FILTER=<ID=SN1.5,"));
            assert!(h.contains("##FILTER=<ID=d3,"));
            assert!(h.contains("##FILTER=<ID=v2,"));
            assert!(h.contains("##FILTER=<ID=Cluster0bp,"));
        }
    }

    #[test]
    fn single_and_paired_record_filters_and_gt_respect_all_11_overrides() {
        use crate::config::VcfThreshold;

        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(300),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        // ---- Single-sample record filters & GT (`var2vcf_valid.pl`) ----
        let mut scfg = Config::default();
        scfg.vcf_min_depth = Some(VcfThreshold::new(8));
        scfg.vcf_min_vd = Some(VcfThreshold::new(5));
        scfg.vcf_af = Some(VcfThreshold::with_raw(0.05, "0.050".to_string()));
        scfg.vcf_pmean = Some(VcfThreshold::with_raw(7.5, "7.5".to_string()));
        scfg.vcf_qmean = Some(VcfThreshold::with_raw(25.0, "25.0".to_string()));
        scfg.vcf_mapq = Some(VcfThreshold::with_raw(20.0, "20".to_string()));
        scfg.vcf_sn = Some(VcfThreshold::with_raw(2.5, "2.5".to_string()));
        scfg.vcf_max_nm = Some(VcfThreshold::with_raw(4.0, "4".to_string()));
        scfg.vcf_msi = Some(VcfThreshold::with_raw(10.5, "10.5".to_string()));
        scfg.vcf_gt_freq = Some(0.05);
        scfg.vcf_cluster_dist = Some(VcfThreshold::new(15));

        let mut sv = amplicon_passing_variant();
        sv.start_pos = 10; // < opt_c (15) against initial pvs = 0!
        sv.end_pos = 10;
        // `amplicon_passing_variant()` has hq_lq_ratio = 2.0 < vcf_sn (2.5) -> fires SN2.5 and suppresses Cluster15bp
        assert_eq!(
            filter_variant(&sv, &scfg, 0, None, 1.0, "1.0"),
            vec!["SN2.5"]
        );
        sv.hq_lq_ratio = 3.0;
        // Initial pvs = 0 with start = 10 < 15 fires Cluster15bp on clean SNV (`var2vcf_valid.pl:132,181`)
        assert_eq!(
            filter_variant(&sv, &scfg, 0, None, 1.0, "1.0"),
            vec!["Cluster15bp"]
        );
        let mut try_buf = String::new();
        assert!(try_format_filtered_vcf_record_into(
            &mut try_buf,
            &sv,
            &region,
            &scfg,
            0,
            1.0,
            "1.0",
            None
        ));
        assert_eq!(try_buf.split('\t').nth(6), Some("Cluster15bp"));

        // NM strict `>` in single: nm == 4.0 passes, nm == 4.1 fires NM4
        sv.start_pos = 100;
        sv.end_pos = 100;
        sv.nm = 4.0;
        assert!(filter_variant(&sv, &scfg, 0, None, 1.0, "1.0").is_empty());
        sv.nm = 4.1;
        assert_eq!(filter_variant(&sv, &scfg, 0, None, 1.0, "1.0"), vec!["NM4"]);

        // Depth/VD rescue (`hicnt * hiaf >= 0.5`) vs failure under overridden d8 / v5
        let mut low_dv = amplicon_passing_variant();
        low_dv.hq_lq_ratio = 3.0;
        low_dv.total_pos_cov = 7;
        low_dv.hicnt = 4;
        low_dv.hi_freq = 0.1; // 4 * 0.1 = 0.4 < 0.5 -> d8;v5
        assert_eq!(
            filter_variant(&low_dv, &scfg, 0, None, 1.0, "1.0"),
            vec!["d8", "v5"]
        );
        low_dv.hi_freq = 0.2; // 4 * 0.2 = 0.8 >= 0.5 -> rescued!
        assert!(filter_variant(&low_dv, &scfg, 0, None, 1.0, "1.0").is_empty());

        // Raw integer spellings matching numeric defaults (`03`, `+02`, `010`) emit verbatim filter tags!
        let mut raw_icfg = Config::default();
        raw_icfg.vcf_min_depth = Some(VcfThreshold::with_raw(3, "03".to_string()));
        raw_icfg.vcf_min_vd = Some(VcfThreshold::with_raw(2, "+02".to_string()));
        raw_icfg.vcf_cluster_dist = Some(VcfThreshold::with_raw(10, "010".to_string()));
        let mut raw_low = amplicon_passing_variant();
        raw_low.total_pos_cov = 2;
        raw_low.hicnt = 1;
        raw_low.hi_freq = 0.1; // 1 * 0.1 = 0.1 < 0.5 -> d03;v+02
        assert_eq!(
            filter_variant(&raw_low, &raw_icfg, 0, None, 1.0, "1.0"),
            vec!["d03", "v+02"]
        );
        let mut raw_cl = amplicon_passing_variant();
        raw_cl.start_pos = 5;
        raw_cl.end_pos = 5;
        assert_eq!(
            filter_variant(&raw_cl, &raw_icfg, 0, None, 1.0, "1.0"),
            vec!["Cluster010bp"]
        );

        // `--vcf-mapq 0` disables Q even when mapq < 10 and af < 0.8
        let mut mapq0_cfg = Config::default();
        mapq0_cfg.vcf_mapq = Some(VcfThreshold::with_raw(0.0, "0".to_string()));
        let mut low_mq = amplicon_passing_variant();
        low_mq.hq_lq_ratio = 3.0;
        low_mq.mean_mapping_quality = 5.0;
        low_mq.frequency = 0.2;
        assert!(filter_variant(&low_mq, &mapq0_cfg, 0, None, 1.0, "1.0").is_empty());
        assert_eq!(
            filter_variant(&low_mq, &scfg, 0, None, 1.0, "1.0"),
            vec!["Q20"]
        );
        low_mq.frequency = 0.85; // af >= 0.8 suppresses Q20 in single mode
        assert!(filter_variant(&low_mq, &scfg, 0, None, 1.0, "1.0").is_empty());

        // Non-monomer MSI uses `vcf_msi` (10.5), monomer stays fixed at `>= 13.0`
        let mut msi_var = amplicon_passing_variant();
        msi_var.hq_lq_ratio = 3.0;
        msi_var.ref_allele = "ATG".to_string();
        msi_var.var_allele = "A".to_string();
        msi_var.var_type = "Deletion".to_string();
        msi_var.msint = 2;
        msi_var.msi = 11.0; // > 10.5 (fires MSI10.5) and >= 8 with hiaf=0.5 (>0.2 so no LongMSI)
        msi_var.hi_freq = 0.5;
        msi_var.frequency = 0.15;
        assert_eq!(
            filter_variant(&msi_var, &scfg, 0, None, 1.0, "1.0"),
            vec!["MSI10.5"]
        );
        msi_var.ref_allele = "AT".to_string();
        msi_var.msint = 1; // monomer: msi=11.0 < 13.0 -> no MSI10.5
        assert!(filter_variant(&msi_var, &scfg, 0, None, 1.0, "1.0").is_empty());

        // GT uses `vcf_af` (0.05) and `vcf_gt_freq` (0.05): af=0.90 -> 1/0, af=0.96 -> 1/1, af=0.04 -> 0/0
        let mut gt_var = amplicon_passing_variant();
        gt_var.hq_lq_ratio = 3.0;
        gt_var.frequency = 0.90; // 1 - 0.90 = 0.10 >= 0.05 -> 1/0 (default 0.2 would give 1/1!)
        let rec_90 = format_vcf_record(&gt_var, &region, &scfg, &[], 1.0, "1.0", None);
        assert!(rec_90.split('\t').nth(9).unwrap().starts_with("1/0:"));
        gt_var.frequency = 0.96; // 1 - 0.96 = 0.04 < 0.05 -> 1/1
        let rec_96 = format_vcf_record(&gt_var, &region, &scfg, &[], 1.0, "1.0", None);
        assert!(rec_96.split('\t').nth(9).unwrap().starts_with("1/1:"));
        gt_var.frequency = 0.04; // < vcf_af (0.05) -> f0.050 and GT=0/0
        let f_04 = filter_variant(&gt_var, &scfg, 0, None, 1.0, "1.0");
        assert_eq!(f_04, vec!["f0.050"]);
        let rec_04 = format_vcf_record(&gt_var, &region, &scfg, &f_04, 1.0, "1.0", None);
        assert!(rec_04.split('\t').nth(9).unwrap().starts_with("0/0:"));

        // ---- Paired record filters & GT (`var2vcf_paired.pl`) ----
        let mut pcfg = scfg.clone();
        pcfg.vcf_mapq = Some(VcfThreshold::with_raw(15.0, "15".to_string()));

        // Paired `pSTD` uses `vd < eff_min_depth` (8), dual `Q15;Q15` on SNV with mapq < 10 & < 15,
        // and inclusive `NM >= 4` on both normal_clean and tumor!
        let mut ptumor = clean_normal();
        ptumor.hq_lq_ratio = 3.0;
        ptumor.var_type = "SNV".to_string();
        ptumor.total_pos_cov = 20;
        ptumor.pos_coverage = 6; // >= 5 (default) and >= v5, but < d8 with pstd=false -> pSTD!
        ptumor.pstd = false;
        ptumor.mean_mapping_quality = 5.0; // < 15 AND (< 10 && SNV) -> Q15;Q15
        ptumor.nm = 4.0; // == 4.0 -> fires NM4 in paired (inclusive >=)
        ptumor.frequency = 0.90; // 1 - 0.90 = 0.10 >= 0.05 -> 1/0

        let mut pnorm = clean_normal();
        pnorm.nm = 4.0; // >= 4.0 -> normal_clean = false!
        pnorm.frequency = 0.04; // < vcf_af (0.05) -> gtm = 0/0

        let prec =
            format_paired_vcf_record(&somatic_sv(ptumor, Some(pnorm), "Germline"), "chr1", &pcfg);
        assert_eq!(prec.filter_str(), "pSTD;Q15;Q15;NM4");
        let pcols: Vec<&str> = prec.as_str().split('\t').collect();
        assert!(pcols[9].starts_with("1/0:"), "tumor GT: {}", pcols[9]);
        assert!(pcols[10].starts_with("0/0:"), "normal GT: {}", pcols[10]);

        // Paired raw integer spellings matching defaults (`05`, `+03`, `010`) emit `d05`, `v+03`, and `Cluster010bp`!
        let mut raw_pcfg = Config::default();
        raw_pcfg.vcf_min_depth = Some(VcfThreshold::with_raw(5, "05".to_string()));
        raw_pcfg.vcf_min_vd = Some(VcfThreshold::with_raw(3, "+03".to_string()));
        raw_pcfg.vcf_cluster_dist = Some(VcfThreshold::with_raw(10, "010".to_string()));
        let mut p_low_t = clean_normal();
        p_low_t.total_pos_cov = 4; // < 5 -> d05
        p_low_t.pos_coverage = 2; // < 3 -> v+03
        p_low_t.pstd = true;
        let mut p_low_n = clean_normal();
        p_low_n.pos_coverage = 0; // < 3 -> normal_clean = false
        let prec_raw = format_paired_vcf_record(
            &somatic_sv(p_low_t, Some(p_low_n.clone()), "LikelySomatic"),
            "chr1",
            &raw_pcfg,
        );
        assert_eq!(prec_raw.filter_str(), "d05;v+03");

        let mut ps1 = clean_normal();
        ps1.start_pos = 100;
        ps1.end_pos = 100;
        ps1.var_type = "SNV".to_string();
        let mut ps2 = ps1.clone();
        ps2.start_pos = 105;
        ps2.end_pos = 105;
        let mut pstreamer = PairedRecordStreamer::from_config(&raw_pcfg);
        let mut pout = Vec::new();
        pstreamer
            .push(
                format_paired_vcf_record(
                    &somatic_sv(ps1, Some(p_low_n.clone()), "StrongSomatic"),
                    "chr1",
                    &raw_pcfg,
                ),
                |l| -> Result<(), std::convert::Infallible> {
                    pout.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();
        pstreamer
            .push(
                format_paired_vcf_record(
                    &somatic_sv(ps2, Some(p_low_n), "StrongSomatic"),
                    "chr1",
                    &raw_pcfg,
                ),
                |l| -> Result<(), std::convert::Infallible> {
                    pout.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();
        pstreamer
            .finish(|l| -> Result<(), std::convert::Infallible> {
                pout.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(pout.len(), 2);
        assert_eq!(pout[0].split('\t').nth(6), Some("Cluster010bp"));
        assert_eq!(pout[1].split('\t').nth(6), Some("Cluster010bp"));
    }

    #[test]
    fn single_vcf_record_span_checks_and_lazy_event_builder() {
        #[cfg(target_pointer_width = "64")]
        {
            assert_eq!(std::mem::size_of::<SingleVcfRecord>(), 48);
        }

        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(300),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut cfg = Config::default();
        let pass_snv = amplicon_passing_variant();

        // 1. Tight capacity on `build_single_vcf_event` even when worker scratch has 4096 B capacity
        let mut scratch = String::with_capacity(4096);
        let ev = build_single_vcf_event(&mut scratch, &pass_snv, &region, &cfg, None);
        let SingleVcfEvent::Record(mut rec) = ev else {
            panic!("expected Record, got {ev:?}");
        };
        assert!(scratch.capacity() >= 4096);
        assert_eq!(rec.capacity(), rec.as_str().len());
        assert!(rec.capacity() < 512);
        assert!(rec.is_pass());
        assert!(rec.is_snv());
        assert!(rec.pre_cluster_empty());

        // 2. `SingleVcfRecord::from_parts_checked` (9 tabs = 10 columns)
        let (fs, fe) = rec.filter_offsets();
        let line = rec.as_str().to_string();
        assert!(
            SingleVcfRecord::from_parts_checked(line.clone(), fs, fe, 100, true, true, false)
                .is_some()
        );
        assert!(
            SingleVcfRecord::from_parts_checked(
                format!("{line}\textra_sample"),
                fs,
                fe,
                100,
                true,
                true,
                false
            )
            .is_none(),
            "11-column paired line must be rejected by SingleVcfRecord"
        );
        assert!(
            SingleVcfRecord::from_parts_checked(line.clone(), fe, fs, 100, true, true, false)
                .is_none()
        );
        assert!(SingleVcfRecord::from_parts_checked(
            format!("{line}\n"),
            fs,
            fe,
            100,
            true,
            true,
            false
        )
        .is_none());

        rec.set_cluster_filter("Cluster10bp;AMPBIAS");
        assert!(!rec.is_pass());
        assert_eq!(rec.filter_str(), "Cluster10bp;AMPBIAS");
        assert_eq!(rec.as_str().bytes().filter(|&b| b == b'\t').count(), 9);

        // 3. `Skip`, `AmpBiasSnvClusterProbe`, and `SvSplitreadFlush` under `--pass-only`
        let mut empty_ref = pass_snv.clone();
        empty_ref.ref_allele.clear();
        assert_eq!(
            build_single_vcf_event(&mut scratch, &empty_ref, &region, &cfg, None),
            SingleVcfEvent::Skip
        );

        cfg.vcf_pass_only = true;
        cfg.vcf_cluster_dist = Some(crate::config::VcfThreshold::new(10));

        let mut low_q = pass_snv.clone();
        low_q.mean_quality = 10.0;
        assert_eq!(
            build_single_vcf_event(&mut scratch, &low_q, &region, &cfg, None),
            SingleVcfEvent::Skip
        );
        assert!(scratch.is_empty());

        // Amplicon SNV with clean pre-cluster filters + AMPBIAS emits probe when opt_c > 0
        assert_eq!(
            build_single_vcf_event(
                &mut scratch,
                &pass_snv,
                &region,
                &cfg,
                Some((1, 4, 0, true))
            ),
            SingleVcfEvent::AmpBiasSnvClusterProbe { start: 100 }
        );
        // When opt_c == 0, AMPBIAS SNV cannot cluster, so worker skips directly
        cfg.vcf_cluster_dist = Some(crate::config::VcfThreshold::new(0));
        assert_eq!(
            build_single_vcf_event(
                &mut scratch,
                &pass_snv,
                &region,
                &cfg,
                Some((1, 4, 0, true))
            ),
            SingleVcfEvent::Skip
        );

        // Dropped `<DEL>` SV (`splitreads = 0 < 1`): flushes iff clean under `vcf_pass_only`
        let mut dropped_sv = pass_snv.clone();
        dropped_sv.var_allele = "<DEL>".to_string();
        dropped_sv.var_type = "Deletion".to_string();
        dropped_sv.sv = "0-4-1".to_string();
        assert_eq!(
            build_single_vcf_event(&mut scratch, &dropped_sv, &region, &cfg, None),
            SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start: None
            }
        );
        dropped_sv.mean_quality = 10.0; // fails q22.5 -> hits `next` at :187 before :192 flush!
        assert_eq!(
            build_single_vcf_event(&mut scratch, &dropped_sv, &region, &cfg, None),
            SingleVcfEvent::Skip
        );
        cfg.vcf_pass_only = false; // without -S, even filtered <SV> flushes pending at :192-204!
        assert_eq!(
            build_single_vcf_event(&mut scratch, &dropped_sv, &region, &cfg, None),
            SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start: None
            }
        );
    }

    type TestAmpCols = (i32, i32, i32, bool);

    /// Reference line-by-line simulator of `var2vcf_valid.pl:132-244` for differential testing
    /// against `build_single_vcf_event` + `SingleRecordStreamer`.
    fn simulate_perl_var2vcf_valid(
        rows: &[(Variant, Option<TestAmpCols>)],
        region: &Region,
        config: &Config,
    ) -> Vec<String> {
        let opt_c = effective_vcf_cluster_dist(config);
        let cluster_tag = format_cluster_tag_from_config(config);
        let mut pvs: i32 = 0;
        let mut pending: Option<String> = None;
        let mut out = Vec::new();

        let set_line_filter = |line: &mut String, new_filt: &str| {
            let cols: Vec<&str> = line.split('\t').collect();
            let mut rebuilt = String::new();
            for (idx, col) in cols.iter().enumerate() {
                if idx > 0 {
                    rebuilt.push('\t');
                }
                rebuilt.push_str(if idx == 6 { new_filt } else { col });
            }
            *line = rebuilt;
        };
        let line_is_pass = |line: &str| line.split('\t').nth(6) == Some("PASS");

        for (variant, amp) in rows {
            if perl_row_skipped(&variant.ref_allele) {
                continue;
            }
            let fisher = crate::stats::FisherExact::new_with_mode(
                variant.ref_fwd_cov,
                variant.ref_rev_cov,
                variant.fwd,
                variant.rev,
                config.fisher,
            );
            let sbf = fisher.get_p_value();
            let odd_buf = fisher.odds_ratio_buf();
            let thr = ValidThresholds::from_config(config);
            let mut tag_scratch = VcfFloatTagScratch::new();
            let mut filters = StackFilterList::new();
            let (pre_empty, _has_amp) = collect_valid_filters_into(
                &mut filters,
                &mut tag_scratch,
                variant,
                config,
                &thr,
                Some(pvs),
                *amp,
                sbf,
                odd_buf.as_str(),
                None,
                None,
            );
            let var_type = if variant.var_type.is_empty() {
                "REF"
            } else {
                variant.var_type.as_str()
            };
            if var_type == "SNV"
                && pre_empty
                && i64::from(variant.start_pos) - i64::from(pvs) < i64::from(opt_c)
            {
                if let Some(prev) = pending.as_mut() {
                    set_line_filter(prev, cluster_tag.as_str());
                }
            }
            if config.vcf_pass_only && !filters.is_empty() {
                continue;
            }
            if let Some(prev) = pending.take() {
                if !config.vcf_pass_only || line_is_pass(&prev) {
                    out.push(prev);
                }
            }
            if sv_dropped_by_splitreads(variant, config, *amp) {
                pending = None;
                continue;
            }
            let filter_vec = filters.to_vec_strings();
            let rec = format_vcf_record(
                variant,
                region,
                config,
                &filter_vec,
                sbf,
                odd_buf.as_str(),
                *amp,
            );
            if var_type == "SNV" && filter_vec.is_empty() {
                pvs = variant.start_pos;
            }
            pending = Some(rec);
        }
        if let Some(prev) = pending.take() {
            if !config.vcf_pass_only || line_is_pass(&prev) {
                out.push(prev);
            }
        }
        out
    }

    #[test]
    fn single_record_streamer_matches_var2vcf_valid_perl_state_machine() {
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(500),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        let mk_snv = |pos: i32, qual: f64| {
            let mut v = amplicon_passing_variant();
            v.start_pos = pos;
            v.end_pos = pos;
            v.mean_quality = qual;
            v
        };
        let mut empty_row = mk_snv(25, 35.0);
        empty_row.ref_allele.clear();

        let mut clean_dropped_sv = mk_snv(205, 35.0);
        clean_dropped_sv.var_allele = "<DEL>".to_string();
        clean_dropped_sv.var_type = "Deletion".to_string();
        clean_dropped_sv.end_pos = 260;
        clean_dropped_sv.sv = "0-5-1".to_string();

        let mut dirty_dropped_sv = clean_dropped_sv.clone();
        dirty_dropped_sv.start_pos = 305;
        dirty_dropped_sv.end_pos = 360;
        dirty_dropped_sv.mean_quality = 10.0; // fails q22.5

        let mut bias_amp_snv = mk_snv(408, 35.0);
        bias_amp_snv.hi_freq = 0.10;
        bias_amp_snv.bias = "2;1".to_string();
        bias_amp_snv.ref_fwd_cov = 30;
        bias_amp_snv.ref_rev_cov = 0;
        bias_amp_snv.fwd = 0;
        bias_amp_snv.rev = 12; // triggers Fisher Bias

        let mut snv_typed_dropped_sv = clean_dropped_sv.clone();
        snv_typed_dropped_sv.var_type = "SNV".to_string(); // synthetic library caller edge case
        snv_typed_dropped_sv.start_pos = 458;
        snv_typed_dropped_sv.end_pos = 495;

        let stream_rows: Vec<(Variant, Option<TestAmpCols>)> = vec![
            // 1. start=10 < opt_c(15) against initial pvs=0!
            (mk_snv(10, 35.0), None),
            // 2. Skip empty REF row
            (empty_row, None),
            // 3. PASS SNV at 30 followed by AMPBIAS SNV at 38 (AmpBiasSnvClusterProbe under -S)
            (mk_snv(30, 35.0), Some((4, 4, 0, false))),
            (mk_snv(38, 35.0), Some((1, 4, 0, true))),
            // 4. 3-SNV chain 100, 110 (clusters with 100, pvs stays 100), 120 (120-100>=15 -> PASS!)
            (mk_snv(100, 35.0), None),
            (mk_snv(110, 35.0), None),
            (mk_snv(120, 35.0), None),
            // 5. Clean dropped <DEL> at 205 flushes 200 and clears pending while keeping pvs=200
            (mk_snv(200, 35.0), None),
            (clean_dropped_sv, None),
            (mk_snv(210, 35.0), None),
            // 6. Dirty dropped <DEL> at 305: flushes 300 when !pass_only, skips at :187 when pass_only
            (mk_snv(300, 35.0), None),
            (dirty_dropped_sv, None),
            (mk_snv(310, 35.0), None),
            // 7. PASS SNV at 400 followed by Fisher-Bias + AMPBIAS SNV at 408 (pre_cluster NOT empty!)
            (mk_snv(400, 35.0), Some((4, 4, 0, false))),
            (bias_amp_snv, Some((1, 4, 0, true))),
            // 8. Synthetic `var_type == "SNV"` + `<DEL>` dropped SV at 458 clusters 450 before dropping!
            (mk_snv(450, 35.0), None),
            (snv_typed_dropped_sv, None),
            (mk_snv(480, 35.0), None),
        ];

        for cluster_opt in [
            None,
            Some(crate::config::VcfThreshold::new(0)),
            Some(crate::config::VcfThreshold::new(15)),
            Some(crate::config::VcfThreshold::with_raw(15, "015".to_string())),
            Some(crate::config::VcfThreshold::with_raw(15, "+15".to_string())),
        ] {
            for pass_only in [false, true] {
                let mut cfg = Config::default();
                cfg.vcf_cluster_dist = cluster_opt.clone();
                cfg.vcf_pass_only = pass_only;

                let expected = simulate_perl_var2vcf_valid(&stream_rows, &region, &cfg);

                let mut scratch = String::new();
                let mut streamer = SingleRecordStreamer::from_config(&cfg);
                let mut actual = Vec::new();
                for (var, amp) in &stream_rows {
                    let ev = build_single_vcf_event(&mut scratch, var, &region, &cfg, *amp);
                    streamer
                        .push_event(ev, |line| {
                            actual.push(line.to_string());
                            Ok(())
                        })
                        .unwrap();
                }
                streamer
                    .finish(|line| {
                        actual.push(line.to_string());
                        Ok(())
                    })
                    .unwrap();

                assert_eq!(
                    actual, expected,
                    "mismatch vs var2vcf_valid.pl simulator for cluster_opt={cluster_opt:?}, pass_only={pass_only}"
                );
                if !pass_only {
                    if let Some(ref thr) = cluster_opt {
                        if let Some(raw) = thr.raw.as_deref() {
                            let expected_tag = format!("Cluster{raw}bp");
                            assert!(
                                actual.iter().any(|l| l.contains(&expected_tag)),
                                "expected {expected_tag} in streamed output"
                            );
                        }
                    }
                }
            }
        }

        // Direct library `&Variant` callers with unrounded float fields evaluate filters
        // at `.var` table precision (`round_half_even`), matching formatted VCF fields.
        let mut unrounded_var = mk_snv(500, 22.46); // rounds to QUAL=22.5 >= 22.5
        unrounded_var.frequency = 0.01996; // rounds to AF=0.0200 >= 0.02
        unrounded_var.mean_position = 7.96; // rounds to PMEAN=8.0 >= 8.0
        unrounded_var.mean_mapping_quality = 9.96; // rounds to MQ=10.0 >= 10.0
        unrounded_var.nm = 5.24; // rounds to NM=5.2 <= 5.25
        let mut strict_cfg = Config::default();
        strict_cfg.af_threshold = 0.02;
        assert!(
            filter_variant(&unrounded_var, &strict_cfg, 0, None, 1.0, "0").is_empty(),
            "table-rounded boundary values must PASS in filter_variant"
        );
        strict_cfg.vcf_pass_only = true;
        let mut ev_scratch = String::new();
        let SingleVcfEvent::Record(rec) =
            build_single_vcf_event(&mut ev_scratch, &unrounded_var, &region, &strict_cfg, None)
        else {
            panic!("expected SingleVcfEvent::Record on table-rounded PASS boundary");
        };
        assert!(
            rec.as_str().contains("\t0/1:"),
            "expected table-rounded AF=0.0200 >= 0.02 to emit GT=0/1, got: {}",
            rec.as_str()
        );
    }

    #[test]
    fn vcf_header_rejects_invalid_reference_sample_and_malformed_fai_before_writing() {
        let empty_lengths = HashMap::new();

        for bad_ref in [
            "ref.fa\n##injected=1",
            "ref.fa\r##injected=1",
            "ref.fa\0extra",
            "ref.fa\x1b[31m",
            "ref.fa\x7f",
        ] {
            let mut cfg = Config::default();
            cfg.reference = bad_ref.to_string();
            let mut b1 = Vec::new();
            assert!(
                print_vcf_header(&mut b1, &cfg, &empty_lengths).is_err(),
                "expected print_vcf_header Err on reference={bad_ref:?}"
            );
            assert!(
                b1.is_empty(),
                "print_vcf_header must write 0 bytes before rejecting reference={bad_ref:?}"
            );
            let mut b2 = Vec::new();
            assert!(
                print_paired_vcf_header(&mut b2, &cfg, &empty_lengths).is_err(),
                "expected print_paired_vcf_header Err on reference={bad_ref:?}"
            );
            assert!(
                b2.is_empty(),
                "print_paired_vcf_header must write 0 bytes before rejecting reference={bad_ref:?}"
            );
        }

        for bad_sample in [
            "SAMP\n##injected=1",
            "SAMP\r##injected=1",
            "SAMP\tEXTRA_COL",
            "SAMP\0NUL",
            "SAMP\x7fDEL",
        ] {
            let mut cfg = Config::default();
            cfg.sample = bad_sample.to_string();
            let mut b1 = Vec::new();
            assert!(
                print_vcf_header(&mut b1, &cfg, &empty_lengths).is_err(),
                "expected print_vcf_header Err on sample={bad_sample:?}"
            );
            assert!(b1.is_empty());
            let mut b2 = Vec::new();
            assert!(
                print_paired_vcf_header(&mut b2, &cfg, &empty_lengths).is_err(),
                "expected print_paired_vcf_header Err on sample={bad_sample:?}"
            );
            assert!(b2.is_empty());
        }

        // Preserve `,`, `>`, `;`, and `=` in `config.sample` (`#CHROM` + `INFO` `SAMPLE=` parity, AR-16).
        let mut parity_cfg = Config::default();
        parity_cfg.sample = "TUMOR,rep1>armA;TAG=1|NORMAL,rep2>armB;TAG=2".to_string();
        let mut ok1 = Vec::new();
        print_vcf_header(&mut ok1, &parity_cfg, &empty_lengths).unwrap();
        assert!(String::from_utf8(ok1)
            .unwrap()
            .contains("\tTUMOR,rep1>armA;TAG=1|NORMAL,rep2>armB;TAG=2\n"));
        let mut ok2 = Vec::new();
        print_paired_vcf_header(&mut ok2, &parity_cfg, &empty_lengths).unwrap();
        assert!(String::from_utf8(ok2)
            .unwrap()
            .contains("\tTUMOR,rep1>armA;TAG=1\tNORMAL,rep2>armB;TAG=2\n"));

        // Preserve ASCII spaces in `#CHROM` sample columns (`var2vcf_valid.pl:116`, `var2vcf_paired.pl:43-49,115`)
        // while replacing Unicode line separators (`\u{0085}`, `\u{2028}`, `\u{2029}`) with `'_'`.
        let mut space_single_cfg = Config::default();
        space_single_cfg.sample = "My Sample\u{0085}A\u{2028}B\u{2029}C".to_string();
        let mut space_out1 = Vec::new();
        print_vcf_header(&mut space_out1, &space_single_cfg, &empty_lengths).unwrap();
        assert!(String::from_utf8(space_out1)
            .unwrap()
            .ends_with("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMy Sample_A_B_C\n"));

        let mut space_paired_cfg = Config::default();
        space_paired_cfg.sample = "Tumor A\u{2028}1|Normal B\u{2029}2\u{0085}3".to_string();
        let mut space_out2 = Vec::new();
        print_paired_vcf_header(&mut space_out2, &space_paired_cfg, &empty_lengths).unwrap();
        assert!(String::from_utf8(space_out2).unwrap().ends_with(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTumor A_1\tNormal B_2_3\n"
        ));

        let mut space_match_cfg = Config::default();
        space_match_cfg.sample = "Tumor A".to_string();
        let mut space_out3 = Vec::new();
        print_paired_vcf_header(&mut space_out3, &space_match_cfg, &empty_lengths).unwrap();
        assert!(String::from_utf8(space_out3).unwrap().ends_with(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTumor A\tTumor A-match\n"
        ));

        // Malformed 5-column .fai must fail loudly without writing `##fileformat=VCFv4.2`
        // and without falling back to the 2-column stub parser or BAM header.
        let dir = tempfile::TempDir::new().unwrap();
        let fa = dir.path().join("bad.fa");
        std::fs::write(&fa, b">chr1\nACGT\n").unwrap();
        let fai = dir.path().join("bad.fa.fai");
        let mut fallback_lengths = HashMap::new();
        fallback_lengths.insert("chr1".to_string(), 100usize);

        for bad_fai in [
            "chr1\t100\t6\t80\t79\n",
            "chr1\t100\t9223372036854775807\t80\t81\n",
            "chr1,evil\t100\t6\t80\t81\n",
            "chrStub,evil\t12345\n",
        ] {
            std::fs::write(&fai, bad_fai.as_bytes()).unwrap();
            let mut cfg = Config::default();
            cfg.reference = fa.to_string_lossy().into_owned();
            let mut b1 = Vec::new();
            assert!(
                print_vcf_header(&mut b1, &cfg, &fallback_lengths).is_err(),
                "expected Err on malformed .fai={bad_fai:?}"
            );
            assert!(
                b1.is_empty(),
                "must write 0 bytes before .fai error for {bad_fai:?}"
            );
            let mut b2 = Vec::new();
            assert!(
                print_paired_vcf_header(&mut b2, &cfg, &fallback_lengths).is_err(),
                "expected paired Err on malformed .fai={bad_fai:?}"
            );
            assert!(b2.is_empty());
        }

        // Valid 2-column stub .fai continues to work when lines have < 5 columns.
        std::fs::write(&fai, b"chrStub\t12345\n").unwrap();
        let mut stub_cfg = Config::default();
        stub_cfg.reference = fa.to_string_lossy().into_owned();
        let mut stub_out = Vec::new();
        print_vcf_header(&mut stub_out, &stub_cfg, &fallback_lengths).unwrap();
        assert!(String::from_utf8(stub_out)
            .unwrap()
            .contains("##contig=<ID=chrStub,length=12345>"));

        // Invalid @SQ fallback contig names are rejected before writing any header bytes.
        let mut bad_bam_lengths = HashMap::new();
        bad_bam_lengths.insert("chr1>injected".to_string(), 500usize);
        let mut sq_out = Vec::new();
        assert!(print_vcf_header(&mut sq_out, &Config::default(), &bad_bam_lengths).is_err());
        assert!(sq_out.is_empty());
    }

    #[test]
    fn test_vcf_header_compat_off_provenance_single_and_paired() {
        let mut lengths = HashMap::new();
        lengths.insert("chr1".to_string(), 1000usize);

        // Default COMPAT_VARDICTJAVA_1_8_3: zero extra header lines (100% byte-identical)
        let vj_cfg = Config::default();
        let mut single_vj = Vec::new();
        print_vcf_header(&mut single_vj, &vj_cfg, &lengths).unwrap();
        let single_vj_str = String::from_utf8(single_vj).unwrap();
        assert!(!single_vj_str.contains("##VarDictRustCompat"));
        assert!(single_vj_str
            .starts_with("##fileformat=VCFv4.2\n##source=VarDict_v1.8.2\n##reference="));

        let mut paired_vj = Vec::new();
        print_paired_vcf_header(&mut paired_vj, &vj_cfg, &lengths).unwrap();
        let paired_vj_str = String::from_utf8(paired_vj).unwrap();
        assert!(!paired_vj_str.contains("##VarDictRustCompat"));
        assert!(paired_vj_str
            .starts_with("##fileformat=VCFv4.2\n##source=VarDict_v1.8.2\n##reference="));

        // COMPAT_OFF: ##VarDictRustCompat=off right after ##source=VarDict_v1.8.2, emitted once
        let mut off_cfg = Config::default();
        off_cfg.compat = crate::config::COMPAT_OFF;

        let mut single_off = Vec::new();
        print_vcf_header(&mut single_off, &off_cfg, &lengths).unwrap();
        let single_off_str = String::from_utf8(single_off).unwrap();
        assert!(single_off_str.starts_with(
            "##fileformat=VCFv4.2\n##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n##reference="
        ));
        assert_eq!(single_off_str.matches("##VarDictRustCompat").count(), 1);

        let mut paired_off = Vec::new();
        print_paired_vcf_header(&mut paired_off, &off_cfg, &lengths).unwrap();
        let paired_off_str = String::from_utf8(paired_off).unwrap();
        assert!(paired_off_str.starts_with(
            "##fileformat=VCFv4.2\n##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n##reference="
        ));
        assert_eq!(paired_off_str.matches("##VarDictRustCompat").count(), 1);
    }

    #[test]
    fn test_vcf_info_sample_bijective_sanitization_single_and_paired() {
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(300),
            gene: "TP53".to_string(),
            amplicon: None,
        };
        let var = amplicon_passing_variant();
        let norm = clean_normal();

        fn decode_sanitized_sample(sample_val: &str) -> String {
            if sample_val == "-" {
                return String::new();
            }
            let bytes = sample_val.as_bytes();
            let mut out = Vec::with_capacity(bytes.len());
            let mut i = 0;
            while i < bytes.len() {
                if bytes[i] == b'%' {
                    assert!(
                        i + 2 < bytes.len(),
                        "truncated percent escape in {sample_val:?}"
                    );
                    let hex = std::str::from_utf8(&bytes[i + 1..i + 3]).unwrap();
                    let b = u8::from_str_radix(hex, 16)
                        .unwrap_or_else(|e| panic!("invalid hex %{hex} in {sample_val:?}: {e}"));
                    out.push(b);
                    i += 3;
                } else {
                    out.push(bytes[i]);
                    i += 1;
                }
            }
            String::from_utf8(out).expect("decoded sample must be valid UTF-8")
        }

        let cases = [
            ("", "-", ""),
            ("-", "%2D", "-"),
            ("%2D", "%252D", "%2D"),
            (".", "%2E", "."),
            ("%2E", "%252E", "%2E"),
            ("..", "..", ".."),
            ("_", "_", "_"),
            ("\0", "%00", "\0"),
            ("HG008-T", "HG008-T", "HG008-T"),
            ("a b;T=1", "a%20b%3BT%3D1", "a_b;T=1"),
            ("a_b;T=1", "a_b%3BT%3D1", "a_b;T=1"),
            (
                "a;FOO=1,bar%20baz\tq",
                "a%3BFOO%3D1%2Cbar%2520baz%09q",
                "a;FOO=1,bar%20baz_q",
            ),
            ("a;b", "a%3Bb", "a;b"),
            ("a%3Bb", "a%253Bb", "a%3Bb"),
            ("a=b", "a%3Db", "a=b"),
            ("a%3Db", "a%253Db", "a%3Db"),
            ("a,b", "a%2Cb", "a,b"),
            ("a%2Cb", "a%252Cb", "a%2Cb"),
            ("α\u{0085}β", "α%C2%85β", "α_β"),
        ];

        let mut seen_encoded_off = std::collections::HashSet::with_capacity(cases.len());
        for (raw, expected_off, expected_vj) in cases {
            let mut direct_vj = String::new();
            push_vcf_info_sample(&mut direct_vj, raw, false);
            assert_eq!(direct_vj, expected_vj, "helper VJ mismatch for {raw:?}");
            let mut direct_off = String::new();
            push_vcf_info_sample(&mut direct_off, raw, true);
            assert_eq!(direct_off, expected_off, "helper OFF mismatch for {raw:?}");
            assert_eq!(
                decode_sanitized_sample(&direct_off),
                raw,
                "bijective round-trip failed for {raw:?} -> {direct_off:?}"
            );
            assert!(
                seen_encoded_off.insert(direct_off.clone()),
                "collision in sanitized INFO/SAMPLE for {raw:?}: {direct_off:?}"
            );

            // Single-sample COMPAT_VARDICTJAVA_1_8_3
            let mut vj_cfg = Config::default();
            vj_cfg.sample = raw.to_string();
            let rec_vj = format_vcf_record(&var, &region, &vj_cfg, &[], 1.0, "1.0", None);
            let info_vj = rec_vj.split('\t').nth(7).unwrap();
            assert!(
                info_vj.starts_with(&format!("SAMPLE={expected_vj};TYPE=")),
                "single VJ mismatch for {raw:?}: {info_vj}"
            );

            // Single-sample COMPAT_OFF (direct + streamer event builder)
            let mut off_cfg = Config::default();
            off_cfg.compat = crate::config::COMPAT_OFF;
            off_cfg.sample = raw.to_string();
            let rec_off = format_vcf_record(&var, &region, &off_cfg, &[], 1.0, "1.0", None);
            let info_off = rec_off.split('\t').nth(7).unwrap();
            assert!(
                info_off.starts_with(&format!("SAMPLE={expected_off};TYPE=")),
                "single OFF mismatch for {raw:?}: {info_off}"
            );
            let sample_entry_off = info_off.split(';').next().unwrap();
            assert_eq!(sample_entry_off, format!("SAMPLE={expected_off}"));

            let mut scratch = String::new();
            let SingleVcfEvent::Record(ev_rec) =
                build_single_vcf_event(&mut scratch, &var, &region, &off_cfg, None)
            else {
                panic!("expected SingleVcfEvent::Record");
            };
            let ev_info_off = ev_rec.as_str().split('\t').nth(7).unwrap();
            assert!(
                ev_info_off.starts_with(&format!("SAMPLE={expected_off};TYPE=")),
                "event builder OFF mismatch for {raw:?}: {ev_info_off}"
            );

            // Paired somatic COMPAT_VARDICTJAVA_1_8_3 & COMPAT_OFF
            vj_cfg.sample = format!("{raw}|NORM;X=1");
            let prec_vj = format_paired_vcf_record(
                &somatic_sv(var.clone(), Some(norm.clone()), "StrongSomatic"),
                "chr1",
                &vj_cfg,
            );
            let pinfo_vj = prec_vj.as_str().split('\t').nth(7).unwrap();
            assert!(
                pinfo_vj.starts_with(&format!("STATUS=StrongSomatic;SAMPLE={expected_vj};TYPE=")),
                "paired VJ mismatch for {raw:?}: {pinfo_vj}"
            );

            off_cfg.sample = format!("{raw}|NORM;X=1");
            let prec_off = format_paired_vcf_record(
                &somatic_sv(var.clone(), Some(norm.clone()), "StrongSomatic"),
                "chr1",
                &off_cfg,
            );
            let pinfo_off = prec_off.as_str().split('\t').nth(7).unwrap();
            assert!(
                pinfo_off.starts_with(&format!("STATUS=StrongSomatic;SAMPLE={expected_off};TYPE=")),
                "paired OFF mismatch for {raw:?}: {pinfo_off}"
            );
            let psample_entry_off = pinfo_off.split(';').nth(1).unwrap();
            assert_eq!(psample_entry_off, format!("SAMPLE={expected_off}"));
        }

        // Explicit bijectivity collision checks under COMPAT_OFF
        let mut cfg_semi = Config::default();
        cfg_semi.compat = crate::config::COMPAT_OFF;
        cfg_semi.sample = "a;b".to_string();
        let mut cfg_lit = cfg_semi.clone();
        cfg_lit.sample = "a%3Bb".to_string();
        let r_semi = format_vcf_record(&var, &region, &cfg_semi, &[], 1.0, "1.0", None);
        let r_lit = format_vcf_record(&var, &region, &cfg_lit, &[], 1.0, "1.0", None);
        assert_ne!(
            r_semi.split('\t').nth(7),
            r_lit.split('\t').nth(7),
            "encoding must be bijective on literal %3B vs ';'"
        );

        // #CHROM header sample columns remain untouched raw names even under COMPAT_OFF
        let mut hdr_cfg = Config::default();
        hdr_cfg.compat = crate::config::COMPAT_OFF;
        hdr_cfg.sample = "TUM;FOO=1,bar%20baz|NORM;BAR=2,qux%20".to_string();
        let empty = HashMap::new();
        let mut shdr = Vec::new();
        print_vcf_header(&mut shdr, &hdr_cfg, &empty).unwrap();
        assert!(String::from_utf8(shdr)
            .unwrap()
            .ends_with("\tTUM;FOO=1,bar%20baz|NORM;BAR=2,qux%20\n"));
        let mut phdr = Vec::new();
        print_paired_vcf_header(&mut phdr, &hdr_cfg, &empty).unwrap();
        assert!(String::from_utf8(phdr)
            .unwrap()
            .ends_with("\tTUM;FOO=1,bar%20baz\tNORM;BAR=2,qux%20\n"));
    }

    #[test]
    fn test_chrom_compare_strict_total_order_and_mixed_sex_contig_reorder() {
        use std::cmp::Ordering;

        assert_eq!(chrom_compare("1", "chr1"), Ordering::Less);
        assert_eq!(chrom_compare("chr1", "1"), Ordering::Greater);
        assert_eq!(chrom_compare("X", "chrX"), Ordering::Less);
        assert_eq!(chrom_compare("chrX", "X"), Ordering::Greater);
        assert_eq!(chrom_compare("M", "chrM"), Ordering::Less);
        assert_eq!(chrom_compare("chrM", "M"), Ordering::Greater);
        assert_eq!(chrom_compare("1", ""), Ordering::Less);
        assert_eq!(chrom_compare("1", "chr"), Ordering::Less);
        assert_eq!(chrom_compare("chr1", ""), Ordering::Less);
        assert_eq!(chrom_compare("chr1", "chr"), Ordering::Less);
        assert_eq!(chrom_compare("X", ""), Ordering::Less);
        assert_eq!(chrom_compare("X", "chr"), Ordering::Less);
        assert_eq!(chrom_compare("MT", ""), Ordering::Less);
        assert_eq!(chrom_compare("MT", "chr"), Ordering::Less);
        assert_eq!(chrom_compare("", "chr"), Ordering::Less);

        // Verify strict total order axioms across mixed contigs (including "" and "chr")
        let probes = [
            "",
            "chr",
            "1",
            "chr1",
            "01",
            "2",
            "chr2",
            "10",
            "chr10",
            "X",
            "chrX",
            "Y",
            "chrY",
            "M",
            "chrM",
            "MT",
            "chrMT",
            "GL000192.1",
            "chrUn_gl000220",
        ];
        for (i, &a) in probes.iter().enumerate() {
            assert_eq!(chrom_compare(a, a), Ordering::Equal);
            for (j, &b) in probes.iter().enumerate() {
                if i != j {
                    let ab = chrom_compare(a, b);
                    let ba = chrom_compare(b, a);
                    assert_ne!(ab, Ordering::Equal, "tie on distinct {a:?} vs {b:?}");
                    assert_eq!(ab.reverse(), ba, "antisymmetry broken for {a:?} vs {b:?}");
                }
            }
        }
        for &a in &probes {
            for &b in &probes {
                for &c in &probes {
                    if chrom_compare(a, b) == Ordering::Less
                        && chrom_compare(b, c) == Ordering::Less
                    {
                        assert_eq!(
                            chrom_compare(a, c),
                            Ordering::Less,
                            "transitivity broken for ({a:?}, {b:?}, {c:?})"
                        );
                    }
                }
            }
        }

        let mixed = [
            "chrX",
            "X",
            "chrY",
            "Y",
            "chrM",
            "MT",
            "chr1",
            "1",
            "GL000192.1",
            "chrUn_gl000220",
        ];
        assert_eq!(
            reorder_chromosomes_with_compat(&mixed, false),
            vec!["chr1", "1", "GL000192.1", "X", "Y", "MT", "chrUn_gl000220"]
        );
        assert_eq!(
            perl_reorder_chromosomes(&mixed),
            reorder_chromosomes_with_compat(&mixed, false)
        );
        assert_eq!(
            reorder_chromosomes_with_compat(&mixed, true),
            vec![
                "chr1",
                "1",
                "GL000192.1",
                "X",
                "chrX",
                "Y",
                "chrY",
                "MT",
                "chrM",
                "chrUn_gl000220"
            ]
        );
        assert_eq!(
            reorder_chromosomes_with_compat(&["chrX", "X", "chrX", "X"], true),
            vec!["X", "chrX"]
        );
    }

    #[test]
    fn test_ub5_preserve_discordant_svs_and_explicit_splitreads() {
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(1_000),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut disc_sv = amplicon_passing_variant();
        disc_sv.start_pos = 200;
        disc_sv.end_pos = 650;
        disc_sv.ref_allele = "A".to_string();
        disc_sv.var_allele = "<DUP>".to_string();
        disc_sv.var_type = "DUP".to_string();
        disc_sv.sv = "0-8-1".to_string();

        let mut zero_sv = disc_sv.clone();
        zero_sv.var_allele = "<DEL>".to_string();
        zero_sv.var_type = "Deletion".to_string();
        zero_sv.sv = "0-0-0".to_string();

        let mut scratch = String::new();

        // 1. Default COMPAT_VARDICTJAVA_1_8_3 drops `0-8-1`
        let vj_cfg = Config::default();
        assert_eq!(
            build_single_vcf_event(&mut scratch, &disc_sv, &region, &vj_cfg, None),
            SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start: None
            }
        );
        assert!(
            simulate_perl_var2vcf_valid(&[(disc_sv.clone(), None)], &region, &vj_cfg).is_empty()
        );

        // 2. COMPAT_OFF preserves `0-8-1` when `--min-splitreads` was NOT explicitly overridden
        for pass_only in [false, true] {
            let mut off_cfg = Config::default();
            off_cfg.compat = crate::config::COMPAT_OFF;
            off_cfg.vcf_pass_only = pass_only;
            let ev = build_single_vcf_event(&mut scratch, &disc_sv, &region, &off_cfg, None);
            let SingleVcfEvent::Record(rec) = ev.clone() else {
                panic!("expected discordant SV 0-8-1 to be emitted under COMPAT_OFF (pass_only={pass_only}), got {ev:?}");
            };
            assert!(rec
                .as_str()
                .contains(";SVTYPE=DUP;SVLEN=450;SPLITREAD=0;SPANPAIR=8\t"));
            let sim = simulate_perl_var2vcf_valid(&[(disc_sv.clone(), None)], &region, &off_cfg);
            assert_eq!(sim, vec![rec.as_str().to_string()]);
        }

        // 3. Explicit `--min-splitreads 1` (`vcf_min_splitreads_explicit = true`) or `vcf_min_splitreads = 2` drops `0-8-1` even under COMPAT_OFF
        let mut exp_one_cfg = Config::default();
        exp_one_cfg.compat = crate::config::COMPAT_OFF;
        exp_one_cfg.vcf_min_splitreads = 1;
        exp_one_cfg.vcf_min_splitreads_explicit = true;
        assert_eq!(
            build_single_vcf_event(&mut scratch, &disc_sv, &region, &exp_one_cfg, None),
            SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start: None
            }
        );

        let mut min_two_cfg = Config::default();
        min_two_cfg.compat = crate::config::COMPAT_OFF;
        min_two_cfg.vcf_min_splitreads = 2;
        assert_eq!(
            build_single_vcf_event(&mut scratch, &disc_sv, &region, &min_two_cfg, None),
            SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start: None
            }
        );

        // 4. `0-0-0` is dropped under both default and COMPAT_OFF unless `vcf_min_splitreads == 0`
        let mut off_cfg = Config::default();
        off_cfg.compat = crate::config::COMPAT_OFF;
        assert_eq!(
            build_single_vcf_event(&mut scratch, &zero_sv, &region, &off_cfg, None),
            SingleVcfEvent::SvSplitreadFlush {
                cluster_probe_start: None
            }
        );
        let mut zero_allow_cfg = off_cfg.clone();
        zero_allow_cfg.vcf_min_splitreads = 0;
        assert!(matches!(
            build_single_vcf_event(&mut scratch, &zero_sv, &region, &zero_allow_cfg, None),
            SingleVcfEvent::Record(_)
        ));
    }

    #[test]
    fn test_vcf_exact_binary_half_even_ties_single_and_paired() {
        let tie_3dp = f64::from_bits(0x3f40_624d_d2f1_a9fc); // 5e-4
        let tie_4dp = f64::from_bits(0x3f0a_36e2_eb1c_432d); // 5e-5
        let tie_5dp = f64::from_bits(0x3ed4_f8b5_88e3_68f1); // 5e-6

        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(500),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut var = amplicon_passing_variant();
        var.frequency = tie_4dp;
        var.hi_freq = tie_4dp;
        var.extra_freq = tie_4dp;
        var.hq_lq_ratio = tie_3dp;
        var.msi = tie_3dp;

        // Single-sample formatting: R-mode vs --fisher under default vs COMPAT_OFF
        for fisher in [false, true] {
            let mut vj_cfg = Config::default();
            vj_cfg.fisher = fisher;
            let vj_rec = format_vcf_record(&var, &region, &vj_cfg, &[], tie_5dp, "1.0", None);
            let vj_zero = if fisher { "0." } else { "0" };
            assert!(vj_rec.contains(&format!(";AF={vj_zero};")), "{vj_rec}");
            assert!(vj_rec.contains(&format!(";SBF={vj_zero};")), "{vj_rec}");
            assert!(vj_rec.contains(&format!(";SN={vj_zero};")), "{vj_rec}");
            assert!(vj_rec.contains(";HIAF=0.0000;"), "{vj_rec}");
            assert!(vj_rec.contains(&format!(";ADJAF={vj_zero};")), "{vj_rec}");
            assert!(vj_rec.contains(&format!(";MSI={vj_zero};")), "{vj_rec}");

            let mut off_cfg = vj_cfg.clone();
            off_cfg.compat = crate::config::COMPAT_OFF;
            let off_rec = format_vcf_record(&var, &region, &off_cfg, &[], tie_5dp, "1.0", None);
            assert!(off_rec.contains(";AF=0.0001;"), "{off_rec}");
            assert!(off_rec.contains(";SBF=0.00001;"), "{off_rec}");
            assert!(off_rec.contains(";SN=0.001;"), "{off_rec}");
            assert!(off_rec.contains(";HIAF=0.0001;"), "{off_rec}");
            assert!(off_rec.contains(";ADJAF=0.0001;"), "{off_rec}");
            assert!(off_rec.contains(";MSI=0.001;"), "{off_rec}");
            assert!(off_rec.contains(":0.0001:"), "{off_rec}");
        }

        // Filter threshold boundary on `5e-5` (vcf_af=0.0001) and `5e-4` (vcf_sn=0.001)
        let mut filt_cfg = Config::default();
        filt_cfg.vcf_af = Some(crate::config::VcfThreshold::new(0.0001));
        filt_cfg.vcf_sn = Some(crate::config::VcfThreshold::new(0.001));
        let vj_filters = filter_variant(&var, &filt_cfg, 0, None, 1.0, "1.0");
        assert!(
            vj_filters.contains(&"f0.0001".to_string())
                && vj_filters.contains(&"SN0.001".to_string())
        );

        filt_cfg.compat = crate::config::COMPAT_OFF;
        let off_filters = filter_variant(&var, &filt_cfg, 0, None, 1.0, "1.0");
        assert!(
            off_filters.is_empty(),
            "expected PASS under COMPAT_OFF, got {off_filters:?}"
        );

        // Paired somatic VCF formatting: default vs COMPAT_OFF
        let mut norm = clean_normal();
        norm.frequency = tie_4dp;
        norm.hi_freq = tie_4dp;
        norm.extra_freq = tie_4dp;
        norm.hq_lq_ratio = tie_3dp;
        let sv = somatic_sv(var, Some(norm), "StrongSomatic");

        for fisher in [false, true] {
            let mut pvj_cfg = Config::default();
            pvj_cfg.fisher = fisher;
            let pvj = format_paired_vcf_record(&sv, "chr1", &pvj_cfg);
            let vj_zero = if fisher { "0." } else { "0" };
            assert!(
                pvj.as_str().contains(&format!(";AF={vj_zero};")),
                "{}",
                pvj.as_str()
            );
            assert!(pvj.as_str().contains(";MSI=0.000;"), "{}", pvj.as_str());

            let mut poff_cfg = pvj_cfg.clone();
            poff_cfg.compat = crate::config::COMPAT_OFF;
            let poff = format_paired_vcf_record(&sv, "chr1", &poff_cfg);
            assert!(poff.as_str().contains(";AF=0.0001;"), "{}", poff.as_str());
            assert!(poff.as_str().contains(";MSI=0.001;"), "{}", poff.as_str());
            let tumor_sample_col = poff.as_str().split('\t').nth(9).unwrap();
            assert!(tumor_sample_col.contains(":0.0001:"), "{tumor_sample_col}");
            assert!(
                tumor_sample_col.contains(":0.001:0.0001:0.0001:"),
                "{tumor_sample_col}"
            );
        }
    }

    #[test]
    fn test_wave4_af_threshold_raw_pileup_preservation_and_vcf_af_override() {
        use crate::config::VcfThreshold;

        let lengths = HashMap::new();
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(500),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let render_single = |cfg: &Config| -> String {
            let mut b = Vec::new();
            print_vcf_header(&mut b, cfg, &lengths).unwrap();
            String::from_utf8(b).unwrap()
        };
        let render_paired = |cfg: &Config| -> String {
            let mut b = Vec::new();
            print_paired_vcf_header(&mut b, cfg, &lengths).unwrap();
            String::from_utf8(b).unwrap()
        };

        // 1. Single-sample (`AstraZeneca-NGS/VarDict@009e017` `var2vcf_valid.pl:21,99,159`,
        //    `MHH-Bioinformatics-Hematology/vardictcpp#4`):
        //    - `-f 0` (`af_threshold == 0.0 && !af_threshold_truthy_zero`, `raw == Some("0")`) -> `"0.02"` (`f0.02`)
        //    - `-f 0.0` (`af_threshold_truthy_zero == true`, `raw == Some("0.0")`) -> `"0.0"` (`f0.0`)
        //    - `-f -0` (`af_threshold_truthy_zero == true`, `raw == Some("0")`) -> `"0"` (`f0`)
        //    - `-f 0.050` / `-f 1e-5` / `-f .01` -> verbatim `f0.050`, `f1e-5`, `f.01`
        for (af_val, truthy_zero, raw_opt, exp_lbl, probe_af, exp_filtered, exp_gt) in [
            (0.0, false, Some("0"), "0.02", 0.01, true, "0/0"),
            (0.0, true, Some("0.0"), "0.0", 0.01, false, "0/1"),
            (0.0, true, Some("0"), "0", 0.01, false, "0/1"),
            (0.05, false, Some("0.050"), "0.050", 0.04, true, "0/0"),
            (1e-5, false, Some("1e-5"), "1e-5", 0.0, true, "0/0"),
            (0.01, false, Some(".01"), ".01", 0.005, true, "0/0"),
        ] {
            let mut cfg = Config::default();
            cfg.af_threshold = af_val;
            cfg.af_threshold_truthy_zero = truthy_zero;
            cfg.af_threshold_raw = raw_opt.map(str::to_string);

            let sh = render_single(&cfg);
            let exp_hdr =
                format!(r#"##FILTER=<ID=f{exp_lbl},Description="Allele frequency < {exp_lbl}">"#);
            assert!(
                sh.contains(&exp_hdr),
                "single header mismatch for raw={raw_opt:?}: expected {exp_hdr:?} in:\n{sh}"
            );

            let mut var = amplicon_passing_variant();
            var.frequency = probe_af;
            let filters = filter_variant(&var, &cfg, 0, None, 1.0, "1.0");
            let exp_tag = format!("f{exp_lbl}");
            assert_eq!(
                filters.contains(&exp_tag),
                exp_filtered,
                "single filter mismatch for raw={raw_opt:?}: got {filters:?}"
            );

            let mut scratch = String::new();
            let SingleVcfEvent::Record(ev_rec) =
                build_single_vcf_event(&mut scratch, &var, &region, &cfg, None)
            else {
                panic!("expected Record for raw={raw_opt:?}");
            };
            if exp_filtered {
                assert_eq!(ev_rec.filter_str(), exp_tag, "raw={raw_opt:?}");
            } else {
                assert_eq!(ev_rec.filter_str(), "PASS", "raw={raw_opt:?}");
            }
            let sample_col = ev_rec.as_str().split('\t').nth(9).unwrap();
            assert!(
                sample_col.starts_with(&format!("{exp_gt}:")),
                "single GT mismatch for raw={raw_opt:?}: expected {exp_gt}, got {sample_col}"
            );
        }

        // 2. Paired mode (`var2vcf_paired.pl:21,85,165`): `defined($opt_f)` semantics so
        //    `-f 0` (`raw == Some("0")`) emits `f0`, `-f 0.0` emits `f0.0`, and `-f 0.050`/`1e-5`/`.01` verbatim!
        for (af_val, truthy_zero, raw_opt, exp_lbl, probe_af, exp_filtered, exp_gt) in [
            (0.0, false, Some("0"), "0", 0.01, false, "0/1"),
            (0.0, true, Some("0.0"), "0.0", 0.01, false, "0/1"),
            (0.05, false, Some("0.050"), "0.050", 0.04, true, "0/0"),
            (1e-5, false, Some("1e-5"), "1e-5", 0.0, true, "0/0"),
            (0.01, false, Some(".01"), ".01", 0.005, true, "0/0"),
        ] {
            let mut pcfg = Config::default();
            pcfg.af_threshold = af_val;
            pcfg.af_threshold_truthy_zero = truthy_zero;
            pcfg.af_threshold_raw = raw_opt.map(str::to_string);

            let ph = render_paired(&pcfg);
            let exp_hdr =
                format!(r#"##FILTER=<ID=f{exp_lbl},Description="Allele frequency < {exp_lbl}">"#);
            assert!(
                ph.contains(&exp_hdr),
                "paired header mismatch for raw={raw_opt:?}: expected {exp_hdr:?} in:\n{ph}"
            );

            let mut tumor = clean_normal();
            tumor.var_type = "SNV".to_string();
            tumor.frequency = probe_af;
            let mut dirty_norm = clean_normal();
            dirty_norm.pos_coverage = 0; // !normal_clean
            dirty_norm.frequency = 0.0;
            let prec = format_paired_vcf_record(
                &somatic_sv(tumor, Some(dirty_norm), "LikelySomatic"),
                "chr1",
                &pcfg,
            );
            let exp_tag = format!("f{exp_lbl}");
            if exp_filtered {
                assert_eq!(prec.filter_str(), exp_tag, "paired raw={raw_opt:?}");
            } else {
                assert_eq!(prec.filter_str(), "PASS", "paired raw={raw_opt:?}");
            }
            let tumor_col = prec.as_str().split('\t').nth(9).unwrap();
            assert!(
                tumor_col.starts_with(&format!("{exp_gt}:")),
                "paired GT mismatch for raw={raw_opt:?}: expected {exp_gt}, got {tumor_col}"
            );
        }

        // 3. Pileup `-f 0.001 -p` (`pileup = true`, `freq = -1.0`, `af_threshold = 0.001`, `raw = Some("0.001")`)
        //    preserves `0.001` (`f0.001`) instead of falling back to `0.02`, while `-p` without `-f` keeps `0.01`.
        let mut pileup_custom = Config::default();
        pileup_custom.pileup = true;
        pileup_custom.af_threshold = 0.001;
        pileup_custom.af_threshold_raw = Some("0.0010".to_string());
        pileup_custom.apply_pileup_overrides();
        assert_eq!(pileup_custom.freq, -1.0);
        assert!(render_single(&pileup_custom)
            .contains(r#"##FILTER=<ID=f0.0010,Description="Allele frequency < 0.0010">"#));
        let mut v_pass = amplicon_passing_variant();
        v_pass.frequency = 0.005; // >= 0.001 (would fail if fallen back to 0.02!)
        assert!(filter_variant(&v_pass, &pileup_custom, 0, None, 1.0, "1.0").is_empty());
        let rec_p_pass = format_vcf_record(&v_pass, &region, &pileup_custom, &[], 1.0, "1.0", None);
        assert!(rec_p_pass.split('\t').nth(9).unwrap().starts_with("0/1:"));
        let mut v_sub = amplicon_passing_variant();
        v_sub.frequency = 0.0005; // < 0.001 -> f0.0010
        assert_eq!(
            filter_variant(&v_sub, &pileup_custom, 0, None, 1.0, "1.0"),
            vec!["f0.0010"]
        );

        let mut pileup_default = Config::default();
        pileup_default.pileup = true;
        pileup_default.apply_pileup_overrides();
        assert!(render_single(&pileup_default)
            .contains(r#"##FILTER=<ID=f0.01,Description="Allele frequency < 0.01">"#));

        // 4. Explicit `--vcf-af` (`config.vcf_af`) ALWAYS overrides `-f` (`af_threshold` / `af_threshold_raw`),
        //    and programmatic `af_threshold_raw = None` / malicious `raw` sanitize via `write_vcf_threshold_label`.
        let mut override_cfg = Config::default();
        override_cfg.af_threshold = 0.0;
        override_cfg.af_threshold_truthy_zero = false;
        override_cfg.af_threshold_raw = Some("0".to_string());
        override_cfg.vcf_af = Some(VcfThreshold::with_raw(0.08, "0.080".to_string()));
        assert!(render_single(&override_cfg)
            .contains(r#"##FILTER=<ID=f0.080,Description="Allele frequency < 0.080">"#));
        assert!(render_paired(&override_cfg)
            .contains(r#"##FILTER=<ID=f0.080,Description="Allele frequency < 0.080">"#));
        let mut v_06 = amplicon_passing_variant();
        v_06.frequency = 0.06;
        assert_eq!(
            filter_variant(&v_06, &override_cfg, 0, None, 1.0, "1.0"),
            vec!["f0.080"]
        );

        let mut prog_sci = Config::default();
        prog_sci.af_threshold = 1e-5;
        prog_sci.af_threshold_raw = None;
        assert!(render_single(&prog_sci)
            .contains(r#"##FILTER=<ID=f1e-05,Description="Allele frequency < 1e-05">"#));
        assert!(render_paired(&prog_sci)
            .contains(r#"##FILTER=<ID=f1e-05,Description="Allele frequency < 1e-05">"#));

        let mut evil_raw = Config::default();
        evil_raw.af_threshold = 0.05;
        evil_raw.af_threshold_raw = Some("0.05\n##evil".to_string());
        for h in [render_single(&evil_raw), render_paired(&evil_raw)] {
            assert!(!h.contains("##evil"));
            assert!(h.contains(r#"##FILTER=<ID=f0.05,Description="Allele frequency < 0.05">"#));
        }

        // 5. Differential header check vs live upstream `perl var2vcf_valid.pl` & `var2vcf_paired.pl`
        let repo_root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let valid_pl = repo_root.join("VarDictJava/VarDict/var2vcf_valid.pl");
        let paired_pl = repo_root.join("VarDictJava/VarDict/var2vcf_paired.pl");
        if valid_pl.exists()
            && paired_pl.exists()
            && std::process::Command::new("perl")
                .arg("-v")
                .output()
                .is_ok_and(|o| o.status.success())
        {
            for (raw_f, af_val, truthy_zero) in [
                ("0", 0.0, false),
                ("0.0", 0.0, true),
                ("0.050", 0.05, false),
                ("1e-5", 1e-5, false),
                (".01", 0.01, false),
            ] {
                let mut cfg = Config::default();
                cfg.af_threshold = af_val;
                cfg.af_threshold_truthy_zero = truthy_zero;
                cfg.af_threshold_raw = Some(raw_f.to_string());

                for (script, rust_hdr) in [
                    (&valid_pl, render_single(&cfg)),
                    (&paired_pl, render_paired(&cfg)),
                ] {
                    let mut child = std::process::Command::new("perl")
                        .arg(script)
                        .args(["-N", "SAMPLE", "-f", raw_f])
                        .stdin(std::process::Stdio::piped())
                        .stdout(std::process::Stdio::piped())
                        .spawn()
                        .unwrap();
                    drop(child.stdin.take());
                    let out = child.wait_with_output().unwrap();
                    assert!(out.status.success());
                    let perl_hdr = String::from_utf8(out.stdout).unwrap();
                    let perl_f_line = perl_hdr
                        .lines()
                        .find(|l| l.starts_with("##FILTER=<ID=f"))
                        .expect("perl f filter header line");
                    let rust_f_line = rust_hdr
                        .lines()
                        .find(|l| l.starts_with("##FILTER=<ID=f"))
                        .expect("rust f filter header line");
                    assert_eq!(
                        rust_f_line,
                        perl_f_line,
                        "mismatch vs {:?} for -f {raw_f:?}",
                        script.file_name()
                    );
                }
            }
        }
    }

    #[test]
    fn test_wave4_canonical_sv_vcf_anchoring_signed_svlen_and_paired_sv_info() {
        let lengths = HashMap::new();
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(5000),
            gene: "TEST".to_string(),
            amplicon: None,
        };

        let mut vj_cfg = Config::default();
        vj_cfg.omit_end_tag = false;
        let mut anchor_only_cfg = vj_cfg.clone();
        anchor_only_cfg.compat.canonical_sv_vcf_anchoring = true;

        // 1. Single-sample `<DEL>` negative `SVLEN`, `<DUP>` positive `SVLEN`, and `<INV>` `SVLEN`
        //    (`clintval/vartovcf#107`, `clintval/vartovcf#192`, `AstraZeneca-NGS/VarDictJava#398`).
        let mut del_sv = amplicon_passing_variant();
        del_sv.start_pos = 1000;
        del_sv.end_pos = 1250;
        del_sv.ref_allele = "A".to_string();
        del_sv.var_allele = "<DEL>".to_string();
        del_sv.var_type = "Deletion".to_string();
        del_sv.sv = "6-4-1".to_string();

        let del_vj = format_vcf_record(&del_sv, &region, &vj_cfg, &[], 1.0, "1.0", None);
        assert!(del_vj.contains(";END=1250;") && del_vj.contains(";SVTYPE=DEL;SVLEN=250;"));
        let del_off = format_vcf_record(&del_sv, &region, &anchor_only_cfg, &[], 1.0, "1.0", None);
        assert!(
            del_off.contains(";END=1250;") && del_off.contains(";SVTYPE=DEL;SVLEN=-250;"),
            "canonical <DEL> must emit negative SVLEN=-250: {del_off}"
        );

        // Degenerate end_pos == start_pos keeps SVLEN=0
        let mut del_zero = del_sv.clone();
        del_zero.end_pos = 1000;
        let del_zero_off =
            format_vcf_record(&del_zero, &region, &anchor_only_cfg, &[], 1.0, "1.0", None);
        assert!(del_zero_off.contains(";SVTYPE=DEL;SVLEN=0;"));

        // Shifted `<INV>` (`POS = 1000, END = 1250`, both with `<INV250>` genotype and `None` genotype)
        // omits `+1` so `SVLEN == END - POS == 250`.
        let mut inv_shifted = del_sv.clone();
        inv_shifted.var_allele = "<INV>".to_string();
        inv_shifted.var_type = "INV".to_string();
        inv_shifted.genotype = Some("A/<INV250>".to_string());
        let inv_shifted_off = format_vcf_record(
            &inv_shifted,
            &region,
            &anchor_only_cfg,
            &[],
            1.0,
            "1.0",
            None,
        );
        assert!(
            inv_shifted_off.contains(";END=1250;")
                && inv_shifted_off.contains(";SVTYPE=INV;SVLEN=250;"),
            "shifted <INV> must emit SVLEN=250 == END - POS: {inv_shifted_off}"
        );
        inv_shifted.genotype = None;
        let inv_shifted_none = format_vcf_record(
            &inv_shifted,
            &region,
            &anchor_only_cfg,
            &[],
            1.0,
            "1.0",
            None,
        );
        assert!(inv_shifted_none.contains(";SVTYPE=INV;SVLEN=250;"));

        // Unshifted `<INV>` at contig start `POS = 1, END = 250` or unloaded/`'N'` `POS = 500, END = 749`
        // with `<INV250>` preserves true inversion length `SVLEN=250`.
        let mut inv_pos1 = inv_shifted.clone();
        inv_pos1.start_pos = 1;
        inv_pos1.end_pos = 250;
        inv_pos1.genotype = Some("A/<INV250>".to_string());
        assert!(
            format_vcf_record(&inv_pos1, &region, &anchor_only_cfg, &[], 1.0, "1.0", None)
                .contains(";SVTYPE=INV;SVLEN=250;")
        );
        inv_pos1.genotype = None;
        assert!(
            format_vcf_record(&inv_pos1, &region, &anchor_only_cfg, &[], 1.0, "1.0", None)
                .contains(";SVTYPE=INV;SVLEN=250;")
        );
        let mut inv_n_fallback = inv_shifted;
        inv_n_fallback.start_pos = 500;
        inv_n_fallback.end_pos = 749;
        inv_n_fallback.genotype = Some("N/<INV250>".to_string());
        assert!(format_vcf_record(
            &inv_n_fallback,
            &region,
            &anchor_only_cfg,
            &[],
            1.0,
            "1.0",
            None
        )
        .contains(";SVTYPE=INV;SVLEN=250;"));

        // 2. Paired header & records (`print_paired_vcf_header` & `format_paired_vcf_record`)
        let mut ph_vj_buf = Vec::new();
        print_paired_vcf_header(&mut ph_vj_buf, &vj_cfg, &lengths).unwrap();
        let ph_vj = String::from_utf8(ph_vj_buf).unwrap();
        assert_eq!(ph_vj.matches("##INFO=<ID=END,").count(), 1);
        assert!(!ph_vj.contains("##INFO=<ID=SVTYPE,"));
        assert!(!ph_vj.contains("##INFO=<ID=SVLEN,"));
        assert!(!ph_vj.contains("##ALT=<ID="));

        let mut ph_off_buf = Vec::new();
        print_paired_vcf_header(&mut ph_off_buf, &anchor_only_cfg, &lengths).unwrap();
        let ph_off = String::from_utf8(ph_off_buf).unwrap();
        assert_eq!(
            ph_off.matches("##INFO=<ID=END,").count(),
            1,
            "paired header must NEVER duplicate ##INFO=<ID=END,...>:\n{ph_off}"
        );
        assert_eq!(ph_off.matches("##INFO=<ID=SVTYPE,").count(), 1);
        assert_eq!(ph_off.matches("##INFO=<ID=SVLEN,").count(), 1);
        assert_eq!(
            ph_off
                .matches(r#"##ALT=<ID=DEL,Description="Deletion">"#)
                .count(),
            1
        );
        assert_eq!(
            ph_off
                .matches(r#"##ALT=<ID=DUP,Description="Duplication">"#)
                .count(),
            1
        );
        assert_eq!(
            ph_off
                .matches(r#"##ALT=<ID=INV,Description="Inversion">"#)
                .count(),
            1
        );

        // Paired & single `<DEL>`, `<DUP>`, and `<INV>` emit `;END=...;SVTYPE=...;SVLEN=...` under
        // `canonical_sv_vcf_anchoring` even when `omit_end_tag == true` (`Config::default()` / `-E <COL>`),
        // respect explicit `--no-end` (`vcf_no_end_explicit = true`), and omit `;END=` on non-SVs / `<R,R>`.
        let default_compat_off_cfg = Config {
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };
        assert!(default_compat_off_cfg.omit_end_tag && !default_compat_off_cfg.vcf_no_end_explicit);
        let single_del_default_off = format_vcf_record(
            &del_sv,
            &region,
            &default_compat_off_cfg,
            &[],
            1.0,
            "1.0",
            None,
        );
        assert!(
            single_del_default_off.contains(";END=1250;")
                && single_del_default_off.contains(";SVTYPE=DEL;SVLEN=-250;"),
            "Config::default() + COMPAT_OFF must emit ;END=1250; on single symbolic <DEL>: {single_del_default_off}"
        );
        let single_snv_default_off = format_vcf_record(
            &amplicon_passing_variant(),
            &region,
            &default_compat_off_cfg,
            &[],
            1.0,
            "1.0",
            None,
        );
        assert!(
            !single_snv_default_off.contains(";END="),
            "Config::default() + COMPAT_OFF must keep omitting ;END= on non-SV SNVs: {single_snv_default_off}"
        );
        let mut single_del_explicit_no_end_cfg = default_compat_off_cfg.clone();
        single_del_explicit_no_end_cfg.vcf_no_end_explicit = true;
        let single_del_explicit_no_end = format_vcf_record(
            &del_sv,
            &region,
            &single_del_explicit_no_end_cfg,
            &[],
            1.0,
            "1.0",
            None,
        );
        assert!(
            !single_del_explicit_no_end.contains(";END=")
                && single_del_explicit_no_end.contains(";SVTYPE=DEL;SVLEN=-250;"),
            "vcf_no_end_explicit=true must suppress ;END= on single symbolic <DEL>: {single_del_explicit_no_end}"
        );

        let mut p_del = clean_normal();
        p_del.start_pos = 1000;
        p_del.end_pos = 1250;
        p_del.ref_allele = "A".to_string();
        p_del.var_allele = "<DEL>".to_string();
        p_del.var_type = "Deletion".to_string();
        let p_del_vj = format_paired_vcf_record(
            &somatic_sv(p_del.clone(), None, "StrongSomatic"),
            "chr1",
            &vj_cfg,
        );
        assert!(!p_del_vj.as_str().contains(";END="));
        assert!(!p_del_vj.as_str().contains(";SVTYPE="));
        assert!(!p_del_vj.as_str().contains(";SVLEN="));

        let p_del_off = format_paired_vcf_record(
            &somatic_sv(p_del.clone(), None, "StrongSomatic"),
            "chr1",
            &default_compat_off_cfg,
        );
        assert!(
            p_del_off
                .as_str()
                .contains(";END=1250;SVTYPE=DEL;SVLEN=-250;SPLITREAD=0;SPANPAIR=0\tGT:"),
            "paired <DEL> under Config::default() + COMPAT_OFF must emit ;END=1250;SVTYPE=DEL;SVLEN=-250;SPLITREAD=0;SPANPAIR=0: {}",
            p_del_off.as_str()
        );

        let mut no_end_anchor_cfg = default_compat_off_cfg;
        no_end_anchor_cfg.omit_end_tag = true;
        no_end_anchor_cfg.vcf_no_end_explicit = true;
        let p_del_no_end = format_paired_vcf_record(
            &somatic_sv(p_del, None, "StrongSomatic"),
            "chr1",
            &no_end_anchor_cfg,
        );
        assert!(!p_del_no_end.as_str().contains(";END="));
        assert!(p_del_no_end
            .as_str()
            .contains(";SVTYPE=DEL;SVLEN=-250;SPLITREAD=0;SPANPAIR=0\tGT:"));

        let mut p_dup = clean_normal();
        p_dup.start_pos = 2000;
        p_dup.end_pos = 2400;
        p_dup.ref_allele = "C".to_string();
        p_dup.var_allele = "<DUP>".to_string();
        p_dup.var_type = "DUP".to_string();
        let p_dup_off = format_paired_vcf_record(
            &somatic_sv(p_dup, None, "StrongSomatic"),
            "chr1",
            &anchor_only_cfg,
        );
        assert!(p_dup_off
            .as_str()
            .contains(";END=2400;SVTYPE=DUP;SVLEN=400\tGT:"));

        // Shifted & unshifted (`StrongLOH` via `end_var.genotype`) paired `<INV>`
        let mut p_inv = clean_normal();
        p_inv.start_pos = 3000;
        p_inv.end_pos = 3300;
        p_inv.ref_allele = "G".to_string();
        p_inv.var_allele = "<INV>".to_string();
        p_inv.var_type = "INV".to_string();
        p_inv.genotype = Some("G/<INV300>".to_string());
        let p_inv_off = format_paired_vcf_record(
            &somatic_sv(p_inv.clone(), None, "StrongSomatic"),
            "chr1",
            &anchor_only_cfg,
        );
        assert!(p_inv_off
            .as_str()
            .contains(";END=3300;SVTYPE=INV;SVLEN=300\tGT:"));

        let mut loh_t = Variant::new();
        loh_t.start_pos = 1;
        loh_t.end_pos = 300;
        loh_t.ref_allele = "G".to_string();
        loh_t.var_allele = "<INV>".to_string();
        loh_t.var_type = "INV".to_string();
        let mut loh_n = p_inv;
        loh_n.start_pos = 1;
        loh_n.end_pos = 300;
        let mut loh_sv = somatic_sv(loh_t, Some(loh_n), "StrongLOH");
        loh_sv.end_is_variant2 = true;
        let p_inv_loh = format_paired_vcf_record(&loh_sv, "chr1", &anchor_only_cfg);
        assert!(p_inv_loh
            .as_str()
            .contains(";END=300;SVTYPE=INV;SVLEN=300\tGT:"));

        // Non-SV SNV and `<R,R>` never emit paired SV tags
        let mut rr_var = clean_normal();
        rr_var.var_allele = "<R,R>".to_string();
        let rr_rec = format_paired_vcf_record(
            &somatic_sv(rr_var, None, "StrongSomatic"),
            "chr1",
            &anchor_only_cfg,
        );
        assert!(!rr_rec.as_str().contains(";END=") && !rr_rec.as_str().contains(";SVTYPE="));
    }

    #[test]
    fn test_wave4_paired_somatic_amplicon_header_ampbias_pstd_and_loh_concordance() {
        use crate::config::AmpliconConcordance;

        let lengths = HashMap::new();
        let render_paired = |cfg: &Config| -> String {
            let mut b = Vec::new();
            print_paired_vcf_header(&mut b, cfg, &lengths).unwrap();
            String::from_utf8(b).unwrap()
        };

        // 1. Paired amplicon header lines (`AstraZeneca-NGS/VarDictJava#378`) emitted iff
        //    `config.compat.paired_somatic_amplicon && config.amplicon.is_some() && config.region.is_none()`
        let mut amp_cfg = Config::default();
        amp_cfg.compat.paired_somatic_amplicon = true;
        amp_cfg.amplicon = Some("10:0.95".to_string());
        amp_cfg.region = None;

        let ph_amp = render_paired(&amp_cfg);
        for req in [
            r#"##INFO=<ID=GDAMP,Number=1,Type=Integer,Description="No. of amplicons supporting variant">"#,
            r#"##INFO=<ID=TLAMP,Number=1,Type=Integer,Description="Total of amplicons covering variant">"#,
            r#"##INFO=<ID=NCAMP,Number=1,Type=Integer,Description="No. of amplicons don't work">"#,
            r#"##INFO=<ID=AMPFLAG,Number=1,Type=Integer,Description="Top variant in amplicons don't match">"#,
            r#"##FILTER=<ID=AMPBIAS,Description="Indicate the variant has amplicon bias.">"#,
        ] {
            assert_eq!(
                ph_amp.matches(req).count(),
                1,
                "expected exactly 1 occurrence of {req:?} in:\n{ph_amp}"
            );
        }

        // Negative controls for header gating
        let mut no_compat = amp_cfg.clone();
        no_compat.compat.paired_somatic_amplicon = false;
        let mut no_amp_flag = amp_cfg.clone();
        no_amp_flag.amplicon = None;
        let mut with_region = amp_cfg.clone();
        with_region.region = Some("chr1:1-100".to_string());
        for neg_cfg in [&no_compat, &no_amp_flag, &with_region] {
            let h = render_paired(neg_cfg);
            assert!(!h.contains("ID=GDAMP,") && !h.contains("ID=AMPBIAS,"));
        }

        // 2. `AMPBIAS` evaluated OUTSIDE `if !normal_clean`: shared single-amplicon PCR artifact
        //    with clean normal (`normal_clean == true`) MUST still get `FILTER=AMPBIAS` (never `PASS`!)
        let mut germ_t = clean_normal();
        germ_t.var_type = "SNV".to_string();
        germ_t.mean_quality = 15.0; // < q22.5 (rescued by clean normal when amplicons agree)
        let mut germ_sv_biased = somatic_sv(germ_t.clone(), Some(clean_normal()), "Germline");
        germ_sv_biased.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 1,
            tlamp: 2,
            ncamp: 0,
            ampflag: false,
        });
        let rec_biased_germ = format_paired_vcf_record(&germ_sv_biased, "chr1", &amp_cfg);
        assert_eq!(
            rec_biased_germ.filter_str(),
            "AMPBIAS",
            "AMPBIAS must fire outside normal_clean so shared PCR artifacts never become PASS"
        );
        assert!(rec_biased_germ
            .as_str()
            .contains(";GDAMP=1;TLAMP=2;NCAMP=0;AMPFLAG=0\tGT:"));

        // Same germline call with concordant amplicons (`gdamp=2, tlamp=2, ncamp=0, ampflag=false`) rescues to PASS
        let mut germ_sv_clean_amp = somatic_sv(germ_t.clone(), Some(clean_normal()), "Germline");
        germ_sv_clean_amp.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 2,
            tlamp: 2,
            ncamp: 0,
            ampflag: false,
        });
        let rec_clean_germ = format_paired_vcf_record(&germ_sv_clean_amp, "chr1", &amp_cfg);
        assert_eq!(rec_clean_germ.filter_str(), "PASS");
        assert!(rec_clean_germ
            .as_str()
            .contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=0\tGT:"));

        // `!normal_clean` + tumor `q22.5` + `ampflag = true` appends `;AMPBIAS` and `;AMPFLAG=1`
        let mut dirty_n = clean_normal();
        dirty_n.pos_coverage = 0;
        let mut som_biased = somatic_sv(germ_t, Some(dirty_n.clone()), "StrongSomatic");
        som_biased.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 2,
            tlamp: 2,
            ncamp: 0,
            ampflag: true,
        });
        let rec_som_biased = format_paired_vcf_record(&som_biased, "chr1", &amp_cfg);
        assert_eq!(rec_som_biased.filter_str(), "q22.5;AMPBIAS");
        assert!(rec_som_biased
            .as_str()
            .contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=1\tGT:"));

        // 3. `pSTD` suppressed on BOTH `normal_clean` (`!v2.pstd && vd2 < 5`) and tumor (`!v1.pstd && vd1 < 5`)
        let mut low_vd_tumor = clean_normal();
        low_vd_tumor.var_type = "SNV".to_string();
        low_vd_tumor.total_pos_cov = 4; // rescued by StrongSomatic exception
        low_vd_tumor.pos_coverage = 4; // < 5 (`PAIRED_MIN_DEPTH`)
        low_vd_tumor.ref_fwd_cov = 0;
        low_vd_tumor.ref_rev_cov = 0;
        low_vd_tumor.fwd = 4;
        low_vd_tumor.rev = 0;
        low_vd_tumor.frequency = 1.0;
        low_vd_tumor.pstd = false; // would fire pSTD in non-amplicon mode!
        let mut deep_zero_n = clean_normal();
        deep_zero_n.total_pos_cov = 200;
        deep_zero_n.pos_coverage = 0;
        let mut ss_pstd_sv = somatic_sv(low_vd_tumor.clone(), Some(deep_zero_n), "StrongSomatic");
        ss_pstd_sv.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 1,
            tlamp: 1,
            ncamp: 0,
            ampflag: false,
        });
        assert_eq!(
            format_paired_vcf_record(&ss_pstd_sv, "chr1", &no_compat).filter_str(),
            "pSTD",
            "when paired_somatic_amplicon=false, pSTD fires and tumor_amplicon is ignored"
        );
        assert!(
            !format_paired_vcf_record(&ss_pstd_sv, "chr1", &no_compat)
                .as_str()
                .contains(";GDAMP="),
            "paired_somatic_amplicon=false must not emit GDAMP"
        );
        assert_eq!(
            format_paired_vcf_record(&ss_pstd_sv, "chr1", &amp_cfg).filter_str(),
            "PASS",
            "paired_somatic_amplicon=true must suppress tumor pSTD"
        );

        // Normal `!v2.pstd && vd2 < 5` also stays `normal_clean == true` when paired amplicon is active
        let mut norm_pstd0 = clean_normal();
        norm_pstd0.pos_coverage = 4; // >= v3 (3) and < d5 (5)
        norm_pstd0.pstd = false;
        let mut bad_q_t = clean_normal();
        bad_q_t.mean_quality = 12.0; // q22.5 unless rescued by normal_clean
        let mut germ_pstd0_sv = somatic_sv(bad_q_t, Some(norm_pstd0), "Germline");
        germ_pstd0_sv.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 1,
            tlamp: 1,
            ncamp: 0,
            ampflag: false,
        });
        assert_eq!(
            format_paired_vcf_record(&germ_pstd0_sv, "chr1", &no_compat).filter_str(),
            "q22.5"
        );
        assert_eq!(
            format_paired_vcf_record(&germ_pstd0_sv, "chr1", &amp_cfg).filter_str(),
            "PASS",
            "paired_somatic_amplicon=true must suppress normal pSTD in normal_clean"
        );

        // 4. `StrongLOH` / `Deletion` (`sv.end_is_variant2 && sv.variant1.pos_coverage == 0`)
        //    selects `normal_amplicon` over `tumor_amplicon`!
        let mut loh_t = Variant::new();
        loh_t.start_pos = 250;
        loh_t.end_pos = 250;
        loh_t.ref_allele = "A".to_string();
        loh_t.var_allele = "G".to_string();
        loh_t.var_type = "SNV".to_string();
        loh_t.total_pos_cov = 60;
        loh_t.pos_coverage = 0;
        let mut loh_sv = somatic_sv(loh_t, Some(clean_normal()), "StrongLOH");
        loh_sv.end_is_variant2 = true;
        loh_sv.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 0,
            tlamp: 3,
            ncamp: 0,
            ampflag: false,
        });
        loh_sv.normal_amplicon = Some(AmpliconConcordance {
            gdamp: 3,
            tlamp: 3,
            ncamp: 0,
            ampflag: false,
        });
        let rec_loh_clean = format_paired_vcf_record(&loh_sv, "chr1", &amp_cfg);
        assert_eq!(rec_loh_clean.filter_str(), "PASS");
        assert!(rec_loh_clean
            .as_str()
            .contains(";GDAMP=3;TLAMP=3;NCAMP=0;AMPFLAG=0\tGT:"));

        loh_sv.status = "Deletion".to_string();
        loh_sv.normal_amplicon = Some(AmpliconConcordance {
            gdamp: 1,
            tlamp: 3,
            ncamp: 0,
            ampflag: true,
        });
        let rec_del_biased = format_paired_vcf_record(&loh_sv, "chr1", &amp_cfg);
        assert_eq!(rec_del_biased.filter_str(), "AMPBIAS");
        assert!(rec_del_biased
            .as_str()
            .contains(";GDAMP=1;TLAMP=3;NCAMP=0;AMPFLAG=1\tGT:"));
    }

    #[test]
    fn test_paired_amplicon_normal_concordance_on_impure_likely_loh_and_rescued_germline() {
        use crate::config::AmpliconConcordance;

        let mut amp_cfg = Config::default();
        amp_cfg.compat.paired_somatic_amplicon = true;
        amp_cfg.amplicon = Some("10:0.95".to_string());
        amp_cfg.region = None;

        // 1. Impure-tumor `LikelyLOH` (`end_is_variant2 == true`, `variant1.pos_coverage == 2 > 0`,
        //    `tumor_amplicon.gdamp == 0`, `normal_amplicon.gdamp == 2`) uses `normal_amplicon` (`PASS`)
        let mut sub_t = clean_normal();
        sub_t.var_type = "SNV".to_string();
        sub_t.total_pos_cov = 100;
        sub_t.pos_coverage = 2;
        sub_t.fwd = 1;
        sub_t.rev = 1;
        sub_t.ref_fwd_cov = 49;
        sub_t.ref_rev_cov = 49;
        sub_t.frequency = 0.02;
        let mut likely_loh_sv = somatic_sv(sub_t.clone(), Some(clean_normal()), "LikelyLOH");
        likely_loh_sv.end_is_variant2 = true;
        likely_loh_sv.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 0,
            tlamp: 2,
            ncamp: 0,
            ampflag: false,
        });
        likely_loh_sv.normal_amplicon = Some(AmpliconConcordance {
            gdamp: 2,
            tlamp: 2,
            ncamp: 0,
            ampflag: false,
        });
        let rec_likely_loh = format_paired_vcf_record(&likely_loh_sv, "chr1", &amp_cfg);
        assert_eq!(rec_likely_loh.filter_str(), "PASS");
        assert!(rec_likely_loh
            .as_str()
            .contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=0\tGT:"));

        // 2. Normal-rescued `Germline` (`end_is_variant2 == true`, `tumor.gdamp == 0`, `normal.gdamp == 2`)
        let mut rescued_germ_sv = somatic_sv(sub_t.clone(), Some(clean_normal()), "Germline");
        rescued_germ_sv.end_is_variant2 = true;
        rescued_germ_sv.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 0,
            tlamp: 2,
            ncamp: 0,
            ampflag: false,
        });
        rescued_germ_sv.normal_amplicon = Some(AmpliconConcordance {
            gdamp: 2,
            tlamp: 2,
            ncamp: 0,
            ampflag: false,
        });
        let rec_rescued_germ = format_paired_vcf_record(&rescued_germ_sv, "chr1", &amp_cfg);
        assert_eq!(rec_rescued_germ.filter_str(), "PASS");
        assert!(rec_rescued_germ
            .as_str()
            .contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=0\tGT:"));

        // 3. When `tumor_amplicon` has `gdamp > 0`, `tumor_amplicon` is still selected
        let mut tumor_backed_sv = rescued_germ_sv;
        tumor_backed_sv.tumor_amplicon = Some(AmpliconConcordance {
            gdamp: 1,
            tlamp: 2,
            ncamp: 0,
            ampflag: false,
        });
        let rec_tumor_backed = format_paired_vcf_record(&tumor_backed_sv, "chr1", &amp_cfg);
        assert_eq!(rec_tumor_backed.filter_str(), "AMPBIAS");
        assert!(rec_tumor_backed
            .as_str()
            .contains(";GDAMP=1;TLAMP=2;NCAMP=0;AMPFLAG=0\tGT:"));
    }

    #[test]
    fn test_single_sample_amplicon_symbolic_sv_emits_svtype_and_signed_svlen_under_compat_off() {
        use crate::regions::Region;
        use crate::types::Pos1;

        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(100),
            end: Pos1(500),
            gene: "GENE1".to_string(),
            amplicon: None,
        };
        let off_cfg = Config {
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };
        let vj_cfg = Config::default();

        let mut dup_var = clean_normal();
        dup_var.start_pos = 149;
        dup_var.end_pos = 249;
        dup_var.ref_allele = "C".to_string();
        dup_var.var_allele = "<DUP>".to_string();
        dup_var.var_type = "DUP".to_string();
        dup_var.genotype = Some("C/+100".to_string());

        let dup_amp_off = format_vcf_record(
            &dup_var,
            &region,
            &off_cfg,
            &[],
            1.0,
            "1.0",
            Some((2, 2, 0, false)),
        );
        assert!(
            dup_amp_off.contains(";END=249;")
                && dup_amp_off.contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=0;SVTYPE=DUP;SVLEN=100\tGT:"),
            "single-sample amplicon <DUP> under COMPAT_OFF must emit END, GDAMP..AMPFLAG, SVTYPE=DUP, SVLEN=100: {dup_amp_off}"
        );
        assert!(!dup_amp_off.contains(";SPLITREAD=") && !dup_amp_off.contains(";SPANPAIR="));

        let mut del_var = dup_var.clone();
        del_var.end_pos = 349;
        del_var.ref_allele = "G".to_string();
        del_var.var_allele = "<DEL>".to_string();
        del_var.var_type = "DEL".to_string();
        del_var.genotype = Some("G/-200".to_string());

        let del_amp_off = format_vcf_record(
            &del_var,
            &region,
            &off_cfg,
            &[],
            1.0,
            "1.0",
            Some((2, 2, 0, false)),
        );
        assert!(
            del_amp_off.contains(";END=349;")
                && del_amp_off.contains(";GDAMP=2;TLAMP=2;NCAMP=0;AMPFLAG=0;SVTYPE=DEL;SVLEN=-200\tGT:"),
            "single-sample amplicon <DEL> under COMPAT_OFF must emit negative SVLEN=-200: {del_amp_off}"
        );

        let dup_amp_vj = format_vcf_record(
            &dup_var,
            &region,
            &vj_cfg,
            &[],
            1.0,
            "1.0",
            Some((2, 2, 0, false)),
        );
        assert!(
            !dup_amp_vj.contains(";SVTYPE=") && !dup_amp_vj.contains(";SVLEN="),
            "default COMPAT_VARDICTJAVA_1_8_3 amplicon VCF must omit SVTYPE/SVLEN: {dup_amp_vj}"
        );
    }

    #[test]
    fn test_wave5_switch23_nonnegative_vcf_qual_single_and_paired() {
        // Switch 23 (`bcbio/bcbio-nextgen#1704`): negative subtracted `mean_quality`
        // (or hostile `.var` / fuzz inputs) must clamp `q.max(0.0)` and `QUAL >= 0`
        // under `nonnegative_subtracted_means` while keeping default parity unchanged.
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(500),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let vj_cfg = Config::default();
        let mut s23_cfg = Config::default();
        s23_cfg.compat.nonnegative_subtracted_means = true;

        let mut neg_var = amplicon_passing_variant();
        neg_var.pos_coverage = 8; // log2(8) = 3
        neg_var.mean_quality = -12.4;

        let rec_vj = format_vcf_record(&neg_var, &region, &vj_cfg, &[], 1.0, "1.0", None);
        assert_eq!(rec_vj.split('\t').nth(5), Some("-37"));

        let rec_s23 = format_vcf_record(&neg_var, &region, &s23_cfg, &[], 1.0, "1.0", None);
        assert_eq!(rec_s23.split('\t').nth(5), Some("0"));

        let mut neg_inf_var = neg_var.clone();
        neg_inf_var.mean_quality = f64::NEG_INFINITY;
        let rec_neg_inf = format_vcf_record(&neg_inf_var, &region, &s23_cfg, &[], 1.0, "1.0", None);
        assert_eq!(rec_neg_inf.split('\t').nth(5), Some("0"));

        // Positive rounded quality remains unchanged (`int(2 * 35.5) == 71`).
        let rec_pos = format_vcf_record(&p2_variant(), &region, &s23_cfg, &[], 1.0, "1.0", None);
        assert_eq!(rec_pos.split('\t').nth(5), Some("71"));

        // Paired tumor-dominant (`vd1 > vd2`) and normal-dominant/tie (`vd1 <= vd2`) negative QUAL
        let mut t_dom = clean_normal();
        t_dom.pos_coverage = 8;
        t_dom.mean_quality = -15.0;
        let mut n_sub = clean_normal();
        n_sub.pos_coverage = 2;
        let sv_t_dom = somatic_sv(t_dom, Some(n_sub), "StrongSomatic");
        assert_eq!(
            format_paired_vcf_record(&sv_t_dom, "chr1", &vj_cfg)
                .as_str()
                .split('\t')
                .nth(5),
            Some("-45")
        );
        assert_eq!(
            format_paired_vcf_record(&sv_t_dom, "chr1", &s23_cfg)
                .as_str()
                .split('\t')
                .nth(5),
            Some("0")
        );

        let mut t_sub = clean_normal();
        t_sub.pos_coverage = 4;
        t_sub.mean_quality = 35.0;
        let mut n_tie = clean_normal();
        n_tie.pos_coverage = 4; // vd1 == vd2 picks side 2
        n_tie.mean_quality = -10.5;
        let sv_n_tie = somatic_sv(t_sub, Some(n_tie), "StrongLOH");
        assert_eq!(
            format_paired_vcf_record(&sv_n_tie, "chr1", &vj_cfg)
                .as_str()
                .split('\t')
                .nth(5),
            Some("-21")
        );
        assert_eq!(
            format_paired_vcf_record(&sv_n_tie, "chr1", &s23_cfg)
                .as_str()
                .split('\t')
                .nth(5),
            Some("0")
        );
    }

    #[test]
    fn test_wave5_switch30_strict_vcf_ad_number_r_and_dot_alt_normalization() {
        // Switch 30 (`clintval/vartovcf#101`, `AstraZeneca-NGS/VarDict#75`,
        // `AstraZeneca-NGS/VarDict#76`, `EBIvariation/vcf-validator#99`):
        // single-sample `FORMAT/AD` (`Number=R`) must emit `RD` (`1` value) when `ALT == "."`
        // even if `VD > 0`, and `RD,VD` (`2` values, including `RD,0`) when `ALT != "."`.
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(500),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let vj_cfg = Config::default();
        let mut s30_cfg = Config::default();
        s30_cfg.compat.strict_vcf_ad_number_r = true;

        let sample_ad = |line: &str| -> String {
            line.split('\t')
                .nth(9)
                .unwrap()
                .split(':')
                .nth(3)
                .unwrap()
                .to_string()
        };

        // 1. `ref == alt` (`-p` pileup row -> `ALT == "."`) with `vd = 30 > 0`, `rd = 20`
        let mut ref_row = amplicon_passing_variant();
        ref_row.var_type = String::new();
        ref_row.var_allele = ref_row.ref_allele.clone();
        assert_eq!(
            sample_ad(&format_vcf_record(
                &ref_row,
                &region,
                &vj_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "20,30"
        );
        let rec_ref_s30 = format_vcf_record(&ref_row, &region, &s30_cfg, &[], 1.0, "1.0", None);
        assert_eq!(rec_ref_s30.split('\t').nth(4), Some("."));
        assert_eq!(sample_ad(&rec_ref_s30), "20");

        // 2. Explicit `var_allele == "."` with `vd = 30 > 0`, `frequency = 0.6` (`dot_alt` normalization)
        let mut dot_var = amplicon_passing_variant();
        dot_var.ref_allele = "A".to_string();
        dot_var.var_allele = ".".to_string();
        dot_var.pos_coverage = 30;
        dot_var.frequency = 0.6;
        let rec_dot_vj = format_vcf_record(&dot_var, &region, &vj_cfg, &[], 1.0, "1.0", None);
        assert_eq!(sample_ad(&rec_dot_vj), "20,30");
        assert!(rec_dot_vj.split('\t').nth(9).unwrap().starts_with("1/0:"));

        let rec_dot_s30 = format_vcf_record(&dot_var, &region, &s30_cfg, &[], 1.0, "1.0", None);
        assert_eq!(rec_dot_s30.split('\t').nth(4), Some("."));
        assert_eq!(sample_ad(&rec_dot_s30), "20");
        assert!(
            rec_dot_s30.split('\t').nth(9).unwrap().starts_with("0/0:"),
            "dot-ALT normalization must emit GT=0/0: {rec_dot_s30}"
        );

        // 3. `ALT != "."` with `vd == 0` (`RD,0` instead of bare `RD`)
        let mut zero_vd_snv = amplicon_passing_variant();
        zero_vd_snv.ref_allele = "A".to_string();
        zero_vd_snv.var_allele = "G".to_string();
        zero_vd_snv.pos_coverage = 0;
        zero_vd_snv.fwd = 0;
        zero_vd_snv.rev = 0;
        zero_vd_snv.frequency = 0.0;
        assert_eq!(
            sample_ad(&format_vcf_record(
                &zero_vd_snv,
                &region,
                &vj_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "20"
        );
        let rec_zero_s30 =
            format_vcf_record(&zero_vd_snv, &region, &s30_cfg, &[], 1.0, "1.0", None);
        assert_eq!(rec_zero_s30.split('\t').nth(4), Some("G"));
        assert_eq!(sample_ad(&rec_zero_s30), "20,0");

        // 4. Paired `ALT == "."` vs `ALT != "."` (`vd == 0`) `FORMAT/AD` (index 5 in paired sample field)
        let mut pt_dot = clean_normal();
        pt_dot.ref_allele = "A".to_string();
        pt_dot.var_allele = ".".to_string();
        pt_dot.pos_coverage = 12;
        pt_dot.frequency = 0.65;
        let prec_dot_s30 = format_paired_vcf_record(
            &somatic_sv(pt_dot, Some(clean_normal()), "StrongSomatic"),
            "chr1",
            &s30_cfg,
        );
        let pcols: Vec<&str> = prec_dot_s30.as_str().split('\t').collect();
        assert_eq!(pcols[4], ".");
        let t_parts: Vec<&str> = pcols[9].split(':').collect();
        let n_parts: Vec<&str> = pcols[10].split(':').collect();
        assert_eq!(t_parts[0], "0/0");
        assert_eq!(n_parts[0], "0/0");
        assert_eq!(t_parts[5], "40");
        assert_eq!(n_parts[5], "40");
    }

    #[test]
    fn test_wave5_switch31_omit_nonsv_vcf_end_with_region_mode_omit_end_false() {
        // Switch 31 (`clintval/vartovcf#105`): CLI `-R` sets `omit_end_tag = false` when
        // `-E`/`--no-end` is not passed; `omit_nonsv_vcf_end` must take precedence over
        // `!config.omit_end_tag`, omitting `;END=` on all non-symbolic records while
        // retaining `;END=` on symbolic `<...>` SVs unless `vcf_no_end_explicit` is true.
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(5000),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut vj_region_cfg = Config::default();
        vj_region_cfg.omit_end_tag = false;
        vj_region_cfg.vcf_no_end_explicit = false;

        let mut s31_region_cfg = vj_region_cfg.clone();
        s31_region_cfg.compat.omit_nonsv_vcf_end = true;

        let mut compat_off_region_cfg = vj_region_cfg.clone();
        compat_off_region_cfg.compat = crate::config::COMPAT_OFF;

        // 1. Non-SV SNV, sequence deletion (`end_pos = 103`), `<R,R>`, dot-ALT, and mid-allele `<dup-12>`
        let snv = amplicon_passing_variant();
        let mut seq_del = amplicon_passing_variant();
        seq_del.ref_allele = "ATGC".to_string();
        seq_del.var_allele = "A".to_string();
        seq_del.start_pos = 100;
        seq_del.end_pos = 103;
        seq_del.var_type = "Deletion".to_string();

        let mut rr_var = amplicon_passing_variant();
        rr_var.var_allele = "<R,R>".to_string();

        let mut mid_dup = amplicon_passing_variant();
        mid_dup.var_allele = "ACGT<dup-12>TTAA".to_string();
        mid_dup.end_pos = 112;

        for non_sv in [&snv, &seq_del, &rr_var, &mid_dup] {
            let vj_line = format_vcf_record(non_sv, &region, &vj_region_cfg, &[], 1.0, "1.0", None);
            assert!(
                vj_line.contains(";END="),
                "default VJ with omit_end_tag=false must keep ;END=: {vj_line}"
            );
            for cfg in [&s31_region_cfg, &compat_off_region_cfg] {
                let off_line = format_vcf_record(non_sv, &region, cfg, &[], 1.0, "1.0", None);
                assert!(
                    !off_line.contains(";END="),
                    "omit_nonsv_vcf_end must suppress ;END= even when omit_end_tag=false: {off_line}"
                );
            }
        }

        // 2. Symbolic `<DEL>`, `<DUP>`, `<INV>` (simple and amplicon) retain `;END=` unless `vcf_no_end_explicit`
        let mut sym_del = amplicon_passing_variant();
        sym_del.start_pos = 1000;
        sym_del.end_pos = 1400;
        sym_del.ref_allele = "A".to_string();
        sym_del.var_allele = "<DEL>".to_string();
        sym_del.var_type = "Deletion".to_string();
        sym_del.sv = "5-3-1".to_string();

        for amp in [None, Some((2, 2, 0, false))] {
            let line_keep =
                format_vcf_record(&sym_del, &region, &s31_region_cfg, &[], 1.0, "1.0", amp);
            assert!(
                line_keep.contains(";END=1400;"),
                "symbolic <DEL> must retain ;END=1400; when vcf_no_end_explicit=false: {line_keep}"
            );

            let mut bed_like_s31 = s31_region_cfg.clone();
            bed_like_s31.omit_end_tag = true;
            let line_bed_keep =
                format_vcf_record(&sym_del, &region, &bed_like_s31, &[], 1.0, "1.0", amp);
            assert!(
                line_bed_keep.contains(";END=1400;"),
                "symbolic <DEL> must retain ;END=1400; when omit_end_tag=true and vcf_no_end_explicit=false: {line_bed_keep}"
            );

            let mut explicit_no_end = s31_region_cfg.clone();
            explicit_no_end.omit_end_tag = true;
            explicit_no_end.vcf_no_end_explicit = true;
            let line_no_end =
                format_vcf_record(&sym_del, &region, &explicit_no_end, &[], 1.0, "1.0", amp);
            assert!(
                !line_no_end.contains(";END="),
                "vcf_no_end_explicit=true must suppress ;END= on symbolic <DEL>: {line_no_end}"
            );
        }

        // 3. Paired VCF with `omit_end_tag = false` never emits non-SV `;END=`
        let paired_seq_del = format_paired_vcf_record(
            &somatic_sv(seq_del, Some(clean_normal()), "StrongSomatic"),
            "chr1",
            &compat_off_region_cfg,
        );
        assert!(!paired_seq_del.as_str().contains(";END="));
    }

    #[test]
    fn test_wave5_switch32_canonical_vcf_gt_single_and_paired_somatic_statuses() {
        // Switch 32 (`clintval/vartovcf#99`, `clintval/vartovcf#54`,
        // `AstraZeneca-NGS/VarDictJava#344`, `AstraZeneca-NGS/VarDict#186`):
        // canonicalize unphased `1/0 -> 0/1` and promote concrete `!alt_is_dot` calls
        // with zero `'1'` genotypes and `VD > 0` to `0/1` without promoting matched-normal
        // noise on `LikelySomatic` or tumor wild-type on `StrongLOH`.
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(500),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut vj_cfg = Config::default();
        vj_cfg.af_threshold = 0.02;
        let mut s32_cfg = vj_cfg.clone();
        s32_cfg.compat.canonical_vcf_gt = true;

        let single_gt = |line: &str| -> String {
            line.split('\t')
                .nth(9)
                .unwrap()
                .split(':')
                .next()
                .unwrap()
                .to_string()
        };
        let paired_gts = |rec: &PairedVcfRecord| -> (String, String) {
            let cols: Vec<&str> = rec.as_str().split('\t').collect();
            (
                cols[9].split(':').next().unwrap().to_string(),
                cols[10].split(':').next().unwrap().to_string(),
            )
        };

        // 1. Single-sample: `1/0 -> 0/1`, `1/1 -> 1/1`, sub-threshold `vd > 0` (`0/0 -> 0/1`),
        //    `vd == 0` stays `0/0`, and `ALT == "."` (`ref == alt` or `"."`) with `vd > 0` stays `0/0`.
        let mut het_hi = amplicon_passing_variant();
        het_hi.frequency = 0.65; // 0.5 <= 0.65 <= 0.8
        assert_eq!(
            single_gt(&format_vcf_record(
                &het_hi,
                &region,
                &vj_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "1/0"
        );
        assert_eq!(
            single_gt(&format_vcf_record(
                &het_hi,
                &region,
                &s32_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "0/1"
        );

        let mut hom = amplicon_passing_variant();
        hom.frequency = 0.90;
        assert_eq!(
            single_gt(&format_vcf_record(
                &hom,
                &region,
                &s32_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "1/1"
        );

        let mut low_af = amplicon_passing_variant();
        low_af.pos_coverage = 3;
        low_af.fwd = 2;
        low_af.rev = 1;
        low_af.total_pos_cov = 600;
        low_af.frequency = 0.005; // < 0.02
        assert_eq!(
            single_gt(&format_vcf_record(
                &low_af,
                &region,
                &vj_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "0/0"
        );
        assert_eq!(
            single_gt(&format_vcf_record(
                &low_af,
                &region,
                &s32_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "0/1"
        );
        let mut scratch = String::new();
        let SingleVcfEvent::Record(ev_low) =
            build_single_vcf_event(&mut scratch, &low_af, &region, &s32_cfg, None)
        else {
            panic!("expected SingleVcfEvent::Record");
        };
        assert_eq!(single_gt(ev_low.as_str()), "0/1");

        let mut zero_vd = low_af.clone();
        zero_vd.pos_coverage = 0;
        zero_vd.fwd = 0;
        zero_vd.rev = 0;
        zero_vd.frequency = 0.0;
        assert_eq!(
            single_gt(&format_vcf_record(
                &zero_vd,
                &region,
                &s32_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "0/0"
        );

        let mut pileup_ref = amplicon_passing_variant();
        pileup_ref.var_allele = pileup_ref.ref_allele.clone();
        pileup_ref.pos_coverage = 25;
        assert_eq!(
            single_gt(&format_vcf_record(
                &pileup_ref,
                &region,
                &s32_cfg,
                &[],
                1.0,
                "1.0",
                None
            )),
            "0/0"
        );

        // 2. Paired low-AF `StrongSomatic` (`af1 = 0.008 < 0.02, vd1 = 4, vd2 = 0`):
        //    promotes tumor `0/0 -> 0/1` while keeping normal `0/0`.
        let mut ss_t = clean_normal();
        ss_t.total_pos_cov = 500;
        ss_t.pos_coverage = 4;
        ss_t.fwd = 2;
        ss_t.rev = 2;
        ss_t.frequency = 0.008;
        let mut ss_n = clean_normal();
        ss_n.total_pos_cov = 500;
        ss_n.pos_coverage = 0;
        ss_n.fwd = 0;
        ss_n.rev = 0;
        ss_n.frequency = 0.0;
        let ss_sv = somatic_sv(ss_t, Some(ss_n), "StrongSomatic");
        assert_eq!(
            paired_gts(&format_paired_vcf_record(&ss_sv, "chr1", &vj_cfg)),
            ("0/0".to_string(), "0/0".to_string())
        );
        assert_eq!(
            paired_gts(&format_paired_vcf_record(&ss_sv, "chr1", &s32_cfg)),
            ("0/1".to_string(), "0/0".to_string())
        );

        // 3. Paired `LikelySomatic` with tumor `1/1` (and `1/0 -> 0/1`) and normal `vd2 = 1` (`af2 = 0.005`):
        //    normal `gtm` MUST stay `"0/0"` because tumor already carries `'1'`.
        for (t_af, exp_vj_gt, exp_s32_gt) in [(0.90, "1/1", "1/1"), (0.65, "1/0", "0/1")] {
            let mut ls_t = clean_normal();
            ls_t.total_pos_cov = 100;
            ls_t.pos_coverage = 65;
            ls_t.frequency = t_af;
            let mut ls_n = clean_normal();
            ls_n.total_pos_cov = 200;
            ls_n.pos_coverage = 1;
            ls_n.fwd = 1;
            ls_n.rev = 0;
            ls_n.frequency = 0.005;
            let ls_sv = somatic_sv(ls_t, Some(ls_n), "LikelySomatic");
            assert_eq!(
                paired_gts(&format_paired_vcf_record(&ls_sv, "chr1", &vj_cfg)),
                (exp_vj_gt.to_string(), "0/0".to_string())
            );
            assert_eq!(
                paired_gts(&format_paired_vcf_record(&ls_sv, "chr1", &s32_cfg)),
                (exp_s32_gt.to_string(), "0/0".to_string())
            );
        }

        // 4. Paired `StrongLOH` (`vd1 = 0, af1 = 0.0`, `vd2 = 25, dp2 = 50, af2 = 0.50`):
        //    normal `1/0 -> 0/1` and tumor `gt` MUST stay `"0/0"` (normal already carries `'1'`).
        let mut loh_t = clean_normal();
        loh_t.total_pos_cov = 50;
        loh_t.pos_coverage = 0;
        loh_t.fwd = 0;
        loh_t.rev = 0;
        loh_t.frequency = 0.0;
        let mut loh_n = clean_normal();
        loh_n.total_pos_cov = 50;
        loh_n.pos_coverage = 25;
        loh_n.fwd = 12;
        loh_n.rev = 13;
        loh_n.frequency = 0.50;
        let mut loh_sv = somatic_sv(loh_t.clone(), Some(loh_n), "StrongLOH");
        loh_sv.end_is_variant2 = true;
        assert_eq!(
            paired_gts(&format_paired_vcf_record(&loh_sv, "chr1", &vj_cfg)),
            ("0/0".to_string(), "1/0".to_string())
        );
        assert_eq!(
            paired_gts(&format_paired_vcf_record(&loh_sv, "chr1", &s32_cfg)),
            ("0/0".to_string(), "0/1".to_string())
        );

        // 5. Sub-threshold normal-only carrier (`vd1 = 0, af1 = 0.0`, `vd2 = 3, af2 = 0.0075 < 0.02`):
        //    promotes normal `gtm = 0/1` while keeping tumor `gt = 0/0`.
        let mut sub_n = clean_normal();
        sub_n.total_pos_cov = 400;
        sub_n.pos_coverage = 3;
        sub_n.fwd = 2;
        sub_n.rev = 1;
        sub_n.frequency = 0.0075;
        let sub_n_sv = somatic_sv(loh_t, Some(sub_n), "SampleSpecific");
        assert_eq!(
            paired_gts(&format_paired_vcf_record(&sub_n_sv, "chr1", &s32_cfg)),
            ("0/0".to_string(), "0/1".to_string())
        );
    }

    #[test]
    fn test_lane3_f13_somatic_canonical_gt_rescue_by_status_and_af() {
        let mut vj_cfg = Config::default();
        vj_cfg.vcf_af = Some(crate::config::VcfThreshold::new(0.05));
        let mut s32_cfg = vj_cfg.clone();
        s32_cfg.compat.canonical_vcf_gt = true;

        let paired_gts = |rec: &PairedVcfRecord| -> (String, String) {
            let cols: Vec<&str> = rec.as_str().split('\t').collect();
            (
                cols[9].split(':').next().unwrap().to_string(),
                cols[10].split(':').next().unwrap().to_string(),
            )
        };

        // 1. LikelySomatic with tumor vd1=2, dp1=50 (af1=0.04) and ultra-deep normal vd2=3, dp2=1000 (af2=0.003):
        //    under --vcf-af 0.05 both raw GTs are 0/0; tumor MUST receive 0/1 (never normal!).
        let mut t_som = clean_normal();
        t_som.total_pos_cov = 50;
        t_som.pos_coverage = 2;
        t_som.fwd = 1;
        t_som.rev = 1;
        t_som.frequency = 0.04;
        let mut n_deep = clean_normal();
        n_deep.total_pos_cov = 1000;
        n_deep.pos_coverage = 3;
        n_deep.fwd = 2;
        n_deep.rev = 1;
        n_deep.frequency = 0.003;
        let som_sv = somatic_sv(t_som.clone(), Some(n_deep.clone()), "LikelySomatic");
        assert_eq!(
            paired_gts(&format_paired_vcf_record(&som_sv, "chr1", &vj_cfg)),
            ("0/0".to_string(), "0/0".to_string())
        );
        assert_eq!(
            paired_gts(&format_paired_vcf_record(&som_sv, "chr1", &s32_cfg)),
            ("0/1".to_string(), "0/0".to_string())
        );

        // 2. StrongLOH / LikelyLOH / Deletion with vd1=2, dp1=200 (af1=0.01) and vd2=2, dp2=80 (af2=0.025):
        //    normal MUST receive 0/1 (even though vd1 >= vd2).
        for loh_status in ["StrongLOH", "LikelyLOH", "Deletion"] {
            let mut t_loh = clean_normal();
            t_loh.total_pos_cov = 200;
            t_loh.pos_coverage = 2;
            t_loh.fwd = 1;
            t_loh.rev = 1;
            t_loh.frequency = 0.01;
            let mut n_loh = clean_normal();
            n_loh.total_pos_cov = 80;
            n_loh.pos_coverage = 2;
            n_loh.fwd = 1;
            n_loh.rev = 1;
            n_loh.frequency = 0.025;
            let loh_sv = somatic_sv(t_loh, Some(n_loh), loh_status);
            assert_eq!(
                paired_gts(&format_paired_vcf_record(&loh_sv, "chr1", &s32_cfg)),
                ("0/0".to_string(), "0/1".to_string()),
                "status={loh_status}"
            );
        }

        // 3. Germline and AFDiff with both vd1 > 0 && vd2 > 0 below eff_freq: BOTH samples get 0/1.
        for shared_status in ["Germline", "AFDiff"] {
            let mut t_g = clean_normal();
            t_g.total_pos_cov = 100;
            t_g.pos_coverage = 2;
            t_g.fwd = 1;
            t_g.rev = 1;
            t_g.frequency = 0.02;
            let mut n_g = clean_normal();
            n_g.total_pos_cov = 150;
            n_g.pos_coverage = 3;
            n_g.fwd = 2;
            n_g.rev = 1;
            n_g.frequency = 0.02;
            let g_sv = somatic_sv(t_g, Some(n_g), shared_status);
            assert_eq!(
                paired_gts(&format_paired_vcf_record(&g_sv, "chr1", &s32_cfg)),
                ("0/1".to_string(), "0/1".to_string()),
                "status={shared_status}"
            );
        }

        // 4. Fallback status (e.g. SampleSpecific) with both vd1 > 0 && vd2 > 0 compares af1 >= af2 rather than vd1 >= vd2.
        let fb_tumor = somatic_sv(t_som, Some(n_deep), "SampleSpecific");
        assert_eq!(
            paired_gts(&format_paired_vcf_record(&fb_tumor, "chr1", &s32_cfg)),
            ("0/1".to_string(), "0/0".to_string())
        );
    }

    #[test]
    fn test_lane3_f05_streamer_symbolic_sv_cluster_guard_single_and_paired() {
        let region = Region {
            chr: "chr1".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(2000),
            gene: "TEST".to_string(),
            amplicon: None,
        };
        let mut off_cfg = Config::default();
        off_cfg.compat = crate::config::COMPAT_OFF;
        off_cfg.vcf_cluster_dist = Some(crate::config::VcfThreshold::new(10));

        let mk_snv = |pos: i32, ref_b: &str, alt_b: &str| -> Variant {
            let mut v = amplicon_passing_variant();
            v.start_pos = pos;
            v.end_pos = pos;
            v.ref_allele = ref_b.to_string();
            v.var_allele = alt_b.to_string();
            v.var_type = "SNV".to_string();
            v
        };
        let mk_sym_sv = |pos: i32, end: i32, sym: &str, vtype: &str| -> Variant {
            let mut v = amplicon_passing_variant();
            v.start_pos = pos;
            v.end_pos = end;
            v.ref_allele = "A".to_string();
            v.var_allele = sym.to_string();
            v.var_type = vtype.to_string();
            v.sv = "5-3-1".to_string();
            v
        };

        // 1. SingleRecordStreamer (--compat=off, opt_c = 10):
        //    [PASS SNV @ 100, PASS <DUP> @ 100, PASS SNV @ 105] ->
        //    SNV @ 100 = Cluster10bp, <DUP> @ 100 = PASS (never Cluster10bp!), SNV @ 105 = Cluster10bp.
        let mut scratch = String::new();
        let ev_snv100 = build_single_vcf_event(
            &mut scratch,
            &mk_snv(100, "A", "G"),
            &region,
            &off_cfg,
            None,
        );
        let ev_dup100 = build_single_vcf_event(
            &mut scratch,
            &mk_sym_sv(100, 400, "<DUP>", "Duplication"),
            &region,
            &off_cfg,
            None,
        );
        let ev_snv105 = build_single_vcf_event(
            &mut scratch,
            &mk_snv(105, "C", "T"),
            &region,
            &off_cfg,
            None,
        );

        let mut s_out = Vec::new();
        let mut s_streamer = SingleRecordStreamer::from_config(&off_cfg);
        for ev in [ev_snv100.clone(), ev_dup100.clone(), ev_snv105.clone()] {
            s_streamer
                .push_event(ev, |l| {
                    s_out.push(l.to_string());
                    Ok(())
                })
                .unwrap();
        }
        s_streamer
            .finish(|l| {
                s_out.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(s_out.len(), 3);
        assert_eq!(s_out[0].split('\t').nth(4), Some("G"));
        assert_eq!(s_out[0].split('\t').nth(6), Some("Cluster10bp"));
        assert_eq!(s_out[1].split('\t').nth(4), Some("<DUP>"));
        assert_eq!(s_out[1].split('\t').nth(6), Some("PASS"));
        assert_eq!(s_out[2].split('\t').nth(4), Some("T"));
        assert_eq!(s_out[2].split('\t').nth(6), Some("Cluster10bp"));

        // Under --pass-only, both clustered SNVs (100 & 105) are suppressed while <DUP> @ 100 emits as PASS!
        let mut off_pass_cfg = off_cfg.clone();
        off_pass_cfg.vcf_pass_only = true;
        let mut sp_out = Vec::new();
        let mut sp_streamer = SingleRecordStreamer::from_config(&off_pass_cfg);
        for ev in [
            build_single_vcf_event(
                &mut scratch,
                &mk_snv(95, "A", "G"),
                &region,
                &off_pass_cfg,
                None,
            ),
            build_single_vcf_event(
                &mut scratch,
                &mk_sym_sv(99, 500, "<DEL>", "Deletion"),
                &region,
                &off_pass_cfg,
                None,
            ),
            build_single_vcf_event(
                &mut scratch,
                &mk_snv(100, "C", "T"),
                &region,
                &off_pass_cfg,
                None,
            ),
        ] {
            sp_streamer
                .push_event(ev, |l| {
                    sp_out.push(l.to_string());
                    Ok(())
                })
                .unwrap();
        }
        sp_streamer
            .finish(|l| {
                sp_out.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(
            sp_out.len(),
            1,
            "only <DEL> must survive --pass-only: {sp_out:?}"
        );
        assert_eq!(sp_out[0].split('\t').nth(4), Some("<DEL>"));
        assert_eq!(sp_out[0].split('\t').nth(6), Some("PASS"));

        // Also ensure AmpBiasSnvClusterProbe and SvSplitreadFlush never stamp Cluster10bp onto <INV>
        let mut inv_out = Vec::new();
        let mut inv_streamer = SingleRecordStreamer::from_config(&off_cfg);
        inv_streamer
            .push_event(
                build_single_vcf_event(
                    &mut scratch,
                    &mk_snv(95, "A", "G"),
                    &region,
                    &off_cfg,
                    None,
                ),
                |l| {
                    inv_out.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();
        inv_streamer
            .push_event(
                build_single_vcf_event(
                    &mut scratch,
                    &mk_sym_sv(98, 350, "<INV>", "Inversion"),
                    &region,
                    &off_cfg,
                    None,
                ),
                |l| {
                    inv_out.push(l.to_string());
                    Ok(())
                },
            )
            .unwrap();
        inv_streamer
            .push_event(SingleVcfEvent::AmpBiasSnvClusterProbe { start: 100 }, |l| {
                inv_out.push(l.to_string());
                Ok(())
            })
            .unwrap();
        inv_streamer
            .finish(|l| {
                inv_out.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(inv_out.len(), 2);
        assert_eq!(inv_out[0].split('\t').nth(6), Some("Cluster10bp"));
        assert_eq!(inv_out[1].split('\t').nth(4), Some("<INV>"));
        assert_eq!(inv_out[1].split('\t').nth(6), Some("PASS"));

        // 2. PairedRecordStreamer (--compat=off, opt_c = 10):
        //    Co-anchored <DUP> between two StrongSomatic PASS SNVs (100 and 105) must NOT shield them!
        let mut zero_n = clean_normal();
        zero_n.pos_coverage = 0;
        zero_n.fwd = 0;
        zero_n.rev = 0;
        zero_n.frequency = 0.0;
        let p_snv100 = format_paired_vcf_record(
            &somatic_sv(mk_snv(100, "A", "G"), Some(zero_n.clone()), "StrongSomatic"),
            "chr1",
            &off_cfg,
        );
        let p_dup100 = format_paired_vcf_record(
            &somatic_sv(
                mk_sym_sv(100, 400, "<DUP>", "Duplication"),
                Some(zero_n.clone()),
                "StrongSomatic",
            ),
            "chr1",
            &off_cfg,
        );
        let p_snv105 = format_paired_vcf_record(
            &somatic_sv(mk_snv(105, "C", "T"), Some(zero_n), "StrongSomatic"),
            "chr1",
            &off_cfg,
        );
        let mut p_out = Vec::new();
        let mut p_streamer = PairedRecordStreamer::from_config(&off_cfg);
        for rec in [p_snv100, p_dup100, p_snv105] {
            p_streamer
                .push(rec, |l| -> Result<(), std::convert::Infallible> {
                    p_out.push(l.to_string());
                    Ok(())
                })
                .unwrap();
        }
        p_streamer
            .finish(|l| -> Result<(), std::convert::Infallible> {
                p_out.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(p_out.len(), 3);
        assert_eq!(p_out[0].split('\t').nth(4), Some("G"));
        assert_eq!(p_out[0].split('\t').nth(6), Some("Cluster10bp"));
        assert_eq!(p_out[1].split('\t').nth(4), Some("<DUP>"));
        assert_eq!(p_out[1].split('\t').nth(6), Some("PASS"));
        assert_eq!(p_out[2].split('\t').nth(4), Some("T"));
        assert_eq!(p_out[2].split('\t').nth(6), Some("Cluster10bp"));
    }

    #[test]
    fn test_lane3_s08_vcf_header_stamps_compat_off_on_any_mutated_switch() {
        let contigs = vec![("chr1".to_string(), Some(1000u64))];
        let mut mutated_cfg = Config::default();
        assert_eq!(
            mutated_cfg.compat.target,
            crate::config::CompatTarget::VardictJava183
        );
        mutated_cfg.compat.canonical_vcf_gt = true;

        let mut single_hdr = Vec::new();
        print_vcf_header_with_contigs(&mut single_hdr, &mutated_cfg, &contigs).unwrap();
        let single_str = String::from_utf8(single_hdr).unwrap();
        assert!(
            single_str.contains("##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n"),
            "single VCF header must stamp ##VarDictRustCompat=off when any compat switch differs from COMPAT_VARDICTJAVA_1_8_3:\n{single_str}"
        );

        let mut paired_hdr = Vec::new();
        print_paired_vcf_header_with_contigs(&mut paired_hdr, &mutated_cfg, &contigs).unwrap();
        let paired_str = String::from_utf8(paired_hdr).unwrap();
        assert!(
            paired_str.contains("##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n"),
            "paired VCF header must stamp ##VarDictRustCompat=off when any compat switch differs from COMPAT_VARDICTJAVA_1_8_3:\n{paired_str}"
        );

        for sw_idx in [50usize, 51, 52] {
            let sw_cfg = Config {
                compat: crate::config::CompatProfile::only_switch(sw_idx).unwrap(),
                ..Config::default()
            };
            let mut sw_hdr = Vec::new();
            print_vcf_header_with_contigs(&mut sw_hdr, &sw_cfg, &contigs).unwrap();
            assert!(
                String::from_utf8(sw_hdr)
                    .unwrap()
                    .contains("##source=VarDict_v1.8.2\n##VarDictRustCompat=off\n"),
                "only_switch({sw_idx}) must stamp ##VarDictRustCompat=off"
            );
        }

        for (profile, expected_tag) in [
            (crate::config::COMPAT_V1_1, "v1.1"),
            (crate::config::COMPAT_V1_2, "v1.2"),
            (crate::config::COMPAT_V1_3, "v1.3"),
            (crate::config::COMPAT_OFF, "off"),
        ] {
            let mut cfg = Config {
                compat: profile,
                preset: Some(crate::config::WorkflowPreset::Wgs),
                ..Config::default()
            };
            cfg.reference.clear();
            let mut s_hdr = Vec::new();
            print_vcf_header_with_contigs(&mut s_hdr, &cfg, &contigs).unwrap();
            let s_str = String::from_utf8(s_hdr).unwrap();
            assert!(
                s_str.contains(&format!(
                    "##source=VarDict_v1.8.2\n##VarDictRustCompat={expected_tag}\n##VarDictRustPreset=wgs\n"
                )),
                "single VCF header mismatch for {expected_tag}:\n{s_str}"
            );

            let mut p_hdr = Vec::new();
            print_paired_vcf_header_with_contigs(&mut p_hdr, &cfg, &contigs).unwrap();
            let p_str = String::from_utf8(p_hdr).unwrap();
            assert!(
                p_str.contains(&format!(
                    "##source=VarDict_v1.8.2\n##VarDictRustCompat={expected_tag}\n##VarDictRustPreset=wgs\n"
                )),
                "paired VCF header mismatch for {expected_tag}:\n{p_str}"
            );
        }

        let vj_preset_cfg = Config {
            compat: crate::config::COMPAT_VARDICTJAVA_1_8_3,
            preset: Some(crate::config::WorkflowPreset::Wgs),
            ..Config::default()
        };
        let mut bad_hdr = Vec::new();
        assert!(print_vcf_header(&mut bad_hdr, &vj_preset_cfg, &HashMap::new()).is_err());
    }

    /// Real-data provenance:
    /// - FDA `SEQC2` `FFX_IL_T_24h_1` / `FFX_IL_N_24h_2` 24h FFPE WES (`v120_real_read_tuples.json`
    ///   `modality_14_ffpe_24h_seqc2`):
    ///   1. Deamination artifact `chr12:6983641 G>A` (`DP=123, VD=4, AF=0.0325, ref_f1r2=12,
    ///      ref_f2r1=107, alt_f1r2=4, alt_f2r1=0, SOB=1.0, OBP=0.00020047...`,
    ///      `LSEQ="ACGCAGCCCAGAGGGAGAGA"`, `RSEQ="AAAAAAAAAACAACATACAT"`).
    ///   2. Balanced true somatic `chr12:7081700 C>T` (`DP=52, VD=20, AF=0.3846, ref_f1r2=10,
    ///      ref_f2r1=22, alt_f1r2=8, alt_f2r1=12, SOB=0.2, OBP=0.56051...`,
    ///      `LSEQ="GCTGGGTTTCGCCATGTTGG"`, `RSEQ="CAGGCTGGTCTCGAACTCCT"`).
    /// - ENA `PRJNA412416` `SRR6109255` CRISPR-DS *TP53* `fgumi 0.9.0` duplex consensus locus
    ///   `chr17:7669304 A>T` (`AF=0.0579`, `ref_f1r2=112, ref_f2r1=111`, duplex-balanced `alt=(7,6)`
    ///   vs raw `F1R2`-canonicalized `alt=(13,0)`).
    /// - Git-tracked `NA12889.chrom20.StrSomSamSpec.bam` (`20:43246964 G>T`, `DP=553, VD=2`, unpaired
    ///   `alt_tot=0`) and `T7-75_S10_chr10_DEL.bam` (`10:11291565 A>A` `-p` `ALT == "."`).
    #[test]
    fn v120_orientation_bias_ffpe_duplex_unpaired_and_pileup_vcf_contract() {
        let contigs = vec![
            ("chr12".to_string(), Some(133_275_309u64)),
            ("chr17".to_string(), Some(83_257_441u64)),
            ("20".to_string(), Some(64_444_167u64)),
            ("10".to_string(), Some(130_694_993u64)),
        ];
        let cfg_ob = Config {
            sample: "FFX_IL_T_24h_1|FFX_IL_N_24h_2".to_string(),
            freq: 0.01,
            af_threshold: 0.01,
            compat: crate::config::COMPAT_OFF,
            orientation_bias: Some(crate::config::OrientationBiasConfig::default()),
            ..Config::default()
        };

        // 1. Headers: exact 5 lines when `orientation_bias == Some(default)`, zero `##VarDictRustUmi`, absent when `None`
        let mut single_hdr = Vec::new();
        print_vcf_header_with_contigs(&mut single_hdr, &cfg_ob, &contigs).unwrap();
        let single_hdr_s = String::from_utf8(single_hdr).unwrap();
        let mut paired_hdr = Vec::new();
        print_paired_vcf_header_with_contigs(&mut paired_hdr, &cfg_ob, &contigs).unwrap();
        let paired_hdr_s = String::from_utf8(paired_hdr).unwrap();
        for hdr in [&single_hdr_s, &paired_hdr_s] {
            assert!(hdr.contains(r#"##INFO=<ID=OBP,Number=1,Type=Float,Description="Fisher's exact test p-value for F1R2/F2R1 read-pair orientation bias">"#));
            assert!(hdr.contains(r#"##INFO=<ID=SOB,Number=1,Type=Float,Description="Symmetric read-pair orientation bias score |F1R2-F2R1|/(F1R2+F2R1) for ALT allele">"#));
            assert!(hdr.contains(r#"##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="Count of F1R2 (forward R1 / reverse R2) read pairs supporting REF and ALT alleles">"#));
            assert!(hdr.contains(r#"##FORMAT=<ID=F2R1,Number=R,Type=Integer,Description="Count of F2R1 (reverse R1 / forward R2) read pairs supporting REF and ALT alleles">"#));
            assert!(hdr.contains(r#"##FILTER=<ID=OrientationBias,Description="F1R2/F2R1 read-pair orientation artifact (AF < 0.10, SOB >= 0.80, OBP < 0.01)">"#));
            assert!(!hdr.contains("VarDictRustUmi"));
        }
        let mut cfg_default = cfg_ob.clone();
        cfg_default.orientation_bias = None;
        let mut def_hdr = Vec::new();
        print_vcf_header_with_contigs(&mut def_hdr, &cfg_default, &contigs).unwrap();
        let def_hdr_s = String::from_utf8(def_hdr).unwrap();
        assert!(!def_hdr_s.contains("ID=OBP"));
        assert!(!def_hdr_s.contains("ID=SOB"));
        assert!(!def_hdr_s.contains("ID=F1R2"));
        assert!(!def_hdr_s.contains("OrientationBias"));

        // 2. SEQC2 FFPE C>T (G>A) artifact at chr12:6983641 vs balanced somatic at chr12:7081700
        let reg_chr12 = Region {
            chr: "chr12".to_string(),
            start: crate::types::Pos1(6_983_500),
            end: crate::types::Pos1(7_081_800),
            gene: "SEQC2".to_string(),
            amplicon: None,
        };
        let mut ffpe_art = Variant::new();
        ffpe_art.description = "A".to_string();
        ffpe_art.var_type = "SNV".to_string();
        ffpe_art.start_pos = 6_983_641;
        ffpe_art.end_pos = 6_983_641;
        ffpe_art.ref_allele = "G".to_string();
        ffpe_art.var_allele = "A".to_string();
        ffpe_art.total_pos_cov = 123;
        ffpe_art.pos_coverage = 4;
        ffpe_art.hicnt = 4;
        ffpe_art.hicov = 123;
        ffpe_art.fwd = 2;
        ffpe_art.rev = 2;
        ffpe_art.ref_fwd_cov = 60;
        ffpe_art.ref_rev_cov = 59;
        ffpe_art.bias = "2;2".to_string();
        ffpe_art.frequency = 0.0325;
        ffpe_art.hi_freq = 0.0325;
        ffpe_art.mean_position = 28.0;
        ffpe_art.pstd = true;
        ffpe_art.mean_quality = 38.0;
        ffpe_art.qstd = true;
        ffpe_art.mean_mapping_quality = 60.0;
        ffpe_art.hq_lq_ratio = 8.0;
        ffpe_art.nm = 1.0;
        ffpe_art.left_seq = "ACGCAGCCCAGAGGGAGAGA".to_string();
        ffpe_art.right_seq = "AAAAAAAAAACAACATACAT".to_string();
        ffpe_art.ref_f1r2 = 12;
        ffpe_art.ref_f2r1 = 107;
        ffpe_art.f1r2 = 4;
        ffpe_art.f2r1 = 0;

        let mut cfg_single = cfg_ob.clone();
        cfg_single.sample = "FFX_IL_T_24h_1".to_string();
        let mut scratch = String::new();
        let ev_ffpe =
            build_single_vcf_event(&mut scratch, &ffpe_art, &reg_chr12, &cfg_single, None);
        let SingleVcfEvent::Record(rec_ffpe) = ev_ffpe else {
            panic!("expected Record for FFPE artifact");
        };
        assert_eq!(rec_ffpe.filter_str(), "OrientationBias");
        assert!(!rec_ffpe.pre_cluster_empty());
        assert!(rec_ffpe.as_str().contains(";OBP=0.0002;SOB=1\t"));
        assert!(rec_ffpe
            .as_str()
            .contains("\tGT:DP:VD:AD:AF:RD:ALD:F1R2:F2R1\t"));
        assert!(rec_ffpe.as_str().ends_with(":12,4:107,0"));

        // Under `--pass-only`, FFPE artifact is skipped (`SingleVcfEvent::Skip`)
        let mut cfg_single_pass = cfg_single.clone();
        cfg_single_pass.vcf_pass_only = true;
        assert_eq!(
            build_single_vcf_event(&mut scratch, &ffpe_art, &reg_chr12, &cfg_single_pass, None),
            SingleVcfEvent::Skip
        );

        // Paired somatic: triggers `OrientationBias` even when normal `VD == 0` AND even when `normal_clean == true`!
        let mut norm_wt = Variant::new();
        norm_wt.start_pos = 6_983_641;
        norm_wt.end_pos = 6_983_641;
        norm_wt.ref_allele = "G".to_string();
        norm_wt.var_allele = "G".to_string();
        norm_wt.total_pos_cov = 95;
        norm_wt.pos_coverage = 0;
        norm_wt.ref_fwd_cov = 48;
        norm_wt.ref_rev_cov = 47;
        norm_wt.ref_f1r2 = 45;
        norm_wt.ref_f2r1 = 50;
        let sv_ffpe_vd0 = crate::postprocess::somatic::SomaticVariant {
            variant1: ffpe_art.clone(),
            variant2: Some(norm_wt),
            status: "StrongSomatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let prec_vd0 = format_paired_vcf_record(&sv_ffpe_vd0, "chr12", &cfg_ob);
        assert_eq!(prec_vd0.filter_str(), "OrientationBias");
        assert!(prec_vd0.as_str().contains(";OBP=0.0002;SOB=1\t"));
        assert!(prec_vd0.as_str().contains(":F1R2:F2R1\t"));
        assert!(prec_vd0.as_str().contains(":12,4:107,0\t"));
        assert!(prec_vd0.as_str().ends_with(":45,0:50,0"));
        assert!(
            finish_paired_records_with_pass_only(vec![prec_vd0], 0, true).is_empty(),
            "--pass-only must drop paired OrientationBias record"
        );

        // Paired somatic with `normal_clean == true` (`--vcf-min-vd 0 -f 0`) and `LikelySomatic`:
        // `OrientationBias` is evaluated OUTSIDE `if !normal_clean`, so it MUST NOT be rescued to PASS!
        let mut cfg_ob_clean_norm = cfg_ob.clone();
        cfg_ob_clean_norm.af_threshold = 0.0;
        cfg_ob_clean_norm.vcf_min_vd = Some(crate::config::VcfThreshold::new(0));
        cfg_ob_clean_norm.vcf_min_depth = Some(crate::config::VcfThreshold::new(0));
        let mut clean_n = ffpe_art.clone();
        clean_n.pos_coverage = 0;
        clean_n.frequency = 0.0;
        clean_n.f1r2 = 0;
        clean_n.f2r1 = 0;
        let sv_ffpe_clean_n = crate::postprocess::somatic::SomaticVariant {
            variant1: ffpe_art.clone(),
            variant2: Some(clean_n),
            status: "LikelySomatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let prec_clean_n = format_paired_vcf_record(&sv_ffpe_clean_n, "chr12", &cfg_ob_clean_norm);
        assert_eq!(
            prec_clean_n.filter_str(),
            "OrientationBias",
            "normal_clean rescue must NOT clear OrientationBias on Somatic status"
        );

        // Paired somatic missing-sample `None` fallback (`ZERO_VARIANT`) emits `:0,0:0,0`
        let sv_missing_n = crate::postprocess::somatic::SomaticVariant {
            variant1: ffpe_art.clone(),
            variant2: None,
            status: "SampleSpecific".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let prec_missing_n = format_paired_vcf_record(&sv_missing_n, "chr12", &cfg_ob);
        assert!(prec_missing_n.as_str().ends_with(":0,0:0,0"));

        // Balanced somatic locus chr12:7081700 C>T -> PASS (`SOB=0.2, OBP=0.56051`)
        let mut bal_som = ffpe_art.clone();
        bal_som.description = "T".to_string();
        bal_som.start_pos = 7_081_700;
        bal_som.end_pos = 7_081_700;
        bal_som.ref_allele = "C".to_string();
        bal_som.var_allele = "T".to_string();
        bal_som.total_pos_cov = 52;
        bal_som.pos_coverage = 20;
        bal_som.hicnt = 20;
        bal_som.hicov = 52;
        bal_som.fwd = 8;
        bal_som.rev = 12;
        bal_som.ref_fwd_cov = 10;
        bal_som.ref_rev_cov = 22;
        bal_som.frequency = 0.3846;
        bal_som.hi_freq = 0.3846;
        bal_som.left_seq = "GCTGGGTTTCGCCATGTTGG".to_string();
        bal_som.right_seq = "CAGGCTGGTCTCGAACTCCT".to_string();
        bal_som.ref_f1r2 = 10;
        bal_som.ref_f2r1 = 22;
        bal_som.f1r2 = 8;
        bal_som.f2r1 = 12;
        let sv_bal = crate::postprocess::somatic::SomaticVariant {
            variant1: bal_som,
            variant2: None,
            status: "StrongSomatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let prec_bal = format_paired_vcf_record(&sv_bal, "chr12", &cfg_ob);
        assert_eq!(prec_bal.filter_str(), "PASS");
        assert!(prec_bal.as_str().contains(";OBP=0.56051;SOB=0.2\t"));

        // 3. SRR6109255 chr17:7669304 A>T (`AF=0.0579`): duplex-balanced `(7, 6)` -> PASS vs raw `F1R2` `(13, 0)` -> OrientationBias
        let reg_chr17 = Region {
            chr: "chr17".to_string(),
            start: crate::types::Pos1(7_669_244),
            end: crate::types::Pos1(7_669_844),
            gene: "TP53".to_string(),
            amplicon: None,
        };
        let mut srr_dup = ffpe_art.clone();
        srr_dup.description = "T".to_string();
        srr_dup.start_pos = 7_669_304;
        srr_dup.end_pos = 7_669_304;
        srr_dup.ref_allele = "A".to_string();
        srr_dup.var_allele = "T".to_string();
        srr_dup.total_pos_cov = 236;
        srr_dup.pos_coverage = 13;
        srr_dup.hicnt = 13;
        srr_dup.hicov = 236;
        srr_dup.fwd = 13;
        srr_dup.rev = 0;
        srr_dup.ref_fwd_cov = 223;
        srr_dup.ref_rev_cov = 0;
        srr_dup.bias = "0;0".to_string();
        srr_dup.frequency = 0.0579;
        srr_dup.hi_freq = 0.0579;
        srr_dup.left_seq = "GAAGTGGGCCCCTACCTAGA".to_string();
        srr_dup.right_seq = "ATGTGGCTGATTGTAAACTA".to_string();
        srr_dup.ref_f1r2 = 112;
        srr_dup.ref_f2r1 = 111;
        srr_dup.f1r2 = 7;
        srr_dup.f2r1 = 6;
        let SingleVcfEvent::Record(rec_dup_bal) =
            build_single_vcf_event(&mut scratch, &srr_dup, &reg_chr17, &cfg_single, None)
        else {
            panic!("expected Record for SRR6109255 duplex");
        };
        assert_eq!(rec_dup_bal.filter_str(), "PASS");
        assert!(rec_dup_bal.as_str().contains(";OBP=1;SOB=0.0769\t"));

        let mut srr_raw_f1r2 = srr_dup.clone();
        srr_raw_f1r2.f1r2 = 13;
        srr_raw_f1r2.f2r1 = 0;
        let SingleVcfEvent::Record(rec_dup_unbal) =
            build_single_vcf_event(&mut scratch, &srr_raw_f1r2, &reg_chr17, &cfg_single, None)
        else {
            panic!("expected Record for un-balanced F1R2");
        };
        assert_eq!(rec_dup_unbal.filter_str(), "OrientationBias");
        assert!(
            rec_dup_unbal.as_str().contains(";OBP=0.00023;SOB=1\t"),
            "expected two-sided hypergeometric OBP=0.00023, got: {}",
            rec_dup_unbal.as_str()
        );

        // Rounding boundary agreement: `AF = 0.09996` rounds at 4dp to `0.1`, so `INFO/AF=0.1`
        // and `FILTER=PASS` agree without boundary contradiction (`af_r < 0.10` is false).
        let mut srr_af_bound = srr_raw_f1r2;
        srr_af_bound.frequency = 0.09996;
        let SingleVcfEvent::Record(rec_af_bound) =
            build_single_vcf_event(&mut scratch, &srr_af_bound, &reg_chr17, &cfg_single, None)
        else {
            panic!("expected Record at AF=0.09996 boundary");
        };
        assert_eq!(rec_af_bound.filter_str(), "PASS");
        assert!(rec_af_bound.as_str().contains(";AF=0.1;"));

        // 4. Unpaired NA12889 (`alt_tot == 0 -> SOB=0, OBP=1`) & `-p` `ALT == "."` `T7-75` single-value `F1R2`/`F2R1`
        let reg_chr20 = Region {
            chr: "20".to_string(),
            start: crate::types::Pos1(43_246_927),
            end: crate::types::Pos1(43_280_248),
            gene: "testbed".to_string(),
            amplicon: None,
        };
        let mut na12889_unpaired = ffpe_art.clone();
        na12889_unpaired.description = "T".to_string();
        na12889_unpaired.start_pos = 43_246_964;
        na12889_unpaired.end_pos = 43_246_964;
        na12889_unpaired.ref_allele = "G".to_string();
        na12889_unpaired.var_allele = "T".to_string();
        na12889_unpaired.total_pos_cov = 553;
        na12889_unpaired.pos_coverage = 2;
        na12889_unpaired.hicnt = 2;
        na12889_unpaired.hicov = 553;
        na12889_unpaired.ref_fwd_cov = 194;
        na12889_unpaired.ref_rev_cov = 352;
        na12889_unpaired.fwd = 1;
        na12889_unpaired.rev = 1;
        na12889_unpaired.frequency = 0.0200;
        na12889_unpaired.hi_freq = 0.0200;
        na12889_unpaired.left_seq = "GCGCCCCAGACAAGGAAGCT".to_string();
        na12889_unpaired.right_seq = "GCAACCAGCCCCAGAGCAGC".to_string();
        na12889_unpaired.ref_f1r2 = 0;
        na12889_unpaired.ref_f2r1 = 0;
        na12889_unpaired.f1r2 = 0;
        na12889_unpaired.f2r1 = 0;
        let SingleVcfEvent::Record(rec_unpaired) = build_single_vcf_event(
            &mut scratch,
            &na12889_unpaired,
            &reg_chr20,
            &cfg_single,
            None,
        ) else {
            panic!("expected Record for unpaired NA12889");
        };
        assert_eq!(rec_unpaired.filter_str(), "PASS");
        assert!(rec_unpaired.as_str().contains(";OBP=1;SOB=0\t"));
        assert!(rec_unpaired.as_str().ends_with(":0,0:0,0"));

        // `-p` `ALT == "."` on T7-75_S10_chr10_DEL.bam (`10:11291565 A>A`): single-value `F1R2`/`F2R1` matching `AD`!
        let reg_chr10 = Region {
            chr: "10".to_string(),
            start: crate::types::Pos1(11_291_401),
            end: crate::types::Pos1(11_295_220),
            gene: "testbed".to_string(),
            amplicon: None,
        };
        let mut cfg_pile = cfg_single.clone();
        cfg_pile.pileup = true;
        let mut t7_ref = Variant::new();
        t7_ref.start_pos = 11_291_565;
        t7_ref.end_pos = 11_291_565;
        t7_ref.ref_allele = "A".to_string();
        t7_ref.var_allele = "A".to_string();
        t7_ref.total_pos_cov = 1136;
        t7_ref.pos_coverage = 0;
        t7_ref.ref_fwd_cov = 611;
        t7_ref.ref_rev_cov = 525;
        t7_ref.ref_f1r2 = 580;
        t7_ref.ref_f2r1 = 556;
        t7_ref.f1r2 = 0;
        t7_ref.f2r1 = 0;
        let SingleVcfEvent::Record(rec_pile) =
            build_single_vcf_event(&mut scratch, &t7_ref, &reg_chr10, &cfg_pile, None)
        else {
            panic!("expected Record for -p reference row");
        };
        assert_eq!(rec_pile.as_str().split('\t').nth(4), Some("."));
        assert!(
            rec_pile
                .as_str()
                .ends_with("0/0:1136:0:1136:0:611,525:0,0:580:556"),
            "single -p ALT='.' must emit single-value F1R2 and F2R1 matching AD, got: {}",
            rec_pile.as_str()
        );

        let mut cfg_paired_pile = cfg_ob.clone();
        cfg_paired_pile.pileup = true;
        let sv_pile = crate::postprocess::somatic::SomaticVariant {
            variant1: t7_ref.clone(),
            variant2: Some(t7_ref),
            status: "Germline".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: true,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let prec_pile = format_paired_vcf_record(&sv_pile, "10", &cfg_paired_pile);
        assert_eq!(prec_pile.as_str().split('\t').nth(4), Some("."));
        assert!(
            prec_pile.as_str().ends_with(":580:556"),
            "paired -p ALT='.' must emit single-value F1R2 and F2R1 matching AD, got: {}",
            prec_pile.as_str()
        );

        // 5. `-p` IUPAC-reduced `ref_allele == var_allele` (`R -> A` at `10:11291565`) and explicit `ALT == "."`
        //    with `pos_coverage > 0` and skewed `f1r2/f2r1` must stay neutral (`OBP=1;SOB=0`, `PASS`, never `OrientationBias` / `Skip`).
        let mut cfg_pile_low_f = cfg_pile.clone();
        cfg_pile_low_f.af_threshold = 0.001;
        let mut t7_iupac_eq = ffpe_art.clone();
        t7_iupac_eq.description = "R".to_string();
        t7_iupac_eq.start_pos = 11_291_565;
        t7_iupac_eq.end_pos = 11_291_565;
        t7_iupac_eq.ref_allele = "A".to_string();
        t7_iupac_eq.var_allele = "A".to_string();
        t7_iupac_eq.total_pos_cov = 1136;
        t7_iupac_eq.pos_coverage = 4;
        t7_iupac_eq.hicnt = 4;
        t7_iupac_eq.hicov = 1136;
        t7_iupac_eq.frequency = 0.0035;
        t7_iupac_eq.hi_freq = 0.0035;
        t7_iupac_eq.ref_fwd_cov = 611;
        t7_iupac_eq.ref_rev_cov = 525;
        t7_iupac_eq.ref_f1r2 = 12;
        t7_iupac_eq.ref_f2r1 = 107;
        t7_iupac_eq.f1r2 = 4;
        t7_iupac_eq.f2r1 = 0;

        let SingleVcfEvent::Record(rec_iupac_eq) = build_single_vcf_event(
            &mut scratch,
            &t7_iupac_eq,
            &reg_chr10,
            &cfg_pile_low_f,
            None,
        ) else {
            panic!("expected Record for IUPAC-reduced ref==var -p row");
        };
        assert_eq!(rec_iupac_eq.as_str().split('\t').nth(4), Some("."));
        assert_eq!(
            rec_iupac_eq.filter_str(),
            "PASS",
            "ALT='.' -p row must never stamp OrientationBias"
        );
        assert!(rec_iupac_eq.as_str().contains(";OBP=1;SOB=0\t"));
        assert!(filter_variant(&t7_iupac_eq, &cfg_pile_low_f, 0, None, 1.0, "0").is_empty());

        let mut cfg_pile_pass = cfg_pile_low_f.clone();
        cfg_pile_pass.vcf_pass_only = true;
        let SingleVcfEvent::Record(rec_iupac_pass) =
            build_single_vcf_event(&mut scratch, &t7_iupac_eq, &reg_chr10, &cfg_pile_pass, None)
        else {
            panic!("--pass-only must retain clean ALT='.' -p row without OrientationBias skip");
        };
        assert_eq!(rec_iupac_pass.filter_str(), "PASS");

        let mut explicit_dot = t7_iupac_eq;
        explicit_dot.var_allele = ".".to_string();
        assert!(!orientation_bias_fires(&explicit_dot, &cfg_pile_low_f));
        let dot_ob = evaluate_orientation_bias(&explicit_dot, &cfg_pile_low_f);
        assert_eq!(
            (dot_ob.sob_r, dot_ob.obp_r, dot_ob.fires),
            (0.0, 1.0, false)
        );

        // 6. `--orientation-bias=annotate` (`OrientationBiasConfig::annotate()`):
        //    emits OBP/SOB/F1R2/F2R1 in headers & records, omits ##FILTER=<ID=OrientationBias,...>,
        //    and NEVER stamps OrientationBias in single or paired VCFs!
        let mut cfg_ann = cfg_ob.clone();
        cfg_ann.orientation_bias = Some(crate::config::OrientationBiasConfig::annotate());
        let mut ann_single_hdr = Vec::new();
        print_vcf_header_with_contigs(&mut ann_single_hdr, &cfg_ann, &contigs).unwrap();
        let ann_single_hdr_s = String::from_utf8(ann_single_hdr).unwrap();
        let mut ann_paired_hdr = Vec::new();
        print_paired_vcf_header_with_contigs(&mut ann_paired_hdr, &cfg_ann, &contigs).unwrap();
        let ann_paired_hdr_s = String::from_utf8(ann_paired_hdr).unwrap();
        for hdr in [&ann_single_hdr_s, &ann_paired_hdr_s] {
            assert!(hdr.contains("##INFO=<ID=OBP,"));
            assert!(hdr.contains("##INFO=<ID=SOB,"));
            assert!(hdr.contains("##FORMAT=<ID=F1R2,"));
            assert!(hdr.contains("##FORMAT=<ID=F2R1,"));
            assert!(
                !hdr.contains("##FILTER=<ID=OrientationBias"),
                "annotate mode must omit ##FILTER=<ID=OrientationBias,...>, got:\n{hdr}"
            );
        }
        let mut cfg_ann_single = cfg_ann.clone();
        cfg_ann_single.sample = "FFX_IL_T_24h_1".to_string();
        let SingleVcfEvent::Record(rec_ann_ffpe) =
            build_single_vcf_event(&mut scratch, &ffpe_art, &reg_chr12, &cfg_ann_single, None)
        else {
            panic!("expected Record for FFPE artifact in annotate mode");
        };
        assert_eq!(rec_ann_ffpe.filter_str(), "PASS");
        assert!(rec_ann_ffpe.as_str().contains(";OBP=0.0002;SOB=1\t"));
        assert!(rec_ann_ffpe.as_str().ends_with(":12,4:107,0"));
        let prec_ann = format_paired_vcf_record(&sv_ffpe_vd0, "chr12", &cfg_ann);
        assert_eq!(prec_ann.filter_str(), "PASS");
        assert!(prec_ann.as_str().contains(";OBP=0.0002;SOB=1\t"));

        // 7. Custom thresholds `--orientation-bias=0.20:0.75:0.05` dynamic header & firing boundary:
        let mut cfg_custom = cfg_single.clone();
        cfg_custom.orientation_bias = Some(
            crate::config::parse_orientation_bias_spec("0.20:0.75:0.05")
                .expect("valid custom orientation-bias spec"),
        );
        let mut custom_hdr = Vec::new();
        print_vcf_header_with_contigs(&mut custom_hdr, &cfg_custom, &contigs).unwrap();
        let custom_hdr_s = String::from_utf8(custom_hdr).unwrap();
        assert!(
            custom_hdr_s.contains(r#"##FILTER=<ID=OrientationBias,Description="F1R2/F2R1 read-pair orientation artifact (AF < 0.2, SOB >= 0.75, OBP < 0.05)">"#),
            "unexpected custom header:\n{custom_hdr_s}"
        );
        let mut custom_hit = ffpe_art.clone();
        custom_hit.frequency = 0.15; // >= default 0.10 (PASS under default), < custom 0.20 (fires under custom!)
        custom_hit.hi_freq = 0.15;
        assert_eq!(
            match build_single_vcf_event(&mut scratch, &custom_hit, &reg_chr12, &cfg_single, None) {
                SingleVcfEvent::Record(r) => r.filter_str().to_string(),
                other => panic!("unexpected {other:?}"),
            },
            "PASS"
        );
        assert_eq!(
            match build_single_vcf_event(&mut scratch, &custom_hit, &reg_chr12, &cfg_custom, None) {
                SingleVcfEvent::Record(r) => r.filter_str().to_string(),
                other => panic!("unexpected {other:?}"),
            },
            "OrientationBias"
        );

        let mut cfg_sci = cfg_single.clone();
        cfg_sci.orientation_bias = Some(
            crate::config::parse_orientation_bias_spec("1e-12:0.80:1e-15")
                .expect("scientific orientation-bias spec"),
        );
        let mut sci_hdr = Vec::new();
        print_vcf_header_with_contigs(&mut sci_hdr, &cfg_sci, &contigs).unwrap();
        let sci_hdr_s = String::from_utf8(sci_hdr).unwrap();
        assert!(
            sci_hdr_s.contains("AF < 1e-12, SOB >= 0.80, OBP < 1e-15"),
            "sub-1e-10 non-zero thresholds must preserve scientific notation (never '0'):\n{sci_hdr_s}"
        );
    }

    /// Real-data provenance: NIST GIAB `HG002` `chr20:19263033` `T>TTG` (`MSILEN=2, MSI=20,
    /// HIAF=0.2295, AF=0.2121`) and `Colo829_DUPDiscSV` `chr20:47131663 <DUP>` / realigned indel
    /// (`pstd = true`, synthetic `pstd_sd = 0.0`).
    #[test]
    fn wave8_switch43_longmsi_msint1_and_switch48_continuous_pstd_qstd_with_realigned_sv_guard() {
        let reg = Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(19_263_000),
            end: crate::types::Pos1(19_263_080),
            gene: "HG002".to_string(),
            amplicon: None,
        };

        // 1. Switch 43 LongMSI Clause 1 restriction to msint == 1:
        // HG002 chr20:19263033 T>TTG has msint=2 == len_diff=2, msi=20.0 >= 13.0, hiaf=0.2295 <= 0.275 (> 0.20), af=0.2121 >= 0.20
        let mut hg002_str = p2_variant();
        hg002_str.start_pos = 19_263_033;
        hg002_str.end_pos = 19_263_033;
        hg002_str.ref_allele = "T".to_string();
        hg002_str.var_allele = "TTG".to_string();
        hg002_str.var_type = "Insertion".to_string();
        hg002_str.total_pos_cov = 66;
        hg002_str.pos_coverage = 14;
        hg002_str.hicnt = 14;
        hg002_str.hicov = 61;
        hg002_str.frequency = 0.2121;
        hg002_str.hi_freq = 0.2295;
        hg002_str.msi = 20.0;
        hg002_str.msint = 2;
        hg002_str.left_seq = "TCCATCACCCACTCCAGCCT".to_string();
        hg002_str.right_seq = "TGTGTGTGTGTGTGTGTGTG".to_string();
        hg002_str.pstd = true;
        hg002_str.qstd = true;
        hg002_str.pstd_sd = 10.42;
        hg002_str.qstd_sd = 0.47;

        let mut scratch = String::new();
        let cfg_vj = Config::default();
        assert_eq!(
            filter_variant(&hg002_str, &cfg_vj, 0, None, 1.0, "1.0"),
            vec!["LongMSI"]
        );
        let mut pass_only_vj = cfg_vj.clone();
        pass_only_vj.vcf_pass_only = true;
        assert!(matches!(
            build_single_vcf_event(&mut scratch, &hg002_str, &reg, &pass_only_vj, None),
            SingleVcfEvent::Skip
        ));

        for compat in [
            crate::config::CompatProfile::only_switch(42).unwrap(),
            crate::config::COMPAT_OFF,
        ] {
            let mut cfg = Config {
                compat,
                ..Config::default()
            };
            assert!(
                filter_variant(&hg002_str, &cfg, 0, None, 1.0, "1.0").is_empty(),
                "HG002 chr20:19263033 T>TTG (msint=2, hiaf=0.2295 > 0.20) must PASS under Switch 43"
            );
            cfg.vcf_pass_only = true;
            assert!(matches!(
                build_single_vcf_event(&mut scratch, &hg002_str, &reg, &cfg, None),
                SingleVcfEvent::Record(_)
            ));
        }

        // Monomer homopolymer (msint == 1, msi == 13.0, hiaf == 0.2295, af == 0.28) MUST still fire LongMSI!
        let mut monomer = hg002_str.clone();
        monomer.var_allele = "TT".to_string();
        monomer.msint = 1;
        monomer.msi = 13.0;
        monomer.frequency = 0.28; // > 0.275 so MSI12 doesn't fire, isolating LongMSI Clause 1
        let cfg_off = Config {
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };
        assert_eq!(
            filter_variant(&monomer, &cfg_off, 0, None, 1.0, "1.0"),
            vec!["LongMSI"]
        );

        // 2. Switch 48 Falsification Guard: Realigned SV / indel with `pstd = true, pstd_sd = 0.0`
        // (`af = 0.15 < 0.35`, `vd = 3 < 5`) emits `PSTD=0` while `FILTER` stays `PASS` (NEVER `pSTD`)!
        let mut realigned_sv = p2_variant();
        realigned_sv.start_pos = 47_131_663;
        realigned_sv.end_pos = 47_132_100;
        realigned_sv.ref_allele = "G".to_string();
        realigned_sv.var_allele = "<DUP>".to_string();
        realigned_sv.var_type = "Duplication".to_string();
        realigned_sv.sv = "4-12-1".to_string();
        realigned_sv.total_pos_cov = 20;
        realigned_sv.pos_coverage = 3;
        realigned_sv.hicnt = 3;
        realigned_sv.hicov = 20;
        realigned_sv.frequency = 0.15;
        realigned_sv.hi_freq = 0.15;
        realigned_sv.pstd = true;
        realigned_sv.qstd = true;
        realigned_sv.pstd_sd = 0.0;
        realigned_sv.qstd_sd = 0.0;

        assert!(
            filter_variant(&realigned_sv, &cfg_off, 0, None, 1.0, "1.0").is_empty(),
            "realigned SV with pstd=true, pstd_sd=0.0 must NEVER get FILTER=pSTD"
        );
        let sv_line = format_vcf_record(&realigned_sv, &reg, &cfg_off, &[], 1.0, "1.0", None);
        assert!(sv_line.contains("\tPASS\t"), "{sv_line}");
        assert!(sv_line.contains(";PSTD=0;"), "{sv_line}");
        assert!(sv_line.contains(";QSTD=0;"), "{sv_line}");

        // Genuine single-position artifact (pstd = false, pstd_sd = 0.0, af = 0.15 < 0.35) MUST still fire pSTD!
        let mut true_pstd0 = realigned_sv.clone();
        true_pstd0.var_allele = "A".to_string();
        true_pstd0.var_type = "SNV".to_string();
        true_pstd0.sv.clear();
        true_pstd0.pstd = false;
        assert_eq!(
            filter_variant(&true_pstd0, &cfg_off, 0, None, 1.0, "1.0"),
            vec!["pSTD"]
        );

        // Paired somatic realigned indel (vd1 = 3 < 5, pstd = true, pstd_sd = 0.0) also stays PASS
        let paired_realigned = somatic_sv(realigned_sv, Some(clean_normal()), "StrongSomatic");
        let prec_sv = format_paired_vcf_record(&paired_realigned, "chr20", &cfg_off);
        assert_eq!(prec_sv.filter_str(), "PASS", "{}", prec_sv.as_str());

        // 3. Switch 48 continuous formatting in single INFO & paired FORMAT (R-mode vs --fisher)
        let mut cont_t = hg002_str.clone();
        cont_t.pstd_sd = 14.24;
        cont_t.qstd_sd = 2.04;
        let mut cont_n = clean_normal();
        cont_n.pstd_sd = 9.0;
        cont_n.qstd_sd = 1.56;
        let cont_sv = somatic_sv(cont_t.clone(), Some(cont_n), "Germline");

        for (fisher, want_q_t) in [(false, "2"), (true, "2.")] {
            let mut cfg_sw48 = Config {
                compat: crate::config::CompatProfile::only_switch(47).unwrap(),
                fisher,
                ..Config::default()
            };
            let srec = format_vcf_record(&cont_t, &reg, &cfg_sw48, &[], 1.0, "1.0", None);
            assert!(
                srec.contains(&format!(";PSTD=14.2;QUAL=35.5;QSTD={want_q_t};")),
                "{srec}"
            );
            let prec = format_paired_vcf_record(&cont_sv, "chr20", &cfg_sw48);
            let cols: Vec<&str> = prec.as_str().split('\t').collect();
            assert!(
                cols[9].contains(&format!(":14.2:35.5:{want_q_t}:")),
                "tumor FORMAT: {}",
                cols[9]
            );
            assert!(
                cols[10].contains(":9:35:1.6:"),
                "normal FORMAT: {}",
                cols[10]
            );

            // Without Switch 48, boolean 1/0 is preserved byte-identically
            cfg_sw48.compat = crate::config::CompatProfile::without_switch(47).unwrap();
            let srec_bool = format_vcf_record(&cont_t, &reg, &cfg_sw48, &[], 1.0, "1.0", None);
            assert!(
                srec_bool.contains(";PSTD=1;QUAL=35.5;QSTD=1;"),
                "{srec_bool}"
            );
        }
    }

    /// Real-data provenance:
    /// 1. NIST GIAB `HG008-T` (`GRCh38` `chr3:127561496 C>CA`, `DP=217, VD=2, AF=0.0092, MSI=12.0,
    ///    MSILEN=1, SHIFT3=11, LSEQ=GCGACAGAGTGAGACTCTGT, RSEQ=AAAAAAAAAAAGAAGAAGGA`) & paired
    ///    `HG008-T|N` (`chr2:81146251 GT>G`, `STATUS=StrongSomatic, T: DP=218, VD=2, AF=0.0092`
    ///    vs `N: DP=141, VD=0, AF=0.0, MSI=10.0, MSILEN=1, LSEQ=AAAAAAAAAGAGGGGGGGGG,
    ///    RSEQ=TTTCTTTTCTACTGCATCAT`) `<1%` monomer `8 <= MSI <= 12` 1-bp stutter FPs;
    /// 2. ENA `PRJNA412416` `SRR6109255` (`aD >= 1 && bD >= 1`, `duplex_cnt >= 1`) double-strand
    ///    duplex confirmation immunity;
    /// 3. FDA `SEQC2 HCC1395|HCC1395BL` (`chr22:50461328 GG>C`, `MSI=11.0, MSILEN=1`) `2bp -> 1bp`
    ///    complex substitution immunity (`!starts_with`);
    /// 4. FDA `SEQC2 HCC1395|HCC1395BL` (`chr7:151349026 CT>C` `STATUS=StrongLOH, T: DP=21, VD=0,
    ///    AF=0.0` vs `N: DP=19, VD=3, AF=0.1579, MSI=11.0, MSILEN=1`, `chr7:151291925 CT>C`
    ///    `STATUS=Deletion, MSI=12.0`, and `Germline`) paired LOH / germline preservation.
    #[test]
    fn wave8_switch46_vcf_msi12_monomer_stutter_filter_duplex_complex_and_loh_guards() {
        let reg_c3 = Region {
            chr: "chr3".to_string(),
            start: crate::types::Pos1(127_561_400),
            end: crate::types::Pos1(127_561_600),
            gene: "HG008".to_string(),
            amplicon: None,
        };
        let mut hg008_stutter_single = Variant::new();
        hg008_stutter_single.start_pos = 127_561_496;
        hg008_stutter_single.end_pos = 127_561_496;
        hg008_stutter_single.ref_allele = "C".to_string();
        hg008_stutter_single.var_allele = "CA".to_string();
        hg008_stutter_single.var_type = "Insertion".to_string();
        hg008_stutter_single.total_pos_cov = 217;
        hg008_stutter_single.pos_coverage = 2;
        hg008_stutter_single.ref_fwd_cov = 92;
        hg008_stutter_single.ref_rev_cov = 107;
        hg008_stutter_single.fwd = 1;
        hg008_stutter_single.rev = 1;
        hg008_stutter_single.hicnt = 2;
        hg008_stutter_single.hicov = 190;
        hg008_stutter_single.frequency = 0.0092;
        hg008_stutter_single.hi_freq = 0.0105;
        hg008_stutter_single.hq_lq_ratio = 4.0;
        hg008_stutter_single.mean_position = 29.0;
        hg008_stutter_single.mean_quality = 37.0;
        hg008_stutter_single.mean_mapping_quality = 60.0;
        hg008_stutter_single.nm = 2.7;
        hg008_stutter_single.pstd = true;
        hg008_stutter_single.qstd = false;
        hg008_stutter_single.msi = 12.0;
        hg008_stutter_single.msint = 1;
        hg008_stutter_single.shift3 = 11;
        hg008_stutter_single.bias = "2;2".to_string();
        hg008_stutter_single.left_seq = "GCGACAGAGTGAGACTCTGT".to_string();
        hg008_stutter_single.right_seq = "AAAAAAAAAAAGAAGAAGGA".to_string();
        hg008_stutter_single.duplex_cnt = 0;

        let base_single_cfg = Config {
            freq: 0.005,
            af_threshold: 0.005,
            vcf_af: Some(crate::config::VcfThreshold::new(0.005)),
            vcf_min_vd: Some(crate::config::VcfThreshold::new(2)),
            ..Config::default()
        };
        let thr_vj = ValidThresholds::from_config(&base_single_cfg);

        // 1. Default --compat=vardictjava & without_switch(45): PASS in both collect & has_non_fisher
        for compat in [
            crate::config::COMPAT_VARDICTJAVA_1_8_3,
            crate::config::CompatProfile::without_switch(45).unwrap(),
        ] {
            let mut cfg = base_single_cfg.clone();
            cfg.compat = compat;
            assert!(
                filter_variant(&hg008_stutter_single, &cfg, 0, None, 1.0, "1.16").is_empty(),
                "without Switch 46, <1% MSI=12 monomer stutter stays PASS"
            );
            assert!(!has_non_fisher_valid_filter(
                &hg008_stutter_single,
                &cfg,
                &thr_vj,
                None
            ));
        }

        // 2. Switch 46 (only_switch(45)) & COMPAT_OFF: fires MSI12 symmetrically in both single-sample paths & --pass-only
        for compat in [
            crate::config::CompatProfile::only_switch(45).unwrap(),
            crate::config::COMPAT_OFF,
        ] {
            let mut cfg = base_single_cfg.clone();
            cfg.compat = compat;
            let thr = ValidThresholds::from_config(&cfg);
            assert_eq!(
                filter_variant(&hg008_stutter_single, &cfg, 0, None, 1.0, "1.16"),
                vec!["MSI12"],
                "Switch 46 must stamp MSI12 on <1% monomer 8<=MSI<=12 pure 1-bp stutter indel"
            );
            assert!(
                has_non_fisher_valid_filter(&hg008_stutter_single, &cfg, &thr, None),
                "has_non_fisher_valid_filter must match collect_valid_filters_into under --pass-only"
            );
            let mut cfg_pass = cfg.clone();
            cfg_pass.vcf_pass_only = true;
            let mut scratch = String::new();
            assert!(matches!(
                build_single_vcf_event(
                    &mut scratch,
                    &hg008_stutter_single,
                    &reg_c3,
                    &cfg_pass,
                    None
                ),
                SingleVcfEvent::Skip
            ));

            // Boundary MSI = 8.0 also fires MSI12; MSI = 7.0 stays PASS; AF = 0.0100 stays PASS
            let mut msi8 = hg008_stutter_single.clone();
            msi8.msi = 8.0;
            assert_eq!(
                filter_variant(&msi8, &cfg, 0, None, 1.0, "1.16"),
                vec!["MSI12"]
            );
            assert!(has_non_fisher_valid_filter(&msi8, &cfg, &thr, None));

            let mut msi7 = hg008_stutter_single.clone();
            msi7.msi = 7.0;
            assert!(filter_variant(&msi7, &cfg, 0, None, 1.0, "1.16").is_empty());
            assert!(!has_non_fisher_valid_filter(&msi7, &cfg, &thr, None));

            let mut af_one_pct = hg008_stutter_single.clone();
            af_one_pct.frequency = 0.01;
            assert!(filter_variant(&af_one_pct, &cfg, 0, None, 1.0, "1.16").is_empty());
            assert!(!has_non_fisher_valid_filter(&af_one_pct, &cfg, &thr, None));

            // 3. Double-strand duplex confirmation (`duplex_cnt >= 1`) and active `--hotspot` (`is_hotspot`) are 100% immune
            let mut duplex_confirmed = hg008_stutter_single.clone();
            duplex_confirmed.duplex_cnt = 1;
            assert!(
                filter_variant(&duplex_confirmed, &cfg, 0, None, 1.0, "1.16").is_empty(),
                "duplex_cnt >= 1 must exempt real sub-1% duplex indel from MSI12"
            );
            assert!(!has_non_fisher_valid_filter(
                &duplex_confirmed,
                &cfg,
                &thr,
                None
            ));

            // Issue #198: Simplex hotspot indel (e.g. ASXL1 c.1934dupG, MSI=8.0, duplex_cnt==0, AF<1%)
            // is exempted iff `config.hotspot.is_some() && variant.is_hotspot`.
            let mut hs_simplex = msi8.clone();
            hs_simplex.is_hotspot = true;
            // Without `config.hotspot`, `is_hotspot = true` alone must STILL fire MSI12:
            assert_eq!(
                filter_variant(&hs_simplex, &cfg, 0, None, 1.0, "1.16"),
                vec!["MSI12"],
                "is_hotspot without active config.hotspot must still fire MSI12"
            );
            assert!(has_non_fisher_valid_filter(&hs_simplex, &cfg, &thr, None));

            let mut cfg_hs = cfg.clone();
            cfg_hs.hotspot = Some(crate::hotspot::HotspotConfig::builtin());
            let thr_hs = ValidThresholds::from_config(&cfg_hs);
            assert!(
                filter_variant(&hs_simplex, &cfg_hs, 0, None, 1.0, "1.16").is_empty(),
                "active --hotspot must exempt <1% simplex hotspot indel (MSI=8.0) from MSI12"
            );
            assert!(
                !has_non_fisher_valid_filter(&hs_simplex, &cfg_hs, &thr_hs, None),
                "has_non_fisher_valid_filter must exempt active hotspot under --pass-only"
            );
            let mut cfg_hs_pass = cfg_hs.clone();
            cfg_hs_pass.vcf_pass_only = true;
            scratch.clear();
            assert!(
                matches!(
                    build_single_vcf_event(&mut scratch, &hs_simplex, &reg_c3, &cfg_hs_pass, None),
                    SingleVcfEvent::Record(_)
                ),
                "--pass-only must emit rescued <1% simplex hotspot indel as PASS"
            );
            // Non-hotspot `8 <= MSI <= 12` stutter in the exact same `--hotspot` run STILL fires MSI12:
            assert_eq!(
                filter_variant(&msi8, &cfg_hs, 0, None, 1.0, "1.16"),
                vec!["MSI12"],
                "non-hotspot 8<=MSI<=12 stutter must remain MSI12 even when --hotspot is active"
            );
            assert!(has_non_fisher_valid_filter(&msi8, &cfg_hs, &thr_hs, None));

            // 4. 2bp -> 1bp complex substitution (`GG>C`, len_diff == 1, min == 1, !starts_with) is 100% immune
            let mut complex_gg_c = hg008_stutter_single.clone();
            complex_gg_c.start_pos = 50_461_328;
            complex_gg_c.end_pos = 50_461_329;
            complex_gg_c.ref_allele = "GG".to_string();
            complex_gg_c.var_allele = "C".to_string();
            complex_gg_c.var_type = "Complex".to_string();
            complex_gg_c.msi = 11.0;
            complex_gg_c.msint = 1;
            assert!(
                filter_variant(&complex_gg_c, &cfg, 0, None, 1.0, "1.16").is_empty(),
                "2bp->1bp complex GG>C must never be misclassified as a pure 1-bp monomer stutter indel"
            );
            assert!(!has_non_fisher_valid_filter(
                &complex_gg_c,
                &cfg,
                &thr,
                None
            ));
        }

        // 5. Paired somatic mode: HG008-T|N chr2:81146251 GT>G (`StrongSomatic`, AF=0.0092, MSI=10.0)
        //    fires MSI12 under Switch 46, stays PASS when duplex_cnt >= 1 or complex GG>C, and
        //    100% preserves SEQC2 germline LOH / Deletion indels (`v1.frequency == 0.0`)!
        let mut hg008_som_t = Variant::new();
        hg008_som_t.start_pos = 81_146_251;
        hg008_som_t.end_pos = 81_146_252;
        hg008_som_t.ref_allele = "GT".to_string();
        hg008_som_t.var_allele = "G".to_string();
        hg008_som_t.var_type = "Deletion".to_string();
        hg008_som_t.total_pos_cov = 218;
        hg008_som_t.pos_coverage = 2;
        hg008_som_t.ref_fwd_cov = 101;
        hg008_som_t.ref_rev_cov = 113;
        hg008_som_t.fwd = 2;
        hg008_som_t.rev = 0;
        hg008_som_t.hicnt = 2;
        hg008_som_t.hicov = 163;
        hg008_som_t.frequency = 0.0092;
        hg008_som_t.hi_freq = 0.0123;
        hg008_som_t.hq_lq_ratio = 4.0;
        hg008_som_t.mean_position = 37.0;
        hg008_som_t.mean_quality = 37.0;
        hg008_som_t.mean_mapping_quality = 60.0;
        hg008_som_t.nm = 0.5;
        hg008_som_t.pstd = true;
        hg008_som_t.qstd = true;
        hg008_som_t.msi = 10.0;
        hg008_som_t.msint = 1;
        hg008_som_t.shift3 = 3;
        hg008_som_t.bias = "2;0".to_string();
        hg008_som_t.left_seq = "AAAAAAAAAGAGGGGGGGGG".to_string();
        hg008_som_t.right_seq = "TTTCTTTTCTACTGCATCAT".to_string();

        let mut hg008_som_n = Variant::new();
        hg008_som_n.start_pos = 81_146_251;
        hg008_som_n.end_pos = 81_146_251;
        hg008_som_n.ref_allele = "G".to_string();
        hg008_som_n.var_allele = "G".to_string();
        hg008_som_n.total_pos_cov = 141;
        hg008_som_n.pos_coverage = 0;
        hg008_som_n.ref_fwd_cov = 60;
        hg008_som_n.ref_rev_cov = 78;
        hg008_som_n.bias = "2;0".to_string();

        let paired_cfg_base = Config {
            freq: 0.005,
            af_threshold: 0.005,
            vcf_af: Some(crate::config::VcfThreshold::new(0.005)),
            vcf_min_vd: Some(crate::config::VcfThreshold::new(2)),
            ..Config::default()
        };
        let som_stutter_sv = somatic_sv(
            hg008_som_t.clone(),
            Some(hg008_som_n.clone()),
            "StrongSomatic",
        );
        assert_eq!(
            format_paired_vcf_record(&som_stutter_sv, "chr2", &paired_cfg_base).filter_str(),
            "PASS"
        );

        let mut paired_sw46 = paired_cfg_base.clone();
        paired_sw46.compat = crate::config::CompatProfile::only_switch(45).unwrap();
        assert_eq!(
            format_paired_vcf_record(&som_stutter_sv, "chr2", &paired_sw46).filter_str(),
            "MSI12",
            "paired somatic <1% monomer 8<=MSI<=12 1-bp stutter FP must fire MSI12 under Switch 46"
        );

        // Paired duplex_cnt >= 1 & active `v1.is_hotspot` immunity (Issue #198)
        let mut hg008_som_dup = hg008_som_t.clone();
        hg008_som_dup.duplex_cnt = 2;
        assert_eq!(
            format_paired_vcf_record(
                &somatic_sv(hg008_som_dup, Some(hg008_som_n.clone()), "StrongSomatic"),
                "chr2",
                &paired_sw46
            )
            .filter_str(),
            "PASS"
        );
        let mut hg008_som_hs = hg008_som_t.clone();
        hg008_som_hs.is_hotspot = true;
        assert_eq!(
            format_paired_vcf_record(
                &somatic_sv(
                    hg008_som_hs.clone(),
                    Some(hg008_som_n.clone()),
                    "StrongSomatic"
                ),
                "chr2",
                &paired_sw46
            )
            .filter_str(),
            "MSI12",
            "paired v1.is_hotspot without active config.hotspot must still fire MSI12"
        );
        let mut paired_sw46_hs = paired_sw46.clone();
        paired_sw46_hs.hotspot = Some(crate::hotspot::HotspotConfig::builtin());
        assert_eq!(
            format_paired_vcf_record(
                &somatic_sv(hg008_som_hs, Some(hg008_som_n.clone()), "StrongSomatic"),
                "chr2",
                &paired_sw46_hs
            )
            .filter_str(),
            "PASS",
            "paired v1.is_hotspot with active config.hotspot must exempt <1% simplex hotspot indel from MSI12"
        );
        let mut hg008_som_n_hs_only = hg008_som_n.clone();
        hg008_som_n_hs_only.is_hotspot = true;
        assert_eq!(
            format_paired_vcf_record(
                &somatic_sv(
                    hg008_som_t.clone(),
                    Some(hg008_som_n_hs_only),
                    "StrongSomatic"
                ),
                "chr2",
                &paired_sw46_hs
            )
            .filter_str(),
            "MSI12",
            "paired MSI12 exemption must check tumor v1.is_hotspot, never v2.is_hotspot"
        );

        // Paired 2bp->1bp GG>C complex immunity
        let mut hg008_som_ggc = hg008_som_t.clone();
        hg008_som_ggc.ref_allele = "GG".to_string();
        hg008_som_ggc.var_allele = "C".to_string();
        hg008_som_ggc.var_type = "Complex".to_string();
        assert_eq!(
            format_paired_vcf_record(
                &somatic_sv(hg008_som_ggc, Some(hg008_som_n), "StrongSomatic"),
                "chr2",
                &paired_sw46
            )
            .filter_str(),
            "PASS"
        );

        // Paired LOH / Germline / Deletion preservation (`v1.frequency == 0.0 < 0.01`, `!normal_clean`):
        // SEQC2 HCC1395|BL `chr7:151349026 CT>C` (`T: DP=21, VD=0, AF=0.0` vs `N: DP=19, VD=3, AF=0.1579, MSI=11.0, MSILEN=1`)
        let mut loh_t = Variant::new();
        loh_t.start_pos = 151_349_026;
        loh_t.end_pos = 151_349_027;
        loh_t.ref_allele = "CT".to_string();
        loh_t.var_allele = "C".to_string();
        loh_t.var_type = "Deletion".to_string();
        loh_t.total_pos_cov = 21;
        loh_t.pos_coverage = 0;
        loh_t.ref_fwd_cov = 14;
        loh_t.ref_rev_cov = 7;
        loh_t.frequency = 0.0;
        loh_t.mean_position = 19.9;
        loh_t.mean_quality = 40.8;
        loh_t.mean_mapping_quality = 60.0;
        loh_t.hq_lq_ratio = 42.0;
        loh_t.nm = 0.5;
        loh_t.pstd = true;
        loh_t.qstd = true;
        loh_t.msi = 11.0;
        loh_t.msint = 1;
        loh_t.bias = "2;0".to_string();

        let mut loh_n = Variant::new();
        loh_n.start_pos = 151_349_026;
        loh_n.end_pos = 151_349_027;
        loh_n.ref_allele = "CT".to_string();
        loh_n.var_allele = "C".to_string();
        loh_n.var_type = "Deletion".to_string();
        loh_n.total_pos_cov = 19;
        loh_n.pos_coverage = 2; // <PAIRED_VAR_DEPTH (3) => !normal_clean!
        loh_n.ref_fwd_cov = 9;
        loh_n.ref_rev_cov = 8;
        loh_n.fwd = 1;
        loh_n.rev = 1;
        loh_n.hicnt = 2;
        loh_n.hicov = 19;
        loh_n.frequency = 0.1053;
        loh_n.mean_position = 29.0;
        loh_n.mean_quality = 41.0;
        loh_n.mean_mapping_quality = 60.0;
        loh_n.hq_lq_ratio = 4.0;
        loh_n.pstd = true;
        loh_n.qstd = false;
        loh_n.msi = 11.0;
        loh_n.msint = 1;
        loh_n.bias = "2;2".to_string();

        let mut paired_off = Config {
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };
        for non_somatic_status in ["StrongLOH", "LikelyLOH", "Germline", "Deletion"] {
            let mut sv_loh = somatic_sv(loh_t.clone(), Some(loh_n.clone()), non_somatic_status);
            sv_loh.end_is_variant2 = true;
            let rec_loh = format_paired_vcf_record(&sv_loh, "chr7", &paired_off);
            assert!(
                !rec_loh.filter_str().contains("MSI12"),
                "paired {non_somatic_status} indel with tumor AF=0.0 must NEVER receive MSI12, got FILTER={}",
                rec_loh.filter_str()
            );
        }
        // Also verify under --paired-strict (-M) where clean-normalStrongLOH enters `!normal_clean`
        paired_off.vcf_paired_strict = true;
        loh_n.pos_coverage = 8;
        loh_n.fwd = 4;
        loh_n.rev = 4;
        loh_n.hicnt = 8;
        loh_n.frequency = 8.0 / 19.0;
        let mut sv_strict_loh = somatic_sv(loh_t, Some(loh_n), "StrongLOH");
        sv_strict_loh.end_is_variant2 = true;
        let rec_strict_loh = format_paired_vcf_record(&sv_strict_loh, "chr7", &paired_off);
        assert!(
            !rec_strict_loh.filter_str().contains("MSI12"),
            "--paired-strict StrongLOH indel must NEVER receive MSI12, got FILTER={}",
            rec_strict_loh.filter_str()
        );
    }

    #[test]
    fn pr3_fix6_policy_b_exact_af_boundary_and_permissive_flag_clamping() {
        use crate::hotspot::{parse_hotspot_bytes, HotspotCatalog, HotspotConfig};

        // 1. Exact `AF == 0.0005` (`VD = 1, DP = 2000`, duplex `duplex_cnt = 1`) single-sample
        //    hotspot in `ToVarsBuilder` + `output/vcf.rs` must NOT be dropped!
        let mut hs_cfg_single = Config::from_preset(crate::config::WorkflowPreset::Ctdna);
        hs_cfg_single.hotspot = Some(HotspotConfig::builtin());
        hs_cfg_single.hotspot_catalog = Some(std::sync::Arc::new(HotspotCatalog::Custom(
            parse_hotspot_bytes(b"chr17\t10\tC\tT\n").unwrap(),
        )));

        let ref_bytes = b"AAAAAAAAACAAAAAAAAAAAAAAAAAAAA".to_vec(); // pos 10 (idx 9) == 'C'
        let mut reference = crate::reference::Reference::new();
        reference
            .loaded_regions
            .push(crate::reference::LoadedRegion {
                chr: "chr17".to_string(),
                sequence_start: 1,
                sequence_end: 30,
            });
        reference.region_sequences.push(ref_bytes.clone());
        reference
            .reference_sequences
            .insert("chr17".to_string(), ref_bytes);
        let reg = crate::regions::Region {
            chr: "chr17".to_string(),
            start: crate::types::Pos1(1),
            end: crate::types::Pos1(30),
            gene: "TP53".to_string(),
            amplicon: None,
        };
        let mut chr_lengths = std::collections::HashMap::new();
        chr_lengths.insert("chr17".to_string(), 30usize);

        let mut vd = crate::variations::VariationData::new();
        vd.ref_coverage.insert(10, 2000);
        let mut ref_v = crate::variations::Variation::new();
        ref_v.cnt = 1999;
        ref_v.fwd = 1000;
        ref_v.rev = 999;
        ref_v.hicnt = 1999;
        ref_v.pmean = 1999.0 * 40.0;
        ref_v.qmean = 1999.0 * 38.0;
        ref_v.mqmean = 1999.0 * 60.0;
        ref_v.duplex_cnt = 1999;
        let mut alt_v = crate::variations::Variation::new();
        alt_v.cnt = 1;
        alt_v.fwd = 1;
        alt_v.rev = 0;
        alt_v.hicnt = 1;
        alt_v.pmean = 45.0;
        alt_v.qmean = 38.0;
        alt_v.mqmean = 60.0;
        alt_v.duplex_cnt = 1;
        let vmap = vd
            .non_insertion_variants
            .get_or_put_with(10, crate::variations::VariationMap::new);
        vmap.map.insert("C".to_string(), ref_v);
        vmap.map.insert("T".to_string(), alt_v);

        let aligned =
            crate::tovars::ToVarsBuilder::new(&reference, &reg, &chr_lengths, &hs_cfg_single)
                .build_aligned_variants(&vd);
        let vars_at_10 = aligned.get(&10).expect(
            "exact AF == 0.0005 (VD=1, DP=2000) hotspot site must NOT be dropped by ToVarsBuilder",
        );
        assert!(
            vars_at_10
                .variants
                .iter()
                .any(|v| v.var_allele == "T" && v.is_hotspot),
            "expected hotspot T allele at AF == 0.0005, got {:?}",
            vars_at_10.variants
        );

        // 2. Permissive user `--vcf-af 0.0001 --vcf-min-vd 1 -f 0.0001 -r 1 --hotspot` must NOT
        //    tighten simplex hotspot (`VD = 1, AF = 0.0002, duplex_cnt = 0`) into `v1;f0.0001`!
        let mut perm_cfg = Config::from_preset(crate::config::WorkflowPreset::Ctdna);
        perm_cfg.freq = 0.0001;
        perm_cfg.af_threshold = 0.0001;
        perm_cfg.min_reads = 1;
        perm_cfg.vcf_af = Some(crate::config::VcfThreshold::new(0.0001));
        perm_cfg.vcf_min_vd = Some(crate::config::VcfThreshold::new(1));
        perm_cfg.hotspot = Some(HotspotConfig::builtin());

        let mut simplex_hs = Variant::new();
        simplex_hs.start_pos = 10;
        simplex_hs.end_pos = 10;
        simplex_hs.ref_allele = "C".to_string();
        simplex_hs.var_allele = "T".to_string();
        simplex_hs.var_type = "SNV".to_string();
        simplex_hs.total_pos_cov = 5000;
        simplex_hs.pos_coverage = 1;
        simplex_hs.ref_fwd_cov = 2500;
        simplex_hs.ref_rev_cov = 2499;
        simplex_hs.fwd = 1;
        simplex_hs.rev = 0;
        simplex_hs.hicnt = 1;
        simplex_hs.hicov = 5000;
        simplex_hs.frequency = 0.0002;
        simplex_hs.hi_freq = 0.0002;
        simplex_hs.hq_lq_ratio = 20.0;
        simplex_hs.mean_position = 40.0;
        simplex_hs.mean_quality = 38.0;
        simplex_hs.mean_mapping_quality = 60.0;
        simplex_hs.nm = 1.0;
        simplex_hs.pstd = true;
        simplex_hs.qstd = true;
        simplex_hs.bias = "2;0".to_string();
        simplex_hs.is_hotspot = true;
        simplex_hs.duplex_cnt = 0;

        let thr_perm = ValidThresholds::from_config(&perm_cfg);
        assert!(
            filter_variant(&simplex_hs, &perm_cfg, 0, None, 1.0, "1.0").is_empty(),
            "permissive --vcf-af 0.0001 --vcf-min-vd 1 must PASS simplex hotspot at VD=1, AF=0.0002"
        );
        assert!(
            !has_non_fisher_valid_filter(&simplex_hs, &perm_cfg, &thr_perm, None),
            "has_non_fisher_valid_filter must also clamp to permissive thr.min_vd / thr.freq"
        );

        let mut normal_clean = Variant::new();
        normal_clean.start_pos = 10;
        normal_clean.end_pos = 10;
        normal_clean.ref_allele = "C".to_string();
        normal_clean.var_allele = "C".to_string();
        normal_clean.total_pos_cov = 200;
        normal_clean.ref_fwd_cov = 100;
        normal_clean.ref_rev_cov = 100;
        normal_clean.bias = "2;0".to_string();
        let som_sv = crate::postprocess::somatic::SomaticVariant {
            variant1: simplex_hs,
            variant2: Some(normal_clean),
            status: "LikelySomatic".to_string(),
            sv1: String::new(),
            sv2: String::new(),
            end_is_variant2: false,
            tumor_amplicon: None,
            normal_amplicon: None,
            v2_ref_variant: None,
        };
        let paired_rec = format_paired_vcf_record(&som_sv, "chr17", &perm_cfg);
        assert_eq!(
            paired_rec.filter_str(),
            "PASS",
            "paired VCF formatter must also clamp hotspot thresholds to permissive --vcf-af / --vcf-min-vd, got {}",
            paired_rec.filter_str()
        );
    }

    #[test]
    fn issue_197_long_read_phased_gt_ps_learned_ob_strip_and_paired_hapbias() {
        use crate::config::{
            OrientationBiasConfig, WorkflowPreset, COMPAT_OFF, COMPAT_V1_1, COMPAT_V1_2,
            COMPAT_V1_3, COMPAT_VARDICTJAVA_1_8_3,
        };

        let mut lengths = HashMap::new();
        lengths.insert("chr20".to_string(), 64_444_167);
        let region = Region {
            chr: "chr20".to_string(),
            start: crate::types::Pos1(10_000_000),
            end: crate::types::Pos1(11_000_000),
            gene: "GIAB".to_string(),
            amplicon: None,
        };

        // 1. Header confinement: ##FORMAT=<ID=PS,...> and ##FILTER=<ID=HapBias,...> appear in
        //    single and paired VCF headers strictly when `config.is_long_read_preset()`.
        for non_lr_cfg in [
            Config {
                compat: COMPAT_VARDICTJAVA_1_8_3,
                ..Config::default()
            },
            Config {
                compat: COMPAT_V1_1,
                ..Config::default()
            },
            Config {
                compat: COMPAT_V1_2,
                ..Config::default()
            },
            Config {
                compat: COMPAT_V1_3,
                ..Config::default()
            },
            Config {
                compat: COMPAT_OFF,
                ..Config::default()
            },
            Config::from_preset(WorkflowPreset::Wgs),
            Config::from_preset(WorkflowPreset::Wes),
            Config::from_preset(WorkflowPreset::Amplicon),
            Config::from_preset(WorkflowPreset::Ctdna),
        ] {
            let mut s_hdr = Vec::new();
            print_vcf_header(&mut s_hdr, &non_lr_cfg, &lengths).unwrap();
            let s_txt = String::from_utf8(s_hdr).unwrap();
            assert!(!s_txt.contains("ID=PS,"), "single leaked PS: {s_txt}");
            assert!(
                !s_txt.contains("ID=HapBias,"),
                "single leaked HapBias: {s_txt}"
            );

            let mut p_hdr = Vec::new();
            print_paired_vcf_header(&mut p_hdr, &non_lr_cfg, &lengths).unwrap();
            let p_txt = String::from_utf8(p_hdr).unwrap();
            assert!(!p_txt.contains("ID=PS,"), "paired leaked PS: {p_txt}");
            assert!(
                !p_txt.contains("ID=HapBias,"),
                "paired leaked HapBias: {p_txt}"
            );
        }

        for preset in [WorkflowPreset::Hifi, WorkflowPreset::Ont] {
            let lr_cfg = Config::from_preset(preset);
            let mut s_hdr = Vec::new();
            print_vcf_header(&mut s_hdr, &lr_cfg, &lengths).unwrap();
            let s_txt = String::from_utf8(s_hdr).unwrap();
            assert!(s_txt.contains(PS_FORMAT_HEADER), "single missing PS");
            assert!(
                s_txt.contains(HAP_BIAS_FILTER_HEADER),
                "single missing HapBias"
            );

            let mut p_hdr = Vec::new();
            print_paired_vcf_header(&mut p_hdr, &lr_cfg, &lengths).unwrap();
            let p_txt = String::from_utf8(p_hdr).unwrap();
            assert!(p_txt.contains(PS_FORMAT_HEADER), "paired missing PS");
            assert!(
                p_txt.contains(HAP_BIAS_FILTER_HEADER),
                "paired missing HapBias"
            );
        }

        // 2. Phased GT + PS boundaries across single-sample and paired VCF records:
        let mk_phased_snv =
            |ah1: i32, ah2: i32, rh1: i32, rh2: i32, af: f64, dom_ps: f64, hps: u32| {
                let mut v = amplicon_passing_variant();
                v.start_pos = 10_020_969;
                v.end_pos = 10_020_969;
                v.ref_allele = "C".to_string();
                v.var_allele = "A".to_string();
                v.var_type = "SNV".to_string();
                let vd = (ah1 + ah2).max(1);
                let rd = (rh1 + rh2).max(0);
                v.pos_coverage = vd;
                v.hicnt = vd;
                v.total_pos_cov = vd + rd;
                v.hicov = vd + rd;
                v.fwd = vd / 2;
                v.rev = vd - v.fwd;
                v.ref_fwd_cov = rd / 2;
                v.ref_rev_cov = rd - v.ref_fwd_cov;
                v.frequency = af;
                v.hi_freq = af;
                v.alt_hp1 = ah1;
                v.alt_hp2 = ah2;
                v.ref_hp1 = rh1;
                v.ref_hp2 = rh2;
                v.dom_ps = dom_ps;
                v.hps = hps;
                v
            };

        let hifi_cfg = Config::from_preset(WorkflowPreset::Hifi);

        // 1|0 boundary (`ah1=3, ah2=1, rh2=4`, `phased_dp=8`, `dom_ps=0.85`, `hps=8903002`)
        let v_10 = mk_phased_snv(3, 1, 0, 4, 0.50, 0.85, 8_903_002);
        let rec_10 = format_vcf_record(&v_10, &region, &hifi_cfg, &[], 1.0, "1.0", None);
        assert!(rec_10.contains(";HAP=3,1;HPS=8903002"), "{rec_10}");
        assert!(
            rec_10.contains("\tGT:DP:VD:AD:AF:RD:ALD:PS\t1|0:"),
            "{rec_10}"
        );
        assert!(rec_10.ends_with(":8903002"), "{rec_10}");

        // 0|1 boundary (`ah2=3, ah1=1, rh1=4`, `phased_dp=8`, `dom_ps=0.85`)
        let v_01 = mk_phased_snv(1, 3, 4, 0, 0.85, 0.85, 8_903_002);
        let rec_01 = format_vcf_record(&v_01, &region, &hifi_cfg, &[], 1.0, "1.0", None);
        assert!(
            rec_01.contains("\tGT:DP:VD:AD:AF:RD:ALD:PS\t0|1:") && rec_01.ends_with(":8903002"),
            "AF=0.85 single-haplotype HP=2 call must resolve to 0|1 with PS=8903002, got: {rec_01}"
        );

        // 1|1 boundary (`ah1=4, ah2=4, rh1=2, rh2=2`, `ah >= 2*rh`, `af == 0.55`)
        let v_11 = mk_phased_snv(4, 4, 2, 2, 0.55, 0.90, 8_903_002);
        let rec_11 = format_vcf_record(&v_11, &region, &hifi_cfg, &[], 1.0, "1.0", None);
        assert!(
            rec_11.contains("\tGT:DP:VD:AD:AF:RD:ALD:PS\t1|1:") && rec_11.ends_with(":8903002"),
            "{rec_11}"
        );

        // Unphased fallback guards -> unphased GT + PS=. while preserving INFO/HAP & HPS,
        // including trio-binned `HP:i`-only BAMs (`hps == 0, dom_ps == 1.0`) where the
        // Diploid GT Lock must still rescue diluted `1/1` (`AF = 0.7143`) and lock
        // single-haplotype skewed `0/1` (`AF = 0.8125`) without emitting `|` or numeric `PS`:
        for (lbl, v_unphased, exp_gt) in [
            (
                "dom_ps<0.85",
                mk_phased_snv(5, 0, 0, 5, 0.50, 0.8499, 8_903_002),
                "0/1",
            ),
            ("hps==0", mk_phased_snv(5, 0, 0, 5, 0.50, 0.95, 0), "0/1"),
            (
                "trio_hps0_diluted_hom_0.7143",
                mk_phased_snv(5, 5, 2, 2, 10.0 / 14.0, 1.0, 0),
                "1/1",
            ),
            (
                "trio_hps0_skewed_hp2_0.8125",
                mk_phased_snv(0, 13, 3, 0, 13.0 / 16.0, 1.0, 0),
                "0/1",
            ),
            (
                "trio_hps0_skewed_hp1_0.8125",
                mk_phased_snv(13, 0, 0, 3, 13.0 / 16.0, 1.0, 0),
                "0/1",
            ),
            (
                "phased_dp==7",
                mk_phased_snv(4, 0, 0, 3, 0.5714, 0.95, 8_903_002),
                "0/1",
            ),
            (
                "ambig_het_ah2=2",
                mk_phased_snv(5, 2, 0, 5, 0.5833, 0.95, 8_903_002),
                "0/1",
            ),
            (
                "hom_af<0.55",
                mk_phased_snv(4, 4, 2, 2, 0.5499, 0.95, 8_903_002),
                "0/1",
            ),
        ] {
            let rec_u = format_vcf_record(&v_unphased, &region, &hifi_cfg, &[], 1.0, "1.0", None);
            let scol = rec_u.split('\t').nth(9).unwrap();
            assert!(
                scol.starts_with(&format!("{exp_gt}:")) && scol.ends_with(":."),
                "{lbl}: expected {exp_gt} + PS=., got {rec_u}"
            );
        }

        // Literal `ALT == "."` when `dot_alt_compat == false` must also stay unphased (`PS=.`)
        // and must never fire `HapBias`:
        let mut raw_lr_cfg = hifi_cfg.clone();
        raw_lr_cfg.compat.strict_vcf_ad_number_r = false;
        raw_lr_cfg.compat.omit_nonsv_vcf_end = false;
        raw_lr_cfg.compat.canonical_vcf_gt = false;
        let mut v_lit_dot = v_10.clone();
        v_lit_dot.var_allele = ".".to_string();
        v_lit_dot.var_type = "Insertion".to_string();
        v_lit_dot.alt_hp1 = 4;
        v_lit_dot.alt_hp2 = 0;
        v_lit_dot.ref_hp1 = 0;
        v_lit_dot.ref_hp2 = 4;
        let rec_lit_dot =
            format_vcf_record(&v_lit_dot, &region, &raw_lr_cfg, &[], 1.0, "1.0", None);
        let lit_scol = rec_lit_dot.split('\t').nth(9).unwrap();
        assert!(
            !lit_scol.split(':').next().unwrap().contains('|') && lit_scol.ends_with(":."),
            "literal ALT='.' with dot_alt_compat=false must stay unphased + PS=., got {rec_lit_dot}"
        );
        v_lit_dot.alt_hp1 = 2;
        v_lit_dot.alt_hp2 = 2;
        v_lit_dot.ref_hp1 = 10;
        v_lit_dot.ref_hp2 = 10;
        v_lit_dot.frequency = 4.0 / 24.0;
        v_lit_dot.msi = 6.0;
        let mut lit_scratch = String::new();
        let SingleVcfEvent::Record(lit_srec) =
            build_single_vcf_event(&mut lit_scratch, &v_lit_dot, &region, &raw_lr_cfg, None)
        else {
            panic!("expected SingleVcfEvent::Record");
        };
        assert!(
            !lit_srec.filter_str().split(';').any(|f| f == "HapBias"),
            "literal ALT='.' must never fire HapBias: {}",
            lit_srec.as_str()
        );

        // Custom `--vcf-gt-freq`, symbolic SV `<DEL>`, and `-p` dot-ALT (`ALT="."`) stay unphased with `PS=.`
        let mut custom_gt_cfg = hifi_cfg.clone();
        custom_gt_cfg.vcf_gt_freq = Some(0.15);
        let rec_gtf = format_vcf_record(&v_10, &region, &custom_gt_cfg, &[], 1.0, "1.0", None);
        assert!(rec_gtf.split('\t').nth(9).unwrap().starts_with("0/1:") && rec_gtf.ends_with(":."));

        let mut v_sv = v_10.clone();
        v_sv.var_allele = "<DEL>".to_string();
        v_sv.var_type = "DEL".to_string();
        v_sv.end_pos = v_sv.start_pos + 1_500;
        let rec_sv = format_vcf_record(&v_sv, &region, &hifi_cfg, &[], 1.0, "1.0", None);
        assert!(rec_sv.split('\t').nth(9).unwrap().starts_with("0/1:") && rec_sv.ends_with(":."));

        let mut v_dot = v_10.clone();
        v_dot.var_allele = v_dot.ref_allele.clone();
        v_dot.pos_coverage = 0;
        v_dot.frequency = 0.0;
        let rec_dot = format_vcf_record(&v_dot, &region, &hifi_cfg, &[], 1.0, "1.0", None);
        assert!(rec_dot.split('\t').nth(9).unwrap().starts_with("0/0:") && rec_dot.ends_with(":."));

        // Paired somatic (`v1` phased `1|0:...:8903002`, `v2` `0/0:...:.` even if `v2` has sub-threshold reads)
        // and paired germline (`v1` & `v2` both phased `0|1:...:8903002`):
        let mut paired_lr_cfg = Config::from_preset(WorkflowPreset::Hifi);
        paired_lr_cfg.bam = "tumor.bam|normal.bam".to_string();
        let mut n_sub = mk_phased_snv(3, 0, 15, 15, 0.01, 1.0, 8_903_002);
        n_sub.pos_coverage = 0;
        n_sub.fwd = 0;
        n_sub.rev = 0;
        n_sub.frequency = 0.0;
        let p_som = format_paired_vcf_record(
            &somatic_sv(v_10.clone(), Some(n_sub), "StrongSomatic"),
            "chr20",
            &paired_lr_cfg,
        );
        let p_som_cols: Vec<&str> = p_som.as_str().split('\t').collect();
        assert!(p_som_cols[8].ends_with(":PS"), "{}", p_som.as_str());
        assert!(
            p_som_cols[9].starts_with("1|0:") && p_som_cols[9].ends_with(":8903002"),
            "paired tumor expected 1|0 + PS=8903002: {}",
            p_som.as_str()
        );
        assert!(
            p_som_cols[10].starts_with("0/0:") && p_som_cols[10].ends_with(":."),
            "paired 0/0 normal must never phase to 1|0 and must emit PS=.: {}",
            p_som.as_str()
        );

        let p_germ = format_paired_vcf_record(
            &somatic_sv(v_01.clone(), Some(v_01.clone()), "Germline"),
            "chr20",
            &paired_lr_cfg,
        );
        let p_germ_cols: Vec<&str> = p_germ.as_str().split('\t').collect();
        assert!(p_germ_cols[9].starts_with("0|1:") && p_germ_cols[9].ends_with(":8903002"));
        assert!(p_germ_cols[10].starts_with("0|1:") && p_germ_cols[10].ends_with(":8903002"));

        // Hybrid regression: paired vd1 == 0 must NEVER leak normal v2.plat_stats,
        // and phased sr_hom_lock (1/1) keeps PS without allowing HP downgrade to 1|0.
        let mut hyb_cfg = Config::from_preset(WorkflowPreset::Hifi);
        hyb_cfg.bam = "ilmn=t.bam:hifi=t2.bam|ilmn=n.bam:hifi=n2.bam".to_string();
        let hyb_plan = crate::hybrid::resolve_hybrid_plan(
            &crate::hybrid::parse_tagged_bam_spec("ilmn=t.bam:hifi=t2.bam"),
            &crate::hybrid::parse_tagged_bam_spec("ilmn=n.bam:hifi=n2.bam"),
            &[],
            &[],
            true,
        );
        hyb_cfg.hybrid_plan = Some(std::sync::Arc::new(hyb_plan));
        let mut n_with_ps = v_01.clone();
        let mut n_pc = crate::hybrid::PlatformCounts::default();
        n_pc.vd[crate::hybrid::PlatformTag::Ilmn.idx()] = 8;
        n_pc.dp[crate::hybrid::PlatformTag::Ilmn.idx()] = 20;
        n_pc.site_mq_sum[crate::hybrid::PlatformTag::Ilmn.idx()] = 20 * 60;
        n_with_ps.plat_stats = Some(Box::new(n_pc));
        let mut t_zero = mk_phased_snv(0, 0, 10, 10, 0.0, 0.0, 0);
        t_zero.pos_coverage = 0;
        t_zero.fwd = 0;
        t_zero.rev = 0;
        t_zero.frequency = 0.0;
        t_zero.plat_stats = None;
        let p_leak = format_paired_vcf_record(
            &somatic_sv(t_zero, Some(n_with_ps), "StrongLOH"),
            "chr20",
            &hyb_cfg,
        );
        assert!(
            !p_leak.as_str().contains("PLAT_SUP=") && !p_leak.as_str().contains("PLAT_VAF="),
            "paired vd1==0 must never leak normal v2.plat_stats: {}",
            p_leak.as_str()
        );
        let mut v_hom_lock = mk_phased_snv(4, 0, 0, 4, 0.99, 1.0, 8_903_002);
        let mut hl_pc = crate::hybrid::PlatformCounts::default();
        hl_pc.vd[crate::hybrid::PlatformTag::Ilmn.idx()] = 20;
        hl_pc.dp[crate::hybrid::PlatformTag::Ilmn.idx()] = 20;
        hl_pc.site_mq_sum[crate::hybrid::PlatformTag::Ilmn.idx()] = 20 * 60;
        v_hom_lock.plat_stats = Some(Box::new(hl_pc));
        let (hl_gt, hl_ps) = resolve_long_read_gt_and_ps(&v_hom_lock, "1/1", "A", false, &hyb_cfg);
        assert_eq!(
            (hl_gt, hl_ps),
            ("1|1", Some(8_903_002)),
            "phased sr_hom_lock must emit 1|1 with PS preserved rather than 1|0 or PS=None"
        );

        // 3. `extract_vcf_line_snv_orientation` + `patch_learned_orientation_bias` with `:PS` and `:METH:PS`:
        for with_meth in [false, true] {
            let mut ob_lr_cfg = Config::from_preset(WorkflowPreset::Hifi);
            ob_lr_cfg.orientation_bias = Some(OrientationBiasConfig::learned());
            ob_lr_cfg.methylation = with_meth;
            let mut v_ob = v_10.clone();
            v_ob.ref_f1r2 = 4;
            v_ob.ref_f2r1 = 4;
            v_ob.f1r2 = 4;
            v_ob.f2r1 = 0;
            v_ob.ref_meth_cnt = 4;
            v_ob.ref_meth_sum = 4 * 200;
            v_ob.alt_meth_cnt = 4;
            v_ob.alt_meth_sum = 4 * 100;
            let mut scratch = String::new();
            let SingleVcfEvent::Record(mut srec) =
                build_single_vcf_event(&mut scratch, &v_ob, &region, &ob_lr_cfg, None)
            else {
                panic!("expected SingleVcfEvent::Record");
            };
            let (fs, fe) = srec.filter_offsets();
            assert_eq!(
                extract_vcf_line_snv_orientation(srec.as_str(), fs, fe),
                Some((b'C', b'A', 4, 4, 4, 0)),
                "with_meth={with_meth}: failed to extract F1R2/F2R1 before trailing :PS on {}",
                srec.as_str()
            );
            let mut agg = crate::orientation::SampleOrientationAggregator::new();
            srec.observe_learned_orientation(&mut agg);
            let neutral = crate::orientation::LearnedOrientationPriors::neutral();
            srec.patch_learned_orientation_bias(&neutral, 0.05, true);
            assert!(srec.as_str().contains(";OBP="));

            let mut paired_ob_cfg = ob_lr_cfg.clone();
            paired_ob_cfg.bam = "t.bam|n.bam".to_string();
            let mut prec = format_paired_vcf_record(
                &somatic_sv(v_ob, None, "StrongSomatic"),
                "chr20",
                &paired_ob_cfg,
            );
            let (pfs, pfe) = prec.filter_offsets();
            assert_eq!(
                extract_vcf_line_snv_orientation(prec.as_str(), pfs, pfe),
                Some((b'C', b'A', 4, 4, 4, 0)),
                "paired with_meth={with_meth}: failed to extract F1R2/F2R1 before :PS on {}",
                prec.as_str()
            );
            prec.patch_learned_orientation_bias(&neutral, 0.05, true);
            assert!(prec.as_str().contains(";OBP="));
        }

        // 4. Paired somatic & sub-10% VAF `HapBias`:
        for preset in [WorkflowPreset::Hifi, WorkflowPreset::Ont] {
            let mut low_f_paired = Config::from_preset(preset);
            low_f_paired.bam = "t.bam|n.bam".to_string();
            low_f_paired.freq = 0.02;
            low_f_paired.af_threshold = 0.02;

            let mut t_chim = amplicon_passing_variant();
            t_chim.ref_allele = "T".to_string();
            t_chim.var_allele = "TAC".to_string();
            t_chim.var_type = "Insertion".to_string();
            t_chim.pos_coverage = 4;
            t_chim.hicnt = 4;
            t_chim.total_pos_cov = 24;
            t_chim.hicov = 24;
            t_chim.fwd = 2;
            t_chim.rev = 2;
            t_chim.ref_fwd_cov = 10;
            t_chim.ref_rev_cov = 10;
            t_chim.frequency = 4.0 / 24.0;
            t_chim.hi_freq = t_chim.frequency;
            t_chim.msi = 6.0;
            t_chim.msint = 2;
            t_chim.dom_ps = 0.95;
            t_chim.hps = 8_903_002;
            t_chim.alt_hp1 = 2;
            t_chim.alt_hp2 = 2;
            t_chim.ref_hp1 = 10;
            t_chim.ref_hp2 = 10;

            let mut n_clean_wt = Variant::new();
            n_clean_wt.ref_allele = "T".to_string();
            n_clean_wt.var_allele = "T".to_string();
            n_clean_wt.total_pos_cov = 25;
            n_clean_wt.pos_coverage = 0;
            n_clean_wt.ref_fwd_cov = 12;
            n_clean_wt.ref_rev_cov = 13;

            let rec_hb = format_paired_vcf_record(
                &somatic_sv(t_chim.clone(), Some(n_clean_wt.clone()), "StrongSomatic"),
                "chr20",
                &low_f_paired,
            );
            assert!(
                rec_hb.filter_str().split(';').any(|f| f == "HapBias"),
                "paired somatic {preset:?} with vd2==0 and freq=0.02 must fire HapBias, got {}",
                rec_hb.filter_str()
            );

            // `--pass-only` (`vcf_pass_only = true`) fast-path (single-sample) and
            // `PairedRecordStreamer` (paired) must both drop sub-10% `HapBias` chimeras:
            let mut low_f_single_po = Config::from_preset(preset);
            low_f_single_po.freq = 0.02;
            low_f_single_po.af_threshold = 0.02;
            low_f_single_po.vcf_pass_only = true;
            let mut po_scratch = String::new();
            assert!(
                matches!(
                    build_single_vcf_event(
                        &mut po_scratch,
                        &t_chim,
                        &region,
                        &low_f_single_po,
                        None
                    ),
                    SingleVcfEvent::Skip
                ),
                "single-sample --pass-only at freq=0.02 must skip HapBias chimera ({preset:?})"
            );

            let mut low_f_paired_po = low_f_paired.clone();
            low_f_paired_po.vcf_pass_only = true;
            let mut pstreamer = PairedRecordStreamer::from_config(&low_f_paired_po);
            let mut po_paired_lines = Vec::new();
            pstreamer
                .push(rec_hb, |l| -> Result<(), std::convert::Infallible> {
                    po_paired_lines.push(l.to_string());
                    Ok(())
                })
                .unwrap();
            pstreamer
                .finish(|l| -> Result<(), std::convert::Infallible> {
                    po_paired_lines.push(l.to_string());
                    Ok(())
                })
                .unwrap();
            assert!(
                po_paired_lines.is_empty(),
                "paired --pass-only at freq=0.02 must drop HapBias chimera ({preset:?}), got {po_paired_lines:?}"
            );

            // Split-reconciled `end_is_variant2 == true` (`LikelySomatic`, `vd2 == 0`):
            // paired `HapBias` must read `end_var.msi` so it never contradicts emitted `INFO/MSI`:
            let mut t_low_msi = t_chim.clone();
            t_low_msi.msi = 4.0;
            let mut n_end_hi_msi = n_clean_wt.clone();
            n_end_hi_msi.msi = 6.0;
            n_end_hi_msi.msint = 2;
            let mut sv_end_hi = somatic_sv(t_low_msi, Some(n_end_hi_msi), "LikelySomatic");
            sv_end_hi.end_is_variant2 = true;
            let rec_end_hi = format_paired_vcf_record(&sv_end_hi, "chr20", &low_f_paired);
            assert!(
                rec_end_hi.as_str().contains(";MSI=6.000;")
                    && rec_end_hi.filter_str().split(';').any(|f| f == "HapBias"),
                "paired end_is_variant2 with end_var.msi=6 >= 5 must fire HapBias: {}",
                rec_end_hi.as_str()
            );

            let mut n_end_lo_msi = n_clean_wt.clone();
            n_end_lo_msi.msi = 4.0;
            n_end_lo_msi.msint = 2;
            let mut sv_end_lo = somatic_sv(t_chim.clone(), Some(n_end_lo_msi), "LikelySomatic");
            sv_end_lo.end_is_variant2 = true;
            let rec_end_lo = format_paired_vcf_record(&sv_end_lo, "chr20", &low_f_paired);
            assert!(
                rec_end_lo.as_str().contains(";MSI=4.000;")
                    && !rec_end_lo.filter_str().split(';').any(|f| f == "HapBias"),
                "paired end_is_variant2 with end_var.msi=4 < 5 must NOT fire HapBias: {}",
                rec_end_lo.as_str()
            );

            // Guard: Germline status or vd2 >= 1 does NOT fire paired HapBias
            let rec_germ = format_paired_vcf_record(
                &somatic_sv(t_chim.clone(), Some(n_clean_wt), "Germline"),
                "chr20",
                &low_f_paired,
            );
            assert!(!rec_germ.filter_str().split(';').any(|f| f == "HapBias"));

            let mut n_vd1 = Variant::new();
            n_vd1.ref_allele = "T".to_string();
            n_vd1.var_allele = "TAC".to_string();
            n_vd1.total_pos_cov = 25;
            n_vd1.pos_coverage = 1;
            n_vd1.ref_fwd_cov = 12;
            n_vd1.ref_rev_cov = 12;
            n_vd1.fwd = 1;
            n_vd1.frequency = 0.04;
            let rec_vd1 = format_paired_vcf_record(
                &somatic_sv(t_chim, Some(n_vd1), "LikelySomatic"),
                "chr20",
                &low_f_paired,
            );
            assert!(!rec_vd1.filter_str().split(';').any(|f| f == "HapBias"));
        }
    }

    #[test]
    fn sv_mode_header_metadata_order_and_omission() {
        use crate::config::{SvMode, WorkflowPreset, COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};

        let contigs = vec![("chr1".to_string(), Some(1000))];
        let prior = crate::orientation::LearnedOrientationPriors::neutral();

        let render_headers = |cfg: &Config,
                              with_prior: Option<&crate::orientation::LearnedOrientationPriors>|
         -> (String, String) {
            let mut single = Vec::new();
            print_vcf_header_with_contigs_and_prior(&mut single, cfg, &contigs, with_prior)
                .unwrap();
            let mut paired = Vec::new();
            print_paired_vcf_header_with_contigs_and_prior(&mut paired, cfg, &contigs, with_prior)
                .unwrap();
            (
                String::from_utf8(single).unwrap(),
                String::from_utf8(paired).unwrap(),
            )
        };

        // Legacy & Off never emit ##VarDictRustSv (under either parity or --compat=off).
        for (mode, compat) in [
            (SvMode::Legacy, COMPAT_VARDICTJAVA_1_8_3),
            (SvMode::Off, COMPAT_VARDICTJAVA_1_8_3),
            (SvMode::Legacy, COMPAT_OFF),
            (SvMode::Off, COMPAT_OFF),
        ] {
            let cfg = Config {
                reference: "ref.fa".to_string(),
                sample: "TUMOR|NORMAL".to_string(),
                compat,
                sv_mode: mode,
                ..Config::default()
            };
            let (s_hdr, p_hdr) = render_headers(&cfg, Some(&prior));
            assert!(
                !s_hdr.contains("##VarDictRustSv"),
                "single header must omit ##VarDictRustSv for {mode}: {s_hdr}"
            );
            assert!(
                !p_hdr.contains("##VarDictRustSv"),
                "paired header must omit ##VarDictRustSv for {mode}: {p_hdr}"
            );
        }

        // Local, Graph, Full emit ##VarDictRustSv=mode=<label> immediately after
        // ##VarDictRustOrientationPrior (when present) and immediately before ##reference=.
        for (mode, label) in [
            (SvMode::Local, "local"),
            (SvMode::Graph, "graph"),
            (SvMode::Full, "full"),
        ] {
            let mut cfg = Config::from_preset(WorkflowPreset::Wes);
            cfg.reference = "ref.fa".to_string();
            cfg.sample = "TUMOR|NORMAL".to_string();
            cfg.sv_mode = mode;

            let expected_with_prior = format!(
                "##VarDictRustCompat=off\n##VarDictRustPreset=wes\n##VarDictRustOrientationPrior={prior}\n##VarDictRustSv=mode={label}\n##reference=ref.fa\n"
            );
            let (s_with, p_with) = render_headers(&cfg, Some(&prior));
            assert!(
                s_with.contains(&expected_with_prior),
                "single header with prior mismatch for {mode}:\n{s_with}"
            );
            assert!(
                p_with.contains(&expected_with_prior),
                "paired header with prior mismatch for {mode}:\n{p_with}"
            );
            assert_eq!(s_with.matches("##VarDictRustSv=").count(), 1);
            assert_eq!(p_with.matches("##VarDictRustSv=").count(), 1);

            let expected_no_prior = format!(
                "##VarDictRustCompat=off\n##VarDictRustPreset=wes\n##VarDictRustSv=mode={label}\n##reference=ref.fa\n"
            );
            let (s_no, p_no) = render_headers(&cfg, None);
            assert!(
                s_no.contains(&expected_no_prior),
                "single header without prior mismatch for {mode}:\n{s_no}"
            );
            assert!(
                p_no.contains(&expected_no_prior),
                "paired header without prior mismatch for {mode}:\n{p_no}"
            );
        }
    }

    #[test]
    fn bnd_alt_validator_accepts_all_four_orientations_and_rejects_malformed() {
        use crate::sv_graph::BndOrientation;
        use crate::types::Pos1;

        // Real-data provenance: verbatim HG008 breakend tuples (`SV_1` `t]p]`, `SV_8` & `SV_136` `[p[t`,
        // `SV_26` `t[p[`, `SV_93` & `SV_177` `]p]t`).
        let valid_cases = [
            BndOrientation::PlusPlus.format_vcf_alt(b'G', "chr5", Pos1(52_747_359)),
            BndOrientation::MinusMinus.format_vcf_alt(b'A', "chr2", Pos1(80_401_784)),
            BndOrientation::MinusMinus.format_vcf_alt(b'G', "chr20", Pos1(25_499_119)),
            BndOrientation::PlusMinus.format_vcf_alt(b'T', "chr11", Pos1(68_233_078)),
            BndOrientation::MinusPlus.format_vcf_alt(b'A', "chr3", Pos1(192_188_390)),
            BndOrientation::MinusPlus.format_vcf_alt_with_ins(
                b'A',
                b"T",
                "chr3",
                Pos1(192_188_390),
            ),
            BndOrientation::PlusMinus.format_vcf_alt_with_ins(
                b'G',
                b"CCA",
                "chr6",
                Pos1(157_972_793),
            ),
            "C[chrUn_KI270742v1:186743[".to_string(),
            "]GL000220.1:161802]N".to_string(),
            "A]HLA-A*01_01_01_01:1]".to_string(),
            "[NC_000018.10:21493610[t".to_string(),
        ];
        for alt in &valid_cases {
            assert!(is_bnd_alt(alt), "expected valid BND ALT: {alt}");
            let vcf_line =
                format!("chr1\t23272628\tVRBND_1_1\tG\t{alt}\t120\tPASS\tSVTYPE=BND\tGT\t0/1");
            assert!(
                vcf_line_has_symbolic_sv_alt(&vcf_line),
                "vcf_line_has_symbolic_sv_alt must detect BND ALT: {alt}"
            );
        }

        // Symbolic `<SV>` tokens continue to return true in `vcf_line_has_symbolic_sv_alt` and false in `is_bnd_alt`.
        for sym in ["<DEL>", "<DUP>", "<INV>", "<INS>"] {
            assert!(!is_bnd_alt(sym), "symbolic SV {sym} is not bracketed BND");
            let vcf_line = format!("chr1\t23272628\t.\tG\t{sym}\t120\tPASS\tSVTYPE=DEL\tGT\t0/1");
            assert!(vcf_line_has_symbolic_sv_alt(&vcf_line));
        }

        let invalid_cases = [
            "",
            ".",
            "G",
            "GTA",
            "<BND>",
            "[chr5:52747359[",
            "]chr5:52747359]",
            "G[chr5:52747359]",
            "]chr5:52747359[G",
            "[chr5:52747359]G",
            "G]chr5:52747359[",
            "G[chr5:52747359[C",
            "G]chr5:52747359]C",
            "G[:52747359[",
            "G[*:52747359[",
            "G[=:52747359[",
            "G[chr5:[",
            "G[chr5:0[",
            "G[chr5:00[",
            "G[chr5:052747359[",
            "G[chr5:-52747359[",
            "G[chr5:+52747359[",
            "G[chr5:52747359:0[",
            "G[chr5:52747359:abc[",
            "G[chr 5:52747359[",
            "G[chr5,1:52747359[",
            "G[chr5;1:52747359[",
            "G[<chr5>:52747359[",
            "G[[chr5:52747359[",
            "1[chr5:52747359[",
            "G*chr5:52747359*",
            "G[chr5:99999999999999999999999999[",
        ];
        for bad in &invalid_cases {
            assert!(!is_bnd_alt(bad), "expected invalid BND ALT: {bad:?}");
        }
    }

    /// Real-data provenance: `GRCh38` / `hs38DH.fa` colon-bearing HLA ALT contig
    /// `HLA-A*01:01:01:01` (matching `regions.rs` and `robustness.rs`) verifying `rsplit_once(':')`
    /// mate-locus parsing across all 4 VCFv4.2/v4.3 BND orientations and strict invalid-suffix rejection.
    #[test]
    fn bnd_alt_validator_accepts_grch38_hla_colon_contig_mate_locus() {
        use crate::sv_graph::BndOrientation;
        use crate::types::Pos1;

        let valid_hla_cases = [
            BndOrientation::PlusMinus.format_vcf_alt(b'G', "HLA-A*01:01:01:01", Pos1(1234)),
            BndOrientation::MinusPlus.format_vcf_alt(b'G', "HLA-A*01:01:01:01", Pos1(1234)),
            BndOrientation::PlusPlus.format_vcf_alt(b'A', "HLA-A*01:01:01:01", Pos1(1234)),
            BndOrientation::MinusMinus.format_vcf_alt(b'T', "HLA-A*01:01:01:01", Pos1(1234)),
            BndOrientation::PlusMinus.format_vcf_alt_with_ins(
                b'G',
                b"CCA",
                "HLA-A*01:01:01:01",
                Pos1(1234),
            ),
            "G[HLA-A*01:01:01:01:1234[".to_string(),
            "]HLA-A*01:01:01:01:1234]G".to_string(),
            "G]HLA-A*01:01:01:01:1234]".to_string(),
            "[HLA-A*01:01:01:01:1234[G".to_string(),
        ];
        for alt in &valid_hla_cases {
            assert!(is_bnd_alt(alt), "expected valid HLA BND ALT: {alt}");
            let vcf_line =
                format!("chr6\t29942532\tVRBND_HLA_1\tG\t{alt}\t120\tPASS\tSVTYPE=BND\tGT\t0/1");
            assert!(
                vcf_line_has_symbolic_sv_alt(&vcf_line),
                "vcf_line_has_symbolic_sv_alt must detect HLA BND ALT: {alt}"
            );
        }

        let invalid_hla_cases = [
            "G[HLA-A*01:01:01:01:0[",
            "G[HLA-A*01:01:01:01:01234[",
            "G[HLA-A*01:01:01:01:[",
            "G[HLA-A*01:01:01:01:abc[",
            "G[*HLA-A*01:01:01:01:1234[",
            "G[=HLA-A*01:01:01:01:1234[",
            "G[HLA-A*01:01:01:01,1:1234[",
            "G[HLA-A*01:01:01:01;1:1234[",
            "G[HLA-A*01:01:01:01>1:1234[",
            "G[HLA-A*01:01:01:01<1:1234[",
            "G[[HLA-A*01:01:01:01:1234[",
            "G[HLA-A*01:01:01:01]1:1234]",
            "G[HLA-A*01:01:01:01\u{00e9}:1234[",
        ];
        for bad in &invalid_hla_cases {
            assert!(!is_bnd_alt(bad), "expected invalid HLA BND ALT: {bad:?}");
        }
    }

    /// Real-data provenance: `GRCh38` / `NIST GIAB HG008` `chr1` (`248_956_422` bp) and `chr5`
    /// (`181_538_259` bp) contigs for `HG008_T|HG008_N` VCFv4.2/v4.3 `SVTYPE=BND` header gating.
    #[test]
    fn sv_graph_header_emits_bnd_info_strictly_when_graph_enabled_with_zero_legacy_local_diff() {
        use crate::config::{SvMode, WorkflowPreset, COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};

        let contigs = vec![
            ("chr1".to_string(), Some(248_956_422)),
            ("chr5".to_string(), Some(181_538_259)),
        ];
        let render_both = |cfg: &Config| -> (String, String) {
            let mut s = Vec::new();
            print_vcf_header_with_contigs(&mut s, cfg, &contigs).unwrap();
            let mut p = Vec::new();
            print_paired_vcf_header_with_contigs(&mut p, cfg, &contigs).unwrap();
            (String::from_utf8(s).unwrap(), String::from_utf8(p).unwrap())
        };

        // 1. Legacy, Off, and Local must NEVER emit MATEID, EVENT, IMPRECISE, OFFTARGET_MATE, or BND in SVTYPE.
        let mut local_cfg = Config::from_preset(WorkflowPreset::Wes);
        local_cfg.reference = "GRCh38.fa".to_string();
        local_cfg.sample = "HG008_T|HG008_N".to_string();
        local_cfg.sv_mode = SvMode::Local;
        let (local_single, local_paired) = render_both(&local_cfg);

        for cfg in [
            Config {
                reference: "GRCh38.fa".to_string(),
                sample: "HG008_T|HG008_N".to_string(),
                compat: COMPAT_VARDICTJAVA_1_8_3,
                sv_mode: SvMode::Legacy,
                ..Config::default()
            },
            Config {
                reference: "GRCh38.fa".to_string(),
                sample: "HG008_T|HG008_N".to_string(),
                compat: COMPAT_OFF,
                sv_mode: SvMode::Legacy,
                ..Config::default()
            },
            Config {
                reference: "GRCh38.fa".to_string(),
                sample: "HG008_T|HG008_N".to_string(),
                compat: COMPAT_OFF,
                sv_mode: SvMode::Off,
                ..Config::default()
            },
            local_cfg.clone(),
        ] {
            let (s_hdr, p_hdr) = render_both(&cfg);
            for hdr in [&s_hdr, &p_hdr] {
                assert!(!hdr.contains("ID=MATEID,"));
                assert!(!hdr.contains("ID=EVENT,"));
                assert!(!hdr.contains("ID=IMPRECISE,"));
                assert!(!hdr.contains("ID=OFFTARGET_MATE,"));
                assert!(!hdr.contains("ID=AltHaplotype,"));
                assert!(!hdr.contains("ID=AltContig,"));
                assert!(!hdr.contains("INV DUP DEL INS FUS BND"));
            }
        }
        assert!(local_single.contains(SVTYPE_INFO_HEADER));
        assert!(local_paired.contains(SVTYPE_INFO_HEADER));

        // 2. Graph and Full emit SVTYPE with BND + exact 4 INFO headers + 2 FILTER headers, and
        //    stripping ONLY those expected graph additions reproduces SvMode::Local byte-for-byte!
        for (mode, label) in [(SvMode::Graph, "graph"), (SvMode::Full, "full")] {
            let mut graph_cfg = local_cfg.clone();
            graph_cfg.sv_mode = mode;
            let (g_single, g_paired) = render_both(&graph_cfg);
            for (g_hdr, l_hdr) in [(&g_single, &local_single), (&g_paired, &local_paired)] {
                assert!(g_hdr.contains(SVTYPE_INFO_HEADER_GRAPH));
                for req in GRAPH_BND_INFO_HEADERS
                    .iter()
                    .chain(GRAPH_BND_FILTER_HEADERS)
                {
                    assert!(
                        g_hdr.contains(req),
                        "missing BND header `{req}` for {mode}:\n{g_hdr}"
                    );
                }
                let mut reverted = g_hdr
                    .replace(
                        &format!("##VarDictRustSv=mode={label}\n"),
                        "##VarDictRustSv=mode=local\n",
                    )
                    .replace(SVTYPE_INFO_HEADER_GRAPH, SVTYPE_INFO_HEADER);
                for req in GRAPH_BND_INFO_HEADERS
                    .iter()
                    .chain(GRAPH_BND_FILTER_HEADERS)
                {
                    reverted = reverted.replace(&format!("{req}\n"), "");
                }
                assert_eq!(
                    &reverted, l_hdr,
                    "byte-invariance check failed when reverting {mode} header to Local"
                );
            }
        }
    }

    /// Real-data provenance: verbatim `NIST GIAB HG008` breakend tuples (`SV_1` `chr1:23272628`
    /// `G]chr5:52747359]`, `SV_8` `chr2:80401505` `[chr2:80401784[A`, `SV_26` `chr3:192188390`
    /// `T[chr11:68233078[`, `SV_93` `chr11:68233078` `]chr3:192188390]TA`, and `SV_140` DP-only
    /// `IMPRECISE`).
    #[test]
    fn single_and_somatic_bnd_vcf_events_format_all_orientations_flags_and_omit_end_svlen() {
        use crate::config::{SvMode, WorkflowPreset, COMPAT_OFF};
        use crate::types::Pos1;

        let mut cfg = Config {
            sample: "HG008_T|HG008_N".to_string(),
            compat: COMPAT_OFF,
            sv_mode: SvMode::Graph,
            // Even when `omit_end_tag == false` (-R mode), BND rows must omit INFO/END and INFO/SVLEN!
            omit_end_tag: false,
            ..Config::default()
        };

        // Verbatim HG008 breakends covering all 4 orientations (`SV_1` `t]p]`, `SV_8` `[p[t`,
        // `SV_26` `t[p[`, `SV_93` `]p]t`) plus `IMPRECISE` (`SV_140` DP-only) and `OFFTARGET_MATE`.
        let cases = [
            (
                BndVcfFormatInput {
                    chrom: "chr1",
                    pos: Pos1(23_272_628),
                    id: "VRBND_1_1",
                    ref_base: b'G',
                    alt: "G]chr5:52747359]",
                    mate_id: "VRBND_1_2",
                    event_id: "VRBND_1",
                    imprecise: false,
                    offtarget_mate: false,
                    mate_chrom: "chr5",
                    mate_pos: Pos1(52_747_359),
                    filter: "PASS",
                    qual: 158.4,
                    dp: 52,
                    vd: 18,
                    ref_fwd: 17,
                    ref_rev: 17,
                    alt_fwd: 9,
                    alt_rev: 9,
                    mean_qual: 37.2,
                    mean_mapq: 60.0,
                    sr: 11,
                    sp: 7,
                    plat_stats: None,
                },
                "StrongSomatic",
                0u32,
            ),
            (
                BndVcfFormatInput {
                    chrom: "chr2",
                    pos: Pos1(80_401_505),
                    id: "VRBND_2_1",
                    ref_base: b'A',
                    alt: "[chr2:80401784[A",
                    mate_id: "VRBND_2_2",
                    event_id: "VRBND_2",
                    imprecise: false,
                    offtarget_mate: true,
                    mate_chrom: "chr2",
                    mate_pos: Pos1(80_401_784),
                    filter: "PASS",
                    qual: 120.0,
                    dp: 44,
                    vd: 14,
                    ref_fwd: 15,
                    ref_rev: 15,
                    alt_fwd: 7,
                    alt_rev: 7,
                    mean_qual: 36.5,
                    mean_mapq: 60.0,
                    sr: 9,
                    sp: 5,
                    plat_stats: None,
                },
                "StrongSomatic",
                0u32,
            ),
            (
                BndVcfFormatInput {
                    chrom: "chr3",
                    pos: Pos1(192_188_390),
                    id: "VRBND_3_1",
                    ref_base: b'T',
                    alt: "T[chr11:68233078[",
                    mate_id: "VRBND_3_2",
                    event_id: "VRBND_3",
                    imprecise: true,
                    offtarget_mate: true,
                    mate_chrom: "chr11",
                    mate_pos: Pos1(68_233_078),
                    filter: "q22.5;v3",
                    qual: 42.9,
                    dp: 30,
                    vd: 4,
                    ref_fwd: 13,
                    ref_rev: 13,
                    alt_fwd: 2,
                    alt_rev: 2,
                    mean_qual: 21.0,
                    mean_mapq: 58.0,
                    sr: 0,
                    sp: 4,
                    plat_stats: None,
                },
                "LikelySomatic",
                0u32,
            ),
            (
                BndVcfFormatInput {
                    chrom: "chr11",
                    pos: Pos1(68_233_078),
                    id: "VRBND_3_2",
                    ref_base: b'A',
                    alt: "]chr3:192188390]TA",
                    mate_id: "VRBND_3_1",
                    event_id: "VRBND_3",
                    imprecise: true,
                    offtarget_mate: false,
                    mate_chrom: "chr3",
                    mate_pos: Pos1(192_188_390),
                    filter: "q22.5;v3",
                    qual: 42.9,
                    dp: 34,
                    vd: 6,
                    ref_fwd: 14,
                    ref_rev: 14,
                    alt_fwd: 3,
                    alt_rev: 3,
                    mean_qual: 21.5,
                    mean_mapq: 59.0,
                    sr: 0,
                    sp: 6,
                    plat_stats: None,
                },
                "Germline",
                5u32,
            ),
        ];

        let mut buf = String::new();
        for (inp, status, norm_vd) in &cases {
            // 1. Single-sample formatting + disk-spill span round-trip:
            let ev = build_single_bnd_vcf_event(&mut buf, inp, &cfg);
            let SingleVcfEvent::Record(rec) = ev else {
                panic!("expected SingleVcfEvent::Record");
            };
            assert!(!rec.is_snv());
            assert!(!rec.is_concrete_snv());
            assert!(rec.is_symbolic_sv());
            assert_eq!(rec.filter_str(), inp.filter);
            let (fs, fe) = rec.filter_offsets();
            assert!(
                SingleVcfRecord::from_parts_checked(
                    rec.as_str().to_string(),
                    fs,
                    fe,
                    rec.start,
                    rec.type_snv,
                    rec.pre_cluster_non_amp_empty,
                    rec.has_ampbias,
                )
                .is_some(),
                "SingleVcfRecord spill round-trip check failed: {}",
                rec.as_str()
            );

            let cols: Vec<&str> = rec.as_str().split('\t').collect();
            assert_eq!(cols.len(), 10);
            assert_eq!(cols[0], inp.chrom);
            assert_eq!(cols[1], inp.pos.0.to_string());
            assert_eq!(cols[2], inp.id);
            assert_eq!(cols[3], (inp.ref_base as char).to_string());
            assert_eq!(cols[4], inp.alt);
            assert!(is_bnd_alt(cols[4]));
            assert_eq!(cols[6], inp.filter);

            let info_tokens: Vec<&str> = cols[7].split(';').collect();
            assert!(!info_tokens.iter().any(|t| t.starts_with("END=")));
            assert!(!info_tokens.iter().any(|t| t.starts_with("SVLEN=")));
            assert!(info_tokens.contains(&"TYPE=BND"));
            assert!(info_tokens.contains(&"SHIFT3=0"));
            assert!(info_tokens.contains(&"SVTYPE=BND"));
            assert!(info_tokens.contains(&format!("MATEID={}", inp.mate_id).as_str()));
            assert!(info_tokens.contains(&format!("EVENT={}", inp.event_id).as_str()));
            assert!(info_tokens.contains(&format!("SPLITREAD={}", inp.sr).as_str()));
            assert!(info_tokens.contains(&format!("SPANPAIR={}", inp.sp).as_str()));
            assert_eq!(info_tokens.contains(&"IMPRECISE"), inp.imprecise);
            assert_eq!(info_tokens.contains(&"OFFTARGET_MATE"), inp.offtarget_mate);

            // 2. Paired somatic formatting + disk-spill span round-trip:
            let som_inp = SomaticBndVcfFormatInput {
                tumor: inp.clone(),
                status,
                normal_dp: 45,
                normal_vd: *norm_vd,
                normal_ref_fwd: 20,
                normal_ref_rev: 20,
                normal_alt_fwd: norm_vd / 2,
                normal_alt_rev: norm_vd - (norm_vd / 2),
                normal_mean_qual: if *norm_vd > 0 { 35.0 } else { 0.0 },
                normal_mean_mapq: if *norm_vd > 0 { 60.0 } else { 0.0 },
            };
            let prec = build_somatic_bnd_vcf_event(&mut buf, &som_inp, &cfg);
            assert!(!prec.type_snv);
            assert!(!prec.is_concrete_snv());
            assert!(prec.is_symbolic_sv());
            assert_eq!(prec.filter_str(), inp.filter);
            let (pfs, pfe) = prec.filter_offsets();
            assert!(
                PairedVcfRecord::from_parts_checked(
                    prec.as_str().to_string(),
                    pfs,
                    pfe,
                    prec.start,
                    prec.type_snv,
                    prec.status_somatic,
                )
                .is_some(),
                "PairedVcfRecord spill round-trip check failed: {}",
                prec.as_str()
            );

            let pcols: Vec<&str> = prec.as_str().split('\t').collect();
            assert_eq!(pcols.len(), 11);
            assert_eq!(pcols[2], inp.id);
            assert_eq!(pcols[4], inp.alt);
            assert_eq!(pcols[6], inp.filter);
            let pinfo: Vec<&str> = pcols[7].split(';').collect();
            assert_eq!(pinfo[0], format!("STATUS={status}"));
            assert!(!pinfo.iter().any(|t| t.starts_with("END=")));
            assert!(!pinfo.iter().any(|t| t.starts_with("SVLEN=")));
            assert!(pinfo.contains(&"TYPE=BND"));
            assert!(pinfo.contains(&"SVTYPE=BND"));
            assert!(pinfo.contains(&format!("MATEID={}", inp.mate_id).as_str()));
            assert!(pinfo.contains(&format!("EVENT={}", inp.event_id).as_str()));
            assert_eq!(pinfo.contains(&"IMPRECISE"), inp.imprecise);
            assert_eq!(pinfo.contains(&"OFFTARGET_MATE"), inp.offtarget_mate);
            if *status == "Germline" {
                assert!(pcols[9].starts_with("0/1:") && pcols[10].starts_with("0/1:"));
            } else {
                assert!(pcols[9].starts_with("0/1:") && pcols[10].starts_with("0/0:"));
            }
        }

        // 3. `--pass-only` skips non-PASS BND and retains PASS BND; preset/methylation FORMAT schema stays valid:
        cfg.vcf_pass_only = true;
        assert_eq!(
            build_single_bnd_vcf_event(&mut buf, &cases[2].0, &cfg),
            SingleVcfEvent::Skip
        );
        assert!(matches!(
            build_single_bnd_vcf_event(&mut buf, &cases[0].0, &cfg),
            SingleVcfEvent::Record(_)
        ));

        for preset in [WorkflowPreset::Wes, WorkflowPreset::Ont] {
            let mut p_cfg = Config::from_preset(preset);
            p_cfg.sv_mode = SvMode::Full;
            p_cfg.methylation = true;
            let SingleVcfEvent::Record(s_rec) =
                build_single_bnd_vcf_event(&mut buf, &cases[0].0, &p_cfg)
            else {
                panic!("expected Record");
            };
            let scols: Vec<&str> = s_rec.as_str().split('\t').collect();
            assert_eq!(
                scols[8].split(':').count(),
                scols[9].split(':').count(),
                "FORMAT vs SAMPLE arity mismatch under {preset:?}: {}",
                s_rec.as_str()
            );
            let som_inp = SomaticBndVcfFormatInput {
                tumor: cases[0].0.clone(),
                status: "StrongSomatic",
                normal_dp: 40,
                normal_vd: 0,
                normal_ref_fwd: 20,
                normal_ref_rev: 20,
                normal_alt_fwd: 0,
                normal_alt_rev: 0,
                normal_mean_qual: 0.0,
                normal_mean_mapq: 0.0,
            };
            let p_rec = build_somatic_bnd_vcf_event(&mut buf, &som_inp, &p_cfg);
            let pcols: Vec<&str> = p_rec.as_str().split('\t').collect();
            let fmt_n = pcols[8].split(':').count();
            assert_eq!(fmt_n, pcols[9].split(':').count());
            assert_eq!(fmt_n, pcols[10].split(':').count());
        }
    }

    /// Real-data provenance: verbatim `NIST GIAB HG008` `SV_1` breakend (`chr1:23272628`
    /// `G]chr5:52747359]`) exercising `SingleRecordStreamer` and `PairedRecordStreamer` isolation
    /// from co-located SNV `Cluster10bp` windows.
    #[test]
    fn single_and_paired_streamers_isolate_bnd_from_colocated_snv_clustering() {
        use crate::config::{SvMode, VcfThreshold, COMPAT_OFF};
        use crate::types::Pos1;

        let mut off_cfg = Config {
            sample: "HG008_T|HG008_N".to_string(),
            compat: COMPAT_OFF,
            sv_mode: SvMode::Graph,
            vcf_cluster_dist: Some(VcfThreshold::new(10)),
            ..Config::default()
        };
        let region = Region {
            chr: "chr1".to_string(),
            start: Pos1(23_272_600),
            end: Pos1(23_272_700),
            gene: "HG008_SV1".to_string(),
            amplicon: None,
        };
        let mk_snv = |pos: i32, ref_b: &str, alt_b: &str| -> Variant {
            let mut v = amplicon_passing_variant();
            v.start_pos = pos;
            v.end_pos = pos;
            v.ref_allele = ref_b.to_string();
            v.var_allele = alt_b.to_string();
            v.var_type = "SNV".to_string();
            v
        };
        let bnd_inp = BndVcfFormatInput {
            chrom: "chr1",
            pos: Pos1(23_272_628),
            id: "VRBND_1_1",
            ref_base: b'G',
            alt: "G]chr5:52747359]",
            mate_id: "VRBND_1_2",
            event_id: "VRBND_1",
            imprecise: false,
            offtarget_mate: false,
            mate_chrom: "chr5",
            mate_pos: Pos1(52_747_359),
            filter: "PASS",
            qual: 160.0,
            dp: 50,
            vd: 16,
            ref_fwd: 17,
            ref_rev: 17,
            alt_fwd: 8,
            alt_rev: 8,
            mean_qual: 37.0,
            mean_mapq: 60.0,
            sr: 10,
            sp: 6,
            plat_stats: None,
        };

        // 1. SingleRecordStreamer: co-located [SNV @ 23272628, BND @ 23272628, SNV @ 23272632]
        //    Both SNVs receive Cluster10bp; BND stays PASS with ID=VRBND_1_1!
        let mut scratch = String::new();
        let ev_snv1 = build_single_vcf_event(
            &mut scratch,
            &mk_snv(23_272_628, "G", "A"),
            &region,
            &off_cfg,
            None,
        );
        let ev_bnd = build_single_bnd_vcf_event(&mut scratch, &bnd_inp, &off_cfg);
        let ev_snv2 = build_single_vcf_event(
            &mut scratch,
            &mk_snv(23_272_632, "C", "T"),
            &region,
            &off_cfg,
            None,
        );

        let mut s_out = Vec::new();
        let mut s_streamer = SingleRecordStreamer::from_config(&off_cfg);
        for ev in [ev_snv1, ev_bnd, ev_snv2] {
            s_streamer
                .push_event(ev, |l| {
                    s_out.push(l.to_string());
                    Ok(())
                })
                .unwrap();
        }
        s_streamer
            .finish(|l| {
                s_out.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(s_out.len(), 3);
        assert_eq!(s_out[0].split('\t').nth(4), Some("A"));
        assert_eq!(s_out[0].split('\t').nth(6), Some("Cluster10bp"));
        assert_eq!(s_out[1].split('\t').nth(2), Some("VRBND_1_1"));
        assert_eq!(s_out[1].split('\t').nth(4), Some("G]chr5:52747359]"));
        assert_eq!(s_out[1].split('\t').nth(6), Some("PASS"));
        assert_eq!(s_out[2].split('\t').nth(4), Some("T"));
        assert_eq!(s_out[2].split('\t').nth(6), Some("Cluster10bp"));

        // Under `--pass-only`, both clustered SNVs drop while the co-located PASS BND emits!
        off_cfg.vcf_pass_only = true;
        let mut sp_out = Vec::new();
        let mut sp_streamer = SingleRecordStreamer::from_config(&off_cfg);
        for ev in [
            build_single_vcf_event(
                &mut scratch,
                &mk_snv(23_272_628, "G", "A"),
                &region,
                &off_cfg,
                None,
            ),
            build_single_bnd_vcf_event(&mut scratch, &bnd_inp, &off_cfg),
            build_single_vcf_event(
                &mut scratch,
                &mk_snv(23_272_632, "C", "T"),
                &region,
                &off_cfg,
                None,
            ),
        ] {
            sp_streamer
                .push_event(ev, |l| {
                    sp_out.push(l.to_string());
                    Ok(())
                })
                .unwrap();
        }
        sp_streamer
            .finish(|l| {
                sp_out.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(sp_out.len(), 1);
        assert_eq!(sp_out[0].split('\t').nth(2), Some("VRBND_1_1"));
        assert_eq!(sp_out[0].split('\t').nth(4), Some("G]chr5:52747359]"));
        assert_eq!(sp_out[0].split('\t').nth(6), Some("PASS"));

        // 2. PairedRecordStreamer: co-located somatic BND between two StrongSomatic PASS SNVs:
        off_cfg.vcf_pass_only = false;
        let mut zero_n = clean_normal();
        zero_n.pos_coverage = 0;
        zero_n.fwd = 0;
        zero_n.rev = 0;
        zero_n.frequency = 0.0;
        let p_snv1 = format_paired_vcf_record(
            &somatic_sv(
                mk_snv(23_272_628, "G", "A"),
                Some(zero_n.clone()),
                "StrongSomatic",
            ),
            "chr1",
            &off_cfg,
        );
        let p_bnd = build_somatic_bnd_vcf_event(
            &mut scratch,
            &SomaticBndVcfFormatInput {
                tumor: bnd_inp,
                status: "StrongSomatic",
                normal_dp: 46,
                normal_vd: 0,
                normal_ref_fwd: 23,
                normal_ref_rev: 23,
                normal_alt_fwd: 0,
                normal_alt_rev: 0,
                normal_mean_qual: 0.0,
                normal_mean_mapq: 0.0,
            },
            &off_cfg,
        );
        let p_snv2 = format_paired_vcf_record(
            &somatic_sv(mk_snv(23_272_632, "C", "T"), Some(zero_n), "StrongSomatic"),
            "chr1",
            &off_cfg,
        );
        let mut p_out = Vec::new();
        let mut p_streamer = PairedRecordStreamer::from_config(&off_cfg);
        for rec in [p_snv1, p_bnd, p_snv2] {
            p_streamer
                .push(rec, |l| -> Result<(), std::convert::Infallible> {
                    p_out.push(l.to_string());
                    Ok(())
                })
                .unwrap();
        }
        p_streamer
            .finish(|l| -> Result<(), std::convert::Infallible> {
                p_out.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(p_out.len(), 3);
        assert_eq!(p_out[0].split('\t').nth(4), Some("A"));
        assert_eq!(p_out[0].split('\t').nth(6), Some("Cluster10bp"));
        assert_eq!(p_out[1].split('\t').nth(2), Some("VRBND_1_1"));
        assert_eq!(p_out[1].split('\t').nth(4), Some("G]chr5:52747359]"));
        assert_eq!(p_out[1].split('\t').nth(6), Some("PASS"));
        assert_eq!(p_out[2].split('\t').nth(4), Some("T"));
        assert_eq!(p_out[2].split('\t').nth(6), Some("Cluster10bp"));
    }

    #[test]
    fn graph_alt_filter_headers_are_strictly_gated_on_graph_sv_modes_and_unknown_ins_omits_svlen() {
        let contigs = vec![("chr1".to_string(), Some(248_956_422u64))];
        for non_graph_mode in [
            crate::config::SvMode::Legacy,
            crate::config::SvMode::Off,
            crate::config::SvMode::Local,
        ] {
            let mut cfg = Config {
                sample: "T|N".to_string(),
                sv_mode: non_graph_mode,
                compat: if non_graph_mode == crate::config::SvMode::Local {
                    crate::config::COMPAT_OFF
                } else {
                    crate::config::COMPAT_VARDICTJAVA_1_8_3
                },
                ..Config::default()
            };
            let mut s_hdr = Vec::new();
            print_vcf_header_with_contigs(&mut s_hdr, &cfg, &contigs).unwrap();
            let s_str = String::from_utf8(s_hdr).unwrap();
            assert!(
                !s_str.contains("AltHaplotype") && !s_str.contains("AltContig"),
                "single header must omit AltHaplotype/AltContig under {non_graph_mode:?}"
            );

            let mut p_hdr = Vec::new();
            print_paired_vcf_header_with_contigs(&mut p_hdr, &cfg, &contigs).unwrap();
            let p_str = String::from_utf8(p_hdr).unwrap();
            assert!(
                !p_str.contains("AltHaplotype") && !p_str.contains("AltContig"),
                "paired header must omit AltHaplotype/AltContig under {non_graph_mode:?}"
            );

            cfg.compat = crate::config::COMPAT_OFF;
            let mut s_hdr_off = Vec::new();
            print_vcf_header_with_contigs(&mut s_hdr_off, &cfg, &contigs).unwrap();
            let s_off_str = String::from_utf8(s_hdr_off).unwrap();
            assert!(
                !s_off_str.contains("AltHaplotype") && !s_off_str.contains("AltContig"),
                "COMPAT_OFF without graph SV must omit AltHaplotype/AltContig under {non_graph_mode:?}"
            );
        }

        for graph_mode in [crate::config::SvMode::Graph, crate::config::SvMode::Full] {
            let cfg = Config {
                sample: "T|N".to_string(),
                sv_mode: graph_mode,
                compat: crate::config::COMPAT_OFF,
                ..Config::default()
            };
            let mut s_hdr = Vec::new();
            print_vcf_header_with_contigs(&mut s_hdr, &cfg, &contigs).unwrap();
            let s_str = String::from_utf8(s_hdr).unwrap();
            assert!(
                s_str.contains("##FILTER=<ID=AltHaplotype,")
                    && s_str.contains("##FILTER=<ID=AltContig,"),
                "single header must declare AltHaplotype & AltContig under {graph_mode:?}"
            );

            let mut p_hdr = Vec::new();
            print_paired_vcf_header_with_contigs(&mut p_hdr, &cfg, &contigs).unwrap();
            let p_str = String::from_utf8(p_hdr).unwrap();
            assert!(
                p_str.contains("##FILTER=<ID=AltHaplotype,")
                    && p_str.contains("##FILTER=<ID=AltContig,"),
                "paired header must declare AltHaplotype & AltContig under {graph_mode:?}"
            );
        }

        // Unknown-length `<INS>` (`genotype = Some("<INS>")`, `end_pos == start_pos`) omits `SVLEN=`
        // while known-length `<INS548>` emits `;SVLEN=548`.
        let cfg = Config {
            sample: "T|N".to_string(),
            sv_mode: crate::config::SvMode::Full,
            compat: crate::config::COMPAT_OFF,
            ..Config::default()
        };
        let reg = crate::regions::Region {
            chr: "chr4".to_string(),
            start: crate::types::Pos1(14_331_500),
            end: crate::types::Pos1(14_331_700),
            gene: "MEI".to_string(),
            amplicon: None,
        };
        let mk_ins = |geno: &str| Variant {
            start_pos: 14_331_587,
            end_pos: 14_331_587,
            ref_allele: "A".to_string(),
            var_allele: "<INS>".to_string(),
            var_type: "Insertion".to_string(),
            total_pos_cov: 60,
            pos_coverage: 18,
            ref_fwd_cov: 21,
            ref_rev_cov: 21,
            fwd: 9,
            rev: 9,
            bias: "2;2".to_string(),
            frequency: 0.30,
            hi_freq: 0.30,
            hicnt: 18,
            hicov: 60,
            mean_position: 25.0,
            pstd: true,
            mean_quality: 35.0,
            qstd: true,
            mean_mapping_quality: 58.0,
            hq_lq_ratio: 36.0,
            genotype: Some(geno.to_string()),
            sv: "12-6-1".to_string(),
            ..Variant::default()
        };
        let mut s_unknown = String::new();
        format_vcf_record_into(
            &mut s_unknown,
            &mk_ins("<INS>"),
            &reg,
            &cfg,
            &[],
            1.0,
            "1",
            None,
        );
        assert!(
            s_unknown.contains(";SVTYPE=INS;") && !s_unknown.contains(";SVLEN="),
            "single unknown-length <INS> must omit SVLEN: {s_unknown}"
        );
        let mut s_known = String::new();
        format_vcf_record_into(
            &mut s_known,
            &mk_ins("<INS548>"),
            &reg,
            &cfg,
            &[],
            1.0,
            "1",
            None,
        );
        assert!(
            s_known.contains(";SVTYPE=INS;SVLEN=548;"),
            "single known-length <INS548> must emit SVLEN=548: {s_known}"
        );

        let zero_n = Variant {
            start_pos: 14_331_587,
            end_pos: 14_331_587,
            ref_allele: "A".to_string(),
            var_allele: "<INS>".to_string(),
            total_pos_cov: 50,
            ref_fwd_cov: 25,
            ref_rev_cov: 25,
            bias: "2;0".to_string(),
            genotype: Some("<INS>".to_string()),
            ..Variant::default()
        };
        let p_unknown = format_paired_vcf_record(
            &somatic_sv(mk_ins("<INS>"), Some(zero_n.clone()), "StrongSomatic"),
            "chr4",
            &cfg,
        );
        assert!(
            p_unknown.as_str().contains(";SVTYPE=INS;") && !p_unknown.as_str().contains(";SVLEN="),
            "paired unknown-length <INS> must omit SVLEN: {}",
            p_unknown.as_str()
        );
        let p_known = format_paired_vcf_record(
            &somatic_sv(mk_ins("<INS548>"), Some(zero_n), "StrongSomatic"),
            "chr4",
            &cfg,
        );
        assert!(
            p_known.as_str().contains(";SVTYPE=INS;SVLEN=548;"),
            "paired known-length <INS548> must emit SVLEN=548: {}",
            p_known.as_str()
        );
    }

    /// Real-data provenance:
    /// - `C07-D1` Horizon `HD780` 0.1% ctDNA truth hotspot *PIK3CA* E545K (`chr3:179218303 G>A`,
    ///   `DP=29854, VD=55, F1R2=13774,14, F2R1=13587,38, SOB=0.4615, sym_or=2.75`).
    /// - `C06-D2` Horizon `HD829` 3.13% ref-skewed non-truth hotspot FPs:
    ///   1. `chr2:25234361 T>C` (`F1R2=2245,11, F2R1=4345,3, SOB=0.5714, sym_or=7.10`).
    ///   2. `chr9:5070009 A>G` (`F1R2=2154,7, F2R1=12840,11, SOB=0.2222, sym_or=3.80`).
    /// - `C14-D4` FFPE unilateral hotspot deamination artifact (`SOB=1.0`, `af1=0, af2=5`).
    #[test]
    fn issue_233_hotspot_ref_normalized_orientation_bias_exemption_single_and_paired() {
        use crate::config::{OrientationBiasConfig, COMPAT_OFF};
        use crate::hotspot::HotspotConfig;
        use crate::orientation::{
            evaluate_learned_obp, SampleOrientationAggregator, DEFAULT_LEARNED_MAX_FDR,
        };

        let make_snv = |pos: i32,
                        ref_a: &str,
                        alt_a: &str,
                        dp: i32,
                        vd: i32,
                        rf1: i32,
                        rf2: i32,
                        af1: i32,
                        af2: i32,
                        is_hotspot: bool| {
            let mut v = Variant::new();
            v.description = alt_a.to_string();
            v.var_type = "SNV".to_string();
            v.start_pos = pos;
            v.end_pos = pos;
            v.ref_allele = ref_a.to_string();
            v.var_allele = alt_a.to_string();
            v.total_pos_cov = dp;
            v.pos_coverage = vd;
            v.hicnt = vd;
            v.hicov = dp;
            let ref_tot = dp.saturating_sub(vd);
            v.ref_fwd_cov = ref_tot / 2;
            v.ref_rev_cov = ref_tot - v.ref_fwd_cov;
            v.fwd = vd / 2;
            v.rev = vd - v.fwd;
            v.bias = "2;2".to_string();
            v.frequency = (vd as f64) / (dp.max(1) as f64);
            v.hi_freq = v.frequency;
            v.mean_position = 35.0;
            v.pstd = true;
            v.mean_quality = 38.0;
            v.qstd = true;
            v.mean_mapping_quality = 60.0;
            v.hq_lq_ratio = 10.0;
            v.nm = 1.0;
            v.ref_f1r2 = rf1;
            v.ref_f2r1 = rf2;
            v.f1r2 = af1;
            v.f2r1 = af2;
            v.is_hotspot = is_hotspot;
            v
        };

        let make_wt_normal = |pos: i32, ref_a: &str| {
            let mut n = Variant::new();
            n.start_pos = pos;
            n.end_pos = pos;
            n.ref_allele = ref_a.to_string();
            n.var_allele = ref_a.to_string();
            n.total_pos_cov = 200;
            n.pos_coverage = 0;
            n.ref_fwd_cov = 100;
            n.ref_rev_cov = 100;
            n.ref_f1r2 = 100;
            n.ref_f2r1 = 100;
            n
        };

        let make_sv =
            |v: &Variant, pos: i32, ref_a: &str| crate::postprocess::somatic::SomaticVariant {
                variant1: v.clone(),
                variant2: Some(make_wt_normal(pos, ref_a)),
                status: "StrongSomatic".to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: false,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            };

        // Fit a realistic sample-adaptive NetAsym prior where unilateral F2R1 G>A, F1R2 T>C,
        // and F1R2 A>G background artifacts exist so `evaluate_learned_obp` genuinely fires on
        // all three real-data loci prior to the hotspot exemption check.
        let mut agg = SampleOrientationAggregator::new();
        for _ in 0..40 {
            agg.observe_snv(b'G', b'A', 1000, 1000, 0, 5, false);
            agg.observe_snv(b'T', b'C', 1000, 1000, 5, 0, false);
            agg.observe_snv(b'A', b'G', 1000, 1000, 5, 0, false);
        }
        let priors = agg.fit();

        // Precondition check: Learned NetAsym OB genuinely fires on all 4 real-data cases before exemption.
        let (pik3ca_obp_learned, pik3ca_fires_learned) = evaluate_learned_obp(
            &priors,
            "G",
            "A",
            13_774,
            13_587,
            14,
            38,
            false,
            DEFAULT_LEARNED_MAX_FDR,
            true,
        );
        assert!(
            pik3ca_fires_learned,
            "precondition: PIK3CA E545K must fire raw learned OB (OBP={pik3ca_obp_learned})"
        );
        assert!(
            evaluate_learned_obp(
                &priors,
                "T",
                "C",
                2245,
                4345,
                11,
                3,
                false,
                DEFAULT_LEARNED_MAX_FDR,
                true,
            )
            .1,
            "precondition: C06-D2 chr2:25234361 T>C must fire raw learned OB"
        );
        assert!(
            evaluate_learned_obp(
                &priors,
                "A",
                "G",
                2154,
                12_840,
                7,
                11,
                false,
                DEFAULT_LEARNED_MAX_FDR,
                true,
            )
            .1,
            "precondition: C06-D2 chr9:5070009 A>G must fire raw learned OB"
        );
        assert!(
            evaluate_learned_obp(
                &priors,
                "G",
                "A",
                107,
                12,
                0,
                5,
                false,
                DEFAULT_LEARNED_MAX_FDR,
                true,
            )
            .1,
            "precondition: C14-D4 FFPE unilateral hotspot must fire raw learned OB"
        );

        let fixed_ob_020 =
            crate::config::parse_orientation_bias_spec("0.10:0.20:0.01").expect("valid fixed spec");
        let make_cfg =
            |ob: OrientationBiasConfig, hotspot: bool, pass_only: bool, paired: bool| Config {
                sample: if paired {
                    "HD780_T|HD780_N".to_string()
                } else {
                    "HD780_0.1pct".to_string()
                },
                bam: if paired {
                    "t.bam|n.bam".to_string()
                } else {
                    "t.bam".to_string()
                },
                freq: 0.001,
                af_threshold: 0.001,
                compat: COMPAT_OFF,
                orientation_bias: Some(ob),
                hotspot: hotspot.then(HotspotConfig::builtin),
                vcf_pass_only: pass_only,
                ..Config::default()
            };

        // 1. C07-D1 HD780 0.1% PIK3CA E545K (`chr3:179218303 G>A`, DP=29854, VD=55,
        //    F1R2=13774,14, F2R1=13587,38, SOB=0.4615, OR=2.75):
        //    PASS with `--hotspot` (preserving OBP/SOB/F1R2/F2R1), OrientationBias without `--hotspot`
        //    across Single & Paired, Learned & Fixed, plus `--pass-only` retention.
        let reg_chr3 = Region {
            chr: "chr3".to_string(),
            start: crate::types::Pos1(179_218_200),
            end: crate::types::Pos1(179_218_400),
            gene: "PIK3CA".to_string(),
            amplicon: None,
        };
        let pik3ca = make_snv(
            179_218_303,
            "G",
            "A",
            29_854,
            55,
            13_774,
            13_587,
            14,
            38,
            true,
        );
        let sv_pik3ca = make_sv(&pik3ca, 179_218_303, "G");

        let mut scratch = String::new();
        let expected_obp_learned_tok = {
            let mut s = String::from(";OBP=");
            push_stripped_compat(&mut s, pik3ca_obp_learned, 5, true);
            s.push_str(";SOB=0.4615;");
            s
        };

        // 1a. Single + Learned:
        let cfg_s_learn_hs = make_cfg(OrientationBiasConfig::learned(), true, false, false);
        let SingleVcfEvent::Record(mut s_learn_hs) =
            build_single_vcf_event(&mut scratch, &pik3ca, &reg_chr3, &cfg_s_learn_hs, None)
        else {
            panic!("expected Record for PIK3CA Single+Learned+--hotspot");
        };
        assert!(s_learn_hs.is_hotspot());
        s_learn_hs.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
        assert_eq!(
            s_learn_hs.filter_str(),
            "PASS",
            "PIK3CA E545K Single+Learned+--hotspot must be PASS: {}",
            s_learn_hs.as_str()
        );
        assert!(s_learn_hs.pre_cluster_empty());
        assert!(
            s_learn_hs.as_str().contains(&expected_obp_learned_tok),
            "must preserve patched OBP & SOB: {}",
            s_learn_hs.as_str()
        );
        assert!(
            s_learn_hs.as_str().ends_with(":13774,14:13587,38"),
            "must preserve F1R2/F2R1: {}",
            s_learn_hs.as_str()
        );

        // Single + Learned without `--hotspot` (even with `variant.is_hotspot == true`!):
        let cfg_s_learn_nohs = make_cfg(OrientationBiasConfig::learned(), false, false, false);
        let SingleVcfEvent::Record(mut s_learn_nohs) =
            build_single_vcf_event(&mut scratch, &pik3ca, &reg_chr3, &cfg_s_learn_nohs, None)
        else {
            panic!("expected Record for PIK3CA Single+Learned no-hotspot");
        };
        assert!(
            !s_learn_nohs.is_hotspot(),
            "config.hotspot == None must force SingleVcfRecord::is_hotspot() == false"
        );
        s_learn_nohs.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
        assert_eq!(s_learn_nohs.filter_str(), "OrientationBias");
        assert!(!s_learn_nohs.pre_cluster_empty());

        // Single + Learned + `--pass-only`:
        let cfg_s_learn_hs_po = make_cfg(OrientationBiasConfig::learned(), true, true, false);
        let SingleVcfEvent::Record(mut s_learn_hs_po) =
            build_single_vcf_event(&mut scratch, &pik3ca, &reg_chr3, &cfg_s_learn_hs_po, None)
        else {
            panic!("expected Record for PIK3CA Single+Learned+--hotspot+--pass-only");
        };
        s_learn_hs_po.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
        let mut s_streamer = SingleRecordStreamer::from_config(&cfg_s_learn_hs_po);
        let mut s_po_lines = Vec::new();
        s_streamer
            .push_event(SingleVcfEvent::Record(s_learn_hs_po), |l| {
                s_po_lines.push(l.to_string());
                Ok(())
            })
            .unwrap();
        s_streamer
            .finish(|l| {
                s_po_lines.push(l.to_string());
                Ok(())
            })
            .unwrap();
        assert_eq!(
            s_po_lines.len(),
            1,
            "Single+Learned+--hotspot+--pass-only must retain PIK3CA E545K"
        );

        // 1b. Paired + Learned:
        let cfg_p_learn_hs = make_cfg(OrientationBiasConfig::learned(), true, false, true);
        let mut p_learn_hs = format_paired_vcf_record(&sv_pik3ca, "chr3", &cfg_p_learn_hs);
        assert!(p_learn_hs.is_hotspot);
        p_learn_hs.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
        assert_eq!(
            p_learn_hs.filter_str(),
            "PASS",
            "PIK3CA E545K Paired+Learned+--hotspot must be PASS: {}",
            p_learn_hs.as_str()
        );
        assert!(p_learn_hs.as_str().contains(&expected_obp_learned_tok));
        assert!(p_learn_hs.as_str().contains(":13774,14:13587,38\t"));
        assert_eq!(
            finish_paired_records_with_pass_only(vec![p_learn_hs], 0, true).len(),
            1,
            "Paired+Learned+--hotspot+--pass-only must retain PIK3CA E545K"
        );

        let cfg_p_learn_nohs = make_cfg(OrientationBiasConfig::learned(), false, false, true);
        let mut p_learn_nohs = format_paired_vcf_record(&sv_pik3ca, "chr3", &cfg_p_learn_nohs);
        assert!(
            !p_learn_nohs.is_hotspot,
            "config.hotspot == None must force PairedVcfRecord.is_hotspot == false"
        );
        p_learn_nohs.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
        assert_eq!(p_learn_nohs.filter_str(), "OrientationBias");
        assert!(
            finish_paired_records_with_pass_only(vec![p_learn_nohs], 0, true).is_empty(),
            "Paired+Learned without --hotspot under --pass-only must drop PIK3CA E545K"
        );

        // 1c. Single + Fixed (and `--pass-only`):
        let cfg_s_fix_nohs = make_cfg(fixed_ob_020, false, false, false);
        let cfg_s_fix_hs = make_cfg(fixed_ob_020, true, false, false);
        let ob_nohs = evaluate_orientation_bias(&pik3ca, &cfg_s_fix_nohs);
        let ob_hs = evaluate_orientation_bias(&pik3ca, &cfg_s_fix_hs);
        assert!(ob_nohs.fires, "PIK3CA Fixed without --hotspot must fire");
        assert!(!ob_hs.fires, "PIK3CA Fixed with --hotspot must be exempt");
        assert_eq!(ob_hs.sob_r, 0.4615);
        assert_eq!(
            ob_hs.obp_r, ob_nohs.obp_r,
            "exempt hotspot must preserve exact OBP value"
        );
        assert!(orientation_bias_fires(&pik3ca, &cfg_s_fix_nohs));
        assert!(!orientation_bias_fires(&pik3ca, &cfg_s_fix_hs));

        let SingleVcfEvent::Record(s_fix_nohs) =
            build_single_vcf_event(&mut scratch, &pik3ca, &reg_chr3, &cfg_s_fix_nohs, None)
        else {
            panic!("expected Record");
        };
        assert_eq!(s_fix_nohs.filter_str(), "OrientationBias");
        let SingleVcfEvent::Record(s_fix_hs) =
            build_single_vcf_event(&mut scratch, &pik3ca, &reg_chr3, &cfg_s_fix_hs, None)
        else {
            panic!("expected Record");
        };
        assert_eq!(s_fix_hs.filter_str(), "PASS");
        let expected_obp_fixed_tok = {
            let mut s = String::from(";OBP=");
            push_stripped_compat(&mut s, ob_nohs.obp_r, 5, true);
            s.push_str(";SOB=0.4615;");
            s
        };
        assert!(s_fix_hs.as_str().contains(&expected_obp_fixed_tok));
        assert!(s_fix_hs.as_str().ends_with(":13774,14:13587,38"));

        let cfg_s_fix_nohs_po = make_cfg(fixed_ob_020, false, true, false);
        let cfg_s_fix_hs_po = make_cfg(fixed_ob_020, true, true, false);
        assert_eq!(
            build_single_vcf_event(&mut scratch, &pik3ca, &reg_chr3, &cfg_s_fix_nohs_po, None),
            SingleVcfEvent::Skip
        );
        let SingleVcfEvent::Record(s_fix_hs_po) =
            build_single_vcf_event(&mut scratch, &pik3ca, &reg_chr3, &cfg_s_fix_hs_po, None)
        else {
            panic!("Single+Fixed+--hotspot+--pass-only must retain PIK3CA E545K");
        };
        assert_eq!(s_fix_hs_po.filter_str(), "PASS");
        assert!(s_fix_hs_po.is_hotspot());
        assert!(s_fix_hs_po.as_str().contains(&expected_obp_fixed_tok));
        assert!(s_fix_hs_po.as_str().ends_with(":13774,14:13587,38"));

        // 1d. Paired + Fixed (and `--pass-only`):
        let cfg_p_fix_nohs = make_cfg(fixed_ob_020, false, false, true);
        let cfg_p_fix_hs = make_cfg(fixed_ob_020, true, false, true);
        let p_fix_nohs = format_paired_vcf_record(&sv_pik3ca, "chr3", &cfg_p_fix_nohs);
        let p_fix_hs = format_paired_vcf_record(&sv_pik3ca, "chr3", &cfg_p_fix_hs);
        assert_eq!(p_fix_nohs.filter_str(), "OrientationBias");
        assert_eq!(p_fix_hs.filter_str(), "PASS");
        assert!(p_fix_hs.as_str().contains(&expected_obp_fixed_tok));
        assert!(p_fix_hs.as_str().contains(":13774,14:13587,38\t"));
        assert!(finish_paired_records_with_pass_only(vec![p_fix_nohs], 0, true).is_empty());
        assert_eq!(
            finish_paired_records_with_pass_only(vec![p_fix_hs], 0, true).len(),
            1
        );

        // 2. C06-D2 HD829 3.13% ref-skewed non-truth hotspot FPs:
        //    - chr2:25234361 T>C (`F1R2=2245,11, F2R1=4345,3, SOB=0.5714, OR=7.10`)
        //    - chr9:5070009  A>G (`F1R2=2154,7,  F2R1=12840,11, SOB=0.2222, OR=3.80`)
        //    MUST STILL get `FILTER=OrientationBias` even with `--hotspot`!
        let ref_skewed_fps = [
            (
                "chr2", 25_234_361, "T", "C", 6604, 14, 2245, 4345, 11, 3, "DNMT3A",
            ),
            (
                "chr9", 5_070_009, "A", "G", 15_012, 18, 2154, 12_840, 7, 11, "JAK2",
            ),
        ];
        for (chr, pos, ref_a, alt_a, dp, vd, rf1, rf2, af1, af2, gene) in ref_skewed_fps {
            let reg = Region {
                chr: chr.to_string(),
                start: crate::types::Pos1((pos as u32) - 50),
                end: crate::types::Pos1((pos as u32) + 50),
                gene: gene.to_string(),
                amplicon: None,
            };
            let v = make_snv(pos, ref_a, alt_a, dp, vd, rf1, rf2, af1, af2, true);
            let sv = make_sv(&v, pos, ref_a);

            // Single + Learned + `--hotspot`:
            let SingleVcfEvent::Record(mut s_fp) =
                build_single_vcf_event(&mut scratch, &v, &reg, &cfg_s_learn_hs, None)
            else {
                panic!("expected Record for ref-skewed FP {chr}:{pos}");
            };
            s_fp.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
            assert_eq!(
                s_fp.filter_str(),
                "OrientationBias",
                "ref-skewed FP {chr}:{pos} must remain OrientationBias in Single+Learned+--hotspot"
            );
            assert!(!s_fp.pre_cluster_empty());

            // Paired + Learned + `--hotspot`:
            let mut p_fp = format_paired_vcf_record(&sv, chr, &cfg_p_learn_hs);
            p_fp.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
            assert_eq!(
                p_fp.filter_str(),
                "OrientationBias",
                "ref-skewed FP {chr}:{pos} must remain OrientationBias in Paired+Learned+--hotspot"
            );

            // Single + Fixed + `--hotspot` + `--pass-only`:
            assert!(evaluate_orientation_bias(&v, &cfg_s_fix_hs).fires);
            assert!(orientation_bias_fires(&v, &cfg_s_fix_hs));
            assert_eq!(
                build_single_vcf_event(&mut scratch, &v, &reg, &cfg_s_fix_hs_po, None),
                SingleVcfEvent::Skip,
                "ref-skewed FP {chr}:{pos} must be skipped under Fixed+--hotspot+--pass-only"
            );

            // Paired + Fixed + `--hotspot`:
            let p_fp_fix = format_paired_vcf_record(&sv, chr, &cfg_p_fix_hs);
            assert_eq!(p_fp_fix.filter_str(), "OrientationBias");
        }

        // 3. C14-D4 FFPE unilateral hotspot (`SOB=1.0`, `af1=0, af2=5`) & `rf1 == 0`:
        //    MUST STILL get `FILTER=OrientationBias` even with `--hotspot`!
        let reg_chr12 = Region {
            chr: "chr12".to_string(),
            start: crate::types::Pos1(6_983_500),
            end: crate::types::Pos1(6_983_800),
            gene: "C14_D4_FFPE".to_string(),
            amplicon: None,
        };
        let ffpe_unilat = make_snv(6_983_641, "G", "A", 124, 5, 107, 12, 0, 5, true);
        let sv_ffpe = make_sv(&ffpe_unilat, 6_983_641, "G");
        assert!(evaluate_orientation_bias(&ffpe_unilat, &cfg_s_fix_hs).fires);
        assert!(orientation_bias_fires(&ffpe_unilat, &cfg_s_fix_hs));
        let SingleVcfEvent::Record(mut s_ffpe) = build_single_vcf_event(
            &mut scratch,
            &ffpe_unilat,
            &reg_chr12,
            &cfg_s_learn_hs,
            None,
        ) else {
            panic!("expected Record");
        };
        s_ffpe.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
        assert_eq!(s_ffpe.filter_str(), "OrientationBias");
        let mut p_ffpe = format_paired_vcf_record(&sv_ffpe, "chr12", &cfg_p_learn_hs);
        p_ffpe.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
        assert_eq!(p_ffpe.filter_str(), "OrientationBias");

        // Zero ref orientation (`rf1 == 0`) with bilateral alt counts still gets OrientationBias!
        let rf1_zero = make_snv(179_218_303, "G", "A", 500, 12, 0, 488, 4, 8, true);
        assert!(
            evaluate_orientation_bias(&rf1_zero, &cfg_s_fix_hs).fires,
            "rf1 == 0 must NOT be exempted in Fixed mode"
        );
        assert!(orientation_bias_fires(&rf1_zero, &cfg_s_fix_hs));
        let SingleVcfEvent::Record(mut s_rf1_zero) =
            build_single_vcf_event(&mut scratch, &rf1_zero, &reg_chr3, &cfg_s_learn_hs, None)
        else {
            panic!("expected Record");
        };
        s_rf1_zero.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
        // If learned OB fires on rf1==0, it must not be exempted:
        if evaluate_learned_obp(
            &priors,
            "G",
            "A",
            0,
            488,
            4,
            8,
            false,
            DEFAULT_LEARNED_MAX_FDR,
            true,
        )
        .1
        {
            assert_eq!(s_rf1_zero.filter_str(), "OrientationBias");
        }

        // 4. Negative signed `i32` counts (`f1r2 = -1`, `ref_f1r2 = -1`) safely clamp to `0`
        //    and NEVER wrap to `u32::MAX`:
        let neg_af1 = make_snv(6_983_641, "G", "A", 124, 5, 107, 12, -1, 5, true);
        let ob_neg_af1 = evaluate_orientation_bias(&neg_af1, &cfg_s_fix_hs);
        assert_eq!(
            ob_neg_af1.sob_r, 1.0,
            "f1r2 = -1 must clamp to 0 (SOB=1.0), never wrap to u32::MAX"
        );
        assert!(ob_neg_af1.fires);
        assert!(orientation_bias_fires(&neg_af1, &cfg_s_fix_hs));

        let neg_rf1 = make_snv(179_218_303, "G", "A", 500, 12, -1, 488, 4, 8, true);
        let ob_neg_rf1 = evaluate_orientation_bias(&neg_rf1, &cfg_s_fix_hs);
        assert_eq!(
            ob_neg_rf1.obp_r,
            evaluate_orientation_bias(&rf1_zero, &cfg_s_fix_hs).obp_r,
            "ref_f1r2 = -1 must clamp to 0 and match rf1 == 0 exactly"
        );
        assert!(
            ob_neg_rf1.fires,
            "ref_f1r2 = -1 must clamp to 0 and NOT be exempted"
        );
        assert!(orientation_bias_fires(&neg_rf1, &cfg_s_fix_hs));

        // 5. Direct helper boundary checks (`min_minor=2`, `SOB < 0.80`, `sym_or < 3.5`, `rf1/rf2 > 0`,
        //    `active_hotspot`) + `--pass-only` constructor flag gating (`config.hotspot == None` -> `is_hotspot() == false`):
        assert!(hotspot_exempt_from_orientation_bias(
            true, 13_774, 13_587, 14, 38, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            false, 13_774, 13_587, 14, 38, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 2245, 4345, 11, 3, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 2154, 12_840, 7, 11, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 12, 107, 0, 5, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 1000, 1000, 1, 5, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 0, 1000, 4, 8, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 1000, 0, 4, 8, true
        ));
        // Exact SOB == 0.80 rejected even at sym_or == 1.0; SOB = 15/19 (0.7895) exempted:
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 1000, 9000, 2, 18, true
        ));
        assert!(hotspot_exempt_from_orientation_bias(
            true, 1000, 8500, 2, 17, true
        ));
        // Exact sym_or == 3.5 rejected (including inputs where IEEE-754 float triple division
        // drifts to 3.4999999999999996); sym_or = 3.4965 exempted:
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 1000, 1000, 7, 2, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 5, 5, 7, 2, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 5, 5, 2, 7, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 5, 10, 7, 4, true
        ));
        assert!(!hotspot_exempt_from_orientation_bias(
            true, 10, 5, 4, 7, true
        ));
        assert!(hotspot_exempt_from_orientation_bias(
            true, 1001, 1000, 7, 2, true
        ));

        // `filter_variant` parity with `build_single_vcf_event` for PIK3CA Fixed mode:
        assert_eq!(
            filter_variant(&pik3ca, &cfg_s_fix_nohs, 0, None, 1.0, "1.0"),
            vec!["OrientationBias"]
        );
        assert!(filter_variant(&pik3ca, &cfg_s_fix_hs, 0, None, 1.0, "1.0").is_empty());

        // `--pass-only` fast-path constructor (`:3253`) also gates `is_hotspot()` on `config.hotspot.is_some()`:
        let mut pik3ca_bal = pik3ca.clone();
        pik3ca_bal.f1r2 = 26;
        pik3ca_bal.f2r1 = 26;
        let SingleVcfEvent::Record(s_po_nohs) = build_single_vcf_event(
            &mut scratch,
            &pik3ca_bal,
            &reg_chr3,
            &cfg_s_fix_nohs_po,
            None,
        ) else {
            panic!("expected Record for balanced PIK3CA under --pass-only without --hotspot");
        };
        assert!(
            !s_po_nohs.is_hotspot(),
            "--pass-only constructor must force is_hotspot() == false when config.hotspot == None"
        );
    }

    #[test]
    fn issue_233_compat_v1_3_hotspot_orientation_bias_exemption_and_default_untouched() {
        use crate::config::{OrientationBiasConfig, COMPAT_V1_3};
        use crate::hotspot::HotspotConfig;
        use crate::orientation::{
            evaluate_learned_obp, SampleOrientationAggregator, DEFAULT_LEARNED_MAX_FDR,
        };

        let make_snv = |pos: i32,
                        ref_a: &str,
                        alt_a: &str,
                        dp: i32,
                        vd: i32,
                        rf1: i32,
                        rf2: i32,
                        af1: i32,
                        af2: i32,
                        is_hotspot: bool| {
            let mut v = Variant::new();
            v.description = alt_a.to_string();
            v.var_type = "SNV".to_string();
            v.start_pos = pos;
            v.end_pos = pos;
            v.ref_allele = ref_a.to_string();
            v.var_allele = alt_a.to_string();
            v.total_pos_cov = dp;
            v.pos_coverage = vd;
            v.hicnt = vd;
            v.hicov = dp;
            let ref_tot = dp.saturating_sub(vd);
            v.ref_fwd_cov = ref_tot / 2;
            v.ref_rev_cov = ref_tot - v.ref_fwd_cov;
            v.fwd = vd / 2;
            v.rev = vd - v.fwd;
            v.bias = "2;2".to_string();
            v.frequency = (vd as f64) / (dp.max(1) as f64);
            v.hi_freq = v.frequency;
            v.mean_position = 35.0;
            v.pstd = true;
            v.mean_quality = 38.0;
            v.qstd = true;
            v.mean_mapping_quality = 60.0;
            v.hq_lq_ratio = 10.0;
            v.nm = 1.0;
            v.ref_f1r2 = rf1;
            v.ref_f2r1 = rf2;
            v.f1r2 = af1;
            v.f2r1 = af2;
            v.is_hotspot = is_hotspot;
            v
        };

        let make_sv = |v: &Variant, pos: i32, ref_a: &str| {
            let mut n = Variant::new();
            n.start_pos = pos;
            n.end_pos = pos;
            n.ref_allele = ref_a.to_string();
            n.var_allele = ref_a.to_string();
            n.total_pos_cov = 200;
            n.pos_coverage = 0;
            n.ref_fwd_cov = 100;
            n.ref_rev_cov = 100;
            n.ref_f1r2 = 100;
            n.ref_f2r1 = 100;
            crate::postprocess::somatic::SomaticVariant {
                variant1: v.clone(),
                variant2: Some(n),
                status: "StrongSomatic".to_string(),
                sv1: String::new(),
                sv2: String::new(),
                end_is_variant2: false,
                tumor_amplicon: None,
                normal_amplicon: None,
                v2_ref_variant: None,
            }
        };

        let mut agg = SampleOrientationAggregator::new();
        for _ in 0..40 {
            agg.observe_snv(b'G', b'A', 1000, 1000, 0, 5, false);
            agg.observe_snv(b'T', b'C', 1000, 1000, 5, 0, false);
        }
        let priors = agg.fit();

        let fixed_ob =
            crate::config::parse_orientation_bias_spec("0.10:0.20:0.01").expect("valid fixed spec");
        let make_cfg = |ob: Option<OrientationBiasConfig>, hotspot: bool, paired: bool| Config {
            sample: if paired {
                "S_T|S_N".to_string()
            } else {
                "S_T".to_string()
            },
            bam: if paired {
                "t.bam|n.bam".to_string()
            } else {
                "t.bam".to_string()
            },
            freq: 0.001,
            af_threshold: 0.001,
            compat: COMPAT_V1_3,
            orientation_bias: ob,
            hotspot: hotspot.then(HotspotConfig::builtin),
            ..Config::default()
        };

        let reg = Region {
            chr: "chr3".to_string(),
            start: crate::types::Pos1(179_218_200),
            end: crate::types::Pos1(179_218_400),
            gene: "PIK3CA".to_string(),
            amplicon: None,
        };
        let mut scratch = String::new();

        // (a) Active `--hotspot` + `--orientation-bias` (Fixed & Learned, Single & Paired)
        //     under `COMPAT_V1_3`:
        //     - Exempts non-extreme ref-normalized hotspots (`min(af1,af2) >= 2`, `SOB < 0.80`,
        //       exact u128 `sym_OR < 7/2`): PIK3CA E545K (`OR=2.75`) and exact sub-boundary
        //       (`rf1=10000, rf2=10001, af1=10, af2=35`, `sym_OR = 350000/100010 < 7/2`).
        //     - Still fires `OrientationBias` on exact `sym_OR == 7/2` (`rf1=10000, rf2=10000,
        //       af1=10, af2=35`), ref-skewed FP (`OR=7.10`), and extreme unilateral FFPE (`SOB=1.0`).
        let exempt_cases = [
            make_snv(
                179_218_303,
                "G",
                "A",
                29_854,
                55,
                13_774,
                13_587,
                14,
                38,
                true,
            ),
            make_snv(
                179_218_304,
                "G",
                "A",
                20_046,
                45,
                10_000,
                10_001,
                10,
                35,
                true,
            ),
        ];
        let fire_cases = [
            // Exact u128 sym_OR == 7/2 boundary (must fire, NOT exempt)
            make_snv(
                179_218_305,
                "G",
                "A",
                20_045,
                45,
                10_000,
                10_000,
                10,
                35,
                true,
            ),
            // Ref-skewed non-truth FP (OR=7.10)
            make_snv(179_218_306, "T", "C", 6_604, 14, 2_245, 4_345, 11, 3, true),
            // Extreme unilateral FFPE artifact (af1=0, SOB=1.0)
            make_snv(179_218_307, "G", "A", 124, 5, 107, 12, 0, 5, true),
        ];

        let cfg_s_fix_hs = make_cfg(Some(fixed_ob), true, false);
        let cfg_s_fix_nohs = make_cfg(Some(fixed_ob), false, false);
        let cfg_p_fix_hs = make_cfg(Some(fixed_ob), true, true);
        let cfg_s_learn_hs = make_cfg(Some(OrientationBiasConfig::learned()), true, false);
        let cfg_s_learn_nohs = make_cfg(Some(OrientationBiasConfig::learned()), false, false);
        let cfg_p_learn_hs = make_cfg(Some(OrientationBiasConfig::learned()), true, true);

        for v in &exempt_cases {
            let sv = make_sv(v, v.start_pos, &v.ref_allele);
            assert!(
                evaluate_learned_obp(
                    &priors,
                    &v.ref_allele,
                    &v.var_allele,
                    v.ref_f1r2 as u32,
                    v.ref_f2r1 as u32,
                    v.f1r2 as u32,
                    v.f2r1 as u32,
                    false,
                    DEFAULT_LEARNED_MAX_FDR,
                    true,
                )
                .1,
                "precondition: raw learned OB must fire before exemption at pos {}",
                v.start_pos
            );
            // Fixed (Single & Paired)
            assert!(evaluate_orientation_bias(v, &cfg_s_fix_nohs).fires);
            assert!(!evaluate_orientation_bias(v, &cfg_s_fix_hs).fires);
            assert!(!orientation_bias_fires(v, &cfg_s_fix_hs));
            let SingleVcfEvent::Record(s_fix) =
                build_single_vcf_event(&mut scratch, v, &reg, &cfg_s_fix_hs, None)
            else {
                panic!("expected Record for COMPAT_V1_3 Single+Fixed+--hotspot");
            };
            assert_eq!(s_fix.filter_str(), "PASS");
            assert!(s_fix.as_str().contains(";OBP="));
            assert!(s_fix.as_str().contains(";SOB="));
            let p_fix = format_paired_vcf_record(&sv, "chr3", &cfg_p_fix_hs);
            assert_eq!(p_fix.filter_str(), "PASS");

            // Learned (Single & Paired)
            let SingleVcfEvent::Record(mut s_learn) =
                build_single_vcf_event(&mut scratch, v, &reg, &cfg_s_learn_hs, None)
            else {
                panic!("expected Record for COMPAT_V1_3 Single+Learned+--hotspot");
            };
            s_learn.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
            assert_eq!(s_learn.filter_str(), "PASS");

            let SingleVcfEvent::Record(mut s_learn_nohs) =
                build_single_vcf_event(&mut scratch, v, &reg, &cfg_s_learn_nohs, None)
            else {
                panic!("expected Record for COMPAT_V1_3 Single+Learned without --hotspot");
            };
            s_learn_nohs.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
            assert_eq!(s_learn_nohs.filter_str(), "OrientationBias");

            let mut p_learn = format_paired_vcf_record(&sv, "chr3", &cfg_p_learn_hs);
            p_learn.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
            assert_eq!(p_learn.filter_str(), "PASS");
        }

        for v in &fire_cases {
            let sv = make_sv(v, v.start_pos, &v.ref_allele);
            // Fixed (Single & Paired) still fire
            assert!(evaluate_orientation_bias(v, &cfg_s_fix_hs).fires);
            assert!(orientation_bias_fires(v, &cfg_s_fix_hs));
            let SingleVcfEvent::Record(s_fix) =
                build_single_vcf_event(&mut scratch, v, &reg, &cfg_s_fix_hs, None)
            else {
                panic!("expected Record for COMPAT_V1_3 fire case");
            };
            assert_eq!(s_fix.filter_str(), "OrientationBias");
            let p_fix = format_paired_vcf_record(&sv, "chr3", &cfg_p_fix_hs);
            assert_eq!(p_fix.filter_str(), "OrientationBias");

            // Learned (Single & Paired) still fire
            let SingleVcfEvent::Record(mut s_learn) =
                build_single_vcf_event(&mut scratch, v, &reg, &cfg_s_learn_hs, None)
            else {
                panic!("expected Record for COMPAT_V1_3 Learned fire case");
            };
            s_learn.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
            assert_eq!(s_learn.filter_str(), "OrientationBias");
            let mut p_learn = format_paired_vcf_record(&sv, "chr3", &cfg_p_learn_hs);
            p_learn.patch_learned_orientation_bias(&priors, DEFAULT_LEARNED_MAX_FDR, true);
            assert_eq!(p_learn.filter_str(), "OrientationBias");
        }

        // (b) Default `COMPAT_V1_3` without `--hotspot` and without `--orientation-bias`
        //     is completely untouched (no OBP/SOB/F1R2/F2R1/HOTSPOT/OrientationBias emitted,
        //     and `v.is_hotspot` has zero effect on emitted Single or Paired VCF lines).
        let cfg_s_default = make_cfg(None, false, false);
        let cfg_p_default = make_cfg(None, false, true);
        for v_hs in exempt_cases.iter().chain(fire_cases.iter()) {
            let mut v_plain = v_hs.clone();
            v_plain.is_hotspot = false;
            assert!(!evaluate_orientation_bias(v_hs, &cfg_s_default).fires);
            assert!(!orientation_bias_fires(v_hs, &cfg_s_default));

            let SingleVcfEvent::Record(s_with_flag) =
                build_single_vcf_event(&mut scratch, v_hs, &reg, &cfg_s_default, None)
            else {
                panic!("expected Record for default COMPAT_V1_3 single");
            };
            let SingleVcfEvent::Record(s_without_flag) =
                build_single_vcf_event(&mut scratch, &v_plain, &reg, &cfg_s_default, None)
            else {
                panic!("expected Record for default COMPAT_V1_3 single plain");
            };
            assert_eq!(s_with_flag.filter_str(), "PASS");
            assert!(!s_with_flag.is_hotspot());
            assert_eq!(s_with_flag.as_str(), s_without_flag.as_str());
            assert!(!s_with_flag.as_str().contains("OBP="));
            assert!(!s_with_flag.as_str().contains("SOB="));
            assert!(!s_with_flag.as_str().contains("HOTSPOT"));
            assert!(!s_with_flag.as_str().contains("F1R2"));

            let sv_hs = make_sv(v_hs, v_hs.start_pos, &v_hs.ref_allele);
            let sv_plain = make_sv(&v_plain, v_plain.start_pos, &v_plain.ref_allele);
            let p_with_flag = format_paired_vcf_record(&sv_hs, "chr3", &cfg_p_default);
            let p_without_flag = format_paired_vcf_record(&sv_plain, "chr3", &cfg_p_default);
            assert_eq!(p_with_flag.filter_str(), "PASS");
            assert!(!p_with_flag.is_hotspot);
            assert_eq!(p_with_flag.as_str(), p_without_flag.as_str());
            assert!(!p_with_flag.as_str().contains("OBP="));
            assert!(!p_with_flag.as_str().contains("HOTSPOT"));
        }

        // Switch #61 (`hi_check_bounded_by_af`) boundary assertions: exact 0.5 cutoff,
        // NaN/non-positive guards, and `dp < thr.min_depth && !hi_check` filter path.
        assert!(compute_hi_check(2, 1.0, 0.25, true));
        assert!(!compute_hi_check(2, 1.0, 0.2499, true));
        assert!(!compute_hi_check(2, f64::NAN, 1.0, true));
        assert!(!compute_hi_check(2, 1.0, f64::NAN, true));
        assert!(!compute_hi_check(0, 1.0, 1.0, true));
        assert!(!compute_hi_check(-1, 1.0, 1.0, true));
        assert!(compute_hi_check(2, 1.0, f64::NAN, false));
        let mut cfg_hi = Config::default();
        cfg_hi.vcf_min_depth = Some(crate::config::VcfThreshold::new(3));
        cfg_hi.vcf_min_vd = Some(crate::config::VcfThreshold::new(4));
        cfg_hi.compat = crate::config::COMPAT_V1_3;
        let mut v_hi = make_snv(16_373_691, "G", "A", 2, 1, 1, 0, 1, 0, false);
        v_hi.hicnt = 1;
        v_hi.hi_freq = 1.0;
        v_hi.frequency = 0.2;
        let thr_v13 = ValidThresholds::from_config(&cfg_hi);
        assert!(
            !has_non_fisher_valid_filter(&v_hi, &cfg_hi, &thr_v13, None),
            "COMPAT_V1_3 keeps unbounded hi_check=true bypassing min_depth/min_vd"
        );
        cfg_hi.compat = crate::config::COMPAT_OFF;
        let thr_off = ValidThresholds::from_config(&cfg_hi);
        assert!(
            has_non_fisher_valid_filter(&v_hi, &cfg_hi, &thr_off, None),
            "COMPAT_OFF bounded hi_check=false must filter when dp < min_depth"
        );
    }

    #[test]
    fn stack_filter_list_preserves_overflow_tags_in_order() {
        let labels: Vec<String> = (0..(STACK_FILTER_LIST_CAP + 4))
            .map(|i| format!("F{i}"))
            .collect();
        let mut list = StackFilterList::new();
        for lbl in &labels {
            list.push(FilterTag::Text(lbl.as_str()));
        }
        assert!(!list.is_empty());
        assert_eq!(list.to_vec_strings(), labels);
        let mut field = String::new();
        list.write_vcf_filter_field(&mut field);
        assert_eq!(field, labels.join(";"));
    }
}
