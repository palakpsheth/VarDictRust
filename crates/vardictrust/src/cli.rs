//! CLI argument parser - drop-in compatible with VarDictJava v1.8.3 and
//! `var2vcf_*.pl` flags, version-pinned `--compat=vardictjava|v1.1|v1.2|v1.3|off` profiles,
//! `--preset` clinical workflow presets (`97` CLI options), and native
//! BGZF/Tabix/CSI streaming options.
//!
//! ports Main.java / CmdParser.java / var2vcf_valid.pl / var2vcf_paired.pl

#![forbid(unsafe_code)]

use clap::Parser;

#[path = "completions_man.rs"]
pub(crate) mod completions_man;

/// Shell target for `--completions <SHELL>`.
#[derive(Copy, Clone, Debug, Eq, PartialEq, clap::ValueEnum)]
pub enum CompletionShell {
    Bash,
    Zsh,
    Fish,
}

/// VarDictJava v1.8.3 flags (CmdParser.java) with no VarDictRust implementation.
/// Must be rejected loudly (§12) before Clap sees them.
const UNSUPPORTED_FLAGS: &[&str] = &[
    "-C",           // chromosome names are just numbers (deprecated upstream)
    "-Z",           // downsampling fraction (CmdParser.java:125-127, 433-440)
    "-downsample",  // single-dash long form of -Z
    "--downsample", // long form of -Z
];

/// GNU-only `--` long flags that have no VarDictJava single-dash equivalent and would
/// otherwise collide with short options or boolean clusters.
const GNU_ONLY_LONG_FLAGS_SINGLE_DASH: &[&str] = &[
    "-pass-only",
    "-vcfpass",
    "-paired-strict",
    "-vcf-all-alleles",
    "-all-alleles",
    "-vcfall",
    "-orientation-bias",
    "-noise-model",
    "-methylation",
    "-hotspot",
    "-sv",
    "-sv-tandem-repeats",
    "-sv-blacklist",
    "-sv-rmsk",
    "-vcf-pval",
    "-min-splitreads",
    "-no-pstd-filter",
    "-vcf-af",
    "-vcf-min-depth",
    "-vcf-min-vd",
    "-vcf-qmean",
    "-vcf-mapq",
    "-vcf-pmean",
    "-vcf-sn",
    "-vcf-max-nm",
    "-vcf-gt-freq",
    "-vcf-msi",
    "-vcf-cluster-dist",
    "-no-end",
    "-noend",
    "-vcf",
    "-amplicon-single-primer",
    "-output",
    "-tbi",
    "-csi",
    "-index",
    "-stats-json",
    "-parity",
    "-compat",
    "-preset",
    "-completions",
    "-manpage",
    "-reference",
    "-bam",
    "-input",
    "-af-threshold",
    "-name",
    "-region",
    "-threads",
    "-emit-intermediate",
    "-tile-size",
    "-version",
    "-help",
];

/// Value parser for signed integer CLI options (`-P`, `-x`, `-X`, `-J`, `-j`, `-T`).
/// Rejects `"-3"` because Commons-CLI treats `-3` as the short option flag `moveIndelsTo3`,
/// leaving the preceding option missing its argument (`MissingArgumentException`).
fn parse_java_signed_i32(s: &str) -> Result<i32, String> {
    if s == "-3" {
        return Err("Missing argument for option (-3 is a flag)".to_string());
    }
    vardictrust_core::config::parse_java_number_i32(s)
}

/// Value parser for `-th` / `--threads`: maps the NUL-prefixed bare-flag sentinel
/// `"\x00all_cores"` (unreachable from NUL-terminated OS `argv`) to `usize::MAX` and
/// delegates explicit thread counts to [`vardictrust_core::config::parse_java_number_usize`].
fn parse_threads_cli_value(s: &str) -> Result<usize, String> {
    if s == "\x00all_cores" {
        return Ok(usize::MAX);
    }
    vardictrust_core::config::parse_java_number_usize(s)
}

/// Strict parser for `--vcf-pval <FLOAT>` (`var2vcf_paired.pl -P`).
/// Preserves the normalized raw CLI token for verbatim `P$PVAL` header/FILTER formatting
/// while canonicalizing signed zeros (`-0.0` / `+0.0` -> `(0.0, "0.0")`).
fn parse_vcf_pval_token(s: &str) -> Result<(f64, String), String> {
    if s == "-3" {
        return Err(format!("Invalid --vcf-pval value '{s}'"));
    }
    vardictrust_core::config::parse_vcf_pval_token(s)
}

/// Parse `-a`/`--amplicon` `"distance:overlap[:ignored...]"` exactly like
/// `CigarParser.parseCigarWithAmpCase` (`CigarParser.java:1311-1321`):
/// `split(":")[0]` via `Integer.parseInt` (strict, no whitespace) and
/// `split[1]` via `Double.parseDouble` (trims surrounding whitespace).
/// Extra colon fields are ignored. Returns `None` when either field is malformed.
///
/// Single grammar source: delegates to [`vardictrust_core::config::parse_amplicon_param`];
/// `vardictrust_core::run` re-validates `config.amplicon` in `resolve_effective_config`.
fn parse_amplicon_opt(raw: &str) -> Option<(i32, f64)> {
    vardictrust_core::config::parse_amplicon_param(raw)
}

macro_rules! def_vcf_cli_parsers {
    ($(($fn_name:ident, $flag:literal, $ty:ty, $delegate:path)),* $(,)?) => {
        $(
            fn $fn_name(s: &str) -> Result<$ty, String> {
                $delegate(s, $flag)
            }
        )*
    };
}

def_vcf_cli_parsers! {
    (parse_min_splitreads, "--min-splitreads", i32, vardictrust_core::config::parse_vcf_nonneg_i32),
    (parse_vcf_af, "--vcf-af", vardictrust_core::config::VcfThreshold<f64>, vardictrust_core::config::parse_vcf_threshold_nonneg_f64),
    (parse_vcf_min_depth, "--vcf-min-depth", vardictrust_core::config::VcfThreshold<i32>, vardictrust_core::config::parse_vcf_threshold_nonneg_i32),
    (parse_vcf_min_vd, "--vcf-min-vd", vardictrust_core::config::VcfThreshold<i32>, vardictrust_core::config::parse_vcf_threshold_nonneg_i32),
    (parse_vcf_qmean, "--vcf-qmean", vardictrust_core::config::VcfThreshold<f64>, vardictrust_core::config::parse_vcf_threshold_nonneg_f64),
    (parse_vcf_mapq, "--vcf-mapq", vardictrust_core::config::VcfThreshold<f64>, vardictrust_core::config::parse_vcf_threshold_nonneg_f64),
    (parse_vcf_pmean, "--vcf-pmean", vardictrust_core::config::VcfThreshold<f64>, vardictrust_core::config::parse_vcf_threshold_nonneg_f64),
    (parse_vcf_sn, "--vcf-sn", vardictrust_core::config::VcfThreshold<f64>, vardictrust_core::config::parse_vcf_threshold_nonneg_f64),
    (parse_vcf_max_nm, "--vcf-max-nm", vardictrust_core::config::VcfThreshold<f64>, vardictrust_core::config::parse_vcf_threshold_nonneg_f64),
    (parse_vcf_gt_freq, "--vcf-gt-freq", f64, vardictrust_core::config::parse_vcf_unit_f64),
    (parse_vcf_msi, "--vcf-msi", vardictrust_core::config::VcfThreshold<f64>, vardictrust_core::config::parse_vcf_threshold_nonneg_f64),
    (parse_vcf_cluster_dist, "--vcf-cluster-dist", vardictrust_core::config::VcfThreshold<i32>, vardictrust_core::config::parse_vcf_threshold_nonneg_i32),
}

fn is_known_single_dash_long_flag(flag: &str) -> bool {
    matches!(
        flag,
        "-th"
            | "-UN"
            | "-sp"
            | "-fisher"
            | "-chimeric"
            | "-deldupvar"
            | "-nosv"
            | "-splice"
            | "-header"
            | "-dedup"
            | "-debug"
            | "-verbose"
            | "-amplicon"
            | "-DP"
            | "-default-printer"
            | "-defaultPrinter"
            | "-adaptor"
            | "-mfreq"
            | "-nmfreq"
            | "-insert-std"
            | "-insert-size"
            | "-ref-extension"
            | "-crispr"
            | "-trim"
            | "-VS"
            | "-downsample"
    ) || flag
        .strip_prefix("-th")
        .is_some_and(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()))
}

fn is_bool_short_flag(c: char) -> bool {
    matches!(
        c,
        'H' | '?' | 'h' | 'v' | 'i' | 'p' | 'D' | 't' | '3' | 'K' | 'u' | 'U' | 'y'
    )
}

/// Inspects a single-dash short option or short-option cluster (`-<chars>`), skipping known
/// multi-char single-dash options (`-nosv`, `-nmfreq`, `-adaptor`, etc.).
/// Returns `(unsupported_short_char, consumes_mandatory_next_token)`.
fn classify_short_cluster(arg: &str) -> (Option<char>, bool) {
    let (head, has_eq) = match arg.split_once('=') {
        Some((h, _)) => (h, true),
        None => (arg, false),
    };
    let Some(rest) = head.strip_prefix('-') else {
        return (None, false);
    };
    if rest.is_empty()
        || rest.starts_with('-')
        || is_known_single_dash_long_flag(head)
        || GNU_ONLY_LONG_FLAGS_SINGLE_DASH.contains(&head)
    {
        return (None, false);
    }
    for (idx, ch) in rest.char_indices() {
        let rem_empty = rest.get(idx + ch.len_utf8()..).is_none_or(str::is_empty);
        let consumes_next = !has_eq && rem_empty;
        match ch {
            'C' => return (Some('C'), false),
            'Z' => return (Some('Z'), consumes_next),
            'G' | 'b' | 'f' | 'N' | 'R' | 'c' | 'S' | 'E' | 's' | 'e' | 'g' | 'r' | 'q' | 'Q'
            | 'P' | 'm' | 'M' | 'V' | 'L' | 'x' | 'X' | 'B' | 'o' | 'O' | 'I' | 'F' | 'w' | 'W'
            | 'A' | 'Y' | 'J' | 'j' | 'd' | 'n' | 'T' => {
                return (None, consumes_next);
            }
            'z' | 'k' | 'a' => return (None, false),
            c if is_bool_short_flag(c) => {}
            _ => return (None, false),
        }
    }
    (None, false)
}

/// Returns `true` when `arg` is an option token (without `=`) that consumes `args[i + 1]`
/// as its mandatory argument (`--compat`, `--completions`, and `--preset` only consume non-hyphen
/// tokens so missing-value typos like `--preset -G` do not swallow the next flag).
fn takes_mandatory_next_token(arg: &str, next: Option<&str>) -> bool {
    if arg.contains('=') {
        return false;
    }
    if matches!(arg, "--compat" | "--completions" | "--preset") {
        return next.is_some_and(|n| !n.starts_with('-'));
    }
    if matches!(
        arg,
        "--reference"
            | "--bam"
            | "--input"
            | "--af-threshold"
            | "--name"
            | "--region"
            | "--tile-size"
            | "-insert-size"
            | "--insert-size"
            | "-insert-std"
            | "--insert-std"
            | "-ref-extension"
            | "--ref-extension"
            | "-mfreq"
            | "--mfreq"
            | "-nmfreq"
            | "--nmfreq"
            | "-crispr"
            | "--crispr"
            | "-adaptor"
            | "--adaptor"
            | "--output"
            | "--stats-json"
            | "--sv-tandem-repeats"
            | "--sv-blacklist"
            | "--sv-rmsk"
            | "--vcf-pval"
            | "--min-splitreads"
            | "--vcf-af"
            | "--vcf-min-depth"
            | "--vcf-min-vd"
            | "--vcf-qmean"
            | "--vcf-mapq"
            | "--vcf-pmean"
            | "--vcf-sn"
            | "--vcf-max-nm"
            | "--vcf-gt-freq"
            | "--vcf-msi"
            | "--vcf-cluster-dist"
            | "-trim"
            | "--trim"
            | "-VS"
            | "--VS"
            | "-downsample"
            | "--downsample"
    ) {
        return true;
    }
    classify_short_cluster(arg).1
}

fn arg_has_region_short(arg: &str) -> bool {
    let head = arg.split_once('=').map_or(arg, |(h, _)| h);
    if arg.starts_with("--")
        || is_known_single_dash_long_flag(head)
        || GNU_ONLY_LONG_FLAGS_SINGLE_DASH.contains(&head)
    {
        return false;
    }
    let Some(rest) = head.strip_prefix('-') else {
        return false;
    };
    for ch in rest.chars() {
        if ch == 'R' {
            return true;
        }
        if !is_bool_short_flag(ch) {
            return false;
        }
    }
    false
}

fn scan_has_region(args: &[String]) -> bool {
    let mut i = 1;
    while let Some(arg) = args.get(i) {
        if arg == "--" {
            break;
        }
        if arg == "--region" || arg.starts_with("--region=") || arg_has_region_short(arg) {
            return true;
        }
        i += if takes_mandatory_next_token(arg, args.get(i + 1).map(String::as_str)) {
            2
        } else {
            1
        };
    }
    false
}

/// Splits a boolean-prefixed short option cluster whose non-boolean tail begins with `z`, `k`,
/// `a`, or `R` (e.g. `-pz`, `-pz0`, `-uz`, `-uk`, `-ua`, `-pR`) into `(bool_prefix, tail)`.
fn split_bool_prefix_cluster(arg: &str) -> Option<(&str, &str)> {
    let head = arg.split_once('=').map_or(arg, |(h, _)| h);
    if arg.starts_with("--")
        || is_known_single_dash_long_flag(head)
        || GNU_ONLY_LONG_FLAGS_SINGLE_DASH.contains(&head)
    {
        return None;
    }
    let rest = arg.strip_prefix('-')?;
    let split_idx = rest.char_indices().find_map(|(idx, c)| {
        if is_bool_short_flag(c) {
            None
        } else {
            Some(idx)
        }
    })?;
    if split_idx == 0 {
        return None;
    }
    let bool_prefix = rest.get(..split_idx)?;
    let tail = rest.get(split_idx..)?;
    let mut tail_chars = tail.chars();
    let first = tail_chars.next()?;
    let tail_rest = tail_chars.as_str();
    let should_split = match first {
        'R' => true,
        'z' | 'k' => {
            tail_rest.is_empty()
                || tail_rest.starts_with('=')
                || parse_java_signed_i32(tail_rest).is_ok()
        }
        'a' => {
            tail_rest.is_empty()
                || tail_rest.starts_with('=')
                || tail_rest.contains(':')
                || tail_rest
                    .strip_prefix(['+', '-'])
                    .unwrap_or(tail_rest)
                    .as_bytes()
                    .first()
                    .is_some_and(u8::is_ascii_digit)
        }
        _ => false,
    };
    if should_split {
        Some((bool_prefix, tail))
    } else {
        None
    }
}

fn normalize_optional_or_passthrough(
    effective_arg: &str,
    args: &[String],
    i: usize,
    has_region: bool,
    out: &mut Vec<String>,
) -> usize {
    let head = effective_arg
        .split_once('=')
        .map_or(effective_arg, |(h, _)| h);
    if GNU_ONLY_LONG_FLAGS_SINGLE_DASH.contains(&head) {
        out.push(effective_arg.to_string());
        return i + 1;
    }
    if effective_arg == "-z" {
        if let Some(next) = args
            .get(i + 1)
            .filter(|n| parse_java_signed_i32(n).is_ok() && (has_region || i + 2 < args.len()))
        {
            out.push(format!("-z={next}"));
            return i + 2;
        }
        out.push("-z=1".to_string());
        return i + 1;
    } else if let Some(v) = effective_arg
        .strip_prefix("-z")
        .filter(|v| !v.is_empty() && !v.starts_with('=') && parse_java_signed_i32(v).is_ok())
    {
        out.push(format!("-z={v}"));
        return i + 1;
    } else if effective_arg == "-k" {
        if let Some(next) = args.get(i + 1) {
            if parse_java_signed_i32(next).is_ok()
                || (!next.starts_with('-') && (has_region || i + 2 < args.len()))
            {
                out.push(format!("-k={next}"));
                return i + 2;
            }
        }
        out.push("-k=1".to_string());
        return i + 1;
    } else if let Some(v) = effective_arg
        .strip_prefix("-k")
        .filter(|v| !v.is_empty() && !v.starts_with('=') && parse_java_signed_i32(v).is_ok())
    {
        out.push(format!("-k={v}"));
        return i + 1;
    } else if let Some(v) = effective_arg
        .strip_prefix("-a")
        .filter(|v| !v.is_empty() && !v.starts_with('=') && v.contains(':'))
    {
        out.push(format!("-a={v}"));
        return i + 1;
    } else if effective_arg == "-a" || effective_arg == "-amplicon" || effective_arg == "--amplicon"
    {
        match args.get(i + 1) {
            None => {
                out.push("-a=10:0.95".to_string());
                return i + 1;
            }
            Some(next) if next.starts_with('-') => {
                out.push("-a=10:0.95".to_string());
                return i + 1;
            }
            Some(next) if next.is_empty() => {
                // Preserve the empty value so `-a ""` fails loudly in `to_config`
                // instead of silently becoming the 10:0.95 default (AGENTS §12).
                out.push("-a=".to_string());
                return i + 2;
            }
            Some(next) if next.contains(':') || has_region || i + 2 < args.len() => {
                out.push(format!("-a={next}"));
                return i + 2;
            }
            Some(_) => {
                out.push("-a=10:0.95".to_string());
                return i + 1;
            }
        }
    }

    out.push(effective_arg.to_string());
    if takes_mandatory_next_token(effective_arg, args.get(i + 1).map(String::as_str)) {
        if let Some(next_val) = args.get(i + 1) {
            out.push(next_val.clone());
            return i + 2;
        }
    }
    i + 1
}

fn is_threads_numeric_token(s: &str) -> bool {
    if s.starts_with('-') {
        return false;
    }
    if vardictrust_core::config::parse_java_number_usize(s).is_ok() {
        return true;
    }
    let digits = s.strip_prefix('+').unwrap_or(s);
    !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit())
}

fn count_free_positionals_step(
    effective_arg: &str,
    args: &[String],
    i: usize,
    has_region: bool,
) -> (usize, usize) {
    let head = effective_arg
        .split_once('=')
        .map_or(effective_arg, |(h, _)| h);
    if GNU_ONLY_LONG_FLAGS_SINGLE_DASH.contains(&head) {
        return (i + 1, 0);
    }
    if effective_arg == "-z" {
        let next_is_num = args.get(i + 1).is_some_and(|n| {
            parse_java_signed_i32(n).is_ok() && (has_region || i + 2 < args.len())
        });
        return (if next_is_num { i + 2 } else { i + 1 }, 0);
    }
    if effective_arg == "-k" {
        let consumes = args.get(i + 1).is_some_and(|next| {
            parse_java_signed_i32(next).is_ok()
                || (!next.starts_with('-') && (has_region || i + 2 < args.len()))
        });
        return (if consumes { i + 2 } else { i + 1 }, 0);
    }
    if effective_arg == "-a" || effective_arg == "-amplicon" || effective_arg == "--amplicon" {
        let consumes = match args.get(i + 1) {
            None => false,
            Some(next) if next.starts_with('-') => false,
            Some(next) if next.is_empty() => true,
            Some(next) => next.contains(':') || has_region || i + 2 < args.len(),
        };
        return (if consumes { i + 2 } else { i + 1 }, 0);
    }
    if takes_mandatory_next_token(effective_arg, args.get(i + 1).map(String::as_str)) {
        return (
            if args.get(i + 1).is_some() {
                i + 2
            } else {
                i + 1
            },
            0,
        );
    }
    (i + 1, usize::from(!effective_arg.starts_with('-')))
}

fn count_free_positionals(args: &[String], has_region: bool) -> usize {
    let mut count = 0usize;
    let mut i = 1usize;
    while let Some(arg) = args.get(i) {
        if arg == "--" {
            count = count.saturating_add(args.get(i + 1..).map_or(0, <[String]>::len));
            break;
        }
        if arg == "-th" || arg == "--th" || arg == "--threads" {
            i += if args.get(i + 1).is_some_and(|n| is_threads_numeric_token(n)) {
                2
            } else {
                1
            };
            continue;
        }
        if matches!(
            arg.as_str(),
            "-DP"
                | "--DP"
                | "-default-printer"
                | "--default-printer"
                | "-defaultPrinter"
                | "--defaultPrinter"
        ) {
            let consumes = args.get(i + 1).is_some_and(|n| {
                !n.starts_with('-')
                    && (matches!(n.as_str(), "OUT" | "ERR") || has_region || i + 2 < args.len())
            });
            i += if consumes { 2 } else { 1 };
            continue;
        }
        if let Some((_, tail)) = split_bool_prefix_cluster(arg) {
            let tail_flag = format!("-{tail}");
            let (next_i, added) = count_free_positionals_step(&tail_flag, args, i, has_region);
            count = count.saturating_add(added);
            i = next_i;
            continue;
        }
        let (next_i, added) = count_free_positionals_step(arg, args, i, has_region);
        count = count.saturating_add(added);
        i = next_i;
    }
    count
}

/// Rewrite Java-style multi-char single-dash options and optional-arg flags (`-th`, `-UN`, `-z`, `-k`, `-a`)
/// to their clap-compatible forms while preserving mandatory option values and `--` literals verbatim.
pub fn normalize_args(args: &[String]) -> Vec<String> {
    let has_region = scan_has_region(args);
    let mut remaining_positionals = count_free_positionals(args, has_region);
    let mut out = Vec::with_capacity(args.len());
    if let Some(first) = args.first() {
        out.push(first.clone());
    }
    let mut seen_threads = false;
    let mut i = 1;
    while let Some(arg) = args.get(i) {
        if arg == "--" {
            if let Some(tail) = args.get(i..) {
                out.extend_from_slice(tail);
            }
            break;
        }
        if arg == "-th" || arg == "--th" || arg == "--threads" {
            if let Some(next) = args.get(i + 1).filter(|n| {
                !n.starts_with('-')
                    && (is_threads_numeric_token(n) || has_region || remaining_positionals > 1)
            }) {
                if !seen_threads {
                    seen_threads = true;
                    out.push(format!("--threads={next}"));
                }
                if !is_threads_numeric_token(next) && !has_region {
                    remaining_positionals = remaining_positionals.saturating_sub(1);
                }
                i += 2;
            } else {
                if !seen_threads {
                    seen_threads = true;
                    out.push("--threads=\x00all_cores".to_string());
                }
                i += 1;
            }
            continue;
        } else if let Some(v) = arg
            .strip_prefix("-th=")
            .or_else(|| arg.strip_prefix("--th="))
            .or_else(|| arg.strip_prefix("--threads="))
        {
            if !seen_threads {
                seen_threads = true;
                out.push(format!("--threads={v}"));
            }
            i += 1;
            continue;
        } else if let Some(v) = arg
            .strip_prefix("-th")
            .filter(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()))
        {
            if !seen_threads {
                seen_threads = true;
                out.push(format!("--threads={v}"));
            }
            i += 1;
            continue;
        } else if arg == "--?" {
            out.push("-?".to_string());
            i += 1;
            continue;
        } else if matches!(
            arg.as_str(),
            "-UN"
                | "-sp"
                | "-fisher"
                | "-chimeric"
                | "-deldupvar"
                | "-nosv"
                | "-splice"
                | "-header"
                | "-dedup"
                | "-debug"
                | "-verbose"
        ) {
            out.push(format!("-{arg}"));
            i += 1;
            continue;
        } else if matches!(
            arg.as_str(),
            "-DP"
                | "--DP"
                | "-default-printer"
                | "--default-printer"
                | "-defaultPrinter"
                | "--defaultPrinter"
        ) {
            if let Some(next) = args.get(i + 1).filter(|n| {
                !n.starts_with('-')
                    && (matches!(n.as_str(), "OUT" | "ERR") || has_region || i + 2 < args.len())
            }) {
                out.push(format!("--DP={next}"));
                i += 2;
            } else {
                out.push("--DP=OUT".to_string());
                i += 1;
            }
            continue;
        } else if let Some((flag, val)) = arg.split_once('=').filter(|(f, _)| {
            matches!(
                *f,
                "-DP"
                    | "-default-printer"
                    | "-defaultPrinter"
                    | "-adaptor"
                    | "-mfreq"
                    | "-nmfreq"
                    | "-insert-std"
                    | "-insert-size"
                    | "-ref-extension"
                    | "-crispr"
                    | "-trim"
                    | "-VS"
            )
        }) {
            out.push(format!("-{flag}={val}"));
            i += 1;
            continue;
        } else if let Some(val) = arg.strip_prefix("-amplicon=") {
            out.push(format!("-a={val}"));
            i += 1;
            continue;
        } else if matches!(
            arg.as_str(),
            "-adaptor"
                | "-mfreq"
                | "-nmfreq"
                | "-insert-std"
                | "-insert-size"
                | "-ref-extension"
                | "-crispr"
                | "-trim"
                | "-VS"
        ) {
            out.push(format!("-{arg}"));
            if let Some(next_val) = args.get(i + 1) {
                out.push(next_val.clone());
                i += 2;
            } else {
                i += 1;
            }
            continue;
        }

        if let Some((bool_prefix, tail)) = split_bool_prefix_cluster(arg) {
            out.push(format!("-{bool_prefix}"));
            let tail_flag = format!("-{tail}");
            i = normalize_optional_or_passthrough(&tail_flag, args, i, has_region, &mut out);
            continue;
        }
        i = normalize_optional_or_passthrough(arg, args, i, has_region, &mut out);
    }
    out
}

fn arg_has_splice_short(arg: &str) -> bool {
    let head = arg.split_once('=').map_or(arg, |(h, _)| h);
    if arg.starts_with("--")
        || is_known_single_dash_long_flag(head)
        || GNU_ONLY_LONG_FLAGS_SINGLE_DASH.contains(&head)
    {
        return false;
    }
    let Some(rest) = head.strip_prefix('-') else {
        return false;
    };
    for ch in rest.chars() {
        if ch == 'i' {
            return true;
        }
        if !is_bool_short_flag(ch) {
            return false;
        }
    }
    false
}

/// Fail loudly if any known-unimplemented VarDictJava flag was supplied.
/// Runs before Clap parsing, which would otherwise emit a generic
/// "unexpected argument" error instead of the actionable §12 message.
pub fn check_unsupported(args: &[String]) -> Result<(), vardictrust_core::types::VardictError> {
    let mut saw_long_vcf = false;
    let mut saw_non_vcf_mode = false;
    let mut i = 1;
    while let Some(arg) = args.get(i) {
        if arg == "--" {
            break;
        }
        let head = arg.split_once('=').map_or(arg.as_str(), |(f, _)| f);
        if UNSUPPORTED_FLAGS.contains(&head) {
            return Err(vardictrust_core::types::VardictError::Unsupported(format!(
                "{head} not implemented in VarDictRust; use VarDictJava"
            )));
        }
        if GNU_ONLY_LONG_FLAGS_SINGLE_DASH.contains(&head) {
            return Err(vardictrust_core::types::VardictError::Parse(format!(
                "Unknown single-dash option '{head}'; did you mean '-{head}'?"
            )));
        }
        if arg == "--sv" {
            if let Some(next) = args.get(i + 1).filter(|n| {
                n.eq_ignore_ascii_case("local")
                    || n.eq_ignore_ascii_case("graph")
                    || n.eq_ignore_ascii_case("full")
                    || n.eq_ignore_ascii_case("off")
            }) {
                return Err(vardictrust_core::types::VardictError::Parse(format!(
                    "--sv requires '=' when specifying a mode; did you mean '--sv={next}'?"
                )));
            }
        }
        if head == "--vcf" {
            saw_long_vcf = true;
        }
        if head == "--emit-intermediate"
            || head == "--splice"
            || head == "-splice"
            || arg_has_splice_short(arg)
        {
            saw_non_vcf_mode = true;
        }
        let (unsupported_short, consumes_next) = classify_short_cluster(arg);
        if let Some(ch) = unsupported_short {
            return Err(vardictrust_core::types::VardictError::Unsupported(format!(
                "-{ch} not implemented in VarDictRust; use VarDictJava"
            )));
        }
        i += if consumes_next
            || takes_mandatory_next_token(arg, args.get(i + 1).map(String::as_str))
        {
            2
        } else {
            1
        };
    }
    if saw_long_vcf && saw_non_vcf_mode {
        return Err(vardictrust_core::types::VardictError::Parse(
            "Conflicting flags: --vcf cannot be combined with --emit-intermediate or -i/--splice"
                .to_string(),
        ));
    }
    Ok(())
}

/// VarDictRust: single-binary somatic and germline variant caller with default
/// 100% VarDictJava v1.8.3 parity, opt-in `--compat=off` fixes, and native VCF indexing.
#[derive(Parser, Debug)]
#[command(
    name = "vardictrust",
    version,
    long_version = concat!(
        env!("CARGO_PKG_VERSION"), "\n",
        "Bounded-memory Rust somatic/germline variant caller: 100% VarDictJava v1.8.3 parity by default\n",
        "  (commit 0886261; Perl/R submodule 009e017) plus opt-in --compat=off fixes and extended VCF options.\n",
        "Original: VarDict/VarDictJava, AstraZeneca-NGS - https://github.com/AstraZeneca-NGS/VarDictJava\n",
        "Please cite: Lai Z, et al. VarDict: a novel and versatile variant caller for next-generation\n",
        "  sequencing in cancer research. Nucleic Acids Res. 2016;44(11):e108. doi:10.1093/nar/gkw227\n",
        "AI disclosure: written with AI coding assistants under human direction; see README \"AI Disclosure\".\n",
        "License: MIT"
    ),
    about,
    long_about = "VarDictRust consolidates the VarDictJava v1.8.3 + R (teststrandbias.R / testsomatic.R) + Perl (var2vcf_valid.pl / var2vcf_paired.pl) variant-calling pipeline into a single memory-safe binary with bounded-memory WGS tiling, native BAM/CRAM and BGZF FASTA/BED support, direct BGZF + Tabix (.tbi) / CSI (.csi) VCF 4.2 (VCFv4.2) emission, 18/18 var2vcf post-filters (including --vcf-all-alleles), and version-pinned compatibility (--compat=vardictjava default 100% parity; --compat=v1.1|v1.2|v1.3|off opt-in accuracy, scale, and --eqx fixes).",
    after_help = "Note: -h / --header prints the intermediate .var column header (matching VarDictJava); use -H, -?, or --help for CLI help.",
    disable_version_flag = true,
    // `-h` belongs to Java's column header (CmdParser.java:223, 67), so clap
    // help moves to `--help`/`-H` (CmdParser.java:222).
    disable_help_flag = true,
    args_override_self = true
)]
pub struct Cli {
    // ── 1. Core Inputs & Outputs ─────────────────────────────────────────────
    /// Print version.
    #[arg(
        long = "version",
        action = clap::ArgAction::Version,
        help_heading = "Core Inputs & Outputs"
    )]
    _version: (),

    /// Print help.
    #[arg(
        short = 'H',
        short_alias = '?',
        long = "help",
        action = clap::ArgAction::Help,
        help_heading = "Core Inputs & Outputs"
    )]
    _help: (),

    /// Print shell completion script to stdout and exit (`bash`, `zsh`, or `fish`).
    #[arg(
        long = "completions",
        value_name = "SHELL",
        num_args = 1,
        conflicts_with = "manpage",
        help_heading = "Core Inputs & Outputs"
    )]
    pub completions: Vec<CompletionShell>,

    /// Print standalone `roff` `vardictrust(1)` manpage to stdout and exit.
    #[arg(long = "manpage", help_heading = "Core Inputs & Outputs")]
    pub manpage: bool,

    /// Reference FASTA (.fai required). Aliases: --reference.
    #[arg(
        short = 'G',
        long = "reference",
        required_unless_present_any = ["completions", "manpage"],
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub reference: Vec<String>,

    /// Indexed BAM/CRAM. Somatic: "tumor.bam|normal.bam". Alias: --bam.
    #[arg(
        short = 'b',
        long = "bam",
        required_unless_present_any = ["completions", "manpage", "input"],
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub bam: Vec<String>,

    /// Repeatable multi-platform input spec (requires --compat=off; e.g. --input ilmn=a.cram --input ont=b.cram, or paired --input tumor:ilmn=t.bam --input normal:ilmn=n.bam). Cannot be combined with -b/--bam.
    #[arg(
        long = "input",
        value_name = "SPEC",
        action = clap::ArgAction::Append,
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub input: Vec<String>,

    /// Sample name (somatic: "tumor|normal"). Alias: --name.
    #[arg(
        short = 'N',
        long = "name",
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub sample: Vec<String>,

    /// Regular expression to extract sample name from BAM filenames (ports CmdParser.java:86-93).
    #[arg(
        short = 'n',
        value_name = "REGEXP",
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub sample_regexp: Vec<String>,

    /// Region `chr:start-end[:gene]` (instead of BED).
    #[arg(
        short = 'R',
        long = "region",
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub region: Vec<String>,

    /// Column header output: print the .var column names before results
    /// (ports CmdParser.java:67 `printHeader` + SimpleMode.java:114-127).
    #[arg(short = 'h', long = "header", help_heading = "Core Inputs & Outputs")]
    pub column_header: bool,

    /// Write output (.vcf, .var, or -i splice table) directly to file; .gz/.bgz suffixes use multithreaded BGZF
    #[arg(
        long = "output",
        value_name = "PATH",
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub output: Vec<String>,

    /// Write a Tabix (.tbi) index alongside a BGZF-compressed --output .vcf.gz or .vcf.bgz file.
    #[arg(
        long = "tbi",
        visible_alias = "index",
        help_heading = "Core Inputs & Outputs"
    )]
    pub tbi: bool,

    /// Write a CSI (.csi) index alongside a BGZF-compressed --output .vcf.gz or .vcf.bgz file.
    #[arg(long = "csi", help_heading = "Core Inputs & Outputs")]
    pub index_csi: bool,

    /// Write run telemetry (mode, threads, regions_count, tiles_count, elapsed_ms, peak_rss_kb, exceptions_caught, upstream_dup_reads_filtered, upstream_dup_rate) as JSON to PATH
    #[arg(
        long = "stats-json",
        value_name = "PATH",
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub stats_json: Vec<String>,

    /// Explicitly lock 100% VarDictJava v1.8.3 byte-for-byte parity mode (default in v1.x; conflicts with --compat=v1.1|v1.2|v1.3|off).
    #[arg(long = "parity", help_heading = "Core Inputs & Outputs")]
    pub parity: bool,

    /// Compatibility profile: 'vardictjava' [aliases: 'vardictjava-1.8.3', '1.8.3'] for 100% v1.8.3 parity, 'v1.1' [alias: '1.1'] to pin immutable v1.1.0 switches (1..=32; stamps ##VarDictRustCompat=v1.1), 'v1.2' [alias: '1.2'] to pin immutable v1.2.x series switches (1..=53; stamps ##VarDictRustCompat=v1.2), 'v1.3' [alias: '1.3'] to pin immutable v1.3.x series switches (1..=57; stamps ##VarDictRustCompat=v1.3), or 'off' to enable 68 CompatProfile accuracy/scale/SV/amplicon/consensus-BAM/RNA-splice/VCF/--eqx/hybrid/audit fixes (including somatic_continue_after_bad_var [joachimwolff/VarDictJava#4], adaptor_all_consensus_dirs [AstraZeneca-NGS/VarDictJava#240], canonical_sv_vcf_anchoring [AstraZeneca-NGS/VarDictJava#398], paired_somatic_amplicon [AstraZeneca-NGS/VarDictJava#378], cigar_strip_outer_hard_clips [AstraZeneca-NGS/VarDictJava#341], strict_vcf_ad_number_r [clintval/vartovcf#101], omit_nonsv_vcf_end [clintval/vartovcf#105], canonical_vcf_gt [clintval/vartovcf#99], mate_overlap_both_strands [Clinical-Genomics/BALSAMIC#1396], canonical_vcf_complex_left_align [AstraZeneca-NGS/VarDictJava#264], somatic_reconcile_split_alleles [clintval/vartovcf#191], indel_only_shift3 [AstraZeneca-NGS/VarDictJava#263], somatic_loh_homozygous_alt [SomaticPostProcessModule.java:238], mnp_exact_right_fold [clintval/vartovcf#160], strict_unspanned_lgins_stitch [AstraZeneca-NGS/VarDictJava#363], consensus_bam_compat [palakpsheth/VarDictRust#96], insertion_hicov_and_local_amp_dp, mnp_cis_haplotype_phasing, complex_indel_and_lgins_concordance, spliced_overhang_and_homopolymer_filter, somatic_multiallelic_loh_rescue, continuous_pstd_qstd, sv_downstream_vcf_interop [palakpsheth/VarDictRust#160], tile_span_100k, consensus_n_exempt_with_include_n [palakpsheth/VarDictRust#190], complex_non_conflicting_ref_depth [palakpsheth/VarDictRust#188], pileup_left_align_sort_and_seam [palakpsheth/VarDictRust#190], cigar_rescue_anchored_dual_sclip [palakpsheth/VarDictRust#199], cigar_mnv_no_plus5_qcliff [palakpsheth/VarDictRust#199], somatic_is_noise_indel_strong [palakpsheth/VarDictRust#199], paired_pstd_respects_vcf_filter [palakpsheth/VarDictRust#220], adjust_mnp_sclip_min_span_support [palakpsheth/VarDictRust#240, #246], sv_filter_proper_pair_and_dovetail_dup [palakpsheth/VarDictRust#231, #214 Group 1], sv_filter_weak_unpaired_split_inv [palakpsheth/VarDictRust#231, #214 Group 2], hi_check_bounded_by_af [palakpsheth/VarDictRust#231], sv_filter_long_unpaired_split_inv [palakpsheth/VarDictRust#231], somatic_likely_requires_tumor_af_gt_normal [palakpsheth/VarDictRust#246, #231], sv_rescan_sink_guard [palakpsheth/VarDictRust#229], homopolymer_indel_noise_model [palakpsheth/VarDictRust#232], hybrid_multi_platform [palakpsheth/VarDictRust#261], soft_filter_pre_vcf_drops [palakpsheth/VarDictRust#185], and orientation_bias_rc_deamination_coupling [palakpsheth/VarDictRust#233]; stamps ##VarDictRustCompat=off). [default: vardictjava]
    #[arg(
        long = "compat",
        value_name = "TARGET",
        num_args = 1,
        help_heading = "Core Inputs & Outputs"
    )]
    pub compat: Vec<String>,

    /// Clinical workflow preset ('wgs', 'somatic', 'wes', 'amplicon', 'ctdna', 'hifi', 'ont', or 'ultima'): enables --compat=off by default (accepts explicit --compat=v1.1|v1.2|v1.3|off; conflicts with --parity and --compat=vardictjava; stamps ##VarDictRustCompat=<TARGET> and ##VarDictRustPreset=<PRESET>), 0-based BED coordinates, and modality-calibrated candidate/VCF FILTER defaults (explicit CLI flags override preset defaults; 'wgs' enables -u; 'somatic' enables paired tumor-normal WGS defaults [-V 0.02, --vcf-pval 0.01, -u, --orientation-bias=learn, --noise-model=0.005]; 'hifi'/'ont' emit phased FORMAT/GT + FORMAT/PS, INFO/HAP, INFO/HPS, and FILTER=HapBias; 'ultima' enables flow-chemistry homopolymer --noise-model=0.005 by default).
    #[arg(
        long = "preset",
        value_name = "PRESET",
        num_args = 1,
        help_heading = "Core Inputs & Outputs"
    )]
    pub preset: Vec<String>,

    /// Emit the intermediate .var table instead of VCF.
    #[arg(long = "emit-intermediate", help_heading = "Core Inputs & Outputs")]
    pub emit_intermediate: bool,

    /// The delimiter for splitting region info. [default: \t]
    #[arg(
        short = 'd',
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub delimiter: Vec<String>,

    /// VCF format output. Defined but never read by VarDictJava v1.8.3
    /// (CmdParser.java:224 vs parseCmd 59-186); -v is accepted and ignored for
    /// drop-in compatibility (hidden alias --vcf conflicts with --emit-intermediate and -i/--splice).
    #[arg(short = 'v', alias = "vcf", help_heading = "Core Inputs & Outputs")]
    pub vcf_output_noop: bool,

    /// Verbose mode.
    #[arg(short = 'y', long = "verbose", help_heading = "Core Inputs & Outputs")]
    pub verbose: bool,

    /// Debug mode: append per-read debug columns to the intermediate output.
    #[arg(short = 'D', long = "debug", help_heading = "Core Inputs & Outputs")]
    pub debug: bool,

    /// Default printer destination: OUT or ERR (ports CmdParser.java:171-176, 505 defaultPrinter).
    /// Bare `-DP` or an unknown value normalize to OUT.
    #[arg(
        long = "DP",
        visible_alias = "default-printer",
        alias = "defaultPrinter",
        value_name = "MODE",
        num_args(0..=1),
        default_missing_value = "OUT",
        require_equals = true,
        help_heading = "Core Inputs & Outputs"
    )]
    pub debug_print: Vec<String>,

    // ── 2. VCF Post-Filtering (var2vcf) ──────────────────────────────────────
    /// Omit the END tag in VCF INFO output (ports var2vcf_valid.pl -E).
    #[arg(
        long = "no-end",
        alias = "noend",
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub no_end: bool,

    /// Emit only PASS variants in VCF output (ports var2vcf_valid.pl / var2vcf_paired.pl -S).
    #[arg(
        long = "pass-only",
        alias = "vcfpass",
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub pass_only: bool,

    /// Disable germline rescue in paired somatic VCF filtering (ports var2vcf_paired.pl -M).
    #[arg(long = "paired-strict", help_heading = "VCF Post-Filtering (var2vcf)")]
    pub paired_strict: bool,

    /// Emit all candidate alleles at the same position in single-sample, amplicon, and paired somatic VCF output instead of collapsing to the top-AF allele (ports var2vcf_valid.pl / var2vcf_paired.pl -A; note: -A remains SV insert-size SD multiplier).
    #[arg(
        long = "vcf-all-alleles",
        visible_alias = "all-alleles",
        alias = "vcfall",
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_all_alleles: bool,

    /// Maximum p-value threshold for the paired somatic P<FLOAT> VCF FILTER; requires --paired-strict (ports var2vcf_paired.pl -P). [default: 0.05]
    #[arg(
        long = "vcf-pval",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_pval_token,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_pval: Vec<(f64, String)>,

    /// Minimum split reads required for structural variants in single-sample VCF output (ports var2vcf_valid.pl -T; under --compat=off, discordant-pair SVs with SPANPAIR>0 bypass the implicit default unless --min-splitreads is passed explicitly). [default: 1]
    #[arg(
        long = "min-splitreads",
        value_name = "INT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_min_splitreads,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub min_splitreads: Vec<i32>,

    /// Disable the PSTD=0 read filter in VCF output (ports var2vcf_valid.pl -P 0; paired mode honors it under --compat=v1.3|off / Switch 57).
    #[arg(long = "no-pstd-filter", help_heading = "VCF Post-Filtering (var2vcf)")]
    pub no_pstd_filter: bool,

    /// Minimum allele frequency threshold for VCF FILTER/GT (overrides -f in VCF output; ports var2vcf_valid.pl / var2vcf_paired.pl -f).
    #[arg(
        long = "vcf-af",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_af,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_af: Vec<vardictrust_core::config::VcfThreshold<f64>>,

    /// Minimum total read depth for VCF FILTER (ports var2vcf_valid.pl -d [default: 3] / var2vcf_paired.pl -d [default: 5]).
    #[arg(
        long = "vcf-min-depth",
        value_name = "INT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_min_depth,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_min_depth: Vec<vardictrust_core::config::VcfThreshold<i32>>,

    /// Minimum variant depth for VCF FILTER (ports var2vcf_valid.pl -v [default: 2] / var2vcf_paired.pl -v [default: 3]).
    #[arg(
        long = "vcf-min-vd",
        value_name = "INT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_min_vd,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_min_vd: Vec<vardictrust_core::config::VcfThreshold<i32>>,

    /// Minimum mean base quality for VCF FILTER (ports var2vcf_valid.pl / var2vcf_paired.pl -q). [default: 22.5]
    #[arg(
        long = "vcf-qmean",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_qmean,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_qmean: Vec<vardictrust_core::config::VcfThreshold<f64>>,

    /// Minimum mean mapping quality for VCF FILTER (ports var2vcf_valid.pl -Q [default: 10] / var2vcf_paired.pl -Q [default: 0]).
    #[arg(
        long = "vcf-mapq",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_mapq,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_mapq: Vec<vardictrust_core::config::VcfThreshold<f64>>,

    /// Minimum mean read position for VCF FILTER (ports var2vcf_valid.pl / var2vcf_paired.pl -p). [default: 8]
    #[arg(
        long = "vcf-pmean",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_pmean,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_pmean: Vec<vardictrust_core::config::VcfThreshold<f64>>,

    /// Minimum signal-to-noise (qratio) for VCF FILTER (ports var2vcf_valid.pl / var2vcf_paired.pl -o). [default: 1.5]
    #[arg(
        long = "vcf-sn",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_sn,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_sn: Vec<vardictrust_core::config::VcfThreshold<f64>>,

    /// Maximum mean mismatches (NM) for VCF FILTER (ports var2vcf_valid.pl / var2vcf_paired.pl -m; unset/disabled by default on --preset hifi|ont unless explicitly supplied). [default: 5.25]
    #[arg(
        long = "vcf-max-nm",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_max_nm,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_max_nm: Vec<vardictrust_core::config::VcfThreshold<f64>>,

    /// Homozygous 1/1 genotype AF margin (1 - AF < FLOAT) in VCF output (ports var2vcf_valid.pl / var2vcf_paired.pl -F). [default: 0.2]
    #[arg(
        long = "vcf-gt-freq",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_gt_freq,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_gt_freq: Vec<f64>,

    /// Maximum non-monomer MSI repeat count for VCF FILTER (ports var2vcf_valid.pl / var2vcf_paired.pl -I). [default: 12]
    #[arg(
        long = "vcf-msi",
        value_name = "FLOAT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_msi,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_msi: Vec<vardictrust_core::config::VcfThreshold<f64>>,

    /// SNV cluster filter window in bp for VCF output (ports var2vcf_valid.pl / var2vcf_paired.pl -c). [default: 0]
    #[arg(
        long = "vcf-cluster-dist",
        value_name = "INT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_vcf_cluster_dist,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub vcf_cluster_dist: Vec<vardictrust_core::config::VcfThreshold<i32>>,

    /// Annotate F1R2/F2R1 read-pair orientation counts, INFO/OBP & SOB, and optionally apply FILTER=OrientationBias (omitted defaults to off, or =learn in --preset somatic|wes|ctdna; bare --orientation-bias uses fixed 0.10:0.80:0.01; =learn[:MAX_FDR] trains 12-channel NetAsym MAP EM prior [default MAX_FDR: 0.05] and stamps ##VarDictRustOrientationPrior; =annotate disables filtering; =off disables both) [default when omitted: off; bare flag: 0.10:0.80:0.01]
    #[arg(
        long = "orientation-bias",
        value_name = "PRIOR|learn[:FDR]|annotate|off",
        num_args = 0..=1,
        default_missing_value = "0.10:0.80:0.01",
        require_equals = true,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub orientation_bias: Vec<String>,

    /// Annotate repeat-unit polymer stutter p-value INFO/ERRP and optionally apply FILTER=PolymerNoise (omitted defaults to off, or 0.005 in --preset somatic|hifi|ont|ultima; bare --noise-model uses 0.005; =annotate disables filtering; =off disables both) [default when omitted: off; bare flag: 0.005]
    #[arg(
        long = "noise-model",
        value_name = "MAX_ERRP|annotate|off",
        num_args = 0..=1,
        default_missing_value = "0.005",
        require_equals = true,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub noise_model: Vec<String>,

    /// Annotate 5mC+5hmC cis-CpG epigenetic fractions within 200 bp (FORMAT/METH and INFO/DMETH) from SAM MM:Z and ML:B:C tags.
    #[arg(long = "methylation", help_heading = "VCF Post-Filtering (var2vcf)")]
    pub methylation: bool,

    /// Rescue recurrent somatic hotspot alleles under Policy B (per-base duplex VD>=1 or simplex VD>=2 at AF>=0.0005) and stamp INFO/HOTSPOT using the dual-assembly GRCh38/GRCh37 built-in catalogs (builtin pan-cancer, builtin-solid CHIP-safe solid-tumor, or builtin-heme hematologic/myeloid) or a custom BED/TSV/VCF/.vcf.gz file (omitted defaults to off; bare --hotspot uses builtin; =off disables) [default when omitted: off; bare flag: builtin]
    #[arg(
        long = "hotspot",
        value_name = "FILE|builtin|builtin-solid|builtin-heme[:MIN_AF:MIN_VD]|off",
        num_args = 0..=1,
        default_missing_value = "builtin",
        require_equals = true,
        help_heading = "VCF Post-Filtering (var2vcf)"
    )]
    pub hotspot: Vec<String>,

    // ── 3. Coordinate & BED Column Mapping ───────────────────────────────────
    /// BED column for chromosome (1-based).
    #[arg(
        short = 'c',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_usize,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub col_chr: Vec<usize>,

    /// BED column for start (1-based).
    #[arg(
        short = 'S',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_usize,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub col_start: Vec<usize>,

    /// BED column for end (1-based; also omits VCF INFO/END in default parity mode, while symbolic SVs retain INFO/END under --compat=v1.1|v1.2|v1.3|off unless --no-end is passed).
    #[arg(
        short = 'E',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_usize,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub col_end: Vec<usize>,

    /// BED column for segment starts (1-based).
    #[arg(
        short = 's',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_usize,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub col_seg_start: Vec<usize>,

    /// BED column for segment ends (1-based).
    #[arg(
        short = 'e',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_usize,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub col_seg_end: Vec<usize>,

    /// BED column for gene (1-based).
    #[arg(
        short = 'g',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_usize,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub col_gene: Vec<usize>,

    /// BED coordinates are 0-based (0: 1-based, 1/empty: 0-based; CmdParser.java:101-112).
    #[arg(
        short = 'z',
        num_args(0..=1),
        default_missing_value = "1",
        require_equals = true,
        allow_negative_numbers = true,
        value_parser = vardictrust_core::config::parse_java_number_i32,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub zero_based: Vec<i32>,

    /// Region extension in bp on each side (applies to non-amplicon BED and -R regions; not applied to 8-column amplicon BEDs). [default: 0]
    #[arg(
        short = 'x',
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_java_signed_i32,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub extension: Vec<i32>,

    /// Number of nucleotide extension. [default: 2]
    #[arg(
        short = 'X',
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_java_signed_i32,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub extension_nuc: Vec<i32>,

    /// Reference sequence extension beyond region boundaries (bp). [default: 1200]
    #[arg(
        short = 'Y',
        long = "ref-extension",
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Coordinate & BED Column Mapping"
    )]
    pub max_region_len: Vec<u32>,

    // ── 4. Variant Calling & Quality Thresholds ──────────────────────────────
    /// Allele-frequency threshold. Alias: --af-threshold. [default: 0.01]
    #[arg(
        short = 'f',
        long = "af-threshold",
        num_args = 1,
        allow_negative_numbers = true,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub freq: Vec<String>,

    /// Min variant reads. [default: 2]
    #[arg(
        short = 'r',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub min_reads: Vec<u32>,

    /// Min base quality. [default: 22.5]
    #[arg(
        short = 'q',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_f64,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub base_qual: Vec<f64>,

    /// Min mapping quality.
    #[arg(
        short = 'Q',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub map_qual: Vec<u32>,

    /// Mean read position filter. [default: 5]
    #[arg(
        short = 'P',
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_java_signed_i32,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub read_pos: Vec<i32>,

    /// Max mismatches. [default: 8]
    #[arg(
        short = 'm',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub max_mismatches: Vec<u32>,

    /// Minimum match+insertion read length; shorter reads ignored. [default: 0]
    #[arg(
        short = 'M',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub minmatch: Vec<u32>,

    /// Min reads for bias. [default: 2]
    #[arg(
        short = 'B',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub min_reads_bias: Vec<u32>,

    /// qratio filter. [default: 1.5]
    #[arg(
        short = 'o',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_f64,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub qratio: Vec<f64>,

    /// MapQ for output. [default: 0]
    #[arg(
        short = 'O',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_f64,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub out_mapq: Vec<f64>,

    /// SAM flag filter. [default: 0x504; 0x104 under --preset amplicon]
    #[arg(
        short = 'F',
        num_args = 1,
        allow_negative_numbers = true,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub flag_filter: Vec<String>,

    /// Local realignment 0/1. [default: 1]
    #[arg(
        short = 'k',
        num_args(0..=1),
        default_missing_value = "1",
        require_equals = true,
        allow_negative_numbers = true,
        value_parser = vardictrust_core::config::parse_java_number_i32,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub realign: Vec<i32>,

    /// Shift indel positions to their 3'-most alternative alignment
    /// (ports CmdParser.java:71 moveIndelsTo3; shift3 applied in tovars.rs).
    #[arg(short = '3', help_heading = "Variant Calling & Quality Thresholds")]
    pub three_prime: bool,

    /// Include Ns in depth calculation.
    #[arg(short = 'K', help_heading = "Variant Calling & Quality Thresholds")]
    pub include_n: bool,

    /// Pileup-only mode.
    #[arg(short = 'p', help_heading = "Variant Calling & Quality Thresholds")]
    pub pileup: bool,

    /// Sort `--emit-intermediate -p` rows by Start with split-tile seam holdback,
    /// without activating `--compat` normalization switches. Simple pileup mode
    /// only; BED intervals must be contig-grouped, Start-ascending, non-overlapping.
    #[arg(
        long = "pileup-sort",
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub pileup_sort: bool,

    /// Dedup: remove duplicated single-end / PNEXT < 10 reads and unmapped-mate
    /// paired reads (0x1 & 0x8); mapped paired-end reads (PNEXT >= 10) are not
    /// deduplicated (ports CmdParser.java:70, 229).
    #[arg(
        short = 't',
        long = "dedup",
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub dedup: bool,

    /// Indicate unique mode, which when mate pairs overlap, the overlapping part will be counted only once using forward read only (-u).
    #[arg(short = 'u', help_heading = "Variant Calling & Quality Thresholds")]
    pub unique_mode_alignment_enabled: bool,

    /// Indicate unique mode, which when mate pairs overlap, the overlapping part will be counted only once using first read only (-UN).
    #[arg(long = "UN", help_heading = "Variant Calling & Quality Thresholds")]
    pub unique_mode_second_in_pair_enabled: bool,

    /// Trim bases after `[INT]` bases in the reads (ports CmdParser.java:122, 411-417). [default: 0]
    #[arg(
        short = 'T',
        long = "trim",
        value_name = "INT",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_java_signed_i32,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub trim_bases_after: Vec<i32>,

    /// SAM/BAM validation stringency: SILENT or LENIENT (STRICT is unsupported and errors loudly; ports CmdParser.java:146-148, 491-500).
    #[arg(
        long = "VS",
        value_name = "STRINGENCY",
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub validation_stringency: Vec<String>,

    /// Filter adaptor sequences so that they are not used in realignment. Multiple adaptors can be supplied by setting them with comma.
    #[arg(
        long = "adaptor",
        num_args = 1,
        allow_hyphen_values = true,
        help_heading = "Variant Calling & Quality Thresholds"
    )]
    pub adaptor: Vec<String>,

    // ── 5. Modality Flags: Somatic & Amplicon ────────────────────────────────
    /// Low-frequency / normal AF noise ceiling for somatic STATUS and LOH margin (< V / > 1 - V). [default: 0.05]
    #[arg(
        short = 'V',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_f64,
        help_heading = "Modality Flags: Somatic & Amplicon"
    )]
    pub min_normal_af: Vec<f64>,

    /// Use the in-engine Fisher test.
    #[arg(long = "fisher", help_heading = "Modality Flags: Somatic & Amplicon")]
    pub fisher: bool,

    /// Amplicon mode "int:float". [default: 10:0.95 when 8-col BED]
    #[arg(
        short = 'a',
        long = "amplicon",
        num_args(0..=1),
        default_missing_value = "10:0.95",
        require_equals = true,
        help_heading = "Modality Flags: Somatic & Amplicon"
    )]
    pub amplicon: Vec<String>,

    /// Single-primer amplicon mode (`-sp` / `--amplicon-single-primer`): require only the primed amplicon end to match within the `-a` distance threshold and bypass the un-primed overlap-fraction check (ports `AstraZeneca-NGS/VarDictJava#303`).
    #[arg(
        long = "amplicon-single-primer",
        alias = "sp",
        help_heading = "Modality Flags: Somatic & Amplicon"
    )]
    pub amplicon_single_primer: bool,

    /// Splice mode.
    #[arg(
        short = 'i',
        long = "splice",
        help_heading = "Modality Flags: Somatic & Amplicon"
    )]
    pub splice: bool,

    /// Mono frequency threshold. [default: 0.25]
    #[arg(
        long = "mfreq",
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_f64,
        help_heading = "Modality Flags: Somatic & Amplicon"
    )]
    pub mfreq: Vec<f64>,

    /// Non-monomer (msint > 1, msi >= 12) MSI allele-frequency threshold. [default: 0.1]
    #[arg(
        long = "nmfreq",
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_f64,
        help_heading = "Modality Flags: Somatic & Amplicon"
    )]
    pub nmfreq: Vec<f64>,

    /// CRISPR cutting site.
    #[arg(
        short = 'J',
        long = "crispr",
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_java_signed_i32,
        help_heading = "Modality Flags: Somatic & Amplicon"
    )]
    pub crispr_cutting_site: Vec<i32>,

    /// CRISPR flanking size.
    #[arg(
        short = 'j',
        num_args = 1,
        allow_negative_numbers = true,
        value_parser = parse_java_signed_i32,
        help_heading = "Modality Flags: Somatic & Amplicon"
    )]
    pub crispr_flanking_size: Vec<i32>,

    // ── 6. Structural Variants & Complex Indels ──────────────────────────────
    /// Disable SV calling.
    #[arg(
        short = 'U',
        long = "nosv",
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub no_sv: bool,

    /// Opt-in unified structural variant calling engine (local: local split/clip/indel stage; graph: local + assembly/graph reconstruction; full: complete local + graph + long-range/BND pipeline; off: disable SV calling, equivalent to -U/--nosv). Active modes (local|graph|full) require --compat=off (or a --preset that enables --compat=off) and stamp `##VarDictRustSv=mode=<MODE>` in the VCF header [default when omitted: legacy; bare flag: full]
    #[arg(
        long = "sv",
        value_name = "local|graph|full|off",
        num_args = 0..=1,
        default_missing_value = "full",
        require_equals = true,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub sv: Vec<String>,

    /// Optional BED/BED.gz tandem-repeat track for repeat-bounded SV clustering and `INFO/SV_TRF` annotation (requires --sv=local|graph|full under --compat=off; #241).
    #[arg(
        long = "sv-tandem-repeats",
        value_name = "BED",
        num_args = 1,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub sv_tandem_repeats: Option<String>,

    /// Optional BED/BED.gz blacklist track for soft `FILTER=Blacklist` annotation on SVs (requires --sv=local|graph|full under --compat=off; never hard-drops calls; #241).
    #[arg(
        long = "sv-blacklist",
        value_name = "BED",
        num_args = 1,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub sv_blacklist: Option<String>,

    /// Optional repeatable BED/BED.gz RepeatMasker track(s) for `INFO/SV_RMSK` annotation and Rule M-RMSK donor repeat collapse (requires --sv=local|graph|full under --compat=off; #241).
    #[arg(
        long = "sv-rmsk",
        value_name = "BED",
        num_args = 1,
        action = clap::ArgAction::Append,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub sv_rmsk: Vec<String>,

    /// SV minimum length. [default: 1000]
    #[arg(
        short = 'L',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub sv_min_len: Vec<u32>,

    /// Expected mean insert size (bp) for discordant-pair SV detection. [default: 300]
    #[arg(
        short = 'w',
        long = "insert-size",
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub sv_read_len: Vec<u32>,

    /// Insert-size standard deviation (bp) for discordant-pair SV detection. [default: 100]
    #[arg(
        short = 'W',
        long = "insert-std",
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub sv_flanking: Vec<u32>,

    /// Insert-size SD multiplier for discordant-pair SV threshold (insert_size + A * insert_std). [default: 4]
    #[arg(
        short = 'A',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub sv_min_af: Vec<u32>,

    /// Indel size. [default: 50]
    #[arg(
        short = 'I',
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub indel_size: Vec<u32>,

    /// Chimeric read handling.
    #[arg(
        long = "chimeric",
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub chimeric: bool,

    /// Delete/dup variant handling.
    #[arg(
        long = "deldupvar",
        help_heading = "Structural Variants & Complex Indels"
    )]
    pub deldupvar: bool,

    // ── 7. Performance & Concurrency ─────────────────────────────────────────
    // Dev note: ports CmdParser.java:162, 617-628 (`readThreadsCount`); `usize::MAX` is the
    // bare-flag sentinel, `--threads` is the GNU long alias, and absent `-th` stays all-cores
    // (or `RAYON_NUM_THREADS`) as a deliberate performance-only default over Java's 1 thread
    // (task P1 report).
    /// Threads (`-th [INT]` / `--threads [INT]`). Bare `-th` uses all available cores; explicit `-th 0` clamps to `1`; omitting `-th` defaults to `RAYON_NUM_THREADS` or all cores.
    #[arg(
        long = "threads",
        num_args(0..=1),
        require_equals = true,
        default_missing_value = "\x00all_cores",
        value_parser = parse_threads_cli_value,
        help_heading = "Performance & Concurrency"
    )]
    pub threads: Option<usize>,

    /// Advanced: region tile size (bp) for bounded-memory WGS. [default: auto]
    #[arg(
        long = "tile-size",
        num_args = 1,
        value_parser = vardictrust_core::config::parse_java_number_u32,
        help_heading = "Performance & Concurrency"
    )]
    pub tile_size: Vec<u32>,

    /// Positional BED file (when -R absent).
    pub bed: Option<String>,
}

fn all_cores() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
}

impl Cli {
    /// Convert CLI args to a core Config (first-wins on repeated scalar options per Commons-CLI),
    /// isolated from host `RAYON_NUM_THREADS` for deterministic unit tests.
    pub fn to_config(
        &self,
    ) -> Result<vardictrust_core::config::Config, vardictrust_core::types::VardictError> {
        self.to_config_with_rayon_env(None)
    }

    /// Convert CLI args to a core Config (first-wins on repeated scalar options per Commons-CLI),
    /// consulting `rayon_env` (`RAYON_NUM_THREADS`) when `-th` / `--threads` was not passed.
    pub fn to_config_with_rayon_env(
        &self,
        rayon_env: Option<&str>,
    ) -> Result<vardictrust_core::config::Config, vardictrust_core::types::VardictError> {
        let _ = (&self.completions, self.manpage);
        let mut resolved_preset: Option<vardictrust_core::config::WorkflowPreset> = None;
        for raw_preset in &self.preset {
            let parsed = vardictrust_core::config::parse_workflow_preset(raw_preset)?;
            if let Some(prev) = resolved_preset {
                if prev != parsed {
                    return Err(vardictrust_core::types::VardictError::Parse(format!(
                        "Conflicting --preset values: cannot combine '{prev}' and '{parsed}'"
                    )));
                }
            } else {
                resolved_preset = Some(parsed);
            }
        }

        let compat_rank = |t: vardictrust_core::config::CompatTarget| -> u8 {
            match t {
                vardictrust_core::config::CompatTarget::VardictJava183 => 0,
                vardictrust_core::config::CompatTarget::V1_1 => 1,
                vardictrust_core::config::CompatTarget::V1_2 => 2,
                vardictrust_core::config::CompatTarget::V1_3 => 3,
                vardictrust_core::config::CompatTarget::Off => 4,
                _ => 5,
            }
        };
        let mut resolved_compat: Option<vardictrust_core::config::CompatTarget> = None;
        let mut compat_conflict: Option<(
            vardictrust_core::config::CompatTarget,
            vardictrust_core::config::CompatTarget,
        )> = None;
        for raw_target in &self.compat {
            let parsed = vardictrust_core::config::parse_compat_target(raw_target)?;
            if let Some(prev) = resolved_compat {
                if prev != parsed && compat_conflict.is_none() {
                    let pair = if compat_rank(prev) <= compat_rank(parsed) {
                        (prev, parsed)
                    } else {
                        (parsed, prev)
                    };
                    compat_conflict = Some(pair);
                }
            } else {
                resolved_compat = Some(parsed);
            }
        }
        if let Some((first, second)) = compat_conflict {
            return Err(vardictrust_core::types::VardictError::Parse(format!(
                "Conflicting --compat targets: cannot combine '{first}' and '{second}'"
            )));
        }
        if self.parity {
            if let Some(non_parity) = resolved_compat
                .filter(|&t| t != vardictrust_core::config::CompatTarget::VardictJava183)
            {
                return Err(vardictrust_core::types::VardictError::Parse(format!(
                    "Conflicting flags: --parity cannot be combined with --compat {non_parity}"
                )));
            }
        }
        let compat_target = if resolved_preset.is_some() {
            if self.parity
                || resolved_compat == Some(vardictrust_core::config::CompatTarget::VardictJava183)
            {
                return Err(vardictrust_core::types::VardictError::Parse(
                    "Conflicting flags: --preset cannot be combined with --parity or --compat=vardictjava"
                        .to_string(),
                ));
            }
            resolved_compat.unwrap_or(vardictrust_core::config::CompatTarget::Off)
        } else {
            resolved_compat.unwrap_or(vardictrust_core::config::CompatTarget::VardictJava183)
        };

        let base = resolved_preset.map_or_else(
            vardictrust_core::config::Config::default,
            vardictrust_core::config::Config::from_preset,
        );

        if let Some(raw) = self.validation_stringency.first() {
            if raw.eq_ignore_ascii_case("SILENT") || raw.eq_ignore_ascii_case("LENIENT") {
                // Supported no-op: matches noodles lenient decoding.
            } else if raw.eq_ignore_ascii_case("STRICT") {
                return Err(vardictrust_core::types::VardictError::Unsupported(
                    "-VS STRICT not implemented in VarDictRust; use VarDictJava".to_string(),
                ));
            } else {
                return Err(vardictrust_core::types::VardictError::Parse(format!(
                    "Invalid ValidationStringency '{raw}'; expected SILENT, LENIENT, or STRICT"
                )));
            }
        }

        let flag_filter_raw = self
            .flag_filter
            .first()
            .map(|s| s.as_str())
            .unwrap_or(base.samfilter_raw.as_str());
        let decoded_flag =
            vardictrust_core::config::java_integer_decode(flag_filter_raw).map_err(|e| {
                vardictrust_core::types::VardictError::Parse(format!(
                    "Invalid -F value '{}': {}",
                    flag_filter_raw, e
                ))
            })?;
        let flag_filter = decoded_flag as u32;

        let tile_size = self.tile_size.first().copied();
        if let Some(0) = tile_size {
            return Err(vardictrust_core::types::VardictError::Parse(
                "Invalid --tile-size: 0. Tile size must be >= 1".into(),
            ));
        }
        if let Some(n) = tile_size {
            if n > vardictrust_core::MAX_TILE_SIZE {
                return Err(vardictrust_core::types::VardictError::Parse(format!(
                    "Invalid --tile-size: {}. Must be <= {} to avoid u32 wrap",
                    n,
                    vardictrust_core::MAX_TILE_SIZE
                )));
            }
        }

        let (parsed_freq, af_threshold, af_threshold_truthy_zero, af_threshold_raw) =
            if let Some(freq_str) = self.freq.first().map(String::as_str) {
                let parsed: f64 = vardictrust_core::config::parse_java_number_f64(freq_str)
                    .map_err(|e| {
                        vardictrust_core::types::VardictError::Parse(format!(
                            "Invalid -f value '{freq_str}': {e}"
                        ))
                    })?;
                if !parsed.is_finite() {
                    return Err(vardictrust_core::types::VardictError::Parse(format!(
                        "Invalid -f value '{freq_str}': must be a finite number"
                    )));
                }
                let trimmed = freq_str.trim();
                let af_raw = if parsed >= 0.0 {
                    let cleaned = trimmed
                        .strip_suffix(['f', 'F', 'd', 'D'])
                        .unwrap_or(trimmed);
                    let (_, norm_raw) =
                        vardictrust_core::config::validate_vcf_nonneg_float_token(cleaned)
                            .map_err(|reason| {
                                vardictrust_core::types::VardictError::Parse(format!(
                                    "Invalid -f value '{freq_str}': {reason}"
                                ))
                            })?;
                    Some(norm_raw.to_string())
                } else {
                    None
                };
                // In Perl (`var2vcf_valid.pl:21`: `my $Freq = $opt_f ? $opt_f : 0.02;`),
                // only `"0"` (or `""`) is falsy; non-`"0"` zero spellings such as `"0.0"`
                // or `"0.00"` are truthy strings in Perl boolean context and keep `0.0`.
                let truthy_zero = parsed == 0.0 && trimmed != "0";
                let af_thr = if parsed == 0.0 { 0.0 } else { parsed };
                (parsed, af_thr, truthy_zero, af_raw)
            } else {
                (
                    base.freq,
                    base.af_threshold,
                    base.af_threshold_truthy_zero,
                    base.af_threshold_raw,
                )
            };

        let sample_regexp = match self.sample_regexp.first() {
            Some(raw) => vardictrust_core::config::validate_sample_regexp(raw)
                .map_err(vardictrust_core::types::VardictError::Parse)?
                .map(|_| raw.clone()),
            None => None,
        };
        if !self.bam.is_empty() && !self.input.is_empty() {
            return Err(vardictrust_core::types::VardictError::Parse(
                "Conflicting configuration: -b/--bam and --input cannot be combined".to_string(),
            ));
        }
        let mut hybrid_bam1_inputs: Vec<vardictrust_core::hybrid::TaggedBamPath> = Vec::new();
        let mut hybrid_bam2_inputs: Vec<vardictrust_core::hybrid::TaggedBamPath> = Vec::new();
        let (bam_str, has_explicit_platform_inputs) = if !self.input.is_empty() {
            let strip_side_prefix =
                |raw_side: &str,
                 is_normal: bool|
                 -> Result<String, vardictrust_core::types::VardictError> {
                    let s = raw_side.trim();
                    if s.is_empty() {
                        return Err(vardictrust_core::types::VardictError::Parse(
                            "Invalid --input: empty path".to_string(),
                        ));
                    }
                    if std::path::Path::new(s).exists() {
                        return Ok(s.to_string());
                    }
                    let stripped = if is_normal {
                        s.strip_prefix("normal:")
                            .or_else(|| s.strip_prefix("NORMAL:"))
                    } else {
                        s.strip_prefix("tumor:")
                            .or_else(|| s.strip_prefix("TUMOR:"))
                    };
                    match stripped {
                        Some(rest) => {
                            let r = rest.trim();
                            if r.is_empty() {
                                return Err(vardictrust_core::types::VardictError::Parse(format!(
                                    "Invalid --input '{s}': missing path after side prefix"
                                )));
                            }
                            Ok(r.to_string())
                        }
                        None => Ok(s.to_string()),
                    }
                };
            for raw in &self.input {
                let s = raw.trim();
                if s.is_empty() {
                    return Err(vardictrust_core::types::VardictError::Parse(
                        "Invalid --input: empty value".to_string(),
                    ));
                }
                if !std::path::Path::new(s).exists() && s.contains('|') {
                    let mut sides = s.split('|');
                    let t_raw = sides.next().unwrap_or("");
                    let n_raw = sides.next().unwrap_or("");
                    if sides.next().is_some() {
                        return Err(vardictrust_core::types::VardictError::Parse(format!(
                            "Invalid --input '{s}': at most one '|' tumor|normal separator is allowed"
                        )));
                    }
                    let t_clean = strip_side_prefix(t_raw, false)?;
                    let n_clean = strip_side_prefix(n_raw, true)?;
                    hybrid_bam1_inputs.push(vardictrust_core::hybrid::parse_single_tagged_input(
                        &t_clean,
                    )?);
                    hybrid_bam2_inputs.push(vardictrust_core::hybrid::parse_single_tagged_input(
                        &n_clean,
                    )?);
                } else if !std::path::Path::new(s).exists()
                    && (s.starts_with("tumor:") || s.starts_with("TUMOR:"))
                {
                    let clean = strip_side_prefix(s, false)?;
                    hybrid_bam1_inputs
                        .push(vardictrust_core::hybrid::parse_single_tagged_input(&clean)?);
                } else if !std::path::Path::new(s).exists()
                    && (s.starts_with("normal:") || s.starts_with("NORMAL:"))
                {
                    let clean = strip_side_prefix(s, true)?;
                    hybrid_bam2_inputs
                        .push(vardictrust_core::hybrid::parse_single_tagged_input(&clean)?);
                } else {
                    hybrid_bam1_inputs
                        .push(vardictrust_core::hybrid::parse_single_tagged_input(s)?);
                }
            }
            if hybrid_bam1_inputs.is_empty() {
                return Err(vardictrust_core::types::VardictError::Parse(
                    "Invalid --input: at least one single-sample or tumor input is required"
                        .to_string(),
                ));
            }
            let t_disp = hybrid_bam1_inputs
                .iter()
                .map(|t| t.path.as_str())
                .collect::<Vec<_>>()
                .join(":");
            let joined = if hybrid_bam2_inputs.is_empty() {
                t_disp
            } else {
                let n_disp = hybrid_bam2_inputs
                    .iter()
                    .map(|t| t.path.as_str())
                    .collect::<Vec<_>>()
                    .join(":");
                format!("{t_disp}|{n_disp}")
            };
            (joined, true)
        } else {
            let b = self.bam.first().cloned().unwrap_or_default();
            let explicit = vardictrust_core::hybrid::spec_has_explicit_platform_tags(&b);
            (b, explicit)
        };
        let region_opt = self.region.first().cloned();
        if resolved_preset == Some(vardictrust_core::config::WorkflowPreset::Amplicon) {
            if region_opt.is_some() {
                return Err(vardictrust_core::types::VardictError::Parse(
                    "--preset amplicon requires an 8-column amplicon BED file and cannot be combined with -R / --region"
                        .to_string(),
                ));
            }
            if self.splice {
                return Err(vardictrust_core::types::VardictError::Parse(
                    "--preset amplicon cannot be combined with -i / --splice".to_string(),
                ));
            }
        }
        let explicit_sample = self.sample.first().map(String::as_str);
        let sample_explicit = explicit_sample.is_some();
        let sample = vardictrust_core::config::resolve_sample_names(
            &bam_str,
            explicit_sample,
            sample_regexp.as_deref(),
            region_opt.is_some(),
            self.emit_intermediate || self.splice,
        );

        let col_chr = self.col_chr.first().copied();
        let col_start = self.col_start.first().copied();
        let col_end = self.col_end.first().copied();
        let col_seg_start = self.col_seg_start.first().copied();
        let col_seg_end = self.col_seg_end.first().copied();
        let col_gene = self.col_gene.first().copied();

        if region_opt.is_none() {
            for (flag, val) in [
                ("-c", col_chr),
                ("-S", col_start),
                ("-E", col_end),
                ("-s", col_seg_start),
                ("-e", col_seg_end),
            ] {
                if val == Some(0) {
                    return Err(vardictrust_core::types::VardictError::Parse(format!(
                        "Invalid {flag} value: 0. BED column indices are 1-based and must be >= 1"
                    )));
                }
            }
        }

        let resolved_col_chr = col_chr.map(|c| c.saturating_sub(1)).unwrap_or(base.col_chr);
        let resolved_col_start = col_start
            .map(|s| s.saturating_sub(1))
            .unwrap_or(base.col_start);
        let resolved_col_end = col_end.map(|e| e.saturating_sub(1)).unwrap_or(base.col_end);
        let resolved_col_seg_start = col_seg_start
            .map(|s| s.saturating_sub(1))
            .or_else(|| col_start.map(|s| s.saturating_sub(1)))
            .unwrap_or(base.col_seg_start);
        let resolved_col_seg_end = col_seg_end
            .map(|e| e.saturating_sub(1))
            .or_else(|| col_end.map(|e| e.saturating_sub(1)))
            .unwrap_or(base.col_seg_end);
        let resolved_col_gene = vardictrust_core::regions::resolve_preset_col_gene(
            resolved_preset,
            col_gene,
            (resolved_col_chr, resolved_col_start, resolved_col_end),
            resolved_col_seg_start,
            resolved_col_seg_end,
            base.col_gene,
        );
        let resolved_column_for_chromosome = col_chr
            .map(|c| c.saturating_sub(1))
            .or(base.column_for_chromosome);

        let amplicon = if let Some(raw) = self.amplicon.first() {
            if parse_amplicon_opt(raw).is_none() {
                return Err(vardictrust_core::types::VardictError::Parse(format!(
                    "invalid -a/--amplicon value '{raw}': expected DISTANCE:OVERLAP (e.g. 10:0.95)"
                )));
            }
            Some(raw.clone())
        } else {
            base.amplicon
        };
        if self.amplicon_single_primer
            && amplicon.is_none()
            && resolved_preset.is_some()
            && region_opt.is_none()
        {
            return Err(vardictrust_core::types::VardictError::Parse(
                "--amplicon-single-primer (-sp) with --preset wgs|somatic|wes|ctdna|hifi|ont|ultima requires explicit -a (or use --preset amplicon)"
                    .to_string(),
            ));
        }
        if self.amplicon_single_primer
            && (region_opt.is_some() || (amplicon.is_none() && self.bed.is_none()))
        {
            return Err(vardictrust_core::types::VardictError::Parse(
                "--amplicon-single-primer (-sp) requires amplicon mode (-a or an 8-column amplicon BED)"
                    .to_string(),
            ));
        }

        let (zero_based, zero_based_defined) = if !self.zero_based.is_empty() {
            (self.zero_based.first().is_some_and(|&v| v == 1), true)
        } else if region_opt.is_some() {
            (false, false)
        } else {
            (base.zero_based, base.zero_based_defined)
        };

        let (vcf_pval, vcf_pval_raw) = match self.vcf_pval.first() {
            Some((val, raw)) => (*val, Some(raw.clone())),
            None => (base.vcf_pval, base.vcf_pval_raw),
        };
        let resolved_min_reads = self.min_reads.first().copied().unwrap_or(base.min_reads);
        let resolved_base_qual = self.base_qual.first().copied().unwrap_or(base.base_qual);
        let mut resolved_vcf_min_vd = self.vcf_min_vd.first().cloned().or(base.vcf_min_vd);
        let mut resolved_vcf_qmean = self.vcf_qmean.first().cloned().or(base.vcf_qmean);
        if resolved_preset.is_some() {
            if !self.min_reads.is_empty() && self.vcf_min_vd.is_empty() {
                if let Some(ref cur) = resolved_vcf_min_vd {
                    let explicit_vd = i32::try_from(resolved_min_reads).unwrap_or(i32::MAX);
                    if explicit_vd < cur.value {
                        resolved_vcf_min_vd =
                            Some(vardictrust_core::config::VcfThreshold::new(explicit_vd));
                    }
                }
            }
            if !self.base_qual.is_empty() && self.vcf_qmean.is_empty() {
                let cur_qmean = resolved_vcf_qmean.as_ref().map_or(22.5, |t| t.value);
                let explicit_q = resolved_base_qual.max(0.0);
                if explicit_q < cur_qmean {
                    resolved_vcf_qmean =
                        Some(vardictrust_core::config::VcfThreshold::new(explicit_q));
                }
            }
        }

        let sv_mode = {
            let mut first_sv = None;
            for raw_sv in &self.sv {
                let parsed = vardictrust_core::config::parse_sv_mode(raw_sv)?;
                if first_sv.is_none() {
                    first_sv = Some(parsed);
                }
            }
            first_sv.unwrap_or(base.sv_mode)
        };

        let mut cfg = vardictrust_core::config::Config {
            exception_counter: base.exception_counter,
            reference: self.reference.first().cloned().unwrap_or(base.reference),
            bam: bam_str,
            freq: parsed_freq,
            // The writer's $Freq is the literal -f value even under -p (perl
            // receives -f from the pipeline, not java's pileup override).
            af_threshold,
            af_threshold_truthy_zero,
            af_threshold_raw,
            sample,
            sample_explicit,
            region: region_opt,
            bed: self.bed.clone(),
            delimiter: self.delimiter.first().cloned().unwrap_or(base.delimiter),
            col_chr: resolved_col_chr,
            col_start: resolved_col_start,
            col_end: resolved_col_end,
            col_seg_start: resolved_col_seg_start,
            col_seg_end: resolved_col_seg_end,
            col_gene: resolved_col_gene,
            column_for_chromosome: resolved_column_for_chromosome,
            // Java: bare -th → availableProcessors (CmdParser.java:621-623),
            // -th N (incl. explicit 0) → max(N,1) (:162). Absent flag consults
            // valid RAYON_NUM_THREADS (>= 1) when provided, else all-cores.
            threads: match self.threads {
                None => rayon_env
                    .and_then(|s| s.parse::<usize>().ok())
                    .filter(|&n| n >= 1)
                    .unwrap_or_else(all_cores),
                Some(n) if n == usize::MAX => all_cores(),
                Some(n) => n.max(1),
            },
            realign: match self.realign.first().copied() {
                Some(1) => 1,
                Some(_) => 0,
                None => base.realign,
            },
            min_reads: resolved_min_reads,
            base_qual: resolved_base_qual,
            map_qual: self.map_qual.first().copied().or(base.map_qual),
            read_pos: self
                .read_pos
                .first()
                .map_or(base.read_pos, |&v| f64::from(v)),
            max_mismatches: self
                .max_mismatches
                .first()
                .copied()
                .unwrap_or(base.max_mismatches),
            max_mismatches_explicit: !self.max_mismatches.is_empty(),
            minmatch: self.minmatch.first().copied().unwrap_or(base.minmatch),
            lofreq: self.min_normal_af.first().copied().unwrap_or(base.lofreq),
            no_sv: self.no_sv || base.no_sv || sv_mode == vardictrust_core::config::SvMode::Off,
            sv_mode,
            sv_min_len: self.sv_min_len.first().copied().unwrap_or(base.sv_min_len),
            emit_intermediate: self.emit_intermediate || base.emit_intermediate,
            fisher: self.fisher || base.fisher,
            tile_size: tile_size.or(base.tile_size),
            amplicon,
            amplicon_single_primer: self.amplicon_single_primer || base.amplicon_single_primer,
            extension: self.extension.first().copied().unwrap_or(base.extension),
            extension_nuc: self
                .extension_nuc
                .first()
                .copied()
                .unwrap_or(base.extension_nuc),
            three_prime: self.three_prime || base.three_prime,
            min_reads_bias: self
                .min_reads_bias
                .first()
                .copied()
                .unwrap_or(base.min_reads_bias),
            qratio: self.qratio.first().copied().unwrap_or(base.qratio),
            out_mapq: self.out_mapq.first().copied().unwrap_or(base.out_mapq),
            indel_size: self.indel_size.first().copied().unwrap_or(base.indel_size),
            zero_based,
            zero_based_defined,
            flag_filter,
            samfilter_raw: flag_filter_raw.to_string(),
            sv_read_len: self
                .sv_read_len
                .first()
                .copied()
                .unwrap_or(base.sv_read_len),
            sv_flanking: self
                .sv_flanking
                .first()
                .copied()
                .unwrap_or(base.sv_flanking),
            sv_min_af: self.sv_min_af.first().copied().unwrap_or(base.sv_min_af),
            max_region_len: self
                .max_region_len
                .first()
                .copied()
                .unwrap_or(base.max_region_len),
            mfreq: self.mfreq.first().copied().unwrap_or(base.mfreq),
            nmfreq: self.nmfreq.first().copied().unwrap_or(base.nmfreq),
            chimeric: self.chimeric || base.chimeric,
            deldupvar: self.deldupvar || base.deldupvar,
            splice: self.splice || base.splice,
            pileup: self.pileup || base.pileup,
            pileup_sort: self.pileup_sort || base.pileup_sort,
            debug: self.debug || base.debug,
            // ports CmdParser.java:171-176: bare -DP → "OUT"; unknown
            // values silently fall back to "OUT" (only ERR is honored).
            debug_print: self
                .debug_print
                .first()
                .map(|v| {
                    if v == "ERR" {
                        v.clone()
                    } else {
                        "OUT".to_string()
                    }
                })
                .or(base.debug_print),
            crispr_cutting_site: self
                .crispr_cutting_site
                .first()
                .copied()
                .or(base.crispr_cutting_site),
            crispr_flanking_size: self
                .crispr_flanking_size
                .first()
                .copied()
                .or(base.crispr_flanking_size),
            column_header: self.column_header || base.column_header,
            dedup: self.dedup || base.dedup,
            adaptor: self
                .adaptor
                .first()
                .map(|s| s.split(',').map(|x| x.to_string()).collect())
                .unwrap_or(base.adaptor),
            verbose: self.verbose || base.verbose,
            unique_mode_alignment_enabled: self.unique_mode_alignment_enabled
                || base.unique_mode_alignment_enabled,
            unique_mode_second_in_pair_enabled: self.unique_mode_second_in_pair_enabled
                || base.unique_mode_second_in_pair_enabled,
            omit_end_tag: self.no_end || !self.col_end.is_empty(),
            vcf_no_end_explicit: self.no_end || base.vcf_no_end_explicit,
            include_n: self.include_n || base.include_n,
            output_path: self.output.first().cloned().or(base.output_path),
            index_output: self.tbi || base.index_output,
            stats_json_path: self.stats_json.first().cloned().or(base.stats_json_path),
            trim_bases_after: self
                .trim_bases_after
                .first()
                .copied()
                .unwrap_or(base.trim_bases_after),
            sample_regexp,
            index_csi: self.index_csi || base.index_csi,
            vcf_pass_only: self.pass_only || base.vcf_pass_only,
            vcf_paired_strict: self.paired_strict || base.vcf_paired_strict,
            vcf_pval,
            vcf_pval_raw,
            vcf_min_splitreads: self
                .min_splitreads
                .first()
                .copied()
                .unwrap_or(base.vcf_min_splitreads),
            vcf_min_splitreads_explicit: !self.min_splitreads.is_empty()
                || base.vcf_min_splitreads_explicit,
            vcf_pstd_filter: if self.no_pstd_filter {
                false
            } else {
                base.vcf_pstd_filter
            },
            vcf_af: self.vcf_af.first().cloned().or(if self.freq.is_empty() {
                base.vcf_af
            } else {
                None
            }),
            vcf_min_depth: self.vcf_min_depth.first().cloned().or(base.vcf_min_depth),
            vcf_min_vd: resolved_vcf_min_vd,
            vcf_qmean: resolved_vcf_qmean,
            vcf_mapq: self.vcf_mapq.first().cloned().or(base.vcf_mapq),
            vcf_pmean: self.vcf_pmean.first().cloned().or(base.vcf_pmean),
            vcf_sn: self.vcf_sn.first().cloned().or(base.vcf_sn),
            vcf_max_nm: self.vcf_max_nm.first().cloned().or(base.vcf_max_nm),
            vcf_gt_freq: self.vcf_gt_freq.first().copied().or(base.vcf_gt_freq),
            vcf_msi: self.vcf_msi.first().cloned().or(base.vcf_msi),
            vcf_cluster_dist: self
                .vcf_cluster_dist
                .first()
                .cloned()
                .or(base.vcf_cluster_dist),
            compat: compat_target.profile(),
            preset: resolved_preset,
            vcf_all_alleles: self.vcf_all_alleles || base.vcf_all_alleles,
            orientation_bias: {
                let mut first_ob = None;
                for raw_ob in &self.orientation_bias {
                    let parsed = vardictrust_core::config::parse_orientation_bias_spec(raw_ob)?;
                    if first_ob.is_none() {
                        first_ob = Some(parsed);
                    }
                }
                first_ob.or(base.orientation_bias)
            },
            methylation: self.methylation || base.methylation,
            noise_model: {
                let mut first_nm: Option<Option<vardictrust_core::noise::NoiseModelConfig>> = None;
                for raw_nm in &self.noise_model {
                    let parsed = vardictrust_core::noise::parse_noise_model_spec(raw_nm)?;
                    if first_nm.is_none() {
                        first_nm = Some(parsed);
                    }
                }
                first_nm.unwrap_or(base.noise_model)
            },
            noise_model_explicit_off: self
                .noise_model
                .iter()
                .any(|s| s.trim().eq_ignore_ascii_case("off"))
                || base.noise_model_explicit_off,
            hotspot: {
                let mut first_hs: Option<Option<vardictrust_core::hotspot::HotspotConfig>> = None;
                for raw_hs in &self.hotspot {
                    let parsed = vardictrust_core::hotspot::parse_hotspot_spec(raw_hs)?;
                    if first_hs.is_none() {
                        first_hs = Some(parsed);
                    }
                }
                first_hs.unwrap_or(base.hotspot)
            },
            hotspot_catalog: base.hotspot_catalog,
            hybrid_plan: base.hybrid_plan,
            has_explicit_platform_inputs: has_explicit_platform_inputs
                || base.has_explicit_platform_inputs,
            hybrid_bam1_inputs: if !hybrid_bam1_inputs.is_empty() {
                hybrid_bam1_inputs
            } else {
                base.hybrid_bam1_inputs
            },
            hybrid_bam2_inputs: if !hybrid_bam2_inputs.is_empty() {
                hybrid_bam2_inputs
            } else {
                base.hybrid_bam2_inputs
            },
            pre_vcf_audit: None,
            sv_tandem_repeats: self.sv_tandem_repeats.clone().or(base.sv_tandem_repeats),
            sv_blacklist: self.sv_blacklist.clone().or(base.sv_blacklist),
            sv_rmsk: if !self.sv_rmsk.is_empty() {
                self.sv_rmsk.clone()
            } else {
                base.sv_rmsk
            },
            sv_tracks: base.sv_tracks,
        };
        cfg.apply_pileup_overrides();
        cfg.validate_vcf_thresholds()?;
        Ok(cfg)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(flags: &[&str]) -> Vec<String> {
        std::iter::once("vardictrust".to_string())
            .chain(flags.iter().map(|s| s.to_string()))
            .collect()
    }

    fn run_bash_comp(
        work_dir: &std::path::Path,
        script_path: &std::path::Path,
        words: &[&str],
        cword: usize,
        comp_line: Option<&str>,
    ) -> Vec<String> {
        let mut cmd = std::process::Command::new("bash");
        cmd.current_dir(work_dir)
            .args([
                "--norc",
                "--noprofile",
                "-u",
                "-c",
                concat!(
                    "source \"$1\"; shift; ",
                    "COMP_CWORD=\"$1\"; shift; ",
                    "if [[ \"$1\" == \"1\" ]]; then COMP_LINE=\"$2\"; COMP_POINT=\"${#COMP_LINE}\"; else unset COMP_LINE COMP_POINT; fi; ",
                    "shift 2; ",
                    "COMP_WORDS=(\"$@\"); ",
                    "_vardictrust; ",
                    "if [[ ${#COMPREPLY[@]} -gt 0 ]]; then printf '%s\\n' \"${COMPREPLY[@]}\"; fi"
                ),
                "_",
            ])
            .arg(script_path)
            .arg(cword.to_string())
            .arg(if comp_line.is_some() { "1" } else { "0" })
            .arg(comp_line.unwrap_or(""))
            .args(words);
        let out = cmd.output().expect("invoke _vardictrust under bash");
        assert!(
            out.status.success(),
            "bash completion failed for {words:?} (cword={cword}, line={comp_line:?}): {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let mut items: Vec<String> = String::from_utf8(out.stdout)
            .expect("utf8 COMPREPLY")
            .lines()
            .map(ToOwned::to_owned)
            .collect();
        items.sort();
        items
    }

    #[test]
    fn unsupported_flag_errors() {
        assert!(check_unsupported(&args(&["-C"])).is_err());
        assert!(check_unsupported(&args(&["--downsample=0.5"])).is_err());
        assert!(check_unsupported(&args(&["-downsample=0.5"])).is_err());
        // -Z is Java's downsampling fraction (CmdParser.java:125-127, 433-440).
        assert!(check_unsupported(&args(&["-Z", "0.7"])).is_err());
        assert!(matches!(
            check_unsupported(&args(&["-Z0.7"])),
            Err(vardictrust_core::types::VardictError::Unsupported(_))
        ));
        for clustered_eq in ["-uZ=0.5", "-pC"] {
            assert!(
                matches!(
                    check_unsupported(&args(&[clustered_eq])),
                    Err(vardictrust_core::types::VardictError::Unsupported(_))
                ),
                "{clustered_eq} must fail with VardictError::Unsupported"
            );
        }
        // -n, -T, -trim, --trim, -VS, --VS are now supported in CLI parsing
        for supported in ["-pT=5", "-un=RG", "-T", "--trim", "-VS", "--VS"] {
            assert!(
                check_unsupported(&args(&[supported, "SILENT"])).is_ok(),
                "{supported} must pass check_unsupported"
            );
        }
    }

    #[test]
    fn supported_flag_passes() {
        assert!(check_unsupported(&args(&["-f", "0.05", "-G", "ref.fa"])).is_ok());
        assert!(check_unsupported(&args(&["-D"])).is_ok());
        assert!(check_unsupported(&args(&["--debug"])).is_ok());
        assert!(check_unsupported(&args(&["-h"])).is_ok());
        assert!(check_unsupported(&args(&["-t"])).is_ok());
    }

    #[test]
    fn t_is_dedup_not_threads() {
        // ports CmdParser.java:70 `config.removeDuplicatedReads = cmd.hasOption("t")`
        let cli = Cli::try_parse_from(args(&["-G", "r.fa", "-b", "a.bam", "-t"])).unwrap();
        assert!(cli.dedup);
        assert!(cli.threads.is_none());
        assert!(!cli.column_header);
    }
    #[test]
    fn th_is_threads() {
        // ports CmdParser.java:480 (option th), 617-628 (readThreadsCount)
        let cli = Cli::try_parse_from(super::normalize_args(&args(&[
            "-G", "r.fa", "-b", "a.bam", "-th", "4",
        ])))
        .unwrap();
        assert_eq!(cli.threads, Some(4));
        let cli = Cli::try_parse_from(super::normalize_args(&args(&[
            "-G", "r.fa", "-b", "a.bam", "-th=2", "--th", "8",
        ])))
        .unwrap();
        assert_eq!(cli.threads, Some(2)); // first-wins (CmdParser.java)
    }

    #[test]
    fn bare_th_means_all_cores() {
        // ports CmdParser.java:621-623: -th without value → availableProcessors
        // (usize::MAX is the bare-flag sentinel, resolved in to_config).
        let cli = Cli::try_parse_from(super::normalize_args(&args(&[
            "-b", "a.bam", "-G", "r.fa", "-th",
        ])))
        .unwrap();
        assert_eq!(cli.threads, Some(usize::MAX));
        assert_eq!(cli.to_config().unwrap().threads, all_cores());
    }

    #[test]
    fn explicit_zero_threads_means_one() {
        // ports CmdParser.java:162: config.threads = max(readThreadsCount(), 1),
        // so -th 0 clamps to a single thread (NOT all cores — Java's bare -th
        // case is the only one mapping to availableProcessors).
        let cli = Cli::try_parse_from(super::normalize_args(&args(&[
            "-b", "a.bam", "-G", "r.fa", "-th", "0",
        ])))
        .unwrap();
        assert_eq!(cli.threads, Some(0));
        assert_eq!(cli.to_config().unwrap().threads, 1);
    }

    #[test]
    fn absent_threads_stays_all_cores() {
        // Deliberate divergence over Java's 1-thread default (task P1 report):
        // no -th at all → all cores, perf-only, no output effect.
        let cli = Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa"])).unwrap();
        assert!(cli.threads.is_none());
        assert_eq!(cli.to_config().unwrap().threads, all_cores());
    }

    #[test]
    fn dp_normalizes_bare_and_unknown_to_out() {
        // ports CmdParser.java:171-176 + :505-508: getOptionValue("DP","OUT")
        // + switch default arm — bare --DP → OUT, "ERR" → ERR,
        // anything else → OUT. ("DP" is long-only in commons-cli too.)
        for (argv, expect) in [
            (vec!["--DP"], "OUT"),
            (vec!["--DP", "ERR"], "ERR"),
            (vec!["--DP", "BOGUS"], "OUT"),
        ] {
            let mut a = vec!["-b", "a.bam", "-G", "r.fa"];
            a.extend(&argv);
            let cli = Cli::try_parse_from(super::normalize_args(&args(&a))).unwrap();
            assert_eq!(
                cli.to_config().unwrap().debug_print.as_deref(),
                Some(expect),
                "argv={argv:?}"
            );
        }
    }

    #[test]
    fn invalid_flag_filter_returns_parse_error() {
        let cli = Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-F", "bogus"])).unwrap();
        let err = cli.to_config().unwrap_err();
        assert!(matches!(
            err,
            vardictrust_core::types::VardictError::Parse(_)
        ));
        assert!(err.to_string().contains("Invalid -F value 'bogus'"));
    }

    #[test]
    fn tile_size_zero_returns_parse_error() {
        let cli =
            Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "--tile-size", "0"])).unwrap();
        let err = cli.to_config().unwrap_err();
        assert!(matches!(
            err,
            vardictrust_core::types::VardictError::Parse(_)
        ));
        assert!(err.to_string().contains("Invalid --tile-size: 0"));
    }

    #[test]
    fn tile_size_max_boundary_500mbp() {
        let ok_cli = Cli::try_parse_from(args(&[
            "-b",
            "a.bam",
            "-G",
            "r.fa",
            "--tile-size",
            "500000000",
        ]))
        .unwrap();
        assert_eq!(
            ok_cli.to_config().unwrap().tile_size,
            Some(vardictrust_core::MAX_TILE_SIZE)
        );

        let err_cli = Cli::try_parse_from(args(&[
            "-b",
            "a.bam",
            "-G",
            "r.fa",
            "--tile-size",
            "500000001",
        ]))
        .unwrap();
        let err = err_cli.to_config().unwrap_err();
        assert!(matches!(
            err,
            vardictrust_core::types::VardictError::Parse(_)
        ));
        assert!(err.to_string().contains("Must be <= 500000000"));
    }

    #[test]
    fn h_prints_header_not_help() {
        // ports CmdParser.java:67 `config.printHeader = cmd.hasOption('h')`
        let cli = Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-h"])).unwrap();
        assert!(cli.column_header);
        let cli = Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "--header"])).unwrap();
        assert!(cli.column_header);
    }

    #[test]
    fn help_is_dash_h_cap_and_long() {
        // ports CmdParser.java:222 (-H/? print help page)
        use clap::error::ErrorKind;
        use clap::CommandFactory;

        let err = Cli::try_parse_from(args(&["-H"])).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::DisplayHelp);
        let err = Cli::try_parse_from(args(&["--help"])).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::DisplayHelp);

        let mut cmd = Cli::command();
        assert_eq!(cmd.get_arguments().count(), 102);
        let short_about = cmd
            .get_about()
            .expect("Cli::command() must define short about")
            .to_string();
        assert_eq!(short_about, env!("CARGO_PKG_DESCRIPTION"));

        let long_version = cmd.render_long_version();
        assert!(
            long_version.contains("License: MIT"),
            "expected 'License: MIT' in render_long_version():\n{long_version}"
        );
        assert!(
            !long_version.contains("GPL"),
            "render_long_version() must not contain 'GPL':\n{long_version}"
        );

        let rendered_help = cmd.render_help().to_string();
        assert!(
            rendered_help.contains("--compat=off"),
            "expected --compat=off in short help:\n{rendered_help}"
        );
        assert!(
            rendered_help.contains("68 CompatProfile")
                && !rendered_help.contains("66 CompatProfile")
                && !rendered_help.contains("65 CompatProfile")
                && !rendered_help.contains("61 CompatProfile")
                && !rendered_help.contains("60 CompatProfile")
                && !rendered_help.contains("59 CompatProfile")
                && !rendered_help.contains("58 CompatProfile")
                && !rendered_help.contains("57 CompatProfile")
                && !rendered_help.contains("55 CompatProfile")
                && !rendered_help.contains("54 CompatProfile")
                && !rendered_help.contains("53 CompatProfile")
                && !rendered_help.contains("52 CompatProfile")
                && !rendered_help.contains("51 CompatProfile")
                && !rendered_help.contains("50 CompatProfile")
                && !rendered_help.contains("49 CompatProfile")
                && !rendered_help.contains("48 CompatProfile")
                && !rendered_help.contains("42 CompatProfile")
                && !rendered_help.contains("41 CompatProfile")
                && !rendered_help.contains("38 CompatProfile")
                && !rendered_help.contains("32 CompatProfile")
                && !rendered_help.contains("21 CompatProfile")
                && !rendered_help.contains("17 CompatProfile")
                && !rendered_help.contains("13 CompatProfile"),
            "expected 68 CompatProfile switches in short help:\n{rendered_help}"
        );
        assert!(
            rendered_help.contains("-h / --header"),
            "expected -h / --header in short help:\n{rendered_help}"
        );
        let rendered_long_help = cmd.render_long_help().to_string();
        assert!(
            rendered_long_help.contains("68 CompatProfile")
                && rendered_long_help.contains("soft_filter_pre_vcf_drops")
                && rendered_long_help.contains("orientation_bias_rc_deamination_coupling")
                && rendered_long_help.contains("hybrid_multi_platform")
                && rendered_long_help.contains("sv_filter_proper_pair_and_dovetail_dup")
                && rendered_long_help.contains("sv_filter_weak_unpaired_split_inv")
                && rendered_long_help.contains("hi_check_bounded_by_af")
                && rendered_long_help.contains("sv_filter_long_unpaired_split_inv")
                && rendered_long_help.contains("somatic_likely_requires_tumor_af_gt_normal")
                && !rendered_long_help.contains("61 CompatProfile")
                && !rendered_long_help.contains("60 CompatProfile")
                && !rendered_long_help.contains("59 CompatProfile")
                && !rendered_long_help.contains("58 CompatProfile")
                && !rendered_long_help.contains("57 CompatProfile")
                && !rendered_long_help.contains("55 CompatProfile")
                && !rendered_long_help.contains("54 CompatProfile")
                && !rendered_long_help.contains("53 CompatProfile")
                && !rendered_long_help.contains("52 CompatProfile")
                && !rendered_long_help.contains("51 CompatProfile")
                && !rendered_long_help.contains("50 CompatProfile")
                && !rendered_long_help.contains("49 CompatProfile")
                && !rendered_long_help.contains("48 CompatProfile")
                && !rendered_long_help.contains("42 CompatProfile")
                && !rendered_long_help.contains("41 CompatProfile")
                && !rendered_long_help.contains("38 CompatProfile")
                && !rendered_long_help.contains("32 CompatProfile")
                && !rendered_long_help.contains("21 CompatProfile")
                && !rendered_long_help.contains("17 CompatProfile")
                && !rendered_long_help.contains("13 CompatProfile"),
            "expected 68 CompatProfile switches in long help:\n{rendered_long_help}"
        );
        assert!(
            rendered_long_help.contains("18/18 var2vcf"),
            "expected 18/18 var2vcf in long help:\n{rendered_long_help}"
        );
        assert!(
            rendered_long_help.contains("--vcf-all-alleles"),
            "expected --vcf-all-alleles in long help:\n{rendered_long_help}"
        );
        assert!(
            rendered_long_help.contains("--orientation-bias")
                && rendered_long_help.contains("--noise-model")
                && rendered_long_help.contains("--methylation")
                && rendered_long_help.contains("--hotspot")
                && rendered_long_help.contains("--sv"),
            "expected --orientation-bias, --noise-model, --methylation, --hotspot, and --sv in long help:\n{rendered_long_help}"
        );
        for heading in [
            "Core Inputs & Outputs",
            "VCF Post-Filtering (var2vcf)",
            "Coordinate & BED Column Mapping",
            "Variant Calling & Quality Thresholds",
            "Modality Flags: Somatic & Amplicon",
            "Structural Variants & Complex Indels",
            "Performance & Concurrency",
        ] {
            assert!(
                rendered_help.contains(heading),
                "missing help heading '{heading}' in:\n{rendered_help}"
            );
        }

        let comp_cli = Cli::try_parse_from(args(&["--completions", "bash"])).unwrap();
        assert_eq!(comp_cli.completions, vec![CompletionShell::Bash]);
        assert!(!comp_cli.manpage);

        let man_cli = Cli::try_parse_from(args(&["--manpage"])).unwrap();
        assert!(man_cli.manpage);
        assert!(man_cli.completions.is_empty());

        let first_wins =
            Cli::try_parse_from(args(&["--completions", "bash", "--completions", "zsh"])).unwrap();
        assert_eq!(first_wins.completions.first(), Some(&CompletionShell::Bash));

        let missing_req = Cli::try_parse_from(args(&[])).unwrap_err();
        assert_eq!(missing_req.kind(), ErrorKind::MissingRequiredArgument);

        let conflict =
            Cli::try_parse_from(args(&["--completions", "bash", "--manpage"])).unwrap_err();
        assert_eq!(conflict.kind(), ErrorKind::ArgumentConflict);

        assert!(check_unsupported(&args(&["-completions"])).is_err());
        assert!(check_unsupported(&args(&["-manpage"])).is_err());
        assert!(check_unsupported(&args(&["-N", "-completions"])).is_ok());

        for shell in [
            CompletionShell::Bash,
            CompletionShell::Zsh,
            CompletionShell::Fish,
        ] {
            let mut buf = Vec::new();
            completions_man::write_completions(shell, &mut buf).unwrap();
            let text = String::from_utf8(buf).unwrap();
            for needle in [
                "--vcf-cluster-dist",
                "--vcf-all-alleles",
                "--all-alleles",
                "--hotspot",
                "--sv",
                "vardictjava vardictjava-1.8.3 1.8.3 v1.1 1.1 v1.2 1.2 v1.3 1.3 off",
                "--completions",
                "-H",
                "-h",
                "-UN",
                "--DP",
                "-DP",
                "--default-printer",
                "-default-printer",
                "--defaultPrinter",
                "-defaultPrinter",
            ] {
                assert!(
                    text.contains(needle),
                    "{shell:?} completions missing '{needle}'"
                );
            }
            if shell == CompletionShell::Zsh {
                for valid_opt in ["-z-[", "-k-[", "-a-[", "--amplicon=-["] {
                    assert!(
                        text.contains(valid_opt),
                        "zsh completions missing valid optional spec '{valid_opt}'"
                    );
                }
                for invalid_opt in ["-z=-", "-k=-", "-a=-"] {
                    assert!(
                        !text.contains(invalid_opt),
                        "zsh completions must not emit invalid short-flag '{invalid_opt}'"
                    );
                }
            }
        }

        let mut man_buf = Vec::new();
        completions_man::write_manpage(&mut man_buf).unwrap();
        let man_text = String::from_utf8(man_buf).unwrap();
        let mut man_lines = man_text.lines();
        assert!(
            man_lines.any(|line| line == ".SH NAME"),
            "manpage missing .SH NAME section"
        );
        let raw_man_name_line = man_lines
            .next()
            .expect("manpage must have a line immediately following .SH NAME");
        assert!(
            raw_man_name_line.starts_with(r"vardictrust \- "),
            "manpage .SH NAME line must start with 'vardictrust \\- ': {raw_man_name_line}"
        );
        let man_name_line = raw_man_name_line.replace(r"\-", "-");
        for (label, text) in [
            ("CLI short about / Cargo.toml", short_about.as_str()),
            ("manpage .SH NAME", man_name_line.as_str()),
        ] {
            assert!(text.is_ascii(), "{label} must be pure ASCII: {text}");
            assert!(
                text.chars().count() <= 80,
                "{label} must be <= 80 chars (got {}): {text}",
                text.chars().count()
            );
            assert!(
                !text.ends_with('.'),
                "{label} must not end with '.': {text}"
            );
            assert!(
                text.contains("VarDictJava"),
                "{label} must contain 'VarDictJava': {text}"
            );
            assert!(
                !text.contains("--compat"),
                "{label} must not contain '--compat': {text}"
            );
        }
        for needle in [
            r"\-\-vcf\-cluster\-dist",
            r"\-\-vcf\-all\-alleles",
            r"\-\-all\-alleles",
            r"\-\-orientation\-bias",
            r"\-\-noise\-model",
            r"\-\-methylation",
            r"\-\-compat=off",
            "68 CompatProfile",
            r"\-\-completions",
            r"\-H",
            r"\-h",
            r"\\t",
            r"VCF 4.2 (VCFv4.2)",
            r"\-c 1 \-S 2 \-E 3 \-g 4 \-z targets.bed",
            r"\-c 1 \-S 2 \-E 3 \-z targets.bed",
            r"\-z [ZERO_BASED]",
            r"\-k [REALIGN]",
            r"\-a [AMPLICON], \-\-amplicon [AMPLICON]",
            r"\-\-DP [MODE], \-DP [MODE], \-\-default\-printer [MODE], \-default\-printer [MODE], \-\-defaultPrinter [MODE], \-defaultPrinter [MODE]",
            "VarDictRustOrientationPrior",
            "VarDictRustSv",
            r"\-\-sv",
            "FORMAT/PS",
            "INFO/HAP",
            "INFO/HPS",
            "FILTER=HapBias",
            r"\-sp, \-\-amplicon\-single\-primer",
        ] {
            assert!(
                man_text.contains(needle),
                "manpage missing escaped '{needle}'"
            );
        }
        for forbidden in [
            "VCF 4.3",
            "usize::MAX",
            "task P1",
            r"\-z[=",
            r"\-k[=",
            "13 CompatProfile",
            "17 CompatProfile",
            "21 CompatProfile",
            "32 CompatProfile",
            "38 CompatProfile",
            "41 CompatProfile",
        ] {
            assert!(
                !man_text.contains(forbidden),
                "manpage must not contain '{forbidden}'"
            );
        }
        assert_eq!(
            completions_man::escape_roff(".var-row\n'tumor|normal'\\path\u{2013}x\u{2014}y"),
            "\\&.var\\-row\n\\&'tumor|normal'\\\\path\\(enx\\(emy"
        );
        if std::process::Command::new("groff")
            .arg("--version")
            .output()
            .is_ok_and(|o| o.status.success())
        {
            use std::io::Write as _;
            let mut groff = std::process::Command::new("groff")
                .args(["-Tutf8", "-man", "-ww", "-z"])
                .stdin(std::process::Stdio::piped())
                .stdout(std::process::Stdio::piped())
                .stderr(std::process::Stdio::piped())
                .spawn()
                .expect("spawn groff");
            groff
                .stdin
                .take()
                .expect("groff stdin")
                .write_all(man_text.as_bytes())
                .expect("write man_text to groff");
            let out = groff.wait_with_output().expect("wait groff");
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert!(
                out.status.success() && stderr.is_empty(),
                "groff -Tutf8 -man -ww -z emitted warnings or failed (status={:?}):\n{stderr}",
                out.status
            );
        }
    }

    #[test]
    fn v_is_accepted_and_ignored() {
        // Defined but never read by VarDictJava v1.8.3 (CmdParser.java:224 vs parseCmd 59-186).
        let cli = Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-v"])).unwrap();
        assert!(cli.vcf_output_noop);
    }

    #[test]
    fn freq_distinguishes_perl_falsy_zero_from_truthy_zero_decimal() {
        let cli_zero =
            Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-f", "0"])).unwrap();
        let cfg_zero = cli_zero.to_config().unwrap();
        assert_eq!(cfg_zero.af_threshold, 0.0);
        assert!(!cfg_zero.af_threshold_truthy_zero);

        let cli_zero_dec =
            Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-f", "0.0"])).unwrap();
        let cfg_zero_dec = cli_zero_dec.to_config().unwrap();
        assert_eq!(cfg_zero_dec.af_threshold, 0.0);
        assert!(cfg_zero_dec.af_threshold_truthy_zero);

        let cli_zero_exp =
            Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-f", "0e0"])).unwrap();
        let cfg_zero_exp = cli_zero_exp.to_config().unwrap();
        assert_eq!(cfg_zero_exp.af_threshold, 0.0);
        assert!(cfg_zero_exp.af_threshold_truthy_zero);

        let cli_neg_zero =
            Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-f=-0.0"])).unwrap();
        let cfg_neg_zero = cli_neg_zero.to_config().unwrap();
        assert_eq!(cfg_neg_zero.af_threshold.to_bits(), 0.0_f64.to_bits());
        assert!(cfg_neg_zero.af_threshold_truthy_zero);
    }

    #[test]
    fn unsupported_flags_all_seven_return_clear_error() {
        for flag in ["-C", "-Z", "-downsample", "--downsample"] {
            let err = check_unsupported(&args(&[flag])).unwrap_err();
            assert!(
                matches!(err, vardictrust_core::types::VardictError::Unsupported(_)),
                "expected Unsupported error for {flag}, got {err:?}"
            );
            assert!(
                err.to_string()
                    .contains("not implemented in VarDictRust; use VarDictJava"),
                "unexpected error message for {flag}: {err}"
            );
            let eq_form = format!("{flag}=val");
            let err_eq =
                check_unsupported(&["vardictrust".to_string(), eq_form.clone()]).unwrap_err();
            assert!(
                matches!(
                    err_eq,
                    vardictrust_core::types::VardictError::Unsupported(_)
                ),
                "expected Unsupported error for {eq_form}, got {err_eq:?}"
            );
        }

        // -VS / --VS: SILENT & LENIENT succeed (case-insensitive, first-wins); STRICT -> Unsupported;
        // anything else -> Parse error.
        for ok_vs in [
            &["-VS", "SILENT"][..],
            &["-VS", "LENIENT"][..],
            &["--VS", "silent"][..],
            &["-VS=lenient"][..],
            &["--VS=SILENT"][..],
            &["-VS", "LENIENT", "-VS", "STRICT"][..],
        ] {
            let mut full = vec!["-G", "r.fa", "-b", "a.bam"];
            full.extend_from_slice(ok_vs);
            let norm = normalize_args(&args(&full));
            check_unsupported(&norm).unwrap();
            assert!(
                Cli::try_parse_from(&norm).unwrap().to_config().is_ok(),
                "expected Ok for {ok_vs:?}"
            );
        }
        for strict_vs in [
            &["-VS", "STRICT"][..],
            &["--VS", "STRICT"][..],
            &["-VS=strict"][..],
            &["--VS=STRICT"][..],
            &["-VS", "STRICT", "-VS", "LENIENT"][..],
        ] {
            let mut full = vec!["-G", "r.fa", "-b", "a.bam"];
            full.extend_from_slice(strict_vs);
            let norm = normalize_args(&args(&full));
            check_unsupported(&norm).unwrap();
            let err = Cli::try_parse_from(&norm).unwrap().to_config().unwrap_err();
            assert!(
                matches!(err, vardictrust_core::types::VardictError::Unsupported(_)),
                "expected Unsupported for {strict_vs:?}, got {err:?}"
            );
            assert!(
                err.to_string()
                    .contains("-VS STRICT not implemented in VarDictRust; use VarDictJava"),
                "unexpected STRICT error for {strict_vs:?}: {err}"
            );
        }
        let bad_vs = normalize_args(&args(&["-G", "r.fa", "-b", "a.bam", "-VS", "BOGUS"]));
        let bad_vs_err = Cli::try_parse_from(&bad_vs)
            .unwrap()
            .to_config()
            .unwrap_err();
        assert!(matches!(
            bad_vs_err,
            vardictrust_core::types::VardictError::Parse(_)
        ));
        assert!(bad_vs_err
            .to_string()
            .contains("Invalid ValidationStringency 'BOGUS'; expected SILENT, LENIENT, or STRICT"));
    }

    #[test]
    fn normalize_args_all_five_thread_flag_forms() {
        let cases: &[(&[&str], usize)] = &[
            (&["-b", "a.bam", "-G", "r.fa", "-th", "4"], 4),
            (&["-b", "a.bam", "-G", "r.fa", "-th8"], 8),
            (&["-b", "a.bam", "-G", "r.fa", "--th", "4"], 4),
            (&["-b", "a.bam", "-G", "r.fa", "-th=4"], 4),
            (&["-b", "a.bam", "-G", "r.fa", "--th=4"], 4),
        ];
        for &(argv, expected_threads) in cases {
            let norm = normalize_args(&args(argv));
            let cli = Cli::try_parse_from(&norm)
                .unwrap_or_else(|e| panic!("failed to parse {argv:?} (norm={norm:?}): {e}"));
            assert_eq!(cli.threads, Some(expected_threads), "argv={argv:?}");
            assert_eq!(
                cli.to_config().unwrap().threads,
                expected_threads,
                "argv={argv:?}"
            );
            assert_eq!(
                cli.to_config_with_rayon_env(Some("2")).unwrap().threads,
                expected_threads,
                "explicit -th must override RAYON_NUM_THREADS for {argv:?}"
            );
        }

        // RAYON_NUM_THREADS precedence: explicit -th N / bare -th / -th 0 > RAYON_NUM_THREADS >= 1 > all_cores()
        let no_th = Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa"])).unwrap();
        assert_eq!(
            no_th.to_config_with_rayon_env(Some("3")).unwrap().threads,
            3
        );
        assert_eq!(
            no_th.to_config_with_rayon_env(Some("1")).unwrap().threads,
            1
        );
        for invalid_env in [None, Some(""), Some("0"), Some("bogus"), Some("-2")] {
            assert_eq!(
                no_th.to_config_with_rayon_env(invalid_env).unwrap().threads,
                all_cores(),
                "invalid RAYON_NUM_THREADS={invalid_env:?} must fall back to all_cores()"
            );
        }
        let bare_th =
            Cli::try_parse_from(normalize_args(&args(&["-b", "a.bam", "-G", "r.fa", "-th"])))
                .unwrap();
        assert_eq!(
            bare_th.to_config_with_rayon_env(Some("2")).unwrap().threads,
            all_cores()
        );
        let zero_th = Cli::try_parse_from(normalize_args(&args(&[
            "-b", "a.bam", "-G", "r.fa", "-th", "0",
        ])))
        .unwrap();
        assert_eq!(
            zero_th.to_config_with_rayon_env(Some("6")).unwrap().threads,
            1
        );
    }

    #[test]
    fn java_number_parse_table() {
        use vardictrust_core::config::{parse_java_number_f64, parse_java_number_i32};

        assert_eq!(parse_java_number_i32("2.9").unwrap(), 2);
        assert_eq!(parse_java_number_i32("2.9f").unwrap(), 2);
        assert_eq!(parse_java_number_i32(" 2.9d ").unwrap(), 2);
        assert_eq!(parse_java_number_i32("-100").unwrap(), -100);
        assert_eq!(parse_java_number_f64("22.5f").unwrap(), 22.5);
        assert_eq!(parse_java_number_f64("22.5D").unwrap(), 22.5);
        assert_eq!(parse_java_number_f64("1.5e2").unwrap(), 150.0);
        assert_eq!(parse_java_number_f64("1e1").unwrap(), 10.0);
        assert_eq!(parse_java_number_f64("1e-5").unwrap(), 1e-5);
        assert_eq!(parse_java_number_f64("0.05d").unwrap(), 0.05);
        assert!(parse_java_number_i32("1e1").is_err());

        for bad in ["NaN", "inf", "Infinity", " 10", "10 ", ""] {
            assert!(
                parse_java_number_i32(bad).is_err(),
                "expected i32 parse error on '{bad}'"
            );
            assert!(
                parse_java_number_f64(bad).is_err(),
                "expected f64 parse error on '{bad}'"
            );
        }

        // CLI integration: -P truncates float to int, -O accepts float, -x accepts negative,
        // repeated scalar options use first-wins, -a keeps the raw amplicon string, -z 0 disables zero_based.
        let norm = normalize_args(&args(&[
            "-b",
            "a.bam",
            "-G",
            "r.fa",
            "-P",
            "2.9",
            "-O",
            "12.5",
            "-x",
            "-5",
            "-m",
            "5",
            "-m",
            "10",
            "-a",
            "10:0.95",
            "-z",
            "0",
            "regions.bed",
        ]));
        let cli = Cli::try_parse_from(&norm).unwrap();
        let cfg = cli.to_config().unwrap();
        assert_eq!(cfg.read_pos, 2.0);
        assert_eq!(cfg.out_mapq, 12.5);
        assert_eq!(cfg.extension, -5);
        assert_eq!(cfg.max_mismatches, 5);
        assert_eq!(cfg.amplicon.as_deref(), Some("10:0.95"));
        assert!(!cfg.zero_based);
        assert!(cfg.zero_based_defined);
        assert_eq!(cfg.bed.as_deref(), Some("regions.bed"));
        assert_eq!(cfg.trim_bases_after, 0);

        // -z 2 disables zero_based (CmdParser.java:75 `1 == getIntValue(cmd, "z", 1)`)
        let norm_z2 = normalize_args(&args(&["-b", "a.bam", "-G", "r.fa", "-z", "2", "r.bed"]));
        let cfg_z2 = Cli::try_parse_from(&norm_z2).unwrap().to_config().unwrap();
        assert!(!cfg_z2.zero_based);
        assert!(cfg_z2.zero_based_defined);

        // -z -3 leaves -z as bare (-z=1) and preserves -3 (three_prime = true)
        let norm_z_3 = normalize_args(&args(&["-b", "a.bam", "-G", "r.fa", "-z", "-3", "r.bed"]));
        let cfg_z_3 = Cli::try_parse_from(&norm_z_3).unwrap().to_config().unwrap();
        assert!(cfg_z_3.zero_based);
        assert!(cfg_z_3.zero_based_defined);
        assert!(cfg_z_3.three_prime);

        // -th 2 -th 8.0 consumes 8.0 via Java number lookahead and keeps first thread count 2
        let norm_th = normalize_args(&args(&[
            "-b", "a.bam", "-G", "r.fa", "-th", "2", "-th", "8.0", "r.bed",
        ]));
        let cfg_th = Cli::try_parse_from(&norm_th).unwrap().to_config().unwrap();
        assert_eq!(cfg_th.threads, 2);

        // -x -3 and -T -3 / -trim -3 / --trim -3 must fail (Commons-CLI treats -3 as flag)
        assert!(Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-x", "-3"])).is_err());
        for bad_trim in [
            &["-T", "-3"][..],
            &["-trim", "-3"][..],
            &["--trim", "-3"][..],
        ] {
            let mut full = vec!["-b", "a.bam", "-G", "r.fa"];
            full.extend_from_slice(bad_trim);
            let norm_bad = normalize_args(&args(&full));
            assert!(
                Cli::try_parse_from(&norm_bad).is_err(),
                "{bad_trim:?} must fail because -3 is moveIndelsTo3"
            );
        }

        // -T / -trim / --trim: first-wins, negative (-5), float truncation (2.9 -> 2), attached -T50
        for (trim_argv, expected_trim) in [
            (&["-T", "50", "-T", "20"][..], 50),
            (&["-trim", "35", "--trim", "10"][..], 35),
            (&["-trim=40"][..], 40),
            (&["--trim", "45"][..], 45),
            (&["--trim=48"][..], 48),
            (&["-T", "-5"][..], -5),
            (&["-T", "2.9"][..], 2),
            (&["-T50"][..], 50),
            (&["-pT=5"][..], 5),
        ] {
            let mut full = vec!["-b", "a.bam", "-G", "r.fa"];
            full.extend_from_slice(trim_argv);
            let norm_t = normalize_args(&args(&full));
            check_unsupported(&norm_t).unwrap();
            let cfg_t = Cli::try_parse_from(&norm_t).unwrap().to_config().unwrap();
            assert_eq!(cfg_t.trim_bases_after, expected_trim, "argv={trim_argv:?}");
        }
    }

    #[test]
    fn amplicon_value_uses_first_two_colon_fields_like_java() {
        assert_eq!(parse_amplicon_opt("10:0.5:0.8"), Some((10, 0.5)));
        assert_eq!(parse_amplicon_opt("10:0.5 "), Some((10, 0.5)));
        assert!(parse_amplicon_opt("abc").is_none());
        // Java's Integer.parseInt does not trim, only Double.parseDouble does.
        assert!(parse_amplicon_opt(" 10:0.5").is_none());
        assert!(parse_amplicon_opt("10").is_none());

        // Java: `ampliconBasedCalling.split(":")` then `split[0]`/`split[1]`
        // (`CigarParser.java:1311-1321`); extra colon fields are ignored.
        let amp_cfg = |raw: &str| {
            let norm = normalize_args(&args(&[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-a",
                raw,
                "regions.bed",
            ]));
            Cli::try_parse_from(&norm).unwrap().to_config()
        };
        assert_eq!(
            amp_cfg("10:0.5:0.8").unwrap().amplicon.as_deref(),
            Some("10:0.5:0.8")
        );
        // Java's Double.parseDouble trims the overlap field, so a trailing space is valid.
        assert_eq!(
            amp_cfg("10:0.5 ").unwrap().amplicon.as_deref(),
            Some("10:0.5 ")
        );
        // Malformed -a must fail loudly instead of silently defaulting to 10:0.95 (AGENTS §12).
        for bad in ["abc", "", "10", "10:"] {
            assert!(
                matches!(
                    amp_cfg(bad),
                    Err(vardictrust_core::types::VardictError::Parse(_))
                ),
                "-a {bad:?} must fail with VardictError::Parse"
            );
        }
    }

    #[test]
    fn output_and_stats_json_flags_parse_with_first_wins() {
        let default_cli = Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa"])).unwrap();
        let default_cfg = default_cli.to_config().unwrap();
        assert_eq!(default_cfg.output_path, None);
        assert_eq!(default_cfg.stats_json_path, None);
        assert!(!default_cfg.index_csi);
        assert!(!default_cfg.omit_end_tag);

        let cli = Cli::try_parse_from(args(&[
            "-b",
            "a.bam",
            "-G",
            "r.fa",
            "--output",
            "first.vcf.gz",
            "--output",
            "second.vcf",
            "--stats-json=first_stats.json",
            "--stats-json",
            "second_stats.json",
        ]))
        .unwrap();
        let cfg = cli.to_config().unwrap();
        assert_eq!(cfg.output_path.as_deref(), Some("first.vcf.gz"));
        assert_eq!(cfg.stats_json_path.as_deref(), Some("first_stats.json"));
        assert!(!cfg.index_output);
        assert!(!cfg.index_csi);

        let tbi_cli = Cli::try_parse_from(args(&[
            "-b",
            "a.bam",
            "-G",
            "r.fa",
            "--output",
            "out.vcf.gz",
            "--tbi",
            "--parity",
            "--compat",
            "vardictjava-1.8.3",
        ]))
        .unwrap();
        assert!(tbi_cli.parity);
        assert!(tbi_cli.to_config().unwrap().index_output);

        let idx_cli = Cli::try_parse_from(args(&[
            "-b",
            "a.bam",
            "-G",
            "r.fa",
            "--output",
            "out.vcf.gz",
            "--index",
            "--compat=1.8.3",
        ]))
        .unwrap();
        assert!(idx_cli.to_config().unwrap().index_output);

        // --csi and --no-end / -E omit_end_tag combinations
        let csi_no_end_cli = Cli::try_parse_from(args(&[
            "-b",
            "a.bam",
            "-G",
            "r.fa",
            "--output",
            "out.vcf.gz",
            "--csi",
            "--no-end",
        ]))
        .unwrap();
        let csi_no_end_cfg = csi_no_end_cli.to_config().unwrap();
        assert!(csi_no_end_cfg.index_csi);
        assert!(!csi_no_end_cfg.index_output);
        assert!(csi_no_end_cfg.omit_end_tag);
        assert!(csi_no_end_cfg.vcf_no_end_explicit);

        let col_end_cfg = Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "-E", "3"]))
            .unwrap()
            .to_config()
            .unwrap();
        assert!(col_end_cfg.omit_end_tag);
        assert!(!col_end_cfg.vcf_no_end_explicit);

        let col_end_compat_off_cfg = Cli::try_parse_from(args(&[
            "-b",
            "a.bam",
            "-G",
            "r.fa",
            "-E",
            "3",
            "--compat=off",
        ]))
        .unwrap()
        .to_config()
        .unwrap();
        assert!(
            col_end_compat_off_cfg.omit_end_tag && !col_end_compat_off_cfg.vcf_no_end_explicit,
            "-E <col_end> must keep omit_end_tag=true for non-SV BED diff-confinement while leaving vcf_no_end_explicit=false so symbolic SVs retain INFO/END"
        );

        for explicit_no_end in ["--no-end", "--noend"] {
            let explicit_cfg = Cli::try_parse_from(args(&[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-E",
                "3",
                "--compat=off",
                explicit_no_end,
            ]))
            .unwrap()
            .to_config()
            .unwrap();
            assert!(explicit_cfg.omit_end_tag);
            assert!(explicit_cfg.vcf_no_end_explicit);
        }

        let bad_compat_cli =
            Cli::try_parse_from(args(&["-b", "a.bam", "-G", "r.fa", "--compat", "modern"]))
                .unwrap();
        assert!(matches!(
            bad_compat_cli.to_config().unwrap_err(),
            vardictrust_core::types::VardictError::Unsupported(_)
        ));

        check_var2vcf_postfilter_cli_flags();
    }

    fn check_var2vcf_postfilter_cli_flags() {
        let parse_pipeline = |raw_flags: &[&str]| -> vardictrust_core::config::Config {
            let norm = normalize_args(&args(raw_flags));
            check_unsupported(&norm).unwrap_or_else(|e| {
                panic!("unexpected check_unsupported error on {raw_flags:?} (norm={norm:?}): {e}")
            });
            let cli = Cli::try_parse_from(&norm).unwrap_or_else(|e| {
                panic!("unexpected Cli parse error on {raw_flags:?} (norm={norm:?}): {e}")
            });
            cli.to_config()
                .unwrap_or_else(|e| panic!("unexpected to_config error on {raw_flags:?}: {e}"))
        };

        // 1. Default Config (both Config::default() and minimal CLI args)
        let core_default = vardictrust_core::config::Config::default();
        assert!(!core_default.vcf_pass_only && !core_default.vcf_paired_strict);
        assert!(
            (core_default.vcf_pval - 0.05).abs() < f64::EPSILON
                && core_default.vcf_pval_raw.is_none()
        );
        assert!(core_default.vcf_min_splitreads == 1 && core_default.vcf_pstd_filter);

        let cfg = parse_pipeline(&["-G", "ref.fa", "-b", "in.bam", "-R", "chr1:1-100"]);
        assert!(!cfg.vcf_pass_only && !cfg.vcf_paired_strict);
        assert!((cfg.vcf_pval - 0.05).abs() < f64::EPSILON && cfg.vcf_pval_raw.is_none());
        assert!(cfg.vcf_min_splitreads == 1 && cfg.vcf_pstd_filter);

        // 2. Explicit overrides & first-wins repetition, scientific notation, trailing zeros, -0.0 canonicalization
        let sci_cfg = parse_pipeline(&[
            "-G",
            "ref.fa",
            "-b",
            "in.bam",
            "-R",
            "chr1:1-100",
            "--pass-only",
            "--paired-strict",
            "--no-pstd-filter",
            "--vcf-pval",
            "1e-5",
            "--vcf-pval",
            "0.02",
            "--min-splitreads",
            "3",
            "--min-splitreads",
            "9",
        ]);
        assert!(sci_cfg.vcf_pass_only);
        assert!(sci_cfg.vcf_paired_strict);
        assert!(!sci_cfg.vcf_pstd_filter);
        assert!((sci_cfg.vcf_pval - 1e-5).abs() < 1e-15);
        assert_eq!(sci_cfg.vcf_pval_raw.as_deref(), Some("1e-5"));
        assert_eq!(sci_cfg.vcf_min_splitreads, 3);

        let tz_cfg = parse_pipeline(&[
            "-G",
            "ref.fa",
            "-b",
            "in.bam",
            "-R",
            "chr1:1-100",
            "--vcf-pval=0.050",
            "--min-splitreads=0",
        ]);
        assert!((tz_cfg.vcf_pval - 0.05).abs() < f64::EPSILON);
        assert_eq!(tz_cfg.vcf_pval_raw.as_deref(), Some("0.050"));
        assert_eq!(tz_cfg.vcf_min_splitreads, 0);

        let neg_zero_cfg = parse_pipeline(&[
            "-G",
            "ref.fa",
            "-b",
            "in.bam",
            "-R",
            "chr1:1-100",
            "--vcf-pval",
            "-0.0",
        ]);
        assert_eq!(neg_zero_cfg.vcf_pval, 0.0);
        assert!(!neg_zero_cfg.vcf_pval.is_sign_negative());
        assert_eq!(neg_zero_cfg.vcf_pval_raw.as_deref(), Some("0.0"));

        let pos_zero_cfg = parse_pipeline(&[
            "-G",
            "ref.fa",
            "-b",
            "in.bam",
            "-R",
            "chr1:1-100",
            "--vcf-pval=+0.00",
        ]);
        assert_eq!(pos_zero_cfg.vcf_pval, 0.0);
        assert!(!pos_zero_cfg.vcf_pval.is_sign_negative());
        assert_eq!(pos_zero_cfg.vcf_pval_raw.as_deref(), Some("0.00"));

        // 3. Hostile value & missing-value rejection
        for bad_flags in [
            &["--vcf-pval", "-0.01", "-R", "chr1:1-100"][..],
            &["--vcf-pval", "-3", "-R", "chr1:1-100"][..],
            &["--vcf-pval", "NaN", "-R", "chr1:1-100"][..],
            &["--vcf-pval", "Infinity", "-R", "chr1:1-100"][..],
            &["--vcf-pval", "inf", "-R", "chr1:1-100"][..],
            &["--vcf-pval", "0.01f", "-R", "chr1:1-100"][..],
            &["--vcf-pval", "", "-R", "chr1:1-100"][..],
            &["--vcf-pval", " 0.05", "-R", "chr1:1-100"][..],
            &["--min-splitreads", "-1", "-R", "chr1:1-100"][..],
            &["--min-splitreads", "-3", "-R", "chr1:1-100"][..],
            &["--min-splitreads", "2.5", "-R", "chr1:1-100"][..],
            &["--min-splitreads", "0x2", "-R", "chr1:1-100"][..],
            &["--min-splitreads", "", "-R", "chr1:1-100"][..],
            &["--min-splitreads", " 1", "-R", "chr1:1-100"][..],
            &["--vcf-pval", "--pass-only", "-R", "chr1:1-100"][..],
            &["--min-splitreads", "-R", "chr1:1-100"][..],
        ] {
            let mut full = vec!["-G", "ref.fa", "-b", "in.bam"];
            full.extend_from_slice(bad_flags);
            let norm = normalize_args(&args(&full));
            assert!(
                check_unsupported(&norm).is_err() || Cli::try_parse_from(&norm).is_err(),
                "expected CLI parse failure for {bad_flags:?} (norm={norm:?})"
            );
            assert!(
                Cli::try_parse_from(&norm).is_err(),
                "expected Cli::try_parse_from failure for {bad_flags:?} (norm={norm:?})"
            );
        }

        // 4. Single-dash GNU-flag typo rejection in check_unsupported (bare, =val, =10:0.95, and separate value token)
        for &gnu_typo in GNU_ONLY_LONG_FLAGS_SINGLE_DASH {
            let expected_suggestion = format!("did you mean '-{gnu_typo}'?");
            let norm_bare = normalize_args(&args(&[
                "-G", "r.fa", "-b", "a.bam", gnu_typo, "-R", "c:1-10",
            ]));
            let err_bare = check_unsupported(&norm_bare).expect_err(&format!(
                "expected Parse error for single-dash GNU flag {gnu_typo} (norm={norm_bare:?})"
            ));
            assert!(
                matches!(err_bare, vardictrust_core::types::VardictError::Parse(_)),
                "expected VardictError::Parse for {gnu_typo}, got {err_bare:?}"
            );
            assert!(
                err_bare.to_string().contains(&expected_suggestion),
                "missing suggestion '{expected_suggestion}' in error for {gnu_typo}: {err_bare}"
            );

            for eq_suffix in ["0.01", "10:0.95"] {
                let eq_tok = format!("{gnu_typo}={eq_suffix}");
                let norm_eq = normalize_args(&args(&[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    eq_tok.as_str(),
                    "-R",
                    "c:1-10",
                ]));
                let err_eq = check_unsupported(&norm_eq).expect_err(&format!(
                    "expected Parse error for single-dash GNU flag {eq_tok} (norm={norm_eq:?})"
                ));
                assert!(
                    matches!(err_eq, vardictrust_core::types::VardictError::Parse(_)),
                    "expected VardictError::Parse for {eq_tok}, got {err_eq:?}"
                );
                assert!(
                    err_eq.to_string().contains(&expected_suggestion),
                    "missing suggestion '{expected_suggestion}' in error for {eq_tok}: {err_eq}"
                );
            }
        }

        // Separate value tokens after single-dash GNU flags must also be rejected cleanly
        for (sep_argv, expected_flag) in [
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "-vcf-pval",
                    "0.01",
                    "-R",
                    "c:1-10",
                ][..],
                "--vcf-pval",
            ),
            (
                &[
                    "-G", "r.fa", "-b", "a.bam", "-output", "x.vcf", "-R", "c:1-10",
                ][..],
                "--output",
            ),
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "--vcf-pval",
                    "0.01",
                    "-output",
                    "x.vcf",
                    "-R",
                    "c:1-10",
                ][..],
                "--output",
            ),
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "--output",
                    "x.vcf",
                    "-min-splitreads",
                    "2",
                    "-R",
                    "c:1-10",
                ][..],
                "--min-splitreads",
            ),
        ] {
            let norm_sep = normalize_args(&args(sep_argv));
            let err_sep = check_unsupported(&norm_sep).expect_err(&format!(
                "expected Parse error for {sep_argv:?} (norm={norm_sep:?})"
            ));
            assert!(
                matches!(err_sep, vardictrust_core::types::VardictError::Parse(_)),
                "expected VardictError::Parse for {sep_argv:?}, got {err_sep:?}"
            );
            assert!(
                err_sep
                    .to_string()
                    .contains(&format!("did you mean '{expected_flag}'?")),
                "unexpected error message for {sep_argv:?}: {err_sep}"
            );
        }

        // Valid values passed to `-n` (including hyphenated values like `-pass-only` and normal regexes)
        // must NOT be rejected by `check_unsupported` per `takes_mandatory_next_token`.
        let n_hyphen_cfg = parse_pipeline(&[
            "-G",
            "r.fa",
            "-b",
            "sample-pass-only.bam",
            "-n",
            "-pass-only",
            "-R",
            "c:1-10",
        ]);
        assert_eq!(n_hyphen_cfg.sample_regexp.as_deref(), Some("-pass-only"));
        assert!(!n_hyphen_cfg.vcf_pass_only);

        let n_regex_cfg = parse_pipeline(&[
            "-G",
            "r.fa",
            "-b",
            "cohort_S42.bam",
            "-n",
            "cohort_(S\\d+)",
            "--pass-only",
            "-R",
            "c:1-10",
        ]);
        assert_eq!(n_regex_cfg.sample, "S42");
        assert!(n_regex_cfg.vcf_pass_only);

        // Short boolean clusters (-pz, -pz0, -uk, -ua, -pR) continue to normalize cleanly
        for cluster_ok in [
            &["-G", "r.fa", "-b", "a.bam", "-pz", "regions.bed"][..],
            &["-G", "r.fa", "-b", "a.bam", "-pz0", "regions.bed"][..],
            &["-G", "r.fa", "-b", "a.bam", "-uk", "regions.bed"][..],
            &["-G", "r.fa", "-b", "a.bam", "-ua", "regions.bed"][..],
            &["-G", "r.fa", "-b", "a.bam", "-pR", "chr1:1-100"][..],
        ] {
            let _ = parse_pipeline(cluster_ok);
        }

        // 5. normalize_args token-consumption safety with --vcf-pval and --min-splitreads before -z regions.bed
        let norm_z = normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--vcf-pval",
            "1e-5",
            "--min-splitreads",
            "0",
            "-z",
            "regions.bed",
        ]));
        assert!(
            norm_z.iter().any(|t| t == "-z=1"),
            "expected -z to normalize to -z=1, got {norm_z:?}"
        );
        check_unsupported(&norm_z).unwrap();
        let z_cfg = Cli::try_parse_from(&norm_z).unwrap().to_config().unwrap();
        assert!(z_cfg.zero_based);
        assert!(z_cfg.zero_based_defined);
        assert_eq!(z_cfg.bed.as_deref(), Some("regions.bed"));
        assert!((z_cfg.vcf_pval - 1e-5).abs() < 1e-15);
        assert_eq!(z_cfg.vcf_pval_raw.as_deref(), Some("1e-5"));
        assert_eq!(z_cfg.vcf_min_splitreads, 0);
    }

    #[test]
    fn commons_cli_value_aware_unsupported_and_hyphen_values() {
        for bad_argv in [
            &["-downsample", "0.5"][..],
            &["-downsample=0.5"][..],
            &["-Z0.7"][..],
            &["-C"][..],
            &["-uZ=0.5"][..],
        ] {
            let norm = normalize_args(&args(bad_argv));
            let err = check_unsupported(&norm).expect_err(&format!(
                "expected Unsupported for {bad_argv:?} (norm={norm:?})"
            ));
            assert!(
                matches!(err, vardictrust_core::types::VardictError::Unsupported(_)),
                "expected Unsupported for {bad_argv:?}, got {err:?}"
            );
        }

        // -n (sampleNameRegexp): first-wins, outer `/` stripping, resolve_sample_names wiring, invalid regex -> Parse
        let n_cfg = Cli::try_parse_from(normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "/dir/sample_42.bam",
            "-n",
            "/sample_(\\d+)/",
            "-n",
            "/ignored_(\\w+)/",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert_eq!(n_cfg.sample_regexp.as_deref(), Some("/sample_(\\d+)/"));
        assert_eq!(n_cfg.sample, "42");

        let empty_slash_n = Cli::try_parse_from(normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "/dir/foo.sorted.bam",
            "-n",
            "//",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert_eq!(empty_slash_n.sample_regexp, None);
        assert_eq!(empty_slash_n.sample, "foo");

        let escaped_slash_n = Cli::try_parse_from(normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "/mnt/cohort/SAMP_ESC/aln.bam",
            "-n",
            r"/cohort\/([^/]+)\//",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert_eq!(
            escaped_slash_n.sample_regexp.as_deref(),
            Some(r"/cohort\/([^/]+)\//")
        );
        assert_eq!(escaped_slash_n.sample, "SAMP_ESC");

        let double_slash_n = Cli::try_parse_from(normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "not_cohort/FAKE/aln_1.bam|/cohort/REAL/aln_2.bam",
            "-n",
            r"//cohort/([^/]+)//",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert_eq!(double_slash_n.sample, "aln_1|REAL");

        let paired_vcf_n = Cli::try_parse_from(normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "dir/s_T9.bam|dir/s_N8.bam",
            "-n",
            "s_([A-Z0-9]+)\\.bam",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert_eq!(paired_vcf_n.sample, "T9|N8");

        let paired_splice_r_n = Cli::try_parse_from(normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "t_1.bam|n_2.bam",
            "-R",
            "chr1:1-100",
            "-i",
            "-N",
            "EXP_T|EXP_N",
            "-n",
            "t_(\\d+)",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert_eq!(paired_splice_r_n.sample, "1");

        let bad_n = Cli::try_parse_from(normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-n",
            "([unclosed",
        ])))
        .unwrap()
        .to_config()
        .unwrap_err();
        assert!(matches!(
            bad_n,
            vardictrust_core::types::VardictError::Parse(_)
        ));

        for sample_val in ["-fisher", "-Tumor", "-Control", "-normal", "-trim"] {
            let raw = args(&["-G", "r.fa", "-b", "a.bam", "-N", sample_val]);
            let norm = normalize_args(&raw);
            check_unsupported(&norm)
                .unwrap_or_else(|e| panic!("-N {sample_val} rejected by check_unsupported: {e}"));
            let cli = Cli::try_parse_from(&norm)
                .unwrap_or_else(|e| panic!("-N {sample_val} rejected by Cli: {e}"));
            let cfg = cli.to_config().unwrap();
            assert_eq!(cfg.sample, sample_val);
            assert!(!cfg.fisher, "-N -fisher must not enable --fisher");
        }

        let out_raw = args(&["-G", "r.fa", "-b", "a.bam", "--output", "-Z0.7"]);
        let out_norm = normalize_args(&out_raw);
        check_unsupported(&out_norm).expect("--output -Z0.7 must pass check_unsupported");
        let out_cfg = Cli::try_parse_from(&out_norm)
            .expect("--output -Z0.7 must parse")
            .to_config()
            .unwrap();
        assert_eq!(out_cfg.output_path.as_deref(), Some("-Z0.7"));

        let dd_raw = args(&["-G", "r.fa", "-b", "a.bam", "--", "-downsample.bed"]);
        let dd_norm = normalize_args(&dd_raw);
        check_unsupported(&dd_norm).expect("-- -downsample.bed must pass check_unsupported");
        let dd_cfg = Cli::try_parse_from(&dd_norm)
            .expect("-- -downsample.bed must parse")
            .to_config()
            .unwrap();
        assert_eq!(dd_cfg.bed.as_deref(), Some("-downsample.bed"));
    }

    #[test]
    fn commons_cli_single_dash_long_aliases_help_and_realign() {
        use clap::error::ErrorKind;
        use clap::CommandFactory as _;

        let ad_norm = normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-adaptor",
            "ACGTTGCTC",
        ]));
        check_unsupported(&ad_norm).unwrap();
        let ad_cfg = Cli::try_parse_from(&ad_norm).unwrap().to_config().unwrap();
        assert!(
            ad_cfg.amplicon.is_none(),
            "-adaptor must not collide with -a amplicon"
        );
        assert_eq!(ad_cfg.adaptor, vec!["ACGTTGCTC".to_string()]);

        let amp_norm = normalize_args(&args(&["-G", "r.fa", "-b", "a.bam", "-amplicon", "8:0.9"]));
        let amp_cfg = Cli::try_parse_from(&amp_norm).unwrap().to_config().unwrap();
        assert_eq!(amp_cfg.amplicon.as_deref(), Some("8:0.9"));

        let bool_norm = normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-fisher",
            "-chimeric",
            "-deldupvar",
            "-nosv",
            "-splice",
            "-header",
            "-dedup",
            "-debug",
            "-verbose",
        ]));
        check_unsupported(&bool_norm).unwrap();
        let bool_cfg = Cli::try_parse_from(&bool_norm)
            .unwrap()
            .to_config()
            .unwrap();
        assert!(bool_cfg.fisher);
        assert!(bool_cfg.chimeric);
        assert!(bool_cfg.deldupvar);
        assert!(bool_cfg.no_sv);
        assert!(bool_cfg.splice);
        assert!(bool_cfg.column_header);
        assert!(bool_cfg.dedup);
        assert!(bool_cfg.debug);
        assert!(bool_cfg.verbose);

        for dp_argv in [
            &["-DP", "ERR"][..],
            &["-default-printer", "ERR"][..],
            &["--default-printer", "ERR"][..],
        ] {
            let mut full = vec!["-G", "r.fa", "-b", "a.bam"];
            full.extend_from_slice(dp_argv);
            let norm = normalize_args(&args(&full));
            check_unsupported(&norm).unwrap();
            let cfg = Cli::try_parse_from(&norm).unwrap().to_config().unwrap();
            assert_eq!(cfg.debug_print.as_deref(), Some("ERR"), "argv={dp_argv:?}");
        }

        // Bare optional-value flags (-DP, --DP, -a, -ua) before a positional BED path must NOT
        // swallow the positional BED filename as their optional value.
        for (opt_argv, exp_dp, exp_amp) in [
            (&["-DP", "regions.bed"][..], Some("OUT"), None),
            (&["--DP", "regions.bed"][..], Some("OUT"), None),
            (&["-DP", "ERR", "regions.bed"][..], Some("ERR"), None),
            (&["-a", "regions.bed"][..], None, Some("10:0.95")),
            (&["-ua", "regions.bed"][..], None, Some("10:0.95")),
            (&["-ua", "30:0.5", "regions.bed"][..], None, Some("30:0.5")),
            (&["-ua30:0.5", "regions.bed"][..], None, Some("30:0.5")),
            (&["-a", "30:0.5", "regions.bed"][..], None, Some("30:0.5")),
        ] {
            let mut full = vec!["-G", "r.fa", "-b", "a.bam"];
            full.extend_from_slice(opt_argv);
            let norm = normalize_args(&args(&full));
            check_unsupported(&norm).unwrap();
            let cfg = Cli::try_parse_from(&norm)
                .unwrap_or_else(|e| panic!("failed on {opt_argv:?} (norm={norm:?}): {e}"))
                .to_config()
                .unwrap();
            assert_eq!(cfg.bed.as_deref(), Some("regions.bed"), "argv={opt_argv:?}");
            assert_eq!(cfg.debug_print.as_deref(), exp_dp, "argv={opt_argv:?}");
            assert_eq!(cfg.amplicon.as_deref(), exp_amp, "argv={opt_argv:?}");
        }

        // Safe boolean-prefix short-cluster splitter (-pz, -pz0, -uz 0, -uk, -pR)
        for (cluster_argv, exp_pileup, exp_u, exp_zb, exp_realign) in [
            (&["-pz", "regions.bed"][..], true, false, true, 1u8),
            (&["-pz0", "regions.bed"][..], true, false, false, 1u8),
            (&["-pz=0", "regions.bed"][..], true, false, false, 1u8),
            (&["-uz", "0", "regions.bed"][..], false, true, false, 1u8),
            (&["-uk", "regions.bed"][..], false, true, false, 1u8),
            (&["-uk", "0", "regions.bed"][..], false, true, false, 0u8),
            (&["-uk0", "regions.bed"][..], false, true, false, 0u8),
        ] {
            let mut full = vec!["-G", "r.fa", "-b", "a.bam"];
            full.extend_from_slice(cluster_argv);
            let norm = normalize_args(&args(&full));
            check_unsupported(&norm).unwrap();
            let cfg = Cli::try_parse_from(&norm)
                .unwrap_or_else(|e| panic!("failed on {cluster_argv:?} (norm={norm:?}): {e}"))
                .to_config()
                .unwrap();
            assert_eq!(cfg.pileup, exp_pileup, "argv={cluster_argv:?}");
            assert_eq!(
                cfg.unique_mode_alignment_enabled, exp_u,
                "argv={cluster_argv:?}"
            );
            assert_eq!(cfg.zero_based, exp_zb, "argv={cluster_argv:?}");
            assert_eq!(cfg.realign, exp_realign, "argv={cluster_argv:?}");
            assert_eq!(
                cfg.bed.as_deref(),
                Some("regions.bed"),
                "argv={cluster_argv:?}"
            );
        }

        // Clustered `-a` with unsigned and signed amplicon values (`-ua10:0.95`, `-ua+30:0.5`, `-pa-5:0.95`)
        for (amp_cluster, exp_pileup, exp_u, exp_amp) in [
            (&["-ua10:0.95", "regions.bed"][..], false, true, "10:0.95"),
            (&["-ua+30:0.5", "regions.bed"][..], false, true, "+30:0.5"),
            (&["-pa-5:0.95", "regions.bed"][..], true, false, "-5:0.95"),
        ] {
            let mut full = vec!["-G", "r.fa", "-b", "a.bam"];
            full.extend_from_slice(amp_cluster);
            let norm = normalize_args(&args(&full));
            check_unsupported(&norm).unwrap();
            let cfg = Cli::try_parse_from(&norm)
                .unwrap_or_else(|e| panic!("failed on {amp_cluster:?} (norm={norm:?}): {e}"))
                .to_config()
                .unwrap();
            assert_eq!(cfg.pileup, exp_pileup, "argv={amp_cluster:?}");
            assert_eq!(
                cfg.unique_mode_alignment_enabled, exp_u,
                "argv={amp_cluster:?}"
            );
            assert_eq!(
                cfg.amplicon.as_deref(),
                Some(exp_amp),
                "argv={amp_cluster:?}"
            );
        }

        // -pR recognized by scan_has_region so trailing `-z 0` consumes `"0"` without BED
        let pr_cfg = Cli::try_parse_from(normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-pR",
            "chr1:1-100",
            "-z",
            "0",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert!(pr_cfg.pileup);
        assert_eq!(pr_cfg.region.as_deref(), Some("chr1:1-100"));
        assert!(!pr_cfg.zero_based);
        assert!(pr_cfg.zero_based_defined);

        // Mandatory-value short flags (-Npz, -bpz.bam, -F0x504, -dpz), option values (-N -pz),
        // and `-- -pz` must NEVER be split by the boolean-prefix cluster splitter.
        let non_split_cfg = Cli::try_parse_from(normalize_args(&args(&[
            "-G", "r.fa", "-bpz.bam", "-Npz", "-F0x504", "-dpz", "--", "-pz",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert_eq!(non_split_cfg.bam, "pz.bam");
        assert_eq!(non_split_cfg.sample, "pz");
        assert_eq!(non_split_cfg.flag_filter, 0x504);
        assert_eq!(non_split_cfg.delimiter, "pz");
        assert_eq!(non_split_cfg.bed.as_deref(), Some("-pz"));
        assert!(!non_split_cfg.pileup);
        assert!(!non_split_cfg.zero_based_defined);

        let opt_val_pz = Cli::try_parse_from(normalize_args(&args(&[
            "-G", "r.fa", "-b", "a.bam", "-N", "-pz",
        ])))
        .unwrap()
        .to_config()
        .unwrap();
        assert_eq!(opt_val_pz.sample, "-pz");
        assert!(!opt_val_pz.pileup);

        let num_norm = normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-mfreq",
            "0.2",
            "-nmfreq",
            "0.15",
            "--insert-std",
            "80",
            "--insert-size",
            "250",
            "--ref-extension",
            "1500",
            "--crispr",
            "1000",
        ]));
        check_unsupported(&num_norm).unwrap();
        let num_cfg = Cli::try_parse_from(&num_norm).unwrap().to_config().unwrap();
        assert_eq!(num_cfg.mfreq, 0.2);
        assert_eq!(num_cfg.nmfreq, 0.15);
        assert_eq!(num_cfg.sv_flanking, 80);
        assert_eq!(num_cfg.sv_read_len, 250);
        assert_eq!(num_cfg.max_region_len, 1500);
        assert_eq!(num_cfg.crispr_cutting_site, Some(1000));

        let q_err = Cli::try_parse_from(normalize_args(&args(&["-?"]))).unwrap_err();
        assert_eq!(q_err.kind(), ErrorKind::DisplayHelp);

        let help_text = Cli::command().render_help().to_string();
        assert!(
            help_text.contains("--index"),
            "--index must be a visible alias in --help: {help_text}"
        );
        assert!(
            !help_text.contains("hg19/hg38/mm10"),
            "-G help must not advertise unimplemented hg19/hg38/mm10 shortcuts: {help_text}"
        );

        for (k_argv, expected_realign) in [
            (&["-k"][..], 1u8),
            (&["-k", "0"][..], 0u8),
            (&["-k", "-1"][..], 0u8),
            (&["-k", "300"][..], 0u8),
        ] {
            let mut full = vec!["-G", "r.fa", "-b", "a.bam"];
            full.extend_from_slice(k_argv);
            let norm = normalize_args(&args(&full));
            check_unsupported(&norm).unwrap();
            let cfg = Cli::try_parse_from(&norm)
                .unwrap_or_else(|e| panic!("failed on {k_argv:?} (norm={norm:?}): {e}"))
                .to_config()
                .unwrap();
            assert_eq!(cfg.realign, expected_realign, "argv={k_argv:?}");
        }
    }

    #[test]
    fn bed_column_zero_rejected_without_region() {
        for flag in ["-c", "-S", "-E", "-s", "-e"] {
            let norm = normalize_args(&args(&["-G", "r.fa", "-b", "a.bam", flag, "0", "r.bed"]));
            let cli = Cli::try_parse_from(&norm).unwrap();
            let err = cli
                .to_config()
                .expect_err(&format!("{flag} 0 without -R must fail"));
            assert!(
                matches!(err, vardictrust_core::types::VardictError::Parse(_)),
                "expected Parse error for {flag} 0, got {err:?}"
            );
        }

        let r_norm = normalize_args(&args(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:100-200",
            "-c",
            "0",
        ]));
        assert!(
            Cli::try_parse_from(&r_norm).unwrap().to_config().is_ok(),
            "-R chr1:100-200 -c 0 must succeed"
        );

        let g_norm = normalize_args(&args(&["-G", "r.fa", "-b", "a.bam", "-g", "0", "r.bed"]));
        let g_cfg = Cli::try_parse_from(&g_norm).unwrap().to_config().unwrap();
        assert!(g_cfg.col_gene.is_none());
    }

    #[test]
    fn all_11_var2vcf_threshold_flags_and_typo_rejection() {
        use vardictrust_core::config::VcfThreshold;

        let parse_pipeline = |raw_flags: &[&str]| -> vardictrust_core::config::Config {
            let norm = normalize_args(&args(raw_flags));
            check_unsupported(&norm).expect("check_unsupported must pass");
            let cli = Cli::try_parse_from(&norm)
                .unwrap_or_else(|e| panic!("Cli::try_parse_from failed on {norm:?}: {e}"));
            cli.to_config().expect("to_config must succeed")
        };

        // 1. Defaults: all 11 fields are None when omitted
        let def = parse_pipeline(&["-G", "ref.fa", "-b", "in.bam", "-R", "chr1:1-100"]);
        assert!(def.vcf_af.is_none());
        assert!(def.vcf_min_depth.is_none());
        assert!(def.vcf_min_vd.is_none());
        assert!(def.vcf_qmean.is_none());
        assert!(def.vcf_mapq.is_none());
        assert!(def.vcf_pmean.is_none());
        assert!(def.vcf_sn.is_none());
        assert!(def.vcf_max_nm.is_none());
        assert!(def.vcf_gt_freq.is_none());
        assert!(def.vcf_msi.is_none());
        assert!(def.vcf_cluster_dist.is_none());

        // 2. Explicit values + first-wins + raw token preservation + BED -z safety
        let custom = parse_pipeline(&[
            "-G",
            "ref.fa",
            "-b",
            "in.bam",
            "--vcf-af",
            "0.050",
            "--vcf-af",
            "0.25",
            "--vcf-min-depth",
            "0",
            "--vcf-min-depth",
            "9",
            "--vcf-min-vd=0",
            "--vcf-min-vd=5",
            "--vcf-qmean",
            "20.0",
            "--vcf-mapq",
            "-0",
            "--vcf-pmean",
            "7.5",
            "--vcf-sn",
            "2.00",
            "--vcf-max-nm",
            "4.5",
            "--vcf-gt-freq",
            "+0.00",
            "--vcf-msi",
            "10.5",
            "--vcf-cluster-dist",
            "15",
            "-z",
            "regions.bed",
        ]);
        assert_eq!(
            custom.vcf_af,
            Some(VcfThreshold::with_raw(0.05, "0.050".to_string()))
        );
        assert_eq!(
            custom.vcf_min_depth,
            Some(VcfThreshold::with_raw(0, "0".to_string()))
        );
        assert_eq!(
            custom.vcf_min_vd,
            Some(VcfThreshold::with_raw(0, "0".to_string()))
        );
        assert_eq!(
            custom.vcf_qmean,
            Some(VcfThreshold::with_raw(20.0, "20.0".to_string()))
        );
        assert_eq!(
            custom.vcf_mapq,
            Some(VcfThreshold::with_raw(0.0, "0".to_string()))
        );
        assert_eq!(
            custom.vcf_pmean,
            Some(VcfThreshold::with_raw(7.5, "7.5".to_string()))
        );
        assert_eq!(
            custom.vcf_sn,
            Some(VcfThreshold::with_raw(2.0, "2.00".to_string()))
        );
        assert_eq!(
            custom.vcf_max_nm,
            Some(VcfThreshold::with_raw(4.5, "4.5".to_string()))
        );
        assert_eq!(custom.vcf_gt_freq, Some(0.0));
        assert!(custom.vcf_gt_freq.unwrap().is_sign_positive());
        assert_eq!(
            custom.vcf_msi,
            Some(VcfThreshold::with_raw(10.5, "10.5".to_string()))
        );
        assert_eq!(
            custom.vcf_cluster_dist,
            Some(VcfThreshold::with_raw(15, "15".to_string()))
        );
        assert!(custom.zero_based);
        assert_eq!(custom.bed.as_deref(), Some("regions.bed"));

        // 2b. Leading-zero / `+`-prefixed / `-0` integer CLI tokens preserved verbatim for Perl dualvar labels
        let raw_int_tokens = parse_pipeline(&[
            "-G",
            "ref.fa",
            "-b",
            "in.bam",
            "--vcf-min-depth",
            "03",
            "--vcf-min-vd",
            "+02",
            "--vcf-cluster-dist",
            "010",
            "-R",
            "chr1:1-100",
        ]);
        assert_eq!(
            raw_int_tokens.vcf_min_depth,
            Some(VcfThreshold::with_raw(3, "03".to_string()))
        );
        assert_eq!(
            raw_int_tokens.vcf_min_vd,
            Some(VcfThreshold::with_raw(2, "+02".to_string()))
        );
        assert_eq!(
            raw_int_tokens.vcf_cluster_dist,
            Some(VcfThreshold::with_raw(10, "010".to_string()))
        );

        // 3. Invalid / hostile value rejection across all 11 flags
        let over_64 = format!("0.{}", "0".repeat(63));
        for bad_flags in [
            vec!["--vcf-af", "-0.01", "-R", "chr1:1-100"],
            vec!["--vcf-af", "-1e-400", "-R", "chr1:1-100"],
            vec!["--vcf-af", over_64.as_str(), "-R", "chr1:1-100"],
            vec!["--vcf-min-depth", "-1", "-R", "chr1:1-100"],
            vec!["--vcf-min-depth", "-3", "-R", "chr1:1-100"],
            vec!["--vcf-min-depth", "2.5", "-R", "chr1:1-100"],
            vec!["--vcf-min-vd", "-1", "-R", "chr1:1-100"],
            vec!["--vcf-qmean", "NaN", "-R", "chr1:1-100"],
            vec!["--vcf-mapq", "-1", "-R", "chr1:1-100"],
            vec!["--vcf-pmean", "-3", "-R", "chr1:1-100"],
            vec!["--vcf-sn", "inf", "-R", "chr1:1-100"],
            vec!["--vcf-max-nm", "5.25f", "-R", "chr1:1-100"],
            vec!["--vcf-gt-freq", "1.01", "-R", "chr1:1-100"],
            vec!["--vcf-gt-freq", "-0.1", "-R", "chr1:1-100"],
            vec!["--vcf-msi", "", "-R", "chr1:1-100"],
            vec!["--vcf-cluster-dist", "-1", "-R", "chr1:1-100"],
            vec!["--vcf-cluster-dist", "-R", "chr1:1-100"],
        ] {
            let mut full = vec!["-G", "ref.fa", "-b", "in.bam"];
            full.extend_from_slice(&bad_flags);
            let norm = normalize_args(&args(&full));
            assert!(
                Cli::try_parse_from(&norm).is_err(),
                "expected failure for {bad_flags:?} (norm={norm:?})"
            );
        }

        // 4. Separate-value single-dash typo rejection for all 11 new flags
        for single_dash in [
            "-vcf-af",
            "-vcf-min-depth",
            "-vcf-min-vd",
            "-vcf-qmean",
            "-vcf-mapq",
            "-vcf-pmean",
            "-vcf-sn",
            "-vcf-max-nm",
            "-vcf-gt-freq",
            "-vcf-msi",
            "-vcf-cluster-dist",
        ] {
            let norm = normalize_args(&args(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                single_dash,
                "1",
                "-R",
                "c:1-10",
            ]));
            let err = check_unsupported(&norm).expect_err(&format!(
                "expected Parse error for single-dash typo {single_dash}"
            ));
            let expected = format!("did you mean '-{single_dash}'?");
            assert!(
                err.to_string().contains(&expected),
                "missing '{expected}' in {err}"
            );
        }
    }

    #[test]
    fn batch12_bare_th_sentinel_isolated_from_explicit_u64_max() {
        use clap::CommandFactory as _;

        // Bare -th / --th / --threads both at end of argv and before another flag -> usize::MAX -> all_cores()
        for bare_argv in [
            &["-b", "a.bam", "-G", "r.fa", "-th"][..],
            &["-th", "-b", "a.bam", "-G", "r.fa"][..],
            &["-b", "a.bam", "-G", "r.fa", "--th"][..],
            &["--th", "-b", "a.bam", "-G", "r.fa"][..],
            &["-b", "a.bam", "-G", "r.fa", "--threads"][..],
            &["--threads", "-b", "a.bam", "-G", "r.fa"][..],
        ] {
            let norm = normalize_args(&args(bare_argv));
            check_unsupported(&norm).unwrap();
            let cli = Cli::try_parse_from(&norm).unwrap_or_else(|e| {
                panic!("bare threads {bare_argv:?} failed (norm={norm:?}): {e}")
            });
            assert_eq!(cli.threads, Some(usize::MAX), "argv={bare_argv:?}");
            assert_eq!(
                cli.to_config_with_rayon_env(Some("1")).unwrap().threads,
                all_cores(),
                "argv={bare_argv:?}"
            );
        }

        // Explicit u64::MAX string ("18446744073709551615") must be rejected on -th and all BED column flags
        for bad_argv in [
            &["-b", "a.bam", "-G", "r.fa", "-th", "18446744073709551615"][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-th",
                "18446744073709551615",
                "-R",
                "chr1:1-100",
            ][..],
            &["-b", "a.bam", "-G", "r.fa", "-th=18446744073709551615"][..],
            &["-b", "a.bam", "-G", "r.fa", "-th18446744073709551615"][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "--threads",
                "18446744073709551615",
            ][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "--threads=18446744073709551615",
            ][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-c",
                "18446744073709551615",
                "r.bed",
            ][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-S",
                "18446744073709551615",
                "r.bed",
            ][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-E",
                "18446744073709551615",
                "r.bed",
            ][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-s",
                "18446744073709551615",
                "r.bed",
            ][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-e",
                "18446744073709551615",
                "r.bed",
            ][..],
            &[
                "-b",
                "a.bam",
                "-G",
                "r.fa",
                "-g",
                "18446744073709551615",
                "r.bed",
            ][..],
        ] {
            let norm = normalize_args(&args(bad_argv));
            assert!(
                Cli::try_parse_from(&norm).is_err(),
                "expected Cli::try_parse_from Err on {bad_argv:?} (norm={norm:?})"
            );
        }

        let mut cmd = Cli::command();
        let short_help = cmd.render_help().to_string();
        let long_help = cmd.render_long_help().to_string();
        assert!(!short_help.contains('\0') && !short_help.contains("all_cores"));
        assert!(!long_help.contains('\0') && !long_help.contains("all_cores"));
    }

    #[test]
    fn normalize_args_threads_positional_bed_and_duplicate_parity() {
        // 1. Bare `-th` / `--th` / `--threads` immediately before positional BED
        for flag in ["-th", "--th", "--threads"] {
            let norm = normalize_args(&args(&[
                "-G",
                "ref.fa",
                "-b",
                "micro.bam",
                "-z",
                "1",
                flag,
                "micro.bed",
            ]));
            check_unsupported(&norm).unwrap();
            let cli = Cli::try_parse_from(&norm)
                .unwrap_or_else(|e| panic!("{flag} micro.bed failed (norm={norm:?}): {e}"));
            let cfg = cli.to_config_with_rayon_env(Some("1")).unwrap();
            assert_eq!(cfg.threads, all_cores(), "flag={flag}");
            assert_eq!(cfg.bed.as_deref(), Some("micro.bed"), "flag={flag}");
            assert!(cfg.zero_based);
        }

        // 2. Trailing flag after positional BED (`-th micro.bed -N SAMPLE1`)
        let trailing_norm = normalize_args(&args(&[
            "-G",
            "ref.fa",
            "-b",
            "micro.bam",
            "-z",
            "1",
            "-th",
            "micro.bed",
            "-N",
            "SAMPLE1",
        ]));
        let trailing_cfg = Cli::try_parse_from(&trailing_norm)
            .unwrap_or_else(|e| panic!("trailing -N failed (norm={trailing_norm:?}): {e}"))
            .to_config_with_rayon_env(Some("1"))
            .unwrap();
        assert_eq!(trailing_cfg.threads, all_cores());
        assert_eq!(trailing_cfg.bed.as_deref(), Some("micro.bed"));
        assert_eq!(trailing_cfg.sample, "SAMPLE1");

        // 3. Explicit `-th 2` followed by bare `-th` before `micro.bed` (`-th 2 -th micro.bed -N SAMPLE1`)
        let dup_bed_norm = normalize_args(&args(&[
            "-G",
            "ref.fa",
            "-b",
            "micro.bam",
            "-z",
            "1",
            "-th",
            "2",
            "-th",
            "micro.bed",
            "-N",
            "SAMPLE1",
        ]));
        let dup_bed_cfg = Cli::try_parse_from(&dup_bed_norm)
            .unwrap_or_else(|e| panic!("-th 2 -th micro.bed failed (norm={dup_bed_norm:?}): {e}"))
            .to_config()
            .unwrap();
        assert_eq!(dup_bed_cfg.threads, 2);
        assert_eq!(dup_bed_cfg.bed.as_deref(), Some("micro.bed"));
        assert_eq!(dup_bed_cfg.sample, "SAMPLE1");

        // 4. Duplicate `-th 2 -th bogus micro.bed` consumes `"bogus"` and honors first-wins `2`
        let dup_bogus_norm = normalize_args(&args(&[
            "-G",
            "ref.fa",
            "-b",
            "micro.bam",
            "-z",
            "1",
            "-th",
            "2",
            "-th",
            "bogus",
            "micro.bed",
        ]));
        let dup_bogus_cfg = Cli::try_parse_from(&dup_bogus_norm)
            .unwrap_or_else(|e| {
                panic!("-th 2 -th bogus micro.bed failed (norm={dup_bogus_norm:?}): {e}")
            })
            .to_config()
            .unwrap();
        assert_eq!(dup_bogus_cfg.threads, 2);
        assert_eq!(dup_bogus_cfg.bed.as_deref(), Some("micro.bed"));

        // 5. First `-th bogus micro.bed` (and `-R chr1:1-100 -th bogus`) fails cleanly with `"bogus"`
        for bad_argv in [
            &[
                "-G",
                "ref.fa",
                "-b",
                "micro.bam",
                "-z",
                "1",
                "-th",
                "bogus",
                "micro.bed",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "micro.bam",
                "-R",
                "chr1:1-100",
                "-th",
                "bogus",
            ][..],
        ] {
            let bad_norm = normalize_args(&args(bad_argv));
            let err = Cli::try_parse_from(&bad_norm).expect_err(&format!(
                "expected invalid thread error for {bad_argv:?} (norm={bad_norm:?})"
            ));
            let msg = err.to_string();
            assert!(
                msg.contains("bogus") && msg.contains("threads"),
                "expected error mentioning 'bogus' and '--threads', got: {msg}"
            );
        }
    }

    #[test]
    fn pileup_sort_flag_parses_and_merges() {
        let parse_cfg = |raw_flags: &[&str]| -> Result<
            vardictrust_core::config::Config,
            vardictrust_core::types::VardictError,
        > {
            let norm = normalize_args(&args(raw_flags));
            check_unsupported(&norm)?;
            let cli = Cli::try_parse_from(&norm)
                .map_err(|e| vardictrust_core::types::VardictError::Parse(e.to_string()))?;
            cli.to_config()
        };
        let on = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "-p",
            "--emit-intermediate",
            "--pileup-sort",
        ])
        .expect("valid flags");
        assert!(on.pileup_sort && on.pileup_sort_enabled());
        let off = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "-p",
            "--emit-intermediate",
        ])
        .expect("valid flags");
        assert!(!off.pileup_sort);
    }

    #[test]
    fn compat_profile_and_vcf_all_alleles_cli_contract() {
        use vardictrust_core::config::{CompatTarget, COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};
        use vardictrust_core::types::VardictError;

        let parse_cfg =
            |raw_flags: &[&str]| -> Result<vardictrust_core::config::Config, VardictError> {
                let norm = normalize_args(&args(raw_flags));
                check_unsupported(&norm)?;
                let cli =
                    Cli::try_parse_from(&norm).map_err(|e| VardictError::Parse(e.to_string()))?;
                cli.to_config()
            };

        // 1. Supported --compat targets & defaults
        let def_cfg = parse_cfg(&["-G", "ref.fa", "-b", "a.bam", "-R", "chr1:1-10"]).unwrap();
        assert_eq!(def_cfg.compat, COMPAT_VARDICTJAVA_1_8_3);
        assert!(!def_cfg.vcf_all_alleles);

        for vj_flags in [
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat",
                "vardictjava",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat",
                "1.8.3",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat",
                "vardictjava-1.8.3",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=VARDICTJAVA",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--parity",
                "--compat",
                "vardictjava",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat",
                "vardictjava",
                "--compat",
                "1.8.3",
            ][..],
        ] {
            let cfg = parse_cfg(vj_flags).unwrap_or_else(|e| panic!("failed {vj_flags:?}: {e}"));
            assert_eq!(cfg.compat, COMPAT_VARDICTJAVA_1_8_3, "flags={vj_flags:?}");
            assert_eq!(cfg.compat.target, CompatTarget::VardictJava183);
        }

        for off_flags in [
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat",
                "off",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat",
                "OFF",
                "--compat",
                "off",
            ][..],
        ] {
            let cfg = parse_cfg(off_flags).unwrap_or_else(|e| panic!("failed {off_flags:?}: {e}"));
            assert_eq!(cfg.compat, COMPAT_OFF, "flags={off_flags:?}");
            assert_eq!(cfg.compat.target, CompatTarget::Off);
        }

        let vj_cli_cfg = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--compat=vardictjava",
        ])
        .expect("--compat=vardictjava must succeed");
        assert_eq!(vj_cli_cfg.compat, COMPAT_VARDICTJAVA_1_8_3);
        let vj_all_49: [bool; 49] = [
            vj_cli_cfg.compat.sanitize_sample_info,
            vj_cli_cfg.compat.standard_dup_symbolic_alt,
            vj_cli_cfg.compat.shift3_3prime_alleles,
            vj_cli_cfg.compat.strict_region_bounds,
            vj_cli_cfg.compat.suppress_pileup_sentinels,
            vj_cli_cfg.compat.live_duprate,
            vj_cli_cfg.compat.preserve_mixed_sex_contigs,
            vj_cli_cfg.compat.cigar_homopolymer_merge,
            vj_cli_cfg.compat.eqx_cigar_read_length,
            vj_cli_cfg.compat.preserve_discordant_svs,
            vj_cli_cfg.compat.mark_dup_sv_inclusive_end,
            vj_cli_cfg.compat.sv_lazy_mate_pileup,
            vj_cli_cfg.compat.exact_binary_half_even,
            vj_cli_cfg.compat.reconcile_vd_dp,
            vj_cli_cfg.compat.coordinate_sorted_vars,
            vj_cli_cfg.compat.exact_35_overlap,
            vj_cli_cfg.compat.exact_cigar_dlen_match,
            vj_cli_cfg.compat.somatic_continue_after_bad_var,
            vj_cli_cfg.compat.adaptor_all_consensus_dirs,
            vj_cli_cfg.compat.canonical_sv_vcf_anchoring,
            vj_cli_cfg.compat.paired_somatic_amplicon,
            vj_cli_cfg.compat.cigar_strip_outer_hard_clips,
            vj_cli_cfg.compat.nonnegative_subtracted_means,
            vj_cli_cfg.compat.reconcile_strand_and_hq_sums,
            vj_cli_cfg.compat.reconcile_rd_vd_dp,
            vj_cli_cfg.compat.sanitize_iupac_alt_alleles,
            vj_cli_cfg.compat.sv_respect_min_len,
            vj_cli_cfg.compat.pileup_preserve_shifted_ref,
            vj_cli_cfg.compat.recompute_vartype_after_adj_complex,
            vj_cli_cfg.compat.strict_vcf_ad_number_r,
            vj_cli_cfg.compat.omit_nonsv_vcf_end,
            vj_cli_cfg.compat.canonical_vcf_gt,
            vj_cli_cfg.compat.sclip_majority_count_first,
            vj_cli_cfg.compat.mate_overlap_both_strands,
            vj_cli_cfg.compat.canonical_vcf_complex_left_align,
            vj_cli_cfg.compat.somatic_reconcile_split_alleles,
            vj_cli_cfg.compat.adj_snv_full_sclip_match,
            vj_cli_cfg.compat.indel_only_shift3,
            vj_cli_cfg.compat.somatic_loh_homozygous_alt,
            vj_cli_cfg.compat.mnp_exact_right_fold,
            vj_cli_cfg.compat.strict_unspanned_lgins_stitch,
            vj_cli_cfg.compat.consensus_bam_compat,
            vj_cli_cfg.compat.insertion_hicov_and_local_amp_dp,
            vj_cli_cfg.compat.mnp_cis_haplotype_phasing,
            vj_cli_cfg.compat.complex_indel_and_lgins_concordance,
            vj_cli_cfg.compat.spliced_overhang_and_homopolymer_filter,
            vj_cli_cfg.compat.somatic_multiallelic_loh_rescue,
            vj_cli_cfg.compat.continuous_pstd_qstd,
            vj_cli_cfg.compat.sv_downstream_vcf_interop,
        ];
        assert_eq!(vj_all_49, [false; 49]);

        let off_cli_cfg = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--compat=off",
        ])
        .expect("--compat=off must succeed");
        assert_eq!(off_cli_cfg.compat, COMPAT_OFF);
        let off_all_49: [bool; 49] = [
            off_cli_cfg.compat.sanitize_sample_info,
            off_cli_cfg.compat.standard_dup_symbolic_alt,
            off_cli_cfg.compat.shift3_3prime_alleles,
            off_cli_cfg.compat.strict_region_bounds,
            off_cli_cfg.compat.suppress_pileup_sentinels,
            off_cli_cfg.compat.live_duprate,
            off_cli_cfg.compat.preserve_mixed_sex_contigs,
            off_cli_cfg.compat.cigar_homopolymer_merge,
            off_cli_cfg.compat.eqx_cigar_read_length,
            off_cli_cfg.compat.preserve_discordant_svs,
            off_cli_cfg.compat.mark_dup_sv_inclusive_end,
            off_cli_cfg.compat.sv_lazy_mate_pileup,
            off_cli_cfg.compat.exact_binary_half_even,
            off_cli_cfg.compat.reconcile_vd_dp,
            off_cli_cfg.compat.coordinate_sorted_vars,
            off_cli_cfg.compat.exact_35_overlap,
            off_cli_cfg.compat.exact_cigar_dlen_match,
            off_cli_cfg.compat.somatic_continue_after_bad_var,
            off_cli_cfg.compat.adaptor_all_consensus_dirs,
            off_cli_cfg.compat.canonical_sv_vcf_anchoring,
            off_cli_cfg.compat.paired_somatic_amplicon,
            off_cli_cfg.compat.cigar_strip_outer_hard_clips,
            off_cli_cfg.compat.nonnegative_subtracted_means,
            off_cli_cfg.compat.reconcile_strand_and_hq_sums,
            off_cli_cfg.compat.reconcile_rd_vd_dp,
            off_cli_cfg.compat.sanitize_iupac_alt_alleles,
            off_cli_cfg.compat.sv_respect_min_len,
            off_cli_cfg.compat.pileup_preserve_shifted_ref,
            off_cli_cfg.compat.recompute_vartype_after_adj_complex,
            off_cli_cfg.compat.strict_vcf_ad_number_r,
            off_cli_cfg.compat.omit_nonsv_vcf_end,
            off_cli_cfg.compat.canonical_vcf_gt,
            off_cli_cfg.compat.sclip_majority_count_first,
            off_cli_cfg.compat.mate_overlap_both_strands,
            off_cli_cfg.compat.canonical_vcf_complex_left_align,
            off_cli_cfg.compat.somatic_reconcile_split_alleles,
            off_cli_cfg.compat.adj_snv_full_sclip_match,
            off_cli_cfg.compat.indel_only_shift3,
            off_cli_cfg.compat.somatic_loh_homozygous_alt,
            off_cli_cfg.compat.mnp_exact_right_fold,
            off_cli_cfg.compat.strict_unspanned_lgins_stitch,
            off_cli_cfg.compat.consensus_bam_compat,
            off_cli_cfg.compat.insertion_hicov_and_local_amp_dp,
            off_cli_cfg.compat.mnp_cis_haplotype_phasing,
            off_cli_cfg.compat.complex_indel_and_lgins_concordance,
            off_cli_cfg.compat.spliced_overhang_and_homopolymer_filter,
            off_cli_cfg.compat.somatic_multiallelic_loh_rescue,
            off_cli_cfg.compat.continuous_pstd_qstd,
            off_cli_cfg.compat.sv_downstream_vcf_interop,
        ];
        assert_eq!(off_all_49, [true; 49]);

        // Positional BED alongside `--compat off` must not miscount `"off"` as a positional BED
        let bed_off_cfg = parse_cfg(&[
            "--compat",
            "off",
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "targets.bed",
        ])
        .expect("--compat off with positional BED must succeed");
        assert_eq!(bed_off_cfg.compat, COMPAT_OFF);
        assert_eq!(bed_off_cfg.bed.as_deref(), Some("targets.bed"));

        // 2. Conflicting --compat / --parity combinations -> VardictError::Parse
        for (conflict_flags, expected_substr) in [
            (
                &[
                    "-G",
                    "ref.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--compat",
                    "vardictjava",
                    "--compat",
                    "off",
                ][..],
                "Conflicting --compat targets: cannot combine 'vardictjava' and 'off'",
            ),
            (
                &[
                    "-G",
                    "ref.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--compat",
                    "off",
                    "--compat",
                    "1.8.3",
                ][..],
                "Conflicting --compat targets: cannot combine 'vardictjava' and 'off'",
            ),
            (
                &[
                    "-G",
                    "ref.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--parity",
                    "--compat",
                    "off",
                ][..],
                "Conflicting flags: --parity cannot be combined with --compat off",
            ),
            (
                &[
                    "-G",
                    "ref.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--compat=off",
                    "--parity",
                ][..],
                "Conflicting flags: --parity cannot be combined with --compat off",
            ),
        ] {
            let err = parse_cfg(conflict_flags)
                .expect_err(&format!("expected conflict error for {conflict_flags:?}"));
            assert!(
                matches!(err, VardictError::Parse(_)),
                "expected VardictError::Parse for {conflict_flags:?}, got {err:?}"
            );
            assert!(
                err.to_string().contains(expected_substr),
                "expected '{expected_substr}' in '{err}' for {conflict_flags:?}"
            );
        }

        // 3. Invalid --compat targets (single and repeated) -> VardictError::Unsupported
        for bad_compat_flags in [
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat",
                "bogus",
            ][..],
            &[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat",
                "vardictjava",
                "--compat",
                "bogus",
            ][..],
        ] {
            let err = parse_cfg(bad_compat_flags)
                .expect_err(&format!("expected Unsupported for {bad_compat_flags:?}"));
            assert!(
                matches!(err, VardictError::Unsupported(_)),
                "expected VardictError::Unsupported for {bad_compat_flags:?}, got {err:?}"
            );
            assert!(
                err.to_string().contains("--compat bogus not supported"),
                "unexpected error message: {err}"
            );
        }

        // 4. AR-7 Flag-swallowing guards on `--compat` and `--completions`
        let bare_compat_before_g = normalize_args(&args(&[
            "--compat",
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ]));
        assert!(scan_has_region(&args(&[
            "--compat",
            "-R",
            "chr1:1-10",
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
        ])));
        check_unsupported(&bare_compat_before_g)
            .expect("--compat -G ... must pass check_unsupported so Clap rejects missing TARGET");
        let clap_err = Cli::try_parse_from(&bare_compat_before_g)
            .expect_err("--compat -G ... must fail Clap parse without swallowing -G");
        let clap_msg = clap_err.to_string();
        assert!(
            clap_msg.contains("--compat"),
            "expected Clap error to cite --compat (not missing -G), got: {clap_msg}"
        );

        let compat_then_th = normalize_args(&args(&[
            "--compat",
            "-th",
            "4",
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
        ]));
        assert!(
            compat_then_th.iter().any(|t| t == "--threads=4"),
            "--compat must not swallow -th during normalize_args: {compat_then_th:?}"
        );
        assert!(Cli::try_parse_from(&compat_then_th).is_err());

        for z_after in [&["--compat", "-Z"][..], &["--completions", "-Z"][..]] {
            let norm_z = normalize_args(&args(z_after));
            let err_z = check_unsupported(&norm_z).expect_err(&format!(
                "expected Unsupported on {z_after:?} (norm={norm_z:?})"
            ));
            assert!(
                matches!(err_z, VardictError::Unsupported(_)),
                "expected VardictError::Unsupported on {z_after:?}, got {err_z:?}"
            );
        }

        // 5. -vcf-all-alleles, -all-alleles, -orientation-bias, -noise-model, and -methylation rejected as GNU-only single-dash flags
        for (typo, suggestion) in [
            ("-vcf-all-alleles", "did you mean '--vcf-all-alleles'?"),
            ("-all-alleles", "did you mean '--all-alleles'?"),
            ("-orientation-bias", "did you mean '--orientation-bias'?"),
            ("-noise-model", "did you mean '--noise-model'?"),
            ("-methylation", "did you mean '--methylation'?"),
            ("-hotspot", "did you mean '--hotspot'?"),
        ] {
            let norm_typo = normalize_args(&args(&[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                typo,
                "-R",
                "chr1:1-10",
            ]));
            let err_typo = check_unsupported(&norm_typo)
                .expect_err(&format!("{typo} must be rejected by check_unsupported"));
            assert!(matches!(err_typo, VardictError::Parse(_)));
            assert!(
                err_typo.to_string().contains(suggestion),
                "expected '{suggestion}' in '{err_typo}'"
            );
        }

        // --orientation-bias[=MAX_AF:MIN_SOB:MAX_OBP|annotate]: bare sets default, =annotate disables filter,
        // first-wins on multiple occurrences, bare --orientation-bias does NOT swallow trailing <BED>,
        // and -N -orientation-bias stays a sample name.
        assert!(vj_cli_cfg.orientation_bias.is_none());
        let cfg_ob = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--orientation-bias",
        ])
        .expect("--orientation-bias must parse cleanly");
        assert_eq!(
            cfg_ob.orientation_bias,
            Some(vardictrust_core::config::OrientationBiasConfig::default())
        );

        let cfg_ob_bed = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "--orientation-bias",
            "targets.bed",
        ])
        .expect("bare --orientation-bias before positional BED must not swallow BED");
        assert_eq!(
            cfg_ob_bed.orientation_bias,
            Some(vardictrust_core::config::OrientationBiasConfig::default())
        );
        assert_eq!(cfg_ob_bed.bed.as_deref(), Some("targets.bed"));

        let cfg_ob_first_wins = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--orientation-bias=annotate",
            "--orientation-bias=0.20:0.75:0.05",
        ])
        .expect("--orientation-bias first-wins must parse cleanly");
        assert_eq!(
            cfg_ob_first_wins.orientation_bias,
            Some(vardictrust_core::config::OrientationBiasConfig::annotate())
        );

        assert!(parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--orientation-bias=annotate",
            "--orientation-bias=bad",
        ])
        .is_err());

        let cfg_sample_ob = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "-N",
            "-orientation-bias",
        ])
        .expect("-N -orientation-bias must remain a sample name");
        assert_eq!(cfg_sample_ob.sample, "-orientation-bias");
        assert!(cfg_sample_ob.orientation_bias.is_none());

        // --noise-model[=MAX_ERRP|annotate|off] and --methylation:
        // default off on parity/short-read, default Some(0.005) on --preset hifi|ont,
        // overrideable via --noise-model=off / =annotate / =0.02, first-wins, and never swallows <BED>.
        assert!(vj_cli_cfg.noise_model.is_none());
        assert!(!vj_cli_cfg.methylation);

        let cfg_nm_meth_bed = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "--noise-model",
            "--methylation",
            "targets.bed",
        ])
        .expect("bare --noise-model and --methylation before positional BED must not swallow BED");
        assert_eq!(
            cfg_nm_meth_bed.noise_model,
            Some(vardictrust_core::noise::NoiseModelConfig::default())
        );
        assert!(cfg_nm_meth_bed.methylation);
        assert_eq!(cfg_nm_meth_bed.bed.as_deref(), Some("targets.bed"));

        let cfg_hifi_nm_default = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--preset",
            "hifi",
        ])
        .expect("--preset hifi must enable default noise_model");
        assert_eq!(
            cfg_hifi_nm_default.noise_model,
            Some(vardictrust_core::noise::NoiseModelConfig::default())
        );

        let cfg_hifi_nm_off = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--preset",
            "hifi",
            "--noise-model=off",
            "--noise-model=0.02",
        ])
        .expect("--preset hifi --noise-model=off first-wins must disable noise_model");
        assert!(cfg_hifi_nm_off.noise_model.is_none());

        let cfg_ont_nm_ann = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--preset",
            "ont",
            "--noise-model=annotate",
        ])
        .expect("--preset ont --noise-model=annotate must set annotate_only");
        assert_eq!(
            cfg_ont_nm_ann.noise_model,
            Some(vardictrust_core::noise::NoiseModelConfig::annotate())
        );

        assert!(parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--noise-model=off",
            "--noise-model=bad",
        ])
        .is_err());

        // 6. --vcf-all-alleles and --all-alleles set cfg.vcf_all_alleles = true while -A stays sv_min_af
        for allele_flag in ["--vcf-all-alleles", "--all-alleles"] {
            let cfg_a = parse_cfg(&[
                "-G",
                "ref.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                allele_flag,
            ])
            .unwrap_or_else(|e| panic!("{allele_flag} failed: {e}"));
            assert!(
                cfg_a.vcf_all_alleles,
                "{allele_flag} must set vcf_all_alleles"
            );
            assert_eq!(
                cfg_a.sv_min_af, 4,
                "{allele_flag} must leave -A (sv_min_af) at default 4"
            );
        }
        let cfg_short_cap_a =
            parse_cfg(&["-G", "ref.fa", "-b", "a.bam", "-R", "chr1:1-10", "-A", "7"])
                .expect("-A 7 must remain sv_min_af");
        assert_eq!(cfg_short_cap_a.sv_min_af, 7);
        assert!(!cfg_short_cap_a.vcf_all_alleles);
    }

    #[test]
    fn compat_wave2_and_min_splitreads_explicit_cli_contract() {
        use clap::CommandFactory;
        use vardictrust_core::config::{COMPAT_OFF, COMPAT_VARDICTJAVA_1_8_3};

        assert_eq!(Cli::command().get_arguments().count(), 102);

        let parse_cfg = |raw_flags: &[&str]| -> vardictrust_core::config::Config {
            let norm = normalize_args(&args(raw_flags));
            check_unsupported(&norm).expect("check_unsupported");
            Cli::try_parse_from(&norm)
                .expect("Cli::try_parse_from")
                .to_config()
                .expect("Cli::to_config")
        };

        let def_cfg = parse_cfg(&["-G", "ref.fa", "-b", "a.bam", "-R", "chr1:1-10"]);
        assert_eq!(def_cfg.vcf_min_splitreads, 1);
        assert!(!def_cfg.vcf_min_splitreads_explicit);
        assert_eq!(def_cfg.compat, COMPAT_VARDICTJAVA_1_8_3);
        assert!(!def_cfg.compat.cigar_homopolymer_merge);
        assert!(!def_cfg.compat.eqx_cigar_read_length);
        assert!(!def_cfg.compat.preserve_discordant_svs);
        assert!(!def_cfg.compat.mark_dup_sv_inclusive_end);
        assert!(!def_cfg.compat.sv_lazy_mate_pileup);
        assert!(!def_cfg.compat.exact_binary_half_even);

        // Explicit --min-splitreads 1 (same numeric value as default, but explicitly supplied)
        let exp_one = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--min-splitreads",
            "1",
        ]);
        assert_eq!(exp_one.vcf_min_splitreads, 1);
        assert!(exp_one.vcf_min_splitreads_explicit);

        let exp_zero = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--compat=off",
            "--min-splitreads=0",
        ]);
        assert_eq!(exp_zero.vcf_min_splitreads, 0);
        assert!(exp_zero.vcf_min_splitreads_explicit);
        assert_eq!(exp_zero.compat, COMPAT_OFF);
        assert!(exp_zero.compat.cigar_homopolymer_merge);
        assert!(exp_zero.compat.eqx_cigar_read_length);
        assert!(exp_zero.compat.preserve_discordant_svs);
        assert!(exp_zero.compat.mark_dup_sv_inclusive_end);
        assert!(exp_zero.compat.sv_lazy_mate_pileup);
        assert!(exp_zero.compat.exact_binary_half_even);

        let off_implicit = parse_cfg(&[
            "-G",
            "ref.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--compat",
            "off",
        ]);
        assert_eq!(off_implicit.vcf_min_splitreads, 1);
        assert!(!off_implicit.vcf_min_splitreads_explicit);
        assert_eq!(off_implicit.compat, COMPAT_OFF);
    }

    #[test]
    fn wave4_af_raw_single_primer_and_vardictcpp_aliases_cli_contract() {
        use clap::CommandFactory;
        use std::io::Write as _;
        use vardictrust_core::types::VardictError;

        let parse_res =
            |raw_flags: &[&str]| -> Result<vardictrust_core::config::Config, VardictError> {
                let norm = normalize_args(&args(raw_flags));
                check_unsupported(&norm)?;
                let cli =
                    Cli::try_parse_from(&norm).map_err(|e| VardictError::Parse(e.to_string()))?;
                cli.to_config()
            };

        // 1. Omitted vs explicit -f / --af-threshold -> af_threshold_raw
        let omitted = parse_res(&["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10"]).unwrap();
        assert!((omitted.af_threshold - 0.01).abs() < f64::EPSILON);
        assert!(omitted.af_threshold_raw.is_none());
        assert!(!omitted.amplicon_single_primer);

        for (flag, raw_f, exp_val, exp_raw, exp_truthy_zero) in [
            ("-f", "0.050", 0.05, "0.050", false),
            ("-f", "1e-5", 1e-5, "1e-5", false),
            ("-f", "0.0", 0.0, "0.0", true),
            ("-f", "0", 0.0, "0", false),
            ("-f", ".01", 0.01, ".01", false),
            ("-f", "0.05d", 0.05, "0.05", false),
            ("--af-threshold", " 0.050 ", 0.05, "0.050", false),
            ("--af-threshold", "\t1e-5F\n", 1e-5, "1e-5", false),
        ] {
            let cfg = parse_res(&["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", flag, raw_f])
                .unwrap_or_else(|e| panic!("{flag} {raw_f:?} failed: {e}"));
            assert!(
                (cfg.af_threshold - exp_val).abs() <= 1e-15,
                "{flag} {raw_f:?}: af_threshold={}",
                cfg.af_threshold
            );
            assert_eq!(
                cfg.af_threshold_raw.as_deref(),
                Some(exp_raw),
                "{flag} {raw_f:?}"
            );
            assert_eq!(
                cfg.af_threshold_truthy_zero, exp_truthy_zero,
                "{flag} {raw_f:?}"
            );
        }

        // Pileup -p overrides freq to -1.0 while preserving af_threshold and af_threshold_raw
        let pileup_f = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "-f",
            "0.001",
            "-p",
        ])
        .unwrap();
        assert_eq!(pileup_f.freq, -1.0);
        assert!((pileup_f.af_threshold - 0.001).abs() <= 1e-15);
        assert_eq!(pileup_f.af_threshold_raw.as_deref(), Some("0.001"));

        // Invalid -f values fail cleanly
        for bad_f in ["0.05;bad", "0.05 0.1", "NaN", "inf"] {
            assert!(
                parse_res(&["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", "-f", bad_f]).is_err(),
                "expected Err on -f {bad_f:?}"
            );
        }

        // 2. -sp / --amplicon-single-primer + error without -a or 8-column BED
        for sp_argv in [
            &["-G", "r.fa", "-b", "a.bam", "-a", "-sp", "panel.bed"][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-sp",
                "-a",
                "10:0.95",
                "panel.bed",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--amplicon-single-primer",
                "-a",
                "panel.bed",
            ][..],
        ] {
            let cfg_sp = parse_res(sp_argv).unwrap_or_else(|e| panic!("{sp_argv:?} failed: {e}"));
            assert!(cfg_sp.amplicon_single_primer);
            assert!(cfg_sp.amplicon.is_some());
            assert_eq!(cfg_sp.bed.as_deref(), Some("panel.bed"));
        }

        for bad_sp in [
            &["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-100", "-sp"][..],
            &["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-100", "-a", "-sp"][..],
            &["-G", "r.fa", "-b", "a.bam", "-sp"][..],
        ] {
            let err = parse_res(bad_sp).expect_err(&format!("expected Err for {bad_sp:?}"));
            assert!(matches!(err, VardictError::Parse(_)), "got {err:?}");
            assert!(
                err.to_string()
                    .contains("--amplicon-single-primer (-sp) requires amplicon mode"),
                "unexpected msg: {err}"
            );
        }

        let mut bed4 = tempfile::NamedTempFile::new().expect("temp 4-col bed");
        writeln!(bed4, "chr1\t10\t100\tGENE1").unwrap();
        let bed4_path = bed4.path().to_str().unwrap().to_string();
        let cfg_bed4 = parse_res(&["-G", "missing_ref.fa", "-b", "a.bam", "-sp", &bed4_path])
            .expect("-sp with BED path parses before BED column inspection");
        assert!(cfg_bed4.amplicon_single_primer);
        let run_err_4 = vardictrust_core::run(&cfg_bed4)
            .expect_err("-sp on 4-col BED without -a must fail in resolve_effective_config");
        assert!(matches!(run_err_4, VardictError::Parse(_)));
        assert!(
            run_err_4
                .to_string()
                .contains("--amplicon-single-primer (-sp) requires amplicon mode"),
            "unexpected 4-col BED error: {run_err_4}"
        );

        let mut bed8 = tempfile::NamedTempFile::new().expect("temp 8-col bed");
        writeln!(bed8, "chr1\t10\t100\tGENE1\t0\t+\t20\t100").unwrap();
        let bed8_path = bed8.path().to_str().unwrap().to_string();
        let cfg_bed8 =
            parse_res(&["-G", "missing_ref.fa", "-b", "a.bam", "-sp", &bed8_path]).unwrap();
        let run_err_8 = vardictrust_core::run(&cfg_bed8)
            .expect_err("expected missing FASTA failure after passing resolve_effective_config");
        assert!(
            !run_err_8
                .to_string()
                .contains("--amplicon-single-primer (-sp) requires amplicon mode"),
            "8-col amplicon BED must auto-satisfy -sp without -a, got: {run_err_8}"
        );

        // 3. Hidden vardictcpp v2..v4 aliases (--vcfall, --noend, --vcfpass, --vcf) keeping count == 102
        let mut cmd = Cli::command();
        assert_eq!(cmd.get_arguments().count(), 102);
        let short_help = cmd.render_help().to_string();
        let long_help = cmd.render_long_help().to_string();
        for hidden_alias in ["--vcfall", "--noend", "--vcfpass"] {
            assert!(
                !short_help.contains(hidden_alias) && !long_help.contains(hidden_alias),
                "hidden alias {hidden_alias} must not appear in --help"
            );
        }
        assert!(
            !short_help.contains("-v, --vcf") && !long_help.contains("-v, --vcf"),
            "--vcf alias on -v must remain hidden in --help"
        );
        for switch_citation in [
            "somatic_continue_after_bad_var",
            "joachimwolff/VarDictJava#4",
            "adaptor_all_consensus_dirs",
            "AstraZeneca-NGS/VarDictJava#240",
            "canonical_sv_vcf_anchoring",
            "AstraZeneca-NGS/VarDictJava#398",
            "paired_somatic_amplicon",
            "AstraZeneca-NGS/VarDictJava#378",
            "consensus_bam_compat",
            "palakpsheth/VarDictRust#96",
            "insertion_hicov_and_local_amp_dp",
            "mnp_cis_haplotype_phasing",
            "complex_indel_and_lgins_concordance",
            "spliced_overhang_and_homopolymer_filter",
            "somatic_multiallelic_loh_rescue",
            "continuous_pstd_qstd",
            "palakpsheth/VarDictRust#160",
        ] {
            assert!(
                short_help.contains(switch_citation),
                "missing '{switch_citation}' in --compat help:\n{short_help}"
            );
        }

        let cpp_cfg = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--vcf",
            "--vcfall",
            "--noend",
            "--vcfpass",
        ])
        .unwrap();
        assert!(cpp_cfg.vcf_all_alleles);
        assert!(cpp_cfg.omit_end_tag);
        assert!(cpp_cfg.vcf_no_end_explicit);
        assert!(cpp_cfg.vcf_pass_only);

        // 4. GNU_ONLY_LONG_FLAGS_SINGLE_DASH rejecting -vcf, -vcfall, -noend, -vcfpass, -amplicon-single-primer
        for single_dash in [
            "-vcf",
            "-vcfall",
            "-noend",
            "-vcfpass",
            "-amplicon-single-primer",
        ] {
            let err = parse_res(&["-G", "r.fa", "-b", "a.bam", single_dash, "-R", "chr1:1-10"])
                .expect_err(&format!("expected Parse error on {single_dash}"));
            assert!(matches!(err, VardictError::Parse(_)));
            let want = format!("did you mean '-{single_dash}'?");
            assert!(err.to_string().contains(&want), "got {err}");
        }

        // 5. --vcf + --emit-intermediate / -i / --splice error, while legacy -v -i succeeds
        for conflict in [
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--vcf",
                "--emit-intermediate",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--emit-intermediate",
                "--vcf",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--vcf",
                "-i",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--vcf",
                "--splice",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--vcf",
                "-splice",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--vcf",
                "-pi",
            ][..],
        ] {
            let err = parse_res(conflict).expect_err(&format!("expected conflict on {conflict:?}"));
            assert!(matches!(err, VardictError::Parse(_)), "got {err:?}");
            assert!(err.to_string().contains("--vcf"), "got {err}");
        }
        let legacy_vi = parse_res(&["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", "-v", "-i"])
            .expect("legacy -v -i must remain accepted");
        assert!(legacy_vi.splice);
        let sample_named_vcf = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "-N",
            "--vcf",
            "--emit-intermediate",
        ])
        .expect("-N --vcf must not trigger --vcf flag conflict");
        assert_eq!(sample_named_vcf.sample, "--vcf");
        assert!(sample_named_vcf.emit_intermediate);

        // 6. completions_man.rs -sp parity across Bash, Zsh, Fish, and Manpage
        let mut bash_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Bash, &mut bash_buf).unwrap();
        let bash_txt = String::from_utf8(bash_buf).unwrap();
        assert!(bash_txt.contains(" -sp ") && bash_txt.contains("--amplicon-single-primer"));

        let mut zsh_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Zsh, &mut zsh_buf).unwrap();
        let zsh_txt = String::from_utf8(zsh_buf).unwrap();
        assert!(zsh_txt.contains("'(-sp --amplicon-single-primer)-sp["));
        assert!(zsh_txt.contains("'(-sp --amplicon-single-primer)--amplicon-single-primer["));
        assert!(zsh_txt.contains("'(-UN --UN)--UN["));
        assert!(zsh_txt.contains("'(-th --threads)--threads=-["));

        let mut fish_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Fish, &mut fish_buf).unwrap();
        let fish_txt = String::from_utf8(fish_buf).unwrap();
        assert!(
            fish_txt.contains(" -sp ") && fish_txt.contains("complete -c vardictrust -o sp -d")
        );
    }

    #[test]
    fn test_negative_f_freq_parity_and_non_finite_rejection() {
        use vardictrust_core::types::VardictError;

        let parse_res =
            |raw_flags: &[&str]| -> Result<vardictrust_core::config::Config, VardictError> {
                let norm = normalize_args(&args(raw_flags));
                check_unsupported(&norm)?;
                let cli =
                    Cli::try_parse_from(&norm).map_err(|e| VardictError::Parse(e.to_string()))?;
                cli.to_config()
            };

        for (flag_args, exp) in [
            (&["-f", "-1"][..], -1.0),
            (&["-f", "-0.01"][..], -0.01),
            (&["-f=-1e-2"][..], -0.01),
            (&["--af-threshold", "-1"][..], -1.0),
        ] {
            let mut argv = vec!["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10"];
            argv.extend_from_slice(flag_args);
            let mut cfg = parse_res(&argv).unwrap_or_else(|e| panic!("{flag_args:?} failed: {e}"));
            assert!(
                (cfg.freq - exp).abs() <= 1e-15,
                "{flag_args:?}: freq={}",
                cfg.freq
            );
            assert!(
                (cfg.af_threshold - exp).abs() <= 1e-15,
                "{flag_args:?}: af_threshold={}",
                cfg.af_threshold
            );
            assert!(!cfg.af_threshold_truthy_zero);
            assert_eq!(cfg.af_threshold_raw, None, "{flag_args:?}");
            cfg.validate_vcf_thresholds().unwrap();
        }

        let neg_zero = parse_res(&["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", "-f", "-0.0"])
            .expect("-f -0.0 must normalize to 0.0");
        assert_eq!(neg_zero.af_threshold.to_bits(), 0.0_f64.to_bits());
        assert_eq!(neg_zero.af_threshold_raw.as_deref(), Some("0.0"));

        for non_finite in ["NaN", "Infinity"] {
            let err = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "-f",
                non_finite,
            ])
            .expect_err(&format!("expected Err on -f {non_finite}"));
            assert!(matches!(err, VardictError::Parse(_)));
            assert!(
                err.to_string().contains("Invalid -f value"),
                "unexpected error for -f {non_finite}: {err}"
            );
        }
    }

    #[test]
    fn workflow_preset_cli_precedence_and_completions_contract() {
        use vardictrust_core::config::{VcfThreshold, WorkflowPreset, COMPAT_OFF};
        use vardictrust_core::types::VardictError;

        let parse_res =
            |raw_flags: &[&str]| -> Result<vardictrust_core::config::Config, VardictError> {
                let norm = normalize_args(&args(raw_flags));
                check_unsupported(&norm)?;
                let cli =
                    Cli::try_parse_from(&norm).map_err(|e| VardictError::Parse(e.to_string()))?;
                cli.to_config()
            };

        // 1. All 4 presets + case-insensitivity + idempotent duplicates + --compat=off
        let wgs = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wgs",
            "--preset=WGS",
            "--compat=off",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(wgs.preset, Some(WorkflowPreset::Wgs));
        assert_eq!(wgs.compat, COMPAT_OFF);
        assert!(wgs.zero_based);
        assert!(!wgs.zero_based_defined);
        assert_eq!(wgs.column_for_chromosome, Some(0));
        assert_eq!(wgs.col_gene, Some(3));
        assert!(!wgs.omit_end_tag);
        assert_eq!(wgs.vcf_af, Some(VcfThreshold::new(0.05)));

        let wes =
            parse_res(&["-G", "r.fa", "-b", "a.bam", "--preset", "WES", "exome.bed"]).unwrap();
        assert_eq!(wes.preset, Some(WorkflowPreset::Wes));
        assert!((wes.freq - 0.01).abs() < f64::EPSILON);
        assert_eq!(wes.vcf_af, Some(VcfThreshold::new(0.02)));
        assert_eq!(wes.vcf_min_depth, Some(VcfThreshold::new(20)));
        assert_eq!(wes.vcf_min_vd, Some(VcfThreshold::new(4)));

        // --preset amplicon with -sp (no explicit -a needed!)
        let amp_sp = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "amplicon",
            "-sp",
            "panel8.bed",
        ])
        .unwrap();
        assert_eq!(amp_sp.preset, Some(WorkflowPreset::Amplicon));
        assert_eq!(amp_sp.amplicon.as_deref(), Some("10:0.95"));
        assert!(amp_sp.amplicon_single_primer);
        assert_eq!(amp_sp.column_for_chromosome, None);

        let ctdna =
            parse_res(&["-G", "r.fa", "-b", "a.bam", "--preset=ctDNA", "cfdna.bed"]).unwrap();
        assert_eq!(ctdna.preset, Some(WorkflowPreset::Ctdna));
        assert!((ctdna.freq - 0.001).abs() < f64::EPSILON);
        assert_eq!(ctdna.min_reads, 3);
        assert_eq!(ctdna.vcf_af, Some(VcfThreshold::new(0.002)));
        assert_eq!(ctdna.vcf_min_depth, Some(VcfThreshold::new(100)));
        assert_eq!(ctdna.vcf_qmean, Some(VcfThreshold::new(25.0)));

        let hifi = parse_res(&["-G", "r.fa", "-b", "a.bam", "--preset=HiFi", "hifi.bed"]).unwrap();
        assert_eq!(hifi.preset, Some(WorkflowPreset::Hifi));
        assert_eq!(hifi.compat, COMPAT_OFF);
        assert!(hifi.zero_based);
        assert_eq!(hifi.col_gene, Some(3));
        assert_eq!(hifi.column_for_chromosome, Some(0));
        assert!((hifi.freq - 0.10).abs() < f64::EPSILON);
        assert_eq!(hifi.min_reads, 3);
        assert_eq!(hifi.max_mismatches, 200);
        assert_eq!(hifi.indel_size, 2_000);
        assert!(!hifi.vcf_pstd_filter);
        assert_eq!(hifi.vcf_max_nm, None);

        let ont = parse_res(&["-G", "r.fa", "-b", "a.bam", "--preset", "ONT", "ont.bed"]).unwrap();
        assert_eq!(ont.preset, Some(WorkflowPreset::Ont));
        assert_eq!(ont.compat, COMPAT_OFF);
        assert!(ont.zero_based);
        assert_eq!(ont.col_gene, Some(3));
        assert_eq!(ont.column_for_chromosome, Some(0));
        assert!((ont.freq - 0.15).abs() < f64::EPSILON);
        assert_eq!(ont.min_reads, 4);
        assert_eq!(ont.max_mismatches, 500);
        assert_eq!(ont.indel_size, 2_000);
        assert!(!ont.vcf_pstd_filter);
        assert_eq!(ont.vcf_max_nm, None);
        assert_eq!(ont.vcf_msi, Some(VcfThreshold::new(16.0)));

        let ultima =
            parse_res(&["-G", "r.fa", "-b", "a.bam", "--preset", "Ultima", "u.bed"]).unwrap();
        assert_eq!(ultima.preset, Some(WorkflowPreset::Ultima));
        assert_eq!(ultima.compat, COMPAT_OFF);
        assert!(ultima.zero_based);
        assert_eq!(ultima.col_gene, Some(3));
        assert_eq!(ultima.column_for_chromosome, Some(0));
        assert!((ultima.freq - 0.05).abs() < f64::EPSILON);
        assert_eq!(ultima.vcf_af, Some(VcfThreshold::new(0.05)));
        assert_eq!(ultima.vcf_min_depth, Some(VcfThreshold::new(10)));
        assert_eq!(ultima.vcf_min_vd, Some(VcfThreshold::new(3)));
        assert_eq!(
            ultima.noise_model,
            Some(vardictrust_core::noise::NoiseModelConfig::default())
        );
        let ultima_nm_off = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ultima",
            "--noise-model=off",
            "u.bed",
        ])
        .unwrap();
        assert_eq!(ultima_nm_off.noise_model, None);
        assert!(parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ultima",
            "--compat=vardictjava",
            "u.bed",
        ])
        .is_err());
        let ultima_v13 = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ultima",
            "--compat=v1.3",
            "u.bed",
        ])
        .unwrap();
        assert_eq!(ultima_v13.compat, vardictrust_core::config::COMPAT_V1_3);

        // 2. Explicit -f clears preset vcf_af unless --vcf-af is also explicitly passed (AR-10)
        let wgs_f = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wgs",
            "-f",
            "0.01",
            "targets.bed",
        ])
        .unwrap();
        assert!((wgs_f.freq - 0.01).abs() < f64::EPSILON);
        assert!((wgs_f.af_threshold - 0.01).abs() < f64::EPSILON);
        assert_eq!(wgs_f.af_threshold_raw.as_deref(), Some("0.01"));
        assert_eq!(wgs_f.vcf_af, None);

        let wgs_f_vcfaf = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wgs",
            "-f",
            "0.01",
            "--vcf-af",
            "0.03",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(
            wgs_f_vcfaf.vcf_af,
            Some(VcfThreshold::with_raw(0.03, "0.03".to_string()))
        );

        // 3. Pileup -p overrides freq=-1.0 & min_reads=0 after preset defaults
        let wgs_p = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wgs",
            "-p",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(wgs_p.freq, -1.0);
        assert_eq!(wgs_p.min_reads, 0);
        assert!((wgs_p.af_threshold - 0.05).abs() < f64::EPSILON);

        // 4. Custom BED column collision fallback on col_gene (AR-20) + -R / -z interaction
        let custom_cols = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wgs",
            "-c",
            "2",
            "-S",
            "3",
            "-E",
            "4",
            "custom.tsv",
        ])
        .unwrap();
        assert_eq!(
            (
                custom_cols.col_chr,
                custom_cols.col_start,
                custom_cols.col_end,
                custom_cols.col_gene
            ),
            (1, 2, 3, Some(12))
        );
        assert!(custom_cols.omit_end_tag);

        let refgene_cols = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wes",
            "-c",
            "3",
            "-S",
            "7",
            "-E",
            "8",
            "-s",
            "10",
            "-e",
            "11",
            "refGene.txt",
        ])
        .unwrap();
        assert_eq!(refgene_cols.col_gene, Some(12));

        let amp_default = parse_res(&[
            "-G", "r.fa", "-b", "a.bam", "--preset", "amplicon", "amp.bed",
        ])
        .unwrap();
        assert_eq!(amp_default.flag_filter, 0x104);
        assert_eq!(amp_default.samfilter_raw, "0x104");

        let amp_explicit_504 = parse_res(&[
            "-G", "r.fa", "-b", "a.bam", "--preset", "amplicon", "-F", "0x504", "amp.bed",
        ])
        .unwrap();
        assert_eq!(amp_explicit_504.flag_filter, 0x504);
        assert_eq!(amp_explicit_504.samfilter_raw, "0x504");

        let amp_explicit_0 = parse_res(&[
            "-G", "r.fa", "-b", "a.bam", "--preset", "amplicon", "-F", "0", "amp.bed",
        ])
        .unwrap();
        assert_eq!(amp_explicit_0.flag_filter, 0);
        assert_eq!(amp_explicit_0.samfilter_raw, "0");

        let redundant_bed_cols = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wes",
            "-c",
            "1",
            "-S",
            "2",
            "-E",
            "3",
            "panel4.bed",
        ])
        .unwrap();
        assert_eq!(redundant_bed_cols.col_gene, Some(3));

        for non_amp_preset in ["wgs", "somatic", "wes", "ctdna", "hifi", "ont", "ultima"] {
            let sp_err = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--preset",
                non_amp_preset,
                "-sp",
                "qiaseq.amp8.bed",
            ])
            .unwrap_err();
            assert!(
                sp_err
                    .to_string()
                    .contains("--preset wgs|somatic|wes|ctdna|hifi|ont|ultima requires explicit -a (or use --preset amplicon)"),
                "unexpected error for {non_amp_preset}: {sp_err}"
            );
        }
        for lr_preset in ["hifi", "ont"] {
            let lr_custom_cols = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--preset",
                lr_preset,
                "-c",
                "2",
                "-S",
                "3",
                "-E",
                "4",
                "custom.tsv",
            ])
            .unwrap();
            assert_eq!(lr_custom_cols.col_gene, Some(12));
        }

        let wgs_reg_1b = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wgs",
            "-R",
            "chr1:100-200",
        ])
        .unwrap();
        assert!(!wgs_reg_1b.zero_based);
        assert!(!wgs_reg_1b.zero_based_defined);

        let wgs_reg_0b = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wgs",
            "-R",
            "chr1:100-200",
            "-z",
        ])
        .unwrap();
        assert!(wgs_reg_0b.zero_based);
        assert!(wgs_reg_0b.zero_based_defined);

        // 5. Rejections: -preset, --preset -G, unknown preset, --parity, --compat=vardictjava, conflicting presets, amplicon + -R / -i
        let single_dash_err =
            parse_res(&["-G", "r.fa", "-b", "a.bam", "-preset", "wgs"]).unwrap_err();
        assert!(single_dash_err
            .to_string()
            .contains("did you mean '--preset'?"));
        let sample_named_preset = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "-N",
            "-preset",
        ])
        .unwrap();
        assert_eq!(sample_named_preset.sample, "-preset");

        let missing_val_err =
            parse_res(&["--preset", "-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10"]).unwrap_err();
        assert!(matches!(missing_val_err, VardictError::Parse(_)));

        let unknown_preset_err = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--preset",
            "pacbio",
        ])
        .unwrap_err();
        assert!(matches!(unknown_preset_err, VardictError::Parse(_)));
        assert!(unknown_preset_err
            .to_string()
            .contains("'hifi', 'ont', or 'ultima'"));

        for bad_combo in [
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--preset",
                "wgs",
                "--parity",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--preset",
                "hifi",
                "--parity",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--preset",
                "ont",
                "--compat=vardictjava",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--preset",
                "wgs",
                "--preset",
                "wes",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--preset",
                "amplicon",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--preset",
                "amplicon",
                "-i",
                "panel8.bed",
            ][..],
        ] {
            let err = parse_res(bad_combo).expect_err(&format!("expected Err on {bad_combo:?}"));
            assert!(matches!(err, VardictError::Parse(_)), "got {err:?}");
        }

        // 6. Completions & manpage include --preset and wgs somatic wes amplicon ctdna hifi ont ultima
        let mut bash_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Bash, &mut bash_buf).unwrap();
        let bash_txt = String::from_utf8(bash_buf).unwrap();
        assert!(
            bash_txt.contains("--preset)")
                && bash_txt.contains("\"wgs somatic wes amplicon ctdna hifi ont ultima\""),
            "bash completions missing --preset arm:\n{bash_txt}"
        );

        let mut zsh_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Zsh, &mut zsh_buf).unwrap();
        let zsh_txt = String::from_utf8(zsh_buf).unwrap();
        assert!(
            zsh_txt.contains("--preset[")
                && zsh_txt.contains(":PRESET:(wgs somatic wes amplicon ctdna hifi ont ultima)"),
            "zsh completions missing --preset spec:\n{zsh_txt}"
        );

        let mut fish_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Fish, &mut fish_buf).unwrap();
        let fish_txt = String::from_utf8(fish_buf).unwrap();
        assert!(
            fish_txt
                .contains("-l preset -r -f -a 'wgs somatic wes amplicon ctdna hifi ont ultima'"),
            "fish completions missing --preset spec:\n{fish_txt}"
        );

        let mut man_buf = Vec::new();
        completions_man::write_manpage(&mut man_buf).unwrap();
        let man_txt = String::from_utf8(man_buf).unwrap();
        assert!(
            man_txt.contains("\\-\\-preset <PRESET>"),
            "manpage missing --preset synopsis:\n{man_txt}"
        );
    }

    #[test]
    fn test_lane3_s06_preset_min_reads_and_base_qual_clamp_vcf_floors() {
        use vardictrust_core::config::{VcfThreshold, WorkflowPreset};
        use vardictrust_core::types::VardictError;

        let parse_res =
            |raw_flags: &[&str]| -> Result<vardictrust_core::config::Config, VardictError> {
                let raw = args(raw_flags);
                check_unsupported(&raw)?;
                let norm = super::normalize_args(&raw);
                let cli =
                    Cli::try_parse_from(&norm).map_err(|e| VardictError::Parse(e.to_string()))?;
                cli.to_config()
            };

        // 1. Explicit -r 1 and -r 2 clamp preset vcf_min_vd downward across all 7 presets
        //    (without resetting to None, which would fall back to v2/v3!).
        for (preset_str, exp_preset) in [
            ("wgs", WorkflowPreset::Wgs),
            ("somatic", WorkflowPreset::Somatic),
            ("wes", WorkflowPreset::Wes),
            ("amplicon", WorkflowPreset::Amplicon),
            ("ctdna", WorkflowPreset::Ctdna),
            ("hifi", WorkflowPreset::Hifi),
            ("ont", WorkflowPreset::Ont),
            ("ultima", WorkflowPreset::Ultima),
        ] {
            let r1 = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--preset",
                preset_str,
                "-r",
                "1",
                "targets.bed",
            ])
            .unwrap();
            assert_eq!(r1.preset, Some(exp_preset));
            assert_eq!(r1.min_reads, 1);
            assert_eq!(
                r1.vcf_min_vd,
                Some(VcfThreshold::new(1)),
                "--preset {preset_str} -r 1 must clamp vcf_min_vd to Some(1)"
            );

            let r2 = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--preset",
                preset_str,
                "-r",
                "2",
                "targets.bed",
            ])
            .unwrap();
            assert_eq!(r2.min_reads, 2);
            assert_eq!(
                r2.vcf_min_vd,
                Some(VcfThreshold::new(2)),
                "--preset {preset_str} -r 2 must clamp vcf_min_vd to Some(2)"
            );

            // 2. Explicit -q 10 clamps vcf_qmean downward across all 6 presets (including ont q12)
            let q10 = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--preset",
                preset_str,
                "-q",
                "10",
                "targets.bed",
            ])
            .unwrap();
            assert!((q10.base_qual - 10.0).abs() < f64::EPSILON);
            assert_eq!(
                q10.vcf_qmean,
                Some(VcfThreshold::new(10.0)),
                "--preset {preset_str} -q 10 must clamp vcf_qmean to Some(10.0)"
            );
        }

        // 3. Explicit -r / -q ABOVE preset VCF floor do NOT raise vcf_min_vd / vcf_qmean
        let ctdna_hi = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ctdna",
            "-r",
            "8",
            "-q",
            "30",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(ctdna_hi.min_reads, 8);
        assert_eq!(ctdna_hi.vcf_min_vd, Some(VcfThreshold::new(4)));
        assert!((ctdna_hi.base_qual - 30.0).abs() < f64::EPSILON);
        assert_eq!(ctdna_hi.vcf_qmean, Some(VcfThreshold::new(25.0)));

        // 4. Explicit --vcf-min-vd and --vcf-qmean ALWAYS take precedence over -r and -q
        let explicit_vcf = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ctdna",
            "-r",
            "1",
            "--vcf-min-vd",
            "6",
            "-q",
            "15",
            "--vcf-qmean",
            "28",
            "-f",
            "0.0005",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(explicit_vcf.min_reads, 1);
        assert_eq!(
            explicit_vcf.vcf_min_vd,
            Some(VcfThreshold::with_raw(6, "6".to_string()))
        );
        assert!((explicit_vcf.base_qual - 15.0).abs() < f64::EPSILON);
        assert_eq!(
            explicit_vcf.vcf_qmean,
            Some(VcfThreshold::with_raw(28.0, "28".to_string()))
        );
        assert_eq!(explicit_vcf.vcf_af, None);

        // 5. Non-preset default (--compat=vardictjava) preserves None vcf_min_vd / vcf_qmean
        let parity_rq = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-r",
            "1",
            "-q",
            "15",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(parity_rq.vcf_min_vd, None);
        assert_eq!(parity_rq.vcf_qmean, None);

        // 6. Invalid flags fail fast
        assert!(parse_res(&[
            "-G", "r.fa", "-b", "a.bam", "--preset", "ctdna", "-r", "-1", "t.bed"
        ])
        .is_err());
        assert!(parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ctdna",
            "--vcf-min-vd",
            "-1",
            "t.bed"
        ])
        .is_err());
        assert!(parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ctdna",
            "--vcf-qmean",
            "-5",
            "t.bed"
        ])
        .is_err());
        assert!(parse_res(&["-G", "r.fa", "-b", "a.bam", "-Z", "0.5", "t.bed"]).is_err());
    }

    /// Real-data provenance: exercises `Config::effective_max_mismatches` at real `HG002`
    /// `PacBio HiFi` (`14 kbp`) / `ONT-UL` (`62-107 kbp`) read lengths from `fixtures/v120/`.
    /// Verifies explicit `-m` CLI flags (`--preset hifi -m 150`, `--preset ont -m 500`) set
    /// `max_mismatches_explicit = true` and are enforced verbatim without length scaling.
    #[test]
    fn v120_fix_r1_explicit_max_mismatches_overrides_long_read_scaling() {
        let parse_cfg = |args: &[&str]| -> vardictrust_core::config::Config {
            let mut full = vec![
                "vardictrust",
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr20:1-100",
            ];
            full.extend_from_slice(args);
            let cli = Cli::try_parse_from(full).expect("parse CLI");
            cli.to_config().expect("to_config")
        };

        let hifi_default = parse_cfg(&["--preset", "hifi"]);
        assert!(!hifi_default.max_mismatches_explicit);
        assert_eq!(hifi_default.max_mismatches, 200);
        assert_eq!(hifi_default.effective_max_mismatches(100_000), 2_000);

        let hifi_explicit_150 = parse_cfg(&["--preset", "hifi", "-m", "150"]);
        assert!(hifi_explicit_150.max_mismatches_explicit);
        assert_eq!(hifi_explicit_150.max_mismatches, 150);
        assert_eq!(hifi_explicit_150.effective_max_mismatches(100_000), 150);

        let hifi_explicit_200 = parse_cfg(&["--preset", "hifi", "-m", "200"]);
        assert!(hifi_explicit_200.max_mismatches_explicit);
        assert_eq!(hifi_explicit_200.effective_max_mismatches(100_000), 200);

        let ont_default = parse_cfg(&["--preset", "ont"]);
        assert!(!ont_default.max_mismatches_explicit);
        assert_eq!(ont_default.max_mismatches, 500);
        assert_eq!(ont_default.effective_max_mismatches(100_000), 10_000);

        let ont_explicit_500 = parse_cfg(&["--preset", "ont", "-m", "500"]);
        assert!(ont_explicit_500.max_mismatches_explicit);
        assert_eq!(ont_explicit_500.max_mismatches, 500);
        assert_eq!(ont_explicit_500.effective_max_mismatches(100_000), 500);

        let ont_explicit_600 = parse_cfg(&["--preset", "ont", "-m", "600"]);
        assert!(ont_explicit_600.max_mismatches_explicit);
        assert_eq!(ont_explicit_600.effective_max_mismatches(100_000), 600);
    }

    #[test]
    fn v120_pr3_cli_hotspot_compat_pins_and_learned_ob_contract() {
        use std::path::PathBuf;
        use vardictrust_core::config::{
            CompatTarget, OrientationBiasConfig, WorkflowPreset, COMPAT_OFF, COMPAT_V1_1,
            COMPAT_V1_2, COMPAT_V1_3,
        };
        use vardictrust_core::hotspot::{HotspotConfig, HotspotSource};
        use vardictrust_core::types::VardictError;

        let parse_res =
            |raw_flags: &[&str]| -> Result<vardictrust_core::config::Config, VardictError> {
                let norm = normalize_args(&args(raw_flags));
                check_unsupported(&norm)?;
                let cli =
                    Cli::try_parse_from(&norm).map_err(|e| VardictError::Parse(e.to_string()))?;
                cli.to_config()
            };

        // 1. --compat=v1.1 / 1.1 and --compat=v1.2 / 1.2 (standalone + under --preset)
        for v11_tok in ["v1.1", "1.1", "V1.1"] {
            let cfg_v11 = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr17:1-100",
                "--compat",
                v11_tok,
            ])
            .unwrap();
            assert_eq!(cfg_v11.compat, COMPAT_V1_1);
            assert_eq!(cfg_v11.compat.target, CompatTarget::V1_1);
            assert!(!cfg_v11.compat.consensus_bam_compat);
            assert!(!cfg_v11.compat.continuous_pstd_qstd);
            assert!(!cfg_v11.compat.consensus_n_exempt_with_include_n);
            assert!(!cfg_v11.compat.complex_non_conflicting_ref_depth);
            assert!(!cfg_v11.compat.pileup_left_align_sort_and_seam);
            assert!(cfg_v11.compat.omit_nonsv_vcf_end);
        }
        for v12_tok in ["v1.2", "1.2", "V1.2"] {
            let cfg_v12 = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr17:1-100",
                "--compat",
                v12_tok,
            ])
            .unwrap();
            assert_eq!(cfg_v12.compat, COMPAT_V1_2);
            assert_eq!(cfg_v12.compat.target, CompatTarget::V1_2);
            assert!(cfg_v12.compat.consensus_bam_compat);
            assert!(cfg_v12.compat.continuous_pstd_qstd);
            assert!(cfg_v12.compat.sv_downstream_vcf_interop);
            assert!(cfg_v12.compat.consensus_n_exempt_with_include_n);
            assert!(cfg_v12.compat.complex_non_conflicting_ref_depth);
            assert!(cfg_v12.compat.pileup_left_align_sort_and_seam);
            assert!(!cfg_v12.compat.cigar_rescue_anchored_dual_sclip);
            assert!(!cfg_v12.compat.cigar_mnv_no_plus5_qcliff);
            assert!(!cfg_v12.compat.somatic_is_noise_indel_strong);
        }
        for v13_tok in ["v1.3", "1.3", "V1.3"] {
            let cfg_v13 = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr17:1-100",
                "--compat",
                v13_tok,
            ])
            .unwrap();
            assert_eq!(cfg_v13.compat, COMPAT_V1_3);
            assert_eq!(cfg_v13.compat.target, CompatTarget::V1_3);
            assert!(cfg_v13.compat.pileup_left_align_sort_and_seam);
            assert!(cfg_v13.compat.cigar_rescue_anchored_dual_sclip);
            assert!(cfg_v13.compat.cigar_mnv_no_plus5_qcliff);
            assert!(cfg_v13.compat.somatic_is_noise_indel_strong);
            assert!(cfg_v13.compat.paired_pstd_respects_vcf_filter);
            assert!(!cfg_v13.compat.adjust_mnp_sclip_min_span_support);
            assert!(!cfg_v13.compat.sv_filter_proper_pair_and_dovetail_dup);
            assert!(!cfg_v13.compat.sv_filter_weak_unpaired_split_inv);
        }
        let cfg_off = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr17:1-100",
            "--compat",
            "off",
        ])
        .unwrap();
        assert_eq!(cfg_off.compat, COMPAT_OFF);
        assert!(cfg_off.compat.adjust_mnp_sclip_min_span_support);
        assert!(cfg_off.compat.sv_filter_proper_pair_and_dovetail_dup);
        assert!(cfg_off.compat.sv_filter_weak_unpaired_split_inv);

        // --preset defaults to CompatTarget::Off, allows explicit v1.1|v1.2|v1.3|off, rejects vardictjava/--parity
        let preset_default =
            parse_res(&["-G", "r.fa", "-b", "a.bam", "--preset", "wes", "exome.bed"]).unwrap();
        assert_eq!(preset_default.preset, Some(WorkflowPreset::Wes));
        assert_eq!(preset_default.compat, COMPAT_OFF);
        assert_eq!(
            preset_default.orientation_bias,
            Some(OrientationBiasConfig::learned())
        );

        let preset_v11 = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wes",
            "--compat=v1.1",
            "exome.bed",
        ])
        .unwrap();
        assert_eq!(preset_v11.preset, Some(WorkflowPreset::Wes));
        assert_eq!(preset_v11.compat, COMPAT_V1_1);

        let preset_v12 = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ctdna",
            "--compat=v1.2",
            "cfdna.bed",
        ])
        .unwrap();
        assert_eq!(preset_v12.preset, Some(WorkflowPreset::Ctdna));
        assert_eq!(preset_v12.compat, COMPAT_V1_2);
        assert_eq!(
            preset_v12.orientation_bias,
            Some(OrientationBiasConfig::learned())
        );

        let preset_v13 = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "ctdna",
            "--compat=v1.3",
            "cfdna.bed",
        ])
        .unwrap();
        assert_eq!(preset_v13.preset, Some(WorkflowPreset::Ctdna));
        assert_eq!(preset_v13.compat, COMPAT_V1_3);

        // Conflicting --compat & --parity combinations return VardictError::Parse
        for (bad_flags, exp_sub) in [
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--compat=v1.1",
                    "--compat=v1.2",
                ][..],
                "Conflicting --compat targets: cannot combine 'v1.1' and 'v1.2'",
            ),
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--compat=off",
                    "--compat=v1.1",
                ][..],
                "Conflicting --compat targets: cannot combine 'v1.1' and 'off'",
            ),
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--compat=vardictjava",
                    "--compat=v1.2",
                ][..],
                "Conflicting --compat targets: cannot combine 'vardictjava' and 'v1.2'",
            ),
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--parity",
                    "--compat=v1.1",
                ][..],
                "Conflicting flags: --parity cannot be combined with --compat v1.1",
            ),
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--parity",
                    "--compat=v1.2",
                ][..],
                "Conflicting flags: --parity cannot be combined with --compat v1.2",
            ),
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--compat=v1.2",
                    "--compat=v1.3",
                ][..],
                "Conflicting --compat targets: cannot combine 'v1.2' and 'v1.3'",
            ),
            (
                &[
                    "-G",
                    "r.fa",
                    "-b",
                    "a.bam",
                    "-R",
                    "chr1:1-10",
                    "--parity",
                    "--compat=v1.3",
                ][..],
                "Conflicting flags: --parity cannot be combined with --compat v1.3",
            ),
        ] {
            let err = parse_res(bad_flags).expect_err("expected Parse conflict");
            assert!(matches!(err, VardictError::Parse(_)), "got {err:?}");
            assert!(
                err.to_string().contains(exp_sub),
                "expected '{exp_sub}' in '{err}'"
            );
        }

        // 2. --orientation-bias=learn[:MAX_FDR]|off|annotate|<PRIOR> (bare stays Fixed)
        let ob_learn = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--orientation-bias=learn",
        ])
        .unwrap();
        assert_eq!(
            ob_learn.orientation_bias,
            Some(OrientationBiasConfig::learned())
        );

        let ob_learn_fdr = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--orientation-bias=learn:0.02",
        ])
        .unwrap();
        assert_eq!(
            ob_learn_fdr.orientation_bias,
            Some(OrientationBiasConfig::learned_with_fdr(0.02))
        );

        let wes_ob_off = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wes",
            "--orientation-bias=off",
            "exome.bed",
        ])
        .unwrap();
        assert!(
            wes_ob_off.orientation_bias.is_none(),
            "--preset wes --orientation-bias=off must clear orientation_bias"
        );

        let wes_ob_bare = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wes",
            "--orientation-bias",
            "exome.bed",
        ])
        .unwrap();
        assert_eq!(
            wes_ob_bare.orientation_bias,
            Some(OrientationBiasConfig::default()),
            "bare --orientation-bias must stay Fixed 0.10:0.80:0.01 even under --preset wes"
        );

        assert!(parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--orientation-bias=learn:1.5",
        ])
        .is_err());

        // 3. --hotspot[=<FILE|builtin>[:MIN_AF:MIN_VD]] + first-wins + positional BED non-swallowing
        let hs_bare = parse_res(&["-G", "r.fa", "-b", "a.bam", "--hotspot", "targets.bed"])
            .expect("bare --hotspot before positional BED must not swallow BED");
        assert_eq!(hs_bare.hotspot, Some(HotspotConfig::builtin()));
        assert_eq!(hs_bare.bed.as_deref(), Some("targets.bed"));

        let hs_custom = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr17:1-100",
            "--hotspot=panel_hotspots.vcf.gz:0.001:2",
            "--hotspot=off",
        ])
        .unwrap();
        assert_eq!(
            hs_custom.hotspot,
            Some(HotspotConfig {
                source: HotspotSource::File(PathBuf::from("panel_hotspots.vcf.gz")),
                min_af: 0.001,
                min_vd_override: Some(2),
            })
        );

        let hs_off = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr17:1-100",
            "--hotspot=off",
            "--hotspot=builtin",
        ])
        .unwrap();
        assert!(hs_off.hotspot.is_none());

        let hs_solid_cli = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr17:1-100",
            "--hotspot=builtin-solid",
        ])
        .unwrap();
        assert_eq!(hs_solid_cli.hotspot, Some(HotspotConfig::builtin_solid()));

        let hs_heme_cli = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr17:1-100",
            "--hotspot=builtin-heme:0.001:2",
        ])
        .unwrap();
        assert_eq!(
            hs_heme_cli.hotspot,
            Some(HotspotConfig {
                source: HotspotSource::BuiltinHeme,
                min_af: 0.001,
                min_vd_override: Some(2),
            })
        );

        for bad_hs in [
            "--hotspot=builtin:bad:1",
            "--hotspot=builtin:0.0:1",
            "--hotspot=builtin:0.01:0",
            "--hotspot=builtin-solid:bad:1",
            "--hotspot=builtin-heme:0.01",
            "--hotspot=:0.001:1",
        ] {
            assert!(
                parse_res(&["-G", "r.fa", "-b", "a.bam", "-R", "chr17:1-100", bad_hs]).is_err(),
                "expected Err on {bad_hs}"
            );
        }

        // 4. Completions across Bash, Zsh, Fish include --hotspot file completion + v1.1/v1.2 + learn
        let mut bash_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Bash, &mut bash_buf).unwrap();
        let bash_txt = String::from_utf8(bash_buf).unwrap();
        assert!(bash_txt.contains("-G|--reference|-b|--bam|--output|--stats-json)"));
        assert!(!bash_txt.contains("--stats-json|--hotspot)"));
        assert!(bash_txt.contains("--hotspot)"));
        assert!(
            bash_txt.contains("vardictjava vardictjava-1.8.3 1.8.3 v1.1 1.1 v1.2 1.2 v1.3 1.3 off")
        );
        assert!(
            bash_txt.contains("--orientation-bias)")
                && bash_txt.contains("\"0.10:0.80:0.01 learn annotate off\"")
        );
        assert!(bash_txt.contains("--noise-model)") && bash_txt.contains("\"0.005 annotate off\""));

        // Behavioral Bash regression: require_equals flags (--orientation-bias, --noise-model,
        // --hotspot) must complete values on both split and unsplit `=` forms without hijacking
        // space-separated option/BED completion after bare flags.
        let bash_dir = tempfile::TempDir::new().expect("create bash completion tempdir");
        let script_path = bash_dir.path().join("vardictrust.bash");
        std::fs::write(&script_path, &bash_txt).expect("write vardictrust.bash");
        std::fs::write(bash_dir.path().join("targets.bed"), "chr1\t0\t10\n")
            .expect("write targets.bed");
        std::fs::write(bash_dir.path().join("panel_hotspots.vcf.gz"), "")
            .expect("write panel_hotspots.vcf.gz");

        let syntax_check = std::process::Command::new("bash")
            .args(["--norc", "--noprofile", "-n"])
            .arg(&script_path)
            .output()
            .expect("run bash -n");
        assert!(
            syntax_check.status.success(),
            "bash -n rejected completion script: {}",
            String::from_utf8_lossy(&syntax_check.stderr)
        );

        let run_bash_comp = |words: &[&str], cword: usize, comp_line: Option<&str>| {
            self::run_bash_comp(bash_dir.path(), &script_path, words, cword, comp_line)
        };

        // Bare flags + space preserve BED file and option flag completion
        for bare_flag in ["--orientation-bias", "--noise-model", "--hotspot"] {
            let files = run_bash_comp(
                &["vardictrust", bare_flag, ""],
                2,
                Some(&format!("vardictrust {bare_flag} ")),
            );
            assert_eq!(
                files,
                vec!["panel_hotspots.vcf.gz", "targets.bed", "vardictrust.bash"],
                "bare {bare_flag} + space must preserve BED/file completion"
            );
            let bed_only = run_bash_comp(
                &["vardictrust", bare_flag, "tar"],
                2,
                Some(&format!("vardictrust {bare_flag} tar")),
            );
            assert_eq!(
                bed_only,
                vec!["targets.bed"],
                "bare {bare_flag} tar must complete BED file"
            );
            let flags = run_bash_comp(
                &["vardictrust", bare_flag, "--hot"],
                2,
                Some(&format!("vardictrust {bare_flag} --hot")),
            );
            assert_eq!(
                flags,
                vec!["--hotspot"],
                "bare {bare_flag} --hot must complete CLI flags"
            );
        }

        // Split COMP_WORDBREAKS (`=` as separate token): cur="=" and prev="=" forms
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--orientation-bias", "="],
                2,
                Some("vardictrust --orientation-bias="),
            ),
            vec!["0.10:0.80:0.01", "annotate", "learn", "off"]
        );
        assert_eq!(
            run_bash_comp(&["vardictrust", "--orientation-bias", "=", ""], 3, None),
            vec!["0.10:0.80:0.01", "annotate", "learn", "off"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--orientation-bias", "=", "l"],
                3,
                Some("vardictrust --orientation-bias=l"),
            ),
            vec!["learn"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--noise-model", "="],
                2,
                Some("vardictrust --noise-model="),
            ),
            vec!["0.005", "annotate", "off"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--noise-model", "=", "a"],
                3,
                Some("vardictrust --noise-model=a"),
            ),
            vec!["annotate"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--hotspot", "="],
                2,
                Some("vardictrust --hotspot="),
            ),
            vec![
                "builtin",
                "builtin-heme",
                "builtin-solid",
                "off",
                "panel_hotspots.vcf.gz",
                "targets.bed",
                "vardictrust.bash",
            ]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--hotspot", "=", "b"],
                3,
                Some("vardictrust --hotspot=b"),
            ),
            vec!["builtin", "builtin-heme", "builtin-solid"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--hotspot", "=", "builtin-s"],
                3,
                Some("vardictrust --hotspot=builtin-s"),
            ),
            vec!["builtin-solid"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--hotspot=builtin-h"],
                1,
                Some("vardictrust --hotspot=builtin-h"),
            ),
            vec!["--hotspot=builtin-heme"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--hotspot=o"],
                1,
                Some("vardictrust --hotspot=o"),
            ),
            vec!["--hotspot=off"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--hotspot", "=", "panel"],
                3,
                Some("vardictrust --hotspot=panel"),
            ),
            vec!["panel_hotspots.vcf.gz"]
        );
        // Whitespace before or after `=` must not trigger equals-attached value completion
        assert!(
            run_bash_comp(
                &["vardictrust", "--orientation-bias", "="],
                2,
                Some("vardictrust --orientation-bias ="),
            )
            .is_empty(),
            "space before `=` must not suggest --orientation-bias values"
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--orientation-bias", "=", ""],
                3,
                Some("vardictrust --orientation-bias= "),
            ),
            vec!["panel_hotspots.vcf.gz", "targets.bed", "vardictrust.bash"],
            "space after `=` must fall back to file completion"
        );

        // Unsplit COMP_WORDBREAKS (cur="--flag=*") keeps `--flag=` prefix on COMPREPLY entries
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--orientation-bias="],
                1,
                Some("vardictrust --orientation-bias="),
            ),
            vec![
                "--orientation-bias=0.10:0.80:0.01",
                "--orientation-bias=annotate",
                "--orientation-bias=learn",
                "--orientation-bias=off",
            ]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--orientation-bias=l"],
                1,
                Some("vardictrust --orientation-bias=l"),
            ),
            vec!["--orientation-bias=learn"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--noise-model=o"],
                1,
                Some("vardictrust --noise-model=o"),
            ),
            vec!["--noise-model=off"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--hotspot=panel"],
                1,
                Some("vardictrust --hotspot=panel"),
            ),
            vec!["--hotspot=panel_hotspots.vcf.gz"]
        );
        // Standard flags work across space-separated, split `=`, and unsplit `=` forms
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--compat", "v1"],
                2,
                Some("vardictrust --compat v1"),
            ),
            vec!["v1.1", "v1.2", "v1.3"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--compat", "=", "v1"],
                3,
                Some("vardictrust --compat=v1"),
            ),
            vec!["v1.1", "v1.2", "v1.3"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--compat=v1"],
                1,
                Some("vardictrust --compat=v1"),
            ),
            vec!["--compat=v1.1", "--compat=v1.2", "--compat=v1.3"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--compat", "1."],
                2,
                Some("vardictrust --compat 1."),
            ),
            vec!["1.1", "1.2", "1.3", "1.8.3"]
        );
        // Single-dash mandatory scalar flags must not leak filenames
        for single_scalar in [
            "-adaptor",
            "-mfreq",
            "-nmfreq",
            "-insert-std",
            "-insert-size",
            "-ref-extension",
            "-crispr",
            "-trim",
        ] {
            assert!(
                run_bash_comp(
                    &["vardictrust", single_scalar, ""],
                    2,
                    Some(&format!("vardictrust {single_scalar} ")),
                )
                .is_empty(),
                "single-dash mandatory flag {single_scalar} must not leak filenames"
            );
        }
        // Unknown / scalar `=` flags must not leak filenames
        assert!(run_bash_comp(
            &["vardictrust", "--threads", "=", ""],
            3,
            Some("vardictrust --threads="),
        )
        .is_empty());
        assert!(run_bash_comp(
            &["vardictrust", "--orientation-bias", "=", "bogus"],
            3,
            Some("vardictrust --orientation-bias=bogus"),
        )
        .is_empty());

        let mut zsh_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Zsh, &mut zsh_buf).unwrap();
        let zsh_txt = String::from_utf8(zsh_buf).unwrap();
        assert!(
            zsh_txt.contains("--hotspot=-")
                && zsh_txt.contains("(builtin builtin-solid builtin-heme off)")
                && zsh_txt.contains(":_files")
        );
        assert!(zsh_txt
            .contains("(vardictjava vardictjava-1.8.3 1.8.3 v1.1 1.1 v1.2 1.2 v1.3 1.3 off)"));
        assert!(
            zsh_txt.contains(r"(0.10\:0.80\:0.01 learn annotate off)")
                && !zsh_txt.contains("(0.10:0.80:0.01")
        );

        let mut fish_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Fish, &mut fish_buf).unwrap();
        let fish_txt = String::from_utf8(fish_buf).unwrap();
        assert!(fish_txt.contains("-l hotspot -F -a 'builtin builtin-solid builtin-heme off'"));
        assert!(
            fish_txt.contains("vardictjava vardictjava-1.8.3 1.8.3 v1.1 1.1 v1.2 1.2 v1.3 1.3 off")
        );
        assert!(fish_txt.contains("0.10:0.80:0.01 learn annotate off"));
    }

    #[test]
    fn sv_mode_cli_and_completions_contract() {
        use vardictrust_core::config::SvMode;
        use vardictrust_core::types::VardictError;

        let parse_res =
            |raw_flags: &[&str]| -> Result<vardictrust_core::config::Config, VardictError> {
                let norm = normalize_args(&args(raw_flags));
                check_unsupported(&norm)?;
                let cli =
                    Cli::try_parse_from(&norm).map_err(|e| VardictError::Parse(e.to_string()))?;
                cli.to_config()
            };

        // 1. Default omitted -> SvMode::Legacy, no_sv=false
        let def = parse_res(&["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10"]).unwrap();
        assert_eq!(def.sv_mode, SvMode::Legacy);
        assert!(!def.no_sv);

        // 2. Single-dash -sv / -sv=full rejected by check_unsupported; -N -sv stays sample name
        for bad_single in ["-sv", "-sv=full", "-sv=off"] {
            let norm = normalize_args(&args(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                bad_single,
                "-R",
                "chr1:1-10",
            ]));
            let err = check_unsupported(&norm)
                .expect_err(&format!("{bad_single} must fail check_unsupported"));
            assert!(matches!(err, VardictError::Parse(_)), "got {err:?}");
            assert!(
                err.to_string().contains("did you mean '--sv'?"),
                "expected '--sv' suggestion in '{err}'"
            );
        }
        let sample_sv = parse_res(&["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", "-N", "-sv"])
            .expect("-N -sv must keep '-sv' as sample name");
        assert_eq!(sample_sv.sample, "-sv");
        assert_eq!(sample_sv.sv_mode, SvMode::Legacy);

        // 3. Bare --sv defaults to Full and does not swallow positional BED (nor -th/-z)
        let bare_bed = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--compat=off",
            "--sv",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(bare_bed.sv_mode, SvMode::Full);
        assert!(!bare_bed.no_sv);
        assert_eq!(bare_bed.bed.as_deref(), Some("targets.bed"));

        let th_sv_bed = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--compat=off",
            "-th",
            "--sv",
            "-z",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(th_sv_bed.sv_mode, SvMode::Full);
        assert!(th_sv_bed.zero_based);
        assert_eq!(th_sv_bed.bed.as_deref(), Some("targets.bed"));

        // 4. Case-insensitive values + first-wins + all-validated
        for (raw, expected) in [
            ("--sv=local", SvMode::Local),
            ("--sv=LOCAL", SvMode::Local),
            ("--sv=graph", SvMode::Graph),
            ("--sv=Graph", SvMode::Graph),
            ("--sv=full", SvMode::Full),
            ("--sv=FULL", SvMode::Full),
            ("--sv=off", SvMode::Off),
            ("--sv=OFF", SvMode::Off),
        ] {
            let cfg = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                raw,
            ])
            .unwrap_or_else(|e| panic!("{raw} failed: {e}"));
            assert_eq!(cfg.sv_mode, expected, "raw={raw}");
            assert_eq!(cfg.no_sv, expected == SvMode::Off, "raw={raw}");
        }

        let first_wins = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--compat=off",
            "--sv=local",
            "--sv=graph",
        ])
        .unwrap();
        assert_eq!(first_wins.sv_mode, SvMode::Local);

        for bad in ["--sv=legacy", "--sv=bogus", "--sv="] {
            let err = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                bad,
            ])
            .expect_err(&format!("{bad} must fail"));
            assert!(matches!(err, VardictError::Parse(_)), "got {err:?}");
        }
        assert!(parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--compat=off",
            "--sv=local",
            "--sv=bogus",
        ])
        .is_err());

        // 5. --sv=off works under default parity mode and with explicit --nosv / -U
        for off_flags in [
            &["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", "--sv=off"][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--sv=off",
                "--nosv",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--sv=off",
                "-U",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "-nosv",
                "--sv=off",
            ][..],
        ] {
            let cfg = parse_res(off_flags).unwrap_or_else(|e| panic!("{off_flags:?} failed: {e}"));
            assert_eq!(cfg.sv_mode, SvMode::Off);
            assert!(cfg.no_sv);
        }

        // 6. Active --sv modes + --nosv / -U must error with VardictError::Unsupported
        for conflict in [
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=local",
                "--nosv",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=local",
                "-U",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=graph",
                "-U",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=full",
                "--nosv",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv",
                "-U",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--sv=local",
                "--nosv",
            ][..],
        ] {
            let err = parse_res(conflict).expect_err(&format!("{conflict:?} must fail"));
            assert!(matches!(err, VardictError::Unsupported(_)), "got {err:?}");
            assert!(err.to_string().contains("--nosv"), "unexpected msg: {err}");
        }

        // 7. Compat, preset, pileup/splice, amplicon, and emit-intermediate guards
        for no_off in [
            &["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", "--sv=local"][..],
            &["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", "--sv=graph"][..],
            &["-G", "r.fa", "-b", "a.bam", "-R", "chr1:1-10", "--sv"][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=v1.3",
                "--sv=full",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--preset",
                "wgs",
                "--compat=v1.2",
                "--sv=local",
            ][..],
        ] {
            let err = parse_res(no_off).expect_err(&format!("{no_off:?} must fail"));
            assert!(matches!(err, VardictError::Unsupported(_)), "got {err:?}");
            assert!(
                err.to_string().contains(
                    "--sv=local|graph|full requires --compat=off (or a --preset that enables --compat=off)"
                ),
                "unexpected msg: {err}"
            );
        }

        let preset_wgs_sv = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "wgs",
            "--sv",
            "targets.bed",
        ])
        .unwrap();
        assert_eq!(preset_wgs_sv.sv_mode, SvMode::Full);

        let preset_amp_local = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--preset",
            "amplicon",
            "--sv=local",
            "panel.bed",
        ])
        .unwrap();
        assert_eq!(preset_amp_local.sv_mode, SvMode::Local);

        for unsupported_combo in [
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--preset",
                "amplicon",
                "--sv=graph",
                "panel.bed",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "--preset",
                "amplicon",
                "--sv",
                "panel.bed",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=graph",
                "--emit-intermediate",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=full",
                "--emit-intermediate",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=local",
                "-p",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=local",
                "-p",
                "--pileup-sort",
                "--emit-intermediate",
            ][..],
            &[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv=local",
                "-i",
            ][..],
        ] {
            let err = parse_res(unsupported_combo)
                .expect_err(&format!("{unsupported_combo:?} must fail"));
            assert!(
                matches!(err, VardictError::Unsupported(_)),
                "combo={unsupported_combo:?} got {err:?}"
            );
        }

        let local_inter = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "-R",
            "chr1:1-10",
            "--compat=off",
            "--sv=local",
            "--emit-intermediate",
        ])
        .unwrap();
        assert_eq!(local_inter.sv_mode, SvMode::Local);
        assert!(local_inter.emit_intermediate);

        // 8. Bash, Zsh, Fish completions for --sv (require_equals parity with --orientation-bias)
        let mut bash_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Bash, &mut bash_buf).unwrap();
        let bash_txt = String::from_utf8(bash_buf).unwrap();
        assert!(bash_txt.contains("--sv)") && bash_txt.contains("\"local graph full off\""));

        let bash_dir = tempfile::TempDir::new().expect("create bash completion tempdir");
        let script_path = bash_dir.path().join("vardictrust.bash");
        std::fs::write(&script_path, &bash_txt).expect("write vardictrust.bash");
        std::fs::write(bash_dir.path().join("targets.bed"), "chr1\t0\t10\n")
            .expect("write targets.bed");

        let run_bash_comp = |words: &[&str], cword: usize, comp_line: Option<&str>| {
            self::run_bash_comp(bash_dir.path(), &script_path, words, cword, comp_line)
        };

        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--sv", "tar"],
                2,
                Some("vardictrust --sv tar")
            ),
            vec!["targets.bed"],
            "bare --sv + space must preserve BED/file completion"
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--sv", "--com"],
                2,
                Some("vardictrust --sv --com")
            ),
            vec!["--compat", "--completions"],
            "bare --sv + space must preserve flag completion"
        );
        assert_eq!(
            run_bash_comp(&["vardictrust", "--sv", "="], 2, Some("vardictrust --sv=")),
            vec!["full", "graph", "local", "off"]
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--sv", "=", "l"],
                3,
                Some("vardictrust --sv=l")
            ),
            vec!["local"]
        );
        assert_eq!(
            run_bash_comp(&["vardictrust", "--sv="], 1, Some("vardictrust --sv=")),
            vec!["--sv=full", "--sv=graph", "--sv=local", "--sv=off"]
        );
        assert_eq!(
            run_bash_comp(&["vardictrust", "--sv=g"], 1, Some("vardictrust --sv=g")),
            vec!["--sv=graph"]
        );
        assert!(
            run_bash_comp(&["vardictrust", "--sv", "="], 2, Some("vardictrust --sv =")).is_empty(),
            "space before '=' must not suggest --sv values"
        );
        assert_eq!(
            run_bash_comp(
                &["vardictrust", "--sv", "=", ""],
                3,
                Some("vardictrust --sv= ")
            ),
            vec!["targets.bed", "vardictrust.bash"],
            "space after '=' must fall back to file completion"
        );
        assert!(run_bash_comp(
            &["vardictrust", "--sv", "=", "bogus"],
            3,
            Some("vardictrust --sv=bogus")
        )
        .is_empty());

        let mut zsh_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Zsh, &mut zsh_buf).unwrap();
        let zsh_txt = String::from_utf8(zsh_buf).unwrap();
        assert!(
            zsh_txt.contains("--sv=-[")
                && zsh_txt.contains("::local|graph|full|off:(local graph full off)"),
            "zsh completions missing --sv require_equals spec"
        );

        let mut fish_buf = Vec::new();
        completions_man::write_completions(CompletionShell::Fish, &mut fish_buf).unwrap();
        let fish_txt = String::from_utf8(fish_buf).unwrap();
        assert!(
            fish_txt.contains("-l sv -f -a 'local graph full off'"),
            "fish completions missing --sv spec"
        );
    }

    #[test]
    fn sv_mode_rejects_space_separated_mode_token() {
        use vardictrust_core::config::SvMode;
        use vardictrust_core::types::VardictError;

        let parse_res =
            |raw_flags: &[&str]| -> Result<vardictrust_core::config::Config, VardictError> {
                let norm = normalize_args(&args(raw_flags));
                check_unsupported(&norm)?;
                let cli =
                    Cli::try_parse_from(&norm).map_err(|e| VardictError::Parse(e.to_string()))?;
                cli.to_config()
            };

        for mode_tok in ["off", "OFF", "local", "Local", "graph", "GRAPH", "full"] {
            let err = parse_res(&[
                "-G",
                "r.fa",
                "-b",
                "a.bam",
                "-R",
                "chr1:1-10",
                "--compat=off",
                "--sv",
                mode_tok,
            ])
            .expect_err(&format!("'--sv {mode_tok}' must fail"));
            assert!(
                matches!(err, VardictError::Parse(_)),
                "mode_tok={mode_tok}: expected VardictError::Parse, got {err:?}"
            );
            let expected = format!(
                "--sv requires '=' when specifying a mode; did you mean '--sv={mode_tok}'?"
            );
            assert!(
                err.to_string().contains(&expected),
                "mode_tok={mode_tok}: expected '{expected}', got '{err}'"
            );
        }

        // Disambiguated file path (`./off`) and `--` separator keep working as BED positionals
        // with bare `--sv` selecting SvMode::Full.
        let dot_slash_off =
            parse_res(&["-G", "r.fa", "-b", "a.bam", "--compat=off", "--sv", "./off"])
                .expect("--sv ./off must succeed with ./off as BED");
        assert_eq!(dot_slash_off.sv_mode, SvMode::Full);
        assert_eq!(dot_slash_off.bed.as_deref(), Some("./off"));

        let dash_dash_off = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--compat=off",
            "--sv",
            "--",
            "off",
        ])
        .expect("--sv -- off must succeed with off as BED after --");
        assert_eq!(dash_dash_off.sv_mode, SvMode::Full);
        assert_eq!(dash_dash_off.bed.as_deref(), Some("off"));

        // Explicit --sv=local followed by a BED named "off" must remain valid.
        let eq_then_off = parse_res(&[
            "-G",
            "r.fa",
            "-b",
            "a.bam",
            "--compat=off",
            "--sv=local",
            "off",
        ])
        .expect("--sv=local off must accept off as BED");
        assert_eq!(eq_then_off.sv_mode, SvMode::Local);
        assert_eq!(eq_then_off.bed.as_deref(), Some("off"));

        // Mandatory-value option taking "--sv" as its value must not trigger the guard.
        let sample_dash_sv = parse_res(&["-G", "r.fa", "-b", "a.bam", "-N", "--sv", "off"])
            .expect("-N --sv off must treat --sv as sample name and off as BED");
        assert_eq!(sample_dash_sv.sample, "--sv");
        assert_eq!(sample_dash_sv.sv_mode, SvMode::Legacy);
        assert_eq!(sample_dash_sv.bed.as_deref(), Some("off"));
    }
}
