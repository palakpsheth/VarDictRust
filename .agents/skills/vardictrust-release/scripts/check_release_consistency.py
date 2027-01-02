#!/usr/bin/env python3
"""VarDictRust Release Consistency & Evidence Validator (stdlib-only).

Verifies that all version-bearing files, workspace test counts (1333 total:
1024 core lib + 110 corpus_parity + 101 engine_behavior + 2 amplicon_stream_mem
+ 3 cram_stack + 6 audit integration + 43 CLI bin + 44 CLI integration binary
tests), engine fingerprints (FP & PERF_FP), and 16 benchmarks/evidence/*.json
SHA-256 manifests are synchronized for a target release version and phase.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

VALID_PHASES = ("pre-tag", "post-tag", "post-bioconda", "post-nfcore")
SEMVER_RE = r"\d+\.\d+\.\d+(?:-[0-9A-Za-z.-]+)?"


def _parse_semver_core(ver: str) -> tuple[int, int, int] | None:
    m = re.fullmatch(r"(\d+)\.(\d+)\.(\d+)(?:-[0-9A-Za-z.-]+)?", ver.strip())
    if not m:
        return None
    return (int(m.group(1)), int(m.group(2)), int(m.group(3)))


EXPECTED_TEST_COUNTS = {
    "total_workspace": 1333,
    "core_lib": 1024,
    "corpus_parity": 110,
    "engine_behavior": 101,
    "amplicon_stream_mem": 2,
    "cram_stack": 3,
    "cli_bin": 43,
    "cli_integration": 44,
    "audit_integration": 6,
    "harness_self_tests": 43,
    "harness_self_tests_sh": 26,
    "harness_self_tests_py": 17,
}

# Every documentation surface that quotes the harness self-test counts.
# EXPECTED_TEST_COUNTS is the single source of truth: templates use
# {total}/{sh}/{py} (each at most once) and are rendered by
# harness/sync_evidence_docs.py, which rewrites stale docs in place.
TEST_COUNT_SURFACES: tuple[tuple[str, str], ...] = (
    (
        "docs/testing/test-matrix-and-ci-audit.md",
        "{total} harness diagnostic self-tests ({sh} shell tests and {py} Python test suites)",
    ),
    ("CONTRIBUTING.md", "all {total} diagnostic test scripts"),
    ("CONTRIBUTING.md", "all {total} diagnostic self-tests"),
    (
        "harness/README.md",
        "all {total} diagnostic test scripts ({sh} shell tests and {py} Python test suites in",
    ),
    (
        "harness/README.md",
        "({total} test scripts: {sh} shell tests and {py} Python unit test suites",
    ),
    ("harness/README.md", "All {total} diagnostic test scripts pass 100% green."),
    (
        "harness/run_self_tests.sh",
        "all {total} harness diagnostic scripts ({sh} shell tests",
    ),
    ("harness/run_self_tests.sh", "and {py} python test suites in harness/tests/)"),
    ("harness/run_self_tests.sh", "Exits 0 only if all {total} tests pass"),
    ("docs/testing/test-matrix-and-ci-audit.md", "**{total} diagnostic self-tests**"),
    (
        "docs/testing/test-matrix-and-ci-audit.md",
        "Level 6: Diagnostic Self-Tests ({total} Tests)",
    ),
    (
        "docs/testing/test-matrix-and-ci-audit.md",
        "{total} scripts | Automated Diagnostics Runner",
    ),
    (
        "docs/testing/test-matrix-and-ci-audit.md",
        "Exit code 0 across all {total} tests",
    ),
    (
        "docs/testing/test-matrix-and-ci-audit.md",
        "**{total} specialized scripts** ({sh} shell tests and {py} Python unit test suites)",
    ),
    (
        "docs/testing/test-matrix-and-ci-audit.md",
        "ALL {total} HARNESS DIAGNOSTIC TESTS PASSED SUCCESSFULLY",
    ),
    (".agents/skills/vardictrust-pr/SKILL.md", "Run all {total} harness self-tests"),
    (
        ".agents/skills/vardictrust-release/references/version-surface-map.md",
        "`{total}` diagnostic test scripts",
    ),
)


def _record_file_error(errors: list[str], rel_path: str, kind: str) -> None:
    message = f"{kind} FILE: {rel_path}"
    if message not in errors:
        errors.append(message)


def read_text(repo_root: Path, rel_path: str, errors: list[str]) -> str:
    path = repo_root / rel_path
    if not path.is_file():
        _record_file_error(errors, rel_path, "MISSING")
        return ""
    content = path.read_text(encoding="utf-8")
    if not content.strip():
        # An existing but empty/whitespace-only file (e.g. a truncated README) must fail the gate,
        # not silently skip every regex check; dedupe because some files are read more than once.
        _record_file_error(errors, rel_path, "EMPTY")
    return content


def require_regex(
    repo_root: Path,
    rel_path: str,
    pattern: str,
    description: str,
    errors: list[str],
    flags: int = re.MULTILINE,
) -> None:
    content = read_text(repo_root, rel_path, errors)
    if not content:
        return
    if not re.search(pattern, content, flags):
        errors.append(
            f"{rel_path}: failed check [{description}] (pattern: {pattern!r})"
        )


def forbid_regex(
    repo_root: Path,
    rel_path: str,
    pattern: str,
    description: str,
    errors: list[str],
    flags: int = re.MULTILINE,
) -> None:
    content = read_text(repo_root, rel_path, errors)
    if not content:
        return
    match = re.search(pattern, content, flags)
    if match:
        errors.append(
            f"{rel_path}: found forbidden pattern [{description}]: {match.group(0)!r}"
        )


def test_count_values() -> dict[str, int]:
    """Render values for TEST_COUNT_SURFACES from the authoritative counts."""
    return {
        "total": EXPECTED_TEST_COUNTS["harness_self_tests"],
        "sh": EXPECTED_TEST_COUNTS["harness_self_tests_sh"],
        "py": EXPECTED_TEST_COUNTS["harness_self_tests_py"],
    }


def test_count_pattern(template: str) -> re.Pattern[str]:
    """Compile a {total}/{sh}/{py} surface template into a capturing regex."""
    parts = re.split(r"(\{total\}|\{sh\}|\{py\})", template)
    rendered = []
    for part in parts:
        if part in ("{total}", "{sh}", "{py}"):
            rendered.append(rf"(?P<{part[1:-1]}>\d+)")
        else:
            rendered.append(re.escape(part))
    return re.compile("".join(rendered))


def check_test_counts(repo_root: Path, errors: list[str]) -> None:
    """Require every TEST_COUNT_SURFACES occurrence to match EXPECTED_TEST_COUNTS exactly."""
    values = test_count_values()
    for rel_path, template in TEST_COUNT_SURFACES:
        content = read_text(repo_root, rel_path, errors)
        if not content:
            continue
        expected = template.format(**values)
        matches = list(test_count_pattern(template).finditer(content))
        if not matches:
            errors.append(
                f"{rel_path}: missing harness self-test count surface {expected!r}; "
                "re-sync with `python3 harness/sync_evidence_docs.py`"
            )
            continue
        for match in matches:
            if match.group(0) != expected:
                errors.append(
                    f"{rel_path}: found {match.group(0)!r}, expected {expected!r}; "
                    "re-sync with `python3 harness/sync_evidence_docs.py`"
                )


_ZENSICAL_TOML_TOKEN_RE = re.compile(
    r"""
    (?P<ws>[ \t\r\n]+)
    | (?P<comment>\#[^\n]*)
    | (?P<ml_basic>\"\"\"[\s\S]*?\"\"\")
    | (?P<ml_lit>'''[\s\S]*?''')
    | (?P<basic>\"(?:\\.|[^\"\\\n])*\")
    | (?P<lit>'[^'\n]*')
    | (?P<lbrack>\[)
    | (?P<rbrack>\])
    | (?P<lbrace>\{)
    | (?P<rbrace>\})
    | (?P<eq>=)
    | (?P<comma>,)
    | (?P<dot>\.)
    | (?P<bare>[A-Za-z0-9_-]+)
    """,
    re.VERBOSE,
)


def _unescape_toml_basic_str(raw_inner: str) -> str:
    escapes = {
        "n": "\n",
        "r": "\r",
        "t": "\t",
        "b": "\b",
        "f": "\f",
        '"': '"',
        "\\": "\\",
    }
    out: list[str] = []
    i = 0
    n = len(raw_inner)
    while i < n:
        ch = raw_inner[i]
        if ch == "\\" and i + 1 < n:
            nxt = raw_inner[i + 1]
            if nxt in escapes:
                out.append(escapes[nxt])
                i += 2
                continue
            if nxt == "u" and i + 5 < n:
                out.append(chr(int(raw_inner[i + 2 : i + 6], 16)))
                i += 6
                continue
            if nxt == "U" and i + 9 < n:
                out.append(chr(int(raw_inner[i + 2 : i + 10], 16)))
                i += 10
                continue
        out.append(ch)
        i += 1
    return "".join(out)


def parse_zensical_nav_entries(toml_text: str) -> list[tuple[str, str]]:
    """Extract (title, md_rel_path) leaf entries from [project] nav = [...] in zensical.toml (stdlib-only)."""
    tokens: list[tuple[str, str]] = []
    pos = 0
    n = len(toml_text)
    while pos < n:
        m = _ZENSICAL_TOML_TOKEN_RE.match(toml_text, pos)
        if not m:
            return []
        kind = m.lastgroup or ""
        val = m.group(kind)
        pos = m.end()
        if kind not in ("ws", "comment"):
            tokens.append((kind, val))

    idx = 0
    total = len(tokens)
    current_section: tuple[str, ...] = ()

    def peek() -> tuple[str | None, str | None]:
        return tokens[idx] if idx < total else (None, None)

    def advance() -> tuple[str, str]:
        nonlocal idx
        tok = tokens[idx]
        idx += 1
        return tok

    def parse_key_seg() -> str:
        k, v = advance()
        if k == "bare":
            return v
        if k == "basic":
            return _unescape_toml_basic_str(v[1:-1])
        if k == "lit":
            return v[1:-1]
        raise ValueError(f"Expected key segment, got {k}:{v!r}")

    def parse_dotted() -> tuple[str, ...]:
        parts = [parse_key_seg()]
        while peek()[0] == "dot":
            advance()
            parts.append(parse_key_seg())
        return tuple(parts)

    def parse_val() -> object:
        k, v = peek()
        if k == "ml_basic":
            advance()
            assert v is not None
            inner = v[3:-3]
            if inner.startswith("\r\n"):
                inner = inner[2:]
            elif inner.startswith("\n"):
                inner = inner[1:]
            return _unescape_toml_basic_str(inner)
        if k == "ml_lit":
            advance()
            assert v is not None
            inner = v[3:-3]
            if inner.startswith("\r\n"):
                inner = inner[2:]
            elif inner.startswith("\n"):
                inner = inner[1:]
            return inner
        if k == "basic":
            advance()
            assert v is not None
            return _unescape_toml_basic_str(v[1:-1])
        if k == "lit":
            advance()
            assert v is not None
            return v[1:-1]
        if k == "bare":
            advance()
            return v
        if k == "lbrack":
            advance()
            arr: list[object] = []
            while peek()[0] not in ("rbrack", None):
                arr.append(parse_val())
                if peek()[0] == "comma":
                    advance()
            if peek()[0] == "rbrack":
                advance()
            return arr
        if k == "lbrace":
            advance()
            tbl: dict[str, object] = {}
            while peek()[0] not in ("rbrace", None):
                kp = parse_dotted()
                if peek()[0] == "eq":
                    advance()
                val_obj = parse_val()
                if len(kp) == 1:
                    tbl[kp[0]] = val_obj
                if peek()[0] == "comma":
                    advance()
            if peek()[0] == "rbrace":
                advance()
            return tbl
        advance()
        return None

    def collect_leaves(nav_obj: object, out_entries: list[tuple[str, str]]) -> None:
        if isinstance(nav_obj, list):
            for item in nav_obj:
                if isinstance(item, str):
                    out_entries.append(("", item.strip()))
                elif isinstance(item, dict):
                    for title, child in item.items():
                        if isinstance(child, str):
                            out_entries.append((title, child.strip()))
                        elif isinstance(child, list):
                            collect_leaves(child, out_entries)

    try:
        while idx < total:
            if peek()[0] == "lbrack":
                advance()
                is_aot = peek()[0] == "lbrack"
                if is_aot:
                    advance()
                sec_parts = parse_dotted()
                if peek()[0] == "rbrack":
                    advance()
                if is_aot and peek()[0] == "rbrack":
                    advance()
                current_section = sec_parts
            else:
                k_parts = parse_dotted()
                if peek()[0] == "eq":
                    advance()
                val_parsed = parse_val()
                if current_section == ("project",) and k_parts == ("nav",):
                    entries: list[tuple[str, str]] = []
                    collect_leaves(val_parsed, entries)
                    return entries
                if current_section == () and k_parts == ("project", "nav"):
                    entries = []
                    collect_leaves(val_parsed, entries)
                    return entries
    except (ValueError, IndexError):
        return []
    return []


EXPECTED_CLI_HEADINGS = (
    "1. Core Inputs & Outputs",
    "2. VCF Post-Filtering (var2vcf)",
    "3. Coordinate & BED Column Mapping",
    "4. Variant Calling & Quality Thresholds",
    "5. Modality Flags: Somatic & Amplicon",
    "6. Structural Variants & Complex Indels",
    "7. Performance & Concurrency",
)
EXPECTED_CLI_FLAG_COUNT = 102
EXPECTED_COMPAT_SWITCH_COUNT = 68


def check_cli_and_migration_surfaces(repo_root: Path, errors: list[str]) -> None:
    n_flags = EXPECTED_CLI_FLAG_COUNT
    n_groups = len(EXPECTED_CLI_HEADINGS)
    n_switches = EXPECTED_COMPAT_SWITCH_COUNT

    require_regex(
        repo_root,
        "docs/cli-reference.md",
        rf"`{n_flags}` CLI flags across {n_groups} functional groups",
        f"docs/cli-reference.md cites {n_flags} CLI flags across {n_groups} functional groups",
        errors,
    )
    forbid_regex(
        repo_root,
        "docs/cli-reference.md",
        r"`(?:87|88|89|90|91|92|93|94|95|96|97|98)` CLI flags|\b(?:87|88|89|90|91|92|93|94|95|96|97|98) CLI flags|\b(?:87|88|89|90|91|92|93|94|95|96|97|98)-flag|6 functional groups",
        "docs/cli-reference.md stale 87–98 CLI flags or 6 functional groups",
        errors,
    )

    cli_doc_text = read_text(repo_root, "docs/cli-reference.md", errors)
    if cli_doc_text:
        sec_m = re.search(
            r"^## CLI Parameter Reference\n(.*?)(?=^## |\Z)",
            cli_doc_text,
            re.MULTILINE | re.DOTALL,
        )
        if not sec_m:
            errors.append(
                "docs/cli-reference.md: missing '## CLI Parameter Reference' section"
            )
        else:
            cli_sec = sec_m.group(1)
            found_headings = re.findall(r"^### (\d+\. [^\n]+)$", cli_sec, re.MULTILINE)
            if tuple(found_headings) != EXPECTED_CLI_HEADINGS:
                errors.append(
                    f"docs/cli-reference.md: CLI Parameter Reference headings {found_headings} != {list(EXPECTED_CLI_HEADINGS)}"
                )
            data_rows = [
                ln
                for ln in cli_sec.splitlines()
                if ln.startswith("| ")
                and not ln.startswith("| Short | Long |")
                and not ln.startswith("| :---")
            ]
            if len(data_rows) != n_flags:
                errors.append(
                    f"docs/cli-reference.md: CLI Parameter Reference tables contain {len(data_rows)} flag rows, expected {n_flags}"
                )
            cli_doc_specs: list[tuple[tuple[str, ...], tuple[str, ...], bool]] = []
            for row in data_rows:
                cells = [c.strip() for c in re.split(r"(?<!\\)\|", row)[1:-1]]
                if len(cells) < 2:
                    continue
                short_cell, long_cell = cells[0], cells[1]
                is_pos = short_cell == "positional"
                shorts = tuple(re.findall(r"`(-[^`]+)`", short_cell))
                longs = tuple(re.findall(r"`(--[^`]+)`", long_cell))
                cli_doc_specs.append((shorts, longs, is_pos))
            if len(set(cli_doc_specs)) != len(cli_doc_specs):
                errors.append(
                    "docs/cli-reference.md: duplicate CLI flag row signature detected in CLI Parameter Reference"
                )

            cli_rs = read_text(repo_root, "crates/vardictrust/src/cli.rs", errors)
            if cli_rs:
                struct_m = re.search(r"pub struct Cli \{(.*?)\n\}", cli_rs, re.DOTALL)
                if not struct_m:
                    errors.append(
                        "crates/vardictrust/src/cli.rs: could not locate 'pub struct Cli'"
                    )
                else:
                    cli_body = re.sub(
                        r"^\s*//[^\n]*$", "", struct_m.group(1), flags=re.MULTILINE
                    )
                    field_matches = re.findall(
                        r"^(?:\s*(#\[arg\((?:[^\[\]]|\[[^\]]*\])*?\)\])\s*\n)?\s{4}(?:pub\s+)?([A-Za-z0-9_]+)\s*:",
                        cli_body,
                        re.MULTILINE | re.DOTALL,
                    )
                    cli_specs: list[tuple[tuple[str, ...], tuple[str, ...], bool]] = []
                    for attr, field_name in field_matches:
                        shorts_list = [
                            f"-{sm.group(1)}"
                            for sm in re.finditer(
                                r"\b(?:short|visible_short_alias|short_alias)\s*=\s*'([^'])'",
                                attr,
                            )
                        ]
                        longs_list = [
                            f"--{lm.group(1)}"
                            for lm in re.finditer(
                                r'\b(?:long|visible_alias)\s*=\s*"([^"]+)"',
                                attr,
                            )
                        ]
                        if field_name == "unique_mode_second_in_pair_enabled":
                            shorts_list.append("-UN")
                        if field_name == "amplicon_single_primer":
                            shorts_list.append("-sp")
                        is_pos = not shorts_list and not longs_list
                        cli_specs.append(
                            (tuple(shorts_list), tuple(longs_list), is_pos)
                        )
                    if len(cli_specs) != n_flags:
                        errors.append(
                            f"crates/vardictrust/src/cli.rs: parsed {len(cli_specs)} Cli fields, expected {n_flags}"
                        )
                    missing_in_doc = sorted(set(cli_specs) - set(cli_doc_specs))
                    extra_in_doc = sorted(set(cli_doc_specs) - set(cli_specs))
                    if missing_in_doc or extra_in_doc:
                        errors.append(
                            f"docs/cli-reference.md vs cli.rs 1:1 CLI flag mismatch: missing_in_doc={missing_in_doc}, extra_in_doc={extra_in_doc}"
                        )

    roadmap_text = read_text(repo_root, "ROADMAP.md", errors)
    if roadmap_text:
        matches = re.findall(
            rf"`{n_flags}`-flag CLI surface across `{n_groups}` functional groups",
            roadmap_text,
        )
        if len(matches) < 2:
            errors.append(
                f"ROADMAP.md: expected >= 2 occurrences of '`{n_flags}`-flag CLI surface across `{n_groups}` functional groups', found {len(matches)}"
            )
    forbid_regex(
        repo_root,
        "ROADMAP.md",
        r"`(?:87|88|89|90|91|92|93|94|95|96|97|98)`-flag CLI surface|`(?:87|88|89|90|91|92|93|94|95|96|97|98)` total CLI flags|`(?:87|88|89|90|91|92|93|94|95|96|97|98)` CLI flags|\b(?:87|88|89|90|91|92|93|94|95|96|97|98) CLI flags|\b(?:87|88|89|90|91|92|93|94|95|96|97|98)-flag|6 functional groups",
        "ROADMAP.md stale 87–98-flag CLI surface or 6 functional groups",
        errors,
    )

    forbid_regex(
        repo_root,
        "CHANGELOG.md",
        r"`87` total CLI flags across 6 functional groups",
        "CHANGELOG.md stale 87 total CLI flags across 6 functional groups",
        errors,
    )

    for bioconda_rel in (
        "CHANGELOG.md",
        "ROADMAP.md",
        "UPSTREAM.toml",
        "harness/verify_wave4_public_data.sh",
    ):
        forbid_regex(
            repo_root,
            bioconda_rel,
            r"bioconda-recipes(?:#|/pull/)71636\b",
            f"{bioconda_rel} stale bioconda-recipes#71636 provenance (expected #71875)",
            errors,
        )

    require_regex(
        repo_root,
        "docs/ecosystem-survey.md",
        rf"Explicit {n_flags}-flag Diátaxis reference categorized into {n_groups} functional groups",
        f"docs/ecosystem-survey.md §5 cites {n_flags}-flag reference across {n_groups} functional groups",
        errors,
    )
    require_regex(
        repo_root,
        "docs/ecosystem-survey.md",
        rf"`{n_flags}` CLI flags across `{n_groups}` functional groups",
        f"docs/ecosystem-survey.md §8.4 cites {n_flags} CLI flags across {n_groups} functional groups",
        errors,
    )
    forbid_regex(
        repo_root,
        "docs/ecosystem-survey.md",
        r"\b(?:87|88|89|90|91|92|93|94|95|96|97|98)-flag|`(?:87|88|89|90|91|92|93|94|95|96|97|98)` CLI flags|\b(?:87|88|89|90|91|92|93|94|95|96|97|98) CLI flags|6 functional groups",
        "docs/ecosystem-survey.md stale 87–98-flag or 6 functional groups",
        errors,
    )

    require_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        rf"across the {n_flags}-flag CLI surface \({n_groups} functional groups",
        f"test-matrix-and-ci-audit.md cites {n_flags}-flag CLI surface ({n_groups} functional groups)",
        errors,
    )
    forbid_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        r"\b(?:87|88|89|90|91|92|93|94|95|96|97|98)-flag CLI surface|`(?:87|88|89|90|91|92|93|94|95|96|97|98)` CLI flags|\b(?:87|88|89|90|91|92|93|94|95|96|97|98) CLI flags|\b(?:87|88|89|90|91|92|93|94|95|96|97|98)-flag|6 functional groups",
        "test-matrix-and-ci-audit.md stale 87–98-flag CLI surface or 6 functional groups",
        errors,
    )

    require_regex(
        repo_root,
        "wiki/Home.md",
        rf"Complete {n_flags}-flag reference across {n_groups} functional groups",
        f"wiki/Home.md cites {n_flags}-flag reference across {n_groups} functional groups",
        errors,
    )
    forbid_regex(
        repo_root,
        "wiki/Home.md",
        r"\b(?:87|88|89|90|91|92|93|94|95|96|97|98)-flag|`(?:87|88|89|90|91|92|93|94|95|96|97|98)` CLI flags|\b(?:87|88|89|90|91|92|93|94|95|96|97|98) CLI flags|6 functional groups",
        "wiki/Home.md stale 87–98-flag or 6 functional groups",
        errors,
    )

    # 68-switch CompatProfile, consensus_bam_compat, Wave-8, Phase-2, Switch 50, Switches 51-53, Switches 54-56, Switch 57, Switch 58, Switches 59-60, Switches 61-62, Switch 63, Switch 64, Switch 65, Switch 66, & Switches 67-68 synchronization across docs
    stale_switch_tok = (
        r"(?:`?(?:41|42|48|49|50|51|52|53|54|55|56|58|59|60|61|62|63|64|65|66|67)`?|`?(?:43|44|45|46|47)`?)"
    )
    stale_41_switch_re = (
        rf"(?<![A-Za-z0-9_=–-]){stale_switch_tok}\s+(?:(?:shipped|independent)\s+)?`?(?:config::)?(?:CompatProfile|COMPAT_OFF)`?"
        rf"|(?<![A-Za-z0-9_=–-]){stale_switch_tok}-switch\b"
        rf"|\ball\s+\*{{0,2}}{stale_switch_tok}\*{{0,2}}\s+(?:`?VarDictRust`?\s+)?(?:`?\[?`?(?:config::)?CompatProfile|`?COMPAT_OFF|correctness|switches|accuracy|`?--compat=off`?)"
        rf"|\bactivates\s+{stale_switch_tok}\s+(?:verified|accuracy|correctness)"
        rf"|(?<![A-Za-z0-9_=–-]){stale_switch_tok}\s+(?:verified\s+)?(?:correctness\s+)?switches\b"
        rf"|(?<![A-Za-z0-9_=–-])(?:1|54|58)\.\.=(?:58|59|60|61|62|63|64|65|66|67)\b(?!`?\s+trimmed\s+ASCII|`?,\s+long-read\s+cluster)"
    )
    for compat_doc in (
        "ROADMAP.md",
        "AGENTS.md",
        "DIVERGENCES.md",
        "docs/migration.md",
        "docs/upstream-bugs.md",
        "docs/ecosystem-survey.md",
    ):
        for req_sw in (
            "consensus_bam_compat",
            "continuous_pstd_qstd",
            "sv_downstream_vcf_interop",
            "tile_span_100k",
            "consensus_n_exempt_with_include_n",
            "complex_non_conflicting_ref_depth",
            "pileup_left_align_sort_and_seam",
            "cigar_rescue_anchored_dual_sclip",
            "cigar_mnv_no_plus5_qcliff",
            "somatic_is_noise_indel_strong",
            "paired_pstd_respects_vcf_filter",
            "adjust_mnp_sclip_min_span_support",
            "sv_filter_proper_pair_and_dovetail_dup",
            "sv_filter_weak_unpaired_split_inv",
            "hi_check_bounded_by_af",
            "sv_filter_long_unpaired_split_inv",
            "somatic_likely_requires_tumor_af_gt_normal",
            "sv_rescan_sink_guard",
            "homopolymer_indel_noise_model",
            "hybrid_multi_platform",
            "soft_filter_pre_vcf_drops",
            "orientation_bias_rc_deamination_coupling",
        ):
            require_regex(
                repo_root,
                compat_doc,
                rf"\b{req_sw}\b",
                f"{compat_doc} documents CompatProfile switch {req_sw}",
                errors,
            )
        forbid_regex(
            repo_root,
            compat_doc,
            stale_41_switch_re,
            f"{compat_doc} stale 41–56/58–65 CompatProfile switch count (41–56/58–65 forbidden; expected {n_switches})",
            errors,
        )
    for stale_only_doc in (
        "docs/cli-reference.md",
        "docs/usage.md",
    ):
        forbid_regex(
            repo_root,
            stale_only_doc,
            stale_41_switch_re,
            f"{stale_only_doc} stale 41–56/58–65 CompatProfile switch count (41–56/58–65 forbidden; expected {n_switches})",
            errors,
        )
    for extra_switch_doc in (
        "docs/testing/test-matrix-and-ci-audit.md",
        "harness/README.md",
        "crates/vardictrust-core/src/lib.rs",
        "crates/vardictrust-core/src/config.rs",
        "CITATION.cff",
    ):
        forbid_regex(
            repo_root,
            extra_switch_doc,
            stale_41_switch_re,
            f"{extra_switch_doc} stale 41–56/58–65 CompatProfile switch count (41–56/58–65 forbidden; expected {n_switches})",
            errors,
        )
    citation_cff_text = read_text(repo_root, "CITATION.cff", errors)
    if citation_cff_text:
        abs_m = re.search(
            r"^abstract:\s*>-\s*\n((?:[ \t]+[^\n]*\n)+)",
            citation_cff_text,
            re.MULTILINE,
        )
        if not abs_m or f"{n_switches} CompatProfile switches" not in abs_m.group(1):
            errors.append(
                f"CITATION.cff: failed check [abstract cites '{n_switches} CompatProfile switches']"
            )
        refs_m = re.search(
            r"^references:\s*\n([\s\S]+)\Z",
            citation_cff_text,
            re.MULTILINE,
        )
        first_ref_m = (
            re.match(
                r"\A([ \t]*)-\s*type:\s*([^\n]*\n(?:(?!\1-\s*type:)[^\n]*\n?)*)",
                refs_m.group(1),
            )
            if refs_m
            else None
        )
        if not first_ref_m or not re.search(
            r'^\s*article\b[\s\S]*?^\s*doi:\s*"10\.1093/nar/gkw227"\s*$',
            first_ref_m.group(2),
            re.MULTILINE,
        ):
            errors.append(
                "CITATION.cff: failed check [first references: entry preserves Lai et al. 2016 doi 10.1093/nar/gkw227 primacy (AGENTS.md §15.10)]"
            )
    require_regex(
        repo_root,
        "wiki/Home.md",
        rf"\b{n_switches}\s+correctness\s+switches\b",
        f"wiki/Home.md cites {n_switches} CompatProfile correctness switches",
        errors,
    )
    forbid_regex(
        repo_root,
        "wiki/Home.md",
        stale_41_switch_re + rf"|\ball\s+{stale_switch_tok}\b",
        f"wiki/Home.md stale 41–56/58–65 CompatProfile switch count (41–56/58–65 forbidden; expected {n_switches})",
        errors,
    )

    migration_text = read_text(repo_root, "docs/migration.md", errors)
    if migration_text and "var2vcf_valid.pl" not in migration_text:
        errors.append("docs/migration.md: missing var2vcf_valid.pl migration table")
    require_regex(
        repo_root,
        "docs/migration.md",
        r"--compat=off",
        "docs/migration.md documents --compat=off profile",
        errors,
    )
    zensical_text = read_text(repo_root, "zensical.toml", errors)
    if zensical_text:
        nav_entries = parse_zensical_nav_entries(zensical_text)
        if ("Migration Guide", "docs/migration.md") not in nav_entries:
            errors.append(
                'zensical.toml: failed check [nav includes { "Migration Guide" = "docs/migration.md" }]'
            )
    require_regex(
        repo_root,
        "wiki/_Sidebar.md",
        r"docs/migration\.md",
        "wiki/_Sidebar.md links to docs/migration.md",
        errors,
    )
    for rel_path in (
        "crates/vardictrust/src/cli.rs",
        "README.md",
        "AGENTS.md",
        "DIVERGENCES.md",
        "docs/migration.md",
    ):
        forbid_regex(
            repo_root,
            rel_path,
            r"not implemented in v1\.0",
            f"{rel_path} stale 'not implemented in v1.0' unsupported-flag phrasing",
            errors,
        )


def check_divergences_surface(
    repo_root: Path,
    version: str,
    errors: list[str],
    *,
    phase: str = "pre-tag",
    require_head_fp: bool = False,
) -> None:
    ver_esc = re.escape(version)
    tc = EXPECTED_TEST_COUNTS
    hg008_ev = repo_root / "benchmarks" / "evidence" / "hg008-tier2.json"
    baseline_fp = "33bc15964cc36b6d"
    if hg008_ev.is_file():
        try:
            baseline_fp = json.loads(hg008_ev.read_text(encoding="utf-8")).get(
                "fingerprint", baseline_fp
            )
        except Exception:
            pass
    require_regex(
        repo_root,
        "DIVERGENCES.md",
        rf"Verified Parity Baseline \(release/v{ver_esc}\b",
        f"DIVERGENCES.md cites Verified Parity Baseline (release/v{version}",
        errors,
    )
    require_regex(
        repo_root,
        "DIVERGENCES.md",
        r"##source=VarDict_v1\.8\.2",
        "DIVERGENCES.md documents ##source=VarDict_v1.8.2 byte-parity header",
        errors,
    )
    verified_baseline_counts_re = (
        rf"Verified Parity Baseline \(release/v{ver_esc}[^\n]*:(?:\n- [^\n]*)*?"
        rf"\n- Core Library Tests:\s+{tc['core_lib']} PASS[^\n]*"
        rf"\n- Total Workspace:\s+{tc['total_workspace']} PASS"
    )
    current_suite_counts_re = (
        rf"Current Workspace Test Suite[^\n]*:"
        rf"\n- Core Library Tests:\s+{tc['core_lib']} PASS[^\n]*"
        rf"\n- Total Workspace:\s+{tc['total_workspace']} PASS"
    )
    if require_head_fp or phase != "pre-tag":
        forbid_regex(
            repo_root,
            "DIVERGENCES.md",
            r"Current Workspace Test Suite \(main / pre-v",
            "DIVERGENCES.md pre-release Current Workspace Test Suite block must be folded into Verified Parity Baseline on certified release trees",
            errors,
        )
        require_regex(
            repo_root,
            "DIVERGENCES.md",
            verified_baseline_counts_re,
            f"DIVERGENCES.md Verified Parity Baseline (release/v{version}) cites {tc['core_lib']} core lib / {tc['total_workspace']} workspace tests",
            errors,
            flags=re.MULTILINE,
        )
    else:
        div_text = read_text(repo_root, "DIVERGENCES.md", errors)
        if div_text:
            if "Current Workspace Test Suite" in div_text:
                require_regex(
                    repo_root,
                    "DIVERGENCES.md",
                    current_suite_counts_re,
                    f"DIVERGENCES.md cites current {tc['core_lib']} core lib / {tc['total_workspace']} workspace tests",
                    errors,
                    flags=re.MULTILINE,
                )
            else:
                require_regex(
                    repo_root,
                    "DIVERGENCES.md",
                    verified_baseline_counts_re,
                    f"DIVERGENCES.md Verified Parity Baseline (release/v{version}) cites {tc['core_lib']} core lib / {tc['total_workspace']} workspace tests",
                    errors,
                    flags=re.MULTILINE,
                )
        elif (repo_root / "DIVERGENCES.md").is_file():
            errors.append(
                f"DIVERGENCES.md: file is empty (expected Verified Parity Baseline for release/v{version})"
            )
    require_regex(
        repo_root,
        "DIVERGENCES.md",
        rf"{re.escape(baseline_fp)}",
        f"DIVERGENCES.md cites certified fingerprint {baseline_fp}",
        errors,
    )
    forbid_regex(
        repo_root,
        "DIVERGENCES.md",
        r"817d89c5fb34515d|profile_features|3\.58x speedup|1\.42 GiB|3\.48x speedup|affb71e",
        "DIVERGENCES.md stale fingerprint/test name/speedup/RSS/commit",
        errors,
    )


def check_security_policy_surface(
    repo_root: Path, version: str, errors: list[str]
) -> None:
    major, minor, _ = version.split("-", 1)[0].split(".")
    require_regex(
        repo_root,
        ".github/SECURITY.md",
        rf"^\|\s*\*\*`{re.escape(major)}\.{re.escape(minor)}\.x`\*\*\s*\|\s*:white_check_mark:",
        f".github/SECURITY.md Supported Versions marks {major}.{minor}.x active (:white_check_mark:)",
        errors,
    )
    require_regex(
        repo_root,
        ".github/SECURITY.md",
        rf"^\|\s*`<\s*{re.escape(major)}\.{re.escape(minor)}\.0`\s*\|\s*:x:",
        f".github/SECURITY.md Supported Versions marks < {major}.{minor}.0 unsupported (:x:)",
        errors,
    )
    sec_text = read_text(repo_root, ".github/SECURITY.md", errors)
    if sec_text:
        active_rows = re.findall(
            r"^\|\s*[^|\n]+\|\s*:white_check_mark:",
            sec_text,
            re.MULTILINE,
        )
        if len(active_rows) != 1:
            errors.append(
                f".github/SECURITY.md: expected exactly 1 active :white_check_mark: row ({major}.{minor}.x), found {len(active_rows)}"
            )
    elif (repo_root / ".github/SECURITY.md").is_file():
        errors.append(
            f".github/SECURITY.md: file is empty (expected exactly 1 active :white_check_mark: row for {major}.{minor}.x)"
        )


def check_pre_tag_surfaces(
    repo_root: Path,
    version: str,
    errors: list[str],
    *,
    phase: str = "pre-tag",
    require_head_fp: bool = False,
) -> None:
    ver_esc = re.escape(version)

    # 1. Cargo.toml & MSRV sync
    require_regex(
        repo_root,
        "Cargo.toml",
        rf'^\[workspace\.package\]\s*\nversion\s*=\s*"{ver_esc}"',
        f"workspace.package version == {version}",
        errors,
    )
    require_regex(
        repo_root,
        "Cargo.toml",
        r'^license\s*=\s*"MIT"\s*$',
        'workspace.package license == "MIT"',
        errors,
    )
    require_regex(
        repo_root,
        "README.md",
        r"\[!\[License: MIT\]",
        "README.md pure MIT license badge",
        errors,
    )
    for lic_rel in (
        "Cargo.toml",
        "crates/vardictrust/src/cli.rs",
        "deny.toml",
        "CITATION.cff",
        "README.md",
    ):
        forbid_regex(
            repo_root,
            lic_rel,
            r"GPL-2\.0|GPL-2\.0-or-later",
            f"{lic_rel} must remain pure MIT without copyleft dual-licensing",
            errors,
        )
    # Key Bioconda and nf-core recipe license/description checks on each recipe's own pinned
    # package version so `--version 1.1.0 --phase pre-tag` succeeds while Phase 3A/3B
    # recipes are still legitimately pinned to an earlier release (palakpsheth/VarDictRust#156).
    check_bioconda_meta_surface(repo_root, version, errors)

    nfcore_meta_rel = "packaging/nf-core/modules/vardictrust/meta.yml"
    nfcore_env_text = read_text(
        repo_root, "packaging/nf-core/modules/vardictrust/environment.yml", errors
    )
    nfcore_ver_m = (
        re.search(r"bioconda::vardictrust=([^\s\"']+)", nfcore_env_text)
        if nfcore_env_text
        else None
    )
    nfcore_pin_ver = nfcore_ver_m.group(1) if nfcore_ver_m else version
    nfcore_ver_tuple = _parse_semver_core(nfcore_pin_ver)
    if nfcore_ver_tuple is None:
        errors.append(
            f"packaging/nf-core/modules/vardictrust/environment.yml: invalid pinned SemVer version {nfcore_pin_ver!r}"
        )
    elif nfcore_ver_tuple < (1, 1, 0):
        require_regex(
            repo_root,
            nfcore_meta_rel,
            r'licence:\s*\n\s*-\s*"MIT"\s*\n\s*-\s*"GPL-2\.0-or-later"',
            f"nf-core meta.yml licence == [MIT, GPL-2.0-or-later] while pinned to {nfcore_pin_ver} (< 1.1.0)",
            errors,
        )
    else:
        require_regex(
            repo_root,
            nfcore_meta_rel,
            r'licence:\s*\n\s*-\s*"MIT"',
            "nf-core meta.yml licence == [MIT] for 1.1.0+",
            errors,
        )
        forbid_regex(
            repo_root,
            nfcore_meta_rel,
            r"GPL-2\.0|GPL-2\.0-or-later|GPL2",
            f"{nfcore_meta_rel} must be pure MIT without copyleft dual-licensing for 1.1.0+",
            errors,
        )

    cargo_toml_text = read_text(repo_root, "Cargo.toml", errors)
    if cargo_toml_text:
        msrv_m = re.search(
            r'^\[workspace\.package\](?:\n(?!\[)[^\n]*)*?\nrust-version\s*=\s*"([^"]+)"',
            cargo_toml_text,
            re.MULTILINE,
        )
        if not msrv_m:
            errors.append("Cargo.toml: missing rust-version under [workspace.package]")
        else:
            msrv = msrv_m.group(1)
            if msrv != "1.91.0":
                errors.append(
                    f'Cargo.toml: expected rust-version == "1.91.0", got {msrv!r}'
                )
            msrv_esc = re.escape(msrv)
            for member_toml in (
                "crates/vardictrust/Cargo.toml",
                "crates/vardictrust-core/Cargo.toml",
            ):
                require_regex(
                    repo_root,
                    member_toml,
                    r"^rust-version\.workspace\s*=\s*true\b",
                    f"{member_toml} inherits rust-version.workspace = true",
                    errors,
                )
            for doc_path in ("README.md", "CONTRIBUTING.md"):
                require_regex(
                    repo_root,
                    doc_path,
                    rf"rustc >= {msrv_esc}\b",
                    f"{doc_path} cites MSRV rustc >= {msrv}",
                    errors,
                )

    # 2. crates/vardictrust/Cargo.toml
    require_regex(
        repo_root,
        "crates/vardictrust/Cargo.toml",
        rf'vardictrust-core\s*=\s*\{{[^}}]*version\s*=\s*"{ver_esc}"',
        f"vardictrust-core dependency version == {version}",
        errors,
    )

    # 3. Cargo.lock
    for pkg in ("vardictrust", "vardictrust-core"):
        require_regex(
            repo_root,
            "Cargo.lock",
            rf'name\s*=\s*"{pkg}"\s*\nversion\s*=\s*"{ver_esc}"',
            f"Cargo.lock {pkg} version == {version}",
            errors,
        )

    # 4. CITATION.cff
    require_regex(
        repo_root,
        "CITATION.cff",
        rf"^version:\s*{ver_esc}\s*$",
        f"CITATION.cff version == {version}",
        errors,
    )

    # 5. CHANGELOG.md
    require_regex(
        repo_root,
        "CHANGELOG.md",
        r"^## \[Unreleased\]",
        "CHANGELOG.md has ## [Unreleased] header",
        errors,
    )
    require_regex(
        repo_root,
        "CHANGELOG.md",
        rf"^## \[{ver_esc}\]\s*-\s*\d{{4}}-\d{{2}}-\d{{2}}",
        f"CHANGELOG.md has ## [{version}] release section",
        errors,
    )
    require_regex(
        repo_root,
        "CHANGELOG.md",
        rf"^\[Unreleased\]:\s*https://github\.com/palakpsheth/VarDictRust/compare/v{ver_esc}\.\.\.HEAD",
        f"CHANGELOG.md [Unreleased] compares v{version}...HEAD",
        errors,
    )
    require_regex(
        repo_root,
        "CHANGELOG.md",
        rf"^\[{ver_esc}\]:\s*https://github\.com/palakpsheth/VarDictRust/compare/v{SEMVER_RE}\.\.\.v{ver_esc}",
        f"CHANGELOG.md has [{version}] comparison link",
        errors,
    )
    require_regex(
        repo_root,
        "CHANGELOG.md",
        r"^\[1\.0\.2\]:\s*https://github\.com/palakpsheth/VarDictRust/compare/v1\.0\.1\.\.\.v1\.0\.2",
        "CHANGELOG.md has [1.0.2] comparison link",
        errors,
    )
    changelog_text = read_text(repo_root, "CHANGELOG.md", errors)
    if changelog_text:
        rel_headers = re.findall(
            rf"^## \[({SEMVER_RE})\]", changelog_text, re.MULTILINE
        )
        if not rel_headers:
            errors.append("CHANGELOG.md: found zero ## [X.Y.Z] release headers")
        for rel_ver in rel_headers:
            rel_esc = re.escape(rel_ver)
            if rel_ver == "1.0.0":
                footer_pat = r"^\[1\.0\.0\]:\s*https://github\.com/palakpsheth/VarDictRust/releases/tag/v1\.0\.0\s*$"
            else:
                footer_pat = rf"^\[{rel_esc}\]:\s*https://github\.com/palakpsheth/VarDictRust/compare/v{SEMVER_RE}\.\.\.v{rel_esc}\s*$"
            if not re.search(footer_pat, changelog_text, re.MULTILINE):
                errors.append(
                    f"CHANGELOG.md: ## [{rel_ver}] header missing matching [{rel_ver}]: footer link"
                )
    forbid_regex(
        repo_root,
        "CHANGELOG.md",
        r"dirty_decay_ms:5000,\s*muzzy_decay_ms:5000|--max-ref-cache-mb|SingleRefSequenceProvider|round_half_even_f64_val|SmallVec<\[\(usize, usize\); 2\]>|dirty_decay_ms:0,narenas:4|harness/lib/oracle_platform\.sh|JavaHashMap<K:|m2f2|ConsensusReadMeta|pbinom_two_sided_half",
        "stale MALLOC_CONF or superseded PR draft symbols in CHANGELOG.md",
        errors,
    )

    # 6. .github/ISSUE_TEMPLATE/bug_report.yml
    require_regex(
        repo_root,
        ".github/ISSUE_TEMPLATE/bug_report.yml",
        rf'placeholder:\s*"?vardictrust {ver_esc}\b',
        f"bug_report.yml placeholder version == {version}",
        errors,
    )

    # 7 & 8. Packaging helper scripts
    require_regex(
        repo_root,
        "packaging/bioconda/prepare_bioconda_pr.sh",
        rf'^VERSION="\$\{{1:-{ver_esc}\}}"',
        f"prepare_bioconda_pr.sh default VERSION == {version}",
        errors,
    )
    require_regex(
        repo_root,
        "packaging/nf-core/prepare_nfcore_pr.sh",
        rf'^VERSION="\$\{{1:-{ver_esc}\}}"',
        f"prepare_nfcore_pr.sh default VERSION == {version}",
        errors,
    )

    # 9. harness/run_self_tests.sh & harness/tests/
    tc = EXPECTED_TEST_COUNTS
    sh_cnt = len(list((repo_root / "harness" / "tests").glob("test_*.sh")))
    py_cnt = len(list((repo_root / "harness" / "tests").glob("test_*.py")))
    total_self_tests = sh_cnt + py_cnt
    if (
        sh_cnt != tc["harness_self_tests_sh"]
        or py_cnt != tc["harness_self_tests_py"]
        or total_self_tests != tc["harness_self_tests"]
    ):
        errors.append(
            f"harness/tests/ has {total_self_tests} scripts ({sh_cnt} .sh + {py_cnt} .py), "
            f"expected {tc['harness_self_tests']} "
            f"({tc['harness_self_tests_sh']} .sh + {tc['harness_self_tests_py']} .py); "
            "update EXPECTED_TEST_COUNTS, then re-sync docs with "
            "`python3 harness/sync_evidence_docs.py`"
        )
    require_regex(
        repo_root,
        "harness/run_self_tests.sh",
        rf"^# VarDictRust v{ver_esc}\b",
        f"harness/run_self_tests.sh header == v{version}",
        errors,
    )
    check_test_counts(repo_root, errors)

    # 10. docs/release/vX.Y.Z-pr.md
    require_regex(
        repo_root,
        f"docs/release/v{version}-pr.md",
        rf"# Release v{ver_esc}:",
        f"docs/release/v{version}-pr.md title header",
        errors,
    )
    forbid_regex(
        repo_root,
        f"docs/release/v{version}-pr.md",
        r"--max-ref-cache-mb|SingleRefSequenceProvider|round_half_even_f64_val|SmallVec<\[\(usize, usize\); 2\]>|dirty_decay_ms:0,narenas:4|harness/lib/oracle_platform\.sh|JavaHashMap<K:|m2f2|ConsensusReadMeta|pbinom_two_sided_half",
        f"docs/release/v{version}-pr.md superseded PR draft symbols",
        errors,
    )

    # 11. README.md
    require_regex(
        repo_root,
        "README.md",
        rf"--tag v{ver_esc}\b",
        f"README.md cargo install --tag v{version}",
        errors,
    )
    require_regex(
        repo_root,
        "README.md",
        rf"version\s*=\s*\{{{ver_esc}\}}",
        f"README.md BibTeX version == {version}",
        errors,
    )
    require_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        (
            rf"{tc['total_workspace']} automated Cargo workspace tests "
            rf"\({tc['core_lib']} core library tests, "
            rf"{tc['corpus_parity']} corpus and modality parity tests, "
            rf"{tc['engine_behavior']} engine behavior tests, "
            rf"{tc['amplicon_stream_mem']} amplicon streaming memory tests, "
            rf"{tc['cram_stack']} CRAM stack tests, "
            rf"{tc['audit_integration']} audit integration tests, "
            rf"{tc['cli_bin']} CLI tests, and "
            rf"{tc['cli_integration']} CLI integration binary tests\)"
        ),
        (
            f"docs/testing/test-matrix-and-ci-audit.md exact {tc['total_workspace']} test breakdown "
            f"({tc['core_lib']} + {tc['corpus_parity']} + {tc['engine_behavior']} + "
            f"{tc['amplicon_stream_mem']} + {tc['cram_stack']} + {tc['audit_integration']} + {tc['cli_bin']} + "
            f"{tc['cli_integration']})"
        ),
        errors,
    )
    forbid_regex(
        repo_root,
        "README.md",
        r"4\.3×–6\.9×|36\.4×|3\.48×|1\.42 GiB|3\.84×|2:23\.49|1:17:34|2:03\.11|13:04\.76|3:24\.57|25 harness diagnostic self-tests",
        "README.md stale v1.0.6 benchmark metrics or 25 self-tests",
        errors,
    )

    # 12. DIVERGENCES.md
    check_divergences_surface(
        repo_root,
        version,
        errors,
        phase=phase,
        require_head_fp=require_head_fp,
    )

    # 13. CONTRIBUTING.md
    require_regex(
        repo_root,
        "CONTRIBUTING.md",
        rf"all {tc['total_workspace']} workspace unit and integration tests",
        f"CONTRIBUTING.md §5.4 cites {tc['total_workspace']} workspace tests",
        errors,
    )
    require_regex(
        repo_root,
        "CONTRIBUTING.md",
        r"aarch64-unknown-linux-musl",
        "CONTRIBUTING.md §9.5 cites aarch64-unknown-linux-musl",
        errors,
    )
    forbid_regex(
        repo_root,
        "CONTRIBUTING.md",
        r"aarch64-unknown-linux-gnu|all (?:233|277|289|293|294|296|619|629|665|890) workspace",
        "CONTRIBUTING.md stale target triple or stale workspace test count",
        errors,
    )

    # 14. benchmarks/README.md & harness/README.md
    require_regex(
        repo_root,
        "benchmarks/README.md",
        rf"v{ver_esc}",
        f"benchmarks/README.md cites v{version}",
        errors,
    )
    require_regex(
        repo_root,
        "harness/README.md",
        rf"\b{tc['total_workspace']}\b workspace test",
        f"harness/README.md cites {tc['total_workspace']} workspace tests",
        errors,
    )
    forbid_regex(
        repo_root,
        "harness/README.md",
        r"\b(?:427|619|629|665|890)\b|159 unit tests|25 diagnostic test scripts|25 test scripts|17 Shell Tests|8 Python Test Suites|4-target performance budget",
        "harness/README.md stale test counts or 4-target budget",
        errors,
    )

    # 15. docs/testing/test-matrix-and-ci-audit.md
    int_suite_total = (
        tc["engine_behavior"]
        + tc["amplicon_stream_mem"]
        + tc["cram_stack"]
        + tc["cli_integration"]
        + tc["audit_integration"]
    )
    require_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        rf"v{ver_esc}",
        f"test-matrix-and-ci-audit.md cites v{version}",
        errors,
    )
    require_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        rf"\b{tc['total_workspace']}\b",
        f"test-matrix-and-ci-audit.md cites {tc['total_workspace']} workspace tests",
        errors,
    )
    require_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        rf"\({tc['total_workspace']} workspace tests\)",
        f"test-matrix-and-ci-audit.md §9 cites ({tc['total_workspace']} workspace tests)",
        errors,
    )
    require_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        rf"{tc['core_lib'] + tc['cli_bin']} library and CLI binary unit tests \(`{tc['core_lib']}` core lib \+ `{tc['cli_bin']}` CLI bin",
        f"test-matrix-and-ci-audit.md §10.1 Step 3 cites {tc['core_lib'] + tc['cli_bin']} unit tests ({tc['core_lib']} core lib + {tc['cli_bin']} CLI bin)",
        errors,
    )
    require_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        rf"`engine_behavior` \({tc['engine_behavior']} tests\).*\(`{int_suite_total}` tests total\)",
        f"test-matrix-and-ci-audit.md §10.1 Step 4 cites engine_behavior ({tc['engine_behavior']} tests) and ({int_suite_total} tests total)",
        errors,
    )
    forbid_regex(
        repo_root,
        "docs/testing/test-matrix-and-ci-audit.md",
        r"a262f19b0a2eb8a8|(?<![.0-9])\b(?:233|192|277|289|293|294|296|243|263|269|159\s+Library|139)\b(?![.0-9])|\b(?:619|629|665|890)\s+(?:automated|Cargo|workspace)|3\.84×|3\.84x|1\.34 GiB|25 diagnostic self-tests|25 scripts|25 specialized scripts|36 specialized scripts|ALL 25 HARNESS|35 Tests|36 Self-Tests|ALL 36 HARNESS|29 Self-Tests|29 Zero-Conda|--max-ref-cache-mb|4 continuous performance budgets|Four-Target Workload Budget|harness/lib/oracle_platform\.sh|harness/bench_profile\.sh|test_sync_sclip_after_conseq_preserves_unmatched_entries_for_later_sv_checks|test_get_reference_uses_config_extension_not_hardcoded_refext",
        "test-matrix-and-ci-audit.md stale fingerprint, test counts, scale metrics, or 4-target budget",
        errors,
    )

    # 16. docs/validation/omnibus-empirical-validation.md
    require_regex(
        repo_root,
        "docs/validation/omnibus-empirical-validation.md",
        rf"v{ver_esc}",
        f"omnibus-empirical-validation.md cites v{version}",
        errors,
    )

    # 17. zensical.toml, wiki/Home.md, wiki/_Sidebar.md
    if (repo_root / "mkdocs.yml").exists():
        errors.append(
            "mkdocs.yml: legacy file must be removed (migrated to zensical.toml)"
        )
    zensical_text = read_text(repo_root, "zensical.toml", errors)
    if zensical_text:
        nav_entries = parse_zensical_nav_entries(zensical_text)
        if len(nav_entries) < 27:
            errors.append(
                f"zensical.toml: expected >= 27 nav entries under [project], found {len(nav_entries)}"
            )
        expected_rel_entry = (
            f"Release v{version} Certification",
            f"docs/release/v{version}-pr.md",
        )
        if expected_rel_entry not in nav_entries:
            errors.append(
                f"zensical.toml: nav missing {expected_rel_entry[0]!r} = {expected_rel_entry[1]!r}"
            )
        for nav_title, nav_rel in nav_entries:
            if nav_rel.startswith("community/"):
                nav_target = repo_root / ".github" / Path(nav_rel).name
            else:
                nav_target = repo_root / nav_rel
            if not nav_target.is_file():
                errors.append(
                    f"zensical.toml: nav entry {nav_title!r} -> {nav_rel!r} missing on disk ({nav_target})"
                )
    require_regex(
        repo_root,
        "wiki/Home.md",
        rf"v{ver_esc}",
        f"wiki/Home.md cites v{version}",
        errors,
    )
    require_regex(
        repo_root,
        "wiki/Home.md",
        rf"\b{tc['total_workspace']}\b",
        f"wiki/Home.md cites {tc['total_workspace']} workspace tests",
        errors,
    )
    forbid_regex(
        repo_root,
        "wiki/Home.md",
        r"\b(?:233|277|289|293|294|296|619|629|665|890)\b",
        "wiki/Home.md stale 233/277/289/293/294/296/619/629/665/890 test count",
        errors,
    )
    require_regex(
        repo_root,
        "wiki/_Sidebar.md",
        rf"docs/release/v{ver_esc}-pr\.md",
        f"wiki/_Sidebar.md links to docs/release/v{version}-pr.md",
        errors,
    )

    # 18. .github/SECURITY.md Supported Versions SemVer branch
    check_security_policy_surface(repo_root, version, errors)

    # G1. CLI 102-flag / 7-group, 68-switch CompatProfile, & Migration Guide surfaces
    check_cli_and_migration_surfaces(repo_root, errors)

    # G2. UPSTREAM.toml commit & comparator pins
    require_regex(
        repo_root,
        "UPSTREAM.toml",
        r'^\[vardictjava\](?:\n(?!\[)[^\n]*)*?\nversion\s*=\s*"1\.8\.3"(?:\n(?!\[)[^\n]*)*?\ncommit\s*=\s*"0886261"',
        "UPSTREAM.toml pins VarDictJava 1.8.3 commit 0886261",
        errors,
    )
    require_regex(
        repo_root,
        "UPSTREAM.toml",
        r'^\[vardict_scripts\](?:\n(?!\[)[^\n]*)*?\ncommit\s*=\s*"009e017"',
        "UPSTREAM.toml pins VarDict scripts commit 009e017",
        errors,
    )
    require_regex(
        repo_root,
        "UPSTREAM.toml",
        r'^\[advisory_comparators\.vardictcpp\](?:\n(?!\[)[^\n]*)*?\nversion\s*=\s*"3"(?:\n(?!\[)[^\n]*)*?\nbioconda_build\s*=\s*"hc52dbad_0"',
        "UPSTREAM.toml pins advisory vardictcpp version 3 build hc52dbad_0",
        errors,
    )

    # G3. .github/workflows/ci.yml test-count synchronization (:78, :95, and :183-185)
    int_suite_total = (
        tc["engine_behavior"]
        + tc["amplicon_stream_mem"]
        + tc["cram_stack"]
        + tc["cli_integration"]
        + tc["audit_integration"]
    )
    require_regex(
        repo_root,
        ".github/workflows/ci.yml",
        rf"\({tc['core_lib']} vardictrust-core --lib \+ {tc['cli_bin']} vardictrust --bins\)",
        f"ci.yml Step 3 log cites ({tc['core_lib']} vardictrust-core --lib + {tc['cli_bin']} vardictrust --bins)",
        errors,
    )
    require_regex(
        repo_root,
        ".github/workflows/ci.yml",
        rf"Running {tc['corpus_parity']} in-process golden corpus and modality parity tests",
        f"ci.yml Step 5 log cites {tc['corpus_parity']} corpus_parity cases",
        errors,
    )
    require_regex(
        repo_root,
        ".github/workflows/ci.yml",
        rf"Unit Tests \(\\`{tc['core_lib']} vardictrust-core\\` \+ \\`{tc['cli_bin']} vardictrust\\`\)",
        f"ci.yml Step 9 summary cites (`{tc['core_lib']} vardictrust-core` + `{tc['cli_bin']} vardictrust`)",
        errors,
    )
    require_regex(
        repo_root,
        ".github/workflows/ci.yml",
        rf"Integration & Hostile-Input Tests \(\\`{int_suite_total}\\` tests\)",
        f"ci.yml Step 9 summary cites (`{int_suite_total}` tests)",
        errors,
    )
    require_regex(
        repo_root,
        ".github/workflows/ci.yml",
        rf"Corpus & Modality Parity Tests \(\\`{tc['corpus_parity']}\\` cases\)",
        f"ci.yml Step 9 summary cites (`{tc['corpus_parity']}` cases)",
        errors,
    )
    surface_map_rel = (
        ".agents/skills/vardictrust-release/references/version-surface-map.md"
    )
    require_regex(
        repo_root,
        surface_map_rel,
        rf"`{tc['total_workspace']}` test breakdown \(`{tc['core_lib']} \+ {tc['corpus_parity']} \+ {tc['engine_behavior']} \+ {tc['amplicon_stream_mem']} \+ {tc['cram_stack']} \+ {tc['audit_integration']} \+ {tc['cli_bin']} \+ {tc['cli_integration']}`\)",
        f"{surface_map_rel} row 11 cites {tc['total_workspace']} test breakdown",
        errors,
    )
    require_regex(
        repo_root,
        surface_map_rel,
        rf"`{tc['total_workspace']} PASS` \(`{tc['core_lib']} PASS` core lib\)",
        f"{surface_map_rel} row 12 cites {tc['total_workspace']} PASS ({tc['core_lib']} PASS core lib)",
        errors,
    )
    require_regex(
        repo_root,
        surface_map_rel,
        rf"\(`{tc['total_workspace']}` total: `{tc['core_lib']}` `vardictrust-core` lib \+ `{tc['cli_bin']}` `vardictrust` bin \+ `{int_suite_total}` integration \+ `{tc['corpus_parity']}` `corpus_parity`\)",
        f"{surface_map_rel} G3 cites {tc['total_workspace']} total ({tc['core_lib']} + {tc['cli_bin']} + {int_suite_total} + {tc['corpus_parity']})",
        errors,
    )
    forbid_regex(
        repo_root,
        surface_map_rel,
        r"\b(?:619|432|441|665|890)\b|629`?\s+total",
        f"{surface_map_rel} stale 619/432/441/629-total/665/890 test counts",
        errors,
    )

    # G4. Scholarly citation, BioProject accession, and third-party provenance integrity
    check_scholarly_citation_integrity(repo_root, errors)


def check_scholarly_citation_integrity(repo_root: Path, errors: list[str]) -> None:
    """Prevent regression of verified scholarly author names, BioProjects, DOIs, and provenance."""
    checked_files = (
        "CITATION.cff",
        "README.md",
        "ROADMAP.md",
        "DIVERGENCES.md",
        "UPSTREAM.toml",
        "LICENSE-3RD-PARTY",
        "docs/migration.md",
        "docs/attribution.md",
        "docs/validation/gcp-study-protocol.md",
        "docs/validation/omnibus-empirical-validation.md",
        "paper/README.md",
        "paper/templates/manuscript.tmpl.md",
        "paper/templates/supplement.tmpl.md",
        "paper/manuscript.md",
        "paper/supplement.md",
        "crates/vardictrust-core/src/stats/hypergeom.rs",
    )
    forbidden_patterns = (
        (
            r"Markovets,\s*Alena|Alena\s+Markovets",
            "wrong Lai et al. 2016 author name (expected Aleksandra Markovets)",
        ),
        (
            r"Zhu,\s*Baolin|Baolin\s+Zhu",
            "wrong Fang et al. 2021 author name (expected Bin Zhu)",
        ),
        (
            r"Xu,\s*Leming|Leming\s+Xu",
            "wrong Fang et al. 2021 author name (expected Liz Kerrigan)",
        ),
        (
            r"Chapman,\s*Lindsay|Lindsay\s+Chapman",
            "wrong Zook et al. 2020 author name (expected Lesley Chapman)",
        ),
        (
            r"Gaastra,\s*Kevin|Trigg,\s*Natalie|Fiddes,\s*Ian",
            "wrong Cleary et al. 2015 author name (expected Kurt Gaastra / Len Trigg)",
        ),
        (
            r"\b(?:PRJNA744870|PRJNA506071)\b",
            "wrong NCBI BioProject accession (expected PRJNA742684 / PRJNA489865)",
        ),
        (
            r"HP\s+Laboratories",
            "wrong Loader (2000) institution (expected Bell Laboratories)",
        ),
        (
            r"10\.64898/2026\.09\.23\.753771v1\b",
            "HTTP 404 versioned DOI suffix (expected 10.64898/2026.09.23.753771)",
        ),
    )
    for rel_path in checked_files:
        for pat, desc in forbidden_patterns:
            forbid_regex(repo_root, rel_path, pat, desc, errors)

    cff_text = read_text(repo_root, "CITATION.cff", errors)
    if cff_text:
        cff_pairs = set(
            re.findall(
                r'-\s*family-names:\s*["\']?([^"\'\n]+?)["\']?\s*\n\s*given-names:\s*["\']?([^"\'\n]+?)["\']?\s*$',
                cff_text,
                re.MULTILINE,
            )
        )
        cff_pairs.update(
            (fam, giv)
            for giv, fam in re.findall(
                r'-\s*given-names:\s*["\']?([^"\'\n]+?)["\']?\s*\n\s*family-names:\s*["\']?([^"\'\n]+?)["\']?\s*$',
                cff_text,
                re.MULTILINE,
            )
        )
        forbidden_cff_authors = (
            (
                ("Markovets", "Alena"),
                "wrong Lai et al. 2016 author name (expected Aleksandra Markovets)",
            ),
            (
                ("Ahdesmaki", "Miika"),
                "missing diacritic on Lai et al. 2016 author (expected Miika Ahdesmäki)",
            ),
            (
                ("Zhu", "Baolin"),
                "wrong Fang et al. 2021 author name (expected Bin Zhu)",
            ),
            (
                ("Xu", "Leming"),
                "wrong Fang et al. 2021 author name (expected Liz Kerrigan)",
            ),
            (
                ("Chapman", "Lindsay"),
                "wrong Zook et al. 2020 author name (expected Lesley Chapman)",
            ),
            (
                ("Gaastra", "Kevin"),
                "wrong Cleary et al. 2015 author name (expected Kurt Gaastra)",
            ),
            (
                ("Trigg", "Natalie P."),
                "wrong Cleary et al. 2015 author name (expected Len Trigg)",
            ),
            (
                ("Trigg", "Natalie"),
                "wrong Cleary et al. 2015 author name (expected Len Trigg)",
            ),
            (
                ("Fiddes", "Ian"),
                "wrong Cleary et al. 2015 author name (expected Kurt Gaastra / Len Trigg)",
            ),
        )
        for pair, desc in forbidden_cff_authors:
            if pair in cff_pairs:
                errors.append(
                    f"CITATION.cff: found forbidden author record [{desc}]: {pair[1]} {pair[0]}"
                )
        required_cff_authors = (
            ("Markovets", "Aleksandra"),
            ("Ahdesmäki", "Miika"),
            ("Zhu", "Bin"),
            ("Kerrigan", "Liz"),
            ("Chapman", "Lesley"),
            ("Gaastra", "Kurt"),
            ("Trigg", "Len"),
        )
        for fam, giv in required_cff_authors:
            if (fam, giv) not in cff_pairs:
                errors.append(
                    f"CITATION.cff: missing verified author record: {giv} {fam}"
                )


def check_evidence_and_fingerprints(
    repo_root: Path, require_head_fp: bool, errors: list[str]
) -> None:
    fp_script = repo_root / "harness" / "engine_fingerprint.sh"
    if not fp_script.is_file():
        errors.append("MISSING FILE: harness/engine_fingerprint.sh")
        return

    ev_dir = repo_root / "benchmarks" / "evidence"
    json_files = sorted(ev_dir.glob("*.json"))
    if len(json_files) != 16:
        errors.append(
            f"benchmarks/evidence/*.json count == {len(json_files)}, expected 16"
        )
        return

    hg008_data = json.loads((ev_dir / "hg008-tier2.json").read_text(encoding="utf-8"))
    baseline_fp = hg008_data.get("fingerprint", "")
    scale_data = json.loads((ev_dir / "scale.json").read_text(encoding="utf-8"))

    for jf in json_files:
        data = json.loads(jf.read_text(encoding="utf-8"))
        if jf.name == "scale.json":
            scale_fp = data.get("fingerprint")
            scale_perf = data.get("extra", {}).get("perf_fingerprint")
            has_valid_perf_fp = isinstance(scale_perf, str) and bool(
                re.fullmatch(r"[0-9a-f]{16}", scale_perf)
            )
            if scale_fp != baseline_fp and not has_valid_perf_fp:
                errors.append(
                    f"{jf.name}: fingerprint {scale_fp!r} != baseline {baseline_fp!r} and extra.perf_fingerprint {scale_perf!r} is missing or not a 16-hex digest"
                )
        else:
            if data.get("fingerprint") != baseline_fp:
                errors.append(
                    f"{jf.name}: fingerprint {data.get('fingerprint')!r} != baseline {baseline_fp!r}"
                )

    # When cutting/certifying a release (--require-head-fingerprint), verify the
    # committed evidence matches the live git-index engine_fingerprint.sh.
    if require_head_fp and (repo_root / ".git").exists():
        res_fp = subprocess.run(
            ["bash", str(fp_script)],
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=False,
        )
        res_perf = subprocess.run(
            ["bash", str(fp_script), "--perf"],
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=False,
        )
        if res_fp.returncode != 0:
            errors.append(
                f"harness/engine_fingerprint.sh failed (exit {res_fp.returncode}): {res_fp.stderr.strip()}"
            )
        if res_perf.returncode != 0:
            errors.append(
                f"harness/engine_fingerprint.sh --perf failed (exit {res_perf.returncode}): {res_perf.stderr.strip()}"
            )
        if res_fp.returncode == 0 and res_perf.returncode == 0:
            head_fp = res_fp.stdout.strip()
            head_perf_fp = res_perf.stdout.strip()
            if baseline_fp != head_fp:
                errors.append(
                    f"benchmarks/evidence/*.json baseline fingerprint {baseline_fp!r} != HEAD fingerprint {head_fp!r} (run bash harness/recertify.sh)"
                )
            scale_fp = scale_data.get("fingerprint")
            scale_perf = scale_data.get("extra", {}).get("perf_fingerprint")
            if scale_fp != head_fp and scale_perf != head_perf_fp:
                errors.append(
                    f"scale.json: neither fingerprint {scale_fp!r} != {head_fp!r} nor extra.perf_fingerprint {scale_perf!r} != {head_perf_fp!r}"
                )

    # Verify omnibus-empirical-validation.md §13 SHA-256 table matches on-disk JSONs
    omnibus_text = read_text(
        repo_root, "docs/validation/omnibus-empirical-validation.md", errors
    )
    if omnibus_text:
        pattern = re.compile(
            r"\|\s*\[`([a-z0-9_-]+\.json)`\]\([^)]+\)\s*\|[^|]+\|\s*`([0-9a-f]{64})`\s*\|"
        )
        matches = pattern.findall(omnibus_text)
        expected_names = {jf.name for jf in json_files}
        seen_names = [fname for fname, _ in matches]
        unique_names = set(seen_names)
        if (
            len(matches) != 16
            or len(unique_names) != 16
            or unique_names != expected_names
        ):
            dups = sorted({n for n in seen_names if seen_names.count(n) > 1})
            missing = sorted(expected_names - unique_names)
            extra = sorted(unique_names - expected_names)
            errors.append(
                f"omnibus-empirical-validation.md §13 SHA-256 table has {len(matches)} rows "
                f"({len(unique_names)} unique), expected 16 unique files "
                f"(duplicates={dups}, missing={missing}, extra={extra})"
            )
        for fname, expected_sha in matches:
            fpath = repo_root / "benchmarks" / "evidence" / fname
            if not fpath.is_file():
                errors.append(f"MISSING EVIDENCE FILE: benchmarks/evidence/{fname}")
                continue
            actual_sha = hashlib.sha256(fpath.read_bytes()).hexdigest()
            if actual_sha != expected_sha:
                errors.append(
                    f"benchmarks/evidence/{fname}: sha256 {actual_sha} != omnibus table {expected_sha}"
                )


def check_bioconda_meta_surface(
    repo_root: Path, version: str, errors: list[str]
) -> None:
    bioconda_meta_rel = "packaging/bioconda/recipes/vardictrust/meta.yaml"
    bioconda_meta_text = read_text(repo_root, bioconda_meta_rel, errors)
    bioconda_ver_m = (
        re.search(r'\{%\s*set\s+version\s*=\s*"([^"]+)"\s*%\}', bioconda_meta_text)
        if bioconda_meta_text
        else None
    )
    bioconda_pin_ver = bioconda_ver_m.group(1) if bioconda_ver_m else version
    bioconda_ver_tuple = _parse_semver_core(bioconda_pin_ver)
    if bioconda_ver_tuple is None:
        errors.append(
            f"{bioconda_meta_rel}: invalid pinned SemVer version {bioconda_pin_ver!r}"
        )
    elif bioconda_ver_tuple < (1, 1, 0):
        require_regex(
            repo_root,
            bioconda_meta_rel,
            r"^\s*license:\s*MIT AND GPL-2\.0-or-later\s*$",
            f"Bioconda meta.yaml license == MIT AND GPL-2.0-or-later while pinned to {bioconda_pin_ver} (< 1.1.0)",
            errors,
        )
        require_regex(
            repo_root,
            bioconda_meta_rel,
            r"^\s*license_family:\s*GPL2\s*$",
            f"Bioconda meta.yaml license_family == GPL2 while pinned to {bioconda_pin_ver} (< 1.1.0)",
            errors,
        )
    else:
        require_regex(
            repo_root,
            bioconda_meta_rel,
            r"^\s*license:\s*MIT\s*$",
            "Bioconda meta.yaml license == MIT for 1.1.0+",
            errors,
        )
        require_regex(
            repo_root,
            bioconda_meta_rel,
            r"^\s*license_family:\s*MIT\s*$",
            "Bioconda meta.yaml license_family == MIT for 1.1.0+",
            errors,
        )
        forbid_regex(
            repo_root,
            bioconda_meta_rel,
            r"GPL-2\.0|GPL-2\.0-or-later|GPL2",
            f"{bioconda_meta_rel} must be pure MIT without copyleft dual-licensing for 1.1.0+",
            errors,
        )
        if bioconda_ver_tuple >= (1, 3, 0):
            # The pinned recipe describes that release: v1.3.0 shipped 56
            # switches; Switch 57 (Issue #220) starts with v1.3.1; Switches 58–68
            # (Issues #240, #246, #231 Parts 1–2, #229, #232, #261, #185, & #233) start with v1.4.0.
            expected_sw = (
                EXPECTED_COMPAT_SWITCH_COUNT
                if bioconda_ver_tuple >= (1, 4, 0)
                else (57 if bioconda_ver_tuple >= (1, 3, 1) else 56)
            )
            require_regex(
                repo_root,
                bioconda_meta_rel,
                rf"\({expected_sw}\s+switches\)",
                f"Bioconda meta.yaml description documents ({expected_sw} switches) for {bioconda_pin_ver}",
                errors,
            )
            require_regex(
                repo_root,
                bioconda_meta_rel,
                r"\(--compat=v1\.1\|v1\.2\|v1\.3\|off\)",
                "Bioconda meta.yaml description documents (--compat=v1.1|v1.2|v1.3|off) for 1.3.0+",
                errors,
            )
            forbid_regex(
                repo_root,
                bioconda_meta_rel,
                r"\(53\s+switches\)|\(--compat=v1\.1\|v1\.2\|off\)",
                f"{bioconda_meta_rel} must not retain stale (53 switches) or (--compat=v1.1|v1.2|off) for 1.3.0+",
                errors,
            )


def check_downstream_phases(
    repo_root: Path, version: str, phase: str, errors: list[str]
) -> None:
    ver_esc = re.escape(version)
    if phase in ("post-bioconda", "post-nfcore"):
        require_regex(
            repo_root,
            "packaging/bioconda/recipes/vardictrust/meta.yaml",
            rf'\{{%\s*set\s+version\s*=\s*"{ver_esc}"\s*%\}}',
            f"Bioconda meta.yaml version == {version}",
            errors,
        )
    if phase == "post-nfcore":
        require_regex(
            repo_root,
            "packaging/nf-core/modules/vardictrust/environment.yml",
            rf"bioconda::vardictrust={ver_esc}\b",
            f"nf-core environment.yml version == {version}",
            errors,
        )
        require_regex(
            repo_root,
            "packaging/nf-core/modules/vardictrust/tests/main.nf.test.snap",
            rf'"VARDICTRUST",\s*"vardictrust",\s*"{ver_esc}"',
            f"nf-core main.nf.test.snap version == {version}",
            errors,
            flags=re.MULTILINE | re.DOTALL,
        )


REGISTERED_INTEGRATION_TESTS: dict[str, tuple[str, ...]] = {
    "vardictrust-core": (
        "corpus_parity",
        "engine_behavior",
        "amplicon_stream_mem",
        "cram_stack",
        "audit_alloc",
        "audit_bam_alloc",
        "audit_fisher_mem",
        "cram_tls_mem",
    ),
    "vardictrust": ("cli_integration", "profile_smoke", "robustness", "version"),
}


def check_registered_integration_tests(repo_root: Path, errors: list[str]) -> bool:
    ok = True
    for pkg, registered_tuple in REGISTERED_INTEGRATION_TESTS.items():
        registered = set(registered_tuple)
        tests_dir = repo_root / "crates" / pkg / "tests"
        on_disk = (
            {p.stem for p in tests_dir.glob("*.rs")} if tests_dir.is_dir() else set()
        )
        unregistered = sorted(on_disk - registered)
        missing = sorted(registered - on_disk)
        if unregistered:
            errors.append(
                f"crates/{pkg}/tests has unregistered integration test target(s): "
                f"{unregistered} (registered: {sorted(registered)})"
            )
            ok = False
        if missing:
            errors.append(
                f"crates/{pkg}/tests is missing registered integration test target(s): "
                f"{missing} (registered: {sorted(registered)})"
            )
            ok = False
    return ok


def _count_cargo_target_tests(
    repo_root: Path,
    cargo_args: list[str],
    errors: list[str],
    *,
    use_llvm_cov: bool = False,
) -> int | None:
    cmd = (
        ["cargo", "llvm-cov", "--no-report", *cargo_args, "--", "--list"]
        if use_llvm_cov
        else ["cargo", "test", *cargo_args, "--", "--list"]
    )
    cmd_label = " ".join(cmd)
    try:
        res = subprocess.run(
            cmd,
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=False,
        )
    except OSError as exc:
        errors.append(f"{cmd_label} could not execute 'cargo': {exc}")
        return None
    if res.returncode != 0:
        errors.append(
            f"{cmd_label} failed (exit {res.returncode}): {res.stderr.strip()}"
        )
        return None
    return sum(
        1 for line in res.stdout.splitlines() if re.search(r": test$", line) is not None
    )


def check_cargo_test_counts(
    repo_root: Path, errors: list[str], *, use_llvm_cov: bool = False
) -> None:
    all_ok = check_registered_integration_tests(repo_root, errors)
    single_targets = (
        ("core_lib", ["-p", "vardictrust-core", "--lib"]),
        *(
            (tgt, ["-p", "vardictrust-core", "--test", tgt])
            for tgt in REGISTERED_INTEGRATION_TESTS["vardictrust-core"]
        ),
        ("cli_bin", ["-p", "vardictrust", "--bin", "vardictrust"]),
    )
    cli_integration_targets = REGISTERED_INTEGRATION_TESTS["vardictrust"]

    observed: dict[str, int] = {}
    for key, args in single_targets:
        cnt = _count_cargo_target_tests(
            repo_root, args, errors, use_llvm_cov=use_llvm_cov
        )
        if cnt is None:
            all_ok = False
        else:
            observed[key] = cnt

    cli_int_sum = 0
    cli_int_ok = True
    for tgt in cli_integration_targets:
        cnt = _count_cargo_target_tests(
            repo_root,
            ["-p", "vardictrust", "--test", tgt],
            errors,
            use_llvm_cov=use_llvm_cov,
        )
        if cnt is None:
            cli_int_ok = False
            all_ok = False
        else:
            cli_int_sum += cnt
    if cli_int_ok:
        observed["cli_integration"] = cli_int_sum

    if all_ok:
        observed["total_workspace"] = sum(observed.values())

    for key in (
        "core_lib",
        "corpus_parity",
        "engine_behavior",
        "amplicon_stream_mem",
        "cram_stack",
        "cli_bin",
        "cli_integration",
        "total_workspace",
    ):
        if key in observed and observed[key] != EXPECTED_TEST_COUNTS[key]:
            errors.append(
                f"Cargo test count mismatch for {key}: "
                f"expected {EXPECTED_TEST_COUNTS[key]}, "
                f"cargo --list reported {observed[key]}"
            )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Validate VarDictRust release version and evidence consistency."
    )
    parser.add_argument(
        "--version",
        default=None,
        help="Target SemVer (e.g. 1.1.0); defaults to [workspace.package].version in Cargo.toml",
    )
    parser.add_argument(
        "--phase",
        choices=VALID_PHASES,
        default="pre-tag",
        help="Release lifecycle phase to validate",
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[4],
        help="Path to VarDictRust repository root",
    )
    parser.add_argument(
        "--require-head-fingerprint",
        action="store_true",
        help="Require benchmarks/evidence/*.json fingerprints to match live HEAD engine_fingerprint.sh (used during release certification)",
    )
    parser.add_argument(
        "--verify-cargo-list",
        action="store_true",
        help="Run cargo test -- --list across workspace library, binary, and integration targets (excluding benches and doctests) to verify EXPECTED_TEST_COUNTS",
    )
    parser.add_argument(
        "--cargo-llvm-cov",
        action="store_true",
        help="Invoke cargo llvm-cov --no-report ... -- --list with --verify-cargo-list to reuse warm instrumented CI binaries",
    )
    args = parser.parse_args()

    version = args.version
    if version is None:
        cargo_toml = (args.repo_root / "Cargo.toml").read_text(encoding="utf-8")
        ver_m = re.search(
            r'^\[workspace\.package\]\s*\nversion\s*=\s*"([^"]+)"',
            cargo_toml,
            re.MULTILINE,
        )
        if not ver_m:
            print(
                "ERROR: could not read [workspace.package].version from Cargo.toml",
                file=sys.stderr,
            )
            return 2
        version = ver_m.group(1)
    elif version.startswith("v") and re.match(rf"^v{SEMVER_RE}$", version):
        version = version[1:]

    if not re.match(rf"^{SEMVER_RE}$", version):
        print(f"ERROR: invalid SemVer version {version!r}", file=sys.stderr)
        return 2

    errors: list[str] = []
    check_pre_tag_surfaces(
        args.repo_root,
        version,
        errors,
        phase=args.phase,
        require_head_fp=args.require_head_fingerprint,
    )
    check_evidence_and_fingerprints(
        args.repo_root, args.require_head_fingerprint, errors
    )
    check_downstream_phases(args.repo_root, version, args.phase, errors)
    if args.verify_cargo_list:
        check_cargo_test_counts(
            args.repo_root, errors, use_llvm_cov=args.cargo_llvm_cov
        )
    else:
        check_registered_integration_tests(args.repo_root, errors)

    if errors:
        print(
            f"RELEASE CONSISTENCY FAILED (version={version}, phase={args.phase}, {len(errors)} error(s)):",
            file=sys.stderr,
        )
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    print(
        f"RELEASE CONSISTENCY OK: version={version}, phase={args.phase} (all surfaces and 16 evidence manifests verified)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
