"""
Static and live capability introspector for VarDictRust (>=57 CompatProfile switches,
dynamic COMPAT_* discovery, >=97 CLI entries, Hotspot/Noise/Orientation models,
detached-binary live --help introspection, docs operational coverage across C01..C18,
git ancestry, and Aardvark 1.3.x check).
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass, field
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Any, Iterable, Sequence

# Support direct execution (`python3 lib/engine_introspector.py`) and `-m lib.engine_introspector`
_STUDY_ROOT_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_ROOT_DIR))

from lib._conveyor import DEFAULT_CACHE_DIR, REPO_ROOT

COMPAT_CONST_TO_TARGET: tuple[tuple[str, str], ...] = (
    ("COMPAT_VARDICTJAVA_1_8_3", "vardictjava"),
    ("COMPAT_V1_1", "v1.1"),
    ("COMPAT_V1_2", "v1.2"),
    ("COMPAT_V1_3", "v1.3"),
    ("COMPAT_OFF", "off"),
)

LIVE_HELP_REQUIRED_FLAGS: tuple[str, ...] = (
    "--pileup-sort",
    "--hotspot",
    "--orientation-bias",
    "--noise-model",
    "--methylation",
    "--preset",
    "--stats-json",
    "--tbi",
    "--csi",
)

DOCS_TO_DIFF: tuple[str, ...] = (
    "README.md",
    "docs/usage.md",
    "docs/cli-reference.md",
)

# Operational coverage contract mapping study claims C01..C18 to user-facing flags/concepts
CLAIM_OPERATIONAL_SPECS: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    ("C01", "Germline WGS (short-read)", (r"--preset\b|\bwgs\b", r"\b[Gg]ermline\b|\bWGS\b")),
    ("C02", "Germline WES (short-read)", (r"--preset\b|\bwes\b", r"\b[Ww][Ee][Ss]\b|\bexome\b")),
    ("C03", "Somatic Paired WGS (Tumor|Normal)", (r"\b[Ss]omatic\b", r"tumor\.bam\|normal\.bam|--paired-strict|\bSomaticMode\b")),
    ("C04", "Somatic Paired WES (Tumor|Normal)", (r"\b[Ss]omatic\b", r"\b[Ww][Ee][Ss]\b|\bexome\b")),
    ("C05", "Two-primer PCR Amplicon Panels (-a)", (r"-a\b|--amplicon\b", r"\b[Aa]mplicon\b")),
    ("C06", "Single-primer Extension (SPE) Amplicon (-sp)", (r"-sp\b|--amplicon-single-primer\b", r"\bQIAseq\b|\bSPE\b|single-primer")),
    ("C07", "Low-input / Adaptor-trimmed Liquid Biopsy Panels", (r"\bctDNA\b|\bctdna\b", r"--adaptor\b|--preset ctdna|\b--preset\b")),
    ("C08", "Structural Variants & Large Complex Indels (-L)", (r"\bSV\b|Structural Variant", r"-L\b|<DUP>|<DEL>")),
    ("C09", "CRISPR Editing Assays (-J/-j)", (r"\bCRISPR\b", r"-J\b|--crispr\b")),
    ("C10", "Spliced RNA-Seq Junctions (-i/--splice)", (r"\bRNA-?[Ss]eq\b|\bsplic", r"-i\b|--splice\b")),
    ("C11", "Multi-platform Short-Read Equivalence", (r"--compat=off|--compat\b", r"--preset\b|\bWGS\b")),
    ("C12", "CRAM, BGZF, Tabix/CSI, & Bounded-Memory WGS", (r"\bCRAM\b", r"--tbi\b|--csi\b|--output\b")),
    ("C13", "UMI Consensus / Duplex ctDNA (fgumi/DRAGEN/UMI-tools)", (r"\bfgumi\b|\bDRAGEN\b|\bUMI\b", r"\bctDNA\b|\bctdna\b|consensus")),
    ("C14", "FFPE Orientation-Bias Damage (--orientation-bias=learn)", (r"--orientation-bias\b|orientation-bias", r"\bFFPE\b|NetAsym|learn")),
    ("C15", "PacBio HiFi Long-Read Calling & Phasing", (r"\bhifi\b|\bHiFi\b", r"--noise-model\b|--eqx|=/?X|--preset")),
    ("C16", "Oxford Nanopore R10.4.1 Long-Read & Methylation", (r"\bont\b|\bNanopore\b", r"--methylation\b|--noise-model\b|--preset")),
    ("C17", "Short-Read Spliced RNA-Seq Variant Calling", (r"\bRNA-?[Ss]eq\b", r"spliced|splice")),
    ("C18", "Ultra-low VAF Clinical ctDNA & Hotspot Rescue", (r"--hotspot\b|builtin-solid", r"\bctDNA\b|\bctdna\b|Policy B")),
)

READONLY_FALLBACK_BIN = Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")


@dataclass(frozen=True)
class SwitchSpec:
    """Single CompatProfile switch descriptor with target activation map."""

    index: int
    name: str
    targets: dict[str, bool]


@dataclass(frozen=True)
class EngineCapabilities:
    """Structured static + live capability inventory of VarDictRust."""

    repo_root: str
    binary_path: str
    binary_version: str
    git_head: str
    is_ancestor_origin_main: bool
    is_ancestor_v1_3_0: bool
    switch_count: int
    switches: list[SwitchSpec]
    compat_target_counts: dict[str, int]
    workflow_presets: list[str]
    workflow_preset_tokens: list[str]
    config_has_pileup_sort: bool
    hotspot_sources: list[str]
    hotspot_config_fields: dict[str, str]
    hotspot_defaults: dict[str, Any]
    noise_model_config_fields: dict[str, str]
    noise_model_default_max_errp: float
    orientation_bias_modes: list[str]
    dirichlet_alpha_bio: float
    orientation_constants: dict[str, Any]
    cli_entry_count: int
    cli_option_count: int
    cli_positional_count: int
    cli_entries: list[dict[str, Any]]
    live_help_flags: dict[str, bool]
    live_help_ok: bool
    docs_operational_diff: dict[str, Any]
    aardvark_path: str
    aardvark_version: str
    aardvark_is_1_3_x: bool
    detached_binary: bool = False
    live_help_preset_tokens: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent, sort_keys=False)


# ---------------------------------------------------------------------------
# Rust source parsing helpers
# ---------------------------------------------------------------------------


def _strip_rust_comments(src: str) -> str:
    """Strip Rust // line comments and /* ... */ block comments while preserving string literals."""
    out: list[str] = []
    i = 0
    n = len(src)
    in_str = False
    while i < n:
        ch = src[i]
        if in_str:
            out.append(ch)
            if ch == "\\" and i + 1 < n:
                out.append(src[i + 1])
                i += 2
                continue
            if ch == '"':
                in_str = False
            i += 1
            continue
        if ch == '"':
            in_str = True
            out.append(ch)
            i += 1
            continue
        if ch == "/" and i + 1 < n and src[i + 1] == "/":
            i += 2
            while i < n and src[i] != "\n":
                i += 1
            continue
        if ch == "/" and i + 1 < n and src[i + 1] == "*":
            depth = 1
            i += 2
            while i < n and depth > 0:
                if src[i] == "/" and i + 1 < n and src[i + 1] == "*":
                    depth += 1
                    i += 2
                elif src[i] == "*" and i + 1 < n and src[i + 1] == "/":
                    depth -= 1
                    i += 2
                else:
                    i += 1
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def _extract_brace_block(src: str, open_idx: int) -> tuple[str, int]:
    """Return (inner_content, close_idx) for a balanced '{ ... }' starting at open_idx."""
    if open_idx >= len(src) or src[open_idx] != "{":
        raise ValueError(f"Expected '{{' at index {open_idx}")
    depth = 0
    in_str = False
    i = open_idx
    n = len(src)
    while i < n:
        ch = src[i]
        if in_str:
            if ch == "\\" and i + 1 < n:
                i += 2
                continue
            if ch == '"':
                in_str = False
            i += 1
            continue
        if ch == '"':
            in_str = True
            i += 1
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return src[open_idx + 1 : i], i
        i += 1
    raise ValueError(f"Unclosed '{{' starting at index {open_idx}")


def _extract_named_item_body(src_no_comments: str, kind: str, name: str) -> str:
    """Extract the balanced brace body of `pub <kind> <name> { ... }`."""
    m = re.search(rf"\bpub\s+{re.escape(kind)}\s+{re.escape(name)}\b[^{{]*\{{", src_no_comments)
    if not m:
        raise ValueError(f"Could not locate `pub {kind} {name}`")
    body, _ = _extract_brace_block(src_no_comments, m.end() - 1)
    return body


def _parse_enum_variants(enum_body: str) -> list[str]:
    """Extract top-level variant identifiers from a comment-stripped Rust enum body."""
    variants: list[str] = []
    depth_brace = 0
    depth_paren = 0
    depth_bracket = 0
    buf: list[str] = []

    def flush() -> None:
        raw = "".join(buf).strip()
        buf.clear()
        if not raw:
            return
        # Remove leading attributes like #[default]
        raw = re.sub(r"(#\[[^\]]*\]\s*)+", "", raw).strip()
        if not raw:
            return
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)", raw)
        if m:
            variants.append(m.group(1))

    for ch in enum_body:
        if ch == "{":
            depth_brace += 1
            buf.append(ch)
        elif ch == "}":
            depth_brace = max(0, depth_brace - 1)
            buf.append(ch)
        elif ch == "(":
            depth_paren += 1
            buf.append(ch)
        elif ch == ")":
            depth_paren = max(0, depth_paren - 1)
            buf.append(ch)
        elif ch == "[":
            depth_bracket += 1
            buf.append(ch)
        elif ch == "]":
            depth_bracket = max(0, depth_bracket - 1)
            buf.append(ch)
        elif ch == "," and depth_brace == 0 and depth_paren == 0 and depth_bracket == 0:
            flush()
        else:
            buf.append(ch)
    flush()
    return variants


def _parse_struct_fields(struct_body: str) -> dict[str, str]:
    """Extract top-level `field_name: Type` pairs from a comment-stripped Rust struct body."""
    fields: dict[str, str] = {}
    depth_angle = 0
    depth_paren = 0
    depth_bracket = 0
    depth_brace = 0
    buf: list[str] = []

    def flush() -> None:
        raw = "".join(buf).strip()
        buf.clear()
        if not raw:
            return
        raw = re.sub(r"(#\[[^\]]*\]\s*)+", "", raw).strip()
        m = re.match(r"^(?:pub(?:\([^)]*\))?\s+)?([A-Za-z_][A-Za-z0-9_]*)\s*:\s*(.+)$", raw, re.DOTALL)
        if m:
            fname = m.group(1)
            ftype = re.sub(r"\s+", " ", m.group(2).strip())
            fields[fname] = ftype

    for ch in struct_body:
        if ch == "<":
            depth_angle += 1
            buf.append(ch)
        elif ch == ">":
            depth_angle = max(0, depth_angle - 1)
            buf.append(ch)
        elif ch == "(":
            depth_paren += 1
            buf.append(ch)
        elif ch == ")":
            depth_paren = max(0, depth_paren - 1)
            buf.append(ch)
        elif ch == "[":
            depth_bracket += 1
            buf.append(ch)
        elif ch == "]":
            depth_bracket = max(0, depth_bracket - 1)
            buf.append(ch)
        elif ch == "{":
            depth_brace += 1
            buf.append(ch)
        elif ch == "}":
            depth_brace = max(0, depth_brace - 1)
            buf.append(ch)
        elif (
            ch == ","
            and depth_angle == 0
            and depth_paren == 0
            and depth_bracket == 0
            and depth_brace == 0
        ):
            flush()
        else:
            buf.append(ch)
    flush()
    return fields


def _parse_rust_float_const(src_no_comments: str, const_name: str) -> float:
    m = re.search(
        rf"\bpub\s+const\s+{re.escape(const_name)}\s*:\s*f64\s*=\s*([0-9_]+(?:\.[0-9_]+)?(?:[eE][+-]?[0-9_]+)?)",
        src_no_comments,
    )
    if not m:
        raise ValueError(f"Could not parse float constant {const_name}")
    return float(m.group(1).replace("_", ""))


def _parse_rust_int_const(src_no_comments: str, const_name: str) -> int:
    m = re.search(
        rf"\bpub\s+const\s+{re.escape(const_name)}\s*:\s*(?:usize|i32|u32|i64|u64)\s*=\s*([0-9_]+)",
        src_no_comments,
    )
    if not m:
        raise ValueError(f"Could not parse integer constant {const_name}")
    return int(m.group(1).replace("_", ""))


def _compat_const_to_target_label(const_name: str) -> str:
    """Map Rust `COMPAT_*` constant names dynamically to CLI target labels."""
    if const_name == "COMPAT_VARDICTJAVA_1_8_3":
        return "vardictjava"
    if const_name == "COMPAT_OFF":
        return "off"
    ver_m = re.match(r"^COMPAT_V(\d+)_(\d+)(?:_(\d+))?$", const_name)
    if ver_m:
        parts = [g for g in ver_m.groups() if g is not None]
        return "v" + ".".join(parts)
    if const_name.startswith("COMPAT_"):
        return const_name[len("COMPAT_") :].lower().replace("_", "-")
    return const_name.lower().replace("_", "-")


def _compat_target_sort_key(const_name: str, target_label: str) -> tuple[int, tuple[int, ...], str]:
    if target_label == "vardictjava":
        return (0, (), target_label)
    if target_label == "off":
        return (3, (), target_label)
    ver_m = re.match(r"^v(\d+)\.(\d+)(?:\.(\d+))?$", target_label)
    if ver_m:
        nums = tuple(int(g) for g in ver_m.groups() if g is not None)
        return (1, nums, target_label)
    return (2, (), const_name)


def discover_compat_targets(raw_const_names: Iterable[str]) -> list[tuple[str, str]]:
    """Return canonically ordered `(CONST_NAME, target_label)` pairs for all discovered `COMPAT_*` constants."""
    pairs = [(name, _compat_const_to_target_label(name)) for name in raw_const_names]
    pairs.sort(key=lambda pair: _compat_target_sort_key(pair[0], pair[1]))
    return pairs


def _enum_variant_to_cli_token(variant: str) -> str:
    return re.sub(r"([a-z0-9])([A-Z])", r"\1-\2", variant).lower()


def _cli_token_to_enum_variant(token: str) -> str:
    parts = [p for p in re.split(r"[-_]+", token.strip()) if p]
    return "".join(p[:1].upper() + p[1:].lower() for p in parts)


def parse_live_help_presets(help_text: str) -> list[str]:
    """Extract `--preset` values advertised in live `vardictrust --help` output."""
    lines = help_text.splitlines()
    block_lines: list[str] = []
    collecting = False
    for line in lines:
        if not collecting:
            if re.match(r"^\s*--preset\b", line):
                collecting = True
                block_lines.append(line)
            continue
        if not line.strip():
            break
        if re.match(r"^\s{1,6}(?:-[A-Za-z0-9]|--[A-Za-z0-9])", line):
            break
        block_lines.append(line)

    if not block_lines:
        return []

    block = " ".join(s.strip() for s in block_lines)
    tokens: list[str] = []

    pv_m = re.search(r"\[possible values:\s*([^\]]+)\]", block, re.IGNORECASE)
    if pv_m:
        for raw in pv_m.group(1).split(","):
            tok = raw.strip().strip("'\"`").lower()
            if tok and re.match(r"^[a-z0-9][a-z0-9_-]*$", tok) and tok not in tokens:
                tokens.append(tok)
        if tokens:
            return tokens

    paren_m = re.search(r"preset\s*\(([^)]+)\)", block, re.IGNORECASE)
    if paren_m:
        for q_m in re.finditer(r"'([a-z0-9][a-z0-9_-]*)'", paren_m.group(1), re.IGNORECASE):
            tok = q_m.group(1).lower()
            if tok not in tokens:
                tokens.append(tok)
    return tokens


def parse_live_help_cli_flags(help_text: str) -> list[dict[str, Any]]:
    """Extract CLI options and positional BED entry from live `vardictrust --help` output."""
    entries: list[dict[str, Any]] = []
    for line in help_text.splitlines():
        m = re.match(r"^\s{1,8}(-[A-Za-z0-9](?:,\s*--[A-Za-z0-9-]+)?|--[A-Za-z0-9-]+)", line)
        if not m:
            continue
        spec = m.group(1)
        shorts = re.findall(r"(?<!-)(-[A-Za-z0-9])\b", spec)
        longs = re.findall(r"(--[A-Za-z0-9-]+)", spec)
        if not shorts and not longs:
            continue
        field_name = (longs[0].lstrip("-") if longs else shorts[0].lstrip("-")).replace("-", "_")
        entries.append(
            {
                "field_name": field_name,
                "shorts": shorts,
                "longs": longs,
                "is_positional": False,
            }
        )
    if re.search(r"\[BED\]", help_text):
        entries.append(
            {
                "field_name": "bed",
                "shorts": [],
                "longs": [],
                "is_positional": True,
            }
        )
    return entries


def _read_cargo_workspace_version(repo_root: Path) -> str:
    cargo_toml = repo_root / "Cargo.toml"
    if not cargo_toml.is_file():
        return ""
    text = cargo_toml.read_text(encoding="utf-8")
    m = re.search(r'^\s*version\s*=\s*"([^"]+)"', text, re.MULTILINE)
    return m.group(1).strip() if m else ""


def _extract_semver(raw: str) -> str:
    m = re.search(r"(\d+\.\d+\.\d+(?:[-+][A-Za-z0-9._-]+)?)", raw or "")
    return m.group(1) if m else ""


def parse_compat_profiles(config_rs_text: str) -> tuple[list[SwitchSpec], dict[str, int]]:
    """
    Parse CompatProfile::all_switches() and dynamically discover ALL `COMPAT_*`
    profile constants from crates/vardictrust-core/src/config.rs, resolving Rust
    struct-update inheritance (`..COMPAT_OFF`, `..COMPAT_V1_2`, etc.) BEFORE
    applying explicit field overrides.
    """
    clean = _strip_rust_comments(config_rs_text)

    # 1. Extract canonical switch ordering from CompatProfile::all_switches()
    fn_m = re.search(r"\bpub\s+fn\s+all_switches\s*\(\s*\)[^{]*\{", clean)
    if not fn_m:
        raise ValueError("Could not locate `pub fn all_switches()` in config.rs")
    fn_body, _ = _extract_brace_block(clean, fn_m.end() - 1)

    raw_switches: list[tuple[int, str]] = []
    for sw_m in re.finditer(
        r"CompatSwitchSpec\s*\{\s*index\s*:\s*(\d+)\s*,\s*name\s*:\s*\"([A-Za-z0-9_]+)\"",
        fn_body,
        re.DOTALL,
    ):
        raw_switches.append((int(sw_m.group(1)), sw_m.group(2)))

    if not raw_switches:
        raise ValueError("No CompatSwitchSpec entries found in CompatProfile::all_switches()")

    expected_count_m = re.search(r"\bpub\s+const\s+COMPAT_SWITCH_COUNT\s*:\s*usize\s*=\s*(\d+)\s*;", clean)
    if expected_count_m:
        declared_count = int(expected_count_m.group(1))
        if len(raw_switches) != declared_count:
            raise ValueError(
                f"Switch count mismatch: parsed {len(raw_switches)} in all_switches() vs COMPAT_SWITCH_COUNT={declared_count}"
            )

    expected_indices = list(range(len(raw_switches)))
    actual_indices = [idx for idx, _ in raw_switches]
    if actual_indices != expected_indices:
        raise ValueError(f"Non-canonical switch indices in all_switches(): {actual_indices}")

    # 2. Dynamically discover ALL pub const COMPAT_* : CompatProfile constants
    raw_consts: dict[str, tuple[str | None, dict[str, bool]]] = {}
    const_pattern = re.compile(
        r"\bpub\s+const\s+(COMPAT_[A-Z0-9_]+)\s*:\s*CompatProfile\s*=\s*CompatProfile\s*\{"
    )
    for cm in const_pattern.finditer(clean):
        const_name = cm.group(1)
        body, _ = _extract_brace_block(clean, cm.end() - 1)
        base_m = re.search(r"\.\.\s*([A-Z0-9_]+)\b", body)
        base_name = base_m.group(1) if base_m else None
        overrides: dict[str, bool] = {}
        for fm in re.finditer(r"\b([a-z][A-Za-z0-9_]*)\s*:\s*(true|false)\b", body):
            overrides[fm.group(1)] = fm.group(2) == "true"
        raw_consts[const_name] = (base_name, overrides)

    if not raw_consts:
        raise ValueError("No `pub const COMPAT_* : CompatProfile` definitions found in config.rs")

    discovered_targets = discover_compat_targets(raw_consts.keys())

    # 3. Resolve struct-update inheritance recursively BEFORE applying explicit overrides
    resolved_cache: dict[str, dict[str, bool]] = {}

    def resolve_const(const_name: str, stack: set[str]) -> dict[str, bool]:
        if const_name in resolved_cache:
            return resolved_cache[const_name]
        if const_name not in raw_consts:
            raise ValueError(f"Unknown CompatProfile constant referenced in struct update: {const_name}")
        if const_name in stack:
            raise ValueError(f"Cyclic CompatProfile struct-update inheritance involving {const_name}")
        stack.add(const_name)
        base_name, overrides = raw_consts[const_name]
        merged: dict[str, bool] = {}
        if base_name is not None:
            merged.update(resolve_const(base_name, stack))
        merged.update(overrides)
        stack.remove(const_name)
        resolved_cache[const_name] = merged
        return merged

    resolved_by_target: dict[str, dict[str, bool]] = {}
    for const_name, target_label in discovered_targets:
        resolved_by_target[target_label] = resolve_const(const_name, set())

    switches: list[SwitchSpec] = []
    for idx, sw_name in raw_switches:
        targets: dict[str, bool] = {}
        for _, target_label in discovered_targets:
            prof = resolved_by_target[target_label]
            if sw_name not in prof:
                raise ValueError(
                    f"Switch {sw_name!r} unresolved in CompatProfile target {target_label!r}"
                )
            targets[target_label] = prof[sw_name]
        switches.append(SwitchSpec(index=idx, name=sw_name, targets=targets))

    target_counts = {
        target_label: sum(1 for sw in switches if sw.targets[target_label])
        for _, target_label in discovered_targets
    }
    return switches, target_counts


def parse_cli_entries(cli_rs_text: str) -> list[dict[str, Any]]:
    """
    Parse all fields of `pub struct Cli` in crates/vardictrust/src/cli.rs using
    the exact contract verified by check_release_consistency.py (96 options + 1 positional bed = 97).
    """
    struct_m = re.search(r"pub struct Cli \{(.*?)\n\}", cli_rs_text, re.DOTALL)
    if not struct_m:
        raise ValueError("Could not locate `pub struct Cli` in crates/vardictrust/src/cli.rs")

    cli_body = re.sub(r"^\s*//[^\n]*$", "", struct_m.group(1), flags=re.MULTILINE)
    field_matches = re.findall(
        r"^(?:\s*(#\[arg\((?:[^\[\]]|\[[^\]]*\])*?\)\])\s*\n)?\s{4}(?:pub\s+)?([A-Za-z0-9_]+)\s*:",
        cli_body,
        re.MULTILINE | re.DOTALL,
    )
    entries: list[dict[str, Any]] = []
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
        is_positional = not shorts_list and not longs_list
        entries.append(
            {
                "field_name": field_name,
                "shorts": shorts_list,
                "longs": longs_list,
                "is_positional": is_positional,
            }
        )
    return entries


def _resolve_binary_path(repo_root: Path, bin_path: Path | None) -> Path:
    if bin_path is not None:
        return Path(bin_path).resolve()
    cache_root = Path(os.environ.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)))
    candidates = (
        cache_root / "cargo-target" / "release" / "vardictrust",
        repo_root / "target" / "release" / "vardictrust",
        READONLY_FALLBACK_BIN,
    )
    for cand in candidates:
        if cand.is_file():
            return cand.resolve()
    return candidates[-1]


def _diff_docs_operational_coverage(repo_root: Path) -> dict[str, Any]:
    doc_texts: dict[str, str] = {}
    for rel_doc in DOCS_TO_DIFF:
        p = repo_root / rel_doc
        doc_texts[rel_doc] = p.read_text(encoding="utf-8") if p.is_file() else ""

    claims_report: dict[str, Any] = {}
    gaps_by_doc: dict[str, list[str]] = {rel_doc: [] for rel_doc in DOCS_TO_DIFF}

    for claim_id, modality, patterns in CLAIM_OPERATIONAL_SPECS:
        per_doc: dict[str, Any] = {}
        for rel_doc in DOCS_TO_DIFF:
            text = doc_texts[rel_doc]
            matched = [pat for pat in patterns if re.search(pat, text)]
            missing = [pat for pat in patterns if pat not in matched]
            covered = len(missing) == 0
            per_doc[rel_doc] = {
                "covered": covered,
                "matched_count": len(matched),
                "total_checks": len(patterns),
                "missing_patterns": missing,
            }
            if not covered:
                gaps_by_doc[rel_doc].append(claim_id)
        claims_report[claim_id] = {
            "modality": modality,
            "docs": per_doc,
            "covered_in_any": any(per_doc[d]["covered"] for d in DOCS_TO_DIFF),
            "covered_in_all": all(per_doc[d]["covered"] for d in DOCS_TO_DIFF),
        }

    return {
        "docs_checked": list(DOCS_TO_DIFF),
        "claims": claims_report,
        "gaps_by_doc": gaps_by_doc,
        "covered_in_any_count": sum(1 for c in claims_report.values() if c["covered_in_any"]),
        "covered_in_all_count": sum(1 for c in claims_report.values() if c["covered_in_all"]),
    }


def _check_git_ancestry(repo_root: Path) -> tuple[str, bool, bool]:
    head_res = subprocess.run(
        ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    git_head = head_res.stdout.strip() if head_res.returncode == 0 else ""

    def is_ancestor(ref: str) -> bool:
        res = subprocess.run(
            ["git", "-C", str(repo_root), "merge-base", "--is-ancestor", ref, "HEAD"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        return res.returncode == 0

    return git_head, is_ancestor("origin/main"), is_ancestor("v1.3.0")


def _check_aardvark() -> tuple[str, str, bool]:
    cache_root = Path(os.environ.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)))
    aardvark_bin = cache_root / "conda-cli" / "bin" / "aardvark"
    if not aardvark_bin.is_file():
        return str(aardvark_bin), "", False
    res = subprocess.run(
        [str(aardvark_bin), "--version"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    combined = (res.stdout + "\n" + res.stderr).strip()
    m = re.search(r"(\d+\.\d+\.\d+(?:[-+][A-Za-z0-9._-]+)?)", combined)
    ver = m.group(1) if m else combined
    return str(aardvark_bin), ver, (res.returncode == 0 and ver.startswith("1.3."))


def introspect_main_head(
    repo_root: Path | str | None,
    bin_path: Path | str | None = None,
    *,
    allow_detached_bin: bool = False,
) -> EngineCapabilities:
    """
    Introspect VarDictRust source tree, live binary --help, docs coverage, git ancestry,
    and aardvark. When `allow_detached_bin=True`, permits introspecting a candidate binary
    whose version or source tree differs from `repo_root` (merging live `--help` presets
    and supporting source-less detached binaries).
    """
    root = Path(repo_root).resolve() if repo_root is not None else REPO_ROOT.resolve()
    resolved_bin = _resolve_binary_path(root, Path(bin_path) if bin_path is not None else None)

    # Probe live binary --help & --version first so detached-binary validation is fail-closed
    live_help_flags: dict[str, bool] = {flag: False for flag in LIVE_HELP_REQUIRED_FLAGS}
    live_help_preset_tokens: list[str] = []
    help_text = ""
    binary_version = ""
    if resolved_bin.is_file():
        help_res = subprocess.run(
            [str(resolved_bin), "--help"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        help_text = help_res.stdout + "\n" + help_res.stderr
        if help_res.returncode == 0:
            for flag in LIVE_HELP_REQUIRED_FLAGS:
                live_help_flags[flag] = bool(
                    re.search(rf"(?<!\S){re.escape(flag)}(?=[=\[\s,]|$)", help_text)
                )
            live_help_preset_tokens = parse_live_help_presets(help_text)
        ver_res = subprocess.run(
            [str(resolved_bin), "--version"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        if ver_res.returncode == 0:
            first_line = ver_res.stdout.strip().splitlines()[0] if ver_res.stdout.strip() else ""
            binary_version = first_line
    live_help_ok = all(live_help_flags.values())

    config_path = root / "crates" / "vardictrust-core" / "src" / "config.rs"
    cli_path = root / "crates" / "vardictrust" / "src" / "cli.rs"
    has_rust_sources = config_path.is_file() and cli_path.is_file()
    git_head, is_anc_main, is_anc_v130 = _check_git_ancestry(root)
    aardvark_path, aardvark_version, aardvark_ok = _check_aardvark()

    if not has_rust_sources:
        if not allow_detached_bin:
            raise FileNotFoundError(
                f"Rust source tree missing under {root} ({config_path}); "
                "pass --allow-detached-bin to introspect a detached candidate binary"
            )
        if not resolved_bin.is_file():
            raise FileNotFoundError(f"Detached binary not found: {resolved_bin}")
        cli_entries = parse_live_help_cli_flags(help_text)
        cli_positional_count = sum(1 for e in cli_entries if e["is_positional"])
        cli_option_count = len(cli_entries) - cli_positional_count
        return EngineCapabilities(
            repo_root=str(root),
            binary_path=str(resolved_bin),
            binary_version=binary_version,
            git_head=git_head,
            is_ancestor_origin_main=is_anc_main,
            is_ancestor_v1_3_0=is_anc_v130,
            switch_count=0,
            switches=[],
            compat_target_counts={},
            workflow_presets=[_cli_token_to_enum_variant(t) for t in live_help_preset_tokens],
            workflow_preset_tokens=list(live_help_preset_tokens),
            config_has_pileup_sort=bool(live_help_flags.get("--pileup-sort")),
            hotspot_sources=[],
            hotspot_config_fields={},
            hotspot_defaults={},
            noise_model_config_fields={},
            noise_model_default_max_errp=0.0,
            orientation_bias_modes=[],
            dirichlet_alpha_bio=0.0,
            orientation_constants={},
            cli_entry_count=len(cli_entries),
            cli_option_count=cli_option_count,
            cli_positional_count=cli_positional_count,
            cli_entries=cli_entries,
            live_help_flags=live_help_flags,
            live_help_ok=live_help_ok,
            docs_operational_diff=_diff_docs_operational_coverage(root),
            aardvark_path=aardvark_path,
            aardvark_version=aardvark_version,
            aardvark_is_1_3_x=aardvark_ok,
            detached_binary=True,
            live_help_preset_tokens=live_help_preset_tokens,
        )

    repo_cargo_version = _read_cargo_workspace_version(root)
    bin_semver = _extract_semver(binary_version)
    version_mismatch = bool(repo_cargo_version and bin_semver and bin_semver != repo_cargo_version)
    if version_mismatch and not allow_detached_bin:
        raise ValueError(
            f"Binary version {bin_semver!r} ({resolved_bin}) does not match repo Cargo.toml "
            f"version {repo_cargo_version!r} ({root}); pass --allow-detached-bin to introspect "
            "a detached candidate binary"
        )

    # 1. config.rs: >=57 switches, dynamic COMPAT_* profiles, WorkflowPreset, Config::pileup_sort
    config_rs = config_path.read_text(encoding="utf-8")
    switches, compat_target_counts = parse_compat_profiles(config_rs)
    config_clean = _strip_rust_comments(config_rs)
    workflow_presets = _parse_enum_variants(_extract_named_item_body(config_clean, "enum", "WorkflowPreset"))
    workflow_preset_tokens = [_enum_variant_to_cli_token(v) for v in workflow_presets]
    detached_binary = version_mismatch
    if allow_detached_bin and live_help_preset_tokens:
        for tok in live_help_preset_tokens:
            if tok not in workflow_preset_tokens:
                workflow_preset_tokens.append(tok)
                workflow_presets.append(_cli_token_to_enum_variant(tok))
                detached_binary = True
    config_fields = _parse_struct_fields(_extract_named_item_body(config_clean, "struct", "Config"))
    config_has_pileup_sort = "pileup_sort" in config_fields

    # 2. hotspot.rs: HotspotSource + HotspotConfig
    hotspot_rs = (root / "crates" / "vardictrust-core" / "src" / "hotspot.rs").read_text(encoding="utf-8")
    hotspot_clean = _strip_rust_comments(hotspot_rs)
    hotspot_sources = _parse_enum_variants(_extract_named_item_body(hotspot_clean, "enum", "HotspotSource"))
    hotspot_config_fields = _parse_struct_fields(
        _extract_named_item_body(hotspot_clean, "struct", "HotspotConfig")
    )
    hotspot_defaults = {
        "min_af": _parse_rust_float_const(hotspot_clean, "DEFAULT_HOTSPOT_MIN_AF"),
        "duplex_min_vd": _parse_rust_int_const(hotspot_clean, "DEFAULT_HOTSPOT_DUPLEX_MIN_VD"),
        "simplex_min_vd": _parse_rust_int_const(hotspot_clean, "DEFAULT_HOTSPOT_SIMPLEX_MIN_VD"),
    }

    # 3. noise.rs: NoiseModelConfig
    noise_rs = (root / "crates" / "vardictrust-core" / "src" / "noise.rs").read_text(encoding="utf-8")
    noise_clean = _strip_rust_comments(noise_rs)
    noise_model_config_fields = _parse_struct_fields(
        _extract_named_item_body(noise_clean, "struct", "NoiseModelConfig")
    )
    noise_model_default_max_errp = _parse_rust_float_const(noise_clean, "DEFAULT_NOISE_MAX_ERRP")

    # 4. orientation.rs: OrientationBiasMode + DIRICHLET_ALPHA_BIO
    orient_rs = (root / "crates" / "vardictrust-core" / "src" / "orientation.rs").read_text(encoding="utf-8")
    orient_clean = _strip_rust_comments(orient_rs)
    orientation_bias_modes = _parse_enum_variants(
        _extract_named_item_body(orient_clean, "enum", "OrientationBiasMode")
    )
    dirichlet_alpha_bio = _parse_rust_float_const(orient_clean, "DIRICHLET_ALPHA_BIO")
    orientation_constants = {
        "dirichlet_alpha_bio": dirichlet_alpha_bio,
        "dirichlet_alpha_f1": _parse_rust_float_const(orient_clean, "DIRICHLET_ALPHA_F1"),
        "dirichlet_alpha_f2": _parse_rust_float_const(orient_clean, "DIRICHLET_ALPHA_F2"),
        "em_iterations": _parse_rust_int_const(orient_clean, "EM_ITERATIONS"),
        "default_learned_max_fdr": _parse_rust_float_const(orient_clean, "DEFAULT_LEARNED_MAX_FDR"),
    }

    # 5. cli.rs: >=97 CLI entries (>=96 options + 1 positional bed)
    cli_rs = cli_path.read_text(encoding="utf-8")
    cli_entries = parse_cli_entries(cli_rs)
    cli_positional_count = sum(1 for e in cli_entries if e["is_positional"])
    cli_option_count = len(cli_entries) - cli_positional_count

    # 6. Docs operational coverage diff across C01..C18
    docs_diff = _diff_docs_operational_coverage(root)

    return EngineCapabilities(
        repo_root=str(root),
        binary_path=str(resolved_bin),
        binary_version=binary_version,
        git_head=git_head,
        is_ancestor_origin_main=is_anc_main,
        is_ancestor_v1_3_0=is_anc_v130,
        switch_count=len(switches),
        switches=switches,
        compat_target_counts=compat_target_counts,
        workflow_presets=workflow_presets,
        workflow_preset_tokens=workflow_preset_tokens,
        config_has_pileup_sort=config_has_pileup_sort,
        hotspot_sources=hotspot_sources,
        hotspot_config_fields=hotspot_config_fields,
        hotspot_defaults=hotspot_defaults,
        noise_model_config_fields=noise_model_config_fields,
        noise_model_default_max_errp=noise_model_default_max_errp,
        orientation_bias_modes=orientation_bias_modes,
        dirichlet_alpha_bio=dirichlet_alpha_bio,
        orientation_constants=orientation_constants,
        cli_entry_count=len(cli_entries),
        cli_option_count=cli_option_count,
        cli_positional_count=cli_positional_count,
        cli_entries=cli_entries,
        live_help_flags=live_help_flags,
        live_help_ok=live_help_ok,
        docs_operational_diff=docs_diff,
        aardvark_path=aardvark_path,
        aardvark_version=aardvark_version,
        aardvark_is_1_3_x=aardvark_ok,
        detached_binary=detached_binary,
        live_help_preset_tokens=live_help_preset_tokens,
    )


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Introspect VarDictRust (>=57 switches / >=97 CLI entries) engine capabilities to JSON."
    )
    p.add_argument("--out", required=True, help="Output JSON file path.")
    p.add_argument(
        "--repo-root",
        default=str(REPO_ROOT),
        help="Path to VarDictRust repository root (default: active worktree).",
    )
    p.add_argument(
        "--bin",
        dest="bin_path",
        default=None,
        help="Optional explicit path to vardictrust release binary.",
    )
    p.add_argument(
        "--allow-detached-bin",
        action="store_true",
        help="Allow introspecting a candidate binary whose version/source tree differs from --repo-root.",
    )
    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_arg_parser().parse_args(list(argv) if argv is not None else None)
    caps = introspect_main_head(
        args.repo_root,
        bin_path=args.bin_path,
        allow_detached_bin=bool(args.allow_detached_bin),
    )
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(caps.to_json() + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
