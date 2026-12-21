#!/usr/bin/env python3
"""
Plane 2A Claim-Shard Pre-Computer (`lib/run_claim_shard.py`):
- `precompute_claim_shard(claim_id: str, results_dir: Path, cache_dir: Path) -> Path`
- `__main__` CLI: `--claim`, `--results-dir`, `--cache-dir`, `--lock-held`
- Enforces bounded DuckDB (`open_bounded_duckdb(cache_dir, worker_id=claim_id, mem_mb=512, threads=2)`)
  and zero-spill `MPLCONFIGDIR` strictly under `$CACHE/tmp`.
- Reads pre-computed Plane 1 Aardvark `.tsv`s and Forensics Parquets with ZERO `aardvark`
  subprocess invocations.
- Renders top discordant locus pileups (REG -> FN -> IMP -> FP) via `render_locus_pileup`.
- Emits `$CACHE/shards/{claim_id}_digest.md` strictly <= 2048 UTF-8 bytes plus a compact
  machine-readable `$CACHE/shards/{claim_id}_shard.json` receipt.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import sys
from typing import Any, Sequence

# Support direct execution (`python3 lib/run_claim_shard.py`) as well as `-m lib.run_claim_shard`
_STUDY_ROOT_DIR = Path(__file__).resolve().parent.parent
if str(_STUDY_ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(_STUDY_ROOT_DIR))

import pyarrow as pa

from lib._conveyor import (
    DEFAULT_CACHE_DIR,
    resolve_cache_paths,
    validate_media_backups_path,
)
from lib.ceiling_estimator import (
    DEFAULT_DUCKDB_MEM_MB,
    DEFAULT_DUCKDB_THREADS,
    open_bounded_duckdb,
)
from lib.confusion_eval import parse_aardvark_summary_tsv
from lib.render_pileup import render_locus_pileup
from lib.resource_governor import acquire_study_compute_lock

MAX_DIGEST_BYTES = 2048
DEFAULT_MAX_PILEUPS = 3
CLAIM_ID_RE = re.compile(r"^(?:C(?:0[1-9]|1[0-8])|HPC(?:-[1-9][a-c]?)?)$")
_DATASET_ID_RE = re.compile(r"(C(?:0[1-9]|1[0-8])-D[1-4]|HPC-[1-9][a-c]?)")
_ARM_ID_RE = re.compile(
    r"(Arm_[A-Za-z0-9_-]+|SubArm_[A-Za-z0-9_-]+|UC-\d+_[A-Za-z0-9_-]+|L[012]_[A-Za-z0-9_-]+)"
)
_SAFE_TOKEN_RE = re.compile(r"[^A-Za-z0-9._-]+")
_MANIFEST_REF_INDEX_CACHE: dict[str, tuple[dict[str, str], dict[str, str], dict[str, str]]] = {}


def _sql_quote(val: str) -> str:
    return "'" + val.replace("'", "''") + "'"


def _validate_claim_id(claim_id: str) -> str:
    cid = str(claim_id or "").strip()
    if not CLAIM_ID_RE.fullmatch(cid):
        raise ValueError(
            f"Invalid claim_id {claim_id!r}; expected C01..C18 or HPC[-1..9[a-c]]"
        )
    return cid


def _configure_tmp_mpl(study_root: Path) -> Path:
    """Force MPLCONFIGDIR strictly inside `$CACHE/tmp` with zero root-disk spill."""
    mpl_dir = validate_media_backups_path(
        study_root / "tmp" / "mplconfig",
        label="MPLCONFIGDIR",
    )
    mpl_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(mpl_dir)
    return mpl_dir


def _matches_claim_path(claim_id: str, path: Path, results_root: Path) -> bool:
    if results_root.name == claim_id:
        return True
    try:
        rel = path.relative_to(results_root)
    except ValueError:
        rel = path
    pattern = re.compile(rf"(?<![A-Za-z0-9]){re.escape(claim_id)}(?:[-_.]|$|D\d)")
    return any(bool(pattern.search(part)) for part in rel.parts)


def _discover_claim_files(claim_id: str, results_dir: Path, glob_pat: str) -> list[Path]:
    if not results_dir.is_dir():
        return []
    matched = [
        p
        for p in sorted(results_dir.rglob(glob_pat))
        if p.is_file() and _matches_claim_path(claim_id, p, results_dir)
    ]
    return matched


def _infer_dataset_and_arm(claim_id: str, path: Path) -> tuple[str, str]:
    path_str = str(path)
    ds_m = _DATASET_ID_RE.search(path_str)
    dataset_id = ds_m.group(1) if ds_m else claim_id

    arm_m = _ARM_ID_RE.search(path.name) or _ARM_ID_RE.search(path_str)
    if arm_m:
        arm_id = arm_m.group(1)
    else:
        stem = path.name
        for suf in (".summary.tsv", ".phase_summary.tsv", ".tsv"):
            if stem.endswith(suf):
                stem = stem[: -len(suf)]
                break
        arm_id = stem or "unknown"
    return dataset_id, arm_id


_AARDVARK_METRIC_KEYS: frozenset[str] = frozenset(
    {
        "truth_tp",
        "truth_fn",
        "query_tp",
        "query_fp",
        "metric_f1",
        "switchflips",
        "switches",
        "flips",
        "het_phased",
    }
)


def _aggregate_aardvark_tsvs_duckdb(
    con: Any,
    claim_id: str,
    tsv_paths: Sequence[Path],
) -> tuple[list[dict[str, Any]], int]:
    """
    Parse pre-computed Plane 1 Aardvark `.tsv` files in-process (0 `aardvark` subprocesses)
    and aggregate via bounded DuckDB SQL.
    """
    flat_rows: list[dict[str, Any]] = []
    tsvs_with_rows = 0

    for tsv_p in tsv_paths:
        parsed = parse_aardvark_summary_tsv(tsv_p)
        if not parsed or not any(_AARDVARK_METRIC_KEYS.intersection(r.keys()) for r in parsed):
            continue
        tsvs_with_rows += 1
        ds_id, arm_id = _infer_dataset_and_arm(claim_id, tsv_p)
        for r in parsed:
            flat_rows.append(
                {
                    "dataset_id": str(r.get("dataset_id") or ds_id),
                    "arm_id": str(r.get("arm_id") or arm_id),
                    "comparison": str(r.get("comparison") or "GT"),
                    "region_label": str(r.get("region_label") or "ALL"),
                    "variant_type": str(r.get("variant_type") or "ALL"),
                    "truth_tp": int(r.get("truth_tp") or 0),
                    "truth_fn": int(r.get("truth_fn") or 0),
                    "query_tp": int(r.get("query_tp") or 0),
                    "query_fp": int(r.get("query_fp") or 0),
                    "source_file": tsv_p.name,
                }
            )

    if not flat_rows:
        return [], tsvs_with_rows

    schema = pa.schema(
        [
            ("dataset_id", pa.string()),
            ("arm_id", pa.string()),
            ("comparison", pa.string()),
            ("region_label", pa.string()),
            ("variant_type", pa.string()),
            ("truth_tp", pa.int64()),
            ("truth_fn", pa.int64()),
            ("query_tp", pa.int64()),
            ("query_fp", pa.int64()),
            ("source_file", pa.string()),
        ]
    )
    cols_dict = {f.name: [row[f.name] for row in flat_rows] for f in schema}
    arrow_tbl = pa.Table.from_pydict(cols_dict, schema=schema)
    con.register("_plane1_aardvark_rows", arrow_tbl)
    try:
        has_gt_all = bool(
            con.execute(
                "SELECT COUNT(*) FROM _plane1_aardvark_rows "
                "WHERE comparison = 'GT' AND region_label = 'ALL'"
            ).fetchall()[0][0]
        )
        where_clause = (
            "WHERE comparison = 'GT' AND region_label = 'ALL'"
            if has_gt_all
            else ""
        )
        sql = f"""
            SELECT
                dataset_id,
                arm_id,
                variant_type,
                CAST(SUM(truth_tp) AS BIGINT) AS truth_tp,
                CAST(SUM(truth_fn) AS BIGINT) AS truth_fn,
                CAST(SUM(query_tp) AS BIGINT) AS query_tp,
                CAST(SUM(query_fp) AS BIGINT) AS query_fp
            FROM _plane1_aardvark_rows
            {where_clause}
            GROUP BY dataset_id, arm_id, variant_type
            ORDER BY
                dataset_id ASC,
                arm_id ASC,
                CASE variant_type
                    WHEN 'ALL' THEN 0
                    WHEN 'Snv' THEN 1
                    WHEN 'JointIndel' THEN 2
                    WHEN 'Insertion' THEN 3
                    WHEN 'Deletion' THEN 4
                    ELSE 5
                END ASC,
                variant_type ASC
        """
        agg_rows: list[dict[str, Any]] = []
        for ds_id, arm_id, vtype, t_tp, t_fn, q_tp, q_fp in con.execute(sql).fetchall():
            prec = float(q_tp) / float(q_tp + q_fp) if (q_tp + q_fp) > 0 else 0.0
            rec = float(t_tp) / float(t_tp + t_fn) if (t_tp + t_fn) > 0 else 0.0
            f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0.0 else 0.0
            agg_rows.append(
                {
                    "dataset_id": str(ds_id),
                    "arm_id": str(arm_id),
                    "variant_type": str(vtype),
                    "truth_tp": int(t_tp),
                    "truth_fn": int(t_fn),
                    "query_tp": int(q_tp),
                    "query_fp": int(q_fp),
                    "precision": prec,
                    "recall": rec,
                    "f1": f1,
                }
            )
        return agg_rows, tsvs_with_rows
    finally:
        con.unregister("_plane1_aardvark_rows")


def _query_top_discordant_loci_duckdb(
    con: Any,
    parquet_paths: Sequence[Path],
    *,
    limit: int = 10,
) -> list[dict[str, Any]]:
    """Query top discordant loci (REG -> FN -> IMP -> FP) via bounded DuckDB."""
    if not parquet_paths or limit <= 0:
        return []

    path_sql = "[" + ", ".join(_sql_quote(str(p)) for p in parquet_paths) + "]"
    col_info = con.execute(
        f"DESCRIBE SELECT * FROM read_parquet({path_sql}, union_by_name=true)"
    ).fetchall()
    avail_cols = {str(row[0]) for row in col_info}

    flag_preds = [
        f"COALESCE({col}, FALSE)"
        for col in ("is_reg", "is_fn", "is_imp", "is_fp")
        if col in avail_cols
    ]
    cls_pred = (
        "UPPER(COALESCE(locus_class, '')) IN ('REG', 'FN', 'IMP', 'FP')"
        if "locus_class" in avail_cols
        else "FALSE"
    )
    where_sql = " OR ".join([cls_pred, *flag_preds]) if (cls_pred != "FALSE" or flag_preds) else "TRUE"

    def _sel(col: str, default_sql: str) -> str:
        return col if col in avail_cols else f"{default_sql} AS {col}"

    rel = con.execute(
        f"""
        SELECT
            {_sel('dataset_id', "''")},
            {_sel('item_id', "''")},
            {_sel('arm_id', "''")},
            {_sel('chrom', "''")},
            CAST({_sel('pos', '0').split(' AS ')[0]} AS BIGINT) AS pos,
            {_sel('ref', "''")},
            {_sel('alt', "''")},
            {_sel('locus_class', "'DISC'")},
            COALESCE({_sel('vd', '0').split(' AS ')[0]}, 0) AS vd,
            COALESCE({_sel('dp', '0').split(' AS ')[0]}, 0) AS dp,
            COALESCE({_sel('af', '0.0').split(' AS ')[0]}, 0.0) AS af,
            filename
        FROM read_parquet({path_sql}, union_by_name=true, filename=true)
        WHERE {where_sql}
        ORDER BY
            CASE UPPER(COALESCE({'locus_class' if 'locus_class' in avail_cols else "''"}, ''))
                WHEN 'REG' THEN 0
                WHEN 'FN' THEN 1
                WHEN 'IMP' THEN 2
                WHEN 'FP' THEN 3
                ELSE 4
            END ASC,
            dataset_id ASC,
            arm_id ASC,
            chrom ASC,
            pos ASC,
            ref ASC,
            alt ASC
        LIMIT {int(limit)}
        """
    )
    col_names = [d[0] for d in rel.description]
    return [dict(zip(col_names, row)) for row in rel.fetchall()]


def _load_manifest_ref_lookup(study_root: Path | None) -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    """Return `(item_id->ref_id, dataset_id->ref_id, ref_id->fasta_basename)` from staged/repo manifest."""
    candidates: list[Path] = []
    if study_root is not None:
        candidates.append(study_root / "config" / "manifest_oci.json")
        candidates.append(study_root / "config" / "plane0_pods_manifest.json")
    candidates.append(_STUDY_ROOT_DIR / "config" / "plane0_pods_manifest.json")
    mf_path = next((p for p in candidates if p.is_file()), None)
    if mf_path is None:
        return {}, {}, {}
    cache_key = str(mf_path)
    cached = _MANIFEST_REF_INDEX_CACHE.get(cache_key)
    if cached is not None:
        return cached

    item_to_ref: dict[str, str] = {}
    dataset_to_ref: dict[str, str] = {}
    ref_to_fasta_name: dict[str, str] = {}
    try:
        raw = json.loads(mf_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}, {}, {}

    for rid, rinfo in (raw.get("references") or {}).items():
        if isinstance(rinfo, dict) and rinfo.get("fasta_path"):
            ref_to_fasta_name[str(rid)] = Path(str(rinfo["fasta_path"])).name
    for it in raw.get("items") or []:
        if not isinstance(it, dict):
            continue
        ref_id = str(it.get("ref_fasta_id") or "").strip()
        if not ref_id:
            continue
        iid = str(it.get("id") or "").strip()
        ds = str(it.get("dataset_id") or "").strip()
        if iid and iid not in item_to_ref:
            item_to_ref[iid] = ref_id
        if ds and ds not in dataset_to_ref:
            dataset_to_ref[ds] = ref_id

    out = (item_to_ref, dataset_to_ref, ref_to_fasta_name)
    _MANIFEST_REF_INDEX_CACHE[cache_key] = out
    return out


def _fai_has_contig(fai_path: Path, chrom: str) -> bool:
    if not chrom or not fai_path.is_file():
        return False
    try:
        with open(fai_path, "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.split("\t", 1)[0] == chrom:
                    return True
    except OSError:
        return False
    return False


def _resolve_locus_bam_and_ref(
    locus: dict[str, Any],
    results_dir: Path,
    study_root: Path | None = None,
) -> tuple[Path | None, Path | None]:
    """Locate sibling mini-BAM/CRAM and reference FASTA for a discordant locus."""
    src_pq = Path(str(locus.get("filename") or ""))
    src_dir = src_pq.parent if src_pq.is_file() else results_dir

    bam_p: Path | None = None
    if src_pq.name.endswith(".forensics.parquet"):
        stem = src_pq.name[: -len(".forensics.parquet")]
        for cand_name in (
            f"{stem}.forensics.minibam.bam",
            f"{stem}.minibam.bam",
            f"{stem}.bam",
            f"{stem}.cram",
        ):
            cand = src_dir / cand_name
            if cand.is_file():
                bam_p = cand
                break
    if bam_p is None and src_dir.is_dir():
        for pat in ("*.forensics.minibam.bam", "*.minibam.bam", "*.bam", "*.cram"):
            hits = sorted(src_dir.glob(pat))
            if hits:
                bam_p = hits[0]
                break

    ref_p: Path | None = None
    if src_pq.name.endswith(".forensics.parquet"):
        stem = src_pq.name[: -len(".forensics.parquet")]
        for cand_name in (f"{stem}.fa", f"{stem}.fasta"):
            cand = src_dir / cand_name
            if cand.is_file():
                ref_p = cand
                break
    if ref_p is None and src_dir.is_dir():
        for pat in ("*.fa", "*.fasta"):
            hits = sorted(src_dir.glob(pat))
            if hits:
                ref_p = hits[0]
                break
    if ref_p is None and results_dir.is_dir():
        for pat in ("*.fa", "*.fasta"):
            hits = sorted(results_dir.glob(pat))
            if hits:
                ref_p = hits[0]
                break
    if ref_p is None and study_root is not None:
        static_ref_dir = study_root / "prestage" / "static" / "ref"
        if static_ref_dir.is_dir():
            item_to_ref, dataset_to_ref, ref_to_fasta_name = _load_manifest_ref_lookup(study_root)
            primary_item = str(locus.get("item_id") or "").split("_vs_", 1)[0].strip()
            ds_id = str(locus.get("dataset_id") or "").strip()
            if not ds_id and src_pq.name:
                ds_m = _DATASET_ID_RE.search(src_pq.name)
                if ds_m:
                    ds_id = ds_m.group(1)
            ref_id = item_to_ref.get(primary_item) or dataset_to_ref.get(ds_id) or ""
            fasta_name = ref_to_fasta_name.get(ref_id, "")
            if fasta_name:
                cand_ref = static_ref_dir / fasta_name
                if cand_ref.is_file():
                    ref_p = cand_ref
            if ref_p is None:
                chrom = str(locus.get("chrom") or "").strip()
                pref_order = (
                    ("hs37d5.fa", "GRCh38.d1.vd1.fa", "GRCh38_GIABv3.fasta")
                    if chrom and not chrom.startswith("chr")
                    else ("GRCh38.d1.vd1.fa", "GRCh38_GIABv3.fasta", "GRCh38.d1.vd1_plus_IS_decoys.fa", "hs37d5.fa")
                )
                all_refs: list[Path] = []
                for pname in pref_order:
                    pp = static_ref_dir / pname
                    if pp.is_file():
                        all_refs.append(pp)
                for pat in ("*.fa", "*.fasta"):
                    for hp in sorted(static_ref_dir.glob(pat)):
                        if hp not in all_refs:
                            all_refs.append(hp)
                if chrom:
                    for cand_ref in all_refs:
                        if _fai_has_contig(Path(f"{cand_ref}.fai"), chrom):
                            ref_p = cand_ref
                            break
                if ref_p is None and all_refs:
                    ref_p = all_refs[0]

    return bam_p, ref_p


def _truncate_utf8_bytes(text: str, max_bytes: int = MAX_DIGEST_BYTES) -> str:
    """Deterministically enforce UTF-8 byte length <= max_bytes without splitting codepoints."""
    raw = text.encode("utf-8")
    if len(raw) <= max_bytes:
        return text
    suffix = "\n... (truncated <=2048B)\n"
    suffix_bytes = suffix.encode("utf-8")
    keep_budget = max(0, max_bytes - len(suffix_bytes))
    trimmed = raw[:keep_budget].decode("utf-8", errors="ignore").rstrip()
    out = trimmed + suffix
    while len(out.encode("utf-8")) > max_bytes and trimmed:
        trimmed = trimmed[:-1]
        out = trimmed + suffix
    return out


def _discover_extended_evaluator_receipts(
    claim_id: str,
    results_dir: Path,
) -> dict[str, list[dict[str, Any]]]:
    """Discover optional Plane 2A extended evaluator JSON receipts without running subprocesses."""
    patterns = (
        ("truvari_sv", "*.truvari*.json"),
        ("truvari_sv", "*truvari_receipt.json"),
        ("ga4gh_strat", "*.ga4gh_strat.json"),
        ("modality_concordance", "*.modality_concordance.json"),
        ("paired_significance", "*.paired_sig.json"),
        ("vaf_indel_bins", "*.vaf_indel_bins.json"),
        ("java_spot_check", "*.java_spot_check.json"),
    )
    out: dict[str, list[dict[str, Any]]] = {}
    seen_paths: set[Path] = set()
    for bucket, pat in patterns:
        for p in _discover_claim_files(claim_id, results_dir, pat):
            if p in seen_paths:
                continue
            seen_paths.add(p)
            try:
                payload = json.loads(p.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            if isinstance(payload, dict):
                out.setdefault(bucket, []).append({"file": p.name, "summary": payload})
    return out


def _build_digest_markdown(
    *,
    claim_id: str,
    tsvs_read: int,
    parquets_read: int,
    mem_mb: int,
    threads: int,
    agg_rows: Sequence[dict[str, Any]],
    discordant_loci: Sequence[dict[str, Any]],
    rendered_pileups: Sequence[dict[str, Any]],
    extended_receipts: dict[str, list[dict[str, Any]]] | None = None,
) -> str:
    """Build a dense, structured Markdown shard digest strictly <= 2048 UTF-8 bytes."""
    header_lines = [
        f"# Claim {claim_id} Shard Digest",
        "",
        (
            f"- Plane 1 Aardvark TSVs: `{tsvs_read}` (0 live `aardvark` calls) | "
            f"Forensics Parquets: `{parquets_read}` | "
            f"DuckDB: `{mem_mb}MB/{threads}t` | Pileups: `{len(rendered_pileups)}`"
        ),
        "",
    ]

    parts: list[str] = list(header_lines)
    reserve_tail = 520 if (discordant_loci or rendered_pileups) else 64
    table_budget = MAX_DIGEST_BYTES - reserve_tail

    if agg_rows:
        parts.append("## Aardvark Metrics (GT/ALL)")
        parts.append("| Dataset | Arm | Type | TP | FP | FN | Prec | Rec | F1 |")
        parts.append("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |")
        omitted_rows = 0
        for r in agg_rows:
            line = (
                f"| {r['dataset_id']} | {r['arm_id']} | {r['variant_type']} | "
                f"{r['truth_tp']} | {r['query_fp']} | {r['truth_fn']} | "
                f"{r['precision']:.4f} | {r['recall']:.4f} | {r['f1']:.4f} |"
            )
            candidate = "\n".join(parts + [line]) + "\n"
            if len(candidate.encode("utf-8")) <= table_budget:
                parts.append(line)
            else:
                omitted_rows += 1
        if omitted_rows > 0:
            note = f"- ... {omitted_rows} additional metric row(s) omitted for <=2048B budget."
            if len(("\n".join(parts + [note]) + "\n").encode("utf-8")) <= MAX_DIGEST_BYTES - 128:
                parts.append(note)
        parts.append("")
    else:
        parts.append("## Aardvark Metrics")
        parts.append("- No pre-computed Plane 1 Aardvark `.tsv` files discovered for this claim.")
        parts.append("")

    if discordant_loci or rendered_pileups:
        pileup_by_key = {
            (str(p["chrom"]), int(p["pos"]), str(p["ref"]), str(p["alt"])): p
            for p in rendered_pileups
        }
        sec_head = "## Top Discordant Loci & Pileups"
        if len(("\n".join(parts + [sec_head]) + "\n").encode("utf-8")) <= MAX_DIGEST_BYTES - 64:
            parts.append(sec_head)
            for loc in discordant_loci:
                chrom = str(loc.get("chrom") or "")
                pos = int(loc.get("pos") or 0)
                ref = str(loc.get("ref") or "")[:16]
                alt = str(loc.get("alt") or "")[:16]
                lcls = str(loc.get("locus_class") or "DISC")
                ds = str(loc.get("dataset_id") or claim_id)
                arm = str(loc.get("arm_id") or "")
                p_info = pileup_by_key.get((chrom, pos, str(loc.get("ref") or ""), str(loc.get("alt") or "")))
                png_tag = f" -> `{Path(p_info['png_path']).name}`" if p_info else ""
                line = f"- `{lcls}` `{chrom}:{pos}` `{ref}>{alt}` ({ds}/{arm}){png_tag}"
                if len(("\n".join(parts + [line]) + "\n").encode("utf-8")) <= MAX_DIGEST_BYTES - 32:
                    parts.append(line)
                else:
                    break

    if extended_receipts:
        ext_summary = ", ".join(f"{k}={len(v)}" for k, v in sorted(extended_receipts.items()) if v)
        if ext_summary:
            ext_line = f"- Extended Plane 2A receipts: {ext_summary}"
            if len(("\n".join(parts + [ext_line]) + "\n").encode("utf-8")) <= MAX_DIGEST_BYTES - 32:
                parts.append(ext_line)

    raw_md = "\n".join(parts).rstrip() + "\n"
    return _truncate_utf8_bytes(raw_md, MAX_DIGEST_BYTES)


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = path.parent / f".{path.name}.tmp.{os.getpid()}"
    tmp_p.write_text(text, encoding="utf-8")
    os.replace(tmp_p, path)


def precompute_claim_shard(
    claim_id: str,
    results_dir: Path | str,
    cache_dir: Path | str,
    *,
    shards_dir: Path | str | None = None,
    max_pileups: int = DEFAULT_MAX_PILEUPS,
    mem_mb: int = DEFAULT_DUCKDB_MEM_MB,
    threads: int = DEFAULT_DUCKDB_THREADS,
    lock_held: bool = False,
) -> Path:
    """
    Pre-compute one Plane 2A claim shard strictly inside `/mnt/media_backups/`:
      1. Acquires `study_compute.lock` unless `lock_held=True` (top-level orchestrator lock).
      2. Sets `MPLCONFIGDIR` strictly under `$CACHE/tmp`.
      3. Opens bounded DuckDB (`mem_mb=512`, `threads=2`, worker temp dir `$CACHE/tmp/duckdb/{claim_id}`).
      4. Reads pre-computed Plane 1 Aardvark `.tsv`s (0 `aardvark` subprocesses) and Forensics Parquets.
      5. Renders top discordant PNG/SVG pileups via `render_locus_pileup`.
      6. Writes `<shards_dir>/{claim_id}_digest.md` (defaulting to `$CACHE/shards`, strictly <= 2048 UTF-8 bytes) and returns its Path.
    """
    cid = _validate_claim_id(claim_id)
    results_p = Path(results_dir)
    study_root, _ = resolve_cache_paths(cache_dir)

    mpl_dir = _configure_tmp_mpl(study_root)
    target_shards_dir = validate_media_backups_path(
        Path(shards_dir) if shards_dir is not None else (study_root / "shards"),
        label="shards_dir",
    )
    pileups_dir = validate_media_backups_path(target_shards_dir / f"{cid}_pileups", label="pileups_dir")
    target_shards_dir.mkdir(parents=True, exist_ok=True)

    with acquire_study_compute_lock(study_root, stop_plane0=False, lock_held=lock_held):
        tsv_paths = _discover_claim_files(cid, results_p, "*.tsv")
        parquet_paths = _discover_claim_files(cid, results_p, "*.forensics.parquet")

        con = open_bounded_duckdb(
            study_root,
            worker_id=cid,
            mem_mb=mem_mb,
            threads=threads,
        )
        try:
            duckdb_mem = str(con.execute("SELECT current_setting('memory_limit')").fetchall()[0][0])
            duckdb_thr = int(con.execute("SELECT current_setting('threads')").fetchall()[0][0])
            duckdb_tmp = str(con.execute("SELECT current_setting('temp_directory')").fetchall()[0][0])

            agg_rows, tsvs_read = _aggregate_aardvark_tsvs_duckdb(con, cid, tsv_paths)
            discordant_loci = _query_top_discordant_loci_duckdb(
                con,
                parquet_paths,
                limit=max(10, int(max_pileups)),
            )
        finally:
            con.close()

        rendered_pileups: list[dict[str, Any]] = []
        cap = max(0, int(max_pileups))
        for idx, loc in enumerate(discordant_loci):
            if len(rendered_pileups) >= cap:
                break
            bam_p, ref_p = _resolve_locus_bam_and_ref(loc, results_p, study_root=study_root)
            if bam_p is None or ref_p is None:
                continue
            chrom = str(loc.get("chrom") or "")
            pos1 = int(loc.get("pos") or 0)
            ref_a = str(loc.get("ref") or "")
            alt_a = str(loc.get("alt") or "")
            lcls = str(loc.get("locus_class") or "DISC").upper()
            if not chrom or pos1 < 1 or not ref_a or not alt_a:
                continue
            safe_chr = _SAFE_TOKEN_RE.sub("_", chrom)
            safe_cls = _SAFE_TOKEN_RE.sub("_", lcls)
            out_stem = f"{cid}_{idx + 1:02d}_{safe_cls}_{safe_chr}_{pos1}"
            out_png = pileups_dir / f"{out_stem}.png"
            out_svg = pileups_dir / f"{out_stem}.svg"
            render_res = render_locus_pileup(
                bam_p,
                ref_p,
                chrom,
                pos1,
                ref_a,
                alt_a,
                out_png,
                out_svg,
                title=f"{cid} {lcls}: {chrom}:{pos1} {ref_a}>{alt_a}",
                annotations={
                    "claim": cid,
                    "class": lcls,
                    "arm": str(loc.get("arm_id") or ""),
                },
                cache_dir=study_root,
            )
            rendered_pileups.append(
                {
                    "chrom": chrom,
                    "pos": pos1,
                    "ref": ref_a,
                    "alt": alt_a,
                    "locus_class": lcls,
                    "png_path": str(render_res.png_path),
                    "svg_path": str(render_res.svg_path),
                    "width_px": render_res.width_px,
                    "height_px": render_res.height_px,
                }
            )

        extended_receipts = _discover_extended_evaluator_receipts(cid, results_p)

        digest_md = _build_digest_markdown(
            claim_id=cid,
            tsvs_read=tsvs_read,
            parquets_read=len(parquet_paths),
            mem_mb=mem_mb,
            threads=threads,
            agg_rows=agg_rows,
            discordant_loci=discordant_loci,
            rendered_pileups=rendered_pileups,
            extended_receipts=extended_receipts,
        )
        digest_bytes = len(digest_md.encode("utf-8"))
        if digest_bytes > MAX_DIGEST_BYTES:
            raise RuntimeError(
                f"Internal digest size violation for {cid}: {digest_bytes} > {MAX_DIGEST_BYTES}"
            )

        digest_path = validate_media_backups_path(
            target_shards_dir / f"{cid}_digest.md",
            label="digest_path",
        )
        _atomic_write_text(digest_path, digest_md)

        receipt = {
            "claim_id": cid,
            "digest_path": str(digest_path),
            "digest_bytes": digest_bytes,
            "max_digest_bytes": MAX_DIGEST_BYTES,
            "aardvark_subprocesses": 0,
            "aardvark_tsvs_read": tsvs_read,
            "forensics_parquets_read": len(parquet_paths),
            "metric_rows": len(agg_rows),
            "discordant_loci_sampled": len(discordant_loci),
            "rendered_pileups": rendered_pileups,
            "extended_evaluators": {k: len(v) for k, v in sorted(extended_receipts.items())},
            "extended_evaluator_files": {
                k: [item["file"] for item in v] for k, v in sorted(extended_receipts.items())
            },
            "duckdb_memory_limit": duckdb_mem,
            "duckdb_mem_mb": mem_mb,
            "duckdb_threads": duckdb_thr,
            "duckdb_temp_directory": duckdb_tmp,
            "mplconfigdir": str(mpl_dir),
            "lock_held": bool(lock_held),
        }
        receipt_path = validate_media_backups_path(
            target_shards_dir / f"{cid}_shard.json",
            label="receipt_path",
        )
        _atomic_write_text(
            receipt_path,
            json.dumps(receipt, indent=2, sort_keys=True) + "\n",
        )

    return digest_path


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Pre-compute one Plane 2A claim shard (bounded DuckDB 512MB/2t, 0 aardvark "
            "subprocesses, <= 2048-byte digest Markdown, top discordant locus pileups)."
        )
    )
    parser.add_argument(
        "--claim",
        required=True,
        help="Claim identifier (C01..C18 or HPC).",
    )
    parser.add_argument(
        "--results-dir",
        required=True,
        help="Directory containing pre-computed Plane 1 Aardvark TSVs and Forensics Parquets.",
    )
    parser.add_argument(
        "--cache-dir",
        default=str(DEFAULT_CACHE_DIR),
        help="Study cache root strictly inside /mnt/media_backups/.",
    )
    parser.add_argument(
        "--shards-dir",
        default=None,
        help="Optional output shards directory strictly inside /mnt/media_backups/ (defaults to <cache-dir>/shards).",
    )
    parser.add_argument(
        "--lock-held",
        action="store_true",
        help="Skip acquiring study_compute.lock when already held by reproduce_study.sh.",
    )
    parser.add_argument(
        "--max-pileups",
        type=int,
        default=DEFAULT_MAX_PILEUPS,
        help="Maximum top discordant locus pileups to render per claim shard (default: 3).",
    )
    parser.add_argument(
        "--mem-mb",
        type=int,
        default=DEFAULT_DUCKDB_MEM_MB,
        help="DuckDB memory_limit in MB (default: 512).",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=DEFAULT_DUCKDB_THREADS,
        help="DuckDB thread count (default: 2).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_arg_parser().parse_args(list(argv) if argv is not None else None)
    digest_path = precompute_claim_shard(
        claim_id=args.claim,
        results_dir=Path(args.results_dir),
        cache_dir=Path(args.cache_dir),
        shards_dir=Path(args.shards_dir) if args.shards_dir else None,
        max_pileups=args.max_pileups,
        mem_mb=args.mem_mb,
        threads=args.threads,
        lock_held=bool(args.lock_held),
    )
    print(
        json.dumps(
            {
                "claim_id": args.claim,
                "digest_path": str(digest_path),
                "digest_bytes": digest_path.stat().st_size,
            }
        )
    )
    return 0


__all__ = [
    "CLAIM_ID_RE",
    "DEFAULT_MAX_PILEUPS",
    "MAX_DIGEST_BYTES",
    "main",
    "precompute_claim_shard",
]


if __name__ == "__main__":
    raise SystemExit(main())
