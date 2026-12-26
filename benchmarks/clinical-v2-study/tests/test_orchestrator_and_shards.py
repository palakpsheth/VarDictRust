#!/usr/bin/env python3
r"""
Task A6 TDD suite covering:
1. Plane 2A Claim-Shard Pre-Computer (`lib/run_claim_shard.py`):
   - `precompute_claim_shard(claim_id, results_dir, cache_dir) -> Path` + `__main__` CLI
     (`--claim`, `--results-dir`, `--cache-dir`, `--lock-held`).
   - Uses `open_bounded_duckdb(cache_dir, worker_id=claim_id, mem_mb=512, threads=2)` and
     enforces `MPLCONFIGDIR` under `$CACHE/tmp`.
   - Reads pre-computed Plane 1 Aardvark `.tsv` files with ZERO `aardvark` subprocess calls.
   - Renders top discordant PNGs via `render_locus_pileup` (2400x1800, 300 DPI).
   - Writes `$CACHE/shards/{claim_id}_digest.md` strictly <= 2048 UTF-8 bytes.
2. `reproduce_study.sh` Orchestrator (`chmod +x`):
   - Valid bash syntax (`bash -n`), executable bit set, zero `eval` statements.
   - Strict allowlist/regex CLI parser across all 14 stages and options.
   - `--stage pilot-pods --dry-run` schedules Stage-1 `Gate G` (`Issue #185`) strictly before
     `P1 -> P2 -> P3 -> pilot-audit`.
   - `--pods P1,P2,P3`, `--verify` / `--verify-only`, `--dry-run` / `--dry-run-only`.
   - `--gcp-burst={off,soc,pods}` rejects `soc`/`pods` without valid `--confirm-gcp-budget-usd`
     matching `^[0-9]+(\.[0-9]{1,2})?$` and `<= 50` (rejects `51`, `50.01`, `0`, injection strings).
   - `--stage stage-curated-spec --dry-run` invokes ZERO `gh` calls.
   - Isolated-dir `flock` contention behavior against `tmp_path` (NEVER touching live lock),
     skipping lock under `--dry-run`/`--dry-run-only`, and passing `--lock-held` to child workers.
"""

from __future__ import annotations

import fcntl
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
from typing import Any

from PIL import Image
import pyarrow as pa
import pyarrow.parquet as pq
import pysam
import pytest

STUDY_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
REPRODUCE_SH = STUDY_DIR / "reproduce_study.sh"
RUN_CLAIM_SHARD_PY = STUDY_DIR / "lib" / "run_claim_shard.py"

ALL_ALLOWED_STAGES: tuple[str, ...] = (
    "plane0-prebake",
    "pilot-pods",
    "remaining-pods",
    "precompute-shards",
    "materialize-pod",
    "compute-pod",
    "harvest-goldens",
    "evict-pod",
    "pilot-audit",
    "aggregate",
    "rca",
    "stage-curated-spec",
    "slides",
    "drive-sync",
)


def _write_aardvark_summary_tsv(
    path: Path,
    *,
    rows: list[dict[str, Any]],
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "comparison",
        "region_label",
        "variant_type",
        "truth_total",
        "truth_tp",
        "truth_fn",
        "query_total",
        "query_tp",
        "query_fp",
        "metric_recall",
        "metric_precision",
        "metric_f1",
    ]
    lines = [
        "##aardvark_version 1.3.0",
        "##datetime 2026-12-15T00:00:00Z",
        "##command aardvark compare --truth truth.vcf.gz --query query.vcf.gz",
        "\t".join(cols),
    ]
    for r in rows:
        lines.append("\t".join(str(r.get(c, "")) for c in cols))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _make_mini_fasta_and_bam(
    out_dir: Path,
    stem: str,
    *,
    chrom: str = "chr1",
    alt_pos1: int = 101,
    alt_base: str = "G",
) -> tuple[Path, Path]:
    """Create a minimal indexed FASTA and coordinate-sorted indexed BAM for pileup rendering."""
    out_dir.mkdir(parents=True, exist_ok=True)
    seq = "ACGT" * 70  # 280 bp; pos1=101 -> index 100 -> 'A'
    fa_path = out_dir / f"{stem}.fa"
    fa_path.write_text(f">{chrom}\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa_path))

    bam_path = out_dir / f"{stem}.forensics.minibam.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": chrom, "LN": len(seq)}],
    }
    pos0 = alt_pos1 - 1
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_bam:
        for i in range(16):
            r = pysam.AlignedSegment()
            r.query_name = f"read_{i:02d}"
            start0 = 60 + (i // 4)
            read_len = 90
            r_seq = list(seq[start0 : start0 + read_len])
            if i < 6:
                r_seq[pos0 - start0] = alt_base
            r.query_sequence = "".join(r_seq)
            r.flag = 16 if (i % 2 == 1) else 0
            r.reference_id = 0
            r.reference_start = start0
            r.mapping_quality = 60
            r.cigartuples = [(0, read_len)]
            r.query_qualities = pysam.qualitystring_to_array("I" * read_len)
            out_bam.write(r)
    pysam.index(str(bam_path))
    return fa_path, bam_path


def _write_forensics_parquet(
    path: Path,
    records: list[dict[str, Any]],
) -> Path:
    from lib.forensics_extractor import FORENSICS_PARQUET_SCHEMA

    path.parent.mkdir(parents=True, exist_ok=True)
    cols: dict[str, list[Any]] = {f.name: [] for f in FORENSICS_PARQUET_SCHEMA}
    for rec in records:
        for f in FORENSICS_PARQUET_SCHEMA:
            cols[f.name].append(rec.get(f.name))
    tbl = pa.Table.from_pydict(cols, schema=FORENSICS_PARQUET_SCHEMA)
    pq.write_table(tbl, path, compression="zstd")
    return path


def _make_poison_bin(tmp_path: Path, name: str) -> tuple[Path, Path]:
    """Create an executable shim that records any invocation to a marker file and exits 99."""
    bin_dir = tmp_path / f"poison_bin_{name}"
    bin_dir.mkdir(parents=True, exist_ok=True)
    marker = tmp_path / f"{name}_invoked.marker"
    shim = bin_dir / name
    shim.write_text(
        f"#!/usr/bin/env bash\necho invoked \"$@\" >> '{marker}'\nexit 99\n",
        encoding="utf-8",
    )
    shim.chmod(0o755)
    return bin_dir, marker


def _run_reproduce(
    args: list[str],
    *,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        ["bash", str(REPRODUCE_SH), *args],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


# ---------------------------------------------------------------------------
# 1. Plane 2A Claim-Shard Pre-Computer (`lib/run_claim_shard.py`)
# ---------------------------------------------------------------------------


def test_precompute_claim_shard_c01_digest_bounded_and_zero_aardvark(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from lib.run_claim_shard import precompute_claim_shard

    cache_dir = tmp_path / "cache"
    results_dir = tmp_path / "results"
    c01_dir = results_dir / "C01" / "C01-D1"

    _write_aardvark_summary_tsv(
        c01_dir / "C01-D1.item1.Arm_A.summary.tsv",
        rows=[
            {
                "comparison": "GT",
                "region_label": "ALL",
                "variant_type": "ALL",
                "truth_total": 1000,
                "truth_tp": 960,
                "truth_fn": 40,
                "query_total": 985,
                "query_tp": 960,
                "query_fp": 25,
                "metric_recall": 0.9600,
                "metric_precision": 0.9746,
                "metric_f1": 0.9672,
            },
            {
                "comparison": "GT",
                "region_label": "ALL",
                "variant_type": "Snv",
                "truth_total": 850,
                "truth_tp": 830,
                "truth_fn": 20,
                "query_total": 845,
                "query_tp": 830,
                "query_fp": 15,
                "metric_recall": 0.9765,
                "metric_precision": 0.9822,
                "metric_f1": 0.9793,
            },
        ],
    )
    _write_aardvark_summary_tsv(
        c01_dir / "C01-D1.item1.Arm_B1.summary.tsv",
        rows=[
            {
                "comparison": "GT",
                "region_label": "ALL",
                "variant_type": "ALL",
                "truth_total": 1000,
                "truth_tp": 982,
                "truth_fn": 18,
                "query_total": 990,
                "query_tp": 982,
                "query_fp": 8,
                "metric_recall": 0.9820,
                "metric_precision": 0.9919,
                "metric_f1": 0.9869,
            },
            {
                "comparison": "GT",
                "region_label": "ALL",
                "variant_type": "JointIndel",
                "truth_total": 150,
                "truth_tp": 144,
                "truth_fn": 6,
                "query_total": 147,
                "query_tp": 144,
                "query_fp": 3,
                "metric_recall": 0.9600,
                "metric_precision": 0.9796,
                "metric_f1": 0.9697,
            },
        ],
    )

    fa_path, bam_path = _make_mini_fasta_and_bam(c01_dir, "C01-D1.item1.Arm_B1", chrom="chr1", alt_pos1=101)
    assert fa_path.is_file() and bam_path.is_file()

    _write_forensics_parquet(
        c01_dir / "C01-D1.item1.Arm_B1.forensics.parquet",
        records=[
            {
                "dataset_id": "C01-D1",
                "item_id": "item1",
                "arm_id": "Arm_B1",
                "chrom": "chr1",
                "pos": 101,
                "ref": "A",
                "alt": "G",
                "locus_class": "REG",
                "is_fn": False,
                "is_imp": False,
                "is_reg": True,
                "is_fp": False,
                "is_wgs": True,
                "arm_a_filter": "PASS",
                "arm_b_filter": "LowQual",
                "vd": 6,
                "dp": 16,
                "af": 0.375,
                "qual": 35.0,
                "status": "Germline",
                "var_type": "SNV",
                "raw_dp": 16,
                "raw_alt_count": 6,
                "raw_ref_count": 10,
                "alt_fwd": 3,
                "alt_rev": 3,
                "ref_fwd": 5,
                "ref_rev": 5,
                "alt_f1r2": 0,
                "alt_f2r1": 0,
                "mean_mapq_alt": 60.0,
                "mean_baseq_alt": 40.0,
                "mean_nm_alt": 1.0,
                "softclip_alt_count": 0,
                "hardclip_alt_count": 0,
                "sa_tag_alt_count": 0,
                "mi_tagged_alt_count": 0,
                "ug_tagged_alt_count": 0,
                "ufec": 5,
                "fmed_alt_x2": 180,
                "fmed_ref_x2": 180,
                "fmed_alt": 90.0,
                "fmed_ref": 90.0,
                "alt_n": 6,
                "ref_n": 10,
            }
        ],
    )

    # Poison `aardvark` on PATH AND spy on subprocess.run/Popen to prove 0 aardvark calls
    poison_dir, aardvark_marker = _make_poison_bin(tmp_path, "aardvark")
    monkeypatch.setenv("PATH", f"{poison_dir}:{os.environ.get('PATH', '')}")

    orig_run = subprocess.run
    orig_popen = subprocess.Popen
    aardvark_calls: list[Any] = []

    def _guard_run(cmd: Any, *args: Any, **kwargs: Any) -> Any:
        cmd_str = " ".join(str(x) for x in cmd) if isinstance(cmd, (list, tuple)) else str(cmd)
        if "aardvark" in cmd_str.lower():
            aardvark_calls.append(cmd_str)
            raise AssertionError(f"Unexpected aardvark subprocess call: {cmd_str}")
        return orig_run(cmd, *args, **kwargs)

    def _guard_popen(cmd: Any, *args: Any, **kwargs: Any) -> Any:
        cmd_str = " ".join(str(x) for x in cmd) if isinstance(cmd, (list, tuple)) else str(cmd)
        if "aardvark" in cmd_str.lower():
            aardvark_calls.append(cmd_str)
            raise AssertionError(f"Unexpected aardvark Popen call: {cmd_str}")
        return orig_popen(cmd, *args, **kwargs)

    monkeypatch.setattr(subprocess, "run", _guard_run)
    monkeypatch.setattr(subprocess, "Popen", _guard_popen)

    digest_path = precompute_claim_shard("C01", results_dir, cache_dir)

    assert digest_path == cache_dir / "shards" / "C01_digest.md"
    assert digest_path.is_file()
    raw_bytes = digest_path.read_bytes()
    assert 0 < len(raw_bytes) <= 2048, f"C01_digest.md exceeded 2048 bytes: {len(raw_bytes)}"

    digest_text = raw_bytes.decode("utf-8")
    assert "C01" in digest_text
    assert "Arm_B1" in digest_text or "Arm_A" in digest_text

    # Zero aardvark subprocesses
    assert not aardvark_marker.exists()
    assert aardvark_calls == []

    # Bounded DuckDB worker temp directory & MPLCONFIGDIR strictly under $CACHE/tmp
    assert (cache_dir / "tmp" / "duckdb" / "C01").is_dir()
    mpl_dir = Path(os.environ.get("MPLCONFIGDIR", "")).resolve()
    assert (cache_dir / "tmp").resolve() in mpl_dir.parents or mpl_dir == (cache_dir / "tmp").resolve()

    # Top discordant pileup rendered at exact 2400x1800 PNG via render_locus_pileup
    pileup_pngs = sorted((cache_dir / "shards" / "C01_pileups").glob("*.png"))
    assert len(pileup_pngs) >= 1
    with Image.open(pileup_pngs[0]) as im:
        assert im.size == (2400, 1800)

    # Machine-readable shard receipt confirms bounded DuckDB settings
    receipt_path = cache_dir / "shards" / "C01_shard.json"
    assert receipt_path.is_file()
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    assert receipt["claim_id"] == "C01"
    assert receipt["aardvark_subprocesses"] == 0
    assert receipt["aardvark_tsvs_read"] == 2
    assert receipt["duckdb_threads"] == 2
    assert receipt["digest_bytes"] == len(raw_bytes) <= 2048
    assert len(receipt["rendered_pileups"]) >= 1


def test_precompute_claim_shard_enforces_2048_byte_cap_on_large_inputs(tmp_path: Path) -> None:
    from lib.run_claim_shard import precompute_claim_shard

    cache_dir = tmp_path / "cache_big"
    results_dir = tmp_path / "results_big"

    for i in range(30):
        _write_aardvark_summary_tsv(
            results_dir / "C08" / f"C08-D{(i % 4) + 1}.item{i:02d}.Arm_B2_grid_{i:02d}.summary.tsv",
            rows=[
                {
                    "comparison": "GT",
                    "region_label": "ALL",
                    "variant_type": vt,
                    "truth_total": 500 + i,
                    "truth_tp": 480 + i,
                    "truth_fn": 20,
                    "query_total": 495 + i,
                    "query_tp": 480 + i,
                    "query_fp": 15,
                    "metric_recall": 0.96,
                    "metric_precision": 0.97,
                    "metric_f1": 0.965,
                }
                for vt in ("ALL", "Snv", "Insertion", "Deletion", "JointIndel")
            ],
        )

    digest_path = precompute_claim_shard("C08", results_dir, cache_dir)
    raw = digest_path.read_bytes()
    assert 0 < len(raw) <= 2048
    assert "C08" in raw.decode("utf-8")


def test_run_claim_shard_cli_respects_lock_held_and_rejects_bad_claim(tmp_path: Path) -> None:
    cache_dir = tmp_path / "cache_cli"
    results_dir = tmp_path / "results_cli"
    cache_dir.mkdir(parents=True, exist_ok=True)

    _write_aardvark_summary_tsv(
        results_dir / "C01" / "C01-D1.Arm_B1.summary.tsv",
        rows=[
            {
                "comparison": "GT",
                "region_label": "ALL",
                "variant_type": "ALL",
                "truth_total": 100,
                "truth_tp": 99,
                "truth_fn": 1,
                "query_total": 100,
                "query_tp": 99,
                "query_fp": 1,
                "metric_recall": 0.99,
                "metric_precision": 0.99,
                "metric_f1": 0.99,
            }
        ],
    )

    env = dict(os.environ)
    env["PYTHONPATH"] = str(STUDY_DIR)

    # Hold exclusive flock on isolated tmp cache_dir/study_compute.lock
    lock_file = cache_dir / "study_compute.lock"
    with open(lock_file, "a+", encoding="utf-8") as lfh:
        fcntl.flock(lfh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            # Without --lock-held: MUST fail due to lock contention
            blocked = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "lib.run_claim_shard",
                    "--claim",
                    "C01",
                    "--results-dir",
                    str(results_dir),
                    "--cache-dir",
                    str(cache_dir),
                ],
                cwd=str(STUDY_DIR),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            assert blocked.returncode != 0

            # With --lock-held: MUST succeed cleanly (no self-deadlock)
            ok = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "lib.run_claim_shard",
                    "--claim",
                    "C01",
                    "--results-dir",
                    str(results_dir),
                    "--cache-dir",
                    str(cache_dir),
                    "--lock-held",
                ],
                cwd=str(STUDY_DIR),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            assert ok.returncode == 0, f"stderr={ok.stderr}\nstdout={ok.stdout}"
            assert (cache_dir / "shards" / "C01_digest.md").stat().st_size <= 2048
        finally:
            fcntl.flock(lfh.fileno(), fcntl.LOCK_UN)

    # Bad claim ID rejected fail-closed
    bad = subprocess.run(
        [
            sys.executable,
            "-m",
            "lib.run_claim_shard",
            "--claim",
            "../evil",
            "--results-dir",
            str(results_dir),
            "--cache-dir",
            str(cache_dir),
        ],
        cwd=str(STUDY_DIR),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad.returncode != 0


# ---------------------------------------------------------------------------
# 2. `reproduce_study.sh` Orchestrator
# ---------------------------------------------------------------------------


def test_reproduce_study_sh_syntax_executable_and_zero_eval() -> None:
    assert REPRODUCE_SH.is_file(), f"Missing orchestrator script: {REPRODUCE_SH}"
    mode = REPRODUCE_SH.stat().st_mode
    assert bool(mode & stat.S_IXUSR), "reproduce_study.sh must have executable permission (+x)"

    syn = subprocess.run(
        ["bash", "-n", str(REPRODUCE_SH)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert syn.returncode == 0, f"bash -n failed: {syn.stderr}"

    src = REPRODUCE_SH.read_text(encoding="utf-8")
    for lineno, line in enumerate(src.splitlines(), start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        assert not re.search(r"\beval\b", stripped), f"Forbidden eval at line {lineno}: {line}"


def test_pilot_pods_dry_run_schedules_gate_g_before_p1_p2_p3_pilot_audit(tmp_path: Path) -> None:
    cache_dir = tmp_path / "cache_pilot"
    res = _run_reproduce(
        ["--stage", "pilot-pods", "--dry-run", "--cache-dir", str(cache_dir)]
    )
    assert res.returncode == 0, f"stderr={res.stderr}\nstdout={res.stdout}"
    out = res.stdout

    # Verify Stage-1 Gate G (Issue #185) strictly precedes P1 -> P2 -> P3 -> pilot-audit
    m_gate_g = re.search(r"Gate\s+G.*185|Issue\s*#?185.*Gate\s+G", out, re.IGNORECASE)
    assert m_gate_g is not None, f"Missing Stage-1 Gate G (Issue #185) step in:\n{out}"

    m_p1 = re.search(r"\bP1\b", out[m_gate_g.end() :])
    assert m_p1 is not None, f"Missing P1 after Gate G in:\n{out}"
    p1_abs = m_gate_g.end() + m_p1.start()

    m_p2 = re.search(r"\bP2\b", out[p1_abs + 2 :])
    assert m_p2 is not None, f"Missing P2 after P1 in:\n{out}"
    p2_abs = p1_abs + 2 + m_p2.start()

    m_p3 = re.search(r"\bP3\b", out[p2_abs + 2 :])
    assert m_p3 is not None, f"Missing P3 after P2 in:\n{out}"
    p3_abs = p2_abs + 2 + m_p3.start()

    m_audit = re.search(r"\bpilot-audit\b", out[p3_abs + 2 :])
    assert m_audit is not None, f"Missing pilot-audit after P3 in:\n{out}"
    audit_abs = p3_abs + 2 + m_audit.start()

    # Verify actual scheduled step lines appear in strict order:
    # [GATE] Stage-1 Gate G (Issue #185) < [POD P1] < [POD P2] < [POD P3] < [STAGE pilot-audit]
    m_gate_step = re.search(r"^\[GATE\].*Gate\s+G.*185", out, re.MULTILINE)
    m_p1_step = re.search(r"^\[POD P1\]", out, re.MULTILINE)
    m_p2_step = re.search(r"^\[POD P2\]", out, re.MULTILINE)
    m_p3_step = re.search(r"^\[POD P3\]", out, re.MULTILINE)
    m_audit_step = re.search(r"^\[STAGE pilot-audit\]", out, re.MULTILINE)
    assert all(m is not None for m in (m_gate_step, m_p1_step, m_p2_step, m_p3_step, m_audit_step)), out
    assert (
        m_gate_step.start()
        < m_p1_step.start()
        < m_p2_step.start()
        < m_p3_step.start()
        < m_audit_step.start()
    )
    assert "--lock-held" in out
    assert "Colo829-18_S3-sort.bam" in out
    assert "harness/slices/s3.bed" in out
    assert "VarDictJava/testdata/fastas/hg19.fa" in out
    # Dry-run MUST skip acquiring/creating study_compute.lock
    assert not (cache_dir / "study_compute.lock").exists()

    # Bootstrap dry-run invokes `python -m lib.engine_introspector`
    boot_res = _run_reproduce(["--bootstrap", "--dry-run", "--cache-dir", str(cache_dir)])
    assert boot_res.returncode == 0, f"stderr={boot_res.stderr}\nstdout={boot_res.stdout}"
    assert "-m lib.engine_introspector" in boot_res.stdout


def test_pods_p1_p2_p3_and_dry_run_only_and_verify(tmp_path: Path) -> None:
    cache_dir = tmp_path / "cache_flags"

    # --pods P1,P2,P3 + --dry-run-only (both with --stage pilot-pods and standalone)
    r_pilot = _run_reproduce(
        [
            "--stage",
            "pilot-pods",
            "--pods",
            "P1,P2,P3",
            "--dry-run-only",
            "--cache-dir",
            str(cache_dir),
        ]
    )
    assert r_pilot.returncode == 0, f"stderr={r_pilot.stderr}\nstdout={r_pilot.stdout}"
    assert "P1" in r_pilot.stdout and "P2" in r_pilot.stdout and "P3" in r_pilot.stdout
    assert not (cache_dir / "study_compute.lock").exists()

    r_pods = _run_reproduce(
        ["--pods", "P1,P2,P3", "--dry-run-only", "--cache-dir", str(cache_dir)]
    )
    assert r_pods.returncode == 0, f"stderr={r_pods.stderr}\nstdout={r_pods.stdout}"
    assert r_pods.stdout.index("P1") < r_pods.stdout.index("P2") < r_pods.stdout.index("P3")
    assert not (cache_dir / "study_compute.lock").exists()

    # --verify and --verify-only against isolated cache_dir
    r_verify = _run_reproduce(["--verify", "--cache-dir", str(cache_dir)])
    assert r_verify.returncode == 0, f"stderr={r_verify.stderr}\nstdout={r_verify.stdout}"
    assert '"valid": true' in r_verify.stdout.lower() or "valid" in r_verify.stdout.lower()

    r_verify_only = _run_reproduce(["--verify-only", "--cache-dir", str(cache_dir)])
    assert r_verify_only.returncode == 0, f"stderr={r_verify_only.stderr}\nstdout={r_verify_only.stdout}"


@pytest.mark.parametrize(
    "bad_args",
    [
        ["--gcp-burst=soc", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=pods", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "51", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "50.01", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "0", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "0.00", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "-10", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "50.000", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "10; touch injected_pwn", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "$(id)", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "`id`", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=soc", "--confirm-gcp-budget-usd", "50 && echo pwn", "--stage", "pilot-pods", "--dry-run"],
        ["--gcp-burst=invalid", "--stage", "pilot-pods", "--dry-run"],
    ],
)
def test_gcp_burst_budget_guard_rejects_invalid_and_injections(
    tmp_path: Path,
    bad_args: list[str],
) -> None:
    cache_dir = tmp_path / "cache_gcp_bad"
    res = _run_reproduce([*bad_args, "--cache-dir", str(cache_dir)])
    assert res.returncode == 2, f"Expected parser rejection rc=2 for {bad_args}, got rc={res.returncode} stderr={res.stderr}"
    err_low = res.stderr.lower()
    assert "gcp-burst" in err_low or "budget" in err_low, f"Unexpected stderr for {bad_args}: {res.stderr}"
    assert not (REPO_ROOT / "injected_pwn").exists()


@pytest.mark.parametrize("good_budget", ["50", "50.0", "50.00", "25.5", "0.50"])
def test_gcp_burst_accepts_valid_budgets_le_50(tmp_path: Path, good_budget: str) -> None:
    cache_dir = tmp_path / "cache_gcp_ok"
    res = _run_reproduce(
        [
            "--gcp-burst=soc",
            "--confirm-gcp-budget-usd",
            good_budget,
            "--stage",
            "pilot-pods",
            "--dry-run",
            "--cache-dir",
            str(cache_dir),
        ]
    )
    assert res.returncode == 0, f"Expected rc=0 for budget {good_budget}: stderr={res.stderr}"


def test_stage_curated_spec_dry_run_invokes_zero_gh_calls(tmp_path: Path) -> None:
    cache_dir = tmp_path / "cache_curated"
    poison_dir, gh_marker = _make_poison_bin(tmp_path, "gh")
    env = {"PATH": f"{poison_dir}:{os.environ.get('PATH', '')}"}

    for flag in ("--dry-run", "--dry-run-only"):
        res = _run_reproduce(
            ["--stage", "stage-curated-spec", flag, "--cache-dir", str(cache_dir)],
            extra_env=env,
        )
        assert res.returncode == 0, f"flag={flag} stderr={res.stderr}\nstdout={res.stdout}"
        assert not gh_marker.exists(), "gh MUST NOT be invoked under --stage stage-curated-spec --dry-run"

    # Without --confirm-owner-approved, live stage-curated-spec must fail closed with 0 gh calls
    unapproved = _run_reproduce(
        ["--stage", "stage-curated-spec", "--cache-dir", str(cache_dir)],
        extra_env=env,
    )
    assert unapproved.returncode != 0
    assert not gh_marker.exists(), "gh MUST NOT be invoked without --confirm-owner-approved"


def test_isolated_dir_flock_contention_and_lock_held_worker_handoff(tmp_path: Path) -> None:
    cache_dir = tmp_path / "isolated_lock_cache"
    results_dir = tmp_path / "isolated_lock_results"
    cache_dir.mkdir(parents=True, exist_ok=True)

    _write_aardvark_summary_tsv(
        results_dir / "C01" / "C01-D1.Arm_B1.summary.tsv",
        rows=[
            {
                "comparison": "GT",
                "region_label": "ALL",
                "variant_type": "ALL",
                "truth_total": 200,
                "truth_tp": 195,
                "truth_fn": 5,
                "query_total": 197,
                "query_tp": 195,
                "query_fp": 2,
                "metric_recall": 0.975,
                "metric_precision": 0.9898,
                "metric_f1": 0.9824,
            }
        ],
    )

    lock_file = cache_dir / "study_compute.lock"
    with open(lock_file, "a+", encoding="utf-8") as lfh:
        fcntl.flock(lfh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            # Dry-run MUST bypass flock and succeed even while study_compute.lock is held
            dry_res = _run_reproduce(
                ["--stage", "pilot-pods", "--dry-run", "--cache-dir", str(cache_dir)]
            )
            assert dry_res.returncode == 0, f"Dry-run blocked by flock: {dry_res.stderr}"

            # Live verify MUST fail fast on flock contention
            blocked_verify = _run_reproduce(["--verify", "--cache-dir", str(cache_dir)])
            assert blocked_verify.returncode != 0
            assert "study_compute.lock" in (blocked_verify.stderr + blocked_verify.stdout)

            # Live precompute-shards MUST fail fast on flock contention
            blocked_shards = _run_reproduce(
                [
                    "--stage",
                    "precompute-shards",
                    "--scope",
                    "C01",
                    "--workers",
                    "2",
                    "--cache-dir",
                    str(cache_dir),
                    "--results-dir",
                    str(results_dir),
                ]
            )
            assert blocked_shards.returncode != 0
            assert "study_compute.lock" in (blocked_shards.stderr + blocked_shards.stdout)
        finally:
            fcntl.flock(lfh.fileno(), fcntl.LOCK_UN)

    _write_aardvark_summary_tsv(
        results_dir / "C02" / "C02-D1.Arm_B1.summary.tsv",
        rows=[
            {
                "comparison": "GT",
                "region_label": "ALL",
                "variant_type": "ALL",
                "truth_total": 120,
                "truth_tp": 118,
                "truth_fn": 2,
                "query_total": 119,
                "query_tp": 118,
                "query_fp": 1,
                "metric_recall": 0.9833,
                "metric_precision": 0.9916,
                "metric_f1": 0.9874,
            }
        ],
    )

    # Once lock is released, live precompute-shards acquires flock at top level and passes
    # --lock-held to 2 parallel lib/run_claim_shard.py workers (zero self-deadlock) -> <= 2048B digests
    live_shards = _run_reproduce(
        [
            "--stage",
            "precompute-shards",
            "--scope",
            "C01,C02",
            "--workers",
            "2",
            "--cache-dir",
            str(cache_dir),
            "--results-dir",
            str(results_dir),
        ]
    )
    assert live_shards.returncode == 0, f"stderr={live_shards.stderr}\nstdout={live_shards.stdout}"
    for cid in ("C01", "C02"):
        digest_path = cache_dir / "shards" / f"{cid}_digest.md"
        assert digest_path.is_file()
        assert 0 < digest_path.stat().st_size <= 2048
        assert (cache_dir / "tmp" / "duckdb" / cid).is_dir()


def test_all_14_stages_accepted_and_invalid_cli_args_rejected(tmp_path: Path) -> None:
    assert len(ALL_ALLOWED_STAGES) == 14
    cache_dir = tmp_path / "cache_all_stages"
    for stage in ALL_ALLOWED_STAGES:
        extra = ["--pod", "P1"] if stage in {"materialize-pod", "compute-pod", "harvest-goldens", "evict-pod"} else []
        res = _run_reproduce(["--stage", stage, *extra, "--dry-run", "--cache-dir", str(cache_dir)])
        assert res.returncode == 0, f"stage={stage} failed dry-run: stderr={res.stderr}"

    # Also check strict rc=2 on bad CLI flags (not 127 missing-file)
    for bad in (
        ["--stage", "not-a-stage", "--dry-run", "--cache-dir", str(cache_dir)],
        ["--unknown-flag", "--dry-run", "--cache-dir", str(cache_dir)],
        ["--stage", "pilot-pods", "--pods", "P1,P99", "--dry-run", "--cache-dir", str(cache_dir)],
        ["--stage", "pilot-pods", "--workers", "0", "--dry-run", "--cache-dir", str(cache_dir)],
        ["--stage", "pilot-pods", "--workers", "2;id", "--dry-run", "--cache-dir", str(cache_dir)],
        ["--stage", "precompute-shards", "--scope", "C01;id", "--dry-run", "--cache-dir", str(cache_dir)],
        ["--stage", "pilot-pods", "--dry-run", "--cache-dir", "/tmp/outside_media_backups"],
    ):
        r = _run_reproduce(bad)
        assert r.returncode == 2, f"Expected rc=2 rejection for {bad}, got rc={r.returncode} stderr={r.stderr}"
