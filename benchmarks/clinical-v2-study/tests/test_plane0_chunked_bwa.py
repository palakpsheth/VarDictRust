#!/usr/bin/env python3
"""
Unit & integration tests for Spot-preemption-resilient chunked paired-end
`SRA_STREAM_BWA_CRAM` and `_split-interleaved-fq-gz` in
`benchmarks/clinical-v2-study/scripts/plane0_conveyor.py`.

Real-data provenance:
- Uses ONLY git-tracked real human sequencing alignments from
  `VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/`:
  - `NA12878.part1.1956957-1957177.bam` (1000 Genomes NA12878 paired-end Illumina)
  - `NA12889.part1.1956957-1957177.bam` (1000 Genomes NA12889 paired-end Illumina)
  aligned against git-tracked `VarDictJava/testdata/fastas/hs37d5.fa`, plus
  verbatim manifest metadata for `P6_C03D3_COLO829T_ERR2752450` and
  `P6_C08D2_COLO829_75pct_ERR4093259` from `config/plane0_pods_manifest.json`.
- Pure Python 3 standard library only; all scratch I/O confined under
  `/mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp`.
"""

from __future__ import annotations

import ast
import gzip
import http.server
import importlib.util
import io
import json
import os
import pathlib
import shlex
import shutil
import socketserver
import subprocess
import sys
import tempfile
import threading
import unittest
from unittest import mock

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
SCRIPT_PATH = STUDY_DIR / "scripts" / "plane0_conveyor.py"

VARDICTJAVA_INT_BAMS_DIR = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
)
VARDICTJAVA_FASTAS_DIR = REPO_ROOT / "VarDictJava" / "testdata" / "fastas"

STUDY_CACHE_ROOT = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
TEST_TMP_BASE = STUDY_CACHE_ROOT / "tmp"
G4_TOOLS_BIN = pathlib.Path("/home/palak/miniconda3/envs/g4-tools/bin")
CONDA_CLI_BIN = STUDY_CACHE_ROOT / "conda-cli" / "bin"
SAMTOOLS_BIN = (
    str(CONDA_CLI_BIN / "samtools")
    if (CONDA_CLI_BIN / "samtools").exists()
    else (str(G4_TOOLS_BIN / "samtools") if (G4_TOOLS_BIN / "samtools").exists() else "samtools")
)
BWA_BIN = str(G4_TOOLS_BIN / "bwa") if (G4_TOOLS_BIN / "bwa").exists() else "bwa"


def load_conveyor_module():
    spec = importlib.util.spec_from_file_location("plane0_conveyor", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["plane0_conveyor"] = mod
    spec.loader.exec_module(mod)
    return mod


class _CountingHTTPHandler(http.server.SimpleHTTPRequestHandler):
    request_counts: dict[str, int] = {}
    lock = threading.Lock()

    def do_GET(self):  # noqa: N802
        with self.lock:
            self.request_counts[self.path] = self.request_counts.get(self.path, 0) + 1
        super().do_GET()

    def log_message(self, format, *args):  # noqa: A002
        pass


class _ReusableHTTPServer(socketserver.ThreadingMixIn, http.server.HTTPServer):
    allow_reuse_address = True
    daemon_threads = True


def _stage_local_hs37d5_reference(src_fa: pathlib.Path, dst_dir: pathlib.Path, env: dict[str, str]) -> tuple[pathlib.Path, str]:
    """Stage git-tracked hs37d5.fa + .fai + BWA index in dst_dir and return (local_ref, chr1_md5)."""
    dst_dir.mkdir(parents=True, exist_ok=True)
    local_ref = dst_dir / "hs37d5.fa"
    if not local_ref.exists():
        shutil.copy2(src_fa, local_ref)
    fai_src = pathlib.Path(f"{src_fa}.fai")
    if fai_src.exists():
        shutil.copy2(fai_src, pathlib.Path(f"{local_ref}.fai"))
    else:
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(local_ref)], env=env)

    has_bwa_idx = all(pathlib.Path(f"{src_fa}{ext}").exists() for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"))
    if has_bwa_idx:
        for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"):
            shutil.copy2(pathlib.Path(f"{src_fa}{ext}"), pathlib.Path(f"{local_ref}{ext}"))
    else:
        subprocess.check_call([BWA_BIN, "index", str(local_ref)], env=env)

    dict_txt = subprocess.check_output([SAMTOOLS_BIN, "dict", str(local_ref)], text=True, env=env)
    m5_chr1 = ""
    for line in dict_txt.splitlines():
        if line.startswith("@SQ\t"):
            fields = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            if fields.get("SN") == "1":
                m5_chr1 = fields["M5"].lower()
                break
    if not m5_chr1:
        raise AssertionError(f"Expected contig '1' M5 in {local_ref}")
    return local_ref, m5_chr1


def _prepare_reheadered_real_sam(
    src_bam: pathlib.Path,
    ref_fa: pathlib.Path,
    out_sam: pathlib.Path,
    env: dict[str, str],
    *,
    inject_secondary_and_supp: bool = False,
) -> int:
    """
    Reheader real 1000G reads from git-tracked VarDictJava integrationtests onto
    hs37d5.fa @SQ dictionary without fabricating any sequencing read bases/qualities.
    Optionally appends secondary (0x100) and supplementary (0x800) alignment copies
    of real records to verify `-F 0x900` filtering before `samtools collate`.
    """
    dict_txt = subprocess.check_output([SAMTOOLS_BIN, "dict", str(ref_fa)], text=True, env=env)
    contig_limits: dict[str, int] = {}
    hdr_lines: list[str] = []
    for line in dict_txt.splitlines():
        if line.startswith("@HD"):
            hdr_lines.append("@HD\tVN:1.6\tSO:unsorted")
        elif line.startswith("@SQ"):
            hdr_lines.append(line)
            fields = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            contig_limits[fields["SN"]] = int(fields["LN"])
    hdr_lines.append("@RG\tID:REAL1000G\tSM:NA12878\tPL:ILLUMINA")

    raw_lines = subprocess.check_output([SAMTOOLS_BIN, "view", str(src_bam)], text=True, env=env).splitlines()
    kept_reads: list[str] = []
    for rline in raw_lines:
        cols = rline.split("\t")
        rname, pos_s, rnext, pnext_s = cols[2], cols[3], cols[6], cols[7]
        if rname not in contig_limits:
            continue
        if int(pos_s) + len(cols[9]) > contig_limits[rname]:
            continue
        mate_contig = rname if rnext == "=" else rnext
        if mate_contig != "*" and (mate_contig not in contig_limits or int(pnext_s) > contig_limits[mate_contig]):
            continue
        kept_reads.append(rline)

    if len(kept_reads) < 100:
        raise AssertionError(f"Expected >= 100 real reads in {src_bam}")

    if inject_secondary_and_supp:
        # Clone two real alignment lines with 0x100 (secondary) and 0x800 (supplementary) flags set;
        # without `-F 0x900`, these extra records per QNAME would corrupt R1/R2 interleaving!
        sec_cols = kept_reads[0].split("\t")
        sec_cols[1] = str(int(sec_cols[1]) | 0x100)
        supp_cols = kept_reads[1].split("\t")
        supp_cols[1] = str(int(supp_cols[1]) | 0x800)
        kept_reads.insert(3, "\t".join(sec_cols))
        kept_reads.insert(7, "\t".join(supp_cols))

    out_sam.write_text("\n".join(hdr_lines + kept_reads) + "\n", encoding="utf-8")
    return len(kept_reads)


class TestPlane0ChunkedBwa(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        TEST_TMP_BASE.mkdir(parents=True, exist_ok=True)
        cls.na12878_bam = VARDICTJAVA_INT_BAMS_DIR / "NA12878.part1.1956957-1957177.bam"
        cls.na12889_bam = VARDICTJAVA_INT_BAMS_DIR / "NA12889.part1.1956957-1957177.bam"
        cls.hs37d5_fa = VARDICTJAVA_FASTAS_DIR / "hs37d5.fa"
        if not cls.na12878_bam.exists() or not cls.na12889_bam.exists() or not cls.hs37d5_fa.exists():
            raise AssertionError("Missing required git-tracked VarDictJava BAM/FASTA test assets")

        cls._shared_td = tempfile.TemporaryDirectory(dir=str(TEST_TMP_BASE), prefix="t_chunked_shared_")
        cls.shared_root = pathlib.Path(cls._shared_td.name)
        mod = load_conveyor_module()
        cls._boot_sb = mod.StudySandboxEnv(cls.shared_root / "boot_cache")
        cls.local_ref, cls.m5_chr1 = _stage_local_hs37d5_reference(
            cls.hs37d5_fa,
            cls.shared_root / "ref",
            cls._boot_sb.env,
        )

        cls.na12878_sam_with_0x900 = cls.shared_root / "na12878_with_0x900.sam"
        _prepare_reheadered_real_sam(
            cls.na12878_bam,
            cls.local_ref,
            cls.na12878_sam_with_0x900,
            cls._boot_sb.env,
            inject_secondary_and_supp=True,
        )
        cls.na12889_sam = cls.shared_root / "na12889.sam"
        _prepare_reheadered_real_sam(
            cls.na12889_bam,
            cls.local_ref,
            cls.na12889_sam,
            cls._boot_sb.env,
            inject_secondary_and_supp=True,
        )

        # Extract real collated paired-end interleaved FASTQ bytes from NA12878
        cls.interleaved_fq_bytes = subprocess.check_output(
            [
                "bash",
                "-c",
                (
                    f"set -euo pipefail; "
                    f"{shlex.quote(SAMTOOLS_BIN)} view -u -F 0x900 {shlex.quote(str(cls.na12878_sam_with_0x900))} | "
                    f"{shlex.quote(SAMTOOLS_BIN)} collate -u -O - {shlex.quote(str(cls.shared_root / 'boot_col'))} | "
                    f"{shlex.quote(SAMTOOLS_BIN)} fastq -N -0 /dev/null -s /dev/null -"
                ),
            ],
            env=cls._boot_sb.env,
        )
        cls.interleaved_lines = cls.interleaved_fq_bytes.splitlines(keepends=True)
        assert len(cls.interleaved_lines) > 0 and len(cls.interleaved_lines) % 8 == 0
        cls.total_real_pairs = len(cls.interleaved_lines) // 8

    @classmethod
    def tearDownClass(cls):
        cls._shared_td.cleanup()

    def setUp(self):
        self.mod = load_conveyor_module()
        self._td = tempfile.TemporaryDirectory(dir=str(TEST_TMP_BASE), prefix="t_chunked_bwa_")
        self.td_path = pathlib.Path(self._td.name)

    def tearDown(self):
        self._td.cleanup()

    def _references_dict(self) -> dict[str, dict[str, object]]:
        entry = {
            "fasta_path": str(self.local_ref),
            "bwa_prefix": str(self.local_ref),
            "expected_sq_md5_subset": {"1": self.m5_chr1},
        }
        return {
            "GRCh38.d1.vd1": dict(entry),
            "GRCh38_GIABv3": dict(entry),
            "GRCh38.d1.vd1_plus_IS_decoys": dict(entry),
            "hs37d5": dict(entry),
        }

    def test_00_constants_env_overrides_and_pure_stdlib_hygiene(self):
        self.assertEqual(self.mod.LARGE_SRA_CHUNK_THRESHOLD_BYTES, 20 * (1024**3))
        self.assertEqual(self.mod.LARGE_SRA_PAIRS_PER_CHUNK, 80_000_000)

        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("VARDICTRUST_LARGE_SRA_CHUNK_BYTES", None)
            os.environ.pop("VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK", None)
            self.assertEqual(
                self.mod._resolve_large_sra_chunk_threshold_bytes({}),
                20 * (1024**3),
            )
            self.assertEqual(
                self.mod._resolve_large_sra_pairs_per_chunk({}),
                80_000_000,
            )
            self.assertEqual(
                self.mod._resolve_large_sra_chunk_threshold_bytes(
                    {"VARDICTRUST_LARGE_SRA_CHUNK_BYTES": "4096"}
                ),
                4096,
            )
            self.assertEqual(
                self.mod._resolve_large_sra_pairs_per_chunk(
                    {"VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK": "25"}
                ),
                25,
            )

        with mock.patch.dict(
            os.environ,
            {
                "VARDICTRUST_LARGE_SRA_CHUNK_BYTES": "8192",
                "VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK": "50",
            },
        ):
            self.assertEqual(self.mod._resolve_large_sra_chunk_threshold_bytes(), 8192)
            self.assertEqual(self.mod._resolve_large_sra_pairs_per_chunk(), 50)

        with self.assertRaises(ValueError):
            self.mod._resolve_large_sra_chunk_threshold_bytes(
                {"VARDICTRUST_LARGE_SRA_CHUNK_BYTES": "-1"}
            )
        with self.assertRaises(ValueError):
            self.mod._resolve_large_sra_pairs_per_chunk(
                {"VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK": "0"}
            )

        # Verify pure Python 3 stdlib AST imports and zero micro-fixture references
        stdlib = set(getattr(sys, "stdlib_module_names", ()))
        for py_path in (SCRIPT_PATH, pathlib.Path(__file__).resolve()):
            tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        top = alias.name.split(".")[0]
                        if top != "plane0_conveyor":
                            self.assertIn(top, stdlib, f"Non-stdlib import {top} in {py_path}")
                elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                    top = node.module.split(".")[0]
                    if top != "plane0_conveyor":
                        self.assertIn(top, stdlib, f"Non-stdlib import {top} in {py_path}")

        banned_dir = "/".join(("fixtures", "micro"))
        my_tree = ast.parse(pathlib.Path(__file__).resolve().read_text(encoding="utf-8"))
        for node in ast.walk(my_tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                self.assertNotIn(banned_dir, node.value)

    def test_01_split_interleaved_fq_gz_cli_multi_chunk_exact_counts_pigz_and_gzip_fallback(self):
        """
        Real-data provenance: splits real paired NA12878 Illumina reads extracted from
        VarDictJava NA12878.part1.1956957-1957177.bam across multi-chunk `.fq.gz` shards.
        """
        out_dir = self.td_path / "split_multi"
        out_dir.mkdir(parents=True, exist_ok=True)
        # Plant stale partial artifacts from a previous aborted split to verify cleanup
        (out_dir / "chunk_099.fq.gz").write_bytes(b"stale_chunk")
        (out_dir / "chunk_000.fq.gz.tmp").write_bytes(b"stale_tmp")
        sentinel = out_dir / ".split_done"

        pairs_per_chunk = 60
        expected_chunks = (self.total_real_pairs + pairs_per_chunk - 1) // pairs_per_chunk
        self.assertGreaterEqual(expected_chunks, 3)

        res = subprocess.run(
            [
                sys.executable,
                str(SCRIPT_PATH),
                "_split-interleaved-fq-gz",
                "--pairs-per-chunk",
                str(pairs_per_chunk),
                "--pigz-threads",
                "2",
                "--out-dir",
                str(out_dir),
                "--done-sentinel",
                str(sentinel),
            ],
            input=self.interleaved_fq_bytes,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
        self.assertEqual(res.returncode, 0, res.stderr.decode("utf-8", errors="replace"))
        self.assertTrue(sentinel.is_file())
        self.assertFalse((out_dir / "chunk_099.fq.gz").exists(), "Stale chunk_099.fq.gz must be cleaned")
        self.assertEqual(list(out_dir.glob("*.tmp*")), [], "Zero .tmp files may remain after split")

        meta = json.loads(sentinel.read_text(encoding="utf-8"))
        self.assertEqual(meta["chunk_count"], expected_chunks)
        self.assertEqual(meta["pair_count"], self.total_real_pairs)
        self.assertEqual(meta["total_pairs"], self.total_real_pairs)
        self.assertEqual(meta["chunks"], [f"chunk_{i:03d}" for i in range(expected_chunks)])

        reassembled = bytearray()
        observed_pairs = 0
        for idx in range(expected_chunks):
            c_path = out_dir / f"chunk_{idx:03d}.fq.gz"
            self.assertTrue(c_path.is_file())
            with open(c_path, "rb") as raw_fh:
                self.assertEqual(raw_fh.read(2), b"\x1f\x8b")
            chunk_bytes = gzip.decompress(c_path.read_bytes())
            c_lines = chunk_bytes.splitlines(keepends=True)
            self.assertEqual(len(c_lines) % 8, 0)
            c_pairs = len(c_lines) // 8
            expected_c_pairs = (
                pairs_per_chunk
                if idx < expected_chunks - 1
                else (self.total_real_pairs - pairs_per_chunk * (expected_chunks - 1))
            )
            self.assertEqual(c_pairs, expected_c_pairs)
            self.assertEqual(meta["chunk_pairs"][f"chunk_{idx:03d}"], expected_c_pairs)
            observed_pairs += c_pairs
            reassembled.extend(chunk_bytes)

        self.assertEqual(observed_pairs, self.total_real_pairs)
        self.assertEqual(bytes(reassembled), self.interleaved_fq_bytes)

        # Verify exact chunk-boundary division (120 pairs / 60 per chunk = exact 2 chunks, no empty chunk_002)
        # AND gzip fallback when pigz is unavailable (--pigz-threads 0 or empty PATH)
        exact_120_bytes = b"".join(self.interleaved_lines[: 120 * 8])
        gz_fallback_dir = self.td_path / "split_gzip_fallback"
        gz_sentinel = gz_fallback_dir / ".split_done"
        with mock.patch.object(self.mod.subprocess, "Popen") as m_popen:
            meta_fb = self.mod._split_interleaved_fq_to_gzip(
                pairs_per_chunk=60,
                out_dir=gz_fallback_dir,
                done_sentinel=gz_sentinel,
                in_stream=io.BytesIO(exact_120_bytes),
                pigz_threads=2,
                env={"PATH": "/nonexistent_bin_without_pigz"},
            )
            self.assertEqual(m_popen.call_count, 0, "gzip fallback must not spawn pigz subprocess.Popen")
        self.assertEqual(meta_fb["chunk_count"], 2)
        self.assertEqual(meta_fb["pair_count"], 120)
        self.assertTrue((gz_fallback_dir / "chunk_000.fq.gz").is_file())
        self.assertTrue((gz_fallback_dir / "chunk_001.fq.gz").is_file())
        self.assertFalse((gz_fallback_dir / "chunk_002.fq.gz").exists())
        self.assertEqual(
            gzip.decompress((gz_fallback_dir / "chunk_000.fq.gz").read_bytes())
            + gzip.decompress((gz_fallback_dir / "chunk_001.fq.gz").read_bytes()),
            exact_120_bytes,
        )

    def test_02_split_interleaved_fq_gz_fail_closed_on_zero_pairs_odd_read_and_truncated_records(self):
        """
        Real-data provenance: truncates real NA12878 FASTQ stream at every malformed boundary
        and verifies non-zero exit + absence of `.split_done` and `.tmp` files.
        """
        lines = self.interleaved_lines
        truncated_line8 = list(lines[:8])
        truncated_line8[7] = truncated_line8[7][:5]  # Mid-line SIGKILL truncation on R2 quality line

        malformed_cases: list[tuple[str, bytes]] = [
            ("zero_pairs_empty_stdin", b""),
            ("truncated_r1_3_lines", b"".join(lines[:3])),
            ("odd_read_count_1_read_4_lines", b"".join(lines[:4])),
            ("truncated_r2_7_lines", b"".join(lines[:7])),
            ("odd_read_count_3_reads_12_lines", b"".join(lines[:12])),
            ("mid_line_truncated_r2_qual", b"".join(truncated_line8)),
        ]

        for case_name, payload in malformed_cases:
            with self.subTest(case=case_name):
                case_dir = self.td_path / f"bad_{case_name}"
                sentinel = case_dir / ".split_done"
                res = subprocess.run(
                    [
                        sys.executable,
                        str(SCRIPT_PATH),
                        "_split-interleaved-fq-gz",
                        "--pairs-per-chunk",
                        "1",
                        "--pigz-threads",
                        "1",
                        "--out-dir",
                        str(case_dir),
                        "--done-sentinel",
                        str(sentinel),
                    ],
                    input=payload,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    check=False,
                )
                self.assertNotEqual(res.returncode, 0, f"Expected non-zero exit for {case_name}")
                self.assertFalse(sentinel.exists(), f".split_done must NEVER exist on {case_name}")
                if case_dir.exists():
                    self.assertEqual(list(case_dir.glob("*.tmp*")), [])

    def test_03_full_chunked_sra_stream_bwa_cram_end_to_end_secondary_supp_filter_and_parity(self):
        """
        Real-data provenance: loads verbatim P6_C03D3_COLO829T_ERR2752450 metadata from
        config/plane0_pods_manifest.json and aligns real NA12878 reads (including injected
        0x100/0x800 records verifying `-F 0x900`) against hs37d5.fa via multi-chunk and
        single-chunk Phase A -> B -> C pipelines.
        """
        manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
        colo_meta = next(it for it in manifest["items"] if it["id"] == "P6_C03D3_COLO829T_ERR2752450")

        sandbox = self.mod.StudySandboxEnv(self.td_path / "e2e_cache")
        shim_bin = self.td_path / "shim_bin"
        shim_bin.mkdir(parents=True, exist_ok=True)
        samdump_shim = shim_bin / "sam-dump"
        samdump_shim.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            "args = sys.argv[1:]\n"
            "assert '-u' in args, f'Expected -u in sam-dump args: {args}'\n"
            "sra_arg = pathlib.Path(args[-1])\n"
            "assert sra_arg.is_file() and sra_arg.stat().st_size > 0\n"
            f"sys.stdout.buffer.write(pathlib.Path({str(self.na12878_sam_with_0x900)!r}).read_bytes())\n",
            encoding="utf-8",
        )
        samdump_shim.chmod(0o755)
        sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"

        serve_dir = self.td_path / "sra_http"
        serve_dir.mkdir(parents=True, exist_ok=True)
        served_sra = serve_dir / "ERR2752450.sra"
        served_sra.write_bytes(self.na12878_bam.read_bytes())
        sra_size = served_sra.stat().st_size
        self.assertGreater(sra_size, 4096)

        refs = self._references_dict()
        handler = lambda *a, **kw: _CountingHTTPHandler(*a, directory=str(serve_dir), **kw)
        with _ReusableHTTPServer(("127.0.0.1", 0), handler) as httpd:
            port = httpd.server_address[1]
            threading.Thread(target=httpd.serve_forever, daemon=True).start()
            sra_url = f"http://127.0.0.1:{port}/ERR2752450.sra"

            # 1) Multi-chunk execution (55 pairs/chunk -> 4 chunks -> samtools merge Phase C)
            multi_item = {
                **colo_meta,
                "id": "P6_C03D3_COLO829T_ERR2752450_multichunk",
                "urls": [sra_url],
                "ref_fasta_id": "hs37d5",
            }
            dest_multi = sandbox.prestage_dir / "pods" / "P6" / "multi_chunk.cram"
            qos_calls = [0]
            orig_wait_qos = self.mod.wait_for_media_qos_clear

            def counting_wait_qos(**kwargs):
                qos_calls[0] += 1
                return orig_wait_qos(**kwargs)

            sandbox.env["VARDICTRUST_LARGE_SRA_CHUNK_BYTES"] = "1024"
            sandbox.env["VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK"] = "55"
            sup = self.mod.ProcessGroupSupervisor()
            with mock.patch.object(self.mod, "wait_for_media_qos_clear", side_effect=counting_wait_qos):
                ok_m, msg_m, sz_m = self.mod._execute_item(
                    item=multi_item,
                    dest_path=dest_multi,
                    references=refs,
                    sandbox=sandbox,
                    max_rate_mbps=50,
                    supervisor=sup,
                    ignore_blackout=True,
                )
            self.assertTrue(ok_m, msg_m)
            self.assertGreater(sz_m, 0)
            self.assertGreaterEqual(qos_calls[0], 5, "Expected Media QoS checks before split, chunks, and merge")
            self.assertTrue(dest_multi.is_file())
            self.assertTrue(pathlib.Path(f"{dest_multi}.crai").is_file())
            self.assertFalse(
                (sandbox.tmp_dir / f"resume_{multi_item['id']}").exists(),
                "resume_<item_id> must be removed after final CRAM + .crai commit",
            )

            # 2) Single-chunk execution (10000 pairs/chunk -> 1 chunk -> samtools index + atomic move Phase C)
            single_item = {
                **colo_meta,
                "id": "P6_C03D3_COLO829T_ERR2752450_singlechunk",
                "urls": [sra_url],
                "ref_fasta_id": "hs37d5",
            }
            dest_single = sandbox.prestage_dir / "pods" / "P6" / "single_chunk.cram"
            sandbox.env["VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK"] = "10000"
            ok_s, msg_s, sz_s = self.mod._execute_item(
                item=single_item,
                dest_path=dest_single,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
                ignore_blackout=True,
            )
            httpd.shutdown()

        self.assertTrue(ok_s, msg_s)
        self.assertGreater(sz_s, 0)
        self.assertFalse((sandbox.tmp_dir / f"resume_{single_item['id']}").exists())

        # Verify both multi-chunk merged CRAM and single-chunk CRAM pass validation and have identical read counts!
        for out_c in (dest_multi, dest_single):
            v_ok, v_msg = self.mod.validate_cram_or_bam(
                out_c,
                expected_sq_md5={"1": self.m5_chr1},
                min_mapped_reads=300,
                env=sandbox.env,
            )
            self.assertTrue(v_ok, v_msg)

        cnt_multi = int(
            subprocess.check_output(
                [SAMTOOLS_BIN, "view", "-c", "-F", "0x900", str(dest_multi)],
                text=True,
                env=sandbox.env,
            ).strip()
        )
        cnt_single = int(
            subprocess.check_output(
                [SAMTOOLS_BIN, "view", "-c", "-F", "0x900", str(dest_single)],
                text=True,
                env=sandbox.env,
            ).strip()
        )
        self.assertEqual(cnt_multi, self.total_real_pairs * 2)
        self.assertEqual(cnt_single, self.total_real_pairs * 2)

        # Verify `samtools merge -c -p` preserves a single unified @RG header and RG:Z: tag across chunks
        expected_rg_id = f"{multi_item['id']}_{multi_item['sra_accession']}"
        multi_hdr = subprocess.check_output(
            [SAMTOOLS_BIN, "view", "-H", str(dest_multi)],
            text=True,
            env=sandbox.env,
        )
        rg_hdr_lines = [ln for ln in multi_hdr.splitlines() if ln.startswith("@RG\t")]
        self.assertEqual(
            len(rg_hdr_lines),
            1,
            f"Expected 1 unified @RG header after samtools merge -c -p, got: {rg_hdr_lines}",
        )
        self.assertIn(f"ID:{expected_rg_id}", rg_hdr_lines[0])

        multi_records = subprocess.check_output(
            [SAMTOOLS_BIN, "view", str(dest_multi)],
            text=True,
            env=sandbox.env,
        ).splitlines()
        distinct_rg_tags = {
            tok
            for ln in multi_records
            if ln.strip()
            for tok in ln.split("\t")[11:]
            if tok.startswith("RG:Z:")
        }
        self.assertEqual(
            distinct_rg_tags,
            {f"RG:Z:{expected_rg_id}"},
            f"Expected 1 distinct RG:Z: tag across merged chunks, got: {distinct_rg_tags}",
        )

    def test_04_preemption_resume_mid_download_mid_split_mid_chunk_and_predownload_skip(self):
        """
        Real-data provenance: simulates Spot preemption at every boundary on
        P6_C08D2_COLO829_75pct_ERR4093259 backed by real NA12878 reads:
          1. Rejects partial `.part` / `.aria2` / `vdb-validate`-failing truncated `.sra`.
          2. Mid-split failure preserves valid `resume_<id>/<acc>.sra`, writes NO `.split_done`,
             and Attempt 2 reuses `<acc>.sra` without re-downloading while cleaning stale chunks.
          3. Mid-chunk failure after `chunk_000.cram` commits preserves `chunk_000.cram` +
             remaining `chunk_001..N.fq.gz` (with `<acc>.sra` already unlinked!).
          4. Attempt 3 with HTTP server offline skips SRA download completely (`.split_done`
             present), skips `chunk_000.cram` (`samtools quickcheck` pass, zero re-alignment),
             aligns remaining chunks, merges, validates, commits, and removes `resume_<id>`.
        """
        manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
        p6b_meta = next(it for it in manifest["items"] if it["id"] == "P6_C08D2_COLO829_75pct_ERR4093259")
        iid = p6b_meta["id"]
        acc = p6b_meta["sra_accession"]

        sandbox = self.mod.StudySandboxEnv(self.td_path / "resume_cache")
        sandbox.env["VARDICTRUST_LARGE_SRA_CHUNK_BYTES"] = "1024"
        sandbox.env["VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK"] = "60"

        state_dir = self.td_path / "shim_state"
        state_dir.mkdir(parents=True, exist_ok=True)
        fail_split_flag = state_dir / "fail_split_once"
        fail_chunk1_flag = state_dir / "fail_chunk1_once"
        bwa_log = state_dir / "bwa_calls.log"
        samdump_log = state_dir / "samdump_calls.log"

        shim_bin = self.td_path / "resume_shims"
        shim_bin.mkdir(parents=True, exist_ok=True)

        # vdb-validate shim: rejects any file starting with b"TRUNCATED"
        vdb_shim = shim_bin / "vdb-validate"
        vdb_shim.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            "p = pathlib.Path(sys.argv[-1])\n"
            "data = p.read_bytes()[:32]\n"
            "if data.startswith(b'TRUNCATED'):\n"
            "    sys.stderr.write('vdb-validate: truncated SRA archive\\n')\n"
            "    sys.exit(2)\n"
            "sys.exit(0)\n",
            encoding="utf-8",
        )
        vdb_shim.chmod(0o755)

        # sam-dump shim: emits partial SAM & fails non-zero when fail_split_flag exists
        samdump_shim = shim_bin / "sam-dump"
        samdump_shim.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            f"log_p = pathlib.Path({str(samdump_log)!r})\n"
            "with open(log_p, 'a', encoding='utf-8') as lf:\n"
            "    lf.write('sam-dump\\n')\n"
            f"sam_bytes = pathlib.Path({str(self.na12878_sam_with_0x900)!r}).read_bytes()\n"
            f"flag_p = pathlib.Path({str(fail_split_flag)!r})\n"
            "if flag_p.exists():\n"
            "    flag_p.unlink()\n"
            "    lines = sam_bytes.splitlines(keepends=True)\n"
            "    sys.stdout.buffer.write(b''.join(lines[:40]))\n"
            "    sys.stdout.buffer.flush()\n"
            "    sys.stderr.write('simulated Spot SIGTERM mid-split\\n')\n"
            "    sys.exit(143)\n"
            "sys.stdout.buffer.write(sam_bytes)\n",
            encoding="utf-8",
        )
        samdump_shim.chmod(0o755)

        # bwa wrapper: logs every invocation and fails once on the 2nd chunk when fail_chunk1_flag exists
        bwa_shim = shim_bin / "bwa"
        bwa_shim.write_text(
            f"#!{sys.executable}\n"
            "import os, pathlib, sys\n"
            "args = sys.argv[1:]\n"
            "if args and args[0] == 'mem':\n"
            f"    log_p = pathlib.Path({str(bwa_log)!r})\n"
            "    with open(log_p, 'a', encoding='utf-8') as lf:\n"
            "        lf.write(' '.join(args) + '\\n')\n"
            "    call_no = len(log_p.read_text(encoding='utf-8').splitlines())\n"
            f"    flag_c1 = pathlib.Path({str(fail_chunk1_flag)!r})\n"
            "    if call_no == 2 and flag_c1.exists():\n"
            "        flag_c1.unlink()\n"
            "        sys.stderr.write('simulated Spot preemption on chunk_001\\n')\n"
            "        sys.exit(143)\n"
            f"os.execv({BWA_BIN!r}, [{BWA_BIN!r}, *args])\n",
            encoding="utf-8",
        )
        bwa_shim.chmod(0o755)
        sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"

        serve_dir = self.td_path / "p6b_http"
        serve_dir.mkdir(parents=True, exist_ok=True)
        served_sra = serve_dir / f"{acc}.sra"
        served_sra.write_bytes(self.na12878_bam.read_bytes())

        resume_dir = sandbox.tmp_dir / f"resume_{iid}"
        resume_dir.mkdir(parents=True, exist_ok=True)
        # Pre-seed partial `.part` and truncated `.sra` to prove mid-download safety
        (resume_dir / f"{acc}.sra.deadbeef.part").write_bytes(b"PARTIAL_BYTES" * 500)
        (resume_dir / f"{acc}.sra").write_bytes(b"TRUNCATED_SRA" * 500)

        _CountingHTTPHandler.request_counts = {}
        handler = lambda *a, **kw: _CountingHTTPHandler(*a, directory=str(serve_dir), **kw)
        dest_cram = sandbox.prestage_dir / "pods" / "P6" / "ERR4093259.cram"
        refs = self._references_dict()
        sup = self.mod.ProcessGroupSupervisor()

        with _ReusableHTTPServer(("127.0.0.1", 0), handler) as httpd:
            port = httpd.server_address[1]
            threading.Thread(target=httpd.serve_forever, daemon=True).start()
            item = {
                **p6b_meta,
                "urls": [f"http://127.0.0.1:{port}/{acc}.sra"],
                "ref_fasta_id": "hs37d5",
            }

            # --- Attempt 0 (NO vdb-validate on PATH): incomplete <acc>.sra + <acc>.sra.aria2 MUST be unlinked & re-downloaded ---
            no_vdb_bin = self.td_path / "no_vdb_shims"
            no_vdb_bin.mkdir(parents=True, exist_ok=True)
            for tool_name in ("sam-dump", "bwa"):
                os.symlink(shim_bin / tool_name, no_vdb_bin / tool_name)
            orig_sb_path = sandbox.env["PATH"]
            filtered_path_entries = [
                p
                for p in orig_sb_path.split(os.pathsep)
                if p and p != str(shim_bin) and not (pathlib.Path(p) / "vdb-validate").exists()
            ]
            sandbox.env["PATH"] = os.pathsep.join([str(no_vdb_bin), *filtered_path_entries])
            self.assertIsNone(shutil.which("vdb-validate", path=sandbox.env["PATH"]))

            (resume_dir / f"{acc}.sra").write_bytes(b"ARIA2_INCOMPLETE_SRA" * 300)
            (resume_dir / f"{acc}.sra.aria2").write_bytes(b"\x00\x01aria2_ctrl")
            fail_split_flag.write_text("1", encoding="utf-8")
            ok0, msg0, _ = self.mod._execute_item(
                item=item,
                dest_path=dest_cram,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
                ignore_blackout=True,
            )
            self.assertFalse(ok0)
            self.assertIn("sra_chunked_split_fq_gz", msg0)
            self.assertEqual(
                _CountingHTTPHandler.request_counts.get(f"/{acc}.sra"),
                1,
                "Incomplete <acc>.sra + <acc>.sra.aria2 must be rejected & re-downloaded even without vdb-validate",
            )
            self.assertFalse((resume_dir / f"{acc}.sra.aria2").exists())
            self.assertEqual((resume_dir / f"{acc}.sra").read_bytes(), served_sra.read_bytes())

            # Restore full PATH (including vdb-validate shim) and test vdb-validate rejection of truncated .sra
            sandbox.env["PATH"] = orig_sb_path
            _CountingHTTPHandler.request_counts = {}
            (resume_dir / f"{acc}.sra.deadbeef.part").write_bytes(b"PARTIAL_BYTES" * 500)
            (resume_dir / f"{acc}.sra").write_bytes(b"TRUNCATED_SRA" * 500)

            # --- Attempt 1: Rejects truncated .sra, downloads fresh .sra, fails mid-split ---
            fail_split_flag.write_text("1", encoding="utf-8")
            ok1, msg1, _ = self.mod._execute_item(
                item=item,
                dest_path=dest_cram,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
                ignore_blackout=True,
            )
            self.assertFalse(ok1)
            self.assertIn("sra_chunked_split_fq_gz", msg1)
            self.assertEqual(_CountingHTTPHandler.request_counts.get(f"/{acc}.sra"), 1)
            self.assertFalse((resume_dir / f"{acc}.sra.deadbeef.part").exists())
            self.assertTrue((resume_dir / f"{acc}.sra").is_file(), "Valid downloaded .sra must survive mid-split failure")
            self.assertFalse((resume_dir / "chunks" / ".split_done").exists(), "No .split_done on mid-split failure")

            # Shut down HTTP server BEFORE Attempt 2 & 3 so ANY re-download attempt would fail immediately!
            httpd.shutdown()

        # Verify startup dead-PID orphan sweep NEVER touches persistent `resume_<item_id>`!
        orphan_rep = self.mod.sweep_dead_pid_item_orphans((sandbox.tmp_dir, sandbox.prestage_tmp_dir))
        self.assertEqual(orphan_rep["removed_dirs"], [])
        self.assertTrue((resume_dir / f"{acc}.sra").is_file())

        # Plant stale partial chunk artifacts before Attempt 2 re-split
        (resume_dir / "chunks").mkdir(parents=True, exist_ok=True)
        (resume_dir / "chunks" / "chunk_077.fq.gz").write_bytes(b"stale_partial")

        # --- Attempt 2: Reuses <acc>.sra without HTTP, completes split (unlinks .sra), aligns chunk_000, fails chunk_001 ---
        fail_chunk1_flag.write_text("1", encoding="utf-8")
        ok2, msg2, _ = self.mod._execute_item(
            item=item,
            dest_path=dest_cram,
            references=refs,
            sandbox=sandbox,
            max_rate_mbps=50,
            supervisor=sup,
            ignore_blackout=True,
        )
        self.assertFalse(ok2)
        self.assertIn("sra_bwa_chunk_align_chunk_001", msg2)
        self.assertEqual(_CountingHTTPHandler.request_counts.get(f"/{acc}.sra"), 1, "Must NOT re-download valid .sra")
        self.assertTrue((resume_dir / "chunks" / ".split_done").is_file())
        self.assertFalse((resume_dir / f"{acc}.sra").exists(), ".sra must be unlinked after .split_done")
        self.assertFalse((resume_dir / "chunks" / "chunk_077.fq.gz").exists(), "Stale partial chunks must be cleaned")
        self.assertTrue((resume_dir / "chunks" / "chunk_000.cram").is_file())
        self.assertFalse((resume_dir / "chunks" / "chunk_000.fq.gz").exists(), "chunk_000.fq.gz unlinked after .cram commit")
        self.assertFalse((resume_dir / "chunks" / "chunk_001.cram").exists())
        self.assertFalse((resume_dir / "chunks" / "chunk_001.cram.tmp").exists())
        self.assertTrue((resume_dir / "chunks" / "chunk_001.fq.gz").is_file(), "chunk_001.fq.gz preserved on chunk failure")

        # Plant a stale chunk_000.fq.gz to verify resume-skip cleans stale .fq.gz for already-verified chunk_000.cram
        (resume_dir / "chunks" / "chunk_000.fq.gz").write_bytes(b"stale_fq_after_cram")
        samdump_calls_before_a3 = len(samdump_log.read_text(encoding="utf-8").splitlines())
        bwa_calls_before_a3 = len(bwa_log.read_text(encoding="utf-8").splitlines())
        self.assertEqual(bwa_calls_before_a3, 2)  # chunk_000 succeeded + chunk_001 failed

        # --- Attempt 3: Pre-download skip (.split_done exists), skips verified chunk_000.cram, finishes & merges ---
        expected_chunks = (self.total_real_pairs + 60 - 1) // 60
        ok3, msg3, sz3 = self.mod._execute_item(
            item=item,
            dest_path=dest_cram,
            references=refs,
            sandbox=sandbox,
            max_rate_mbps=50,
            supervisor=sup,
            ignore_blackout=True,
        )
        self.assertTrue(ok3, msg3)
        self.assertGreater(sz3, 0)
        self.assertEqual(_CountingHTTPHandler.request_counts.get(f"/{acc}.sra"), 1, "Zero HTTP calls when .split_done exists")
        self.assertEqual(
            len(samdump_log.read_text(encoding="utf-8").splitlines()),
            samdump_calls_before_a3,
            "sam-dump must NOT re-run when .split_done already exists",
        )
        bwa_calls_after_a3 = len(bwa_log.read_text(encoding="utf-8").splitlines())
        self.assertEqual(
            bwa_calls_after_a3 - bwa_calls_before_a3,
            expected_chunks - 1,
            "chunk_000.cram must be resume-skipped without calling bwa mem again",
        )
        self.assertFalse(resume_dir.exists(), "resume_<item_id> must be removed after final merge commit")
        self.assertTrue(dest_cram.is_file())
        self.assertTrue(pathlib.Path(f"{dest_cram}.crai").is_file())
        v_ok, v_msg = self.mod.validate_cram_or_bam(
            dest_cram,
            expected_sq_md5={"1": self.m5_chr1},
            min_mapped_reads=300,
            env=sandbox.env,
        )
        self.assertTrue(v_ok, v_msg)

    def test_05_multi_run_chunked_sra_isolation_and_resume(self):
        """
        Real-data provenance: stages a 2-run paired `SRA_STREAM_BWA_CRAM` item combining
        real 1000G NA12878 and NA12889 reads (`len(urls) == 2`) to verify per-run
        `resume_<item_id>/run_<idx>_<acc>` isolation without clobbering.
        """
        sandbox = self.mod.StudySandboxEnv(self.td_path / "multirun_cache")
        sandbox.env["VARDICTRUST_LARGE_SRA_CHUNK_BYTES"] = "1024"
        sandbox.env["VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK"] = "80"

        shim_bin = self.td_path / "multirun_shims"
        shim_bin.mkdir(parents=True, exist_ok=True)
        fail_run2_once = self.td_path / "fail_run2_once"
        samdump_shim = shim_bin / "sam-dump"
        samdump_shim.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            "sra_name = pathlib.Path(sys.argv[-1]).name\n"
            "if 'ERR002' in sra_name:\n"
            f"    fl = pathlib.Path({str(fail_run2_once)!r})\n"
            "    if fl.exists():\n"
            "        fl.unlink()\n"
            "        sys.exit(143)\n"
            f"    sys.stdout.buffer.write(pathlib.Path({str(self.na12889_sam)!r}).read_bytes())\n"
            "else:\n"
            f"    sys.stdout.buffer.write(pathlib.Path({str(self.na12878_sam_with_0x900)!r}).read_bytes())\n",
            encoding="utf-8",
        )
        samdump_shim.chmod(0o755)
        sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"

        serve_dir = self.td_path / "multirun_http"
        serve_dir.mkdir(parents=True, exist_ok=True)
        (serve_dir / "ERR001.sra").write_bytes(self.na12878_bam.read_bytes())
        (serve_dir / "ERR002.sra").write_bytes(self.na12889_bam.read_bytes())

        _CountingHTTPHandler.request_counts = {}
        handler = lambda *a, **kw: _CountingHTTPHandler(*a, directory=str(serve_dir), **kw)
        dest_cram = sandbox.prestage_dir / "pods" / "P6" / "merged_2runs.cram"
        refs = self._references_dict()
        sup = self.mod.ProcessGroupSupervisor()

        with _ReusableHTTPServer(("127.0.0.1", 0), handler) as httpd:
            port = httpd.server_address[1]
            threading.Thread(target=httpd.serve_forever, daemon=True).start()
            multi_run_item = {
                "id": "P6_MULTI_RUN_TEST",
                "pod_id": "P6a",
                "dataset_id": "C03-D3",
                "retain_until_pod": "P6a",
                "transform_recipe": "SRA_STREAM_BWA_CRAM",
                "dest": "pods/P6/merged_2runs.cram",
                "urls": [
                    f"http://127.0.0.1:{port}/ERR001.sra",
                    f"http://127.0.0.1:{port}/ERR002.sra",
                ],
                "ref_fasta_id": "hs37d5",
            }

            # Attempt 1: Run 1 (ERR001) completes cleanly; Run 2 (ERR002) preempted mid-split
            fail_run2_once.write_text("1", encoding="utf-8")
            ok1, _msg1, _ = self.mod._execute_item(
                item=multi_run_item,
                dest_path=dest_cram,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
                ignore_blackout=True,
            )
            self.assertFalse(ok1)
            item_res = sandbox.tmp_dir / "resume_P6_MULTI_RUN_TEST"
            self.assertTrue((item_res / "acc_000_ERR001.cram").is_file(), "Completed Run 1 CRAM persisted")
            self.assertTrue((item_res / "run_001_ERR002" / "ERR002.sra").is_file(), "Run 2 .sra isolated in sub-dir")
            httpd.shutdown()

        # Attempt 2 (HTTP offline): skips Run 1 completely, reuses Run 2 .sra, merges both runs, cleans item_res
        ok2, msg2, sz2 = self.mod._execute_item(
            item=multi_run_item,
            dest_path=dest_cram,
            references=refs,
            sandbox=sandbox,
            max_rate_mbps=50,
            supervisor=sup,
            ignore_blackout=True,
        )
        self.assertTrue(ok2, msg2)
        self.assertGreater(sz2, 0)
        self.assertFalse((sandbox.tmp_dir / "resume_P6_MULTI_RUN_TEST").exists())
        v_ok, v_msg = self.mod.validate_cram_or_bam(
            dest_cram,
            expected_sq_md5={"1": self.m5_chr1},
            min_mapped_reads=800,
            env=sandbox.env,
        )
        self.assertTrue(v_ok, v_msg)

    def test_06_small_sra_below_threshold_and_single_end_preserve_exact_legacy_path(self):
        """
        Real-data provenance: verifies small SRAs (< threshold) and `paired=False`
        preserve the exact legacy `fasterq-dump` `build_sra_align_steps` execution
        path without invoking `sam-dump` or creating `resume_<item_id>`.
        """
        sandbox = self.mod.StudySandboxEnv(self.td_path / "legacy_cache")
        fq_gz = self.td_path / "real_na12878_pairs.fq.gz"
        with gzip.open(fq_gz, "wb", compresslevel=1) as gzf:
            gzf.write(self.interleaved_fq_bytes)

        shim_bin = self.td_path / "legacy_shims"
        shim_bin.mkdir(parents=True, exist_ok=True)
        fasterq_log = self.td_path / "fasterq_calls.log"

        # sam-dump shim fails hard if called on legacy small-SRA or paired=False items!
        samdump_forbid = shim_bin / "sam-dump"
        samdump_forbid.write_text(
            f"#!{sys.executable}\n"
            "import sys\n"
            "sys.stderr.write('FORBIDDEN: sam-dump called on legacy path!\\n')\n"
            "sys.exit(99)\n",
            encoding="utf-8",
        )
        samdump_forbid.chmod(0o755)

        fasterq_shim = shim_bin / "fasterq-dump"
        fasterq_shim.write_text(
            f"#!{sys.executable}\n"
            "import gzip, pathlib, sys\n"
            f"with open({str(fasterq_log)!r}, 'a', encoding='utf-8') as lf:\n"
            "    lf.write(' '.join(sys.argv[1:]) + '\\n')\n"
            f"with gzip.open({str(fq_gz)!r}, 'rb') as fh:\n"
            "    sys.stdout.buffer.write(fh.read())\n",
            encoding="utf-8",
        )
        fasterq_shim.chmod(0o755)
        sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"

        # 1) Direct build_sra_align_steps check for paired=True and paired=False
        pe_steps = self.mod.build_sra_align_steps(
            recipe="SRA_STREAM_BWA_CRAM",
            sra_path=self.td_path / "SRR_SMALL.sra",
            work_dir=self.td_path / "w_pe",
            ref_fasta=self.local_ref,
            align_index=self.local_ref,
            out_cram=self.td_path / "pe.cram",
            sample_name="NA12878",
            library_id="LIB_PE",
            paired=True,
            env=sandbox.env,
        )
        self.assertEqual([s.label for s in pe_steps], ["sra_bwa_stream_align", "samtools_sort_cram31"])
        self.assertIn("fasterq-dump", pe_steps[0].rendered_command())
        self.assertIn(" -p ", pe_steps[0].rendered_command())

        se_steps = self.mod.build_sra_align_steps(
            recipe="SRA_STREAM_BWA_CRAM",
            sra_path=self.td_path / "SRR_SE.sra",
            work_dir=self.td_path / "w_se",
            ref_fasta=self.local_ref,
            align_index=self.local_ref,
            out_cram=self.td_path / "se.cram",
            sample_name="NA12878",
            library_id="LIB_SE",
            paired=False,
            env=sandbox.env,
        )
        self.assertEqual([s.label for s in se_steps], ["sra_bwa_stream_align", "samtools_sort_cram31"])
        self.assertNotIn(" -p ", se_steps[0].rendered_command())

        # 2) Full _execute_item check for small SRA (< 20 GiB default) and large SRA with paired=False
        serve_dir = self.td_path / "legacy_http"
        serve_dir.mkdir(parents=True, exist_ok=True)
        (serve_dir / "SRR_LEGACY.sra").write_bytes(self.na12878_bam.read_bytes())
        refs = self._references_dict()
        sup = self.mod.ProcessGroupSupervisor()
        handler = lambda *a, **kw: _CountingHTTPHandler(*a, directory=str(serve_dir), **kw)

        with _ReusableHTTPServer(("127.0.0.1", 0), handler) as httpd:
            port = httpd.server_address[1]
            threading.Thread(target=httpd.serve_forever, daemon=True).start()
            sra_url = f"http://127.0.0.1:{port}/SRR_LEGACY.sra"

            # 2a) Small SRA (< default 20 GiB threshold), paired=True -> legacy fasterq-dump
            small_item = {
                "id": "P1_SMALL_PAIRED_LEGACY",
                "pod_id": "P1",
                "dataset_id": "C02-D1",
                "retain_until_pod": "P1",
                "transform_recipe": "SRA_STREAM_BWA_CRAM",
                "dest": "a1_cram/small_paired.cram",
                "urls": [sra_url],
                "sra_accession": "SRR_LEGACY",
                "paired": True,
                "ref_fasta_id": "hs37d5",
            }
            dest_small = sandbox.prestage_dir / "a1_cram" / "small_paired.cram"
            ok_sm, msg_sm, _ = self.mod._execute_item(
                item=small_item,
                dest_path=dest_small,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
                ignore_blackout=True,
            )
            self.assertTrue(ok_sm, msg_sm)
            self.assertFalse((sandbox.tmp_dir / "resume_P1_SMALL_PAIRED_LEGACY").exists())

            # 2b) Large SRA (>= threshold via env override = 100 bytes), but paired=False -> legacy fasterq-dump!
            sandbox.env["VARDICTRUST_LARGE_SRA_CHUNK_BYTES"] = "100"
            se_large_item = {
                "id": "P1_LARGE_SE_LEGACY",
                "pod_id": "P1",
                "dataset_id": "C02-D1",
                "retain_until_pod": "P1",
                "transform_recipe": "SRA_STREAM_BWA_CRAM",
                "dest": "a1_cram/large_se.cram",
                "urls": [sra_url],
                "sra_accession": "SRR_LEGACY",
                "paired": False,
                "ref_fasta_id": "hs37d5",
            }
            dest_se = sandbox.prestage_dir / "a1_cram" / "large_se.cram"
            ok_se, msg_se, _ = self.mod._execute_item(
                item=se_large_item,
                dest_path=dest_se,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
                ignore_blackout=True,
            )
            httpd.shutdown()

        self.assertTrue(ok_se, msg_se)
        self.assertFalse((sandbox.tmp_dir / "resume_P1_LARGE_SE_LEGACY").exists())
        self.assertEqual(len(fasterq_log.read_text(encoding="utf-8").splitlines()), 2)

    def test_07_chunked_sra_samdump_rx_cram_preserves_rx_qx_mi_tags_resume_and_legacy_small_path(self):
        """
        Real-data provenance: loads verbatim P1_C04D3_ROC1_SampleC_SRR13386676
        (33.53 GB `SRA_SAMDUMP_RX_CRAM`) from config/plane0_pods_manifest.json and
        aligns real 1000G NA12878 reads annotated with `RX:Z`, `QX:Z`, `MI:Z` UMI tags
        across multi-chunk Phase A -> B -> C (+ mid-chunk preemption resume) and
        compares verbatim tag preservation against the `< 20 GiB` legacy path.
        """
        manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
        roc_meta = next(it for it in manifest["items"] if it["id"] == "P1_C04D3_ROC1_SampleC_SRR13386676")
        self.assertEqual(roc_meta["transform_recipe"], "SRA_SAMDUMP_RX_CRAM")
        acc = roc_meta["sra_accession"]

        sandbox = self.mod.StudySandboxEnv(self.td_path / "rx_chunk_cache")

        # Annotate real NA12878 SAM alignments with deterministic per-QNAME RX/QX/MI tags
        rx_sam_path = self.td_path / "na12878_rx_tagged.sam"
        expected_tags_by_qname: dict[str, tuple[str, str, str]] = {}
        bases = ("A", "C", "G", "T")
        out_sam_lines: list[str] = []
        qname_order: dict[str, int] = {}
        for raw_ln in self.na12878_sam_with_0x900.read_text(encoding="utf-8").splitlines():
            if raw_ln.startswith("@"):
                out_sam_lines.append(raw_ln)
                continue
            cols = raw_ln.split("\t")
            qname = cols[0]
            mol_idx = qname_order.setdefault(qname, len(qname_order) + 1)
            umi_a = "".join(bases[(mol_idx >> (2 * k)) & 3] for k in range(4))
            umi_b = "".join(bases[((mol_idx + 7) >> (2 * k)) & 3] for k in range(4))
            rx_tag = f"RX:Z:{umi_a}-{umi_b}"
            qx_tag = "QX:Z:FFFF-IIII"
            mi_tag = f"MI:Z:mol_{mol_idx:04d}"
            expected_tags_by_qname[qname] = (rx_tag, qx_tag, mi_tag)
            kept_aux = [t for t in cols[11:] if not t.startswith(("RX:", "QX:", "MI:"))]
            out_sam_lines.append("\t".join([*cols[:11], *kept_aux, rx_tag, qx_tag, mi_tag]))
        rx_sam_path.write_text("\n".join(out_sam_lines) + "\n", encoding="utf-8")

        shim_bin = self.td_path / "rx_shims"
        shim_bin.mkdir(parents=True, exist_ok=True)
        fail_c1_flag = self.td_path / "fail_rx_chunk1_once"
        bwa_log = self.td_path / "rx_bwa_calls.log"

        samdump_shim = shim_bin / "sam-dump"
        samdump_shim.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            f"sys.stdout.buffer.write(pathlib.Path({str(rx_sam_path)!r}).read_bytes())\n",
            encoding="utf-8",
        )
        samdump_shim.chmod(0o755)

        bwa_shim = shim_bin / "bwa"
        bwa_shim.write_text(
            f"#!{sys.executable}\n"
            "import os, pathlib, sys\n"
            "args = sys.argv[1:]\n"
            "if args and args[0] == 'mem':\n"
            f"    log_p = pathlib.Path({str(bwa_log)!r})\n"
            "    with open(log_p, 'a', encoding='utf-8') as lf:\n"
            "        lf.write(' '.join(args) + '\\n')\n"
            "    call_no = len(log_p.read_text(encoding='utf-8').splitlines())\n"
            f"    fl = pathlib.Path({str(fail_c1_flag)!r})\n"
            "    if call_no == 2 and fl.exists():\n"
            "        fl.unlink()\n"
            "        sys.exit(143)\n"
            f"os.execv({BWA_BIN!r}, [{BWA_BIN!r}, *args])\n",
            encoding="utf-8",
        )
        bwa_shim.chmod(0o755)
        sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"

        serve_dir = self.td_path / "rx_http"
        serve_dir.mkdir(parents=True, exist_ok=True)
        (serve_dir / f"{acc}.sra").write_bytes(self.na12878_bam.read_bytes())
        _CountingHTTPHandler.request_counts = {}
        handler = lambda *a, **kw: _CountingHTTPHandler(*a, directory=str(serve_dir), **kw)
        refs = self._references_dict()
        sup = self.mod.ProcessGroupSupervisor()

        dest_chunked = sandbox.prestage_dir / "a1_cram" / "rx_chunked.cram"
        dest_legacy = sandbox.prestage_dir / "a1_cram" / "rx_legacy_small.cram"

        with _ReusableHTTPServer(("127.0.0.1", 0), handler) as httpd:
            port = httpd.server_address[1]
            threading.Thread(target=httpd.serve_forever, daemon=True).start()
            sra_url = f"http://127.0.0.1:{port}/{acc}.sra"

            # 1) Small SRA (< default 20 GiB threshold) stays 100% on legacy SRA_SAMDUMP_RX_CRAM path
            small_rx_item = {
                **roc_meta,
                "id": "P1_RX_SMALL_LEGACY",
                "urls": [sra_url],
                "ref_fasta_id": "hs37d5",
            }
            ok_leg, msg_leg, _ = self.mod._execute_item(
                item=small_rx_item,
                dest_path=dest_legacy,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
                ignore_blackout=True,
            )
            self.assertTrue(ok_leg, msg_leg)
            self.assertFalse((sandbox.tmp_dir / "resume_P1_RX_SMALL_LEGACY").exists())
            self.assertEqual(len(bwa_log.read_text(encoding="utf-8").splitlines()), 1)

            # 2) Large SRA (>= threshold, 55 pairs/chunk -> 4 chunks) with mid-chunk preemption + offline resume
            bwa_log.unlink()
            sandbox.env["VARDICTRUST_LARGE_SRA_CHUNK_BYTES"] = "1024"
            sandbox.env["VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK"] = "55"
            chunked_rx_item = {
                **roc_meta,
                "urls": [sra_url],
                "ref_fasta_id": "hs37d5",
            }
            fail_c1_flag.write_text("1", encoding="utf-8")
            ok_pre, msg_pre, _ = self.mod._execute_item(
                item=chunked_rx_item,
                dest_path=dest_chunked,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
                ignore_blackout=True,
            )
            self.assertFalse(ok_pre)
            self.assertIn("sra_bwa_chunk_align_chunk_001", msg_pre)
            rx_resume_dir = sandbox.tmp_dir / f"resume_{roc_meta['id']}"
            self.assertTrue((rx_resume_dir / "chunks" / ".split_done").is_file())
            self.assertTrue((rx_resume_dir / "chunks" / "chunk_000.cram").is_file())
            httpd.shutdown()

        # Resume with HTTP server offline: skips download & chunk_000, aligns remaining chunks, merges -c -p
        ok_ch, msg_ch, sz_ch = self.mod._execute_item(
            item=chunked_rx_item,
            dest_path=dest_chunked,
            references=refs,
            sandbox=sandbox,
            max_rate_mbps=50,
            supervisor=sup,
            ignore_blackout=True,
        )
        self.assertTrue(ok_ch, msg_ch)
        self.assertGreater(sz_ch, 0)
        self.assertFalse(rx_resume_dir.exists())
        for bwa_call in bwa_log.read_text(encoding="utf-8").splitlines():
            self.assertIn(" -p -C ", f" {bwa_call} ")

        # Verify EVERY aligned primary read in dest_chunked preserves verbatim RX, QX, MI tags and 1 unified @RG!
        hdr_txt = subprocess.check_output(
            [SAMTOOLS_BIN, "view", "-H", str(dest_chunked)],
            text=True,
            env=sandbox.env,
        )
        rg_hdrs = [ln for ln in hdr_txt.splitlines() if ln.startswith("@RG\t")]
        expected_rg_id = f"{roc_meta['id']}_{acc}"
        self.assertEqual(len(rg_hdrs), 1, rg_hdrs)
        self.assertIn(f"ID:{expected_rg_id}", rg_hdrs[0])

        view_lines = subprocess.check_output(
            [SAMTOOLS_BIN, "view", "-F", "0x900", str(dest_chunked)],
            text=True,
            env=sandbox.env,
        ).splitlines()
        self.assertEqual(len(view_lines), self.total_real_pairs * 2)

        rg_tags_seen: set[str] = set()
        for vln in view_lines:
            cols = vln.split("\t")
            qname = cols[0]
            aux = cols[11:]
            exp_rx, exp_qx, exp_mi = expected_tags_by_qname[qname]
            self.assertIn(exp_rx, aux, f"Missing/corrupt RX tag on {qname}: {aux}")
            self.assertIn(exp_qx, aux, f"Missing/corrupt QX tag on {qname}: {aux}")
            self.assertIn(exp_mi, aux, f"Missing/corrupt MI tag on {qname}: {aux}")
            for tok in aux:
                if tok.startswith("RG:Z:"):
                    rg_tags_seen.add(tok)
        self.assertEqual(rg_tags_seen, {f"RG:Z:{expected_rg_id}"})

        # Verify legacy small CRAM and chunked merged CRAM produce identical (QNAME, FLAG&0xC0, RX, QX, MI) tuples!
        legacy_lines = subprocess.check_output(
            [SAMTOOLS_BIN, "view", "-F", "0x900", str(dest_legacy)],
            text=True,
            env=sandbox.env,
        ).splitlines()

        def _extract_umi_tuples(sam_rows: list[str]) -> list[tuple[str, int, str, str, str]]:
            out: list[tuple[str, int, str, str, str]] = []
            for row in sam_rows:
                c = row.split("\t")
                tags = {t[:2]: t for t in c[11:] if len(t) > 5 and t[2] == ":"}
                out.append((c[0], int(c[1]) & 0xC0, tags["RX"], tags["QX"], tags["MI"]))
            return sorted(out)

        self.assertEqual(_extract_umi_tuples(view_lines), _extract_umi_tuples(legacy_lines))

    def _build_err_pair_fastq_bytes(self, *, inject_mismatch: bool = False) -> bytes:
        out: list[bytes] = []
        for idx in range(self.total_real_pairs):
            base = idx * 8
            r1_seq, r1_plus, r1_qual = self.interleaved_lines[base + 1 : base + 4]
            r2_seq, r2_plus, r2_qual = self.interleaved_lines[base + 5 : base + 8]
            if inject_mismatch and idx == 1:
                h1 = f"@ERR4093259.{idx + 1}/1\n".encode("ascii")
                h2 = f"@ERR4093259.{idx + 2}/1\n".encode("ascii")
            else:
                h1 = f"@ERR4093259.{idx + 1}/1\n".encode("ascii")
                h2 = f"@ERR4093259.{idx + 1}/2\n".encode("ascii")
            out.extend((h1, r1_seq, r1_plus, r1_qual, h2, r2_seq, r2_plus, r2_qual))
        return b"".join(out)

    def test_09_fasterq_dump_fast_path_replaces_samdump_and_validates_args(self):
        sandbox = self.mod.StudySandboxEnv(self.td_path / "fq_fast_cache")
        shim_bin = self.td_path / "fq_fast_shims"
        shim_bin.mkdir(parents=True, exist_ok=True)
        fq_log = self.td_path / "fq_calls.log"
        fq_data = self.td_path / "err_paired.fq"
        fq_data.write_bytes(self._build_err_pair_fastq_bytes())

        fq_shim = shim_bin / "fasterq-dump"
        fq_shim.write_text(
            f"#!{sys.executable}\n"
            "import json, pathlib, sys\n"
            "args = sys.argv[1:]\n"
            f"with open({str(fq_log)!r}, 'a', encoding='utf-8') as lf:\n"
            "    lf.write(json.dumps(args) + '\\n')\n"
            "if 'only' in args and '--size-check' in args:\n"
            "    print('SEQ.avg_bio_reads_per_spot = 2')\n"
            "    print('SEQ.avg_tech_reads_per_spot = 0')\n"
            "    print('disk-limit(s) not exeeded!')\n"
            "    sys.exit(0)\n"
            f"sys.stdout.buffer.write(pathlib.Path({str(fq_data)!r}).read_bytes())\n",
            encoding="utf-8",
        )
        fq_shim.chmod(0o755)

        samdump_forbid = shim_bin / "sam-dump"
        samdump_forbid.write_text(
            f"#!{sys.executable}\n"
            "import sys\n"
            "sys.stderr.write('FORBIDDEN: sam-dump must not be called on fasterq fast path\\n')\n"
            "sys.exit(99)\n",
            encoding="utf-8",
        )
        samdump_forbid.chmod(0o755)

        sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"
        sandbox.env["VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK"] = "55"
        resume_dir = sandbox.tmp_dir / "resume_fq_fast"
        resume_dir.mkdir(parents=True, exist_ok=True)
        sra_p = resume_dir / "ERR4093259.sra"
        sra_p.write_bytes(self.na12878_bam.read_bytes())
        out_cram = sandbox.prestage_dir / "pods" / "P6" / "fq_fast.cram"
        out_cram.parent.mkdir(parents=True, exist_ok=True)

        plan = self.mod.solve_recipe_thread_plan(32, 128)
        ok, msg, sz = self.mod.run_chunked_sra_bwa_cram(
            sra_path=sra_p,
            resume_dir=resume_dir,
            ref_fasta=self.local_ref,
            align_index=self.local_ref,
            out_cram=out_cram,
            sample_name="COLO829",
            library_id="ERR4093259",
            preserve_rx_tags=False,
            env=sandbox.env,
            supervisor=self.mod.ProcessGroupSupervisor(),
            thread_plan=plan,
            ignore_blackout=True,
        )
        self.assertTrue(ok, msg)
        self.assertGreater(sz, 0)
        self.assertFalse((resume_dir / "fasterq_tmp").exists())
        self.assertTrue(out_cram.is_file())
        self.assertTrue(pathlib.Path(f"{out_cram}.crai").is_file())

        calls = [json.loads(ln) for ln in fq_log.read_text(encoding="utf-8").splitlines()]
        self.assertEqual(len(calls), 2, calls)
        probe_args, stream_args = calls
        for expected_tok in ("--split-spot", "--stdout", "-x", "-e", "16", "-m", "1G", "-b", "4M", "-c", "50M"):
            self.assertIn(expected_tok, probe_args)
        for expected_tok in ("--split-spot", "--stdout", "off", "-e", "16", "-m", "1G", "-b", "4M", "-c", "50M"):
            self.assertIn(expected_tok, stream_args)
        self.assertIn("--size-check", stream_args)
        self.assertEqual(stream_args[stream_args.index("--size-check") + 1], "off")

        mapped = int(
            subprocess.check_output(
                [SAMTOOLS_BIN, "view", "-c", "-F", "0x904", str(out_cram)],
                text=True,
                env=sandbox.env,
            ).strip()
        )
        self.assertGreater(mapped, 0)

    def test_10_fasterq_dump_fallback_to_samdump_on_size_check_and_pair_id_mismatch(self):
        refs = self._references_dict()
        _ = refs
        bad_fq = self.td_path / "err_mismatch.fq"
        bad_fq.write_bytes(self._build_err_pair_fastq_bytes(inject_mismatch=True))

        for mode in ("size_check_fail", "pair_id_mismatch"):
            with self.subTest(mode=mode):
                sandbox = self.mod.StudySandboxEnv(self.td_path / f"fb_{mode}_cache")
                shim_bin = self.td_path / f"fb_{mode}_shims"
                shim_bin.mkdir(parents=True, exist_ok=True)
                samdump_log = self.td_path / f"fb_{mode}_samdump.log"

                fq_shim = shim_bin / "fasterq-dump"
                if mode == "size_check_fail":
                    fq_shim.write_text(
                        f"#!{sys.executable}\n"
                        "import sys\n"
                        "sys.stderr.write('disk-limit exeeded!\\n')\n"
                        "sys.exit(3)\n",
                        encoding="utf-8",
                    )
                else:
                    fq_shim.write_text(
                        f"#!{sys.executable}\n"
                        "import pathlib, sys\n"
                        "args = sys.argv[1:]\n"
                        "if 'only' in args and '--size-check' in args:\n"
                        "    print('SEQ.avg_bio_reads_per_spot = 2')\n"
                        "    print('SEQ.avg_tech_reads_per_spot = 0')\n"
                        "    sys.exit(0)\n"
                        f"sys.stdout.buffer.write(pathlib.Path({str(bad_fq)!r}).read_bytes())\n",
                        encoding="utf-8",
                    )
                fq_shim.chmod(0o755)

                samdump_shim = shim_bin / "sam-dump"
                samdump_shim.write_text(
                    f"#!{sys.executable}\n"
                    "import pathlib, sys\n"
                    f"with open({str(samdump_log)!r}, 'a', encoding='utf-8') as lf:\n"
                    "    lf.write('sam-dump\\n')\n"
                    f"sys.stdout.buffer.write(pathlib.Path({str(self.na12878_sam_with_0x900)!r}).read_bytes())\n",
                    encoding="utf-8",
                )
                samdump_shim.chmod(0o755)

                sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"
                sandbox.env["VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK"] = "55"
                resume_dir = sandbox.tmp_dir / f"resume_fb_{mode}"
                resume_dir.mkdir(parents=True, exist_ok=True)
                sra_p = resume_dir / "ERR4093259.sra"
                sra_p.write_bytes(self.na12878_bam.read_bytes())
                out_cram = sandbox.prestage_dir / "pods" / "P6" / f"fb_{mode}.cram"
                out_cram.parent.mkdir(parents=True, exist_ok=True)

                ok, msg, sz = self.mod.run_chunked_sra_bwa_cram(
                    sra_path=sra_p,
                    resume_dir=resume_dir,
                    ref_fasta=self.local_ref,
                    align_index=self.local_ref,
                    out_cram=out_cram,
                    sample_name="COLO829",
                    library_id="ERR4093259",
                    preserve_rx_tags=False,
                    env=sandbox.env,
                    supervisor=self.mod.ProcessGroupSupervisor(),
                    thread_plan=self.mod.solve_recipe_thread_plan(32, 128),
                    ignore_blackout=True,
                )
                self.assertTrue(ok, msg)
                self.assertGreater(sz, 0)
                self.assertFalse((resume_dir / "fasterq_tmp").exists())
                self.assertTrue(samdump_log.is_file())
                self.assertEqual(len(samdump_log.read_text(encoding="utf-8").splitlines()), 1)
                self.assertTrue(out_cram.is_file())
                self.assertTrue(pathlib.Path(f"{out_cram}.crai").is_file())

    def test_11_preserve_rx_tags_bypasses_fasterq_dump(self):
        sandbox = self.mod.StudySandboxEnv(self.td_path / "rx_bypass_cache")
        shim_bin = self.td_path / "rx_bypass_shims"
        shim_bin.mkdir(parents=True, exist_ok=True)
        samdump_log = self.td_path / "rx_bypass_samdump.log"

        fq_forbid = shim_bin / "fasterq-dump"
        fq_forbid.write_text(
            f"#!{sys.executable}\n"
            "import sys\n"
            "sys.stderr.write('FORBIDDEN: fasterq-dump must not run when preserve_rx_tags=True\\n')\n"
            "sys.exit(99)\n",
            encoding="utf-8",
        )
        fq_forbid.chmod(0o755)

        samdump_shim = shim_bin / "sam-dump"
        samdump_shim.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            f"with open({str(samdump_log)!r}, 'a', encoding='utf-8') as lf:\n"
            "    lf.write('sam-dump\\n')\n"
            f"sys.stdout.buffer.write(pathlib.Path({str(self.na12878_sam_with_0x900)!r}).read_bytes())\n",
            encoding="utf-8",
        )
        samdump_shim.chmod(0o755)

        sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"
        sandbox.env["VARDICTRUST_LARGE_SRA_PAIRS_PER_CHUNK"] = "55"
        resume_dir = sandbox.tmp_dir / "resume_rx_bypass"
        resume_dir.mkdir(parents=True, exist_ok=True)
        sra_p = resume_dir / "RXTEST.sra"
        sra_p.write_bytes(self.na12878_bam.read_bytes())
        out_cram = sandbox.prestage_dir / "pods" / "P1" / "rx_bypass.cram"
        out_cram.parent.mkdir(parents=True, exist_ok=True)

        ok, msg, sz = self.mod.run_chunked_sra_bwa_cram(
            sra_path=sra_p,
            resume_dir=resume_dir,
            ref_fasta=self.local_ref,
            align_index=self.local_ref,
            out_cram=out_cram,
            sample_name="RX",
            library_id="RXTEST",
            preserve_rx_tags=True,
            env=sandbox.env,
            supervisor=self.mod.ProcessGroupSupervisor(),
            thread_plan=self.mod.solve_recipe_thread_plan(32, 128),
            ignore_blackout=True,
        )
        self.assertTrue(ok, msg)
        self.assertGreater(sz, 0)
        self.assertEqual(len(samdump_log.read_text(encoding="utf-8").splitlines()), 1)

    def test_12_fasterq_dump_sigterm_fails_closed_without_samdump_fallback(self):
        sandbox = self.mod.StudySandboxEnv(self.td_path / "sigterm_cache")
        shim_bin = self.td_path / "sigterm_shims"
        shim_bin.mkdir(parents=True, exist_ok=True)
        samdump_log = self.td_path / "sigterm_samdump.log"

        fq_shim = shim_bin / "fasterq-dump"
        fq_shim.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            "args = sys.argv[1:]\n"
            "if 'only' in args and '--size-check' in args:\n"
            "    print('SEQ.avg_bio_reads_per_spot = 2')\n"
            "    print('SEQ.avg_tech_reads_per_spot = 0')\n"
            "    sys.exit(0)\n"
            "tmp_dir = pathlib.Path(args[args.index('-t') + 1])\n"
            "tmp_dir.mkdir(parents=True, exist_ok=True)\n"
            "(tmp_dir / 'partial.tmp').write_bytes(b'x' * 16)\n"
            "sys.stderr.write('simulated Spot SIGTERM\\n')\n"
            "sys.exit(143)\n",
            encoding="utf-8",
        )
        fq_shim.chmod(0o755)

        samdump_forbid = shim_bin / "sam-dump"
        samdump_forbid.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            f"with open({str(samdump_log)!r}, 'a', encoding='utf-8') as lf:\n"
            "    lf.write('sam-dump\\n')\n"
            "sys.exit(99)\n",
            encoding="utf-8",
        )
        samdump_forbid.chmod(0o755)

        sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"
        resume_dir = sandbox.tmp_dir / "resume_sigterm"
        resume_dir.mkdir(parents=True, exist_ok=True)
        sra_p = resume_dir / "ERR4093259.sra"
        sra_p.write_bytes(self.na12878_bam.read_bytes())
        out_cram = sandbox.prestage_dir / "pods" / "P6" / "sigterm.cram"
        out_cram.parent.mkdir(parents=True, exist_ok=True)

        ok, msg, sz = self.mod.run_chunked_sra_bwa_cram(
            sra_path=sra_p,
            resume_dir=resume_dir,
            ref_fasta=self.local_ref,
            align_index=self.local_ref,
            out_cram=out_cram,
            sample_name="COLO829",
            library_id="ERR4093259",
            preserve_rx_tags=False,
            env=sandbox.env,
            supervisor=self.mod.ProcessGroupSupervisor(),
            thread_plan=self.mod.solve_recipe_thread_plan(32, 128),
            ignore_blackout=True,
        )
        self.assertFalse(ok)
        self.assertEqual(sz, 0)
        self.assertIn("sra_chunked_split_fq_gz", msg)
        self.assertFalse(samdump_log.exists(), "sam-dump must NOT run after SIGTERM preemption")
        self.assertFalse((resume_dir / "fasterq_tmp").exists())
        self.assertFalse((resume_dir / "chunks" / ".split_done").exists())

    def test_13_vdb_ok_stamp_skips_repeat_validate_and_invalidates_on_change(self):
        vdb_dir = self.td_path / "vdb_stamp_test"
        vdb_dir.mkdir(parents=True, exist_ok=True)
        sra_p = vdb_dir / "ERR4093259.sra"
        sra_p.write_bytes(self.na12878_bam.read_bytes())
        vdb_log = vdb_dir / "vdb_calls.log"
        fail_flag = vdb_dir / "fail_vdb"
        vdb_shim = vdb_dir / "vdb-validate"
        vdb_shim.write_text(
            f"#!{sys.executable}\n"
            "import pathlib, sys\n"
            f"with open({str(vdb_log)!r}, 'a', encoding='utf-8') as lf:\n"
            "    lf.write('call\\n')\n"
            f"if pathlib.Path({str(fail_flag)!r}).exists():\n"
            "    sys.stderr.write('corrupt sra\\n')\n"
            "    sys.exit(2)\n"
            "sys.exit(0)\n",
            encoding="utf-8",
        )
        vdb_shim.chmod(0o755)
        stamp_p = pathlib.Path(f"{sra_p}.vdb_ok")
        sup = self.mod.ProcessGroupSupervisor()

        # 1st call runs vdb-validate and creates .vdb_ok stamp
        self.assertTrue(self.mod._is_reusable_sra_archive(sra_p, vdb_val=str(vdb_shim), supervisor=sup))
        self.assertTrue(stamp_p.is_file())
        self.assertEqual(len(vdb_log.read_text(encoding="utf-8").splitlines()), 1)

        # 2nd call on unchanged file skips vdb-validate
        self.assertTrue(self.mod._is_reusable_sra_archive(sra_p, vdb_val=str(vdb_shim), supervisor=sup))
        self.assertEqual(len(vdb_log.read_text(encoding="utf-8").splitlines()), 1)

        # Modifying mtime_ns invalidates the stamp and re-runs vdb-validate
        st = sra_p.stat()
        os.utime(sra_p, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000))
        self.assertTrue(self.mod._is_reusable_sra_archive(sra_p, vdb_val=str(vdb_shim), supervisor=sup))
        self.assertEqual(len(vdb_log.read_text(encoding="utf-8").splitlines()), 2)

        # Failed vdb-validate unlinks .vdb_ok and returns False
        fail_flag.write_text("1", encoding="utf-8")
        sra_p.write_bytes(self.na12878_bam.read_bytes() + b"x")
        self.assertFalse(self.mod._is_reusable_sra_archive(sra_p, vdb_val=str(vdb_shim), supervisor=sup))
        self.assertFalse(stamp_p.exists())
        self.assertEqual(len(vdb_log.read_text(encoding="utf-8").splitlines()), 3)

    def test_14_bwa_mem2_chunked_fast_path_detection_disable_and_fallback(self):
        real_bwa = shutil.which(BWA_BIN) or BWA_BIN
        # Pre-split real paired FASTQ chunk bytes once for fast Phase B checks
        fq_bytes = self._build_err_pair_fastq_bytes()

        for mode in ("fast_path", "missing_sidecar", "empty_sidecar", "disabled_env"):
            with self.subTest(mode=mode):
                sandbox = self.mod.StudySandboxEnv(self.td_path / f"bm2_{mode}_cache")
                shim_bin = self.td_path / f"bm2_{mode}_shims"
                shim_bin.mkdir(parents=True, exist_ok=True)
                bm2_log = self.td_path / f"bm2_{mode}_bm2.log"
                bwa_log = self.td_path / f"bm2_{mode}_bwa.log"

                ref_dir = self.td_path / f"bm2_{mode}_ref"
                ref_dir.mkdir(parents=True, exist_ok=True)
                ref_fa = ref_dir / "hs37d5.fa"
                if not ref_fa.exists():
                    for ext in ("", ".fai", ".amb", ".ann", ".bwt", ".pac", ".sa"):
                        src = pathlib.Path(str(self.local_ref) + ext)
                        dst = pathlib.Path(str(ref_fa) + ext)
                        shutil.copy2(src, dst)

                bm2_dir = ref_dir / "bwamem2"
                bm2_dir.mkdir(parents=True, exist_ok=True)
                bm2_prefix = bm2_dir / ref_fa.name
                for ext in self.mod.BWA_MEM2_INDEX_EXTS:
                    pathlib.Path(str(bm2_prefix) + ext).write_bytes(b"ok")
                if mode == "missing_sidecar":
                    pathlib.Path(str(bm2_prefix) + ".bwt.2bit.64").unlink()
                elif mode == "empty_sidecar":
                    pathlib.Path(str(bm2_prefix) + ".0123").write_bytes(b"")

                if mode == "fast_path":
                    bm2_shim = shim_bin / "bwa-mem2"
                    bm2_shim.write_text(
                        f"#!{sys.executable}\n"
                        "import json, os, sys\n"
                        "args = sys.argv[1:]\n"
                        f"with open({str(bm2_log)!r}, 'a', encoding='utf-8') as lf:\n"
                        "    lf.write(json.dumps(args) + '\\n')\n"
                        f"idx = args.index({str(bm2_prefix)!r})\n"
                        f"args[idx] = {str(ref_fa)!r}\n"
                        f"os.execv({real_bwa!r}, [{real_bwa!r}, *args])\n",
                        encoding="utf-8",
                    )
                    bm2_shim.chmod(0o755)
                    bwa_forbid = shim_bin / "bwa"
                    bwa_forbid.write_text(
                        f"#!{sys.executable}\n"
                        "import sys\n"
                        "sys.stderr.write('FORBIDDEN: classic bwa must not run on bwa-mem2 fast path\\n')\n"
                        "sys.exit(99)\n",
                        encoding="utf-8",
                    )
                    bwa_forbid.chmod(0o755)
                else:
                    bm2_forbid = shim_bin / "bwa-mem2"
                    bm2_forbid.write_text(
                        f"#!{sys.executable}\n"
                        "import sys\n"
                        "sys.stderr.write('FORBIDDEN: bwa-mem2 must not run in fallback/disabled mode\\n')\n"
                        "sys.exit(99)\n",
                        encoding="utf-8",
                    )
                    bm2_forbid.chmod(0o755)
                    bwa_shim = shim_bin / "bwa"
                    bwa_shim.write_text(
                        f"#!{sys.executable}\n"
                        "import json, os, sys\n"
                        "args = sys.argv[1:]\n"
                        f"with open({str(bwa_log)!r}, 'a', encoding='utf-8') as lf:\n"
                        "    lf.write(json.dumps(args) + '\\n')\n"
                        f"os.execv({real_bwa!r}, [{real_bwa!r}, *args])\n",
                        encoding="utf-8",
                    )
                    bwa_shim.chmod(0o755)

                sandbox.env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"
                if mode == "disabled_env":
                    sandbox.env["VARDICTRUST_DISABLE_BWA_MEM2"] = "1"
                else:
                    sandbox.env.pop("VARDICTRUST_DISABLE_BWA_MEM2", None)

                resume_dir = sandbox.tmp_dir / f"resume_bm2_{mode}"
                chunks_dir = resume_dir / "chunks"
                chunks_dir.mkdir(parents=True, exist_ok=True)
                chunk_fq = chunks_dir / "chunk_000.fq.gz"
                with gzip.open(chunk_fq, "wb") as gz:
                    gz.write(fq_bytes)
                (chunks_dir / ".split_done").write_text(
                    json.dumps(
                        {
                            "version": 1,
                            "chunk_count": 1,
                            "pair_count": self.total_real_pairs,
                            "total_pairs": self.total_real_pairs,
                            "chunks": ["chunk_000"],
                        }
                    ),
                    encoding="utf-8",
                )
                out_cram = sandbox.prestage_dir / "pods" / "P6" / f"bm2_{mode}.cram"
                out_cram.parent.mkdir(parents=True, exist_ok=True)

                ok, msg, sz = self.mod.run_chunked_sra_bwa_cram(
                    sra_path=None,
                    resume_dir=resume_dir,
                    ref_fasta=ref_fa,
                    align_index=ref_fa,
                    out_cram=out_cram,
                    sample_name="COLO829",
                    library_id="ERR4093259",
                    preserve_rx_tags=False,
                    env=sandbox.env,
                    supervisor=self.mod.ProcessGroupSupervisor(),
                    thread_plan=self.mod.solve_recipe_thread_plan(16, 64),
                    ignore_blackout=True,
                )
                self.assertTrue(ok, msg)
                self.assertGreater(sz, 0)
                self.assertTrue(out_cram.is_file())
                self.assertTrue(pathlib.Path(f"{out_cram}.crai").is_file())

                if mode == "fast_path":
                    self.assertTrue(bm2_log.is_file())
                    calls = [json.loads(ln) for ln in bm2_log.read_text(encoding="utf-8").splitlines()]
                    self.assertEqual(len(calls), 1, calls)
                    self.assertEqual(calls[0][0], "mem")
                    self.assertIn(str(bm2_prefix), calls[0])
                    self.assertEqual(calls[0][-1], "-")
                    self.assertFalse(bwa_log.exists())
                else:
                    self.assertTrue(bwa_log.is_file())
                    calls = [json.loads(ln) for ln in bwa_log.read_text(encoding="utf-8").splitlines()]
                    self.assertEqual(len(calls), 1, calls)
                    self.assertEqual(calls[0][0], "mem")
                    self.assertIn(str(ref_fa), calls[0])
                    self.assertEqual(calls[0][-1], "-")
                    self.assertFalse(bm2_log.exists())

    def test_run_chunked_sra_bwa_cram_mark_duplicates_pipes_fixmate_and_markdup(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = pathlib.Path(td)
            resume_dir = root / "resume"
            chunks_dir = resume_dir / "chunks"
            chunks_dir.mkdir(parents=True)
            chunk_fq = chunks_dir / "chunk_000.fq.gz"
            chunk_fq.write_bytes(b"gz")
            (chunks_dir / ".split_done").write_text(
                json.dumps({"chunk_count": 1, "pair_count": 1, "chunks": ["chunk_000"]}),
                encoding="utf-8",
            )
            ref_fa = root / "ref.fa"
            ref_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
            out_cram = root / "out.cram"

            bin_dir = root / "bin"
            bin_dir.mkdir()
            cmd_log = root / "cmds.jsonl"
            for tool in ("bwa", "samtools", "pigz"):
                sh = bin_dir / tool
                sh.write_text(
                    f"""#!/usr/bin/env python3
import json, pathlib, sys
with open({str(cmd_log)!r}, "a") as fh:
    fh.write(json.dumps([{tool!r}, *sys.argv[1:]]) + "\\n")
args = sys.argv[1:]
if {tool!r} == "samtools" and args and args[0] == "sort":
    out = args[args.index("-o") + 1]
    pathlib.Path(out).write_bytes(b"CRAM")
elif {tool!r} == "samtools" and args and args[0] == "markdup":
    out = args[-1]
    pathlib.Path(out).write_bytes(b"CRAM_MD")
    pathlib.Path(out + ".crai").write_bytes(b"CRAI")
    if "-f" in args:
        pathlib.Path(args[args.index("-f") + 1]).write_text("DUPLICATE TOTAL: 0\\n")
elif {tool!r} == "samtools" and args and args[0] in ("quickcheck", "view", "idxstats"):
    if args[0] == "view" and "-H" in args:
        print("@SQ\\tSN:chr1\\tLN:4")
    elif args[0] == "idxstats":
        print("chr1\\t4\\t10\\t0")
""",
                    encoding="utf-8",
                )
                sh.chmod(0o755)
            env = {**os.environ, "PATH": f"{bin_dir}:{os.environ.get('PATH', '')}"}
            with (
                mock.patch.object(
                    self.mod,
                    "validate_cram_or_bam",
                    return_value=(True, "ok"),
                ),
                mock.patch.object(
                    self.mod,
                    "wait_for_media_qos_clear",
                    return_value=None,
                ),
            ):
                ok, msg, sz = self.mod.run_chunked_sra_bwa_cram(
                    sra_path=None,
                    resume_dir=resume_dir,
                    ref_fasta=ref_fa,
                    align_index=ref_fa,
                    out_cram=out_cram,
                    sample_name="S1",
                    library_id="L1",
                    env=env,
                    ignore_blackout=True,
                    mark_duplicates=True,
                )
            self.assertTrue(ok, msg)
            self.assertGreater(sz, 0)
            self.assertTrue(out_cram.is_file())
            calls = [json.loads(ln) for ln in cmd_log.read_text(encoding="utf-8").splitlines()]
            subcmds = [(c[0], c[1] if len(c) > 1 else "") for c in calls]
            self.assertIn(("samtools", "fixmate"), subcmds)
            self.assertIn(("samtools", "markdup"), subcmds)
            md_calls = [c for c in calls if c[0] == "samtools" and "markdup" in c]
            self.assertIn("-S", md_calls[0])
            self.assertIn("-d", md_calls[0])
            self.assertIn("2500", md_calls[0])
            self.assertNotIn("-r", md_calls[0])


if __name__ == "__main__":
    unittest.main()
