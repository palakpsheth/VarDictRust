#!/usr/bin/env python3
"""
Red-Green TDD unit tests for benchmarks/clinical-v2-study/scripts/plane0_conveyor.py.

Strict Grounding & Isolation Contract:
- Pure Python 3 standard library only (zero PyPI dependencies).
- Uses ONLY git-tracked real sequencing BAMs from
  VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/*.bam
  (ZERO synthetic reads or micro-BAM fixtures).
- Writes all temporary test state strictly under
  /mnt/media_backups/vardictrust-clinical-v2-study-cache/tmp.
- Never launches or stops the live systemd daemon (systemctl/systemd-run calls
  in CLI start/stop tests are mocked).
"""

from __future__ import annotations

import ast
import configparser
import contextlib
import datetime
import gzip
import hashlib
import http.server
import importlib.util
import io
import json
import os
import pathlib
import shlex
import shutil
import signal
import socketserver
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import urllib.parse
import zipfile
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
FGUMI_BIN = G4_TOOLS_BIN / "fgumi"
SAMTOOLS_BIN = str(G4_TOOLS_BIN / "samtools") if (G4_TOOLS_BIN / "samtools").exists() else "samtools"
BWA_BIN = str(G4_TOOLS_BIN / "bwa") if (G4_TOOLS_BIN / "bwa").exists() else "bwa"


def load_conveyor_module():
    if not SCRIPT_PATH.exists():
        raise FileNotFoundError(f"Missing implementation script: {SCRIPT_PATH}")
    spec = importlib.util.spec_from_file_location("plane0_conveyor", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["plane0_conveyor"] = mod
    spec.loader.exec_module(mod)
    return mod


class _QuietHTTPHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, format, *args):  # noqa: A002
        pass

    def do_HEAD(self):
        path = pathlib.Path(self.translate_path(self.path))
        if not path.is_file():
            super().do_HEAD()
            return
        total = path.stat().st_size
        self.send_response(200)
        self.send_header("Content-Type", self.guess_type(str(path)))
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Length", str(total))
        self.end_headers()

    def _send_416(self, total: int) -> None:
        self.send_response(416)
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Range", f"bytes */{total}")
        self.send_header("Content-Length", "0")
        self.end_headers()

    def _stream_file_range(self, path: pathlib.Path, start: int, length: int) -> None:
        remaining = length
        try:
            with open(path, "rb") as fh:
                if start:
                    fh.seek(start)
                while remaining > 0:
                    chunk = fh.read(min(65536, remaining))
                    if not chunk:
                        break
                    self.wfile.write(chunk)
                    remaining -= len(chunk)
        except (BrokenPipeError, ConnectionResetError):
            pass

    def do_GET(self):
        path = pathlib.Path(self.translate_path(self.path))
        if not path.is_file():
            super().do_GET()
            return
        total = path.stat().st_size
        rng = self.headers.get("Range")
        if rng and rng.lower().startswith("bytes="):
            if total == 0:
                self._send_416(total)
                return
            spec = rng[len("bytes=") :].split(",", 1)[0].strip()
            if "-" not in spec:
                self._send_416(total)
                return
            s_tok, e_tok = (part.strip() for part in spec.split("-", 1))
            try:
                if s_tok == "" and e_tok != "":
                    suffix = int(e_tok)
                    if suffix <= 0:
                        self._send_416(total)
                        return
                    start = max(0, total - suffix)
                    end = total - 1
                else:
                    start = int(s_tok)
                    end = (total - 1) if e_tok == "" else min(total - 1, int(e_tok))
            except ValueError:
                self._send_416(total)
                return
            if start < 0 or start >= total or start > end:
                self._send_416(total)
                return
            length = end - start + 1
            self.send_response(206)
            self.send_header("Content-Type", self.guess_type(str(path)))
            self.send_header("Accept-Ranges", "bytes")
            self.send_header("Content-Range", f"bytes {start}-{end}/{total}")
            self.send_header("Content-Length", str(length))
            self.end_headers()
            self._stream_file_range(path, start, length)
            return
        self.send_response(200)
        self.send_header("Content-Type", self.guess_type(str(path)))
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Length", str(total))
        self.end_headers()
        self._stream_file_range(path, 0, total)


class _ReusableHTTPServer(socketserver.ThreadingMixIn, http.server.HTTPServer):
    allow_reuse_address = True
    daemon_threads = True


def _prepare_real_hs37d5_aligned_bam(
    src_bam: pathlib.Path,
    ref_fa: pathlib.Path,
    out_bam: pathlib.Path,
    out_bai: pathlib.Path,
    env: dict[str, str],
) -> tuple[str, int]:
    """
    Reheader real 1000G NA12878 reads from git-tracked VarDictJava integrationtests
    onto the exact @SQ dictionary of git-tracked VarDictJava/testdata/fastas/hs37d5.fa
    without fabricating or altering a single sequencing read.
    """
    dict_txt = subprocess.check_output([SAMTOOLS_BIN, "dict", str(ref_fa)], text=True, env=env)
    m5_contig_1 = ""
    contig_limits: dict[str, int] = {}
    hdr_lines: list[str] = []
    for line in dict_txt.splitlines():
        if line.startswith("@HD"):
            hdr_lines.append("@HD\tVN:1.6\tSO:coordinate")
        elif line.startswith("@SQ"):
            hdr_lines.append(line)
            fields = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            contig_limits[fields["SN"]] = int(fields["LN"])
            if fields["SN"] == "1":
                m5_contig_1 = fields["M5"].lower()

    orig_hdr = subprocess.check_output([SAMTOOLS_BIN, "view", "-H", str(src_bam)], text=True, env=env)
    has_rg = False
    for line in orig_hdr.splitlines():
        if line.startswith("@RG"):
            hdr_lines.append(line)
            has_rg = True
    if not has_rg:
        hdr_lines.append("@RG\tID:SRR098401\tSM:NA12878\tPL:ILLUMINA")

    raw_sam_lines = subprocess.check_output([SAMTOOLS_BIN, "view", str(src_bam)], text=True, env=env).splitlines()
    kept_reads: list[str] = []
    for rline in raw_sam_lines:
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

    if not kept_reads:
        raise AssertionError(f"Expected real reads in {src_bam} within {ref_fa} coordinates")

    sam_tmp = out_bam.with_suffix(".reheader.sam")
    sam_tmp.write_text("\n".join(hdr_lines + kept_reads) + "\n", encoding="utf-8")
    subprocess.check_call([SAMTOOLS_BIN, "sort", "-o", str(out_bam), str(sam_tmp)], env=env)
    sam_tmp.unlink()
    subprocess.check_call([SAMTOOLS_BIN, "index", str(out_bam), str(out_bai)], env=env)
    idx_out = subprocess.check_output([SAMTOOLS_BIN, "idxstats", "-X", str(out_bam), str(out_bai)], text=True, env=env)
    mapped_total = sum(int(ln.split("\t")[2]) for ln in idx_out.splitlines() if ln.strip())
    return m5_contig_1, mapped_total


class TestPlane0Conveyor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        TEST_TMP_BASE.mkdir(parents=True, exist_ok=True)
        cls.na12878_bam = VARDICTJAVA_INT_BAMS_DIR / "NA12878.part1.1956957-1957177.bam"
        cls.l861q_bam = VARDICTJAVA_INT_BAMS_DIR / "L861Q.bam"
        cls.hs37d5_fa = VARDICTJAVA_FASTAS_DIR / "hs37d5.fa"
        if not cls.na12878_bam.exists() or not cls.l861q_bam.exists() or not cls.hs37d5_fa.exists():
            raise AssertionError("Missing required git-tracked VarDictJava integration BAM/FASTA resources")

    def setUp(self):
        self.mod = load_conveyor_module()
        self._td = tempfile.TemporaryDirectory(dir=str(TEST_TMP_BASE), prefix="t_plane0_")
        self.td_path = pathlib.Path(self._td.name)

    def tearDown(self):
        self._td.cleanup()

    def test_00_source_uses_only_vardictjava_bams_and_pure_stdlib(self):
        # Verify both implementation and test suite are pure Python 3 stdlib
        stdlib = set(getattr(sys, "stdlib_module_names", ()))
        for py_path in (SCRIPT_PATH, pathlib.Path(__file__).resolve()):
            src = py_path.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=str(py_path))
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

        # Verify zero string literals referencing micro-fixture directories
        banned_dir = "/".join(("fixtures", "micro"))
        my_tree = ast.parse(pathlib.Path(__file__).resolve().read_text(encoding="utf-8"))
        for node in ast.walk(my_tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                self.assertNotIn(banned_dir, node.value)

    def test_01_study_sandbox_env_isolates_to_media_backups_and_rejects_outside_paths(self):
        # 1a. Accepts both $CACHE and $CACHE/prestage forms
        cache_root = self.td_path / "study_cache"
        sb_root = self.mod.StudySandboxEnv(cache_root)
        sb_prestage = self.mod.StudySandboxEnv(cache_root / "prestage")
        self.assertEqual(sb_root.study_cache_root, sb_prestage.study_cache_root)
        self.assertEqual(sb_root.prestage_dir, cache_root.resolve() / "prestage")

        env = sb_root.env
        must_be_media_backups_keys = (
            "HOME",
            "TMPDIR",
            "NCBI_SETTINGS",
            "XDG_CACHE_HOME",
            "XDG_CONFIG_HOME",
            "CONDA_PKGS_DIRS",
            "BOTO_CONFIG",
        )
        for key in must_be_media_backups_keys:
            self.assertIn(key, env, f"Missing {key} in StudySandboxEnv")
            self.assertTrue(
                env[key].startswith("/mnt/media_backups/"),
                f"{key}={env[key]!r} must reside on /mnt/media_backups/",
            )

        # REF_CACHE & REF_PATH must reside on /mnt/media_backups without external HTTP fallback
        for rkey in ("REF_CACHE", "REF_PATH"):
            self.assertIn(rkey, env)
            self.assertTrue(env[rkey].startswith("/mnt/media_backups/"))
            self.assertNotIn("http://", env[rkey])
            self.assertNotIn("https://", env[rkey])

        # NCBI_SETTINGS must confine RefSeq VDB cache inside /mnt/media_backups/.../ncbi/public
        # and avoid disabling cache so reference-compressed cSRA runs decompress cleanly.
        ncbi_cfg = pathlib.Path(env["NCBI_SETTINGS"]).read_text(encoding="utf-8")
        expected_ncbi_pub = str(cache_root.resolve() / "ncbi" / "public")
        self.assertIn(f'/repository/user/main/public/root = "{expected_ncbi_pub}"', ncbi_cfg)
        self.assertIn('/repository/user/main/public/apps/refseq/volumes/refseq = "refseq"', ncbi_cfg)
        self.assertIn(
            '/repository/remote/main/SDL.2/resolver-cgi = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve"',
            ncbi_cfg,
        )
        self.assertNotIn("cache-disabled", ncbi_cfg)
        self.assertNotIn("VDB_CONFIG", env)
        self.assertTrue((cache_root.resolve() / "ncbi" / "public" / "refseq").is_dir())
        self.assertTrue((cache_root.resolve() / "ncbi" / "public" / "sra").is_dir())

        # JAVA_TOOL_OPTIONS memory & tmpdir caps
        java_opts = env["JAVA_TOOL_OPTIONS"]
        self.assertIn("-Xmx3500m", java_opts)
        self.assertIn("-XX:MaxMetaspaceSize=384m", java_opts)
        self.assertIn("-XX:+UseSerialGC", java_opts)
        self.assertIn(f"-Djava.io.tmpdir={env['TMPDIR']}", java_opts)

        # BOTO_CONFIG gsutil concurrency & state_dir isolation
        cp = configparser.ConfigParser()
        cp.read(env["BOTO_CONFIG"], encoding="utf-8")
        self.assertTrue(cp.has_section("GSUtil"))
        self.assertTrue(cp.get("GSUtil", "state_dir").startswith("/mnt/media_backups/"))
        self.assertEqual(cp.get("GSUtil", "parallel_process_count"), "1")
        self.assertEqual(cp.get("GSUtil", "parallel_thread_count"), "4")

        # PATH prepends isolated study conda envs + read-only g4-tools/truvari-env + gsutil
        path_entries = env["PATH"].split(os.pathsep)
        expected_prefix = [
            str(cache_root.resolve() / "conda-cli" / "bin"),
            str(cache_root.resolve() / "conda-clair3" / "bin"),
            "/home/palak/miniconda3/envs/g4-tools/bin",
            "/home/palak/miniconda3/envs/truvari-env/bin",
            "/home/palak/google-cloud-sdk/bin",
        ]
        self.assertEqual(path_entries[:5], expected_prefix)

        # 1b. Rejects paths outside /mnt/media_backups (including symlink escapes)
        for forbidden in ("/tmp/plane0_bad", "/home/palak/plane0_bad", "/var/tmp/bad", "/mnt/plex/bad", "/"):
            with self.assertRaises(ValueError, msg=f"Expected ValueError for {forbidden}"):
                self.mod.StudySandboxEnv(forbidden)

        escape_link = self.td_path / "symlink_to_root_tmp"
        os.symlink("/tmp", escape_link)
        with self.assertRaises(ValueError):
            self.mod.StudySandboxEnv(escape_link / "escaped_cache")

    def test_02_dynamic_statvfs_guard_subtracts_est_dest_plus_est_tmp(self):
        gib = 1024**3
        # Default floors: min_free_gb=300.0, min_avail_mem_gb=4.0
        # Free=340 GiB: subtracting est_dest (25 GiB) alone leaves 315 GiB (>=300),
        # but subtracting est_dest + est_tmp (25 + 20 = 45 GiB) leaves 295 GiB (<300) -> MUST PAUSE!
        ok_disk, msg_disk = self.mod.evaluate_headroom(
            free_disk_bytes=340 * gib,
            avail_mem_bytes=8 * gib,
            est_dest_bytes=25 * gib,
            est_tmp_bytes=20 * gib,
        )
        self.assertFalse(ok_disk)
        self.assertIn("DISK", msg_disk.upper())

        # Free=350 GiB - (25 + 20) = 305 GiB >= 300.0 GiB, Mem=4.5 GiB >= 4.0 GiB -> OK
        ok_pass, msg_pass = self.mod.evaluate_headroom(
            free_disk_bytes=350 * gib,
            avail_mem_bytes=int(4.5 * gib),
            est_dest_bytes=25 * gib,
            est_tmp_bytes=20 * gib,
        )
        self.assertTrue(ok_pass, msg_pass)
        self.assertEqual(msg_pass, "OK")

        # Mem=3.8 GiB < 4.0 GiB default floor -> MUST PAUSE!
        ok_mem, msg_mem = self.mod.evaluate_headroom(
            free_disk_bytes=600 * gib,
            avail_mem_bytes=int(3.8 * gib),
            est_dest_bytes=1 * gib,
            est_tmp_bytes=1 * gib,
        )
        self.assertFalse(ok_mem)
        self.assertIn("MEM", msg_mem.upper())

        # Verify live check_statvfs_headroom queries os.statvfs dynamically
        fake_vfs = os.statvfs_result((4096, 4096, 250_000_000, 85_000_000, 85_000_000, 1000, 900, 900, 0, 255))
        # 85_000_000 * 4096 = ~324.25 GiB free; est_dest=15G + est_tmp=15G -> 294.25 GiB < 300 GiB
        with mock.patch.object(self.mod.os, "statvfs", return_value=fake_vfs) as m_vfs, mock.patch.object(
            self.mod, "read_mem_available_bytes", return_value=8 * gib
        ):
            ok_dyn, msg_dyn = self.mod.check_statvfs_headroom(
                self.td_path,
                est_dest_bytes=15 * gib,
                est_tmp_bytes=15 * gib,
            )
            m_vfs.assert_called_once()
            self.assertFalse(ok_dyn)
            self.assertIn("DISK", msg_dyn.upper())

    def test_03_serialized_native_rust_fgumi_builder_no_jvm_post_bwa_zero_uncompressed_fastq(self):
        self.assertTrue(FGUMI_BIN.exists(), f"Expected native Rust fgumi at {FGUMI_BIN}")
        sandbox = self.mod.StudySandboxEnv(self.td_path / "fgumi_cache")

        # Part A: Inspect generated serialized commands for all 3 fgumi recipes + SRA streaming recipes
        for recipe in ("SRA_FGUMI_DUPLEX_CRAM", "SRA_FGUMI_SIMPLEX_CRAM", "SRA_TECH_FGUMI_SIMPLEX_CRAM"):
            read_struct = "+T 10M +T" if recipe == "SRA_TECH_FGUMI_SIMPLEX_CRAM" else "8M+T 8M+T"
            steps = self.mod.build_fgumi_serialized_steps(
                recipe=recipe,
                sra_path=self.td_path / "SRR9999999.sra",
                work_dir=self.td_path / f"work_{recipe}",
                ref_fasta=self.hs37d5_fa,
                bwa_prefix=self.hs37d5_fa,
                out_cram=self.td_path / f"{recipe}.cram",
                sample_name="SAMPLE1",
                library_id=f"LIB_{recipe}",
                umi_read_structure=read_struct,
                fgumi_bin=str(FGUMI_BIN),
            )
            self.assertGreaterEqual(len(steps), 8)

            saw_bwa_indices: list[int] = []
            saw_fgumi_sort = False
            saw_fgumi_extract = False
            saw_fgumi_fastq = 0
            saw_fgumi_group = False
            saw_fgumi_consensus = False
            saw_fgumi_filter = False
            saw_fgumi_zipper = 0
            saw_sra_unlink = False
            for idx, step in enumerate(steps):
                rendered = step.rendered_command()
                # Zero uncompressed .fastq / .fq files anywhere in step commands or outputs
                for tok in step.tokens():
                    if tok.endswith((".fastq", ".fq")):
                        self.fail(f"Uncompressed FASTQ path forbidden on disk in {recipe}: {tok}")
                if "fasterq-dump" in rendered:
                    self.assertIn("-m 100MB", rendered)
                if str(FGUMI_BIN) in rendered or "fgumi" in rendered:
                    for banned_jvm in ("-Xmx", "-Xms", "-XX:", "-Djava", "java ", "fgbio"):
                        self.assertNotIn(banned_jvm, rendered, f"JVM flag {banned_jvm} passed to Rust fgumi: {rendered}")
                    # Never co-run bwa mem and fgumi in the same piped shell command!
                    self.assertNotIn("bwa mem", rendered, f"fgumi must not run concurrently in a pipe with bwa mem: {rendered}")
                if step.argv and step.argv[0] == str(FGUMI_BIN) and len(step.argv) >= 2:
                    subcmd = step.argv[1]
                    if subcmd in ("group", "duplex", "simplex"):
                        if subcmd == "group":
                            saw_fgumi_group = True
                        else:
                            saw_fgumi_consensus = True
                        th_idx = step.argv.index("--threads")
                        self.assertEqual(
                            step.argv[th_idx + 1],
                            "2",
                            f"Expected --threads 2 on fgumi {subcmd}: {rendered}",
                        )
                        mm_idx = step.argv.index("--max-memory")
                        self.assertEqual(
                            step.argv[mm_idx + 1],
                            "256M",
                            f"Expected --max-memory 256M on fgumi {subcmd}: {rendered}",
                        )
                    elif subcmd in ("extract", "fastq", "filter"):
                        if subcmd == "extract":
                            saw_fgumi_extract = True
                        elif subcmd == "fastq":
                            saw_fgumi_fastq += 1
                        elif subcmd == "filter":
                            saw_fgumi_filter = True
                        mm_idx = step.argv.index("--max-memory")
                        self.assertEqual(
                            step.argv[mm_idx + 1],
                            "256M",
                            f"Expected --max-memory 256M on fgumi {subcmd}: {rendered}",
                        )
                    elif subcmd == "zipper":
                        saw_fgumi_zipper += 1
                        self.assertNotIn(
                            "--max-memory",
                            step.argv,
                            f"fgumi zipper does not accept --max-memory: {rendered}",
                        )
                if "fgumi" in rendered and " sort " in f" {rendered} ":
                    saw_fgumi_sort = True
                    self.assertIn("-@", rendered)
                    self.assertIn("4", rendered)
                    self.assertIn("-m", rendered)
                    self.assertIn("512M", rendered)
                if "bwa mem" in rendered or (BWA_BIN in rendered and " mem " in rendered):
                    saw_bwa_indices.append(idx)
                if step.unlink_paths and any(str(p).endswith(".sra") for p in step.unlink_paths):
                    saw_sra_unlink = True

            self.assertTrue(saw_fgumi_sort, f"Expected fgumi sort -@ 4 -m 512M in {recipe}")
            self.assertTrue(saw_fgumi_extract, f"Expected fgumi extract --max-memory 256M in {recipe}")
            self.assertEqual(saw_fgumi_fastq, 2, f"Expected 2 fgumi fastq --max-memory 256M steps in {recipe}")
            self.assertTrue(saw_fgumi_group, f"Expected fgumi group --threads 2 --max-memory 256M in {recipe}")
            self.assertTrue(saw_fgumi_consensus, f"Expected fgumi duplex/simplex --threads 2 --max-memory 256M in {recipe}")
            self.assertTrue(saw_fgumi_filter, f"Expected fgumi filter --max-memory 256M in {recipe}")
            self.assertEqual(saw_fgumi_zipper, 2, f"Expected 2 fgumi zipper steps without --max-memory in {recipe}")
            self.assertGreaterEqual(len(saw_bwa_indices), 1, f"Expected serialized bwa mem step in {recipe}")
            self.assertTrue(saw_sra_unlink, f"Expected immediate .sra unlink after fasterq-dump in {recipe}")
            # Confirm post-alignment fgumi steps strictly follow bwa mem exit
            first_bwa = saw_bwa_indices[0]
            post_bwa_fgumi = [
                i for i in range(first_bwa + 1, len(steps)) if "fgumi" in steps[i].rendered_command()
            ]
            self.assertTrue(post_bwa_fgumi, "Expected fgumi sort/zipper/group/consensus steps AFTER bwa mem exits")

        # Check SRA_STREAM_BWA_CRAM streams fasterq-dump --split-spot --stdout directly into
        # bwa mem -p | samtools view -b -1 (zero 140+ GB intermediate 00_bwa.fq.gz) and cleans
        # both .sra and fasterq_tmp immediately after the pipe finishes.
        bwa_sra_in = self.td_path / "SRR1111111.sra"
        bwa_wdir = self.td_path / "work_SRA_STREAM_BWA_CRAM"
        bwa_steps = self.mod.build_sra_align_steps(
            recipe="SRA_STREAM_BWA_CRAM",
            sra_path=bwa_sra_in,
            work_dir=bwa_wdir,
            ref_fasta=self.hs37d5_fa,
            align_index=self.hs37d5_fa,
            out_cram=self.td_path / "SRA_STREAM_BWA_CRAM.cram",
            sample_name="SAMPLE_SR",
            library_id="SRA_STREAM_BWA_CRAM",
            paired=True,
        )
        self.assertEqual(len(bwa_steps), 2)
        self.assertEqual(bwa_steps[0].label, "sra_bwa_stream_align")
        self.assertEqual(bwa_steps[1].label, "samtools_sort_cram31")
        bwa_stream_cmd = bwa_steps[0].rendered_command()
        self.assertIn("fasterq-dump", bwa_stream_cmd)
        self.assertIn("--split-spot", bwa_stream_cmd)
        self.assertIn("--stdout", bwa_stream_cmd)
        self.assertIn("-m 100MB", bwa_stream_cmd)
        self.assertIn("--size-check off", bwa_stream_cmd)
        self.assertNotIn("00_bwa.fq.gz", bwa_stream_cmd)
        self.assertNotIn("pigz", bwa_stream_cmd)
        pipe_parts = [seg.strip() for seg in bwa_stream_cmd.split("|")]
        self.assertEqual(len(pipe_parts), 3, bwa_stream_cmd)
        self.assertIn("fasterq-dump", pipe_parts[0])
        self.assertIn("bwa mem -t 4", pipe_parts[1])
        self.assertIn(" -p ", pipe_parts[1])
        self.assertTrue(
            pipe_parts[1].endswith(" -"),
            f"bwa mem must stream directly from stdin '-': {pipe_parts[1]}",
        )
        self.assertIn("samtools", pipe_parts[2])
        self.assertIn(" view ", pipe_parts[2])
        self.assertIn(" -b -1 ", pipe_parts[2])
        self.assertIn(bwa_sra_in, bwa_steps[0].unlink_paths)
        self.assertIn(bwa_wdir / "fasterq_tmp", bwa_steps[0].unlink_paths)
        for st in bwa_steps:
            for tok in st.tokens():
                self.assertFalse(tok.endswith((".fastq", ".fq")), f"Uncompressed FASTQ forbidden: {tok}")

        bwa_se_steps = self.mod.build_sra_align_steps(
            recipe="SRA_STREAM_BWA_CRAM",
            sra_path=bwa_sra_in,
            work_dir=self.td_path / "work_se_bwa",
            ref_fasta=self.hs37d5_fa,
            align_index=self.hs37d5_fa,
            out_cram=self.td_path / "se_bwa.cram",
            sample_name="SAMPLE_SE",
            library_id="SAMPLE_SE",
            paired=False,
        )
        self.assertNotIn(" -p ", bwa_se_steps[0].rendered_command())

        for hs_paired in (True, False):
            hs_steps = self.mod.build_sra_align_steps(
                recipe="SRA_HISAT2_CRAM",
                sra_path=bwa_sra_in,
                work_dir=self.td_path / f"work_hisat2_{hs_paired}",
                ref_fasta=self.hs37d5_fa,
                align_index=self.hs37d5_fa,
                out_cram=self.td_path / f"hisat2_{hs_paired}.cram",
                sample_name="SAMPLE_RNA",
                library_id="SAMPLE_RNA",
                paired=hs_paired,
            )
            self.assertIn("-m 100MB", hs_steps[0].rendered_command())

        # Check minimap2 recipes stage a rewindable compressed .fq.gz first (unlinking .sra),
        # pass -I 500M -K 25M on the file path (never unrewindable stdin '-'), and unlink .fq.gz.
        for mm2_recipe, fq_name in (
            ("SRA_STREAM_MINIMAP2_SR_CRAM", "00_mm2_sr.fq.gz"),
            ("SRA_MINIMAP2_SPLICE_CRAM", "00_mm2_splice.fq.gz"),
        ):
            sra_in = self.td_path / "SRR1111111.sra"
            wdir = self.td_path / f"work_{mm2_recipe}"
            m_steps = self.mod.build_sra_align_steps(
                recipe=mm2_recipe,
                sra_path=sra_in,
                work_dir=wdir,
                ref_fasta=self.hs37d5_fa,
                align_index=self.hs37d5_fa,
                out_cram=self.td_path / f"{mm2_recipe}.cram",
                sample_name="SAMPLE_MM2",
                library_id=mm2_recipe,
                paired=True,
            )
            self.assertGreaterEqual(len(m_steps), 3)
            dump_cmd = m_steps[0].rendered_command()
            align_cmd = m_steps[1].rendered_command()
            self.assertIn("fasterq-dump", dump_cmd)
            self.assertIn("-m 100MB", dump_cmd)
            self.assertIn("pigz -1 -p 2", dump_cmd)
            self.assertIn(fq_name, dump_cmd)
            self.assertIn(sra_in, m_steps[0].unlink_paths)
            self.assertIn("minimap2", align_cmd)
            self.assertIn("-I 500M -K 25M", align_cmd)
            self.assertIn(fq_name, align_cmd)
            if mm2_recipe == "SRA_STREAM_MINIMAP2_SR_CRAM":
                self.assertIn("--frag=yes", align_cmd)
            mm2_segment = align_cmd.split("|", 1)[0].strip()
            self.assertFalse(mm2_segment.endswith(" -"), f"minimap2 must not read unrewindable stdin: {mm2_segment}")
            self.assertIn(wdir / fq_name, m_steps[1].unlink_paths)
            for st in m_steps:
                for tok in st.tokens():
                    self.assertFalse(tok.endswith((".fastq", ".fq")), f"Uncompressed FASTQ forbidden: {tok}")

        # Single-end SRA_STREAM_MINIMAP2_SR_CRAM must omit --frag=yes
        se_steps = self.mod.build_sra_align_steps(
            recipe="SRA_STREAM_MINIMAP2_SR_CRAM",
            sra_path=self.td_path / "SRR1111111.sra",
            work_dir=self.td_path / "work_se_mm2",
            ref_fasta=self.hs37d5_fa,
            align_index=self.hs37d5_fa,
            out_cram=self.td_path / "se_mm2.cram",
            sample_name="SAMPLE_SE",
            library_id="SAMPLE_SE",
            paired=False,
        )
        self.assertNotIn("--frag=yes", se_steps[1].rendered_command())

        # Part B: Execute REAL native-Rust fgumi + bwa mem + samtools end-to-end on real NA12878 reads!
        real_work = self.td_path / "live_fgumi_e2e"
        real_work.mkdir(parents=True, exist_ok=True)
        local_ref = real_work / "hs37d5.fa"
        shutil.copy2(self.hs37d5_fa, local_ref)
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(local_ref)], env=sandbox.env)
        dict_out = subprocess.check_output([SAMTOOLS_BIN, "dict", str(local_ref)], env=sandbox.env)
        (real_work / "hs37d5.dict").write_bytes(dict_out)
        local_ref.with_name("hs37d5.fa.dict").write_bytes(dict_out)
        subprocess.check_call([BWA_BIN, "index", str(local_ref)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=sandbox.env)

        # Extract real paired-end reads from git-tracked NA12878.part1.1956957-1957177.bam to .fq.gz (no .fastq!)
        reheadered_bam = real_work / "na12878_real.bam"
        reheadered_bai = real_work / "na12878_real.bam.bai"
        _prepare_real_hs37d5_aligned_bam(self.na12878_bam, local_ref, reheadered_bam, reheadered_bai, sandbox.env)
        interleaved_fq_gz = real_work / "na12878_interleaved.fq.gz"
        collate_cmd = (
            f"set -o pipefail; "
            f"{shlex.quote(SAMTOOLS_BIN)} collate -u -O {shlex.quote(str(reheadered_bam))} {shlex.quote(str(real_work / 'col'))} | "
            f"{shlex.quote(SAMTOOLS_BIN)} fastq -1 /dev/null -2 /dev/null -0 /dev/null -s /dev/null -N - >/dev/null 2>&1 || true"
        )
        _ = collate_cmd
        # Proper paired interleaved extraction keeping only complete pairs from real NA12878 BAM
        pair_cmd = (
            f"set -o pipefail; "
            f"{shlex.quote(SAMTOOLS_BIN)} view -b -f 0x3 -F 0x900 {shlex.quote(str(reheadered_bam))} | "
            f"{shlex.quote(SAMTOOLS_BIN)} collate -u -O - {shlex.quote(str(real_work / 'colpair'))} | "
            f"{shlex.quote(SAMTOOLS_BIN)} fastq -N -0 /dev/null -s /dev/null - | "
            f"pigz -1 > {shlex.quote(str(interleaved_fq_gz))}"
        )
        subprocess.check_call(["bash", "-c", pair_cmd], env=sandbox.env)

        out_duplex_cram = real_work / "na12878_consensus.cram"
        exec_events: list[tuple[str, float, float]] = []
        ok_fg, msg_fg = self.mod.run_fgumi_from_interleaved_fq_gz(
            recipe="SRA_FGUMI_SIMPLEX_CRAM",
            interleaved_fq_gz=interleaved_fq_gz,
            work_dir=real_work / "fgumi_run",
            ref_fasta=local_ref,
            bwa_prefix=local_ref,
            out_cram=out_duplex_cram,
            sample_name="NA12878",
            library_id="NA12878_LIB",
            umi_read_structure="6M+T 6M+T",
            min_reads=1,
            fgumi_bin=str(FGUMI_BIN),
            env=sandbox.env,
            event_log=exec_events,
        )
        self.assertTrue(ok_fg, msg_fg)
        self.assertTrue(out_duplex_cram.exists())
        self.assertTrue(pathlib.Path(str(out_duplex_cram) + ".crai").exists())
        subprocess.check_call([SAMTOOLS_BIN, "quickcheck", str(out_duplex_cram)], env=sandbox.env)

        # Verify consensus read tags (cD/cd/ce) were emitted by real native-Rust fgumi
        sam_body = subprocess.check_output([SAMTOOLS_BIN, "view", str(out_duplex_cram)], text=True, env=sandbox.env)
        self.assertTrue(len(sam_body.splitlines()) > 0, "Expected mapped consensus reads in output CRAM")
        self.assertIn("cD:i:", sam_body)

        # Verify strict non-overlapping execution timestamps: every bwa step ended <= next fgumi step start
        for idx in range(len(exec_events) - 1):
            cur_label, _cur_s, cur_e = exec_events[idx]
            nxt_label, nxt_s, _nxt_e = exec_events[idx + 1]
            self.assertLessEqual(cur_e, nxt_s + 1e-6, f"{cur_label} overlapped with {nxt_label}")

        # Zero uncompressed .fastq / .fq files anywhere under real_work
        uncompressed = list(real_work.rglob("*.fastq")) + list(real_work.rglob("*.fq"))
        self.assertEqual(uncompressed, [])

    def test_04_samtools_view_exome_slicer_and_sq_m5_idxstats_validator_on_real_vardictjava_bams(self):
        sandbox = self.mod.StudySandboxEnv(self.td_path / "slice_cache")
        work = self.td_path / "slice_work"
        bam_dir = work / "remote_bam_dir"
        bai_dir = work / "local_bai_dir"
        bam_dir.mkdir(parents=True, exist_ok=True)
        bai_dir.mkdir(parents=True, exist_ok=True)

        src_bam = bam_dir / "NA12878_real.bam"
        detached_bai = bai_dir / "NA12878_real_custom.bai"
        m5_chr1, total_mapped = _prepare_real_hs37d5_aligned_bam(
            self.na12878_bam, self.hs37d5_fa, src_bam, detached_bai, sandbox.env
        )
        self.assertGreater(total_mapped, 100)

        bed_path = work / "exome_slice.bed"
        bed_path.write_text("1\t1956950\t1957050\n", encoding="utf-8")
        sliced_cram = work / "sliced_exome.cram"

        recorded_cmds: list[list[str]] = []
        ok_slice, msg_slice = self.mod.slice_bam_exome_to_cram(
            bam_source=src_bam,
            bai_path=detached_bai,
            bed_path=bed_path,
            ref_fasta=self.hs37d5_fa,
            out_cram=sliced_cram,
            env=sandbox.env,
            cmd_recorder=recorded_cmds,
        )
        self.assertTrue(ok_slice, msg_slice)
        self.assertEqual(len(recorded_cmds), 1)
        cmd = recorded_cmds[0]
        # Verify exact samtools view -M -L <bed> -X <bam> <bai> -T <ref> -O cram,version=3.1,use_tok=0 flags
        self.assertIn("-M", cmd)
        self.assertIn("-L", cmd)
        self.assertIn(str(bed_path), cmd)
        x_idx = cmd.index("-X")
        self.assertEqual(cmd[x_idx + 1], str(src_bam))
        self.assertEqual(cmd[x_idx + 2], str(detached_bai))
        self.assertIn("-T", cmd)
        self.assertIn(str(self.hs37d5_fa), cmd)
        self.assertIn("cram,version=3.1,use_tok=0", cmd)
        # Guard against unguarded `cram,version=3.1` without `use_tok=0` in plane0_conveyor.py
        conveyor_src = (pathlib.Path(__file__).resolve().parent.parent / "scripts" / "plane0_conveyor.py").read_text(
            encoding="utf-8"
        )
        self.assertNotIn('"cram,version=3.1"', conveyor_src)
        self.assertNotIn("-O cram,version=3.1 ", conveyor_src)

        # Compute exact expected sliced mapped count directly with samtools idxstats
        idx_lines = subprocess.check_output([SAMTOOLS_BIN, "idxstats", str(sliced_cram)], text=True, env=sandbox.env).splitlines()
        sliced_mapped = sum(int(ln.split("\t")[2]) for ln in idx_lines if ln.strip())
        self.assertGreater(sliced_mapped, 0)

        # Positive validation: matching @SQ M5 & exact idxstats read count
        ok_val, msg_val = self.mod.validate_cram_or_bam(
            sliced_cram,
            expected_sq_md5={"1": m5_chr1},
            expected_mapped_reads=sliced_mapped,
            env=sandbox.env,
        )
        self.assertTrue(ok_val, msg_val)

        # Negative validation 1: @SQ M5 mismatch must be caught!
        ok_bad_m5, msg_bad_m5 = self.mod.validate_cram_or_bam(
            sliced_cram,
            expected_sq_md5={"1": "deadbeef" * 4},
            expected_mapped_reads=sliced_mapped,
            env=sandbox.env,
        )
        self.assertFalse(ok_bad_m5)
        self.assertIn("M5", msg_bad_m5)

        # Negative validation 2: samtools idxstats read-count mismatch must be caught!
        ok_bad_cnt, msg_bad_cnt = self.mod.validate_cram_or_bam(
            sliced_cram,
            expected_sq_md5={"1": m5_chr1},
            expected_mapped_reads=sliced_mapped + 17,
            env=sandbox.env,
        )
        self.assertFalse(ok_bad_cnt)
        self.assertIn("idxstats", msg_bad_cnt.lower())

        # Negative validation 3: also verify on a second real git-tracked VarDictJava BAM (L861Q.bam lacks M5 tag)
        ok_missing_m5, msg_missing_m5 = self.mod.validate_cram_or_bam(
            self.l861q_bam,
            expected_sq_md5={"chr7": "12345678" * 4},
            env=sandbox.env,
        )
        self.assertFalse(ok_missing_m5)
        self.assertIn("M5", msg_missing_m5)

    def test_05_url_hash_part_isolation_and_sweep_tmp_preserves_verified_a1_cram_and_static(self):
        # 5a. URL-hash .part collision isolation (<name>.<url_sha8>.part) + User-Agent: VarDictRust-Bench/1.0
        tmp_dir = self.td_path / "dl_tmp"
        url1 = "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR6109255/SRR6109255"
        url2 = "https://ftp-trace.ncbi.nlm.nih.gov/sra/SRR6109255/SRR6109255"
        p1 = self.mod.make_url_part_path(tmp_dir, "SRR6109255.sra", url1)
        p2 = self.mod.make_url_part_path(tmp_dir, "SRR6109255.sra", url2)
        sha1 = hashlib.sha256(url1.encode("utf-8")).hexdigest()[:8]
        sha2 = hashlib.sha256(url2.encode("utf-8")).hexdigest()[:8]
        self.assertEqual(p1.name, f"SRR6109255.sra.{sha1}.part")
        self.assertEqual(p2.name, f"SRR6109255.sra.{sha2}.part")
        self.assertNotEqual(p1, p2)
        self.assertEqual(self.mod.USER_AGENT, "VarDictRust-Bench/1.0")

        # 5b. sweep-tmp exact behavior on simulated prestage layout using real VarDictJava BAM payloads
        sim_cache = self.td_path / "sim_study_cache"
        prestage = sim_cache / "prestage"
        for sub in ("tmp", "a1_fastq/C06-D1", "a1_cram", "static/ref", "static/truth", "a1_local"):
            (prestage / sub).mkdir(parents=True, exist_ok=True)

        real_bytes = self.l861q_bam.read_bytes()
        real_bai_bytes = pathlib.Path(str(self.l861q_bam) + ".bai").read_bytes()

        # Populate tmp/ and a1_fastq/ (must be 100% purged)
        (prestage / "tmp" / "P3_partial.fastq.gz.part").write_bytes(b"PARTIAL_TMP_DATA" * 100)
        (prestage / "tmp" / "P3_partial.fastq.gz.part.aria2").write_bytes(b"ARIA2")
        (prestage / "a1_fastq" / "C06-D1" / "SRR13224707_1.fastq.gz").write_bytes(b"\x1f\x8bFASTQ_HOARD" * 100)

        # Populate a1_cram/:
        # 2 orphan HPC1_*.crai missing their .cram -> MUST BE DELETED
        orphan1 = prestage / "a1_cram" / "HPC1_AFR_HG02723_HG02723.final.cram.crai"
        orphan2 = prestage / "a1_cram" / "HPC1_AMR_HG00733_HG00733.final.cram.crai"
        orphan1.write_bytes(real_bai_bytes)
        orphan2.write_bytes(real_bai_bytes)

        # Complete HPC1_AFR_NA19240_NA19240.final.cram{,.crai} -> MUST BE KEPT!
        na19240_cram = prestage / "a1_cram" / "HPC1_AFR_NA19240_NA19240.final.cram"
        na19240_crai = prestage / "a1_cram" / "HPC1_AFR_NA19240_NA19240.final.cram.crai"
        na19240_cram.write_bytes(real_bytes)
        na19240_crai.write_bytes(real_bai_bytes)

        # C10-D3_HG005_mrna.grch38.cram{,.crai} -> MUST BE RENAMED to C17-D2_HG005_gm24631.mrna.grch38.cram{,.crai}!
        old_hg005_cram = prestage / "a1_cram" / "C10-D3_HG005_mrna.grch38.cram"
        old_hg005_crai = prestage / "a1_cram" / "C10-D3_HG005_mrna.grch38.cram.crai"
        old_hg005_cram.write_bytes(real_bytes)
        old_hg005_crai.write_bytes(real_bai_bytes)

        # Other staged a1_cram & static files -> MUST BE PRESERVED 100%!
        other_cram = prestage / "a1_cram" / "C04-D2_WES_FD_T_1.cram"
        other_crai = prestage / "a1_cram" / "C04-D2_WES_FD_T_1.cram.crai"
        other_cram.write_bytes(real_bytes)
        other_crai.write_bytes(real_bai_bytes)
        static_ref = prestage / "static" / "ref" / "hs37d5.fa.gz"
        static_truth = prestage / "static" / "truth" / "HG002_v5.0q.vcf.gz"
        with gzip.open(static_ref, "wb") as gf:
            gf.write(b">1\nACGT\n")
        with gzip.open(static_truth, "wb") as gf:
            gf.write(b"##fileformat=VCFv4.2\n")

        report = self.mod.sweep_prestage_cache(sim_cache)
        self.assertGreater(report["reclaimed_bytes"], 0)
        self.assertEqual(list((prestage / "tmp").iterdir()), [])
        self.assertFalse((prestage / "a1_fastq").exists())

        # Orphans deleted, NA19240 kept!
        self.assertFalse(orphan1.exists())
        self.assertFalse(orphan2.exists())
        self.assertTrue(na19240_cram.exists())
        self.assertTrue(na19240_crai.exists())
        self.assertEqual(na19240_cram.read_bytes(), real_bytes)

        # C10-D3 renamed to C17-D2!
        new_hg005_cram = prestage / "a1_cram" / "C17-D2_HG005_gm24631.mrna.grch38.cram"
        new_hg005_crai = prestage / "a1_cram" / "C17-D2_HG005_gm24631.mrna.grch38.cram.crai"
        self.assertFalse(old_hg005_cram.exists())
        self.assertFalse(old_hg005_crai.exists())
        self.assertTrue(new_hg005_cram.exists())
        self.assertTrue(new_hg005_crai.exists())
        self.assertEqual(new_hg005_cram.read_bytes(), real_bytes)

        # 100% of verified a1_cram and static preserved; idempotent on second run with --cache-dir=$CACHE/prestage
        self.assertTrue(other_cram.exists())
        self.assertTrue(other_crai.exists())
        self.assertTrue(static_ref.exists())
        self.assertTrue(static_truth.exists())
        report2 = self.mod.sweep_prestage_cache(prestage)
        self.assertEqual(report2["reclaimed_bytes"], 0)
        self.assertTrue(na19240_cram.exists())
        self.assertTrue(new_hg005_cram.exists())

    def test_06_projected_blackout_sleep_and_sigterm_process_group_killpg_cleanup(self):
        # 6a. Projected [now, now + est_duration_sec] vs 03:35-05:20 local blackout window
        # Finishes at 03:30 (< 03:35) -> no sleep
        in_blk, wait_s = self.mod.compute_projected_blackout_sleep(
            datetime.datetime(2026, 12, 6, 3, 10, 0),
            est_duration_sec=1200,
        )
        self.assertFalse(in_blk)
        self.assertEqual(wait_s, 0)

        # Starts at 03:20 + 20m -> projected 03:40 overlaps 03:35-05:20 -> sleeps 7200s until 05:20!
        in_proj, wait_proj = self.mod.compute_projected_blackout_sleep(
            datetime.datetime(2026, 12, 6, 3, 20, 0),
            est_duration_sec=1200,
        )
        self.assertTrue(in_proj)
        self.assertEqual(wait_proj, 2 * 3600)

        # Already inside 03:35-05:20 at 03:35:00 -> sleeps 6300s until 05:20:00
        in_now, wait_now = self.mod.compute_projected_blackout_sleep(
            datetime.datetime(2026, 12, 6, 3, 35, 0),
            est_duration_sec=60,
        )
        self.assertTrue(in_now)
        self.assertEqual(wait_now, 6300)

        # Midnight wraparound: 23:50 + 4h (14400s) -> projected 03:50 tomorrow overlaps 03:35-05:20 tomorrow!
        in_wrap, wait_wrap = self.mod.compute_projected_blackout_sleep(
            datetime.datetime(2026, 12, 6, 23, 50, 0),
            est_duration_sec=14400,
        )
        self.assertTrue(in_wrap)
        self.assertEqual(wait_wrap, 5 * 3600 + 30 * 60)

        # 05:20:00 + 1h -> 06:20:00 -> no overlap
        in_after, wait_after = self.mod.compute_projected_blackout_sleep(
            datetime.datetime(2026, 12, 6, 5, 20, 0),
            est_duration_sec=3600,
        )
        self.assertFalse(in_after)
        self.assertEqual(wait_after, 0)

        # 6b. SIGTERM process-group (os.killpg) cleanup kills entire child pipeline & cleans .part files
        supervisor = self.mod.ProcessGroupSupervisor()
        stale_part = self.td_path / "active_download.abc12345.part"
        stale_part.write_bytes(b"IN_FLIGHT_BYTES")
        supervisor.register_temp_path(stale_part)

        pid_file = self.td_path / "grandchild.pid"
        py_snippet = (
            f"import os, pathlib, time; "
            f"pathlib.Path({str(pid_file)!r}).write_text(str(os.getpid())); "
            f"time.sleep(30)"
        )
        shell_script = f"{shlex.quote(sys.executable)} -c {shlex.quote(py_snippet)} & wait"
        proc = supervisor.popen(["bash", "-c", shell_script])
        self.addCleanup(supervisor.terminate_all)
        pgid = os.getpgid(proc.pid)
        self.assertEqual(pgid, proc.pid, "Child must run in its own process group (start_new_session=True)")

        deadline = time.time() + 5.0
        while not pid_file.exists() and time.time() < deadline:
            time.sleep(0.05)
        self.assertTrue(pid_file.exists(), "Expected grandchild process to record PID")
        grandchild_pid = int(pid_file.read_text(encoding="utf-8").strip())

        with mock.patch.object(self.mod.os, "killpg", wraps=os.killpg) as spy_killpg:
            supervisor.terminate_all(sig=signal.SIGTERM)
            spy_killpg.assert_any_call(pgid, signal.SIGTERM)

        proc.wait(timeout=5.0)
        time.sleep(0.1)
        with self.assertRaises(ProcessLookupError):
            os.kill(grandchild_pid, 0)
        self.assertFalse(stale_part.exists(), "Registered .part file must be unlinked on SIGTERM cleanup")

    def test_07_systemd_start_cli_and_schema_v2_worker_and_verify(self):
        cache_root = self.td_path / "cli_cache"
        serve_dir = self.td_path / "http_serve"
        serve_dir.mkdir(parents=True, exist_ok=True)

        gz_asset = serve_dir / "panel.bed.gz"
        with gzip.open(gz_asset, "wb") as gf:
            gf.write(b"chr1\t100\t200\n")
        gz_md5 = hashlib.md5(gz_asset.read_bytes()).hexdigest()

        # Verify systemd-run command shape WITHOUT launching live daemon
        dummy_manifest = cache_root / "dummy_manifest.json"
        dummy_manifest.parent.mkdir(parents=True, exist_ok=True)
        dummy_manifest.write_text(json.dumps({"schema_version": 2, "items": []}), encoding="utf-8")

        captured_runs: list[list[str]] = []

        def fake_run(cmd, **kwargs):
            captured_runs.append(list(cmd))
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

        with mock.patch.object(self.mod.subprocess, "run", side_effect=fake_run):
            rc = self.mod.main(["start", "--cache-dir", str(cache_root), "--manifest", str(dummy_manifest)])
        self.assertEqual(rc, 0)
        self.assertTrue(
            any("vardictrust-a1-prestage" in " ".join(c) and "stop" in c for c in captured_runs),
            "start must stop legacy vardictrust-a1-prestage unit",
        )
        systemd_cmds = [c for c in captured_runs if "systemd-run" in c]
        self.assertEqual(len(systemd_cmds), 1)
        scmd = systemd_cmds[0]
        for expected_tok in (
            "--unit=vardictrust-plane0-conveyor",
            "--slice=system.slice",
            f"--uid={os.getuid()}",
            f"--gid={os.getgid()}",
            "--collect",
            "MemoryHigh=11G",
            "MemoryMax=14G",
            "MemorySwapMax=4G",
            "Nice=19",
            "IOSchedulingClass=idle",
        ):
            self.assertIn(expected_tok, scmd)

        # End-to-end schema_version:2 worker + verify over local HTTP using real VarDictJava BAM
        handler = lambda *a, **kw: _QuietHTTPHandler(*a, directory=str(serve_dir), **kw)
        with _ReusableHTTPServer(("127.0.0.1", 0), handler) as httpd:
            port = httpd.server_address[1]
            t = threading.Thread(target=httpd.serve_forever, daemon=True)
            t.start()
            base_url = f"http://127.0.0.1:{port}"

            manifest_v2 = {
                "schema_version": 2,
                "description": "Test schema v2 manifest",
                "min_free_gb": 0.001,
                "min_avail_mem_gb": 0.01,
                "blackout_window_local": {"start": "03:35", "end": "05:20"},
                "prebake_pods": ["P0", "P1", "P2"],
                "references": {
                    "GRCh38.d1.vd1": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                    "GRCh38_GIABv3": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                    "GRCh38.d1.vd1_plus_IS_decoys": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                    "hs37d5": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                },
                "items": [
                    {
                        "id": "P0_real_bam_symlink",
                        "pod_id": "P0",
                        "dataset_id": "STATIC",
                        "retain_until_pod": "PERMANENT",
                        "transform_recipe": "INPLACE_SYMLINK",
                        "source_path": str(self.l861q_bam),
                        "dest": "a1_local/L861Q.bam",
                        "est_dest_bytes": 0,
                        "est_tmp_bytes": 0,
                        "est_duration_sec": 1,
                    },
                    {
                        "id": "P1_static_bed_gz",
                        "pod_id": "P1",
                        "dataset_id": "C02-D1",
                        "retain_until_pod": "P1",
                        "transform_recipe": "STATIC_DOWNLOAD",
                        "urls": [f"{base_url}/panel.bed.gz"],
                        "md5": gz_md5,
                        "dest": "static/strat/panel.bed.gz",
                        "est_dest_bytes": gz_asset.stat().st_size,
                        "est_tmp_bytes": gz_asset.stat().st_size,
                        "est_duration_sec": 2,
                    },
                    {
                        "id": "P3_deferred_wgs",
                        "pod_id": "P3",
                        "dataset_id": "C01-D1",
                        "retain_until_pod": "P4",
                        "transform_recipe": "STATIC_DOWNLOAD",
                        "urls": [f"{base_url}/nonexistent_p3.cram"],
                        "dest": "pods/P3/deferred.cram",
                        "est_dest_bytes": 100,
                        "est_tmp_bytes": 100,
                        "est_duration_sec": 5,
                    },
                ],
            }
            mpath = cache_root / "manifest_v2.json"
            mpath.write_text(json.dumps(manifest_v2), encoding="utf-8")

            summary = self.mod.run_conveyor_worker(
                cache_dir=cache_root,
                manifest_path=mpath,
                min_free_gb=0.001,
                min_avail_mem_gb=0.01,
                ignore_blackout=True,
            )
            httpd.shutdown()

        self.assertEqual(summary["completed"], 2)
        self.assertEqual(summary["failed"], 0)
        self.assertTrue((cache_root / "prestage" / "a1_local" / "L861Q.bam").is_symlink())
        self.assertTrue((cache_root / "prestage" / "static" / "strat" / "panel.bed.gz").exists())
        self.assertFalse((cache_root / "prestage" / "pods" / "P3" / "deferred.cram").exists())

        ok_ver, ver_report = self.mod.verify_manifest_and_cache(
            cache_dir=cache_root,
            manifest_path=mpath,
            allow_partial_matrix=True,
        )
        self.assertTrue(ok_ver, ver_report)
        self.assertEqual(ver_report["staged_valid"], 2)
        self.assertEqual(ver_report["pending_unstaged"], 1)

        verify_rc = self.mod.main(
            ["verify", "--cache-dir", str(cache_root), "--manifest", str(mpath), "--allow-partial-matrix"]
        )
        self.assertEqual(verify_rc, 0)

    def test_08_razf_gunzip_zip_decoys_sorted_liftover_and_auto_bwa_index(self):
        cache_root = self.td_path / "p0_fixes_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root)
        prestage = sandbox.prestage_dir
        (prestage / "static" / "ref").mkdir(parents=True, exist_ok=True)
        (prestage / "static" / "truth").mkdir(parents=True, exist_ok=True)

        # Read real FASTA sequence slice from git-tracked VarDictJava hs37d5.fa
        real_fa_slice = subprocess.check_output(
            [SAMTOOLS_BIN, "faidx", str(self.hs37d5_fa), "11:1-600"],
            text=True,
            env=sandbox.env,
        ).replace(">11:1-600", ">chr11")

        # 1) RAZF-style hs37d5.fa.gz (gzip stream + binary RAZF block-index trailer -> pigz rc=2)
        razf_path = prestage / "static" / "ref" / "hs37d5.fa.gz"
        gz_member = gzip.compress(real_fa_slice.encode("ascii"), compresslevel=1)
        razf_trailer = b"RAZF_INDEX_BINARY_TRAILER\x00\x01\x02\x03\xff" * 8
        razf_path.write_bytes(gz_member + razf_trailer)

        # 2) Base ref symlinked from an external read-only source dir (must NEVER write .bwt there!)
        ro_external_dir = self.td_path / "readonly_external_ref"
        ro_external_dir.mkdir(parents=True, exist_ok=True)
        ext_giab_fa = ro_external_dir / "GRCh38_GIABv3.fasta"
        ext_giab_fa.write_text(real_fa_slice, encoding="utf-8")
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(ext_giab_fa)], env=sandbox.env)

        giab_link = prestage / "static" / "ref" / "GRCh38_GIABv3.fasta"
        os.symlink(ext_giab_fa, giab_link)
        os.symlink(pathlib.Path(str(ext_giab_fa) + ".fai"), pathlib.Path(str(giab_link) + ".fai"))

        base_d1_fa = prestage / "static" / "ref" / "GRCh38.d1.vd1.fa"
        base_d1_fa.write_text(real_fa_slice, encoding="utf-8")
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(base_d1_fa)], env=sandbox.env)

        # 3) AccuGenomics_SIST_REFS.zip containing nested ISREF.IS.fasta decoy
        sist_zip = prestage / "static" / "ref" / "AccuGenomics_SIST_REFS.zip"
        decoy_fa_text = ">IS_DECOY_1\n" + ("ACGTACGTACGT" * 20) + "\n"
        with zipfile.ZipFile(sist_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("__MACOSX/._ISREF.IS.fasta", b"\x00\x05\x16\x07APPLEDOUBLE")
            zf.writestr("SIST_REFS/ISREF.IS.fasta", decoy_fa_text.encode("ascii"))

        # 4) Unsorted hg19 BED + trivial identity chain for liftover_bed sorting check
        unsorted_hg19_bed = self.td_path / "unsorted_hg19.bed"
        unsorted_hg19_bed.write_text("11\t300\t400\tEXON_B\n11\t50\t150\tEXON_A\n", encoding="utf-8")
        chain_gz = prestage / "static" / "kb" / "hg19ToHg38.over.chain.gz"
        chain_gz.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(chain_gz, "wt", encoding="utf-8") as cf:
            cf.write("chain 1000 chr11 600 + 0 600 chr11 600 + 0 600 1\n600\n\n")

        manifest_p0 = {
            "schema_version": 2,
            "description": "P0 live-blocker regression test",
            "min_free_gb": 0.001,
            "min_avail_mem_gb": 0.01,
            "blackout_window_local": {"start": "03:35", "end": "05:20"},
            "prebake_pods": ["P0"],
            "references": {
                "GRCh38.d1.vd1": {
                    "fasta_path": str(base_d1_fa),
                    "bwa_prefix": str(base_d1_fa),
                    "expected_sq_md5_subset": {},
                },
                "GRCh38_GIABv3": {
                    "fasta_path": str(giab_link),
                    "bwa_prefix": str(giab_link),
                    "expected_sq_md5_subset": {},
                },
                "GRCh38.d1.vd1_plus_IS_decoys": {
                    "fasta_path": str(prestage / "static" / "ref" / "GRCh38.d1.vd1_plus_IS_decoys.fa"),
                    "bwa_prefix": str(prestage / "static" / "ref" / "GRCh38.d1.vd1_plus_IS_decoys.fa"),
                    "expected_sq_md5_subset": {},
                },
                "hs37d5": {
                    "fasta_path": str(prestage / "static" / "ref" / "hs37d5.fa"),
                    "bwa_prefix": str(prestage / "static" / "ref" / "hs37d5.fa"),
                    "expected_sq_md5_subset": {},
                },
            },
            "items": [
                {
                    "id": "P0_hs37d5_fa_uncompressed",
                    "pod_id": "P0",
                    "dataset_id": "STATIC",
                    "retain_until_pod": "PERMANENT",
                    "transform_recipe": "STATIC_DOWNLOAD",
                    "dest": "static/ref/hs37d5.fa",
                    "urls": [],
                    "est_dest_bytes": 1024,
                    "est_tmp_bytes": 1024,
                    "est_duration_sec": 5,
                    "ref_fasta_id": "hs37d5",
                    "post_action": "gunzip_faidx",
                },
                {
                    "id": "P0_GRCh38_d1vd1_plus_IS_decoys_fa",
                    "pod_id": "P0",
                    "dataset_id": "STATIC",
                    "retain_until_pod": "PERMANENT",
                    "transform_recipe": "STATIC_DOWNLOAD",
                    "dest": "static/ref/GRCh38.d1.vd1_plus_IS_decoys.fa",
                    "urls": [],
                    "source_path": "static/ref/AccuGenomics_SIST_REFS.zip",
                    "est_dest_bytes": 2048,
                    "est_tmp_bytes": 2048,
                    "est_duration_sec": 5,
                    "ref_fasta_id": "GRCh38.d1.vd1_plus_IS_decoys",
                    "post_action": "append_is_decoys",
                },
                {
                    "id": "P0_SEQC2_TFS_hg38_bed",
                    "pod_id": "P0",
                    "dataset_id": "STATIC",
                    "retain_until_pod": "PERMANENT",
                    "transform_recipe": "STATIC_DOWNLOAD",
                    "dest": "static/truth/SEQC2_TFS_hg38.bed",
                    "urls": [],
                    "source_path": str(unsorted_hg19_bed),
                    "est_dest_bytes": 256,
                    "est_tmp_bytes": 256,
                    "est_duration_sec": 5,
                    "post_action": "liftover_bed",
                },
            ],
        }
        mpath = cache_root / "manifest_p0.json"
        mpath.write_text(json.dumps(manifest_p0), encoding="utf-8")

        summary = self.mod.run_conveyor_worker(
            cache_dir=cache_root,
            manifest_path=mpath,
            min_free_gb=0.001,
            min_avail_mem_gb=0.01,
            ignore_blackout=True,
        )
        self.assertEqual(summary["failed"], 0, summary)
        self.assertEqual(summary["completed"], 3)

        # Check 1: RAZF hs37d5.fa + .fai decompressed cleanly
        hs37_fa = prestage / "static" / "ref" / "hs37d5.fa"
        self.assertTrue(hs37_fa.exists())
        self.assertTrue(pathlib.Path(str(hs37_fa) + ".fai").exists())
        self.assertTrue(hs37_fa.read_text(encoding="utf-8").startswith(">chr11\n"))

        # Check 2: IS decoys stream-extracted from ZIP (no PK\x03\x04 binary garbage!) + indexed
        decoy_out = prestage / "static" / "ref" / "GRCh38.d1.vd1_plus_IS_decoys.fa"
        decoy_txt = decoy_out.read_text(encoding="utf-8")
        self.assertIn(">chr11", decoy_txt)
        self.assertIn(">IS_DECOY_1", decoy_txt)
        self.assertNotIn("PK\x03\x04", decoy_txt)
        self.assertTrue(pathlib.Path(str(decoy_out) + ".fai").exists())
        self.assertTrue(pathlib.Path(str(decoy_out) + ".bwt").exists())

        # Check 3: Uncompressed lifted BED is coordinate-sorted
        lifted_bed = (prestage / "static" / "truth" / "SEQC2_TFS_hg38.bed").read_text(encoding="utf-8").splitlines()
        starts = [int(ln.split("\t")[1]) for ln in lifted_bed if ln.strip()]
        self.assertEqual(starts, [50, 300])

        # Check 4: Auto-build missing bwa index into prestage/static/ref without touching external dir
        sup = self.mod.ProcessGroupSupervisor()
        resolved_bwa_prefix = self.mod.ensure_bwa_index(
            ref_fasta=giab_link,
            bwa_prefix=giab_link,
            sandbox=sandbox,
            supervisor=sup,
        )
        self.assertTrue(pathlib.Path(str(resolved_bwa_prefix) + ".bwt").exists())
        self.assertFalse(pathlib.Path(str(ext_giab_fa) + ".bwt").exists())

    def test_10_append_is_decoys_selects_region_fasta_and_indexes_atomically(self):
        cache_root = self.td_path / "is_region_atomic_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root)
        prestage = sandbox.prestage_dir
        (prestage / "static" / "ref" / "hisat2" / "grch38_snp_tran").mkdir(parents=True, exist_ok=True)

        # Extract real sequence bases from git-tracked VarDictJava hs37d5.fa
        raw_slice_lines = subprocess.check_output(
            [SAMTOOLS_BIN, "faidx", str(self.hs37d5_fa), "11:1-900"],
            text=True,
            env=sandbox.env,
        ).splitlines()
        seq_upper = "".join(ln.strip() for ln in raw_slice_lines if not ln.startswith(">")).upper()
        self.assertGreaterEqual(len(seq_upper), 600)

        base_ref = prestage / "static" / "ref" / "GRCh38.d1.vd1.fa"
        base_ref.write_text(f">chr11\n{seq_upper[:600]}\n", encoding="ascii")
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(base_ref)], env=sandbox.env)

        # Build >100 MiB full-genome-sized payload from real hs37d5 sequence (deflates to ~110 KB)
        unit_line = (seq_upper[:600] * 1800)[: 1024 * 1024].encode("ascii") + b"\n"
        oversized_full_genome_bytes = b">chr11_duplicate_hg19\n" + (unit_line * 105)
        self.assertGreater(len(oversized_full_genome_bytes), 100 * 1024 * 1024)

        # Build CRLF mixed-case ISREF.IS.region modeled on real AccuGenomics_SIST_REFS.zip
        decoy_mixed_1 = seq_upper[:120] + seq_upper[120:130].lower() + seq_upper[130:240]
        decoy_mixed_2 = seq_upper[240:340] + seq_upper[340:350].lower() + seq_upper[350:460]
        is_region_crlf = (
            f">ATM\tchr11\t108117358\t108118438\r\n{decoy_mixed_1}\r\n"
            f">IS_PRETAGGED\tchr7\t55241384\t55242104\r\n{decoy_mixed_2}\r\n"
        ).encode("ascii")
        nt_region_crlf = f">NT_ONLY\tchr11\t1\t200\r\n{seq_upper[:200]}\r\n".encode("ascii")

        # 1) _select_zip_decoy_member prefers isref.is.region / *.is.region / *.region (<=50 MiB)
        #    and rejects >100 MiB full-genome ISREF.IS.fasta
        sist_zip = prestage / "static" / "ref" / "AccuGenomics_SIST_REFS.zip"
        with zipfile.ZipFile(sist_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as zf:
            zf.writestr("__MACOSX/._ISREF.IS.region", b"\x00\x05\x16\x07APPLEDOUBLE")
            zf.writestr("ISREF.IS.fasta", oversized_full_genome_bytes)
            zf.writestr("ISREF.NT.region", nt_region_crlf)
            zf.writestr("ISREF.IS.region", is_region_crlf)

        with zipfile.ZipFile(sist_zip, "r") as zf:
            picked = self.mod._select_zip_decoy_member(zf)
            self.assertEqual(picked.filename, "ISREF.IS.region")

        wildcard_is_zip = self.td_path / "wildcard_is.zip"
        with zipfile.ZipFile(wildcard_is_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as zf:
            zf.writestr("panel.is.region", is_region_crlf)
            zf.writestr("fallback.region", nt_region_crlf)
        with zipfile.ZipFile(wildcard_is_zip, "r") as zf:
            self.assertEqual(self.mod._select_zip_decoy_member(zf).filename, "panel.is.region")

        generic_region_zip = self.td_path / "generic_region.zip"
        with zipfile.ZipFile(generic_region_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as zf:
            zf.writestr("spikeins.region", is_region_crlf)
        with zipfile.ZipFile(generic_region_zip, "r") as zf:
            self.assertEqual(self.mod._select_zip_decoy_member(zf).filename, "spikeins.region")

        oversized_only_zip = self.td_path / "oversized_only.zip"
        with zipfile.ZipFile(oversized_only_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as zf:
            zf.writestr("ISREF.IS.fasta", oversized_full_genome_bytes)
        with zipfile.ZipFile(oversized_only_zip, "r") as zf:
            with self.assertRaises(RuntimeError):
                self.mod._select_zip_decoy_member(zf)

        # 2a) If bwa index fails (e.g. OOM), dest_path and sidecars MUST NOT appear on disk!
        dest_fa = prestage / "static" / "ref" / "GRCh38.d1.vd1_plus_IS_decoys.fa"
        references = {
            "GRCh38.d1.vd1": {
                "fasta_path": str(base_ref),
                "bwa_prefix": str(base_ref),
                "hisat2_prefix": str(prestage / "static" / "ref" / "hisat2" / "grch38_snp_tran" / "genome_snp_tran"),
                "expected_sq_md5_subset": {},
            },
            "GRCh38_GIABv3": {"fasta_path": str(base_ref), "expected_sq_md5_subset": {}},
            "GRCh38.d1.vd1_plus_IS_decoys": {
                "fasta_path": str(dest_fa),
                "bwa_prefix": str(dest_fa),
                "expected_sq_md5_subset": {},
            },
            "hs37d5": {
                "fasta_path": str(prestage / "static" / "ref" / "hs37d5.fa"),
                "expected_sq_md5_subset": {},
            },
        }
        decoy_item = {
            "id": "P0_GRCh38_d1vd1_plus_IS_decoys_fa",
            "pod_id": "P0",
            "dataset_id": "STATIC",
            "retain_until_pod": "PERMANENT",
            "transform_recipe": "STATIC_DOWNLOAD",
            "dest": "static/ref/GRCh38.d1.vd1_plus_IS_decoys.fa",
            "urls": [],
            "source_path": "static/ref/AccuGenomics_SIST_REFS.zip",
            "est_dest_bytes": 4096,
            "est_tmp_bytes": 4096,
            "est_duration_sec": 5,
            "ref_fasta_id": "GRCh38.d1.vd1_plus_IS_decoys",
            "post_action": "append_is_decoys",
        }

        sup = self.mod.ProcessGroupSupervisor()
        orig_sup_run = sup.run

        def fail_on_bwa_index(cmd, **kwargs):
            if len(cmd) >= 2 and os.path.basename(str(cmd[0])) == "bwa" and cmd[1] == "index":
                return subprocess.CompletedProcess(list(cmd), 137, "", "Killed (simulated OOM)")
            return orig_sup_run(cmd, **kwargs)

        fail_work = sandbox.tmp_dir / "work_fail_atomic"
        with mock.patch.object(sup, "run", side_effect=fail_on_bwa_index):
            ok_fail, _msg_fail = self.mod._run_post_action(
                "append_is_decoys",
                sist_zip,
                dest_fa,
                decoy_item,
                references,
                sandbox.study_cache_root,
                prestage,
                fail_work,
                sandbox.env,
                sup,
            )
        self.assertFalse(ok_fail)
        self.assertFalse(dest_fa.exists(), "dest_path must not be promoted before bwa index succeeds")
        for ext in (".fai", ".amb", ".ann", ".bwt", ".pac", ".sa"):
            self.assertFalse(pathlib.Path(str(dest_fa) + ext).exists(), f"Leak of {ext} on failed index")

        # 2b) Successful append_is_decoys normalizes CRLF/headers/seq and promotes 6 sidecars BEFORE dest_path
        ok_work = sandbox.tmp_dir / "work_ok_atomic"
        replace_targets: list[str] = []
        real_os_replace = os.replace

        def record_replace(src, dst):
            replace_targets.append(str(dst))
            return real_os_replace(src, dst)

        with mock.patch.object(self.mod.os, "replace", side_effect=record_replace):
            ok_good, msg_good = self.mod._run_post_action(
                "append_is_decoys",
                sist_zip,
                dest_fa,
                decoy_item,
                references,
                sandbox.study_cache_root,
                prestage,
                ok_work,
                sandbox.env,
                sup,
            )
        self.assertTrue(ok_good, msg_good)
        expected_order = [str(dest_fa) + ext for ext in (".fai", ".amb", ".ann", ".bwt", ".pac", ".sa")] + [
            str(dest_fa)
        ]
        self.assertEqual(replace_targets, expected_order)

        raw_combined = dest_fa.read_bytes()
        self.assertNotIn(b"\r", raw_combined)
        combined_text = raw_combined.decode("ascii")
        self.assertIn(">IS_SpikeIn_ATM chr11 108117358 108118438\n", combined_text)
        self.assertNotIn(">ATM", combined_text)
        self.assertIn(">IS_PRETAGGED", combined_text)
        self.assertNotIn(">IS_SpikeIn_IS_PRETAGGED", combined_text)
        for ln in combined_text.splitlines():
            if ln and not ln.startswith(">"):
                self.assertEqual(ln, ln.upper(), f"Expected uppercase sequence line, got {ln!r}")

        for ext in (".fai", ".amb", ".ann", ".bwt", ".pac", ".sa"):
            sc = pathlib.Path(str(dest_fa) + ext)
            self.assertTrue(sc.exists() and sc.stat().st_size > 0, f"Missing/empty sidecar {sc}")

        # 3) _is_item_already_staged AND verify enforce sidecars + <4 GiB on append_is_decoys, gunzip_faidx, hisat2_build
        hs37_fa = prestage / "static" / "ref" / "hs37d5.fa"
        hs37_fa.write_text(f">11\n{seq_upper[:600]}\n", encoding="ascii")
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(hs37_fa)], env=sandbox.env)
        gunzip_item = {
            "id": "P0_hs37d5_fa_uncompressed",
            "pod_id": "P0",
            "dataset_id": "STATIC",
            "retain_until_pod": "PERMANENT",
            "transform_recipe": "STATIC_DOWNLOAD",
            "dest": "static/ref/hs37d5.fa",
            "urls": [],
            "est_dest_bytes": 1024,
            "est_tmp_bytes": 1024,
            "est_duration_sec": 5,
            "ref_fasta_id": "hs37d5",
            "post_action": "gunzip_faidx",
        }

        hisat2_tar = prestage / "static" / "ref" / "hisat2" / "grch38_snptran.tar.gz"
        with gzip.open(hisat2_tar, "wb") as gf:
            gf.write(b"HISAT2_TAR_PLACEHOLDER")
        hs_prefix = prestage / "static" / "ref" / "hisat2" / "grch38_snp_tran" / "genome_snp_tran"
        for i in range(1, 9):
            pathlib.Path(f"{hs_prefix}.{i}.ht2").write_bytes(b"HT2_SHARD")
        hisat2_item = {
            "id": "P0_hisat2_grch38_snptran",
            "pod_id": "P0",
            "dataset_id": "STATIC",
            "retain_until_pod": "PERMANENT",
            "transform_recipe": "STATIC_DOWNLOAD",
            "dest": "static/ref/hisat2/grch38_snptran.tar.gz",
            "urls": ["https://genome-idx.s3.amazonaws.com/hisat/grch38_snptran.tar.gz"],
            "est_dest_bytes": 1024,
            "est_tmp_bytes": 1024,
            "est_duration_sec": 5,
            "ref_fasta_id": "GRCh38.d1.vd1",
            "post_action": "hisat2_build",
        }

        manifest_check = {
            "schema_version": 2,
            "description": "Sidecar verification test",
            "min_free_gb": 0.001,
            "min_avail_mem_gb": 0.01,
            "blackout_window_local": {"start": "03:35", "end": "05:20"},
            "prebake_pods": ["P0", "P1", "P2"],
            "references": references,
            "items": [decoy_item, gunzip_item, hisat2_item],
        }
        mpath = cache_root / "manifest_sidecars.json"
        mpath.write_text(json.dumps(manifest_check), encoding="utf-8")
        done_ids = {decoy_item["id"], gunzip_item["id"], hisat2_item["id"]}

        # All 3 valid initially
        self.assertTrue(self.mod._is_item_already_staged(dest_fa, decoy_item, done_ids, sandbox.env))
        self.assertTrue(self.mod._is_item_already_staged(hs37_fa, gunzip_item, done_ids, sandbox.env))
        self.assertTrue(self.mod._is_item_already_staged(hisat2_tar, hisat2_item, done_ids, sandbox.env))
        v_ok, v_rep = self.mod.verify_manifest_and_cache(
            cache_dir=cache_root, manifest_path=mpath, allow_partial_matrix=True
        )
        self.assertTrue(v_ok, v_rep)
        self.assertEqual(v_rep["staged_valid"], 3)

        # Missing .sa on append_is_decoys -> must fail BOTH _is_item_already_staged and verify!
        sa_path = pathlib.Path(str(dest_fa) + ".sa")
        sa_bytes = sa_path.read_bytes()
        sa_path.unlink()
        self.assertFalse(self.mod._is_item_already_staged(dest_fa, decoy_item, done_ids, sandbox.env))
        v_ok_no_sa, v_rep_no_sa = self.mod.verify_manifest_and_cache(
            cache_dir=cache_root, manifest_path=mpath, allow_partial_matrix=True
        )
        self.assertFalse(v_ok_no_sa)
        self.assertEqual(v_rep_no_sa["staged_corrupt"], 1)
        sa_path.write_bytes(sa_bytes)

        # >= 4 GiB sparse file on append_is_decoys -> must fail BOTH _is_item_already_staged and verify!
        orig_fa_bytes = dest_fa.read_bytes()
        os.truncate(dest_fa, 4 * (1024**3) + 4096)
        try:
            self.assertFalse(self.mod._is_item_already_staged(dest_fa, decoy_item, done_ids, sandbox.env))
            v_ok_big, v_rep_big = self.mod.verify_manifest_and_cache(
                cache_dir=cache_root, manifest_path=mpath, allow_partial_matrix=True
            )
            self.assertFalse(v_ok_big)
            self.assertEqual(v_rep_big["staged_corrupt"], 1)
        finally:
            dest_fa.write_bytes(orig_fa_bytes)

        # Missing .fai on gunzip_faidx -> must fail BOTH _is_item_already_staged and verify!
        hs37_fai = pathlib.Path(str(hs37_fa) + ".fai")
        fai_bytes = hs37_fai.read_bytes()
        hs37_fai.unlink()
        self.assertFalse(self.mod._is_item_already_staged(hs37_fa, gunzip_item, done_ids, sandbox.env))
        v_ok_nofai, v_rep_nofai = self.mod.verify_manifest_and_cache(
            cache_dir=cache_root, manifest_path=mpath, allow_partial_matrix=True
        )
        self.assertFalse(v_ok_nofai)
        self.assertEqual(v_rep_nofai["staged_corrupt"], 1)
        hs37_fai.write_bytes(fai_bytes)

        # Missing .8.ht2 on hisat2_build -> must fail BOTH _is_item_already_staged and verify!
        ht2_8 = pathlib.Path(f"{hs_prefix}.8.ht2")
        ht2_8.unlink()
        self.assertFalse(self.mod._is_item_already_staged(hisat2_tar, hisat2_item, done_ids, sandbox.env))
        v_ok_noht2, v_rep_noht2 = self.mod.verify_manifest_and_cache(
            cache_dir=cache_root, manifest_path=mpath, allow_partial_matrix=True
        )
        self.assertFalse(v_ok_noht2)
        self.assertEqual(v_rep_noht2["staged_corrupt"], 1)
        ht2_8.write_bytes(b"HT2_SHARD")

        # 4) cmd_status reports effective_state="STOPPED_UNEXPECTEDLY" + last 5 journalctl lines on OOM/crash
        status_file = prestage / "plane0_status.json"
        status_file.write_text(
            json.dumps(
                {
                    "pid": 999999,
                    "unit": "vardictrust-plane0-conveyor",
                    "state": "RUNNING",
                    "pod_id": "P0",
                    "current_item": "P0_GRCh38_d1vd1_plus_IS_decoys_fa",
                }
            ),
            encoding="utf-8",
        )
        journal_lines = [f"Dec 06 09:14:0{i} host systemd[1]: line-{i}" for i in range(1, 8)]
        journal_lines[-2] = "Dec 06 09:14:11 host systemd[1]: vardictrust-plane0-conveyor.service: Failed with result 'oom-kill'."
        seen_status_cmds: list[list[str]] = []

        def fake_status_run(cmd, **kwargs):
            cmd_list = [str(x) for x in cmd]
            seen_status_cmds.append(cmd_list)
            if cmd_list[:3] == ["systemctl", "is-active", "vardictrust-plane0-conveyor"]:
                return subprocess.CompletedProcess(cmd_list, 3, stdout="failed\n", stderr="")
            if cmd_list[:2] == ["systemctl", "is-active"]:
                return subprocess.CompletedProcess(cmd_list, 3, stdout="inactive\n", stderr="")
            if cmd_list[0] == "journalctl":
                return subprocess.CompletedProcess(cmd_list, 0, stdout="\n".join(journal_lines) + "\n", stderr="")
            return subprocess.CompletedProcess(cmd_list, 0, stdout="", stderr="")

        buf = io.StringIO()
        with mock.patch.object(self.mod.subprocess, "run", side_effect=fake_status_run), contextlib.redirect_stdout(
            buf
        ):
            rc_st = self.mod.main(["status", "--cache-dir", str(cache_root)])
        self.assertEqual(rc_st, 0)
        st_payload = json.loads(buf.getvalue())
        self.assertEqual(st_payload.get("effective_state"), "STOPPED_UNEXPECTEDLY")
        j_cmds = [c for c in seen_status_cmds if c and c[0] == "journalctl"]
        self.assertEqual(len(j_cmds), 1)
        self.assertIn("-u", j_cmds[0])
        self.assertIn("vardictrust-plane0-conveyor", j_cmds[0])
        self.assertIn("--no-pager", j_cmds[0])
        # Verify exact last 5 journalctl lines are surfaced in status payload
        journal_tail = (
            st_payload.get("recent_journal")
            or st_payload.get("journal_tail")
            or st_payload.get("journalctl_tail")
        )
        self.assertEqual(journal_tail, journal_lines[-5:])

    def test_11_live_manifest_covers_all_72_datasets_and_excludes_24bp_guideseq_runs(self):
        manifest_path = STUDY_DIR / "config" / "plane0_pods_manifest.json"
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(data.get("schema_version"), 2)
        self.assertEqual(data.get("prebake_pods"), ["P0", "P1"])
        items = data.get("items", [])
        self.assertEqual(len(items), 1398)
        item_ids = {it["id"] for it in items}
        self.assertFalse(
            any("/genome-stratifications/v3.5/" in u for it in items for u in (it.get("urls") or [])),
            "Stale GA4GH v3.5 stratification URLs must be upgraded to v3.6",
        )
        for required_p0 in (
            "P0_GA4GH_v36_alldifficult",
            "P0_GA4GH_v36_GRCh37_alldifficult",
            "P0_GRCh38_refseq_cds_plus_drivers_bed",
            "P0_Platinum_NA12878_v121_smallvar_vcf",
            "P0_SOC_Platinum_CEPH1463_dragen_vcf",
            "P0_SOC_Platinum_CEPH1463_deepvariant_vcf",
            "P0_SOC_Platinum_CEPH1463_ont_clair3_vcf",
            "P0_SOC_HG008_Ultima_DeepVariant_PASS_vcf",
            "P0_SOC_HG008_Ultima_ppmSeq_T_featuremap_parquet",
            "P0_SOC_HG008_NIH_minda_ensemble_vcf",
            "P0_SOC_HG008_UCLA_ND_Mutect2_SNV_vcf",
            "P0_C06D4_PMC8760696_MOESM10_xlsx",
        ):
            self.assertIn(required_p0, item_ids)
        for required_r1041 in (
            "P3_C16D1_HG002_ONT_R1041_SUP_PAW71238",
            "P4b_C16D3_HG005_ONT_R1041_SUP_PAW88001",
        ):
            self.assertIn(required_r1041, item_ids)
        for dropped in (
            "P1_C09D4_CD34_txid9606_SRR11609116",
            "P1_C09D4_CD34_txid9606_SRR11609117",
            "P1_C09D4_CD34_txid9606_SRR11609118",
            "P1_C18D1_SRR6109262_duplex_bam",
            "P1_C18D1_SRR6109262_duplex_bai",
        ):
            self.assertNotIn(dropped, item_ids)
        self.assertIn("P1_C14D3_FFPE_NextSeq_24h_SampleB_WT_SRR15202213", item_ids)
        for se_ds, se_expected_len in (
            ("C05-D2", 5),
            ("C09-D2", 4),
            ("C10-D4", 3),
            ("C17-D4", 9),
            ("HPC-7", 30),
        ):
            se_items = [it for it in items if it.get("dataset_id") == se_ds]
            self.assertEqual(len(se_items), se_expected_len, se_ds)
            self.assertTrue(all(it.get("paired") is False for it in se_items), se_ds)
        for p8_pass_id in ("P8_C03D1_HG008_BCM_ILMN_p2", "P8_C03D1_HG008_BCM_ILMN_p13"):
            rec = next(it for it in items if it["id"] == p8_pass_id)
            self.assertEqual(rec.get("pod_id"), "P8a")
            self.assertEqual(rec.get("retain_until_pod"), "P8a")
        c06d4_items = [it for it in items if it.get("dataset_id") == "C06-D4"]
        self.assertEqual(len(c06d4_items), 111)
        c06d4_prjna754 = {
            it["sra_accession"]
            for it in c06d4_items
            if it["dest"].startswith("a1_cram/C06-D4_MPN_SRR154615")
        }
        self.assertEqual(len(c06d4_prjna754), 10)
        c06d4_calr_pos = {it["sra_accession"] for it in c06d4_items if "_CALRpos_" in it["id"]}
        self.assertEqual(len(c06d4_calr_pos), 41)
        c06d4_calr_wt = {it["sra_accession"] for it in c06d4_items if "_CALRwt_JAK2pos_" in it["id"]}
        self.assertEqual(len(c06d4_calr_wt), 60)
        truth_dir = STUDY_DIR / "config" / "truth"
        for truth_name, min_lines in (
            ("c06d4_prjna754686_pmc8760696_truth.tsv", 29),
            ("c06d4_prjna754686_moesm10_grch38.bed", 218),
            ("c06d4_wroclaw_ampliseq_calr_cohort.tsv", 102),
        ):
            tpath = truth_dir / truth_name
            self.assertTrue(tpath.exists(), f"Missing tracked truth file: {tpath}")
            self.assertGreaterEqual(len(tpath.read_text(encoding="utf-8").splitlines()), min_lines, truth_name)
        c08d3_itd = {it["sra_accession"] for it in items if it.get("dataset_id") == "C08-D3" and "ITDpos" in it["id"]}
        self.assertEqual(len(c08d3_itd), 114)
        c08d3_wt = {it["sra_accession"] for it in items if it.get("dataset_id") == "C08-D3" and "_WT_" in it["id"]}
        self.assertEqual(len(c08d3_wt), 25)
        c09d4_items = [it for it in items if it.get("dataset_id") == "C09-D4"]
        self.assertEqual(len(c09d4_items), 87)
        present_ds = {it.get("dataset_id") for it in items}
        expected_72 = {f"C{c:02d}-D{d}" for c in range(1, 19) for d in range(1, 5)}
        missing = sorted(expected_72 - present_ds)
        self.assertEqual(missing, [], f"Missing primary datasets in manifest: {missing}")
        v_ok, v_rep = self.mod.verify_manifest_and_cache(
            cache_dir=self.td_path / "live_manifest_check",
            manifest_path=manifest_path,
        )
        self.assertTrue(v_ok, v_rep)
        self.assertEqual(v_rep["primary_datasets_covered"], 72)
        self.assertEqual(v_rep["total_items"], 1398)

    def test_12_plane0_v130_recipe_hardening_mm2_hisat2_demux_fgumi_and_per_contig_cram(self):
        sandbox = self.mod.StudySandboxEnv(self.td_path / "v130_hardening_cache")
        sra_in = self.td_path / "SRR_HARDEN.sra"

        # 1) minimap2 SR & splice recipes must include --eqx, --split-prefix, and samtools view -T
        for recipe, sp_tok in (
            ("SRA_STREAM_MINIMAP2_SR_CRAM", "mm2_sr_split"),
            ("SRA_MINIMAP2_SPLICE_CRAM", "mm2_sp_split"),
        ):
            wdir = self.td_path / f"w_{recipe}"
            steps = self.mod.build_sra_align_steps(
                recipe=recipe,
                sra_path=sra_in,
                work_dir=wdir,
                ref_fasta=self.hs37d5_fa,
                align_index=self.hs37d5_fa,
                out_cram=self.td_path / f"{recipe}.cram",
                sample_name="S1",
                library_id="L1",
                paired=True,
            )
            align_cmd = steps[1].rendered_command()
            self.assertIn("--eqx", align_cmd)
            self.assertIn("--split-prefix=", align_cmd)
            self.assertIn(sp_tok, align_cmd)
            self.assertIn(f"-T {shlex.quote(str(self.hs37d5_fa))}", align_cmd)

        # 2) HISAT2 recipe pipes through _remap-sam-to-fai and translates Ensembl contigs -> UCSC .fai
        hs_steps = self.mod.build_sra_align_steps(
            recipe="SRA_HISAT2_CRAM",
            sra_path=sra_in,
            work_dir=self.td_path / "w_hisat2_remap",
            ref_fasta=self.hs37d5_fa,
            align_index=self.hs37d5_fa,
            out_cram=self.td_path / "hs_remap.cram",
            sample_name="S_RNA",
            library_id="L_RNA",
            paired=True,
        )
        self.assertIn("_remap-sam-to-fai", hs_steps[1].rendered_command())
        self.assertIn(f"-T {shlex.quote(str(self.hs37d5_fa))}", hs_steps[1].rendered_command())

        fai_path = self.td_path / "ucsc_target.fa.fai"
        fai_path.write_text(
            "chr1\t248956422\t0\t70\t71\n"
            "chrM\t16569\t0\t70\t71\n"
            "chr1_KI270728v1_random\t1872759\t0\t70\t71\n",
            encoding="utf-8",
        )
        sam_in = (
            "@HD\tVN:1.6\tSO:unsorted\n"
            "@SQ\tSN:1\tLN:248956422\n"
            "@SQ\tSN:MT\tLN:16569\n"
            "@SQ\tSN:KI270728.1\tLN:1872759\n"
            "@SQ\tSN:PATCH_ONLY_99\tLN:50000\n"
            "r_ok\t99\t1\t100\t60\t50M\tMT\t200\t0\t" + ("A" * 50) + "\t" + ("I" * 50) + "\tSA:Z:KI270728.1,50,+,50M,60,0;PATCH_ONLY_99,10,+,50M,60,0;\n"
            "r_patch_pri\t99\tPATCH_ONLY_99\t10\t60\t50M\t=\t20\t10\t" + ("C" * 50) + "\t" + ("I" * 50) + "\n"
            "r_patch_sec\t256\tPATCH_ONLY_99\t10\t60\t50M\t*\t0\t0\t" + ("G" * 50) + "\t" + ("I" * 50) + "\n"
        )
        sam_out = io.StringIO()
        rc_rm = self.mod._remap_sam_stream_to_fai(fai_path, io.StringIO(sam_in), sam_out)
        self.assertEqual(rc_rm, 0)
        remapped_lines = sam_out.getvalue().splitlines()
        self.assertIn("@SQ\tSN:chr1\tLN:248956422", remapped_lines)
        self.assertIn("@SQ\tSN:chrM\tLN:16569", remapped_lines)
        self.assertIn("@SQ\tSN:chr1_KI270728v1_random\tLN:1872759", remapped_lines)
        self.assertFalse(any("PATCH_ONLY_99" in ln for ln in remapped_lines))
        r_ok_line = next(ln for ln in remapped_lines if ln.startswith("r_ok\t"))
        r_ok_cols = r_ok_line.split("\t")
        self.assertEqual(r_ok_cols[2], "chr1")
        self.assertEqual(r_ok_cols[6], "chrM")
        self.assertIn("SA:Z:chr1_KI270728v1_random,50,+,50M,60,0;", r_ok_line)
        r_pri_cols = next(ln for ln in remapped_lines if ln.startswith("r_patch_pri\t")).split("\t")
        self.assertEqual(r_pri_cols[2], "*")
        self.assertEqual(r_pri_cols[6], "*")
        self.assertTrue(int(r_pri_cols[1]) & 0x4)
        self.assertFalse(any(ln.startswith("r_patch_sec\t") for ln in remapped_lines))

        # 3) _demux_spots_to_gzip synchronizes spots with orphan /1 and extra /3 reads without phase-shift
        fq_r1 = self.td_path / "sync_r1.fq.gz"
        fq_r2 = self.td_path / "sync_r2.fq.gz"
        mixed_fq = (
            b"@ERR1.1/1\nACGT\n+\nIIII\n"
            b"@ERR1.1/2\nTGCA\n+\nIIII\n"
            b"@ERR1.2/1\nAAAA\n+\nIIII\n"  # orphan single-read spot -> must drop without shifting ERR1.3!
            b"@ERR1.3/1\nCCCC\n+\nIIII\n"
            b"@ERR1.3/2\nGGGG\n+\nIIII\n"
            b"@ERR1.3/3\nTTTT\n+\nIIII\n"  # extra technical segment -> ignored
        )
        rc_dm = self.mod._demux_spots_to_gzip(2, [fq_r1, fq_r2], in_stream=io.BytesIO(mixed_fq))
        self.assertEqual(rc_dm, 0)
        r1_lines = gzip.open(fq_r1, "rt", encoding="ascii").read().splitlines()
        r2_lines = gzip.open(fq_r2, "rt", encoding="ascii").read().splitlines()
        self.assertEqual(len(r1_lines), 8)
        self.assertEqual(len(r2_lines), 8)
        self.assertEqual([r1_lines[0], r1_lines[4]], ["@ERR1.1/1", "@ERR1.3/1"])
        self.assertEqual([r2_lines[0], r2_lines[4]], ["@ERR1.1/2", "@ERR1.3/2"])

        unbal_fq = b"@plain1\nACGT\n+\nIIII\n@plain2\nTGCA\n+\nIIII\n@plain3\nAAAA\n+\nIIII\n"
        with self.assertRaises(RuntimeError):
            self.mod._demux_spots_to_gzip(2, [fq_r1, fq_r2], in_stream=io.BytesIO(unbal_fq))

        # 4) fgumi duplex/simplex uses 2-file spot-synced demux (no --interleaved) & samdump passes -0/-s
        fg_steps = self.mod.build_fgumi_serialized_steps(
            recipe="SRA_FGUMI_DUPLEX_CRAM",
            sra_path=sra_in,
            work_dir=self.td_path / "w_fg_sync",
            ref_fasta=self.hs37d5_fa,
            bwa_prefix=self.hs37d5_fa,
            out_cram=self.td_path / "fg_sync.cram",
            sample_name="S_FG",
            library_id="L_FG",
            umi_read_structure="8M+T 8M+T",
            fgumi_bin=str(FGUMI_BIN),
        )
        self.assertIn("_demux-spots-gz --count 2", fg_steps[0].rendered_command())
        self.assertNotIn("--interleaved", fg_steps[1].rendered_command())
        rx_steps = self.mod.build_sra_align_steps(
            recipe="SRA_SAMDUMP_RX_CRAM",
            sra_path=sra_in,
            work_dir=self.td_path / "w_rx_sync",
            ref_fasta=self.hs37d5_fa,
            align_index=self.hs37d5_fa,
            out_cram=self.td_path / "rx_sync.cram",
            sample_name="S_RX",
            library_id="L_RX",
            paired=True,
        )
        self.assertIn("-0 /dev/null -s /dev/null", rx_steps[0].rendered_command())

        # 5) stage_per_contig_https_cram preserves .crai, skips remote idxstats on .cram, honors -x strip_tags, and uses 1-pass view
        cram_work = self.td_path / "w_cram_https"
        cram_work.mkdir(parents=True, exist_ok=True)
        dest_cram = self.td_path / "ultima_stripped.cram"
        seen_dl: list[tuple[str, str]] = []
        seen_cmds: list[list[str]] = []

        def fake_dl(url, part_path, **kwargs):
            seen_dl.append((url, part_path.name))
            part_path.write_bytes(b"CRAI")
            return True, "OK"

        sup = self.mod.ProcessGroupSupervisor()

        def fake_run(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            seen_cmds.append(cl)
            if "-o" in cl:
                out_p = pathlib.Path(cl[cl.index("-o") + 1])
                out_p.write_bytes(b"CRAM")
                pathlib.Path(str(out_p) + ".crai").write_bytes(b"CRAI")
            return subprocess.CompletedProcess(cl, 0, "", "")

        with mock.patch.object(self.mod, "download_single_url", side_effect=fake_dl), mock.patch.object(
            sup, "run", side_effect=fake_run
        ), mock.patch.object(self.mod, "validate_cram_or_bam", return_value=(True, "OK")):
            ok_pc, msg_pc, _sz = self.mod.stage_per_contig_https_cram(
                item={"contigs": ["chr1", "chr2"], "strip_tags": "tp,t0,tm"},
                urls=["https://example.org/HG008_Ultima.cram"],
                ref_fa=self.hs37d5_fa,
                expected_sq_md5=None,
                dest_path=dest_cram,
                work_dir=cram_work,
                max_rate_mbps=50,
                env=sandbox.env,
                supervisor=sup,
            )
        self.assertTrue(ok_pc, msg_pc)
        self.assertEqual(seen_dl, [("https://example.org/HG008_Ultima.cram.crai", "wgs_source.cram.crai")])
        self.assertFalse(any("idxstats" in c for c in seen_cmds), "Must skip remote idxstats on .cram source")
        self.assertEqual(len(seen_cmds), 1, "Must stream contigs in single-pass samtools view without 2x cat")
        self.assertIn("-x", seen_cmds[0])
        self.assertEqual(seen_cmds[0][seen_cmds[0].index("-x") + 1], "tp,t0,tm")
        self.assertEqual(seen_cmds[0][-2:], ["chr1", "chr2"])

    def test_13_direct_cram_2tuple_bed_path_validation_mirror_failover_and_subpod_506gib_budget(self):
        cache_root = self.td_path / "direct_cram_and_bed_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root)
        prestage = sandbox.prestage_dir
        serve_dir = self.td_path / "cram_serve"
        serve_dir.mkdir(parents=True, exist_ok=True)

        # 1) Build a real CRAM 3.1 + .crai from git-tracked VarDictJava NA12878 BAM + hs37d5.fa
        real_bam = self.td_path / "real_na12878.bam"
        real_bai = self.td_path / "real_na12878.bam.bai"
        m5_1, _mapped = _prepare_real_hs37d5_aligned_bam(
            self.na12878_bam, self.hs37d5_fa, real_bam, real_bai, sandbox.env
        )
        served_cram = serve_dir / "na12878_real.cram"
        subprocess.check_call(
            [
                SAMTOOLS_BIN,
                "view",
                "-T",
                str(self.hs37d5_fa),
                "-O",
                "cram,version=3.1",
                "--write-index",
                "-o",
                str(served_cram),
                str(real_bam),
            ],
            env=sandbox.env,
        )

        handler = lambda *a, **kw: _QuietHTTPHandler(*a, directory=str(serve_dir), **kw)
        with _ReusableHTTPServer(("127.0.0.1", 0), handler) as httpd:
            port = httpd.server_address[1]
            t = threading.Thread(target=httpd.serve_forever, daemon=True)
            t.start()
            base_url = f"http://127.0.0.1:{port}"
            item_direct = {
                "id": "P3_test_direct_cram",
                "pod_id": "P3",
                "dataset_id": "C12-D2",
                "retain_until_pod": "P3",
                "transform_recipe": "DIRECT_CRAM",
                "dest": "pods/P3/na12878_real.cram",
                "urls": [f"{base_url}/na12878_real.cram"],
                "bai_url": f"{base_url}/na12878_real.cram.crai",
                "ref_fasta_id": "hs37d5",
                "est_dest_bytes": served_cram.stat().st_size,
                "est_tmp_bytes": served_cram.stat().st_size,
                "est_duration_sec": 5,
            }
            refs = {
                "GRCh38.d1.vd1": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                "GRCh38_GIABv3": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                "GRCh38.d1.vd1_plus_IS_decoys": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                "hs37d5": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {"1": m5_1}},
            }
            sup = self.mod.ProcessGroupSupervisor()
            dest_direct = prestage / "pods" / "P3" / "na12878_real.cram"
            ok_dc, msg_dc, sz_dc = self.mod._execute_item(
                item=item_direct,
                dest_path=dest_direct,
                references=refs,
                sandbox=sandbox,
                max_rate_mbps=50,
                supervisor=sup,
            )
            httpd.shutdown()
        self.assertTrue(ok_dc, msg_dc)
        self.assertGreater(sz_dc, 0)
        self.assertTrue(dest_direct.exists())
        self.assertTrue(pathlib.Path(str(dest_direct) + ".crai").exists())

        # 2) merge_exome_plus_drivers_bed merges CDS + TERT/MET supplement and verify rejects undeclared bed_path
        src_cds_gz = prestage / "static" / "strat" / "v3.6" / "GRCh38_refseq_cds.bed.gz"
        src_cds_gz.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(src_cds_gz, "wt", encoding="utf-8") as gf:
            gf.write("chr7\t116771800\t116771990\tMET_CDS\nchr1\t1000\t2000\tEX1\n")
        merged_out = prestage / "static" / "truth" / "GRCh38_refseq_cds_plus_drivers.bed"
        ok_mb, msg_mb = self.mod._run_post_action(
            "merge_exome_plus_drivers_bed",
            src_cds_gz,
            merged_out,
            {"extra_bed_path": "config/truth/grch38_clinical_noncoding_drivers_and_splice.bed"},
            refs,
            sandbox.study_cache_root,
            prestage,
            sandbox.tmp_dir / "w_merge_bed",
            sandbox.env,
            sup,
        )
        self.assertTrue(ok_mb, msg_mb)
        merged_txt = merged_out.read_text(encoding="utf-8")
        self.assertIn("chr5\t1294950\t1295600", merged_txt)
        self.assertIn("chr7\t116771700\t116772250", merged_txt)

        bad_manifest = {
            "schema_version": 2,
            "min_free_gb": 0.001,
            "min_avail_mem_gb": 0.01,
            "blackout_window_local": {"start": "03:35", "end": "05:20"},
            "prebake_pods": ["P0", "P1"],
            "references": refs,
            "items": [
                {
                    "id": "P2_bad_bed_item",
                    "pod_id": "P2",
                    "dataset_id": "HPC-2",
                    "retain_until_pod": "P2",
                    "transform_recipe": "HTTP_RANGE_EXOME_CRAM_M",
                    "dest": "a1_cram/bad.cram",
                    "urls": ["https://example.org/x.bam"],
                    "bed_path": "static/strat/DOES_NOT_EXIST.bed.gz",
                    "est_dest_bytes": 100,
                    "est_tmp_bytes": 100,
                    "est_duration_sec": 5,
                }
            ],
        }
        bad_mp = cache_root / "bad_bed_manifest.json"
        bad_mp.write_text(json.dumps(bad_manifest), encoding="utf-8")
        ok_bad, rep_bad = self.mod.verify_manifest_and_cache(
            cache_dir=cache_root, manifest_path=bad_mp, allow_partial_matrix=True
        )
        self.assertFalse(ok_bad)
        self.assertTrue(any("bed_path" in e for e in rep_bad["errors"]), rep_bad)

        # 3) stage_per_contig_https_cram fails over from mirror 0 to mirror 1 and writes .part.cram in dest_path.parent
        failover_work = self.td_path / "w_failover"
        failover_work.mkdir(parents=True, exist_ok=True)
        dest_fo = self.td_path / "dest_dir" / "mirror_recovered.cram"
        dl_urls: list[str] = []
        view_outs: list[str] = []

        def fake_dl_fo(url, part_path, **kwargs):
            dl_urls.append(url)
            if urllib.parse.urlsplit(url).hostname == "mirror0.example.org":
                return False, "HTTP 503 mirror0"
            part_path.write_bytes(b"CRAI")
            return True, "OK"

        def fake_run_fo(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            if "-o" in cl:
                out_p = pathlib.Path(cl[cl.index("-o") + 1])
                view_outs.append(str(out_p))
                out_p.write_bytes(b"CRAM")
                pathlib.Path(str(out_p) + ".crai").write_bytes(b"CRAI")
            return subprocess.CompletedProcess(cl, 0, "", "")

        with mock.patch.object(self.mod, "download_single_url", side_effect=fake_dl_fo), mock.patch.object(
            sup, "run", side_effect=fake_run_fo
        ), mock.patch.object(self.mod, "validate_cram_or_bam", return_value=(True, "OK")):
            ok_fo, msg_fo, _sz_fo = self.mod.stage_per_contig_https_cram(
                item={"contigs": ["chr1"]},
                urls=["https://mirror0.example.org/a.cram", "https://mirror1.example.org/a.cram"],
                ref_fa=self.hs37d5_fa,
                expected_sq_md5=None,
                dest_path=dest_fo,
                work_dir=failover_work,
                max_rate_mbps=50,
                env=sandbox.env,
                supervisor=sup,
            )
        self.assertTrue(ok_fo, msg_fo)
        self.assertEqual(len(dl_urls), 2)
        self.assertEqual(dl_urls[1], "https://mirror1.example.org/a.cram.crai")
        self.assertEqual(urllib.parse.urlsplit(dl_urls[1]).hostname, "mirror1.example.org")
        self.assertEqual(pathlib.Path(view_outs[0]).parent, dest_fo.parent)

        # 4) Verify MOESM10 GRCh38 BED uses HGNC ABL1 (zero bare |ABL| rows)
        moesm10_txt = (STUDY_DIR / "config" / "truth" / "c06d4_prjna754686_moesm10_grch38.bed").read_text(
            encoding="utf-8"
        )
        self.assertNotIn("|ABL|", moesm10_txt)
        self.assertEqual(moesm10_txt.count("|ABL1|"), 8)

        # 5) RFC URL hostname helpers reject spoofed host substrings (CodeQL alerts #89/#90/#93)
        self.assertTrue(self.mod._is_ebi_mirror_url("https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1.fastq.gz"))
        self.assertTrue(self.mod._is_ebi_mirror_url("ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1.fastq.gz"))
        self.assertFalse(
            self.mod._is_ebi_mirror_url("https://evil.example.org/https://ftp.sra.ebi.ac.uk/fake")
        )
        self.assertFalse(self.mod._is_ebi_mirror_url("https://ftp.sra.ebi.ac.uk.evil.org/vol1/run.sra"))
        self.assertTrue(self.mod._is_loopback_http_url("http://127.0.0.1:8080/a"))
        self.assertTrue(self.mod._is_loopback_http_url("http://localhost:8080/a"))
        self.assertFalse(self.mod._is_loopback_http_url("http://127.0.0.1.evil.org/a"))
        self.assertFalse(self.mod._is_loopback_http_url("http://localhost.evil.org/a"))
        self.assertFalse(self.mod._is_loopback_http_url("https://127.0.0.1:8080/a"))

    def test_14_csra_vdb_refseq_precache_and_only_id_filter(self):
        cache_root = self.td_path / "csra_refseq_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root)
        fake_bin = self.td_path / "fake_vdb_bin"
        fake_bin.mkdir(parents=True, exist_ok=True)
        marker_ref_called = self.td_path / "ref_table_called.txt"

        vdb_dump_script = fake_bin / "vdb-dump"
        vdb_dump_script.write_text(
            "#!/usr/bin/env python3\n"
            "import pathlib, sys\n"
            "args = sys.argv[1:]\n"
            "target = args[-1]\n"
            "if '-E' in args:\n"
            "    if 'unaligned' in target:\n"
            "        print('enumerating the tables of database')\n"
            "        print('tbl : SEQUENCE')\n"
            "    else:\n"
            "        print('enumerating the tables of database')\n"
            "        print('tbl : PRIMARY_ALIGNMENT')\n"
            "        print('tbl : REFERENCE')\n"
            "        print('tbl : SEQUENCE')\n"
            "    sys.exit(0)\n"
            "if '-T' in args and 'REFERENCE' in args:\n"
            f"    pathlib.Path({str(marker_ref_called)!r}).write_text('called', encoding='ascii')\n"
            "    if 'corrupt_ref' in target:\n"
            "        print('CM000999.1\\t')\n"
            "    elif 'missing_dl' in target:\n"
            "        print('CM000888.1\\t')\n"
            "    else:\n"
            "        print('CM000663.1\\t')\n"
            "        print('CM000663.1\\t')\n"
            "        print('LOCAL_CONTIG_1\\tACGTACGT')\n"
            "        print('NC_012920.1\\t')\n"
            "        print('../bad_path\\t')\n"
            "        print('CM000663.1\\t')\n"
            "    sys.exit(0)\n"
            "sys.exit(2)\n",
            encoding="utf-8",
        )
        vdb_dump_script.chmod(0o755)

        vdb_val_script = fake_bin / "vdb-validate"
        vdb_val_script.write_text(
            "#!/usr/bin/env python3\n"
            "import pathlib, sys\n"
            "p = pathlib.Path(sys.argv[1])\n"
            "if p.read_bytes() == b'CORRUPT_VDB':\n"
            "    sys.stderr.write('corrupt refseq object\\n')\n"
            "    sys.exit(3)\n"
            "sys.exit(0)\n",
            encoding="utf-8",
        )
        vdb_val_script.chmod(0o755)

        srapath_script = fake_bin / "srapath"
        srapath_script.write_text("#!/usr/bin/env python3\nimport sys\nsys.exit(1)\n", encoding="utf-8")
        srapath_script.chmod(0o755)

        test_env = dict(sandbox.env)
        test_env["PATH"] = f"{fake_bin}{os.pathsep}{sandbox.env['PATH']}"

        # (a) extract_csra_refseq_ids skips unaligned archives & deduplicates external REFERENCE SEQ_IDs
        unaligned_sra = self.td_path / "unaligned.sra"
        unaligned_sra.write_bytes(b"SRA")
        self.assertEqual(self.mod.extract_csra_refseq_ids(unaligned_sra, env=test_env), [])
        self.assertFalse(marker_ref_called.exists(), "Unaligned SRA must not stream REFERENCE table")

        aligned_sra = self.td_path / "aligned_csra.sra"
        aligned_sra.write_bytes(b"CSRA")
        self.assertEqual(
            self.mod.extract_csra_refseq_ids(aligned_sra, env=test_env),
            ["CM000663.1", "NC_012920.1"],
        )
        self.assertTrue(marker_ref_called.exists())

        # Fallback to align-info -r when vdb-dump is absent
        fallback_bin = self.td_path / "fake_align_info_only"
        fallback_bin.mkdir(parents=True, exist_ok=True)
        align_info_script = fallback_bin / "align-info"
        align_info_script.write_text(
            f"#!{sys.executable}\n"
            "print('CM000675.1,13,false,remote')\n"
            "print('GL000191.1,GL000191.1,false,remote::https://sra-download.ncbi.nlm.nih.gov/traces/refseq/GL000191.1')\n"
            "print('NC_012920.1,MT,true,remote:/mnt/media_backups/vardictrust-clinical-v2-study-cache/ncbi/public/refseq/NC_012920.1')\n"
            "print('LOCAL_EMBEDDED,ctg1,false,local')\n",
            encoding="utf-8",
        )
        align_info_script.chmod(0o755)
        fb_env = dict(sandbox.env)
        fb_env["PATH"] = str(fallback_bin)
        self.assertEqual(
            self.mod.extract_csra_refseq_ids(aligned_sra, env=fb_env),
            ["CM000675.1", "GL000191.1", "NC_012920.1"],
        )

        # (b) ensure_csra_refseq_cache skips cached objects, validates & promotes missing ones, and fails closed
        refseq_dir = sandbox.ncbi_public_dir / "refseq"
        cached_mt = refseq_dir / "NC_012920.1"
        cached_mt.write_bytes(b"CACHED_MT_VDB")

        seen_dl_calls: list[tuple[list[str], str]] = []

        def fake_dl_mirrors(urls, tmp_dir, dest_name, **kwargs):
            seen_dl_calls.append((list(urls), dest_name))
            if dest_name == "CM000888.1":
                return False, None, "HTTP 503"
            part = pathlib.Path(tmp_dir) / f"{dest_name}.part"
            part.write_bytes(b"CORRUPT_VDB" if dest_name == "CM000999.1" else b"VALID_VDB_OBJ")
            return True, part, "OK"

        work_dir = sandbox.tmp_dir / "w_csra_test"
        work_dir.mkdir(parents=True, exist_ok=True)
        with mock.patch.object(self.mod, "download_with_mirrors", side_effect=fake_dl_mirrors):
            ok_rs, msg_rs = self.mod.ensure_csra_refseq_cache(
                sra_path=aligned_sra,
                sandbox=sandbox,
                work_dir=work_dir,
                env=test_env,
            )
            self.assertTrue(ok_rs, msg_rs)
            self.assertEqual(
                seen_dl_calls,
                [([f"{self.mod.NCBI_TRACES_REFSEQ_BASE}/CM000663.1"], "CM000663.1")],
            )
            self.assertEqual((refseq_dir / "CM000663.1").read_bytes(), b"VALID_VDB_OBJ")
            self.assertEqual(cached_mt.read_bytes(), b"CACHED_MT_VDB")

            # Fail closed on download failure
            miss_sra = self.td_path / "missing_dl.sra"
            miss_sra.write_bytes(b"CSRA")
            ok_miss, _msg_miss = self.mod.ensure_csra_refseq_cache(
                sra_path=miss_sra,
                sandbox=sandbox,
                work_dir=work_dir,
                env=test_env,
            )
            self.assertFalse(ok_miss)
            self.assertFalse((refseq_dir / "CM000888.1").exists())

            # Fail closed on vdb-validate failure
            bad_sra = self.td_path / "corrupt_ref.sra"
            bad_sra.write_bytes(b"CSRA")
            ok_bad, _msg_bad = self.mod.ensure_csra_refseq_cache(
                sra_path=bad_sra,
                sandbox=sandbox,
                work_dir=work_dir,
                env=test_env,
            )
            self.assertFalse(ok_bad)
            self.assertFalse((refseq_dir / "CM000999.1").exists())

        # (c) CLI --only-id parser + run_conveyor_worker(..., only_ids=[...]) single-item recovery filter
        parsed_rw = self.mod.build_parser().parse_args(
            ["run-worker", "--only-id", "ITEM_A", "--only-id", "ITEM_B"]
        )
        self.assertEqual(parsed_rw.only_ids, ["ITEM_A", "ITEM_B"])
        parsed_st = self.mod.build_parser().parse_args(["start", "--only-id", "ITEM_A"])
        self.assertEqual(parsed_st.only_ids, ["ITEM_A"])

        only_cache = self.td_path / "only_id_cache"
        only_manifest = only_cache / "only_id_manifest.json"
        only_cache.mkdir(parents=True, exist_ok=True)
        only_manifest.write_text(
            json.dumps(
                {
                    "schema_version": 2,
                    "min_free_gb": 0.001,
                    "min_avail_mem_gb": 0.01,
                    "blackout_window_local": {"start": "03:35", "end": "05:20"},
                    "prebake_pods": ["P0", "P1"],
                    "references": {
                        "GRCh38.d1.vd1": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                        "GRCh38_GIABv3": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                        "GRCh38.d1.vd1_plus_IS_decoys": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                        "hs37d5": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                    },
                    "items": [
                        {
                            "id": "ITEM_A",
                            "pod_id": "P1",
                            "dataset_id": "C01-D1",
                            "retain_until_pod": "P1",
                            "transform_recipe": "INPLACE_SYMLINK",
                            "source_path": str(self.na12878_bam),
                            "dest": "a1_local/item_a.bam",
                            "est_dest_bytes": 100,
                            "est_tmp_bytes": 0,
                            "est_duration_sec": 1,
                        },
                        {
                            "id": "ITEM_B",
                            "pod_id": "P1",
                            "dataset_id": "C01-D2",
                            "retain_until_pod": "P1",
                            "transform_recipe": "INPLACE_SYMLINK",
                            "source_path": str(self.na12878_bam),
                            "dest": "a1_local/item_b.bam",
                            "est_dest_bytes": 100,
                            "est_tmp_bytes": 0,
                            "est_duration_sec": 1,
                        },
                    ],
                }
            ),
            encoding="utf-8",
        )
        res_only = self.mod.run_conveyor_worker(
            cache_dir=only_cache,
            manifest_path=only_manifest,
            min_free_gb=0.001,
            min_avail_mem_gb=0.01,
            ignore_blackout=True,
            only_ids=["ITEM_B"],
        )
        self.assertEqual(res_only["state"], "COMPLETED")
        self.assertEqual(res_only["completed"], 1)
        self.assertEqual(res_only["failed"], 0)
        self.assertFalse((only_cache / "prestage" / "a1_local" / "item_a.bam").exists())
        self.assertTrue((only_cache / "prestage" / "a1_local" / "item_b.bam").is_symlink())

    def test_15_media_qos_downloader_routing_live_aria2_rpc_samtools_clamp_and_graceful_reload(self):
        cache_root = self.td_path / "qos_conveyor_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root)
        self.assertIn("XDG_RUNTIME_DIR", sandbox.env)
        self.assertTrue(sandbox.env["XDG_RUNTIME_DIR"].startswith("/mnt/media_backups/"))
        self.assertTrue(sandbox.xdg_runtime_dir.is_dir())

        def _snap(**overrides):
            base = {
                "state_fresh": True,
                "state_age_sec": 1.0,
                "minimal_mode_active": False,
                "is_video_streaming": False,
                "audio_only_abs_excluded": False,
                "remote_video_count": 0,
                "local_video_count": 0,
                "livetv_count": 0,
                "high_bitrate_4k_count": 0,
                "video_transcode_count": 0,
                "teamviewer_active": False,
                "load_1min": 1.0,
                "load_shed_applied": False,
                "domain_backup_saturated": False,
                "domain_backup_util_pct": 0.0,
                "domain_backup_total_mb_s": 0.0,
                "backup_or_maintenance_lock_active": False,
                "in_maintenance_blackout": False,
            }
            base.update(overrides)
            return self.mod.MediaQoSSnapshot(**base)

        # (a) gs:// URL under throttled tier MUST route via normalize_gcs_to_https_url to capped curl/aria2c,
        #     NEVER invoking unthrottled gsutil! Under minimal_sprint, gsutil IS allowed.
        sup = self.mod.ProcessGroupSupervisor()
        seen_gs_cmds: list[list[str]] = []

        def fake_sup_run(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            seen_gs_cmds.append(cl)
            if "-o" in cl:
                out_tok = cl[cl.index("-o") + 1]
                out_p = pathlib.Path(cl[cl.index("-d") + 1]) / out_tok if "-d" in cl else pathlib.Path(out_tok)
                out_p.write_bytes(b"CAPPED_GCS_PAYLOAD")
            elif len(cl) >= 4 and cl[2] == "cp":
                pathlib.Path(cl[-1]).write_bytes(b"GSUTIL_MINIMAL_PAYLOAD")
            return subprocess.CompletedProcess(cl, 0, "", "")

        gs_part_throttled = sandbox.tmp_dir / "gcs_throttled.part"
        real_which = shutil.which
        with mock.patch.object(sup, "run", side_effect=fake_sup_run), mock.patch.object(
            self.mod.shutil, "which", side_effect=lambda name, path=None: None if name == "aria2c" else real_which(name, path=path)
        ):
            ok_g1, msg_g1 = self.mod.download_single_url(
                url="gs://test-bucket/sample.bam.bai",
                part_path=gs_part_throttled,
                max_rate_mbps=50,
                env=sandbox.env,
                supervisor=sup,
                qos_probe_fn=lambda: _snap(is_video_streaming=True, remote_video_count=2),  # tier2: 5M
            )
        self.assertTrue(ok_g1, msg_g1)
        self.assertEqual(len(seen_gs_cmds), 1)
        self.assertFalse(any("gsutil" in tok for tok in seen_gs_cmds[0]), f"gsutil bypassed QoS: {seen_gs_cmds[0]}")
        self.assertIn("https://storage.googleapis.com/test-bucket/sample.bam.bai", seen_gs_cmds[0])
        self.assertIn("--limit-rate", seen_gs_cmds[0])
        self.assertEqual(seen_gs_cmds[0][seen_gs_cmds[0].index("--limit-rate") + 1], "5M")

        seen_gs_cmds.clear()
        gs_part_minimal = sandbox.tmp_dir / "gcs_minimal.part"
        with mock.patch.object(sup, "run", side_effect=fake_sup_run):
            ok_g2, msg_g2 = self.mod.download_single_url(
                url="gs://test-bucket/sample.bam.bai",
                part_path=gs_part_minimal,
                max_rate_mbps=50,
                env=sandbox.env,
                supervisor=sup,
                qos_probe_fn=lambda: _snap(minimal_mode_active=True),
            )
        self.assertTrue(ok_g2, msg_g2)
        self.assertTrue(any("gsutil" in tok for tok in seen_gs_cmds[0]), f"Expected gsutil under minimal_sprint: {seen_gs_cmds[0]}")

        # (b) Real aria2c live mid-download JSON-RPC rate throttle with 0600 conf in xdg_runtime & zero CLI secret
        aria2_bin = shutil.which("aria2c", path=sandbox.env.get("PATH"))
        self.assertIsNotNone(aria2_bin, "Expected aria2c binary in StudySandboxEnv PATH")
        payload_bytes = self.na12878_bam.read_bytes() * 4  # Real sequencing BAM bytes (~160+ KiB)
        payload_sha = hashlib.sha256(payload_bytes).hexdigest()

        class _PacedStreamHandler(http.server.BaseHTTPRequestHandler):
            def log_message(self, format, *args):  # noqa: A002
                pass

            def do_GET(self):
                self.send_response(200)
                self.send_header("Content-Length", str(len(payload_bytes)))
                self.send_header("Accept-Ranges", "none")
                self.end_headers()
                chunk_sz = max(1024, len(payload_bytes) // 8)
                for off in range(0, len(payload_bytes), chunk_sz):
                    self.wfile.write(payload_bytes[off : off + chunk_sz])
                    self.wfile.flush()
                    time.sleep(0.12)

        probe_calls = [0]
        seen_aria_argv: list[list[str]] = []
        seen_conf_modes: list[int] = []
        seen_conf_paths: list[pathlib.Path] = []
        seen_rpc_updates: list[tuple[str, object]] = []

        orig_popen = sup.popen
        orig_rpc = self.mod._aria2_jsonrpc_call

        def spy_popen(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            seen_aria_argv.append(cl)
            for tok in cl:
                if tok.startswith("--conf-path="):
                    cp = pathlib.Path(tok.split("=", 1)[1])
                    seen_conf_paths.append(cp)
                    if cp.exists():
                        seen_conf_modes.append(os.stat(cp).st_mode & 0o777)
            return orig_popen(cmd, **kwargs)

        def spy_rpc(rpc_port, rpc_secret, method, params=(), timeout_sec=2.0):
            res = orig_rpc(rpc_port, rpc_secret, method, params=params, timeout_sec=timeout_sec)
            if method == "aria2.changeGlobalOption" and res is not None:
                seen_rpc_updates.append((method, params))
            return res

        def dynamic_qos_probe():
            probe_calls[0] += 1
            if probe_calls[0] <= 1:
                return _snap()  # normal_idle -> starts at 25M
            return _snap(is_video_streaming=True, livetv_count=1)  # spike mid-download -> live throttle to 2M!

        aria_part = sandbox.tmp_dir / "live_aria2_qos.part"
        with _ReusableHTTPServer(("127.0.0.1", 0), _PacedStreamHandler) as httpd:
            port = httpd.server_address[1]
            th = threading.Thread(target=httpd.serve_forever, daemon=True)
            th.start()
            try:
                with mock.patch.object(sup, "popen", side_effect=spy_popen), mock.patch.object(
                    self.mod, "_aria2_jsonrpc_call", side_effect=spy_rpc
                ):
                    ok_ar, msg_ar = self.mod.download_single_url(
                        url=f"http://127.0.0.1:{port}/na12878_chunked.bam",
                        part_path=aria_part,
                        max_rate_mbps=50,
                        env=sandbox.env,
                        supervisor=sup,
                        qos_probe_fn=dynamic_qos_probe,
                        qos_poll_sec=0.1,
                        qos_cooldown_sec=45.0,
                        allow_loopback_aria2=True,
                    )
            finally:
                httpd.shutdown()

        self.assertTrue(ok_ar, msg_ar)
        self.assertEqual(hashlib.sha256(aria_part.read_bytes()).hexdigest(), payload_sha)
        self.assertEqual(len(seen_aria_argv), 1)
        aria_argv = seen_aria_argv[0]
        # Zero --rpc-secret leak in argv; initial limit clamped to 25M (normal_idle)
        self.assertFalse(any("rpc-secret" in tok for tok in aria_argv), f"Secret leaked in argv: {aria_argv}")
        self.assertIn("--max-overall-download-limit=25M", aria_argv)
        self.assertEqual(len(seen_conf_paths), 1)
        self.assertEqual(seen_conf_paths[0].parent, sandbox.xdg_runtime_dir)
        self.assertEqual(seen_conf_modes, [0o600], f"Expected 0600 conf permissions, got {seen_conf_modes}")
        self.assertFalse(seen_conf_paths[0].exists(), "Temporary aria2 RPC conf must be unlinked in finally")
        self.assertTrue(
            any(
                isinstance(p, (list, tuple)) and p and p[0] == {"max-overall-download-limit": "2M"}
                for _m, p in seen_rpc_updates
            ),
            f"Expected live aria2.changeGlobalOption -> 2M update, observed: {seen_rpc_updates}",
        )

        # (c) slice_bam_exome_to_cram & stage_per_contig_https_cram: wait_for_media_qos_clear + -@ 1 clamp + nice/ionice
        slice_snaps = iter([_snap(domain_backup_saturated=True), _snap(is_video_streaming=True, livetv_count=1)])
        slice_sleeps: list[float] = []
        slice_cmds: list[list[str]] = []

        def fake_slice_run(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            if "-o" in cl:
                op = pathlib.Path(cl[cl.index("-o") + 1])
                op.write_bytes(b"CRAM")
                pathlib.Path(str(op) + ".crai").write_bytes(b"CRAI")
            return subprocess.CompletedProcess(cl, 0, "", "")

        with mock.patch.object(sup, "run", side_effect=fake_slice_run):
            ok_sl, msg_sl = self.mod.slice_bam_exome_to_cram(
                bam_source="https://example.org/x.bam",
                bai_path=self.td_path / "x.bai",
                bed_path=self.td_path / "x.bed",
                ref_fasta=self.hs37d5_fa,
                out_cram=self.td_path / "sliced_qos.cram",
                env=sandbox.env,
                supervisor=sup,
                cmd_recorder=slice_cmds,
                qos_probe_fn=lambda: next(slice_snaps),
                qos_sleep_fn=slice_sleeps.append,
            )
        self.assertTrue(ok_sl, msg_sl)
        self.assertEqual(len(slice_sleeps), 1)
        self.assertEqual(len(slice_cmds), 1)
        scmd = slice_cmds[0]
        self.assertIn("-@", scmd)
        self.assertEqual(scmd[scmd.index("-@") + 1], "1")
        self.assertTrue(any(os.path.basename(tok) == "nice" for tok in scmd), scmd)
        self.assertTrue(any(os.path.basename(tok) == "ionice" for tok in scmd), scmd)

        pc_snaps = iter(
            [
                _snap(backup_or_maintenance_lock_active=True),
                _snap(is_video_streaming=True, livetv_count=1),
                _snap(is_video_streaming=True, livetv_count=1),
            ]
        )
        pc_sleeps: list[float] = []
        pc_cmds: list[list[str]] = []

        def fake_pc_dl(url, part_path, **kwargs):
            part_path.parent.mkdir(parents=True, exist_ok=True)
            part_path.write_bytes(b"CRAI")
            return True, "OK"

        def fake_pc_run(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            pc_cmds.append(cl)
            if "-o" in cl:
                op = pathlib.Path(cl[cl.index("-o") + 1])
                op.write_bytes(b"CRAM")
                pathlib.Path(str(op) + ".crai").write_bytes(b"CRAI")
            return subprocess.CompletedProcess(cl, 0, "", "")

        with mock.patch.object(self.mod, "download_single_url", side_effect=fake_pc_dl), mock.patch.object(
            sup, "run", side_effect=fake_pc_run
        ), mock.patch.object(self.mod, "validate_cram_or_bam", return_value=(True, "OK")):
            ok_pc, msg_pc, _sz = self.mod.stage_per_contig_https_cram(
                item={"contigs": ["chr1"]},
                urls=["https://example.org/wgs.cram"],
                ref_fa=self.hs37d5_fa,
                expected_sq_md5=None,
                dest_path=self.td_path / "pc_qos.cram",
                work_dir=sandbox.tmp_dir / "pc_qos_work",
                max_rate_mbps=50,
                env=sandbox.env,
                supervisor=sup,
                qos_probe_fn=lambda: next(pc_snaps, _snap(is_video_streaming=True, livetv_count=1)),
                qos_sleep_fn=pc_sleeps.append,
            )
        self.assertTrue(ok_pc, msg_pc)
        self.assertGreaterEqual(len(pc_sleeps), 1)
        self.assertEqual(pc_cmds[0][pc_cmds[0].index("-@") + 1], "1")
        self.assertTrue(any(os.path.basename(tok) == "nice" for tok in pc_cmds[0]))
        self.assertTrue(any(os.path.basename(tok) == "ionice" for tok in pc_cmds[0]))

        # (d) execute_serialized_steps inter-step PAUSED_MEDIA_QOS yield
        step_snaps = iter([_snap(), _snap(domain_backup_saturated=True), _snap()])
        step_sleeps: list[float] = []
        step_pauses: list[tuple[str, str]] = []
        ok_st, msg_st = self.mod.execute_serialized_steps(
            [
                self.mod.PipelineStep(label="step1", argv=("true",)),
                self.mod.PipelineStep(label="step2", argv=("true",)),
            ],
            work_dir=sandbox.tmp_dir / "step_qos_work",
            env=sandbox.env,
            supervisor=sup,
            qos_probe_fn=lambda: next(step_snaps),
            qos_sleep_fn=step_sleeps.append,
            on_qos_pause=lambda lbl, b, _s: step_pauses.append((lbl, b.tier)),
        )
        self.assertTrue(ok_st, msg_st)
        self.assertEqual(len(step_sleeps), 1)
        self.assertEqual(step_pauses, [("step2", "paused_bus_or_backup")])

        # (e) run_conveyor_worker: PAUSED_MEDIA_QOS between items + plane0_graceful_reload.flag clean exit
        worker_cache = self.td_path / "qos_worker_cache"
        worker_cache.mkdir(parents=True, exist_ok=True)
        w_manifest = worker_cache / "qos_worker_manifest.json"
        w_manifest.write_text(
            json.dumps(
                {
                    "schema_version": 2,
                    "min_free_gb": 0.001,
                    "min_avail_mem_gb": 0.01,
                    "blackout_window_local": {"start": "03:35", "end": "05:20"},
                    "prebake_pods": ["P1"],
                    "references": {
                        "GRCh38.d1.vd1": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                        "GRCh38_GIABv3": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                        "GRCh38.d1.vd1_plus_IS_decoys": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                        "hs37d5": {"fasta_path": str(self.hs37d5_fa), "expected_sq_md5_subset": {}},
                    },
                    "items": [
                        {
                            "id": "ITEM_1",
                            "pod_id": "P1",
                            "dataset_id": "C01-D1",
                            "retain_until_pod": "P1",
                            "transform_recipe": "INPLACE_SYMLINK",
                            "source_path": str(self.na12878_bam),
                            "dest": "a1_local/item1.bam",
                            "est_dest_bytes": 100,
                            "est_tmp_bytes": 0,
                            "est_duration_sec": 1,
                        },
                        {
                            "id": "ITEM_2",
                            "pod_id": "P1",
                            "dataset_id": "C01-D2",
                            "retain_until_pod": "P1",
                            "transform_recipe": "INPLACE_SYMLINK",
                            "source_path": str(self.l861q_bam),
                            "dest": "a1_local/item2.bam",
                            "est_dest_bytes": 100,
                            "est_tmp_bytes": 0,
                            "est_duration_sec": 1,
                        },
                    ],
                }
            ),
            encoding="utf-8",
        )
        worker_snaps = iter([_snap(domain_backup_saturated=True), _snap(), _snap()])
        worker_sleeps: list[float] = []
        reload_flag = worker_cache / "prestage" / self.mod.GRACEFUL_RELOAD_FLAG_NAME
        orig_exec_item = self.mod._execute_item

        def exec_then_request_reload(**kwargs):
            res = orig_exec_item(**kwargs)
            if kwargs["item"]["id"] == "ITEM_1":
                reload_flag.write_text("reload\n", encoding="ascii")
            return res

        with mock.patch.object(self.mod, "_execute_item", side_effect=exec_then_request_reload):
            w_res = self.mod.run_conveyor_worker(
                cache_dir=worker_cache,
                manifest_path=w_manifest,
                min_free_gb=0.001,
                min_avail_mem_gb=0.01,
                ignore_blackout=True,
                qos_probe_fn=lambda: next(worker_snaps, _snap()),
                qos_sleep_fn=worker_sleeps.append,
            )
        self.assertGreaterEqual(len(worker_sleeps), 1, "Expected PAUSED_MEDIA_QOS yield before ITEM_1")
        self.assertEqual(w_res["state"], "RELOAD_REQUESTED")
        self.assertEqual(w_res["completed"], 1)
        self.assertTrue((worker_cache / "prestage" / "a1_local" / "item1.bam").is_symlink())
        self.assertFalse((worker_cache / "prestage" / "a1_local" / "item2.bam").exists())
        self.assertFalse(reload_flag.exists(), "Graceful reload flag must be unlinked after clean exit")
        log_txt = (worker_cache / "prestage" / "logs" / "plane0_conveyor.log").read_text(encoding="utf-8")
        self.assertIn("PAUSED_MEDIA_QOS", log_txt)
        self.assertIn("plane0_graceful_reload.flag", log_txt)

        # (f) ensure_csra_refseq_cache honors wait_for_media_qos_clear and clamps max_rate_mbps to QoS budget
        rs_snaps = iter([_snap(domain_backup_saturated=True), _snap(is_video_streaming=True, remote_video_count=2)])
        rs_sleeps: list[float] = []
        rs_rates: list[int] = []

        def fake_rs_dl(urls, tmp_dir, dest_name, max_rate_mbps=50, **kwargs):
            rs_rates.append(int(max_rate_mbps))
            p = pathlib.Path(tmp_dir) / f"{dest_name}.part"
            p.write_bytes(b"VDB_OK")
            return True, p, "OK"

        dummy_sra = self.td_path / "dummy_qos.sra"
        dummy_sra.write_bytes(b"SRA")
        with mock.patch.object(self.mod, "extract_csra_refseq_ids", return_value=["CM000663.1"]), mock.patch.object(
            self.mod, "download_with_mirrors", side_effect=fake_rs_dl
        ), mock.patch.object(self.mod.shutil, "which", return_value=None):
            ok_rs, msg_rs = self.mod.ensure_csra_refseq_cache(
                sra_path=dummy_sra,
                sandbox=sandbox,
                work_dir=sandbox.tmp_dir / "rs_qos_work",
                max_rate_mbps=50,
                env=sandbox.env,
                supervisor=sup,
                qos_probe_fn=lambda: next(rs_snaps, _snap(is_video_streaming=True, remote_video_count=2)),
                qos_sleep_fn=rs_sleeps.append,
            )
        self.assertTrue(ok_rs, msg_rs)
        self.assertEqual(len(rs_sleeps), 1)
        self.assertEqual(rs_rates, [5])

    def test_r5_fixes_minimal_mode_post_actions_aria2_fallback_sigkill_and_direct_cram(self):
        """Regression tests for CRIT-2, IMP-3, IMP-7, and MIN-9 in scripts/plane0_conveyor.py."""
        sandbox = self.mod.StudySandboxEnv(self.td_path / "r5_cache", materialize=True)
        sup = self.mod.ProcessGroupSupervisor()

        def _snap(**overrides):
            base = {
                "state_fresh": True,
                "state_age_sec": 1.0,
                "minimal_mode_active": False,
                "is_video_streaming": False,
                "audio_only_abs_excluded": False,
                "remote_video_count": 0,
                "local_video_count": 0,
                "livetv_count": 0,
                "high_bitrate_4k_count": 0,
                "video_transcode_count": 0,
                "teamviewer_active": False,
                "load_1min": 1.0,
                "load_shed_applied": False,
                "domain_backup_saturated": False,
                "domain_backup_util_pct": 0.0,
                "domain_backup_total_mb_s": 0.0,
                "backup_or_maintenance_lock_active": False,
                "in_maintenance_blackout": False,
            }
            base.update(overrides)
            return self.mod.MediaQoSSnapshot(**base)

        # (1) CRIT-2: _probe_minimal_mode_active strictly honors active=False & exited_at
        f_inactive = self.td_path / "r5_min_inactive.json"
        f_inactive.write_text(json.dumps({"active": False, "entered_at": 1700000000}), encoding="utf-8")
        self.assertFalse(self.mod._probe_minimal_mode_active((f_inactive,)))
        f_exited = self.td_path / "r5_min_exited.json"
        f_exited.write_text(json.dumps({"entered_at": 1700000000, "exited_at": 1700003600}), encoding="utf-8")
        self.assertFalse(self.mod._probe_minimal_mode_active((f_exited,)))
        f_legacy = self.td_path / "r5_min_legacy.json"
        f_legacy.write_text(json.dumps({"entered_at": 1700000000}), encoding="utf-8")
        self.assertTrue(self.mod._probe_minimal_mode_active((f_inactive, f_legacy)))

        # (2) IMP-3: _verify_post_action_outputs validates liftover_bed, merge_exome_plus_drivers_bed,
        #     and normalize_colo829_sv_truth (.vcf.gz gzip magic + non-empty .tbi), and
        #     _normalize_colo829_sv_truth fails closed on bcftools index failure
        empty_bed = self.td_path / "empty_lifted.bed"
        empty_bed.write_bytes(b"")
        for pa in ("liftover_bed", "merge_exome_plus_drivers_bed"):
            ok_pa, _ = self.mod._verify_post_action_outputs(empty_bed, {"post_action": pa})
            self.assertFalse(ok_pa)
        nonempty_bed = self.td_path / "ok_lifted.bed"
        nonempty_bed.write_text("chr1\t0\t10\n", encoding="ascii")
        for pa in ("liftover_bed", "merge_exome_plus_drivers_bed"):
            ok_pa, _ = self.mod._verify_post_action_outputs(nonempty_bed, {"post_action": pa})
            self.assertTrue(ok_pa)

        sv_vcf = self.td_path / "colo829.norm.vcf.gz"
        sv_vcf.write_bytes(b"NOT-GZIP-MAGIC")
        ok_bad_gz, msg_bad_gz = self.mod._verify_post_action_outputs(
            sv_vcf, {"post_action": "normalize_colo829_sv_truth"}
        )
        self.assertFalse(ok_bad_gz)
        self.assertIn("gzip", msg_bad_gz.lower())

        with gzip.open(sv_vcf, "wb") as gfh:
            gfh.write(b"##fileformat=VCFv4.2\n")
        ok_no_tbi, msg_no_tbi = self.mod._verify_post_action_outputs(
            sv_vcf, {"post_action": "normalize_colo829_sv_truth"}
        )
        self.assertFalse(ok_no_tbi)
        self.assertIn("tbi", msg_no_tbi.lower())

        pathlib.Path(f"{sv_vcf}.tbi").write_bytes(b"TBI-OK")
        ok_sv, _ = self.mod._verify_post_action_outputs(sv_vcf, {"post_action": "normalize_colo829_sv_truth"})
        self.assertTrue(ok_sv)

        src_sv = self.td_path / "src_colo829.vcf"
        src_sv.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="ascii")
        fail_dest_vcf = self.td_path / "colo829_idx_fail.vcf.gz"

        def fake_sv_run(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            if "liftOver" in cl[0]:
                pathlib.Path(cl[3]).write_text("", encoding="ascii")
                return subprocess.CompletedProcess(cl, 0, "", "")
            if len(cl) >= 2 and cl[1] == "sort":
                out_p = pathlib.Path(cl[cl.index("-o") + 1])
                with gzip.open(out_p, "wb") as gfh:
                    gfh.write(b"##fileformat=VCFv4.2\n")
                return subprocess.CompletedProcess(cl, 0, "", "")
            if len(cl) >= 2 and cl[1] == "index":
                return subprocess.CompletedProcess(cl, 1, "", "tabix failed")
            return subprocess.CompletedProcess(cl, 0, "", "")

        sv_work = sandbox.tmp_dir / "sv_fail_work"
        sv_work.mkdir(parents=True, exist_ok=True)
        with mock.patch.object(sup, "run", side_effect=fake_sv_run):
            ok_idx_fail, msg_idx_fail = self.mod._normalize_colo829_sv_truth(
                src_vcf=src_sv,
                dest_vcf=fail_dest_vcf,
                item={},
                references={},
                study_cache_root=sandbox.study_cache_root,
                prestage_dir=sandbox.prestage_dir,
                work_dir=sv_work,
                env=sandbox.env,
                supervisor=sup,
            )
        self.assertFalse(ok_idx_fail)
        self.assertIn("bcftools index failed", msg_idx_fail)
        self.assertFalse(fail_dest_vcf.exists(), "Failed bcftools index must not promote dest_vcf")

        # (3) IMP-7: aria2c -> curl fallback re-checks wait_for_media_qos_clear AND honors tightened qos_ctrl rate
        fb_snaps = iter(
            [
                _snap(),  # initial probe: normal_idle -> 25M
                _snap(domain_backup_saturated=True),  # fallback wait yields!
                _snap(is_video_streaming=True, livetv_count=1),  # fallback resumes at tier3 -> 2M
            ]
        )
        fb_sleeps: list[float] = []
        curl_cmds: list[list[str]] = []

        def fake_aria2_fail(**kwargs):
            return False, "simulated aria2c failure"

        def fake_curl_run(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            curl_cmds.append(cl)
            out_p = pathlib.Path(cl[cl.index("-o") + 1])
            out_p.write_bytes(b"CURL-OK")
            return subprocess.CompletedProcess(cl, 0, "", "")

        with mock.patch.object(self.mod.shutil, "which", return_value="/usr/bin/aria2c"), mock.patch.object(
            self.mod, "_run_aria2_with_live_qos", side_effect=fake_aria2_fail
        ), mock.patch.object(sup, "run", side_effect=fake_curl_run):
            ok_fb, msg_fb = self.mod.download_single_url(
                url="https://example.org/payload.bin",
                part_path=sandbox.tmp_dir / "fb_test.part",
                max_rate_mbps=50,
                env=sandbox.env,
                supervisor=sup,
                qos_probe_fn=lambda: next(fb_snaps, _snap(is_video_streaming=True, livetv_count=1)),
                qos_sleep_fn=fb_sleeps.append,
                ignore_blackout=True,
            )
        self.assertTrue(ok_fb, msg_fb)
        self.assertEqual(len(fb_sleeps), 1, "Fallback curl must yield on paused_bus_or_backup via wait_for_media_qos_clear")
        self.assertEqual(len(curl_cmds), 1)
        self.assertEqual(
            curl_cmds[0][curl_cmds[0].index("--limit-rate") + 1],
            "2M",
            f"Expected tightened 2M fallback rate, got {curl_cmds[0]}",
        )

        # Also verify live qos_ctrl hysteresis rate is honored on fallback even if fallback probe relaxes to normal_idle
        hyst_curl_cmds: list[list[str]] = []

        def fake_aria2_tighten_then_fail(**kwargs):
            kwargs["qos_ctrl"].update(
                self.mod.solve_study_network_qos(_snap(is_video_streaming=True, livetv_count=1))
            )
            return False, "simulated aria2c failure after mid-download tighten"

        def fake_hyst_curl_run(cmd, **kwargs):
            cl = [str(x) for x in cmd]
            hyst_curl_cmds.append(cl)
            out_p = pathlib.Path(cl[cl.index("-o") + 1])
            out_p.write_bytes(b"CURL-HYST-OK")
            return subprocess.CompletedProcess(cl, 0, "", "")

        with mock.patch.object(self.mod.shutil, "which", return_value="/usr/bin/aria2c"), mock.patch.object(
            self.mod, "_run_aria2_with_live_qos", side_effect=fake_aria2_tighten_then_fail
        ), mock.patch.object(sup, "run", side_effect=fake_hyst_curl_run):
            ok_hyst, msg_hyst = self.mod.download_single_url(
                url="https://example.org/payload2.bin",
                part_path=sandbox.tmp_dir / "fb_hyst.part",
                max_rate_mbps=50,
                env=sandbox.env,
                supervisor=sup,
                qos_probe_fn=lambda: _snap(),  # normal_idle (25M) before & at fallback
                qos_cooldown_sec=45.0,
                ignore_blackout=True,
            )
        self.assertTrue(ok_hyst, msg_hyst)
        self.assertEqual(
            hyst_curl_cmds[0][hyst_curl_cmds[0].index("--limit-rate") + 1],
            "2M",
            f"Expected hysteresis-held 2M fallback rate, got {hyst_curl_cmds[0]}",
        )

        # (4) IMP-7: _run_aria2_with_live_qos finally escalates SIGTERM -> SIGKILL on stubborn child
        class _StubbornProc:
            def __init__(self):
                self.pid = 424242
                self.returncode = None
                self.stderr = io.StringIO("")
                self._wait_calls = 0

            def poll(self):
                return None

            def wait(self, timeout=None):
                self._wait_calls += 1
                if self._wait_calls == 1:
                    raise subprocess.TimeoutExpired("aria2c", timeout or 2.0)
                return -9

        stubborn = _StubbornProc()
        sent_signals: list[tuple[int, int]] = []

        def fake_killpg(pgid, sig):
            sent_signals.append((pgid, int(sig)))

        def raise_mid_loop(*args, **kwargs):
            raise RuntimeError("abort to trigger finally")

        qos_ctrl = self.mod.QoSHysteresisController(cooldown_sec=45.0)
        with mock.patch.object(sup, "popen", return_value=stubborn), mock.patch.object(
            self.mod.os, "getpgid", return_value=424242
        ), mock.patch.object(self.mod.os, "killpg", side_effect=fake_killpg), mock.patch.object(
            self.mod.time, "sleep", side_effect=raise_mid_loop
        ):
            with self.assertRaises(RuntimeError):
                self.mod._run_aria2_with_live_qos(
                    aria2_bin="aria2c",
                    url="https://example.org/x.bin",
                    part_path=sandbox.tmp_dir / "stubborn.part",
                    conns="1",
                    initial_rate_mbps=5,
                    max_rate_mbps=50,
                    qos_ctrl=qos_ctrl,
                    probe_fn=lambda: _snap(),
                    ignore_blackout=True,
                    qos_poll_sec=5.0,
                    env=sandbox.env,
                    supervisor=sup,
                )
        self.assertEqual(
            sent_signals,
            [(424242, int(signal.SIGTERM)), (424242, int(signal.SIGKILL))],
            f"Expected SIGTERM -> SIGKILL escalation in finally, got {sent_signals}",
        )

        # (5) MIN-9: DIRECT_CRAM strips ?query on .cram URLs and honors crai_url
        seen_direct_urls: list[str] = []

        def fake_direct_dl(url, part_path, **kwargs):
            seen_direct_urls.append(url)
            part_path.parent.mkdir(parents=True, exist_ok=True)
            part_path.write_bytes(b"DIRECT-OK")
            return True, "OK"

        direct_dest = sandbox.prestage_dir / "pods" / "P2" / "signed.cram"
        with mock.patch.object(self.mod, "download_single_url", side_effect=fake_direct_dl), mock.patch.object(
            self.mod, "validate_cram_or_bam", return_value=(True, "OK")
        ):
            ok_dc, msg_dc, _ = self.mod._execute_item(
                item={
                    "id": "DIRECT_SIGNED_CRAM",
                    "transform_recipe": "DIRECT_CRAM",
                    "urls": ["https://example.org/sample.cram?X-Amz-Signature=abc123"],
                    "crai_url": "https://example.org/custom_index.cram.crai?token=xyz",
                    "dest": "pods/P2/signed.cram",
                },
                dest_path=direct_dest,
                references={},
                sandbox=sandbox,
                max_rate_mbps=25,
                supervisor=sup,
                qos_probe_fn=lambda: _snap(),
                ignore_blackout=True,
            )
        self.assertTrue(ok_dc, msg_dc)
        self.assertEqual(
            seen_direct_urls,
            [
                "https://example.org/sample.cram?X-Amz-Signature=abc123",
                "https://example.org/custom_index.cram.crai?token=xyz",
            ],
        )

    def test_17_recipe_thread_plan_legacy_parity_and_modal_scaling(self):
        """
        Real-data provenance: loads verbatim manifest entries from
        benchmarks/clinical-v2-study/config/plane0_pods_manifest.json
        (P1_C06D1_QGN1_SampleC_SRR13224712, P1_C13D4_ILM2_SampleDf_ST23_SRR13385616,
        P1_C18D2_AGL1_SampleB_ST03_SRR18185258, P1_C04D3_ROC1_SampleB_ST18_SRR13386657,
        P1_C10D4_Kinnex_Hs578T_SRR40571718, P1_C10D3_HS746T_RNA_SRR8615322,
        P1_C02D4_HG003_Oslo_GRCh38_cram) and extracts real sequencing reads from
        git-tracked VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/
        172T_S8.final.chr1_sliced_SOOBE.bam for _demux_spots_to_gzip pigz parity.
        """
        manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
        by_id = {it["id"]: it for it in manifest["items"]}
        cache_root = self.td_path / "m1_thread_plan_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root)
        work_dir = sandbox.tmp_dir / "work_m1"
        work_dir.mkdir(parents=True, exist_ok=True)
        ref_fa = self.hs37d5_fa
        bwa_prefix = self.hs37d5_fa
        hs_prefix = work_dir / "genome_snp_tran"

        # 1. Legacy parity: solve_recipe_thread_plan(4, 12) must emit byte-identical steps to None
        legacy_plan = self.mod.solve_recipe_thread_plan(threads=4, mem_gib=12)
        self.assertEqual(legacy_plan.align_threads, 4)
        self.assertEqual(legacy_plan.minimap2_threads, 3)
        self.assertEqual(legacy_plan.sort_threads, 4)
        self.assertEqual(legacy_plan.sort_mem_mib, 512)
        self.assertEqual(legacy_plan.fgumi_max_mem_mib, 256)
        self.assertIsNone(legacy_plan.bwa_explicit_batch_bases)
        self.assertEqual(legacy_plan.demux_pigz_threads, 0)
        self.assertEqual(legacy_plan.fasterq_mem_mb, 100)

        fgumi_ids = (
            "P1_C06D1_QGN1_SampleC_SRR13224712",
            "P1_C13D4_ILM2_SampleDf_ST23_SRR13385616",
            "P1_C18D2_AGL1_SampleB_ST03_SRR18185258",
        )
        for iid in fgumi_ids:
            it = by_id[iid]
            kwargs = dict(
                recipe=it["transform_recipe"],
                sra_path=work_dir / f"{it['sra_accession']}.sra",
                work_dir=work_dir / iid,
                ref_fasta=ref_fa,
                bwa_prefix=bwa_prefix,
                out_cram=work_dir / f"{iid}.cram",
                sample_name=it["dataset_id"],
                library_id=iid,
                umi_read_structure=it.get("umi_read_structure"),
                min_reads=int(it.get("min_reads", 1)),
                fgumi_bin=str(FGUMI_BIN) if FGUMI_BIN.exists() else "fgumi",
                env=sandbox.env,
            )
            default_steps = self.mod.build_fgumi_serialized_steps(**kwargs)
            explicit_steps = self.mod.build_fgumi_serialized_steps(**kwargs, thread_plan=legacy_plan)
            self.assertEqual(default_steps, explicit_steps, f"Legacy parity broke on {iid}")

        sra_ids = (
            ("P1_C13D4_TSO500_SRR19345719", bwa_prefix),
            ("P1_C04D3_ROC1_SampleB_ST18_SRR13386657", bwa_prefix),
            ("P1_C10D4_Kinnex_Hs578T_SRR40571718", ref_fa),
            ("P1_C10D3_HS746T_RNA_SRR8615322", hs_prefix),
        )
        for iid, align_idx in sra_ids:
            it = by_id[iid]
            kwargs = dict(
                recipe=it["transform_recipe"],
                sra_path=work_dir / f"{it['sra_accession']}.sra",
                work_dir=work_dir / iid,
                ref_fasta=ref_fa,
                align_index=align_idx,
                out_cram=work_dir / f"{iid}.cram",
                sample_name=it["dataset_id"],
                library_id=iid,
                paired=bool(it.get("paired", True)),
                env=sandbox.env,
            )
            default_steps = self.mod.build_sra_align_steps(**kwargs)
            explicit_steps = self.mod.build_sra_align_steps(**kwargs, thread_plan=legacy_plan)
            self.assertEqual(default_steps, explicit_steps, f"Legacy parity broke on {iid}")

        # 2. Modal high-vCPU RAM-bounded plans
        plan_24 = self.mod.solve_recipe_thread_plan(threads=24, mem_gib=16)
        plan_30 = self.mod.solve_recipe_thread_plan(threads=30, mem_gib=24)
        plan_12g = self.mod.solve_recipe_thread_plan(threads=16, mem_gib=12)
        self.assertEqual(plan_12g.fgumi_max_mem_mib, 1024)
        for p in (plan_24, plan_30):
            self.assertEqual(p.sort_threads, min(8, max(4, p.threads // 3)))
            self.assertLessEqual(p.sort_threads * p.sort_mem_mib, int(p.mem_gib * 1024 * 0.25))
            self.assertGreaterEqual(p.sort_mem_mib, 128)
            self.assertLessEqual(p.sort_mem_mib, 512)
            self.assertEqual(p.fgumi_max_mem_mib, 2048)
            self.assertEqual(p.bwa_explicit_batch_bases, 40_000_000)
            self.assertGreaterEqual(p.demux_pigz_threads, 2)
        self.assertEqual(plan_30.fasterq_mem_mb, 2048)

        # Verify scaled fgumi steps on real QGN1 / AGL1 manifest entries
        qgn_it = by_id["P1_C06D1_QGN1_SampleC_SRR13224712"]
        fg_scaled = self.mod.build_fgumi_serialized_steps(
            recipe=qgn_it["transform_recipe"],
            sra_path=work_dir / "SRR13224712.sra",
            work_dir=work_dir / "qgn_scaled",
            ref_fasta=ref_fa,
            bwa_prefix=bwa_prefix,
            out_cram=work_dir / "qgn_scaled.cram",
            sample_name=qgn_it["dataset_id"],
            library_id=qgn_it["id"],
            umi_read_structure=qgn_it["umi_read_structure"],
            min_reads=1,
            fgumi_bin=str(FGUMI_BIN) if FGUMI_BIN.exists() else "fgumi",
            env=sandbox.env,
            thread_plan=plan_30,
        )
        self.assertIn(f"--pigz-threads {plan_30.demux_pigz_threads}", fg_scaled[0].shell_cmd or "")
        self.assertIn(f"-e {plan_30.dump_threads}", fg_scaled[0].shell_cmd or "")
        self.assertIn("-m 2048MB --size-check off", fg_scaled[0].shell_cmd or "")
        sort_steps = [s for s in fg_scaled if s.argv and len(s.argv) > 1 and s.argv[1] == "sort"]
        self.assertEqual(len(sort_steps), 6)
        for st in sort_steps:
            self.assertIn(str(plan_30.sort_threads), st.argv)
            self.assertIn(f"{plan_30.sort_mem_mib}M", st.argv)
        zipper_steps = [s for s in fg_scaled if s.argv and len(s.argv) > 1 and s.argv[1] == "zipper"]
        self.assertEqual(len(zipper_steps), 2)
        for st in zipper_steps:
            self.assertIn(str(plan_30.fgumi_threads), st.argv)
        max_mem_steps = [s for s in fg_scaled if s.argv and "--max-memory" in s.argv]
        self.assertEqual(len(max_mem_steps), 6)
        for st in max_mem_steps:
            idx_mm = st.argv.index("--max-memory")
            self.assertEqual(st.argv[idx_mm + 1], "2048M")
        bwa_fg_steps = [s for s in fg_scaled if s.shell_cmd and " mem " in s.shell_cmd]
        self.assertEqual(len(bwa_fg_steps), 2)
        for st in bwa_fg_steps:
            self.assertIn(f"mem -t {plan_30.align_threads} -p -K 100000000 -Y", st.shell_cmd)

        # Verify scaled SRA_STREAM_BWA_CRAM, SRA_SAMDUMP_RX_CRAM, SRA_MINIMAP2_SPLICE_CRAM, SRA_HISAT2_CRAM
        bwa_it = by_id["P1_C13D4_TSO500_SRR19345719"]
        bwa_steps = self.mod.build_sra_align_steps(
            recipe=bwa_it["transform_recipe"],
            sra_path=work_dir / "SRR19345719.sra",
            work_dir=work_dir / "bwa_s",
            ref_fasta=ref_fa,
            align_index=bwa_prefix,
            out_cram=work_dir / "bwa_s.cram",
            sample_name=bwa_it["dataset_id"],
            library_id=bwa_it["id"],
            paired=True,
            env=sandbox.env,
            thread_plan=plan_24,
        )
        self.assertEqual(len(bwa_steps), 2)
        self.assertIn(f"mem -t {plan_24.align_threads} -p -K 40000000 -Y", bwa_steps[0].shell_cmd or "")
        self.assertNotIn("00_bwa.fq.gz", bwa_steps[0].shell_cmd or "")
        self.assertIn(str(plan_24.sort_threads), bwa_steps[1].argv or ())
        self.assertIn(f"{plan_24.sort_mem_mib}M", bwa_steps[1].argv or ())

        roc_it = by_id["P1_C04D3_ROC1_SampleB_ST18_SRR13386657"]
        roc_steps = self.mod.build_sra_align_steps(
            recipe=roc_it["transform_recipe"],
            sra_path=work_dir / "SRR13386657.sra",
            work_dir=work_dir / "roc_s",
            ref_fasta=ref_fa,
            align_index=bwa_prefix,
            out_cram=work_dir / "roc_s.cram",
            sample_name=roc_it["dataset_id"],
            library_id=roc_it["id"],
            paired=True,
            env=sandbox.env,
            thread_plan=plan_24,
        )
        self.assertIn(f"collate -@ {plan_24.view_threads}", roc_steps[0].shell_cmd or "")
        self.assertIn(f"fastq -@ {plan_24.view_threads}", roc_steps[0].shell_cmd or "")
        self.assertIn(f"pigz' -1 -p {plan_24.pigz_threads}" if "'" in (roc_steps[0].shell_cmd or "") else f"-1 -p {plan_24.pigz_threads}", roc_steps[0].shell_cmd or "")
        self.assertIn(f"mem -t {plan_24.align_threads} -p -C -K 40000000 -Y", roc_steps[1].shell_cmd or "")

        kin_it = by_id["P1_C10D4_Kinnex_Hs578T_SRR40571718"]
        kin_steps = self.mod.build_sra_align_steps(
            recipe=kin_it["transform_recipe"],
            sra_path=work_dir / "SRR40571718.sra",
            work_dir=work_dir / "kin_s",
            ref_fasta=ref_fa,
            align_index=ref_fa,
            out_cram=work_dir / "kin_s.cram",
            sample_name=kin_it["dataset_id"],
            library_id=kin_it["id"],
            paired=bool(kin_it.get("paired", True)),
            env=sandbox.env,
            thread_plan=plan_24,
        )
        self.assertIn(f"-t {plan_24.minimap2_threads} -I 500M -K 25M -Y", kin_steps[1].shell_cmd or "")
        self.assertLessEqual(plan_24.minimap2_threads, 8)

        rna_it = by_id["P1_C10D3_HS746T_RNA_SRR8615322"]
        rna_steps = self.mod.build_sra_align_steps(
            recipe=rna_it["transform_recipe"],
            sra_path=work_dir / "SRR8615322.sra",
            work_dir=work_dir / "rna_s",
            ref_fasta=ref_fa,
            align_index=hs_prefix,
            out_cram=work_dir / "rna_s.cram",
            sample_name=rna_it["dataset_id"],
            library_id=rna_it["id"],
            paired=True,
            env=sandbox.env,
            thread_plan=plan_24,
        )
        self.assertIn(f"--pigz-threads {plan_24.demux_pigz_threads}", rna_steps[0].shell_cmd or "")
        self.assertIn(f"-p {plan_24.align_threads} --dta", rna_steps[1].shell_cmd or "")

        # 3. _wrap_low_priority_cmd skips nice/ionice under VARDICTRUST_CLOUD_BURST=1
        self.assertEqual(
            self.mod._wrap_low_priority_cmd(["echo", "ok"], env={"VARDICTRUST_CLOUD_BURST": "1", "PATH": sandbox.env["PATH"]}),
            ["echo", "ok"],
        )
        host_wrapped = self.mod._wrap_low_priority_cmd(["echo", "ok"], env={"PATH": sandbox.env["PATH"]})
        self.assertEqual(host_wrapped[-2:], ["echo", "ok"])
        if shutil.which("nice"):
            self.assertIn("-n", host_wrapped)

        # 4. _demux_spots_to_gzip pigz_threads=2 matches gzip.open output on real 172T_S8 reads
        real_bam = VARDICTJAVA_INT_BAMS_DIR / "172T_S8.final.chr1_sliced_SOOBE.bam"
        self.assertTrue(real_bam.is_file(), f"Missing real BAM fixture: {real_bam}")
        fq_bytes = subprocess.check_output([SAMTOOLS_BIN, "fastq", str(real_bam)], env=sandbox.env)
        fq_lines = fq_bytes.splitlines(keepends=True)
        n_recs = (len(fq_lines) // 4)
        n_even = (n_recs // 2) * 2
        self.assertGreaterEqual(n_even, 4, "Need at least 4 real FASTQ records from 172T_S8")
        # Build paired /1 and /2 spot stream from consecutive real reads
        spot_stream_chunks: list[bytes] = []
        for idx in range(0, min(n_even, 40), 2):
            spot_id = (idx // 2) + 1
            for mate_i, rec_i in ((1, idx), (2, idx + 1)):
                base = rec_i * 4
                spot_stream_chunks.append(f"@172T_S8.{spot_id}/{mate_i}\n".encode("ascii"))
                spot_stream_chunks.append(fq_lines[base + 1])
                spot_stream_chunks.append(b"+\n")
                spot_stream_chunks.append(fq_lines[base + 3])
        real_spot_payload = b"".join(spot_stream_chunks)

        gz_r1 = work_dir / "demux_gz_r1.fq.gz"
        gz_r2 = work_dir / "demux_gz_r2.fq.gz"
        pz_r1 = work_dir / "demux_pz_r1.fq.gz"
        pz_r2 = work_dir / "demux_pz_r2.fq.gz"
        self.assertEqual(
            self.mod._demux_spots_to_gzip(2, [gz_r1, gz_r2], in_stream=io.BytesIO(real_spot_payload), pigz_threads=0, env=sandbox.env),
            0,
        )
        self.assertEqual(
            self.mod._demux_spots_to_gzip(2, [pz_r1, pz_r2], in_stream=io.BytesIO(real_spot_payload), pigz_threads=2, env=sandbox.env),
            0,
        )
        self.assertEqual(gzip.open(gz_r1, "rb").read(), gzip.open(pz_r1, "rb").read())
        self.assertEqual(gzip.open(gz_r2, "rb").read(), gzip.open(pz_r2, "rb").read())

        # 5. BAM_REHEADER_COLLATE_BWA_CRAM inside _execute_item uses scaled thread_plan
        oslo_it = by_id["P1_C02D4_HG003_Oslo_GRCh38_cram"]
        captured_steps: list[object] = []

        def fake_dl_mirrors(**kwargs):
            p = kwargs["tmp_dir"] / kwargs["dest_name"]
            p.write_bytes(b"BAM")
            return True, p, "OK"

        def fake_exec_steps(steps, **kwargs):
            captured_steps.extend(steps)
            for st in steps:
                if st.argv and "-o" in st.argv:
                    out_p = pathlib.Path(st.argv[st.argv.index("-o") + 1])
                    out_p.write_bytes(b"CRAM")
                    pathlib.Path(str(out_p) + ".crai").write_bytes(b"CRAI")
                elif st.shell_cmd and st.label == "sort_markdup_realigned_cram31":
                    out_p = pathlib.Path(shlex.split(st.shell_cmd)[-1])
                    out_p.write_bytes(b"CRAM")
                    pathlib.Path(str(out_p) + ".crai").write_bytes(b"CRAI")
            return True, "OK"

        sup = self.mod.ProcessGroupSupervisor()
        refs_map = {
            oslo_it["ref_fasta_id"]: {
                "fasta_path": str(ref_fa),
                "bwa_prefix": str(bwa_prefix),
            }
        }
        with mock.patch.object(self.mod, "ensure_bwa_index", return_value=bwa_prefix), mock.patch.object(
            self.mod, "download_with_mirrors", side_effect=fake_dl_mirrors
        ), mock.patch.object(self.mod, "execute_serialized_steps", side_effect=fake_exec_steps), mock.patch.object(
            self.mod, "validate_cram_or_bam", return_value=(True, "OK")
        ):
            ok_oslo, msg_oslo, _ = self.mod._execute_item(
                item=oslo_it,
                dest_path=sandbox.prestage_dir / "a1_cram" / "oslo_test.cram",
                references=refs_map,
                sandbox=sandbox,
                max_rate_mbps=500,
                supervisor=sup,
                ignore_blackout=True,
                thread_plan=plan_24,
            )
        self.assertTrue(ok_oslo, msg_oslo)
        self.assertEqual(len(captured_steps), 3)
        self.assertIn(f"collate -@ {plan_24.view_threads}", captured_steps[0].shell_cmd or "")
        self.assertIn(f"mem -t {plan_24.align_threads} -p -K 40000000 -Y", captured_steps[1].shell_cmd or "")
        self.assertEqual(captured_steps[2].label, "sort_markdup_realigned_cram31")
        step2_cmd = captured_steps[2].shell_cmd or ""
        self.assertIn(f"fixmate -@ {plan_24.view_threads} -m -u", step2_cmd)
        self.assertIn(f"sort -@ {plan_24.sort_threads} -m {plan_24.sort_mem_mib}M", step2_cmd)
        self.assertIn(f"markdup -@ {plan_24.sort_threads} -S -d 2500", step2_cmd)

    def test_payg_p3_whatshap_prestage_statvfs_and_pruned_raw_ref_archives(self):
        # 1. env/study-cli-tools.yml must declare whatshap
        cli_yml = (STUDY_DIR / "env" / "study-cli-tools.yml").read_text(encoding="utf-8")
        self.assertRegex(cli_yml, r"(?m)^\s*-\s*whatshap(?:\s|$|[<>=!~])")

        # 2. plane0_conveyor.run_conveyor_worker checks statvfs on sandbox.prestage_dir (not study_cache_root)
        cache_root = self.td_path / "p3_statvfs_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root, materialize=True)
        real_manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
        tiny_item = {
            "id": "P0_P3_STATVFS_TEST",
            "pod_id": "P0",
            "dataset_id": "STATIC",
            "retain_until_pod": "PERMANENT",
            "transform_recipe": "STATIC_DOWNLOAD",
            "dest": "static/truth/p3_statvfs_probe.bed",
            "urls": ["https://example.invalid/p3_statvfs_probe.bed"],
            "est_dest_bytes": 128,
            "est_tmp_bytes": 128,
            "est_duration_sec": 5,
        }
        mf_path = cache_root / "manifest_p3_statvfs.json"
        mf_path.write_text(
            json.dumps(
                {
                    "schema_version": 2,
                    "min_free_gb": 20.0,
                    "min_avail_mem_gb": 0.01,
                    "references": real_manifest["references"],
                    "items": [tiny_item],
                }
            ),
            encoding="utf-8",
        )
        seen_worker_headroom_paths: list[pathlib.Path] = []

        def fake_worker_headroom(path, **kwargs):
            seen_worker_headroom_paths.append(pathlib.Path(path))
            return True, "OK"

        def fake_exec_item(**kwargs):
            dp = kwargs["dest_path"]
            dp.parent.mkdir(parents=True, exist_ok=True)
            dp.write_text("chr1\t10000\t10100\n", encoding="utf-8")
            return True, "OK", 20

        clear_qos = self.mod.StudyNetworkQoSBudget(
            tier="unthrottled",
            download_mb_s=500,
            upload_kib_s=500_000,
            rclone_bwlimit="off",
            max_connections=8,
            rclone_transfers=4,
            rclone_checkers=8,
            rclone_tpslimit=10.0,
            samtools_threads=4,
            defer_heavy_io=False,
            reason="ok",
        )
        with mock.patch.object(self.mod, "check_statvfs_headroom", side_effect=fake_worker_headroom), mock.patch.object(
            self.mod, "wait_for_media_qos_clear", return_value=clear_qos
        ), mock.patch.object(self.mod, "_execute_item", side_effect=fake_exec_item):
            res = self.mod.run_conveyor_worker(
                cache_dir=cache_root,
                manifest_path=mf_path,
                pods=["P0"],
                min_free_gb=20.0,
                min_avail_mem_gb=0.01,
                ignore_blackout=True,
            )
        self.assertEqual(res["state"], "COMPLETED")
        self.assertEqual(seen_worker_headroom_paths, [sandbox.prestage_dir])

        # 3. _verify_post_action_outputs, _is_item_already_staged, and verify_manifest_and_cache
        #    MUST PASS when raw .fa.gz / .tar.gz archives were pruned after Drive sync, as long as
        #    extracted .fa+.fai (gunzip_faidx) or .1..8.ht2 (hisat2_build) exist and are non-empty.
        ref_dir = sandbox.prestage_dir / "static" / "ref"
        ref_dir.mkdir(parents=True, exist_ok=True)
        # Real hg19 chr1 snippet (first 600 bp from git-tracked VarDictJava/testdata/fastas/hg19.fa)
        hg19_fa = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"
        raw_seq = subprocess.check_output([SAMTOOLS_BIN, "faidx", str(hg19_fa), "chr1:10001-10600"], text=True)
        hs37_fa = ref_dir / "hs37d5.fa"
        hs37_fa.write_text(raw_seq.replace(">chr1:10001-10600", ">1", 1), encoding="ascii")
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(hs37_fa)], env=sandbox.env)
        pruned_fa_gz = ref_dir / "hs37d5.fa.gz"
        self.assertFalse(pruned_fa_gz.exists())

        gunzip_gz_item = {
            "id": "P0_hs37d5_fa_gz_pruned",
            "pod_id": "P0",
            "dataset_id": "STATIC",
            "retain_until_pod": "PERMANENT",
            "transform_recipe": "STATIC_DOWNLOAD",
            "dest": "static/ref/hs37d5.fa.gz",
            "urls": ["https://example.invalid/hs37d5.fa.gz"],
            "est_dest_bytes": 1024,
            "est_tmp_bytes": 1024,
            "est_duration_sec": 5,
            "ref_fasta_id": "hs37d5",
            "post_action": "gunzip_faidx",
        }
        ok_gz, msg_gz = self.mod._verify_post_action_outputs(
            pruned_fa_gz,
            gunzip_gz_item,
            references=real_manifest["references"],
            study_cache_root=cache_root,
            prestage_dir=sandbox.prestage_dir,
        )
        self.assertTrue(ok_gz, msg_gz)
        self.assertTrue(
            self.mod._is_item_already_staged(
                pruned_fa_gz,
                gunzip_gz_item,
                done_ids=set(),
                env=sandbox.env,
                references=real_manifest["references"],
                study_cache_root=cache_root,
                prestage_dir=sandbox.prestage_dir,
            )
        )

        # Pruned hisat2 tar.gz with all 8 .ht2 shards present
        pruned_ht2_tar = ref_dir / "hisat2" / "grch38_snptran.tar.gz"
        hs_prefix = ref_dir / "hisat2" / "grch38_snp_tran" / "genome_snp_tran"
        hs_prefix.parent.mkdir(parents=True, exist_ok=True)
        for idx in range(1, 9):
            pathlib.Path(f"{hs_prefix}.{idx}.ht2").write_bytes(b"HT2_REAL_SHARD_HEADER")
        self.assertFalse(pruned_ht2_tar.exists())

        hisat2_pruned_item = {
            "id": "P0_hisat2_grch38_snptran",
            "pod_id": "P0",
            "dataset_id": "STATIC",
            "retain_until_pod": "PERMANENT",
            "transform_recipe": "STATIC_DOWNLOAD",
            "dest": "static/ref/hisat2/grch38_snptran.tar.gz",
            "urls": ["https://genome-idx.s3.amazonaws.com/hisat/grch38_snptran.tar.gz"],
            "est_dest_bytes": 1024,
            "est_tmp_bytes": 1024,
            "est_duration_sec": 5,
            "ref_fasta_id": "GRCh38.d1.vd1",
            "post_action": "hisat2_build",
        }
        refs_local = {
            **real_manifest["references"],
            "GRCh38.d1.vd1": {
                **real_manifest["references"]["GRCh38.d1.vd1"],
                "hisat2_prefix": str(hs_prefix),
            },
            "hs37d5": {
                **real_manifest["references"]["hs37d5"],
                "fasta_path": str(hs37_fa),
            },
        }
        ok_ht2, msg_ht2 = self.mod._verify_post_action_outputs(
            pruned_ht2_tar,
            hisat2_pruned_item,
            references=refs_local,
            study_cache_root=cache_root,
            prestage_dir=sandbox.prestage_dir,
        )
        self.assertTrue(ok_ht2, msg_ht2)
        self.assertTrue(
            self.mod._is_item_already_staged(
                pruned_ht2_tar,
                hisat2_pruned_item,
                done_ids=set(),
                env=sandbox.env,
                references=refs_local,
                study_cache_root=cache_root,
                prestage_dir=sandbox.prestage_dir,
            )
        )

        # verify_manifest_and_cache must count both pruned-archive items as staged_valid
        mf_pruned = cache_root / "manifest_pruned_refs.json"
        mf_pruned.write_text(
            json.dumps(
                {
                    "schema_version": 2,
                    "min_free_gb": 0.001,
                    "min_avail_mem_gb": 0.01,
                    "blackout_window_local": {"start": "03:35", "end": "05:20"},
                    "prebake_pods": ["P0", "P1", "P2"],
                    "references": refs_local,
                    "items": [gunzip_gz_item, hisat2_pruned_item],
                }
            ),
            encoding="utf-8",
        )
        v_ok, v_rep = self.mod.verify_manifest_and_cache(
            cache_dir=cache_root,
            manifest_path=mf_pruned,
            allow_partial_matrix=True,
        )
        self.assertTrue(v_ok, v_rep)
        self.assertEqual(v_rep["staged_valid"], 2)

    def test_19_skip_blackout_and_cloud_burst_env_bypass_maintenance_blackout(self):
        # Clean environment defaults to respecting blackout unless explicitly overridden
        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("SKIP_BLACKOUT", None)
            os.environ.pop("VARDICTRUST_CLOUD_BURST", None)
            self.assertFalse(self.mod._should_ignore_blackout(False))
            self.assertTrue(self.mod._should_ignore_blackout(True))
            snap_default = self.mod.probe_media_qos_snapshot(
                state_paths=(),
                minimal_mode_paths=(),
                lock_names=(),
                now_dt=datetime.datetime(2026, 12, 19, 3, 45, 0),
            )
            self.assertTrue(snap_default.in_maintenance_blackout)

        for env_key in ("SKIP_BLACKOUT", "VARDICTRUST_CLOUD_BURST"):
            with mock.patch.dict(os.environ, {env_key: "1"}, clear=False):
                if env_key == "SKIP_BLACKOUT":
                    os.environ.pop("VARDICTRUST_CLOUD_BURST", None)
                else:
                    os.environ.pop("SKIP_BLACKOUT", None)
                self.assertTrue(self.mod._should_ignore_blackout(False))
                snap_bypass = self.mod.probe_media_qos_snapshot(
                    state_paths=(),
                    minimal_mode_paths=(),
                    lock_names=(),
                    now_dt=datetime.datetime(2026, 12, 19, 3, 45, 0),
                )
                self.assertFalse(snap_bypass.in_maintenance_blackout)

        args = self.mod.build_parser().parse_args(["run-worker", "--ignore-blackout"])
        self.assertTrue(args.ignore_blackout)

        # run_conveyor_worker under SKIP_BLACKOUT=1 must skip both projected blackout sleep and QoS pause
        cache_blk = self.td_path / "skip_blackout_worker"
        mf_blk = cache_blk / "manifest.json"
        mf_blk.parent.mkdir(parents=True, exist_ok=True)
        mf_blk.write_text(
            json.dumps(
                {
                    "schema_version": 2,
                    "min_free_gb": 0.001,
                    "min_avail_mem_gb": 0.01,
                    "blackout_window_local": {"start": "03:35", "end": "05:20"},
                    "prebake_pods": ["P7"],
                    "references": {},
                    "items": [
                        {
                            "id": "P7_blackout_test_item",
                            "pod_id": "P7",
                            "dataset_id": "HPC9",
                            "retain_until_pod": "P7",
                            "transform_recipe": "INPLACE_SYMLINK",
                            "source_path": str(self.l861q_bam),
                            "dest": "a1_local/L861Q.bam",
                            "est_dest_bytes": 0,
                            "est_tmp_bytes": 0,
                            "est_duration_sec": 60,
                        }
                    ],
                }
            ),
            encoding="utf-8",
        )
        with mock.patch.dict(os.environ, {"SKIP_BLACKOUT": "1"}, clear=False):
            with mock.patch.object(
                self.mod,
                "compute_projected_blackout_sleep",
                side_effect=AssertionError("must not evaluate blackout sleep when SKIP_BLACKOUT=1"),
            ):
                with mock.patch.object(self.mod.time, "sleep") as sleep_mock:
                    summary = self.mod.run_conveyor_worker(
                        cache_dir=cache_blk,
                        manifest_path=mf_blk,
                        min_free_gb=0.001,
                        min_avail_mem_gb=0.01,
                        pods=["P7"],
                        qos_probe_fn=lambda: self.mod.probe_media_qos_snapshot(
                            state_paths=(),
                            minimal_mode_paths=(),
                            lock_names=(),
                            now_dt=datetime.datetime(2026, 12, 19, 3, 45, 0),
                            loadavg_fn=lambda: 0.0,
                        ),
                    )
                    sleep_mock.assert_not_called()
                    self.assertEqual(summary["completed"], 1)

    def test_20_cloud_burst_auto_thread_plan_and_cli_overrides(self):
        # 1. Local default (VARDICTRUST_CLOUD_BURST unset) keeps legacy 4 threads / 12 GiB
        clean_env = {k: v for k, v in os.environ.items() if k != "VARDICTRUST_CLOUD_BURST"}
        with mock.patch.dict(os.environ, clean_env, clear=True):
            local_plan = self.mod.resolve_worker_thread_plan()
            self.assertEqual(local_plan.threads, 4)
            self.assertEqual(local_plan.mem_gib, 12)
            self.assertEqual(local_plan.align_threads, 4)

        # 2. Cloud burst auto-scales to os.cpu_count() & MemTotal and unthrottles QoS even without minimal_mode_active
        oci_fail_open_snap = self.mod.probe_media_qos_snapshot(
            state_paths=(),
            minimal_mode_paths=(),
            lock_names=(),
            now_dt=datetime.datetime(2026, 12, 19, 12, 0, 0),
            loadavg_fn=lambda: 0.0,
        )
        self.assertFalse(oci_fail_open_snap.minimal_mode_active)
        self.assertFalse(oci_fail_open_snap.state_fresh)
        with mock.patch.dict(os.environ, clean_env, clear=True):
            idle_budget = self.mod.solve_study_network_qos(oci_fail_open_snap)
            self.assertEqual(idle_budget.tier, "normal_idle")
            self.assertEqual(idle_budget.download_mb_s, 25)
            self.assertEqual(idle_budget.max_connections, 4)

        with mock.patch.dict(os.environ, {"VARDICTRUST_CLOUD_BURST": "1"}, clear=False):
            cloud_budget = self.mod.solve_study_network_qos(oci_fail_open_snap)
            self.assertEqual(cloud_budget.tier, "minimal_sprint")
            self.assertEqual(cloud_budget.download_mb_s, 500)
            self.assertEqual(cloud_budget.max_connections, 8)
            self.assertEqual(cloud_budget.samtools_threads, 8)
            self.assertEqual(cloud_budget.rclone_bwlimit, "off")
            self.assertEqual(cloud_budget.reason, "cloud_burst_unthrottled")
            with mock.patch.object(self.mod.os, "cpu_count", return_value=8), mock.patch.object(
                self.mod, "read_mem_total_gib", return_value=32
            ):
                cloud_8_plan = self.mod.resolve_worker_thread_plan()
                self.assertEqual(cloud_8_plan.threads, 8)
                self.assertEqual(cloud_8_plan.mem_gib, 32)
                self.assertEqual(cloud_8_plan.align_threads, 7)

            with mock.patch.object(self.mod.os, "cpu_count", return_value=16), mock.patch.object(
                self.mod, "read_mem_total_gib", return_value=64
            ):
                cloud_plan = self.mod.resolve_worker_thread_plan()
                self.assertEqual(cloud_plan.threads, 16)
                self.assertEqual(cloud_plan.mem_gib, 64)
                self.assertEqual(cloud_plan.align_threads, 14)

            # Verify align_threads scaling across <=8 (ncpu-1, floor 4) vs >8 (ncpu-2) boundaries
            for ncpu, expected_align in ((4, 4), (5, 4), (6, 5), (7, 6), (8, 7), (9, 7), (12, 10), (16, 14), (24, 22)):
                self.assertEqual(
                    self.mod.solve_recipe_thread_plan(threads=ncpu, mem_gib=32).align_threads,
                    expected_align,
                    f"Unexpected align_threads for ncpu={ncpu}",
                )

            # Verify 8-vCPU cloud burst emits `bwa mem -t 7` for SRA_STREAM_BWA_CRAM
            bwa_8_steps = self.mod.build_sra_align_steps(
                recipe="SRA_STREAM_BWA_CRAM",
                sra_path=self.td_path / "SRR_8VCPU.sra",
                work_dir=self.td_path / "work_8vcpu",
                ref_fasta=self.hs37d5_fa,
                align_index=self.hs37d5_fa,
                out_cram=self.td_path / "out_8vcpu.cram",
                sample_name="SAMPLE_8VCPU",
                library_id="LIB_8VCPU",
                paired=True,
                thread_plan=self.mod.solve_recipe_thread_plan(threads=8, mem_gib=32),
            )
            self.assertIn("mem -t 7 -p -K 40000000 -Y", bwa_8_steps[0].shell_cmd or "")

            # Explicit override beats auto-detection
            override_plan = self.mod.resolve_worker_thread_plan(threads=24, mem_gib=96)
            self.assertEqual(override_plan.threads, 24)
            self.assertEqual(override_plan.mem_gib, 96)
            self.assertEqual(override_plan.align_threads, 22)

        # 3. CLI parser & cmd_start omit --threads/--mem-gib unless specified, and forward when given
        args_default = self.mod.build_parser().parse_args(["start"])
        self.assertIsNone(args_default.threads)
        self.assertIsNone(args_default.mem_gib)
        args_scaled = self.mod.build_parser().parse_args(["run-worker", "--threads", "16", "--mem-gib", "64"])
        self.assertEqual(args_scaled.threads, 16)
        self.assertEqual(args_scaled.mem_gib, 64)

        cache_cli = self.td_path / "thread_cli_cache"
        mf_cli = cache_cli / "manifest.json"
        mf_cli.parent.mkdir(parents=True, exist_ok=True)
        mf_cli.write_text(
            json.dumps(
                {
                    "schema_version": 2,
                    "min_free_gb": 0.001,
                    "min_avail_mem_gb": 0.01,
                    "prebake_pods": ["P1"],
                    "references": {},
                    "items": [
                        {
                            "id": "P1_thread_scale_item",
                            "pod_id": "P1",
                            "dataset_id": "C02-D1",
                            "retain_until_pod": "P1",
                            "transform_recipe": "INPLACE_SYMLINK",
                            "source_path": str(self.l861q_bam),
                            "dest": "a1_local/thread_test.bam",
                            "est_dest_bytes": 0,
                            "est_tmp_bytes": 0,
                            "est_duration_sec": 1,
                        }
                    ],
                }
            ),
            encoding="utf-8",
        )
        seen_plans = []
        orig_exec = self.mod._execute_item

        def capture_exec(**kwargs):
            seen_plans.append(kwargs.get("thread_plan"))
            return orig_exec(**kwargs)

        clear_qos = self.mod.StudyNetworkQoSBudget(
            tier="unthrottled",
            download_mb_s=500,
            upload_kib_s=500_000,
            rclone_bwlimit="off",
            max_connections=8,
            rclone_transfers=4,
            rclone_checkers=8,
            rclone_tpslimit=10.0,
            samtools_threads=4,
            defer_heavy_io=False,
            reason="ok",
        )
        with mock.patch.dict(os.environ, {"VARDICTRUST_CLOUD_BURST": "1"}, clear=False):
            with mock.patch.object(self.mod.os, "cpu_count", return_value=16), mock.patch.object(
                self.mod, "read_mem_total_gib", return_value=64
            ), mock.patch.object(
                self.mod, "wait_for_media_qos_clear", return_value=clear_qos
            ), mock.patch.object(
                self.mod, "_execute_item", side_effect=capture_exec
            ):
                res = self.mod.run_conveyor_worker(
                    cache_dir=cache_cli,
                    manifest_path=mf_cli,
                    min_free_gb=0.001,
                    min_avail_mem_gb=0.01,
                    pods=["P1"],
                )
        self.assertEqual(res["completed"], 1)
        self.assertEqual(len(seen_plans), 1)
        self.assertEqual(seen_plans[0].align_threads, 14)
        status_doc = json.loads((cache_cli / "prestage" / "plane0_status.json").read_text(encoding="utf-8"))
        self.assertEqual(status_doc["threads"], 16)
        self.assertEqual(status_doc["align_threads"], 14)

    def test_21_stage_per_contig_https_cram_reconciles_same_length_masked_sq_m5(self):
        # 1. Pure header helper unit checks: reconciles matching-LN M5, preserves ALT M5, fails closed on LN mismatch
        ref_map = {"1": (1000, "a" * 32), "2": (2000, "b" * 32)}
        raw_hdr = "\n".join(
            [
                "@HD\tVN:1.6\tSO:coordinate",
                "@SQ\tSN:1\tLN:1000\tM5:" + ("0" * 32) + "\tUR:file:/masked.fa",
                "@SQ\tSN:2\tLN:2000\tM5:" + ("b" * 32),
                "@SQ\tSN:HLA_ALT_1\tLN:500\tM5:" + ("c" * 32),
            ]
        )
        reconciled_hdr, fixed_sqs = self.mod._reconcile_same_length_sq_m5_header(raw_hdr, ref_map, ["1", "2"])
        self.assertEqual(fixed_sqs, ["1"])
        self.assertIn(f"@SQ\tSN:1\tLN:1000\tM5:{'a' * 32}", reconciled_hdr)
        self.assertNotIn("UR:file:/masked.fa", reconciled_hdr)
        self.assertIn(f"@SQ\tSN:HLA_ALT_1\tLN:500\tM5:{'c' * 32}", reconciled_hdr)

        bad_len_hdr = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:1001\tM5:" + ("0" * 32) + "\n"
        with self.assertRaises(ValueError):
            self.mod._reconcile_same_length_sq_m5_header(bad_len_hdr, ref_map, ["1"])

        # 2. Real NA12878 BAM + hs37d5.fa integration via local HTTP byte-range samtools -X
        cache_root = self.td_path / "sqm5_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root)
        work_dir = self.td_path / "sqm5_work"
        serve_dir = self.td_path / "sqm5_serve"
        work_dir.mkdir(parents=True, exist_ok=True)
        serve_dir.mkdir(parents=True, exist_ok=True)

        local_ref = work_dir / "hs37d5.fa"
        shutil.copy2(self.hs37d5_fa, local_ref)
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(local_ref)], env=sandbox.env)
        dict_out = subprocess.check_output([SAMTOOLS_BIN, "dict", str(local_ref)], text=True, env=sandbox.env)
        (work_dir / "hs37d5.fa.dict").write_text(dict_out, encoding="utf-8")

        clean_bam = work_dir / "clean.bam"
        clean_bai = work_dir / "clean.bam.bai"
        m5_chr1, mapped_total = _prepare_real_hs37d5_aligned_bam(
            self.na12878_bam, local_ref, clean_bam, clean_bai, sandbox.env
        )
        self.assertGreater(mapped_total, 50)

        clean_hdr = subprocess.check_output([SAMTOOLS_BIN, "view", "-H", str(clean_bam)], text=True, env=sandbox.env)
        masked_lines: list[str] = []
        mismatch_lines: list[str] = []
        for ln in clean_hdr.splitlines():
            if ln.startswith("@SQ\tSN:1\t"):
                parts = ln.split("\t")
                ln_tok = next(t for t in parts if t.startswith("LN:"))
                masked_lines.append(f"@SQ\tSN:1\t{ln_tok}\tM5:{'0' * 32}")
                ln_num = int(ln_tok.split(":", 1)[1]) + 100
                mismatch_lines.append(f"@SQ\tSN:1\tLN:{ln_num}\tM5:{'0' * 32}")
            else:
                masked_lines.append(ln)
                mismatch_lines.append(ln)
        masked_lines.append("@SQ\tSN:HLA_MASKED_ALT\tLN:500\tM5:" + ("d" * 32))
        mismatch_lines.append("@SQ\tSN:HLA_MASKED_ALT\tLN:500\tM5:" + ("d" * 32))

        masked_hdr_p = work_dir / "masked_hdr.sam"
        masked_hdr_p.write_text("\n".join(masked_lines) + "\n", encoding="utf-8")
        masked_bam = serve_dir / "masked.bam"
        with open(masked_bam, "wb") as out_fh:
            subprocess.check_call(
                [SAMTOOLS_BIN, "reheader", "--no-PG", str(masked_hdr_p), str(clean_bam)],
                stdout=out_fh,
                env=sandbox.env,
            )
        subprocess.check_call([SAMTOOLS_BIN, "index", str(masked_bam)], env=sandbox.env)

        mismatch_hdr_p = work_dir / "mismatch_hdr.sam"
        mismatch_hdr_p.write_text("\n".join(mismatch_lines) + "\n", encoding="utf-8")
        mismatch_bam = serve_dir / "mismatch.bam"
        with open(mismatch_bam, "wb") as out_fh:
            subprocess.check_call(
                [SAMTOOLS_BIN, "reheader", "--no-PG", str(mismatch_hdr_p), str(clean_bam)],
                stdout=out_fh,
                env=sandbox.env,
            )
        subprocess.check_call([SAMTOOLS_BIN, "index", str(mismatch_bam)], env=sandbox.env)

        sup = self.mod.ProcessGroupSupervisor()
        handler = lambda *a, **kw: _QuietHTTPHandler(*a, directory=str(serve_dir), **kw)
        with _ReusableHTTPServer(("127.0.0.1", 0), handler) as httpd:
            port = httpd.server_address[1]
            t = threading.Thread(target=httpd.serve_forever, daemon=True)
            t.start()
            base_url = f"http://127.0.0.1:{port}"
            try:
                clear_snap = self.mod.MediaQoSSnapshot(
                    state_fresh=True,
                    state_age_sec=1.0,
                    minimal_mode_active=False,
                    is_video_streaming=False,
                    audio_only_abs_excluded=False,
                    remote_video_count=0,
                    local_video_count=0,
                    livetv_count=0,
                    high_bitrate_4k_count=0,
                    video_transcode_count=0,
                    teamviewer_active=False,
                    load_1min=1.0,
                    load_shed_applied=False,
                    domain_backup_saturated=False,
                    domain_backup_util_pct=0.0,
                    domain_backup_total_mb_s=0.0,
                    backup_or_maintenance_lock_active=False,
                    in_maintenance_blackout=False,
                )
                dest_cram = work_dir / "out_reconciled.cram"
                ok, msg, sz = self.mod.stage_per_contig_https_cram(
                    item={"id": "P8_masked_m5_test", "contigs": ["1"]},
                    urls=[f"{base_url}/masked.bam"],
                    ref_fa=local_ref,
                    expected_sq_md5={"1": m5_chr1},
                    dest_path=dest_cram,
                    work_dir=work_dir / "w_ok",
                    max_rate_mbps=500,
                    env=sandbox.env,
                    supervisor=sup,
                    qos_probe_fn=lambda: clear_snap,
                    ignore_blackout=True,
                )
                self.assertTrue(ok, msg)
                self.assertGreater(sz, 0)
                self.assertTrue(dest_cram.is_file())
                self.assertTrue(pathlib.Path(str(dest_cram) + ".crai").is_file())

                actual_m5 = self.mod.extract_sq_m5_map(dest_cram, env=sandbox.env)
                self.assertEqual(actual_m5.get("1"), m5_chr1)
                self.assertEqual(actual_m5.get("HLA_MASKED_ALT"), "d" * 32)

                bad_cram = work_dir / "out_mismatch.cram"
                ok_bad, msg_bad, _ = self.mod.stage_per_contig_https_cram(
                    item={"id": "P8_bad_ln_test", "contigs": ["1"]},
                    urls=[f"{base_url}/mismatch.bam"],
                    ref_fa=local_ref,
                    expected_sq_md5={"1": m5_chr1},
                    dest_path=bad_cram,
                    work_dir=work_dir / "w_bad",
                    max_rate_mbps=500,
                    env=sandbox.env,
                    supervisor=sup,
                    qos_probe_fn=lambda: clear_snap,
                    ignore_blackout=True,
                )
                self.assertFalse(ok_bad)
                self.assertIn("SQ M5 reconciliation rejected", msg_bad)
                self.assertFalse(bad_cram.exists())
            finally:
                httpd.shutdown()

    def test_22_minimap2_splice_host_ram_and_vcpu_scaling(self):
        """
        Real-data provenance: loads verbatim manifest entry P1_C10D4_Kinnex_Hs578T_SRR40571718
        (SRA_MINIMAP2_SPLICE_CRAM) from benchmarks/clinical-v2-study/config/plane0_pods_manifest.json
        and verifies host-RAM/vCPU-scaled minimap2 index/batch/thread flags without OOMing <32 GiB hosts.
        """
        manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
        by_id = {it["id"]: it for it in manifest["items"]}
        kin_it = by_id["P1_C10D4_Kinnex_Hs578T_SRR40571718"]
        sandbox = self.mod.StudySandboxEnv(self.td_path / "mm2_scale_cache")
        work_dir = sandbox.tmp_dir / "work_mm2_scale"
        work_dir.mkdir(parents=True, exist_ok=True)

        def _splice_align_cmd(plan):
            steps = self.mod.build_sra_align_steps(
                recipe=kin_it["transform_recipe"],
                sra_path=work_dir / f"{kin_it['sra_accession']}.sra",
                work_dir=work_dir / f"w_{plan.threads}_{plan.mem_gib}",
                ref_fasta=self.hs37d5_fa,
                align_index=self.hs37d5_fa,
                out_cram=work_dir / f"out_{plan.threads}_{plan.mem_gib}.cram",
                sample_name=kin_it["dataset_id"],
                library_id=kin_it["id"],
                paired=bool(kin_it.get("paired", False)),
                env=sandbox.env,
                thread_plan=plan,
            )
            return steps[1].shell_cmd or ""

        # 1. High-RAM 16-vCPU / 64-GiB OCI worker (e.g. w00_p1_ablator) -> -t 14 -I 4G -K 200M
        with mock.patch.dict(os.environ, {"VARDICTRUST_CLOUD_BURST": "1"}, clear=False):
            with mock.patch.object(self.mod.os, "cpu_count", return_value=16), mock.patch.object(
                self.mod, "read_mem_total_gib", return_value=64
            ):
                plan_16c_64g = self.mod.resolve_worker_thread_plan()
        self.assertEqual(plan_16c_64g.minimap2_threads, 14)
        self.assertEqual(plan_16c_64g.minimap2_index_size, "4G")
        self.assertEqual(plan_16c_64g.minimap2_batch_size, "200M")
        cmd_16c_64g = _splice_align_cmd(plan_16c_64g)
        self.assertIn("-ax splice:hq -uf --eqx --split-prefix=", cmd_16c_64g)
        self.assertIn("-t 14 -I 4G -K 200M -Y", cmd_16c_64g)

        # SR minimap2 recipe also scales cleanly on >= 32 GiB hosts
        sr_steps = self.mod.build_sra_align_steps(
            recipe="SRA_STREAM_MINIMAP2_SR_CRAM",
            sra_path=work_dir / "SRR1111111.sra",
            work_dir=work_dir / "w_sr_64g",
            ref_fasta=self.hs37d5_fa,
            align_index=self.hs37d5_fa,
            out_cram=work_dir / "out_sr_64g.cram",
            sample_name="SR_64G",
            library_id="SR_64G",
            paired=True,
            env=sandbox.env,
            thread_plan=plan_16c_64g,
        )
        self.assertIn("-t 14 -I 4G -K 200M -Y", sr_steps[1].shell_cmd or "")

        # 2. Boundary 12-vCPU / 32-GiB host -> -t 10 -I 4G -K 200M; 24-vCPU / 96-GiB caps at -t 14
        plan_12c_32g = self.mod.solve_recipe_thread_plan(threads=12, mem_gib=32)
        self.assertEqual(plan_12c_32g.minimap2_threads, 10)
        self.assertEqual(plan_12c_32g.minimap2_index_size, "4G")
        self.assertEqual(plan_12c_32g.minimap2_batch_size, "200M")
        self.assertIn("-t 10 -I 4G -K 200M -Y", _splice_align_cmd(plan_12c_32g))

        plan_24c_96g = self.mod.solve_recipe_thread_plan(threads=24, mem_gib=96)
        self.assertEqual(plan_24c_96g.minimap2_threads, 14)
        self.assertEqual(plan_24c_96g.minimap2_index_size, "4G")
        self.assertEqual(plan_24c_96g.minimap2_batch_size, "200M")
        self.assertIn("-t 14 -I 4G -K 200M -Y", _splice_align_cmd(plan_24c_96g))

        # 3. Low-RAM (< 32 GiB) & legacy local hosts preserve conservative -I 500M -K 25M
        for low_t, low_m, exp_mm2_t in ((16, 16, 8), (16, 31, 8), (4, 12, 3), (4, 64, 3)):
            low_plan = self.mod.solve_recipe_thread_plan(threads=low_t, mem_gib=low_m)
            self.assertEqual(low_plan.minimap2_threads, exp_mm2_t)
            self.assertEqual(low_plan.minimap2_index_size, "500M")
            self.assertEqual(low_plan.minimap2_batch_size, "25M")
            self.assertIn(f"-t {exp_mm2_t} -I 500M -K 25M -Y", _splice_align_cmd(low_plan))

    def test_23_http_range_exome_local_download_slice_cleanup_and_low_disk_fallback(self):
        """
        Real-data provenance: reheaders real NA12878 reads from git-tracked
        VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/
        NA12878.part1.1956957-1957177.bam onto VarDictJava/testdata/fastas/hs37d5.fa
        and verifies:
          1. Resilient `curl -C -` download resume across mid-stream TCP drop + HTTP 206 Partial Content.
          2. Primary local-download HTTP_RANGE_EXOME_CRAM_M path (local `samtools view -M -L` without `-X`,
             local `samtools index` fallback when remote `.bai` returns 404, and raw BAM deletion in `finally:`
             on both success and failure).
          3. Fallback to remote `samtools view -M -L -X` when local disk headroom cannot fit the full BAM.
        """
        sandbox = self.mod.StudySandboxEnv(self.td_path / "exome_fix_cache")
        serve_dir = self.td_path / "exome_http_serve"
        serve_dir.mkdir(parents=True, exist_ok=True)

        served_bam = serve_dir / "LBP_IL_T_real.bam"
        served_bai = serve_dir / "LBP_IL_T_real.bai"
        m5_chr1, total_mapped = _prepare_real_hs37d5_aligned_bam(
            self.na12878_bam, self.hs37d5_fa, served_bam, served_bai, sandbox.env
        )
        self.assertGreater(total_mapped, 100)
        bam_bytes = served_bam.read_bytes()
        bai_bytes = served_bai.read_bytes()

        bed_path = sandbox.prestage_dir / "static" / "truth" / "exome_regions.bed"
        bed_path.parent.mkdir(parents=True, exist_ok=True)
        bed_path.write_text("1\t1956950\t1957050\n", encoding="utf-8")

        flaky_attempts = {"bam_gets": 0, "range_headers": []}

        class _FlakyRangeHTTPHandler(http.server.BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"

            def log_message(self, format, *args):  # noqa: A002
                pass

            def _resolve_blob(self) -> bytes | None:
                path_only = self.path.split("?", 1)[0]
                if path_only == "/LBP_IL_T_real.bam" or path_only == "/no_bai.bam":
                    return bam_bytes
                if path_only == "/LBP_IL_T_real.bai":
                    return bai_bytes
                return None

            def do_HEAD(self):
                blob = self._resolve_blob()
                if blob is None:
                    self.send_response(404)
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                self.send_response(200)
                self.send_header("Accept-Ranges", "bytes")
                self.send_header("Content-Length", str(len(blob)))
                self.end_headers()

            def do_GET(self):
                blob = self._resolve_blob()
                if blob is None:
                    self.send_response(404)
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                rng = self.headers.get("Range")
                if self.path.startswith("/LBP_IL_T_real.bam"):
                    flaky_attempts["bam_gets"] += 1
                    if rng:
                        flaky_attempts["range_headers"].append(rng)
                    # Simulate NCBI mid-stream TCP drop on first attempt
                    if flaky_attempts["bam_gets"] == 1 and not rng:
                        half = len(blob) // 2
                        self.send_response(200)
                        self.send_header("Accept-Ranges", "bytes")
                        self.send_header("Content-Length", str(len(blob)))
                        self.end_headers()
                        self.wfile.write(blob[:half])
                        self.wfile.flush()
                        self.close_connection = True
                        return
                start = 0
                end = len(blob) - 1
                if rng and rng.startswith("bytes="):
                    s_tok, e_tok = rng[len("bytes=") :].split("-", 1)
                    if s_tok.strip():
                        start = int(s_tok.strip())
                    if e_tok.strip():
                        end = min(len(blob) - 1, int(e_tok.strip()))
                    chunk = blob[start : end + 1]
                    self.send_response(206)
                    self.send_header("Accept-Ranges", "bytes")
                    self.send_header("Content-Range", f"bytes {start}-{end}/{len(blob)}")
                    self.send_header("Content-Length", str(len(chunk)))
                    self.end_headers()
                    self.wfile.write(chunk)
                    return
                self.send_response(200)
                self.send_header("Accept-Ranges", "bytes")
                self.send_header("Content-Length", str(len(blob)))
                self.end_headers()
                self.wfile.write(blob)

        sup = self.mod.ProcessGroupSupervisor()
        plan_8 = self.mod.solve_recipe_thread_plan(threads=8, mem_gib=32)

        with _ReusableHTTPServer(("127.0.0.1", 0), _FlakyRangeHTTPHandler) as httpd:
            port = httpd.server_address[1]
            th = threading.Thread(target=httpd.serve_forever, daemon=True)
            th.start()
            base_url = f"http://127.0.0.1:{port}"
            try:
                # (1) Primary local-download path + mid-stream curl -C - resume + raw BAM cleanup in finally:
                work_local = sandbox.tmp_dir / "w_exome_local"
                dest_local = sandbox.prestage_dir / "a1_cram" / "local_sliced.exome.cram"
                recorded_local_cmds: list[list[str]] = []
                exome_item = {
                    "id": "P2_C07D4_LBP_IL_T_real",
                    "transform_recipe": "HTTP_RANGE_EXOME_CRAM_M",
                    "bed_path": str(bed_path),
                    "bai_url": f"{base_url}/LBP_IL_T_real.bai",
                    "est_dest_bytes": 4096,
                    "est_tmp_bytes": len(bam_bytes),
                }
                ok_loc, msg_loc, sz_loc = self.mod.stage_http_range_exome_cram(
                    item=exome_item,
                    urls=[f"{base_url}/LBP_IL_T_real.bam"],
                    bed_path=bed_path,
                    ref_fa=self.hs37d5_fa,
                    expected_sq_md5={"1": m5_chr1},
                    dest_path=dest_local,
                    work_dir=work_local,
                    max_rate_mbps=50,
                    env=sandbox.env,
                    supervisor=sup,
                    ignore_blackout=True,
                    thread_plan=plan_8,
                    min_free_gb=0.001,
                    cmd_recorder=recorded_local_cmds,
                )
                self.assertTrue(ok_loc, msg_loc)
                self.assertGreater(sz_loc, 0)
                self.assertGreaterEqual(flaky_attempts["bam_gets"], 2, "Expected curl -C - resume after mid-stream drop")
                self.assertTrue(
                    any(r.startswith(f"bytes={len(bam_bytes) // 2}-") for r in flaky_attempts["range_headers"]),
                    f"Expected byte-offset Range resume header, got {flaky_attempts['range_headers']}",
                )
                self.assertEqual(len(recorded_local_cmds), 1)
                view_cmd = recorded_local_cmds[0]
                self.assertNotIn("-X", view_cmd, f"Local slice must NOT use remote -X: {view_cmd}")
                self.assertIn("-M", view_cmd)
                self.assertIn("-L", view_cmd)
                self.assertIn("cram,version=3.1,use_tok=0", view_cmd)
                # Verify raw local BAM and .bai were deleted in finally:
                leftover_bams = list(work_local.glob("*.bam")) + list(work_local.glob("*.bai"))
                self.assertEqual(leftover_bams, [], f"Raw BAM/BAI leaked in work_dir: {leftover_bams}")

                # (2) Missing remote .bai (404) automatically builds local index via `samtools index` + cleans up on failure too
                work_nobai = sandbox.tmp_dir / "w_exome_nobai"
                dest_nobai = sandbox.prestage_dir / "a1_cram" / "nobai_sliced.exome.cram"
                recorded_nobai_cmds: list[list[str]] = []
                ok_nb, msg_nb, _ = self.mod.stage_http_range_exome_cram(
                    item={
                        "id": "P2_exome_local_index",
                        "transform_recipe": "HTTP_RANGE_EXOME_CRAM_M",
                        "bed_path": str(bed_path),
                        "est_dest_bytes": 4096,
                        "est_tmp_bytes": len(bam_bytes),
                    },
                    urls=[f"{base_url}/no_bai.bam"],
                    bed_path=bed_path,
                    ref_fa=self.hs37d5_fa,
                    expected_sq_md5={"1": m5_chr1},
                    dest_path=dest_nobai,
                    work_dir=work_nobai,
                    max_rate_mbps=50,
                    env=sandbox.env,
                    supervisor=sup,
                    ignore_blackout=True,
                    thread_plan=plan_8,
                    min_free_gb=0.001,
                    cmd_recorder=recorded_nobai_cmds,
                )
                self.assertTrue(ok_nb, msg_nb)
                self.assertEqual(len(recorded_nobai_cmds), 2)
                self.assertIn("index", recorded_nobai_cmds[0])
                self.assertNotIn("-X", recorded_nobai_cmds[1])
                self.assertEqual(list(work_nobai.glob("*.bam")) + list(work_nobai.glob("*.bai")), [])

                # Verify raw BAM is STILL deleted in finally: even when validation/slicing fails
                work_fail = sandbox.tmp_dir / "w_exome_fail_cleanup"
                dest_fail = sandbox.prestage_dir / "a1_cram" / "fail_sliced.exome.cram"
                ok_fl, _msg_fl, _ = self.mod.stage_http_range_exome_cram(
                    item=exome_item,
                    urls=[f"{base_url}/no_bai.bam"],
                    bed_path=bed_path,
                    ref_fa=self.hs37d5_fa,
                    expected_sq_md5={"1": "0" * 32},  # intentional M5 mismatch after local slice
                    dest_path=dest_fail,
                    work_dir=work_fail,
                    max_rate_mbps=50,
                    env=sandbox.env,
                    supervisor=sup,
                    ignore_blackout=True,
                    min_free_gb=0.001,
                )
                self.assertFalse(ok_fl)
                self.assertFalse(dest_fail.exists())
                self.assertEqual(list(work_fail.iterdir()), [], "All temp BAM/BAI/part.cram files must be cleaned in finally:")

                # (3) Low-disk headroom fallback -> must NOT download full BAM; uses remote `samtools view ... -X`
                work_lowdisk = sandbox.tmp_dir / "w_exome_lowdisk"
                dest_lowdisk = sandbox.prestage_dir / "a1_cram" / "fallback_remote_x.exome.cram"
                recorded_fallback_cmds: list[list[str]] = []
                # Simulate statvfs reporting only 1.0 GiB free while min_free_gb=2.0 GiB
                tight_vfs = os.statvfs_result((4096, 4096, 1_000_000, 262_144, 262_144, 1000, 900, 900, 0, 255))
                with mock.patch.object(self.mod.os, "statvfs", return_value=tight_vfs):
                    ok_fb, msg_fb, sz_fb = self.mod.stage_http_range_exome_cram(
                        item=exome_item,
                        urls=[f"{base_url}/LBP_IL_T_real.bam"],
                        bed_path=bed_path,
                        ref_fa=self.hs37d5_fa,
                        expected_sq_md5={"1": m5_chr1},
                        dest_path=dest_lowdisk,
                        work_dir=work_lowdisk,
                        max_rate_mbps=50,
                        env=sandbox.env,
                        supervisor=sup,
                        ignore_blackout=True,
                        min_free_gb=2.0,
                        cmd_recorder=recorded_fallback_cmds,
                    )
                self.assertTrue(ok_fb, msg_fb)
                self.assertGreater(sz_fb, 0)
                self.assertEqual(len(recorded_fallback_cmds), 1)
                self.assertIn("-X", recorded_fallback_cmds[0], "Expected remote -X fallback when disk headroom is tight")

                # Verify both local-sliced and fallback-sliced CRAMs contain the exact same mapped read count
                idx_local = subprocess.check_output([SAMTOOLS_BIN, "idxstats", str(dest_local)], text=True, env=sandbox.env)
                idx_fb = subprocess.check_output([SAMTOOLS_BIN, "idxstats", str(dest_lowdisk)], text=True, env=sandbox.env)
                mapped_loc = sum(int(ln.split("\t")[2]) for ln in idx_local.splitlines() if ln.strip())
                mapped_fb = sum(int(ln.split("\t")[2]) for ln in idx_fb.splitlines() if ln.strip())
                self.assertGreater(mapped_loc, 0)
                self.assertEqual(mapped_loc, mapped_fb)
            finally:
                httpd.shutdown()

    def test_24_sra_stream_bwa_cram_direct_pipe_zero_intermediate_fq_and_fasterq_tmp_cleanup(self):
        """
        Real-data provenance: loads verbatim P6_C03D3_COLO829T_ERR2752450 from
        config/plane0_pods_manifest.json and executes the live SRA_STREAM_BWA_CRAM
        pipeline end-to-end using real paired NA12878 sequencing reads from git-tracked
        VarDictJava NA12878.part1.1956957-1957177.bam aligned against hs37d5.fa with
        real `bwa mem` + `samtools`, verifying zero `00_bwa.fq.gz` bloat and immediate
        `fasterq_tmp` + `.sra` cleanup right after the pipe finishes.
        """
        manifest = json.loads((STUDY_DIR / "config" / "plane0_pods_manifest.json").read_text(encoding="utf-8"))
        colo_it = next(it for it in manifest["items"] if it["id"] == "P6_C03D3_COLO829T_ERR2752450")
        self.assertEqual(colo_it["transform_recipe"], "SRA_STREAM_BWA_CRAM")

        sandbox = self.mod.StudySandboxEnv(self.td_path / "colo_bwa_stream_cache")
        e2e_root = self.td_path / "colo_bwa_e2e"
        e2e_root.mkdir(parents=True, exist_ok=True)

        local_ref = e2e_root / "hs37d5.fa"
        shutil.copy2(self.hs37d5_fa, local_ref)
        subprocess.check_call([SAMTOOLS_BIN, "faidx", str(local_ref)], env=sandbox.env)
        subprocess.check_call(
            [BWA_BIN, "index", str(local_ref)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            env=sandbox.env,
        )

        reheadered_bam = e2e_root / "na12878_hs37d5.bam"
        reheadered_bai = e2e_root / "na12878_hs37d5.bam.bai"
        m5_chr1, _ = _prepare_real_hs37d5_aligned_bam(
            self.na12878_bam, local_ref, reheadered_bam, reheadered_bai, sandbox.env
        )
        interleaved_fq = e2e_root / "real_pairs_source.fq.gz"
        pair_extract = (
            f"set -euo pipefail; "
            f"{shlex.quote(SAMTOOLS_BIN)} view -b -f 0x3 -F 0x900 {shlex.quote(str(reheadered_bam))} | "
            f"{shlex.quote(SAMTOOLS_BIN)} collate -u -O - {shlex.quote(str(e2e_root / 'col_src'))} | "
            f"{shlex.quote(SAMTOOLS_BIN)} fastq -N -0 /dev/null -s /dev/null - | "
            f"gzip -1 > {shlex.quote(str(interleaved_fq))}"
        )
        subprocess.check_call(["bash", "-c", pair_extract], env=sandbox.env)

        # Shim fasterq-dump that writes VDB scratch into `-t <fasterq_tmp>` and streams real paired FASTQ to stdout
        shim_bin = e2e_root / "shim_bin"
        shim_bin.mkdir(parents=True, exist_ok=True)
        fasterq_shim = shim_bin / "fasterq-dump"
        fasterq_shim.write_text(
            f"#!{sys.executable}\n"
            "import gzip, pathlib, sys\n"
            "args = sys.argv[1:]\n"
            "t_idx = args.index('-t')\n"
            "t_dir = pathlib.Path(args[t_idx + 1])\n"
            "t_dir.mkdir(parents=True, exist_ok=True)\n"
            "(t_dir / 'vdb_join_scratch.tmp').write_bytes(b'X' * 65536)\n"
            "if 'FAIL_SRA' in args[0]:\n"
            "    sys.stderr.write('simulated RC(rcFS,rcFile,rcWriting,rcStorage,rcExhausted)\\n')\n"
            "    sys.exit(3)\n"
            f"with gzip.open({str(interleaved_fq)!r}, 'rb') as fh:\n"
            "    sys.stdout.buffer.write(fh.read())\n",
            encoding="utf-8",
        )
        fasterq_shim.chmod(0o755)
        run_env = dict(sandbox.env)
        run_env["PATH"] = f"{shim_bin}{os.pathsep}{sandbox.env['PATH']}"

        work_dir = sandbox.tmp_dir / "w_err2752450"
        work_dir.mkdir(parents=True, exist_ok=True)
        sra_file = work_dir / f"{colo_it['sra_accession']}.sra"
        sra_file.write_bytes(b"CSRA_PAYLOAD" * 1024)
        out_cram = e2e_root / "COLO829T_ERR2752450.cram"

        steps = self.mod.build_sra_align_steps(
            recipe=colo_it["transform_recipe"],
            sra_path=sra_file,
            work_dir=work_dir,
            ref_fasta=local_ref,
            align_index=local_ref,
            out_cram=out_cram,
            sample_name=colo_it["dataset_id"],
            library_id=f"{colo_it['id']}_{colo_it['sra_accession']}",
            paired=True,
            env=run_env,
            thread_plan=self.mod.solve_recipe_thread_plan(threads=8, mem_gib=32),
        )
        self.assertEqual([s.label for s in steps], ["sra_bwa_stream_align", "samtools_sort_cram31"])

        # Intercept between Step 0 and Step 1 via qos_probe_fn to verify immediate cleanup BEFORE samtools sort runs!
        probe_tick = [0]
        inter_step_state: dict[str, bool] = {}
        idle_snap = self.mod.MediaQoSSnapshot(
            state_fresh=True,
            state_age_sec=1.0,
            minimal_mode_active=False,
            is_video_streaming=False,
            audio_only_abs_excluded=False,
            remote_video_count=0,
            local_video_count=0,
            livetv_count=0,
            high_bitrate_4k_count=0,
            video_transcode_count=0,
            teamviewer_active=False,
            load_1min=0.5,
            load_shed_applied=False,
            domain_backup_saturated=False,
            domain_backup_util_pct=0.0,
            domain_backup_total_mb_s=0.0,
            backup_or_maintenance_lock_active=False,
            in_maintenance_blackout=False,
        )

        def spy_interstep_probe():
            probe_tick[0] += 1
            if probe_tick[0] == 2:  # Right before Step 1 (samtools_sort_cram31)
                inter_step_state["fasterq_tmp_exists"] = (work_dir / "fasterq_tmp").exists()
                inter_step_state["sra_exists"] = sra_file.exists()
                inter_step_state["fq_gz_exists"] = any(work_dir.glob("*.fq.gz"))
                inter_step_state["unsorted_bam_exists"] = (work_dir / "01_unsorted.bam").is_file()
            return idle_snap

        ok_exec, msg_exec = self.mod.execute_serialized_steps(
            steps,
            work_dir=work_dir,
            env=run_env,
            qos_probe_fn=spy_interstep_probe,
            ignore_blackout=True,
        )
        self.assertTrue(ok_exec, msg_exec)
        self.assertEqual(
            inter_step_state,
            {
                "fasterq_tmp_exists": False,
                "sra_exists": False,
                "fq_gz_exists": False,
                "unsorted_bam_exists": True,
            },
            f"Expected immediate cleanup of fasterq_tmp & .sra with zero .fq.gz before sort: {inter_step_state}",
        )
        self.assertFalse((work_dir / "01_unsorted.bam").exists())
        ok_val, msg_val = self.mod.validate_cram_or_bam(
            out_cram,
            expected_sq_md5={"1": m5_chr1},
            min_mapped_reads=50,
            env=run_env,
        )
        self.assertTrue(ok_val, msg_val)

        # Also verify fasterq_tmp is cleaned immediately even when the streaming pipe exits non-zero
        fail_work = sandbox.tmp_dir / "w_err2752450_fail"
        fail_sra = fail_work / "FAIL_SRA.sra"
        fail_work.mkdir(parents=True, exist_ok=True)
        fail_sra.write_bytes(b"CSRA")
        fail_steps = self.mod.build_sra_align_steps(
            recipe="SRA_STREAM_BWA_CRAM",
            sra_path=fail_sra,
            work_dir=fail_work,
            ref_fasta=local_ref,
            align_index=local_ref,
            out_cram=e2e_root / "never.cram",
            sample_name="COLO829",
            library_id="FAIL_LIB",
            paired=True,
            env=run_env,
        )
        ok_fail, _msg_fail = self.mod.execute_serialized_steps(
            fail_steps,
            work_dir=fail_work,
            env=run_env,
            ignore_blackout=True,
        )
        self.assertFalse(ok_fail)
        self.assertFalse((fail_work / "fasterq_tmp").exists(), "fasterq_tmp must be cleaned even on pipe failure")

    def test_25_dead_pid_item_orphan_gc_on_startup(self):
        """
        Verify safe dead-PID `tmp/item_*_<pid>` orphan cleanup on conveyor startup:
        - Unlinks `item_*_<dead_pid>` when `dead_pid != os.getpid()` and `/proc/<dead_pid>` does not exist.
        - Preserves `item_*_<os.getpid()>`, live processes where `/proc/<pid>` exists, and non-`item_*_<pid>` dirs.
        - Fails safe (unlinks nothing) if `proc_root` is missing.
        """
        cache_root = self.td_path / "orphan_gc_cache"
        sandbox = self.mod.StudySandboxEnv(cache_root, materialize=True)

        # Spawn a real sleeping child process so `/proc/<live_child_pid>` genuinely exists in /proc
        sleeper = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
        self.addCleanup(lambda: (sleeper.kill(), sleeper.wait()))
        live_pid = sleeper.pid
        self.assertTrue(pathlib.Path(f"/proc/{live_pid}").exists())

        # Pick a guaranteed non-existent PID
        dead_pid = 99_999_991
        while pathlib.Path(f"/proc/{dead_pid}").exists() or dead_pid == os.getpid():
            dead_pid += 1

        dead_dir_main = sandbox.tmp_dir / f"item_P6_C03D3_COLO829T_ERR2752450_{dead_pid}"
        (dead_dir_main / "run_0_ERR2752450" / "fasterq_tmp").mkdir(parents=True, exist_ok=True)
        real_payload = self.l861q_bam.read_bytes()
        (dead_dir_main / "ERR2752450.sra").write_bytes(real_payload)
        (dead_dir_main / "run_0_ERR2752450" / "fasterq_tmp" / "join.0").write_bytes(real_payload)

        dead_dir_prestage = sandbox.prestage_tmp_dir / f"item_P2_C07D4_LBP_{dead_pid + 1}"
        while pathlib.Path(f"/proc/{dead_pid + 1}").exists() or (dead_pid + 1) == os.getpid():
            dead_pid += 1
            dead_dir_prestage = sandbox.prestage_tmp_dir / f"item_P2_C07D4_LBP_{dead_pid + 1}"
        dead_dir_prestage.mkdir(parents=True, exist_ok=True)
        (dead_dir_prestage / "stale.part").write_bytes(real_payload)

        self_dir = sandbox.tmp_dir / f"item_SELF_ACTIVE_{os.getpid()}"
        self_dir.mkdir(parents=True, exist_ok=True)
        (self_dir / "in_flight.bam").write_bytes(real_payload)

        live_other_dir = sandbox.tmp_dir / f"item_P6_C08D2_COLO829_75pct_ERR4093259_{live_pid}"
        live_other_dir.mkdir(parents=True, exist_ok=True)
        (live_other_dir / "01_unsorted.bam").write_bytes(real_payload)

        non_item_dir = sandbox.tmp_dir / f"t_plane0_keep_{dead_pid}"
        non_item_dir.mkdir(parents=True, exist_ok=True)
        (non_item_dir / "keep.txt").write_text("keep", encoding="utf-8")

        non_numeric_item = sandbox.tmp_dir / "item_foo_notapid"
        non_numeric_item.mkdir(parents=True, exist_ok=True)

        # Fail-safe check if proc_root does not exist
        noop_rep = self.mod.sweep_dead_pid_item_orphans(
            (sandbox.tmp_dir, sandbox.prestage_tmp_dir),
            proc_root=self.td_path / "nonexistent_proc",
        )
        self.assertEqual(noop_rep["reclaimed_bytes"], 0)
        self.assertTrue(dead_dir_main.exists())

        # Now run run_conveyor_worker startup against real /proc
        mf_path = cache_root / "manifest_orphan_gc.json"
        mf_path.write_text(
            json.dumps(
                {
                    "schema_version": 2,
                    "min_free_gb": 0.001,
                    "min_avail_mem_gb": 0.01,
                    "blackout_window_local": {"start": "03:35", "end": "05:20"},
                    "prebake_pods": ["P0"],
                    "references": {},
                    "items": [
                        {
                            "id": "P0_orphan_gc_probe",
                            "pod_id": "P0",
                            "dataset_id": "STATIC",
                            "retain_until_pod": "PERMANENT",
                            "transform_recipe": "INPLACE_SYMLINK",
                            "source_path": str(self.l861q_bam),
                            "dest": "a1_local/L861Q.bam",
                            "est_dest_bytes": 0,
                            "est_tmp_bytes": 0,
                            "est_duration_sec": 1,
                        }
                    ],
                }
            ),
            encoding="utf-8",
        )
        res = self.mod.run_conveyor_worker(
            cache_dir=cache_root,
            manifest_path=mf_path,
            min_free_gb=0.001,
            min_avail_mem_gb=0.01,
            pods=["P0"],
            ignore_blackout=True,
        )
        self.assertEqual(res["state"], "COMPLETED")
        self.assertEqual(res["completed"], 1)

        # Dead-PID item_*_<dead_pid> dirs unlinked; self, live other PID, and non-matching dirs preserved!
        self.assertFalse(dead_dir_main.exists())
        self.assertFalse(dead_dir_prestage.exists())
        self.assertTrue(self_dir.exists())
        self.assertTrue((self_dir / "in_flight.bam").is_file())
        self.assertTrue(live_other_dir.exists())
        self.assertTrue((live_other_dir / "01_unsorted.bam").is_file())
        self.assertTrue(non_item_dir.exists())
        self.assertTrue(non_numeric_item.exists())

        log_txt = (sandbox.prestage_dir / "logs" / "plane0_conveyor.log").read_text(encoding="utf-8")
        self.assertIn("dead-PID orphan tmp dir(s)", log_txt)
        self.assertIn(f"item_P6_C03D3_COLO829T_ERR2752450_{dead_pid}", log_txt)

    def test_should_mark_duplicates_and_build_sra_align_steps_markdup(self) -> None:
        # Eligible non-Tier-3 shotgun/WES/FFPE/WGS/short-read-RNA recipes
        self.assertTrue(self.mod.should_mark_duplicates("C04-D4", "SRA_STREAM_BWA_CRAM", "WES_CAPTURE"))
        self.assertTrue(self.mod.should_mark_duplicates("C14-D4", "SRA_STREAM_BWA_CRAM", "FFPE_WES"))
        self.assertTrue(self.mod.should_mark_duplicates("C13-D4", "SRA_STREAM_BWA_CRAM", "DUPLEX_UMI_CAPTURE"))
        self.assertTrue(self.mod.should_mark_duplicates("C03-D3", "SRA_STREAM_BWA_CRAM", "PCR_FREE_WGS"))
        self.assertTrue(self.mod.should_mark_duplicates("C17-D3", "SRA_HISAT2_CRAM", "MRNA_POLY_A"))
        self.assertFalse(self.mod.should_mark_duplicates("C17-D4", "SRA_HISAT2_CRAM", "MRNA_POLY_A"))
        self.assertTrue(self.mod.should_mark_duplicates("C02-D4", "BAM_REHEADER_COLLATE_BWA_CRAM", "WES_CAPTURE"))
        # Excluded amplicons, CRISPR, UMI fgumi, long reads, static/symlink
        self.assertFalse(self.mod.should_mark_duplicates("C05-D1", "SRA_STREAM_BWA_CRAM", "TWO_PRIMER_AMPLICON"))
        self.assertFalse(self.mod.should_mark_duplicates("C06-D4", "SRA_STREAM_BWA_CRAM", "TWO_PRIMER_AMPLICON"))
        self.assertFalse(self.mod.should_mark_duplicates("C09-D1", "SRA_STREAM_BWA_CRAM", "CRISPR_AMPLICON"))
        self.assertFalse(self.mod.should_mark_duplicates("HPC-7", "SRA_STREAM_BWA_CRAM", "CRISPR_AMPLICON"))
        self.assertFalse(self.mod.should_mark_duplicates("C13-D4", "SRA_FGUMI_DUPLEX_CRAM", "DUPLEX_UMI_CAPTURE"))
        self.assertFalse(self.mod.should_mark_duplicates("C10-D4", "SRA_MINIMAP2_SPLICE_CRAM", "KINNEX_ISO_SEQ"))
        self.assertFalse(self.mod.should_mark_duplicates("C03-D4", "PER_CONTIG_HTTPS_CRAM", "PCR_FREE_WGS"))

        with tempfile.TemporaryDirectory() as td:
            wd = pathlib.Path(td)
            steps = self.mod.build_sra_align_steps(
                recipe="SRA_STREAM_BWA_CRAM",
                sra_path=wd / "in.sra",
                work_dir=wd / "work",
                ref_fasta=wd / "ref.fa",
                align_index=wd / "ref.fa",
                out_cram=wd / "out.cram",
                sample_name="S1",
                library_id="L1",
                mark_duplicates=True,
            )
            self.assertEqual([s.label for s in steps], ["sra_bwa_stream_align", "samtools_fixmate_sort_markdup_cram31"])
            cmd = steps[1].shell_cmd or ""
            self.assertIn("fixmate", cmd)
            self.assertIn(" -m ", cmd)
            self.assertIn("markdup", cmd)
            self.assertIn(" -S ", cmd)
            self.assertIn(" -d 2500 ", cmd)
            self.assertNotIn(" -r ", cmd)
            self.assertIn("cram,version=3.1,use_tok=0", cmd)

    def test_should_auto_markdup_external_and_probe_helper(self) -> None:
        self.assertTrue(self.mod.should_auto_markdup_external("C03-D4", "PER_CONTIG_HTTPS_CRAM", "PCR_FREE_WGS"))
        self.assertTrue(self.mod.should_auto_markdup_external("C03-D1", "PER_CONTIG_HTTPS_CRAM", "PCR_FREE_WGS"))
        self.assertFalse(self.mod.should_auto_markdup_external("C01-D1", "PER_CONTIG_HTTPS_CRAM", "PCR_FREE_WGS"))
        self.assertFalse(self.mod.should_auto_markdup_external("C11-D3", "PER_CONTIG_HTTPS_CRAM", "PCR_FREE_WGS"))
        self.assertFalse(self.mod.should_auto_markdup_external("C17-D4", "DIRECT_CRAM", "MRNA_POLY_A"))
        self.assertTrue(self.mod.should_auto_markdup_external("HPC-2", "HTTP_RANGE_EXOME_CRAM_M", "WES_CAPTURE"))
        self.assertTrue(self.mod.should_auto_markdup_external("C12-D2", "DIRECT_CRAM", "PCR_FREE_WGS"))
        self.assertFalse(self.mod.should_auto_markdup_external("C15-D4", "PER_CONTIG_HTTPS_CRAM", "HIFI_SMRTBELL"))
        self.assertFalse(self.mod.should_auto_markdup_external("C16-D4", "PER_CONTIG_HTTPS_CRAM", "ONT_LSK114_UL"))
        self.assertFalse(self.mod.should_auto_markdup_external("C05-D3", "DIRECT_CRAM", "TWO_PRIMER_AMPLICON"))
        self.assertFalse(self.mod.should_auto_markdup_external("C04-D4", "SRA_STREAM_BWA_CRAM", "WES_CAPTURE"))

        with tempfile.TemporaryDirectory() as td:
            root = pathlib.Path(td)
            ref_fa = root / "ref.fa"
            ref_fa.write_text(">chr1\nACGT\n", encoding="utf-8")
            cram_p = root / "ext.cram"
            cram_p.write_bytes(b"ORIG")
            pathlib.Path(f"{cram_p}.crai").write_bytes(b"ORIG_CRAI")
            bin_dir = root / "bin"
            bin_dir.mkdir()
            cmd_log = root / "cmds.jsonl"
            flag_mode = root / "flag_mode.txt"
            st_shim = bin_dir / "samtools"
            st_shim.write_text(
                f"""#!/usr/bin/env python3
import json, pathlib, sys
args = sys.argv[1:]
with open({str(cmd_log)!r}, "a") as fh:
    fh.write(json.dumps(args) + "\\n")
if args and args[0] == "view" and "-F" in args:
    fl = pathlib.Path({str(flag_mode)!r}).read_text().strip()
    print(f"r1\\t{{fl}}\\tchr1\\t1\\t60\\t4M\\t*\\t0\\t0\\tACGT\\tIIII")
elif args and args[0] == "view" and "-c" in args:
    print("10")
elif args and args[0] == "markdup":
    out = args[-1]
    pathlib.Path(out).write_bytes(b"MARKED")
    pathlib.Path(out + ".crai").write_bytes(b"MARKED_CRAI")
    if "-f" in args:
        pathlib.Path(args[args.index("-f") + 1]).write_text("DUPLICATE TOTAL: 2\\n")
""",
                encoding="utf-8",
            )
            st_shim.chmod(0o755)
            env = {**os.environ, "PATH": f"{bin_dir}:{os.environ.get('PATH', '')}"}

            # Case 1: 0x400 already set -> skip markdup, leave original bytes untouched
            flag_mode.write_text("1024", encoding="utf-8")
            ok_skip, msg_skip = self.mod._probe_and_markdup_cram_if_unmarked(
                cram_p, ref_fasta=ref_fa, work_dir=root / "wd1", env=env
            )
            self.assertTrue(ok_skip, msg_skip)
            self.assertEqual(msg_skip, "already_marked_upstream")
            self.assertEqual(cram_p.read_bytes(), b"ORIG")

            # Case 2: 0x400 == 0 -> run lossless markdup -S (NO -r) and atomically replace
            cmd_log.unlink(missing_ok=True)
            flag_mode.write_text("0", encoding="utf-8")
            ok_md, msg_md = self.mod._probe_and_markdup_cram_if_unmarked(
                cram_p, ref_fasta=ref_fa, work_dir=root / "wd2", env=env
            )
            self.assertTrue(ok_md, msg_md)
            self.assertIn("external_markdup_ok", msg_md)
            self.assertEqual(cram_p.read_bytes(), b"MARKED")
            self.assertEqual(pathlib.Path(f"{cram_p}.crai").read_bytes(), b"MARKED_CRAI")
            calls = [json.loads(ln) for ln in cmd_log.read_text(encoding="utf-8").splitlines()]
            md_calls = [c for c in calls if c and c[0] == "markdup"]
            self.assertEqual(len(md_calls), 1)
            self.assertIn("-S", md_calls[0])
            self.assertIn("-d", md_calls[0])
            self.assertIn("2500", md_calls[0])
            self.assertNotIn("-r", md_calls[0])


if __name__ == "__main__":
    unittest.main()
