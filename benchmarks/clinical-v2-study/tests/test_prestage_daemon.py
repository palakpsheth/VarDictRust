#!/usr/bin/env python3
"""Red-Green TDD unit tests for benchmarks/clinical-v2-study/scripts/prestage_tier0_and_a1.py."""

import datetime
import gzip
import hashlib
import http.server
import importlib.util
import json
import pathlib
import socketserver
import subprocess
import tempfile
import threading
import unittest
from unittest import mock

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
SCRIPT_PATH = STUDY_DIR / "scripts" / "prestage_tier0_and_a1.py"


def load_prestage_module():
    if not SCRIPT_PATH.exists():
        raise FileNotFoundError(f"Missing implementation script: {SCRIPT_PATH}")
    spec = importlib.util.spec_from_file_location("prestage_tier0_and_a1", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class _QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, format, *args):  # noqa: A002
        pass


class _ReusableTCPServer(socketserver.ThreadingMixIn, http.server.HTTPServer):
    allow_reuse_address = True
    daemon_threads = True


class TestPrestageDaemon(unittest.TestCase):
    def setUp(self):
        self.mod = load_prestage_module()

    def test_blackout_window_detection_and_sleep_seconds(self):
        # Window is 03:35 -> 05:20 local time
        in_win, wait_s = self.mod.compute_blackout_sleep(datetime.datetime(2026, 11, 29, 3, 35, 0))
        self.assertTrue(in_win)
        self.assertEqual(wait_s, (1 * 60 + 45) * 60)

        in_win2, wait_s2 = self.mod.compute_blackout_sleep(datetime.datetime(2026, 11, 29, 5, 19, 30))
        self.assertTrue(in_win2)
        self.assertEqual(wait_s2, 30)

        out_before, w_b = self.mod.compute_blackout_sleep(datetime.datetime(2026, 11, 29, 3, 34, 59))
        self.assertFalse(out_before)
        self.assertEqual(w_b, 0)

        out_after, w_a = self.mod.compute_blackout_sleep(datetime.datetime(2026, 11, 29, 5, 20, 0))
        self.assertFalse(out_after)
        self.assertEqual(w_a, 0)

    def test_disk_and_mem_headroom_gate_pauses_below_floor(self):
        ok_low_disk, reason = self.mod.evaluate_headroom(
            free_disk_bytes=int(340 * 1024**3),
            avail_mem_bytes=int(8 * 1024**3),
            est_item_bytes=int(5 * 1024**3),
            min_free_gb=350.0,
            min_avail_mem_gb=3.0,
        )
        self.assertFalse(ok_low_disk)
        self.assertIn("DISK", reason)

        ok_low_mem, reason_mem = self.mod.evaluate_headroom(
            free_disk_bytes=int(800 * 1024**3),
            avail_mem_bytes=int(1.5 * 1024**3),
            est_item_bytes=int(1 * 1024**3),
            min_free_gb=350.0,
            min_avail_mem_gb=3.0,
        )
        self.assertFalse(ok_low_mem)
        self.assertIn("MEM", reason_mem)

        ok_good, reason_ok = self.mod.evaluate_headroom(
            free_disk_bytes=int(800 * 1024**3),
            avail_mem_bytes=int(8 * 1024**3),
            est_item_bytes=int(10 * 1024**3),
            min_free_gb=350.0,
            min_avail_mem_gb=3.0,
        )
        self.assertTrue(ok_good)
        self.assertEqual(reason_ok, "OK")

    def test_single_instance_flock_blocks_second_worker(self):
        with tempfile.TemporaryDirectory() as td:
            lock_file = pathlib.Path(td) / "prestage.lock"
            with self.mod.SingleInstanceLock(lock_file):
                with self.assertRaises(self.mod.AlreadyRunningError):
                    with self.mod.SingleInstanceLock(lock_file):
                        pass

    def test_wave_p0_symlink_and_http_md5_and_bam_to_cram_end_to_end(self):
        # Use real git-tracked sequencing BAM + FASTA from VarDictJava integration corpus
        real_bam = REPO_ROOT / "VarDictJava/tests/integration/resources/tumor.bam"
        real_fa = REPO_ROOT / "VarDictJava/tests/integration/resources/hg19_chr7_140419127_140624564.fa"
        if not real_bam.exists() or not real_fa.exists():
            # Fallback lookup across tracked integration resources
            bams = sorted((REPO_ROOT / "VarDictJava").rglob("*.bam"))
            fas = sorted((REPO_ROOT / "VarDictJava").rglob("*.fa")) + sorted((REPO_ROOT / "fixtures").rglob("*.fa"))
            self.assertTrue(bams and fas, "Expected real git-tracked BAM and FASTA in repo")
            real_bam, real_fa = bams[0], fas[0]

        with tempfile.TemporaryDirectory() as serve_dir, tempfile.TemporaryDirectory() as cache_td:
            serve_root = pathlib.Path(serve_dir)
            cache_dir = pathlib.Path(cache_td)

            # Prepare gzipped VCF payload with real MD5
            gz_path = serve_root / "sample_truth.vcf.gz"
            payload_vcf = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            with gzip.open(gz_path, "wb") as gf:
                gf.write(payload_vcf)
            good_md5 = hashlib.md5(gz_path.read_bytes()).hexdigest()

            # Prepare self-consistent BAM + matching FASTA for bam_to_cram check
            local_fa = serve_root / "ref.fa"
            hdr = subprocess.check_output(["samtools", "view", "-H", str(real_bam)], text=True)
            sq_chrom, sq_len = "chr1", 5000
            for line in hdr.splitlines():
                if line.startswith("@SQ"):
                    parts = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
                    sq_chrom = parts["SN"]
                    sq_len = min(max(int(parts["LN"]), 2000), 250000)
                    break
            # Build matching ref sequence for first read slice or header contig
            reads_sam = subprocess.check_output(["samtools", "view", str(real_bam)], text=True).splitlines()
            max_end = sq_len
            for rline in reads_sam[:25]:
                cols = rline.split("\t")
                if cols[2] == sq_chrom:
                    max_end = max(max_end, int(cols[3]) + len(cols[9]) + 500)
            local_fa.write_text(f">{sq_chrom}\n" + ("A" * max_end) + "\n")
            subprocess.check_call(["samtools", "faidx", str(local_fa)])

            subset_sam = serve_root / "subset.sam"
            kept_hdr = [l for l in hdr.splitlines() if not l.startswith("@SQ") or f"SN:{sq_chrom}\t" in l or l.endswith(f"SN:{sq_chrom}")]
            kept_reads = [l for l in reads_sam[:10] if l.split("\t")[2] == sq_chrom]
            subset_sam.write_text("\n".join(kept_hdr + kept_reads) + "\n")
            served_bam = serve_root / "served.bam"
            subprocess.check_call(["samtools", "view", "-b", "-o", str(served_bam), str(subset_sam)])

            handler = lambda *a, **kw: _QuietHandler(*a, directory=str(serve_root), **kw)
            with _ReusableTCPServer(("127.0.0.1", 0), handler) as httpd:
                port = httpd.server_address[1]
                t = threading.Thread(target=httpd.serve_forever, daemon=True)
                t.start()
                base = f"http://127.0.0.1:{port}"

                manifest = {
                    "schema_version": 1,
                    "min_free_gb": 0.001,
                    "blackout_window_local": {"start": "03:35", "end": "05:20"},
                    "items": [
                        {
                            "id": "P0_symlink_bam",
                            "wave": "P0",
                            "kind": "symlink",
                            "source_path": str(real_bam),
                            "dest": "a1_local/real_tumor.bam",
                            "est_bytes": 0,
                        },
                        {
                            "id": "P1_bad_md5_vcf",
                            "wave": "P1",
                            "kind": "http",
                            "url": f"{base}/sample_truth.vcf.gz",
                            "dest": "static/truth/bad.vcf.gz",
                            "md5": "0" * 32,
                            "est_bytes": gz_path.stat().st_size,
                        },
                        {
                            "id": "P1_good_md5_vcf",
                            "wave": "P1",
                            "kind": "http",
                            "url": f"{base}/sample_truth.vcf.gz",
                            "dest": "static/truth/good.vcf.gz",
                            "md5": good_md5,
                            "est_bytes": gz_path.stat().st_size,
                        },
                        {
                            "id": "P2_stream_cram",
                            "wave": "P2",
                            "kind": "bam_to_cram",
                            "url": f"{base}/served.bam",
                            "ref_fasta": str(local_fa),
                            "dest": "a1_cram/streamed.cram",
                            "est_bytes": served_bam.stat().st_size,
                        },
                    ],
                }
                manifest_path = cache_dir / "manifest.json"
                manifest_path.write_text(json.dumps(manifest))

                summary = self.mod.run_prestage_worker(
                    cache_dir=cache_dir,
                    manifest_path=manifest_path,
                    min_free_gb=0.001,
                    min_avail_mem_gb=0.01,
                    max_rate_mbps=25,
                    ignore_blackout=True,
                )
                httpd.shutdown()

            self.assertTrue((cache_dir / "a1_local/real_tumor.bam").is_symlink())
            self.assertFalse((cache_dir / "static/truth/bad.vcf.gz").exists())
            self.assertTrue((cache_dir / "static/truth/good.vcf.gz").exists())
            self.assertTrue((cache_dir / "a1_cram/streamed.cram").exists())
            self.assertTrue((cache_dir / "a1_cram/streamed.cram.crai").exists())
            subprocess.check_call(["samtools", "quickcheck", str(cache_dir / "a1_cram/streamed.cram")])
            self.assertEqual(summary["completed"], 3)
            self.assertEqual(summary["failed"], 1)

    def test_production_manifest_schema_and_pure_stdlib_imports(self):
        import ast
        import sys

        tree = ast.parse(SCRIPT_PATH.read_text(encoding="utf-8"))
        stdlib = getattr(sys, "stdlib_module_names", set())
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    root_mod = alias.name.split(".")[0]
                    if stdlib:
                        self.assertIn(root_mod, stdlib)
            elif isinstance(node, ast.ImportFrom) and node.module:
                root_mod = node.module.split(".")[0]
                if stdlib:
                    self.assertIn(root_mod, stdlib)

        manifest_path = STUDY_DIR / "config" / "prestage_a1_manifest.json"
        self.assertTrue(manifest_path.exists(), f"Missing {manifest_path}")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        items = manifest["items"]
        self.assertGreaterEqual(len(items), 150)
        ids = [it["id"] for it in items]
        dests = [it["dest"] for it in items]
        self.assertEqual(len(ids), len(set(ids)), "Duplicate item IDs in manifest")
        self.assertEqual(len(dests), len(set(dests)), "Duplicate dest paths in manifest")
        waves = {it["wave"] for it in items}
        self.assertEqual(waves, {"P0", "P1", "P2", "P3", "P4"})
        total_gb = sum(int(it.get("est_bytes") or 0) for it in items) / 1024**3
        self.assertLessEqual(total_gb, 558.0)

    def test_download_http_cleans_stale_aria2_part_before_curl_fallback(self):
        with tempfile.TemporaryDirectory() as td:
            part_path = pathlib.Path(td) / "item__sample.fastq.gz.part"
            aria2_ctrl = pathlib.Path(str(part_path) + ".aria2")
            calls = []

            def fake_run(cmd, **kwargs):
                calls.append(list(cmd))
                if cmd[0].endswith("aria2c"):
                    part_path.write_bytes(b"CORRUPT_SPARSE_PARTIAL")
                    aria2_ctrl.write_bytes(b"ARIA2_CONTROL_STATE")
                    return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="aria2 transient error")
                self.assertEqual(cmd[0], "curl")
                self.assertFalse(part_path.exists(), "Stale .part must be unlinked before curl fallback")
                self.assertFalse(aria2_ctrl.exists(), "Stale .part.aria2 must be unlinked before curl fallback")
                self.assertNotIn("-C", cmd, "curl fallback after failed aria2c must start clean without -C resume")
                part_path.write_bytes(b"\x1f\x8bCLEAN_CURL_PAYLOAD")
                return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

            with mock.patch.object(self.mod.shutil, "which", return_value="/usr/bin/aria2c"), mock.patch.object(
                self.mod.subprocess, "run", side_effect=fake_run
            ):
                ok, msg = self.mod._download_http(
                    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/sample.fastq.gz",
                    part_path,
                    max_rate_mbps=25,
                )

            self.assertTrue(ok, msg)
            self.assertEqual(len(calls), 2)
            self.assertEqual(part_path.read_bytes(), b"\x1f\x8bCLEAN_CURL_PAYLOAD")
            self.assertFalse(aria2_ctrl.exists())

    def test_download_http_falls_back_to_ebi_ftp_on_http_403(self):
        with tempfile.TemporaryDirectory() as td:
            part_path = pathlib.Path(td) / "C18_SRR6109259_1.fastq.gz.part"
            aria2_ctrl = pathlib.Path(str(part_path) + ".aria2")
            calls = []
            sleeps = []

            def fake_run(cmd, **kwargs):
                calls.append(list(cmd))
                if cmd[0].endswith("aria2c"):
                    part_path.write_bytes(b"ARIA2_403_STUB")
                    aria2_ctrl.write_bytes(b"CTRL")
                    return subprocess.CompletedProcess(cmd, 22, stdout="", stderr="HTTP 403")
                url_arg = cmd[-1]
                if url_arg.startswith("http://ftp.sra.ebi.ac.uk/"):
                    part_path.write_bytes(b"HTTP_403_PARTIAL")
                    return subprocess.CompletedProcess(
                        cmd,
                        22,
                        stdout="",
                        stderr="curl: (22) The requested URL returned error: 403",
                    )
                self.assertTrue(url_arg.startswith("ftp://ftp.sra.ebi.ac.uk/"), f"Expected ftp:// URL, got {url_arg}")
                self.assertIn("--ftp-pasv", cmd)
                self.assertFalse(part_path.exists(), "Partial HTTP file must be cleaned before FTP retry")
                part_path.write_bytes(b"\x1f\x8bVALID_FTP_FASTQ")
                return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

            with mock.patch.object(self.mod.shutil, "which", return_value="/usr/bin/aria2c"), mock.patch.object(
                self.mod.subprocess, "run", side_effect=fake_run
            ), mock.patch.object(self.mod.time, "sleep", side_effect=sleeps.append):
                ok, msg = self.mod._download_http(
                    "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR610/009/SRR6109259/SRR6109259_1.fastq.gz",
                    part_path,
                    max_rate_mbps=25,
                    ena_pause_sec=2.0,
                )

            self.assertTrue(ok, msg)
            self.assertIn("ftp", msg.lower())
            self.assertEqual(sleeps, [2.0, 30.0])
            self.assertEqual(part_path.read_bytes(), b"\x1f\x8bVALID_FTP_FASTQ")


if __name__ == "__main__":
    unittest.main()
