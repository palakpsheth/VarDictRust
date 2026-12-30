#!/usr/bin/env python3
"""
harness/tests/test_verify_public_data.py

Unit tests for harness/verify_public_data.py fail-closed gates:
1. The RWD confusion-matrix ratchet is required for --suite all even with zero live cells.
2. BAM vs CRAM parity compares full VCF rows (FORMAT/sample GT/DP included), not just the first 8 columns.
3. The explicit SV sequence ceiling allows 32,768 bp alleles (32,767 bp SV + anchor) and rejects 32,769 bp.
Python 3 standard library only.
"""

import pathlib
import sys
import tempfile
import unittest

ROOT_DIR = pathlib.Path(__file__).resolve().parent.parent.parent
HARNESS_DIR = ROOT_DIR / "harness"
if str(HARNESS_DIR) not in sys.path:
    sys.path.insert(0, str(HARNESS_DIR))

import verify_public_data as vpd  # noqa: E402


class TestRatchetGate(unittest.TestCase):
    def test_empty_ratchet_cells_still_checked(self):
        """--suite all and sv_ratchet must not skip the RWD ratchet with zero live cells."""
        self.assertTrue(vpd.ratchet_required(False, {}, "all"))
        self.assertTrue(vpd.ratchet_required(False, {}, "sv_ratchet"))
        self.assertFalse(vpd.ratchet_required(True, {}, "all"))
        self.assertFalse(vpd.ratchet_required(False, {}, "wave4"))
        self.assertTrue(vpd.ratchet_required(False, {"cell": {}}, "wave4"))

    def test_resolve_truvari_bin_accepts_file_or_dir(self):
        import os

        saved = os.environ.get("TRUVARI_BIN")
        try:
            with tempfile.TemporaryDirectory() as td:
                tdir = pathlib.Path(td)
                exe = tdir / "truvari"
                exe.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
                exe.chmod(0o755)
                os.environ["TRUVARI_BIN"] = str(exe)
                self.assertEqual(vpd.resolve_truvari_bin(), str(exe))
                os.environ["TRUVARI_BIN"] = str(tdir)
                self.assertEqual(vpd.resolve_truvari_bin(), str(exe))
                os.environ["TRUVARI_BIN"] = str(tdir / "missing_truvari")
                self.assertIsNone(vpd.resolve_truvari_bin())
        finally:
            if saved is None:
                os.environ.pop("TRUVARI_BIN", None)
            else:
                os.environ["TRUVARI_BIN"] = saved


class TestBamCramParity(unittest.TestCase):
    def test_bam_cram_compare_checks_sample_columns(self):
        """A GT/DP difference in the sample columns must be detected, not masked by a [:8] slice."""
        header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"
        bam = [header, "chr1\t10\t.\tA\tT\t50\tPASS\tDP=20\tGT:DP\t0/1:20"]
        cram = [header, "chr1\t10\t.\tA\tT\t50\tPASS\tDP=20\tGT:DP\t0/0:18"]
        self.assertEqual(bam[1].split("\t")[:8], cram[1].split("\t")[:8])
        with self.assertRaises(AssertionError):
            vpd.assert_bam_cram_identical(bam, cram, "synthetic")
        self.assertEqual(
            vpd.assert_bam_cram_identical(bam, list(bam), "synthetic"), [bam[1]]
        )


class TestSvCeiling(unittest.TestCase):
    def test_sv_ceiling_rejects_32769(self):
        """svlen is strictly < 32,768 bp, so a 32,768 bp allele (32,767 SV + anchor) is legal."""
        vpd.check_explicit_sv_ceiling("A", "A" * 32767)
        vpd.check_explicit_sv_ceiling("A", "A" * 32768)
        with self.assertRaises(AssertionError):
            vpd.check_explicit_sv_ceiling("A", "A" * 32769)


class TestOutputPathValidation(unittest.TestCase):
    def test_validate_output_file_arg_blocks_protected_dirs_and_allows_sibling_or_tmp(self):
        with tempfile.TemporaryDirectory() as td:
            base = pathlib.Path(td)
            ev_dir = base / "benchmarks" / "evidence"
            golden_dir = base / "golden"
            sibling_dir = base / "golden2"
            ev_dir.mkdir(parents=True)
            golden_dir.mkdir(parents=True)
            sibling_dir.mkdir(parents=True)
            forbidden = (ev_dir, golden_dir)

            # Direct write inside protected directories is refused.
            with self.assertRaises(ValueError):
                vpd._validate_output_file_arg(str(ev_dir / "out.json"), "--json-summary", forbidden)
            with self.assertRaises(ValueError):
                vpd._validate_output_file_arg(str(golden_dir / "out.json"), "--emit-rwd-ratchet", forbidden)

            # Symlink redirecting into protected directory is refused.
            sym = base / "ev_link"
            sym.symlink_to(ev_dir)
            with self.assertRaises(ValueError):
                vpd._validate_output_file_arg(str(sym / "out.json"), "--json-summary", forbidden)

            # NUL bytes and empty paths are refused.
            with self.assertRaises(ValueError):
                vpd._validate_output_file_arg("", "--json-summary", forbidden)
            with self.assertRaises(ValueError):
                vpd._validate_output_file_arg(str(base / "bad\x00.json"), "--json-summary", forbidden)

            # Sibling prefix directory (`golden2`) and normal temp paths are allowed.
            ok_sib = vpd._validate_output_file_arg(str(sibling_dir / "out.json"), "--json-summary", forbidden)
            self.assertEqual(ok_sib, (sibling_dir / "out.json").resolve())
            ok_tmp = vpd._validate_output_file_arg(str(base / "summary.json"), "--emit-rwd-ratchet", forbidden)
            self.assertEqual(ok_tmp, (base / "summary.json").resolve())


if __name__ == "__main__":
    unittest.main()
