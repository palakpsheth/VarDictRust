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
import unittest

ROOT_DIR = pathlib.Path(__file__).resolve().parent.parent.parent
HARNESS_DIR = ROOT_DIR / "harness"
if str(HARNESS_DIR) not in sys.path:
    sys.path.insert(0, str(HARNESS_DIR))

import verify_public_data as vpd  # noqa: E402


class TestRatchetGate(unittest.TestCase):
    def test_empty_ratchet_cells_still_checked(self):
        """--suite all must not skip the RWD ratchet just because zero live cells were recorded."""
        self.assertTrue(vpd.ratchet_required(False, {}, "all"))
        self.assertFalse(vpd.ratchet_required(True, {}, "all"))
        self.assertFalse(vpd.ratchet_required(False, {}, "wave4"))
        self.assertTrue(vpd.ratchet_required(False, {"cell": {}}, "wave4"))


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


if __name__ == "__main__":
    unittest.main()
