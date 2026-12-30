#!/usr/bin/env python3
"""
harness/tests/test_confusion_ratchet.py

Unit and end-to-end tests for the permanent two-tier 4-quadrant clinical
confusion-matrix monotonicity ratchet (`harness/confusion_ratchet.py`).
Pure Python 3 standard library only (zero PyPI dependencies).
"""

from __future__ import annotations

import copy
import gzip
import json
import os
import pathlib
import subprocess
import sys
import tempfile
import unittest

ROOT_DIR = pathlib.Path(__file__).resolve().parent.parent.parent
HARNESS_DIR = ROOT_DIR / "harness"
if str(HARNESS_DIR) not in sys.path:
    sys.path.insert(0, str(HARNESS_DIR))

import confusion_ratchet as cr  # noqa: E402


def _make_sample_ratchet(tier: str = "portable") -> dict:
    sha_a = "a" * 64
    sha_b = "b" * 64
    return {
        "schema_version": cr.SCHEMA_VERSION,
        "tier": tier,
        "cells": {
            "cohort_a_vj": {
                "cohort": "cohort_a",
                "mode": "simple",
                "compat_tier": "vardictjava",
                "lock_policy": "exact",
                "cell_kind": "truth",
                "input_sha256": {"cohort_a/eval.bed": sha_a},
                "quadrants": {
                    "tp_baseline": 100,
                    "tp_call": 100,
                    "fp": 5,
                    "fn": 10,
                    "tn_bases": 10000,
                    "tn_sites": 10000,
                },
            },
            "cohort_a_v12": {
                "cohort": "cohort_a",
                "mode": "simple",
                "compat_tier": "v1.2",
                "lock_policy": "exact",
                "cell_kind": "truth",
                "input_sha256": {"cohort_a/eval.bed": sha_a},
                "quadrants": {
                    "tp_baseline": 105,
                    "tp_call": 105,
                    "fp": 2,
                    "fn": 5,
                    "tn_bases": 10003,
                    "tn_sites": 10003,
                },
            },
            "cohort_a_v13": {
                "cohort": "cohort_a",
                "mode": "preset:hifi",
                "compat_tier": "off",
                "lock_policy": "monotonic",
                "cell_kind": "truth",
                "input_sha256": {"cohort_a/eval.bed": sha_a},
                "quadrants": {
                    "tp_baseline": 108,
                    "tp_call": 108,
                    "fp": 1,
                    "fn": 2,
                    "tn_bases": 10004,
                    "tn_sites": 10004,
                    "phased_tp": 95,
                },
            },
            "wt_blank_v13": {
                "cohort": "wt_blank",
                "mode": "preset:ctdna",
                "compat_tier": "off",
                "lock_policy": "monotonic",
                "cell_kind": "wt_negative_control",
                "input_sha256": {"wt_blank/panel.bed": sha_b},
                "quadrants": {
                    "tp_baseline": 0,
                    "tp_call": 0,
                    "fp": 0,
                    "fn": 0,
                    "fp_hotspot_wt": 0,
                    "tn_bases": 5000,
                    "tn_sites": 12,
                    "tn_hotspot_loci": 12,
                },
            },
        },
    }


def _git(repo: pathlib.Path, *args: str) -> str:
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    res = subprocess.run(
        ["git", "-C", str(repo), *args],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    return res.stdout.strip()


class TestConfusionRatchet(unittest.TestCase):
    def test_schema_validation_enforces_tier_lock_and_wt_invariants(self):
        valid = _make_sample_ratchet("portable")
        self.assertEqual(cr.validate_ratchet_schema(valid), [])

        # Frozen tier (`v1.2`) cannot use `monotonic`
        bad_frozen = copy.deepcopy(valid)
        bad_frozen["cells"]["cohort_a_v12"]["lock_policy"] = "monotonic"
        errs = cr.validate_ratchet_schema(bad_frozen)
        self.assertTrue(any("frozen tier 'v1.2' MUST set lock_policy='exact'" in e for e in errs), errs)

        # Active tier (`off`) cannot use `exact`
        bad_active = copy.deepcopy(valid)
        bad_active["cells"]["cohort_a_v13"]["lock_policy"] = "exact"
        errs = cr.validate_ratchet_schema(bad_active)
        self.assertTrue(any("active tier 'off' MUST set lock_policy='monotonic'" in e for e in errs), errs)

        # Bad SHA-256 rejected
        bad_sha = copy.deepcopy(valid)
        bad_sha["cells"]["cohort_a_vj"]["input_sha256"]["cohort_a/eval.bed"] = "not-a-sha"
        errs = cr.validate_ratchet_schema(bad_sha)
        self.assertTrue(any("invalid SHA-256" in e for e in errs), errs)

        # WT negative control with fp_hotspot_wt > 0 rejected
        bad_wt = copy.deepcopy(valid)
        bad_wt["cells"]["wt_blank_v13"]["quadrants"]["fp_hotspot_wt"] = 1
        errs = cr.validate_ratchet_schema(bad_wt)
        self.assertTrue(any("fp_hotspot_wt == 0" in e for e in errs), errs)

    def test_exact_vs_monotonic_cell_checks(self):
        ratchet = _make_sample_ratchet("rwd_clinical")

        # Frozen tier rejects both improvement and regression
        frozen_cell = ratchet["cells"]["cohort_a_v12"]
        obs_same = copy.deepcopy(frozen_cell)
        self.assertEqual(cr.check_cell_against_ratchet("cohort_a_v12", frozen_cell, obs_same), [])

        obs_drift = copy.deepcopy(frozen_cell)
        obs_drift["quadrants"]["tp_baseline"] = 106
        errs = cr.check_cell_against_ratchet("cohort_a_v12", frozen_cell, obs_drift)
        self.assertTrue(any("drifted" in e for e in errs), errs)

        # Active monotonic tier accepts strictly better 4 quadrants (TP↑, FP↓, FN↓, TN↑, phased_tp↑)
        active_cell = ratchet["cells"]["cohort_a_v13"]
        obs_better = copy.deepcopy(active_cell)
        obs_better["quadrants"]["tp_baseline"] = 110
        obs_better["quadrants"]["tp_call"] = 110
        obs_better["quadrants"]["fp"] = 0
        obs_better["quadrants"]["fn"] = 0
        obs_better["quadrants"]["tn_bases"] = 10005
        obs_better["quadrants"]["tn_sites"] = 10005
        obs_better["quadrants"]["phased_tp"] = 99
        self.assertEqual(cr.check_cell_against_ratchet("cohort_a_v13", active_cell, obs_better), [])

        # Regressing any single quadrant fails
        for qk, bad_val in (
            ("tp_baseline", 107),
            ("tp_call", 107),
            ("fp", 2),
            ("fn", 3),
            ("tn_bases", 10003),
            ("tn_sites", 10003),
            ("phased_tp", 94),
        ):
            obs_reg = copy.deepcopy(active_cell)
            obs_reg["quadrants"][qk] = bad_val
            errs = cr.check_cell_against_ratchet("cohort_a_v13", active_cell, obs_reg)
            self.assertTrue(any("REGRESSED" in e and qk in e for e in errs), f"Expected regression for {qk}: {errs}")

        # Input SHA-256 mismatch fails
        obs_bad_sha = copy.deepcopy(active_cell)
        obs_bad_sha["input_sha256"]["cohort_a/eval.bed"] = "c" * 64
        errs = cr.check_cell_against_ratchet("cohort_a_v13", active_cell, obs_bad_sha)
        self.assertTrue(any("input_sha256 mismatch" in e for e in errs), errs)

    def test_tighten_one_way_only(self):
        ratchet = _make_sample_ratchet("rwd_clinical")

        # Improved active cell tightens cleanly
        obs_better = {
            "cohort_a_v13": copy.deepcopy(ratchet["cells"]["cohort_a_v13"]),
        }
        obs_better["cohort_a_v13"]["quadrants"]["tp_baseline"] = 109
        obs_better["cohort_a_v13"]["quadrants"]["fp"] = 0
        obs_better["cohort_a_v13"]["quadrants"]["fn"] = 1
        obs_better["cohort_a_v13"]["quadrants"]["tn_bases"] = 10005
        obs_better["cohort_a_v13"]["quadrants"]["phased_tp"] = 97
        updated, changes, errs = cr.tighten_ratchet_data(ratchet, obs_better)
        self.assertEqual(errs, [])
        self.assertEqual(len(changes), 5)
        self.assertEqual(updated["cells"]["cohort_a_v13"]["quadrants"]["tp_baseline"], 109)
        self.assertEqual(updated["cells"]["cohort_a_v13"]["quadrants"]["fp"], 0)
        self.assertEqual(updated["cells"]["cohort_a_v13"]["quadrants"]["phased_tp"], 97)

        # Attempting to loosen even one quadrant (e.g., FP 1 -> 2) is refused
        obs_loosen = {
            "cohort_a_v13": copy.deepcopy(ratchet["cells"]["cohort_a_v13"]),
        }
        obs_loosen["cohort_a_v13"]["quadrants"]["tp_baseline"] = 110
        obs_loosen["cohort_a_v13"]["quadrants"]["fp"] = 2
        _, _, errs = cr.tighten_ratchet_data(ratchet, obs_loosen)
        self.assertTrue(any("REGRESSED" in e and "fp" in e for e in errs), errs)

        # Attempting to mutate a frozen tier is refused
        obs_frozen_mut = {
            "cohort_a_vj": copy.deepcopy(ratchet["cells"]["cohort_a_vj"]),
        }
        obs_frozen_mut["cohort_a_vj"]["quadrants"]["fp"] = 4
        _, _, errs = cr.tighten_ratchet_data(ratchet, obs_frozen_mut)
        self.assertTrue(any("drifted" in e for e in errs), errs)

    def test_compute_rtg_and_wt_blank_quadrants_interval_math(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            td = pathlib.Path(tmpdir)
            bed = td / "eval.bed"
            # Overlapping BED rows: [0, 100) U [50, 150) => 150 bp; chr2 [10, 60) => 50 bp; total = 200 bp
            bed.write_text("chr1\t0\t100\nchr1\t50\t150\nchr2\t10\t60\n", encoding="utf-8")

            truth_gz = td / "truth.vcf.gz"
            with gzip.open(truth_gz, "wt", encoding="utf-8") as fh:
                fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                # 1-bp SNV at chr1:10 (0-based [9, 10)) inside BED => 1 bp
                fh.write("chr1\t10\t.\tA\tG\t.\tPASS\t.\n")
                # 5-bp deletion at chr1:20 (0-based [19, 24)) inside BED => 5 bp
                fh.write("chr1\t20\t.\tACGTA\tA\t.\tPASS\t.\n")
                # Outside BED at chr1:500 => 0 bp
                fh.write("chr1\t500\t.\tC\tT\t.\tPASS\t.\n")

            rtg_dir = td / "rtg_out"
            rtg_dir.mkdir()
            (rtg_dir / "summary.txt").write_text(
                "Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
                "---------------------------------------------------------------------------------------------------\n"
                "     None                  2              2          1          0     0.6667       1.0000     0.8000\n",
                encoding="utf-8",
            )
            with gzip.open(rtg_dir / "fp.vcf.gz", "wt", encoding="utf-8") as fh:
                fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                # 3-bp FP deletion at chr2:20 ([19, 22)) inside BED => 3 bp
                fh.write("chr2\t20\t.\tTTT\tT\t.\tPASS\t.\n")

            res = cr.compute_rtg_quadrants(rtg_dir, truth_gz, bed, phased_tp=2)
            self.assertEqual(res["eval_bed_bases"], 200)
            self.assertEqual(res["truth_ref_bases"], 6)
            self.assertEqual(res["fp_ref_span"], 3)
            self.assertEqual(
                res["quadrants"],
                {
                    "tp_baseline": 2,
                    "tp_call": 2,
                    "fp": 1,
                    "fn": 0,
                    "tn_bases": (200 - 6) - 3,
                    "tn_sites": (200 - 6) - 1,
                    "phased_tp": 2,
                },
            )

            wt_res = cr.compute_wt_blank_quadrants(
                bed,
                fp_records=[("chr1", 30, "AC", "A")],
                fp_hotspot_wt=0,
                total_control_loci=25,
            )
            self.assertEqual(wt_res["eval_bed_bases"], 200)
            self.assertEqual(wt_res["fp_ref_span"], 2)
            self.assertEqual(wt_res["quadrants"]["tn_bases"], 198)
            self.assertEqual(wt_res["quadrants"]["tn_sites"], 24)
            self.assertEqual(wt_res["quadrants"]["tn_hotspot_loci"], 25)
            self.assertEqual(wt_res["quadrants"]["fp_hotspot_wt"], 0)

            # Verify overlapping T ∩ F bases are NOT double-counted in compute_rtg_quadrants
            with gzip.open(rtg_dir / "fp.vcf.gz", "wt", encoding="utf-8") as fh:
                fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                # Overlaps truth chr1:20 ACGTA [19, 24) on bases [22, 24) plus 1 new base [24, 25)
                fh.write("chr1\t23\t.\tCCC\tC\t.\tPASS\t.\n")
            ov = cr.compute_rtg_quadrants(rtg_dir, truth_gz, bed, phased_tp=2)
            self.assertEqual(ov["truth_ref_bases"], 6)
            self.assertEqual(ov["fp_ref_span"], 3)
            # Union of truth (6 bp) and FP (3 bp with 2 bp overlap) = 7 bp -> tn_bases = 200 - 7 = 193
            self.assertEqual(ov["quadrants"]["tn_bases"], 193)

            # Verify _eval_portable_truth_cell uses interval union on overlapping truth & FP alleles
            port_ov = cr._eval_portable_truth_cell(
                called_pass={
                    ("1", 10, "GTAT", "G"): [],
                    ("1", 13, "T", "A"): [],
                    ("1", 12, "AT", "A"): [],  # FP overlapping truth [9,13)
                },
                truth_keys={("1", 10, "GTAT", "G"), ("1", 13, "T", "A")},
                eval_bed_bases=100,
            )
            # Truth union [9,13) ∪ [12,13) = 4 bp (not 5); FP [11,13) lies inside truth -> union = 4 bp
            self.assertEqual(port_ov["truth_ref_bases"], 4)
            self.assertEqual(port_ov["quadrants"]["tn_bases"], 96)

    def test_verify_git_monotonic_initial_seed_and_anti_tamper(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            repo = pathlib.Path(tmpdir) / "repo"
            repo.mkdir()
            _git(repo, "init", "-q", "-b", "main")
            _git(repo, "config", "user.email", "ci@vardictrust.local")
            _git(repo, "config", "user.name", "VarDictRust CI")

            (repo / "golden").mkdir(parents=True)
            (repo / "golden" / "PROVENANCE").write_text("# Provenance log\n", encoding="utf-8")
            _git(repo, "add", "golden/PROVENANCE")
            _git(repo, "commit", "-qm", "base without ratchets")

            # 1) Initial seed (ratchet files absent in base ref `main`) -> PASS with schema validation
            r_dir = repo / "harness" / "ratchets"
            r_dir.mkdir(parents=True)
            p_data = _make_sample_ratchet("portable")
            r_data = _make_sample_ratchet("rwd_clinical")
            p_path = r_dir / "portable_confusion_ratchet.json"
            r_path = r_dir / "rwd_clinical_confusion_ratchet.json"
            p_path.write_text(json.dumps(p_data, indent=2) + "\n", encoding="utf-8")
            r_path.write_text(json.dumps(r_data, indent=2) + "\n", encoding="utf-8")

            rc_init = cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"])
            self.assertEqual(rc_init, 0, "Initial seed before base has ratchets must pass")

            # Commit baseline ratchets onto `main`, then branch for anti-tamper tests
            _git(repo, "add", "harness/ratchets")
            _git(repo, "commit", "-qm", "seed ratchets")
            _git(repo, "checkout", "-qb", "feature")

            # 2) Tightening active tier (`off` TP↑, FP↓, FN↓, TN↑) -> PASS
            r_tight = copy.deepcopy(r_data)
            r_tight["cells"]["cohort_a_v13"]["quadrants"]["tp_baseline"] = 109
            r_tight["cells"]["cohort_a_v13"]["quadrants"]["fp"] = 0
            r_tight["cells"]["cohort_a_v13"]["quadrants"]["fn"] = 1
            r_tight["cells"]["cohort_a_v13"]["quadrants"]["tn_bases"] = 10005
            r_path.write_text(json.dumps(r_tight, indent=2) + "\n", encoding="utf-8")
            self.assertEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 3) Loosening ANY active quadrant without input_sha256 change -> FAIL
            for qk, bad_v in (("tp_baseline", 107), ("fp", 2), ("fn", 3), ("tn_bases", 10003), ("phased_tp", 94)):
                r_bad = copy.deepcopy(r_data)
                r_bad["cells"]["cohort_a_v13"]["quadrants"][qk] = bad_v
                r_path.write_text(json.dumps(r_bad, indent=2) + "\n", encoding="utf-8")
                rc = cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"])
                self.assertNotEqual(rc, 0, f"Anti-tamper failed to catch loosened {qk}")

            # 4) Mutating frozen tier (`v1.2`) without input_sha256 change -> FAIL
            r_froz = copy.deepcopy(r_data)
            r_froz["cells"]["cohort_a_v12"]["quadrants"]["fp"] = 1
            r_path.write_text(json.dumps(r_froz, indent=2) + "\n", encoding="utf-8")
            self.assertNotEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 5) Changing input_sha256 WITHOUT golden/PROVENANCE note -> FAIL
            new_sha = "f" * 64
            r_new_in = copy.deepcopy(r_data)
            r_new_in["cells"]["cohort_a_v13"]["input_sha256"]["cohort_a/eval.bed"] = new_sha
            r_new_in["cells"]["cohort_a_v13"]["quadrants"]["tp_baseline"] = 90
            r_path.write_text(json.dumps(r_new_in, indent=2) + "\n", encoding="utf-8")
            self.assertNotEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 6) Adding explicit cell ID + new SHA-256 note to golden/PROVENANCE -> PASS
            (repo / "golden" / "PROVENANCE").write_text(
                f"# Provenance log\nUpdated cohort_a_v13 eval.bed sha256={new_sha}\n",
                encoding="utf-8",
            )
            self.assertEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 7) Deleting a cell without same-line retirement note in golden/PROVENANCE -> FAIL
            #    Even when "remove" appears on an UNRELATED line and cell ID appears on another line!
            (repo / "golden" / "PROVENANCE").write_text(
                "# Provenance log\nWe remove stale scratch files periodically.\nNote mentioning wt_blank_v13 in passing.\n",
                encoding="utf-8",
            )
            r_del = copy.deepcopy(r_data)
            del r_del["cells"]["wt_blank_v13"]
            r_path.write_text(json.dumps(r_del, indent=2) + "\n", encoding="utf-8")
            self.assertNotEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 8) Same-line whole-word cell ID + retirement token in golden/PROVENANCE -> PASS
            (repo / "golden" / "PROVENANCE").write_text(
                "# Provenance log\nRetired wt_blank_v13 after panel refresh.\n",
                encoding="utf-8",
            )
            self.assertEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 9) Partial input_sha256 citation (2 changed inputs, only 1 cited) -> FAIL
            sha_a = "e" * 64
            sha_b = "d" * 64
            r_part = copy.deepcopy(r_data)
            r_part["cells"]["cohort_a_v13"]["input_sha256"]["cohort_a/eval.bed"] = sha_a
            r_part["cells"]["cohort_a_v13"]["input_sha256"]["cohort_a/extra.bam"] = sha_b
            r_path.write_text(json.dumps(r_part, indent=2) + "\n", encoding="utf-8")
            (repo / "golden" / "PROVENANCE").write_text(
                f"# Provenance log\nUpdated cohort_a_v13 eval.bed sha256={sha_a}\n",
                encoding="utf-8",
            )
            self.assertNotEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 10) Removed input_sha256 key without provenance citation -> FAIL
            r_rem_in = copy.deepcopy(r_data)
            r_rem_in["cells"]["cohort_a_v13"]["input_sha256"] = {"cohort_a/new.bed": sha_a}
            r_path.write_text(json.dumps(r_rem_in, indent=2) + "\n", encoding="utf-8")
            self.assertNotEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 11) Input SHA bump + lock_policy exact -> monotonic or metadata mutation -> FAIL even with provenance
            r_meta = copy.deepcopy(r_data)
            r_meta["cells"]["cohort_a_v12"]["input_sha256"]["cohort_a/eval.bed"] = sha_a
            r_meta["cells"]["cohort_a_v12"]["compat_tier"] = "off"
            r_meta["cells"]["cohort_a_v12"]["lock_policy"] = "monotonic"
            r_path.write_text(json.dumps(r_meta, indent=2) + "\n", encoding="utf-8")
            (repo / "golden" / "PROVENANCE").write_text(
                f"# Provenance log\nUpdated cohort_a_v12 eval.bed sha256={sha_a}\n",
                encoding="utf-8",
            )
            self.assertNotEqual(cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "main"]), 0)

            # 12) Missing base_ref MUST fail closed (never exit 0 schema-only)
            r_path.write_text(json.dumps(r_data, indent=2) + "\n", encoding="utf-8")
            self.assertNotEqual(
                cr.main(["--repo-root", str(repo), "--verify-git-monotonic", "refs/remotes/origin/nonexistent"]),
                0,
                "--verify-git-monotonic must fail closed when base_ref does not exist",
            )

    def test_observed_input_sha256_and_phased_tp_required(self):
        ratchet = _make_sample_ratchet("rwd_clinical")
        cell = ratchet["cells"]["cohort_a_v13"]
        obs_no_sha = copy.deepcopy(cell)
        del obs_no_sha["input_sha256"]
        errs = cr.check_cell_against_ratchet("cohort_a_v13", cell, obs_no_sha, verify_inputs=True)
        self.assertTrue(any("input_sha256" in e for e in errs), f"Missing input_sha256 must fail: {errs}")

        obs_no_phased = copy.deepcopy(cell)
        obs_no_phased["aardvark_available"] = False
        del obs_no_phased["quadrants"]["phased_tp"]
        errs_ph = cr.check_cell_against_ratchet("cohort_a_v13", cell, obs_no_phased, verify_inputs=True)
        self.assertTrue(any("phased_tp" in e for e in errs_ph), f"Missing phased_tp must fail: {errs_ph}")

    def test_aardvark_phase_summary_tsv_parser(self):
        import verify_public_data as vpd  # noqa: E402

        with tempfile.TemporaryDirectory() as tmpdir:
            tsv = pathlib.Path(tmpdir) / "phase_summary.tsv"
            tsv.write_text(
                "variant_type\tblock_count\tmetric_precision\tmetric_recall\tmetric_f1\n"
                "SNP\t120\t0.9994\t0.9710\t0.9850\n"
                "INDEL\t40\t0.9980\t0.9100\t0.9520\n"
                "ALL\t160\t0.9992\t0.9640\t0.9813\n",
                encoding="utf-8",
            )
            f1_v, pr_v = vpd.parse_aardvark_phase_summary(tsv)
            self.assertAlmostEqual(f1_v, 0.9813)
            self.assertAlmostEqual(pr_v, 0.9992)

            bad_tsv = pathlib.Path(tmpdir) / "missing_all.tsv"
            bad_tsv.write_text(
                "variant_type\tmetric_precision\tmetric_f1\n"
                "SNP\t0.9994\t0.9850\n",
                encoding="utf-8",
            )
            with self.assertRaises(AssertionError):
                vpd.parse_aardvark_phase_summary(bad_tsv)

    def test_committed_portable_ratchet_schema_is_valid(self):
        p_path = ROOT_DIR / cr.PORTABLE_RATCHET_REL
        self.assertTrue(p_path.is_file(), f"Missing committed portable ratchet: {p_path}")
        data = json.loads(p_path.read_text(encoding="utf-8"))
        self.assertEqual(cr.validate_ratchet_schema(data, label=p_path.name), [])
        # Verify all 4 compat tiers are represented and WT negative control enforces fp_hotspot_wt == 0
        tiers = {c["compat_tier"] for c in data["cells"].values()}
        self.assertTrue({"vardictjava", "v1.1", "v1.2", "v1.3"}.issubset(tiers), f"Missing tiers in portable ratchet: {tiers}")
        wt_cells = [c for c in data["cells"].values() if c["cell_kind"] == "wt_negative_control"]
        self.assertGreaterEqual(len(wt_cells), 1, "Portable ratchet must include at least 1 WT negative control")
        for wc in wt_cells:
            self.assertEqual(wc["quadrants"]["fp_hotspot_wt"], 0)

    def test_sv_vcf_ref_intervals_truvari_quadrants_and_require_groups(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            td = pathlib.Path(tmpdir)
            bed_ivs = {"chr1": [(0, 1000)], "chr2": [(0, 500)]}

            truth_vcf = td / "truth_sv.vcf"
            truth_vcf.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                # Symbolic DEL using valid END (1-based 101..=200 => 0-based [100, 200), 100 bp)
                "chr1\t101\tsv1\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=200;SVLEN=-100\n"
                # Hostile multi-valued SVLEN=-120,-80 with missing END => falls back to abs(-120)=120 bp [300, 420)
                "chr1\t301\tsv2\tA\t<DUP:TANDEM>\t.\tPASS\tSVTYPE=DUP;SVLEN=-120,-80\n"
                # Hostile END < POS and SVLEN=. => clamped to [500, 501) (1 bp)
                "chr1\t501\tsv3\tG\t<INV>\t.\tPASS\tEND=400;SVLEN=.\n"
                # BND => 1 bp [10, 11)
                "chr2\t11\tbnd1\tC\tC[chr1:900[\t.\tPASS\tSVTYPE=BND\n",
                encoding="utf-8",
            )
            # Unrelated <50 bp SNV VCF passed as a separate file must NOT pollute Truvari SV quadrants
            snv_noise_vcf = td / "snv_noise.vcf"
            snv_noise_vcf.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "chr1\t800\tsnv1\tA\tG\t.\tPASS\t.\n"
                "chr1\t801\tsnv2\tC\tT\t.\tPASS\t.\n",
                encoding="utf-8",
            )
            tr_dir = td / "truvari"
            tr_dir.mkdir()
            (tr_dir / "summary.json").write_text(
                json.dumps({"TP-base": 1, "TP-comp": 1, "FP": 1, "FN": 3}),
                encoding="utf-8",
            )
            with gzip.open(tr_dir / "tp-base.vcf.gz", "wt", encoding="utf-8") as fh:
                fh.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "chr1\t101\tsv1\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=200;SVLEN=-100\n"
                )
            with gzip.open(tr_dir / "fn.vcf.gz", "wt", encoding="utf-8") as fh:
                fh.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "chr1\t301\tsv2\tA\t<DUP:TANDEM>\t.\tPASS\tSVTYPE=DUP;SVLEN=-120,-80\n"
                    "chr1\t501\tsv3\tG\t<INV>\t.\tPASS\tEND=400;SVLEN=.\n"
                    "chr2\t11\tbnd1\tC\tC[chr1:900[\t.\tPASS\tSVTYPE=BND\n"
                )
            with gzip.open(tr_dir / "fp.vcf.gz", "wt", encoding="utf-8") as fh:
                fh.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    # 10 bp FP DEL inside BED => fp_ref_span=10, tn_bases=1500-(222+10)=1268
                    "chr1\t701\tc2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=710\n"
                    # Outside BED (must be clipped away)
                    "chr1\t2000\tc3\tT\t<DEL>\t.\tPASS\tEND=2500\n"
                )

            ivs = cr.sv_vcf_ref_intervals(truth_vcf, bed_ivs)
            self.assertEqual(ivs["chr1"], [(100, 200), (300, 420), (500, 501)])
            self.assertEqual(ivs["chr2"], [(10, 11)])

            res = cr.compute_truvari_quadrants(tr_dir, truth_vcf, bed_ivs)
            self.assertEqual(res["eval_bed_bases"], 1500)
            self.assertEqual(res["truth_ref_bases"], 222)
            self.assertEqual(res["fp_ref_span"], 10)
            self.assertEqual(res["quadrants"]["tp_baseline"], 1)
            self.assertEqual(res["quadrants"]["tp_call"], 1)
            self.assertEqual(res["quadrants"]["fp"], 1)
            self.assertEqual(res["quadrants"]["fn"], 3)
            self.assertEqual(res["quadrants"]["tn_bases"], 1268)
            self.assertEqual(res["quadrants"]["tn_sites"], 1277)

            # Verify sha256_file_cached persists digests to disk atomically and invalidates
            # in-memory memo on in-place rewrite
            shacache_p = td / ".shacache.json"
            digest = cr.sha256_file_cached(truth_vcf, shacache_path=shacache_p)
            self.assertTrue(shacache_p.is_file())
            persisted = json.loads(shacache_p.read_text(encoding="utf-8"))
            self.assertIn(digest, persisted.values())
            truth_vcf.write_text(
                truth_vcf.read_text(encoding="utf-8") + "# appended comment for rehash\n",
                encoding="utf-8",
            )
            digest2 = cr.sha256_file_cached(truth_vcf, shacache_path=shacache_p)
            self.assertNotEqual(digest, digest2)
            import concurrent.futures

            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
                futs = [
                    pool.submit(cr.sha256_file_cached, truth_vcf, shacache_p)
                    for _ in range(8)
                ]
                self.assertEqual({f.result() for f in futs}, {digest2})

            # Schema + --require-group live_rtg vs live_sv vs all
            fake_repo = td / "repo"
            rdir = fake_repo / "harness" / "ratchets"
            rdir.mkdir(parents=True)
            sha_a = "a" * 64
            ratchet_data = {
                "schema_version": cr.SCHEMA_VERSION,
                "tier": "rwd_clinical",
                "cells": {
                    "rwd_rtg_cell": {
                        "cohort": "c1",
                        "mode": "simple",
                        "compat_tier": "off",
                        "lock_policy": "monotonic",
                        "cell_kind": "truth",
                        "input_sha256": {"in.bam": sha_a},
                        "quadrants": {"tp_baseline": 10, "tp_call": 10, "fp": 1, "fn": 0, "tn_bases": 90, "tn_sites": 90},
                    },
                    "rwd_sv_cell": {
                        "cohort": "c1_sv",
                        "mode": "simple_sv_full",
                        "compat_tier": "off",
                        "lock_policy": "monotonic",
                        "cell_kind": "truth_sv",
                        "input_sha256": {"in.bam": sha_a},
                        "quadrants": dict(res["quadrants"]),
                    },
                },
            }
            self.assertEqual(cr.validate_ratchet_schema(ratchet_data, "sv"), [])
            (rdir / "rwd_clinical_confusion_ratchet.json").write_text(
                json.dumps(ratchet_data), encoding="utf-8"
            )
            obs_only_rtg = td / "obs_rtg.json"
            obs_only_rtg.write_text(
                json.dumps({"cells": {"rwd_rtg_cell": ratchet_data["cells"]["rwd_rtg_cell"]}}),
                encoding="utf-8",
            )
            obs_only_sv = td / "obs_sv.json"
            obs_only_sv.write_text(
                json.dumps({"cells": {"rwd_sv_cell": ratchet_data["cells"]["rwd_sv_cell"]}}),
                encoding="utf-8",
            )
            self.assertEqual(
                cr.main(["--repo-root", str(fake_repo), "--check-rwd", "--observed", str(obs_only_rtg), "--require-group", "live_rtg"]),
                0,
            )
            self.assertEqual(
                cr.main(["--repo-root", str(fake_repo), "--check-rwd", "--observed", str(obs_only_sv), "--require-group", "live_sv"]),
                0,
            )
            self.assertEqual(
                cr.main(["--repo-root", str(fake_repo), "--check-rwd", "--observed", str(obs_only_rtg), "--require-group", "all"]),
                1,
            )
            self.assertEqual(
                cr.main(["--repo-root", str(fake_repo), "--check-rwd", "--observed", str(obs_only_rtg), "--require-group", "live_sv"]),
                1,
            )

    def test_security_hardening_vdr_bin_and_path_validation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            td = pathlib.Path(tmpdir)
            good_bin = td / "vardictrust"
            good_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            good_bin.chmod(0o755)

            versioned_bin = td / "vardictrust-1.3.0"
            versioned_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            versioned_bin.chmod(0o755)
            versioned_link = td / "bin_link"
            versioned_link.mkdir()
            (versioned_link / "vardictrust").symlink_to(versioned_bin)

            bad_name_bin = td / "evil_sh"
            bad_name_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            bad_name_bin.chmod(0o755)
            bad_link = versioned_link / "vardictrust-bad"
            bad_link.symlink_to(bad_name_bin)

            conda_dir = td / "conda_env"
            conda_bin_dir = conda_dir / "bin"
            conda_bin_dir.mkdir(parents=True)
            conda_bin = conda_bin_dir / "vardictrust"
            conda_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            conda_bin.chmod(0o755)

            fancy_dir = td / "josé_dir (1) [v2] #1"
            fancy_dir.mkdir()
            fancy_bin = fancy_dir / "vardictrust"
            fancy_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fancy_bin.chmod(0o755)

            saved_env = {
                k: os.environ.get(k)
                for k in ("VARDICTRUST_BIN", "VARDICT_BIN", "CARGO_TARGET_DIR", "CONDA_PREFIX")
            }
            orig_cwd = os.getcwd()
            try:
                os.environ.pop("VARDICT_BIN", None)
                os.environ["VARDICTRUST_BIN"] = str(good_bin)
                resolved = cr._resolve_vdr_bin(ROOT_DIR)
                self.assertEqual(resolved, pathlib.Path(os.path.realpath(good_bin)))

                # Versioned symlink vardictrust -> vardictrust-1.3.0 must succeed
                os.environ["VARDICTRUST_BIN"] = str(versioned_link / "vardictrust")
                self.assertEqual(
                    cr._resolve_vdr_bin(ROOT_DIR),
                    pathlib.Path(os.path.realpath(versioned_bin)),
                )

                # Symlink targeting non-vardictrust binary must still be rejected
                os.environ["VARDICTRUST_BIN"] = str(bad_link)
                with self.assertRaises(ValueError):
                    cr._resolve_vdr_bin(ROOT_DIR)

                # Unicode/punctuation parent directory must succeed
                os.environ["VARDICTRUST_BIN"] = str(fancy_bin)
                self.assertEqual(
                    cr._resolve_vdr_bin(ROOT_DIR),
                    pathlib.Path(os.path.realpath(fancy_bin)),
                )

                # Relative CARGO_TARGET_DIR=../shared-target must not crash _resolve_vdr_bin
                sub_cwd = td / "sub"
                sub_cwd.mkdir()
                os.chdir(sub_cwd)
                os.environ["CARGO_TARGET_DIR"] = "../shared-target"
                os.environ["VARDICTRUST_BIN"] = str(good_bin)
                self.assertEqual(
                    cr._resolve_vdr_bin(ROOT_DIR),
                    pathlib.Path(os.path.realpath(good_bin)),
                )

                # Installed binary under $CONDA_PREFIX/bin must succeed
                os.environ["CONDA_PREFIX"] = str(conda_dir)
                os.environ["VARDICTRUST_BIN"] = str(conda_bin)
                self.assertEqual(
                    cr._resolve_vdr_bin(ROOT_DIR),
                    pathlib.Path(os.path.realpath(conda_bin)),
                )

                os.environ["VARDICTRUST_BIN"] = str(bad_name_bin)
                with self.assertRaises(ValueError):
                    cr._resolve_vdr_bin(ROOT_DIR)

                os.environ["VARDICTRUST_BIN"] = "/bin/sh"
                with self.assertRaises(ValueError):
                    cr._resolve_vdr_bin(ROOT_DIR)

                # Parent-relative _sanitize_path and Unicode/punctuation paths must succeed
                self.assertEqual(
                    cr._sanitize_path("../josé_dir (1) [v2] #1", "test"),
                    pathlib.Path(os.path.realpath(fancy_dir)),
                )

                # Git worktree with symlinked VarDictJava and target to main checkout must work
                main_repo = td / "main_repo"
                main_repo.mkdir()
                subprocess.run(["git", "init", "-q"], cwd=main_repo, check=True)
                subprocess.run(["git", "config", "user.email", "t@example.com"], cwd=main_repo, check=True)
                subprocess.run(["git", "config", "user.name", "Test"], cwd=main_repo, check=True)
                (main_repo / "README.md").write_text("hi\n", encoding="utf-8")
                v120_file = main_repo / "fixtures" / "v120" / "v120_real_loci.tsv.gz"
                v120_file.parent.mkdir(parents=True)
                v120_file.write_bytes(b"gz")
                subprocess.run(["git", "add", "."], cwd=main_repo, check=True)
                subprocess.run(["git", "commit", "-q", "-m", "init"], cwd=main_repo, check=True)

                wt_repo = td / "wt_repo"
                subprocess.run(["git", "worktree", "add", "-q", "-b", "wt", str(wt_repo)], cwd=main_repo, check=True)

                # Populate VarDictJava & target in main_repo and symlink into wt_repo
                main_target_bin = main_repo / "target" / "release" / "vardictrust"
                main_target_bin.parent.mkdir(parents=True)
                main_target_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
                main_target_bin.chmod(0o755)
                main_vj_bams = main_repo / "VarDictJava" / "src" / "test" / "resources" / "com" / "astrazeneca" / "vardict" / "integrationtests"
                main_vj_bams.mkdir(parents=True)
                main_fa_dir = main_repo / "VarDictJava" / "testdata" / "fastas"
                main_fa_dir.mkdir(parents=True)
                for fa in ("hg1k.fa", "hg19.fa", "GRCh37.fa"):
                    (main_fa_dir / fa).write_text(">chr1\nACGT\n", encoding="utf-8")

                (wt_repo / "target").symlink_to(main_repo / "target")
                (wt_repo / "VarDictJava").symlink_to(main_repo / "VarDictJava")

                os.environ.pop("VARDICTRUST_BIN", None)
                os.environ.pop("CARGO_TARGET_DIR", None)
                vdr_b, vj_b, fa_d, v120_p = cr._resolve_portable_assets(wt_repo)
                self.assertEqual(vdr_b, pathlib.Path(os.path.realpath(main_target_bin)))
                self.assertEqual(vj_b, pathlib.Path(os.path.realpath(main_vj_bams)))
                self.assertEqual(fa_d, pathlib.Path(os.path.realpath(main_fa_dir)))
                self.assertEqual(v120_p, pathlib.Path(os.path.realpath(wt_repo / "fixtures" / "v120" / "v120_real_loci.tsv.gz")))
            finally:
                os.chdir(orig_cwd)
                for k, v in saved_env.items():
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v

            with self.assertRaises(ValueError):
                cr._safe_subpath(td, "..", "escape.json")
            with self.assertRaises(ValueError):
                cr._sanitize_path("/etc/passwd", "test")
            with self.assertRaises(ValueError):
                cr._sanitize_path("/", "test")

            # Canonicalized _FORBIDDEN_ROOTS (e.g. macOS /etc -> /private/etc) must block canonical target
            private_etc = td / "private_etc"
            private_etc.mkdir()
            (private_etc / "passwd").write_text("root:x:0:0\n", encoding="utf-8")
            sym_etc = td / "sym_etc"
            sym_etc.symlink_to(private_etc)
            orig_forbidden = cr._FORBIDDEN_ROOTS
            try:
                cr._FORBIDDEN_ROOTS = (str(sym_etc),)
                with self.assertRaises(ValueError):
                    cr._sanitize_path(sym_etc / "passwd", "test")
                with self.assertRaises(ValueError):
                    cr._sanitize_path(private_etc / "passwd", "test")
                self.assertTrue(cr._is_forbidden_path(os.path.realpath(private_etc / "bin")))
            finally:
                cr._FORBIDDEN_ROOTS = orig_forbidden


if __name__ == "__main__":
    unittest.main()
