#!/usr/bin/env python3
"""
harness/tests/test_golden_provenance.py

Verifies that:
1. Every file in `golden/` has a `golden/PROVENANCE` entry and every entry
   names a file that exists.
2. Numbers quoted by hand in the documentation agree with the primary
   artifacts (`SHA256SUMS.tsv`, `benchmarks/evidence/*.json`,
   `output/table.rs`), and `harness/sync_evidence_docs.py --check` reports
   each disagreement when a doc value is mutated.
"""

from __future__ import annotations

import pathlib
import re
import shutil
import sys
import tempfile
import unittest

ROOT_DIR = pathlib.Path(__file__).resolve().parent.parent.parent
if str(ROOT_DIR / "harness") not in sys.path:
    sys.path.insert(0, str(ROOT_DIR / "harness"))

import sync_evidence_docs  # noqa: E402

GOLDEN_DIR = ROOT_DIR / "golden"
PROVENANCE = GOLDEN_DIR / "PROVENANCE"


def _expand_braces(token: str) -> list[str]:
    match = re.search(r"\{([^{}]*)\}", token)
    if not match:
        return [token]
    expanded: list[str] = []
    for part in match.group(1).split(","):
        expanded.extend(
            _expand_braces(token[: match.start()] + part + token[match.end() :])
        )
    return expanded


def _provenance_entries() -> list[tuple[str, str]]:
    """Return (header line, expanded path token) pairs.

    The first paragraph of `golden/PROVENANCE` is free-form provenance prose;
    every later paragraph starts, unindented, with the path(s) it documents.
    """
    text = PROVENANCE.read_text(encoding="utf-8")
    paragraphs = re.split(r"\n\s*\n", text.strip("\n"))
    entries: list[tuple[str, str]] = []
    for paragraph in paragraphs[1:]:
        header = paragraph.splitlines()[0]
        if not header.strip():
            continue
        token = header.split()[0]
        for path in _expand_braces(token):
            entries.append((header, path))
    return entries


class TestGoldenProvenance(unittest.TestCase):
    def test_every_golden_file_has_provenance(self):
        self.assertTrue(PROVENANCE.is_file(), "golden/PROVENANCE is missing")
        entries = _provenance_entries()
        covered = {pathlib.Path(path).name for _, path in entries}
        golden_files = sorted(
            p.name
            for p in GOLDEN_DIR.iterdir()
            if p.is_file() and p.name != "PROVENANCE"
        )
        self.assertTrue(golden_files, "golden/ has no tracked artifacts")
        missing = [name for name in golden_files if name not in covered]
        self.assertEqual(
            missing,
            [],
            f"golden files without a PROVENANCE entry: {missing}",
        )
        for header, path in entries:
            candidates = (ROOT_DIR / path, GOLDEN_DIR / path)
            self.assertTrue(
                any(candidate.exists() for candidate in candidates),
                f"PROVENANCE entry names a missing file: {path!r} (header: {header!r})",
            )


class TestDocumentedNumbers(unittest.TestCase):
    def test_doc_numbers_match_artifacts(self):
        errors = sync_evidence_docs.check_doc_numbers(ROOT_DIR)
        self.assertEqual(errors, [], "\n".join(errors))

    def test_checker_detects_mutated_doc_numbers(self):
        with tempfile.TemporaryDirectory() as tmp:
            tpath = pathlib.Path(tmp)
            for rel in sync_evidence_docs.DOC_SURFACES:
                src = ROOT_DIR / rel
                dst = tpath / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst)
            for rel in ("benchmarks/evidence", "benchmarks/gcp-study-v106"):
                shutil.copytree(ROOT_DIR / rel, tpath / rel)
            table_rel = "crates/vardictrust-core/src/output/table.rs"
            (tpath / table_rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT_DIR / table_rel, tpath / table_rel)

            self.assertEqual(sync_evidence_docs.check_doc_numbers(tpath), [])

            mutations = [
                (
                    "docs/validation/omnibus-empirical-validation.md",
                    "7f3fea1ab86cfb084b391ef3da7104fb3f8e39335b7ec3e82e4c0576fa6d6df5",
                    "71fed8c08e0d81dab8ae6644e13a58fda3f96a3f8419ee14d3c6a1db1426b4b2",
                ),
                (
                    "benchmarks/README.md",
                    "**$F_1 = 0.9667$ at optimal QUAL**",
                    "**$F_1 = 0.9667$**",
                ),
                (
                    "docs/validation/omnibus-empirical-validation.md",
                    "`4,977` variants + `16` .var rows (`17/17 PASS`)",
                    "`4,993` variants + `16` .var rows (`17/17 PASS`)",
                ),
                (
                    "docs/testing/test-matrix-and-ci-audit.md",
                    "Somatic 55/61 `*_append`",
                    "Somatic 36/55/61 `*_append`",
                ),
                (
                    "docs/validation/omnibus-empirical-validation.md",
                    "| `N/A` | **`N/A` (timing-only)** | `N/A` |",
                    "| `2,840,119` | **`N/A` (timing-only)** | `N/A` |",
                ),
            ]
            for rel, old, new in mutations:
                path = tpath / rel
                text = path.read_text(encoding="utf-8")
                self.assertIn(old, text, f"mutation anchor missing in {rel}: {old!r}")
                path.write_text(text.replace(old, new, 1), encoding="utf-8")

            errors = "\n".join(sync_evidence_docs.check_doc_numbers(tpath))
            for expected in (
                "GCP ledger row for SHA256SUMS.tsv disagrees with the artifact",
                "optimal-threshold F_1 = 0.9667",
                "attributes 4,993 variants to the extended suite",
                "lists Somatic columns 36/55/61",
                "claims a Chr1 variant count",
            ):
                self.assertIn(expected, errors)

            # A labeled F_1 that matches neither the raw nor the optimal value of
            # the evidence artifact named on its row must still be rejected.
            bench_readme = tpath / "benchmarks/README.md"
            text = bench_readme.read_text(encoding="utf-8")
            self.assertIn("**$F_1 = 0.9667$**", text)
            bench_readme.write_text(
                text.replace(
                    "**$F_1 = 0.9667$**", "**$F_1 = 0.1234$ at optimal QUAL**", 1
                ),
                encoding="utf-8",
            )
            errors = "\n".join(sync_evidence_docs.check_doc_numbers(tpath))
            self.assertIn("F_1 = 0.1234", errors)
            self.assertNotIn("presents the optimal-threshold F_1 = 0.1234", errors)
            # Correctly labeled optimal and raw values elsewhere still pass.
            self.assertNotIn("F_1 = 0.9699", errors)
            self.assertNotIn("F_1 = 0.6622", errors)


class TestHarnessSelfTestCounts(unittest.TestCase):
    def test_counts_are_synced_and_stale_docs_are_detected(self):
        surfaces = sync_evidence_docs.TEST_COUNT_SURFACES
        self.assertTrue(surfaces, "TEST_COUNT_SURFACES must not be empty")
        counts = sync_evidence_docs.test_count_values()
        with tempfile.TemporaryDirectory() as tmp:
            tpath = pathlib.Path(tmp)
            for rel, _template in surfaces:
                dst = tpath / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(ROOT_DIR / rel, dst)
            self.assertEqual(sync_evidence_docs.sync_test_counts(tpath, check=True), [])

            target_rel, _tpl = next(
                (rel, tpl)
                for rel, tpl in surfaces
                if "harness diagnostic self-tests" in tpl
            )
            target = tpath / target_rel
            original = target.read_text(encoding="utf-8")
            anchor = f"{counts['total']} harness diagnostic self-tests"
            self.assertIn(anchor, original)
            target.write_text(
                original.replace(
                    anchor, f"{counts['total'] - 1} harness diagnostic self-tests", 1
                ),
                encoding="utf-8",
            )
            errors = sync_evidence_docs.sync_test_counts(tpath, check=True)
            self.assertTrue(
                any(target_rel in err for err in errors),
                f"stale {target_rel} count not reported: {errors}",
            )
            sync_evidence_docs.sync_test_counts(tpath, check=False)
            self.assertEqual(target.read_text(encoding="utf-8"), original)
            self.assertEqual(sync_evidence_docs.sync_test_counts(tpath, check=True), [])


if __name__ == "__main__":
    unittest.main()
