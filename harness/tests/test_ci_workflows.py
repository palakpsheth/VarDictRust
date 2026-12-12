#!/usr/bin/env python3
"""
harness/tests/test_ci_workflows.py

Structural guards for .github/workflows/ci.yml: the coverage gate must fail
closed when the coverage pipeline fails (pipefail), and the MSRV declared in
Cargo.toml (rust-version) must actually be built by a CI job.
"""

import pathlib
import re
import unittest

ROOT_DIR = pathlib.Path(__file__).resolve().parent.parent.parent
CI_YML = ROOT_DIR / ".github" / "workflows" / "ci.yml"


def _ci_text():
    return CI_YML.read_text(encoding="utf-8")


def _step_block(ci_text, step_name):
    m = re.search(
        rf"^      - name: {re.escape(step_name)}.*\n((?:        .*\n|\n)+?)(?=      - name:|^  [A-Za-z0-9_-]+:|\Z)",
        ci_text,
        re.MULTILINE,
    )
    return m.group(1) if m else None


def _job_block(ci_text, job_name):
    m = re.search(
        rf"^  {re.escape(job_name)}:\n((?:  (?![A-Za-z0-9_-]+:).*\n|\n)+?)(?=^  [A-Za-z0-9_-]+:|\Z)",
        ci_text,
        re.MULTILINE,
    )
    return m.group(1) if m else None


class TestCiWorkflows(unittest.TestCase):
    def test_coverage_step_has_pipefail(self):
        block = _step_block(_ci_text(), "6. Code Coverage Gate")
        self.assertIsNotNone(block, "ci.yml missing the coverage gate step")
        self.assertIn(
            "set -o pipefail",
            block,
            "coverage step must fail closed on pipeline failure",
        )
        self.assertLess(
            block.index("set -o pipefail"),
            block.index("cargo llvm-cov report"),
            "pipefail must be enabled before the coverage pipeline runs",
        )
        self.assertIn("--fail-under-lines 90 | tee /tmp/llvm_cov_summary.txt", block)

    def test_self_test_step_runs_evidence_and_workflow_suites(self):
        block = (
            _step_block(
                _ci_text(), "7. Harness Diagnostic Self-Tests (Zero-Conda Suites)"
            )
            or ""
        )
        self.assertTrue(block, "ci.yml missing the harness self-test step")
        for suite in (
            "harness/tests/test_ci_workflows.py",
            "harness/tests/test_golden_provenance.py",
            "harness/tests/test_verify_public_data.py",
        ):
            self.assertIn(
                suite,
                block,
                f"ci.yml self-test step must run {suite} so its regressions fail CI",
            )

    def test_msrv_job_builds_declared_msrv(self):
        cargo_toml = (ROOT_DIR / "Cargo.toml").read_text(encoding="utf-8")
        m = re.search(r'^rust-version = "([^"]+)"', cargo_toml, re.MULTILINE)
        self.assertIsNotNone(m, "Cargo.toml missing rust-version")
        msrv = m.group(1)
        job = _job_block(_ci_text(), "msrv")
        self.assertIsNotNone(job, "ci.yml must define an 'msrv' job")
        self.assertIn(msrv, job, f"msrv job must install the declared MSRV {msrv}")
        self.assertIn(f"cargo +{msrv} check --workspace --locked", job)


if __name__ == "__main__":
    unittest.main()
