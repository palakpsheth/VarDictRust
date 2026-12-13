#!/usr/bin/env python3
"""
harness/tests/test_fuzz_registry.py

Enforces a 1:1 bijective registration invariant across:
  1. `crates/vardictrust-core/fuzz/Cargo.toml` (`[[bin]]` targets),
  2. `crates/vardictrust-core/fuzz/fuzz_targets/*.rs` (source files on disk), and
  3. `harness/run_deep_fuzz.sh` (`SCHEDULE_TARGETS` / `SCHEDULE_TIERS` + `--dry-run`).

Conforms strictly to the Python Standard Library purity constraint (zero PyPI dependencies).
"""

from __future__ import annotations

import importlib.util
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import unittest

ROOT_DIR = pathlib.Path(__file__).resolve().parent.parent.parent
HARNESS_DIR = ROOT_DIR / "harness"
if str(HARNESS_DIR) not in sys.path:
    sys.path.insert(0, str(HARNESS_DIR))

import toml_lite  # noqa: E402

EXPECTED_FUZZ_TARGETS = frozenset(
    {
        "fuzz_modify_cigar",
        "fuzz_realign",
        "fuzz_bed_parser",
        "fuzz_sam_aux",
        "fuzz_parse_and_realign",
        "fuzz_vcf_streamer",
        "fuzz_cram_and_fai",
        "fuzz_somatic_fisher_and_amplicon",
        "fuzz_complex_methylation_and_sv",
    }
)


def _extract_bash_array(script_text: str, var_name: str) -> list[str]:
    m = re.search(rf"^{var_name}=\(\s*(.*?)\s*\)$", script_text, re.MULTILINE | re.DOTALL)
    if not m:
        raise AssertionError(f"Missing bash array {var_name}=(...) in harness/run_deep_fuzz.sh")
    return re.findall(r'"([^"]+)"', m.group(1))


class TestFuzzRegistry(unittest.TestCase):
    def setUp(self):
        self.fuzz_dir = ROOT_DIR / "crates" / "vardictrust-core" / "fuzz"
        self.manifest_path = self.fuzz_dir / "Cargo.toml"
        self.targets_dir = self.fuzz_dir / "fuzz_targets"
        self.runner_path = ROOT_DIR / "harness" / "run_deep_fuzz.sh"

    def test_bijective_registration_cargo_toml_sources_and_runner(self):
        self.assertTrue(self.manifest_path.is_file(), f"Missing fuzz manifest: {self.manifest_path}")
        self.assertTrue(self.targets_dir.is_dir(), f"Missing fuzz_targets dir: {self.targets_dir}")
        self.assertTrue(self.runner_path.is_file(), f"Missing runner: {self.runner_path}")

        manifest = toml_lite.load_path(self.manifest_path)
        bins = manifest.get("bin") or []
        cargo_names = [b.get("name") for b in bins if isinstance(b, dict)]
        self.assertEqual(
            len(cargo_names),
            len(set(cargo_names)),
            f"Duplicate [[bin]] names in {self.manifest_path}: {cargo_names}",
        )
        cargo_set = set(cargo_names)

        # Every [[bin]] must point to fuzz_targets/<name>.rs with test/doc/bench disabled
        for b in bins:
            name = b["name"]
            self.assertEqual(b.get("path"), f"fuzz_targets/{name}.rs", f"Unexpected path for {name}: {b}")
            self.assertIs(b.get("test"), False, f"{name} must set test = false")
            self.assertIs(b.get("doc"), False, f"{name} must set doc = false")
            self.assertIs(b.get("bench"), False, f"{name} must set bench = false")

        # Source files on disk must match [[bin]] 1:1
        disk_set = {p.stem for p in self.targets_dir.glob("*.rs")}
        self.assertEqual(
            cargo_set,
            disk_set,
            f"1:1 mismatch between Cargo.toml [[bin]] ({sorted(cargo_set)}) and fuzz_targets/*.rs ({sorted(disk_set)})",
        )

        # Runner SCHEDULE_TARGETS & SCHEDULE_TIERS must match Cargo.toml [[bin]] 1:1
        runner_text = self.runner_path.read_text(encoding="utf-8")
        sched_targets = _extract_bash_array(runner_text, "SCHEDULE_TARGETS")
        sched_tiers = _extract_bash_array(runner_text, "SCHEDULE_TIERS")
        self.assertEqual(
            len(sched_targets),
            len(set(sched_targets)),
            f"Duplicate target in SCHEDULE_TARGETS: {sched_targets}",
        )
        self.assertEqual(
            len(sched_targets),
            len(sched_tiers),
            f"SCHEDULE_TARGETS ({len(sched_targets)}) != SCHEDULE_TIERS ({len(sched_tiers)})",
        )
        for tier in sched_tiers:
            self.assertIn(tier, ("deep", "fast"), f"Invalid fuzz tier {tier!r} in SCHEDULE_TIERS")

        self.assertEqual(
            set(sched_targets),
            cargo_set,
            f"1:1 mismatch between run_deep_fuzz.sh SCHEDULE_TARGETS ({sorted(sched_targets)}) and Cargo.toml ({sorted(cargo_set)})",
        )
        self.assertEqual(
            cargo_set,
            EXPECTED_FUZZ_TARGETS,
            f"Expected {len(EXPECTED_FUZZ_TARGETS)} registered fuzz targets, got {sorted(cargo_set)}",
        )

    def test_runner_dry_run_lists_every_registered_target(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            env = dict(os.environ)
            env["FUZZ_OUT_DIR"] = str(pathlib.Path(tmpdir) / "dry_out")
            res = subprocess.run(
                ["bash", str(self.runner_path), "--dry-run"],
                cwd=str(ROOT_DIR),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(res.returncode, 0, f"--dry-run failed:\n{res.stderr}\n{res.stdout}")
            self.assertIn(f"Schedule: {len(EXPECTED_FUZZ_TARGETS)} targets", res.stdout)
            for tgt in sorted(EXPECTED_FUZZ_TARGETS):
                self.assertIn(tgt, res.stdout, f"--dry-run output missing target {tgt}")


class TestFuzzCorpusCap(unittest.TestCase):
    def setUp(self):
        self.seed_corpus_path = (
            ROOT_DIR / "crates" / "vardictrust-core" / "fuzz" / "seed_corpus.py"
        )

    def _load_seed_corpus(self):
        self.assertTrue(
            self.seed_corpus_path.is_file(), f"Missing {self.seed_corpus_path}"
        )
        spec = importlib.util.spec_from_file_location(
            "seed_corpus", self.seed_corpus_path
        )
        self.assertIsNotNone(spec)
        self.assertIsNotNone(spec.loader)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    def test_prune_corpus_caps_files_and_bytes_per_target_by_mtime(self):
        seed_corpus = self._load_seed_corpus()
        with tempfile.TemporaryDirectory() as tmpdir:
            root = pathlib.Path(tmpdir)
            target = root / "fuzz_realign"
            target.mkdir()
            base_mtime = 1_700_000_000
            for i in range(6):
                path = target / f"seed_{i}"
                path.write_bytes(b"x" * (i + 1))
                os.utime(path, (base_mtime + i, base_mtime + i))
            other = root / "fuzz_bed_parser"
            other.mkdir()
            (other / "only").write_bytes(b"y")

            removed = seed_corpus.prune_corpus(root, max_files=3, max_bytes=1024)
            self.assertEqual(
                sorted(p.name for p in target.iterdir()),
                ["seed_3", "seed_4", "seed_5"],
                "prune must keep the newest files up to max_files",
            )
            self.assertEqual(len(removed), 3)
            self.assertTrue(
                (other / "only").is_file(),
                "prune must not cross target directories",
            )

            removed = seed_corpus.prune_corpus(root, max_files=100, max_bytes=7)
            self.assertEqual(
                sorted(p.name for p in target.iterdir()),
                ["seed_5"],
                "prune must stop keeping files once max_bytes is exhausted",
            )
            self.assertEqual(len(removed), 2)

            self.assertEqual(
                seed_corpus.prune_corpus(root, max_files=100, max_bytes=7),
                [],
                "prune must be idempotent",
            )


if __name__ == "__main__":
    unittest.main()
