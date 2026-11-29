import os
import re
import shutil
import subprocess
import tempfile
import unittest


class TestVcfHeaderParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.keep_dir = tempfile.mkdtemp()
        env = dict(os.environ)
        env["KEEP_DIR"] = cls.keep_dir
        cmd = [
            "bash",
            "harness/compare.sh",
            "fixtures/micro/micro.ref.fa",
            "fixtures/micro/micro.bam",
            "fixtures/micro/micro.bed",
            "SAMPLE",
        ]
        cls.proc = subprocess.run(cmd, env=env, capture_output=True, text=True)

    @classmethod
    def tearDownClass(cls):
        if os.path.exists(cls.keep_dir):
            shutil.rmtree(cls.keep_dir)

    def test_headers_match_verbatim(self):
        java_vcf = os.path.join(self.keep_dir, "java.vcf")
        rust_vcf = os.path.join(self.keep_dir, "rust.vcf")
        self.assertTrue(os.path.exists(java_vcf), f"java.vcf missing: {self.proc.stderr}")
        self.assertTrue(os.path.exists(rust_vcf), f"rust.vcf missing: {self.proc.stderr}")

        with open(java_vcf) as f:
            j_lines = [line.rstrip("\r\n") for line in f if line.startswith("#")]
        with open(rust_vcf) as f:
            r_lines = [line.rstrip("\r\n") for line in f if line.startswith("#")]

        # Filter out volatile lines matching ^##(fileDate|source)=
        volatile_pattern = re.compile(r"^##(fileDate|source)=")
        j_filtered = [line for line in j_lines if not volatile_pattern.match(line)]
        r_filtered = [line for line in r_lines if not volatile_pattern.match(line)]

        # Check that required header sections are present
        self.assertTrue(any(line.startswith("##fileformat=") for line in r_filtered))
        self.assertTrue(any(line.startswith("##reference=") for line in r_filtered))
        self.assertTrue(any(line.startswith("##contig=") for line in r_filtered))
        self.assertTrue(any(line.startswith("##INFO=") for line in r_filtered))
        self.assertTrue(any(line.startswith("##FILTER=") for line in r_filtered))
        self.assertTrue(any(line.startswith("##FORMAT=") for line in r_filtered))
        self.assertTrue(any(line.startswith("#CHROM") for line in r_filtered))

        # Check PMEAN specifically against Java's exact string
        expected_pmean_desc = 'Description="The mean distance to the nearest 5 or 3 prime read end (whichever is closer) in all reads that support the variant call"'
        r_pmean_lines = [line for line in r_filtered if "ID=PMEAN" in line]
        self.assertTrue(len(r_pmean_lines) > 0, "PMEAN header line not found in rust.vcf")
        self.assertIn(
            expected_pmean_desc,
            r_pmean_lines[0],
            f"Rust PMEAN description does not match Java: {r_pmean_lines[0]}",
        )

        # Assert all header lines match verbatim between Java and Rust
        self.assertEqual(j_filtered, r_filtered)

    @staticmethod
    def _resolve_vdr_bin() -> str:
        cand = (
            os.environ.get("VARDICTRUST_BIN")
            or os.environ.get("VARDICT_BIN")
            or os.path.abspath("target/release/vardictrust")
        )
        if os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
        dbg = os.path.abspath("target/debug/vardictrust")
        if os.path.isfile(dbg) and os.access(dbg, os.X_OK):
            return dbg
        subprocess.run(["cargo", "build", "-q", "-p", "vardictrust"], check=True)
        return dbg

    def test_v120_orientation_bias_preset_and_no_umi_headers(self):
        vdr = self._resolve_vdr_bin()
        ref = "fixtures/micro/micro.ref.fa"
        bam = "fixtures/micro/micro.bam"
        bed = "fixtures/micro/micro.bed"

        def run_hdrs(extra_args, bam_arg=bam):
            out = subprocess.check_output(
                [
                    vdr, "-G", ref, "-b", bam_arg,
                    "-N", ("T|N" if "|" in bam_arg else "SAMPLE"),
                    "-c", "1", "-S", "2", "-E", "3", "-g", "4",
                    *extra_args, bed,
                ],
                text=True,
            )
            return [ln for ln in out.splitlines() if ln.startswith("#")]

        # 1. Default --orientation-bias emits OBP, SOB, F1R2, F2R1, and OrientationBias (0.10:0.80:0.01)
        ob_hdrs = run_hdrs(["--orientation-bias"])
        self.assertTrue(any(h.startswith("##INFO=<ID=OBP,Number=1,Type=Float,") for h in ob_hdrs))
        self.assertTrue(any(h.startswith("##INFO=<ID=SOB,Number=1,Type=Float,") for h in ob_hdrs))
        self.assertTrue(any(h.startswith("##FORMAT=<ID=F1R2,Number=R,Type=Integer,") for h in ob_hdrs))
        self.assertTrue(any(h.startswith("##FORMAT=<ID=F2R1,Number=R,Type=Integer,") for h in ob_hdrs))
        self.assertIn(
            '##FILTER=<ID=OrientationBias,Description="F1R2/F2R1 read-pair orientation artifact (AF < 0.10, SOB >= 0.80, OBP < 0.01)">',
            ob_hdrs,
        )
        self.assertFalse(any(h.startswith("##VarDictRustUmi") for h in ob_hdrs))

        # 2. Custom thresholds --orientation-bias=0.20:0.75:0.05 format dynamically
        custom_hdrs = run_hdrs(["--orientation-bias=0.20:0.75:0.05"])
        self.assertIn(
            '##FILTER=<ID=OrientationBias,Description="F1R2/F2R1 read-pair orientation artifact (AF < 0.2, SOB >= 0.75, OBP < 0.05)">',
            custom_hdrs,
        )

        # 3. --orientation-bias=annotate (single & paired) emits OBP/SOB/F1R2/F2R1 and omits ##FILTER=<ID=OrientationBias,...>
        for bam_spec, extra in ((bam, []), (f"{bam}|{bam}", ["--fisher"])):
            ann_hdrs = run_hdrs(["--orientation-bias=annotate", *extra], bam_arg=bam_spec)
            self.assertTrue(any(h.startswith("##INFO=<ID=OBP,") for h in ann_hdrs))
            self.assertTrue(any(h.startswith("##INFO=<ID=SOB,") for h in ann_hdrs))
            self.assertTrue(any(h.startswith("##FORMAT=<ID=F1R2,Number=R,") for h in ann_hdrs))
            self.assertTrue(any(h.startswith("##FORMAT=<ID=F2R1,Number=R,") for h in ann_hdrs))
            self.assertFalse(
                any(h.startswith("##FILTER=<ID=OrientationBias") for h in ann_hdrs),
                f"annotate mode must omit ##FILTER=<ID=OrientationBias,...>: {ann_hdrs}",
            )
            self.assertFalse(any(h.startswith("##VarDictRustUmi") for h in ann_hdrs))

        # 4. --preset hifi, --preset ont, and --preset ctdna stamp ##VarDictRustCompat=off & ##VarDictRustPreset=<p> and zero ##VarDictRustUmi
        for preset in ("hifi", "ont", "ctdna"):
            p_hdrs = run_hdrs(["--preset", preset, "--orientation-bias"])
            self.assertIn("##VarDictRustCompat=off", p_hdrs)
            self.assertIn(f"##VarDictRustPreset={preset}", p_hdrs)
            self.assertFalse(any(h.startswith("##VarDictRustUmi") for h in p_hdrs))


if __name__ == "__main__":
    unittest.main()
